#include "tgs_core/surface_planner.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <map>
#include <mutex>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace tgs_core {
namespace {

constexpr double kEps = 1e-9;
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

struct Tri {
  Eigen::Vector3d a, b, c;
  bool free = false;
};

struct BorderEdge {
  Eigen::Vector3d a;
  Eigen::Vector3d b;

  double Distance2D(const Eigen::Vector3d& p) const {
    const double vx = b.x() - a.x();
    const double vy = b.y() - a.y();
    const double len2 = vx * vx + vy * vy;
    const double u = len2 > 1e-18 ? std::clamp(((p.x() - a.x()) * vx + (p.y() - a.y()) * vy) / len2, 0.0, 1.0) : 0.0;
    return std::hypot(p.x() - (a.x() + u * vx), p.y() - (a.y() + u * vy));
  }
};

struct CellNode {
  int gx = 0;
  int gy = 0;
  std::int32_t sheet = 0;
  Eigen::Vector3d center = Eigen::Vector3d::Zero();
  std::vector<Tri> faces;
  std::vector<int> edges;   // Bidirectional full-cell connectivity
  std::vector<int> fringe;  // Explicitly linked partial cells (contribute exact footprint support only)
  bool full = false;
  double boundary_dist = -1.0;
};

// Exact clipped-triangle boundary patch for partial cells explicitly linked to full cells.
// Never extrapolates beyond real free triangles and never authorizes centerline traversal.
struct FootprintPatch {
  // Square cell sides in order: 0=xmin, 1=xmax, 2=ymin, 3=ymax
  std::array<std::vector<BorderEdge>, 4> side;
  std::vector<BorderEdge> interior;
  double zmin = kInf;
  double zmax = -kInf;

  static inline double Cross2DLocal(const Eigen::Vector3d& p, const Eigen::Vector3d& a, const Eigen::Vector3d& b) {
    return (a.x() - p.x()) * (b.y() - p.y()) - (a.y() - p.y()) * (b.x() - p.x());
  }

  bool Build(const CellNode& n, double r) {
    if (n.faces.empty()) return false;
    using XYZ = std::array<double, 3>;
    std::map<std::pair<XYZ, XYZ>, std::vector<int>> edge_map;
    std::vector<std::vector<int>> tri_adj(n.faces.size());

    int seed = -1;
    std::size_t free_count = 0;
    for (int i = 0; i < static_cast<int>(n.faces.size()); ++i) {
      const auto& f = n.faces[i];
      // Mixed cells (from obstacle-edge subdivision) contribute only their free triangles as
      // fringe support; edges bordering a blocked triangle remain exterior in the free submesh.
      if (!f.free) continue;
      if (seed < 0) seed = i;
      ++free_count;
      if (std::abs(Cross2DLocal(f.a, f.b, f.c)) < 1e-16 * r * r) {
        return false;
      }
      const std::array<Eigen::Vector3d, 3> verts = {f.a, f.b, f.c};
      for (int j = 0; j < 3; ++j) {
        const auto& va = verts[j];
        const auto& vb = verts[(j + 1) % 3];
        zmin = std::min(zmin, va.z());
        zmax = std::max(zmax, va.z());
        XYZ p = {va.x(), va.y(), va.z()};
        XYZ q = {vb.x(), vb.y(), vb.z()};
        if (p > q) std::swap(p, q);
        edge_map[{p, q}].push_back(i);
      }
    }

    for (const auto& kv : edge_map) {
      const auto& ids = kv.second;
      if (ids.size() > 2) return false;
      if (ids.size() == 2) {
        tri_adj[ids[0]].push_back(ids[1]);
        tri_adj[ids[1]].push_back(ids[0]);
        continue;
      }
      const auto& a = kv.first.first;
      const auto& b = kv.first.second;
      BorderEdge e{Eigen::Vector3d(a[0], a[1], a[2]), Eigen::Vector3d(b[0], b[1], b[2])};
      int side_idx = -1;
      for (int j = 0; j < 4; ++j) {
        const double bound = ((j < 2 ? n.gx : n.gy) + (j % 2)) * r;
        const int axis = j / 2;
        if (std::max(std::abs(a[axis] - bound), std::abs(b[axis] - bound)) <= 1e-9 * r) {
          side_idx = j;
        }
      }
      if (side_idx < 0) {
        interior.push_back(e);
      } else {
        side[side_idx].push_back(e);
      }
    }

    // Require a single connected free patch (reject disconnected islands inside one cell).
    if (seed < 0) return false;
    std::vector<int> stack = {seed};
    std::vector<std::uint8_t> seen(tri_adj.size(), 0);
    seen[seed] = 1;
    for (std::size_t i = 0; i < stack.size(); ++i) {
      for (int nxt : tri_adj[stack[i]]) {
        if (!seen[nxt]) {
          seen[nxt] = 1;
          stack.push_back(nxt);
        }
      }
    }
    return stack.size() == free_count && !interior.empty();
  }

  // Exact lower bound on distance from p to the exterior of this partial patch.
  double Bound(const CellNode& n, const Eigen::Vector3d& p, double r, double base, double cap) const {
    const Eigen::Vector3d q(std::clamp(p.x(), n.gx * r, (n.gx + 1) * r),
                            std::clamp(p.y(), n.gy * r, (n.gy + 1) * r), 0.0);
    bool inside = false;
    for (const Tri& f : n.faces) {
      if (!f.free) continue;
      const double area = Cross2DLocal(f.a, f.b, f.c);
      const double u = Cross2DLocal(q, f.b, f.c) / area;
      const double v = Cross2DLocal(q, f.c, f.a) / area;
      if (u >= -kEps && v >= -kEps && u + v <= 1.0 + kEps) {
        inside = true;
        break;
      }
    }
    if (!inside) return base;
    for (const auto& e : interior) {
      cap = std::min(cap, e.Distance2D(p));
    }
    return std::max(base, cap);
  }
};

struct SampleNode {
  Eigen::Vector3d point;
  int cell_id = -1;
  std::uint32_t tag = 0;
};

struct StepRiserEdge {
  int axis = 0;  // 0 = X boundary, 1 = Y boundary
  double boundary_coord = 0.0;
  double z_low = 0.0;
  double z_high = 0.0;
};

inline double Cross2D(const Eigen::Vector3d& p, const Eigen::Vector3d& a, const Eigen::Vector3d& b) {
  return (a.x() - p.x()) * (b.y() - p.y()) - (a.y() - p.y()) * (b.x() - p.x());
}

inline Eigen::Vector3d Lerp(const Eigen::Vector3d& a, const Eigen::Vector3d& b, double t) {
  return a + t * (b - a);
}

inline std::uint64_t ColKey(int x, int y) {
  return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(x)) << 32) |
         static_cast<std::uint32_t>(y);
}

SurfaceHit EvalCellHeight(const CellNode& cell, int id, const Eigen::Vector3d& p) {
  SurfaceHit best;
  for (const Tri& f : cell.faces) {
    const double area = Cross2D(f.a, f.b, f.c);
    if (area == 0.0) continue;
    const double u = Cross2D(p, f.b, f.c) / area;
    const double v = Cross2D(p, f.c, f.a) / area;
    const double w = 1.0 - u - v;
    if (u < -kEps || v < -kEps || w < -kEps) continue;
    const double z = u * f.a.z() + v * f.b.z() + w * f.c.z();
    if (best.cell_id < 0 || !f.free) {
      best = {id, z, f.free, cell.sheet};
    }
  }
  return best;
}

}  // namespace

struct SurfacePlanner::Impl {
  Surface surface;
  double r = 0.10;
  double step_limit = 0.22;
  std::vector<CellNode> cells;
  std::unordered_map<int, FootprintPatch> patches;
  std::unordered_map<std::uint64_t, std::vector<int>> columns;
  std::unordered_map<std::uint64_t, std::vector<StepRiserEdge>> step_risers;

  mutable std::mutex plan_mutex;
  bool hit_timeout = false;
  bool hit_expansion_limit = false;
  std::vector<std::uint64_t> marks;
  std::uint64_t visit = 0;
  std::vector<int> bfs_queue;
  std::vector<double> coverage_buf;
  std::vector<int> geo_dist;
  std::vector<std::uint32_t> geo_stamp;
  std::uint32_t geo_gen = 0;
  std::vector<int> cell_head;
  std::vector<std::uint32_t> expanded_stamp;
  std::uint32_t plan_gen = 0;
  double dist_cap = 0.0;
  PlanningPolicy cached_policy{-1.0, -1.0, -1.0, -1.0};
  std::unordered_map<std::uint64_t, double> checked_edges;
  struct ReachBox {
    int xmin = 0, xmax = 0, ymin = 0, ymax = 0;
    bool ready = false;
  };
  std::vector<ReachBox> reach_boxes;
  std::vector<std::vector<SampleNode>> portal_samples;
  std::vector<bool> portal_sampled;

  explicit Impl(Surface s) : surface(std::move(s)) {
    surface.Validate();
    r = surface.resolution;
    step_limit = surface.max_step;
    const std::size_t nc = surface.cells.size();
    cells.resize(nc);
    marks.assign(nc, 0);
    geo_dist.assign(nc, 0);
    geo_stamp.assign(nc, 0);
    cell_head.assign(nc, -1);
    expanded_stamp.assign(nc, 0);
    reach_boxes.assign(nc, {});

    for (std::size_t i = 0; i < nc; ++i) {
      auto& n = cells[i];
      n.gx = surface.cells[i].gx;
      n.gy = surface.cells[i].gy;
      n.sheet = surface.cells[i].sheet;
      n.center = Eigen::Vector3d((n.gx + 0.5) * r, (n.gy + 0.5) * r, 0.0);
      columns[ColKey(n.gx, n.gy)].push_back(static_cast<int>(i));
    }

    for (const auto& f : surface.faces) {
      cells[f.owner].faces.push_back({surface.vertices[f.vertices[0]],
                                      surface.vertices[f.vertices[1]],
                                      surface.vertices[f.vertices[2]], f.IsTraversable()});
    }

    for (std::size_t i = 0; i < nc; ++i) {
      auto& n = cells[i];
      double free_area = 0.0;
      for (const auto& f : n.faces) {
        if (f.free) free_area += 0.5 * std::abs(Cross2D(f.a, f.b, f.c));
      }
      const auto h = EvalCellHeight(n, static_cast<int>(i), n.center);
      n.full = h.traversable && std::abs(free_area - r * r) <= 1e-6 * r * r;
      if (h.cell_id >= 0) n.center.z() = h.z;
      if (!n.full && free_area > 0.0 && free_area < r * r) {
        FootprintPatch patch;
        if (patch.Build(n, r)) {
          patches.emplace(static_cast<int>(i), std::move(patch));
        }
      }
    }

    for (const auto& e : surface.links) {
      const int a = static_cast<int>(e.a);
      const int b = static_cast<int>(e.b);
      auto& u = cells[a];
      auto& v = cells[b];
      const double allowed_dz = (e.is_step ? step_limit : 0.0) + 1e-6;

      // Explicitly linked partial neighbor -> fringe footprint support only (never centerline traversal).
      if (!u.full || !v.full) {
        if (u.full == v.full) continue;
        const int from = u.full ? a : b;
        const int to = u.full ? b : a;
        const auto pit = patches.find(to);
        if (pit == patches.end()) continue;
        auto& src = cells[from];
        const auto& dst = cells[to];
        const int side_idx = (src.gx < dst.gx) ? 0
                             : (src.gx > dst.gx) ? 1
                             : (src.gy < dst.gy) ? 2 : 3;
        auto agrees = [&](const Eigen::Vector3d& p) {
          const auto h = EvalCellHeight(src, from, p);
          return h.traversable && std::abs(h.z - p.z()) <= allowed_dz;
        };
        for (const auto& border : pit->second.side[side_idx]) {
          if (std::hypot(border.b.x() - border.a.x(), border.b.y() - border.a.y()) > kEps * r &&
              agrees(border.a) && agrees(border.b)) {
            src.fringe.push_back(to);
            break;
          }
        }
        continue;
      }

      const int dx = v.gx - u.gx;
      const int dy = v.gy - u.gy;
      bool ok = true;
      for (double sign : {-1.0, 1.0}) {
        Eigen::Vector3d p = 0.5 * (u.center + v.center);
        p.x() += sign * 0.5 * r * dy;
        p.y() += sign * 0.5 * r * dx;
        const auto hu = EvalCellHeight(u, a, p);
        const auto hv = EvalCellHeight(v, b, p);
        if (!hu.traversable || !hv.traversable || std::abs(hu.z - hv.z) > allowed_dz) {
          ok = false;
          break;
        }
      }
      if (ok) {
        u.edges.push_back(b);
        v.edges.push_back(a);
        const double rise = std::abs(u.center.z() - v.center.z());
        if (e.is_step && rise >= 0.06 && rise <= step_limit + 1e-4) {
          StepRiserEdge re;
          re.axis = (dx != 0) ? 0 : 1;
          re.boundary_coord = (dx != 0)
                                  ? (std::max(u.gx, v.gx) * r)
                                  : (std::max(u.gy, v.gy) * r);
          re.z_low = std::min(u.center.z(), v.center.z());
          re.z_high = std::max(u.center.z(), v.center.z());
          step_risers[ColKey(u.gx, u.gy)].push_back(re);
          step_risers[ColKey(v.gx, v.gy)].push_back(re);
        }
      }
    }
  }

  bool Linked(int a, int b) const {
    const auto& nbrs = cells[a].edges;
    return std::find(nbrs.begin(), nbrs.end(), b) != nbrs.end();
  }

  bool CoversInterval(int id, const Eigen::Vector3d& a, const Eigen::Vector3d& b,
                      double lo, double hi, double tol) const {
    const auto& faces = cells[id].faces;
    double covered = lo;
    for (std::size_t pass = 0; pass < faces.size(); ++pass) {
      const double before = covered;
      for (const Tri& f : faces) {
        if (!f.free) continue;
        const double den = Cross2D(f.a, f.b, f.c);
        if (den == 0.0) continue;
        auto weights = [&](const Eigen::Vector3d& p) {
          const double u = Cross2D(p, f.b, f.c) / den;
          const double v = Cross2D(p, f.c, f.a) / den;
          const double w = 1.0 - u - v;
          const double dz = p.z() - (u * f.a.z() + v * f.b.z() + w * f.c.z());
          return std::array<double, 5>{u, v, w, tol - dz, tol + dz};
        };
        const auto s = weights(a);
        const auto t = weights(b);
        double left = lo;
        double right = hi;
        for (int j = 0; j < 5; ++j) {
          if (s[j] < -kEps && t[j] < -kEps) {
            left = kInf;
            break;
          }
          if (s[j] < -kEps) left = std::max(left, s[j] / (s[j] - t[j]));
          if (t[j] < -kEps) right = std::min(right, s[j] / (s[j] - t[j]));
        }
        if (left <= covered + kEps && right >= left - kEps) {
          covered = std::max(covered, right);
          if (covered >= hi - kEps) return true;
        }
      }
      if (covered <= before) break;
    }
    return false;
  }

  // Optimized zero-alloc reachable-branch distance to exterior with exact FootprintPatch fringe support.
  double DistanceToExterior(int id, const Eigen::Vector3d& p, double limit,
                            std::vector<std::uint64_t>& local_marks, std::uint64_t& local_visit,
                            std::vector<int>& local_queue,
                            std::vector<double>& local_coverage) const {
    const CellNode& origin = cells[id];
    const int half = static_cast<int>(std::ceil(limit / r)) + 1;
    const int width = half * 2 + 1;
    std::array<double, 261> xs, ys;
    if (width > static_cast<int>(xs.size())) {
      throw std::invalid_argument("Excessive footprint clearance window");
    }
    for (int k = -half; k <= half; ++k) {
      xs[k + half] = std::max(0.0, std::abs(origin.center.x() + k * r - p.x()) - 0.5 * r);
      ys[k + half] = std::max(0.0, std::abs(origin.center.y() + k * r - p.y()) - 0.5 * r);
    }

    local_coverage.assign(static_cast<std::size_t>(width) * width, -1.0);
    auto idx = [&](int dx, int dy) { return (dx + half) * width + (dy + half); };
    auto dist2 = [&](int dx, int dy) {
      const double ex = xs[dx + half];
      const double ey = ys[dy + half];
      return ex * ex + ey * ey;
    };
    const double limit2 = (limit + kEps) * (limit + kEps);

    ++local_visit;
    local_marks[id] = local_visit;
    local_queue.clear();
    local_queue.push_back(id);

    for (std::size_t qi = 0; qi < local_queue.size(); ++qi) {
      const CellNode& n = cells[local_queue[qi]];
      const int dx = n.gx - origin.gx;
      const int dy = n.gy - origin.gy;
      if (std::abs(dx) > half || std::abs(dy) > half || dist2(dx, dy) > limit2) continue;
      if (std::abs(n.center.z() - origin.center.z()) >
          step_limit + 0.85 * r * std::sqrt(static_cast<double>(dx * dx + dy * dy)) + kEps) {
        continue;
      }
      local_coverage[idx(dx, dy)] = limit;

      // Accumulate exact clipped-triangle footprint support from explicitly linked partial fringe cells.
      for (int other : n.fringe) {
        const auto& side = cells[other];
        const int ox = side.gx - origin.gx;
        const int oy = side.gy - origin.gy;
        if (std::abs(ox) > half || std::abs(oy) > half) continue;
        double& avail = local_coverage[idx(ox, oy)];
        if (avail >= limit) continue;
        const double base = std::hypot(xs[ox + half], ys[oy + half]);
        if (base >= limit) continue;
        const auto pit = patches.find(other);
        if (pit == patches.end()) continue;
        const double dz_lim =
            step_limit + 0.85 * r * std::sqrt(static_cast<double>(ox * ox + oy * oy)) + kEps;
        if (pit->second.zmin < origin.center.z() - dz_lim ||
            pit->second.zmax > origin.center.z() + dz_lim) {
          continue;
        }
        avail = std::max(avail, pit->second.Bound(side, p, r, base, limit));
      }

      for (int k : n.edges) {
        if (local_marks[k] != local_visit) {
          local_marks[k] = local_visit;
          local_queue.push_back(k);
        }
      }
    }

    double best = limit;
    double min2 = limit * limit;
    int bx = -1, by = -1;
    for (int dx = -half; dx <= half; ++dx) {
      const double ex = xs[dx + half];
      if (ex * ex >= min2) continue;
      for (int dy = -half; dy <= half; ++dy) {
        const double bound = local_coverage[idx(dx, dy)];
        if (bound >= 0.0) {
          best = std::min(best, bound);
        } else {
          const double dd = dist2(dx, dy);
          if (dd < min2) {
            min2 = dd;
            bx = dx + half;
            by = dy + half;
          }
        }
      }
    }
    if (bx >= 0) best = std::min(best, std::hypot(xs[bx], ys[by]));
    return best;
  }

  double Clearance(int id) {
    auto& n = cells[id];
    if (n.boundary_dist < 0.0) {
      n.boundary_dist = DistanceToExterior(id, n.center, dist_cap, marks, visit, bfs_queue, coverage_buf);
    }
    return n.boundary_dist;
  }

  // Fast exact full-cell interior box certificate: caches axis-aligned contiguous full-cell
  // extent around id so SweptSupported can accept clearly interior segments in O(1) without BFS.
  bool InsideFullGridBox(int id, const Eigen::Vector3d& p, double margin) {
    if (id < 0 || !cells[id].full) return false;
    auto& box = reach_boxes[id];
    const int kMaxSpan = static_cast<int>(std::ceil(dist_cap / r)) + 1;
    if (!box.ready) {
      const int gx0 = cells[id].gx;
      const int gy0 = cells[id].gy;
      const int kSpan = std::min(kMaxSpan, 16);
      auto step_dir = [&](int cid, int dx, int dy) -> int {
        for (int nxt : cells[cid].edges) {
          if (cells[nxt].full && cells[nxt].gx == cells[cid].gx + dx &&
              cells[nxt].gy == cells[cid].gy + dy)
            return nxt;
        }
        return -1;
      };
      // Expand symmetric square rings around (gx0, gy0) checking every cell & 4-neighbor link.
      int best_rad = 0;
      std::vector<int> grid((2 * kSpan + 1) * (2 * kSpan + 1), -1);
      auto at = [&](int dx, int dy) -> int& {
        return grid[(dx + kSpan) * (2 * kSpan + 1) + (dy + kSpan)];
      };
      at(0, 0) = id;
      for (int rad = 1; rad <= kSpan; ++rad) {
        bool ok = true;
        for (int dx = -rad; dx <= rad && ok; ++dx) {
          for (int dy = -rad; dy <= rad && ok; ++dy) {
            if (std::max(std::abs(dx), std::abs(dy)) != rad) continue;
            int found = -1;
            const int px = dx > 0 ? dx - 1 : (dx < 0 ? dx + 1 : dx);
            const int py = dy > 0 ? dy - 1 : (dy < 0 ? dy + 1 : dy);
            if (px != dx && at(px, dy) >= 0) found = step_dir(at(px, dy), dx - px, 0);
            if (found < 0 && py != dy && at(dx, py) >= 0) found = step_dir(at(dx, py), 0, dy - py);
            if (found < 0) { ok = false; break; }
            at(dx, dy) = found;
          }
        }
        // Verify all internal links on the new perimeter so BFS would reach every cell in the square.
        if (ok) {
          for (int dx = -rad; dx <= rad && ok; ++dx) {
            for (int dy = -rad; dy <= rad && ok; ++dy) {
              if (std::max(std::abs(dx), std::abs(dy)) != rad) continue;
              const int cur = at(dx, dy);
              if (dx > -rad && !Linked(cur, at(dx - 1, dy))) ok = false;
              if (dx < rad && !Linked(cur, at(dx + 1, dy))) ok = false;
              if (dy > -rad && !Linked(cur, at(dx, dy - 1))) ok = false;
              if (dy < rad && !Linked(cur, at(dx, dy + 1))) ok = false;
            }
          }
        }
        if (!ok) break;
        best_rad = rad;
      }
      box.xmin = gx0 - best_rad;
      box.xmax = gx0 + best_rad + 1;
      box.ymin = gy0 - best_rad;
      box.ymax = gy0 + best_rad + 1;
      box.ready = true;
    }
    const double req = margin - kEps;
    return p.x() - box.xmin * r >= req && box.xmax * r - p.x() >= req &&
           p.y() - box.ymin * r >= req && box.ymax * r - p.y() >= req;
  }

  bool SweptSupported(int id, const Eigen::Vector3d& a, const Eigen::Vector3d& b,
                      double radius, int depth) {
    const double half = 0.5 * std::hypot(b.x() - a.x(), b.y() - a.y());
    const Eigen::Vector3d mid = 0.5 * (a + b);
    if (InsideFullGridBox(id, mid, radius + half)) return true;
    const double d = DistanceToExterior(id, mid, radius + half, marks, visit, bfs_queue, coverage_buf);
    if (d + kEps >= radius + half) return true;
    if (depth == 0 || d + kEps < radius) return false;
    return SweptSupported(id, a, mid, radius, depth - 1) &&
           SweptSupported(id, mid, b, radius, depth - 1);
  }

  bool SegmentAllowed(int id, const Eigen::Vector3d& a, const Eigen::Vector3d& b,
                      double lo, double hi, const PlanningPolicy& w) {
    if (!cells[id].full || !CoversInterval(id, a, b, lo, hi, w.height_tolerance)) return false;
    if (w.robot_radius <= 0.0) return true;
    const auto& c = cells[id].center;
    auto offset = [&](double t) {
      const auto p = Lerp(a, b, t);
      return std::hypot(p.x() - c.x(), p.y() - c.y());
    };
    const double delta = std::max(offset(lo), offset(hi));
    if (Clearance(id) + kEps >= w.robot_radius + delta) return true;
    return SweptSupported(id, Lerp(a, b, lo), Lerp(a, b, hi), w.robot_radius, 7);
  }

  bool TransitionAllowed(int a, int b, const Eigen::Vector3d& p, double tol) const {
    if (a == b || Linked(a, b)) return true;
    const auto& u = cells[a];
    const auto& v = cells[b];
    if (std::abs(u.gx - v.gx) != 1 || std::abs(u.gy - v.gy) != 1) return false;
    bool via_x = false;
    bool via_y = false;
    for (int k : u.edges) {
      if (!Linked(k, b)) continue;
      const auto h = EvalCellHeight(cells[k], k, p);
      if (!h.traversable || std::abs(h.z - p.z()) > tol + kEps) continue;
      if (cells[k].gx == u.gx) via_x = true;
      if (cells[k].gy == u.gy) via_y = true;
    }
    return via_x && via_y;
  }

  double EdgeCost(const SampleNode& s, const SampleNode& t, const PlanningPolicy& w) {
    const Eigen::Vector3d a = s.point;
    const Eigen::Vector3d b = t.point;
    const double len = (b - a).norm();
    std::vector<double> cuts = {0.0, 1.0};
    auto split = [&](double p, double q) {
      if (std::abs(q - p) <= kEps) return;
      int k = static_cast<int>(std::floor(std::min(p, q) / r)) + 1;
      for (; k * r < std::max(p, q); ++k) {
        const double u = (k * r - p) / (q - p);
        if (u > kEps && u < 1.0 - kEps) cuts.push_back(u);
      }
    };
    split(a.x(), b.x());
    split(a.y(), b.y());
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end(),
                           [](double u, double v) { return v - u < kEps; }),
               cuts.end());

    std::vector<int> prev = {s.cell_id};
    std::vector<int> next;
    const double count = std::max(1.0, std::ceil(2.0 * len / r));
    double penalty = 0.0;
    for (std::size_t i = 1; i < cuts.size(); ++i) {
      const double lo = cuts[i - 1];
      const double hi = cuts[i];
      const Eigen::Vector3d middle = Lerp(a, b, 0.5 * (lo + hi));
      const Eigen::Vector3d portal = Lerp(a, b, lo);
      const auto it = columns.find(ColKey(static_cast<int>(std::floor(middle.x() / r)),
                                          static_cast<int>(std::floor(middle.y() / r))));
      if (it == columns.end()) return kInf;
      next.clear();
      double risk = 0.0;
      for (int id : it->second) {
        if (!cells[id].full) continue;
        bool ok = false;
        for (int from : prev) {
          if (TransitionAllowed(from, id, portal, w.height_tolerance)) {
            ok = true;
            break;
          }
        }
        if (!ok || !SegmentAllowed(id, a, b, lo, hi, w)) continue;
        next.push_back(id);
        const double d = Clearance(id);
        risk = std::max(risk, std::max(0.0, 1.0 - d / w.boundary_range));
      }
      if (next.empty()) return kInf;
      auto cumulative = [count](double u) {
        const double x = count * u;
        const double k = std::floor(x);
        if (std::abs(x - k - 0.5) < kEps) return k + 0.5;
        return std::floor(x + 0.5);
      };
      penalty += (cumulative(hi) - cumulative(lo)) * risk * risk;
      prev.swap(next);
    }
    for (int id : prev) {
      if (TransitionAllowed(id, t.cell_id, b, w.height_tolerance)) {
        return len * (1.0 + w.boundary_weight * penalty / count);
      }
    }
    return kInf;
  }

  double CachedEdgeCost(const SampleNode& a, const SampleNode& b, const PlanningPolicy& w) {
    if (!a.tag || !b.tag) return EdgeCost(a, b, w);
    const std::uint64_t key = (static_cast<std::uint64_t>(a.tag) << 32) | b.tag;
    const auto it = checked_edges.find(key);
    if (it != checked_edges.end()) return it->second;
    const double c = EdgeCost(a, b, w);
    if (checked_edges.size() < 1000000) checked_edges.emplace(key, c);
    return c;
  }

  void Configure(const PlanningPolicy& w) {
    if (!(w.robot_radius >= 0.0 && w.height_tolerance >= 0.0 &&
          w.boundary_range > 0.0 && w.boundary_weight >= 0.0)) {
      throw std::invalid_argument("Invalid PlanningPolicy");
    }
    const double needed = std::max(w.boundary_range, w.robot_radius) + 2.0 * r;
    if (needed / r > 128.0) throw std::invalid_argument("Excessive footprint window");

    if (w.robot_radius != cached_policy.robot_radius ||
        w.height_tolerance != cached_policy.height_tolerance ||
        w.boundary_range != cached_policy.boundary_range ||
        w.boundary_weight != cached_policy.boundary_weight) {
      cached_policy = w;
      checked_edges.clear();
      portal_samples.assign(cells.size(), {});
      portal_sampled.assign(cells.size(), false);
    }
    if (dist_cap != needed) {
      dist_cap = needed;
      for (auto& c : cells) c.boundary_dist = -1.0;
      for (auto& rb : reach_boxes) rb.ready = false;
    }
  }

  SurfaceHit Nearest(const Eigen::Vector3d& p, double tol) const {
    SurfaceHit best;
    double best_dz = kInf;
    const double gx = p.x() / r;
    const double gy = p.y() / r;
    if (!(std::abs(gx) < 1e9 && std::abs(gy) < 1e9 && std::isfinite(p.z()))) return best;
    for (int ix = static_cast<int>(std::floor(gx - kEps));
         ix <= static_cast<int>(std::floor(gx + kEps)); ++ix) {
      for (int iy = static_cast<int>(std::floor(gy - kEps));
           iy <= static_cast<int>(std::floor(gy + kEps)); ++iy) {
        const auto it = columns.find(ColKey(ix, iy));
        if (it == columns.end()) continue;
        for (int id : it->second) {
          const auto h = EvalCellHeight(cells[id], id, p);
          if (h.cell_id < 0) continue;
          const double dz = std::abs(h.z - p.z());
          if (dz <= tol &&
              (dz < best_dz - kEps || (std::abs(dz - best_dz) <= kEps && !h.traversable))) {
            best_dz = dz;
            best = h;
          }
        }
      }
    }
    return best;
  }

  EndpointPlacement CheckEndpointLocked(const Eigen::Vector3d& p, const PlanningPolicy& w) {
    EndpointPlacement res;
    if (!p.allFinite()) {
      res.status = "invalid_endpoint";
      return res;
    }
    Configure(w);
    const auto h = Nearest(p, w.height_tolerance);
    if (!h.traversable) {
      res.status = "no_free_surface";
      return res;
    }
    res.cell_id = h.cell_id;
    res.z = h.z;
    if (!cells[h.cell_id].full) {
      res.status = "unsupported_station";
      return res;
    }
    Eigen::Vector3d q(p.x(), p.y(), h.z);
    res.clearance = DistanceToExterior(h.cell_id, q, std::max(w.robot_radius, w.boundary_range) + r,
                                       marks, visit, bfs_queue, coverage_buf);
    if (!SegmentAllowed(h.cell_id, q, q, 0.0, 1.0, w)) {
      res.status = "insufficient_clearance";
      return res;
    }
    res.status = "ok";
    res.ok = true;
    return res;
  }

  // Reverse 8-connected Dial's geodesic lower-bound distance from goal_cell (O(V+E), zero-heap).
  // Returns true iff start_cell is reachable over cleared cells; populates geo_dist/geo_stamp
  // and sets out_limit_int to the exact admissible lower bound for any unvisited cell.
  bool BuildReverseGeodesic(int start_cell, int goal_cell, double min_clear, int& out_limit_int) {
    out_limit_int = 0;
    if (start_cell == goal_cell) {
      ++geo_gen;
      if (geo_gen == 0) {
        geo_stamp.assign(cells.size(), 0);
        geo_gen = 1;
      }
      geo_stamp[goal_cell] = geo_gen;
      geo_dist[goal_cell] = 0;
      return true;
    }
    ++geo_gen;
    if (geo_gen == 0) {
      geo_stamp.assign(cells.size(), 0);
      geo_gen = 1;
    }
    constexpr int kCard = 10;
    constexpr int kDiag = 14;  // 1.40 * r < sqrt(2) * r = 1.4142 * r -> strictly admissible
    constexpr int kBuckets = 16;
    std::array<std::vector<int>, kBuckets> buckets;
    for (auto& bk : buckets) bk.reserve(64);

    geo_stamp[goal_cell] = geo_gen;
    geo_dist[goal_cell] = 0;
    buckets[0].push_back(goal_cell);

    int cur_d = 0;
    int active = 1;
    bool found_start = false;
    int stop_d = std::numeric_limits<int>::max();

    auto relax = [&](int v, int nd) {
      if (nd > stop_d) return;
      if (geo_stamp[v] != geo_gen || nd < geo_dist[v]) {
        if (v != start_cell && (!cells[v].full || Clearance(v) + kEps < min_clear)) return;
        geo_stamp[v] = geo_gen;
        geo_dist[v] = nd;
        buckets[nd & (kBuckets - 1)].push_back(v);
        ++active;
      }
    };

    while (active > 0) {
      while (buckets[cur_d & (kBuckets - 1)].empty()) {
        ++cur_d;
        if (cur_d > stop_d) {
          out_limit_int = stop_d;
          return found_start;
        }
      }
      auto& bk = buckets[cur_d & (kBuckets - 1)];
      const int u = bk.back();
      bk.pop_back();
      --active;
      if (geo_dist[u] != cur_d) continue;

      if (u == start_cell) {
        found_start = true;
        // Explore a generous +6.0 m buffer beyond start_cell so A* gets exact wall-aware
        // guidance around detours while unvisited cells safely inherit stop_d as lower bound.
        stop_d = cur_d + 60;
      }

      const int ugx = cells[u].gx;
      const int ugy = cells[u].gy;
      for (int nb : cells[u].edges) {
        relax(nb, cur_d + kCard);
        for (int diag : cells[nb].edges) {
          if (std::abs(cells[diag].gx - ugx) == 1 && std::abs(cells[diag].gy - ugy) == 1) {
            relax(diag, cur_d + kDiag);
          }
        }
      }
    }
    out_limit_int = found_start ? stop_d : 0;
    return found_start;
  }

  double CheckEdgeLocked(const Eigen::Vector3d& a, const Eigen::Vector3d& b, const PlanningPolicy& w) {
    Configure(w);
    const auto s = Nearest(a, w.height_tolerance);
    const auto t = Nearest(b, w.height_tolerance);
    if (!s.traversable || !t.traversable || !cells[s.cell_id].full || !cells[t.cell_id].full) {
      return kInf;
    }
    return EdgeCost({a, s.cell_id, 0}, {b, t.cell_id, 0}, w);
  }

  std::vector<Eigen::Vector3d> PlanInternal(Eigen::Vector3d a, Eigen::Vector3d b,
                                            const PlanningPolicy& w, bool refine) {
    Configure(w);
    const auto s = Nearest(a, w.height_tolerance);
    const auto t = Nearest(b, w.height_tolerance);
    if (!s.traversable || !t.traversable || !cells[s.cell_id].full || !cells[t.cell_id].full) {
      return {};
    }
    a.z() = s.z;
    b.z() = t.z;
    if (!SegmentAllowed(s.cell_id, a, a, 0.0, 1.0, w) ||
        !SegmentAllowed(t.cell_id, b, b, 0.0, 1.0, w)) {
      return {};
    }
    const double slack = refine ? (0.75 * r) : (0.50 * r);
    int geo_limit_int = 0;
    if (!BuildReverseGeodesic(s.cell_id, t.cell_id, std::max(0.0, w.robot_radius - slack),
                              geo_limit_int)) {
      if (!refine && w.robot_radius > 0.0) return PlanInternal(a, b, w, true);
      return {};
    }

    const auto deadline = std::chrono::steady_clock::now() +
                          std::chrono::duration<double, std::milli>(w.time_budget_ms);
    int expansions = 0;

    ++plan_gen;
    if (plan_gen == 0) {
      expanded_stamp.assign(cells.size(), 0);
      plan_gen = 1;
    }

    std::vector<SampleNode> nodes = {{a, s.cell_id, 0}, {b, t.cell_id, 0}};
    std::vector<int> next_in_cell = {-1, -1};
    std::vector<int> touched_cells;
    touched_cells.reserve(1024);

    auto link_node = [&](int cid, int nid) {
      if (cell_head[cid] < 0) touched_cells.push_back(cid);
      next_in_cell[nid] = cell_head[cid];
      cell_head[cid] = nid;
    };
    link_node(s.cell_id, 0);
    link_node(t.cell_id, 1);

    auto cleanup_heads = [&]() {
      for (int cid : touched_cells) cell_head[cid] = -1;
    };

    auto heuristic = [&](const SampleNode& sn) -> double {
      const double euclid = (b - sn.point).norm();
      const int di = (geo_stamp[sn.cell_id] == geo_gen) ? geo_dist[sn.cell_id] : geo_limit_int;
      const double geo_lb = std::max(0.0, static_cast<double>(di) * (0.1 * r) - 1.5 * r);
      return std::max(euclid, geo_lb);
    };

    auto generate = [&](int id) {
      if (expanded_stamp[id] == plan_gen) return;
      expanded_stamp[id] = plan_gen;
      auto add = [&](const SampleNode& q) {
        const int nid = static_cast<int>(nodes.size());
        nodes.push_back(q);
        next_in_cell.push_back(-1);
        link_node(id, nid);
      };
      const Eigen::Vector3d c = cells[id].center;
      const double d = Clearance(id);
      const std::uint32_t tag = static_cast<std::uint32_t>(id) * 10U + 1U;
      if (d + kEps >= w.robot_radius && SegmentAllowed(id, c, c, 0.0, 1.0, w)) {
        add({c, id, tag});
      }
      if (!refine || d >= w.robot_radius + 0.75 * r || d + 0.75 * r < w.robot_radius) return;
      if (!portal_sampled[id]) {
        std::uint32_t idx = 0;
        for (double ox : {-0.3, 0.0, 0.3}) {
          for (double oy : {-0.3, 0.0, 0.3}) {
            if (ox == 0.0 && oy == 0.0) continue;
            ++idx;
            Eigen::Vector3d q(c.x() + ox * r, c.y() + oy * r, c.z());
            const auto h = EvalCellHeight(cells[id], id, q);
            if (!h.traversable) continue;
            q.z() = h.z;
            if (SegmentAllowed(id, q, q, 0.0, 1.0, w)) {
              portal_samples[id].push_back({q, id, tag + idx});
            }
          }
        }
        portal_sampled[id] = true;
      }
      for (const auto& q : portal_samples[id]) add(q);
    };

    using QueueItem = std::pair<double, int>;
    std::priority_queue<QueueItem, std::vector<QueueItem>, std::greater<QueueItem>> open;
    std::vector<int> parent(2, -1);
    std::vector<double> g = {0.0, kInf};
    std::vector<bool> closed(2, false);
    open.push({heuristic(nodes[0]), 0});

    int diagonals[8];
    while (!open.empty()) {
      const int u = open.top().second;
      open.pop();
      if (closed[u]) continue;
      closed[u] = true;
      if (u == 1) break;
      if (++expansions > w.max_expansions) {
        hit_expansion_limit = true;
        cleanup_heads();
        return {};
      }
      if ((expansions & 255) == 0 && std::chrono::steady_clock::now() > deadline) {
        hit_timeout = true;
        cleanup_heads();
        return {};
      }
      const int owner = nodes[u].cell_id;

      auto expand = [&](int id) {
        generate(id);
        parent.resize(nodes.size(), -1);
        g.resize(nodes.size(), kInf);
        closed.resize(nodes.size(), false);
        for (int v = cell_head[id]; v >= 0; v = next_in_cell[v]) {
          if (closed[v]) continue;
          if (g[u] + (nodes[v].point - nodes[u].point).norm() >= g[v]) continue;
          const double cost = g[u] + CachedEdgeCost(nodes[u], nodes[v], w);
          if (cost < g[v]) {
            parent[v] = u;
            g[v] = cost;
            open.push({cost + heuristic(nodes[v]), v});
          }
        }
      };

      expand(owner);
      int n_diag = 0;
      const int ogx = cells[owner].gx;
      const int ogy = cells[owner].gy;
      for (int id : cells[owner].edges) {
        expand(id);
        for (int k : cells[id].edges) {
          if (std::abs(cells[k].gx - ogx) != 1 || std::abs(cells[k].gy - ogy) != 1) {
            continue;
          }
          bool dup = false;
          for (int d_i = 0; d_i < n_diag; ++d_i) {
            if (diagonals[d_i] == k) { dup = true; break; }
          }
          if (!dup && n_diag < 8) diagonals[n_diag++] = k;
        }
      }
      for (int d_i = 0; d_i < n_diag; ++d_i) expand(diagonals[d_i]);
    }
    cleanup_heads();

    if (!closed[1]) {
      if (!refine && w.robot_radius > 0.0) return PlanInternal(a, b, w, true);
      return {};
    }

    std::vector<SampleNode> raw;
    for (int u = 1; u >= 0; u = parent[u]) raw.push_back(nodes[u]);
    std::reverse(raw.begin(), raw.end());

    // Cost-preserving shortcutting (Paper Sec. IV-A).
    std::vector<double> prefix_cost(raw.size(), 0.0);
    for (std::size_t i = 1; i < raw.size(); ++i) {
      prefix_cost[i] = prefix_cost[i - 1] + EdgeCost(raw[i - 1], raw[i], w);
      if (!std::isfinite(prefix_cost[i])) return {};
    }
    std::vector<Eigen::Vector3d> out = {a};
    for (std::size_t i = 0; i + 1 < raw.size();) {
      std::size_t j = std::min(i + 32, raw.size() - 1);
      while (j > i + 1 && EdgeCost(raw[i], raw[j], w) > prefix_cost[j] - prefix_cost[i] + 1e-6) {
        --j;
      }
      if ((raw[j].point - out.back()).norm() > kEps) {
        out.push_back(raw[j].point);
      }
      i = j;
    }
    // Rebind & verify public XYZ segments so stacked seams never introduce ambiguity.
    for (std::size_t i = 1; i < out.size(); ++i) {
      if (!std::isfinite(CheckEdgeLocked(out[i - 1], out[i], w))) return {};
    }
    return out;
  }

  std::vector<Eigen::Vector3d> CollectValidContactsLocked(const Eigen::Vector3d& query,
                                                          double max_xy, double max_z,
                                                          const PlanningPolicy& w,
                                                          int max_count) {
    Configure(w);
    std::vector<Eigen::Vector3d> result;
    if (!query.allFinite() || max_xy < 0.0 || max_z < 0.0) return result;
    const auto exact = CheckEndpointLocked(query, w);
    if (exact.ok) {
      result.emplace_back(query.x(), query.y(), exact.z);
      if (static_cast<int>(result.size()) >= max_count) return result;
    }

    struct Cand {
      double dxy = 0.0;
      double dz = 0.0;
      Eigen::Vector3d pt;
    };
    std::vector<Cand> cands;
    const double step = 0.5 * r;
    const int n = static_cast<int>(std::ceil(max_xy / step));
    for (int ix = -n; ix <= n; ++ix) {
      for (int iy = -n; iy <= n; ++iy) {
        if (ix == 0 && iy == 0) continue;
        const double ox = ix * step;
        const double oy = iy * step;
        const double dxy = std::hypot(ox, oy);
        if (dxy > max_xy + kEps) continue;
        const Eigen::Vector3d q(query.x() + ox, query.y() + oy, query.z());
        const auto h = Nearest(q, std::max(max_z, w.height_tolerance));
        if (!h.traversable || !cells[h.cell_id].full) continue;
        const double dz = std::abs(h.z - query.z());
        if (dz > max_z + kEps) continue;
        const Eigen::Vector3d pt(q.x(), q.y(), h.z);
        if (SegmentAllowed(h.cell_id, pt, pt, 0.0, 1.0, w)) {
          cands.push_back({dxy, dz, pt});
        }
      }
    }
    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
      if (std::abs(a.dxy - b.dxy) > 1e-6) return a.dxy < b.dxy;
      return a.dz < b.dz;
    });
    for (const auto& c : cands) {
      result.push_back(c.pt);
      if (static_cast<int>(result.size()) >= max_count) break;
    }
    return result;
  }
};

SurfacePlanner::SurfacePlanner(Surface surface)
    : impl_(std::make_unique<Impl>(std::move(surface))) {}

SurfacePlanner::~SurfacePlanner() = default;

const Surface& SurfacePlanner::surface() const { return impl_->surface; }

void SurfacePlanner::PrewarmClearance(const PlanningPolicy& policy) {
  std::lock_guard<std::mutex> lock(impl_->plan_mutex);
  impl_->Configure(policy);
  const int nc = static_cast<int>(impl_->cells.size());
  const double cap = impl_->dist_cap;
#pragma omp parallel
  {
    std::vector<std::uint64_t> local_marks(static_cast<std::size_t>(nc), 0);
    std::uint64_t local_visit = 0;
    std::vector<int> local_queue;
    local_queue.reserve(256);
    std::vector<double> local_cov;
#pragma omp for schedule(dynamic, 128)
    for (int i = 0; i < nc; ++i) {
      auto& c = impl_->cells[i];
      if (!c.full || c.boundary_dist >= 0.0) continue;
      c.boundary_dist = impl_->DistanceToExterior(i, c.center, cap, local_marks,
                                                  local_visit, local_queue, local_cov);
    }
  }
}

SurfaceHit SurfacePlanner::Query(const Eigen::Vector3d& p, double height_tolerance) const {
  return impl_->Nearest(p, height_tolerance);
}

bool SurfacePlanner::QueryInteriorBridge(const Eigen::Vector3d& p, double height_tolerance,
                                         double& bridged_z) const {
  const auto cur = impl_->Nearest(p, height_tolerance);
  if (cur.cell_id >= 0) return false;  // Already mapped (either traversable or blocked) -> never override.
  const double res = impl_->r;
  const int limit = std::min(2, static_cast<int>(std::floor(0.20 / res + 1e-6)));
  if (limit < 1) return false;

  const int gx0 = static_cast<int>(std::floor(p.x() / res));
  const int gy0 = static_cast<int>(std::floor(p.y() / res));
  double z_min = kInf;
  double z_max = -kInf;
  double z_sum = 0.0;

  constexpr int kDirs[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
  for (const auto& dir : kDirs) {
    bool found = false;
    for (int step = 1; step <= limit; ++step) {
      const Eigen::Vector3d probe((gx0 + dir[0] * step + 0.5) * res,
                                  (gy0 + dir[1] * step + 0.5) * res, p.z());
      const auto h = impl_->Nearest(probe, height_tolerance);
      if (h.traversable) {
        z_min = std::min(z_min, h.z);
        z_max = std::max(z_max, h.z);
        z_sum += h.z;
        found = true;
        break;
      }
      if (h.cell_id >= 0) {
        return false;  // Blocked obstacle cell encountered -> never bridge across obstacles.
      }
    }
    if (!found) return false;  // Open boundary / cliff / large void -> never bridge!
  }
  if (z_max - z_min > 0.04) return false;  // Must be coplanar flat floor on all 4 sides.
  bridged_z = 0.25 * z_sum;
  return true;
}

bool SurfacePlanner::MatchesStepLinkRiser(const Eigen::Vector3d& p, double expected_z,
                                          double height_tolerance, double obs_tolerance,
                                          double edge_tolerance) const {
  if (impl_->step_risers.empty()) return false;
  const double res = impl_->r;
  const int gx = static_cast<int>(std::floor(p.x() / res));
  const int gy = static_cast<int>(std::floor(p.y() / res));
  const auto it = impl_->step_risers.find(ColKey(gx, gy));
  if (it == impl_->step_risers.end()) return false;
  for (const auto& re : it->second) {
    const double coord = (re.axis == 0) ? p.x() : p.y();
    if (std::abs(coord - re.boundary_coord) > edge_tolerance) continue;
    if (std::min(std::abs(re.z_low - expected_z), std::abs(re.z_high - expected_z)) >
        height_tolerance) {
      continue;
    }
    if (p.z() >= re.z_low - obs_tolerance && p.z() <= re.z_high + obs_tolerance) {
      return true;
    }
  }
  return false;
}

std::vector<double> SurfacePlanner::QueryAllHeights(double x, double y) const {
  std::vector<double> zs;
  const double gx = x / impl_->r;
  const double gy = y / impl_->r;
  if (!(std::abs(gx) < 1e9 && std::abs(gy) < 1e9)) return zs;
  const Eigen::Vector3d p(x, y, 0.0);
  for (int ix = static_cast<int>(std::floor(gx - kEps));
       ix <= static_cast<int>(std::floor(gx + kEps)); ++ix) {
    for (int iy = static_cast<int>(std::floor(gy - kEps));
         iy <= static_cast<int>(std::floor(gy + kEps)); ++iy) {
      const auto it = impl_->columns.find(ColKey(ix, iy));
      if (it == impl_->columns.end()) continue;
      for (int id : it->second) {
        const auto h = EvalCellHeight(impl_->cells[id], id, p);
        if (h.traversable) zs.push_back(h.z);
      }
    }
  }
  std::sort(zs.begin(), zs.end());
  std::vector<double> unique_z;
  for (double z : zs) {
    if (unique_z.empty() || std::abs(z - unique_z.back()) > 0.05) {
      unique_z.push_back(z);
    }
  }
  return unique_z;
}

void SurfacePlanner::QueryBatch(const std::vector<Eigen::Vector3d>& points, double height_tolerance,
                                std::vector<double>& heights, std::vector<int>* cell_ids) const {
  const std::size_t n = points.size();
  heights.assign(n, kNan);
  if (cell_ids) cell_ids->assign(n, -1);
  for (std::size_t i = 0; i < n; ++i) {
    const auto h = impl_->Nearest(points[i], height_tolerance);
    if (h.traversable) {
      heights[i] = h.z;
      if (cell_ids) (*cell_ids)[i] = h.cell_id;
    }
  }
}

double SurfacePlanner::CheckEdgeCost(const Eigen::Vector3d& a, const Eigen::Vector3d& b,
                                     const PlanningPolicy& policy) {
  std::lock_guard<std::mutex> lock(impl_->plan_mutex);
  return impl_->CheckEdgeLocked(a, b, policy);
}

EndpointPlacement SurfacePlanner::CheckEndpoint(const Eigen::Vector3d& p,
                                                const PlanningPolicy& policy) {
  std::lock_guard<std::mutex> lock(impl_->plan_mutex);
  return impl_->CheckEndpointLocked(p, policy);
}

GoalResolution SurfacePlanner::ResolveGoal(const Eigen::Vector3d& query, double max_snap_z,
                                           const PlanningPolicy& policy,
                                           bool is_2d, double hint_z) {
  std::lock_guard<std::mutex> lock(impl_->plan_mutex);
  GoalResolution out;
  if (!std::isfinite(query.x()) || !std::isfinite(query.y()) ||
      (!is_2d && !std::isfinite(query.z())) || !std::isfinite(max_snap_z) || max_snap_z < 0.0) {
    out.status = "invalid_endpoint";
    return out;
  }
  impl_->Configure(policy);
  const double gx = query.x() / impl_->r;
  const double gy = query.y() / impl_->r;
  if (!(std::abs(gx) < 1e9 && std::abs(gy) < 1e9)) {
    out.status = "invalid_endpoint";
    return out;
  }
  const double ref_z = is_2d ? hint_z : query.z();
  struct Cand {
    SurfaceHit hit;
    double dz = 0.0;
  };
  std::vector<Cand> cands;
  const Eigen::Vector3d probe(query.x(), query.y(), ref_z);
  for (int ix = static_cast<int>(std::floor(gx - kEps));
       ix <= static_cast<int>(std::floor(gx + kEps)); ++ix) {
    for (int iy = static_cast<int>(std::floor(gy - kEps));
         iy <= static_cast<int>(std::floor(gy + kEps)); ++iy) {
      const auto it = impl_->columns.find(ColKey(ix, iy));
      if (it == impl_->columns.end()) continue;
      for (int id : it->second) {
        const auto h = EvalCellHeight(impl_->cells[id], id, probe);
        if (h.cell_id < 0) continue;
        const double dz = std::abs(h.z - ref_z);
        if (!is_2d && dz > max_snap_z + kEps) continue;
        cands.push_back({h, dz});
      }
    }
  }
  if (cands.empty()) {
    out.status = "no_free_surface";
    return out;
  }
  std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
    if (std::abs(a.dz - b.dz) > kEps) return a.dz < b.dz;
    return !a.hit.traversable && b.hit.traversable;
  });
  // If the nearest surface at this XY is explicitly blocked, never jump past it onto another floor.
  if (!cands.front().hit.traversable && (is_2d || cands.front().dz <= std::min(max_snap_z, policy.height_tolerance) + kEps)) {
    out.status = "blocked_surface";
    out.cell_id = cands.front().hit.cell_id;
    out.resolved = Eigen::Vector3d(query.x(), query.y(), cands.front().hit.z);
    out.dz = cands.front().hit.z - ref_z;
    return out;
  }
  std::string best_fail = "no_free_surface";
  for (const auto& c : cands) {
    if (!c.hit.traversable) {
      if (best_fail == "no_free_surface") best_fail = "blocked_surface";
      continue;
    }
    const Eigen::Vector3d snapped(query.x(), query.y(), c.hit.z);
    const auto ep = impl_->CheckEndpointLocked(snapped, policy);
    if (ep.ok) {
      out.ok = true;
      out.status = "ok";
      out.resolved = Eigen::Vector3d(query.x(), query.y(), ep.z);
      out.cell_id = ep.cell_id;
      out.dz = ep.z - ref_z;
      out.clearance = ep.clearance;
      return out;
    }
    best_fail = ep.status;
    out.cell_id = ep.cell_id;
    out.clearance = ep.clearance;
    out.resolved = snapped;
    out.dz = c.hit.z - ref_z;
    // Do not skip a close non-compliant layer to jump to a far-away floor.
    break;
  }
  out.status = best_fail;
  return out;
}

bool SurfacePlanner::SuggestContact(const Eigen::Vector3d& query, double max_xy, double max_z,
                                    const PlanningPolicy& policy, Eigen::Vector3d& suggested) {
  std::lock_guard<std::mutex> lock(impl_->plan_mutex);
  const auto cands = impl_->CollectValidContactsLocked(query, max_xy, max_z, policy, 1);
  if (cands.empty()) return false;
  suggested = cands.front();
  return true;
}

std::vector<Eigen::Vector3d> SurfacePlanner::Plan(const Eigen::Vector3d& start,
                                                  const Eigen::Vector3d& goal,
                                                  const PlanningPolicy& policy) {
  std::lock_guard<std::mutex> lock(impl_->plan_mutex);
  return impl_->PlanInternal(start, goal, policy, false);
}

std::vector<Eigen::Vector3d> SurfacePlanner::PlanInGoalRegion(
    const Eigen::Vector3d& start, const Eigen::Vector3d& goal, double max_xy, double max_z,
    const PlanningPolicy& policy, Eigen::Vector3d* actual_goal, int max_candidates) {
  std::lock_guard<std::mutex> lock(impl_->plan_mutex);
  const auto cands = impl_->CollectValidContactsLocked(goal, max_xy, max_z, policy,
                                                       std::max(1, max_candidates));
  for (const auto& g : cands) {
    auto route = impl_->PlanInternal(start, g, policy, false);
    if (route.size() >= 2) {
      if (actual_goal) *actual_goal = route.back();
      return route;
    }
  }
  return {};
}

PlanDiagnosis SurfacePlanner::Diagnose(const Eigen::Vector3d& start, const Eigen::Vector3d& goal,
                                       const PlanningPolicy& policy) {
  std::lock_guard<std::mutex> lock(impl_->plan_mutex);
  const auto t0 = std::chrono::steady_clock::now();
  PlanDiagnosis diag;
  impl_->hit_timeout = false;
  impl_->hit_expansion_limit = false;
  diag.start = impl_->CheckEndpointLocked(start, policy);
  diag.goal = impl_->CheckEndpointLocked(goal, policy);
  if (!diag.start.ok) {
    diag.status = diag.start.status;
  } else if (!diag.goal.ok) {
    diag.status = diag.goal.status;
  } else {
    diag.route = impl_->PlanInternal(start, goal, policy, false);
    if (diag.route.size() >= 2) {
      diag.ok = true;
      diag.point_path_exists = true;
      diag.status = "ok";
    } else if (impl_->hit_timeout) {
      diag.status = "search_timeout";
    } else if (impl_->hit_expansion_limit) {
      diag.status = "search_expansion_limit";
    } else {
      PlanningPolicy pt_pol = policy;
      pt_pol.robot_radius = 0.0;
      const auto pt_route = impl_->PlanInternal(start, goal, pt_pol, false);
      diag.point_path_exists = pt_route.size() >= 2;
      if (impl_->hit_timeout) diag.status = "search_timeout";
      else if (impl_->hit_expansion_limit) diag.status = "search_expansion_limit";
      else diag.status = diag.point_path_exists ? "footprint_search_failed" : "point_search_failed";
    }
  }
  diag.plan_ms = std::chrono::duration<double, std::milli>(
                     std::chrono::steady_clock::now() - t0)
                     .count();
  return diag;
}

bool SurfacePlanner::SnapToTraversable(const Eigen::Vector3d& query, double search_radius_xy,
                                       double z_tol, Eigen::Vector3d& snapped,
                                       double min_clearance) const {
  const auto direct = impl_->Nearest(query, z_tol);
  if (direct.traversable && impl_->cells[direct.cell_id].full) {
    const double d = impl_->cells[direct.cell_id].boundary_dist;
    if (min_clearance <= 0.0 || (d >= 0.0 && d + kEps >= min_clearance)) {
      snapped = Eigen::Vector3d(query.x(), query.y(), direct.z);
      return true;
    }
  }
  const int r_cells = static_cast<int>(std::ceil(search_radius_xy / impl_->r));
  const int cx = static_cast<int>(std::floor(query.x() / impl_->r));
  const int cy = static_cast<int>(std::floor(query.y() / impl_->r));
  double best_clear_score = kInf;
  Eigen::Vector3d best_clear = query;
  bool found_clear = false;
  double best_any_score = kInf;
  Eigen::Vector3d best_any = query;
  bool found_any = false;
  for (int dx = -r_cells; dx <= r_cells; ++dx) {
    for (int dy = -r_cells; dy <= r_cells; ++dy) {
      const auto it = impl_->columns.find(ColKey(cx + dx, cy + dy));
      if (it == impl_->columns.end()) continue;
      for (int id : it->second) {
        const auto& c = impl_->cells[id];
        if (!c.full) continue;
        const double dxy = std::hypot(c.center.x() - query.x(), c.center.y() - query.y());
        const double dz = std::abs(c.center.z() - query.z());
        if (dxy > search_radius_xy || dz > z_tol) continue;
        const double score = dxy + 0.5 * dz;
        if (score < best_any_score) {
          best_any_score = score;
          best_any = c.center;
          found_any = true;
        }
        if (min_clearance > 0.0 && c.boundary_dist >= 0.0 &&
            c.boundary_dist + kEps >= min_clearance && score < best_clear_score) {
          best_clear_score = score;
          best_clear = c.center;
          found_clear = true;
        }
      }
    }
  }
  if (found_clear) {
    snapped = best_clear;
    return true;
  }
  if (found_any) {
    snapped = best_any;
    return true;
  }
  return false;
}

std::vector<Eigen::Vector3d> SurfacePlanner::PlanWithFallback(
    const Eigen::Vector3d& start, const Eigen::Vector3d& goal,
    const PlanningPolicy& nominal_policy, double min_fallback_radius, double* used_radius) {
  std::vector<double> radii = {nominal_policy.robot_radius};
  if (min_fallback_radius > 0.0 && min_fallback_radius < nominal_policy.robot_radius - 1e-3) {
    if (nominal_policy.robot_radius > 0.22 && min_fallback_radius < 0.20) {
      radii.push_back(0.20);
    }
    radii.push_back(min_fallback_radius);
  }
  // Pass 1: Strict same-floor vertical guard (|dz| <= height_tolerance = 0.16 m) before any vertical drop.
  for (double rad : radii) {
    PlanningPolicy p = nominal_policy;
    p.robot_radius = rad;
    // Fast path 1a: exact endpoints.
    auto path = Plan(start, goal, p);
    if (path.size() >= 2) {
      if (used_radius) *used_radius = rad;
      return path;
    }
    // Fast path 1b: strict same-floor single-goal snap (avoids expensive multi-goal region scan when
    // the nearest same-floor cleared cell is directly reachable, e.g. 40 ms vs 2000 ms on large loops).
    Eigen::Vector3d s = start, g = goal;
    const bool s_ok = SnapToTraversable(start, 0.45, p.height_tolerance, s, rad);
    const bool g_ok = SnapToTraversable(goal, 0.45, p.height_tolerance, g, rad);
    if (s_ok && g_ok) {
      path = Plan(s, g, p);
      if (path.size() >= 2) {
        if (used_radius) *used_radius = rad;
        return path;
      }
    }
    // Exhaustive same-floor fallback 1c: multi-cell goal-region search if single-snap cell was blocked/cut off.
    if (s_ok) {
      path = PlanInGoalRegion(s, goal, 0.45, p.height_tolerance, p);
      if (path.size() >= 2) {
        if (used_radius) *used_radius = rad;
        return path;
      }
    }
  }
  // Pass 2: Legacy degraded-map fallback (bounded +0.16 m extra vertical tolerance, callers must inspect actual goal Z).
  for (double rad : radii) {
    PlanningPolicy p = nominal_policy;
    p.robot_radius = rad;
    Eigen::Vector3d s = start, g = goal;
    SnapToTraversable(start, 0.45, p.height_tolerance + 0.16, s, rad);
    SnapToTraversable(goal, 0.45, p.height_tolerance + 0.16, g, rad);
    auto path = Plan(s, g, p);
    if (path.size() >= 2) {
      if (used_radius) *used_radius = rad;
      return path;
    }
  }
  return {};
}

std::vector<double> SurfacePlanner::ComputeArcLengths(const std::vector<Eigen::Vector3d>& path) {
  std::vector<double> arc(path.size(), 0.0);
  for (std::size_t i = 1; i < path.size(); ++i) {
    arc[i] = arc[i - 1] + std::hypot(path[i].x() - path[i - 1].x(),
                                     path[i].y() - path[i - 1].y());
  }
  return arc;
}

std::vector<Eigen::Vector3d> SurfacePlanner::DensifyPath(const std::vector<Eigen::Vector3d>& path,
                                                         double max_step_xy) {
  if (path.size() < 2 || max_step_xy <= 0.0) return path;
  std::vector<Eigen::Vector3d> out;
  out.reserve(path.size() * 4);
  for (std::size_t i = 0; i + 1 < path.size(); ++i) {
    const auto& a = path[i];
    const auto& b = path[i + 1];
    const double dxy = std::hypot(b.x() - a.x(), b.y() - a.y());
    const int n = std::max(1, static_cast<int>(std::ceil(dxy / max_step_xy)));
    for (int k = 0; k < n; ++k) {
      out.push_back(Lerp(a, b, static_cast<double>(k) / n));
    }
  }
  out.push_back(path.back());
  return out;
}

RouteProjection SurfacePlanner::ProjectPoint(const Eigen::Vector3d& p,
                                             const std::vector<Eigen::Vector3d>& path,
                                             const std::vector<double>* precomputed_arc,
                                             bool prefer_3d_metric) {
  RouteProjection best;
  best.dist_sq = kInf;
  if (path.size() < 2) {
    if (!path.empty()) {
      best.foot = path.front();
      best.dist_sq = (p - path.front()).squaredNorm();
    }
    return best;
  }

  double best_primary = kInf;
  double best_dz2 = kInf;
  double acc_s = 0.0;
  for (std::size_t i = 0; i + 1 < path.size(); ++i) {
    const Eigen::Vector3d& a = path[i];
    const Eigen::Vector3d& b = path[i + 1];
    const double dx = b.x() - a.x();
    const double dy = b.y() - a.y();
    const double dz = b.z() - a.z();
    const double len2_xy = dx * dx + dy * dy;
    const double seg_xy = std::sqrt(len2_xy);
    const double t = len2_xy > 1e-12
                         ? std::clamp(((p.x() - a.x()) * dx + (p.y() - a.y()) * dy) / len2_xy, 0.0, 1.0)
                         : 0.0;
    const double qx = a.x() + t * dx;
    const double qy = a.y() + t * dy;
    const double qz = a.z() + t * dz;
    const double dxy2 = (p.x() - qx) * (p.x() - qx) + (p.y() - qy) * (p.y() - qy);
    const double dz2 = (p.z() - qz) * (p.z() - qz);
    const double primary = prefer_3d_metric ? (dxy2 + dz2) : dxy2;
    if (primary < best_primary - 1e-10 ||
        (std::abs(primary - best_primary) <= 1e-10 && dz2 < best_dz2)) {
      best_primary = primary;
      best_dz2 = dz2;
      best.dist_sq = dxy2 + dz2;
      best.foot = Eigen::Vector3d(qx, qy, qz);
      const double s0 = precomputed_arc ? (*precomputed_arc)[i] : acc_s;
      best.s = s0 + t * seg_xy;
      best.u = seg_xy > 1e-9 ? (-(p.x() - qx) * dy + (p.y() - qy) * dx) / seg_xy : 0.0;
    }
    acc_s += seg_xy;
  }
  return best;
}

}  // namespace tgs_core
