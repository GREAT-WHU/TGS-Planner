#include "tgs_core/online_fusion.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <unordered_set>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>

namespace tgs_core {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = 3.14159265358979323846;

inline std::uint64_t Hash2D(std::int32_t x, std::int32_t y) {
  return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(x)) << 32) |
         static_cast<std::uint32_t>(y);
}

inline std::uint64_t Hash3D(std::int32_t x, std::int32_t y, std::int32_t z) {
  const std::uint64_t ux = static_cast<std::uint32_t>(x) & 0x1FFFFFU;
  const std::uint64_t uy = static_cast<std::uint32_t>(y) & 0x1FFFFFU;
  const std::uint64_t uz = static_cast<std::uint32_t>(z) & 0x1FFFFFU;
  return (ux << 42) | (uy << 21) | uz;
}

Eigen::Matrix3d RotvecToMatrix(const Eigen::Vector3d& rotvec) {
  const double theta = rotvec.norm();
  if (theta < 1e-12) return Eigen::Matrix3d::Identity();
  const Eigen::Vector3d k = rotvec / theta;
  Eigen::Matrix3d K;
  K << 0.0, -k.z(), k.y(),
       k.z(), 0.0, -k.x(),
       -k.y(), k.x(), 0.0;
  return Eigen::Matrix3d::Identity() + std::sin(theta) * K + (1.0 - std::cos(theta)) * (K * K);
}

double MedianOf(std::vector<double> vals) {
  if (vals.empty()) return 0.0;
  const std::size_t mid = vals.size() / 2;
  std::nth_element(vals.begin(), vals.begin() + mid, vals.end());
  if (vals.size() % 2 == 1) return vals[mid];
  const double hi = vals[mid];
  const double lo = *std::max_element(vals.begin(), vals.begin() + mid);
  return 0.5 * (lo + hi);
}

double QuantileOf(std::vector<double>& vals, double q) {
  if (vals.empty()) return kNan;
  std::sort(vals.begin(), vals.end());
  const double pos = std::clamp(q, 0.0, 1.0) * static_cast<double>(vals.size() - 1);
  const std::size_t lo = static_cast<std::size_t>(std::floor(pos));
  const std::size_t hi = std::min(vals.size() - 1, lo + 1);
  const double frac = pos - static_cast<double>(lo);
  return vals[lo] * (1.0 - frac) + vals[hi] * frac;
}

struct FastPolyline {
  struct Seg {
    double ax, ay, az, dx, dy, dz, len_xy, inv_len2_xy, inv_len_xy, s0;
  };
  std::vector<Seg> segs;

  void Build(const std::vector<Eigen::Vector3d>& path, const std::vector<double>& arc) {
    segs.clear();
    if (path.size() < 2) return;
    segs.reserve(path.size() - 1);
    for (std::size_t i = 0; i + 1 < path.size(); ++i) {
      const double dx = path[i + 1].x() - path[i].x();
      const double dy = path[i + 1].y() - path[i].y();
      const double dz = path[i + 1].z() - path[i].z();
      const double l2 = dx * dx + dy * dy;
      const double l = std::sqrt(l2);
      segs.push_back({path[i].x(), path[i].y(), path[i].z(), dx, dy, dz, l,
                      l2 > 1e-12 ? 1.0 / l2 : 0.0, l > 1e-9 ? 1.0 / l : 0.0, arc[i]});
    }
  }

  RouteProjection Project(const Eigen::Vector3d& p) const {
    RouteProjection best;
    best.dist_sq = kInf;
    if (segs.empty()) return best;

    auto eval_seg = [&](std::size_t idx) {
      const auto& s = segs[idx];
      // Longitudinal parameter t is computed in 2D XY to preserve vertical stair riser
      // localization, while winning-segment selection uses 3D distance to prevent
      // cross-floor / cross-flight mis-association on stacked U-turn stairwells.
      const double t = s.inv_len2_xy > 0.0
                           ? std::clamp(((p.x() - s.ax) * s.dx + (p.y() - s.ay) * s.dy) * s.inv_len2_xy, 0.0, 1.0)
                           : 0.0;
      const double qx = s.ax + t * s.dx;
      const double qy = s.ay + t * s.dy;
      const double qz = s.az + t * s.dz;
      const double ex = p.x() - qx;
      const double ey = p.y() - qy;
      const double ez = p.z() - qz;
      const double d3 = ex * ex + ey * ey + ez * ez;
      if (d3 < best.dist_sq) {
        best.dist_sq = d3;
        best.foot = Eigen::Vector3d(qx, qy, qz);
        best.s = s.s0 + t * s.len_xy;
        best.u = (-ex * s.dy + ey * s.dx) * s.inv_len_xy;
      }
    };

    const std::size_t m = segs.size();
    if (m <= 36) {
      for (std::size_t i = 0; i < m; ++i) eval_seg(i);
      return best;
    }
    // 3D coarse-to-fine search: evaluate every 4th segment in 3D, refine around top-3 candidates.
    std::size_t best1 = 0, best2 = 0, best3 = 0;
    double d1 = kInf, d2 = kInf, d3_min = kInf;
    constexpr std::size_t kStride = 4;
    for (std::size_t i = 0; i < m; i += kStride) {
      const auto& s = segs[i];
      const double ex = p.x() - (s.ax + 0.5 * s.dx);
      const double ey = p.y() - (s.ay + 0.5 * s.dy);
      const double ez = p.z() - (s.az + 0.5 * s.dz);
      const double d = ex * ex + ey * ey + ez * ez;
      if (d < d1) {
        d3_min = d2; best3 = best2;
        d2 = d1; best2 = best1;
        d1 = d; best1 = i;
      } else if (d < d2) {
        d3_min = d2; best3 = best2;
        d2 = d; best2 = i;
      } else if (d < d3_min) {
        d3_min = d; best3 = i;
      }
    }
    eval_seg(m - 1);
    auto refine = [&](std::size_t c) {
      const std::size_t lo = c > kStride ? c - kStride : 0;
      const std::size_t hi = std::min(m, c + kStride + 1);
      for (std::size_t i = lo; i < hi; ++i) eval_seg(i);
    };
    refine(best1);
    if (best2 != best1) refine(best2);
    if (best3 != best1 && best3 != best2) refine(best3);
    return best;
  }
};

double InterpRouteZ(const std::vector<double>& arc, const std::vector<Eigen::Vector3d>& route, double s) {
  if (arc.empty()) return 0.0;
  if (s <= arc.front()) return route.front().z();
  if (s >= arc.back()) return route.back().z();
  const auto it = std::upper_bound(arc.begin(), arc.end(), s);
  const std::size_t hi = static_cast<std::size_t>(it - arc.begin());
  const std::size_t lo = hi - 1;
  const double span = arc[hi] - arc[lo];
  const double t = span > 1e-9 ? (s - arc[lo]) / span : 0.0;
  return route[lo].z() + t * (route[hi].z() - route[lo].z());
}

// 1D MSAC mode estimator for vertical bias b_z fallback.
std::pair<double, int> Estimate1DMode(const std::vector<double>& y, double max_abs_bz,
                                      double tau_in, bool has_prev, double prev_bz,
                                      std::vector<std::uint8_t>& inliers_out) {
  inliers_out.assign(y.size(), 0);
  if (y.empty()) return {0.0, 0};
  std::vector<double> cands;
  cands.reserve(32);
  cands.push_back(0.0);
  cands.push_back(std::clamp(MedianOf(y), -max_abs_bz, max_abs_bz));
  if (has_prev) cands.push_back(std::clamp(prev_bz, -max_abs_bz, max_abs_bz));
  for (int i = 0; i < 29; ++i) {
    cands.push_back(-max_abs_bz + (2.0 * max_abs_bz * i) / 28.0);
  }
  const double tau = std::max(tau_in, 0.025);
  const double inv_tau2 = 1.0 / (tau * tau);
  double best_score = -1.0;
  double best_b = 0.0;
  for (double b : cands) {
    double score = 0.0;
    for (double v : y) {
      const double e = v - b;
      const double w = 1.0 - e * e * inv_tau2;
      if (w > 0.0) score += w;
    }
    if (score > best_score) {
      best_score = score;
      best_b = b;
    }
  }
  std::vector<double> inl_vals;
  for (double v : y) {
    if (std::abs(v - best_b) <= tau) inl_vals.push_back(v);
  }
  if (inl_vals.size() >= 5) {
    best_b = std::clamp(MedianOf(inl_vals), -max_abs_bz, max_abs_bz);
  }
  int cnt = 0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    if (std::abs(y[i] - best_b) <= tau) {
      inliers_out[i] = 1;
      ++cnt;
    }
  }
  return {best_b, cnt};
}

// Fit overlapping route-spanning SVD planes h_hat(x, y) (Paper Sec. IV-B).
std::vector<double> FitSlidingPlanes(const std::vector<Eigen::Vector3d>& cloud,
                                     const std::vector<RouteProjection>& proj,
                                     const std::vector<double>& residual,
                                     double svd_lateral_limit,
                                     const std::vector<Eigen::Vector3d>* extra_pts = nullptr,
                                     const std::vector<RouteProjection>* extra_proj = nullptr,
                                     const std::vector<double>* extra_res = nullptr) {
  std::vector<double> plane(cloud.size(), kNan);

  // Collect all candidate samples (current frame + optional short history) indexed by 0.25m station.
  struct FitSample {
    Eigen::Vector3d p;
    double s;
    double u;
  };
  std::unordered_map<int, std::vector<FitSample>> by_station;
  std::vector<int> active_stations;

  auto ingest = [&](const std::vector<Eigen::Vector3d>& pts,
                    const std::vector<RouteProjection>& pr,
                    const std::vector<double>& res, bool record_active) {
    for (std::size_t i = 0; i < pts.size(); ++i) {
      if (!std::isfinite(res[i]) || std::abs(res[i]) >= 0.05 ||
          std::abs(pr[i].u) >= svd_lateral_limit) {
        continue;
      }
      const int st = static_cast<int>(std::floor(pr[i].s / 0.25));
      auto& vec = by_station[st];
      if (record_active && vec.empty()) active_stations.push_back(st);
      vec.push_back({pts[i], pr[i].s, pr[i].u});
    }
  };

  ingest(cloud, proj, residual, true);
  if (extra_pts && extra_proj && extra_res) {
    ingest(*extra_pts, *extra_proj, *extra_res, false);
  }

  // Fit one plane per active station using samples within |s - (k+0.5)*0.25| < 0.32 m.
  struct StationPlane {
    Eigen::Vector3d center;
    Eigen::Vector3d normal;
    double u_min = 0.0;
    double u_max = 0.0;
    bool valid = false;
  };
  std::unordered_map<int, StationPlane> fitted;
  std::vector<Eigen::Vector3d> window_pts;

  for (int k : active_stations) {
    const double s_mid = (static_cast<double>(k) + 0.5) * 0.25;
    window_pts.clear();
    double u_min = kInf;
    double u_max = -kInf;
    for (int dk = -2; dk <= 2; ++dk) {
      const auto it = by_station.find(k + dk);
      if (it == by_station.end()) continue;
      for (const auto& smp : it->second) {
        if (std::abs(smp.s - s_mid) < 0.32) {
          window_pts.push_back(smp.p);
          u_min = std::min(u_min, smp.u);
          u_max = std::max(u_max, smp.u);
        }
      }
    }
    if (window_pts.size() < 12) continue;
    if (u_min > -0.18 || u_max < 0.18 || (u_max - u_min) < 0.50) continue;

    Eigen::Vector3d center = Eigen::Vector3d::Zero();
    for (const auto& q : window_pts) center += q;
    center /= static_cast<double>(window_pts.size());

    Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
    for (const auto& q : window_pts) {
      const Eigen::Vector3d d = q - center;
      cov.noalias() += d * d.transpose();
    }
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(cov);
    if (eig.info() != Eigen::Success) continue;
    // Eigenvalues are sorted ascending: lambda_0 <= lambda_1 <= lambda_2.
    const double s0 = std::sqrt(std::max(0.0, eig.eigenvalues()(0)));
    const double s1 = std::sqrt(std::max(0.0, eig.eigenvalues()(1)));
    const Eigen::Vector3d normal = eig.eigenvectors().col(0);
    if (std::abs(normal.z()) < 0.80 || s1 < 0.04 ||
        s0 > 0.022 * std::sqrt(static_cast<double>(window_pts.size()))) {
      continue;
    }
    fitted[k] = {center, normal, u_min, u_max, true};
  }

  for (std::size_t i = 0; i < cloud.size(); ++i) {
    const int k = static_cast<int>(std::floor(proj[i].s / 0.25));
    const auto it = fitted.find(k);
    if (it == fitted.end() || !it->second.valid) continue;
    const auto& pl = it->second;
    if (proj[i].u < pl.u_min || proj[i].u > pl.u_max) continue;
    plane[i] = pl.center.z() -
               ((cloud[i].x() - pl.center.x()) * pl.normal.x() +
                (cloud[i].y() - pl.center.y()) * pl.normal.y()) /
                   pl.normal.z();
  }
  return plane;
}

// 2D PCA verified stair risers R_live (Paper Sec. IV-B / measured_risers.py exact C++17 port).
std::vector<std::uint8_t> DetectVerifiedRisers(
    const std::vector<Eigen::Vector3d>& cloud,
    const std::vector<RouteProjection>& proj,
    const std::vector<double>& h_prior,
    const std::vector<std::uint8_t>& flat_mask,
    double tolerance,
    double max_step,
    const std::vector<Eigen::Vector3d>* extra_pts = nullptr,
    const std::vector<RouteProjection>* extra_proj = nullptr,
    const std::vector<double>* extra_h = nullptr) {
  std::vector<std::uint8_t> riser_mask(cloud.size(), 0);

  // Build combined point view (current + optional history) for robust sparse-LiDAR PCA fitting.
  struct RiserSample {
    Eigen::Vector3d p;
    double s;
    double u;
    double h;
  };
  std::vector<RiserSample> all;
  all.reserve(cloud.size() + (extra_pts ? extra_pts->size() : 0));

  for (std::size_t i = 0; i < cloud.size(); ++i) {
    if (!flat_mask[i] && std::isfinite(h_prior[i]) &&
        std::abs(cloud[i].z() - h_prior[i]) <= tolerance && std::abs(proj[i].u) <= 0.75) {
      all.push_back({cloud[i], proj[i].s, proj[i].u, h_prior[i]});
    }
  }
  if (extra_pts && extra_proj && extra_h) {
    for (std::size_t i = 0; i < extra_pts->size(); ++i) {
      if (std::isfinite((*extra_h)[i]) &&
          std::abs((*extra_pts)[i].z() - (*extra_h)[i]) <= tolerance &&
          std::abs((*extra_proj)[i].u) <= 0.75) {
        all.push_back({(*extra_pts)[i], (*extra_proj)[i].s, (*extra_proj)[i].u, (*extra_h)[i]});
      }
    }
  }
  if (all.size() < 24) return riser_mask;

  // Step 1: 2.5cm longitudinal strip vertical extent > 4.5cm.
  std::unordered_map<int, std::pair<double, double>> strip_z;
  for (const auto& smp : all) {
    const int bin = static_cast<int>(std::floor(smp.s / 0.025));
    auto it = strip_z.find(bin);
    if (it == strip_z.end()) {
      strip_z.emplace(bin, std::make_pair(smp.p.z(), smp.p.z()));
    } else {
      it->second.first = std::min(it->second.first, smp.p.z());
      it->second.second = std::max(it->second.second, smp.p.z());
    }
  }

  std::vector<std::size_t> active_ids;
  active_ids.reserve(all.size());
  for (std::size_t i = 0; i < all.size(); ++i) {
    const int bin = static_cast<int>(std::floor(all[i].s / 0.025));
    const auto& mm = strip_z[bin];
    if (mm.second - mm.first > 0.045) active_ids.push_back(i);
  }
  if (active_ids.size() < 24) return riser_mask;

  // Step 2: 2.5cm XY cell clustering with 0.17m connectivity via spatial hash union-find.
  struct CellEntry {
    Eigen::Vector2d center;
    std::vector<std::size_t> members;
    int gx = 0;
    int gy = 0;
  };
  std::unordered_map<std::uint64_t, int> cell_map;
  std::vector<CellEntry> xy_cells;
  for (std::size_t idx : active_ids) {
    const int gx = static_cast<int>(std::floor(all[idx].p.x() / 0.025));
    const int gy = static_cast<int>(std::floor(all[idx].p.y() / 0.025));
    const auto key = Hash2D(gx, gy);
    auto it = cell_map.find(key);
    if (it == cell_map.end()) {
      const int cid = static_cast<int>(xy_cells.size());
      cell_map.emplace(key, cid);
      xy_cells.push_back({all[idx].p.head<2>(), {idx}, gx, gy});
    } else {
      xy_cells[it->second].members.push_back(idx);
    }
  }

  // Spatial bucket of size 0.17m for O(1) neighbor lookup.
  const double connect_r = 0.17;
  std::unordered_map<std::uint64_t, std::vector<int>> buckets;
  for (int i = 0; i < static_cast<int>(xy_cells.size()); ++i) {
    const int bx = static_cast<int>(std::floor(xy_cells[i].center.x() / connect_r));
    const int by = static_cast<int>(std::floor(xy_cells[i].center.y() / connect_r));
    buckets[Hash2D(bx, by)].push_back(i);
  }

  std::vector<int> uf_parent(xy_cells.size());
  std::iota(uf_parent.begin(), uf_parent.end(), 0);
  auto uf_find = [&](int a) {
    while (uf_parent[a] != a) {
      uf_parent[a] = uf_parent[uf_parent[a]];
      a = uf_parent[a];
    }
    return a;
  };
  auto uf_union = [&](int a, int b) {
    a = uf_find(a);
    b = uf_find(b);
    if (a != b) uf_parent[a] = b;
  };

  for (int i = 0; i < static_cast<int>(xy_cells.size()); ++i) {
    const int bx = static_cast<int>(std::floor(xy_cells[i].center.x() / connect_r));
    const int by = static_cast<int>(std::floor(xy_cells[i].center.y() / connect_r));
    for (int dx = -1; dx <= 1; ++dx) {
      for (int dy = -1; dy <= 1; ++dy) {
        const auto it = buckets.find(Hash2D(bx + dx, by + dy));
        if (it == buckets.end()) continue;
        for (int j : it->second) {
          if (j <= i) continue;
          if ((xy_cells[i].center - xy_cells[j].center).squaredNorm() <= connect_r * connect_r) {
            uf_union(i, j);
          }
        }
      }
    }
  }

  std::unordered_map<int, std::vector<std::size_t>> comp_members;
  for (int i = 0; i < static_cast<int>(xy_cells.size()); ++i) {
    const int root = uf_find(i);
    auto& dst = comp_members[root];
    dst.insert(dst.end(), xy_cells[i].members.begin(), xy_cells[i].members.end());
  }

  // Step 3: Filter candidate riser components by width, 2D PCA linearity, and vertical extent.
  struct EdgeCand {
    double along = 0.0;
    double height = 0.0;
    double prior = 0.0;
    Eigen::Vector2d origin = Eigen::Vector2d::Zero();
    Eigen::Vector2d normal = Eigen::Vector2d::Zero();
    double z_low = 0.0;
    double z_high = 0.0;
    double u_min = 0.0;
    double u_max = 0.0;
  };
  std::vector<EdgeCand> edges;

  for (const auto& kv : comp_members) {
    const auto& grp = kv.second;
    if (grp.size() < 12) continue;
    double u_min = kInf, u_max = -kInf;
    std::vector<double> zs, ss, hs;
    zs.reserve(grp.size());
    ss.reserve(grp.size());
    hs.reserve(grp.size());
    Eigen::Vector2d mean_xy = Eigen::Vector2d::Zero();
    for (std::size_t id : grp) {
      u_min = std::min(u_min, all[id].u);
      u_max = std::max(u_max, all[id].u);
      zs.push_back(all[id].p.z());
      ss.push_back(all[id].s);
      hs.push_back(all[id].h);
      mean_xy += all[id].p.head<2>();
    }
    if (u_min > -0.20 || u_max < 0.20 || (u_max - u_min) < 0.55) continue;
    mean_xy /= static_cast<double>(grp.size());

    Eigen::Matrix2d cov = Eigen::Matrix2d::Zero();
    for (std::size_t id : grp) {
      const Eigen::Vector2d d = all[id].p.head<2>() - mean_xy;
      cov.noalias() += d * d.transpose();
    }
    cov /= static_cast<double>(grp.size() - 1);
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cov);
    if (eig.info() != Eigen::Success) continue;
    const double e0 = eig.eigenvalues()(0);
    const double e1 = eig.eigenvalues()(1);
    if (e0 > std::max(0.00015, e1 * 0.01)) continue;

    std::vector<double> zq = zs;
    const double low02 = QuantileOf(zq, 0.02);
    const double high98 = QuantileOf(zq, 0.98);
    const double dz = high98 - low02;
    if (dz < 0.045 || dz > max_step + 0.02) continue;

    const double low01 = QuantileOf(zq, 0.01);
    const double high99 = QuantileOf(zq, 0.99);
    edges.push_back({MedianOf(ss), 0.5 * (low02 + high98), MedianOf(hs),
                     mean_xy, eig.eigenvectors().col(0), low01, high99, u_min, u_max});
  }

  if (edges.size() < 2) return riser_mask;
  std::sort(edges.begin(), edges.end(),
            [](const EdgeCand& a, const EdgeCand& b) { return a.along < b.along; });

  // Step 4: Verify sequential step run/rise consistency & prior elevation monotonicity.
  std::vector<std::uint8_t> accepted(edges.size(), 0);
  for (int seq_len : {3, 2}) {
    if (static_cast<int>(edges.size()) < seq_len) continue;
    for (int first = 0; first <= static_cast<int>(edges.size()) - seq_len; ++first) {
      bool ok = true;
      double dir = 0.0;
      double min_rise = kInf, max_rise = -kInf;
      for (int k = 0; k + 1 < seq_len; ++k) {
        const double run = edges[first + k + 1].along - edges[first + k].along;
        const double rise = edges[first + k + 1].height - edges[first + k].height;
        if (run < 0.18 || run > 0.44 || std::abs(rise) < 0.07 || std::abs(rise) > max_step) {
          ok = false;
          break;
        }
        if (k == 0) dir = rise > 0.0 ? 1.0 : -1.0;
        else if (dir * rise <= 0.0) {
          ok = false;
          break;
        }
        min_rise = std::min(min_rise, rise);
        max_rise = std::max(max_rise, rise);
      }
      if (!ok || (max_rise - min_rise) > 0.045) continue;

      const double req_span = (seq_len == 3) ? 0.12 : 0.07;
      if (dir * (edges[first + seq_len - 1].prior - edges[first].prior) < req_span) continue;
      for (int k = 0; k < seq_len; ++k) {
        if (std::abs(edges[first + k].height - edges[first + k].prior) > tolerance) {
          ok = false;
          break;
        }
        if (k + 1 < seq_len &&
            dir * (edges[first + k + 1].prior - edges[first + k].prior) < -tolerance) {
          ok = false;
          break;
        }
      }
      if (!ok) continue;
      for (int k = 0; k < seq_len; ++k) accepted[first + k] = 1;
    }
  }

  // Step 5: Label current-frame returns lying on any verified riser strip.
  for (std::size_t e = 0; e < edges.size(); ++e) {
    if (!accepted[e]) continue;
    const auto& ed = edges[e];
    for (std::size_t i = 0; i < cloud.size(); ++i) {
      if (flat_mask[i] || !std::isfinite(h_prior[i])) continue;
      if (std::abs(cloud[i].z() - h_prior[i]) > tolerance || std::abs(proj[i].u) > 0.75) continue;
      const double perp = std::abs((cloud[i].head<2>() - ed.origin).dot(ed.normal));
      if (perp <= 0.022 &&
          cloud[i].z() >= ed.z_low - 0.018 && cloud[i].z() <= ed.z_high + 0.018 &&
          proj[i].u >= ed.u_min - 0.04 && proj[i].u <= ed.u_max + 0.04) {
        riser_mask[i] = 1;
      }
    }
  }
  return riser_mask;
}

}  // namespace

// ============================================================================
// LocalPriorAligner (Paper Eq. 11)
// ============================================================================

LocalPriorAligner::LocalPriorAligner(AlignmentConfig cfg) : cfg_(cfg) { Clear(); }

void LocalPriorAligner::Clear() {
  initialized_ = false;
  active_ = false;
  bz_ = gx_ = gy_ = 0.0;
  applied_bz_ = applied_gx_ = applied_gy_ = 0.0;
  anchor_ = Eigen::Vector3d::Zero();
  R_to_prior_ = Eigen::Matrix3d::Identity();
  last_stamp_ = -1.0;
  last_diag_ = AlignmentDiagnostics{};
}

bool LocalPriorAligner::SetAppliedTransform(const Eigen::Vector3d& anchor_xyz,
                                            double bz, double gx, double gy) {
  const double g_norm = std::hypot(gx, gy);
  if (std::abs(bz) < cfg_.deadband_bz && g_norm < cfg_.deadband_grad) {
    applied_bz_ = applied_gx_ = applied_gy_ = 0.0;
    anchor_ = anchor_xyz;
    R_to_prior_ = Eigen::Matrix3d::Identity();
    active_ = false;
    return true;
  }
  applied_bz_ = bz;
  applied_gx_ = gx;
  applied_gy_ = gy;
  anchor_ = Eigen::Vector3d(anchor_xyz.x(), anchor_xyz.y(), anchor_xyz.z() - applied_bz_);
  if (g_norm > 1e-9) {
    const double angle = std::asin(std::min(g_norm, 0.25));
    const Eigen::Vector3d rotvec(-gy / g_norm * angle, gx / g_norm * angle, 0.0);
    R_to_prior_ = RotvecToMatrix(rotvec);
  } else {
    R_to_prior_ = Eigen::Matrix3d::Identity();
  }
  active_ = true;
  return false;
}

AlignmentDiagnostics LocalPriorAligner::HoldOrDecay(const Eigen::Vector3d& anchor_xyz,
                                                    double stamp, int n_cells) {
  if (!initialized_) {
    SetAppliedTransform(anchor_xyz, 0.0, 0.0, 0.0);
    last_diag_ = {};
    last_diag_.mode = "insufficient";
    last_diag_.clean_cells = n_cells;
    return last_diag_;
  }
  const double dt = (last_stamp_ >= 0.0) ? std::max(0.0, stamp - last_stamp_) : 0.0;
  // Decay tilt promptly when flat support is absent, while holding vertical bias longer on stairs.
  const double decay_bz = std::exp(-dt / 6.0);
  const double decay_tilt = std::exp(-dt / 1.5);
  bz_ *= decay_bz;
  gx_ *= decay_tilt;
  gy_ *= decay_tilt;
  last_stamp_ = stamp;
  const bool dead = SetAppliedTransform(anchor_xyz, bz_, gx_, gy_);
  last_diag_ = {};
  last_diag_.mode = dead ? "deadband" : "hold";
  last_diag_.bz = applied_bz_;
  last_diag_.gx = applied_gx_;
  last_diag_.gy = applied_gy_;
  last_diag_.tilt_deg = std::atan(std::hypot(applied_gx_, applied_gy_)) * 180.0 / kPi;
  last_diag_.clean_cells = n_cells;
  return last_diag_;
}

Eigen::Vector3d LocalPriorAligner::ToPriorFrame(const Eigen::Vector3d& p) const {
  if (!active_) return p;
  Eigen::Vector3d shifted = p;
  shifted.z() -= applied_bz_;
  return R_to_prior_ * (shifted - anchor_) + anchor_;
}

Eigen::Vector3d LocalPriorAligner::ToOdomFrame(const Eigen::Vector3d& p) const {
  if (!active_) return p;
  Eigen::Vector3d out = R_to_prior_.transpose() * (p - anchor_) + anchor_;
  out.z() += applied_bz_;
  return out;
}

void LocalPriorAligner::ToPriorFrameBatch(const std::vector<Eigen::Vector3d>& in,
                                          std::vector<Eigen::Vector3d>& out) const {
  if (!active_) {
    out = in;
    return;
  }
  out.resize(in.size());
  for (std::size_t i = 0; i < in.size(); ++i) {
    Eigen::Vector3d shifted = in[i];
    shifted.z() -= applied_bz_;
    out[i] = R_to_prior_ * (shifted - anchor_) + anchor_;
  }
}

void LocalPriorAligner::ToOdomFrameBatch(const std::vector<Eigen::Vector3d>& in,
                                         std::vector<Eigen::Vector3d>& out) const {
  if (!active_) {
    out = in;
    return;
  }
  out.resize(in.size());
  const Eigen::Matrix3d Rt = R_to_prior_.transpose();
  for (std::size_t i = 0; i < in.size(); ++i) {
    out[i] = Rt * (in[i] - anchor_) + anchor_;
    out[i].z() += applied_bz_;
  }
}

AlignmentDiagnostics LocalPriorAligner::Update(const std::vector<Eigen::Vector3d>& cloud,
                                               const Eigen::Vector3d& support_anchor,
                                               const std::vector<Eigen::Vector3d>& local_route,
                                               const std::vector<double>& local_arc,
                                               const SurfacePlanner& planner,
                                               double stamp) {
  if (cloud.size() < 20 || local_route.size() < 2) {
    return HoldOrDecay(support_anchor, stamp, 0);
  }

  // 1. Local radial crop + deterministic stride cap for guaranteed O(1) latency.
  const double r2_lim = cfg_.local_radius * cfg_.local_radius;
  std::vector<std::size_t> near_ids;
  near_ids.reserve(std::min<std::size_t>(cloud.size(), 4096));
  for (std::size_t i = 0; i < cloud.size(); ++i) {
    const double dx = cloud[i].x() - support_anchor.x();
    const double dy = cloud[i].y() - support_anchor.y();
    if (dx * dx + dy * dy <= r2_lim) near_ids.push_back(i);
  }
  if (near_ids.size() < 20) return HoldOrDecay(support_anchor, stamp, 0);
  const std::size_t stride = near_ids.size() > 3000 ? (near_ids.size() / 2500) : 1;

  // 2. Associate to local route & query finite prior heights, then bin into clean flat XY cells.
  FastPolyline align_poly;
  align_poly.Build(local_route, local_arc);
  struct BinAcc {
    double sum_dx = 0.0, sum_dy = 0.0, sum_r = 0.0;
    double r_min = kInf, r_max = -kInf;
    double h_min = kInf, h_max = -kInf;
    int count = 0;
  };
  std::unordered_map<std::uint64_t, BinAcc> bins;
  bins.reserve(512);
  int valid_pts = 0;

  for (std::size_t idx = 0; idx < near_ids.size(); idx += stride) {
    const Eigen::Vector3d& p = cloud[near_ids[idx]];
    const Eigen::Vector3d p_pred = (initialized_ && active_) ? ToPriorFrame(p) : p;
    const auto pr = align_poly.Project(p_pred);
    if (std::abs(pr.u) > cfg_.lateral_limit) continue;

    const Eigen::Vector3d q(p.x(), p.y(), pr.foot.z());
    const auto hit = planner.Query(q, cfg_.prior_query_tolerance);
    if (!hit.traversable) continue;
    const double res = p.z() - hit.z;
    if (std::abs(res) > cfg_.max_candidate_residual) continue;

    ++valid_pts;
    const int gx = static_cast<int>(std::floor(p.x() / cfg_.cell_size));
    const int gy = static_cast<int>(std::floor(p.y() / cfg_.cell_size));
    auto& acc = bins[Hash2D(gx, gy)];
    acc.sum_dx += (p.x() - support_anchor.x());
    acc.sum_dy += (p.y() - support_anchor.y());
    acc.sum_r += res;
    acc.r_min = std::min(acc.r_min, res);
    acc.r_max = std::max(acc.r_max, res);
    acc.h_min = std::min(acc.h_min, hit.z);
    acc.h_max = std::max(acc.h_max, hit.z);
    ++acc.count;
  }

  if (valid_pts < 20) return HoldOrDecay(support_anchor, stamp, 0);

  // Extract clean surface cells:
  // - cr_all (low residual spread, including stair treads) feeds 1-DoF vertical bias b_z.
  // - (cx, cy, cr) (also low prior height spread) feeds 3-DoF tilt (b_z, g_x, g_y) so stairs never bias tilt.
  std::vector<double> cx, cy, cr, cr_all;
  cx.reserve(bins.size());
  cy.reserve(bins.size());
  cr.reserve(bins.size());
  cr_all.reserve(bins.size());
  for (const auto& kv : bins) {
    const auto& a = kv.second;
    if ((a.r_max - a.r_min) <= cfg_.max_cell_residual_spread) {
      const double mean_r = a.sum_r / a.count;
      cr_all.push_back(mean_r);
      if ((a.h_max - a.h_min) <= cfg_.max_cell_prior_spread) {
        cx.push_back(a.sum_dx / a.count);
        cy.push_back(a.sum_dy / a.count);
        cr.push_back(mean_r);
      }
    }
  }
  const int m = static_cast<int>(cr.size());
  const int m_all = static_cast<int>(cr_all.size());
  if (m_all < cfg_.min_inliers_1dof) return HoldOrDecay(support_anchor, stamp, m_all);

  // 3. Deterministic MSAC search (Eq. 11).
  std::vector<std::uint8_t> inl_1d;
  const auto [bz_1d, n_inl_1d] =
      Estimate1DMode(cr_all, cfg_.max_abs_bz, cfg_.inlier_threshold, initialized_, bz_, inl_1d);

  const double max_grad = std::tan(cfg_.max_tilt_deg * kPi / 180.0);
  const double tau = cfg_.inlier_threshold;
  const double inv_tau2 = 1.0 / (tau * tau);
  Eigen::Vector3d theta = Eigen::Vector3d::Zero();
  int n_inl = 0;
  double inlier_ratio = 0.0;
  double mad = 1.0;
  double min_eig = 0.0;

  if (m >= cfg_.min_inliers_3dof) {
    std::vector<Eigen::Vector3d> cands;
    cands.reserve(cfg_.n_triplets + 4);
    cands.emplace_back(0.0, 0.0, 0.0);
    cands.emplace_back(bz_1d, 0.0, 0.0);
    if (initialized_) cands.emplace_back(bz_, gx_, gy_);

    std::mt19937_64 rng(20261208ULL);
    std::uniform_int_distribution<int> dist(0, m - 1);
    for (int t = 0; t < cfg_.n_triplets; ++t) {
      const int i0 = dist(rng);
      const int i1 = dist(rng);
      const int i2 = dist(rng);
      if (i0 == i1 || i1 == i2 || i0 == i2) continue;
      const double det = (cx[i1] - cx[i0]) * (cy[i2] - cy[i0]) -
                         (cx[i2] - cx[i0]) * (cy[i1] - cy[i0]);
      if (std::abs(det) < 0.30) continue;
      Eigen::Matrix3d A;
      A << 1.0, cx[i0], cy[i0],
           1.0, cx[i1], cy[i1],
           1.0, cx[i2], cy[i2];
      Eigen::Vector3d rhs(cr[i0], cr[i1], cr[i2]);
      const Eigen::Vector3d sol = A.colPivHouseholderQr().solve(rhs);
      if (sol.allFinite() && std::abs(sol(0)) <= cfg_.max_abs_bz &&
          std::hypot(sol(1), sol(2)) <= max_grad) {
        cands.push_back(sol);
      }
    }

    double best_score = -1.0;
    for (const auto& c : cands) {
      double score = 0.0;
      for (int i = 0; i < m; ++i) {
        const double e = cr[i] - (c(0) + c(1) * cx[i] + c(2) * cy[i]);
        const double w = 1.0 - e * e * inv_tau2;
        if (w > 0.0) score += w;
      }
      if (score > best_score) {
        best_score = score;
        theta = c;
      }
    }

    // 4. Two-pass ridge-trimmed least squares refinement.
    Eigen::Matrix3d ridge = Eigen::Matrix3d::Zero();
    ridge(1, 1) = 0.05;
    ridge(2, 2) = 0.05;
    for (int pass = 0; pass < 2; ++pass) {
      Eigen::Matrix3d XtX = ridge;
      Eigen::Vector3d Xty = Eigen::Vector3d::Zero();
      int cnt = 0;
      for (int i = 0; i < m; ++i) {
        const double e = std::abs(cr[i] - (theta(0) + theta(1) * cx[i] + theta(2) * cy[i]));
        if (e <= tau) {
          const Eigen::Vector3d row(1.0, cx[i], cy[i]);
          XtX.noalias() += row * row.transpose();
          Xty.noalias() += row * cr[i];
          ++cnt;
        }
      }
      if (cnt < 10) break;
      const Eigen::Vector3d next = XtX.ldlt().solve(Xty);
      if (next.allFinite()) theta = next;
    }

    // 5. Evaluate 3-DoF acceptance & conditioning, else fall back to 1-DoF b_z.
    std::vector<double> inl_err;
    std::vector<Eigen::Vector2d> inl_xy;
    inl_err.reserve(m);
    inl_xy.reserve(m);
    for (int i = 0; i < m; ++i) {
      const double e = std::abs(cr[i] - (theta(0) + theta(1) * cx[i] + theta(2) * cy[i]));
      if (e <= tau) {
        inl_err.push_back(e);
        inl_xy.emplace_back(cx[i], cy[i]);
      }
    }
    n_inl = static_cast<int>(inl_err.size());
    inlier_ratio = static_cast<double>(n_inl) / static_cast<double>(m);
    mad = n_inl > 0 ? MedianOf(inl_err) : 1.0;

    if (n_inl >= 10) {
      Eigen::Vector2d mean = Eigen::Vector2d::Zero();
      for (const auto& q : inl_xy) mean += q;
      mean /= static_cast<double>(n_inl);
      Eigen::Matrix2d cov = Eigen::Matrix2d::Zero();
      for (const auto& q : inl_xy) {
        const Eigen::Vector2d d = q - mean;
        cov.noalias() += d * d.transpose();
      }
      cov /= static_cast<double>(n_inl);
      Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cov);
      if (eig.info() == Eigen::Success) min_eig = eig.eigenvalues()(0);
    }
  }

  const bool accept_3dof =
      m >= cfg_.min_inliers_3dof &&
      n_inl >= cfg_.min_inliers_3dof &&
      inlier_ratio >= cfg_.min_inlier_ratio_3dof &&
      min_eig >= cfg_.min_cov_eig_3dof &&
      mad <= cfg_.max_mad_3dof &&
      std::abs(theta(0)) <= cfg_.max_abs_bz &&
      std::hypot(theta(1), theta(2)) <= max_grad;

  double raw_bz = 0.0, raw_gx = 0.0, raw_gy = 0.0;
  std::string est_mode;
  int used_inliers = 0;
  double used_ratio = 0.0, used_mad = 1.0;

  if (accept_3dof) {
    raw_bz = theta(0);
    raw_gx = theta(1);
    raw_gy = theta(2);
    est_mode = "3dof";
    used_inliers = n_inl;
    used_ratio = inlier_ratio;
    used_mad = mad;
  } else if (n_inl_1d >= cfg_.min_inliers_1dof &&
             static_cast<double>(n_inl_1d) / static_cast<double>(m_all) >= 0.35) {
    raw_bz = bz_1d;
    est_mode = "1dof";
    used_inliers = n_inl_1d;
    used_ratio = static_cast<double>(n_inl_1d) / static_cast<double>(m_all);
    std::vector<double> e1d;
    for (int i = 0; i < m_all; ++i) {
      if (inl_1d[i]) e1d.push_back(std::abs(cr_all[i] - bz_1d));
    }
    used_mad = e1d.empty() ? 1.0 : MedianOf(e1d);
  } else {
    return HoldOrDecay(support_anchor, stamp, m_all);
  }

  if (!initialized_ || last_stamp_ < 0.0 || std::abs(stamp - last_stamp_) > 1.5) {
    bz_ = raw_bz;
    gx_ = raw_gx;
    gy_ = raw_gy;
    initialized_ = true;
  } else {
    const double a = cfg_.ema_alpha;
    bz_ = a * raw_bz + (1.0 - a) * bz_;
    gx_ = a * raw_gx + (1.0 - a) * gx_;
    gy_ = a * raw_gy + (1.0 - a) * gy_;
  }
  last_stamp_ = stamp;

  const bool dead = SetAppliedTransform(support_anchor, bz_, gx_, gy_);
  last_diag_.mode = dead ? "deadband" : est_mode;
  last_diag_.bz = applied_bz_;
  last_diag_.gx = applied_gx_;
  last_diag_.gy = applied_gy_;
  last_diag_.tilt_deg = std::atan(std::hypot(applied_gx_, applied_gy_)) * 180.0 / kPi;
  last_diag_.clean_cells = m;
  last_diag_.inliers = used_inliers;
  last_diag_.inlier_ratio = used_ratio;
  last_diag_.mad = used_mad;
  last_diag_.min_eig = min_eig;
  return last_diag_;
}

// ============================================================================
// Sheet-Continuous Route Association (Paper Sec. IV-B)
// ============================================================================

std::vector<Eigen::Vector3d> AssociateRouteToSheets(const std::vector<Eigen::Vector3d>& route,
                                                    const SurfacePlanner& planner,
                                                    double max_step,
                                                    double max_deviation) {
  if (route.size() < 2) return route;
  const std::size_t n = route.size();
  const auto arc = SurfacePlanner::ComputeArcLengths(route);

  std::vector<std::uint8_t> flat(n, 1);
  bool all_flat = true;
  for (std::size_t i = 0; i < n; ++i) {
    const double z_lo = InterpRouteZ(arc, route, arc[i] - 0.70);
    const double z_mid = route[i].z();
    const double z_hi = InterpRouteZ(arc, route, arc[i] + 0.70);
    const double span = std::max({z_lo, z_mid, z_hi}) - std::min({z_lo, z_mid, z_hi});
    if (span >= 0.07) {
      flat[i] = 0;
      all_flat = false;
    }
  }
  if (all_flat) return route;

  std::vector<double> zf(n), zb(n);
  for (std::size_t i = 0; i < n; ++i) zf[i] = zb[i] = route[i].z();

  auto h0 = planner.Query(route.front(), max_step);
  if (h0.traversable && std::abs(h0.z - route.front().z()) <= max_step) zf[0] = h0.z;
  for (std::size_t i = 1; i < n; ++i) {
    const auto h = planner.Query(Eigen::Vector3d(route[i].x(), route[i].y(), zf[i - 1]), max_step);
    if (h.traversable && std::abs(h.z - route[i].z()) <= max_deviation) {
      zf[i] = h.z;
    } else {
      const auto h2 = planner.Query(route[i], max_step);
      if (h2.traversable && std::abs(h2.z - route[i].z()) <= max_deviation) zf[i] = h2.z;
    }
  }

  auto hn = planner.Query(route.back(), max_step);
  if (hn.traversable && std::abs(hn.z - route.back().z()) <= max_step) zb[n - 1] = hn.z;
  for (std::size_t i = n - 1; i-- > 0;) {
    const auto h = planner.Query(Eigen::Vector3d(route[i].x(), route[i].y(), zb[i + 1]), max_step);
    if (h.traversable && std::abs(h.z - route[i].z()) <= max_deviation) {
      zb[i] = h.z;
    } else {
      const auto h2 = planner.Query(route[i], max_step);
      if (h2.traversable && std::abs(h2.z - route[i].z()) <= max_deviation) zb[i] = h2.z;
    }
  }

  std::vector<Eigen::Vector3d> out = route;
  for (std::size_t i = 0; i < n; ++i) {
    if (!flat[i]) {
      out[i].z() = (std::abs(zf[i] - route[i].z()) <= std::abs(zb[i] - route[i].z())) ? zf[i] : zb[i];
    }
  }
  return out;
}

// ============================================================================
// OnlineFusionEngine (Paper Sec. IV-B, Eqs. 11-13)
// ============================================================================

OnlineFusionEngine::OnlineFusionEngine(const SurfacePlanner& planner, FusionConfig cfg)
    : planner_(planner), cfg_(cfg), aligner_(cfg.align) {}

void OnlineFusionEngine::ResetState() {
  aligner_.Clear();
  ray_votes_.clear();
  scan_history_.clear();
  speckle_history_.clear();
  last_progress_s_ = -1.0;
  last_stamp_ = -1.0;
  landing_confirm_count_ = 0;
  landing_last_stamp_ = -1.0;
  landing_prev_dz_ = 0.0;
  landing_last_body_ = Eigen::Vector3d::Zero();
}

void OnlineFusionEngine::SetRoute(const std::vector<Eigen::Vector3d>& support_route) {
  ResetState();
  densified_route_ = SurfacePlanner::DensifyPath(support_route, cfg_.route_densify_step);
  associated_route_ = AssociateRouteToSheets(densified_route_, planner_,
                                             planner_.surface().max_step, 0.35);
  route_arc_ = SurfacePlanner::ComputeArcLengths(associated_route_);
  route_z_min_ = 0.0;
  route_z_max_ = 0.0;
  if (!associated_route_.empty()) {
    route_z_min_ = route_z_max_ = associated_route_.front().z();
    for (const auto& p : associated_route_) {
      route_z_min_ = std::min(route_z_min_, p.z());
      route_z_max_ = std::max(route_z_max_, p.z());
    }
  }
}

void OnlineFusionEngine::DetectRayDrops(const std::vector<Eigen::Vector3d>& aligned,
                                        const Eigen::Vector3d& origin_prior,
                                        const std::vector<double>& h_prior,
                                        const std::vector<std::uint8_t>& flat_mask,
                                        const std::vector<Eigen::Vector3d>& local_route,
                                        const std::vector<double>& local_arc,
                                        const std::vector<std::uint8_t>& ground_mask,
                                        double stamp_sec,
                                        std::vector<Eigen::Vector3d>& exclusions_prior) {
  exclusions_prior.clear();
  if (!cfg_.enable_ray_drops) return;

  // Build O(1) spatial hash of ground returns for fast near-lip verification.
  const double lip_r = cfg_.ray_lip_radius;
  const double lip_r2 = lip_r * lip_r;
  std::unordered_map<std::uint64_t, std::vector<std::size_t>> ground_hash;
  int ground_cnt = 0;
  for (std::size_t i = 0; i < aligned.size(); ++i) {
    if (!ground_mask[i]) continue;
    ++ground_cnt;
    const int gx = static_cast<int>(std::floor(aligned[i].x() / lip_r));
    const int gy = static_cast<int>(std::floor(aligned[i].y() / lip_r));
    const int gz = static_cast<int>(std::floor(aligned[i].z() / lip_r));
    ground_hash[Hash3D(gx, gy, gz)].push_back(i);
  }

  auto has_near_lip = [&](const Eigen::Vector3d& q) -> bool {
    const int gx = static_cast<int>(std::floor(q.x() / lip_r));
    const int gy = static_cast<int>(std::floor(q.y() / lip_r));
    const int gz = static_cast<int>(std::floor(q.z() / lip_r));
    for (int dx = -1; dx <= 1; ++dx) {
      for (int dy = -1; dy <= 1; ++dy) {
        for (int dz = -1; dz <= 1; ++dz) {
          const auto it = ground_hash.find(Hash3D(gx + dx, gy + dy, gz + dz));
          if (it == ground_hash.end()) continue;
          for (std::size_t gi : it->second) {
            if ((aligned[gi] - q).squaredNorm() <= lip_r2) return true;
          }
        }
      }
    }
    return false;
  };

  struct CellHits {
    int ray_count = 0;
    Eigen::Vector3d center = Eigen::Vector3d::Zero();
  };
  std::unordered_map<std::uint64_t, CellHits> current_frame;
  const double max_step = planner_.surface().max_step;

  if (ground_cnt > 0) {
    for (std::size_t i = 0; i < aligned.size(); ++i) {
      if (ground_mask[i] || !std::isfinite(h_prior[i])) continue;
      const double thresh = flat_mask[i] ? cfg_.tau_obs : max_step;
      if (!(origin_prior.z() > h_prior[i] && aligned[i].z() < h_prior[i] - thresh)) continue;

      // Reject deeper returns already explained by a mapped lower sheet.
      if (planner_.Query(aligned[i], cfg_.tau_obs).traversable) continue;

      const double denom = aligned[i].z() - origin_prior.z();
      if (std::abs(denom) < 1e-6) continue;
      const double a = (h_prior[i] - origin_prior.z()) / denom;
      if (a <= 0.0 || a >= 1.0) continue;

      const double cx_raw = origin_prior.x() + a * (aligned[i].x() - origin_prior.x());
      const double cy_raw = origin_prior.y() + a * (aligned[i].y() - origin_prior.y());
      const double cell_x = (std::floor(cx_raw / 0.05) + 0.5) * 0.05;
      const double cell_y = (std::floor(cy_raw / 0.05) + 0.5) * 0.05;

      const auto pr = SurfacePlanner::ProjectPoint(
          Eigen::Vector3d(cell_x, cell_y, h_prior[i]), local_route, &local_arc);
      const auto z_hit = planner_.Query(Eigen::Vector3d(cell_x, cell_y, pr.foot.z()), cfg_.tau_p);
      if (!z_hit.traversable) continue;

      const double t = (z_hit.z - origin_prior.z()) / denom;
      if (t <= 0.0 || t >= 1.0 || aligned[i].z() >= z_hit.z - thresh) continue;
      const double ix = origin_prior.x() + t * (aligned[i].x() - origin_prior.x());
      const double iy = origin_prior.y() + t * (aligned[i].y() - origin_prior.y());
      if (std::hypot(ix - cell_x, iy - cell_y) > cfg_.r_ray) continue;

      const Eigen::Vector3d cand(cell_x, cell_y, z_hit.z);
      if (!has_near_lip(cand)) continue;

      const std::uint64_t key = Hash3D(static_cast<std::int32_t>(std::floor(cand.x() / 0.05)),
                                       static_cast<std::int32_t>(std::floor(cand.y() / 0.05)),
                                       static_cast<std::int32_t>(std::floor(cand.z() / 0.10)));
      auto& entry = current_frame[key];
      entry.ray_count += 1;
      entry.center = cand;
    }
  }

  // Expire stale votes.
  for (auto it = ray_votes_.begin(); it != ray_votes_.end();) {
    if (stamp_sec - it->second.last_stamp > cfg_.ray_vote_window_sec) {
      it = ray_votes_.erase(it);
    } else {
      ++it;
    }
  }

  // Update votes for cells exceeding per-frame independent ray count threshold.
  for (const auto& kv : current_frame) {
    if (kv.second.ray_count < cfg_.ray_min_rays_per_cell) continue;
    auto& v = ray_votes_[kv.first];
    if (v.count > 0 && (stamp_sec - v.last_stamp) <= cfg_.ray_vote_gap_sec) {
      v.count += 1;
    } else {
      v.count = 1;
    }
    v.last_stamp = stamp_sec;
    v.cell_center = kv.second.center;
  }

  // Emit 3x3 padded exclusion cells (0.05m spacing) deduplicated.
  std::unordered_set<std::uint64_t> emitted;
  for (const auto& kv : ray_votes_) {
    if (kv.second.count < cfg_.ray_min_confirm_frames) continue;
    const auto& c = kv.second.cell_center;
    for (int dx = -1; dx <= 1; ++dx) {
      for (int dy = -1; dy <= 1; ++dy) {
        const Eigen::Vector3d p(c.x() + 0.05 * dx, c.y() + 0.05 * dy, c.z());
        const auto pk = Hash3D(static_cast<std::int32_t>(std::lround(p.x() / 0.05)),
                               static_cast<std::int32_t>(std::lround(p.y() / 0.05)),
                               static_cast<std::int32_t>(std::lround(p.z() / 0.05)));
        if (emitted.insert(pk).second) {
          exclusions_prior.push_back(p);
        }
      }
    }
  }
}

void OnlineFusionEngine::ApplyLandingHandoff(
    const std::vector<Eigen::Vector3d>& aligned,
    const Eigen::Vector3d& body_map,
    const Eigen::Vector3d& support_anchor,
    const std::vector<RouteProjection>& proj,
    const std::vector<double>& h_prior,
    const std::vector<std::uint8_t>& blocked_prior,
    const std::vector<std::uint8_t>& risers,
    double body_lat_dist,
    double stamp_sec,
    FusionOutput& out) {
  auto reset_handoff = [&]() {
    landing_confirm_count_ = 0;
    landing_last_stamp_ = -1.0;
    landing_prev_dz_ = 0.0;
  };

  // Precondition 1: Pit safety always takes absolute priority.
  if (!out.exclusions_odom.empty()) {
    reset_handoff();
    return;
  }

  // Precondition 2: Strictly multi-level route & elevated above lower floor & near route.
  const double z_body_prior = aligner_.ToPriorFrame(support_anchor).z();
  if ((route_z_max_ - route_z_min_) < 0.30 || (z_body_prior - route_z_min_) < 0.30 ||
      body_lat_dist > 1.50) {
    reset_handoff();
    return;
  }

  // Invalidate temporal confirmation on time gap, rewind, or position jump.
  if (landing_last_stamp_ >= 0.0) {
    const double dt = stamp_sec - landing_last_stamp_;
    if (dt <= 0.0 || dt > 0.25 || (body_map - landing_last_body_).norm() > 0.60) {
      landing_confirm_count_ = 0;
    }
  }

  constexpr double kSectorSize = 0.25;
  constexpr double kHandoffRadius = 3.5;
  constexpr double kHandoffR2 = kHandoffRadius * kHandoffRadius;
  constexpr double kBinStep = 0.02;
  constexpr double kHistMin = -0.18;
  constexpr double kHistMax = 0.18;
  constexpr int kNumBins = 19;  // [-0.18, +0.18] in 0.02 m steps
  const double body_q_tol = std::max(cfg_.tau_p, 0.22);
  const double route_sep_min = 0.75 * cfg_.tau_p;
  const double max_cand_r = cfg_.low_obs_max_height + 0.14;

  struct CandPt {
    std::size_t idx;
    double bhit_z;
    double res;
  };
  struct SectorData {
    std::vector<CandPt> pts;
    int mode_bin = -1;
    double mode_dz = 0.0;
    double z_floor = 0.0;
  };
  std::unordered_map<std::uint64_t, SectorData> sectors;

  const std::size_t n = aligned.size();
  for (std::size_t i = 0; i < n; ++i) {
    if (out.support_mask[i] || risers[i] || blocked_prior[i]) continue;
    const bool has_route_prior = std::isfinite(h_prior[i]);
    if (has_route_prior && std::abs(aligned[i].z() - h_prior[i]) <= cfg_.tau_p) continue;
    if (!has_route_prior && out.low_obstacle_mask[i]) continue;

    const double dx = aligned[i].x() - body_map.x();
    const double dy = aligned[i].y() - body_map.y();
    if (dx * dx + dy * dy > kHandoffR2 || std::abs(aligned[i].z() - body_map.z()) > cfg_.roi_half_z) continue;

    // Must sit on a real traversable finite-surface triangle near the robot's current floor,
    // vertically distinct from both the snapped route height and any lower route sheet h_prior.
    const auto bhit = planner_.Query(
        Eigen::Vector3d(aligned[i].x(), aligned[i].y(), z_body_prior), body_q_tol);
    if (!bhit.traversable) continue;
    if (std::abs(bhit.z - proj[i].foot.z()) <= route_sep_min) continue;
    if (has_route_prior && std::abs(bhit.z - h_prior[i]) <= route_sep_min) continue;
    if (std::abs(bhit.z - z_body_prior) > body_q_tol) continue;

    const double r = aligned[i].z() - bhit.z;
    if (r < kHistMin - 0.01 || r > max_cand_r) continue;

    const int sx = static_cast<int>(std::floor(aligned[i].x() / kSectorSize));
    const int sy = static_cast<int>(std::floor(aligned[i].y() / kSectorSize));
    sectors[Hash2D(sx, sy)].pts.push_back({i, bhit.z, r});
  }

  if (static_cast<int>(sectors.size()) < cfg_.landing_min_sectors) {
    landing_confirm_count_ = 0;
    landing_last_stamp_ = stamp_sec;
    landing_last_body_ = body_map;
    return;
  }

  int global_hist[kNumBins] = {0};
  std::vector<double> bin_vals;
  for (auto& kv : sectors) {
    auto& sec = kv.second;
    int hist[kNumBins] = {0};
    for (const auto& c : sec.pts) {
      if (c.res < kHistMin - 0.5 * kBinStep || c.res > kHistMax + 0.5 * kBinStep) continue;
      const int b = std::clamp(
          static_cast<int>(std::floor((c.res - kHistMin) / kBinStep + 0.5)), 0, kNumBins - 1);
      hist[b] += 1;
    }
    int max_win = 0;
    for (int b = 0; b < kNumBins; ++b) {
      if (hist[b] <= 0) continue;
      const int w = hist[b] + (b > 0 ? hist[b - 1] : 0) + (b + 1 < kNumBins ? hist[b + 1] : 0);
      if (w > max_win) max_win = w;
    }
    if (max_win < 3) continue;

    // Prefer lowest populated coherent mode so elevated boxes never pull a sector mode upward.
    const int min_accept = std::max(3, static_cast<int>(std::ceil(0.55 * max_win)));
    int chosen = -1;
    for (int b = 0; b < kNumBins; ++b) {
      if (hist[b] <= 0) continue;
      const int w = hist[b] + (b > 0 ? hist[b - 1] : 0) + (b + 1 < kNumBins ? hist[b + 1] : 0);
      if (w >= min_accept) {
        chosen = b;
        break;
      }
    }
    if (chosen < 0) continue;

    const double center_dz = kHistMin + chosen * kBinStep;
    bin_vals.clear();
    for (const auto& c : sec.pts) {
      if (std::abs(c.res - center_dz) <= 0.03) bin_vals.push_back(c.res);
    }
    if (bin_vals.size() < 3) continue;
    sec.mode_bin = chosen;
    sec.mode_dz = MedianOf(bin_vals);
    global_hist[chosen] += 1;
  }

  // Global sector-vote consensus & bimodal ambiguity rejection.
  int best_bin = -1;
  int best_votes = 0;
  for (int b = 0; b < kNumBins; ++b) {
    if (global_hist[b] <= 0) continue;
    const int w = global_hist[b] + (b > 0 ? global_hist[b - 1] : 0) +
                  (b + 1 < kNumBins ? global_hist[b + 1] : 0);
    if (w > best_votes || (w == best_votes && best_bin >= 0 && global_hist[b] > global_hist[best_bin])) {
      best_votes = w;
      best_bin = b;
    }
  }
  if (best_bin < 0 || best_votes < cfg_.landing_min_sectors) {
    landing_confirm_count_ = 0;
    landing_last_stamp_ = stamp_sec;
    landing_last_body_ = body_map;
    return;
  }
  for (int b = 0; b < kNumBins; ++b) {
    if (global_hist[b] <= 0 || std::abs(b - best_bin) < 5) continue;  // >= 10 cm separation
    const int w = global_hist[b] + (b > 0 ? global_hist[b - 1] : 0) +
                  (b + 1 < kNumBins ? global_hist[b + 1] : 0);
    if (w >= static_cast<int>(std::ceil(0.80 * best_votes))) {
      landing_confirm_count_ = 0;
      landing_last_stamp_ = stamp_sec;
      landing_last_body_ = body_map;
      return;
    }
  }

  const double best_center = kHistMin + best_bin * kBinStep;
  std::vector<double> sector_modes;
  for (const auto& kv : sectors) {
    if (kv.second.mode_bin >= 0 && std::abs(kv.second.mode_dz - best_center) <= 0.04) {
      sector_modes.push_back(kv.second.mode_dz);
    }
  }
  if (static_cast<int>(sector_modes.size()) < cfg_.landing_min_sectors) {
    landing_confirm_count_ = 0;
    landing_last_stamp_ = stamp_sec;
    landing_last_body_ = body_map;
    return;
  }
  const double dz_star = MedianOf(sector_modes);
  if (std::abs(dz_star) > cfg_.align.max_abs_bz) {
    landing_confirm_count_ = 0;
    landing_last_stamp_ = stamp_sec;
    landing_last_body_ = body_map;
    return;
  }

  // Consecutive-frame temporal confirmation (prevents single-frame false activation).
  if (landing_confirm_count_ > 0 && std::abs(dz_star - landing_prev_dz_) <= 0.04) {
    landing_confirm_count_ += 1;
  } else {
    landing_confirm_count_ = 1;
  }
  landing_prev_dz_ = dz_star;
  landing_last_stamp_ = stamp_sec;
  landing_last_body_ = body_map;

  if (landing_confirm_count_ < std::max(1, cfg_.landing_min_confirm_frames)) {
    return;
  }

  // Accept strictly floor-envelope returns inside agreeing sectors; tag 5-30 cm protrusions as low_obstacle.
  std::vector<double> floor_zs;
  for (auto& kv : sectors) {
    auto& sec = kv.second;
    if (sec.mode_bin < 0 || std::abs(sec.mode_dz - dz_star) > 0.04) continue;
    floor_zs.clear();
    for (const auto& c : sec.pts) {
      if (std::abs(c.res - dz_star) <= 0.05) floor_zs.push_back(aligned[c.idx].z());
    }
    if (floor_zs.size() < 3) continue;
    std::sort(floor_zs.begin(), floor_zs.end());
    const std::size_t q15 = static_cast<std::size_t>(0.15 * (floor_zs.size() - 1));
    sec.z_floor = floor_zs[q15];

    for (const auto& c : sec.pts) {
      const double dh = aligned[c.idx].z() - (c.bhit_z + dz_star);
      const double dh_low = aligned[c.idx].z() - sec.z_floor;
      if (std::abs(dh) <= cfg_.landing_max_residual && dh_low <= cfg_.landing_max_residual) {
        if (out.low_obstacle_mask[c.idx]) {
          out.low_obstacle_mask[c.idx] = 0;
          out.low_obstacle_hits = std::max(0, out.low_obstacle_hits - 1);
        }
        out.support_mask[c.idx] = 1;
        out.ground_hits += 1;
        out.obstacle_hits = std::max(0, out.obstacle_hits - 1);
        out.landing_handoff_hits += 1;
      } else if (dh >= cfg_.tau_obs - 1e-4 && dh <= cfg_.low_obs_max_height + 1e-4) {
        if (!out.low_obstacle_mask[c.idx]) {
          out.low_obstacle_mask[c.idx] = 1;
          out.low_obstacle_hits += 1;
        }
      }
    }
  }

  if (out.landing_handoff_hits > 0) {
    out.landing_handoff_active = true;
    out.landing_handoff_dz = dz_star;
  }
}

void OnlineFusionEngine::ApplySpeckleFilter(const std::vector<Eigen::Vector3d>& aligned,
                                            const Eigen::Vector3d& origin_prior,
                                            double stamp_sec,
                                            FusionOutput& out) {
  constexpr double kMaxRange = 2.50;
  constexpr double kIndexRange = 2.65;
  constexpr double kVoxel = 0.10;
  constexpr double kHistoryWindow = 0.35;

  if (!speckle_history_.empty() &&
      (stamp_sec < speckle_history_.back().stamp ||
       stamp_sec - speckle_history_.back().stamp > 1.0)) {
    speckle_history_.clear();
  }
  while (!speckle_history_.empty() &&
         (stamp_sec - speckle_history_.front().stamp > kHistoryWindow ||
          speckle_history_.size() > 4)) {
    speckle_history_.pop_front();
  }

  std::unordered_map<std::uint64_t, int> cur_counts;
  const std::size_t n = aligned.size();
  cur_counts.reserve(n / 4 + 64);

  struct CandVoxel {
    std::size_t idx;
    int ix, iy, iz;
  };
  std::vector<CandVoxel> candidates;
  candidates.reserve(n / 4 + 64);

  for (std::size_t i = 0; i < n; ++i) {
    if (out.support_mask[i]) continue;
    const double d2 = (aligned[i] - origin_prior).squaredNorm();
    if (d2 > kIndexRange * kIndexRange) continue;
    const int ix = static_cast<int>(std::floor(aligned[i].x() / kVoxel));
    const int iy = static_cast<int>(std::floor(aligned[i].y() / kVoxel));
    const int iz = static_cast<int>(std::floor(aligned[i].z() / kVoxel));
    cur_counts[Hash3D(ix, iy, iz)] += 1;
    // Never suppress confirmed low-obstacle clusters; only check tall/unassigned near returns.
    if (!out.low_obstacle_mask[i] && d2 <= kMaxRange * kMaxRange) {
      candidates.push_back({i, ix, iy, iz});
    }
  }

  for (const auto& c : candidates) {
    int local_neighbors = 0;
    for (int dx = -1; dx <= 1 && local_neighbors < 2; ++dx) {
      for (int dy = -1; dy <= 1 && local_neighbors < 2; ++dy) {
        for (int dz = -1; dz <= 1 && local_neighbors < 2; ++dz) {
          const auto it = cur_counts.find(Hash3D(c.ix + dx, c.iy + dy, c.iz + dz));
          if (it != cur_counts.end()) local_neighbors += it->second;
        }
      }
    }
    if (local_neighbors >= 2) continue;  // Corroborated by live spatial cluster in this frame.

    bool hist_witness = false;
    for (const auto& sl : speckle_history_) {
      for (int dx = -1; dx <= 1 && !hist_witness; ++dx) {
        for (int dy = -1; dy <= 1 && !hist_witness; ++dy) {
          for (int dz = -1; dz <= 1 && !hist_witness; ++dz) {
            if (sl.cells.find(Hash3D(c.ix + dx, c.iy + dy, c.iz + dz)) != sl.cells.end()) {
              hist_witness = true;
            }
          }
        }
      }
      if (hist_witness) break;
    }
    if (!hist_witness) {
      out.speckle_mask[c.idx] = 1;
      out.speckle_hits += 1;
    }
  }

  SpeckleSlice slice;
  slice.stamp = stamp_sec;
  slice.cells.reserve(cur_counts.size());
  for (const auto& kv : cur_counts) slice.cells.insert(kv.first);
  speckle_history_.push_back(std::move(slice));
}

FusionOutput OnlineFusionEngine::Update(const std::vector<Eigen::Vector3d>& cloud_map,
                                        const Eigen::Vector3d& body_map,
                                        const Eigen::Vector3d& sensor_origin_map,
                                        double stamp_sec) {
  const auto t0 = std::chrono::steady_clock::now();
  FusionOutput out;
  const std::size_t n = cloud_map.size();
  out.support_mask.assign(n, 0);
  out.low_obstacle_mask.assign(n, 0);
  out.speckle_mask.assign(n, 0);

  if (n == 0 || !HasRoute()) return out;

  if (last_stamp_ >= 0.0 && (stamp_sec < last_stamp_ || stamp_sec - last_stamp_ > 1.5)) {
    aligner_.Clear();
    ray_votes_.clear();
    scan_history_.clear();
    speckle_history_.clear();
    last_progress_s_ = -1.0;
    landing_confirm_count_ = 0;
    landing_last_stamp_ = -1.0;
  }

  // 1. Progress-tracked local route window selection (prevents cross-floor snapping on stacked loops).
  Eigen::Vector3d support_anchor = body_map;
  support_anchor.z() -= cfg_.base_height;

  double body_s = 0.0;
  if (last_progress_s_ >= 0.0) {
    // Search within +-3.0 m arc neighborhood around last progress first.
    const auto lo_it = std::lower_bound(route_arc_.begin(), route_arc_.end(), last_progress_s_ - 3.0);
    const auto hi_it = std::upper_bound(route_arc_.begin(), route_arc_.end(), last_progress_s_ + 3.5);
    std::size_t i0 = (lo_it == route_arc_.begin()) ? 0 : static_cast<std::size_t>(lo_it - route_arc_.begin() - 1);
    std::size_t i1 = std::min<std::size_t>(associated_route_.size(),
                                           static_cast<std::size_t>(hi_it - route_arc_.begin()) + 1);
    if (i1 >= i0 + 2) {
      std::vector<Eigen::Vector3d> sub(associated_route_.begin() + i0, associated_route_.begin() + i1);
      std::vector<double> sub_arc(route_arc_.begin() + i0, route_arc_.begin() + i1);
      const auto pr = SurfacePlanner::ProjectPoint(support_anchor, sub, &sub_arc, true);
      if (pr.dist_sq <= 4.0 * 4.0) {
        body_s = pr.s;
      } else {
        body_s = SurfacePlanner::ProjectPoint(support_anchor, associated_route_, &route_arc_, true).s;
      }
    } else {
      body_s = SurfacePlanner::ProjectPoint(support_anchor, associated_route_, &route_arc_, true).s;
    }
  } else {
    body_s = SurfacePlanner::ProjectPoint(support_anchor, associated_route_, &route_arc_, true).s;
  }
  last_progress_s_ = body_s;

  const auto lo_it = std::lower_bound(route_arc_.begin(), route_arc_.end(), body_s - cfg_.route_window_half);
  const auto hi_it = std::upper_bound(route_arc_.begin(), route_arc_.end(), body_s + cfg_.route_window_half);
  std::size_t lo = (lo_it == route_arc_.begin()) ? 0 : static_cast<std::size_t>(lo_it - route_arc_.begin() - 1);
  std::size_t hi = std::min<std::size_t>(associated_route_.size(),
                                         static_cast<std::size_t>(hi_it - route_arc_.begin()) + 1);
  if (hi < lo + 2) {
    lo = std::min(lo, associated_route_.size() - 2);
    hi = std::min(associated_route_.size(), lo + 2);
  }

  std::vector<Eigen::Vector3d> window(associated_route_.begin() + lo, associated_route_.begin() + hi);
  std::vector<double> local_arc(hi - lo);
  const double arc_base = route_arc_[lo];
  for (std::size_t i = 0; i < local_arc.size(); ++i) local_arc[i] = route_arc_[lo + i] - arc_base;

  // 2. Local 3-DoF drift alignment (Eq. 11).
  out.align = aligner_.Update(cloud_map, support_anchor, window, local_arc, planner_, stamp_sec);
  std::vector<Eigen::Vector3d> aligned;
  aligner_.ToPriorFrameBatch(cloud_map, aligned);
  const Eigen::Vector3d origin_prior = aligner_.ToPriorFrame(sensor_origin_map);

  // 3. Project ROI-filtered aligned points onto local route window & query finite prior h_{i*}.
  FastPolyline poly;
  poly.Build(window, local_arc);
  const double roi_r2 = cfg_.roi_radius * cfg_.roi_radius;
  const double max_lat = std::max(cfg_.corridor_lateral, cfg_.flat_corridor_lateral);
  const Eigen::Vector3d anchor_prior = aligner_.ToPriorFrame(support_anchor);
  const auto body_hit = planner_.Query(anchor_prior, cfg_.tau_p);
  const bool allow_offroute = cfg_.enable_offroute_sheet_fallback && body_hit.traversable;
  constexpr double kOffrouteR2 = 3.5 * 3.5;

  std::vector<RouteProjection> proj(n);
  std::vector<double> h_prior(n, kNan);
  std::vector<double> residual(n, kNan);
  std::vector<std::uint8_t> flat_mask(n, 1);
  std::vector<std::uint8_t> blocked_prior(n, 0);
  std::vector<std::uint8_t> offroute_mask(n, 0);
  int prior_hits = 0;
  int any_non_flat_i = 0;

#pragma omp parallel for schedule(static) reduction(+ : prior_hits) reduction(| : any_non_flat_i) if (n >= 1024)
  for (std::size_t i = 0; i < n; ++i) {
    const double rdx = aligned[i].x() - body_map.x();
    const double rdy = aligned[i].y() - body_map.y();
    const double rr2 = rdx * rdx + rdy * rdy;
    if (rr2 > roi_r2 || std::abs(aligned[i].z() - body_map.z()) > cfg_.roi_half_z) {
      continue;
    }
    proj[i] = poly.Project(aligned[i]);
    const double z_lo = InterpRouteZ(local_arc, window, proj[i].s - 0.70);
    const double z_mid = InterpRouteZ(local_arc, window, proj[i].s);
    const double z_hi = InterpRouteZ(local_arc, window, proj[i].s + 0.70);
    const double span = std::max({z_lo, z_mid, z_hi}) - std::min({z_lo, z_mid, z_hi});
    const bool is_flat = (span < cfg_.flat_span_thresh);
    if (!is_flat) {
      flat_mask[i] = 0;
      any_non_flat_i = 1;
    }
    const double lat_lim = is_flat ? max_lat : cfg_.corridor_lateral;
    const double dxy = (aligned[i].head<2>() - proj[i].foot.head<2>()).norm();
    if (dxy <= lat_lim) {
      const Eigen::Vector3d qpt(aligned[i].x(), aligned[i].y(), proj[i].foot.z());
      const auto hit = planner_.Query(qpt, cfg_.tau_p);
      if (hit.traversable) {
        h_prior[i] = hit.z;
        residual[i] = aligned[i].z() - hit.z;
        ++prior_hits;
      } else if (hit.cell_id >= 0) {
        blocked_prior[i] = 1;
      } else if (cfg_.enable_interior_bridge && is_flat) {
        double bridged_z = 0.0;
        if (planner_.QueryInteriorBridge(qpt, cfg_.tau_p, bridged_z)) {
          h_prior[i] = bridged_z;
          residual[i] = aligned[i].z() - bridged_z;
          ++prior_hits;
        }
      }
    } else if (allow_offroute && rr2 <= kOffrouteR2) {
      // Off-route / detour continuity strictly locked to the robot's current walkable .tgs sheet.
      const Eigen::Vector3d qpt(aligned[i].x(), aligned[i].y(), body_hit.z);
      const auto ohit = planner_.Query(qpt, cfg_.tau_p);
      if (ohit.traversable) {
        h_prior[i] = ohit.z;
        residual[i] = aligned[i].z() - ohit.z;
        flat_mask[i] = 1;
        offroute_mask[i] = 1;
        ++prior_hits;
      } else if (ohit.cell_id >= 0) {
        blocked_prior[i] = 1;
      }
    }
  }
  out.prior_hits = prior_hits;
  const bool any_non_flat = (any_non_flat_i != 0);
  out.on_non_flat = any_non_flat;

  // Prune old scan history and optionally collect extra prior-frame points for sparse LiDAR plane/riser fits.
  while (!scan_history_.empty() &&
         (stamp_sec - scan_history_.front().stamp > cfg_.riser_history_max_age ||
          static_cast<int>(scan_history_.size()) >= std::max(1, cfg_.riser_history_frames))) {
    scan_history_.pop_front();
  }

  std::vector<Eigen::Vector3d> extra_pts;
  std::vector<RouteProjection> extra_proj;
  std::vector<double> extra_h, extra_res;
  if (cfg_.riser_history_frames > 1 && !scan_history_.empty()) {
    for (const auto& sl : scan_history_) {
      for (const auto& ep : sl.points_prior) {
        const auto pr = poly.Project(ep);
        if (std::abs(pr.u) > cfg_.svd_lateral_limit) continue;
        const auto hit = planner_.Query(Eigen::Vector3d(ep.x(), ep.y(), pr.foot.z()), cfg_.tau_p);
        if (!hit.traversable) continue;
        extra_pts.push_back(ep);
        extra_proj.push_back(pr);
        extra_h.push_back(hit.z);
        extra_res.push_back(ep.z() - hit.z);
      }
    }
  }

  // 4. Sliding-slice SVD planes h_hat(x,y) & 2D PCA verified risers R_live (Eq. 12).
  const auto plane = FitSlidingPlanes(
      aligned, proj, residual, cfg_.svd_lateral_limit,
      extra_pts.empty() ? nullptr : &extra_pts,
      extra_pts.empty() ? nullptr : &extra_proj,
      extra_pts.empty() ? nullptr : &extra_res);

  std::vector<std::uint8_t> risers(n, 0);
  if (any_non_flat) {
    risers = DetectVerifiedRisers(
        aligned, proj, h_prior, flat_mask, cfg_.tau_p, planner_.surface().max_step,
        extra_pts.empty() ? nullptr : &extra_pts,
        extra_pts.empty() ? nullptr : &extra_proj,
        extra_pts.empty() ? nullptr : &extra_h);
  }

  // 5. Two-branch traversability classification (Paper Eq. 12) + map-backed step-link risers.
  const double max_step = planner_.surface().max_step;
  for (std::size_t i = 0; i < n; ++i) {
    if (!flat_mask[i] && !risers[i] && cfg_.enable_step_link_risers && !blocked_prior[i] &&
        std::abs(proj[i].u) <= 1.50) {
      if (planner_.MatchesStepLinkRiser(aligned[i], proj[i].foot.z(), cfg_.tau_p, cfg_.tau_obs)) {
        risers[i] = 1;
        out.step_link_riser_hits += 1;
      }
    }
    if (risers[i]) out.riser_hits += 1;
    const double h = h_prior[i];
    if (!std::isfinite(h)) {
      if (risers[i]) {
        out.support_mask[i] = 1;
        out.ground_hits += 1;
      } else {
        out.obstacle_hits += 1;
      }
      continue;
    }
    const double r = residual[i];
    const double pl = plane[i];
    const bool has_pl = std::isfinite(pl);
    const bool close = std::abs(r) <= cfg_.tau_p;
    bool is_ground = false;

    if (flat_mask[i]) {
      const double ref_z = has_pl ? std::min(h, pl) : h;
      const bool below_obs = aligned[i].z() < ref_z + cfg_.tau_obs;
      const bool tight_or_plane = has_pl || (std::abs(r) < cfg_.tau_obs);
      is_ground = close && below_obs && tight_or_plane && (r >= -cfg_.tau_obs);
      if (!is_ground && aligned[i].z() >= ref_z + cfg_.tau_obs &&
          aligned[i].z() <= ref_z + cfg_.low_obs_max_height) {
        out.low_obstacle_mask[i] = 1;
        out.low_obstacle_hits += 1;
      }
    } else {
      const bool plane_ok = close && has_pl && ((aligned[i].z() - pl) < cfg_.tau_obs);
      const bool tread_ok = std::abs(r) < cfg_.tau_obs;
      is_ground = (plane_ok || tread_ok || risers[i] != 0) && (r >= -max_step);
    }

    if (is_ground) {
      out.support_mask[i] = 1;
      out.ground_hits += 1;
      if (offroute_mask[i]) out.offroute_hits += 1;
    } else {
      out.obstacle_hits += 1;
    }
  }

  // Save stride-capped aligned returns to short-window history for sparse Mid-360s next frame.
  if (cfg_.riser_history_frames > 1) {
    HistorySlice slice;
    slice.stamp = stamp_sec;
    const std::size_t hist_stride = n > 2000 ? (n / 1500) : 1;
    slice.points_prior.reserve(n / hist_stride + 1);
    for (std::size_t i = 0; i < n; i += hist_stride) {
      if (std::isfinite(h_prior[i]) && std::abs(proj[i].u) <= cfg_.svd_lateral_limit) {
        slice.points_prior.push_back(aligned[i]);
      }
    }
    scan_history_.push_back(std::move(slice));
  }

  // 6. Multi-frame 3D ray consistency pit detection (Eq. 13).
  std::vector<Eigen::Vector3d> exclusions_prior;
  DetectRayDrops(aligned, origin_prior, h_prior, flat_mask, window, local_arc,
                 out.support_mask, stamp_sec, exclusions_prior);
  aligner_.ToOdomFrameBatch(exclusions_prior, out.exclusions_odom);

  // 6b. Bounded multi-level landing handoff (runs strictly post-classification & post-pit).
  if (cfg_.enable_landing_handoff) {
    const auto body_proj = poly.Project(aligner_.ToPriorFrame(support_anchor));
    const double body_lat = (aligner_.ToPriorFrame(support_anchor).head<2>() -
                             body_proj.foot.head<2>())
                                .norm();
    ApplyLandingHandoff(aligned, body_map, support_anchor, proj, h_prior,
                        blocked_prior, risers, body_lat, stamp_sec, out);
  }

  // 6c. Near-field temporal speckle filter (drops isolated flying non-support pixels only).
  if (cfg_.enable_speckle_filter) {
    ApplySpeckleFilter(aligned, origin_prior, stamp_sec, out);
  }

  // 7. Body-height reference path transformed back into odometry frame.
  std::vector<Eigen::Vector3d> ref_prior(densified_route_.begin() + lo,
                                         densified_route_.begin() + hi);
  for (auto& rp : ref_prior) rp.z() += cfg_.base_height;
  aligner_.ToOdomFrameBatch(ref_prior, out.reference_odom);

  last_stamp_ = stamp_sec;
  out.compute_ms = std::chrono::duration<double, std::milli>(
                       std::chrono::steady_clock::now() - t0)
                       .count();
  return out;
}

}  // namespace tgs_core
