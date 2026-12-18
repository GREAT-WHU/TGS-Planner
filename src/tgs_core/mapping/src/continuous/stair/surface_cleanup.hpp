#pragma once
#include "surface_types.hpp"
#include "topology.hpp"
#include <json/json.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace unified_surface {
namespace surface_cleanup {

namespace detail {
using I = std::int64_t;
using U = std::uint64_t;

struct XY {
  I x = 0, y = 0;
  bool operator==(const XY& o) const { return x == o.x && y == o.y; }
};

inline U mix(U a) {
  a ^= a >> 30;
  a *= 0xbf58476d1ce4e5b9ULL;
  a ^= a >> 27;
  a *= 0x94d049bb133111ebULL;
  return a ^ (a >> 31);
}

struct XYHash {
  std::size_t operator()(const XY& p) const {
    return std::size_t(mix(U(p.x)) ^ (mix(U(p.y)) + 0x9e3779b97f4a7c15ULL));
  }
};

inline double cellMeanZ(const SurfaceCell& c) {
  return 0.25 * (c.z[0] + c.z[1] + c.z[2] + c.z[3]);
}

inline void fitCellPlaneFromCorners(SurfaceCell& c, double r) {
  const double z0 = c.z[0], z1 = c.z[1], z2 = c.z[2], z3 = c.z[3];
  const double gx = ((z1 + z3) - (z0 + z2)) / (2.0 * r);
  const double gy = ((z2 + z3) - (z0 + z1)) / (2.0 * r);
  const double zm = 0.25 * (z0 + z1 + z2 + z3);
  const double xc = (double(c.x) + 0.5) * r;
  const double yc = (double(c.y) + 0.5) * r;
  c.reference_plane = {gx, gy, zm - gx * xc - gy * yc};
  c.reference_valid = true;
}

inline void clearOptionalProvenance(SurfaceModel& model) {
  model.cell_origins.clear();
  model.cell_measured_scores.clear();
  model.cell_measured_sources.clear();
  model.cell_measured_source_planes.clear();
  model.cell_noncarrying_sources.clear();
  model.cell_noncarrying_source_planes.clear();
  model.cell_measured_anchor_RAW.clear();
  model.cell_field_sources.clear();
  model.cell_field_source_planes.clear();
  model.cell_field_anchor_sources.clear();
  model.cell_unmeasured_walk_XY_sources.clear();
}

struct TrajMatch {
  bool found = false;
  double min_dz = std::numeric_limits<double>::infinity();
  double min_xy = std::numeric_limits<double>::infinity();
};

// Exact closest-XY segment projection index onto the trajectory ground path.
// Ranking by XY distance FIRST prevents a false sheet on a sloped staircase from
// matching a trajectory point 1 m downhill at the wrong elevation.
struct TrajIndex {
  struct Seg {
    Point a, b;
    double len2 = 0.0;
  };
  double cell_size = 0.50;
  std::vector<Seg> segs;
  std::unordered_map<XY, std::vector<std::size_t>, XYHash> buckets;

  explicit TrajIndex(const std::vector<Point>& path, double max_seg = 4.0) {
    if (path.empty()) return;
    auto insert_seg = [&](const Point& a, const Point& b) {
      const double dx = b[0] - a[0], dy = b[1] - a[1];
      const double len2 = dx * dx + dy * dy;
      const std::size_t id = segs.size();
      segs.push_back({a, b, len2});
      const I bx0 = I(std::floor(std::min(a[0], b[0]) / cell_size)) - 1;
      const I bx1 = I(std::floor(std::max(a[0], b[0]) / cell_size)) + 1;
      const I by0 = I(std::floor(std::min(a[1], b[1]) / cell_size)) - 1;
      const I by1 = I(std::floor(std::max(a[1], b[1]) / cell_size)) + 1;
      for (I bx = bx0; bx <= bx1; ++bx) {
        for (I by = by0; by <= by1; ++by) {
          buckets[{bx, by}].push_back(id);
        }
      }
    };
    if (path.size() == 1) {
      insert_seg(path[0], path[0]);
      return;
    }
    for (std::size_t i = 1; i < path.size(); ++i) {
      const auto& a = path[i - 1];
      const auto& b = path[i];
      const double dxy = std::hypot(b[0] - a[0], b[1] - a[1]);
      if (!std::isfinite(dxy) || dxy > max_seg) {
        insert_seg(a, a);
        insert_seg(b, b);
      } else {
        insert_seg(a, b);
      }
    }
  }

  // Returns closest-in-XY projection among trajectory segments within max_xy and max_dz of (x, y, z).
  TrajMatch matchNearestXY(double x, double y, double z, double max_xy, double max_dz) const {
    TrajMatch best;
    if (segs.empty()) return best;
    const I bx0 = I(std::floor((x - max_xy) / cell_size));
    const I bx1 = I(std::floor((x + max_xy) / cell_size));
    const I by0 = I(std::floor((y - max_xy) / cell_size));
    const I by1 = I(std::floor((y + max_xy) / cell_size));
    const double max_xy2 = max_xy * max_xy;
    double best_key = std::numeric_limits<double>::infinity();
    for (I bx = bx0; bx <= bx1; ++bx) {
      for (I by = by0; by <= by1; ++by) {
        auto it = buckets.find({bx, by});
        if (it == buckets.end()) continue;
        for (std::size_t id : it->second) {
          const auto& s = segs[id];
          double t = 0.0;
          if (s.len2 > 1e-12) {
            t = ((x - s.a[0]) * (s.b[0] - s.a[0]) + (y - s.a[1]) * (s.b[1] - s.a[1])) / s.len2;
            t = std::max(0.0, std::min(1.0, t));
          }
          const double px = s.a[0] + t * (s.b[0] - s.a[0]);
          const double py = s.a[1] + t * (s.b[1] - s.a[1]);
          const double pz = s.a[2] + t * (s.b[2] - s.a[2]);
          const double d2 = (x - px) * (x - px) + (y - py) * (y - py);
          if (d2 > max_xy2) continue;
          const double dz = std::abs(z - pz);
          if (dz > max_dz) continue;
          const double dxy = std::sqrt(d2);
          // Rank primarily by XY closeness so sloped staircases compare against
          // the exact trajectory height directly above (x, y), not a downhill pose.
          const double key = dxy + 0.15 * dz;
          if (!best.found || key < best_key) {
            best.found = true;
            best.min_xy = dxy;
            best.min_dz = dz;
            best_key = key;
          }
        }
      }
    }
    return best;
  }
};

}  // namespace detail

inline bool preLabelEnabled(const Config& cfg) {
  return !cfg.clip_partial_domains || cfg.min_layer_separation > 0.0 ||
         cfg.max_cell_slope > 0.0 || cfg.fill_enclosed_holes;
}

// Identify a verified flat horizontal ground patch directly beneath an anchor
// sensor pose. Used only to reject stationary crouch-to-stand / stand-to-crouch
// frames at the very start or end of a trajectory without affecting stairs.
inline bool verifyStationaryFlatFloor(const std::vector<Point>& cloud, const Point& anchor,
                                      double half_width, double& floor_z) {
  if (cloud.empty()) return false;
  const double radius = std::max(0.25, half_width);
  const double r2 = radius * radius;
  std::vector<double> zs;
  std::set<std::pair<int, int>> bins;
  double min_dx = 1e9, max_dx = -1e9, min_dy = 1e9, max_dy = -1e9;
  for (const auto& p : cloud) {
    const double dx = p[0] - anchor[0];
    const double dy = p[1] - anchor[1];
    const double dz = p[2] - anchor[2];
    if (dx * dx + dy * dy > r2 || dz < -0.55 || dz > -0.32) continue;
    zs.push_back(dz);
    bins.emplace(int(std::floor(dx / 0.10)), int(std::floor(dy / 0.10)));
    if (dx < min_dx) min_dx = dx;
    if (dx > max_dx) max_dx = dx;
    if (dy < min_dy) min_dy = dy;
    if (dy > max_dy) max_dy = dy;
  }
  if (zs.size() < 12 || bins.size() < 8) return false;
  if (min_dx > -0.08 || max_dx < 0.08 || min_dy > -0.08 || max_dy < 0.08) return false;
  std::sort(zs.begin(), zs.end());
  const double med = (zs.size() & 1) ? zs[zs.size() / 2] : 0.5 * (zs[zs.size() / 2 - 1] + zs[zs.size() / 2]);
  std::vector<double> abs_res(zs.size());
  for (std::size_t i = 0; i < zs.size(); ++i) abs_res[i] = std::abs(zs[i] - med);
  std::sort(abs_res.begin(), abs_res.end());
  const double pos = 0.90 * double(abs_res.size() - 1);
  const std::size_t lo = std::size_t(std::floor(pos));
  const std::size_t hi = std::min(abs_res.size() - 1, lo + 1);
  const double p90 = abs_res[lo] + (pos - double(lo)) * (abs_res[hi] - abs_res[lo]);
  if (p90 > 0.025) return false;
  floor_z = med + anchor[2];
  return std::isfinite(floor_z);
}

inline std::size_t detectStationaryPostureEdge(const std::vector<Point>& traj, bool from_end,
                                               const std::vector<Point>& raw,
                                               const std::vector<Point>& ground,
                                               const Config& cfg) {
  const std::size_t n = traj.size();
  if (n < 6) return 0;
  auto at = [&](std::size_t i) -> const Point& { return from_end ? traj[n - 1 - i] : traj[i]; };
  const std::size_t limit = std::min<std::size_t>(30, n - 2);
  const double max_xy = cfg.stationary_posture_max_xy;
  const double max_path_xy = std::max(0.14, 1.75 * max_xy);
  for (std::size_t j = 3; j < limit; ++j) {
    double max_disp_xy = 0.0, path_xy = 0.0;
    double min_dz = 1e9, max_dz = -1e9;
    int rising_steps = 0;
    for (std::size_t i = 0; i <= j; ++i) {
      const double d0 = std::hypot(at(i)[0] - at(0)[0], at(i)[1] - at(0)[1]);
      if (d0 > max_disp_xy) max_disp_xy = d0;
      if (i > 0) {
        path_xy += std::hypot(at(i)[0] - at(i - 1)[0], at(i)[1] - at(i - 1)[1]);
        const double dz = at(i)[2] - at(i - 1)[2];
        if (dz < min_dz) min_dz = dz;
        if (dz > max_dz) max_dz = dz;
        if (dz > 0.02) ++rising_steps;
      }
    }
    if (max_disp_xy > max_xy || path_xy > max_path_xy) break;
    const double total_dz = at(j)[2] - at(0)[2];
    const double first_dz = at(1)[2] - at(0)[2];
    if (total_dz < cfg.stationary_posture_min_dz || total_dz > cfg.stationary_posture_max_dz ||
        std::abs(first_dz) >= 0.025 || min_dz < -0.015 || max_dz > 0.12 || rising_steps < 2) {
      continue;
    }
    if (std::abs(at(j + 1)[2] - at(j)[2]) > 0.025 ||
        std::hypot(at(j + 1)[0] - at(j)[0], at(j + 1)[1] - at(j)[1]) > 1.3) {
      continue;
    }
    double floor_raw = 0.0;
    if (!verifyStationaryFlatFloor(raw, at(j), cfg.robot_half_width, floor_raw)) continue;
    if (!ground.empty()) {
      double floor_gnd = 0.0;
      if (!verifyStationaryFlatFloor(ground, at(j), cfg.robot_half_width, floor_gnd) ||
          std::abs(floor_raw - floor_gnd) > 0.025) {
        continue;
      }
    }
    const double h0 = at(0)[2] - floor_raw;
    const double hj = at(j)[2] - floor_raw;
    if (h0 >= 0.09 && h0 <= 0.29 && hj >= 0.34 && hj <= 0.52) {
      return j;
    }
  }
  return 0;
}

inline void filterStationaryPostureEnds(std::vector<Point>& traj, const std::vector<Point>& raw,
                                        const std::vector<Point>& ground, const Config& cfg,
                                        Json::Value& stats) {
  stats["enabled"] = cfg.filter_stationary_posture_ends;
  stats["original_rows"] = Json::UInt64(traj.size());
  stats["trimmed_start"] = Json::UInt64(0);
  stats["trimmed_end"] = Json::UInt64(0);
  stats["applied"] = false;
  if (!cfg.filter_stationary_posture_ends || traj.size() < 6 || raw.empty()) {
    stats["retained_rows"] = Json::UInt64(traj.size());
    return;
  }
  std::size_t trim_start = detectStationaryPostureEdge(traj, false, raw, ground, cfg);
  std::size_t trim_end = detectStationaryPostureEdge(traj, true, raw, ground, cfg);
  if (trim_start + trim_end >= traj.size() || traj.size() - trim_start - trim_end < 6) {
    trim_start = 0;
    trim_end = 0;
  }
  if (trim_start > 0 || trim_end > 0) {
    traj = std::vector<Point>(traj.begin() + std::ptrdiff_t(trim_start),
                              traj.end() - std::ptrdiff_t(trim_end));
    stats["trimmed_start"] = Json::UInt64(trim_start);
    stats["trimmed_end"] = Json::UInt64(trim_end);
    stats["applied"] = true;
  }
  stats["retained_rows"] = Json::UInt64(traj.size());
}

// Condition dense high-rate robot odometry trajectories (e.g. 10-100 Hz /odom with
// quadruped gait vertical bobbing) into smooth keyframe spacing so instantaneous
// |dz|/dxy spikes do not fracture stair priors. Already-sparse 1 Hz keyframe
// trajectories (median step >= 0.42 * spacing) are passed through unchanged.
inline void conditionTrajectory(std::vector<Point>& traj, const Config& cfg, Json::Value& stats) {
  stats["original_rows"] = Json::UInt64(traj.size());
  stats["applied"] = false;
  if (cfg.trajectory_keyframe_spacing <= 0.0 || traj.size() < 6) {
    stats["conditioned_rows"] = Json::UInt64(traj.size());
    return;
  }
  std::vector<double> steps;
  steps.reserve(traj.size());
  for (std::size_t i = 1; i < traj.size(); ++i) {
    const double dx = traj[i][0] - traj[i - 1][0];
    const double dy = traj[i][1] - traj[i - 1][1];
    const double dz = traj[i][2] - traj[i - 1][2];
    const double d = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (d > 1e-4) steps.push_back(d);
  }
  if (steps.empty()) {
    stats["conditioned_rows"] = Json::UInt64(traj.size());
    return;
  }
  std::nth_element(steps.begin(), steps.begin() + steps.size() / 2, steps.end());
  const double med_step = steps[steps.size() / 2];
  stats["median_step_m"] = med_step;
  if (med_step >= 0.42 * cfg.trajectory_keyframe_spacing) {
    stats["conditioned_rows"] = Json::UInt64(traj.size());
    return;
  }

  // Partition before taking any averages. A jump in the source poses must
  // remain visible to the measured-tread check, even after distance sampling.
  std::vector<std::size_t> segment(traj.size(), 0);
  for (std::size_t i = 1; i < traj.size(); ++i) {
    const auto& a = traj[i - 1];
    const auto& b = traj[i];
    const double dxy = std::hypot(b[0] - a[0], b[1] - a[1]);
    const double dz = std::abs(b[2] - a[2]);
    const bool cut = !std::isfinite(dxy) || !std::isfinite(dz) ||
        std::hypot(dxy, dz) > cfg.trajectory_max_segment ||
        dxy > cfg.walk_max_source_step ||
        dz > cfg.walk_max_source_height_step + cfg.walk_max_source_grade * dxy;
    segment[i] = segment[i - 1] + (cut ? 1 : 0);
    if (cut) stats["protected_source_intervals"].append(Json::UInt64(i - 1));
  }
  std::vector<Point> work = traj;
  const int win = cfg.trajectory_smooth_window;
  if (win >= 3) {
    const int half = win / 2;
    for (std::size_t i = 0; i < traj.size(); ++i) {
      if (i < std::size_t(half) || i + std::size_t(half) >= traj.size()) continue;
      if (segment[i - half] != segment[i + half]) continue;
      Point sum{{0.0, 0.0, 0.0}};
      const int cnt = 2 * half + 1;
      for (int k = -half; k <= half; ++k) {
        sum[0] += traj[i + k][0];
        sum[1] += traj[i + k][1];
        sum[2] += traj[i + k][2];
      }
      work[i] = {sum[0] / cnt, sum[1] / cnt, sum[2] / cnt};
    }
  }

  std::vector<Point> kept;
  kept.reserve(work.size());
  kept.push_back(work.front());
  const double min_d = cfg.trajectory_keyframe_spacing;
  for (std::size_t i = 1; i + 1 < work.size(); ++i) {
    const auto& prev = kept.back();
    const double d = std::hypot(work[i][0] - prev[0], work[i][1] - prev[1], work[i][2] - prev[2]);
    if (segment[i - 1] != segment[i] || segment[i] != segment[i + 1] || d >= min_d)
      kept.push_back(work[i]);
  }
  const auto& last = work.back();
  const auto& back = kept.back();
  if (std::hypot(last[0] - back[0], last[1] - back[1], last[2] - back[2]) > 1e-4) {
    kept.push_back(last);
  }
  if (kept.size() >= 3) {
    traj = std::move(kept);
    stats["applied"] = true;
  }
  stats["conditioned_rows"] = Json::UInt64(traj.size());
}

inline void preLabelCleanup(SurfaceModel& model, const std::vector<Point>& ground_path, Json::Value& stats) {
  using namespace detail;
  const auto& cfg = model.config;
  if (!preLabelEnabled(cfg) || model.cells.empty()) return;

  const double r = cfg.resolution;
  const double full_area = r * r;
  bool modified = false;
  std::uint64_t dropped_tiny_partial = 0;
  std::uint64_t dropped_steep = 0;
  std::uint64_t dropped_close_layers = 0;
  std::uint64_t filled_holes = 0;

  // Preserve original support ratio before normalizing to full grid squares.
  std::vector<double> orig_ratio(model.cells.size(), 1.0);
  for (std::size_t i = 0; i < model.cells.size(); ++i) {
    orig_ratio[i] = std::max(0.0, std::min(1.0, model.cells[i].support_area / full_area));
  }

  // 1) Remove ragged partial-domain sliver clipping and tiny rim slivers.
  if (!cfg.clip_partial_domains) {
    if (!model.domains.empty()) {
      model.domains.clear();
      modified = true;
    }
    std::vector<SurfaceCell> kept;
    std::vector<double> kept_ratio;
    kept.reserve(model.cells.size());
    kept_ratio.reserve(model.cells.size());
    for (std::size_t i = 0; i < model.cells.size(); ++i) {
      auto c = model.cells[i];
      const bool traj = (c.evidence & TrajectorySupport) != 0;
      if (!traj && cfg.min_partial_support_ratio > 0.0 && orig_ratio[i] < cfg.min_partial_support_ratio) {
        ++dropped_tiny_partial;
        modified = true;
        continue;
      }
      c.support_area = full_area;
      c.evidence &= ~BoundaryFeature;
      kept.push_back(std::move(c));
      kept_ratio.push_back(orig_ratio[i]);
    }
    model.cells = std::move(kept);
    orig_ratio = std::move(kept_ratio);
  }

  // Partial domains carry cell indices. Rebuild the ownership table on each
  // compaction, including the pre-topology pass that removes steep layers.
  const auto remapDomains = [&](const std::vector<std::size_t>& map) {
    auto& domains = model.domains;
    domains.erase(std::remove_if(domains.begin(),domains.end(),[&](SurfaceDomain& d) {
      if (d.owner >= map.size()) throw std::logic_error("Invalid domain owner");
      d.owner = map[d.owner];
      return d.owner == std::numeric_limits<std::size_t>::max();
    }),domains.end());
  };

  // 2) Drop extreme un-physical near-vertical sliver cells (non-trajectory).
  if (cfg.max_cell_slope > 0.0) {
    std::vector<std::size_t> owner(model.cells.size(),std::numeric_limits<std::size_t>::max());
    const double max_corner_span = std::max(cfg.max_step * 1.45, cfg.max_cell_slope * r * 1.55);
    std::vector<SurfaceCell> kept;
    std::vector<double> kept_ratio;
    kept.reserve(model.cells.size());
    kept_ratio.reserve(model.cells.size());
    for (std::size_t i = 0; i < model.cells.size(); ++i) {
      const auto& c = model.cells[i];
      const bool traj = (c.evidence & TrajectorySupport) != 0;
      const double slope = std::hypot(c.reference_plane[0], c.reference_plane[1]);
      const double zmin = std::min({c.z[0], c.z[1], c.z[2], c.z[3]});
      const double zmax = std::max({c.z[0], c.z[1], c.z[2], c.z[3]});
      if (!traj && (slope > cfg.max_cell_slope || (zmax - zmin) > max_corner_span)) {
        ++dropped_steep;
        modified = true;
        continue;
      }
      owner[i]=kept.size();
      kept.push_back(c);
      kept_ratio.push_back(orig_ratio[i]);
    }
    remapDomains(owner);
    model.cells = std::move(kept);
    orig_ratio = std::move(kept_ratio);
  }

  // 3) Deduplicate overlapping duplicate mini-sheets in the same (x, y) column within min_layer_separation.
  if (cfg.min_layer_separation > 0.0 && !model.cells.empty()) {
    std::unordered_map<XY, std::vector<std::size_t>, XYHash> cols;
    cols.reserve(model.cells.size());
    std::vector<double> mean_z(model.cells.size(), 0.0);
    for (std::size_t i = 0; i < model.cells.size(); ++i) {
      mean_z[i] = cellMeanZ(model.cells[i]);
      cols[{model.cells[i].x, model.cells[i].y}].push_back(i);
    }

    constexpr int dx4[4] = {-1, 1, 0, 0};
    constexpr int dy4[4] = {0, 0, -1, 1};
    std::vector<int> nbr4(model.cells.size(), 0);
    for (std::size_t i = 0; i < model.cells.size(); ++i) {
      const auto& c = model.cells[i];
      int count = 0;
      for (int d = 0; d < 4; ++d) {
        auto it = cols.find({c.x + dx4[d], c.y + dy4[d]});
        if (it == cols.end()) continue;
        for (std::size_t j : it->second) {
          if (std::abs(mean_z[j] - mean_z[i]) <= cfg.max_step + 0.02) {
            ++count;
            break;
          }
        }
      }
      nbr4[i] = count;
    }

    TrajIndex traj_idx(ground_path);
    std::vector<double> priority(model.cells.size(), 0.0);
    for (std::size_t i = 0; i < model.cells.size(); ++i) {
      const auto& c = model.cells[i];
      const double cx = (double(c.x) + 0.5) * r;
      const double cy = (double(c.y) + 0.5) * r;
      const double zc = mean_z[i];
      double s = 0.0;
      const bool traj = (c.evidence & TrajectorySupport) != 0;
      // Rank by nearest XY projection on the same floor.
      const auto tm = traj_idx.matchNearestXY(cx, cy, zc, cfg.layer_match_xy, cfg.layer_match_z);
      if (traj) s += cfg.layer_traj_weight;
      if (tm.found) {
        // Height fidelity to the exact trajectory directly above (cx, cy) dominates over
        // TrajectorySupport flags inherited from adjacent turns/flights!
        s += cfg.layer_match_weight - cfg.layer_z_penalty * tm.min_dz - cfg.layer_xy_penalty * tm.min_xy;
      }
      s += cfg.layer_neighbor_weight * double(nbr4[i]);
      if (c.evidence & GroundSupport) s += cfg.layer_ground_weight;
      if (c.evidence & ObservedChartSupport) s += cfg.layer_chart_weight;
      if (c.evidence & RawSupport) s += cfg.layer_raw_weight;
      const double slope = std::hypot(c.reference_plane[0], c.reference_plane[1]);
      if (slope > cfg.layer_slope_limit) s -= cfg.layer_slope_penalty * (slope - cfg.layer_slope_limit);
      s += cfg.layer_area_weight * orig_ratio[i];
      if (!traj && !tm.found) s -= cfg.layer_elevation_penalty * zc;
      priority[i] = s;
    }

    std::vector<unsigned char> keep(model.cells.size(), 1);
    for (auto& kv : cols) {
      auto& ids = kv.second;
      if (ids.size() <= 1) continue;
      std::sort(ids.begin(), ids.end(), [&](std::size_t a, std::size_t b) {
        if (priority[a] != priority[b]) return priority[a] > priority[b];
        return a < b;
      });
      std::vector<double> kept_z;
      kept_z.reserve(ids.size());
      for (std::size_t id : ids) {
        bool conflict = false;
        for (double kz : kept_z) {
          if (std::abs(mean_z[id] - kz) < cfg.min_layer_separation) {
            conflict = true;
            break;
          }
        }
        if (conflict) {
          keep[id] = 0;
          ++dropped_close_layers;
          modified = true;
        } else {
          kept_z.push_back(mean_z[id]);
        }
      }
    }

    if (dropped_close_layers > 0) {
      std::vector<SurfaceCell> compact;
      std::vector<std::size_t> owner(model.cells.size(),std::numeric_limits<std::size_t>::max());
      compact.reserve(model.cells.size() - dropped_close_layers);
      for (std::size_t i = 0; i < model.cells.size(); ++i) {
        if (keep[i]) { owner[i]=compact.size(); compact.push_back(std::move(model.cells[i])); }
      }
      remapDomains(owner);
      model.cells = std::move(compact);
    }
  }

  // 4) Complete pinholes with four cardinal neighbours. A three-sided
  // notch also needs a nearby executed segment on this elevation. Only
  // original neighbours may support it, so it cannot grow into open space.
  if (cfg.fill_enclosed_holes && !model.cells.empty()) {
    const TrajIndex executed(ground_path, cfg.trajectory_max_segment);
    constexpr int dx4[4] = {-1, 1, 0, 0};  // W, E, S, N
    constexpr int dy4[4] = {0, 0, -1, 1};
    const double sep_guard = std::max(0.55, cfg.min_layer_separation);
    for (int pass = 0; pass < 2; ++pass) {
      std::unordered_map<XY, std::vector<std::size_t>, XYHash> cols;
      cols.reserve(model.cells.size() * 2);
      std::vector<double> mean_z(model.cells.size(), 0.0);
      for (std::size_t i = 0; i < model.cells.size(); ++i) {
        mean_z[i] = cellMeanZ(model.cells[i]);
        cols[{model.cells[i].x, model.cells[i].y}].push_back(i);
      }
      std::unordered_map<XY, unsigned char, XYHash> cands;
      cands.reserve(model.cells.size());
      for (const auto& c : model.cells) {
        for (int d = 0; d < 4; ++d) cands[{c.x + dx4[d], c.y + dy4[d]}] = 1;
      }
      std::vector<SurfaceCell> added;
      for (const auto& kv : cands) {
        const XY xy = kv.first;
        std::array<std::vector<std::size_t>, 4> dir_cells;
        int non_empty_dirs = 0;
        for (int d = 0; d < 4; ++d) {
          auto it = cols.find({xy.x + dx4[d], xy.y + dy4[d]});
          if (it != cols.end() && !it->second.empty()) {
            dir_cells[d] = it->second;
            ++non_empty_dirs;
          }
        }
        if (non_empty_dirs < 3) continue;

        std::vector<double> existing_z;
        auto self_it = cols.find(xy);
        if (self_it != cols.end()) {
          for (std::size_t id : self_it->second) existing_z.push_back(mean_z[id]);
        }
        std::vector<double> seeds;
        for (int d = 0; d < 4; ++d) {
          for (std::size_t id : dir_cells[d]) seeds.push_back(mean_z[id]);
        }
        std::sort(seeds.begin(), seeds.end());

        std::vector<double> added_z_here;
        for (double zs : seeds) {
          bool skip = false;
          for (double ez : existing_z) if (std::abs(zs - ez) < sep_guard) { skip = true; break; }
          for (double az : added_z_here) if (std::abs(zs - az) < sep_guard) { skip = true; break; }
          if (skip) continue;

          std::array<std::size_t, 4> best_id{};
          std::array<bool, 4> has_dir{false, false, false, false};
          int matched_dirs = 0;
          double zmin = std::numeric_limits<double>::infinity();
          double zmax = -std::numeric_limits<double>::infinity();
          double zsum = 0.0;
          for (int d = 0; d < 4; ++d) {
            double best_err = cfg.max_step + 1e-6;
            std::size_t bid = 0;
            bool ok = false;
            for (std::size_t id : dir_cells[d]) {
              const double err = std::abs(mean_z[id] - zs);
              if (err < best_err) { best_err = err; bid = id; ok = true; }
            }
            if (ok) {
              has_dir[d] = true; best_id[d] = bid; ++matched_dirs;
              zmin = std::min(zmin, mean_z[bid]);
              zmax = std::max(zmax, mean_z[bid]);
              zsum += mean_z[bid];
            }
          }
          if (matched_dirs < 3 || (zmax - zmin) > cfg.max_step * 1.15) continue;
          if (matched_dirs == 3 &&
              (pass || !executed.matchNearestXY((xy.x+.5)*r,(xy.y+.5)*r,zsum/matched_dirs,
                                                cfg.robot_half_width,cfg.support_band).found)) continue;

          const double zm = zsum / double(matched_dirs);
          bool conflict = false;
          for (double ez : existing_z) if (std::abs(zm - ez) < sep_guard) { conflict = true; break; }
          for (double az : added_z_here) if (std::abs(zm - az) < sep_guard) { conflict = true; break; }
          if (conflict) continue;

          double gx = 0.0, gy = 0.0;
          if (has_dir[0] && has_dir[1]) {
            gx = (mean_z[best_id[1]] - mean_z[best_id[0]]) / (2.0 * r);
          } else {
            for (int d = 0; d < 4; ++d) if (has_dir[d]) gx += model.cells[best_id[d]].reference_plane[0];
            gx /= double(matched_dirs);
          }
          if (has_dir[2] && has_dir[3]) {
            gy = (mean_z[best_id[3]] - mean_z[best_id[2]]) / (2.0 * r);
          } else {
            for (int d = 0; d < 4; ++d) if (has_dir[d]) gy += model.cells[best_id[d]].reference_plane[1];
            gy /= double(matched_dirs);
          }
          gx = std::max(-1.0, std::min(1.0, gx));
          gy = std::max(-1.0, std::min(1.0, gy));
          const double xc = (double(xy.x) + 0.5) * r;
          const double yc = (double(xy.y) + 0.5) * r;
          const double z0 = zm - gx * xc - gy * yc;

          SurfaceCell cell;
          cell.x = xy.x;
          cell.y = xy.y;
          cell.reference_plane = {gx, gy, z0};
          cell.reference_valid = true;
          cell.evidence = BoundedCompletion;
          cell.cost = 0;
          cell.support_area = full_area;
          for (int k = 0; k < 4; ++k) {
            const double px = double(cell.x + (k & 1)) * r;
            const double py = double(cell.y + (k >> 1)) * r;
            cell.z[k] = gx * px + gy * py + z0;
          }
          added.push_back(cell);
          added_z_here.push_back(zm);
          ++filled_holes;
        }
      }
      if (added.empty()) break;
      model.cells.insert(model.cells.end(), added.begin(), added.end());
      modified = true;
    }
  }

  if (modified) {
    clearOptionalProvenance(model);
    if (!cfg.clip_partial_domains) model.domains.clear();
  }

  stats["dropped_tiny_partial_cells"] = Json::UInt64(dropped_tiny_partial);
  stats["dropped_steep_cells"] = Json::UInt64(dropped_steep);
  stats["dropped_close_layer_cells"] = Json::UInt64(dropped_close_layers);
  stats["filled_enclosed_hole_cells"] = Json::UInt64(filled_holes);
}

inline void postTopologyCleanup(SurfaceModel& model, const std::vector<Point>& ground_path,
                                TopologyStats& topology, Json::Value& stats) {
  using namespace detail;
  const auto& cfg = model.config;
  const double r = cfg.resolution;
  std::uint64_t pruned_cells = 0;
  std::uint64_t smoothed_vertices = 0;
  double max_smooth_shift = 0.0;

  // 1) Prune floating disconnected components & detached ceilings IN-PLACE (preserves exact
  // welded corners and links so zero fringe patches ever re-split).
  if (cfg.prune_disconnected_components && !model.cells.empty()) {
    const std::size_t n = model.cells.size();
    std::vector<std::vector<std::size_t>> adj(n);
    for (const auto& lk : model.links) {
      if (lk.first < n && lk.second < n) {
        adj[lk.first].push_back(lk.second);
        adj[lk.second].push_back(lk.first);
      }
    }
    std::vector<unsigned char> has_free_face(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
      if (model.cells[i].cost == 0) has_free_face[i] = 1;
    }
    for (const auto& leaf : model.label_leaves) {
      if (leaf.cell < n && leaf.cost == 0) has_free_face[leaf.cell] = 1;
    }

    std::vector<double> mean_z(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) mean_z[i] = cellMeanZ(model.cells[i]);

    TrajIndex traj_idx(ground_path);
    // Partition walkable cells into exact connected components, then keep only the primary
    // trajectory-supported building component (plus any large secondary walked component).
    std::vector<int> comp_id(n, -1);
    std::vector<std::size_t> comp_size;
    std::vector<std::size_t> comp_traj_hits;
    for (std::size_t i = 0; i < n; ++i) {
      if (!has_free_face[i] || comp_id[i] != -1) continue;
      const int cid = int(comp_size.size());
      std::size_t sz = 0, hits = 0;
      std::queue<std::size_t> cq;
      comp_id[i] = cid;
      cq.push(i);
      while (!cq.empty()) {
        const std::size_t u = cq.front();
        cq.pop();
        ++sz;
        const bool traj = (model.cells[u].evidence & TrajectorySupport) != 0;
        const double cx = (double(model.cells[u].x) + 0.5) * r;
        const double cy = (double(model.cells[u].y) + 0.5) * r;
        if (traj || traj_idx.matchNearestXY(cx, cy, mean_z[u], 0.55, 0.30).found) ++hits;
        for (std::size_t v : adj[u]) {
          if (has_free_face[v] && comp_id[v] == -1) {
            comp_id[v] = cid;
            cq.push(v);
          }
        }
      }
      comp_size.push_back(sz);
      comp_traj_hits.push_back(hits);
    }

    int primary_cid = -1;
    for (int cid = 0; cid < int(comp_size.size()); ++cid) {
      if (primary_cid < 0 ||
          std::make_pair(comp_traj_hits[cid], comp_size[cid]) >
              std::make_pair(comp_traj_hits[primary_cid], comp_size[primary_cid])) {
        primary_cid = cid;
      }
    }

    const std::size_t min_secondary = std::max<std::size_t>(60, std::size_t(std::max(0, cfg.min_component_cells)));
    std::vector<unsigned char> keep_comp(comp_size.size(), 0);
    if (primary_cid >= 0) keep_comp[primary_cid] = 1;
    for (int cid = 0; cid < int(comp_size.size()); ++cid) {
      if (cid == primary_cid) continue;
      if (comp_size[cid] >= min_secondary && comp_traj_hits[cid] >= 15) {
        keep_comp[cid] = 1;
      } else if (cfg.min_component_cells > 0 && comp_size[cid] >= std::size_t(cfg.min_component_cells) &&
                 comp_traj_hits[cid] > 0) {
        keep_comp[cid] = 1;
      }
    }

    std::vector<unsigned char> walk_keep(n, 0);
    for (std::size_t i = 0; i < n; ++i) {
      if (comp_id[i] >= 0 && keep_comp[comp_id[i]]) walk_keep[i] = 1;
    }

    // Keep obstacle border and solid interior obstacles directly connected to kept walkable ground (up to 4 hops).
    std::vector<unsigned char> keep = walk_keep;
    std::vector<int> blk_dist(n, -1);
    std::queue<std::size_t> bq;
    for (std::size_t i = 0; i < n; ++i) {
      if (!walk_keep[i]) continue;
      for (std::size_t v : adj[i]) {
        if (!has_free_face[v] && blk_dist[v] < 0) {
          blk_dist[v] = 1;
          keep[v] = 1;
          bq.push(v);
        }
      }
    }
    std::unordered_map<XY, std::vector<std::size_t>, XYHash> cols;
    cols.reserve(n);
    for (std::size_t i = 0; i < n; ++i) cols[{model.cells[i].x, model.cells[i].y}].push_back(i);
    for (std::size_t i = 0; i < n; ++i) {
      if (!walk_keep[i]) continue;
      const auto& c = model.cells[i];
      for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
          if (dx == 0 && dy == 0) continue;
          auto it = cols.find({c.x + dx, c.y + dy});
          if (it == cols.end()) continue;
          for (std::size_t v : it->second) {
            if (!has_free_face[v] && blk_dist[v] < 0 &&
                std::abs(mean_z[v] - mean_z[i]) <= cfg.max_step + 0.05) {
              blk_dist[v] = 1;
              keep[v] = 1;
              bq.push(v);
            }
          }
        }
      }
    }
    constexpr int kMaxBlockedHops = 4;
    while (!bq.empty()) {
      const std::size_t u = bq.front();
      bq.pop();
      if (blk_dist[u] >= kMaxBlockedHops) continue;
      for (std::size_t v : adj[u]) {
        if (!has_free_face[v] && blk_dist[v] < 0) {
          blk_dist[v] = blk_dist[u] + 1;
          keep[v] = 1;
          bq.push(v);
        }
      }
    }

    // Compact cells, vertices, links, label_leaves, and domains IN-PLACE without re-running CornerDSU.
    constexpr std::size_t kMissing = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> old_to_new(n, kMissing);
    std::vector<SurfaceCell> compact_cells;
    compact_cells.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
      if (keep[i]) {
        old_to_new[i] = compact_cells.size();
        compact_cells.push_back(std::move(model.cells[i]));
      } else {
        ++pruned_cells;
      }
    }

    if (pruned_cells > 0 && !compact_cells.empty()) {
      const std::size_t old_nv = model.vertices.size();
      std::vector<std::uint64_t> old_v_to_new(old_nv, std::numeric_limits<std::uint64_t>::max());
      std::vector<Point> compact_verts;
      compact_verts.reserve(old_nv);
      for (auto& c : compact_cells) {
        for (int k = 0; k < 4; ++k) {
          const auto ov = c.vertex[k];
          if (old_v_to_new[ov] == std::numeric_limits<std::uint64_t>::max()) {
            old_v_to_new[ov] = compact_verts.size();
            compact_verts.push_back(model.vertices[ov]);
          }
          c.vertex[k] = old_v_to_new[ov];
        }
      }

      std::vector<SurfaceLink> compact_links;
      compact_links.reserve(model.links.size());
      std::uint64_t smooth_cnt = 0, step_cnt = 0;
      for (const auto& lk : model.links) {
        if (lk.first >= n || lk.second >= n) continue;
        const auto na = old_to_new[lk.first];
        const auto nb = old_to_new[lk.second];
        if (na == kMissing || nb == kMissing || na == nb) continue;
        compact_links.push_back({std::min<U>(na, nb), std::max<U>(na, nb), lk.step});
        if (lk.step) ++step_cnt; else ++smooth_cnt;
      }
      std::sort(compact_links.begin(), compact_links.end(), [](const SurfaceLink& a, const SurfaceLink& b) {
        return std::tie(a.first, a.second, a.step) < std::tie(b.first, b.second, b.step);
      });

      if (!model.label_leaves.empty()) {
        std::vector<CellLabelLeaf> kept_leaves;
        kept_leaves.reserve(model.label_leaves.size());
        for (auto leaf : model.label_leaves) {
          if (leaf.cell < n && old_to_new[leaf.cell] != kMissing) {
            leaf.cell = old_to_new[leaf.cell];
            kept_leaves.push_back(leaf);
          }
        }
        model.label_leaves = std::move(kept_leaves);
      }
      if (!model.domains.empty()) {
        std::vector<SurfaceDomain> kept_domains;
        kept_domains.reserve(model.domains.size());
        for (auto& d : model.domains) {
          if (d.owner < n && old_to_new[d.owner] != kMissing) {
            d.owner = old_to_new[d.owner];
            kept_domains.push_back(std::move(d));
          }
        }
        model.domains = std::move(kept_domains);
      }

      model.cells = std::move(compact_cells);
      model.vertices = std::move(compact_verts);
      model.links = std::move(compact_links);
      clearOptionalProvenance(model);
      topology.output_cells = model.cells.size();
      topology.vertices = model.vertices.size();
      topology.smooth_links = smooth_cnt;
      topology.step_links = step_cnt;
    }
  }

  // 2) Bounded Laplacian Z-smoothing over smoothly welded vertices (flat floors & smooth stair pitches).
  if (cfg.surface_smooth_passes > 0 && cfg.surface_smooth_max_shift > 0.0 && !model.vertices.empty()) {
    const std::size_t nv = model.vertices.size();
    std::vector<unsigned char> pinned(nv, 0);
    for (const auto& lk : model.links) {
      if (!lk.step) continue;
      if (lk.first < model.cells.size()) {
        for (auto v : model.cells[lk.first].vertex) if (v < nv) pinned[v] = 1;
      }
      if (lk.second < model.cells.size()) {
        for (auto v : model.cells[lk.second].vertex) if (v < nv) pinned[v] = 1;
      }
    }

    std::vector<std::vector<std::uint64_t>> vadj(nv);
    constexpr int quad_edges[4][2] = {{0, 1}, {1, 3}, {3, 2}, {2, 0}};
    for (const auto& c : model.cells) {
      for (const auto& e : quad_edges) {
        const auto a = c.vertex[e[0]], b = c.vertex[e[1]];
        if (a < nv && b < nv && a != b) {
          vadj[a].push_back(b);
          vadj[b].push_back(a);
        }
      }
    }
    for (auto& nbrs : vadj) {
      std::sort(nbrs.begin(), nbrs.end());
      nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
    }

    std::vector<double> orig_z(nv), cur_z(nv), next_z(nv);
    for (std::size_t v = 0; v < nv; ++v) orig_z[v] = cur_z[v] = model.vertices[v][2];

    const double nbr_dz_cap = std::max(cfg.smooth_limit, cfg.max_step) + 0.06;
    const double max_shift = cfg.surface_smooth_max_shift;
    for (int pass = 0; pass < cfg.surface_smooth_passes; ++pass) {
      for (std::size_t v = 0; v < nv; ++v) {
        if (pinned[v] || vadj[v].empty()) {
          next_z[v] = cur_z[v];
          continue;
        }
        double sum = 0.0;
        int cnt = 0;
        for (auto u : vadj[v]) {
          if (std::abs(cur_z[u] - cur_z[v]) <= nbr_dz_cap) {
            sum += cur_z[u];
            ++cnt;
          }
        }
        if (cnt == 0) {
          next_z[v] = cur_z[v];
          continue;
        }
        const double alpha = (cnt >= 4) ? 0.55 : 0.30;
        double z = (1.0 - alpha) * cur_z[v] + alpha * (sum / double(cnt));
        z = std::max(orig_z[v] - max_shift, std::min(orig_z[v] + max_shift, z));
        next_z[v] = z;
      }
      cur_z.swap(next_z);
    }

    for (std::size_t v = 0; v < nv; ++v) {
      const double shift = std::abs(cur_z[v] - orig_z[v]);
      if (shift > 1e-9) {
        ++smoothed_vertices;
        max_smooth_shift = std::max(max_smooth_shift, shift);
      }
      model.vertices[v][2] = cur_z[v];
    }
    for (auto& c : model.cells) {
      for (int k = 0; k < 4; ++k) c.z[k] = model.vertices[c.vertex[k]][2];
      fitCellPlaneFromCorners(c, r);
    }
  }

  stats["pruned_disconnected_cells"] = Json::UInt64(pruned_cells);
  stats["smoothed_vertices"] = Json::UInt64(smoothed_vertices);
  stats["maximum_smooth_shift_m"] = max_smooth_shift;
}

}  // namespace surface_cleanup
}  // namespace unified_surface
