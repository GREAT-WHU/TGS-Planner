#pragma once
// Bounded supplemental observation admission for sparse field areas.
// Only admits revisit points near level revisited trajectory spans that are
// corroborated by 3 non-collinear original raw witnesses at the same elevation
// and have no lower original floor directly underneath (prevents box-top leaks).
#include "tgs/core.hpp"
#include "spatial.hpp"
#include <json/json.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <set>
#include <vector>

namespace unified_surface {
namespace revisit {

inline std::vector<Point> FilterRevisitCloud(const std::vector<Point>& primary_raw,
                                             const std::vector<Point>& extra_cloud,
                                             const std::vector<Point>& extra_traj,
                                             double sensor_height,
                                             Json::Value& report) {
  std::vector<Point> admitted;
  if (extra_cloud.empty() || extra_traj.size() < 2) return admitted;
  tgs::XYIndex raw_tree(primary_raw);
  std::vector<Point> level_poses;
  for (size_t i = 0; i < extra_traj.size(); ++i) {
    bool level = false;
    if (i > 0) {
      double dxy = std::hypot(extra_traj[i][0] - extra_traj[i - 1][0],
                              extra_traj[i][1] - extra_traj[i - 1][1]);
      double dz = std::abs(extra_traj[i][2] - extra_traj[i - 1][2]);
      if (dxy > 0.02 && dxy <= 1.5 && dz / dxy <= 0.15) level = true;
    }
    if (!level && i + 1 < extra_traj.size()) {
      double dxy = std::hypot(extra_traj[i + 1][0] - extra_traj[i][0],
                              extra_traj[i + 1][1] - extra_traj[i][1]);
      double dz = std::abs(extra_traj[i + 1][2] - extra_traj[i][2]);
      if (dxy > 0.02 && dxy <= 1.5 && dz / dxy <= 0.15) level = true;
    }
    if (level) level_poses.push_back(extra_traj[i]);
  }
  if (level_poses.empty()) return admitted;
  tgs::XYIndex pose_tree(level_poses);

  std::set<std::array<std::int64_t, 3>> dedup;
  for (const auto& p : primary_raw) {
    dedup.insert({std::llround(p[0] * 100.0), std::llround(p[1] * 100.0), std::llround(p[2] * 100.0)});
  }

  size_t off_traj = 0, lower_veto = 0, no_witness = 0, dup = 0;
  for (const auto& q : extra_cloud) {
    if (!std::isfinite(q[0]) || !std::isfinite(q[1]) || !std::isfinite(q[2])) continue;
    bool near_level = false;
    for (auto pid : pose_tree.radius(q, 1.5)) {
      const double nom_gnd = level_poses[pid][2] - sensor_height;
      if (std::abs(q[2] - nom_gnd) <= 0.14) { near_level = true; break; }
    }
    if (!near_level) { ++off_traj; continue; }

    // Check against original raw cloud: reject if lower floor exists underneath within 0.20 m.
    bool has_lower = false;
    std::vector<Point> same_h;
    for (auto rid : raw_tree.radius(q, 0.50)) {
      const auto& r = primary_raw[rid];
      const double dxy = std::hypot(r[0] - q[0], r[1] - q[1]);
      const double dz = q[2] - r[2];
      if (dxy <= 0.20 && dz >= 0.05 && dz <= 0.22) { has_lower = true; break; }
      if (std::abs(dz) <= 0.045) same_h.push_back(r);
    }
    if (has_lower) { ++lower_veto; continue; }

    // Require 3 non-collinear original raw witnesses at the same elevation.
    bool non_collinear = false;
    if (same_h.size() >= 3) {
      for (size_t a = 0; a < std::min<size_t>(same_h.size(), 16) && !non_collinear; ++a) {
        for (size_t b = a + 1; b < std::min<size_t>(same_h.size(), 16) && !non_collinear; ++b) {
          for (size_t c = b + 1; c < std::min<size_t>(same_h.size(), 16); ++c) {
            double area2 = std::abs((same_h[b][0] - same_h[a][0]) * (same_h[c][1] - same_h[a][1]) -
                                    (same_h[b][1] - same_h[a][1]) * (same_h[c][0] - same_h[a][0]));
            if (area2 > 0.005) { non_collinear = true; break; }
          }
        }
      }
    }
    if (!non_collinear) { ++no_witness; continue; }
    std::array<std::int64_t, 3> key{std::llround(q[0] * 100.0), std::llround(q[1] * 100.0),
                                    std::llround(q[2] * 100.0)};
    if (!dedup.insert(key).second) { ++dup; continue; }
    admitted.push_back(q);
  }

  report["input_rows"] = Json::UInt64(extra_cloud.size());
  report["admitted_rows"] = Json::UInt64(admitted.size());
  report["rejected_off_trajectory"] = Json::UInt64(off_traj);
  report["rejected_lower_return"] = Json::UInt64(lower_veto);
  report["rejected_insufficient_witness"] = Json::UInt64(no_witness);
  report["rejected_duplicate"] = Json::UInt64(dup);
  return admitted;
}

}  // namespace revisit
}  // namespace unified_surface
