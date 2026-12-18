// Trajectory-guided 1D DP ground height selection (Paper Sec. III, Fig. 2a).
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <vector>
#include <Eigen/Cholesky>
#include <pcl/search/kdtree.h>

namespace tgs {
namespace detail {

inline double Median(std::vector<double> a, double fallback) {
  if (a.empty()) return fallback;
  std::sort(a.begin(), a.end());
  return .5 * (a[a.size() / 2] + a[(a.size() - 1) / 2]);
}

inline void MeasureRecordedGroundLegacy(const pcl::PointCloud<pcl::PointXYZ>& cloud,
                                        const std::vector<unsigned char>& mask, GroundOptions* o,
                                        GroundStats* stats) {
  if (!o->fit_ground_planes || o->trajectory.size() < 3 || !o->trajectory_ground_heights.empty())
    return;
  pcl::PointCloud<pcl::PointXYZ>::Ptr xy(new pcl::PointCloud<pcl::PointXYZ>);
  std::vector<float> z;
  for (size_t i = 0; i < cloud.size(); ++i)
    if (mask[i]) {
      xy->push_back(pcl::PointXYZ(cloud[i].x, cloud[i].y, 0));
      z.push_back(cloud[i].z);
    }
  if (xy->empty()) return;
  pcl::search::KdTree<pcl::PointXYZ> tree;
  tree.setInputCloud(xy);
  std::vector<double> floors(o->trajectory.size(), std::numeric_limits<double>::quiet_NaN());
  for (size_t pose = 0; pose < o->trajectory.size(); ++pose) {
    const auto& p = o->trajectory[pose];
    for (double radius : {.60, std::max(.60, std::min(1.20, o->plane_radius))}) {
      std::vector<int> ids;
      std::vector<float> distances;
      tree.radiusSearch(pcl::PointXYZ(p[0], p[1], 0), radius, ids, distances, 512);
      std::map<std::pair<int, int>, std::vector<double>> cells;
      for (int id : ids)
        if (p[2] - z[id] >= o->min_clearance && p[2] - z[id] <= o->max_clearance)
          cells[{std::lround((*xy)[id].x / .10), std::lround((*xy)[id].y / .10)}].push_back(z[id]);
      if (cells.size() < 6) continue;
      std::vector<Eigen::Vector3d> support;
      for (const auto& item : cells) {
        const auto span = std::minmax_element(item.second.begin(), item.second.end());
        if (*span.second - *span.first > o->max_step) continue;
        support.push_back(Eigen::Vector3d(item.first.first * .10 - p[0],
                                          item.first.second * .10 - p[1], Median(item.second, 0)));
      }
      if (support.size() < 6) continue;
      Eigen::Vector3d coefficients;
      bool valid = true;
      for (int iteration = 0; iteration < 3; ++iteration) {
        Eigen::Matrix3d normal = Eigen::Matrix3d::Zero();
        Eigen::Vector3d rhs = Eigen::Vector3d::Zero();
        for (const auto& point : support) {
          const Eigen::Vector3d v(point.x(), point.y(), 1);
          normal += v * v.transpose();
          rhs += v * point.z();
        }
        if (normal.determinant() < 1e-5) { valid = false; break; }
        coefficients = normal.ldlt().solve(rhs);
        if (!coefficients.allFinite() ||
            coefficients.head<2>().norm() > std::tan(o->surface_slope_max)) {
          valid = false;
          break;
        }
        std::vector<Eigen::Vector3d> keep;
        for (const auto& point : support)
          if (std::abs(point.z() - coefficients.dot(Eigen::Vector3d(point.x(), point.y(), 1))) <= .12)
            keep.push_back(point);
        if (keep.size() < 6) { valid = false; break; }
        support.swap(keep);
      }
      if (!valid) continue;
      double squared = 0;
      bool left = false, right = false, up = false, down = false;
      for (const auto& point : support) {
        squared +=
            std::pow(point.z() - coefficients.dot(Eigen::Vector3d(point.x(), point.y(), 1)), 2);
        const double margin = std::min(.60, o->plane_fill_distance);
        left |= point.x() <= margin;
        right |= point.x() >= -margin;
        down |= point.y() <= margin;
        up |= point.y() >= -margin;
      }
      if (std::sqrt(squared / support.size()) > o->plane_max_residual ||
          !(left && right && down && up) || p[2] - coefficients.z() < o->min_clearance ||
          p[2] - coefficients.z() > o->max_clearance)
        continue;
      floors[pose] = coefficients.z();
      ++stats->measured_ground_poses;
      break;
    }
  }
  if (stats->measured_ground_poses < 3) return;
  for (size_t i = 0; i < floors.size(); ++i)
    if (std::isfinite(floors[i])) {
      size_t next = i + 1;
      double distance = 0;
      bool coherent = true;
      for (; next < floors.size(); ++next) {
        const auto& a = o->trajectory[next - 1];
        const auto& b = o->trajectory[next];
        const double step = std::hypot(b[0] - a[0], b[1] - a[1]);
        distance += step;
        if (step > 1.5 || distance > 3.5) { coherent = false; break; }
        if (std::isfinite(floors[next])) break;
      }
      if (!coherent || next >= floors.size() || next == i + 1 || distance < 1e-6 ||
          std::abs(floors[next] - floors[i]) / distance > .80)
        continue;
      double along = 0;
      for (size_t j = i + 1; j < next; ++j) {
        const auto& a = o->trajectory[j - 1];
        const auto& b = o->trajectory[j];
        along += std::hypot(b[0] - a[0], b[1] - a[1]);
        floors[j] = floors[i] + along / distance * (floors[next] - floors[i]);
      }
      i = next - 1;
    }
  o->trajectory_ground_heights = std::move(floors);
}

struct PoseFloorCandidate {
  double z = 0.0;
  int cells = 0;
  int quadrants = 0;
  double rms = 0.0;
  double radius = 0.65;
  double score = 0.0;
};

inline void MeasureRecordedGround(const pcl::PointCloud<pcl::PointXYZ>& cloud,
                                  const std::vector<unsigned char>& mask, GroundOptions* o,
                                  GroundStats* stats,
                                  const pcl::PointCloud<pcl::PointXYZ>* extra_ground = nullptr) {
  if (!o->fit_ground_planes || o->trajectory.size() < 3 || !o->trajectory_ground_heights.empty())
    return;
  if (!o->enable_dp) {
    MeasureRecordedGroundLegacy(cloud, mask, o, stats);
    return;
  }

  pcl::PointCloud<pcl::PointXYZ>::Ptr xy(new pcl::PointCloud<pcl::PointXYZ>);
  std::vector<float> z;
  xy->reserve(cloud.size() + (extra_ground ? extra_ground->size() : 0));
  z.reserve(cloud.size() + (extra_ground ? extra_ground->size() : 0));
  for (size_t i = 0; i < cloud.size(); ++i) {
    if (i < mask.size() && mask[i] && std::isfinite(cloud[i].x) && std::isfinite(cloud[i].y) &&
        std::isfinite(cloud[i].z)) {
      xy->push_back(pcl::PointXYZ(cloud[i].x, cloud[i].y, 0));
      z.push_back(cloud[i].z);
    }
  }
  if (extra_ground) {
    for (const auto& gp : *extra_ground) {
      if (std::isfinite(gp.x) && std::isfinite(gp.y) && std::isfinite(gp.z)) {
        xy->push_back(pcl::PointXYZ(gp.x, gp.y, 0));
        z.push_back(gp.z);
      }
    }
  }
  if (xy->empty()) return;

  pcl::search::KdTree<pcl::PointXYZ> tree;
  tree.setInputCloud(xy);

  const size_t n = o->trajectory.size();
  const double nominal_clear = o->sensor_height;
  const double min_clear = o->min_clearance;
  const double max_clear = o->max_clearance;
  const double r_mid = std::max(0.90, std::min(1.30, o->plane_radius));
  const double radii[3] = {0.65, r_mid, 1.80};

  // Pass 1: collect multi-height floor candidates per pose (handles overlapping storeys).
  std::vector<std::vector<PoseFloorCandidate>> all_cands(n);
  std::vector<double> tight_clearances;
  for (size_t i = 0; i < n; ++i) {
    const auto& pose = o->trajectory[i];
    for (int r_idx = 0; r_idx < 3; ++r_idx) {
      const double radius = radii[r_idx];
      std::vector<int> ids;
      std::vector<float> dist2;
      tree.radiusSearch(pcl::PointXYZ(pose[0], pose[1], 0), radius, ids, dist2, 2048);
      if (ids.size() < 4) continue;

      std::map<std::pair<int, int>, std::vector<double>> cell_zs;
      for (int id : ids) {
        const double cl = pose[2] - z[id];
        if (cl >= min_clear && cl <= max_clear) {
          cell_zs[{std::lround((*xy)[id].x / .10), std::lround((*xy)[id].y / .10)}].push_back(z[id]);
        }
      }
      const size_t min_cells = (r_idx == 2) ? 3 : 5;
      if (cell_zs.size() < min_cells) continue;

      std::vector<double> seeds;
      for (double cl = std::max(min_clear, 0.22); cl <= std::min(max_clear, 1.15); cl += 0.16)
        seeds.push_back(pose[2] - cl);
      std::vector<double> cell_meds;
      for (const auto& kv : cell_zs) {
        const double m = Median(kv.second, 0);
        seeds.push_back(m);
        cell_meds.push_back(m);
      }
      std::sort(seeds.begin(), seeds.end());
      std::vector<double> unique_seeds;
      for (double s : seeds) {
        if (unique_seeds.empty() || s - unique_seeds.back() >= 0.12) unique_seeds.push_back(s);
      }

      std::vector<PoseFloorCandidate> pose_cands;
      for (double seed_z : unique_seeds) {
        std::vector<Eigen::Vector3d> support;
        for (const auto& kv : cell_zs) {
          std::vector<double> band_pts;
          for (double zv : kv.second)
            if (std::abs(zv - seed_z) <= 0.22) band_pts.push_back(zv);
          if (band_pts.empty()) continue;
          const auto span = std::minmax_element(band_pts.begin(), band_pts.end());
          if (*span.second - *span.first > std::max(0.22, o->max_step * 1.1)) continue;
          support.emplace_back(kv.first.first * .10 - pose[0],
                               kv.first.second * .10 - pose[1], Median(band_pts, 0));
        }
        if (support.size() < min_cells) continue;

        Eigen::Vector3d coeff = Eigen::Vector3d::Zero();
        bool ok = true;
        for (int it = 0; it < 3; ++it) {
          Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
          Eigen::Vector3d g = Eigen::Vector3d::Zero();
          for (const auto& p : support) {
            const Eigen::Vector3d v(p.x(), p.y(), 1.0);
            H += v * v.transpose();
            g += v * p.z();
          }
          if (H.determinant() < 1e-6) { ok = false; break; }
          coeff = H.ldlt().solve(g);
          if (!coeff.allFinite() || coeff.head<2>().norm() > std::tan(o->surface_slope_max)) {
            ok = false; break;
          }
          std::vector<Eigen::Vector3d> inliers;
          for (const auto& p : support)
            if (std::abs(p.z() - coeff.dot(Eigen::Vector3d(p.x(), p.y(), 1.0))) <= 0.10)
              inliers.push_back(p);
          if (inliers.size() < min_cells) { ok = false; break; }
          support.swap(inliers);
        }

        double cand_z = 0.0, rms = 0.0;
        int qmask = 0;
        if (ok) {
          double sq = 0.0;
          const double margin = std::min(0.65, o->plane_fill_distance);
          for (const auto& p : support) {
            sq += std::pow(p.z() - coeff.dot(Eigen::Vector3d(p.x(), p.y(), 1.0)), 2);
            if (p.x() <= margin) qmask |= 1;
            if (p.x() >= -margin) qmask |= 2;
            if (p.y() <= margin) qmask |= 4;
            if (p.y() >= -margin) qmask |= 8;
          }
          rms = std::sqrt(sq / support.size());
          cand_z = coeff.z();
          if (rms > std::max(0.08, o->plane_max_residual * 1.35)) ok = false;
        } else if (r_idx >= 1 && support.size() >= 4) {
          std::vector<double> zs_only;
          for (const auto& p : support) {
            zs_only.push_back(p.z());
            if (p.x() <= 0.4) qmask |= 1;
            if (p.x() >= -0.4) qmask |= 2;
            if (p.y() <= 0.4) qmask |= 4;
            if (p.y() >= -0.4) qmask |= 8;
          }
          cand_z = Median(zs_only, 0);
          double sq = 0.0;
          for (double zv : zs_only) sq += (zv - cand_z) * (zv - cand_z);
          rms = std::sqrt(sq / zs_only.size());
          if (rms <= 0.14) ok = true;
        }
        if (!ok) continue;

        const double cl = pose[2] - cand_z;
        if (cl < min_clear || cl > max_clear) continue;
        const int quads = ((qmask & 1) ? 1 : 0) + ((qmask & 2) ? 1 : 0) +
                          ((qmask & 4) ? 1 : 0) + ((qmask & 8) ? 1 : 0);
        if (r_idx == 0 && quads < 4) continue;
        if (r_idx >= 1 && quads < 2) continue;

        const double cl_err = std::abs(cl - nominal_clear);
        const double score = cl_err * 2.0 + rms * 1.5 + (4 - quads) * 0.18 + r_idx * 0.12 -
                             std::min(25, static_cast<int>(support.size())) * 0.012;
        pose_cands.push_back({cand_z, static_cast<int>(support.size()), quads, rms, radius, score});
        if (r_idx == 0 && quads == 4 && rms <= 0.035 && std::abs(cl - nominal_clear) <= 0.16) {
          tight_clearances.push_back(cl);
        }
      }

      if (pose_cands.empty() && r_idx == 2 && cell_meds.size() >= 3) {
        std::sort(cell_meds.begin(), cell_meds.end());
        double best_z = std::numeric_limits<double>::quiet_NaN();
        double best_sc = 1e9;
        for (size_t a = 0; a < cell_meds.size(); ++a) {
          std::vector<double> cluster;
          for (size_t b = a; b < cell_meds.size() && cell_meds[b] - cell_meds[a] <= 0.24; ++b)
            cluster.push_back(cell_meds[b]);
          if (cluster.size() >= 3) {
            const double cz = Median(cluster, 0);
            const double cl = pose[2] - cz;
            if (cl >= std::max(min_clear, 0.20) && cl <= max_clear) {
              const double sc = std::abs(cl - nominal_clear) * 2.5 - cluster.size() * 0.02;
              if (sc < best_sc) { best_sc = sc; best_z = cz; }
            }
          }
        }
        if (std::isfinite(best_z))
          pose_cands.push_back({best_z, static_cast<int>(cell_meds.size()), 2, 0.10, radius, best_sc + 0.35});
      }

      if (!pose_cands.empty()) {
        std::sort(pose_cands.begin(), pose_cands.end(),
                  [](const PoseFloorCandidate& a, const PoseFloorCandidate& b) { return a.z < b.z; });
        for (const auto& c : pose_cands) {
          if (all_cands[i].empty() || std::abs(c.z - all_cands[i].back().z) > 0.14) {
            all_cands[i].push_back(c);
          } else if (c.score < all_cands[i].back().score) {
            all_cands[i].back() = c;
          }
        }
        if (r_idx == 0 && !all_cands[i].empty()) {
          bool has_plausible = false;
          for (const auto& c : all_cands[i])
            if (pose[2] - c.z <= std::max(0.65, nominal_clear + 0.25)) has_plausible = true;
          if (has_plausible) break;
        }
      }
    }
  }

  // Bounded empirical sensor-height prior calibration from high-confidence level floor poses.
  double target_clear = nominal_clear;
  if (o->adapt_clearance && tight_clearances.size() >= 8) {
    const double med_cl = Median(tight_clearances, nominal_clear);
    target_clear = std::max(nominal_clear - 0.15, std::min(nominal_clear + 0.15, med_cl));
  }
  o->effective_sensor_height = target_clear;

  int valid_poses = 0;
  for (const auto& cs : all_cands) if (!cs.empty()) ++valid_poses;
  if (valid_poses < 3) return;

  // Rescore unary clearance terms against target_clear and build 1D DP lattice.
  struct DpNode {
    double z = 0.0;
    bool synthetic = false;
    double unary = 0.0;
  };
  std::vector<std::vector<DpNode>> nodes(n);
  for (size_t i = 0; i < n; ++i) {
    const double pz = o->trajectory[i][2];
    for (const auto& c : all_cands[i]) {
      const double cl = pz - c.z;
      const double adjusted = c.score + (std::abs(cl - target_clear) - std::abs(cl - nominal_clear)) * 2.0;
      nodes[i].push_back({c.z, false, adjusted});
    }
    const double base_z = pz - target_clear;
    for (double offset : {0., -.16, .16, -.32})
      nodes[i].push_back({base_z + offset, true, 1.35 + std::abs(offset) * 1.4});
  }

  std::vector<std::vector<double>> dp(n);
  std::vector<std::vector<int>> parent(n);
  for (size_t i = 0; i < n; ++i) {
    dp[i].assign(nodes[i].size(), 1e18);
    parent[i].assign(nodes[i].size(), -1);
  }
  for (size_t k = 0; k < nodes[0].size(); ++k) dp[0][k] = nodes[0][k].unary;

  for (size_t i = 1; i < n; ++i) {
    const auto& pa = o->trajectory[i - 1];
    const auto& pb = o->trajectory[i];
    const double dxy = std::hypot(pb[0] - pa[0], pb[1] - pa[1]);
    const double dpz = pb[2] - pa[2];
    const double allow_jump = 0.22 + 0.85 * dxy + std::abs(dpz);
    for (size_t k = 0; k < nodes[i].size(); ++k) {
      for (size_t j = 0; j < nodes[i - 1].size(); ++j) {
        const double dfz = nodes[i][k].z - nodes[i - 1][j].z;
        const double rel_change = std::abs(dfz - dpz);
        double trans = rel_change * 2.8;
        if (std::abs(dfz) > allow_jump) trans += (std::abs(dfz) - allow_jump) * 12.0;
        if (dxy < 0.15 && std::abs(dpz) < 0.08 && std::abs(dfz) > 0.20)
          trans += (std::abs(dfz) - 0.20) * 18.0;
        const double total = dp[i - 1][j] + trans + nodes[i][k].unary;
        if (total < dp[i][k]) { dp[i][k] = total; parent[i][k] = static_cast<int>(j); }
      }
    }
  }

  int best_k = 0;
  for (size_t k = 1; k < dp[n - 1].size(); ++k)
    if (dp[n - 1][k] < dp[n - 1][best_k]) best_k = static_cast<int>(k);

  std::vector<double> floors(n, std::numeric_limits<double>::quiet_NaN());
  std::vector<bool> measured_flag(n, false);
  for (int i = static_cast<int>(n) - 1; i >= 0; --i) {
    if (!nodes[i][best_k].synthetic) {
      floors[i] = nodes[i][best_k].z;
      measured_flag[i] = true;
      ++stats->measured_ground_poses;
    }
    best_k = parent[i][best_k];
    if (best_k < 0 && i > 0) best_k = 0;
  }
  if (stats->measured_ground_poses < 3) return;

  // Interpolate unmeasured walked gaps (e.g., sparse stair flights) between measured anchors.
  // Combine arc-length progression with bounded trajectory-Z cues so single-frame pitch glitches
  // cannot inject unphysical step cliffs.
  for (size_t i = 0; i < n; ++i) {
    if (!measured_flag[i]) continue;
    size_t next = i + 1;
    double dist = 0.0;
    bool coherent = true;
    for (; next < n; ++next) {
      const auto& a = o->trajectory[next - 1];
      const auto& b = o->trajectory[next];
      const double step = std::hypot(b[0] - a[0], b[1] - a[1]);
      dist += step;
      if (step > o->dp_max_step_xy || dist > o->dp_max_gap_distance) {
        coherent = false;
        break;
      }
      if (measured_flag[next]) break;
    }
    if (!coherent || next >= n || next == i + 1 || dist < 1e-6 ||
        std::abs(floors[next] - floors[i]) / dist > o->dp_max_grade)
      continue;

    const double dpz_tot = o->trajectory[next][2] - o->trajectory[i][2];
    const double dfz_tot = floors[next] - floors[i];
    double along = 0.0;
    for (size_t j = i + 1; j < next; ++j) {
      const auto& a = o->trajectory[j - 1];
      const auto& b = o->trajectory[j];
      along += std::hypot(b[0] - a[0], b[1] - a[1]);
      const double alpha_arc = along / dist;
      const double z_arc = floors[i] + alpha_arc * dfz_tot;
      if (std::abs(dpz_tot) > 0.30) {
        const double alpha_z =
            std::max(0.0, std::min(1.0, (o->trajectory[j][2] - o->trajectory[i][2]) / dpz_tot));
        const double z_traj = floors[i] + alpha_z * dfz_tot;
        // Blend smooth arc progression with trajectory-Z cue (bounded to +-0.09 m of z_arc)
        // so quadruped nose-pitch variations on stairs cannot inject artificial step cliffs.
        const double z_blend = 0.70 * z_arc + 0.30 * z_traj;
        floors[j] = std::max(z_arc - 0.09, std::min(z_arc + 0.09, z_blend));
      } else {
        floors[j] = z_arc;
      }
    }
    i = next - 1;
  }
  o->trajectory_ground_heights = std::move(floors);
}

}  // namespace detail
}  // namespace tgs
