#include "spatial.hpp"
#include <set>
#include "tgs/input_preparation.hpp"
#include <pcl/common/centroid.h>
#include <pcl/common/eigen.h>
#include <pcl/search/kdtree.h>
#include <algorithm>
#include <cmath>
#include <limits>
namespace tgs {
namespace detail {
struct GroundOptions {
  bool fit_ground_planes = true;
  bool enable_dp = true;
  bool adapt_clearance = true;
  double sensor_height = .396;
  double effective_sensor_height = .396;
  double min_clearance = .18, max_clearance = 1.25;
  double plane_radius = 1.2, max_step = .22, surface_slope_max = .78;
  double plane_fill_distance = .6, plane_max_residual = .06, normal_radius = 0., resolution = .10;
  double dp_max_gap_distance = 6.5, dp_max_step_xy = 1.8, dp_max_grade = .95;
  int threads = 2, normal_max_neighbors = 50;
  Cloud trajectory;
  std::vector<double> trajectory_ground_heights;
};
struct GroundStats {
  size_t measured_ground_poses = 0;
};
std::vector<unsigned char> GroundMask(const pcl::PointCloud<pcl::PointXYZ>::Ptr& cloud,
                                      const GroundOptions& o) {
  pcl::search::KdTree<pcl::PointXYZ> tree;
  tree.setInputCloud(cloud);
  pcl::PointCloud<pcl::PointXYZ>::Ptr poses(new pcl::PointCloud<pcl::PointXYZ>);
  for (const auto& p : o.trajectory) poses->push_back(pcl::PointXYZ(p[0], p[1], p[2]));
  pcl::search::KdTree<pcl::PointXYZ> pose_tree;
  if (!poses->empty()) pose_tree.setInputCloud(poses);
  const double radius = o.normal_radius > 0 ? o.normal_radius : std::max(0.20, 2.5 * o.resolution);
  const double threshold = std::cos(o.surface_slope_max);
  std::vector<unsigned char> mask(cloud->size(), 0);
#pragma omp parallel for num_threads(o.threads) schedule(dynamic, 256)
  for (std::int64_t i = 0; i < static_cast<std::int64_t>(cloud->size()); ++i) {
    std::vector<int> indices;
    std::vector<float> distances;
    tree.nearestKSearch((*cloud)[i], o.normal_max_neighbors, indices, distances);
    while (!distances.empty() && distances.back() >= radius * radius) {
      distances.pop_back();
      indices.pop_back();
    }
    if (indices.size() < 3) continue;  // no arbitrary normal for isolated returns
    Eigen::Matrix3f covariance;
    Eigen::Vector4f centroid;
    pcl::computeMeanAndCovarianceMatrix(*cloud, indices, covariance, centroid);
    Eigen::Vector3f normal;
    float eigenvalue;
    pcl::eigen33(covariance, eigenvalue, normal);
    if (!normal.allFinite() || covariance.trace() < 1e-12f) continue;
    if (!poses->empty()) {
      std::vector<int> nearest(1);
      std::vector<float> squared(1);
      pose_tree.nearestKSearch((*cloud)[i], 1, nearest, squared);
      const auto view = (*poses)[nearest[0]].getVector3fMap() - (*cloud)[i].getVector3fMap();
      if (normal.dot(view) < 0) normal = -normal;
      mask[i] = normal.z() >= threshold;
    } else
      mask[i] = std::abs(normal.z()) >= threshold;
  }
  return mask;
}
}  // namespace detail
}  // namespace tgs
#include "recorded_ground_fit.hpp"
namespace tgs {
GroundPrior prepareGroundPrior(const Cloud& raw, const Cloud& trajectory,
                               const GroundPriorConfig& config,
                               const Cloud* extra_ground) {
  if (raw.empty() || trajectory.empty() || !std::isfinite(config.sensor_height) ||
      config.sensor_height <= 0 || config.threads < 1 || config.threads > 64)
    throw std::invalid_argument("Invalid ground prior inputs");
  pcl::PointCloud<pcl::PointXYZ>::Ptr cloud(new pcl::PointCloud<pcl::PointXYZ>);
  cloud->reserve(raw.size());
  for (auto p : raw) {
    if (!finite(p)) throw std::invalid_argument("Nonfinite ground input");
    cloud->push_back(pcl::PointXYZ(p[0], p[1], p[2]));
  }
  pcl::PointCloud<pcl::PointXYZ>::Ptr gnd_cloud;
  if (extra_ground && !extra_ground->empty()) {
    gnd_cloud.reset(new pcl::PointCloud<pcl::PointXYZ>);
    gnd_cloud->reserve(extra_ground->size());
    for (auto p : *extra_ground) {
      if (!finite(p)) throw std::invalid_argument("Nonfinite extra ground input");
      gnd_cloud->push_back(pcl::PointXYZ(p[0], p[1], p[2]));
    }
  }
  for (auto p : trajectory)
    if (!finite(p)) throw std::invalid_argument("Nonfinite trajectory");
  detail::GroundOptions options;
  options.trajectory = trajectory;
  options.threads = config.threads;
  options.enable_dp = config.enable_dp;
  options.adapt_clearance = config.adapt_clearance;
  options.sensor_height = config.sensor_height;
  options.effective_sensor_height = config.sensor_height;
  options.min_clearance = config.min_clearance;
  options.max_clearance = config.max_clearance;
  options.plane_radius = config.plane_radius;
  options.max_step = config.max_step;
  options.surface_slope_max = config.surface_slope_max;
  options.plane_fill_distance = config.plane_fill_distance;
  options.plane_max_residual = config.plane_max_residual;
  options.normal_radius = config.normal_radius;
  options.resolution = config.resolution;
  options.dp_max_gap_distance = config.dp_max_gap_distance;
  options.dp_max_step_xy = config.dp_max_step_xy;
  options.dp_max_grade = config.dp_max_grade;
  auto mask = detail::GroundMask(cloud, options);
  detail::GroundStats stats;
  detail::MeasureRecordedGround(*cloud, mask, &options, &stats, gnd_cloud.get());
  GroundPrior result;
  result.points = trajectory;
  result.measured = stats.measured_ground_poses;
  result.normal_candidates = std::count(mask.begin(), mask.end(), 1);
  result.effective_sensor_height = options.effective_sensor_height;
  const double fallback_h = options.effective_sensor_height;
  for (size_t i = 0; i < trajectory.size(); ++i) {
    bool available = !options.trajectory_ground_heights.empty() &&
                     std::isfinite(options.trajectory_ground_heights[i]);
    result.points[i][2] =
        available ? options.trajectory_ground_heights[i] : trajectory[i][2] - fallback_h;
    result.used_fallback.push_back(!available);
  }
  return result;
}
GroundPrior prepareGroundPrior(const Cloud& raw, const Cloud& trajectory, double fallback,
                               int threads) {
  GroundPriorConfig cfg;
  cfg.sensor_height = fallback;
  cfg.threads = threads;
  return prepareGroundPrior(raw, trajectory, cfg, nullptr);
}
}  // namespace tgs

namespace tgs {
Cloud composeTerrainObservations(const Cloud& terrain, const Cloud& ground, size_t* verified) {
  if (terrain.empty()) throw std::invalid_argument("Terrain observations must not be empty");
  for (const auto* cloud : {&terrain, &ground})
    for (auto p : *cloud)
      if (!finite(p)) throw std::invalid_argument("Nonfinite terrain observation");
  XYZIndex index(terrain);
  Cloud support = terrain;
  std::set<Point> seen(terrain.begin(), terrain.end());
  size_t count = 0;
  for (auto p : ground) {
    const auto& q = terrain[index.nearest(p, 1).at(0)];
    double squared = 0;
    for (int k = 0; k < 3; ++k) squared += (p[k] - q[k]) * (p[k] - q[k]);
    if (squared > .15 * .15) continue;
    ++count;
    if (seen.insert(p).second) support.push_back(p);
  }
  if (verified) *verified = count;
  return support;
}
}  // namespace tgs
