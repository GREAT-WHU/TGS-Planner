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
  double plane_radius = 1.2, max_step = .2, surface_slope_max = .70;
  double plane_fill_distance = .6, plane_max_residual = .06, normal_radius = 0., resolution = .10;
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
GroundPrior prepareGroundPrior(const Cloud& raw, const Cloud& trajectory, double fallback,
                               int threads) {
  if (raw.empty() || trajectory.empty() || !std::isfinite(fallback) || fallback <= 0 ||
      threads < 1 || threads > 64)
    throw std::invalid_argument("Invalid ground prior inputs");
  pcl::PointCloud<pcl::PointXYZ>::Ptr cloud(new pcl::PointCloud<pcl::PointXYZ>);
  for (auto p : raw) {
    if (!finite(p)) throw std::invalid_argument("Nonfinite ground input");
    cloud->push_back(pcl::PointXYZ(p[0], p[1], p[2]));
  }
  for (auto p : trajectory)
    if (!finite(p)) throw std::invalid_argument("Nonfinite trajectory");
  detail::GroundOptions options;
  options.trajectory = trajectory;
  options.threads = threads;
  auto mask = detail::GroundMask(cloud, options);
  detail::GroundStats stats;
  detail::MeasureRecordedGround(*cloud, mask, &options, &stats);
  GroundPrior result;
  result.points = trajectory;
  result.measured = stats.measured_ground_poses;
  result.normal_candidates = std::count(mask.begin(), mask.end(), 1);
  for (size_t i = 0; i < trajectory.size(); ++i) {
    bool available = !options.trajectory_ground_heights.empty() &&
                     std::isfinite(options.trajectory_ground_heights[i]);
    result.points[i][2] =
        available ? options.trajectory_ground_heights[i] : trajectory[i][2] - fallback;
    result.used_fallback.push_back(!available);
  }
  return result;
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
