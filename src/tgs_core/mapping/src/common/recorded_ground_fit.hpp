// Recorded-trajectory ground height fitting.
#pragma once
#include <map>
#include <cmath>
#include <Eigen/Cholesky>
#include <pcl/search/kdtree.h>

namespace tgs {
namespace detail {
inline double Median(std::vector<double> a, double fallback) {
  if (a.empty()) return fallback;
  std::sort(a.begin(), a.end());
  return .5 * (a[a.size() / 2] + a[(a.size() - 1) / 2]);
}
inline void MeasureRecordedGround(const pcl::PointCloud<pcl::PointXYZ>& cloud,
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
        if (p[2] - z[id] >= .15 && p[2] - z[id] <= 1.20)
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
        if (normal.determinant() < 1e-5) {
          valid = false;
          break;
        }
        coefficients = normal.ldlt().solve(rhs);
        if (!coefficients.allFinite() ||
            coefficients.head<2>().norm() > std::tan(o->surface_slope_max)) {
          valid = false;
          break;
        }
        std::vector<Eigen::Vector3d> keep;
        for (const auto& point : support)
          if (std::abs(point.z() - coefficients.dot(Eigen::Vector3d(point.x(), point.y(), 1))) <=
              .12)
            keep.push_back(point);
        if (keep.size() < 6) {
          valid = false;
          break;
        }
        support.swap(keep);
      }
      if (!valid) continue;
      double squared = 0;
      bool left = false, right = false, up = false, down = false;
      for (const auto& point : support) {
        squared +=
            std::pow(point.z() - coefficients.dot(Eigen::Vector3d(point.x(), point.y(), 1)), 2);
        // Recorded traversal supplies the foot-contact prior. A one-sided
        // observed plane can associate its height within the existing bounded
        // fill distance; this does not create new support or remove obstacles.
        const double margin = std::min(.60, o->plane_fill_distance);
        left |= point.x() <= margin;
        right |= point.x() >= -margin;
        down |= point.y() <= margin;
        up |= point.y() >= -margin;
      }
      if (std::sqrt(squared / support.size()) > o->plane_max_residual ||
          !(left && right && down && up) || p[2] - coefficients.z() < .15 ||
          p[2] - coefficients.z() > 1.20)
        continue;
      floors[pose] = coefficients.z();
      ++stats->measured_ground_poses;
      break;
    }
  }
  if (stats->measured_ground_poses < 3) return;
  // Only bridge a short walked interval bracketed by two measured floors.
  // This height prior cannot create ground where the generator has no support.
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
        if (step > 1.5 || distance > 3.5) {
          coherent = false;
          break;
        }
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
}  // namespace detail
}  // namespace tgs
