#include "tgs/mapping.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace tgs {
void MappingParameters::validate() const {
  for (double v :
       {trajectory_spacing, grid_resolution, slope_threshold, seed_height_band, support_height_band,
        source_fit_radius, longitudinal_margin, support_dilation, maximum_missing_span})
    if (!std::isfinite(v) || v <= 0)
      throw std::invalid_argument("Mapping parameters must be finite and positive");
  if (minimum_support_points < 3)
    throw std::invalid_argument("At least three support points required");
}
std::vector<Cloud> segmentTraversal(const Cloud& path, const MappingParameters& p) {
  p.validate();
  for (auto q : path)
    if (!finite(q)) throw std::invalid_argument("Finite ordered source trajectory required");
  if (path.size() < 3) return {};
  Cloud compact{path[0]};
  for (size_t i = 1; i < path.size(); ++i)
    if (std::hypot(path[i][0] - compact.back()[0], path[i][1] - compact.back()[1]) >=
        p.trajectory_spacing)
      compact.push_back(path[i]);
  if (std::hypot(path.back()[0] - compact.back()[0], path.back()[1] - compact.back()[1]) > .03)
    compact.push_back(path.back());
  if (compact.size() < 3) return {};
  std::vector<double> arc{0};
  for (size_t i = 1; i < compact.size(); ++i)
    arc.push_back(arc.back() +
                  std::hypot(compact[i][0] - compact[i - 1][0], compact[i][1] - compact[i - 1][1]));
  const double sample_count = arc.back() / p.trajectory_spacing + 1;
  const size_t maximum_samples = std::min(Cloud().max_size(), std::vector<double>().max_size());
  if (!std::isfinite(sample_count) || sample_count < 0 ||
      static_cast<long double>(sample_count) > maximum_samples)
    throw std::overflow_error("Source trajectory samples exceed addressable storage");
  const size_t n = std::max<size_t>(3, static_cast<size_t>(sample_count));
  Cloud xyz(n);
  std::vector<double> samples(n);
  for (size_t i = 0; i < n; ++i) {
    double s = i == n - 1 ? arc.back() : i * (arc.back() / (n - 1));
    samples[i] = s;
    size_t j = std::upper_bound(arc.begin(), arc.end(), s) - arc.begin();
    j = std::min(std::max<size_t>(j, 1), arc.size() - 1);
    double t = (s - arc[j - 1]) / (arc[j] - arc[j - 1]);
    for (int k = 0; k < 3; ++k)
      xyz[i][k] = compact[j - 1][k] + t * (compact[j][k] - compact[j - 1][k]);
  }
  std::vector<double> smooth(n), kernel(13);
  double sum = 0;
  for (int i = -6; i <= 6; ++i) {
    kernel[i + 6] = std::exp(-.5 * i * i / (1.5 * 1.5));
    sum += kernel[i + 6];
  }
  for (auto& k : kernel) k /= sum;
  auto reflect = [&](long i) {
    while (i < 0 || i >= long(n)) {
      if (i < 0) i = -i - 1;
      if (i >= long(n)) i = 2 * long(n) - 1 - i;
    }
    return size_t(i);
  };
  for (size_t i = 0; i < n; ++i)
    for (int j = -6; j <= 6; ++j) smooth[i] += kernel[j + 6] * xyz[reflect(long(i) + j)][2];
  for (size_t i = 0; i < n; ++i) xyz[i][2] = smooth[i];
  std::vector<int> kinds(n), filtered(n);
  Cloud direction(n);
  for (size_t i = 0; i < n; ++i) {
    double grade;
    if (i == 0)
      grade = (smooth[1] - smooth[0]) / (samples[1] - samples[0]);
    else if (i == n - 1)
      grade = (smooth[n - 1] - smooth[n - 2]) / (samples[n - 1] - samples[n - 2]);
    else {
      double dx1 = samples[i] - samples[i - 1], dx2 = samples[i + 1] - samples[i];
      grade = -dx2 / (dx1 * (dx1 + dx2)) * smooth[i - 1] + (dx2 - dx1) / (dx1 * dx2) * smooth[i] +
              dx1 / (dx2 * (dx1 + dx2)) * smooth[i + 1];
    }
    kinds[i] = std::abs(grade) < p.slope_threshold ? 0 : (grade > 0 ? 1 : -1);
    size_t a = i ? i - 1 : 0, b = std::min(i + 1, n - 1);
    double x = xyz[b][0] - xyz[a][0], y = xyz[b][1] - xyz[a][1];
    double norm = std::max(std::hypot(x, y), 1e-9);
    direction[i] = {x / norm, y / norm, 0};
  }
  for (size_t i = 0; i < n; ++i) {
    std::array<int, 5> window;
    for (int j = -2; j <= 2; ++j)
      window[j + 2] = kinds[std::max<long>(0, std::min<long>(n - 1, long(i) + j))];
    std::sort(window.begin(), window.end());
    filtered[i] = window[2];
  }
  std::set<size_t> cuts;
  for (size_t i = 1; i < n; ++i)
    if (filtered[i] != filtered[i - 1]) cuts.insert(i);
  for (size_t i = 3; i + 3 < n; ++i)
    if (direction[i - 3][0] * direction[i + 3][0] + direction[i - 3][1] * direction[i + 3][1] <
        .55) {
      bool nearby = false;
      for (auto old : cuts) nearby |= std::abs(long(i) - long(old)) < 4;
      if (!nearby) cuts.insert(i);
    }
  std::vector<size_t> boundaries{0};
  boundaries.insert(boundaries.end(), cuts.begin(), cuts.end());
  boundaries.push_back(n - 1);
  while (boundaries.size() > 2) {
    bool changed = false;
    for (size_t i = 0; i + 1 < boundaries.size(); ++i)
      if (samples[boundaries[i + 1]] - samples[boundaries[i]] < .65) {
        size_t remove = i + 1 < boundaries.size() - 1 ? i + 1 : i;
        boundaries.erase(boundaries.begin() + remove);
        changed = true;
        break;
      }
    if (!changed) break;
  }
  std::vector<Cloud> segments;
  for (size_t i = 1; i < boundaries.size(); ++i)
    if (boundaries[i] > boundaries[i - 1])
      segments.emplace_back(xyz.begin() + boundaries[i - 1], xyz.begin() + boundaries[i] + 1);
  return segments;
}
Point fitObservedPlane(const Cloud& points) {
  if (points.size() < 3) throw std::invalid_argument("Plane fit requires at least three points");
  std::map<std::array<double, 2>, Point> unique;
  for (auto q : points) {
    if (!finite(q)) throw std::invalid_argument("Nonfinite plane observation");
    unique.emplace(std::array<double, 2>{std::floor(q[0] / .06), std::floor(q[1] / .06)}, q);
  }
  Eigen::Vector2d centre = Eigen::Vector2d::Zero();
  for (auto& entry : unique) centre += Eigen::Vector2d(entry.second[0], entry.second[1]);
  centre /= unique.size();
  Eigen::MatrixXd matrix(unique.size(), 3);
  Eigen::VectorXd heights(unique.size());
  size_t i = 0;
  for (auto& entry : unique) {
    auto q = entry.second;
    matrix.row(i) << q[0] - centre[0], q[1] - centre[1], 1.;
    heights[i] = q[2];
    ++i;
  }
  Eigen::Vector3d plane = matrix.completeOrthogonalDecomposition().solve(heights);
  const double scale = .07;
  auto objective = [&](const Eigen::Vector3d& trial) {
    Eigen::ArrayXd r = (matrix * trial - heights).array() / scale;
    return ((1 + r.square()).sqrt() - 1).sum() * scale * scale;
  };
  for (int iteration = 0; iteration < 100; ++iteration) {
    Eigen::VectorXd residual = matrix * plane - heights;
    Eigen::ArrayXd weights = (1 + (residual.array() / scale).square()).sqrt().inverse();
    Eigen::Vector3d gradient = matrix.transpose() * (weights * residual.array()).matrix();
    if (gradient.lpNorm<Eigen::Infinity>() < 1e-10) break;
    Eigen::Matrix3d hessian = matrix.transpose() * weights.pow(3).matrix().asDiagonal() * matrix;
    Eigen::Vector3d step = hessian.completeOrthogonalDecomposition().solve(-gradient);
    if (!step.allFinite()) throw std::runtime_error("Plane fit failed");
    double before = objective(plane), fraction = 1.;
    while (fraction > 1e-10 &&
           objective(plane + fraction * step) > before + 1e-4 * fraction * gradient.dot(step))
      fraction *= .5;
    plane += fraction * step;
    if ((fraction * step).norm() < 1e-12 * (1 + plane.norm())) break;
  }
  plane[2] -= centre.dot(plane.head<2>());
  return {plane[0], plane[1], plane[2]};
}
}  // namespace tgs
