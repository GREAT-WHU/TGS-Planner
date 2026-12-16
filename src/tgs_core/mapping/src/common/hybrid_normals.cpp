#include "tgs/mapping.hpp"
#include "spatial.hpp"
#include <Eigen/Eigenvalues>
#include <cmath>
#include <stdexcept>

namespace tgs {
Cloud estimateHybridNormals(const Cloud& points, double radius, size_t neighbors, int threads) {
  if (neighbors < 3 || threads < 1 || threads > 64 || !(radius > 0.0) || !std::isfinite(radius))
    throw std::invalid_argument("Invalid neighborhood or thread count");
  for (const auto& point : points)
    if (!finite(point)) throw std::invalid_argument("Nonfinite point");
  XYZIndex index(points);
  Cloud output(points.size(), Point{0, 0, 1});
  const double radius2 = radius * radius;
#pragma omp parallel for num_threads(threads) schedule(static)
  for (size_t i = 0; i < points.size(); ++i) {
    const Eigen::Map<const Eigen::Vector3d> origin(points[i].data());
    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    Eigen::Matrix3d scatter = Eigen::Matrix3d::Zero();
    size_t count = 0;
    for (const auto j : index.nearest(points[i], neighbors)) {
      const Eigen::Map<const Eigen::Vector3d> q(points[j].data());
      if ((q - origin).squaredNorm() >= radius2) continue;
      const Eigen::Vector3d delta = q - mean;
      mean += delta / static_cast<double>(++count);
      scatter.noalias() += delta * (q - mean).transpose();
    }
    if (count < 3) continue;
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> fit(scatter);
    if (fit.info() != Eigen::Success || fit.eigenvalues()(1) <= 1e-20) continue;
    Eigen::Vector3d normal = fit.eigenvectors().col(0);
    if (normal.z() < 0) normal *= -1;
    output[i] = {normal.x(), normal.y(), normal.z()};
  }
  return output;
}
}  // namespace tgs
