#include "tgs/mapping.hpp"
#include "spatial.hpp"
#include <Eigen/Eigenvalues>
#include <cmath>
#include <stdexcept>

namespace tgs {
Cloud estimateNormals(const Cloud& points, size_t neighbors, int threads) {
  if (neighbors < 3 || threads < 1 || threads > 64)
    throw std::invalid_argument("Normals require >=3 neighbors and 1..64 threads");
  for (auto q : points)
    if (!finite(q)) throw std::invalid_argument("Normals require finite original points");
  XYZIndex index(points);
  Cloud normals(points.size(), Point{0, 0, 1});
#pragma omp parallel for num_threads(threads) schedule(static)
  for (size_t i = 0; i < points.size(); ++i) {
    auto ids = index.nearest(points[i], neighbors);
    if (ids.size() < 3) continue;
    Eigen::Vector3d mean = Eigen::Vector3d::Zero();
    Eigen::Matrix3d products = Eigen::Matrix3d::Zero();
    // Open3D's ComputeCovariance uses E[xy] - E[x]E[y].
    for (auto id : ids) {
      Eigen::Vector3d q(points[id][0], points[id][1], points[id][2]);
      mean += q;
      products.noalias() += q * q.transpose();
    }
    mean /= ids.size();
    Eigen::Matrix3d covariance = products / ids.size() - mean * mean.transpose();
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(covariance);
    if (eig.info() != Eigen::Success) continue;
    auto v = eig.eigenvectors().col(0).eval();
    if (eig.eigenvalues().cwiseAbs().maxCoeff() < 1e-20) continue;
    if (v[2] < 0) v = -v;
    for (int axis = 0; axis < 3; ++axis) normals[i][axis] = static_cast<float>(v[axis]);
  }
  return normals;
}
}  // namespace tgs
