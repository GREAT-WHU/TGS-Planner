#pragma once
#include "tgs/core.hpp"
namespace tgs {
// Local PCA over the original 3D KNN32 observations, with unsigned normals.
// No voxel filtering, ground selection, or replacement of original RAW rows.
Cloud estimateNormals(const Cloud& points, size_t neighbors = 32, int threads = 2);
// Least-squares normal inside a strict-radius, bounded neighborhood.
Cloud estimateHybridNormals(const Cloud& points, double radius = .15, size_t neighbors = 32,
                            int threads = 2);
struct MappingParameters {
  double trajectory_spacing = .15, grid_resolution = .12, slope_threshold = .16;
  double seed_height_band = .12, support_height_band = .12;
  size_t minimum_support_points = 24;
  double source_fit_radius = .80, longitudinal_margin = .45, support_dilation = .12;
  double maximum_missing_span = 1.20;
  void validate() const;
};
std::vector<Cloud> segmentTraversal(const Cloud& path, const MappingParameters& parameters = {});
Point fitObservedPlane(const Cloud& points);
}  // namespace tgs
