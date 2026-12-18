#pragma once
#include "tgs/core.hpp"
namespace tgs {
struct GroundPriorConfig {
  double sensor_height = .396;
  int threads = 2;
  bool enable_dp = true;
  bool adapt_clearance = true;
  double min_clearance = .18;
  double max_clearance = 1.25;
  double plane_radius = 1.20;
  double max_step = .22;
  double surface_slope_max = .78;
  double plane_fill_distance = .60;
  double plane_max_residual = .06;
  double normal_radius = 0.;
  double resolution = .10;
  double dp_max_gap_distance = 6.5;
  double dp_max_step_xy = 1.8;
  double dp_max_grade = .95;
};
struct GroundPrior {
  Cloud points;
  std::vector<bool> used_fallback;
  size_t measured = 0, normal_candidates = 0;
  double effective_sensor_height = .396;
};
// Measured-height estimator for trajectory-guided surface mapping.
GroundPrior prepareGroundPrior(const Cloud& raw, const Cloud& trajectory, double fallback = .396,
                               int threads = 2);
GroundPrior prepareGroundPrior(const Cloud& raw, const Cloud& trajectory,
                               const GroundPriorConfig& config,
                               const Cloud* extra_ground = nullptr);
// Preserve every ordered RAW row; append only distinct, RAW-supported ground rows.
Cloud composeTerrainObservations(const Cloud& terrain, const Cloud& ground,
                                 size_t* verified_ground_rows = nullptr);
}  // namespace tgs
