#pragma once
#include "tgs/global_planner.hpp"
namespace tgs {
struct WalkParameters {
  double minimum_width = .62, padding = .04, sensor_height = .396, height_correction = .18;
  double maximum_source_step = 1.5, lateral_search = 2.5, observation_window = .35,
         lateral_gap = .30;
  double replacement_height_band = .35, body_bottom = .24, body_top = .40;
  double maximum_source_grade = .85, maximum_source_height_step = .24;
  bool enable_stair_bridge = true;
  double stair_window_max_grade = .95, stair_max_single_step_dz = 1.05;
  double stair_max_span = 0.90;
  double stair_max_shift = 0.30;
  double stair_min_flank_rise = 0.035;
  double stair_witness_width = 0.60;
  double stair_witness_dz = 0.18;
  double stair_min_normal_z = 0.55;
  int stair_min_samples = 3;
  double stair_min_lateral = 0.08;
  bool dense_stair_filter = true;
  double dense_stair_window = 0.60;
  double dense_stair_max_step = 0.26;
  double dense_stair_min_rise = 0.16;
  double dense_stair_max_error = 0.48;
  double dense_stair_residual = 0.055;
  int cap_sides = 16;
  void validate() const;
};
struct WalkPatch {
  std::vector<Triangle> triangles;
  Point plane;
  Geometry domain;
  std::string kind;
  size_t interval;
  bool core;
};
struct WalkSurface {
  Cloud path, gradients;
  std::vector<bool> valid_intervals;
  std::vector<WalkPatch> patches;
  Json::Value ground_report, sections{Json::arrayValue};
  bool observed_support_only = false;
};
WalkSurface constructRecordedWalk(const Cloud& raw, const Cloud& normals, const Cloud& obstacles,
                                  const Cloud& sensors, const Cloud& ground_prior, bool trusted,
                                  const WalkParameters& parameters = {});
Cloud filterExecutedBody(const Cloud& obstacles, const WalkSurface& walk,
                         std::vector<size_t>* removed, const WalkParameters& parameters = {});
}  // namespace tgs
