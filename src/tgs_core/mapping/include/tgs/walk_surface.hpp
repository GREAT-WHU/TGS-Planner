#pragma once
#include "tgs/global_planner.hpp"
namespace tgs {
struct WalkParameters {
  double minimum_width = .62, padding = .04, sensor_height = .396, height_correction = .18;
  double maximum_source_step = 1.5, lateral_search = 2.5, observation_window = .35,
         lateral_gap = .30;
  double replacement_height_band = .35, body_bottom = .24, body_top = .40;
  double maximum_source_grade = .85, maximum_source_height_step = .24;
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
