#pragma once
#include "tgs/core.hpp"
#include <jsoncpp/json/json.h>
namespace tgs {
struct LoftParameters {
  double spacing = .12, tangent_window = .45, observation_half_window = .35, lateral_search = 2.5;
  double ground_tolerance = .20, support_gap = .45, wall_bottom = .30, wall_top = 1.40;
  double wall_bin = .08, wall_margin = .04, wall_minimum_height_span = .25;
  int wall_minimum_points = 6;
  double robot_height = .40, body_bottom = .24, safety_margin = .03, missing_section_limit = 1.2;
  double maximum_source_step = 1.5, near_drop_minimum = .40, near_drop_maximum = .85;
  double minimum_half_width = .08, maximum_lateral_grade = .20;
  bool fit_lateral_height = false;
  void validate() const;
};
struct LoftResult {
  std::vector<Triangle> triangles;
  Cloud centres, lateral_axes;
  std::vector<std::array<double, 2>> widths;
  std::vector<bool> section_accepted, strip_accepted;
  std::vector<double> source_coordinate, lateral_grades;
  Json::Value evidence{Json::arrayValue};
};
LoftResult fitTrajectoryRegion(const Cloud& raw, const Cloud& normals, const Cloud& ground_path,
                               const LoftParameters& parameters = {});
}  // namespace tgs
