#pragma once
#include "surface_types.hpp"
#include <json/json.h>

namespace trajectory_surface {
struct BuildResult {
  unified_surface::SurfaceModel model;
  std::vector<unified_surface::Point> ground_path;
  Json::Value diagnostics;
  std::vector<unified_surface::Point> original_raw_normals;
  std::vector<unified_surface::Point> authority_path;
};
// Original RAW and trajectory only; optional preclassified point sets cannot
// supply a floor unless verified against RAW. No stored map is consumed.
BuildResult buildGround(const unified_surface::EvidenceInput& input,
                        const unified_surface::Config& config);
// Resolve only unsupported executed hypotheses in a footprint-scale walk
// neighborhood. Independent measured carriers and every finite XY domain stay.
Json::Value canonicalizeRemainingInference(unified_surface::SurfaceModel& model,
 const std::vector<unified_surface::Point>& path,std::vector<std::size_t>& final_curve_owners);
Json::Value canonicalizeExecutedInference(unified_surface::SurfaceModel& model,
                        const std::vector<unified_surface::Point>& ground_path);
// Labels describe observed-obstacle clearance on the constructed surface.
// Missing neighbouring support does not erase or recolour existing ground;
// complete robot-footprint support and edge passage are planner responsibilities.
void labelGround(unified_surface::SurfaceModel& model,
                 const unified_surface::EvidenceInput& input,
                 const std::vector<unified_surface::Point>& ground_path,
                 Json::Value& diagnostics);
}
