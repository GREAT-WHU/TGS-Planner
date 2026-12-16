#include "tgs/source_mapping.hpp"
#include "mapping_internal.hpp"
#include "spatial.hpp"
#include <algorithm>
#include <cmath>
#include <set>

namespace tgs {
namespace {
WalkSurface measuredLayerReference(const std::vector<Region>& candidates, const Cloud& raw,
                                   const Cloud& normals, const Cloud& ground_prior) {
  if (raw.size() != normals.size() || ground_prior.empty())
    throw std::invalid_argument("Aligned measured support and trajectory required");
  WalkSurface reference;
  reference.path = ground_prior;
  XYIndex observed(raw), poses(ground_prior);
  Json::Value rows(Json::arrayValue);
  for (const auto& region : candidates) {
    if (region.domain.empty()) continue;
    const auto box = region.domain.bounds();
    auto nearby = poses.radius({(box[0] + box[2]) / 2, (box[1] + box[3]) / 2, 0},
                                std::hypot(box[2] - box[0], box[3] - box[1]) / 2 + .35);
    std::set<size_t> support_rows;
    size_t first_pose = ground_prior.size();
    for (auto pose_id : nearby) {
      const auto pose = ground_prior[pose_id];
      if (std::abs(pose[2] - planeHeight(region.plane, pose)) > .10 ||
          region.domain.distance(Geometry::point(pose)) > .35) continue;
      for (auto id : observed.radius(pose, .35)) {
        const auto point = raw[id];
        if (std::abs(point[2] - planeHeight(region.plane, point)) <= .10 &&
            std::abs(normals[id][2]) >= .85) {
          support_rows.insert(id);
          first_pose = std::min(first_pose, pose_id);
        }
      }
    }
    if (support_rows.size() < 6) continue;
    Json::Value evidence;
    const std::vector<size_t> ids(support_rows.begin(), support_rows.end());
    auto domain = measuredDomain(raw, normals, region.plane, ids, .10, .45, false, evidence)
                      .intersection(region.domain);
    // A boundary contact can leave lines beside the measured area. Only
    // polygonal support can establish a layer context with a finite boundary.
    if (domain.type() != GEOS_POLYGON && domain.type() != GEOS_MULTIPOLYGON) {
      evidence["zero_area_reference_remnants_removed"] = true;
      domain = Geometry::unite(domain.parts(GEOS_POLYGON));
    }
    if (domain.empty() || domain.area() < .01) continue;
    WalkPatch patch;
    patch.domain = std::move(domain);
    patch.plane = region.plane;
    patch.core = true;  // Association seed only. Never passed to walk enforcement.
    patch.interval = first_pose;
    patch.kind = "measured_layer_reference";
    evidence["candidate_region_id"] = region.id;
    evidence["reference_area_m2"] = patch.domain.area();
    evidence["reference_domain_wkt"] = patch.domain.wkt();
    rows.append(evidence);
    reference.patches.push_back(std::move(patch));
  }
  reference.ground_report["method"] = "measured_support_near_ground_height_reference";
  reference.ground_report["components"] = rows;
  reference.ground_report["trajectory_creates_surface"] = false;
  reference.ground_report["trajectory_clears_obstacles"] = false;
  reference.ground_report["height_tolerance_m"] = .10;
  reference.ground_report["local_observation_radius_m"] = .35;
  reference.ground_report["maximum_measured_edge_m"] = .45;
  return reference;
}

void remapProtectedObstacles(SurfaceMap& map, const Cloud& raw) {
  std::vector<Cloud> protected_rows(map.regions.size());
  for (size_t i = 0; i < map.regions.size(); ++i) {
    for (const auto& id : map.regions[i].metadata["source_order_clipping"]["protected_obstacle_raw_ids"]) {
      if (!id.isUInt64() || id.asUInt64() >= raw.size())
        throw std::invalid_argument("Protected RAW identity mismatch");
      protected_rows[i].push_back(raw[id.asUInt64()]);
      map.raw.push_back(raw[id.asUInt64()]);
    }
  }
  std::sort(map.raw.begin(), map.raw.end());
  map.raw.erase(std::unique(map.raw.begin(), map.raw.end()), map.raw.end());
  for (size_t i = 0; i < map.regions.size(); ++i) {
    auto& region = map.regions[i];
    region.protected_obstacles.clear();
    auto& ids = region.metadata["source_order_clipping"]["protected_obstacle_raw_ids"];
    ids = Json::Value(Json::arrayValue);
    for (const auto& point : protected_rows[i]) {
      const auto position = std::lower_bound(map.raw.begin(), map.raw.end(), point);
      if (position == map.raw.end() || *position != point)
        throw std::runtime_error("Protected obstacle remap failed");
      const auto index = size_t(position - map.raw.begin());
      ids.append(Json::UInt64(index));
      region.protected_obstacles.push_back(index);
    }
  }
}
}  // namespace

WalkReconstruction assembleObservedSupport(const Cloud& raw, const Cloud& normals,
                                           const Cloud& obstacles, const Cloud& sensors,
                                           const Cloud& ground_prior, const SurfaceMap& source,
                                           const Json::Value& source_report) {
  WalkReconstruction result;
  result.report = source_report;
  const auto reference = measuredLayerReference(source.regions, raw, normals, ground_prior);
  auto anchored = trajectoryAnchoredRegions(source.regions, reference, obstacles,
                                             result.report["trajectory_surface_authority"], false);
  result.surface.regions = retainObservedLayerRegions(
      source.regions, anchored, reference, raw, normals,
      result.report["trajectory_surface_authority"], result.report["observed_layer_retention"]);
  // Review only associated candidates. No trusted path footprint may exempt a
  // suspected underside, including a fragment recovered by layer retention.
  result.surface.regions = reviewDiscoveredSurfaceSides(
      result.surface.regions, raw, sensors, {}, result.report["surface_side_review"]);
  result.surface.raw = obstacles;
  remapProtectedObstacles(result.surface, raw);
  result.surface.joins = discoverSurfaceContacts(result.surface.regions);
  result.walk.path = ground_prior;
  result.walk.ground_report = reference.ground_report;
  result.report["measured_layer_reference"] = reference.ground_report;
  auto& audit = result.report["recorded_walk_surface"];
  audit["enabled"] = false;
  audit["ground_estimation"] = reference.ground_report;
  audit["source_intervals"] = Json::Value(Json::arrayValue);
  audit["source_regions"] = 0;
  audit["source_faces"] = 0;
  audit["core_faces"] = 0;
  audit["regions_replaced_in_core"] = Json::Value(Json::arrayValue);
  audit["private_cleared_obstacle_indices"] = Json::Value(Json::arrayValue);
  audit["private_cleared_body_points"] = 0;
  audit["reference_or_query_inputs"] = 0;
  audit["original_faces_inside_core_replaced"] = false;
  audit["body_clearance_authority"] = "none";
  normalizeWalkMap(result);
  return result;
}
}  // namespace tgs
