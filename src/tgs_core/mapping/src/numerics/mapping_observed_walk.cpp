#include "deferred_mesh.hpp"
#include "tgs/source_mapping.hpp"
#include "mapping_internal.hpp"
#include "spatial.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>

namespace tgs {
namespace {
Geometry polygons(const Geometry& value) {
  return value.type() == GEOS_POLYGON || value.type() == GEOS_MULTIPOLYGON
             ? value : Geometry::unite(value.parts(GEOS_POLYGON));
}

void triangulate(WalkPatch& patch) {
  patch.triangles.clear();
  if (deferIntermediateMesh()) return;
  Geometry mesh;
  try {
    mesh = patch.domain.triangulate();
  } catch (const std::runtime_error&) {
    const auto repaired = patch.domain.precision(1e-7);
    const auto delta = patch.domain.difference(repaired).area() + repaired.difference(patch.domain).area();
    if (delta > std::max(1e-7, patch.domain.area() * 1e-7)) throw;
    mesh = repaired.triangulate();
  }
  for (const auto& face : mesh.parts(GEOS_POLYGON)) {
    const auto points = face.coordinates();
    if (points.size() != 4) throw std::runtime_error("Expected bounded walk triangle");
    Triangle triangle;
    for (int k = 0; k < 3; ++k) {
      triangle[k] = points[k];
      triangle[k][2] = planeHeight(patch.plane, points[k]);
    }
    patch.triangles.push_back(triangle);
  }
}

Geometry excludeBarriers(const Geometry& domain, Point plane, const Cloud& obstacles,
                         const XYIndex& obstacle_tree) {
  if (domain.empty()) return domain;
  const auto box = domain.bounds();
  const auto ids = obstacle_tree.radius({(box[0] + box[2]) / 2, (box[1] + box[3]) / 2, 0},
                                        std::hypot(box[2] - box[0], box[3] - box[1]) / 2 + .1);
  std::set<std::pair<long long, long long>> cells;
  for (auto id : ids) {
    const auto point = obstacles[id];
    const auto height = point[2] - planeHeight(plane, point);
    if (height >= .24 && height <= .65 && domain.distance(Geometry::point(point)) <= .09)
      cells.emplace(std::floor(point[0] / .04), std::floor(point[1] / .04));
  }
  std::vector<Geometry> cuts;
  for (const auto& cell : cells)
    cuts.push_back(Geometry::point({(cell.first + .5) * .04, (cell.second + .5) * .04, 0}).buffer(.09, 8));
  return cuts.empty() ? domain : polygons(domain.difference(Geometry::unite(cuts)));
}
}  // namespace

WalkSurface constructObservedRecordedWalk(const Cloud& raw, const Cloud& normals,
                                          const Cloud& obstacles, const Cloud& sensors,
                                          const Cloud& ground_prior,
                                          const WalkParameters& config) {
  auto result = constructRecordedWalk(raw, normals, obstacles, sensors, ground_prior, true, config);
  result.observed_support_only = true;
  const auto original = std::move(result.patches);
  result.patches.clear();
  XYIndex index(raw);
  Json::Value records(Json::arrayValue);
  double removed_area = 0.;
  size_t removed_patches = 0;
  for (auto patch : original) {
    const auto box = patch.domain.bounds();
    const auto ids = index.radius({(box[0] + box[2]) / 2, (box[1] + box[3]) / 2, 0},
                                  std::hypot(box[2] - box[0], box[3] - box[1]) / 2 + .45);
    const bool sloped = std::hypot(patch.plane[0], patch.plane[1]) >= .22;
    Json::Value evidence;
    const auto measured = measuredDomain(raw, normals, patch.plane, ids,
                                         config.height_correction, sloped ? .24 : .30,
                                         false, evidence, sloped);
    const double before = patch.domain.area();
    patch.domain = polygons(patch.domain.intersection(measured));
    removed_area += before - patch.domain.area();
    evidence["source_interval"] = Json::UInt64(patch.interval);
    evidence["kind"] = patch.kind;
    evidence["original_area_m2"] = before;
    evidence["retained_area_m2"] = patch.domain.area();
    evidence["support_height_band_m"] = config.height_correction;
    records.append(evidence);
    if (patch.domain.empty() || patch.domain.area() < 1e-10) {
      ++removed_patches;
      continue;
    }
    triangulate(patch);
    result.patches.push_back(std::move(patch));
  }

  // A physical execution footprint only clears the body band where measured
  // ground supports it. Measured extensions outside that footprint never clear.
  const auto static_obstacles = filterExecutedBody(obstacles, result, nullptr, config);
  XYIndex obstacle_tree(static_obstacles);
  std::set<size_t> endpoints;
  for (size_t i = 0; i < result.path.size(); ++i) {
    const bool previous = i > 0 && result.valid_intervals[i - 1];
    const bool next = i < result.valid_intervals.size() && result.valid_intervals[i];
    if (previous != next) endpoints.insert(i);
  }
  std::vector<WalkPatch> terminal_seeds;
  for (const auto& patch : result.patches)
    if (patch.kind == "recorded_walk_node" && endpoints.count(patch.interval) &&
        std::hypot(patch.plane[0], patch.plane[1]) < .22)
      terminal_seeds.push_back(patch);
  std::vector<size_t> all_rows(raw.size());
  std::iota(all_rows.begin(), all_rows.end(), 0);
  Json::Value extensions(Json::arrayValue);
  for (const auto& seed : terminal_seeds) {
    Json::Value evidence;
    auto measured = measuredDomain(raw, normals, seed.plane, all_rows, .065, .30, false, evidence);
    measured = excludeBarriers(measured, seed.plane, static_obstacles, obstacle_tree);
    std::vector<Geometry> connected;
    for (const auto& component : measured.parts(GEOS_POLYGON))
      if (component.intersection(seed.domain).area() >= .01) connected.push_back(component);
    auto domain = Geometry::unite(connected);
    if (domain.empty()) continue;
    Region candidate;
    candidate.id = 0;
    candidate.plane = seed.plane;
    candidate.domain = domain;
    candidate.motion = domain;
    candidate.metadata["measured_floor_discovery"] = true;
    const auto reviewed = reviewDiscoveredSurfaceSides({candidate}, raw, sensors, result,
                                                       evidence["surface_side_review"]);
    if (reviewed.empty()) continue;
    WalkPatch extension;
    extension.domain = reviewed[0].domain;
    extension.plane = seed.plane;
    extension.kind = "observed_terminal_continuation";
    extension.interval = seed.interval;
    extension.core = false;
    triangulate(extension);
    evidence["source_interval"] = Json::UInt64(seed.interval);
    evidence["observed_area_m2"] = extension.domain.area();
    evidence["candidate_domain_is_upper_bound"] = false;
    evidence["body_clearance_authority"] = false;
    evidence["observed_footprint_wkt"] = extension.domain.wkt();
    extensions.append(evidence);
    result.patches.push_back(std::move(extension));
  }
  auto& audit = result.ground_report["observation_bounded_walk"];
  audit["patches"] = records;
  audit["terminal_continuations"] = extensions;
  audit["unobserved_patch_area_removed_m2"] = removed_area;
  audit["removed_empty_patches"] = Json::UInt64(removed_patches);
  audit["unobserved_minimum_width_authorized"] = false;
  audit["continuous_execution_height_reference"] = true;
  audit["body_filter_requires_observed_ground"] = true;
  audit["candidate_domain_is_upper_bound"] = false;
  return result;
}
}  // namespace tgs
