#include "deferred_mesh.hpp"
#include "tgs/source_mapping.hpp"
#include "tgs/walk_surface.hpp"
#include "ordered_bounds_index.hpp"
#include "upstream_config.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <set>

namespace tgs {
namespace {
bool boundsOverlap(const std::array<double, 4>& a, const std::array<double, 4>& b) {
  return a[0] <= b[2] && b[0] <= a[2] && a[1] <= b[3] && b[1] <= a[3];
}
Point roundedEdgePoint(Point p) {
  for (auto& v : p) v = std::nearbyint(v * 1e7) / 1e7;
  return p;
}
void serializeRegion(SurfaceMap& map, const Region& r, Json::Value& repairs) {
  if (deferIntermediateMesh()) return;
  Geometry mesh;
  try {
    mesh = r.domain.triangulate();
  } catch (const std::runtime_error& error) {
    auto fixed = r.domain.precision(1e-7);
    double change = r.domain.difference(fixed).area() + fixed.difference(r.domain).area();
    if (change > std::max(1e-7, r.domain.area() * 1e-7)) throw;
    mesh = fixed.triangulate();
    Json::Value repair;
    repair["id"] = r.id;
    repair["error"] = error.what();
    repair["precision_grid_m"] = 1e-7;
    repair["symmetric_difference_area_m2"] = change;
    repairs.append(repair);
  }
  for (auto face : mesh.parts(GEOS_POLYGON)) {
    auto p = face.coordinates();
    if (p.size() != 4) throw std::runtime_error("Non-triangle mesh face");
    Triangle triangle;
    for (int k = 0; k < 3; ++k) {
      triangle[k] = p[k];
      triangle[k][2] = planeHeight(r.plane, p[k]);
    }
    map.triangles.push_back(triangle);
    map.owners.push_back(r.id);
  }
}
}  // namespace

WalkReconstruction enforceRecordedWalk(const Cloud& raw, const Cloud& normals,
                                       const Cloud& obstacles, const Cloud& sensors,
                                       const Cloud& ground_prior, const SurfaceMap& source,
                                       const Json::Value& source_report, bool trusted,
                                       const WalkParameters& config,
                                       const WalkSurface* prepared_walk) {
  auto started = std::chrono::steady_clock::now();
  WalkReconstruction result;
  if (prepared_walk && !trusted)
    throw std::invalid_argument("Prepared execution support requires explicit walk authority");
  result.walk = prepared_walk ? *prepared_walk :
      constructRecordedWalk(raw, normals, obstacles, sensors, ground_prior, trusted, config);
  result.report = source_report;
  auto& map = result.surface;
  auto& report = result.report;
  auto admitted = reviewDiscoveredSurfaceSides(source.regions,raw,sensors,result.walk,
                                               report["surface_side_review"]);
  int next = 0;
  for (auto& r : source.regions) next = std::max(next, r.id + 1);
  std::vector<std::pair<const WalkPatch*, std::array<double, 4>>> core;
  for (const auto& p : result.walk.patches)
    if (p.core) core.emplace_back(&p, p.domain.bounds());
  const bool indexed=upstreamIndexEnabled();
  OrderedBoundsIndex core_index,represented_index;
  if(indexed)for(size_t i=0;i<core.size();++i)core_index.insert(i,core[i].first->domain);
  Json::Value changed(Json::arrayValue), repairs(Json::arrayValue), remnants(Json::arrayValue);
  for (auto r : admitted) {
    if (r.domain.empty()) continue;
    auto bounds = r.domain.bounds();
    std::vector<Geometry> cuts;
    std::vector<size_t> core_ids;
    if(indexed)core_ids=core_index.query(bounds);
    else {core_ids.resize(core.size());std::iota(core_ids.begin(),core_ids.end(),0);}
    for (auto core_id : core_ids) {
      const auto& item=core[core_id];
      if (!boundsOverlap(bounds, item.second) || !r.domain.intersects(item.first->domain)) continue;
      auto part = r.domain.intersection(item.first->domain)
                      .heightCompatible(r.plane, item.first->plane, config.replacement_height_band);
      if (!part.empty()) cuts.push_back(part);
    }
    if (!cuts.empty()) {
      double before = r.domain.area();
      r.domain = r.domain.difference(Geometry::unite(cuts));
      if (before - r.domain.area() > 1e-8) {
        Json::Value row;
        row["id"] = r.id;
        row["replaced_core_area_m2"] = before - r.domain.area();
        changed.append(row);
      }
    }
    if (r.domain.empty()) continue;
    // Boolean subtraction can leave zero-area lines alongside the remaining
    // surface. Only polygonal support has an area and a corresponding mesh.
    if (r.domain.type() != GEOS_POLYGON && r.domain.type() != GEOS_MULTIPOLYGON) {
      const auto polygonal = Geometry::unite(r.domain.parts(GEOS_POLYGON));
      Json::Value row;
      row["id"] = r.id;
      row["input_type"] = r.domain.type();
      row["input_area_m2"] = r.domain.area();
      row["retained_area_m2"] = polygonal.area();
      row["discarded_zero_area_wkt"] = r.domain.difference(polygonal).wkt();
      remnants.append(row);
      r.domain = polygonal;
    }
    if (r.domain.empty()) continue;
    r.motion = r.domain.buffer(1e-8);
    r.metadata["final_footprint_wkt"] = r.domain.wkt();
    r.metadata["final_area_m2"] = r.domain.area();
    serializeRegion(map, r, repairs);
    if(indexed)represented_index.insert(map.regions.size(),r.domain);
    map.regions.push_back(std::move(r));
  }
  size_t source_start = map.triangles.size(), core_faces = 0;
  for (const auto& p : result.walk.patches) {
    Region r;
    r.id = next++;
    r.plane = p.plane;
    r.domain = p.domain;
    const bool measured_extension = p.kind == "observed_terminal_continuation";
    if (measured_extension) {
      std::vector<Geometry> represented;
      const auto bounds = r.domain.bounds();
      std::vector<size_t> represented_ids;
      if(indexed)represented_ids=represented_index.query(bounds);
      else {represented_ids.resize(map.regions.size());std::iota(represented_ids.begin(),represented_ids.end(),0);}
      for (auto represented_id : represented_ids) {
        const auto& existing=map.regions[represented_id];
        if (!boundsOverlap(bounds, existing.domain.bounds()) || !r.domain.intersects(existing.domain))
          continue;
        represented.push_back(r.domain.intersection(existing.domain)
                                  .heightCompatible(r.plane, existing.plane, .12));
      }
      if (!represented.empty()) r.domain = r.domain.difference(Geometry::unite(represented));
      if (r.domain.type() != GEOS_POLYGON && r.domain.type() != GEOS_MULTIPOLYGON)
        r.domain = Geometry::unite(r.domain.parts(GEOS_POLYGON));
      if (r.domain.empty() || r.domain.area() < 1e-10) continue;
    }
    r.motion = r.domain.buffer(1e-8);
    r.metadata["id"] = r.id;
    r.metadata["fitted_plane"] = pointJson(p.plane);
    r.metadata["final_footprint_wkt"] = r.domain.wkt();
    r.metadata["final_area_m2"] = r.domain.area();
    r.metadata["recorded_walk_authority"] = p.core;
    r.metadata["surface_authority"] = p.kind;
    r.metadata["source_interval"] = Json::UInt64(p.interval);
    r.metadata["observed_support_only"] = result.walk.observed_support_only;
    if (measured_extension) r.metadata["measured_floor_discovery"] = true;
    if (measured_extension) {
      serializeRegion(map, r, repairs);
      if(indexed)represented_index.insert(map.regions.size(),r.domain);
      map.regions.push_back(std::move(r));
      continue;
    }
    if(indexed)represented_index.insert(map.regions.size(),r.domain);
    map.regions.push_back(r);
if (!deferIntermediateMesh()) {
    for (auto triangle : p.triangles) {
      map.triangles.push_back(triangle);
      map.owners.push_back(r.id);
      if (p.core) ++core_faces;
    }
    }
  }
  using Edge = std::pair<Point, Point>;
  std::map<Edge, int> edges;
  std::set<std::pair<int, int>> welded_pairs;
  Json::Value welded(Json::arrayValue);
  for (size_t i = source_start; i < map.triangles.size(); ++i) {
    const auto& tri = map.triangles[i];
    int owner = map.owners[i];
    for (int k = 0; k < 3; ++k) {
      auto a = tri[k], b = tri[(k + 2) % 3];
      // std::minmax returns references; materialize stable values before use.
      auto first = roundedEdgePoint(a), last = roundedEdgePoint(b);
      if (last < first) std::swap(first, last);
      Edge edge{first, last};
      auto found = edges.find(edge);
      if (found != edges.end() && found->second != owner) {
        std::pair<int, int> pair = std::minmax(owner, found->second);
        if (welded_pairs.insert(pair).second) {
          Json::Value join;
          join["source"] = pair.first;
          join["target"] = pair.second;
          join["kind"] = "recorded_walk_shared_edge";
          join["status"] = "positive_width_near_source";
          join["enumerate_all_finite_geometric_parts"] = true;
          join["actual_surface_contact"] = true;
          join["source_boundary_xy"].append((a[0] + b[0]) / 2);
          join["source_boundary_xy"].append((a[1] + b[1]) / 2);
          join["shared_edge_xyz"].append(pointJson(a));
          join["shared_edge_xyz"].append(pointJson(b));
          welded.append(join);
        }
      }
      edges[edge] = owner;
    }
  }
  map.joins = discoverSurfaceContacts(map.regions);
  std::set<std::pair<int, int>> contacts;
  for (auto j : map.joins) contacts.insert(std::minmax(j["source"].asInt(), j["target"].asInt()));
  for (auto j : welded)
    if (!contacts.count({j["source"].asInt(), j["target"].asInt()})) map.joins.append(j);
  std::vector<size_t> removed;
  map.raw = filterExecutedBody(obstacles, result.walk, &removed, config);
  std::map<size_t, Cloud> protected_rows;
  for (size_t i = 0; i < map.regions.size(); ++i) {
    const auto& metadata = map.regions[i].metadata;
    Cloud points;
    for (auto id : metadata["source_order_clipping"]["protected_obstacle_raw_ids"]) {
      if (!id.isUInt64() || id.asUInt64() >= raw.size())
        throw std::invalid_argument("Protected RAW identity mismatch");
      points.push_back(raw[id.asUInt64()]);
    }
    if (!points.empty()) {
      points = filterExecutedBody(points, result.walk, nullptr, config);
      protected_rows.emplace(i, points);
      map.raw.insert(map.raw.end(), points.begin(), points.end());
    }
  }
  if (!protected_rows.empty()) {
    std::sort(map.raw.begin(), map.raw.end());
    map.raw.erase(std::unique(map.raw.begin(), map.raw.end()), map.raw.end());
    for (const auto& item : protected_rows) {
      auto& r = map.regions[item.first];
      auto& ids = r.metadata["source_order_clipping"]["protected_obstacle_raw_ids"];
      ids = Json::Value(Json::arrayValue);
      r.protected_obstacles.clear();
      for (auto p : item.second) {
        size_t i = std::lower_bound(map.raw.begin(), map.raw.end(), p) - map.raw.begin();
        if (i >= map.raw.size() || map.raw[i] != p)
          throw std::runtime_error("Protected obstacle remap failed");
        ids.append(Json::UInt64(i));
        r.protected_obstacles.push_back(i);
      }
    }
  }
  report["region_reports"] = Json::Value(Json::arrayValue);
  for (const auto& r : map.regions) report["region_reports"].append(r.metadata);
  report["fitted_regions"] = Json::UInt64(map.regions.size());
  report["regional_triangles"] = Json::UInt64(map.triangles.size());
  report["explicit_navigation_joins"] = map.joins;
  report["walk_triangulation_repairs"] = repairs;
  report["walk_zero_area_remnants"] = remnants;
  auto& audit = report["recorded_walk_surface"];
  audit["ground_estimation"] = result.walk.ground_report;
  audit["observed_support_only"] = result.walk.observed_support_only;
  audit["source_intervals"] = result.walk.sections;
  audit["source_regions"] = Json::UInt64(result.walk.patches.size());
  audit["source_faces"] = Json::UInt64(map.triangles.size() - source_start);
  audit["core_faces"] = Json::UInt64(core_faces);
  audit["regions_replaced_in_core"] = changed;
  audit["private_cleared_obstacle_indices"] = Json::Value(Json::arrayValue);
  for (auto i : removed) audit["private_cleared_obstacle_indices"].append(Json::UInt64(i));
  audit["private_cleared_body_points"] = Json::UInt64(removed.size());
  audit["reference_or_query_inputs"] = 0;
  audit["original_faces_inside_core_replaced"] = true;
  audit["body_clearance_authority"] =
      result.walk.observed_support_only
          ? "Trusted recorded execution intersected with measured ground support and original body-height band"
          : "Explicitly trusted recorded execution, mandatory footprint only; original static cloud untouched";
  audit["seconds"] =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  return result;
}
}  // namespace tgs
