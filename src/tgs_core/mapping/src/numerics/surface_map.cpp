#include "deferred_mesh.hpp"
#include "tgs/global_planner.hpp"
#include "tgs/array_io.hpp"
#include "ordered_bounds_index.hpp"
#include "upstream_config.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <stdexcept>

namespace tgs {
Json::Value pointJson(const Point& p) {
  Json::Value a(Json::arrayValue);
  for (double x : p) a.append(x);
  return a;
}
Point jsonPoint(const Json::Value& a) {
  if (!a.isArray() || a.size() != 3) throw std::invalid_argument("Finite XYZ array required");
  Point p;
  for (int i = 0; i < 3; ++i) {
    if (!a[i].isNumeric()) throw std::invalid_argument("Numeric XYZ required");
    p[i] = a[i].asDouble();
  }
  if (!finite(p)) throw std::invalid_argument("Finite XYZ required");
  return p;
}
void normalizeRegionGeometry(Region& r) {
  if (r.domain.type() == GEOS_GEOMETRYCOLLECTION) {
    const auto polygons = r.domain.parts(GEOS_POLYGON);
    if (polygons.empty()) throw std::invalid_argument("Region has no finite surface polygons");
    r.domain = Geometry::unite(polygons);
    r.metadata["input_geometry_cleanup"] = "Retain surface polygons; discard zero-area line/point artifacts";
  }
  if (!r.domain.valid() &&
      (r.domain.type() == GEOS_POLYGON || r.domain.type() == GEOS_MULTIPOLYGON)) {
    // The supplied mapper can leave zero-width self-touching rings after
    // repeated overlays. Repair only numerical defects; never buffer a gap.
    const auto repaired = Geometry::unite(r.domain.makeValid().parts(GEOS_POLYGON));
    const double area_change = std::abs(repaired.area() - r.domain.area());
    const double boundary_change =
        repaired.empty() ? INFINITY : repaired.boundary().hausdorffDistance(r.domain.boundary());
    // A collapsed spike can be long but has no surface area. Its removal is
    // conservative; require every retained boundary to lie on an original
    // boundary, rather than requiring the discarded spike to be retained.
    const bool retained_boundaries_unchanged =
        !repaired.empty() && r.domain.boundary().buffer(1e-7).covers(repaired.boundary());
    if (!repaired.valid() || area_change > std::max(1e-10, r.domain.area() * 1e-8) ||
        !std::isfinite(boundary_change) || !retained_boundaries_unchanged)
      throw std::invalid_argument("Region topology defect exceeds numerical repair bounds");
    r.metadata["input_geometry_repair"]["method"] = "GEOS make-valid polygonal parts";
    r.metadata["input_geometry_repair"]["area_change_m2"] = area_change;
    r.metadata["input_geometry_repair"]["boundary_hausdorff_m"] = boundary_change;
    r.domain = repaired;
  }
  if (!r.domain.valid() ||
      (r.domain.type() != GEOS_POLYGON && r.domain.type() != GEOS_MULTIPOLYGON))
    throw std::invalid_argument("Valid polygonal finite region required");
}
namespace {
Region region(const Json::Value& row) {
  if (!row["id"].isInt()) throw std::invalid_argument("Integer region id required");
  Region r;
  r.id = row["id"].asInt();
  r.plane = jsonPoint(row["fitted_plane"]);
  r.domain = Geometry::wkt(row["final_footprint_wkt"].asString());
  r.metadata = row;
  normalizeRegionGeometry(r);
  r.unresolved = row["source_order_clipping"]["status"].asString() ==
                 "coincident_opposite_clip_sides_unresolved";
  for (auto& v : row["source_order_clipping"]["protected_obstacle_raw_ids"]) {
    if (!v.isUInt64())
      throw std::invalid_argument("Protected obstacle ids must be nonnegative integers");
    r.protected_obstacles.push_back(v.asUInt64());
  }
  return r;
}
Json::Value readJson(const std::string& path) {
  std::ifstream f(path);
  if (!f) throw std::runtime_error("Cannot read " + path);
  Json::Value value;
  Json::CharReaderBuilder reader;
  std::string error;
  if (!Json::parseFromStream(reader, f, &value, &error))
    throw std::runtime_error("Invalid JSON: " + error);
  return value;
}
}  // namespace
SurfaceMap SurfaceMap::fromJson(const Json::Value& value) {
  SurfaceMap m;
  if (!value["region_reports"].isArray() || !value["explicit_navigation_joins"].isArray())
    throw std::invalid_argument("TGS region_reports and explicit_navigation_joins required");
  for (auto& r : value["region_reports"]) m.regions.push_back(region(r));
  m.joins = value["explicit_navigation_joins"];
  for (auto& t : value["triangles"]) {
    if (t.size() != 3) throw std::invalid_argument("Triangle requires three vertices");
    m.triangles.push_back({jsonPoint(t[0]), jsonPoint(t[1]), jsonPoint(t[2])});
  }
  for (auto& o : value["owners"]) {
    if (!o.isInt()) throw std::invalid_argument("Integer triangle owner required");
    m.owners.push_back(o.asInt());
  }
  for (auto& p : value["raw"]) m.raw.push_back(jsonPoint(p));
  double precision = value.get("geometry_precision_grid_m", 0).asDouble();
  if (!std::isfinite(precision) || precision < 0)
    throw std::invalid_argument("Invalid geometry precision");
  // Saved-surface canonicalization precedes precision reconciliation in PlannerMap.
  m.canonicalize();
  if (precision > 0)
    for (auto& r : m.regions) r.domain = r.domain.precision(precision);
  for (auto& r : m.regions) r.motion = r.domain.buffer(1e-8);
  return m;
}
SurfaceMap SurfaceMap::load(const std::string& summary, const std::string& mesh,
                            const std::string& pcd) {
  auto json = readJson(summary);
  auto triangles = readSurfaceMesh(mesh);
  auto owners = readNpz(mesh, "triangle_region_ids");
  auto values = owners.doubles();
  if (owners.shape.size() != 1 || values.size() != triangles.size())
    throw std::invalid_argument("One region owner per triangle required");
  json["triangles"] = Json::Value(Json::arrayValue);
  json["owners"] = Json::Value(Json::arrayValue);
  for (size_t i = 0; i < triangles.size(); ++i) {
    if (!std::isfinite(values[i]) || values[i] != std::floor(values[i]) || values[i] < 0 ||
        values[i] > 2147483647)
      throw std::invalid_argument("Invalid triangle region id");
    Json::Value t(Json::arrayValue);
    for (auto& p : triangles[i]) t.append(pointJson(p));
    json["triangles"].append(t);
    json["owners"].append(static_cast<int>(values[i]));
  }
  auto map = fromJson(json);
  if (pcd.size() >= 4 && pcd.substr(pcd.size() - 4) == ".npy") {
    const auto cloud = readNpy(pcd);
    if (cloud.shape.size() != 2 || cloud.shape[1] != 3 || !cloud.shape[0])
      throw std::invalid_argument("Obstacle array must be nonempty Nx3");
    const auto values = cloud.doubles();
    for (size_t i = 0; i < cloud.shape[0]; ++i) {
      Point p{values[3 * i], values[3 * i + 1], values[3 * i + 2]};
      if (!finite(p)) throw std::invalid_argument("Nonfinite obstacle array");
      map.raw.push_back(p);
    }
  } else
    map.raw = readPcd(pcd);
  if (map.raw.empty()) throw std::invalid_argument("Matching full obstacle PCD must not be empty");
  return map;
}
void SurfaceMap::canonicalize() {
  if (triangles.size() != owners.size())
    throw std::invalid_argument("Triangle ownership length mismatch");
  std::map<int, size_t> byid;
  std::map<int, std::vector<size_t>> mesh_by_owner;
  for (size_t i = 0; i < regions.size(); ++i)
    if (!byid.emplace(regions[i].id, i).second) throw std::invalid_argument("Duplicate region id");
  for (size_t i = 0; i < triangles.size(); ++i) {
    if (!byid.count(owners[i])) throw std::invalid_argument("Missing mesh owner");
    mesh_by_owner[owners[i]].push_back(i);
    for (auto p : triangles[i])
      if (!finite(p)) throw std::invalid_argument("Nonfinite mesh");
  }
  for (auto& j : joins)
    if (!j["source"].isInt() || !j["target"].isInt() || !byid.count(j["source"].asInt()) ||
        !byid.count(j["target"].asInt()))
      throw std::invalid_argument("Join references missing region");
  size_t n = regions.size();
  std::vector<size_t> parent(n);
  std::iota(parent.begin(), parent.end(), 0);
  std::map<size_t, std::vector<size_t>> members;
  for (size_t i = 0; i < n; ++i) members[i] = {i};
  auto root = [&](size_t i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  const bool indexed=upstreamIndexEnabled();
  OrderedBoundsIndex region_index;
  if(indexed)for(size_t i=0;i<n;++i)region_index.insert(i,regions[i].domain);
  for (size_t i = 0; i < n; ++i) {
    std::vector<size_t> candidates;
    if(indexed)candidates=region_index.query(regions[i].domain.bounds());
    else {candidates.resize(n);std::iota(candidates.begin(),candidates.end(),0);}
    for (auto j:candidates) {
      if(j<=i)continue;
      if (regions[i].unresolved || regions[j].unresolved) continue;
      size_t a = root(i), b = root(j);
      if (a == b) continue;
      if (regions[a].id > regions[b].id) std::swap(a, b);
      bool equivalent = true;
      for (auto k : members[b]) {
        if (regions[k].domain.empty()) continue;
        auto box = regions[k].domain.bounds();
        Point delta;
        for (int d = 0; d < 3; ++d) delta[d] = regions[k].plane[d] - regions[a].plane[d];
        for (double x : {box[0], box[2]})
          for (double y : {box[1], box[3]})
            if (std::abs(planeHeight(delta, {x, y, 0})) > 1e-8) equivalent = false;
      }
      if (!equivalent) continue;
      // Root/anchor plane equivalence is necessary for merging. Reject these
      // pairs before GEOS while retaining original candidate and merge order.
      if (!regions[i].domain.intersects(regions[j].domain)) continue;
      auto contact = regions[i].domain.intersection(regions[j].domain);
      if (contact.area() <= 1e-12 && contact.length() <= 1e-8) continue;
      parent[b] = a;
      members[a].insert(members[a].end(), members[b].begin(), members[b].end());
      members.erase(b);
    }
  }
  std::vector<size_t> order;
  for (auto& entry : members) order.push_back(entry.first);
  std::sort(order.begin(), order.end(),
            [&](size_t a, size_t b) { return regions[a].id < regions[b].id; });
  std::map<int, int> remap;
  std::vector<Region> out;
  std::vector<Triangle> faces;
  std::vector<int> face_owners;
  canonical_report["input_regions"] = Json::UInt64(n);
  canonical_report["input_triangles"] = Json::UInt64(triangles.size());
  for (auto anchor : order) {
    Region r = regions[anchor];
    std::set<size_t> protected_ids;
    std::set<int> sources;
    std::vector<Geometry> domains;
    for (auto i : members[anchor]) {
      remap[regions[i].id] = r.id;
      domains.push_back(regions[i].domain);
      protected_ids.insert(regions[i].protected_obstacles.begin(),
                           regions[i].protected_obstacles.end());
      auto source = regions[i].metadata["source_region_ids"];
      if (source.isArray())
        for (auto& id : source) sources.insert(id.asInt());
      else
        sources.insert(regions[i].id);
    }
    r.protected_obstacles.assign(protected_ids.begin(), protected_ids.end());
    r.metadata["source_region_ids"] = Json::Value(Json::arrayValue);
    for (int id : sources) r.metadata["source_region_ids"].append(id);
    if (members[anchor].size() > 1) {
      r.domain = Geometry::unite(domains);
      if (!deferIntermediateMesh()) {
      std::vector<Geometry> mesh_parts;
      for (const auto& component : r.domain.parts(GEOS_POLYGON)) {
        Geometry mesh;
        try { mesh = component.triangulate(); }
        catch (const std::runtime_error&) {
          auto repaired = component.precision(1e-7);
          const double change = component.difference(repaired).area() + repaired.difference(component).area();
          if (change > std::max(1e-7,component.area()*1e-7)) throw;
          mesh = repaired.triangulate();
        }
        auto parts = mesh.parts(GEOS_POLYGON);
        mesh_parts.insert(mesh_parts.end(),parts.begin(),parts.end());
      }
      for (auto& polygon : mesh_parts) {
        auto xy = polygon.coordinates();
        if (xy.size() < 3) throw std::runtime_error("Invalid constrained triangulation");
        Triangle t;
        for (int k = 0; k < 3; ++k) {
          t[k] = xy[k];
          t[k][2] = planeHeight(r.plane, t[k]);
        }
        faces.push_back(t);
        face_owners.push_back(r.id);
      }
      }
    } else if (!deferIntermediateMesh())
      for (auto i:mesh_by_owner[r.id]) {
          faces.push_back(triangles[i]);
          face_owners.push_back(r.id);
      }
    r.motion = r.domain.buffer(1e-8);
    out.push_back(std::move(r));
  }
  Json::Value connections(Json::arrayValue);
  std::set<std::string> seen;
  for (auto j : joins) {
    int a = remap.at(j["source"].asInt()), b = remap.at(j["target"].asInt());
    if (a == b) continue;
    j["source"] = a;
    j["target"] = b;
    Json::Value key(Json::arrayValue);
    for (auto field : {"source", "target", "status", "kind", "source_boundary_xy"})
      key.append(j[field]);
    key.append(j.get("enumerate_all_finite_geometric_parts", false));
    if (seen.insert(key.toStyledString()).second) connections.append(j);
  }
  for (auto& entry : remap)
    canonical_report["source_to_canonical"][std::to_string(entry.first)] = entry.second;
  canonical_report["regions"] = Json::UInt64(out.size());
  canonical_report["merged_regions"] = Json::UInt64(n - out.size());
  canonical_report["triangles"] = Json::UInt64(faces.size());
  regions = std::move(out);
  triangles = std::move(faces);
  owners = std::move(face_owners);
  joins = std::move(connections);
}
}  // namespace tgs
