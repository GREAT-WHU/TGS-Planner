#include "global_internal.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tgs {
std::vector<size_t> GlobalPlanner::Impl::candidates(const Point& a, const Point& b) const {
  std::vector<size_t> ids;
  const IndexBox query(IndexPoint(std::min(a[0], b[0]), std::min(a[1], b[1])),
                       IndexPoint(std::max(a[0], b[0]), std::max(a[1], b[1])));
  for (auto entry = motion_index.qbegin(boost::geometry::index::intersects(query));
       entry != motion_index.qend(); ++entry)
    ids.push_back(entry->second);
  // Preserve the original region order, including contacts on box boundaries.
  std::sort(ids.begin(), ids.end());
  return ids;
}
bool GlobalPlanner::Impl::singleRegion(const Point& a, const Point& b, const Region& r,
                                       double tol) const {
  if (std::max(std::abs(planeHeight(r.plane, a) - a[2]), std::abs(planeHeight(r.plane, b) - b[2])) >
      tol)
    return false;
  return r.motion.covers(Geometry::line({a, b}));
}
bool GlobalPlanner::Impl::supports(const Point& a, const Point& b, double tol) const {
  return supports(a, b, tol, candidates(a, b)) && footprintSupported(a, b, tol);
}
bool GlobalPlanner::Impl::supports(const Point& a, const Point& b, double tol,
                                   const std::vector<size_t>& selected) const {
  if (std::hypot(b[0] - a[0], b[1] - a[1]) < 1e-10) {
    auto point = Geometry::point(a);
    for (auto i : selected) {
      auto& r = map.regions[i];
      if (r.domain.covers(point) && std::max(std::abs(a[2] - planeHeight(r.plane, a)),
                                             std::abs(b[2] - planeHeight(r.plane, b))) <= tol)
        return true;
    }
    return false;
  }
  auto line = Geometry::line({a, b});
  int axis = std::abs(b[0] - a[0]) >= std::abs(b[1] - a[1]) ? 0 : 1;
  Point plane{0, 0, 0};
  plane[axis] = (b[2] - a[2]) / (b[axis] - a[axis]);
  plane[2] = a[2] - plane[axis] * a[axis];
  for (auto i : selected)
    if (singleRegion(a, b, map.regions[i], tol)) return true;
  std::vector<Geometry> covered;
  for (auto i : selected) {
    auto& r = map.regions[i];
    covered.push_back(line.intersection(r.motion).heightCompatible(plane, r.plane, tol));
  }
  return Geometry::unite(covered).buffer(1e-8).covers(line);
}
size_t GlobalPlanner::Impl::add(Point point, const std::set<int>& owners) {
  Point key;
  for (int i = 0; i < 3; ++i) key[i] = std::nearbyint(point[i] * 1e8) / 1e8;
  for (auto i : node_keys[key]) {
    bool common = false;
    for (int id : owners) common |= node_owners[i].count(id) > 0;
    if (!common || distance3(nodes[i], point) > 1e-9) continue;
    bool valid = true;
    for (int id : owners) {
      auto& r = map.regions[by_id.at(id)];
      if (std::abs(planeHeight(r.plane, nodes[i]) - nodes[i][2]) > p.surface_tolerance ||
          !r.motion.covers(Geometry::point(nodes[i])))
        valid = false;
    }
    if (valid) {
      node_owners[i].insert(owners.begin(), owners.end());
      return i;
    }
  }
  size_t id = nodes.size();
  nodes.push_back(point);
  node_owners.push_back(owners);
  adjacency.emplace_back();
  node_keys[key].push_back(id);
  return id;
}
void GlobalPlanner::Impl::connect(size_t a, size_t b, int owner) {
  if (a == b || adjacency[a].count(b)) return;
  if (distance3(nodes[a], nodes[b]) < 1e-9) return;
  if (singleRegion(nodes[a], nodes[b], map.regions[by_id.at(owner)], p.surface_tolerance)) {
    adjacency[a].insert(b);
    adjacency[b].insert(a);
  }
}
void GlobalPlanner::Impl::connectNearest(const std::vector<size_t>& ids, int owner, size_t count) {
  if (ids.size() < 2) return;
  Cloud points;
  for (auto n : ids) points.push_back(nodes[n]);
  XYIndex index(points);
  std::set<std::pair<size_t, size_t>> pairs;
  for (size_t i = 0; i < points.size(); ++i)
    for (auto j : index.nearest(points[i], count + 1))
      if (j != i) pairs.insert(std::minmax(ids[i], ids[j]));
  for (auto pair : pairs) connect(pair.first, pair.second, owner);
}
Cloud GlobalPlanner::Impl::lineSamples(const Geometry& geometry, double spacing) const {
  Cloud out;
  for (auto& line : geometry.parts(GEOS_LINESTRING)) {
    size_t n = std::max<size_t>(1, std::ceil(line.length() / spacing));
    for (size_t i = 0; i < n; ++i) out.push_back(line.interpolate((i + .5) / n));
  }
  return out;
}
Cloud GlobalPlanner::Impl::overlapSamples(const Geometry& geometry) const {
  Cloud out;
  for (auto& poly : geometry.parts(GEOS_POLYGON)) {
    auto centre = poly.representative();
    out.push_back(centre);
    auto b = poly.bounds();
    double extent = std::max(b[2] - b[0], b[3] - b[1]) + 1;
    for (int axis = 0; axis < 2; ++axis) {
      auto a = centre, c = centre;
      a[axis] -= extent;
      c[axis] += extent;
      auto more = lineSamples(poly.intersection(Geometry::line({a, c})), p.overlap_spacing);
      out.insert(out.end(), more.begin(), more.end());
    }
  }
  Cloud unique;
  std::map<std::array<double, 2>, size_t> seen;
  for (auto q : out) {
    std::array<double, 2> k{std::nearbyint(q[0] * 1e8) / 1e8, std::nearbyint(q[1] * 1e8) / 1e8};
    auto it = seen.find(k);
    if (it == seen.end()) {
      seen[k] = unique.size();
      unique.push_back(q);
    } else
      unique[it->second] = q;
  }
  return unique;
}
void GlobalPlanner::Impl::portals(const Region& left, const Region& right, const Cloud& xy,
                                  const std::string& kind) {
  size_t count = 0;
  for (auto q : xy) {
    double a = planeHeight(left.plane, q), b = planeHeight(right.plane, q);
    if (std::abs(a - b) > p.surface_tolerance) continue;
    q[2] = (a + b) / 2;
    if (!left.motion.covers(Geometry::point(q)) || !right.motion.covers(Geometry::point(q)))
      continue;
    auto node = add(q, {left.id, right.id});
    for (int id : std::set<int>{left.id, right.id}) {
      auto& ids = region_nodes[id];
      std::vector<std::pair<double, size_t>> nearest;
      for (auto n : ids)
        nearest.emplace_back(std::hypot(nodes[n][0] - q[0], nodes[n][1] - q[1]), n);
      auto n = std::min<size_t>(p.neighbors, nearest.size());
      std::partial_sort(nearest.begin(), nearest.begin() + n, nearest.end());
      for (size_t i = 0; i < n; ++i) connect(node, nearest[i].second, id);
      region_portals[id].push_back(node);
    }
    ++count;
  }
  if (count) {
    join_neighbors[left.id].insert(right.id);
    join_neighbors[right.id].insert(left.id);
  }
  Json::Value entry;
  entry["source"] = left.id;
  entry["target"] = right.id;
  entry["kind"] = kind;
  entry["samples"] = Json::UInt64(count);
  report["portals"].append(entry);
}
void GlobalPlanner::Impl::roadmap() {
  // Keep source triangle order within each region without rescanning the mesh.
  std::map<int, std::vector<size_t>> triangles_by_owner;
  for (size_t i = 0; i < map.triangles.size(); ++i)
    triangles_by_owner[map.owners[i]].push_back(i);
  for (auto& r : map.regions) {
    Cloud proposals;
    const auto& triangle_ids = triangles_by_owner[r.id];
    proposals.reserve(4 * triangle_ids.size());
    for (auto i : triangle_ids) {
      const auto& t = map.triangles[i];
      Point c{0, 0, 0};
      for (auto& q : t)
        for (int d = 0; d < 3; ++d) c[d] += q[d];
      for (double& value : c) value /= 3.;
      proposals.push_back(c);
    }
    for (auto i : triangle_ids) {
      const auto& t = map.triangles[i];
      for (int j = 0; j < 3; ++j) proposals.push_back(interpolate3(t[j], t[(j + 2) % 3], .5));
    }
    std::set<std::pair<double, double>> bins;
    std::set<size_t> seen;
    auto& ids = region_nodes[r.id];
    region_portals[r.id];
    for (auto q : proposals) {
      auto key =
          std::make_pair(std::floor(q[0] / p.sample_spacing), std::floor(q[1] / p.sample_spacing));
      if (!bins.insert(key).second) continue;
      if (!r.motion.covers(Geometry::point(q))) continue;
      q[2] = planeHeight(r.plane, q);
      auto n = add(q, {r.id});
      if (seen.insert(n).second) ids.push_back(n);
    }
    connectNearest(ids, r.id, p.neighbors);
  }
  for (auto& join : map.joins) {
    auto status = join["status"].asString();
    int a = join["source"].asInt(), b = join["target"].asInt();
    if (status != "positive_width_near_source") continue;
    auto& left = map.regions[by_id.at(a)];
    auto& right = map.regions[by_id.at(b)];
    if (left.unresolved || right.unresolved) continue;
    auto overlap = left.motion.intersection(right.motion);
    auto kind = join["kind"].asString();
    Cloud xy;
    if (kind == "terrain_seam" || kind == "height_compatible_boundary") {
      Point delta;
      for (int i = 0; i < 3; ++i) delta[i] = left.plane[i] - right.plane[i];
      auto seam = kind == "terrain_seam"
                      ? overlap.intersectionLine(delta)
                      : left.domain.boundary()
                            .intersection(right.domain.buffer(1e-8))
                            .heightCompatible(left.plane, right.plane, p.surface_tolerance);
      bool all = join.get("enumerate_all_finite_geometric_parts", false).asBool();
      auto boundary = join["source_boundary_xy"];
      if (!all && (!boundary.isArray() || boundary.size() != 2))
        throw std::invalid_argument("Source-local join needs boundary XY");
      Point centre =
          all ? Point{0, 0, 0} : Point{boundary[0].asDouble(), boundary[1].asDouble(), 0};
      for (auto& line : seam.parts(GEOS_LINESTRING))
        if (line.length() > 1e-8 && (all || line.distance(Geometry::point(centre)) <= .9)) {
          auto points = lineSamples(line, p.portal_spacing);
          xy.insert(xy.end(), points.begin(), points.end());
        }
    } else
      xy = overlapSamples(overlap.heightCompatible(left.plane, right.plane, p.surface_tolerance));
    portals(left, right, xy, "source_order_interface");
  }
  for (size_t i = 0; i < map.regions.size(); ++i) {
    if (map.regions[i].domain.empty()) continue;
    const auto bounds = map.regions[i].domain.bounds();
    // Motion bounds contain domains. The sorted candidate order preserves the
    // previous pair order, including touching domain boundaries.
    for (auto j : candidates({bounds[0], bounds[1], 0}, {bounds[2], bounds[3], 0})) {
      if (j <= i) continue;
      auto& a = map.regions[i];
      auto& b = map.regions[j];
      if (a.unresolved || b.unresolved ||
          std::hypot(a.plane[0] - b.plane[0], a.plane[1] - b.plane[1]) > .05 ||
          !a.domain.intersects(b.domain))
        continue;
      auto overlap =
          a.domain.intersection(b.domain).heightCompatible(a.plane, b.plane, p.surface_tolerance);
      if (overlap.area() >= 1e-16) portals(a, b, overlapSamples(overlap), "repeated_same_sheet");
    }
  }
  for (auto& entry : region_portals) {
    auto& v = entry.second;
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    connectNearest(v, entry.first, 2 * p.neighbors);
  }
  report["nodes"] = Json::UInt64(nodes.size());
  size_t edges = 0;
  for (auto& row : adjacency) edges += row.size();
  report["directed_edges"] = Json::UInt64(edges);
  report["equal_distance_neighbor_tie_rule"] = "distance_then_source_index";
}
}  // namespace tgs
