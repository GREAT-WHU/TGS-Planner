#include "global_internal.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace tgs {
namespace {
// Squared Euclidean distance transform, lower envelope of parabolas.
// Padded zero cells guarantee finite exterior distance, matching scipy EDT.
std::vector<double> edt1(const std::vector<double>& f) {
  size_t n = f.size();
  if (!n) return {};
  std::vector<size_t> v(n);
  std::vector<double> z(n + 1), out(n);
  size_t k = 0;
  v[0] = 0;
  z[0] = -std::numeric_limits<double>::infinity();
  z[1] = std::numeric_limits<double>::infinity();
  for (size_t q = 1; q < n; ++q) {
    double s;
    while (true) {
      auto vk = v[k];
      s = ((f[q] + double(q) * q) - (f[vk] + double(vk) * vk)) / (2. * (double(q) - vk));
      if (s > z[k] || k == 0) break;
      --k;
    }
    ++k;
    v[k] = q;
    z[k] = s;
    z[k + 1] = std::numeric_limits<double>::infinity();
  }
  k = 0;
  for (size_t q = 0; q < n; ++q) {
    while (z[k + 1] < double(q)) ++k;
    double d = double(q) - v[k];
    out[q] = d * d + f[v[k]];
  }
  return out;
}
}  // namespace
void GlobalPlanner::Impl::buildRisk() {
  if (p.boundary_weight == 0) return;
  size_t n = map.regions.size();
  std::vector<size_t> parent(n);
  std::iota(parent.begin(), parent.end(), 0);
  std::map<size_t, std::vector<size_t>> members;
  for (size_t i = 0; i < n; ++i) members[i] = {i};
  auto find = [&](size_t i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  for (size_t i = 0; i < n; ++i) {
    if (map.regions[i].domain.empty()) continue;
    const auto bounds = map.regions[i].domain.bounds();
    for (auto j : candidates({bounds[0], bounds[1], 0}, {bounds[2], bounds[3], 0})) {
      if (j <= i) continue;
      auto a = find(i), b = find(j);
      if (a == b) continue;
      auto& left = map.regions[i];
      auto& right = map.regions[j];
      if (std::hypot(left.plane[0] - right.plane[0], left.plane[1] - right.plane[1]) > .06 ||
          !left.domain.intersects(right.domain))
        continue;
      auto overlap = left.domain.intersection(right.domain);
      if (overlap.empty()) continue;
      auto q = overlap.representative();
      if (std::abs(planeHeight(left.plane, q) - planeHeight(right.plane, q)) > .12) continue;
      bool compatible = true;
      for (auto k : members[b]) {
        Point delta;
        for (int d = 0; d < 3; ++d) delta[d] = map.regions[k].plane[d] - map.regions[a].plane[d];
        auto box = map.regions[k].domain.bounds();
        double low = delta[2] + std::min(delta[0] * box[0], delta[0] * box[2]) +
                     std::min(delta[1] * box[1], delta[1] * box[3]);
        double high = delta[2] + std::max(delta[0] * box[0], delta[0] * box[2]) +
                      std::max(delta[1] * box[1], delta[1] * box[3]);
        if (std::max(std::abs(low), std::abs(high)) > .12 + 1e-12) compatible = false;
      }
      if (!compatible) continue;
      parent[b] = a;
      members[a].insert(members[a].end(), members[b].begin(), members[b].end());
      members.erase(b);
    }
  }
  std::vector<std::vector<size_t>> groups;
  std::map<size_t, size_t> group_index;
  for (size_t i = 0; i < n; ++i) {
    auto root = find(i);
    if (!group_index.count(root)) {
      group_index[root] = groups.size();
      groups.emplace_back();
    }
    groups[group_index[root]].push_back(i);
  }
  region_group.resize(n);
  size_t cells_total = 0;
  for (auto& group : groups) {
    Risk field;
    std::vector<Geometry> domains;
    for (auto i : group) {
      domains.push_back(map.regions[i].domain);
      region_group[i] = risk.size();
    }
    bool exact_component_membership = false;
    try {
      field.domain = Geometry::unite(domains);
    } catch (const std::runtime_error&) {
      // Sample the same union by membership in its original components. No
      // buffer or quantization changes a hole, barrier, or planning surface.
      exact_component_membership = true;
    }
    field.bounds = {INFINITY, INFINITY, -INFINITY, -INFINITY};
    for (const auto& domain : domains) {
      if (domain.empty()) continue;
      const auto bounds = domain.bounds();
      field.bounds[0] = std::min(field.bounds[0], bounds[0]);
      field.bounds[1] = std::min(field.bounds[1], bounds[1]);
      field.bounds[2] = std::max(field.bounds[2], bounds[2]);
      field.bounds[3] = std::max(field.bounds[3], bounds[3]);
    }
    if (field.bounds[0] > field.bounds[2]) {
      field.origin = {0, 0, 0};
      field.width = field.height = 2;
      field.distance.assign(4, 0);
      risk.push_back(std::move(field));
      continue;
    }
    auto box = field.bounds;
    double res = .06;
    field.origin = {std::floor(box[0] / res) * res - 2 * res,
                    std::floor(box[1] / res) * res - 2 * res, 0};
    field.width = std::ceil(((box[2] + 2 * res) + res - field.origin[0]) / res);
    field.height = std::ceil(((box[3] + 2 * res) + res - field.origin[1]) / res);
    if (!field.width || !field.height || field.width > field.distance.max_size() / field.height)
      throw std::overflow_error("Boundary distance field dimensions exceed addressable storage");
    cells_total += field.width * field.height;
    field.distance.resize(field.width * field.height);
    double sx = (field.origin[0] + res) - field.origin[0],
           sy = (field.origin[1] + res) - field.origin[1];
    for (size_t y = 0; y < field.height; ++y)
      for (size_t x = 0; x < field.width; ++x) {
        Point q{field.origin[0] + x * sx, field.origin[1] + y * sy, 0};
        const auto point = Geometry::point(q);
        const bool covered = exact_component_membership
            ? std::any_of(domains.begin(), domains.end(), [&](const Geometry& domain) { return domain.covers(point); })
            : field.domain.covers(point);
        field.distance[y * field.width + x] = covered ? 1e20 : 0;
      }
    for (size_t x = 0; x < field.width; ++x) {
      std::vector<double> f(field.height);
      for (size_t y = 0; y < field.height; ++y) f[y] = field.distance[y * field.width + x];
      auto d = edt1(f);
      for (size_t y = 0; y < field.height; ++y) field.distance[y * field.width + x] = d[y];
    }
    for (size_t y = 0; y < field.height; ++y) {
      std::vector<double> f(field.distance.begin() + y * field.width,
                            field.distance.begin() + (y + 1) * field.width);
      auto d = edt1(f);
      for (size_t x = 0; x < field.width; ++x)
        field.distance[y * field.width + x] = std::sqrt(d[x]) * res;
    }
    if (exact_component_membership)
      report["boundary_risk"]["exact_component_fallback_groups"].append(Json::UInt64(risk.size()));
    risk.push_back(std::move(field));
  }
  report["boundary_risk"]["groups"] = Json::UInt64(risk.size());
  report["boundary_risk"]["cells"] = Json::UInt64(cells_total);
  report["boundary_risk"]["weight"] = p.boundary_weight;
  report["boundary_risk"]["scale_m"] = p.boundary_scale;
  report["boundary_risk"]["distance_field_resolution_m"] = .06;
}
double GlobalPlanner::Impl::boundaryDistance(const Point& q) const {
  double distance = 0;
  std::set<size_t> used;
  auto point = Geometry::point(q);
  for (auto i : candidates(q, q)) {
    auto& r = map.regions[i];
    if (std::abs(q[2] - planeHeight(r.plane, q)) > p.surface_tolerance || !r.motion.covers(point))
      continue;
    auto gid = region_group[i];
    if (!used.insert(gid).second) continue;
    auto& field = risk[gid];
    if (!boxOverlaps(field.bounds, q, q)) continue;
    double x = (q[0] - field.origin[0]) / .06, y = (q[1] - field.origin[1]) / .06;
    if (x < 0 || y < 0 || x > field.width - 1 || y > field.height - 1) continue;
    size_t x0 = std::floor(x), y0 = std::floor(y), x1 = std::min(x0 + 1, field.width - 1),
           y1 = std::min(y0 + 1, field.height - 1);
    double fx = x - x0, fy = y - y0;
    auto at = [&](size_t u, size_t v) { return field.distance[v * field.width + u]; };
    double value = (1 - fy) * ((1 - fx) * at(x0, y0) + fx * at(x1, y0)) +
                   fy * ((1 - fx) * at(x0, y1) + fx * at(x1, y1));
    distance = std::max(distance, value);
  }
  return distance;
}
double GlobalPlanner::Impl::cost(const Point& a, const Point& b) const {
  double length = distance3(a, b);
  if (p.boundary_weight == 0) return length;
  double penalty = 0;
  for (double t : {.125, .375, .5, .625, .875}) {
    double v = std::max(0., 1 - boundaryDistance(interpolate3(a, b, t)) / p.boundary_scale);
    penalty += v * v;
  }
  return length * (1 + p.boundary_weight * penalty / 5);
}
}  // namespace tgs
