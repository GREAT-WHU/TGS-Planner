#include "deferred_mesh.hpp"
#include "tgs/source_mapping.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace tgs {
Json::Value discoverSurfaceContacts(const std::vector<Region>& regions) {
  if (deferIntermediateMesh()) return Json::Value(Json::arrayValue);
  struct Bounds {
    std::array<double, 4> xy;
    size_t index;
  };
  std::vector<Bounds> bounds;
  for (size_t i = 0; i < regions.size(); ++i)
    if (!regions[i].domain.empty()) bounds.push_back({regions[i].domain.bounds(), i});
  std::sort(bounds.begin(), bounds.end(), [](const Bounds& a, const Bounds& b) {
    return std::tie(a.xy[0], a.index) < std::tie(b.xy[0], b.index);
  });
  std::vector<std::pair<size_t, size_t>> pairs;
  for (size_t a = 0; a < bounds.size(); ++a)
    for (size_t b = a + 1; b < bounds.size(); ++b) {
      const auto& x = bounds[a];
      const auto& y = bounds[b];
      if (y.xy[0] > x.xy[2] + 2e-8) break;
      if (x.xy[1] > y.xy[3] + 2e-8 || y.xy[1] > x.xy[3] + 2e-8) continue;
      pairs.push_back(std::minmax(x.index, y.index));
    }
  std::sort(pairs.begin(), pairs.end());
  std::map<size_t, Geometry> buffers;
  auto buffered = [&](size_t i) -> const Geometry& {
    auto found = buffers.find(i);
    if (found == buffers.end()) found = buffers.emplace(i, regions[i].domain.buffer(1e-8)).first;
    return found->second;
  };
  Json::Value joins(Json::arrayValue);
  for (auto pair : pairs) {
    const auto& a = regions[pair.first];
    const auto& b = regions[pair.second];
    // Match the source component index: only actual finite intersections
    // become candidates; numerical buffering never bridges a geometric gap.
    if (!a.domain.intersects(b.domain)) continue;
    Point d;
    for (int k = 0; k < 3; ++k) d[k] = a.plane[k] - b.plane[k];
    double slope = std::hypot(d[0], d[1]);
    bool parallel = slope < 1e-10;
    if (parallel && std::abs(d[2]) > 1e-4) continue;
    if (!parallel) {
      if (slope < 1e-8) continue;
      auto first = a.domain.bounds(), last = b.domain.bounds();
      double lower = d[2], upper = d[2], extent = 0;
      bool separated = false;
      for (int k = 0; k < 2; ++k) {
        double lo = std::max(first[k], last[k]) - 2e-8;
        double hi = std::min(first[k + 2], last[k + 2]) + 2e-8;
        separated |= lo > hi;
        extent = std::max(extent, std::max(std::abs(lo), std::abs(hi)));
        lower += std::min(lo * d[k], hi * d[k]);
        upper += std::max(lo * d[k], hi * d[k]);
      }
      double guard = 1e-10 + 256 * std::numeric_limits<double>::epsilon() *
                                 (1 + extent * (std::abs(d[0]) + std::abs(d[1])) + std::abs(d[2]));
      if (separated || lower > guard || upper < -guard) continue;
    }
    auto overlap = buffered(pair.first).intersection(buffered(pair.second));
    if (overlap.empty()) continue;
    if (!parallel) overlap = overlap.intersectionLine(d);
    if (overlap.empty()) continue;
    double area = overlap.area();
    if (area < 1e-8 && overlap.length() < .03) continue;
    auto point = overlap.representative();
    Json::Value join;
    join["source"] = a.id;
    join["target"] = b.id;
    join["kind"] = area > 1e-8 ? "repeated_same_sheet" : "terrain_seam";
    join["status"] = "positive_width_near_source";
    join["source_boundary_xy"] = Json::Value(Json::arrayValue);
    join["source_boundary_xy"].append(point[0]);
    join["source_boundary_xy"].append(point[1]);
    join["enumerate_all_finite_geometric_parts"] = true;
    join["actual_surface_contact"] = true;
    join["finite_height_band_connection"] = false;
    joins.append(join);
  }
  return joins;
}
}  // namespace tgs
