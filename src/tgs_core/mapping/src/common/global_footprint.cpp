#include "global_internal.hpp"
#include <algorithm>
#include <cmath>

namespace tgs {
bool GlobalPlanner::Impl::localSupportCovers(const Point& anchor, const Geometry& footprint,
                                           double tolerance) const {
  const auto bounds = footprint.bounds();
  const auto selected = candidates({bounds[0], bounds[1], 0}, {bounds[2], bounds[3], 0});
  const auto centre = Geometry::point(anchor);
  std::vector<Geometry> pieces;
  std::vector<Point> planes;
  std::vector<size_t> reachable;
  std::vector<bool> admitted;
  for (auto id : selected) {
    const auto& region = map.regions[id];
    const bool at_anchor = std::abs(planeHeight(region.plane, anchor) - anchor[2]) <= tolerance &&
                           region.motion.covers(centre);
    if (at_anchor && region.motion.covers(footprint)) return true;
    // Split disconnected local components before propagation. A remote bridge
    // elsewhere in the same region must not authorize a neighbouring layer.
    for (auto part : region.motion.intersection(footprint).parts(GEOS_POLYGON)) {
      const bool seed = at_anchor && part.covers(centre);
      if (seed) reachable.push_back(pieces.size());
      pieces.push_back(std::move(part));
      planes.push_back(region.plane);
      admitted.push_back(seed);
    }
  }
  if (reachable.empty()) return false;
  for (size_t cursor = 0; cursor < reachable.size(); ++cursor) {
    const auto current = reachable[cursor];
    for (size_t next = 0; next < pieces.size(); ++next) {
      if (admitted[next] || !pieces[current].intersects(pieces[next])) continue;
      const auto contact = pieces[current].intersection(pieces[next])
                               .heightCompatible(planes[current], planes[next], p.contact_tolerance);
      if (contact.empty()) continue;
      admitted[next] = true;
      reachable.push_back(next);
    }
  }
  std::vector<Geometry> supported;
  for (auto id : reachable) supported.push_back(pieces[id]);
  // Clipping and reuniting identical arcs can leave zero-area roundoff seams.
  return Geometry::unite(supported).buffer(1e-9).covers(footprint);
}

bool GlobalPlanner::Impl::footprintSupported(const Point& a, const Point& b, double tolerance) const {
  const double radius = p.radius + p.obstacle_margin;
  if (!p.full_footprint_support || radius == 0) return true;
  const double length = std::hypot(b[0] - a[0], b[1] - a[1]);
  // GEOS buffers use inscribed arcs. Circumscription includes the entire disk.
  const double outer_radius = radius / std::cos(std::acos(-1.) / 64.);
  if (length < 1e-10) {
    const bool cacheable = a == b && tolerance == p.surface_tolerance;
    const auto found = footprint_pose_cache.find(a);
    if (cacheable && found != footprint_pose_cache.end()) return found->second;
    const auto footprint = Geometry::point(a).buffer(outer_radius, 16);
    const bool covered = localSupportCovers(a, footprint, tolerance) &&
                         (a == b || localSupportCovers(b, footprint, tolerance));
    if (cacheable) footprint_pose_cache.emplace(a, covered);
    return covered;
  }
  const auto complete_sweep = Geometry::line({a, b}).buffer(outer_radius, 16);
  for (auto id : candidates(a, b)) {
    const auto& region = map.regions[id];
    // One compatible chart containing the entire sweep is already a complete
    // certificate, so it needs no repeated local clipping along the segment.
    if (singleRegion(a, b, region, tolerance) && region.motion.covers(complete_sweep)) return true;
  }
  // Every subsegment uses a complete swept footprint, including its end caps.
  // Partitioning keeps the supporting branch local and imposes no map-size cap.
  const size_t count = std::max<size_t>(1, std::ceil(length / .10));
  for (size_t i = 0; i < count; ++i) {
    const auto first = interpolate3(a, b, double(i) / count);
    const auto last = interpolate3(a, b, double(i + 1) / count);
    const auto footprint = Geometry::line({first, last}).buffer(outer_radius, 16);
    if (!localSupportCovers(interpolate3(first, last, .5), footprint, tolerance)) return false;
  }
  return true;
}
}  // namespace tgs
