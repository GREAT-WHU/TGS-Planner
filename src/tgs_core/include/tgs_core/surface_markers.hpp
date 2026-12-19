#pragma once

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "tgs_core/surface.hpp"

namespace tgs_core {

// RViz and RViz2 use the same marker fields but different message and time types.
template <typename MarkerArray, typename Stamp>
MarkerArray MakeSurfaceMarkers(const Surface& surface, const std::string& frame,
                               const Stamp& stamp, double contour_step) {
  MarkerArray result;
  using Marker = typename decltype(result.markers)::value_type;
  auto make_marker = [&](int id, const char* ns, int type) {
    Marker m;
    m.header.frame_id = frame;
    m.header.stamp = stamp;
    m.ns = ns;
    m.id = id;
    m.type = type;
    m.action = Marker::ADD;
    m.pose.orientation.w = 1.0;
    if (type == Marker::TRIANGLE_LIST) {
      m.scale.x = m.scale.y = m.scale.z = 1.0;
    } else {
      m.scale.x = 0.015;
    }
    return m;
  };

  auto traversable = make_marker(0, "tgs_traversable", Marker::TRIANGLE_LIST);
  // Smooth sky-azure (#35A7E8) matching the standalone viewer and RoveViz.
  traversable.color.r = 53.0f / 255.0f;
  traversable.color.g = 167.0f / 255.0f;
  traversable.color.b = 232.0f / 255.0f;
  traversable.color.a = 1.0f;

  auto blocked = make_marker(1, "tgs_blocked", Marker::TRIANGLE_LIST);
  // High-contrast coral-red (#F25B55) for blocked cells.
  blocked.color.r = 242.0f / 255.0f;
  blocked.color.g = 91.0f / 255.0f;
  blocked.color.b = 85.0f / 255.0f;
  blocked.color.a = 0.90f;

  auto contours = make_marker(2, "tgs_contours", Marker::LINE_LIST);
  contours.color.r = 0.95f;
  contours.color.g = 0.98f;
  contours.color.b = 1.0f;
  contours.color.a = 0.55f;

  auto add_point = [](Marker& marker, const Eigen::Vector3d& v, double offset = 0.0) {
    auto& p = marker.points.emplace_back();
    p.x = v.x();
    p.y = v.y();
    p.z = v.z() + offset;
  };

  const bool draw_contours = std::isfinite(contour_step) && contour_step > 0.0;
  const double step = std::max(0.05, contour_step);
  for (const auto& face : surface.faces) {
    const auto& v0 = surface.vertices[face.vertices[0]];
    const auto& v1 = surface.vertices[face.vertices[1]];
    const auto& v2 = surface.vertices[face.vertices[2]];
    auto& mesh = face.IsTraversable() ? traversable : blocked;
    add_point(mesh, v0);
    add_point(mesh, v1);
    add_point(mesh, v2);
    if (!draw_contours || !face.IsTraversable()) continue;

    // Intersect the triangle with horizontal planes at half-step offsets.
    const double z_min = std::min({v0.z(), v1.z(), v2.z()});
    const double z_max = std::max({v0.z(), v1.z(), v2.z()});
    if (z_max - z_min <= 1e-4) continue;
    const int k0 = static_cast<int>(std::ceil((z_min - 0.5 * step) / step));
    const int k1 = static_cast<int>(std::floor((z_max - 0.5 * step) / step));
    const Eigen::Vector3d* vertices[] = {&v0, &v1, &v2};
    for (int k = k0; k <= k1; ++k) {
      const double level = (k + 0.5) * step;
      std::vector<Eigen::Vector3d> hits;
      for (int e = 0; e < 3; ++e) {
        const auto& a = *vertices[e];
        const auto& b = *vertices[(e + 1) % 3];
        if (std::abs(b.z() - a.z()) <= 1e-9) continue;
        const double u = (level - a.z()) / (b.z() - a.z());
        if (u >= 0.0 && u <= 1.0) hits.push_back(a + u * (b - a));
      }
      if (hits.size() >= 2 && (hits[0] - hits[1]).norm() > 1e-4) {
        add_point(contours, hits[0], 0.012);
        add_point(contours, hits[1], 0.012);
      }
    }
  }

  if (!traversable.points.empty()) {
    // Explicit vertex colors avoid face lighting on ramps and stair treads.
    traversable.colors.assign(traversable.points.size(), traversable.color);
    result.markers.push_back(std::move(traversable));
  }
  if (!blocked.points.empty()) {
    // Explicit vertex colors keep blocked cells evenly lit in RViz too.
    blocked.colors.assign(blocked.points.size(), blocked.color);
    result.markers.push_back(std::move(blocked));
  }
  if (!contours.points.empty()) result.markers.push_back(std::move(contours));
  return result;
}

}  // namespace tgs_core
