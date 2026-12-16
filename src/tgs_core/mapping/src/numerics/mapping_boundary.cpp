#include "mapping_internal.hpp"
#include "tgs/triangulation.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>
namespace tgs {
namespace {
Cloud reentrantCorners(const Geometry& envelope, double resolution, double minimum_arm) {
  Cloud corners;
  for (auto polygon : envelope.simplify(resolution).parts(GEOS_POLYGON)) {
    auto points = polygon.coordinates();
    if (points.size() > 1 && points.front() == points.back()) points.pop_back();
    size_t n = points.size();
    if (n < 3) continue;
    double signed_area = 0;
    for (size_t i = 0; i < n; ++i)
      signed_area += points[i][0] * points[(i + 1) % n][1] - points[i][1] * points[(i + 1) % n][0];
    if (signed_area < 0) std::reverse(points.begin(), points.end());
    std::vector<bool> inward(n), keep(n);
    std::vector<double> incoming(n), outgoing(n);
    std::vector<size_t> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    for (size_t i = 0; i < n; ++i) {
      auto a = points[(i + n - 1) % n], b = points[i], c = points[(i + 1) % n];
      double dx = b[0] - a[0], dy = b[1] - a[1], ex = c[0] - b[0], ey = c[1] - b[1];
      incoming[i] = std::hypot(dx, dy);
      outgoing[i] = std::hypot(ex, ey);
      double norm = incoming[i] * outgoing[i];
      inward[i] = norm > 1e-12 && dx * ey - dy * ex < -1e-10 * norm;
    }
    keep = inward;
    if (minimum_arm > 0) {
      auto root = [&](size_t i) {
        while (parent[i] != i) {
          parent[i] = parent[parent[i]];
          i = parent[i];
        }
        return i;
      };
      for (size_t i = 0; i < n; ++i)
        if (inward[i] && inward[(i + 1) % n] && outgoing[i] <= 2 * resolution + 1e-9)
          parent[root((i + 1) % n)] = root(i);
      std::map<size_t, std::set<size_t>> groups;
      for (size_t i = 0; i < n; ++i)
        if (inward[i]) groups[root(i)].insert(i);
      keep.assign(n, false);
      for (const auto& entry : groups) {
        const auto& members = entry.second;
        size_t first = n, last = n;
        for (auto i : members) {
          if (first == n && !members.count((i + n - 1) % n)) first = i;
          if (last == n && !members.count((i + 1) % n)) last = i;
        }
        if (first < n && last < n && incoming[first] >= minimum_arm &&
            outgoing[last] >= minimum_arm)
          for (auto i : members) keep[i] = true;
      }
    }
    for (size_t i = 0; i < n; ++i)
      if (keep[i]) corners.push_back(points[i]);
  }
  return corners;
}
}  // namespace
void boundMeasuredExterior(MappingRegion& region, const Cloud& raw, const Cloud& normals,
                           const MappingEvidence& evidence, const MappingParameters& config) {
  if (evidence.support_rows.empty())
    throw std::invalid_argument("Boundary evidence requires support normals");
  double plen =
      std::sqrt(region.plane[0] * region.plane[0] + region.plane[1] * region.plane[1] + 1);
  std::vector<double> alignments;
  std::set<std::array<double, 2>> unique;
  for (auto id : evidence.support_rows) {
    if (id >= raw.size() || id >= normals.size())
      throw std::invalid_argument("Boundary support row out of range");
    auto n = normals[id];
    double len = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (len <= 1e-12) throw std::invalid_argument("Zero measured support normal");
    alignments.push_back(std::abs(-region.plane[0] * n[0] - region.plane[1] * n[1] + n[2]) /
                         (plen * len));
    unique.insert({raw[id][0], raw[id][1]});
  }
  std::sort(alignments.begin(), alignments.end());
  double median =
      .5 * (alignments[alignments.size() / 2] + alignments[(alignments.size() - 1) / 2]);
  double required = 1 / std::sqrt(1 + config.slope_threshold * config.slope_threshold);
  auto& normal_report = region.report["observed_boundary_normal_evidence"];
  normal_report["eligible"] = median >= required;
  normal_report["median_abs_normal_alignment"] = median;
  normal_report["minimum_alignment"] = required;
  normal_report["existing_source_segmentation_grade_tolerance"] = config.slope_threshold;
  normal_report["median_normal_disagreement_degrees"] =
      std::acos(std::max(-1., std::min(1., median))) * 180 / std::acos(-1.);
  normal_report["interpretation"] =
      median >= required ? "physical_plane_boundary"
                         : "contact_normals_do_not_establish_navigation_envelope_boundary";
  normal_report["standing_or_robot_orientation_check"] = false;
  if (median < required || unique.size() < 3) return;
  Cloud points;
  for (auto xy : unique) points.push_back({xy[0], xy[1], 0});
  auto faces = triangulateXY(points);
  if (faces.empty()) throw std::runtime_error("Degenerate measured boundary observations");
  std::vector<std::array<size_t,3>> kept_faces;
  for (auto face : faces) {
    bool good = true;
    for (int k = 0; k < 3; ++k) {
      auto a = points[face[k]], b = points[face[(k + 1) % 3]];
      if (std::hypot(a[0] - b[0], a[1] - b[1]) > 2 * config.grid_resolution + 1e-9) good = false;
    }
    if (good)
      kept_faces.push_back(face);
  }
  auto surface = Geometry::uniteDelaunay(points,kept_faces);
  std::vector<Geometry> shells;
  for (auto polygon : surface.parts(GEOS_POLYGON))
    shells.push_back(Geometry::polygon(polygon.coordinates()));
  auto envelope = Geometry::unite(shells);
  double influence = config.maximum_missing_span / 2 + config.support_dilation;
  auto corners = reentrantCorners(envelope, config.grid_resolution, influence);
  std::vector<Geometry> circles;
  for (auto p : corners) circles.push_back(Geometry::point(p).buffer(influence));
  auto windows = Geometry::unite(circles);
  auto protected_domain = evidence.source.polygon(evidence.origin, config.grid_resolution);
  auto uncertain =
      windows.difference(envelope.buffer(-config.grid_resolution)).difference(protected_domain);
  auto original = region.footprint;
  region.footprint = original.difference(uncertain);
  region.candidate = region.candidate.difference(uncertain);
  auto& report = region.report["local_boundary_refinement"];
  report["mechanism"] = "local_measured_reentrant_exterior_bound";
  report["corners_xy"] = Json::Value(Json::arrayValue);
  for (auto p : corners) {
    Json::Value q(Json::arrayValue);
    q.append(p[0]);
    q.append(p[1]);
    report["corners_xy"].append(q);
  }
  report["inference_window_radius_m"] = influence;
  report["observation_boundary_inset_m"] = config.grid_resolution;
  report["minimum_observed_boundary_arm_m"] = influence;
  report["before_area_m2"] = original.area();
  report["after_area_m2"] = region.footprint.area();
  report["removed_area_m2"] = original.difference(region.footprint).area();
  auto before = original.difference(windows), after = region.footprint.difference(windows);
  report["area_unchanged_outside_windows_m2"] =
      before.difference(after).area() + after.difference(before).area();
  for (auto key : {"fitted_height_changed", "new_support_created",
                   "standing_attitude_or_robot_footprint_gate"})
    report[key] = false;
  report["original_source_cell_authority_retained"] = true;
  report["original_source_protected_area_m2"] = original.intersection(protected_domain).area();
  report["reference_or_request_inputs"] = 0;
  report["limitation"] =
      "Conditioned on observed ground and original source identity; no certificate of invisible "
      "physical ground";
}
}  // namespace tgs
