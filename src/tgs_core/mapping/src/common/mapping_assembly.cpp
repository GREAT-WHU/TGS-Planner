#include "mapping_internal.hpp"
#include "tgs/seam_partition.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tgs {
namespace {
Point difference(Point a, Point b) {
  for (int k = 0; k < 3; ++k) a[k] -= b[k];
  return a;
}
Point average(const Cloud& points) {
  Point p{};
  for (auto q : points)
    for (int k = 0; k < 3; ++k) p[k] += q[k] / points.size();
  return p;
}
double longestLine(const Geometry& g) {
  double length = 0;
  for (auto line : g.parts(GEOS_LINESTRING)) length = std::max(length, line.length());
  return length;
}
bool adjacent(const MappingRegion& a, const MappingRegion& b) {
  int first = a.report.get("source_parent_segment_id", a.id).asInt();
  int last = b.report.get("source_parent_segment_id", b.id).asInt();
  return b.id == a.id + 1 && (last - first == 0 || last - first == 1);
}
Geometry protectMeasured(const Geometry& original, const Geometry& clipped,
                         const Geometry& protected_domain, Json::Value& report) {
  auto retained = protected_domain.intersection(original);
  auto result = Geometry::unite({clipped, retained});
  double added = result.difference(original).area();
  if (added > 1e-10 * std::max(1., original.area()))
    throw std::runtime_error("Measured-cell protection introduced new ground");
  report["protected_area_m2"] = retained.area();
  report["restored_area_m2"] = result.difference(clipped).area();
  report["added_support_beyond_original_domain_m2"] = added;
  report["holes_walls_and_drop_rejection_preserved"] = true;
  report["join_authorization_changed"] = false;
  return result;
}
}  // namespace

Geometry measuredSeamProtection(const MappingRegion& region, const Cloud& raw, const Cloud& normals,
                                const MappingEvidence& evidence, const MappingParameters& config,
                                Json::Value& report) {
  MappingMask mask(evidence.observed.width, evidence.observed.height);
  double threshold = 1 / std::sqrt(1 + config.slope_threshold * config.slope_threshold);
  Point normal{-region.plane[0], -region.plane[1], 1};
  double norm = std::sqrt(normal[0] * normal[0] + normal[1] * normal[1] + 1);
  size_t matched = 0;
  for (auto i : evidence.support_rows) {
    const auto p = raw.at(i), n = normals.at(i);
    double length = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (length <= 1e-12) throw std::invalid_argument("Measured normal cannot be zero");
    if (std::abs(n[0] * normal[0] + n[1] * normal[1] + n[2]) / (length * norm) < threshold ||
        std::abs(p[2] - planeHeight(region.plane, p)) > .05)
      continue;
    long x = std::floor((p[0] - evidence.origin[0]) / evidence.resolution);
    long y = std::floor((p[1] - evidence.origin[1]) / evidence.resolution);
    if (x < 0 || y < 0 || size_t(x) >= mask.width || size_t(y) >= mask.height)
      throw std::runtime_error("Measured support cell outside its recorded grid");
    mask.cells[y * mask.width + x] = true;
    ++matched;
  }
  report["measured_rows"] = Json::UInt64(evidence.support_rows.size());
  report["aligned_and_height_matched_rows"] = Json::UInt64(matched);
  report["measured_cells"] = Json::UInt64(mask.count());
  report["height_tolerance_m"] = .05;
  report["grade_tolerance"] = config.slope_threshold;
  report["support_dilation_cells"] = 0;
  report["body_pose_or_attitude_gate"] = false;
  report["reference_or_request_inputs"] = 0;
  return mask.polygon(evidence.origin, evidence.resolution).intersection(region.footprint);
}

// Ordered assembly over already fitted regions. Failed parent intervals remain
// explicit gaps. This function neither discovers new floor nor creates joins.
Json::Value assembleSourceRegions(std::vector<MappingRegion>& regions,
                                  const std::map<int, Geometry>& protected_domains) {
  for (size_t iteration = 0; iteration < regions.size(); ++iteration) {
    bool changed = false;
    for (size_t i = 1; i < regions.size(); ++i) {
      auto& left = regions[i - 1];
      auto& right = regions[i];
      if (!adjacent(left, right)) continue;
      auto boundary = Geometry::point(interpolate3(left.source.back(), right.source.front(), .5));
      for (int direction = 0; direction < 2; ++direction) {
        auto& known = direction ? right : left;
        auto& target = direction ? left : right;
        for (const auto& piece : target.candidate.parts(GEOS_POLYGON)) {
          if (piece.empty() || target.footprint.covers(piece)) continue;
          auto overlap = known.footprint.intersection(piece);
          if (overlap.empty()) continue;
          auto delta = difference(known.plane, target.plane);
          auto seam = overlap.intersectionLine(delta);
          bool admitted =
              std::hypot(delta[0], delta[1]) >= .15
                  ? longestLine(seam) > .10 && seam.distance(boundary) < .9
                  : overlap.heightCompatible(known.plane, target.plane, .10).area() > .03;
          if (admitted) {
            target.footprint = Geometry::unite({target.footprint, piece});
            changed = true;
          }
        }
      }
    }
    if (!changed) break;
  }
  std::map<int, Geometry> uncut;
  for (auto& r : regions) uncut.emplace(r.id, r.footprint);
  std::vector<SeamClip> clips;
  for (size_t i = 1; i < regions.size(); ++i) {
    auto& left = regions[i - 1];
    auto& right = regions[i];
    if (!adjacent(left, right)) continue;
    auto overlap = uncut.at(left.id).intersection(uncut.at(right.id));
    if (overlap.empty()) continue;
    auto delta = difference(left.plane, right.plane);
    auto seam = overlap.intersectionLine(delta);
    auto boundary = Geometry::point(interpolate3(left.source.back(), right.source.front(), .5));
    if (std::hypot(delta[0], delta[1]) < .15 || longestLine(seam) <= .10 ||
        seam.distance(boundary) >= .9)
      continue;
    auto keep = [&](const MappingRegion& r, const MappingRegion& other) {
      auto d = difference(r.plane, other.plane);
      auto anchor = average(r.source);
      double sign = planeHeight(d, anchor) < 0 ? -1 : 1;
      for (auto& value : d) value *= -sign;
      return d;
    };
    clips.push_back({left.id, right.id, delta, overlap, keep(left, right), keep(right, left)});
  }
  auto partition = partitionIncidentSeams(uncut, clips);
  for (auto& r : regions) {
    auto found = protected_domains.find(r.id);
    r.footprint =
        found == protected_domains.end()
            ? partition.domains.at(r.id)
            : protectMeasured(uncut.at(r.id), partition.domains.at(r.id), found->second,
                              partition.evidence[r.id]["measured_physical_plane_protection"]);
    r.report["source_order_clipping"] = partition.evidence[r.id];
  }
  Json::Value connections(Json::arrayValue);
  for (size_t i = 1; i < regions.size(); ++i) {
    auto& left = regions[i - 1];
    auto& right = regions[i];
    if (!adjacent(left, right)) continue;
    Json::Value row;
    row["source"] = left.id;
    row["target"] = right.id;
    row["measured_on_final_domains"] = true;
    if (partition.evidence[left.id]["status"].asString() ==
            "coincident_opposite_clip_sides_unresolved" ||
        partition.evidence[right.id]["status"].asString() ==
            "coincident_opposite_clip_sides_unresolved") {
      row["status"] = "unresolved_domain_ownership";
      connections.append(row);
      continue;
    }
    auto overlap = left.footprint.intersection(right.footprint);
    auto numerical = left.footprint.buffer(1e-8).intersection(right.footprint.buffer(1e-8));
    if (numerical.empty()) {
      row["status"] = "missing_footprint_overlap";
      connections.append(row);
      continue;
    }
    auto delta = difference(left.plane, right.plane);
    auto seam = numerical.intersectionLine(delta);
    auto boundary = Geometry::point(interpolate3(left.source.back(), right.source.front(), .5));
    double width = longestLine(seam);
    if (std::hypot(delta[0], delta[1]) >= .15 && width > .10 && seam.distance(boundary) < .9) {
      row["status"] = "shared_plane_intersection";
      row["seam_width_m"] = width;
      row["seam_wkt"] = seam.wkt();
      row["height_jump_m"] = 0.;
    } else {
      double area = overlap.heightCompatible(left.plane, right.plane, .10).area();
      row["status"] = area > .03 ? "height_compatible_overlap" : "incompatible_height";
      row["compatible_overlap_area_m2"] = area;
    }
    connections.append(row);
  }
  for (auto& r : regions) {
    r.report["final_footprint_wkt"] = r.footprint.wkt();
    r.report["final_area_m2"] = r.footprint.area();
  }
  return connections;
}
}  // namespace tgs
