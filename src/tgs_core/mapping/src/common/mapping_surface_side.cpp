// Source: surface_side_evidence.py; preserve executed support when quarantining
// discovered undersides. Visibility is inferred from registered returns/poses.
#include "tgs/source_mapping.hpp"
#include "spatial.hpp"
#include <algorithm>
#include <cmath>
#include <map>
namespace tgs {
std::vector<Region> reviewDiscoveredSurfaceSides(const std::vector<Region>& regions,
                                                 const Cloud& raw, const Cloud& sensors,
                                                 const WalkSurface& walk, Json::Value& report) {
  XYZIndex tree(raw);
  std::vector<Region> kept;
  struct SideEvidence { Geometry domain; Point plane; };
  std::vector<SideEvidence> underside_evidence;
  std::map<int, std::vector<Geometry>> top_observed_components;
  Json::Value audit(Json::arrayValue);
  size_t removed_count = 0;
  double removed_area = 0;
  for (auto region : regions) {
    if (!region.metadata.get("measured_floor_discovery", false).asBool()) {
      kept.push_back(region);
      continue;
    }
    std::vector<Geometry> cuts;
    for (auto component : region.domain.parts(GEOS_POLYGON)) {
      auto b = component.bounds();
      Cloud samples;
      for (size_t j = 0;; ++j) {
        double y = b[1] + .175 + j * .35;
        if (y >= b[3]) break;
        for (size_t i = 0;; ++i) {
          double x = b[0] + .175 + i * .35;
          if (x >= b[2]) break;
          Point p{x, y, 0};
          if (component.covers(Geometry::point(p)) &&
              component.boundary().distance(Geometry::point(p)) > 0) {
            p[2] = planeHeight(region.plane, p);
            samples.push_back(p);
          }
        }
      }
      if (samples.size() > 80) {
        Cloud selected;
        for (size_t i = 0; i < 80; ++i)
          selected.push_back(samples[size_t(double(i) * (samples.size() - 1) / 79)]);
        samples = std::move(selected);
      }
      Point normal{-region.plane[0], -region.plane[1], 1};
      double nlen = distance3(normal, {0, 0, 0});
      for (auto& v : normal) v /= nlen;
      size_t unsupported = 0, count = 0, top = 0, bottom = 0, top_only = 0, bottom_only = 0;
      for (auto p : samples) {
        auto nearest = tree.nearest(p, 1);
        if (nearest.empty() || distance3(p, raw[nearest[0]]) > .14) {
          ++unsupported;
          continue;
        }
        p = raw[nearest[0]];
        bool votes[2] = {false, false};
        ++count;
        for (int side = 0; side < 2; ++side) {
          std::vector<std::pair<double, size_t>> candidates;
          for (size_t i = 0; i < sensors.size(); ++i) {
            auto s = sensors[i];
            double length = distance3(s, p), incidence = 0;
            for (int k = 0; k < 3; ++k) incidence += (s[k] - p[k]) * normal[k];
            incidence /= std::max(length, 1e-9);
            if ((side == 0 ? incidence : -incidence) >= .35 && length < 12)
              candidates.emplace_back(length, i);
          }
          std::stable_sort(candidates.begin(), candidates.end());
          if (candidates.size() > 12) candidates.resize(12);
          for (auto c : candidates) {
            bool visible = true, has_ray = false;
            for (size_t step = 0;; ++step) {
              double d = .35 + step * .08;
              if (d >= c.first - .25) break;
              has_ray = true;
              auto q = interpolate3(sensors[c.second], p, d / c.first);
              auto n = tree.nearest(q, 1);
              if (!n.empty() && distance3(q, raw[n[0]]) <= .14) {
                visible = false;
                break;
              }
            }
            if (visible && has_ray) {
              votes[side] = true;
              break;
            }
          }
        }
        top += votes[0];
        bottom += votes[1];
        top_only += votes[0] && !votes[1];
        bottom_only += votes[1] && !votes[0];
      }
      std::string status = "insufficient_side_evidence";
      if (count >= 6) {
        if (bottom < 6 || double(bottom) / count < .25)
          status = "no_material_underside_evidence";
        else if (double(top_only) / count > .50)
          status = "predominantly_top_observed";
        else if (double(bottom) / count >= .5 && double(top) / count <= .15)
          status = "underside_observed";
        else
          status = "conflicting_surface_side";
      }
      if (top_only > 0) top_observed_components[region.id].push_back(component);
      Json::Value row;
      row["region_id"] = region.id;
      row["component_area_m2"] = component.area();
      row["component_wkt"] = component.wkt();
      row["fitted_plane"] = pointJson(region.plane);
      row["samples"] = Json::UInt64(count);
      row["unsupported_samples"] = Json::UInt64(unsupported);
      row["above_visible"] = Json::UInt64(top);
      row["below_visible"] = Json::UInt64(bottom);
      row["above_only"] = Json::UInt64(top_only);
      row["below_only"] = Json::UInt64(bottom_only);
      row["status"] = status;
      row["quarantined_area_m2"] = 0.;
      if (status == "underside_observed" || status == "conflicting_surface_side") {
        std::vector<Geometry> protected_parts;
        for (auto& patch : walk.patches)
          if (patch.core && component.intersects(patch.domain))
            protected_parts.push_back(component.intersection(patch.domain)
                                          .heightCompatible(region.plane, patch.plane, .18));
        auto cut = component.difference(Geometry::unite(protected_parts));
        if (!cut.empty()) {
          cuts.push_back(cut);
          row["quarantined_area_m2"] = cut.area();
          row["quarantined_wkt"] = cut.wkt();
          if (top_only == 0 && count >= 6 && double(bottom_only) / count >= .5)
            underside_evidence.push_back({cut.buffer(.45), region.plane});
          removed_area += cut.area();
          ++removed_count;
        }
      }
      audit.append(row);
    }
    if (!cuts.empty()) region.domain = region.domain.difference(Geometry::unite(cuts));
    if (!region.domain.empty()) {
      region.metadata["final_footprint_wkt"] = region.domain.wkt();
      region.metadata["final_area_m2"] = region.domain.area();
      kept.push_back(std::move(region));
    }
  }
  // Freeze directional evidence before propagating it. Fragmentation must not
  // turn the boundary of a measured underside into new support. Propagation is
  // finite, height-compatible and never passes through newly removed fragments.
  double propagated_area = 0;
  std::vector<Region> reviewed;
  for (auto region : kept) {
    std::vector<Geometry> cuts;
    if (region.metadata.get("measured_floor_discovery", false).asBool()) {
      for (const auto& component : region.domain.parts(GEOS_POLYGON)) {
        bool top_observed = false;
        const auto top_evidence = top_observed_components.find(region.id);
        if (top_evidence != top_observed_components.end())
          for (const auto& observed : top_evidence->second) {
            if (component.intersects(observed)) {
              top_observed = true;
              break;
            }
          }
        if (top_observed) continue;
        for (const auto& evidence : underside_evidence) {
          if (std::hypot(region.plane[0]-evidence.plane[0],
                         region.plane[1]-evidence.plane[1]) > .05 ||
              !component.intersects(evidence.domain)) continue;
          auto cut = component.intersection(evidence.domain)
                                  .heightCompatible(region.plane, evidence.plane, .05);
          std::vector<Geometry> protected_parts;
          for (const auto& patch : walk.patches)
            if (patch.core && cut.intersects(patch.domain))
              protected_parts.push_back(cut.intersection(patch.domain)
                                            .heightCompatible(region.plane, patch.plane, .18));
          cut = cut.difference(Geometry::unite(protected_parts));
          if (!cut.empty()) cuts.push_back(cut);
        }
      }
    }
    if (!cuts.empty()) {
      auto cut = Geometry::unite(cuts);
      Json::Value row;
      row["region_id"] = region.id;
      row["fitted_plane"] = pointJson(region.plane);
      row["status"] = "adjacent_same_plane_underside_evidence";
      row["quarantined_wkt"] = cut.wkt();
      row["quarantined_area_m2"] = cut.area();
      row["propagation_radius_m"] = .45;
      audit.append(row);
      propagated_area += cut.area();
      removed_area += cut.area();
      ++removed_count;
      region.domain = region.domain.difference(cut);
    }
    if (!region.domain.empty()) {
      region.motion = region.domain.buffer(1e-8);
      region.metadata["final_footprint_wkt"] = region.domain.wkt();
      region.metadata["final_area_m2"] = region.domain.area();
      reviewed.push_back(std::move(region));
    }
  }
  report["propagated_quarantined_area_m2"] = propagated_area;
  report["propagation_radius_m"] = .45;
  report["propagation_height_tolerance_m"] = .05;
  report["propagation_evidence_frozen"] = true;
  report["components"] = audit;
  report["quarantined_components"] = Json::UInt64(removed_count);
  report["quarantined_area_m2"] = removed_area;
  report["evidence_scope"] =
      "Registered returns and sensor poses; inferred visibility, not per-return rays";
  return reviewed;
}
std::vector<Region> excludeQuarantinedSurfaceSides(const std::vector<Region>& regions,
                                                  const Json::Value& side_review) {
  struct Evidence { Geometry domain; Point plane; };
  std::vector<Evidence> evidence;
  for (const auto& row : side_review["components"]) {
    if (!row.isMember("quarantined_wkt") || row["quarantined_area_m2"].asDouble() <= 0 ||
        row["fitted_plane"].size() != 3) continue;
    evidence.push_back({Geometry::wkt(row["quarantined_wkt"].asString()),
                        jsonPoint(row["fitted_plane"])});
  }
  if (evidence.empty()) return regions;
  std::vector<Region> kept;
  for (auto region : regions) {
    std::vector<Geometry> cuts;
    for (const auto& item : evidence) {
      if (!region.domain.intersects(item.domain)) continue;
      auto cut = region.domain.intersection(item.domain)
                              .heightCompatible(region.plane, item.plane, .05);
      if (!cut.empty()) cuts.push_back(cut);
    }
    if (!cuts.empty()) {
      region.domain = region.domain.difference(Geometry::unite(cuts));
      region.motion = region.domain.buffer(1e-8);
      region.metadata["final_footprint_wkt"] = region.domain.wkt();
      region.metadata["final_area_m2"] = region.domain.area();
    }
    if (!region.domain.empty()) kept.push_back(std::move(region));
  }
  return kept;
}
}  // namespace tgs
