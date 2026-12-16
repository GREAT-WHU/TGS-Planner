#include "mapping_internal.hpp"
#include <algorithm>
#include <cmath>
namespace tgs {
MappingMask authorizeSurfaceGaps(const MappingMask& closed, const MappingMask& observed,
                                 const MappingMask& expanded, const MappingMask& source,
                                 const MappingMask& drop, const MappingMask& forbidden,
                                 const MappingMask& aligned, double resolution, double maximum_span,
                                 bool physical_plane_supported, Json::Value& report) {
  auto blocked = drop | forbidden;
  MappingMask authorized(observed.width, observed.height);
  MaskComponents gaps(closed - expanded), raw_void(~observed), expanded_void(~expanded);
  report["components"] = Json::Value(Json::arrayValue);
  for (size_t key = 1; key < gaps.members.size(); ++key) {
    const auto& members = gaps.members[key];
    auto first = members.front();
    int raw_key = raw_void.labels[first], expanded_key = expanded_void.labels[first];
    bool crossed = false;
    for (auto i : members) crossed |= source.cells[i];
    Json::Value row;
    row["component"] = Json::UInt64(key);
    row["cells"] = Json::UInt64(members.size());
    row["authorized"] = false;
    row["source_crossed"] = crossed;
    row["original_void_enclosed"] = !raw_void.exterior.count(raw_key);
    auto reject = [&](const char* reason) {
      row["reason"] = reason;
      report["components"].append(row);
    };
    if (!physical_plane_supported) {
      reject("contact_normals_do_not_establish_missing_physical_plane");
      continue;
    }
    if (crossed) {
      reject("source_crossed_keep_existing_authority");
      continue;
    }
    if (expanded_void.exterior.count(expanded_key) ||
        expanded_void.members[expanded_key].size() != members.size()) {
      reject("not_an_entire_enclosed_expanded_void");
      continue;
    }
    MappingMask envelope(observed.width, observed.height);
    if (!raw_void.exterior.count(raw_key)) {
      for (auto i : raw_void.members[raw_key]) envelope.cells[i] = true;
      row["authority"] = "enclosed_same_sheet_missing_component";
    } else {
      bool complete = true;
      for (auto i : members) {
        long x = i % observed.width, y = i / observed.width;
        for (bool vertical : {false, true}) {
          long position = vertical ? y : x, limit = vertical ? observed.height : observed.width,
               lo = position - 1, hi = position + 1;
          auto support = [&](long k) { return vertical ? observed.at(x, k) : observed.at(k, y); };
          while (lo >= 0 && !support(lo)) --lo;
          while (hi < limit && !support(hi)) ++hi;
          if (lo < 0 || hi >= limit || (hi - lo - 1) * resolution > maximum_span + 1e-10) {
            complete = false;
            break;
          }
          for (long k = lo + 1; k < hi; ++k)
            envelope.cells[vertical ? k * observed.width + x : y * observed.width + k] = true;
        }
        if (!complete) break;
      }
      if (!complete) {
        reject("original_two_axis_support_brackets_missing_or_too_wide");
        continue;
      }
      row["authority"] = "enclosed_expanded_void_with_original_two_axis_brackets";
    }
    size_t minx = observed.width, miny = observed.height, maxx = 0, maxy = 0;
    for (size_t i = 0; i < envelope.cells.size(); ++i)
      if (envelope.cells[i]) {
        minx = std::min(minx, i % observed.width);
        maxx = std::max(maxx, i % observed.width);
        miny = std::min(miny, i / observed.width);
        maxy = std::max(maxy, i / observed.width);
      }
    double diameter = std::hypot(maxx - minx + 1, maxy - miny + 1) * resolution;
    row["original_missing_cells"] = Json::UInt64(envelope.count());
    row["original_missing_area_m2"] = envelope.count() * resolution * resolution;
    row["original_missing_diagonal_bound_m"] = diameter;
    if (diameter > maximum_span + 1e-10) {
      reject("original_missing_component_exceeds_shared_span");
      continue;
    }
    auto boundary = envelope.dilated(1, true);
    if (((boundary & observed) - aligned).count()) {
      reject("original_gap_boundary_has_incompatible_contact_normals");
      continue;
    }
    if ((boundary & blocked).count()) {
      reject("wall_or_drop_in_original_gap_or_perimeter");
      continue;
    }
    for (auto i : members) authorized.cells[i] = true;
    row["authorized"] = true;
    row["reason"] = "bounded_surface_gap_inferred";
    report["components"].append(row);
  }
  report["authorized_cells"] = Json::UInt64(authorized.count());
  report["maximum_missing_span_m"] = maximum_span;
  return authorized;
}
}  // namespace tgs
