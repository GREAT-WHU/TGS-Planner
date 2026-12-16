#include "mapping_internal.hpp"
#include "tgs/triangulation.hpp"
#include "spatial.hpp"
#include "surface_evidence.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <cstdlib>
namespace tgs {
Geometry measuredDomain(const Cloud& raw, const Cloud& normals, Point plane,
                        const std::vector<size_t>& rows, double band, double edge_limit,
                        bool planar, Json::Value& report, bool sloped_envelope) {
  StableXYRows unique;
  const double plane_length = std::sqrt(plane[0] * plane[0] + plane[1] * plane[1] + 1);
  for (auto i : rows) {
    if (i >= raw.size() || i >= normals.size())
      throw std::invalid_argument("Support row outside observations");
    auto n = normals[i];
    double norm = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    double alignment =
        std::abs(-n[0] * plane[0] - n[1] * plane[1] + n[2]) / std::max(norm * plane_length, 1e-12);
    if (std::abs(raw[i][2] - planeHeight(plane, raw[i])) <= band &&
        (planar ? alignment >= .985 : std::abs(n[2]) >= (sloped_envelope ? .55 : .85)))
      unique.insert({raw[i][0], raw[i][1]});
  }
  report["measured_points"] = Json::UInt64(unique.size());
  if (unique.size() < 3) {
    report["status"] = "insufficient_observations";
    return {};
  }
  Cloud points;
  for (auto xy : unique) points.push_back({xy[0], xy[1], 0});
  auto faces = triangulateXY(points);
  if (faces.empty()) {
    report["status"] = "degenerate_observations";
    return {};
  }
  // Sloped support envelopes include stair treads whose neighbourhood normals
  // tilt across risers. A long edge is admitted only when BOTH endpoint
  // neighbourhoods have comparable measured spacing. Dense hole boundaries
  // retain the nominal limit, and the finite cap cannot span missing flights.
  std::vector<double> local_edge_limits(points.size(),edge_limit);
  if (sloped_envelope) {
    XYIndex index(points);
    for (size_t i=0;i<points.size();++i) {
      auto neighbours=index.nearest(points[i],5);
      const auto last=neighbours.back();
      const double spacing=std::hypot(points[i][0]-points[last][0],
                                      points[i][1]-points[last][1]);
      local_edge_limits[i]=std::max(edge_limit,std::min(.45,2*spacing));
    }
  }
  size_t adapted_triangles=0;
  std::vector<std::array<size_t,3>> kept_faces;
  for (auto face : faces) {
    bool good = true, extended = false;
    for (int k = 0; k < 3; ++k) {
      auto a = points[face[k]], b = points[face[(k + 1) % 3]];
      const double length=std::hypot(a[0]-b[0],a[1]-b[1]);
      const double limit=std::min(local_edge_limits[face[k]],
                                  local_edge_limits[face[(k+1)%3]]);
      if (length>limit+1e-9) good=false;
      if (length>edge_limit+1e-9) extended=true;
    }
    if (good) {
      kept_faces.push_back(face);
      if (extended) ++adapted_triangles;
    }
  }
  // Cancel common edges from this one Delaunay mesh. The checked boundary
  // path falls back to the complete original polygon union on any mismatch.
  auto domain = Geometry::uniteDelaunay(points,kept_faces);
  if(const char* span=std::getenv("TGS_SMALL_HOLE_SPAN_M"))
    if(!sloped_envelope && std::hypot(plane[0],plane[1])<=.15) {
      const auto before=domain.interiorRings();
      domain=domain.fillBoundedInteriorVoids(std::stod(span));
      report["small_void_completion"]["maximum_span_m"]=std::stod(span);
      report["small_void_completion"]["removed_interior_rings"]=Json::UInt64(before-domain.interiorRings());
      report["small_void_completion"]["exterior_not_extended"]=true;
    }
  report["triangles"] = Json::UInt64(kept_faces.size());
  report["edge_limit_m"] = edge_limit;
  report["density_adapted_triangles"] = Json::UInt64(adapted_triangles);
  report["maximum_local_edge_limit_m"] =
      *std::max_element(local_edge_limits.begin(),local_edge_limits.end());
  report["preserved_interior_voids"] = Json::UInt64(domain.interiorRings());
  return domain;
}
void refineMeasuredSupport(MappingRegion& region, const Cloud& raw, const Cloud& normals,
                           const MappingEvidence& evidence, const MappingParameters& config,
                           bool observation_consistent) {
  bool physical =
      region.report["observed_boundary_normal_evidence"].get("eligible", false).asBool();
  auto& report = region.report["measured_support_refinement"];
  if (observation_consistent && !physical) {
    report["status"] = "retained_admitted_nonphysical_support_envelope";
    report["physical_plane"] = false;
    report["observation_consistent_refinement"] = true;
    report["before_area_m2"] = report["after_area_m2"] = region.footprint.area();
    report["candidate_footprint_reinstated"] = false;
    report["added_support_area_m2"] = 0.;
    report["original_wall_drop_and_occupied_cell_rejection_retained"] = true;
    report["reference_or_query_inputs"] = 0;
    report["limitation"] =
        "Retains conditional mapper authority; does not certify invisible support";
    return;
  }
  const bool sloped_envelope=!physical &&
      std::hypot(region.plane[0],region.plane[1])>=config.slope_threshold;
  double band = physical ? std::min(.05, config.support_height_band) : config.support_height_band;
  auto observed = measuredDomain(raw, normals, region.plane, evidence.support_rows, band,
                                 2 * config.grid_resolution, physical, report, sloped_envelope);
  report["physical_plane"] = physical;
  report["sloped_support_envelope"] = sloped_envelope;
  report["minimum_support_normal_z"] = sloped_envelope ? .55 : .85;
  report["observation_height_band_m"] = band;
  report["reference_or_query_inputs"] = 0;
  report["source_only_completes_observed_bracketed_gaps"] = true;
  if (report.isMember("status")) return;
  auto original = region.footprint;
  auto gains = evidence.selected - evidence.expanded;
  MaskComponents components(gains);
  std::set<int> authorized;
  for (size_t i = 0; i < gains.cells.size(); ++i)
    if (gains.cells[i] && evidence.source.cells[i]) authorized.insert(components.labels[i]);
  MappingMask completion_mask(gains.width, gains.height);
  for (size_t i = 0; i < gains.cells.size(); ++i)
    completion_mask.cells[i] =
        (gains.cells[i] && authorized.count(components.labels[i])) ||
        (observation_consistent && evidence.small_holes.cells[i] && evidence.selected.cells[i]);
  auto completion = completion_mask.polygon(evidence.origin, config.grid_resolution);
  if (observation_consistent) {
    auto retained = evidence.finite_output.intersection(original).difference(
        evidence.selected.polygon(evidence.origin, config.grid_resolution));
    completion = Geometry::unite({completion, retained});
  }
  if (sloped_envelope) completion=completion.intersection(observed);
  report["source_completion_requires_measured_mesh"] = sloped_envelope;
  auto authority = Geometry::unite({observed, completion});
  auto domain = original.intersection(authority);
  if (!domain.empty() && !observation_consistent && !sloped_envelope)
    domain = Geometry::unite(
                 {domain.buffer(-.03, 16, GEOSBUF_JOIN_MITRE), completion.intersection(original)})
                 .intersection(original);
  region.footprint = domain;
  region.candidate = region.candidate.intersection(authority);
  report["before_area_m2"] = original.area();
  report["after_area_m2"] = domain.area();
  report["authorized_missing_components"] = Json::UInt64(authorized.size());
  report["observation_consistent_refinement"] = observation_consistent;
  report["admitted_completion_area_m2"] = completion.intersection(original).area();
  report["candidate_footprint_reinstated"] = false;
  report["exterior_uncertainty_m"] = observation_consistent || sloped_envelope ? 0. : .03;
}
}  // namespace tgs
