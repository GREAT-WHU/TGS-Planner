#include "deferred_mesh.hpp"
#include "prepared_observations.hpp"
#include "mapping_internal.hpp"
#include "tgs/source_mapping.hpp"
#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <limits>
#include <memory>
#include <thread>
#include <iostream>

namespace tgs {
RegionalReconstruction reconstructMeasuredSourcePrepared(const Cloud& raw, const Cloud& normals,
                                                 const Cloud& ground_path,
                                                 const MappingParameters& config,PreparedObservationContext* prepared) {
  auto begin = std::chrono::steady_clock::now();
  config.validate();
  if (raw.empty() || raw.size() != normals.size() || ground_path.size() < 2)
    throw std::invalid_argument("Finite aligned observations and original trajectory required");
  if(prepared)prepared->requirePair(raw,normals);
  auto segments = segmentTraversal(ground_path, config);
  std::vector<MappingRegion> regions;
  auto fit = [&](const Cloud& source, int identifier, const Point* anchor, MappingRegion& region) {
    MappingEvidence evidence;
    if (!fitTerrainRegionPrepared(raw, normals, source, identifier, config, region, &evidence, anchor, prepared))
      return false;
    boundMeasuredExterior(region, raw, normals, evidence, config);
    refineMeasuredSupport(region, raw, normals, evidence, config, false);
    auto mask = measuredSeamProtection(region, raw, normals, evidence, config,
                                       region.report["measured_seam_protection"]);
    // Carry evidence with its region through terminal insertion and ID normalization.
    region.report["internal_protected_domain_wkt"] = mask.wkt();
    return true;
  };
  // Serial remains the default and takes exactly the original fitting path.
  size_t source_workers = 1;
  if (const char* text = std::getenv("TGS_UPSTREAM_WORKERS")) {
    char* end = nullptr;
    errno = 0;
    auto requested = std::strtoull(text, &end, 10);
    if (errno || end == text || *end || *text == '-' || requested == 0 ||
        requested > std::numeric_limits<size_t>::max())
      throw std::invalid_argument("TGS_UPSTREAM_WORKERS must be a positive worker count");
    source_workers = static_cast<size_t>(requested);
  }
  source_workers = std::min(source_workers, std::max(size_t(1), segments.size()));
  if (source_workers == 1) {
    for (size_t i = 0; i < segments.size(); ++i) {
      MappingRegion region;
      if (fit(segments[i], i, nullptr, region)) regions.push_back(std::move(region));
    }
  } else {
    // No Geometry is created in a main-thread result slot. Each worker owns all
    // its GEOS objects and serializes both MappingRegion Geometry fields before
    // publication; the main thread reconstructs them in its own GEOS context.
    struct EncodedRegion {
      int id;
      Cloud source;
      Point plane;
      std::string footprint_wkb, candidate_wkb;
      double footprint_precision, candidate_precision;
      Json::Value report;
    };
    std::vector<std::unique_ptr<EncodedRegion>> fitted(segments.size());
    std::vector<std::exception_ptr> failures(segments.size());
    std::atomic<size_t> next{0};
    auto worker = [&]() {
      for (;;) {
        const size_t i = next.fetch_add(1, std::memory_order_relaxed);
        if (i >= segments.size()) break;
        try {
          MappingRegion region;
          if (!fit(segments[i], i, nullptr, region)) continue;
          std::unique_ptr<EncodedRegion> encoded(new EncodedRegion);
          encoded->id = region.id;
          encoded->source = std::move(region.source);
          encoded->plane = region.plane;
          encoded->footprint_wkb = region.footprint.wkb();
          encoded->candidate_wkb = region.candidate.wkb();
          encoded->footprint_precision = region.footprint.precisionScale();
          encoded->candidate_precision = region.candidate.precisionScale();
          encoded->report = std::move(region.report);
          fitted[i] = std::move(encoded);
        } catch (...) {
          failures[i] = std::current_exception();
        }
      }
    };
    std::vector<std::thread> workers;
    workers.reserve(source_workers);
    try {
      for (size_t i = 0; i < source_workers; ++i) workers.emplace_back(worker);
    } catch (...) {
      for (auto& thread : workers) thread.join();
      throw;
    }
    for (auto& thread : workers) thread.join();
    // Exception and region order follow the original segment order regardless
    // of the dynamic worker schedule. Terminal restoration remains serial.
    for (const auto& failure : failures)
      if (failure) std::rethrow_exception(failure);
    for (auto& encoded : fitted) {
      if (!encoded) continue;
      MappingRegion region;
      region.id = encoded->id;
      region.source = std::move(encoded->source);
      region.plane = encoded->plane;
      region.footprint = Geometry::wkbWithPrecisionScale(
          encoded->footprint_wkb, encoded->footprint_precision);
      region.candidate = Geometry::wkbWithPrecisionScale(
          encoded->candidate_wkb, encoded->candidate_precision);
      region.report = std::move(encoded->report);
      regions.push_back(std::move(region));
    }
  }
  auto terminal = restoreTerminalPlatforms(
      ground_path, segments.size(), regions, config,
      [&](const Cloud& source, const Point& anchor, MappingRegion& region) {
        return fit(source, -1, &anchor, region);
      });
  std::map<int, Geometry> protected_domains;
  for (auto& r : regions) {
    protected_domains.emplace(r.id,
                              Geometry::wkt(r.report["internal_protected_domain_wkt"].asString()));
    r.report.removeMember("internal_protected_domain_wkt");
  }
  auto connections = assembleSourceRegions(regions, protected_domains);
  RegionalReconstruction result;
  result.surface.raw = raw;
  auto& report = result.report;
  report["terminal_platform_discovery"] = terminal;
  report["connections"] = connections;
  report["region_reports"] = Json::Value(Json::arrayValue);
  report["numeric_triangulation_repairs"] = Json::Value(Json::arrayValue);
  for (auto& r : regions) {
    if (!deferIntermediateMesh()) {
    Geometry mesh;
    try {
      mesh = r.footprint.triangulate();
    } catch (const std::runtime_error& error) {
      auto fixed = r.footprint.precision(1e-7);
      double delta = r.footprint.difference(fixed).area() + fixed.difference(r.footprint).area();
      if (delta > std::max(1e-7, r.footprint.area() * 1e-7)) throw;
      mesh = fixed.triangulate();
      Json::Value repair;
      repair["id"] = r.id;
      repair["error"] = error.what();
      repair["precision_grid_m"] = 1e-7;
      repair["symmetric_difference_area_m2"] = delta;
      report["numeric_triangulation_repairs"].append(repair);
    }
    for (auto face : mesh.parts(GEOS_POLYGON)) {
      auto points = face.coordinates();
      if (points.size() != 4) throw std::runtime_error("Unexpected constrained triangulation face");
      Triangle triangle;
      for (int k = 0; k < 3; ++k) {
        triangle[k] = points[k];
        triangle[k][2] = planeHeight(r.plane, points[k]);
      }
      result.surface.triangles.push_back(triangle);
      result.surface.owners.push_back(r.id);
    }
    }
    Region surface;
    surface.id = r.id;
    surface.plane = r.plane;
    surface.domain = r.footprint;
    surface.motion = r.footprint.buffer(1e-8);
    surface.metadata = r.report;
    surface.unresolved = r.report["source_order_clipping"]["status"].asString() ==
                         "coincident_opposite_clip_sides_unresolved";
    result.surface.regions.push_back(std::move(surface));
    report["region_reports"].append(r.report);
  }
  if(prepared)report["prepared_observations"]=prepared->diagnostics();
  else report["prepared_observations"]["enabled"]=false;
  report["input_points"] = Json::UInt64(raw.size());
  report["source_poses"] = Json::UInt64(ground_path.size());
  report["automatically_discovered_segments"] = Json::UInt64(segments.size());
  report["fitted_regions"] = Json::UInt64(regions.size());
  report["regional_triangles"] = Json::UInt64(result.surface.triangles.size());
  report["accepted_map"] = false;
  report["planning_runs"] = 0;
  report["historical_mesh_inputs"] = 0;
  report["annotation_inputs"] = 0;
  report["manual_stair_intervals"] = 0;
  report["stage"] = "measured_source_reconstruction";
  report["build_seconds"] =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
  return result;
}
RegionalReconstruction reconstructMeasuredSource(const Cloud& raw,const Cloud& normals,
    const Cloud& path,const MappingParameters& config){
  std::unique_ptr<PreparedObservationContext> prepared;
  const auto setting=std::getenv("TGS_PREPARED_OBSERVATIONS");
  if(!setting||std::string(setting)!="0")prepared.reset(new PreparedObservationContext(raw,normals));
  return reconstructMeasuredSourcePrepared(raw,normals,path,config,prepared.get());
}
}  // namespace tgs
