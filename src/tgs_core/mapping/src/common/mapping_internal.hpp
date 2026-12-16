#pragma once
#include "tgs/mapping.hpp"
#include "tgs/global_planner.hpp"
#include "mapping_grid.hpp"
#include <functional>
namespace tgs {
struct MappingRegion {
  int id;
  Cloud source;
  Point plane;
  Geometry footprint, candidate;
  Json::Value report;
};
struct MappingEvidence {
  Point origin;
  double resolution;
  Geometry finite_output;
  std::vector<size_t> support_rows;
  MappingMask observed, expanded, closed, obstacle, structural, source, lower, drop,
      unsupported_boundary, unsupported_closing, small_holes, identity, surviving, selected;
};
bool fitTerrainRegion(const Cloud& raw, const Cloud& normals, const Cloud& segment, int identifier,
                      const MappingParameters& parameters, MappingRegion& region,
                      MappingEvidence* diagnostics = nullptr,
                      const Point* stationary_anchor = nullptr);
void boundMeasuredExterior(MappingRegion& region, const Cloud& raw, const Cloud& normals,
                           const MappingEvidence& evidence, const MappingParameters& config);
Geometry measuredDomain(const Cloud& raw, const Cloud& normals, Point plane,
                        const std::vector<size_t>& rows, double band, double edge_limit,
                        bool planar, Json::Value& report, bool sloped_envelope = false);
void refineMeasuredSupport(MappingRegion& region, const Cloud& raw, const Cloud& normals,
                           const MappingEvidence& evidence, const MappingParameters& config,
                           bool observation_consistent = false);
MappingMask authorizeSurfaceGaps(const MappingMask& closed, const MappingMask& observed,
                                 const MappingMask& expanded, const MappingMask& source,
                                 const MappingMask& drop, const MappingMask& forbidden,
                                 const MappingMask& aligned, double resolution, double maximum_span,
                                 bool physical_plane_supported, Json::Value& report);
Geometry measuredSeamProtection(const MappingRegion& region, const Cloud& raw, const Cloud& normals,
                                const MappingEvidence& evidence, const MappingParameters& config,
                                Json::Value& report);
Json::Value assembleSourceRegions(std::vector<MappingRegion>& regions,
                                  const std::map<int, Geometry>& protected_domains);
Cloud terminalSourceSlice(const Cloud& path, bool end);
Json::Value restoreTerminalPlatforms(
    const Cloud& ground_path, size_t segment_count, std::vector<MappingRegion>& regions,
    const MappingParameters& config,
    const std::function<bool(const Cloud&, const Point&, MappingRegion&)>& fit);
}  // namespace tgs
