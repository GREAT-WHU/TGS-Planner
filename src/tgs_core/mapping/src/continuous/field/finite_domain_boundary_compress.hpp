#pragma once
#include "finite_domain_raster.hpp"
#include <string>
namespace tgs { namespace measured_domain {
struct BoundaryCompressionStatistics {
  std::size_t source_faces=0, compressed_faces=0, source_boundary_edges=0;
  std::size_t boundary_loops=0, exterior_rings=0, holes=0;
  std::size_t exact_collinear_vertices_removed=0;
  bool compressed=false, exact_area_equal=false, exact_oriented_boundary_equal=false;
  bool direct_source_boundary=false;
  double source_area_xy=0, compressed_area_xy=0, compression_seconds=0;
  std::string source_exact_area_twice, compressed_exact_area_twice, fallback_reason;
};
struct BoundaryCompressedDomain {
  // GEOMETRY ONLY. The original domain/RAW CSR remains authoritative evidence
  // and is neither modified nor replaced. Lift output with the owning model's
  // independent plane, exactly as with rasterizeFiniteDomain.
  FiniteMeasuredDomain geometry;
  std::vector<std::size_t> face_ids;
  BoundaryCompressionStatistics statistics;
};
// Extracts COMPLETE finite support boundary loops, removes only exactly
// collinear redundant boundary vertices, and triangulates each local polygon
// with all its holes. No global union, tile crop, simplification tolerance,
// convex hull, new ground admission or height fitting is performed.
// Exact binary-rational oriented boundary profiles and area must match before
// compressed=true. Ambiguous touching boundary vertices or any failed proof
// return compressed=false; the compatible wrapper uses the original domain.
BoundaryCompressedDomain compressFiniteDomainBoundary(
    const FiniteMeasuredDomain&, const std::vector<std::size_t>& face_ids);
RasterResult rasterizeFiniteDomainBoundaryCompressed(
    const FiniteMeasuredDomain&, const std::vector<std::size_t>& face_ids,
    double resolution, BoundaryCompressionStatistics* statistics=nullptr);
// Optional independent query verification for supplied diagnostics/tests.
// This never determines admission or crops the represented support domain.
bool boundaryCompressedQueriesAgree(const FiniteMeasuredDomain& original,
    const std::vector<std::size_t>& original_faces,
    const BoundaryCompressedDomain& compressed,
    const std::vector<XY>& queries);

RasterResult rasterizeFiniteDomainBoundaryCellCover(const FiniteMeasuredDomain&,const std::vector<std::size_t>&,double,BoundaryCompressionStatistics* statistics=nullptr);
}} // namespace tgs::measured_domain
