#pragma once
#include "finite_measured_domain.hpp"
#include "partial_domain_mesh.hpp"
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tgs { namespace measured_domain {
struct RasterCell {
  std::int64_t x = 0, y = 0;
  double area = 0;
  bool full = false;
  // Only partial cells own triangle ranges. Full cells represent the whole
  // closed lattice square; no interior triangulation is materialized here.
  std::size_t triangle_offset = 0, triangle_count = 0;
};
struct RasterStats {
  std::size_t source_faces = 0, true_boundary_edges = 0;
  std::size_t boundary_candidate_cells = 0, exact_clipped_cells = 0;
  std::size_t empty_boundary_cells = 0, full_interior_cells = 0;
  std::size_t full_boundary_cells = 0, partial_cells = 0;
  double source_area = 0, raster_area = 0;
};
struct RasterResult {
  std::vector<RasterCell> cells;  // deterministic (y,x) order
  std::vector<unified_surface::partial_domain::XYTriangle> partial_triangles;
  RasterStats stats;
};

// Rasterize the COMPLETE supplied finite component. face_ids selects existing
// domain.faces, never a local tile crop. It must be a nonoverlapping conforming
// XY triangulation with shared domain vertex IDs (holes/components permitted).
// Multiple overlapping plane/model domains must be reconciled by the caller.
//
// The grid is the strictly increasing representable lattice g(k)=double(k)*r.
// Closed boundary cells retain every positive-area domain intersection. A
// boundary cell is never admitted/rejected by its center. True boundary edges
// come from face incidence; internal Delaunay edges are not raster boundaries.
// Scanline parity fills only cells untouched by the real boundary. Only true
// boundary candidates use the exact rational partial-domain clipper. No GEOS,
// Qhull, per-cell RAW search, occupied-center domain approximation, point/grid
// count cap, area cap, or cropped model extent is used.
//
// Representability/allocation failures throw; sub-ULP positive geometry follows
// the partial clipper's explicit conversion-failure contract. Unused original
// vertices in the finite domain do not contribute coverage.
RasterResult rasterizeFiniteDomain(const FiniteMeasuredDomain& domain,
                                   const std::vector<std::size_t>& face_ids,
                                   double resolution);

// Finite COVER at the declared computation resolution. Every marked boundary
// cell meets a true measured boundary. Every output point is therefore at most
// sqrt(2)*resolution from the original domain. This mode intentionally fills
// subcell cracks and is not the exact subcell-domain API above.
RasterResult rasterizeFiniteDomainCellCover(const FiniteMeasuredDomain&,const std::vector<std::size_t>&,double);
}}  // namespace tgs::measured_domain
