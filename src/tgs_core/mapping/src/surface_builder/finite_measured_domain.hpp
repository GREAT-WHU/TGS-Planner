#pragma once
#include "tgs/core.hpp"
#include <array>
#include <cstddef>
#include <vector>

namespace tgs { namespace measured_domain {

using Face = std::array<std::size_t, 3>;
using XY = std::array<double, 2>;
using Bounds = std::array<double, 4>;  // xmin, ymin, xmax, ymax

struct BuildStatistics {
  std::size_t input_rows = 0;
  std::size_t compatible_rows = 0;
  std::size_t unique_vertices = 0;
  std::size_t delaunay_faces = 0;
  std::size_t rejected_edge_faces = 0;
};

// A continuous finite support domain, without GEOS polygons or a global union.
// vertices_xy are the exact stable-unique measured XYs, in lexicographic order.
// Their z is zero for the pinned triangulation contract. faces retain that
// triangulator's face order and winding. Lift with surfaceVertex() when needed.
struct FiniteMeasuredDomain {
  Point plane{{0., 0., 0.}};  // z = a*x + b*y + c
  Cloud vertices_xy;
  std::vector<Face> faces;
  std::vector<Bounds> face_bounds;
  std::vector<double> density_scale;  // empty in fixed-edge mode

  // Vertex i owns support_rows[support_offsets[i]..support_offsets[i+1]).
  // All compatible RAW row identities are retained, including equal-XY returns;
  // order within a vertex is the supplied local-row order. The first is the
  // original observation selected by the old stable XY unique operation.
  // Repeated row IDs supplied by a caller remain repeated observations here.
  std::vector<std::size_t> support_offsets{0};
  std::vector<std::size_t> support_rows;
  BuildStatistics statistics;

  Point surfaceVertex(std::size_t vertex) const;
  bool faceContainsXY(std::size_t face, const XY& query) const;
};

// local_rows MUST come from an existing spatial/height candidate index. This
// function only inspects those rows, never scans raw to find candidates.
// Original admission, unchanged:
//   |raw.z - ((a*raw.x + b*raw.y) + c)| <= .065 and |normal.z| >= .8;
//   stable-unique XY; density mode requires 9 vertices and uses the 9th XY
//   neighbor (including self); every edge is <=
//   min(.65, max(.24, 1.6*min(scale[a],scale[b]))) + 1e-9.
// density=false is the old >=3-vertex, .30m-edge branch.
// No point sampling, grid occupancy, footprint test, obstacle classification,
// polygon union, cross-plane merging, or inferred-support propagation occurs.
FiniteMeasuredDomain buildFiniteMeasuredDomain(
    const Cloud& raw, const Cloud& normals, const std::vector<std::size_t>& local_rows,
    const Point& plane, bool density = true);

// Closed, nondegenerate XY triangle containment. No cell-center approximation
// or tolerance-expanded support is implied. Long-double orientation reduces
// cancellation; the represented vertices remain the original doubles.
bool closedTriangleContainsXY(const Point& a, const Point& b, const Point& c,
                              const XY& query);

}}  // namespace tgs::measured_domain
