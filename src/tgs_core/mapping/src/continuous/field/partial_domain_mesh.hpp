#pragma once
#include "surface_types.hpp"
#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace unified_surface { namespace partial_domain {
using XY = std::array<double, 2>;
using XYTriangle = std::array<XY, 3>;

struct ParentDomain {
  std::uint64_t owner = 0;
  // Closed, finite support. The triangles MUST be a conforming, nonoverlapping
  // triangulation (disconnected components/holes are allowed). Either winding
  // is accepted. Arbitrary overlapping triangles are rejected, not unioned.
  // An explicitly present owner with an empty domain removes all its faces.
  std::vector<XYTriangle> triangles;
};

struct ClipStats {
  std::uint64_t input_faces = 0, constrained_faces = 0;
  std::uint64_t completely_kept_faces = 0, removed_faces = 0, partial_faces = 0;
  std::uint64_t split_unconstrained_faces = 0, original_edge_vertices = 0;
  std::uint64_t face_interior_vertices = 0, output_faces = 0;
  double constrained_input_area_xy = 0, constrained_output_area_xy = 0;
  double maximum_output_coordinate_error = 0;
  std::uint64_t rounded_identical_vertices_merged = 0, collapsed_output_polygons = 0;
  std::uint64_t local_internal_seams_removed = 0, local_boundary_loops_used = 0, local_union_fallback_faces = 0;
  std::uint64_t represented_collinear_vertices_removed = 0, represented_zero_area_backtracks_removed = 0;
  // Exact-rational per-fragment rounding identities bound all representation
  // loss, including collapsed sub-ULP fragments and split full neighbors.
  double projected_area_rounding_error = 0;
  double projected_area_rounding_error_bound = 0;
  double collapsed_exact_area_xy = 0;
  double maximum_height_coordinate_error = 0, maximum_height_error_bound = 0;
  std::uint64_t bounded_precision_vertices_merged = 0;
  double maximum_alias_coordinate_displacement = 0, maximum_precision_coordinate_budget = 0;
  double maximum_total_coordinate_error_bound = 0;
};

struct ClipResult {
  TriangleMesh mesh;
  // Every output triangle's original input triangle, including split full
  // neighbors. Costs, owner, reference_xyz/reference_cells, and optional
  // cost_status are copied from this source face without reinterpretation.
  std::vector<std::uint64_t> source_face;
  ClipStats stats;
};

// Only listed owners are clipped. Other faces are copied unchanged unless a
// new point on an ORIGINAL edge requires their boundary to be subdivided.
// Vertex sharing uses original mesh IDs plus exact canonical edge parameters;
// equal XY at different heights/IDs is never a welding identity.
//
// Exact rational predicates/constructions operate on the binary values of the
// input doubles. New heights are barycentric interpolants of the original
// source triangle; all edge points use the same original endpoint IDs.
// Existing complete faces are fast-copied. No GEOS or global polygon union.
//
// Preconditions: finite, conforming height-field input mesh; every triangle's
// owner is its actual parent cell (no merged face crossing several parents).
// Metadata sizes must equal face count; cost_status alone may be empty.
// Each listed domain is validated for positive-area overlap and hanging domain
// vertices. Input mesh itself must already be conforming. Rounded-identical XYZ points are
// normalized only within an original edge or source face, before neighboring
// boundaries are retriangulated. Resulting collapsed loops have exact recorded
// area/rounding bounds. Other unrepresentable cases still reject explicitly.
//
// reference_xyz stays the SOURCE reference record. To enforce a new-centroid
// reference point, the caller must use reference_cells and its original plane;
// the geometry's welded vertices cannot recover that reference plane.
ClipResult clipToParentDomains(const TriangleMesh& input,
                               const std::vector<ParentDomain>& domains);

// Reusable immutable proof object: validate the COMPLETE conforming domain
// once, then clip many meshes against that same domain. This does not accept
// unchecked caller-provided subsets or weaken final saved-domain validation.
class PreparedDomain {
 public:
  explicit PreparedDomain(const std::vector<XYTriangle>& triangles);
 private:
  struct Impl;
  std::shared_ptr<const Impl> implementation_;
  friend ClipResult clipToPreparedDomain(const TriangleMesh&,const PreparedDomain&,std::uint64_t);
};
ClipResult clipToPreparedDomain(const TriangleMesh& input,
                               const PreparedDomain& domain,std::uint64_t owner=0);
}}  // namespace unified_surface::partial_domain
