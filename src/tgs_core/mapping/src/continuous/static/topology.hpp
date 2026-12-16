#pragma once
#include "surface_types.hpp"
#include <cstdint>

namespace unified_surface {
struct TopologyStats {
  std::uint64_t input_cells=0,output_cells=0,exact_duplicate_cells_merged=0;
  std::uint64_t smooth_candidates=0,smooth_links=0,step_links=0;
  std::uint64_t rejected_corner_quadrant_collision=0,rejected_corner_height_spread=0;
  std::uint64_t rejected_edge_shape=0,rejected_step_evidence=0;
  std::uint64_t post_step_candidates=0,post_step_over_max=0;
  std::uint64_t geometric_duplicate_triangles=0;
  std::uint64_t vertices=0,sheets=0;
  double maximum_corner_shift=0,maximum_step_endpoint_gap=0;
  double seconds=0;
};

// Input authority: cells.{x,y,z[4],cost,evidence,confidence}, in SW,SE,NW,NE
// order. The caller handles near-height mode fusion before this function.
// Exact identical-geometry cells are fused here (blocked wins). No other cell
// or XY support is removed. Replaces vertices, links, and each cell's sheet,
// vertex and z; original links/vertex identities are deliberately ignored.
//
// Smooth edges are mutual one-to-one local matches. Joining their TWO corner
// pairs is transactional. Each corner component may contain at most one cell
// in each of its four angular quadrants, and is connected only through accepted
// whole edges. This prevents multiple fans, cross-mode corner welding, and
// shared point contacts, independently of a global chart/sheet identifier.
//
// Ordinary smooth support needs no GroundSupport/TrajectorySupport gate. Step
// links need ground evidence on both sides OR trajectory evidence on both,
// exactly as v11, and are reconstructed from final saved corner heights.
// Step endpoints are never welded because of the step link.
TopologyStats rebuildTopology(SurfaceModel& model);
// Original walk XY distinguishes a moving finite core strip from a pose cap.
// Only ranks already-admissible contacts involving unsupported execution;
// does not authorize new candidates, change height gates, or use pose Z.
TopologyStats rebuildTopology(SurfaceModel& model,const std::vector<Point>& original_walk);
} // namespace unified_surface
