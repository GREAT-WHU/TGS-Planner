#pragma once
#include "surface_types.hpp"

namespace unified_surface {
struct MeshStats {
  std::uint64_t input_cells=0,unique_cells=0,duplicate_cells=0;
  std::uint64_t input_vertices=0,output_vertices=0,output_triangles=0;
  std::uint64_t leaf_blocks=0,merged_blocks=0,merged_cells=0,feature_cells=0;
  std::uint64_t rejected_cost=0,rejected_topology=0,rejected_height=0;
  std::uint64_t maximum_block_side=1;
  double maximum_height_error_bound=0,seconds=0;
};
// Only complete, topologically continuous, constant-cost rectangles may merge.
// Authoritative input vertex IDs are the sole sharing identity. No missing cell
// or new vertex is synthesized. Owners identify a representative source cell.
TriangleMesh buildMesh(const SurfaceModel& model);
TriangleMesh buildMesh(const SurfaceModel& model,MeshStats* stats);
// Sparse dyadic label boundaries are stitched by original corner/edge IDs.
TriangleMesh buildLabelledMesh(const SurfaceModel& model,MeshStats* stats);
} // namespace unified_surface
