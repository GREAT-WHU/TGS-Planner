#pragma once
#include <cstdint>

namespace unified_surface {
// A complete dyadic leaf cover inside ONE existing source cell. Empty
// SurfaceModel::label_leaves means the original whole-cell labels are used.
// Only mixed boundary parents have entries, grouped in source-cell order.
// XY interval: [cell.x+ix/2^depth, cell.x+(ix+1)/2^depth] * resolution;
// the same convention applies to iy. No new ground exists outside the parent.
// Geometry must interpolate the final post-topology cell corners, including
// their shared boundary IDs; reference_plane remains the label-height frame.
// Parent cell indices must be remapped if topology removes/reorders cells.
struct CellLabelLeaf {
  std::uint64_t cell=0;
  std::uint16_t ix=0,iy=0;
  std::uint8_t depth=0,cost=255;
  std::uint32_t evidence=0;
};
}
