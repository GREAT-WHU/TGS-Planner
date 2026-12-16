#pragma once
#include <cstdint>
#include <vector>
namespace trajectory_surface {
struct FieldCellXY {std::int64_t x=0,y=0;};
// A finite gap needs original same-model support on two opposite sides.
// Newly inferred cells never become brackets for further completion.
std::vector<FieldCellXY> bracketedSameSurfaceGaps(const std::vector<FieldCellXY>&,double resolution,double maximum_span);
}
