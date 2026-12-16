#pragma once
#include "tgs/core.hpp"
namespace tgs {
// The ordered XY inputs and pinned Qhull options are part of the interpolation
// contract. This function neither reorders nor samples observations.
std::vector<std::array<size_t, 3>> triangulateXY(const Cloud& points);
}  // namespace tgs
