#pragma once
#include "tgs/global_planner.hpp"
namespace tgs {
// Derived display/localization products; planner precision remains unchanged.
void writeMapAssets(const std::string& directory, const SurfaceMap& map, const Cloud& trajectory,
                    const std::vector<Triangle>& blocked = {});
}
