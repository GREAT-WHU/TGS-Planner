#pragma once
#include "surface_cost_bridge.hpp"
#include <jsoncpp/json/json.h>
namespace unified_surface {
Json::Value prepareLegacyCostMesh(SurfaceModel&,const LegacyCostHandle&);
Json::Value classifyLegacyCostMesh(SurfaceModel&,TriangleMesh&,const LegacyCostHandle&);
}
