#pragma once
#include "observed_models.hpp"
#include "tgs/walk_surface.hpp"
namespace trajectory_surface {
struct RetainedMeasuredPiece {tgs::Point plane; tgs::Geometry domain; std::size_t model,component;};
std::vector<RetainedMeasuredPiece> retainFrozenMeasuredComponents(const tgs::observed_models::Catalog&,const tgs::WalkSurface&,const tgs::Cloud&,const tgs::Cloud&,Json::Value&);
}
