#pragma once
#include "tgs/walk_surface.hpp"
namespace tgs { namespace keyframe_authority {
struct Result {WalkSurface geometry;Cloud authority;};
Result construct(const Cloud&,const Cloud&,const Cloud&,const Cloud&,const Cloud&,const WalkParameters&);
}}
