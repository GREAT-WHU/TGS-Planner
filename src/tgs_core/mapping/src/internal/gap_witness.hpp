#pragma once
#include "spatial.hpp"
#include "tgs/global_planner.hpp"
#include <cfloat>
#include <cmath>
namespace tgs {
// A negative result is a proof that the original interior-observation count
// must be zero. Positive/uncertain results always execute the original path.
// No new admission rule, point-count requirement or geometry is introduced.
inline bool mayHaveGapInterior(const Geometry& proposal,const Point& plane,
    const Cloud& raw,const Cloud& normals,const XYIndex& index,bool& certified){
 certified=false;try{if(proposal.empty())return true;const auto b=proposal.bounds();
 for(double v:b)if(!std::isfinite(v))return true;
 if(b[0]>b[2]||b[1]>b[3])return true;
 Point centre{.5*b[0]+.5*b[2],.5*b[1]+.5*b[3],0};
 const double dx=std::max(centre[0]-b[0],b[2]-centre[0]),dy=std::max(centre[1]-b[1],b[3]-centre[1]);
 const double base=std::hypot(dx,dy);
 const double guard=8e-6+512*DBL_EPSILON*(1+std::abs(b[0])+std::abs(b[1])+std::abs(b[2])+std::abs(b[3])+base);
 double radius=base+guard;if(!std::isfinite(radius))return true;
 for(int i=0;i<16;++i)radius=std::nextafter(radius,INFINITY);
 if(!std::isfinite(radius))return true;
  const bool exists=index.radiusAtLeastWhere(centre,radius,1,[&](size_t row){const auto& p=raw[row];
   const double delta=p[2]-planeHeight(plane,p);
   return std::abs(delta)<=.065&&std::abs(normals[row][2])>=.85&&proposal.coversXY(p);
  });certified=true;return exists;
 }catch(const std::runtime_error&){return true;}
}
} // namespace tgs
