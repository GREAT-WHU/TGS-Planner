#pragma once
#include "tgs/core.hpp"
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
namespace trajectory_surface {
struct PlaneCellHeights {double centre=0;std::array<double,4> corners{};};
inline PlaneCellHeights planeCellHeights(const tgs::Point&p,std::int64_t x,std::int64_t y,double r){
 PlaneCellHeights h;h.centre=(p[0]*(x+.5)*r+p[1]*(y+.5)*r)+p[2];
 for(int k=0;k<4;++k)h.corners[k]=(p[0]*(x+(k&1))*r+p[1]*(y+(k>>1))*r)+p[2];return h;
}
// Complete measured-height envelope of ONE local carrying branch. A newly
// selected upper plane never refreshes this envelope into a moving anchor.
struct MeasuredBranchSpan {
 bool valid=false;double centre_low=0,centre_high=0,selected_height=0;
 std::array<double,4> low{},high{};
 bool canInclude(const PlaneCellHeights&h,double centre_limit,double corner_limit)const{
  if(!valid)return true;
  if(std::max(centre_high,h.centre)-std::min(centre_low,h.centre)>centre_limit)return false;
  for(int k=0;k<4;++k)if(std::max(high[k],h.corners[k])-std::min(low[k],h.corners[k])>corner_limit)return false;
  return true;
 }
 // True only when the actual admitted candidate becomes the carrying plane.
 bool include(const PlaneCellHeights&h){
  if(!std::isfinite(h.centre))throw std::invalid_argument("Nonfinite measured branch height");
  for(double z:h.corners)if(!std::isfinite(z))throw std::invalid_argument("Nonfinite measured branch corner");
  if(!valid){valid=true;centre_low=centre_high=selected_height=h.centre;low=high=h.corners;return true;}
  centre_low=std::min(centre_low,h.centre);centre_high=std::max(centre_high,h.centre);
  for(int k=0;k<4;++k){low[k]=std::min(low[k],h.corners[k]);high[k]=std::max(high[k],h.corners[k]);}
  if(h.centre>selected_height){selected_height=h.centre;return true;}return false;
 }
 double maximumCornerSpan()const{double out=0;for(int k=0;k<4;++k)out=std::max(out,high[k]-low[k]);return out;}
};
}
