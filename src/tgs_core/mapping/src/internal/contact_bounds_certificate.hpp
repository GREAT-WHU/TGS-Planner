#pragma once
#include "height_bounds.hpp"
#include <cfloat>

namespace tgs { namespace cost_v8_detail {
// Envelope of the ORIGINAL round buffer, including fixed precision and outward
// floating rounding. Failure to represent a finite envelope disables the proof.
inline bool conservativeContactBounds(const Geometry& domain,double distance,std::array<double,4>& out) {
  if(domain.empty() || !std::isfinite(distance) || distance<0)return false;
  const auto b=domain.bounds();
  for(double v:b)if(!std::isfinite(v))return false;
  if(b[0]>b[2] || b[1]>b[3])return false;
  const double scale=domain.precisionScale();
  if(!std::isfinite(scale) || scale<0)return false;
  const long double grid=scale==0?0:1/(long double)scale;
  const long double magnitude=1+std::abs((long double)b[0])+std::abs((long double)b[1])+
    std::abs((long double)b[2])+std::abs((long double)b[3])+distance;
  const long double expansion=(long double)distance+2*grid+1e-6L+256*(long double)DBL_EPSILON*magnitude;
  for(int axis=0;axis<2;++axis) {
    const long double low=(long double)b[axis]-expansion,high=(long double)b[axis+2]+expansion;
    if(!std::isfinite(low)||!std::isfinite(high)||low<-(long double)DBL_MAX||high>(long double)DBL_MAX)return false;
    out[axis]=std::nextafter((double)low,-INFINITY);out[axis+2]=std::nextafter((double)high,INFINITY);
    if(!std::isfinite(out[axis]) || !std::isfinite(out[axis+2]))return false;
  }
  return true;
}
}} // namespace tgs::cost_v8_detail
