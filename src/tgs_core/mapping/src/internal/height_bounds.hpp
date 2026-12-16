#pragma once
#include "tgs/geometry.hpp"
#include <algorithm>
#include <cfloat>
#include <cmath>

namespace tgs {
// An affine height difference reaches its extrema at the corners of the
// overlapping XY boxes. This only rejects a pair: original GEOS overlays and
// heightCompatible() remain responsible for every admitted/ambiguous pair.
inline bool definitelyHeightSeparated(const std::array<double,4>& first,
    const std::array<double,4>& second,const Point& p,const Point& q,double tolerance) {
  const double x0=std::max(first[0],second[0]),y0=std::max(first[1],second[1]);
  const double x1=std::min(first[2],second[2]),y1=std::min(first[3],second[3]);
  if(!(x0<=x1 && y0<=y1))return false; // Preserve the original bbox guard.
  // Use the same rounded coefficient differences as heightCompatible().
  const double a=p[0]-q[0],b=p[1]-q[1],c=p[2]-q[2];
  if(std::abs(a)<=1e-15 && std::abs(b)<=1e-15 && std::abs(c)<=1e-15)return false;
  if(!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(c)||
     !std::isfinite(x0)||!std::isfinite(y0)||!std::isfinite(x1)||!std::isfinite(y1))return false;
  const long double ax0=(long double)a*x0,ax1=(long double)a*x1;
  const long double by0=(long double)b*y0,by1=(long double)b*y1;
  const long double low=std::min(ax0,ax1)+std::min(by0,by1)+c;
  const long double high=std::max(ax0,ax1)+std::max(by0,by1)+c;
  // The extra 1 cm leaves near-threshold geometry to the existing path. The
  // slope-scaled envelope also exceeds the mapper's sub-micrometre repairs.
  const long double margin=.01L+1e-6L*(std::abs(a)+std::abs(b))+
      64*(long double)DBL_EPSILON*(1+std::abs(ax0)+std::abs(ax1)+std::abs(by0)+std::abs(by1)+std::abs((long double)c));
  return low>(long double)tolerance+margin || high<-(long double)tolerance-margin;
}
}
