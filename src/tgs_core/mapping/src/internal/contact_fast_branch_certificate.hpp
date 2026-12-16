#pragma once
#include "tgs/geometry.hpp"
#include <algorithm>
#include <cfloat>
#include <cmath>

namespace tgs { namespace cost_v10_detail {
enum class HalfPlaneBranch { Unknown, Keep, Empty };
enum class EmptyProof { None, FirstHalfPlane, SecondAfterFirstKeep };

// Certify only the EXISTING halfPlane early-return branches. The supplied box
// must enclose the actual geometry. No clipping/intersection is approximated.
inline HalfPlaneBranch originalHalfPlaneBranch(const std::array<double,4>& box,
                                               double a,double b,double c) {
  if(!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(c))return HalfPlaneBranch::Unknown;
  for(double v:box)if(!std::isfinite(v))return HalfPlaneBranch::Unknown;
  if(!(box[0]<=box[2] && box[1]<=box[3]))return HalfPlaneBranch::Unknown;
  if(a==0 && b==0)return c<=0?HalfPlaneBranch::Keep:HalfPlaneBranch::Empty;
  const long double x=std::max(std::abs((long double)box[0]),std::abs((long double)box[2]));
  const long double y=std::max(std::abs((long double)box[1]),std::abs((long double)box[3]));
  const long double scale=std::abs((long double)a)*x+std::abs((long double)b)*y+std::abs((long double)c)+1;
  // Also rule out overflow of the original double products/sums/error formula.
  if(!std::isfinite(scale)||scale>(long double)DBL_MAX/64)return HalfPlaneBranch::Unknown;
  const long double low=(long double)a*(a>=0?box[0]:box[2])+
                        (long double)b*(b>=0?box[1]:box[3])+c;
  const long double high=(long double)a*(a>=0?box[2]:box[0])+
                         (long double)b*(b>=0?box[3]:box[1])+c;
  // Original error is 16*DBL_EPSILON*S_actual. 128*eps*S_superset covers that
  // rounded error plus both original double extrema evaluations and this LD
  // interval evaluation. The +1 term also dominates subnormal absolute errors.
  const long double margin=128*(long double)DBL_EPSILON*scale;
  if(high < -margin)return HalfPlaneBranch::Keep;
  if(low > margin)return HalfPlaneBranch::Empty;
  return HalfPlaneBranch::Unknown;
}

inline EmptyProof contactHeightFastEmpty(const std::array<double,4>& first,
    const std::array<double,4>& second,const Point& p,const Point& q,double tolerance) {
  const double a=p[0]-q[0],b=p[1]-q[1],c=p[2]-q[2];
  if(!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(c)||!std::isfinite(tolerance))return EmptyProof::None;
  for(double v:first)if(!std::isfinite(v))return EmptyProof::None;
  for(double v:second)if(!std::isfinite(v))return EmptyProof::None;
  // This is BEFORE either halfPlane in the original heightCompatible method.
  if(std::abs(a)<=1e-15 && std::abs(b)<=1e-15 && std::abs(c)<=1e-15)return EmptyProof::None;
  const std::array<double,4> box{{std::max(first[0],second[0]),std::max(first[1],second[1]),
                                 std::min(first[2],second[2]),std::min(first[3],second[3])}};
  const double c1=c-tolerance,c2=-c-tolerance;
  const auto first_branch=originalHalfPlaneBranch(box,a,b,c1);
  if(first_branch==HalfPlaneBranch::Empty)return EmptyProof::FirstHalfPlane;
  // No inference is made after an ambiguous clipping branch. A KEEP returns
  // *this literally, so the second call sees the original unchanged bounds.
  if(first_branch==HalfPlaneBranch::Keep &&
     originalHalfPlaneBranch(box,-a,-b,c2)==HalfPlaneBranch::Empty)
    return EmptyProof::SecondAfterFirstKeep;
  return EmptyProof::None;
}
}} // namespace tgs::cost_v10_detail
