#pragma once
#include "ordered_bounds_index.hpp"
#include <cfloat>
namespace tgs {
// If a point is within the original distance tolerance of any component,
// it is inside that component's bbox expanded by the same tolerance.
// This only excludes impossible contradictions, before the costly buffer
// membership and exact distance predicates. Ambiguous rows keep both tests.
class GapDistanceBounds {
 using Entry=upstream_bounds_detail::Entry;
 using Rtree=boost::geometry::index::rtree<Entry,boost::geometry::index::quadratic<16>>;
 Rtree index_;bool fallback_=false;
 public:
 GapDistanceBounds(const Geometry& proposal,double radius){
  try{
   std::vector<Entry> entries;const auto boxes=proposal.componentBounds();entries.reserve(boxes.size());
   for(auto b:boxes){
    const double guard=1e-7+64*DBL_EPSILON*(1+std::abs(b[0])+std::abs(b[1])+std::abs(b[2])+std::abs(b[3])+radius);
    b[0]-=radius+guard;b[1]-=radius+guard;b[2]+=radius+guard;b[3]+=radius+guard;
    if(!upstream_bounds_detail::usable(b)){fallback_=true;return;}
    entries.push_back({upstream_bounds_detail::box(b),entries.size()});
   }
   index_=Rtree(entries.begin(),entries.end());
  }catch(const std::runtime_error&){fallback_=true;}
 }
 bool possible(const Point& p)const{
  if(fallback_||!std::isfinite(p[0])||!std::isfinite(p[1]))return true;
  auto predicate=boost::geometry::index::intersects(upstream_bounds_detail::box({p[0],p[1],p[0],p[1]}));
  return index_.qbegin(predicate)!=index_.qend();
 }
};
}
