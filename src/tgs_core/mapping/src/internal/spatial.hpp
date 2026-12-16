#pragma once
#include "tgs/core.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <limits>
#include <queue>
#include <stdexcept>

namespace tgs {
// Exact XY KD queries; caller owns stable point storage for this index's lifetime.
template <int Dimensions>
class PointIndex {
 public:
  explicit PointIndex(const Cloud& p) : points_(&p) {
    ids_.resize(p.size());
    std::iota(ids_.begin(), ids_.end(), 0);
    build(0, ids_.size(), 0);
  }
  std::vector<size_t> nearest(const Point& p, size_t count) const {
    std::priority_queue<std::pair<double, size_t>> heap;
    query(0, ids_.size(), 0, p, std::min(count, ids_.size()), heap);
    std::vector<size_t> out(heap.size());
    for (size_t i = out.size(); i > 0; --i) {
      out[i - 1] = heap.top().second;
      heap.pop();
    }
    return out;
  }
  // Scalar equivalent of nearest(p, 1)[0], with the same squared-distance /
  // row-id tie ordering and recursive visitation, but no heap/output vectors.
  size_t nearestOne(const Point& p) const {
    if (ids_.empty()) throw std::invalid_argument("Nearest point requires a nonempty index");
    std::pair<double, size_t> best;
    bool found = false;
    queryOne(0, ids_.size(), 0, p, best, found);
    return best.second;
  }
  // Same nearest row and distance/row-id tie ordering as nearest(p,1), when
  // that row passes the caller's original sqrt(squared_distance) gate.
  // A conservative squared bound limits search without capping observations.
  size_t nearestWithin(const Point& p,double maximum_distance) const {
    if(!std::isfinite(maximum_distance) || maximum_distance<0)
      throw std::invalid_argument("Invalid nearest-distance bound");
    double bound=maximum_distance*maximum_distance;
    for(int k=0;k<16;++k)bound=std::nextafter(bound,INFINITY);
    std::pair<double,size_t> best{bound,size_t(-1)};
    queryBounded(0,ids_.size(),0,p,best);
    return best.second!=size_t(-1) && std::sqrt(best.first)<=maximum_distance
               ? best.second : size_t(-1);
  }
  std::vector<size_t> radius(const Point& p, double radius) const {
    std::vector<size_t> out;
    ball(0, ids_.size(), 0, p, radius * radius, out);
    return out;
  }
  // Original radius predicate and traversal, stopping only after the Boolean
  // cardinality requested by a consumer is already known.
  bool radiusAtLeast(const Point& p, double radius, size_t required) const {
    size_t count=0;
    return required==0 || ballAtLeast(0,ids_.size(),0,p,radius*radius,required,count);
  }
  template<class Predicate>
  bool radiusAtLeastWhere(const Point& p,double radius,size_t required,Predicate accept) const {
    size_t count=0;
    return required==0 || ballAtLeastWhere(0,ids_.size(),0,p,radius*radius,required,count,accept);
  }
  // Exact closed axis-aligned range query. The bounds and comparisons are in
  // the original coordinate representation; no distances or quantisation are
  // used. Results contain every matching row identity once, in tree order.
  std::vector<size_t> box(const Point& minimum, const Point& maximum) const {
    for (int k = 0; k < Dimensions; ++k)
      if (!(minimum[k] <= maximum[k])) throw std::invalid_argument("Invalid index box");
    std::vector<size_t> out;
    range(0, ids_.size(), 0, minimum, maximum, out);
    return out;
  }

 private:
  const Cloud* points_;
  std::vector<size_t> ids_;
  void build(size_t lo, size_t hi, int axis) {
    if (lo >= hi) return;
    auto m = (lo + hi) / 2;
    std::nth_element(ids_.begin() + lo, ids_.begin() + m, ids_.begin() + hi,
                     [&](size_t a, size_t b) {
                       return (*points_)[a][axis] != (*points_)[b][axis]
                                  ? (*points_)[a][axis] < (*points_)[b][axis]
                                  : a < b;
                     });
    build(lo, m, (axis + 1) % Dimensions);
    build(m + 1, hi, (axis + 1) % Dimensions);
  }
  void query(size_t lo, size_t hi, int axis, const Point& p, size_t count,
             std::priority_queue<std::pair<double, size_t>>& h) const {
    if (lo >= hi || count == 0) return;
    auto m = (lo + hi) / 2;
    auto id = ids_[m];
    auto q = (*points_)[id];
    double d = 0;
    for (int k = 0; k < Dimensions; ++k) d += (p[k] - q[k]) * (p[k] - q[k]);
    auto entry = std::make_pair(d, id);
    if (h.size() < count)
      h.push(entry);
    else if (entry < h.top()) {
      h.pop();
      h.push(entry);
    }
    double delta = p[axis] - q[axis];
    if (delta < 0) {
      query(lo, m, (axis + 1) % Dimensions, p, count, h);
      if (h.size() < count || delta * delta <= h.top().first)
        query(m + 1, hi, (axis + 1) % Dimensions, p, count, h);
    } else {
      query(m + 1, hi, (axis + 1) % Dimensions, p, count, h);
      if (h.size() < count || delta * delta <= h.top().first)
        query(lo, m, (axis + 1) % Dimensions, p, count, h);
    }
  }
  void queryOne(size_t lo, size_t hi, int axis, const Point& p,
                std::pair<double, size_t>& best, bool& found) const {
    if (lo >= hi) return;
    const auto m = (lo + hi) / 2;
    const auto id = ids_[m];
    const auto q = (*points_)[id];
    double d = 0;
    for (int k = 0; k < Dimensions; ++k) d += (p[k] - q[k]) * (p[k] - q[k]);
    const auto entry = std::make_pair(d, id);
    if (!found || entry < best) { best = entry; found = true; }
    const double delta = p[axis] - q[axis];
    if (delta < 0) {
      queryOne(lo, m, (axis + 1) % Dimensions, p, best, found);
      if (!found || delta * delta <= best.first)
        queryOne(m + 1, hi, (axis + 1) % Dimensions, p, best, found);
    } else {
      queryOne(m + 1, hi, (axis + 1) % Dimensions, p, best, found);
      if (!found || delta * delta <= best.first)
        queryOne(lo, m, (axis + 1) % Dimensions, p, best, found);
    }
  }
  void queryBounded(size_t lo,size_t hi,int axis,const Point& p,
                    std::pair<double,size_t>& best) const {
    if(lo>=hi)return;
    const auto middle=(lo+hi)/2;const auto id=ids_[middle];const auto& q=(*points_)[id];
    double squared=0;for(int k=0;k<Dimensions;++k)squared+=(p[k]-q[k])*(p[k]-q[k]);
    const auto entry=std::make_pair(squared,id);
    if(entry<best)best=entry;
    const double delta=p[axis]-q[axis];
    if(delta<0) {
      queryBounded(lo,middle,(axis+1)%Dimensions,p,best);
      if(delta*delta<=best.first)queryBounded(middle+1,hi,(axis+1)%Dimensions,p,best);
    }else {
      queryBounded(middle+1,hi,(axis+1)%Dimensions,p,best);
      if(delta*delta<=best.first)queryBounded(lo,middle,(axis+1)%Dimensions,p,best);
    }
  }
  void range(size_t lo, size_t hi, int axis, const Point& minimum, const Point& maximum,
             std::vector<size_t>& out) const {
    if (lo >= hi) return;
    const auto m = (lo + hi) / 2;
    const auto id = ids_[m];
    const auto& q = (*points_)[id];
    bool inside = true;
    for (int k = 0; k < Dimensions; ++k)
      if (q[k] < minimum[k] || q[k] > maximum[k]) inside = false;
    if (inside) out.push_back(id);
    if (minimum[axis] <= q[axis]) range(lo, m, (axis + 1) % Dimensions, minimum, maximum, out);
    if (maximum[axis] >= q[axis]) range(m + 1, hi, (axis + 1) % Dimensions, minimum, maximum, out);
  }
  bool ballAtLeast(size_t lo,size_t hi,int axis,const Point& p,double r2,
                   size_t required,size_t& count) const {
    if(lo>=hi)return false;
    const size_t middle=(lo+hi)/2;const auto& q=(*points_)[ids_[middle]];
    double squared=0;for(int k=0;k<Dimensions;++k)squared+=(p[k]-q[k])*(p[k]-q[k]);
    if(squared<=r2 && ++count>=required)return true;
    const double delta=p[axis]-q[axis];
    if((delta<=0 || delta*delta<=r2) && ballAtLeast(lo,middle,(axis+1)%Dimensions,p,r2,required,count))return true;
    return (delta>=0 || delta*delta<=r2) && ballAtLeast(middle+1,hi,(axis+1)%Dimensions,p,r2,required,count);
  }
  template<class Predicate>
  bool ballAtLeastWhere(size_t lo,size_t hi,int axis,const Point& p,double r2,
                       size_t required,size_t& count,Predicate& accept) const {
    if(lo>=hi)return false;
    const size_t middle=(lo+hi)/2;const auto id=ids_[middle];const auto& q=(*points_)[id];
    double squared=0;for(int k=0;k<Dimensions;++k)squared+=(p[k]-q[k])*(p[k]-q[k]);
    if(squared<=r2 && accept(id) && ++count>=required)return true;
    const double delta=p[axis]-q[axis];
    if((delta<=0 || delta*delta<=r2) && ballAtLeastWhere(lo,middle,(axis+1)%Dimensions,p,r2,required,count,accept))return true;
    return (delta>=0 || delta*delta<=r2) && ballAtLeastWhere(middle+1,hi,(axis+1)%Dimensions,p,r2,required,count,accept);
  }
  void ball(size_t lo, size_t hi, int axis, const Point& p, double r2,
            std::vector<size_t>& out) const {
    if (lo >= hi) return;
    auto m = (lo + hi) / 2;
    auto id = ids_[m];
    auto q = (*points_)[id];
    double squared = 0;
    for (int k = 0; k < Dimensions; ++k) squared += (p[k] - q[k]) * (p[k] - q[k]);
    if (squared <= r2) out.push_back(id);
    double delta = p[axis] - q[axis];
    if (delta <= 0 || delta * delta <= r2) ball(lo, m, (axis + 1) % Dimensions, p, r2, out);
    if (delta >= 0 || delta * delta <= r2) ball(m + 1, hi, (axis + 1) % Dimensions, p, r2, out);
  }
};
using XYIndex = PointIndex<2>;
using XYZIndex = PointIndex<3>;
}  // namespace tgs
