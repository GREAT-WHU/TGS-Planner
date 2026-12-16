#pragma once
#include "tgs/geometry.hpp"
#include <boost/geometry/geometries/point.hpp>
#include <boost/geometry/geometries/box.hpp>
#include <boost/geometry/strategies/strategies.hpp>
#include <boost/geometry/index/rtree.hpp>
#include <algorithm>
#include <numeric>

namespace tgs {
namespace upstream_bounds_detail {
namespace bg=boost::geometry;
namespace bgi=boost::geometry::index;
using Point=bg::model::point<double,2,bg::cs::cartesian>;
using Box=bg::model::box<Point>;
using Entry=std::pair<Box,size_t>;
inline bool usable(const std::array<double,4>& b) {
  return std::all_of(b.begin(),b.end(),[](double v){return std::isfinite(v);}) && b[0]<=b[2] && b[1]<=b[3];
}
inline Box box(const std::array<double,4>& b) { return {{b[0],b[1]},{b[2],b[3]}}; }
}
// Broad phase only. Both frozen and append-only contexts retain their original
// source-vector order before any exact GEOS predicate or geometric union.
class OrderedBoundsIndex {
  using Entry=upstream_bounds_detail::Entry;
  boost::geometry::index::rtree<Entry,boost::geometry::index::quadratic<16>> tree_;
  std::vector<size_t> fallback_;
  size_t count_=0;
 public:
  void insert(size_t id,const Geometry& geometry) {
    count_=std::max(count_,id+1);
    if(geometry.empty())return;
    auto b=geometry.bounds();
    if(upstream_bounds_detail::usable(b))tree_.insert({upstream_bounds_detail::box(b),id});
    else fallback_.push_back(id);
  }
  std::vector<size_t> query(const std::array<double,4>& bounds) const {
    std::vector<size_t> ids;
    if(!upstream_bounds_detail::usable(bounds)){ids.resize(count_);std::iota(ids.begin(),ids.end(),0);return ids;}
    std::vector<Entry> entries;
    tree_.query(boost::geometry::index::intersects(upstream_bounds_detail::box(bounds)),std::back_inserter(entries));
    ids.reserve(entries.size()+fallback_.size());
    for(auto& entry:entries)ids.push_back(entry.second);
    ids.insert(ids.end(),fallback_.begin(),fallback_.end());
    std::sort(ids.begin(),ids.end());ids.erase(std::unique(ids.begin(),ids.end()),ids.end());return ids;
  }
};
}  // namespace tgs
