#pragma once
#include "ordered_bounds_index.hpp"
#include <cstdlib>
namespace tgs {
// Frozen during parallel queries, append-only during ordered floor updates.
// IDs and exact-operation order stay those of the original source vector.
// A new region updates only its component envelopes; no full index rebuild.
class LocalChangeIndex {
  using Entry=upstream_bounds_detail::Entry;
  boost::geometry::index::rtree<Entry,boost::geometry::index::quadratic<16>> tree_;
  OrderedBoundsIndex original_;
  std::vector<size_t> fallback_;size_t count_=0,components_=0;
  bool enabled_=std::getenv("TGS_LOCAL_DEPENDENCIES")!=nullptr;
 public:
  void insert(size_t id,const Geometry& g){
    original_.insert(id,g);count_=std::max(count_,id+1);if(!enabled_||g.empty())return;
    try{const auto boxes=g.componentBounds();
      for(const auto& b:boxes)if(!upstream_bounds_detail::usable(b)){fallback_.push_back(id);return;}
      for(const auto& b:boxes){tree_.insert({upstream_bounds_detail::box(b),id});++components_;}
    }catch(const std::runtime_error&){fallback_.push_back(id);}
  }
  std::vector<size_t> query(const Geometry& g)const{
    if(!enabled_)return original_.query(g.bounds());
    std::vector<std::array<double,4>> boxes;
    try{boxes=g.componentBounds();}catch(const std::runtime_error&){return original_.query(g.bounds());}
    std::vector<size_t> ids=fallback_;std::vector<Entry> hits;
    for(const auto& b:boxes){
      if(!upstream_bounds_detail::usable(b))return original_.query(g.bounds());
      tree_.query(boost::geometry::index::intersects(upstream_bounds_detail::box(b)),std::back_inserter(hits));
    }
    ids.reserve(ids.size()+hits.size());for(const auto& hit:hits)ids.push_back(hit.second);
    std::sort(ids.begin(),ids.end());ids.erase(std::unique(ids.begin(),ids.end()),ids.end());return ids;
  }
  std::vector<size_t> original(const Geometry& g)const{return original_.query(g.bounds());}
  size_t components()const{return components_;}
};
}
