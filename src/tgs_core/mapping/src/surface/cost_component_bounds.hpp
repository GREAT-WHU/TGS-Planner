#pragma once
#include "ordered_bounds_index.hpp"
#include <json/json.h>
#include <cstdlib>
#include <stdexcept>
#include <string>

namespace tgs { namespace cost_component_detail {
inline bool enabled(const char* name) {
  const char* value=std::getenv(name);return value && std::string(value)!="0";
}
inline Geometry queryGeometry(const std::array<double,4>& b) {
  if(b[0]==b[2] && b[1]==b[3])return Geometry::point({b[0],b[1],0});
  if(b[0]==b[2] || b[1]==b[3])return Geometry::line({{b[0],b[1],0},{b[2],b[3],0}});
  return Geometry::box(b[0],b[1],b[2],b[3]);
}
// A broad phase only: retain original geometry, IDs, predicates and ordering.
// GeometryCollection/mixed evidence deliberately keeps its original envelope.
// No triangulation, simplification, snapping, or inferred height participates.
class Index {
  using Entry=upstream_bounds_detail::Entry;
  boost::geometry::index::rtree<Entry,boost::geometry::index::quadratic<16>> tree_;
  OrderedBoundsIndex old_;
  OrderedBoundsIndex fallback_;
  std::vector<Geometry> domains_;
  std::string name_;
 public:
  bool active,audit;
  size_t regions=0,components=0,fallback_regions=0;
  mutable size_t queries=0,old_candidates=0,new_candidates=0,removed_checked=0;
  mutable size_t external_old_candidates=0,external_new_candidates=0;
  Index(const char* flag,const char* name):name_(name),active(enabled(flag)),audit(active&&enabled("TGS_COST_COMPONENT_AUDIT")){}
  void insert(size_t id,const Geometry& geometry) {
    old_.insert(id,geometry);++regions;
    if(audit){if(domains_.size()<=id)domains_.resize(id+1);domains_[id]=geometry;}
    if(!active)return;
    auto fallback=[&](){fallback_.insert(id,geometry);++fallback_regions;};
    // Empty and abnormal geometries retain old-index semantics, including its
    // invalid-envelope fallback. A failed component read must never remove IDs.
    try {
      if(geometry.empty()){fallback();return;}
      const auto type=geometry.type();
      if(type!=GEOS_POLYGON && type!=GEOS_MULTIPOLYGON){fallback();return;}
      const auto bounds=geometry.componentBounds();
      if(bounds.empty() || !std::all_of(bounds.begin(),bounds.end(),upstream_bounds_detail::usable)){fallback();return;}
      for(const auto& b:bounds)tree_.insert({upstream_bounds_detail::box(b),id});
      components+=bounds.size();
    } catch(const std::exception&) {fallback();}
  }
  template<class Predicate> void auditExcluded(const std::vector<size_t>& old_ids,const std::vector<size_t>& ids,Predicate hit,bool external=true) const {
    if(!audit)return;
    if(external){external_old_candidates+=old_ids.size();external_new_candidates+=ids.size();}
    for(auto id:old_ids)if(!std::binary_search(ids.begin(),ids.end(),id)){
      ++removed_checked;
      if(hit(id))throw std::runtime_error("Component broad phase removed an exact geometry hit: "+name_+" region "+std::to_string(id));
    }
  }
  std::vector<size_t> query(const std::array<double,4>& bounds) const {
    ++queries;
    if(!active || !upstream_bounds_detail::usable(bounds))return old_.query(bounds);
    std::vector<Entry> entries;tree_.query(boost::geometry::index::intersects(upstream_bounds_detail::box(bounds)),std::back_inserter(entries));
    std::vector<size_t> ids;ids.reserve(entries.size());for(const auto& e:entries)ids.push_back(e.second);
    // Fallback IDs must retain the old envelope filter, not become global hits.
    std::vector<size_t> old_ids;
    if(fallback_regions){const auto extra=fallback_.query(bounds);ids.insert(ids.end(),extra.begin(),extra.end());}
    if(audit){
      old_ids=old_.query(bounds);
    }
    std::sort(ids.begin(),ids.end());ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
    new_candidates+=ids.size();
    if(audit){old_candidates+=old_ids.size();const auto window=queryGeometry(bounds);
      auditExcluded(old_ids,ids,[&](size_t id){return domains_.at(id).intersects(window);},false);}
    return ids;
  }
  Json::Value report()const {
    Json::Value r;r["enabled"]=active;r["audit"]=audit;r["regions"]=Json::UInt64(regions);r["components"]=Json::UInt64(components);
    r["fallback_regions"]=Json::UInt64(fallback_regions);r["queries"]=Json::UInt64(queries);r["new_candidates"]=Json::UInt64(new_candidates);
    r["old_candidates"]=audit?Json::Value(Json::UInt64(old_candidates)):Json::Value();r["excluded_exact_checks"]=Json::UInt64(removed_checked);
    r["external_old_candidates"]=audit?Json::Value(Json::UInt64(external_old_candidates)):Json::Value();r["external_new_candidates"]=audit?Json::Value(Json::UInt64(external_new_candidates)):Json::Value();return r;
  }
};
} }
