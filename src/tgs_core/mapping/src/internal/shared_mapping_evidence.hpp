#pragma once
#include "spatial.hpp"
#include "candidate_index.hpp"
#include <json/json.h>
#include <memory>
namespace tgs {
// One immutable observation inventory for both floor sources, both gap scopes,
// and layer retention. Callers must keep input storage stable for this lifetime.
// Each parallel floor task owns a distinct row of the prior cache; stages join
// before the next source policy begins. No shared GEOS object is stored here.
struct SharedMappingEvidence {
 const Cloud& raw; const Cloud& prior; const Cloud& obstacles;
 Cloud scaled_prior;
 XYIndex xy;
 std::unique_ptr<XYZIndex> prior_index;
 std::unique_ptr<AffineCandidateIndex> obstacle_index;
 std::vector<unsigned char> prior_cache,prior_visits;
 SharedMappingEvidence(const Cloud& r,const Cloud& p,const Cloud& o)
  :raw(r),prior(p),obstacles(o),scaled_prior(p),xy(r),prior_cache(r.size()),prior_visits(r.size()) {
  for(auto& point:scaled_prior)point[2]*=10;
  prior_index.reset(new XYZIndex(scaled_prior));
 }
 bool nearPrior(size_t i,bool indexed) {
  ++prior_visits[i];
  if(prior_cache[i])return prior_cache[i]==2;
  const auto p=raw[i];const Point query{p[0],p[1],p[2]*10};
  const auto q=prior[indexed?prior_index->nearestOne(query):prior_index->nearest(query,1)[0]];
  const bool yes=std::abs(p[2]-q[2])<=.16&&std::hypot(p[0]-q[0],p[1]-q[1])<=2.5;
  prior_cache[i]=yes?2:1;return yes;
 }
 const AffineCandidateIndex& obstaclesIndex() {
  if(!obstacle_index)obstacle_index.reset(new AffineCandidateIndex(obstacles));
  return *obstacle_index;
 }
 void verify(const Cloud& r)const {
  if(&r!=&raw)throw std::logic_error("Shared evidence used with a different observation inventory");
 }
 Json::Value diagnostics()const {
  size_t queries=0,reused=0;
  for(size_t i=0;i<prior_cache.size();++i){queries+=prior_cache[i]!=0;if(prior_visits[i]>1)reused+=prior_visits[i]-1;}
  Json::Value report;
  report["raw_xy_index_builds"]=1;report["prior_index_builds"]=1;
  report["obstacle_index_builds"]=obstacle_index?1:0;
  report["prior_queries"]=Json::UInt64(queries);report["prior_queries_reused"]=Json::UInt64(reused);
  report["input_rows"]=Json::UInt64(raw.size());report["geometry_or_admission_rules_changed"]=false;
  return report;
 }
};
}
