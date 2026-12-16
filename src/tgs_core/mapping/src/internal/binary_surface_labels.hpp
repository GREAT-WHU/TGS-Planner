#pragma once
#include "cost_query_memory.hpp"
#include "ordered_bounds_index.hpp"
#include "spatial.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <map>

namespace legacy_v8_memory {
// Positive Boolean proof only. A negative answer means use the unchanged
// obstacle/terrain/boundary rules. No graded cost or new free-space assumption.
class BinarySurfaceLabels {
 const tgs::SurfaceMap& map_;const tgs::GlobalParameters& p_;
 tgs::XYIndex observations_;tgs::OrderedBoundsIndex motion_;
 std::vector<std::array<double,4>> bounds_;std::vector<bool> protected_;
 struct Cell {std::vector<size_t> candidates,full_support;};
 std::map<std::pair<long long,long long>,Cell> cells_;
 double reach_=0;
 public:
 size_t tests=0,proved=0,candidate_regions=0,raw_tests=0,protected_vetoes=0;
 explicit BinarySurfaceLabels(const tgs::SurfaceMap& map,const tgs::GlobalParameters& parameters)
 :map_(map),p_(parameters),observations_(map.raw),protected_(map.raw.size(),false){
  for(size_t i=0;i<map.regions.size();++i){const auto& r=map.regions[i];bounds_.push_back(r.motion.empty()?std::array<double,4>{{INFINITY,INFINITY,-INFINITY,-INFINITY}}:r.motion.bounds());if(!r.motion.empty())motion_.insert(i,r.motion);
   for(auto raw:r.protected_obstacles){if(raw>=protected_.size())throw std::runtime_error("Binary label protected row is invalid");protected_[raw]=true;}}
  const double quantization=.02/std::sqrt(2.);
  const double disk_radius=(p_.radius+p_.obstacle_margin+quantization)/std::cos(std::acos(-1.)/32.);
  // Encloses original 2cm point quantization, polygonal body footprint and
  // local-query clipping/precision envelopes. It only broadens uncertainty.
  reach_=disk_radius+quantization+std::sqrt(2.)*2e-5+1e-4;
 }
 bool knownFree(const tgs::Point& query){
  ++tests;if(!tgs::finite(query))return false;
  const double sx=std::floor(query[0]/.1),sy=std::floor(query[1]/.1);
  if(sx<std::numeric_limits<long long>::min()+1.L||sx>std::numeric_limits<long long>::max()-1.L||sy<std::numeric_limits<long long>::min()+1.L||sy>std::numeric_limits<long long>::max()-1.L)return false;
  const auto key=std::make_pair(static_cast<long long>(sx),static_cast<long long>(sy));auto found=cells_.find(key);
  if(found==cells_.end()){
   Cell cell;const double pad=1e-4;
   const std::array<double,4> box{{sx*.1-pad,sy*.1-pad,(sx+1)*.1+pad,(sy+1)*.1+pad}};
   cell.candidates=motion_.query(box);candidate_regions+=cell.candidates.size();
   const auto interior=tgs::Geometry::box(sx*.1-3e-6,sy*.1-3e-6,(sx+1)*.1+3e-6,(sy+1)*.1+3e-6);
   for(auto id:cell.candidates)if(map_.regions[id].domain.covers(interior))cell.full_support.push_back(id);
   found=cells_.emplace(key,std::move(cell)).first;
  }
  const auto& cell=found->second;bool support=false;
  for(auto id:cell.full_support){const auto& b=bounds_[id];
   if(query[0]<b[0]||query[1]<b[1]||query[0]>b[2]||query[1]>b[3])continue;
   if(std::abs(tgs::planeHeight(map_.regions[id].plane,query)-query[2])<=.20-1e-6){support=true;break;}}
  if(!support)return false;
  if(p_.surface_only){++proved;return true;}
  long double low=INFINITY,high=-INFINITY;
  for(auto id:cell.candidates){const auto& b=bounds_[id];if(query[0]<b[0]-1e-4||query[1]<b[1]-1e-4||query[0]>b[2]+1e-4||query[1]>b[3]+1e-4)continue;
   const auto& plane=map_.regions[id].plane;const double at=tgs::planeHeight(plane,query);
   if(std::abs(at-query[2])>.15+p_.surface_tolerance+1e-4)continue;
   const long double span=(std::abs((long double)plane[0])+std::abs((long double)plane[1]))*reach_;
   const long double roundoff=1e-6L+128*std::numeric_limits<double>::epsilon()*(1+std::abs((long double)plane[0]*query[0])+std::abs((long double)plane[1]*query[1])+std::abs((long double)plane[2])+span);
   low=std::min(low,(long double)at-span+p_.obstacle_min_height-roundoff);
   high=std::max(high,(long double)at+span+p_.obstacle_max_height+roundoff);
  }
  // Every old ordinary blocking point must be an original prepared return in
  // this envelope. Terrain exclusion can only remove such points. Protected
  // observations may bypass the ordinary height gate, so keep them uncertain.
  const bool possible=observations_.radiusAtLeastWhere(query,reach_,1,[&](size_t row){++raw_tests;
   if(protected_[row]){++protected_vetoes;return true;}
   const long double z=map_.raw[row][2];return z>=low&&z<=high;
  });
  if(possible)return false;++proved;return true;
 }
 Json::Value report()const{Json::Value j;j["tests"]=Json::UInt64(tests);j["direct_free_labels"]=Json::UInt64(proved);j["cached_xy_cells"]=Json::UInt64(cells_.size());j["candidate_regions"]=Json::UInt64(candidate_regions);j["raw_tests"]=Json::UInt64(raw_tests);j["protected_vetoes"]=Json::UInt64(protected_vetoes);j["conservative_body_reach_m"]=reach_;j["graded_cost_field_built"]=false;return j;}
};
}
