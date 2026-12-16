#pragma once
#include "observed_models.hpp"
#include "spatial.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <set>

namespace trajectory_surface { namespace surface_side {
// Observation direction resolves ground/underside ambiguity. There is no
// nearest-XY floor deletion and no sensor-height offset in this test.
inline std::vector<unsigned char> review(tgs::observed_models::Catalog&catalog,
 const tgs::Cloud&raw,const tgs::Cloud&sensors,int threads,Json::Value&report){
 using Clock=std::chrono::steady_clock;const auto began=Clock::now();
 tgs::XYZIndex returns(raw),poses(sensors);
 std::vector<unsigned char>rejected(catalog.components.size(),0);
 std::vector<Json::Value>rows(catalog.components.size());
#pragma omp parallel for num_threads(threads) schedule(dynamic,1)
 for(std::int64_t ci=0;ci<std::int64_t(catalog.components.size());++ci){
  const auto&component=catalog.components[ci];const auto&model=catalog.models[component.model_id];
  // Tiny pieces lack enough independent spatial evidence for a side decision.
  if(component.area_xy<.2)continue;
  const auto&domain=*model.domain;std::set<std::size_t>vertices;
  for(auto f:component.face_ids)for(auto v:domain.faces[f])vertices.insert(v);
  std::map<std::pair<std::int64_t,std::int64_t>,std::pair<double,tgs::Point>>bins;
  for(auto v:vertices){auto p=domain.vertices_xy[v];p[2]=model.plane[0]*p[0]+model.plane[1]*p[1]+model.plane[2];
   const auto nearest=returns.nearest(p,1);if(nearest.empty())continue;const auto&q=raw[nearest[0]];
   if(tgs::distance3(p,q)>.14)continue;
   const auto x=std::int64_t(std::floor(p[0]/.35)),y=std::int64_t(std::floor(p[1]/.35));
   const double d=std::hypot(p[0]-(x+.5)*.35,p[1]-(y+.5)*.35);auto key=std::make_pair(x,y);auto it=bins.find(key);
   if(it==bins.end()||d<it->second.first)bins[key]={d,q};
  }
  if(bins.size()<6)continue;
  tgs::Point normal{{-model.plane[0],-model.plane[1],1}};const double norm=tgs::distance3(normal,{0,0,0});for(auto&x:normal)x/=norm;
  size_t top=0,bottom=0,top_only=0,bottom_only=0;
  for(const auto&entry:bins){const auto&p=entry.second.second;std::vector<std::pair<double,size_t>>candidates[2];
   for(auto i:poses.radius(p,12)){const auto&s=sensors[i];const double length=tgs::distance3(s,p);double incidence=0;
    for(int k=0;k<3;++k)incidence+=(s[k]-p[k])*normal[k];incidence/=std::max(length,1e-9);
    if(incidence>=.35)candidates[0].push_back({length,i});if(incidence<=-.35)candidates[1].push_back({length,i});}
   bool seen[2]={false,false};
   for(int side=0;side<2;++side){auto&cs=candidates[side];const auto count=std::min(size_t(12),cs.size());std::partial_sort(cs.begin(),cs.begin()+count,cs.end());
    for(size_t j=0;j<count&&!seen[side];++j){const auto c=cs[j];bool visible=true,has_ray=false;
     for(double d=.35;d<c.first-.25;d+=.08){has_ray=true;const auto q=tgs::interpolate3(sensors[c.second],p,d/c.first);const auto nearest=returns.nearest(q,1);
      if(!nearest.empty()&&tgs::distance3(q,raw[nearest[0]])<=.14){visible=false;break;}}
     seen[side]=visible&&has_ray;
    }
   }top+=seen[0];bottom+=seen[1];top_only+=seen[0]&&!seen[1];bottom_only+=seen[1]&&!seen[0];
  }
  // Occluded samples abstain. Positive underside evidence is required; absence
  // of a top ray alone never rejects a floor. Both-side structures are retained.
  const bool underside=bottom>=6 && bottom_only>=.25*bins.size() && top_only<=.10*bins.size() && bottom_only>=3*std::max(size_t(1),top_only);
  rejected[ci]=underside;auto&row=rows[ci];row["component"]=Json::UInt64(ci);row["model"]=Json::UInt64(component.model_id);
  row["samples"]=Json::UInt64(bins.size());row["above_visible"]=Json::UInt64(top);row["below_visible"]=Json::UInt64(bottom);
  row["above_only"]=Json::UInt64(top_only);row["below_only"]=Json::UInt64(bottom_only);row["rejected_as_underside"]=underside;row["area_xy_m2"]=component.area_xy;
  for(double x:model.plane)row["plane"].append(x);
 }
 size_t count=0,invalidated=0;double area=0;
 for(size_t c=0;c<rows.size();++c){if(!rows[c].isNull())report["components"].append(rows[c]);if(rejected[c]){catalog.components[c].admitted=false;++count;area+=catalog.components[c].area_xy;}}
 // Prevent a rejected component from remaining a ground authority indirectly.
 std::vector<unsigned char>bad_parent=rejected;bool changed=true;
 while(changed){changed=false;for(size_t c=0;c<catalog.components.size();++c){auto&x=catalog.components[c];
   if(!bad_parent[c]&&!x.direct&&x.parent_component<bad_parent.size()&&bad_parent[x.parent_component]){bad_parent[c]=1;x.admitted=false;++invalidated;changed=true;}}}
 report["rejected_components"]=Json::UInt64(count);report["rejected_component_area_m2"]=area;report["dependent_admissions_invalidated"]=Json::UInt64(invalidated);
 report["executed_core_domains_removed"]=false;report["sensor_height_used"]=false;
 report["evidence_scope"]="inferred visibility from original registered returns and sensor poses, not per-return acquisition rays";
 report["seconds"]=std::chrono::duration<double>(Clock::now()-began).count();return rejected;
}
}}
