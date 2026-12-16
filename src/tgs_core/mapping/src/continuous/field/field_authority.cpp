#include "field_authority.hpp"
#include "spatial.hpp"
#include <cmath>
#include <array>
#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <chrono>
namespace trajectory_surface {namespace {
using Point=tgs::Point;constexpr auto absent=tgs::observed_models::no_id;
double height(const Point&p,double x,double y){return (p[0]*x+p[1]*y)+p[2];}
std::vector<std::size_t> componentVertices(const tgs::observed_models::Catalog&catalog,std::size_t id){
 const auto&c=catalog.components.at(id);const auto&d=*catalog.models[c.model_id].domain;std::vector<std::size_t>vertices;vertices.reserve(3*c.face_ids.size());
 for(auto f:c.face_ids)for(auto v:d.faces[f])vertices.push_back(v);std::sort(vertices.begin(),vertices.end());vertices.erase(std::unique(vertices.begin(),vertices.end()),vertices.end());return vertices;
}
}
struct FieldAuthority::Impl {
 const tgs::observed_models::Catalog&catalog;const tgs::Cloud&raw;const tgs::Cloud&normals;std::size_t original_raw_rows;
 const std::vector<unsigned char>*verified_ground_seeds;
 std::unique_ptr<tgs::observed_models::AuthorityEvaluator>ground_contact;
 tgs::Cloud ground_role_points;std::unique_ptr<tgs::XYIndex>ground_role_index;
 std::vector<FieldContext>contexts;tgs::Cloud samples;std::vector<std::size_t>sample_context;
 std::unique_ptr<tgs::XYZIndex>index;FieldAuthorityStats stats;
 std::vector<std::size_t>predicate_stamp;std::vector<unsigned char>predicate_value;std::size_t query_epoch=0;
 Impl(const tgs::observed_models::Catalog&cat,const std::vector<tgs::observed_models::CorePatch>&cores,const tgs::Cloud&r,const tgs::Cloud&n,std::size_t raw_rows,const std::vector<unsigned char>*ground_seeds):catalog(cat),raw(r),normals(n),original_raw_rows(raw_rows),verified_ground_seeds(ground_seeds){
  if(raw.size()!=normals.size()||raw_rows>raw.size())throw std::invalid_argument("Unaligned field authority observations");
  if(ground_seeds&&ground_seeds->size()!=raw.size())throw std::invalid_argument("Unaligned verified ground source identities");
  if(ground_seeds)ground_contact.reset(new tgs::observed_models::AuthorityEvaluator(cat));
  if(ground_seeds){for(std::size_t row=0;row<raw.size();++row)if((*ground_seeds)[row])ground_role_points.push_back(raw[row]);if(!ground_role_points.empty())ground_role_index.reset(new tgs::XYIndex(ground_role_points));}
  for(std::size_t i=0;i<catalog.components.size();++i){const auto&c=catalog.components[i];const auto&m=catalog.models[c.model_id];if(!c.admitted||std::hypot(m.plane[0],m.plane[1])>.55)continue;
   const auto vs=componentVertices(catalog,i);if(vs.empty())continue;FieldContext ctx;ctx.plane=m.plane;ctx.minimum_height=INFINITY;ctx.maximum_height=-INFINITY;ctx.original_component=i;
   const auto id=contexts.size();for(auto v:vs){auto p=m.domain->vertices_xy[v];p[2]=height(m.plane,p[0],p[1]);ctx.minimum_height=std::min(ctx.minimum_height,p[2]);ctx.maximum_height=std::max(ctx.maximum_height,p[2]);p[2]*=10;samples.push_back(p);sample_context.push_back(id);}contexts.push_back(ctx);
  }
  for(const auto&core:cores){if(!core.valid_interval||core.triangles.empty()||std::hypot(core.effective_plane[0],core.effective_plane[1])>.55)continue;FieldContext ctx;ctx.plane=core.effective_plane;ctx.minimum_height=INFINITY;ctx.maximum_height=-INFINITY;const auto id=contexts.size();
   for(const auto&t:core.triangles)for(auto p:t){p[2]=height(ctx.plane,p[0],p[1]);ctx.minimum_height=std::min(ctx.minimum_height,p[2]);ctx.maximum_height=std::max(ctx.maximum_height,p[2]);p[2]*=10;samples.push_back(p);sample_context.push_back(id);}contexts.push_back(ctx);}
  if(!samples.empty())index.reset(new tgs::XYZIndex(samples));stats.contexts=contexts.size();stats.context_samples=samples.size();
  predicate_stamp.resize(contexts.size(),0);predicate_value.resize(contexts.size(),0);
 }
};
FieldAuthority::FieldAuthority(const tgs::observed_models::Catalog&c,const std::vector<tgs::observed_models::CorePatch>&p,const tgs::Cloud&r,const tgs::Cloud&n,std::size_t raw_rows,const std::vector<unsigned char>*ground_seeds):impl_(new Impl(c,p,r,n,raw_rows,ground_seeds)){}
FieldAuthority::~FieldAuthority()=default;
std::size_t FieldAuthority::contextForComponent(std::size_t component){auto&i=*impl_;const auto&c=i.catalog.components.at(component);const auto&m=i.catalog.models[c.model_id];if(c.admitted)return absent;++i.stats.candidate_components;
 if(!i.index||c.area_xy<.01||std::hypot(m.plane[0],m.plane[1])>.55)return absent;
 auto mark=std::chrono::steady_clock::now();auto tick=[&](){auto now=std::chrono::steady_clock::now();double seconds=std::chrono::duration<double>(now-mark).count();mark=now;return seconds;};
 const auto vertices=componentVertices(i.catalog,component);i.stats.vertices_seconds+=tick();
 // Independent original returns prove support. Auxiliary/inferred rows do not
 // satisfy this six-return gate. No domain is re-triangulated in this pass.
 std::array<std::size_t,6> witnessed;std::size_t evidence=0;for(auto v:vertices){for(std::size_t p=m.domain->support_offsets[v];p<m.domain->support_offsets[v+1];++p){const auto row=m.domain->support_rows[p];
   if(row<i.original_raw_rows&&std::abs(i.normals[row][2])>=.85&&std::abs(i.raw[row][2]-height(m.plane,i.raw[row][0],i.raw[row][1]))<=.065&&std::find(witnessed.begin(),witnessed.begin()+evidence,row)==witnessed.begin()+evidence){witnessed[evidence++]=row;if(evidence==6)break;}}
  if(evidence>=6)break;}
 i.stats.raw_shape_seconds+=tick();if(evidence<6){++i.stats.components_without_original_support;return absent;}
 // Horizontal RAW also describes tables and slab undersides. A contextual
 // floor needs local verified ground returns or a real measured ground seam.
 // Weak executed XY and distant equal-height samples cannot create this role.
 bool local_ground=!i.verified_ground_seeds;
 if(i.verified_ground_seeds){
  // Ground ROLE is the original one-seed proximity predicate, not a second
  // independent plane fit. The six unique ORIGINAL RAW shape witnesses above
  // remain mandatory. Requiring six exact auxiliary IDs erased scan edges.
  for(auto v:vertices){for(auto k=m.domain->support_offsets[v];k<m.domain->support_offsets[v+1];++k){const auto row=m.domain->support_rows[k];
   if((*i.verified_ground_seeds)[row]&&std::abs(i.raw[row][2]-height(m.plane,i.raw[row][0],i.raw[row][1]))<=.065){local_ground=true;break;}}
   if(local_ground)break;
  }
  // The old measured-component seed association also admits a seed within
  // 0.15m of the actual finite domain. Boundary vertices give a conservative
  // subset of that existing relation; no new surface is generated here.
  if(!local_ground&&i.ground_role_index)for(auto v:vertices){const auto&p=m.domain->vertices_xy[v];
   local_ground=i.ground_role_index->radiusAtLeastWhere(p,.15,1,[&](std::size_t row){const auto&q=i.ground_role_points[row];return std::abs(q[2]-height(m.plane,q[0],q[1]))<=.065;});if(local_ground)break;
  }
  if(local_ground)++i.stats.components_with_local_ground_evidence;
 }
 i.stats.ground_role_seconds+=tick();std::vector<unsigned char>ground_contact(i.contexts.size(),0);
 if(!local_ground){bool any=false;
  for(std::size_t id=0;id<i.contexts.size();++id){const auto&ctx=i.contexts[id];if(ctx.original_component==absent)continue;
   const auto&parent=i.catalog.components[ctx.original_component];const auto anchor=parent.anchor_id;if(anchor==absent)continue;
   // Exact contact cannot occur outside the two complete finite bounds. This
   // necessary condition avoids repeating rejected contact searches per vertex.
   if(c.bounds[0]>parent.bounds[2]||parent.bounds[0]>c.bounds[2]||c.bounds[1]>parent.bounds[3]||parent.bounds[1]>c.bounds[3])continue;
   ++i.stats.measured_contact_queries;ground_contact[id]=i.ground_contact->evaluate(component,ctx.original_component,anchor).accepted;
   if(ground_contact[id])any=true;else ++i.stats.ungrounded_context_pairs_rejected;
  }if(!any){i.stats.measured_contact_seconds+=tick();return absent;}
 }
 i.stats.measured_contact_seconds+=tick();
 for(auto v:vertices){auto p=m.domain->vertices_xy[v];const double z=height(m.plane,p[0],p[1]);p[2]=10*z;++i.stats.nearest_queries;
  if(++i.query_epoch==0){std::fill(i.predicate_stamp.begin(),i.predicate_stamp.end(),0);i.query_epoch=1;}const auto epoch=i.query_epoch;
  std::size_t accepted=absent;
  auto compatible=[&](std::size_t row){const auto&sample=i.samples[row];const auto id=i.sample_context[row];const auto&ctx=i.contexts[id];
   ++i.stats.sample_tests;
   if(!local_ground&&!ground_contact[id])return false;
   // Within this exact query, all samples from one context have the SAME
   // slope/plane/range predicate. Cache only that common Boolean; every actual
   // sample still has to pass its original XY and height-distance conditions.
   if(i.predicate_stamp[id]!=epoch){i.predicate_stamp[id]=epoch;++i.stats.common_predicate_evaluations;
    i.predicate_value[id]=!(std::hypot(m.plane[0]-ctx.plane[0],m.plane[1]-ctx.plane[1])>.15)&&!(std::abs(z-height(ctx.plane,p[0],p[1]))>.12||z<ctx.minimum_height-.12||z>ctx.maximum_height+.12);
   }else ++i.stats.common_predicate_reuses;
   if(!i.predicate_value[id])return false;
   if(std::hypot(p[0]-sample[0],p[1]-sample[1])>2.5||std::abs(z-sample[2]/10)>.12)return false;
   accepted=id;return true;};
  // The nearest sample is a fast path, never an authority capacity cap.
  // A wrong-slope nearer context must not conceal another compatible one.
  const auto nearest=i.index->nearestOne(p);
  if(compatible(nearest)||i.index->radiusAtLeastWhere(p,std::hypot(2.5,1.2),1,compatible)){
   ++i.stats.contextual_components;i.stats.numeric_query_seconds+=tick();return accepted;}
 }

 i.stats.numeric_query_seconds+=tick();return absent;
}
bool FieldAuthority::compatibleCell(std::size_t context,const Point&plane,std::int64_t x,std::int64_t y,double r)const{if(context>=impl_->contexts.size())return false;const auto&c=impl_->contexts[context];
 for(int k=0;k<4;++k){const double px=(x+(k&1))*r,py=(y+(k>>1))*r;const double z=height(plane,px,py);if(std::abs(z-height(c.plane,px,py))>.12||z<c.minimum_height-.12||z>c.maximum_height+.12)return false;}return true;}
const FieldAuthorityStats&FieldAuthority::statistics()const{return impl_->stats;}
}
