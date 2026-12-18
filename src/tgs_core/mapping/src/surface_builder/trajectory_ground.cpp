#include <Eigen/Cholesky>
#include "trajectory_surface.hpp"
#include "tgs/input_preparation.hpp"
#include "tgs/mapping.hpp"
#include "tgs/walk_surface.hpp"
#include "keyframe_authority.hpp"
#include "spatial_walk_trend.hpp"
#include "observed_models.hpp"
#include "finite_domain_raster.hpp"
#include "finite_domain_boundary_compress.hpp"
#include "verified_ground_evidence.hpp"
#include "domain_output_precision.hpp"
#include "conforming_domain_triangles.hpp"
#include "field_authority.hpp"
#include "same_surface_gaps.hpp"
#include "fixed_measured_anchors.hpp"
#include "surface_side.hpp"
#include "support_curve.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>
#include <exception>
#include <fstream>
#include <memory>
#ifdef __GLIBC__
#include <malloc.h>
#endif
namespace trajectory_surface { namespace {
using unified_surface::Point;using unified_surface::Config;
using I=std::int64_t;constexpr std::size_t absent=std::numeric_limits<std::size_t>::max();
struct XY{I x,y;bool operator==(const XY& o)const{return x==o.x&&y==o.y;}};
std::uint64_t mix(std::uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
struct Hash{std::size_t operator()(const XY& a)const{return mix(std::uint64_t(a.x))^(mix(std::uint64_t(a.y))+0x9e3779b97f4a7c15ULL);}};
I coordinate(double x,double r){const long double a=std::floor((long double)x/r);if(!std::isfinite(x)||a<std::numeric_limits<I>::min()+2.L||a>std::numeric_limits<I>::max()-2.L)throw std::overflow_error("Ground coordinate is not representable");return I(a);}
double height(const Point& p,double x,double y){return (x*p[0]+y*p[1])+p[2];}
double median(std::vector<double>& values){if(values.empty())return 0;auto m=values.begin()+values.size()/2;std::nth_element(values.begin(),m,values.end());return values.size()%2?*m:.5*(*m+*std::max_element(values.begin(),m));}
struct Bucket{std::vector<std::size_t> rows;};using Columns=std::unordered_map<XY,Bucket,Hash>;
Point trajectoryPlane(const Point& a,const Point& b,const Columns& columns,
                      const std::vector<Point>& raw,const std::vector<Point>& normals,
                      double resolution,double band){
 const double length=std::hypot(b[0]-a[0],b[1]-a[1]);
 const double ux=(b[0]-a[0])/length,uy=(b[1]-a[1])/length;
 const double nx=-uy,ny=ux,g=std::max(-.85,std::min(.85,(b[2]-a[2])/length));
 const Point centre{{.5*(a[0]+b[0]),.5*(a[1]+b[1]),.5*(a[2]+b[2])}};
 struct Sample {double across,residual;};std::vector<Sample> samples;
 std::vector<double> offsets;
 const double radius=.65;
 const I x0=coordinate(centre[0]-radius,resolution),x1=coordinate(centre[0]+radius,resolution);
 const I y0=coordinate(centre[1]-radius,resolution),y1=coordinate(centre[1]+radius,resolution);
 for(I x=x0;x<=x1;++x)for(I y=y0;y<=y1;++y){auto found=columns.find({x,y});if(found==columns.end())continue;
  for(auto row:found->second.rows){const auto& p=raw[row];const auto& normal=normals[row];
   if(std::abs(normal[2])<.55||std::hypot(p[0]-centre[0],p[1]-centre[1])>radius)continue;
   const double along=(p[0]-centre[0])*ux+(p[1]-centre[1])*uy;
   const double across=(p[0]-centre[0])*nx+(p[1]-centre[1])*ny;
   const double residual=p[2]-centre[2]-g*along;
   if(std::abs(residual)>std::max(.18,2*band))continue;
   samples.push_back({across,residual});offsets.push_back(residual);
  }
 }
 double cross=0,offset=median(offsets);
 for(int pass=0;pass<4&&!samples.empty();++pass){
  double xx=0,x=0,w=0,xz=0,z=0;
  for(const auto& s:samples){const double e=s.residual-offset-cross*s.across;
   const double weight=1/std::sqrt(1+(e/.07)*(e/.07));
   xx+=weight*s.across*s.across;x+=weight*s.across;w+=weight;xz+=weight*s.across*s.residual;z+=weight*s.residual;
  }
  const double det=xx*w-x*x;
  if(w>0&&det>1e-6){cross=std::max(-.65,std::min(.65,(xz*w-x*z)/det));offset=(z-cross*x)/w;}
 }
 offset=std::max(-band,std::min(band,offset));
 Point result{{g*ux+cross*nx,g*uy+cross*ny,0}};
 // constructRecordedWalk has already corrected the ground height. Fitting
 // another independent vertical offset per interval creates duplicate floors
 // and cracks at shared poses, especially at stair/landing transitions.
 result[2]=centre[2]-result[0]*centre[0]-result[1]*centre[1];
 return result;
}
} // namespace
namespace {
struct MeasuredSource {
  Point plane{{0,0,0}};std::size_t model=absent,component=absent,anchor=absent,interval=absent,next=absent;
  unsigned char kind=0; // 0=catalog model,1=original recorded patch
};
struct MeasuredContribution {
 Point plane;std::uint32_t evidence;double area;bool full;std::vector<tgs::Geometry>parts;
 std::size_t model,component,anchor,interval;unsigned char kind=0;
};
struct Site {
 XY xy;Point plane{{0,0,0}};std::uint32_t evidence=0;
 bool active=true;bool executed_side_evidence=false;bool certified_execution_bridge=false;std::size_t curve_group=absent;std::array<double,4>curve_z{};
 bool full=false;double weight=0;std::vector<tgs::Geometry>parts;
 std::size_t next=absent,model=absent,component=absent,anchor=absent,interval=absent,source_head=absent,alternative_head=absent;
 std::size_t measured_models=0;bool fixed_measured_anchor=false;
 std::array<double,3>measured_score{{-1,-1,-1}};
 std::vector<std::array<std::uint64_t,2>>raw_support; // original RAW row, common/own/independent bit mask
};
struct SiteIndex {
 double r;std::vector<Site>sites;std::unordered_map<XY,std::size_t,Hash>first;
 std::vector<MeasuredSource>sources,alternatives;
 struct Archived {XY xy;MeasuredContribution source;unsigned char reason;bool xy_donated=false;};std::vector<Archived>archived;
 std::unordered_map<XY,std::vector<MeasuredContribution>,Hash>pending;
 std::size_t measured_core_geometry_priorities=0;
 explicit SiteIndex(double resolution):r(resolution){}
 std::size_t create(XY xy,const Point&plane){Site site;site.xy=xy;site.plane=plane;auto f=first.find(xy);
  if(f!=first.end())site.next=f->second;const auto id=sites.size();sites.push_back(std::move(site));first[xy]=id;return id;}
 void contribution(std::size_t id,std::uint32_t evidence,double area,bool full,const std::vector<tgs::Geometry>&parts){auto&site=sites[id];
  site.weight+=area;site.evidence|=evidence;if(full){site.full=true;site.parts.clear();}else if(!site.full)site.parts.insert(site.parts.end(),parts.begin(),parts.end());}
 std::size_t add(XY xy,const Point&plane,std::uint32_t evidence,double area,bool full,const std::vector<tgs::Geometry>&parts,
  std::size_t model=absent,std::size_t component=absent,std::size_t anchor=absent,std::size_t interval=absent){
  const bool recorded=evidence&(unified_surface::TrajectorySupport|unified_surface::ObservedBandSupport);
  if(recorded||(model!=absent&&(evidence&unified_surface::RawSupport))){
   pending[xy].push_back({plane,evidence,area,full,parts,model,component,anchor,interval,static_cast<unsigned char>(recorded?1:0)});return absent;
  }
  const bool core=evidence&unified_surface::TrajectorySupport;auto found=first.find(xy);std::size_t id=absent;double best=INFINITY;
  const auto heights=planeCellHeights(plane,xy.x,xy.y,r);
  if(found!=first.end())for(auto j=found->second;j!=absent;j=sites[j].next){const auto&a=sites[j];
   const bool trusted=core||(a.evidence&unified_surface::TrajectorySupport);const auto old=planeCellHeights(a.plane,xy.x,xy.y,r);
   const double delta=std::abs(heights.centre-old.centre);if(delta>(trusted?.10:.055))continue;double corners=0;
   for(int k=0;k<4;++k)corners=std::max(corners,std::abs(heights.corners[k]-old.corners[k]));if(corners>(trusted?.12:.08))continue;
   if(delta<best){id=j;best=delta;}
  }
  if(id==absent)id=create(xy,plane);auto&site=sites[id];const bool had_core=site.evidence&unified_surface::TrajectorySupport;
  if(core){if(!site.fixed_measured_anchor){if(had_core&&site.weight>0)for(int k=0;k<3;++k)site.plane[k]=(site.plane[k]*site.weight+plane[k]*area)/(site.weight+area);else site.plane=plane;}site.interval=interval;}
  else if(model!=absent&&site.model==absent){site.model=model;site.component=component;site.anchor=anchor;if(!had_core)site.interval=interval;}
  contribution(id,evidence,area,full,parts);return id;
 }
};
std::vector<tgs::Geometry> polygonPieces(const std::vector<unified_surface::partial_domain::XYTriangle>& triangles,
                                        std::size_t first,std::size_t count){
  std::vector<tgs::Geometry> result;result.reserve(count);
  for(std::size_t i=first;i<first+count;++i){std::vector<Point> ring;
    for(const auto& p:triangles[i])ring.push_back({{p[0],p[1],0}});
    result.push_back(tgs::Geometry::polygon(ring));}
  return result;
}
Point localObservedPlane(const Point& original,XY cell,const Columns& columns,
                         const std::vector<Point>& raw,const std::vector<Point>& normals,
                         std::size_t raw_rows,double r,std::size_t& corrected,double& maximum_shift){
  std::vector<double> residuals;const double plane_length=std::sqrt(1+original[0]*original[0]+original[1]*original[1]);
  for(I x=cell.x-1;x<=cell.x+1;++x)for(I y=cell.y-1;y<=cell.y+1;++y){const auto found=columns.find({x,y});if(found==columns.end())continue;
    for(auto row:found->second.rows){if(row>=raw_rows)continue;const auto& p=raw[row];const double delta=p[2]-height(original,p[0],p[1]);
      if(std::abs(delta)>.065)continue;const auto& n=normals[row];if(std::abs(n[2])<.8)continue;
      const double normal_length=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
      if(!(normal_length>0)||std::abs(-original[0]*n[0]-original[1]*n[1]+n[2])<.94*normal_length*plane_length)continue;
      residuals.push_back(delta);
    }
  }
  if(residuals.size()<6)return original;
  const double offset=median(residuals);if(std::abs(offset)>.065)throw std::logic_error("Local measured offset escaped immutable model support band");
  Point local=original;local[2]+=offset;++corrected;maximum_shift=std::max(maximum_shift,std::abs(offset));return local;
}
struct RepresentativeStats {
 std::size_t measured_clusters=0,evidence_clusters=0,fallback_clusters=0,common_RAW_rows=0,selected_support_rows=0,
 own_RAW_rows=0,independent_RAW_rows=0,noncarrying_models=0,source_contributions=0,unique_model_cells=0;
 double maximum_selected_median_absolute_residual=0;
};
RepresentativeStats resolveMeasuredAnchors(SiteIndex&index,const Columns&columns,const std::vector<Point>&raw,const std::vector<Point>&normals,std::size_t original_rows){
 RepresentativeStats stats;std::size_t completed_columns=0;
 std::vector<XY>order;order.reserve(index.pending.size());for(const auto&entry:index.pending)order.push_back(entry.first);
 std::sort(order.begin(),order.end(),[](XY a,XY b){return a.x!=b.x?a.x<b.x:a.y<b.y;});
 for(auto xy:order){auto&claims=index.pending.at(xy);stats.source_contributions+=claims.size();std::vector<std::size_t>sorted(claims.size());std::iota(sorted.begin(),sorted.end(),0);
  // Plane order only breaks exact RAW-score ties. Source type never gives a
  // carrying-height priority; identical planes retain every original source.
  std::sort(sorted.begin(),sorted.end(),[&](auto a,auto b){const auto&u=claims[a];const auto&v=claims[b];
   if(u.plane!=v.plane)return u.plane<v.plane;if(u.interval!=v.interval)return u.interval<v.interval;
   if(u.component!=v.component)return u.component<v.component;if(u.model!=v.model)return u.model<v.model;return a<b;});
  struct Candidate{Point plane;std::size_t source;std::vector<std::size_t>contributions;};std::vector<Candidate>candidates;
  for(auto c:sorted){const auto&claim=claims[c];auto found=std::find_if(candidates.begin(),candidates.end(),[&](const auto&candidate){const auto&old=claims[candidate.source];return old.kind==claim.kind&&(claim.kind?old.component==claim.component:old.model==claim.model);});
   if(found==candidates.end())candidates.push_back({claim.plane,c,{c}});else{if(found->plane!=claim.plane)throw std::logic_error("Same immutable source/cell received inconsistent original geometry");found->contributions.push_back(c);}}
  stats.unique_model_cells+=candidates.size();std::vector<Point>planes;std::vector<unsigned char>fallback;
  for(const auto&c:candidates){planes.push_back(c.plane);fallback.push_back(claims[c.source].kind==0);}
  std::vector<FixedMeasuredSample>samples;for(I x=xy.x-1;x<=xy.x+1;++x)for(I y=xy.y-1;y<=xy.y+1;++y){const auto found=columns.find({x,y});if(found==columns.end())continue;
   for(auto row:found->second.rows)if(row<original_rows&&std::abs(normals[row][2])>=.8)samples.push_back({row,raw[row],normals[row]});}
  const auto resolved=resolveFixedMeasuredAnchors(planes,samples,xy.x,xy.y,index.r,fallback);std::vector<std::size_t>owners;
  for(const auto&anchor:resolved.anchors){const auto&chosen=claims[candidates[anchor.candidate].source];const auto id=index.create(xy,chosen.plane);auto&site=index.sites[id];
   site.plane=chosen.plane;site.model=chosen.model;site.component=chosen.component;site.anchor=chosen.anchor;site.interval=chosen.interval;
   site.fixed_measured_anchor=true;site.measured_models=anchor.members.size();site.measured_score={{double(anchor.common_rows.size()),double(anchor.band_support),anchor.median_absolute_residual}};
   ++stats.measured_clusters;stats.evidence_clusters+=!anchor.common_rows.empty();stats.fallback_clusters+=anchor.common_rows.empty();
   stats.common_RAW_rows+=anchor.common_rows.size();stats.selected_support_rows+=anchor.band_support;stats.own_RAW_rows+=anchor.own_rows.size();stats.independent_RAW_rows+=anchor.independent_rows.size();
   if(anchor.median_absolute_residual>=0)stats.maximum_selected_median_absolute_residual=std::max(stats.maximum_selected_median_absolute_residual,anchor.median_absolute_residual);
   for(auto row:anchor.common_rows){std::uint64_t mask=1;if(std::find(anchor.own_rows.begin(),anchor.own_rows.end(),row)!=anchor.own_rows.end())mask|=2;if(std::find(anchor.independent_rows.begin(),anchor.independent_rows.end(),row)!=anchor.independent_rows.end())mask|=4;site.raw_support.push_back({row,mask});}
   for(auto member:anchor.members)for(auto c:candidates[member].contributions){const auto&claim=claims[c];MeasuredSource source;source.plane=claim.plane;source.model=claim.model;source.component=claim.component;source.anchor=claim.anchor;source.interval=claim.interval;source.kind=claim.kind;
    source.next=index.sites[id].source_head;index.sites[id].source_head=index.sources.size();index.sources.push_back(source);index.contribution(id,claim.evidence,claim.area,claim.full,claim.parts);}
   owners.push_back(id);
  }
  stats.noncarrying_models+=resolved.alternatives.size();for(const auto&alternative:resolved.alternatives){const auto id=owners.at(alternative.anchor);
   for(auto c:candidates[alternative.candidate].contributions){const auto&claim=claims[c];MeasuredSource source;source.plane=claim.plane;source.model=claim.model;source.component=claim.component;source.anchor=claim.anchor;source.interval=claim.interval;source.kind=claim.kind;
    source.next=index.sites[id].alternative_head;index.sites[id].alternative_head=index.alternatives.size();index.alternatives.push_back(source);index.archived.push_back({xy,claim,1});
    // Rejecting a redundant height fit must not also discard its finite
    // executed XY. Compatible evidence belongs to the already chosen height.
    if(claim.kind==1&&fixedMeasuredCompatible(index.sites[id].plane,claim.plane,xy.x,xy.y,index.r)){
     index.contribution(id,claim.evidence,claim.area,claim.full,claim.parts);index.archived.back().xy_donated=true;
    }
   }}
  for(auto candidate:resolved.unsupported_XY_only)for(auto c:candidates[candidate].contributions)index.archived.push_back({xy,claims[c],2});
  claims.clear();claims.shrink_to_fit();
  if(++completed_columns%100000==0)std::cerr<<"ANCHOR_COLUMNS_END columns="<<completed_columns<<" sites="<<index.sites.size()<<" sources="<<index.sources.size()<<'\n';
 }
 index.pending.clear();index.pending.rehash(0);return stats;
}
bool hasOriginalRAWSupport(XY xy,const Point&plane,const Columns&columns,const std::vector<Point>&raw,const std::vector<Point>&normals,std::size_t original_rows,std::size_t* witness=nullptr){
 const double pl=std::sqrt(1+plane[0]*plane[0]+plane[1]*plane[1]);for(I x=xy.x-1;x<=xy.x+1;++x)for(I y=xy.y-1;y<=xy.y+1;++y){const auto found=columns.find({x,y});if(found==columns.end())continue;
  for(auto row:found->second.rows){if(row>=original_rows||std::abs(normals[row][2])<.8)continue;const auto&q=raw[row];const auto&n=normals[row];const double nl=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
   if(std::abs(q[2]-height(plane,q[0],q[1]))<=.065&&nl>0&&std::abs(-plane[0]*n[0]-plane[1]*n[1]+n[2])>=.94*nl*pl){if(witness)*witness=row;return true;}}}
 return false;
}
std::int64_t signedId(std::size_t id){
  if(id==absent)return -1;
  if(id>std::size_t(std::numeric_limits<std::int64_t>::max()))throw std::overflow_error("Origin identity is not representable");
  return std::int64_t(id);
}

// Inference has its own namespace. A finite executed patch may use measured
// evidence elsewhere on the SAME continuous walk, but it never becomes a new
// measurement or an anchor for another patch. Original pose Z is only a shape
// proposal: retain it if a frozen measured plane agrees over the whole patch;
// otherwise use the actual measured plane, including its absolute height.
Json::Value bindExecutedDomains(SiteIndex&index,const tgs::WalkSurface&walk,
 const Columns&columns,const std::vector<Point>&raw,const std::vector<Point>&normals,
 std::size_t original_rows,double max_segment,unified_surface::SurfaceModel&model,
 const std::vector<SiteIndex::Archived>&deferred_execution_xy){
 using namespace unified_surface;Json::Value report;std::size_t spatial_reoriented=0;
 struct Anchor{Point plane,xyz;std::size_t kind,source,interval,row;double arc;};
 std::vector<double>arc(walk.path.size(),0);std::vector<std::size_t>breaks(walk.path.size(),0);
 for(std::size_t i=1;i<walk.path.size();++i){const double d=std::hypot(walk.path[i][0]-walk.path[i-1][0],walk.path[i][1]-walk.path[i-1][1]);arc[i]=arc[i-1]+d;breaks[i]=breaks[i-1]+(d>max_segment);}
 std::vector<Anchor>anchors;std::map<std::array<std::size_t,3>,std::size_t>seen;
 const auto measured_limit=index.sites.size();
 for(std::size_t id=0;id<measured_limit;++id){const auto&site=index.sites[id];
  for(auto s=site.source_head;s!=absent;s=index.sources[s].next){const auto&source=index.sources[s];
   if(source.interval+1>=walk.path.size()||source.interval==absent)continue;
   const auto original=source.kind?source.component:source.model;
   const std::array<std::size_t,3>key{{source.kind,original,source.interval}};if(seen.count(key))continue;
   std::size_t row=absent;if(!hasOriginalRAWSupport(site.xy,source.plane,columns,raw,normals,original_rows,&row))continue;
   const auto&a=walk.path[source.interval];const auto&b=walk.path[source.interval+1];
   const double dx=b[0]-a[0],dy=b[1]-a[1],d2=dx*dx+dy*dy;
   const double t=d2>1e-20?std::max(0.,std::min(1.,((raw[row][0]-a[0])*dx+(raw[row][1]-a[1])*dy)/d2)):0.;
   Point q{{a[0]+t*dx,a[1]+t*dy,0}};
   // A far off-path floor cannot assign a height to this executed passage.
   if(std::hypot(raw[row][0]-q[0],raw[row][1]-q[1])>.70)continue;
   q[2]=height(source.plane,q[0],q[1]);seen[key]=anchors.size();
   anchors.push_back({source.plane,q,source.kind,original,source.interval,row,arc[source.interval]+t*std::sqrt(d2)});
  }
 }
 std::vector<std::size_t>ordered(anchors.size());std::iota(ordered.begin(),ordered.end(),0);
 std::sort(ordered.begin(),ordered.end(),[&](auto a,auto b){return anchors[a].arc!=anchors[b].arc?anchors[a].arc<anchors[b].arc:a<b;});
 std::map<std::size_t,std::size_t>bindings;std::size_t unresolved=0,shape_kept=0,corrected=0,cells=0,merged=0;
 std::array<std::size_t,3>mode_counts{{0,0,0}};
 const double radius=std::max(1.0, model.config.executed_anchor_radius);
 for(std::size_t entry_id=0;entry_id<index.archived.size()+deferred_execution_xy.size();++entry_id){
  const auto&entry=entry_id<index.archived.size()?index.archived[entry_id]:deferred_execution_xy[entry_id-index.archived.size()];
  if(entry.xy_donated)continue;const auto&claim=entry.source;
  if(claim.kind!=1||claim.component>=walk.patches.size()||claim.interval>=walk.path.size())continue;
  const auto patch_id=claim.component;auto cached=bindings.find(patch_id);
  if(cached==bindings.end()){
   const auto&patch=walk.patches[patch_id];const auto bounds=patch.domain.bounds();
   const auto iv=claim.interval;const double target=patch.kind=="recorded_walk_node"||iv+1>=arc.size()?arc[iv]:.5*(arc[iv]+arc[iv+1]);
   std::size_t chosen=absent;double best=INFINITY,discrepancy=INFINITY,gradient=INFINITY;bool keep=false;
   auto first=std::lower_bound(ordered.begin(),ordered.end(),target-radius,[&](auto id,double s){return anchors[id].arc<s;});
   for(auto at=first;at!=ordered.end()&&anchors[*at].arc<=target+radius;++at){const auto&a=anchors[*at];
    if(breaks[a.interval]!=breaks[iv])continue;
    double delta=0;for(int k=0;k<4;++k){const double x=bounds[(k&1)?2:0],y=bounds[(k&2)?3:1];delta=std::max(delta,std::abs(height(claim.plane,x,y)-height(a.plane,x,y)));}
    const double slope=std::hypot(claim.plane[0]-a.plane[0],claim.plane[1]-a.plane[1]);
    const bool consistent=delta<=.12&&slope<=.15;const bool same_patch=a.kind==1&&a.source==patch_id;
    const double score=std::abs(a.arc-target);
    // A directly witnessed original patch has first priority. Otherwise the
    // finite measured-consistency test dominates distance, never max/min Z.
    const int rank=same_patch?0:consistent?1:2;
    const int oldrank=chosen==absent?3:(anchors[chosen].kind==1&&anchors[chosen].source==patch_id)?0:keep?1:2;
    if(rank<oldrank||(rank==oldrank&&score<best)){
     chosen=*at;best=score;discrepancy=delta;gradient=slope;keep=same_patch||consistent;
    }
   }
   if(chosen==absent){bindings[patch_id]=absent;++unresolved;continue;}
   std::size_t right=chosen;int mode=keep?0:1;Point bound=keep?claim.plane:anchors[chosen].plane;
   // In an interior scan gap, a stair plane must not be extended indefinitely
   // onto the landing. Transport measured-minus-walk residuals along arc
   // length; preserve the bounded executed shape between the observations.
   // Endpoint extrapolation uses measured geometry, correcting startup Z.
   if(!keep&&iv>0&&iv+1<walk.path.size()){
    std::size_t left=absent,after=absent;double ld=INFINITY,rd=INFINITY;
    for(auto at=first;at!=ordered.end()&&anchors[*at].arc<=target+radius;++at){const auto&a=anchors[*at];
     if(breaks[a.interval]!=breaks[iv]||a.kind!=1)continue;
     if(a.arc<=target&&target-a.arc<ld){left=*at;ld=target-a.arc;}
     if(a.arc>=target&&a.arc-target<rd){after=*at;rd=a.arc-target;}
    }
    if(left!=absent||after!=absent){if(left==absent)left=after;if(after==absent)after=left;chosen=left;right=after;
     const auto&l=anchors[left];const auto&rr=anchors[after];
     auto residual=[&](const Anchor&a){const auto interval=a.interval;const double span=arc[interval+1]-arc[interval];
      const double t=span>1e-20?(a.arc-arc[interval])/span:0.;
      return a.xyz[2]-(walk.path[interval][2]+t*(walk.path[interval+1][2]-walk.path[interval][2]));};
     const double span=rr.arc-l.arc,t=span>1e-20?std::max(0.,std::min(1.,(target-l.arc)/span)):0.;
     bound=claim.plane;bound[2]+=(1-t)*residual(l)+t*residual(rr);mode=2;
     best=std::max(std::abs(l.arc-target),std::abs(rr.arc-target));
    }
   }
   if(mode==2&&walk.ground_report["geometry_density_split_applied"].asBool()){
    const auto&a=anchors[chosen];const auto&b=anchors[right];
    const double anchor_span=b.arc-a.arc,t=anchor_span>1e-20?std::max(0.,std::min(1.,(target-a.arc)/anchor_span)):0.;
    Point measured;for(int k=0;k<3;++k)measured[k]=(1-t)*a.plane[k]+t*b.plane[k];
    const auto stable=spatial_trend::estimate(walk.path,arc,breaks,iv,target,index.r,measured);
    const double original_grade=std::hypot(bound[0],bound[1]);
    const double gradient_change=std::hypot(bound[0]-stable.gradient[0],bound[1]-stable.gradient[1]);
    const double interval_length=iv+1<arc.size()?arc[iv+1]-arc[iv]:0.;
    const double previous_length=iv>0?arc[iv]-arc[iv-1]:interval_length;
    const double lever=patch.kind=="recorded_walk_node"?std::min(previous_length,interval_length):interval_length;
    // A physically long stair interval can carry a real grade; never flatten
    // it merely because that grade exceeds the independent-floor threshold.
    if(original_grade>std::sqrt(3.)&&gradient_change>.15){
     Point centre=walk.path[iv];if(patch.kind!="recorded_walk_node"&&iv+1<walk.path.size())
      for(int k=0;k<3;++k)centre[k]=.5*(walk.path[iv][k]+walk.path[iv+1][k]);
     auto measuredResidual=[&](const auto& anchor){const auto j=anchor.interval;const double span=arc[j+1]-arc[j];
      const double u=span>1e-20?(anchor.arc-arc[j])/span:0.;
      return anchor.xyz[2]-(walk.path[j][2]+u*(walk.path[j+1][2]-walk.path[j][2]));};
     const double residual=(1-t)*measuredResidual(a)+t*measuredResidual(b);
     // Every ill-conditioned sub-patch on this interval receives the SAME
     // spatial trend and measured absolute-height residual. Retaining each
     // unstable proposal's individual intercept would preserve its noise as
     // an artificial layer, even after its slope had been corrected.
     const double z=stable.fitted?stable.z+residual:height(measured,centre[0],centre[1]);
     const double shift=z-height(bound,centre[0],centre[1]);
     bound[0]=stable.gradient[0];bound[1]=stable.gradient[1];bound[2]=z-bound[0]*centre[0]-bound[1]*centre[1];
     ++spatial_reoriented;
    }
   }
   const auto&a=anchors[chosen];const auto&b=anchors[right];const auto binding=model.walk_binding_planes.size();
   model.walk_binding_planes.push_back(bound);model.walk_binding_anchor_planes.push_back(a.plane);model.walk_binding_anchor_xyz.push_back(a.xyz);
   model.walk_binding_sources.push_back({signedId(patch_id),signedId(a.kind),signedId(a.source),signedId(a.interval),signedId(a.row),signedId(a.interval)});
   model.walk_binding_right_planes.push_back(b.plane);model.walk_binding_right_xyz.push_back(b.xyz);
   model.walk_binding_right_sources.push_back({signedId(patch_id),signedId(b.kind),signedId(b.source),signedId(b.interval),signedId(b.row),signedId(b.interval)});
   model.walk_binding_metrics.push_back({best,discrepancy,gradient,double(mode)});
   ++mode_counts[mode];
   bindings[patch_id]=binding;cached=bindings.find(patch_id);shape_kept+=keep;corrected+=!keep;
  }
  const auto binding=cached->second;if(binding==absent)continue;const auto&plane=model.walk_binding_planes[binding];
  auto position=index.first.find(entry.xy);std::size_t owner=absent;double best=INFINITY;
  if(position!=index.first.end())for(auto j=position->second;j!=absent;j=index.sites[j].next){const auto&site=index.sites[j];
   bool compatible=fixedMeasuredCompatible(site.plane,plane,entry.xy.x,entry.xy.y,index.r);
   if(!site.fixed_measured_anchor&&site.interval!=absent&&claim.interval!=absent&&
      std::max(site.interval,claim.interval)-std::min(site.interval,claim.interval)<=1){
    const auto a=planeCellHeights(site.plane,entry.xy.x,entry.xy.y,index.r),b=planeCellHeights(plane,entry.xy.x,entry.xy.y,index.r);
    compatible=std::abs(a.centre-b.centre)<=.10;
    for(int k=0;k<4;++k)compatible=compatible&&std::abs(a.corners[k]-b.corners[k])<=.12;
   }
   if(!compatible)continue;
   const double delta=std::abs(height(site.plane,(entry.xy.x+.5)*index.r,(entry.xy.y+.5)*index.r)-height(plane,(entry.xy.x+.5)*index.r,(entry.xy.y+.5)*index.r));
   if(delta<best){owner=j;best=delta;}
  }
  if(owner==absent){owner=index.create(entry.xy,plane);index.sites[owner].interval=claim.interval;}else ++merged;
  index.contribution(owner,claim.evidence|BoundedCompletion,claim.area,claim.full,claim.parts);
  MeasuredSource source;source.kind=2;source.component=binding;source.interval=claim.interval;source.plane=plane;
  source.next=index.sites[owner].source_head;index.sites[owner].source_head=index.sources.size();index.sources.push_back(source);++cells;
 }
 report["ill_conditioned_dense_inferred_patches_replaced"]=Json::UInt64(spatial_reoriented);
 report["original_measured_anchors"]=Json::UInt64(anchors.size());report["inferred_patch_bindings"]=Json::UInt64(model.walk_binding_planes.size());
 report["consistent_original_shapes_retained"]=Json::UInt64(shape_kept);report["measured_plane_height_corrections"]=Json::UInt64(mode_counts[1]);
 report["interior_measured_residual_transports"]=Json::UInt64(mode_counts[2]);
 report["unresolved_patches"]=Json::UInt64(unresolved);report["finite_cell_contributions"]=Json::UInt64(cells);report["merged_into_existing_carriers"]=Json::UInt64(merged);
 report["maximum_walk_arc_distance_m"]=radius;report["maximum_witness_path_XY_distance_m"]=.70;
 report["whole_patch_measured_consistency_m"]=.12;report["whole_patch_gradient_consistency"]=.15;
 report["interior_gap_height_policy"]="original_measured_minus_walk_residual_interpolated_on_same_original_walk";
 report["inferred_near_height_merge_policy"]="adjacent_walk_only_fixed_inferred_reference_.10_centre_.12_corners_no_measured_anchor_relaxation";
 report["compatible_noncarrying_executed_XY_domains_retained"]=Json::UInt64(std::count_if(index.archived.begin(),index.archived.end(),[](const auto&a){return a.xy_donated;}));
 report["valid_walk_XY_contributions_restored_after_height_hypothesis_rejection"]=Json::UInt64(deferred_execution_xy.size());
 report["restored_XY_grants_catalog_or_measured_anchor_authority"]=false;
 report["new_inference_grants_measured_authority"]=false;report["pose_Z_is_absolute_height_authority"]=false;
 report["XY_domain_extended"]=false;report["inference_kind"]=2;return report;
}
#include "joint_carriers.hpp"
#include "executed_support_side.hpp"
} // namespace

BuildResult buildGround(const unified_surface::EvidenceInput& input,const Config& cfg){
  using namespace unified_surface;namespace om=tgs::observed_models;
  using Clock=std::chrono::steady_clock;const auto began=Clock::now();auto mark=began;
  auto tick=[&](){const auto now=Clock::now();const double seconds=std::chrono::duration<double>(now-mark).count();mark=now;return seconds;};
  if(input.raw.empty()||input.trajectory.size()<2||!std::isfinite(cfg.resolution)||cfg.resolution<=0||cfg.threads<1)
    throw std::invalid_argument("Immutable ground needs complete finite inputs and positive resolution");
  BuildResult result;result.model.config=cfg;auto& report=result.diagnostics;const double r=cfg.resolution;
  tgs::GroundPriorConfig gp_cfg;
  gp_cfg.sensor_height = cfg.sensor_height;
  gp_cfg.threads = cfg.threads;
  gp_cfg.enable_dp = cfg.enable_dp_ground_prior;
  gp_cfg.adapt_clearance = cfg.adapt_sensor_height_prior;
  if (cfg.enable_dp_ground_prior) {
    gp_cfg.min_clearance = cfg.ground_min_clearance;
    gp_cfg.max_clearance = cfg.ground_max_clearance;
    gp_cfg.plane_radius = cfg.ground_plane_radius;
    gp_cfg.max_step = cfg.max_step;
    gp_cfg.surface_slope_max = cfg.ground_surface_slope_max;
    gp_cfg.plane_max_residual = cfg.ground_plane_max_residual;
    gp_cfg.normal_radius = cfg.normal_radius;
    gp_cfg.resolution = cfg.resolution;
    gp_cfg.dp_max_gap_distance = cfg.ground_dp_max_gap_distance;
    gp_cfg.dp_max_step_xy = cfg.ground_dp_max_step_xy;
    gp_cfg.dp_max_grade = cfg.ground_dp_max_grade;
  } else {
    gp_cfg.min_clearance = 0.15;
    gp_cfg.max_clearance = 1.20;
    gp_cfg.plane_radius = 1.20;
    gp_cfg.max_step = 0.20;
    gp_cfg.surface_slope_max = 0.70;
    gp_cfg.plane_max_residual = 0.06;
    gp_cfg.normal_radius = 0.0;
    gp_cfg.resolution = 0.10;
  }
  const auto prior=tgs::prepareGroundPrior(input.raw,input.trajectory,gp_cfg,
                                           input.ground.empty()?nullptr:&input.ground);
  report["ground_prior_seconds"]=tick();report["ground_prior_measured"]=Json::UInt64(prior.measured);
  report["ground_prior_fallback_poses"]=Json::UInt64(std::count(prior.used_fallback.begin(),prior.used_fallback.end(),true));
  report["ground_prior_effective_sensor_height_m"]=prior.effective_sensor_height;
  std::size_t verified=0;tgs::Cloud extended_support;
  if(!input.ground.empty())extended_support=tgs::composeTerrainObservations(input.raw,input.ground,&verified);
  // With one PCD the composition is the exact ordered original cloud. No
  // auxiliary query, deduplication tree or second point buffer can change it.
  const auto& support=input.ground.empty()?input.raw:extended_support;
  auto normals=tgs::estimateNormals(support,32,cfg.threads);
  report["normal_seconds"]=tick();report["composed_support_rows"]=Json::UInt64(support.size());
  report["raw_verified_derived_ground_rows"]=Json::UInt64(verified);
  if(normals.size()!=support.size())throw std::runtime_error("Unaligned independent ground evidence");
  const auto& obstacles=input.obstacles.empty()?input.raw:input.obstacles;
  tgs::WalkParameters walk_config;
  walk_config.minimum_width=cfg.walk_minimum_width;
  walk_config.padding=cfg.walk_padding;
  walk_config.sensor_height=prior.effective_sensor_height;
  walk_config.height_correction=cfg.walk_height_correction;
  walk_config.maximum_source_step=cfg.walk_max_source_step;
  walk_config.maximum_source_grade=cfg.walk_max_source_grade;
  walk_config.maximum_source_height_step=cfg.walk_max_source_height_step;
  walk_config.lateral_search=cfg.walk_lateral_search;
  walk_config.observation_window=cfg.walk_observation_window;
  walk_config.lateral_gap=cfg.walk_lateral_gap;
  walk_config.body_bottom=cfg.obstacle_min;
  walk_config.body_top=cfg.obstacle_max;
  walk_config.stair_max_span = cfg.walk_stair_max_span;
  walk_config.stair_max_shift = cfg.walk_stair_max_shift;
  walk_config.stair_min_flank_rise = cfg.walk_stair_min_flank_rise;
  walk_config.stair_witness_width = cfg.walk_stair_witness_width;
  walk_config.stair_witness_dz = cfg.walk_stair_witness_dz;
  walk_config.stair_min_normal_z = cfg.walk_stair_min_normal_z;
  walk_config.stair_min_samples = cfg.walk_stair_min_samples;
  walk_config.stair_min_lateral = cfg.walk_stair_min_lateral;
  walk_config.dense_stair_filter = cfg.walk_dense_stair_filter;
  walk_config.dense_stair_window = cfg.walk_dense_stair_window;
  walk_config.dense_stair_max_step = cfg.walk_dense_stair_max_step;
  walk_config.dense_stair_min_rise = cfg.walk_dense_stair_min_rise;
  walk_config.dense_stair_max_error = cfg.walk_dense_stair_max_error;
  walk_config.dense_stair_residual = cfg.walk_dense_stair_residual;
  walk_config.enable_stair_bridge=cfg.walk_enable_stair_bridge;
  walk_config.stair_window_max_grade=cfg.walk_stair_window_max_grade;
  walk_config.stair_max_single_step_dz=cfg.walk_stair_max_single_step_dz;
  auto split=tgs::keyframe_authority::construct(support,normals,obstacles,input.trajectory,prior.points,walk_config);
  auto walk=std::move(split.geometry);result.authority_path=std::move(split.authority);
  result.ground_path=walk.path;report["recorded_walk_ground"]=walk.ground_report;
  report["recorded_walk_validation_seconds"]=tick();
  Columns columns;columns.reserve(support.size()/6+1);
  for(std::size_t row=0;row<support.size();++row){const auto& p=support[row];
    for(double value:p)if(!std::isfinite(value))throw std::invalid_argument("Nonfinite original support");
    columns[{coordinate(p[0],r),coordinate(p[1],r)}].rows.push_back(row);}
  struct Reference {Point plane;double length=0;};std::map<std::size_t,Reference> references;
  for(std::size_t i=0;i+1<walk.path.size();++i){const auto& a=walk.path[i];const auto& b=walk.path[i+1];
    const double d=std::hypot(b[0]-a[0],b[1]-a[1]);
    if(i>=walk.valid_intervals.size()||!walk.valid_intervals[i]||d<1e-5||d>cfg.trajectory_max_segment)continue;
    references.emplace(i,Reference{trajectoryPlane(a,b,columns,support,normals,r,cfg.support_band),d});}
  report["trajectory_fit_seconds"]=tick();
  std::vector<std::pair<std::size_t,Point>> effective,deferred_walk_XY;std::vector<om::CorePatch> cores;
  std::size_t fallback=0,skipped=0;
  for(std::size_t p=0;p<walk.patches.size();++p){const auto& patch=walk.patches[p];Point plane=patch.plane;
    bool finite=true;for(double v:plane)finite=finite&&std::isfinite(v);
    if(patch.core&&(!finite||std::hypot(plane[0],plane[1])>.85)){
      const Reference* best=nullptr;
      auto consider=[&](std::size_t interval){auto it=references.find(interval);if(it==references.end())return;
        const auto& candidate=it->second;for(double v:candidate.plane)if(!std::isfinite(v))return;
        if(std::hypot(candidate.plane[0],candidate.plane[1])>.85)return;
        if(!best||candidate.length>best->length)best=&candidate;};
      if(patch.kind=="recorded_walk_node"){if(patch.interval)consider(patch.interval-1);consider(patch.interval);}
      else consider(patch.interval);
      if(!best){
       // The original walk gate permits a grade PLUS a bounded step. A
       // rejected single affine-height hypothesis cannot erase that finite
       // executed XY. Defer only its original domain, with no catalog seed,
       // measurement anchor or new independent height authority.
       bool valid=false;
       if(patch.kind=="recorded_walk_node")valid=(patch.interval&&patch.interval-1<walk.valid_intervals.size()&&walk.valid_intervals[patch.interval-1])||
         (patch.interval<walk.valid_intervals.size()&&walk.valid_intervals[patch.interval]);
       else valid=patch.interval<walk.valid_intervals.size()&&walk.valid_intervals[patch.interval];
       if(finite&&valid)deferred_walk_XY.push_back({p,plane});
       ++skipped;continue;
      }plane=best->plane;++fallback;
    }
    effective.push_back({p,plane});
    if(patch.core){bool valid=false;
      if(patch.kind=="recorded_walk_node")valid=(patch.interval&&patch.interval-1<walk.valid_intervals.size()&&walk.valid_intervals[patch.interval-1])||
        (patch.interval<walk.valid_intervals.size()&&walk.valid_intervals[patch.interval]);
      else valid=patch.interval<walk.valid_intervals.size()&&walk.valid_intervals[patch.interval];
      cores.push_back({patch.interval,plane,patch.triangles,valid});}
  }
  VerifiedGroundEvidence verified_evidence;
  if(!input.ground.empty())verified_evidence=prepareVerifiedGroundEvidence(input.raw,input.ground,support,normals,cfg.threads);
  const auto& model_normals=input.ground.empty()?normals:verified_evidence.model_normals;
  report["verified_ground_evidence_seconds"]=tick();
  report["verified_ground_input_rows"]=Json::UInt64(verified_evidence.verified_input_rows);
  report["verified_ground_matched_original_raw_rows"]=Json::UInt64(verified_evidence.matched_raw_prefix_rows);
  report["verified_ground_normal_rows_repaired"]=Json::UInt64(verified_evidence.repaired_normal_rows);
  report["verified_ground_exact_seed_rows"]=Json::UInt64(verified_evidence.seed_rows.size());
  om::BuildOptions options;options.global_ground=true;options.threads=cfg.threads;
  options.verified_ground_seed_rows=std::move(verified_evidence.seed_rows);
  std::vector<unsigned char> verified_seed_mask(support.size(),0);
  for(auto row:options.verified_ground_seed_rows)verified_seed_mask[row]=1;
  std::cerr<<"IMMUTABLE_MODELS_BEGIN support="<<support.size()<<" cores="<<cores.size()<<'\n';
  auto catalog=om::buildObservedModels(support,model_normals,walk.path,cores,options);
  report["independent_models_seconds"]=tick();
  const auto& cs=catalog.statistics;
  report["exact_height_disjoint_direct_core_triangles"]=Json::UInt64(cs.direct_height_disjoint_core_triangles);
  report["independent_model_stage_seconds"]["input_and_seed_bins"]=cs.seed_input_seconds;
  report["independent_model_stage_seconds"]["fit_models"]=cs.seed_fit_seconds;
  report["independent_model_stage_seconds"]["finite_measured_domains"]=cs.domain_seconds;
  report["independent_model_stage_seconds"]["components_and_seed_proximity"]=cs.component_seconds;
  report["independent_model_stage_seconds"]["direct_executed_ground_contact"]=cs.direct_authority_seconds;
  report["independent_model_stage_seconds"]["measured_ground_propagation"]=cs.propagation_seconds;
  report["independent_models"]=Json::UInt64(catalog.models.size());report["independent_components"]=Json::UInt64(catalog.components.size());
  report["direct_original_anchors"]=Json::UInt64(catalog.anchors.size());
  report["model_seed_bins"]=Json::UInt64(cs.seed_bins);report["model_seed_fit_attempts"]=Json::UInt64(cs.seed_fit_attempts);
  report["model_seed_fits_accepted"]=Json::UInt64(cs.seed_fits_accepted);report["plane_index_queries"]=Json::UInt64(cs.plane_index_queries);
  report["complete_model_rows"]=Json::UInt64(cs.complete_model_rows);report["finite_domain_builds"]=Json::UInt64(cs.domain_builds);
  report["finite_domain_cache_hits"]=Json::UInt64(cs.domain_cache_hits);
  report["same_sheet_admissions"]=Json::UInt64(cs.same_sheet_admissions);report["real_seam_admissions"]=Json::UInt64(cs.seam_admissions);
  report["verified_ground_normal_correction_restored"]=true;
  report["frozen_context_retention_restored"]=cs.frozen_context_retention_restored;
  std::cerr<<"IMMUTABLE_MODELS_END models="<<catalog.models.size()<<" components="<<catalog.components.size()<<" seconds="<<report["independent_models_seconds"].asDouble()<<'\n';
  std::vector<unsigned char>underside(catalog.components.size(),0);
  if(walk.ground_report.get("geometry_density_split_applied",false).asBool())
    underside=surface_side::review(catalog,support,input.trajectory,cfg.threads,report["surface_side_review"]);
  report["surface_side_review_seconds"]=tick();
  // Freeze negative ground-role evidence before reconstruction. Otherwise
  // an underside removed from the measured catalog is immediately resurrected
  // by a recorded patch whose ground association selected those same returns.
  std::unordered_map<XY,std::vector<Point>,Hash>underside_columns;
  std::vector<unsigned char>top_observed(catalog.components.size(),0);
  for(const auto&row:report["surface_side_review"]["components"]){const auto c=row["component"].asUInt64();if(c<top_observed.size()&&row["above_only"].asUInt64()>=3)top_observed[c]=1;}
  for(size_t c=0;c<catalog.components.size();++c)if(underside[c]){const auto&component=catalog.components[c];const auto&m=catalog.models[component.model_id];
   const auto raster=tgs::measured_domain::rasterizeFiniteDomainBoundaryCellCover(*m.domain,component.face_ids,r,nullptr);
   for(const auto&cell:raster.cells)underside_columns[{cell.x,cell.y}].push_back(m.plane);
  }
  auto undersideGround=[&](XY xy,const Point&plane){auto found=underside_columns.find(xy);if(found==underside_columns.end())return false;
   for(const auto&negative:found->second){bool same=true;for(int k=0;k<4;++k){const double x=(xy.x+(k&1))*r,y=(xy.y+(k>>1))*r;
     same=same&&std::abs(height(plane,x,y)-height(negative,x,y))<=.10;}if(same)return true;}return false;};
  report["underside_domain_index_seconds"]=tick();
  SiteIndex index(r);std::size_t core_count=0,band_count=0;
  for(int pass=0;pass<2;++pass)for(const auto& item:effective){const auto& patch=walk.patches[item.first];
    if((pass==0&&!patch.core)||(pass==1&&(patch.core||patch.kind!="observed_lateral_band")))continue;
    const auto bounds=patch.domain.bounds();
    for(I x=coordinate(bounds[0],r);x<=coordinate(bounds[2],r);++x)for(I y=coordinate(bounds[1],r);y<=coordinate(bounds[3],r);++y){
      const auto box=tgs::Geometry::box(x*r,y*r,(x+1)*r,(y+1)*r);if(!patch.domain.intersects(box))continue;
      const bool full=patch.domain.covers(box);std::vector<tgs::Geometry> parts;double area=r*r;
      if(!full){auto part=patch.domain.intersection(box);area=part.area();if(!(area>1e-12))continue;parts.push_back(std::move(part));}
      const std::uint32_t evidence=patch.core?TrajectorySupport:ObservedBandSupport|BoundedCompletion;
      index.add({x,y},item.second,evidence,area,full,parts,absent,item.first,absent,patch.interval);
      if(patch.core)++core_count;else ++band_count;
    }
  }
  report["walk_domain_output_seconds"]=tick();report["walk_core_cell_contributions"]=Json::UInt64(core_count);
  report["walk_band_cell_contributions"]=Json::UInt64(band_count);
  std::size_t admitted=0,full_cells=0,partial_cells=0,boundary_candidates=0;
  std::size_t local_height_corrections=0;double maximum_local_height_correction=0;
  std::size_t compressed_components=0,compression_fallbacks=0,direct_boundary_components=0,uncompressed_faces=0,compressed_faces=0;
  double compression_seconds=0;Json::Value compression_reasons(Json::objectValue);
  auto field_authority=std::make_unique<FieldAuthority>(catalog,cores,support,normals,input.raw.size(),&verified_seed_mask);
  report["field_context_index_seconds"]=tick();
  std::size_t contextual_components=0,contextual_cells=0,context_rejected_cells=0,represented_cells=0,lower_ground_veto_cells=0;
  std::vector<std::vector<FieldCellXY>> same_model_support(catalog.models.size());
  std::unordered_map<XY,std::vector<Point>,Hash>original_coverage;
  auto output_stage_mark=Clock::now();
  for(const auto&entry:index.pending)for(const auto&source:entry.second)
    if(hasOriginalRAWSupport(entry.first,source.plane,columns,support,model_normals,input.raw.size()))original_coverage[entry.first].push_back(source.plane);
  auto originallyRepresented=[&](XY xy,const Point&plane){const auto found=original_coverage.find(xy);if(found==original_coverage.end())return false;
    for(const auto&old:found->second){bool compatible=true;for(int k=0;k<4;++k){const double x=(xy.x+(k&1))*r,y=(xy.y+(k>>1))*r;compatible=compatible&&std::abs(height(plane,x,y)-height(old,x,y))<=.12;}if(compatible)return true;}return false;};
  auto represented=[&](XY xy,const Point& plane,std::size_t original_limit){
    const auto found=index.first.find(xy);if(found==index.first.end())return false;
    for(auto j=found->second;j!=absent;j=index.sites[j].next){if(j>=original_limit)continue;
      const auto& old=index.sites[j];bool compatible=true;
      for(int k=0;k<4;++k){const double x=(xy.x+(k&1))*r,y=(xy.y+(k>>1))*r;
        compatible=compatible&&std::abs(height(plane,x,y)-height(old.plane,x,y))<=.12;}
      if(compatible)return true;
    }return false;};
  auto lowerGround=[&](XY xy,const Point& plane){
    // Only lower ORIGINAL nearly horizontal measured returns contradict a
    // proposed added layer. Upper returns belong to obstacle projection and
    // must never delete the genuine floor beneath a table or railing.
    const auto found=columns.find(xy);if(found==columns.end())return false;
    for(auto row:found->second.rows){if(row>=input.raw.size()||std::abs(normals[row][2])<.85)continue;
      const auto&p=support[row];const double delta=p[2]-height(plane,p[0],p[1]);
      if(delta<-.12&&delta>=-.8)return true;
    }return false;};
  report["finite_domain_output_detail_seconds"]["original_ground_coverage"]=std::chrono::duration<double>(Clock::now()-output_stage_mark).count();output_stage_mark=Clock::now();
  // Context decisions consult only the immutable catalog/RAW/walk index, never
  // the growing output. Preserve their old two-pass order, then prepare only
  // numeric raster payloads concurrently and commit in that SAME old order.
  struct Choice{std::size_t component,context;};std::vector<Choice>choices;
  for(int pass=0;pass<2;++pass)for(std::size_t c=0;c<catalog.components.size();++c){const auto& component=catalog.components[c];
    if(underside[c])continue;if((pass==0&&!component.admitted)||(pass==1&&component.admitted))continue;
    const auto context=component.admitted?absent:field_authority->contextForComponent(c);
    if(!component.admitted&&context==absent)continue;
    choices.push_back({c,context});
  }
  struct PreparedRaster{tgs::measured_domain::RasterResult raster;tgs::measured_domain::BoundaryCompressionStatistics compressed;double seconds=0;std::exception_ptr error;};
  report["finite_domain_output_detail_seconds"]["frozen_context_decisions"]=std::chrono::duration<double>(Clock::now()-output_stage_mark).count();
  const auto shared_index_stats=om::domainIndexStatistics(catalog);
  report["prepared_component_spatial_indexes"]["builds"]=Json::UInt64(shared_index_stats[0]);
  report["prepared_component_spatial_indexes"]["reuses"]=Json::UInt64(shared_index_stats[1]);
  report["prepared_component_spatial_indexes"]["scope"]="only the original selected component face IDs, sorted original query order; shared by seed/anchor/context consumers";
  report["prepared_component_spatial_indexes"]["geometry_or_admission_changed"]=false;
  double raster_prepare_wall=0,raster_commit_wall=0;
  const std::size_t workers=std::size_t(cfg.threads);
  const std::size_t inflight=workers*8;
  for(std::size_t first=0;first<choices.size();first+=inflight){const auto count=std::min(inflight,choices.size()-first);std::vector<PreparedRaster>prepared(count);const auto prepare_began=Clock::now();
   // One bounded in-flight batch; there is no retained whole-map raster cache.
#pragma omp parallel for num_threads(cfg.threads) schedule(dynamic,1)
   for(std::int64_t j=0;j<std::int64_t(count);++j){auto&out=prepared[j];const auto&component=catalog.components[choices[first+j].component];const auto&model=catalog.models[component.model_id];const auto started=Clock::now();
    try{out.raster=tgs::measured_domain::rasterizeFiniteDomainBoundaryCellCover(*model.domain,component.face_ids,r,&out.compressed);}catch(...){out.error=std::current_exception();}
    out.seconds=std::chrono::duration<double>(Clock::now()-started).count();
   }
   raster_prepare_wall+=std::chrono::duration<double>(Clock::now()-prepare_began).count();const auto commit_began=Clock::now();
   for(std::size_t j=0;j<count;++j){if(prepared[j].error)std::rethrow_exception(prepared[j].error);
    const auto c=choices[first+j].component,context=choices[first+j].context;const auto&component=catalog.components[c];const auto&compressed=prepared[j].compressed;const auto&raster=prepared[j].raster;
    if(!component.admitted)++contextual_components;
    ++admitted;const auto& model=catalog.models[component.model_id];
    compressed_components+=compressed.compressed;compression_fallbacks+=!compressed.compressed&&!compressed.direct_source_boundary;direct_boundary_components+=compressed.direct_source_boundary;
    uncompressed_faces+=compressed.source_faces;compressed_faces+=compressed.compressed?compressed.compressed_faces:compressed.source_faces;
    compression_seconds+=compressed.compression_seconds;
    std::cerr<<"MEASURED_COMPONENT_END id="<<c<<" compressed="<<compressed.compressed<<" raster_faces="<<(compressed.compressed?compressed.compressed_faces:compressed.source_faces)<<" cells="<<raster.cells.size()<<" preparation_task_seconds="<<prepared[j].seconds<<'\n';
    if(!compressed.compressed&&!compressed.direct_source_boundary)compression_reasons[compressed.fallback_reason]=Json::UInt64(compression_reasons[compressed.fallback_reason].asUInt64()+1);
    full_cells+=raster.stats.full_interior_cells+raster.stats.full_boundary_cells;partial_cells+=raster.stats.partial_cells;
    boundary_candidates+=raster.stats.boundary_candidate_cells;
    bool verified_seed=false;for(auto row:model.seed_rows)verified_seed=verified_seed||verified_seed_mask[row];
    const std::uint32_t evidence=RawSupport|ObservedChartSupport|(verified_seed?GroundSupport:0);
    for(const auto& cell:raster.cells){std::vector<tgs::Geometry> pieces;
      if(!component.admitted&&!field_authority->compatibleCell(context,model.plane,cell.x,cell.y,r)){++context_rejected_cells;continue;}
      if(!component.admitted&&lowerGround({cell.x,cell.y},model.plane)){++lower_ground_veto_cells;continue;}
      same_model_support[component.model_id].push_back({cell.x,cell.y});
      const auto local_plane=localObservedPlane(model.plane,{cell.x,cell.y},columns,support,model_normals,input.raw.size(),r,local_height_corrections,maximum_local_height_correction);
      if(!component.admitted&&originallyRepresented({cell.x,cell.y},local_plane)){++represented_cells;continue;}
      if(component.admitted)original_coverage[{cell.x,cell.y}].push_back(local_plane);else ++contextual_cells;
      if(!cell.full)pieces=polygonPieces(raster.partial_triangles,cell.triangle_offset,cell.triangle_count);
      index.add({cell.x,cell.y},local_plane,evidence,cell.area,cell.full,pieces,
                component.model_id,c,component.anchor_id,component.walk_interval);
    }
  }raster_commit_wall+=std::chrono::duration<double>(Clock::now()-commit_began).count();}
  report["finite_domain_output_detail_seconds"]["parallel_raster_preparation_wall"]=raster_prepare_wall;
  report["finite_domain_output_detail_seconds"]["ordered_original_commit_wall"]=raster_commit_wall;
  report["raster_preparation"]["workers"]=cfg.threads;
  report["raster_preparation"]["maximum_inflight_components"]=Json::UInt64(inflight);
  report["raster_preparation"]["original_commit_and_context_order_preserved"]=true;
  report["raster_preparation"]["timing_scope"]="finite_domain_output_seconds is wall time; boundary_compression.compression_seconds sums concurrent task durations and must not be added to it";
  report["local_RAW_height_corrections"]=Json::UInt64(local_height_corrections);
  report["maximum_local_RAW_height_correction_m"]=maximum_local_height_correction;
  report["local_RAW_height_correction_immutable_band_m"]=.065;
  report["local_RAW_height_correction_uses_propagated_planes"]=false;
  report["finite_domain_output_seconds"]=tick();report["admitted_model_components"]=Json::UInt64(admitted);
  report["measured_full_cell_contributions"]=Json::UInt64(full_cells);report["measured_partial_cell_contributions"]=Json::UInt64(partial_cells);
  report["true_boundary_exact_candidates"]=Json::UInt64(boundary_candidates);
  report["boundary_compression"]["components_compressed"]=Json::UInt64(compressed_components);
  report["boundary_compression"]["components_direct_original_boundary"]=Json::UInt64(direct_boundary_components);
  report["boundary_compression"]["cell_cover_requires_retriangulation"]=false;
  report["boundary_compression"]["components_fallback_original"]=Json::UInt64(compression_fallbacks);
  report["boundary_compression"]["original_faces"]=Json::UInt64(uncompressed_faces);
  report["boundary_compression"]["raster_faces_after_proven_same_domain"]=Json::UInt64(compressed_faces);
  report["boundary_compression"]["compression_seconds"]=compression_seconds;
  report["boundary_compression"]["fallback_reasons"]=compression_reasons;
  report["boundary_compression"]["admission_or_height_modified"]=false;
  report["boundary_compression"]["original_observation_provenance_retained"]=true;
  original_coverage.clear();original_coverage.rehash(0);
  // The finite-domain raster is completely committed. No later consumer reads
  // measured faces, their indexes, seed lists or contextual query workspaces.
  // Keep immutable plane/anchor identities, statistics and negative witnesses.
  const auto field_statistics=field_authority->statistics();field_authority.reset();
  catalog.domain_indexes.reset();
  for(auto& model:catalog.models){model.domain.reset();std::vector<std::size_t>().swap(model.seed_rows);std::vector<std::size_t>().swap(model.component_ids);}
  for(auto& component:catalog.components)std::vector<std::size_t>().swap(component.face_ids);
  std::vector<om::CorePatch>().swap(cores);std::vector<unsigned char>().swap(verified_seed_mask);
  #ifdef __GLIBC__
  malloc_trim(0);
  #endif
  std::cerr<<"FINITE_WORKSPACES_RELEASED pending_columns="<<index.pending.size()<<'\n';
  const auto representative=resolveMeasuredAnchors(index,columns,support,model_normals,input.raw.size());
  report["fixed_RAW_anchor_resolution_seconds"]=tick();
  std::vector<SiteIndex::Archived>restored_execution_XY;
  for(const auto&item:deferred_walk_XY){const auto&patch=walk.patches[item.first];const auto bounds=patch.domain.bounds();
   for(I x=coordinate(bounds[0],r);x<=coordinate(bounds[2],r);++x)for(I y=coordinate(bounds[1],r);y<=coordinate(bounds[3],r);++y){
    const auto box=tgs::Geometry::box(x*r,y*r,(x+1)*r,(y+1)*r);if(!patch.domain.intersects(box))continue;
    const bool full=patch.domain.covers(box);std::vector<tgs::Geometry>parts;double area=r*r;
    if(!full){auto part=patch.domain.intersection(box);area=part.area();if(!(area>1e-12))continue;parts.push_back(std::move(part));}
    MeasuredContribution claim{item.second,TrajectorySupport|BoundedCompletion,area,full,std::move(parts),absent,item.first,absent,patch.interval,1};
    restored_execution_XY.push_back({{x,y},std::move(claim),2});
   }
  }
  report["height_rejected_but_valid_finite_walk_domains"]=Json::UInt64(deferred_walk_XY.size());
  report["executed_domain_binding"]=bindExecutedDomains(index,walk,columns,support,model_normals,input.raw.size(),cfg.trajectory_max_segment,result.model,restored_execution_XY);
  report["executed_domain_binding_seconds"]=tick();
  // Fill only finite row/column holes bracketed by ORIGINAL measured cells
  // of one immutable independently measured model, including its disconnected
  // measured components. Added cells never become brackets for another pass.
  std::size_t gap_candidates=0,gap_cells=0,gap_lower_veto=0;
  const auto measured_sites=index.sites.size();
  for(std::size_t m=0;m<catalog.models.size();++m){const auto&plane=catalog.models[m].plane;
    const auto gaps=bracketedSameSurfaceGaps(same_model_support[m],r,cfg.max_gap_span);gap_candidates+=gaps.size();
    for(const auto&gap:gaps){const XY xy{gap.x,gap.y};
      if(represented(xy,plane,measured_sites))continue;
      if(lowerGround(xy,plane)){++gap_lower_veto;continue;}
      const auto local=localObservedPlane(plane,xy,columns,support,model_normals,input.raw.size(),r,local_height_corrections,maximum_local_height_correction);
      index.add(xy,local,BoundedCompletion|ObservedChartSupport,r*r,true,{},m);++gap_cells;
    }
  }
  report["local_RAW_height_corrections"]=Json::UInt64(local_height_corrections);
  report["maximum_local_RAW_height_correction_m"]=maximum_local_height_correction;
  const auto&fs=field_statistics;
  report["field_authority"]["contexts"]=Json::UInt64(fs.contexts);
  report["field_authority"]["context_components_with_local_verified_ground"]=Json::UInt64(fs.components_with_local_ground_evidence);
  report["field_authority"]["measured_contact_queries"]=Json::UInt64(fs.measured_contact_queries);
  report["field_authority"]["ungrounded_context_pairs_rejected"]=Json::UInt64(fs.ungrounded_context_pairs_rejected);
  report["field_authority"]["horizontal_RAW_alone_is_ground_authority"]=false;
  report["field_authority"]["context_samples"]=Json::UInt64(fs.context_samples);
  report["field_authority"]["candidate_components"]=Json::UInt64(fs.candidate_components);
  report["field_authority"]["contextual_components"]=Json::UInt64(contextual_components);
  report["field_authority"]["original_support_gate_failures"]=Json::UInt64(fs.components_without_original_support);
  report["field_authority"]["numeric_context_queries"]=Json::UInt64(fs.nearest_queries);
  report["field_authority"]["numeric_context_sample_tests"]=Json::UInt64(fs.sample_tests);
  report["field_authority"]["query_common_predicate_evaluations"]=Json::UInt64(fs.common_predicate_evaluations);
  report["field_authority"]["query_common_predicate_reuses"]=Json::UInt64(fs.common_predicate_reuses);
  report["field_authority_detail_seconds"]["component_vertices"]=fs.vertices_seconds;
  report["field_authority_detail_seconds"]["original_RAW_shape"]=fs.raw_shape_seconds;
  report["field_authority_detail_seconds"]["local_verified_ground_role"]=fs.ground_role_seconds;
  report["field_authority_detail_seconds"]["original_measured_contacts"]=fs.measured_contact_seconds;
  report["field_authority_detail_seconds"]["numeric_context_queries"]=fs.numeric_query_seconds;
  report["field_authority"]["contextual_output_cells"]=Json::UInt64(contextual_cells);
  report["field_authority"]["context_height_rejected_cells"]=Json::UInt64(context_rejected_cells);
  report["field_authority"]["already_represented_original_cells"]=Json::UInt64(represented_cells);
  report["field_authority"]["lower_original_ground_veto_cells"]=Json::UInt64(lower_ground_veto_cells);
  report["field_authority"]["new_components_grant_authority"]=false;
  report["field_authority"]["all_contexts_frozen_before_additions"]=true;
  report["field_authority"]["context_association_radius_m"]=2.5;
  report["field_authority"]["context_height_band_m"]=.12;
  report["same_surface_gaps"]["maximum_span_m"]=cfg.max_gap_span;
  report["same_surface_gaps"]["candidate_cells"]=Json::UInt64(gap_candidates);
  report["same_surface_gaps"]["output_cells"]=Json::UInt64(gap_cells);
  report["same_surface_gaps"]["lower_original_ground_veto_cells"]=Json::UInt64(gap_lower_veto);
  report["same_surface_gaps"]["inferred_cells_become_brackets"]=false;
  report["field_completion_seconds"]=tick();
  report["frozen_context_retention_restored"]=false;

  report["RAW_representative_selection"]["measured_clusters"]=Json::UInt64(representative.measured_clusters);
  report["RAW_representative_selection"]["clusters_with_common_original_RAW"]=Json::UInt64(representative.evidence_clusters);
  report["RAW_representative_selection"]["traceable_original_plane_fallback_clusters"]=Json::UInt64(representative.fallback_clusters);
  report["RAW_representative_selection"]["own_original_RAW_row_uses"]=Json::UInt64(representative.own_RAW_rows);
  report["RAW_representative_selection"]["independent_original_RAW_row_uses"]=Json::UInt64(representative.independent_RAW_rows);
  report["RAW_representative_selection"]["noncarrying_fit_models"]=Json::UInt64(representative.noncarrying_models);
  report["RAW_representative_selection"]["input_source_contributions"]=Json::UInt64(representative.source_contributions);
  report["RAW_representative_selection"]["input_unique_model_cells"]=Json::UInt64(representative.unique_model_cells);
  report["RAW_representative_selection"]["common_original_RAW_row_uses"]=Json::UInt64(representative.common_RAW_rows);
  report["RAW_representative_selection"]["selected_original_band_support_row_uses"]=Json::UInt64(representative.selected_support_rows);
  report["RAW_representative_selection"]["maximum_selected_median_absolute_residual_m"]=representative.maximum_selected_median_absolute_residual;
  report["RAW_representative_selection"]["new_plane_fit_or_pose_vote"]=false;
  std::vector<unsigned char>frozen_side_admitted(index.sites.size(),0);
  for(std::size_t i=0;i<index.sites.size();++i){const auto&site=index.sites[i];const bool top=site.model!=absent&&site.component<top_observed.size()&&top_observed[site.component]&&!underside[site.component];frozen_side_admitted[i]=top||!undersideGround(site.xy,site.plane);}
  preserveMeasuredExecutedSides(index,columns,support,normals,input.raw.size(),result.authority_path,cfg,frozen_side_admitted,report["surface_side_review"]);
  report["joint_curved_carriers"]=jointCurvedCarriers(index,input,support,normals,columns,result.authority_path,walk.ground_report,cfg,frozen_side_admitted);
  report["joint_curved_carriers_seconds"]=tick();
  std::vector<std::size_t> order;order.reserve(index.sites.size());
  for(std::size_t i=0;i<index.sites.size();++i)if(index.sites[i].active)order.push_back(i);
  std::sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b){const auto& x=index.sites[a];const auto& y=index.sites[b];
    if(x.xy.x!=y.xy.x)return x.xy.x<y.xy.x;if(x.xy.y!=y.xy.y)return x.xy.y<y.xy.y;
    const double zx=height(x.plane,(x.xy.x+.5)*r,(x.xy.y+.5)*r),zy=height(y.plane,(y.xy.x+.5)*r,(y.xy.y+.5)*r);
    return zx==zy?a<b:zx<zy;});
  // Upper bounds preserve every original row and source order while avoiding
  // a doubling allocation of the largest final provenance arrays.
  std::size_t raw_rows=0;for(const auto& site:index.sites){
    if(site.raw_support.size()>std::numeric_limits<std::size_t>::max()-raw_rows)throw std::overflow_error("RAW provenance row count");
    raw_rows+=site.raw_support.size();
  }
  result.model.cells.reserve(index.sites.size());
  result.model.cell_measured_scores.reserve(index.sites.size());
  result.model.cell_origins.reserve(index.sites.size());
  result.model.cell_field_anchor_sources.reserve(index.sites.size());
  result.model.cell_measured_anchor_RAW.reserve(raw_rows);
  result.model.cell_field_sources.reserve(index.sources.size());
  result.model.cell_field_source_planes.reserve(index.sources.size());
  std::cerr<<"CELL_ASSEMBLY_BEGIN sites="<<index.sites.size()<<" raw_rows="<<raw_rows<<'\n';
  DomainPrecisionStats output_precision;std::size_t finite_domain_internal_edge_flips=0;
  std::vector<std::size_t>final_curve_owners,final_curve_groups;
  size_t reconstructed_underside_vetoes=0;
  for(auto id:order){auto& site=index.sites[id];
    const bool independently_top_observed=site.model!=absent&&site.component<top_observed.size()&&top_observed[site.component]&&!underside[site.component];
    if(!frozen_side_admitted.at(id)){++reconstructed_underside_vetoes;continue;}
    SurfaceCell cell;cell.x=site.xy.x;cell.y=site.xy.y;
    cell.reference_plane=site.plane;cell.reference_valid=true;cell.evidence=site.evidence;
    cell.sheet=site.anchor==absent?site.interval:site.anchor;cell.support_area=r*r;
    const auto owner=result.model.cells.size();
    if(!site.full){
      if(site.parts.empty())continue;
      auto domain=tgs::Geometry::unite(site.parts);if(domain.empty()||!(domain.area()>1e-12))continue;
      const auto box=tgs::Geometry::box(cell.x*r,cell.y*r,(cell.x+1)*r,(cell.y+1)*r);
      domain=normalizeOutputDomain(domain,cell.x*r,cell.y*r,(cell.x+1)*r,(cell.y+1)*r,output_precision);
      if(domain.empty())continue;
      if(!domain.covers(box)){
        SurfaceDomain finite;finite.owner=owner;const auto triangulated=domain.triangulate();
        for(const auto& triangle:triangulated.parts(GEOS_POLYGON)){const auto coordinates=triangle.coordinates();
          if(coordinates.size()!=4)throw std::runtime_error("Finite source-cell domain is not triangulated");
          finite.triangles.push_back({{{coordinates[0][0],coordinates[0][1]}, {coordinates[1][0],coordinates[1][1]}, {coordinates[2][0],coordinates[2][1]}}});}
        if(finite.triangles.empty())throw std::runtime_error("Positive finite domain produced no triangles");
        finite_domain_internal_edge_flips+=domain_diagonals::condition(finite.triangles);
        cell.evidence|=BoundaryFeature;cell.support_area=domain.area();result.model.domains.push_back(std::move(finite));
      }
    }
    for(int k=0;k<4;++k)cell.z[k]=site.curve_group==absent?height(site.plane,(cell.x+(k&1))*r,(cell.y+(k>>1))*r):site.curve_z[k];
    if(site.curve_group!=absent&&(site.certified_execution_bridge||site.model!=absent||!site.raw_support.empty())){final_curve_owners.push_back(owner);final_curve_groups.push_back(site.curve_group);}
    result.model.cells.push_back(cell);
    if(site.executed_side_evidence)report["surface_side_review"]["measured_execution_preserved_output_cells"].append(Json::UInt64(owner));
    result.model.cell_measured_scores.push_back(site.measured_score);
    result.model.cell_origins.push_back({signedId(site.model),signedId(site.component),signedId(site.anchor),signedId(site.interval)});
    result.model.cell_field_anchor_sources.push_back({site.fixed_measured_anchor?(site.model==absent?1:0):-1,signedId(site.model==absent?site.component:site.model),signedId(site.model==absent?absent:site.component),signedId(site.anchor),signedId(site.interval)});
    for(auto source=site.source_head;source!=absent;source=index.sources[source].next){const auto&p=index.sources[source];
      result.model.cell_field_sources.push_back({signedId(owner),p.kind,signedId(p.kind?p.component:p.model),signedId(p.kind?absent:p.component),signedId(p.anchor),signedId(p.interval)});
      result.model.cell_field_source_planes.push_back(p.plane);
      if(!p.kind){result.model.cell_measured_sources.push_back({signedId(owner),signedId(p.model),signedId(p.component),signedId(p.anchor),signedId(p.interval)});result.model.cell_measured_source_planes.push_back(p.plane);}
    }
    for(auto source=site.alternative_head;source!=absent;source=index.alternatives[source].next){const auto&p=index.alternatives[source];if(p.kind)continue;
      result.model.cell_noncarrying_sources.push_back({signedId(owner),signedId(p.model),signedId(p.component),signedId(p.anchor),signedId(p.interval)});result.model.cell_noncarrying_source_planes.push_back(p.plane);
    }
    for(const auto&raw:site.raw_support)result.model.cell_measured_anchor_RAW.push_back({std::uint64_t(owner),raw[0],raw[1]});
    decltype(site.raw_support)().swap(site.raw_support);
  }
  for(const auto&source:index.archived){const auto&p=source.source;
    result.model.noncarring_field_sources.push_back({source.xy.x,source.xy.y,p.kind,signedId(p.kind?p.component:p.model),signedId(p.kind?absent:p.component),signedId(p.anchor),signedId(p.interval)});
    result.model.noncarring_field_source_planes.push_back(p.plane);result.model.noncarring_field_reasons.push_back(source.reason);result.model.noncarring_field_support_area.push_back(p.area);
  }
  std::vector<unsigned char>patch_valid(walk.patches.size(),0);for(const auto&item:effective)patch_valid[item.first]=1;
  for(std::size_t i=0;i<walk.patches.size();++i){result.model.recorded_patch_planes.push_back(walk.patches[i].plane);result.model.recorded_patch_origins.push_back({signedId(i),signedId(walk.patches[i].interval),walk.patches[i].core,patch_valid[i]});}
  for(const auto&item:effective)result.model.recorded_patch_planes[item.first]=item.second;
  columns.clear();columns.rehash(0);
  std::cerr<<"CELL_ASSEMBLY_END cells="<<result.model.cells.size()<<" raw_rows="<<result.model.cell_measured_anchor_RAW.size()<<'\n';
  for(const auto& model:catalog.models)result.model.observed_model_planes.push_back(model.plane);
  for(const auto& anchor:catalog.anchors)result.model.original_anchor_planes.push_back(anchor.original_plane);
  report["surface_side_review"]["reconstructed_underside_sites_rejected"]=Json::UInt64(reconstructed_underside_vetoes);
  report["surface_side_review"]["negative_evidence_propagates_from_new_deletions"]=false;
  report["surface_side_review"]["positive_top_observation_protected"]=true;
  report["surface_side_review"]["reconstructed_plane_match_limit_m"]=.10;
  report["domain_output_precision"]["internal_diagonal_flips"]=Json::UInt64(finite_domain_internal_edge_flips);
  report["domain_output_precision"]["conditioning_changes_boundary_coordinates"]=false;
  report["domain_output_precision"]["quantum_m"]=0x1p-30;
  report["domain_output_precision"]["domains"]=Json::UInt64(output_precision.domains);
  report["domain_output_precision"]["collapsed_domains"]=Json::UInt64(output_precision.collapsed_domains);
  report["domain_output_precision"]["thin_numerical_extensions_removed"]=Json::UInt64(output_precision.thin_extensions_removed);
  report["domain_output_precision"]["symmetric_difference_area_m2"]=output_precision.symmetric_difference_area_m2;
  report["domain_output_precision"]["area_displacement_bound_m2"]=output_precision.area_error_bound_m2;
  report["domain_output_precision"]["maximum_hausdorff_including_collapsed_thin_extensions_m"]=output_precision.maximum_hausdorff_m;
  double maximum_centre_deviation=0,maximum_corner_deviation=0;std::size_t multi_model_clusters=0;
  for(const auto&site:index.sites)if(site.fixed_measured_anchor){multi_model_clusters+=site.measured_models>1;const auto anchor=planeCellHeights(site.plane,site.xy.x,site.xy.y,r);
    for(auto p=site.source_head;p!=absent;p=index.sources[p].next){const auto&source=index.sources[p];if(!fixedMeasuredCompatible(site.plane,source.plane,site.xy.x,site.xy.y,r))throw std::logic_error("Measured fit escaped its fixed actual RAW-selected anchor");
      const auto h=planeCellHeights(source.plane,site.xy.x,site.xy.y,r);maximum_centre_deviation=std::max(maximum_centre_deviation,std::abs(h.centre-anchor.centre));for(int k=0;k<4;++k)maximum_corner_deviation=std::max(maximum_corner_deviation,std::abs(h.corners[k]-anchor.corners[k]));}}
  report["measured_branch_clusters"]["count"]=Json::UInt64(representative.measured_clusters);
  report["measured_branch_clusters"]["multi_model_clusters"]=Json::UInt64(multi_model_clusters);
  report["measured_branch_clusters"]["resolution_policy"]="batch_original_RAW_fixed_core_catalog_anchor";
  report["measured_branch_clusters"]["source_type_height_priority_used"]=false;
  report["measured_branch_clusters"]["unsupported_recorded_patches_are_XY_only"]=true;
  report["measured_branch_clusters"]["new_unsupported_patch_neighbor_binding_used"]=true;
  report["measured_branch_clusters"]["archived_XY_only_source_contributions"]=Json::UInt64(std::count_if(index.archived.begin(),index.archived.end(),[](const auto&q){return q.reason==2;}));
  report["measured_branch_clusters"]["maximum_direct_centre_deviation_m"]=maximum_centre_deviation;
  report["measured_branch_clusters"]["maximum_direct_corner_deviation_m"]=maximum_corner_deviation;
  report["measured_branch_clusters"]["wide_direct_centre_limit_m"]=.10;
  report["measured_branch_clusters"]["wide_direct_corner_limit_m"]=.12;
  report["measured_branch_clusters"]["strict_direct_centre_limit_m"]=.055;
  report["measured_branch_clusters"]["strict_direct_corner_limit_m"]=.08;
  report["measured_branch_clusters"]["wide_direct_gradient_difference_at_most"]=.15;
  report["measured_branch_clusters"]["independent_original_support_layer_separation_m"]=.065;
  report["measured_branch_clusters"]["measurement_resolution_independent_of_core"]=true;
  report["measured_branch_clusters"]["new_plane_fit_used"]=report["joint_curved_carriers"]["changed_cells"].asUInt64()>0;
  report["measured_branch_clusters"]["anchor_refresh_or_cumulative_chaining_used"]=false;
  report["measured_branch_clusters"]["noncarrying_fit_sources_archived"]=true;
  report["measured_branch_clusters"]["robust_common_original_RAW_selects_actual_plane"]=true;
  report["measured_branch_clusters"]["all_original_measured_sources_saved"]=true;
  report["measured_core_geometry_priorities"]=Json::UInt64(index.measured_core_geometry_priorities);
  report["cell_assembly_seconds"]=tick();report["output_cells"]=Json::UInt64(result.model.cells.size());
  report["partial_source_cells"]=Json::UInt64(result.model.domains.size());
  report["abnormal_core_reference_fallbacks"]=Json::UInt64(fallback);report["abnormal_core_reference_skips"]=Json::UInt64(skipped);
  report["ground_builder_version"]="joint_curved_carriers_preserve_all_original_finite_XY";
  report["normal_estimation_calls"]=1;report["free_refit_propagation_used"]=false;report["inferred_support_grants_new_anchors"]=false;
  report["input_raw_rows"]=Json::UInt64(input.raw.size());report["per_plane_global_raw_rescans"]=Json::UInt64(cs.full_RAW_scans_per_model);
  report["point_or_cell_cap"]=Json::nullValue;report["fixed_height_slices_used"]=false;
  report["legacy_reconstruction_pipeline_called"]=false;report["historical_map_read"]=false;
  report["general_small_hole_completion_restored"]=true;
  report["output_domain_policy"]="measured-support finite cell cover with exact recorded-patch weighting, continuous shared affine triangle geometry";
  report["finite_support_maximum_XY_extension_bound_m"]=std::sqrt(2.)*r;
  report["arbitrary_plane_extrapolation_used"]=false;
  report["exact_partial_subcell_output_used"]=false;
  report["executed_inference_canonicalization"]=canonicalizeRemainingInference(result.model,result.ground_path,final_curve_owners);
  for(std::size_t k=0;k<final_curve_owners.size();++k){
   report["joint_curved_carriers"]["output_curve_cells"].append(Json::UInt64(final_curve_owners[k]));
   report["joint_curved_carriers"]["output_curve_groups"].append(Json::UInt64(final_curve_groups[k]));
  }
  report["joint_curved_carriers"]["output_curve_owner_scope"]="actual saved RAW-backed or certified missing-scan bridge cells; unbound intermediate inference retains stable canonicalization";
  report["output_cells"]=Json::UInt64(result.model.cells.size());report["partial_source_cells"]=Json::UInt64(result.model.domains.size());
  report["total_ground_seconds"]=std::chrono::duration<double>(Clock::now()-began).count();
  result.original_raw_normals=std::move(normals);result.original_raw_normals.resize(input.raw.size());
  return result;
}
} // namespace trajectory_surface
