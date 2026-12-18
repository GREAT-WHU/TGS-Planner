#include <iostream>
#include "topology.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace unified_surface {namespace {
using U=std::uint64_t;using I=std::int64_t;
constexpr U missing=std::numeric_limits<U>::max();
struct XY{I x,y;bool operator==(const XY&a)const{return x==a.x&&y==a.y;}};
U mix(U a){a^=a>>30;a*=0xbf58476d1ce4e5b9ULL;a^=a>>27;a*=0x94d049bb133111ebULL;return a^(a>>31);}
struct Hash{std::size_t operator()(XY a)const{return mix(U(a.x))^(mix(U(a.y))+0x9e3779b97f4a7c15ULL);}};
using Columns=std::unordered_map<XY,std::vector<U>,Hash>;
struct PlainDSU{std::vector<U>p;explicit PlainDSU(U n):p(n){std::iota(p.begin(),p.end(),U(0));}U root(U a){while(p[a]!=a){p[a]=p[p[a]];a=p[a];}return a;}void join(U a,U b){a=root(a);b=root(b);if(a!=b)p[std::max(a,b)]=std::min(a,b);}};
struct CornerDSU{
 std::vector<U>p;
 std::vector<double>sum,mass,lo,hi;
 std::vector<unsigned char>mask,count;
 explicit CornerDSU(const std::vector<SurfaceCell>&cells):p(cells.size()*4),sum(p.size()),mass(p.size()),lo(p.size()),hi(p.size()),mask(p.size()),count(p.size(),1){
  std::iota(p.begin(),p.end(),U(0));for(U i=0;i<cells.size();++i)for(unsigned k=0;k<4;++k){U id=4*i+k;mass[id]=cells[i].support_area;sum[id]=cells[i].z[k]*mass[id];lo[id]=hi[id]=cells[i].z[k];mask[id]=1u<<k;}
 }
 U root(U a){while(p[a]!=a){p[a]=p[p[a]];a=p[a];}return a;}
 // All unions are between corners at the same exact XY. Their quadrant masks
 // are therefore in the same coordinate frame. Same quadrant means two
 // different modes of the SAME source cell position: they must stay separate.
 int canJoin(U a,U b,double spread){a=root(a);b=root(b);if(a==b)return 0;if(mask[a]&mask[b])return 1;if(std::max(hi[a],hi[b])-std::min(lo[a],lo[b])>spread)return 2;return 0;}
 void joinChecked(U a,U b){a=root(a);b=root(b);if(a==b)return;if(a>b)std::swap(a,b);p[b]=a;sum[a]+=sum[b];mass[a]+=mass[b];count[a]+=count[b];mask[a]|=mask[b];lo[a]=std::min(lo[a],lo[b]);hi[a]=std::max(hi[a],hi[b]);}
};
// Source edge orientations: right: SE/NE -> SW/NW; upper: NW/NE -> SW/SE.
constexpr int acorner[2][2]={{1,3},{2,3}},bcorner[2][2]={{0,2},{0,1}};
constexpr int aside[2]={1,2},bside[2]={3,0};
struct Gap{double maximum,midpoint;};
Gap edgeGap(const SurfaceCell&a,const SurfaceCell&b,int direction){double d0=a.z[acorner[direction][0]]-b.z[bcorner[direction][0]],d1=a.z[acorner[direction][1]]-b.z[bcorner[direction][1]];return{std::max(std::abs(d0),std::abs(d1)),std::abs((d0+d1)*.5)};}
bool stepEvidence(const SurfaceCell&a,const SurfaceCell&b){return ((a.evidence&(GroundSupport|ObservedChartSupport))&&(b.evidence&(GroundSupport|ObservedChartSupport)))||((a.evidence&TrajectorySupport)&&(b.evidence&TrajectorySupport));}
bool originalMeasuredCrossingPreference(const SurfaceModel&model,U a,U b){
 if(model.cell_origins.size()!=model.cells.size())return false;
 const auto&oa=model.cell_origins[a];const auto&ob=model.cell_origins[b];
 if(oa[0]<0||ob[0]<0||oa[0]==ob[0]||oa[2]<0||ob[2]<0)return false;
 if(U(oa[0])>=model.observed_model_planes.size()||U(ob[0])>=model.observed_model_planes.size())return false;
 const auto&p=model.observed_model_planes[oa[0]];const auto&q=model.observed_model_planes[ob[0]];
 if(std::hypot(p[0]-q[0],p[1]-q[1])<=.15)return false;
 const auto&A=model.cells[a];const auto&B=model.cells[b];const double r=model.config.resolution;
 const double x0=std::min(A.x,B.x)*r,x1=(std::max(A.x,B.x)+1)*r;
 const double y0=std::min(A.y,B.y)*r,y1=(std::max(A.y,B.y)+1)*r;
 double low=INFINITY,high=-INFINITY;
 for(double x:{x0,x1})for(double y:{y0,y1}){const double d=((p[0]-q[0])*x+(p[1]-q[1])*y)+(p[2]-q[2]);low=std::min(low,d);high=std::max(high,d);}
 // Ranking preference only: the original planes cross locally in the union
 // of these two already admitted finite field cells. This does not create a
 // candidate edge or certify generic contact outside the saved field. All
 // original height, corner-spread and quadrant gates still apply.
 // Parallel layers and ordinary parallel treads never receive this priority.
 return low<=0&&high>=0;
}
using CoreSources=std::vector<std::vector<std::size_t>>;
bool commonExecutedSource(const CoreSources* sources,U a,U b){
 if(!sources)return false;const auto&x=sources->at(a);const auto&y=sources->at(b);std::size_t i=0,j=0;
 while(i<x.size()&&j<y.size()){if(x[i]==y[j])return true;if(x[i]<y[j])++i;else ++j;}return false;
}
bool continuousInferredContact(const CoreSources* strips,const std::vector<unsigned char>* unsupported,U a,U b){
 return strips&&unsupported&&((*unsupported)[a]||(*unsupported)[b])&&commonExecutedSource(strips,a,b);
}
struct Candidate{U a,b;int direction;double score;bool measured_junction=false,core_contact=false,continuous_contact=false;};
template<class Accept,class Emit>void mutualMatches(const Columns&columns,const std::vector<SurfaceCell>&cells,Accept accept,Emit emit,const SurfaceModel*junctions=nullptr,const CoreSources*core=nullptr,const CoreSources*strips=nullptr,const std::vector<unsigned char>*unsupported=nullptr){
 for(const auto&entry:columns)for(int direction=0;direction<2;++direction){XY target{entry.first.x+(direction==0),entry.first.y+(direction==1)};auto found=columns.find(target);if(found==columns.end())continue;const auto&left=entry.second;const auto&right=found->second;
  std::vector<U>bestLeft(left.size(),missing),bestRight(right.size(),missing);
  using Score=std::tuple<int,int,int,double,double>;
  std::vector<Score>leftScore(left.size(),Score{0,0,0,INFINITY,INFINITY}),rightScore(right.size(),Score{0,0,0,INFINITY,INFINITY});
  for(U i=0;i<left.size();++i)for(U j=0;j<right.size();++j){U a=left[i],b=right[j];auto gap=edgeGap(cells[a],cells[b],direction);if(!accept(a,b,direction,gap))continue;const Score score{junctions&&originalMeasuredCrossingPreference(*junctions,a,b)?-1:0,continuousInferredContact(strips,unsupported,a,b)?-1:0,commonExecutedSource(core,a,b)?-1:0,gap.maximum,gap.midpoint};
   if(score<leftScore[i]||(score==leftScore[i]&&(bestLeft[i]==missing||b<right[bestLeft[i]]))){leftScore[i]=score;bestLeft[i]=j;}
   if(score<rightScore[j]||(score==rightScore[j]&&(bestRight[j]==missing||a<left[bestRight[j]]))){rightScore[j]=score;bestRight[j]=i;}
  }
  for(U i=0;i<left.size();++i){U j=bestLeft[i];if(j!=missing&&bestRight[j]==i)emit(left[i],right[j],direction,edgeGap(cells[left[i]],cells[right[j]],direction));}
 }
}
bool sameGeometry(const SurfaceCell&a,const SurfaceCell&b){return a.x==b.x&&a.y==b.y&&a.z==b.z;}
void mergeExactCells(std::vector<SurfaceCell>&cells,TopologyStats&stats){
 std::vector<U>order(cells.size());std::iota(order.begin(),order.end(),U(0));std::sort(order.begin(),order.end(),[&](U a,U b){const auto&A=cells[a];const auto&B=cells[b];if(A.x!=B.x)return A.x<B.x;if(A.y!=B.y)return A.y<B.y;if(A.z!=B.z)return A.z<B.z;return a<b;});
 std::vector<unsigned char>remove(cells.size(),0);for(U p=0;p<order.size();){U e=p+1,keep=order[p];while(e<order.size()&&sameGeometry(cells[keep],cells[order[e]])){auto&c=cells[keep];const auto&other=cells[order[e]];c.cost=std::max(c.cost,other.cost);c.evidence|=other.evidence;c.confidence=std::max(c.confidence,other.confidence);remove[order[e]]=1;++stats.exact_duplicate_cells_merged;++e;}p=e;}
 U out=0;for(U i=0;i<cells.size();++i)if(!remove[i]){if(out!=i)cells[out]=std::move(cells[i]);++out;}cells.resize(out);
}
} // namespace

static TopologyStats rebuildTopologyImpl(SurfaceModel&model,const std::vector<Point>*walk){
 const auto began=std::chrono::steady_clock::now();TopologyStats stats;stats.input_cells=model.cells.size();const auto&cfg=model.config;
 const double smooth_limit=cfg.smooth_limit;
 if(!(std::isfinite(cfg.resolution)&&cfg.resolution>0&&std::isfinite(cfg.corner_spread)&&cfg.corner_spread>=0&&std::isfinite(cfg.max_step)&&cfg.max_step>0))throw std::invalid_argument("Invalid topology configuration");
 if(model.cells.size()>std::numeric_limits<U>::max()/4)throw std::overflow_error("Corner identity count is not representable");
 for(const auto&c:model.cells){if(c.x==std::numeric_limits<I>::max()||c.y==std::numeric_limits<I>::max())throw std::overflow_error("Grid corner coordinate is not representable");for(double z:c.z)if(!std::isfinite(z))throw std::invalid_argument("Nonfinite topology corner");if(!(std::isfinite(c.support_area)&&c.support_area>0))throw std::invalid_argument("Invalid finite source area for corner welding");if(c.cost!=0&&c.cost!=255)throw std::invalid_argument("Topology costs must be 0 or 255");}
 mergeExactCells(model.cells,stats);auto&cells=model.cells;stats.output_cells=cells.size();model.vertices.clear();model.links.clear();
 Columns columns;columns.reserve(cells.size());for(U i=0;i<cells.size();++i)columns[{cells[i].x,cells[i].y}].push_back(i);
 CoreSources core(cells.size()),strips(cells.size());std::vector<unsigned char>unsupported(cells.size(),0);
 std::vector<double>walk_lengths;
 if(walk){for(U i=1;i<walk->size();++i)walk_lengths.push_back(std::hypot((*walk)[i][0]-(*walk)[i-1][0],(*walk)[i][1]-(*walk)[i-1][1]));}
 {
  for(const auto&source:model.cell_field_sources){if(source[1]!=1&&source[1]!=2)continue;
   if(source[0]<0||U(source[0])>=cells.size())throw std::runtime_error("Invalid replay source owner");
   const auto patch=source[1]==1?source[2]:model.walk_binding_sources.at(source[2])[0];
   const auto&origin=model.recorded_patch_origins.at(patch);
   if(origin[2]){
    core[source[0]].push_back(patch);
    const auto interval=origin[1];
    if(walk&&interval>=0&&U(interval)+1<walk->size()&&patch!=U(interval)){
     // A stop/shuffle does not identify a translating tangent across the
     // junction. Keep the original cap registration at those transitions.
     const U iv=U(interval);
     if(walk_lengths[iv]>=cfg.resolution&&(!iv||walk_lengths[iv-1]>=cfg.resolution)&&
        (iv+1==walk_lengths.size()||walk_lengths[iv+1]>=cfg.resolution))strips[source[0]].push_back(patch);
    }
   }
   if(source[1]==2&&model.cell_field_anchor_sources.size()==cells.size()&&model.cell_field_anchor_sources[source[0]][0]<0)unsupported[source[0]]=1;
  }
  for(auto&ids:core){std::sort(ids.begin(),ids.end());ids.erase(std::unique(ids.begin(),ids.end()),ids.end());}
  for(auto&ids:strips){std::sort(ids.begin(),ids.end());ids.erase(std::unique(ids.begin(),ids.end()),ids.end());}
 }
 std::vector<Candidate>candidates;candidates.reserve(cells.size());
 mutualMatches(columns,cells,[&](U a,U b,int,Gap gap){if(gap.maximum<=smooth_limit)return true;if(gap.maximum>cfg.max_step)return false;if(gap.midpoint<=smooth_limit){++stats.rejected_edge_shape;return false;}if(!stepEvidence(cells[a],cells[b])){++stats.rejected_step_evidence;return false;}return true;},[&](U a,U b,int direction,Gap gap){if(gap.maximum<=smooth_limit)candidates.push_back({a,b,direction,gap.maximum,originalMeasuredCrossingPreference(model,a,b),commonExecutedSource(&core,a,b),continuousInferredContact(&strips,&unsupported,a,b)});},&model,&core,&strips,&unsupported);
 stats.smooth_candidates=candidates.size();std::sort(candidates.begin(),candidates.end(),[](auto&a,auto&b){return std::make_tuple(!a.measured_junction,!a.continuous_contact,!a.core_contact,a.score,a.a,a.b,a.direction)<std::make_tuple(!b.measured_junction,!b.continuous_contact,!b.core_contact,b.score,b.a,b.b,b.direction);});
 CornerDSU corners(cells);PlainDSU charts(cells.size());std::vector<std::array<U,4>>smoothPartner(cells.size());for(auto&p:smoothPartner)p.fill(missing);
 for(const auto&edge:candidates){std::array<U,2>ai{},bi{};int why=0;for(int k=0;k<2;++k){ai[k]=edge.a*4+acorner[edge.direction][k];bi[k]=edge.b*4+bcorner[edge.direction][k];int check=corners.canJoin(ai[k],bi[k],cfg.corner_spread);if(check==1)why=1;else if(check==2&&why!=1)why=2;}
  // The endpoint coordinate sets are disjoint. Testing both BEFORE either
  // union is sufficient for an atomic entire-edge transaction.
  if(why){if(why==1)++stats.rejected_corner_quadrant_collision;else ++stats.rejected_corner_height_spread;continue;}
  for(int k=0;k<2;++k){corners.joinChecked(ai[k],bi[k]);}
  charts.join(edge.a,edge.b);smoothPartner[edge.a][aside[edge.direction]]=edge.b;smoothPartner[edge.b][bside[edge.direction]]=edge.a;model.links.push_back({std::min(edge.a,edge.b),std::max(edge.a,edge.b),false});++stats.smooth_links;
 }
 candidates.clear();candidates.shrink_to_fit();
 std::vector<U>vertexIDs(cells.size()*4,missing);model.vertices.reserve(cells.size()*2);
 for(U i=0;i<cells.size();++i){auto&c=cells[i];c.sheet=charts.root(i);for(int k=0;k<4;++k){U root=corners.root(4*i+k);U&id=vertexIDs[root];double z=corners.sum[root]/corners.mass[root];if(id==missing){id=model.vertices.size();double x=(c.x+(k&1))*cfg.resolution,y=(c.y+(k>>1))*cfg.resolution;if(!std::isfinite(x)||!std::isfinite(y))throw std::overflow_error("World corner coordinate is not representable");model.vertices.push_back({x,y,z});}c.vertex[k]=id;stats.maximum_corner_shift=std::max(stats.maximum_corner_shift,std::abs(c.z[k]-z));c.z[k]=z;}}
 // The first nearest test used original fits. Final portal admission uses the
 // actual shared-height geometry above; averaging can otherwise turn a valid
 // 0.21m hypothesis into a saved >0.22m edge, as seen in v11.
 mutualMatches(columns,cells,[&](U a,U b,int direction,Gap gap){if(smoothPartner[a][aside[direction]]!=missing||smoothPartner[b][bside[direction]]!=missing)return false;if(gap.midpoint<=smooth_limit&&!commonExecutedSource(&core,a,b))return false;if(!stepEvidence(cells[a],cells[b]))return false;++stats.post_step_candidates;if(gap.maximum>cfg.max_step){++stats.post_step_over_max;return false;}return true;},[&](U a,U b,int,Gap gap){model.links.push_back({std::min(a,b),std::max(a,b),true});cells[a].evidence|=HeightFeature;cells[b].evidence|=HeightFeature;stats.maximum_step_endpoint_gap=std::max(stats.maximum_step_endpoint_gap,gap.maximum);++stats.step_links;},nullptr,&core);
 // Preserve every original pair before admitting an additional terminal
 // junction. A larger candidate pool must not rerank the existing steps.
 std::vector<std::array<unsigned char,4>>occupiedStep(cells.size());
 for(const auto&link:model.links)if(link.step){U a=link.first,b=link.second;
  const int direction=cells[a].x==cells[b].x?1:0;
  if((direction==0&&cells[a].x>cells[b].x)||(direction==1&&cells[a].y>cells[b].y))std::swap(a,b);
  occupiedStep[a][aside[direction]]=1;occupiedStep[b][bside[direction]]=1;
 }
 mutualMatches(columns,cells,[&](U a,U b,int direction,Gap gap){
  const bool left=smoothPartner[a][aside[direction]]!=missing,right=smoothPartner[b][bside[direction]]!=missing;
  if(left==right||occupiedStep[a][aside[direction]]||occupiedStep[b][bside[direction]])return false;
  if(gap.midpoint<=smooth_limit&&!commonExecutedSource(&core,a,b))return false;
  if(!stepEvidence(cells[a],cells[b]))return false;++stats.post_step_candidates;
  if(gap.maximum>cfg.max_step){++stats.post_step_over_max;return false;}return true;
 },[&](U a,U b,int direction,Gap gap){
  model.links.push_back({std::min(a,b),std::max(a,b),true});occupiedStep[a][aside[direction]]=1;occupiedStep[b][bside[direction]]=1;
  cells[a].evidence|=HeightFeature;cells[b].evidence|=HeightFeature;stats.maximum_step_endpoint_gap=std::max(stats.maximum_step_endpoint_gap,gap.maximum);++stats.step_links;
 },nullptr,&core);
 std::sort(model.links.begin(),model.links.end(),[](auto&a,auto&b){return std::tie(a.first,a.second,a.step)<std::tie(b.first,b.second,b.step);});
 // Extra contacts use the same saved ground semantics for both endpoints.
 // Measurement versus executed inference is provenance, not a reason to omit
 // a legal contact between actual Free boundaries. Preserve all old welds
 // and step pairs. The reader still requires positive-length, oppositely
 // located actual Free subedges on the original neighbouring source edges.
 std::vector<SurfaceLink> finite_contacts;
 const std::uint32_t ground_role=GroundSupport|ObservedChartSupport|TrajectorySupport;
 for(const auto&entry:columns)for(int direction=0;direction<2;++direction){
  const XY target{entry.first.x+(direction==0),entry.first.y+(direction==1)};
  const auto found=columns.find(target);if(found==columns.end())continue;
  for(U a:entry.second)for(U b:found->second){
   if(!(cells[a].evidence&ground_role)||!(cells[b].evidence&ground_role))continue;
   const auto gap=edgeGap(cells[a],cells[b],direction);if(gap.maximum>cfg.max_step)continue;
   const U lo=std::min(a,b),hi=std::max(a,b);
   const auto existing=std::lower_bound(model.links.begin(),model.links.end(),std::make_pair(lo,hi),
    [](const SurfaceLink&link,const std::pair<U,U>&pair){return std::make_pair(link.first,link.second)<pair;});
   if(existing!=model.links.end()&&existing->first==lo&&existing->second==hi)continue;
   finite_contacts.push_back({lo,hi,true});
   stats.maximum_step_endpoint_gap=std::max(stats.maximum_step_endpoint_gap,gap.maximum);
  }
 }
 std::cerr<<"SOURCE_NEUTRAL_FINITE_CONTACTS "<<finite_contacts.size()<<'\n';
 for(const auto&link:finite_contacts){model.links.push_back(link);++stats.step_links;}
 std::sort(model.links.begin(),model.links.end(),[](const auto&a,const auto&b){return std::tie(a.first,a.second,a.step)<std::tie(b.first,b.second,b.step);});
 // A root-level mode fusion must resolve overlapping hypotheses whose fitted
 // triangles really coincide but whose fourth corner differs. Do not silently
 // delete the nonduplicate half-cell or perturb its heights to hide a defect.
 constexpr int tri[2][3]={{0,1,3},{0,3,2}};for(const auto&col:columns)for(U a=0;a<col.second.size();++a)for(U b=a+1;b<col.second.size();++b){const auto&A=cells[col.second[a]];const auto&B=cells[col.second[b]];for(auto&face:tri){bool same=true;for(int k:face)same&=A.z[k]==B.z[k];stats.geometric_duplicate_triangles+=same;}}
 for(U i=0;i<cells.size();++i){stats.sheets+=charts.root(i)==i;}
 stats.vertices=model.vertices.size();stats.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();return stats;
}
TopologyStats rebuildTopology(SurfaceModel&model){return rebuildTopologyImpl(model,nullptr);}
TopologyStats rebuildTopology(SurfaceModel&model,const std::vector<Point>&walk){return rebuildTopologyImpl(model,&walk);}
} // namespace unified_surface
