// Standalone candidate. The executable defines the existing static member to
// access Impl legitimately, without changing any installed header or library.
#include "global_internal.hpp"
#include "ordered_bounds_index.hpp"
#include "tgs/array_io.hpp"
#include <fstream>
#include <iostream>
#include <chrono>
#include <unordered_map>
#include <memory>
#include <cstring>
#include <iomanip>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <cerrno>
#include <cfloat>
using namespace tgs;
namespace {
Cloud samples;
std::vector<int32_t> results;
std::vector<Triangle> rejected;
std::string source_root;
bool no_precomputed_rejected=false;
struct DiskField {Cloud centres;std::unique_ptr<XYIndex> index;};
using Cell=std::pair<long long,long long>;
std::map<Cell,Geometry> disk_cache;
const double cell=.02;
double radius;
struct BoundaryContext {
  GEOSContextHandle_t h=GEOS_init_r();
  std::string error;
  BoundaryContext(){if(!h)throw std::bad_alloc();GEOSContext_setErrorMessageHandler_r(h,[](const char* message,void* data){static_cast<BoundaryContext*>(data)->error=message;},this);}
  ~BoundaryContext(){GEOS_finish_r(h);}
};
struct BoundaryPoint {
  std::shared_ptr<BoundaryContext> c;GEOSGeometry* point;
  BoundaryPoint(std::shared_ptr<BoundaryContext> ctx,const Point& p):c(std::move(ctx)),point(GEOSGeom_createPointFromXY_r(c->h,p[0],p[1])){if(!point)throw std::runtime_error(c->error);}
  ~BoundaryPoint(){GEOSGeom_destroy_r(c->h,point);}
};
struct PreparedBoundary {
  std::shared_ptr<BoundaryContext> c;GEOSGeometry* geometry=nullptr;const GEOSPreparedGeometry* prepared=nullptr;
  PreparedBoundary(std::shared_ptr<BoundaryContext> ctx,const Geometry& boundary):c(std::move(ctx)) {
    const auto bytes=boundary.wkb();auto reader=GEOSWKBReader_create_r(c->h);
    geometry=GEOSWKBReader_read_r(c->h,reader,reinterpret_cast<const unsigned char*>(bytes.data()),bytes.size());GEOSWKBReader_destroy_r(c->h,reader);
    if(!geometry)throw std::runtime_error(c->error);prepared=GEOSPrepare_r(c->h,geometry);if(!prepared)throw std::runtime_error(c->error);
  }
  ~PreparedBoundary(){if(prepared)GEOSPreparedGeom_destroy_r(c->h,prepared);if(geometry)GEOSGeom_destroy_r(c->h,geometry);}
  bool within(const BoundaryPoint& p,double d) const {auto r=GEOSPreparedDistanceWithin_r(c->h,prepared,p.point,d);if(r==2)throw std::runtime_error(c->error);return r;}
};
const Geometry& disk(const Point& c) {
  Cell key{std::llround(c[0]/cell-.5),std::llround(c[1]/cell-.5)};
  auto found=disk_cache.find(key);
  if(found==disk_cache.end())found=disk_cache.emplace(key,Geometry::point(c).buffer(radius,8)).first;
  return found->second;
}
std::vector<size_t> centreCandidates(const DiskField& f,const Point& p,double pad=0) {
  return f.index->radius(p,radius+pad+1e-10);
}
bool diskContains(const DiskField& f,const Point& p,bool& boundary) {
  const auto id=f.index->nearestWithin(p,radius+1e-9);if(id==size_t(-1))return false;const auto& c=f.centres[id];
  double d=std::hypot(p[0]-c[0],p[1]-c[1]);
  if(d<radius*std::cos(M_PI/32)-1e-9)return true;
  if(d>radius+1e-9)return false;
  bool covered=false;
  auto point=Geometry::point(p);
  for(auto k:centreCandidates(f,p)) {
    const auto& g=disk(f.centres[k]);
    if(g.boundary().distance(point)<1e-9)boundary=true;
    covered|=g.coversXY(p);
  }
  return covered;
}
struct Source {Geometry domain;std::unique_ptr<PreparedBoundary> boundary;Point plane;size_t rank=0;};
struct CellCircle {Point centre{0,0,0};double radius=0;bool usable=false;};
CellCircle paddedCellCircle(const Point& lo,const Point& hi) {
  CellCircle c;
  for(int axis=0;axis<2;++axis) {
    if(!std::isfinite(lo[axis]) || !std::isfinite(hi[axis]) || lo[axis]>hi[axis])return c;
    c.centre[axis]=.5*lo[axis]+.5*hi[axis];
  }
  const double dx=std::max(c.centre[0]-lo[0],hi[0]-c.centre[0]);
  const double dy=std::max(c.centre[1]-lo[1],hi[1]-c.centre[1]);
  const double base=std::hypot(dx,dy);
  const double guard=4e-6+512*DBL_EPSILON*(1+std::abs(lo[0])+std::abs(lo[1])+
    std::abs(hi[0])+std::abs(hi[1])+std::abs(c.centre[0])+std::abs(c.centre[1])+base);
  c.radius=std::nextafter(base+guard,INFINITY);c.usable=std::isfinite(c.radius);
  return c;
}
// A disk covering the complete padded box and an extra >4um cannot cross the
// source boundary when this exact prepared-distance predicate is false.
// Then its centre membership certifies the entire cell as inside or outside.
// Ambiguous/near-boundary candidates retain all original per-point logic.
int sourceCellRelation(const Source& source,const CellCircle& circle,const BoundaryPoint& probe) {
  if(!circle.usable || source.boundary->within(probe,circle.radius))return 0;
  return source.domain.coversXY(circle.centre)?1:-1;
}
struct Rejected {Geometry domain;Point plane;std::unique_ptr<PreparedBoundary> boundary;std::array<double,4> bounds;};
struct CellHash {size_t operator()(const Cell& x) const {auto a=std::hash<long long>{}(x.first),b=std::hash<long long>{}(x.second);return a^(b+0x9e3779b97f4a7c15ULL+(a<<6)+(a>>2));}};
struct CellCandidates {
  std::vector<size_t> sources,fields,rejects,full_sources;
  bool fullSource(size_t i)const{return std::binary_search(full_sources.begin(),full_sources.end(),i);}
};
bool queryOverlap(const std::array<double,4>& b,const Point& p,double pad=0) {
  return b[0]<=p[0]+pad && b[2]>=p[0]-pad && b[1]<=p[1]+pad && b[3]>=p[1]-pad;
}
Geometry polygonsOnly(const Geometry& g) {
  if(g.type()==GEOS_POLYGON || g.type()==GEOS_MULTIPOLYGON)return g;
  return Geometry::unite(g.parts(GEOS_POLYGON));
}
Json::Value readJsonFile(const std::string& path) {std::ifstream f(path);Json::Value j;Json::CharReaderBuilder b;std::string e;if(!f || !Json::parseFromStream(b,f,&j,&e))throw std::runtime_error("Cannot read "+path+": "+e);return j;}
// Only queried when neither an existing blocked source nor the admitted
// support height proves the result. No global rejected mesh is constructed.
struct VirtualRejected {
  struct Candidate {Geometry original,domain,display;Point plane;double area=0;bool loaded=false,mixed_domain=false;std::unique_ptr<PreparedBoundary> boundary;};
  struct Quarantine {Geometry domain;Point plane;};
  struct Context {double low=INFINITY,high=-INFINITY;Geometry buffer;bool range_ready=false,buffer_ready=false;};
  const SurfaceMap& admitted;const std::vector<Source>& sources;std::shared_ptr<BoundaryContext> bc;
  std::vector<Candidate> candidates;std::vector<Quarantine> quarantine;
  OrderedBoundsIndex candidate_index,quarantine_index,admitted_index;
  XYIndex observations;
  std::vector<Context> contexts;
  std::map<Cell,Geometry> footprints;
  size_t queries=0,candidate_tests=0,positive=0,boundary_uncertain=0,context_buffers=0;
  VirtualRejected(const SurfaceMap& map,const std::vector<Source>& s,std::shared_ptr<BoundaryContext> ctx):admitted(map),sources(s),bc(std::move(ctx)),observations(map.raw),contexts(map.regions.size()) {
    if(!legacy_v8_memory::detail::active_memory_evidence)
      throw std::runtime_error("Lazy rejected evidence is unavailable in memory");
    const auto& memory=*legacy_v8_memory::detail::active_memory_evidence;
    for(const auto& region:memory.floor_candidates) {
      Candidate c;c.original=region.domain;c.plane=region.plane;
      candidate_index.insert(candidates.size(),c.original);candidates.push_back(std::move(c));
    }
    for(const auto& row:memory.side_review["components"])
      if(row.isMember("quarantined_wkt") && row["quarantined_area_m2"].asDouble()>0 && row["fitted_plane"].size()==3) {
        Quarantine q{Geometry::wkt(row["quarantined_wkt"].asString()),jsonPoint(row["fitted_plane"])};
        quarantine_index.insert(quarantine.size(),q.domain);quarantine.push_back(std::move(q));
      }
    for(size_t i=0;i<map.regions.size();++i)admitted_index.insert(i,map.regions[i].domain);
  }
  Candidate& candidate(size_t i) {
    auto& c=candidates[i];if(c.loaded)return c;c.domain=c.original;
    // GEOSBoundary is undefined for GeometryCollection, including EMPTY.
    // An empty original cannot contribute a displayed rejected surface.
    if(c.domain.empty()){c.loaded=true;return c;}
    std::vector<Geometry> cuts;
    for(auto j:quarantine_index.query(c.domain.bounds())) {
      const auto& q=quarantine[j];if(c.domain.intersects(q.domain)){
        auto part=c.domain.intersection(q.domain).heightCompatible(c.plane,q.plane,.05);if(!part.empty())cuts.push_back(part);
      }
    }
    if(!cuts.empty())c.domain=c.domain.difference(Geometry::unite(cuts));
    if(c.domain.empty()){c.loaded=true;return c;}
    c.display=polygonsOnly(c.domain.precision(1e-7));c.area=c.domain.area();c.loaded=true;
    if(c.display.empty())return c;
    c.mixed_domain=c.domain.type()!=GEOS_POLYGON && c.domain.type()!=GEOS_MULTIPOLYGON;
    c.boundary.reset(new PreparedBoundary(bc,(c.mixed_domain?c.display:c.domain).boundary()));return c;
  }
  bool obstacleAt(Candidate& c,const Point& p,bool& uncertain) {
    std::set<Cell> cells;
    for(auto i:observations.radius(p,.09+.04/std::sqrt(2.)+2e-6)) {
      const auto& q=admitted.raw[i];const double dz=q[2]-planeHeight(c.plane,q);if(dz<.24 || dz>.65)continue;
      // The original observation test is distance to the complete domain.
      // Lines/points in a mixed collection must still contribute at 0.09 m;
      // only polygonal domains admit the faster boundary-distance reduction.
      bool near;
      if(c.mixed_domain)near=c.domain.distance(Geometry::point(q))<=.09;
      else {near=c.domain.coversXY(q);if(!near){BoundaryPoint probe(bc,q);near=c.boundary->within(probe,.09);}}
      if(near)cells.emplace(std::floor(q[0]/.04),std::floor(q[1]/.04));
    }
    const BoundaryPoint probe(bc,p);
    for(auto cell:cells) {
      auto it=footprints.find(cell);
      if(it==footprints.end())it=footprints.emplace(cell,Geometry::point({(cell.first+.5)*.04,(cell.second+.5)*.04,0}).buffer(.09,8).precision(1e-7)).first;
      if(it->second.coversXY(p)){if(it->second.boundary().distance(Geometry::point(p))<=2e-6)uncertain=true;return true;}
    }
    return false;
  }
  bool contextAt(Candidate& c,const Point& p,const BoundaryPoint& probe,bool& uncertain) {
    for(auto i:admitted_index.query({p[0]-2.50001,p[1]-2.50001,p[0]+2.50001,p[1]+2.50001})) {
      const auto& a=admitted.regions[i];if(std::hypot(a.plane[0],a.plane[1])>.55)continue;
      if(std::hypot(c.plane[0]-a.plane[0],c.plane[1]-a.plane[1])>.15)continue;
      const auto z=planeHeight(c.plane,p),dz=std::abs(z-planeHeight(a.plane,p));if(dz>.35)continue;
      if(std::abs(dz-.35)<1e-6)uncertain=true;
      auto& context=contexts[i];
      if(!context.range_ready) {
        for(const auto& poly:a.domain.parts(GEOS_POLYGON))for(const auto& q:poly.coordinates()) {
          const double h=planeHeight(a.plane,q);context.low=std::min(context.low,h);context.high=std::max(context.high,h);
        }
        context.range_ready=true;
      }
      if(z<context.low-.12 || z>context.high+.12)continue;
      if(std::min(std::abs(z-context.low+.12),std::abs(z-context.high-.12))<1e-6)uncertain=true;
      if(a.domain.coversXY(p) || sources[i].boundary->within(probe,2.5*std::cos(M_PI/64)-2e-6))return true;
      if(!sources[i].boundary->within(probe,2.5+2e-6))continue;
      if(!context.buffer_ready){context.buffer=a.domain.buffer(2.5).precision(1e-7);context.buffer_ready=true;++context_buffers;}
      if(context.buffer.coversXY(p))return true;
    }
    return false;
  }
  bool point(const Point& p) {
    ++queries;const BoundaryPoint probe(bc,p);std::vector<Point> upstream,displayed;
    const auto admitted_near=admitted_index.query({p[0]-2e-6,p[1]-2e-6,p[0]+2e-6,p[1]+2e-6});
    for(auto i:candidate_index.query({p[0]-2e-6,p[1]-2e-6,p[0]+2e-6,p[1]+2e-6})) {
      ++candidate_tests;auto& c=candidate(i);if(c.display.empty() || !c.display.coversXY(p))continue;
      if(c.area<1e-8)continue;
      bool uncertain=c.boundary->within(probe,2e-6);
      if(!obstacleAt(c,p,uncertain))continue;
      const double z=planeHeight(c.plane,p);bool represented=false;
      for(auto j:admitted_near) {
        const auto& a=admitted.regions[j];const double dz=std::abs(z-planeHeight(a.plane,p));
        if(dz<=.35 && a.domain.coversXY(p)){represented=true;break;}
        if(sources[j].boundary->within(probe,2e-6) || std::abs(dz-.35)<1e-6)uncertain=true;
      }
      if(represented || !contextAt(c,p,probe,uncertain))continue;
      bool hidden=false;for(const auto& a:upstream)if(std::abs(z-planeHeight(a,p))<=.35){hidden=true;break;}
      if(hidden)continue;upstream.push_back(c.plane);
      // appendRejectedDisplay: original visible support and earlier projected
      // evidence hide a rejected patch, with its original extra height guard.
      for(auto j:admitted_near) {
        const auto& a=admitted.regions[j];const double dz=std::abs(z-planeHeight(a.plane,p));
        if(dz<=.35000001 && sources[j].domain.coversXY(p)){hidden=true;break;}
        if(dz<=.350001 && sources[j].boundary->within(probe,2e-6))uncertain=true;
      }
      for(const auto& a:displayed)if(std::abs(z-planeHeight(a,p))<=.35000001){hidden=true;break;}
      if(hidden)continue;displayed.push_back(c.plane);
      if(uncertain)++boundary_uncertain;
      if(std::abs(z-p[2])<=.15){++positive;return true;}
    }
    return false;
  }
};
void saveCosts(const std::string& path,const std::vector<int32_t>& values) {
  std::ofstream f(path,std::ios::binary);f.write("\x93NUMPY\x01\x00",8);
  std::string h="{'descr': '<i4', 'fortran_order': False, 'shape': ("+std::to_string(values.size())+",), }";
  h.append((64-(10+h.size()+1)%64)%64,' ');h+='\n';
  uint16_t n=uint16_t(h.size());f.write(reinterpret_cast<const char*>(&n),2);f<<h;
  f.write(reinterpret_cast<const char*>(values.data()),values.size()*4);f.close();if(!f)throw std::runtime_error("Cannot save costs");
}
// The exact region/protected-evidence part of SurfaceMap::canonicalize. Costs
// never consume its mesh, mesh ownership, joins, or roadmap. Preserve the
// original source-vector pair order and anchor-plane acceptance thresholds.
void canonicalizeEvidence(SurfaceMap& map) {
  const auto n=map.regions.size();std::set<int> ids;
  for(const auto& r:map.regions)if(!ids.insert(r.id).second)throw std::invalid_argument("Duplicate region id");
  std::vector<size_t> parent(n);std::iota(parent.begin(),parent.end(),0);
  std::map<size_t,std::vector<size_t>> members;for(size_t i=0;i<n;++i)members[i]={i};
  auto root=[&](size_t i){while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}return i;};
  OrderedBoundsIndex index;for(size_t i=0;i<n;++i)index.insert(i,map.regions[i].domain);
  for(size_t i=0;i<n;++i)for(auto j:index.query(map.regions[i].domain.bounds())) {
    if(j<=i || map.regions[i].unresolved || map.regions[j].unresolved)continue;
    auto a=root(i),b=root(j);if(a==b)continue;if(map.regions[a].id>map.regions[b].id)std::swap(a,b);
    bool equivalent=true;
    for(auto k:members[b]) {
      if(map.regions[k].domain.empty())continue;
      auto box=map.regions[k].domain.bounds();Point delta;
      for(int d=0;d<3;++d)delta[d]=map.regions[k].plane[d]-map.regions[a].plane[d];
      for(double x:{box[0],box[2]})for(double y:{box[1],box[3]})
        if(std::abs(planeHeight(delta,{x,y,0}))>1e-8)equivalent=false;
    }
    // Plane/anchor equivalence is necessary for merging. Check it before any
    // pair geometry; moving root path compression earlier changes no grouping.
    if(!equivalent)continue;
    if(!map.regions[i].domain.intersects(map.regions[j].domain))continue;
    auto contact=map.regions[i].domain.intersection(map.regions[j].domain);
    if(contact.area()<=1e-12 && contact.length()<=1e-8)continue;
    parent[b]=a;members[a].insert(members[a].end(),members[b].begin(),members[b].end());members.erase(b);
  }
  std::vector<size_t> order;for(const auto& item:members)order.push_back(item.first);
  std::sort(order.begin(),order.end(),[&](size_t a,size_t b){return map.regions[a].id<map.regions[b].id;});
  std::vector<Region> out;out.reserve(order.size());
  for(auto anchor:order) {
    Region r=map.regions[anchor];std::set<size_t> protected_ids;std::set<int> sources;std::vector<Geometry> domains;
    for(auto i:members[anchor]) {
      domains.push_back(map.regions[i].domain);
      protected_ids.insert(map.regions[i].protected_obstacles.begin(),map.regions[i].protected_obstacles.end());
      const auto source=map.regions[i].metadata["source_region_ids"];
      if(source.isArray())for(const auto& id:source)sources.insert(id.asInt());else sources.insert(map.regions[i].id);
    }
    r.protected_obstacles.assign(protected_ids.begin(),protected_ids.end());
    r.metadata["source_region_ids"]=Json::Value(Json::arrayValue);for(auto id:sources)r.metadata["source_region_ids"].append(id);
    if(members[anchor].size()>1) {
      r.domain=Geometry::unite(domains);r.motion=r.domain.buffer(1e-8);
    } else if(r.motion.empty()) {
      r.motion=r.domain.buffer(1e-8);
    }
    out.push_back(std::move(r));
  }
  map.canonical_report["input_regions"]=Json::UInt64(n);map.canonical_report["regions"]=Json::UInt64(out.size());
  map.canonical_report["merged_regions"]=Json::UInt64(n-out.size());map.canonical_report["mesh_not_materialized"]=true;
  map.regions=std::move(out);map.triangles.clear();map.owners.clear();map.joins=Json::Value(Json::arrayValue);
}
SurfaceMap loadEvidence(const std::string& source) {
  auto value=readJsonFile(source+"/map/surface_summary.json");SurfaceMap map;
  if(!value["region_reports"].isArray())throw std::invalid_argument("TGS region_reports required");
  for(const auto& row:value["region_reports"]) {
    if(!row["id"].isInt())throw std::invalid_argument("Integer region id required");
    Region r;r.id=row["id"].asInt();r.plane=jsonPoint(row["fitted_plane"]);
    r.domain=Geometry::wkt(row["final_footprint_wkt"].asString());r.metadata=row;normalizeRegionGeometry(r);
    r.unresolved=row["source_order_clipping"]["status"].asString()=="coincident_opposite_clip_sides_unresolved";
    for(const auto& id:row["source_order_clipping"]["protected_obstacle_raw_ids"]) {
      if(!id.isUInt64())throw std::invalid_argument("Protected obstacle ids must be nonnegative integers");r.protected_obstacles.push_back(id.asUInt64());
    }
    map.regions.push_back(std::move(r));
  }
  const double precision=value.get("geometry_precision_grid_m",0).asDouble();
  if(!std::isfinite(precision) || precision<0)throw std::invalid_argument("Invalid geometry precision");
  // Same first canonicalization / precision / motion order as v2 fromJson.
  canonicalizeEvidence(map);
  if(precision>0)for(auto& r:map.regions) {
    r.domain=r.domain.precision(precision);r.motion=r.domain.buffer(1e-8);
  }
  auto raw=readNpy(source+"/map/planner_obstacles.npy");
  if(raw.shape.size()!=2 || raw.shape[1]!=3 || !raw.shape[0])throw std::invalid_argument("Nonempty Nx3 obstacle array required");
  auto xyz=raw.doubles();map.raw.reserve(raw.shape[0]);
  for(size_t i=0;i<raw.shape[0];++i){Point p{xyz[3*i],xyz[3*i+1],xyz[3*i+2]};if(!finite(p))throw std::invalid_argument("Nonfinite obstacle array");map.raw.push_back(p);}
  return map;
}
}
namespace tgs {
// Cost-only constructor local to this executable. The existing shared-library
// constructor always canonicalizes a mesh, even with prepare_search=false.
// This version uses region-aligned residual and contact-height preparation v8.
GlobalPlanner::Impl::Impl(SurfaceMap value,GlobalParameters parameters,bool prepare_search):map(std::move(value)),p(parameters) {
  if(prepare_search)throw std::invalid_argument("This executable supports cost samples only");
  p.validate();if(!legacy_v8_memory::detail::final_map_prepared)canonicalizeEvidence(map);
  if(map.regions.empty())throw std::invalid_argument("No finite TGS regions");
  std::vector<IndexEntry> indexed;
  for(size_t i=0;i<map.regions.size();++i) {
    by_id[map.regions[i].id]=i;
    motion_bounds.push_back(map.regions[i].motion.empty()?std::array<double,4>{INFINITY,INFINITY,-INFINITY,-INFINITY}:map.regions[i].motion.bounds());
    const auto& b=motion_bounds.back();if(b[0]<=b[2] && b[1]<=b[3])indexed.emplace_back(IndexBox(IndexPoint(b[0],b[1]),IndexPoint(b[2],b[3])),i);
  }
  motion_index=MotionIndex(indexed.begin(),indexed.end());
  report["planner_backend"]="cost_only_region_evidence";report["canonical_surface"]=map.canonical_report;
  obstacles();
}
Json::Value GlobalPlanner::binaryDisplay(SurfaceMap map,GlobalParameters parameters) {
  const bool trace=std::getenv("TGS_TRACE_COST")!=nullptr;
  const auto started=std::chrono::steady_clock::now();
  Impl view(std::move(map),parameters,false);
  const auto boundary_context=std::make_shared<BoundaryContext>();
  radius=(parameters.radius+parameters.obstacle_margin+cell/std::sqrt(2.))/std::cos(M_PI/32);
  std::map<int,DiskField> fields;
  std::set<Cell> all_cells;
  for(const auto& item:view.fields) {
    std::set<Cell> cells;for(const auto& p:item.second.points)cells.emplace(std::floor(p[0]/cell),std::floor(p[1]/cell));
    all_cells.insert(cells.begin(),cells.end());
    auto& f=fields[item.first];for(auto c:cells)f.centres.push_back({(c.first+.5)*cell,(c.second+.5)*cell,0});
    f.index.reset(new XYIndex(f.centres));
  }
  Cloud global_centres;global_centres.reserve(all_cells.size());for(auto c:all_cells)global_centres.push_back({(c.first+.5)*cell,(c.second+.5)*cell,0});
  XYIndex global_obstacles(global_centres);
  std::vector<size_t> ordered(view.map.regions.size());std::iota(ordered.begin(),ordered.end(),0);
  auto priority=[](const Region& r){auto kind=r.metadata["surface_authority"].asString();return kind=="recorded_walk_strip"?0:r.metadata.get("recorded_walk_authority",false).asBool()?1:kind=="observed_lateral_band"?3:2;};
  std::stable_sort(ordered.begin(),ordered.end(),[&](size_t a,size_t b){const auto& x=view.map.regions[a];const auto& y=view.map.regions[b];return std::make_pair(priority(x),x.id)<std::make_pair(priority(y),y.id);});
  std::vector<Source> sources(view.map.regions.size());
  for(size_t rank=0;rank<ordered.size();++rank){auto i=ordered[rank];auto d=view.map.regions[i].domain.precision(1e-9);sources[i]={d,std::unique_ptr<PreparedBoundary>(new PreparedBoundary(boundary_context,d.boundary())),view.map.regions[i].plane,rank};}
  std::vector<Rejected> reject;OrderedBoundsIndex reject_index;
  for(const auto& t:rejected) {
    const auto& a=t[0];const auto& b=t[1];const auto& c=t[2];
    double nx=(b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]);
    double ny=(b[2]-a[2])*(c[0]-a[0])-(b[0]-a[0])*(c[2]-a[2]);
    double nz=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
    if(std::abs(nz)<=1e-12)continue;
    Point plane{-nx/nz,-ny/nz,a[2]+nx/nz*a[0]+ny/nz*a[1]};
    auto d=Geometry::polygon({a,b,c});reject_index.insert(reject.size(),d);reject.push_back({d,plane,std::unique_ptr<PreparedBoundary>(new PreparedBoundary(boundary_context,d.boundary())),d.bounds()});
  }
  std::unordered_map<Cell,CellCandidates,CellHash> candidate_cache;candidate_cache.reserve(65536);
  size_t cell_bbox_sources=0,cell_inside_sources=0,cell_outside_sources=0,cell_boundary_sources=0;
  size_t certified_main_points=0,certified_proof_points=0;
  const bool cell_certificates=std::getenv("TGS_COST_DISABLE_CELL_CERTIFICATES")==nullptr;
  auto cellCandidates=[&](const Point& p)->const CellCandidates& {
    Cell key{std::floor(p[0]/.1),std::floor(p[1]/.1)};auto found=candidate_cache.find(key);if(found!=candidate_cache.end())return found->second;
    const double pad=2e-5;Point lo{key.first*.1-pad,key.second*.1-pad,0},hi{(key.first+1)*.1+pad,(key.second+1)*.1+pad,0};
    for(int n=0;n<8;++n)for(int axis=0;axis<2;++axis){lo[axis]=std::nextafter(lo[axis],-INFINITY);hi[axis]=std::nextafter(hi[axis],INFINITY);}
    CellCandidates value;value.fields=view.candidates(lo,hi);cell_bbox_sources+=value.fields.size();
    if(cell_certificates) {
      const auto circle=paddedCellCircle(lo,hi);const BoundaryPoint centre(boundary_context,circle.centre);
      for(auto i:value.fields) {
        const int relation=sourceCellRelation(sources[i],circle,centre);
        if(relation<0){++cell_outside_sources;continue;}
        value.sources.push_back(i);
        if(relation>0){value.full_sources.push_back(i);++cell_inside_sources;}
        else ++cell_boundary_sources;
      }
      std::sort(value.full_sources.begin(),value.full_sources.end());
    } else value.sources=value.fields;
    std::sort(value.sources.begin(),value.sources.end(),[&](size_t a,size_t b){return sources[a].rank<sources[b].rank;});
    value.rejects=reject_index.query({lo[0],lo[1],hi[0],hi[1]});return candidate_cache.emplace(key,std::move(value)).first->second;
  };
  auto sortedCandidates=[&](const Point& p,double)->const std::vector<size_t>& {return cellCandidates(p).sources;};
  auto nearbyFields=[&](const Point& p)->const std::vector<size_t>& {return cellCandidates(p).fields;};
  std::unique_ptr<VirtualRejected> virtual_rejected;
  size_t support_exclusion_proofs=0;
  auto projectedCost=[&](const Point& p,const BoundaryPoint* existing=nullptr) {
    std::unique_ptr<BoundaryPoint> owned;
    if(!existing){owned.reset(new BoundaryPoint(boundary_context,p));existing=owned.get();}
    // A rejected plane that can match the reference within .15 is necessarily
    // subtracted by an admitted plane within .20: .15+.20 <= .35.
    const auto& cached=cellCandidates(p);
    // This proof concerns source-domain membership; source ordering cannot
    // change the Boolean existence result. Motion field candidates stay raw.
    for(auto i:cached.sources) {
      if(!queryOverlap(view.motion_bounds[i],p))continue;
      if(std::abs(planeHeight(sources[i].plane,p)-p[2])>.20-1e-8)continue;
      if(cached.fullSource(i)){++certified_proof_points;++support_exclusion_proofs;return false;}
      if(sources[i].domain.coversXY(p) && !sources[i].boundary->within(*existing,2e-6)){
        ++support_exclusion_proofs;return false;
      }
    }
    if(!virtual_rejected)virtual_rejected.reset(new VirtualRejected(view.map,sources,boundary_context));
    return virtual_rejected->point(p);
  };
  // The fallback reconstructs only a 40 micrometre neighbourhood; all source
  // domains and the original ordered set operations remain unchanged there.
  auto localQuery=[&](const Point& p) {
    const double pad=2e-5;
    auto window=Geometry::box(p[0]-pad,p[1]-pad,p[0]+pad,p[1]+pad);
    std::vector<std::pair<Geometry,Point>> visible;
    for(auto i:sortedCandidates(p,pad)) {
      if(!queryOverlap(view.motion_bounds[i],p,pad))continue;
      const auto& s=sources[i];if(!s.domain.intersects(window))continue;
      auto d=s.domain.intersection(window);std::vector<Geometry> duplicates;
      for(const auto& prev:visible)if(d.intersects(prev.first))duplicates.push_back(d.intersection(prev.first).heightCompatible(s.plane,prev.second,.35));
      if(!duplicates.empty())d=d.difference(Geometry::unite(duplicates)).precision(1e-9);
      d=polygonsOnly(d);if(d.empty())continue;visible.emplace_back(d,s.plane);
      if(trace && d.coversXY(p))std::cerr<<" LOCAL source="<<view.map.regions[i].id<<" dz="<<std::setprecision(17)<<planeHeight(s.plane,p)-p[2]<<'\n';
      if(std::abs(planeHeight(s.plane,p)-p[2])>.15 || !d.coversXY(p))continue;
      for(auto j:nearbyFields(p)) {
        if(!queryOverlap(view.motion_bounds[j],p))continue;
        const auto& other=view.map.regions[j];auto f=fields.find(other.id);if(f==fields.end())continue;
        if(!d.intersects(other.motion))continue;
        auto common=d.intersection(other.motion).heightCompatible(s.plane,other.plane,parameters.surface_tolerance+1e-8);
        if(common.empty())continue;
        std::vector<Geometry> masks;
        for(auto k:centreCandidates(f->second,p,std::sqrt(2.)*pad))masks.push_back(polygonsOnly(common.intersection(disk(f->second.centres[k]))));
        const auto area=polygonsOnly(Geometry::unite(masks));if(!area.empty() && area.coversXY(p)){if(trace)std::cerr<<" LOCAL blocked field="<<other.id<<'\n';return true;}
      }
    }
    const auto& ids=cellCandidates(p).rejects;
    for(auto i:ids) {
      if(!queryOverlap(reject[i].bounds,p,pad))continue;
      const auto& r=reject[i];auto d=r.domain.intersection(window);if(d.empty())continue;std::vector<Geometry> cuts;
      for(const auto& f:visible) {
        if(!d.intersects(f.first) && d.distance(f.first)>2e-6)continue;
        auto common=f.first.heightCompatible(r.plane,f.second,.35000001);
        if(!common.empty())cuts.push_back(common.buffer(1e-6,8));
      }
      if(!cuts.empty())d=d.difference(Geometry::unite(cuts,1e-7),1e-7);
      d=polygonsOnly(d);if(d.empty())continue;visible.emplace_back(d,r.plane);
      if(std::abs(planeHeight(r.plane,p)-p[2])<=.15 && d.coversXY(p)){if(trace)std::cerr<<" LOCAL blocked reject="<<i<<" dz="<<planeHeight(r.plane,p)-p[2]<<'\n';return true;}
    }
    return false;
  };
  results.assign(samples.size(),0);size_t fallbacks=0,field_tests=0,proven_free=0;
  int requested=3;if(const char* setting=std::getenv("TGS_COST_WORKERS"))requested=std::stoi(setting);
  if(requested<1 || requested>16)throw std::invalid_argument("TGS_COST_WORKERS must be in 1..16");
  const size_t workers=std::min(size_t(requested),std::max(size_t(1),samples.size()));
  // A fresh helper is single-threaded. Fork only after all immutable evidence
  // and shared spatial structures have been prepared in this process.
  if(workers>1) {
    if(std::getenv("TGS_COST_PREWARM_QUERY_INDICES")) {
    for(size_t i=0;i<sources.size();++i)if(!sources[i].domain.empty()) {
      const auto b=sources[i].domain.bounds();Point p{.5*b[0]+.5*b[2],.5*b[1]+.5*b[3],0};
      sources[i].domain.coversXY(p);if(!view.map.regions[i].motion.empty())view.map.regions[i].motion.coversXY(p);
      BoundaryPoint probe(boundary_context,p);sources[i].boundary->within(probe,2e-6);
    }
    for(const auto& r:reject) {
      Point p{.5*r.bounds[0]+.5*r.bounds[2],.5*r.bounds[1]+.5*r.bounds[3],0};BoundaryPoint probe(boundary_context,p);r.boundary->within(probe,2e-6);
    }
    }
    if(no_precomputed_rejected && !virtual_rejected)virtual_rejected.reset(new VirtualRejected(view.map,sources,boundary_context));
  }
#if defined(__GLIBC__)
  // Do not copy released geometry/cache arenas into every query process.
  if(legacy_v8_memory::detail::final_map_prepared||legacy_v8_memory::detail::coherent_batch_prepared)malloc_trim(0);
#endif
  const double preparation_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
  std::vector<std::array<int,2>> channels(workers,{-1,-1});std::vector<pid_t> children(workers,-1);
  int32_t* shared=nullptr;int32_t* output_costs=results.data();
  bool is_child=false,fork_failed=false;size_t worker=0,first=0,last=samples.size();
  if(workers>1) {
    void* memory=mmap(nullptr,samples.size()*sizeof(int32_t),PROT_READ|PROT_WRITE,MAP_SHARED|MAP_ANONYMOUS,-1,0);
    if(memory==MAP_FAILED)throw std::runtime_error("Cannot allocate shared cost output");
    shared=static_cast<int32_t*>(memory);output_costs=shared;
    for(size_t w=0;w<workers;++w)if(pipe(channels[w].data())<0) {
      for(auto& channel:channels){if(channel[0]>=0)close(channel[0]);if(channel[1]>=0)close(channel[1]);}
      munmap(shared,samples.size()*sizeof(int32_t));throw std::runtime_error("Cannot create cost-worker pipe");
    }
    for(size_t w=0;w<workers;++w) {
      const pid_t child=fork();
      if(child<0){fork_failed=true;break;}
      if(child==0) {
        is_child=true;worker=w;first=samples.size()*w/workers;last=samples.size()*(w+1)/workers;
        for(size_t j=0;j<workers;++j){close(channels[j][0]);if(j!=w)close(channels[j][1]);}
        break;
      }
      children[w]=child;
    }
    if(!is_child) {
      first=last=0;
      for(size_t w=0;w<workers;++w){close(channels[w][1]);if(children[w]<0){close(channels[w][0]);channels[w][0]=-1;}}
    }
  }
  const auto query_started=std::chrono::steady_clock::now();
  for(size_t k=first;k<last;++k) {
    const auto& p=samples[k];bool boundary=false,blocked=false;
    if(trace)std::cerr<<"QUERY "<<k<<' '<<std::setprecision(17)<<p[0]<<' '<<p[1]<<' '<<p[2]<<'\n';
    const auto& cell_candidates=cellCandidates(p);
    if(!global_obstacles.radiusAtLeast(p,radius+2e-6,1)) {
      bool possible_rejected=false;for(auto i:cell_candidates.rejects)if(queryOverlap(reject[i].bounds,p,2e-6)){possible_rejected=true;break;}
      if(!possible_rejected){++proven_free;if(no_precomputed_rejected)output_costs[k]=projectedCost(p)?255:0;continue;}
    }
    const BoundaryPoint point(boundary_context,p);std::vector<Point> visible;
    const auto& ids=cell_candidates.sources;
    for(auto i:ids) {
      if(!queryOverlap(view.motion_bounds[i],p,2e-6))continue;
      const auto& s=sources[i];if(s.domain.empty())continue;
      if(cell_candidates.fullSource(i))++certified_main_points;
      else {
        if(s.boundary->within(point,2e-6))boundary=true;
        if(!s.domain.coversXY(p))continue;
      }
      const double z=planeHeight(s.plane,p);bool hidden=false;
      for(const auto& v:visible){double dz=std::abs(z-planeHeight(v,p));if(std::abs(dz-.35)<1e-8)boundary=true;if(dz<=.35){hidden=true;break;}}
      if(hidden)continue;visible.push_back(s.plane);
      if(trace)std::cerr<<" FAST source="<<view.map.regions[i].id<<" dz="<<z-p[2]<<'\n';
      if(std::abs(std::abs(z-p[2])-.15)<1e-8)boundary=true;
      if(std::abs(z-p[2])>.15)continue;
      for(auto j:nearbyFields(p)) {
        if(!queryOverlap(view.motion_bounds[j],p))continue;
        const auto& r=view.map.regions[j];auto f=fields.find(r.id);if(f==fields.end())continue;
        const double dz=std::abs(z-planeHeight(r.plane,p));
        if(std::abs(dz-parameters.surface_tolerance-1e-8)<1e-8)boundary=true;
        if(dz>parameters.surface_tolerance+1e-8 || !r.motion.coversXY(p))continue;
        ++field_tests;if(diskContains(f->second,p,boundary)){if(trace)std::cerr<<" FAST blocked field="<<r.id<<'\n';blocked=true;break;}
      }
    }
    for(auto i:cell_candidates.rejects) {
      if(!queryOverlap(reject[i].bounds,p,2e-6))continue;
      const auto& r=reject[i];if(r.boundary->within(point,2e-6))boundary=true;
      if(!r.domain.coversXY(p))continue;const double z=planeHeight(r.plane,p);bool hidden=false;
      for(const auto& v:visible){double dz=std::abs(z-planeHeight(v,p));if(std::abs(dz-.35000001)<1e-8)boundary=true;if(dz<=.35000001){hidden=true;break;}}
      if(hidden)continue;visible.push_back(r.plane);
      if(std::abs(std::abs(z-p[2])-.15)<1e-8)boundary=true;
      if(std::abs(z-p[2])<=.15)blocked=true;
    }
    if(trace)std::cerr<<" FAST final="<<blocked<<" boundary="<<boundary<<'\n';
    if(boundary || std::getenv("TGS_COST_FORCE_LOCAL")){++fallbacks;blocked=localQuery(p);}
    if(no_precomputed_rejected && !blocked)blocked=projectedCost(p,&point);
    output_costs[k]=blocked?255:0;
  }
  Json::Value report;report["samples"]=Json::UInt64(last-first);report["local_geometry_fallbacks"]=Json::UInt64(fallbacks);report["field_tests"]=Json::UInt64(field_tests);
  report["cell_bbox_sources"]=Json::UInt64(cell_bbox_sources);
  report["cell_certified_inside_sources"]=Json::UInt64(cell_inside_sources);
  report["cell_certified_outside_sources"]=Json::UInt64(cell_outside_sources);
  report["cell_uncertified_boundary_sources"]=Json::UInt64(cell_boundary_sources);
  report["certified_main_points"]=Json::UInt64(certified_main_points);
  report["certified_support_proof_points"]=Json::UInt64(certified_proof_points);
  report["fields"]=Json::UInt64(fields.size());report["disk_geometries_created"]=Json::UInt64(disk_cache.size());
  report["global_obstacle_free_proofs"]=Json::UInt64(proven_free);report["cached_query_cells"]=Json::UInt64(candidate_cache.size());report["boundary_distance_predicate"]="GEOSPreparedDistanceWithin";
  report["rejected_evidence_mode"]=no_precomputed_rejected?"lazy_candidate_point_projection":"precomputed_triangle_projection";
  report["admitted_support_exclusion_proofs"]=Json::UInt64(support_exclusion_proofs);
  if(virtual_rejected){report["virtual_rejected_queries"]=Json::UInt64(virtual_rejected->queries);report["virtual_rejected_candidate_tests"]=Json::UInt64(virtual_rejected->candidate_tests);report["virtual_rejected_positives"]=Json::UInt64(virtual_rejected->positive);report["virtual_rejected_boundary_uncertainties"]=Json::UInt64(virtual_rejected->boundary_uncertain);report["virtual_rejected_context_buffers"]=Json::UInt64(virtual_rejected->context_buffers);}
  report["query_worker_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-query_started).count();
  if(is_child) {
    report["worker"]=Json::UInt64(worker);Json::StreamWriterBuilder writer;writer["indentation"]="";const auto text=Json::writeString(writer,report);
    size_t sent=0;while(sent<text.size()){const auto n=write(channels[worker][1],text.data()+sent,text.size()-sent);if(n<0 && errno==EINTR)continue;if(n<=0)_exit(71);sent+=size_t(n);}
    close(channels[worker][1]);_exit(0);
  }
  if(workers>1) {
    Json::Value totals,worker_reports(Json::arrayValue);bool failed=fork_failed;
    const std::vector<std::string> counters={"samples","local_geometry_fallbacks","field_tests","disk_geometries_created","global_obstacle_free_proofs","cached_query_cells","admitted_support_exclusion_proofs","virtual_rejected_queries","virtual_rejected_candidate_tests","virtual_rejected_positives","virtual_rejected_boundary_uncertainties","virtual_rejected_context_buffers","cell_bbox_sources","cell_certified_inside_sources","cell_certified_outside_sources","cell_uncertified_boundary_sources","certified_main_points","certified_support_proof_points"};
    for(size_t w=0;w<workers;++w)if(children[w]>0) {
      std::string message;char buffer[4096];ssize_t n;
      while((n=read(channels[w][0],buffer,sizeof(buffer)))!=0){if(n<0 && errno==EINTR)continue;if(n<0){failed=true;break;}message.append(buffer,size_t(n));}
      close(channels[w][0]);int status=0;pid_t result;
      do{result=waitpid(children[w],&status,0);}while(result<0 && errno==EINTR);
      if(result<0 || !WIFEXITED(status) || WEXITSTATUS(status)!=0)failed=true;
      Json::Value child;Json::CharReaderBuilder builder;std::string error;std::unique_ptr<Json::CharReader> reader(builder.newCharReader());
      if(message.empty() || !reader->parse(message.data(),message.data()+message.size(),&child,&error)){failed=true;continue;}
      worker_reports.append(child);for(const auto& key:counters)totals[key]=Json::UInt64(totals[key].asUInt64()+child[key].asUInt64());
    }
    if(totals["samples"].asUInt64()!=samples.size())failed=true;
    if(!failed)std::copy(shared,shared+samples.size(),results.begin());
    munmap(shared,samples.size()*sizeof(int32_t));
    if(failed)throw std::runtime_error("A cost-query worker failed; no output published");
    for(const auto& key:counters)report[key]=totals[key];report["workers"]=worker_reports;
  }
  report["query_preparation_seconds"]=preparation_seconds;report["query_worker_count"]=Json::UInt64(workers);
  if(workers>1){report.removeMember("query_worker_seconds");report["query_parallel_wall_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-query_started).count();}
  report["parallel_query_backend"]=workers>1?"linux_fork_cow_evidence_shared_mmap_costs":"serial";
  report["worker_exit_statuses_checked"]=true;
  report["all_query_indices_prewarmed"]=std::getenv("TGS_COST_PREWARM_QUERY_INDICES")!=nullptr;
  report["classification_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
  report["cell_certificates_enabled"]=cell_certificates;
  report["obstacle_preparation"]=view.report;report["candidate_version"]="v8_contact_height_residual_and_source_circle";report["scope"]="saved-source-to-final-centroid-cost diagnostic, not a full mapping time";return report;
}
}
int main(int argc,char** argv) {try {
  if(argc!=4)throw std::runtime_error("cost_query SOURCE_MAP SAMPLES_NPY OUTPUT_COST_NPY");
  const std::string source=argv[1],target=argv[3];
  source_root=source;no_precomputed_rejected=std::getenv("TGS_COST_NO_PRECOMPUTED_REJECTED")!=nullptr;
  const bool exact_name=target.size()>=4 && target.substr(target.size()-4)==".npy";
  const std::string output=exact_name?target:target+".costs.npy";
  auto a=readNpy(argv[2]);auto d=a.doubles();
  if(a.shape.size()!=2 || a.shape[1]!=3)throw std::runtime_error("Nx3 samples required");
  for(size_t i=0;i<a.shape[0];++i)samples.push_back({d[3*i],d[3*i+1],d[3*i+2]});
  auto map=loadEvidence(source);
  if(!no_precomputed_rejected)rejected=readSurfaceMesh(source+"/map/blocked_regions.npz",true);
  auto report=GlobalPlanner::binaryDisplay(std::move(map));report["input_mode"]="region_and_obstacle_evidence_only";report["upstream_mesh_read"]=false;report["upstream_joins_read"]=false;report["intermediate_mesh_generated"]=false;saveCosts(output,results);
  std::ofstream(output+".json")<<report<<'\n';std::cout<<report<<std::endl;return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}}
