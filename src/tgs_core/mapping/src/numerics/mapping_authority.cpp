#include "deferred_mesh.hpp"
#include "tgs/source_mapping.hpp"
#include "spatial.hpp"
#include "ordered_bounds_index.hpp"
#include "upstream_config.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <unordered_set>
#include <stdexcept>
#include <tuple>
#include <limits>
#include <memory>
#include <atomic>
#include <future>
#include <chrono>
#include <cstdlib>
#include <iostream>

namespace tgs {
namespace {
bool overlap(const Geometry& a, const Geometry& b) {
  auto x = a.bounds(), y = b.bounds();
  return x[0] <= y[2] && y[0] <= x[2] && x[1] <= y[3] && y[1] <= x[3];
}
bool sameSheet(Point a, Point b, const Geometry& domain) {
  auto box = domain.bounds();
  for (double x : {box[0], box[2]})
    for (double y : {box[1], box[3]})
      if (std::abs(planeHeight(a,{x,y,0})-planeHeight(b,{x,y,0})) > .03) return false;
  return true;
}
void refresh(Region& r) {
  r.motion = r.domain.buffer(1e-8);
  r.metadata["id"] = r.id;
  r.metadata["fitted_plane"] = pointJson(r.plane);
  r.metadata["final_footprint_wkt"] = r.domain.wkt();
  r.metadata["final_area_m2"] = r.domain.area();
}
void appendTriangles(SurfaceMap& map, const Region& r, bool force=false) {
  if (deferIntermediateMesh() && !force) return;
  Geometry faces;
  try { faces = r.domain.triangulate(); }
  catch (const std::runtime_error&) {
    auto repaired = r.domain.precision(1e-7);
    double delta = r.domain.difference(repaired).area() + repaired.difference(r.domain).area();
    if (delta > std::max(1e-7,r.domain.area()*1e-7)) throw;
    faces = repaired.triangulate();
  }
  for (const auto& face : faces.parts(GEOS_POLYGON)) {
    auto q = face.coordinates();
    if(q.size()!=4) throw std::runtime_error("Expected finite triangle");
    Triangle t;
    for(int k=0;k<3;++k) { t[k]=q[k]; t[k][2]=planeHeight(r.plane,q[k]); }
    map.triangles.push_back(t); map.owners.push_back(r.id);
  }
}
} // namespace

std::vector<Region> trajectoryAnchoredRegions(const std::vector<Region>& candidates,
                                              const WalkSurface& walk, const Cloud& obstacles,
                                              Json::Value& report, bool trusted_execution) {
  struct RegionView { int id=-1; Point plane; Geometry domain; };
  struct Part { RegionView region; int seed=-1; size_t interval=0; bool direct=false; bool continuous_seam=false; int parent_region=-1; };
  std::vector<Part> parts;
  const bool indexed=upstreamIndexEnabled();
  OrderedBoundsIndex walk_index;
  if(indexed)for(size_t i=0;i<walk.patches.size();++i)
    if(walk.patches[i].core)walk_index.insert(i,walk.patches[i].domain);
  Cloud filtered=trusted_execution?filterExecutedBody(obstacles,walk,nullptr):obstacles;
  XYIndex tree(filtered);
  // Remove measured wall/body-height barriers BEFORE testing connected components.
  // No buffering is used to connect surfaces or bridge missing observations.
  size_t prepare_workers=1;
  if(const auto* value=std::getenv("TGS_ANCHOR_PREPARE_WORKERS")){
    const std::string text=value;size_t used=0;
    if(text.empty() || text.find('-')!=std::string::npos)throw std::invalid_argument("TGS_ANCHOR_PREPARE_WORKERS must be 1..16");
    const auto count=std::stoull(text,&used);
    if(used!=text.size() || count<1 || count>16)throw std::invalid_argument("TGS_ANCHOR_PREPARE_WORKERS must be 1..16");
    prepare_workers=std::min(size_t(count),std::max(size_t(1),candidates.size()));
  }
  const auto prepare_began=std::chrono::steady_clock::now();
  double freeze_seconds=0;
  if(prepare_workers==1){
  for(const auto& region:candidates) {
    if(region.domain.empty()) continue;
    auto b=region.domain.bounds();
    auto ids=tree.radius({(b[0]+b[2])/2,(b[1]+b[3])/2,0},std::hypot(b[2]-b[0],b[3]-b[1])/2+.1);
    std::set<std::pair<long long,long long>> cells;
    for(auto i:ids) {
      auto q=filtered[i]; double dz=q[2]-planeHeight(region.plane,q);
      if(dz>=.24 && dz<=.65 && region.domain.distanceWithin(Geometry::point(q),.09))
        cells.emplace(std::floor(q[0]/.04),std::floor(q[1]/.04));
    }
    std::vector<Geometry> cuts;
    for(auto c:cells) cuts.push_back(Geometry::point({(c.first+.5)*.04,(c.second+.5)*.04,0}).buffer(.09,8));
    auto domain=cuts.empty()?region.domain:region.domain.difference(Geometry::unite(cuts));
    for(auto component:domain.parts(GEOS_POLYGON)) {
      if(component.area()<1e-8) continue;
      Part item;item.region.id=region.id;item.region.plane=region.plane;item.region.domain=component;
      std::vector<size_t> patch_ids;
      if(indexed)patch_ids=walk_index.query(component.bounds());
      else {patch_ids.resize(walk.patches.size());std::iota(patch_ids.begin(),patch_ids.end(),0);}
      for(auto patch_id:patch_ids) {
        const auto& patch=walk.patches[patch_id];
        if(!patch.core || !overlap(component,patch.domain) || !component.intersects(patch.domain)) continue;
        auto contact=component.intersection(patch.domain).heightCompatible(region.plane,patch.plane,.10);
        if(contact.area()>=.01) {
          item.seed=parts.size();item.interval=patch.interval;item.direct=true;break;
        }
      }
      parts.push_back(std::move(item));
    }
  }
  }else{
    struct Frozen {std::string bytes;double scale=0;};
    auto freeze=[](const Geometry& geometry){return Frozen{geometry.wkb(),geometry.precisionScale()};};
    struct Source {int id;Point plane;Frozen domain;};
    struct Patch {bool core;Point plane;size_t interval;Frozen domain;};
    struct EncodedPart {Frozen domain;size_t interval;bool direct;};
    std::vector<Source> inputs;inputs.reserve(candidates.size());
    for(const auto& source:candidates)inputs.push_back({source.id,source.plane,freeze(source.domain)});
    std::vector<Patch> patches;patches.reserve(walk.patches.size());
    for(const auto& patch:walk.patches)patches.push_back({patch.core,patch.plane,patch.interval,patch.core?freeze(patch.domain):Frozen{}});
    // Numeric index copies and RAW XYIndex reads do not touch GEOS contexts.
    std::vector<OrderedBoundsIndex> indices(prepare_workers,walk_index);
    freeze_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-prepare_began).count();
    std::vector<std::vector<EncodedPart>> prepared(candidates.size());
    std::vector<std::exception_ptr> failures(candidates.size());
    std::atomic<size_t> next{0};std::vector<std::future<void>> jobs;
    for(size_t worker=0;worker<prepare_workers;++worker)jobs.push_back(std::async(std::launch::async,[&,worker]{
      std::map<size_t,Geometry> patch_cache;
      auto get_patch=[&](size_t id)->const Geometry&{
        auto found=patch_cache.find(id);
        if(found!=patch_cache.end())return found->second;
        const auto& frozen=patches[id].domain;
        return patch_cache.emplace(id,Geometry::wkbWithPrecisionScale(frozen.bytes,frozen.scale)).first->second;
      };
      const auto& private_index=indices[worker];
      for(size_t source_id=next.fetch_add(1);source_id<inputs.size();source_id=next.fetch_add(1))try{
        const auto& input=inputs[source_id];
        RegionView region;region.id=input.id;region.plane=input.plane;
        region.domain=Geometry::wkbWithPrecisionScale(input.domain.bytes,input.domain.scale);
        std::vector<Part> parts;
        auto prepare_one=[&](){
    if(region.domain.empty()) return;
    auto b=region.domain.bounds();
    auto ids=tree.radius({(b[0]+b[2])/2,(b[1]+b[3])/2,0},std::hypot(b[2]-b[0],b[3]-b[1])/2+.1);
    std::set<std::pair<long long,long long>> cells;
    for(auto i:ids) {
      auto q=filtered[i]; double dz=q[2]-planeHeight(region.plane,q);
      if(dz>=.24 && dz<=.65 && region.domain.distanceWithin(Geometry::point(q),.09))
        cells.emplace(std::floor(q[0]/.04),std::floor(q[1]/.04));
    }
    std::vector<Geometry> cuts;
    for(auto c:cells) cuts.push_back(Geometry::point({(c.first+.5)*.04,(c.second+.5)*.04,0}).buffer(.09,8));
    auto domain=cuts.empty()?region.domain:region.domain.difference(Geometry::unite(cuts));
    for(auto component:domain.parts(GEOS_POLYGON)) {
      if(component.area()<1e-8) continue;
      Part item;item.region.id=region.id;item.region.plane=region.plane;item.region.domain=component;
      std::vector<size_t> patch_ids;
      if(indexed)patch_ids=private_index.query(component.bounds());
      else {patch_ids.resize(patches.size());std::iota(patch_ids.begin(),patch_ids.end(),0);}
      for(auto patch_id:patch_ids) {
        const auto& patch=patches[patch_id];
        if(!patch.core)continue;
        const auto& patch_domain=get_patch(patch_id);
        if(!patch.core || !overlap(component,patch_domain) || !component.intersects(patch_domain)) continue;
        auto contact=component.intersection(patch_domain).heightCompatible(region.plane,patch.plane,.10);
        if(contact.area()>=.01) {
          item.seed=parts.size();item.interval=patch.interval;item.direct=true;break;
        }
      }
      parts.push_back(std::move(item));
    }
        };
        prepare_one();
        auto& output=prepared[source_id];output.reserve(parts.size());
        for(const auto& item:parts)output.push_back({freeze(item.region.domain),item.interval,item.direct});
      }catch(...){failures[source_id]=std::current_exception();}
    }));
    for(auto& job:jobs)job.get();
    // Candidate/GEOS-part order exactly reproduces original global seed numbering.
    for(size_t i=0;i<inputs.size();++i){
      if(failures[i])std::rethrow_exception(failures[i]);
      for(const auto& encoded:prepared[i]){
        Part item;item.region.id=inputs[i].id;item.region.plane=inputs[i].plane;
        item.region.domain=Geometry::wkbWithPrecisionScale(encoded.domain.bytes,encoded.domain.scale);
        item.interval=encoded.interval;item.direct=encoded.direct;
        if(item.direct)item.seed=parts.size();
        parts.push_back(std::move(item));
      }
    }
  }
  const double prepare_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-prepare_began).count();
  const auto propagation_began=std::chrono::steady_clock::now();
  // A measured continuation inherits ONE original anchor plane, not the previous
  // fragment's plane: small per-edge errors cannot accumulate into another level.
  OrderedBoundsIndex parts_index;
  if(indexed)for(size_t i=0;i<parts.size();++i)parts_index.insert(i,parts[i].region.domain);
  const auto* gate_setting=std::getenv("TGS_ANCHOR_EARLY_PLANE_GATE");
  const bool early_plane_gate=gate_setting && std::string(gate_setting)!="0";
  size_t plane_gate_candidates=0,plane_gate_rejected=0;
  const auto* cache_setting=std::getenv("TGS_ANCHOR_REJECT_CACHE");
  const bool reject_cache_enabled=cache_setting && std::string(cache_setting)!="0";
  std::vector<std::unordered_set<size_t>> rejected_pairs(reject_cache_enabled?parts.size():0);
  size_t reject_cache_hits=0,reject_cache_entries=0,anchored_pairs_tested=0;
  bool changed=true;
  while(changed) {
    changed=false;
    for(size_t i=0;i<parts.size();++i) {
      auto& item=parts[i];if(item.seed>=0) continue;
      std::vector<size_t> other_ids;
      if(indexed)other_ids=parts_index.query(item.region.domain.bounds());
      else {other_ids.resize(parts.size());std::iota(other_ids.begin(),other_ids.end(),0);}
      for(auto other_id:other_ids) {
        const auto& other=parts[other_id];
        if(other.seed<0)continue;
        // A seed/anchor never changes after admission. Domains and planes are
        // immutable; only prior FULL rejections against anchored others recur.
        if(reject_cache_enabled && rejected_pairs[i].count(other_id)){
          ++reject_cache_hits;continue;
        }
        ++anchored_pairs_tested;
        auto reject_pair=[&](){
          if(reject_cache_enabled && rejected_pairs[i].insert(other_id).second)++reject_cache_entries;
        };
        if(!overlap(item.region.domain,other.region.domain)){reject_pair();continue;}
        const auto& anchor=parts[other.seed].region;
        bool anchored_plane=false;
        if(early_plane_gate){
          ++plane_gate_candidates;
          anchored_plane=sameSheet(item.region.plane,anchor.plane,item.region.domain);
          if(!anchored_plane){
            // Exact original seam prerequisites; preserve every floating
            // expression, operand order and threshold. Reject geometry work
            // only when both admissible routes are already impossible.
            Point delta;
            for(int k=0;k<3;++k)delta[k]=item.region.plane[k]-other.region.plane[k];
            const double gradient_change=std::hypot(delta[0],delta[1]);
            if(!(gradient_change>=.01 && gradient_change<=.15 &&
                 std::hypot(item.region.plane[0],item.region.plane[1])<=.55 &&
                 std::hypot(other.region.plane[0],other.region.plane[1])<=.55)){
              ++plane_gate_rejected;reject_pair();continue;
            }
          }
        }
        if(!item.region.domain.intersects(other.region.domain)){reject_pair();continue;}
        auto contact=item.region.domain.intersection(other.region.domain);
        if(contact.area()<1e-6 && contact.length()<.05){reject_pair();continue;}
        if(!early_plane_gate)anchored_plane = sameSheet(item.region.plane,anchor.plane,item.region.domain);
        bool continuous = false;
        if(!anchored_plane) {
          // A real gently changing floor need not fit the original anchor's
          // infinite plane. Admit only an observed, exactly intersecting seam;
          // never bridge a gap or accumulate parallel height offsets.
          Point delta;
          for(int k=0;k<3;++k)delta[k]=item.region.plane[k]-other.region.plane[k];
          const double gradient_change=std::hypot(delta[0],delta[1]);
          if(gradient_change>=.01 && gradient_change<=.15 &&
             std::hypot(item.region.plane[0],item.region.plane[1])<=.55 &&
             std::hypot(other.region.plane[0],other.region.plane[1])<=.55) {
            const auto seam=contact.intersectionLine(delta);
            for(const auto& part:seam.parts(GEOS_LINESTRING))
              if(part.length()>=.10) { continuous=true;break; }
          }
        }
        if(!anchored_plane && !continuous){reject_pair();continue;}
        item.seed=other.seed;item.interval=other.interval;
        item.continuous_seam=continuous;item.parent_region=other.region.id;
        changed=true;break;
      }
    }
  }
  const double propagation_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-propagation_began).count();
  const auto finalize_began=std::chrono::steady_clock::now();
  std::vector<Region> kept;Json::Value rows(Json::arrayValue);
  std::map<int,std::vector<size_t>> components_by_source;
  for(size_t i=0;i<parts.size();++i)components_by_source[parts[i].region.id].push_back(i);
  for(const auto& source:candidates) {
    std::vector<Geometry> domains;Json::Value anchors(Json::arrayValue);
    for(auto i:components_by_source[source.id]) {
      const auto& p=parts[i];Json::Value row;
      row["region_id"]=source.id;row["area_m2"]=p.region.domain.area();
      row["admitted"]=p.seed>=0;row["component_wkt"]=p.region.domain.wkt();
      if(p.seed>=0) {
        row["authority"]=p.direct?"recorded_footprint_contact":p.continuous_seam?"continuous_observed_seam":"connected_same_observed_sheet";
        if(p.continuous_seam)row["seam_parent_region"]=p.parent_region;
        row["source_interval"]=Json::UInt64(p.interval);
        row["seed_component"]=p.seed;row["anchor_plane"]=pointJson(parts[p.seed].region.plane);
        domains.push_back(p.region.domain);anchors.append(row);
      } else row["authority"]="no_recorded_ground_contact";
      rows.append(row);
    }
    if(domains.empty()) continue;
    Region r=source;r.domain=Geometry::unite(domains);
    r.metadata["trajectory_authority"]=anchors;refresh(r);kept.push_back(std::move(r));
  }
  report["components"]=rows;report["input_regions"]=Json::UInt64(candidates.size());
  report["admitted_regions"]=Json::UInt64(kept.size());
  report["anchor_height_tolerance_m"]=.10;report["same_anchor_plane_tolerance_m"]=.03;
  report["minimum_footprint_contact_area_m2"]=.01;
  report["unanchored_layers_allowed"]=false;
  report["trusted_execution_obstacle_exemptions"]=trusted_execution;
  report["trajectory_role"]=trusted_execution?"trusted_recorded_execution":"measured_ground_layer_reference";
  report["continuous_observed_seams"] = Json::UInt64(std::count_if(parts.begin(),parts.end(),[](const Part& p){return p.continuous_seam;}));
  report["continuous_seam_minimum_length_m"]=.10;
  report["continuous_seam_maximum_gradient_change"]=.15;
  report["anchor_early_plane_gate"]["enabled"]=early_plane_gate;
  report["anchor_early_plane_gate"]["candidate_pairs_checked"]=Json::UInt64(plane_gate_candidates);
  report["anchor_early_plane_gate"]["exact_necessary_condition_rejections"]=Json::UInt64(plane_gate_rejected);
  report["anchor_reject_cache"]["enabled"]=reject_cache_enabled;
  report["anchor_reject_cache"]["repeated_rejection_hits"]=Json::UInt64(reject_cache_hits);
  report["anchor_reject_cache"]["unique_rejected_pairs"]=Json::UInt64(reject_cache_entries);
  report["anchor_reject_cache"]["anchored_pairs_tested"]=Json::UInt64(anchored_pairs_tested);
  if(std::getenv("TGS_ANCHOR_PROFILE")){
    Json::Value timing;timing["workers"]=Json::UInt64(prepare_workers);timing["parts"]=Json::UInt64(parts.size());
    timing["freeze_seconds"]=freeze_seconds;timing["prepare_seconds"]=prepare_seconds;timing["early_plane_gate"]=report["anchor_early_plane_gate"];timing["reject_cache"]=report["anchor_reject_cache"];
    timing["propagation_seconds"]=propagation_seconds;
    timing["finalize_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-finalize_began).count();
    std::cerr<<"ANCHOR_PREPARE_PROFILE "<<timing.toStyledString()<<std::endl;
  }
  return kept;
}

void normalizeWalkMap(WalkReconstruction& result) {
  auto& map=result.surface;
  // Coplanar charts may be merged exactly. Preserve non-coplanar overlap and
  // its verified joins: deleting that overlap breaks continuous 3D support.
  // The binary display composes these charts into one visible sheet instead.
  const auto before=map.regions.size();
  map.canonicalize();
  for(auto& r:map.regions) {
    // Validate the serialized coordinates with the same bounded repair used
    // by the runtime reader before producing the final mesh and summary.
    r.domain=Geometry::wkt(r.domain.wkt());
    normalizeRegionGeometry(r);
    refresh(r);
  }
  map.triangles.clear();map.owners.clear();
  for(const auto& r:map.regions)appendTriangles(map,r);
  auto& report=result.report;
  report["region_reports"]=Json::Value(Json::arrayValue);
  for(const auto& r:map.regions)report["region_reports"].append(r.metadata);
  report["explicit_navigation_joins"]=map.joins;
  report["fitted_regions"]=Json::UInt64(map.regions.size());
  report["regional_triangles"]=Json::UInt64(map.triangles.size());
  report["single_sheet_normalization"]["exact_coplanar_regions_merged"]=Json::UInt64(before-map.regions.size());
  report["single_sheet_normalization"]["noncoplanar_planning_joins_preserved"]=true;
  report["single_sheet_normalization"]["display_composition"]="single visible sheet; planning retains necessary continuous support charts";
  report["single_sheet_normalization"]["mesh_rebuilt_from_final_region_planes"]=!deferIntermediateMesh();
  if (deferIntermediateMesh()) {
    report["native_upstream_evidence_only"]=true;
    report["single_sheet_normalization"]["planning_joins_deferred_to_final_surface"]=true;
    report["single_sheet_normalization"]["noncoplanar_planning_joins_preserved"]=false;
  }
  report["single_sheet_normalization"]["serialized_domains_validated"]=true;
}

SurfaceMap rejectedSurfaceMap(const std::vector<Region>& candidates,const SurfaceMap& admitted,
                              const Json::Value& side_review) {
  SurfaceMap blocked;
  XYIndex observed_obstacles(admitted.raw);
  // Display-only 0.1 micrometre grid avoids pathological snapping of almost
  // coincident boolean boundaries. Planning domains remain at full precision.
  auto displayPolygonal=[](const Geometry& value) {
    if(value.type()==GEOS_POLYGON || value.type()==GEOS_MULTIPOLYGON)return value;
    return Geometry::unite(value.parts(GEOS_POLYGON),1e-7);
  };
  auto displayDifference=[&](const Geometry& x,const Geometry& y) {
    return displayPolygonal(displayPolygonal(x).difference(displayPolygonal(y),1e-7));
  };
  auto displayIntersection=[&](const Geometry& x,const Geometry& y) {
    return displayPolygonal(displayPolygonal(x).intersection(displayPolygonal(y),1e-7));
  };
  // Numerical broad phase only; entries and query results retain original
  // admitted-region order. No buffered domain or height range is constructed
  // until a surviving rejected candidate actually needs this context.
  class ContextBoundsIndex {
    using Entry=upstream_bounds_detail::Entry;
    boost::geometry::index::rtree<Entry,boost::geometry::index::quadratic<16>> tree_;
    std::vector<size_t> fallback_;
    size_t count_=0;
   public:
    void insert(size_t id,const std::array<double,4>& bounds) {
      count_=std::max(count_,id+1);
      if(upstream_bounds_detail::usable(bounds))tree_.insert({upstream_bounds_detail::box(bounds),id});
      else fallback_.push_back(id);
    }
    std::vector<size_t> query(const std::array<double,4>& bounds) const {
      std::vector<size_t> ids;
      if(!upstream_bounds_detail::usable(bounds)) {
        ids.resize(count_);std::iota(ids.begin(),ids.end(),0);return ids;
      }
      std::vector<Entry> hits;
      tree_.query(boost::geometry::index::intersects(upstream_bounds_detail::box(bounds)),std::back_inserter(hits));
      ids.reserve(hits.size()+fallback_.size());
      for(const auto& hit:hits)ids.push_back(hit.second);
      ids.insert(ids.end(),fallback_.begin(),fallback_.end());
      std::sort(ids.begin(),ids.end());ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
      return ids;
    }
  };
  struct Context {
    const Region* source=nullptr;
    Point plane;
    std::array<double,4> expanded_bounds;
    std::unique_ptr<Geometry> enclosure,domain;
    double zmin=1e100,zmax=-1e100;
    bool initialized=false;
  };
  std::vector<Context> layer_context;
  layer_context.reserve(admitted.regions.size());
  OrderedBoundsIndex admitted_index;
  ContextBoundsIndex context_index;
  // Pinned GEOS 3.13.1 BufferOp falls back no coarser than six precision
  // digits for floating input; fixed input uses its own precision grid.
  // Include that snapping allowance and floating roundoff in the BBOX ONLY.
  // The exact original buffer(2.5) below is never enlarged or approximated.
  const bool known_precision_budget=std::string(GEOSversion()).compare(0,7,"3.13.1-")==0;
  for(size_t index=0;index<admitted.regions.size();++index) {
    const auto& a=admitted.regions[index];
    admitted_index.insert(index,a.domain);
    Context context;context.source=&a;context.plane=a.plane;
    const auto bounds=a.domain.bounds();
    context.expanded_bounds={-INFINITY,-INFINITY,INFINITY,INFINITY};
    if(known_precision_budget && upstream_bounds_detail::usable(bounds)) {
      const double coordinate_scale=std::max({std::abs(bounds[0]),std::abs(bounds[1]),std::abs(bounds[2]),std::abs(bounds[3])})+5.;
      const double precision_scale=a.domain.precisionScale();
      const double fixed_grid=precision_scale>0?1./precision_scale:0.;
      const double snap_guard=2*std::max(fixed_grid,1e-5*coordinate_scale);
      const double roundoff_guard=64*std::numeric_limits<double>::epsilon()*(1+coordinate_scale);
      const double padding=2.5+snap_guard+roundoff_guard;
      context.expanded_bounds={
          std::nextafter(bounds[0]-padding,-INFINITY),std::nextafter(bounds[1]-padding,-INFINITY),
          std::nextafter(bounds[2]+padding,INFINITY),std::nextafter(bounds[3]+padding,INFINITY)};
    }
    context_index.insert(index,context.expanded_bounds);
    layer_context.push_back(std::move(context));
  }
  auto initialize_context=[](Context& context) {
    if(context.initialized)return;
    const auto& a=*context.source;
    double lo=1e100,hi=-1e100;
    for(const auto& poly:a.domain.parts(GEOS_POLYGON))for(auto p:poly.coordinates()) {
      const auto z=planeHeight(a.plane,p);lo=std::min(lo,z);hi=std::max(hi,z);
    }
    // Polygon boundaries with holes may be multilines; use their coordinates.
    if(lo>hi)for(const auto& line:a.domain.boundary().parts(GEOS_LINESTRING))for(auto p:line.coordinates()) {
      const auto z=planeHeight(a.plane,p);lo=std::min(lo,z);hi=std::max(hi,z);
    }
    if(lo<=hi) {
      context.domain.reset(new Geometry(a.domain.buffer(2.5)));
      context.zmin=lo;context.zmax=hi;
    }
    context.initialized=true;
  };
  for(auto r:excludeQuarantinedSurfaceSides(candidates,side_review)) {
    // Rejection alone is not obstacle evidence. Keep only the finite footprint
    // of registered returns above this surface, using the same measured barrier
    // band as trajectoryAnchoredRegions. Unknown support remains unclassified.
    const auto observed_bounds = r.domain.bounds();
    auto nearby = observed_obstacles.radius(
        {(observed_bounds[0]+observed_bounds[2])/2,
         (observed_bounds[1]+observed_bounds[3])/2,0},
        std::hypot(observed_bounds[2]-observed_bounds[0],
                   observed_bounds[3]-observed_bounds[1])/2+.1);
    std::set<std::pair<long long,long long>> obstacle_cells;
    for (auto index : nearby) {
      const auto q = admitted.raw[index];
      const double height = q[2]-planeHeight(r.plane,q);
      if (height>=.24 && height<=.65 && r.domain.distanceWithin(Geometry::point(q),.09))
        obstacle_cells.emplace(std::floor(q[0]/.04),std::floor(q[1]/.04));
    }
    if (obstacle_cells.empty()) continue;
    std::vector<Geometry> obstacle_footprints;
    for (auto cell : obstacle_cells)
      obstacle_footprints.push_back(Geometry::point(
          {(cell.first+.5)*.04,(cell.second+.5)*.04,0}).buffer(.09,8));
    r.domain = displayIntersection(r.domain,Geometry::unite(obstacle_footprints,1e-7));
    if (r.domain.empty()) continue;
    // Subtract represented surface first. Set difference commutes with the
    // subsequent layer-context intersection, and avoids constructing enormous
    // unions for candidates that are already wholly represented.
    std::vector<Geometry> cuts;
    for(const auto admitted_id:admitted_index.query(r.domain.bounds())) {
      const auto& a=admitted.regions[admitted_id];
      if(!overlap(r.domain,a.domain))continue;
      const auto box=r.domain.bounds();
      double lo=1e100,hi=-1e100;
      for(double x:{box[0],box[2]})for(double y:{box[1],box[3]}) {
        const double z=planeHeight(r.plane,{x,y,0})-planeHeight(a.plane,{x,y,0});
        lo=std::min(lo,z);hi=std::max(hi,z);
      }
      if(lo>.35 || hi<-.35)continue;
      if(lo>=-.35 && hi<=.35 && a.domain.covers(r.domain)){r.domain=Geometry();break;}
      if(r.domain.intersects(a.domain))cuts.push_back(displayIntersection(r.domain,a.domain).heightCompatible(r.plane,a.plane,.35));
    }
    if(r.domain.empty())continue;
    if(!cuts.empty())r.domain=displayDifference(r.domain,Geometry::unite(cuts,1e-7));
    if(r.domain.empty())continue;
    // Yellow remains part of an established layer; rejected ceilings do not
    // become extra display floors. No candidate, cell or triangle count cap.
    std::vector<Geometry> contextual;
    const auto box=r.domain.bounds();
    for(const auto context_id:context_index.query(box)) {
      auto& context=layer_context[context_id];
      // A horizontal rejected slice cannot borrow the height of an unrelated
      // stair ramp. Context is a local layer, not an infinite plane extrusion.
      if(std::hypot(r.plane[0]-context.plane[0],r.plane[1]-context.plane[1])>.15)continue;
      double lo=1e100,hi=-1e100;
      for(double x:{box[0],box[2]})for(double y:{box[1],box[3]}) {
        const double z=planeHeight(r.plane,{x,y,0})-planeHeight(context.plane,{x,y,0});
        lo=std::min(lo,z);hi=std::max(hi,z);
      }
      if(lo>.35 || hi<-.35)continue;
      if(upstream_bounds_detail::usable(context.expanded_bounds)) {
        if(!context.enclosure)context.enclosure.reset(new Geometry(Geometry::box(
            context.expanded_bounds[0],context.expanded_bounds[1],
            context.expanded_bounds[2],context.expanded_bounds[3])));
        if(!r.domain.intersects(*context.enclosure))continue;
      }
      initialize_context(context);
      if(!context.domain || !overlap(r.domain,*context.domain))continue;
      // Clip to the finite local context before the height half-planes.
      // Their set intersection commutes, and avoids repeatedly cutting an
      // entire large candidate for each small recorded-walk patch.
      auto local=displayIntersection(r.domain,*context.domain)
                         .halfPlane(r.plane[0],r.plane[1],r.plane[2]-context.zmax-.12)
                         .halfPlane(-r.plane[0],-r.plane[1],context.zmin-.12-r.plane[2]);
      if(local.empty())continue;
      if(lo>=-.35 && hi<=.35 && context.domain->covers(local) && local.covers(r.domain)){contextual={r.domain};break;}
      contextual.push_back(local.heightCompatible(r.plane,context.plane,.35));
    }
    r.domain=Geometry::unite(contextual,1e-7);
    if(r.domain.empty())continue;
    // Deduplicate rejected observations as well; these are display-only, never
    // included in regions.npz or available to the navigation planner.
    for(const auto& a:blocked.regions) {
      if(r.domain.empty())break;
      if(overlap(r.domain,a.domain))r.domain=displayDifference(r.domain,displayIntersection(r.domain,a.domain).heightCompatible(r.plane,a.plane,.35));
    }
    if(r.domain.empty()||r.domain.area()<1e-8)continue;
    refresh(r);appendTriangles(blocked,r,true);blocked.regions.push_back(std::move(r));
  }
  return blocked;
}
} // namespace tgs
