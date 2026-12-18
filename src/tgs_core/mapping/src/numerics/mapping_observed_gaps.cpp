#include "gap_buffer_membership.hpp"
#include "shared_mapping_evidence.hpp"
#include "gap_distance_bounds.hpp"
#include "deferred_mesh.hpp"
#include "tgs/source_mapping.hpp"
#include "mapping_internal.hpp"
#include "spatial.hpp"
#include "ordered_bounds_index.hpp"
#include "local_change_index.hpp"
#include "upstream_config.hpp"
#include "height_bounds.hpp"
#include "gap_difference.hpp"
#include "gap_witness.hpp"
#include "gap_windows.hpp"
#include <cstdlib>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <algorithm>
#include <cmath>
#include <set>
#include <atomic>
#include <future>
#include <unordered_map>


#include <chrono>
#include <iostream>
namespace {
constexpr size_t GAP_PHASES=14;
const char* gap_phase_names[GAP_PHASES]={"prepare","window_buffer","neighbour_filter_decode","neighbour_intersection_height","neighbour_union","closing_buffers","proposal_difference_clip","witness","observation_window","point_evidence","measured_domain","veto_and_components","final_union_metadata","cleanup"};
struct GapProfile {double seconds[GAP_PHASES]{};size_t calls[GAP_PHASES]{};};
struct GapTimer {
 using Clock=std::chrono::steady_clock;
 GapProfile& p;bool enabled;size_t phase=0;Clock::time_point began;
 GapTimer(GapProfile& p,bool enabled):p(p),enabled(enabled){if(enabled){began=Clock::now();++p.calls[0];}}
 void set(size_t next){if(enabled){auto now=Clock::now();p.seconds[phase]+=std::chrono::duration<double>(now-began).count();began=now;phase=next;++p.calls[phase];}}
 ~GapTimer(){if(enabled)p.seconds[phase]+=std::chrono::duration<double>(Clock::now()-began).count();}
};
}

namespace tgs {
// Repair narrow observation-supported gaps on an existing plane. This changes
// the navigation domain, not only the viewer mesh. A closure only proposes a
// finite window; measured triangles and contradictory returns decide admission.
RegionalReconstruction repairObservedSurfaceGapsShared(const Cloud& raw,const Cloud& normals,
                                                 const RegionalReconstruction& input,bool cross_chart,SharedMappingEvidence* shared) {
  if(raw.size()!=normals.size())throw std::invalid_argument("Unaligned gap observations");
  const auto phase_begin=std::chrono::steady_clock::now();
  const bool profile_enabled=std::getenv("TGS_GAP_PROFILE")!=nullptr;
  auto result=input;
  const bool indexed=upstreamIndexEnabled();
  const bool contradiction_bounds=std::getenv("TGS_GAP_CONTRADICTION_BOUNDS")!=nullptr;
  const bool audit_contradiction_bounds=std::getenv("TGS_GAP_AUDIT_CONTRADICTION_BOUNDS")!=nullptr;
  const bool veto_cell_memo=std::getenv("TGS_GAP_VETO_CELL_MEMO")!=nullptr;
  const bool indexed_distance=std::getenv("TGS_GAP_INDEXED_DISTANCE")!=nullptr;
  const bool audit_distance=std::getenv("TGS_GAP_AUDIT_DISTANCE")!=nullptr;
  const bool cached_overlay=std::getenv("TGS_GAP_COLLECTION_CACHE")!=nullptr;
  const bool audit_overlay=std::getenv("TGS_GAP_AUDIT_OVERLAY")!=nullptr;
  const auto configured_work=std::getenv("TGS_GAP_WORK_REDUCTION");
  const bool reduce_work=indexed&&(!configured_work||std::string(configured_work)!="0");
  const auto configured_witness=std::getenv("TGS_GAP_WITNESS_GATE");
  const bool witness_gate=reduce_work&&(!configured_witness||std::string(configured_witness)!="0");
  LocalChangeIndex neighbours_index;
  if(indexed && cross_chart)
    for(size_t i=0;i<input.surface.regions.size();++i)
      neighbours_index.insert(i,input.surface.regions[i].domain);
  std::unique_ptr<XYIndex> private_tree;
  if(shared)shared->verify(raw);else private_tree.reset(new XYIndex(raw));
  const XYIndex& tree=shared?shared->xy:*private_tree;
  const auto window_setting=std::getenv("TGS_GAP_LOCAL_WINDOWS");
  std::unique_ptr<GapObservationWindows> local_windows;
  if(!window_setting||std::string(window_setting)!="0")local_windows.reset(new GapObservationWindows(raw,tree));
  Json::Value rows(Json::arrayValue);
  Json::Value numeric_skips(Json::arrayValue);
  Json::Value proposal_repairs(Json::arrayValue);
  double total=0;
  size_t neighbour_candidates=0,height_rejected=0;
  const size_t count=result.surface.regions.size();
  struct Descriptor {int id=0;Point plane{};std::array<double,4> bounds{};double area=0;bool empty=true,core=false;};
  std::vector<GapProfile> profiles(count);
  std::vector<size_t> distance_queries(count,0),distance_audits(count,0),veto_memo_skips(count,0),buffer_components(count,0),buffer_constructed(count,0),distance_bounds_skips(count,0);
  std::vector<size_t> cached_intersections(count,0),audited_intersections(count,0);
  std::vector<Descriptor> descriptors;
  if(reduce_work){descriptors.resize(count);for(size_t i=0;i<count;++i){const auto& r=input.surface.regions[i];auto& d=descriptors[i];
    d.id=r.id;d.plane=r.plane;d.empty=r.domain.empty();d.core=r.metadata.get("recorded_walk_authority",false).asBool();
    if(!d.empty){d.bounds=r.domain.bounds();d.area=r.domain.area();}}}
  std::vector<size_t> self_decodes(count,0),neighbour_decodes(count,0),cheap_rejects(count,0),
      skipped_source_rows(count,0),witness_tests(count,0),zero_interior_returns(count,0),witness_fallbacks(count,0);
  const auto* configured=std::getenv("TGS_UPSTREAM_WORKERS");
  const size_t workers=indexed?std::min(count,size_t(configured?std::max(1,std::stoi(configured)):6)):1;
  const bool parallel=workers>1 && count>=24;
  std::vector<std::string> serialized(count);
  std::vector<double> scales(count),gains(count,0);
  std::vector<size_t> candidate_counts(count,0),height_counts(count,0);
  std::vector<Json::Value> row_reports(count),skip_reports(count),repair_reports(count);
  std::vector<std::exception_ptr> errors(count);
  std::vector<GapWindowStats> window_stats(count);
  if(parallel)for(size_t i=0;i<count;++i) {
    serialized[i]=input.surface.regions[i].domain.wkb();
    scales[i]=input.surface.regions[i].domain.precisionScale();
  }
  // Every proposal reads the original frozen neighbours and writes only its
  // own chart. Private precision-preserving GEOS copies avoid context/error
  // handler and lazy prepared-predicate races. Reduce reports in source order.
  auto repair=[&](size_t row,std::unordered_map<size_t,Region>& local_regions,GeometryOverlayCache& overlay) {
    GapTimer timer(profiles[row],profile_enabled);
    auto& r=result.surface.regions[row];
    if(reduce_work){const auto& d=descriptors[row];if(d.empty||d.area<.04||std::hypot(d.plane[0],d.plane[1])>.55||(cross_chart&&d.core)){++skipped_source_rows[row];return;}}
    if(parallel){r.domain=Geometry::wkbWithPrecisionScale(serialized[row],scales[row]);++self_decodes[row];}
    if(!reduce_work){
      if(r.domain.empty() || r.domain.area()<.04 || std::hypot(r.plane[0],r.plane[1])>.55)return;
      if(cross_chart && r.metadata.get("recorded_walk_authority",false).asBool())return;
    }
    const auto original_region=r;
    try {
    // A seam can be open in each individual chart even when both measured
    // sides bracket it. Freeze nearby, height-compatible source domains for
    // the proposal. Only new gaps are considered, never an existing neighbour.
    timer.set(1);
    const auto window=r.domain.buffer(.36,8);
    timer.set(2);
    std::vector<Geometry> neighbours{r.domain};
    std::vector<size_t> neighbour_ids;
    if(cross_chart) {
      if(indexed)neighbour_ids=neighbours_index.query(window);
      else {neighbour_ids.resize(input.surface.regions.size());std::iota(neighbour_ids.begin(),neighbour_ids.end(),0);}
    }

    // Audit only excluded dependency pairs. They must be exact nonintersections
    // in the current worker's GEOS context; no source-context concurrent access.
    if(cross_chart&&indexed&&std::getenv("TGS_AUDIT_LOCAL_DEPENDENCIES")){
      for(auto id:neighbours_index.original(window))if(!std::binary_search(neighbour_ids.begin(),neighbour_ids.end(),id)){
        const auto g=parallel?Geometry::wkbWithPrecisionScale(serialized[id],scales[id]):input.surface.regions[id].domain;
        if(window.intersects(g))throw std::logic_error("Local dependency index excluded an intersecting neighbor");
      }
    }
    for(const auto other_id:neighbour_ids) {
      timer.set(2);
      ++candidate_counts[row];
      if(reduce_work){const auto& d=descriptors[other_id];const auto a=window.bounds();const auto& b=d.bounds;
        if(d.empty||a[0]>b[2]||b[0]>a[2]||a[1]>b[3]||b[1]>a[3]){++cheap_rejects[row];continue;}
        if(indexed&&definitelyHeightSeparated(a,b,r.plane,d.plane,.065)){++height_counts[row];++cheap_rejects[row];continue;}
        if(d.id==r.id||std::hypot(r.plane[0]-d.plane[0],r.plane[1]-d.plane[1])>.15){++cheap_rejects[row];continue;}
      }
      const Region* source=&input.surface.regions[other_id];
      if(parallel) {
        auto found=local_regions.find(other_id);
        if(found==local_regions.end()) {
          Region copy;copy.id=source->id;copy.plane=source->plane;
          copy.domain=Geometry::wkbWithPrecisionScale(serialized[other_id],scales[other_id]);
          found=local_regions.emplace(other_id,std::move(copy)).first;++neighbour_decodes[row];
        }
        source=&found->second;
      }
      const auto& other=*source;
      if(!reduce_work){const auto a=window.bounds(),b=other.domain.bounds();
        if(a[0]>b[2] || b[0]>a[2] || a[1]>b[3] || b[1]>a[3])continue;
        if(indexed && definitelyHeightSeparated(a,b,r.plane,other.plane,.065)) {++height_counts[row];continue;}
        if(other.id==r.id || other.domain.empty() || std::hypot(r.plane[0]-other.plane[0],r.plane[1]-other.plane[1])>.15)continue;
      }
      timer.set(3);
      if(!window.intersects(other.domain))continue;
      Geometry clipped;
      if(cached_overlay && GeometryOverlayCache::requiresCollection(window,other.domain)) {
        ++cached_intersections[row];clipped=overlay.intersection(window,other.domain);
        if(audit_overlay){
          const auto original=window.intersection(other.domain);
          if(original.wkb()!=clipped.wkb())throw std::logic_error("Gap cached overlay changed exact WKB");
          ++audited_intersections[row];
        }
      }else clipped=window.intersection(other.domain);
      auto local=clipped.heightCompatible(r.plane,other.plane,.065);
      if(!local.empty())neighbours.push_back(local);
    }
    timer.set(4);
    auto bracket=r.domain;
    if(cross_chart) {
      try {bracket=Geometry::unite(neighbours);}
      catch(const std::runtime_error&) {bracket=Geometry::unite(neighbours,1e-7);}
    }
    timer.set(5);
    auto closed=bracket.buffer(.18,8,GEOSBUF_JOIN_MITRE).buffer(-.18,8,GEOSBUF_JOIN_MITRE);
    timer.set(6);
    Json::Value proposal_repair;
    auto proposal=gapProposalDifference(closed,bracket,proposal_repair);
    if(!proposal_repair.isNull()) {
      proposal_repair["region_id"]=r.id;
      repair_reports[row]=proposal_repair;
    }
    if(cross_chart)proposal=proposal.intersection(window);
    if(proposal.empty() || proposal.area()<1e-6)return;
    timer.set(7);
    if(witness_gate){++witness_tests[row];bool certified=false;
      const bool possible=mayHaveGapInterior(proposal,r.plane,raw,normals,tree,certified);
      if(!certified)++witness_fallbacks[row];
      if(certified&&!possible){++zero_interior_returns[row];return;}
    }
    timer.set(8);
    std::unique_ptr<GapDistanceBounds> distance_bounds;
    if(contradiction_bounds)distance_bounds.reset(new GapDistanceBounds(proposal,.08));
    GapBufferedEvidence near(proposal,.45,8);
    const auto box=near.bounds();
    const Point query_centre{(box[0]+box[2])/2,(box[1]+box[3])/2,0};const double query_radius=std::hypot(box[2]-box[0],box[3]-box[1])/2+.001;
    std::vector<size_t> ids;
    if(near.split()&&local_windows)local_windows->bufferCandidates(near.boxes(),query_centre,query_radius,ids,window_stats[row]);
    else if(!local_windows||!local_windows->candidates(near.full(),query_centre,query_radius,ids,window_stats[row]))ids=tree.radius(query_centre,query_radius);
    if(near.lazy()&&std::getenv("TGS_GAP_AUDIT_LAZY_QUERY")){
      const auto old_box=near.full().bounds();
      const Point old_centre{(old_box[0]+old_box[2])/2,(old_box[1]+old_box[3])/2,0};
      const double old_radius=std::hypot(old_box[2]-old_box[0],old_box[3]-old_box[1])/2+.001;
      const auto original=tree.radius(old_centre,old_radius);
      std::vector<size_t> a,b;
      auto relevant=[&](size_t id){const auto& p=raw[id];const double dz=p[2]-planeHeight(r.plane,p);
        return (std::abs(dz)<=.065&&std::abs(normals[id][2])>=.85)||((dz<-.12&&dz>=-.8)||(dz>.12&&dz<=.65));};
      for(auto id:original)if(relevant(id)&&near.full().coversXY(raw[id]))a.push_back(id);
      for(auto id:ids)if(relevant(id)&&near.coversXY(raw[id]))b.push_back(id);
      if(a!=b)throw std::logic_error("Lazy buffer changed ordered relevant observation membership");
    }
    std::vector<size_t> observed;
    std::set<std::pair<long long,long long>> contradictions;
    size_t interior_observations=0;
    timer.set(9);
    for(auto i:ids) {
      const auto p=raw[i];
      if(indexed && (p[0]<box[0] || p[0]>box[2] || p[1]<box[1] || p[1]>box[3]))continue;
      const double dz=p[2]-planeHeight(r.plane,p);
      const bool support=std::abs(dz)<=.065 && std::abs(normals[i][2])>=.85;
      const bool contradict=(dz<-.12 && dz>=-.8)||(dz>.12 && dz<=.65);
      // Pure broad phase: excluded points can affect neither original output.
      // Keep original candidate/row order and all final admission thresholds.
      if(indexed && !support && !contradict)continue;
      if(distance_bounds&&contradict&&!distance_bounds->possible(p)){
        if(audit_contradiction_bounds&&proposal.distance(Geometry::point(p))<=.08)
          throw std::logic_error("Contradiction bbox filter excluded an original distance witness");
        ++distance_bounds_skips[row];continue;
      }
      // A confirmed cell already contributes its entire original veto box.
      // Contradictory points cannot also satisfy the original support gate.
      if(veto_cell_memo&&contradict&&!contradictions.empty()&&
         contradictions.count({std::floor(p[0]/.04),std::floor(p[1]/.04)})){
        ++veto_memo_skips[row];continue;
      }
      if(indexed ? !near.coversXY(p) : !near.full().covers(Geometry::point(p)))continue;
      if(support) {
        observed.push_back(i);
        if(indexed ? proposal.coversXY(p) : proposal.covers(Geometry::point(p)))++interior_observations;
      }
      // A measured drop or a raised object is not an empty scan-line gap.
      if(contradict) {
        ++distance_queries[row];const auto query=Geometry::point(p);
        // Reuse the already-tested facet-distance index. Unsupported geometry
        // and rounding-sensitive thresholds fall back inside distanceWithin.
        const bool close=indexed_distance?proposal.distanceWithin(query,.08):proposal.distance(query)<=.08;
        if(indexed_distance && audit_distance){
          if(close!=(proposal.distance(query)<=.08))throw std::logic_error("Gap indexed distance changed obstacle predicate");
          ++distance_audits[row];
        }
        if(close)contradictions.emplace(std::floor(p[0]/.04),std::floor(p[1]/.04));
      }
    }
    if(near.lazy()){buffer_components[row]=near.componentCount();buffer_constructed[row]=near.constructedBuffers();}
    if(observed.size()<6 || interior_observations==0)return;
    timer.set(10);
    Json::Value evidence;
    auto measured=measuredDomain(raw,normals,r.plane,observed,.065,.45,false,evidence);
    timer.set(11);
    auto addition=proposal.intersection(measured);
    std::vector<Geometry> veto;
    for(auto c:contradictions)veto.push_back(Geometry::box(c.first*.04-.06,c.second*.04-.06,(c.first+1)*.04+.06,(c.second+1)*.04+.06));
    if(!veto.empty())addition=addition.difference(Geometry::unite(veto));
    if(addition.empty())return;
    std::vector<Geometry> accepted;
    const auto domain_edge=r.domain.buffer(1e-8);
    // Require each repaired component itself to contain a measured ground return.
    // Neighboring measurements alone cannot authorize filling an empty trench.
    for(auto part:addition.parts(GEOS_POLYGON)) {
      if(part.area()<1e-6 || part.boundary().intersection(domain_edge).length()<.03)continue;
      bool interior=false;
      for(auto i:observed)if(indexed ? part.coversXY(raw[i]) : part.covers(Geometry::point(raw[i]))){interior=true;break;}
      if(interior)accepted.push_back(part);
    }
    if(accepted.empty())return;
    timer.set(12);
    addition=Geometry::unite(accepted);
    const double before=r.domain.area();
    try {
      r.domain=Geometry::unite({r.domain,addition});
    } catch(const std::runtime_error& error) {
      // Coincident, nearly collinear edges can defeat floating-point overlay.
      // Retry only this union at sub-micrometre precision. The accepted result
      // must remain between inner and outer envelopes of the exact inputs.
      const double precision=1e-7, envelope=5e-7;
      const auto original=r.domain;
      auto repaired=Geometry::unite({original,addition},precision);
      const auto outer=Geometry::unite({original.buffer(envelope),
                                        addition.buffer(envelope)},precision);
      const auto inner=Geometry::unite({original.buffer(-envelope),
                                        addition.buffer(-envelope)},precision);
      const double outside=gapAreaDifference(repaired,outer,precision);
      const double missing=gapAreaDifference(inner,repaired,precision);
      const double area_error=std::abs(repaired.area()-original.area()-addition.area());
      const double area_bound=2*envelope*(original.length()+addition.length())+1e-10;
      if(!repaired.valid() || outside>1e-12 || missing>1e-12 || area_error>area_bound)
        throw std::runtime_error("Gap union numerical repair exceeds geometric error bounds");
      auto& repair=evidence["numeric_union_repair"];
      repair["original_failure"]=error.what();
      repair["precision_m"]=precision;
      repair["envelope_error_bound_m"]=envelope;
      repair["outside_outer_envelope_m2"]=outside;
      repair["missing_inner_envelope_m2"]=missing;
      repair["area_error_m2"]=area_error;
      repair["area_error_bound_m2"]=area_bound;
      repair["original_wkt"]=original.wkt();
      repair["addition_wkt"]=addition.wkt();
      repair["repaired_wkt"]=repaired.wkt();
      r.domain=std::move(repaired);
    }
    r.motion=r.domain.buffer(1e-8);
    const double gain=r.domain.area()-before;
    if(gain<=1e-7)return;
    evidence["region_id"]=r.id;evidence["added_area_m2"]=gain;
    evidence["interior_observations"]=Json::UInt64(interior_observations);
    evidence["contradiction_cells"]=Json::UInt64(contradictions.size());
    evidence["proposal_radius_m"]=.18;evidence["maximum_measured_edge_m"]=.45;
    evidence["changes_plane"]=false;evidence["per_component_measured_interior_required"]=true;
    evidence["neighbour_context_frozen"]=true;
    evidence["compatible_neighbour_fragments"]=Json::UInt64(neighbours.size()-1);
    evidence["added_wkt"]=addition.wkt();
    r.metadata[cross_chart?"cross_chart_gap_repair":"observed_gap_repair"]=evidence;
    r.metadata["final_footprint_wkt"]=r.domain.wkt();r.metadata["final_area_m2"]=r.domain.area();
    row_reports[row]=evidence;gains[row]=gain;
    timer.set(13);
    } catch(const std::runtime_error& error) {
      if(!cross_chart)throw;
      r=original_region;
      Json::Value skipped;
      skipped["region_id"]=r.id;
      skipped["reason"]=error.what();
      skipped["original_region_retained"]=true;
      skip_reports[row]=skipped;
    }
  };
  if(parallel) {
    std::atomic<size_t> next{0};std::vector<std::future<void>> tasks;
    for(size_t k=0;k<workers;++k)tasks.push_back(std::async(std::launch::async,[&] {
      std::unordered_map<size_t,Region> local_regions;GeometryOverlayCache overlay(256);
      for(auto row=next.fetch_add(1);row<count;row=next.fetch_add(1))
        try {repair(row,local_regions,overlay);}catch(...){errors[row]=std::current_exception();}
    }));
    for(auto& task:tasks)task.get();
  }else {
    std::unordered_map<size_t,Region> unused;GeometryOverlayCache overlay(256);
    for(size_t row=0;row<count;++row)repair(row,unused,overlay);
  }
  for(size_t row=0;row<count;++row) {
    if(errors[row])std::rethrow_exception(errors[row]);
    if(!row_reports[row].isNull())rows.append(row_reports[row]);
    if(!skip_reports[row].isNull())numeric_skips.append(skip_reports[row]);
    if(!repair_reports[row].isNull())proposal_repairs.append(repair_reports[row]);
    total+=gains[row];neighbour_candidates+=candidate_counts[row];height_rejected+=height_counts[row];
  }
  // Subsequent walk reconciliation rebuilds the public mesh from final domains.
  // Keep source triangles aligned too, so intermediate outputs remain inspectable.
  result.surface.triangles.clear();result.surface.owners.clear();
  result.report["region_reports"]=Json::Value(Json::arrayValue);
  for(const auto& r:result.surface.regions) {
    if (!deferIntermediateMesh()) {
    Geometry faces;
    try {faces=r.domain.triangulate();}
    catch(const std::runtime_error&) {
      auto repaired=r.domain.precision(1e-7);
      double change=r.domain.difference(repaired).area()+repaired.difference(r.domain).area();
      if(change>std::max(1e-7,r.domain.area()*1e-7))throw;
      faces=repaired.triangulate();
    }
    for(const auto& face:faces.parts(GEOS_POLYGON)) {
      const auto q=face.coordinates();
      if(q.size()!=4)throw std::runtime_error("Invalid gap repair triangle");
      Triangle t;for(int k=0;k<3;++k){t[k]=q[k];t[k][2]=planeHeight(r.plane,q[k]);}
      result.surface.triangles.push_back(t);result.surface.owners.push_back(r.id);
    }
    }
    result.report["region_reports"].append(r.metadata);
  }
  auto& report=result.report[cross_chart?"cross_chart_gap_repair":"observed_gap_repair"];
  report["regions"]=rows;
  report["summed_added_area_m2"]=total;
  report["uses_queries_or_external_maps"]=false;
  report["skipped_numeric_repairs"]=numeric_skips;
  if(!proposal_repairs.empty())report["numeric_proposal_repairs"]=proposal_repairs;
  auto& performance=result.report["upstream_performance"][cross_chart?"cross_chart_gaps":"gaps"];
  auto total_counter=[](const std::vector<size_t>& rows){size_t sum=0;for(auto n:rows)sum+=n;return Json::UInt64(sum);};
  if(contradiction_bounds)std::cerr<<"GAP_CONTRADICTION_BOUNDS cross_chart="<<cross_chart<<" skipped_impossible_points="<<total_counter(distance_bounds_skips)<<"\n";
  if(std::getenv("TGS_GAP_BUFFER_LAZY"))std::cerr<<"GAP_LAZY_BUFFERS cross_chart="<<cross_chart<<" components="<<total_counter(buffer_components)<<" constructed="<<total_counter(buffer_constructed)<<"\n";
  if(veto_cell_memo)std::cerr<<"GAP_VETO_CELL_MEMO cross_chart="<<cross_chart<<" skipped_redundant_points="<<total_counter(veto_memo_skips)<<"\n";
  GapWindowStats windows;for(const auto& s:window_stats)windows.add(s);performance["local_observation_windows"]=windows.json();
  auto& reduction=performance["work_reduction"];
  reduction["enabled"]=reduce_work;reduction["self_wkb_decodes"]=total_counter(self_decodes);
  reduction["neighbour_wkb_decodes"]=total_counter(neighbour_decodes);reduction["cheap_rejected_neighbour_visits"]=total_counter(cheap_rejects);
  reduction["source_rows_returned_before_clone"]=total_counter(skipped_source_rows);reduction["witness_gate"]=witness_gate;
  reduction["witness_tests"]=total_counter(witness_tests);reduction["zero_interior_returns"]=total_counter(zero_interior_returns);
  reduction["witness_uncertain_fallbacks"]=total_counter(witness_fallbacks);
  performance["collection_cache"]["enabled"]=cached_overlay;
  performance["collection_cache"]["cached_intersections"]=total_counter(cached_intersections);
  performance["collection_cache"]["exact_wkb_audited_intersections"]=total_counter(audited_intersections);
  performance["indexed_distance"]["enabled"]=indexed_distance;
  performance["indexed_distance"]["queries"]=total_counter(distance_queries);
  performance["indexed_distance"]["audited_predicates"]=total_counter(distance_audits);
  performance["local_dependency_components"]=Json::UInt64(neighbours_index.components());
  performance["mode"]=indexed?"indexed":"reference";
  performance["region_candidates"]=Json::UInt64(neighbour_candidates);
  performance["height_rejected_pairs"]=Json::UInt64(height_rejected);
  performance["parallel_workers"]=Json::UInt64(parallel?workers:1);
#if defined(__GLIBC__)
  // Worker-local decoded-neighbour caches have been destroyed. Return their
  // unused arenas before later geometry and query phases, preserving live maps.
  if(local_windows)malloc_trim(0);
#endif

  if(profile_enabled){
    Json::Value profile;profile["cross_chart"]=cross_chart;
    profile["wall_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-phase_begin).count();
    profile["rows"]=Json::UInt64(count);profile["workers"]=Json::UInt64(parallel?workers:1);
    profile["existing_counters"]=performance;
    for(size_t k=0;k<GAP_PHASES;++k){double sum=0,max=0;size_t calls=0;
      for(const auto& p:profiles){sum+=p.seconds[k];max=std::max(max,p.seconds[k]);calls+=p.calls[k];}
      auto& phase=profile["phases"][gap_phase_names[k]];phase["worker_seconds"]=sum;phase["max_row_seconds"]=max;phase["calls"]=Json::UInt64(calls);
    }
    Json::StreamWriterBuilder writer;writer["indentation"]="";
    std::cerr<<"GAP_PROFILE "<<Json::writeString(writer,profile)<<'\n';
  }
  return result;
}
RegionalReconstruction repairObservedSurfaceGaps(const Cloud& raw,const Cloud& normals,
 const RegionalReconstruction& input,bool cross_chart) {
 return repairObservedSurfaceGapsShared(raw,normals,input,cross_chart,nullptr);
}
}
