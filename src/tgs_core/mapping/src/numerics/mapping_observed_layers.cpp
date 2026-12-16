#include <iostream>
#include "shared_mapping_evidence.hpp"
#include "buffered_evidence.hpp"
#include "tgs/source_mapping.hpp"
#include "mapping_internal.hpp"
#include "spatial.hpp"
#include "ordered_bounds_index.hpp"
#include "upstream_config.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <atomic>
#include <cstdlib>
#include <exception>
#include <future>
#include <list>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <chrono>

namespace tgs {
namespace {
struct LayerContext {
  Geometry domain;
  Point plane;
  double minimum_height;
  double maximum_height;
};

void addContext(std::vector<LayerContext>& contexts, const Geometry& domain, Point plane) {
  if (domain.empty() || std::hypot(plane[0], plane[1]) > .55) return;
  double low = INFINITY, high = -INFINITY;
  for (const auto& line : domain.boundary().parts(GEOS_LINESTRING)) {
    for (auto point : line.coordinates()) {
      const double height = planeHeight(plane, point);
      low = std::min(low, height);
      high = std::max(high, height);
    }
  }
  if (low <= high) contexts.push_back({domain.buffer(2.5), plane, low, high});
}

bool overlap(const Geometry& first, const Geometry& second) {
  const auto a = first.bounds(), b = second.bounds();
  return a[0] <= b[2] && b[0] <= a[2] && a[1] <= b[3] && b[1] <= a[3];
}
}  // namespace

static std::vector<Region> retainObservedLayerRegionsSerial(
    const std::vector<Region>& candidates, const std::vector<Region>& anchored,
    const WalkSurface& walk, const Cloud& raw, const Cloud& normals,
    const Json::Value& authority, Json::Value& report,SharedMappingEvidence* shared) {
  if (raw.size() != normals.size()) throw std::invalid_argument("Unaligned layer observations");
  auto result = anchored;
  std::map<int, const Region*> sources;
  std::map<int, size_t> output_indices;
  std::set<size_t> modified_outputs;
  for (const auto& region : candidates) sources.emplace(region.id, &region);
  for (size_t i = 0; i < result.size(); ++i) output_indices.emplace(result[i].id, i);

  // Freeze the independently established layers. Newly retained fragments never
  // lend authority to another fragment, so height or distance cannot drift.
  std::vector<LayerContext> contexts;
  for (const auto& region : anchored) addContext(contexts, region.domain, region.plane);
  for (const auto& patch : walk.patches)
    if (patch.core) addContext(contexts, patch.domain, patch.plane);
  const bool indexed=upstreamIndexEnabled();
  OrderedBoundsIndex context_index,anchor_index;
  if(indexed) {
    for(size_t i=0;i<contexts.size();++i)context_index.insert(i,contexts[i].domain);
    for(size_t i=0;i<anchored.size();++i)anchor_index.insert(i,anchored[i].domain);
  }
  std::unique_ptr<XYIndex> private_tree;
  if(shared)shared->verify(raw);else private_tree.reset(new XYIndex(raw));
  const XYIndex& tree=shared?shared->xy:*private_tree;
  double added_area = 0;
  Json::Value rows(Json::arrayValue);
  for (const auto& component : authority["components"]) {
    if (component["admitted"].asBool()) continue;
    const auto found = sources.find(component["region_id"].asInt());
    if (found == sources.end()) throw std::invalid_argument("Unknown candidate region");
    const auto& source = *found->second;
    if (std::hypot(source.plane[0], source.plane[1]) > .55) continue;
    const auto domain = Geometry::wkt(component["component_wkt"].asString());
    std::vector<Geometry> contextual;
    std::vector<size_t> context_ids;
    if(indexed)context_ids=context_index.query(domain.bounds());
    else {context_ids.resize(contexts.size());std::iota(context_ids.begin(),context_ids.end(),0);}
    for (auto context_id : context_ids) {
      const auto& context=contexts[context_id];
      if (!overlap(domain, context.domain) ||
          std::hypot(source.plane[0] - context.plane[0],
                     source.plane[1] - context.plane[1]) > .15) continue;
      // A finite observed component establishes its extent independently of
      // distance to the trajectory. Context associates its layer once, while
      // measuredDomain and contradictions below determine retained support.
      // Newly retained components never become contexts for another component.
      if (!domain.intersects(context.domain)) continue;
      auto local = domain
                       .heightCompatible(source.plane, context.plane, .12)
                       .halfPlane(source.plane[0], source.plane[1],
                                  source.plane[2] - context.maximum_height - .12)
                       .halfPlane(-source.plane[0], -source.plane[1],
                                  context.minimum_height - .12 - source.plane[2]);
      if (!local.empty()) contextual.push_back(local);
    }
    auto allowed = Geometry::unite(contextual);
    if (allowed.empty() || allowed.area() < .01) continue;
    // A near-height duplicate above an existing sheet is not missing ground.
    std::vector<Geometry> represented;
    std::vector<size_t> anchor_ids;
    if(indexed)anchor_ids=anchor_index.query(allowed.bounds());
    else {anchor_ids.resize(anchored.size());std::iota(anchor_ids.begin(),anchor_ids.end(),0);}
    for (auto anchor_id : anchor_ids) {
      const auto& region=anchored[anchor_id];
      if (overlap(allowed, region.domain))
        represented.push_back(allowed.intersection(region.domain)
                                  .heightCompatible(source.plane, region.plane, .12));
    }
    if (!represented.empty()) allowed = allowed.difference(Geometry::unite(represented));
    if (allowed.empty() || allowed.area() < .01) continue;

    const auto box = allowed.bounds();
    const auto ids = tree.radius({(box[0] + box[2]) / 2, (box[1] + box[3]) / 2, 0},
                                 std::hypot(box[2] - box[0], box[3] - box[1]) / 2 + .45);
    std::vector<size_t> observed;
    std::set<std::pair<long long, long long>> contradictions;
    const BufferedEvidence near(allowed,.45,8);
    for (auto id : ids) {
      const auto point = raw[id];
      const double delta = point[2] - planeHeight(source.plane, point);
      const bool support=std::abs(delta)<=.065 && std::abs(normals[id][2])>=.85;
      const bool contradict=(delta<-.12 && delta>=-.8)||(delta>.12 && delta<=.65);
      if(indexed && !support && !contradict)continue;
      if (indexed ? !near.coversXY(point) : !near.full().covers(Geometry::point(point))) continue;
      if (std::abs(delta) <= .065 && std::abs(normals[id][2]) >= .85) observed.push_back(id);
      if ((delta < -.12 && delta >= -.8) || (delta > .12 && delta <= .65))
        contradictions.emplace(std::floor(point[0] / .04), std::floor(point[1] / .04));
    }
    if (observed.size() < 6) continue;
    Json::Value evidence;
    auto measured = measuredDomain(raw, normals, source.plane, observed, .065, .45, false, evidence);
    auto retained = allowed.intersection(measured);
    std::vector<Geometry> veto;
    for (auto cell : contradictions)
      veto.push_back(Geometry::box(cell.first * .04 - .06, cell.second * .04 - .06,
                                  (cell.first + 1) * .04 + .06, (cell.second + 1) * .04 + .06));
    if (!veto.empty()) retained = retained.difference(Geometry::unite(veto));
    if (retained.empty() || retained.area() < .01) continue;

    // Retain only finite measured triangles clipped to the original candidate.
    // This does not add an edge to the navigation graph or expand XY support.
    evidence["region_id"] = source.id;
    evidence["authority"] = "measured_support_in_established_layer";
    evidence["retained_wkt"] = retained.wkt();
    evidence["retained_area_m2"] = retained.area();
    evidence["original_component_area_m2"] = domain.area();
    evidence["navigation_connection_asserted"] = false;
    rows.append(evidence);
    added_area += retained.area();
    auto output = output_indices.find(source.id);
    if (output == output_indices.end()) {
      Region region = source;
      region.domain = retained;
      output_indices.emplace(source.id, result.size());
      result.push_back(std::move(region));
      output = output_indices.find(source.id);
    } else {
      result[output->second].domain = Geometry::unite({result[output->second].domain, retained});
    }
    auto& region = result[output->second];
    modified_outputs.insert(output->second);
    region.metadata["observed_layer_retention"].append(evidence);
    region.metadata["measured_floor_discovery"] = true;
  }
  // These output-only fields are not read by any retention decision. Preserve
  // every component union in its original order and refresh once per output.
  for (auto index : modified_outputs) {
    auto& region = result[index];
    region.motion = region.domain.buffer(1e-8);
    region.metadata["final_footprint_wkt"] = region.domain.wkt();
    region.metadata["final_area_m2"] = region.domain.area();
  }
  report["components"] = rows;
  report["retained_area_m2"] = added_area;
  report["context_frozen_before_retention"] = true;
  report["context_association_radius_m"] = 2.5;
  report["observed_component_extent_clipped_by_context_radius"] = false;
  report["layer_height_tolerance_m"] = .12;
  report["maximum_measured_edge_m"] = .45;
  report["navigation_connections_added"] = 0;
  return result;
}

namespace {
// Candidate only: this file has deliberately not been compiled or benchmarked
// while the root agent owns the full-map timing run.
//
// Thread-safety audit:
// - PointIndex<2>::radius/ball in spatial.hpp read only points_/ids_; their
//   output vectors, recursion state and arithmetic temporaries are caller-local.
//   The one RAW XYIndex below is built before launch and queried const only.
// - OrderedBoundsIndex contains a numeric Boost R-tree, fallback IDs and a
//   count. query() sorts a caller-local vector. To avoid relying on vendor
//   assumptions about concurrent Boost R-tree queries, each worker gets a
//   deep value copy, constructed SERIALly before any worker starts. This costs
//   O(workers * (contexts + anchored)) numeric entries, not another RAW index.
// - No main-thread Geometry, lazy prepared geometry, or GEOS context is read
//   by a worker. WKB (including SRID) and precision scales are frozen first;
//   context/anchor geometries are restored and prepared in worker-local LRUs.
// - measuredDomain -> triangulateXY uses a local qhT and a private diagnostic
//   FILE; the existing reentrant libqhull_r path remains unchanged.
//
// Only one object needs replacement: mapping_observed_layers.o in
// libtgs_mapping. It requires the existing Geometry::wkb/precisionScale/
// wkbWithPrecisionScale symbols, C++14, -pthread and the current spatial/index
// headers. No new ABI members, extra library or source object is introduced.
struct FrozenLayerGeometry {
  std::string bytes;
  double scale=0;
};
FrozenLayerGeometry freezeLayerGeometry(const Geometry& geometry) {
  FrozenLayerGeometry frozen;
  frozen.bytes=geometry.wkb();
  frozen.scale=geometry.precisionScale();
  return frozen;
}
struct FrozenLayerContext {
  FrozenLayerGeometry geometry;
  Point plane;
  double minimum_height=0,maximum_height=0;
};
struct FrozenLayerAnchor {
  FrozenLayerGeometry geometry;
  Point plane;
};
template<class Descriptor>
class WorkerLayerGeometryCache {
  struct Entry {size_t id;Geometry geometry;};
  using Entries=std::list<Entry>;
  const std::vector<Descriptor>& input_;
  Entries recent_;
  std::unordered_map<size_t,typename Entries::iterator> lookup_;
 public:
  explicit WorkerLayerGeometryCache(const std::vector<Descriptor>& input):input_(input) {}
  const Geometry& get(size_t id) {
    auto found=lookup_.find(id);
    if(found!=lookup_.end()) {
      recent_.splice(recent_.begin(),recent_,found->second);
      return recent_.front().geometry;
    }
    const auto& frozen=input_.at(id).geometry;
    auto restored=Geometry::wkbWithPrecisionScale(frozen.bytes,frozen.scale);
    recent_.push_front(Entry{id,std::move(restored)});
    try {lookup_.emplace(id,recent_.begin());}
    catch(...) {recent_.pop_front();throw;}
    // This bounds ONLY retained acceleration memory. A miss restores exactly
    // the same WKB/precision; no observation, context or map size is capped.
    while(recent_.size()>128) {
      lookup_.erase(recent_.back().id);
      recent_.pop_back();
    }
    return recent_.front().geometry;
  }
};
struct WorkerLayerIndices {
  OrderedBoundsIndex contexts,anchors;
  WorkerLayerIndices(const OrderedBoundsIndex& context_index,
                     const OrderedBoundsIndex& anchor_index)
      :contexts(context_index),anchors(anchor_index) {}
};
struct PreparedLayerComponent {
  bool accepted=false;
  const Region* source=nullptr;
  FrozenLayerGeometry retained;
  Json::Value evidence;
};

std::vector<Region> retainObservedLayerRegionsParallel(
    const std::vector<Region>& candidates,const std::vector<Region>& anchored,
    const WalkSurface& walk,const Cloud& raw,const Cloud& normals,
    const Json::Value& authority,Json::Value& report,size_t workers,SharedMappingEvidence* shared) {
  if(raw.size()!=normals.size())throw std::invalid_argument("Unaligned layer observations");
  const auto began=std::chrono::steady_clock::now();
  auto mark=began;
  auto elapsed=[&](){const auto now=std::chrono::steady_clock::now();const double v=std::chrono::duration<double>(now-mark).count();mark=now;return v;};
  const char* setting=std::getenv("TGS_LAYER_REMAINING_PARALLEL");
  const bool parallel_rest=setting && std::string(setting)!="0";
  auto result=anchored;
  std::map<int,const Region*> sources;
  std::map<int,size_t> output_indices;
  std::set<size_t> modified_outputs;
  for(const auto& region:candidates)sources.emplace(region.id,&region);
  for(size_t i=0;i<result.size();++i)output_indices.emplace(result[i].id,i);

  // Keep the original context-construction order and operations. Newly
  // retained components are not allowed to become a context or an anchor.
  std::vector<LayerContext> contexts;
  if(!parallel_rest){
    for(const auto& region:anchored)addContext(contexts,region.domain,region.plane);
    for(const auto& patch:walk.patches)if(patch.core)addContext(contexts,patch.domain,patch.plane);
  }else{
    // Only immutable WKB/numeric data crosses threads; identical context order.
    std::vector<FrozenLayerAnchor> inputs;
    for(const auto& region:anchored)inputs.push_back({freezeLayerGeometry(region.domain),region.plane});
    for(const auto& patch:walk.patches)if(patch.core)inputs.push_back({freezeLayerGeometry(patch.domain),patch.plane});
    std::vector<std::unique_ptr<FrozenLayerContext>> outputs(inputs.size());
    std::vector<std::exception_ptr> failures(inputs.size());
    std::atomic<size_t> next_context{0};std::vector<std::future<void>> jobs;
    for(size_t worker=0;worker<workers;++worker)jobs.push_back(std::async(std::launch::async,[&]{
      for(size_t i=next_context.fetch_add(1);i<inputs.size();i=next_context.fetch_add(1))try{
        const auto& input=inputs[i];
        const auto domain=Geometry::wkbWithPrecisionScale(input.geometry.bytes,input.geometry.scale);
        std::vector<LayerContext> local;addContext(local,domain,input.plane);
        if(!local.empty()){const auto& c=local.front();outputs[i].reset(new FrozenLayerContext{
            freezeLayerGeometry(c.domain),c.plane,c.minimum_height,c.maximum_height});}
      }catch(...){failures[i]=std::current_exception();}
    }));
    for(auto& job:jobs)job.get();
    for(size_t i=0;i<inputs.size();++i){if(failures[i])std::rethrow_exception(failures[i]);
      if(outputs[i]){const auto& c=*outputs[i];contexts.push_back({
          Geometry::wkbWithPrecisionScale(c.geometry.bytes,c.geometry.scale),c.plane,c.minimum_height,c.maximum_height});}}
  }
  const double context_seconds=elapsed();
  const bool indexed=upstreamIndexEnabled();
  OrderedBoundsIndex context_index,anchor_index;
  if(indexed) {
    for(size_t i=0;i<contexts.size();++i)context_index.insert(i,contexts[i].domain);
    for(size_t i=0;i<anchored.size();++i)anchor_index.insert(i,anchored[i].domain);
  }
  std::unique_ptr<XYIndex> private_tree;
  if(shared)shared->verify(raw);else private_tree.reset(new XYIndex(raw));
  const XYIndex& tree=shared?shared->xy:*private_tree;
  std::vector<FrozenLayerContext> frozen_contexts;
  frozen_contexts.reserve(contexts.size());
  for(const auto& context:contexts)frozen_contexts.push_back(
      FrozenLayerContext{freezeLayerGeometry(context.domain),context.plane,
                         context.minimum_height,context.maximum_height});
  std::vector<FrozenLayerAnchor> frozen_anchors;
  frozen_anchors.reserve(anchored.size());
  for(const auto& anchor:anchored)frozen_anchors.push_back(
      FrozenLayerAnchor{freezeLayerGeometry(anchor.domain),anchor.plane});
  std::vector<std::unique_ptr<WorkerLayerIndices>> private_indices;
  private_indices.reserve(workers);
  for(size_t worker=0;worker<workers;++worker)
    private_indices.emplace_back(new WorkerLayerIndices(context_index,anchor_index));

  const double index_freeze_seconds=elapsed();
  const auto& components=authority["components"];
  const size_t count=components.size();
  std::vector<PreparedLayerComponent> prepared(count);
  std::vector<std::exception_ptr> errors(count);
  const auto& immutable_sources=sources;
  auto prepare=[&](size_t row,WorkerLayerIndices& indices,
      WorkerLayerGeometryCache<FrozenLayerContext>& context_cache,
      WorkerLayerGeometryCache<FrozenLayerAnchor>& anchor_cache) {
    const auto& component=components[Json::ArrayIndex(row)];
    if(component["admitted"].asBool())return;
    const auto found=immutable_sources.find(component["region_id"].asInt());
    if(found==immutable_sources.end())throw std::invalid_argument("Unknown candidate region");
    const auto& source=*found->second;
    if(std::hypot(source.plane[0],source.plane[1])>.55)return;
    const auto domain=Geometry::wkt(component["component_wkt"].asString());
    std::vector<Geometry> contextual;
    std::vector<size_t> context_ids;
    if(indexed)context_ids=indices.contexts.query(domain.bounds());
    else {context_ids.resize(frozen_contexts.size());std::iota(context_ids.begin(),context_ids.end(),0);}
    for(auto context_id:context_ids) {
      const auto& context=frozen_contexts[context_id];
      const auto& context_domain=context_cache.get(context_id);
      if(!overlap(domain,context_domain) ||
          std::hypot(source.plane[0]-context.plane[0],source.plane[1]-context.plane[1])>.15)continue;
      if(!domain.intersects(context_domain))continue;
      auto local=domain.heightCompatible(source.plane,context.plane,.12)
          .halfPlane(source.plane[0],source.plane[1],source.plane[2]-context.maximum_height-.12)
          .halfPlane(-source.plane[0],-source.plane[1],context.minimum_height-.12-source.plane[2]);
      if(!local.empty())contextual.push_back(local);
    }
    auto allowed=Geometry::unite(contextual);
    if(allowed.empty() || allowed.area()<.01)return;
    std::vector<Geometry> represented;
    std::vector<size_t> anchor_ids;
    if(indexed)anchor_ids=indices.anchors.query(allowed.bounds());
    else {anchor_ids.resize(frozen_anchors.size());std::iota(anchor_ids.begin(),anchor_ids.end(),0);}
    for(auto anchor_id:anchor_ids) {
      const auto& anchor=frozen_anchors[anchor_id];
      const auto& anchor_domain=anchor_cache.get(anchor_id);
      if(overlap(allowed,anchor_domain))represented.push_back(
          allowed.intersection(anchor_domain).heightCompatible(source.plane,anchor.plane,.12));
    }
    if(!represented.empty())allowed=allowed.difference(Geometry::unite(represented));
    if(allowed.empty() || allowed.area()<.01)return;

    const auto box=allowed.bounds();
    const auto ids=tree.radius({(box[0]+box[2])/2,(box[1]+box[3])/2,0},
                               std::hypot(box[2]-box[0],box[3]-box[1])/2+.45);
    std::vector<size_t> observed;
    std::set<std::pair<long long,long long>> contradictions;
    const BufferedEvidence near(allowed,.45,8);
    for(auto id:ids) {
      const auto point=raw[id];
      const double delta=point[2]-planeHeight(source.plane,point);
      const bool support=std::abs(delta)<=.065 && std::abs(normals[id][2])>=.85;
      const bool contradict=(delta<-.12 && delta>=-.8)||(delta>.12 && delta<=.65);
      if(indexed && !support && !contradict)continue;
      if(indexed ? !near.coversXY(point) : !near.full().covers(Geometry::point(point)))continue;
      if(std::abs(delta)<=.065 && std::abs(normals[id][2])>=.85)observed.push_back(id);
      if((delta<-.12 && delta>=-.8)||(delta>.12 && delta<=.65))
        contradictions.emplace(std::floor(point[0]/.04),std::floor(point[1]/.04));
    }
    if(observed.size()<6)return;
    Json::Value evidence;
    auto measured=measuredDomain(raw,normals,source.plane,observed,.065,.45,false,evidence);
    auto retained=allowed.intersection(measured);
    std::vector<Geometry> veto;
    for(auto cell:contradictions)veto.push_back(Geometry::box(
        cell.first*.04-.06,cell.second*.04-.06,(cell.first+1)*.04+.06,(cell.second+1)*.04+.06));
    if(!veto.empty())retained=retained.difference(Geometry::unite(veto));
    if(retained.empty() || retained.area()<.01)return;
    evidence["region_id"]=source.id;
    evidence["authority"]="measured_support_in_established_layer";
    evidence["retained_wkt"]=retained.wkt();
    evidence["retained_area_m2"]=retained.area();
    evidence["original_component_area_m2"]=domain.area();
    evidence["navigation_connection_asserted"]=false;
    auto& output=prepared[row];
    output.source=&source;output.retained=freezeLayerGeometry(retained);
    output.evidence=std::move(evidence);output.accepted=true;
  };

  std::atomic<size_t> next{0};
  std::vector<std::future<void>> tasks;tasks.reserve(workers);
  for(size_t worker=0;worker<workers;++worker)tasks.push_back(std::async(std::launch::async,[&,worker] {
    WorkerLayerGeometryCache<FrozenLayerContext> context_cache(frozen_contexts);
    WorkerLayerGeometryCache<FrozenLayerAnchor> anchor_cache(frozen_anchors);
    for(size_t row=next.fetch_add(1);row<count;row=next.fetch_add(1))
      try {prepare(row,*private_indices[worker],context_cache,anchor_cache);}
      catch(...) {errors[row]=std::current_exception();}
  }));
  for(auto& task:tasks)task.get();

  const double component_seconds=elapsed();
  // Commit and rethrow in the original component order. In particular a
  // commit failure in row i must precede a prepare failure from later row j;
  // do NOT pre-scan/rethrow the errors vector before doing these commits.
  double added_area=0;
  Json::Value rows(Json::arrayValue);
  if(!parallel_rest){
  for(size_t row=0;row<count;++row) {
    if(errors[row])std::rethrow_exception(errors[row]);
    const auto& component=prepared[row];
    if(!component.accepted)continue;
    const auto& source=*component.source;
    const auto retained=Geometry::wkbWithPrecisionScale(component.retained.bytes,component.retained.scale);
    const auto& evidence=component.evidence;
    rows.append(evidence);
    added_area+=retained.area();
    auto output=output_indices.find(source.id);
    if(output==output_indices.end()) {
      Region region=source;region.domain=retained;
      output_indices.emplace(source.id,result.size());result.push_back(std::move(region));
      output=output_indices.find(source.id);
    }else result[output->second].domain=Geometry::unite({result[output->second].domain,retained});
    auto& region=result[output->second];
    modified_outputs.insert(output->second);
    region.metadata["observed_layer_retention"].append(evidence);
    region.metadata["measured_floor_discovery"]=true;
    prepared[row]=PreparedLayerComponent{};
  }
  // Same deferred output refresh as the serial path; preparation remains frozen.
  for(auto index:modified_outputs) {
    auto& region=result[index];
    region.motion=region.domain.buffer(1e-8);
    region.metadata["final_footprint_wkt"]=region.domain.wkt();
    region.metadata["final_area_m2"]=region.domain.area();
  }

  }else{
    struct CommitInput {FrozenLayerGeometry initial;bool has_initial=false;
      std::vector<size_t> rows;Json::Value metadata;};
    struct CommitOutput {FrozenLayerGeometry domain,motion;Json::Value metadata;
      std::exception_ptr error;size_t error_row=std::numeric_limits<size_t>::max();};
    std::map<size_t,CommitInput> grouped;
    std::exception_ptr pending_error;size_t pending_error_row=std::numeric_limits<size_t>::max();
    // Preserve original result insertion, report rows and floating sum order.
    for(size_t row=0;row<count;++row){
      if(errors[row]){pending_error=errors[row];pending_error_row=row;break;}
      const auto& component=prepared[row];if(!component.accepted)continue;
      const auto& source=*component.source;
      const auto retained=Geometry::wkbWithPrecisionScale(component.retained.bytes,component.retained.scale);
      rows.append(component.evidence);added_area+=retained.area();
      auto output=output_indices.find(source.id);
      const bool existed=output!=output_indices.end();
      if(!existed){output_indices.emplace(source.id,result.size());result.push_back(source);output=output_indices.find(source.id);}
      const size_t slot=output->second;
      auto inserted=grouped.emplace(slot,CommitInput{});
      if(inserted.second){auto& job=inserted.first->second;job.has_initial=existed;
        if(existed)job.initial=freezeLayerGeometry(result[slot].domain);
        job.metadata=result[slot].metadata;}
      inserted.first->second.rows.push_back(row);
    }
    std::vector<std::pair<size_t,CommitInput>> inputs;
    for(auto& entry:grouped)inputs.emplace_back(entry.first,std::move(entry.second));
    std::vector<CommitOutput> outputs(inputs.size());std::atomic<size_t> next_commit{0};
    std::vector<std::future<void>> jobs;
    for(size_t worker=0;worker<workers;++worker)jobs.push_back(std::async(std::launch::async,[&]{
      for(size_t i=next_commit.fetch_add(1);i<inputs.size();i=next_commit.fetch_add(1)){
        auto& output=outputs[i];const auto& input=inputs[i].second;size_t row=input.rows.front();
        try{
          Geometry domain;bool initialized=input.has_initial;
          if(initialized)domain=Geometry::wkbWithPrecisionScale(input.initial.bytes,input.initial.scale);
          Json::Value metadata=input.metadata;
          for(auto component_row:input.rows){row=component_row;const auto& component=prepared[row];
            const auto retained=Geometry::wkbWithPrecisionScale(component.retained.bytes,component.retained.scale);
            if(initialized)domain=Geometry::unite({domain,retained});else{domain=retained;initialized=true;}
            metadata["observed_layer_retention"].append(component.evidence);metadata["measured_floor_discovery"]=true;
          }
          if(pending_error)continue; // Original path throws before any final refresh.
          row=std::numeric_limits<size_t>::max();
          auto motion=domain.buffer(1e-8);
          metadata["final_footprint_wkt"]=domain.wkt();metadata["final_area_m2"]=domain.area();
          output.domain=freezeLayerGeometry(domain);output.motion=freezeLayerGeometry(motion);
          output.metadata=std::move(metadata);
        }catch(...){output.error=std::current_exception();output.error_row=row;}
      }
    }));
    for(auto& job:jobs)job.get();
    size_t earliest=pending_error_row;std::exception_ptr failure=pending_error;
    for(const auto& output:outputs)if(output.error && (!failure || output.error_row<earliest)){
      failure=output.error;earliest=output.error_row;}
    if(failure)std::rethrow_exception(failure);
    for(size_t i=0;i<inputs.size();++i){auto& region=result[inputs[i].first];auto& output=outputs[i];
      region.domain=Geometry::wkbWithPrecisionScale(output.domain.bytes,output.domain.scale);
      region.motion=Geometry::wkbWithPrecisionScale(output.motion.bytes,output.motion.scale);
      region.metadata=std::move(output.metadata);}
  }
  const double commit_seconds=elapsed();
  report["components"]=rows;report["retained_area_m2"]=added_area;
  report["context_frozen_before_retention"]=true;
  report["context_association_radius_m"]=2.5;
  report["observed_component_extent_clipped_by_context_radius"]=false;
  report["layer_height_tolerance_m"]=.12;report["maximum_measured_edge_m"]=.45;
  report["navigation_connections_added"]=0;
  auto& stages=report["remaining_parallel_stages"];
  stages["enabled"]=parallel_rest;stages["contexts_seconds"]=context_seconds;
  stages["index_freeze_seconds"]=index_freeze_seconds;stages["components_seconds"]=component_seconds;
  stages["commit_seconds"]=commit_seconds;
  if(std::getenv("TGS_LAYER_PROFILE"))std::cerr<<"LAYER_REMAINING_PROFILE "<<stages.toStyledString()<<std::endl;
  return result;
}
} // namespace

std::vector<Region> retainObservedLayerRegionsShared(
    const std::vector<Region>& candidates,const std::vector<Region>& anchored,
    const WalkSurface& walk,const Cloud& raw,const Cloud& normals,
    const Json::Value& authority,Json::Value& report,SharedMappingEvidence* shared) {
  size_t workers=1;
  if(const auto* value=std::getenv("TGS_UPSTREAM_WORKERS")) {
    const std::string text=value;
    if(!text.empty()) {
      if(text.find('-')!=std::string::npos)throw std::invalid_argument("TGS_UPSTREAM_WORKERS must be a positive integer");
      size_t end=0;const auto parsed=std::stoull(text,&end);
      if(end!=text.size() || parsed==0 || parsed>std::numeric_limits<size_t>::max())
        throw std::invalid_argument("TGS_UPSTREAM_WORKERS must be a positive integer");
      workers=static_cast<size_t>(parsed);
    }
  }
  // Unset/1 workers keep the serial preparation and original union sequence;
  // both paths defer only the unused intermediate output-field refreshes.
  if(workers<=1 || !authority["components"].isArray() || authority["components"].size()<2)
    return retainObservedLayerRegionsSerial(candidates,anchored,walk,raw,normals,authority,report,shared);
  workers=std::min(workers,size_t(authority["components"].size()));
  return retainObservedLayerRegionsParallel(candidates,anchored,walk,raw,normals,authority,report,workers,shared);
}
std::vector<Region> retainObservedLayerRegions(const std::vector<Region>& candidates,
 const std::vector<Region>& anchored,const WalkSurface& walk,const Cloud& raw,const Cloud& normals,
 const Json::Value& authority,Json::Value& report) {
 return retainObservedLayerRegionsShared(candidates,anchored,walk,raw,normals,authority,report,nullptr);
}
}  // namespace tgs
