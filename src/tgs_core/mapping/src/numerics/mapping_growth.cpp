#include <future>
#include <iostream>
#include <chrono>
#include "local_change_index.hpp"
#include <atomic>
#include <cstdlib>
#include <memory>
#include "deferred_mesh.hpp"
#include "mapping_internal.hpp"
#include "surface_evidence.hpp"
#include "tgs/source_mapping.hpp"
#include <cmath>
#include <numeric>
namespace tgs {
// source_gap_repair.py: global observed same-sheet growth. Local loft repair
// is a separate stage; this routine never authorizes unobserved extensions.
RegionalReconstruction growObservedSourceEvidence(const Cloud& raw, const Cloud& normals,
                                          const RegionalReconstruction& source,SurfaceEvidenceContext* shared) {
  auto result = source;
  Json::Value records(Json::arrayValue);
  std::vector<size_t> ids(raw.size());
  std::iota(ids.begin(), ids.end(), 0);
  const size_t count=source.surface.regions.size();
  size_t workers=1;
  if(std::getenv("TGS_PARALLEL_GROWTH_EVIDENCE"))if(const auto* p=std::getenv("TGS_UPSTREAM_WORKERS"))workers=std::max(1,std::stoi(p));
  workers=std::min(workers,std::max(size_t(1),count));
  std::vector<std::vector<size_t>> candidate_rows(count);
  std::vector<std::string> original_wkb(count);std::vector<double> original_scale(count);
  std::vector<unsigned char> eligible(count,0);
  // Shared evidence context owns a lazy index and statistics. Query it only
  // in this serial pass; immutable row lists may then be used concurrently.
  for(size_t row=0;row<count;++row){const auto& r=source.surface.regions[row];
    eligible[row]=r.metadata["observed_boundary_normal_evidence"].get("eligible",false).asBool();
    if(!eligible[row])continue;
    if(shared)candidate_rows[row]=shared->rows(raw,normals,r.plane,.05);
    if(workers>1){original_wkb[row]=r.domain.wkb();original_scale[row]=r.domain.precisionScale();}
  }
  const char* overlap_setting=std::getenv("TGS_GROWTH_LOCAL_OVERLAP");
  const bool local_overlap=overlap_setting && std::string(overlap_setting)=="1";
  const bool audit_overlap=std::getenv("TGS_GROWTH_AUDIT_OVERLAP")!=nullptr;
  LocalChangeIndex existing_index;
  if(local_overlap)for(size_t i=0;i<count;++i)existing_index.insert(i,result.surface.regions[i].domain);
  size_t overlap_opportunities=0,overlap_candidates=0,overlap_exact_tests=0;
  double overlap_seconds=0;
  struct GrowthPrepared{Geometry expanded;Json::Value evidence;};
  auto prepare=[&](size_t row){
    GrowthPrepared prepared;if(!eligible[row])return prepared;
    const auto& original=source.surface.regions[row];
    Region region;region.plane=original.plane;region.metadata=original.metadata;
    region.domain=workers>1?Geometry::wkbWithPrecisionScale(original_wkb[row],original_scale[row]):original.domain;
    auto& evidence=prepared.evidence;
    const auto& candidates=candidate_rows[row];
    auto domain = measuredDomain(raw, normals, region.plane, shared?candidates:ids, .05, .24, true, evidence);
    if (domain.empty()) return prepared;
    Cloud path;
    for (auto p : region.metadata["source_path_xyz"]) {
      auto q = jsonPoint(p);
      if (std::abs(q[2] - planeHeight(region.plane, q)) <= .12) path.push_back(q);
    }
    std::vector<Geometry> selected;
    for (auto part : domain.parts(GEOS_POLYGON)) {
      bool contact = part.intersection(region.domain).area() > 1e-7;
      if (!contact) {
        auto nearby = part.buffer(.06);
        for (auto q : path)
          if (nearby.covers(Geometry::point(q))) {
            contact = true;
            break;
          }
      }
      if (contact) selected.push_back(part.buffer(-.03, 16, GEOSBUF_JOIN_MITRE));
    }
    auto expanded = Geometry::unite(selected);
    if (expanded.empty()) return prepared;
    prepared.expanded=std::move(expanded);return prepared;
  };
  std::vector<std::unique_ptr<GrowthPrepared>> ready(count);std::vector<std::exception_ptr> errors(count);
  const char* balanced_setting=std::getenv("TGS_GROWTH_BALANCED_BATCH");
  const bool balanced=balanced_setting && std::string(balanced_setting)=="1";
  std::vector<size_t> tasks_in_order;
  for(size_t i=0;i<count;++i)if(!balanced || eligible[i])tasks_in_order.push_back(i);
  const size_t batch_size=workers*(balanced?4:1);
  double prepare_wall_seconds=0;
  std::vector<double> prepare_seconds(count,0);
  // Each worker owns a GEOS context. All workers join before any returned
  // geometry is read/destroyed by the serial consumer; no live context races.
  for(size_t first=0;first<tasks_in_order.size();first+=batch_size){
    const size_t last=std::min(tasks_in_order.size(),first+batch_size);
    const auto batch_started=std::chrono::steady_clock::now();
    std::atomic<size_t> next{first};std::vector<std::future<void>> tasks;
    auto worker=[&]{for(size_t task=next.fetch_add(1);task<last;task=next.fetch_add(1)){
      const size_t row=tasks_in_order[task];const auto began=std::chrono::steady_clock::now();
      try{ready[row].reset(new GrowthPrepared(prepare(row)));}catch(...){errors[row]=std::current_exception();}
      prepare_seconds[row]=std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();
    }};
    if(workers==1)worker();
    else for(size_t i=0;i<std::min(workers,last-first);++i)tasks.push_back(std::async(std::launch::async,worker));
    for(auto& task:tasks)task.get();
    prepare_wall_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-batch_started).count();
    for(size_t task=first;task<last;++task){
      const size_t row=tasks_in_order[task];
      if(errors[row])std::rethrow_exception(errors[row]);
      if(!ready[row]||ready[row]->expanded.empty())continue;
      auto& region=result.surface.regions[row];
      auto expanded=std::move(ready[row]->expanded);auto evidence=std::move(ready[row]->evidence);
    auto bounds = expanded.bounds();
    Cloud corners = {{bounds[0], bounds[1], 0},
                     {bounds[2], bounds[3], 0},
                     {bounds[0], bounds[3], 0},
                     {bounds[2], bounds[1], 0}};
    const auto overlap_started=std::chrono::steady_clock::now();
    std::vector<size_t> old_ids;
    if(local_overlap)old_ids=existing_index.query(expanded);
    else {old_ids.resize(count);std::iota(old_ids.begin(),old_ids.end(),0);}
    overlap_opportunities+=count;overlap_candidates+=old_ids.size();
    if(local_overlap && audit_overlap)for(size_t i=0;i<count;++i)
      if(!std::binary_search(old_ids.begin(),old_ids.end(),i) &&
         !result.surface.regions[i].domain.empty() && expanded.intersects(result.surface.regions[i].domain))
        throw std::logic_error("Growth index excluded an intersecting current domain");
    std::vector<Geometry> existing;
    for (auto old_id : old_ids) {
      const auto& old=result.surface.regions[old_id];
      if(old.domain.empty())continue;
      // The unchanged scalar predicate is independent of the intersection.
      // Rejecting its false cases early cannot alter the union operands.
      bool compatible = true;
      if(!local_overlap){++overlap_exact_tests;if(!expanded.intersects(old.domain))continue;}
      for (auto p : corners)
        if (std::abs(planeHeight(region.plane, p) - planeHeight(old.plane, p)) > .03)
          compatible = false;
      if(local_overlap && compatible){++overlap_exact_tests;compatible=expanded.intersects(old.domain);}
      if (compatible) existing.push_back(old.domain);
    }
    overlap_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-overlap_started).count();
    double before = region.domain.area();
    region.domain =
        Geometry::unite({region.domain, expanded.difference(Geometry::unite(existing))});
    region.motion = region.domain.buffer(1e-8);
    // Append the NEW envelope for this same ID. Stale entries only add false
    // candidates; query sorts/deduplicates IDs, preserving source order.
    if(local_overlap)existing_index.insert(row,region.domain);
    evidence["added_area_m2"] = region.domain.area() - before;
    evidence["source_selects_sheet_without_longitudinal_crop"] = true;
    region.metadata["observed_global_growth"] = evidence;
    Json::Value record;
    record["id"] = region.id;
    record["added_area_m2"] = region.domain.area() - before;
    records.append(record);
  }
  }
  result.surface.triangles.clear();
  result.surface.owners.clear();
  result.report["region_reports"] = Json::Value(Json::arrayValue);
  for (auto& r : result.surface.regions) {
    r.metadata["final_footprint_wkt"] = r.domain.wkt();
    r.metadata["final_area_m2"] = r.domain.area();
    result.report["region_reports"].append(r.metadata);
if (!deferIntermediateMesh()) {
    for (auto face : r.domain.triangulate().parts(GEOS_POLYGON)) {
      auto points = face.coordinates();
      if (points.size() != 4) throw std::runtime_error("Nontriangular grown face");
      Triangle triangle;
      for (int k = 0; k < 3; ++k) {
        triangle[k] = points[k];
        triangle[k][2] = planeHeight(r.plane, points[k]);
      }
      result.surface.triangles.push_back(triangle);
      result.surface.owners.push_back(r.id);
    }
    }
  }
  result.report["observed_source_growth"] = records;
  Json::Value work;
  work["balanced_batches"]=balanced;work["batch_size"]=Json::UInt64(batch_size);
  work["prepared_rows"]=Json::UInt64(tasks_in_order.size());work["prepare_wall_seconds"]=prepare_wall_seconds;
  work["prepare_worker_seconds"]=std::accumulate(prepare_seconds.begin(),prepare_seconds.end(),0.);
  work["largest_prepare_seconds"]=prepare_seconds.empty()?0:*std::max_element(prepare_seconds.begin(),prepare_seconds.end());
  work["enabled"]=local_overlap;work["full_scan_opportunities"]=Json::UInt64(overlap_opportunities);
  work["candidate_pairs"]=Json::UInt64(overlap_candidates);work["exact_intersections"]=Json::UInt64(overlap_exact_tests);
  work["overlap_seconds"]=overlap_seconds;work["excluded_candidates_audited"]=audit_overlap;
  result.report["growth_local_overlap"]=work;
  Json::StreamWriterBuilder writer;writer["indentation"]="";
  std::cerr<<"GROWTH_LOCAL_OVERLAP "<<Json::writeString(writer,work)<<'\n';
  result.report["regional_triangles"] = Json::UInt64(result.surface.triangles.size());
  return result;
}
RegionalReconstruction growObservedSource(const Cloud& raw,const Cloud& normals,const RegionalReconstruction& source){return growObservedSourceEvidence(raw,normals,source,nullptr);}
}  // namespace tgs
