#include <future>
#include <mutex>
#include <atomic>
#include "deferred_mesh.hpp"
#include "mapping_internal.hpp"
#include "spatial.hpp"
#include "path_candidates.hpp"
#include "prepared_observations.hpp"
#include "surface_evidence.hpp"
#include <chrono>
#include <cstdlib>
#include <memory>
#include "upstream_config.hpp"
#include "tgs/source_mapping.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
namespace tgs {
namespace {
double quantile(std::vector<double> v, double q) {
  std::sort(v.begin(), v.end());
  double at = q * (v.size() - 1);
  size_t i = at;
  return v[i] + (at - i) * (v[std::min(i + 1, v.size() - 1)] - v[i]);
}
bool fitFloor(const Cloud& raw, const Cloud& normals, const Cloud& path, Point initial,
              Point& plane, Json::Value& evidence,const XYIndex* prepared_raw,
              std::uint64_t& candidate_rows) {
  XYIndex source(path);
  Cloud points;
  const bool indexed=upstreamIndexEnabled();
  std::vector<size_t> candidates;
  if(prepared_raw)candidates=recordedPathCandidates(*prepared_raw,raw.size(),path);
  const size_t count=prepared_raw?candidates.size():raw.size();candidate_rows+=count;
  for (size_t at = 0; at < count; ++at) {
    const size_t i=prepared_raw?candidates[at]:at;
    if(indexed && !(std::abs(normals[i][2])>=.8))continue;
    const auto p=raw[i];
    const auto row=indexed?source.nearestWithin(p,1.):source.nearest(p,1)[0];
    if(row==size_t(-1))continue;
    const auto s=path[row];
    double expected = s[2] + (p[0] - s[0]) * initial[0] + (p[1] - s[1]) * initial[1];
    if (std::hypot(p[0] - s[0], p[1] - s[1]) <= 1. && std::abs(normals[i][2]) >= .8 &&
        std::abs(p[2] - expected) < .20)
      points.push_back(p);
  }
  if (points.size() < 60) return false;
  std::stable_sort(points.begin(), points.end(), [](Point a, Point b) { return a[2] > b[2]; });
  std::map<std::array<double, 2>, Point> cells;
  for (auto p : points)
    cells.emplace(std::array<double, 2>{std::floor(p[0] / .08), std::floor(p[1] / .08)}, p);
  Eigen::Vector2d origin = Eigen::Vector2d::Zero();
  for (auto& item : cells) origin += Eigen::Vector2d(item.second[0], item.second[1]);
  origin /= cells.size();
  Eigen::MatrixXd matrix(cells.size(), 3);
  Eigen::VectorXd heights(cells.size());
  size_t i = 0;
  for (auto& item : cells) {
    auto p = item.second;
    matrix.row(i) << p[0] - origin[0], p[1] - origin[1], 1.;
    heights[i++] = p[2];
  }
  if (matrix.jacobiSvd().singularValues().minCoeff() < .1) return false;
  Eigen::Vector3d fit(initial[0], initial[1],
                      initial[2] + origin[0] * initial[0] + origin[1] * initial[1]);
  auto objective = [&](Eigen::Vector3d f) {
    Eigen::ArrayXd r = (matrix * f - heights).array() / .06;
    return ((1 + r.square()).sqrt() - 1).sum() * .06 * .06;
  };
  for (int iteration = 0; iteration < 100; ++iteration) {
    Eigen::VectorXd r = matrix * fit - heights;
    Eigen::ArrayXd w = (1 + (r.array() / .06).square()).sqrt().inverse();
    Eigen::Vector3d gradient = matrix.transpose() * (w * r.array()).matrix();
    if (gradient.lpNorm<Eigen::Infinity>() < 1e-10) break;
    Eigen::Matrix3d h = matrix.transpose() * w.pow(3).matrix().asDiagonal() * matrix;
    Eigen::Vector3d step = h.completeOrthogonalDecomposition().solve(-gradient);
    if (!step.allFinite()) return false;
    double fraction = 1., before = objective(fit);
    while (fraction > 1e-10 &&
           objective(fit + fraction * step) > before + 1e-4 * fraction * gradient.dot(step))
      fraction *= .5;
    fit += fraction * step;
    if ((fraction * step).norm() < 1e-12 * (1 + fit.norm())) break;
  }
  fit[2] -= origin.dot(fit.head<2>());
  plane = {fit[0], fit[1], fit[2]};
  std::vector<double> errors;
  for (auto& item : cells)
    errors.push_back(std::abs(item.second[2] - planeHeight(plane, item.second)));
  double p90 = quantile(errors, .9);
  evidence["points"] = Json::UInt64(cells.size());
  evidence["residual_p90_m"] = p90;
  evidence["old_plane"] = pointJson(initial);
  evidence["new_plane"] = pointJson(plane);
  return std::hypot(plane[0], plane[1]) <= .85 && p90 <= .06;
}
}  // namespace
RegionalReconstruction refitObservedFloorsEvidence(const Cloud& raw, const Cloud& normals,
                                           const RegionalReconstruction& input,PreparedObservationContext* prepared,SurfaceEvidenceContext* shared) {
  auto result = input;
  auto unchanged = input.surface.regions;
  const auto setting=std::getenv("TGS_REFIT_LOCAL_CANDIDATES");
  const bool prepared_enabled=upstreamIndexEnabled()&&(!setting||std::string(setting)!="0");
  if(prepared)prepared->requirePair(raw,normals);
  std::unique_ptr<XYIndex> owned_raw;
  const XYIndex* prepared_raw=nullptr;
  std::uint64_t fit_calls=0,candidate_rows=0,index_builds=0;
  double index_seconds=0;
  Json::Value records(Json::arrayValue), skipped(Json::arrayValue);
  std::vector<size_t> ids(raw.size());
  std::iota(ids.begin(), ids.end(), 0);
  const auto refit_started=std::chrono::steady_clock::now();
  std::vector<size_t> eligible;
  std::vector<Cloud> paths(result.surface.regions.size());
  for(size_t region_index=0;region_index<result.surface.regions.size();++region_index){
    auto& region=result.surface.regions[region_index];
    auto& row = region.metadata;
    if (!row.isMember("support_points")) continue;
    // Structural stair/run fitting has separate authority and is not approximated
    // with a floor fit. This stage implements only the reference floor branch.
    if (std::hypot(region.plane[0], region.plane[1]) >= .22) continue;
    if (row.get("p95_fit_residual_m", 0.).asDouble() < .05) continue;
    Cloud path;
    for (auto p : row["source_path_xyz"]) path.push_back(jsonPoint(p));
    if (path.size() < 5) continue;
    auto lo = path[0], hi = lo;
    for (auto p : path)
      for (int k = 0; k < 2; ++k) {
        lo[k] = std::min(lo[k], p[k]);
        hi[k] = std::max(hi[k], p[k]);
      }
    if (std::hypot(hi[0] - lo[0], hi[1] - lo[1]) < 1.4) continue;

    paths[region_index]=std::move(path);eligible.push_back(region_index);
  }
  size_t workers=1;
  const auto parallel_setting=std::getenv("TGS_PARALLEL_REFIT_EVIDENCE");
  if(parallel_setting&&std::string(parallel_setting)!="0")
    if(const auto* value=std::getenv("TGS_UPSTREAM_WORKERS"))workers=std::max(1,std::stoi(value));
  workers=std::min(workers,std::max(size_t(1),eligible.size()));
  // Lazy XY-index preparation happens on the caller thread, once, only if a
  // fit is eligible. Query methods subsequently read immutable storage.
  if(!eligible.empty()){
    if(prepared_enabled&&!prepared_raw){const auto began=std::chrono::steady_clock::now();
      if(prepared){const bool existed=prepared->hasXYIndex();prepared_raw=&prepared->xyIndex();index_builds=existed?0:1;}
      else {owned_raw.reset(new XYIndex(raw));prepared_raw=owned_raw.get();index_builds=1;}
      index_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();}

  }
  struct RefitPrepared {
    bool accepted=false;Point plane{};Geometry domain;Json::Value evidence;
    std::uint64_t fit_calls=0,candidate_rows=0;
  };
  std::vector<std::unique_ptr<RefitPrepared>> ready(eligible.size());
  std::vector<std::exception_ptr> errors(eligible.size());
  std::vector<std::string> original_wkb;std::vector<double> original_scale;
  if(workers>1){
    original_wkb.reserve(unchanged.size());original_scale.reserve(unchanged.size());
    for(const auto& region:unchanged){original_wkb.push_back(region.domain.wkb());original_scale.push_back(region.domain.precisionScale());}
  }
  std::mutex shared_mutex;
  auto prepare=[&](size_t position,const std::vector<Region>& local_unchanged){
    ready[position].reset(new RefitPrepared);auto& output=*ready[position];
    const size_t region_index=eligible[position];const auto& region=local_unchanged[region_index];
    const auto& path=paths[region_index];
    Point plane;
    Json::Value evidence;
    ++output.fit_calls;
    if (!fitFloor(raw, normals, path, region.plane, plane, evidence,prepared_raw,output.candidate_rows)) return;
    Json::Value observed;
    std::vector<size_t> candidates;
    if(shared){std::lock_guard<std::mutex> guard(shared_mutex);candidates=shared->rows(raw,normals,plane,.16);}
    auto domain = measuredDomain(raw, normals, plane, shared?candidates:ids, .16, .24, false, observed);
    std::vector<Geometry> selected;
    for (auto part : domain.parts(GEOS_POLYGON))
      if (part.area() > .02 && part.intersection(region.domain).area() > .01)
        selected.push_back(part);
    domain = Geometry::unite(selected).buffer(-.03, 16, GEOSBUF_JOIN_MITRE);
    if (domain.empty()) return;
    std::vector<Geometry> existing;
    for (const auto& old : local_unchanged)
      if (domain.intersects(old.domain))
        existing.push_back(domain.intersection(old.domain).heightCompatible(plane, old.plane, .20));
    double missing = domain.difference(Geometry::unite(existing)).area();
    if (missing < .5 || missing / domain.area() < .05) return;
    evidence["id"] = region.id;
    evidence["before_area_m2"] = region.domain.area();
    evidence["after_area_m2"] = domain.area();
    evidence["new_measured_area_m2"] = missing;
    evidence["observed"] = observed;

    output.accepted=true;output.plane=plane;output.domain=std::move(domain);output.evidence=std::move(evidence);
  };
  auto prepare_worker=[&](size_t worker){
    // Every GEOS object touched by a worker owns a private thread context.
    // Precision is copied explicitly because standard WKB omits its model.
    std::vector<Region> local_unchanged;
    if(workers>1){local_unchanged.reserve(unchanged.size());
      for(size_t i=0;i<unchanged.size();++i){Region region;region.id=unchanged[i].id;region.plane=unchanged[i].plane;
        region.domain=Geometry::wkbWithPrecisionScale(original_wkb[i],original_scale[i]);local_unchanged.push_back(std::move(region));}
    }
    for(size_t position=worker;position<eligible.size();position+=workers){
      try{prepare(position,workers>1?local_unchanged:unchanged);}catch(...){errors[position]=std::current_exception();}
    }
  };
  if(workers==1)prepare_worker(0);
  else{std::vector<std::future<void>> tasks;
    for(size_t worker=0;worker<workers;++worker)tasks.push_back(std::async(std::launch::async,prepare_worker,worker));
    for(auto& task:tasks)task.get();
  }
  // Workers have all finished before contexts migrate to the serial caller.
  // Accepted refits retain their exact original region ordering.
  for(size_t position=0;position<eligible.size();++position){
    if(errors[position])std::rethrow_exception(errors[position]);
    auto& output=*ready[position];fit_calls+=output.fit_calls;candidate_rows+=output.candidate_rows;
    if(!output.accepted)continue;
    auto& region=result.surface.regions[eligible[position]];auto& row=region.metadata;
    auto& evidence=output.evidence;auto& domain=output.domain;auto plane=output.plane;
    row["structural_observation_refit"] = evidence;
    region.plane = plane;
    region.domain = domain;
    region.motion = domain.buffer(1e-8);
    records.append(evidence);
  }
  result.surface.triangles.clear();
  result.surface.owners.clear();
  result.report["region_reports"] = Json::Value(Json::arrayValue);
  for (auto& r : result.surface.regions) {
    r.metadata["fitted_plane"] = pointJson(r.plane);
    r.metadata["final_footprint_wkt"] = r.domain.wkt();
    r.metadata["final_area_m2"] = r.domain.area();
    result.report["region_reports"].append(r.metadata);
if (!deferIntermediateMesh()) {
    for (auto face : r.domain.triangulate().parts(GEOS_POLYGON)) {
      auto p = face.coordinates();
      if (p.size() != 4) throw std::runtime_error("Nontriangular refitted face");
      Triangle tri;
      for (int k = 0; k < 3; ++k) {
        tri[k] = p[k];
        tri[k][2] = planeHeight(r.plane, p[k]);
      }
      result.surface.triangles.push_back(tri);
      result.surface.owners.push_back(r.id);
    }
    }
  }
  result.report["observed_floor_structural_refit"]["refits"] = records;
  result.report["observed_floor_structural_refit"]["scope"] = "reference_flat_floor_branch_only";
  result.report["regional_triangles"] = Json::UInt64(result.surface.triangles.size());
  auto& preparation=result.report["prepared_floor_refit"];
  preparation["preparation_workers"]=Json::UInt64(workers);
  preparation["eligible_regions"]=Json::UInt64(eligible.size());
  preparation["total_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-refit_started).count();
  preparation["enabled"]=prepared_enabled;preparation["fit_calls"]=Json::UInt64(fit_calls);
  preparation["candidate_rows"]=Json::UInt64(candidate_rows);preparation["original_dense_row_tests"]=Json::UInt64(fit_calls*raw.size());
  preparation["raw_xy_index_builds"]=Json::UInt64(index_builds);preparation["raw_xy_index_build_seconds"]=index_seconds;
  preparation["raw_xy_index_shared_from_source"]=prepared&&prepared_raw;
  preparation["global_measured_domain_cropped"]=false;preparation["final_acceptance_predicates_changed"]=false;
  return result;
}
RegionalReconstruction refitObservedFloorsPrepared(const Cloud& raw,const Cloud& normals,const RegionalReconstruction& input,PreparedObservationContext* prepared){return refitObservedFloorsEvidence(raw,normals,input,prepared,nullptr);}
RegionalReconstruction refitObservedFloors(const Cloud& raw,const Cloud& normals,const RegionalReconstruction& input){
  return refitObservedFloorsPrepared(raw,normals,input,nullptr);
}
}  // namespace tgs
