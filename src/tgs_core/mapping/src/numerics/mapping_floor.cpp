#include "manifold_domain.hpp"
#include <functional>
#include "shared_mapping_evidence.hpp"
#include "ordered_preparation.hpp"
#include "buffered_evidence.hpp"
#include "local_change_index.hpp"
#include "deferred_mesh.hpp"
// Port of measured_floor_discovery{,_v10}, indexed_floor_models and
// density_observed_domain. Admission uses observations, never external query/grid maps.
#include "mapping_internal.hpp"
#include "tgs/source_mapping.hpp"
#include "tgs/triangulation.hpp"
#include "spatial.hpp"
#include "surface_evidence.hpp"
#include "candidate_index.hpp"
#include "ordered_bounds_index.hpp"
#include "upstream_config.hpp"
#include "height_bounds.hpp"
#include "parallel_intersections.hpp"
#include <Eigen/Dense>
#include <algorithm>
#include <chrono>
#include <map>
#include <memory>
#include <iostream>
#include <future>
#include <atomic>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <set>

namespace tgs {
namespace {
struct Model {
  Point plane, seed;
  Cloud seeds;
};
bool overlap(const Geometry& a, const Geometry& b) {
  auto x = a.bounds(), y = b.bounds();
  return x[0] <= y[2] && y[0] <= x[2] && x[1] <= y[3] && y[1] <= x[3];
}
Geometry uniteRepresentedDomains(const std::vector<Geometry>& input, Json::Value& report) {
  // Coverage is an area. Boundary intersections can also contain isolated
  // points and lines, which cannot remove any floor area and make GEOS overlay
  // reject an otherwise valid fixed-precision polygonal union.
  std::vector<Geometry> parts;
  size_t mixed_inputs = 0;
  for (const auto& part : input) {
    if (part.type() != GEOS_POLYGON && part.type() != GEOS_MULTIPOLYGON) ++mixed_inputs;
    const auto polygons = part.parts(GEOS_POLYGON);
    parts.insert(parts.end(), polygons.begin(), polygons.end());
  }
  if (mixed_inputs) {
    report["zero_area_boundary_inputs_removed"] = Json::UInt64(mixed_inputs);
    report["coverage_uses_polygonal_area_only"] = true;
  }
  try {
    const auto united = Geometry::unite(parts);
    if (!united.valid()) throw std::runtime_error("Represented-floor union produced invalid coverage");
    return united;
  } catch (const std::runtime_error& error) {
    // Overlapping clipping results can carry almost coincident edge nodes.
    // Accept fixed-precision union only inside checked envelopes of the inputs.
    const double precision = 1e-9, envelope = 5e-9;
    std::vector<Geometry> outer_parts, inner_parts;
    double perimeter = 0;
    for (const auto& part : parts) {
      perimeter += part.length();
      outer_parts.push_back(part.buffer(envelope));
      inner_parts.push_back(part.buffer(-envelope));
    }
    auto repaired = Geometry::unite(parts, precision);
    const auto outer = Geometry::unite(outer_parts, precision);
    const auto inner = Geometry::unite(inner_parts, precision);
    const double outside = repaired.difference(outer, precision).area();
    const double missing = inner.difference(repaired, precision).area();
    const double uncertainty_area = std::max(0., outer.area() - inner.area());
    const double area_bound = 4 * envelope * perimeter +
                             4 * std::acos(-1.) * envelope * envelope * parts.size() + 1e-10;
    if (!repaired.valid() || outside > 1e-12 || missing > 1e-12 ||
        uncertainty_area > area_bound)
      throw std::runtime_error("Represented-floor union repair exceeds geometric error bounds");
    report["operation"] = "union_of_existing_height_compatible_floor_coverage";
    report["original_failure"] = error.what();
    report["precision_m"] = precision;
    report["envelope_error_bound_m"] = envelope;
    report["outside_outer_envelope_m2"] = outside;
    report["missing_inner_envelope_m2"] = missing;
    report["uncertainty_area_m2"] = uncertainty_area;
    report["area_error_bound_m2"] = area_bound;
    report["input_parts_wkt"] = Json::Value(Json::arrayValue);
    for (const auto& part : parts) report["input_parts_wkt"].append(part.wkt());
    report["repaired_union_wkt"] = repaired.wkt();
    return repaired;
  }
}
Geometry finiteDomain(const Cloud& raw, const Cloud& normals, Point plane,
                      const std::vector<size_t>& rows, bool density, Json::Value& report,
                      Json::Value& timing) {
  auto mark=std::chrono::steady_clock::now();
  auto tick=[&](const char* key) {
    const auto now=std::chrono::steady_clock::now();
    timing[key]=std::chrono::duration<double>(now-mark).count();mark=now;
  };
  StableXYRows unique;
  for (auto i : rows)
    if (std::abs(raw[i][2] - planeHeight(plane, raw[i])) <= .065 && std::abs(normals[i][2]) >= .8)
      unique.insert({raw[i][0], raw[i][1]});
  report["measured_points"] = Json::UInt64(unique.size());
  if (unique.size() < size_t(density ? 9 : 3)) return {};
  Cloud xy;
  for (auto p : unique) xy.push_back({p[0], p[1], 0});
  tick("unique_xy_seconds");
  auto faces = triangulateXY(xy);
  tick("qhull_seconds");
  std::vector<double> scale(xy.size());
  if (density) {
    XYIndex tree(xy);
    for (size_t i = 0; i < xy.size(); ++i) {
      auto ids = tree.nearest(xy[i], 9);
      auto q = xy[ids.back()];
      scale[i] = std::hypot(q[0] - xy[i][0], q[1] - xy[i][1]);
    }
  }
  tick("density_knn_seconds");
  std::vector<std::array<size_t,3>> kept_faces;
  for (auto face : faces) {
    bool good = true;
    for (int k = 0; k < 3; ++k) {
      auto a = face[k], b = face[(k + 1) % 3];
      double bound =
          density ? std::min(.65, std::max(.24, 1.6 * std::min(scale[a], scale[b]))) : .30;
      if (std::hypot(xy[a][0] - xy[b][0], xy[a][1] - xy[b][1]) > bound + 1e-9) good = false;
    }
    if (good) kept_faces.push_back(face);
  }
  report["triangles"] = Json::UInt64(kept_faces.size());
  report["density_scaled_observed_edges"] = density;
  report["maximum_observed_edge_m"] = density ? .65 : .30;
  tick("triangle_objects_seconds");
  const auto* union_mode=std::getenv("TGS_DELAUNAY_UNION");
  report["triangle_union_backend"]=(union_mode && std::string(union_mode)=="original")?"original_polygon_union":"indexed_delaunay_boundary_with_original_fallback";
  Geometry domain;
  const auto* boundary_mode = std::getenv("TGS_RESTORE_MANIFOLD_DOMAIN");
  std::string boundary_reason;
  if (boundary_mode && std::string(boundary_mode)=="1" &&
      direct_manifold::tryDomain(xy, kept_faces, domain, boundary_reason)) {
    report["triangle_union_backend"]="oriented_manifold_boundary";
  } else {
    domain=Geometry::uniteDelaunay(xy,kept_faces);
  }
  report["manifold_boundary_reason"]=boundary_reason;
  tick("triangle_union_seconds");
  return domain;
}
bool fitModel(const Cloud& q, Point seed, int minimum, double tolerance, double ratio,
              double max_slope, double min_singular, double seed_tolerance, Point& plane) {
  if (q.size() < size_t(minimum)) return false;
  Eigen::Vector2d origin = Eigen::Vector2d::Zero();
  for (auto p : q) origin += Eigen::Vector2d(p[0], p[1]);
  origin /= q.size();
  Eigen::MatrixXd a(q.size(), 3);
  Eigen::VectorXd z(q.size());
  for (size_t i = 0; i < q.size(); ++i) {
    a.row(i) << q[i][0] - origin[0], q[i][1] - origin[1], 1.;
    z[i] = q[i][2];
  }
  Eigen::JacobiSVD<Eigen::MatrixXd> svd(a, Eigen::ComputeThinU | Eigen::ComputeThinV);
  if (svd.singularValues().tail(1)[0] < min_singular) return false;
  Eigen::Vector3d fit = svd.solve(z);
  std::vector<int> keep;
  for (int pass = 0; pass < 3; ++pass) {
    keep.clear();
    for (int i = 0; i < a.rows(); ++i)
      if (std::abs(a.row(i).dot(fit) - z[i]) <= tolerance) keep.push_back(i);
    if (keep.size() < size_t(minimum)) break;
    Eigen::MatrixXd in(keep.size(), 3);
    Eigen::VectorXd target(keep.size());
    for (size_t i = 0; i < keep.size(); ++i) {
      in.row(i) = a.row(keep[i]);
      target[i] = z[keep[i]];
    }
    fit = in.jacobiSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(target);
  }
  if (keep.size() < size_t(minimum) || double(keep.size()) / q.size() < ratio ||
      fit.head<2>().norm() > max_slope)
    return false;
  fit[2] -= origin.dot(fit.head<2>());
  plane = {fit[0], fit[1], fit[2]};
  return std::abs(seed[2] - planeHeight(plane, seed)) <= seed_tolerance;
}
void appendRegion(RegionalReconstruction& output, Region r) {
  if (!deferIntermediateMesh()) {
  auto faces = r.domain.triangulate();
  for (auto face : faces.parts(GEOS_POLYGON)) {
    auto q = face.coordinates();
    if (q.size() != 4) throw std::runtime_error("Floor triangulation produced a non-triangle");
    Triangle t;
    for (int k = 0; k < 3; ++k) {
      t[k] = q[k];
      t[k][2] = planeHeight(r.plane, q[k]);
    }
    output.surface.triangles.push_back(t);
    output.surface.owners.push_back(r.id);
  }
  }
  output.report["region_reports"].append(r.metadata);
  output.surface.regions.push_back(std::move(r));
}
}  // namespace
static RegionalReconstruction discoverFloorsInto(const Cloud& raw, const Cloud& input_normals,
                                              const Cloud& prior, const Cloud& obstacles,
                                              RegionalReconstruction result,
                                              const Cloud& verified_ground, bool global_ground,
                                              int threads, SharedMappingEvidence* shared) {
  if (raw.size() != input_normals.size() || raw.empty() || prior.empty())
    throw std::invalid_argument("Floor discovery needs aligned observations and prior");
  auto started = std::chrono::steady_clock::now();
  const bool indexed=upstreamIndexEnabled();
  size_t workers=indexed?size_t(std::max(1,threads)):1;
  if(indexed)if(const auto configured=std::getenv("TGS_FLOOR_WORKERS")) {
    const std::string text=configured;size_t used=0;
    const auto requested=std::stoul(text,&used);
    if(used!=text.size() || requested<1 || requested>16)
      throw std::invalid_argument("TGS_FLOOR_WORKERS must be 1..16");
    workers=requested;
  }
  const auto arena_limit=std::max(size_t(2),workers);
  bool allocator_configured=false;
#if defined(__GLIBC__)
  if(indexed)allocator_configured=mallopt(M_ARENA_MAX,int(arena_limit))!=0;
#endif
  if(shared)shared->verify(raw);
  Cloud normals = input_normals;
  std::vector<unsigned char> seed_mask(raw.size(), false);
  const auto work_started=std::chrono::steady_clock::now();
  const bool parallel_points=std::getenv("TGS_PARALLEL_FLOOR_EVIDENCE")!=nullptr;
  const size_t point_workers=parallel_points?workers:1;
  auto pointRows=[&](size_t count,const std::function<void(size_t,size_t)>& action){
    if(point_workers==1||count<10000){for(size_t i=0;i<count;++i)action(i,0);return;}
    std::vector<std::future<void>> tasks;
    for(size_t w=0;w<point_workers;++w)tasks.push_back(std::async(std::launch::async,[&,w]{
      for(size_t i=count*w/point_workers;i<count*(w+1)/point_workers;++i)action(i,w);
    }));
    for(auto& task:tasks)task.get();
  };
  size_t refined = 0;
  if (global_ground && !verified_ground.empty()) {
    XYZIndex ground_tree(verified_ground);
    auto gn = estimateHybridNormals(verified_ground, .15, 32, threads);
    std::vector<size_t> counts(verified_ground.size());
    pointRows(counts.size(),[&](size_t i,size_t){
      counts[i] = indexed ? (ground_tree.radiusAtLeast(verified_ground[i], .15, 6) ? 6 : 0)
                          : ground_tree.radius(verified_ground[i], .15).size();
    });
    std::vector<size_t> refined_counts(point_workers,0);
    pointRows(raw.size(),[&](size_t i,size_t worker) {
      auto j = indexed ? ground_tree.nearestWithin(raw[i],1e-6) : ground_tree.nearest(raw[i], 1)[0];
      if(j==size_t(-1))return;
      seed_mask[i] = distance3(raw[i], verified_ground[j]) <= 1e-6;
      if (seed_mask[i] && counts[j] >= 6 && std::abs(gn[j][2]) >= .75) {
        normals[i] = gn[j];
        ++refined_counts[worker];
      }
    });
    for(auto n:refined_counts)refined+=n;
  }
  std::unique_ptr<SharedMappingEvidence> owned;
  if(!shared){owned.reset(new SharedMappingEvidence(raw,prior,obstacles));shared=owned.get();}
  const auto& xy_tree=shared->xy;
  std::map<std::array<long long, 3>, size_t> bins;
  std::vector<unsigned char> usable_rows(raw.size(),false);
  pointRows(raw.size(),[&](size_t i,size_t) {
    auto p = raw[i];
    Point query{p[0], p[1], p[2] * 10};
    bool usable = global_ground && seed_mask[i] && std::abs(normals[i][2]) >= .8;
    if(!indexed || (!usable && std::abs(normals[i][2]) >= .85)) {
      usable = usable || (std::abs(normals[i][2]) >= .85 && shared->nearPrior(i,indexed));
    }
    usable_rows[i]=usable;
  });
  // Original observation order selects exactly the same first seed in a bin.
  for(size_t i=0;i<raw.size();++i){const auto p=raw[i];
    if (usable_rows[i])
      bins.emplace(
          std::array<long long, 3>{(long long)std::floor(p[0] / .65),
                                   (long long)std::floor(p[1] / .65),
                                   (long long)std::floor(p[2] / (global_ground ? .06 : .20))},
          i);
  }
  const auto point_evidence_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-work_started).count();
  std::vector<Model> models;
  for (auto item : bins) {
    auto seed = raw[item.second];
    bool matched = false;
    for (auto& m : models)
      if (std::abs(seed[2] - planeHeight(m.plane, seed)) <= .045) {
        m.seeds.push_back(seed);
        matched = true;
        break;
      }
    if (matched) continue;
    for (double radius :
         global_ground ? std::vector<double>{.65, .95, .40} : std::vector<double>{.65}) {
      auto ids = xy_tree.radius(seed, radius);
      std::sort(ids.begin(), ids.end());
      Cloud q;
      for (auto i : ids)
        if ((radius >= .5 || seed_mask[i]) &&
            std::abs(raw[i][2] - seed[2]) <= (radius < .5 ? .045 : .18) &&
            std::abs(normals[i][2]) >= (global_ground ? .8 : .85))
          q.push_back(raw[i]);
      Point plane;
      if (fitModel(q, seed, radius < .5 ? 12 : 24, radius < .5 ? .025 : .06, radius < .5 ? .8 : .7,
                   radius < .5 ? .30 : .55, global_ground ? .08 : .15, global_ground ? .04 : .06,
                   plane)) {
        models.push_back({plane, seed, {seed}});
        break;
      }
    }
  }
  int next = 0;
  std::unique_ptr<AffineCandidateIndex> observed_index;
  const AffineCandidateIndex* obstacle_index=nullptr;
  std::vector<double> normal_lengths;
  LocalChangeIndex represented_index;
  if(indexed && !models.empty()) {
    std::vector<size_t> eligible;
    normal_lengths.resize(raw.size());
    for(size_t i=0;i<raw.size();++i)if(std::abs(normals[i][2])>=.8) {
      eligible.push_back(i);
      const auto n=normals[i];
      normal_lengths[i]=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
    }
    observed_index.reset(new AffineCandidateIndex(raw,std::move(eligible)));
    obstacle_index=&shared->obstaclesIndex();
    for(size_t i=0;i<result.surface.regions.size();++i)
      represented_index.insert(i,result.surface.regions[i].domain);
  }
  for (auto& r : result.surface.regions) next = std::max(next, r.id + 1);
  Json::Value records(Json::arrayValue);
  Json::Value model_times(Json::arrayValue);
  Json::Value numeric_unions(Json::arrayValue);
  size_t raw_candidates=0, obstacle_candidates=0, region_candidates=0,height_rejected=0;
  size_t parallel_overlay_batches=0,overlay_jobs=0;
  size_t initial = result.surface.triangles.size();
  struct Prepared {
    Geometry domain;
    Json::Value evidence,timing;
    size_t observations=0,obstacle_count=0;
  };
  auto prepare=[&](const Model& model) {
    Prepared prepared;
    const auto model_started=std::chrono::steady_clock::now();
    auto since=[](std::chrono::steady_clock::time_point t) {
      return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
    };
    auto plane = model.plane;
    double length = std::sqrt(plane[0] * plane[0] + plane[1] * plane[1] + 1);
    std::vector<size_t> take;
    std::vector<size_t> candidates;
    if(indexed)candidates=observed_index->candidates({plane,-.065,.065});
    const size_t observations=indexed?candidates.size():raw.size();
    prepared.observations=observations;
    for (size_t j = 0; j < observations; ++j) {
      const size_t i=indexed?candidates[j]:j;
      auto n = normals[i];
      double nl = indexed?normal_lengths[i]:std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      if (std::abs(raw[i][2] - planeHeight(plane, raw[i])) <= .065 && std::abs(n[2]) >= .8 &&
          std::abs(-n[0] * plane[0] - n[1] * plane[1] + n[2]) / std::max(nl * length, 1e-12) >= .94)
        take.push_back(i);
    }
    if (take.size() < 24) return prepared;
    Json::Value model_time;
    model_time["selected_rows"]=Json::UInt64(take.size());
    model_time["candidate_rows"]=Json::UInt64(observations);
    model_time["selection_seconds"]=since(model_started);
    const auto domain_started=std::chrono::steady_clock::now();
    auto& evidence=prepared.evidence;
    auto domain = finiteDomain(raw, normals, plane, take, global_ground, evidence,model_time);
    model_time["domain_seconds"]=since(domain_started);
    prepared.timing=model_time;
    if (domain.empty()) return prepared;
    const auto seed_started=std::chrono::steady_clock::now();
    std::unique_ptr<XYIndex> seed_index;
    std::vector<std::unique_ptr<Geometry>> seed_points;
    if(indexed) {
      seed_index.reset(new XYIndex(model.seeds));
      seed_points.resize(model.seeds.size());
    }
    size_t seed_checks=0,seed_opportunities=0;
    std::vector<Geometry> parts;
    for (auto p : domain.parts(GEOS_POLYGON)) {
      if (p.area() < .08) continue;
      bool near = false;
      seed_opportunities+=model.seeds.size();
      std::vector<size_t> seed_ids;
      if(indexed) {
        const auto b=p.bounds();
        // A point at distance <= .15 must lie in this expanded bbox. Keep a
        // conservative floating-point margin and the original seed order.
        const double pad=.15+64*DBL_EPSILON*(1+std::abs(b[0])+std::abs(b[1])+std::abs(b[2])+std::abs(b[3]));
        seed_ids=seed_index->box({b[0]-pad,b[1]-pad,0},{b[2]+pad,b[3]+pad,0});
        std::sort(seed_ids.begin(),seed_ids.end());
      }
      const size_t count=indexed?seed_ids.size():model.seeds.size();
      for(size_t k=0;k<count;++k) {
        const auto id=indexed?seed_ids[k]:k;
        ++seed_checks;
        if(indexed && !seed_points[id])seed_points[id].reset(new Geometry(Geometry::point(model.seeds[id])));
        const auto point=indexed?*seed_points[id]:Geometry::point(model.seeds[id]);
        if (p.distance(point) <= .15) {
          near = true;
          break;
        }
      }
      if (near) parts.push_back(p);
    }
    domain = Geometry::unite(parts);
    prepared.timing["seed_checks"]=Json::UInt64(seed_checks);
    prepared.timing["seed_opportunities"]=Json::UInt64(seed_opportunities);
    prepared.timing["seed_retention_seconds"]=since(seed_started);
    if (domain.empty()) return prepared;
    const auto obstacle_started=std::chrono::steady_clock::now();
    BufferedEvidence buffered(domain,.09,16);
    auto bounds = buffered.bounds();
    std::set<std::array<long long, 2>> blocked;
    if(indexed)candidates=obstacle_index->candidates({plane,.24,.65,bounds});
    const size_t obstacle_count=indexed?candidates.size():obstacles.size();
    prepared.obstacle_count=obstacle_count;
    for (size_t j=0;j<obstacle_count;++j) {
      const auto p=obstacles[indexed?candidates[j]:j];
      double dz = p[2] - planeHeight(plane, p);
      if (dz >= .24 && dz <= .65 && p[0] >= bounds[0] && p[0] <= bounds[2] && p[1] >= bounds[1] &&
          p[1] <= bounds[3] && buffered.coversXY(p))
        blocked.insert({(long long)std::floor(p[0] / .06), (long long)std::floor(p[1] / .06)});
    }
    std::vector<Geometry> veto;
    for (auto cell : blocked)
      veto.push_back(
          Geometry::point({cell[0] * .06 + .03, cell[1] * .06 + .03, 0}).buffer(.085, 2));
    if (!veto.empty()) domain = domain.difference(Geometry::unite(veto));
    prepared.timing["obstacle_veto_seconds"]=since(obstacle_started);
    prepared.timing["prepare_seconds"]=since(model_started);
    if (domain.empty()) return prepared;
    prepared.domain=std::move(domain);
    return prepared;
  };
  const auto* stream_setting=std::getenv("TGS_FLOOR_STREAM_PREPARE");
  const bool streaming=stream_setting&&std::string(stream_setting)=="1"&&workers>1;
  auto consume=[&](const Model& model,Prepared prepared) {
    raw_candidates+=prepared.observations;
    obstacle_candidates+=prepared.obstacle_count;
    if(!prepared.timing.isNull()) {
      model_times.append(prepared.timing);
      if(std::getenv("TGS_UPSTREAM_TRACE"))std::cerr<<"TGS_FLOOR_MODEL "<<(global_ground?"global":"local")
        <<' '<<model_times.size()<<'/'<<models.size()<<" rows="<<prepared.timing["selected_rows"].asUInt64()
        <<" candidates="<<prepared.observations<<" select="<<prepared.timing["selection_seconds"].asDouble()
        <<" domain="<<prepared.timing["domain_seconds"].asDouble()
        <<" seed="<<prepared.timing["seed_retention_seconds"].asDouble()
        <<" seed_checks="<<prepared.timing["seed_checks"].asUInt64()<<'\n';
    }
    auto domain=std::move(prepared.domain);
    if(domain.empty())return;
    const auto plane=model.plane;
    auto& evidence=prepared.evidence;
    std::vector<Geometry> parts;
    std::vector<size_t> candidates;
    std::vector<Geometry> represented;
    std::vector<HeightClipInput> clip_inputs;
    if(indexed)candidates=represented_index.query(domain);

    if(indexed&&std::getenv("TGS_AUDIT_LOCAL_DEPENDENCIES")){
      for(auto id:represented_index.original(domain))if(!std::binary_search(candidates.begin(),candidates.end(),id))
        if(domain.intersects(result.surface.regions[id].domain))throw std::logic_error("Local floor dependency excluded an intersecting region");
    }
    const size_t represented_count=indexed?candidates.size():result.surface.regions.size();
    region_candidates+=represented_count;
    for (size_t j=0;j<represented_count;++j) {
      const auto& r=result.surface.regions[indexed?candidates[j]:j];
      if (overlap(domain, r.domain) && domain.intersects(r.domain)) {
        if(indexed && definitelyHeightSeparated(domain.bounds(),r.domain.bounds(),plane,r.plane,.10)) {
          // Preserve the original empty operand, its vector position and the
          // subsequent difference call, even when every neighbour is rejected.
          ++height_rejected;clip_inputs.push_back({r.domain,r.plane,true});
        }else clip_inputs.push_back({r.domain,r.plane,false});
      }
    }
    size_t jobs=0;for(const auto& input:clip_inputs)if(!input.empty)++jobs;
    overlay_jobs+=jobs;
    bool used_parallel=false;
    represented=intersectHeightOrdered(domain,plane,clip_inputs,indexed&&!streaming?workers:1,.10,&used_parallel);
    if(used_parallel)++parallel_overlay_batches;
    if (!represented.empty()) {
      Json::Value repair;
      Geometry covered;
      try {covered=Geometry::unite(represented);}
      catch(const std::runtime_error& error) {
        covered=uniteRepresentedDomains(represented,repair);
        repair["original_mixed_union_failure"]=error.what();
      }
      if(!repair.isNull()) {
        repair["seed_xyz"]=pointJson(model.seed);
        repair["fitted_plane"]=pointJson(plane);
        numeric_unions.append(repair);
      }
      domain=domain.difference(covered);
    }
    parts.clear();
    for (auto p : domain.parts(GEOS_POLYGON))
      if (p.area() >= .04) parts.push_back(p);
    domain = Geometry::unite(parts);
    if (domain.empty() || domain.area() < .08) return;
    Region r;
    r.id = next++;
    r.plane = plane;
    r.domain = domain;
    r.motion = domain.buffer(1e-8);
    r.metadata["id"] = r.id;
    r.metadata["fitted_plane"] = pointJson(plane);
    r.metadata["final_footprint_wkt"] = domain.wkt();
    r.metadata["final_area_m2"] = domain.area();
    r.metadata["measured_floor_discovery"] = true;
    r.metadata["seed_xyz"] = pointJson(model.seed);
    r.metadata["observation_evidence"] = evidence;
    Json::Value row;
    row["id"] = r.id;
    row["area_m2"] = domain.area();
    row["seed_xyz"] = pointJson(model.seed);
    records.append(row);
    appendRegion(result, std::move(r));
    if(indexed)represented_index.insert(result.surface.regions.size()-1,result.surface.regions.back().domain);
  };
  auto consume_timed=[&](const Model& model,Prepared prepared) {
    const auto began=std::chrono::steady_clock::now();
    const bool recorded=!prepared.timing.isNull();
    consume(model,std::move(prepared));
    if(recorded)model_times[model_times.size()-1]["consume_seconds"]=
        std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();
  };
  // Only independent candidate construction is concurrent. Every worker owns
  // its GEOS context. Join the entire batch before transferring any geometry to
  // the serial owner/priority pass, so no GEOS context is used concurrently.
  // Batches bound live temporary memory; they never limit observations/models.
  const size_t batch_size=workers*(indexed && workers>1?4:1);
  if(streaming) {
    // Worker geometries never cross a live GEOS context. Transfer exact WKB
    // and precision, then recreate on the single ordered commit thread.
    struct Transfer {
      std::string wkb;double precision=0;
      Json::Value evidence,timing;
      size_t observations=0,obstacle_count=0;
    };
    orderedPrepare<Transfer>(models.size(),workers-1,workers*2,
      [&](size_t row){
        auto p=prepare(models[row]);
        Transfer transfer;
        if(!p.domain.empty()){transfer.wkb=p.domain.wkb();transfer.precision=p.domain.precisionScale();}
        transfer.evidence=std::move(p.evidence);transfer.timing=std::move(p.timing);
        transfer.observations=p.observations;transfer.obstacle_count=p.obstacle_count;
        return transfer; // All GEOS objects, including empties, die on this worker.
      },[&](size_t row,Transfer transfer){
        Prepared p;
        if(!transfer.wkb.empty())p.domain=Geometry::wkbWithPrecisionScale(transfer.wkb,transfer.precision);
        p.evidence=std::move(transfer.evidence);p.timing=std::move(transfer.timing);
        p.observations=transfer.observations;p.obstacle_count=transfer.obstacle_count;
        consume_timed(models[row],std::move(p));
      });
  } else for(size_t first=0;first<models.size();first+=batch_size) {
    const auto count=std::min(batch_size,models.size()-first);
    if(count==1) {consume_timed(models[first],prepare(models[first]));continue;}
    // Null slots have no GEOS context. Each worker creates its own objects;
    // join ALL workers before consuming or destroying any returned geometry.
    std::vector<std::unique_ptr<Prepared>> ready(count);
    std::atomic<size_t> cursor{0};
    std::vector<std::future<void>> futures;
    for(size_t k=0;k<std::min(workers,count);++k)futures.push_back(std::async(std::launch::async,
        [&,first,count] {
          for(size_t row=cursor.fetch_add(1);row<count;row=cursor.fetch_add(1))
            ready[row].reset(new Prepared(prepare(models[first+row])));
        }));
    for(auto& future:futures)future.get();
    for(size_t k=0;k<count;++k)consume_timed(models[first+k],std::move(*ready[k]));
  }
  auto& report =
      result
          .report[global_ground ? "measured_global_ground_discovery" : "measured_floor_discovery"];
  report["models"] = Json::UInt64(models.size());
  report["added_regions"] = records.size();
  report["added_faces"] = Json::UInt64(result.surface.triangles.size() - initial);
  report["regions"] = records;
  report["ground_local_normals_refined"] = Json::UInt64(refined);
  report["global_dedicated_ground_seeds"] = global_ground;
  report["queries_used"] = false;
#if defined(__GLIBC__)
  // Return free worker pages before later mapping stages, without changing
  // any live geometry or limiting model/input counts.
  if(indexed)malloc_trim(0);
#endif
  report["seconds"] =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  auto& performance=result.report["upstream_performance"][global_ground?"global_floor":"floor"];
  performance["mode"]=indexed?"indexed":"reference";
  performance["raw_candidates"]=Json::UInt64(raw_candidates);
  performance["obstacle_candidates"]=Json::UInt64(obstacle_candidates);
  performance["region_candidates"]=Json::UInt64(region_candidates);
  performance["height_rejected_pairs"]=Json::UInt64(height_rejected);
  performance["parallel_overlay_batches"]=Json::UInt64(parallel_overlay_batches);
  performance["overlay_jobs"]=Json::UInt64(overlay_jobs);
  performance["local_dependency_components"]=Json::UInt64(represented_index.components());
  performance["models"]=model_times;
  performance["numeric_represented_union_repairs"]=numeric_unions;
  performance["point_evidence_seconds"]=point_evidence_seconds;
  performance["point_evidence_workers"]=Json::UInt64(point_workers);
  if(std::getenv("TGS_FLOOR_PROFILE")){
    Json::Value profile;profile["global"]=global_ground;profile["point_evidence_seconds"]=point_evidence_seconds;
    profile["total_seconds"]=report["seconds"];profile["model_count"]=Json::UInt64(models.size());
    for(const auto& row:model_times)for(const auto& key:row.getMemberNames())if(key.size()>8&&key.substr(key.size()-8)=="_seconds")
      profile["model_worker_seconds"][key]=profile["model_worker_seconds"][key].asDouble()+row[key].asDouble();
    Json::StreamWriterBuilder writer;writer["indentation"]="";std::cerr<<"FLOOR_PROFILE "<<Json::writeString(writer,profile)<<'\n';
  }
  performance["workers"]=Json::UInt64(workers);
  performance["batch_size"]=Json::UInt64(batch_size);
  performance["allocator_arena_limit"]=Json::UInt64(arena_limit);
  performance["allocator_configured"]=allocator_configured;
  result.report["fitted_regions"] = Json::UInt64(result.surface.regions.size());
  result.report["regional_triangles"] = Json::UInt64(result.surface.triangles.size());
  return result;
}
RegionalReconstruction discoverMeasuredFloors(const Cloud& raw,const Cloud& normals,
 const Cloud& prior,const Cloud& obstacles,const RegionalReconstruction& source,
 const Cloud& ground,bool global,int threads) {
 return discoverFloorsInto(raw,normals,prior,obstacles,source,ground,global,threads,nullptr);
}
RegionalReconstruction discoverMeasuredFloorEvidence(const Cloud& raw,const Cloud& normals,
 const Cloud& prior,const Cloud& obstacles,RegionalReconstruction source,
 const Cloud& ground,bool global,int threads,SharedMappingEvidence& shared) {
 using Clock=std::chrono::steady_clock;
 auto start=Clock::now();
 auto result=discoverFloorsInto(raw,normals,prior,obstacles,std::move(source),{},false,threads,&shared);
 const double local_seconds=std::chrono::duration<double>(Clock::now()-start).count();
 const size_t local_regions=result.surface.regions.size();
 start=Clock::now();
 if(global)result=discoverFloorsInto(raw,normals,prior,obstacles,std::move(result),ground,true,threads,&shared);
 auto& report=result.report["unified_floor_execution"];
 report["local_seconds"]=local_seconds;
 report["global_seconds"]=global?std::chrono::duration<double>(Clock::now()-start).count():0;
 report["local_regions"]=Json::UInt64(local_regions);
 report["ordered_policy_groups"]=global?2:1;
 report["shared_evidence"]=shared.diagnostics();
 return result;
}
}  // namespace tgs
