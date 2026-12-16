#include "global_internal.hpp"
#include "candidate_index.hpp"
#include "upstream_config.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tuple>
#include <iostream>

namespace tgs {
Json::Value GlobalPlanner::binaryDisplay(SurfaceMap map, GlobalParameters parameters) {
  Impl view(std::move(map),parameters,false);
  GeometryOverlayCache overlay_cache;
  size_t validated_collections=0;
  const bool validate_collections=std::getenv("TGS_VALIDATE_COLLECTION_INTERSECTIONS")!=nullptr;
  const bool prepared_overlay=upstreamIndexEnabled() && !std::getenv("TGS_DISABLE_PREPARED_OVERLAY");
  auto intersect=[&](const Geometry& left,const Geometry& right) {
    if(!prepared_overlay)return left.intersection(right);
    const auto result=overlay_cache.intersection(left,right);
    if(validate_collections && GeometryOverlayCache::requiresCollection(left,right)) {
      const auto original=left.intersection(right);
      if(original.wkb()!=result.wkb())throw std::runtime_error("Prepared collection overlay changed exact WKB");
      ++validated_collections;
      std::cerr<<"COLLECTION_OVERLAY_EXACT_PASS "<<validated_collections<<'\n';
      if(const auto limit=std::getenv("TGS_STOP_AFTER_COLLECTION_CHECKS"))
        if(validated_collections>=std::stoul(limit))throw std::runtime_error("COLLECTION_DIAGNOSTIC_COMPLETE_NOT_A_MAP");
    }
    return result;
  };
  Json::Value out;
  out["traversable_positions"]=Json::Value(Json::arrayValue);
  out["blocked_positions"]=Json::Value(Json::arrayValue);
  auto append=[&](const Geometry& domain,Point plane,const char* key) {
    if(domain.empty())return;
    Geometry mesh;
    try {mesh=domain.triangulate();}
    catch(const std::runtime_error&) {
        auto fixed=domain.buffer(-2e-7).precision(1e-7);
        if(domain.difference(fixed).area()+fixed.difference(domain).area()>
           std::max(1e-7,domain.area()*1e-7+domain.length()*3e-7))throw;
      mesh=fixed.triangulate();
    }
    for(const auto& tri:mesh.parts(GEOS_POLYGON)) {
      auto p=tri.coordinates();
      if(p.size()!=4)throw std::runtime_error("Display triangulation failed");
      for(int i=0;i<3;++i) {
        out[key].append(p[i][0]);out[key].append(p[i][1]);out[key].append(planeHeight(plane,p[i]));
      }
    }
  };
  // Conservative display-only quantization; green never intrudes into a planner
  // obstacle disk. This does not change any planning threshold or source cloud.
  const double cell=.02,radius=(parameters.radius+parameters.obstacle_margin+cell/std::sqrt(2.))/std::cos(M_PI/32);
  std::map<int,Geometry> obstacle_domains;
  const bool indexed=upstreamIndexEnabled();
  using Cell=std::pair<long long,long long>;
  std::map<std::vector<Cell>,Geometry> domain_cache;
  std::map<Cell,Geometry> disk_cache;
  // Budgets bound retained acceleration data only. A miss recomputes the
  // complete original geometry; no field, observation or output is truncated.
  const size_t cache_cells=32768;
  size_t retained_cells=0,domain_hits=0,disk_hits=0;
  for(const auto& field:view.fields) {
    std::set<std::pair<long long,long long>> cells;
    for(auto q:field.second.points)cells.emplace(std::floor(q[0]/cell),std::floor(q[1]/cell));
    const std::vector<Cell> key(cells.begin(),cells.end());
    const auto cached=domain_cache.find(key);
    if(indexed && cached!=domain_cache.end()) {
      obstacle_domains.emplace(field.first,cached->second);++domain_hits;continue;
    }
    std::vector<Geometry> disks;
    for(auto c:cells) {
      const auto existing=disk_cache.find(c);
      if(indexed && existing!=disk_cache.end()) {disks.push_back(existing->second);++disk_hits;}
      else {
        auto disk=Geometry::point({(c.first+.5)*cell,(c.second+.5)*cell,0}).buffer(radius,8);
        disks.push_back(disk);
        if(indexed && disk_cache.size()<cache_cells)disk_cache.emplace(c,disk);
      }
    }
    auto domain=Geometry::unite(disks);
    obstacle_domains.emplace(field.first,domain);
    if(indexed && key.size()<=cache_cells-retained_cells) {
      domain_cache.emplace(key,domain);retained_cells+=key.size();
    }
  }
  std::vector<const Region*> order;
  for(const auto& r:view.map.regions)order.push_back(&r);
  auto priority=[](const Region& r){
    auto kind=r.metadata["surface_authority"].asString();
    return kind=="recorded_walk_strip"?0:r.metadata.get("recorded_walk_authority",false).asBool()?1:kind=="observed_lateral_band"?3:2;
  };
  std::stable_sort(order.begin(),order.end(),[&](const Region* a,const Region* b){return std::make_pair(priority(*a),a->id)<std::make_pair(priority(*b),b->id);});
  std::vector<std::pair<Geometry,Point>> displayed;
  Impl::MotionIndex displayed_index;
  for(const auto* item:order) {
    // Overlay at sub-micrometre display precision removes zero-width rings
    // left by repeated clipping. CDT can otherwise fill those collapsed rings.
    // Planning domains and their connections keep their original coordinates.
    const auto& r=*item;auto domain=r.domain.precision(1e-9);std::vector<Geometry> duplicates;
    if (domain.empty()) continue;
    auto a = domain.bounds();
    Impl::IndexBox query(Impl::IndexPoint(a[0], a[1]), Impl::IndexPoint(a[2], a[3]));
    std::vector<size_t> previous_indices;
    for (auto entry = displayed_index.qbegin(boost::geometry::index::intersects(query));
         entry != displayed_index.qend(); ++entry)
      previous_indices.push_back(entry->second);
    std::sort(previous_indices.begin(), previous_indices.end());
    for(auto index:previous_indices) {
      const auto& previous = displayed[index];
      auto b=previous.first.bounds();
      if(a[0]>b[2]||b[0]>a[2]||a[1]>b[3]||b[1]>a[3])continue;
      if(domain.intersects(previous.first))duplicates.push_back(intersect(domain,previous.first).heightCompatible(r.plane,previous.second,.35));
    }
    if(!duplicates.empty())domain=domain.difference(Geometry::unite(duplicates)).precision(1e-9);
    if(domain.empty()||domain.area()<1e-10)continue;
    const auto displayed_bounds = domain.bounds();
    displayed_index.insert({Impl::IndexBox(Impl::IndexPoint(displayed_bounds[0], displayed_bounds[1]),
                                          Impl::IndexPoint(displayed_bounds[2], displayed_bounds[3])),
                            displayed.size()});
    displayed.emplace_back(domain,r.plane);
    // poseClear checks EVERY height-compatible chart covering this point.
    // Display priority must not hide another chart's protected obstacle.
    std::vector<Geometry> masks;
    for(auto index:view.candidates({displayed_bounds[0],displayed_bounds[1],0},
                                   {displayed_bounds[2],displayed_bounds[3],0})) {
      const auto& other=view.map.regions[index];
      auto field=obstacle_domains.find(other.id);
      if(field==obstacle_domains.end() || !domain.intersects(other.motion))continue;
      auto common=intersect(domain,other.motion).heightCompatible(r.plane,other.plane,parameters.surface_tolerance+1e-8);
      if(!common.empty())masks.push_back(intersect(common,field->second));
    }
    auto blocked=Geometry::unite(masks);
    auto free=blocked.empty()?domain:domain.difference(blocked);
    append(free,r.plane,"traversable_positions");append(blocked,r.plane,"blocked_positions");
  }
  out["classification"]["classes"]["traversable"]="admitted surface support with planner obstacle clearance";
  out["classification"]["classes"]["blocked"]="observed obstacle clearance on an admitted surface";
  out["classification"]["robot_radius_m"]=parameters.radius;
  out["classification"]["obstacle_margin_m"]=parameters.obstacle_margin;
  out["classification"]["display_obstacle_cell_m"]=cell;
  out["classification"]["changes_planner_thresholds"]=false;
  out["classification"]["same_layer_display_overlap_removed"]=true;
  out["classification"]["display_precision_m"]=1e-9;
  out["classification"]["planning_chart_connections_preserved"]=true;
  out["classification"]["full_footprint_support_in_planner"]=parameters.full_footprint_support;
  out["classification"]["display_scope"]="Surface evidence and obstacle-clearance colors; full swept-footprint admission is evaluated by the planner";
  out["upstream_performance"]["display_domain_cache_hits"]=Json::UInt64(domain_hits);
  out["upstream_performance"]["display_disk_cache_hits"]=Json::UInt64(disk_hits);
  if(std::getenv("TGS_UPSTREAM_TRACE"))std::cerr<<"COLLECTION_CACHE preparations="<<overlay_cache.preparations()<<" hits="<<overlay_cache.hits()<<'\n';
  return out;
}
void GlobalPlanner::Impl::obstacles() {
  if (p.surface_only) return;
  for (auto q : map.raw)
    if (!finite(q)) throw std::invalid_argument("Finite obstacle observations required");
  XYIndex index(map.raw);
  const bool indexed=upstreamIndexEnabled();
  std::unique_ptr<AffineCandidateIndex> affine;
  if(indexed)affine.reset(new AffineCandidateIndex(map.raw));
  std::vector<bool> terrain(map.raw.size(), false);
  auto local = [&](const Region& r, double pad,double lower,double upper) {
    if (r.domain.empty()) return std::vector<size_t>{};
    auto b = r.domain.bounds();
    const Point centre{(b[0]+b[2])/2,(b[1]+b[3])/2,0};
    const double radius=std::hypot(b[2]-b[0],b[3]-b[1])/2+pad;
    if(!indexed)return index.radius(centre,radius);
    AffineCandidateIndex::Query query{r.plane,lower,upper};
    const double margin=64*DBL_EPSILON*(1+std::abs(centre[0])+std::abs(centre[1])+radius);
    if(std::isfinite(margin))query.xy={{centre[0]-radius-margin,centre[1]-radius-margin,
                                      centre[0]+radius+margin,centre[1]+radius+margin}};
    auto ids=affine->candidates(query);
    // Preserve the original closed-circle predicate as well as the plane band.
    // Both consumers store a Boolean mask or an ordered set, so row traversal
    // order has no effect on their output.
    ids.erase(std::remove_if(ids.begin(),ids.end(),[&](size_t i) {
      const auto q=map.raw[i];double squared=0;
      for(int k=0;k<2;++k)squared+=(centre[k]-q[k])*(centre[k]-q[k]);
      return squared>radius*radius;
    }),ids.end());
    return ids;
  };
  for (auto& r : map.regions)
    for (auto i : local(r, 0,-p.terrain_tolerance,p.terrain_tolerance))
      if (std::abs(map.raw[i][2] - planeHeight(r.plane, map.raw[i])) <= p.terrain_tolerance &&
          r.motion.covers(Geometry::point(map.raw[i])))
        terrain[i] = true;
  size_t terrain_count = std::count(terrain.begin(), terrain.end(), true);
  report["declared_terrain_returns"] = Json::UInt64(terrain_count);
  std::vector<Geometry> contact_domains;
  if (p.local_terrain_exclusion) {
    contact_domains.reserve(map.regions.size());
    for (const auto& region : map.regions)
      contact_domains.push_back(region.domain.buffer(p.contact_tolerance / 2 + 1e-9));
  }
  for (auto& r : map.regions) {
    std::vector<std::pair<Point, Geometry>> authorities;
    if (p.local_terrain_exclusion) {
      const auto neighbourhood = r.domain.buffer(p.contact_tolerance + 1e-9);
      const auto bounds = neighbourhood.bounds();
      const auto neighbours = candidates({bounds[0], bounds[1], 0}, {bounds[2], bounds[3], 0});
      for (auto id : neighbours) {
        const auto& other = map.regions[id];
        if (other.id == r.id || !neighbourhood.intersects(other.domain))
          continue;
        auto contact = contact_domains[by_id.at(r.id)]
                           .intersection(contact_domains[id])
                           .heightCompatible(r.plane, other.plane, p.contact_tolerance);
        if (contact.empty()) continue;
        auto box = contact.bounds();
        if (std::max(box[2] - box[0], box[3] - box[1]) <= 4 * p.contact_tolerance) continue;
        authorities.emplace_back(
            other.plane, contact.buffer(p.radius + p.obstacle_margin).intersection(other.motion));
      }
    }
    std::set<Point> observations;
    auto box = r.domain.bounds();
    double pad = p.radius + p.obstacle_margin;
    for (auto i : local(r, pad,p.obstacle_min_height,p.obstacle_max_height)) {
      auto q = map.raw[i];
      if (q[0] < box[0] - pad || q[0] > box[2] + pad || q[1] < box[1] - pad || q[1] > box[3] + pad)
        continue;
      double height = q[2] - planeHeight(r.plane, q);
      // Only points inside the body-height interval can enter observations.
      if (!(height >= p.obstacle_min_height && height <= p.obstacle_max_height)) continue;
      bool excluded = terrain[i];
      if (p.local_terrain_exclusion) {
        auto point = Geometry::point(q);
        excluded = std::abs(height) <= p.terrain_tolerance && r.motion.covers(point);
        for (auto& a : authorities) {
          if (excluded) break;
          excluded = std::abs(q[2] - planeHeight(a.first, q)) <= p.terrain_tolerance &&
                     a.second.covers(point);
        }
      }
      if (!excluded) observations.insert(q);
    }
    if (p.minimum_observations > 1 && !observations.empty()) {
      Cloud all(observations.begin(), observations.end());
      XYIndex tree(all);
      observations.clear();
      for (auto q : all) {
        if(indexed) {
          if(tree.radiusAtLeastWhere(q,p.observation_radius,size_t(p.minimum_observations),
               [&](size_t i){return distance3(q,all[i])<=p.observation_radius;}))observations.insert(q);
          continue;
        }
        int n = 0;
        for (auto i : tree.radius(q, p.observation_radius))
          if (distance3(q, all[i]) <= p.observation_radius) ++n;
        if (n >= p.minimum_observations) observations.insert(q);
      }
    }
    for (auto i : r.protected_obstacles) {
      if (i >= map.raw.size())
        throw std::invalid_argument("Protected obstacle outside original RAW");
      observations.insert(map.raw[i]);
    }
    auto& f = fields[r.id];
    std::set<std::pair<double, double>> seen;
    for (auto q : observations)
      if (seen.insert({q[0], q[1]}).second) f.points.push_back(q);
    report["obstacle_points_by_region"][std::to_string(r.id)] = Json::UInt64(f.points.size());
    if (f.points.empty())
      fields.erase(r.id);
    else
      f.index.reset(new XYIndex(f.points));
  }
}
bool GlobalPlanner::Impl::clearXY(const Point& a, const Point& b, int owner) const {
  auto it = fields.find(owner);
  if (it == fields.end()) return true;
  auto& field = it->second;
  double dx = b[0] - a[0], dy = b[1] - a[1], squared = dx * dx + dy * dy,
         r = p.radius + p.obstacle_margin;
  for (auto i : field.index->radius(interpolate3(a, b, .5), r + std::sqrt(squared) / 2 + 1e-9)) {
    auto q = field.points[i];
    double fraction =
        squared < 1e-20
            ? 0
            : std::max(0., std::min(1., ((q[0] - a[0]) * dx + (q[1] - a[1]) * dy) / squared));
    double x = q[0] - a[0] - fraction * dx, y = q[1] - a[1] - fraction * dy;
    if (x * x + y * y <= (r + 1e-9) * (r + 1e-9)) return false;
  }
  return true;
}
bool GlobalPlanner::Impl::poseClear(const Point& q, bool check_support) const {
  if (check_support && !footprintSupported(q, q, p.surface_tolerance)) return false;
  bool covered = false;
  auto point = Geometry::point(q);
  for (auto i : candidates(q, q)) {
    auto& r = map.regions[i];
    if (std::abs(q[2] - planeHeight(r.plane, q)) > p.surface_tolerance + 1e-8 ||
        !r.motion.covers(point))
      continue;
    covered = true;
    if (!clearXY(q, q, r.id)) return false;
  }
  return covered;
}
bool GlobalPlanner::Impl::clear(const Point& a, const Point& b) const {
  double dx = b[0] - a[0], dy = b[1] - a[1];
  if (std::hypot(dx, dy) < 1e-10) return poseClear(a) && poseClear(b);
  int axis = std::abs(dx) >= std::abs(dy) ? 0 : 1;
  Point plane{0, 0, 0};
  plane[axis] = (b[2] - a[2]) / (b[axis] - a[axis]);
  plane[2] = a[2] - plane[axis] * a[axis];
  auto line = Geometry::line({a, b});
  for (auto i : candidates(a, b)) {
    auto& r = map.regions[i];
    if (!fields.count(r.id) || !r.domain.intersects(line)) continue;
    if (singleRegion(a, b, r, p.surface_tolerance)) {
      if (!clearXY(a, b, r.id)) return false;
      continue;
    }
    auto covered =
        line.intersection(r.motion).heightCompatible(plane, r.plane, p.surface_tolerance);
    for (auto& part : covered.parts(GEOS_LINESTRING)) {
      auto points = part.coordinates();
      for (size_t j = 1; j < points.size(); ++j)
        if (!clearXY(points[j - 1], points[j], r.id)) return false;
    }
  }
  return true;
}
bool GlobalPlanner::Impl::topology(const Point& a, const Point& b, double tol) const {
  // A single actual chart covering the complete segment cannot switch branches.
  for (auto i : candidates(a, b))
    if (singleRegion(a, b, map.regions[i], tol)) return true;
  size_t count = std::min<size_t>(
      400, std::max<size_t>(3, std::ceil(std::hypot(b[0] - a[0], b[1] - a[1]) / .05) + 1));
  std::set<int> active;
  for (size_t k = 0; k < count; ++k) {
    auto q = interpolate3(a, b, double(k) / (count - 1));
    auto point = Geometry::point(q);
    std::set<int> next;
    for (auto i : candidates(q, q)) {
      auto& r = map.regions[i];
      if (std::abs(q[2] - planeHeight(r.plane, q)) > tol || !r.motion.covers(point)) continue;
      bool reachable = k == 0 || active.count(r.id);
      auto it = join_neighbors.find(r.id);
      if (it != join_neighbors.end())
        for (int id : it->second) reachable |= active.count(id) > 0;
      if (reachable) next.insert(r.id);
    }
    if (next.empty()) return false;
    active = std::move(next);
  }
  return true;
}
bool GlobalPlanner::Impl::continuousEndpoint(const Point& request, const Region& region,
                                             Point& result) const {
  double limit = p.endpoint_xy_tolerance;
  auto domain =
      region.motion
          .intersection(Geometry::box(request[0] - limit, request[1] - limit, request[0] + limit,
                                      request[1] + limit))
          .heightCompatible(region.plane, {0, 0, request[2]}, p.endpoint_height_tolerance);
  if (domain.empty()) return false;
  std::vector<Geometry> blocked;
  double radius = p.radius + p.obstacle_margin + 1e-9, cell = std::min(.002, radius / 8),
         outer = (radius + cell / std::sqrt(2.) + 1e-10) / std::cos(std::acos(-1.) / 64);
  const auto bounds = domain.bounds();
  for (auto region_index : candidates({bounds[0], bounds[1], 0}, {bounds[2], bounds[3], 0})) {
    const auto& r = map.regions[region_index];
    auto field = fields.find(r.id);
    if (field == fields.end() || !r.domain.intersects(domain)) continue;
    auto mask = domain.intersection(r.motion).heightCompatible(region.plane, r.plane,
                                                               p.surface_tolerance + 1e-8);
    if (mask.empty()) continue;
    auto b = mask.bounds();
    auto ids = field->second.index->radius(
        {(b[0] + b[2]) / 2, (b[1] + b[3]) / 2, 0},
        std::hypot(b[2] - b[0], b[3] - b[1]) / 2 + p.radius + p.obstacle_margin + 1e-8);
    std::set<std::pair<double, double>> cells;
    for (auto i : ids) {
      auto q = field->second.points[i];
      cells.insert({std::floor(q[0] / cell), std::floor(q[1] / cell)});
    }
    std::vector<Geometry> disks;
    for (auto c : cells)
      disks.push_back(
          Geometry::point({(c.first + .5) * cell, (c.second + .5) * cell, 0}).buffer(outer, 16));
    blocked.push_back(Geometry::unite(disks).intersection(mask));
  }
  auto free = domain.difference(Geometry::unite(blocked)).buffer(-1e-8);
  if (free.empty()) return false;
  result = free.nearest(request);
  result[2] = planeHeight(region.plane, result);
  return std::hypot(result[0] - request[0], result[1] - request[1]) <= limit + 1e-8 &&
         std::abs(result[2] - request[2]) <= p.endpoint_height_tolerance + 1e-8 &&
         poseClear(result);
}
Json::Value GlobalPlanner::Impl::bind(const Point& request, bool require_clear,
                                      GlobalDeadline deadline, const std::set<int>& excluded_regions) const {
  if (!finite(request)) throw std::invalid_argument("Finite endpoint required");
  struct Candidate {
    double xy, z;
    int owner;
    Point point;
  };
  std::vector<Candidate> options;
  Json::Value out;
  out["request_xyz"] = pointJson(request);
  auto append = [&](std::vector<Candidate>& values, Point q, int id) {
    double d = std::hypot(q[0] - request[0], q[1] - request[1]), h = std::abs(q[2] - request[2]);
    if (d <= p.endpoint_xy_tolerance + 1e-8 && h <= p.endpoint_height_tolerance + 1e-8)
      values.push_back({d, h, id, q});
  };
  auto order = [](const Candidate& a, const Candidate& b) {
    return std::tie(a.xy, a.z, a.owner) < std::tie(b.xy, b.z, b.owner);
  };
  const double tolerance = p.endpoint_xy_tolerance + 1e-8;
  for (auto region_index : candidates({request[0] - tolerance, request[1] - tolerance, 0},
                                       {request[0] + tolerance, request[1] + tolerance, 0})) {
    const auto& r = map.regions[region_index];
    if (expired(deadline)) {
      out["status"] = "SEARCH_BUDGET_EXCEEDED";
      return out;
    }
    if (excluded_regions.count(r.id) || r.motion.empty() ||
        !boxOverlaps(motion_bounds[region_index], request, request, tolerance))
      continue;
    auto q = r.motion.covers(Geometry::point(request)) ? request : r.motion.nearest(request);
    q[2] = planeHeight(r.plane, q);
    append(options, q, r.id);
  }
  if (options.empty()) {
    out["status"] = "ENDPOINT_SURFACE_ABSENT";
    return out;
  }
  std::stable_sort(options.begin(), options.end(), order);
  auto selected = options.front();
  bool fallback = false;
  if (require_clear && !poseClear(selected.point)) {
    std::vector<Candidate> alternatives;
    for (auto& c : options) {
      auto& r = map.regions[by_id.at(c.owner)];
      for (auto n : region_nodes.at(r.id)) append(alternatives, nodes[n], r.id);
      double spacing = std::max(.025, std::min(.10, (p.radius + p.obstacle_margin) / 4));
      double low = -p.endpoint_xy_tolerance, high = p.endpoint_xy_tolerance + spacing / 2;
      size_t count = std::max(0., std::ceil((high - low) / spacing));
      double step = (low + spacing) - low;
      for (size_t j = 0; j < count; ++j)
        for (size_t i = 0; i < count; ++i) {
          Point q{request[0] + low + i * step, request[1] + low + j * step, 0};
          q[2] = planeHeight(r.plane, q);
          if (r.motion.covers(Geometry::point(q)) && poseClear(q)) append(alternatives, q, r.id);
        }
      if (expired(deadline)) {
        out["status"] = "SEARCH_BUDGET_EXCEEDED";
        return out;
      }
    }
    std::stable_sort(alternatives.begin(), alternatives.end(), order);
    bool found = false;
    for (auto& a : alternatives)
      if (poseClear(a.point)) {
        selected = a;
        found = true;
        break;
      }
    if (!found) {
      alternatives.clear();
      std::set<int> ids;
      for (auto& c : options) ids.insert(c.owner);
      for (auto id : ids) {
        Point q;
        if (continuousEndpoint(request, map.regions[by_id.at(id)], q)) append(alternatives, q, id);
        if (expired(deadline)) {
          out["status"] = "SEARCH_BUDGET_EXCEEDED";
          return out;
        }
      }
      if (alternatives.empty()) {
        out["status"] = "ENDPOINT_OBSTACLE_BLOCKED";
        out["surface_xyz"] = pointJson(selected.point);
        return out;
      }
      std::stable_sort(alternatives.begin(), alternatives.end(), order);
      selected = alternatives.front();
      fallback = true;
    }
  }
  out["status"] = "BOUND";
  out["xyz"] = pointJson(selected.point);
  out["xy_offset_m"] = selected.xy;
  out["height_offset_m"] = selected.z;
  out["region_id"] = selected.owner;
  out["XYZ_changed"] = distance3(selected.point, request) > 1e-8;
  if (fallback) out["continuous_geometry_fallback"] = true;
  return out;
}
}  // namespace tgs
