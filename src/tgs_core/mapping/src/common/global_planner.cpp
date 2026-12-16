#include "global_internal.hpp"
#include <algorithm>
#include <cmath>
#include <queue>
#include <stdexcept>

extern "C" int tgs_attached_search_i64(std::int64_t n, const std::int64_t* offsets,
                                       const std::int64_t* indices, const double* weights,
                                       const std::int64_t* link_offsets,
                                       const std::int64_t* link_indices, const double* link_weights,
                                       const double* heuristic, std::int64_t source,
                                       std::int64_t target, double seconds, std::int64_t* parent,
                                       double* cost, std::uint64_t* expanded);
namespace tgs {
void GlobalParameters::validate() const {
  for (double v :
       {radius, obstacle_margin, obstacle_min_height, obstacle_max_height, surface_tolerance,
        contact_tolerance, endpoint_xy_tolerance, endpoint_height_tolerance,
        goal_surface_retry_height, terrain_tolerance, observation_radius, sample_spacing,
        portal_spacing, overlap_spacing, boundary_scale, boundary_weight})
    if (!std::isfinite(v) || v < 0)
      throw std::invalid_argument("Global parameters must be finite and nonnegative");
  if (obstacle_max_height <= obstacle_min_height || surface_tolerance <= 0 ||
      contact_tolerance <= 0 || sample_spacing <= 0 || portal_spacing <= 0 ||
      overlap_spacing <= 0 || boundary_scale <= 0 || minimum_observations < 1 || neighbors < 1)
    throw std::invalid_argument("Invalid global parameter range");
}
GlobalParameters GlobalParameters::fromJson(const Json::Value& v) {
  GlobalParameters p;
  if (v.isNull()) return p;
  if (!v.isObject()) throw std::invalid_argument("Global parameters must be an object");
  std::set<std::string> known;
#define NUMBER(KEY, FIELD)                                                            \
  known.insert(KEY);                                                                  \
  if (v.isMember(KEY)) {                                                              \
    if (!v[KEY].isNumeric()) throw std::invalid_argument("Numeric " KEY " required"); \
    p.FIELD = v[KEY].asDouble();                                                      \
  }
#define INTEGER(KEY, FIELD)                                                       \
  known.insert(KEY);                                                              \
  if (v.isMember(KEY)) {                                                          \
    if (!v[KEY].isInt()) throw std::invalid_argument("Integer " KEY " required"); \
    p.FIELD = v[KEY].asInt();                                                     \
  }
#define BOOLEAN(KEY, FIELD)                                                        \
  known.insert(KEY);                                                               \
  if (v.isMember(KEY)) {                                                           \
    if (!v[KEY].isBool()) throw std::invalid_argument("Boolean " KEY " required"); \
    p.FIELD = v[KEY].asBool();                                                     \
  }
  NUMBER("radius_m", radius);
  NUMBER("obstacle_margin_m", obstacle_margin);
  NUMBER("obstacle_min_height_m", obstacle_min_height);
  NUMBER("obstacle_max_height_m", obstacle_max_height);
  NUMBER("surface_tolerance_m", surface_tolerance);
  NUMBER("surface_contact_tolerance_m", contact_tolerance);
  NUMBER("endpoint_xy_tolerance_m", endpoint_xy_tolerance);
  NUMBER("endpoint_height_tolerance_m", endpoint_height_tolerance);
  NUMBER("goal_surface_retry_height_m", goal_surface_retry_height);
  NUMBER("terrain_observation_tolerance_m", terrain_tolerance);
  NUMBER("obstacle_observation_radius_m", observation_radius);
  INTEGER("obstacle_minimum_observations", minimum_observations);
  BOOLEAN("local_terrain_exclusion", local_terrain_exclusion);
  BOOLEAN("full_footprint_support", full_footprint_support);
  BOOLEAN("lazy_edge_costs", lazy_edge_costs);
  BOOLEAN("surface_only", surface_only);
  BOOLEAN("surface_topology_gate", topology_gate);
  NUMBER("sample_spacing_m", sample_spacing);
  NUMBER("portal_spacing_m", portal_spacing);
  NUMBER("overlap_spacing_m", overlap_spacing);
  INTEGER("neighbors", neighbors);
  NUMBER("boundary_scale_m", boundary_scale);
  NUMBER("boundary_weight", boundary_weight);
#undef NUMBER
#undef INTEGER
#undef BOOLEAN
  for (auto key : v.getMemberNames())
    if (!known.count(key)) throw std::invalid_argument("Unknown global parameter: " + key);
  p.validate();
  return p;
}
Json::Value GlobalResult::json() const {
  auto out = details;
  out["status"] = status;
  out["valid"] = valid();
  out["path"] = Json::Value(Json::arrayValue);
  if (valid())
    for (auto q : path) out["path"].append(pointJson(q));
  return out;
}
GlobalPlanner::Impl::Impl(SurfaceMap value, GlobalParameters parameters, bool prepare_search)
    : map(std::move(value)), p(parameters) {
  p.validate();
  auto start = GlobalClock::now();
  map.canonicalize();
  if (map.regions.empty()) throw std::invalid_argument("No finite TGS regions");
  std::vector<IndexEntry> indexed_bounds;
  for (size_t i = 0; i < map.regions.size(); ++i) {
    by_id[map.regions[i].id] = i;
    // Immutable geometry: do not recompute GEOS envelopes for every quadrature
    // point of every graph edge. Empty boxes can never overlap a finite query.
    motion_bounds.push_back(map.regions[i].motion.empty()
                                ? std::array<double, 4>{INFINITY, INFINITY, -INFINITY, -INFINITY}
                                : map.regions[i].motion.bounds());
    const auto& bounds = motion_bounds.back();
    if (bounds[0] <= bounds[2] && bounds[1] <= bounds[3])
      indexed_bounds.emplace_back(IndexBox(IndexPoint(bounds[0], bounds[1]),
                                          IndexPoint(bounds[2], bounds[3])), i);
  }
  motion_index = MotionIndex(indexed_bounds.begin(), indexed_bounds.end());
  report["planner_backend"] = "tgs_cpp_finite_surface";
  report["full_footprint_support"] = p.full_footprint_support;
  report["local_terrain_exclusion"] = p.local_terrain_exclusion;
  report["edge_cost_policy"] = p.lazy_edge_costs ? "admissible_lower_bound_until_evaluated" : "eager_exact";
  report["search_kernel"] = "cpp_astar";
  report["canonical_surface"] = map.canonical_report;
  report["portals"] = Json::Value(Json::arrayValue);
  if (!prepare_search) { obstacles(); return; }
  auto stage = GlobalClock::now();
  auto elapsed = [&](const char* name) {
    const auto now = GlobalClock::now();
    report["preparation_stages"][name] = std::chrono::duration<double>(now - stage).count();
    stage = now;
  };
  roadmap();
  elapsed("roadmap");
  obstacles();
  elapsed("obstacles");
  buildRisk();
  elapsed("boundary_field");
  // Swept support is checked on every candidate path edge before acceptance.
  for (auto q : nodes) node_clear.push_back(p.surface_only || poseClear(q, false));
  offsets.push_back(0);
  for (size_t i = 0; i < nodes.size(); ++i) {
    for (auto j : adjacency[i]) {
      indices.push_back(j);
      const bool allowed = node_clear[i] && node_clear[j];
      weights.push_back(allowed ? (p.lazy_edge_costs ? distance3(nodes[i], nodes[j])
                                                   : cost(nodes[i], nodes[j]))
                                : std::numeric_limits<double>::infinity());
      weights_exact.push_back(!allowed || !p.lazy_edge_costs || p.boundary_weight == 0);
    }
    offsets.push_back(indices.size());
  }
  offsets.push_back(indices.size());
  offsets.push_back(indices.size());
  elapsed("edge_weights");
  report["preparation_seconds"] = std::chrono::duration<double>(GlobalClock::now() - start).count();
  report["raw_points"] = Json::UInt64(map.raw.size());
}
GlobalPlanner::GlobalPlanner(SurfaceMap map, GlobalParameters p)
    : impl_(new Impl(std::move(map), p)) {}
GlobalPlanner::~GlobalPlanner() = default;
bool GlobalPlanner::supports(const Point& a, const Point& b, double tol) const {
  if (!finite(a) || !finite(b) || !std::isfinite(tol) || tol <= 0)
    throw std::invalid_argument("Invalid support query");
  return impl_->supports(a, b, tol);
}
bool GlobalPlanner::clear(const Point& a, const Point& b) const {
  if (!finite(a) || !finite(b)) throw std::invalid_argument("Invalid clearance query");
  return impl_->clear(a, b);
}
double GlobalPlanner::cost(const Point& a, const Point& b) const {
  if (!finite(a) || !finite(b)) throw std::invalid_argument("Invalid cost query");
  return impl_->cost(a, b);
}
Json::Value GlobalPlanner::statistics() const {
  auto out = impl_->report;
  out["region_count"] = Json::UInt64(impl_->map.regions.size());
  out["node_count"] = Json::UInt64(impl_->nodes.size());
  out["directed_edge_count"] = Json::UInt64(impl_->indices.size());
  return out;
}
Json::Value GlobalPlanner::inspect() const {
  auto out = impl_->report;
  out["xyz"] = Json::Value(Json::arrayValue);
  for (auto q : impl_->nodes) out["xyz"].append(pointJson(q));
  out["adjacency"] = Json::Value(Json::arrayValue);
  for (auto& row : impl_->adjacency) {
    Json::Value r(Json::arrayValue);
    for (auto n : row) r.append(Json::UInt64(n));
    out["adjacency"].append(r);
  }
  out["regions"] = Json::Value(Json::arrayValue);
  for (auto& r : impl_->map.regions) {
    Json::Value row;
    row["id"] = r.id;
    row["fitted_plane"] = pointJson(r.plane);
    row["final_footprint_wkt"] = r.domain.wkt();
    if (r.metadata.isMember("input_geometry_repair"))
      row["input_geometry_repair"] = r.metadata["input_geometry_repair"];
    if (r.metadata.isMember("input_geometry_cleanup"))
      row["input_geometry_cleanup"] = r.metadata["input_geometry_cleanup"];
    out["regions"].append(row);
  }
  return out;
}
GlobalResult GlobalPlanner::plan(const Point& start, const Point& goal, double seconds) {
  if (!finite(start) || !finite(goal) || !std::isfinite(seconds) || seconds <= 0)
    throw std::invalid_argument("Finite endpoints and positive finite budget required");
  auto begin = GlobalClock::now();
  GlobalDeadline deadline = begin + std::chrono::duration<double>(seconds);
  Json::Value bindings(Json::arrayValue);
  bindings.append(impl_->bind(start, true, deadline));
  bindings.append(impl_->bind(goal, true, deadline));
  GlobalResult result;
  for (auto& b : bindings)
    if (b["status"].asString() != "BOUND") {
      result.status = b["status"].asString();
      break;
    }
  if (result.status.empty())
    result = impl_->search(jsonPoint(bindings[0]["xyz"]), jsonPoint(bindings[1]["xyz"]), deadline,
                           bindings);
  if (result.status == "SURFACE_GRAPH_DISCONNECTED" && impl_->p.goal_surface_retry_height > 0 &&
      bindings[1]["status"].asString() == "BOUND" &&
      bindings[1]["xy_offset_m"].asDouble() <= 1e-8) {
    const auto preferred = jsonPoint(bindings[1]["xyz"]);
    const auto fixed_start = jsonPoint(bindings[0]["xyz"]);
    const auto point = Geometry::point(preferred);
    struct Alternative {
      Point point;
      int region;
      double error;
    };
    std::vector<Alternative> alternatives;
    for (const auto& region : impl_->map.regions) {
      if (expired(deadline)) break;
      if (region.id == bindings[1]["region_id"].asInt() || !region.motion.covers(point)) continue;
      Point q = preferred;
      q[2] = planeHeight(region.plane, q);
      const double difference = std::abs(q[2] - preferred[2]), error = std::abs(q[2] - goal[2]);
      if (difference > impl_->p.contact_tolerance &&
          difference <= impl_->p.goal_surface_retry_height &&
          error <= impl_->p.endpoint_height_tolerance && impl_->poseClear(q))
        alternatives.push_back({q, region.id, error});
    }
    std::sort(alternatives.begin(), alternatives.end(),
              [](const Alternative& a, const Alternative& b) {
                return std::tie(a.error, a.region) < std::tie(b.error, b.region);
              });
    Json::Value recovery;
    recovery["initial_bindings"] = bindings;
    recovery["maximum_height_difference_m"] = impl_->p.goal_surface_retry_height;
    recovery["original_status"] = result.status;
    recovery["goal_XY_unchanged"] = true;
    recovery["start_binding_unchanged"] = true;
    recovery["attempts"] = Json::Value(Json::arrayValue);
    size_t attempts = 0;
    std::vector<double> tried;
    for (const auto& candidate : alternatives) {
      if (expired(deadline) || attempts >= 8) break;
      bool duplicate = false;
      for (double z : tried) duplicate |= std::abs(z - candidate.point[2]) <= 1e-10;
      if (duplicate) continue;
      tried.push_back(candidate.point[2]);
      ++attempts;
      auto trial_bindings = bindings;
      auto& binding = trial_bindings[1];
      binding["xyz"] = pointJson(candidate.point);
      binding["region_id"] = candidate.region;
      binding["height_offset_m"] = candidate.error;
      binding["XYZ_changed"] = distance3(candidate.point, goal) > 1e-8;
      auto trial = impl_->search(fixed_start, candidate.point, deadline, trial_bindings);
      Json::Value record;
      record["region_id"] = candidate.region;
      record["height_offset_m"] = candidate.error;
      record["status"] = trial.status;
      recovery["attempts"].append(record);
      if (trial.valid()) {
        bindings = trial_bindings;
        result = std::move(trial);
        break;
      }
      if (trial.status == "SEARCH_BUDGET_EXCEEDED") {
        result = std::move(trial);
        break;
      }
    }
    if (attempts) result.details["goal_surface_recovery"] = recovery;
  }
  // New observed fragments can be legitimate but disconnected. An endpoint
  // request denotes the existing finite XY/Z tolerance, not only the first
  // projected chart. Explore other clear chart bindings inside that same set.
  // Every accepted path still undergoes the ordinary support/collision search.
  if ((result.status == "SURFACE_GRAPH_DISCONNECTED" || result.status == "OBSTACLE_GRAPH_DISCONNECTED") &&
      impl_->p.goal_surface_retry_height > 0 && !expired(deadline)) {
    const auto initial = bindings;
    Json::Value recovery;
    recovery["initial_bindings"] = initial;
    recovery["xy_tolerance_m"] = impl_->p.endpoint_xy_tolerance;
    recovery["height_tolerance_m"] = impl_->p.endpoint_height_tolerance;
    recovery["attempts"] = Json::Value(Json::arrayValue);
    std::set<int> excluded_starts;
    auto start_binding = initial[0];
    bool finished = false;
    while (start_binding["status"].asString() == "BOUND" && !expired(deadline) && !finished) {
      std::set<int> excluded_goals;
      auto goal_binding = initial[1];
      while (goal_binding["status"].asString() == "BOUND" && !expired(deadline)) {
        const bool initial_pair = start_binding["region_id"] == initial[0]["region_id"] &&
                                  goal_binding["region_id"] == initial[1]["region_id"];
        if (!initial_pair) {
          Json::Value trial_bindings(Json::arrayValue);
          trial_bindings.append(start_binding);
          trial_bindings.append(goal_binding);
          auto trial = impl_->search(jsonPoint(start_binding["xyz"]), jsonPoint(goal_binding["xyz"]),
                                      deadline, trial_bindings);
          Json::Value record;
          record["bindings"] = trial_bindings;
          record["status"] = trial.status;
          recovery["attempts"].append(record);
          if (trial.valid() || trial.status == "SEARCH_BUDGET_EXCEEDED") {
            bindings = trial_bindings;
            result = std::move(trial);
            finished = true;
            break;
          }
        }
        excluded_goals.insert(goal_binding["region_id"].asInt());
        goal_binding = impl_->bind(goal, true, deadline, excluded_goals);
      }
      if (!finished) {
        excluded_starts.insert(start_binding["region_id"].asInt());
        start_binding = impl_->bind(start, true, deadline, excluded_starts);
      }
    }
    if (!finished && expired(deadline)) result.status = "SEARCH_BUDGET_EXCEEDED";
    if (!recovery["attempts"].empty()) result.details["endpoint_binding_recovery"] = recovery;
  }
  result.details["bindings"] = bindings;
  result.details["search_seconds"] =
      std::chrono::duration<double>(GlobalClock::now() - begin).count();
  return result;
}
bool GlobalPlanner::Impl::edgeClear(size_t a, size_t b, const Cloud& xyz) {
  auto key = std::minmax(a, b);
  auto& cache = key.second < nodes.size() ? edge_cache : endpoint_edge_cache;
  auto found = cache.find(key);
  if (found != cache.end()) return found->second;
  double contact = std::min(p.surface_tolerance, p.contact_tolerance);
  bool allowed = supports(xyz[a], xyz[b], contact);
  if (allowed && p.topology_gate) allowed = topology(xyz[a], xyz[b], std::max(contact, .03));
  bool valid = allowed && clear(xyz[a], xyz[b]);
  cache[key] = valid;
  return valid;
}
Cloud GlobalPlanner::Impl::refine(const Cloud& path, GlobalDeadline deadline) const {
  if (path.size() < 3 || p.surface_only) return path;
  std::vector<double> prefix{0};
  for (size_t i = 1; i < path.size(); ++i)
    prefix.push_back(prefix.back() + cost(path[i - 1], path[i]));
  Cloud out{path.front()};
  size_t i = 0;
  double contact = std::min(p.surface_tolerance, p.contact_tolerance);
  while (i + 1 < path.size()) {
    if (GlobalClock::now() >= deadline - std::chrono::duration<double>(.005)) {
      out.insert(out.end(), path.begin() + i + 1, path.end());
      break;
    }
    size_t chosen = i + 1;
    for (size_t j = std::min(i + 64, path.size() - 1); j > i + 1; --j) {
      if (GlobalClock::now() >= deadline - std::chrono::duration<double>(.005)) break;
      bool admitted = false;
      for (auto k : candidates(path[i], path[i]))
        if (singleRegion(path[i], path[j], map.regions[k], contact)) {
          admitted = true;
          break;
        }
      if (admitted && footprintSupported(path[i], path[j], contact) &&
          cost(path[i], path[j]) <= prefix[j] - prefix[i] + 1e-10 &&
          (!p.topology_gate || topology(path[i], path[j], std::max(contact, .03))) &&
          clear(path[i], path[j])) {
        chosen = j;
        break;
      }
    }
    out.push_back(path[chosen]);
    i = chosen;
  }
  return out;
}
GlobalResult GlobalPlanner::Impl::search(const Point& first, const Point& last,
                                         GlobalDeadline deadline, Json::Value bindings) {
  GlobalResult result;
  result.details["bindings"] = std::move(bindings);
  result.details["search_kernel"] = "cpp_astar";
  auto fail = [&](const std::string& status) {
    result.status = status;
    result.path.clear();
    return result;
  };
  auto success = [&](Cloud path) {
    result.status = "SURFACE_NAVIGATION_PATH";
    result.path = std::move(path);
    double length = 0, total = 0;
    for (size_t i = 1; i < result.path.size(); ++i) {
      length += distance3(result.path[i - 1], result.path[i]);
      total += cost(result.path[i - 1], result.path[i]);
    }
    result.details["path_length_m"] = length;
    result.details["path_cost"] = total;
    result.details["path_check"]["surface_support_valid"] = true;
    result.details["path_check"]["circular_obstacle_clear"] = true;
    result.details["path_check"]["radius_m"] = p.radius + p.obstacle_margin;
    return result;
  };
  if (expired(deadline)) return fail("SEARCH_BUDGET_EXCEEDED");
  if (!poseClear(first) || !poseClear(last)) return fail("ENDPOINT_OBSTACLE_BLOCKED");
  if (distance3(first, last) <= 1e-9) return success({first});
  double contact = std::min(p.surface_tolerance, p.contact_tolerance);
  bool direct = supports(first, last, p.surface_tolerance);
  if (direct && std::abs(cost(first, last) - distance3(first, last)) <= 1e-12 &&
      supports(first, last, contact) &&
      (!p.topology_gate || topology(first, last, std::max(contact, .03))) && clear(first, last)) {
    if (expired(deadline)) return fail("SEARCH_BUDGET_EXCEEDED");
    result.details["direct_lower_bound_proven"] = true;
    return success({first, last});
  }
  size_t count = nodes.size(), a = count, b = count + 1, n = count + 2;
  Cloud xyz = nodes;
  xyz.push_back(first);
  xyz.push_back(last);
  // Endpoint indices are reused by the next query. Only their cache expires.
  endpoint_edge_cache.clear();
  std::map<size_t, std::map<size_t, double>> links;
  for (size_t anchor : {a, b}) {
    auto q = xyz[anchor];
    auto point = Geometry::point(q);
    std::set<size_t> visible;
    for (auto k : candidates(q, q)) {
      auto& r = map.regions[k];
      if (std::abs(q[2] - planeHeight(r.plane, q)) > p.surface_tolerance || !r.motion.covers(point))
        continue;
      std::set<size_t> proposals(region_nodes[r.id].begin(), region_nodes[r.id].end());
      proposals.insert(region_portals[r.id].begin(), region_portals[r.id].end());
      for (auto target : proposals) {
        if (expired(deadline)) return fail("SEARCH_BUDGET_EXCEEDED");
        if (distance3(q, nodes[target]) > 1e-9 &&
            singleRegion(q, nodes[target], r, p.surface_tolerance))
          visible.insert(target);
      }
    }
    for (auto target : visible) {
      double w =
          node_clear[target] ? cost(nodes[target], q) : std::numeric_limits<double>::infinity();
      links[anchor][target] = w;
      links[target][anchor] = w;
    }
  }
  if (direct) links[a][b] = links[b][a] = cost(first, last);
  std::vector<std::int64_t> link_offsets{0}, link_indices;
  std::vector<double> link_weights;
  auto row = links.begin();
  for (size_t u = 0; u < n; ++u) {
    if (row != links.end() && row->first == u) {
      for (const auto& entry : row->second) {
        link_indices.push_back(entry.first);
        link_weights.push_back(entry.second);
      }
      ++row;
    }
    link_offsets.push_back(link_indices.size());
  }
  result.details["temporary_endpoint_arcs"] = Json::UInt64(link_indices.size());
  auto reject = [&](size_t u, size_t v) {
    auto& off = std::max(u, v) < count ? offsets : link_offsets;
    auto& ids = std::max(u, v) < count ? indices : link_indices;
    auto& values = std::max(u, v) < count ? weights : link_weights;
    auto it = std::lower_bound(ids.begin() + off[u], ids.begin() + off[u + 1], v);
    if (it != ids.begin() + off[u + 1] && *it == std::int64_t(v))
      values[it - ids.begin()] = std::numeric_limits<double>::infinity();
  };
  // Determine finite graph connectivity; an infinite-weight CSR entry is no edge.
  std::vector<bool> visited(n, false);
  std::queue<size_t> queue;
  queue.push(a);
  visited[a] = true;
  while (!queue.empty() && !visited[b]) {
    auto u = queue.front();
    queue.pop();
    for (int part = 0; part < 2; ++part) {
      auto& off = part ? link_offsets : offsets;
      auto& ids = part ? link_indices : indices;
      auto& values = part ? link_weights : weights;
      for (auto k = off[u]; k < off[u + 1]; ++k)
        if (std::isfinite(values[k]) && !visited[ids[k]]) {
          visited[ids[k]] = true;
          queue.push(ids[k]);
        }
    }
  }
  if (!visited[b]) return fail("SURFACE_GRAPH_DISCONNECTED");
  std::vector<double> heuristic;
  for (auto q : xyz) heuristic.push_back(distance3(q, last));
  std::vector<std::int64_t> parent(n);
  size_t rounds = 0, rejected = 0, evaluated = 0;
  std::uint64_t expanded = 0;
  while (true) {
    if (expired(deadline)) return fail("SEARCH_BUDGET_EXCEEDED");
    double graph_cost = 0;
    std::uint64_t visits = 0;
    int code = tgs_attached_search_i64(
        n, offsets.data(), indices.data(), weights.data(), link_offsets.data(), link_indices.data(),
        link_weights.data(), heuristic.data(), a, b,
        std::chrono::duration<double>(deadline - GlobalClock::now()).count(), parent.data(),
        &graph_cost, &visits);
    expanded += visits;
    result.details["expanded_nodes"] = Json::UInt64(expanded);
    if (code < 0) throw std::runtime_error("Native TGS A* failed");
    if (code == 2 || expired(deadline)) return fail("SEARCH_BUDGET_EXCEEDED");
    if (code == 0) return fail("OBSTACLE_GRAPH_DISCONNECTED");
    ++rounds;
    std::vector<size_t> chain{b};
    while (chain.back() != a) {
      auto predecessor = parent[chain.back()];
      if (predecessor < 0 || size_t(predecessor) >= n || chain.size() > n)
        throw std::runtime_error("Invalid A* predecessor chain");
      chain.push_back(predecessor);
    }
    std::reverse(chain.begin(), chain.end());
    bool valid = true, repriced = false;
    for (size_t i = 1; i < chain.size(); ++i) {
      if (expired(deadline)) return fail("SEARCH_BUDGET_EXCEEDED");
      size_t u = chain[i - 1], v = chain[i];
      if (u < count && v < count) {
        // A* initially sees a lower bound. Certify both directed arc costs and
        // repeat the search if any selected lower bound increased.
        for (auto arc : {std::make_pair(u,v), std::make_pair(v,u)}) {
          const auto begin = indices.begin() + offsets[arc.first];
          const auto end = indices.begin() + offsets[arc.first + 1];
          const auto found = std::lower_bound(begin, end, arc.second);
          if (found == end || *found != std::int64_t(arc.second)) continue;
          const auto index = size_t(found - indices.begin());
          if (weights_exact[index]) continue;
          const double exact = cost(xyz[arc.first], xyz[arc.second]);
          repriced |= exact != weights[index];
          weights[index] = exact;
          weights_exact[index] = true;
          ++evaluated;
        }
      }
      if (!edgeClear(u, v, xyz)) {
        valid = false;
        reject(u, v);
        reject(v, u);
        ++rejected;
      }
    }
    result.details["candidate_paths"] = Json::UInt64(rounds);
    result.details["rejected_edges"] = Json::UInt64(rejected);
    result.details["evaluated_directed_edge_costs"] = Json::UInt64(evaluated);
    if (!valid || repriced) continue;
    Cloud path;
    for (auto i : chain) path.push_back(xyz[i]);
    path = refine(path, deadline);
    for (size_t i = 1; i < path.size(); ++i) {
      if (expired(deadline)) return fail("SEARCH_BUDGET_EXCEEDED");
      if (!supports(path[i - 1], path[i], contact) || !clear(path[i - 1], path[i]))
        throw std::runtime_error("Final finite-surface path validation failed");
    }
    if (expired(deadline)) return fail("SEARCH_BUDGET_EXCEEDED");
    result.details["graph_path_cost"] = graph_cost;
    return success(std::move(path));
  }
}
}  // namespace tgs
