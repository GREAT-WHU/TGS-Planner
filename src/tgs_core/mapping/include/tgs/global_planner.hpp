#pragma once
#include "tgs/geometry.hpp"
#include <jsoncpp/json/json.h>
#include <map>
#include <set>

namespace tgs {
struct Region {
  int id;
  Point plane;
  Geometry domain, motion;
  bool unresolved = false;
  std::vector<size_t> protected_obstacles;
  Json::Value metadata;
};
struct SurfaceMap {
  std::vector<Region> regions;
  std::vector<Triangle> triangles;
  std::vector<int> owners;
  Json::Value joins{Json::arrayValue};
  Json::Value canonical_report;
  Cloud raw;
  static SurfaceMap load(const std::string& summary, const std::string& mesh,
                         const std::string& pcd);
  static SurfaceMap fromJson(const Json::Value& value);
  void canonicalize();
};
void normalizeRegionGeometry(Region& region);
Cloud readPcd(const std::string& path);
// Read requested scalar fields with XYZ; used to retain source roles in one PCD.
Cloud readPcdColumns(const std::string& path, const std::vector<std::string>& fields,
                     std::vector<std::vector<double>>* columns);
struct GlobalParameters {
  double radius = .28, obstacle_margin = .03;
  double obstacle_min_height = .24, obstacle_max_height = .40;
  double surface_tolerance = 1e-4, contact_tolerance = 1e-4;
  double endpoint_xy_tolerance = .35, endpoint_height_tolerance = .35;
  // Retry same-height goal charts, then clear endpoint bindings inside the
  // configured XY/Z tolerance after disconnection. Zero disables both retries.
  double goal_surface_retry_height = .03;
  double terrain_tolerance = .22, observation_radius = .08;
  int minimum_observations = 1;
  bool local_terrain_exclusion = true, surface_only = false, topology_gate = true;
  bool full_footprint_support = true;
  bool lazy_edge_costs = true;
  double sample_spacing = .20, portal_spacing = .20, overlap_spacing = .50;
  int neighbors = 16;
  double boundary_scale = .6, boundary_weight = 8.;
  void validate() const;
  static GlobalParameters fromJson(const Json::Value& value);
};
struct GlobalResult {
  std::string status;
  Cloud path;
  Json::Value details;
  bool valid() const { return status == "SURFACE_NAVIGATION_PATH" && !path.empty(); }
  Json::Value json() const;
};
// This immutable-map planner owns caches. Serialize calls on one instance.
class GlobalPlanner {
 public:
  GlobalPlanner(SurfaceMap map, GlobalParameters parameters = {});
  ~GlobalPlanner();
  GlobalPlanner(const GlobalPlanner&) = delete;
  GlobalPlanner& operator=(const GlobalPlanner&) = delete;
  GlobalResult plan(const Point& start, const Point& goal, double maximum_seconds = 30.);
  Json::Value inspect() const;
  Json::Value statistics() const;
  // Same obstacle evidence/robot radius as planning; no roadmap/search needed.
  static Json::Value binaryDisplay(SurfaceMap map, GlobalParameters parameters = {});
  bool supports(const Point& first, const Point& last, double tolerance) const;
  bool clear(const Point& first, const Point& last) const;
  double cost(const Point& first, const Point& last) const;

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};
Json::Value pointJson(const Point& point);
Point jsonPoint(const Json::Value& value);
}  // namespace tgs
