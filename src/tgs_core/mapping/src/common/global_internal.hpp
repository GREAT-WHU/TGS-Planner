#pragma once
#include "tgs/global_planner.hpp"
#include "spatial.hpp"
#include <boost/geometry.hpp>
#include <boost/geometry/index/rtree.hpp>
#include <chrono>
#include <cstdint>
#include <limits>

namespace tgs {
using GlobalClock = std::chrono::steady_clock;
using GlobalDeadline = std::chrono::time_point<GlobalClock, std::chrono::duration<double>>;
struct GlobalPlanner::Impl {
  SurfaceMap map;
  GlobalParameters p;
  std::map<int, size_t> by_id;
  std::vector<std::array<double, 4>> motion_bounds;
  using IndexPoint = boost::geometry::model::d2::point_xy<double>;
  using IndexBox = boost::geometry::model::box<IndexPoint>;
  using IndexEntry = std::pair<IndexBox, size_t>;
  using MotionIndex = boost::geometry::index::rtree<IndexEntry, boost::geometry::index::quadratic<16>>;
  MotionIndex motion_index;
  mutable std::map<Point, bool> footprint_pose_cache;
  Cloud nodes;
  std::vector<std::set<int>> node_owners;
  std::vector<std::set<size_t>> adjacency;
  std::map<int, std::vector<size_t>> region_nodes, region_portals;
  std::map<std::array<double, 3>, std::vector<size_t>> node_keys;
  struct Field {
    Cloud points;
    std::unique_ptr<XYIndex> index;
  };
  std::map<int, Field> fields;
  struct Risk {
    Geometry domain;
    std::array<double, 4> bounds;
    Point origin;
    size_t width = 0, height = 0;
    std::vector<double> distance;
  };
  std::vector<Risk> risk;
  std::vector<size_t> region_group;
  std::vector<std::int64_t> offsets, indices;
  std::vector<double> weights;
  std::vector<bool> weights_exact;
  std::vector<bool> node_clear;
  std::map<std::pair<size_t, size_t>, bool> edge_cache;
  std::map<std::pair<size_t, size_t>, bool> endpoint_edge_cache;
  std::map<int, std::set<int>> join_neighbors;
  Json::Value report;
  Impl(SurfaceMap value, GlobalParameters parameters, bool prepare_search = true);
  void roadmap();
  size_t add(Point point, const std::set<int>& owners);
  void connect(size_t a, size_t b, int owner);
  void connectNearest(const std::vector<size_t>& nodes, int owner, size_t count);
  Cloud lineSamples(const Geometry& geometry, double spacing) const;
  Cloud overlapSamples(const Geometry& geometry) const;
  void portals(const Region& a, const Region& b, const Cloud& xy, const std::string& kind);
  bool supports(const Point& a, const Point& b, double tolerance,
                const std::vector<size_t>& selected) const;
  bool supports(const Point& a, const Point& b, double tolerance) const;
  bool footprintSupported(const Point& a, const Point& b, double tolerance) const;
  bool localSupportCovers(const Point& anchor, const Geometry& footprint, double tolerance) const;
  bool singleRegion(const Point& a, const Point& b, const Region& region, double tolerance) const;
  void obstacles();
  bool poseClear(const Point& point, bool check_support = true) const;
  bool clearXY(const Point& a, const Point& b, int owner) const;
  bool clear(const Point& a, const Point& b) const;
  bool topology(const Point& a, const Point& b, double tolerance) const;
  void buildRisk();
  double boundaryDistance(const Point& point) const;
  double cost(const Point& a, const Point& b) const;
  Json::Value bind(const Point& point, bool require_clear, GlobalDeadline deadline,
                   const std::set<int>& excluded_regions = {}) const;
  bool continuousEndpoint(const Point& point, const Region& region, Point& result) const;
  GlobalResult search(const Point& first, const Point& last, GlobalDeadline deadline,
                      Json::Value bindings);
  Cloud refine(const Cloud& path, GlobalDeadline deadline) const;
  bool edgeClear(size_t a, size_t b, const Cloud& xyz);
  std::vector<size_t> candidates(const Point& first, const Point& last) const;
};
inline bool expired(GlobalDeadline deadline) { return GlobalClock::now() >= deadline; }
inline bool boxOverlaps(const std::array<double, 4>& box, const Point& a, const Point& b,
                        double pad = 0) {
  return box[0] - pad <= std::max(a[0], b[0]) && box[2] + pad >= std::min(a[0], b[0]) &&
         box[1] - pad <= std::max(a[1], b[1]) && box[3] + pad >= std::min(a[1], b[1]);
}
}  // namespace tgs
