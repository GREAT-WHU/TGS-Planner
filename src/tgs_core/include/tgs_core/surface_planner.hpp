#pragma once

#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "tgs_core/surface.hpp"

namespace tgs_core {

struct PlanningPolicy {
  double robot_radius = 0.30;      // Nominal swept footprint radius (m)
  double height_tolerance = 0.16;  // Vertical support interval tolerance eps_s (m)
  double boundary_range = 0.60;    // Exterior/blocked repulsion range rho_b (m)
  double boundary_weight = 2.0;    // Quadratic repulsion weight lambda_b
  int max_expansions = 80000;      // Bounded A* expansion cap (prevents multi-second stalls)
  double time_budget_ms = 800.0;   // Hard wall-time budget per A* pass (ms)
};

struct SurfaceHit {
  int cell_id = -1;
  double z = std::numeric_limits<double>::quiet_NaN();
  bool traversable = false;
  std::int32_t sheet = -1;
};

struct EndpointPlacement {
  std::string status = "invalid_endpoint";
  bool ok = false;
  int cell_id = -1;
  double z = std::numeric_limits<double>::quiet_NaN();
  double clearance = 0.0;
};

struct GoalResolution {
  std::string status = "invalid_endpoint";
  bool ok = false;
  Eigen::Vector3d resolved = Eigen::Vector3d::Zero();
  int cell_id = -1;
  double dz = 0.0;
  double clearance = 0.0;
};

struct PlanDiagnosis {
  std::string status = "point_search_failed";
  bool ok = false;
  EndpointPlacement start;
  EndpointPlacement goal;
  bool point_path_exists = false;
  double plan_ms = 0.0;
  std::vector<Eigen::Vector3d> route;
};

struct RouteProjection {
  double s = 0.0;        // Arc length along polyline (m)
  double u = 0.0;        // Signed lateral offset (m, left positive)
  double dist_sq = 0.0;  // Squared 3D distance to closest point
  Eigen::Vector3d foot = Eigen::Vector3d::Zero();
};

// Boundary-aware multi-level global planner over M = (V, F, E, B, Pi).
// Supports exact partial-cell boundary clearance (FootprintPatch) without extrapolating beyond triangles.
class SurfacePlanner {
 public:
  explicit SurfacePlanner(Surface surface);
  ~SurfacePlanner();

  const Surface& surface() const;

  // Eagerly computes exterior/blocked boundary distances across all full cells (OpenMP accelerated).
  void PrewarmClearance(const PlanningPolicy& policy = {});

  // Thread-safe exact barycentric triangle query within height tolerance around p.z().
  SurfaceHit Query(const Eigen::Vector3d& p, double height_tolerance = 0.16) const;

  // Bounded interior pinhole bridge (for online fusion only, never global planning):
  // bridges a missing cell (<= 20 cm) ONLY when all 4 cardinal directions hit traversable
  // triangles within 4 cm of each other with zero intervening blocked cells.
  bool QueryInteriorBridge(const Eigen::Vector3d& p, double height_tolerance, double& bridged_z) const;

  // Map-backed stair step-link riser check (O(1) hash lookup over explicit .tgs step links).
  // Returns true if p lies within edge_tol of a shared step-link boundary between two
  // adjacent traversable cells with height in [z_low - obs_tol, z_high + obs_tol].
  bool MatchesStepLinkRiser(const Eigen::Vector3d& p, double expected_z,
                            double height_tolerance, double obs_tolerance = 0.05,
                            double edge_tolerance = 0.045) const;

  // Returns all distinct traversable surface heights at (x, y) sorted ascending (for multi-level UI).
  std::vector<double> QueryAllHeights(double x, double y) const;

  // Thread-safe batch height query; returns NaN for unsupported/out-of-tolerance points.
  void QueryBatch(const std::vector<Eigen::Vector3d>& points, double height_tolerance,
                  std::vector<double>& heights, std::vector<int>* cell_ids = nullptr) const;

  // Checks full-segment support interval union I_k(e) = [0,1] (Eq. 9), swept footprint,
  // and returns Eq. (10) boundary-repulsion edge cost (inf if invalid).
  double CheckEdgeCost(const Eigen::Vector3d& a, const Eigen::Vector3d& b,
                       const PlanningPolicy& policy = {});

  // Validates a single 3D endpoint for station support and footprint clearance.
  EndpointPlacement CheckEndpoint(const Eigen::Vector3d& p, const PlanningPolicy& policy = {});

  // Resolves a 3D (or 2D with height hint) goal at exact XY onto the nearest valid surface layer
  // within max_snap_z, rejecting blocked surfaces without silently shifting XY or changing floors.
  GoalResolution ResolveGoal(const Eigen::Vector3d& query, double max_snap_z = 0.25,
                             const PlanningPolicy& policy = {},
                             bool is_2d = false, double hint_z = 0.0);

  // Suggests the nearest valid contact point within (max_xy, max_z) satisfying policy.
  bool SuggestContact(const Eigen::Vector3d& query, double max_xy, double max_z,
                      const PlanningPolicy& policy, Eigen::Vector3d& suggested);

  // Plans a continuous multi-level route via Lazy A* + cost-preserving shortcutting.
  // Returns empty vector on failure. Start/goal Z are snapped to the matched surface.
  std::vector<Eigen::Vector3d> Plan(const Eigen::Vector3d& start, const Eigen::Vector3d& goal,
                                    const PlanningPolicy& policy = {});

  // Plans with fixed start and fixed robot_radius, searching up to max_candidates goal contacts
  // inside cylinder (max_xy, max_z) around goal (trying exact goal first).
  std::vector<Eigen::Vector3d> PlanInGoalRegion(const Eigen::Vector3d& start,
                                                const Eigen::Vector3d& goal,
                                                double max_xy, double max_z,
                                                const PlanningPolicy& policy = {},
                                                Eigen::Vector3d* actual_goal = nullptr,
                                                int max_candidates = 8);

  // Detailed structured failure/success diagnosis (endpoint support, clearance, point-path vs footprint).
  PlanDiagnosis Diagnose(const Eigen::Vector3d& start, const Eigen::Vector3d& goal,
                         const PlanningPolicy& policy = {});

  // Snap a 3D query to the nearest traversable cell within search_radius_xy & z_tol,
  // preferring cells that satisfy min_clearance (e.g. robot_radius).
  bool SnapToTraversable(const Eigen::Vector3d& query, double search_radius_xy, double z_tol,
                         Eigen::Vector3d& snapped, double min_clearance = 0.0) const;

  // Plan with automatic narrow-passage fallback down to min_fallback_radius while
  // preserving full Eq. (9) support checks and Eq. (10) boundary repulsion.
  std::vector<Eigen::Vector3d> PlanWithFallback(const Eigen::Vector3d& start,
                                                const Eigen::Vector3d& goal,
                                                const PlanningPolicy& nominal_policy,
                                                double min_fallback_radius,
                                                double* used_radius = nullptr);

  // Project point(s) onto a 3D polyline in (s, u) coordinates.
  // Along-segment parameter t is always computed in 2D XY so vertical risers stay sharp in s.
  // Set prefer_3d_metric=true when disambiguating stacked multi-level floors.
  static RouteProjection ProjectPoint(const Eigen::Vector3d& p,
                                      const std::vector<Eigen::Vector3d>& path,
                                      const std::vector<double>* precomputed_arc = nullptr,
                                      bool prefer_3d_metric = false);
  static std::vector<double> ComputeArcLengths(const std::vector<Eigen::Vector3d>& path);
  static std::vector<Eigen::Vector3d> DensifyPath(const std::vector<Eigen::Vector3d>& path,
                                                  double max_step_xy = 0.10);

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

}  // namespace tgs_core
