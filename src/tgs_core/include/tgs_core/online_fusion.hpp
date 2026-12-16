#pragma once

#include <cstdint>
#include <deque>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <Eigen/Core>

#include "tgs_core/surface_planner.hpp"

namespace tgs_core {

struct AlignmentConfig {
  double cell_size = 0.15;
  double local_radius = 4.5;
  double lateral_limit = 2.5;
  double prior_query_tolerance = 0.20;
  double max_candidate_residual = 0.35;
  double max_cell_residual_spread = 0.045;
  double max_cell_prior_spread = 0.045;  // Reject stepped cells from 3-DoF tilt fitting.
  double inlier_threshold = 0.022;       // tau_in (m)
  double max_abs_bz = 0.14;
  double max_tilt_deg = 4.0;
  int min_inliers_3dof = 35;
  double min_inlier_ratio_3dof = 0.45;
  double min_cov_eig_3dof = 0.08;
  double max_mad_3dof = 0.018;
  int min_inliers_1dof = 20;
  double ema_alpha = 0.60;
  double deadband_bz = 0.006;
  double deadband_grad = 0.0025;
  int n_triplets = 72;
};

struct AlignmentDiagnostics {
  std::string mode = "init";
  double bz = 0.0;
  double gx = 0.0;
  double gy = 0.0;
  double tilt_deg = 0.0;
  int clean_cells = 0;
  int inliers = 0;
  double inlier_ratio = 0.0;
  double mad = 0.0;
  double min_eig = 0.0;
};

// Local 3-DoF (b_z, g_x, g_y) drift aligner via deterministic MSAC + ridge-trimmed LS (Paper Eq. 11).
class LocalPriorAligner {
 public:
  explicit LocalPriorAligner(AlignmentConfig cfg = {});

  void Clear();
  AlignmentDiagnostics Update(const std::vector<Eigen::Vector3d>& cloud,
                              const Eigen::Vector3d& support_anchor,
                              const std::vector<Eigen::Vector3d>& local_route,
                              const std::vector<double>& local_arc,
                              const SurfacePlanner& planner,
                              double stamp);

  bool IsActive() const { return active_; }
  Eigen::Vector3d ToPriorFrame(const Eigen::Vector3d& p) const;
  Eigen::Vector3d ToOdomFrame(const Eigen::Vector3d& p) const;
  void ToPriorFrameBatch(const std::vector<Eigen::Vector3d>& in,
                         std::vector<Eigen::Vector3d>& out) const;
  void ToOdomFrameBatch(const std::vector<Eigen::Vector3d>& in,
                        std::vector<Eigen::Vector3d>& out) const;

  const AlignmentDiagnostics& LastDiagnostics() const { return last_diag_; }

 private:
  bool SetAppliedTransform(const Eigen::Vector3d& anchor_xyz, double bz, double gx, double gy);
  AlignmentDiagnostics HoldOrDecay(const Eigen::Vector3d& anchor_xyz, double stamp, int n_cells);

  AlignmentConfig cfg_;
  bool initialized_ = false;
  bool active_ = false;
  double bz_ = 0.0, gx_ = 0.0, gy_ = 0.0;
  double applied_bz_ = 0.0, applied_gx_ = 0.0, applied_gy_ = 0.0;
  Eigen::Vector3d anchor_ = Eigen::Vector3d::Zero();
  Eigen::Matrix3d R_to_prior_ = Eigen::Matrix3d::Identity();
  double last_stamp_ = -1.0;
  AlignmentDiagnostics last_diag_;
};

struct FusionConfig {
  double base_height = 0.48;         // Standing robot base_link height above support surface (m)
  double route_densify_step = 0.10;  // Densified reference spacing (m)
  double route_window_half = 5.5;    // Local route window +-5.5 m around robot progress
  double roi_radius = 4.5;           // Local fusion ROI radius around robot XY (m)
  double roi_half_z = 2.0;           // Local fusion ROI vertical half-span around robot Z (m)
  double corridor_lateral = 2.5;     // Max lateral association on non-flat terrain (m)
  double flat_corridor_lateral = 4.5;// Max lateral association on flat finite sheets Omega_i (m)
  double tau_p = 0.16;               // Prior vertical association tolerance (m)
  double tau_obs = 0.05;             // Obstacle residual threshold (m)
  double low_obs_max_height = 0.30;  // Upper height bound for low-obstacle tagging (m)
  double flat_span_thresh = 0.07;    // Route +-0.7 m elevation span below which segment is flat (m)
  double svd_lateral_limit = 1.25;   // Lateral corridor for route-spanning SVD plane fitting (m)
  double r_ray = 0.08;               // Lateral tolerance for 3D ray crossing (Eq. 13) (m)
  double ray_lip_radius = 0.20;      // Required nearby ground return radius around pit rim (m)
  int ray_min_rays_per_cell = 2;     // Min independent piercing rays per 5cm cell per frame
  int ray_min_confirm_frames = 3;    // Min consecutive confirmed frames before emitting exclusion
  double ray_vote_window_sec = 0.45; // Max vote retention lifetime (s)
  double ray_vote_gap_sec = 0.25;    // Max inter-frame gap for consecutive votes (s)
  bool enable_ray_drops = true;      // Toggle Eq. (13) negative-obstacle ray consistency
  int riser_history_frames = 2;      // Short-window scan aggregation (1=single frame, 2-3=sparse LiDAR)
  double riser_history_max_age = 0.25;
  // Bounded multi-level landing handoff (recovers upper-landing finite surface when
  // route endpoint height lags behind actual landing; strictly map-backed & veto-safe).
  bool enable_landing_handoff = true;
  int landing_min_sectors = 8;
  int landing_min_confirm_frames = 2;
  double landing_max_residual = 0.045;
  // Additional real-robot robustness layers (all map-backed / safety-preserving):
  bool enable_interior_bridge = true;          // 4-neighbor <=20cm coplanar pinhole bridge
  bool enable_step_link_risers = true;         // O(1) .tgs step-link stair riser matching
  bool enable_offroute_sheet_fallback = true;  // Map-backed local sheet continuity when off-route
  bool enable_speckle_filter = true;           // Near-field temporal isolated speckle filter
  AlignmentConfig align;
};

struct FusionOutput {
  std::vector<std::uint8_t> support_mask;       // 1 = G_live (traversable), 0 = O_live (obstacle)
  std::vector<std::uint8_t> low_obstacle_mask;  // 1 = flat low protrusion (for SCAN low-obstacle lane)
  std::vector<std::uint8_t> speckle_mask;       // 1 = isolated near-field flying pixel (dropped from obs)
  std::vector<Eigen::Vector3d> exclusions_odom; // Confirmed missing-support exclusion cells (odom frame)
  std::vector<Eigen::Vector3d> reference_odom;  // Local body-height reference path (odom frame)
  AlignmentDiagnostics align;
  bool on_non_flat = false;
  int prior_hits = 0;
  int riser_hits = 0;
  int step_link_riser_hits = 0;
  int ground_hits = 0;
  int obstacle_hits = 0;
  int low_obstacle_hits = 0;
  int offroute_hits = 0;
  int speckle_hits = 0;
  int landing_handoff_hits = 0;
  bool landing_handoff_active = false;
  double landing_handoff_dz = 0.0;
  double compute_ms = 0.0;
};

// Forward-backward sheet-continuous route height association (Paper Sec. IV-B).
std::vector<Eigen::Vector3d> AssociateRouteToSheets(const std::vector<Eigen::Vector3d>& route,
                                                    const SurfacePlanner& planner,
                                                    double max_step = 0.22,
                                                    double max_deviation = 0.35);

// Online prior-live fused traversability engine (Paper Sec. IV-B, Eqs. 11-13).
class OnlineFusionEngine {
 public:
  OnlineFusionEngine(const SurfacePlanner& planner, FusionConfig cfg = {});

  // Binds a new global support-height route (re-runs forward-backward sheet association).
  void SetRoute(const std::vector<Eigen::Vector3d>& support_route);
  bool HasRoute() const { return associated_route_.size() >= 2; }
  void ResetState();

  const FusionConfig& config() const { return cfg_; }
  const std::vector<Eigen::Vector3d>& AssociatedRoute() const { return associated_route_; }

  // Classifies a live point cloud (already transformed into map frame and self-filtered).
  FusionOutput Update(const std::vector<Eigen::Vector3d>& cloud_map,
                      const Eigen::Vector3d& body_map,
                      const Eigen::Vector3d& sensor_origin_map,
                      double stamp_sec);

 private:
  struct RayVote {
    double last_stamp = 0.0;
    int count = 0;
    Eigen::Vector3d cell_center = Eigen::Vector3d::Zero();
  };

  struct HistorySlice {
    double stamp = 0.0;
    std::vector<Eigen::Vector3d> points_prior;
  };

  struct SpeckleSlice {
    double stamp = 0.0;
    std::unordered_set<std::uint64_t> cells;
  };

  void DetectRayDrops(const std::vector<Eigen::Vector3d>& aligned,
                      const Eigen::Vector3d& origin_prior,
                      const std::vector<double>& h_prior,
                      const std::vector<std::uint8_t>& flat_mask,
                      const std::vector<Eigen::Vector3d>& local_route,
                      const std::vector<double>& local_arc,
                      const std::vector<std::uint8_t>& ground_mask,
                      double stamp_sec,
                      std::vector<Eigen::Vector3d>& exclusions_prior);

  void ApplyLandingHandoff(const std::vector<Eigen::Vector3d>& aligned,
                           const Eigen::Vector3d& body_map,
                           const Eigen::Vector3d& support_anchor,
                           const std::vector<RouteProjection>& proj,
                           const std::vector<double>& h_prior,
                           const std::vector<std::uint8_t>& blocked_prior,
                           const std::vector<std::uint8_t>& risers,
                           double body_lat_dist,
                           double stamp_sec,
                           FusionOutput& out);

  void ApplySpeckleFilter(const std::vector<Eigen::Vector3d>& aligned,
                          const Eigen::Vector3d& origin_prior,
                          double stamp_sec,
                          FusionOutput& out);

  const SurfacePlanner& planner_;
  FusionConfig cfg_;
  LocalPriorAligner aligner_;

  std::vector<Eigen::Vector3d> densified_route_;
  std::vector<Eigen::Vector3d> associated_route_;
  std::vector<double> route_arc_;
  double route_z_min_ = 0.0;
  double route_z_max_ = 0.0;
  double last_progress_s_ = -1.0;
  double last_stamp_ = -1.0;

  // Bounded landing-handoff temporal confirmation state.
  int landing_confirm_count_ = 0;
  double landing_last_stamp_ = -1.0;
  double landing_prev_dz_ = 0.0;
  Eigen::Vector3d landing_last_body_ = Eigen::Vector3d::Zero();

  std::unordered_map<std::uint64_t, RayVote> ray_votes_;
  std::deque<HistorySlice> scan_history_;
  std::deque<SpeckleSlice> speckle_history_;
};

}  // namespace tgs_core
