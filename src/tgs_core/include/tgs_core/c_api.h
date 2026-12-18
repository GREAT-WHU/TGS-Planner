#pragma once

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct TgsPlannerHandle TgsPlannerHandle;
typedef struct TgsFusionHandle TgsFusionHandle;

typedef struct {
  double resolution;
  double max_step;
  uint32_t num_vertices;
  uint32_t num_faces;
  uint32_t num_cells;
  uint32_t num_links;
  char frame[64];
} TgsSurfaceInfo;

typedef struct {
  double robot_radius;
  double height_tolerance;
  double boundary_range;
  double boundary_weight;
  int32_t max_expansions;
  double time_budget_ms;
} TgsPolicyC;

typedef struct {
  int32_t ok;
  int32_t point_path_exists;
  double start_z;
  double start_clearance;
  double goal_z;
  double goal_clearance;
  double plan_ms;
  char status[48];
  char start_status[48];
  char goal_status[48];
} TgsDiagC;

typedef struct {
  double base_height;
  double tau_p;
  double tau_obs;
  double low_obs_max_height;
  double svd_lateral_limit;
  double r_ray;
  int32_t ray_min_rays_per_cell;
  int32_t ray_min_confirm_frames;
  int32_t enable_ray_drops;
  int32_t riser_history_frames;
  int32_t enable_landing_handoff;
  double align_inlier_threshold;
  double align_max_tilt_deg;
  double align_max_abs_bz;
} TgsFusionConfigC;

typedef struct {
  double bz;
  double gx;
  double gy;
  double tilt_deg;
  int32_t clean_cells;
  int32_t inliers;
  double inlier_ratio;
  double mad;
  int32_t prior_hits;
  int32_t ground_hits;
  int32_t obstacle_hits;
  int32_t low_obstacle_hits;
  int32_t riser_hits;
  int32_t landing_handoff_hits;
  int32_t landing_handoff_active;
  double landing_handoff_dz;
  int32_t on_non_flat;
  int32_t num_exclusions;
  int32_t num_reference;
  double compute_ms;
  char align_mode[32];
} TgsFusionResultC;

// Pack a v4 mapper output directory into compact .tgs file. Returns 0 on success.
int tgs_pack_v4_dir(const char* v4_dir, const char* output_tgs, const char* frame,
                    char* err_buf, size_t err_buf_len);

// Planner lifecycle & metadata.
TgsPlannerHandle* tgs_planner_load(const char* map_path, const char* default_frame,
                                   char* err_buf, size_t err_buf_len);
void tgs_planner_free(TgsPlannerHandle* h);
int tgs_planner_info(const TgsPlannerHandle* h, TgsSurfaceInfo* out_info);
void tgs_planner_prewarm(TgsPlannerHandle* h, const TgsPolicyC* policy);

// Copy surface mesh arrays for visualization/export.
// vertices: num_vertices*3 doubles; faces: num_faces*3 uint32; traversable: num_faces uint8.
int tgs_planner_copy_mesh(const TgsPlannerHandle* h, double* vertices, uint32_t* faces,
                          uint8_t* traversable);

// Batch queries.
int tgs_planner_query_batch(const TgsPlannerHandle* h, const double* xyz, int32_t n,
                            double tol, double* out_z, int32_t* out_cell_ids);
int tgs_planner_query_all_heights(const TgsPlannerHandle* h, double x, double y,
                                  double* out_z, int32_t max_z);

// Edge verification, planning, goal-region planning, fallback planning, and diagnostics.
double tgs_planner_edge_cost(TgsPlannerHandle* h, const double a[3], const double b[3],
                             const TgsPolicyC* policy);
int tgs_planner_plan(TgsPlannerHandle* h, const double start[3], const double goal[3],
                     const TgsPolicyC* policy, double* out_xyz, int32_t capacity);
int tgs_planner_plan_region(TgsPlannerHandle* h, const double start[3], const double goal[3],
                            double max_xy, double max_z, int32_t max_candidates,
                            const TgsPolicyC* policy, double* out_xyz, int32_t capacity);
int tgs_planner_plan_fallback(TgsPlannerHandle* h, const double start[3], const double goal[3],
                              const TgsPolicyC* policy, double min_fallback_radius,
                              double* out_used_radius, double* out_xyz, int32_t capacity);
int tgs_planner_diagnose(TgsPlannerHandle* h, const double start[3], const double goal[3],
                         const TgsPolicyC* policy, TgsDiagC* out_diag,
                         double* out_xyz, int32_t capacity);
int tgs_planner_suggest_contact(TgsPlannerHandle* h, const double query[3],
                                double max_xy, double max_z, const TgsPolicyC* policy,
                                double out_xyz[3]);
int tgs_planner_resolve_goal(TgsPlannerHandle* h, const double query[3],
                             double max_snap_z, const TgsPolicyC* policy,
                             int32_t is_2d, double hint_z,
                             double out_xyz[3], char* out_status, size_t status_len);

// Online Fusion (Paper Sec. IV-B, Eqs. 11-13) backed by C++17 + OpenMP.
TgsFusionConfigC tgs_fusion_default_config(void);
TgsFusionHandle* tgs_fusion_create(const TgsPlannerHandle* planner, const TgsFusionConfigC* cfg);
void tgs_fusion_free(TgsFusionHandle* f);
void tgs_fusion_reset(TgsFusionHandle* f);
int tgs_fusion_set_route(TgsFusionHandle* f, const double* support_route_xyz, int32_t n_pts);
int tgs_fusion_update(TgsFusionHandle* f, const double* cloud_xyz, int32_t n_pts,
                      const double body_xyz[3], const double sensor_origin_xyz[3],
                      double stamp_sec, uint8_t* out_support_mask, uint8_t* out_low_mask,
                      double* out_exclusions_xyz, int32_t max_exclusions,
                      double* out_reference_xyz, int32_t max_reference,
                      TgsFusionResultC* out_result);

#ifdef __cplusplus
}
#endif
