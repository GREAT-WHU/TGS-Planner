#include "tgs_core/c_api.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <exception>
#include <memory>
#include <string>
#include <vector>

#include "tgs_core/online_fusion.hpp"
#include "tgs_core/surface.hpp"
#include "tgs_core/surface_planner.hpp"

struct TgsPlannerHandle {
  std::unique_ptr<tgs_core::SurfacePlanner> planner;
};

struct TgsFusionHandle {
  std::unique_ptr<tgs_core::OnlineFusionEngine> engine;
};

namespace {

void CopyErr(const std::exception& e, char* buf, size_t len) {
  if (!buf || len == 0) return;
  std::snprintf(buf, len, "%s", e.what());
}

void CopyStr(const std::string& src, char* dst, size_t len) {
  if (!dst || len == 0) return;
  std::snprintf(dst, len, "%s", src.c_str());
}

tgs_core::PlanningPolicy ToPolicy(const TgsPolicyC* p) {
  tgs_core::PlanningPolicy pol;
  if (!p) return pol;
  pol.robot_radius = p->robot_radius;
  pol.height_tolerance = p->height_tolerance;
  pol.boundary_range = p->boundary_range;
  pol.boundary_weight = p->boundary_weight;
  if (p->max_expansions > 0) pol.max_expansions = p->max_expansions;
  if (p->time_budget_ms > 0.0) pol.time_budget_ms = p->time_budget_ms;
  return pol;
}

int CopyRoute(const std::vector<Eigen::Vector3d>& route, double* out_xyz, int32_t capacity) {
  if (route.empty()) return 0;
  if (!out_xyz || static_cast<int32_t>(route.size()) > capacity) return -1;
  for (std::size_t i = 0; i < route.size(); ++i) {
    out_xyz[3 * i + 0] = route[i].x();
    out_xyz[3 * i + 1] = route[i].y();
    out_xyz[3 * i + 2] = route[i].z();
  }
  return static_cast<int>(route.size());
}

}  // namespace

extern "C" {

int tgs_pack_v4_dir(const char* v4_dir, const char* output_tgs, const char* frame,
                    char* err_buf, size_t err_buf_len) {
  try {
    if (!v4_dir || !output_tgs) throw std::invalid_argument("Null path");
    auto surf = tgs_core::Surface::LoadV4Directory(v4_dir, frame ? frame : "map");
    surf.SaveTgsFile(output_tgs);
    return 0;
  } catch (const std::exception& e) {
    CopyErr(e, err_buf, err_buf_len);
    return -1;
  }
}

TgsPlannerHandle* tgs_planner_load(const char* map_path, const char* default_frame,
                                   char* err_buf, size_t err_buf_len) {
  try {
    if (!map_path) throw std::invalid_argument("Null map_path");
    auto surf = tgs_core::Surface::Load(map_path, default_frame ? default_frame : "map");
    auto* h = new TgsPlannerHandle();
    h->planner = std::make_unique<tgs_core::SurfacePlanner>(std::move(surf));
    return h;
  } catch (const std::exception& e) {
    CopyErr(e, err_buf, err_buf_len);
    return nullptr;
  }
}

void tgs_planner_free(TgsPlannerHandle* h) { delete h; }

int tgs_planner_info(const TgsPlannerHandle* h, TgsSurfaceInfo* out_info) {
  if (!h || !h->planner || !out_info) return -1;
  const auto& s = h->planner->surface();
  out_info->resolution = s.resolution;
  out_info->max_step = s.max_step;
  out_info->num_vertices = static_cast<uint32_t>(s.vertices.size());
  out_info->num_faces = static_cast<uint32_t>(s.faces.size());
  out_info->num_cells = static_cast<uint32_t>(s.cells.size());
  out_info->num_links = static_cast<uint32_t>(s.links.size());
  CopyStr(s.frame, out_info->frame, sizeof(out_info->frame));
  return 0;
}

void tgs_planner_prewarm(TgsPlannerHandle* h, const TgsPolicyC* policy) {
  if (!h || !h->planner) return;
  try {
    h->planner->PrewarmClearance(ToPolicy(policy));
  } catch (...) {
  }
}

int tgs_planner_copy_mesh(const TgsPlannerHandle* h, double* vertices, uint32_t* faces,
                          uint8_t* traversable) {
  if (!h || !h->planner) return -1;
  const auto& s = h->planner->surface();
  if (vertices) {
    for (std::size_t i = 0; i < s.vertices.size(); ++i) {
      vertices[3 * i + 0] = s.vertices[i].x();
      vertices[3 * i + 1] = s.vertices[i].y();
      vertices[3 * i + 2] = s.vertices[i].z();
    }
  }
  if (faces || traversable) {
    for (std::size_t i = 0; i < s.faces.size(); ++i) {
      if (faces) {
        faces[3 * i + 0] = s.faces[i].vertices[0];
        faces[3 * i + 1] = s.faces[i].vertices[1];
        faces[3 * i + 2] = s.faces[i].vertices[2];
      }
      if (traversable) {
        traversable[i] = s.faces[i].IsTraversable() ? 1U : 0U;
      }
    }
  }
  return 0;
}

int tgs_planner_query_batch(const TgsPlannerHandle* h, const double* xyz, int32_t n,
                            double tol, double* out_z, int32_t* out_cell_ids) {
  if (!h || !h->planner || !xyz || n < 0 || !out_z) return -1;
  for (int32_t i = 0; i < n; ++i) {
    const auto hit = h->planner->Query(
        Eigen::Vector3d(xyz[3 * i + 0], xyz[3 * i + 1], xyz[3 * i + 2]), tol);
    out_z[i] = hit.traversable ? hit.z : std::numeric_limits<double>::quiet_NaN();
    if (out_cell_ids) out_cell_ids[i] = hit.traversable ? hit.cell_id : -1;
  }
  return n;
}

int tgs_planner_query_all_heights(const TgsPlannerHandle* h, double x, double y,
                                  double* out_z, int32_t max_z) {
  if (!h || !h->planner || !out_z || max_z <= 0) return -1;
  const auto zs = h->planner->QueryAllHeights(x, y);
  const int cnt = std::min(static_cast<int>(zs.size()), max_z);
  for (int i = 0; i < cnt; ++i) out_z[i] = zs[i];
  return cnt;
}

double tgs_planner_edge_cost(TgsPlannerHandle* h, const double a[3], const double b[3],
                             const TgsPolicyC* policy) {
  if (!h || !h->planner || !a || !b) return std::numeric_limits<double>::infinity();
  try {
    return h->planner->CheckEdgeCost(Eigen::Vector3d(a[0], a[1], a[2]),
                                     Eigen::Vector3d(b[0], b[1], b[2]), ToPolicy(policy));
  } catch (...) {
    return std::numeric_limits<double>::infinity();
  }
}

int tgs_planner_plan(TgsPlannerHandle* h, const double start[3], const double goal[3],
                     const TgsPolicyC* policy, double* out_xyz, int32_t capacity) {
  if (!h || !h->planner || !start || !goal) return -1;
  try {
    const auto route = h->planner->Plan(Eigen::Vector3d(start[0], start[1], start[2]),
                                        Eigen::Vector3d(goal[0], goal[1], goal[2]),
                                        ToPolicy(policy));
    return CopyRoute(route, out_xyz, capacity);
  } catch (...) {
    return -1;
  }
}

int tgs_planner_plan_region(TgsPlannerHandle* h, const double start[3], const double goal[3],
                            double max_xy, double max_z, int32_t max_candidates,
                            const TgsPolicyC* policy, double* out_xyz, int32_t capacity) {
  if (!h || !h->planner || !start || !goal) return -1;
  try {
    const auto route = h->planner->PlanInGoalRegion(
        Eigen::Vector3d(start[0], start[1], start[2]),
        Eigen::Vector3d(goal[0], goal[1], goal[2]),
        max_xy, max_z, ToPolicy(policy), nullptr, max_candidates > 0 ? max_candidates : 8);
    return CopyRoute(route, out_xyz, capacity);
  } catch (...) {
    return -1;
  }
}

int tgs_planner_plan_fallback(TgsPlannerHandle* h, const double start[3], const double goal[3],
                              const TgsPolicyC* policy, double min_fallback_radius,
                              double* out_used_radius, double* out_xyz, int32_t capacity) {
  if (!h || !h->planner || !start || !goal) return -1;
  try {
    double used_r = 0.0;
    const auto route = h->planner->PlanWithFallback(
        Eigen::Vector3d(start[0], start[1], start[2]),
        Eigen::Vector3d(goal[0], goal[1], goal[2]),
        ToPolicy(policy), min_fallback_radius, &used_r);
    if (out_used_radius) *out_used_radius = used_r;
    return CopyRoute(route, out_xyz, capacity);
  } catch (...) {
    return -1;
  }
}

int tgs_planner_diagnose(TgsPlannerHandle* h, const double start[3], const double goal[3],
                         const TgsPolicyC* policy, TgsDiagC* out_diag,
                         double* out_xyz, int32_t capacity) {
  if (!h || !h->planner || !start || !goal || !out_diag) return -1;
  try {
    const auto d = h->planner->Diagnose(Eigen::Vector3d(start[0], start[1], start[2]),
                                        Eigen::Vector3d(goal[0], goal[1], goal[2]),
                                        ToPolicy(policy));
    out_diag->ok = d.ok ? 1 : 0;
    out_diag->point_path_exists = d.point_path_exists ? 1 : 0;
    out_diag->start_z = d.start.z;
    out_diag->start_clearance = d.start.clearance;
    out_diag->goal_z = d.goal.z;
    out_diag->goal_clearance = d.goal.clearance;
    out_diag->plan_ms = d.plan_ms;
    CopyStr(d.status, out_diag->status, sizeof(out_diag->status));
    CopyStr(d.start.status, out_diag->start_status, sizeof(out_diag->start_status));
    CopyStr(d.goal.status, out_diag->goal_status, sizeof(out_diag->goal_status));
    if (out_xyz && capacity > 0 && !d.route.empty()) {
      return CopyRoute(d.route, out_xyz, capacity);
    }
    return static_cast<int>(d.route.size());
  } catch (...) {
    return -1;
  }
}

int tgs_planner_suggest_contact(TgsPlannerHandle* h, const double query[3],
                                double max_xy, double max_z, const TgsPolicyC* policy,
                                double out_xyz[3]) {
  if (!h || !h->planner || !query || !out_xyz) return -1;
  try {
    Eigen::Vector3d sug;
    if (!h->planner->SuggestContact(Eigen::Vector3d(query[0], query[1], query[2]),
                                    max_xy, max_z, ToPolicy(policy), sug)) {
      return 0;
    }
    out_xyz[0] = sug.x();
    out_xyz[1] = sug.y();
    out_xyz[2] = sug.z();
    return 1;
  } catch (...) {
    return -1;
  }
}

int tgs_planner_resolve_goal(TgsPlannerHandle* h, const double query[3],
                             double max_snap_z, const TgsPolicyC* policy,
                             int32_t is_2d, double hint_z,
                             double out_xyz[3], char* out_status, size_t status_len) {
  if (!h || !h->planner || !query || !out_xyz) return -1;
  try {
    const auto r = h->planner->ResolveGoal(
        Eigen::Vector3d(query[0], query[1], query[2]), max_snap_z,
        ToPolicy(policy), is_2d != 0, hint_z);
    out_xyz[0] = r.resolved.x();
    out_xyz[1] = r.resolved.y();
    out_xyz[2] = r.resolved.z();
    CopyStr(r.status, out_status, status_len);
    return r.ok ? 1 : 0;
  } catch (...) {
    return -1;
  }
}

TgsFusionConfigC tgs_fusion_default_config(void) {
  tgs_core::FusionConfig d;
  TgsFusionConfigC c{};
  c.base_height = d.base_height;
  c.tau_p = d.tau_p;
  c.tau_obs = d.tau_obs;
  c.low_obs_max_height = d.low_obs_max_height;
  c.svd_lateral_limit = d.svd_lateral_limit;
  c.r_ray = d.r_ray;
  c.ray_min_rays_per_cell = d.ray_min_rays_per_cell;
  c.ray_min_confirm_frames = d.ray_min_confirm_frames;
  c.enable_ray_drops = d.enable_ray_drops ? 1 : 0;
  c.riser_history_frames = d.riser_history_frames;
  c.enable_landing_handoff = d.enable_landing_handoff ? 1 : 0;
  c.align_inlier_threshold = d.align.inlier_threshold;
  c.align_max_tilt_deg = d.align.max_tilt_deg;
  c.align_max_abs_bz = d.align.max_abs_bz;
  return c;
}

TgsFusionHandle* tgs_fusion_create(const TgsPlannerHandle* planner, const TgsFusionConfigC* cfg) {
  if (!planner || !planner->planner) return nullptr;
  try {
    tgs_core::FusionConfig fcfg;
    if (cfg) {
      fcfg.base_height = cfg->base_height;
      fcfg.tau_p = cfg->tau_p;
      fcfg.tau_obs = cfg->tau_obs;
      fcfg.low_obs_max_height = cfg->low_obs_max_height;
      fcfg.svd_lateral_limit = cfg->svd_lateral_limit;
      fcfg.r_ray = cfg->r_ray;
      fcfg.ray_min_rays_per_cell = cfg->ray_min_rays_per_cell;
      fcfg.ray_min_confirm_frames = cfg->ray_min_confirm_frames;
      fcfg.enable_ray_drops = cfg->enable_ray_drops != 0;
      fcfg.riser_history_frames = cfg->riser_history_frames;
      fcfg.enable_landing_handoff = cfg->enable_landing_handoff != 0;
      fcfg.align.inlier_threshold = cfg->align_inlier_threshold;
      fcfg.align.max_tilt_deg = cfg->align_max_tilt_deg;
      fcfg.align.max_abs_bz = cfg->align_max_abs_bz;
    }
    auto* fh = new TgsFusionHandle();
    fh->engine = std::make_unique<tgs_core::OnlineFusionEngine>(*planner->planner, fcfg);
    return fh;
  } catch (...) {
    return nullptr;
  }
}

void tgs_fusion_free(TgsFusionHandle* f) { delete f; }

void tgs_fusion_reset(TgsFusionHandle* f) {
  if (f && f->engine) f->engine->ResetState();
}

int tgs_fusion_set_route(TgsFusionHandle* f, const double* support_route_xyz, int32_t n_pts) {
  if (!f || !f->engine || !support_route_xyz || n_pts < 2) return -1;
  try {
    std::vector<Eigen::Vector3d> route;
    route.reserve(static_cast<std::size_t>(n_pts));
    for (int32_t i = 0; i < n_pts; ++i) {
      route.emplace_back(support_route_xyz[3 * i + 0],
                         support_route_xyz[3 * i + 1],
                         support_route_xyz[3 * i + 2]);
    }
    f->engine->SetRoute(route);
    return 0;
  } catch (...) {
    return -1;
  }
}

int tgs_fusion_update(TgsFusionHandle* f, const double* cloud_xyz, int32_t n_pts,
                      const double body_xyz[3], const double sensor_origin_xyz[3],
                      double stamp_sec, uint8_t* out_support_mask, uint8_t* out_low_mask,
                      double* out_exclusions_xyz, int32_t max_exclusions,
                      double* out_reference_xyz, int32_t max_reference,
                      TgsFusionResultC* out_result) {
  if (!f || !f->engine || !cloud_xyz || n_pts < 0 || !body_xyz || !sensor_origin_xyz) return -1;
  try {
    std::vector<Eigen::Vector3d> pts;
    pts.reserve(static_cast<std::size_t>(n_pts));
    for (int32_t i = 0; i < n_pts; ++i) {
      pts.emplace_back(cloud_xyz[3 * i + 0], cloud_xyz[3 * i + 1], cloud_xyz[3 * i + 2]);
    }
    const auto out = f->engine->Update(
        pts, Eigen::Vector3d(body_xyz[0], body_xyz[1], body_xyz[2]),
        Eigen::Vector3d(sensor_origin_xyz[0], sensor_origin_xyz[1], sensor_origin_xyz[2]),
        stamp_sec);
    if (out_support_mask && n_pts > 0) {
      std::memcpy(out_support_mask, out.support_mask.data(), static_cast<std::size_t>(n_pts));
    }
    if (out_low_mask && n_pts > 0) {
      std::memcpy(out_low_mask, out.low_obstacle_mask.data(), static_cast<std::size_t>(n_pts));
    }
    const int n_ex = std::min(static_cast<int>(out.exclusions_odom.size()), std::max(0, max_exclusions));
    if (out_exclusions_xyz) {
      for (int i = 0; i < n_ex; ++i) {
        out_exclusions_xyz[3 * i + 0] = out.exclusions_odom[i].x();
        out_exclusions_xyz[3 * i + 1] = out.exclusions_odom[i].y();
        out_exclusions_xyz[3 * i + 2] = out.exclusions_odom[i].z();
      }
    }
    const int n_ref = std::min(static_cast<int>(out.reference_odom.size()), std::max(0, max_reference));
    if (out_reference_xyz) {
      for (int i = 0; i < n_ref; ++i) {
        out_reference_xyz[3 * i + 0] = out.reference_odom[i].x();
        out_reference_xyz[3 * i + 1] = out.reference_odom[i].y();
        out_reference_xyz[3 * i + 2] = out.reference_odom[i].z();
      }
    }
    if (out_result) {
      out_result->bz = out.align.bz;
      out_result->gx = out.align.gx;
      out_result->gy = out.align.gy;
      out_result->tilt_deg = out.align.tilt_deg;
      out_result->clean_cells = out.align.clean_cells;
      out_result->inliers = out.align.inliers;
      out_result->inlier_ratio = out.align.inlier_ratio;
      out_result->mad = out.align.mad;
      out_result->prior_hits = out.prior_hits;
      out_result->ground_hits = out.ground_hits;
      out_result->obstacle_hits = out.obstacle_hits;
      out_result->low_obstacle_hits = out.low_obstacle_hits;
      out_result->riser_hits = out.riser_hits;
      out_result->landing_handoff_hits = out.landing_handoff_hits;
      out_result->landing_handoff_active = out.landing_handoff_active ? 1 : 0;
      out_result->landing_handoff_dz = out.landing_handoff_dz;
      out_result->on_non_flat = out.on_non_flat ? 1 : 0;
      out_result->num_exclusions = n_ex;
      out_result->num_reference = n_ref;
      out_result->compute_ms = out.compute_ms;
      CopyStr(out.align.mode, out_result->align_mode, sizeof(out_result->align_mode));
    }
    return 0;
  } catch (...) {
    return -1;
  }
}

}  // extern "C"
