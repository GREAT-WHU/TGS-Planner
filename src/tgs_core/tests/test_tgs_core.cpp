#include "tgs_core/c_api.h"
#include "tgs_core/online_fusion.hpp"
#include "tgs_core/surface.hpp"
#include "tgs_core/surface_planner.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <vector>

#define TGS_CHECK(cond)                                                               \
  do {                                                                                \
    if (!(cond)) {                                                                    \
      std::cerr << "CHECK FAILED at line " << __LINE__ << ": " << #cond << std::endl; \
      std::exit(1);                                                                   \
    }                                                                                 \
  } while (0)

namespace {

tgs_core::Surface MakeSyntheticStairSurface() {
  tgs_core::Surface s;
  s.resolution = 0.10;
  s.max_step = 0.22;
  s.frame = "map";

  auto height_at = [](int gx) -> double {
    if (gx < 30) return 0.0;
    if (gx < 33) return 0.16;
    if (gx < 36) return 0.32;
    if (gx < 39) return 0.48;
    return 0.64;
  };

  std::vector<std::vector<int>> grid_id(80, std::vector<int>(20, -1));
  for (int gx = 0; gx < 80; ++gx) {
    for (int gy = 0; gy < 20; ++gy) {
      if (gx >= 48 && gx <= 56 && gy <= 5) continue;  // Drop-off void far after stairs
      const double z = height_at(gx);
      const std::uint32_t v0 = static_cast<std::uint32_t>(s.vertices.size());
      const double x0 = gx * s.resolution;
      const double y0 = gy * s.resolution;
      s.vertices.emplace_back(x0, y0, z);
      s.vertices.emplace_back(x0 + s.resolution, y0, z);
      s.vertices.emplace_back(x0 + s.resolution, y0 + s.resolution, z);
      s.vertices.emplace_back(x0, y0 + s.resolution, z);

      const std::uint32_t cid = static_cast<std::uint32_t>(s.cells.size());
      grid_id[gx][gy] = static_cast<int>(cid);
      s.cells.push_back({gx, gy, 0, 1});
      s.faces.push_back({{v0, v0 + 1, v0 + 2}, cid, 0, 0});
      s.faces.push_back({{v0, v0 + 2, v0 + 3}, cid, 0, 0});
    }
  }

  for (int gx = 0; gx < 80; ++gx) {
    for (int gy = 0; gy < 20; ++gy) {
      const int a = grid_id[gx][gy];
      if (a < 0) continue;
      for (auto [dx, dy] : std::array<std::pair<int, int>, 2>{{{1, 0}, {0, 1}}}) {
        const int nx = gx + dx, ny = gy + dy;
        if (nx >= 80 || ny >= 20) continue;
        const int b = grid_id[nx][ny];
        if (b < 0) continue;
        const double dz = std::abs(height_at(nx) - height_at(gx));
        if (dz <= s.max_step + 1e-6) {
          s.links.push_back({static_cast<std::uint32_t>(a),
                             static_cast<std::uint32_t>(b), dz > 1e-6 ? 1U : 0U});
        }
      }
    }
  }
  s.Validate();
  return s;
}

}  // namespace

int main() {
  using namespace tgs_core;

  // 1. Surface .tgs roundtrip + CRC verification.
  Surface s = MakeSyntheticStairSurface();
  const std::string tmp = "/tmp/tgs_core_test_map.tgs";
  s.SaveTgsFile(tmp);
  Surface loaded = Surface::LoadTgsFile(tmp);
  std::remove(tmp.c_str());
  TGS_CHECK(loaded.vertices.size() == s.vertices.size());
  TGS_CHECK(loaded.faces.size() == s.faces.size());
  TGS_CHECK(loaded.links.size() == s.links.size());
  std::cout << "[PASS] Surface .tgs roundtrip & validation\n";

  // 2. Boundary-aware multi-level planning (Eqs. 9-10).
  SurfacePlanner planner(std::move(loaded));
  PlanningPolicy pol;
  planner.PrewarmClearance(pol);
  const auto path = planner.Plan({0.5, 1.0, 0.0}, {7.0, 1.0, 0.64}, pol);
  TGS_CHECK(path.size() >= 2);
  TGS_CHECK(std::abs(path.front().z() - 0.0) < 1e-6);
  TGS_CHECK(std::abs(path.back().z() - 0.64) < 1e-6);
  for (const auto& wp : SurfacePlanner::DensifyPath(path, 0.10)) {
    if (wp.x() >= 4.7 && wp.x() <= 5.7) {
      TGS_CHECK(wp.y() > 0.90);
    }
  }
  TGS_CHECK(!std::isfinite(planner.CheckEdgeCost({4.5, 0.3, 0.64}, {5.9, 0.3, 0.64}, pol)));
  std::cout << "[PASS] Boundary-aware multi-level planning & void rejection (waypoints=" << path.size() << ")\n";

  // 3. Online fusion: 3-DoF drift recovery + low-box isolation + pit detection (Eqs. 11-13).
  FusionConfig fcfg;
  fcfg.base_height = 0.48;
  fcfg.riser_history_frames = 1;
  fcfg.ray_min_rays_per_cell = 2;
  fcfg.ray_min_confirm_frames = 3;
  OnlineFusionEngine engine(planner, fcfg);
  engine.SetRoute(path);

  const Eigen::Vector3d body(1.2, 1.0, 0.48);
  const Eigen::Vector3d sensor(1.2, 1.0, 0.48);
  const double drift_bz = 0.06;
  const double drift_gx = 0.035;

  std::vector<Eigen::Vector3d> cloud;
  std::vector<int> labels;
  for (double x = 0.2; x <= 2.8; x += 0.06) {
    for (double y = 0.2; y <= 1.8; y += 0.06) {
      const double dz = drift_bz + drift_gx * (x - body.x());
      if (x >= 1.90 && x <= 2.20 && y >= 0.85 && y <= 1.15) {
        cloud.emplace_back(x, y, 0.15 + dz);
        labels.push_back(1);
      } else if (x >= 2.45 && x <= 2.75 && y >= 0.85 && y <= 1.15) {
        cloud.emplace_back(x, y, -0.35 + dz);
        labels.push_back(2);
      } else {
        cloud.emplace_back(x, y, 0.0 + dz);
        labels.push_back(0);
      }
    }
  }

  FusionOutput out;
  for (int f = 0; f < 4; ++f) {
    out = engine.Update(cloud, body, sensor, 10.0 + 0.1 * f);
  }
  TGS_CHECK(out.align.mode == "3dof");
  TGS_CHECK(std::abs(out.align.bz - drift_bz) < 0.015);
  TGS_CHECK(std::abs(out.align.gx - drift_gx) < 0.010);

  int g_ok = 0, g_tot = 0, box_obs = 0, box_tot = 0;
  for (std::size_t i = 0; i < cloud.size(); ++i) {
    if (labels[i] == 0) {
      ++g_tot;
      g_ok += out.support_mask[i];
    } else if (labels[i] == 1) {
      ++box_tot;
      box_obs += (out.support_mask[i] == 0);
    }
  }
  const double g_recall = static_cast<double>(g_ok) / g_tot;
  const double box_recall = static_cast<double>(box_obs) / box_tot;
  TGS_CHECK(g_recall > 0.98);
  TGS_CHECK(box_recall > 0.98);
  TGS_CHECK(!out.exclusions_odom.empty());
  std::cout << "[PASS] 3-DoF drift alignment (bz=" << out.align.bz << ", gx=" << out.align.gx
            << "), ground_recall=" << g_recall << ", box_recall=" << box_recall
            << ", pit_exclusions=" << out.exclusions_odom.size()
            << ", compute_ms=" << out.compute_ms << "\n";

  // 4. Verify non-flat stairs: straight path across stairs, treads + verified risers retained, 0 false pits.
  const std::vector<Eigen::Vector3d> stair_route = {
      {1.5, 1.0, 0.0}, {2.95, 1.0, 0.0}, {3.15, 1.0, 0.16},
      {3.45, 1.0, 0.32}, {3.75, 1.0, 0.48}, {4.15, 1.0, 0.64}, {4.6, 1.0, 0.64}};
  engine.SetRoute(stair_route);
  const Eigen::Vector3d stair_body(3.1, 1.0, 0.16 + 0.48);
  const Eigen::Vector3d stair_sensor(3.1, 1.0, 0.16 + 0.48);
  std::vector<Eigen::Vector3d> stair_cloud;
  auto h_stair = [](double x) {
    if (x < 3.0) return 0.0;
    if (x < 3.3) return 0.16;
    if (x < 3.6) return 0.32;
    if (x < 3.9) return 0.48;
    return 0.64;
  };
  for (double x = 2.0; x <= 4.4; x += 0.05) {
    for (double y = 0.3; y <= 1.7; y += 0.05) {
      stair_cloud.emplace_back(x, y, h_stair(x));
    }
  }
  for (double rx : {3.0, 3.3, 3.6, 3.9}) {
    const double z_lo = h_stair(rx - 0.02);
    const double z_hi = h_stair(rx + 0.02);
    for (double y = 0.35; y <= 1.65; y += 0.05) {
      for (double z = z_lo + 0.02; z < z_hi; z += 0.03) {
        stair_cloud.emplace_back(rx, y, z);
      }
    }
  }
  FusionOutput sout;
  for (int f = 0; f < 4; ++f) {
    sout = engine.Update(stair_cloud, stair_body, stair_sensor, 20.0 + 0.1 * f);
  }
  const double stair_keep = static_cast<double>(sout.ground_hits) / stair_cloud.size();
  std::cout << "  stair_diag: on_non_flat=" << sout.on_non_flat
            << " keep=" << stair_keep << " riser_hits=" << sout.riser_hits
            << " false_pits=" << sout.exclusions_odom.size()
            << " compute_ms=" << sout.compute_ms << "\n";
  TGS_CHECK(sout.on_non_flat);
  TGS_CHECK(sout.riser_hits > 50);
  TGS_CHECK(sout.exclusions_odom.empty());
  TGS_CHECK(stair_keep > 0.90);
  std::cout << "[PASS] Stair tread+riser fusion\n";

  // 5. FootprintPatch partial-cell boundary clearance, Diagnose, PlanInGoalRegion, QueryAllHeights.
  {
    // Build a narrow 5-cell-wide strip (full cells y=1..3 -> 0.30m wide) flanked by explicitly linked
    // half-width partial cells on y=0 and y=4 (0.05m fringe each side -> total 0.40m real support).
    Surface narrow;
    narrow.resolution = 0.10;
    narrow.max_step = 0.22;
    narrow.frame = "map";
    std::vector<std::vector<int>> cid(20, std::vector<int>(5, -1));
    for (int gx = 0; gx < 20; ++gx) {
      for (int gy = 0; gy < 5; ++gy) {
        const double x0 = gx * 0.10, x1 = x0 + 0.10;
        double y0 = gy * 0.10, y1 = y0 + 0.10;
        if (gy == 0) y0 = 0.05;      // Partial cell covering [0.05, 0.10] (connected to y=1 at y=0.10)
        if (gy == 4) y1 = 0.45;      // Partial cell covering [0.40, 0.45] (connected to y=3 at y=0.40)
        const std::uint32_t v0 = static_cast<std::uint32_t>(narrow.vertices.size());
        narrow.vertices.emplace_back(x0, y0, 0.0);
        narrow.vertices.emplace_back(x1, y0, 0.0);
        narrow.vertices.emplace_back(x1, y1, 0.0);
        narrow.vertices.emplace_back(x0, y1, 0.0);
        const std::uint32_t id = static_cast<std::uint32_t>(narrow.cells.size());
        cid[gx][gy] = static_cast<int>(id);
        narrow.cells.push_back({gx, gy, 0, 1});
        narrow.faces.push_back({{v0, v0 + 1, v0 + 2}, id, 0, 0});
        narrow.faces.push_back({{v0, v0 + 2, v0 + 3}, id, 0, 0});
      }
    }
    for (int gx = 0; gx < 20; ++gx) {
      for (int gy = 0; gy < 5; ++gy) {
        if (gx + 1 < 20) narrow.links.push_back({static_cast<std::uint32_t>(cid[gx][gy]),
                                                 static_cast<std::uint32_t>(cid[gx + 1][gy]), 0});
        if (gy + 1 < 5) narrow.links.push_back({static_cast<std::uint32_t>(cid[gx][gy]),
                                                static_cast<std::uint32_t>(cid[gx][gy + 1]), 0});
      }
    }
    SurfacePlanner np(std::move(narrow));
    PlanningPolicy npol;
    npol.robot_radius = 0.19;  // Needs > 0.15m (full cells only) and <= 0.20m (with FootprintPatch fringe!).
    const auto d_ok = np.Diagnose({0.35, 0.25, 0.0}, {1.65, 0.25, 0.0}, npol);
    TGS_CHECK(d_ok.ok && d_ok.status == "ok");
    // Radius 0.22m exceeds real 0.20m half-width -> must fail with footprint_search_failed or insufficient_clearance!
    PlanningPolicy ntoo = npol;
    ntoo.robot_radius = 0.22;
    const auto d_fail = np.Diagnose({0.35, 0.25, 0.0}, {1.65, 0.25, 0.0}, ntoo);
    TGS_CHECK(!d_fail.ok && d_fail.status == "insufficient_clearance");
    // Goal-region search recovers an edge-placed goal without shrinking radius.
    Eigen::Vector3d actual_goal;
    const auto reg = np.PlanInGoalRegion({0.35, 0.25, 0.0}, {1.65, 0.15, 0.0}, 0.20, 0.10, npol, &actual_goal);
    TGS_CHECK(reg.size() >= 2 && std::abs(actual_goal.y() - 0.25) <= 0.06);
    const auto zs = np.QueryAllHeights(0.55, 0.25);
    TGS_CHECK(zs.size() == 1 && std::abs(zs[0]) < 1e-6);
    std::cout << "[PASS] FootprintPatch partial-cell clearance, Diagnose & PlanInGoalRegion\n";
  }

  // 6. C ABI roundtrip (planner + online fusion).
  {
    const std::string tmp2 = "/tmp/tgs_c_api_test.tgs";
    s.SaveTgsFile(tmp2);
    char err[256] = {0};
    TgsPlannerHandle* ph = tgs_planner_load(tmp2.c_str(), "map", err, sizeof(err));
    std::remove(tmp2.c_str());
    TGS_CHECK(ph != nullptr);
    TgsSurfaceInfo info{};
    TGS_CHECK(tgs_planner_info(ph, &info) == 0 && info.num_cells == s.cells.size());
    TgsPolicyC cpol{0.30, 0.16, 0.60, 2.0, 80000, 800.0};
    tgs_planner_prewarm(ph, &cpol);
    double st[3] = {0.5, 1.0, 0.0}, gl[3] = {7.0, 1.0, 0.64};
    double route_buf[256 * 3];
    const int nwp = tgs_planner_plan(ph, st, gl, &cpol, route_buf, 256);
    TGS_CHECK(nwp >= 2);
    TgsFusionConfigC fcfg_c = tgs_fusion_default_config();
    TgsFusionHandle* fh = tgs_fusion_create(ph, &fcfg_c);
    TGS_CHECK(fh != nullptr);
    TGS_CHECK(tgs_fusion_set_route(fh, route_buf, nwp) == 0);
    std::vector<double> cxyz;
    for (const auto& p : cloud) {
      cxyz.push_back(p.x()); cxyz.push_back(p.y()); cxyz.push_back(p.z());
    }
    std::vector<uint8_t> sm(cloud.size(), 0), lm(cloud.size(), 0);
    double ex_buf[256 * 3], ref_buf[512 * 3];
    TgsFusionResultC fres{};
    double b[3] = {body.x(), body.y(), body.z()};
    double so[3] = {sensor.x(), sensor.y(), sensor.z()};
    TGS_CHECK(tgs_fusion_update(fh, cxyz.data(), static_cast<int32_t>(cloud.size()), b, so, 10.0,
                                sm.data(), lm.data(), ex_buf, 256, ref_buf, 512, &fres) == 0);
    TGS_CHECK(fres.ground_hits > 100 && fres.num_reference >= 2);
    tgs_fusion_free(fh);
    tgs_planner_free(ph);
    std::cout << "[PASS] C ABI planner + OnlineFusionEngine (nwp=" << nwp
              << ", ground=" << fres.ground_hits << ", ms=" << fres.compute_ms << ")\n";
  }

  // 7. Bounded Multi-Level Landing Handoff + Elevated Low-Box Immunity (6/8/12/18/30 cm) + Bimodal Rejection.
  {
    // Reuse two-level surface `s` (lower z=0.0, stairs x=2.5..4.1, upper landing z=0.64 at x=4.1..8.0).
    // Simulate a degraded map whose route endpoint was vertically snapped 26 cm lower (z_ref=0.38 m)
    // while the real upper landing in the .tgs map sits at z=0.64 m.
    std::vector<Eigen::Vector3d> snapped_route = {
        {0.5, 1.0, 0.0}, {2.5, 1.0, 0.0}, {3.3, 1.0, 0.32}, {4.5, 1.0, 0.38}, {6.0, 1.0, 0.38}
    };
    FusionConfig lh_cfg;
    lh_cfg.enable_landing_handoff = true;
    OnlineFusionEngine lh_eng(planner, lh_cfg);
    lh_eng.SetRoute(snapped_route);

    // Build realistic upper-landing cloud (z = 0.64 + 0.02 m slight drift) + 5 elevated boxes (6, 8, 12, 18, 30 cm).
    std::vector<Eigen::Vector3d> ucloud;
    std::vector<int> box_idx;
    const double dz_drift = 0.02;
    for (double x = 4.25; x <= 6.85; x += 0.08) {
      for (double y = 0.25; y <= 1.75; y += 0.08) {
        ucloud.emplace_back(x, y, 0.64 + dz_drift);
      }
    }
    const double heights[5] = {0.06, 0.08, 0.12, 0.18, 0.30};
    for (int k = 0; k < 5; ++k) {
      const double bx = 4.6 + k * 0.45;
      for (double dx = -0.06; dx <= 0.061; dx += 0.04) {
        for (double dy = -0.06; dy <= 0.061; dy += 0.04) {
          box_idx.push_back(static_cast<int>(ucloud.size()));
          ucloud.emplace_back(bx + dx, 1.0 + dy, 0.64 + dz_drift + heights[k]);
        }
      }
    }
    const Eigen::Vector3d ubody(5.5, 1.0, 0.64 + lh_cfg.base_height);
    const Eigen::Vector3d usens(5.6, 1.0, 0.64 + lh_cfg.base_height);

    // Frame 1: must NOT activate yet (strict 2-frame temporal confirmation).
    const auto f1 = lh_eng.Update(ucloud, ubody, usens, 1.00);
    TGS_CHECK(!f1.landing_handoff_active && f1.landing_handoff_hits == 0);

    // Frame 2 (+0.10 s): must confirm & recover upper-landing floor with ZERO raised-box leakage!
    const auto f2 = lh_eng.Update(ucloud, ubody, usens, 1.10);
    TGS_CHECK(f2.landing_handoff_active && f2.landing_handoff_hits >= 500);
    TGS_CHECK(std::abs(f2.landing_handoff_dz - dz_drift) <= 0.02);
    int leaked_boxes = 0;
    int tagged_low_boxes = 0;
    for (int idx : box_idx) {
      if (f2.support_mask[idx]) ++leaked_boxes;
      if (f2.low_obstacle_mask[idx]) ++tagged_low_boxes;
    }
    TGS_CHECK(leaked_boxes == 0);
    TGS_CHECK(tagged_low_boxes == static_cast<int>(box_idx.size()));

    // Ablation: disabled flag must yield 0 handoff hits.
    FusionConfig off_cfg = lh_cfg;
    off_cfg.enable_landing_handoff = false;
    OnlineFusionEngine off_eng(planner, off_cfg);
    off_eng.SetRoute(snapped_route);
    (void)off_eng.Update(ucloud, ubody, usens, 1.00);
    const auto f2_off = off_eng.Update(ucloud, ubody, usens, 1.10);
    TGS_CHECK(!f2_off.landing_handoff_active && f2_off.landing_handoff_hits == 0);

    // Bimodal ambiguity rejection: shift half the sectors 14 cm higher so both peaks get equal sector votes.
    std::vector<Eigen::Vector3d> split_cloud;
    for (double x = 4.25; x <= 6.85; x += 0.08) {
      for (double y = 0.25; y <= 1.75; y += 0.08) {
        const double z = (x <= 5.55) ? (0.64 + dz_drift) : (0.64 + dz_drift + 0.14);
        split_cloud.emplace_back(x, y, z);
      }
    }
    OnlineFusionEngine bi_eng(planner, lh_cfg);
    bi_eng.SetRoute(snapped_route);
    (void)bi_eng.Update(split_cloud, ubody, usens, 1.00);
    const auto f_bi = bi_eng.Update(split_cloud, ubody, usens, 1.10);
    TGS_CHECK(!f_bi.landing_handoff_active && f_bi.landing_handoff_hits == 0);

    std::cout << "[PASS] Landing handoff (recovered=" << f2.landing_handoff_hits
              << ", dz=" << f2.landing_handoff_dz << ", raised_box_leaks=" << leaked_boxes
              << ", low_box_tagged=" << tagged_low_boxes << "/" << box_idx.size()
              << ", bimodal_rejected=1)\n";
  }

  // 8. Interior Pinhole Bridge (cliff-safe), Map-Backed Step-Link Riser, Off-Route Sheet & Speckle Filter.
  {
    // 8a. Build flat surface with a 1-cell interior pinhole (gx=15, gy=10) AND an open cliff void (gx=25..29, gy=0..5).
    Surface s8;
    s8.resolution = 0.10;
    s8.max_step = 0.22;
    s8.frame = "map";
    std::vector<std::vector<int>> gid(40, std::vector<int>(20, -1));
    for (int gx = 0; gx < 40; ++gx) {
      for (int gy = 0; gy < 20; ++gy) {
        if (gx == 15 && gy == 10) continue;               // Interior 1-cell pinhole
        if (gx >= 25 && gx <= 29 && gy <= 5) continue;    // Open cliff edge
        const double z = (gx >= 32) ? 0.16 : 0.0;         // Single step at x=3.2 m
        const std::uint32_t v0 = static_cast<std::uint32_t>(s8.vertices.size());
        const double x0 = gx * 0.10, y0 = gy * 0.10;
        s8.vertices.emplace_back(x0, y0, z);
        s8.vertices.emplace_back(x0 + 0.10, y0, z);
        s8.vertices.emplace_back(x0 + 0.10, y0 + 0.10, z);
        s8.vertices.emplace_back(x0, y0 + 0.10, z);
        const std::uint32_t cid = static_cast<std::uint32_t>(s8.cells.size());
        gid[gx][gy] = static_cast<int>(cid);
        s8.cells.push_back({gx, gy, 0, 1});
        s8.faces.push_back({{v0, v0 + 1, v0 + 2}, cid, 0, 0});
        s8.faces.push_back({{v0, v0 + 2, v0 + 3}, cid, 0, 0});
      }
    }
    for (int gx = 0; gx < 40; ++gx) {
      for (int gy = 0; gy < 20; ++gy) {
        const int a = gid[gx][gy];
        if (a < 0) continue;
        for (auto [dx, dy] : std::array<std::pair<int, int>, 2>{{{1, 0}, {0, 1}}}) {
          const int nx = gx + dx, ny = gy + dy;
          if (nx >= 40 || ny >= 20) continue;
          const int b = gid[nx][ny];
          if (b < 0) continue;
          const double za = (gx >= 32) ? 0.16 : 0.0;
          const double zb = (nx >= 32) ? 0.16 : 0.0;
          const double dz = std::abs(zb - za);
          if (dz <= s8.max_step + 1e-6) {
            s8.links.push_back({static_cast<std::uint32_t>(a), static_cast<std::uint32_t>(b),
                                dz > 1e-6 ? 1U : 0U});
          }
        }
      }
    }
    s8.Validate();
    SurfacePlanner p8(std::move(s8));

    // Verify 1-cell interior pinhole IS bridged, while open cliff void is STRICTLY REJECTED!
    double bz = 999.0;
    TGS_CHECK(p8.QueryInteriorBridge({1.55, 1.05, 0.0}, 0.16, bz) && std::abs(bz) < 1e-6);
    TGS_CHECK(!p8.QueryInteriorBridge({2.75, 0.25, 0.0}, 0.16, bz));

    // 8b. Verify map-backed step-link riser matching at x=3.20 (z in [0, 0.16]) vs +8cm obstacle above step!
    TGS_CHECK(p8.MatchesStepLinkRiser({3.21, 1.05, 0.09}, 0.08, 0.16, 0.05));
    TGS_CHECK(!p8.MatchesStepLinkRiser({3.21, 1.05, 0.24}, 0.08, 0.16, 0.05));  // +8 cm box on upper step rejected!
    TGS_CHECK(!p8.MatchesStepLinkRiser({1.05, 1.05, 0.09}, 0.00, 0.16, 0.05));  // Flat ground has no step links!

    // 8c. Off-route sheet continuity + Speckle filter!
    FusionConfig cfg8;
    cfg8.corridor_lateral = 0.50;
    cfg8.flat_corridor_lateral = 0.50;
    cfg8.enable_offroute_sheet_fallback = true;
    cfg8.enable_speckle_filter = true;
    OnlineFusionEngine eng8(p8, cfg8);
    eng8.SetRoute({{0.5, 0.25, 0.0}, {2.0, 0.25, 0.0}});  // Route along y=0.25

    // Robot detoured to y=1.50 (1.25 m off-route > 0.50 m corridor!) with floor + 10cm box + 1 isolated speckle + 3-pt obstacle cluster.
    std::vector<Eigen::Vector3d> c8;
    for (double x = 0.6; x <= 2.2; x += 0.10) {
      for (double y = 1.0; y <= 1.9; y += 0.10) {
        c8.emplace_back(x, y, 0.0);
      }
    }
    const int box_start = static_cast<int>(c8.size());
    for (double dx = -0.04; dx <= 0.041; dx += 0.04) {
      for (double dy = -0.04; dy <= 0.041; dy += 0.04) {
        c8.emplace_back(1.4 + dx, 1.5 + dy, 0.10);  // 10 cm low box off-route
      }
    }
    const int box_end = static_cast<int>(c8.size());
    const int speckle_idx = static_cast<int>(c8.size());
    c8.emplace_back(1.8, 1.5, 0.70);  // Single isolated flying speckle near sensor
    const int cluster_idx = static_cast<int>(c8.size());
    c8.emplace_back(1.0, 1.5, 0.70);  // Real 3-point tall obstacle cluster
    c8.emplace_back(1.02, 1.51, 0.71);
    c8.emplace_back(1.01, 1.49, 0.69);

    const Eigen::Vector3d b8(1.4, 1.5, 0.48);
    const auto r8_1 = eng8.Update(c8, b8, b8, 1.00);
    TGS_CHECK(r8_1.offroute_hits >= 100);
    for (int i = box_start; i < box_end; ++i) {
      TGS_CHECK(!r8_1.support_mask[i] && r8_1.low_obstacle_mask[i]);  // 0 off-route low-box leakage!
    }
    TGS_CHECK(r8_1.speckle_mask[speckle_idx] == 1);      // Isolated flying pixel filtered!
    TGS_CHECK(r8_1.speckle_mask[cluster_idx] == 0);      // Real 3-pt obstacle kept!

    // Frame 2: if that tall point persists in consecutive frames, it is NO LONGER a speckle!
    const auto r8_2 = eng8.Update(c8, b8, b8, 1.10);
    TGS_CHECK(r8_2.speckle_mask[speckle_idx] == 0);

    std::cout << "[PASS] Interior bridge (cliff-safe), step-link risers, off-route sheet ("
              << r8_1.offroute_hits << " pts, 0 box leaks) & temporal speckle filter\n";
  }

  // 9. ResolveGoal (ClosestLayer multi-floor semantics), mixed-cell FootprintPatch & timeout/expansion diagnosis.
  {
    Surface s9;
    s9.resolution = 0.10;
    s9.max_step = 0.22;
    s9.frame = "map";
    // Build two stacked 10x10 sheets: floor 0 at z=0.0, floor 1 at z=3.0 (with center cell blocked on floor 1).
    auto add_sheet = [&](double z, int sheet_id, bool block_center, bool mixed_edge) {
      std::vector<std::vector<int>> cid(10, std::vector<int>(10, -1));
      for (int gx = 0; gx < 10; ++gx) {
        for (int gy = 0; gy < 10; ++gy) {
          const double x0 = gx * 0.10, y0 = gy * 0.10, x1 = x0 + 0.10, y1 = y0 + 0.10;
          const std::uint32_t v0 = static_cast<std::uint32_t>(s9.vertices.size());
          s9.vertices.push_back({x0, y0, z});
          s9.vertices.push_back({x1, y0, z});
          s9.vertices.push_back({x1, y1, z});
          s9.vertices.push_back({x0, y1, z});
          const int cidx = static_cast<int>(s9.cells.size());
          cid[gx][gy] = cidx;
          s9.cells.push_back({gx, gy, sheet_id, 1});
          const bool blk = block_center && (gx == 5 && gy == 5);
          if (mixed_edge && gx == 9 && gy == 5) {
            // Mixed obstacle-edge cell: one triangle free, one triangle blocked.
            s9.faces.push_back({{v0, v0 + 1, v0 + 2}, static_cast<std::uint32_t>(cidx), 0, 0});
            s9.faces.push_back({{v0, v0 + 2, v0 + 3}, static_cast<std::uint32_t>(cidx), 255, 0});
          } else {
            const std::uint8_t cost = blk ? 255 : 0;
            s9.faces.push_back({{v0, v0 + 1, v0 + 2}, static_cast<std::uint32_t>(cidx), cost, 0});
            s9.faces.push_back({{v0, v0 + 2, v0 + 3}, static_cast<std::uint32_t>(cidx), cost, 0});
          }
        }
      }
      for (int gx = 0; gx < 10; ++gx) {
        for (int gy = 0; gy < 10; ++gy) {
          if (gx + 1 < 10) s9.links.push_back({static_cast<std::uint32_t>(cid[gx][gy]), static_cast<std::uint32_t>(cid[gx + 1][gy]), 0});
          if (gy + 1 < 10) s9.links.push_back({static_cast<std::uint32_t>(cid[gx][gy]), static_cast<std::uint32_t>(cid[gx][gy + 1]), 0});
        }
      }
    };
    add_sheet(0.0, 0, false, true);
    add_sheet(3.0, 1, true, false);
    s9.Validate();
    SurfacePlanner p9(std::move(s9));
    PlanningPolicy pol;
    pol.robot_radius = 0.10;
    // 3D query near upper floor free cell resolves to z=3.0 (not floor 0).
    const auto g_up = p9.ResolveGoal({0.35, 0.35, 3.12}, 0.25, pol, false, 0.0);
    TGS_CHECK(g_up.ok && std::abs(g_up.resolved.z() - 3.0) < 1e-6);
    // 3D query directly on blocked cell (0.55, 0.55, 3.0) rejects instead of leaping to floor 0!
    const auto g_blk = p9.ResolveGoal({0.55, 0.55, 3.05}, 0.25, pol, false, 0.0);
    TGS_CHECK(!g_blk.ok && g_blk.status == "blocked_surface");
    // 3D query at mid-air z=1.5 rejects as no_free_surface!
    const auto g_air = p9.ResolveGoal({0.35, 0.35, 1.50}, 0.25, pol, false, 0.0);
    TGS_CHECK(!g_air.ok && g_air.status == "no_free_surface");
    // 2D query with hint_z=2.9 picks upper floor z=3.0.
    const auto g_2d = p9.ResolveGoal({0.35, 0.35, 0.0}, 0.25, pol, true, 2.9);
    TGS_CHECK(g_2d.ok && std::abs(g_2d.resolved.z() - 3.0) < 1e-6);
    // Tiny expansion budget reports search_expansion_limit cleanly.
    PlanningPolicy pol_lim;
    pol_lim.robot_radius = 0.15;
    pol_lim.max_expansions = 2;
    const auto d_lim = p9.Diagnose({0.25, 0.25, 0.0}, {0.75, 0.75, 0.0}, pol_lim);
    TGS_CHECK(!d_lim.ok && (d_lim.status == "search_expansion_limit" || d_lim.status == "footprint_search_failed"));
    std::cout << "[PASS] ResolveGoal (multi-floor ClosestLayer + blocked guard), mixed-cell patch & search diagnosis\n";
  }

  std::cout << "ALL TGS_CORE TESTS PASSED!\n";
  return 0;
}
