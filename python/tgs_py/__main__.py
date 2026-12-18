"""Unified CLI for TGS-Planner: build, pack, inspect, audit, diagnose, plan, verify, from-bag, view."""

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from .core import PlanningPolicy, TgsPlanner, pack_v4_dir
from .slam_import import FRAME_ROTATIONS, SLAM_PRESETS, export_from_bag, read_pcd_xyz
from .viewer import serve_viewer


def _find_tgs_build() -> Path:
    env = os.environ.get("TGS_BUILD_BIN")
    if env and Path(env).is_file():
        return Path(env)
    root = Path(__file__).resolve().parents[2]
    for p in (root / "build_mapper" / "tgs_build", root / "build" / "tgs_build"):
        if p.is_file():
            return p
    raise FileNotFoundError("tgs_build binary not found; compile src/tgs_core/mapping first")


def _estimate_sensor_height(pcd_path: str, traj_path: str) -> float:
    """Estimate vertical sensor height above local ground from PCD + TUM trajectory.

    Supports ASCII, binary, and binary_compressed (LZF) PCDs across quadrupeds
    (0.30-0.65 m), wheeled robots (0.50-1.0 m), and handheld/tall rigs (0.90-2.20 m).
    Uses the density mode beneath the trajectory to resist lower-floor bleed in
    multi-floor stairwells and atriums.
    """
    pts_t = []
    with open(traj_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            toks = s.split()
            if len(toks) >= 7:
                try:
                    pts_t.append([float(toks[1]), float(toks[2]), float(toks[3])] if len(toks) >= 8
                                 else [float(toks[0]), float(toks[1]), float(toks[2])])
                except ValueError:
                    pass
    if not pts_t:
        return 0.48
    traj = np.asarray(pts_t, dtype=np.float64)
    idx = np.linspace(0, len(traj) - 1, min(100, len(traj)), dtype=int)
    poses = traj[idx]

    cloud = read_pcd_xyz(pcd_path, max_points=300000)
    if len(cloud) < 100:
        return 0.48

    below_dz = []
    above_cnt = 0
    for px, py, pz in poses:
        dx2 = (cloud[:, 0] - px) ** 2 + (cloud[:, 1] - py) ** 2
        near = dx2 <= 1.2 ** 2
        if not np.any(near):
            continue
        zs = cloud[near, 2]
        m_below = (zs >= pz - 2.32) & (zs <= pz - 0.16)
        m_above = (zs >= pz + 0.16) & (zs <= pz + 2.32)
        above_cnt += int(m_above.sum())
        if int(m_below.sum()) >= 5:
            below_dz.append(pz - zs[m_below])

    if not below_dz:
        if above_cnt >= 100:
            print(
                "[tgs_py] WARNING: No ground returns found below trajectory while points exist above; "
                "cloud may be Z-inverted (upside-down LiDAR). Re-export with --frame-rotation flip_z.",
                file=sys.stderr,
            )
        return 0.48

    all_dz = np.concatenate(below_dz)
    if len(all_dz) < 20:
        return 0.48
    bins = np.arange(0.16, 2.36, 0.08)
    hist, edges = np.histogram(all_dz, bins=bins)
    peak_i = int(np.argmax(hist))
    if hist[peak_i] < 10:
        return 0.48
    peak_center = 0.5 * (edges[peak_i] + edges[peak_i + 1])
    band = all_dz[np.abs(all_dz - peak_center) <= 0.12]
    est = float(np.median(band)) if len(band) >= 10 else float(peak_center)
    return round(max(0.18, min(2.25, est)), 3)


def _run_build(args) -> dict:
    bin_path = _find_tgs_build()
    out_tgs = Path(args.out)
    out_tgs.parent.mkdir(parents=True, exist_ok=True)
    tmp_ctx = tempfile.TemporaryDirectory() if not args.keep_build else None
    work_dir = Path(args.keep_build) if args.keep_build else (Path(tmp_ctx.name) / "v4_out")
    work_dir.parent.mkdir(parents=True, exist_ok=True)
    sh_raw = str(args.sensor_height).strip().lower()
    if sh_raw == "auto":
        sensor_height = _estimate_sensor_height(str(args.pcd), str(args.trajectory))
    elif sh_raw == "config":
        sensor_height = None
    else:
        sensor_height = float(sh_raw)
    try:
        cmd = [
            str(bin_path),
            "--pcd", str(args.pcd),
            "--trajectory", str(args.trajectory),
            "--output", str(work_dir),
        ]
        cfg_arg = str(getattr(args, "config", "") or "").strip()
        if not cfg_arg:
            default_cfg = Path(__file__).resolve().parents[2] / "config" / "tgs_mapping.yaml"
            if default_cfg.is_file():
                cfg_arg = str(default_cfg)
        if cfg_arg and cfg_arg.lower() != "none":
            cmd += ["--config", cfg_arg]
        if sensor_height is not None:
            cmd += ["--sensor-height-m", str(sensor_height)]
        if getattr(args, "resolution", None) is not None:
            cmd += ["--resolution", str(args.resolution)]
        if getattr(args, "threads", None) is not None:
            cmd += ["--threads", str(args.threads)]
        if getattr(args, "max_step_m", None) is not None:
            cmd += ["--max-step-m", str(args.max_step_m)]
        if getattr(args, "refine_obstacle_edges", None) is not None:
            cmd += ["--refine-obstacle-edges", "1" if args.refine_obstacle_edges else "0"]
        if getattr(args, "max_gap_span", None) is not None:
            cmd += ["--max-gap-span", str(args.max_gap_span)]
        if args.obstacles:
            cmd += ["--obstacles", str(args.obstacles)]
        if args.ground:
            cmd += ["--ground", str(args.ground)]
        if getattr(args, "revisit_cloud", ""):
            cmd += ["--revisit-cloud", str(args.revisit_cloud),
                    "--revisit-trajectory", str(args.revisit_trajectory)]
        proc = subprocess.run(cmd, stdout=sys.stderr, stderr=sys.stderr)
        if proc.returncode != 0:
            raise RuntimeError(f"tgs_build exited with code {proc.returncode}")
        pack_v4_dir(str(work_dir), str(out_tgs), args.frame)
        pl = TgsPlanner(str(out_tgs))
        inf = pl.info()
        return {
            "out": str(out_tgs),
            "sensor_height_m": sensor_height,
            "bytes": out_tgs.stat().st_size,
            "frame": inf.frame,
            "resolution": inf.resolution,
            "max_step": inf.max_step,
            "vertices": inf.num_vertices,
            "faces": inf.num_faces,
            "cells": inf.num_cells,
            "links": inf.num_links,
        }
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


def _cmd_audit(args) -> dict:
    pl = TgsPlanner(args.map, prewarm=args.check_route)
    kp = np.loadtxt(args.trajectory)
    if kp.ndim != 2 or kp.shape[1] < 4:
        raise ValueError("Trajectory must have >= 4 columns (t x y z ...)")
    ts = kp[:, 0]
    xyz = kp[:, 1:4].copy()
    dt = np.diff(ts)
    step_xy = np.linalg.norm(np.diff(xyz[:, :2], axis=0), axis=1)
    q = xyz.copy()
    sh_raw = str(args.sensor_height).strip().lower()
    if sh_raw == "auto":
        s_idx = np.linspace(0, len(xyz) - 1, min(80, len(xyz)), dtype=int)
        hs = []
        for px, py, pz in xyz[s_idx]:
            zs = pl.query_all_heights(float(px), float(py))
            for z in zs:
                h = float(pz) - float(z)
                if 0.16 <= h <= 2.30:
                    hs.append(h)
        sensor_height = round(float(np.median(hs)), 3) if hs else 0.48
    else:
        sensor_height = float(sh_raw)
    q[:, 2] -= sensor_height
    hz, _ = pl.query_batch(q, tol=float(args.tolerance))
    matched = np.isfinite(hz)
    # Longest contiguous missed run.
    max_miss = cur_miss = 0
    for ok in matched:
        if not ok:
            cur_miss += 1
            max_miss = max(max_miss, cur_miss)
        else:
            cur_miss = 0
    res = np.abs(q[matched, 2] - hz[matched]) if matched.any() else np.array([float("nan")])
    report = {
        "map": str(args.map),
        "trajectory": str(args.trajectory),
        "sensor_height_m": sensor_height,
        "poses": int(len(kp)),
        "dt_min_s": float(dt.min()) if len(dt) else 0.0,
        "dt_max_s": float(dt.max()) if len(dt) else 0.0,
        "max_step_xy_m": float(step_xy.max()) if len(step_xy) else 0.0,
        "support_matched": int(matched.sum()),
        "support_ratio": round(float(matched.mean()), 4),
        "longest_miss_run": int(max_miss),
        "residual_median_m": round(float(np.median(res)), 4) if matched.any() else None,
        "residual_p95_m": round(float(np.percentile(res, 95)), 4) if matched.any() else None,
    }
    if args.check_route:
        pol = PlanningPolicy(robot_radius=args.radius, height_tolerance=args.tolerance)
        d = pl.diagnose(q[0], q[-1], pol)
        report["endpoint_route"] = {
            "ok": d.ok,
            "status": d.status,
            "start_status": d.start_status,
            "goal_status": d.goal_status,
            "waypoints": int(len(d.route)),
            "plan_ms": round(d.plan_ms, 2),
        }
    return report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python3 -m tgs_py", description="TGS-Planner Unified CLI")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_b = sub.add_parser("build", help="Build .tgs surface map from PCD + trajectory")
    p_b.add_argument("--pcd", required=True)
    p_b.add_argument("--trajectory", required=True)
    p_b.add_argument("--config", default="", help="Optional YAML/JSON mapping config file")
    p_b.add_argument("--sensor-height", default="auto", help="Sensor height above ground in meters, 'auto', or 'config'")
    p_b.add_argument("--out", required=True)
    p_b.add_argument("--obstacles", default="")
    p_b.add_argument("--ground", default="")
    p_b.add_argument("--revisit-cloud", default="")
    p_b.add_argument("--revisit-trajectory", default="")
    p_b.add_argument("--resolution", type=float, default=None)
    p_b.add_argument("--max-step-m", type=float, default=None)
    p_b.add_argument("--max-gap-span", type=float, default=None)
    p_b.add_argument("--refine-obstacle-edges", dest="refine_obstacle_edges", action="store_true", default=None)
    p_b.add_argument("--no-refine-obstacle-edges", dest="refine_obstacle_edges", action="store_false")
    p_b.add_argument("--frame", default="map")
    p_b.add_argument("--threads", type=int, default=4)
    p_b.add_argument("--keep-build", default="")

    p_pk = sub.add_parser("pack", help="Pack an existing v4 build directory to .tgs")
    p_pk.add_argument("v4_dir")
    p_pk.add_argument("--out", required=True)
    p_pk.add_argument("--frame", default="map")

    p_in = sub.add_parser("inspect", help="Inspect a .tgs surface map")
    p_in.add_argument("map")

    p_au = sub.add_parser("audit", help="Audit trajectory coverage and residuals against a .tgs map")
    p_au.add_argument("map")
    p_au.add_argument("--trajectory", required=True)
    p_au.add_argument("--sensor-height", default="auto", help="Sensor height above ground in meters, or 'auto'")
    p_au.add_argument("--radius", type=float, default=0.30)
    p_au.add_argument("--tolerance", type=float, default=0.16)
    p_au.add_argument("--check-route", action="store_true")

    p_dg = sub.add_parser("diagnose", help="Diagnose endpoint clearance and reachability")
    p_dg.add_argument("map")
    p_dg.add_argument("--start", type=float, nargs=3, required=True)
    p_dg.add_argument("--goal", type=float, nargs=3, required=True)
    p_dg.add_argument("--radius", type=float, default=0.30)
    p_dg.add_argument("--tolerance", type=float, default=0.16)
    p_dg.add_argument("--suggest", type=float, nargs=2, metavar=("MAX_XY", "MAX_Z"))

    p_pl = sub.add_parser("plan", help="Plan a multi-level boundary-aware route")
    p_pl.add_argument("map")
    p_pl.add_argument("--start", type=float, nargs=3, required=True)
    p_pl.add_argument("--goal", type=float, nargs=3, required=True)
    p_pl.add_argument("--radius", type=float, default=0.30)
    p_pl.add_argument("--tolerance", type=float, default=0.16)
    p_pl.add_argument("--boundary-range", type=float, default=0.60)
    p_pl.add_argument("--boundary-weight", type=float, default=2.0)
    p_pl.add_argument("--goal-region", type=float, nargs=2, metavar=("MAX_XY", "MAX_Z"))
    p_pl.add_argument("--fallback-min-radius", type=float, default=0.0)

    p_vf = sub.add_parser("verify", help="Verify every segment of a JSON route on a .tgs map")
    p_vf.add_argument("map")
    p_vf.add_argument("--route", required=True)
    p_vf.add_argument("--radius", type=float, default=-1.0)

    p_fb = sub.add_parser("from-bag", help="Import SLAM rosbag (FAST-LIO2, Point-LIO, DLIO, LOAM, LIO-SAM, KISS-ICP, RTAB-Map, Lightning-LM, HDL, Livox)")
    p_fb.add_argument("bag")
    p_fb.add_argument("--out", required=True)
    p_fb.add_argument("--preset", choices=sorted(SLAM_PRESETS), default="generic")
    p_fb.add_argument("--cloud", default=None)
    p_fb.add_argument("--odom", default=None)
    p_fb.add_argument("--layout", choices=("registered", "sensor"), default=None)
    p_fb.add_argument("--frame-rotation", choices=sorted(FRAME_ROTATIONS), default=None,
                      help="Optional world-frame rotation into ROS z-up (default: preset-defined)")
    p_fb.add_argument("--extrinsic", type=float, nargs=7, metavar=("TX", "TY", "TZ", "QX", "QY", "QZ", "QW"))
    p_fb.add_argument("--max-skew", type=float, default=0.03)
    p_fb.add_argument("--interpolate", action="store_true")
    p_fb.add_argument("--stride", type=int, default=1)
    p_fb.add_argument("--limit", type=int, default=0)
    p_fb.add_argument("--voxel", type=float, default=0.045)
    p_fb.add_argument("--sensor-height", default=None,
                      help="Build .tgs with sensor height in meters or 'auto' (omit to export PCD+trajectory only)")
    p_fb.add_argument("--config", default="", help="Optional YAML/JSON mapping config file")
    p_fb.add_argument("--support-view-height", type=float, default=0.0,
                      help="Support-only ceiling above sensor Z, in metres (0 disables)")
    p_fb.add_argument("--support-view-depth", type=float, default=0.0,
                      help="Optional support-only depth below sensor Z (0 keeps downhill returns)")
    p_fb.add_argument("--support-view-radius", type=float, default=0.0,
                      help="Optional max horizontal radius [m] for support cloud (rejects distant stair undersides)")
    p_fb.add_argument("--support-view-close-uphill", type=float, default=0.0,
                      help="Optional higher Z ceiling [m] within 1.6 m ahead to preserve uphill stair treads")
    p_fb.add_argument("--obstacle-view-height", type=float, default=0.0,
                      help="Optional ceiling cut above sensor Z [m] for obstacle cloud (0 keeps all)")
    p_fb.add_argument("--min-range", type=float, default=0.0, help="Minimum sensor range in metres")
    p_fb.add_argument("--max-range", type=float, default=0.0, help="Maximum sensor range in metres (0 disables)")
    p_fb.add_argument("--chunk-frames", type=int, default=160, help="Clouds per world-frame voxel batch")
    p_fb.add_argument("--resolution", type=float, default=None)
    p_fb.add_argument("--max-step-m", type=float, default=None)
    p_fb.add_argument("--refine-obstacle-edges", dest="refine_obstacle_edges", action="store_true", default=None)
    p_fb.add_argument("--no-refine-obstacle-edges", dest="refine_obstacle_edges", action="store_false")
    p_fb.add_argument("--threads", type=int, default=4)

    p_vw = sub.add_parser("view", help="Open standalone WebGL2 .tgs surface map viewer in browser")
    p_vw.add_argument("map", nargs="?", default=None, help="Optional .tgs map file to auto-load")
    p_vw.add_argument("--trajectory", default=None, help="Optional .txt/.tum trajectory overlay")
    p_vw.add_argument("--route", default=None, help="Optional route .json overlay")
    p_vw.add_argument("--host", default="127.0.0.1")
    p_vw.add_argument("--port", type=int, default=8765)
    p_vw.add_argument("--no-browser", action="store_true", help="Do not automatically open browser")

    args = ap.parse_args(argv)

    if args.cmd == "build":
        print(json.dumps(_run_build(args), indent=2))
        return 0

    if args.cmd == "pack":
        pack_v4_dir(args.v4_dir, args.out, args.frame)
        pl = TgsPlanner(args.out)
        inf = pl.info()
        print(json.dumps({"out": args.out, "vertices": inf.num_vertices, "faces": inf.num_faces, "cells": inf.num_cells, "links": inf.num_links}, indent=2))
        return 0

    if args.cmd == "inspect":
        pl = TgsPlanner(args.map)
        inf = pl.info()
        verts, _, trav = pl.copy_mesh()
        out = {
            "map": args.map,
            "frame": inf.frame,
            "resolution": inf.resolution,
            "max_step": inf.max_step,
            "vertices": inf.num_vertices,
            "faces": inf.num_faces,
            "traversable_faces": int(trav.sum()),
            "blocked_faces": int((~trav).sum()),
            "cells": inf.num_cells,
            "links": inf.num_links,
            "bounds_min": [round(float(v), 3) for v in verts.min(axis=0)],
            "bounds_max": [round(float(v), 3) for v in verts.max(axis=0)],
        }
        print(json.dumps(out, indent=2))
        return 0

    if args.cmd == "audit":
        print(json.dumps(_cmd_audit(args), indent=2))
        return 0

    if args.cmd == "diagnose":
        pl = TgsPlanner(args.map, prewarm=True)
        pol = PlanningPolicy(robot_radius=args.radius, height_tolerance=args.tolerance)
        d = pl.diagnose(args.start, args.goal, pol)
        res = {
            "ok": d.ok,
            "status": d.status,
            "point_path_exists": d.point_path_exists,
            "plan_ms": round(d.plan_ms, 2),
            "start": {"status": d.start_status, "z": None if math.isnan(d.start_z) else round(d.start_z, 4), "clearance": round(d.start_clearance, 4)},
            "goal": {"status": d.goal_status, "z": None if math.isnan(d.goal_z) else round(d.goal_z, 4), "clearance": round(d.goal_clearance, 4)},
            "waypoints": int(len(d.route)),
        }
        if args.suggest:
            mxy, mz = args.suggest
            if d.start_status != "ok":
                s = pl.suggest_contact(args.start, mxy, mz, pol)
                res["suggested_start"] = None if s is None else [round(float(v), 4) for v in s]
            if d.goal_status != "ok":
                g = pl.suggest_contact(args.goal, mxy, mz, pol)
                res["suggested_goal"] = None if g is None else [round(float(v), 4) for v in g]
        print(json.dumps(res, indent=2))
        return 0 if d.ok else 2

    if args.cmd == "plan":
        pl = TgsPlanner(args.map, prewarm=True)
        pol = PlanningPolicy(
            robot_radius=args.radius,
            height_tolerance=args.tolerance,
            boundary_range=args.boundary_range,
            boundary_weight=args.boundary_weight,
        )
        used_r = args.radius
        if args.goal_region:
            route = pl.plan_in_goal_region(args.start, args.goal, args.goal_region[0], args.goal_region[1], pol)
        elif args.fallback_min_radius > 0.0:
            route, used_r = pl.plan_with_fallback(args.start, args.goal, pol, args.fallback_min_radius)
        else:
            route = pl.plan(args.start, args.goal, pol)
        ok = len(route) >= 2
        length = float(np.linalg.norm(np.diff(route, axis=0), axis=1).sum()) if ok else 0.0
        out = {
            "valid": ok,
            "radius": used_r,
            "requested_start": args.start,
            "requested_goal": args.goal,
            "length_m": round(length, 4),
            "route": [[round(float(v), 5) for v in p] for p in route],
        }
        print(json.dumps(out, indent=2))
        return 0 if ok else 2

    if args.cmd == "verify":
        data = json.loads(Path(args.route).read_text(encoding="utf-8"))
        pts = np.asarray(data["route"], dtype=np.float64)
        rad = args.radius if args.radius >= 0.0 else float(data.get("radius", 0.30))
        pl = TgsPlanner(args.map, prewarm=True)
        pol = PlanningPolicy(robot_radius=rad)
        invalid = []
        total_cost = 0.0
        for i in range(len(pts) - 1):
            c = pl.edge_cost(pts[i], pts[i + 1], pol)
            if math.isfinite(c):
                total_cost += c
            else:
                invalid.append(i)
        out = {
            "valid": len(invalid) == 0 and len(pts) >= 2,
            "radius": rad,
            "segments": max(0, len(pts) - 1),
            "invalid_segments": invalid,
            "total_cost": round(total_cost, 4) if not invalid else None,
        }
        print(json.dumps(out, indent=2))
        return 0 if out["valid"] else 2

    if args.cmd == "from-bag":
        meta = export_from_bag(
            args.bag,
            args.out,
            preset=args.preset,
            cloud_topic=args.cloud,
            odom_topic=args.odom,
            layout=args.layout,
            frame_rotation=args.frame_rotation,
            extrinsic=args.extrinsic,
            max_skew=args.max_skew,
            interpolate=args.interpolate,
            stride=args.stride,
            limit=args.limit,
            voxel=args.voxel,
            support_view_height=args.support_view_height,
            support_view_depth=args.support_view_depth,
            support_view_radius=args.support_view_radius,
            support_view_close_uphill=args.support_view_close_uphill,
            obstacle_view_height=args.obstacle_view_height,
            min_range=args.min_range, max_range=args.max_range, chunk_frames=args.chunk_frames,
        )
        if args.sensor_height is not None:
            use_sup = bool(meta.get("support_pcd"))
            b_args = argparse.Namespace(
                pcd=meta["support_pcd"] if use_sup else meta["pcd"],
                trajectory=meta["trajectory"],
                config=args.config,
                sensor_height=args.sensor_height,
                out=str(Path(args.out) / "site.tgs"),
                obstacles=meta["pcd"] if use_sup else "",
                ground="",
                revisit_cloud="",
                revisit_trajectory="",
                resolution=args.resolution,
                max_step_m=args.max_step_m,
                max_gap_span=None,
                refine_obstacle_edges=args.refine_obstacle_edges,
                frame="map",
                threads=args.threads,
                keep_build="",
            )
            meta["surface"] = _run_build(b_args)
            a_args = argparse.Namespace(
                map=str(Path(args.out) / "site.tgs"),
                trajectory=meta["trajectory"],
                sensor_height=meta["surface"]["sensor_height_m"] if meta["surface"]["sensor_height_m"] is not None else "auto",
                radius=0.30,
                tolerance=0.16,
                check_route=True,
            )
            meta["quality"] = _cmd_audit(a_args)
            (Path(args.out) / "quality.json").write_text(json.dumps(meta["quality"], indent=2), encoding="utf-8")
        print(json.dumps(meta, indent=2))
        return 0

    if args.cmd == "view":
        return serve_viewer(
            args.map,
            trajectory_path=args.trajectory,
            route_path=args.route,
            host=args.host,
            port=args.port,
            open_browser=not args.no_browser,
        )

    return 1


if __name__ == "__main__":
    sys.exit(main())
