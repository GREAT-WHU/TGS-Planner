"""ctypes bindings for libtgs_nav_core.so (C++17 SurfacePlanner + OnlineFusionEngine)."""

import ctypes
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np


def find_core_library() -> Path:
    """Locate libtgs_nav_core.so across standalone, ROS 1 devel, and ROS 2 install layouts."""
    env = os.environ.get("TGS_CORE_LIB")
    if env and Path(env).is_file():
        return Path(env)
    repo_root = Path(__file__).resolve().parents[2]
    candidates = [
        repo_root / "devel" / "lib" / "libtgs_nav_core.so",
        repo_root / "install_ros2" / "tgs_core" / "lib" / "libtgs_nav_core.so",
        repo_root / "install_ros2" / "lib" / "libtgs_nav_core.so",
        repo_root / "install" / "tgs_core" / "lib" / "libtgs_nav_core.so",
        repo_root / "install" / "lib" / "libtgs_nav_core.so",
        repo_root / "build_ros2" / "tgs_core" / "libtgs_nav_core.so",
        repo_root / "build_core" / "libtgs_nav_core.so",
        repo_root / "build" / "tgs_core" / "libtgs_nav_core.so",
    ]
    for p in candidates:
        if p.is_file():
            return p
    # Fallback to LD_LIBRARY_PATH lookup.
    return Path("libtgs_nav_core.so")


class _TgsSurfaceInfo(ctypes.Structure):
    _fields_ = [
        ("resolution", ctypes.c_double),
        ("max_step", ctypes.c_double),
        ("num_vertices", ctypes.c_uint32),
        ("num_faces", ctypes.c_uint32),
        ("num_cells", ctypes.c_uint32),
        ("num_links", ctypes.c_uint32),
        ("frame", ctypes.c_char * 64),
    ]


class _TgsPolicyC(ctypes.Structure):
    _fields_ = [
        ("robot_radius", ctypes.c_double),
        ("height_tolerance", ctypes.c_double),
        ("boundary_range", ctypes.c_double),
        ("boundary_weight", ctypes.c_double),
        ("max_expansions", ctypes.c_int32),
        ("time_budget_ms", ctypes.c_double),
    ]


class _TgsDiagC(ctypes.Structure):
    _fields_ = [
        ("ok", ctypes.c_int32),
        ("point_path_exists", ctypes.c_int32),
        ("start_z", ctypes.c_double),
        ("start_clearance", ctypes.c_double),
        ("goal_z", ctypes.c_double),
        ("goal_clearance", ctypes.c_double),
        ("plan_ms", ctypes.c_double),
        ("status", ctypes.c_char * 48),
        ("start_status", ctypes.c_char * 48),
        ("goal_status", ctypes.c_char * 48),
    ]


class _TgsFusionConfigC(ctypes.Structure):
    _fields_ = [
        ("base_height", ctypes.c_double),
        ("tau_p", ctypes.c_double),
        ("tau_obs", ctypes.c_double),
        ("low_obs_max_height", ctypes.c_double),
        ("svd_lateral_limit", ctypes.c_double),
        ("r_ray", ctypes.c_double),
        ("ray_min_rays_per_cell", ctypes.c_int32),
        ("ray_min_confirm_frames", ctypes.c_int32),
        ("enable_ray_drops", ctypes.c_int32),
        ("riser_history_frames", ctypes.c_int32),
        ("enable_landing_handoff", ctypes.c_int32),
        ("align_inlier_threshold", ctypes.c_double),
        ("align_max_tilt_deg", ctypes.c_double),
        ("align_max_abs_bz", ctypes.c_double),
    ]


class _TgsFusionResultC(ctypes.Structure):
    _fields_ = [
        ("bz", ctypes.c_double),
        ("gx", ctypes.c_double),
        ("gy", ctypes.c_double),
        ("tilt_deg", ctypes.c_double),
        ("clean_cells", ctypes.c_int32),
        ("inliers", ctypes.c_int32),
        ("inlier_ratio", ctypes.c_double),
        ("mad", ctypes.c_double),
        ("prior_hits", ctypes.c_int32),
        ("ground_hits", ctypes.c_int32),
        ("obstacle_hits", ctypes.c_int32),
        ("low_obstacle_hits", ctypes.c_int32),
        ("riser_hits", ctypes.c_int32),
        ("landing_handoff_hits", ctypes.c_int32),
        ("landing_handoff_active", ctypes.c_int32),
        ("landing_handoff_dz", ctypes.c_double),
        ("on_non_flat", ctypes.c_int32),
        ("num_exclusions", ctypes.c_int32),
        ("num_reference", ctypes.c_int32),
        ("compute_ms", ctypes.c_double),
        ("align_mode", ctypes.c_char * 32),
    ]


_LIB = None


def _lib() -> ctypes.CDLL:
    global _LIB
    if _LIB is not None:
        return _LIB
    lib = ctypes.CDLL(str(find_core_library()))
    vp = ctypes.c_void_p
    dp = ctypes.POINTER(ctypes.c_double)
    u32p = ctypes.POINTER(ctypes.c_uint32)
    i32p = ctypes.POINTER(ctypes.c_int32)
    u8p = ctypes.POINTER(ctypes.c_uint8)
    cp = ctypes.c_char_p

    lib.tgs_pack_v4_dir.argtypes = [cp, cp, cp, cp, ctypes.c_size_t]
    lib.tgs_pack_v4_dir.restype = ctypes.c_int

    lib.tgs_planner_load.argtypes = [cp, cp, cp, ctypes.c_size_t]
    lib.tgs_planner_load.restype = vp
    lib.tgs_planner_free.argtypes = [vp]
    lib.tgs_planner_free.restype = None

    lib.tgs_planner_info.argtypes = [vp, ctypes.POINTER(_TgsSurfaceInfo)]
    lib.tgs_planner_info.restype = ctypes.c_int

    lib.tgs_planner_prewarm.argtypes = [vp, ctypes.POINTER(_TgsPolicyC)]
    lib.tgs_planner_prewarm.restype = None

    lib.tgs_planner_copy_mesh.argtypes = [vp, dp, u32p, u8p]
    lib.tgs_planner_copy_mesh.restype = ctypes.c_int

    lib.tgs_planner_query_batch.argtypes = [vp, dp, ctypes.c_int32, ctypes.c_double, dp, i32p]
    lib.tgs_planner_query_batch.restype = ctypes.c_int

    lib.tgs_planner_query_all_heights.argtypes = [vp, ctypes.c_double, ctypes.c_double, dp, ctypes.c_int32]
    lib.tgs_planner_query_all_heights.restype = ctypes.c_int

    lib.tgs_planner_edge_cost.argtypes = [vp, dp, dp, ctypes.POINTER(_TgsPolicyC)]
    lib.tgs_planner_edge_cost.restype = ctypes.c_double

    lib.tgs_planner_plan.argtypes = [vp, dp, dp, ctypes.POINTER(_TgsPolicyC), dp, ctypes.c_int32]
    lib.tgs_planner_plan.restype = ctypes.c_int

    lib.tgs_planner_plan_region.argtypes = [
        vp, dp, dp, ctypes.c_double, ctypes.c_double, ctypes.c_int32,
        ctypes.POINTER(_TgsPolicyC), dp, ctypes.c_int32,
    ]
    lib.tgs_planner_plan_region.restype = ctypes.c_int

    lib.tgs_planner_plan_fallback.argtypes = [
        vp, dp, dp, ctypes.POINTER(_TgsPolicyC), ctypes.c_double, dp, dp, ctypes.c_int32,
    ]
    lib.tgs_planner_plan_fallback.restype = ctypes.c_int

    lib.tgs_planner_diagnose.argtypes = [
        vp, dp, dp, ctypes.POINTER(_TgsPolicyC), ctypes.POINTER(_TgsDiagC), dp, ctypes.c_int32,
    ]
    lib.tgs_planner_diagnose.restype = ctypes.c_int

    lib.tgs_planner_suggest_contact.argtypes = [
        vp, dp, ctypes.c_double, ctypes.c_double, ctypes.POINTER(_TgsPolicyC), dp,
    ]
    lib.tgs_planner_suggest_contact.restype = ctypes.c_int

    lib.tgs_planner_resolve_goal.argtypes = [
        vp, dp, ctypes.c_double, ctypes.POINTER(_TgsPolicyC),
        ctypes.c_int32, ctypes.c_double, dp, cp, ctypes.c_size_t,
    ]
    lib.tgs_planner_resolve_goal.restype = ctypes.c_int

    lib.tgs_fusion_default_config.argtypes = []
    lib.tgs_fusion_default_config.restype = _TgsFusionConfigC

    lib.tgs_fusion_create.argtypes = [vp, ctypes.POINTER(_TgsFusionConfigC)]
    lib.tgs_fusion_create.restype = vp
    lib.tgs_fusion_free.argtypes = [vp]
    lib.tgs_fusion_free.restype = None
    lib.tgs_fusion_reset.argtypes = [vp]
    lib.tgs_fusion_reset.restype = None

    lib.tgs_fusion_set_route.argtypes = [vp, dp, ctypes.c_int32]
    lib.tgs_fusion_set_route.restype = ctypes.c_int

    lib.tgs_fusion_update.argtypes = [
        vp, dp, ctypes.c_int32, dp, dp, ctypes.c_double,
        u8p, u8p, dp, ctypes.c_int32, dp, ctypes.c_int32,
        ctypes.POINTER(_TgsFusionResultC),
    ]
    lib.tgs_fusion_update.restype = ctypes.c_int

    _LIB = lib
    return lib


@dataclass
class SurfaceInfo:
    resolution: float
    max_step: float
    num_vertices: int
    num_faces: int
    num_cells: int
    num_links: int
    frame: str


@dataclass
class PlanningPolicy:
    robot_radius: float = 0.30
    height_tolerance: float = 0.16
    boundary_range: float = 0.60
    boundary_weight: float = 2.0
    max_expansions: int = 80000
    time_budget_ms: float = 800.0

    def _to_c(self) -> _TgsPolicyC:
        return _TgsPolicyC(
            self.robot_radius,
            self.height_tolerance,
            self.boundary_range,
            self.boundary_weight,
            self.max_expansions,
            self.time_budget_ms,
        )


@dataclass
class PlanDiagnosis:
    ok: bool
    status: str
    start_status: str
    goal_status: str
    start_z: float
    start_clearance: float
    goal_z: float
    goal_clearance: float
    point_path_exists: bool
    plan_ms: float
    route: np.ndarray


@dataclass
class FusionConfig:
    base_height: float = 0.48
    tau_p: float = 0.16
    tau_obs: float = 0.05
    low_obs_max_height: float = 0.30
    svd_lateral_limit: float = 1.25
    r_ray: float = 0.08
    ray_min_rays_per_cell: int = 2
    ray_min_confirm_frames: int = 3
    enable_ray_drops: bool = True
    riser_history_frames: int = 2
    enable_landing_handoff: bool = True
    align_inlier_threshold: float = 0.022
    align_max_tilt_deg: float = 4.0
    align_max_abs_bz: float = 0.14

    def _to_c(self) -> _TgsFusionConfigC:
        return _TgsFusionConfigC(
            self.base_height,
            self.tau_p,
            self.tau_obs,
            self.low_obs_max_height,
            self.svd_lateral_limit,
            self.r_ray,
            self.ray_min_rays_per_cell,
            self.ray_min_confirm_frames,
            1 if self.enable_ray_drops else 0,
            self.riser_history_frames,
            1 if self.enable_landing_handoff else 0,
            self.align_inlier_threshold,
            self.align_max_tilt_deg,
            self.align_max_abs_bz,
        )


@dataclass
class FusionResult:
    support_mask: np.ndarray
    low_obstacle_mask: np.ndarray
    exclusions: np.ndarray
    reference: np.ndarray
    diagnostics: Dict[str, object]


def pack_v4_dir(v4_dir: str, output_tgs: str, frame: str = "map") -> None:
    err = ctypes.create_string_buffer(512)
    rc = _lib().tgs_pack_v4_dir(
        str(v4_dir).encode(), str(output_tgs).encode(), frame.encode(), err, len(err)
    )
    if rc != 0:
        raise RuntimeError(err.value.decode("utf-8", "replace") or "Failed to pack v4 directory")


class TgsPlanner:
    """Python wrapper around C++17 tgs_core::SurfacePlanner."""

    def __init__(self, map_path: str, default_frame: str = "map", prewarm: bool = False):
        err = ctypes.create_string_buffer(512)
        self._handle = _lib().tgs_planner_load(
            str(map_path).encode(), default_frame.encode(), err, len(err)
        )
        if not self._handle:
            raise RuntimeError(err.value.decode("utf-8", "replace") or f"Failed to load {map_path}")
        if prewarm:
            self.prewarm()

    def close(self) -> None:
        if getattr(self, "_handle", None):
            _lib().tgs_planner_free(self._handle)
            self._handle = None

    def __del__(self):
        self.close()

    def info(self) -> SurfaceInfo:
        ci = _TgsSurfaceInfo()
        if _lib().tgs_planner_info(self._handle, ctypes.byref(ci)) != 0:
            raise RuntimeError("Failed to query surface info")
        return SurfaceInfo(
            resolution=ci.resolution,
            max_step=ci.max_step,
            num_vertices=ci.num_vertices,
            num_faces=ci.num_faces,
            num_cells=ci.num_cells,
            num_links=ci.num_links,
            frame=ci.frame.decode("utf-8", "replace"),
        )

    def prewarm(self, policy: PlanningPolicy = PlanningPolicy()) -> None:
        cp = policy._to_c()
        _lib().tgs_planner_prewarm(self._handle, ctypes.byref(cp))

    def copy_mesh(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        inf = self.info()
        verts = np.empty((inf.num_vertices, 3), dtype=np.float64)
        faces = np.empty((inf.num_faces, 3), dtype=np.uint32)
        trav = np.empty((inf.num_faces,), dtype=np.uint8)
        rc = _lib().tgs_planner_copy_mesh(
            self._handle,
            verts.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            faces.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32)),
            trav.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        )
        if rc != 0:
            raise RuntimeError("Failed to copy surface mesh")
        return verts, faces, trav.astype(bool)

    def query_batch(self, xyz: np.ndarray, tol: float = 0.16) -> Tuple[np.ndarray, np.ndarray]:
        pts = np.ascontiguousarray(xyz, dtype=np.float64).reshape(-1, 3)
        n = len(pts)
        out_z = np.empty((n,), dtype=np.float64)
        out_id = np.empty((n,), dtype=np.int32)
        _lib().tgs_planner_query_batch(
            self._handle,
            pts.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            n,
            float(tol),
            out_z.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_id.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        )
        return out_z, out_id

    def query_all_heights(self, x: float, y: float) -> np.ndarray:
        buf = np.empty((32,), dtype=np.float64)
        n = _lib().tgs_planner_query_all_heights(
            self._handle, float(x), float(y),
            buf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 32
        )
        return buf[: max(0, n)].copy()

    def edge_cost(self, a, b, policy: PlanningPolicy = PlanningPolicy()) -> float:
        pa = np.ascontiguousarray(a, dtype=np.float64).reshape(3)
        pb = np.ascontiguousarray(b, dtype=np.float64).reshape(3)
        cp = policy._to_c()
        return float(
            _lib().tgs_planner_edge_cost(
                self._handle,
                pa.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                pb.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(cp),
            )
        )

    def plan(self, start, goal, policy: PlanningPolicy = PlanningPolicy(), capacity: int = 4096) -> np.ndarray:
        ps = np.ascontiguousarray(start, dtype=np.float64).reshape(3)
        pg = np.ascontiguousarray(goal, dtype=np.float64).reshape(3)
        cp = policy._to_c()
        out = np.empty((capacity, 3), dtype=np.float64)
        n = _lib().tgs_planner_plan(
            self._handle,
            ps.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            pg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(cp),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            capacity,
        )
        return out[: max(0, n)].copy() if n > 0 else np.empty((0, 3), dtype=np.float64)

    def plan_in_goal_region(
        self, start, goal, max_xy: float = 0.30, max_z: float = 0.16,
        policy: PlanningPolicy = PlanningPolicy(), max_candidates: int = 8, capacity: int = 4096,
    ) -> np.ndarray:
        ps = np.ascontiguousarray(start, dtype=np.float64).reshape(3)
        pg = np.ascontiguousarray(goal, dtype=np.float64).reshape(3)
        cp = policy._to_c()
        out = np.empty((capacity, 3), dtype=np.float64)
        n = _lib().tgs_planner_plan_region(
            self._handle,
            ps.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            pg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            float(max_xy),
            float(max_z),
            int(max_candidates),
            ctypes.byref(cp),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            capacity,
        )
        return out[: max(0, n)].copy() if n > 0 else np.empty((0, 3), dtype=np.float64)

    def plan_with_fallback(
        self, start, goal, policy: PlanningPolicy = PlanningPolicy(),
        min_fallback_radius: float = 0.15, capacity: int = 4096,
    ) -> Tuple[np.ndarray, float]:
        ps = np.ascontiguousarray(start, dtype=np.float64).reshape(3)
        pg = np.ascontiguousarray(goal, dtype=np.float64).reshape(3)
        cp = policy._to_c()
        used_r = ctypes.c_double(0.0)
        out = np.empty((capacity, 3), dtype=np.float64)
        n = _lib().tgs_planner_plan_fallback(
            self._handle,
            ps.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            pg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(cp),
            float(min_fallback_radius),
            ctypes.byref(used_r),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            capacity,
        )
        route = out[: max(0, n)].copy() if n > 0 else np.empty((0, 3), dtype=np.float64)
        return route, float(used_r.value)

    def diagnose(self, start, goal, policy: PlanningPolicy = PlanningPolicy(), capacity: int = 4096) -> PlanDiagnosis:
        ps = np.ascontiguousarray(start, dtype=np.float64).reshape(3)
        pg = np.ascontiguousarray(goal, dtype=np.float64).reshape(3)
        cp = policy._to_c()
        cd = _TgsDiagC()
        out = np.empty((capacity, 3), dtype=np.float64)
        n = _lib().tgs_planner_diagnose(
            self._handle,
            ps.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            pg.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(cp),
            ctypes.byref(cd),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            capacity,
        )
        route = out[: max(0, n)].copy() if n > 0 else np.empty((0, 3), dtype=np.float64)
        return PlanDiagnosis(
            ok=bool(cd.ok),
            status=cd.status.decode("utf-8", "replace"),
            start_status=cd.start_status.decode("utf-8", "replace"),
            goal_status=cd.goal_status.decode("utf-8", "replace"),
            start_z=float(cd.start_z),
            start_clearance=float(cd.start_clearance),
            goal_z=float(cd.goal_z),
            goal_clearance=float(cd.goal_clearance),
            point_path_exists=bool(cd.point_path_exists),
            plan_ms=float(cd.plan_ms),
            route=route,
        )

    def suggest_contact(
        self, query, max_xy: float = 0.30, max_z: float = 0.16,
        policy: PlanningPolicy = PlanningPolicy(),
    ) -> Optional[np.ndarray]:
        pq = np.ascontiguousarray(query, dtype=np.float64).reshape(3)
        cp = policy._to_c()
        out = np.empty((3,), dtype=np.float64)
        rc = _lib().tgs_planner_suggest_contact(
            self._handle,
            pq.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            float(max_xy),
            float(max_z),
            ctypes.byref(cp),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        return out.copy() if rc == 1 else None

    def resolve_goal(
        self, query, max_snap_z: float = 0.25,
        policy: PlanningPolicy = PlanningPolicy(),
        is_2d: bool = False, hint_z: float = 0.0,
    ) -> Tuple[bool, np.ndarray, str]:
        pq = np.ascontiguousarray(query, dtype=np.float64).reshape(3)
        cp = policy._to_c()
        out = np.empty((3,), dtype=np.float64)
        st = ctypes.create_string_buffer(64)
        rc = _lib().tgs_planner_resolve_goal(
            self._handle,
            pq.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            float(max_snap_z),
            ctypes.byref(cp),
            1 if is_2d else 0,
            float(hint_z),
            out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            st,
            len(st),
        )
        return (rc == 1), out, st.value.decode("utf-8", "replace")


class TgsOnlineFusion:
    """Zero-copy Python wrapper over C++17 + OpenMP OnlineFusionEngine (Paper Eqs. 11-13)."""

    def __init__(self, planner: TgsPlanner, config: FusionConfig = FusionConfig()):
        self._planner_ref = planner
        cc = config._to_c()
        self._handle = _lib().tgs_fusion_create(planner._handle, ctypes.byref(cc))
        if not self._handle:
            raise RuntimeError("Failed to initialize C++ OnlineFusionEngine")

    def close(self) -> None:
        if getattr(self, "_handle", None):
            _lib().tgs_fusion_free(self._handle)
            self._handle = None

    def __del__(self):
        self.close()

    def reset(self) -> None:
        _lib().tgs_fusion_reset(self._handle)

    def set_route(self, support_route_xyz: np.ndarray) -> None:
        pts = np.ascontiguousarray(support_route_xyz, dtype=np.float64).reshape(-1, 3)
        if _lib().tgs_fusion_set_route(
            self._handle, pts.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), len(pts)
        ) != 0:
            raise ValueError("Route must have at least 2 waypoints")

    def update(self, cloud_xyz: np.ndarray, body_xyz, sensor_origin_xyz, stamp_sec: float) -> FusionResult:
        pts = np.ascontiguousarray(cloud_xyz, dtype=np.float64).reshape(-1, 3)
        body = np.ascontiguousarray(body_xyz, dtype=np.float64).reshape(3)
        origin = np.ascontiguousarray(sensor_origin_xyz, dtype=np.float64).reshape(3)
        n = len(pts)
        sm = np.empty((n,), dtype=np.uint8)
        lm = np.empty((n,), dtype=np.uint8)
        ex = np.empty((4096, 3), dtype=np.float64)
        ref = np.empty((2048, 3), dtype=np.float64)
        res = _TgsFusionResultC()
        rc = _lib().tgs_fusion_update(
            self._handle,
            pts.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            n,
            body.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            origin.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            float(stamp_sec),
            sm.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            lm.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            ex.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            len(ex),
            ref.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            len(ref),
            ctypes.byref(res),
        )
        if rc != 0:
            raise RuntimeError("tgs_fusion_update failed")
        return FusionResult(
            support_mask=sm.astype(bool),
            low_obstacle_mask=lm.astype(bool),
            exclusions=ex[: res.num_exclusions].copy(),
            reference=ref[: res.num_reference].copy(),
            diagnostics={
                "align_mode": res.align_mode.decode("utf-8", "replace"),
                "bz": res.bz,
                "gx": res.gx,
                "gy": res.gy,
                "tilt_deg": res.tilt_deg,
                "clean_cells": res.clean_cells,
                "inliers": res.inliers,
                "inlier_ratio": res.inlier_ratio,
                "mad": res.mad,
                "prior_hits": res.prior_hits,
                "ground_hits": res.ground_hits,
                "obstacle_hits": res.obstacle_hits,
                "low_obstacle_hits": res.low_obstacle_hits,
                "riser_hits": res.riser_hits,
                "landing_handoff_hits": res.landing_handoff_hits,
                "landing_handoff_active": bool(res.landing_handoff_active),
                "landing_handoff_dz": res.landing_handoff_dz,
                "on_non_flat": bool(res.on_non_flat),
                "compute_ms": res.compute_ms,
            },
        )
