"""Unified SLAM rosbag-to-TGS importer (FAST-LIO2, Point-LIO, DLIO, LOAM, LIO-SAM, KISS-ICP, RTAB-Map, Lightning-LM, HDL, Livox, Generic).

Supports ROS 1 (.bag) and ROS 2 (bag directory), both 'registered' and 'sensor' cloud layouts,
optional world frame rotations (e.g. classic LOAM /camera_init y-up -> z-up, or upside-down flip_z),
child_from_sensor extrinsics, nearest or SLERP timestamp synchronization, chunked world-frame voxel thinning,
PCD (ascii/binary/binary_compressed) reading, binary PCD + 8-column trajectory export, and optional
automatic .tgs surface building & quality audit.
"""

import json
import math
import os
import struct
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

SLAM_PRESETS: Dict[str, Dict[str, str]] = {
    "fastlio": {
        "cloud": "/cloud_registered",
        "odom": "/Odometry",
        "layout": "registered",
        "description": "FAST-LIO / FAST-LIO2 registered scans + odometry",
    },
    "navigation_lio": {
        "cloud": "/navigation_lio/deskewed",
        "odom": "/navigation_lio/odom",
        "layout": "sensor",
        "description": "Onboard LIO deskewed body-frame scans (/navigation_lio/deskewed) + odometry (/navigation_lio/odom)",
    },
    "pointlio": {
        "cloud": "/cloud_registered",
        "odom": "/aft_mapped_to_init",
        "layout": "registered",
        "description": "Point-LIO registered scans + /aft_mapped_to_init odometry",
    },
    "dlio": {
        "cloud": "/dlio/odom_node/pointcloud/deskewed",
        "odom": "/dlio/odom_node/odom",
        "layout": "sensor",
        "description": "DLIO (Direct LiDAR-Inertial Odometry) deskewed scans + odometry",
    },
    "loam": {
        "cloud": "/velodyne_cloud_registered",
        "odom": "/aft_mapped_to_init",
        "layout": "registered",
        "frame_rotation": "loam_camera_init",
        "description": "Classic LOAM (loam_velodyne) /camera_init (y-up auto-rotated to ROS z-up)",
    },
    "aloam": {
        "cloud": "/velodyne_cloud_registered",
        "odom": "/aft_mapped_to_init",
        "layout": "registered",
        "description": "A-LOAM / F-LOAM / LeGO-LOAM z-up registered scans + /aft_mapped_to_init",
    },
    "lio_sam": {
        "cloud": "/lio_sam/mapping/cloud_registered",
        "odom": "/lio_sam/mapping/odometry",
        "layout": "registered",
        "description": "LIO-SAM registered mapping cloud + odometry",
    },
    "lightning_lm": {
        "cloud": "/cloud_registered",
        "odom": "/Odometry",
        "layout": "registered",
        "description": "Lightning-LM registered scans + odometry (or pass native global.pcd directly to build)",
    },
    "kiss_icp": {
        "cloud": "/kiss/frame",
        "odom": "/kiss/odometry",
        "layout": "sensor",
        "description": "KISS-ICP sensor-frame scans + odometry",
    },
    "rtabmap": {
        "cloud": "/rtabmap/odom_filtered_input_scan",
        "odom": "/odom",
        "layout": "sensor",
        "description": "RTAB-Map ICP / RGB-D sensor cloud + odometry",
    },
    "hdl": {
        "cloud": "/velodyne_points",
        "odom": "/odom",
        "layout": "sensor",
        "description": "HDL-Graph-SLAM / hdl_localization raw scans + /odom",
    },
    "livox": {
        "cloud": "/livox/lidar",
        "odom": "/odom",
        "layout": "sensor",
        "description": "Livox Mid-360s CustomMsg + /odom (with tag confidence filter)",
    },
    "generic": {
        "cloud": "/points",
        "odom": "/odom",
        "layout": "sensor",
        "description": "Generic sensor_msgs/PointCloud2 + nav_msgs/Odometry",
    },
}

# Exact world-frame rotations into standard ROS z-up (x-forward, y-left, z-up):
# Each entry maps name -> (R_ros_from_src, q_ros_from_src_xyzw).
FRAME_ROTATIONS: Dict[str, Tuple[np.ndarray, np.ndarray]] = {
    "none": (
        np.eye(3, dtype=np.float64),
        np.array([0.0, 0.0, 0.0, 1.0], dtype=np.float64),
    ),
    "loam_camera_init": (
        np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=np.float64),
        np.array([0.5, 0.5, 0.5, 0.5], dtype=np.float64),
    ),
    "flip_z": (
        np.array([[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]], dtype=np.float64),
        np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64),
    ),
}


def quat_to_rot(q: np.ndarray) -> np.ndarray:
    x, y, z, w = q / max(1e-12, float(np.linalg.norm(q)))
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ],
        dtype=np.float64,
    )


def quat_mul(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    ax, ay, az, aw = a
    bx, by, bz, bw = b
    q = np.array(
        [
            aw * bx + ax * bw + ay * bz - az * by,
            aw * by - ax * bz + ay * bw + az * bx,
            aw * bz + ax * by - ay * bx + az * bw,
            aw * bw - ax * bx - ay * by - az * bz,
        ],
        dtype=np.float64,
    )
    return q / max(1e-12, float(np.linalg.norm(q)))


def quat_slerp(q0: np.ndarray, q1: np.ndarray, alpha: float) -> np.ndarray:
    q0 = q0 / max(1e-12, float(np.linalg.norm(q0)))
    q1 = q1 / max(1e-12, float(np.linalg.norm(q1)))
    dot = float(np.dot(q0, q1))
    if dot < 0.0:
        q1 = -q1
        dot = -dot
    if dot > 0.9995:
        out = q0 + alpha * (q1 - q0)
        return out / max(1e-12, float(np.linalg.norm(out)))
    theta0 = math.acos(max(-1.0, min(1.0, dot)))
    s0 = math.sin((1.0 - alpha) * theta0) / math.sin(theta0)
    s1 = math.sin(alpha * theta0) / math.sin(theta0)
    out = s0 * q0 + s1 * q1
    return out / max(1e-12, float(np.linalg.norm(out)))


@dataclass
class TimedPose:
    stamp: float
    xyz: np.ndarray
    quat: np.ndarray  # x, y, z, w


def parse_extrinsic(ext: Optional[List[float]]) -> Tuple[np.ndarray, np.ndarray]:
    if not ext:
        return np.zeros(3, dtype=np.float64), np.array([0.0, 0.0, 0.0, 1.0], dtype=np.float64)
    if len(ext) != 7:
        raise ValueError("Extrinsic must have 7 floats: tx ty tz qx qy qz qw")
    t = np.asarray(ext[:3], dtype=np.float64)
    q = np.asarray(ext[3:7], dtype=np.float64)
    n = float(np.linalg.norm(q))
    if not np.isfinite(t).all() or not np.isfinite(q).all() or n < 1e-6:
        raise ValueError("Non-finite or zero quaternion in extrinsic")
    return t, q / n


def match_pose(
    poses: List[TimedPose], times: np.ndarray, t: float, max_skew: float, interpolate: bool
) -> Tuple[Optional[TimedPose], float]:
    if len(poses) == 0:
        return None, float("inf")
    idx = int(np.searchsorted(times, t))
    if interpolate:
        if idx < len(times) and abs(times[idx] - t) <= 1e-9:
            return poses[idx], 0.0
        if idx == 0 or idx >= len(times):
            return None, float("inf")
        p0, p1 = poses[idx - 1], poses[idx]
        dt0 = t - p0.stamp
        dt1 = p1.stamp - t
        span = p1.stamp - p0.stamp
        max_span = max(0.25, 4.0 * max_skew)
        if span <= 1e-9 or span > max_span or min(dt0, dt1) > max_skew:
            return None, min(dt0, dt1)
        alpha = dt0 / span
        xyz = (1.0 - alpha) * p0.xyz + alpha * p1.xyz
        quat = quat_slerp(p0.quat, p1.quat, alpha)
        return TimedPose(t, xyz, quat), min(dt0, dt1)
    best_i = -1
    best_dt = float("inf")
    for cand in (idx - 1, idx):
        if 0 <= cand < len(times):
            dt = abs(float(times[cand]) - t)
            if dt < best_dt:
                best_dt = dt
                best_i = cand
    if best_i >= 0 and best_dt <= max_skew:
        return poses[best_i], best_dt
    return None, best_dt


def voxel_thin(pts: np.ndarray, voxel_size: float) -> np.ndarray:
    if voxel_size <= 0.0 or len(pts) == 0:
        return pts
    grid = np.floor(pts / voxel_size).astype(np.int64)
    # Deterministic first-point-per-voxel selection via structured view.
    order = np.lexsort((grid[:, 2], grid[:, 1], grid[:, 0]))
    sorted_g = grid[order]
    keep = np.ones(len(sorted_g), dtype=bool)
    keep[1:] = np.any(sorted_g[1:] != sorted_g[:-1], axis=1)
    return pts[order[keep]]


def _lzf_decompress(src: bytes, expected_size: int) -> bytearray:
    """Pure-Python LZF decompressor for PCL DATA binary_compressed PCD files."""
    dst = bytearray(expected_size)
    n = len(src)
    ip = 0
    op = 0
    while ip < n:
        ctrl = src[ip]
        ip += 1
        if ctrl < 32:
            ln = ctrl + 1
            dst[op : op + ln] = src[ip : ip + ln]
            ip += ln
            op += ln
        else:
            ln = ctrl >> 5
            ref = op - ((ctrl & 0x1F) << 8) - 1
            if ln == 7:
                ln += src[ip]
                ip += 1
            ref -= src[ip]
            ip += 1
            ln += 2
            # Byte-by-byte copy handles overlapping back-references correctly.
            if ref + ln <= op:
                dst[op : op + ln] = dst[ref : ref + ln]
                op += ln
            else:
                for _ in range(ln):
                    dst[op] = dst[ref]
                    op += 1
                    ref += 1
    return dst


def read_pcd_xyz(path: str, max_points: int = 300000) -> np.ndarray:
    """Read finite XYZ coordinates from ASCII, binary, or binary_compressed PCD files."""
    fields: List[str] = []
    sizes: List[int] = []
    types: List[str] = []
    counts: List[int] = []
    data_fmt = ""
    n_pts = 0
    tmap = {
        ("F", 4): "<f4", ("F", 8): "<f8",
        ("I", 4): "<i4", ("U", 4): "<u4",
        ("I", 2): "<i2", ("U", 2): "<u2",
        ("I", 1): "<i1", ("U", 1): "<u1",
    }
    with open(path, "rb") as f:
        while True:
            raw = f.readline()
            if not raw:
                break
            line = raw.decode("ascii", errors="ignore").strip()
            if not line or line.startswith("#"):
                continue
            toks = line.split()
            key = toks[0].upper()
            if key == "FIELDS":
                fields = toks[1:]
            elif key == "SIZE":
                sizes = [int(v) for v in toks[1:]]
            elif key == "TYPE":
                types = toks[1:]
            elif key == "COUNT":
                counts = [int(v) for v in toks[1:]]
            elif key == "POINTS":
                n_pts = int(toks[1])
            elif key == "DATA":
                data_fmt = toks[1].lower()
                break
        if not counts:
            counts = [1] * len(fields)
        if n_pts <= 0 or not all(k in fields for k in ("x", "y", "z")):
            return np.empty((0, 3), dtype=np.float64)

        if data_fmt == "binary":
            dt_fields = []
            row_bytes = 0
            for name, sz, tp, cnt in zip(fields, sizes, types, counts):
                np_t = tmap.get((tp.upper(), sz), f"|V{sz}")
                dt_fields.append((name, np_t if cnt == 1 else (np_t, cnt)))
                row_bytes += sz * cnt
            buf = f.read(n_pts * row_bytes)
            arr = np.frombuffer(buf, dtype=np.dtype(dt_fields))
            stride = max(1, len(arr) // max_points) if max_points > 0 else 1
            arr = arr[::stride]
            pts = np.column_stack([arr["x"], arr["y"], arr["z"]]).astype(np.float64)
        elif data_fmt == "binary_compressed":
            hdr = f.read(8)
            if len(hdr) < 8:
                return np.empty((0, 3), dtype=np.float64)
            comp_size, uncomp_size = struct.unpack("<II", hdr)
            dst = _lzf_decompress(f.read(comp_size), uncomp_size)
            buf = memoryview(dst)
            cols = {}
            off = 0
            for name, sz, tp, cnt in zip(fields, sizes, types, counts):
                blen = sz * cnt * n_pts
                if name in ("x", "y", "z"):
                    cols[name] = np.frombuffer(buf[off : off + blen], dtype=tmap[(tp.upper(), sz)])
                off += blen
            stride = max(1, n_pts // max_points) if max_points > 0 else 1
            pts = np.column_stack([cols["x"][::stride], cols["y"][::stride], cols["z"][::stride]]).astype(np.float64)
        elif data_fmt == "ascii":
            ix, iy, iz = fields.index("x"), fields.index("y"), fields.index("z")
            max_i = max(ix, iy, iz)
            rows = []
            for raw in f:
                toks = raw.decode("ascii", errors="ignore").split()
                if len(toks) > max_i:
                    rows.append((float(toks[ix]), float(toks[iy]), float(toks[iz])))
            pts = np.asarray(rows, dtype=np.float64).reshape(-1, 3)
            if max_points > 0 and len(pts) > max_points:
                pts = pts[:: max(1, len(pts) // max_points)]
        else:
            return np.empty((0, 3), dtype=np.float64)

    finite = np.all(np.isfinite(pts), axis=1)
    return pts[finite]


def write_binary_pcd(path: Path, xyz: np.ndarray) -> None:
    pts = np.ascontiguousarray(xyz, dtype=np.float32).reshape(-1, 3)
    header = (
        "# .PCD v0.7 - Point Cloud Data file format\n"
        "VERSION 0.7\n"
        "FIELDS x y z\n"
        "SIZE 4 4 4\n"
        "TYPE F F F\n"
        "COUNT 1 1 1\n"
        f"WIDTH {len(pts)}\n"
        "HEIGHT 1\n"
        "VIEWPOINT 0 0 0 1 0 0 0\n"
        f"POINTS {len(pts)}\n"
        "DATA binary\n"
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        f.write(header.encode("ascii"))
        f.write(pts.tobytes())


def write_trajectory(path: Path, poses: List[TimedPose]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for p in poses:
            f.write(
                f"{p.stamp:.9f} {p.xyz[0]:.6f} {p.xyz[1]:.6f} {p.xyz[2]:.6f} "
                f"{p.quat[0]:.6f} {p.quat[1]:.6f} {p.quat[2]:.6f} {p.quat[3]:.6f}\n"
            )


def _unpack_pc2(msg) -> np.ndarray:
    """Read organized or unorganized XYZ, honoring strides, byte order and field types."""
    fields = {f.name: f for f in msg.fields}
    step, w, h = int(msg.point_step), int(msg.width), int(msg.height)
    if not w or not h:
        return np.empty((0, 3), dtype=np.float64)
    row = int(getattr(msg, "row_step", w * step))
    buf = memoryview(msg.data).cast("B")
    if min(step, w, h) <= 0 or row < w * step or len(buf) < h * row:
        raise ValueError("Truncated or inconsistent PointCloud2 layout")
    order = ">" if getattr(msg, "is_bigendian", False) else "<"
    columns = []
    for key in "xyz":
        field = fields.get(key)
        if field is None or field.datatype not in (7, 8) or getattr(field, "count", 1) != 1:
            raise ValueError("PointCloud2 requires scalar float32 or float64 XYZ")
        dt = np.dtype(order + ("f4" if field.datatype == 7 else "f8"))
        if field.offset < 0 or field.offset + dt.itemsize > step:
            raise ValueError("PointCloud2 field outside point_step")
        columns.append(np.ndarray((h, w), dt, buffer=buf, offset=field.offset,
                                  strides=(row, step)).ravel())
    pts = np.column_stack(columns).astype(np.float64, copy=False)
    return pts[np.isfinite(pts).all(axis=1) & (np.abs(pts).sum(axis=1) > 1e-6)]


def _unpack_livox_custom(msg, filter_low_conf: bool = True) -> np.ndarray:
    pts = []
    for p in msg.points:
        if filter_low_conf:
            # Livox Mid-360s low-confidence bits 4:5 (0x10 / 0x20, matches Hardware Shield #1)
            if (int(p.tag) & 0x30) in (0x10, 0x20):
                continue
        if math.isfinite(p.x) and math.isfinite(p.y) and math.isfinite(p.z):
            if p.x != 0.0 or p.y != 0.0 or p.z != 0.0:
                pts.append((p.x, p.y, p.z))
    return np.asarray(pts, dtype=np.float64).reshape(-1, 3) if pts else np.empty((0, 3), dtype=np.float64)


def _stamp_sec(header) -> float:
    st = header.stamp
    if hasattr(st, "to_sec"):
        return float(st.to_sec())
    if hasattr(st, "sec") and hasattr(st, "nanosec"):
        return float(st.sec) + float(st.nanosec) * 1e-9
    return float(st.secs) + float(st.nsecs) * 1e-9


def _iter_bag_messages(bag_path: Path, topics: List[str]):
    """Yield (topic, msg) from a ROS 1 .bag, a directory of split .bag volumes, or a ROS 2 bag directory."""
    if bag_path.is_dir():
        split_bags = sorted(bag_path.glob("*.bag"),
                            key=lambda f: [int(v) if v.isdigit() else v for v in re.split(r"(\d+)", f.name)])
        if split_bags:
            for sub in split_bags:
                yield from _iter_bag_messages(sub, topics)
            return
    if bag_path.is_file():
        try:
            import rosbag  # type: ignore

            with rosbag.Bag(str(bag_path), "r") as bag:
                for topic, msg, _ in bag.read_messages(topics=topics):
                    yield topic, msg
            return
        except ImportError:
            pass
    # Fallback / ROS 2: use rosbags if installed, else rosbag2_py.
    try:
        from rosbags.highlevel import AnyReader  # type: ignore

        with AnyReader([bag_path]) as reader:
            conns = [c for c in reader.connections if c.topic in topics]
            for conn, _, rawdata in reader.messages(connections=conns):
                yield conn.topic, reader.deserialize(rawdata, conn.msgtype)
        return
    except ImportError:
        pass
    try:
        import rosbag2_py  # type: ignore
        from rclpy.serialization import deserialize_message  # type: ignore
        from rosidl_runtime_py.utilities import get_message  # type: ignore

        storage = rosbag2_py.StorageOptions(uri=str(bag_path), storage_id="")
        conv = rosbag2_py.ConverterOptions("", "")
        reader = rosbag2_py.SequentialReader()
        reader.open(storage, conv)
        tmap = {t.name: t.type for t in reader.get_all_topics_and_types()}
        while reader.has_next():
            topic, data, _ = reader.read_next()
            if topic in topics and topic in tmap:
                yield topic, deserialize_message(data, get_message(tmap[topic]))
        return
    except ImportError as exc:
        raise RuntimeError(
            "No bag reader available (need ROS 1 'rosbag', ROS 2 'rosbag2_py', or 'pip install rosbags')"
        ) from exc


def export_from_bag(
    bag_path: str,
    out_dir: str,
    *,
    preset: str = "generic",
    cloud_topic: Optional[str] = None,
    odom_topic: Optional[str] = None,
    layout: Optional[str] = None,
    frame_rotation: Optional[str] = None,
    extrinsic: Optional[List[float]] = None,
    max_skew: float = 0.03,
    interpolate: bool = False,
    stride: int = 1,
    limit: int = 0,
    voxel: float = 0.045,
    support_view_height: float = 0.0,
    support_view_depth: float = 0.0,
    support_view_radius: float = 0.0,
    support_view_close_uphill: float = 0.0,
    obstacle_view_height: float = 0.0,
    min_range: float = 0.0,
    max_range: float = 0.0,
    chunk_frames: int = 160,
) -> Dict[str, object]:
    """Extract registered map.pcd + sensor trajectory.txt from a SLAM rosbag."""
    if preset not in SLAM_PRESETS:
        raise ValueError(f"Unknown preset '{preset}'. Choose from {sorted(SLAM_PRESETS)}")
    limits = (
        voxel, min_range, max_range, max_skew,
        support_view_height, support_view_depth,
        support_view_radius, support_view_close_uphill, obstacle_view_height,
    )
    if not all(math.isfinite(x) and x >= 0 for x in limits) or (max_range and max_range <= min_range):
        raise ValueError("Invalid voxel, range, skew or support limits")
    if stride < 1 or limit < 0 or chunk_frames < 1:
        raise ValueError("Invalid stride, frame limit or chunk size")
    separate = (support_view_height > 0 or support_view_depth > 0 or
                support_view_radius > 0 or support_view_close_uphill > 0)
    cfg = SLAM_PRESETS[preset]
    c_topic = cloud_topic or cfg["cloud"]
    o_topic = odom_topic or cfg["odom"]
    c_layout = layout or cfg["layout"]
    rot_name = frame_rotation if frame_rotation is not None else cfg.get("frame_rotation", "none")
    if rot_name not in FRAME_ROTATIONS:
        raise ValueError(f"Unknown frame_rotation '{rot_name}'. Choose from {sorted(FRAME_ROTATIONS)}")
    R_world, q_world = FRAME_ROTATIONS[rot_name]
    use_world_rot = rot_name != "none"
    ext_t, ext_q = parse_extrinsic(extrinsic)
    ext_R = quat_to_rot(ext_q)

    bag = Path(bag_path)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    poses: List[TimedPose] = []
    for topic, msg in _iter_bag_messages(bag, [o_topic]):
        if topic != o_topic:
            continue
        p = msg.pose.pose.position
        q = msg.pose.pose.orientation
        xyz = np.array([p.x, p.y, p.z], dtype=np.float64)
        quat = np.array([q.x, q.y, q.z, q.w], dtype=np.float64)
        if np.isfinite(xyz).all() and np.isfinite(quat).all() and np.linalg.norm(quat) > 1e-6:
            poses.append(TimedPose(_stamp_sec(msg.header), xyz, quat / np.linalg.norm(quat)))
    poses.sort(key=lambda item: item.stamp)
    times = np.array([p.stamp for p in poses], dtype=np.float64)

    sensor_traj: List[TimedPose] = []
    clouds: List[np.ndarray] = []
    support_clouds: List[np.ndarray] = []
    full_chunks: List[np.ndarray] = []
    support_chunks: List[np.ndarray] = []

    def flush():
        for batch, chunks in ((clouds, full_chunks), (support_clouds, support_chunks)):
            if batch:
                chunks.append(voxel_thin(np.vstack(batch), voxel))
                batch.clear()

    seen = 0
    matched = 0
    max_seen_skew = 0.0

    for topic, msg in _iter_bag_messages(bag, [c_topic]):
        if topic != c_topic:
            continue
        seen += 1
        if stride > 1 and ((seen - 1) % stride != 0):
            continue
        t = _stamp_sec(msg.header)
        pose, skew = match_pose(poses, times, t, max_skew, interpolate)
        if pose is None:
            continue
        if hasattr(msg, "points") and not hasattr(msg, "fields"):
            pts = _unpack_livox_custom(msg)
        else:
            pts = _unpack_pc2(msg)
        if len(pts) == 0:
            continue
        R_map_child = quat_to_rot(pose.quat)
        sensor_pos = pose.xyz + R_map_child @ ext_t
        sensor_quat = quat_mul(pose.quat, ext_q)
        if min_range or max_range:
            local = pts if c_layout == "sensor" else pts - sensor_pos
            r2 = np.sum(local ** 2, axis=1)
            mask = r2 >= min_range ** 2
            if max_range:
                mask &= r2 <= max_range ** 2
            pts = pts[mask]
            if not len(pts):
                continue
        if c_layout == "sensor":
            R_map_sensor = R_map_child @ ext_R
            pts = pts @ R_map_sensor.T + sensor_pos
        if use_world_rot:
            pts = pts @ R_world.T
            sensor_pos = R_world @ sensor_pos
            sensor_quat = quat_mul(q_world, sensor_quat)
        # Select before thinning. A higher return in a shared voxel must
        # never displace a valid tread, especially when looking downhill.
        pts = pts.astype(np.float32)
        if obstacle_view_height > 0.0:
            obs_keep = (pts[:, 2] - sensor_pos[2]) <= obstacle_view_height
            if obs_keep.any():
                clouds.append(pts[obs_keep])
        else:
            clouds.append(pts)
        if separate:
            dz = pts[:, 2] - sensor_pos[2]
            dxy2 = (pts[:, 0] - sensor_pos[0]) ** 2 + (pts[:, 1] - sensor_pos[1]) ** 2
            keep = np.ones(len(pts), dtype=bool)
            if support_view_height:
                if support_view_close_uphill > support_view_height:
                    keep &= (dz <= support_view_height) | ((dxy2 <= 1.6 * 1.6) & (dz <= support_view_close_uphill))
                else:
                    keep &= dz <= support_view_height
            if support_view_depth:
                keep &= dz >= -support_view_depth
            if support_view_radius:
                keep &= dxy2 <= support_view_radius * support_view_radius
            if keep.any():
                support_clouds.append(pts[keep])
        if len(clouds) >= chunk_frames:
            flush()
        sensor_traj.append(TimedPose(t, sensor_pos, sensor_quat))
        matched += 1
        max_seen_skew = max(max_seen_skew, skew)
        if limit > 0 and matched >= limit:
            break

    flush()
    if separate and not support_chunks:
        raise RuntimeError("No ground support in the configured height window")
    if len(sensor_traj) < 3 or not full_chunks:
        raise RuntimeError(
            f"Insufficient matched frames ({matched}/{seen}) on topics cloud={c_topic}, odom={o_topic}"
        )

    merged = np.vstack(full_chunks)
    if voxel > 0.0:
        merged = voxel_thin(merged, voxel)
    pcd_path = out / "map.pcd"
    traj_path = out / "trajectory.txt"
    write_binary_pcd(pcd_path, merged)
    write_trajectory(traj_path, sensor_traj)

    support_pcd_path = ""
    if separate:
        sup_merged = np.vstack(support_chunks)
        if voxel > 0.0:
            sup_merged = voxel_thin(sup_merged, voxel)
        sp = out / "support_view.pcd"
        write_binary_pcd(sp, sup_merged)
        support_pcd_path = str(sp)

    meta = {
        "bag": str(bag),
        "preset": preset,
        "cloud_topic": c_topic,
        "odom_topic": o_topic,
        "layout": c_layout,
        "frame_rotation": rot_name,
        "odom_poses": len(poses),
        "clouds_seen": seen,
        "clouds_matched": matched,
        "max_skew_ms": round(max_seen_skew * 1000.0, 3),
        "points_exported": int(len(merged)),
        "pcd": str(pcd_path),
        "support_pcd": support_pcd_path,
        "support_view_height_m": float(support_view_height),
        "support_view_depth_m": float(support_view_depth),
        "range_m": [min_range, max_range],
        "voxel_m": voxel,
        "trajectory": str(traj_path),
    }
    (out / "registration.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta
