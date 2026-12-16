#!/usr/bin/env python3
"""Example: Raw LiDAR rosbag -> KISS-ICP LiDAR Odometry -> TGS-Planner (.tgs) + Audit.

Requires `kiss-icp` and `rosbags` (or ROS 1 `rosbag`). Demonstrates building a multi-level
TGS surface map directly from raw un-localized LiDAR scans with NO pre-recorded odometry.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

# Allow running directly from repo root.
REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "python"))

from tgs_py.slam_import import (  # noqa: E402
    TimedPose,
    _iter_bag_messages,
    _stamp_sec,
    _unpack_livox_custom,
    _unpack_pc2,
    voxel_thin,
    write_binary_pcd,
    write_trajectory,
)


def rot_to_quat(R: np.ndarray) -> np.ndarray:
    tr = float(np.trace(R))
    if tr > 0.0:
        s = 2.0 * np.sqrt(tr + 1.0)
        return np.array([(R[2, 1] - R[1, 2]) / s, (R[0, 2] - R[2, 0]) / s, (R[1, 0] - R[0, 1]) / s, 0.25 * s])
    i = int(np.argmax(np.diag(R)))
    j, k = (i + 1) % 3, (i + 2) % 3
    s = 2.0 * np.sqrt(1.0 + R[i, i] - R[j, j] - R[k, k])
    q = np.zeros(4, dtype=np.float64)
    q[i] = 0.25 * s
    q[j] = (R[i, j] + R[j, i]) / s
    q[k] = (R[i, k] + R[k, i]) / s
    q[3] = (R[k, j] - R[j, k]) / s
    return q / max(1e-12, float(np.linalg.norm(q)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("bag", help="Input ROS 1 .bag or ROS 2 bag directory")
    ap.add_argument("--cloud", default="/velodyne_points", help="Raw LiDAR PointCloud2 or Livox CustomMsg topic")
    ap.add_argument("--out", required=True, help="Output directory")
    ap.add_argument("--sensor-height", type=float, default=0.48, help="Nominal LiDAR height above floor (m)")
    ap.add_argument("--pitch-deg", type=float, default=0.0, help="Initial sensor pitch leveling angle (deg)")
    ap.add_argument("--voxel", type=float, default=0.045, help="Output map voxel thinning size (m)")
    ap.add_argument("--limit", type=int, default=150, help="Max frames to process (0=all)")
    args = ap.parse_args()

    from kiss_icp.config import KISSConfig  # type: ignore
    from kiss_icp.kiss_icp import KissICP  # type: ignore

    cfg = KISSConfig()
    cfg.data.deskew = False
    cfg.data.max_range = 30.0
    cfg.data.min_range = 0.35
    if getattr(cfg.mapping, "voxel_size", None) is None:
        cfg.mapping.voxel_size = 0.35
    odometry = KissICP(config=cfg)

    pr = np.radians(args.pitch_deg)
    R_init = np.array(
        [[np.cos(pr), 0.0, np.sin(pr)], [0.0, 1.0, 0.0], [-np.sin(pr), 0.0, np.cos(pr)]],
        dtype=np.float64,
    )

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    clouds = []
    poses = []
    n_frames = 0

    for _, msg in _iter_bag_messages(Path(args.bag), [args.cloud]):
        pts = _unpack_livox_custom(msg) if (hasattr(msg, "points") and not hasattr(msg, "fields")) else _unpack_pc2(msg)
        if len(pts) < 100:
            continue
        t = _stamp_sec(msg.header)
        ts = np.zeros(len(pts), dtype=np.float64)
        odometry.register_frame(pts, ts)
        T = odometry.last_pose  # 4x4 map_from_sensor
        R_map = R_init @ T[:3, :3]
        p_map = R_init @ T[:3, 3]
        pts_ds = voxel_thin(pts, args.voxel)
        clouds.append(pts_ds @ R_map.T + p_map)
        poses.append(TimedPose(t, p_map, rot_to_quat(R_map)))
        n_frames += 1
        if args.limit > 0 and n_frames >= args.limit:
            break

    if n_frames < 3:
        raise RuntimeError(f"Too few frames ({n_frames}) extracted from {args.bag} topic {args.cloud}")

    merged = voxel_thin(np.vstack(clouds), args.voxel)
    pcd_path = out_dir / "map.pcd"
    traj_path = out_dir / "trajectory.txt"
    write_binary_pcd(pcd_path, merged)
    write_trajectory(traj_path, poses)

    summary = {
        "slam": "kiss_icp",
        "bag": str(args.bag),
        "cloud_topic": args.cloud,
        "frames": n_frames,
        "points": int(len(merged)),
        "pcd": str(pcd_path),
        "trajectory": str(traj_path),
    }
    (out_dir / "kiss_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
