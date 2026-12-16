#!/usr/bin/env python3
"""Generate a clean synthetic two-level staircase (map.pcd + trajectory.txt) for instant demos."""

import argparse
from pathlib import Path
import numpy as np


def write_binary_pcd(path: Path, pts: np.ndarray) -> None:
    arr = np.ascontiguousarray(pts, dtype=np.float32).reshape(-1, 3)
    hdr = (
        "# .PCD v0.7 - Point Cloud Data file format\n"
        "VERSION 0.7\nFIELDS x y z\nSIZE 4 4 4\nTYPE F F F\nCOUNT 1 1 1\n"
        f"WIDTH {len(arr)}\nHEIGHT 1\nVIEWPOINT 0 0 0 1 0 0 0\nPOINTS {len(arr)}\nDATA binary\n"
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        f.write(hdr.encode("ascii"))
        f.write(arr.tobytes())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, help="Output directory for map.pcd and trajectory.txt")
    ap.add_argument("--sensor-height", type=float, default=0.50)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    # Lower landing x in [0.0, 2.2], z=0.0; 10 steps (run=0.30m, rise=0.16m) x in [2.2, 5.2], z=0.16..1.60;
    # Upper landing x in [5.2, 7.6], z=1.60; width y in [-1.1, 1.1] + side walls + ceiling slab.
    pts = []
    # Lower landing
    xs = np.arange(0.0, 2.201, 0.03)
    ys = np.arange(-1.1, 1.101, 0.03)
    gx, gy = np.meshgrid(xs, ys, indexing="ij")
    pts.append(np.column_stack((gx.ravel(), gy.ravel(), np.zeros(gx.size))))

    # 10 stair treads + risers
    for k in range(10):
        x0 = 2.2 + k * 0.30
        x1 = x0 + 0.30
        z_lo = k * 0.16
        z_hi = (k + 1) * 0.16
        # Riser
        ry, rz = np.meshgrid(ys, np.arange(z_lo, z_hi + 0.001, 0.03), indexing="ij")
        pts.append(np.column_stack((np.full(ry.size, x0), ry.ravel(), rz.ravel())))
        # Tread
        tx, ty = np.meshgrid(np.arange(x0, x1 + 0.001, 0.03), ys, indexing="ij")
        pts.append(np.column_stack((tx.ravel(), ty.ravel(), np.full(tx.size, z_hi))))

    # Upper landing (with a localized box obstacle at x in [6.1, 6.5], y in [-0.95, -0.45])
    ux, uy = np.meshgrid(np.arange(5.2, 7.601, 0.03), ys, indexing="ij")
    pts.append(np.column_stack((ux.ravel(), uy.ravel(), np.full(ux.size, 1.60))))

    # Side walls along y = +-1.15m
    wx = np.arange(0.0, 7.601, 0.05)
    for y_wall in (-1.15, 1.15):
        w_pts = []
        for x in wx:
            z_base = 0.0 if x < 2.2 else (1.60 if x >= 5.2 else ((int((x - 2.2) / 0.30) + 1) * 0.16))
            zs = np.arange(z_base, z_base + 1.4, 0.06)
            w_pts.append(np.column_stack((np.full(len(zs), x), np.full(len(zs), y_wall), zs)))
        pts.append(np.vstack(w_pts))

    # Small box obstacle on upper landing right side
    bx, by, bz = np.meshgrid(
        np.arange(6.1, 6.55, 0.04), np.arange(-0.95, -0.45, 0.04), np.arange(1.62, 1.95, 0.04)
    )
    pts.append(np.column_stack((bx.ravel(), by.ravel(), bz.ravel())))

    cloud = np.vstack(pts)
    write_binary_pcd(out / "map.pcd", cloud)

    # Sensor trajectory climbing smoothly along y=0 at height z_surface + sensor_height
    traj_xs = np.linspace(0.4, 7.2, 140)
    with open(out / "trajectory.txt", "w", encoding="utf-8") as f:
        for i, x in enumerate(traj_xs):
            if x < 2.2:
                z_s = 0.0
            elif x >= 5.2:
                z_s = 1.60
            else:
                z_s = (x - 2.2) / 3.0 * 1.60
            f.write(f"{i * 0.1:.6f} {x:.6f} 0.000000 {z_s + args.sensor_height:.6f} 0 0 0 1\n")

    print(f"Generated synthetic stairs: {len(cloud)} pts, {len(traj_xs)} poses -> {out}")


if __name__ == "__main__":
    main()
