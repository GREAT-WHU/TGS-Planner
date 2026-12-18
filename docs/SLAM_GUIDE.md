# SLAM Front-End Integration Guide

TGS-Planner is **SLAM-agnostic**: any LiDAR or LiDAR-inertial SLAM system that outputs a registered 3D point cloud (`map.pcd` in ASCII, binary, or PCL `binary_compressed` format) and a 6-DoF sensor trajectory (`trajectory.txt` in TUM format `t x y z qx qy qz qw`) can build a multi-level `.tgs` traversability surface and run both `SurfacePlanner` and `OnlineFusionEngine`.

---

## 1. One-Command Bag Import (`python3 -m tgs_py from-bag`)

`tgs_py` natively reads **ROS 1 `.bag`** and **ROS 2 `rosbag2` (`.db3` / `.mcap`)** recordings with built-in presets for common SLAM front-ends, world-frame axis conversion (`--frame-rotation`), sensor-to-body extrinsics (`--extrinsic tx ty tz qx qy qz qw`), nearest or SLERP timestamp synchronization (`--interpolate`), batched world-frame voxel thinning, density-mode `--sensor-height auto` calibration (supporting ASCII, binary, and LZF `binary_compressed` PCDs), automatic `tgs_build` surface construction, and quality auditing.

### Supported SLAM Presets

| Preset (`--preset`) | Cloud Topic | Pose / Odometry Topic | Layout (`--layout`) | World Frame Rotation (`--frame-rotation`) | Notes |
|---|---|---|---|---|---|
| `fastlio` | `/cloud_registered` | `/Odometry` | `registered` | `none` | FAST-LIO / FAST-LIO2 (`camera_init` → `body`, Z-up) |
| `pointlio` | `/cloud_registered` | `/aft_mapped_to_init` | `registered` | `none` | Point-LIO registered scans + odometry |
| `dlio` | `/dlio/odom_node/pointcloud/deskewed` | `/dlio/odom_node/odom` | `sensor` | `none` | DLIO (Direct LiDAR-Inertial Odometry) deskewed scans |
| `loam` | `/velodyne_cloud_registered` | `/aft_mapped_to_init` | `registered` | `loam_camera_init` | Classic `loam_velodyne` (`y`-up `/camera_init` auto-rotated to ROS `z`-up) |
| `aloam` | `/velodyne_cloud_registered` | `/aft_mapped_to_init` | `registered` | `none` | A-LOAM / F-LOAM / LeGO-LOAM (already ROS `z`-up) |
| `lio_sam` | `/lio_sam/mapping/cloud_registered` | `/lio_sam/mapping/odometry` | `registered` | `none` | LIO-SAM registered keyframes + odometry |
| `lightning_lm` | `/cloud_registered` | `/Odometry` | `registered` | `none` | Lightning-LM (or feed native `binary_compressed` `global.pcd` directly to `tgs_py build`) |
| `kiss_icp` | `/kiss/frame` | `/kiss/odometry` | `sensor` | `none` | KISS-ICP pure-LiDAR odometry |
| `rtabmap` | `/rtabmap/odom_filtered_input_scan` | `/odom` | `sensor` | `none` | RTAB-Map `icp_odometry` / RGB-D sensor scans |
| `hdl` | `/velodyne_points` | `/odom` | `sensor` | `none` | HDL-Graph-SLAM / `hdl_localization` raw scans + `/odom` |
| `livox` | `/livox/lidar` | `/odom` | `sensor` | `none` | Livox Mid-360S `CustomMsg` (with tag confidence filter) |
| `navigation_lio` | `/navigation_lio/deskewed` | `/navigation_lio/odom` | `sensor` | `none` | Deskewed body scans and matching odometry. See the [height-window example](ENGINEERING.md). |
| `generic` | `/points` *(override `--cloud`)* | `/odom` *(override `--odom`)* | `sensor` | `none` | Any custom `PointCloud2` + `Odometry` |

### Examples

```bash
export PYTHONPATH=/path/to/TGS-Planner/python:$PYTHONPATH

# 1. FAST-LIO2 rosbag -> map.pcd + trajectory.txt + site.tgs + quality.json
python3 -m tgs_py from-bag fastlio_staircase.bag --preset fastlio \
  --out /tmp/fastlio_tgs --sensor-height auto --interpolate

# 2. Point-LIO rosbag
python3 -m tgs_py from-bag pointlio_campus.bag --preset pointlio \
  --out /tmp/pointlio_tgs --sensor-height auto --interpolate

# 3. DLIO (Direct LiDAR-Inertial Odometry) rosbag
python3 -m tgs_py from-bag dlio_run.bag --preset dlio \
  --out /tmp/dlio_tgs --sensor-height auto --interpolate

# 4. Classic LOAM (loam_velodyne): automatically converts /camera_init (y-up) -> ROS z-up!
python3 -m tgs_py from-bag loam_output.bag --preset loam \
  --out /tmp/loam_tgs --sensor-height auto --interpolate

# 5. RTAB-Map icp_odometry (custom topic remap)
python3 -m tgs_py from-bag rtabmap_corridor.bag --preset rtabmap \
  --cloud /velodyne_points --odom /rtabmap_icp/odom \
  --out /tmp/rtabmap_tgs --sensor-height auto --interpolate

# 6. LIO-SAM rosbag with custom sensor-to-body extrinsic (tx ty tz qx qy qz qw)
python3 -m tgs_py from-bag lio_sam_campus.bag --preset lio_sam \
  --out /tmp/liosam_tgs --sensor-height auto \
  --extrinsic 0.25 0.0 0.12 0 0 0 1 --interpolate

# 7. Upside-down mounted LiDAR (e.g. Hilti OS0-64 inverted mount)
python3 -m tgs_py from-bag inverted_rig.bag --preset generic \
  --cloud /os_cloud_node/points --odom /odom --frame-rotation flip_z \
  --out /tmp/hilti_tgs --sensor-height auto --interpolate

# 8. ROS 2 rosbag2 directory (requires rosbag2_py or pip install rosbags)
python3 -m tgs_py from-bag /path/to/ros2_bag_dir --preset fastlio \
  --out /tmp/ros2_tgs --sensor-height auto
```

---

## 2. Offline KISS-ICP Front-End Pipeline (Raw LiDAR Bag → TGS Surface)

If your rosbag contains **only raw LiDAR scans** (no pre-recorded odometry), run `examples/slam/run_kiss_icp_to_tgs.py` to generate odometry with **KISS-ICP**, assemble the registered global point cloud (deskewing is disabled in this example), and directly build + audit a `.tgs` surface:

```bash
python3 examples/slam/run_kiss_icp_to_tgs.py /path/to/raw_lidar.bag \
  --cloud /velodyne_points \
  --out /tmp/kiss_tgs \
  --sensor-height 0.48 \
  --limit 200

python3 -m tgs_py build --pcd /tmp/kiss_tgs/map.pcd --trajectory /tmp/kiss_tgs/trajectory.txt \
  --sensor-height auto --out /tmp/kiss_tgs/site.tgs
python3 -m tgs_py audit /tmp/kiss_tgs/site.tgs --trajectory /tmp/kiss_tgs/trajectory.txt \
  --sensor-height auto --radius 0.30 --check-route
```

---

## 3. Direct Build from Any Existing `map.pcd` + `trajectory.txt`

If your SLAM pipeline already saved a global `.pcd` (including PCL `DATA binary_compressed`, e.g. **Lightning-LM** `global.pcd`, **FAST-LIO2** `scans.pcd`, **Point-LIO**, **DLIO**, or **LIO-SAM** `GlobalMap.pcd`) and TUM trajectory:

```bash
python3 -m tgs_py build --pcd /path/to/global.pcd --trajectory /path/to/trajectory_optimized.tum \
  --sensor-height auto --resolution 0.10 --out /tmp/site.tgs

python3 -m tgs_py inspect /tmp/site.tgs
python3 -m tgs_py audit /tmp/site.tgs --trajectory /path/to/trajectory_optimized.tum \
  --sensor-height auto --radius 0.30 --check-route
```

---

## 4. Verified Multi-SLAM Benchmark Results (Real Sensor Data)

### A. Same-Scene 5-SLAM Apples-to-Apples Comparison (`Library F` 300 s / ~353 m Outdoor Campus, 192-ring LiDAR)

All five SLAM front-ends were fed the identical 100 ms real LiDAR + IMU stream (`~3.2–3.8M` registered map points, `resolution = 0.10 m`, x86_64 8 threads):

| SLAM Front-End | Mode | TGS Cells | Support Cov. | Median / P95 Res. | Open-Road Strict Plan (`r=0.30 m`) | Notes |
|---|---|---:|---:|---:|---|---|
| **Point-LIO** | +GTSAM PGO | 796,277 | **100.0%** | **2.97** / 10.83 cm | `56.1 m` (`r=0.20 m` fb) | Lowest height residual of all 5 |
| **Point-LIO** | Raw (no PGO) | 774,542 | **100.0%** | **3.28** / 12.12 cm | **66.9 m** (`127.5 ms`) & **111.2 m** (`215.8 ms`) | Both corridors pass strict `r=0.30 m` |
| **FAST-LIO2** | +GTSAM PGO | 703,113 | **100.0%** | **3.46** / 11.00 cm | **61.8 m** (`109.3 ms`) & **111.6 m** (`172.2 ms`) | Baseline reference |
| **FAST-LIO2** | Raw (no PGO) | 635,951 | **100.0%** | **4.09** / 11.71 cm | **62.3 m** (`67.1 ms`) & **111.5 m** (`152.3 ms`) | Clean on 350 m single-pass |
| **Lightning-LM** | +Native Loop | 764,708 | **100.0%** | **3.97** / 12.30 cm | **61.9 m** (`160.3 ms`) | Also tested on full 1.4 km (`1.09M` cells, `100%` cov) |
| **DLIO** | +Shared PGO | 660,242 | **100.0%** | **4.28** / 13.00 cm | **65.1 m** (`86.6 ms`) & **109.9 m** (`150.6 ms`) | Both corridors pass strict `r=0.30 m` |
| **DLIO** | Raw (no PGO) | 641,215 | **100.0%** | **5.89** / 14.60 cm | **65.3 m** (`88.1 ms`) & **111.6 m** (`147.4 ms`) | Both corridors pass strict `r=0.30 m` |
| **KISS-ICP** | +PGO (g-aligned) | 876,397 | **99.7%** | **5.48** / 14.14 cm | **66.3 m** (`130.4 ms`) | Pure LiDAR (no IMU) |
| **KISS-ICP** | Raw (g-aligned) | 815,514 | **100.0%** | **4.86** / 10.88 cm | **65.2 m** (`186.6 ms`) | Clean over 350 m; needs PGO for >1 km loops |

### B. Live-Run Additional SLAMs & Multi-Sensor Datasets

| SLAM Front-End | Real Dataset & Sensor | Sensor Height (`auto`) | TGS Cells | Support Cov. | Median Res. | Global Plan / Online Fusion |
|---|---|---:|---:|---:|---:|---|
| **Classic LOAM (`loam_velodyne`)** | Oxford Newer College `math_medium` (Ouster OS0-128, 64 m) | `1.974 m` (`--preset loam`) | 144,616 | **98.6%–100.0%** | **2.25 cm** | **5/5 strict `r=0.30 m`** (`58.4 m` in `23.8 ms`); Fusion `8.54 ms` |
| **RTAB-Map `icp_odometry`** | Unitree Go2 `corridor_inputs.bag` (Livox Mid-360S) | `0.44 m` | 2,686 | **98.7%** | **0.13 cm** | Fusion `155 fr`, med `771` support pts @ `12.33 ms` |
| **KISS-ICP (live raw LiDAR)** | Unitree Go2 `corridor_inputs.bag` (Livox Mid-360S) | `0.48 m` | — (`34.2 KB`) | **100.0%** | **0.62 cm** | Strict `r=0.30 m` (`4.22 m` in `0.65 ms`) |
| **HDL-Graph-SLAM format** | Unitree Go2 `exp4` stairs (Livox Mid-360S) | `0.48 m` | — (`524 KB`) | **100.0%** | **1.11 cm** | Verified on Jetson Orin Nano ARM64 |
| **Lightning-LM (native `binary_compressed`)** | Building 3 multi-floor (`26.5 m` tall) | `0.47 m` | 155,017 | **100.0%** | — | `4/5` fb (`105.5 m` in `98.7 ms`) |
| **Lightning-LM (native `binary_compressed`)** | Hilti Basement (handheld Ouster OS0-64) | `0.92 m` | 19,059 | **98.6%** | **4.78 cm** | `19.3 m` multi-room route |
| **Lightning-LM (native `binary_compressed`)** | Hilti UZH Arena (inverted Ouster OS0-64 + `flip_z`) | `1.50 m` | 109,244 | **82.1%** | **1.93 cm** | `5/5` fb (`19.6 m` in `5.7 ms`) |
| **Lightning-LM (native `binary_compressed`)** | Indoor Office (Livox Mid-360) | `0.554 m` | 12,206 | **90.7%** | **3.20 cm** | `4/5` fb (`16.1 m` in `21.6 ms`) |

---

## 5. Practical Requirements for Non-FAST-LIO2 SLAM Front-Ends

1. **Standard ROS `z`-up world frame**: TGS assumes gravity points along `-Z`.
   - Classic `loam_velodyne` publishes `/velodyne_cloud_registered` and `/aft_mapped_to_init` in camera convention (`y`-up, `z`-forward). Use `--preset loam` (or `--frame-rotation loam_camera_init`) to rotate automatically.
   - Upside-down LiDAR mounts (such as Hilti 2021 UZH OS0-64) invert the Z-axis (`tgs_py` automatically detects this and warns you). Use `--frame-rotation flip_z`.
   - Pure-LiDAR odometry without IMU (KISS-ICP, LOAM, RTAB-Map ICP) initializes its world frame from the sensor's starting pitch/roll; start on a roughly level surface or gravity-align using the initial IMU vector.
2. **Loop closure / PGO for >500 m multi-loop maps**: On short-to-medium single-pass runs (15–400 m), raw odometry from FAST-LIO2, Point-LIO, DLIO, LOAM, KISS-ICP, and RTAB-Map works directly without loop closure. On >1 km multi-loop maps, unclosed odometry accumulates 2.5–150 m of Z-drift at revisited corridors (creating false double-deck ground sheets), so enable pose-graph optimization (GTSAM / native loop closure) before exporting `map.pcd`.
3. **Accurate `--sensor-height` (`h_s`)**: Use `--sensor-height auto` (now default in `build` and supported in `from-bag` and `audit`). It uses density-mode peak finding across `[0.16, 2.32 m]` so it automatically adapts from crouching quadrupeds (`0.35 m`) to standing quadrupeds (`0.48–0.60 m`) to handheld rigs (`0.90–2.0 m`) without bleeding into lower floors on multi-level stairwells.
4. **Unfiltered raw registered SLAM clouds**: Always pass the full registered cloud (do not pre-crop height or pre-filter ground) so `tgs_build` preserves upper stair landings and low obstacles faithfully. Use `python3 -m tgs_py diagnose site.tgs --start ... --goal ... --suggest 0.5 0.2` to inspect any endpoint clearance or connectivity issue.
