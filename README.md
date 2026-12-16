<div align="center">

# TGS-Planner

### Trajectory-Guided Surface Mapping and Planning for Ground Robot Navigation in Multi-Level Environments

**Xin Li**, **Xinlian Deng**, **Xingxing Li**, **Xiao Sun\***, and **Yuxuan Zhou**

*School of Geodesy and Geomatics, Wuhan University, Wuhan 430070, China*  
\*Corresponding Author: `sunxiao@whu.edu.cn`

[![Project Page](https://img.shields.io/badge/Project-Homepage-0d9488?style=flat-square)](docs/index.html)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-2563eb?style=flat-square)](#quick-start)
[![ROS 1](https://img.shields.io/badge/ROS%201-Noetic-334155?style=flat-square)](docs/ROS_GUIDE.md)
[![ROS 2](https://img.shields.io/badge/ROS%202-Humble%20%7C%20Jazzy-0284c7?style=flat-square)](docs/ROS_GUIDE.md)
[![License](https://img.shields.io/badge/License-BSD--3--Clause-ea580c?style=flat-square)](LICENSE)

**`main` · Full development tree** &nbsp;|&nbsp; [`ros1` · Noetic](https://github.com/DXL-robotlab/TGS-Planner/tree/ros1) &nbsp;|&nbsp; [`ros2` · Humble and Jazzy](https://github.com/DXL-robotlab/TGS-Planner/tree/ros2)

<p align="center">
  <img src="docs/static/images/fig1_teaser.png" width="96%" alt="TGS-Planner Overview">
</p>

**[Project Homepage (`docs/index.html`)](docs/index.html)** &nbsp;|&nbsp;
**[ROS 1/2 Guide](docs/ROS_GUIDE.md)** &nbsp;|&nbsp;
**[SLAM Import Guide](docs/SLAM_GUIDE.md)** &nbsp;|&nbsp;
**[Real-World Demos](docs/index.html#videos)** &nbsp;|&nbsp;
**[Citation](#citation)**

</div>

---

## Method Walkthrough (Section III)

<p align="center">
  <img src="docs/static/images/tgs_mapping_demo.gif" width="94%" alt="TGS-Planner Trajectory-Guided Multi-Level Surface Mapping Demo">
</p>

> Open **[`docs/index.html`](docs/index.html)** in any browser (or enable **GitHub Pages** on `main` / `/docs`) for the interactive project page with 13 real-world Unitree Go2 videos, zoomable figures, and benchmark tabs.

---

## Highlights

- **Zero-ROS C++17 Core (`src/tgs_core`, `libtgs_nav_core.so`)**
  - **Trajectory-Guided Multi-Level Surface Mapping**: Finite-domain surface mapper (`src/tgs_core/mapping`, `tgs_build`) with 1D DP ground-branch selection anchored at $k=1$ ($H_0$-canceling), open-riser tread refinement, cubic Hermite lateral blending, void-safe bounded gap completion, and explicit step links ($\mathcal{E}_{\text{step}}$) packed into compact single-file `.tgs` maps (`25–600 KB`).
  - **Boundary-Aware Multi-Level Global Routing**: Exact clipped-triangle **`FootprintPatch`** support over partial boundary cells, quadratic boundary repulsion from drop-off edges, zero-allocation clearance BFS, **$O(V+E)$ reverse Dial geodesic lower-bound A\* heuristic** (7–9× speedup on 70k–140k cell maps), `PlanInGoalRegion`, strict same-floor vertical goal-snap guard (`max_goal_snap_z = 0.16 m`), and structured `Diagnose` / `SuggestContact` diagnostics.
  - **Drift-Resilient Prior–Live Traversability Fusion**: OpenMP-accelerated 3-DoF `(bz, gx, gy)` MSAC drift alignment, low-obstacle separation (`tau_obs = 5 cm`), map-backed `.tgs` step-link riser matching + 2D PCA risers, 4-neighbor cliff-safe interior pinhole bridging, off-route sheet continuity, multi-frame 3D ray-piercing missing-support exclusion, bounded multi-level landing handoff, and near-field temporal speckle filtering.
  - **Clean `extern "C"` ABI (`c_api.h`)**: Exposes both `SurfacePlanner` and `OnlineFusionEngine` to Python (`python/tgs_py`) with zero-copy NumPy buffers (`< 1 ms` per frame in Python).
- **Dual Native C++17 ROS 1 & ROS 2 Support + Interactive RViz 1 / RViz 2**
  - **ROS 1 Noetic (`src/tgs_planner_ros`)** provides global planning, online fusion and offline replay. The [SCAN-Planner example](examples/local_planners/scan_planner/) connects a separately installed local planner to the body-height path, poses and filtered obstacles.
  - **ROS 2 Humble and Jazzy (`ros2/tgs_planner_ros2`)** provide native `rclcpp` nodes for global planning and online fusion.
  - **Interactive RViz Visualization (`rviz/tgs_ros1.rviz`, `rviz/tgs_ros2.rviz`)**: Elevation-colored traversable mesh, blocked faces, `0.25 m` elevation contour lines, 3D **Publish Point (`/clicked_point`)** across overlapping floors, and standard 2D `/initialpose` + `/move_base_simple/goal` (`/goal_pose`).
- **SLAM-Agnostic & Local-Planner-Agnostic**
  - Built-in rosbag importer (`python3 -m tgs_py from-bag`) supporting **FAST-LIO2, Point-LIO, DLIO, Classic LOAM / A-LOAM / F-LOAM, LIO-SAM, Lightning-LM, KISS-ICP, RTAB-Map ICP, HDL-Graph-SLAM, Livox Mid-360S**, and generic `PointCloud2 + Odometry` (ROS 1 `.bag` & ROS 2 `rosbag2`), automatic world-frame rotations, LZF `binary_compressed` PCD support, and density-mode `--sensor-height auto`.

---

## Repository Layout

```text
TGS-Planner/
├── src/
│   ├── tgs_core/               # Zero-ROS C++17 core: v4 surface mapper (tgs_build), SurfacePlanner, OnlineFusionEngine, C ABI & 8 unit tests
│   └── tgs_planner_ros/        # Native C++17 ROS 1 Noetic nodes (tgs_global_planner_node, tgs_online_fusion_node, tgs_bag_bench)
├── ros2/
│   └── tgs_planner_ros2/       # ROS 2 Humble / Jazzy nodes, launch file and headless integration tests
├── python/tgs_py/              # Zero-copy ctypes bindings + unified CLI (build/pack/inspect/audit/diagnose/plan/verify/from-bag)
├── rviz/                       # Preconfigured RViz 1 (tgs_ros1.rviz) & RViz 2 (tgs_ros2.rviz)
├── examples/
│   ├── synthetic_stairs/       # Instant two-level staircase generator (no robot or bag needed)
│   ├── slam/                   # Raw-LiDAR KISS-ICP -> TGS pipeline
│   └── local_planners/scan_planner/  # ROS 1 launch example for external SCAN-Planner
├── tools/                      # One-command builds (build_core.sh, build_ros1.sh, build_ros2.sh), RViz demos & validation suite
└── docs/
    ├── index.html              # GitHub Pages interactive project homepage (figures + 13 real-world videos)
    ├── ROS_GUIDE.md            # Complete ROS 1/2 topics, RViz usage, and external local planner integration
    ├── VALIDATION.md           # Test coverage, replay options and label comparisons
    └── SLAM_GUIDE.md           # Supported SLAM front-ends and rosbag import guide
```

> **Release scope.** The source covers TGS mapping, global planning, online fusion, language bindings, ROS wrappers, tests and integration examples. Install odometry packages, drivers and [SCAN-Planner](https://github.com/wuyi2121/SCAN-Planner) separately. The [ROS 1 example](examples/local_planners/scan_planner/tgs_scan.launch) launches the external planner without a controller or velocity bridge.

---

## Quick Start

The default `main` branch includes both ROS packages. For a single ROS version,
replace `main` below with `ros1` or `ros2`. All three branches include the
mapper, navigation core and Python tools.

```bash
git clone --branch main https://github.com/DXL-robotlab/TGS-Planner.git
cd TGS-Planner
```

Run the commands below from the repository root in Bash. Choose the build that fits your inputs.

| What you have | Install | Build |
|---|---|---|
| An existing `.tgs` map for ROS 1 or ROS 2 | Common tools and your chosen ROS version | Navigation only |
| A registered cloud and trajectory, or the synthetic staircase demo | Common tools, mapper dependencies and your chosen ROS version (if any) | Full build |

### 1. Install dependencies

**Common tools** for all builds on Ubuntu

```bash
sudo apt-get update
sudo apt-get install -y build-essential cmake pkg-config libeigen3-dev zlib1g-dev
```

**ROS 2** on Ubuntu 24.04 (Jazzy) or 22.04 (Humble), including ARM64

First enable the official ROS 2 apt repository for [Jazzy](https://docs.ros.org/en/jazzy/Installation/Ubuntu-Install-Debs.html)
or [Humble](https://docs.ros.org/en/humble/Installation/Ubuntu-Install-Debs.html).
Use a fresh shell for each ROS distribution.

```bash
distro=jazzy  # Use distro=humble on Ubuntu 22.04
sudo apt-get update
sudo apt-get install -y python3-colcon-common-extensions \
  ros-$distro-ros-base ros-$distro-ament-cmake ros-$distro-rclcpp \
  ros-$distro-geometry-msgs ros-$distro-nav-msgs ros-$distro-sensor-msgs \
  ros-$distro-std-msgs ros-$distro-visualization-msgs \
  ros-$distro-tf2 ros-$distro-tf2-ros ros-$distro-tf2-geometry-msgs \
  ros-$distro-launch ros-$distro-launch-ros ros-$distro-ros2launch
source /opt/ros/$distro/setup.bash

# For the headless ROS 2 regression tests
sudo apt-get install -y python3-numpy ros-$distro-rclpy ros-$distro-tf2-ros-py

# Optional on a machine with a graphical desktop
# sudo apt-get install -y ros-$distro-rviz2
```

**ROS 1 Noetic** on Ubuntu 20.04

Use an existing Noetic installation or configure the
[Noetic apt repository](https://wiki.ros.org/noetic/Installation/Ubuntu).
Noetic reached end of life in May 2025. Even with a prebuilt map, its
online fusion node uses PCL for voxel filtering.

```bash
sudo apt-get update
sudo apt-get install -y libpcl-dev python3-numpy ros-noetic-ros-base \
  ros-noetic-roscpp ros-noetic-rospy ros-noetic-catkin ros-noetic-roslaunch \
  ros-noetic-rosbag ros-noetic-geometry-msgs ros-noetic-nav-msgs \
  ros-noetic-sensor-msgs ros-noetic-std-msgs ros-noetic-std-srvs \
  ros-noetic-visualization-msgs ros-noetic-tf2 ros-noetic-tf2-ros \
  ros-noetic-tf2-eigen ros-noetic-tf2-geometry-msgs \
  ros-noetic-pcl-conversions ros-noetic-pcl-ros
source /opt/ros/noetic/setup.bash
# Optional for visualizing the demo
# sudo apt-get install -y ros-noetic-rviz
```

Install `livox_ros_driver2` separately if using native Livox messages.
The standard PointCloud2 interface works without the driver.

**Mapper dependencies** for the full build on Ubuntu 20.04, 22.04 or 24.04

```bash
sudo apt-get install -y libpcl-dev libboost-dev libjsoncpp-dev libzip-dev \
  libssl-dev python3-numpy python3-scipy curl bzip2
bash tools/setup_mapper_deps.sh
```

The setup script verifies SHA-256 digests and installs GEOS 3.13.1 and Qhull 2019.1 under
`~/.local/tgs-deps/geos-3.13.1-qhull-2019.1`. On ARM64 it also extracts Eigen 3.3.7
headers for the mapper with `dpkg-deb`. The navigation core and ROS keep using system Eigen.
Rerun setup if upgrading an existing ARM64 installation.
See the [dependency notices](THIRD_PARTY_NOTICES.md) and [mapper checks](src/tgs_core/mapping/examples/README.md).

To use a different prefix, export `TGS_DEPS_PREFIX` before both setup and build.
For offline setup, set `TGS_DOWNLOADS` to an absolute directory containing
`geos-3.13.1.tar.bz2`, `qhull-2019.1.tar.gz` and, on ARM64, `libeigen3-dev_3.3.7-2_all.deb`.

### 2. Build

**ROS 2 navigation only** with a prebuilt map

```bash
TGS_BUILD_MAPPER=0 bash tools/build_ros2.sh
source install_ros2/setup.bash
ctest --test-dir build_ros2/tgs_core --output-on-failure
ros2 launch tgs_planner_ros2 tgs_ros2.launch.py \
  surface_map_file:=/absolute/path/to/site.tgs use_rviz:=false \
  odom_topic:=/odom cloud_topic:=/points
```

Replace the map path and input topics with your own. The launch starts the global planner
and online fusion. See the [ROS guide](docs/ROS_GUIDE.md) for frames and input formats.
Use `enable_fusion:=false` for planning alone.

**ROS 1 navigation only** with a prebuilt map

```bash
TGS_BUILD_MAPPER=0 bash tools/build_ros1.sh
source devel/setup.bash
roslaunch tgs_planner_ros tgs_planner.launch surface_map_file:=/absolute/path/to/site.tgs
```

**Full build** including the mapper and its three tests. Choose one option.

```bash
# A. Standalone C++17 core and mapper
bash tools/build_core.sh

# B. ROS 1 Noetic on Ubuntu 20.04 with catkin installed
source /opt/ros/noetic/setup.bash
bash tools/build_ros1.sh
source devel/setup.bash

# C. ROS 2 Jazzy or Humble with the ROS environment sourced as above
bash tools/build_ros2.sh
source install_ros2/setup.bash
ctest --test-dir build_ros2/tgs_core --output-on-failure
```

In a new ROS 2 shell, source `/opt/ros/jazzy/setup.bash` (or `/opt/ros/humble/setup.bash`)
and `install_ros2/setup.bash` again. The core CTest runs eight checks.
The headless node tests below also exercise interactions between the planner and fusion.

### 3. Instant Synthetic Staircase Demo (Zero External Data Required)

```bash
# Pure Python CLI + C++17 Core (works with Option A, B, or C)
export PYTHONPATH=$PWD/python:$PYTHONPATH
python3 examples/synthetic_stairs/generate_stairs.py --out /tmp/tgs_demo
python3 -m tgs_py build --pcd /tmp/tgs_demo/map.pcd --trajectory /tmp/tgs_demo/trajectory.txt \
  --sensor-height auto --out /tmp/tgs_demo/stairs.tgs
python3 -m tgs_py inspect /tmp/tgs_demo/stairs.tgs
python3 -m tgs_py diagnose /tmp/tgs_demo/stairs.tgs --start 0.6 0.0 0.0 --goal 6.8 0.0 1.6 --radius 0.30
python3 -m tgs_py plan /tmp/tgs_demo/stairs.tgs --start 0.6 0.0 0.0 --goal 6.8 0.0 1.6 --radius 0.30 > /tmp/tgs_demo/route.json
python3 -m tgs_py verify /tmp/tgs_demo/stairs.tgs --route /tmp/tgs_demo/route.json
python3 -m tgs_py audit /tmp/tgs_demo/stairs.tgs --trajectory /tmp/tgs_demo/trajectory.txt --sensor-height 0.48 --radius 0.30 --check-route
```

For **headless integration tests**, choose the command for your build.
The [Noetic suite](src/tgs_planner_ros/test/test_navigation_ros1.py) starts a
private local master. The [Humble / Jazzy suite](ros2/tgs_planner_ros2/test/test_navigation.py)
picks a separate localhost ROS domain. Each suite launches both nodes, publishes
synthetic sensor and goal messages, and shuts down its own processes.

```bash
# ROS 1 Noetic
python3 src/tgs_planner_ros/test/test_navigation_ros1.py /tmp/tgs_demo/stairs.tgs

# ROS 2 Humble / Jazzy
python3 ros2/tgs_planner_ros2/test/test_navigation.py /tmp/tgs_demo/stairs.tgs
```

For an interactive 3D demo, run the RViz script for your ROS version.

```bash
# ROS 1 Noetic
bash tools/demo_rviz_ros1.sh

# ROS 2 Humble / Jazzy
bash tools/demo_rviz_ros2.sh
```

In RViz, click **Publish Point** (`/clicked_point`) twice anywhere on the 3D surface (even across stacked floors) to set Start → Goal and plan immediately, or use **2D Pose Estimate** (`/initialpose`) + **2D Nav Goal** (`/move_base_simple/goal` or `/goal_pose`).

### 4. Import Your Own SLAM Map / Rosbag

```bash
export PYTHONPATH=$PWD/python:$PYTHONPATH

# Build .tgs from any registered PCD + TUM trajectory
python3 -m tgs_py build --pcd map.pcd --trajectory trajectory.txt --sensor-height auto --out site.tgs

# One-command import + build + audit from a SLAM rosbag
# Supported presets: fastlio, pointlio, dlio, loam, aloam, lio_sam, lightning_lm, kiss_icp, rtabmap, hdl, livox, generic
python3 -m tgs_py from-bag mission.bag --preset fastlio --out /tmp/out --sensor-height auto --interpolate
```

See [docs/ROS_GUIDE.md](docs/ROS_GUIDE.md) and [docs/SLAM_GUIDE.md](docs/SLAM_GUIDE.md) for detailed integration guides.

---

## Verified Benchmarks & Deployment Results

### 1. Public Datasets: Cross-Level Stair Connectivity (M3ED & GrandTour)

| Method | M3ED Stairs | M3ED St.well | M3ED Rocky | GrandTour ARC-1 | GrandTour ARC-2 | GrandTour SPX-2 | **Total** |
|---|---:|---:|---:|---:|---:|---:|---:|
| PCT-Planner [6] | 0/4 | 0/6 | 4/6 | 0/3 | 0/5 | 0/3 | 4/27 |
| ReTAP [16] | **4/4** | 0/6 | 1/6 | 1/3 | 0/5 | 0/3 | 6/27 |
| GaitMesh [10] | 0/4 | 2/6 | 4/6 | 1/3 | 0/5 | 1/3 | 8/27 |
| MeshNav [8] | **4/4** | 0/6 | **6/6** | 1/3 | 1/5 | 2/3 | 14/27 |
| TGS w/o Compl. | **4/4** | 3/6 | **6/6** | **3/3** | **5/5** | **3/3** | 24/27 |
| **TGS-Planner (Ours)** | **4/4** | **6/6** | **6/6** | **3/3** | **5/5** | **3/3** | **27/27** |

### 2. Closed-Loop Simulation: 96 Multi-Level Tasks (Shared SCAN @ 0.70 m/s)

| System (+SCAN) | Global Routes | Static (64) | Static SPL | New Low (16) | New Pit (16) | **SR (%)** | **SPL** |
|---|---:|---:|---:|---:|---:|---:|---:|
| ReTAP [16] | 88/96 | 12/64 | 0.184 | 3/16 | 0/16 | 15.6% | 0.154 |
| MeshNav [8] | 61/96 | 19/64 | 0.282 | 0/16 | 0/16 | 19.8% | 0.188 |
| PCT-Planner [6] | 58/96 | 24/64 | 0.269 | 0/16 | 0/16 | 25.0% | 0.179 |
| GaitMesh [10] | 94/96 | 41/64 | 0.479 | 0/16 | 0/16 | 42.7% | 0.319 |
| **TGS-Planner (Ours)** | **96/96** | **63/64** | **0.739** | **16/16** | **16/16** | **99.0%** | **0.790** |

### 3. Real Unitree Go2 + Livox Mid-360S on **Jetson Orin Nano (ARM64, ROS 1 Noetic)**

The two-floor run used a prebuilt map and both recording segments. The remaining timings are historical measurements. A dash marks an unverified metric. Raw Livox packets carry no recorded low-obstacle labels (N/A).

| Real Go2 Scene | Cells | Prewarm (ms) | Global Plan | Online Fusion p50 / p95 (ms) | Pit exclusions (frames) | Recorded low → support |
|---|---:|---:|---:|---:|---:|---:|
| `1071_box` (low-box corridor, `raw_livox`, 465 fr) | 5,125 | 16.3 | **1.7 ms** (3 wp, `r=0.30 m`) | 6.83 / 8.44 | — | N/A |
| `box_prone` (low-box crouching Go2, `raw_livox`, 85 fr) | 18,390 | 84.8 | **5.4 ms** (5 wp, `r=0.30 m`) | 4.74 / 6.37 | — | N/A |
| `indoor_two_floor` (2-floor stairwell, 531 frames) | 18,390 | 96.9 | **38.5 ms** (17 wp, `r=0.20 m`) | 8.047 / 9.300 | 0 | **2 / 3,452**¹ |
| `exp2_loop` (multi-level loop, 410 fr) | 47,045 | 217.0 | **47.5 ms** (10 wp, `r=0.30 m`) | 5.51 / 7.28 | — | — |
| `exp3_loop` (campus loop, `raw_livox`, 736 fr) | 72,737 | 338.7 | **191.4 ms** (18 wp, `r=0.30 m`) | 7.99 / 10.85 | — | N/A |
| `exp4` (nominal / +6 cm Z −2° pitch / pit stress) | 72,185 | 310.5 | **58.8 ms** (9 wp, `r=0.30 m`) | 6.42 / 8.56 | — | — |
| `154558_inspection` (6.8 GB indoor/outdoor, 1,200 fr) | 70,840 | 222.8 | **140–216 ms** (3/3 @ `r=0.30 m`) | 5.24 / 6.42 | — | — |

¹ **Full replay at the default 5 cm threshold.** All 531 frames (86 + 445) carried labels. Two of the 3,452 points previously labeled as low obstacles became support in frame 430 (0.0579%). The first 50 frames miss both differences. Recorded labels come from a previous processing run and cannot establish the physical miss rate. At 4 cm the count fell to 0 / 3,452, while frames without support increased from 24 to 25. [Replay settings and detailed results](docs/VALIDATION.md) include both runs. Without the private map and recordings, `bash tools/run_full_validation.sh` explicitly skips replay.

### 4. Verified Multi-Platform & Downstream Integration Matrix

| Integration Test | Environment | Verified Result |
|---|---|---|
| **Standalone C++17 core and mapper** | WSL2 x86_64 and Jetson ARM64 | 3/3 mapper tests, 9/9 strict synthetic cases, one core CTest with 8/8 checks, Python staircase pipeline |
| **ROS 1 Noetic** | WSL2 x86_64 and Jetson ARM64 | Both TGS nodes and offline benchmark built, 8/8 core checks passed. The updated nodes passed 8/8 headless integration tests on WSL2. |
| **Offline Go2 replay** | Jetson ARM64 | 531/531 labeled frames, 1/1 route planned. See the comparison above. |
| **ROS 2 Humble** | WSL2 x86_64, Conda Humble | Both nodes built, 8/8 core checks and 7/7 headless integration tests passed |
| **ROS 2 Jazzy** | Jetson AGX Orin, Ubuntu 24.04 ARM64 | Full build, 3/3 mapper tests, 8/8 core checks and 7/7 headless integration tests. [Replay of 531 exported frames](docs/VALIDATION.md#ros-2-validation) |
| **[SCAN-Planner example](examples/local_planners/scan_planner/)** | ROS 1, WSL2 x86_64 | Synthetic inputs and a locally installed SCAN build produced a B-spline trajectory. No robot motion was tested. |
| **Multi-SLAM Front-Ends (`from-bag`)** | ARM64 & x86_64 | **PASS** — FAST-LIO2, Point-LIO, DLIO, LOAM, RTAB-Map ICP, Lightning-LM, KISS-ICP, HDL |

---

## Hardware Engineering Shields (Unitree Go2)

All core algorithms in `src/tgs_core` stay clean and platform-agnostic without robot-specific hacks. Four optional hardware-level shields live cleanly inside the ROS 1 robot wrapper (`src/tgs_planner_ros`):

1. **Mid-360S Tag Confidence Filter** (`self_filter.hpp`): Drops multipath low-confidence tags (`0x10`/`0x20`).
2. **Rigid Go2 Torso / Head / Leg-Echo Self-Filter** (`self_filter.hpp`): Prevents self returns from blocking the local start cylinder.
3. **Class-Separated Voxel Downsampling** (`tgs_online_fusion_node.cpp`): Downsamples support, low-obstacle, and tall-obstacle clouds separately so 5–30 cm low boxes never merge with ground centroids.
4. **Race-Free Native Cloud Fusion Handshake & Outer-ROI Raycast Preservation**: Ensures downstream local planners wait for the first fused cloud and clear receding dynamic obstacles.

---

## Citation

If you find **TGS-Planner** useful in your research or robot deployments, please consider citing:

```bibtex
@misc{li2026tgsplanner,
  author = {Li, Xin and Deng, Xinlian and Li, Xingxing and Sun, Xiao and Zhou, Yuxuan},
  title  = {TGS-Planner: Trajectory-Guided Surface Mapping and Planning for Ground Robot Navigation in Multi-Level Environments},
  year   = {2026},
  note   = {Open-source software; manuscript in preparation}
}
```

## Acknowledgments & License

This work was supported in part by the National Natural Science Foundation of China under Grant 42425401 and Grant 62603519, and in part by the National Key Research and Development Program of China under Grant 2023YFB3907100.

TGS-Planner is released under the **BSD-3-Clause License** (see [LICENSE](LICENSE)). Computational geometry build dependencies (`GEOS 3.13.1`, `Qhull`) used by `tgs_build` retain their respective licenses as detailed in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
