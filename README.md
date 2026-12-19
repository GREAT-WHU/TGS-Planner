<div align="center">

# TGS-Planner

**Trajectory-Guided Surface Mapping and Planning for Ground Robot Navigation in Multi-Level Environments**

**Xin Li**, **Xinlian Deng**, **Xingxing Li**, **Xiao Sun\***, and **Yuxuan Zhou**

*School of Geodesy and Geomatics, Wuhan University, Wuhan 430070, China*  
\*Corresponding Author: `sunxiao@whu.edu.cn`

[![arXiv](https://img.shields.io/badge/arXiv-2612.26670-b31b1b?style=flat-square)](https://arxiv.org/abs/2612.26670)
[![Field trials (1:40)](https://img.shields.io/badge/Field%20trials-1%3A40-0d9488?style=flat-square)](#field-trials)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-2563eb?style=flat-square)](#quick-start)
[![ROS 1](https://img.shields.io/badge/ROS%201-Noetic-334155?style=flat-square)](docs/ROS_GUIDE.md)
[![ROS 2](https://img.shields.io/badge/ROS%202-Humble%20%7C%20Jazzy-0284c7?style=flat-square)](docs/ROS_GUIDE.md)
[![License](https://img.shields.io/badge/License-BSD--3--Clause-ea580c?style=flat-square)](LICENSE)

**`main` · Full development tree** &nbsp;|&nbsp; [`ros1` · Noetic](https://github.com/DXL-robotlab/TGS-Planner/tree/ros1) &nbsp;|&nbsp; [`ros2` · Humble and Jazzy](https://github.com/DXL-robotlab/TGS-Planner/tree/ros2)

</div>

<p align="center">
  <img src="docs/static/images/fig1_teaser.png" width="96%" alt="TGS-Planner on the Unitree Go2, from mapping a stairwell and detecting obstacles to planning a route between two floors.">
</p>

**TGS-Planner** uses the recorded sensor trajectory to separate overlapping floors in a 3D point cloud.
It plans routes over stairs and ramps, checking support under the robot’s footprint and clearance from drop-offs.
Live LiDAR scans help distinguish mapped steps from new low obstacles and reveal gaps where the map shows solid ground.

## Field Trials

<p align="center">
  <a href="https://github.com/DXL-robotlab/TGS-Planner/raw/refs/heads/main/docs/static/videos/tgs-field-trials.mp4">
    <picture>
      <source media="(prefers-reduced-motion: no-preference)" type="image/avif" srcset="docs/static/images/tgs-field-trials.avif">
      <img src="docs/static/images/tgs-field-trials.jpg" width="100%" alt="Unitree Go2 navigating stairs, ramps and narrow passages in four field trials with recorded onboard video, LiDAR scans, and paths. Download the full video.">
    </picture>
  </a>
</p>

<p align="center">
  <strong>Unitree Go2 · Four field trials · 1:40</strong> &nbsp;·&nbsp;
  <a href="https://github.com/DXL-robotlab/TGS-Planner/raw/refs/heads/main/docs/static/videos/tgs-field-trials.mp4">Download MP4 (1080p, 60 fps)</a>
</p>

The video shows four runs at 2× speed using onboard video, LiDAR scans, and paths recorded during each run (post-hoc time aligned).
White dashed lines show recorded global paths, green lines show local plans, and purple lines show executed trajectories.
Open [`docs/index.html`](docs/index.html) locally for playback controls and chapter selection.

[Paper (arXiv)](https://arxiv.org/abs/2612.26670) · [Real-world samples](examples/real_world/) · [Standalone `.tgs` viewer](tools/tgs_viewer/) · [Engineering profiles](docs/ENGINEERING.md) · [ROS guide](docs/ROS_GUIDE.md) · [SLAM import](docs/SLAM_GUIDE.md) · [Results](docs/RESULTS.md) · [Validation](docs/VALIDATION.md) · [Citation](#citation)

## Quick Start

Run the following commands in Bash on Ubuntu. The `main` branch includes both ROS versions, the standalone `.tgs` viewer, and optional quadruped profiles (see [Engineering setup](docs/ENGINEERING.md)).

```bash
git clone --branch main --filter=blob:none https://github.com/DXL-robotlab/TGS-Planner.git
cd TGS-Planner
sudo apt-get update
sudo apt-get install -y build-essential cmake pkg-config libeigen3-dev zlib1g-dev
```

With an existing `.tgs` map, open your ROS section and follow **Navigation only**. Install the mapper dependencies first to build a map or run the outdoor and staircase examples.

<details>
<summary><strong>Mapper dependencies · Ubuntu 20.04, 22.04 and 24.04</strong></summary>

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

</details>

<details>
<summary><strong>Standalone C++17 · Build without ROS</strong></summary>

After installing the mapper dependencies, build the mapper and navigation core and run their tests.

```bash
bash tools/build_core.sh
```

</details>

<details>
<summary><strong>ROS 1 Noetic · Ubuntu 20.04</strong></summary>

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

**Navigation only** with a prebuilt map

```bash
TGS_BUILD_MAPPER=0 bash tools/build_ros1.sh
source devel/setup.bash
roslaunch tgs_planner_ros tgs_planner.launch surface_map_file:=/absolute/path/to/site.tgs
```

**Full build** with the mapper

```bash
bash tools/build_ros1.sh
source devel/setup.bash
devel/lib/tgs_core/tgs_core_tests
```

For an external local planner, see the [SCAN-Planner example](examples/local_planners/scan_planner/).

</details>

<details>
<summary><strong>ROS 2 Humble or Jazzy · Ubuntu 22.04 or 24.04</strong></summary>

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

**Navigation only** with a prebuilt map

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

**Full build** with the mapper

```bash
bash tools/build_ros2.sh
source install_ros2/setup.bash
ctest --test-dir build_ros2/tgs_core --output-on-failure
```

In a fresh shell, source `/opt/ros/jazzy/setup.bash` (or `/opt/ros/humble/setup.bash`) and `install_ros2/setup.bash` again.

</details>

Try the [two real-world surveys](examples/real_world/) after a standalone or full ROS build.
This command rebuilds both maps from the bundled point clouds and trajectories, then plans and verifies an outdoor stair ascent (`stairs_and_ramp`) and a two-floor indoor climb (`indoor_two_floor`).

```bash
bash examples/real_world/run.sh
```

<details>
<summary><strong>Synthetic staircase · Demo and regression tests</strong></summary>

After a full build, generate a two-level map, plan a route and check it. No robot or recording is required.

```bash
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

For a ROS build, run the corresponding test in a shell with the workspace sourced. The optional RViz demo uses **Publish Point** twice to set the start and goal.

```bash
# ROS 1 Noetic
python3 src/tgs_planner_ros/test/test_navigation_ros1.py /tmp/tgs_demo/stairs.tgs
# Optional
bash tools/demo_rviz_ros1.sh
```

```bash
# ROS 2 Humble or Jazzy
python3 ros2/tgs_planner_ros2/test/test_navigation.py /tmp/tgs_demo/stairs.tgs
# Optional
bash tools/demo_rviz_ros2.sh
```

</details>

## Citation

Preprint: [arXiv:2612.26670](https://arxiv.org/abs/2612.26670) · [PDF](https://arxiv.org/pdf/2612.26670) · DOI: [`10.48550/arXiv.2612.26670`](https://doi.org/10.48550/arXiv.2612.26670)

<details open>
<summary><strong>BibTeX</strong></summary>

```bibtex
@misc{li2026tgsplanner,
  author        = {Li, Xin and Deng, Xinlian and Li, Xingxing and Sun, Xiao and Zhou, Yuxuan},
  title         = {TGS-Planner: Trajectory-Guided Surface Mapping and Planning for Ground Robot Navigation in Multi-Level Environments},
  year          = {2026},
  eprint        = {2612.26670},
  archivePrefix = {arXiv},
  primaryClass  = {cs.RO},
  doi           = {10.48550/arXiv.2612.26670},
  url           = {https://arxiv.org/abs/2612.26670}
}
```

</details>

[BSD-3-Clause](LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Acknowledgments](docs/RESULTS.md#acknowledgments)
