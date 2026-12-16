# TGS-Planner Dual ROS 1 / ROS 2 & Local Planner Guide

TGS-Planner separates all paper geometry, graph search, and online traversability fusion into a **zero-ROS C++17 core** (`src/tgs_core`, `libtgs_nav_core.so`), wrapped by native C++17 nodes for both **ROS 1 Noetic** (`src/tgs_planner_ros`) and **ROS 2 Humble** (`ros2/tgs_planner_ros2`).

---

## 1. Build

Install the [system prerequisites](../README.md#quick-start) and run
`bash tools/setup_mapper_deps.sh` once from the repository root. Use the
appropriate ROS environment for each build.

### ROS 1 Noetic (Catkin — Jetson Orin Nano / Ubuntu 20.04)
```bash
bash tools/build_ros1.sh
source devel/setup.bash
```

### ROS 2 Humble (Colcon — Ubuntu 22.04 / Conda Humble)
```bash
bash tools/build_ros2.sh
source install_ros2/setup.bash
```

> Keeping ROS 2 in `ros2/tgs_planner_ros2` keeps ROS 1 `catkin_make` (`src/`) 100% isolated without ignore-file conflicts, while `colcon build --base-paths src/tgs_core ros2/tgs_planner_ros2` cleanly compiles both shared C++17 core and ROS 2 nodes.

---

## 2. Interactive RViz Visualization & Start / Goal Selection

Both ROS 1 (`rviz/tgs_ros1.rviz`) and ROS 2 (`rviz/tgs_ros2.rviz`) render:
- **Elevation-colored traversable surface mesh** (blue → cyan → green → yellow → red by height),
- **Blocked/partial boundary triangles** in translucent gray,
- **Horizontal elevation contour lines** every `0.25 m` (makes staircases and overlapping multi-floor decks readable at a glance),
- **Interactive start (green) and goal (red) markers + 3D planned route** (`/tgs/path`).

### Instant Synthetic Staircase Demo (No Robot or Bag Required)
```bash
# ROS 1 Noetic
bash tools/demo_rviz_ros1.sh

# ROS 2 Humble
bash tools/demo_rviz_ros2.sh
```
Both scripts generate a two-level staircase with an upper-landing obstacle, build `stairs.tgs`, launch the native C++17 global planner node, and open RViz preconfigured.

### Three Ways to Pick Start & Goal in RViz
1. **3D Multi-Floor Selection (`Publish Point` → `/clicked_point`)** — *Recommended for stacked/overlapping floors*:
   - Click #1 on the 3D surface mesh sets the **start** (exact XYZ selects the exact floor layer).
   - Click #2 sets the **goal** and immediately plans + publishes `/tgs/path` (and `/tgs/body_path`).
   - Click #3 starts a new start/goal pair.
2. **Standard RViz 2D Tools (`2D Pose Estimate` → `/initialpose`, `2D Nav Goal` → `/move_base_simple/goal` or `/goal_pose`)**:
   - Automatically resolves the best-supported surface layer at `(x, y)` (preferring the live robot TF altitude if available, or the lowest walkable layer in offline RViz mode).
3. **Reset Selection**:
   ```bash
   # ROS 1
   rostopic pub -1 /tgs/clear std_msgs/Empty "{}"
   # ROS 2
   ros2 topic pub --once /tgs/clear std_msgs/msg/Empty "{}"
   ```

---

## 3. Unified Topic & Parameter Interface

| Role | ROS 1 (`tgs_planner_ros`) | ROS 2 (`tgs_planner_ros2`) | Type |
|---|---|---|---|
| Surface + Contours | `/tgs/surface_markers` | `/tgs/surface_markers` | `MarkerArray` (latched / transient local) |
| Start / Goal Markers | `/tgs/interaction_markers` | `/tgs/interaction_markers` | `MarkerArray` |
| Support-Height 3D Path | `/tgs/path` | `/tgs/path` | `nav_msgs/Path` |
| Body-Height 3D Path | `/tgs/body_path` | `/tgs/body_path` | `nav_msgs/Path` |
| 3D Click Start/Goal | `/clicked_point` | `/clicked_point` | `PointStamped` |
| 2D Start | `/initialpose` | `/initialpose` | `PoseWithCovarianceStamped` |
| 2D / 3D Goal | `/move_base_simple/goal`, `/goal` | `/goal_pose`, `/goal` | `PoseStamped` |
| Planner status | `~status` | `/tgs/status` | `std_msgs/String` |
| Fusion diagnostics | `~diagnostics` | `/tgs/fusion_diagnostics` | `std_msgs/String` |
| Labeled Fused Cloud | `/tgs/cloud` | `/tgs/cloud` | `PointCloud2` (`x,y,z,support,low_obstacle`) |
| Filtered Obstacles | `/tgs/obstacles` | `/tgs/obstacles` | `PointCloud2` (`xyz`) |
| Confirmed Pit Exclusions (Eq. 13) | `/tgs/exclusions` | `/tgs/exclusions` | `PointCloud2` (`xyz`) |
| Local Reference Window | `/tgs/reference` | `/tgs/reference` | `nav_msgs/Path` |

---

## 4. ROS 1 integration with SCAN-Planner

Run the TGS nodes alone with

```bash
roslaunch tgs_planner_ros tgs_planner.launch \
  surface_map_file:=/path/to/site.tgs odom_topic:=/odom cloud_topic:=/points
```

To include an external local planner, follow the
[SCAN-Planner setup](../examples/local_planners/scan_planner/README.md)
and use its [launch file](../examples/local_planners/scan_planner/tgs_scan.launch)
in place of the command above. The launch connects the complete body-height
path, body and sensor odometry, and filtered obstacles to SCAN. It starts no
velocity bridge. ROS 2 provides the native TGS planning and fusion nodes.

Check the selected footprint radius before use. The global planner can retry
a 0.30 m request at 0.20 m and 0.15 m. Set the planner parameter
`min_fallback_radius` to `0.0` to disable radius fallback.

Install `livox_ros_driver2` separately before the ROS 1 build if you need
raw Livox packets. For offline validation, see the
[replay guide](VALIDATION.md) for split recordings, required topics,
frame-count checks and the two-floor results.
