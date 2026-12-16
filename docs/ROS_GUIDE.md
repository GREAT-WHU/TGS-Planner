# TGS-Planner Dual ROS 1 / ROS 2 & Local Planner Guide

TGS-Planner separates all paper geometry, graph search, and online traversability fusion into a **zero-ROS C++17 core** (`src/tgs_core`, `libtgs_nav_core.so`), wrapped by native C++17 nodes for both **ROS 1 Noetic** (`src/tgs_planner_ros`) and **ROS 2 Humble and Jazzy** (`ros2/tgs_planner_ros2`).

---

## 1. Build

Install the [dependencies for your build](../README.md#quick-start).
Run `bash tools/setup_mapper_deps.sh` for a full build. With a prebuilt
`.tgs` file, set `TGS_BUILD_MAPPER=0` to skip the mapper and its dependencies.

### ROS 1 Noetic (Catkin — Jetson Orin Nano / Ubuntu 20.04)
```bash
bash tools/build_ros1.sh
source devel/setup.bash
```

### ROS 2 Jazzy (Ubuntu 24.04) or Humble (Ubuntu 22.04)

```bash
source /opt/ros/jazzy/setup.bash  # use /opt/ros/humble/setup.bash for Humble
bash tools/build_ros2.sh
source install_ros2/setup.bash
ctest --test-dir build_ros2/tgs_core --output-on-failure
```

To use a previously generated map on a headless host, run

```bash
ros2 launch tgs_planner_ros2 tgs_ros2.launch.py \
  surface_map_file:=/absolute/path/to/site.tgs map_frame:=map robot_frame:=base_link \
  odom_topic:=/odom cloud_topic:=/points enable_fusion:=true use_rviz:=false
```

The planner and fusion nodes publish paths and sensor products. Robot drivers,
odometry and motion control are external. To test both nodes without hardware,
follow the [synthetic ROS 2 checks](VALIDATION.md#ros-2-validation).

---

## 2. Interactive RViz Visualization & Start / Goal Selection

The [ROS 1](../rviz/tgs_ros1.rviz) and [ROS 2](../rviz/tgs_ros2.rviz) presets use the same colors.

- **Traversable surfaces** use opaque teal (`#29AD97`) across all floors, stairs and ramps.
- **Blocked triangles** appear in translucent orange.
- **The global path** appears in yellow, with a green start and an orange goal.

The grid and elevation contours are off by default. Set the planner node's
`contour_step` parameter to `0.25` at startup for contours every 25 cm.
The yellow marker is raised 12 cm above the route for visibility. Enable
**Support Path** to inspect the original heights on `/tgs/path`.

### Instant Synthetic Staircase Demo (No Robot or Bag Required)
```bash
# ROS 1 Noetic
bash tools/demo_rviz_ros1.sh

# ROS 2 Humble / Jazzy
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
| Surface mesh | `/tgs/surface_markers` | `/tgs/surface_markers` | `MarkerArray` (latched / transient local) |
| Start / Goal Markers | `/tgs/interaction_markers` | `/tgs/interaction_markers` | `MarkerArray` |
| Global Path Marker | `/tgs/path_marker` | `/tgs/path_marker` | `Marker` |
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

### ROS 1 and ROS 2 input and reset behavior

- Set RViz's fixed frame to `map_frame`. Nonempty frame IDs on `/initialpose`,
  `/clicked_point`, `/goal` and the RViz goal topic must match it. For pose goals the
  planner uses the latest robot TF, or the last selected start if TF is unavailable.
- Publish little-endian `PointCloud2` with one FLOAT32 field each for
  `x`, `y` and `z`. Organized clouds may include row padding. The node discards
  invalid field offsets, truncated messages and nonfinite points.
- For clouds already in the map frame, publish `Odometry` with the
  body position expressed in that same frame. For sensor-frame clouds, provide
  TF from the sensor into the map and robot frames. ROS 1 requests the scan
  timestamp first and falls back to the latest TF. ROS 2 uses the latest TF.
- On `/tgs/clear` or a failed plan, the planner publishes empty support and body
  paths and deletes the RViz line on `/tgs/path_marker`. Fusion publishes an
  empty `/tgs/reference` and stops producing route-dependent outputs until the next
  valid plan. Downstream consumers must discard cached paths on an empty message.
- The ROS 1 service `/tgs_global_planner/cancel` (`std_srvs/Trigger`) also invalidates
  the route. The asynchronous worker discards obsolete results. Without a route,
  Noetic still reports filtered returns as obstacles and resets `/tgs/terrain_direct`
  to false. The ROS 2 node waits for a new route before publishing fused scans.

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
