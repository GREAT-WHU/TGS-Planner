# TGS-Planner for ROS 1 Noetic

The [ROS 1 Noetic package](../src/tgs_planner_ros/) provides global planning and online traversability fusion using the [shared C++17 core](../src/tgs_core/).

## 1. Build

Install the [dependencies for your build](../README.md#quick-start).
Run `bash tools/setup_mapper_deps.sh` for a full build. With a prebuilt
`.tgs` file, set `TGS_BUILD_MAPPER=0` to skip the mapper and its dependencies.

### ROS 1 Noetic (Catkin — Jetson Orin Nano / Ubuntu 20.04)
```bash
bash tools/build_ros1.sh
source devel/setup.bash
```

---

## 2. Interactive RViz Visualization & Start / Goal Selection

The [RViz configuration](../rviz/tgs_ros1.rviz) displays the following layers.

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
```
The demo generates a two-level staircase with an upper-landing obstacle, builds `stairs.tgs`, launches the global planner and opens RViz.

### Three Ways to Pick Start & Goal in RViz
1. **3D Multi-Floor Selection (`Publish Point` → `/clicked_point`)** — *Recommended for stacked/overlapping floors*:
   - Click #1 on the 3D surface mesh sets the **start** (exact XYZ selects the exact floor layer).
   - Click #2 sets the **goal** and immediately plans + publishes `/tgs/path` (and `/tgs/body_path`).
   - Click #3 starts a new start/goal pair.
2. **Standard RViz 2D Tools (`2D Pose Estimate` → `/initialpose`, `2D Nav Goal` → `/move_base_simple/goal`)**:
   - Automatically resolves the best-supported surface layer at `(x, y)` (preferring the live robot TF altitude if available, or the lowest walkable layer in offline RViz mode).
3. **Reset Selection**:
   ```bash
   # ROS 1
   rostopic pub -1 /tgs/clear std_msgs/Empty "{}"
   ```

---

## 3. ROS 1 topics

| Role | ROS 1 (`tgs_planner_ros`) | Type |
|---|---|---|
| Surface mesh | `/tgs/surface_markers` | `MarkerArray` (latched) |
| Start / Goal Markers | `/tgs/interaction_markers` | `MarkerArray` |
| Global Path Marker | `/tgs/path_marker` | `Marker` |
| Support-Height 3D Path | `/tgs/path` | `nav_msgs/Path` |
| Body-Height 3D Path | `/tgs/body_path` | `nav_msgs/Path` |
| 3D Click Start/Goal | `/clicked_point` | `PointStamped` |
| 2D Start | `/initialpose` | `PoseWithCovarianceStamped` |
| 2D / 3D Goal | `/move_base_simple/goal`, `/goal` | `PoseStamped` |
| Planner status | `~status` | `std_msgs/String` |
| Fusion diagnostics | `~diagnostics` | `std_msgs/String` |
| Labeled Fused Cloud | `/tgs/cloud` | `PointCloud2` (`x,y,z,support,low_obstacle`) |
| Filtered Obstacles | `/tgs/obstacles` | `PointCloud2` (`xyz`) |
| Confirmed Pit Exclusions (Eq. 13) | `/tgs/exclusions` | `PointCloud2` (`xyz`) |
| Local Reference Window | `/tgs/reference` | `nav_msgs/Path` |

---

### Input and reset behavior

- Set RViz's fixed frame to `map_frame`. Nonempty frame IDs on `/initialpose`,
  `/clicked_point`, `/goal` and the RViz goal topic must match it. For pose goals the
  planner uses the latest robot TF, or the last selected start if TF is unavailable.
- Publish little-endian `PointCloud2` with one FLOAT32 field each for
  `x`, `y` and `z`. Organized clouds may include row padding. The node discards
  invalid field offsets, truncated messages and nonfinite points.
- For clouds already in the map frame, publish `Odometry` with the
  body position expressed in that same frame. For sensor-frame clouds, provide
  TF from the sensor into the map and robot frames. ROS 1 requests the scan
  timestamp first and falls back to the latest TF.
- On `/tgs/clear` or a failed plan, the planner publishes empty support and body
  paths and deletes the RViz line on `/tgs/path_marker`. Fusion publishes an
  empty `/tgs/reference` and stops producing route-dependent outputs until the next
  valid plan. Downstream consumers must discard cached paths on an empty message.
- The ROS 1 service `/tgs_global_planner/cancel` (`std_srvs/Trigger`) also invalidates
  the route. The asynchronous worker discards obsolete results. Without a route,
  Noetic still reports filtered returns as obstacles and resets `/tgs/terrain_direct`
  to false.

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
velocity bridge.

Check the selected footprint radius before use. The global planner can retry
a 0.30 m request at 0.20 m and 0.15 m. Set the planner parameter
`min_fallback_radius` to `0.0` to disable radius fallback.

Install `livox_ros_driver2` separately before the ROS 1 build if you need
raw Livox packets. For offline validation, see the
[replay guide](VALIDATION.md) for split recordings, required topics,
frame-count checks and the two-floor results.
