# Connect TGS to SCAN-Planner on ROS 1

This example starts the two TGS nodes and the external SCAN planning node in
reference-path mode. It starts no controller, simulator, hardware driver or
velocity bridge. Use a separate ROS master for offline tests. SCAN reads the
global parameter `/body_pose_topic`, which this launch sets to `/tgs/body_pose`.

1. Install [SCAN-Planner](https://github.com/wuyi2121/SCAN-Planner) separately.
   Build its ROS 1 planning packages in their own Catkin workspace. Use a version
   providing `scan_planner/launch/advanced_param.xml` with reference-path mode 3.
2. Build TGS with `bash tools/build_ros1.sh`. In a new shell at the TGS root run
   the commands below. Set the first path to the external workspace.

```bash
source /opt/ros/noetic/setup.bash
source /path/to/scan_ws/devel/setup.bash
source devel/setup.bash --extend
rospack find scan_planner
roslaunch examples/local_planners/scan_planner/tgs_scan.launch \
  surface_map_file:=/path/to/site.tgs odom_topic:=/odom cloud_topic:=/points
```

3. Supply time-aligned body odometry and LiDAR returns. Use the same map frame
   as the surface. For a sensor-frame cloud, supply the timestamped transforms
   to `map` and `base_link`. For registered points set the cloud frame to `map`.
   Set `base_height` to the height of the body origin above support.
4. Wait for odometry, then select a start and goal on the surface with RViz
   **Publish Point**. Use `rosnode info /tgs_scan/scan_planner_node` to verify the
   connections and `rostopic list | grep bspline` to locate the external trajectory.

| TGS output | SCAN input | Meaning |
| --- | --- | --- |
| `/tgs/body_path` | `/initial_path` | Complete 3D body reference, including height |
| `/tgs/body_pose` | Body odometry | Body pose in map coordinates |
| `/tgs/sensor_pose` | Sensor odometry | Sensor pose stamped with the cloud |
| `/tgs/obstacles` | World-frame LiDAR input | XYZ obstacles, low obstacles and confirmed exclusions |

The example selects `profile:=quadruped` by default. See [engineering settings](../../../docs/ENGINEERING.md) for the fixed radius, boundary cost and timing constraints.

The TGS wrapper already transforms the sensor data. The launch disables a second
extrinsic transform. The upstream XYZ input cannot interpret TGS support labels.
Use the obstacle cloud so ground points do not enter its obstacle layer. This
interface omits support returns that a custom terrain-aware controller might need.
The local trajectory and its execution remain the responsibility of the external
planner and controller. Check the planning radius actually selected before any
hardware deployment.
