# Validation and recording coverage

## Public tests

Start at the repository root with the [build prerequisites](../README.md#quick-start).
`bash tools/build_core.sh` runs three [mapper tests](../src/tgs_core/mapping/examples/)
and one CTest entry containing eight core checks. To rerun the mapper tests
without rebuilding, use `bash tools/build_mapper.sh --test-only`. The mapper suite includes nine
synthetic maps. The strict comparison checks 46 output files per map.

## ROS 2 validation

After [building ROS 2 and generating the synthetic staircase](../README.md#quick-start),
run the following from the repository root with the ROS 2 environment sourced.

```bash
source install_ros2/setup.bash
ctest --test-dir build_ros2/tgs_core --output-on-failure
python3 ros2/tgs_planner_ros2/test/test_navigation.py /tmp/tgs_demo/stairs.tgs
```

The second command runs eight core checks in one CTest. The Python suite launches
both nodes without RViz and checks eight scenarios. They cover surface colors
and contour defaults, 3D planning and local fusion, row padding, malformed cloud
layouts, clearing, an unreachable goal, initial pose frames and 2D goal height,
and a transformed LiDAR scan. Both invalidation tests require an empty reference,
deletion of the matching marker, silence on subsequent scans and successful
recovery after replanning.
Use the synthetic map for these tests because the expected landing heights and
endpoints are specific to that example.

On a Jetson AGX Orin running Ubuntu 24.04 and Jazzy, a separate check replayed
531 frames exported from a [two-floor recording](https://github.com/DXL-robotlab/TGS-Planner/blob/ros1/docs/VALIDATION.md#two-floor-jetson-replay).
The harness published map-frame XYZ and body odometry to the ROS 2 nodes using
the recorded timestamps. It checked the returned timestamp and XYZ for every
frame and counted 531 reference paths. At the default 5 cm threshold, two of
the 3,452 recorded low points became support in frame 430. The label counts
per frame were unchanged by the ROS 2 fixes. This was a headless topic replay
using a prebuilt map. Native rosbag2 playback and robot motion were outside
the test. The public tests use no private recordings.
