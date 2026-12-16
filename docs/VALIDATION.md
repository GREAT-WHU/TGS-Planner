# Validation and recording coverage

## Public tests

Start at the repository root with the [build prerequisites](../README.md#quick-start).
`bash tools/build_core.sh` runs three [mapper tests](../src/tgs_core/mapping/examples/)
and one CTest entry containing eight core checks. To rerun the mapper tests
without rebuilding, use `bash tools/build_mapper.sh --test-only`. The mapper suite includes nine
synthetic maps. The strict comparison checks 46 output files per map.

For the ROS 1 build and the complete synthetic staircase pipeline, run

```bash
bash tools/build_ros1.sh
bash tools/run_full_validation.sh
```

Without a recording, the last line reports `[SKIPPED] Real recording`.
The script needs Noetic, the built ROS 1 workspace and the mapper. It reads
recordings directly without publishing them to the ROS network.

## ROS 1 node tests

With the Noetic workspace built and the [synthetic stairs](../README.md#quick-start)
generated, run

```bash
source devel/setup.bash
python3 src/tgs_planner_ros/test/test_navigation_ros1.py /tmp/tgs_demo/stairs.tgs
```

This uses `roslaunch`, `rospy` and NumPy. The script starts a private master on
a local port and launches the two nodes under test. The nine cases cover
surface colors and contour defaults, clear, service cancellation, unreachable
goals, a reset during a burst of scans, initial pose frames and 2D goal height,
row padding, confidence tags and invalid layouts. They verify that the path
marker and reference are cleared, that unbound scans still produce conservative
obstacle labels, and that fusion recovers with a new route.

A separate Noetic run on WSL2 x86_64 fed the nodes 531 exported frames with
5,345,881 XYZ points and body odometry. It received 531 timestamp-matched
reference paths. After clearing the route, resending the last scan produced
only obstacle labels and no new reference. This check used a prebuilt map.
The Noetic node filters and voxelizes its output, so original per-point label
comparisons use the offline benchmark described below.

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
531 frames exported from the same split ROS 1 recording described below.
The harness published map-frame XYZ and body odometry to the ROS 2 nodes using
the recorded timestamps. It checked the returned timestamp and XYZ for every
frame and counted 531 reference paths. At the default 5 cm threshold, two of
the 3,452 recorded low points became support in frame 430. The label counts
per frame were unchanged by the ROS 2 fixes. This was a headless topic replay
using a prebuilt map. Native rosbag2 playback and robot motion were outside
the test. The public tests use no private recordings.

## Replay a split ROS 1 recording

Provide a matching prebuilt map and the segments of one recording in time order.
The example assumes a labeled recording with exactly 531 usable frames.
Substitute the paths, topic names and expected count for your data. The
two-floor recording and map are private and are excluded from the distribution.

```bash
export TGS_BAG_TEST_MAP=/path/to/site.tgs
export TGS_BAG_PATH_TOPIC=/tgs/body_path
export TGS_BAG_BODY_POSE_TOPIC=/tgs/body_pose
export TGS_BAG_SENSOR_POSE_TOPIC=/tgs/sensor_pose
export TGS_BAG_CLOUD_TOPIC=/tgs/cloud
export TGS_BAG_REQUIRE_LABELS=1
export TGS_BAG_EXPECT_FRAMES=531
export TGS_BAG_DUMP_DISAGREEMENTS=1
bags=(/path/to/part-1.bag /path/to/part-2.bag)
TGS_BAG_TAU_OBS=0.05 bash tools/run_full_validation.sh "${bags[@]}"
TGS_BAG_TAU_OBS=0.04 bash tools/run_full_validation.sh "${bags[@]}"
```

For a single recording, use one argument or set `TGS_BAG_TEST_FILE`. Use
`TGS_BAG_MAX_FRAMES` only for short diagnostics. By default replay processes
all segments. A missing route, failed plan, empty segment, missing required
labels or incorrect expected count returns a nonzero exit code. A successful
exit confirms execution and coverage. Review the label and exclusion counts
separately.

Point-cloud mode expects a body-height path, body and sensor odometry, and
registered points in the `map` frame. Poses must fall within 60 ms of each
accepted cloud. The default body height is 0.48 m. The little-endian cloud
uses scalar FLOAT32 fields `x`, `y`, `z` and, for comparison, `support` and
`low_obstacle`. Raw Livox mode requires the external driver at build time
and cannot supply those labels. Unset `TGS_BAG_REQUIRE_LABELS` for unlabeled
data. Incomplete label coverage yields `recorded_label_comparison=N/A`.

## Two-floor Jetson replay

On Jetson Orin Nano with ROS 1 Noetic, both runs processed 86 + 445 frames
with labels on all 531 frames and 5,345,881 input points. The planner loaded
an existing 18,390-cell map and replanned one route with 17 waypoints at a
0.20 m radius. The default run took 96.9 ms for loading and prewarming and
38.5 ms for planning. This test exercises planning and fusion on the recorded
inputs. It does not evaluate remapping the site.

| Metric | 5 cm default | 4 cm comparison |
| --- | ---: | ---: |
| Recorded low points now classified as support | 2 / 3,452 | 0 / 3,452 |
| New low-obstacle labels | 6,031 | 7,802 |
| Support points | 207,034 | 198,911 |
| Recorded support points retained | 177,431 / 339,776 | 170,905 / 339,776 |
| Frames with no support points | 24 | 25 |
| Frames with pit exclusions | 0 | 0 |
| Fusion p50 / p95 (ms) | 8.047 / 9.300 | 8.138 / 9.471 |

`recorded_low_as_support` counts one direction of disagreement. Both differences
occurred in frame 430 (one-based), at point indices 12784 and 12785 (zero-based
after filtering nonfinite coordinates). Their heights above the local prior
were 45.54 mm and 43.87 mm. Both were within 3 mm of the fitted plane on a
locally flat patch. The 5 cm rule therefore accepted them as support.
A 50-frame run misses both points. Lowering the threshold to 4 cm removed
these two differences but reduced support by 8,123 points and left one more
frame without support. The default remains 5 cm.

The old labels are predictions from a previous processing run. Agreement
cannot establish the physical miss rate, and the exclusion count alone
cannot establish a false-positive rate. Independent annotations are needed
for both. Timings vary with platform load.
