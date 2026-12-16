# Outdoor mapping and planning examples

These two surveys come from our field experiments. Each includes a registered point cloud and the matching sensor poses. You can rebuild both maps and verify a route on each without ROS, a robot or a bag file.

| Survey | Point cloud | Keyframe poses | Example route |
| --- | ---: | ---: | --- |
| `stairs_and_ramp` | [189,548 points](stairs_and_ramp.pcd) | [119 poses](stairs_and_ramp_trajectory.txt) | Climb two flights of stairs |
| `long_slope` | [127,115 points](long_slope.pcd) | [116 poses](long_slope_trajectory.txt) | Descend a long slope |

## Run the examples

From the repository root, install the [base and mapper dependencies](../../README.md#quick-start). Build once with `bash tools/build_core.sh` or use a full ROS build that includes the mapper. Run both examples with one command.

```bash
bash examples/real_world/run.sh
```

To run one survey, append `stairs_and_ramp` or `long_slope`. The [script](run.sh) prints a fresh output directory. Each survey has its own `site.tgs`, `build.log`, `build.json`, `audit.json`, `route.json` and `verify.json`. A successful run prints `"valid": true` and `"invalid_segments": []` for each route. A build, planning or verification failure returns a nonzero exit status.

![Top views and elevation profiles of the stair ascent and long descent, showing the recorded survey trajectories and the two planned routes.](routes.png)

The white dashed lines trace the sensor during mapping. The orange lines show offline plans between selected ground contacts. Both surveys return near their starting points, so planning between the first and last poses would skip most of the terrain. The lower plots show waypoint elevation against distance along each planned route.

## Reference settings and results

Coordinates are in metres in each survey’s local, Z-up frame. Both queries use a **0.30 m robot radius**. The finer grid on `stairs_and_ramp` resolves the stair treads. A coarser grid can send the planner up the ramp instead.

| Survey | Grid | Sensor height | Start (x, y, z) | Goal (x, y, z) | Length | Verified segments |
| --- | ---: | ---: | --- | --- | ---: | ---: |
| `stairs_and_ramp` | 0.07 m | 0.396 m | 2.15, 4.31, -0.36 | 7.07, 9.36, 3.07 | 10.72 m | 7/7 |
| `long_slope` | 0.10 m | 0.407 m | 0.04, 0.02, -0.37 | 29.15, 9.19, -3.49 | 40.91 m | 19/19 |

On Ubuntu 20.04 (WSL2, x86-64), the trajectory audit matched ground support within 0.16 m at 119/119 and 114/116 keyframes, respectively. Two poses in `long_slope` exceeded that tolerance. The route verifier separately checks each planned segment on the rebuilt map. Route length and waypoint count can vary across builds.

## File format

- Each `*.pcd` contains all XYZ points from the registered survey cloud, stored as binary PCD v0.7 with three float32 fields. The export preserves the original point coordinates and order.
- Each `*_trajectory.txt` uses TUM order, `t x y z qx qy qz qw`. Each row gives the corrected sensor pose in the same frame as its cloud. Time is in seconds from the first keyframe, preserving the original sampling intervals. Each point cloud and trajectory share the same filename prefix.
- To use your own point cloud and trajectory, see the [SLAM import guide](../../docs/SLAM_GUIDE.md).
