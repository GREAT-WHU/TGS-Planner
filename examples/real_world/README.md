# Real-world mapping and planning examples

These two surveys come from our Unitree Go2 field experiments — one outdoor stair-and-ramp site (`stairs_and_ramp`) and one two-floor indoor building with two staircases (`indoor_two_floor`). Each includes a registered point cloud and its matching sensor trajectory. You can rebuild both maps and verify a route on each without ROS, a robot or a bag file.

| Survey | Point cloud | Keyframe poses | Example route |
| --- | ---: | ---: | --- |
| `stairs_and_ramp` | [189,548 points](stairs_and_ramp.pcd) | [119 poses](stairs_and_ramp_trajectory.txt) | Climb two outdoor flights of stairs |
| `indoor_two_floor` | [430,728 points](indoor_two_floor.pcd) | [208 poses](indoor_two_floor_trajectory.txt) | Climb from Floor 1 lobby to Floor 2 corridor |

## Run the examples

From the repository root, install the [base and mapper dependencies](../../README.md#quick-start). Build once with `bash tools/build_core.sh` or use a full ROS build that includes the mapper. Run both examples with one command.

```bash
bash examples/real_world/run.sh
```

To run one survey, append `stairs_and_ramp` or `indoor_two_floor`. The [script](run.sh) prints a fresh output directory. Each survey has its own `site.tgs`, `build.log`, `build.json`, `audit.json`, `route.json` and `verify.json`. A successful run prints `"valid": true` and `"invalid_segments": []` for each route. A build, planning or verification failure returns a nonzero exit status.

You can also inspect any generated `.tgs` map, trajectory and route interactively in the browser with the built-in viewer:

```bash
python3 -m tgs_py view /path/to/site.tgs --trajectory examples/real_world/indoor_two_floor_trajectory.txt --route /path/to/route.json
```

![Top view of the outdoor stair ascent and 3D oblique view of the two-floor indoor climb, showing the recorded survey trajectories, planned routes and elevation profiles.](routes.png)

The white dashed lines trace the sensor during mapping. The orange lines show offline plans between selected ground contacts. Both surveys loop back near their starting points, so planning between the first and last poses would skip most of the terrain. The lower plots show waypoint elevation against distance along each planned route.

## Reference settings and results

Coordinates are in metres in each survey’s local, Z-up frame. Both queries use a **0.30 m robot radius**. The finer 0.07 m grid on `stairs_and_ramp` resolves the outdoor stair treads cleanly; a coarser grid can send the planner up the side ramp instead. On `indoor_two_floor`, both staircases connect Floor 1 and Floor 2 bidirectionally at 0.10 m resolution with 208/208 trajectory pose support.

| Survey | Grid | Sensor height | Start (x, y, z) | Goal (x, y, z) | Length | Verified segments |
| --- | ---: | ---: | --- | --- | ---: | ---: |
| `stairs_and_ramp` | 0.07 m | 0.396 m | 2.15, 4.31, -0.36 | 7.07, 9.36, 3.07 | 10.21 m | 6/6 |
| `indoor_two_floor` | 0.10 m | 0.406 m | 2.22, 1.98, -0.40 | 14.89, 8.56, 3.78 | 32.30 m | 20/20 |

We verified both routes on Ubuntu 20.04 (WSL2, x86-64). Route length and waypoint count can vary slightly across builds or optional quadruped profiles.

## File format

- Each `*.pcd` contains XYZ points from the registered survey cloud, stored as binary PCD v0.7 with three float32 fields (`indoor_two_floor.pcd` is cropped to the building footprint and 5 cm voxel-filtered to keep repository size compact while preserving both floors, walls, ceilings and staircases).
- Each `*_trajectory.txt` uses TUM order, `t x y z qx qy qz qw`. Each row gives the corrected sensor pose in the same frame as its cloud. The point cloud and trajectory in each pair share the same filename prefix.
- To use your own point cloud and trajectory, see the [SLAM import guide](../../docs/SLAM_GUIDE.md).
