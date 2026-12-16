# TGS-Planner Offline Surface Mapper (`tgs_build`)

Zero-ROS C++17 multi-level surface mapper that reconstructs bounded traversable surface patches, explicit step links, and void-safe local gap completions from a registered 3D point cloud (`map.pcd`) and its collection trajectory (`trajectory.txt`).

## Build

Install the [system prerequisites](../../../README.md#quick-start) and run the following from the repository root.

```bash
bash tools/setup_mapper_deps.sh
bash tools/build_mapper.sh
```

The second command builds `build_mapper/tgs_build` and runs the
[three mapper tests](examples/README.md). The standalone core, ROS 1 and ROS 2
build scripts include this step by default. See the
[root guide](../../../README.md) for the Python CLI and ROS commands.
