# Benchmarks and deployment results

## 1. Public Datasets: Cross-Level Stair Connectivity (M3ED & GrandTour)

| Method | M3ED Stairs | M3ED St.well | M3ED Rocky | GrandTour ARC-1 | GrandTour ARC-2 | GrandTour SPX-2 | **Total** |
|---|---:|---:|---:|---:|---:|---:|---:|
| PCT-Planner [6] | 0/4 | 0/6 | 4/6 | 0/3 | 0/5 | 0/3 | 4/27 |
| ReTAP [16] | **4/4** | 0/6 | 1/6 | 1/3 | 0/5 | 0/3 | 6/27 |
| GaitMesh [10] | 0/4 | 2/6 | 4/6 | 1/3 | 0/5 | 1/3 | 8/27 |
| MeshNav [8] | **4/4** | 0/6 | **6/6** | 1/3 | 1/5 | 2/3 | 14/27 |
| TGS w/o Compl. | **4/4** | 3/6 | **6/6** | **3/3** | **5/5** | **3/3** | 24/27 |
| **TGS-Planner (Ours)** | **4/4** | **6/6** | **6/6** | **3/3** | **5/5** | **3/3** | **27/27** |

## 2. Closed-Loop Simulation: 96 Multi-Level Tasks (Shared SCAN @ 0.70 m/s)

| System (+SCAN) | Global Routes | Static (64) | Static SPL | New Low (16) | New Pit (16) | **SR (%)** | **SPL** |
|---|---:|---:|---:|---:|---:|---:|---:|
| ReTAP [16] | 88/96 | 12/64 | 0.184 | 3/16 | 0/16 | 15.6% | 0.154 |
| MeshNav [8] | 61/96 | 19/64 | 0.282 | 0/16 | 0/16 | 19.8% | 0.188 |
| PCT-Planner [6] | 58/96 | 24/64 | 0.269 | 0/16 | 0/16 | 25.0% | 0.179 |
| GaitMesh [10] | 94/96 | 41/64 | 0.479 | 0/16 | 0/16 | 42.7% | 0.319 |
| **TGS-Planner (Ours)** | **96/96** | **63/64** | **0.739** | **16/16** | **16/16** | **99.0%** | **0.790** |

## 3. Real Unitree Go2 + Livox Mid-360S on **Jetson Orin Nano (ARM64, ROS 1 Noetic)**

The two-floor run used a prebuilt map and both recording segments. The remaining timings are historical measurements. A dash marks an unverified metric. Raw Livox packets carry no recorded low-obstacle labels (N/A).

| Real Go2 Scene | Cells | Prewarm (ms) | Global Plan | Online Fusion p50 / p95 (ms) | Pit exclusions (frames) | Recorded low → support |
|---|---:|---:|---:|---:|---:|---:|
| `1071_box` (low-box corridor, `raw_livox`, 465 fr) | 5,125 | 16.3 | **1.7 ms** (3 wp, `r=0.30 m`) | 6.83 / 8.44 | — | N/A |
| `box_prone` (low-box crouching Go2, `raw_livox`, 85 fr) | 18,390 | 84.8 | **5.4 ms** (5 wp, `r=0.30 m`) | 4.74 / 6.37 | — | N/A |
| `indoor_two_floor` (2-floor stairwell, 531 frames) | 18,390 | 96.9 | **38.5 ms** (17 wp, `r=0.20 m`) | 8.047 / 9.300 | 0 | **2 / 3,452**¹ |
| `exp2_loop` (multi-level loop, 410 fr) | 47,045 | 217.0 | **47.5 ms** (10 wp, `r=0.30 m`) | 5.51 / 7.28 | — | — |
| `exp3_loop` (campus loop, `raw_livox`, 736 fr) | 72,737 | 338.7 | **191.4 ms** (18 wp, `r=0.30 m`) | 7.99 / 10.85 | — | N/A |
| `exp4` (nominal / +6 cm Z −2° pitch / pit stress) | 72,185 | 310.5 | **58.8 ms** (9 wp, `r=0.30 m`) | 6.42 / 8.56 | — | — |
| `154558_inspection` (6.8 GB indoor/outdoor, 1,200 fr) | 70,840 | 222.8 | **140–216 ms** (3/3 @ `r=0.30 m`) | 5.24 / 6.42 | — | — |

¹ **Full replay at the default 5 cm threshold.** All 531 frames (86 + 445) carried labels. Two of the 3,452 points previously labeled as low obstacles became support in frame 430 (0.0579%). The first 50 frames miss both differences. Recorded labels come from a previous processing run and cannot establish the physical miss rate. At 4 cm the count fell to 0 / 3,452, while frames without support increased from 24 to 25. [Replay settings and detailed results](VALIDATION.md) include both runs. Without the private map and recordings, `bash tools/run_full_validation.sh` explicitly skips replay.

## 4. Verified Multi-Platform & Downstream Integration Matrix

| Integration Test | Environment | Verified Result |
|---|---|---|
| **Standalone C++17 core and mapper** | WSL2 x86_64 and Jetson ARM64 | 3/3 mapper tests, 9/9 strict synthetic cases, one core CTest with 8/8 checks, Python staircase pipeline |
| **ROS 1 Noetic** | WSL2 x86_64 and Jetson ARM64 | Both TGS nodes and offline benchmark built, 8/8 core checks passed. The updated nodes passed 9/9 headless integration tests on WSL2. |
| **Offline Go2 replay** | Jetson ARM64 | 531/531 labeled frames, 1/1 route planned. See the comparison above. |
| **ROS 2 Humble** | WSL2 x86_64, Conda Humble | Both nodes built, 8/8 core checks and 8/8 headless integration tests passed |
| **ROS 2 Jazzy** | Jetson AGX Orin, Ubuntu 24.04 ARM64 | Full build, 3/3 mapper tests, 8/8 core checks and 7/7 headless integration tests before the RViz color check was added. [Replay of 531 exported frames](VALIDATION.md#ros-2-validation) |
| **[SCAN-Planner example](../examples/local_planners/scan_planner/)** | ROS 1, WSL2 x86_64 | Synthetic inputs and a locally installed SCAN build produced a B-spline trajectory. No robot motion was tested. |
| **Multi-SLAM Front-Ends (`from-bag`)** | ARM64 & x86_64 | **PASS** — FAST-LIO2, Point-LIO, DLIO, LOAM, RTAB-Map ICP, Lightning-LM, KISS-ICP, HDL |

---

## Unitree Go2 sensor processing

The [ROS 1 package](../src/tgs_planner_ros/) provides the following processing options for the Go2.

1. **Mid-360S Tag Confidence Filter** (`self_filter.hpp`): Drops multipath low-confidence tags (`0x10`/`0x20`).
2. **Rigid Go2 Torso / Head / Leg-Echo Self-Filter** (`self_filter.hpp`): Prevents self returns from blocking the local start cylinder.
3. **Class-Separated Voxel Downsampling** (`tgs_online_fusion_node.cpp`): Downsamples support, low-obstacle, and tall-obstacle clouds separately so 5–30 cm low boxes never merge with ground centroids.
4. **Race-Free Native Cloud Fusion Handshake & Outer-ROI Raycast Preservation**: Ensures downstream local planners wait for the first fused cloud and clear receding dynamic obstacles.

## Acknowledgments

This work was supported in part by the National Natural Science Foundation of China under Grant 42425401 and Grant 62603519, and in part by the National Key Research and Development Program of China under Grant 2023YFB3907100.
