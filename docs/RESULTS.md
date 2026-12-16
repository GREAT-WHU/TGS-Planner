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

## 3. ROS 2 on Jetson AGX Orin

On Ubuntu 24.04 with Jazzy, both nodes processed 531 frames exported from a two-floor recording and produced 531 reference paths. At the default 5 cm threshold, two of 3,452 recorded low-obstacle points were classified as support in frame 430. See the [headless replay results](VALIDATION.md#ros-2-validation) for the scope of this test.

## 4. Verified Multi-Platform & Downstream Integration Matrix

| Integration Test | Environment | Verified Result |
|---|---|---|
| **Standalone C++17 core and mapper** | WSL2 x86_64 and Jetson ARM64 | 3/3 mapper tests, 9/9 strict synthetic cases, one core CTest with 8/8 checks, Python staircase pipeline |
| **ROS 2 Humble** | WSL2 x86_64, Conda Humble | Both nodes built, 8/8 core checks and 8/8 headless integration tests passed |
| **ROS 2 Jazzy** | Jetson AGX Orin, Ubuntu 24.04 ARM64 | Full build, 3/3 mapper tests, 8/8 core checks and 7/7 headless integration tests before the RViz color check was added. [Replay of 531 exported frames](VALIDATION.md#ros-2-validation) |
| **Multi-SLAM Front-Ends (`from-bag`)** | ARM64 & x86_64 | **PASS** — FAST-LIO2, Point-LIO, DLIO, LOAM, RTAB-Map ICP, Lightning-LM, KISS-ICP, HDL |

## Acknowledgments

This work was supported in part by the National Natural Science Foundation of China under Grant 42425401 and Grant 62603519, and in part by the National Key Research and Development Program of China under Grant 2023YFB3907100.
