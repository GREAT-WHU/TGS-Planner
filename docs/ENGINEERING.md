# 四足工程配置与验收

TGS 构建分层可通行面，规划全局路径，并将地表先验与新扫描融合后交给独立局部规划器。定位、局部轨迹跟踪、足端控制和硬件停机由外部系统负责。录包回放可以检查连通性、点云判别和接口行为。实机通行还需独立验证定位漂移、动态避障与运动控制。

## 安装和第一次运行

使用此目录的源文件。先按 [README](../README.md#quick-start) 安装编译工具和建图依赖。Linux 或 WSL 路径下执行下列命令。已有编译结果时请核对环境变量指向本次构建。

~~~bash
bash tools/setup_mapper_deps.sh
bash tools/build_core.sh
export PYTHONPATH="$PWD/python:$PYTHONPATH"
export TGS_BUILD_BIN="$PWD/build_mapper/tgs_build"
export TGS_CORE_LIB="$PWD/build_core/libtgs_nav_core.so"
export MAP_CFG="$PWD/config/tgs_mapping_quadruped.yaml"
python3 -m tgs_py build --pcd examples/real_world/indoor_two_floor.pcd \
  --trajectory examples/real_world/indoor_two_floor_trajectory.txt \
  --config "$MAP_CFG" --sensor-height 0.406 --out /tmp/indoor_two_floor.tgs
python3 -m tgs_py inspect /tmp/indoor_two_floor.tgs
python3 -m tgs_py audit /tmp/indoor_two_floor.tgs --trajectory examples/real_world/indoor_two_floor_trajectory.txt \
  --sensor-height 0.406 --radius 0.30
~~~

传入同一世界坐标系、单位为米且 Z 向上的配准 PCD 和传感器轨迹，轨迹每行为 `t x y z qx qy qz qw`。标定的传感器高度与导航时的机身原点高度可以不同。有同源地面和障碍候选时可同时指定 `--ground ground.pcd --obstacles observations.pcd`。仅有机身轨迹时先应用传感器外参。静止段、断时或重定位跳变不适合直接连成建图轨迹。

## 从录包建图

ROS 1 可加载 Noetic 的 Python rosbag 环境。ROS 2 使用对应的 rosbag2_py 环境，或安装兼容当前 Python 的 rosbags。自定义消息需要可用的消息定义。下例使用已去畸变的机体系 PointCloud2 和同一原点的 Odometry，坐标系不同须设置外参。路径可以是单个 bag 或仅含同一次连续运行分卷的目录。

~~~bash
python3 -m tgs_py from-bag /path/to/recording --preset navigation_lio \
  --interpolate --max-skew 0.055 --voxel 0.05 --chunk-frames 160 \
  --min-range 0.8 --max-range 12 --support-view-height 0.60 --support-view-depth 1.20 \
  --sensor-height 0.396 --config "$MAP_CFG" --out /tmp/tgs_run
python3 -m tgs_py inspect /tmp/tgs_run/site.tgs
~~~

- 预设读取 `/navigation_lio/deskewed` 和 `/navigation_lio/odom`。世界系已配准点云用 `--layout registered`，避免重复变换。按数字顺序读 ROS 1 分卷。先确认时钟连续，已恢复卷与原卷只选一份。
- 量程过滤和世界系体素采样后，完整观测保留给障碍判定。支撑候选在每帧传感器 Z 上方 0.60 m、下方 1.20 m 内取点。上限和下限可独立设置，0 关闭对应限制。狭窄视窗会漏掉下坡，过宽可能把其他楼层的点带进来。这两个参数只用于导入。
- 省略 `--sensor-height` 只导出 PCD 与轨迹。建图时可用 `auto` 或实测高度。检查导入统计、匹配帧数与轨迹首尾，传感器安装不同需重新标定。

### 已配准的世界系点云

下例适用于点云已在固定地图系内、里程计原点与采集时的视窗原点一致的录包。导入前请核对消息坐标系、外参、时间戳和高度。路径和话题应按实际录包修改。示例分两步执行，保留建图诊断文件。

~~~bash
python3 -m tgs_py from-bag /path/to/recording --preset generic \
  --layout registered --cloud /aligned_points --odom /odom --interpolate \
  --max-skew 0.055 --voxel 0.04 --chunk-frames 160 --min-range 0.2 --max-range 10 \
  --support-view-height 0.12 --support-view-close-uphill 0.30 \
  --support-view-depth 1.15 --support-view-radius 5.0 --obstacle-view-height 0.65 \
  --out /tmp/tgs_registered

sed 's/^trajectory_keyframe_spacing: .*/trajectory_keyframe_spacing: 0.50/' \
  config/tgs_mapping_quadruped.yaml > /tmp/tgs_registered/mapping.yaml
python3 -m tgs_py build --pcd /tmp/tgs_registered/support_view.pcd \
  --obstacles /tmp/tgs_registered/map.pcd --trajectory /tmp/tgs_registered/trajectory.txt \
  --sensor-height 0.49 --config /tmp/tgs_registered/mapping.yaml --threads 2 \
  --out /tmp/tgs_registered/site.tgs --keep-build /tmp/tgs_registered/build
~~~

示例只在临时配置中使用 0.50 m 关键帧间距，保留 0.20 m 步高上限。它在一组双层录包上缩短了下楼路径，换场景后应重新比较两座楼梯的双向路线、长度、障碍净空和局部规划器接收情况。项目默认间距仍为 0.45 m。近处上限作用于水平距离 1.6 m 以内的圆形区域，需同时设置基础上限。障碍上限会裁掉更高回波。请保留实际执行的命令，当前导入摘要没有保存全部视窗参数。将同一窄视窗用于机体系 LIO 扫描可能丢失楼梯支撑点。先检查分层和通道宽度，再核验固定站位的双向路线。放宽建图步高前应单独核实机器人能力。若局部规划器限制采样后的航点数量，长路径可能被拒收。验证时检查接收端状态和局部轨迹输出，不要仅凭全局成功状态判断可执行性。

## 三类配置

| 环节 | 文件 | 建议先核对 |
| --- | --- | --- |
| 离线测绘建图 | [四足 YAML](../config/tgs_mapping_quadruped.yaml) | resolution、max_step、sensor_height、结构点与楼梯阈值、`trajectory_keyframe_spacing` |
| 单遍在线录包建图 | [在线录包 YAML](../config/tgs_mapping_online_bag.yaml) | `max_step: 0.26`、步态关键帧平滑（`0.45 m / 5 帧`），配合非对称楼梯底板过滤 |
| ROS 1 | [全局规划](../src/tgs_planner_ros/config/tgs_global_planner_quadruped.yaml) 与 [在线融合](../src/tgs_planner_ros/config/tgs_online_fusion.yaml) | 半径、边界代价、目标 Z、TF 时效、传感器输入 |
| ROS 2 | [全局规划与在线融合](../ros2/tgs_planner_ros2/config/tgs_planner_ros2_quadruped.yaml) | 同上，启动参数会覆盖同名 YAML 参数 |

工程建图默认采用 0.10 m 网格、0.20 m 最大步高（稀疏单遍导航录包可选用 `tgs_mapping_online_bag.yaml` 的 0.26 m）。四足配置默认开启 `filter_stationary_posture_ends`，自动裁剪建图轨迹首尾“原地起身/趴下”（水平位移极小但垂直变化 8–45 cm 且实测为平地）的静止姿态过渡帧，避免把机身起立高度带入地面层估高；默认保留原始关键帧语义，可通过 YAML 独立开关和调参。关键帧处理使用 `trajectory_keyframe_spacing` 和 `trajectory_smooth_window`。输入至少六行且非零三维步长的中位数小于间距的 0.42 倍时，先做 XYZ 滑动平均，再按距离抽帧。触发条件取决于位移，与时间戳采样率没有一一对应关系。若相邻原始位姿跨越配置允许的距离，或垂直跳变超过 `walk_max_source_height_step + walk_max_source_grade × 水平距离`，平均窗口不跨越该处，抽帧保留两端。开启楼梯桥接时，超过步高和坡度联合限值的跳变需通过实测踏面检查。诊断信息见 `RUN_RESULT.json` 中的 `trajectory_conditioning.protected_source_intervals` 和 `ground.recorded_walk_ground.unverified_source_jumps`。前者使用原始序号，后者使用建图阶段保留的区间序号。通过同柱层筛选、连通域清理和有界平滑减少伪层。楼梯修复要求方向一致且中间有实测支撑，密集轨迹只处理局部异常。近身重复回波按空间高度分箱保护立面。障碍边缘保留细分，所以仍可能看到小三角面。静态低障簇保护 `protect_low_clusters` 默认关闭，避免普通台阶被当成障碍。在线低障判定有单独参数。缺少支撑证据时应补采并复查地形。

## 启动规划与融合

先按 README 编译相应 ROS 工作区。两个版本分别使用独立终端。将示例路径换成地图的绝对路径。

~~~bash
# ROS 1 Noetic
source devel/setup.bash
roslaunch tgs_planner_ros tgs_planner.launch profile:=quadruped \
  surface_map_file:=/tmp/indoor_two_floor.tgs odom_topic:=/odom cloud_topic:=/points
~~~

~~~bash
# ROS 2 Humble / Jazzy
source install_ros2/setup.bash
ros2 launch tgs_planner_ros2 tgs_ros2.launch.py \
  params_file:="$PWD/ros2/tgs_planner_ros2/config/tgs_planner_ros2_quadruped.yaml" \
  surface_map_file:=/tmp/indoor_two_floor.tgs odom_topic:=/odom cloud_topic:=/points
~~~

1. 检查时间、地图、TF 与传感器外参。工程配置要求动态 TF 保持新鲜，过去 0.50 s、未来 0.20 s 为默认限值。默认机身高度 0.48 m。录包重放请隔离驱动、控制器及外部网络。
2. 在已有通行面上取点。目标 `/goal` 用地表 Z，锁定 XY、按目标高度选择同柱最近支撑层，最大高差 0.25 m。初始位姿 `/initialpose` 用机身 Z。也可在 RViz 连续两次 Publish Point，分别指定地表起点和目标。
3. 工程配置使用固定 0.30 m 半径、0.16 m 路径高度容差、0.70 m 边界影响范围和 3.0 权重。搜索上限 300000 次扩展、3500 ms，开启净空预热。边界权重只改变路线偏好，不能替代硬净空和动态避障。普通启动配置和离线查看器有各自默认值。
4. 查看 [SCAN-Planner 接入示例](../examples/local_planners/scan_planner/)。示例默认使用四足配置，只提供启动与话题映射。检查 `/tgs/body_path`、`/tgs/reference` 和 `/tgs/obstacles`。清路后确认本地规划器也已停止使用旧参考。
5. 比较版本时先冻结同一地图系下的站位，记录无法选点、失败原因、端点漂移和逐段净空。对低障另用人工标记的点或帧，不能直接将低障计数当作召回率。

## 离线核验

用真实通行面坐标替换以下两个示例点。选用工程边界代价时须显式传给命令行。打开有 `route` 和 `radius` 的 JSON 可独立校验路径。

~~~bash
python3 -m tgs_py plan /tmp/tgs_demo/stairs.tgs --start 0.6 0 0 --goal 6.8 0 1.6 \
  --radius 0.30 --tolerance 0.16 --boundary-range 0.70 --boundary-weight 3.0 > /tmp/route.json
python3 -m tgs_py verify /tmp/tgs_demo/stairs.tgs --route /tmp/route.json --radius 0.30
~~~

| 现象 | 检查方向 |
| --- | --- |
| no_free_surface | 检查目标高度、坐标系和地表覆盖 |
| insufficient_clearance | 复核真实机身半径与边界，检查点云空洞及近身立面 |
| point_search_failed | 检查连通域、断层、跨层链接及裁剪范围 |
| footprint_search_failed | 检查窄口、台阶或临边的连续支撑 |
| 有全局路线但无局部轨迹 | 检查里程计、点云时间、参考路径、局部规划器接线和自身状态 |

[通用 SLAM 接入](SLAM_GUIDE.md) · [ROS 接口](ROS_GUIDE.md) · [示例数据](../examples/real_world/)
