#!/usr/bin/env bash
# One-command ROS 2 Humble interactive RViz2 demo (auto-builds synthetic stairs if --map omitted).
# Use Publish Point (/clicked_point) for 3D start->goal across overlapping floors, or
# 2D Pose Estimate (/initialpose) + 2D Goal Pose (/goal_pose).
set -eo pipefail
WS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${WS_DIR}/install_ros2/setup.bash"
export PYTHONPATH="${WS_DIR}/python:${PYTHONPATH:-}"
export ROS_DOMAIN_ID="${ROS_DOMAIN_ID:-163}"

MAP_FILE=""
USE_RVIZ="true"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --map) MAP_FILE="$2"; shift 2 ;;
    --headless) USE_RVIZ="false"; shift ;;
    *) echo "Unknown arg: $1"; exit 1 ;;
  esac
done

if [[ -z "${MAP_FILE}" ]]; then
  DEMO_DIR="/tmp/tgs_synthetic_demo"
  MAP_FILE="${DEMO_DIR}/stairs.tgs"
  if [[ ! -f "${MAP_FILE}" ]]; then
    python3 "${WS_DIR}/examples/synthetic_stairs/generate_stairs.py" --out "${DEMO_DIR}"
    python3 -m tgs_py build --pcd "${DEMO_DIR}/map.pcd" --trajectory "${DEMO_DIR}/trajectory.txt" \
      --sensor-height 0.50 --out "${MAP_FILE}"
  fi
fi

exec ros2 launch tgs_planner_ros2 tgs_ros2.launch.py \
  surface_map_file:="${MAP_FILE}" \
  enable_fusion:=false \
  use_rviz:="${USE_RVIZ}" \
  rviz_config:="${WS_DIR}/rviz/tgs_ros2.rviz"
