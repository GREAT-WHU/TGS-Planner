#!/usr/bin/env bash
# One-command ROS 1 interactive RViz demo (supports --map <file.tgs> or auto-builds synthetic stairs).
# Use Publish Point (/clicked_point) for 3D start->goal across overlapping floors, or
# 2D Pose Estimate (/initialpose) + 2D Nav Goal (/move_base_simple/goal).
set -eo pipefail
WS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source /opt/ros/noetic/setup.bash
source "${WS_DIR}/devel/setup.bash"
export PYTHONPATH="${WS_DIR}/python:${PYTHONPATH:-}"

MAP_FILE=""
HEADLESS=0
PORT="${TGS_ROS1_PORT:-11411}"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --map) MAP_FILE="$2"; shift 2 ;;
    --headless) HEADLESS=1; shift ;;
    --port) PORT="$2"; shift 2 ;;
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

export ROS_MASTER_URI="http://127.0.0.1:${PORT}"
export ROS_IP="127.0.0.1"

roscore -p "${PORT}" >/dev/null 2>&1 &
ROSCORE_PID=$!
trap 'kill ${PLANNER_PID:-} ${ROSCORE_PID:-} 2>/dev/null || true' EXIT
sleep 1.5

rosrun tgs_planner_ros tgs_global_planner_node \
  _map_file:="${MAP_FILE}" \
  _robot_radius:=0.30 \
  _prewarm_clearance:=true &
PLANNER_PID=$!
sleep 1.5

if [[ "${HEADLESS}" == "1" ]]; then
  echo "[TGS ROS 1] Headless planner running on ${ROS_MASTER_URI} with map=${MAP_FILE}. Ctrl+C to stop."
  wait "${PLANNER_PID}"
else
  rviz -d "${WS_DIR}/rviz/tgs_ros1.rviz"
fi
