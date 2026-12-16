#!/usr/bin/env bash
# One-command build for ROS 2 Humble or Jazzy (colcon: tgs_core + tgs_planner_ros2).
set -eo pipefail
WS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
JOBS="${JOBS:-3}"

# colcon can be on PATH even when the ROS environment has not been sourced.
if [[ -z "${ROS_VERSION:-}" ]]; then
  if [[ -f /opt/ros/jazzy/setup.bash ]]; then
    source /opt/ros/jazzy/setup.bash
  elif [[ -f /opt/ros/humble/setup.bash ]]; then
    source /opt/ros/humble/setup.bash
  elif [[ -d "${HOME}/.local/share/tgs-open-0.3.0/humble/bin" ]]; then
    export CONDA_PREFIX="${HOME}/.local/share/tgs-open-0.3.0/humble"
    export PATH="${CONDA_PREFIX}/bin:${PATH}"
    export ROS_VERSION=2
    export ROS_DISTRO=humble
    export AMENT_PREFIX_PATH="${CONDA_PREFIX}"
    export CMAKE_PREFIX_PATH="${CONDA_PREFIX}"
  fi
fi

if [[ "${ROS_VERSION:-}" != 2 ]] || ! command -v colcon >/dev/null 2>&1; then
  echo "Source ROS 2 and install colcon before building. See README.md (Quick Start)." >&2
  exit 1
fi

if [[ -z "${CONDA_PREFIX:-}" ]]; then
  export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:+${PKG_CONFIG_PATH}:}/usr/lib/x86_64-linux-gnu/pkgconfig:/usr/lib/aarch64-linux-gnu/pkgconfig"
fi

if [[ "${TGS_BUILD_MAPPER:-1}" == "1" ]]; then
  JOBS="${JOBS}" bash "${WS_DIR}/tools/build_mapper.sh"
fi

echo "[2/2] Building ROS 2 workspace (tgs_core + tgs_planner_ros2)..."
cd "${WS_DIR}"
colcon build \
  --base-paths src/tgs_core ros2/tgs_planner_ros2 \
  --build-base build_ros2 \
  --install-base install_ros2 \
  --parallel-workers "${JOBS}" \
  --cmake-args -DCMAKE_BUILD_TYPE=Release

echo "Build complete. Source with: source ${WS_DIR}/install_ros2/setup.bash"
