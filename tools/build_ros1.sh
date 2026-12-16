#!/usr/bin/env bash
# One-command build for ROS 1 Noetic (Jetson Orin Nano ARM64 or Ubuntu 20.04 / WSL x86_64).
# Builds only TGS-Planner packages: tgs_build (v4 mapper), tgs_core, and tgs_planner_ros.
set -eo pipefail
WS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
JOBS="${JOBS:-3}"

if [[ "${TGS_BUILD_MAPPER:-1}" == "1" ]]; then
  JOBS="${JOBS}" bash "${WS_DIR}/tools/build_mapper.sh"
fi

# Remove stale broken src/CMakeLists.txt symlink if copied across OSes
if [[ -L "${WS_DIR}/src/CMakeLists.txt" && ! -e "${WS_DIR}/src/CMakeLists.txt" ]]; then
  rm -f "${WS_DIR}/src/CMakeLists.txt"
fi

echo "[2/2] Building ROS 1 workspace (tgs_core + tgs_planner_ros)..."
source /opt/ros/noetic/setup.bash
cd "${WS_DIR}"
catkin_make -DCMAKE_BUILD_TYPE=Release "-j${JOBS}"

echo "Build complete. Source with: source ${WS_DIR}/devel/setup.bash"
