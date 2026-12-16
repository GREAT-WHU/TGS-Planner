#!/usr/bin/env bash
# Standalone zero-ROS C++17 build for TGS-Planner (tgs_build + libtgs_nav_core.so + unit tests).
set -eo pipefail
WS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
JOBS="${JOBS:-3}"

if [[ "${TGS_BUILD_MAPPER:-1}" == "1" ]]; then
  JOBS="${JOBS}" bash "${WS_DIR}/tools/build_mapper.sh"
fi

echo "[2/2] Building zero-ROS C++17 core (tgs_nav_core + CLIs + tests)..."
cmake -S "${WS_DIR}/src/tgs_core" -B "${WS_DIR}/build_core" -DCMAKE_BUILD_TYPE=Release
cmake --build "${WS_DIR}/build_core" --parallel "${JOBS}"

echo "[Test] Running C++17 unit tests..."
(
  cd "${WS_DIR}/build_core"
  tests="$(ctest -N)"
  if ! grep -Eq 'Test #[0-9]+: tgs_core_unit_tests$' <<<"$tests"; then
    echo "Missing tgs_core_unit_tests in the standalone build" >&2
    exit 1
  fi
  ctest --output-on-failure
)

echo "Standalone build complete."
if [[ "${TGS_BUILD_MAPPER:-1}" == "1" ]]; then echo "  Mapper binary : ${WS_DIR}/build_mapper/tgs_build"; fi
echo "  Core library  : ${WS_DIR}/build_core/libtgs_nav_core.so"
