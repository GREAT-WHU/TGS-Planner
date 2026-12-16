#!/usr/bin/env bash
# Offline validation. Positional arguments are ordered segments of one bag recording.
set -eo pipefail
WS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source /opt/ros/noetic/setup.bash
source "${WS_DIR}/devel/setup.bash"
export PYTHONPATH="${WS_DIR}/python:${PYTHONPATH:-}"
BENCH="${WS_DIR}/devel/lib/tgs_planner_ros/tgs_bag_bench"
TESTS="${WS_DIR}/devel/lib/tgs_core/tgs_core_tests"

bags=("$@")
if [[ -n "${TGS_BAG_TEST_FILE:-}" ]]; then
  if (( $# )); then echo "Choose positional bags or TGS_BAG_TEST_FILE" >&2; exit 2; fi
  bags=("$TGS_BAG_TEST_FILE")
fi
map="${TGS_BAG_TEST_MAP:-}"
if [[ -n "$map" || "${#bags[@]}" -gt 0 || -n "${TGS_BAG_EXPECT_FRAMES:-}" ]]; then
  if [[ ! -s "$map" || "${#bags[@]}" -eq 0 ]]; then
    echo "Replay needs a readable TGS_BAG_TEST_MAP and at least one bag" >&2
    exit 2
  fi
  for bag in "${bags[@]}"; do
    if [[ ! -s "$bag" ]]; then echo "Missing recording: $bag" >&2; exit 2; fi
  done
fi

echo "[Mapper] Running all packaged tests"
bash "$WS_DIR/tools/build_mapper.sh" --test-only
echo "================================================================"
echo "[Stage 0] Zero-ROS C++17 unit & synthetic verification"
echo "================================================================"
"${TESTS}"

echo ""
echo "================================================================"
echo "[Stage 1] End-to-End Synthetic Stairs Pipeline (tgs_build + tgs_py)"
echo "================================================================"
TMP_E2E="$(mktemp -d)"
trap 'rm -rf -- "$TMP_E2E"' EXIT
python3 "${WS_DIR}/examples/synthetic_stairs/generate_stairs.py" --out "${TMP_E2E}"
python3 -m tgs_py build --pcd "${TMP_E2E}/map.pcd" --trajectory "${TMP_E2E}/trajectory.txt" \
  --sensor-height auto --out "${TMP_E2E}/stairs.tgs"
python3 -m tgs_py inspect "${TMP_E2E}/stairs.tgs"
python3 -m tgs_py plan "${TMP_E2E}/stairs.tgs" --start 0.6 0.0 0.0 --goal 6.8 0.0 1.6 --radius 0.30 > "${TMP_E2E}/route.json"
python3 -m tgs_py verify "${TMP_E2E}/stairs.tgs" --route "${TMP_E2E}/route.json"
python3 -m tgs_py audit "${TMP_E2E}/stairs.tgs" --trajectory "${TMP_E2E}/trajectory.txt" --sensor-height 0.48 --radius 0.30 --check-route

if (( ${#bags[@]} == 0 )); then
  echo "[PASS] Packaged tests and synthetic pipeline"
  echo "[SKIPPED] Real recording. No map or bags supplied."
  exit 0
fi

args=(--map "$map" --mode "${TGS_BAG_MODE:-pointcloud}")
for bag in "${bags[@]}"; do args+=(--bag "$bag"); done
for var in CLOUD_TOPIC BODY_POSE_TOPIC SENSOR_POSE_TOPIC PATH_TOPIC LIVOX_TOPIC TAU_OBS MAX_FRAMES EXPECT_FRAMES; do
  key="TGS_BAG_$var"
  option="${var,,}"
  if [[ -n "${!key:-}" ]]; then args+=("--${option//_/-}" "${!key}"); fi
done
if [[ "${TGS_BAG_REQUIRE_LABELS:-0}" == 1 ]]; then args+=(--require-labels); fi
if [[ "${TGS_BAG_DUMP_DISAGREEMENTS:-0}" == 1 ]]; then args+=(--dump-disagreements); fi
echo "[Stage 2] Processing ${#bags[@]} segment(s) in order"
"$BENCH" "${args[@]}"
echo "[PASS] Packaged tests and replay coverage. Label comparisons are reported separately."
