#!/usr/bin/env bash
# Build a compact .tgs bounded multi-level surface map using TGS-Planner's C++17 mapper.
# Usage:
#   ./build_tgs_map.sh --pcd map.pcd --trajectory trajectory.txt --output map.tgs \
#       [--obstacles static.pcd] [--ground ground.pcd] [--sensor-height 0.48] [--threads 6]
set -euo pipefail

WS_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
MAPPER_BIN="${WS_ROOT}/build_mapper/tgs_build"
PACK_BIN="${WS_ROOT}/devel/lib/tgs_core/tgs_pack_map"
if [[ ! -x "${PACK_BIN}" ]]; then
  PACK_BIN="${WS_ROOT}/build_core/tgs_pack_map"
fi

PCD=""
TRAJ=""
OUT_TGS=""
OBS=""
GND=""
SENSOR_H="0.48"
RES="0.10"
THREADS="6"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --pcd) PCD="$2"; shift 2 ;;
    --trajectory) TRAJ="$2"; shift 2 ;;
    --output) OUT_TGS="$2"; shift 2 ;;
    --obstacles) OBS="$2"; shift 2 ;;
    --ground) GND="$2"; shift 2 ;;
    --sensor-height) SENSOR_H="$2"; shift 2 ;;
    --resolution) RES="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    *) echo "Unknown arg: $1" >&2; exit 1 ;;
  esac
done

if [[ -z "${PCD}" || -z "${TRAJ}" || -z "${OUT_TGS}" ]]; then
  echo "Usage: $0 --pcd <map.pcd> --trajectory <trajectory.txt> --output <out.tgs> [--obstacles <static.pcd>] [--ground <ground.pcd>] [--sensor-height 0.48]" >&2
  exit 1
fi

TMP_DIR="$(mktemp -d /tmp/tgs_map_build_XXXXXX)"
trap 'rm -rf "${TMP_DIR}"' EXIT
OUT_DIR="${TMP_DIR}/tgs_out"

ARGS=(--pcd "${PCD}" --trajectory "${TRAJ}" --output "${OUT_DIR}" --threads "${THREADS}" --resolution "${RES}" --sensor-height-m "${SENSOR_H}")
[[ -n "${OBS}" ]] && ARGS+=(--obstacles "${OBS}")
[[ -n "${GND}" ]] && ARGS+=(--ground "${GND}")

echo "[TGS] Running multi-level surface mapper..."
"${MAPPER_BIN}" "${ARGS[@]}"
echo "[TGS] Packing compact .tgs surface map -> ${OUT_TGS}"
"${PACK_BIN}" "${OUT_DIR}" "${OUT_TGS}" map
ls -lh "${OUT_TGS}"
