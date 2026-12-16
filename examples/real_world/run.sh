#!/usr/bin/env bash
# Rebuild real survey maps and verify example routes without a ROS installation.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export PYTHONPATH="$root/python${PYTHONPATH:+:$PYTHONPATH}"
usage="Usage: bash examples/real_world/run.sh [stairs_and_ramp|long_slope|all]"
scene="${1:-all}"
if (( $# > 1 )); then echo "$usage" >&2; exit 2; fi
case "$scene" in
  stairs_and_ramp|long_slope|all) ;;
  -h|--help) echo "$usage"; exit 0 ;;
  *) echo "$usage" >&2; exit 2 ;;
esac

if [[ ! -x "${TGS_BUILD_BIN:-}" && ! -x "$root/build_mapper/tgs_build" && ! -x "$root/build/tgs_build" ]]; then
  echo "Build the mapper and core first. From the repository root, run bash tools/build_core.sh" >&2
  exit 1
fi
output="$(mktemp -d "${TMPDIR:-/tmp}/tgs-outdoor.XXXXXXXX")"
echo "Outputs in $output"

run_scene() {
  local name="$1" resolution="$2" height="$3"
  shift 3
  local src="$here/$name" dst="$output/$name"
  mkdir -p "$dst"
  echo "[$name] Building $dst/site.tgs"
  if ! python3 -m tgs_py build --pcd "$src.pcd" --trajectory "${src}_trajectory.txt" \
      --sensor-height "$height" --resolution "$resolution" --out "$dst/site.tgs" \
      >"$dst/build.json" 2>"$dst/build.log"; then
    tail -n 20 "$dst/build.log" >&2
    exit 1
  fi
  python3 -m tgs_py audit "$dst/site.tgs" --trajectory "${src}_trajectory.txt" \
    --sensor-height "$height" >"$dst/audit.json"
  echo "[$name] Planning and verifying $dst/route.json"
  python3 -m tgs_py plan "$dst/site.tgs" --radius 0.30 "$@" >"$dst/route.json"
  python3 -m tgs_py verify "$dst/site.tgs" --route "$dst/route.json" | tee "$dst/verify.json"
}

# The surveys loop back near their starts. Use ground contacts on different levels.
if [[ "$scene" == all || "$scene" == stairs_and_ramp ]]; then
  run_scene stairs_and_ramp 0.07 0.396 --start 2.15 4.31 -0.36 --goal 7.07 9.36 3.07
fi
if [[ "$scene" == all || "$scene" == long_slope ]]; then
  run_scene long_slope 0.10 0.407 --start 0.04 0.02 -0.37 --goal 29.15 9.19 -3.49
fi
