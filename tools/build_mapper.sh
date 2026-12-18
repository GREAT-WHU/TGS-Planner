#!/usr/bin/env bash
# Build the independent mapper and run every packaged CTest on CMake 3.16+.
set -euo pipefail
ws="$(cd "$(dirname "$0")/.." && pwd)"
build="$ws/build_mapper"
case "${1:-}" in
  "")
    cmake -S "$ws/src/tgs_core/mapping" -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
    cmake --build "$build" --target tgs_build --parallel "${JOBS:-3}"
    ;;
  --test-only) ;;
  *) echo "Usage: bash tools/build_mapper.sh [--test-only]" >&2; exit 2 ;;
esac

# CTest 3.16 returns success for an empty test directory.
cd "$build"
tests="$(ctest -N)"
for name in bag_import mapping_guards current_cli portable_native_contract synthetic_source_parity; do
  if ! grep -Eq "Test #[0-9]+: ${name}$" <<<"$tests"; then
    echo "Missing mapper test $name. Rebuild with bash tools/build_mapper.sh." >&2
    exit 1
  fi
done
PYTHONOPTIMIZE=0 ctest --output-on-failure
