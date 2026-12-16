#!/usr/bin/env bash
# Opt-in external dependencies. No sources or binaries are installed into Git.
set -euo pipefail
prefix="${TGS_DEPS_PREFIX:-$HOME/.local/tgs-deps/geos-3.13.1-qhull-2019.1}"
jobs="${JOBS:-3}"
mkdir -p "$prefix"
prefix="$(cd "$prefix" && pwd -P)"
geometry_ready() {
  [[ -f "$prefix/.tgs-deps-v1" && -f "$prefix/lib/libqhull_r.so" && -f "$prefix/lib/libgeos.so" ]]
}
need_eigen=0
case "$(uname -m)" in
  aarch64|arm64) [[ -f "$prefix/include/eigen-3.3.7/Eigen/Core" ]] || need_eigen=1 ;;
esac
if geometry_ready && (( ! need_eigen )); then
  echo "Using dependencies in $prefix"
  exit 0
fi
if [[ -n "${TGS_DOWNLOADS:-}" ]]; then TGS_DOWNLOADS="$(cd "$TGS_DOWNLOADS" && pwd -P)"; fi
stage="$(mktemp -d)"
trap 'rm -rf -- "$stage"' EXIT
cd "$stage"
fetch() {
  local name="$1" url="$2" expected="$3"
  if [[ -n "${TGS_DOWNLOADS:-}" ]]; then
    cp -- "$TGS_DOWNLOADS/$name" "$name"
  else
    curl --fail --location --retry 3 --output "$name" "$url"
  fi
  printf '%s  %s\n' "$expected" "$name" | sha256sum -c -
}
if (( need_eigen )); then
  # Extract headers privately. Never replace Ubuntu's system Eigen package.
  package=libeigen3-dev_3.3.7-2_all.deb
  fetch "$package" "https://archive.ubuntu.com/ubuntu/pool/universe/e/eigen3/$package" \
    7217bd0695d7c68ffbbe8e44ba9d35412664544c9147502531f2b7425d81f29e
  dpkg-deb -x "$package" eigen
  mkdir -p "$prefix/include/eigen-3.3.7" "$prefix/share/licenses/tgs-deps"
  cp eigen/usr/share/doc/libeigen3-dev/copyright "$prefix/share/licenses/tgs-deps/Eigen.txt"
  cp -R eigen/usr/include/eigen3/Eigen "$prefix/include/eigen-3.3.7/"
  echo "Installed Eigen 3.3.7 headers for the ARM64 mapper"
fi
if geometry_ready; then
  echo "Using geometry libraries in $prefix"
  exit 0
fi
fetch geos-3.13.1.tar.bz2 https://download.osgeo.org/geos/geos-3.13.1.tar.bz2 \
  df2c50503295f325e7c8d7b783aca8ba4773919cde984193850cf9e361dfd28c
fetch qhull-2019.1.tar.gz https://codeload.github.com/qhull/qhull/tar.gz/refs/tags/2019.1 \
  cf7235b76244595a86b9407b906e3259502b744528318f2178155e5899d6cf9f
tar -xjf geos-3.13.1.tar.bz2
tar -xzf qhull-2019.1.tar.gz
cmake -S geos-3.13.1 -B build -DCMAKE_INSTALL_PREFIX="$prefix" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_LIBDIR=lib -DBUILD_SHARED_LIBS=ON \
  -DBUILD_TESTING=OFF -DBUILD_DOCUMENTATION=OFF -DBUILD_GEOSOP=OFF
cmake --build build --parallel "$jobs"
cmake --install build
mkdir -p "$prefix/include/libqhull_r" "$prefix/lib" "$prefix/share/licenses/tgs-deps"
cp geos-3.13.1/COPYING "$prefix/share/licenses/tgs-deps/GEOS.txt"
cp qhull-2019.1/COPYING.txt "$prefix/share/licenses/tgs-deps/Qhull.txt"
cd qhull-2019.1/src
"${CC:-cc}" -O3 -ffp-contract=off -fPIC -shared -I. libqhull_r/*.c -lm -o "$prefix/lib/libqhull_r.so"
cp libqhull_r/*.h "$prefix/include/libqhull_r/"
touch "$prefix/.tgs-deps-v1"
echo "Installed external mapper dependencies in $prefix"
