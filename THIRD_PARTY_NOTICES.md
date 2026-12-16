# External dependencies and attribution

The [BSD-3-Clause license](LICENSE) applies to the TGS-Planner code. Dependencies
remain under their respective upstream terms. This source distribution does
not include a local planner, a SLAM engine, a sensor driver or vendored geometry
library sources.

## Geometry used by the mapper

| Library | Use | Upstream license |
| --- | --- | --- |
| [GEOS 3.13.1](https://libgeos.org/) | Polygon operations and intersections | [LGPL 2.1 or later](https://github.com/libgeos/geos/blob/3.13.1/COPYING) |
| [Eigen 3.3.7](https://gitlab.com/libeigen/eigen/-/tree/3.3.7) | ARM64 mapper plane fitting | [MPL 2.0 and per-file notices](https://eigen.tuxfamily.org/index.php?title=Main_Page#License) |
| [Qhull 2019.1](https://github.com/qhull/qhull/tree/2019.1) | Reentrant hull and Delaunay routines | [Qhull license](https://github.com/qhull/qhull/blob/2019.1/COPYING.txt) |

[`setup_mapper_deps.sh`](tools/setup_mapper_deps.sh) retrieves pinned archives
on request, verifies their SHA-256 hashes and installs shared libraries and
ARM64 mapper headers outside this source tree by default. It saves notices under
`share/licenses/tgs-deps` in the installation prefix. Anyone redistributing
libraries or binaries must review the corresponding license and source
requirements. See the [mapper notes](src/tgs_core/mapping/THIRD_PARTY_NOTICES.md).

## Other dependencies and examples

The build uses externally installed Eigen, PCL, OpenSSL, JsonCpp, libzip, zlib
and the compiler's OpenMP runtime. The Python and middleware interfaces use
packages such as NumPy, SciPy and ROS. Consult the packages installed on the
target system for their applicable licenses.

The [odometry example](examples/slam/run_kiss_icp_to_tgs.py) calls an external
[KISS-ICP](https://github.com/PRBonn/kiss-icp) installation. The
[ROS 1 launch example](examples/local_planners/scan_planner/) connects to an
external [SCAN-Planner](https://github.com/wuyi2121/SCAN-Planner) workspace.
Install those projects and any optional sensor drivers from their own sources.
Their implementations are outside this release.
