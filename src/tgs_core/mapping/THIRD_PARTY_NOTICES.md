# Mapper dependencies

The TGS mapper code uses the [BSD-3-Clause license](LICENSE).
It links to external GEOS 3.13.1 (LGPL 2.1 or later) and reentrant Qhull
2019.1 (Qhull license). The mapper uses Eigen for normal estimation
and plane fitting. On ARM64 the setup script extracts Eigen 3.3.7 headers from
a checksum-verified Ubuntu package into the external prefix and saves its
copyright and licensing information in `share/licenses/tgs-deps/Eigen.txt`.
The [repository notices](../../../THIRD_PARTY_NOTICES.md) describe these dependencies. The
[setup script](../../../tools/setup_mapper_deps.sh) keeps the upstream license
texts alongside the installed dependencies.
