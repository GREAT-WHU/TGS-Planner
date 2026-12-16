# Mapper dependencies

The TGS mapper code uses the [BSD-3-Clause license](LICENSE).
It links to external GEOS 3.13.1 (LGPL 2.1 or later) and reentrant Qhull
2019.1 (Qhull license). The mapper uses Eigen for normal estimation.
The [repository notices](../../../THIRD_PARTY_NOTICES.md) link to both upstream
licenses and describe the external installation. The
[setup script](../../../tools/setup_mapper_deps.sh) keeps the upstream license
texts alongside the installed dependencies.
