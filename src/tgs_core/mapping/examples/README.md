# Synthetic mapper checks

The nine fixtures in `smoke/` each contain a point cloud and a trajectory.
No real recording is needed. From the repository root, install the
[prerequisites](../../../../README.md#quick-start) and run

```bash
bash tools/build_mapper.sh
```

CTest runs three tests. `current_cli` checks the version and refusal to
overwrite an existing output. `portable_native_contract` builds a real
synthetic map and verifies that the standalone validator rejects corrupt
arrays. `synthetic_source_parity` runs all nine fixtures and writes results
under `build_mapper/smoke-output/`.

For a strict comparison of all 414 files and a standalone check of one map,
run these commands from the repository root.

```bash
mapper=src/tgs_core/mapping
work=$(mktemp -d)
python3 "$mapper/tools/run_smoke.py" --binary build_mapper/tgs_build \
  --variant v4 --output "$work/run" --strict
python3 "$mapper/tools/validate_map.py" "$work/run/control_clean"
```

The runner verifies the fixture hashes and chooses the CPU architecture
automatically. `MANIFEST-v4.json` holds the frozen x86_64 reference.
`ARM64-v4.json` records only the files whose hashes differ on the Jetson
with Ubuntu 20.04 and GCC 9.4. On Ubuntu 24.04 ARM64, the runner applies
[`ARM64-Noble-v4.json`](smoke/ARM64-Noble-v4.json) before starting the mapper.
The Ubuntu 24.04 profile changes seven float64 array digests for
`control_large_gap`. We verified the archived arrays against the original
ARM64 digests. The maximum absolute element difference was 7.55 × 10⁻¹⁵.
All other 407 file digests matched the original ARM64 profile. Use
`--reference aarch64` or `--reference aarch64-noble` to select a profile explicitly.

The ARM64 mapper uses Eigen 3.3.7 headers from the dependency setup.
Eigen 3.4 changed the ordering of nearly equal edge candidates in
`control_discontinuous_trace`, which changed two triangles and two link types.
All profiles require identical triangles, owners, costs, cost status and
evidence links. Every run checks the native array structure and compares
vertices to the same frozen x86_64 coordinates in `vertices-v4.npz` with an
absolute tolerance of 1e-8 m. Only the vertex file may differ from the selected
hashes in normal mode. With `--strict` its SHA-256 must also match.

Keep `RESULT.json` and the individual logs when investigating differences.
Choose a fresh output path or use `--new-attempt`. These checks cover the
packaged fixtures. Physical navigation requires separate evaluation.
