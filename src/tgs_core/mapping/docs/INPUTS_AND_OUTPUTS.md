# Input and output contract

## Required input

All coordinates are metres in one already aligned, Z-up coordinate frame.
The mapper does not run SLAM, transform frames, synchronize sensors or convert units.

- `--pcd PATH`: one complete PCD with finite x/y/z measurements. The reader
  supports ASCII, binary and binary-compressed PCD. No companion cloud is loaded
  implicitly. Preserve point order for strict reproduction.
- `--trajectory PATH`: a text file with exactly eight finite numbers per
  non-comment row: `id_or_time x y z q0 q1 q2 q3`. The current mapper uses sensor
  position XYZ; the remaining four fields are parsed but not used as orientation.
  Keep original acquisition order. The first field can be a keyframe ordinal;
  do not call it seconds unless it contains real timestamps. `#` comments are
  allowed. The reader requires at least three rows and at least 0.05 m spatial span.
- `--output PATH`: a new directory. Existing paths are rejected to preserve evidence.

The PCD should retain useful ground and obstacle returns. The mapper does not
perform dynamic-object removal. Record whether upstream SLAM/filtering removed
dynamic returns, and keep filtered/RAW/reference clouds as distinct input branches.

## Parameters and height convention

- `--threads N`: integer 1–64; default 6. Build job count is independent.
- `--resolution M`: positive internal spatial sampling size; default 0.1 m.
  It changes geometry and quality as well as runtime. It is not only a display
  triangle-size setting. Keep it fixed for reference comparisons.
- `--sensor-height-m M`: positive sensor-to-ground initialization/fallback.
  Estimate it from actual nearby ground in the input sensor frame. It is not
  an observed ground truth value at every trajectory sample and must not be
  copied uncritically between datasets. Input sensor XYZ must not have already
  had this height subtracted.

The compatibility `--ground` and `--obstacles` inputs may be explicitly supplied
for historical workflows. They are not required for the normal single-PCD mode.
They must not be silently added to a run advertised as using one PCD.

## Native saved map

`RUN_RESULT.json` records parameters, input/read counts, stage timings, output
counts and pending acceptance status. Keep it with the map. Passing a software
test must not change `accepted_map=false` into a physical acceptance claim.

The authoritative `map/` directory contains little-endian NPY arrays, including:

- `vertices.npy`, `triangles.npy`: indexed surface geometry in metric XYZ.
- `costs.npy`, `cost_status.npy`: per-face binary admission labels and status;
  Free is `0/0`, Blocked is `255/1`. Consumers must handle any other status
  conservatively rather than treating it as free.
- `owners.npy`, `cost_reference_cells.npy`: surface-cell identities for faces.
- `evidence_cells.npy`, `evidence_vertices.npy`: source cells and their original corners.
- `evidence_links.npy`: explicit legal surface contacts, including step contacts.
- `cell_reference_planes.npy`, `cell_support_area.npy`: local height models and
  finite source support area.
- `domain_owners.npy`, `domain_triangles.npy` and optional label/source arrays:
  finite domains, subdivisions and provenance. Preserve them during editing.
- `ground_path.npy`, `full_authority_path.npy`: algorithm ground/authority
  references. Neither is automatically the original recorded sensor trajectory.

Array details are implementation contracts. Consult the packaged map validator
before writing a converter; do not infer cell identity from XY alone in a
multi-level map. The same XY can contain different layers and owners.

`assets/` contains expanded display buffers. These are caches derived from the
native labels and geometry, not a separate traversability authority. Cyan/yellow
color choices change rendering, not binary map admission.

## Validation and planning

Run `python3 tools/validate_map.py /path/to/output` from the mapper directory
to check the native arrays, indices, labels and cell references. Keep any
manually edited revisions separate from automatic mapping results.

A map can contain multiple finite surface domains at the same XY. Planning
must check the robot footprint, clearance and support along the 3D path.
Connectivity alone cannot establish that a robot can execute the path.
