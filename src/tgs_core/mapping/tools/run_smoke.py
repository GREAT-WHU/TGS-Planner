#!/usr/bin/env python3
"""Run small packaged fixtures against frozen, variant-specific source outputs.

Exact hashes test source packaging on the recorded toolchain. They are not an
independent physical accuracy or robot navigation score.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
import platform

import numpy as np

from validate_map import validate


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--variant', choices=['v4'], default='v4')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--case', action='append', default=[])
    parser.add_argument('--new-attempt', action='store_true', help='append a unique attempt directory; never delete earlier outputs')
    parser.add_argument('--strict', action='store_true', help='Require exact vertex file hashes as well')
    parser.add_argument('--reference', choices=('auto', 'x86_64', 'aarch64', 'aarch64-noble'), default='auto')
    args = parser.parse_args()
    binary, output = args.binary.resolve(), args.output.resolve()
    if args.new_attempt:
        output = output / datetime.now(timezone.utc).strftime('attempt-%Y%m%dT%H%M%S-%f')
    if output.exists():
        parser.error('Output already exists. Choose a new directory to preserve prior evidence.')
    fixtures = Path(__file__).resolve().parents[1] / 'examples/smoke'
    manifest = json.loads((fixtures / ('MANIFEST-' + args.variant + '.json')).read_text())
    arch = args.reference if args.reference != 'auto' else platform.machine().lower()
    arch = {'amd64': 'x86_64', 'arm64': 'aarch64'}.get(arch, arch)
    # Select a single frozen reference before running any fixtures. An explicit
    # --reference aarch64 always means the original Ubuntu 20.04 reference.
    if args.reference == 'auto' and arch == 'aarch64' and hasattr(platform, 'freedesktop_os_release'):
        release = platform.freedesktop_os_release()
        if release.get('ID') == 'ubuntu' and release.get('VERSION_ID') == '24.04':
            arch = 'aarch64-noble'
    if arch not in ('x86_64', 'aarch64', 'aarch64-noble'):
        parser.error('No approved reference for ' + arch)
    overrides = {}
    if arch in ('aarch64', 'aarch64-noble'):
        overrides = json.loads((fixtures / 'ARM64-v4.json').read_text())['overrides']
    if arch == 'aarch64-noble':
        noble = json.loads((fixtures / 'ARM64-Noble-v4.json').read_text())['overrides']
        for name, changes in noble.items():
            # Only previously platform-dependent files can differ.
            if not changes.keys() <= overrides[name].keys():
                raise ValueError('Invalid Ubuntu 24.04 reference')
            overrides[name].update(changes)
    with np.load(fixtures / 'vertices-v4.npz', allow_pickle=False) as archive:
        vertices = {name: archive[name] for name in archive.files}
    cases = [case for case in manifest['cases'] if not args.case or case['case'] in args.case]
    if not cases or set(args.case) - {case['case'] for case in cases}:
        parser.error('Unknown fixture name')
    env = dict(os.environ, OMP_NUM_THREADS='6', OPENBLAS_NUM_THREADS='1')
    env.pop('PYTHONPATH', None)
    # Prevent an inherited workspace library path from hiding a broken package.
    env.pop('LD_LIBRARY_PATH', None)
    dependencies = subprocess.check_output(['ldd', str(binary)], text=True, env=env)
    if 'not found' in dependencies:
        raise RuntimeError(dependencies)
    version = subprocess.check_output([str(binary), '--version'], text=True, env=env).strip()
    if '(' + args.variant + ')' not in version:
        raise ValueError('Binary variant does not match requested reference: ' + version)
    output.mkdir(parents=True)
    records = []
    for case in cases:
        inputs, dest = fixtures / case['case'], output / case['case']
        for name, expected in case['fixture_sha256'].items():
            if digest(inputs / name) != expected:
                raise ValueError('Fixture changed: ' + str(inputs / name))
        command = [str(binary), '--pcd', str(inputs / 'map.pcd'), '--trajectory', str(inputs / 'trajectory.txt'),
                   '--output', str(dest), '--threads', '6', '--resolution', '.1',
                   '--sensor-height-m', str(case['sensor_height_m'])]
        began = time.perf_counter()
        with (output / (case['case'] + '.log')).open('w') as log:
            run = subprocess.run(command, env=env, stdout=log, stderr=log)
        actual = {str(path.relative_to(dest)): digest(path) for parent in ['map', 'assets']
                  for path in (dest / parent).rglob('*') if path.is_file()}
        expected = dict(case['saved_map_sha256'])
        # Connectivity and labels must match the same baseline on both machines.
        if overrides:
            changes = overrides[case['case']]
            invariant = {'map/' + name + '.npy' for name in
                         ('triangles', 'owners', 'costs', 'cost_status', 'evidence_links')}
            if set(changes) & invariant or set(changes) - set(expected):
                raise ValueError('Invalid override in ARM reference')
            expected.update(changes)
        different = sorted(name for name in actual.keys() | expected.keys() if actual.get(name) != expected.get(name))
        passed = False
        detail = {}
        try:
            if run.returncode:
                raise ValueError('Mapper exited with status ' + str(run.returncode))
            detail = validate(dest)
            current = np.load(dest / 'map/vertices.npy', allow_pickle=False)
            baseline = vertices[case['case']]
            if current.shape != baseline.shape:
                raise ValueError('Vertex inventory differs from reference')
            delta = float(np.max(np.abs(current - baseline)))
            detail['max_vertex_error_m'] = delta
            if delta > 1e-8:
                raise ValueError('Geometry exceeds the 1e-8 m absolute tolerance')
            passed = not different or (not args.strict and different == ['map/vertices.npy'])
        except (ValueError, OSError, EOFError) as exc:
            detail['error'] = str(exc)
        row = {'case': case['case'], 'returncode': run.returncode, 'complete_process_seconds': time.perf_counter() - began,
               'saved_arrays_and_assets_exact': not different and run.returncode == 0,
               'different_files': different, 'passed': passed, 'checks': detail}
        records.append(row)
        (output / 'RESULT.json').write_text(json.dumps({
            'variant': args.variant, 'binary_version': version, 'binary_sha256': digest(binary),
            'reference_arch': arch.split('-')[0], 'reference_profile': arch,
            'strict': args.strict, 'reference': manifest.get('reference', {}), 'records': records, 'ldd': dependencies.splitlines(),
            'scope': 'source output parity; not physical map quality or navigation acceptance'
        }, indent=2) + '\n')
        print(json.dumps(row), flush=True)
        if not passed:
            raise RuntimeError('Source parity failed; inspect retained output. Cross-toolchain differences require a numerical audit.')


if __name__ == '__main__':
    main()
