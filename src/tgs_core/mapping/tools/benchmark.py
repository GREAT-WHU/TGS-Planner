#!/usr/bin/env python3
"""Measure one complete PCD-to-native-map process, including actual save/reread."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import time


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--binary', type=Path, required=True)
    p.add_argument('--pcd', type=Path, required=True)
    p.add_argument('--trajectory', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--sensor-height-m', type=float, required=True)
    p.add_argument('--resolution', type=float, default=.1)
    p.add_argument('--threads', type=int, default=6)
    args = p.parse_args()
    if not Path('/usr/bin/time').is_file():
        p.error('The GNU time package is required: install it with apt-get install time.')
    output = args.output.resolve()
    if output.exists() or output.with_suffix('.benchmark.json').exists():
        p.error('Choose a new output path; earlier evidence will not be overwritten.')
    output.parent.mkdir(parents=True, exist_ok=True)
    inputs = {'pcd': str(args.pcd.resolve()), 'trajectory': str(args.trajectory.resolve())}
    hashes = {name: digest(Path(value)) for name, value in inputs.items()}
    command = [str(args.binary.resolve()), '--pcd', inputs['pcd'], '--trajectory', inputs['trajectory'],
               '--output', str(output), '--sensor-height-m', str(args.sensor_height_m),
               '--resolution', str(args.resolution), '--threads', str(args.threads)]
    env = dict(os.environ, LC_ALL='C', OMP_NUM_THREADS=str(args.threads), OPENBLAS_NUM_THREADS='1')
    env.pop('LD_LIBRARY_PATH', None)
    resources = output.with_suffix('.resources.txt')
    began = time.perf_counter()
    with output.with_suffix('.log').open('w') as log:
        run = subprocess.run(['/usr/bin/time', '-v', '-o', str(resources)] + command,
                             env=env, stdout=log, stderr=log)
    seconds = time.perf_counter() - began
    match = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', resources.read_text())
    receipt = {'command': command, 'returncode': run.returncode, 'input_sha256': hashes,
               'binary_sha256': digest(args.binary), 'platform': platform.platform(),
               'successful_complete_mapping_seconds': seconds if run.returncode == 0 else None,
               'attempt_wall_seconds': seconds, 'peak_rss_kib': int(match.group(1)) if match else None,
               'scope': 'complete mapper process: read, fit, labels, topology, mesh, save, reread, exit; input hashing and independent QA excluded',
               'physical_navigation_accepted': False}
    if run.returncode == 0:
        receipt['native'] = json.loads((output / 'RUN_RESULT.json').read_text())
        # Explicit source paths let the portable viewer show the original inputs.
        (output / 'INPUT.json').write_text(json.dumps(inputs, indent=2) + '\n')
    report = output.with_suffix('.benchmark.json')
    report.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({'report': str(report), 'returncode': run.returncode,
                      'complete_mapping_seconds': receipt['successful_complete_mapping_seconds'],
                      'peak_rss_kib': receipt['peak_rss_kib']}, indent=2))
    raise SystemExit(run.returncode)


if __name__ == '__main__':
    main()
