"""Guard current CLI identity and non-destructive input/output failures."""
from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
def run(*args):
    return subprocess.run([binary, *map(str, args)], capture_output=True, text=True)

assert run('--help').returncode == 0
version = run('--version')
assert version.returncode == 0 and version.stdout.strip() == f'TGS-Planner {sys.argv[2]} (v4)'
assert run('--unsupported', '1').returncode != 0
assert run('--threads', '0', '--pcd', 'missing', '--trajectory', 'missing', '--output', 'missing').returncode != 0
with tempfile.TemporaryDirectory(prefix='tgs-cli-') as temp:
    output = Path(temp) / 'existing'
    output.mkdir()
    marker = output / 'original.txt'
    marker.write_text('keep this map')
    failed = run('--pcd', 'missing', '--trajectory', 'missing', '--output', output)
    assert failed.returncode != 0 and 'existing output' in failed.stderr
    assert marker.read_text() == 'keep this map'
print('Current CLI and original-output protection passed')
