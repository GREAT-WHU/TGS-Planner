"""Build a real synthetic obstacle map. Verify references, then inject corruptions."""
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "tools"))
from validate_map import validate

fixture = root / "examples/smoke/control_box"
with tempfile.TemporaryDirectory(prefix="tgs-contract-") as tmp:
    dest = Path(tmp) / "case"
    subprocess.run([sys.argv[1], "--pcd", str(fixture / "map.pcd"),
                    "--trajectory", str(fixture / "trajectory.txt"), "--resolution", "0.1",
                    "--sensor-height-m", "0.75", "--threads", "2", "--output", str(dest)],
                   check=True, stdout=subprocess.DEVNULL)
    result = validate(dest)
    if not 0 < result["blocked_faces"] < result["faces"]:
        raise AssertionError("Expected both blocked and traversable faces")
    for name, invalid in [("triangles", result["vertices"]), ("owners", result["cells"]),
                          ("cost_status", 9), ("domain_owners", result["cells"]),
                          ("evidence_links", result["cells"]), ("vertices", np.nan)]:
        path = dest / "map" / (name + ".npy")
        original = path.read_bytes()
        values = np.load(path, allow_pickle=False)
        values.flat[0] = invalid
        np.save(path, values)
        try:
            validate(dest)
        except ValueError as exc:
            if name not in str(exc):
                raise
        else:
            raise AssertionError("Accepted corrupted " + name)
        finally:
            path.write_bytes(original)
    if validate(dest / "map") != result:
        raise AssertionError("Restored data did not validate")
    print("Native map reference and label checks passed")
