"""Reproduce the odd-class certificate and independent F_17 census."""

import json
from pathlib import Path
import subprocess
import sys


def run(filename):
    source = Path(__file__).with_name(filename)
    stdout = subprocess.check_output([sys.executable, str(source)], text=True)
    result = json.loads(stdout)
    assert result["ok"] is True, filename
    return result


if __name__ == "__main__":
    symbolic = run("odd_involution_symbolic.py")
    field_17 = run("odd_stabilizer.py")
    norms = run("odd_galois_family.py")
    assert field_17["raw_noncollinear"] == 2448
    assert field_17["raw_collinear"] == 0
    assert norms["first_center_triangle_norm"] == 32768
    assert norms["degeneracy_primes"] == [2]
    print(json.dumps({
        "ok": True,
        "odd_certificate": symbolic,
        "raw_f17": field_17["raw_noncollinear"],
        "first_center_triangle_norm": norms["first_center_triangle_norm"],
        "deletion_norms": [entry["nonzero_norms"] for entry in norms["deletions"]],
    }, separators=(",", ":")))
