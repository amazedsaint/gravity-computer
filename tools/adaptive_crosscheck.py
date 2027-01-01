"""Compare a fresh one-interval n=24 calculation to the saved 00 measurement."""
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
reference = json.loads((HERE/"results/adaptive.json").read_text())["a24"]
fresh = json.loads(Path(sys.argv[1]).read_text())["a24"]
for key in ("n","p","eps","steps","cfl","cadence","fixed"):
    assert fresh[key] == reference[key]
assert fresh["schedule"][0] == reference["schedule"][0]
print("Absolute differences at n=24, p=2500, word 00, t=1/16")
a,b = [d["rows"]["00"] for d in (reference,fresh)]
for field in ("r_max","r_min","area","in_max","out_max"):
    x,y = [r["samples"][1]["surface"][field] for r in (a,b)]
    print(field,abs(x-y))
    assert abs(x-y) < 1e-7
for side in ("left","right"):
    x,y = [r["rays"]["0.0625"][side]["min_radius"] for r in (a,b)]
    print(side,abs(x-y))
    assert abs(x-y) < 1e-9
