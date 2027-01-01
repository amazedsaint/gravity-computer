"""Read the checkpoint crops. Output one JSON object of measured diagnostics."""
import json
import sys
from pathlib import Path

import numpy as np
from mots import search
from rays import track


def analyze(path):
    data = json.loads((path/"run.json").read_text())
    h = 1/data["n"]
    cadence = data.setdefault("cadence",16)
    for row, record in data["rows"].items():
        states, times = [], []
        for j, sample in enumerate(record["samples"]):
            t = sample["t"]
            assert t == j/cadence
            state = np.load(path/f"{row}-{j}.npy",mmap_mode="r")
            assert state.shape == (20,)+(7*data["n"]//4,)*3
            sample["surface"] = search(state,h)
            if (data["p"]==2500 and path.name.startswith("a") and row=="00"
                    and t in (0,.0625,.25)):
                sample["controls"] = [search(state,h,seed,degree)
                                      for seed,degree in ((.38,8),(.52,8),(.45,12))]
            states.append(state[:10])
            times.append(t)
        record["rays"] = {}
        prefixes = {1, cadence//16, cadence//4, len(states)-1}
        if path.name == "a32" and row == "00":
            prefixes.update(range(1,len(states)))
        for j in sorted(prefixes):
            if 0 < j < len(states):
                try:
                    bundle = track(states[:j+1],h,times[:j+1])
                except ArithmeticError as exc:
                    bundle = dict(reason=str(exc))
                record["rays"][str(times[j])] = bundle
    return data


if __name__ == "__main__":
    runs = {}
    for arg in sys.argv[1:]:
        path = Path(arg)
        if path.name in runs:
            raise ValueError("duplicate run name")
        print(path.name,file=sys.stderr,flush=True)
        runs[path.name] = analyze(path)
    print(json.dumps(runs,allow_nan=False,sort_keys=True,indent=1))
