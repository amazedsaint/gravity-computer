"""Verify the pinned source files used in the comparison with OpenAI's manuscripts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import re
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fetch", action="store_true", help="verify public sources against SHA-256")
    args = ap.parse_args()
    data = json.loads((ROOT / "results/sources.json").read_text())
    commit, files = data["commit"], data["sha256"]
    if not re.fullmatch("[a-f0-9]{40}", commit) or data["repository"] != "openai/math":
        raise SystemExit("Unexpected repository or revision")
    pages = [ROOT / "README.md", ROOT / "Research.md", *sorted((ROOT / "docs").glob("*.md"))]
    links = re.compile(r"https://github.com/openai/math/blob/([0-9a-z]+)/([^#)\s]+)(?:#L(\d+)(?:-L(\d+))?)?")
    anchors = {}
    for path in pages:
        for rev, name, lo, hi in links.findall(path.read_text()):
            if rev != commit or name not in files:
                raise SystemExit(f"Untracked source in {path.name}: {rev}/{name}")
            if lo:
                bounds = int(lo), int(hi or lo)
                if not 1 <= bounds[0] <= bounds[1]:
                    raise SystemExit(f"Invalid lines in {path.name}")
                anchors.setdefault(name, set()).add(bounds)
    if not anchors:
        raise SystemExit("No primary source links found")
    print("Source revision", commit, "line ranges", sum(map(len,anchors.values())))
    if args.fetch:
        def verify(item):
            name, expected = item
            url = "https://raw.githubusercontent.com/openai/math/" + commit + "/" + name
            with urlopen(url, timeout=90) as reply:
                body = reply.read()
            if sha256(body).hexdigest() != expected:
                raise SystemExit(f"Digest mismatch for {name}")
            n = len(body.splitlines())
            if any(hi > n for _,hi in anchors.get(name, [])):
                raise SystemExit(f"Reference past end of {name}")
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(verify,files.items()))
        print("Exact source bytes and line ranges verified for",len(files),"files.")


if __name__ == "__main__":
    main()
