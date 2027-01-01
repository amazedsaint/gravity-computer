"""Run Lean and audit the dependency report for each named theorem in formal/."""

from collections import Counter
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = re.compile(r"\b(?:sorry|sorryAx|admit|axiom|native_decide)\b")
THEOREM = re.compile(r"^\s*(?:theorem|lemma)\s+([^\s(:{]+)", re.M)
REPORT = re.compile(
    r"^'([^']+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])$",
    re.M,
)


def audit(path, source, output):
    names = Counter(f"{path.stem}.{name}" for name in THEOREM.findall(source))
    if not names:
        raise SystemExit(f"{path}: expected a theorem")
    if blocked := FORBIDDEN.search(source):
        raise SystemExit(f"{path}: disallowed token {blocked[0]}")
    if "sorryAx" in output or "declaration uses" in output:
        raise SystemExit(f"{path}: possible unfinished proof")
    reports = REPORT.findall(output)
    seen = Counter(name for name, _ in reports)
    if names != seen:
        raise SystemExit(f"{path}: missing reports {names - seen}, unexpected {seen - names}")
    for name, dependencies in reports:
        extra = {x.strip() for x in dependencies.split(",") if x.strip()} - ALLOWED
        if extra:
            raise SystemExit(f"{name}: unapproved axioms {sorted(extra)}")
    return len(reports)


def main():
    paths = sorted((ROOT / "formal").glob("*.lean"))
    if not paths:
        raise SystemExit("No Lean proofs found.")
    version = subprocess.check_output(["lean", "--version"], cwd=ROOT, text=True)
    print(version, end="", flush=True)
    expected = (ROOT / "lean-toolchain").read_text().strip().split(":v")[-1]
    if f"(version {expected}," not in version:
        raise SystemExit(f"Expected Lean {expected}. Check lean-toolchain.")
    total = 0
    for path in paths:
        run = subprocess.run(
            ["lean", "-j", "2", str(path.relative_to(ROOT))],
            cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        print(run.stdout, end="", flush=True)
        run.check_returncode()
        total += audit(path, path.read_text(encoding="utf-8"), run.stdout)
    print(f"Verified {total} theorem reports across {len(paths)} Lean files.")


if __name__ == "__main__":
    main()
