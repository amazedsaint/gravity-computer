"""Check the real-valued optical proof against the pinned Mathlib package."""
import argparse
from pathlib import Path
import subprocess
from check_proofs import ROOT, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true",
                        help="use Lake and the Mathlib binary cache to install dependencies")
    args = parser.parse_args()
    work = ROOT / "formal" / "analysis"
    path = work / "Optical.lean"
    source = path.read_text()
    modules = [line.split()[1] for line in source.splitlines() if line.startswith("import ")]
    toolchain = (work / "lean-toolchain").read_text().strip()
    if toolchain != (ROOT / "lean-toolchain").read_text().strip():
        raise SystemExit("Toolchain mismatch")
    if args.fetch:
        # Request the transitive closure of the proof's imports only.
        subprocess.run(["lake", "exe", "cache", "get", *modules], cwd=work, check=True)
    if not (work / ".lake/packages/mathlib").exists():
        raise SystemExit("Install the analysis dependencies with --fetch first.")
    version = subprocess.check_output(["lake", "env", "lean", "--version"], cwd=work, text=True)
    print(version, end="")
    if "(version " + toolchain.split(":v")[-1] + "," not in version:
        raise SystemExit("Wrong Lean compiler")
    proof = subprocess.run(["lake", "env", "lean", "-j", "2", path.name], cwd=work,
                           text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proof.stdout, end="")
    proof.check_returncode()
    count = audit(path, source, proof.stdout)
    print("Verified", count, "real analysis theorem reports in Optical.lean.")


if __name__ == "__main__":
    main()
