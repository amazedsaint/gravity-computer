"""Match one recorded run to the inputs of SelfCertificate.endpoints.

Usage: python3 experiments/localized/check_self_log.py < run.log
Use a log from one self_certificate.py run. A different interval can still
prove the same inequalities, but would require its own endpoint check.
"""
from fractions import Fraction
from pathlib import Path
import re
import sys


def main():
    lines = [line.split(":",1)[1] for line in sys.stdin
             if line.startswith("Directed interval for weighted sum:")]
    if len(lines)!=1:
        raise ValueError("expected a single directed interval")
    low,high = (Fraction(float.fromhex(s)) for s in lines[0].split())
    path = Path(__file__).resolve().parents[2]/"formal"/"SelfCertificate.lean"
    statement = path.read_text().split("theorem endpoints :",1)[1].split(":=",1)[0]
    endpoints = [Fraction(int(s,16),2**87)
                 for s in re.findall(r"0x[0-9a-f]+",statement)]
    if endpoints!=[low,low,high,high] or not low<high:
        raise ValueError("recorded endpoints differ from the Lean inputs")
    print("Recorded dyadic endpoints match SelfCertificate.endpoints.")


if __name__=="__main__":
    main()
