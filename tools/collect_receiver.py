"""Combine per-case logs to a single portable CSV without modifying the input files."""
from pathlib import Path
import sys
from receiver_audit import CASES, TIMES, WIDTHS


def collect(base,partial=False):
    dst=base/('partial.csv' if partial else 'receiver.csv')
    header=''
    with open(dst,'w') as out:
        for case in CASES:
            expected=(2 if case in ('left8','right8') else 4)*2*len(WIDTHS)
            if case.startswith("timing"):
                expected*=len(TIMES)
            src=base/(case+'.csv')
            lines=src.read_text().splitlines() if src.exists() else []
            if partial and len(lines)!=expected+1:
                continue
            if len(lines)!=expected+1 or any(not x.startswith(case+',') for x in lines[1:]):
                raise ValueError(f"missing or incomplete run: {case}")
            if not header:
                header=lines[0]
                print(header,file=out)
            if header!=lines[0]:
                raise ValueError("CSV column mismatch")
            for line in lines[1:]:
                print(line,file=out)
    print(dst)


if __name__=='__main__':
    collect(Path(sys.argv[1]),'--partial' in sys.argv)
