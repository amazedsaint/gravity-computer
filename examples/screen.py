"""Test the saved child-template projections and full tensor errors."""

import json
from pathlib import Path

from gravity_computer.diagnostics import screen_summaries

ARCHIVE = Path(__file__).resolve().parents[1] / "results" / "pump.json"


def archived_screens():
    for tag, run in json.loads(ARCHIVE.read_text()).items():
        if run["config"]["erase"]:
            continue  # Pump-only controls lack four independent rows.
        left, right = run["ports"]
        for a, b in zip(left, right, strict=True):
            if a["width"] != b["width"]:
                raise ValueError("receiver widths differ across ports")
            ports = [(p["child"]["projection"], p["child"]["relative"]) for p in (a, b)]
            yield tag, a["width"], screen_summaries(ports, run["config"]["eps"])


def main():
    rows = list(archived_screens())
    print("case           width    q_left     q_right    worst_error")
    for tag, width, screen in rows:
        a, b = screen.ports
        print(f"{tag:14s} {width:.1f}  {a.mixed:+.3e} {b.mixed:+.3e} {screen.worst_error:10.5f}")
    direction = sum(r.passes_direction for _, _, r in rows)
    waveform = sum(r.passes_waveform for _, _, r in rows)
    print(f"{len(rows)} two-port checks at 6.4% tolerance, {direction} passed direction, "
          f"{waveform} passed all sampled tensor errors.")


if __name__ == "__main__":
    main()
