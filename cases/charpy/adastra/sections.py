#!/usr/bin/env python3
"""Sections of the time steps of GPU computations of the cases of explicit
dynamics, to see where a slow run spends its time.

usage: sections.py <output of a computation>...

One line per computation (Markdown): time per step (ms), then per section
of the profile of mfem-mgis the mean over the processes of its time per
step (ms) with, in brackets, the difference between the slowest and the
fastest process: prediction, setup, integration of the behaviour, residual,
accelerations, constraints, correction, update of the states; then the
time of the loop which is in none of them (s).
"""
import os
import re
import sys

SECTIONS = ("CDTI::predict", "NLEPIB::setup", "CDTI::integrate",
            "CDTI::residual", "CDTI::accelerations", "CDTI::constraints",
            "CDTI::correct", "NLEPIB::update")
OUTER = ("CDTI::advance", "NLEPIB::update")


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    print("| computation | ms per step | "
          + " | ".join(s.split("::")[1] for s in SECTIONS)
          + " | loop outside the steps (s) |")
    print("|---|---|" + "---|" * (len(SECTIONS) + 1))
    for path in sys.argv[1:]:
        time = outputs = steps = per_step = None
        values = {}
        for line in open(path, errors="replace"):
            m = re.match(r"time (\S+) s \| first step (\S+) s \| outputs "
                         r"(\S+) s \| per step (\S+) ms", line)
            if m:
                time, outputs, per_step = (float(m[1]), float(m[3]),
                                           float(m[4]))
            m = re.match(r"steps (\d+)", line)
            if m:
                steps = int(m[1])
            f = [x.strip() for x in line.split("|")]
            for i, x in enumerate(f):
                if x.startswith("--> ") and len(f) > i + 4:
                    try:
                        values.setdefault(x[4:], (float(f[i + 2]),
                                                  float(f[i + 3]),
                                                  float(f[i + 4])))
                    except ValueError:
                        pass
        if time is None or steps is None:
            continue
        cells = []
        for s in SECTIONS:
            if s in values:
                lo, mean, hi = values[s]
                cells.append(f"{1e3 * mean / steps:.3f} "
                             f"({1e3 * (hi - lo) / steps:.3f})")
            else:
                cells.append("-")
        rest = time - outputs - sum(values[s][1] for s in OUTER
                                    if s in values)
        name = "/".join(os.path.normpath(path).split(os.sep)[-2:])
        print(f"| {name[:-4]} | {per_step:.3f} | " + " | ".join(cells)
              + f" | {rest:.3f} |")


if __name__ == "__main__":
    main()
