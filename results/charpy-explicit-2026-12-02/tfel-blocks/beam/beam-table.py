#!/usr/bin/env python3
"""Sections of the profiles of runs of the beam (cases/beam, --profiling):
resolution, integration of the behaviour by the fixed point solver without
the operator assembled in its first call, linear solver.

usage: beam-table.py <output files>"""
import os
import re
import sys


def sections(path):
    """name -> list of (depth, calls, time) in the order of the file"""
    r = []
    for line in open(path, errors="replace"):
        m = re.match(r"\s*\|\s*((?:\|\s*)?(?:\|-->|>))\s*(\S+)\s*\|\s*(\d+)"
                     r"\s*\|\s*([0-9.]+)", line)
        if m:
            depth = line.index(m.group(2))
            r.append((m.group(2), depth, int(m.group(3)), float(m.group(4))))
    return r


print("| run | resolution (s) | integrations | integration (ms each) |"
      " prediction: integration (ms) | linear solver (s) | iterations |"
      " per iteration (ms) |")
print("|---|---|---|---|---|---|---|---|")
for path in sys.argv[1:]:
    s = sections(path)
    v = {}
    for i, (name, depth, calls, time) in enumerate(s):
        if name == "FPS::integrate":
            inner = 0.
            for n2, d2, c2, t2 in s[i + 1:]:
                if d2 <= depth:
                    break
                if n2 == "NS::getJacobian":
                    inner += t2
            v["integrate"] = (calls, time - inner, inner)
        elif name in ("NLEP::solve", "MFEM::Mult(r,c)", "PRED::integrate",
                      "FPS::Mult"):
            v.setdefault(name, (calls, time))
    total = None
    for line in open(path, errors="replace"):
        m = re.search(r"total (\d+)", line)
        if m and "iterations per step" in line:
            total = int(m.group(1))
    name = re.sub(r"\.txt$", "", os.path.basename(path))
    c, t, inner = v.get("integrate", (0, 0., 0.))
    solve = v.get("NLEP::solve", (0, 0.))[1]
    mult = v.get("MFEM::Mult(r,c)", (0, 0.))
    pred = v.get("PRED::integrate", (1, 0.))
    print("| %s | %.2f | %d | %.3f | %.3f | %.2f | %s | %s |" % (
        name, solve, c, 1000 * t / max(c, 1), 1000 * pred[1] / max(pred[0], 1),
        mult[1], total,
        "%.2f" % (1000 * v["FPS::Mult"][1] / total) if total else "-"))
