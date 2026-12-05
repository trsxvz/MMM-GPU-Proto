#!/usr/bin/env python3
"""Cost of the linear solves of the beam against the hierarchies of
BoomerAMG, computation by computation: for each line of the series files of
beam-compare.slurm run with the statistics of hypre at each setup
(-mfem_mgis_ksp0_pc_hypre_boomeramg_print_statistics 1 in FM_PETSC_OPTIONS),
the time of the solves (predictions and corrections), the iterations of the
conjugate gradient, the time per iteration, and the operator complexity of
the hierarchies (mean over the setups, read in the output of the
computation, <name>.txt next to the series file); then the correlation
coefficient of the time per iteration and of the mean operator complexity
over all the computations, and the means by line.

usage: amg-cost.py runs/<tag>-<job>/series.txt...
"""

import math
import os
import re
import sys


def complexities(path):
    """operator complexities of the setups printed in an output"""
    values = []
    for line in open(path, errors="replace"):
        m = re.search(r"^\s*operator = (\S+)", line)
        if m:
            values.append(float(m.group(1)))
    return values


def correlation(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")


def main(paths):
    rows = []
    for path in paths:
        directory = os.path.dirname(path)
        for line in open(path):
            f = line.split()
            if len(f) < 5 or f[3] != "0":
                continue
            v = dict(kv.split("=", 1) for kv in f[5:] if "=" in kv)
            solves = float(v.get("PRED::solve", 0)) + float(
                v.get("MFEM::Mult(r,c)", 0))
            iterations = int(v.get("ksp_iterations", 0))
            if iterations == 0:
                continue
            c = complexities(os.path.join(directory, f[0] + ".txt"))
            if not c:
                continue
            name = re.sub(r"-round\d+$", "", f[0])
            rows.append((name, os.path.basename(directory), float(v["loop"]),
                         solves, iterations, 1000 * solves / iterations,
                         sum(c) / len(c), len(c)))
    print("| computation | allocation | loop (s) | solves (s) | iterations | "
          "ms per iteration | mean operator complexity (setups) |")
    print("|---|---|---|---|---|---|---|")
    for r in sorted(rows, key=lambda r: r[5]):
        print(f"| {r[0]} | {r[1]} | {r[2]:.1f} | {r[3]:.1f} | {r[4]} | "
              f"{r[5]:.2f} | {r[6]:.5f} ({r[7]}) |")
    if len(rows) > 2:
        print(f"\ncorrelation of the time per iteration and of the mean "
              f"operator complexity: {correlation([r[6] for r in rows], [r[5] for r in rows]):.3f} "
              f"({len(rows)} computations)")
    for name in sorted(set(r[0] for r in rows)):
        sel = [r for r in rows if r[0] == name]
        n = len(sel)
        print(f"{name}: {n} computations, loop {sum(r[2] for r in sel) / n:.1f} s, "
              f"iterations {sum(r[4] for r in sel) / n:.0f}, "
              f"ms per iteration {sum(r[5] for r in sel) / n:.2f}, "
              f"operator complexity {sum(r[6] for r in sel) / n:.5f}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
