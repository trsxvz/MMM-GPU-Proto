#!/usr/bin/env python3
"""Table of the cells of the comparison of the beam (results/manta-beam-
2026-12-04, "The seven cells"): for each line of the series files of
beam-compare.slurm (the name of the computation without its round), the
mean loop over the runs with its 95 % confidence interval (Student), its
minimum and maximum, the ratio of its mean to the mean of the fastest line
with the 95 % interval of the ratio (relative half-widths of the two means
added in quadrature), and the means of the assembly with the behaviour, of
the solves and of the iterations.

usage: beam-cells.py runs/*/series.txt
"""

import math
import re
import sys

# quantiles of Student's distribution at 97.5 % (two-sided 95 %)
T975 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447,
        7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228}


def phases(v):
    """assembly with the behaviour and solves of a computation"""
    g = lambda k: float(v.get(k, 0) or 0)
    if "prediction_assembly" in v:  # Manta
        return (g("prediction_assembly") + g("assembly"),
                g("prediction_solve") + g("solve"))
    solve = g("PRED::solve") + g("MFEM::Mult(r,c)")
    if "FPS::Mult" in v and "MFEM::Mult(r,c)" not in v:
        solve = g("PRED::solve") + g("FPS::Mult")
    if "FPS::Mult" in v:  # NewtonK0: the loop less the solves
        return g("loop") - solve, solve
    assembly = sum(g(k) for k in (
        "PRED::integrate", "PRED::forms", "PRED::assemble",
        "NS::processNewUnknownsEstimate", "NS::computeResidual",
        "NS::getJacobian", "NS::setLinearSolverOperator"))
    return assembly, solve


def main(paths):
    cells = {}
    for path in paths:
        for line in open(path):
            f = line.split()
            if len(f) < 5 or f[3] != "0":
                continue
            v = dict(kv.split("=", 1) for kv in f[5:] if "=" in kv)
            if "loop" not in v:
                continue
            name = re.sub(r"-(round\d+|once)$", "", f[0])
            # the lines gpu-newton and gpu-k0 are the configuration A
            name = {"gpu-newton": "gpu-A", "gpu-k0": "gpu-k0-A"}.get(name, name)
            a, s = phases(v)
            krylov = v.get("ksp_iterations") or v.get("linear_iterations") or ""
            cells.setdefault(name, []).append(
                (float(v["loop"]), a, s, v.get("total", ""), krylov,
                 v.get("unorm", "")))
    stats = {}
    for name, runs in cells.items():
        loops = [r[0] for r in runs]
        n = len(loops)
        m = sum(loops) / n
        h = 0.0
        if n > 1:
            sd = math.sqrt(sum((x - m) ** 2 for x in loops) / (n - 1))
            h = T975.get(n - 1, 1.96) * sd / math.sqrt(n)
        stats[name] = (n, m, h, min(loops), max(loops),
                       sum(r[1] for r in runs) / n, sum(r[2] for r in runs) / n,
                       sorted(set(r[3] for r in runs)),
                       sorted(set(r[4] for r in runs)),
                       sorted(set(r[5] for r in runs)))
    fastest = min(stats, key=lambda k: stats[k][1])
    mf, hf = stats[fastest][1], stats[fastest][2]
    print("| line | runs | loop (s), mean ± 95 % | min-max | / fastest (95 %) "
          "| assembly with the behaviour | solves | Newton iterations | "
          "Krylov iterations | norm |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for name in sorted(stats, key=lambda k: stats[k][1]):
        n, m, h, lo, hi, a, s, newton, krylov, norm = stats[name]
        r = m / mf
        rh = r * math.sqrt((h / m) ** 2 + (hf / mf) ** 2)
        print(f"| {name} | {n} | {m:.1f} ± {h:.1f} | {lo:.1f}-{hi:.1f} | "
              f"{r:.2f} ({r - rh:.2f}-{r + rh:.2f}) | {a:.1f} | {s:.1f} | "
              f"{', '.join(newton)} | {', '.join(krylov)} | "
              f"{', '.join(norm)} |")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
