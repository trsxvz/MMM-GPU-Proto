#!/usr/bin/env python3
"""Table of the cells of the comparison of the beam (results/manta-beam-
2026-12-04, "The seven cells"): for each line of the series files of
beam-compare.slurm (the name of the computation without its round), the
mean loop over the runs with its 95 % confidence interval (Student), its
minimum and maximum, the ratio of its mean to the mean of the fastest line
with the 95 % interval of the ratio (relative half-widths of the two means
added in quadrature), and the means of the assembly with the behaviour, of
the solves and of the rest of the loop, the Newton iterations and the
iterations of the Krylov solver in the Newton corrections (the
resolutions of the predictions apart, in brackets when the output gives
them: the prototype with the solvers of hypre only prints the ones of the
corrections).

usage: beam-cells.py [--lines a,b,...] [--reference line] [--bootstrap n]
                     runs/*/series.txt
(--lines: the lines kept, all by default; --reference: the line of the
ratios, the fastest kept line by default, whose mean and interval are then
taken among all the lines read; --bootstrap n: the intervals of the means
and of the ratios by a bootstrap of n resamples instead of Student's
intervals: two stages, the allocations (the series files, one per job) of
a line drawn with replacement, then its runs in each drawn allocation, the
2.5 and 97.5 % percentiles; the ratio from independent resamples of the
two lines; the generator seeded, so that the table is reproducible;
Student's intervals are printed too: with three runs, each in its own
allocation, the bootstrap interval of a mean is about the range of the
runs)
"""

import math
import random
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


def krylov(v):
    """iterations of the Krylov solver in the Newton corrections and in the
    predictions (None if unknown)"""
    corrections = v.get("linear_iterations")
    predictions = None
    if "ksp_list" in v and "iterations" in v:
        ks = [int(k) for k in v["ksp_list"].split(",")]
        steps = [int(n) for n in v["iterations"].split(",")]
        # one prediction, then the corrections, at each step
        if len(ks) == len(steps) + sum(steps):
            i, c, p = 0, 0, 0
            for n in steps:
                p += ks[i]
                c += sum(ks[i + 1:i + 1 + n])
                i += 1 + n
            predictions = p
            if corrections is not None and int(corrections) != c:
                sys.exit(f"inconsistent iterations: {corrections} and {c}")
            corrections = c
    return (None if corrections is None else int(corrections)), predictions


def resample(runs, rng):
    """mean of a two-stage resample of the runs of a line: runs is a list of
    lists, the loops of each allocation"""
    drawn = [runs[rng.randrange(len(runs))] for _ in runs]
    values = [a[rng.randrange(len(a))] for a in drawn for _ in a]
    return sum(values) / len(values)


def percentiles(x):
    """2.5 and 97.5 % percentiles"""
    x = sorted(x)
    return x[int(0.025 * (len(x) - 1))], x[int(0.975 * (len(x) - 1))]


def main(paths, lines=None, reference=None, bootstrap=0):
    cells = {}
    # loops of each line by allocation (series file)
    allocations = {}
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
            c, p = krylov(v)
            k = "" if c is None else (f"{c:,}" + ("" if p is None else f" ({p})"))
            cells.setdefault(name, []).append(
                (float(v["loop"]), a, s, v.get("total", ""), k,
                 v.get("unorm", "")))
            allocations.setdefault(name, {}).setdefault(path, []).append(
                float(v["loop"]))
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
                       [r[4] for r in runs],
                       sorted(set(r[5] for r in runs)))
    shown = [k for k in stats if lines is None or k in lines]
    fastest = reference or min(shown, key=lambda k: stats[k][1])
    mf, hf = stats[fastest][1], stats[fastest][2]
    boot = {}
    if bootstrap > 0:
        rng = random.Random(20261204)
        for name in sorted(set(shown) | {fastest}):
            runs = list(allocations[name].values())
            boot[name] = [resample(runs, rng) for _ in range(bootstrap)]
    mean = "± 95 % (Student; bootstrap)" if bootstrap > 0 else "± 95 %"
    print(f"| line | runs | loop (s), mean {mean} | min-max | / {fastest} (95 %{': Student; bootstrap' if bootstrap > 0 else ''}) "
          "| assembly with the behaviour | solves | rest | Newton iterations "
          "| Krylov iterations of the corrections (of the predictions) "
          "| norm |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for name in sorted(shown, key=lambda k: stats[k][1]):
        n, m, h, lo, hi, a, s, newton, its, norm = stats[name]
        r = m / mf
        rh = r * math.sqrt((h / m) ** 2 + (hf / mf) ** 2)
        ratio = "1.00" if name == fastest else (
            f"{r:.2f} ({r - rh:.2f}-{r + rh:.2f})")
        interval = f"{m:.1f} ± {h:.1f}"
        if bootstrap > 0:
            b0, b1 = percentiles(boot[name])
            interval = f"{m:.1f} ± {h:.1f} ({b0:.1f}-{b1:.1f})"
            if name != fastest:
                q0, q1 = percentiles([x / y for x, y in
                                      zip(boot[name], boot[fastest])])
                ratio = f"{r:.2f} ({r - rh:.2f}-{r + rh:.2f}; {q0:.2f}-{q1:.2f})"
        n = f"{n} ({len(allocations[name])} allocations)"
        print(f"| {name} | {n} | {interval} | {lo:.1f}-{hi:.1f} | "
              f"{ratio} | {a:.1f} | {s:.1f} | "
              f"{m - a - s:.1f} | {', '.join(newton)} | {'; '.join(its)} | "
              f"{', '.join(norm)} |")


if __name__ == "__main__":
    args = sys.argv[1:]
    options = {}
    while args and args[0] in ("--lines", "--reference", "--bootstrap") \
            and len(args) > 1:
        options[args[0][2:]] = args[1]
        args = args[2:]
    if not args:
        sys.exit(__doc__)
    main(args,
         lines=options["lines"].split(",") if "lines" in options else None,
         reference=options.get("reference"),
         bootstrap=int(options.get("bootstrap", 0)))
