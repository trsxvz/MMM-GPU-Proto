#!/usr/bin/env python3
"""Statistics of the configurations A to D of the beam (section 5 of
README.md), the runs of several jobs of cases/beam/adastra/orderings.slurm
pooled.

usage: beam-statistics.py <runs directory>...

Each directory holds the runs.txt and the outputs of one job. The loop over
the steps is NLEP::solve of runs.txt; the iterations of the conjugate
gradient of the Newton corrections are the field cg= of runs.txt, or else
summed from the output of the computation. The warm-up computations
(warmup-...) are left out. Printed, with all the rounds and without the
first round of each job: per configuration, the number of runs, the mean,
the smallest and the largest loop, the mean iterations of the conjugate
gradient and the mean time per iteration (MFEM::Mult(r,c) divided by the
iterations); then the ratios of the means B / A and D / B with a bootstrap
interval at 95 % (the runs of each configuration resampled apart, 20000
resamplings, fixed seed).
"""
import pathlib
import random
import re
import statistics
import sys


def read(directory):
    runs = []
    for line in open(directory / "runs.txt"):
        f = line.split()
        name = f[0]
        if name.startswith("warmup"):
            continue
        values = dict(x.split("=", 1) for x in f[1:] if "=" in x)
        if values.get("status") != "0":
            continue
        cg = values.get("cg")
        if cg is None:
            cg = 0
            for l in open(directory / f"{name}.txt", errors="replace"):
                m = re.search(r": (\d+) iterations of the linear solver", l)
                if m:
                    cg += int(m.group(1))
        runs.append({"configuration": name.split("-")[0],
                     "round": int(re.search(r"round(\d+)", name).group(1)),
                     "job": directory.name,
                     "loop": float(values["NLEP::solve"]),
                     "solve": float(values["MFEM::Mult(r,c)"]),
                     "cg": int(cg)})
    return runs


def ratio(a, b, rng, n=20000):
    """ratio of the means of a to b, bootstrap interval at 95 %"""
    r = statistics.mean(a) / statistics.mean(b)
    samples = sorted(
        statistics.mean(rng.choices(a, k=len(a))) /
        statistics.mean(rng.choices(b, k=len(b))) for _ in range(n))
    return r, samples[int(0.025 * n)], samples[int(0.975 * n) - 1]


def report(runs, title):
    print(f"## {title}\n")
    print("| configuration | runs | loop: mean | smallest | largest | "
          "conjugate gradient iterations: mean (range) | ms per iteration |")
    print("|---|---|---|---|---|---|---|")
    loops = {}
    for c in "ABCD":
        rs = [r for r in runs if r["configuration"] == c]
        if not rs:
            continue
        loops[c] = [r["loop"] for r in rs]
        cgs = [r["cg"] for r in rs]
        per = statistics.mean(1000 * r["solve"] / r["cg"] for r in rs)
        print(f"| {c} | {len(rs)} | {statistics.mean(loops[c]):.2f} | "
              f"{min(loops[c]):.2f} | {max(loops[c]):.2f} | "
              f"{statistics.mean(cgs):.0f} ({min(cgs)} to {max(cgs)}) | "
              f"{per:.1f} |")
    rng = random.Random(20261204)
    print()
    for a, b in (("B", "A"), ("D", "B"), ("C", "B"), ("D", "A")):
        if a in loops and b in loops:
            r, low, high = ratio(loops[a], loops[b], rng)
            print(f"- {a} / {b} = {r:.3f} ({low:.3f} to {high:.3f})")
    print()


def main():
    runs = [r for d in sys.argv[1:] for r in read(pathlib.Path(d))]
    report(runs, "all the rounds")
    report([r for r in runs if r["round"] != 1],
           "without the first round of each job")


if __name__ == "__main__":
    main()
