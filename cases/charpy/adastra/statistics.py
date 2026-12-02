#!/usr/bin/env python3
"""Statistics of the time per step of computations of the cases of explicit
dynamics (Charpy impact test, rolling of a billet) measured by
measure.slurm in several allocations.

usage: statistics.py [--ordering <ordering>] [--without <directory>:<run>]...
                     <results directory>...

Each directory is the one of a job (series.txt, one line per computation;
jobs.log of its campaign is not needed). The computations of all the
directories must be the same case on the same number of nodes. Prints
(Markdown):

- per allocation and per group (GPUs or cores, layout): number of runs,
  mean, median, smallest, largest value and standard deviation (n - 1) of
  the time per step (ms), and the values in the order of the runs;
- the same for all the allocations together (GPUs);
- the ratios: AoS over SoA on the GPUs (ratio of the means, per allocation
  and for all the runs), with the interval given by the extreme runs
  (smallest AoS over largest SoA to largest AoS over smallest SoA) and a
  bootstrap interval at 95 % (runs drawn with replacement within each
  allocation and layout, 20,000 draws, percentiles 2.5 and 97.5 of the
  ratio of the means); cores in AoS over GPUs in each layout and cores in
  SoA over cores in AoS, per allocation (the cores are measured once per
  allocation) with their extreme values.

No run is left out unless it is named by --without (to be justified where
the table is used): the statistics are then printed for all the runs and
without the named ones. With --ordering, only the computations made with
this ordering of the unknowns (byNODES or byVDIM) are read, for jobs which
measured both.
"""
import os
import random
import statistics
import sys


def read(directory, ordering=None):
    """runs of a job: list of (name, mode, layout, time per step), for an
    ordering of the unknowns if given"""
    runs = []
    with open(os.path.join(directory, "series.txt")) as f:
        for line in f:
            fields = line.split()
            if len(fields) < 8:
                continue
            name, mode, layout, order, _, status = fields[:6]
            values = dict(x.split("=", 1) for x in fields[7:] if "=" in x)
            if name == "warmup" or name.endswith("-trace"):
                continue
            if ordering is not None and order != ordering:
                continue
            if status != "0" or "per_step" not in values:
                print(f"{directory}: run {name} failed (status {status}), "
                      "not counted\n")
                continue
            runs.append((name, mode, layout, float(values["per_step"])))
    return runs


def describe(values):
    if len(values) == 1:
        return f"1 | {values[0]:.3f} | - | - | - | - | -"
    sd = statistics.stdev(values)
    return (f"{len(values)} | {statistics.mean(values):.3f} | "
            f"{statistics.median(values):.3f} | "
            f"{min(values):.3f} | {max(values):.3f} | {sd:.3f} | "
            f"{100 * sd / statistics.mean(values):.2f}")


def bootstrap(groups, draws=20000):
    """interval at 95 % of the ratio of the means of the AoS and SoA runs,
    the runs being drawn within each allocation and layout"""
    rng = random.Random(20261202)
    ratios = []
    for _ in range(draws):
        a, s = [], []
        for aos, soa in groups:
            a += rng.choices(aos, k=len(aos))
            s += rng.choices(soa, k=len(soa))
        ratios.append(statistics.mean(a) / statistics.mean(s))
    ratios.sort()
    return ratios[int(0.025 * draws)], ratios[int(0.975 * draws) - 1]


def report(jobs, title):
    print(f"### {title}\n")
    print("| allocation | group | runs | mean (ms) | median | smallest | "
          "largest | standard deviation | % of the mean | values in the "
          "order of the runs |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    pooled = {}
    for job, runs in jobs:
        for mode in "gpu", "cpu":
            for layout in "aos", "soa":
                v = [r[3] for r in runs if r[1] == mode and r[2] == layout]
                if not v:
                    continue
                if mode == "gpu":
                    pooled.setdefault(layout, []).extend(v)
                print(f"| {job} | {mode} {layout} | {describe(v)} | "
                      + ", ".join(f"{x:.3f}" for x in v) + " |")
    for layout in "aos", "soa":
        if layout in pooled:
            print(f"| all | gpu {layout} | {describe(pooled[layout])} | |")
    print("\n| ratio | allocation | ratio of the means | ratio of the "
          "medians | extreme runs | bootstrap 95 % |")
    print("|---|---|---|---|---|---|")
    groups = []
    for job, runs in jobs:
        aos = [r[3] for r in runs if r[1] == "gpu" and r[2] == "aos"]
        soa = [r[3] for r in runs if r[1] == "gpu" and r[2] == "soa"]
        if not aos or not soa:
            continue
        groups.append((aos, soa))
        lo, hi = bootstrap([(aos, soa)])
        print(f"| GPUs: AoS / SoA | {job} | "
              f"{statistics.mean(aos) / statistics.mean(soa):.3f} | "
              f"{statistics.median(aos) / statistics.median(soa):.3f} | "
              f"{min(aos) / max(soa):.3f} to {max(aos) / min(soa):.3f} | "
              f"{lo:.3f} to {hi:.3f} |")
    if groups:
        aos = [x for g in groups for x in g[0]]
        soa = [x for g in groups for x in g[1]]
        lo, hi = bootstrap(groups)
        print(f"| GPUs: AoS / SoA | all | "
              f"{statistics.mean(aos) / statistics.mean(soa):.3f} | "
              f"{statistics.median(aos) / statistics.median(soa):.3f} | "
              f"{min(aos) / max(soa):.3f} to {max(aos) / min(soa):.3f} | "
              f"{lo:.3f} to {hi:.3f} |")
    for label, num, den in (("cores AoS / GPUs AoS", ("cpu", "aos"),
                             ("gpu", "aos")),
                            ("cores AoS / GPUs SoA", ("cpu", "aos"),
                             ("gpu", "soa")),
                            ("cores SoA / cores AoS", ("cpu", "soa"),
                             ("cpu", "aos"))):
        values = []
        for job, runs in jobs:
            n = [r[3] for r in runs if (r[1], r[2]) == num]
            d = [r[3] for r in runs if (r[1], r[2]) == den]
            if n and d:
                value = statistics.mean(n) / statistics.mean(d)
                values.append(value)
                print(f"| {label} | {job} | {value:.2f} | "
                      f"{statistics.median(n) / statistics.median(d):.2f} | "
                      f"{min(n) / max(d):.2f} to {max(n) / min(d):.2f} | |")
        if len(values) > 1:
            print(f"| {label} | all | {statistics.mean(values):.2f} | | "
                  f"{min(values):.2f} to {max(values):.2f} (allocations) | |")
    print()


def main():
    arguments = sys.argv[1:]
    without = []
    ordering = None
    while arguments and arguments[0] in ("--without", "--ordering"):
        if arguments[0] == "--ordering":
            ordering = arguments[1]
        else:
            without.append(tuple(arguments[1].rsplit(":", 1)))
        arguments = arguments[2:]
    if not arguments:
        sys.exit(__doc__)
    jobs = [(os.path.basename(os.path.normpath(d)), read(d, ordering))
            for d in arguments]
    report(jobs, "All the runs")
    if without:
        kept = [(job, [r for r in runs if (job, r[0]) not in without])
                for job, runs in jobs]
        report(kept, "Without " + ", ".join(f"{r} of {j}"
                                            for j, r in without))


if __name__ == "__main__":
    main()
