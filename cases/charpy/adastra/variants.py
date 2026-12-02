#!/usr/bin/env python3
"""Comparison of two builds of a case of explicit dynamics measured in turn
on the same nodes by variants.slurm.

usage: variants.py [--without <directory>:<run>]... <reference> <variant>

Each directory holds the lines of the runs of one build (series.txt: the
ones of the rounds of the job one after the other, the run of the round k
being named rep<k>) and the outputs of the runs (<run>.txt, profile of the
time steps). Prints (Markdown), per layout, for the runs on the GPUs: the
mean, the median and the extreme values of the time per step of each build
(ms), the ratio of the means, variant over reference, with a bootstrap
interval at 95 % (runs drawn with replacement within each build, 20,000
draws), and the same ratio for the section CDTI::integrate of the profile
(derivatives of the unknowns, gradients, integration of the behaviours;
mean over the processes), which the hosts of the nodes disturb less than
the whole step.

The runs named by --without are left out (to be justified where the table
is used); the values of all the runs are printed.
"""
import os
import random
import statistics
import sys


def integrate(output):
    """mean over the processes of the section CDTI::integrate (ms per step)
    read in the output of a run, or None"""
    try:
        with open(output, errors="replace") as f:
            for line in f:
                fields = [x.strip() for x in line.split("|")]
                for i, x in enumerate(fields):
                    if x == "--> CDTI::integrate" and len(fields) > i + 3:
                        return 1e3 * float(fields[i + 3]) / int(fields[i + 1])
    except (OSError, ValueError):
        pass
    return None


def read(directory, without):
    """GPU runs of a build: {layout: [(name, time per step, integrate)]}"""
    job = os.path.basename(os.path.normpath(directory))
    runs = {}
    with open(os.path.join(directory, "series.txt")) as f:
        for line in f:
            fields = line.split()
            if len(fields) < 8 or fields[1] != "gpu" or fields[5] != "0":
                continue
            name, layout = fields[0], fields[2]
            values = dict(x.split("=", 1) for x in fields[7:] if "=" in x)
            if "-rep" not in name or "per_step" not in values:
                continue
            runs.setdefault(layout, []).append(
                (name, float(values["per_step"]),
                 integrate(os.path.join(directory, name + ".txt")),
                 (job, name) in without))
    return job, runs


def interval(reference, variant, draws=20000):
    rng = random.Random(20261202)
    ratios = sorted(
        statistics.mean(rng.choices(variant, k=len(variant)))
        / statistics.mean(rng.choices(reference, k=len(reference)))
        for _ in range(draws))
    return ratios[int(0.025 * draws)], ratios[int(0.975 * draws) - 1]


def main():
    arguments = sys.argv[1:]
    without = []
    while arguments and arguments[0] == "--without":
        without.append(tuple(arguments[1].rsplit(":", 1)))
        arguments = arguments[2:]
    if len(arguments) != 2:
        sys.exit(__doc__)
    builds = [read(d, without) for d in arguments]
    print("| layout | build | runs kept | mean (ms) | median | smallest | "
          "largest | integrate, mean | values in the order of the runs "
          "(left out: in brackets) |")
    print("|---|---|---|---|---|---|---|---|---|")
    kept = {}
    for layout in "aos", "soa":
        for job, runs in builds:
            r = runs.get(layout, [])
            v = [x[1] for x in r if not x[3]]
            i = [x[2] for x in r if not x[3] and x[2] is not None]
            kept[job, layout] = (v, i)
            if not v:
                continue
            values = ", ".join(f"[{x[1]:.3f}]" if x[3] else f"{x[1]:.3f}"
                               for x in r)
            print(f"| {layout} | {job} | {len(v)} | "
                  f"{statistics.mean(v):.3f} | {statistics.median(v):.3f} | "
                  f"{min(v):.3f} | {max(v):.3f} | "
                  + (f"{statistics.mean(i):.3f}" if i else "-")
                  + f" | {values} |")
    (reference, _), (variant, _) = builds
    print(f"\n| layout | {variant} / {reference}: time per step, ratio of "
          "the means | bootstrap 95 % | ratio of the medians | integrate, "
          "ratio of the means | bootstrap 95 % |")
    print("|---|---|---|---|---|---|")
    for layout in "aos", "soa":
        (rv, ri), (vv, vi) = kept[reference, layout], kept[variant, layout]
        if not rv or not vv:
            continue
        lo, hi = interval(rv, vv)
        line = (f"| {layout} | {statistics.mean(vv) / statistics.mean(rv):.3f}"
                f" | {lo:.3f} to {hi:.3f} | "
                f"{statistics.median(vv) / statistics.median(rv):.3f} | ")
        if ri and vi:
            lo, hi = interval(ri, vi)
            line += (f"{statistics.mean(vi) / statistics.mean(ri):.4f} | "
                     f"{lo:.4f} to {hi:.4f} |")
        else:
            line += "- | - |"
        print(line)


if __name__ == "__main__":
    main()
