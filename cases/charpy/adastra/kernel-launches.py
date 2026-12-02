#!/usr/bin/env python3
"""Durations of the launches of the kernels of a traced process of a case of
explicit dynamics, launch by launch, from the kernel trace of rocprofv3
kept by measure.slurm (FM_TRACE_KEEP=1: <results>/trace-<layout>/, table
*kernel_trace.csv).

usage: kernel-launches.py [--windows <n>] <label>=<kernel trace table>...

For each table, one line (Markdown) per group of kernels launched once per
time step (behaviour, gradients, derivatives of the unknowns, inner
forces, restrictions, copies of the update of the states): number of
launches, then, without the first 20 launches (first launches of the
kernels, first steps), the mean, the median, the 10th and the 90th
percentiles of their durations (ms), and the means over the launches of
odd and of even rank.

When the states of the materials are updated by an exchange of their
arrays, the two sets of arrays exchange their roles at each time step: a
difference between the launches of odd and of even rank tells that the two
sets are not equivalent for the kernel (placement, alignment); with the
copies, the roles do not change.

With --windows, a second table gives the mean duration (ms) of the launches
of each group over n successive windows of the run (equal numbers of
launches, the first 20 left out), to follow the kernels along the run; its
last line per table is the sum of the groups.
"""
import csv
import statistics
import sys

GROUPS = (
    ("behaviour", ("mfront::",)),
    ("gradients", ("launchGradientsKernel",)),
    ("derivatives of the unknowns", ("launchUnknownsDerivativesKernel",)),
    ("inner forces", ("launchInnerForcesKernel",)),
    ("restriction transposed", ("ElementRestriction::TAddMultTranspose",
                                "ElementRestriction::AddMultTranspose",
                                "ElementRestriction::MultTranspose")),
    ("restriction", ("ElementRestriction::Mult",)),
    ("copies of the update", ("copyFieldView",)),
)
SKIPPED = 20


def read(path):
    """durations (ms) of the launches of each group, in the order of their
    starts"""
    launches = {g: [] for g, _ in GROUPS}
    with open(path) as f:
        for r in csv.DictReader(f):
            name = r["Kernel_Name"]
            for g, patterns in GROUPS:
                if any(p in name for p in patterns):
                    s, e = int(r["Start_Timestamp"]), int(r["End_Timestamp"])
                    launches[g].append((s, 1e-6 * (e - s)))
                    break
    return {g: [d for _, d in sorted(v)] for g, v in launches.items()}


def main():
    arguments = sys.argv[1:]
    windows = 0
    if arguments[:1] == ["--windows"]:
        windows = int(arguments[1])
        arguments = arguments[2:]
    if not arguments:
        sys.exit(__doc__)
    traces = []
    for argument in arguments:
        label, path = argument.split("=", 1)
        traces.append((label, read(path)))
    print("| trace | kernels | launches | mean (ms) | median | 10 % | 90 % | "
          "odd launches, mean | even launches, mean | odd / even |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for label, launches in traces:
        for g, durations in launches.items():
            d = durations[SKIPPED:]
            if len(d) < 20:
                continue
            ordered = sorted(d)
            odd, even = statistics.mean(d[0::2]), statistics.mean(d[1::2])
            print(f"| {label} | {g} | {len(durations)} | "
                  f"{statistics.mean(d):.3f} | {statistics.median(d):.3f} | "
                  f"{ordered[len(d) // 10]:.3f} | "
                  f"{ordered[9 * len(d) // 10]:.3f} | {odd:.3f} | "
                  f"{even:.3f} | {odd / even:.3f} |")
    if not windows:
        return
    print("\n| trace | kernels | "
          + " | ".join(f"window {i + 1}" for i in range(windows)) + " |")
    print("|---|---|" + "---|" * windows)
    for label, launches in traces:
        total = [0.] * windows
        for g, durations in launches.items():
            d = durations[SKIPPED:]
            if len(d) < 20 * windows:
                continue
            # a group launched several times per step (the kernel of the
            # behaviour being launched once) is given by its sum per step
            per_step = max(1, round(len(durations)
                                    / max(1, len(launches["behaviour"]))))
            n = len(d) // windows
            means = [per_step * statistics.mean(d[i * n:(i + 1) * n])
                     for i in range(windows)]
            total = [t + m for t, m in zip(total, means)]
            print(f"| {label} | {g} | "
                  + " | ".join(f"{m:.3f}" for m in means) + " |")
        print(f"| {label} | all these kernels | "
              + " | ".join(f"{t:.3f}" for t in total) + " |")


if __name__ == "__main__":
    main()
