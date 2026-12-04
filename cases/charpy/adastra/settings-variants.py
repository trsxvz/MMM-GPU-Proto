#!/usr/bin/env python3
"""Tables of the settings of one build of a case of explicit dynamics
measured in turn on the same nodes by variants.slurm (variants of the same
campaign directory differing by their environment, for instance the
layouts of the arrays of the kernels over the points of the mesh).

usage: settings-variants.py [--steps <n>] [--pairs <pairs>] [--mode <mode>]
                            [--without <directory>/<run>]... <runs>...

Each argument is a results directory of measure.slurm run by
variants.slurm (<tag>-<variant>-round<k>-<job>): the variant is the name
between the tag and `-round`. The runs on the GPUs (or on the cores, with
`--mode cpu`) are grouped by variant and layout (aos, soa, rec); the
warm-up directories (<tag>-<variant>-warmup-<job>) are not read. Prints
(Markdown):

- per group: number of runs, mean, median, smallest and largest time per
  step (ms), standard deviation, and the same for the section
  CDTI::integrate of the profile (mean over the processes: derivatives of
  the unknowns, gradients, integration of the behaviour);
- the ratios of the means given by --pairs (comma separated
  `<variant>:<layout>/<variant>:<layout>`, default: AoS over SoA of each
  variant measured in both layouts, and each variant over the variant
  `base` in its layout, and SoA over the records, rec, of each variant
  measured in both), with a bootstrap interval at 95 % (runs drawn
  with replacement within each group, 20,000 draws);
- the kernels of the traced computations (kernels-<layout>.txt written by
  kernels.py, one GPU): time per step (ms) of the kernels of the
  integration points and of the elements, by variant and layout.

The runs named by --without (base name of their directory and name of the
run) are left out of the statistics and of the ratios (to be justified
where the tables are used); their values are printed.
"""
import os
import random
import re
import statistics
import sys
from collections import OrderedDict

# families of kernels: (label, pattern of the name)
KERNELS = (
    ("derivatives of the unknowns", "launchUnknownsDerivativesKernel"),
    ("gradients", "launchGradientsKernel"),
    ("behaviour", "mfront::generic_parallel"),
    ("inner forces", "launchInnerForcesKernel"),
    ("restriction (E-vector)", "ElementRestriction::Mult("),
    ("restriction transposed", "ElementRestriction::TAddMultTranspose<true>"),
    ("central differences (nodes)", "launchCentralDifference"),
)


def integrate(output):
    """section CDTI::integrate of the profile (ms per step), or None"""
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


def variant_of(directory):
    m = re.match(r".*?-([A-Za-z0-9_]+)-round(\d+)-\d+$",
                 os.path.basename(directory.rstrip("/")))
    return (m[1], int(m[2])) if m else (None, None)


def load(directories, without=(), mode="gpu"):
    groups = OrderedDict()
    kernels = OrderedDict()
    for directory in directories:
        variant, _ = variant_of(directory)
        if variant is None:
            continue
        path = os.path.join(directory, "series.txt")
        if os.path.exists(path):
            for line in open(path):
                fields = line.split()
                if len(fields) < 7 or fields[1] != mode:
                    continue
                if fields[0].endswith("-trace") or "warmup" in fields[0]:
                    continue
                values = dict(f.partition("=")[::2] for f in fields[7:])
                if fields[5] != "0" or "per_step" not in values:
                    continue
                if f"{os.path.basename(directory)}/{fields[0]}" in without:
                    continue
                run = {"directory": os.path.basename(directory),
                       "name": fields[0],
                       "per_step": float(values["per_step"]),
                       "integrate": integrate(
                           os.path.join(directory, fields[0] + ".txt"))}
                groups.setdefault((variant, fields[2]), []).append(run)
        for layout in ("aos", "soa", "rec"):
            path = os.path.join(directory, f"kernels-{layout}.txt")
            if os.path.exists(path):
                kernels[(variant, layout)] = path
    return groups, kernels


def describe(values):
    if not values:
        return "| 0 | | | | | |"
    sd = statistics.stdev(values) if len(values) > 1 else 0.0
    return (f"| {len(values)} | {statistics.mean(values):.3f} "
            f"| {statistics.median(values):.3f} | {min(values):.3f} "
            f"| {max(values):.3f} | {sd:.3f} |")


def bootstrap(a, b, draws=20000):
    rng = random.Random(1)
    ratios = sorted(
        statistics.mean(rng.choices(a, k=len(a))) /
        statistics.mean(rng.choices(b, k=len(b))) for _ in range(draws))
    return ratios[int(0.025 * draws)], ratios[int(0.975 * draws) - 1]


def kernel_times(path, steps):
    """time per step (ms) of the families of KERNELS in a summary of
    kernels.py"""
    times = OrderedDict((label, 0.0) for label, _ in KERNELS)
    total = 0.0
    reading = False
    for line in open(path, errors="replace"):
        if line.startswith("kernels taking the most time"):
            reading = True
            continue
        if not reading:
            continue
        fields = line.split(None, 3)
        if len(fields) < 4:
            if line.strip() == "":
                break
            continue
        try:
            seconds = float(fields[1])
        except ValueError:
            continue
        total += seconds
        for label, pattern in KERNELS:
            if pattern in fields[3]:
                times[label] += seconds
                break
    times = OrderedDict((k, 1e3 * v / steps) for k, v in times.items())
    times["all the kernels"] = 1e3 * total / steps
    return times


def main():
    arguments = sys.argv[1:]
    steps = 1000
    pairs = None
    without = []
    mode = "gpu"
    while arguments and arguments[0].startswith("--"):
        if arguments[0] == "--steps":
            steps = int(arguments[1])
        elif arguments[0] == "--pairs":
            pairs = [p.split("/") for p in arguments[1].split(",")]
        elif arguments[0] == "--without":
            without.append(arguments[1])
        elif arguments[0] == "--mode" and arguments[1] in ("gpu", "cpu"):
            mode = arguments[1]
        else:
            sys.exit(__doc__)
        del arguments[:2]
    if not arguments:
        sys.exit(__doc__)
    groups, kernels = load(arguments, without, mode)
    if without:
        print("Runs left out: " + ", ".join(without) + "\n")
    print(f"Time per step (ms), {'GPUs' if mode == 'gpu' else 'cores'}, and "
          "section CDTI::integrate (ms per step, mean over the processes)\n")
    print("| variant | layout | runs | mean | median | smallest | largest "
          "| sd | integrate: runs | mean | median | smallest | largest "
          "| sd |")
    print("|---" * 14 + "|")
    for (variant, layout), runs in groups.items():
        steps_ = [r["per_step"] for r in runs]
        sections = [r["integrate"] for r in runs if r["integrate"]]
        print(f"| {variant} | {layout} {describe(steps_)} "
              f"{describe(sections)[1:]}")
    print("\nValues in the order of the runs:\n")
    for (variant, layout), runs in groups.items():
        print(f"- {variant}, {layout}: " + ", ".join(
            f"{r['per_step']:.3f} ({r['directory']}/{r['name']})"
            for r in runs))
    if pairs is None:
        pairs = []
        variants = OrderedDict.fromkeys(v for v, _ in groups)
        for v in variants:
            if (v, "aos") in groups and (v, "soa") in groups:
                pairs.append([f"{v}:aos", f"{v}:soa"])
            if (v, "soa") in groups and (v, "rec") in groups:
                pairs.append([f"{v}:soa", f"{v}:rec"])
        for (v, layout) in groups:
            if v != "base" and ("base", layout) in groups:
                pairs.append([f"{v}:{layout}", f"base:{layout}"])
    print("\nRatios of the means (bootstrap interval at 95 %)\n")
    print("| ratio | per step | interval | integrate | interval |")
    print("|---|---|---|---|---|")
    for a, b in pairs:
        ka, kb = tuple(a.split(":")), tuple(b.split(":"))
        if ka not in groups or kb not in groups:
            continue
        row = f"| {a} / {b} "
        for key in ("per_step", "integrate"):
            va = [r[key] for r in groups[ka] if r[key]]
            vb = [r[key] for r in groups[kb] if r[key]]
            if not va or not vb:
                row += "| | "
                continue
            lo, hi = bootstrap(va, vb)
            row += (f"| {statistics.mean(va) / statistics.mean(vb):.3f} "
                    f"| {lo:.3f} to {hi:.3f} ")
        print(row + "|")
    if kernels:
        print("\nKernels of the traced computations (one GPU, ms per step)\n")
        columns = list(kernels)
        times = {k: kernel_times(p, steps) for k, p in kernels.items()}
        print("| kernel | " + " | ".join(f"{v} {l}" for v, l in columns) +
              " |")
        print("|---" * (len(columns) + 1) + "|")
        for label in next(iter(times.values())):
            print(f"| {label} | " + " | ".join(
                f"{times[c][label]:.3f}" for c in columns) + " |")


if __name__ == "__main__":
    main()
