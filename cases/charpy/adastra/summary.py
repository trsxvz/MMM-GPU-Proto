#!/usr/bin/env python3
"""Summary of the computations of the Charpy impact test and of the rolling
of a billet (measure.slurm).

usage: summary.py --line <output of a computation>
       summary.py <results directory>

With --line: the values written by the program in one line, as
`key=value` fields: elements, dofs, steps, dt, time (loop over the steps,
s), first (first step, s), per_step (ms, without the first step nor the
outputs), deflection, unorm, striker_force (Charpy impact test),
roll_force, push_force (rolling), kinetic, internal, constraints, balance,
and the mean time over the processes of the sections of the profiling table
(s): predict, setup, integrate, residual, accelerations, constraints_time,
correct, update; after: time between the end of the loop and the end of
the final reductions (s).

With a directory: tables (Markdown) of series.txt, one line per group of
computations (mode, layout, ordering): number of computations, time per
step (mean, smallest and largest), time of the sections per step, result
of the first computation of the group (deflection of the Charpy impact
test, norm of the displacements otherwise), then the ratios between the
groups.
"""
import re
import sys
from collections import defaultdict

SECTIONS = {
    "CDTI::predict": "predict",
    "CDTI::setup": "setup",
    "CDTI::integrate": "integrate",
    "CDTI::residual": "residual",
    "CDTI::accelerations": "accelerations",
    "CDTI::constraints": "constraints_time",
    "CDTI::correct": "correct",
    "NLEPIB::update": "update",
}
PATTERNS = {
    "elements": r"^elements (\d+)",
    "dofs": r"\| dofs (\d+)",
    "dt": r"\| time step (\S+) s",
    "steps": r"^steps (\d+)",
    "unorm": r"\|\|u\|\| (\S+)",
    "deflection": r"deflection (\S+) m",
    "striker_force": r"striker force (\S+) N",
    "roll_force": r"roll force (\S+) N",
    "push_force": r"push force (\S+) N",
    "kinetic": r"^kinetic energy (\S+) J",
    "internal": r"internal work (\S+) J",
    "constraints": r"constraints work (\S+) J",
    "balance": r"balance (\S+) J",
    "time": r"^time (\S+) s",
    "first": r"first step (\S+) s",
    "per_step": r"per step (\S+) ms",
    "after": r"after the loop (\S+) s",
}


def read(path):
    """values written by a computation"""
    values = {}
    with open(path, errors="replace") as f:
        for line in f:
            for key, pattern in PATTERNS.items():
                m = re.search(pattern, line)
                if m and key not in values:
                    values[key] = m[1]
            fields = [x.strip() for x in line.split("|")]
            for name, key in SECTIONS.items():
                # ` | |--> name | calls | min | mean | max | ...`
                for i, x in enumerate(fields):
                    if x == "--> " + name and len(fields) > i + 3:
                        values[key] = fields[i + 3]
    return values


def table(directory):
    groups = defaultdict(list)
    with open(f"{directory}/series.txt") as f:
        for line in f:
            fields = line.split()
            name, mode, layout, ordering, np, status = fields[:6]
            values = dict(x.split("=", 1) for x in fields[7:] if "=" in x)
            if name == "warmup" or status != "0" or "per_step" not in values:
                continue
            if name.endswith("-trace"):
                mode += "-traced"
            groups[mode, layout, ordering, np].append(values)
    if not groups:
        sys.exit("no computation")
    first = next(iter(groups.values()))[0]
    print(f"{first.get('elements')} elements, {first.get('dofs')} unknowns, "
          f"time step {first.get('dt')} s\n")
    keys = ["integrate", "residual", "update", "predict", "accelerations",
            "constraints_time", "correct", "setup"]
    print("| mode | layout | ordering | processes | runs | steps | ms per "
          "step: mean (min to max) | first step (s) | "
          + " | ".join(k.replace("_time", "") + " (ms)" for k in keys)
          + " | deflection (m) or norm of the displacements |")
    print("|" + "---|" * (9 + len(keys)))
    means = {}
    for (mode, layout, ordering, np), runs in sorted(groups.items()):
        t = [float(r["per_step"]) for r in runs]
        mean = sum(t) / len(t)
        means[mode, layout, ordering] = mean
        steps = int(runs[0].get("steps", 0))
        sections = []
        for k in keys:
            v = [1e3 * float(r[k]) / max(steps, 1) for r in runs if k in r]
            sections.append(f"{sum(v) / len(v):.3f}" if v else "-")
        firsts = [float(r.get("first", "nan")) for r in runs]
        print(f"| {mode} | {layout} | {ordering} | {np} | {len(runs)} | "
              f"{steps} | {mean:.3f} ({min(t):.3f} to {max(t):.3f}) | "
              f"{sum(firsts) / len(firsts):.2f} | " + " | ".join(sections)
              + f" | {runs[0].get('deflection', runs[0].get('unorm'))} |")
    print("\nThe sections are the times seen by the host (mean over the "
          "processes, per step, first step included): on a GPU, a section "
          "ends when its kernels are launched, and the next one waits for "
          "them.\n")
    print("| ratio | value |\n|---|---|")
    for (mode, layout, ordering), mean in sorted(means.items()):
        if layout != "soa":
            continue
        aos = means.get((mode, "aos", ordering))
        if aos:
            print(f"| {mode} {ordering}: AoS / SoA | {aos / mean:.3f} |")
    for ordering in sorted({k[2] for k in means}):
        cpu = means.get(("cpu", "aos", ordering))
        if not cpu:
            continue
        for layout in "aos", "soa":
            gpu = means.get(("gpu", layout, ordering))
            if gpu:
                print(f"| {ordering}: CPU AoS / GPU {layout} | "
                      f"{cpu / gpu:.2f} |")
        other = means.get(("cpu", "soa", ordering))
        if other:
            print(f"| {ordering}: CPU SoA / CPU AoS | {other / cpu:.3f} |")
    by_ordering = defaultdict(dict)
    for (mode, layout, ordering), mean in means.items():
        by_ordering[mode, layout][ordering] = mean
    for (mode, layout), d in sorted(by_ordering.items()):
        if "byNODES" in d and "byVDIM" in d:
            print(f"| {mode} {layout}: byNODES / byVDIM | "
                  f"{d['byNODES'] / d['byVDIM']:.3f} |")


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--line":
        print(" ".join(f"{k}={v}" for k, v in read(sys.argv[2]).items()))
    elif len(sys.argv) == 2:
        table(sys.argv[1])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
