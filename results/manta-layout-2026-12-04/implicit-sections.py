#!/usr/bin/env python3
"""Breakdown of the loop over the time steps of the implicit computations
(beam, polycrystal) of section 5 of README.md, from the profile of
mfem-mgis printed by each computation (sections which wait for the
kernels of the GPU at their boundaries; mean over the processes).

usage: implicit-sections.py [--ratios <a>/<b>,...] <configuration>=<output file>...

For each computation: the loop (NLEP::solve, without the start-up), the
integration of the behaviours (FPS::integrate without the sections it
holds, which are the assembly of the elastic operator of NewtonK0, and
PRED::integrate), the assembly (NS::getJacobian wherever it is,
NS::computeResidual, PRED::assemble, PRED::forms, PRED::residual), the
linear solves (MFEM::Mult(r,c), PRED::solve; the setup of BoomerAMG is
made by hypre at its first application, inside these sections) and the
rest of the loop. Then, per configuration, the mean, the smallest and the
largest value of each, in s, as a Markdown table, and a line of Python
values for the figures (figures.py of the reports). With --ratios, the
ratios of the mean loops of the configurations given (for instance
B/A,D/B), with a bootstrap interval at 95 % (the runs of each
configuration resampled apart, 20000 resamplings, fixed seed).
"""
import random
import re
import statistics
import sys

LINE = re.compile(r"^(?P<tree>[ |]*)--> (?P<name>\S.*?)\s*\|\s*(?P<calls>\d+)"
                  r"\s*\|\s*(?P<min>[0-9.]+)\s*\|\s*(?P<mean>[0-9.]+)")


def read(path):
    """the sections of a profile: (depth, name, mean), in order"""
    sections = []
    for line in open(path, errors="replace"):
        m = LINE.match(line)
        if m:
            # the tree is drawn by indentation: the depth is the column of
            # the arrow
            depth = len(m["tree"])
            sections.append((depth, m["name"], float(m["mean"])))
    return sections


def breakdown(path):
    sections = read(path)
    loop = sum(v for _, n, v in sections if n == "NLEP::solve")
    integration = assembly = solve = 0.0
    for i, (depth, name, value) in enumerate(sections):
        if name == "FPS::integrate":
            children = 0.0
            child = None
            for d, _, v in sections[i + 1:]:
                if d <= depth:
                    break
                child = d if child is None else child
                if d == child:
                    children += v
            integration += value - children
        elif name == "PRED::integrate":
            integration += value
        elif name in ("NS::getJacobian", "NS::computeResidual",
                      "PRED::assemble", "PRED::forms", "PRED::residual"):
            assembly += value
        elif name in ("MFEM::Mult(r,c)", "PRED::solve"):
            solve += value
    return {"loop": loop, "integration": integration, "assembly": assembly,
            "solve": solve,
            "other": loop - integration - assembly - solve}


def main():
    runs = {}
    arguments = sys.argv[1:]
    ratios = []
    if arguments and arguments[0] == "--ratios":
        ratios = [r.split("/") for r in arguments[1].split(",")]
        arguments = arguments[2:]
    for argument in arguments:
        configuration, _, path = argument.partition("=")
        b = breakdown(path)
        if b["loop"] == 0:
            # no profile: the computation did not end
            print(f"warning: {path}: no profile, left out", file=sys.stderr)
            continue
        runs.setdefault(configuration, []).append(b)
    keys = ("loop", "integration", "assembly", "solve", "other")
    print("| configuration | runs | " + " | ".join(keys) +
          " | loop: smallest | largest |")
    print("|---" * (len(keys) + 4) + "|")
    values = {}
    for c, rs in runs.items():
        mean = {k: statistics.mean(r[k] for r in rs) for k in keys}
        loops = [r["loop"] for r in rs]
        values[c] = (mean, min(loops), max(loops))
        print(f"| {c} | {len(rs)} | " +
              " | ".join(f"{mean[k]:.2f}" for k in keys) +
              f" | {min(loops):.2f} | {max(loops):.2f} |")
    print()
    print("configurations =", list(runs))
    print("loop =", {c: round(v[0]["loop"], 2) for c, v in values.items()})
    print("low =", {c: round(v[1], 2) for c, v in values.items()})
    print("high =", {c: round(v[2], 2) for c, v in values.items()})
    print("segments =", {c: {k: round(v[0][k], 2)
                             for k in ("integration", "assembly", "solve",
                                       "other")}
                         for c, v in values.items()})
    rng = random.Random(20261204)
    for a, b in ratios:
        if a not in runs or b not in runs:
            continue
        la = [r["loop"] for r in runs[a]]
        lb = [r["loop"] for r in runs[b]]
        samples = sorted(
            statistics.mean(rng.choices(la, k=len(la))) /
            statistics.mean(rng.choices(lb, k=len(lb))) for _ in range(20000))
        print(f"- {a} / {b} = {statistics.mean(la) / statistics.mean(lb):.3f}"
              f" ({samples[500]:.3f} to {samples[19499]:.3f})")


if __name__ == "__main__":
    main()
