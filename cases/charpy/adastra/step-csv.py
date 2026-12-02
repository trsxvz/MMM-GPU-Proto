#!/usr/bin/env python3
"""Times of the phases of a time step and of the GPU kernels of the cases
of explicit dynamics, as CSV lines (one line per configuration), to draw
charts from files.

usage: step-csv.py header phases|kernels
       step-csv.py phases <code> <case> <nodes> <architecture> <layout>
                   <ordering> <kind> <source> <output of a computation>...
       step-csv.py kernels <code> <case> <nodes> <layout> <ordering> <kind>
                   <source> <table of kernels.py>

The first columns name the configuration: state of the code (for instance
`copies`: states of the materials updated by copy; `exchange`: by exchange
of their arrays), case, number of nodes, architecture (`cores`, `gpus`),
layout of the data of the points (`aos`, `soa`), ordering of the unknowns
(`byNODES`, `byVDIM`), steps measured (`kind`) and jobs (`source`).

phases: one line, mean over the given computations (the runs of one
configuration: outputs of the programs with the profile of mfem-mgis) of
the times per step in ms:

- loop: time of the loop over the steps divided by their number (first
  step and outputs included: the sections below add up to it);
- per_step: time per step printed by the program (without the first step
  nor the outputs);
- predict, setup, integrate, residual, accelerations, constraints,
  correct (sections of the central difference scheme), update (update of
  the states of the materials), each one being the mean over the
  processes of the time of the section divided by the number of steps;
- other: loop minus these sections (sums of the case, history).

The first step holds one-off costs (first launches of the kernels, copies
to the device): over 1000 steps they are a few percent of the sections;
`first_step` gives its time in ms.

kernels: one line from a table of kernels.py (kernel trace of one GPU by
rocprofv3): time per step in ms of the kernels of the GPU traced, gathered
in groups by their names, the steps being counted by the launches of the
kernel of the behaviour:

- behaviour: integration of the behaviour (kernel of MFront);
- gradients: gradients at the integration points;
- unknowns_derivatives: derivatives of the unknowns in the elements;
- inner_forces: inner forces of the elements;
- restriction, restriction_transpose: element restriction of MFEM and its
  transpose (assembly of the inner forces);
- update_copies: copies of the update of the states;
- scheme: kernels of the central difference scheme (prediction,
  correction, accelerations);
- vectors: operations on vectors of MFEM (assignments, sums, sub-arrays);
- case: kernels of the case (contact, constraints, sums);
- other: the other kernels listed in the table.
"""
import re
import sys

SECTIONS = (("predict", "CDTI::predict"), ("setup", "CDTI::setup"),
            ("integrate", "CDTI::integrate"), ("residual", "CDTI::residual"),
            ("accelerations", "CDTI::accelerations"),
            ("constraints", "CDTI::constraints"),
            ("correct", "CDTI::correct"), ("update", "NLEPIB::update"))
GROUPS = (
    ("behaviour", ("mfront::",)),
    ("gradients", ("launchGradientsKernel",)),
    ("unknowns_derivatives", ("launchUnknownsDerivativesKernel",)),
    ("inner_forces", ("launchInnerForcesKernel",)),
    ("restriction_transpose", ("ElementRestriction::TAddMultTranspose",
                               "ElementRestriction::AddMultTranspose",
                               "ElementRestriction::MultTranspose")),
    ("restriction", ("ElementRestriction::Mult",)),
    ("update_copies", ("copyFieldView",)),
    ("scheme", ("launchCentralDifference",)),
    ("case", ("charpy::", "rolling::", "proto::")),
    ("vectors", ("mfem::Vector::", "mfem::internal::ExtractSubArray",
                 "mfem::internal::SetSubArray", "mfem::internal::BooleanAddMult",
                 "mfem::internal::reduction_kernel<mfem::Vector")),
)


def read_output(path):
    """times of a computation: steps, loop (s), first step (s), time per
    step (ms), sections (mean over the processes, s)"""
    v = {"sections": {}}
    for line in open(path, errors="replace"):
        m = re.match(r"time (\S+) s \| first step (\S+) s \| outputs (\S+) "
                     r"s \| per step (\S+) ms", line)
        if m:
            v["loop"], v["first"], v["per_step"] = (
                float(m[1]), float(m[2]), float(m[4]))
        m = re.match(r"steps (\d+)", line)
        if m:
            v["steps"] = int(m[1])
        f = [x.strip() for x in line.split("|")]
        for i, x in enumerate(f):
            if x.startswith("--> ") and len(f) > i + 4:
                try:
                    v["sections"].setdefault(x[4:], float(f[i + 3]))
                except ValueError:
                    pass
    return v


def phases(args):
    labels = args[:8]
    runs = [read_output(p) for p in args[8:]]
    runs = [r for r in runs if "loop" in r and "steps" in r]
    if not runs:
        sys.exit("no complete computation in " + " ".join(args[8:]))
    n = len(runs)

    def mean(f):
        return sum(f(r) for r in runs) / n
    steps = runs[0]["steps"]
    loop = mean(lambda r: 1e3 * r["loop"] / r["steps"])
    cells = [mean(lambda r, k=k: 1e3 * r["sections"].get(k, 0.) / r["steps"])
             for _, k in SECTIONS]
    values = [loop, mean(lambda r: r["per_step"])] + cells + [
        loop - sum(cells), mean(lambda r: 1e3 * r["first"])]
    print(",".join(labels + [str(n), str(steps)] +
                   [f"{x:.4f}" for x in values]))


def kernels(args):
    labels, path = args[:7], args[7]
    times = {g: 0. for g, _ in GROUPS}
    times["other"] = 0.
    steps = 0
    listed = False
    for line in open(path, errors="replace"):
        if line.startswith("kernels taking the most time"):
            listed = True
            continue
        f = line.split(None, 3)
        if not listed or len(f) < 4:
            continue
        try:
            count, time = int(f[0]), float(f[1])
        except ValueError:
            continue
        name = f[3]
        for g, patterns in GROUPS:
            if any(p in name for p in patterns):
                times[g] += time
                if g == "behaviour":
                    steps += count
                break
        else:
            times["other"] += time
    if steps == 0:
        sys.exit("no kernel of the behaviour in " + path)
    names = [g for g, _ in GROUPS] + ["other"]
    total = sum(times.values())
    print(",".join(labels + [str(steps)] + [f"{1e3 * total / steps:.4f}"] +
                   [f"{1e3 * times[g] / steps:.4f}" for g in names]))


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "header":
        if sys.argv[2] == "phases":
            print("code,case,nodes,architecture,layout,ordering,kind,source,"
                  "runs,steps,loop,per_step," +
                  ",".join(n for n, _ in SECTIONS) + ",other,first_step")
        else:
            print("code,case,nodes,layout,ordering,kind,source,steps,"
                  "kernels," + ",".join(g for g, _ in GROUPS) + ",other")
    elif len(sys.argv) > 10 and sys.argv[1] == "phases":
        phases(sys.argv[2:])
    elif len(sys.argv) == 10 and sys.argv[1] == "kernels":
        kernels(sys.argv[2:])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
