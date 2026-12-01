#!/usr/bin/env python3
"""Times of the phases of computations of the polycrystal, for the
comparison of the layouts of the data at the integration points.

usage: layout-table.py <output of a computation>... [--kernels]

Each argument is the output of a computation (`<name>.txt` of
cases/measure-polycrystal-grains.sh, ending with the profiling table of
mfem-mgis). Prints, per computation, the mean over the processes of:
- the total (section `root`);
- the integration of the behaviour: `FPS::integrate` without the
  `NS::getJacobian` it holds (the elastic operator of NewtonK0, assembled
  once) and `PRED::integrate` (first integration of each time step);
- the tangent operator: the `NS::getJacobian` of `FPS::Mult`, with its
  number of calls;
- the linear solver, `MFEM::Mult(r,c)`;
- the Newton iterations and the iterations of the linear solver;
then the mean of each group of computations, a group being the
computations whose names only differ by their repetition (`-rep<i>`).

With --kernels, the files `kernels-<name>.txt` written next to the outputs
by fm-chain/layout-ab.slurm (fm-chain/kernels.py) are read too: time of the
kernel of the stiffness matrices and of the kernels of the behaviours
(`mfront::generic_parallel`), summed over the traced GPUs."""
import os
import re
import sys
from collections import defaultdict


ROW = re.compile(r"^ \|[ |]*?(?:\|--)?> (?P<name>.*?) *\| *(?P<calls>\d+) *\|"
                 r" *[\d.]+ *\| *(?P<mean>[\d.]+) *\|")


def sections(path):
    """calls and mean time of the sections of a profiling table, by path
    in its tree (`root/NLEP::solve/...`)"""
    out = {}
    stack = []
    for line in open(path, errors="replace"):
        m = ROW.match(line)
        if not m:
            continue
        # the position of the name gives its depth in the tree
        position = line.index("> ")
        while stack and stack[-1][0] >= position:
            stack.pop()
        stack.append((position, m.group("name")))
        out["/".join(n for _, n in stack)] = (int(m.group("calls")),
                                              float(m.group("mean")))
    return out


def find(s, suffix):
    """sum of the sections whose path ends with the suffix"""
    calls, time = 0, 0.0
    for k, (c, t) in s.items():
        if k.endswith(suffix):
            calls += c
            time += t
    return calls, time


def kernels(path):
    """time of the stiffness and behaviour kernels of a kernels-*.txt"""
    stiffness = behaviours = 0.0
    try:
        lines = open(path).read().split("kernels taking the most time")[1]
    except (OSError, IndexError):
        return None
    for line in lines.splitlines()[1:]:
        f = line.split(None, 3)
        if len(f) < 4:
            continue
        if "launchStiffnessMatricesKernel" in f[3]:
            stiffness += float(f[1])
        elif "mfront::generic_parallel" in f[3]:
            behaviours += float(f[1])
    return stiffness, behaviours


args = [a for a in sys.argv[1:] if not a.startswith("--")]
with_kernels = "--kernels" in sys.argv
header = ("computation total behaviour(FPS) behaviour(PRED) jacobians "
          "jacobian(s) K0(s) linear(s) newton linear_iterations")
if with_kernels:
    header += " stiffness_kernel(s) behaviour_kernels(s)"
print(header)
groups = defaultdict(list)
for path in args:
    s = sections(path)
    if not s:
        continue
    name = os.path.basename(path)
    name = re.sub(r"-r\d+-(gpu|cpu)-n\d+-.*$", r"-\1", name)
    total = s.get("root", (0, 0.0))[1]
    integrate = find(s, "FPS::Mult/FPS::integrate")[1]
    k0 = find(s, "FPS::integrate/NS::getJacobian")[1]
    pred = find(s, "PRED::integrate")[1]
    ncalls, jacobian = find(s, "FPS::Mult/NS::getJacobian")
    linear = find(s, "MFEM::Mult(r,c)")[1]
    text = open(path, errors="replace").read()
    newton = len(re.findall(r"\|\|r\|\|/\|\|r_0\|\|", text))
    iterations = sum(int(n) for n in re.findall(
        r": (\d+) iterations of the linear solver", text))
    row = [total, integrate - k0, pred, ncalls, jacobian, k0, linear, newton,
           iterations]
    if with_kernels:
        k = kernels(os.path.join(os.path.dirname(path),
                                 "kernels-" + re.sub(r"-(gpu|cpu)$", "", name)
                                 + ".txt"))
        row += list(k) if k else [float("nan"), float("nan")]
    print(name, " ".join(f"{v:.2f}" if isinstance(v, float) else str(v)
                         for v in row))
    groups[re.sub(r"-rep\d+", "", name)].append(row)
print()
for g, rows in groups.items():
    n = len(rows)
    means = [sum(r[i] for r in rows) / n for i in range(len(rows[0]))]
    print(f"mean of {n} {g}", " ".join(f"{v:.2f}" for v in means))
