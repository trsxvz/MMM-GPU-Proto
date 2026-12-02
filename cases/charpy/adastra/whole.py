#!/usr/bin/env python3
"""Whole simulations of the cases of explicit dynamics (Charpy impact test,
rolling of a billet) run by measure.slurm: times, balance of the energies,
time per step along the run, comparison of the histories.

usage: whole.py <results directory>...

For each computation of the directories (lines of series.txt), prints
(Markdown):

- the number of steps, the wall time of the computation (launch, mesh,
  partition, lumped mass, critical time step, loop, end), the time of the
  loop over the steps, their difference (initialisation and end), the time
  per step (ms, without the first step nor the outputs), the time after
  the loop;
- the balance of the energies written by the program, relative to the
  largest of the kinetic energy, of the internal work and of the work of
  the constraints;
- the time per step over each tenth of the run, from the wall time of the
  lines of the history (smallest and largest of the ten values);
- the sections of the time step as sections.py (integration, residual,
  update: mean over the processes, and largest difference between the
  processes for the residual), to recognise a run in which a process is
  late.

Then the histories of the computations of the same case which ran the
same steps are compared line by line, the wall time left out.
"""
import os
import re
import sys


def read_output(path):
    v = {}
    sections = {}
    for line in open(path, errors="replace"):
        m = re.match(r"time (\S+) s \| first step (\S+) s \| outputs (\S+) "
                     r"s \| per step (\S+) ms(?: \| after the loop (\S+) s)?",
                     line)
        if m:
            v["loop"], v["first"], v["outputs"], v["per_step"] = (
                float(m[1]), float(m[2]), float(m[3]), float(m[4]))
            v["after"] = float(m[5]) if m[5] else 0.
        m = re.match(r"steps (\d+)", line)
        if m:
            v["steps"] = int(m[1])
        m = re.match(r"kinetic energy (\S+) J \| internal work (\S+) J \| "
                     r"constraints work (\S+) J \| balance (\S+) J", line)
        if m:
            e = [float(x) for x in m.groups()]
            v["balance"] = e[3]
            v["scale"] = max(abs(x) for x in e[:3])
        f = [x.strip() for x in line.split("|")]
        for i, x in enumerate(f):
            if x.startswith("--> ") and len(f) > i + 4:
                try:
                    sections.setdefault(x[4:], (float(f[i + 2]),
                                                float(f[i + 3]),
                                                float(f[i + 4])))
                except ValueError:
                    pass
    v["sections"] = sections
    return v


def history(path):
    """lines of a history: (fields without the wall time, wall time)"""
    rows = []
    if not os.path.exists(path):
        return rows
    for line in open(path, errors="replace"):
        if line.startswith("#"):
            continue
        f = line.split()
        rows.append((f[:-1], float(f[-1])))
    return rows


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    print("| computation | processes | steps | wall (s) | loop (s) | "
          "initialisation and end (s) | ms per step | after the loop (s) | "
          "balance of the energies (relative) | ms per step over the "
          "tenths of the run: smallest to largest | integrate, residual, "
          "update (ms per step) | residual: difference between the "
          "processes (ms per step) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    histories = []
    for d in sys.argv[1:]:
        job = os.path.basename(os.path.normpath(d))
        for line in open(os.path.join(d, "series.txt")):
            fields = line.split()
            if len(fields) < 8 or fields[0] == "warmup":
                continue
            name, mode, layout, _, np, status, wall = fields[:7]
            out = os.path.join(d, name + ".txt")
            if not os.path.exists(out):
                continue
            v = read_output(out)
            if "loop" not in v:
                print(f"| {job}/{name} | {np} | status {status}: not "
                      "finished | | | | | | | | | |")
                continue
            rows = history(os.path.join(d, name + ".hist"))
            tenths = "-"
            if len(rows) > 10:
                steps = [int(r[0][0]) for r in rows]
                t = []
                for k in range(10):
                    a = (len(rows) - 1) * k // 10
                    b = (len(rows) - 1) * (k + 1) // 10
                    t.append(1e3 * (rows[b][1] - rows[a][1]) /
                             (steps[b] - steps[a]))
                tenths = f"{min(t):.3f} to {max(t):.3f}"
                histories.append((job, name, mode, layout,
                                  [r[0] for r in rows]))
            s = v["sections"]
            n = v["steps"]
            cells = "-"
            spread = "-"
            if "CDTI::integrate" in s:
                cells = ", ".join(f"{1e3 * s[k][1] / n:.3f}" for k in
                                  ("CDTI::integrate", "CDTI::residual",
                                   "NLEPIB::update") if k in s)
                r = s.get("CDTI::residual")
                if r:
                    spread = f"{1e3 * (r[2] - r[0]) / n:.3f}"
            balance = "-"
            if "balance" in v and v["scale"] > 0:
                balance = f"{v['balance'] / v['scale']:.1e}"
            print(f"| {job}/{name} ({mode}, {layout}) | {np} | {n} | "
                  f"{float(wall):.1f} | {v['loop']:.1f} | "
                  f"{float(wall) - v['loop'] - v['after']:.1f} | "
                  f"{v['per_step']:.4f} | {v['after']:.3f} | {balance} | "
                  f"{tenths} | {cells} | {spread} |")
    print()
    for i, a in enumerate(histories):
        for b in histories[i + 1:]:
            if len(a[4]) != len(b[4]) or a[4][-1][0] != b[4][-1][0]:
                continue
            same = a[4] == b[4]
            first = next((k for k, (x, y) in enumerate(zip(a[4], b[4]))
                          if x != y), None)
            print(f"- histories of {a[0]}/{a[1]} and {b[0]}/{b[1]} "
                  f"({len(a[4])} lines, wall time left out): "
                  + ("the same, bit for bit" if same else
                     f"different from line {first + 1} on"))


if __name__ == "__main__":
    main()
