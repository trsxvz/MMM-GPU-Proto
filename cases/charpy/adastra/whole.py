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
- the time per step up to the first line of the history at or after step
  1000 (first step left out when its time is known: the measurements on a
  fixed number of steps are made on these steps), then over each tenth of
  the run, from the wall time of the lines of the history (smallest and
  largest of the ten values);
- the sections of the time step as sections.py (integration, residual,
  update: mean over the processes, and largest difference between the
  processes for the residual), to recognise a run in which a process is
  late.

A computation which did not reach its end (time limit, job cancelled;
it may have no line in series.txt) is listed with what its history holds:
last step written, wall time of the loop at this step, time per step along
the run.

Then the histories are compared line by line, the wall time left out:
the computations which wrote the same history bit for bit are listed
together, and one computation of each of these groups is compared with one
of each other group holding the same steps; if one history is shorter
(computation cut), its lines are compared with the first lines of the
other one. For histories which differ (other number of processes: the sums
over the processes are made in another order), the largest difference of a
column is given, relative to the largest value of this column.
"""
import glob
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
    """lines of a history: (fields without the wall time, wall time); a
    last line cut while it was written is left out"""
    rows = []
    if not os.path.exists(path):
        return rows
    columns = 0
    for line in open(path, errors="replace"):
        if line.startswith("#"):
            columns = len(line.split()) - 1
            continue
        f = line.split()
        if len(f) == columns and line.endswith("\n"):
            rows.append((f[:-1], float(f[-1])))
    return rows


def along(rows, first):
    """time per step (ms) up to the first line at or after step 1000, and
    smallest and largest times per step over the tenths of the lines"""
    if len(rows) < 2:
        return "-", "-"
    steps = [int(r[0][0]) for r in rows]
    k = next((i for i, n in enumerate(steps) if n >= 1000), len(rows) - 1)
    start = (f"{1e3 * (rows[k][1] - first) / (steps[k] - 1):.3f}"
             if first is not None else
             f"{1e3 * rows[k][1] / steps[k]:.3f} with the first step")
    if len(rows) <= 10:
        return start, "-"
    t = []
    for k in range(10):
        a = (len(rows) - 1) * k // 10
        b = (len(rows) - 1) * (k + 1) // 10
        t.append(1e3 * (rows[b][1] - rows[a][1]) / (steps[b] - steps[a]))
    return start, f"{min(t):.3f} to {max(t):.3f}"


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    print("| computation | processes | steps | wall (s) | loop (s) | "
          "initialisation and end (s) | ms per step | after the loop (s) | "
          "balance of the energies (relative) | ms per step up to step "
          "1000 | ms per step over the tenths of the run: smallest to "
          "largest | integrate, residual, update (ms per step) | residual: "
          "difference between the processes (ms per step) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    histories = []
    for d in sys.argv[1:]:
        job = os.path.basename(os.path.normpath(d))
        lines = [line.split() for line in open(os.path.join(d, "series.txt"))]
        names = [f[0] for f in lines if f]
        # computations without a line: cut with their job
        for h in sorted(glob.glob(os.path.join(d, "*.hist"))):
            name = os.path.basename(h)[:-5]
            f = name.split("-")
            if name not in names and len(f) > 2:
                lines.append([name, f[1], f[2], "-", "-", "cut", "nan", "-"])
        for fields in lines:
            if len(fields) < 7 or fields[0] == "warmup":
                continue
            name, mode, layout, _, np, status, wall = fields[:7]
            out = os.path.join(d, name + ".txt")
            if not os.path.exists(out):
                continue
            v = read_output(out)
            rows = history(os.path.join(d, name + ".hist"))
            if rows:
                histories.append((job, name, mode, layout,
                                  [r[0] for r in rows]))
            if "loop" not in v:
                start, tenths = along(rows, None)
                last = (f"not finished (status {status}): history up to "
                        f"step {rows[-1][0][0]}" if rows else
                        f"not finished (status {status}), no history")
                loop = f"{rows[-1][1]:.1f} at this step" if rows else "-"
                wall = "-" if wall == "nan" else f"{float(wall):.1f}"
                print(f"| {job}/{name} ({mode}, {layout}) | {np} | {last} | "
                      f"{wall} | {loop} | - | - | - | - | "
                      f"{start} | {tenths} | - | - |")
                continue
            start, tenths = along(rows, v["first"])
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
                  f"{start} | {tenths} | {cells} | {spread} |")
    print()
    # groups of computations which wrote the same history
    groups = []
    for h in histories:
        for g in groups:
            if g[0][4] == h[4]:
                g.append(h)
                break
        else:
            groups.append([h])
    for g in groups:
        if len(g) > 1:
            print(f"- the same history bit for bit ({len(g[0][4])} lines, "
                  "wall time left out): "
                  + ", ".join(f"{h[0]}/{h[1]}" for h in g))
    for i, ga in enumerate(groups):
        for gb in groups[i + 1:]:
            a, b = ga[0], gb[0]
            n = min(len(a[4]), len(b[4]))
            if n == 0 or a[4][n - 1][0] != b[4][n - 1][0]:
                continue
            first = next((k for k, (x, y) in enumerate(zip(a[4], b[4]))
                          if x != y), None)
            lines = (f"{n} lines" if len(a[4]) == len(b[4]) else
                     f"first {n} lines, up to step {a[4][n - 1][0]}, the "
                     f"histories holding {len(a[4])} and {len(b[4])} lines")
            result = "the same, bit for bit"
            if first is not None:
                x = [[float(v) for v in r] for r in a[4][:n]]
                y = [[float(v) for v in r] for r in b[4][:n]]
                largest = 0.
                for c in range(len(x[0])):
                    scale = max(abs(r[c]) for r in x + y)
                    if scale > 0:
                        largest = max(largest, max(
                            abs(p[c] - q[c]) for p, q in zip(x, y)) / scale)
                result = (f"different from line {first + 1} on, largest "
                          f"difference of a column {largest:.1e} of its "
                          "largest value")

            def names(g):
                return (f"{g[0][0]}/{g[0][1]}" + (
                    f" (and the {len(g) - 1} with the same history)"
                    if len(g) > 1 else ""))
            print(f"- histories of {names(ga)} and {names(gb)} "
                  f"({lines}, wall time left out): {result}")


if __name__ == "__main__":
    main()
