#!/usr/bin/env python3
"""Tables of the computations of Manta and of the prototype run by
compare.slurm.

usage: tables.py [--windows <first>-<last>[,<first>-<last>...]]
                 <results directory>...

The directories are the ones of jobs of the same case and settings
(series.txt: one line per computation, `name code processes status wall
key=value...`; the outputs of the computations, <name>.txt, and the
histories of the prototype, <name>.hist). The computations are grouped by
kind (the name without `-round<i>`). Prints, in Markdown:

- the time per step of each kind (number of computations, mean, smallest
  and largest; first step; time of the loop over the steps, of the
  whole launch, from the command to its end (start of the processes,
  loading of the libraries, mesh, set up, loop, end of the program), and
  their difference, the start and the end of the program; norm of the
  displacements and deflection of the first computation, which the codes
  must share);
- the ratios between the kinds;
- with --windows, the time per step between two steps (wall time of the
  loop at these steps: lines `manta wall:` of Manta, histories of the
  computations `-windows` of the prototype);
- the sections of the step of the prototype (mean over the processes of
  its profile, per step);
- the time spent in the behaviour (computations `-timed`: calls per step,
  time per step and per call, mean over the processes);
- the stages and the main events of the log of PETSc of Manta
  (computations `-log` and `-stages`), per step.
"""
import os
import re
import sys
from collections import OrderedDict

SECTIONS = ("predict", "setup", "integrate", "residual", "accelerations",
            "constraints_time", "correct", "update")
EVENTS = ("KSPSolve", "PCSetUp", "PCApply", "MatLUFactorSym",
          "MatLUFactorNum", "MatSolve", "MatMatMultSym", "MatMatMultNum",
          "MatAssemblyBegin", "MatAssemblyEnd", "VecAssemblyBegin",
          "VecAssemblyEnd", "VecScatterBegin", "VecScatterEnd")


def number(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load(directories):
    """computations by kind"""
    kinds = OrderedDict()
    for directory in directories:
        path = os.path.join(directory, "series.txt")
        if not os.path.exists(path):
            continue
        for line in open(path):
            fields = line.split()
            if len(fields) < 5:
                continue
            run = {"name": fields[0], "code": fields[1],
                   "processes": int(fields[2]), "status": fields[3],
                   "wall": float(fields[4]), "directory": directory}
            for field in fields[5:]:
                key, _, value = field.partition("=")
                run[key] = value
            kind = re.sub(r"-round\d+$", "", run["name"])
            kinds.setdefault(kind, []).append(run)
    return kinds


def walls(run):
    """wall time of the loop by step"""
    result = {}
    output = os.path.join(run["directory"], run["name"] + ".txt")
    if run["code"] == "manta":
        for line in open(output, errors="replace"):
            if line.startswith("manta wall: "):
                step, wall = line.split()[2:4]
                result[int(step)] = float(wall)
        return result
    path = os.path.join(run["directory"], run["name"] + ".hist")
    if not os.path.exists(path):
        return result
    for line in open(path, errors="replace"):
        fields = line.split()
        if fields and not line.startswith("#"):
            result[int(float(fields[0]))] = float(fields[-1])
    return result


def petsc(run):
    """stages and events of the log of PETSc: name -> (seconds, count)"""
    stages, events = OrderedDict(), OrderedDict()
    output = os.path.join(run["directory"], run["name"] + ".txt")
    stage = None
    for line in open(output, errors="replace"):
        m = re.match(r"\s*(\d+):\s*(.*?):\s+([0-9.]+e[+-]\d+)\s+([0-9.]+)%",
                     line)
        if m:
            stages[m[2].strip()] = float(m[3])
            continue
        m = re.match(r"--- Event Stage (\d+): (.*)", line)
        if m:
            stage = m[2].strip()
            continue
        fields = line.split()
        if stage and len(fields) > 4 and fields[0] in EVENTS:
            seconds = number(fields[3])
            if seconds is not None:
                old = events.get(fields[0], (0.0, 0))
                events[fields[0]] = (old[0] + seconds,
                                     old[1] + int(float(fields[1])))
    return stages, events


def mean(values):
    return sum(values) / len(values)


def main():
    arguments = sys.argv[1:]
    windows = []
    if "--windows" in arguments:
        i = arguments.index("--windows")
        for window in arguments[i + 1].split(","):
            first, last = window.split("-")
            windows.append((int(first), int(last)))
        del arguments[i:i + 2]
    if not arguments:
        sys.exit(__doc__)
    kinds = load(arguments)
    per_step = OrderedDict()
    print("| computation | code | processes | runs | per step (ms) "
          "| smallest | largest | first step (s) | loop (s) | launch (s) "
          "| launch - loop (s) | steps | ‖u‖ | deflection (m) |")
    print("|" + "---|" * 14)
    for kind, runs in kinds.items():
        good = [r for r in runs if r["status"] == "0"
                and number(r.get("per_step")) is not None]
        if not good:
            states = ", ".join(r["status"] for r in runs)
            print(f"| {kind} | {runs[0]['code']} | {runs[0]['processes']} "
                  f"| 0 of {len(runs)} (status {states}) | | | | | | | | "
                  f"| | |")
            continue
        times = [float(r["per_step"]) for r in good]
        r = good[0]
        if not re.search(r"-(log|stages|timed|windows)$", kind):
            per_step[kind] = mean(times)
        print(f"| {kind} | {r['code']} | {r['processes']} | {len(good)} "
              f"| {mean(times):.4g} | {min(times):.4g} | {max(times):.4g} "
              f"| {mean([float(x['first']) for x in good]):.3g} "
              f"| {', '.join(format(float(x['time']), '.4g') for x in good)} "
              f"| {', '.join(format(x['wall'], '.4g') for x in good)} "
              f"| {', '.join(format(x['wall'] - float(x['time']), '.3g') for x in good)} "
              f"| {r.get('steps', '')} | {r.get('unorm', '')} "
              f"| {r.get('deflection', '')} |")
    names = list(per_step)
    if len(names) > 1:
        print("\nRatios of the times per step (line / column):\n")
        print("| | " + " | ".join(names) + " |")
        print("|" + "---|" * (1 + len(names)))
        for a in names:
            print(f"| {a} | " + " | ".join(
                f"{per_step[a] / per_step[b]:.3g}" for b in names) + " |")
    if windows:
        print("\nTime per step between two steps (ms):\n")
        print("| computation | runs | " + " | ".join(
            f"{a} to {b}" for a, b in windows) + " |")
        print("|" + "---|" * (2 + len(windows)))
        for kind, runs in kinds.items():
            if re.search(r"-(log|stages|timed)$", kind):
                continue
            cells, n = [], 0
            series = [w for w in (walls(r) for r in runs
                                  if r["status"] == "0") if w]
            if not series:
                continue
            for first, last in windows:
                values = [1e3 * (w[last] - w[first]) / (last - first)
                          for w in series if first in w and last in w]
                n = max(n, len(values))
                cells.append(f"{mean(values):.4g}" if values else "")
            print(f"| {kind} | {n} | " + " | ".join(cells) + " |")
    rows = [(kind, runs) for kind, runs in kinds.items()
            if runs[0]["code"] != "manta"
            and any(number(r.get("integrate")) is not None for r in runs)]
    if rows:
        print("\nSections of the step of the prototype (ms per step, mean "
              "over the processes):\n")
        print("| computation | " + " | ".join(SECTIONS) + " | sum |")
        print("|" + "---|" * (2 + len(SECTIONS)))
        for kind, runs in rows:
            good = [r for r in runs if r["status"] == "0"
                    and number(r.get("integrate")) is not None]
            if not good:
                continue
            cells, total = [], 0.0
            for section in SECTIONS:
                values = [1e3 * float(r[section]) / float(r["steps"])
                          for r in good if number(r.get(section)) is not None]
                if values:
                    total += mean(values)
                    cells.append(f"{mean(values):.4g}")
                else:
                    cells.append("")
            print(f"| {kind} | " + " | ".join(cells) + f" | {total:.4g} |")
    rows = [(kind, r) for kind, runs in kinds.items() for r in runs
            if number(r.get("behaviour_seconds")) is not None]
    if rows:
        print("\nTime spent in the behaviour (library libTimedBehaviour.so, "
              "mean over the processes):\n")
        print("| computation | calls per step | time per step (ms) "
              "| per call (ns) | step of this computation (ms) |")
        print("|---|---|---|---|---|")
        for kind, r in rows:
            steps = float(r["steps"])
            calls, seconds = float(r["behaviour_calls"]), float(
                r["behaviour_seconds"])
            print(f"| {r['name']} | {calls / steps:.0f} "
                  f"| {1e3 * seconds / r['processes'] / steps:.4g} "
                  f"| {1e9 * seconds / calls:.1f} "
                  f"| {float(r['per_step']):.4g} |")
    for kind, runs in kinds.items():
        if not re.search(r"-(log|stages)$", kind):
            continue
        for r in runs:
            if r["status"] != "0" or number(r.get("steps")) is None:
                continue
            steps = float(r["steps"])
            stages, events = petsc(r)
            if not stages:
                continue
            print(f"\nLog of PETSc of {r['name']} ({r['steps']} steps, "
                  f"loop {r.get('time', '')} s, {r['per_step']} ms per "
                  f"step): stages, mean over the processes, whole run\n")
            print("| stage | time (s) | per step (ms) |")
            print("|---|---|---|")
            for name, seconds in stages.items():
                print(f"| {name} | {seconds:.4g} "
                      f"| {1e3 * seconds / steps:.4g} |")
            print(f"| sum | {sum(stages.values()):.4g} "
                  f"| {1e3 * sum(stages.values()) / steps:.4g} |")
            if events:
                print("\n| event of PETSc (all stages) | calls | time (s) "
                      "| per step (ms) |")
                print("|---|---|---|---|")
                for name, (seconds, count) in events.items():
                    print(f"| {name} | {count} | {seconds:.4g} "
                          f"| {1e3 * seconds / steps:.4g} |")


if __name__ == "__main__":
    main()
