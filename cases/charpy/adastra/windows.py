#!/usr/bin/env python3
"""Time per step over windows of steps of computations of the cases of
explicit dynamics run by measure.slurm with a history (option
--output-period of the cases: the last column of a line of the history is
the wall time of the loop at this step).

usage: windows.py <first>-<last>[,<first>-<last>...] <results directory>...

For each computation of the directories which wrote a history (lines of
series.txt), one line (Markdown): mode, layout, ordering of the unknowns,
then the time per step (ms) between the two steps of each window, the
steps being lines of the history. The time of the outputs made inside a
window is in its time (0.1 ms per output at most in these cases).

Used to separate the steps of the Charpy impact test before and after the
impact of the striker (step 650 to 700 of the mesh refined three times):
the first ones are cheaper.
"""
import os
import sys


def history(path):
    """wall time of the lines of a history, by step"""
    walls = {}
    if not os.path.exists(path):
        return walls
    columns = 0
    for line in open(path, errors="replace"):
        if line.startswith("#"):
            columns = len(line.split()) - 1
            continue
        f = line.split()
        if len(f) == columns and line.endswith("\n"):
            walls[int(f[0])] = float(f[-1])
    return walls


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    windows = [tuple(int(x) for x in w.split("-"))
               for w in sys.argv[1].split(",")]
    print("| computation | mode | layout | ordering | "
          + " | ".join(f"steps {a} to {b} (ms per step)" for a, b in windows)
          + " |")
    print("|---|---|---|---|" + "---|" * len(windows))
    for d in sys.argv[2:]:
        job = os.path.basename(os.path.normpath(d))
        for line in open(os.path.join(d, "series.txt")):
            fields = line.split()
            if len(fields) < 7 or fields[0] == "warmup":
                continue
            name, mode, layout, ordering = fields[:4]
            walls = history(os.path.join(d, name + ".hist"))
            if not walls:
                continue
            cells = []
            for a, b in windows:
                if a in walls and b in walls:
                    cells.append(f"{1e3 * (walls[b] - walls[a]) / (b - a):.3f}")
                else:
                    cells.append("-")
            print(f"| {job}/{name} | {mode} | {layout} | {ordering} | "
                  + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
