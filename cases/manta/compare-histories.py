#!/usr/bin/env python3
"""Histories of the Charpy impact test computed by Manta and by the
prototype.

usage: compare-histories.py <reference> <name>=<history>... [--samples n]

The histories are the ones written by the Charpy program of Manta with the
local modifications of README.md (`history.txt`) and by the case of the
prototype (option --output-period of cases/charpy): one line every few
steps, with named columns. The quantities compared are the ones the two
codes write: deflection, force of the striker and of the supports along y,
kinetic energy, momentum along y.

Prints `n` lines equally spaced of all the histories (default 10), then,
for each history, its differences to the reference over the common lines
(same steps and times; otherwise the history is interpolated in time at
the times of the reference): the largest
and the mean absolute difference of each quantity, relative to the largest
absolute value of the quantity in the reference.
"""
import sys

QUANTITIES = (("deflection", "deflection (mm)", 1e3),
              ("striker_force_y", "striker force (kN)", 1e-3),
              ("supports_force_y", "supports force (kN)", 1e-3),
              ("kinetic_energy", "kinetic energy (J)", 1.0),
              ("momentum_y", "momentum (kg m/s)", 1.0))


def load(path):
    columns, rows = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                columns = line[1:].split()
            elif line.strip():
                values = line.split()
                if len(values) == len(columns):
                    rows.append([float(x) for x in values])
    return {name: [r[i] for r in rows] for i, name in enumerate(columns)}


def interpolate(t, times, values):
    """linear interpolation of a history at the time t"""
    if t <= times[0]:
        return values[0]
    for i in range(1, len(times)):
        if t <= times[i]:
            w = (t - times[i - 1]) / (times[i] - times[i - 1])
            return (1 - w) * values[i - 1] + w * values[i]
    return values[-1]


def main():
    arguments = sys.argv[1:]
    samples = 10
    if "--samples" in arguments:
        i = arguments.index("--samples")
        samples = int(arguments[i + 1])
        del arguments[i:i + 2]
    if len(arguments) < 2:
        sys.exit(__doc__)
    names, histories = [], []
    for argument in arguments:
        name, _, path = argument.rpartition("=")
        names.append(name or "reference")
        histories.append(load(path))
    reference = histories[0]
    n = len(reference["step"])
    print(f"{names[0]}: {n} lines, steps {int(reference['step'][0])} to "
          f"{int(reference['step'][-1])}, end {reference['time'][-1]:.6e} s")
    for name, h in zip(names[1:], histories[1:]):
        print(f"{name}: {len(h['step'])} lines, steps {int(h['step'][0])} to "
              f"{int(h['step'][-1])}, end {h['time'][-1]:.6e} s")
    for key, title, factor in QUANTITIES:
        print(f"\n{title}\n\n| step | t (ms) | " + " | ".join(names) + " |")
        print("|" + "---|" * (2 + len(names)))
        for k in range(1, samples + 1):
            i = min(n - 1, k * n // samples - 1)
            step, t = reference["step"][i], reference["time"][i]
            cells = []
            for h in histories:
                if step in h["step"]:
                    cells.append(f"{factor * h[key][h['step'].index(step)]:.5g}")
                elif t <= h["time"][-1]:
                    cells.append(
                        f"{factor * interpolate(t, h['time'], h[key]):.5g}*")
                else:
                    cells.append("")
            print(f"| {int(step)} | {1e3 * t:.4f} | " + " | ".join(cells)
                  + " |")
    print("\nDifferences to " + names[0] + ", relative to the largest "
          "absolute value of the quantity in it (largest, mean):\n")
    print("| | lines | " + " | ".join(q[0] for q in QUANTITIES) + " |")
    print("|" + "---|" * (2 + len(QUANTITIES)))
    for name, h in zip(names[1:], histories[1:]):
        end = h["time"][-1] * (1 + 1e-12)
        lines = [i for i in range(n) if reference["time"][i] <= end]
        # same steps: the lines of the reference are lines of the history
        index = {step: j for j, step in enumerate(h["step"])}
        same = all(reference["step"][i] in index and
                   abs(h["time"][index[reference["step"][i]]]
                       - reference["time"][i]) <= 1e-12 * end for i in lines)
        cells = []
        for key, _, _ in QUANTITIES:
            scale = max(abs(reference[key][i]) for i in lines) or 1.0
            if same:
                d = [abs(reference[key][i]
                         - h[key][index[reference["step"][i]]])
                     for i in lines]
            else:
                d = [abs(reference[key][i]
                         - interpolate(reference["time"][i], h["time"],
                                       h[key])) for i in lines]
            cells.append(f"{max(d) / scale:.1e}, {sum(d) / len(d) / scale:.1e}")
        print(f"| {name} ({'same steps' if same else 'interpolated'}) "
              f"| {len(lines)} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
