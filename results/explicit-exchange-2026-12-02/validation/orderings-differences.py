#!/usr/bin/env python3
"""Differences between the histories of two orderings of the unknowns
(byNODES, byVDIM) of the short runs of the validation (directory `bitwise`
of the campaign on Adastra, files `<case>-<mode>-<layout>-<ordering>-
exchange.hist`).

usage: orderings-differences.py <directory of the histories>

For each case (charpy, rolling) and mode (cpu, gpu), with the data of the
points stored point by point: first line where the two histories differ,
and largest difference of a column of the histories, relative to the
largest value of this column (the wall time, last column, is left out).
"""
import os
import sys


def read(path):
    lines = open(path).read().split("\n")
    header = lines[0].split()[1:]
    rows = [[float(x) for x in line.split()][:-1]
            for line in lines[1:] if line.strip()]
    return header[:-1], rows


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    d = sys.argv[1]
    for case in ("charpy", "rolling"):
        for mode in ("cpu", "gpu"):
            name = f"{case}-{mode}-PointByPoint"
            header, a = read(os.path.join(d, name + "-byNODES-exchange.hist"))
            _, b = read(os.path.join(d, name + "-byVDIM-exchange.hist"))
            first = next((k + 1 for k, (p, q) in enumerate(zip(a, b))
                          if p != q), None)
            worst = (0., "-", 0)
            for c, column in enumerate(header):
                scale = max(abs(r[c]) for r in a + b)
                if scale == 0:
                    continue
                differences = [abs(p[c] - q[c]) / scale
                               for p, q in zip(a, b)]
                m = max(differences)
                if m > worst[0]:
                    worst = (m, column, differences.index(m) + 1)
            print(f"{case}, {mode}: {len(a)} lines, first different line "
                  f"{first}, largest difference of a column relative to "
                  f"its largest value {worst[0]:.1e} ({worst[1]}, line "
                  f"{worst[2]})")


if __name__ == "__main__":
    main()
