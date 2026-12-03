#!/usr/bin/env python3
"""Two histories of a case of explicit dynamics (option --output-period of
cases/charpy and cases/rolling) compared bit for bit: all the columns but
the wall clock (`wall_time`), whose values are written with 17
significant digits, which give back the same doubles.

usage: same-histories.py <history> <other history>

Prints the number of lines and of columns compared, the number of lines
which differ, the first one, and the largest difference of each column
which differs, relative to the largest absolute value of the column. The
status is 0 if the two histories are the same bit for bit.
"""
import sys


def load(path):
    columns, rows = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                columns = line[1:].split()
            elif line.strip():
                rows.append(line.split())
    return columns, rows


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    (ca, ra), (cb, rb) = load(sys.argv[1]), load(sys.argv[2])
    if ca != cb or len(ra) != len(rb):
        print(f"different histories: {len(ra)} and {len(rb)} lines, "
              f"columns {'the same' if ca == cb else 'different'}")
        sys.exit(1)
    kept = [i for i, c in enumerate(ca) if c != "wall_time"]
    differ = [k for k, (x, y) in enumerate(zip(ra, rb))
              if any(float(x[i]) != float(y[i]) for i in kept)]
    print(f"{len(ra)} lines, {len(kept)} columns (wall clock apart): "
          + (f"{len(differ)} lines differ, the first one at step {ra[differ[0]][0]}"
             if differ else "the same bit for bit"))
    for i in kept:
        a = [float(r[i]) for r in ra]
        b = [float(r[i]) for r in rb]
        d = max(abs(x - y) for x, y in zip(a, b))
        if d:
            scale = max(abs(x) for x in a) or 1.0
            print(f"  {ca[i]}: largest difference {d / scale:.1e} of the "
                  f"largest value")
    sys.exit(1 if differ else 0)


if __name__ == "__main__":
    main()
