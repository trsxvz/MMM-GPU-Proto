#!/usr/bin/env python3
"""Compares the results printed in the series.txt of two runs of the Charpy
case (the fields which are not times).

usage: compare-series.py <directory> <directory>"""
import os
import sys

TIMES = ("time", "first", "per_step", "predict", "setup", "integrate",
         "residual", "accelerations", "constraints_time", "correct", "update",
         "reductions", "output", "wall")


def read(d):
    r = {}
    for l in open(os.path.join(d, "series.txt")):
        w = l.split()
        if len(w) < 8 or w[5] != "0":
            continue
        fields = [x for x in w[7:] if "=" in x and
                  x.split("=")[0] not in TIMES]
        r.setdefault(w[0], " ".join(fields))
    return r


a, b = read(sys.argv[1]), read(sys.argv[2])
for k in sorted(a):
    if k not in b:
        print("%-32s no counterpart" % k)
        continue
    print("%-32s %s" % (k, "same results" if a[k] == b[k] else "DIFFERENT"))
    if a[k] != b[k]:
        print("  ", a[k][:300])
        print("  ", b[k][:300])
k = sorted(a)[-1]
print(a[k][:400])
