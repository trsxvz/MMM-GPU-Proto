#!/usr/bin/env python3
"""Compares the histories of two runs of the Charpy case as texts, the last
column (wall time) left out.

usage: compare-hist.py <directory> <directory> [<lines>]"""
import glob
import hashlib
import os
import sys

a, b = sys.argv[1:3]
n = int(sys.argv[3]) if len(sys.argv) > 3 else None


def content(f, lines=None):
    r = []
    for l in open(f):
        if l.startswith("#"):
            continue
        r.append(" ".join(l.split()[:-1]))
    if lines is not None:
        r = r[:lines]
    return r


for f in sorted(glob.glob(os.path.join(a, "*.hist"))):
    name = os.path.basename(f)
    g = os.path.join(b, name)
    if not os.path.exists(g):
        print("%s: no counterpart" % name)
        continue
    x = content(f, n)
    y = content(g, n)
    m = min(len(x), len(y))
    same = x[:m] == y[:m]
    print("%-34s %4d and %4d lines, %s on the first %d, md5 %s" % (
        name, len(x), len(y), "identical" if same else "DIFFERENT", m,
        hashlib.md5("\n".join(x[:m]).encode()).hexdigest()[:12]))
    if not same:
        for i in range(m):
            if x[i] != y[i]:
                print("  first difference at line %d:\n   %s\n   %s" % (
                    i + 1, x[i][:150], y[i][:150]))
                break
