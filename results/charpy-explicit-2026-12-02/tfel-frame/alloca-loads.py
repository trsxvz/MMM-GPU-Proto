#!/usr/bin/env python3
"""Loads from an alloca of a kernel (LLVM IR of one function): offsets and
context.

usage: alloca-loads.py <kernel.ll>"""
import re
import sys

t = open(sys.argv[1]).read()
lines = t.split('\n')
defs = {}
for l in lines:
    m = re.match(r"\s+(%[\w.]+) = (.*)", l)
    if m:
        defs[m.group(1)] = m.group(2)
alloca = [n for n, r in defs.items() if r.startswith('alloca')][0]
offsets = {alloca: 0}
changed = True
while changed:
    changed = False
    for name, rhs in defs.items():
        if name in offsets:
            continue
        m = re.match(r"getelementptr inbounds i8, ptr (?:addrspace\(\d\) )?(%[\w.]+), (?:i32|i64) (\d+)$", rhs)
        if m and m.group(1) in offsets:
            offsets[name] = offsets[m.group(1)] + int(m.group(2))
            changed = True
            continue
        m = re.match(r"addrspacecast ptr addrspace\(\d\) (%[\w.]+) to ptr", rhs)
        if m and m.group(1) in offsets:
            offsets[name] = offsets[m.group(1)]
            changed = True
print("alloca", alloca, "-", len(offsets), "pointers with a constant offset")
block = None
for k, l in enumerate(lines):
    m = re.match(r"^(\d+):", l)
    if m:
        block = m.group(1)
    if "= load " in l:
        m = re.search(r"= load (\S+), ptr (?:addrspace\(\d\) )?(%[\w.]+)", l)
        if m and m.group(2) in offsets:
            print("  line %5d block %-6s load %-7s at offset %4d" % (
                k + 1, block, m.group(1).rstrip(','), offsets[m.group(2)]))
stores = {}
for l in lines:
    m = re.match(r"\s+store (\S+) [^,]+, ptr (?:addrspace\(\d\) )?(%[\w.]+)", l)
    if m and m.group(2) in offsets:
        stores[offsets[m.group(2)]] = stores.get(offsets[m.group(2)], 0) + 1
print("stores per offset:", sorted(stores.items()))
