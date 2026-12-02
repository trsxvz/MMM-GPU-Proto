#!/usr/bin/env python3
"""Uses of the allocas of a kernel (LLVM IR of one function): pointers
derived from each alloca, accesses with a variable index, stores of these
pointers.

usage: alloca-uses.py <kernel.ll>"""
import re
import sys

t = open(sys.argv[1]).read()
lines = t.split('\n')
defs = {}
for l in lines:
    m = re.match(r"\s+(%[\w.]+) = (.*)", l)
    if m:
        defs[m.group(1)] = m.group(2)
for alloca in [n for n, r in defs.items() if r.startswith('alloca')]:
    print("alloca", alloca, defs[alloca][:100])
    derived = {alloca}
    changed = True
    while changed:
        changed = False
        for name, rhs in defs.items():
            if name in derived:
                continue
            if re.match(r"(getelementptr|phi ptr|select|addrspacecast|bitcast)",
                        rhs):
                if set(re.findall(r"%[\w.]+", rhs)) & derived:
                    derived.add(name)
                    changed = True
    print("  ", len(derived), "pointers derived from it")
    var = [(n, defs[n]) for n in derived
           if n in defs and defs[n].startswith('getelementptr')
           and re.search(r"(i32|i64) %", defs[n])]
    print("  ", len(var), "GEPs with a variable index:")
    for n, r in var[:10]:
        print("     ", n, "=", r[:140])
    phis = [(n, defs[n]) for n in derived
            if n in defs and (defs[n].startswith('phi') or
                              defs[n].startswith('select'))]
    print("  ", len(phis), "phis or selects of pointers:")
    for n, r in phis[:6]:
        print("     ", n, "=", r[:140])
    loads = 0
    stores = 0
    stored = []
    for l in lines:
        if "= load " in l:
            m = re.search(r"ptr (?:addrspace\(\d\) )?(%[\w.]+)", l)
            if m and m.group(1) in derived:
                loads += 1
        elif re.match(r"\s+store ", l):
            ops = re.findall(r"(%[\w.]+)", l)
            m = re.match(r"\s+store (\S+) (\S+), ptr (?:addrspace\(\d\) )?(%[\w.]+)", l)
            if m:
                if m.group(3) in derived:
                    stores += 1
                if m.group(2).rstrip(',') in derived:
                    stored.append(l.strip()[:120])
    print("   loads:", loads, "stores:", stores)
    print("   stores of a derived pointer:", len(stored))
    for l in stored[:5]:
        print("     ", l)
    other = [l.strip()[:130] for l in lines
             if re.search(r"call .*\(", l) and
             (set(re.findall(r"%[\w.]+", l)) & derived) and
             "lifetime" not in l]
    print("   calls taking a derived pointer:", len(other))
    for l in other[:5]:
        print("     ", l)
