#!/usr/bin/env python3
"""Post-processings and rotations of the polycrystal on a GPU, from a trace
of rocprofv3 of one process (tables `--kernel-trace --marker-trace
--output-format csv`, see fm-chain/trace-ranks.sh).

usage: post-processings-trace.py <directory of the trace of a process>

Prints:
- the calls of the macroscopic stresses (`computeMacroscopicCauchyStress`)
  and of the post-processings (`common::post_processing_step`): number,
  total, first call (which computes the weights of the points), median of
  the following ones;
- the kernels of the rotations (gradients, tangent operator blocks,
  thermodynamic forces), of the behaviour, of the inner forces and of the
  sums over the points: number, total time, mean time;
- the kernels launched by one call of each section after the first one,
  with the memory copies to the host made during these calls."""
import bisect
import csv
import glob
import os
import re
import sys
from collections import defaultdict

d = sys.argv[1]


def table(suffix):
    rows = []
    for path in glob.glob(os.path.join(d, "**", "*" + suffix), recursive=True):
        with open(path) as f:
            rows += list(csv.DictReader(f))
    return rows


def name(kernel):
    """short name of a kernel of the rotations, of the sums or of the finite
    elements, None for the other kernels"""
    if "RotationExecutor" in kernel:
        m = re.search(r"_(rotate\w+)", kernel)
        return "rotation: " + (m.group(1) if m else "?")
    if "PointIntegrator" in kernel:
        return "behaviour"
    m = re.search(r"mfem_mgis::batch::internals::(\w+)", kernel)
    if m:
        return m.group(1)
    if "mfem_mgis" in kernel:
        return kernel[:80]
    return None


sections = defaultdict(list)
for r in table("marker_api_trace.csv"):
    sections[r["Function"]].append(
        (int(r["Start_Timestamp"]), int(r["End_Timestamp"])))
kernels = []
totals = defaultdict(lambda: [0, 0])
for r in table("kernel_trace.csv"):
    n = name(r["Kernel_Name"])
    if n is None:
        continue
    s, e = int(r["Start_Timestamp"]), int(r["End_Timestamp"])
    kernels.append((s, e, n))
    totals[n][0] += 1
    totals[n][1] += e - s
kernels.sort()
starts = [k[0] for k in kernels]
copies = sorted((int(r["Start_Timestamp"]), int(r["End_Timestamp"]))
                for r in table("memory_copy_trace.csv")
                if r["Direction"] == "MEMORY_COPY_DEVICE_TO_HOST")
copy_starts = [c[0] for c in copies]
print("sections: calls, total (s), first call (ms), median of the following "
      "ones (ms)")
for s in ("computeMacroscopicCauchyStress", "common::post_processing_step"):
    calls = sorted(sections.get(s, []))
    ms = [(e - b) * 1e-6 for b, e in calls]
    if not ms:
        print(f"  {s}: no call")
        continue
    others = sorted(ms[1:])
    median = others[len(others) // 2] if others else float("nan")
    print(f"  {s}: {len(ms)}, {sum(ms) * 1e-3:.3f}, {ms[0]:.2f}, "
          f"{median:.3f}")
print("kernels: number, total (s), mean (ms)")
for n, (c, t) in sorted(totals.items(), key=lambda x: -x[1][1]):
    print(f"  {c:6d} {t * 1e-9:9.4f} {t * 1e-6 / c:9.4f}  {n}")
for s in ("computeMacroscopicCauchyStress", "common::post_processing_step"):
    calls = sorted(sections.get(s, []))
    if len(calls) < 2:
        continue
    b, e = calls[len(calls) // 2]
    print(f"kernels of one call of {s} ({(e - b) * 1e-6:.3f} ms): start "
          "(ms), duration (ms)")
    i = bisect.bisect_left(starts, b)
    while i < len(kernels) and kernels[i][0] < e:
        ks, ke, n = kernels[i]
        print(f"  {(ks - b) * 1e-6:8.3f} {(ke - ks) * 1e-6:8.3f}  {n}")
        i += 1
    i = bisect.bisect_left(copy_starts, b)
    n = 0
    t = 0
    while i < len(copies) and copies[i][0] < e:
        n += 1
        t += copies[i][1] - copies[i][0]
        i += 1
    print(f"  copies from the device to the host: {n} ({t * 1e-6:.3f} ms)")
