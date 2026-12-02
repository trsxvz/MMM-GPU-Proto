"""Table of the computations of a file runs.log written by
cases/beam/adastra/fp-accelerations.slurm.
usage: table.py runs.log [prefix of the names]"""
import re
import sys

prefix = sys.argv[2] if len(sys.argv) > 2 else ""
print("| Computation | Status | Iterations | Resolutions (s) | Iterations per step | Norm of the solution |")
print("|---|---|---|---|---|---|")
for line in open(sys.argv[1]):
    m = re.match(r"\S+ \S+ job \d+: (\S+): status (\d+), ([\d.]+) s, solve (\S+) s, (.*)$", line.strip())
    if not m:
        continue
    name, status, elapsed, solve, rest = m.groups()
    if not name.startswith(prefix):
        continue
    hip = ", HIP error" if "HIP error" in rest else ""
    rest = rest.replace(", HIP error", "")
    m2 = re.match(r"([\d.]+) \| ([\d ]+) \| total (\d+)", rest)
    if m2:
        norm, steps, total = m2.groups()
        print(f"| `{name}` | {status} | {total} | {float(solve):.1f} | {steps.strip()} | {norm} |")
    else:
        status_text = {"124": "124 (stopped after the time limit)",
                       "134": "134 (signal)", "1": "1"}.get(status, status)
        print(f"| `{name}` | {status_text}{hip} | - | - | {rest} ({elapsed} s) | - |")
