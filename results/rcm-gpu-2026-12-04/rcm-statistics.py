#!/usr/bin/env python3
"""Statistics of the numbering of the unknowns of the linear systems on the
GPUs (README.md): native numbering against the reverse Cuthill-McKee
numbering (rcm), computations alternated in the same allocation.

usage: rcm-statistics.py beam <runs directory>...
       rcm-statistics.py poly <runs directory>...

beam: the directories of beam-rcm.slurm (series.txt and the outputs of the
computations), the configuration being the name of the directory without
its job; poly: the directories of poly-rcm.slurm (series.txt, rcm.txt and
the outputs), the configurations A and B. The warm-up computations are left
out.

For each configuration and numbering: the number of runs, the mean of the
loop over the steps (NLEP::solve, mean over the processes) with its
smallest and largest value, its breakdown (implicit-sections.py of
results/manta-layout-2026-12-04: integration of the behaviours, assembly,
linear solves with the setups of BoomerAMG, other), the Krylov iterations
(sum over the Newton corrections), the time per Krylov iteration
(MFEM::Mult(r,c), the resolutions of the Newton corrections, divided by
these iterations: setups of BoomerAMG included), the Newton iterations,
and the time of the computation of the numbering (maximum over the
processes); then the ratios rcm / native of the means, with the smallest
and the largest ratio of the two computations of a round (rcm and native
run one after the other on the same nodes); then each computation.
"""
import importlib.util
import pathlib
import re
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "implicit_sections", HERE / "implicit-sections.py")
implicit_sections = importlib.util.module_from_spec(spec)
spec.loader.exec_module(implicit_sections)

KEYS = ("loop", "integration", "assembly", "solve", "other")


def mult(path):
    """time of the resolutions of the Newton corrections, MFEM::Mult(r,c)
    (mean over the processes, summed over its places in the tree)"""
    return sum(v for _, n, v in implicit_sections.read(path)
               if n == "MFEM::Mult(r,c)")


def complete(b, path):
    b["mult"] = mult(path)
    b["per_iteration"] = (1000 * b["mult"] / b["krylov"]
                          if b["krylov"] else 0.0)
    return b


def beam_runs(directory):
    runs = []
    configuration = re.sub(r"-\d+$", "", directory.name)
    for line in open(directory / "series.txt"):
        f = line.split()
        name = f[0]
        if name.startswith("warmup"):
            continue
        values = dict(x.split("=", 1) for x in f[1:] if "=" in x)
        if values.get("status") != "0":
            print(f"warning: {directory.name}/{name}: status "
                  f"{values.get('status')}, left out", file=sys.stderr)
            continue
        numbering, _, r = name.partition("-round")
        path = directory / f"{name}.txt"
        b = implicit_sections.breakdown(path)
        b.update({"configuration": configuration, "numbering": numbering,
                  "round": (directory.name, int(r)),
                  "krylov": int(values.get("linear_iterations", 0)),
                  "newton": int(values.get("total", 0)),
                  "norm": values.get("unorm", "-"),
                  "steps": values.get("iterations", "-"),
                  "setup": float(values["rcm_setup"])
                  if "rcm_setup" in values else None})
        runs.append(complete(b, path))
    return runs


def poly_runs(directory):
    runs = []
    setups = {}
    if (directory / "rcm.txt").exists():
        for line in open(directory / "rcm.txt"):
            m = re.match(r"(\S+) numbering rcm: setup (\S+) s", line)
            if m:
                setups[m.group(1)] = float(m.group(2))
    for line in open(directory / "series.txt"):
        f = line.split()
        label = f[0]
        m = re.match(r"g\d+c-\S+?-([AB])-(native|rcm)-\S+-rep(\d+)$", label)
        if not m:
            continue
        if f[4] != "0":
            print(f"warning: {label}: status {f[4]}, left out",
                  file=sys.stderr)
            continue
        path = directory / f"{label}-r0-gpu-n{f[2]}-best.txt"
        b = implicit_sections.breakdown(path)
        b.update({"configuration": m.group(1), "numbering": m.group(2),
                  "round": (directory.name, int(m.group(3))),
                  "krylov": int(f[20]) if f[20] != "-" else 0,
                  "newton": int(f[10]), "resolutions": int(f[9]),
                  "stress": float(f[7]), "setup": setups.get(label)})
        runs.append(complete(b, path))
    return runs


def main():
    kind = sys.argv[1]
    runs = []
    for d in sys.argv[2:]:
        d = pathlib.Path(d)
        runs += beam_runs(d) if kind == "beam" else poly_runs(d)
    configurations = []
    for r in runs:
        if r["configuration"] not in configurations:
            configurations.append(r["configuration"])
    print("| configuration | numbering | runs | loop | smallest | largest | "
          "integration | assembly | linear solves | other | Krylov "
          "iterations (range) | ms per Krylov iteration | Newton iterations "
          "| numbering setup (s) |")
    print("|---" * 14 + "|")
    for c in configurations:
        for numbering in ("native", "rcm"):
            rs = [r for r in runs if (r["configuration"], r["numbering"]) ==
                  (c, numbering)]
            if not rs:
                continue
            loops = [r["loop"] for r in rs]
            krylov = [r["krylov"] for r in rs]
            newton = sorted({r["newton"] for r in rs})
            setups = [r["setup"] for r in rs if r["setup"] is not None]
            setup = (f"{statistics.mean(setups):.2f} ({min(setups):.2f}-"
                     f"{max(setups):.2f})" if setups else "-")
            print(f"| {c} | {numbering} | {len(rs)} | "
                  f"{statistics.mean(loops):.2f} | {min(loops):.2f} | "
                  f"{max(loops):.2f} | " +
                  " | ".join(f"{statistics.mean(r[k] for r in rs):.2f}"
                             for k in KEYS[1:]) +
                  f" | {statistics.mean(krylov):.0f} ({min(krylov)}-"
                  f"{max(krylov)}) | "
                  f"{statistics.mean(r['per_iteration'] for r in rs):.2f} | "
                  f"{', '.join(map(str, newton))} | {setup} |")
    print()
    print("ratios rcm / native: ratio of the means (smallest and largest "
          "ratio of the two computations of a round)")
    print()
    print("| configuration | rounds | " + " | ".join(KEYS) +
          " | Krylov iterations | ms per Krylov iteration |")
    print("|---" * (len(KEYS) + 4) + "|")
    for c in configurations:
        native = {r["round"]: r for r in runs
                  if (r["configuration"], r["numbering"]) == (c, "native")}
        rcm = {r["round"]: r for r in runs
               if (r["configuration"], r["numbering"]) == (c, "rcm")}
        rounds = sorted(set(native) & set(rcm))
        if not rounds:
            continue
        cells = []
        for k in KEYS + ("krylov", "per_iteration"):
            a = statistics.mean(rcm[i][k] for i in rounds)
            b = statistics.mean(native[i][k] for i in rounds)
            paired = [rcm[i][k] / native[i][k] for i in rounds
                      if native[i][k] != 0]
            cells.append(f"{a / b:.3f} ({min(paired):.3f}-{max(paired):.3f})"
                         if b != 0 and paired else "-")
        print(f"| {c} | {len(rounds)} | " + " | ".join(cells) + " |")
    print()
    print("computations:")
    for r in runs:
        extra = (f"norm {r['norm']}, Newton per step {r['steps']}"
                 if kind == "beam" else
                 f"axial stress {r['stress']!r}, resolutions "
                 f"{r['resolutions']}")
        setup = (f", setup {r['setup']:.3f}" if r["setup"] is not None
                 else "")
        print(f"  {r['configuration']} {r['numbering']} {r['round'][0]} "
              f"round {r['round'][1]}: loop {r['loop']:.2f}, assembly "
              f"{r['assembly']:.2f}, solves {r['solve']:.2f}, Krylov "
              f"{r['krylov']}, {r['per_iteration']:.2f} ms per iteration, "
              f"Newton {r['newton']}, {extra}{setup}")
    if kind == "poly":
        print()
        for c in configurations:
            rs = [r for r in runs if r["configuration"] == c]
            s = [r["stress"] for r in rs]
            ref = statistics.mean(r["stress"] for r in rs
                                  if r["numbering"] == "native")
            print(f"{c}: final axial stresses within "
                  f"{max(abs(x - ref) for x in s) / abs(ref):.2e} of the "
                  f"mean of native (relative); all runs within "
                  f"{(max(s) - min(s)) / abs(ref):.2e} of each other; "
                  f"native runs within "
                  f"{(max(x['stress'] for x in rs if x['numbering'] == 'native') - min(x['stress'] for x in rs if x['numbering'] == 'native')) / abs(ref):.2e}")


if __name__ == "__main__":
    main()
