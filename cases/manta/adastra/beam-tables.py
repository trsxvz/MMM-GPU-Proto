#!/usr/bin/env python3
"""Tables of the computations of the beam of beam-compare.slurm: for each
configuration (name of the run without its round), the loop over the
steps and its phases, mean over the computations (min and max of the loop),
in seconds:

- assembly with the behaviour: the residuals and the matrices (element
  loop of Manta; for the prototype, prediction operator, residuals,
  tangent operators, integration of the behaviours at the new estimates,
  copy of the matrices of hypre for a solver of PETSc);
- of which behaviour: time spent in the function of the behaviour, mean
  over the processes, from the computations which time it (suffix -timed
  of the same code on the cores, given in a second table; the computations
  of the prototype on the cores with a Newton use the one of `petsc`); on
  the GPUs, the integration by batches with the gradients
  (NS::processNewUnknownsEstimate, FPS::integrate for NewtonK0);
- solve: the resolutions of the linear systems, preconditioners included;
- other: the loop less the phases.

For NewtonK0 (k0), the assembly of K0 is nested in the integration of the
first step: the loop less the solves is given as assembly.

usage: beam-tables.py <series.txt>...
"""
import re
import statistics
import sys


def parse(paths):
    rows = []
    for path in paths:
        for line in open(path):
            f = line.split()
            if len(f) < 5:
                continue
            values = dict(kv.split("=", 1) for kv in f[5:] if "=" in kv)
            values["name"] = re.sub(r"-(round\d+|once)$", "", f[0])
            values["code"] = f[1]
            values["processes"] = int(f[2])
            values["status"] = f[3]
            values["source"] = path
            rows.append(values)
    return rows


def g(v, k):
    return float(v.get(k, 0) or 0)


def phases(v, behaviour):
    """loop, behaviour (None if not measured), assembly with the behaviour,
    solve, other"""
    loop = g(v, "loop")
    if v["code"] == "manta":
        assembly = g(v, "prediction_assembly") + g(v, "assembly")
        solve = g(v, "prediction_solve") + g(v, "solve")
        return loop, behaviour, assembly, solve, loop - assembly - solve
    solve = g(v, "PRED::solve") + g(v, "MFEM::Mult(r,c)")
    if "FPS::Mult" in v:
        # NewtonK0: the assembly of K0 is nested in the integration of the
        # first step, the rest of the loop is given as assembly
        b = g(v, "FPS::integrate") if v["code"] == "prototype-gpu" else None
        return loop, b, loop - solve, solve, 0.0
    assembly = sum(g(v, k) for k in (
        "PRED::integrate", "PRED::forms", "PRED::assemble",
        "NS::processNewUnknownsEstimate", "NS::computeResidual",
        "NS::getJacobian", "NS::setLinearSolverOperator"))
    other = loop - assembly - solve
    if v["code"] == "prototype-gpu":
        behaviour = g(v, "NS::processNewUnknownsEstimate")
    return loop, behaviour, assembly, solve, other


def main(paths):
    rows = [r for r in parse(paths) if r["status"] == "0"]
    # time spent in the behaviour per process, from the timed computations
    timed = {}
    for r in rows:
        if r["name"].endswith("-timed") and "behaviour_seconds" in r:
            base = r["name"][:-len("-timed")]
            timed.setdefault(base, []).append(
                g(r, "behaviour_seconds") / r["processes"])
    names = []
    for r in rows:
        if r["name"] not in names and not r["name"].endswith("-timed"):
            names.append(r["name"])
    print("| configuration | runs | loop (s) | min-max | per step (ms) | "
          "assembly with the behaviour | of which behaviour | solve | other "
          "| Newton it. | solves | Krylov it. | norm |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for n in names:
        sel = [r for r in rows if r["name"] == n]
        b = statistics.mean(timed[n]) if n in timed else None
        if b is None and n in ("petsc-hypre-format", "pcg-amg", "cg-amg") \
                and "petsc" in timed:
            b = statistics.mean(timed["petsc"])
        ps = [phases(r, b) for r in sel]

        def mean(i):
            vals = [p[i] for p in ps if p[i] is not None]
            return f"{statistics.mean(vals):.2f}" if vals else ""
        loops = [p[0] for p in ps]
        steps = len(sel[0].get("iterations", "").split(",")) or 1
        solves = sel[0].get("ksp_solves", "")
        krylov = sel[0].get("ksp_iterations",
                            sel[0].get("linear_iterations", ""))
        print(f"| {n} | {len(sel)} | {statistics.mean(loops):.2f} | "
              f"{min(loops):.2f}-{max(loops):.2f} | "
              f"{1e3 * statistics.mean(loops) / steps:.0f} | {mean(2)} | "
              f"{mean(1)} | {mean(3)} | {mean(4)} | "
              f"{sel[0].get('total', '')} ({sel[0].get('iterations', '')}) | "
              f"{solves} | {krylov} | {sel[0].get('unorm', '')} |")
    # the computations which time the behaviour
    print()
    print("| timed computation | runs | loop (s) | calls of the behaviour | "
          "time in the behaviour per process (s) |")
    print("|---|---|---|---|---|")
    for n in sorted({r["name"] for r in rows if r["name"].endswith("-timed")}):
        sel = [r for r in rows if r["name"] == n]
        base = n[:-len("-timed")]
        per_process = (f"{statistics.mean(timed[base]):.3f}"
                       if base in timed else "")
        print(f"| {n} | {len(sel)} | "
              f"{statistics.mean(g(r, 'loop') for r in sel):.2f} | "
              f"{sel[0].get('behaviour_calls', '')} | {per_process} |")


if __name__ == "__main__":
    main(sys.argv[1:])
