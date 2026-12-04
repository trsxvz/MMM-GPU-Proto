#!/usr/bin/env python3
"""Values of a computation of the beam (copy of
cases/manta/adastra/beam-values.py, with the time of the computation of the
numbering of the unknowns, `rcm_setup`), as key=value on one line: the
summary of the beam of Manta (lines `manta beam:`) or of the
prototype (summary line, `time`, sections of the profile: mean over the
processes, summed over their occurrences in the tree), the iterations of
the Krylov solvers of PETSc (lines of -ksp_converged_reason: number of
resolutions, total, list) or of the linear solvers of the prototype
(-vl 1), and the time spent in the behaviour (libTimedBeamBehaviour.so,
summed over the processes).

usage: beam-values.py <output>
"""
import re
import sys

SECTIONS = ("NLEP::solve", "NLEPIB::computePrediction", "PRED::integrate",
            "PRED::forms", "PRED::assemble", "PRED::solve", "FPS::Mult",
            "FPS::integrate", "NS::Mult", "NS::processNewUnknownsEstimate",
            "NS::computeResidual", "NS::getJacobian",
            "NS::setLinearSolverOperator", "MFEM::Mult(r,c)",
            "NLEPIB::update")


def main(path):
    values = {}
    sections = {}
    krylov = []
    prototype_linear = []
    calls = 0
    behaviour = 0.0
    for line in open(path, errors="replace"):
        m = re.match(r"manta beam: dofs (\d+) \| method (\S+) \| \|\|u\|\| (\S+)"
                     r" \| iterations per step: ([\d ]+) \| total (\d+)", line)
        m = m or re.match(r"dofs (\d+) \| nls (\S+) \| ls \S+ \| \|\|u\|\| (\S+)"
                          r" \| iterations per step: ([\d ]+) \| total (\d+)",
                          line)
        if m:
            values["dofs"] = m.group(1)
            values["unorm"] = m.group(3)
            values["iterations"] = ",".join(m.group(4).split())
            values["total"] = m.group(5)
            continue
        m = re.match(r"manta beam: loop (\S+) s \| mesh (\S+) s \| start (\S+)"
                     r" s \| prediction assembly (\S+) s \((\d+)\) \| "
                     r"prediction solve (\S+) s \| k0 setup (\S+) s \| "
                     r"assembly (\S+) s \((\d+)\) \| solve (\S+) s \((\d+)\)"
                     r" \| update (\S+) s \| other (\S+) s", line)
        if m:
            keys = ("loop", "mesh", "start", "prediction_assembly",
                    "prediction_assemblies", "prediction_solve", "k0_setup",
                    "assembly", "assemblies", "solve", "solves", "update",
                    "other")
            values.update(dict(zip(keys, m.groups())))
            continue
        m = re.match(r"numbering rcm: setup (\S+) s$", line.strip())
        if m:
            values["rcm_setup"] = m.group(1)
            continue
        m = re.match(r"time (\S+) s$", line.strip())
        if m:
            values["loop"] = m.group(1)
            continue
        m = re.search(r"Linear \S+ solve (converged|did not converge) due to "
                      r"\S+ iterations (\d+)", line)
        if m:
            krylov.append(int(m.group(2)))
            continue
        m = re.match(r"(Newton|Fixed point) iteration +\d+ : (\d+) iterations "
                     r"of the linear solver", line)
        if m:
            prototype_linear.append(int(m.group(2)))
            continue
        m = re.match(r"timed behaviour: calls (\d+) seconds (\S+)", line)
        if m:
            calls += int(m.group(1))
            behaviour += float(m.group(2))
            continue
        # events of the log of PETSc (-log_view): number of calls and
        # maximum time over the processes
        m = re.match(r"(PCSetUp|PCApply|KSPSolve|MatMult|MatConvert|MatPtAP|"
                     r"MatAssemblyEnd|MatZeroRowsCol|MatSetValues)\s+(\d+)\s+"
                     r"\S+\s+(\S+)\s", line)
        if m:
            values["log_" + m.group(1)] = f"{m.group(2)}:{m.group(3)}"
            continue
        fields = [f.strip() for f in line.split("|")]
        for name in SECTIONS:
            key = "--> " + name
            if key in fields and len(fields) > fields.index(key) + 3:
                i = fields.index(key)
                # mean over the processes, or the time of the only process
                v = fields[i + 3]
                if v.endswith("%"):
                    v = fields[i + 2]
                sections[name] = sections.get(name, 0.0) + float(v)
    for name, v in sections.items():
        values[name] = f"{v:.6f}"
    if krylov:
        values["ksp_solves"] = str(len(krylov))
        values["ksp_iterations"] = str(sum(krylov))
        values["ksp_list"] = ",".join(map(str, krylov))
    if prototype_linear:
        values["linear_solves"] = str(len(prototype_linear))
        values["linear_iterations"] = str(sum(prototype_linear))
    if calls:
        values["behaviour_calls"] = str(calls)
        values["behaviour_seconds"] = f"{behaviour:.3f}"
    print(" ".join(f"{k}={v}" for k, v in values.items()))


if __name__ == "__main__":
    main(sys.argv[1])
