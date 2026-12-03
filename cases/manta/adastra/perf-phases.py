#!/usr/bin/env python3
"""Share of the phases of a time step of Manta in a process sampled by
Linux perf with its call stacks (see -perf in compare.slurm).

usage: perf script -i <perf.data> -F event,period,ip,sym,dso | \\
         perf-phases.py [<ms per step>]

Each sample of the cycles (the leader of the events sampled together, if
several) is given to the first phase of the list below one of whose
patterns matches a frame of its call stack (from the function sampled to
`main`; the stacks copied by perf may be truncated, which is why each phase
is also recognised by its innermost functions; the patterns name the
functions, not the arguments of their templates). Prints the share of each
phase in the cycles of the process and, given the time per step of the
computation, its time per step, then the functions sampled the most in
the samples left in `other`.
"""
import re
import sys
from collections import Counter, defaultdict

# (phase, patterns of a frame: function or shared object)
PHASES = (
    ("behaviour (function of the MFront library)",
     (r"Behaviours-generic\.so", r"libBehaviour\.so", r"TimedBehaviour")),
    ("update of the states at the end of the step (copies)",
     (r"MFrontBehaviorBase::update\(", r"MFrontBehaviorComponent::update\(")),
    ("synchronisation of the exit status (MPI_Allreduce after the "
     "elementary terms: waiting for the other processes)",
     (r"AdvancedExitStatus::synchronize",)),
    ("constraints: set up of their system and resolution (field split, "
     "MUMPS)",
     (r"setUpForConstraints_", r"ConstraintSet::", r"solveSchur_",
      r"PCSetUp", r"KSPSetUp", r"MatLUFactor", r"dmumps", r"mumps_",
      r"buildGatheredConstraintSystem", r"computeCsetAsPrimitive",
      r"AnalyticalContact", r"Constraint")),
    ("around the behaviour, at each point (data, copies, F, G, P)",
     (r"Integrand<.*>::(process_<|addOnRHS\(|computeDeformationGradient_\(|"
      r"getJacobianDeterminant)",
      r"MFrontBehaviorComponent::integrate\(", r"MFrontBehaviorBase::integrate_\(",
      r"setVecGradOpMatrix")),
    ("element loop: gather, elementary terms, assembly in PETSc",
     (r"computeElementaryTerms_", r"EquationTermIntermediate", r"FEAssembler",
      r"insertTerm", r"buildMainSystem", r"beforeAssemble", r"VecSetValues",
      r"VecAssembly", r"LinearSystem::assemble_")),
    ("mesh moved to the new configurations (MOAB coordinates)",
     (r"updateMeshConfigurations",)),
    ("resolution without constraints and update of the nodal fields",
     (r"LinearSystem::solve", r"updateField", r"distributeSolution",
      r"fillDistributedVecFromField", r"KSPSolve", r"function_ref",
      r"advanceOneStep")),
)
COMPILED = [(name, [re.compile(p) for p in patterns])
            for name, patterns in PHASES]


def samples(stream):
    """(event, period, frames) of each sample of perf script"""
    event = None
    period = 0
    frames = []
    header = re.compile(r"^\s*(\d+)\s+(\S+):\s*$")
    for line in stream:
        m = header.match(line)
        if m:
            if event is not None:
                yield event, period, frames
            period, event, frames = int(m[1]), m[2], []
        elif line.strip() and event is not None:
            frames.append(line.strip())
    if event is not None:
        yield event, period, frames


def main():
    step = float(sys.argv[1]) if len(sys.argv) > 1 else None
    totals = Counter()
    other = Counter()
    leader = None
    for event, period, frames in samples(sys.stdin):
        if leader is None:
            leader = event
        if event != leader:
            continue
        phase = "other"
        for name, patterns in COMPILED:
            if any(p.search(f) for f in frames for p in patterns):
                phase = name
                break
        totals[phase] += period
        if phase == "other" and frames:
            leaf = re.sub(r"^[0-9a-f]+\s+", "", frames[0])
            other[leaf[:120]] += period
    total = sum(totals.values())
    print(f"event {leader}, {total:.4g} in all")
    print("| phase | share | ms per step |" if step else "| phase | share |")
    print("|---|---|---|" if step else "|---|---|")
    for name, _ in PHASES + (("other", ()),):
        share = totals[name] / total if total else 0
        line = f"| {name} | {100 * share:.1f} % |"
        if step:
            line += f" {share * step:.1f} |"
        print(line)
    print("\nother, the functions sampled the most:")
    for leaf, period in other.most_common(15):
        print(f"  {100 * period / total:5.2f} % {leaf}")


if __name__ == "__main__":
    main()
