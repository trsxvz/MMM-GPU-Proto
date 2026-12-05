#!/usr/bin/env python3
"""Hierarchies of BoomerAMG in the outputs of the beam computed with the
statistics of hypre (-mfem_mgis_ksp0_pc_hypre_boomeramg_print_statistics in
FM_PETSC_OPTIONS of beam-compare.slurm): for each output, the number of
setups, the grid and operator complexities (first setup, mean, min-max),
the number of levels and the coarse sizes of the first setup, and the
iterations of the conjugate gradient (first resolutions, total).

usage: amg-hierarchies.py <output>...
"""

import re
import sys


def main(paths):
    for path in paths:
        grids, operators, levels, first_sizes, iterations = [], [], [], None, []
        sizes, in_table = [], False
        for line in open(path, errors="replace"):
            m = re.search(r"Complexity:\s+grid = (\S+)", line)
            if m:
                grids.append(float(m.group(1)))
            m = re.search(r"^\s*operator = (\S+)", line)
            if m:
                operators.append(float(m.group(1)))
            if line.startswith("Operator Matrix Information"):
                in_table, sizes = True, []
                continue
            if in_table:
                f = line.split()
                if f and f[0].isdigit() and len(f) > 2:
                    sizes.append(int(f[1]))
                elif sizes and not f:
                    in_table = False
                    levels.append(len(sizes))
                    if first_sizes is None:
                        first_sizes = sizes
            m = re.search(r"solve converged due to \S+ iterations (\d+)", line)
            if m:
                iterations.append(int(m.group(1)))
        name = path.split("/")[-1]
        if not operators:
            print(f"{name}: no statistics of hypre")
            continue
        mean = sum(operators) / len(operators)
        print(f"{name}: {len(operators)} setups, operator complexity first "
              f"{operators[0]:.6f}, mean {mean:.6f} "
              f"({min(operators):.6f}-{max(operators):.6f}), grid first "
              f"{grids[0]:.6f}, mean {sum(grids) / len(grids):.6f}, levels "
              f"{min(levels)}-{max(levels)}; first hierarchy {first_sizes}; "
              f"iterations {iterations[:4]}..., total {sum(iterations)}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
