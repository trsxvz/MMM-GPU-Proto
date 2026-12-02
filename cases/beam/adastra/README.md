# Beam on Adastra: fixed point on the elastic operator and its accelerations

Slurm jobs of the MI300A partition of Adastra for the beam of `cases/beam`
(one node of four MI300A; the computations use one GPU and 24 cores). They
were written on 02/12/2026 to compare the accelerations of the fixed point
solver of mfem-mgis on a GPU (see `JOURNAL.md`), and are submitted from a
directory of `/lus/scratch/RES1/genden15/tchenaille`, where the outputs of
Slurm are written.

- **`beam-build.slurm`: build of the beam.**
  - MGIS, mfem-mgis and the beam are built in a directory of the node
    (`/var/tmp`, removed at the end of the job), from an archive of the
    sources: `git archive` of the directories `mfem-mgis`, `cases`,
    `mfem-mgis-examples` and `mm-opera-hpc` of the prototype, copied as
    `$FM_BEAM/src.tgz`.
  - Kept in `FM_BEAM`: `bin/beam`, `lib/` (MGIS), `behaviours/` (behaviour
    of the beam for the GPU), the mesh and the logs of the builds, about
    fifteen files.
  - `FM_TESTS` gives tests of mfem-mgis which need no behaviour, built and
    run on the host and on a GPU, for instance
    `FM_TESTS="AccelerationAlgorithmsTest AbortTest"`.
- **`fp-accelerations.slurm`: computations of a list of configurations.**
  - Each line of the file `FM_CONFIGURATIONS` is a computation:
    `<name>|<options of the beam>[|<environment>[|<executable>]]`.
  - The options are added to the common ones: `FM_COMMON` (by default the
    refinement 5, 840,000 unknowns, 10 steps, the fixed point on K0
    assembled once), or the options of the last line named `common`.
  - `runs.log` of `FM_OUT` has one line per computation: status, time of
    the resolutions, numbers of iterations per step, norm of the solution.
  - The computations run in a directory of the node: only their outputs
    are written on the scratch.
- **`runs-table.py`: Markdown table of a file `runs.log`**
  (`python3 runs-table.py runs.log [prefix of the names]`).

The account is the project (`-A genden15`). A job of at most one hour has
the QoS `debug`.

```
W=/lus/scratch/RES1/genden15/tchenaille
export FM_BEAM=$W/fm-acc-2026-12-02
build=$(FM_TESTS="AccelerationAlgorithmsTest AbortTest" sbatch --parsable \
  -A genden15 --job-name=fm-acc-build --time=00:20:00 beam-build.slurm)
FM_OUT=$FM_BEAM/runs FM_CONFIGURATIONS=$FM_BEAM/configurations.txt \
  sbatch -A genden15 --job-name=fm-acc-check --time=00:40:00 \
  --dependency=afterok:$build fp-accelerations.slurm
```

Examples of configurations:

```
# one cycle of BoomerAMG per iteration, acceleration of Cast3M
amg1-cast3m|-els amg -acc cast3m
# Anderson's method with three differences, filtered by their angles, the
# accelerated estimates which increase the residual being rejected
amg1-anderson3|-els amg -acc Anderson -acco Depth=3,MinimumAngleSine=0.1 -fpo AccelerationSafeguardFactor=1
# elastic operator solved to 1e-8 (as the direct solver of Cast3M)
exact-alternate2delta|-els pcg-amg -lt 1e-8 -acc Alternate2Delta
# limited-memory BFGS method, history of 5 pairs, line search
amg1-lbfgs|-fpm lbfgs -els amg -fpo LBFGSHistorySize=5,LineSearch=Backtracking
# the same results at each run: ordered assembly, hypre on the host
common|-r 4 -n 4 -mi 3000 -nls fixed-point -k0 -ls pcg-amg --execution mixed --linear-solvers-execution cpu
det-cast3m|-els amg -acc cast3m -vl 0|MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered
```

The lists of the computations of 02/12/2026 are
`fp-accelerations-2026-12-02.txt` (accelerations and robustness options),
`fp-lbfgs-2026-12-02.txt` (LBFGS method) and `fp-identity-2026-12-02.txt`
(same results before and after).
