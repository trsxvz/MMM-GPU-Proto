# Beam on the MI300A: fixed point on the elastic operator and layouts of the data (02/12/2026)

Beam of the prototype (`cases/beam`: J2 plasticity with linear isotropic
hardening, `IsotropicLinearHardeningPlasticity` of the MFront gallery,
small strain, linear tetrahedra), 10 steps, on Adastra. Question: is there
an implicit solver, competitive with NewtonK0, whose total time shows the
gain of the component by component layout (SoA) of the behaviour kernels
(-31 to -35 % per kernel, `results/layout-mi300a-checks-2026-12-02`)? See
`JOURNAL.md`, 02/12/2026.

## Executables

- Job 6135880 (`beam-solvers.slurm`): executable of 13/11 of the deployed
  prototype.
- From job 6135932: the beam built against the current sources
  (`beam-build.slurm`: MGIS and mfem-mgis of main with the patches up to
  0313, MFEM with Umpire of `perfimpl-rot/final`, TFEL of 18/11); from job
  6135989, with all the accelerations of mfem-mgis selectable (70363d5f).
  Same solution (‖u‖ 133.695848 on r5); NewtonK0 9.2 s instead of 11.9 s.

## Solvers

- `newtonk0`: Newton, conjugate gradient of MFEM on the tangent operator
  preconditioned by one cycle of BoomerAMG built once on the elastic
  operator K0 (`-nls fixed-point -fpm newton-k0 -tls CGSolver -els amg -k0`).
- fixed point on K0 (Cast3M): K0 assembled once, the behaviours integrated
  without tangent operator at each iteration, S ≈ K0⁻¹ given by one or
  more BoomerAMG cycles or a PCG, accelerated
  (`-nls fixed-point -fpm elastic -k0 -els … -acc …`).

## Beam r5 (839,619 unknowns), one MI300A, point by point layout

Time of the resolutions (`NLEP::solve`) and total number of iterations
(`tuning.log`, jobs 6135990 to 6135992, limit 180 s per computation):

| acceleration | 1 AMG cycle | 2 AMG cycles | PCG to 1e-8 |
|---|---|---|---|
| Anderson, depth 2 | 50.8 s (6476) | (first run: hung at startup) | (first run: hung at startup) |
| Anderson, depth 4 | over 180 s (32.1 s and 3721 in job 6135932) | 23.7 s (1879) | 35.5 s (113) |
| Alternate2Delta | abort (`hipFree`) | 37.5 s (3388) | 35.4 s (133) |
| AlternateSecant | 21.9 s (2468) | 17.5 s (1310) | 41.8 s (162) |
| CrossedSecant | abort (`hipFree`) | abort (`hipFree`) | over 180 s |
| IronsTuck | abort (`hipFree`) | over 180 s | 34.7 s (130) |
| Cast3M | 11.7 s (1018) | 10.8 s (567) | 34.0 s (130) |

Second round (job 6136427, a short warm-up run first): Cast3M with 3 and
4 cycles 13.3 and 14.5 s, with a PCG to 1e-2 12.6 s (142 iterations), to
1e-3 22.2 s; layouts in turn, twice:

| solver | point by point | component by component |
|---|---|---|
| NewtonK0 | 8.99, 8.73 s | 8.51, 8.30 s |
| fixed point, Cast3M, 2 AMG cycles | 11.51 s (644 it.), 13.30 s (822 it.) | 11.21 s (653 it.), 11.30 s (640 it.) |

- The acceleration of Cast3M is the fastest and the most robust; with an
  exact inverse of K0 the iterations fall to those of Cast3M (10 to 25 per
  plastic step) but each resolution is expensive.
- The numbers of iterations of the accelerated fixed point vary from a run
  to the other (atomic additions on the GPU, amplified by the
  accelerations).
- Defect: CrossedSecant, IronsTuck and Alternate2Delta abort on the GPU
  (`hipFree(dptr)` invalid argument, `mfem::HipMemFree`), reported to the
  review of the accelerations.
- The first computation of each job of the first round hung at startup
  until the limit (three jobs, the same minute); a short warm-up run avoids
  it.

## Beam r7 (51,171,075 unknowns), 8 MI300A on 2 nodes

Job 6136521 (`fp-multigpu.slurm`, `multigpu.log`), computations in this
order:

| order | computation | resolutions | behaviour integration | iterations |
|---|---|---|---|---|
| 1 | NewtonK0, AoS | 113.6 s | 4.4 s | 35 |
| 2 | Cast3M, 2 cycles, AoS | 113.0 s | 16.3 s | |
| 3 | NewtonK0, SoA | 109.8 s | 4.0 s | 35 |
| 4 | Cast3M, 2 cycles, SoA | 114.3 s | 15.1 s | 625 |
| 5 | NewtonK0, AoS | 109.1 s | 4.4 s | 35 |
| 6 | Cast3M, 2 cycles, AoS | 112.9 s | 16.6 s | 594 |
| 7 | NewtonK0, SoA | 105.4 s | 4.0 s | 35 |
| 8 | Cast3M, 2 cycles, SoA | 110.2 s | 14.3 s | |
| 9, 10 | Cast3M, PCG to 1e-2, AoS / SoA | 166.8 / 153.8 s | 7.0 / 6.3 s | |

- At this size the fixed point of Cast3M is as fast as NewtonK0 (it was 30 %
  slower on r5).
- SoA shortens the behaviour integration by 8 to 14 %, but an iteration of
  the fixed point costs about 190 ms of which 28 ms of behaviour: the two
  AMG cycles and their exchanges dominate, and the total does not move
  (113.0 against 112.3 s on average). NewtonK0 is 3.4 % faster in SoA in
  both repetitions, but the times decrease along the job (113.6, 109.8,
  109.1, 105.4 s) and the SoA computations always come after the AoS ones:
  the gain due to the layout is of 1 to 3 %.
- In implicit computations the linear algebra dominates: the layout of the
  data at the integration points weighs where the behaviour and the point
  kernels make the time, as in explicit dynamics.
