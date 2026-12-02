# Fixed point on the elastic operator: accelerations, robustness options, LBFGS method (02/12/2026)

Checks and measurements of the changes of 02/12/2026 to the `FixedPoint`
solver of mfem-mgis (patches 0314 to 0316, `JOURNAL.md`, 2026-12-02): the
fourteen accelerations ported from MTest, the `Relaxation` algorithm, the
options of Anderson's method, the robustness options of the solver, the
limited-memory BFGS method (`LBFGS`), and `abort` on a GPU.

The iterations of a fixed point `X ← X - S r(X)` on the elastic operator
K0 are counted (one integration of the behaviours without tangent operator
and one application of `S ≈ K0⁻¹` each), summed over the time steps.

## Plastic cube of `FixedPointSolverTest` (laptop, host)

Uniaxial tension of a cube of 8 hexahedra made of a plastic material with
a linear hardening, two time steps, residual divided by 1e12, K0 solved by
a conjugate gradient to 1e-14. Numbers of iterations of the two steps
(program linked to the build of the final sources, and outputs of
`FixedPointSolverTest` for the relaxation and the LBFGS method):

| Method | Iterations |
|---|---|
| fixed point without acceleration | 45 + 58 = 103 |
| `Anderson` (depth 4) | 16 + 21 = 37 |
| `UAnderson`, `FAnderson` | 18 + 20 = 38 |
| `CrossedSecant` | 20 + 21 = 41 |
| `LBFGS` (history of 10 pairs) | 42 (history of 3 pairs: 47, of 1 pair: 67) |
| `Alternate2Delta` | 21 + 25 = 46 |
| `IronsTuck` | 22 + 26 = 48 |
| `Cast3M` | 24 + 32 = 56 |
| `AlternateDelta2` | 27 + 33 = 60 |
| `AlternateSecant` | 30 + 31 = 61 |
| `Secant` | 29 + 36 = 65 |
| `Crossed2Delta` | 32 + 38 = 70 |
| `Relaxation`, factor 1.3 | 71 (factor 0.5: 237) |
| `Steffensen` | 46 + 88 = 134 (no convergence in 400 iterations before) |
| `CrossedDelta2` | 61 + 79 = 140 |
| `Crossed2Deltabis` | 133 + 71 = 204 |

`CrossedDelta2`, `Crossed2Deltabis` and `Steffensen` are slower than the
plain iterations on this problem; the numbers of all the algorithms but
`Steffensen` are the ones of before the changes (same iterations to the
last bit, see `docs/validation.md`).

## Beam on the laptop (host, 2 processes)

Beam of `cases/beam` (J2 plasticity, linear tetrahedra), refinement 3
(15,795 unknowns), 5 steps, at most 3000 iterations per step, criterion of
the beam (residual divided by 1e8). K0 assembled once (`-k0`) and solved
by the linear solver of the problem to 1e-10 or by one cycle of BoomerAMG
(`-els amg`). Total numbers of iterations (`host-beam-r3.md`, with the
statuses of the computations, written by `host-beam-r3.sh`; the beam was
built from the final sources):

| Acceleration | K0 solved to 1e-10 | with the safeguard | one cycle of BoomerAMG | with the safeguard |
|---|---|---|---|---|
| none | 118 |  | 2890 |  |
| `Relaxation`, factor 1.3 | 85 | 85 | 2220 | 2220 |
| `Anderson` | 51 | 51 | 222 | 807 |
| `UAnderson` | 53 | 53 | 173 | 805 |
| `FAnderson` | 52 | 52 | 178 | 201 |
| `Cast3M` | 64 | 64 | 225 | 225 |
| `Secant` | 70 | 70 | 353 | 353 |
| `CrossedSecant` | 53 | 53 | no convergence | 848 |
| `AlternateSecant` | 65 | 65 | 514 | 824 |
| `IronsTuck` | 55 | 55 | 535 | 834 |
| `Steffensen` | no convergence | 116 | no convergence | 1587 |
| `CrossedDelta2` | 137 | 86 | 3997 | 1168 |
| `Crossed2Delta` | 88 | 57 | 2768 | 851 |
| `Crossed2Deltabis` | 302 | 50 | no convergence | 844 |
| `AlternateDelta2` | 94 | 94 | 928 | 1134 |
| `Alternate2Delta` | 60 | 61 | 634 | 823 |

| Options | K0 solved to 1e-10 | one cycle of BoomerAMG |
|---|---|---|
| Anderson, depth 2 | 60 | 815 |
| Anderson, depth 8 | 49 | 149 |
| Anderson, angles 0.1 | 52 | 222 |
| Anderson, condition 1e3 | 51 | 222 |
| Anderson, damping 0.5 | 75 | 420 |
| Anderson, restart period 10 | 52 | 245 |
| Anderson, restart factor 1 | 51 | 1080 |
| Anderson, safeguard factor 10 | 51 | 222 |
| CrossedSecant, safeguard factor 10 | 53 | no convergence |
| IronsTuck, safeguard factor 10 | 55 | 395 |
| Steffensen, safeguard factor 10 | 108 | 1241 |
| CrossedSecant, at most 5 increases of the residual | 53 | no convergence |
| LBFGS | 55 | 232 |
| LBFGS, history 5 | 55 | 233 |
| LBFGS, history 20 | 55 | 184 |
| LBFGS, line search | 55 | 226 |

"With the safeguard": `AccelerationSafeguardFactor=1` (an accelerated
estimate is rejected when it does not decrease the residual). "No
convergence": 3000 iterations reached in a step. The computations are
deterministic (same numbers at each run); `host-beam-r3.sh` runs them.

- K0 solved to 1e-10: the methods of Anderson, `CrossedSecant`,
  `IronsTuck` and `LBFGS` take 49 to 55 iterations against 118 without
  acceleration, `Cast3M` 64. The safeguard rejects nothing for the methods
  which already converge well, and repairs the crossed methods with two
  differences, which become the fastest (`Crossed2Deltabis` 50 instead of
  302 for 7 estimates rejected, `Crossed2Delta` 57 instead of 88).
  `Steffensen` diverges (residual multiplied by 3 to 10 at each
  acceleration) unless its estimates are rejected (116).
- One cycle of BoomerAMG: `Anderson` with 8 differences (149),
  `UAnderson` (173), `FAnderson` (178), `LBFGS` with 20 pairs (184),
  `Anderson` (222), `Cast3M` (225) and `LBFGS` (232) divide the 2890
  iterations of the plain fixed point by 12 to 19; `Secant`,
  `AlternateSecant`, `IronsTuck` and `Alternate2Delta` take 350 to 640
  iterations, `AlternateDelta2` 928; `CrossedSecant`, `Crossed2Deltabis`
  and `Steffensen` do not converge, `Crossed2Delta` hardly gains (2768)
  and `CrossedDelta2` is slower than the plain iterations (3997).
- The safeguard with a factor of 1 makes the three methods which do not
  converge converge (844 to 1587 iterations) and shortens `CrossedDelta2`
  and `Crossed2Delta`, but lengthens the methods whose residuals are not
  monotone: 800 to 830 iterations for `Anderson`, `UAnderson`,
  `AlternateSecant`, `IronsTuck` and `Alternate2Delta` (380 to 390
  estimates rejected for the first four). It never acts with `Secant` and
  rejects two or three estimates of `Cast3M` and `FAnderson`. With a
  factor of 10 it rejects nothing for `Anderson`, shortens `IronsTuck`
  (395 against 535) and is not enough for `CrossedSecant`.
- Options of `Anderson` with one cycle: 8 differences are better than 4,
  2 are worse (815); the filtering by the angles (0.1) and by the
  condition number (1e3) changes one iteration at most here; the damping
  (0.5) and the restarts lengthen the iterations.
- `Anderson` with 2 differences and `Alternate2Delta` are the same method
  (same estimates within 1e-9 in `AccelerationAlgorithmsTest`) and take
  the same 60 iterations with K0 solved to 1e-10, but 815 and 634 with one
  cycle. Not investigated: the two algorithms do not treat the least
  squares problems which are close to degenerate the same way
  (regularization for the first one, thresholds for the second one), and
  hundreds of iterations amplify any difference.
- The detection of the divergence (`MaximumNumberOfResidualIncreases=5`)
  stops `CrossedSecant` with one cycle after 172 iterations, at the 121st
  of the third step, instead of 3000.
- `LBFGS`: 55 iterations with K0 solved to 1e-10 whatever the size of the
  history; with one cycle 232 (10 pairs), 233 (5), 184 (20), 226 with the
  line search.

## Beam r5 on one MI300A of Adastra

Refinement 5 (839,619 unknowns), 10 steps, at most 3000 iterations per
step, one process on one MI300A, point by point layout, atomic assembly
and hypre on the GPU: the numbers of iterations of two identical
computations differ (rounding amplified by the accelerations, see
`results/beam-solvers-mi300a-2026-12-02`: 644 and 822 iterations for the
same computation). Each computation below was made once: differences of
ten to thirty per cent between two lines are within this dispersion.
"Resolutions" is the time of `NLEP::solve`. Lists of the computations:
`cases/beam/adastra/fp-accelerations-2026-12-02.txt` and
`fp-lbfgs-2026-12-02.txt`; summaries: `runs-fm-acc-check.log` (job
6136602) and `runs-fm-acc-lbfgs.log` (job 6136710).

### Accelerations and robustness options (job 6136602)

One cycle of BoomerAMG per iteration unless stated. The lines "before" are
the ones of `results/beam-solvers-mi300a-2026-12-02` (same beam, built
from `main` 70363d5f).

| Computation | Iterations | Resolutions | Before, without the option |
|---|---|---|---|
| `Cast3M` | 1033 | 12.2 s | 1018, 11.7 s |
| `Cast3M`, `AccelerationSafeguardFactor=1` | 1124 | 12.3 s | |
| `Cast3M`, two cycles, `AccelerationSafeguardFactor=1` | 716 | 12.1 s | 567 to 822, 10.8 to 13.3 s |
| `Anderson` depth 4, `AccelerationSafeguardFactor=1` | 4814 | 48.2 s | 3721, 32.1 s; over 180 s |
| `Anderson` depth 4, `MinimumAngleSine=0.1` | 3875 | 31.6 s | |
| `Anderson` depth 4, `Damping=0.5` | 9133 | 68.4 s | |
| `Anderson` depth 4, `AccelerationRestartFactor=1` | no convergence in 3000 iterations at step 4 | | |
| `Anderson` depth 4, `AccelerationRestartPeriod=10` | no convergence in 3000 iterations at step 7 | | |
| `Alternate2Delta`, `AccelerationSafeguardFactor=1` | 2195 | 24.2 s | no convergence in 3000 iterations |
| `CrossedSecant`, `AccelerationSafeguardFactor=1` | no convergence in 3000 iterations at step 9 | | no convergence |
| `CrossedSecant`, `MaximumNumberOfResidualIncreases=10` | no convergence in 3000 iterations at step 4 | | no convergence |
| `Relaxation`, `Factor=1.3` | no convergence in 3000 iterations at step 6 | | |
| K0 solved to 1e-8, `Anderson` depth 4, `CorrectionRelativeTolerance=1e-6` | 116 | 36.0 s | 113, 35.5 s |

- None of the options makes Anderson's method competitive with the
  acceleration of Cast3M when K0 is approximated by one cycle.
- The safeguard makes `Alternate2Delta` converge (one computation, 1014
  estimates rejected out of 2195 iterations). It never acts with `Cast3M`
  (no estimate rejected in the two computations: their differences with
  the computations without it are the dispersion). It slows `Anderson`,
  whose residuals are not monotone (2358 estimates rejected; on the host
  222 iterations without it, 807 with it), and is not enough for
  `CrossedSecant` (3562 estimates rejected, failure at the ninth step
  instead of the fourth).
- The detection of the divergence did not stop `CrossedSecant` here: its
  residual stagnates (3.99e5 at the end of the 3000 iterations of the
  fourth step), increasing and decreasing in turn, never ten times in a
  row. On the host (above), five increases stop it after 172 iterations.
- With `AccelerationRestartFactor=1` the history of Anderson's method is
  discarded at each increase of the residual, and the iterations stagnate
  near the criterion (residual of 252 to 288 for a criterion of 13).

### Settings of the cycle of BoomerAMG with the acceleration of Cast3M (job 6136602)

| One cycle of BoomerAMG | Iterations | Resolutions | Norm of the solution |
|---|---|---|---|
| default settings of the beam | 1033 | 12.2 s | 133.6958099 |
| `AggressiveCoarseningLevels=1` | 1049 | 11.1 s | 133.6958440 |
| `RelaxationType=16` (Chebyshev) | 764 | 12.7 s | 133.6956076 |
| both | 574 | 10.1 s | 133.6958157 |

NewtonK0 in the job 6136710: 32 iterations, 8.6 s, norm 133.695848. The
best fixed point of this series (10.1 s) is 18 % slower than NewtonK0, one
computation each.

### LBFGS method (job 6136710)

| Linear solver of K0 | `LBFGS` | Acceleration of Cast3M |
|---|---|---|
| one cycle of BoomerAMG | 1511 iterations, 16.0 s | 1033, 12.2 s |
| one cycle, history of 5 pairs | 1651, 16.3 s | |
| one cycle, history of 20 pairs | 1196, 14.1 s | |
| one cycle, line search (`LineSearch=Backtracking`) | 2247, 59.7 s | |
| one cycle with the Chebyshev smoother | 824, 13.6 s | 764, 12.7 s |
| two cycles | 1281, 18.0 s | 716, 12.1 s (with the safeguard) |
| conjugate gradient to 1e-2 | 131, 12.3 s | 143, 14.1 s (142, 12.6 s before) |
| conjugate gradient to 1e-8 | 120, 33.9 s | 130, 34.0 s (before) |

- With an accurate inverse of K0 the LBFGS method takes slightly fewer
  iterations than the acceleration of Cast3M (120 against 130, 131 against
  143); with one or two cycles of BoomerAMG it takes more (1200 to 1650
  against 720 to 1120).
- The line search does not pay with one cycle: each trial step costs an
  integration of the behaviours, and the iterations are not fewer.
- Norms of the solution: 133.69581 to 133.69585 for the computations of
  the two jobs (133.695848 for NewtonK0), but the one with the Chebyshev
  smoother and Cast3M above (133.69561): the criterion on the residual is
  the same, the error left on the solution depends on the approximation of
  the inverse of K0.

## `abort` on a GPU

Beam r4, 4 steps, non linear solver limited to a few iterations so that
the second step does not converge and the program is stopped by
`mfem_mgis::abort` (`abort-outputs.txt`, last lines of the outputs):

| Computation | Beam of `main` 70363d5f | After the patch 0314 |
|---|---|---|
| fixed point, `Cast3M`, 4 iterations at most | `HIP error: (hipFree(dptr)) failed`, signal (status 134) | status 1 |
| Newton, 1 iteration at most | `HIP error: (hipFree(dptr)) failed`, signal (status 134) | status 1 |

The error does not depend on the acceleration nor on the non linear
solver. `AbortTest` on the MI300A (`tests-mi300a.txt`): status 3, the one
given to `abort`, and no static object destroyed, on the host and with
`--device hip`. Without the function which `abort` registers by
`std::atexit` (job 6136834, `abort-mutation-outputs.txt`), the two static
objects of the test are destroyed on the host and with `--device hip`:
the test fails.

## Same results before and after on a GPU

Beam r4 (111,843 unknowns), 4 steps, one cycle of BoomerAMG, on one
MI300A with the settings which give the same results at each run (ordered
assembly, hypre on the host: `--execution mixed --linear-solvers-execution
cpu`, `MFEM_MGIS_TANGENT_OPERATOR_ASSEMBLY=Ordered`), job 6136744
(`runs-fm-acc-identity.log`, `identity-outputs.txt`). The outputs up to
the times (norms of the residuals of all the iterations with 6 digits,
norm of the solution with 10 digits, numbers of iterations) are the same
files:

| Computation | Beam of `main` 70363d5f | Before the LBFGS method | Final |
|---|---|---|---|
| `Cast3M` | 216 iterations, 48.83776521 | same output | same output (twice) |
| `Anderson` depth 4 | 269 iterations, 48.83775649 | | same output |
| `AlternateSecant` | 279 iterations, 48.83770665 | | same output |
| `LBFGS` | | | 218 iterations, 48.83775153, same output twice |

"Before the LBFGS method" is the beam of the job 6136601, built from the
sources of the work at that time (accelerations and robustness options);
"final" is the one of the job 6136709, whose sources of the library are
the ones of the patches. The two computations with NewtonK0 of this job
were refused (its conjugate gradient of MFEM computes on the GPU, which
these settings forbid): NewtonK0 was compared on the host only.

## Tests on the MI300A

`tests-mi300a.txt` (jobs 6136601 and 6136709): `AccelerationAlgorithmsTest`,
`LimitedMemoryBFGSTest` and `AbortTest` on the host and with `--device
hip`.

## Jobs

| Job | Name | Duration (one node) |
|---|---|---|
| 6136601 | `fm-acc-build` (sources before the LBFGS method) | 3 min 00 s |
| 6136602 | `fm-acc-check` | 15 min 59 s |
| 6136709 | `fm-acc-build2` (final state) | 6 min 53 s |
| 6136710 | `fm-acc-lbfgs` | 6 min 19 s |
| 6136744 | `fm-acc-identity` | 9 min 34 s |
| 6136834 | `fm-acc-mutation` (`AbortTest` without the function registered by `abort`) | 6 min 09 s |

0.80 node-hour in all. The outputs of the computations are in
`fm-acc-2026-12-02/outputs-2026-12-02.tgz` on the scratch of Adastra, with
the two builds of the beam (9 files).

In the job 6136602, the first two computations (beam of `main`) did not
start in 120 s (as the first computations of the jobs of
`results/beam-solvers-mi300a-2026-12-02`) and were made again in the job
6136710; seven computations were refused for their options
(`--hypre-on-host` with `--execution gpu`) and replaced by the job
6136744.
