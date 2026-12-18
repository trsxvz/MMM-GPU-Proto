# Choosing a linear solver in mfem-mgis

Status: recommendations drawn on 16/10/2026 from the campaign of phase 5 of
[plan-solver-libraries.md](plan-solver-libraries.md), on one machine
(Ryzen 7 9800X3D, 8 cores, RTX 5080). They are a starting point for each
kind of problem, to be confirmed on the target machine.

## How the measurements were made

`cases/measure-solvers.sh` runs the benchmark `LinearSolversBenchmark` of
mfem-mgis on assembled systems: the linear elasticity of a cantilever beam,
homogeneous or with stiff cubic inclusions (contrast 1000), and the Laplace
equation on a cube. Each configuration runs on 8 processes on the CPU and,
when it computes on the GPU, on one process on the GPU. The relative
tolerance is 1e-8.

The time that matters for a nonlinear computation is that of a second
operator of the same sparsity: setup plus resolution, paid at each Newton
iteration. The first setup also includes costs paid once.

Results: [first pass](../results/solvers-cpu-2026-10-15/README.md) (56,355
unknowns for the elasticity, 274,625 for the Laplace equation, all the
configurations), [second pass](../results/solvers-2026-10-15-byvdim/README.md)
(GAMG with the rigid body modes),
[large elasticity](../results/solvers-2026-10-15-large/elasticity/README.md)
(421,443 unknowns),
[large Laplace](../results/solvers-2026-10-15-large/laplace/README.md)
(2,146,689 unknowns), solvers of Trilinos at the
[size of the first passes](../results/solvers-2026-10-16-trilinos/README.md)
and at the [large sizes](../results/solvers-2026-10-15-large/muelu/README.md),
MueLu with a [Jacobi smoother](../results/solvers-2026-10-15-large/muelu-jacobi/README.md).
Trilinos built with CUDA computed on the GPU in all these runs (its runs
labelled `cpu` are 8 processes sharing the GPU). Since the commit
89463ba63b of mfem-mgis, the solvers of Trilinos compute where MFEM
computes, with the serial node of Tpetra on the host, except FROSch (see
`../mfem-mgis/docs/source/user_guide/linear_solvers.rst`).

## Recommendations by case

### Mechanics on the CPU

- MueLu of Trilinos with the rigid body modes (serial node of Tpetra, since
  89463ba63b): 1.29 seconds per operator at 421,443 unknowns on 8 cores,
  2.12 with the inclusions, the fastest measured on the CPU
  ([measurements](../results/solvers-2026-10-15-large/trilinos-cpu/README.md);
  stopped on the preconditioned residual, see there). Its default smoother
  (symmetric Gauss-Seidel) suits the CPU.
- Conjugate gradient of PETSc with GAMG, the unknowns ordered by vector
  dimension (`FiniteElementSpaceOrdering` set to `byVDIM`), so that GAMG
  receives the rigid body modes, and the option `ksp_norm_type
  unpreconditioned` so that the tolerance applies to the true residual:
  1.76 seconds per operator at 421,443 unknowns, twice as fast as
  BoomerAMG.
- Without PETSc, or with the unknowns ordered by nodes: conjugate gradient
  with BoomerAMG and its systems options (the default of mfem-mgis for
  vector unknowns).
- The elasticity options of BoomerAMG (`Strategy` set to `Elasticity`) do
  not reduce the iterations on the beam and cost three times more.

### Mechanics on the GPU

- Conjugate gradient with BoomerAMG of hypre on the GPU (systems options):
  0.33 seconds per operator at 421,443 unknowns with the conjugate
  gradient of hypre (0.36 with that of MFEM), 5 times faster than the best
  configuration on 8 CPU cores; with the inclusions, 0.51 seconds (0.57),
  5.4 to 5.9 times faster.
- The conjugate gradient with the Jacobi preconditioner is as fast on a
  homogeneous material, but its iterations grow quickly with the contrast
  (1797 against 109 with the inclusions).
- The classical multigrid of AmgX ignores the components of the unknowns:
  ten times slower than BoomerAMG on the elasticity (505 iterations at
  421,443 unknowns). Its aggregation multigrid converges on the elasticity
  only with a symmetric cycle and a Jacobi smoother damped by 0.6, the
  default of mfem-mgis since 16/10/2026 (141 iterations at 56,355
  unknowns, against 54 for BoomerAMG); the configuration
  `PCG_AGGREGATION_JACOBI` of AmgX does not converge. Giving the matrix to
  AmgX by nodal blocks (`NodalBlocks`) does not reduce the iterations.
  On the GPU, ordering the unknowns by vector dimension, as these blocks
  require, gains nothing for BoomerAMG or for the classical multigrid of
  AmgX. With the aggregation multigrid and the nodal blocks, the beam r4
  takes 5 % less time: a slower setup of the preconditioner, faster
  resolutions (`cases/measure-ordering-gpu.sh`, 10/11/2026). The unknowns
  therefore stay ordered by nodes by default.
- MueLu of Trilinos with the rigid body modes, a Jacobi smoother (two
  sweeps damped by 0.6), its factories not written with Kokkos (the default
  of mfem-mgis since d08224ba8f: the local QR of the tentative prolongator
  written with Kokkos is wrong for the rigid body modes up to Trilinos
  17.2.1, [diagnosis](../results/muelu-factories-2026-10-16/README.md))
  and its hierarchy reused between operators
  (`reuse: type` set to `RP`): 0.18 seconds per operator at 421,443
  unknowns, the fastest measured on the GPU (0.33 to 0.36 for BoomerAMG),
  0.22 with the inclusions (0.51 to 0.57)
  ([measurements](../results/solvers-2026-10-15-large/muelu-classic/README.md)).
  Without the reuse, its setup takes 0.51 seconds (0.58 per operator). On
  the nonlinear beam of the prototype (Newton, tolerance 1e-4), MueLu is
  as fast as BoomerAMG on the GPU and twice as fast on 8 cores
  ([measurements](../results/beam-muelu-2026-10-16/README.md)). With the
  Newton-K0 method (tangent operator applied without assembly, conjugate
  gradient preconditioned by one V-cycle of MueLu built once on the
  elastic operator, MueLu being declared as an approximate solver), the
  beam of 839,619 unknowns takes 6.5 seconds on the GPU, against 11.2 with
  one cycle of BoomerAMG and 15.6 to 15.8 for Newton with the assembled
  tangent operator. Its default smoother
  (symmetric Gauss-Seidel) is slow on the GPU (a resolution in 3.8 seconds
  instead of 0.071), and its Chebyshev smoother stopped the conjugate
  gradient on the homogeneous beam (preconditioner not positive
  definite) unless the largest eigenvalue is estimated by 30 iterations
  of the power method. The smoother depends on the problem: on the thin
  plate of ex8, the Jacobi smoother damped by 0.6 or 0.3 does not give a
  positive definite preconditioner, while the Chebyshev smoother (30
  iterations of the power method, boost factor 1.2) does.
  The Chebyshev polynomial of Ifpack2 (degree 3) is
  close to BoomerAMG on small systems and 2.5 times slower at 421,443
  unknowns.
- Thin plates (ex8 of mfem-mgis-examples): neither MueLu nor BoomerAMG
  converges well (480 and 441 iterations of the conjugate gradient per
  resolution, about 240 for BoomerAMG with its systems options), and MUMPS
  stays the fastest at 28,548 unknowns (22.8
  seconds against 57.2 for MueLu on 2 CPU processes, 11.2 against 16.8 on
  the GPU). On the mesh refined once (214,812 unknowns, more than 20
  minutes per step with MUMPS on 8 processes), MINRES preconditioned by MueLu with the Chebyshev smoother runs
  the 5 steps in 205 seconds on the GPU; the conjugate gradient meets
  directions of negative curvature of the tangent operator there (264
  seconds, one step cut), as on the coarse mesh of the example, and the
  restarted GMRES of MFEM does not converge
  ([measurements](../results/ex8-muelu-2026-10-16/README.md)). When the
  tangent operator may not be positive definite, use MINRES with MueLu.
- GAMG of PETSc with several processes on an NVIDIA GPU can block for ever:
  cuSPARSE does not return from a product of matrices (CUDA 13.0, PETSc
  3.26, [analysis](../results/cusparse-spgemm-nan-2026-12-19/README.md)).
  The options `matptap_backend_cpu` and `matmatmult_backend_cpu` of PETSc
  avoid it; the resolutions stay on the GPU.

### Scalar problems (heat transfer)

- Conjugate gradient with BoomerAMG, on the CPU and on the GPU (13 to 14
  iterations at 274,625 unknowns). On the GPU, AmgX converges in 11 to 13
  iterations but costs 2.4 times more per operator (0.127 against 0.052
  seconds).
- At 2,146,689 unknowns on the GPU, the conjugate gradient with the Jacobi
  preconditioner is the fastest (0.18 seconds per operator, 183
  iterations), ahead of BoomerAMG (0.42 seconds) and of the multigrids of
  AmgX (0.55 seconds by aggregation, 0.99 classical): the setup of a
  multigrid costs more than the iterations it saves on this problem. On 8
  cores, BoomerAMG (1.93 seconds) is 10 times slower than the best on the
  GPU. MueLu with a Jacobi smoother and its hierarchy reused is faster
  still: 0.13 seconds per operator (10 iterations). On 8 cores, MueLu
  (1.39 to 1.55 seconds) is faster than BoomerAMG.

### Direct solvers and repeated resolutions

- On the GPU, cuDSS factorizes 3.4 times faster than MUMPS on 8 cores
  (5.9 against 19.8 seconds at 421,443 unknowns) and solves 4 times
  faster. It is the choice for the small systems on the GPU (fewer than
  about 10,000 unknowns) and when a factorization is reused for many
  resolutions (modified Newton methods).
- On the CPU, MUMPS and MKL Cluster Sparse Solver factorize in similar
  times (19 to 22 seconds at 421,443 unknowns), and MUMPS solves fastest
  (0.2 seconds against 0.6).
- Tacho of Trilinos (on the GPU) factorizes the beam of 56,355 unknowns in
  0.72 seconds, 2.4 times slower than cuDSS; KLU2 (sequential) is not
  suited to 3D finite element matrices (38 seconds).

### To avoid

- The multigrid of Ginkgo on the elasticity (aggregation without the rigid
  body modes: no convergence).
- MGR of hypre with an AMG F-relaxation on the elasticity: many
  iterations, growing with the contrast (362 on the homogeneous beam of
  56,355 unknowns, 1147 with the inclusions).
- The default stop of the conjugate gradient of PETSc when comparing with
  other solvers: it stops on the preconditioned residual (true residual
  40 to 4000 times larger than the tolerance in these measurements).
- FROSch with its default subdomain solver (KLU2) on 3D problems: 5.3
  seconds per setup on the beam of 56,355 unknowns with 8 subdomains, 49
  seconds with one, more than 4 minutes on the Laplace cube of 274,625
  unknowns. With Tacho for its subdomains, its extensions and its coarse
  problem, 4.8 seconds per operator on the beam instead of 6.9 with KLU2,
  and Tacho ran out of memory on the Laplace cube with 8 processes sharing
  the GPU (`../results/solvers-2026-10-16-trilinos-cpu`). FROSch does not
  support processes owning no unknown.
- The default smoother of MueLu on a GPU (symmetric Gauss-Seidel).

## To be completed

- The setup of MueLu on the GPU (0.82 seconds at 421,443 unknowns), which
  dominates its cost with a Jacobi smoother when its hierarchy is not
  reused.
