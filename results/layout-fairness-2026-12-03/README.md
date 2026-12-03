# Is the GPU AoS / SoA ratio of the explicit dynamics cases fair? Internal arrays of the kernels against the layout of the materials (03/12/2026)

The tables of the two cases of explicit dynamics (Charpy impact test of
Manta, rolling test; `results/explicit-exchange-2026-12-02`) give, on the
GPUs of two MI300A nodes, a time per step 1.32 times longer with the data
of the integration points stored point by point (AoS, the layout of Manta)
than component by component (SoA). The setting `QuadratureDataLayout`
changed more than the arrays of the materials: the kernels of mfem-mgis
also keep, over the points of all the elements of the mesh, the derivatives
of the unknowns (written by a kernel at each step, read back by the kernel
of the gradients) and the inverses of the jacobians (computed once), and
both followed the same setting. Point by point, the kernel of the
derivatives writes 9 values per point with a stride of 9 between two
threads. A code whose materials are stored point by point, such as Manta,
has no such array: this part of the ratio measured the prototype, not the
layout of the materials.

**Result.** With the two internal arrays stored component by component in
both layouts, only the arrays of the materials (gradients, thermodynamic
forces, internal state variables, tangent operator) following AoS or SoA,
the ratio is **1.08 to 1.10 per step instead of 1.32** (Charpy impact test,
rolling test), and **1.11** when neither layout has the intermediate array
of the derivatives (fused kernel). About 70 % of the 32 % came from the
array of the derivatives of the unknowns of the prototype; the layout of
the inverses of the jacobians weighs nothing measurable. **What can be
claimed for the layout of the data of the materials alone is 1.08 to 1.11
per step (1.12 to 1.17 on the integration of the points), not 1.32.** All
the computations give the same results to the bit.

## The settings measured (mfem-mgis patch 0321)

| variant | derivatives of the unknowns | inverses of the jacobians | materials |
|---|---|---|---|
| `base` | the layout of the materials, written by a first kernel, read by the kernel of the gradients | the layout of the materials | AoS or SoA |
| `deriv` (AoS only) | component by component | point by point | AoS |
| `scratch` (AoS only) | component by component | component by component | AoS |
| `fused` | not stored: computed by the kernel of the gradients of each material | component by component | AoS or SoA |

- In SoA, `deriv` and `scratch` are the computations of `base` (the
  internal arrays are already component by component); they are not run.
- Settings of the problem: `MeshPointsDataLayout` (`UnknownsDerivatives`,
  `InverseJacobians`; `Automatic` by default: the layout of the gradients
  of the materials, as before) and `GradientsKernels` (`TwoKernels` by
  default, `Fused`), or the variables `MFEM_MGIS_UNKNOWNS_DERIVATIVES_LAYOUT`,
  `MFEM_MGIS_INVERSE_JACOBIANS_LAYOUT`, `MFEM_MGIS_GRADIENTS_KERNELS` (used
  here, same executable for all).
- The fused kernel is a template of the kernel of the gradients: its
  default path is unchanged; the fused path computes the 9 derivatives of
  a point from the 24 values of the unknowns of its element and the
  gradients of the shape functions, with the operations of the kernel of
  the derivatives in the same order, then the deformation gradient as
  before. **The order of the operations does not change**: same results
  to the bit (below). The derivatives at the centers of the elements of
  the F-bar formulation and of the regularization of Faltus et al., which
  their kernels read, stay stored in the fused mode (the first version did
  not store them; GradientsKernelsTest found it, see "Tests").

## Time per step, two nodes (8 MI300A)

First 1000 steps, one line of history every 50 steps, ms per step; 5 runs
per variant and layout, in turn on the same nodes (5 rounds, the order of
the variants rotated and the one of the layouts reversed at each round),
jobs 6156791 (Charpy, a[1088,1090]) and 6156792 (rolling, a[1091-1092]).
The intervals are bootstrap intervals at 95 % of the ratio of the means.
Three Charpy runs more than 5 % above the median of their group (base AoS
round 2: 8.59 ms for a median of 7.73; fused SoA round 3: 6.10 for 5.44;
scratch AoS round 5: 6.70 for 6.30) are left out of the Charpy columns
(with them: base 1.353, scratch 1.095, fused/fused 1.078; tables in
`statistics-charpy.md`, all runs); none in the rolling test.

| ms per step | Charpy, 8.8 M hexahedra | rolling, 8.4 M hexahedra |
|---|---|---|
| base, AoS | 7.716 ± 0.046 (4 runs) | 8.241 ± 0.032 |
| base, SoA | 5.832 ± 0.037 | 6.309 ± 0.113 |
| deriv, AoS | 6.399 ± 0.071 | 6.841 ± 0.035 |
| scratch, AoS | 6.306 ± 0.059 (4 runs) | 6.782 ± 0.043 |
| fused, AoS | 5.985 ± 0.109 | 6.427 ± 0.056 |
| fused, SoA | 5.414 ± 0.039 (4 runs) | 5.809 ± 0.025 |

| AoS / SoA | Charpy | rolling |
|---|---|---|
| as in the tables: `base` AoS / `base` SoA | **1.323** (1.314 to 1.333) | **1.306** (1.286 to 1.322) |
| derivatives component by component: `deriv` AoS / `base` SoA | **1.097** (1.087 to 1.109) | **1.084** (1.068 to 1.098) |
| both internal arrays component by component: `scratch` AoS / `base` SoA | **1.081** (1.072 to 1.092) | **1.075** (1.058 to 1.089) |
| no array of the derivatives in either: `fused` AoS / `fused` SoA | **1.106** (1.091 to 1.124) | **1.106** (1.098 to 1.115) |
| section of the integration (derivatives, gradients, behaviour): `scratch` / `base` SoA | 1.115 | 1.098 |
| the same, `fused` / `fused` | 1.167 | 1.160 |
| `fused` AoS against the SoA of the tables (`base`) | 1.026 | 1.019 |

| other ratios | Charpy | rolling |
|---|---|---|
| `deriv` AoS / `base` AoS | 0.811 | 0.830 |
| `scratch` AoS / `deriv` AoS (inverses of the jacobians) | 0.985 (0.974 to 0.997) | 0.991 (0.985 to 0.998) |
| `fused` AoS / `scratch` AoS | 0.949 | 0.948 |
| `fused` SoA / `base` SoA | 0.928 | 0.921 |

- **The layout of the array of the derivatives makes 70 % of the gap**: in
  AoS it costs 1.3 to 1.4 ms per step (Charpy: 7.72 to 6.40), the gap with
  SoA goes from 1.88 ms to 0.57 ms (Charpy) and from 1.93 to 0.53 ms
  (rolling).
- **The inverses of the jacobians weigh nothing measurable** (1 to 1.5 %,
  at the limit of the noise), as already seen with patch 0320.
- **What remains is the layout of the materials**: 0.47 to 0.57 ms per
  step, 1.08 to 1.10 (1.11 without the array of the derivatives in either
  layout, whose fused kernel gains more in SoA than in AoS).
- **The fused kernel is faster in both layouts**: 5 % per step in AoS (8 %
  on the integration), 7 to 8 % in SoA (12 %); the register pressure of
  the fused kernel does not undo the saved traffic (kernels below). With
  it, the AoS step is within 2 to 3 % of the SoA step of the tables.

## Kernels

One computation per variant and layout traced by rocprofv3 (first
process, one MI300A, 1000 steps), ms per step; `kernels-*.txt` of the
last rounds:

| Charpy | base AoS | base SoA | deriv AoS | scratch AoS | fused AoS | fused SoA |
|---|---|---|---|---|---|---|
| derivatives of the unknowns | 2.04 | 0.89 | 0.87 | 0.87 | | |
| gradients | 0.98 | 0.67 | 0.95 | 0.89 | 1.44 | 1.12 |
| behaviour | 1.54 | 1.21 | 1.50 | 1.50 | 1.50 | 1.23 |
| inner forces | 0.81 | 0.83 | 0.83 | 0.82 | 0.84 | 0.84 |
| restriction (E-vector) | 0.11 | 0.11 | 0.11 | 0.11 | 0.11 | 0.11 |
| restriction transposed | 0.90 | 0.91 | 0.90 | 0.90 | 0.90 | 0.90 |
| all the kernels | 6.73 | 4.96 | 5.52 | 5.43 | 5.13 | 4.55 |

| rolling | base AoS | base SoA | deriv AoS | scratch AoS | fused AoS | fused SoA |
|---|---|---|---|---|---|---|
| derivatives of the unknowns | 2.18 | 0.93 | 0.91 | 0.91 | | |
| gradients | 0.99 | 0.69 | 0.96 | 0.96 | 1.49 | 1.16 |
| behaviour | 1.64 | 1.37 | 1.64 | 1.67 | 1.64 | 1.39 |
| inner forces | 0.82 | 0.82 | 0.83 | 0.84 | 0.82 | 0.83 |
| restriction transposed | 1.06 | 0.98 | 1.02 | 1.02 | 0.94 | 0.95 |
| all the kernels | 7.21 | 5.29 | 5.86 | 5.91 | 5.37 | 4.83 |

- The kernel of the derivatives costs 2.04 to 2.18 ms when it writes point
  by point and 0.87 to 0.93 ms component by component, whatever the layout
  of the materials: its AoS penalty, 1.2 ms, is two thirds of the 1.77 to
  1.92 ms of the kernels in AoS.
- The layout of the materials costs in two kernels: the kernel of the
  gradients, which writes the deformation gradients (9 values per point,
  +0.22 to 0.31 ms), and the kernel of the behaviour, which reads and
  writes the states (+0.27 to 0.33 ms); the kernel of the inner forces,
  which reads the stresses, costs the same in both layouts.
- The fused kernel replaces the two kernels of the gradients: 1.44 ms for
  1.76 in AoS, 1.12 for 1.56 in SoA (Charpy).

## Same results

- All the histories of the measurements (5 rounds and the traced
  computations: 36 per case, all the variants and both layouts) are the
  same to the bit as the one of the first AoS computation of `base` (all
  the columns but the wall clock, 17 significant digits;
  `cases/charpy/same-histories.py`).
- GradientsKernelsTest (mfem-mgis) computes the gradients of each material
  of its 21 cases again with the derivatives stored component by
  component, the inverses of the jacobians stored component by component,
  the derivatives not stored (fused), and both, from gradients set to NaN,
  and compares them to the default ones bit for bit: 84 variant
  computations the same to the bit, on the host, on the debug device of
  MFEM and on a MI300A (`--device hip`).

## Tests and mutations

The build of patch 0321 was made on a login node (no GPU there: its
programs can't run), its tests kept in the campaign directory and run on a
node (job 6156790, `cases/charpy/adastra/gpu-tests.sh`): 63 tests, all
passed (CentralDifferenceTimeIntegratorTest on the host and with the
kernels on a MI300A, GradientsKernelsTest on the host, the debug device,
with threads and on a MI300A, ElementsGeometryTest, the 27 tests of the
Charpy case, among which `charpy-kernels-mesh-points-soa`,
`charpy-kernels-fused` and `charpy-gpu-{PointByPoint,ComponentByComponent}-byNODES-fused`,
and the 21 tests of the rolling case). Mutations (`mutations.py`), each
built into GradientsKernelsTest and detected by it:

| mutation | change | failed checks |
|---|---|---|
| g1 | fused path: derivatives with respect to the reference coordinates transposed | 42 |
| g2 | layout of the stored derivatives ignored by the kernel of the gradients (read point by point) | 21 |
| g3 | fused path: values of the unknowns of another element | 42 |

A first run of the tests (job 6155582) found that the fused mode broke the
F-bar formulation (42 checks: its kernel of the centers reads the stored
derivatives at the centers of the elements): fixed before the
measurements, as described above.

## Jobs

| job | nodes | duration | content |
|---|---|---|---|
| 6154848, 6154849 | 2 | 14 and 9 min | first attempt: the jobs, held while the build moved to the login node, kept the script of their submission, older than the parsing of the settings of the variants: only `base` ran (left out) |
| 6155582 | 1 | 8 min | first tests (F-bar defect, see above; the default library of the cases not kept with their tests) |
| 6156790 | 1 | 12 min | tests and mutations of the final build |
| 6156791 | 2 | 14 min | Charpy, 4 variants, 5 rounds, traces |
| 6156792 | 2 | 15 min | rolling, the same |

Campaign directory: `/lus/scratch/RES1/genden15/tchenaille/layout-fairness-2026-12-03`
(build of patch 0321 on login8, tests in `tests/`, logs in `logs/`).

## Files

- `runs/`: for each round of each variant, `series.txt` and the outputs of
  the computations (profile of the sections), `kernels-*.txt` of the traced
  computations;
- `statistics-charpy.md`, `statistics-rolling.md`: all the runs
  (`make-tables.sh`, `cases/charpy/adastra/settings-variants.py`).
