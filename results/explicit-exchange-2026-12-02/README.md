# Explicit dynamics on the MI300A, two nodes: states updated by exchange (A), then inverse jacobians in the layout of the points (B) (02/12/2026)

The two cases of Manta in explicit dynamics (Charpy impact test of its
gallery, rolling of a billet) measured again on two nodes of the MI300A
partition of Adastra (8 MI300A, 192 cores) after two changes of mfem-mgis,
in the format of `results/explicit-statistics-2026-12-02` (the numbers
"before" below come from there and from the READMEs of the two cases):

- **A**: the states of the materials are updated at the end of a time step
  by an exchange of the arrays of the two states instead of copies
  (mfem-mgis patch 0318);
- **B**: A, and the inverses of the jacobians of the elements are stored in
  the layout of the data of the points (mfem-mgis patch 0320).

AoS is the layout of Manta; these are the times of the prototype in each
layout: Manta itself was not run. Jobs `fm-charpy-xa-*` (A) and
`fm-charpy-xb-*` (B) of 02/12/2026 evening, scripts of
`cases/charpy/adastra/`.

## Headline numbers

Time per step (ms) over the first 1000 steps, same mesh, steps and time
step for all. GPUs: mean, standard deviation, smallest and largest value of
the runs kept; the slower runs are left out with the criterion stated
before the measurements (more than 2 % above the median of their group and
one process late in the residual and in the constraints) and are listed
with their numbers in "Runs left out". Cores: one run per allocation. The
interval of AoS / SoA is a bootstrap interval at 95 %.

### A: update of the states by exchange

| two nodes (8 MI300A or 192 cores) | Charpy, 8.8 M hexahedra, 27 M unknowns | rolling, 8.4 M hexahedra, 25.6 M unknowns |
|---|---|---|
| cores, AoS | 131.1 (one run, job 6143602) | 115.3 (job 6143603) |
| cores, SoA | 179.5, 1.37 times slower | 167.8, 1.45 times slower |
| GPUs, AoS | 7.72 ± 0.17 (7.52 to 8.08; 9 runs of 10, 2 allocations) | 8.25 ± 0.08 (8.10 to 8.39; 9 runs of 10, 2 allocations) |
| GPUs, SoA | 5.87 ± 0.06 (5.75 to 5.92; 10 runs) | 6.25 ± 0.10 (6.13 to 6.43; 9 runs of 10) |
| GPUs: AoS / SoA | **1.32** (1.304 to 1.330; 1.33 and 1.30 per allocation) | **1.32** (1.309 to 1.328; 1.33 and 1.30 per allocation) |
| GPUs in SoA against cores in AoS | **22.2** (allocation where both ran: 131.1 for 5.89) | **18.7** (115.3 for 6.18) |
| GPUs in AoS against cores in AoS | 16.7 | 14.0 |

Whole simulations (wall time from the launch of the program to its end,
initialisation included; in brackets the time of the loop over the steps):

| two nodes | steps | cores, AoS | GPUs, AoS | GPUs, SoA | GPUs: AoS / SoA | GPUs in SoA against cores in AoS |
|---|---|---|---|---|---|---|
| Charpy, 1 ms (one job per layout) | 327,865 | not run: 14.5 to 15.3 hours* | **2794.3 s** (2780.9 s; 8.48 ms per step; third attempt, see "Whole Charpy runs which stopped progressing") | **2193.4 s** (2179.7 s; 6.65 ms per step) | **1.27** (1.28 on the loops) | 24 to 25* |
| rolling, 0.02 s (one allocation: AoS, SoA, SoA, AoS) | 20,497 | 2459.7 s (2388.4 s; 116.5 ms per step), measured with the build B (job 6144162, other nodes) | **184.5 s** (183.9 and 185.0; loop 171.6 s, 8.35 ms per step) | **146.2 s** (148.1 and 144.3; loop 131.8 s, 6.41 ms per step) | **1.26** (1.30 on the loops) | 16.8 (18.1 on the loops; cores of the job of B) |

The AoS run of A and the SoA run of B each needed three attempts: four
whole runs of the Charpy case out of eight stopped progressing (see "Whole
Charpy runs which stopped progressing").

\* Estimate, not a measurement: the cores were not run on the whole Charpy
simulation. 158.75 ms per step on the cores in AoS after the impact of the
striker (steps 850 to 1000 of the run of job 6143602), times 327,865 steps,
gives 14.5 hours; on the GPUs the whole simulation costs up to 6 % more per
step than these steps (6.65 ms for 6.30 in SoA, 8.48 for 8.42 in AoS),
which would give up to 15.3 hours on the cores.

### B: A with the inverses of the jacobians in the layout of the points

| two nodes (8 MI300A or 192 cores) | Charpy | rolling |
|---|---|---|
| cores, AoS | 130.7 (one run, job 6144160) | 119.9 (job 6144161) |
| cores, SoA | 189.9, 1.45 times slower | 171.0, 1.43 times slower |
| GPUs, AoS | 7.70 ± 0.09 (7.61 to 7.83; 4 runs of 5) | 8.29 ± 0.06 (8.21 to 8.37; 4 runs of 5) |
| GPUs, SoA | 5.81 ± 0.05 (5.75 to 5.86; 4 runs of 5) | 6.33 ± 0.05 (6.28 to 6.39; 5 runs) |
| GPUs: AoS / SoA | **1.32** (1.309 to 1.341) | **1.31** (1.298 to 1.320) |
| GPUs in SoA against cores in AoS | **22.5** | **18.9** |
| GPUs in AoS against cores in AoS | 17.0 | 14.5 |

| two nodes | steps | cores, AoS | GPUs, AoS | GPUs, SoA | GPUs: AoS / SoA | GPUs in SoA against cores in AoS |
|---|---|---|---|---|---|---|
| Charpy, 1 ms (one job per layout) | 327,865 | not run: 14.4 to 15.0 hours* | **2808.7 s** (2790.2 s; 8.51 ms per step) | **2136.0 s** (2120.8 s; 6.47 ms per step; third attempt) | **1.31** (1.32 on the loops) | 24 to 26* |
| rolling, 0.02 s (one allocation: AoS, SoA, SoA, AoS, then the 192 cores) | 20,497 | **2459.7 s** (2388.4 s; 116.5 ms per step; initialisation 71 s) | **184.4 s** (loop 171.4 s, 8.34 ms per step; the other run is a slower run: 205.5 s) | **146.6 s** (146.4 and 146.7; loop 133.8 s, 6.51 ms per step) | **1.26** (1.28 on the loops) | **16.8** (17.9 on the loops; 13.3 and 13.9 for the GPUs in AoS) |

\* Same estimate with the run of the cores of job 6144160 (157.57 ms per
step after the impact; on the GPUs the whole simulation costs 4 to 5 % more
per step than these steps: 6.47 ms for 6.19 in SoA, 8.51 for 8.21 in AoS).

### What the two changes give

| two nodes, ms per step over the first 1000 steps | before (copies) | A (exchange) | B (A and jacobians) |
|---|---|---|---|
| Charpy, GPUs, AoS | 9.06 | 7.72 | 7.70 |
| Charpy, GPUs, SoA | 7.18 | 5.87 | 5.81 |
| Charpy, GPUs: AoS / SoA | 1.26 (1.24 to 1.28) | 1.32 (1.304 to 1.330) | 1.32 (1.309 to 1.341) |
| Charpy, cores, AoS | 148.1 | 131.1 | 130.7 |
| Charpy, GPUs in SoA against cores in AoS | 20.6 | 22.2 | 22.5 |
| rolling, GPUs, AoS | 9.64 | 8.25 | 8.29 |
| rolling, GPUs, SoA | 7.48 | 6.25 | 6.33 |
| rolling, GPUs: AoS / SoA | 1.29 (1.275 to 1.306) | 1.32 (1.309 to 1.328) | 1.31 (1.298 to 1.320) |
| rolling, cores, AoS | 133.9 | 115.3 | 119.9 |
| rolling, GPUs in SoA against cores in AoS | 17.9 | 18.7 | 18.9 |

| two nodes, whole simulations, wall time (s) | before (copies) | A (exchange) | B (A and jacobians) |
|---|---|---|---|
| Charpy, GPUs, AoS | 3314.7 | 2794.3 | 2808.7 |
| Charpy, GPUs, SoA | 2507.5 | 2193.4 | 2136.0 |
| Charpy, GPUs: AoS / SoA | 1.32 | 1.27 | 1.31 |
| rolling, GPUs, AoS | 213.9 | 184.5 | 184.4 |
| rolling, GPUs, SoA | 164.7 | 146.2 | 146.6 |
| rolling, GPUs: AoS / SoA | 1.30 | 1.26 | 1.26 |
| rolling, cores, AoS | 2747.6 | | 2459.7 |
| rolling, GPUs in SoA against cores in AoS | 16.7 | 16.8 (cores of B) | 16.8 |

- **A removes the copies, on the GPUs and on the cores**: 1.2 to 1.4 ms
  per step less on the GPUs in both layouts (section of the update of the
  states: 1.17 to 1.36 ms before, 0.03 ms now), that is 14 to 15 % of an
  AoS step and 16 to 18 % of a SoA step; 11 to 14 % less on the cores in
  AoS (other allocations before and after, one run after). The
  copies cost the same in both layouts, so the ratio AoS / SoA goes from
  1.26 to 1.29 up to 1.32, and the GPUs in SoA gain a little more than the
  cores in AoS (20.6 to 22.2, 17.9 to 18.7).
- **On the whole simulations AoS gains more time than SoA, and the ratio
  AoS / SoA does not rise**: 506 to 520 s (AoS) and 314 to 372 s (SoA) of
  3315 and 2508 s for the Charpy case, 29 s and 18 s of 214 and 165 s for
  the rolling test, 288 s of 2748 s on the cores; AoS / SoA is
  1.27 to 1.31 for 1.32 (Charpy) and 1.26 for 1.30 (rolling). The
  initialisation (13 to 15 s) weighs more in shorter runs (ratios of the
  loops of the rolling test: 1.30 and 1.28 for 1.33), and these whole runs
  with the copies and with the exchange were made on different nodes,
  hours apart. In them the section of the integration costs more in SoA
  with the exchange than with the copies (3.77 ms per step for 3.64 over
  the whole Charpy simulation, 3.80 for 3.55 over the whole rolling test,
  the same in A and in B) and a little less in AoS (5.70 and 5.73 for
  5.83; 5.67 and 5.69 for 5.73). **Measured again with the same
  executables on the same nodes** (see "Exchange against the copies on the
  same nodes"): per step each layout gets back what its copies cost and
  the ratio rises from 1.29 to 1.32 in both cases; the higher cost of the
  integration in SoA is real for the rolling case (3 to 4 %: the kernels
  of the behaviour and of the gradients are slower when the copy kernels
  are gone), absent for the Charpy case over its first 1000 steps, and a
  part of it is given back by the rest of the step. The ratios of the
  whole simulations which do not rise are within what the pairs of nodes
  give with the same code.
- The whole runs of a layout differ by 3 % from one pair of nodes to the
  other with the same code (AoS, A, steps 1000 to 49,000 of three runs:
  8.54, 8.58 and 8.81 ms; `windows-whole-charpy.md`). The SoA run of A is
  the slowest of the three complete or partial SoA runs (6.65 ms per step
  for 6.47 and 6.55); against the complete run of B it has the same
  integration (3.77 ms) and loses its time in the residual, where the
  hosts weigh (2.41 ms for 2.33, 0.22 ms between its processes for 0.10).
  The ratio of A for the Charpy case, 1.27, comes from this run; against
  the SoA run of B, the AoS run of A gives 1.31.
- **B changes nothing measurable** (see "B against A on the same nodes"):
  per step, B / A is 1.011 (AoS) and 0.996 (SoA) for the Charpy case, 1.002
  and 0.997 for the rolling case, each within its interval, the two builds
  measured in turn on the same nodes. The differences between the columns
  A and B above are differences between allocations.
- Histories: the same bit for bit before, with A and with B, in AoS and in
  SoA (see "Validation").

## B against A on the same nodes

Before B the inverses of the jacobians were stored as
`mfem::GeometricFactors` does (`nq x dim x dim x ne`: component by
component inside each element, the 8 points of an element side by side),
**in the AoS runs as in the SoA runs**. With B the AoS runs read them point
by point (the 9 components of a point side by side) and the SoA runs
component by component over all the points. So in B "AoS" means that
everything stored at the points is in AoS, as in a code with this layout
fixed, while the AoS of A (and of all the earlier measurements) still had
the geometry by blocks of elements. A larger ratio AoS / SoA in B could
have come from AoS becoming slower as well as from SoA becoming faster: it
is neither.

Jobs 6144160 (Charpy, a[1034,1037]) and 6144161 (rolling, a[1043-1044]),
`variants.slurm`: the builds A and B in turn in 5 rounds (the order of the
builds and of the layouts changing from one round to the next), 1000 steps
(`variants-charpy.md`, `variants-rolling.md`). Time per step in ms, runs
kept; "integrate" is the section of the step holding the derivatives of the
unknowns, the gradients, which read the inverses of the jacobians, and the
behaviour: the hosts of the nodes disturb it less than the whole step (the
inner forces, which read the inverses too, are in the section of the
residual, where the slower runs lose their time):

| | A | B | B / A (bootstrap 95 %) | integrate: A | B | B / A (bootstrap 95 %) |
|---|---|---|---|---|---|---|
| Charpy, AoS | 7.610 (5 runs) | 7.697 (4) | 1.011 (1.000 to 1.024) | 5.514 | 5.534 | 1.004 (0.997 to 1.010) |
| Charpy, SoA | 5.840 (5) | 5.814 (4) | 0.996 (0.984 to 1.007) | 3.814 | 3.779 | 0.991 (0.973 to 1.003) |
| rolling, AoS | 8.276 (4) | 8.291 (4) | 1.002 (0.991 to 1.013) | 5.938 | 5.930 | 0.999 (0.990 to 1.007) |
| rolling, SoA | 6.350 (4) | 6.333 (5) | 0.997 (0.987 to 1.008) | 4.120 | 4.117 | 0.999 (0.992 to 1.007) |

Kernels of one MI300A (rocprofv3, one trace per layout and per build, ms
per step; the traces of A come from other nodes, jobs 6143602 and 6143603):

| | Charpy, AoS: A | B | Charpy, SoA: A | B | rolling, AoS: A | B | rolling, SoA: A | B |
|---|---|---|---|---|---|---|---|---|
| gradients (reads the inverses) | 0.84 | 0.87 | 0.70 | 0.67 | 1.01 | 0.88 | 0.73 | 0.71 |
| inner forces (reads the inverses) | 0.82 | 0.80 | 0.84 | 0.82 | 0.83 | 0.82 | 0.86 | 0.83 |
| derivatives of the unknowns | 2.13 | 2.04 | 0.84 | 0.89 | 2.28 | 2.24 | 0.93 | 0.89 |
| behaviour | 1.47 | 1.51 | 1.22 | 1.20 | 1.66 | 1.59 | 1.44 | 1.40 |
| restriction transposed | 0.90 | 0.92 | 0.90 | 0.90 | 0.99 | 0.94 | 0.94 | 0.90 |
| all the kernels | 6.6 | 6.6 | 5.0 | 4.9 | 7.3 | 7.0 | 5.4 | 5.2 |

The two kernels which read the inverses of the jacobians change by - 4 to
+ 4 % (- 13 % for the gradients of the rolling case in AoS), as the
kernels which do not read them (- 4 to + 6 %): one trace per case does not
separate 0.03 ms. The layout of the inverses of the jacobians is
therefore not an argument for or against either layout on these cases;
the difference between AoS and SoA is in the kernel of the derivatives of
the unknowns (2.0 to 2.3 ms in AoS for 0.8 to 0.9 in SoA), which does not
read the inverses, in the behaviour and in the gradients, as before.

Only the inverses follow the layout: the determinants and the weights of
the points are one value per point, stored in the same way in both
layouts.

## Exchange against the copies on the same nodes

The comparisons above of the exchange with the copies are made across
campaigns, on different nodes. Here the executables of B run with the
exchange and with the copies (`--no-exchange-states`) in turn on the same
two nodes (`variants.slurm`): 1000 steps, 3 rounds, both layouts, both
cases (jobs 6145511, Charpy, a[1064,1111], and 6145512, rolling,
a[1021,1102]), then 5000 steps of the rolling case, one run (job 6145806,
a[1002,1020]), each time with one traced run per policy and per layout
(process 0: kernels, memory copies, allocations), and once more with the
GPUs sampled (job 6145961). Made to explain the
section of the integration of the whole simulations (see "What the two
changes give"). Files: `policies-*.md`, `sections-policies.md`,
`windows-policies-*.md`, `kernel-launches-policies-*.md`.

Time per step in ms (means of the runs; "integration" is the section of
the profile, with the interval of the ratio by bootstrap at 95 %):

| | Charpy, AoS | Charpy, SoA | rolling, AoS | rolling, SoA | rolling, 5000 steps, AoS | SoA |
|---|---|---|---|---|---|---|
| copies | 9.060 | 7.014 | 9.486 | 7.356 | 9.575 | 7.439 |
| exchange | 7.710 | 5.84 (see below) | 8.107 | 6.151 | 8.253 | 6.264 |
| gain of the exchange | 1.35 | 1.17 | 1.38 | 1.21 | 1.32 | 1.18 |
| section of the update with the copies | 1.20 | 1.14 | 1.35 | 1.24 | 1.34 | 1.23 |
| AoS / SoA: copies, then exchange | 1.29, then 1.32 | | 1.29, then 1.32 | | 1.29, then 1.32 | |
| integration: copies | 5.712 | 3.763 | 5.812 | 3.904 | 5.592 | 3.621 |
| integration: exchange | 5.597 | 3.757 | 5.830 | 4.033 | 5.649 | 3.771 |
| integration: exchange / copies | 0.980 (0.974 to 0.988) | 0.998 (0.995 to 1.002) | 1.003 (0.999 to 1.007) | 1.033 (1.028 to 1.039) | 1.010 (one run) | 1.042 (one run) |

Charpy in SoA with the exchange: 5.835 and 5.848 (traced run) for the two
runs without a late process; the two others have one (6.064, and 6.349,
which is left out: slower run).

What this test shows:

1. **Per step, on the same nodes, the exchange gives what was expected.**
   Each layout gets back about what its copies cost (SoA 1.17 to 1.21 ms
   for 1.14 to 1.24; AoS 1.32 to 1.38 for 1.20 to 1.35), and AoS / SoA
   rises from 1.29 to 1.32 in both cases, over 1000 steps and over 5000.
   The ratios of the whole simulations, which do not rise, compare runs
   made on different nodes: their differences (0.02 to 0.05) are within
   what the pairs of nodes give with the same code.
2. **The higher cost of the integration in SoA is real for the rolling
   case**: 3.3 % with the exchange over 1000 steps (+ 0.13 ms; four runs
   per policy with the traced ones, 3.898 to 3.912 ms against 3.998 to
   4.057) and 4.2 % over 5000 steps (+ 0.15 ms; + 0.25 ms was seen on the
   whole tests across allocations). The rest of the step gives a part of
   it back (residual - 0.08 ms, setup - 0.05 ms). For the Charpy case in
   SoA there is none over its first 1000 steps (0.998); in AoS the
   integration costs 2 % less with the exchange for the Charpy case and
   0.3 to 1 % more for the rolling case.
3. **Along the run the gain of the exchange erodes a little** (rolling,
   5000 steps, `windows-policies-rolling-5000.md`): 1.25 ms in SoA over
   the steps 250 to 1000, 1.12 to 1.19 ms afterwards; 1.37 ms, then 1.29
   to 1.35 ms in AoS. The whole rolling tests show the same within each
   run: with the exchange the steps after the first 2000 cost 0.08 to
   0.14 ms more than the steps 500 to 1000 in SoA (0.04 to 0.12 in AoS),
   and 0.01 ms at most with the copies in SoA in the runs of the
   afternoon. On the same nodes the cost with the copies rises too after
   the step 1000 (0.08 to 0.13 ms in SoA), less than with the exchange
   (0.14 to 0.22 ms).
4. **Kernels** (traces of process 0; `kernel-launches-policies-*.md`): in
   SoA, with the exchange, the kernel of the behaviour and the one of the
   gradients are slower from the first steps on, and the others are not:

   | rolling, SoA, ms per launch | 1000 steps: copies | exchange | 5000 steps: copies | exchange |
   |---|---|---|---|---|
   | behaviour | 1.300 | 1.378 (+ 6 %) | 1.318 | 1.440 (+ 9 %) |
   | gradients | 0.668 | 0.691 (+ 3 %) | 0.682 | 0.728 (+ 7 %) |
   | derivatives of the unknowns | 0.899 | 0.908 | 0.907 | 0.933 (+ 3 %) |
   | inner forces | 0.818 | 0.832 | 0.843 | 0.849 |
   | restriction transposed | 0.941 | 0.917 | 0.999 | 0.973 |
   | copies of the update (three kernels) | 1.215 | none | 1.263 | none |

   In AoS the same kernels do not move over 5000 steps (behaviour 1.652
   for 1.642, gradients 0.926 for 0.950). For the Charpy case over 1000
   steps: behaviour + 4 % and gradients + 6 % in SoA with - 4 % on the
   derivatives of the unknowns (sum of the three + 1.5 %, section
   unchanged); - 6 %, - 8 % and + 5 % in AoS (sum - 2 %).
5. **What it is not** (candidates checked):
   - not a transfer: the memory copies are the same in both policies
     (1111 from the host to the device and 1002 back per 1000 steps of the
     rolling case, 0.09 s in all), and no kernel is added;
   - not the allocations: same allocations in both policies, each array of
     the data of the points starting on a 2 MiB boundary;
   - not a difference between the two sets of arrays, which exchange their
     roles at each step: the launches of odd and of even rank of each
     kernel have the same mean duration within 0.5 %;
   - not noise between allocations for the rolling case in SoA (same
     nodes, intervals apart);
   - not the clocks of the GPUs: sampled every 2 s on the first node during
     runs of 5000 steps of the rolling case (job 6145961, a[1011,1045],
     `gpu-state-policies-rolling-5000.md`), sclk is not lower with the
     exchange (means of 1.61 to 1.68 GHz per GPU against 1.53 to 1.59 with
     the copies), for the same temperatures (65 to 67 °C) and 476 to 484 W
     per GPU against 478 to 500 W. The two runs of this job with the
     exchange are slower runs (late process: 9.17 and 6.99 ms per step):
     its times per step are not used.
6. **What remains**: the kernels which slow down are the two which read
   and write the arrays of the states, in the layout where each component
   is a stream of its own, and they do the same work bit for bit on
   arrays which are equivalent. With the copies, three kernels have just
   gone through these arrays at the end of the step before (1.2 ms of
   memory traffic). A state of the memory system of the device kept warm
   for these arrays by the copy kernels (address translation, caches)
   would give this picture; the tools used here do not measure it, and
   it is not established.

In short: the exchange removes the copies (1.1 to 1.35 ms per step on the
GPUs) and, on the same nodes, each layout gets this time back and AoS /
SoA rises from 1.29 to 1.32; the ratios of the whole simulations which do
not rise are differences between pairs of nodes. In SoA the two kernels
which read and write the arrays of the states run 3 to 9 % slower in the
rolling case once the copy kernels are gone (0.13 to 0.15 ms per step, a
tenth of the gain): measured, and explained neither by transfers, nor by
the allocations, the roles of the arrays or the clocks.

## What changed

### A: update of the states by exchange of their arrays

At the end of a time step, the update of a behaviour integrator copied the
arrays of the state at the end of the time step (gradients, thermodynamic
forces, internal state variables: three arrays for the law of the two
cases) in the ones of the state at the beginning of the time step. In
explicit dynamics these copies were the largest kernel of a step in SoA
(2.4 ms per step on one MI300A for 2.2 M hexahedra, 1.2 to 1.4 ms per
step on two nodes), and they do not depend on the layout.

mfem-mgis patch 0318 exchanges the arrays of the two states instead
(`Material::exchangeMaterialStates`): the `mfem::Vector` of the two states
are swapped, with their copies on the host and on the device, and the
views of MGIS with them. No value is read or written, on the cores or on
the GPUs. MGIS is not changed.

Design, after an audit of every reader and holder of the two states in
mfem-mgis, the cases, the examples and mm-opera-hpc:

- **Readers of the state at the end of the time step after an update.**
  The library has two (prediction at the beginning of the time step from
  the inner forces of the last state; default start of the fixed point
  solver), and programs run post-processings after the update (`ex2`).
  After an exchange this state holds the state of the step before: it is
  marked outdated. The next integration of the behaviours which is not a
  prediction clears the mark (it computes this state again at all the
  points); any other access (accessors of `MaterialArrays`,
  synchronizations on the host, residual and tangent operator of the
  problems) first copies the state at the beginning of the time step in
  it. Readers see what a copy would have given; the copy is only made
  when somebody reads.
- **Second update without integration.** It does nothing (the mark is
  set): no silent swap back.
- **Pointers kept across the steps.** `ex8` gives once the gradients of
  its mechanical material to its thermal material (external state
  variables with the `EXTERNAL_STORAGE` mode); after an exchange such a
  pointer designates the other state, and nothing can detect its holder.
  The exchange is therefore a policy of the material
  (`Material::setStatesUpdatePolicy`), the copy staying the default: the
  existing programs are not changed, a material whose arrays are shared
  keeps the copy, the point-wise models always copy. The two cases ask for
  the exchange (`--exchange-states`, their default; `--no-exchange-states`
  gives the copies back).
- Not chosen: an exchange on the device only with fixed host pointers
  (transparent for the holders, but nothing for the cores, and a swap of
  the contents at each host access on odd steps); a change of contract for
  everybody (breaks `ex8` silently).

### B: inverses of the jacobians in the layout of the data of the points

mfem-mgis patch 0320: `ElementsJacobians::invJ` holds the `dim x dim`
components of the inverse at each of the `nq x ne` points of a rule, point
by point (`invJ[i + dim * j + dim * dim * p]`) or component by component
(`invJ[p + nq * ne * (i + dim * j)]`), as told by
`ElementsJacobians::layout`; `computeElementsGeometry` takes the layout,
and a problem gives the one of the gradients of its materials
(`MultiMaterialNonLinearIntegrator::getMeshPointsDataLayout`: component by
component on a GPU unless asked otherwise, as for the arrays of the
materials). All the kernels reading the inverses (gradients, inner forces,
stiffness matrices, FBar, Faltus) take the two strides given by
`getInverseJacobiansStrides`: one code path, no copy of the former layout
left. Same values stored elsewhere: nothing changes in the results. The
determinants and the weights are unchanged (one value per point).

## Validation

### A

- `MaterialArraysTest` of mfem-mgis, on the host and on the debug device
  of MFEM (which stops the program on an access to an invalid copy):
  views of MGIS exchanged with the arrays, no copy nor synchronization by
  the exchange, state at the end of the time step read through the arrays
  (kernel) and through MGIS after a synchronization, second exchange,
  state discarded by an integration, revert and copy after an exchange;
  two policies on a problem with a view held across the update, two time
  steps giving the same states bit for bit.
- `CentralDifferenceTimeIntegratorTest` with both policies, on the host,
  with the kernels and on a MI300A. With the exchange forced it found one
  hole, fixed before the measurements: the residual computed element by
  element read the state at the end of the time step directly when `Mult`
  was called after an update.
- Tests of the cases: 23 out of 23 (Charpy) and 21 out of 21 (rolling),
  12 of them new (update by copy: sequential, kernels on the host, GPU in
  the two layouts and the two orderings).
- **Histories bit for bit**: 300 steps of the Charpy case and 400 of the
  rolling case, 4 processes, executables before the exchange, new ones
  with copies, new ones with exchange: the same in the 16 configurations
  (2 cases x cores and 4 MI300A x AoS and SoA x byNODES and byVDIM), on
  the first build (`validation/histories-bit-for-bit-6143120.txt`) and on
  the final sources of the patch, after the fix of `Mult`
  (`validation/cases-tests-and-histories-6143514.txt`, with the tests of
  the cases).
- Whole simulations: the histories of the whole Charpy simulation (327
  lines over 327,865 steps) and of the whole rolling test are the ones of
  the runs with the copies, bit for bit, in AoS and in SoA
  (`whole-simulations-*.md`).
- Mutations: 9 out of 9 detected by `MaterialArraysTest`
  (`cases/charpy/adastra/mutations.py`, x1 to x9: views of MGIS not
  exchanged, second exchange swapping back, state not marked outdated,
  not restored by the accessors or by the synchronization, restoration
  without copy on the host and on the device, policy ignored;
  `validation/mutations-6143120.txt`).
- Whole test-suite of mfem-mgis (339 tests) with the exchange forced for
  all the materials (`MFEM_MGIS_STATES_UPDATE_POLICY=Exchange`), on the
  host and on the host with the kernels
  (`validation/suite-exchange-forced-6143514.txt`): no test fails because
  of the exchange. On the host 325 pass in the run, 9 more when run again
  (one which did not finish while 6 tests ran at a time, and the 8 after
  it, which the run did not start), one segmentation fault under the same
  load passes alone with both policies; the 4 variants of
  `FixedPointSolverTest` fail in the same way with the copies. With the
  kernels on the host 324 pass; the same 4 and two tests of `TwoLayerCube`
  fail in the same way with the copies, the test which did not finish
  passes alone, and the 8 after it were not run in this mode. The mode of
  the kernels on a MI300A was not reached by this run of the whole suite
  (time limit of the job); the tests of the arrays of the materials and of
  the central differences pass in it.
- Build used by the measurements A: a copy of the validated build
  (`exchange-A-2026-12-02`), frozen for the campaign. Its compiled sources
  are the final ones of the patch 0318 (same checksums of the sources of
  mfem-mgis and of the cases in the archives of the two builds), and the
  tests of the cases and the histories were checked again on the final
  build (job 6143514): the same bit for bit.

### B

- `ElementsGeometryTest` compares, for each mesh and rule, the inverses
  stored in the two layouts with the ones of `mfem::GeometricFactors`,
  component by component.
- Tests of mfem-mgis reading the inverses and their users (geometry,
  kernels of the gradients, of the inner forces and of the stiffness
  matrices, FBar, Faltus, heat transfer, micromorphic damage, central
  differences, batch integration: 69 tests), in four modes: kernels on the
  host and on a MI300A, data of the points point by point and component by
  component (`validation/jacobians-kernels-tests-6143575-6144247.txt`): 68
  pass in each of the two host modes and on the MI300A component by
  component and point by point, the other one
  (`TwoLayerCube-1-MatrixFreeExecution`) failing in the same way before
  the patch. On the MI300A the 68 were gathered in three jobs, one test at
  a time: the first job reached its time limit (five parallel tests then
  failed in 0.1 s, and pass in the last job), and one test needs 205 s
  alone (`HeatTransferKernelsTest`; stopped at its limit of 240 s when two
  runs shared the MI300A).
- Tests of the cases: 23 out of 23 and 21 out of 21.
- **Histories bit for bit**: the same as before in the 16 configurations
  above, the reference being the executables before the exchange
  (`validation/jacobians-cases-tests-and-histories-6143575.txt`); whole
  simulations: same histories as A (and as the copies) bit for bit.
- Mutations: 4 out of 4 detected (`mutations.py`, j1 to j4;
  `validation/jacobians-mutations-6143575.txt`): layout not kept with the
  values and components written side by side in all the layouts, by
  `ElementsGeometryTest`; stride between the points ignored by the
  gradients (point by point) and stride between the components ignored by
  the inner forces (component by component), by the tests of the Charpy
  case against its reference in each layout.

## Ordering of the unknowns: byVDIM against byNODES (A)

Same jobs as A (6143602, 6143603), 5 runs per layout and per ordering in
turn, cores once per layout and per ordering, first 1000 steps (300 on the
cores for the rolling case), ms per step:

| two nodes | Charpy, byNODES | byVDIM | rolling, byNODES | byVDIM |
|---|---|---|---|---|
| GPUs, AoS | 7.86 (4 runs) | 7.79 (5) | 8.22 (5) | 8.24 (3) |
| GPUs, SoA | 5.89 (5) | 5.97 (5; 5.90 without a run at 6.23) | 6.18 (5) | 6.29 (5; 6.21 without a run at 6.60) |
| GPUs: AoS / SoA | 1.33 (1.313 to 1.360) | 1.31 (1.276 to 1.325) | 1.33 (1.320 to 1.341) | 1.31 (1.278 to 1.331) |
| cores, AoS | 131.1 | 130.9 | 115.3 | 119.1 |
| cores, SoA | 179.5 | 183.1 | 167.8 | 167.1 |

The ordering of the unknowns changes nothing measurable (1 % on the GPUs,
within the spread of the runs; - 0.2 to + 3 % on the cores, one run each).
Kernels of one MI300A (one trace per ordering and per layout): the
restriction transposed costs 3 to 5 % more with byVDIM (0.93 ms per step
for 0.90 in the Charpy case, 1.04 for 0.99 and 0.97 for 0.94 in the
rolling case), the restriction (0.11 to 0.13 ms), the derivatives of the
unknowns (- 2 to + 4 %) and the nodal kernels of the scheme (0.02 to 0.06
ms each) do not move (`gpu-kernels.csv`). Two SoA runs byVDIM are 5.5 and
6 % above the others in the integration of the behaviours only, without a
late process: they are kept (criterion).

Histories: byVDIM and byNODES do not give the same bits (the sums over
the nodes are not made in the same order): the histories differ by 8.5e-15
of the largest value of a column at most over 300 and 400 steps, the first
47 lines of the Charpy case being the same
(`validation/orderings-differences-6143120.txt`). Each ordering gives the
same history in AoS and in SoA, with copies and with exchange.

## Runs left out, runs which stopped

### Slower runs (left out of the tables above)

Criterion, as for the earlier campaigns: time per step more than 2 % above
the median of its group (job, build, layout, ordering), and the signature
of a late process (difference between the processes in the section of the
residual about doubled or more, section of the constraints at 0.25 ms or
more for 0.08 to 0.20). 8 runs out of 80 on the GPUs (1000 steps), and one
whole run of the rolling test out of 8:

| run | nodes | ms per step (median of its group) | residual: difference between the processes (others of the group) | constraints (others) |
|---|---|---|---|---|
| A, Charpy, AoS, byNODES, run 2 of 6143602 | a[1085,1096] | 8.948 (7.865), + 14 % | 0.776 (0.15 to 0.23) | 0.473 (0.11 to 0.14) |
| A, rolling, AoS, byVDIM, run 1 of 6143603 | a[1014,1068] | 8.697 (8.267), + 5 % | 0.421 (0.10 to 0.15) | 0.293 (0.12 to 0.14) |
| A, rolling, AoS, byVDIM, run 5 of 6143603 | a[1014,1068] | 8.958 (8.267), + 8 % | 0.536 | 0.367 |
| A, rolling, AoS, round 2 of 6144161 | a[1043-1044] | 8.841 (8.267), + 7 % | 0.663 (0.12 to 0.23) | 0.444 (0.12 to 0.16) |
| A, rolling, SoA, round 3 of 6144161 | a[1043-1044] | 7.004 (6.374), + 10 % | 0.637 (0.15 to 0.26) | 0.373 (0.13 to 0.18) |
| B, Charpy, AoS, round 2 of 6144160 | a[1034,1037] | 8.031 (7.682), + 5 % | 0.358 (0.11 to 0.27) | 0.256 (0.10 to 0.20) |
| B, Charpy, SoA, round 5 of 6144160 | a[1034,1037] | 6.357 (5.829), + 9 % | 0.552 (0.08 to 0.15) | 0.376 (0.09 to 0.13) |
| B, rolling, AoS, round 5 of 6144161 | a[1043-1044] | 9.187 (8.306), + 11 % | 0.677 (0.10 to 0.17) | 0.413 (0.13 to 0.15) |
| B, rolling, whole test, AoS, run 2 of 6144162 | a[1050,1057] | 9.340 (8.345 for run 1), + 12 % | 0.620 (0.114) | 205.5 s for 184.4 s |

Above the threshold and kept (no late process): A, Charpy, AoS, byNODES,
run 4 of 6143602 (8.083, + 2.8 %; difference 0.233); A, Charpy, SoA,
byVDIM, run 4 (6.231, + 5.5 %) and A, rolling, SoA, byVDIM, run 2 (6.595,
+ 6 %), both slower in the integration of the behaviours only.

With all the runs (`statistics-*.md`, first tables): A, Charpy, 7.84 ±
0.42 in AoS and 5.87 in SoA, ratio 1.34 (1.309 to 1.376); A, rolling, 8.31
± 0.20 and 6.33 ± 0.26, ratio 1.31 (1.282 to 1.341); B, Charpy, 7.76 ±
0.17 and 5.92 ± 0.25, ratio 1.31 (1.260 to 1.354); B, rolling, 8.47 ± 0.41
and 6.33 ± 0.05, ratio 1.34 (1.301 to 1.396).

No pattern of nodes: there are slower runs on each of the five pairs of
nodes which ran more than four runs, with A and with B. Of the runs of
1000 steps, 6 of the 40 in AoS and 2 of the 40 in SoA are slower runs: one
run in ten this evening, for one in twelve in the campaign of the morning
(as many in SoA as in AoS then).

### Whole Charpy runs which stopped progressing

Four of the eight whole runs of the Charpy case of this evening stopped
progressing: the processes stay alive (one core each), the 8 MI300A are at
0 % of use and nothing is written any more. They are not slower runs:
until they stop, they cost per step what the complete runs cost
(`windows-whole-charpy.md`), and their histories are the ones of the
complete runs bit for bit up to their last line.

| job | build, layout | nodes | last step of the history | ms per step, steps 1000 to 49,000 | up to its last step | end |
|---|---|---|---|---|---|---|
| 6143520 | A, AoS | a[1021,1029] | 49,000 | 8.810 | | limit of the run (3400 s) |
| 6144226 | A, AoS | a[1016,1021] | 123,000 | 8.575 | 8.603 | stopped by the watchdog at 1681 s |
| 6144367 | A, AoS | a[1032,1099] | complete | 8.541 | 8.484 | 2794.3 s |
| 6143521 | A, SoA | a[1031-1032] | complete | 6.760 | 6.649 | 2193.4 s |
| 6144121 | B, AoS | a[1026,1030] | complete | 8.533 | 8.511 | 2808.7 s |
| 6144122 | B, SoA | a[1042,1048] | 49,000 | 6.53 | | cancelled by hand after 13 minutes without output |
| 6144229 | B, SoA | a[1029,1031] | 198,000 | 6.554 | 6.549 | stopped by the watchdog at 1922 s |
| 6144376 | B, SoA | a[1002,1026] | complete | 6.442 | 6.470 | 2136.0 s |

- Where they wait (gdb through `srun --overlap` in the jobs 6143520,
  6144122 and 6144229, minutes after the last output): each time one
  process, the third or the fourth of the first node of the job, is in the
  integration of the behaviour, waiting for the device,

  ```
  sched_yield
  amd::Event::awaitCompletion()
  amd::HostQueue::finish(bool)
  hip::Device::SyncAllStreams(bool, bool)
  hip::hipStreamSynchronize_common(ihipStream_t*)
  hip::hipStreamSynchronize(ihipStream_t*)
  IsotropicLinearHardeningPlasticity_Tridimensional_generic_parallel
  mgis::behaviour::internals::integrateBatch<mgis::BatchExecutionPolicy>(...)
  mgis::behaviour::integrate(...)
  mfem_mgis::BehaviourIntegratorBase::integrateBatchOnDevice(...)
  ```

  (complete stack of job 6144229; the same first and last functions in
  what was kept of the stacks of the two others), and the 7 other
  processes wait for it in the `MPI_Allreduce` of the status of the
  integration (`mfem_mgis::isTrueOnAllProcesses`). The synchronization of
  the stream
  made after the kernel of the behaviour waits for an event which is never
  completed, while no kernel runs. Which kernel is not completed is not
  known (the kernels of MFEM launched before the one of the behaviour may
  not be waited for until this synchronization).
- Rate: 4 stops for 1.8 M steps this evening; with the copies, 2 stops
  for about 1.2 M steps (job 6138101 after 139,600 steps on one node, job
  6139953 from its start, same symptoms, no stack taken). Too few to tell
  whether the exchange changed the rate; in all, about one stop per
  500,000 steps on 4 or 8 MI300A, that is one whole Charpy simulation out
  of two. Never seen on the rolling test (20,497 steps per run, about
  0.3 M steps in all the campaigns) nor on the cores.
- No pattern of nodes shown: the four stops of this evening are on four
  pairs of nodes; a1021 and a1029 are each in two of them. The two last
  runs were submitted away from the nodes of the stopped runs and ended.
- `measure.slurm` now stops a computation whose history has not been
  written for a given time (`FM_WATCHDOG`), which frees the nodes: used by
  the four last runs.
- Leads not tried: another version of ROCm (6.4.3 here), the waiting modes
  of its runtime.

## Protocol

- Builds on a node as for the campaign before (`build.sh`, ROCm 6.4.3),
  TFEL of the repository; A: campaign directory `exchange-A-2026-12-02`;
  B: `jacobians-B-2026-12-02` (a copy of the build on which the tests and
  the mutations of the patch 0320 ran).
- Charpy: mesh of Manta refined three times, factor 0.5 on the time step.
  Rolling: grid of 64 x 16 x 16 hexahedra refined three times after its
  partition, factor 0.8 (the one of Manta). Energies computed at each
  step, time per step without the first step; a history line every 50
  steps in the runs of 1000 steps (0.1 ms per line at most).
- GPUs: one process per MI300A, 24 cores each, behaviour by the
  generic-parallel interface. Cores: 96 processes per node, behaviour by
  the generic interface.
- A, first allocations (`measure.slurm`, 6143602 and 6143603): a short
  run, then 5 runs per layout and per ordering on the GPUs, the layouts in
  turn, the cores once per layout and per ordering after the first GPU
  runs, one kernel trace per layout and per ordering at the end.
- A and B in turn (`variants.slurm`, 6144160 and 6144161): 5 rounds, each
  round running each build once per layout; the order of the builds and of
  the layouts changes at each round; cores and kernel traces with B. The
  runs of A of these jobs are the second allocation of the tables of A.
- Whole simulations: one job per layout for the Charpy case (the two do
  not fit in an hour), one job for the rolling test (AoS, SoA, SoA, AoS,
  and for B the 192 cores in AoS after the second run).

## Caveats

- Two nodes only, one or two allocations per number: the allocations
  differ by up to 3 % with the same build (first 1000 steps of the Charpy
  case in AoS: 7.86 and 7.61 ms; whole runs: see above). B against A is
  measured inside the same allocations; A against the copies is not (the
  copies are the campaigns of the morning and of the afternoon).
- One whole simulation per layout and per build for the Charpy case, two
  per layout for the rolling test (one in AoS for B).
- The cores are measured once per allocation; their whole Charpy
  simulation is an estimate.
- A whole Charpy simulation on the GPUs stops progressing one time in two
  (see above): this is a reliability problem of the GPU path on this
  machine, seen with the copies too, which a demonstration on this case
  has to plan for.
- Kernels: one trace per configuration, on one MI300A of the 8.

## Files

- `statistics-A-<case>-<ordering>.md`, `statistics-B-<case>.md`: tables of
  `statistics.py` (all the runs, then without the slower runs);
  `variants-<case>.md`: B against A (`variants.py`); `sections-A.md`,
  `sections-B.md`: sections of the steps of each run (`sections.py`);
  `windows-*.md`: time per step over windows of steps (`windows.py`);
  `whole-simulations-*.md`: whole simulations and comparison of their
  histories (`whole.py`).
- Exchange against the copies on the same nodes: `policies-<case>.md`
  (`variants.py`, the copies being the reference), `sections-policies.md`,
  `windows-policies-*.md`, `kernel-launches-policies-*.md` (durations of
  the kernels launch by launch and along the run,
  `kernel-launches.py`).
- `step-phases-2-nodes.csv`, `gpu-kernels.csv`: phases of a time step and
  kernels of one MI300A, one line per configuration (columns as in
  `results/explicit-statistics-2026-12-02`: `code` is `exchange` for A,
  `jacobians` for B, `jacobians-copies` for the executables of B run with
  the copies); `step-phases-2-nodes-all.csv`,
  `gpu-kernels-all.csv`: the same after the lines of the campaign before
  (`copies`; its kernel traces are on one node), for charts of the three
  states of the code.
- `make-tables.sh`: writes all of them from the outputs of the jobs;
  `merge-rounds.sh`: gathers the rounds of a job of `variants.slurm` in
  one directory per build.
- `xa-*`, `xb-*`: per job, lines of the runs (`series.txt`), energies,
  kernel tables, state of the GPUs before and after each run; for the
  whole simulations, outputs and histories. `xb-<case>-n2-exchange-*` and
  `xb-<case>-n2-jacobians-*`: the runs of A and of B of the jobs of
  `variants.slurm`, the run of the round k being named `rep<k>`.
  `xc-*`, `xd-*`, `xe-*`: the same for the jobs comparing the two update
  policies. The tables of their kernel traces (rocprofv3, 9 to 45 MB
  each) are not in the repository: they are in the directories
  `runs/x[cd]-*-round*/trace-<layout>/` of the campaign
  `jacobians-B-2026-12-02` on Adastra.
- `validation/`: files named in "Validation".
- `jobs-A.log`, `jobs-B.log`: journals of the jobs of the two campaigns;
  `jobs-C.log`: the ones of the jobs comparing the two update policies.

## Jobs and node-hours

| job | name | nodes | end | elapsed | node-hours |
|---|---|---|---|---|---|
| 6143120 | xdev (build of the exchange, tests, histories, mutations) | a1093 | done | 0:47:33 | 0.79 |
| 6143514 | xdev (final sources: cases, histories, suite with the exchange forced) | a1016 | done | 0:55:07 | 0.92 |
| 6143520 | xa-charpy-aos (A, whole, AoS) | a[1021,1029] | **stopped progressing**, limit of the run | 0:57:19 | 1.91 |
| 6143521 | xa-charpy-soa (A, whole, SoA) | a[1031-1032] | done | 0:37:12 | 1.24 |
| 6143522 | xa-rolling-whole (A, whole, AoS, SoA, SoA, AoS) | a[1069-1070] | done | 0:11:44 | 0.39 |
| 6143602 | xa-charpy-stats (A, 1000 steps, two orderings, cores, traces) | a[1085,1096] | done | 0:24:42 | 0.82 |
| 6143603 | xa-rolling-stats (the same) | a[1014,1068] | done | 0:17:10 | 0.57 |
| 6143575 | jdev (build of the jacobians, tests, histories, mutations) | a1092 | time limit (58 min) | 0:58:14 | 0.97 |
| 6144121 | xb-charpy-aos (B, whole, AoS) | a[1026,1030] | done | 0:47:27 | 1.58 |
| 6144122 | xb-charpy-soa (B, whole, SoA) | a[1042,1048] | **stopped progressing**, cancelled | 0:19:26 | 0.65 |
| 6144160 | xb-charpy-stats (A and B in turn, 5 rounds, cores, traces) | a[1034,1037] | done | 0:17:09 | 0.57 |
| 6144161 | xb-rolling-stats (the same) | a[1043-1044] | done | 0:13:18 | 0.44 |
| 6144162 | xb-rolling-whole (B, whole, GPUs then 192 cores) | a[1050,1057] | done | 0:53:04 | 1.77 |
| 6144226 | xa-charpy-aos (A, whole, AoS, second attempt) | a[1016,1021] | **stopped progressing**, watchdog | 0:28:39 | 0.95 |
| 6144229 | xb-charpy-soa (B, whole, SoA, second attempt) | a[1029,1031] | **stopped progressing**, watchdog | 0:32:39 | 1.09 |
| 6144247 | jdev (tests of the jacobians on a MI300A) | a1034 | done | 0:20:29 | 0.34 |
| 6144345 | jdev (the 7 remaining tests on a MI300A) | a1026 | done | 0:07:02 | 0.12 |
| 6144367 | xa-charpy-aos (A, whole, AoS, third attempt) | a[1032,1099] | done | 0:47:14 | 1.57 |
| 6144376 | xb-charpy-soa (B, whole, SoA, third attempt) | a[1002,1026] | done | 0:36:15 | 1.21 |
| 6145511 | xc-charpy (exchange against copies, 1000 steps, 3 rounds, traces) | a[1064,1111] | done | 0:07:17 | 0.24 |
| 6145512 | xc-rolling (the same) | a[1021,1102] | done | 0:07:16 | 0.24 |
| 6145806 | xc-rolling-long (the same, 5000 steps, one round, traces) | a[1002,1020] | done | 0:08:20 | 0.28 |
| 6145961 | xc-rolling-clocks (the same, GPUs sampled, no trace) | a[1011,1045] | done | 0:04:30 | 0.15 |

17.9 node-hours for the two phases, for 12 allowed: 4.6 were lost in the
four runs which stopped progressing (13.3 without them), and 0.5 went to
tests run again on a MI300A (job reaching its time limit, tests sharing
the MI300A). Two jobs submitted without history were cancelled before
they started (6143523, 6143524). The four jobs comparing the two update
policies on the same nodes add 0.9 node-hour.
