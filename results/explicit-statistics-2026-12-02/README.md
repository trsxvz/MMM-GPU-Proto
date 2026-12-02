# Explicit dynamics on the MI300A: statistics of the two cases of Manta, AoS against SoA and GPUs against cores (02/12/2026)

The comparisons of `results/charpy-explicit-2026-12-02` (Charpy impact
test of the gallery of Manta) and of `results/rolling-explicit-2026-12-02`
(its rolling test) measured again with repetitions, in several allocations
on different nodes, with the order of the layouts reversed between
allocations, and the runs slower than the others looked at. MI300A
partition of Adastra (4 MI300A and their 96 cores per node), jobs
`fm-charpy-st-*` of 02/12/2026, scripts of `cases/charpy/adastra/`
(`measure.slurm`, `statistics.py`, `gpu-state.py`, `sections.py`).

**Current numbers: `results/explicit-exchange-2026-12-02`** (same tables,
two nodes): the states of the materials are now updated by an exchange of
their arrays instead of copies, which is the default of the two cases.
The numbers below are the ones with the copies, kept as the reference of
this history (1.2 to 1.4 ms per step more on the GPUs).

## Headline numbers

Time per step (ms) over 1000 steps from the start, same mesh, steps and
time step for all. GPUs: mean, standard deviation, smallest and largest
value of the runs; no run is left out. Cores: one run per allocation. The
interval of the ratio AoS / SoA is a bootstrap interval at 95 % (see
"Protocol"). These are the times of the prototype in each layout (AoS is
the layout of Manta): Manta itself was not run.

Charpy impact test, mesh of Manta refined three times (8.8 M hexahedra, 27
M unknowns):

| | one node (4 MI300A or 96 cores) | two nodes |
|---|---|---|
| cores, AoS | 278.9 (275.4 to 283.2; 4 allocations) | 148.1 (147.6 to 149.2; 3 allocations) |
| cores, SoA | 435.5 (432.3 to 443.5), 1.56 times slower | 202.8 (200.7 to 205.5), 1.37 times slower |
| GPUs, AoS | 17.26 ± 0.11 (17.13 to 17.44; 12 runs, 3 allocations) | 9.06 ± 0.05 (9.00 to 9.13; 10 runs, 2 allocations) |
| GPUs, SoA | 13.57 ± 0.19 (13.37 to 13.96; 12 runs) | 7.18 ± 0.24 (6.97 to 7.72; 10 runs) |
| GPUs: AoS / SoA | **1.27** (1.265 to 1.278; 1.26 to 1.28 per allocation) | **1.26** (1.24 to 1.28; 1.25 and 1.28 per allocation) |
| GPUs in SoA against cores in AoS | **20.6** (20.2 and 20.4 in the two allocations where both ran these steps with this TFEL) | **20.6** (21.2 in the one such allocation) |
| GPUs in AoS against cores in AoS | 16.2 (15.8 and 15.9) | 16.4 (16.5) |

Rolling test, grid of 512 x 128 x 128 hexahedra (8.4 M hexahedra, 25.6 M
unknowns):

| | one node | two nodes |
|---|---|---|
| cores, AoS | 251.1 (249.5 and 252.7; 2 allocations) | 133.9 (133.5 and 134.2) |
| cores, SoA | 397.0 (395.9 and 398.1), 1.58 times slower | 184.8 (182.8 and 186.8), 1.38 times slower |
| GPUs, AoS | 18.09 ± 0.71 (17.73 to 20.00; 10 runs, 2 allocations; median 17.82) | 9.64 ± 0.21 (9.49 to 10.19; 10 runs; median 9.57) |
| GPUs, SoA | 13.94 ± 0.19 (13.80 to 14.44; 10 runs; median 13.91) | 7.48 ± 0.03 (7.43 to 7.56; 10 runs) |
| GPUs: AoS / SoA | **1.30** (1.27 to 1.33; 1.26 and 1.33 per allocation; 1.24 to 1.33 over six nodes, see below) | **1.29** (1.275 to 1.306; 1.28 and 1.29 per allocation) |
| GPUs in SoA against cores in AoS | **18.0** (17.8 and 18.3 per allocation) | **17.9** (17.8 and 18.0) |
| GPUs in AoS against cores in AoS | 13.9 (13.7 and 14.1) | 13.9 (13.8 and 14.0) |

What holds in every allocation, on every node and for both cases: on the
GPUs SoA is 1.24 to 1.33 times faster than AoS; on the cores it is 1.4 to
1.6 times slower; the 4 MI300A of a node in SoA are 18 to 21 times faster
than its 96 cores in AoS (the layout of Manta on both), and 14 to 16 times
in AoS.

One run in twelve is 2 to 12 % slower than the others of its group, as
often in SoA as in AoS (see "Slower runs"): these runs are kept in the
means, the standard deviations and the intervals above.

Whole simulations (02/12 afternoon; time of the loop over all the steps,
measured; details in the results README of each case). The slower runs
are left out of this table and listed in the README of the rolling case:

| | steps | initialisation and end | cores, AoS | GPUs, AoS | GPUs, SoA | GPUs: AoS / SoA | GPUs in SoA against cores in AoS |
|---|---|---|---|---|---|---|---|
| Charpy, 8.8 M hexahedra, 1 ms, two nodes (one job per layout, other nodes) | 327,865 | 14 s | not run (14 to 16 hours, estimate) | 3301.0 s (10.07 ms per step) | 2493.9 s (7.61 ms per step) | **1.32** | not measured |
| rolling, 8.4 M hexahedra, 0.02 s, two nodes, GPUs (one allocation: AoS, SoA, SoA, AoS) | 20,497 | 13 to 14 s | | **200.3 s** (202.2 and 198.3; 9.75 ms per step) | **151.1 s** (150.7 and 151.5; 7.35 ms per step) | **1.33** (1.34 and 1.31 for the two pairs) | |
| rolling, two nodes, GPUs then cores of one allocation | 20,497 | 72 s on the cores, 14 s on the GPUs | **2675.6 s** (130.5 ms per step) | (slower run: 215.6 s) | 152.0 s (7.40 ms per step) | | **17.6** |
| rolling, one node (two jobs) | 20,497 | 16 to 18 s | not run (86 minutes, estimate) | 363.6 s (the other run is a slower run: 422.3 s) | 290.9 s (288.4 and 293.3) | 1.25 | |

- Same histories in AoS and in SoA bit for bit on the same number of
  processes, for both cases (327 lines over 327,865 steps for the Charpy
  case; six runs of the rolling test on 8 processes, on two pairs of
  nodes); balances of the energies 2e-14 and 3e-15 of the largest energy.
- Rolling case: the whole test costs per step what its first 1000 steps
  cost (130.5 ms for 133.9 on the cores, 7.34 to 7.40 for 7.48 on the GPUs
  in SoA, 9.66 and 9.85 for 9.64 in AoS), and the ratios of the whole
  test, 17.6 and 1.33, are the ones of the table above (17.9 and 1.29).
  Two AoS runs of whole tests are slower runs (one on one node, one on
  two nodes: + 15 and + 10 %, one process late): they are left out and
  listed with their numbers. With the cores of the other allocation, the
  GPUs of the four runs are 13.4 times faster in AoS and 17.7 in SoA. On
  the whole wall times (launch to end: 213.9 s in AoS, 164.7 s in SoA),
  AoS / SoA is 1.30 for these four runs (1.29 without their first AoS
  run, which is above the threshold of the slower runs without their
  signature and is kept); 1.32 for the Charpy case (3314.7 s for 2507.5
  s).
- Charpy case: the steps of the whole simulation cost 12 % (AoS) and 9 %
  (SoA) more than the first 1000 (10.07 and 7.61 ms for 9.02 and 6.97 over
  the first 1000 steps of the same runs). The striker reaches the specimen
  at step 650 to 700 and the steps before the impact are cheaper, on the
  GPUs and on the cores, in both layouts (cause not identified): the
  table of the 1000 steps above compares layouts and architectures on the
  same steps, it does not give the time per step of a whole simulation of
  this case. Neither whole simulation is one of the slower runs. Their
  ratio, 1.32, is above the 1.26 of the 1000 steps; the two layouts ran on
  different pairs of nodes (1.295 already over their first 1000 steps).

## Protocol

- Executables: `cases/charpy` and `cases/rolling` of the repository after
  the change of 02/12 (`de790c27`: the time of the loop over the steps ends
  at a reduction already used, see "Slower runs"), TFEL of the repository
  (view of a point without stored addresses, blocks of the tangent operator
  given by member functions), campaign directory `stats-2026-12-02`. The 17
  tests of the Charpy case and the 15 of the rolling case pass with them.
- Charpy: mesh of Manta refined three times, factor 0.5 on the time step.
  Rolling: grid of 64 x 16 x 16 hexahedra refined three times after its
  partition, factor 0.8 (the one of Manta). 1000 steps from the start,
  energies computed at each step, time per step without the first step.
- One job per case and per number of nodes in each allocation
  (`measure.slurm`): a short run, then 5 runs per layout on the GPUs, the
  layouts in turn (one process per MI300A, 24 cores each, behaviour by the
  generic-parallel interface), and one run per layout on the cores (96
  processes per node, behaviour by the generic interface) after the first
  two GPU runs. Allocations A start with AoS, allocations B with SoA, on
  other nodes (`--exclude`):

| allocation | Charpy, one node | Charpy, two nodes | rolling, one node | rolling, two nodes |
|---|---|---|---|---|
| A (AoS first) | 6139075, a1104 | 6139077, a[1030,1032] | 6139076, a1110 | 6139078, a[1057,1111] |
| B (SoA first) | 6139194, a1026 | 6139196, a[1099,1105] | 6139195, a1084 | 6139197, a[1001,1083] |
| C (AoS first, 2 runs per layout) | 6139297, a1009 | | | |

- Cores: 300 steps in the allocations A and B (their time per step does not
  need 1000 steps). For the rolling case the first 300 steps cost the same
  as the first 1000 (252.7 and 249.5 ms against 252.2 with 1000 steps in
  job 6138630). For the Charpy case they do not: the striker reaches the
  specimen later, and the steps cost 260 ms up to step 650 and 305 ms
  after it on the cores in AoS (17.1 and 18.1 ms on the GPUs; history of
  job 6138098): 262.3 and 262.7 ms over 300 steps, 275 to 283 ms over 1000.
  The ratios of the Charpy case between GPUs and cores therefore use the
  cores on the same 1000 steps: allocation C of this campaign (275.4 and
  432.5 ms) and the three earlier allocations (jobs 6137314, 6137793 and
  6138098 on one node: 279.9, 283.2 and 276.9 ms in AoS, 443.5, 432.3 and
  433.7 in SoA; 6137341, 6137794 and 6138099 on two nodes), the cores not
  depending on the changes of TFEL of the day (generic interface).
- Statistics (`statistics.py`, files `statistics-*.md`): mean, median,
  extremes and standard deviation (n - 1) of the runs of a group; ratio of
  the means of the AoS and SoA runs with a bootstrap interval at 95 %
  (20,000 draws of the runs with replacement within each allocation and
  layout) and with the interval of the extreme runs (smallest AoS over
  largest SoA to largest AoS over smallest SoA: 1.23 to 1.31 for the
  Charpy case on one node, 1.17 to 1.31 on two nodes, 1.23 to 1.45 and
  1.26 to 1.37 for the rolling case).
- State of the GPUs (`FM_GPU_STATE`): clocks, temperatures and power of
  the GPUs by `rocm-smi` and free memory of the NUMA nodes before and after
  each GPU run (all the allocations), and every 2 s during the runs on the
  first node (allocations B and the launches below).

## Per allocation

Charpy impact test (files `statistics-charpy-n1.md`,
`statistics-charpy-n2.md`), GPUs, ms per step:

| allocation | AoS: mean (smallest to largest) | SoA | AoS / SoA (bootstrap 95 %) |
|---|---|---|---|
| one node, A | 17.29 (17.20 to 17.38) | 13.71 (13.48 to 13.96) | 1.261 (1.246 to 1.276) |
| one node, B | 17.15 (17.13 to 17.17) | 13.41 (13.37 to 13.52) | 1.279 (1.274 to 1.283) |
| one node, C (2 runs) | 17.43 (17.42 and 17.44) | 13.61 (13.61 and 13.61) | 1.281 |
| one node, earlier (6138098, 3 runs) | 17.42 (17.38 to 17.46) | 13.58 (13.56 to 13.60) | 1.283 |
| two nodes, A | 9.04 (9.00 to 9.07) | 7.09 (6.97 to 7.46) | 1.275 (1.241 to 1.297) |
| two nodes, B | 9.07 (9.01 to 9.13) | 7.26 (7.11 to 7.72) | 1.249 (1.210 to 1.278) |
| two nodes, earlier (6138099, 3 runs) | 8.94 (8.90 to 8.96) | 6.98 (6.91 to 7.06) | 1.280 |

Rolling test (`statistics-rolling-n1.md`, `statistics-rolling-n2.md`):

| allocation | AoS: mean (smallest to largest) | SoA | AoS / SoA (bootstrap 95 %) |
|---|---|---|---|
| one node, A (a1110) | 18.42 (17.86 to 20.00) | 13.84 (13.80 to 13.92) | 1.331 (1.291 to 1.391) |
| one node, B (a1084) | 17.75 (17.73 to 17.78) | 14.04 (13.89 to 14.44) | 1.264 (1.246 to 1.275) |
| one node, earlier (6138630, a1095, 3 runs, timer before its change) | 17.85 (17.83 to 17.89) | 14.03 (14.02 to 14.04) | 1.272 |
| one node, launches of 500 steps (6139074, a1021, 10 runs) | 17.53 (17.42 to 17.58) | 14.11 (14.02 to 14.19) | 1.243 |
| one node, launches of 500 steps (6139299, a1016, 10 runs) | 18.10 (17.94 to 18.97) | 14.13 (14.04 to 14.63) | 1.280 |
| one node, launches of 500 steps (6139314, a1031, 10 runs) | 18.36 (18.16 to 18.92) | 14.01 (13.97 to 14.05) | 1.310 |
| two nodes, A | 9.67 (9.49 to 10.19) | 7.49 (7.46 to 7.56) | 1.291 (1.269 to 1.328) |
| two nodes, B | 9.60 (9.52 to 9.66) | 7.48 (7.43 to 7.51) | 1.284 (1.276 to 1.293) |

- The order of the layouts does not matter: the allocations starting with
  SoA give the same times as the ones starting with AoS, within the
  differences between nodes.
- Rolling case on one node: SoA takes 13.8 to 14.1 ms per step on the six
  nodes; AoS takes 17.5 to 18.4 ms depending on the node (5 %), which
  moves the ratio between 1.24 and 1.33. The Charpy case does not show
  it (17.15 to 17.43 ms in AoS on four nodes).
- The GPUs sampled during the runs (launches and allocations B) do not
  change the times: 17.42 to 17.58 ms with the sampling and the traces of
  all the processes on a1021, 17.73 to 17.78 with the sampling alone on
  a1084, 17.83 to 17.89 without either on a1095.

## Slower runs

Phase 4 had reported two AoS runs out of twelve slower than the others
(`results/rolling-explicit-2026-12-02`). What they were, and what the 144
GPU runs of this campaign say:

1. **The AoS run on two nodes at 13.58 ms per step instead of 9.5 (job
   6138736) was an error of the timing of the rolling program, not a slow
   run.** Its 1000 steps took 9.94 s in the sections of the time step of
   the profile, as the other AoS runs of the job (9.82 and 9.88 s): the
   3.98 s left were spent after the loop, in the first use of the kernels
   computing the norms of Manta, which the timer of the loop included.
   This first use takes 0.002 to 0.07 s in the other runs (1.2 s once).
   The timer of the two cases now stops at a reduction already used during
   the run, and the time after the loop is printed apart (0.03 s at most
   in the 144 runs of this campaign). The Charpy program timed one
   reduction there (0.003 s at most in its earlier runs): its earlier
   numbers stand. The earlier numbers of the rolling case are unchanged
   too, this run apart (this first use weighs 0.4 % of them at most).
2. **Slower runs exist, in both layouts.** 12 of the 144 GPU runs are more
   than 2 % above the median of their group (allocation and layout): 6 in
   AoS and 6 in SoA, from +2.2 to +11.8 % (20.00 ms instead of 17.87 for
   the worst one), in 8 of the 12 jobs, on one and two nodes, in both
   cases. The AoS run of the first whole simulation of the rolling case
   (job 6138737, +16 % over 20,497 steps) has the same signature.
3. **Signature**: all the sections of the time step are slower over the
   whole run, and the difference between the processes in the sections
   where they wait for each other or for their GPU doubles (0.19 to 0.63
   ms per step for the residual in the launches on a1016): one process is
   late at every step (`sections-of-the-allocations-with-slow-runs.md`).
4. **The kernels are not slower.** Three slower launches were traced with
   all their processes (`rocprofv3`, kernel trace; `gpu-state-*.md`,
   `kernels-per-gpu.txt`): in the AoS launch at 18.97 ms per step on a1016
   (+5.4 %), each GPU spends the same time in its kernels as in the
   launches before and after (8.7, 8.0, 8.5 and 8.0 s for 500 steps,
   against 8.6, 8.0, 8.3 and 8.0 s; sum of the kernels of the four GPUs
   32.1 s against 31.9 and 32.0), and the GPUs wait 0.5 s more between
   kernels; the same for the SoA launch at 14.63 ms (+3.9 %; 6.7, 6.4, 6.5
   and 6.4 s against 6.6, 6.4, 6.5 and 6.4) and for the AoS launch at
   18.92 ms on a1031. The time is lost on the host side of a process
   (launch of the kernels, exchanges between processes), not in the
   kernels which read the data in one layout or the other.
5. **Not tied to** (what the coordinator asked to check):
   - a layout: 6 AoS, 6 SoA;
   - a node: 8 jobs on 11 different nodes, among which a1016 where the
     slow whole simulation ran (1 AoS and 1 SoA launch slower out of 20
     there);
   - the position in the job: runs 2 to 5 and 10 of their layout; the
     first run of a layout in a job is never one of them (0 of 24, for 2
     expected);
   - the runs on the cores: in the statistics jobs all the slower runs
     come after the runs on the cores, but launches without any run on the
     cores have them too (a1016), and a job with 5 launches per layout
     before runs on the 96 cores and 5 after has its two slower launches
     before (job 6139314, a1031: 18.92 and 18.77 ms against 18.2);
   - a build: no build in these jobs, except the one of the 21 launches on
     a1021, none of which is slower;
   - the clocks, the temperature or the power of the GPUs: sclk 1.4 to 1.8
     GHz, fclk 1.9 to 2.0 GHz, mclk 1.2 to 1.3 GHz, 62 to 73 °C, 300 to
     400 W per GPU while computing, the same in the slower runs and in the
     others (samples every 2 s on the first node);
   - the memory of the nodes: 113 to 121 GB free on each NUMA node before
     every run.
   Not identified: what delays the process (the host threads were not
   traced).
6. **Excluding these runs is not justified, and they are not excluded.**
   They are runs of the same program on the same data, they occur in both
   layouts at the same rate, and their cause is not a defect of the
   measurement. They are in the means, the standard deviations and the
   intervals of this page; the medians, which they hardly move, are given
   next to the means in `statistics-*.md` (ratio of the medians: 1.271 and
   1.274 for the Charpy case, 1.281 and 1.279 for the rolling case). The
   only number corrected is the one of point 1, whose error is identified.

## Caveats

- Cores: one run per allocation and per layout; 300 steps in the
  allocations A and B (see "Protocol" for the Charpy case).
- The intervals are the ones of these runs: 10 to 12 runs per layout and
  per configuration, on 2 or 3 nodes; the ratio AoS / SoA of the rolling
  case on one node depends on the node (1.24 to 1.33 over six nodes).
- The cause of the slower runs is not identified (host side of one
  process); a run of a few minutes can be 16 % slower (one whole
  simulation out of four).
- Manta itself was not run.
- Charpy case: the 1000 steps hold about 700 steps before the impact of
  the striker, cheaper than the following ones (which cost 7 to 9 % more
  on the GPUs and 15 to 24 % more on the cores at step 1000; histories of
  job 6138098). On the
  steps 850 to 1000 of that job the GPUs in SoA are 22.5 to 22.8 times
  faster than the cores in AoS (20.4 over its 1000 steps) and 1.28 to 1.30
  times faster than the GPUs in AoS: the ratios of the table hold or
  improve after the impact, the times per step do not.

## Files

- `statistics-charpy-n1.md`, `statistics-charpy-n2.md`,
  `statistics-rolling-n1.md`, `statistics-rolling-n2.md`: tables of
  `statistics.py` (every run, per allocation and together).
- `<case>-n<nodes>-<allocation>-<job>/`: `series.txt` (one line per run),
  `summary.txt`, `energy.txt`, `gpus-before-after.txt` (state of the GPUs
  and of the memory of the nodes before and after each GPU run).
- `launches-6139074/` (a1021), `launches-a1016-6139299/`,
  `before-after-cores-6139314/` (a1031): repeated launches of the rolling
  case (500 steps) with all the processes traced; `kernels-per-gpu.txt`:
  time spent in kernels by each GPU for each launch; `gpu-state-*.md`:
  one line per launch (time per step, clocks, temperatures, power, time in
  kernels per GPU).
- `sections-of-the-allocations-with-slow-runs.md`: sections of the time
  step of each run of these allocations (mean over the processes and
  difference between them).
- `make-tables.sh`: commands which wrote these tables; `jobs.log`: journal
  of the jobs.
- `step-phases-2-nodes.csv`, `gpu-kernels.csv` (written by `make-csv.sh`
  with `cases/charpy/adastra/step-csv.py`, which documents the columns):
  one line per configuration, in ms per step, to draw charts from files.
  The first one gives the phases of a time step of the two cases on two
  nodes (prediction, setup, integration of the behaviour, residual,
  accelerations, constraints, correction, update of the states) for the
  cores and the GPUs in AoS and in SoA, over the first steps (means of
  the runs of the statistics, slower runs left out; the cores of the
  Charpy case on its 1000 steps are the ones of job 6138099, the cores of
  the rolling case ran 300 steps) and over the whole simulations; the
  second one the kernels of one MI300A gathered in groups (kernel traces
  of one node over 1000 steps, jobs 6138098 and 6138630).
- On Adastra: `/lus/scratch/RES1/genden15/tchenaille/stats-2026-12-02`
  (`runs/`: all the outputs, samples of the GPUs included).

## Jobs and node-hours

| job | purpose | nodes | node-hours |
|---|---|---|---|
| 6139074 | build, tests, check of the measurement job, 21 traced launches (a1021) | 1 | 0.36 |
| 6139075, 6139076, 6139077, 6139078 | allocations A: both cases on one and two nodes | 1 and 2 | 0.96 |
| 6139194, 6139195, 6139196, 6139197 | allocations B | 1 and 2 | 0.97 |
| 6139297 | allocation C: Charpy on one node, cores on the 1000 steps | 1 | 0.28 |
| 6139299 | 21 traced launches on a1016 (6139198, the same job, was cancelled by mistake 24 s after its start) | 1 | 0.18 |
| 6139314 | traced launches before and after runs on the cores (a1031) | 1 | 0.27 |

3.0 node-hours (allowance of this part: about 3).
