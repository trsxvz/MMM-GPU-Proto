| computation | processes | steps | wall (s) | loop (s) | initialisation and end (s) | ms per step | after the loop (s) | balance of the energies (relative) | ms per step up to step 1000 | ms per step over the tenths of the run: smallest to largest | integrate, residual, update (ms per step) | residual: difference between the processes (ms per step) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| g512-whole-6138737/r3-gpu-aos-byNODES-rep1 (gpu, aos) | 4 | 20497 | 438.2 | 422.3 | 15.9 | 20.5741 | 0.000 | 3.9e-15 | 20.433 | 20.523 to 20.629 | 11.586, 5.138, 2.975 | 0.784 |
| g512-whole-6138737/r3-gpu-soa-byNODES-rep1 (gpu, soa) | 4 | 20497 | 309.6 | 293.3 | 16.2 | 14.2803 | 0.000 | 3.9e-15 | 13.986 | 14.135 to 14.277 | 6.710, 4.503, 2.486 | 0.217 |
| g512-whole-b-6138968/r3-gpu-soa-byNODES-rep1 (gpu, soa) | 4 | 20497 | 306.2 | 288.4 | 17.8 | 14.0359 | 0.000 | 3.9e-15 | 14.000 | 14.023 to 14.078 | 6.628, 4.498, 2.410 | 0.292 |
| g512-whole-b-6138968/r3-gpu-aos-byNODES-rep1 (gpu, aos) | 4 | 20497 | 381.1 | 363.6 | 17.5 | 17.7018 | 0.000 | 3.9e-15 | 17.387 | 17.546 to 17.830 | 10.404, 4.311, 2.499 | 0.373 |
| g512-whole-2nodes-6139955/r3-gpu-aos-byNODES-rep1 (gpu, aos) | 8 | 20497 | 229.4 | 215.6 | 13.8 | 10.4992 | 0.001 | 3.3e-15 | 10.509 | 10.466 to 10.552 | 5.977, 2.430, 1.449 | 0.498 |
| g512-whole-2nodes-6139955/r3-gpu-soa-byNODES-rep1 (gpu, soa) | 8 | 20497 | 165.7 | 152.0 | 13.7 | 7.3975 | 0.001 | 3.3e-15 | 7.360 | 7.383 to 7.424 | 3.539, 2.294, 1.181 | 0.161 |
| g512-whole-2nodes-6139955/r3-cpu-aos-byNODES-rep1 (cpu, aos) | 192 | 20497 | 2747.6 | 2675.6 | 72.1 | 130.5173 | 0.013 | -3.7e-15 | 132.771 | 129.445 to 132.943 | 85.348, 26.539, 14.429 | 0.509 |

- histories of g512-whole-6138737/r3-gpu-aos-byNODES-rep1 and g512-whole-6138737/r3-gpu-soa-byNODES-rep1 (40 lines, wall time left out): the same, bit for bit
- histories of g512-whole-6138737/r3-gpu-aos-byNODES-rep1 and g512-whole-b-6138968/r3-gpu-soa-byNODES-rep1 (40 lines, wall time left out): the same, bit for bit
- histories of g512-whole-6138737/r3-gpu-aos-byNODES-rep1 and g512-whole-b-6138968/r3-gpu-aos-byNODES-rep1 (40 lines, wall time left out): the same, bit for bit
- histories of g512-whole-6138737/r3-gpu-aos-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 3.7e-01 of its largest value
- histories of g512-whole-6138737/r3-gpu-aos-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-soa-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 3.7e-01 of its largest value
- histories of g512-whole-6138737/r3-gpu-aos-byNODES-rep1 and g512-whole-2nodes-6139955/r3-cpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 2.1e-01 of its largest value
- histories of g512-whole-6138737/r3-gpu-soa-byNODES-rep1 and g512-whole-b-6138968/r3-gpu-soa-byNODES-rep1 (40 lines, wall time left out): the same, bit for bit
- histories of g512-whole-6138737/r3-gpu-soa-byNODES-rep1 and g512-whole-b-6138968/r3-gpu-aos-byNODES-rep1 (40 lines, wall time left out): the same, bit for bit
- histories of g512-whole-6138737/r3-gpu-soa-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 3.7e-01 of its largest value
- histories of g512-whole-6138737/r3-gpu-soa-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-soa-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 3.7e-01 of its largest value
- histories of g512-whole-6138737/r3-gpu-soa-byNODES-rep1 and g512-whole-2nodes-6139955/r3-cpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 2.1e-01 of its largest value
- histories of g512-whole-b-6138968/r3-gpu-soa-byNODES-rep1 and g512-whole-b-6138968/r3-gpu-aos-byNODES-rep1 (40 lines, wall time left out): the same, bit for bit
- histories of g512-whole-b-6138968/r3-gpu-soa-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 3.7e-01 of its largest value
- histories of g512-whole-b-6138968/r3-gpu-soa-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-soa-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 3.7e-01 of its largest value
- histories of g512-whole-b-6138968/r3-gpu-soa-byNODES-rep1 and g512-whole-2nodes-6139955/r3-cpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 2.1e-01 of its largest value
- histories of g512-whole-b-6138968/r3-gpu-aos-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 3.7e-01 of its largest value
- histories of g512-whole-b-6138968/r3-gpu-aos-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-soa-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 3.7e-01 of its largest value
- histories of g512-whole-b-6138968/r3-gpu-aos-byNODES-rep1 and g512-whole-2nodes-6139955/r3-cpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 2.1e-01 of its largest value
- histories of g512-whole-2nodes-6139955/r3-gpu-aos-byNODES-rep1 and g512-whole-2nodes-6139955/r3-gpu-soa-byNODES-rep1 (40 lines, wall time left out): the same, bit for bit
- histories of g512-whole-2nodes-6139955/r3-gpu-aos-byNODES-rep1 and g512-whole-2nodes-6139955/r3-cpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 4.5e-01 of its largest value
- histories of g512-whole-2nodes-6139955/r3-gpu-soa-byNODES-rep1 and g512-whole-2nodes-6139955/r3-cpu-aos-byNODES-rep1 (40 lines, wall time left out): different from line 1 on, largest difference of a column 4.5e-01 of its largest value
