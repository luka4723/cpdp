# Results

All c-pDP runs reported in the paper, one row per run. The runs were made on one
machine (Windows 11, Intel Core Ultra 7 255HX, 32 GB RAM), one at a time.

| File | Runs |
|---|---|
| `our_algorithm.csv` | our algorithm, 860 instances × 31 seeds (1–30 and 1309), 8 threads |
| `our_algorithm_1thread.csv` | our algorithm, 860 instances, seed 1309, 1 thread |
| `grasp_evrpr.csv` | GRASP with EvRPR (the code of Sánchez-Oro et al., 2025) on the same machine, 860 instances, seed 1309 from their code, 40 threads |
| `ablation.csv` | 9 variants of our algorithm × 860 instances × seeds 1–10, 8 threads |
| `ttcs_study.csv` | TTCS and GVNS after the first stagnation, 137 instances, seeds 101–105, 8 threads |

Columns:

* `instance`: file name in `instances/` without `.txt`; `seed`: value of `--seed`;
* `value`: objective value *f*(*P*) of the returned solution;
* `time_s`: search time in seconds, without reading the instance (`time_solver_ms` / 1000 for our algorithm);
* `proof`: 1 if ExactTest proved the value optimal;
* `ttcs_calls`: number of TTCS calls in the run;
* `iterations`: iterations of the main loop.

Ablation variants (`variant`): `full` (whole algorithm; the same runs as
`our_algorithm.csv` with seeds 1–10), `no_ttcs`, `ttcs_k1` (*K* = 1), `no_plateau`
(without plateau reset), `no_exact` (without ExactTest), `no_gvns` (only GRASP and
SwapDescent), `no_grasp` (GVNS always from the incumbent), `bare` (without TTCS,
ExactTest and plateau reset) and `no_main_loop` (MultiGreedyStart, ExactTest and TTCS
until it fails). `no_ttcs`, `ttcs_k1` and `no_plateau` are the options `--no-ttcs`,
`--ttcs-starts 1` and `--plateau-reset 0`; the other variants were run with modified
copies of the solver.

TTCS study: `group` is `ttcs_succeeded` (90 instances on which TTCS succeeded at least
once in the ablation) or `control` (47 instances on which TTCS was called but never
succeeded and the whole algorithm missed the best-known value at least once). All
variants follow the same path until the first stagnation; `stagnation_value` is the
value of the incumbent at that point (empty if the run did not stagnate). Variants:
`full` (whole algorithm), `gvns_same_time` (no TTCS; the main loop continues for the
time `full` used on the same instance and seed) and `gvns_same_starts` (GVNS from the
same perturbed starts as TTCS).
