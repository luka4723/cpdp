# GVNS-TTCS: threshold clique search for the conditional p-dispersion problem

[![arXiv](https://img.shields.io/badge/arXiv-2612.01159-b31b1b.svg)](https://arxiv.org/abs/2612.01159)

Code, instances and results for the paper

> L. Milić, D. Urošević. *Threshold clique search within GRASP and VNS for the
> conditional p-dispersion problem.* arXiv:2612.01159, 2026.
> https://arxiv.org/abs/2612.01159

C++20 implementation of our algorithm for the **conditional p-dispersion problem
(c-pDP)**: given vertices with integer distances, a fixed set *Q* and an integer *p*,
choose *p* vertices *P* outside *Q* so that the smallest distance between two
vertices of *P* ∪ *Q* is as large as possible.

The algorithm combines GRASP and GVNS with two threshold clique searches: an exact
test that can prove optimality (ExactTest) and Target-Threshold Clique Search (TTCS),
which is called when the main loop stagnates. The repository also contains the
instances and the results of all c-pDP runs reported in the paper.

## Repository layout

```
CMakeLists.txt
src/        the solver
instances/  the 860 instances of the paper (see Instances)
results/    value and time of every run reported in the paper (see results/README.md)
```

## Building

CMake 3.20 or later and a C++20 compiler (tested with GCC 11, 13 and 16 and Clang 18):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

On Windows with MSYS2 (the toolchain used in the paper: GCC 16.1, `-O3 -DNDEBUG -flto=auto`):

```powershell
$env:Path = "C:\msys64\ucrt64\bin;$env:Path"
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=C:/msys64/ucrt64/bin/g++.exe
cmake --build build --parallel
```

## Usage

```
cpdp_solver INSTANCE [--seed N] [--threads N] [--iterations N] [--time-limit-ms N]
                     [--result-only] [--no-ttcs] [--ttcs-starts K] [--plateau-reset 0|1]
```

| Option | Default | Meaning |
|---|---|---|
| `--seed N` | 42 | seed of the random stream |
| `--threads N` | 8 | worker threads; the result does not depend on this value |
| `--iterations N` | 500 | iteration limit of the main loop |
| `--time-limit-ms N` | 0 | soft time limit, 0 = none |
| `--result-only` | | print only `best_value`, `P` and `Q` |
| `--no-ttcs` | | ablation: no TTCS, stop at the first stagnation |
| `--ttcs-starts K` | 15 | ablation: number of TTCS starts *K* |
| `--plateau-reset 0\|1` | 1 | ablation: 0 = only a greater value updates the incumbent and resets the stagnation counter |

The experiments use the defaults, `--threads 8` (or `--threads 1`) and seeds 1–30 and 1309.
A row of `results/our_algorithm.csv` is reproduced by

```
cpdp_solver instances/<instance>.txt --seed <seed> --threads 8
```

For example, `cpdp_solver instances/ar9152-p10-q10.txt --seed 1309 --result-only` prints

```
best_value 4516.000000
P 458 814 825 851 1092 1187 1251 1475 1555 1571
Q 1641 1642 1643 1644 1645 1646 1647 1648 1649 1650
```

### Input

The format is detected from the header. Vertex indices are 0-based.

* **Coordinates** (the format of our instance files): a description line, a line
  `CPDP_COORD n r p q ROUND|CEIL`, then *n* lines `x y`. Distances are Euclidean,
  computed in double precision and rounded to the nearest integer (`ROUND`) or up
  (`CEIL`). The vertices *r*, …, *n*−1 form *Q* (*r* = *n* − *q*).
* **Edge list**: a description line, a line `n r p q`, then *n*(*n*−1)/2 lines `u v d`.
  The vertices *r*, …, *n*−1 form *Q*.
* **Matrix**: a line `n p q`, the *q* indices of *Q*, then the full symmetric *n* × *n* matrix.

The distance matrix is stored in full (4*n*² bytes).

### Output

One `key value` pair per line. The first three lines are `best_value` (*f*(*P*)), `P`
and `Q`. The remaining keys repeat the configuration and report the run:

| Key | Meaning |
|---|---|
| `stop_reason` | `exact_certificate` (ExactTest proved optimality), `fixed_q_cap` (*f*(*P*) = *d*(*Q*,*Q*), also optimal), `rescue_exhausted` (TTCS failed), `iteration_limit` or `time_limit` |
| `exact_certificate` | 1 if ExactTest proved the reported value optimal |
| `dynamic_iterations_completed` | iterations of the main loop |
| `initial_active_candidates`, `final_active_candidates` | size of the active candidate set *A* after the reduction with the MultiGreedyStart value, and at the end |
| `exact_ladder_steps`, `exact_commits` | *p*-clique decisions made by ExactTest, and ExactTest calls whose solution became the incumbent |
| `plateau_accepts` | incumbent updates with the same value and a better profile |
| `ttcs_calls`, `ttcs_successes`, `ttcs_work` | TTCS calls, successful calls, distance evaluations |
| `time_load_ms`, `time_solver_ms`, `time_ttcs_ms` | reading the instance, search (the time reported in the paper), TTCS |

## Reproducibility

* All randomness comes from one `std::mt19937_64` stream seeded with `--seed`; each
  TTCS start draws its own seed from it.
* Parallel kernels write to per-index slots that are combined in a fixed order, so the
  result is the same for any `--threads`.
* The budgets of ExactTest and TTCS are counted in deterministic operations (search
  nodes, bitset words, distance evaluations), not in time. Without `--time-limit-ms`,
  a run is determined by the instance and the seed.
* `std::uniform_int_distribution` and `std::shuffle` are implementation-defined, so
  identical results require libstdc++ (GCC). The results in `results/` were obtained
  with GCC 16.1 on Windows; a rebuild with GCC 13.3 on Linux reproduced the same
  solutions and counters on all instances we rechecked.

## Code and paper

| Paper | Code |
|---|---|
| Algorithm 1 (main loop), `Accept`, `ExactTest` | `src/solver.cpp`: `Search::run`, `accept`, `exact_test` |
| `MultiGreedyStart`, `GRASP` | `src/construction.cpp`: `multi_greedy_start`, `grasp` |
| `SwapDescent` (*N*1), *N*2 descent | `src/local_search.cpp`: `swap_descent` |
| `GVNS` | `src/solver.cpp`: `Search::gvns` |
| `VND`, constrained *N*3 descent, `Shake` | `src/vns.cpp`: `variable_neighborhood_descent`, `n3_descent`, `shake` |
| *p*-clique search in *G*<sub>*t*</sub> | `src/exact_clique.cpp`: `decide_target` |
| `TTCS`, `TabuSearch` | `src/ttcs.cpp`: `target_threshold_clique_search`, `tabu_search` |
| *f*(*P*), profile comparison, reduction of *A* | `src/problem.cpp`: `objective`, `improves`, `remove_q_dominated` |
| Table 1 (parameters) | `src/parameters.h` |

`src/parallel.cpp` is the thread team behind the parallel kernels, and
`src/instance.cpp` reads the input formats. At the end of every run the objective is
recomputed independently, through the reduced distance of Cherkesly and Contardo.

**Note on arXiv v1.** Version 1 of the paper describes a shared per-run TTCS budget
of 240·10⁶·*K* distance evaluations. This budget was never reached in any run and was
removed from the code. The results are bit-identical with and without it, which we
verified on all 27,944 runs behind the paper's tables. The description will be
removed in the next version of the paper.

## Instances

`instances/` contains the 860 instances of the paper, one file per instance in the
coordinate format above; the file name is the column `instance` of the results
(`<family>-p<p>-q<q>.txt`). For *p* ≤ 20 they are the instances of Cherkesly and
Contardo (2021), also used by Sánchez-Oro et al. (2025), and for *p* > 20 the
instances introduced by Sánchez-Oro et al. (2025), all based on 40 instances of the
traveling salesman problem. We regenerated all of them, including the elimination of
Cherkesly and Contardo, so a file contains *Q* and only the candidates that remain
after the elimination (see the paper). The largest one, `sra104815-p20-q5`
(*n* = 77,288), needs about 24 GB of memory.

## Citation

```bibtex
@misc{milic2026cpdp,
  title         = {Threshold clique search within {GRASP} and {VNS} for the conditional $p$-dispersion problem},
  author        = {Mili{\'c}, Luka and Uro{\v{s}}evi{\'c}, Dragan},
  year          = {2026},
  eprint        = {2612.01159},
  archivePrefix = {arXiv},
  primaryClass  = {math.OC},
  url           = {https://arxiv.org/abs/2612.01159}
}
```
