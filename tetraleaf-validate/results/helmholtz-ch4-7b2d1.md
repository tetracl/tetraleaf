# Helmholtz CH4.7b2d1: the pool capped by the planned work

Task record `docs/helmholtz/tasks/CH4.7b2d1.md`; roadmap CH4.7b2d1 (CH4.7b2d split at its plan, 2026-12-17). Runs
`tools/helmholtz/tasks/ch4-7b2d1-runs.sh`, tables `tools/helmholtz/tasks/ch4-7b2d1-tables.py`; raw outputs in
`~/projects/fmm-archive/kathleen/ch4-7b2d1/` (the final code's in `avx512-3/` and `avx2-3/`) and
`~/projects/fmm-archive/locust/ch4-7b2d1/`.

## Summary

1. **The rule** (`HelmholtzTuning::work_per_thread`, `WorkPerThread`): each rank's pool takes min(T, ⌈W / w⌉)
   threads. W is the planned work in modelled seconds at one thread: the cost model per level and kind (`HelmholtzCosts`)
   over the plan's counts, with the waves priced per box by the time rule's model, plus the M2L tables' modelled build
   (`TableBuildCosts`) on the levels with V pairs. W, w and the pools' counts are agreed over the ranks. w is per machine
   class. CH4.7a's pool, capped by the points, is still built after step 2. After the operator's settings a pool of the
   work cap's count replaces it only where the two counts differ by more than an eighth (§4). Every output is bit for
   bit the uncapped build's.
2. **w per class** (§2, the plan's reading, the final code):
   - **AVX-512 8 ms** (1.020 against 4 ms's 1.013, a tie within 2 % going to the larger);
   - **AVX2 4 ms** (1.051 against 2 ms's 1.038);
   - **NEON 4 ms** (1.108 against 2 ms's 1.092);
   - 8 ms is the edge of the grid.
3. **Adoption** (§3: work cap ÷ points cap over the fit and held-out cases, medians of three):
   - **AVX-512 passes**: 0.893 over 13 cases, no case above 1.05 net of its spread. W3 at kD = 10, 10⁻⁸, the task's
     named case, reads 0.72; W3 at kD = 10, 10⁻³, 4 × 10 reads 0.65. x86 takes 8 ms as its default; the scalar
     kernel takes it unmeasured.
   - **AVX2 fails**: 0.982. W1 at kD = 10, 2 × 20 reads 1.26: one thread against the points cap's four. AVX2 keeps the
     points cap, and 4 ms stays opt-in.
   - **NEON fails**: 1.064 over 14 cases. W2 at kD = 10, 10⁻³ and 10⁻⁸ read 1.31–1.34: four and five threads against
     the points cap's ten. NEON keeps the points cap, and 4 ms stays opt-in (§5).
4. **A pool built after the plan runs slower at a rank's full count across two sockets** (§4):
   - The first implementation built the pool only after the operator's settings. There, W1 and W3 at kD = 100 at
     1 × 40 evaluated 1.20–1.28× slower at the same 40 threads.
   - Cause: the new threads start on the NUMA node that holds the build's memory (41 busy threads on 21 physical cores,
     20 hyperthread pairs). The scheduler then spreads them by about one core a second.
   - The final rule keeps the step-2 pool unless the counts differ by more than an eighth. With it the large cases
     read 0.99–1.06 at the same threads.
5. **Against `main`** (§6: c824185c, AVX-512, the flagged runs): build plus one evaluation **0.929** (geometric mean).
   - W3 at kD = 10, 10⁻⁸: 22.1 → 15.4 ms (**0.70**). It runs 2 → 4 threads per rank, its evaluation 15.5 → 8.6 ms.
   - W3 at kD = 10, 10⁻³, 1 × 40: 0.97.
   - The rest: 0.99–1.03.
   - NEON (locust, the points cap kept): 0.996.
   - Every checksum is `main`'s.

## 1. Method

- **Machines.**
  - Kathleen: Xeon Gold 6248, 2 × 20 cores with hyperthreading on (80 logical CPUs; NUMA node 0 holds 0–19 and 40–59,
    node 1 holds 20–39 and 60–79). One node per job in `singlenode`, slow nodes excluded. AVX2 by `--p2p avx2`
    (`P2P=avx2`).
  - Jobs on the final code (commit c11f8c2c, `avx512-3/`, `avx2-3/`): 693587 (`threads`, both classes) and 693588 (`cap`
    on both classes, `large-ab`, AVX2's `large`, `ab`).
  - The first placement's jobs: 693576 (`threads`), 693578 (`cap`, `large`), 693579 (`large-ab`), 693584 and 693585
    (the placement of §4 before the keep share; `avx512-2/`).
  - The diagnostic: 693580–693582.
  - locust: §5.
- **Launch settings.** Release builds, BLAS at 1 thread. Ranks bound per socket on Kathleen, by slot on locust.
  `helmholtz_accuracy --settings defaults --levels`, 1,000 samples.
- **Timing.** A time is build plus one evaluation, the slowest rank's, the median of three launches. Two settings that
  are compared run in A B B A A B order.
- **Fit cases** (CH4.7a's: the flagged runs of CH9.1c §3), on Kathleen:
  - W1 and W2 at kD = 10, 10⁻³ (2 × 20 and 4 × 10);
  - W3 at kD = 10, at 10⁻³ (1 × 40) and 10⁻⁸ (4 × 10);
  - W4's sphere (10⁵ points, 4 × 10, 10⁻³).
- **Held-out cases:**
  - CH4.5 §3.4's six rows: W1 and W2 at kD = 30 and W3 at kD = 10, random and constant density, 10⁻³, at 4 × 10;
  - W1 at kD = 50 and W3 at kD = 20, at 1 × 40, 10⁻⁶.
- **Large cases:** CH4.5's W1 and W3 at kD = 100, 10⁻⁶, at 1 × 40 and 4 × 10.
- **Stages.**
  - `threads`: both caps off at 1, 2, 4, 8, 16 and T threads, three rounds. The flags are `--points-per-thread off
    --work-per-thread 1e-12`: the launch reports W and the cap binds at no count.
  - `cap`: `--work-per-thread <w>` against `--work-per-thread off` (the points cap).
  - `large` (one launch each) and `large-ab` (A B B A A B).
  - `ab`: `main`'s binary against the branch's defaults.
  - `smoke`.
- **The readings** (the plan's, stated before the runs):
  - w per class, from `threads` over the fit cases. For each w in {0.25, 0.5, 1, 2, 4, 8} ms, take the rule's count, its
    time (interpolated in log₂ t) over the best measured time, and the geometric mean over the cases. The smallest mean
    wins; a tie within 2 % goes to the larger w.
  - Adoption per class, from `cap` over the fit and held-out cases. The geometric mean of work ÷ points is at most 0.97,
    no case is above 1.05 beyond its spread, and the large cases run at the same threads (or within 1.03 where they
    differ).

## 2. w per class (`threads`, job 693587)

The table gives build plus one evaluation in seconds at T, and the best count. Each "w" column holds the rule's count at
that w and its time over the case's best. W is in modelled seconds at one thread, with each class's own costs.

| case (class) | W s | t = T s | best t | 0.25 ms | 0.5 ms | 1 ms | 2 ms | 4 ms | 8 ms | |
| --- | ---: | ---: | ---: | --- | --- | --- | --- | --- | --- | --- |
| W1, kD = 10, 10⁻³, 2 × 20 (AVX-512) | 1.68e-3 | 0.0060 | 4 | 7, 1.21 | 4, 1.00 | 2, 1.01 | 1, 1.01 | 1, 1.01 | 1, 1.01 | fit |
| W2, kD = 10, 10⁻³, 4 × 10 (AVX-512) | 2.06e-3 | 0.0076 | 1 | 9, 1.39 | 5, 1.28 | 3, 1.17 | 2, 1.07 | 1, 1.00 | 1, 1.00 | fit |
| W3, kD = 10, 10⁻³, 1 × 40 (AVX-512) | 9.81e-2 | 0.0325 | 16 | 40, 1.08 | 40, 1.08 | 40, 1.08 | 40, 1.08 | 25, 1.04 | 13, 1.01 | fit |
| W3, kD = 10, 10⁻⁸, 4 × 10 (AVX-512) | 2.74e-2 | 0.0135 | 8 | 10, 1.02 | 10, 1.02 | 10, 1.02 | 10, 1.02 | 7, 1.02 | 4, 1.08 | fit |
| W4 sphere, 10⁻³, 4 × 10 (AVX-512) | 4.86e-1 | 0.1816 | 10 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | fit |
| W1, kD = 30, 10⁻³, 4 × 10, both densities (AVX-512) | 7.53e-2 | 0.0213–0.0214 | 8–10 | 10, 1.00 | … | … | … | 10, 1.00 | 10, 1.00 | held out |
| W2, kD = 30, 10⁻³, 4 × 10, both densities (AVX-512) | 1.59e-1 | 0.0710 | 10 | 10, 1.00 | … | … | … | 10, 1.00 | 10, 1.00 | held out |
| W3, kD = 10, 10⁻³, 4 × 10, both densities (AVX-512) | 7.09e-2 | 0.0491–0.0501 | 10 | 10, 1.00 | … | … | … | 10, 1.00 | 9, 1.02 | held out |
| W1, kD = 50, 10⁻⁶, 1 × 40 (AVX-512) | 5.92e-1 | 0.0832 | 16 | 40, 1.04 | … | … | … | 40, 1.04 | 40, 1.04 | held out |
| W3, kD = 20, 10⁻⁶, 1 × 40 (AVX-512) | 1.18 | 0.1100 | 40 | 40, 1.00 | … | … | … | 40, 1.00 | 40, 1.00 | held out |
| W1, kD = 10, 10⁻³, 2 × 20 (AVX2) | 3.21e-3 | 0.0062 | 4 | 13, 1.43 | 7, 1.19 | 4, 1.00 | 2, 1.06 | 1, 1.24 | 1, 1.24 | fit |
| W2, kD = 10, 10⁻³, 4 × 10 (AVX2) | 4.03e-3 | 0.0090 | 2 | 10, 1.32 | 9, 1.29 | 5, 1.17 | 3, 1.07 | 2, 1.00 | 1, 1.06 | fit |
| W3, kD = 10, 10⁻³, 1 × 40 (AVX2) | 1.17e-1 | 0.0335 | 16 | 40, 1.05 | 40, 1.05 | 40, 1.05 | 40, 1.05 | 30, 1.04 | 15, 1.01 | fit |
| W3, kD = 10, 10⁻⁸, 4 × 10 (AVX2) | 4.81e-2 | 0.0162 | 10 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 7, 1.05 | fit |
| W4 sphere, 10⁻³, 4 × 10 (AVX2) | 6.81e-1 | 0.2018 | 10 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | fit |

On AVX2 the held-out rows read as AVX-512's: every count is T, and every ratio is 1.00–1.01.

| class | 0.25 ms | 0.5 ms | 1 ms | 2 ms | 4 ms | 8 ms | chosen |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| AVX-512 | 1.130 | 1.071 | 1.052 | 1.035 | 1.013 | 1.020 | 8 ms |
| AVX2 | 1.147 | 1.101 | 1.043 | 1.038 | 1.051 | 1.068 | 4 ms |

- **Determinism.** Every case gives the same checksum at every thread count.
- **The first placement's sweep** (job 693576, a pool built late at every count) read AVX-512 8 ms (1.024 against 1.009)
  and AVX2 8 ms (1.060 against 1.044). Its 1 × 40 counts above 16 carried the late-pool cost (§4), so the sweep was
  rerun; the final sweep moves AVX2 to 4 ms.
- **Where the rule's form changes.** The two 1 × 40 crossing cases planned 0.6–1.2 s, so the cap gave every thread at
  every w. The crossing the plan asked for lies instead in the 4 × 10 held-out rows: W3 at kD = 10 runs 9 of 10 threads at
  8 ms, and W1 at kD = 30 reaches 10 by 0.4 %.
- **Verified range:** W from 1.7 ms to 1.2 s.
- **W is per class.** W1 at kD = 10 plans 1.7 ms on AVX-512 and 3.2 ms on AVX2.

## 3. Adoption (`cap`, job 693588, the final code)

Each ratio is the work cap ÷ the points cap, build plus one evaluation, median of three. AVX-512 runs at 8 ms, AVX2 at
4 ms. "threads" is the work cap's count.

| case | AVX-512 | spread | threads | AVX2 | spread | threads |
| --- | ---: | --- | ---: | ---: | --- | ---: |
| W1, kD = 10, 10⁻³, 2 × 20 | 1.00 | 2 %, 1 % | 1 | **1.26** | 2 %, 1 % | 1 |
| W2, kD = 10, 10⁻³, 4 × 10 | 1.01 | 4 %, 1 % | 1 | 1.01 | 1 %, 2 % | 2 |
| W3, kD = 10, 10⁻³, 1 × 40 | 0.95 | 2 %, 7 % | 13 | 1.03 | 4 %, 1 % | 30 |
| W3, kD = 10, 10⁻⁸, 4 × 10 | **0.72** | 3 %, 2 % | 4 | 0.82 | 2 %, 3 % | 10 |
| W4 sphere, 10⁻³, 4 × 10 | 0.99 | 1 %, 8 % | 10 | 1.00 | 1 %, 1 % | 10 |
| W1, kD = 30, 10⁻³, 4 × 10, constant / random | 0.92 / 0.93 | ≤ 3 % | 10 | 1.03 / 1.01 | ≤ 5 % | 10 |
| W2, kD = 30, 10⁻³, 4 × 10, constant / random | 0.98 / 0.99 | ≤ 5 % | 10 | 1.02 / 1.03 | ≤ 3 % | 10 |
| W3, kD = 10, 10⁻³, 4 × 10, constant / random | **0.65 / 0.65** | ≤ 3 % | 9 | 0.85 / 0.81 | ≤ 2 % | 10 |
| W1, kD = 50, 10⁻⁶, 1 × 40 | 1.00 | 5 %, 1 % | 39 (kept) | 1.01 | 12 %, 6 % | 40 |
| W3, kD = 20, 10⁻⁶, 1 × 40 | 0.96 | 4 %, 3 % | 40 | 0.98 | 4 %, 8 % | 40 |
| geometric mean | **0.893** | | | 0.982 | | |
| the largest ratio less its spread | 0.977 | | | 1.247 | | |
| adoption | passes | | | fails | | |

Where the gains come from: the trees the points cap under-threads.
- W3 at kD = 10, 4 × 10 holds 4,032 points per rank: 4 threads by points, 9 by work. Its build, Batched's matrices,
  falls from 76 to 48 ms.
- W3 at 10⁻⁸ has every V pair converted to P2P: 2 threads by points, 4 by work. Its evaluation falls from 15.0 to
  8.8 ms.

AVX2's loss is W1 at kD = 10. Its W of 3.2 ms at 4 ms per thread gives one thread, where the points cap at G = 512 gives
four, and its P2P goes from 2.0 to 3.5 ms. The same case keeps AVX2 at the points cap at every w above 1 ms (§2).

## 4. Where the pool is built

The first implementation built the pool only after the operator's settings, with an early points-cap pool only where a
step before the plan ran on it. `large` (job 693578) and `large-ab` (job 693579, node-c11a-011) then found these
evaluations, at the same threads and checksums:

| case | evaluate s, points cap | evaluate s, work cap (pool after the plan) | ratio | final code: work cap (points cap) |
| --- | ---: | ---: | ---: | ---: |
| W1, kD = 100, 10⁻⁶, 1 × 40 | 0.094 | 0.113 | 1.20 | 0.107 (0.099) |
| W3, kD = 100, 10⁻⁶, 1 × 40 | 3.652 | 4.669 | 1.28 | 3.573 (3.646) |
| W1, kD = 100, 10⁻⁶, 4 × 10 | 0.076 | 0.078 | 1.02 | 0.080 (0.084) |
| W3, kD = 100, 10⁻⁶, 4 × 10 | 3.131 | 3.114 | 1.00 | 3.118 (3.108) |

- **Every kind was slower alike**, only at one rank across both sockets: P2P went from 4.53 to 5.39 ns per interaction,
  the waves' M2L from 1.30 to 1.88 s.
- **The diagnostic** (jobs 693580–693582) sampled `ps -L` every 0.3 s and took the physical core as the logical CPU
  mod 40.
  - With the pool built after step 2, the 40 busy threads sat on 38–40 physical cores throughout.
  - With the pool built after the plan, they started on 21 physical cores: 20 hyperthread pairs, one NUMA node's 20 cores
    and one more. They spread by about one core a second, reaching 27–29 cores after 10 s.
  - Every thread's mask was the whole node (0–79). The threads start where the build's memory is (Linux NUMA balancing is
    on, `numa_balancing` 1), and the scheduler moves them slowly.
- **The fix.** The rule keeps CH4.7a's pool from step 2 and builds a new one only where the work cap's count differs by
  more than an eighth (`POOL_KEEP_SHARE`).
  - Between the first fix and the final code, W1 at kD = 50, 1 × 40 still rebuilt its pool from 39 to 40 threads. Its
    "pool" part went from 2.9 to 8.5 ms, a ratio of 1.06 within a 15 % spread. The eighth keeps it at 39 (1.00, §3).
  - On the large cases both caps give T. The final `large-ab` reads 0.99–1.06 (geometric mean 1.014; every count is 40
    or 10, every checksum the same).
  - W1 at kD = 100, 1 × 40 read 1.06 there and 1.01 in the run before (job 693584): the same code path and threads,
    within the run-to-run spread of a 0.24 s case.
  - Where a small tree's count does change (4–15 threads, by more than an eighth), the new pool is late too. At those
    counts one node holds the threads without pairing, and `cap` shows no loss there.
- The finding bears on any pool built late (`tetraleaf-exec/CLAUDE.md`).

## 5. NEON (locust)

- **Runs.** locust (Neoverse-V2, 72 cores), `GATE=1` (others at 3–4 % of a core before and during every launch),
  2026-12-18 00:06–00:21, held in the slot ledger after the mac lane's CHA.6b and the locust lane's CH4.7b2a. The branch's
  code is c11f8c2c's; `main` c824185c beside it.
- **Cases.** CH4.7a's six (W2 at kD = 10 at 10⁻³, 10⁻⁶, 10⁻⁸ and W3 at kD = 10 at 10⁻³, 10⁻⁶, all at 1 × 72; W4's cube,
  10⁵ points, at 4 × 18); the held-out rows at 4 × 18 and 1 × 72; the large cases at 1 × 72 and 4 × 18.

`threads` (the fit cases; W in NEON's costs):

| case | W s | t = T s | best t | 1 ms | 2 ms | 4 ms | 8 ms |
| --- | ---: | ---: | ---: | --- | --- | --- | --- |
| W2, kD = 10, 10⁻³ | 1.48e-2 | 0.0097 | 16 | 15, 1.00 | 8, 1.03 | 4, 1.15 | 2, 1.70 |
| W2, kD = 10, 10⁻⁶ | 7.20e-2 | 0.0216 | 16 | 72, 1.58 | 37, 1.32 | 19, 1.07 | 10, 1.09 |
| W2, kD = 10, 10⁻⁸ | 1.88e-2 | 0.0079 | 8 | 19, 1.15 | 10, 1.02 | 5, 1.39 | 3, 1.87 |
| W3, kD = 10, 10⁻³ | 9.32e-2 | 0.0164 | 72 | 72, 1.00 | 47, 1.00 | 24, 1.01 | 12, 1.11 |
| W3, kD = 10, 10⁻⁶ | 9.68e-2 | 0.0179 | 16 | 72, 1.28 | 49, 1.21 | 25, 1.08 | 13, 1.08 |
| W4 cube, 10⁻³, 4 × 18 | 8.99e-1 | 0.1241 | 16 | 18, 1.00 | 18, 1.00 | 18, 1.00 | 18, 1.00 |

- **The reading.** The geometric means over w = 0.25 … 8 ms are 1.353, 1.259, 1.152, 1.092, **1.108**, 1.270, so 4 ms
  (a tie within 2 % goes to the larger). Every checksum is the same at every count.
- **Why no w fits.** The model's W does not order NEON's small trees as their best counts do. W2 at 10⁻³ and 10⁻⁸ plan
  15–19 ms and run best at 8–16 threads; W2 at 10⁻⁶ plans 72 ms and runs best at 16. So no single w serves all three. The
  points cap (G = 256, CH4.7a's 1.044 on these cases) gives each of them 10 threads.

`cap` (work cap at 4 ms ÷ points cap, median of three; the work cap's threads in brackets):

| case | work ÷ points |
| --- | --- |
| W2, kD = 10, 10⁻³ | 1.31 (4) |
| W2, kD = 10, 10⁻⁶ | 0.98 (19) |
| W2, kD = 10, 10⁻⁸ | 1.34 (5) |
| W3, kD = 10, 10⁻³ | 1.12 (24) |
| W3, kD = 10, 10⁻⁶ | 1.06 (25) |
| W4's cube | 1.01 |
| W1, kD = 30 (held out) | 1.05–1.07 (14) |
| W2, kD = 30 (held out) | 1.04–1.07 (18) |
| W3, kD = 10, 4 × 18 (held out) | 0.92–0.96 (13) |
| W1, kD = 50 (held out) | 1.03 |
| W3, kD = 20 (held out) | 1.02 |

- **Adoption fails.** The geometric mean is **1.064**, and the largest ratio less its spread 1.32. NEON keeps the points
  cap (`WORK_PER_THREAD_NEON` is `None`), and 4 ms stays opt-in.
- **Large cases** (`large-ab`): 1.00–1.02 at the same threads (72, 18), every checksum the same.

## 6. Against `main` (`ab`, job 693588)

`main` c824185c (base) against the branch's defaults (after), AVX-512, median of three.

| case | base build s | after build s | base evaluate s | after evaluate s | after ÷ base | spread base, after | threads after (base) |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| W1, kD = 10, 10⁻³, 2 × 20 | 0.0030 | 0.0030 | 0.0020 | 0.0019 | 1.00 | 68 %, 4 % | 1 (1) |
| W2, kD = 10, 10⁻³, 4 × 10 | 0.0046 | 0.0044 | 0.0023 | 0.0024 | 0.99 | 3 %, 2 % | 1 (1) |
| W3, kD = 10, 10⁻³, 1 × 40 | 0.0280 | 0.0276 | 0.0049 | 0.0044 | 0.97 | 4 %, 1 % | 13 (8) |
| W3, kD = 10, 10⁻⁸, 4 × 10 | 0.0066 | 0.0068 | 0.0155 | 0.0086 | **0.70** | 2 %, 2 % | 4 (2) |
| W4 sphere, 10⁻³, 4 × 10 | 0.1400 | 0.1450 | 0.0370 | 0.0369 | 1.03 | 1 %, 1 % | 10 (10) |

- **Geometric mean:** 0.929. Every checksum is `main`'s.
- **NEON** (locust, the points cap kept; CH4.7a's six cases): 0.97–1.03, geometric mean **0.996**, every checksum `main`'s.
  The class builds as `main` does but for the work cap's one all-reduce.
- **What the new step costs:** the planned work's step (the cost model over the plan's counts and the planned tables,
  one all-reduce) takes about 0.1 ms on the small trees.
- **Beside FMM3D's calls** (CH9.1c §3, indicative only):
  - W3 at kD = 10, 10⁻⁸: 15.4 ms against FMM3D's 20.9 ms (0.74). It read 2.85 at CH4.7a; CH4.7b1a's quadrature and
    this cap bring it below.
  - W3 at 10⁻³, 1 × 40: 32.0 ms against 11.5 ms. The cause is Batched's matrices (CH4.7b2a and CH4.7b2b).
  - The one-leaf trees: 4.9 and 6.8 ms against 2.7 and 5.0 ms (CH4.7b2d2).

## 7. The calibrations made under the points cap

- **CH4.7a's G:** kept. It now sizes the pool built at step 2, and it is the cap of AVX2 and NEON. Not refitted.
- **CH4.7b1b's FMM-build check of `TableBuildCosts`**, and the load factor CH4.7b2a fits on those builds: x86's diagonal
  and waves parts ran 1.3–1.7× their one-thread time at the threads they ran on. Those runs are CH4.5's large cases and
  W1 and W3 at kD = 100 at the best split, where the work cap gives the same T (§4). The factor still binds.
- **CH4.7b1c's per-level scores:** its cases are large (W2 at kD = 100–500 and CH4.6a2's), and the cap gives T there.
  Not re-opened.
- **The cost model per level and kind (`HelmholtzCosts`):** it reads no thread count, and the cut's weights are
  unchanged.

## 8. Deviations

- **The pool's placement changed after the data** (§4).
  - The plan built the pool after step 6 under a work cap.
  - `large` showed the late pool's cost, and the diagnostic its cause.
  - The rule now keeps step 2's pool unless the counts differ by more than an eighth; the eighth was added after the
    self-review flagged W1 at kD = 50's 39 → 40 rebuild.
  - Every stage was rerun on the final code (jobs 693587, 693588). That moved AVX2's w from 8 to 4 ms; its adoption
    fails at both.
- **`large-ab` was added:** one launch per setting could not tell noise from the 1.28×.
- **The two 1 × T held-out cases did not cross T** (§2); the 4 × 10 held-out rows did.
- **The tables script first keyed the outputs by case alone,** so AVX-512 and AVX2 merged. This was fixed before any
  reading.
- **The gate** leaves out this user's own `helmholtz_` processes (as CH4.7a's does), so on locust another lane's runs are
  not seen by it. Locust runs start after the other lane's "done" (the lane rules).

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
R=../../runs/ch4-7b2d1 B=target/release/examples/helmholtz_accuracy                   # Kathleen, from the branch's tree
tools/helmholtz/tasks/ch4-7b2d1-runs.sh $R/avx512-3 threads $B
P2P=avx2 tools/helmholtz/tasks/ch4-7b2d1-runs.sh $R/avx2-3 threads $B
W_SECONDS=0.008 tools/helmholtz/tasks/ch4-7b2d1-runs.sh $R/avx512-3 cap $B                  # and large-ab
W_SECONDS=0.004 P2P=avx2 tools/helmholtz/tasks/ch4-7b2d1-runs.sh $R/avx2-3 cap $B           # and large
tools/helmholtz/tasks/ch4-7b2d1-runs.sh $R/avx512-3 ab ../detached-c824185c/$B $B
GATE=1 tools/helmholtz/tasks/ch4-7b2d1-runs.sh /data/ucahtbe/fmm/runs/ch4-7b2d1/neon threads $B  # locust; then cap and
#   large-ab with W_SECONDS=0.004, ab with main's binary
python3 tools/helmholtz/tasks/ch4-7b2d1-tables.py threads|cap|ab|large|parts <dirs>
```
