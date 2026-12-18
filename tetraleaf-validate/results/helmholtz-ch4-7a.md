# Helmholtz CH4.7a: the build's fixed steps on small trees

Task record `docs/helmholtz/tasks/CH4.7a.md`; roadmap CH4.7a (CH4.7 split at its plan, 2026-12-17). Runs
`tools/helmholtz/ch4-7a-runs.sh`, tables `tools/helmholtz/tasks/ch4-7a-tables.py`; raw outputs in
`~/projects/fmm-archive/kathleen/ch4-7a/` and `~/projects/fmm-archive/locust/ch4-7a/`.

## Summary

1. **The pool capped by the points** (`HelmholtzTuning::points_per_thread`, default the machine class's G): each rank's
   pool takes min(T, ⌈n / G⌉) threads, n the most points (sources plus targets) one rank passes, agreed in step 2. G by
   the plan's reading of build plus one evaluation per thread count (§2): **AVX-512 and scalar 1024, AVX2 512, NEON 256**
   (AVX2's own reading, signed off at question 1: the user, 2026-12-17, "Q1 as recommended").
   The output is bit for bit the uncapped build's on every launch (checksums), and the cap binds on no case of CH4.5's
   large ones (§5).
2. **Its effect, the cap alone** (one binary, default against `--points-per-thread off`, A B B A A B, three launches
   each; §3): locust (NEON, 1 × 72) geometric mean **0.732** of build plus one evaluation over the six cases (W2 at
   kD = 10 0.57–0.66, W3 at kD = 10 0.75–0.92, W4's cube 0.99); Kathleen AVX-512 **0.933** (W1, W2 at kD = 10 0.79, 0.86;
   W3 at kD = 10, 10⁻⁸ **1.06**, where 2 threads per rank run its all-converted P2P); AVX2 at x86's 1024 **1.055** (W3 at
   10⁻⁸ 1.18, W3 at 10⁻³ 1.11): question 1 proposes AVX2's own 512.
3. **Against `main`** (c34397fb, §4): locust 0.721 (0.51–1.01), Kathleen 1.054 (0.99–1.18, W1's base spread 1,350 %).
   Every checksum the same.
4. **The V rule after the plan before the tables** (a level with waves it empties takes no waves' tables; RCR's M2L
   tables and blocks only on levels with V pairs, on any level since this task): confirmed that Kathleen's W3 at kD = 10, 10⁻⁸ loses all 3,096 V pairs of
   level 2 to the rule (job 693344), but the 40 ms its build spent in "plane-wave tables" is the waves' **quadrature**
   (its α counts, node by node), which the level's choice and wave count need whether it keeps a pair or not: the
   leave-out moves it (into "replan" at 4 ranks, the `Global` weights' planned work; into the tables' split at 1 rank)
   and saves only the shift tables and buffers (§6). The quadrature goes to CH4.7b1 (an Also).
5. **Against FMM3D** (CH9.1c §3's calls, ours under the defaults from these runs; indicative, not a matched-accuracy
   rerun): locust's W2 at 10⁻⁶ 0.86 of FMM3D's closest call (1.23 at CH9.1c) and W3 at 10⁻⁶ 0.94 (1.19) now below it;
   W3 at 10⁻³ (1.60) and the cube (1.51) stay, Batched's matrices (CH4.7b). Kathleen's five stay flagged (1.2–2.9):
   their losses are the matrices, the quadrature and, on the one-leaf trees, builds of 3.0–4.6 ms against FMM3D's 2.7–5.0 ms
   call (§4).

## 1. Method

- **Machines.** Kathleen: Xeon Gold 6248, 2 × 20 cores, one node per job (`singlenode`, slow nodes excluded), jobs
  693348 (`threads`, node-c11a-142), 693352 (`ab`, `large`, node-c11a-112), 693353 (`cap`, node-c11a-112); 693344
  (`main`'s smoke, node-c11b-011). locust: Neoverse-V2, 72 cores, quiet gate `GATE=1` (load 0.0–1.0, no launch
  contended). The ranks bound per socket (Kathleen) or by slot (locust), `PE` = the split's threads; BLAS at 1 thread;
  release builds; `helmholtz_accuracy --settings defaults --levels`, 1,000 samples.
- **Cases.** The nine flagged runs of CH9.1c §3 at their splits, and locust's W2 at kD = 10 at 10⁻³ and 10⁻⁸ (A31):
  Kathleen W1, W2 at kD = 10 (10⁻³, 2 × 20 and 4 × 10), W3 at kD = 10 (10⁻³ at 1 × 40, 10⁻⁸ at 4 × 10), W4's sphere
  (10⁵ points, kD = 10, 10⁻³, 4 × 10); locust W2 at kD = 10 (10⁻⁶, 10⁻³, 10⁻⁸, 1 × 72), W3 at kD = 10 (10⁻³, 10⁻⁶,
  1 × 72), W4's cube (10⁵, 10⁻³, 4 × 18). A time is the median of three launches, the slowest rank's; the build table
  reads to the microsecond below 0.1 s since this task (`main`'s harness reads to the millisecond, so the `ab` stage's
  base side is coarser).
- **Stages.** `threads`: the cap off at 1, 2, 4, 8, 16 and the split's threads, three rounds (forward, reversed,
  forward). `ab`: `main`'s binary (base) against the branch's (after), A B B A A B. `cap`: the branch's default against
  `--points-per-thread off`, A B B A A B. `large`: CH4.5's large cases W1 and W3 at kD = 100, 10⁻⁶, at the best split and
  1 × N, cap on and off.
- **G's reading** (the plan's, stated before the runs): for G in {256, 512, 1024, 2048}, the rule's thread count per case
  and its time from `threads` (interpolated in log₂ t between measured counts where the rule's count was not measured,
  a detail the plan left open), over the case's best measured count; per class the geometric mean; the smallest wins, a
  tie within 2 % to the larger G; AVX2 takes x86's G unless its own reading lies more than one grid step away.

## 2. G per class (`threads`)

Build plus one evaluation, seconds; "G: t, ÷ best" is the rule's thread count and its time over the case's best.

Kathleen, AVX-512 (job 693348):

| case | ε | split | n per rank | t = 1 | t = 2 | t = 4 | t = 8 | t = 16 | t = T | best t | G = 256 | G = 512 | G = 1024 | G = 2048 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1, kD = 10 | 1e-3 | 2x20 | 796 | 0.0038 | 0.0038 | 0.0039 | 0.0050 | 0.0058 | 0.0063 | 1 | 4, 1.02 | 2, 1.01 | 1, 1.00 | 1, 1.00 |
| W2, kD = 10 | 1e-3 | 4x10 | 638 | 0.0057 | 0.0059 | 0.0067 | 0.0072 | – | 0.0077 | 1 | 3, 1.12 | 2, 1.04 | 1, 1.00 | 1, 1.00 |
| W3, kD = 10 | 1e-3 | 1x40 | 8064 | 0.0901 | 0.0566 | 0.0400 | 0.0309 | 0.0298 | 0.0311 | 16 | 32, 1.03 | 16, 1.00 | 8, 1.04 | 4, 1.34 |
| W3, kD = 10 | 1e-8 | 4x10 | 2016 | 0.0644 | 0.0570 | 0.0548 | 0.0559 | – | 0.0561 | 4 | 8, 1.02 | 4, 1.00 | 2, 1.04 | 1, 1.18 |
| W4 sphere, kD = 10 | 1e-3 | 4x10 | 50000 | 0.4770 | 0.3070 | 0.2274 | 0.1827 | – | 0.1777 | 10 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 |

Geometric means: 1.038, 1.009, **1.015**, 1.096: G = 1024 (within 2 % of 512's, the larger).

Kathleen, AVX2 (`--p2p avx2`, the same job): geometric means 1.028, **1.017**, 1.110, 1.218: its own reading 512, one grid
step from x86's, so by the rule AVX2 takes 1024 (question 1). Its rows: W1 4, 1.00 at 256 (best t = 4); W2 best t = 2;
W3 at 10⁻³ best 16; W3 at 10⁻⁸ best 8 (t = 2: 1.14); the sphere at 10 threads.

locust, NEON:

| case | ε | split | n per rank | t = 1 | t = 2 | t = 4 | t = 8 | t = 16 | t = 72 | best t | G = 256 | G = 512 | G = 1024 | G = 2048 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W2, kD = 10 | 1e-3 | 1x72 | 2552 | 0.0146 | 0.0085 | 0.0055 | 0.0051 | 0.0049 | 0.0090 | 16 | 10, 1.03 | 5, 1.10 | 3, 1.37 | 2, 1.72 |
| W2, kD = 10 | 1e-6 | 1x72 | 2552 | 0.0637 | 0.0354 | 0.0209 | 0.0154 | 0.0136 | 0.0215 | 16 | 10, 1.09 | 5, 1.41 | 3, 1.98 | 2, 2.61 |
| W2, kD = 10 | 1e-8 | 1x72 | 2552 | 0.0192 | 0.0102 | 0.0057 | 0.0045 | 0.0048 | 0.0082 | 8 | 10, 1.02 | 5, 1.19 | 3, 1.70 | 2, 2.28 |
| W3, kD = 10 | 1e-3 | 1x72 | 8064 | 0.0959 | 0.0540 | 0.0309 | 0.0209 | 0.0170 | 0.0167 | 72 | 32, 1.01 | 16, 1.02 | 8, 1.25 | 4, 1.85 |
| W3, kD = 10 | 1e-6 | 1x72 | 8064 | 0.0859 | 0.0481 | 0.0275 | 0.0181 | 0.0138 | 0.0174 | 16 | 32, 1.12 | 16, 1.00 | 8, 1.30 | 4, 1.99 |
| W4 cube, kD = 10 | 1e-3 | 4x18 | 50000 | 0.5600 | 0.3350 | 0.2160 | 0.1598 | 0.1306 | 0.1297 (18) | 18 | 18, 1.00 | 18, 1.00 | 18, 1.00 | 18, 1.00 |

Geometric means: **1.044**, 1.111, 1.400, 1.831: G = 256, the grid's smallest; W2's best counts (16 threads at n = 2,552)
want about 160 points per thread, so NEON's optimum may lie below the grid (not run: a G below 256 would bind sooner on
mid-sized trees, which no case here covers). At 72 threads the pool (2.0 ms) and every thread's scratch
(6.6 ms on W2 at 10⁻⁶) cost what 16 threads do not (`parts`: build 14.5 ms at 72 against 8.2 ms at 16).

Every case's checksum is the same at every thread count, on both machines.

## 3. The cap alone (`cap`)

The branch's binary; "off" `--points-per-thread off`, "cap" the default; build plus one evaluation, median of three.

| machine, class | case | ε | split | off s | cap s | cap ÷ off | spread off, cap | threads |
| --- | --- | --- | --- | ---: | ---: | ---: | --- | ---: |
| Kathleen, AVX-512 | W1, kD = 10 | 1e-3 | 2x20 | 0.0063 | 0.0050 | 0.79 | 8 %, 1 % | 1 |
| | W2, kD = 10 | 1e-3 | 4x10 | 0.0080 | 0.0069 | 0.86 | 3 %, 1 % | 1 |
| | W3, kD = 10 | 1e-3 | 1x40 | 0.0328 | 0.0330 | 1.01 | 5 %, 6 % | 8 |
| | W3, kD = 10 | 1e-8 | 4x10 | 0.0562 | 0.0595 | 1.06 | 2 %, 2 % | 2 |
| | W4 sphere | 1e-3 | 4x10 | 0.1795 | 0.1763 | 0.98 | 1 %, 2 % | 10 |
| Kathleen, AVX2 (G = 1024) | W1, kD = 10 | 1e-3 | 2x20 | 0.0063 | 0.0065 | 1.02 | 9 %, 1 % | 1 |
| | W2, kD = 10 | 1e-3 | 4x10 | 0.0091 | 0.0089 | 0.97 | 2 %, 1 % | 1 |
| | W3, kD = 10 | 1e-3 | 1x40 | 0.0323 | 0.0360 | 1.11 | 1 %, 1 % | 8 |
| | W3, kD = 10 | 1e-8 | 4x10 | 0.0572 | 0.0674 | 1.18 | 3 %, 4 % | 2 |
| | W4 sphere | 1e-3 | 4x10 | 0.1996 | 0.1999 | 1.00 | 0 %, 2 % | 10 |
| locust, NEON | W2, kD = 10 | 1e-3 | 1x72 | 0.0092 | 0.0052 | 0.57 | 2 %, 6 % | 10 |
| | W2, kD = 10 | 1e-6 | 1x72 | 0.0219 | 0.0146 | 0.66 | 2 %, 2 % | 10 |
| | W2, kD = 10 | 1e-8 | 1x72 | 0.0079 | 0.0048 | 0.61 | 5 %, 4 % | 10 |
| | W3, kD = 10 | 1e-3 | 1x72 | 0.0165 | 0.0152 | 0.92 | 3 %, 5 % | 32 |
| | W3, kD = 10 | 1e-6 | 1x72 | 0.0185 | 0.0139 | 0.75 | 2 %, 3 % | 32 |
| | W4 cube | 1e-3 | 4x18 | 0.1323 | 0.1304 | 0.99 | 4 %, 1 % | 18 |

Geometric means: AVX-512 0.933, AVX2 1.055, NEON 0.732. W3 at 10⁻⁸ on x86 is the rule's one loss on AVX-512: the V rule
converts every V pair there (16.3 million near interactions), so the work per point is far above the cubes' and the
sphere's, and a cap by points leaves the P2P 2 threads per rank (its evaluation 5.5 → 11.6 ms). A cap by the planned work
rather than the points is CH4.7b2's (an Also).

### 3a. The build by part

The `cap` stage's launches, milliseconds, median of three, each part the slowest rank's (`ch4-7a-tables.py parts`; the
parts from "matrices" to "scratch" lie within "operator"). The cap saves the pool (Kathleen 0.8–1.7 ms on the one-leaf
trees; locust 2.0 ms at 72 threads) and the threads' scratch (locust 7.0 → 0.8 ms on W2 at 10⁻⁶); the tables built on the
pool take longer on fewer threads (locust's waves' tables there 4.4 → 6.5 ms at 10 threads), the other parts stay.

| machine | case | ε | setting | settings | pool | octree | counts | plan | operator | matrices | plane-wave tables | scratch | replan | evaluator | build | evaluate |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Kathleen AVX-512 | W1, kD = 10 | 1e-3 | cap | 0.27 | 0.02 | 0.39 | 0.77 | 0.11 | 0.59 | 0.03 | 0.10 | 0.06 | 0.10 | 0.37 | 3.02 | 1.93 |
| Kathleen AVX-512 | W1, kD = 10 | 1e-3 | off | 0.25 | 1.74 | 0.41 | 0.83 | 0.13 | 0.79 | 0.04 | 0.15 | 0.17 | 0.11 | 0.48 | 5.15 | 1.27 |
| Kathleen AVX-512 | W2, kD = 10 | 1e-3 | cap | 0.37 | 0.03 | 0.69 | 1.13 | 0.17 | 0.78 | 0.06 | 0.11 | 0.10 | 0.18 | 0.69 | 4.58 | 2.32 |
| Kathleen AVX-512 | W2, kD = 10 | 1e-3 | off | 0.36 | 0.80 | 0.69 | 1.16 | 0.17 | 0.94 | 0.06 | 0.16 | 0.17 | 0.19 | 0.76 | 5.67 | 2.34 |
| Kathleen AVX-512 | W3, kD = 10 | 1e-3 | cap | 0.13 | 0.26 | 0.62 | 1.02 | 0.73 | 24.40 | 23.54 | 0.14 | 0.29 | 0.01 | 0.30 | 28.62 | 4.53 |
| Kathleen AVX-512 | W3, kD = 10 | 1e-3 | off | 0.13 | 3.28 | 0.70 | 1.07 | 0.74 | 19.71 | 18.46 | 0.13 | 0.66 | 0.01 | 0.37 | 27.56 | 5.33 |
| Kathleen AVX-512 | W3, kD = 10 | 1e-8 | cap | 0.36 | 0.15 | 0.90 | 1.55 | 0.56 | 1.36 | 0.12 | 0.09 | 0.72 | 40.90 | 0.72 | 47.41 | 11.56 |
| Kathleen AVX-512 | W3, kD = 10 | 1e-8 | off | 0.37 | 0.79 | 0.92 | 1.52 | 0.55 | 2.06 | 0.09 | 0.03 | 1.45 | 42.48 | 0.99 | 50.56 | 5.54 |
| Kathleen AVX-512 | W4 sphere | 1e-3 | cap | 0.47 | 0.76 | 6.99 | 5.79 | 8.11 | 107.00 | 105.00 | 0.19 | 0.36 | 0.36 | 2.00 | 140.00 | 36.28 |
| Kathleen AVX-512 | W4 sphere | 1e-3 | off | 0.51 | 0.82 | 6.99 | 5.83 | 8.23 | 109.00 | 107.00 | 0.19 | 0.34 | 0.34 | 2.01 | 143.00 | 36.54 |
| locust | W2, kD = 10 | 1e-3 | cap | 0.07 | 0.19 | 0.15 | 0.23 | 0.31 | 0.87 | 0.00 | 0.09 | 0.16 | 0.01 | 0.22 | 2.36 | 2.82 |
| locust | W2, kD = 10 | 1e-3 | off | 0.06 | 2.05 | 0.16 | 0.23 | 0.31 | 1.39 | 0.00 | 0.08 | 0.47 | 0.01 | 0.12 | 4.44 | 4.67 |
| locust | W2, kD = 10 | 1e-6 | cap | 0.07 | 0.25 | 0.16 | 0.22 | 0.32 | 7.47 | 0.00 | 6.52 | 0.78 | 0.01 | 0.20 | 9.07 | 5.48 |
| locust | W2, kD = 10 | 1e-6 | off | 0.07 | 1.98 | 0.18 | 0.26 | 0.34 | 11.55 | 0.00 | 4.36 | 7.01 | 0.01 | 0.21 | 14.93 | 6.89 |
| locust | W2, kD = 10 | 1e-8 | cap | 0.07 | 0.23 | 0.10 | 0.19 | 0.04 | 0.29 | 0.00 | 0.09 | 0.08 | 0.01 | 0.11 | 1.32 | 3.45 |
| locust | W2, kD = 10 | 1e-8 | off | 0.06 | 1.98 | 0.10 | 0.20 | 0.04 | 0.47 | 0.00 | 0.08 | 0.27 | 0.01 | 0.10 | 3.21 | 4.70 |
| locust | W3, kD = 10 | 1e-3 | cap | 0.08 | 0.77 | 0.35 | 0.47 | 0.38 | 9.03 | 8.62 | 0.09 | 0.12 | 0.01 | 0.15 | 11.86 | 3.25 |
| locust | W3, kD = 10 | 1e-3 | off | 0.07 | 1.71 | 0.33 | 0.50 | 0.37 | 8.90 | 8.37 | 0.08 | 0.26 | 0.01 | 0.16 | 12.56 | 4.10 |
| locust | W3, kD = 10 | 1e-6 | cap | 0.07 | 0.75 | 0.35 | 0.46 | 0.38 | 6.57 | 0.00 | 3.79 | 2.60 | 0.01 | 0.27 | 9.36 | 4.41 |
| locust | W3, kD = 10 | 1e-6 | off | 0.08 | 1.74 | 0.30 | 0.47 | 0.38 | 9.33 | 0.00 | 4.04 | 5.09 | 0.01 | 0.30 | 13.45 | 5.30 |
| locust | W4 cube | 1e-3 | cap | 0.20 | 0.55 | 4.92 | 4.37 | 16.33 | 58.92 | 57.76 | 0.08 | 0.32 | 0.20 | 4.29 | 97.34 | 33.10 |
| locust | W4 cube | 1e-3 | off | 0.20 | 0.59 | 4.49 | 4.50 | 16.32 | 57.11 | 55.99 | 0.08 | 0.27 | 0.18 | 4.05 | 96.11 | 33.07 |

## 4. Against `main` (`ab`), and beside FMM3D

`main` c34397fb (base) against the branch (after), build plus one evaluation, median of three; FMM3D's call of CH9.1c §3
(the flagged match, closest / within 5 %) and ours ÷ it, ours from these runs (not a matched-accuracy rerun: the same
problem, ε and split, `helmholtz_accuracy`'s sampling in place of `compare`'s).

| machine | case | ε | split | base s | after s | after ÷ base | spread base, after | FMM3D call s | ours ÷ FMM3D, CH9.1c → now |
| --- | --- | --- | --- | ---: | ---: | ---: | --- | ---: | --- |
| Kathleen | W1, kD = 10 | 1e-3 | 2x20 | 0.0060 | 0.0071 | 1.18 | 1350 %, 40 % | 0.002668 | 2.41 → 2.66 (1.87 in `cap`) |
| | W2, kD = 10 | 1e-3 | 4x10 | 0.0070 | 0.0069 | 0.99 | 14 %, 2 % | 0.005037 | 1.50 → 1.37 |
| | W3, kD = 10 | 1e-3 | 1x40 | 0.0330 | 0.0337 | 1.02 | 3 %, 2 % | 0.011495 | 2.82 → 2.93 |
| | W3, kD = 10 | 1e-8 | 4x10 | 0.0560 | 0.0596 | 1.06 | 2 %, 4 % | 0.020912 | 2.59 → 2.85 |
| | W4 sphere | 1e-3 | 4x10 | 0.1750 | 0.1805 | 1.03 | 2 %, 3 % | 0.151 / 0.140 | 1.17 / 1.26 → 1.20 / 1.29 |
| locust | W2, kD = 10 | 1e-6 | 1x72 | 0.0220 | 0.0148 | 0.67 | 5 %, 2 % | 0.017301 / 0.014812 | 1.23 / 1.44 → **0.86** / 1.00 |
| | W2, kD = 10 | 1e-3 | 1x72 | 0.0100 | 0.0051 | 0.51 | 20 %, 3 % | – (A31) | – |
| | W2, kD = 10 | 1e-8 | 1x72 | 0.0080 | 0.0048 | 0.60 | 0 %, 2 % | – (A31) | – |
| | W3, kD = 10 | 1e-3 | 1x72 | 0.0170 | 0.0152 | 0.89 | 6 %, 1 % | 0.009505 | 1.72 → 1.60 |
| | W3, kD = 10 | 1e-6 | 1x72 | 0.0180 | 0.0138 | 0.77 | 6 %, 9 % | 0.014604 | 1.19 → **0.94** |
| | W4 cube | 1e-3 | 4x18 | 0.1310 | 0.1317 | 1.01 | 2 %, 1 % | 0.086931 | 1.42 → 1.51 |

Geometric means after ÷ base: Kathleen 1.054, locust 0.721. Every checksum is `main`'s. What stays: Batched's matrices
for one evaluation (Kathleen's W3 at 10⁻³ and sphere, locust's W3 at 10⁻³ and cube: CH4.7b1, CH4.7b2), the waves'
quadrature (Kathleen's W3 at 10⁻⁸, §6: CH4.7b1), and on the one-leaf trees (W1, W2 at kD = 10 on Kathleen) the fixed steps:
in `cap` their builds are 3.0 and 4.6 ms against FMM3D's 2.7–5.0 ms calls: the settings 0.28 and 0.37 ms (1.4–2.1 ms
at CH9.1c, the pool of 10–20 threads now not built), the counts 0.8 and 1.2 ms, the operator 0.6 and 0.8 ms, the octree
and the evaluator 0.4–0.7 ms each. No step there is a table; the octree, counts, plan and evaluator stay, which a direct
sum alone would skip (the one-leaf path, left to CH4.7b2, an Also).

## 5. The large cases (`large`)

| machine | case | split | pool threads, cap on / off | build s on, off | evaluate s on, off | checksums |
| --- | --- | --- | --- | --- | --- | --- |
| Kathleen | W1, kD = 100 | 1x40 | 40 / 40 | 0.143, 0.151 | 0.108, 0.111 | same |
| | W1, kD = 100 | 4x10 | 10 / 10 | 0.094, 0.093 | 0.076, 0.077 | same |
| | W3, kD = 100 | 1x40 | 40 / 40 | 4.703, 4.757 | 3.719, 3.610 | same |
| | W3, kD = 100 | 4x10 | 10 / 10 | 1.431, 1.407 | 3.148, 3.107 | same |
| locust | W1, kD = 100 | 1x72 | 72 / 72 | 0.107, 0.107 | 0.043, 0.044 | same |
| | W1, kD = 100 | 4x18 | 18 / 18 | 0.069, 0.071 | 0.040, 0.041 | same |
| | W3, kD = 100 | 1x72 | 72 / 72 | 4.906, 4.954 | 2.714, 2.720 | same |
| | W3, kD = 100 | 4x18 | 18 / 18 | 1.321, 1.272 | 2.603, 2.602 | same |

The cap binds on none (one launch each, ε = 10⁻⁶; the times read for the threads alone). By construction it binds on no
case of N ≥ 10⁵ at CH4.5's splits: n ≥ 2·10⁵ / ranks and G ≤ 1024 leave at least the split's threads.

## 6. The V rule after the plan before the tables

- On Kathleen (x86's V costs) W3 at kD = 10, 10⁻⁸ keeps no V pair after the rule ("Near pairs": 3,096 offered, 3,096
  converted, 0 left; job 693344); on locust and the M6 (NEON's) 1,711 of 3,096 stay.
- The build of `main` put 40 ms under "plane-wave tables" there; the branch builds no waves' tables on the level, but
  40 ms remain: at 4 ranks in "replan" (the assigned `Global` locals' weights read the planned level work, which counts
  the level's waves), at 1 rank in the tables' split (the count of a level left out, CH8.5's). Instrumented by hand on
  Kathleen (job 693349, not kept): the second plan's step held 39.5 ms at 4 × 10, 15 µs at 1 × 10. The cost is
  `Quadrature::new`'s α counts, node by node, which the waves' count needs; the shift tables built from the quadrature
  cost little. On NEON W3 at 10⁻⁸ at 1 × 8 the branch and `main` build alike (10.9–11.8 ms, the waves' tables 7.5–8.0 ms;
  no level emptied, the debug assertion holding the planned degrees and M2L to the built ones).
- So the leave-out saves the shift tables, the waves' buffer and scratch on such a level, not its time; it keeps every
  output (tests below) and puts the final plan before the tables, which CH4.7b2's pricing needs. The quadrature is
  CH4.7b1's to price (and a level that runs no pair need not count its waves), an Also on its line.

## 7. Correctness

- `check_thread_cap` (`helmholtz_fmm`, a cube and the sphere): the cap at n, n/2, n/3, 1 and the default builds the
  rule's threads, every output the uncapped build's bit for bit, the one-rank FMM's on several ranks.
- `check_v_free_after_plan` (`helmholtz_near`, the sphere at 10⁻⁷ with the waves dear per box): a raised level emptied
  by the rule after the plan (1,916 → 0 V pairs) takes no waves' tables, the hook `m2l_tables_everywhere` builds them and
  gives the same bits, the errors within `NEAR_ERROR_BOUND` of the rule off's, 2 threads and the one-rank FMM bit for bit.
- `helmholtz_node`'s RCR case at 8 points per leaf (at 32 its second level with stored blocks had no V pair, so it held
  blocks only while V-free levels got them); `the_points_per_thread_by_class` pins G per class.
- Every launch of §2–§5 gives one checksum per case across thread counts, settings and `main`.

## 8. Deviations

- locust's first `threads` run (08:14) kept the cap on: the example `helmholtz_accuracy` built its rows from
  `base_case` and did not pass the new field until commit 30fbf700; its outputs are archived as `capped-invalid` and
  read nowhere. The first `ab` and `large` on locust ran at G = 512, read from that run (archived `ab-g512`,
  `large-g512`); both were rerun at 256.
- Kathleen's first `threads` job (693346) ran a stale `tetraleaf-exec` (rsync kept the older mtimes, the build failed on
  the harness); rerun as 693348 after touching the files.
- G's reading interpolates in log₂ t where the rule's count was not measured (the plan said "a time from stage threads").
- The `cap` stage was added after `ab` showed no gain on Kathleen, to read the cap apart from the leave-out and from
  `main`'s millisecond cells; it decides nothing the plan's reading decided, and feeds question 1.
- `main`'s harness prints the build to the millisecond, so `ab`'s base side reads coarser (W1's 1,350 % spread).

## Reproduction

```sh
# Kathleen, from the branch's tree (runs/ outside it):
tools/helmholtz/ch4-7a-runs.sh ../runs/ch4-7a/branch threads target/release/examples/helmholtz_accuracy
P2P=avx2 tools/helmholtz/ch4-7a-runs.sh ../runs/ch4-7a/branch-avx2 threads target/release/examples/helmholtz_accuracy
tools/helmholtz/ch4-7a-runs.sh ../runs/ch4-7a/ab ab ../detached-c34397fb/target/release/examples/helmholtz_accuracy \
    target/release/examples/helmholtz_accuracy
tools/helmholtz/ch4-7a-runs.sh ../runs/ch4-7a/cap cap target/release/examples/helmholtz_accuracy
tools/helmholtz/ch4-7a-runs.sh ../runs/ch4-7a/large large target/release/examples/helmholtz_accuracy
# locust, the same with GATE=1 and /data/ucahtbe/fmm/runs/ch4-7a/<stage>.
python3 tools/helmholtz/tasks/ch4-7a-tables.py threads|ab|cap|large|parts <dir>
```
