# Helmholtz CH4.7b2d1: the pool capped by the planned work

Task record `docs/helmholtz/tasks/CH4.7b2d1.md`; roadmap CH4.7b2d1 (CH4.7b2d split at its plan, 2026-12-17). Runs
`tools/helmholtz/ch4-7b2d1-runs.sh`, tables `tools/helmholtz/ch4-7b2d1-tables.py`; raw outputs in
`~/projects/fmm-archive/kathleen/ch4-7b2d1/` and `~/projects/fmm-archive/locust/ch4-7b2d1/`.

## Summary

1. **The rule** (`HelmholtzTuning::work_per_thread`, `WorkPerThread`): each rank's pool takes min(T, ⌈W / w⌉) threads,
   W the planned work of the largest rank in modelled seconds at one thread (the cost model per level and kind,
   `HelmholtzCosts`, over the plan's counts with the waves priced per box by the time rule's model, plus the M2L tables'
   modelled build, `TableBuildCosts`, on the levels with V pairs), agreed; w per machine class. The points cap's pool
   (CH4.7a) is built after step 2 as before and replaced after the operator's settings only where the work cap's count
   differs (§4). Every output bit for bit the uncapped build's (every launch's checksum, the tests).
2. **w per class** (§2, the plan's reading): **AVX-512 8 ms** (1.024 against 4 ms's 1.009, a tie within 2 % to the
   larger), **AVX2 8 ms** (1.060 against 2 ms's 1.044); 8 ms is the grid's edge. NEON: §5.
3. **Adoption** (§3, work cap ÷ points cap, fit and held-out cases, medians of three): **AVX-512 passes** (0.909 over
   13 cases; W3 at kD = 10, 10⁻⁸ 0.73, the task's named case; W3 at kD = 10, 10⁻³, 4 × 10 0.68–0.69; no case above 1.05
   net of its spread): x86's default is 8 ms (the scalar kernel takes it unmeasured). **AVX2 fails** (0.999; W1 at
   kD = 10, 2 × 20 1.24, one thread against the points cap's four): it keeps the points cap, 8 ms opt-in. NEON: §5.
4. **A pool built after the plan is slower at a rank's full count on two sockets** (§4): with the pool built only after
   the operator's settings, W1 and W3 at kD = 100 at 1 × 40 evaluated 1.20–1.28× slower at the same 40 threads; the
   threads start on the build's NUMA node (41 busy threads on 21 physical cores, 20 hyperthread pairs, spreading by about
   one core a second). The rule now keeps the early pool where the counts agree: the large cases 0.99–1.03 (§4).
5. **Against `main`** (§6, c824185c, AVX-512, the flagged runs): build plus one evaluation **0.932** (geometric mean);
   W3 at kD = 10, 10⁻⁸ 21.8 → 15.6 ms (**0.72**: 2 → 4 threads per rank, its evaluation 15.2 → 8.7 ms), W3 at kD = 10,
   10⁻³ 0.92 (8 → 13 threads); the one-leaf W1, W2 at kD = 10 1.02–1.03 (the planned work's 0.1 ms), the sphere 1.01.
   Every checksum `main`'s.

## 1. Method

- **Machines.** Kathleen: Xeon Gold 6248, 2 × 20 cores (hyperthreading on: 80 logical CPUs, NUMA nodes 0–19,40–59 and
  20–39,60–79), one node per job in `singlenode`, slow nodes excluded: jobs 693576 (`threads`, both classes) and 693578
  (`cap`, `large`) on node-c11a-026; 693579 (`large-ab`, the first pool placement) on node-c11a-011; 693580–693582 (the
  placement diagnostic); 693584 (`large-ab` and `cap` again, the final placement) and 693585 (`ab`, `smoke`) on
  node-c11a-013. AVX2 by `--p2p avx2` (`P2P=avx2`). locust: §5. Release builds, BLAS at 1 thread, the ranks bound per
  socket (Kathleen) or by slot (locust), `helmholtz_accuracy --settings defaults --levels`, 1,000 samples. A time is build
  plus one evaluation, the slowest rank's, the median of three launches; A B B A A B where two settings compare.
- **Cases.** Fit (CH4.7a's, the flagged runs of CH9.1c §3 on each machine): Kathleen W1 and W2 at kD = 10, 10⁻³ (2 × 20,
  4 × 10), W3 at kD = 10, 10⁻³ (1 × 40) and 10⁻⁸ (4 × 10), W4's sphere (10⁵, 4 × 10, 10⁻³). Held out: CH4.5 §3.4's six
  rows (W1 and W2 at kD = 30 and W3 at kD = 10, random and constant density, 10⁻³) at 4 × 10, and W1 at kD = 50 and W3
  at kD = 20 at 1 × 40, 10⁻⁶. Large: CH4.5's W1 and W3 at kD = 100, 10⁻⁶, 1 × 40 and 4 × 10.
- **Stages.** `threads`: both caps off (`--points-per-thread off --work-per-thread 1e-12`, which reports W and binds at no
  count) at 1, 2, 4, 8, 16 and T threads, three rounds. `cap`: `--work-per-thread 0.008` against `--work-per-thread off`
  (the points cap). `large` (one launch each) and `large-ab` (A B B A A B, added when `large` showed W3 at kD = 100,
  1 × 40 evaluating 1.28× slower at the same threads). `ab`: `main`'s binary against the branch's defaults. `smoke`.
- **The readings** (the plan's, stated before the runs): w per class from `threads` over the fit cases, for w in {0.25,
  0.5, 1, 2, 4, 8} ms the rule's count and its time (interpolated in log₂ t) over the best measured, the geometric mean,
  the smallest winning and a tie within 2 % going to the larger w; adoption per class from `cap` over fit and held-out
  cases: the geometric mean of work ÷ points at most 0.97, no case above 1.05 beyond its spread, and the large cases at
  the same threads (or within 1.03).

## 2. w per class (`threads`)

Build plus one evaluation in seconds at T and the best count; "w: t, ÷ best" the rule's count at that w and its time
over the case's best. W in modelled seconds at one thread (each class's own costs).

| case (class) | W s | t = T s | best t | 0.25 ms | 0.5 ms | 1 ms | 2 ms | 4 ms | 8 ms | |
| --- | ---: | ---: | ---: | --- | --- | --- | --- | --- | --- | --- |
| W1, kD = 10, 10⁻³, 2 × 20 (AVX-512) | 1.68e-3 | 0.0061 | 1 | 7, 1.15 | 4, 1.01 | 2, 1.01 | 1, 1.00 | 1, 1.00 | 1, 1.00 | fit |
| W2, kD = 10, 10⁻³, 4 × 10 (AVX-512) | 2.06e-3 | 0.0077 | 1 | 9, 1.35 | 5, 1.19 | 3, 1.08 | 2, 1.04 | 1, 1.00 | 1, 1.00 | fit |
| W3, kD = 10, 10⁻³, 1 × 40 (AVX-512) | 9.81e-2 | 0.0311 | 16 | 40, 1.05 | 40, 1.05 | 40, 1.05 | 40, 1.05 | 25, 1.02 | 13, 1.01 | fit |
| W3, kD = 10, 10⁻⁸, 4 × 10 (AVX-512) | 2.74e-2 | 0.0135 | 8 | 10, 1.03 | 10, 1.03 | 10, 1.03 | 10, 1.03 | 7, 1.02 | 4, 1.12 | fit |
| W4 sphere, 10⁻³, 4 × 10 (AVX-512) | 4.86e-1 | 0.1807 | 10 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | fit |
| W1, kD = 30, 10⁻³, 4 × 10, both densities (AVX-512) | 7.53e-2 | 0.0211–0.0213 | 10 | 10, 1.00 | … | … | … | 10, 1.00 | 10, 1.00 | held out |
| W2, kD = 30, 10⁻³, 4 × 10, both densities (AVX-512) | 1.59e-1 | 0.0701–0.0708 | 10 | 10, 1.00 | … | … | … | 10, 1.00 | 10, 1.00 | held out |
| W3, kD = 10, 10⁻³, 4 × 10, both densities (AVX-512) | 7.09e-2 | 0.0490–0.0491 | 10 | 10, 1.00 | … | … | … | 10, 1.00 | 9, 1.01–1.02 | held out |
| W1, kD = 50, 10⁻⁶, 1 × 40 (AVX-512) | 5.92e-1 | 0.0834 | 16 | 40, 1.06 | … | … | … | 40, 1.06 | 40, 1.06 | held out |
| W3, kD = 20, 10⁻⁶, 1 × 40 (AVX-512) | 1.18 | 0.1126 | 16 | 40, 1.01 | … | … | … | 40, 1.01 | 40, 1.01 | held out |
| W1, kD = 10, 10⁻³, 2 × 20 (AVX2) | 3.21e-3 | 0.0068 | 4 | 13, 1.39 | 7, 1.11 | 4, 1.00 | 2, 1.07 | 1, 1.23 | 1, 1.23 | fit |
| W2, kD = 10, 10⁻³, 4 × 10 (AVX2) | 4.03e-3 | 0.0092 | 2 | 10, 1.32 | 9, 1.30 | 5, 1.16 | 3, 1.06 | 2, 1.00 | 1, 1.05 | fit |
| W3, kD = 10, 10⁻³, 1 × 40 (AVX2) | 1.17e-1 | 0.0328 | 16 | 40, 1.10 | 40, 1.10 | 40, 1.10 | 40, 1.10 | 30, 1.07 | 15, 1.01 | fit |
| W3, kD = 10, 10⁻⁸, 4 × 10 (AVX2) | 4.81e-2 | 0.0164 | 10 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 7, 1.02 | fit |
| W4 sphere, 10⁻³, 4 × 10 (AVX2) | 6.81e-1 | 0.2028 | 10 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | 10, 1.00 | fit |

(The held-out rows at AVX2 read as AVX-512's: every count at T but W3 at kD = 10, 4 × 10, both densities, at 10 of 10.)

| class | 0.25 ms | 0.5 ms | 1 ms | 2 ms | 4 ms | 8 ms | chosen |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| AVX-512 | 1.106 | 1.053 | 1.032 | 1.022 | 1.009 | 1.024 | 8 ms |
| AVX2 | 1.150 | 1.096 | 1.048 | 1.044 | 1.056 | 1.060 | 8 ms |

On the same data the points cap (G 1024 on AVX-512) reads about 1.07 (W3 at 10⁻⁸ at 2 threads, 1.35). Every case's
checksum is the same at every thread count. The two crossing cases at 1 × 40 (W1 at kD = 50, W3 at kD = 20) planned
0.6–1.2 s, so the cap gave every thread at every w: the crossing the plan asked for lies instead in the 4 × 10 held-out
rows (W3 at kD = 10: 9 of 10 threads at 8 ms; W1 at kD = 30 at 10 by 0.4 %). The verified range: W from 1.7 ms to 1.2 s.
The model's W is per class (W1 at kD = 10: 1.7 ms AVX-512, 3.2 ms AVX2), so the same w means more threads per point on
AVX2.

## 3. Adoption (`cap`)

Work cap at 8 ms ÷ points cap, build plus one evaluation, median of three; AVX-512 from job 693584 (the final pool
placement), AVX2 from 693578 (the first placement, which differs only where a count stays at T: §4).

| case | AVX-512 | spread | threads | AVX2 | spread | threads |
| --- | ---: | --- | ---: | ---: | --- | ---: |
| W1, kD = 10, 10⁻³, 2 × 20 | 0.99 | 4 %, 0 % | 1 | **1.24** | 1 %, 4 % | 1 |
| W2, kD = 10, 10⁻³, 4 × 10 | 1.01 | 1 %, 2 % | 1 | 1.10 | 1 %, 1 % | 1 |
| W3, kD = 10, 10⁻³, 1 × 40 | 0.95 | 2 %, 5 % | 13 | 1.01 | 6 %, 1 % | 15 |
| W3, kD = 10, 10⁻⁸, 4 × 10 | **0.73** | 4 %, 4 % | 4 | 0.88 | 2 %, 6 % | 7 |
| W4 sphere, 10⁻³, 4 × 10 | 0.99 | 1 %, 2 % | 10 | 1.02 | 1 %, 1 % | 10 |
| W1, kD = 30, 10⁻³, 4 × 10, constant / random | 0.93 / 0.94 | ≤ 2 % | 10 | 1.02 / 0.98 | ≤ 3 % | 10 |
| W2, kD = 30, 10⁻³, 4 × 10, constant / random | 1.00 / 0.96 | ≤ 4 % | 10 | 1.02 / 1.03 | ≤ 4 % | 10 |
| W3, kD = 10, 10⁻³, 4 × 10, constant / random | **0.68 / 0.69** | ≤ 3 % | 9 | 0.83 / 0.83 | ≤ 4 % | 10 |
| W1, kD = 50, 10⁻⁶, 1 × 40 | 1.06 | 2 %, 15 % | 40 | 1.02 | 2 %, 6 % | 40 |
| W3, kD = 20, 10⁻⁶, 1 × 40 | 1.01 | 10 %, 1 % | 40 | 1.05 | 4 %, 8 % | 40 |
| geometric mean | **0.909** | | | 0.999 | | |
| the largest ratio less its spread | 0.989 | | | 1.201 | | |
| adoption | passes | | | fails | | |

The gains are the points cap's under-threaded trees: W3 at kD = 10 at 4 × 10 holds 4,032 points per rank (4 threads by
points, 9 by work; its build, Batched's matrices, 68 → 46 ms) and W3 at 10⁻⁸ every V pair converted to P2P (2 threads by
points, 4 by work; its evaluation 14.9 → 8.8 ms). AVX2's loss is W1 at kD = 10 (its W 3.2 ms at 8 ms per thread: one
thread, where the points cap at G = 512 gives four and its P2P runs 2.0 → 3.5 ms).

## 4. Where the pool is built

The first implementation built the pool only after the operator's settings (an early points-cap pool only where a step
before the plan ran on it). `large` (job 693578) and `large-ab` (job 693579, node-c11a-011) found, at the same threads and
checksums:

| case | evaluate s, points cap | evaluate s, work cap (pool after the plan) | ratio | evaluate s, work cap (final) |
| --- | ---: | ---: | ---: | ---: |
| W1, kD = 100, 10⁻⁶, 1 × 40 | 0.094 | 0.113 | 1.20 | 0.099 (0.098) |
| W3, kD = 100, 10⁻⁶, 1 × 40 | 3.652 | 4.669 | 1.28 | 3.507 (3.500) |
| W1, kD = 100, 10⁻⁶, 4 × 10 | 0.076 | 0.078 | 1.02 | 0.081 (0.081) |
| W3, kD = 100, 10⁻⁶, 4 × 10 | 3.131 | 3.114 | 1.00 | 3.021 (3.012) |

(The final column's points cap in brackets, job 693584.) Every kind was slower alike (P2P 4.53 → 5.39 ns per interaction,
the waves' M2L 1.30 → 1.88 s), at one rank across both sockets only. The diagnostic (jobs 693580–693582,
`ps -L` every 0.3 s, physical core = logical CPU mod 40): with the pool built after step 2 the 40 busy threads sat on 38–40
physical cores throughout; with the pool built after the plan they started on 21 physical cores (20 hyperthread pairs,
one NUMA node's 20 cores and one more) and spread by about one core a second, 27–29 cores after 10 s. Every thread's mask
was the whole node (0–79). The threads start where the build's memory is (Linux NUMA balancing is on, `numa_balancing` 1)
and the scheduler moves them slowly.

So the rule keeps CH4.7a's pool from step 2 and builds a new one only where the work cap's count differs; on the large
cases both caps give T, and `large-ab` reads 0.99–1.03 (geometric mean 1.006, every count 40 or 10). Where a small tree's
count changes, the new pool is late too; at the counts involved (4–15 threads) one node holds them without pairing, and
`cap` shows no loss there. The finding bears on any pool built late (a note in `tetraleaf-exec/CLAUDE.md`).

## 5. NEON (locust)

Pending: the `threads` and `cap` stages on locust (1 × 72, 4 × 18; `GATE=1`), after the mac lane's CHA.6b runs (its
"done" expected about 00:30 UTC). Until they read, NEON keeps the points cap (`MachineConstants::work_per_thread` `None`).

## 6. Against `main` (`ab`)

`main` c824185c (base) against the branch's defaults (after), AVX-512, job 693585, median of three.

| case | base build s | after build s | base evaluate s | after evaluate s | after ÷ base | spread base, after | threads after (base) |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| W1, kD = 10, 10⁻³, 2 × 20 | 0.0030 | 0.0031 | 0.0019 | 0.0020 | 1.03 | 1 %, 0 % | 1 (1) |
| W2, kD = 10, 10⁻³, 4 × 10 | 0.0044 | 0.0045 | 0.0023 | 0.0023 | 1.02 | 1 %, 0 % | 1 (1) |
| W3, kD = 10, 10⁻³, 1 × 40 | 0.0279 | 0.0256 | 0.0048 | 0.0045 | 0.92 | 1 %, 1 % | 13 (8) |
| W3, kD = 10, 10⁻⁸, 4 × 10 | 0.0066 | 0.0069 | 0.0152 | 0.0087 | **0.72** | 4 %, 1 % | 4 (2) |
| W4 sphere, 10⁻³, 4 × 10 | 0.1410 | 0.1410 | 0.0370 | 0.0383 | 1.01 | 1 %, 4 % | 10 (10) |

Geometric mean 0.932. Every checksum `main`'s. The "pool" part on the one-leaf trees is the planned work's 0.1 ms (the cost
model over the plan's counts, the planned tables), where the count stays at one thread. Against FMM3D's calls (CH9.1c §3,
indicative): W3 at kD = 10, 10⁻⁸ 15.6 ms against 20.9 ms (0.75; 2.85 at CH4.7a, which the CH4.7b1a quadrature fix and this
cap bring below), W3 at 10⁻³ 30.0 ms against 11.5 ms (Batched's matrices, CH4.7b2a/b), the one-leaf trees 5.1 and 6.8 ms
against 2.7 and 5.0 ms (CH4.7b2d2).

## 7. The calibrations made under the points cap

- CH4.7a's G: kept, now the pool of step 2 and the cap of AVX2 and NEON; not refitted.
- CH4.7b1b's FMM-build check of `TableBuildCosts` (x86's diagonal and waves parts 1.3–1.7× their one-thread time at the
  threads they ran on) and the load factor CH4.7b2a fits on those builds: those runs are CH4.5's large cases and W1, W3
  at kD = 100 at the best split, where the work cap gives the same T (§4); the factor still binds.
- CH4.7b1c's scores per level: its cases (W2 at kD = 100–500, CH4.6a2's) are large; the cap gives T there. Not re-opened.
- The cost model per level and kind (`HelmholtzCosts`) reads no thread count; the cut's weights unchanged.

## 8. Deviations

- The pool's placement changed after the data (§4): the plan built the pool after step 6 under a work cap; `large`
  showed the late pool's cost, the diagnostic its cause, and the rule now keeps step 2's pool where the counts agree. The
  `cap` and `large-ab` stages were rerun on AVX-512 with it (job 693584); AVX2's `cap` is the first placement's (its counts
  below T agree between the two; its adoption failed either way on W1, which runs one thread in both).
- `large-ab` was added (one launch per setting could not tell noise from the 1.28×).
- The two 1 × T held-out cases did not cross T (§2); the 4 × 10 held-out rows did.
- The tables script keyed the outputs by case alone at first, so AVX-512 and AVX2 merged; fixed before any reading.

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
R=../../runs/ch4-7b2d1 B=target/release/examples/helmholtz_accuracy                   # Kathleen, from the branch's tree
tools/helmholtz/ch4-7b2d1-runs.sh $R/avx512 threads $B
P2P=avx2 tools/helmholtz/ch4-7b2d1-runs.sh $R/avx2 threads $B
W_SECONDS=0.008 tools/helmholtz/ch4-7b2d1-runs.sh $R/avx512-2 cap $B                  # and large, large-ab; P2P=avx2
tools/helmholtz/ch4-7b2d1-runs.sh $R/avx512-2 ab ../detached-c824185c/$B $B
GATE=1 tools/helmholtz/ch4-7b2d1-runs.sh <locust out> threads|cap $B                    # locust
python3 tools/helmholtz/ch4-7b2d1-tables.py threads|cap|ab|large|parts <dirs>
```
