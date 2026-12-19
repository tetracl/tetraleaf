# Helmholtz CH4.0m: Auto's Batched term on 64-box levels

Record `docs/helmholtz/tasks/CH4.0m.md`. **Kathleen** jobs 693990 (node-c11a-047; build, matrix, defaults, kinds, one) and
694000 (node-c11a-030; yukawa, ranks), `singlenode`, Xeon Gold 6248, AVX-512, 2026-12-19. A = `main` 8b600320 (the branch
point), B = the branch at fb6e61eb (the rule; later commits change tests, scripts and documents only). Release builds, rustc
1.99.0, every BLAS thread variable at 1, one setting per launch, three launches a setting in the order A B R C C R B A A B R C
(R and C: B's `--m2l rotation` and `--m2l batched`), one rank × 40 threads unless named; `defaults` one launch a side. Raw
outputs `~/projects/fmm-archive/kathleen/runs/ch4-0m/`. Reproduce: `tools/helmholtz/tasks/ch4-0m-runs.sh <A> <B> <out> build
matrix defaults kinds yukawa one ranks`, tables `tools/helmholtz/tasks/ch4-0m-tables.py <stage> <out>`. No timed run on the M6.

## Summary

- **The rule** (`AUTO_BATCHED_MIN_TARGETS` = 65, `LevelShape::batched_term`): Auto's term gives Batched only to a level of
  more than one block of 64 boxes whose m̂ reaches m*(p); a level of one block (level 2 of a full tree) runs Rotation on every
  machine class and kind of k. A function of the level's box count (global tree) and the class's m* alone (constraint 9).
- **Why not m*:** group F's misses are the level call's parallelism, not the pair's price. A 64-box level is one block; at
  40 threads the call narrows it to 8 blocks of 8, which re-read each offset's table per narrow block, so Batched's level
  scales far less than Rotation's (W3 kD = 10, level 2, p = 7: Batched 3.0 ms at 1 thread and 1.2 ms at 40, 2.5×; Rotation
  8.6 ms and 0.5 ms, 17×). No refit of m*(p) separates a 64-box level (m̂ ≈ 8–10) from the 512-box levels of the same p where Batched wins.
- **Acceptance (1 × 40):** W1 kD = 30 and W3 kD = 10 at 10⁻³ run at **0.984** and **0.943** of the per-level best (`main`
  2.141 and 1.286; group F 2.121 and 1.270): 0.460× and 0.733× `main`'s evaluation.
- **Unchanged elsewhere:** on CH6.2h's matrix under the harness's settings, every case whose levels kept their M2L has
  `main`'s checksum (bit for bit); the six cases that moved (level 2 of 64 boxes, Batched → Rotation, nothing else) keep φ and
  ∇φ to the printed three digits. **Under the library's defaults no level moves on any case of the matrix and every checksum
  is `main`'s** (the defaults' waves and diagonal form already take level 2 there).
- **The wider scope:** complex k (W1 kD = 30 + 3i, two planes): no level moves. Yukawa (W3, N = 4032, κD = 10): level 2 moves
  at 10⁻³, the evaluation 1.023× `main`'s, at the per-level best; 10⁻⁶ bit for bit.
- **The cost:** at **1 × 1** W3 kD = 10 runs 1.30× `main` (17.8 → 23.2 ms; its one full block of 64 beats Rotation at one
  thread), W1 kD = 30 1.01×. At **40 ranks × 1 thread** (Kathleen's split of record, CH8.7) the rule wins as at 1 × 40: 0.53×
  and 0.84× `main`, both at the per-level best. The term reads no thread count (§5.3), so a single-core run of the harness's
  settings pays on a one-block level; the library's defaults did not give these levels Batched.

## 1. CH6.2h's matrix at 1 × 40 (the acceptance)

Medians of three launches. "levels moved": level:boxes:p and A's → B's M2L. Per-level best: B's Rotation evaluation with each
level's M2L the smaller of Rotation's and Batched's (group F's measure). Checksums of A and B (every launch of a side the same).
Errors: relative ℓ2 at the samples against the direct sum (`helmholtz_accuracy`'s φ and ∇φ).

| case | kD | ε | levels moved (level:boxes:p A→B) | A s | B s | per-level best s | B ÷ best | A ÷ best | B ÷ A | checksums | φ A | φ B | ∇φ A | ∇φ B |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| w1 | 10 | 1e-3 | – | 0.0020 | 0.0019 | 0.0018 | 1.056 | 1.111 | 0.950 | equal | 1.44e-15 | 1.44e-15 | 1.74e-15 | 1.74e-15 |
| w1 | 10 | 1e-6 | – | 0.0016 | 0.0017 | 0.0016 | 1.062 | 1.000 | 1.062 | equal | 1.44e-15 | 1.44e-15 | 1.74e-15 | 1.74e-15 |
| w1 | 30 | 1e-3 | 2:64:12 batched-fused→rotation | 0.0137 | 0.0063 | 0.0064 | **0.984** | 2.141 | 0.460 | differ | 1.30e-5 | 1.30e-5 | 2.26e-5 | 2.26e-5 |
| w1 | 30 | 1e-6 | – | 0.0093 | 0.0082 | 0.0085 | 0.965 | 1.094 | 0.882 | equal | 4.94e-8 | 4.94e-8 | 1.07e-7 | 1.07e-7 |
| w1 | 100 | 1e-3 | – | 0.1253 | 0.1179 | 0.1169 | 1.009 | 1.072 | 0.941 | equal | 5.41e-5 | 5.41e-5 | 9.02e-5 | 9.02e-5 |
| w1 | 100 | 1e-6 | – | 0.2091 | 0.1931 | 0.1917 | 1.007 | 1.091 | 0.923 | equal | 8.53e-8 | 8.53e-8 | 2.42e-7 | 2.42e-7 |
| w3 | 10 | 1e-3 | 2:64:7 batched-fused→rotation | 0.0045 | 0.0033 | 0.0035 | **0.943** | 1.286 | 0.733 | differ | 3.88e-5 | 3.88e-5 | 6.58e-5 | 6.58e-5 |
| w3 | 10 | 1e-6 | – | 0.0067 | 0.0061 | 0.0060 | 1.017 | 1.117 | 0.910 | equal | 4.05e-8 | 4.05e-8 | 1.24e-7 | 1.24e-7 |
| w3 | 30 | 1e-3 | 2:64:12 batched-fused→rotation | 0.0904 | 0.0828 | 0.0835 | 0.991 | 1.082 | 0.916 | differ | 4.07e-5 | 4.07e-5 | 8.97e-5 | 8.97e-5 |
| w3 | 30 | 1e-6 | – | 0.1376 | 0.1294 | 0.1284 | 1.008 | 1.072 | 0.940 | equal | 9.39e-8 | 9.39e-8 | 2.77e-7 | 2.77e-7 |
| w4-clusters | 1 | 1e-3 | – | 0.1431 | 0.1441 | 0.1401 | 1.029 | 1.021 | 1.007 | equal | 4.64e-5 | 4.64e-5 | – | – |
| w4-clusters | 1 | 1e-6 | – | 0.4903 | 0.4573 | 0.4414 | 1.036 | 1.111 | 0.933 | equal | 7.58e-8 | 7.58e-8 | – | – |
| w4-clusters | 100 | 1e-3 | – | 0.1480 | 0.1499 | 0.1455 | 1.031 | 1.018 | 1.013 | equal | 4.92e-5 | 4.92e-5 | – | – |
| w4-clusters | 100 | 1e-6 | – | 0.4865 | 0.4574 | 0.4583 | 0.998 | 1.062 | 0.940 | equal | 7.40e-8 | 7.40e-8 | – | – |
| w4-cube | 1 | 1e-3 | 2:64:7 batched-fused→rotation | 0.0626 | 0.0614 | 0.0621 | 0.988 | 1.007 | 0.981 | differ | 3.57e-5 | 3.57e-5 | 5.06e-5 | 5.06e-5 |
| w4-cube | 1 | 1e-6 | – | 0.1090 | 0.0987 | 0.0981 | 1.006 | 1.111 | 0.906 | equal | 5.62e-8 | 5.62e-8 | – | – |
| w4-cube | 100 | 1e-3 | – | 0.1351 | 0.1182 | 0.1213 | 0.974 | 1.114 | 0.875 | equal | 7.70e-5 | 7.70e-5 | – | – |
| w4-cube | 100 | 1e-6 | – | 0.2269 | 0.1950 | 0.1940 | 1.005 | 1.170 | 0.859 | equal | 3.29e-8 | 3.29e-8 | – | – |
| w4-plummer | 1 | 1e-3 | 2:64:7 batched-fused→rotation | 0.2078 | 0.2060 | 0.2063 | 0.999 | 1.007 | 0.991 | differ | 6.20e-5 | 6.20e-5 | 7.75e-5 | 7.75e-5 |
| w4-plummer | 1 | 1e-6 | – | 0.6891 | 0.6499 | 0.6486 | 1.002 | 1.062 | 0.943 | equal | 1.07e-7 | 1.07e-7 | – | – |
| w4-plummer | 100 | 1e-3 | – | 0.2704 | 0.2515 | 0.2579 | 0.975 | 1.048 | 0.930 | equal | 8.58e-5 | 8.58e-5 | – | – |
| w4-plummer | 100 | 1e-6 | – | 0.7764 | 0.7047 | 0.7231 | 0.975 | 1.074 | 0.908 | equal | 1.51e-7 | 1.51e-7 | – | – |
| w4-sphere | 1 | 1e-3 | 2:64:7 batched-fused→rotation | 0.0529 | 0.0513 | 0.0503 | 1.019 | 1.051 | 0.970 | differ | 2.06e-5 | 2.06e-5 | 4.28e-7 | 4.28e-7 |
| w4-sphere | 1 | 1e-6 | – | 0.1348 | 0.1226 | 0.1230 | 0.997 | 1.096 | 0.909 | equal | 3.79e-8 | 3.79e-8 | – | – |
| w4-sphere | 100 | 1e-3 | – | 0.1055 | 0.1010 | 0.0996 | 1.014 | 1.059 | 0.957 | equal | 3.31e-5 | 3.31e-5 | – | – |
| w4-sphere | 100 | 1e-6 | – | 0.1751 | 0.1571 | 0.1599 | 0.983 | 1.095 | 0.897 | equal | 5.76e-8 | 5.76e-8 | – | – |

(∇φ "–": the bit-identical cases, equal by their checksums; the table script prints them, left out here for width.)

Where nothing moved, A's and B's outputs are the same bits, yet B's evaluation reads 0.86–1.06× A's (median about 0.93): two
binaries' code placement and the run order, not the rule (`main`'s code paths for those levels are B's; the per-level best is
B's runs, so "A ÷ best" carries the same offset). Every B ÷ best is within 1.062.

## 2. The library's defaults (`--settings defaults`, 1 × 40, one launch a side)

No level's M2L differs between A and B on any of the 26 cases, and every checksum is equal: under the defaults (the diagonal
form, the waves, pruning, the near rules) Auto's term gave no 64-box level Batched on CH6.2h's matrix. φ and ∇φ are therefore
`main`'s (W1 kD = 30 at 10⁻³: 1.30e-5, 2.26e-5; W3 kD = 10: 3.88e-5, 6.58e-5; the full table from `ch4-0m-tables.py
defaults`). B ÷ A of the evaluation 0.85–1.25 from one launch a side (reported only).

## 3. Complex k and Yukawa (1 × 40)

| case | kD | ε | levels moved | A s | B s | per-level best s | B ÷ best | B ÷ A | checksums | φ A | φ B | ∇φ A | ∇φ B |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| W1 | 30 + 3i | 1e-3 | – | 0.0084 | 0.0080 | 0.0080 | 1.000 | 0.952 | equal | 1.11e-6 | 1.11e-6 | – | – |
| W1 | 30 + 3i | 1e-6 | – | 0.0126 | 0.0117 | 0.0114 | 1.026 | 0.929 | equal | 6.04e-9 | 6.04e-9 | – | – |
| W3 (N = 4032) | 0 + 10i | 1e-3 | 2:64:8 batched-fused→rotation | 0.0044 | 0.0045 | 0.0044 | 1.023 | 1.023 | differ | 1.73e-5 | 1.73e-5 | 1.20e-5 | 1.20e-5 |
| W3 (N = 4032) | 0 + 10i | 1e-6 | – | 0.0099 | 0.0092 | 0.0092 | 1.000 | 0.929 | equal | 9.23e-9 | 9.23e-9 | – | – |

Complex k's level 2 ran Rotation on `main` too (two planes, p = 14 and 20: AVX-512's two-plane m*(14) = 15.9 lies above
m̂ ≈ 7.9, and p = 20 above the crossover). Yukawa's level 2 moves
at 10⁻³ with the evaluation at the per-level best; Yukawa's waves choice now judges the waves against Rotation there and keeps
its decision (no other level moved).

## 4. What the rule costs: one thread, and 40 ranks × 1 thread

| split | case | levels moved | A s | B s | per-level best s | B ÷ best | B ÷ A | φ A = B | ∇φ A = B |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| 1 × 1 | W1 kD 30, 1e-3 | 2:64:12 | 0.0649 | 0.0657 | 0.0656 | 1.002 | 1.012 | 1.30e-5 | 2.26e-5 |
| 1 × 1 | W3 kD 10, 1e-3 | 2:64:7 | 0.0178 | 0.0232 | 0.0181 | 1.281 | **1.303** | 3.88e-5 | 6.58e-5 |
| 40 × 1 | W1 kD 30, 1e-3 | 2:64:12 | 0.0102 | 0.0054 | 0.0054 | 1.000 | **0.529** | 1.30e-5 | 2.26e-5 |
| 40 × 1 | W3 kD 10, 1e-3 | 2:64:7 | 0.0025 | 0.0021 | 0.0021 | 1.000 | **0.840** | 3.88e-5 | 6.58e-5 |

40 × 1: `mpirun --map-by ppr:20:socket:PE=1 --bind-to core -n 40`, the slowest rank's time. Level 2's M2L of W3 kD = 10
(p = 7): Batched 3.0 ms and Rotation 8.6 ms at one thread; 1.2 ms and 0.5 ms at 40. At one thread the level's single block of
64 reads each offset's table once for m̂ ≈ 8–10 columns, where Batched wins at p = 7 and ties at p = 12; spread over threads
or ranks it loses. Since the choice reads neither (proposal §5.3, constraint 9), the rule takes the many-core side: a
single-core run of the harness's settings pays up to 1.30× on a small tree; the defaults did not reach these levels (§2). A
level call that split a one-block level by offsets, with a fixed-order sum, could serve both; it would be a new level call, not
a choice, and is not proposed (no measured case beyond this small-tree, single-core one asks for it).

## 5. Correctness

The term's oracles (`check_batched_term` in `helmholtz_m2l`, the Yukawa checks in `helmholtz_yukawa`, `tests/helmholtz/dense.rs`)
spell the rule out; `a_level_of_one_block_runs_rotation` holds 64 and 65 boxes; `helmholtz_node`'s "library's Auto" case now runs
the cube at 8 points per leaf so that its Batched level is level 3 (512 boxes). The checks run are listed in the PR.
