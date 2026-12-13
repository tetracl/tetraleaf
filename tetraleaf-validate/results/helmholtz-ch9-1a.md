# Helmholtz CH9.1a1: the matrix, the harness and the dry run

Helmholtz task CH9.1a1 ([docs/helmholtz/tasks/CH9.1a1.md](../../docs/helmholtz/tasks/CH9.1a1.md)); the roadmap's CH9.1a (split
into CH9.1a1 and CH9.1a2 on 2026-12-13) of CH9.1, the final comparison with FMM3D; the plan to H9.G, decisions 3, 9, 11
and 12. Nothing here compares a time of ours with FMM3D's: the dry run's seconds budget the matrix only.

Measured on 2026-12-13 from branch `tbetcke/h-ch9-1a1` (the harness at afed9c5b on Kathleen, e8948f09 on locust; the
tables at this PR's head):

| machine | where, how | stages | launches |
| --- | --- | --- | ---: |
| Kathleen, job 691281, node-c11a-067 (2 × 20 Cascade Lake, `singlenode`), 09:30–10:10 | ours at 2 × 20 (`ppr:1:socket:PE=20`), 1 × 1; FMM3D on 40 OpenMP threads, one | `dry`, tier 1 | 235, none failed |
| Kathleen, job 691282, node-c11a-066, 10:04–12:39 (cancelled in its last tier) | the same | `dry`, tiers 2–6 | 234, 4 failed (FMM3D, §2) |
| locust (72 Grace cores, shared), 10:28–12:38 locust time, `GATE=1` | ours at 2 × 36, 1 × 1; FMM3D on 72 threads, one | `dry`, tiers 1–6 | 484, 14 failed (§2) |

Every launch is `tools/helmholtz/ch9-1-runs.sh <out> dry` with `TIER` naming the tiers, `IMPORT` CH4.5's run directory on
Kathleen (`logs/ch4-5`), `TIMEOUT=3600`; release builds, rustc 1.99.0, BLAS threads 1, `helmholtz_fmm3d compare
--settings defaults` (`Case::defaults`, every builder setting the library's; the header names the φ step, the product
on every row but `rustfft`'s), FMM3D v2.1.0 (`default` and `fastker`, built 2026-11-07 on Kathleen, 2026-11-23 on
locust; `timed` and `fastker-timed` for `levels`). Tables: `tools/helmholtz/ch9-1-tables.py matrix K=<t1>,<t2> L=<dir>
--grid-elsewhere L` (and `--budget 28`, `--no-held`, `--splits 2`), `seconds`, `dry`. Raw outputs:
`fmm-archive/{kathleen,locust}/runs/ch9-1a/` beside the repository (never in it).

## Summary

1. **The harness.** `tools/helmholtz/ch9-1-matrix.txt` holds CH9.1's 99 rows in six tiers (tier 1 CH9.1's core: W1–W4
   over D1's range under the defaults, both FMM3D builds, matched accuracy; tier 2 its other kinds; tiers 3–5 the H4,
   H2 and H5 gates' "Also" rows; tier 6 beyond the budget unless it fits), each with its runs, machines and builds.
   `ch9-1-runs.sh` runs a tier per launch (`tier`: problems, grid, ours, eps, time, t1, cross, levels, boxes), keeps
   what does not depend on our code in a store outside the tree (problem files, FMM3D's grid and its 10⁻¹² references
   per problem, k and build; the sampled direct sums, `--oracle-cache`), and every table of ours names the settings
   (`Case::defaults`) and the φ step. 19 of its rows need a feature of CH9.1a2 (8 vectors, potentials only, ours per
   node, the volume grid, Laplace's constant density) and are in the matrix at an estimated time.
2. **The dry run passes on both machines.** Every launch of ours exited 0 and every output parses (132 on each machine:
   a row of ours, the settings line with `Case::defaults` and the φ step, the oracle's line). The 18 failed launches are
   FMM3D's, and each is a property of the row, not of the harness (§2): `fastker` stops inside `hfmm3d` on W2 at
   kD = 750 at 3·10⁻³ and 10⁻³ and runs out of Kathleen's 188 GB at kD = 1000; `default` runs out of memory on W1 at
   kD = 700 at 3·10⁻³ and 10⁻³ on locust (as CH4.5's at kD = 1000); locust's driver predates CH9.0b2's dipoles (12
   launches), to be relinked before CH7.6.
3. **The matrix does not fit 12 hours per machine; the campaign takes two (§6).** With CH4.5's grid imported on Kathleen and locust's matches taken
   from Kathleen's grid (questions 1 and 2), tiers 1–5 take 27.6 h on Kathleen and 23.9 h on locust (the margin 1.25
   in). Tier 1 alone is 8.6 h and 10.0 h. Under decision 9's 12 hours the cut keeps tier 1 and most of tier 2 (54 rows
   on Kathleen, 51 on locust) and leaves tier 2's rustfft, vector and potential rows, W3's Yukawa, and every "Also"
   row of tiers 3–5 not run (§3). At 28 hours tiers 1–5 fit on both (94 and 96 rows; question 3). The user chose two hours per machine with a lighter
   protocol (§6): 20 rows on Kathleen (1.75 h), 16 on locust (1.64 h); the rest is CH9.1d.
4. **What the time is.** FMM3D's timed calls at the matched eps (two builds, launches A and B) and the crosscheck's
   FMM3D calls dominate: ours at two splits in place of four saves 0.7 h of Kathleen's tier 1 (`--splits 2`). The
   accuracy findings of the gates (M16, M18, M21, M22, M26, M33) run `cross` alone (question 4): the timed protocol on
   them would add about 7 h per machine.
5. **Reuse.** CH4.5's grid outputs of 22 tier-1 and B11 problems were imported on Kathleen (their problem files equal
   CH4.5's byte for byte; the same FMM3D build, built before CH4.5's runs), 1.6 h of tier 1 and 5.0 h of tiers 1–5
   (`--no-held`). The oracle's cache computed each sampled direct sum once per problem and k and read it in every later
   launch (W1 at kD = 500: 3.7 s computed on 40 cores, then read).
6. **A store bug, found by the dry run and fixed before any campaign.** FMM3D's problem file holds no k, and the store
   first keyed FMM3D's outputs by the problem's MD5 alone: rows of one problem at several k (W4 at kD = 1, 10, 100;
   W1 at kD = 100 and 100 + 1i, 100 + 10i; Yukawa at a fixed N) shared them, and an import by MD5 gave the complex-k
   rows CH4.5's real-k grid. The store's path now names k and the import needs the problem's name too (e8948f09). The
   dry run's seconds stand (a held point was measured apart, `dry/`); the tables count a grid as held only where the
   row's own import brought it, and take a reference held this way from its problem's sibling row (§1).

## 1. How the matrix is read

As the plan fixed before the runs ("How the pass is read"): a row's time is the modelled sum of its launches from the
dry run's seconds on that machine (`ch9-1-tables.py`'s launch model, its docstring), times 1.25; tiers fill in order,
rows in the file's order, a row in while the running total stays within the budget, the next row tried after one that
does not fit. Seconds at an ε the dry run did not run are interpolated in log ε between its first and last ε.

Deviations, each named in the matrix's notes:
- **Rows the stopped runs did not reach** (the M18 rows and tier 6 on both machines, B16's W2 box study on Kathleen;
  stopped at 12:38 to shorten the task, the user asking "can it be shortened further?") and **rows that failed on one
  machine** (locust's dipole rows) take an analogue (`ANALOGUES`): the other machine's seconds times a measured
  analogue's ratio between the machines, else the analogue's seconds scaled by N and by the rows' ε count. All of them
  are beyond the 12-hour cut either way.
- **The store's mix-up** (summary 6): a grid held from a row of the same problem at another k counts as none (that row's
  two dry-run points were measured apart and add nothing); a reference held so takes the seconds of its problem's
  sibling row (W4 at kD = 10 and 100 from kD = 1; B11's W1 at kD = 100 constant from complex k's).
- **locust's floor**: its gated launches do not finish in under 5 s (the gate polls every 5 s), so its smallest cases
  are overstated; within the margin, and the conservative way.
- **One overlap.** The first locust start (09:30) ran 15 minutes beside the Kathleen lane's D9 timing before it was
  stopped completely (the first stop missed it: `setsid` had forked); that lane reran its D9 from scratch, and this
  dry run started again at 10:28 when locust was free. Its seconds come from the second start only.

## 2. The dry run's failures

| machine | row | launches | cause |
| --- | --- | --- | --- |
| Kathleen | M21, W2 constant at kD = 750 | `fastker` at 3·10⁻³ (grid), 10⁻³ (full output) | `STOP 1` inside `hfmm3d`, after the problem is read (10 GB peak); 10⁻⁹ runs (201 s, 93 GB) and the 10⁻¹² reference (267 s, 110 GB) |
| Kathleen | M21, W2 constant at kD = 1000 | `fastker` at 3·10⁻³, 10⁻³ | exit 137, the node's 188 GB |
| locust | M16, W1 constant at kD = 700 | `default` at 3·10⁻³, 10⁻³ | exit 137 (455 GB available): `default`'s low-eps memory at high frequency, as CH4.5's at kD = 1000 |
| locust | the dipole rows (W1, W3 at kD = 100; charges and dipoles) | all 12 FMM3D launches | the driver (2026-11-23) predates CH9.0b2's dipole file: relink (`tools/fmm3d/build.sh driver`) before CH7.6 |

M21 asks for our worst box in §9.1's measure against FMM3D at 10⁻¹² (B24), so the reference is what it needs; on
Kathleen kD = 750 runs, kD = 1000 runs on locust alone. The matrix's machines column names `fastker` alone on W2 above
kD = 500 and W1 at 1000; M16 at kD = 700 takes `fastker` alone on locust too.

## 3. The tiers per machine

Hours per tier, every row (the margin in), and the cut. Recommended reading (questions 1, 2, 4): CH4.5's grid imported
on Kathleen, locust's matches from Kathleen's grid, the accuracy rows `cross` alone, ours at four splits.

At 12 hours:

- K, hours per tier (every row, the margin in): tier 1 8.56, tier 2 9.26, tier 3 6.55, tier 4 0.80, tier 5 2.39, tier 6 18.98
- L, hours per tier (every row, the margin in): tier 1 9.98, tier 2 6.32, tier 3 5.26, tier 4 0.77, tier 5 1.55, tier 6 21.34
- K: 54 rows in, 12.00 h; not run: ckc-w1-500, yk-w3-10, yk-w3-100, dp-w3-100, cd-w1-100, fft-w1-500, fft-w3-100, v8-w1-100, v8-w1-500, v8-w3-100, pot-w1-500, pot-w3-100, b11-w1-100, b11-w2-10, b11-w2-30, b11-w2-100, b11-w3-10, b11-w3-30, b11-pw-500, m16-350, m16-700, m22-100, m22-500, m21-750, m21-1000, b16-w1-500, b16-w2-500, b14-cube, b14-sphere, b15-const, m26-re-30, m26-re-100, m26-yk-10, m26-yk-100, m33-5, m33-10, m18-30, m18-40, m18-250, t1-w1-500, t1-w2-100, t1-w3-100, t1-w3u-500, w1-1000, pw-1000; no time: none
- L: 51 rows in, 11.99 h; not run: yk-w3-1, yk-w3-10, yk-w3-100, dp-w1-100, dp-w3-100, cd-w1-100, fft-w1-500, fft-w3-100, v8-w1-100, v8-w1-500, v8-w3-100, pot-w1-100, pot-w1-500, pot-w3-100, b11-w1-10, b11-w1-30, b11-w1-100, b11-w2-10, b11-w2-30, b11-w2-100, b11-w3-10, b11-w3-30, b11-pw-500, m16-700, m22-100, m22-500, m21-750, m21-1000, b16-w1-500, b16-w2-500, b14-cube, b14-sphere, b15-const, m26-re-30, m26-re-100, m26-yk-10, m26-yk-100, m33-5, m33-10, m18-30, m18-40, m18-250, t1-w1-500, t1-w2-100, t1-w3-100, t1-w3u-500, w1-1000, pw-1000; no time: none

At 28 hours (question 3):

- K, hours per tier (every row, the margin in): tier 1 8.56, tier 2 9.26, tier 3 6.55, tier 4 0.80, tier 5 2.39, tier 6 18.98
- L, hours per tier (every row, the margin in): tier 1 9.98, tier 2 6.32, tier 3 5.26, tier 4 0.77, tier 5 1.55, tier 6 21.34
- K: 94 rows in, 27.85 h; not run: t1-w1-500, t1-w3-100, t1-w3u-500, w1-1000, pw-1000; no time: none
- L: 96 rows in, 27.98 h; not run: t1-w1-500, t1-w3-100, pw-1000; no time: none

Without the import (Kathleen's grid run again; question 1's alternative):

- K, hours per tier (every row, the margin in): tier 1 10.16, tier 2 11.01, tier 3 6.91, tier 4 1.09, tier 5 3.43, tier 6 21.32
- L, hours per tier (every row, the margin in): tier 1 9.98, tier 2 6.09, tier 3 5.26, tier 4 0.77, tier 5 1.55, tier 6 21.34
- K: 47 rows in, 12.00 h; not run: ck-w1-500, ck-w3-10, ckc-w1-500, yk-w1-10, yk-w1-100, yk-w3-10, yk-w3-100, dp-w1-100, dp-w3-100, cd-w1-100, fft-w1-500, fft-w3-100, v8-w1-100, v8-w1-500, v8-w3-100, pot-w1-100, pot-w1-500, pot-w3-100, b11-w1-30, b11-w1-100, b11-w2-10, b11-w2-30, b11-w2-100, b11-w3-10, b11-w3-30, b11-pw-500, m16-350, m16-700, m22-100, m22-500, m21-750, m21-1000, b16-w1-500, b16-w2-500, b14-cube, b14-sphere, b15-const, m26-re-30, m26-re-100, m26-yk-10, m26-yk-100, m33-5, m33-10, m18-30, m18-40, m18-250, t1-w1-500, t1-w2-100, t1-w3-100, t1-w3u-500, w1-1000, pw-1000; no time: none
- L: 51 rows in, 11.99 h; not run: yk-w3-1, yk-w3-10, yk-w3-100, dp-w1-100, dp-w3-100, cd-w1-100, fft-w1-500, fft-w3-100, v8-w1-100, v8-w1-500, v8-w3-100, pot-w1-100, pot-w1-500, pot-w3-100, b11-w1-10, b11-w1-30, b11-w1-100, b11-w2-10, b11-w2-30, b11-w2-100, b11-w3-10, b11-w3-30, b11-pw-500, m16-700, m22-100, m22-500, m21-750, m21-1000, b16-w1-500, b16-w2-500, b14-cube, b14-sphere, b15-const, m26-re-30, m26-re-100, m26-yk-10, m26-yk-100, m33-5, m33-10, m18-30, m18-40, m18-250, t1-w1-500, t1-w2-100, t1-w3-100, t1-w3u-500, w1-1000, pw-1000; no time: none

The rows beyond the 12-hour cut, by tier: tier 2's `rustfft` (A20), `vec8`, `pot` and W3's Yukawa rows; tier 3's B11,
M16, M21, M22 and B16 rows and B14–B15 (Laplace); tier 4's M26; tier 5's M33 and M18; tier 6. Each needs either the
28-hour budget or a follow-up task after H9.G (question 3).

## 4. The matrix

Budget 12 h per machine, margin 1.25; hours per row (the margin in), its status and the machine's running total after it. FMM3D's grid: the store's held eps not counted; none on L (its matches from another machine's grid); ours at 4 splits per ε.

| tier | row | case | runs | needs | K h | K | K total | L h | L | L total | notes |
| ---: | --- | --- | --- | --- | ---: | --- | ---: | ---: | --- | ---: | --- |
| 1 | w1-10 | w1@10 | node,cross | - | 0.01 | in | 0.01 | 0.24 | in | 0.24 |  |
| 1 | w1-30 | w1@30 | node,cross | - | 0.02 | in | 0.03 | 0.24 | in | 0.48 |  |
| 1 | w1-100 | w1@100 | node,cross | - | 0.05 | in | 0.08 | 0.24 | in | 0.72 |  |
| 1 | w1-250 | w1@250 | node,cross | - | 0.29 | in | 0.37 | 0.28 | in | 1.01 |  |
| 1 | w1-500 | w1@500 | node,cross | - | 1.05 | in | 1.42 | 0.56 | in | 1.56 |  |
| 1 | w2-10 | w2@10 | node,cross | - | 0.00 | in | 1.42 | 0.24 | in | 1.80 |  |
| 1 | w2-30 | w2@30 | node,cross | - | 0.01 | in | 1.43 | 0.25 | in | 2.05 |  |
| 1 | w2-100 | w2@100 | node,cross | - | 0.07 | in | 1.50 | 0.24 | in | 2.30 |  |
| 1 | w2-250 | w2@250 | node,cross | - | 0.45 | in | 1.95 | 0.38 | in | 2.68 |  |
| 1 | w2-500 | w2@500 | node,cross | - | 0.71 | in | 2.66 | 0.81 | in | 3.49 |  |
| 1 | w3-10 | w3@10 | node,cross | - | 0.02 | in | 2.67 | 0.24 | in | 3.73 |  |
| 1 | w3-30 | w3@30 | node,cross | - | 0.02 | in | 2.69 | 0.24 | in | 3.97 |  |
| 1 | w3-100 | w3@100 | node,cross | - | 0.67 | in | 3.36 | 0.54 | in | 4.51 |  |
| 1 | w3u-200 | w3:1000000@200 | node,cross | - | 0.24 | in | 3.60 | 0.21 | in | 4.72 |  |
| 1 | w3u-500 | w3:1000000@500 | node,cross | - | 2.17 | in | 5.77 | 0.78 | in | 5.50 | K: the reference's seconds w3u-200's (its store held at another k) |
| 1 | cube-1 | w4-cube:100000@1 | node,cross | - | 0.05 | in | 5.81 | 0.24 | in | 5.74 |  |
| 1 | cube-10 | w4-cube:100000@10 | node,cross | - | 0.03 | in | 5.84 | 0.24 | in | 5.98 | K: the reference's seconds cube-1's (its store held at another k) |
| 1 | cube-100 | w4-cube:100000@100 | node,cross | - | 0.06 | in | 5.90 | 0.24 | in | 6.22 | K: the reference's seconds cube-1's (its store held at another k) |
| 1 | sphere-1 | w4-sphere:100000@1 | node,cross | - | 0.04 | in | 5.94 | 0.24 | in | 6.47 |  |
| 1 | sphere-10 | w4-sphere:100000@10 | node,cross | - | 0.03 | in | 5.96 | 0.24 | in | 6.71 | K: the reference's seconds sphere-1's (its store held at another k) |
| 1 | sphere-100 | w4-sphere:100000@100 | node,cross | - | 0.07 | in | 6.03 | 0.24 | in | 6.95 | K: the reference's seconds sphere-1's (its store held at another k) |
| 1 | plum-1 | w4-plummer:100000@1 | node,cross | - | 0.08 | in | 6.11 | 0.25 | in | 7.19 |  |
| 1 | plum-10 | w4-plummer:100000@10 | node,cross | - | 0.08 | in | 6.19 | 0.24 | in | 7.44 | K: the reference's seconds plum-1's (its store held at another k) |
| 1 | plum-100 | w4-plummer:100000@100 | node,cross | - | 0.11 | in | 6.31 | 0.25 | in | 7.68 | K: the reference's seconds plum-1's (its store held at another k) |
| 1 | clus-1 | w4-clusters:100000@1 | node,cross | - | 0.10 | in | 6.41 | 0.24 | in | 7.92 |  |
| 1 | clus-10 | w4-clusters:100000@10 | node,cross | - | 0.10 | in | 6.50 | 0.25 | in | 8.18 | K: the reference's seconds clus-1's (its store held at another k) |
| 1 | clus-100 | w4-clusters:100000@100 | node,cross | - | 0.11 | in | 6.62 | 0.24 | in | 8.42 | K: the reference's seconds clus-1's (its store held at another k) |
| 1 | t1-w1-100 | w1@100 | t1 | - | 0.18 | in | 6.80 | 0.21 | in | 8.63 |  |
| 1 | t1-w3-30 | w3@30 | t1 | - | 0.20 | in | 6.99 | 0.29 | in | 8.92 |  |
| 1 | t1-cube-10 | w4-cube:100000@10 | t1 | - | 0.15 | in | 7.14 | 0.21 | in | 9.13 |  |
| 1 | lv-w1-100 | w1@100 | levels | - | 0.01 | in | 7.15 | 0.03 | in | 9.16 |  |
| 1 | lv-w1-500 | w1@500 | levels | - | 0.17 | in | 7.32 | 0.08 | in | 9.24 |  |
| 1 | lv-w3-100 | w3@100 | levels | - | 0.09 | in | 7.41 | 0.07 | in | 9.31 |  |
| 1 | mem-w1-500 | w1@500 | memory | a2 | 0.26 | in | 7.67 | 0.14 | in | 9.45 | K: estimate: 0.25× w1-500: one split's two launches of ours at three ε, with the sampler; L: estimate: 0.25× w1-500: one split's two launches of ours at three ε, with the sampler |
| 1 | mem-w2-500 | w2@500 | memory | a2 | 0.18 | in | 7.85 | 0.20 | in | 9.65 | K: estimate: 0.25× w2-500: one split's two launches of ours at three ε, with the sampler; L: estimate: 0.25× w2-500: one split's two launches of ours at three ε, with the sampler |
| 1 | mem-w3-100 | w3@100 | memory | a2 | 0.17 | in | 8.02 | 0.13 | in | 9.79 | K: estimate: 0.25× w3-100: one split's two launches of ours at three ε, with the sampler; L: estimate: 0.25× w3-100: one split's two launches of ours at three ε, with the sampler |
| 1 | mem-w3u | w3:1000000@500 | memory | a2 | 0.54 | in | 8.56 | 0.19 | in | 9.98 | K: estimate: 0.25× w3u-500: one split's two launches of ours at three ε, with the sampler; L: estimate: 0.25× w3u-500: one split's two launches of ours at three ε, with the sampler |
| 2 | re-w1-100 | w1@100 | node | - | 0.03 | in | 8.59 | 0.11 | in | 10.09 |  |
| 2 | re-w1-500 | w1@500 | node | - | 0.87 | in | 9.45 | 0.23 | in | 10.32 |  |
| 2 | re-w3-100 | w3@100 | node | - | 0.49 | in | 9.94 | 0.22 | in | 10.54 |  |
| 2 | ck-w1-1 | w1@100+1i | node | - | 0.03 | in | 9.98 | 0.11 | in | 10.66 |  |
| 2 | ck-w1-10 | w1@100+10i | node | - | 0.03 | in | 10.01 | 0.11 | in | 10.77 |  |
| 2 | ck-w1-500 | w1@500+10i | node | - | 0.89 | in | 10.90 | 0.23 | in | 11.00 |  |
| 2 | ck-w3-10 | w3@100+10i | node | - | 0.55 | in | 11.45 | 0.26 | in | 11.26 |  |
| 2 | ckc-w1-1 | w1@100+1i/constant | node | - | 0.03 | in | 11.47 | 0.11 | in | 11.37 |  |
| 2 | ckc-w1-10 | w1@100+10i/constant | node | - | 0.03 | in | 11.50 | 0.11 | in | 11.48 |  |
| 2 | ckc-w1-500 | w1@500+10i/constant | node | - | 0.83 | not run | 11.50 | 0.24 | in | 11.72 |  |
| 2 | yk-w1-1 | w1:1000000@i1 | node | - | 0.11 | in | 11.61 | 0.08 | in | 11.80 |  |
| 2 | yk-w1-10 | w1:1000000@i10 | node | - | 0.12 | in | 11.73 | 0.08 | in | 11.87 |  |
| 2 | yk-w1-100 | w1:1000000@i100 | node | - | 0.11 | in | 11.84 | 0.08 | in | 11.95 |  |
| 2 | yk-w3-1 | w3:1000000@i1 | node | - | 0.09 | in | 11.93 | 0.08 | not run | 11.95 |  |
| 2 | yk-w3-10 | w3:1000000@i10 | node | - | 0.09 | not run | 11.93 | 0.08 | not run | 11.95 |  |
| 2 | yk-w3-100 | w3:1000000@i100 | node | - | 0.08 | not run | 11.93 | 0.08 | not run | 11.95 |  |
| 2 | dp-w1-100 | w1@100 | node | - | 0.04 | in | 11.97 | 0.20 | not run | 11.95 | L: estimate: K's seconds × w1-100's ratio L/K (the charges' row of the same case) (dry run: default: no dry run; fastker: no dry run; failed: dp-w1-100-grid-default-3e-3, dp-w1-100-grid-default-1e-9, dp-w1-100-grid-fastker-3e-3, dp-w1-100-grid-fastker-1e-9) |
| 2 | dp-w3-100 | w3@100 | node | - | 0.93 | not run | 11.97 | 0.75 | not run | 11.95 | L: estimate: K's seconds × w3-100's ratio L/K (the charges' row of the same case) (dry run: default: no dry run; fastker: no dry run; failed: dp-w3-100-grid-default-3e-3, dp-w3-100-grid-default-1e-9, dp-w3-100-grid-fastker-3e-3, dp-w3-100-grid-fastker-1e-9) |
| 2 | cd-w1-100 | w1@100 | node | - | 0.04 | not run | 11.97 | 0.20 | not run | 11.95 | L: estimate: K's seconds × w1-100's ratio L/K (the charges' row of the same case) (dry run: default: no dry run; fastker: no dry run; failed: cd-w1-100-grid-default-3e-3, cd-w1-100-grid-default-1e-9, cd-w1-100-grid-fastker-3e-3, cd-w1-100-grid-fastker-1e-9) |
| 2 | fft-w1-500 | w1@500 | rustfft | - | 0.14 | not run | 11.97 | 0.14 | not run | 11.95 |  |
| 2 | fft-w3-100 | w3@100 | rustfft | - | 0.21 | not run | 11.97 | 0.17 | not run | 11.95 |  |
| 2 | v8-w1-100 | w1@100 | vec8 | a2 | 0.07 | not run | 11.97 | 0.36 | not run | 11.95 | K: estimate: 1.5× w1-100: 8 vectors: ours' evaluation and FMM3D's vectorised call about 8 times one, at three ε; L: estimate: 1.5× w1-100: 8 vectors: ours' evaluation and FMM3D's vectorised call about 8 times one, at three ε |
| 2 | v8-w1-500 | w1@500 | vec8 | a2 | 1.58 | not run | 11.97 | 0.84 | not run | 11.95 | K: estimate: 1.5× w1-500: 8 vectors: ours' evaluation and FMM3D's vectorised call about 8 times one, at three ε; L: estimate: 1.5× w1-500: 8 vectors: ours' evaluation and FMM3D's vectorised call about 8 times one, at three ε |
| 2 | v8-w3-100 | w3@100 | vec8 | a2 | 1.00 | not run | 11.97 | 0.81 | not run | 11.95 | K: estimate: 1.5× w3-100: 8 vectors: ours' evaluation and FMM3D's vectorised call about 8 times one, at three ε; L: estimate: 1.5× w3-100: 8 vectors: ours' evaluation and FMM3D's vectorised call about 8 times one, at three ε |
| 2 | pot-w1-100 | w1@100 | pot | a2 | 0.02 | in | 11.99 | 0.12 | not run | 11.95 | K: estimate: 0.5× w1-100: potentials only, at three ε; L: estimate: 0.5× w1-100: potentials only, at three ε |
| 2 | pot-w1-500 | w1@500 | pot | a2 | 0.53 | not run | 11.99 | 0.28 | not run | 11.95 | K: estimate: 0.5× w1-500: potentials only, at three ε; L: estimate: 0.5× w1-500: potentials only, at three ε |
| 2 | pot-w3-100 | w3@100 | pot | a2 | 0.33 | not run | 11.99 | 0.27 | not run | 11.95 | K: estimate: 0.5× w3-100: potentials only, at three ε; L: estimate: 0.5× w3-100: potentials only, at three ε |
| 3 | b11-w1-10 | w1@10/constant | node,cross | - | 0.01 | in | 12.00 | 0.13 | not run | 11.95 |  |
| 3 | b11-w1-30 | w1@30/constant | node,cross | - | 0.00 | in | 12.00 | 0.13 | not run | 11.95 |  |
| 3 | b11-w1-100 | w1@100/constant | node,cross | - | 0.03 | not run | 12.00 | 0.13 | not run | 11.95 |  |
| 3 | b11-w2-10 | w2@10/constant | node,cross | - | 0.01 | not run | 12.00 | 0.13 | not run | 11.95 |  |
| 3 | b11-w2-30 | w2@30/constant | node,cross | - | 0.01 | not run | 12.00 | 0.13 | not run | 11.95 |  |
| 3 | b11-w2-100 | w2@100/constant | node,cross | - | 0.04 | not run | 12.00 | 0.13 | not run | 11.95 |  |
| 3 | b11-w3-10 | w3@10/constant | node,cross | - | 0.01 | not run | 12.00 | 0.13 | not run | 11.95 |  |
| 3 | b11-w3-30 | w3@30/constant | node,cross | - | 0.02 | not run | 12.00 | 0.13 | not run | 11.95 |  |
| 3 | b11-pw-500 | w1@500/planewave | node,cross | - | 0.77 | not run | 12.00 | 0.31 | not run | 11.95 |  |
| 3 | m16-350 | w1@350/constant | cross | - | 0.06 | not run | 12.00 | 0.04 | in | 11.99 |  |
| 3 | m16-700 | w1@700/constant | cross | - | 0.21 | not run | 12.00 | 0.17 | not run | 11.99 | L: failed: m16-700-grid-default-3e-3, m16-700-full-default-1e-3 |
| 3 | m22-100 | w1@100.53/constant | cross | - | 0.00 | not run | 12.00 | 0.02 | not run | 11.99 |  |
| 3 | m22-500 | w1@502.65/constant | cross | - | 0.16 | not run | 12.00 | 0.08 | not run | 11.99 |  |
| 3 | m21-750 | w2@750/constant | cross | - | 0.34 | not run | 12.00 | 0.15 | not run | 11.99 | K: failed: m21-750-grid-fastker-3e-3, m21-750-full-fastker-1e-3 |
| 3 | m21-1000 | w2@1000/constant | cross | - | 0.79 | not run | 12.00 | 0.32 | not run | 11.99 | K: failed: m21-1000-grid-fastker-3e-3, m21-1000-full-fastker-1e-3 |
| 3 | b16-w1-500 | w1@500 | boxes | - | 0.30 | not run | 12.00 | 0.17 | not run | 11.99 |  |
| 3 | b16-w2-500 | w2@500 | boxes | - | 1.91 | not run | 12.00 | 1.10 | not run | 11.99 | K: estimate: L's seconds × b16-w1-500's ratio K/L (W1's box study at kD = 500, N 3,184,000 over 1,990,000) (dry run: no dry run) |
| 3 | b14-cube | laplace:cube:1000000 | laplace | a2 | 0.62 | not run | 12.00 | 0.62 | not run | 11.99 | K: estimate: 1,800 s: Laplace's T9 sweep at N = 10⁶, p 8 and 12, both builds (Phase 6 T9's launches); L: estimate: 1,800 s: Laplace's T9 sweep at N = 10⁶, p 8 and 12, both builds (Phase 6 T9's launches) |
| 3 | b14-sphere | laplace:sphere:1000000 | laplace | a2 | 0.62 | not run | 12.00 | 0.62 | not run | 11.99 | K: estimate: 1,800 s: Laplace's T9 sweep at N = 10⁶, p 8 and 12, both builds (Phase 6 T9's launches); L: estimate: 1,800 s: Laplace's T9 sweep at N = 10⁶, p 8 and 12, both builds (Phase 6 T9's launches) |
| 3 | b15-const | laplace:sphere:1000000/constant | laplace | a2 | 0.62 | not run | 12.00 | 0.62 | not run | 11.99 | K: estimate: 1,800 s: Laplace's T9 sweep at N = 10⁶, p 8 and 12, both builds (Phase 6 T9's launches); L: estimate: 1,800 s: Laplace's T9 sweep at N = 10⁶, p 8 and 12, both builds (Phase 6 T9's launches) |
| 4 | m26-re-30 | grid:1000000@30/constant | cross | a2 | 0.01 | not run | 12.00 | 0.12 | not run | 11.99 | K: estimate: 0.5× w3-30 (T3 of D1): a volume grid of 10⁶ points like W3; L: estimate: 0.5× w3-30 (T3 of D1): a volume grid of 10⁶ points like W3 |
| 4 | m26-re-100 | grid:1000000@100/constant | cross | a2 | 0.33 | not run | 12.00 | 0.27 | not run | 11.99 | K: estimate: 0.5× w3-100 (T3 of D1): a volume grid of 10⁶ points like W3; L: estimate: 0.5× w3-100 (T3 of D1): a volume grid of 10⁶ points like W3 |
| 4 | m26-yk-10 | grid:1000000@i10/constant | cross | a2 | 0.12 | not run | 12.00 | 0.11 | not run | 11.99 | K: estimate: 0.5× w3u-200 (T3 of D1): a volume grid of 10⁶ points like W3; L: estimate: 0.5× w3u-200 (T3 of D1): a volume grid of 10⁶ points like W3 |
| 4 | m26-yk-100 | grid:1000000@i100/constant | cross | a2 | 0.33 | not run | 12.00 | 0.27 | not run | 11.99 | K: estimate: 0.5× w3-100 (T3 of D1): a volume grid of 10⁶ points like W3; L: estimate: 0.5× w3-100 (T3 of D1): a volume grid of 10⁶ points like W3 |
| 5 | m33-5 | grid:1000000@100+5i/constant | cross | a2 | 0.33 | not run | 12.00 | 0.27 | not run | 11.99 | K: estimate: 0.5× w3-100 (T3 of D1): a volume grid of 10⁶ points like W3; L: estimate: 0.5× w3-100 (T3 of D1): a volume grid of 10⁶ points like W3 |
| 5 | m33-10 | grid:1000000@100+10i/constant | cross | a2 | 0.33 | not run | 12.00 | 0.27 | not run | 11.99 | K: estimate: 0.5× w3-100 (T3 of D1): a volume grid of 10⁶ points like W3; L: estimate: 0.5× w3-100 (T3 of D1): a volume grid of 10⁶ points like W3 |
| 5 | m18-30 | w1:716000@100 | cross | - | 0.21 | not run | 12.00 | 0.20 | not run | 11.99 | K: estimate: 1.44× w1-250 (W1 at kD = 250, N 716,000 over 497,500), ε count scaled (dry run: no dry run); L: estimate: 1.44× w1-250 (W1 at kD = 250, N 716,000 over 497,500), ε count scaled (dry run: no dry run) |
| 5 | m18-40 | w1:1274000@100 | cross | - | 0.34 | not run | 12.00 | 0.18 | not run | 11.99 | K: estimate: 0.64× w1-500 (W1 at kD = 500, N 1,274,000 over 1,990,000), ε count scaled (dry run: no dry run); L: estimate: 0.64× w1-500 (W1 at kD = 500, N 1,274,000 over 1,990,000), ε count scaled (dry run: no dry run) |
| 5 | m18-250 | w1:4478000@250 | cross | - | 1.18 | not run | 12.00 | 0.63 | not run | 11.99 | K: estimate: 2.25× w1-500 (W1 at kD = 500, N 4,478,000 over 1,990,000), ε count scaled (dry run: no dry run); L: estimate: 2.25× w1-500 (W1 at kD = 500, N 4,478,000 over 1,990,000), ε count scaled (dry run: no dry run) |
| 6 | t1-w1-500 | w1@500 | t1 | - | 4.48 | not run | 12.00 | 5.29 | not run | 11.99 | K: estimate: 25× t1-w1-100 (one thread on W1 at kD = 100, N 1,990,000 over 79,600), ε count scaled (dry run: no dry run); L: estimate: 25× t1-w1-100 (one thread on W1 at kD = 100, N 1,990,000 over 79,600), ε count scaled (dry run: no dry run) |
| 6 | t1-w2-100 | w2@100 | t1 | - | 0.29 | not run | 12.00 | 0.34 | not run | 11.99 | K: estimate: 1.6× t1-w1-100 (one thread on W1 at kD = 100, N 127,400 over 79,600), ε count scaled (dry run: no dry run); L: estimate: 1.6× t1-w1-100 (one thread on W1 at kD = 100, N 127,400 over 79,600), ε count scaled (dry run: no dry run) |
| 6 | t1-w3-100 | w3@100 | t1 | - | 7.24 | not run | 12.00 | 10.71 | not run | 11.99 | K: estimate: 37.1× t1-w3-30 (one thread on W3 at kD = 30, N 4,030,000 over 108,700), ε count scaled (dry run: no dry run); L: estimate: 37.1× t1-w3-30 (one thread on W3 at kD = 30, N 4,030,000 over 108,700), ε count scaled (dry run: no dry run) |
| 6 | t1-w3u-500 | w3:1000000@500 | t1 | - | 1.80 | not run | 12.00 | 2.66 | not run | 11.99 | K: estimate: 9.2× t1-w3-30 (one thread on W3 at kD = 30, N 10⁶ over 108,700), ε count scaled (dry run: no dry run); L: estimate: 9.2× t1-w3-30 (one thread on W3 at kD = 30, N 10⁶ over 108,700), ε count scaled (dry run: no dry run) |
| 6 | w1-1000 | w1@1000 | node | - | 2.10 | not run | 12.00 | 1.11 | not run | 11.99 | K: estimate: 4× w1-500 (W1 at kD = 500, N four times (fastker alone)), ε count scaled (dry run: no dry run); L: estimate: 4× w1-500 (W1 at kD = 500, N four times (fastker alone)), ε count scaled (dry run: no dry run) |
| 6 | pw-1000 | w1@1000/planewave | node | - | 3.08 | not run | 12.00 | 1.23 | not run | 11.99 | K: estimate: 4× b11-pw-500 (the plane wave at kD = 500, N four times (fastker alone)), ε count scaled (dry run: no dry run); L: estimate: 4× b11-pw-500 (the plane wave at kD = 500, N four times (fastker alone)), ε count scaled (dry run: no dry run) |

- K, hours per tier (every row, the margin in): tier 1 8.56, tier 2 9.26, tier 3 6.55, tier 4 0.80, tier 5 2.39, tier 6 18.98
- L, hours per tier (every row, the margin in): tier 1 9.98, tier 2 6.32, tier 3 5.26, tier 4 0.77, tier 5 1.55, tier 6 21.34
- K: 54 rows in, 12.00 h; not run: ckc-w1-500, yk-w3-10, yk-w3-100, dp-w3-100, cd-w1-100, fft-w1-500, fft-w3-100, v8-w1-100, v8-w1-500, v8-w3-100, pot-w1-500, pot-w3-100, b11-w1-100, b11-w2-10, b11-w2-30, b11-w2-100, b11-w3-10, b11-w3-30, b11-pw-500, m16-350, m16-700, m22-100, m22-500, m21-750, m21-1000, b16-w1-500, b16-w2-500, b14-cube, b14-sphere, b15-const, m26-re-30, m26-re-100, m26-yk-10, m26-yk-100, m33-5, m33-10, m18-30, m18-40, m18-250, t1-w1-500, t1-w2-100, t1-w3-100, t1-w3u-500, w1-1000, pw-1000; no time: none
- L: 51 rows in, 11.99 h; not run: yk-w3-1, yk-w3-10, yk-w3-100, dp-w1-100, dp-w3-100, cd-w1-100, fft-w1-500, fft-w3-100, v8-w1-100, v8-w1-500, v8-w3-100, pot-w1-100, pot-w1-500, pot-w3-100, b11-w1-10, b11-w1-30, b11-w1-100, b11-w2-10, b11-w2-30, b11-w2-100, b11-w3-10, b11-w3-30, b11-pw-500, m16-700, m22-100, m22-500, m21-750, m21-1000, b16-w1-500, b16-w2-500, b14-cube, b14-sphere, b15-const, m26-re-30, m26-re-100, m26-yk-10, m26-yk-100, m33-5, m33-10, m18-30, m18-40, m18-250, t1-w1-500, t1-w2-100, t1-w3-100, t1-w3u-500, w1-1000, pw-1000; no time: none

## 5. Seconds per case

Seconds per launch of the dry run (wall, the whole launch; ours at the dry split, the oracle's first computation taken off; ε₁, ε₂ the row's largest and smallest ε; – not run, f failed).

| row | case | K ours ε₁ | K ours ε₂ | K default 3e-3 | K default 1e-9 | K fastker 3e-3 | K fastker 1e-9 | K ref 1e-12 | L ours ε₁ | L ours ε₂ | L default 3e-3 | L default 1e-9 | L fastker 3e-3 | L fastker 1e-9 | L ref 1e-12 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-10 | w1@10 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| w1-30 | w1@30 | 1 | 0 | 0 | 1 | 0 | 1 | 0 | 5 | 5 | 5 | 5 | 5 | 5 | 6 |
| w1-100 | w1@100 | 1 | 1 | 1 | 2 | 0 | 1 | 2 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| w1-250 | w1@250 | 2 | 3 | 8 | 13 | 5 | 7 | 19 | 5 | 5 | 5 | 10 | 6 | 5 | 10 |
| w1-500 | w1@500 | 6 | 11 | 47 | 76 | 32 | 53 | 108 | 4 | 10 | 20 | 35 | 15 | 31 | 45 |
| w2-10 | w2@10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| w2-30 | w2@30 | 1 | 0 | 0 | 0 | 0 | 0 | 1 | 6 | 5 | 5 | 5 | 5 | 5 | 5 |
| w2-100 | w2@100 | 1 | 1 | 2 | 3 | 0 | 2 | 4 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| w2-250 | w2@250 | 2 | 5 | 12 | 23 | 6 | 12 | 30 | 5 | 5 | 10 | 15 | 5 | 10 | 15 |
| w2-500 | w2@500 | 9 | 17 | – | – | 39 | 67 | 91 | 8 | 10 | 40 | 51 | 20 | 40 | 60 |
| w3-10 | w3@10 | 0 | 1 | 0 | 1 | 0 | 0 | 1 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| w3-30 | w3@30 | 1 | 0 | 1 | 1 | 0 | 0 | 1 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| w3-100 | w3@100 | 8 | 17 | 22 | 41 | 8 | 30 | 56 | 10 | 10 | 10 | 21 | 10 | 45 | 25 |
| w3u-200 | w3:1000000@200 | 4 | 5 | 9 | 17 | 4 | 7 | 20 | 4 | 5 | 5 | 10 | 5 | 10 | 10 |
| w3u-500 | w3:1000000@500 | 9 | 15 | 57 | 100 | 50 | 90 | – | 9 | 11 | 25 | 45 | 25 | 45 | 51 |
| cube-1 | w4-cube:100000@1 | 1 | 1 | 1 | 1 | 0 | 1 | 1 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| cube-10 | w4-cube:100000@10 | 1 | 1 | 0 | 1 | 0 | 0 | – | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| cube-100 | w4-cube:100000@100 | 1 | 1 | 1 | 1 | 1 | 1 | – | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| sphere-1 | w4-sphere:100000@1 | 0 | 1 | 1 | 1 | 0 | 1 | 2 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| sphere-10 | w4-sphere:100000@10 | 1 | 1 | 0 | 1 | 0 | 0 | – | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| sphere-100 | w4-sphere:100000@100 | 1 | 1 | 1 | 2 | 1 | 1 | – | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| plum-1 | w4-plummer:100000@1 | 1 | 1 | 1 | 4 | 0 | 2 | 5 | 5 | 5 | 5 | 6 | 5 | 5 | 5 |
| plum-10 | w4-plummer:100000@10 | 1 | 1 | 1 | 4 | 0 | 2 | – | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| plum-100 | w4-plummer:100000@100 | 1 | 2 | 1 | 5 | 1 | 2 | – | 5 | 5 | 6 | 5 | 5 | 5 | 5 |
| clus-1 | w4-clusters:100000@1 | 1 | 2 | 1 | 4 | 0 | 3 | 7 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| clus-10 | w4-clusters:100000@10 | 1 | 1 | 1 | 4 | 1 | 2 | – | 6 | 5 | 5 | 5 | 5 | 5 | 5 |
| clus-100 | w4-clusters:100000@100 | 1 | 1 | 2 | 4 | 1 | 3 | – | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| t1-w1-100 | w1@100 | 3 | 7 | – | – | – | – | – | 5 | 10 | – | – | – | – | – |
| t1-w3-30 | w3@30 | 4 | 7 | – | – | – | – | – | 5 | 16 | – | – | – | – | – |
| t1-cube-10 | w4-cube:100000@10 | 3 | 7 | – | – | – | – | – | 5 | 15 | – | – | – | – | – |
| re-w1-100 | w1@100 | 1 | 1 | 2 | 1 | 0 | 1 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| re-w1-500 | w1@500 | 6 | 10 | 47 | 77 | 32 | 53 | – | 4 | 10 | 20 | 35 | 15 | 30 | – |
| re-w3-100 | w3@100 | 8 | 15 | 23 | 41 | 8 | 31 | – | 8 | 10 | 10 | 20 | 10 | 45 | – |
| ck-w1-1 | w1@100+1i | 1 | 1 | 1 | 2 | 0 | 1 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| ck-w1-10 | w1@100+10i | 1 | 1 | 1 | 2 | 0 | 1 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| ck-w1-500 | w1@500+10i | 8 | 21 | 39 | 73 | 24 | 48 | – | 9 | 10 | 15 | 30 | 15 | 30 | – |
| ck-w3-10 | w3@100+10i | 10 | 19 | 21 | 42 | 8 | 31 | – | 13 | 15 | 10 | 20 | 10 | 45 | – |
| ckc-w1-1 | w1@100+1i/constant | 0 | 1 | 1 | 2 | 0 | 1 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| ckc-w1-10 | w1@100+10i/constant | 1 | 1 | 1 | 2 | 0 | 0 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| ckc-w1-500 | w1@500+10i/constant | 7 | 21 | 39 | 73 | 24 | 49 | – | 9 | 10 | 15 | 30 | 16 | 30 | – |
| yk-w1-1 | w1:1000000@i1 | 2 | 3 | 6 | 11 | 2 | 5 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| yk-w1-10 | w1:1000000@i10 | 2 | 4 | 5 | 11 | 2 | 5 | – | 5 | 6 | 5 | 5 | 5 | 5 | – |
| yk-w1-100 | w1:1000000@i100 | 3 | 3 | 5 | 9 | 2 | 4 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| yk-w3-1 | w3:1000000@i1 | 3 | 3 | 2 | 9 | 2 | 4 | – | 5 | 6 | 5 | 5 | 5 | 5 | – |
| yk-w3-10 | w3:1000000@i10 | 2 | 4 | 2 | 9 | 2 | 3 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| yk-w3-100 | w3:1000000@i100 | 2 | 3 | 2 | 8 | 2 | 3 | – | 5 | 5 | 5 | 5 | 5 | 5 | – |
| dp-w1-100 | w1@100 | 2 | 2 | 1 | 2 | 0 | 1 | – | 5 | 5 | f | f | f | f | – |
| dp-w3-100 | w3@100 | 51 | 64 | 24 | 45 | 10 | 37 | – | 22 | 26 | f | f | f | f | – |
| cd-w1-100 | w1@100 | 2 | 2 | 1 | 2 | 0 | 1 | – | 5 | 5 | f | f | f | f | – |
| b11-w1-10 | w1@10/constant | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 5 | 5 | 5 | 5 | 5 | 6 | 5 |
| b11-w1-30 | w1@30/constant | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| b11-w1-100 | w1@100/constant | 1 | 1 | 1 | 2 | 0 | 1 | 2 | 5 | 5 | 5 | 5 | 6 | 5 | 5 |
| b11-w2-10 | w2@10/constant | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| b11-w2-30 | w2@30/constant | 0 | 1 | 0 | 1 | 0 | 0 | 1 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| b11-w2-100 | w2@100/constant | 1 | 1 | 2 | 3 | 1 | 1 | 4 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| b11-w3-10 | w3@10/constant | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 5 | 5 | 6 | 5 | 5 | 5 | 5 |
| b11-w3-30 | w3@30/constant | 1 | 1 | 1 | 1 | 1 | 0 | 2 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| b11-pw-500 | w1@500/planewave | 6 | 11 | 47 | 78 | 32 | 53 | 109 | 4 | 10 | 20 | 35 | 15 | 30 | 46 |
| m16-350 | w1@350/constant | 3 | 6 | 25 | 27 | 13 | 20 | 35 | 4 | 5 | 15 | 15 | 10 | 15 | 16 |
| m16-700 | w1@700/constant | 13 | 26 | – | – | 95 | 144 | 193 | 8 | 15 | f | 70 | 40 | 71 | 85 |
| m22-100 | w1@100.53/constant | 1 | 0 | 1 | 1 | 1 | 1 | 2 | 5 | 5 | 5 | 5 | 5 | 5 | 5 |
| m22-500 | w1@502.65/constant | 6 | 12 | 47 | 76 | 32 | 53 | 111 | 4 | 10 | 21 | 35 | 15 | 30 | 45 |
| m21-750 | w2@750/constant | 20 | 41 | – | – | f | 203 | 269 | 16 | 25 | – | – | 61 | 100 | 126 |
| m21-1000 | w2@1000/constant | 42 | 77 | – | – | f | 486 | 647 | 28 | 41 | – | – | 130 | 231 | 282 |
| m18-30 | w1:716000@100 | – | – | – | – | – | – | – | – | – | – | – | – | – | – |
| m18-40 | w1:1274000@100 | – | – | – | – | – | – | – | – | – | – | – | – | – | – |
| m18-250 | w1:4478000@250 | – | – | – | – | – | – | – | – | – | – | – | – | – | – |
| t1-w1-500 | w1@500 | – | – | – | – | – | – | – | – | – | – | – | – | – | – |
| t1-w2-100 | w2@100 | – | – | – | – | – | – | – | – | – | – | – | – | – | – |
| t1-w3-100 | w3@100 | – | – | – | – | – | – | – | – | – | – | – | – | – | – |
| t1-w3u-500 | w3:1000000@500 | – | – | – | – | – | – | – | – | – | – | – | – | – | – |
| w1-1000 | w1@1000 | – | – | – | – | – | – | – | – | – | – | – | – | – | – |
| pw-1000 | w1@1000/planewave | – | – | – | – | – | – | – | – | – | – | – | – | – | – |

## 6. The campaign: the two-hour budget (question 3)

Signed off on #344, 2026-12-13 (the user's answers given in the Kathleen lane and relayed by it): Q1 "Yes", Q2 "Yes",
Q3 "the two-hour budget (Kathleen lane's proposal)": at most two hours per machine, ε at T3 (10⁻³, 10⁻⁶, 10⁻⁸) on every
row, ours at one split (the dry run's, 2 × 20 and 2 × 36), FMM3D's timed launches at REPEAT 1 with launches A and B
kept, the matches and both builds as above; locust's matches from Kathleen's grid. Question 4 is moot (tiers 3–5 do not
run) and question 5 superseded by the protocol. The same launch model on the same dry runs
(`ch9-1-tables.py matrix … --grid-elsewhere L --budget 2 --eps T3 --splits 1 --repeat 1 --only "K=(…);L=(…)"`):

Budget 2 h per machine, margin 1.25; hours per row (the margin in), its status and the machine's running total after it. FMM3D's grid: the store's held eps not counted; none on L (its matches from another machine's grid); ours at 1 splits per ε; every row at ε 1e-3,1e-6,1e-8; FMM3D's timed launches at REPEAT 1; K only rows (w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|lv-w1-100|t1-w1-100|ck-w1-10|yk-w1-10|dp-w1-100|cd-w1-100|fft-w1-500); L only rows (w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|lv-w1-100|ck-w1-10|yk-w1-10).

| tier | row | case | runs | needs | K h | K | K total | L h | L | L total | notes |
| ---: | --- | --- | --- | --- | ---: | --- | ---: | ---: | --- | ---: | --- |
| 1 | w1-10 | w1@10 | node,cross | - | 0.00 | in | 0.00 | 0.06 | in | 0.06 |  |
| 1 | w1-100 | w1@100 | node,cross | - | 0.01 | in | 0.01 | 0.06 | in | 0.12 |  |
| 1 | w1-500 | w1@500 | node,cross | - | 0.53 | in | 0.55 | 0.26 | in | 0.39 |  |
| 1 | w2-10 | w2@10 | node,cross | - | 0.00 | in | 0.55 | 0.06 | in | 0.45 |  |
| 1 | w2-100 | w2@100 | node,cross | - | 0.02 | in | 0.57 | 0.06 | in | 0.51 |  |
| 1 | w2-500 | w2@500 | node,cross | - | 0.31 | in | 0.88 | 0.39 | in | 0.90 |  |
| 1 | w3-10 | w3@10 | node,cross | - | 0.00 | in | 0.88 | 0.06 | in | 0.97 |  |
| 1 | w3-100 | w3@100 | node,cross | - | 0.29 | in | 1.17 | 0.23 | in | 1.20 |  |
| 1 | w3u-200 | w3:1000000@200 | node,cross | - | 0.10 | in | 1.28 | 0.09 | in | 1.28 |  |
| 1 | cube-10 | w4-cube:100000@10 | node,cross | - | 0.01 | in | 1.28 | 0.06 | in | 1.34 | K: the reference's seconds cube-1's (its store held at another k) |
| 1 | sphere-10 | w4-sphere:100000@10 | node,cross | - | 0.01 | in | 1.29 | 0.06 | in | 1.41 | K: the reference's seconds sphere-1's (its store held at another k) |
| 1 | plum-10 | w4-plummer:100000@10 | node,cross | - | 0.04 | in | 1.33 | 0.06 | in | 1.47 | K: the reference's seconds plum-1's (its store held at another k) |
| 1 | clus-10 | w4-clusters:100000@10 | node,cross | - | 0.04 | in | 1.37 | 0.06 | in | 1.53 | K: the reference's seconds clus-1's (its store held at another k) |
| 1 | t1-w1-100 | w1@100 | t1 | - | 0.18 | in | 1.55 | – | – | – |  |
| 1 | lv-w1-100 | w1@100 | levels | - | 0.00 | in | 1.55 | 0.02 | in | 1.55 |  |
| 2 | ck-w1-10 | w1@100+10i | node | - | 0.02 | in | 1.57 | 0.05 | in | 1.60 |  |
| 2 | yk-w1-10 | w1:1000000@i10 | node | - | 0.10 | in | 1.67 | 0.05 | in | 1.64 |  |
| 2 | dp-w1-100 | w1@100 | node | - | 0.02 | in | 1.69 | – | – | – | L: estimate: K's seconds × w1-100's ratio L/K (the charges' row of the same case) (dry run: default: no dry run; fastker: no dry run; failed: dp-w1-100-grid-default-3e-3, dp-w1-100-grid-default-1e-9, dp-w1-100-grid-fastker-3e-3, dp-w1-100-grid-fastker-1e-9) |
| 2 | cd-w1-100 | w1@100 | node | - | 0.02 | in | 1.71 | – | – | – | L: estimate: K's seconds × w1-100's ratio L/K (the charges' row of the same case) (dry run: default: no dry run; fastker: no dry run; failed: cd-w1-100-grid-default-3e-3, cd-w1-100-grid-default-1e-9, cd-w1-100-grid-fastker-3e-3, cd-w1-100-grid-fastker-1e-9) |
| 2 | fft-w1-500 | w1@500 | rustfft | - | 0.04 | in | 1.75 | – | – | – |  |

- K, hours per tier (every row, the margin in): tier 1 1.55, tier 2 0.20
- L, hours per tier (every row, the margin in): tier 1 1.55, tier 2 0.09
- K: 20 rows in, 1.75 h; not run: none; no time: none
- L: 16 rows in, 1.64 h; not run: none; no time: none

Every other row of the matrix is CH9.1d's (off the priority list, not in H9.G's *Needs*), the gates' findings among
them named one by one in its roadmap line: B11, B14, B15, B16, M16, M21 (with B24), M22, M26, B19, M33, M18, A18's and
A20's other rows. CH9.1a2 (the harness for 19 rows, none in the budget) goes off the list with them.

## 7. What CH9.1b and CH7.6 launch

- Kathleen (CH9.1b), one `singlenode` job, the slow nodes excluded; FMM3D's part (`grid`, `cross`'s reference) may run
  before H8.G, our rows after CH8.2:

  ```sh
  EPS=T3 SPLITS=2x20 REPEAT=1 TIER=1,2 IMPORT=<root>/logs/ch4-5 \
      ROWS='^(w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|lv-w1-100|t1-w1-100|ck-w1-10|yk-w1-10|dp-w1-100|cd-w1-100|fft-w1-500)$' tools/helmholtz/ch9-1-runs.sh <root>/runs/ch9-1 tier
  ```
- locust (CH7.6), after relinking the driver (`tools/fmm3d/build.sh driver`) and with Kathleen's grid tables copied to
  `<grid-dir>`, announced to the other lanes (the gate cannot see another lane's `helmholtz_*` launches: one user):

  ```sh
  EPS=T3 SPLITS=2x36 REPEAT=1 GATE=1 TIER=1,2 GRID_DIR=<grid-dir> \
      ROWS='^(w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|lv-w1-100|ck-w1-10|yk-w1-10)$' tools/helmholtz/ch9-1-runs.sh <out> tier
  ```
