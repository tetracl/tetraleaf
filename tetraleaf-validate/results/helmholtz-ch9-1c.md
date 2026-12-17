# Helmholtz CH9.1c: the final comparison with FMM3D

Helmholtz task CH9.1c2 ([docs/helmholtz/tasks/CH9.1c2.md](../../docs/helmholtz/tasks/CH9.1c2.md)), the report of CH9.1,
the final comparison of our Helmholtz FMM, under every default it closes H9 with, beside FMM3D: the two-hour campaign of
CH9.1a1 (`helmholtz-ch9-1a.md` §6, signed off on #344) on one Kathleen node and on locust, with ours **rerun on both
machines at one library state** (review 2026-12-16, B38; the H7 gate, the user: "Rerun on Kathleen (Recommended)"),
beside the campaigns' FMM3D calls. Every case where FMM3D is more than 1.1× faster at matched accuracy is traced to its
stage and level (§3), with its cause and its follow-up; the rows not run have theirs (§6); the open tasks off the list are
ranked by the cases they would move (§7). The two machines are reported apart and never pooled (B41).

**What ran.** Ours from branch `tbetcke/h-ch9-1c2` at a872cea9: `main` at 94e4059f (H7 closed; CH8.3, CH8.5, CHA.5e
merged) and this task's one change to `helmholtz_fmm3d compare`, its seconds printed to the microsecond below 0.1 s (B40;
no other output changes). Release builds, rustc 1.99.0, BLAS threads 1, `compare --settings defaults` (`Case::defaults`:
every builder setting the library's, `GlobalAssignment::Assigned`, `MultipoleBuffers::Shared`, the top's cap 1 GiB per
node; the product φ step), ours at four splits per node, each case read at its best (CH9.1c1's reading, ties to the
split with more ranks). FMM3D v2.1.0's calls (`default`, `fastker`), its grid and matches are the campaigns' (they do not
depend on our code): CH9.1b's on Kathleen (2026-12-15, node-c11a-091), CH7.6's on locust (2026-12-16).

| machine | run | what | time |
| --- | --- | --- | --- |
| Kathleen | job 693293 (`singlenode`, node-c11a-037) | the build, then ours on the 17 one-node rows and `t1-w1-100` at 40 × 1, 4 × 10, 2 × 20, 1 × 40 (1 × 1 for `t1`), ε 10⁻³, 10⁻⁶, 10⁻⁸, launches a and b: 414 launches, every one exit 0 | 00:06–00:29, 23 min |
| Kathleen | job 693297 (`singlenode`, node-c11a-002) | the stage `trace` on the 6 lines of `flagged` (5 runs): FMM3D's timed builds and ours, one launch each | 6 s |
| locust | detached, `GATE=1` | ours on the 17 one-node rows at 72 × 1, 4 × 18, 2 × 36, 1 × 72 and the device (CUDA, f64) at 1 × 72, launches a and b: 510 launches, every one exit 0; the other users' CPU at most 46 % of one core before a launch, 44 % at its peak; the GPU held no other process | 01:07–01:58, 51 min |
| locust | detached, `GATE=1` | the stage `trace` on the 5 lines of `flagged` (4 runs) | 01:58–01:59 |

The Mac lane's D9 runs (CHA.5f) held locust from 23:57 to 01:07; this campaign started after them (its first start was
stopped before any launch), and both lanes were told. Raw outputs: `fmm-archive/{kathleen,locust}/runs/ch9-1c2/node`
beside the repository, never in it.

## Summary

1. **Ours ÷ FMM3D at matched accuracy, one evaluation and the build, each machine's own** (ours at the case's best
   split; a run at several ε counted once, B40):

   | machine | runs | closest: gmean (range) | within 5 %: gmean (range) | flagged > 1.1× | one thread (W1, kD = 100) |
   | --- | ---: | --- | --- | ---: | --- |
   | Kathleen (AVX-512, 40 cores) | 47 | 0.44 (0.07–2.82) | 0.46 (0.07–2.82) | 5 | 0.36 / 0.38 |
   | locust (NEON, 72 cores) | 49 | 0.33 (0.08–1.72) | 0.34 (0.08–1.72) | 4 | – |

   On the rows at kD ≥ 100 (W1, W2, W3, complex k and the dipoles), ours is 0.07–0.71 of FMM3D's time on Kathleen and
   0.08–0.37 on locust under the closest match. From Kathleen to locust ours speeds up more than FMM3D does (over the 51
   shared cases locust ÷ Kathleen is 0.58 for ours and 0.81 for FMM3D's call), although FMM3D's `fastker` kernels run
   scalar on locust and on AVX-512 on Kathleen (§5).
2. **The rerun moved little** (`versus`): ours at the current `main` ÷ the campaign's, build + evaluation, geometric mean
   0.983 on Kathleen (54 cases, 0.87–1.59) and 1.025 on locust (51, 0.84–1.20); every checksum the same but Kathleen's
   dipole rows (CH9.0c3's batched dipole P2M, merged after CH9.1b). The change from CH9.1b's 0.48 and 0.52 (51 cases, 9
   flags) is mostly the reading: W1 and W2 at kD = 10 are one leaf, one run at every ε, now counted once (four lines;
   the flags 9 → 5 entirely so, every former flag still flagged at the microsecond); the rerun itself moved the means
   by about 0.01.
3. **Every flag is the build on a small problem** (A31, now traced; §3): 9 runs, Kathleen's W1, W2 and W3 at kD = 10 and
   W4's sphere at 10⁻³, locust's W2 and W3 at kD = 10 and W4's cube at 10⁻³: runs of 6–176 ms, our evaluation 0.15–0.47
   of FMM3D's call less its tree, ahead after 1–4 evaluations (n*). In every trace the excess is in our build against
   FMM3D's tree and lists; no stage of our evaluation exceeds FMM3D's by more than 3.7 ms, no level by more than 2.4 ms.
   (A31's "13 flags" are these 9 runs: four of Kathleen's lines at W1 and W2, kD = 10, repeat a run.) The build's largest
   part is the M2L tables built for one evaluation (Batched's matrices or the plane-wave tables, 7.5–107 ms) on five runs,
   each thread's scratch with the plane-wave tables on two (locust at 1 × 72), and the fixed steps (the thread pool and the
   agreements, the octree, the counts, the scratch: 3.8–4.2 ms) on the two one-leaf trees. **Follow-up: CH4.7**, which
   prices the tables' build for small trees, with two Alsos from here (§4).
4. **The device path (locust, labelled apart; B39):** its evaluation is **0.20 of FMM3D's call less its tree** (closest;
   0.10 on the large rows, 0.27 on the small) and **1.19× the host's at 1 × 72** (0.80× on the large rows, faster on 9 of
   15); with its one-rank build, 1.64× FMM3D's call (0.45 on the large rows). CH7.8 (residency) is first for it (§7).
5. **Accuracy:** ours within ε at the samples on every launch (at most 0.335 ε on Kathleen, 0.360 ε on locust's device,
   both `cd-w1-100` at 10⁻⁶ ∇φ); each case one checksum over its splits and launches on both machines; the crosschecks at
   every target and the worst box of CH9.1b §4 and CH7.6 §5 stand (the checksums are unchanged on every row they cover).
6. **Not run:** 79 of the matrix's 99 rows on Kathleen and 81 on locust (CH9.1d, or CH9.1a2 first, both off the list),
   and our multi-node rows at the closing defaults (CH9.1b's ran under the 4 GiB cap, §2).

## 1. The comparison per machine

Each machine's table is `ch9-1c-tables.py compare <out-dir> --machine K|L` on the rerun's out-dir (CH9.1c1's reading,
fixed before the campaigns; FMM3D's seconds from its launch logs at full precision; ours to the microsecond below
0.1 s). "ours GB (growth, ranks summed)" is `Row::memory`, the resident growth over the build and evaluations summed
over the ranks, a lower bound (B34); "FMM3D GB (peak)" the launch's peak resident size (`maxrss.py`): the two are not the
same measure, and our peak per node (`--node-memory`, which slows the ranks) is CH9.1a2's, off the list. A line marked
"(= ε)" is the same run as the line at that ε (one checksum, the same matches) and is counted once.

**The node's split under `Assigned`** (`splits`): Kathleen 4 × 10 (geometric mean 1.041 of each case's best; 2 × 20
1.143, 1 × 40 1.289, 40 × 1 1.933), locust 4 × 18 (1.075; 1 × 72 1.462, 2 × 36 1.315, 72 × 1 1.799), as in the
campaigns (CH9.1b §1, CH7.6 §1); each case's best split is in its table's "split" column.

### 1.1 Kathleen (node-c11a-037; FMM3D on node-c11a-091)

Ours: build + one evaluation, the faster of launches a and b; FMM3D: the faster build's call at the match (within a factor 10 of the closer build's match), a and b's faster; flagged above 1.1× under either match (docs/helmholtz/tasks/CH9.1c1.md).

| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB (growth, ranks summed) | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | FMM3D GB (peak) | flag |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| w1-10 | w1@10 | ours (avx512) | node | 1e-3 | 2x20 | 0.005469 | 0.000967 | 0.006436 | 0.01 | default, 1e-4 (1.3), 0.007155, 0.000534 | 0.90 | 0.15 | 1 | fastker, 1e-3 (1.6), 0.002668, 0.000486 | 2.41 | 0.44 | 4 | 0.00 | **within** |
| w1-10 | w1@10 | ours (avx512) | node | 1e-6 | 2x20 | 0.005409 | 0.000933 | 0.006342 | 0.01 | default, 1e-4 (1.3), 0.007155, 0.000534 | 0.89 | 0.14 | 1 | fastker, 1e-3 (1.6), 0.002668, 0.000486 | 2.38 | 0.43 | 4 | 0.00 | **within** (= 1e-3) |
| w1-10 | w1@10 | ours (avx512) | node | 1e-8 | 2x20 | 0.005405 | 0.000956 | 0.006361 | 0.02 | default, 1e-4 (1.3), 0.007155, 0.000534 | 0.89 | 0.14 | 1 | fastker, 1e-3 (1.6), 0.002668, 0.000486 | 2.38 | 0.44 | 4 | 0.00 | **within** (= 1e-3) |
| w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.072208 | 0.049683 | 0.122 | 0.21 | fastker, 3e-3 (22.8), 0.414, 0.007657 | 0.29 | 0.12 | 1 | fastker, 3e-3 (22.8), 0.414, 0.007657 | 0.29 | 0.12 | 1 | 0.69 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.096175 | 0.073067 | 0.169 | 0.30 | fastker, 1e-5 (4.1), 0.466, 0.005991 | 0.36 | 0.16 | 1 | fastker, 3e-4 (4.1), 0.432, 0.006357 | 0.39 | 0.17 | 1 | 0.36 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.185 | 0.181 | 0.366 | 0.39 | fastker, 3e-7 (1.2), 0.606, 0.005887 | 0.60 | 0.30 | 1 | fastker, 3e-7 (1.2), 0.606, 0.005887 | 0.60 | 0.30 | 1 | 0.46 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-3 | 40x1 | 0.712 | 1.586 | 2.298 | 16.07 | fastker, 3e-3 (1.6), 31.881, 0.277 | 0.07 | 0.05 | 1 | fastker, 3e-3 (1.6), 31.881, 0.277 | 0.07 | 0.05 | 1 | 26.83 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-6 | 40x1 | 0.952 | 2.248 | 3.200 | 21.09 | fastker, 3e-4 (1.7), 33.414, 0.264 | 0.10 | 0.07 | 1 | fastker, 3e-4 (1.7), 33.414, 0.264 | 0.10 | 0.07 | 1 | 9.44 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-8 | 40x1 | 1.166 | 4.183 | 5.349 | 24.89 | fastker, 3e-9 (10.3), 51.579, 0.228 | 0.10 | 0.08 | 1 | fastker, 3e-7 (10.3), 44.723, 0.225 | 0.12 | 0.09 | 1 | 12.53 |  |
| w2-10 | w2@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.005692 | 0.001843 | 0.007535 | 0.02 | fastker, 1e-3 (1.7), 0.005037, 0.000579 | 1.50 | 0.41 | 2 | fastker, 1e-3 (1.7), 0.005037, 0.000579 | 1.50 | 0.41 | 2 | 0.00 | **closest, within** |
| w2-10 | w2@10 | ours (avx512) | node | 1e-6 | 2x20 | 0.005251 | 0.001934 | 0.007185 | 0.01 | fastker, 1e-3 (1.7), 0.005037, 0.000579 | 1.43 | 0.43 | 2 | fastker, 1e-3 (1.7), 0.005037, 0.000579 | 1.43 | 0.43 | 2 | 0.00 | **closest, within** (= 1e-3) |
| w2-10 | w2@10 | ours (avx512) | node | 1e-8 | 2x20 | 0.005571 | 0.001934 | 0.007505 | 0.01 | fastker, 1e-3 (1.7), 0.005037, 0.000579 | 1.49 | 0.43 | 2 | fastker, 1e-3 (1.7), 0.005037, 0.000579 | 1.49 | 0.43 | 2 | 0.00 | **closest, within** (= 1e-3) |
| w2-100 | w2@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.187 | 0.075422 | 0.262 | 0.44 | fastker, 3e-3 (17.9), 0.559, 0.012843 | 0.47 | 0.14 | 1 | fastker, 3e-3 (17.9), 0.559, 0.012843 | 0.47 | 0.14 | 1 | 0.91 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.147 | 0.113 | 0.260 | 0.45 | fastker, 3e-5 (1.8), 0.756, 0.011663 | 0.34 | 0.15 | 1 | fastker, 3e-4 (1.8), 0.700, 0.011164 | 0.37 | 0.16 | 1 | 0.58 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-8 | 4x10 | 0.245 | 0.296 | 0.541 | 0.83 | fastker, 3e-7 (1.3), 1.138, 0.011017 | 0.48 | 0.26 | 1 | fastker, 3e-7 (1.3), 1.138, 0.011017 | 0.48 | 0.26 | 1 | 0.77 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-3 | 40x1 | 1.231 | 2.350 | 3.581 | 15.28 | fastker, 3e-3 (1.7), 38.281, 0.635 | 0.09 | 0.06 | 1 | fastker, 3e-3 (1.7), 38.281, 0.635 | 0.09 | 0.06 | 1 | 51.21 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-6 | 4x10 | 2.075 | 3.047 | 5.122 | 6.77 | fastker, 3e-4 (5.5), 40.027, 0.528 | 0.13 | 0.08 | 1 | fastker, 3e-4 (5.5), 40.027, 0.528 | 0.13 | 0.08 | 1 | 17.55 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-8 | 4x10 | 2.309 | 5.880 | 8.189 | 9.32 | fastker, 3e-7 (7.2), 55.137, 0.537 | 0.15 | 0.11 | 1 | fastker, 3e-7 (7.2), 55.137, 0.537 | 0.15 | 0.11 | 1 | 22.81 |  |
| w3-10 | w3@10 | ours (avx512) | node | 1e-3 | 1x40 | 0.027934 | 0.004501 | 0.032435 | 0.04 | fastker, 3e-3 (2.9), 0.011495, 0.001984 | 2.82 | 0.47 | 4 | fastker, 3e-3 (2.9), 0.011495, 0.001984 | 2.82 | 0.47 | 4 | 0.01 | **closest, within** |
| w3-10 | w3@10 | ours (avx512) | node | 1e-6 | 1x40 | 0.022285 | 0.008237 | 0.030522 | 0.05 | default, 3e-4 (1.1), 0.036016, 0.001910 | 0.85 | 0.24 | 1 | default, 3e-4 (1.1), 0.036016, 0.001910 | 0.85 | 0.24 | 1 | 0.02 |  |
| w3-10 | w3@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.049903 | 0.004247 | 0.054150 | 0.05 | fastker, 1e-4 (1.6), 0.020912, 0.000961 | 2.59 | 0.21 | 3 | fastker, 1e-4 (1.6), 0.020912, 0.000961 | 2.59 | 0.21 | 3 | 0.00 | **closest, within** |
| w3-100 | w3@100 | ours (avx512) | node | 1e-3 | 40x1 | 1.320 | 2.125 | 3.445 | 10.08 | fastker, 3e-3 (22.8), 7.072, 1.002 | 0.49 | 0.35 | 1 | fastker, 3e-3 (22.8), 7.072, 1.002 | 0.49 | 0.35 | 1 | 15.71 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-6 | 40x1 | 0.494 | 3.696 | 4.190 | 11.03 | fastker, 3e-4 (5.5), 20.112, 0.895 | 0.21 | 0.19 | 1 | fastker, 3e-4 (5.5), 20.112, 0.895 | 0.21 | 0.19 | 1 | 8.95 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-8 | 4x10 | 1.477 | 6.676 | 8.153 | 8.63 | fastker, 3e-7 (1.7), 25.201, 0.892 | 0.32 | 0.27 | 1 | fastker, 3e-7 (1.7), 25.201, 0.892 | 0.32 | 0.27 | 1 | 11.97 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-3 | 4x10 | 0.599 | 1.182 | 1.781 | 2.41 | fastker, 3e-3 (16.2), 3.700, 0.174 | 0.48 | 0.34 | 1 | fastker, 3e-3 (16.2), 3.700, 0.174 | 0.48 | 0.34 | 1 | 6.56 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-6 | 4x10 | 0.495 | 1.414 | 1.909 | 2.34 | fastker, 1e-4 (8.1), 4.505, 0.165 | 0.42 | 0.33 | 1 | fastker, 3e-4 (8.1), 4.396, 0.171 | 0.43 | 0.33 | 1 | 8.11 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-8 | 4x10 | 0.719 | 2.032 | 2.751 | 3.36 | fastker, 3e-7 (1.8), 5.842, 0.168 | 0.47 | 0.36 | 1 | fastker, 3e-7 (1.8), 5.842, 0.168 | 0.47 | 0.36 | 1 | 9.74 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.101 | 0.055103 | 0.156 | 0.27 | fastker, 3e-3 (1.5), 0.159, 0.016504 | 0.98 | 0.39 | 1 | fastker, 3e-3 (1.5), 0.159, 0.016504 | 0.98 | 0.39 | 1 | 0.05 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.066642 | 0.079934 | 0.147 | 0.23 | fastker, 3e-4 (1.1), 0.188, 0.016944 | 0.78 | 0.47 | 1 | fastker, 3e-4 (1.1), 0.188, 0.016944 | 0.78 | 0.47 | 1 | 0.09 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-8 | 2x20 | 0.098106 | 0.147 | 0.245 | 0.29 | fastker, 1e-9 (5.6), 0.400, 0.016331 | 0.61 | 0.38 | 1 | fastker, 1e-8 (5.6), 0.349, 0.016807 | 0.70 | 0.44 | 1 | 0.23 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.142 | 0.034344 | 0.176 | 0.37 | fastker, 1e-3 (1.4), 0.151, 0.023729 | 1.17 | 0.27 | 2 | fastker, 3e-3 (1.4), 0.140, 0.022289 | 1.26 | 0.29 | 2 | 0.14 | **closest, within** |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.075875 | 0.082205 | 0.158 | 0.28 | fastker, 3e-4 (1.3), 0.261, 0.015212 | 0.60 | 0.33 | 1 | fastker, 3e-4 (1.3), 0.261, 0.015212 | 0.60 | 0.33 | 1 | 0.08 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.126 | 0.148 | 0.274 | 0.41 | fastker, 1e-7 (2.1), 0.390, 0.015832 | 0.70 | 0.40 | 1 | fastker, 1e-7 (2.1), 0.390, 0.015832 | 0.70 | 0.40 | 1 | 0.17 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-3 | 1x40 | 0.218 | 0.118 | 0.336 | 0.22 | fastker, 3e-3 (3.2), 0.377, 0.022011 | 0.89 | 0.33 | 1 | fastker, 3e-3 (3.2), 0.377, 0.022011 | 0.89 | 0.33 | 1 | 0.14 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.125 | 0.193 | 0.318 | 0.37 | fastker, 3e-4 (2.3), 0.786, 0.018659 | 0.40 | 0.25 | 1 | fastker, 3e-4 (2.3), 0.786, 0.018659 | 0.40 | 0.25 | 1 | 0.16 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-8 | 2x20 | 0.216 | 0.448 | 0.664 | 0.46 | fastker, 3e-9 (15.9), 1.598, 0.018354 | 0.42 | 0.28 | 1 | fastker, 1e-7 (16.0), 1.331, 0.018382 | 0.50 | 0.34 | 1 | 0.39 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.181 | 0.067904 | 0.249 | 0.41 | fastker, 3e-3 (2.8), 0.422, 0.019194 | 0.59 | 0.17 | 1 | fastker, 3e-3 (2.8), 0.422, 0.019194 | 0.59 | 0.17 | 1 | 0.20 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.125 | 0.148 | 0.273 | 0.37 | fastker, 3e-4 (7.0), 0.878, 0.015010 | 0.31 | 0.17 | 1 | fastker, 3e-4 (7.0), 0.878, 0.015010 | 0.31 | 0.17 | 1 | 0.29 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.193 | 0.341 | 0.534 | 0.74 | fastker, 1e-8 (10.8), 1.928, 0.014990 | 0.28 | 0.18 | 1 | fastker, 3e-7 (10.9), 1.587, 0.014871 | 0.34 | 0.22 | 1 | 0.66 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-3 | 1x1 | 0.467 | 0.911 | 1.378 | 0.08 | fastker, 3e-3 (22.8), 4.567, 0.010295 | 0.30 | 0.20 | 1 | fastker, 3e-3 (22.8), 4.567, 0.010295 | 0.30 | 0.20 | 1 | 0.67 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-6 | 1x1 | 0.711 | 1.287 | 1.998 | 0.10 | fastker, 1e-5 (4.1), 6.054, 0.006925 | 0.33 | 0.21 | 1 | fastker, 3e-4 (4.1), 5.320, 0.006930 | 0.38 | 0.24 | 1 | 0.31 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-8 | 1x1 | 0.691 | 2.987 | 3.678 | 0.22 | fastker, 3e-7 (1.2), 7.757, 0.007063 | 0.47 | 0.39 | 1 | fastker, 3e-7 (1.2), 7.757, 0.007063 | 0.47 | 0.39 | 1 | 0.41 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-3 | 4x10 | 0.087271 | 0.075304 | 0.163 | 0.27 | fastker, 3e-4 (4.5), 0.357, 0.005775 | 0.46 | 0.21 | 1 | fastker, 3e-4 (4.5), 0.357, 0.005775 | 0.46 | 0.21 | 1 | 0.31 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-6 | 4x10 | 0.216 | 0.193 | 0.409 | 0.65 | fastker, 3e-9 (1.4), 0.654, 0.005922 | 0.63 | 0.30 | 1 | fastker, 3e-7 (1.5), 0.543, 0.006091 | 0.75 | 0.36 | 1 | 0.48 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-8 | 1x40 | 0.121 | 0.345 | 0.466 | 0.44 | fastker, 3e-9 (19.8), 0.654, 0.005922 | 0.71 | 0.53 | 1 | fastker, 3e-7 (20.6), 0.543, 0.006091 | 0.86 | 0.64 | 1 | 0.48 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-3 | 4x10 | 0.524 | 0.241 | 0.765 | 0.81 | fastker, 1e-3 (5.6), 2.003, 0.111 | 0.38 | 0.13 | 1 | fastker, 3e-3 (5.6), 1.790, 0.117 | 0.43 | 0.14 | 1 | 1.73 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-6 | 40x1 | 0.299 | 0.680 | 0.979 | 2.28 | fastker, 1e-6 (3.7), 2.697, 0.091294 | 0.36 | 0.26 | 1 | fastker, 1e-5 (3.8), 2.423, 0.091599 | 0.40 | 0.29 | 1 | 1.46 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-8 | 4x10 | 0.415 | 1.085 | 1.500 | 1.80 | fastker, 1e-9 (9.3), 4.939, 0.093369 | 0.30 | 0.22 | 1 | fastker, 1e-9 (9.3), 4.939, 0.093369 | 0.30 | 0.22 | 1 | 2.99 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.071983 | 0.062943 | 0.135 | 0.22 | fastker, 3e-3 (16.3), 0.441, 0.007692 | 0.31 | 0.15 | 1 | fastker, 3e-3 (16.3), 0.441, 0.007692 | 0.31 | 0.15 | 1 | 0.69 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.097361 | 0.078265 | 0.176 | 0.31 | fastker, 3e-4 (1.8), 0.478, 0.005644 | 0.37 | 0.17 | 1 | fastker, 3e-4 (1.8), 0.478, 0.005644 | 0.37 | 0.17 | 1 | 0.34 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.181 | 0.203 | 0.384 | 0.40 | fastker, 3e-7 (1.4), 0.680, 0.005933 | 0.56 | 0.30 | 1 | fastker, 3e-7 (1.4), 0.680, 0.005933 | 0.56 | 0.30 | 1 | 0.46 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.072744 | 0.082164 | 0.155 | 0.23 | fastker, 3e-3 (16.3), 0.442, 0.007430 | 0.35 | 0.19 | 1 | fastker, 3e-3 (16.3), 0.442, 0.007430 | 0.35 | 0.19 | 1 | 0.69 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.097402 | 0.102 | 0.199 | 0.32 | fastker, 3e-4 (1.8), 0.492, 0.006161 | 0.41 | 0.21 | 1 | fastker, 3e-4 (1.8), 0.492, 0.006161 | 0.41 | 0.21 | 1 | 0.34 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.181 | 0.252 | 0.433 | 0.40 | fastker, 3e-7 (1.3), 0.702, 0.005912 | 0.62 | 0.36 | 1 | fastker, 3e-7 (1.3), 0.702, 0.005912 | 0.62 | 0.36 | 1 | 0.46 |  |

Counted once (one run at several ε: the same checksum and matches, marked "= <ε>"): 4 lines left out of the summaries.

- node, ours (avx512): 47 runs; closest gmean 0.44 over 47 (0.07–2.82); within gmean 0.46 over 47 (0.07–2.82); flagged 5: w1-10 1e-3, w2-10 1e-3, w3-10 1e-3, w3-10 1e-8, sphere-10 1e-3
- t1, ours (avx512): 3 runs; closest gmean 0.36 over 3 (0.30–0.47); within gmean 0.38 over 3 (0.30–0.47); flagged 0

### 1.2 locust

Ours: build + one evaluation, the faster of launches a and b; FMM3D: the faster build's call at the match (within a factor 10 of the closer build's match), a and b's faster; flagged above 1.1× under either match (docs/helmholtz/tasks/CH9.1c1.md).

| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB (growth, ranks summed) | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | FMM3D GB (peak) | flag |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| w1-10 | w1@10 | ours (neon) | node | 1e-3 | 4x18 | 0.002180 | 0.001350 | 0.003530 | 0.04 | default, 1e-4 (1.3), 0.005168, 0.000377 | 0.68 | 0.28 | 1 | fastker, 1e-3 (1.7), 0.004250, 0.000353 | 0.83 | 0.35 | 1 | 0.01 |  |
| w1-10 | w1@10 | ours (neon) | node | 1e-6 | 4x18 | 0.002107 | 0.001460 | 0.003567 | 0.04 | default, 1e-4 (1.3), 0.005168, 0.000377 | 0.69 | 0.30 | 1 | fastker, 1e-3 (1.7), 0.004250, 0.000353 | 0.84 | 0.37 | 1 | 0.01 | (= 1e-3) |
| w1-10 | w1@10 | ours (neon) | node | 1e-8 | 4x18 | 0.002176 | 0.001409 | 0.003585 | 0.04 | default, 1e-4 (1.3), 0.005168, 0.000377 | 0.69 | 0.29 | 1 | fastker, 1e-3 (1.7), 0.004250, 0.000353 | 0.84 | 0.36 | 1 | 0.01 | (= 1e-3) |
| w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.042473 | 0.027541 | 0.070014 | 0.27 | fastker, 3e-3 (22.7), 0.287, 0.005662 | 0.24 | 0.10 | 1 | fastker, 3e-3 (22.7), 0.287, 0.005662 | 0.24 | 0.10 | 1 | 0.69 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.068155 | 0.033358 | 0.102 | 0.38 | default, 1e-5 (3.6), 0.377, 0.006075 | 0.27 | 0.09 | 1 | default, 3e-4 (3.6), 0.328, 0.006439 | 0.31 | 0.10 | 1 | 1.38 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-8 | 1x72 | 0.085026 | 0.088583 | 0.174 | 0.57 | fastker, 3e-7 (1.2), 0.605, 0.004015 | 0.29 | 0.15 | 1 | fastker, 3e-7 (1.2), 0.605, 0.004015 | 0.29 | 0.15 | 1 | 0.47 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-3 | 72x1 | 0.481 | 0.679 | 1.160 | 27.23 | fastker, 3e-3 (1.6), 14.369, 0.127 | 0.08 | 0.05 | 1 | fastker, 3e-3 (1.6), 14.369, 0.127 | 0.08 | 0.05 | 1 | 27.00 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-6 | 72x1 | 0.713 | 1.109 | 1.822 | 37.23 | default, 3e-4 (2.8), 18.951, 0.132 | 0.10 | 0.06 | 1 | default, 3e-4 (2.8), 18.951, 0.132 | 0.10 | 0.06 | 1 | 47.82 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-8 | 4x18 | 0.886 | 1.814 | 2.700 | 8.60 | fastker, 3e-9 (10.3), 25.795, 0.106 | 0.10 | 0.07 | 1 | fastker, 3e-7 (10.3), 23.138, 0.107 | 0.12 | 0.08 | 1 | 12.81 |  |
| w2-10 | w2@10 | ours (neon) | node | 1e-3 | 4x18 | 0.004048 | 0.002683 | 0.006731 | 0.04 | default, 1e-3 (1.8), 0.010174, 0.001285 | 0.66 | 0.30 | 1 | default, 3e-3 (1.8), 0.009047, 0.001247 | 0.74 | 0.34 | 1 | 0.02 |  |
| w2-10 | w2@10 | ours (neon) | node | 1e-6 | 1x72 | 0.015045 | 0.006213 | 0.021258 | 0.07 | default, 3e-4 (1.7), 0.017301, 0.001004 | 1.23 | 0.38 | 2 | default, 1e-7 (44925124.8), 0.014812, 0.000392 | 1.44 | 0.43 | 2 | 0.02 | **closest, within** |
| w2-10 | w2@10 | ours (neon) | node | 1e-8 | 4x18 | 0.002270 | 0.003617 | 0.005887 | 0.04 | fastker, 1e-3 (1.7), 0.009922, 0.000391 | 0.59 | 0.38 | 1 | fastker, 1e-3 (1.7), 0.009922, 0.000391 | 0.59 | 0.38 | 1 | 0.01 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-3 | 72x1 | 0.054123 | 0.039225 | 0.093348 | 3.19 | fastker, 3e-3 (16.7), 0.481, 0.008645 | 0.19 | 0.08 | 1 | fastker, 3e-3 (16.7), 0.481, 0.008645 | 0.19 | 0.08 | 1 | 0.93 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-6 | 4x18 | 0.085390 | 0.053582 | 0.139 | 0.59 | default, 1e-4 (1.8), 0.722, 0.010337 | 0.19 | 0.08 | 1 | default, 3e-4 (1.8), 0.677, 0.010500 | 0.21 | 0.08 | 1 | 2.73 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-8 | 4x18 | 0.131 | 0.137 | 0.268 | 1.03 | fastker, 3e-7 (1.3), 1.101, 0.007647 | 0.24 | 0.13 | 1 | fastker, 3e-7 (1.3), 1.101, 0.007647 | 0.24 | 0.13 | 1 | 0.78 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-3 | 72x1 | 0.528 | 0.988 | 1.516 | 24.78 | fastker, 3e-3 (1.7), 18.010, 0.272 | 0.08 | 0.06 | 1 | fastker, 3e-3 (1.7), 18.010, 0.272 | 0.08 | 0.06 | 1 | 51.38 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-6 | 72x1 | 0.748 | 1.621 | 2.369 | 34.93 | fastker, 3e-4 (5.7), 27.006, 0.231 | 0.09 | 0.06 | 1 | fastker, 3e-4 (5.7), 27.006, 0.231 | 0.09 | 0.06 | 1 | 17.75 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-8 | 4x18 | 1.244 | 2.869 | 4.113 | 10.98 | fastker, 3e-7 (7.2), 32.921, 0.230 | 0.12 | 0.09 | 1 | fastker, 3e-7 (7.2), 32.921, 0.230 | 0.12 | 0.09 | 1 | 23.07 |  |
| w3-10 | w3@10 | ours (neon) | node | 1e-3 | 1x72 | 0.013097 | 0.003247 | 0.016344 | 0.07 | fastker, 3e-3 (2.9), 0.009505, 0.001183 | 1.72 | 0.39 | 3 | fastker, 3e-3 (2.9), 0.009505, 0.001183 | 1.72 | 0.39 | 3 | 0.02 | **closest, within** |
| w3-10 | w3@10 | ours (neon) | node | 1e-6 | 1x72 | 0.013851 | 0.003550 | 0.017401 | 0.07 | default, 3e-4 (1.1), 0.014604, 0.001147 | 1.19 | 0.26 | 2 | default, 3e-4 (1.1), 0.014604, 0.001147 | 1.19 | 0.26 | 2 | 0.02 | **closest, within** |
| w3-10 | w3@10 | ours (neon) | node | 1e-8 | 1x72 | 0.018614 | 0.005517 | 0.024131 | 0.12 | default, 3e-9 (7.9), 0.040198, 0.001174 | 0.60 | 0.14 | 1 | default, 1e-8 (8.0), 0.036998, 0.001201 | 0.65 | 0.15 | 1 | 0.05 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-3 | 72x1 | 0.485 | 2.353 | 2.838 | 19.53 | fastker, 3e-3 (22.8), 7.802, 0.585 | 0.36 | 0.33 | 1 | fastker, 3e-3 (22.8), 7.802, 0.585 | 0.36 | 0.33 | 1 | 15.73 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-6 | 72x1 | 0.431 | 3.145 | 3.576 | 23.79 | default, 3e-4 (5.4), 10.815, 0.584 | 0.33 | 0.31 | 1 | default, 3e-4 (5.4), 10.815, 0.584 | 0.33 | 0.31 | 1 | 21.94 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-8 | 4x18 | 0.989 | 3.141 | 4.130 | 8.78 | default, 3e-7 (1.7), 12.852, 0.591 | 0.32 | 0.26 | 1 | default, 3e-7 (1.7), 12.852, 0.591 | 0.32 | 0.26 | 1 | 29.77 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-3 | 4x18 | 0.453 | 0.559 | 1.012 | 4.61 | default, 3e-3 (16.2), 3.349, 0.138 | 0.30 | 0.17 | 1 | default, 3e-3 (16.2), 3.349, 0.138 | 0.30 | 0.17 | 1 | 49.36 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-6 | 4x18 | 0.463 | 0.642 | 1.105 | 4.94 | fastker, 1e-4 (5.8), 4.507, 0.114 | 0.25 | 0.15 | 1 | fastker, 3e-4 (5.8), 4.453, 0.114 | 0.25 | 0.15 | 1 | 8.16 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-8 | 4x18 | 0.399 | 1.264 | 1.663 | 3.56 | fastker, 3e-7 (1.8), 5.015, 0.115 | 0.33 | 0.26 | 1 | fastker, 3e-7 (1.8), 5.015, 0.115 | 0.33 | 0.26 | 1 | 9.80 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.095365 | 0.028283 | 0.124 | 0.40 | default, 3e-3 (1.5), 0.086931, 0.014285 | 1.42 | 0.39 | 2 | default, 3e-3 (1.5), 0.086931, 0.014285 | 1.42 | 0.39 | 2 | 0.25 | **closest, within** |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.060618 | 0.047779 | 0.108 | 0.59 | fastker, 3e-4 (1.5), 0.238, 0.010998 | 0.46 | 0.21 | 1 | fastker, 3e-4 (1.5), 0.238, 0.010998 | 0.46 | 0.21 | 1 | 0.10 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.046373 | 0.094188 | 0.141 | 0.49 | fastker, 1e-9 (5.6), 0.321, 0.012422 | 0.44 | 0.31 | 1 | fastker, 1e-8 (5.6), 0.300, 0.011238 | 0.47 | 0.33 | 1 | 0.25 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.073725 | 0.025065 | 0.098790 | 0.29 | fastker, 1e-3 (1.7), 0.125, 0.012882 | 0.79 | 0.22 | 1 | fastker, 3e-3 (1.7), 0.120, 0.014382 | 0.82 | 0.24 | 1 | 0.14 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.054636 | 0.044349 | 0.098985 | 0.42 | default, 3e-4 (1.8), 0.187, 0.013565 | 0.53 | 0.26 | 1 | default, 3e-4 (1.8), 0.187, 0.013565 | 0.53 | 0.26 | 1 | 0.30 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.053879 | 0.074947 | 0.129 | 0.58 | default, 1e-7 (2.1), 0.482, 0.012619 | 0.27 | 0.16 | 1 | default, 1e-7 (2.1), 0.482, 0.012619 | 0.27 | 0.16 | 1 | 0.57 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-3 | 1x72 | 0.148 | 0.070073 | 0.218 | 0.25 | fastker, 3e-3 (3.1), 0.269, 0.015838 | 0.81 | 0.28 | 1 | fastker, 3e-3 (3.1), 0.269, 0.015838 | 0.81 | 0.28 | 1 | 0.14 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.074721 | 0.091361 | 0.166 | 0.48 | default, 3e-4 (2.0), 0.515, 0.016506 | 0.32 | 0.18 | 1 | default, 3e-4 (2.0), 0.515, 0.016506 | 0.32 | 0.18 | 1 | 0.42 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.080152 | 0.228 | 0.308 | 0.84 | default, 3e-8 (18.1), 1.398, 0.015270 | 0.22 | 0.16 | 1 | default, 1e-7 (18.3), 1.351, 0.014822 | 0.23 | 0.17 | 1 | 0.74 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.107 | 0.050263 | 0.157 | 0.41 | fastker, 3e-3 (2.7), 0.304, 0.012950 | 0.52 | 0.17 | 1 | fastker, 3e-3 (2.7), 0.304, 0.012950 | 0.52 | 0.17 | 1 | 0.21 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.075648 | 0.070374 | 0.146 | 0.49 | default, 3e-4 (2.9), 0.553, 0.013546 | 0.26 | 0.13 | 1 | default, 3e-4 (2.9), 0.553, 0.013546 | 0.26 | 0.13 | 1 | 0.63 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.083181 | 0.155 | 0.238 | 0.85 | default, 1e-8 (11.1), 1.589, 0.012356 | 0.15 | 0.10 | 1 | default, 3e-7 (11.4), 1.301, 0.012170 | 0.18 | 0.12 | 1 | 1.11 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-3 | 4x18 | 0.064482 | 0.038791 | 0.103 | 0.36 | default, 3e-4 (5.1), 0.289, 0.005712 | 0.36 | 0.14 | 1 | default, 3e-4 (5.1), 0.289, 0.005712 | 0.36 | 0.14 | 1 | 1.24 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-6 | 1x72 | 0.106 | 0.109 | 0.215 | 0.64 | fastker, 3e-9 (1.4), 0.638, 0.004129 | 0.34 | 0.17 | 1 | fastker, 3e-7 (1.5), 0.587, 0.004356 | 0.37 | 0.19 | 1 | 0.49 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-8 | 1x72 | 0.074272 | 0.098609 | 0.173 | 0.60 | fastker, 3e-9 (19.5), 0.638, 0.004129 | 0.27 | 0.16 | 1 | fastker, 3e-7 (20.3), 0.587, 0.004356 | 0.29 | 0.17 | 1 | 0.49 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-3 | 4x18 | 0.354 | 0.162 | 0.516 | 0.83 | fastker, 1e-3 (5.2), 1.145, 0.062145 | 0.45 | 0.15 | 1 | fastker, 3e-3 (5.2), 1.061, 0.062102 | 0.49 | 0.16 | 1 | 1.74 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-6 | 72x1 | 0.159 | 0.324 | 0.483 | 4.54 | fastker, 1e-6 (3.3), 2.094, 0.051341 | 0.23 | 0.16 | 1 | fastker, 1e-5 (3.5), 1.988, 0.053862 | 0.24 | 0.17 | 1 | 1.49 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-8 | 4x18 | 0.275 | 0.546 | 0.821 | 1.90 | fastker, 1e-9 (7.8), 3.007, 0.051735 | 0.27 | 0.18 | 1 | fastker, 1e-9 (7.8), 3.007, 0.051735 | 0.27 | 0.18 | 1 | 3.06 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.042363 | 0.035336 | 0.077699 | 0.28 | fastker, 3e-3 (16.1), 0.314, 0.005499 | 0.25 | 0.11 | 1 | fastker, 3e-3 (16.1), 0.314, 0.005499 | 0.25 | 0.11 | 1 | 0.69 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.069136 | 0.040178 | 0.109 | 0.40 | default, 3e-4 (1.6), 0.336, 0.006194 | 0.33 | 0.12 | 1 | default, 3e-4 (1.6), 0.336, 0.006194 | 0.33 | 0.12 | 1 | 1.33 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 1x72 | 0.086650 | 0.106 | 0.193 | 0.57 | default, 3e-7 (1.3), 0.670, 0.005592 | 0.29 | 0.16 | 1 | default, 3e-7 (1.3), 0.670, 0.005592 | 0.29 | 0.16 | 1 | 1.33 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.041649 | 0.053737 | 0.095386 | 0.29 | fastker, 3e-3 (16.1), 0.335, 0.005651 | 0.28 | 0.16 | 1 | fastker, 3e-3 (16.1), 0.335, 0.005651 | 0.28 | 0.16 | 1 | 0.70 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.069562 | 0.058189 | 0.128 | 0.41 | default, 3e-4 (1.6), 0.347, 0.005968 | 0.37 | 0.17 | 1 | default, 3e-4 (1.6), 0.347, 0.005968 | 0.37 | 0.17 | 1 | 1.33 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 1x72 | 0.086113 | 0.154 | 0.240 | 0.58 | default, 3e-7 (1.3), 0.692, 0.005543 | 0.35 | 0.22 | 1 | default, 3e-7 (1.3), 0.692, 0.005543 | 0.35 | 0.22 | 1 | 1.32 |  |

Counted once (one run at several ε: the same checksum and matches, marked "= <ε>"): 2 lines left out of the summaries.

- node, ours (neon): 49 runs; closest gmean 0.33 over 49 (0.08–1.72); within gmean 0.34 over 49 (0.08–1.72); flagged 4: w2-10 1e-6, w3-10 1e-3, w3-10 1e-6, cube-10 1e-3

### 1.3 The rerun beside the campaigns (B38)

`ch9-1c-tables.py versus <campaign> <rerun>`: ours at each's best split. Kathleen's campaign at `main` 54868f68 (the
dipole rows at 26f00e29) under `MultipoleBuffers::PerLevel` and the 4 GiB cap, locust's at dd7dc6e9; the rerun at
94e4059f. The kD = 10 rows' old times were printed to the millisecond, so their ratios carry that rounding.

| machine | cases | build + evaluation, new ÷ old: gmean (range) | evaluation: gmean (range) | checksums differ |
| --- | ---: | --- | --- | --- |
| Kathleen | 54 | 0.983 (0.87–1.59) | 0.960 (0.61–1.10) | 6: `dp-w1-100`, `cd-w1-100` at every ε (CH9.0c3's batched dipole P2M) |
| locust | 51 | 1.025 (0.84–1.20) | 1.007 (0.81–1.46) | 0 |

The dipole rows gained 5–12 % on Kathleen on build + evaluation, 7–20 % on the evaluation (CH9.0c3); the largest single move, W3 at kD = 10 and 10⁻⁸ on Kathleen (0.034 →
0.054 s, its build), is a run of milliseconds read once per launch on another node, and is flagged under both readings.

<details><summary>Kathleen, per case</summary>

| row | code | kind | ε | old split | old s | new split | new s | new ÷ old | old evaluate s | new evaluate s | new ÷ old evaluate | checksums |
| --- | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| cd-w1-100 | ours (avx512) | node | 1e-3 | 4x10 | 0.168 | 4x10 | 0.155 | 0.92 | 0.092000 | 0.082164 | 0.89 | differ |
| cd-w1-100 | ours (avx512) | node | 1e-6 | 4x10 | 0.227 | 4x10 | 0.199 | 0.88 | 0.125 | 0.102 | 0.82 | differ |
| cd-w1-100 | ours (avx512) | node | 1e-8 | 1x40 | 0.458 | 1x40 | 0.433 | 0.95 | 0.308 | 0.252 | 0.82 | differ |
| ck-w1-10 | ours (avx512) | node | 1e-3 | 4x10 | 0.168 | 4x10 | 0.163 | 0.97 | 0.075000 | 0.075304 | 1.00 | same |
| ck-w1-10 | ours (avx512) | node | 1e-6 | 1x40 | 0.348 | 4x10 | 0.409 | 1.18 | 0.202 | 0.193 | 0.96 | same |
| ck-w1-10 | ours (avx512) | node | 1e-8 | 1x40 | 0.453 | 1x40 | 0.466 | 1.03 | 0.335 | 0.345 | 1.03 | same |
| clus-10 | ours (avx512) | node | 1e-3 | 4x10 | 0.260 | 4x10 | 0.249 | 0.96 | 0.067000 | 0.067904 | 1.01 | same |
| clus-10 | ours (avx512) | node | 1e-6 | 4x10 | 0.286 | 4x10 | 0.273 | 0.95 | 0.146 | 0.148 | 1.01 | same |
| clus-10 | ours (avx512) | node | 1e-8 | 4x10 | 0.524 | 4x10 | 0.534 | 1.02 | 0.335 | 0.341 | 1.02 | same |
| cube-10 | ours (avx512) | node | 1e-3 | 4x10 | 0.162 | 4x10 | 0.156 | 0.96 | 0.057000 | 0.055103 | 0.97 | same |
| cube-10 | ours (avx512) | node | 1e-6 | 4x10 | 0.150 | 4x10 | 0.147 | 0.98 | 0.083000 | 0.079934 | 0.96 | same |
| cube-10 | ours (avx512) | node | 1e-8 | 2x20 | 0.248 | 2x20 | 0.245 | 0.99 | 0.144 | 0.147 | 1.02 | same |
| dp-w1-100 | ours (avx512) | node | 1e-3 | 4x10 | 0.146 | 4x10 | 0.135 | 0.92 | 0.068000 | 0.062943 | 0.93 | differ |
| dp-w1-100 | ours (avx512) | node | 1e-6 | 4x10 | 0.200 | 4x10 | 0.176 | 0.88 | 0.098000 | 0.078265 | 0.80 | differ |
| dp-w1-100 | ours (avx512) | node | 1e-8 | 4x10 | 0.423 | 1x40 | 0.384 | 0.91 | 0.228 | 0.203 | 0.89 | differ |
| plum-10 | ours (avx512) | node | 1e-3 | 1x40 | 0.333 | 1x40 | 0.336 | 1.01 | 0.119 | 0.118 | 0.99 | same |
| plum-10 | ours (avx512) | node | 1e-6 | 4x10 | 0.320 | 4x10 | 0.318 | 0.99 | 0.190 | 0.193 | 1.02 | same |
| plum-10 | ours (avx512) | node | 1e-8 | 1x40 | 0.631 | 2x20 | 0.664 | 1.05 | 0.459 | 0.448 | 0.98 | same |
| sphere-10 | ours (avx512) | node | 1e-3 | 4x10 | 0.183 | 4x10 | 0.176 | 0.96 | 0.034000 | 0.034344 | 1.01 | same |
| sphere-10 | ours (avx512) | node | 1e-6 | 4x10 | 0.168 | 4x10 | 0.158 | 0.94 | 0.085000 | 0.082205 | 0.97 | same |
| sphere-10 | ours (avx512) | node | 1e-8 | 4x10 | 0.264 | 4x10 | 0.274 | 1.04 | 0.152 | 0.148 | 0.97 | same |
| t1-w1-100 | ours (avx512) | t1 | 1e-3 | 1x1 | 1.353 | 1x1 | 1.378 | 1.02 | 0.886 | 0.911 | 1.03 | same |
| t1-w1-100 | ours (avx512) | t1 | 1e-6 | 1x1 | 1.951 | 1x1 | 1.998 | 1.02 | 1.238 | 1.287 | 1.04 | same |
| t1-w1-100 | ours (avx512) | t1 | 1e-8 | 1x1 | 3.597 | 1x1 | 3.678 | 1.02 | 2.883 | 2.987 | 1.04 | same |
| w1-10 | ours (avx512) | node | 1e-3 | 4x10 | 0.007000 | 2x20 | 0.006436 | 0.92 | 0.001000 | 0.000967 | 0.97 | same |
| w1-10 | ours (avx512) | node | 1e-6 | 4x10 | 0.007000 | 2x20 | 0.006342 | 0.91 | 0.001000 | 0.000933 | 0.93 | same |
| w1-10 | ours (avx512) | node | 1e-8 | 2x20 | 0.007000 | 2x20 | 0.006361 | 0.91 | 0.001000 | 0.000956 | 0.96 | same |
| w1-100 | ours (avx512) | node | 1e-3 | 4x10 | 0.128 | 4x10 | 0.122 | 0.95 | 0.050000 | 0.049683 | 0.99 | same |
| w1-100 | ours (avx512) | node | 1e-6 | 4x10 | 0.178 | 4x10 | 0.169 | 0.95 | 0.076000 | 0.073067 | 0.96 | same |
| w1-100 | ours (avx512) | node | 1e-8 | 1x40 | 0.340 | 1x40 | 0.366 | 1.08 | 0.188 | 0.181 | 0.96 | same |
| w1-500 | ours (avx512) | node | 1e-3 | 40x1 | 2.342 | 40x1 | 2.298 | 0.98 | 1.583 | 1.586 | 1.00 | same |
| w1-500 | ours (avx512) | node | 1e-6 | 40x1 | 3.222 | 40x1 | 3.200 | 0.99 | 2.226 | 2.248 | 1.01 | same |
| w1-500 | ours (avx512) | node | 1e-8 | 40x1 | 5.339 | 40x1 | 5.349 | 1.00 | 4.017 | 4.183 | 1.04 | same |
| w2-10 | ours (avx512) | node | 1e-3 | 4x10 | 0.008000 | 4x10 | 0.007535 | 0.94 | 0.002000 | 0.001843 | 0.92 | same |
| w2-10 | ours (avx512) | node | 1e-6 | 2x20 | 0.008000 | 2x20 | 0.007185 | 0.90 | 0.002000 | 0.001934 | 0.97 | same |
| w2-10 | ours (avx512) | node | 1e-8 | 2x20 | 0.008000 | 2x20 | 0.007505 | 0.94 | 0.002000 | 0.001934 | 0.97 | same |
| w2-100 | ours (avx512) | node | 1e-3 | 4x10 | 0.275 | 4x10 | 0.262 | 0.95 | 0.079000 | 0.075422 | 0.95 | same |
| w2-100 | ours (avx512) | node | 1e-6 | 4x10 | 0.274 | 4x10 | 0.260 | 0.95 | 0.117 | 0.113 | 0.97 | same |
| w2-100 | ours (avx512) | node | 1e-8 | 4x10 | 0.530 | 4x10 | 0.541 | 1.02 | 0.297 | 0.296 | 1.00 | same |
| w2-500 | ours (avx512) | node | 1e-3 | 40x1 | 3.555 | 40x1 | 3.581 | 1.01 | 2.309 | 2.350 | 1.02 | same |
| w2-500 | ours (avx512) | node | 1e-6 | 40x1 | 5.239 | 4x10 | 5.122 | 0.98 | 4.010 | 3.047 | 0.76 | same |
| w2-500 | ours (avx512) | node | 1e-8 | 4x10 | 8.386 | 4x10 | 8.189 | 0.98 | 5.677 | 5.880 | 1.04 | same |
| w3-10 | ours (avx512) | node | 1e-3 | 1x40 | 0.031000 | 1x40 | 0.032435 | 1.05 | 0.005000 | 0.004501 | 0.90 | same |
| w3-10 | ours (avx512) | node | 1e-6 | 1x40 | 0.031000 | 1x40 | 0.030522 | 0.98 | 0.010000 | 0.008237 | 0.82 | same |
| w3-10 | ours (avx512) | node | 1e-8 | 1x40 | 0.034000 | 4x10 | 0.054150 | 1.59 | 0.007000 | 0.004247 | 0.61 | same |
| w3-100 | ours (avx512) | node | 1e-3 | 40x1 | 3.318 | 40x1 | 3.445 | 1.04 | 2.133 | 2.125 | 1.00 | same |
| w3-100 | ours (avx512) | node | 1e-6 | 40x1 | 4.226 | 40x1 | 4.190 | 0.99 | 3.703 | 3.696 | 1.00 | same |
| w3-100 | ours (avx512) | node | 1e-8 | 4x10 | 8.365 | 4x10 | 8.153 | 0.97 | 6.642 | 6.676 | 1.01 | same |
| w3u-200 | ours (avx512) | node | 1e-3 | 4x10 | 1.832 | 4x10 | 1.781 | 0.97 | 1.179 | 1.182 | 1.00 | same |
| w3u-200 | ours (avx512) | node | 1e-6 | 4x10 | 1.957 | 4x10 | 1.909 | 0.98 | 1.404 | 1.414 | 1.01 | same |
| w3u-200 | ours (avx512) | node | 1e-8 | 4x10 | 2.786 | 4x10 | 2.751 | 0.99 | 2.035 | 2.032 | 1.00 | same |
| yk-w1-10 | ours (avx512) | node | 1e-3 | 4x10 | 0.882 | 4x10 | 0.765 | 0.87 | 0.235 | 0.241 | 1.03 | same |
| yk-w1-10 | ours (avx512) | node | 1e-6 | 40x1 | 0.937 | 40x1 | 0.979 | 1.04 | 0.620 | 0.680 | 1.10 | same |
| yk-w1-10 | ours (avx512) | node | 1e-8 | 4x10 | 1.639 | 4x10 | 1.500 | 0.92 | 1.079 | 1.085 | 1.01 | same |

- new ÷ old: build + evaluation gmean 0.983 over 54 (0.87–1.59); evaluation gmean 0.960 (0.61–1.10)
- checksums differ: 6: cd-w1-100 node 1e-3, cd-w1-100 node 1e-6, cd-w1-100 node 1e-8, dp-w1-100 node 1e-3, dp-w1-100 node 1e-6, dp-w1-100 node 1e-8
- in one out-dir only: 0

</details>

<details><summary>locust, per case</summary>

| row | code | kind | ε | old split | old s | new split | new s | new ÷ old | old evaluate s | new evaluate s | new ÷ old evaluate | checksums |
| --- | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| cd-w1-100 | ours (neon) | node | 1e-3 | 4x18 | 0.093000 | 4x18 | 0.095386 | 1.03 | 0.052000 | 0.053737 | 1.03 | same |
| cd-w1-100 | ours (neon) | node | 1e-6 | 4x18 | 0.129 | 4x18 | 0.128 | 0.99 | 0.060000 | 0.058189 | 0.97 | same |
| cd-w1-100 | ours (neon) | node | 1e-8 | 1x72 | 0.241 | 1x72 | 0.240 | 1.00 | 0.157 | 0.154 | 0.98 | same |
| ck-w1-10 | ours (neon) | node | 1e-3 | 4x18 | 0.103 | 4x18 | 0.103 | 1.00 | 0.039000 | 0.038791 | 0.99 | same |
| ck-w1-10 | ours (neon) | node | 1e-6 | 1x72 | 0.196 | 1x72 | 0.215 | 1.10 | 0.110 | 0.109 | 0.99 | same |
| ck-w1-10 | ours (neon) | node | 1e-8 | 1x72 | 0.173 | 1x72 | 0.173 | 1.00 | 0.101 | 0.098609 | 0.98 | same |
| clus-10 | ours (neon) | node | 1e-3 | 4x18 | 0.149 | 4x18 | 0.157 | 1.06 | 0.049000 | 0.050263 | 1.03 | same |
| clus-10 | ours (neon) | node | 1e-6 | 4x18 | 0.144 | 4x18 | 0.146 | 1.01 | 0.070000 | 0.070374 | 1.01 | same |
| clus-10 | ours (neon) | node | 1e-8 | 4x18 | 0.234 | 4x18 | 0.238 | 1.02 | 0.152 | 0.155 | 1.02 | same |
| cube-10 | ours (neon) | node | 1e-3 | 4x18 | 0.116 | 4x18 | 0.124 | 1.07 | 0.028000 | 0.028283 | 1.01 | same |
| cube-10 | ours (neon) | node | 1e-6 | 4x18 | 0.106 | 4x18 | 0.108 | 1.02 | 0.048000 | 0.047779 | 1.00 | same |
| cube-10 | ours (neon) | node | 1e-8 | 4x18 | 0.139 | 4x18 | 0.141 | 1.01 | 0.093000 | 0.094188 | 1.01 | same |
| dp-w1-100 | ours (neon) | node | 1e-3 | 4x18 | 0.076000 | 4x18 | 0.077699 | 1.02 | 0.035000 | 0.035336 | 1.01 | same |
| dp-w1-100 | ours (neon) | node | 1e-6 | 4x18 | 0.109 | 4x18 | 0.109 | 1.00 | 0.040000 | 0.040178 | 1.00 | same |
| dp-w1-100 | ours (neon) | node | 1e-8 | 1x72 | 0.191 | 1x72 | 0.193 | 1.01 | 0.108 | 0.106 | 0.98 | same |
| plum-10 | ours (neon) | node | 1e-3 | 1x72 | 0.217 | 1x72 | 0.218 | 1.00 | 0.071000 | 0.070073 | 0.99 | same |
| plum-10 | ours (neon) | node | 1e-6 | 4x18 | 0.164 | 4x18 | 0.166 | 1.01 | 0.091000 | 0.091361 | 1.00 | same |
| plum-10 | ours (neon) | node | 1e-8 | 4x18 | 0.302 | 4x18 | 0.308 | 1.02 | 0.225 | 0.228 | 1.01 | same |
| sphere-10 | ours (neon) | node | 1e-3 | 4x18 | 0.094000 | 4x18 | 0.098790 | 1.05 | 0.025000 | 0.025065 | 1.00 | same |
| sphere-10 | ours (neon) | node | 1e-6 | 4x18 | 0.098000 | 4x18 | 0.098985 | 1.01 | 0.044000 | 0.044349 | 1.01 | same |
| sphere-10 | ours (neon) | node | 1e-8 | 4x18 | 0.129 | 4x18 | 0.129 | 1.00 | 0.076000 | 0.074947 | 0.99 | same |
| w1-10 | ours (neon) | node | 1e-3 | 4x18 | 0.003000 | 4x18 | 0.003530 | 1.18 | 0.001000 | 0.001350 | 1.35 | same |
| w1-10 | ours (neon) | node | 1e-6 | 4x18 | 0.003000 | 4x18 | 0.003567 | 1.19 | 0.001000 | 0.001460 | 1.46 | same |
| w1-10 | ours (neon) | node | 1e-8 | 4x18 | 0.003000 | 4x18 | 0.003585 | 1.20 | 0.001000 | 0.001409 | 1.41 | same |
| w1-100 | ours (neon) | node | 1e-3 | 4x18 | 0.070000 | 4x18 | 0.070014 | 1.00 | 0.029000 | 0.027541 | 0.95 | same |
| w1-100 | ours (neon) | node | 1e-6 | 4x18 | 0.102 | 4x18 | 0.102 | 1.00 | 0.034000 | 0.033358 | 0.98 | same |
| w1-100 | ours (neon) | node | 1e-8 | 1x72 | 0.173 | 1x72 | 0.174 | 1.00 | 0.089000 | 0.088583 | 1.00 | same |
| w1-500 | ours (neon) | node | 1e-3 | 72x1 | 1.089 | 72x1 | 1.160 | 1.07 | 0.679 | 0.679 | 1.00 | same |
| w1-500 | ours (neon) | node | 1e-6 | 72x1 | 1.718 | 72x1 | 1.822 | 1.06 | 1.113 | 1.109 | 1.00 | same |
| w1-500 | ours (neon) | node | 1e-8 | 4x18 | 2.676 | 4x18 | 2.700 | 1.01 | 1.837 | 1.814 | 0.99 | same |
| w2-10 | ours (neon) | node | 1e-3 | 4x18 | 0.007000 | 4x18 | 0.006731 | 0.96 | 0.003000 | 0.002683 | 0.89 | same |
| w2-10 | ours (neon) | node | 1e-6 | 1x72 | 0.021000 | 1x72 | 0.021258 | 1.01 | 0.006000 | 0.006213 | 1.04 | same |
| w2-10 | ours (neon) | node | 1e-8 | 4x18 | 0.007000 | 4x18 | 0.005887 | 0.84 | 0.004000 | 0.003617 | 0.90 | same |
| w2-100 | ours (neon) | node | 1e-3 | 72x1 | 0.088000 | 72x1 | 0.093348 | 1.06 | 0.039000 | 0.039225 | 1.01 | same |
| w2-100 | ours (neon) | node | 1e-6 | 4x18 | 0.135 | 4x18 | 0.139 | 1.03 | 0.054000 | 0.053582 | 0.99 | same |
| w2-100 | ours (neon) | node | 1e-8 | 4x18 | 0.245 | 4x18 | 0.268 | 1.09 | 0.139 | 0.137 | 0.99 | same |
| w2-500 | ours (neon) | node | 1e-3 | 72x1 | 1.493 | 72x1 | 1.516 | 1.02 | 0.999 | 0.988 | 0.99 | same |
| w2-500 | ours (neon) | node | 1e-6 | 72x1 | 2.274 | 72x1 | 2.369 | 1.04 | 1.626 | 1.621 | 1.00 | same |
| w2-500 | ours (neon) | node | 1e-8 | 4x18 | 4.091 | 4x18 | 4.113 | 1.01 | 2.894 | 2.869 | 0.99 | same |
| w3-10 | ours (neon) | node | 1e-3 | 1x72 | 0.017000 | 1x72 | 0.016344 | 0.96 | 0.004000 | 0.003247 | 0.81 | same |
| w3-10 | ours (neon) | node | 1e-6 | 1x72 | 0.017000 | 1x72 | 0.017401 | 1.02 | 0.004000 | 0.003550 | 0.89 | same |
| w3-10 | ours (neon) | node | 1e-8 | 1x72 | 0.024000 | 1x72 | 0.024131 | 1.01 | 0.006000 | 0.005517 | 0.92 | same |
| w3-100 | ours (neon) | node | 1e-3 | 72x1 | 2.745 | 72x1 | 2.838 | 1.03 | 2.348 | 2.353 | 1.00 | same |
| w3-100 | ours (neon) | node | 1e-6 | 72x1 | 3.457 | 72x1 | 3.576 | 1.03 | 3.124 | 3.145 | 1.01 | same |
| w3-100 | ours (neon) | node | 1e-8 | 4x18 | 4.132 | 4x18 | 4.130 | 1.00 | 3.139 | 3.141 | 1.00 | same |
| w3u-200 | ours (neon) | node | 1e-3 | 4x18 | 1.001 | 4x18 | 1.012 | 1.01 | 0.554 | 0.559 | 1.01 | same |
| w3u-200 | ours (neon) | node | 1e-6 | 4x18 | 1.097 | 4x18 | 1.105 | 1.01 | 0.639 | 0.642 | 1.00 | same |
| w3u-200 | ours (neon) | node | 1e-8 | 4x18 | 1.621 | 4x18 | 1.663 | 1.03 | 1.259 | 1.264 | 1.00 | same |
| yk-w1-10 | ours (neon) | node | 1e-3 | 4x18 | 0.512 | 4x18 | 0.516 | 1.01 | 0.160 | 0.162 | 1.01 | same |
| yk-w1-10 | ours (neon) | node | 1e-6 | 72x1 | 0.470 | 72x1 | 0.483 | 1.03 | 0.325 | 0.324 | 1.00 | same |
| yk-w1-10 | ours (neon) | node | 1e-8 | 4x18 | 0.815 | 4x18 | 0.821 | 1.01 | 0.543 | 0.546 | 1.01 | same |

- new ÷ old: build + evaluation gmean 1.025 over 51 (0.84–1.20); evaluation gmean 1.007 (0.81–1.46)
- checksums differ: 0
- in one out-dir only: 0

</details>

## 2. Our multi-node rows (H8, labelled apart)

Not rerun: CH9.1b §2's rows (W1 and W2 at kD = 500, W3 at kD = 100, W3 at N = 10⁶ and kD = 200; 2 and 4 Kathleen nodes,
jobs 692478) ran at `main` 54868f68 under the top's **4 GiB cap per node** (the default from CH8.2 to CH8.9; 1 GiB since,
−1.1 % at 4 × 40 in CH8.9 §2) and `MultipoleBuffers::PerLevel` (CH8.8's `Shared` since): strong efficiency from one node's
best split to 4 nodes 0.46–0.74 on build + evaluation and 0.61–0.92 on the evaluation alone, 2 nodes 0.74–0.95 and
0.76–1.00. FMM3D runs on one node; these rows are never set beside it. Their rerun at the closing defaults is an Also on
CH9.1d (off the list).

## 3. The flagged cases, traced

`flagged` gave 6 trace lines on Kathleen (5 runs; W4's sphere at both matches) and 5 on locust (4 runs; W2 at kD = 10 at
both). `trace` sets FMM3D's timed build (CH6.2d's patch; REPEAT 1) beside ours with the "Levels" table, one launch each;
the stage and level with the largest excess, ours − FMM3D, are its reading. **Every trace puts the largest excess in the
build** ("FMM3D's tree and lists; our build"), 2.5–37 ms, and none in the evaluation: no stage of it exceeds FMM3D's by
more than 3.7 ms (Kathleen's sphere, our exchanges and waits; locust's W2 at 10⁻⁶ against the 10⁻⁷ match, M2L 3.2 ms),
no level by more than 2.4 ms (locust's cube, level 4). Our per-kind seconds come from "Levels" at 0.1 ms. The trace's one launch of
ours is noisier than the campaign's best of two (W1 at kD = 10 on Kathleen built in 35.8 ms in its trace launch, 5.5 ms
at best), so each cause below reads the build's parts of the case's best launch (`compare`'s "Build" table, the slowest
rank's each).

| machine | case | ε | split | ours: build, evaluate s | FMM3D: build, eps, call, tree s | ÷ FMM3D (closest / within) | n* | excess s | the build's largest parts, s | cause |
| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| Kathleen | W1, kD = 10 (one leaf) | 1e-3 (= 1e-6, 1e-8) | 2 × 20 | 0.005469, 0.000967 | fastker, 1e-3, 0.002668, 0.000486 (within); default 1e-4, 0.007155 (closest) | 0.90 / 2.41 | 1 | 0.003768 | settings 0.0021, counts 0.0008, scratch 0.0005, replan 0.0004, octree 0.0004 | the build's fixed steps on a one-leaf tree |
| Kathleen | W2, kD = 10 (one leaf) | 1e-3 (= 1e-6, 1e-8) | 4 × 10 | 0.005692, 0.001843 | fastker, 1e-3, 0.005037, 0.000579 | 1.50 / 1.50 | 2 | 0.002498 | settings 0.0014, counts 0.0011, octree 0.0007, evaluator 0.0006 | the build's fixed steps on a one-leaf tree |
| Kathleen | W3, kD = 10 | 1e-3 | 1 × 40 | 0.027934, 0.004501 | fastker, 3e-3, 0.011495, 0.001984 | 2.82 / 2.82 | 4 | 0.020940 | matrices 0.0187, settings 0.0039, counts 0.0011 | Batched's matrices for one evaluation |
| Kathleen | W3, kD = 10 | 1e-8 | 4 × 10 | 0.049903, 0.004247 | fastker, 1e-4, 0.020912, 0.000961 | 2.59 / 2.59 | 3 | 0.033238 | plane-wave tables 0.0413, settings 0.0017, counts 0.0016 | the plane-wave tables for one evaluation |
| Kathleen | W4 sphere, kD = 10 | 1e-3 | 4 × 10 | 0.142, 0.034344 | fastker, 1e-3, 0.151, 0.023729 (closest); 3e-3, 0.140 (within) | 1.17 / 1.26 | 2 | 0.025 / 0.036 | matrices 0.1072, plan 0.0075, octree 0.0069, routes 0.0063 | Batched's matrices for one evaluation |
| locust | W2, kD = 10 | 1e-6 | 1 × 72 | 0.015045, 0.006213 | default, 3e-4, 0.017301, 0.001004 (closest); 1e-7, 0.014812 (within, B13) | 1.23 / 1.44 | 2 | 0.003957 / 0.006446 | scratch 0.0068, plane-wave tables 0.0040, settings 0.0029 | 72 threads' scratch and the plane-wave tables for one evaluation |
| locust | W3, kD = 10 | 1e-3 | 1 × 72 | 0.013097, 0.003247 | fastker, 3e-3, 0.009505, 0.001183 | 1.72 / 1.72 | 3 | 0.006839 | matrices 0.0075, settings 0.0028, counts 0.0006 | Batched's matrices for one evaluation |
| locust | W3, kD = 10 | 1e-6 | 1 × 72 | 0.013851, 0.003550 | default, 3e-4, 0.014604, 0.001147 | 1.19 / 1.19 | 2 | 0.002797 | scratch 0.0049, plane-wave tables 0.0039, settings 0.0028 | 72 threads' scratch and the plane-wave tables |
| locust | W4 cube, kD = 10 | 1e-3 | 4 × 18 | 0.095365, 0.028283 | default, 3e-3, 0.086931, 0.014285 | 1.42 / 1.42 | 2 | 0.037 | matrices 0.0552, plan 0.0160, routes 0.0055 | Batched's matrices for one evaluation; the plan |

"settings" is the builder's steps 1 and 2 (the thread pool, the points' checks, the node's split and the agreements),
"scratch" every thread's scratch sets sized for the tables (`HelmholtzBuildTimings`, `TableTimings`). The excess is ours
less FMM3D's call at the flagged match. Without the M2L tables' build, the five table-bound runs would stand at
0.46–1.19 of FMM3D's call (Kathleen's W3 at 10⁻³ still 1.19, its fixed steps the rest); without the tables and the
scratch, locust's W2 and W3 at 10⁻⁶ at 0.60 and 0.59. On the one-leaf trees the fixed steps (settings, octree, counts,
scratch, replan or evaluator: 4.2 ms on W1, 3.8 ms on W2) pass FMM3D's whole call on W1 (2.7 ms within 5 %) and are 0.76
of it on W2 (5.0 ms), where FMM3D's tree and lists take 0.5–0.6 ms.

**Cause and follow-up, all nine:** a build that pays for one evaluation what amortises over several. CH4.7 (off the
list) is the task that prices the tables' build for small trees against the evaluations; it gains here (§4): the
plane-wave tables beside Batched's matrices and the diagonal tables, the scratch sized per thread, and a one-leaf tree
built with only the steps a direct sum needs (the settings' pool and agreements, the octree, the counts, the scratch,
the replan cost 3.8–4.2 ms there), with these nine runs its test cases
on both machines (A31 added locust's W2 at kD = 10).

<details><summary>The traces, Kathleen (`trace`)</summary>

#### w1-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 1e-3

FMM3D's call 0.003498 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0001 | 0.0001 |
| M2M | 0.0000 | 0.0000 | -0.0000 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0000 | -0.0001 |
| L2L | 0.0000 | 0.0000 | -0.0000 |
| L2P | 0.0006 | 0.0001 | -0.0005 |
| P2P | 0.0011 | 0.0004 | -0.0007 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0003 | 0.0003 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001760 | 0.035850 | 0.034090 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 18 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 15 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.034090 s); no level (ours at or below FMM3D on each).

#### w2-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 1e-3

FMM3D's call 0.005243 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0001 | 0.0001 |
| M2M | 0.0000 | 0.0000 | -0.0000 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0000 | -0.0001 |
| L2L | 0.0000 | 0.0000 | -0.0000 |
| L2P | 0.0010 | 0.0001 | -0.0009 |
| P2P | 0.0028 | 0.0013 | -0.0015 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0003 | 0.0003 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001301 | 0.008517 | 0.007216 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 18 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 15 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.007216 s); no level (ours at or below FMM3D on each).

#### w3-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 0.013006 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0011 | 0.0002 | -0.0009 |
| M2M | 0.0011 | 0.0000 | -0.0011 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0034 | 0.0013 | -0.0021 |
| L2L | 0.0011 | 0.0000 | -0.0011 |
| L2P | 0.0005 | 0.0002 | -0.0003 |
| P2P | 0.0021 | 0.0009 | -0.0012 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0017 | 0.0017 |
| FMM3D's tree and lists (the call less its steps); our build | 0.003628 | 0.029120 | 0.025492 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 17 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 13 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 7 | Batched | 0.0013 | 0.0000 | 0.0000 | 2 | 2.50 | 11 | pw | 0.0018 | 0.0000 | 0.0002 | 0.0009 | -0.0017 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.025492 s); no level (ours at or below FMM3D on each).

#### w3-10, node, ε = 1e-8: FMM3D fastker (timed: fastker-timed) at eps = 1e-4

FMM3D's call 0.020852 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0005 | 0.0005 |
| M2M | 0.0000 | 0.0000 | -0.0000 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0000 | -0.0001 |
| L2L | 0.0000 | 0.0000 | -0.0000 |
| L2P | 0.0028 | 0.0007 | -0.0021 |
| P2P | 0.0159 | 0.0025 | -0.0134 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0005 | 0.0005 |
| FMM3D's tree and lists (the call less its steps); our build | 0.002065 | 0.050067 | 0.048002 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 21 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 18 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 32 | – | 0.0000 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.048002 s); no level (ours at or below FMM3D on each).

#### sphere-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 1e-3

FMM3D's call 0.155 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0060 | 0.0013 | -0.0047 |
| M2M | 0.0105 | 0.0003 | -0.0102 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0423 | 0.0062 | -0.0361 |
| L2L | 0.0136 | 0.0003 | -0.0133 |
| L2P | 0.0089 | 0.0019 | -0.0070 |
| P2P | 0.0481 | 0.0196 | -0.0285 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0037 | 0.0037 |
| FMM3D's tree and lists (the call less its steps); our build | 0.025433 | 0.141 | 0.116 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 18 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 15 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 7 | Batched | 0.0014 | 0.0000 | 0.0000 | 2 | 2.50 | 13 | pw | 0.0017 | 0.0000 | 0.0001 | 0.0049 | -0.0053 |
| 3 | 1.25 | 7 | Batched | 0.0014 | 0.0000 | 0.0000 | 3 | 1.25 | 13 | pw | 0.0031 | 0.0000 | 0.0000 | 0.0035 | -0.0053 |
| 4 | 0.63 | 7 | Batched | 0.0020 | 0.0014 | 0.0000 | 4 | 0.62 | 14 | pw | 0.0135 | 0.0057 | 0.0056 | 0.0033 | -0.0247 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.116 s); no level (ours at or below FMM3D on each).

#### sphere-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 0.143 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0052 | 0.0013 | -0.0039 |
| M2M | 0.0072 | 0.0003 | -0.0069 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0383 | 0.0062 | -0.0321 |
| L2L | 0.0097 | 0.0003 | -0.0094 |
| L2P | 0.0074 | 0.0019 | -0.0055 |
| P2P | 0.0499 | 0.0196 | -0.0303 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0037 | 0.0037 |
| FMM3D's tree and lists (the call less its steps); our build | 0.024793 | 0.141 | 0.116 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 17 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 13 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 7 | Batched | 0.0014 | 0.0000 | 0.0000 | 2 | 2.50 | 11 | pw | 0.0016 | 0.0000 | 0.0002 | 0.0050 | -0.0054 |
| 3 | 1.25 | 7 | Batched | 0.0014 | 0.0000 | 0.0000 | 3 | 1.25 | 11 | pw | 0.0029 | 0.0000 | 0.0000 | 0.0034 | -0.0049 |
| 4 | 0.63 | 7 | Batched | 0.0020 | 0.0014 | 0.0000 | 4 | 0.62 | 12 | pw | 0.0113 | 0.0043 | 0.0054 | 0.0034 | -0.0210 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.116 s); no level (ours at or below FMM3D on each).

</details>

<details><summary>The traces, locust (`trace`)</summary>

#### w2-10, node, ε = 1e-6: FMM3D default (timed: timed) at eps = 3e-4

FMM3D's call 0.018668 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0006 | 0.0002 | -0.0004 |
| M2M | 0.0010 | 0.0001 | -0.0009 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0064 | 0.0033 | -0.0031 |
| L2L | 0.0011 | 0.0001 | -0.0010 |
| L2P | 0.0009 | 0.0003 | -0.0006 |
| P2P | 0.0065 | 0.0013 | -0.0052 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0011 | 0.0011 |
| FMM3D's tree and lists (the call less its steps); our build | 0.002322 | 0.015644 | 0.013322 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 19 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0012 | 1 | 5.00 | 16 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0012 |
| 2 | 2.50 | 15 | waves | 0.0008 | 0.0006 | 0.0000 | 2 | 2.50 | 15 | pw | 0.0014 | 0.0011 | 0.0024 | 0.0014 | -0.0048 |
| 3 | 1.25 | 15 | waves | 0.0007 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0007 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.013322 s); level 1 (+0.0012 s).

#### w2-10, node, ε = 1e-6: FMM3D default (timed: timed) at eps = 1e-7

FMM3D's call 0.015335 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0002 | 0.0002 |
| M2M | 0.0000 | 0.0001 | 0.0001 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0033 | 0.0032 |
| L2L | 0.0000 | 0.0001 | 0.0001 |
| L2P | 0.0018 | 0.0003 | -0.0015 |
| P2P | 0.0126 | 0.0013 | -0.0113 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0011 | 0.0011 |
| FMM3D's tree and lists (the call less its steps); our build | 0.000926 | 0.015644 | 0.014718 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 30 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0012 | 1 | 5.00 | 29 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0012 |
| 2 | 2.50 | 15 | waves | 0.0008 | 0.0006 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0014 |
| 3 | 1.25 | 15 | waves | 0.0007 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0007 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.014718 s); level 2 (+0.0014 s).

#### w3-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 0.010016 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0011 | 0.0001 | -0.0010 |
| M2M | 0.0006 | 0.0000 | -0.0006 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0015 | 0.0006 | -0.0009 |
| L2L | 0.0006 | 0.0000 | -0.0006 |
| L2P | 0.0003 | 0.0001 | -0.0002 |
| P2P | 0.0038 | 0.0013 | -0.0025 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0013 | 0.0013 |
| FMM3D's tree and lists (the call less its steps); our build | 0.002116 | 0.013020 | 0.010904 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 17 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 13 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 7 | Batched | 0.0006 | 0.0000 | 0.0000 | 2 | 2.50 | 11 | pw | 0.0006 | 0.0000 | 0.0000 | 0.0007 | -0.0008 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.010904 s); no level (ours at or below FMM3D on each).

#### w3-10, node, ε = 1e-6: FMM3D default (timed: timed) at eps = 3e-4

FMM3D's call 0.015536 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0013 | 0.0001 | -0.0012 |
| M2M | 0.0011 | 0.0000 | -0.0011 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0044 | 0.0008 | -0.0036 |
| L2L | 0.0010 | 0.0000 | -0.0010 |
| L2P | 0.0005 | 0.0001 | -0.0004 |
| P2P | 0.0052 | 0.0013 | -0.0039 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0016 | 0.0016 |
| FMM3D's tree and lists (the call less its steps); our build | 0.002121 | 0.013885 | 0.011764 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 19 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 16 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 15 | waves | 0.0008 | 0.0000 | 0.0000 | 2 | 2.50 | 15 | pw | 0.0025 | 0.0000 | 0.0000 | 0.0017 | -0.0035 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.011764 s); no level (ours at or below FMM3D on each).

#### cube-10, node, ε = 1e-3: FMM3D default (timed: timed) at eps = 3e-3

FMM3D's call 0.087816 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0012 | 0.0004 | -0.0008 |
| M2M | 0.0047 | 0.0001 | -0.0046 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0192 | 0.0147 | -0.0045 |
| L2L | 0.0048 | 0.0001 | -0.0047 |
| L2P | 0.0028 | 0.0006 | -0.0022 |
| P2P | 0.0387 | 0.0095 | -0.0292 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0027 | 0.0027 |
| FMM3D's tree and lists (the call less its steps); our build | 0.016455 | 0.097986 | 0.081531 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 17 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 13 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 7 | Batched | 0.0008 | 0.0000 | 0.0000 | 2 | 2.50 | 11 | pw | 0.0007 | 0.0000 | 0.0000 | 0.0039 | -0.0038 |
| 3 | 1.25 | 7 | Batched | 0.0021 | 0.0000 | 0.0000 | 3 | 1.25 | 11 | pw | 0.0009 | 0.0000 | 0.0000 | 0.0032 | -0.0019 |
| 4 | 0.63 | 7 | Batched | 0.0118 | 0.0000 | 0.0000 | 4 | 0.62 | 12 | pw | 0.0068 | 0.0000 | 0.0000 | 0.0025 | 0.0024 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.081531 s); level 4 (+0.0024 s).

</details>

## 4. Follow-ups written into the roadmap

- **CH4.7** (off the list), an Also: the nine flagged runs of this report as its test cases on Kathleen and locust; the
  plane-wave tables priced beside Batched's matrices and the diagonal tables; each thread's scratch sized for the tables
  (6.8 ms at 1 × 72 on a tree of 1,276 points); a one-leaf tree built with only the steps a direct sum needs (W1 and W2
  at kD = 10: 3.8–4.2 ms of fixed steps against FMM3D's 2.7–5.0 ms call).
- **CH9.1d** (off the list), an Also: our multi-node rows rerun at the closing defaults (1 GiB cap, `Shared`); this
  report's reading (µs, one run counted once) for its rows.

## 5. FMM3D on the two machines (B41)

| | Kathleen | locust |
| --- | --- | --- |
| FMM3D | v2.1.0 (commit 70455e02), built 2026-11-07 | the same, built 2026-11-07 |
| Fortran | GNU Fortran 12.3.0 (Spack), `-O3 -march=native -funroll-loops` (FMM3D's Linux defaults) | GNU Fortran 11.4.1 (Red Hat), the same flags |
| C++ (`fastker`'s vec-kernels) | g++ 12.3.0, `-O3 -march=native -funroll-loops` | clang 17.0.6, the same flags |
| threads | OpenMP on every core, 40 (one thread for `t1`) | OpenMP on every core, 72 |
| binding | none (`proc_bind` false, `OMP_PROC_BIND` and `OMP_PLACES` unset; the driver's `binding` line on every launch) | the same |
| `fastker`'s Helmholtz direct kernels | vectorised: `h3ddirectcg_vec_cpp<double, 8>` 358 AVX-512 (`zmm`) instructions, 31 scalar, no libm call | **scalar**: `h3ddirectcg_vec_cpp<double, 4>` no NEON `.2d` arithmetic, 295 scalar FP instructions, 12 calls to libm's `sin`/`cos` |

Ours binds each rank to its cores (`--bind-to core`, the split's PE). The `fastker` check disassembled `libkernels.o` of
each machine's `libfmm3d.a` (`objdump -d`): SCTL's 4-wide vector of doubles has no NEON form, so on aarch64 its kernels
compile to scalar code and call libm per element. FMM3D's near field on locust is the weaker build of the two; its
effect on ours ÷ FMM3D is not measured (FMM3D's call is still 0.81× Kathleen's on locust, ours 0.58×), and the machines
are reported apart and never pooled. Whether a NEON build of SCTL would move FMM3D's locust times is CH9.1d's (an Also).

## 6. The device path beside the host's (locust, labelled apart; B39)

`ch9-1c-tables.py device <out-dir> --machine L --grid-dir <Kathleen's grid>` (CH7.6's reading): the device at 1 × 72 (CUDA,
f64), the faster of launches a and b, at the host's matches where its errors are within 1.01× the host's best split's
(else on its own errors: W1 at kD = 10, one leaf at round-off); W1 at kD = 10 counted once (B39).

| measure | all (49 runs) | large rows (15: W1, W2 at kD = 500, W3 at kD = 100, W3 at N = 10⁶, Yukawa) | small rows (34) |
| --- | --- | --- | --- |
| device evaluation ÷ (FMM3D call − tree), closest | **0.20** (0.07–1.05) | 0.10 (0.07–0.17) | 0.27 (0.12–1.05) |
| device evaluation ÷ host evaluation at 1 × 72 | **1.19** (0.36–2.68) | 0.80 (0.36–1.38), faster on 9 | 1.42 (0.61–2.68), faster on 5 |
| device evaluation ÷ host's best split's | 1.26 (0.35–3.47) | | |
| device build + evaluation ÷ FMM3D, closest | 1.64 (0.16–74.74) | 0.45 | 2.90 |
| device build + evaluation ÷ host's best split | 5.03 (1.03–109.43), faster on none | | |

CH7.6 read 1.87 on build + evaluation with W1 at kD = 10 three times (B39); counted once, CH7.6's own outputs give 1.61 and
the rerun 1.64. The device's build is the one-rank build plus its attach and the tables' upload (CH7.6 §3), and its
evaluation moves the host stores' regions per call (CH7.6 §4: up to 14.5 GB up and 7.7 GB down per evaluation): CH7.8
(residency) and the one-rank build (its Also, B39) are the device's first follow-ups (§7).

<details><summary>The device, per case</summary>

The device path (labelled apart), build + one evaluation, the faster of launches a and b; errors at the samples over the host's best split's (valid ≤ 1.01: FMM3D at the host's matches, else on the device's own); ÷ host: the host's best split, and 1x72 (docs/helmholtz/tasks/CH7.6.md).

| row | case | ε | split | build s | evaluate s | device s | first evaluation s | φ | ∇φ | ÷ host errors | closest: build, eps | device ÷ FMM3D | evaluate ÷ (call − tree) | within 5 %: build, eps | device ÷ FMM3D | evaluate ÷ (call − tree) | host best split | ÷ host best | evaluate ÷ host best's | ÷ host 1x72 | evaluate ÷ host 1x72's |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| w1-10 | w1@10 | 1e-3 | 1x72 | 0.383 | 0.003273 | 0.386 | 0.282 | 1.45e-15 | 1.75e-15 | 1.0211 | default, 1e-4 | 74.74 | 0.68 | fastker, 1e-3 | 90.88 | 0.84 | 4x18 | 109.43 | 2.42 | 72.09 | 1.77 |
| w1-10 | w1@10 | 1e-6 (= 1e-3) | 1x72 | 0.380 | 0.003262 | 0.383 | 0.281 | 1.45e-15 | 1.75e-15 | 1.0211 | default, 1e-4 | 74.16 | 0.68 | fastker, 1e-3 | 90.17 | 0.84 | 4x18 | 107.45 | 2.23 | 68.32 | 1.70 |
| w1-10 | w1@10 | 1e-8 (= 1e-3) | 1x72 | 0.384 | 0.003502 | 0.388 | 0.280 | 1.45e-15 | 1.75e-15 | 1.0211 | default, 1e-4 | 74.98 | 0.73 | fastker, 1e-3 | 91.17 | 0.90 | 4x18 | 108.09 | 2.49 | 69.88 | 1.86 |
| w1-100 | w1@100 | 1e-3 | 1x72 | 0.482 | 0.055374 | 0.537 | 0.781 | 5.42e-05 | 9.06e-05 | 1.0000 | fastker, 3e-3 | 1.87 | 0.20 | fastker, 3e-3 | 1.87 | 0.20 | 4x18 | 7.68 | 2.01 | 4.58 | 1.73 |
| w1-100 | w1@100 | 1e-6 | 1x72 | 0.514 | 0.059562 | 0.574 | 1.125 | 9.05e-08 | 2.59e-07 | 1.0000 | default, 1e-5 | 1.52 | 0.16 | default, 3e-4 | 1.75 | 0.19 | 4x18 | 5.65 | 1.79 | 4.01 | 1.60 |
| w1-100 | w1@100 | 1e-8 | 1x72 | 0.543 | 0.115 | 0.658 | 1.068 | 1.58e-10 | 2.19e-10 | 1.0000 | fastker, 3e-7 | 1.09 | 0.19 | fastker, 3e-7 | 1.09 | 0.19 | 1x72 | 3.79 | 1.30 | 3.79 | 1.30 |
| w1-500 | w1@500 | 1e-3 | 1x72 | 3.671 | 0.939 | 4.610 | 3.076 | 1.15e-04 | 1.67e-04 | 1.0000 | fastker, 3e-3 | 0.32 | 0.07 | fastker, 3e-3 | 0.32 | 0.07 | 72x1 | 3.97 | 1.38 | 1.25 | 1.35 |
| w1-500 | w1@500 | 1e-6 | 1x72 | 3.795 | 1.515 | 5.310 | 3.257 | 6.24e-08 | 2.05e-07 | 1.0000 | default, 3e-4 | 0.28 | 0.08 | default, 3e-4 | 0.28 | 0.08 | 72x1 | 2.91 | 1.37 | 1.26 | 1.38 |
| w1-500 | w1@500 | 1e-8 | 1x72 | 2.412 | 1.783 | 4.195 | 3.109 | 5.30e-10 | 5.87e-10 | 1.0000 | fastker, 3e-9 | 0.16 | 0.07 | fastker, 3e-7 | 0.18 | 0.08 | 4x18 | 1.55 | 0.98 | 1.17 | 0.98 |
| w2-10 | w2@10 | 1e-3 | 1x72 | 0.388 | 0.009297 | 0.397 | 0.636 | 3.70e-05 | 9.48e-05 | 1.0000 | default, 1e-3 | 39.05 | 1.05 | default, 3e-3 | 43.91 | 1.19 | 4x18 | 59.02 | 3.47 | 47.19 | 2.62 |
| w2-10 | w2@10 | 1e-6 | 1x72 | 0.413 | 0.013134 | 0.426 | 0.627 | 5.47e-08 | 2.16e-07 | 1.0000 | default, 3e-4 | 24.63 | 0.81 | default, 1e-7 | 28.77 | 0.91 | 1x72 | 20.05 | 2.11 | 20.05 | 2.11 |
| w2-10 | w2@10 | 1e-8 | 1x72 | 0.385 | 0.007287 | 0.392 | 0.286 | 2.44e-15 | 7.14e-15 | 1.0041 | fastker, 1e-3 | 39.54 | 0.76 | fastker, 1e-3 | 39.54 | 0.76 | 4x18 | 66.64 | 2.01 | 48.90 | 1.71 |
| w2-100 | w2@100 | 1e-3 | 1x72 | 0.524 | 0.098983 | 0.623 | 0.987 | 4.77e-05 | 7.74e-05 | 1.0000 | fastker, 3e-3 | 1.30 | 0.21 | fastker, 3e-3 | 1.30 | 0.21 | 72x1 | 6.67 | 2.52 | 3.59 | 2.07 |
| w2-100 | w2@100 | 1e-6 | 1x72 | 0.553 | 0.086602 | 0.640 | 1.258 | 1.08e-07 | 2.63e-07 | 1.0000 | default, 1e-4 | 0.89 | 0.12 | default, 3e-4 | 0.95 | 0.13 | 4x18 | 4.60 | 1.62 | 3.22 | 1.46 |
| w2-100 | w2@100 | 1e-8 | 1x72 | 0.591 | 0.227 | 0.818 | 1.413 | 1.29e-10 | 1.03e-10 | 1.0000 | fastker, 3e-7 | 0.74 | 0.21 | fastker, 3e-7 | 0.74 | 0.21 | 4x18 | 3.05 | 1.66 | 3.03 | 1.69 |
| w2-500 | w2@500 | 1e-3 | 1x72 | 5.041 | 1.250 | 6.291 | 3.383 | 8.90e-05 | 9.83e-05 | 1.0000 | fastker, 3e-3 | 0.35 | 0.07 | fastker, 3e-3 | 0.35 | 0.07 | 72x1 | 4.15 | 1.27 | 1.19 | 1.24 |
| w2-500 | w2@500 | 1e-6 | 1x72 | 5.034 | 2.070 | 7.104 | 3.874 | 6.57e-08 | 1.72e-07 | 1.0000 | fastker, 3e-4 | 0.26 | 0.08 | fastker, 3e-4 | 0.26 | 0.08 | 72x1 | 3.00 | 1.28 | 1.20 | 1.37 |
| w2-500 | w2@500 | 1e-8 | 1x72 | 3.706 | 3.385 | 7.091 | 5.161 | 3.27e-10 | 1.83e-10 | 1.0000 | fastker, 3e-7 | 0.22 | 0.10 | fastker, 3e-7 | 0.22 | 0.10 | 4x18 | 1.72 | 1.18 | 1.20 | 1.15 |
| w3-10 | w3@10 | 1e-3 | 1x72 | 0.427 | 0.005174 | 0.432 | 0.357 | 3.88e-05 | 6.58e-05 | 1.0000 | fastker, 3e-3 | 45.47 | 0.62 | fastker, 3e-3 | 45.47 | 0.62 | 1x72 | 26.44 | 1.59 | 26.44 | 1.59 |
| w3-10 | w3@10 | 1e-6 | 1x72 | 0.400 | 0.006795 | 0.407 | 0.353 | 4.01e-08 | 1.24e-07 | 1.0000 | default, 3e-4 | 27.85 | 0.50 | default, 3e-4 | 27.85 | 0.50 | 1x72 | 23.38 | 1.91 | 23.38 | 1.91 |
| w3-10 | w3@10 | 1e-8 | 1x72 | 0.418 | 0.014762 | 0.433 | 0.380 | 4.99e-12 | 2.31e-12 | 1.0000 | default, 3e-9 | 10.77 | 0.38 | default, 1e-8 | 11.70 | 0.41 | 1x72 | 17.93 | 2.68 | 17.93 | 2.68 |
| w3-100 | w3@100 | 1e-3 | 1x72 | 7.680 | 0.822 | 8.502 | 1.706 | 8.91e-05 | 9.84e-05 | 1.0000 | fastker, 3e-3 | 1.09 | 0.11 | fastker, 3e-3 | 1.09 | 0.11 | 72x1 | 3.00 | 0.35 | 1.19 | 0.36 |
| w3-100 | w3@100 | 1e-6 | 1x72 | 5.471 | 1.238 | 6.709 | 2.314 | 1.01e-07 | 2.13e-07 | 1.0000 | default, 3e-4 | 0.62 | 0.12 | default, 3e-4 | 0.62 | 0.12 | 72x1 | 1.88 | 0.39 | 0.89 | 0.46 |
| w3-100 | w3@100 | 1e-8 | 1x72 | 3.714 | 1.772 | 5.486 | 2.670 | 2.46e-10 | 3.60e-10 | 1.0000 | default, 3e-7 | 0.43 | 0.14 | default, 3e-7 | 0.43 | 0.14 | 4x18 | 1.33 | 0.56 | 0.87 | 0.56 |
| w3u-200 | w3:1000000@200 | 1e-3 | 1x72 | 1.786 | 0.364 | 2.150 | 1.472 | 1.04e-04 | 1.55e-04 | 1.0000 | default, 3e-3 | 0.64 | 0.11 | default, 3e-3 | 0.64 | 0.11 | 4x18 | 2.12 | 0.65 | 1.12 | 0.66 |
| w3u-200 | w3:1000000@200 | 1e-6 | 1x72 | 1.774 | 0.430 | 2.204 | 1.786 | 7.98e-08 | 1.80e-07 | 1.0000 | fastker, 1e-4 | 0.49 | 0.10 | fastker, 3e-4 | 0.49 | 0.10 | 4x18 | 1.99 | 0.67 | 1.09 | 0.68 |
| w3u-200 | w3:1000000@200 | 1e-8 | 1x72 | 1.162 | 0.547 | 1.709 | 1.772 | 3.78e-10 | 6.28e-10 | 1.0000 | fastker, 3e-7 | 0.34 | 0.11 | fastker, 3e-7 | 0.34 | 0.11 | 4x18 | 1.03 | 0.43 | 0.87 | 0.44 |
| cube-10 | w4-cube:100000@10 | 1e-3 | 1x72 | 0.705 | 0.020654 | 0.726 | 0.484 | 5.00e-05 | 9.95e-05 | 1.0000 | default, 3e-3 | 8.35 | 0.28 | default, 3e-3 | 8.35 | 0.28 | 4x18 | 5.87 | 0.73 | 4.06 | 0.61 |
| cube-10 | w4-cube:100000@10 | 1e-6 | 1x72 | 0.552 | 0.045362 | 0.597 | 0.505 | 6.10e-08 | 2.50e-07 | 1.0000 | fastker, 3e-4 | 2.51 | 0.20 | fastker, 3e-4 | 2.51 | 0.20 | 4x18 | 5.51 | 0.95 | 3.21 | 0.93 |
| cube-10 | w4-cube:100000@10 | 1e-8 | 1x72 | 0.478 | 0.086266 | 0.564 | 0.755 | 1.61e-11 | 4.61e-12 | 1.0000 | fastker, 1e-9 | 1.76 | 0.28 | fastker, 1e-8 | 1.88 | 0.30 | 4x18 | 4.01 | 0.92 | 3.62 | 0.94 |
| sphere-10 | w4-sphere:100000@10 | 1e-3 | 1x72 | 0.568 | 0.040288 | 0.608 | 0.645 | 2.74e-05 | 6.04e-07 | 1.0000 | fastker, 1e-3 | 4.85 | 0.36 | fastker, 3e-3 | 5.05 | 0.38 | 4x18 | 6.16 | 1.61 | 4.01 | 1.27 |
| sphere-10 | w4-sphere:100000@10 | 1e-6 | 1x72 | 0.533 | 0.060441 | 0.593 | 0.598 | 4.21e-08 | 1.80e-09 | 1.0000 | default, 3e-4 | 3.18 | 0.35 | default, 3e-4 | 3.18 | 0.35 | 4x18 | 6.00 | 1.36 | 3.50 | 1.19 |
| sphere-10 | w4-sphere:100000@10 | 1e-8 | 1x72 | 0.507 | 0.107 | 0.614 | 0.823 | 6.73e-12 | 2.25e-12 | 1.0000 | default, 1e-7 | 1.27 | 0.23 | default, 1e-7 | 1.27 | 0.23 | 4x18 | 4.77 | 1.43 | 3.91 | 1.39 |
| plum-10 | w4-plummer:100000@10 | 1e-3 | 1x72 | 0.707 | 0.065278 | 0.772 | 0.691 | 4.91e-05 | 8.34e-05 | 1.0000 | fastker, 3e-3 | 2.87 | 0.26 | fastker, 3e-3 | 2.87 | 0.26 | 1x72 | 3.54 | 0.93 | 3.54 | 0.93 |
| plum-10 | w4-plummer:100000@10 | 1e-6 | 1x72 | 0.550 | 0.161 | 0.711 | 0.747 | 8.36e-08 | 2.74e-07 | 1.0000 | default, 3e-4 | 1.38 | 0.32 | default, 3e-4 | 1.38 | 0.32 | 4x18 | 4.28 | 1.76 | 3.34 | 1.79 |
| plum-10 | w4-plummer:100000@10 | 1e-8 | 1x72 | 0.572 | 0.328 | 0.900 | 1.267 | 2.20e-12 | 6.90e-12 | 1.0000 | default, 3e-8 | 0.64 | 0.24 | default, 1e-7 | 0.67 | 0.25 | 4x18 | 2.92 | 1.44 | 2.78 | 1.50 |
| clus-10 | w4-clusters:100000@10 | 1e-3 | 1x72 | 0.653 | 0.042913 | 0.696 | 0.749 | 4.65e-05 | 6.80e-05 | 1.0000 | fastker, 3e-3 | 2.29 | 0.15 | fastker, 3e-3 | 2.29 | 0.15 | 4x18 | 4.43 | 0.85 | 3.70 | 0.73 |
| clus-10 | w4-clusters:100000@10 | 1e-6 | 1x72 | 0.547 | 0.089514 | 0.637 | 0.756 | 7.65e-08 | 2.34e-07 | 1.0000 | default, 3e-4 | 1.15 | 0.17 | default, 3e-4 | 1.15 | 0.17 | 4x18 | 4.36 | 1.27 | 3.16 | 1.17 |
| clus-10 | w4-clusters:100000@10 | 1e-8 | 1x72 | 0.580 | 0.234 | 0.814 | 1.168 | 2.43e-12 | 9.45e-12 | 1.0000 | default, 1e-8 | 0.51 | 0.15 | default, 3e-7 | 0.63 | 0.18 | 4x18 | 3.42 | 1.51 | 2.99 | 1.50 |
| ck-w1-10 | w1@100+10i | 1e-3 | 1x72 | 0.501 | 0.056832 | 0.558 | 0.973 | 3.48e-07 | 8.74e-07 | 1.0000 | default, 3e-4 | 1.93 | 0.20 | default, 3e-4 | 1.93 | 0.20 | 4x18 | 5.40 | 1.47 | 3.82 | 1.32 |
| ck-w1-10 | w1@100+10i | 1e-6 | 1x72 | 0.558 | 0.168 | 0.726 | 1.006 | 5.73e-11 | 6.72e-11 | 1.0000 | fastker, 3e-9 | 1.14 | 0.26 | fastker, 3e-7 | 1.24 | 0.29 | 1x72 | 3.38 | 1.54 | 3.38 | 1.54 |
| ck-w1-10 | w1@100+10i | 1e-8 | 1x72 | 0.527 | 0.147 | 0.674 | 0.748 | 3.58e-12 | 4.94e-12 | 1.0000 | fastker, 3e-9 | 1.06 | 0.23 | fastker, 3e-7 | 1.15 | 0.25 | 1x72 | 3.90 | 1.49 | 3.90 | 1.49 |
| yk-w1-10 | w1:1000000@i10 | 1e-3 | 1x72 | 1.535 | 0.109 | 1.644 | 0.549 | 1.78e-05 | 2.59e-05 | 1.0000 | fastker, 1e-3 | 1.44 | 0.10 | fastker, 3e-3 | 1.55 | 0.11 | 4x18 | 3.19 | 0.67 | 1.35 | 0.58 |
| yk-w1-10 | w1:1000000@i10 | 1e-6 | 1x72 | 1.472 | 0.327 | 1.799 | 0.728 | 8.11e-09 | 1.95e-08 | 1.0000 | fastker, 1e-6 | 0.86 | 0.16 | fastker, 1e-5 | 0.91 | 0.17 | 72x1 | 3.72 | 1.01 | 1.34 | 1.01 |
| yk-w1-10 | w1:1000000@i10 | 1e-8 | 1x72 | 1.196 | 0.513 | 1.709 | 1.354 | 1.60e-12 | 7.03e-12 | 1.0000 | fastker, 1e-9 | 0.57 | 0.17 | fastker, 1e-9 | 0.57 | 0.17 | 4x18 | 2.08 | 0.94 | 1.19 | 0.91 |
| dp-w1-100 | w1@100 | 1e-3 | 1x72 | 0.480 | 0.059492 | 0.539 | 0.861 | 7.56e-05 | 4.38e-05 | 1.0000 | fastker, 3e-3 | 1.72 | 0.19 | fastker, 3e-3 | 1.72 | 0.19 | 4x18 | 6.94 | 1.68 | 4.36 | 1.52 |
| dp-w1-100 | w1@100 | 1e-6 | 1x72 | 0.517 | 0.071644 | 0.589 | 1.206 | 2.92e-07 | 3.60e-07 | 1.0000 | default, 3e-4 | 1.75 | 0.22 | default, 3e-4 | 1.75 | 0.22 | 4x18 | 5.38 | 1.78 | 3.90 | 1.60 |
| dp-w1-100 | w1@100 | 1e-8 | 1x72 | 0.540 | 0.134 | 0.674 | 1.145 | 3.22e-10 | 1.89e-10 | 1.0000 | default, 3e-7 | 1.01 | 0.20 | default, 3e-7 | 1.01 | 0.20 | 1x72 | 3.50 | 1.26 | 3.50 | 1.26 |
| cd-w1-100 | w1@100 | 1e-3 | 1x72 | 0.491 | 0.078402 | 0.569 | 0.953 | 7.56e-05 | 4.38e-05 | 1.0000 | fastker, 3e-3 | 1.70 | 0.24 | fastker, 3e-3 | 1.70 | 0.24 | 4x18 | 5.97 | 1.46 | 4.03 | 1.36 |
| cd-w1-100 | w1@100 | 1e-6 | 1x72 | 0.511 | 0.083244 | 0.594 | 1.312 | 2.92e-07 | 3.60e-07 | 1.0000 | default, 3e-4 | 1.71 | 0.24 | default, 3e-4 | 1.71 | 0.24 | 4x18 | 4.65 | 1.43 | 3.47 | 1.31 |
| cd-w1-100 | w1@100 | 1e-8 | 1x72 | 0.534 | 0.175 | 0.709 | 1.234 | 3.22e-10 | 1.88e-10 | 1.0000 | default, 3e-7 | 1.02 | 0.25 | default, 3e-7 | 1.02 | 0.25 | 1x72 | 2.95 | 1.14 | 2.95 | 1.14 |

- one run counted once (the same checksum and matches at several ε, marked "= <ε>"): 2 lines left out of the means
- device evaluation ÷ (FMM3D call − tree): closest 0.20 over 49 (0.07–1.05); within 5 % 0.21 over 49 (0.07–1.19)
- device evaluation ÷ host: best split's 1.26 over 49 (0.35–3.47); 1x72's 1.19 over 49 (0.36–2.68)
- device ÷ FMM3D, build + evaluation: closest 1.64 over 49 (0.16–74.74); within 5 % 1.69 over 49 (0.18–90.88)
- device ÷ host, build + evaluation: best split 5.03 over 49 (1.03–109.43), faster on 0; 1x72 3.45 over 49 (0.87–72.09)
- errors beyond 1.01× the host's (matches on the device's own): 3: w1-10 1e-3, w1-10 1e-6, w1-10 1e-8
- no host case (matches on the device's own errors): 0
- failed launches: 0

The device's placement and its last evaluation's transfers and launches (compare's "Device" table).

| row | ε | on the device | upload MB | download MB | uploads | downloads | launches | syncs | diagonal launches | diagonal host pairs | matrix launches | plane-wave launches |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.0 | 0.1 | 3 | 2 | 4 | 2 | 0 | 0 | 0 | 0 |
| w1-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.0 | 0.1 | 3 | 2 | 4 | 2 | 0 | 0 | 0 | 0 |
| w1-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.0 | 0.1 | 3 | 2 | 4 | 2 | 0 | 0 | 0 | 0 |
| w1-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 81.2 | 44.1 | 27 | 14 | 90 | 14 | 72 | 0 | 0 | 0 |
| w1-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 143.4 | 75.2 | 27 | 14 | 90 | 14 | 72 | 0 | 0 | 0 |
| w1-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 228.3 | 117.7 | 19 | 10 | 44 | 10 | 25 | 0 | 0 | 8 |
| w1-500 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 4099.3 | 2479.8 | 44 | 26 | 264 | 26 | 240 | 0 | 0 | 0 |
| w1-500 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 7693.0 | 4455.8 | 39 | 23 | 443 | 23 | 422 | 0 | 0 | 0 |
| w1-500 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 6532.5 | 3642.7 | 31 | 18 | 130 | 18 | 97 | 0 | 0 | 16 |
| w2-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.5 | 0.3 | 18 | 10 | 17 | 10 | 0 | 0 | 0 | 0 |
| w2-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1.9 | 1.0 | 17 | 9 | 22 | 9 | 0 | 0 | 0 | 8 |
| w2-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.1 | 0.1 | 3 | 2 | 4 | 2 | 0 | 0 | 0 | 0 |
| w2-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 112.7 | 62.7 | 40 | 21 | 100 | 21 | 72 | 0 | 0 | 0 |
| w2-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 238.0 | 124.6 | 39 | 20 | 105 | 20 | 72 | 0 | 0 | 8 |
| w2-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 534.7 | 287.4 | 36 | 19 | 61 | 19 | 25 | 0 | 0 | 12 |
| w2-500 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 4838.5 | 2858.1 | 55 | 31 | 278 | 31 | 240 | 0 | 6 | 0 |
| w2-500 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 10262.1 | 5855.2 | 50 | 29 | 455 | 29 | 422 | 0 | 0 | 4 |
| w2-500 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 14478.7 | 7669.4 | 51 | 28 | 156 | 28 | 97 | 0 | 0 | 28 |
| w3-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.4 | 0.4 | 5 | 3 | 7 | 3 | 0 | 0 | 3 | 0 |
| w3-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1.2 | 0.8 | 5 | 3 | 8 | 3 | 0 | 0 | 0 | 4 |
| w3-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 4.6 | 2.5 | 5 | 3 | 8 | 3 | 0 | 0 | 0 | 4 |
| w3-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1150.6 | 793.8 | 32 | 17 | 117 | 17 | 24 | 0 | 69 | 8 |
| w3-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 3339.5 | 1847.2 | 31 | 16 | 71 | 16 | 24 | 0 | 0 | 32 |
| w3-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 4075.2 | 2215.0 | 23 | 12 | 59 | 12 | 25 | 0 | 0 | 24 |
| w3u-200 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 658.6 | 373.3 | 23 | 12 | 54 | 12 | 24 | 0 | 0 | 20 |
| w3u-200 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1131.8 | 609.9 | 23 | 12 | 74 | 12 | 48 | 0 | 0 | 16 |
| w3u-200 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1192.0 | 640.0 | 23 | 12 | 46 | 12 | 25 | 0 | 0 | 8 |
| cube-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 32.6 | 20.7 | 17 | 9 | 20 | 9 | 0 | 0 | 12 | 0 |
| cube-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 118.3 | 63.5 | 17 | 9 | 20 | 9 | 0 | 0 | 0 | 12 |
| cube-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 62.0 | 35.4 | 11 | 6 | 14 | 6 | 0 | 0 | 0 | 8 |
| sphere-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 58.3 | 37.0 | 28 | 16 | 24 | 16 | 0 | 0 | 6 | 0 |
| sphere-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 209.3 | 116.6 | 27 | 15 | 31 | 15 | 0 | 0 | 0 | 16 |
| sphere-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 247.1 | 127.9 | 19 | 10 | 23 | 10 | 0 | 0 | 0 | 12 |
| plum-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 38.2 | 24.1 | 50 | 26 | 51 | 26 | 0 | 0 | 18 | 0 |
| plum-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 136.2 | 72.5 | 49 | 25 | 56 | 25 | 0 | 0 | 0 | 24 |
| plum-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 398.1 | 203.5 | 53 | 27 | 61 | 27 | 0 | 0 | 0 | 24 |
| clus-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 55.3 | 33.5 | 57 | 32 | 48 | 32 | 0 | 0 | 9 | 0 |
| clus-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 209.3 | 114.9 | 57 | 32 | 63 | 32 | 0 | 0 | 0 | 28 |
| clus-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 617.3 | 338.0 | 47 | 27 | 52 | 27 | 0 | 0 | 0 | 24 |
| ck-w1-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 124.2 | 65.6 | 27 | 14 | 90 | 14 | 72 | 0 | 0 | 0 |
| ck-w1-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 507.6 | 257.3 | 27 | 14 | 30 | 14 | 0 | 0 | 0 | 12 |
| ck-w1-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 270.9 | 138.9 | 19 | 10 | 23 | 10 | 0 | 0 | 0 | 12 |
| yk-w1-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 262.3 | 163.2 | 36 | 21 | 35 | 21 | 0 | 0 | 15 | 0 |
| yk-w1-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 983.5 | 541.9 | 35 | 20 | 24 | 20 | 0 | 0 | 0 | 0 |
| yk-w1-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 2114.4 | 1171.3 | 35 | 20 | 36 | 20 | 0 | 0 | 0 | 16 |
| dp-w1-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 83.7 | 44.1 | 27 | 14 | 90 | 14 | 72 | 0 | 0 | 0 |
| dp-w1-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 146.0 | 75.2 | 27 | 14 | 90 | 14 | 72 | 0 | 0 | 0 |
| dp-w1-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 230.8 | 117.7 | 19 | 10 | 44 | 10 | 25 | 0 | 0 | 8 |
| cd-w1-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 85.0 | 44.1 | 27 | 14 | 90 | 14 | 72 | 0 | 0 | 0 |
| cd-w1-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 147.2 | 75.2 | 27 | 14 | 90 | 14 | 72 | 0 | 0 | 0 |
| cd-w1-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 232.1 | 117.7 | 19 | 10 | 44 | 10 | 25 | 0 | 0 | 8 |

</details>

## 7. The open tasks off the list, ranked by the cases they would move

Per task, the cases of this report it addresses and the excess at stake (each case's ours − FMM3D's call, or the device's
gap to the host):

| rank | task | cases it would move | at stake |
| ---: | --- | --- | --- |
| 1 | **CH4.7** the form choice prices the tables' build for small trees (with §4's Alsos) | all 9 flagged runs (Kathleen 5, locust 4) | 2.5–37 ms each, 0.14 s summed; the tables 4–107 ms of the builds |
| 2 | **CH7.8** the Helmholtz expansions resident on the device (first for the device rows, A30) | the 49 device runs: the evaluation's per-call transfers (CH7.6 §4: P2M 10.1×, P2L 9.8×, L2L 5.3×, M2M 4.2× the host's 1 × 72), and the one-rank build (Also, B39) | the device evaluation at 1.19× the host's 1 × 72; build + evaluation 5.03× the host's best split |
| 3 | **CH7.9** the device's machine class and constants | the 49 device runs: every device choice read from Grace's constants (L18) | not measured (CH7.9's own measurement) |
| 4 | **CH7.5g** the near rule's cost model on the device | the device runs' W and X pairs | part of CH7.9's |
| 5 | **CH9.1d** (with CH9.1a2 first for 19 rows) the matrix beyond the two-hour budget | none of these; 79 rows not run on Kathleen, 81 on locust, and the multi-node rows at the closing defaults | the report's coverage (§8) |
| 6 | **CH4.6b** the FFTW φ step | the large rows' diagonal levels; none flagged (rustfft's φ step 6–12 % of W1 at kD = 500's evaluation, CH9.1b §5) | ≤ 12 % of an evaluation that is 0.05–0.10 of FMM3D's |

The other open tasks off the list move none of this report's cases: CH2.1d3d, CH2.1d3c3, CH2.3g, CH2.3h, CHA.7d4 (Yukawa
and pruning: Yukawa's row at 0.23–0.49 of FMM3D, not flagged), CH2.3e, CH8.4, CH8.6c (multi-node and memory), CH4.9c and
CH6.1i (Laplace), CHA.7d5 (the cost model on NEON's small diagonal levels: the cut is off), CH7.7 (f32 and Metal on the
device), CH9.0c's follow-ups (done; the dipole rows at 0.25–0.62), CHA.5g and CHA.21 (structure), and the eight H4 tasks
(none of their cases among the flags).

## 8. Accuracy and what did not run

**Accuracy.** Ours within ε at the samples (relative ℓ2 of φ and ∇φ against the f64 direct sum, proposal §9.1) on every
launch of the reruns and traces: at most 0.335 ε on Kathleen (414 launches and 5 traces) and 0.360 ε on locust (510
launches, the device's included, and 4 traces), each the charges-and-dipoles row at 10⁻⁶ on ∇φ. Each case has one checksum over its splits and launches on both
machines; the device's differ from the host's (its contracts, CH7.6). The crosscheck at every target against FMM3D at
10⁻¹² and the worst box in §9.1's box measure are CH9.1b §4's and CH7.6 §5's (at most 0.24 and 0.27 ε at every target,
the worst box 15.66 ε on W2 at kD = 500, 10⁻⁶, ∇φ, on both machines): the rerun's checksums equal the campaigns' on
every row they cover, so they stand unrerun.

**Rows not run** (`notrun`, each with its follow-up): of the 99 rows of `ch9-1-matrix.txt`, 20 ran on Kathleen and 18 on
locust; 60 rows are beyond the two-hour budget on both (CH9.1d), 2 more on locust (`t1-w1-100`, `fft-w1-500`: Kathleen's
rows of the budget), and 19 need CH9.1a2's harness first (several vectors, potentials only, the memory per node, the
volume grid, Laplace's constant density; then CH9.1d). Among them every gate finding CH9.1d holds (B11, B14–B16, M16,
M18, M21, M22, M26, M33, B19, A18, A20's other rows). CH4.5's comparison (the H4 gate's) is superseded by tier 1's rows
here; its grid was imported for them (CH9.1b).

<details><summary>Every row, run or not (`notrun`)</summary>

| tier | row | case | runs | origin | K | L | follow-up |
| ---: | --- | --- | --- | --- | --- | --- | --- |
| 1 | w1-30 | w1@30 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | w1-250 | w1@250 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | w2-30 | w2@30 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | w2-250 | w2@250 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | w3-30 | w3@30 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | w3u-500 | w3:1000000@500 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | cube-1 | w4-cube:100000@1 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | cube-100 | w4-cube:100000@100 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | sphere-1 | w4-sphere:100000@1 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | sphere-100 | w4-sphere:100000@100 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | plum-1 | w4-plummer:100000@1 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | plum-100 | w4-plummer:100000@100 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | clus-1 | w4-clusters:100000@1 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | clus-100 | w4-clusters:100000@100 | node,cross | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | t1-w1-100 | w1@100 | t1 | CH9.1 (B6) | run | not run | L: CH9.1d (beyond the two-hour budget) |
| 1 | t1-w3-30 | w3@30 | t1 | CH9.1 (B6) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | t1-cube-10 | w4-cube:100000@10 | t1 | CH9.1 (B6) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | lv-w1-500 | w1@500 | levels | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | lv-w3-100 | w3@100 | levels | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 1 | mem-w1-500 | w1@500 | memory | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 1 | mem-w2-500 | w2@500 | memory | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 1 | mem-w3-100 | w3@100 | memory | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 1 | mem-w3u | w3:1000000@500 | memory | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 2 | re-w1-100 | w1@100 | node | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | re-w1-500 | w1@500 | node | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | re-w3-100 | w3@100 | node | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | ck-w1-1 | w1@100+1i | node | CH9.1 (A18) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | ck-w1-500 | w1@500+10i | node | CH9.1 (A18) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | ck-w3-10 | w3@100+10i | node | CH9.1 (A18) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | ckc-w1-1 | w1@100+1i/constant | node | CH9.1 (A18) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | ckc-w1-10 | w1@100+10i/constant | node | CH9.1 (A18) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | ckc-w1-500 | w1@500+10i/constant | node | CH9.1 (A18) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | yk-w1-1 | w1:1000000@i1 | node | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | yk-w1-100 | w1:1000000@i100 | node | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | yk-w3-1 | w3:1000000@i1 | node | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | yk-w3-10 | w3:1000000@i10 | node | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | yk-w3-100 | w3:1000000@i100 | node | CH9.1 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | dp-w3-100 | w3@100 | node | CH9.1 (CH9.0) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | fft-w1-500 | w1@500 | rustfft | CH9.1 (A20) | run | not run | L: CH9.1d (beyond the two-hour budget) |
| 2 | fft-w3-100 | w3@100 | rustfft | CH9.1 (A20) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 2 | v8-w1-100 | w1@100 | vec8 | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 2 | v8-w1-500 | w1@500 | vec8 | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 2 | v8-w3-100 | w3@100 | vec8 | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 2 | pot-w1-100 | w1@100 | pot | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 2 | pot-w1-500 | w1@500 | pot | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 2 | pot-w3-100 | w3@100 | pot | CH9.1 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 3 | b11-w1-10 | w1@10/constant | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b11-w1-30 | w1@30/constant | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b11-w1-100 | w1@100/constant | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b11-w2-10 | w2@10/constant | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b11-w2-30 | w2@30/constant | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b11-w2-100 | w2@100/constant | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b11-w3-10 | w3@10/constant | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b11-w3-30 | w3@30/constant | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b11-pw-500 | w1@500/planewave | node,cross | 2026-11-24 B11 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | m16-350 | w1@350/constant | cross | 2026-11-24 M16 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | m16-700 | w1@700/constant | cross | 2026-11-24 M16 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | m22-100 | w1@100.53/constant | cross | 2026-11-25 M22 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | m22-500 | w1@502.65/constant | cross | 2026-11-25 M22 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | m21-750 | w2@750/constant | cross | 2026-11-25 M21 (B24) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | m21-1000 | w2@1000/constant | cross | 2026-11-25 M21 (B24) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b16-w1-500 | w1@500 | boxes | 2026-11-25 B16 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b16-w2-500 | w2@500 | boxes | 2026-11-25 B16 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 3 | b14-cube | laplace:cube:1000000 | laplace | 2026-11-24 B14 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 3 | b14-sphere | laplace:sphere:1000000 | laplace | 2026-11-24 B14 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 3 | b15-const | laplace:sphere:1000000/constant | laplace | 2026-11-24 B15 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 4 | m26-re-30 | grid:1000000@30/constant | cross | 2026-12-03 M26 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 4 | m26-re-100 | grid:1000000@100/constant | cross | 2026-12-03 M26 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 4 | m26-yk-10 | grid:1000000@i10/constant | cross | 2026-12-03 M26 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 4 | m26-yk-100 | grid:1000000@i100/constant | cross | 2026-12-03 M26 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 5 | m33-5 | grid:1000000@100+5i/constant | cross | 2026-12-08 M33 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 5 | m33-10 | grid:1000000@100+10i/constant | cross | 2026-12-08 M33 | not run | not run | K: CH9.1d, after CH9.1a2; L: CH9.1d, after CH9.1a2 |
| 5 | m18-30 | w1:716000@100 | cross | 2026-12-08 M18 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 5 | m18-40 | w1:1274000@100 | cross | 2026-12-08 M18 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 5 | m18-250 | w1:4478000@250 | cross | 2026-12-08 M18 | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 6 | t1-w1-500 | w1@500 | t1 | CH9.1 (B6) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 6 | t1-w2-100 | w2@100 | t1 | CH9.1 (B6) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 6 | t1-w3-100 | w3@100 | t1 | CH9.1 (B6) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 6 | t1-w3u-500 | w3:1000000@500 | t1 | CH9.1 (B6) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 6 | w1-1000 | w1@1000 | node | CH9.1 (CH4.5) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |
| 6 | pw-1000 | w1@1000/planewave | node | CH9.1 (CH4.5) | not run | not run | K: CH9.1d (beyond the two-hour budget); L: CH9.1d (beyond the two-hour budget) |

- K: not run 79, run 20
- L: not run 81, run 18

</details>

## Reproduction

```sh
tools/kathleen/sync.sh; tools/gh200/sync.sh
R=/scratch/scratch/ucahtbe/fmm
ROWS='^(w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|ck-w1-10|yk-w1-10|dp-w1-100|cd-w1-100'
tools/kathleen/submit.sh --time=01:30:00 --exclude=node-c11b-004,node-c11b-013,node-c11a-011 -- run.sbatch \
    'cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d' \
    "set -e; O=$R/runs/ch9-1c2/node; mkdir -p \$O; cd $R/runs/ch9-1b/node; cp -r time t1 time-*.md t1-*.md grid-*.md time-eps.txt \$O/" \
    "EPS=T3 SPLITS='40x1 4x10 2x20 1x40' TIER=1,2 ROWS='$ROWS|t1-w1-100)\$' tools/helmholtz/ch9-1-runs.sh $R/runs/ch9-1c2/node problems ours"
# locust, from /data/ucahtbe/fmm/tbetcke/h-ch9-1c2, detached, after copying runs/ch7-6/node's time/, time-*.md, grid-*.md:
EPS=T3 SPLITS="72x1 4x18 2x36 1x72" DEVICE_SPLITS=1x72 GATE=1 TIER=1,2 ROWS="$ROWS)\$" \
    tools/helmholtz/ch9-1-runs.sh /data/ucahtbe/runs/ch9-1c2/node problems ours
# The trace on each machine: `flagged` into <out-dir>/trace.txt, then the stage `trace`.
D=fmm-archive/kathleen/runs/ch9-1c2/node; L=fmm-archive/locust/runs/ch9-1c2/node; G=fmm-archive/locust/runs/ch7-6/grid-k
python3 tools/helmholtz/ch9-1c-tables.py compare $D --machine K          # and flagged, trace, splits
python3 tools/helmholtz/ch9-1c-tables.py versus fmm-archive/kathleen/runs/ch9-1b/node-current $D
python3 tools/helmholtz/ch9-1c-tables.py compare $L --machine L --grid-dir $G   # and flagged, trace, splits, device
python3 tools/helmholtz/ch9-1c-tables.py versus fmm-archive/locust/runs/ch7-6/node $L
python3 tools/helmholtz/ch9-1c-tables.py notrun K=fmm-archive/kathleen/runs/ch9-1b/node L=fmm-archive/locust/runs/ch7-6/node --rows "K=…;L=…"
```
