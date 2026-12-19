# Helmholtz CH9.1d1: the matrix beyond the two-hour budget, real k and Laplace

Helmholtz task CH9.1d1 ([docs/helmholtz/tasks/CH9.1d.md](../../docs/helmholtz/tasks/CH9.1d.md)), the first part of CH9.1d:
the rows of `tools/helmholtz/ch9-1-matrix.txt` that the two-hour campaigns (CH9.1b on Kathleen, CH7.6 on locust, ours
rerun in CH9.1c2) left out, at real k and Laplace's, run at the final defaults or closed with a reason, and the gate
findings that asked CH9.1 for them: B11, B14, B15, B16, M16, M18, M21 (with B24), M22, M26 at real k, B19, A20 and G9.
Yukawa's and complex k's rows (A18, `yk-*`, `ck-*`, `ckc-*`, `m26-yk-*`, M33), CH6.1i and A22 are CH9.1d2's, under group
D's defaults (#420): §10. The two machines are reported apart and never pooled (B41). Nothing here was
timed on the M6; the M6's rows are accuracy only.

**What ran.** Ours from branch `tbetcke/h-ch9-1d` on `main` at d0cf1ae0 (groups B and C merged: `FormChoice::Matrices`,
the device residency; the host's defaults unchanged by the later #414–#417), release builds, rustc 1.99.0, BLAS threads
1, `compare --settings defaults` (`Case::defaults`: every builder setting the library's). The protocol (plan decisions
2–5): FMM3D v2.1.0's timed launches at REPEAT 1, launches a and b; the matches closest and fastest within 5 % (B13) on
Kathleen's grid (locust's matches from it, as CH7.6); each row at its matrix ε (tier 1's `node` rows D1, every other T3;
the `levels` rows D1, for G9's 10⁻⁷); ours on Kathleen at the node's split 4 × 10 and 1 × 40; on locust at 4 × 18 and
1 × 72 for `t1a`, at 4 × 18 alone from `t1b` on (the user's cut, below). The campaign script
`tools/helmholtz/tasks/ch9-1d-runs.sh` (its steps), the tables `tools/helmholtz/ch9-1c-tables.py`.

| machine | job or launch | steps | launches | time |
| --- | --- | --- | ---: | --- |
| Kathleen | 693679 (`singlenode`) | the release build | – | 07:20–07:24 |
| Kathleen | 693682 (node-c11a-012) | `grid`: FMM3D's errors over 14 eps, both builds, every `node` row (CH4.5's grid imported for W1 at kD = 1000) | 582 | 07:24–09:56 |
| Kathleen | 693683 (node-c11a-012), 693715 (node-c11a-020) | `t1a` (tier 1 at D1: W1 at kD = 100, 500, W2 at 500, W3 at 100, W3 at 10⁶ and kD = 500, the `lv-*` rows); `t1a-levels` (the `lv-*` rows' matches again at D1) | 238 | 09:57–11:10, 13:54–14:05 |
| Kathleen | 693700 (node-c11a-020) | `a`: `t1-*`, `mem-*`, `re-*`, the dipoles, `fft-*` | 314 | 09:57–10:58 |
| Kathleen | 693712 (node-c11a-020) | `b`: `pot-*`, `b11-*`, M16, M22, M26 (real k), M18; `c`: `v8-*`, M21 | 519 | 10:58–13:54 |
| Kathleen | 693714 (node-c11a-012), 693813 (node-c11b-008) | `t1b` (tier 1's other rows at D1), `d` (Laplace's rows, B15 under Batched, B16, W1 at kD = 1000), `e` (the plane wave at kD = 1000; cut by 693714's limit, rerun alone) | 1,002 | 11:12–17:11, 17:15–18:20 |
| Kathleen | 693684 (4 nodes `small`, from node-c11a-122) | `nodes2`, `nodes4`: CH9.1b's multi-node rows at the closing defaults | 96 | 12:46–12:55 |
| Kathleen | 693815 (node-c11b-015) | `trace`: the 8 flagged cases | 16 | 78 s |
| Kathleen | 693820 (node-c11b-011) | `t1-cross`: tier 1's crosscheck at T3 (`t1a`, `t1b` had none; decision 8) | 200 | 18:58–19:26 |
| locust | detached, `GATE=1` | `t1a`, then (17:14, the cut) `t1b`, `a`, `b`, `c`, `d`, `e` | 1,438 | 16:09–22:48 |
| locust | detached, `GATE=1` | `trace`: the 5 flagged cases | – | see §2 |
| the M6 | `ch9-1d-runs.sh m6`, `m6-t1` (accuracy only) | `helmholtz_boxes --study single` on the closed accuracy rows and tier 1's new rows | – | see §3 |

Every launch exited 0 but FMM3D's own failures at its coarse eps: Kathleen's `v8-w1-500` grid at 10⁻³ (`fastker`, out of
memory; its matches from the other eps, as CH9.1a2a's 3·10⁻³), and in the crosschecks at 10⁻³ `m18-250` (`default`) and
`m21-750` (`fastker`; `ier = 8`, the plane-wave workspace) and `m21-1000` (`fastker`, out of memory): those FMM3D cells are
missing, ours ran on every row and ε. On locust the other users' CPU before a launch was at most 50 % of one core; the gate
repeated the launches contended during their run (`ours-w3-100-1e-8-4x18-b` 145 %, `ours-clus-1-1e-8-4x18-b` 126 %);
Laplace's FMM3D launch of `b14-sphere` (one launch for its sweep, match and timed calls) peaked at 109 % unrepeated.

**The user's cut of locust's run** (2026-12-18, relayed by fmm-8a, kept after CH7.7 turned out to need no locust): ours on
locust at the node's split 4 × 18 alone from `t1b` on; the accuracy-only rows (`m16-*`, `m22-*`, `m26-re-*`, `m18-*`,
`m21-*`) and the one-thread rows (`t1-*`) closed on locust, "covered on Kathleen; locust cut by the user, 2026-12-18", the
accuracy rows' NEON evidence ours only on the M6 (the user, the same day; §3). The run was stopped at 17:13 in `t1b`'s
`ours` stage and relaunched at 17:14; `t1b`'s partial outputs are kept apart, unread.

Raw outputs: `fmm-archive/{kathleen,locust,m6}/runs/ch9-1d` beside the repository, never in it (`merged/`: each machine's
steps in one directory for the tables).
## Summary

1. **Ours ÷ FMM3D at matched accuracy**, build + one evaluation against FMM3D's faster build's call, closest match (CH9.1c's
   reading; a run at several ε counted once):

   | machine | node runs | closest: gmean (range) | within 5 %: gmean (range) | flagged > 1.1× | one thread |
   | --- | ---: | --- | --- | ---: | --- |
   | Kathleen (AVX-512, 40 cores) | 216 | 0.35 (0.05–1.82) | 0.36 (0.05–1.82) | 8 | 12 runs, 0.41 (0.30–0.52) |
   | locust (NEON, 72 cores) | 224 | 0.29 (0.07–1.58) | 0.29 (0.07–2.46) | 5 | closed (the cut) |

   By family (closest, Kathleen / locust): tier 1's 27 rows 0.37 / 0.29; real charges 0.24 / 0.21; potentials only 0.25 /
   0.24; dipoles 0.37 / 0.34, charges and dipoles 0.43 / 0.32; 8 vectors 0.41 / 0.28; B11's constant densities and the
   plane wave 0.45 / 0.40; W1 and the plane wave at kD = 1000 (tier 6) 0.05–0.08 on both.
2. **Every flag traced** (§2). Kathleen: seven are the build on small trees (W1, W2, W3 at kD ≤ 30, B11's twins), FMM3D's
   tree and lists against our build, no level of our evaluation above FMM3D's: CH4.7's cause, smaller than in CH9.1c (9 →
   7 such runs on Kathleen with `FormChoice::Matrices`). One is new: `v8-w3-100` at 10⁻³ (8 vectors), our P2P 11.3 s against
   FMM3D's 5.5 s and RCR's levels 4–5 9.3 s against 0.9 s at level 5: our evaluation with 8 vectors costs 7.7× one vector's
   where FMM3D's vectorised call costs 2.5×. **Follow-up CH9.2** (several vectors per call), off the list. locust: all five are the build on small
   trees (W2 at kD = 10 at 10⁻⁵ to 10⁻⁷, B11's W2 and W3 at kD = 10 at 10⁻⁶; our build +17–28 ms over FMM3D's tree and lists, no
   level of ours above FMM3D's by more than 4 ms).
3. **Accuracy** (§3). Kathleen's 141 crosscheck cases (tier 1 at T3, B11, M16, M18, M21, M22, M26 at real k): ours within ε
   at every target against FMM3D at 10⁻¹² (at most 0.39 ε on φ, 0.69 ε on ∇φ) and at the samples (0.93 ε, `m21-750` at 10⁻⁶
   ∇φ); the worst box within D1 (kD ≤ 500) at most 25.8 ε (B11's plane wave at kD = 500, 10⁻⁸, ∇φ), just past it 37.9 ε
   (M22 at kD = 502.65, 10⁻⁶, φ), under §9.1's 100 ε; beyond D1 (kD = 700, 750, 1000) up to 212 ε (M21, W2 constant at kD = 1000, 10⁻⁸, ∇φ), reported, not gated (§9.1). **M22**: at kD = 2πn φ's
   all-target error is 2.4–2.8× the neighbouring W1@100's (the finding's estimate: up to 5×), ∇φ unchanged, within ε.
   **B19** on the real-k constant densities: the all-target ℓ2 is 0.47–2.11× the samples' (B19's 4–9× was Yukawa's W1@16;
   CH9.1d2 has `m26-yk-*`). **M16, M18, M26**: within ε, worst boxes at most 21.6, 10.9 and 16.0 ε. NEON's (the M6, ours
   only, 68 cases of 23 rows): within ε at the samples (at most 0.44 ε), the worst box at most 40.2 ε (M22 at kD = 502.65,
   10⁻⁶; Kathleen 37.9 ε), each case's within 0.34–3.4× Kathleen's (two measures: the M6's box over `helmholtz_boxes`'
   sampled and refined reference, Kathleen's over every point against FMM3D at 10⁻¹²); `m21-750` did not finish there (its reference
   direct sum beyond the launch's 2 h on 6 cores, both ε) and `m21-1000` did not fit.
4. **G9** (§4): the far field per level at 10⁻⁷ and 10⁻⁸, ours (M2L + P2L + M2P) over FMM3D's (M2L, lists 3 and 4, setup):
   W1 at kD = 500 0.03–0.05 on Kathleen and 0.05–0.09 on locust, W1 at kD = 100 0.09–0.33 and 0.10–0.44, W3 at kD = 100
   0.63–0.71 and 0.31–0.37. FMM3D's setup per call (its plane-wave tables) is most of its far field on W1's coarse levels.
5. **B16** (§3, CH4.4b's mapping under the default, W1 and W2 at kD = 500): the worst box (the larger of φ's and ∇φ's) 8.7–21.4 ε on both machines, RCR in place of
   the default's form moving it by at most 5 %; the
   largest part of the error the diagonal form's coarse levels (level 2 at 10⁻³ and 10⁻⁸ on W1, levels 2–4 on W2) and at
   10⁻⁶ W2's deepest level (8, the waves; ∇φ's share 0.47–0.52).
6. **Memory** (§5), two measures: ours' Pss per node at its peak at the node's split, Kathleen 3.4–10.0 GB (4 × 10; 2.6–7.6
   at 1 × 40), locust 4.7–12.9 GB (4 × 18), against FMM3D's launch peak at the closest match, Kathleen 4.0–51.2 GB and locust
   5.2–119.5 GB, the largest at FMM3D's coarse eps (locust's 119.5 GB `default` at 3·10⁻³ on W3 at kD = 100; `fastker`
   15.7 GB there).
7. **Laplace** (§6; B14, B15), the default (Auto → PlaneWave), one vector, build + evaluation over FMM3D's fastest call: at
   p = 12 Kathleen 0.37–0.64× `lfmm3d`'s `default` and 0.92–1.47× its `fastker`, locust 0.30–0.54× and 0.46–0.49×; at p = 8
   Kathleen 1.13–2.06×, locust 0.47–1.50×, our build the larger part (on the sphere at p = 8 the plan takes 1.45 s of 1.82 s
   on Kathleen, more than the whole build at p = 12, 0.66 s; locust the same, 0.54 against 0.21 s): Laplace's leaf of 64
   points below p = 12 (128 from p = 12) leaves the sphere's tree 55 % empty boxes, which group G's empty-box rule (CH4.0g,
   CH4.0k; #426, merged after these runs) leaves out; the sphere rows rerun after it in CH9.1d2's campaign (group G's Also). On Kathleen with 8 vectors ours is 0.19–1.10× and on one thread 0.24–1.52× (locust 0.18–0.74× and 0.15–0.74×).
   **B15 holds**: on the constant-density sphere PlaneWave's errors are 0.95–1.20× Batched's (the plan's bound 1.5×);
   B15's p = 8 is off matched (FMM3D's plateau, 8.6× ours' error, CH9.1a2b2), named.
8. **Multi-node rows** (§7), CH9.1b's at the closing defaults (the top's cap 1 GiB, `MultipoleBuffers::Shared`): strong
   efficiency from one node's best to 4 nodes 0.54–1.09 on build + evaluation and 0.60–0.93 on the evaluation (CH9.1b:
   0.46–0.74 and 0.61–0.92).
9. **A20** (§8): the rustfft φ step within 1 % of the product's errors, its build + evaluation 0.93–1.01× the product's
   (W1 at kD = 500 0.93–0.98×, W3 at kD = 100 1.00–1.01×).
10. **Closed rows** (§9): on both machines `t1-w1-500`, `t1-w3-100`, `t1-w3u-500` (decision 5: 13.5 h on Kathleen and
   18.7 h on locust; B6 answered by four `t1` rows); `m21-1000` and the 10⁻⁸ of `m16-700`, `m21-750` on the M6 (memory); on
   locust the user's cut. FMM3D's `fastker` on locust stays scalar (decision 6; CH9.1c §5).
## 1. The comparison per machine

`ch9-1c-tables.py compare <merged> --machine K|L --grid-dir <Kathleen's grid>` (CH9.1c's reading, fixed before the
campaigns: ours build + one evaluation, the faster of launches a and b, at the better of the splits run; FMM3D's faster
build's call within a factor 10 of the closer build's match; µs below 0.1 s; a run at several ε with one checksum and
the same matches counted once; flagged above 1.1×). Off matched, named: `v8-w1-500` at 10⁻³ (FMM3D's coarse eps out of
memory, its closest eps 2,057× off; 0.09 there), and wherever the "(factor)" of a match exceeds 10 (FMM3D's error steps).

#### Kathleen

<details><summary>Every case (`compare`)</summary>

| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB (growth, ranks summed) | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | FMM3D GB (peak) | flag |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| w1-10 | w1@10 | ours (avx512) | node | 1e-3 | 1x40 | 0.001732 | 0.002483 | 0.004215 | 0.00 | default, 1e-4 (1.3), 0.007247, 0.000541 | 0.58 | 0.37 | 1 | fastker, 1e-3 (1.6), 0.002642, 0.000604 | 1.60 | 1.22 | 11 | 0.00 | **within** |
| w1-10 | w1@10 | ours (avx512) | node | 1e-4 | 1x40 | 0.001663 | 0.002486 | 0.004149 | 0.00 | default, 1e-4 (1.3), 0.007247, 0.000541 | 0.57 | 0.37 | 1 | fastker, 1e-3 (1.6), 0.002642, 0.000604 | 1.57 | 1.22 | 11 | 0.00 | **within** (= 1e-3) |
| w1-10 | w1@10 | ours (avx512) | node | 1e-5 | 1x40 | 0.001638 | 0.002482 | 0.004120 | 0.00 | default, 1e-4 (1.3), 0.007247, 0.000541 | 0.57 | 0.37 | 1 | fastker, 1e-3 (1.6), 0.002642, 0.000604 | 1.56 | 1.22 | 11 | 0.00 | **within** (= 1e-3) |
| w1-10 | w1@10 | ours (avx512) | node | 1e-6 | 1x40 | 0.001698 | 0.002474 | 0.004172 | 0.00 | default, 1e-4 (1.3), 0.007247, 0.000541 | 0.58 | 0.37 | 1 | fastker, 1e-3 (1.6), 0.002642, 0.000604 | 1.58 | 1.21 | 11 | 0.00 | **within** (= 1e-3) |
| w1-10 | w1@10 | ours (avx512) | node | 1e-7 | 1x40 | 0.001682 | 0.002488 | 0.004170 | 0.00 | default, 1e-4 (1.3), 0.007247, 0.000541 | 0.58 | 0.37 | 1 | fastker, 1e-3 (1.6), 0.002642, 0.000604 | 1.58 | 1.22 | 11 | 0.00 | **within** (= 1e-3) |
| w1-10 | w1@10 | ours (avx512) | node | 1e-8 | 1x40 | 0.001718 | 0.002482 | 0.004200 | 0.00 | default, 1e-4 (1.3), 0.007247, 0.000541 | 0.58 | 0.37 | 1 | fastker, 1e-3 (1.6), 0.002642, 0.000604 | 1.59 | 1.22 | 11 | 0.00 | **within** (= 1e-3) |
| w1-30 | w1@30 | ours (avx512) | node | 1e-3 | 4x10 | 0.016206 | 0.004415 | 0.020621 | 0.03 | fastker, 3e-3 (5.8), 0.025643, 0.001540 | 0.80 | 0.18 | 1 | fastker, 3e-3 (5.8), 0.025643, 0.001540 | 0.80 | 0.18 | 1 | 0.02 |  |
| w1-30 | w1@30 | ours (avx512) | node | 1e-4 | 4x10 | 0.017621 | 0.004958 | 0.022579 | 0.03 | fastker, 3e-3 (76.6), 0.025643, 0.001540 | 0.88 | 0.21 | 1 | fastker, 3e-3 (76.6), 0.025643, 0.001540 | 0.88 | 0.21 | 1 | 0.02 |  |
| w1-30 | w1@30 | ours (avx512) | node | 1e-5 | 4x10 | 0.018401 | 0.005262 | 0.023663 | 0.04 | default, 3e-4 (22.6), 0.062193, 0.001819 | 0.38 | 0.09 | 1 | default, 3e-4 (22.6), 0.062193, 0.001819 | 0.38 | 0.09 | 1 | 0.03 |  |
| w1-30 | w1@30 | ours (avx512) | node | 1e-6 | 4x10 | 0.020465 | 0.006048 | 0.026513 | 0.06 | default, 3e-4 (3.9), 0.062193, 0.001819 | 0.43 | 0.10 | 1 | default, 3e-4 (3.9), 0.062193, 0.001819 | 0.43 | 0.10 | 1 | 0.03 |  |
| w1-30 | w1@30 | ours (avx512) | node | 1e-7 | 1x40 | 0.021953 | 0.014362 | 0.036315 | 0.04 | default, 1e-5 (2.8), 0.077273, 0.002129 | 0.47 | 0.19 | 1 | default, 1e-5 (2.8), 0.077273, 0.002129 | 0.47 | 0.19 | 1 | 0.03 |  |
| w1-30 | w1@30 | ours (avx512) | node | 1e-8 | 1x40 | 0.032925 | 0.019512 | 0.052437 | 0.06 | default, 1e-8 (6.4), 0.115, 0.002139 | 0.45 | 0.17 | 1 | default, 3e-8 (6.4), 0.109, 0.001947 | 0.48 | 0.18 | 1 | 0.06 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.075737 | 0.059336 | 0.135 | 0.22 | fastker, 3e-3 (22.8), 0.408, 0.007784 | 0.33 | 0.15 | 1 | fastker, 3e-3 (22.8), 0.408, 0.007784 | 0.33 | 0.15 | 1 | 0.69 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-4 | 4x10 | 0.084625 | 0.057970 | 0.143 | 0.24 | fastker, 3e-4 (15.4), 0.426, 0.005844 | 0.33 | 0.14 | 1 | fastker, 3e-4 (15.4), 0.426, 0.005844 | 0.33 | 0.14 | 1 | 0.34 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-5 | 4x10 | 0.091079 | 0.066011 | 0.157 | 0.28 | fastker, 3e-4 (1.8), 0.426, 0.005844 | 0.37 | 0.16 | 1 | fastker, 3e-4 (1.8), 0.426, 0.005844 | 0.37 | 0.16 | 1 | 0.34 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.100 | 0.071644 | 0.172 | 0.30 | fastker, 1e-5 (4.1), 0.475, 0.005896 | 0.36 | 0.15 | 1 | fastker, 3e-4 (4.1), 0.426, 0.005844 | 0.40 | 0.17 | 1 | 0.36 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-7 | 4x10 | 0.113 | 0.121 | 0.234 | 0.39 | fastker, 3e-7 (14.2), 0.604, 0.005779 | 0.39 | 0.20 | 1 | fastker, 3e-7 (14.2), 0.604, 0.005779 | 0.39 | 0.20 | 1 | 0.46 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.147 | 0.184 | 0.331 | 0.39 | fastker, 3e-7 (1.2), 0.604, 0.005779 | 0.55 | 0.31 | 1 | fastker, 3e-7 (1.2), 0.604, 0.005779 | 0.55 | 0.31 | 1 | 0.46 |  |
| w1-250 | w1@250 | ours (avx512) | node | 1e-3 | 4x10 | 0.300 | 0.329 | 0.629 | 0.98 | fastker, 3e-3 (2.2), 4.319, 0.041485 | 0.15 | 0.08 | 1 | fastker, 3e-3 (2.2), 4.319, 0.041485 | 0.15 | 0.08 | 1 | 5.92 |  |
| w1-250 | w1@250 | ours (avx512) | node | 1e-4 | 4x10 | 0.332 | 0.362 | 0.694 | 1.11 | fastker, 3e-3 (40.3), 4.319, 0.041485 | 0.16 | 0.08 | 1 | fastker, 3e-3 (40.3), 4.319, 0.041485 | 0.16 | 0.08 | 1 | 5.92 |  |
| w1-250 | w1@250 | ours (avx512) | node | 1e-5 | 4x10 | 0.368 | 0.423 | 0.791 | 1.25 | fastker, 1e-5 (7.9), 4.968, 0.034932 | 0.16 | 0.09 | 1 | fastker, 3e-4 (7.9), 4.425, 0.036548 | 0.18 | 0.10 | 1 | 2.18 |  |
| w1-250 | w1@250 | ours (avx512) | node | 1e-6 | 4x10 | 0.386 | 0.467 | 0.853 | 1.34 | fastker, 3e-5 (1.4), 4.824, 0.035348 | 0.18 | 0.10 | 1 | fastker, 3e-4 (1.4), 4.425, 0.036548 | 0.19 | 0.11 | 1 | 2.16 |  |
| w1-250 | w1@250 | ours (avx512) | node | 1e-7 | 4x10 | 0.423 | 0.698 | 1.121 | 1.51 | fastker, 3e-5 (20.0), 4.824, 0.035348 | 0.23 | 0.15 | 1 | fastker, 3e-4 (20.1), 4.425, 0.036548 | 0.25 | 0.16 | 1 | 2.16 |  |
| w1-250 | w1@250 | ours (avx512) | node | 1e-8 | 4x10 | 0.478 | 0.952 | 1.430 | 1.80 | fastker, 3e-7 (7.1), 6.059, 0.034760 | 0.24 | 0.16 | 1 | fastker, 3e-7 (7.1), 6.059, 0.034760 | 0.24 | 0.16 | 1 | 2.74 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-3 | 4x10 | 1.233 | 1.547 | 2.780 | 3.79 | fastker, 3e-3 (1.6), 31.869, 0.270 | 0.09 | 0.05 | 1 | fastker, 3e-3 (1.6), 31.869, 0.270 | 0.09 | 0.05 | 1 | 26.83 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-4 | 4x10 | 1.332 | 1.764 | 3.096 | 4.24 | fastker, 3e-3 (27.4), 31.869, 0.270 | 0.10 | 0.06 | 1 | fastker, 3e-3 (27.4), 31.869, 0.270 | 0.10 | 0.06 | 1 | 26.83 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-5 | 4x10 | 1.438 | 2.001 | 3.439 | 4.69 | fastker, 3e-4 (12.2), 33.522, 0.227 | 0.10 | 0.06 | 1 | fastker, 3e-4 (12.2), 33.522, 0.227 | 0.10 | 0.06 | 1 | 9.45 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-6 | 4x10 | 1.509 | 2.198 | 3.707 | 5.03 | fastker, 3e-4 (1.7), 33.522, 0.227 | 0.11 | 0.07 | 1 | fastker, 3e-4 (1.7), 33.522, 0.227 | 0.11 | 0.07 | 1 | 9.45 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-7 | 4x10 | 1.555 | 3.117 | 4.672 | 5.61 | fastker, 1e-5 (13.9), 37.438, 0.237 | 0.12 | 0.08 | 1 | fastker, 3e-4 (13.9), 33.522, 0.227 | 0.14 | 0.09 | 1 | 9.65 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-8 | 4x10 | 1.683 | 4.070 | 5.753 | 6.34 | fastker, 3e-9 (10.3), 51.569, 0.229 | 0.11 | 0.08 | 1 | fastker, 3e-7 (10.3), 44.610, 0.231 | 0.13 | 0.09 | 1 | 12.54 |  |
| w2-10 | w2@10 | ours (avx512) | node | 1e-3 | 1x40 | 0.002154 | 0.002930 | 0.005084 | 0.00 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.02 | 0.71 | 2 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.02 | 0.71 | 2 | 0.00 |  |
| w2-10 | w2@10 | ours (avx512) | node | 1e-4 | 1x40 | 0.002404 | 0.002927 | 0.005331 | 0.00 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.07 | 0.71 | 2 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.07 | 0.71 | 2 | 0.00 | (= 1e-3) |
| w2-10 | w2@10 | ours (avx512) | node | 1e-5 | 1x40 | 0.002194 | 0.002938 | 0.005132 | 0.00 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.03 | 0.71 | 2 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.03 | 0.71 | 2 | 0.00 | (= 1e-3) |
| w2-10 | w2@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.003860 | 0.001500 | 0.005360 | 0.02 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.08 | 0.36 | 2 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.08 | 0.36 | 2 | 0.00 | (= 1e-3) |
| w2-10 | w2@10 | ours (avx512) | node | 1e-7 | 4x10 | 0.003754 | 0.001554 | 0.005308 | 0.02 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.07 | 0.37 | 2 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.07 | 0.37 | 2 | 0.00 | (= 1e-3) |
| w2-10 | w2@10 | ours (avx512) | node | 1e-8 | 1x40 | 0.002172 | 0.002920 | 0.005092 | 0.00 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.02 | 0.70 | 2 | fastker, 1e-3 (1.7), 0.004977, 0.000833 | 1.02 | 0.70 | 2 | 0.00 | (= 1e-3) |
| w2-30 | w2@30 | ours (avx512) | node | 1e-3 | 4x10 | 0.023729 | 0.010226 | 0.033955 | 0.04 | fastker, 1e-3 (2.9), 0.069702, 0.003327 | 0.49 | 0.15 | 1 | fastker, 3e-3 (2.9), 0.062955, 0.002924 | 0.54 | 0.17 | 1 | 0.04 |  |
| w2-30 | w2@30 | ours (avx512) | node | 1e-4 | 4x10 | 0.027091 | 0.013325 | 0.040416 | 0.06 | fastker, 1e-3 (9.1), 0.069702, 0.003327 | 0.58 | 0.20 | 1 | fastker, 3e-3 (9.1), 0.062955, 0.002924 | 0.64 | 0.22 | 1 | 0.04 |  |
| w2-30 | w2@30 | ours (avx512) | node | 1e-5 | 1x40 | 0.047802 | 0.026507 | 0.074309 | 0.06 | fastker, 1e-3 (63.2), 0.069702, 0.003327 | 1.07 | 0.40 | 2 | fastker, 3e-3 (63.3), 0.062955, 0.002924 | 1.18 | 0.44 | 2 | 0.04 | **within** |
| w2-30 | w2@30 | ours (avx512) | node | 1e-6 | 1x40 | 0.047853 | 0.027664 | 0.075517 | 0.06 | fastker, 3e-4 (11.6), 0.113, 0.002048 | 0.67 | 0.25 | 1 | fastker, 3e-4 (11.6), 0.113, 0.002048 | 0.67 | 0.25 | 1 | 0.06 |  |
| w2-30 | w2@30 | ours (avx512) | node | 1e-7 | 1x40 | 0.044381 | 0.062104 | 0.106 | 0.13 | fastker, 1e-5 (3.7), 0.133, 0.002112 | 0.80 | 0.47 | 1 | fastker, 3e-5 (3.7), 0.129, 0.002336 | 0.83 | 0.49 | 1 | 0.07 |  |
| w2-30 | w2@30 | ours (avx512) | node | 1e-8 | 1x40 | 0.045667 | 0.084049 | 0.130 | 0.12 | fastker, 1e-9 (1.8), 0.259, 0.002248 | 0.50 | 0.33 | 1 | fastker, 3e-8 (1.8), 0.221, 0.002137 | 0.59 | 0.38 | 1 | 0.13 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.094448 | 0.072450 | 0.167 | 0.24 | fastker, 3e-3 (17.9), 0.558, 0.012714 | 0.30 | 0.13 | 1 | fastker, 3e-3 (17.9), 0.558, 0.012714 | 0.30 | 0.13 | 1 | 0.91 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-4 | 4x10 | 0.101 | 0.080247 | 0.181 | 0.27 | fastker, 3e-4 (74.2), 0.712, 0.011241 | 0.25 | 0.11 | 1 | fastker, 3e-4 (74.2), 0.712, 0.011241 | 0.25 | 0.11 | 1 | 0.57 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-5 | 4x10 | 0.138 | 0.111 | 0.249 | 0.41 | fastker, 3e-4 (6.0), 0.712, 0.011241 | 0.35 | 0.16 | 1 | fastker, 3e-4 (6.0), 0.712, 0.011241 | 0.35 | 0.16 | 1 | 0.57 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.149 | 0.117 | 0.266 | 0.45 | fastker, 3e-5 (1.8), 0.763, 0.011760 | 0.35 | 0.16 | 1 | fastker, 3e-4 (1.8), 0.712, 0.011241 | 0.37 | 0.17 | 1 | 0.58 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-7 | 4x10 | 0.188 | 0.222 | 0.410 | 0.68 | fastker, 3e-7 (30.3), 1.153, 0.012285 | 0.36 | 0.19 | 1 | fastker, 3e-7 (30.3), 1.153, 0.012285 | 0.36 | 0.19 | 1 | 0.76 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-8 | 4x10 | 0.204 | 0.295 | 0.499 | 0.83 | fastker, 3e-7 (1.3), 1.153, 0.012285 | 0.43 | 0.26 | 1 | fastker, 3e-7 (1.3), 1.153, 0.012285 | 0.43 | 0.26 | 1 | 0.76 |  |
| w2-250 | w2@250 | ours (avx512) | node | 1e-3 | 4x10 | 0.405 | 0.436 | 0.841 | 1.21 | fastker, 3e-3 (2.1), 5.815, 0.087177 | 0.14 | 0.08 | 1 | fastker, 3e-3 (2.1), 5.815, 0.087177 | 0.14 | 0.08 | 1 | 11.50 |  |
| w2-250 | w2@250 | ours (avx512) | node | 1e-4 | 4x10 | 0.437 | 0.499 | 0.936 | 1.36 | fastker, 3e-3 (28.9), 5.815, 0.087177 | 0.16 | 0.09 | 1 | fastker, 3e-3 (28.9), 5.815, 0.087177 | 0.16 | 0.09 | 1 | 11.50 |  |
| w2-250 | w2@250 | ours (avx512) | node | 1e-5 | 4x10 | 0.500 | 0.612 | 1.112 | 1.74 | fastker, 3e-4 (44.0), 6.165, 0.072169 | 0.18 | 0.10 | 1 | fastker, 3e-4 (44.0), 6.165, 0.072169 | 0.18 | 0.10 | 1 | 4.33 |  |
| w2-250 | w2@250 | ours (avx512) | node | 1e-6 | 4x10 | 0.520 | 0.708 | 1.228 | 1.87 | fastker, 3e-4 (4.7), 6.165, 0.072169 | 0.20 | 0.12 | 1 | fastker, 3e-4 (4.7), 6.165, 0.072169 | 0.20 | 0.12 | 1 | 4.33 |  |
| w2-250 | w2@250 | ours (avx512) | node | 1e-7 | 4x10 | 0.574 | 1.153 | 1.727 | 2.32 | fastker, 3e-5 (19.5), 6.737, 0.073254 | 0.26 | 0.17 | 1 | fastker, 3e-4 (19.6), 6.165, 0.072169 | 0.28 | 0.19 | 1 | 4.39 |  |
| w2-250 | w2@250 | ours (avx512) | node | 1e-8 | 4x10 | 0.642 | 1.483 | 2.125 | 2.73 | fastker, 3e-7 (8.2), 9.115, 0.070969 | 0.23 | 0.16 | 1 | fastker, 3e-7 (8.2), 9.115, 0.070969 | 0.23 | 0.16 | 1 | 5.63 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-3 | 4x10 | 1.764 | 1.999 | 3.763 | 4.45 | fastker, 3e-3 (1.7), 38.332, 0.644 | 0.10 | 0.05 | 1 | fastker, 3e-3 (1.7), 38.332, 0.644 | 0.10 | 0.05 | 1 | 51.21 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-4 | 4x10 | 1.850 | 2.271 | 4.121 | 5.01 | fastker, 3e-3 (25.5), 38.332, 0.644 | 0.11 | 0.06 | 1 | fastker, 3e-3 (25.5), 38.332, 0.644 | 0.11 | 0.06 | 1 | 51.21 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-5 | 4x10 | 1.972 | 2.742 | 4.714 | 6.32 | fastker, 3e-4 (45.6), 40.164, 0.523 | 0.12 | 0.07 | 1 | fastker, 3e-4 (45.6), 40.164, 0.523 | 0.12 | 0.07 | 1 | 17.55 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-6 | 4x10 | 2.075 | 3.110 | 5.185 | 6.74 | fastker, 3e-4 (5.5), 40.164, 0.523 | 0.13 | 0.08 | 1 | fastker, 3e-4 (5.5), 40.164, 0.523 | 0.13 | 0.08 | 1 | 17.55 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-7 | 4x10 | 2.130 | 4.784 | 6.914 | 8.17 | fastker, 1e-5 (16.6), 44.990, 0.526 | 0.15 | 0.11 | 1 | fastker, 3e-4 (16.6), 40.164, 0.523 | 0.17 | 0.12 | 1 | 17.96 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-8 | 4x10 | 2.251 | 5.974 | 8.225 | 9.33 | fastker, 3e-7 (7.2), 55.641, 0.527 | 0.15 | 0.11 | 1 | fastker, 3e-7 (7.2), 55.641, 0.527 | 0.15 | 0.11 | 1 | 22.81 |  |
| w3-10 | w3@10 | ours (avx512) | node | 1e-3 | 1x40 | 0.006317 | 0.008289 | 0.014606 | 0.00 | fastker, 3e-3 (2.9), 0.012166, 0.001889 | 1.20 | 0.81 | 2 | fastker, 3e-3 (2.9), 0.012166, 0.001889 | 1.20 | 0.81 | 2 | 0.01 | **closest, within** |
| w3-10 | w3@10 | ours (avx512) | node | 1e-4 | 4x10 | 0.007866 | 0.005902 | 0.013768 | 0.02 | fastker, 3e-3 (3.7), 0.012166, 0.001889 | 1.13 | 0.57 | 2 | fastker, 3e-3 (3.7), 0.012166, 0.001889 | 1.13 | 0.57 | 2 | 0.01 | **closest, within** |
| w3-10 | w3@10 | ours (avx512) | node | 1e-5 | 1x40 | 0.016386 | 0.005699 | 0.022085 | 0.03 | fastker, 3e-3 (47.9), 0.012166, 0.001889 | 1.82 | 0.55 | 3 | fastker, 3e-3 (47.9), 0.012166, 0.001889 | 1.82 | 0.55 | 3 | 0.01 | **closest, within** |
| w3-10 | w3@10 | ours (avx512) | node | 1e-6 | 1x40 | 0.017680 | 0.006404 | 0.024084 | 0.03 | default, 3e-4 (1.1), 0.029711, 0.001841 | 0.81 | 0.23 | 1 | default, 3e-4 (1.1), 0.029711, 0.001841 | 0.81 | 0.23 | 1 | 0.02 |  |
| w3-10 | w3@10 | ours (avx512) | node | 1e-7 | 4x10 | 0.006781 | 0.006323 | 0.013104 | 0.03 | fastker, 1e-4 (1.6), 0.021216, 0.001349 | 0.62 | 0.32 | 1 | fastker, 1e-4 (1.6), 0.021216, 0.001349 | 0.62 | 0.32 | 1 | 0.01 |  |
| w3-10 | w3@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.007219 | 0.007129 | 0.014348 | 0.03 | fastker, 1e-4 (1.6), 0.021216, 0.001349 | 0.68 | 0.36 | 1 | fastker, 1e-4 (1.6), 0.021216, 0.001349 | 0.68 | 0.36 | 1 | 0.01 | (= 1e-7) |
| w3-30 | w3@30 | ours (avx512) | node | 1e-3 | 4x10 | 0.039974 | 0.073301 | 0.113 | 0.11 | fastker, 3e-3 (2.5), 0.210, 0.017953 | 0.54 | 0.38 | 1 | fastker, 3e-3 (2.5), 0.210, 0.017953 | 0.54 | 0.38 | 1 | 0.09 |  |
| w3-30 | w3@30 | ours (avx512) | node | 1e-4 | 4x10 | 0.042668 | 0.080843 | 0.124 | 0.11 | fastker, 3e-3 (27.1), 0.210, 0.017953 | 0.59 | 0.42 | 1 | fastker, 3e-3 (27.1), 0.210, 0.017953 | 0.59 | 0.42 | 1 | 0.09 |  |
| w3-30 | w3@30 | ours (avx512) | node | 1e-5 | 4x10 | 0.048874 | 0.081370 | 0.130 | 0.14 | fastker, 3e-4 (53.5), 0.255, 0.017764 | 0.51 | 0.34 | 1 | fastker, 3e-4 (53.5), 0.255, 0.017764 | 0.51 | 0.34 | 1 | 0.15 |  |
| w3-30 | w3@30 | ours (avx512) | node | 1e-6 | 4x10 | 0.076155 | 0.103 | 0.179 | 0.27 | fastker, 3e-4 (7.5), 0.255, 0.017764 | 0.70 | 0.43 | 1 | fastker, 3e-4 (7.5), 0.255, 0.017764 | 0.70 | 0.43 | 1 | 0.15 |  |
| w3-30 | w3@30 | ours (avx512) | node | 1e-7 | 1x40 | 0.099017 | 0.161 | 0.260 | 0.25 | fastker, 1e-5 (8.9), 0.287, 0.018097 | 0.90 | 0.60 | 1 | fastker, 3e-5 (8.9), 0.278, 0.017835 | 0.94 | 0.62 | 1 | 0.16 |  |
| w3-30 | w3@30 | ours (avx512) | node | 1e-8 | 1x40 | 0.102 | 0.187 | 0.289 | 0.26 | fastker, 1e-9 (2.1), 0.512, 0.018330 | 0.56 | 0.38 | 1 | fastker, 3e-8 (2.1), 0.433, 0.017960 | 0.67 | 0.45 | 1 | 0.30 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-3 | 4x10 | 1.335 | 2.946 | 4.281 | 2.49 | fastker, 3e-3 (22.8), 7.049, 0.992 | 0.61 | 0.49 | 1 | fastker, 3e-3 (22.8), 7.049, 0.992 | 0.61 | 0.49 | 1 | 15.71 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-4 | 4x10 | 1.379 | 3.221 | 4.600 | 3.06 | fastker, 3e-4 (23.4), 20.171, 0.894 | 0.23 | 0.17 | 1 | fastker, 3e-4 (23.4), 20.171, 0.894 | 0.23 | 0.17 | 1 | 8.95 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-5 | 4x10 | 1.394 | 2.863 | 4.257 | 4.92 | fastker, 3e-4 (2.6), 20.171, 0.894 | 0.21 | 0.15 | 1 | fastker, 3e-4 (2.6), 20.171, 0.894 | 0.21 | 0.15 | 1 | 8.95 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-6 | 4x10 | 1.389 | 3.137 | 4.526 | 5.10 | fastker, 3e-4 (5.5), 20.171, 0.894 | 0.22 | 0.16 | 1 | fastker, 3e-4 (5.5), 20.171, 0.894 | 0.22 | 0.16 | 1 | 8.95 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-7 | 4x10 | 1.439 | 6.092 | 7.531 | 8.11 | fastker, 3e-7 (27.3), 25.078, 0.894 | 0.30 | 0.25 | 1 | fastker, 3e-7 (27.3), 25.078, 0.894 | 0.30 | 0.25 | 1 | 11.97 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-8 | 4x10 | 1.469 | 6.963 | 8.432 | 8.63 | fastker, 3e-7 (1.7), 25.078, 0.894 | 0.34 | 0.29 | 1 | fastker, 3e-7 (1.7), 25.078, 0.894 | 0.34 | 0.29 | 1 | 11.97 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-3 | 4x10 | 0.415 | 1.225 | 1.640 | 1.93 | fastker, 3e-3 (16.2), 3.769, 0.166 | 0.44 | 0.34 | 1 | fastker, 3e-3 (16.2), 3.769, 0.166 | 0.44 | 0.34 | 1 | 6.56 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-4 | 4x10 | 0.460 | 1.296 | 1.756 | 2.15 | fastker, 3e-4 (9.5), 4.332, 0.175 | 0.41 | 0.31 | 1 | fastker, 3e-4 (9.5), 4.332, 0.175 | 0.41 | 0.31 | 1 | 8.07 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-5 | 4x10 | 0.477 | 1.358 | 1.835 | 2.27 | fastker, 3e-4 (1.8), 4.332, 0.175 | 0.42 | 0.33 | 1 | fastker, 3e-4 (1.8), 4.332, 0.175 | 0.42 | 0.33 | 1 | 8.07 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-6 | 4x10 | 0.487 | 1.469 | 1.956 | 2.33 | fastker, 1e-4 (8.1), 4.478, 0.165 | 0.44 | 0.34 | 1 | fastker, 3e-4 (8.1), 4.332, 0.175 | 0.45 | 0.35 | 1 | 8.11 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-7 | 4x10 | 0.495 | 1.859 | 2.354 | 2.91 | fastker, 3e-7 (18.6), 5.929, 0.174 | 0.40 | 0.32 | 1 | fastker, 3e-7 (18.6), 5.929, 0.174 | 0.40 | 0.32 | 1 | 9.74 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-8 | 4x10 | 0.671 | 2.113 | 2.784 | 3.36 | fastker, 3e-7 (1.8), 5.929, 0.174 | 0.47 | 0.37 | 1 | fastker, 3e-7 (1.8), 5.929, 0.174 | 0.47 | 0.37 | 1 | 9.74 |  |
| w3u-500 | w3:1000000@500 | ours (avx512) | node | 1e-3 | 4x10 | 1.327 | 3.127 | 4.454 | 4.08 | fastker, 3e-3 (1.6), 51.091, 0.163 | 0.09 | 0.06 | 1 | fastker, 3e-3 (1.6), 51.091, 0.163 | 0.09 | 0.06 | 1 | 3.97 |  |
| w3u-500 | w3:1000000@500 | ours (avx512) | node | 1e-4 | 4x10 | 1.402 | 3.388 | 4.790 | 4.63 | fastker, 3e-3 (28.6), 51.091, 0.163 | 0.09 | 0.07 | 1 | fastker, 3e-3 (28.6), 51.091, 0.163 | 0.09 | 0.07 | 1 | 3.97 |  |
| w3u-500 | w3:1000000@500 | ours (avx512) | node | 1e-5 | 4x10 | 1.508 | 3.771 | 5.279 | 5.13 | fastker, 3e-5 (7.2), 62.264, 0.172 | 0.08 | 0.06 | 1 | fastker, 3e-4 (7.3), 56.555, 0.174 | 0.09 | 0.07 | 1 | 5.08 |  |
| w3u-500 | w3:1000000@500 | ours (avx512) | node | 1e-6 | 4x10 | 1.580 | 4.115 | 5.695 | 5.59 | fastker, 3e-4 (1.2), 56.555, 0.174 | 0.10 | 0.07 | 1 | fastker, 3e-4 (1.2), 56.555, 0.174 | 0.10 | 0.07 | 1 | 5.00 |  |
| w3u-500 | w3:1000000@500 | ours (avx512) | node | 1e-7 | 4x10 | 1.660 | 4.519 | 6.179 | 6.04 | fastker, 3e-4 (15.0), 56.555, 0.174 | 0.11 | 0.08 | 1 | fastker, 3e-4 (15.0), 56.555, 0.174 | 0.11 | 0.08 | 1 | 5.00 |  |
| w3u-500 | w3:1000000@500 | ours (avx512) | node | 1e-8 | 4x10 | 1.613 | 6.941 | 8.554 | 8.37 | fastker, 3e-7 (10.0), 76.160, 0.164 | 0.11 | 0.09 | 1 | fastker, 3e-7 (10.0), 76.160, 0.164 | 0.11 | 0.09 | 1 | 6.30 |  |
| cube-1 | w4-cube:100000@1 | ours (avx512) | node | 1e-3 | 4x10 | 0.031727 | 0.058736 | 0.090463 | 0.08 | fastker, 1e-3 (4.3), 0.161, 0.017013 | 0.56 | 0.41 | 1 | fastker, 1e-3 (4.3), 0.161, 0.017013 | 0.56 | 0.41 | 1 | 0.04 |  |
| cube-1 | w4-cube:100000@1 | ours (avx512) | node | 1e-4 | 4x10 | 0.031982 | 0.067395 | 0.099377 | 0.09 | fastker, 1e-3 (26.5), 0.161, 0.017013 | 0.62 | 0.47 | 1 | fastker, 1e-3 (26.5), 0.161, 0.017013 | 0.62 | 0.47 | 1 | 0.04 |  |
| cube-1 | w4-cube:100000@1 | ours (avx512) | node | 1e-5 | 4x10 | 0.057086 | 0.076853 | 0.134 | 0.21 | fastker, 3e-4 (5.2), 0.179, 0.016290 | 0.75 | 0.47 | 1 | fastker, 3e-4 (5.2), 0.179, 0.016290 | 0.75 | 0.47 | 1 | 0.08 |  |
| cube-1 | w4-cube:100000@1 | ours (avx512) | node | 1e-6 | 4x10 | 0.057190 | 0.081309 | 0.138 | 0.22 | fastker, 1e-4 (1.1), 0.189, 0.016349 | 0.73 | 0.47 | 1 | fastker, 1e-4 (1.1), 0.189, 0.016349 | 0.73 | 0.47 | 1 | 0.09 |  |
| cube-1 | w4-cube:100000@1 | ours (avx512) | node | 1e-7 | 4x10 | 0.078068 | 0.141 | 0.219 | 0.38 | fastker, 3e-7 (18.2), 0.276, 0.016497 | 0.79 | 0.54 | 1 | fastker, 3e-7 (18.2), 0.276, 0.016497 | 0.79 | 0.54 | 1 | 0.18 |  |
| cube-1 | w4-cube:100000@1 | ours (avx512) | node | 1e-8 | 4x10 | 0.077047 | 0.160 | 0.237 | 0.40 | fastker, 3e-8 (18.1), 0.321, 0.016508 | 0.74 | 0.53 | 1 | fastker, 3e-8 (18.1), 0.321, 0.016508 | 0.74 | 0.53 | 1 | 0.20 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.031847 | 0.060319 | 0.092166 | 0.08 | fastker, 3e-3 (1.5), 0.164, 0.016604 | 0.56 | 0.41 | 1 | fastker, 3e-3 (1.5), 0.164, 0.016604 | 0.56 | 0.41 | 1 | 0.05 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-4 | 4x10 | 0.032119 | 0.066327 | 0.098446 | 0.09 | fastker, 3e-3 (10.8), 0.164, 0.016604 | 0.60 | 0.45 | 1 | fastker, 3e-3 (10.8), 0.164, 0.016604 | 0.60 | 0.45 | 1 | 0.05 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-5 | 4x10 | 0.060415 | 0.076036 | 0.136 | 0.22 | fastker, 3e-4 (8.7), 0.189, 0.016809 | 0.72 | 0.44 | 1 | fastker, 3e-4 (8.7), 0.189, 0.016809 | 0.72 | 0.44 | 1 | 0.09 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.061649 | 0.081029 | 0.143 | 0.23 | fastker, 3e-4 (1.1), 0.189, 0.016809 | 0.75 | 0.47 | 1 | fastker, 3e-4 (1.1), 0.189, 0.016809 | 0.75 | 0.47 | 1 | 0.09 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-7 | 4x10 | 0.083820 | 0.141 | 0.225 | 0.39 | fastker, 1e-5 (17.7), 0.210, 0.016695 | 1.07 | 0.73 | 2 | fastker, 1e-5 (17.7), 0.210, 0.016695 | 1.07 | 0.73 | 2 | 0.10 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.081713 | 0.162 | 0.244 | 0.41 | fastker, 1e-9 (5.6), 0.396, 0.016680 | 0.61 | 0.43 | 1 | fastker, 1e-8 (5.6), 0.353, 0.016698 | 0.69 | 0.48 | 1 | 0.23 |  |
| cube-100 | w4-cube:100000@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.067248 | 0.086379 | 0.154 | 0.23 | fastker, 3e-3 (25.9), 0.360, 0.016780 | 0.43 | 0.25 | 1 | fastker, 3e-3 (25.9), 0.360, 0.016780 | 0.43 | 0.25 | 1 | 0.31 |  |
| cube-100 | w4-cube:100000@100 | ours (avx512) | node | 1e-4 | 4x10 | 0.077153 | 0.093581 | 0.171 | 0.27 | fastker, 3e-4 (4.8), 0.447, 0.016492 | 0.38 | 0.22 | 1 | fastker, 3e-4 (4.8), 0.447, 0.016492 | 0.38 | 0.22 | 1 | 0.42 |  |
| cube-100 | w4-cube:100000@100 | ours (avx512) | node | 1e-5 | 4x10 | 0.084219 | 0.105 | 0.189 | 0.28 | fastker, 3e-4 (1.2), 0.447, 0.016492 | 0.42 | 0.24 | 1 | fastker, 3e-4 (1.2), 0.447, 0.016492 | 0.42 | 0.24 | 1 | 0.42 |  |
| cube-100 | w4-cube:100000@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.092588 | 0.107 | 0.200 | 0.32 | fastker, 3e-4 (15.9), 0.447, 0.016492 | 0.45 | 0.25 | 1 | fastker, 3e-4 (15.9), 0.447, 0.016492 | 0.45 | 0.25 | 1 | 0.42 |  |
| cube-100 | w4-cube:100000@100 | ours (avx512) | node | 1e-7 | 1x40 | 0.131 | 0.204 | 0.335 | 0.35 | fastker, 3e-7 (13.4), 0.650, 0.016665 | 0.52 | 0.32 | 1 | fastker, 3e-7 (13.4), 0.650, 0.016665 | 0.52 | 0.32 | 1 | 0.56 |  |
| cube-100 | w4-cube:100000@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.138 | 0.235 | 0.373 | 0.40 | fastker, 3e-8 (1.4), 0.713, 0.016393 | 0.52 | 0.34 | 1 | fastker, 3e-7 (1.4), 0.650, 0.016665 | 0.57 | 0.37 | 1 | 0.58 |  |
| sphere-1 | w4-sphere:100000@1 | ours (avx512) | node | 1e-3 | 4x10 | 0.039185 | 0.036645 | 0.075830 | 0.09 | fastker, 3e-3 (3.4), 0.138, 0.018803 | 0.55 | 0.31 | 1 | fastker, 3e-3 (3.4), 0.138, 0.018803 | 0.55 | 0.31 | 1 | 0.10 |  |
| sphere-1 | w4-sphere:100000@1 | ours (avx512) | node | 1e-4 | 4x10 | 0.039463 | 0.043368 | 0.082831 | 0.10 | fastker, 3e-3 (16.6), 0.138, 0.018803 | 0.60 | 0.36 | 1 | fastker, 3e-3 (16.6), 0.138, 0.018803 | 0.60 | 0.36 | 1 | 0.10 |  |
| sphere-1 | w4-sphere:100000@1 | ours (avx512) | node | 1e-5 | 4x10 | 0.066937 | 0.069819 | 0.137 | 0.26 | fastker, 3e-4 (6.6), 0.256, 0.015044 | 0.53 | 0.29 | 1 | fastker, 3e-4 (6.6), 0.256, 0.015044 | 0.53 | 0.29 | 1 | 0.08 |  |
| sphere-1 | w4-sphere:100000@1 | ours (avx512) | node | 1e-6 | 4x10 | 0.065006 | 0.081539 | 0.147 | 0.27 | fastker, 3e-4 (1.9), 0.256, 0.015044 | 0.57 | 0.34 | 1 | fastker, 3e-4 (1.9), 0.256, 0.015044 | 0.57 | 0.34 | 1 | 0.08 |  |
| sphere-1 | w4-sphere:100000@1 | ours (avx512) | node | 1e-7 | 4x10 | 0.084600 | 0.130 | 0.215 | 0.38 | fastker, 3e-7 (2.3), 0.358, 0.015489 | 0.60 | 0.38 | 1 | fastker, 3e-7 (2.3), 0.358, 0.015489 | 0.60 | 0.38 | 1 | 0.16 |  |
| sphere-1 | w4-sphere:100000@1 | ours (avx512) | node | 1e-8 | 4x10 | 0.085836 | 0.157 | 0.243 | 0.41 | fastker, 1e-8 (13.3), 0.408, 0.015307 | 0.59 | 0.40 | 1 | fastker, 1e-8 (13.3), 0.408, 0.015307 | 0.59 | 0.40 | 1 | 0.19 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.039318 | 0.035948 | 0.075266 | 0.09 | fastker, 1e-3 (1.4), 0.153, 0.019614 | 0.49 | 0.27 | 1 | fastker, 3e-3 (1.4), 0.139, 0.019146 | 0.54 | 0.30 | 1 | 0.14 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-4 | 4x10 | 0.040428 | 0.043590 | 0.084018 | 0.10 | fastker, 3e-3 (6.5), 0.139, 0.019146 | 0.60 | 0.36 | 1 | fastker, 3e-3 (6.5), 0.139, 0.019146 | 0.60 | 0.36 | 1 | 0.12 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-5 | 4x10 | 0.069334 | 0.071278 | 0.141 | 0.27 | fastker, 3e-4 (9.8), 0.257, 0.015487 | 0.55 | 0.30 | 1 | fastker, 3e-4 (9.8), 0.257, 0.015487 | 0.55 | 0.30 | 1 | 0.08 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.070878 | 0.088189 | 0.159 | 0.28 | fastker, 3e-4 (1.3), 0.257, 0.015487 | 0.62 | 0.37 | 1 | fastker, 3e-4 (1.3), 0.257, 0.015487 | 0.62 | 0.37 | 1 | 0.08 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-7 | 4x10 | 0.089610 | 0.132 | 0.222 | 0.38 | fastker, 3e-7 (3.2), 0.357, 0.015270 | 0.62 | 0.39 | 1 | fastker, 3e-7 (3.2), 0.357, 0.015270 | 0.62 | 0.39 | 1 | 0.16 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.090797 | 0.151 | 0.242 | 0.42 | fastker, 1e-7 (2.1), 0.385, 0.015334 | 0.63 | 0.41 | 1 | fastker, 1e-7 (2.1), 0.385, 0.015334 | 0.63 | 0.41 | 1 | 0.17 |  |
| sphere-100 | w4-sphere:100000@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.077662 | 0.055675 | 0.133 | 0.22 | fastker, 3e-3 (27.5), 0.424, 0.018490 | 0.31 | 0.14 | 1 | fastker, 3e-3 (27.5), 0.424, 0.018490 | 0.31 | 0.14 | 1 | 0.91 |  |
| sphere-100 | w4-sphere:100000@100 | ours (avx512) | node | 1e-4 | 4x10 | 0.088114 | 0.062118 | 0.150 | 0.26 | fastker, 3e-4 (13.6), 0.505, 0.015498 | 0.30 | 0.13 | 1 | fastker, 3e-4 (13.6), 0.505, 0.015498 | 0.30 | 0.13 | 1 | 0.34 |  |
| sphere-100 | w4-sphere:100000@100 | ours (avx512) | node | 1e-5 | 4x10 | 0.095513 | 0.071257 | 0.167 | 0.29 | fastker, 3e-4 (1.5), 0.505, 0.015498 | 0.33 | 0.15 | 1 | fastker, 3e-4 (1.5), 0.505, 0.015498 | 0.33 | 0.15 | 1 | 0.34 |  |
| sphere-100 | w4-sphere:100000@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.104 | 0.079785 | 0.184 | 0.32 | fastker, 1e-4 (4.1), 0.513, 0.015918 | 0.36 | 0.16 | 1 | fastker, 3e-4 (4.1), 0.505, 0.015498 | 0.36 | 0.16 | 1 | 0.35 |  |
| sphere-100 | w4-sphere:100000@100 | ours (avx512) | node | 1e-7 | 4x10 | 0.117 | 0.141 | 0.258 | 0.40 | fastker, 3e-8 (15.3), 0.749, 0.015269 | 0.34 | 0.19 | 1 | fastker, 3e-7 (15.3), 0.696, 0.015192 | 0.37 | 0.21 | 1 | 0.47 |  |
| sphere-100 | w4-sphere:100000@100 | ours (avx512) | node | 1e-8 | 4x10 | 0.175 | 0.192 | 0.367 | 0.66 | fastker, 3e-8 (1.4), 0.749, 0.015269 | 0.49 | 0.26 | 1 | fastker, 3e-7 (1.4), 0.696, 0.015192 | 0.53 | 0.28 | 1 | 0.47 |  |
| plum-1 | w4-plummer:100000@1 | ours (avx512) | node | 1e-3 | 4x10 | 0.066854 | 0.101 | 0.168 | 0.12 | fastker, 3e-3 (2.3), 0.370, 0.021232 | 0.45 | 0.29 | 1 | fastker, 3e-3 (2.3), 0.370, 0.021232 | 0.45 | 0.29 | 1 | 0.14 |  |
| plum-1 | w4-plummer:100000@1 | ours (avx512) | node | 1e-4 | 4x10 | 0.069388 | 0.128 | 0.197 | 0.13 | fastker, 3e-3 (12.9), 0.370, 0.021232 | 0.53 | 0.37 | 1 | fastker, 3e-3 (12.9), 0.370, 0.021232 | 0.53 | 0.37 | 1 | 0.14 |  |
| plum-1 | w4-plummer:100000@1 | ours (avx512) | node | 1e-5 | 4x10 | 0.098798 | 0.178 | 0.277 | 0.33 | fastker, 3e-4 (32.8), 0.770, 0.018164 | 0.36 | 0.24 | 1 | fastker, 3e-4 (32.8), 0.770, 0.018164 | 0.36 | 0.24 | 1 | 0.16 |  |
| plum-1 | w4-plummer:100000@1 | ours (avx512) | node | 1e-6 | 4x10 | 0.096490 | 0.197 | 0.293 | 0.35 | fastker, 3e-4 (4.0), 0.770, 0.018164 | 0.38 | 0.26 | 1 | fastker, 3e-4 (4.0), 0.770, 0.018164 | 0.38 | 0.26 | 1 | 0.16 |  |
| plum-1 | w4-plummer:100000@1 | ours (avx512) | node | 1e-7 | 4x10 | 0.129 | 0.413 | 0.542 | 0.65 | fastker, 1e-5 (29.8), 0.873, 0.018484 | 0.62 | 0.48 | 1 | fastker, 1e-4 (31.2), 0.811, 0.018745 | 0.67 | 0.52 | 1 | 0.17 |  |
| plum-1 | w4-plummer:100000@1 | ours (avx512) | node | 1e-8 | 1x40 | 0.171 | 0.464 | 0.635 | 0.33 | fastker, 3e-9 (10.0), 1.582, 0.019220 | 0.40 | 0.30 | 1 | fastker, 3e-8 (10.2), 1.404, 0.018762 | 0.45 | 0.33 | 1 | 0.38 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.066968 | 0.101 | 0.168 | 0.11 | fastker, 3e-3 (3.2), 0.381, 0.021597 | 0.44 | 0.28 | 1 | fastker, 3e-3 (3.2), 0.381, 0.021597 | 0.44 | 0.28 | 1 | 0.14 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-4 | 4x10 | 0.070299 | 0.130 | 0.200 | 0.13 | fastker, 3e-3 (18.6), 0.381, 0.021597 | 0.53 | 0.36 | 1 | fastker, 3e-3 (18.6), 0.381, 0.021597 | 0.53 | 0.36 | 1 | 0.14 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-5 | 4x10 | 0.102 | 0.174 | 0.276 | 0.34 | fastker, 3e-4 (18.4), 0.778, 0.028943 | 0.35 | 0.23 | 1 | fastker, 3e-4 (18.4), 0.778, 0.028943 | 0.35 | 0.23 | 1 | 0.16 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.101 | 0.199 | 0.300 | 0.36 | fastker, 3e-4 (2.3), 0.778, 0.028943 | 0.39 | 0.27 | 1 | fastker, 3e-4 (2.3), 0.778, 0.028943 | 0.39 | 0.27 | 1 | 0.16 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-7 | 4x10 | 0.135 | 0.404 | 0.539 | 0.65 | fastker, 1e-5 (29.8), 0.886, 0.018490 | 0.61 | 0.47 | 1 | fastker, 3e-5 (30.1), 0.855, 0.018219 | 0.63 | 0.48 | 1 | 0.18 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.135 | 0.492 | 0.627 | 0.71 | fastker, 3e-9 (15.9), 1.597, 0.018461 | 0.39 | 0.31 | 1 | fastker, 1e-7 (16.0), 1.338, 0.019041 | 0.47 | 0.37 | 1 | 0.40 |  |
| plum-100 | w4-plummer:100000@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.105 | 0.131 | 0.236 | 0.24 | fastker, 3e-3 (3.3), 0.704, 0.023035 | 0.34 | 0.19 | 1 | fastker, 3e-3 (3.3), 0.704, 0.023035 | 0.34 | 0.19 | 1 | 0.97 |  |
| plum-100 | w4-plummer:100000@100 | ours (avx512) | node | 1e-4 | 4x10 | 0.119 | 0.148 | 0.267 | 0.29 | fastker, 3e-3 (29.9), 0.704, 0.023035 | 0.38 | 0.22 | 1 | fastker, 3e-3 (29.9), 0.704, 0.023035 | 0.38 | 0.22 | 1 | 0.97 |  |
| plum-100 | w4-plummer:100000@100 | ours (avx512) | node | 1e-5 | 4x10 | 0.155 | 0.181 | 0.336 | 0.48 | fastker, 3e-4 (41.8), 1.097, 0.018518 | 0.31 | 0.17 | 1 | fastker, 3e-4 (41.8), 1.097, 0.018518 | 0.31 | 0.17 | 1 | 0.52 |  |
| plum-100 | w4-plummer:100000@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.163 | 0.204 | 0.367 | 0.52 | fastker, 3e-4 (5.6), 1.097, 0.018518 | 0.33 | 0.19 | 1 | fastker, 3e-4 (5.6), 1.097, 0.018518 | 0.33 | 0.19 | 1 | 0.52 |  |
| plum-100 | w4-plummer:100000@100 | ours (avx512) | node | 1e-7 | 1x40 | 0.231 | 0.452 | 0.683 | 0.46 | fastker, 3e-5 (40.2), 1.182, 0.018344 | 0.58 | 0.39 | 1 | fastker, 3e-5 (40.2), 1.182, 0.018344 | 0.58 | 0.39 | 1 | 0.53 |  |
| plum-100 | w4-plummer:100000@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.211 | 0.510 | 0.721 | 0.47 | fastker, 3e-7 (4.3), 1.756, 0.018276 | 0.41 | 0.29 | 1 | fastker, 3e-7 (4.3), 1.756, 0.018276 | 0.41 | 0.29 | 1 | 0.71 |  |
| clus-1 | w4-clusters:100000@1 | ours (avx512) | node | 1e-3 | 4x10 | 0.077308 | 0.077930 | 0.155 | 0.11 | fastker, 3e-3 (2.2), 0.416, 0.018734 | 0.37 | 0.20 | 1 | fastker, 3e-3 (2.2), 0.416, 0.018734 | 0.37 | 0.20 | 1 | 0.22 |  |
| clus-1 | w4-clusters:100000@1 | ours (avx512) | node | 1e-4 | 4x10 | 0.080052 | 0.096208 | 0.176 | 0.12 | fastker, 3e-3 (13.4), 0.416, 0.018734 | 0.42 | 0.24 | 1 | fastker, 3e-3 (13.4), 0.416, 0.018734 | 0.42 | 0.24 | 1 | 0.22 |  |
| clus-1 | w4-clusters:100000@1 | ours (avx512) | node | 1e-5 | 4x10 | 0.105 | 0.126 | 0.231 | 0.33 | fastker, 3e-4 (63.5), 0.878, 0.014794 | 0.26 | 0.15 | 1 | fastker, 3e-4 (63.5), 0.878, 0.014794 | 0.26 | 0.15 | 1 | 0.28 |  |
| clus-1 | w4-clusters:100000@1 | ours (avx512) | node | 1e-6 | 4x10 | 0.108 | 0.148 | 0.256 | 0.36 | fastker, 3e-4 (9.8), 0.878, 0.014794 | 0.29 | 0.17 | 1 | fastker, 3e-4 (9.8), 0.878, 0.014794 | 0.29 | 0.17 | 1 | 0.28 |  |
| clus-1 | w4-clusters:100000@1 | ours (avx512) | node | 1e-7 | 4x10 | 0.146 | 0.312 | 0.458 | 0.73 | fastker, 1e-5 (41.1), 1.028, 0.014588 | 0.45 | 0.31 | 1 | fastker, 1e-4 (41.3), 0.921, 0.015164 | 0.50 | 0.34 | 1 | 0.32 |  |
| clus-1 | w4-clusters:100000@1 | ours (avx512) | node | 1e-8 | 4x10 | 0.142 | 0.362 | 0.504 | 0.76 | fastker, 3e-8 (12.7), 1.830, 0.014568 | 0.28 | 0.20 | 1 | fastker, 1e-7 (12.7), 1.726, 0.015355 | 0.29 | 0.21 | 1 | 0.64 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.077899 | 0.077553 | 0.155 | 0.11 | fastker, 3e-3 (2.8), 0.419, 0.018224 | 0.37 | 0.19 | 1 | fastker, 3e-3 (2.8), 0.419, 0.018224 | 0.37 | 0.19 | 1 | 0.21 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-4 | 4x10 | 0.079974 | 0.096985 | 0.177 | 0.12 | fastker, 3e-3 (17.1), 0.419, 0.018224 | 0.42 | 0.24 | 1 | fastker, 3e-3 (17.1), 0.419, 0.018224 | 0.42 | 0.24 | 1 | 0.21 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-5 | 4x10 | 0.107 | 0.135 | 0.242 | 0.35 | fastker, 3e-4 (45.8), 0.895, 0.014978 | 0.27 | 0.15 | 1 | fastker, 3e-4 (45.8), 0.895, 0.014978 | 0.27 | 0.15 | 1 | 0.29 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.112 | 0.158 | 0.270 | 0.37 | fastker, 3e-4 (7.0), 0.895, 0.014978 | 0.30 | 0.18 | 1 | fastker, 3e-4 (7.0), 0.895, 0.014978 | 0.30 | 0.18 | 1 | 0.29 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-7 | 4x10 | 0.145 | 0.304 | 0.449 | 0.71 | fastker, 1e-5 (50.0), 1.047, 0.015140 | 0.43 | 0.29 | 1 | fastker, 1e-4 (50.1), 0.939, 0.014826 | 0.48 | 0.33 | 1 | 0.32 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.146 | 0.350 | 0.496 | 0.74 | fastker, 1e-8 (10.8), 1.955, 0.015099 | 0.25 | 0.18 | 1 | fastker, 3e-7 (10.9), 1.599, 0.014500 | 0.31 | 0.22 | 1 | 0.67 |  |
| clus-100 | w4-clusters:100000@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.091414 | 0.079320 | 0.171 | 0.14 | fastker, 3e-3 (1.5), 0.572, 0.018396 | 0.30 | 0.14 | 1 | fastker, 3e-3 (1.5), 0.572, 0.018396 | 0.30 | 0.14 | 1 | 0.80 |  |
| clus-100 | w4-clusters:100000@100 | ours (avx512) | node | 1e-4 | 4x10 | 0.099122 | 0.098713 | 0.198 | 0.16 | fastker, 3e-3 (8.1), 0.572, 0.018396 | 0.35 | 0.18 | 1 | fastker, 3e-3 (8.1), 0.572, 0.018396 | 0.35 | 0.18 | 1 | 0.80 |  |
| clus-100 | w4-clusters:100000@100 | ours (avx512) | node | 1e-5 | 4x10 | 0.135 | 0.136 | 0.271 | 0.35 | fastker, 3e-4 (62.1), 1.059, 0.015134 | 0.26 | 0.13 | 1 | fastker, 3e-4 (62.1), 1.059, 0.015134 | 0.26 | 0.13 | 1 | 0.65 |  |
| clus-100 | w4-clusters:100000@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.139 | 0.158 | 0.297 | 0.37 | fastker, 3e-4 (9.4), 1.059, 0.015134 | 0.28 | 0.15 | 1 | fastker, 3e-4 (9.4), 1.059, 0.015134 | 0.28 | 0.15 | 1 | 0.65 |  |
| clus-100 | w4-clusters:100000@100 | ours (avx512) | node | 1e-7 | 4x10 | 0.193 | 0.307 | 0.500 | 0.72 | fastker, 1e-5 (40.6), 1.218, 0.014757 | 0.41 | 0.26 | 1 | fastker, 1e-4 (41.3), 1.101, 0.014798 | 0.45 | 0.28 | 1 | 0.68 |  |
| clus-100 | w4-clusters:100000@100 | ours (avx512) | node | 1e-8 | 4x10 | 0.198 | 0.355 | 0.553 | 0.80 | fastker, 1e-8 (5.2), 2.269, 0.014663 | 0.24 | 0.16 | 1 | fastker, 1e-7 (5.3), 1.985, 0.015122 | 0.28 | 0.18 | 1 | 1.05 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-3 | 1x1 | 0.471 | 0.918 | 1.389 | 0.08 | fastker, 3e-3 (22.8), 4.661, 0.010555 | 0.30 | 0.20 | 1 | fastker, 3e-3 (22.8), 4.661, 0.010555 | 0.30 | 0.20 | 1 | 0.66 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-6 | 1x1 | 0.714 | 1.292 | 2.006 | 0.10 | fastker, 1e-5 (4.1), 6.106, 0.006757 | 0.33 | 0.21 | 1 | fastker, 3e-4 (4.1), 5.371, 0.006732 | 0.37 | 0.24 | 1 | 0.32 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-8 | 1x1 | 0.652 | 3.048 | 3.700 | 0.22 | fastker, 3e-7 (1.2), 7.859, 0.006754 | 0.47 | 0.39 | 1 | fastker, 3e-7 (1.2), 7.859, 0.006754 | 0.47 | 0.39 | 1 | 0.41 |  |
| t1-w3-30 | w3@30 | ours (avx512) | t1 | 1e-3 | 1x1 | 0.124 | 1.769 | 1.893 | 0.06 | fastker, 3e-3 (2.5), 3.818, 0.023274 | 0.50 | 0.47 | 1 | fastker, 3e-3 (2.5), 3.818, 0.023274 | 0.50 | 0.47 | 1 | 0.09 |  |
| t1-w3-30 | w3@30 | ours (avx512) | t1 | 1e-6 | 1x1 | 0.209 | 1.995 | 2.204 | 0.10 | fastker, 3e-4 (7.5), 4.538, 0.022929 | 0.49 | 0.44 | 1 | fastker, 3e-4 (7.5), 4.538, 0.022929 | 0.49 | 0.44 | 1 | 0.15 |  |
| t1-w3-30 | w3@30 | ours (avx512) | t1 | 1e-8 | 1x1 | 0.206 | 3.496 | 3.702 | 0.16 | fastker, 1e-9 (2.1), 9.327, 0.023055 | 0.40 | 0.38 | 1 | fastker, 3e-8 (2.1), 7.859, 0.023481 | 0.47 | 0.45 | 1 | 0.27 |  |
| t1-cube-10 | w4-cube:100000@10 | ours (avx512) | t1 | 1e-3 | 1x1 | 0.062249 | 1.462 | 1.524 | 0.05 | fastker, 3e-3 (1.5), 2.971, 0.021514 | 0.51 | 0.50 | 1 | fastker, 3e-3 (1.5), 2.971, 0.021514 | 0.51 | 0.50 | 1 | 0.06 |  |
| t1-cube-10 | w4-cube:100000@10 | ours (avx512) | t1 | 1e-6 | 1x1 | 0.122 | 1.675 | 1.797 | 0.09 | fastker, 3e-4 (1.1), 3.454, 0.021412 | 0.52 | 0.49 | 1 | fastker, 3e-4 (1.1), 3.454, 0.021412 | 0.52 | 0.49 | 1 | 0.09 |  |
| t1-cube-10 | w4-cube:100000@10 | ours (avx512) | t1 | 1e-8 | 1x1 | 0.170 | 3.003 | 3.173 | 0.14 | fastker, 1e-9 (5.6), 7.420, 0.021158 | 0.43 | 0.41 | 1 | fastker, 1e-8 (5.6), 6.474, 0.021930 | 0.49 | 0.47 | 1 | 0.20 |  |
| re-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.069955 | 0.054469 | 0.124 | 0.18 | fastker, 3e-3 (23.5), 0.405, 0.008474 | 0.31 | 0.14 | 1 | fastker, 3e-3 (23.5), 0.405, 0.008474 | 0.31 | 0.14 | 1 | 0.69 |  |
| re-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.095148 | 0.065017 | 0.160 | 0.27 | fastker, 3e-5 (4.5), 0.445, 0.006322 | 0.36 | 0.15 | 1 | fastker, 3e-4 (4.5), 0.418, 0.005937 | 0.38 | 0.16 | 1 | 0.35 |  |
| re-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.144 | 0.153 | 0.297 | 0.38 | fastker, 3e-7 (1.6), 0.604, 0.005772 | 0.49 | 0.26 | 1 | fastker, 3e-7 (1.6), 0.604, 0.005772 | 0.49 | 0.26 | 1 | 0.45 |  |
| re-w1-500 | w1@500 | ours (avx512) | node | 1e-3 | 4x10 | 1.217 | 1.426 | 2.643 | 3.45 | fastker, 3e-3 (1.6), 31.440, 0.277 | 0.08 | 0.05 | 1 | fastker, 3e-3 (1.6), 31.440, 0.277 | 0.08 | 0.05 | 1 | 26.83 |  |
| re-w1-500 | w1@500 | ours (avx512) | node | 1e-6 | 4x10 | 1.475 | 1.941 | 3.416 | 4.58 | fastker, 3e-5 (1.3), 36.160, 0.234 | 0.09 | 0.05 | 1 | fastker, 3e-4 (1.3), 33.148, 0.229 | 0.10 | 0.06 | 1 | 9.58 |  |
| re-w1-500 | w1@500 | ours (avx512) | node | 1e-8 | 4x10 | 1.653 | 3.571 | 5.224 | 5.61 | fastker, 3e-7 (10.6), 44.243, 0.227 | 0.12 | 0.08 | 1 | fastker, 3e-7 (10.6), 44.243, 0.227 | 0.12 | 0.08 | 1 | 12.13 |  |
| re-w3-100 | w3@100 | ours (avx512) | node | 1e-3 | 4x10 | 1.323 | 2.558 | 3.881 | 2.32 | fastker, 3e-3 (23.5), 7.112, 0.989 | 0.55 | 0.42 | 1 | fastker, 3e-3 (23.5), 7.112, 0.989 | 0.55 | 0.42 | 1 | 15.72 |  |
| re-w3-100 | w3@100 | ours (avx512) | node | 1e-6 | 4x10 | 1.331 | 5.778 | 7.109 | 2.63 | fastker, 3e-4 (6.0), 20.124, 0.897 | 0.35 | 0.30 | 1 | fastker, 3e-4 (6.0), 20.124, 0.897 | 0.35 | 0.30 | 1 | 8.95 |  |
| re-w3-100 | w3@100 | ours (avx512) | node | 1e-8 | 4x10 | 1.440 | 6.296 | 7.736 | 7.87 | fastker, 3e-7 (1.4), 24.988, 0.921 | 0.31 | 0.26 | 1 | fastker, 3e-7 (1.4), 24.988, 0.921 | 0.31 | 0.26 | 1 | 11.97 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.073344 | 0.062149 | 0.135 | 0.22 | fastker, 3e-3 (16.3), 0.431, 0.007611 | 0.31 | 0.15 | 1 | fastker, 3e-3 (16.3), 0.431, 0.007611 | 0.31 | 0.15 | 1 | 0.69 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.097260 | 0.084232 | 0.181 | 0.31 | fastker, 3e-4 (1.8), 0.476, 0.005722 | 0.38 | 0.18 | 1 | fastker, 3e-4 (1.8), 0.476, 0.005722 | 0.38 | 0.18 | 1 | 0.34 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.143 | 0.207 | 0.350 | 0.40 | fastker, 3e-7 (1.4), 0.695, 0.005911 | 0.50 | 0.30 | 1 | fastker, 3e-7 (1.4), 0.695, 0.005911 | 0.50 | 0.30 | 1 | 0.46 |  |
| dp-w3-100 | w3@100 | ours (avx512) | node | 1e-3 | 4x10 | 1.365 | 3.479 | 4.844 | 2.77 | fastker, 3e-3 (13.8), 7.925, 0.995 | 0.61 | 0.50 | 1 | fastker, 3e-3 (13.8), 7.925, 0.995 | 0.61 | 0.50 | 1 | 15.84 |  |
| dp-w3-100 | w3@100 | ours (avx512) | node | 1e-6 | 4x10 | 1.419 | 3.755 | 5.174 | 5.40 | fastker, 3e-4 (2.3), 23.548, 0.896 | 0.22 | 0.17 | 1 | fastker, 3e-4 (2.3), 23.548, 0.896 | 0.22 | 0.17 | 1 | 9.08 |  |
| dp-w3-100 | w3@100 | ours (avx512) | node | 1e-8 | 4x10 | 1.479 | 7.614 | 9.093 | 8.94 | fastker, 3e-7 (1.5), 30.097, 0.896 | 0.30 | 0.26 | 1 | fastker, 3e-7 (1.5), 30.097, 0.896 | 0.30 | 0.26 | 1 | 12.11 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.072363 | 0.080570 | 0.153 | 0.23 | fastker, 3e-3 (16.3), 0.438, 0.007156 | 0.35 | 0.19 | 1 | fastker, 3e-3 (16.3), 0.438, 0.007156 | 0.35 | 0.19 | 1 | 0.69 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.097288 | 0.100 | 0.197 | 0.32 | fastker, 3e-4 (1.8), 0.488, 0.005725 | 0.40 | 0.21 | 1 | fastker, 3e-4 (1.8), 0.488, 0.005725 | 0.40 | 0.21 | 1 | 0.34 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 4x10 | 0.171 | 0.237 | 0.408 | 0.65 | fastker, 3e-7 (1.3), 0.704, 0.005919 | 0.58 | 0.34 | 1 | fastker, 3e-7 (1.3), 0.704, 0.005919 | 0.58 | 0.34 | 1 | 0.46 |  |
| v8-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.112 | 0.354 | 0.466 | 1.08 | fastker, 3e-3 (22.2), 1.133, 0.007233 | 0.41 | 0.31 | 1 | fastker, 3e-4 (181.7), 1.035, 0.006119 | 0.45 | 0.34 | 1 | 5.36 |  |
| v8-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.149 | 0.508 | 0.657 | 1.57 | fastker, 3e-4 (3.9), 1.035, 0.006119 | 0.63 | 0.49 | 1 | fastker, 3e-4 (3.9), 1.035, 0.006119 | 0.63 | 0.49 | 1 | 2.54 |  |
| v8-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 4x10 | 0.190 | 1.239 | 1.429 | 2.33 | fastker, 3e-7 (1.2), 1.580, 0.005654 | 0.90 | 0.79 | 1 | fastker, 3e-7 (1.2), 1.580, 0.005654 | 0.90 | 0.79 | 1 | 3.43 |  |
| v8-w1-500 | w1@500 | ours (avx512) | node | 1e-3 | 4x10 | 1.804 | 12.372 | 14.176 | 21.49 | fastker, 3e-4 (2056.7), 154.641, 0.236 | 0.09 | 0.08 | 1 | fastker, 3e-4 (2056.7), 154.641, 0.236 | 0.09 | 0.08 | 1 | 72.60 |  |
| v8-w1-500 | w1@500 | ours (avx512) | node | 1e-6 | 4x10 | 2.580 | 17.460 | 20.040 | 29.67 | fastker, 3e-4 (1.6), 154.641, 0.236 | 0.13 | 0.11 | 1 | fastker, 3e-4 (1.6), 154.641, 0.236 | 0.13 | 0.11 | 1 | 72.60 |  |
| v8-w1-500 | w1@500 | ours (avx512) | node | 1e-8 | 4x10 | 3.001 | 31.603 | 34.604 | 38.88 | fastker, 3e-8 (10.2), 232.942, 0.226 | 0.15 | 0.14 | 1 | fastker, 3e-7 (10.2), 219.530, 0.231 | 0.16 | 0.14 | 1 | 95.32 |  |
| v8-w3-100 | w3@100 | ours (avx512) | node | 1e-3 | 4x10 | 1.398 | 22.573 | 23.971 | 14.75 | fastker, 3e-3 (20.3), 17.910, 1.023 | 1.34 | 1.34 | never | fastker, 3e-3 (20.3), 17.910, 1.023 | 1.34 | 1.34 | never | 122.08 | **closest, within** |
| v8-w3-100 | w3@100 | ours (avx512) | node | 1e-6 | 4x10 | 1.474 | 23.941 | 25.415 | 19.89 | fastker, 1e-4 (5.0), 40.896, 0.894 | 0.62 | 0.60 | 1 | fastker, 3e-4 (5.0), 39.838, 0.893 | 0.64 | 0.61 | 1 | 68.97 |  |
| v8-w3-100 | w3@100 | ours (avx512) | node | 1e-8 | 4x10 | 1.498 | 52.094 | 53.592 | 33.65 | fastker, 3e-7 (1.8), 55.588, 0.878 | 0.96 | 0.95 | 1 | fastker, 3e-7 (1.8), 55.588, 0.878 | 0.96 | 0.95 | 1 | 92.44 |  |
| pot-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.071906 | 0.043833 | 0.116 | 0.19 | fastker, 3e-3 (22.8), 0.386, 0.008138 | 0.30 | 0.12 | 1 | fastker, 3e-3 (22.8), 0.386, 0.008138 | 0.30 | 0.12 | 1 | 0.68 |  |
| pot-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.095921 | 0.064140 | 0.160 | 0.27 | fastker, 1e-5 (4.2), 0.423, 0.006299 | 0.38 | 0.15 | 1 | fastker, 3e-4 (4.2), 0.378, 0.006371 | 0.42 | 0.17 | 1 | 0.35 |  |
| pot-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.145 | 0.162 | 0.307 | 0.37 | fastker, 3e-7 (1.2), 0.542, 0.005840 | 0.57 | 0.30 | 1 | fastker, 3e-7 (1.2), 0.542, 0.005840 | 0.57 | 0.30 | 1 | 0.45 |  |
| pot-w1-500 | w1@500 | ours (avx512) | node | 1e-3 | 4x10 | 1.209 | 1.397 | 2.606 | 3.16 | fastker, 3e-3 (1.6), 31.110, 0.275 | 0.08 | 0.05 | 1 | fastker, 3e-3 (1.6), 31.110, 0.275 | 0.08 | 0.05 | 1 | 26.77 |  |
| pot-w1-500 | w1@500 | ours (avx512) | node | 1e-6 | 4x10 | 1.490 | 1.952 | 3.442 | 4.37 | fastker, 1e-5 (1.1), 35.558, 0.226 | 0.10 | 0.06 | 1 | fastker, 3e-4 (1.1), 32.140, 0.232 | 0.11 | 0.06 | 1 | 9.59 |  |
| pot-w1-500 | w1@500 | ours (avx512) | node | 1e-8 | 4x10 | 1.645 | 3.593 | 5.238 | 5.71 | fastker, 3e-9 (10.3), 49.108, 0.225 | 0.11 | 0.07 | 1 | fastker, 3e-7 (10.3), 42.830, 0.226 | 0.12 | 0.08 | 1 | 12.47 |  |
| pot-w3-100 | w3@100 | ours (avx512) | node | 1e-3 | 4x10 | 1.316 | 2.549 | 3.865 | 1.51 | fastker, 3e-3 (22.8), 5.921, 1.002 | 0.65 | 0.52 | 1 | fastker, 3e-3 (22.8), 5.921, 1.002 | 0.65 | 0.52 | 1 | 15.58 |  |
| pot-w3-100 | w3@100 | ours (avx512) | node | 1e-6 | 4x10 | 1.377 | 2.723 | 4.100 | 4.10 | fastker, 3e-4 (5.5), 14.925, 0.899 | 0.27 | 0.19 | 1 | fastker, 3e-4 (5.5), 14.925, 0.899 | 0.27 | 0.19 | 1 | 8.82 |  |
| pot-w3-100 | w3@100 | ours (avx512) | node | 1e-8 | 4x10 | 1.462 | 6.227 | 7.689 | 7.65 | fastker, 3e-7 (1.3), 19.341, 0.902 | 0.40 | 0.34 | 1 | fastker, 3e-7 (1.3), 19.341, 0.902 | 0.40 | 0.34 | 1 | 11.83 |  |
| b11-w1-10 | w1@10/constant | ours (avx512) | node | 1e-3 | 1x40 | 0.001680 | 0.002488 | 0.004168 | 0.00 | default, 1e-4 (1.2), 0.007132, 0.000544 | 0.58 | 0.38 | 1 | fastker, 1e-3 (2.3), 0.002751, 0.000649 | 1.52 | 1.18 | 7 | 0.00 | **within** |
| b11-w1-10 | w1@10/constant | ours (avx512) | node | 1e-6 | 1x40 | 0.001668 | 0.002545 | 0.004213 | 0.00 | default, 1e-4 (1.2), 0.007132, 0.000544 | 0.59 | 0.39 | 1 | fastker, 1e-3 (2.3), 0.002751, 0.000649 | 1.53 | 1.21 | 9 | 0.00 | **within** (= 1e-3) |
| b11-w1-10 | w1@10/constant | ours (avx512) | node | 1e-8 | 1x40 | 0.001731 | 0.002502 | 0.004233 | 0.00 | default, 1e-4 (1.2), 0.007132, 0.000544 | 0.59 | 0.38 | 1 | fastker, 1e-3 (2.3), 0.002751, 0.000649 | 1.54 | 1.19 | 7 | 0.00 | **within** (= 1e-3) |
| b11-w1-30 | w1@30/constant | ours (avx512) | node | 1e-3 | 4x10 | 0.015992 | 0.004619 | 0.020611 | 0.03 | fastker, 3e-3 (9.8), 0.025406, 0.001655 | 0.81 | 0.19 | 1 | fastker, 3e-3 (9.8), 0.025406, 0.001655 | 0.81 | 0.19 | 1 | 0.02 |  |
| b11-w1-30 | w1@30/constant | ours (avx512) | node | 1e-6 | 4x10 | 0.020063 | 0.005903 | 0.025966 | 0.05 | default, 3e-4 (3.2), 0.065880, 0.001747 | 0.39 | 0.09 | 1 | default, 3e-4 (3.2), 0.065880, 0.001747 | 0.39 | 0.09 | 1 | 0.03 |  |
| b11-w1-30 | w1@30/constant | ours (avx512) | node | 1e-8 | 1x40 | 0.032794 | 0.019912 | 0.052706 | 0.05 | default, 3e-9 (12.1), 0.118, 0.001842 | 0.45 | 0.17 | 1 | default, 1e-7 (12.1), 0.104, 0.001808 | 0.51 | 0.19 | 1 | 0.06 |  |
| b11-w1-100 | w1@100/constant | ours (avx512) | node | 1e-3 | 4x10 | 0.071575 | 0.053903 | 0.125 | 0.21 | fastker, 3e-3 (27.5), 0.393, 0.007285 | 0.32 | 0.14 | 1 | fastker, 3e-3 (27.5), 0.393, 0.007285 | 0.32 | 0.14 | 1 | 0.69 |  |
| b11-w1-100 | w1@100/constant | ours (avx512) | node | 1e-6 | 4x10 | 0.096365 | 0.069719 | 0.166 | 0.30 | fastker, 3e-4 (6.2), 0.418, 0.005627 | 0.40 | 0.17 | 1 | fastker, 3e-4 (6.2), 0.418, 0.005627 | 0.40 | 0.17 | 1 | 0.34 |  |
| b11-w1-100 | w1@100/constant | ours (avx512) | node | 1e-8 | 1x40 | 0.148 | 0.181 | 0.329 | 0.39 | fastker, 3e-7 (2.9), 0.595, 0.005953 | 0.55 | 0.31 | 1 | fastker, 3e-7 (2.9), 0.595, 0.005953 | 0.55 | 0.31 | 1 | 0.46 |  |
| b11-w2-10 | w2@10/constant | ours (avx512) | node | 1e-3 | 1x40 | 0.002141 | 0.003053 | 0.005194 | 0.00 | fastker, 1e-3 (3.1), 0.004929, 0.000649 | 1.05 | 0.71 | 2 | fastker, 1e-3 (3.1), 0.004929, 0.000649 | 1.05 | 0.71 | 2 | 0.00 |  |
| b11-w2-10 | w2@10/constant | ours (avx512) | node | 1e-6 | 1x40 | 0.002054 | 0.002932 | 0.004986 | 0.00 | fastker, 1e-3 (3.1), 0.004929, 0.000649 | 1.01 | 0.69 | 2 | fastker, 1e-3 (3.1), 0.004929, 0.000649 | 1.01 | 0.69 | 2 | 0.00 | (= 1e-3) |
| b11-w2-10 | w2@10/constant | ours (avx512) | node | 1e-8 | 1x40 | 0.002130 | 0.002916 | 0.005046 | 0.00 | fastker, 1e-3 (3.1), 0.004929, 0.000649 | 1.02 | 0.68 | 2 | fastker, 1e-3 (3.1), 0.004929, 0.000649 | 1.02 | 0.68 | 2 | 0.00 | (= 1e-3) |
| b11-w2-30 | w2@30/constant | ours (avx512) | node | 1e-3 | 4x10 | 0.024109 | 0.010245 | 0.034354 | 0.04 | fastker, 3e-3 (3.5), 0.062530, 0.002903 | 0.55 | 0.17 | 1 | fastker, 3e-3 (3.5), 0.062530, 0.002903 | 0.55 | 0.17 | 1 | 0.04 |  |
| b11-w2-30 | w2@30/constant | ours (avx512) | node | 1e-6 | 1x40 | 0.047203 | 0.032757 | 0.079960 | 0.06 | fastker, 3e-4 (7.2), 0.113, 0.002021 | 0.71 | 0.29 | 1 | fastker, 3e-4 (7.2), 0.113, 0.002021 | 0.71 | 0.29 | 1 | 0.06 |  |
| b11-w2-30 | w2@30/constant | ours (avx512) | node | 1e-8 | 1x40 | 0.044967 | 0.086367 | 0.131 | 0.13 | fastker, 3e-9 (1.1), 0.245, 0.002018 | 0.54 | 0.36 | 1 | fastker, 1e-7 (1.1), 0.207, 0.001903 | 0.64 | 0.42 | 1 | 0.13 |  |
| b11-w2-100 | w2@100/constant | ours (avx512) | node | 1e-3 | 4x10 | 0.092104 | 0.075043 | 0.167 | 0.24 | fastker, 3e-3 (32.4), 0.552, 0.013337 | 0.30 | 0.14 | 1 | fastker, 3e-3 (32.4), 0.552, 0.013337 | 0.30 | 0.14 | 1 | 0.91 |  |
| b11-w2-100 | w2@100/constant | ours (avx512) | node | 1e-6 | 4x10 | 0.144 | 0.117 | 0.261 | 0.45 | fastker, 1e-4 (3.6), 0.725, 0.011083 | 0.36 | 0.16 | 1 | fastker, 3e-4 (3.6), 0.704, 0.011512 | 0.37 | 0.17 | 1 | 0.57 |  |
| b11-w2-100 | w2@100/constant | ours (avx512) | node | 1e-8 | 4x10 | 0.203 | 0.306 | 0.509 | 0.83 | fastker, 3e-7 (2.5), 1.139, 0.011353 | 0.45 | 0.27 | 1 | fastker, 3e-7 (2.5), 1.139, 0.011353 | 0.45 | 0.27 | 1 | 0.77 |  |
| b11-w3-10 | w3@10/constant | ours (avx512) | node | 1e-3 | 1x40 | 0.006136 | 0.008860 | 0.014996 | 0.00 | fastker, 3e-3 (2.3), 0.011730, 0.001645 | 1.28 | 0.88 | 3 | fastker, 3e-3 (2.3), 0.011730, 0.001645 | 1.28 | 0.88 | 3 | 0.01 | **closest, within** |
| b11-w3-10 | w3@10/constant | ours (avx512) | node | 1e-6 | 1x40 | 0.017973 | 0.005731 | 0.023704 | 0.03 | default, 3e-4 (1.0), 0.028934, 0.001847 | 0.82 | 0.21 | 1 | default, 3e-4 (1.0), 0.028934, 0.001847 | 0.82 | 0.21 | 1 | 0.02 |  |
| b11-w3-10 | w3@10/constant | ours (avx512) | node | 1e-8 | 4x10 | 0.006496 | 0.007118 | 0.013614 | 0.03 | fastker, 3e-4 (2.0), 0.020574, 0.000886 | 0.66 | 0.36 | 1 | fastker, 3e-4 (2.0), 0.020574, 0.000886 | 0.66 | 0.36 | 1 | 0.00 |  |
| b11-w3-30 | w3@30/constant | ours (avx512) | node | 1e-3 | 4x10 | 0.039976 | 0.071931 | 0.112 | 0.11 | fastker, 3e-3 (7.9), 0.208, 0.017848 | 0.54 | 0.38 | 1 | fastker, 3e-3 (7.9), 0.208, 0.017848 | 0.54 | 0.38 | 1 | 0.09 |  |
| b11-w3-30 | w3@30/constant | ours (avx512) | node | 1e-6 | 4x10 | 0.076870 | 0.095776 | 0.173 | 0.27 | fastker, 3e-4 (2.7), 0.248, 0.017634 | 0.70 | 0.42 | 1 | fastker, 3e-4 (2.7), 0.248, 0.017634 | 0.70 | 0.42 | 1 | 0.15 |  |
| b11-w3-30 | w3@30/constant | ours (avx512) | node | 1e-8 | 1x40 | 0.103 | 0.190 | 0.293 | 0.26 | fastker, 3e-8 (1.0), 0.423, 0.017463 | 0.69 | 0.47 | 1 | fastker, 1e-7 (1.1), 0.407, 0.017510 | 0.72 | 0.49 | 1 | 0.27 |  |
| b11-pw-500 | w1@500/planewave | ours (avx512) | node | 1e-3 | 4x10 | 1.210 | 1.533 | 2.743 | 3.80 | fastker, 3e-3 (1.4), 31.679, 0.271 | 0.09 | 0.05 | 1 | fastker, 3e-3 (1.4), 31.679, 0.271 | 0.09 | 0.05 | 1 | 26.83 |  |
| b11-pw-500 | w1@500/planewave | ours (avx512) | node | 1e-6 | 4x10 | 1.464 | 2.137 | 3.601 | 5.05 | fastker, 3e-6 (1.6), 38.692, 0.235 | 0.09 | 0.06 | 1 | fastker, 3e-4 (1.6), 33.279, 0.233 | 0.11 | 0.06 | 1 | 9.75 |  |
| b11-pw-500 | w1@500/planewave | ours (avx512) | node | 1e-8 | 4x10 | 1.632 | 4.089 | 5.721 | 6.34 | fastker, 1e-7 (10.9), 44.917, 0.226 | 0.13 | 0.09 | 1 | fastker, 3e-7 (10.9), 43.922, 0.224 | 0.13 | 0.09 | 1 | 12.23 |  |
| t1-w2-100 | w2@100 | ours (avx512) | t1 | 1e-3 | 1x1 | 0.518 | 1.345 | 1.863 | 0.11 | fastker, 3e-3 (17.9), 6.058, 0.018161 | 0.31 | 0.22 | 1 | fastker, 3e-3 (17.9), 6.058, 0.018161 | 0.31 | 0.22 | 1 | 0.89 |  |
| t1-w2-100 | w2@100 | ours (avx512) | t1 | 1e-6 | 1x1 | 0.822 | 2.146 | 2.968 | 0.17 | fastker, 3e-5 (1.8), 8.776, 0.014762 | 0.34 | 0.24 | 1 | fastker, 3e-4 (1.8), 8.048, 0.014080 | 0.37 | 0.27 | 1 | 0.54 |  |
| t1-w2-100 | w2@100 | ours (avx512) | t1 | 1e-8 | 1x1 | 0.818 | 5.549 | 6.367 | 0.33 | fastker, 3e-7 (1.3), 13.031, 0.014424 | 0.49 | 0.43 | 1 | fastker, 3e-7 (1.3), 13.031, 0.014424 | 0.49 | 0.43 | 1 | 0.71 |  |
| w1-1000 | w1@1000 | ours (avx512) | node | 1e-3 | 4x10 | 5.576 | 8.141 | 13.717 | 14.84 | fastker, 3e-3 (1.7), 281.085, 1.663 | 0.05 | 0.03 | 1 | fastker, 3e-3 (1.7), 281.085, 1.663 | 0.05 | 0.03 | 1 | 117.40 |  |
| w1-1000 | w1@1000 | ours (avx512) | node | 1e-6 | 4x10 | 6.454 | 11.061 | 17.515 | 19.25 | fastker, 3e-4 (1.6), 307.444, 1.404 | 0.06 | 0.04 | 1 | fastker, 1e-4 (1.6), 316.390, 1.415 | 0.06 | 0.04 | 1 | 43.88 |  |
| w1-1000 | w1@1000 | ours (avx512) | node | 1e-8 | 4x10 | 6.869 | 19.260 | 26.129 | 23.89 | fastker, 3e-7 (20.5), 387.838, 1.403 | 0.07 | 0.05 | 1 | fastker, 3e-7 (20.5), 387.838, 1.403 | 0.07 | 0.05 | 1 | 56.18 |  |
| pw-1000 | w1@1000/planewave | ours (avx512) | node | 1e-3 | 4x10 | 5.641 | 8.195 | 13.836 | 14.86 | fastker, 1e-3 (1.6), 284.013, 1.634 | 0.05 | 0.03 | 1 | fastker, 1e-3 (1.6), 284.013, 1.634 | 0.05 | 0.03 | 1 | 118.40 |  |
| pw-1000 | w1@1000/planewave | ours (avx512) | node | 1e-6 | 4x10 | 6.443 | 11.057 | 17.500 | 19.25 | fastker, 3e-4 (1.5), 308.682, 1.422 | 0.06 | 0.04 | 1 | fastker, 1e-4 (1.5), 310.055, 1.397 | 0.06 | 0.04 | 1 | 43.91 |  |
| pw-1000 | w1@1000/planewave | ours (avx512) | node | 1e-8 | 4x10 | 6.891 | 19.099 | 25.990 | 23.88 | fastker, 1e-7 (14.9), 400.440, 1.404 | 0.06 | 0.05 | 1 | fastker, 3e-7 (14.9), 387.315, 1.416 | 0.07 | 0.05 | 1 | 56.82 |  |
- node, ours (avx512): 216 runs; closest gmean 0.35 over 216 (0.05–1.82); within gmean 0.36 over 216 (0.05–1.82); flagged 8: w1-10 1e-3, w2-30 1e-5, w3-10 1e-3, w3-10 1e-4, w3-10 1e-5, v8-w3-100 1e-3, b11-w1-10 1e-3, b11-w3-10 1e-3
- t1, ours (avx512): 12 runs; closest gmean 0.41 over 12 (0.30–0.52); within gmean 0.43 over 12 (0.30–0.52); flagged 0

</details>

#### locust

<details><summary>Every case (`compare`)</summary>

| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB (growth, ranks summed) | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | FMM3D GB (peak) | flag |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| w1-10 | w1@10 | ours (neon) | node | 1e-3 | 4x18 | 0.001339 | 0.001104 | 0.002443 | 0.02 | default, 1e-4 (1.3), 0.005207, 0.000351 | 0.47 | 0.23 | 1 | fastker, 1e-3 (1.7), 0.004443, 0.000360 | 0.55 | 0.27 | 1 | 0.01 |  |
| w1-10 | w1@10 | ours (neon) | node | 1e-4 | 4x18 | 0.001387 | 0.001098 | 0.002485 | 0.02 | default, 1e-4 (1.3), 0.005207, 0.000351 | 0.48 | 0.23 | 1 | fastker, 1e-3 (1.7), 0.004443, 0.000360 | 0.56 | 0.27 | 1 | 0.01 | (= 1e-3) |
| w1-10 | w1@10 | ours (neon) | node | 1e-5 | 4x18 | 0.001426 | 0.001068 | 0.002494 | 0.02 | default, 1e-4 (1.3), 0.005207, 0.000351 | 0.48 | 0.22 | 1 | fastker, 1e-3 (1.7), 0.004443, 0.000360 | 0.56 | 0.26 | 1 | 0.01 | (= 1e-3) |
| w1-10 | w1@10 | ours (neon) | node | 1e-6 | 4x18 | 0.001367 | 0.001086 | 0.002453 | 0.01 | default, 1e-4 (1.3), 0.005207, 0.000351 | 0.47 | 0.22 | 1 | fastker, 1e-3 (1.7), 0.004443, 0.000360 | 0.55 | 0.27 | 1 | 0.01 | (= 1e-3) |
| w1-10 | w1@10 | ours (neon) | node | 1e-7 | 4x18 | 0.001308 | 0.001088 | 0.002396 | 0.01 | default, 1e-4 (1.3), 0.005207, 0.000351 | 0.46 | 0.22 | 1 | fastker, 1e-3 (1.7), 0.004443, 0.000360 | 0.54 | 0.27 | 1 | 0.01 | (= 1e-3) |
| w1-10 | w1@10 | ours (neon) | node | 1e-8 | 4x18 | 0.001313 | 0.001098 | 0.002411 | 0.02 | default, 1e-4 (1.3), 0.005207, 0.000351 | 0.46 | 0.23 | 1 | fastker, 1e-3 (1.7), 0.004443, 0.000360 | 0.54 | 0.27 | 1 | 0.01 | (= 1e-3) |
| w1-30 | w1@30 | ours (neon) | node | 1e-3 | 4x18 | 0.009944 | 0.002739 | 0.012683 | 0.04 | fastker, 3e-3 (2.9), 0.022712, 0.001228 | 0.56 | 0.13 | 1 | fastker, 3e-3 (2.9), 0.022712, 0.001228 | 0.56 | 0.13 | 1 | 0.03 |  |
| w1-30 | w1@30 | ours (neon) | node | 1e-4 | 4x18 | 0.011348 | 0.003051 | 0.014399 | 0.06 | fastker, 3e-3 (25.8), 0.022712, 0.001228 | 0.63 | 0.14 | 1 | fastker, 3e-3 (25.8), 0.022712, 0.001228 | 0.63 | 0.14 | 1 | 0.03 |  |
| w1-30 | w1@30 | ours (neon) | node | 1e-5 | 4x18 | 0.012759 | 0.003436 | 0.016195 | 0.07 | fastker, 3e-3 (143.6), 0.022712, 0.001228 | 0.71 | 0.16 | 1 | fastker, 3e-3 (143.6), 0.022712, 0.001228 | 0.71 | 0.16 | 1 | 0.03 |  |
| w1-30 | w1@30 | ours (neon) | node | 1e-6 | 4x18 | 0.015003 | 0.006057 | 0.021060 | 0.10 | default, 3e-4 (6.5), 0.031893, 0.001272 | 0.66 | 0.20 | 1 | default, 3e-4 (6.5), 0.031893, 0.001272 | 0.66 | 0.20 | 1 | 0.03 |  |
| w1-30 | w1@30 | ours (neon) | node | 1e-7 | 4x18 | 0.036192 | 0.008201 | 0.044393 | 0.21 | default, 3e-7 (27.8), 0.052248, 0.001172 | 0.85 | 0.16 | 1 | default, 3e-7 (27.8), 0.052248, 0.001172 | 0.85 | 0.16 | 1 | 0.06 |  |
| w1-30 | w1@30 | ours (neon) | node | 1e-8 | 4x18 | 0.034606 | 0.008372 | 0.042978 | 0.20 | default, 1e-9 (1.2), 0.081458, 0.008298 | 0.53 | 0.11 | 1 | default, 3e-8 (1.2), 0.070062, 0.005180 | 0.61 | 0.13 | 1 | 0.07 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.043441 | 0.028174 | 0.071615 | 0.26 | fastker, 3e-3 (22.7), 0.287, 0.006089 | 0.25 | 0.10 | 1 | fastker, 3e-3 (22.7), 0.287, 0.006089 | 0.25 | 0.10 | 1 | 0.70 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-4 | 4x18 | 0.048337 | 0.029848 | 0.078185 | 0.30 | default, 3e-4 (16.2), 0.364, 0.029108 | 0.22 | 0.09 | 1 | default, 3e-4 (16.2), 0.364, 0.029108 | 0.22 | 0.09 | 1 | 1.33 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-5 | 4x18 | 0.052138 | 0.031764 | 0.083902 | 0.35 | default, 3e-4 (1.9), 0.364, 0.029108 | 0.23 | 0.09 | 1 | default, 3e-4 (1.9), 0.364, 0.029108 | 0.23 | 0.09 | 1 | 1.33 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.056790 | 0.034193 | 0.090983 | 0.38 | default, 1e-5 (3.6), 0.372, 0.005967 | 0.24 | 0.09 | 1 | default, 3e-4 (3.6), 0.364, 0.029108 | 0.25 | 0.10 | 1 | 1.38 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-7 | 4x18 | 0.085844 | 0.082545 | 0.168 | 0.86 | fastker, 3e-7 (43.4), 0.601, 0.004580 | 0.28 | 0.14 | 1 | fastker, 3e-7 (43.4), 0.601, 0.004580 | 0.28 | 0.14 | 1 | 0.47 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-8 | 1x72 | 0.087697 | 0.089715 | 0.177 | 0.57 | fastker, 3e-7 (1.2), 0.601, 0.004580 | 0.30 | 0.15 | 1 | fastker, 3e-7 (1.2), 0.601, 0.004580 | 0.30 | 0.15 | 1 | 0.47 |  |
| w1-250 | w1@250 | ours (neon) | node | 1e-3 | 4x18 | 0.240 | 0.153 | 0.393 | 1.28 | fastker, 3e-3 (2.2), 2.243, 0.030235 | 0.18 | 0.07 | 1 | fastker, 3e-3 (2.2), 2.243, 0.030235 | 0.18 | 0.07 | 1 | 6.01 |  |
| w1-250 | w1@250 | ours (neon) | node | 1e-4 | 4x18 | 0.254 | 0.167 | 0.421 | 1.50 | fastker, 3e-3 (38.3), 2.243, 0.030235 | 0.19 | 0.08 | 1 | fastker, 3e-3 (38.3), 2.243, 0.030235 | 0.19 | 0.08 | 1 | 6.01 |  |
| w1-250 | w1@250 | ours (neon) | node | 1e-5 | 4x18 | 0.274 | 0.193 | 0.467 | 1.73 | default, 1e-5 (16.5), 3.727, 0.077949 | 0.13 | 0.05 | 1 | default, 3e-4 (16.6), 3.310, 0.029511 | 0.14 | 0.06 | 1 | 10.86 |  |
| w1-250 | w1@250 | ours (neon) | node | 1e-6 | 4x18 | 0.299 | 0.230 | 0.529 | 2.00 | default, 1e-5 (1.9), 3.727, 0.077949 | 0.14 | 0.06 | 1 | default, 3e-4 (1.9), 3.310, 0.029511 | 0.16 | 0.07 | 1 | 10.86 |  |
| w1-250 | w1@250 | ours (neon) | node | 1e-7 | 4x18 | 0.297 | 0.361 | 0.658 | 3.37 | default, 3e-5 (18.0), 3.594, 0.028826 | 0.18 | 0.10 | 1 | default, 3e-4 (18.0), 3.310, 0.029511 | 0.20 | 0.11 | 1 | 10.78 |  |
| w1-250 | w1@250 | ours (neon) | node | 1e-8 | 4x18 | 0.248 | 0.478 | 0.726 | 2.68 | fastker, 3e-7 (7.1), 4.166, 0.022824 | 0.17 | 0.12 | 1 | fastker, 3e-7 (7.1), 4.166, 0.022824 | 0.17 | 0.12 | 1 | 2.88 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-3 | 4x18 | 1.049 | 0.644 | 1.693 | 4.95 | fastker, 3e-3 (1.6), 14.424, 0.126 | 0.12 | 0.05 | 1 | fastker, 3e-3 (1.6), 14.424, 0.126 | 0.12 | 0.05 | 1 | 27.00 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-4 | 4x18 | 1.099 | 0.729 | 1.828 | 5.74 | fastker, 3e-3 (25.9), 14.424, 0.126 | 0.13 | 0.05 | 1 | fastker, 3e-3 (25.9), 14.424, 0.126 | 0.13 | 0.05 | 1 | 27.00 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-5 | 4x18 | 1.165 | 0.828 | 1.993 | 6.56 | default, 3e-4 (17.4), 19.151, 0.149 | 0.10 | 0.04 | 1 | default, 3e-4 (17.4), 19.151, 0.149 | 0.10 | 0.04 | 1 | 47.81 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-6 | 4x18 | 1.242 | 1.034 | 2.276 | 7.63 | default, 3e-4 (2.8), 19.151, 0.149 | 0.12 | 0.05 | 1 | default, 3e-4 (2.8), 19.151, 0.149 | 0.12 | 0.05 | 1 | 47.81 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-7 | 4x18 | 1.166 | 1.504 | 2.670 | 12.20 | default, 1e-5 (12.7), 21.379, 0.128 | 0.12 | 0.07 | 1 | default, 3e-4 (12.7), 19.151, 0.149 | 0.14 | 0.08 | 1 | 48.99 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-8 | 4x18 | 0.825 | 1.832 | 2.657 | 8.60 | fastker, 3e-9 (10.3), 26.531, 0.105 | 0.10 | 0.07 | 1 | fastker, 3e-7 (10.3), 23.443, 0.125 | 0.11 | 0.08 | 1 | 12.80 |  |
| w2-10 | w2@10 | ours (neon) | node | 1e-3 | 4x18 | 0.003282 | 0.002506 | 0.005788 | 0.02 | default, 1e-3 (1.8), 0.010564, 0.001372 | 0.55 | 0.27 | 1 | default, 3e-3 (1.8), 0.009122, 0.001336 | 0.63 | 0.32 | 1 | 0.02 |  |
| w2-10 | w2@10 | ours (neon) | node | 1e-4 | 4x18 | 0.003581 | 0.002742 | 0.006323 | 0.02 | default, 3e-3 (7.4), 0.009122, 0.001336 | 0.69 | 0.35 | 1 | default, 3e-3 (7.4), 0.009122, 0.001336 | 0.69 | 0.35 | 1 | 0.02 |  |
| w2-10 | w2@10 | ours (neon) | node | 1e-5 | 4x18 | 0.021670 | 0.004503 | 0.026173 | 0.07 | default, 3e-4 (18.8), 0.017471, 0.000891 | 1.50 | 0.27 | 2 | default, 1e-7 (482529118.1), 0.015321, 0.000396 | 1.71 | 0.30 | 3 | 0.02 | **closest, within** |
| w2-10 | w2@10 | ours (neon) | node | 1e-6 | 4x18 | 0.021450 | 0.005409 | 0.026859 | 0.08 | default, 3e-4 (1.7), 0.017471, 0.000891 | 1.54 | 0.33 | 2 | default, 1e-7 (44925124.8), 0.015321, 0.000396 | 1.75 | 0.36 | 3 | 0.02 | **closest, within** |
| w2-10 | w2@10 | ours (neon) | node | 1e-7 | 4x18 | 0.029326 | 0.008429 | 0.037755 | 0.09 | default, 1e-6 (32.9), 0.026194, 0.000870 | 1.44 | 0.33 | 2 | default, 1e-7 (349417.6), 0.015321, 0.000396 | 2.46 | 0.56 | 5 | 0.02 | **closest, within** |
| w2-10 | w2@10 | ours (neon) | node | 1e-8 | 4x18 | 0.001525 | 0.003360 | 0.004885 | 0.03 | fastker, 1e-3 (1.7), 0.010105, 0.000380 | 0.48 | 0.35 | 1 | fastker, 1e-3 (1.7), 0.010105, 0.000380 | 0.48 | 0.35 | 1 | 0.01 |  |
| w2-30 | w2@30 | ours (neon) | node | 1e-3 | 4x18 | 0.012210 | 0.004880 | 0.017090 | 0.06 | fastker, 1e-3 (3.1), 0.049211, 0.002241 | 0.35 | 0.10 | 1 | fastker, 3e-3 (3.1), 0.046092, 0.002282 | 0.37 | 0.11 | 1 | 0.06 |  |
| w2-30 | w2@30 | ours (neon) | node | 1e-4 | 4x18 | 0.013790 | 0.005002 | 0.018792 | 0.08 | fastker, 1e-3 (8.2), 0.049211, 0.002241 | 0.38 | 0.11 | 1 | fastker, 3e-3 (8.2), 0.046092, 0.002282 | 0.41 | 0.11 | 1 | 0.06 |  |
| w2-30 | w2@30 | ours (neon) | node | 1e-5 | 4x18 | 0.029700 | 0.005970 | 0.035670 | 0.16 | fastker, 1e-3 (60.7), 0.049211, 0.002241 | 0.72 | 0.13 | 1 | fastker, 3e-3 (60.7), 0.046092, 0.002282 | 0.77 | 0.14 | 1 | 0.06 |  |
| w2-30 | w2@30 | ours (neon) | node | 1e-6 | 4x18 | 0.032402 | 0.008030 | 0.040432 | 0.18 | default, 3e-4 (3.8), 0.077827, 0.002347 | 0.52 | 0.11 | 1 | default, 3e-4 (3.8), 0.077827, 0.002347 | 0.52 | 0.11 | 1 | 0.08 |  |
| w2-30 | w2@30 | ours (neon) | node | 1e-7 | 4x18 | 0.043055 | 0.015405 | 0.058460 | 0.37 | default, 1e-6 (19.1), 0.112, 0.002430 | 0.52 | 0.14 | 1 | default, 3e-5 (19.3), 0.092334, 0.005019 | 0.63 | 0.18 | 1 | 0.11 |  |
| w2-30 | w2@30 | ours (neon) | node | 1e-8 | 4x18 | 0.041186 | 0.035978 | 0.077164 | 0.31 | default, 1e-9 (1.8), 0.178, 0.001580 | 0.43 | 0.20 | 1 | default, 3e-8 (1.8), 0.155, 0.001631 | 0.50 | 0.23 | 1 | 0.16 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-3 | 4x18 | 0.055878 | 0.039101 | 0.094979 | 0.30 | fastker, 3e-3 (16.7), 0.486, 0.009000 | 0.20 | 0.08 | 1 | fastker, 3e-3 (16.7), 0.486, 0.009000 | 0.20 | 0.08 | 1 | 0.93 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-4 | 4x18 | 0.059818 | 0.043768 | 0.104 | 0.36 | default, 3e-4 (100.3), 0.696, 0.029134 | 0.15 | 0.07 | 1 | default, 3e-4 (100.3), 0.696, 0.029134 | 0.15 | 0.07 | 1 | 2.70 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-5 | 4x18 | 0.080146 | 0.049788 | 0.130 | 0.54 | default, 3e-4 (10.0), 0.696, 0.029134 | 0.19 | 0.07 | 1 | default, 3e-4 (10.0), 0.696, 0.029134 | 0.19 | 0.07 | 1 | 2.70 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-6 | 4x18 | 0.083205 | 0.052587 | 0.136 | 0.60 | default, 1e-4 (1.8), 0.728, 0.010495 | 0.19 | 0.07 | 1 | default, 3e-4 (1.8), 0.696, 0.029134 | 0.20 | 0.08 | 1 | 2.74 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-7 | 4x18 | 0.095138 | 0.119 | 0.214 | 1.03 | fastker, 3e-7 (22.0), 1.110, 0.035296 | 0.19 | 0.11 | 1 | fastker, 3e-7 (22.0), 1.110, 0.035296 | 0.19 | 0.11 | 1 | 0.78 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-8 | 4x18 | 0.105 | 0.140 | 0.245 | 1.03 | fastker, 3e-7 (1.3), 1.110, 0.035296 | 0.22 | 0.13 | 1 | fastker, 3e-7 (1.3), 1.110, 0.035296 | 0.22 | 0.13 | 1 | 0.78 |  |
| w2-250 | w2@250 | ours (neon) | node | 1e-3 | 4x18 | 0.311 | 0.224 | 0.535 | 1.50 | fastker, 3e-3 (2.0), 3.240, 0.086330 | 0.17 | 0.07 | 1 | fastker, 3e-3 (2.0), 3.240, 0.086330 | 0.17 | 0.07 | 1 | 11.58 |  |
| w2-250 | w2@250 | ours (neon) | node | 1e-4 | 4x18 | 0.330 | 0.243 | 0.573 | 1.75 | fastker, 3e-3 (25.8), 3.240, 0.086330 | 0.18 | 0.08 | 1 | fastker, 3e-3 (25.8), 3.240, 0.086330 | 0.18 | 0.08 | 1 | 11.58 |  |
| w2-250 | w2@250 | ours (neon) | node | 1e-5 | 4x18 | 0.358 | 0.281 | 0.639 | 2.29 | default, 3e-4 (40.3), 4.711, 0.055187 | 0.14 | 0.06 | 1 | default, 3e-4 (40.3), 4.711, 0.055187 | 0.14 | 0.06 | 1 | 19.85 |  |
| w2-250 | w2@250 | ours (neon) | node | 1e-6 | 4x18 | 0.379 | 0.339 | 0.718 | 2.60 | default, 3e-4 (4.3), 4.711, 0.055187 | 0.15 | 0.07 | 1 | default, 3e-4 (4.3), 4.711, 0.055187 | 0.15 | 0.07 | 1 | 19.85 |  |
| w2-250 | w2@250 | ours (neon) | node | 1e-7 | 4x18 | 0.382 | 0.563 | 0.945 | 3.94 | default, 3e-5 (18.8), 5.207, 0.060639 | 0.18 | 0.11 | 1 | default, 1e-4 (18.8), 4.902, 0.054427 | 0.19 | 0.12 | 1 | 20.17 |  |
| w2-250 | w2@250 | ours (neon) | node | 1e-8 | 4x18 | 0.320 | 0.763 | 1.083 | 3.37 | fastker, 3e-7 (8.3), 6.957, 0.046044 | 0.16 | 0.11 | 1 | fastker, 3e-7 (8.3), 6.957, 0.046044 | 0.16 | 0.11 | 1 | 5.76 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-3 | 4x18 | 1.405 | 0.938 | 2.343 | 5.58 | fastker, 3e-3 (1.7), 18.180, 0.330 | 0.13 | 0.05 | 1 | fastker, 3e-3 (1.7), 18.180, 0.330 | 0.13 | 0.05 | 1 | 51.38 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-4 | 4x18 | 1.461 | 1.036 | 2.497 | 6.42 | fastker, 3e-3 (25.7), 18.180, 0.330 | 0.14 | 0.06 | 1 | fastker, 3e-3 (25.7), 18.180, 0.330 | 0.14 | 0.06 | 1 | 51.38 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-5 | 4x18 | 1.531 | 1.184 | 2.715 | 8.29 | fastker, 3e-4 (52.3), 27.230, 0.253 | 0.10 | 0.04 | 1 | fastker, 3e-4 (52.3), 27.230, 0.253 | 0.10 | 0.04 | 1 | 17.75 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-6 | 4x18 | 1.586 | 1.434 | 3.020 | 9.45 | fastker, 3e-4 (5.7), 27.230, 0.253 | 0.11 | 0.05 | 1 | fastker, 3e-4 (5.7), 27.230, 0.253 | 0.11 | 0.05 | 1 | 17.75 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-7 | 4x18 | 1.521 | 2.252 | 3.773 | 13.98 | fastker, 1e-5 (16.0), 29.119, 0.236 | 0.13 | 0.08 | 1 | fastker, 3e-4 (16.0), 27.230, 0.253 | 0.14 | 0.08 | 1 | 18.17 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-8 | 4x18 | 1.178 | 2.910 | 4.088 | 10.95 | fastker, 3e-7 (7.2), 33.151, 0.237 | 0.12 | 0.09 | 1 | fastker, 3e-7 (7.2), 33.151, 0.237 | 0.12 | 0.09 | 1 | 23.06 |  |
| w3-10 | w3@10 | ours (neon) | node | 1e-3 | 4x18 | 0.003373 | 0.002477 | 0.005850 | 0.03 | fastker, 3e-3 (2.9), 0.021937, 0.002162 | 0.27 | 0.13 | 1 | fastker, 3e-3 (2.9), 0.021937, 0.002162 | 0.27 | 0.13 | 1 | 0.01 |  |
| w3-10 | w3@10 | ours (neon) | node | 1e-4 | 4x18 | 0.003495 | 0.002850 | 0.006345 | 0.03 | fastker, 3e-3 (3.7), 0.021937, 0.002162 | 0.29 | 0.14 | 1 | fastker, 3e-3 (3.7), 0.021937, 0.002162 | 0.29 | 0.14 | 1 | 0.01 |  |
| w3-10 | w3@10 | ours (neon) | node | 1e-5 | 4x18 | 0.018644 | 0.003558 | 0.022202 | 0.08 | fastker, 3e-3 (47.9), 0.021937, 0.002162 | 1.01 | 0.18 | 2 | fastker, 3e-3 (47.9), 0.021937, 0.002162 | 1.01 | 0.18 | 2 | 0.01 |  |
| w3-10 | w3@10 | ours (neon) | node | 1e-6 | 4x18 | 0.018821 | 0.004062 | 0.022883 | 0.09 | default, 3e-4 (1.1), 0.036553, 0.002377 | 0.63 | 0.12 | 1 | default, 3e-4 (1.1), 0.036553, 0.002377 | 0.63 | 0.12 | 1 | 0.01 |  |
| w3-10 | w3@10 | ours (neon) | node | 1e-7 | 4x18 | 0.026772 | 0.006766 | 0.033538 | 0.14 | default, 3e-6 (8.6), 0.032991, 0.002434 | 1.02 | 0.22 | 2 | default, 3e-6 (8.6), 0.032991, 0.002434 | 1.02 | 0.22 | 2 | 0.02 |  |
| w3-10 | w3@10 | ours (neon) | node | 1e-8 | 4x18 | 0.026979 | 0.008675 | 0.035654 | 0.14 | default, 3e-9 (7.9), 0.050926, 0.002397 | 0.70 | 0.18 | 1 | default, 1e-8 (8.0), 0.044009, 0.016149 | 0.81 | 0.31 | 1 | 0.04 |  |
| w3-30 | w3@30 | ours (neon) | node | 1e-3 | 4x18 | 0.047088 | 0.032310 | 0.079398 | 0.16 | default, 3e-3 (2.2), 0.173, 0.037292 | 0.46 | 0.24 | 1 | default, 3e-3 (2.2), 0.173, 0.037292 | 0.46 | 0.24 | 1 | 0.53 |  |
| w3-30 | w3@30 | ours (neon) | node | 1e-4 | 4x18 | 0.050238 | 0.045642 | 0.095880 | 0.19 | default, 3e-3 (21.4), 0.173, 0.037292 | 0.55 | 0.34 | 1 | default, 3e-3 (21.4), 0.173, 0.037292 | 0.55 | 0.34 | 1 | 0.53 |  |
| w3-30 | w3@30 | ours (neon) | node | 1e-5 | 4x18 | 0.067351 | 0.047195 | 0.115 | 0.62 | default, 3e-4 (34.3), 0.363, 0.032794 | 0.32 | 0.14 | 1 | default, 3e-4 (34.3), 0.363, 0.032794 | 0.32 | 0.14 | 1 | 0.78 |  |
| w3-30 | w3@30 | ours (neon) | node | 1e-6 | 4x18 | 0.065739 | 0.053529 | 0.119 | 0.65 | default, 3e-4 (4.5), 0.363, 0.032794 | 0.33 | 0.16 | 1 | default, 3e-4 (4.5), 0.363, 0.032794 | 0.33 | 0.16 | 1 | 0.78 |  |
| w3-30 | w3@30 | ours (neon) | node | 1e-7 | 4x18 | 0.082657 | 0.160 | 0.243 | 1.07 | default, 1e-5 (30.6), 0.398, 0.034589 | 0.61 | 0.44 | 1 | default, 1e-5 (30.6), 0.398, 0.034589 | 0.61 | 0.44 | 1 | 0.84 |  |
| w3-30 | w3@30 | ours (neon) | node | 1e-8 | 4x18 | 0.055934 | 0.111 | 0.167 | 0.56 | fastker, 1e-9 (2.1), 0.511, 0.023943 | 0.33 | 0.23 | 1 | fastker, 3e-8 (2.1), 0.485, 0.030480 | 0.34 | 0.24 | 1 | 0.35 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-3 | 4x18 | 1.250 | 2.278 | 3.528 | 3.44 | default, 3e-3 (22.8), 8.692, 0.724 | 0.41 | 0.29 | 1 | default, 3e-3 (22.8), 8.692, 0.724 | 0.41 | 0.29 | 1 | 119.51 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-4 | 4x18 | 1.255 | 2.447 | 3.702 | 3.60 | default, 3e-4 (24.2), 11.900, 0.596 | 0.31 | 0.22 | 1 | default, 3e-4 (24.2), 11.900, 0.596 | 0.31 | 0.22 | 1 | 21.94 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-5 | 4x18 | 1.259 | 2.513 | 3.772 | 7.56 | default, 3e-4 (2.7), 11.900, 0.596 | 0.32 | 0.22 | 1 | default, 3e-4 (2.7), 11.900, 0.596 | 0.32 | 0.22 | 1 | 21.94 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-6 | 4x18 | 1.258 | 2.665 | 3.923 | 7.98 | default, 3e-4 (5.4), 11.900, 0.596 | 0.33 | 0.24 | 1 | default, 3e-4 (5.4), 11.900, 0.596 | 0.33 | 0.24 | 1 | 21.94 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-7 | 4x18 | 1.298 | 3.173 | 4.471 | 10.65 | default, 3e-7 (23.5), 14.936, 0.645 | 0.30 | 0.22 | 1 | default, 3e-7 (23.5), 14.936, 0.645 | 0.30 | 0.22 | 1 | 29.77 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-8 | 4x18 | 0.990 | 3.144 | 4.134 | 8.77 | default, 3e-7 (1.7), 14.936, 0.645 | 0.28 | 0.22 | 1 | default, 3e-7 (1.7), 14.936, 0.645 | 0.28 | 0.22 | 1 | 29.77 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-3 | 4x18 | 0.451 | 0.567 | 1.018 | 4.61 | default, 3e-3 (16.2), 3.508, 0.158 | 0.29 | 0.17 | 1 | default, 3e-3 (16.2), 3.508, 0.158 | 0.29 | 0.17 | 1 | 49.36 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-4 | 4x18 | 0.454 | 0.582 | 1.036 | 4.65 | fastker, 3e-4 (13.8), 4.520, 0.135 | 0.23 | 0.13 | 1 | fastker, 3e-4 (13.8), 4.520, 0.135 | 0.23 | 0.13 | 1 | 8.12 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-5 | 4x18 | 0.457 | 0.616 | 1.073 | 4.81 | fastker, 3e-4 (1.9), 4.520, 0.135 | 0.24 | 0.14 | 1 | fastker, 3e-4 (1.9), 4.520, 0.135 | 0.24 | 0.14 | 1 | 8.12 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-6 | 4x18 | 0.462 | 0.646 | 1.108 | 4.93 | fastker, 1e-4 (5.8), 4.596, 0.137 | 0.24 | 0.14 | 1 | fastker, 3e-4 (5.8), 4.520, 0.135 | 0.25 | 0.15 | 1 | 8.16 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-7 | 4x18 | 0.499 | 1.385 | 1.884 | 7.98 | fastker, 3e-7 (17.4), 5.173, 0.134 | 0.36 | 0.27 | 1 | fastker, 3e-7 (17.4), 5.173, 0.134 | 0.36 | 0.27 | 1 | 9.80 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-8 | 4x18 | 0.348 | 1.265 | 1.613 | 3.56 | fastker, 3e-7 (1.8), 5.173, 0.134 | 0.31 | 0.25 | 1 | fastker, 3e-7 (1.8), 5.173, 0.134 | 0.31 | 0.25 | 1 | 9.80 |  |
| w3u-500 | w3:1000000@500 | ours (neon) | node | 1e-3 | 4x18 | 0.648 | 1.542 | 2.190 | 9.65 | default, 3e-3 (1.7), 23.859, 0.164 | 0.09 | 0.07 | 1 | default, 3e-3 (1.7), 23.859, 0.164 | 0.09 | 0.07 | 1 | 23.45 |  |
| w3u-500 | w3:1000000@500 | ours (neon) | node | 1e-4 | 4x18 | 0.671 | 1.726 | 2.397 | 10.13 | default, 3e-3 (30.6), 23.859, 0.164 | 0.10 | 0.07 | 1 | default, 3e-3 (30.6), 23.859, 0.164 | 0.10 | 0.07 | 1 | 23.45 |  |
| w3u-500 | w3:1000000@500 | ours (neon) | node | 1e-5 | 4x18 | 0.700 | 1.856 | 2.556 | 10.53 | fastker, 3e-5 (7.2), 29.464, 0.113 | 0.09 | 0.06 | 1 | fastker, 3e-4 (7.2), 26.258, 0.114 | 0.10 | 0.07 | 1 | 5.33 |  |
| w3u-500 | w3:1000000@500 | ours (neon) | node | 1e-6 | 4x18 | 0.723 | 1.962 | 2.685 | 10.94 | fastker, 3e-4 (1.2), 26.258, 0.114 | 0.10 | 0.08 | 1 | fastker, 3e-4 (1.2), 26.258, 0.114 | 0.10 | 0.08 | 1 | 5.24 |  |
| w3u-500 | w3:1000000@500 | ours (neon) | node | 1e-7 | 4x18 | 0.770 | 2.862 | 3.632 | 13.94 | fastker, 3e-4 (14.9), 26.258, 0.114 | 0.14 | 0.11 | 1 | fastker, 3e-4 (14.9), 26.258, 0.114 | 0.14 | 0.11 | 1 | 5.24 |  |
| w3u-500 | w3:1000000@500 | ours (neon) | node | 1e-8 | 4x18 | 0.793 | 3.216 | 4.009 | 13.75 | fastker, 3e-7 (10.0), 34.242, 0.114 | 0.12 | 0.09 | 1 | fastker, 3e-7 (10.0), 34.242, 0.114 | 0.12 | 0.09 | 1 | 6.62 |  |
| cube-1 | w4-cube:100000@1 | ours (neon) | node | 1e-3 | 4x18 | 0.040953 | 0.029073 | 0.070026 | 0.12 | default, 3e-3 (4.0), 0.124, 0.036571 | 0.56 | 0.33 | 1 | default, 3e-3 (4.0), 0.124, 0.036571 | 0.56 | 0.33 | 1 | 0.19 |  |
| cube-1 | w4-cube:100000@1 | ours (neon) | node | 1e-4 | 4x18 | 0.042416 | 0.042089 | 0.084505 | 0.12 | default, 3e-3 (24.3), 0.124, 0.036571 | 0.68 | 0.48 | 1 | default, 3e-3 (24.3), 0.124, 0.036571 | 0.68 | 0.48 | 1 | 0.19 |  |
| cube-1 | w4-cube:100000@1 | ours (neon) | node | 1e-5 | 4x18 | 0.057019 | 0.042614 | 0.099633 | 0.55 | fastker, 3e-4 (9.1), 0.232, 0.030850 | 0.43 | 0.21 | 1 | fastker, 3e-4 (9.1), 0.232, 0.030850 | 0.43 | 0.21 | 1 | 0.09 |  |
| cube-1 | w4-cube:100000@1 | ours (neon) | node | 1e-6 | 4x18 | 0.056478 | 0.047459 | 0.104 | 0.58 | fastker, 3e-4 (1.7), 0.232, 0.030850 | 0.45 | 0.24 | 1 | fastker, 3e-4 (1.7), 0.232, 0.030850 | 0.45 | 0.24 | 1 | 0.09 |  |
| cube-1 | w4-cube:100000@1 | ours (neon) | node | 1e-7 | 4x18 | 0.072070 | 0.133 | 0.205 | 0.89 | fastker, 3e-7 (19.9), 0.274, 0.027527 | 0.75 | 0.54 | 1 | fastker, 3e-7 (19.9), 0.274, 0.027527 | 0.75 | 0.54 | 1 | 0.19 |  |
| cube-1 | w4-cube:100000@1 | ours (neon) | node | 1e-8 | 4x18 | 0.044798 | 0.095789 | 0.141 | 0.48 | fastker, 3e-8 (18.1), 0.288, 0.030880 | 0.49 | 0.37 | 1 | fastker, 3e-8 (18.1), 0.288, 0.030880 | 0.49 | 0.37 | 1 | 0.22 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.043377 | 0.029434 | 0.072811 | 0.12 | default, 3e-3 (1.5), 0.136, 0.033905 | 0.54 | 0.29 | 1 | default, 3e-3 (1.5), 0.136, 0.033905 | 0.54 | 0.29 | 1 | 0.25 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-4 | 4x18 | 0.043429 | 0.043135 | 0.086564 | 0.13 | default, 3e-3 (10.4), 0.136, 0.033905 | 0.64 | 0.42 | 1 | default, 3e-3 (10.4), 0.136, 0.033905 | 0.64 | 0.42 | 1 | 0.25 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-5 | 4x18 | 0.060249 | 0.042976 | 0.103 | 0.56 | fastker, 3e-4 (11.7), 0.276, 0.029270 | 0.37 | 0.17 | 1 | fastker, 3e-4 (11.7), 0.276, 0.029270 | 0.37 | 0.17 | 1 | 0.10 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.059050 | 0.047789 | 0.107 | 0.61 | fastker, 3e-4 (1.5), 0.276, 0.029270 | 0.39 | 0.19 | 1 | fastker, 3e-4 (1.5), 0.276, 0.029270 | 0.39 | 0.19 | 1 | 0.10 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-7 | 4x18 | 0.077487 | 0.137 | 0.214 | 0.89 | fastker, 3e-7 (40.1), 0.280, 0.010935 | 0.77 | 0.51 | 1 | fastker, 3e-7 (40.1), 0.280, 0.010935 | 0.77 | 0.51 | 1 | 0.19 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.046753 | 0.095137 | 0.142 | 0.49 | fastker, 1e-9 (5.6), 0.354, 0.028181 | 0.40 | 0.29 | 1 | fastker, 1e-8 (5.6), 0.346, 0.028787 | 0.41 | 0.30 | 1 | 0.25 |  |
| cube-100 | w4-cube:100000@100 | ours (neon) | node | 1e-3 | 4x18 | 0.081777 | 0.064049 | 0.146 | 0.88 | default, 3e-3 (25.3), 0.328, 0.036302 | 0.44 | 0.22 | 1 | default, 3e-3 (25.3), 0.328, 0.036302 | 0.44 | 0.22 | 1 | 1.95 |  |
| cube-100 | w4-cube:100000@100 | ours (neon) | node | 1e-4 | 4x18 | 0.084607 | 0.068463 | 0.153 | 0.91 | fastker, 1e-4 (11.5), 0.471, 0.031733 | 0.33 | 0.16 | 1 | fastker, 3e-4 (11.5), 0.473, 0.027761 | 0.32 | 0.15 | 1 | 0.43 |  |
| cube-100 | w4-cube:100000@100 | ours (neon) | node | 1e-5 | 4x18 | 0.084712 | 0.074962 | 0.160 | 0.95 | fastker, 1e-4 (1.3), 0.471, 0.031733 | 0.34 | 0.17 | 1 | fastker, 3e-4 (1.3), 0.473, 0.027761 | 0.34 | 0.17 | 1 | 0.43 |  |
| cube-100 | w4-cube:100000@100 | ours (neon) | node | 1e-6 | 4x18 | 0.088431 | 0.081205 | 0.170 | 0.99 | fastker, 3e-4 (5.4), 0.473, 0.027761 | 0.36 | 0.18 | 1 | fastker, 3e-4 (5.4), 0.473, 0.027761 | 0.36 | 0.18 | 1 | 0.43 |  |
| cube-100 | w4-cube:100000@100 | ours (neon) | node | 1e-7 | 4x18 | 0.105 | 0.164 | 0.269 | 1.26 | fastker, 3e-7 (15.0), 0.554, 0.029300 | 0.49 | 0.31 | 1 | fastker, 3e-7 (15.0), 0.554, 0.029300 | 0.49 | 0.31 | 1 | 0.59 |  |
| cube-100 | w4-cube:100000@100 | ours (neon) | node | 1e-8 | 4x18 | 0.090273 | 0.113 | 0.203 | 0.84 | fastker, 3e-8 (1.4), 0.585, 0.015318 | 0.35 | 0.20 | 1 | fastker, 3e-7 (1.4), 0.554, 0.029300 | 0.37 | 0.22 | 1 | 0.60 |  |
| sphere-1 | w4-sphere:100000@1 | ours (neon) | node | 1e-3 | 4x18 | 0.035960 | 0.025462 | 0.061422 | 0.11 | fastker, 3e-3 (3.3), 0.140, 0.031364 | 0.44 | 0.23 | 1 | fastker, 3e-3 (3.3), 0.140, 0.031364 | 0.44 | 0.23 | 1 | 0.10 |  |
| sphere-1 | w4-sphere:100000@1 | ours (neon) | node | 1e-4 | 4x18 | 0.036049 | 0.027980 | 0.064029 | 0.12 | fastker, 3e-3 (16.1), 0.140, 0.031364 | 0.46 | 0.26 | 1 | fastker, 3e-3 (16.1), 0.140, 0.031364 | 0.46 | 0.26 | 1 | 0.10 |  |
| sphere-1 | w4-sphere:100000@1 | ours (neon) | node | 1e-5 | 4x18 | 0.049306 | 0.040394 | 0.089700 | 0.38 | default, 3e-4 (7.4), 0.205, 0.030677 | 0.44 | 0.23 | 1 | default, 3e-4 (7.4), 0.205, 0.030677 | 0.44 | 0.23 | 1 | 0.28 |  |
| sphere-1 | w4-sphere:100000@1 | ours (neon) | node | 1e-6 | 4x18 | 0.050332 | 0.043756 | 0.094088 | 0.41 | default, 3e-4 (1.8), 0.205, 0.030677 | 0.46 | 0.25 | 1 | default, 3e-4 (1.8), 0.205, 0.030677 | 0.46 | 0.25 | 1 | 0.28 |  |
| sphere-1 | w4-sphere:100000@1 | ours (neon) | node | 1e-7 | 4x18 | 0.061382 | 0.070495 | 0.132 | 0.73 | fastker, 3e-7 (10.1), 0.479, 0.029601 | 0.28 | 0.16 | 1 | fastker, 3e-7 (10.1), 0.479, 0.029601 | 0.28 | 0.16 | 1 | 0.19 |  |
| sphere-1 | w4-sphere:100000@1 | ours (neon) | node | 1e-8 | 4x18 | 0.049959 | 0.076320 | 0.126 | 0.58 | fastker, 1e-8 (12.2), 0.502, 0.030700 | 0.25 | 0.16 | 1 | fastker, 1e-8 (12.2), 0.502, 0.030700 | 0.25 | 0.16 | 1 | 0.22 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.035284 | 0.024580 | 0.059864 | 0.11 | fastker, 1e-3 (1.7), 0.165, 0.022663 | 0.36 | 0.17 | 1 | fastker, 3e-3 (1.7), 0.161, 0.033139 | 0.37 | 0.19 | 1 | 0.13 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-4 | 4x18 | 0.036020 | 0.027177 | 0.063197 | 0.12 | fastker, 3e-3 (6.4), 0.161, 0.033139 | 0.39 | 0.21 | 1 | fastker, 3e-3 (6.4), 0.161, 0.033139 | 0.39 | 0.21 | 1 | 0.12 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-5 | 4x18 | 0.052835 | 0.039665 | 0.092500 | 0.39 | default, 3e-4 (10.6), 0.231, 0.031029 | 0.40 | 0.20 | 1 | default, 3e-4 (10.6), 0.231, 0.031029 | 0.40 | 0.20 | 1 | 0.30 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.055115 | 0.044589 | 0.099704 | 0.42 | default, 3e-4 (1.8), 0.231, 0.031029 | 0.43 | 0.22 | 1 | default, 3e-4 (1.8), 0.231, 0.031029 | 0.43 | 0.22 | 1 | 0.30 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-7 | 4x18 | 0.064825 | 0.069427 | 0.134 | 0.73 | default, 3e-7 (13.4), 0.502, 0.031873 | 0.27 | 0.15 | 1 | default, 3e-7 (13.4), 0.502, 0.031873 | 0.27 | 0.15 | 1 | 0.55 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.052745 | 0.076899 | 0.130 | 0.57 | default, 1e-7 (2.1), 0.519, 0.032319 | 0.25 | 0.16 | 1 | default, 1e-7 (2.1), 0.519, 0.032319 | 0.25 | 0.16 | 1 | 0.57 |  |
| sphere-100 | w4-sphere:100000@100 | ours (neon) | node | 1e-3 | 4x18 | 0.056547 | 0.031140 | 0.087687 | 0.30 | fastker, 3e-3 (27.4), 0.331, 0.021142 | 0.26 | 0.10 | 1 | fastker, 3e-3 (27.4), 0.331, 0.021142 | 0.26 | 0.10 | 1 | 0.92 |  |
| sphere-100 | w4-sphere:100000@100 | ours (neon) | node | 1e-4 | 4x18 | 0.058582 | 0.032717 | 0.091299 | 0.35 | default, 3e-4 (22.0), 0.433, 0.033056 | 0.21 | 0.08 | 1 | default, 3e-4 (22.0), 0.433, 0.033056 | 0.21 | 0.08 | 1 | 1.33 |  |
| sphere-100 | w4-sphere:100000@100 | ours (neon) | node | 1e-5 | 4x18 | 0.077058 | 0.042304 | 0.119 | 0.58 | default, 3e-4 (2.0), 0.433, 0.033056 | 0.28 | 0.11 | 1 | default, 3e-4 (2.0), 0.433, 0.033056 | 0.28 | 0.11 | 1 | 1.33 |  |
| sphere-100 | w4-sphere:100000@100 | ours (neon) | node | 1e-6 | 4x18 | 0.081703 | 0.046991 | 0.129 | 0.63 | default, 3e-5 (3.7), 0.465, 0.033123 | 0.28 | 0.11 | 1 | default, 3e-4 (3.7), 0.433, 0.033056 | 0.30 | 0.12 | 1 | 1.36 |  |
| sphere-100 | w4-sphere:100000@100 | ours (neon) | node | 1e-7 | 4x18 | 0.091890 | 0.087603 | 0.179 | 1.00 | default, 3e-7 (18.2), 0.796, 0.033862 | 0.23 | 0.11 | 1 | default, 3e-7 (18.2), 0.796, 0.033862 | 0.23 | 0.11 | 1 | 1.33 |  |
| sphere-100 | w4-sphere:100000@100 | ours (neon) | node | 1e-8 | 4x18 | 0.096179 | 0.094705 | 0.191 | 0.89 | default, 3e-8 (1.4), 0.869, 0.033415 | 0.22 | 0.11 | 1 | default, 3e-7 (1.4), 0.796, 0.033862 | 0.24 | 0.12 | 1 | 1.37 |  |
| plum-1 | w4-plummer:100000@1 | ours (neon) | node | 1e-3 | 4x18 | 0.053391 | 0.060610 | 0.114 | 0.13 | fastker, 3e-3 (2.2), 0.295, 0.045929 | 0.39 | 0.24 | 1 | fastker, 3e-3 (2.2), 0.295, 0.045929 | 0.39 | 0.24 | 1 | 0.15 |  |
| plum-1 | w4-plummer:100000@1 | ours (neon) | node | 1e-4 | 4x18 | 0.056750 | 0.070227 | 0.127 | 0.13 | fastker, 3e-3 (12.6), 0.295, 0.045929 | 0.43 | 0.28 | 1 | fastker, 3e-3 (12.6), 0.295, 0.045929 | 0.43 | 0.28 | 1 | 0.15 |  |
| plum-1 | w4-plummer:100000@1 | ours (neon) | node | 1e-5 | 4x18 | 0.067784 | 0.079605 | 0.147 | 0.43 | default, 3e-4 (24.8), 0.573, 0.049010 | 0.26 | 0.15 | 1 | default, 3e-4 (24.8), 0.573, 0.049010 | 0.26 | 0.15 | 1 | 0.43 |  |
| plum-1 | w4-plummer:100000@1 | ours (neon) | node | 1e-6 | 4x18 | 0.069614 | 0.092668 | 0.162 | 0.46 | default, 3e-4 (3.3), 0.573, 0.049010 | 0.28 | 0.18 | 1 | default, 3e-4 (3.3), 0.573, 0.049010 | 0.28 | 0.18 | 1 | 0.43 |  |
| plum-1 | w4-plummer:100000@1 | ours (neon) | node | 1e-7 | 4x18 | 0.090242 | 0.179 | 0.269 | 0.92 | default, 1e-5 (44.4), 0.691, 0.047956 | 0.39 | 0.28 | 1 | default, 1e-4 (45.8), 0.582, 0.046440 | 0.46 | 0.33 | 1 | 0.48 |  |
| plum-1 | w4-plummer:100000@1 | ours (neon) | node | 1e-8 | 4x18 | 0.073421 | 0.226 | 0.299 | 0.85 | fastker, 3e-9 (8.4), 1.506, 0.032528 | 0.20 | 0.15 | 1 | fastker, 3e-8 (8.6), 1.408, 0.035483 | 0.21 | 0.16 | 1 | 0.49 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.053217 | 0.061733 | 0.115 | 0.12 | fastker, 3e-3 (3.1), 0.321, 0.060935 | 0.36 | 0.24 | 1 | fastker, 3e-3 (3.1), 0.321, 0.060935 | 0.36 | 0.24 | 1 | 0.14 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-4 | 4x18 | 0.056367 | 0.071804 | 0.128 | 0.14 | fastker, 3e-3 (18.0), 0.321, 0.060935 | 0.40 | 0.28 | 1 | fastker, 3e-3 (18.0), 0.321, 0.060935 | 0.40 | 0.28 | 1 | 0.14 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-5 | 4x18 | 0.071013 | 0.082489 | 0.154 | 0.44 | default, 3e-4 (14.7), 0.569, 0.037407 | 0.27 | 0.16 | 1 | default, 3e-4 (14.7), 0.569, 0.037407 | 0.27 | 0.16 | 1 | 0.42 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.072408 | 0.091160 | 0.164 | 0.48 | default, 3e-4 (2.0), 0.569, 0.037407 | 0.29 | 0.17 | 1 | default, 3e-4 (2.0), 0.569, 0.037407 | 0.29 | 0.17 | 1 | 0.42 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-7 | 4x18 | 0.092243 | 0.176 | 0.268 | 0.92 | default, 1e-5 (46.9), 0.712, 0.036146 | 0.38 | 0.26 | 1 | default, 1e-4 (49.1), 0.626, 0.047205 | 0.43 | 0.30 | 1 | 0.47 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.075899 | 0.224 | 0.300 | 0.83 | default, 3e-8 (18.1), 1.446, 0.036874 | 0.21 | 0.16 | 1 | default, 1e-7 (18.3), 1.398, 0.036502 | 0.21 | 0.16 | 1 | 0.73 |  |
| plum-100 | w4-plummer:100000@100 | ours (neon) | node | 1e-3 | 4x18 | 0.072714 | 0.065175 | 0.138 | 0.30 | fastker, 3e-3 (3.3), 0.551, 0.035713 | 0.25 | 0.13 | 1 | fastker, 3e-3 (3.3), 0.551, 0.035713 | 0.25 | 0.13 | 1 | 0.98 |  |
| plum-100 | w4-plummer:100000@100 | ours (neon) | node | 1e-4 | 4x18 | 0.093915 | 0.080229 | 0.174 | 0.53 | fastker, 3e-3 (29.1), 0.551, 0.035713 | 0.32 | 0.16 | 1 | fastker, 3e-3 (29.1), 0.551, 0.035713 | 0.32 | 0.16 | 1 | 0.98 |  |
| plum-100 | w4-plummer:100000@100 | ours (neon) | node | 1e-5 | 4x18 | 0.096836 | 0.092261 | 0.189 | 0.64 | default, 3e-4 (27.8), 0.854, 0.050122 | 0.22 | 0.11 | 1 | default, 3e-4 (27.8), 0.854, 0.050122 | 0.22 | 0.11 | 1 | 1.71 |  |
| plum-100 | w4-plummer:100000@100 | ours (neon) | node | 1e-6 | 4x18 | 0.098640 | 0.100 | 0.199 | 0.68 | default, 3e-4 (3.9), 0.854, 0.050122 | 0.23 | 0.12 | 1 | default, 3e-4 (3.9), 0.854, 0.050122 | 0.23 | 0.12 | 1 | 1.71 |  |
| plum-100 | w4-plummer:100000@100 | ours (neon) | node | 1e-7 | 4x18 | 0.130 | 0.196 | 0.326 | 1.17 | default, 3e-5 (46.2), 0.937, 0.043075 | 0.35 | 0.22 | 1 | default, 3e-5 (46.2), 0.937, 0.043075 | 0.35 | 0.22 | 1 | 1.74 |  |
| plum-100 | w4-plummer:100000@100 | ours (neon) | node | 1e-8 | 4x18 | 0.116 | 0.240 | 0.356 | 1.15 | default, 3e-7 (3.9), 1.739, 0.039548 | 0.20 | 0.14 | 1 | default, 3e-7 (3.9), 1.739, 0.039548 | 0.20 | 0.14 | 1 | 1.55 |  |
| clus-1 | w4-clusters:100000@1 | ours (neon) | node | 1e-3 | 4x18 | 0.054211 | 0.049391 | 0.104 | 0.12 | fastker, 3e-3 (2.1), 0.337, 0.044185 | 0.31 | 0.17 | 1 | fastker, 3e-3 (2.1), 0.337, 0.044185 | 0.31 | 0.17 | 1 | 0.21 |  |
| clus-1 | w4-clusters:100000@1 | ours (neon) | node | 1e-4 | 4x18 | 0.053784 | 0.056848 | 0.111 | 0.13 | fastker, 3e-3 (12.9), 0.337, 0.044185 | 0.33 | 0.19 | 1 | fastker, 3e-3 (12.9), 0.337, 0.044185 | 0.33 | 0.19 | 1 | 0.21 |  |
| clus-1 | w4-clusters:100000@1 | ours (neon) | node | 1e-5 | 4x18 | 0.069407 | 0.066073 | 0.135 | 0.42 | default, 3e-4 (25.9), 0.600, 0.037836 | 0.23 | 0.12 | 1 | default, 3e-4 (25.9), 0.600, 0.037836 | 0.23 | 0.12 | 1 | 0.62 |  |
| clus-1 | w4-clusters:100000@1 | ours (neon) | node | 1e-6 | 4x18 | 0.071218 | 0.068896 | 0.140 | 0.46 | default, 3e-4 (4.4), 0.600, 0.037836 | 0.23 | 0.12 | 1 | default, 3e-4 (4.4), 0.600, 0.037836 | 0.23 | 0.12 | 1 | 0.62 |  |
| clus-1 | w4-clusters:100000@1 | ours (neon) | node | 1e-7 | 4x18 | 0.086977 | 0.131 | 0.218 | 0.91 | default, 1e-5 (16.1), 0.756, 0.044705 | 0.29 | 0.18 | 1 | default, 1e-4 (16.1), 0.645, 0.044801 | 0.34 | 0.22 | 1 | 0.70 |  |
| clus-1 | w4-clusters:100000@1 | ours (neon) | node | 1e-8 | 4x18 | 0.078499 | 0.159 | 0.237 | 0.88 | default, 1e-7 (6.2), 1.450, 0.036096 | 0.16 | 0.11 | 1 | default, 1e-7 (6.2), 1.450, 0.036096 | 0.16 | 0.11 | 1 | 1.03 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.054442 | 0.048903 | 0.103 | 0.12 | fastker, 3e-3 (2.7), 0.348, 0.039843 | 0.30 | 0.16 | 1 | fastker, 3e-3 (2.7), 0.348, 0.039843 | 0.30 | 0.16 | 1 | 0.20 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-4 | 4x18 | 0.054746 | 0.057157 | 0.112 | 0.12 | fastker, 3e-3 (16.5), 0.348, 0.039843 | 0.32 | 0.19 | 1 | fastker, 3e-3 (16.5), 0.348, 0.039843 | 0.32 | 0.19 | 1 | 0.20 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-5 | 4x18 | 0.069942 | 0.067420 | 0.137 | 0.44 | default, 3e-4 (17.5), 0.606, 0.041853 | 0.23 | 0.12 | 1 | default, 3e-4 (17.5), 0.606, 0.041853 | 0.23 | 0.12 | 1 | 0.63 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.073177 | 0.071406 | 0.145 | 0.48 | default, 3e-4 (2.9), 0.606, 0.041853 | 0.24 | 0.13 | 1 | default, 3e-4 (2.9), 0.606, 0.041853 | 0.24 | 0.13 | 1 | 0.63 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-7 | 4x18 | 0.088337 | 0.129 | 0.217 | 0.90 | default, 3e-6 (23.7), 0.849, 0.049567 | 0.26 | 0.16 | 1 | default, 1e-4 (23.8), 0.665, 0.049118 | 0.33 | 0.21 | 1 | 0.75 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.079415 | 0.155 | 0.234 | 0.85 | default, 1e-8 (11.1), 1.651, 0.034149 | 0.14 | 0.10 | 1 | default, 3e-7 (11.4), 1.351, 0.038374 | 0.17 | 0.12 | 1 | 1.11 |  |
| clus-100 | w4-clusters:100000@100 | ours (neon) | node | 1e-3 | 4x18 | 0.062249 | 0.048179 | 0.110 | 0.16 | fastker, 3e-3 (1.6), 0.453, 0.044713 | 0.24 | 0.12 | 1 | fastker, 3e-3 (1.6), 0.453, 0.044713 | 0.24 | 0.12 | 1 | 0.80 |  |
| clus-100 | w4-clusters:100000@100 | ours (neon) | node | 1e-4 | 4x18 | 0.062937 | 0.057183 | 0.120 | 0.18 | fastker, 3e-3 (7.8), 0.453, 0.044713 | 0.27 | 0.14 | 1 | fastker, 3e-3 (7.8), 0.453, 0.044713 | 0.27 | 0.14 | 1 | 0.80 |  |
| clus-100 | w4-clusters:100000@100 | ours (neon) | node | 1e-5 | 4x18 | 0.083064 | 0.067448 | 0.151 | 0.47 | default, 3e-4 (28.4), 0.756, 0.038618 | 0.20 | 0.09 | 1 | default, 3e-4 (28.4), 0.756, 0.038618 | 0.20 | 0.09 | 1 | 1.51 |  |
| clus-100 | w4-clusters:100000@100 | ours (neon) | node | 1e-6 | 4x18 | 0.084967 | 0.071307 | 0.156 | 0.50 | default, 3e-4 (4.8), 0.756, 0.038618 | 0.21 | 0.10 | 1 | default, 3e-4 (4.8), 0.756, 0.038618 | 0.21 | 0.10 | 1 | 1.51 |  |
| clus-100 | w4-clusters:100000@100 | ours (neon) | node | 1e-7 | 4x18 | 0.112 | 0.126 | 0.238 | 0.90 | default, 1e-5 (18.3), 0.909, 0.044755 | 0.26 | 0.15 | 1 | default, 1e-4 (18.6), 0.809, 0.044498 | 0.29 | 0.16 | 1 | 1.60 |  |
| clus-100 | w4-clusters:100000@100 | ours (neon) | node | 1e-8 | 4x18 | 0.105 | 0.154 | 0.259 | 0.93 | default, 1e-8 (5.1), 1.873, 0.049515 | 0.14 | 0.08 | 1 | default, 1e-7 (5.2), 1.647, 0.044077 | 0.16 | 0.10 | 1 | 1.70 |  |
| re-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.040670 | 0.027332 | 0.068002 | 0.25 | fastker, 3e-3 (23.4), 0.344, 0.038864 | 0.20 | 0.09 | 1 | fastker, 3e-3 (23.4), 0.344, 0.038864 | 0.20 | 0.09 | 1 | 0.70 |  |
| re-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.052462 | 0.032478 | 0.084940 | 0.35 | default, 3e-5 (3.5), 0.410, 0.039482 | 0.21 | 0.09 | 1 | default, 3e-4 (3.5), 0.381, 0.037474 | 0.22 | 0.09 | 1 | 1.34 |  |
| re-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 4x18 | 0.090652 | 0.087399 | 0.178 | 0.79 | fastker, 3e-7 (1.6), 0.643, 0.026978 | 0.28 | 0.14 | 1 | fastker, 3e-7 (1.6), 0.643, 0.026978 | 0.28 | 0.14 | 1 | 0.47 |  |
| re-w1-500 | w1@500 | ours (neon) | node | 1e-3 | 4x18 | 1.022 | 0.627 | 1.649 | 4.37 | fastker, 3e-3 (1.5), 14.370, 0.127 | 0.11 | 0.04 | 1 | fastker, 3e-3 (1.5), 14.370, 0.127 | 0.11 | 0.04 | 1 | 27.00 |  |
| re-w1-500 | w1@500 | ours (neon) | node | 1e-6 | 4x18 | 1.229 | 0.955 | 2.184 | 6.82 | fastker, 3e-5 (2.6), 20.327, 0.107 | 0.11 | 0.05 | 1 | default, 3e-4 (2.5), 19.046, 0.170 | 0.11 | 0.05 | 1 | 9.79 |  |
| re-w1-500 | w1@500 | ours (neon) | node | 1e-8 | 4x18 | 0.821 | 1.741 | 2.562 | 7.84 | fastker, 3e-7 (10.6), 23.285, 0.108 | 0.11 | 0.08 | 1 | fastker, 3e-7 (10.6), 23.285, 0.108 | 0.11 | 0.08 | 1 | 12.37 |  |
| re-w3-100 | w3@100 | ours (neon) | node | 1e-3 | 4x18 | 1.260 | 2.109 | 3.369 | 2.88 | fastker, 3e-3 (23.5), 7.880, 0.579 | 0.43 | 0.29 | 1 | fastker, 3e-3 (23.5), 7.880, 0.579 | 0.43 | 0.29 | 1 | 15.72 |  |
| re-w3-100 | w3@100 | ours (neon) | node | 1e-6 | 4x18 | 1.280 | 2.516 | 3.796 | 7.51 | default, 3e-5 (6.0), 11.072, 0.597 | 0.34 | 0.24 | 1 | default, 3e-4 (6.0), 10.873, 0.590 | 0.35 | 0.24 | 1 | 22.25 |  |
| re-w3-100 | w3@100 | ours (neon) | node | 1e-8 | 4x18 | 0.995 | 3.017 | 4.012 | 8.00 | default, 3e-7 (1.4), 12.855, 0.595 | 0.31 | 0.25 | 1 | default, 3e-7 (1.4), 12.855, 0.595 | 0.31 | 0.25 | 1 | 29.77 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.042657 | 0.035068 | 0.077725 | 0.27 | fastker, 3e-3 (16.1), 0.315, 0.005589 | 0.25 | 0.11 | 1 | fastker, 3e-3 (16.1), 0.315, 0.005589 | 0.25 | 0.11 | 1 | 0.70 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.053282 | 0.041029 | 0.094311 | 0.39 | default, 3e-4 (1.6), 0.335, 0.005903 | 0.28 | 0.12 | 1 | default, 3e-4 (1.6), 0.335, 0.005903 | 0.28 | 0.12 | 1 | 1.33 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 4x18 | 0.090658 | 0.111 | 0.202 | 0.85 | default, 3e-7 (1.3), 0.675, 0.005972 | 0.30 | 0.17 | 1 | default, 3e-7 (1.3), 0.675, 0.005972 | 0.30 | 0.17 | 1 | 1.32 |  |
| dp-w3-100 | w3@100 | ours (neon) | node | 1e-3 | 4x18 | 1.278 | 2.927 | 4.205 | 3.74 | default, 3e-3 (13.6), 8.044, 0.717 | 0.52 | 0.40 | 1 | default, 3e-3 (13.6), 8.044, 0.717 | 0.52 | 0.40 | 1 | 119.64 |  |
| dp-w3-100 | w3@100 | ours (neon) | node | 1e-6 | 4x18 | 1.282 | 3.310 | 4.592 | 8.26 | default, 3e-4 (2.3), 11.451, 0.588 | 0.40 | 0.30 | 1 | default, 3e-4 (2.3), 11.451, 0.588 | 0.40 | 0.30 | 1 | 22.07 |  |
| dp-w3-100 | w3@100 | ours (neon) | node | 1e-8 | 4x18 | 1.015 | 3.973 | 4.988 | 9.07 | default, 3e-7 (1.3), 13.771, 0.584 | 0.36 | 0.30 | 1 | default, 3e-7 (1.3), 13.771, 0.584 | 0.36 | 0.30 | 1 | 29.90 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.042630 | 0.052346 | 0.094976 | 0.27 | fastker, 3e-3 (16.1), 0.332, 0.005318 | 0.29 | 0.16 | 1 | fastker, 3e-3 (16.1), 0.332, 0.005318 | 0.29 | 0.16 | 1 | 0.70 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.052977 | 0.058896 | 0.112 | 0.40 | default, 3e-4 (1.6), 0.344, 0.005808 | 0.33 | 0.17 | 1 | default, 3e-4 (1.6), 0.344, 0.005808 | 0.33 | 0.17 | 1 | 1.32 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 4x18 | 0.090516 | 0.159 | 0.250 | 0.85 | default, 3e-7 (1.3), 0.691, 0.005322 | 0.36 | 0.23 | 1 | default, 3e-7 (1.3), 0.691, 0.005322 | 0.36 | 0.23 | 1 | 1.33 |  |
| v8-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.068911 | 0.204 | 0.273 | 1.30 | fastker, 3e-3 (22.1), 0.889, 0.005135 | 0.31 | 0.23 | 1 | fastker, 3e-4 (183.3), 1.170, 0.005199 | 0.23 | 0.18 | 1 | 5.44 |  |
| v8-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.092555 | 0.268 | 0.361 | 1.97 | fastker, 3e-4 (3.5), 1.170, 0.005199 | 0.31 | 0.23 | 1 | fastker, 3e-4 (3.5), 1.170, 0.005199 | 0.31 | 0.23 | 1 | 2.63 |  |
| v8-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 4x18 | 0.102 | 0.710 | 0.812 | 2.73 | fastker, 3e-7 (1.2), 1.497, 0.005054 | 0.54 | 0.48 | 1 | fastker, 3e-7 (1.2), 1.497, 0.005054 | 0.54 | 0.48 | 1 | 3.55 |  |
| v8-w1-500 | w1@500 | ours (neon) | node | 1e-3 | 4x18 | 1.478 | 6.195 | 7.673 | 28.65 | fastker, 3e-4 (2283.7), 82.313, 0.103 | 0.09 | 0.08 | 1 | fastker, 3e-4 (2283.7), 82.313, 0.103 | 0.09 | 0.08 | 1 | 74.11 |  |
| v8-w1-500 | w1@500 | ours (neon) | node | 1e-6 | 4x18 | 1.940 | 10.262 | 12.202 | 45.46 | fastker, 3e-4 (2.8), 82.313, 0.103 | 0.15 | 0.12 | 1 | fastker, 3e-4 (2.8), 82.313, 0.103 | 0.15 | 0.12 | 1 | 74.11 |  |
| v8-w1-500 | w1@500 | ours (neon) | node | 1e-8 | 4x18 | 1.164 | 15.603 | 16.767 | 40.61 | fastker, 3e-8 (10.2), 117.173, 0.108 | 0.14 | 0.13 | 1 | fastker, 3e-7 (10.2), 108.400, 0.107 | 0.15 | 0.14 | 1 | 97.19 |  |
| v8-w3-100 | w3@100 | ours (neon) | node | 1e-3 | 4x18 | 1.277 | 17.601 | 18.878 | 16.87 | fastker, 3e-3 (20.3), 18.491, 0.582 | 1.02 | 0.98 | 2 | fastker, 3e-3 (20.3), 18.491, 0.582 | 1.02 | 0.98 | 2 | 122.19 |  |
| v8-w3-100 | w3@100 | ours (neon) | node | 1e-6 | 4x18 | 1.286 | 20.376 | 21.662 | 27.53 | fastker, 1e-4 (5.0), 69.262, 0.513 | 0.31 | 0.30 | 1 | fastker, 3e-4 (5.0), 68.523, 0.521 | 0.32 | 0.30 | 1 | 69.09 |  |
| v8-w3-100 | w3@100 | ours (neon) | node | 1e-8 | 4x18 | 1.040 | 24.475 | 25.515 | 33.99 | fastker, 3e-7 (1.8), 76.564, 0.515 | 0.33 | 0.32 | 1 | fastker, 3e-7 (1.8), 76.564, 0.515 | 0.33 | 0.32 | 1 | 92.65 |  |
| pot-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.042431 | 0.022980 | 0.065411 | 0.24 | fastker, 3e-3 (22.7), 0.264, 0.005323 | 0.25 | 0.09 | 1 | fastker, 3e-3 (22.7), 0.264, 0.005323 | 0.25 | 0.09 | 1 | 0.70 |  |
| pot-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.054459 | 0.029733 | 0.084192 | 0.36 | default, 1e-5 (3.6), 0.342, 0.005476 | 0.25 | 0.09 | 1 | default, 3e-4 (3.6), 0.299, 0.005900 | 0.28 | 0.10 | 1 | 1.38 |  |
| pot-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 4x18 | 0.095160 | 0.081995 | 0.177 | 0.80 | fastker, 3e-7 (1.2), 0.535, 0.003875 | 0.33 | 0.15 | 1 | fastker, 3e-7 (1.2), 0.535, 0.003875 | 0.33 | 0.15 | 1 | 0.48 |  |
| pot-w1-500 | w1@500 | ours (neon) | node | 1e-3 | 4x18 | 1.049 | 0.569 | 1.618 | 4.30 | fastker, 3e-3 (1.6), 13.967, 0.119 | 0.12 | 0.04 | 1 | fastker, 3e-3 (1.6), 13.967, 0.119 | 0.12 | 0.04 | 1 | 26.94 |  |
| pot-w1-500 | w1@500 | ours (neon) | node | 1e-6 | 4x18 | 1.223 | 0.955 | 2.178 | 6.90 | default, 3e-4 (1.0), 17.835, 0.130 | 0.12 | 0.05 | 1 | default, 3e-4 (1.0), 17.835, 0.130 | 0.12 | 0.05 | 1 | 47.75 |  |
| pot-w1-500 | w1@500 | ours (neon) | node | 1e-8 | 4x18 | 0.830 | 1.717 | 2.547 | 7.83 | fastker, 3e-9 (10.3), 24.324, 0.105 | 0.10 | 0.07 | 1 | fastker, 3e-7 (10.3), 21.834, 0.105 | 0.12 | 0.08 | 1 | 12.74 |  |
| pot-w3-100 | w3@100 | ours (neon) | node | 1e-3 | 4x18 | 1.252 | 1.866 | 3.118 | 2.45 | fastker, 3e-3 (22.8), 6.837, 0.590 | 0.46 | 0.30 | 1 | fastker, 3e-3 (22.8), 6.837, 0.590 | 0.46 | 0.30 | 1 | 15.60 |  |
| pot-w3-100 | w3@100 | ours (neon) | node | 1e-6 | 4x18 | 1.270 | 2.209 | 3.479 | 6.96 | default, 3e-4 (5.4), 7.766, 0.584 | 0.45 | 0.31 | 1 | default, 3e-4 (5.4), 7.766, 0.584 | 0.45 | 0.31 | 1 | 21.81 |  |
| pot-w3-100 | w3@100 | ours (neon) | node | 1e-8 | 4x18 | 0.989 | 2.704 | 3.693 | 7.78 | default, 3e-7 (1.3), 9.651, 0.588 | 0.38 | 0.30 | 1 | default, 3e-7 (1.3), 9.651, 0.588 | 0.38 | 0.30 | 1 | 29.64 |  |
| b11-w1-10 | w1@10/constant | ours (neon) | node | 1e-3 | 4x18 | 0.001312 | 0.001061 | 0.002373 | 0.02 | default, 1e-4 (1.2), 0.005130, 0.000397 | 0.46 | 0.22 | 1 | fastker, 1e-3 (2.3), 0.004119, 0.000356 | 0.58 | 0.28 | 1 | 0.01 |  |
| b11-w1-10 | w1@10/constant | ours (neon) | node | 1e-6 | 4x18 | 0.001295 | 0.001057 | 0.002352 | 0.02 | default, 1e-4 (1.2), 0.005130, 0.000397 | 0.46 | 0.22 | 1 | fastker, 1e-3 (2.3), 0.004119, 0.000356 | 0.57 | 0.28 | 1 | 0.01 | (= 1e-3) |
| b11-w1-10 | w1@10/constant | ours (neon) | node | 1e-8 | 4x18 | 0.001283 | 0.001120 | 0.002403 | 0.02 | default, 1e-4 (1.2), 0.005130, 0.000397 | 0.47 | 0.24 | 1 | fastker, 1e-3 (2.3), 0.004119, 0.000356 | 0.58 | 0.30 | 1 | 0.01 | (= 1e-3) |
| b11-w1-30 | w1@30/constant | ours (neon) | node | 1e-3 | 4x18 | 0.009580 | 0.002635 | 0.012215 | 0.05 | fastker, 3e-3 (6.1), 0.022138, 0.001228 | 0.55 | 0.13 | 1 | fastker, 3e-3 (6.1), 0.022138, 0.001228 | 0.55 | 0.13 | 1 | 0.02 |  |
| b11-w1-30 | w1@30/constant | ours (neon) | node | 1e-6 | 4x18 | 0.014469 | 0.005787 | 0.020256 | 0.10 | default, 3e-4 (5.2), 0.031214, 0.001212 | 0.65 | 0.19 | 1 | default, 3e-4 (5.2), 0.031214, 0.001212 | 0.65 | 0.19 | 1 | 0.03 |  |
| b11-w1-30 | w1@30/constant | ours (neon) | node | 1e-8 | 4x18 | 0.033870 | 0.008303 | 0.042173 | 0.20 | default, 3e-8 (1.0), 0.057682, 0.001214 | 0.73 | 0.15 | 1 | default, 1e-7 (1.1), 0.053655, 0.001091 | 0.79 | 0.16 | 1 | 0.06 |  |
| b11-w1-100 | w1@100/constant | ours (neon) | node | 1e-3 | 4x18 | 0.042105 | 0.027742 | 0.069847 | 0.26 | fastker, 3e-3 (27.4), 0.284, 0.005417 | 0.25 | 0.10 | 1 | fastker, 3e-3 (27.4), 0.284, 0.005417 | 0.25 | 0.10 | 1 | 0.69 |  |
| b11-w1-100 | w1@100/constant | ours (neon) | node | 1e-6 | 4x18 | 0.056047 | 0.033289 | 0.089336 | 0.38 | default, 3e-4 (5.6), 0.324, 0.006174 | 0.28 | 0.10 | 1 | default, 3e-5 (5.7), 0.349, 0.005753 | 0.26 | 0.10 | 1 | 1.33 |  |
| b11-w1-100 | w1@100/constant | ours (neon) | node | 1e-8 | 4x18 | 0.095062 | 0.091073 | 0.186 | 0.83 | fastker, 3e-7 (2.9), 0.601, 0.004073 | 0.31 | 0.15 | 1 | fastker, 3e-7 (2.9), 0.601, 0.004073 | 0.31 | 0.15 | 1 | 0.47 |  |
| b11-w2-10 | w2@10/constant | ours (neon) | node | 1e-3 | 4x18 | 0.003082 | 0.002568 | 0.005650 | 0.02 | default, 3e-3 (3.2), 0.009211, 0.001260 | 0.61 | 0.32 | 1 | default, 3e-3 (3.2), 0.009211, 0.001260 | 0.61 | 0.32 | 1 | 0.01 |  |
| b11-w2-10 | w2@10/constant | ours (neon) | node | 1e-6 | 4x18 | 0.022067 | 0.005400 | 0.027467 | 0.08 | default, 3e-4 (1.7), 0.017367, 0.000828 | 1.58 | 0.33 | 2 | default, 1e-7 (26290516.2), 0.014914, 0.000371 | 1.84 | 0.37 | 3 | 0.02 | **closest, within** |
| b11-w2-10 | w2@10/constant | ours (neon) | node | 1e-8 | 4x18 | 0.001391 | 0.003352 | 0.004743 | 0.02 | fastker, 1e-3 (3.1), 0.010102, 0.000379 | 0.47 | 0.34 | 1 | fastker, 1e-3 (3.1), 0.010102, 0.000379 | 0.47 | 0.34 | 1 | 0.01 |  |
| b11-w2-30 | w2@30/constant | ours (neon) | node | 1e-3 | 4x18 | 0.011859 | 0.005046 | 0.016905 | 0.06 | fastker, 3e-3 (3.2), 0.045905, 0.002268 | 0.37 | 0.12 | 1 | fastker, 3e-3 (3.2), 0.045905, 0.002268 | 0.37 | 0.12 | 1 | 0.05 |  |
| b11-w2-30 | w2@30/constant | ours (neon) | node | 1e-6 | 4x18 | 0.032601 | 0.008068 | 0.040669 | 0.18 | default, 3e-4 (3.2), 0.076373, 0.002215 | 0.53 | 0.11 | 1 | default, 3e-4 (3.2), 0.076373, 0.002215 | 0.53 | 0.11 | 1 | 0.09 |  |
| b11-w2-30 | w2@30/constant | ours (neon) | node | 1e-8 | 4x18 | 0.041354 | 0.036021 | 0.077375 | 0.30 | default, 3e-9 (1.0), 0.170, 0.001547 | 0.45 | 0.21 | 1 | default, 1e-7 (1.1), 0.147, 0.001572 | 0.53 | 0.25 | 1 | 0.15 |  |
| b11-w2-100 | w2@100/constant | ours (neon) | node | 1e-3 | 4x18 | 0.056966 | 0.039261 | 0.096227 | 0.30 | fastker, 3e-3 (32.1), 0.488, 0.009242 | 0.20 | 0.08 | 1 | fastker, 3e-3 (32.1), 0.488, 0.009242 | 0.20 | 0.08 | 1 | 0.93 |  |
| b11-w2-100 | w2@100/constant | ours (neon) | node | 1e-6 | 4x18 | 0.085510 | 0.053922 | 0.139 | 0.59 | default, 1e-4 (3.3), 0.728, 0.011544 | 0.19 | 0.08 | 1 | default, 3e-4 (3.3), 0.687, 0.010301 | 0.20 | 0.08 | 1 | 2.73 |  |
| b11-w2-100 | w2@100/constant | ours (neon) | node | 1e-8 | 4x18 | 0.110 | 0.137 | 0.247 | 1.02 | fastker, 3e-7 (2.5), 1.112, 0.007788 | 0.22 | 0.12 | 1 | fastker, 3e-7 (2.5), 1.112, 0.007788 | 0.22 | 0.12 | 1 | 0.78 |  |
| b11-w3-10 | w3@10/constant | ours (neon) | node | 1e-3 | 4x18 | 0.003295 | 0.002521 | 0.005816 | 0.03 | fastker, 3e-3 (2.3), 0.009667, 0.001227 | 0.60 | 0.30 | 1 | fastker, 3e-3 (2.3), 0.009667, 0.001227 | 0.60 | 0.30 | 1 | 0.02 |  |
| b11-w3-10 | w3@10/constant | ours (neon) | node | 1e-6 | 4x18 | 0.018622 | 0.003822 | 0.022444 | 0.08 | default, 3e-4 (1.0), 0.014847, 0.001150 | 1.51 | 0.28 | 2 | default, 3e-4 (1.0), 0.014847, 0.001150 | 1.51 | 0.28 | 2 | 0.02 | **closest, within** |
| b11-w3-10 | w3@10/constant | ours (neon) | node | 1e-8 | 4x18 | 0.027025 | 0.008723 | 0.035748 | 0.14 | default, 3e-9 (2.4), 0.041064, 0.001243 | 0.87 | 0.22 | 1 | default, 3e-8 (2.5), 0.034631, 0.001197 | 1.03 | 0.26 | 2 | 0.04 |  |
| b11-w3-30 | w3@30/constant | ours (neon) | node | 1e-3 | 4x18 | 0.045894 | 0.032102 | 0.077996 | 0.16 | default, 3e-3 (7.7), 0.129, 0.015905 | 0.61 | 0.28 | 1 | default, 3e-3 (7.7), 0.129, 0.015905 | 0.61 | 0.28 | 1 | 0.53 |  |
| b11-w3-30 | w3@30/constant | ours (neon) | node | 1e-6 | 4x18 | 0.066794 | 0.053534 | 0.120 | 0.65 | default, 3e-4 (2.2), 0.313, 0.015738 | 0.38 | 0.18 | 1 | default, 3e-4 (2.2), 0.313, 0.015738 | 0.38 | 0.18 | 1 | 0.78 |  |
| b11-w3-30 | w3@30/constant | ours (neon) | node | 1e-8 | 4x18 | 0.058240 | 0.109 | 0.167 | 0.56 | fastker, 3e-8 (1.0), 0.437, 0.012096 | 0.38 | 0.26 | 1 | fastker, 1e-7 (1.1), 0.425, 0.012012 | 0.39 | 0.26 | 1 | 0.29 |  |
| b11-pw-500 | w1@500/planewave | ours (neon) | node | 1e-3 | 4x18 | 1.038 | 0.641 | 1.679 | 4.93 | fastker, 3e-3 (1.5), 14.399, 0.126 | 0.12 | 0.04 | 1 | fastker, 3e-3 (1.5), 14.399, 0.126 | 0.12 | 0.04 | 1 | 27.00 |  |
| b11-pw-500 | w1@500/planewave | ours (neon) | node | 1e-6 | 4x18 | 1.247 | 1.021 | 2.268 | 7.60 | fastker, 3e-6 (1.4), 21.272, 0.105 | 0.11 | 0.05 | 1 | default, 3e-4 (1.4), 18.944, 0.131 | 0.12 | 0.05 | 1 | 9.96 |  |
| b11-pw-500 | w1@500/planewave | ours (neon) | node | 1e-8 | 4x18 | 0.837 | 1.813 | 2.650 | 8.61 | fastker, 1e-7 (10.9), 23.894, 0.109 | 0.11 | 0.08 | 1 | fastker, 3e-7 (10.9), 23.213, 0.110 | 0.11 | 0.08 | 1 | 12.47 |  |
| w1-1000 | w1@1000 | ours (neon) | node | 1e-3 | 4x18 | 4.756 | 3.347 | 8.103 | 19.21 | fastker, 3e-3 (1.6), 110.626, 0.831 | 0.07 | 0.03 | 1 | fastker, 3e-3 (1.6), 110.626, 0.831 | 0.07 | 0.03 | 1 | 117.87 |  |
| w1-1000 | w1@1000 | ours (neon) | node | 1e-6 | 4x18 | 5.513 | 5.028 | 10.541 | 29.24 | fastker, 3e-4 (2.3), 137.045, 0.733 | 0.08 | 0.04 | 1 | fastker, 1e-4 (2.3), 139.830, 0.720 | 0.08 | 0.04 | 1 | 44.42 |  |
| w1-1000 | w1@1000 | ours (neon) | node | 1e-8 | 4x18 | 3.523 | 7.902 | 11.425 | 31.70 | fastker, 3e-7 (20.5), 166.264, 0.727 | 0.07 | 0.05 | 1 | fastker, 3e-7 (20.5), 166.264, 0.727 | 0.07 | 0.05 | 1 | 56.75 |  |
| pw-1000 | w1@1000/planewave | ours (neon) | node | 1e-3 | 4x18 | 4.684 | 3.312 | 7.996 | 19.20 | fastker, 1e-3 (2.0), 115.255, 0.826 | 0.07 | 0.03 | 1 | fastker, 1e-3 (2.0), 115.255, 0.826 | 0.07 | 0.03 | 1 | 118.88 |  |
| pw-1000 | w1@1000/planewave | ours (neon) | node | 1e-6 | 4x18 | 5.436 | 5.078 | 10.514 | 29.26 | fastker, 3e-4 (1.8), 136.788, 0.721 | 0.08 | 0.04 | 1 | fastker, 1e-4 (1.8), 140.104, 0.725 | 0.08 | 0.04 | 1 | 44.41 |  |
| pw-1000 | w1@1000/planewave | ours (neon) | node | 1e-8 | 4x18 | 3.496 | 7.882 | 11.378 | 31.71 | fastker, 1e-7 (14.9), 169.743, 0.735 | 0.07 | 0.05 | 1 | fastker, 3e-7 (14.9), 166.522, 0.720 | 0.07 | 0.05 | 1 | 57.34 |  |
- node, ours (neon): 224 runs; closest gmean 0.29 over 224 (0.07–1.58); within gmean 0.29 over 224 (0.07–2.46); flagged 5: w2-10 1e-5, w2-10 1e-6, w2-10 1e-7, b11-w2-10 1e-6, b11-w3-10 1e-6

</details>

**The splits** (`splits`): Kathleen's node split stays 4 × 10 (1.022 of each case's best over 231 cases; 1 × 40 1.296),
locust's 4 × 18 (1.000; 1 × 72 on `t1a` alone, 1.626):
<details><summary>Kathleen (`splits`)</summary>

| row | code | ε | 4x10 build + eval s (÷ best) | 1x40 build + eval s (÷ best) | 4x10 eval s (÷ best) | 1x40 eval s (÷ best) | best |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| b11-pw-500 | ours (avx512) | 1e-3 | 2.743 (1.00) | 4.550 (1.66) | 1.533 (1.00) | 1.801 (1.17) | 4x10 |
| b11-pw-500 | ours (avx512) | 1e-6 | 3.601 (1.00) | 5.426 (1.51) | 2.137 (1.00) | 2.482 (1.16) | 4x10 |
| b11-pw-500 | ours (avx512) | 1e-8 | 5.721 (1.00) | 7.416 (1.30) | 4.089 (1.00) | 4.302 (1.05) | 4x10 |
| b11-w1-10 | ours (avx512) | 1e-3 | 0.004347 (1.04) | 0.004168 (1.00) | 0.000647 (1.00) | 0.002488 (3.85) | 1x40 |
| b11-w1-10 | ours (avx512) | 1e-6 | 0.004315 (1.02) | 0.004213 (1.00) | 0.000677 (1.00) | 0.002499 (3.69) | 1x40 |
| b11-w1-10 | ours (avx512) | 1e-8 | 0.004312 (1.02) | 0.004233 (1.00) | 0.000693 (1.00) | 0.002475 (3.57) | 1x40 |
| b11-w1-100 | ours (avx512) | 1e-3 | 0.125 (1.00) | 0.190 (1.52) | 0.053691 (1.00) | 0.068209 (1.27) | 4x10 |
| b11-w1-100 | ours (avx512) | 1e-6 | 0.166 (1.00) | 0.237 (1.43) | 0.069719 (1.00) | 0.093444 (1.34) | 4x10 |
| b11-w1-100 | ours (avx512) | 1e-8 | 0.343 (1.04) | 0.329 (1.00) | 0.172 (1.00) | 0.181 (1.05) | 1x40 |
| b11-w1-30 | ours (avx512) | 1e-3 | 0.020611 (1.00) | 0.023942 (1.16) | 0.004591 (1.00) | 0.006601 (1.44) | 4x10 |
| b11-w1-30 | ours (avx512) | 1e-6 | 0.025966 (1.00) | 0.030016 (1.16) | 0.005903 (1.00) | 0.006987 (1.18) | 4x10 |
| b11-w1-30 | ours (avx512) | 1e-8 | 0.082759 (1.57) | 0.052706 (1.00) | 0.013862 (1.00) | 0.019912 (1.44) | 1x40 |
| b11-w2-10 | ours (avx512) | 1e-3 | 0.005361 (1.03) | 0.005194 (1.00) | 0.001534 (1.00) | 0.002925 (1.91) | 1x40 |
| b11-w2-10 | ours (avx512) | 1e-6 | 0.005290 (1.06) | 0.004986 (1.00) | 0.001499 (1.00) | 0.002932 (1.96) | 1x40 |
| b11-w2-10 | ours (avx512) | 1e-8 | 0.005427 (1.08) | 0.005046 (1.00) | 0.001503 (1.00) | 0.002916 (1.94) | 1x40 |
| b11-w2-100 | ours (avx512) | 1e-3 | 0.167 (1.00) | 0.264 (1.58) | 0.075043 (1.00) | 0.093978 (1.25) | 4x10 |
| b11-w2-100 | ours (avx512) | 1e-6 | 0.261 (1.00) | 0.359 (1.38) | 0.117 (1.00) | 0.155 (1.32) | 4x10 |
| b11-w2-100 | ours (avx512) | 1e-8 | 0.509 (1.00) | 0.545 (1.07) | 0.306 (1.00) | 0.345 (1.13) | 4x10 |
| b11-w2-30 | ours (avx512) | 1e-3 | 0.034354 (1.00) | 0.043179 (1.26) | 0.010245 (1.00) | 0.015600 (1.52) | 4x10 |
| b11-w2-30 | ours (avx512) | 1e-6 | 0.080410 (1.01) | 0.079960 (1.00) | 0.021139 (1.00) | 0.032757 (1.55) | 1x40 |
| b11-w2-30 | ours (avx512) | 1e-8 | 0.155 (1.18) | 0.131 (1.00) | 0.071023 (1.00) | 0.086367 (1.22) | 1x40 |
| b11-w3-10 | ours (avx512) | 1e-3 | 0.015083 (1.01) | 0.014996 (1.00) | 0.007762 (1.00) | 0.008748 (1.13) | 1x40 |
| b11-w3-10 | ours (avx512) | 1e-6 | 0.044876 (1.89) | 0.023704 (1.00) | 0.005824 (1.02) | 0.005731 (1.00) | 1x40 |
| b11-w3-10 | ours (avx512) | 1e-8 | 0.013614 (1.00) | 0.016685 (1.23) | 0.007114 (1.00) | 0.007988 (1.12) | 4x10 |
| b11-w3-30 | ours (avx512) | 1e-3 | 0.112 (1.00) | 0.176 (1.57) | 0.071931 (1.00) | 0.093490 (1.30) | 4x10 |
| b11-w3-30 | ours (avx512) | 1e-6 | 0.173 (1.00) | 0.204 (1.18) | 0.095776 (1.00) | 0.106 (1.11) | 4x10 |
| b11-w3-30 | ours (avx512) | 1e-8 | 0.296 (1.01) | 0.293 (1.00) | 0.193 (1.02) | 0.190 (1.00) | 1x40 |
| cd-w1-100 | ours (avx512) | 1e-3 | 0.153 (1.00) | 0.222 (1.45) | 0.080570 (1.00) | 0.098054 (1.22) | 4x10 |
| cd-w1-100 | ours (avx512) | 1e-6 | 0.197 (1.00) | 0.277 (1.40) | 0.100 (1.00) | 0.134 (1.34) | 4x10 |
| cd-w1-100 | ours (avx512) | 1e-8 | 0.408 (1.00) | 0.410 (1.00) | 0.237 (1.00) | 0.265 (1.12) | 4x10 |
| clus-1 | ours (avx512) | 1e-3 | 0.155 (1.00) | 0.243 (1.56) | 0.077930 (1.00) | 0.099855 (1.28) | 4x10 |
| clus-1 | ours (avx512) | 1e-4 | 0.176 (1.00) | 0.266 (1.51) | 0.096208 (1.00) | 0.125 (1.30) | 4x10 |
| clus-1 | ours (avx512) | 1e-5 | 0.231 (1.00) | 0.320 (1.39) | 0.126 (1.00) | 0.162 (1.29) | 4x10 |
| clus-1 | ours (avx512) | 1e-6 | 0.256 (1.00) | 0.339 (1.32) | 0.148 (1.00) | 0.177 (1.20) | 4x10 |
| clus-1 | ours (avx512) | 1e-7 | 0.458 (1.00) | 0.537 (1.17) | 0.312 (1.00) | 0.347 (1.11) | 4x10 |
| clus-1 | ours (avx512) | 1e-8 | 0.504 (1.00) | 0.604 (1.20) | 0.362 (1.00) | 0.416 (1.15) | 4x10 |
| clus-10 | ours (avx512) | 1e-3 | 0.155 (1.00) | 0.246 (1.58) | 0.077553 (1.00) | 0.104 (1.34) | 4x10 |
| clus-10 | ours (avx512) | 1e-4 | 0.177 (1.00) | 0.262 (1.48) | 0.096985 (1.00) | 0.120 (1.24) | 4x10 |
| clus-10 | ours (avx512) | 1e-5 | 0.242 (1.00) | 0.327 (1.35) | 0.135 (1.00) | 0.165 (1.22) | 4x10 |
| clus-10 | ours (avx512) | 1e-6 | 0.270 (1.00) | 0.340 (1.26) | 0.157 (1.00) | 0.179 (1.14) | 4x10 |
| clus-10 | ours (avx512) | 1e-7 | 0.449 (1.00) | 0.527 (1.17) | 0.304 (1.00) | 0.340 (1.12) | 4x10 |
| clus-10 | ours (avx512) | 1e-8 | 0.496 (1.00) | 0.583 (1.18) | 0.350 (1.00) | 0.398 (1.14) | 4x10 |
| clus-100 | ours (avx512) | 1e-3 | 0.171 (1.00) | 0.262 (1.53) | 0.079320 (1.00) | 0.104 (1.31) | 4x10 |
| clus-100 | ours (avx512) | 1e-4 | 0.198 (1.00) | 0.286 (1.45) | 0.098713 (1.00) | 0.125 (1.27) | 4x10 |
| clus-100 | ours (avx512) | 1e-5 | 0.271 (1.00) | 0.349 (1.29) | 0.136 (1.00) | 0.165 (1.21) | 4x10 |
| clus-100 | ours (avx512) | 1e-6 | 0.297 (1.00) | 0.371 (1.25) | 0.158 (1.00) | 0.188 (1.19) | 4x10 |
| clus-100 | ours (avx512) | 1e-7 | 0.500 (1.00) | 0.548 (1.10) | 0.307 (1.00) | 0.337 (1.10) | 4x10 |
| clus-100 | ours (avx512) | 1e-8 | 0.553 (1.00) | 0.613 (1.11) | 0.355 (1.00) | 0.400 (1.13) | 4x10 |
| cube-1 | ours (avx512) | 1e-3 | 0.090463 (1.00) | 0.146 (1.62) | 0.058736 (1.00) | 0.074832 (1.27) | 4x10 |
| cube-1 | ours (avx512) | 1e-4 | 0.099377 (1.00) | 0.153 (1.54) | 0.067132 (1.00) | 0.082644 (1.23) | 4x10 |
| cube-1 | ours (avx512) | 1e-5 | 0.134 (1.00) | 0.171 (1.28) | 0.076853 (1.00) | 0.088997 (1.16) | 4x10 |
| cube-1 | ours (avx512) | 1e-6 | 0.138 (1.00) | 0.174 (1.26) | 0.081309 (1.00) | 0.091036 (1.12) | 4x10 |
| cube-1 | ours (avx512) | 1e-7 | 0.219 (1.00) | 0.235 (1.07) | 0.141 (1.00) | 0.145 (1.03) | 4x10 |
| cube-1 | ours (avx512) | 1e-8 | 0.237 (1.00) | 0.248 (1.05) | 0.160 (1.03) | 0.155 (1.00) | 4x10 |
| cube-10 | ours (avx512) | 1e-3 | 0.092166 (1.00) | 0.146 (1.59) | 0.060319 (1.00) | 0.074040 (1.23) | 4x10 |
| cube-10 | ours (avx512) | 1e-4 | 0.098446 (1.00) | 0.156 (1.59) | 0.066327 (1.00) | 0.084327 (1.27) | 4x10 |
| cube-10 | ours (avx512) | 1e-5 | 0.136 (1.00) | 0.173 (1.27) | 0.076036 (1.00) | 0.090869 (1.20) | 4x10 |
| cube-10 | ours (avx512) | 1e-6 | 0.143 (1.00) | 0.175 (1.22) | 0.081029 (1.00) | 0.089842 (1.11) | 4x10 |
| cube-10 | ours (avx512) | 1e-7 | 0.225 (1.00) | 0.236 (1.05) | 0.141 (1.00) | 0.143 (1.01) | 4x10 |
| cube-10 | ours (avx512) | 1e-8 | 0.244 (1.00) | 0.253 (1.04) | 0.162 (1.02) | 0.159 (1.00) | 4x10 |
| cube-100 | ours (avx512) | 1e-3 | 0.154 (1.00) | 0.204 (1.33) | 0.086379 (1.00) | 0.092366 (1.07) | 4x10 |
| cube-100 | ours (avx512) | 1e-4 | 0.171 (1.00) | 0.229 (1.34) | 0.093581 (1.00) | 0.111 (1.19) | 4x10 |
| cube-100 | ours (avx512) | 1e-5 | 0.189 (1.00) | 0.238 (1.26) | 0.105 (1.00) | 0.115 (1.10) | 4x10 |
| cube-100 | ours (avx512) | 1e-6 | 0.200 (1.00) | 0.255 (1.28) | 0.107 (1.00) | 0.125 (1.17) | 4x10 |
| cube-100 | ours (avx512) | 1e-7 | 0.355 (1.06) | 0.335 (1.00) | 0.215 (1.05) | 0.204 (1.00) | 1x40 |
| cube-100 | ours (avx512) | 1e-8 | 0.398 (1.07) | 0.373 (1.00) | 0.230 (1.00) | 0.235 (1.02) | 1x40 |
| dp-w1-100 | ours (avx512) | 1e-3 | 0.135 (1.00) | 0.197 (1.45) | 0.062149 (1.00) | 0.074667 (1.20) | 4x10 |
| dp-w1-100 | ours (avx512) | 1e-6 | 0.181 (1.00) | 0.249 (1.37) | 0.084232 (1.00) | 0.104 (1.23) | 4x10 |
| dp-w1-100 | ours (avx512) | 1e-8 | 0.363 (1.04) | 0.350 (1.00) | 0.192 (1.00) | 0.207 (1.08) | 1x40 |
| dp-w3-100 | ours (avx512) | 1e-3 | 4.844 (1.00) | 8.607 (1.78) | 3.479 (1.00) | 3.876 (1.11) | 4x10 |
| dp-w3-100 | ours (avx512) | 1e-6 | 5.174 (1.00) | 8.712 (1.68) | 3.755 (1.00) | 3.908 (1.04) | 4x10 |
| dp-w3-100 | ours (avx512) | 1e-8 | 9.093 (1.00) | 12.457 (1.37) | 7.614 (1.00) | 7.640 (1.00) | 4x10 |
| plum-1 | ours (avx512) | 1e-3 | 0.168 (1.00) | 0.253 (1.51) | 0.100 (1.00) | 0.133 (1.33) | 4x10 |
| plum-1 | ours (avx512) | 1e-4 | 0.197 (1.00) | 0.288 (1.46) | 0.128 (1.00) | 0.165 (1.29) | 4x10 |
| plum-1 | ours (avx512) | 1e-5 | 0.277 (1.00) | 0.327 (1.18) | 0.177 (1.00) | 0.186 (1.05) | 4x10 |
| plum-1 | ours (avx512) | 1e-6 | 0.293 (1.00) | 0.330 (1.12) | 0.197 (1.05) | 0.188 (1.00) | 4x10 |
| plum-1 | ours (avx512) | 1e-7 | 0.542 (1.00) | 0.550 (1.01) | 0.413 (1.08) | 0.382 (1.00) | 4x10 |
| plum-1 | ours (avx512) | 1e-8 | 0.643 (1.01) | 0.635 (1.00) | 0.508 (1.09) | 0.464 (1.00) | 1x40 |
| plum-10 | ours (avx512) | 1e-3 | 0.168 (1.00) | 0.249 (1.48) | 0.101 (1.00) | 0.129 (1.28) | 4x10 |
| plum-10 | ours (avx512) | 1e-4 | 0.200 (1.00) | 0.286 (1.43) | 0.130 (1.00) | 0.163 (1.25) | 4x10 |
| plum-10 | ours (avx512) | 1e-5 | 0.276 (1.00) | 0.335 (1.21) | 0.174 (1.00) | 0.196 (1.13) | 4x10 |
| plum-10 | ours (avx512) | 1e-6 | 0.300 (1.00) | 0.350 (1.17) | 0.199 (1.00) | 0.205 (1.03) | 4x10 |
| plum-10 | ours (avx512) | 1e-7 | 0.539 (1.00) | 0.548 (1.02) | 0.404 (1.06) | 0.381 (1.00) | 4x10 |
| plum-10 | ours (avx512) | 1e-8 | 0.627 (1.00) | 0.644 (1.03) | 0.492 (1.03) | 0.476 (1.00) | 4x10 |
| plum-100 | ours (avx512) | 1e-3 | 0.236 (1.00) | 0.333 (1.41) | 0.131 (1.00) | 0.172 (1.31) | 4x10 |
| plum-100 | ours (avx512) | 1e-4 | 0.267 (1.00) | 0.350 (1.31) | 0.148 (1.00) | 0.176 (1.19) | 4x10 |
| plum-100 | ours (avx512) | 1e-5 | 0.336 (1.00) | 0.406 (1.21) | 0.181 (1.00) | 0.211 (1.17) | 4x10 |
| plum-100 | ours (avx512) | 1e-6 | 0.367 (1.00) | 0.435 (1.19) | 0.204 (1.00) | 0.231 (1.13) | 4x10 |
| plum-100 | ours (avx512) | 1e-7 | 0.693 (1.01) | 0.683 (1.00) | 0.457 (1.01) | 0.452 (1.00) | 1x40 |
| plum-100 | ours (avx512) | 1e-8 | 0.796 (1.10) | 0.721 (1.00) | 0.571 (1.12) | 0.510 (1.00) | 1x40 |
| pot-w1-100 | ours (avx512) | 1e-3 | 0.116 (1.00) | 0.180 (1.55) | 0.043833 (1.00) | 0.056655 (1.29) | 4x10 |
| pot-w1-100 | ours (avx512) | 1e-6 | 0.160 (1.00) | 0.225 (1.40) | 0.064140 (1.00) | 0.079572 (1.24) | 4x10 |
| pot-w1-100 | ours (avx512) | 1e-8 | 0.323 (1.05) | 0.307 (1.00) | 0.153 (1.00) | 0.162 (1.06) | 1x40 |
| pot-w1-500 | ours (avx512) | 1e-3 | 2.606 (1.00) | 4.299 (1.65) | 1.397 (1.00) | 1.550 (1.11) | 4x10 |
| pot-w1-500 | ours (avx512) | 1e-6 | 3.442 (1.00) | 5.138 (1.49) | 1.952 (1.00) | 2.233 (1.14) | 4x10 |
| pot-w1-500 | ours (avx512) | 1e-8 | 5.238 (1.00) | 7.035 (1.34) | 3.570 (1.00) | 3.877 (1.09) | 4x10 |
| pot-w3-100 | ours (avx512) | 1e-3 | 3.865 (1.00) | 7.508 (1.94) | 2.549 (1.00) | 2.774 (1.09) | 4x10 |
| pot-w3-100 | ours (avx512) | 1e-6 | 4.100 (1.00) | 7.504 (1.83) | 2.723 (1.00) | 2.801 (1.03) | 4x10 |
| pot-w3-100 | ours (avx512) | 1e-8 | 7.689 (1.00) | 10.881 (1.42) | 6.227 (1.02) | 6.104 (1.00) | 4x10 |
| pw-1000 | ours (avx512) | 1e-3 | 13.836 (1.00) | 22.700 (1.64) | 8.195 (1.00) | 9.358 (1.14) | 4x10 |
| pw-1000 | ours (avx512) | 1e-6 | 17.500 (1.00) | 26.765 (1.53) | 11.057 (1.00) | 12.797 (1.16) | 4x10 |
| pw-1000 | ours (avx512) | 1e-8 | 25.990 (1.00) | 35.318 (1.36) | 19.078 (1.00) | 20.501 (1.07) | 4x10 |
| re-w1-100 | ours (avx512) | 1e-3 | 0.124 (1.00) | 0.189 (1.52) | 0.054469 (1.00) | 0.069386 (1.27) | 4x10 |
| re-w1-100 | ours (avx512) | 1e-6 | 0.160 (1.00) | 0.230 (1.43) | 0.065017 (1.00) | 0.084672 (1.30) | 4x10 |
| re-w1-100 | ours (avx512) | 1e-8 | 0.320 (1.08) | 0.297 (1.00) | 0.152 (1.00) | 0.153 (1.01) | 1x40 |
| re-w1-500 | ours (avx512) | 1e-3 | 2.643 (1.00) | 4.357 (1.65) | 1.426 (1.00) | 1.657 (1.16) | 4x10 |
| re-w1-500 | ours (avx512) | 1e-6 | 3.416 (1.00) | 5.244 (1.54) | 1.941 (1.00) | 2.307 (1.19) | 4x10 |
| re-w1-500 | ours (avx512) | 1e-8 | 5.224 (1.00) | 6.983 (1.34) | 3.571 (1.00) | 3.858 (1.08) | 4x10 |
| re-w3-100 | ours (avx512) | 1e-3 | 3.881 (1.00) | 7.625 (1.96) | 2.558 (1.00) | 2.950 (1.15) | 4x10 |
| re-w3-100 | ours (avx512) | 1e-6 | 7.109 (1.00) | 10.864 (1.53) | 5.778 (1.00) | 6.123 (1.06) | 4x10 |
| re-w3-100 | ours (avx512) | 1e-8 | 7.736 (1.00) | 11.134 (1.44) | 6.296 (1.00) | 6.334 (1.01) | 4x10 |
| sphere-1 | ours (avx512) | 1e-3 | 0.075830 (1.00) | 0.144 (1.91) | 0.036645 (1.00) | 0.052232 (1.43) | 4x10 |
| sphere-1 | ours (avx512) | 1e-4 | 0.082831 (1.00) | 0.156 (1.88) | 0.043368 (1.00) | 0.059594 (1.37) | 4x10 |
| sphere-1 | ours (avx512) | 1e-5 | 0.137 (1.00) | 0.199 (1.46) | 0.069819 (1.00) | 0.092263 (1.32) | 4x10 |
| sphere-1 | ours (avx512) | 1e-6 | 0.147 (1.00) | 0.216 (1.47) | 0.081539 (1.00) | 0.108 (1.32) | 4x10 |
| sphere-1 | ours (avx512) | 1e-7 | 0.215 (1.00) | 0.262 (1.22) | 0.130 (1.00) | 0.144 (1.11) | 4x10 |
| sphere-1 | ours (avx512) | 1e-8 | 0.243 (1.00) | 0.283 (1.17) | 0.157 (1.00) | 0.162 (1.03) | 4x10 |
| sphere-10 | ours (avx512) | 1e-3 | 0.075266 (1.00) | 0.144 (1.92) | 0.035948 (1.00) | 0.051384 (1.43) | 4x10 |
| sphere-10 | ours (avx512) | 1e-4 | 0.084018 (1.00) | 0.158 (1.88) | 0.043590 (1.00) | 0.062258 (1.43) | 4x10 |
| sphere-10 | ours (avx512) | 1e-5 | 0.141 (1.00) | 0.202 (1.43) | 0.071278 (1.00) | 0.095580 (1.34) | 4x10 |
| sphere-10 | ours (avx512) | 1e-6 | 0.159 (1.00) | 0.211 (1.33) | 0.088189 (1.00) | 0.103 (1.17) | 4x10 |
| sphere-10 | ours (avx512) | 1e-7 | 0.222 (1.00) | 0.268 (1.21) | 0.132 (1.00) | 0.149 (1.13) | 4x10 |
| sphere-10 | ours (avx512) | 1e-8 | 0.242 (1.00) | 0.302 (1.25) | 0.151 (1.00) | 0.183 (1.21) | 4x10 |
| sphere-100 | ours (avx512) | 1e-3 | 0.133 (1.00) | 0.203 (1.52) | 0.055675 (1.00) | 0.067895 (1.22) | 4x10 |
| sphere-100 | ours (avx512) | 1e-4 | 0.150 (1.00) | 0.228 (1.52) | 0.062118 (1.00) | 0.081063 (1.30) | 4x10 |
| sphere-100 | ours (avx512) | 1e-5 | 0.167 (1.00) | 0.239 (1.43) | 0.071257 (1.00) | 0.084192 (1.18) | 4x10 |
| sphere-100 | ours (avx512) | 1e-6 | 0.184 (1.00) | 0.260 (1.41) | 0.079785 (1.00) | 0.095588 (1.20) | 4x10 |
| sphere-100 | ours (avx512) | 1e-7 | 0.258 (1.00) | 0.352 (1.36) | 0.141 (1.00) | 0.184 (1.30) | 4x10 |
| sphere-100 | ours (avx512) | 1e-8 | 0.367 (1.00) | 0.384 (1.05) | 0.192 (1.00) | 0.221 (1.15) | 4x10 |
| v8-w1-100 | ours (avx512) | 1e-3 | 0.466 (1.00) | 0.586 (1.26) | 0.354 (1.00) | 0.436 (1.23) | 4x10 |
| v8-w1-100 | ours (avx512) | 1e-6 | 0.657 (1.00) | 0.811 (1.23) | 0.508 (1.00) | 0.625 (1.23) | 4x10 |
| v8-w1-100 | ours (avx512) | 1e-8 | 1.429 (1.00) | 1.498 (1.05) | 1.239 (1.00) | 1.333 (1.08) | 4x10 |
| v8-w1-500 | ours (avx512) | 1e-3 | 14.176 (1.00) | 18.461 (1.30) | 12.354 (1.00) | 15.176 (1.23) | 4x10 |
| v8-w1-500 | ours (avx512) | 1e-6 | 20.040 (1.00) | 23.376 (1.17) | 17.460 (1.00) | 19.466 (1.11) | 4x10 |
| v8-w1-500 | ours (avx512) | 1e-8 | 34.604 (1.00) | 38.079 (1.10) | 31.603 (1.00) | 33.953 (1.07) | 4x10 |
| v8-w3-100 | ours (avx512) | 1e-3 | 23.971 (1.00) | 29.202 (1.22) | 22.573 (1.00) | 24.386 (1.08) | 4x10 |
| v8-w3-100 | ours (avx512) | 1e-6 | 25.415 (1.00) | 30.092 (1.18) | 23.941 (1.00) | 25.170 (1.05) | 4x10 |
| v8-w3-100 | ours (avx512) | 1e-8 | 53.592 (1.00) | 57.313 (1.07) | 52.094 (1.00) | 52.283 (1.00) | 4x10 |
| w1-10 | ours (avx512) | 1e-3 | 0.004431 (1.05) | 0.004215 (1.00) | 0.000668 (1.00) | 0.002483 (3.72) | 1x40 |
| w1-10 | ours (avx512) | 1e-4 | 0.004326 (1.04) | 0.004149 (1.00) | 0.000686 (1.00) | 0.002486 (3.62) | 1x40 |
| w1-10 | ours (avx512) | 1e-5 | 0.004444 (1.08) | 0.004120 (1.00) | 0.000671 (1.00) | 0.002482 (3.70) | 1x40 |
| w1-10 | ours (avx512) | 1e-6 | 0.004323 (1.04) | 0.004172 (1.00) | 0.000645 (1.00) | 0.002474 (3.84) | 1x40 |
| w1-10 | ours (avx512) | 1e-7 | 0.004487 (1.08) | 0.004170 (1.00) | 0.000675 (1.00) | 0.002488 (3.69) | 1x40 |
| w1-10 | ours (avx512) | 1e-8 | 0.004467 (1.06) | 0.004200 (1.00) | 0.000665 (1.00) | 0.002476 (3.72) | 1x40 |
| w1-100 | ours (avx512) | 1e-3 | 0.135 (1.00) | 0.193 (1.43) | 0.054796 (1.00) | 0.065382 (1.19) | 4x10 |
| w1-100 | ours (avx512) | 1e-4 | 0.143 (1.00) | 0.209 (1.46) | 0.057970 (1.00) | 0.076692 (1.32) | 4x10 |
| w1-100 | ours (avx512) | 1e-5 | 0.157 (1.00) | 0.222 (1.41) | 0.066011 (1.00) | 0.083669 (1.27) | 4x10 |
| w1-100 | ours (avx512) | 1e-6 | 0.172 (1.00) | 0.237 (1.38) | 0.071644 (1.00) | 0.089049 (1.24) | 4x10 |
| w1-100 | ours (avx512) | 1e-7 | 0.234 (1.00) | 0.315 (1.35) | 0.121 (1.00) | 0.158 (1.31) | 4x10 |
| w1-100 | ours (avx512) | 1e-8 | 0.334 (1.01) | 0.331 (1.00) | 0.163 (1.00) | 0.184 (1.13) | 1x40 |
| w1-1000 | ours (avx512) | 1e-3 | 13.717 (1.00) | 22.762 (1.66) | 8.133 (1.00) | 9.420 (1.16) | 4x10 |
| w1-1000 | ours (avx512) | 1e-6 | 17.515 (1.00) | 26.374 (1.51) | 11.061 (1.00) | 12.487 (1.13) | 4x10 |
| w1-1000 | ours (avx512) | 1e-8 | 26.129 (1.00) | 35.480 (1.36) | 19.217 (1.00) | 20.631 (1.07) | 4x10 |
| w1-250 | ours (avx512) | 1e-3 | 0.629 (1.00) | 0.993 (1.58) | 0.329 (1.00) | 0.398 (1.21) | 4x10 |
| w1-250 | ours (avx512) | 1e-4 | 0.694 (1.00) | 1.089 (1.57) | 0.362 (1.00) | 0.456 (1.26) | 4x10 |
| w1-250 | ours (avx512) | 1e-5 | 0.791 (1.00) | 1.161 (1.47) | 0.423 (1.00) | 0.508 (1.20) | 4x10 |
| w1-250 | ours (avx512) | 1e-6 | 0.853 (1.00) | 1.209 (1.42) | 0.466 (1.00) | 0.538 (1.15) | 4x10 |
| w1-250 | ours (avx512) | 1e-7 | 1.121 (1.00) | 1.523 (1.36) | 0.698 (1.00) | 0.823 (1.18) | 4x10 |
| w1-250 | ours (avx512) | 1e-8 | 1.430 (1.00) | 1.745 (1.22) | 0.952 (1.00) | 1.029 (1.08) | 4x10 |
| w1-30 | ours (avx512) | 1e-3 | 0.020621 (1.00) | 0.025929 (1.26) | 0.004415 (1.00) | 0.007188 (1.63) | 4x10 |
| w1-30 | ours (avx512) | 1e-4 | 0.022579 (1.00) | 0.027052 (1.20) | 0.004928 (1.00) | 0.006755 (1.37) | 4x10 |
| w1-30 | ours (avx512) | 1e-5 | 0.023663 (1.00) | 0.027134 (1.15) | 0.005229 (1.00) | 0.006563 (1.26) | 4x10 |
| w1-30 | ours (avx512) | 1e-6 | 0.026513 (1.00) | 0.031776 (1.20) | 0.005944 (1.00) | 0.008187 (1.38) | 4x10 |
| w1-30 | ours (avx512) | 1e-7 | 0.038868 (1.07) | 0.036315 (1.00) | 0.011708 (1.00) | 0.014362 (1.23) | 1x40 |
| w1-30 | ours (avx512) | 1e-8 | 0.083309 (1.59) | 0.052437 (1.00) | 0.014990 (1.00) | 0.019512 (1.30) | 1x40 |
| w1-500 | ours (avx512) | 1e-3 | 2.780 (1.00) | 4.546 (1.64) | 1.547 (1.00) | 1.801 (1.16) | 4x10 |
| w1-500 | ours (avx512) | 1e-4 | 3.096 (1.00) | 4.932 (1.59) | 1.764 (1.00) | 2.106 (1.19) | 4x10 |
| w1-500 | ours (avx512) | 1e-5 | 3.439 (1.00) | 5.213 (1.52) | 2.001 (1.00) | 2.330 (1.16) | 4x10 |
| w1-500 | ours (avx512) | 1e-6 | 3.707 (1.00) | 5.474 (1.48) | 2.198 (1.00) | 2.559 (1.16) | 4x10 |
| w1-500 | ours (avx512) | 1e-7 | 4.672 (1.00) | 6.561 (1.40) | 3.117 (1.00) | 3.493 (1.12) | 4x10 |
| w1-500 | ours (avx512) | 1e-8 | 5.753 (1.00) | 7.561 (1.31) | 4.070 (1.00) | 4.450 (1.09) | 4x10 |
| w2-10 | ours (avx512) | 1e-3 | 0.005348 (1.05) | 0.005084 (1.00) | 0.001467 (1.00) | 0.002930 (2.00) | 1x40 |
| w2-10 | ours (avx512) | 1e-4 | 0.005381 (1.01) | 0.005331 (1.00) | 0.001467 (1.00) | 0.002927 (2.00) | 1x40 |
| w2-10 | ours (avx512) | 1e-5 | 0.005465 (1.06) | 0.005132 (1.00) | 0.001536 (1.00) | 0.002938 (1.91) | 1x40 |
| w2-10 | ours (avx512) | 1e-6 | 0.005360 (1.00) | 0.005388 (1.01) | 0.001500 (1.00) | 0.002938 (1.96) | 4x10 |
| w2-10 | ours (avx512) | 1e-7 | 0.005308 (1.00) | 0.005454 (1.03) | 0.001445 (1.00) | 0.002929 (2.03) | 4x10 |
| w2-10 | ours (avx512) | 1e-8 | 0.005364 (1.05) | 0.005092 (1.00) | 0.001538 (1.00) | 0.002920 (1.90) | 1x40 |
| w2-100 | ours (avx512) | 1e-3 | 0.167 (1.00) | 0.262 (1.57) | 0.072450 (1.00) | 0.091005 (1.26) | 4x10 |
| w2-100 | ours (avx512) | 1e-4 | 0.181 (1.00) | 0.283 (1.56) | 0.080247 (1.00) | 0.104 (1.30) | 4x10 |
| w2-100 | ours (avx512) | 1e-5 | 0.249 (1.00) | 0.327 (1.31) | 0.111 (1.00) | 0.132 (1.19) | 4x10 |
| w2-100 | ours (avx512) | 1e-6 | 0.266 (1.00) | 0.341 (1.28) | 0.117 (1.00) | 0.140 (1.20) | 4x10 |
| w2-100 | ours (avx512) | 1e-7 | 0.410 (1.00) | 0.495 (1.21) | 0.222 (1.00) | 0.281 (1.27) | 4x10 |
| w2-100 | ours (avx512) | 1e-8 | 0.499 (1.00) | 0.558 (1.12) | 0.295 (1.00) | 0.352 (1.19) | 4x10 |
| w2-250 | ours (avx512) | 1e-3 | 0.841 (1.00) | 1.517 (1.80) | 0.436 (1.00) | 0.545 (1.25) | 4x10 |
| w2-250 | ours (avx512) | 1e-4 | 0.936 (1.00) | 1.616 (1.73) | 0.499 (1.00) | 0.620 (1.24) | 4x10 |
| w2-250 | ours (avx512) | 1e-5 | 1.112 (1.00) | 1.749 (1.57) | 0.612 (1.00) | 0.731 (1.19) | 4x10 |
| w2-250 | ours (avx512) | 1e-6 | 1.228 (1.00) | 1.858 (1.51) | 0.708 (1.00) | 0.820 (1.16) | 4x10 |
| w2-250 | ours (avx512) | 1e-7 | 1.727 (1.00) | 2.411 (1.40) | 1.149 (1.00) | 1.327 (1.15) | 4x10 |
| w2-250 | ours (avx512) | 1e-8 | 2.125 (1.00) | 2.689 (1.27) | 1.483 (1.00) | 1.590 (1.07) | 4x10 |
| w2-30 | ours (avx512) | 1e-3 | 0.033955 (1.00) | 0.041127 (1.21) | 0.010226 (1.00) | 0.013798 (1.35) | 4x10 |
| w2-30 | ours (avx512) | 1e-4 | 0.040416 (1.00) | 0.052538 (1.30) | 0.013325 (1.00) | 0.019804 (1.49) | 4x10 |
| w2-30 | ours (avx512) | 1e-5 | 0.076942 (1.04) | 0.074309 (1.00) | 0.017524 (1.00) | 0.026507 (1.51) | 1x40 |
| w2-30 | ours (avx512) | 1e-6 | 0.085455 (1.13) | 0.075517 (1.00) | 0.022745 (1.00) | 0.027664 (1.22) | 1x40 |
| w2-30 | ours (avx512) | 1e-7 | 0.132 (1.24) | 0.106 (1.00) | 0.049198 (1.00) | 0.062104 (1.26) | 1x40 |
| w2-30 | ours (avx512) | 1e-8 | 0.159 (1.22) | 0.130 (1.00) | 0.074428 (1.00) | 0.084049 (1.13) | 1x40 |
| w2-500 | ours (avx512) | 1e-3 | 3.763 (1.00) | 6.987 (1.86) | 1.999 (1.00) | 2.372 (1.19) | 4x10 |
| w2-500 | ours (avx512) | 1e-4 | 4.121 (1.00) | 7.324 (1.78) | 2.271 (1.00) | 2.653 (1.17) | 4x10 |
| w2-500 | ours (avx512) | 1e-5 | 4.714 (1.00) | 7.835 (1.66) | 2.742 (1.00) | 3.089 (1.13) | 4x10 |
| w2-500 | ours (avx512) | 1e-6 | 5.185 (1.00) | 8.313 (1.60) | 3.110 (1.00) | 3.551 (1.14) | 4x10 |
| w2-500 | ours (avx512) | 1e-7 | 6.914 (1.00) | 10.267 (1.48) | 4.784 (1.00) | 5.309 (1.11) | 4x10 |
| w2-500 | ours (avx512) | 1e-8 | 8.225 (1.00) | 11.382 (1.38) | 5.971 (1.00) | 6.367 (1.07) | 4x10 |
| w3-10 | ours (avx512) | 1e-3 | 0.015588 (1.07) | 0.014606 (1.00) | 0.008033 (1.00) | 0.008289 (1.03) | 1x40 |
| w3-10 | ours (avx512) | 1e-4 | 0.013768 (1.00) | 0.017711 (1.29) | 0.005842 (1.00) | 0.011093 (1.90) | 4x10 |
| w3-10 | ours (avx512) | 1e-5 | 0.044851 (2.03) | 0.022085 (1.00) | 0.005918 (1.04) | 0.005699 (1.00) | 1x40 |
| w3-10 | ours (avx512) | 1e-6 | 0.044613 (1.85) | 0.024084 (1.00) | 0.005911 (1.00) | 0.005929 (1.00) | 1x40 |
| w3-10 | ours (avx512) | 1e-7 | 0.013104 (1.00) | 0.015080 (1.15) | 0.006054 (1.00) | 0.007215 (1.19) | 4x10 |
| w3-10 | ours (avx512) | 1e-8 | 0.014348 (1.00) | 0.017865 (1.25) | 0.007129 (1.00) | 0.008543 (1.20) | 4x10 |
| w3-100 | ours (avx512) | 1e-3 | 4.281 (1.00) | 7.825 (1.83) | 2.946 (1.00) | 3.231 (1.10) | 4x10 |
| w3-100 | ours (avx512) | 1e-4 | 4.600 (1.00) | 8.135 (1.77) | 3.215 (1.00) | 3.460 (1.08) | 4x10 |
| w3-100 | ours (avx512) | 1e-5 | 4.257 (1.00) | 7.886 (1.85) | 2.863 (1.00) | 3.158 (1.10) | 4x10 |
| w3-100 | ours (avx512) | 1e-6 | 4.526 (1.00) | 8.068 (1.78) | 3.122 (1.00) | 3.283 (1.05) | 4x10 |
| w3-100 | ours (avx512) | 1e-7 | 7.531 (1.00) | 10.828 (1.44) | 6.092 (1.01) | 6.054 (1.00) | 4x10 |
| w3-100 | ours (avx512) | 1e-8 | 8.432 (1.00) | 11.682 (1.39) | 6.963 (1.01) | 6.914 (1.00) | 4x10 |
| w3-30 | ours (avx512) | 1e-3 | 0.113 (1.00) | 0.174 (1.54) | 0.073236 (1.00) | 0.090444 (1.23) | 4x10 |
| w3-30 | ours (avx512) | 1e-4 | 0.124 (1.00) | 0.194 (1.57) | 0.080843 (1.00) | 0.109 (1.35) | 4x10 |
| w3-30 | ours (avx512) | 1e-5 | 0.130 (1.00) | 0.193 (1.48) | 0.081370 (1.00) | 0.097175 (1.19) | 4x10 |
| w3-30 | ours (avx512) | 1e-6 | 0.179 (1.00) | 0.216 (1.21) | 0.103 (1.00) | 0.117 (1.14) | 4x10 |
| w3-30 | ours (avx512) | 1e-7 | 0.274 (1.05) | 0.260 (1.00) | 0.171 (1.06) | 0.161 (1.00) | 1x40 |
| w3-30 | ours (avx512) | 1e-8 | 0.296 (1.02) | 0.289 (1.00) | 0.192 (1.03) | 0.187 (1.00) | 1x40 |
| w3u-200 | ours (avx512) | 1e-3 | 1.640 (1.00) | 2.332 (1.42) | 1.225 (1.00) | 1.298 (1.06) | 4x10 |
| w3u-200 | ours (avx512) | 1e-4 | 1.756 (1.00) | 2.435 (1.39) | 1.296 (1.00) | 1.404 (1.08) | 4x10 |
| w3u-200 | ours (avx512) | 1e-5 | 1.835 (1.00) | 2.534 (1.38) | 1.358 (1.00) | 1.472 (1.08) | 4x10 |
| w3u-200 | ours (avx512) | 1e-6 | 1.956 (1.00) | 2.617 (1.34) | 1.469 (1.00) | 1.533 (1.04) | 4x10 |
| w3u-200 | ours (avx512) | 1e-7 | 2.354 (1.00) | 2.946 (1.25) | 1.859 (1.00) | 1.867 (1.00) | 4x10 |
| w3u-200 | ours (avx512) | 1e-8 | 2.784 (1.00) | 3.215 (1.15) | 2.111 (1.01) | 2.098 (1.00) | 4x10 |
| w3u-500 | ours (avx512) | 1e-3 | 4.454 (1.00) | 6.687 (1.50) | 3.127 (1.00) | 3.724 (1.19) | 4x10 |
| w3u-500 | ours (avx512) | 1e-4 | 4.790 (1.00) | 7.110 (1.48) | 3.371 (1.00) | 4.157 (1.23) | 4x10 |
| w3u-500 | ours (avx512) | 1e-5 | 5.279 (1.00) | 7.239 (1.37) | 3.771 (1.00) | 4.209 (1.12) | 4x10 |
| w3u-500 | ours (avx512) | 1e-6 | 5.695 (1.00) | 7.708 (1.35) | 4.115 (1.00) | 4.617 (1.12) | 4x10 |
| w3u-500 | ours (avx512) | 1e-7 | 6.179 (1.00) | 8.420 (1.36) | 4.512 (1.00) | 5.246 (1.16) | 4x10 |
| w3u-500 | ours (avx512) | 1e-8 | 8.554 (1.00) | 9.583 (1.12) | 6.941 (1.08) | 6.447 (1.00) | 4x10 |
- 4x10: build + evaluation gmean ÷ best 1.022 over 231 cases, best on 188; evaluation gmean ÷ best 1.003, best on 211
- 1x40: build + evaluation gmean ÷ best 1.296 over 231 cases, best on 43; evaluation gmean ÷ best 1.247, best on 20
- The node's best split: 4x10; none within 3% of it

</details>
<details><summary>locust (`splits`)</summary>

| row | code | ε | 4x18 build + eval s (÷ best) | 1x72 build + eval s (÷ best) | 4x18 eval s (÷ best) | 1x72 eval s (÷ best) | best |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| b11-pw-500 | ours (neon) | 1e-3 | 1.679 (1.00) | – | 0.641 (1.00) | – | 4x18 |
| b11-pw-500 | ours (neon) | 1e-6 | 2.268 (1.00) | – | 1.021 (1.00) | – | 4x18 |
| b11-pw-500 | ours (neon) | 1e-8 | 2.650 (1.00) | – | 1.813 (1.00) | – | 4x18 |
| b11-w1-10 | ours (neon) | 1e-3 | 0.002373 (1.00) | – | 0.001045 (1.00) | – | 4x18 |
| b11-w1-10 | ours (neon) | 1e-6 | 0.002352 (1.00) | – | 0.001057 (1.00) | – | 4x18 |
| b11-w1-10 | ours (neon) | 1e-8 | 0.002403 (1.00) | – | 0.001081 (1.00) | – | 4x18 |
| b11-w1-100 | ours (neon) | 1e-3 | 0.069847 (1.00) | – | 0.027742 (1.00) | – | 4x18 |
| b11-w1-100 | ours (neon) | 1e-6 | 0.089336 (1.00) | – | 0.033289 (1.00) | – | 4x18 |
| b11-w1-100 | ours (neon) | 1e-8 | 0.186 (1.00) | – | 0.091073 (1.00) | – | 4x18 |
| b11-w1-30 | ours (neon) | 1e-3 | 0.012215 (1.00) | – | 0.002635 (1.00) | – | 4x18 |
| b11-w1-30 | ours (neon) | 1e-6 | 0.020256 (1.00) | – | 0.005626 (1.00) | – | 4x18 |
| b11-w1-30 | ours (neon) | 1e-8 | 0.042173 (1.00) | – | 0.008303 (1.00) | – | 4x18 |
| b11-w2-10 | ours (neon) | 1e-3 | 0.005650 (1.00) | – | 0.002522 (1.00) | – | 4x18 |
| b11-w2-10 | ours (neon) | 1e-6 | 0.027467 (1.00) | – | 0.005400 (1.00) | – | 4x18 |
| b11-w2-10 | ours (neon) | 1e-8 | 0.004743 (1.00) | – | 0.003352 (1.00) | – | 4x18 |
| b11-w2-100 | ours (neon) | 1e-3 | 0.096227 (1.00) | – | 0.039261 (1.00) | – | 4x18 |
| b11-w2-100 | ours (neon) | 1e-6 | 0.139 (1.00) | – | 0.053702 (1.00) | – | 4x18 |
| b11-w2-100 | ours (neon) | 1e-8 | 0.247 (1.00) | – | 0.137 (1.00) | – | 4x18 |
| b11-w2-30 | ours (neon) | 1e-3 | 0.016905 (1.00) | – | 0.005046 (1.00) | – | 4x18 |
| b11-w2-30 | ours (neon) | 1e-6 | 0.040669 (1.00) | – | 0.008068 (1.00) | – | 4x18 |
| b11-w2-30 | ours (neon) | 1e-8 | 0.077375 (1.00) | – | 0.035794 (1.00) | – | 4x18 |
| b11-w3-10 | ours (neon) | 1e-3 | 0.005816 (1.00) | – | 0.002521 (1.00) | – | 4x18 |
| b11-w3-10 | ours (neon) | 1e-6 | 0.022444 (1.00) | – | 0.003822 (1.00) | – | 4x18 |
| b11-w3-10 | ours (neon) | 1e-8 | 0.035748 (1.00) | – | 0.008677 (1.00) | – | 4x18 |
| b11-w3-30 | ours (neon) | 1e-3 | 0.077996 (1.00) | – | 0.032102 (1.00) | – | 4x18 |
| b11-w3-30 | ours (neon) | 1e-6 | 0.120 (1.00) | – | 0.053534 (1.00) | – | 4x18 |
| b11-w3-30 | ours (neon) | 1e-8 | 0.167 (1.00) | – | 0.109 (1.00) | – | 4x18 |
| cd-w1-100 | ours (neon) | 1e-3 | 0.094976 (1.00) | – | 0.052346 (1.00) | – | 4x18 |
| cd-w1-100 | ours (neon) | 1e-6 | 0.112 (1.00) | – | 0.058896 (1.00) | – | 4x18 |
| cd-w1-100 | ours (neon) | 1e-8 | 0.250 (1.00) | – | 0.159 (1.00) | – | 4x18 |
| clus-1 | ours (neon) | 1e-3 | 0.104 (1.00) | – | 0.049391 (1.00) | – | 4x18 |
| clus-1 | ours (neon) | 1e-4 | 0.111 (1.00) | – | 0.056848 (1.00) | – | 4x18 |
| clus-1 | ours (neon) | 1e-5 | 0.135 (1.00) | – | 0.066073 (1.00) | – | 4x18 |
| clus-1 | ours (neon) | 1e-6 | 0.140 (1.00) | – | 0.068896 (1.00) | – | 4x18 |
| clus-1 | ours (neon) | 1e-7 | 0.218 (1.00) | – | 0.131 (1.00) | – | 4x18 |
| clus-1 | ours (neon) | 1e-8 | 0.237 (1.00) | – | 0.159 (1.00) | – | 4x18 |
| clus-10 | ours (neon) | 1e-3 | 0.103 (1.00) | – | 0.048903 (1.00) | – | 4x18 |
| clus-10 | ours (neon) | 1e-4 | 0.112 (1.00) | – | 0.057157 (1.00) | – | 4x18 |
| clus-10 | ours (neon) | 1e-5 | 0.137 (1.00) | – | 0.066495 (1.00) | – | 4x18 |
| clus-10 | ours (neon) | 1e-6 | 0.145 (1.00) | – | 0.071406 (1.00) | – | 4x18 |
| clus-10 | ours (neon) | 1e-7 | 0.217 (1.00) | – | 0.129 (1.00) | – | 4x18 |
| clus-10 | ours (neon) | 1e-8 | 0.234 (1.00) | – | 0.155 (1.00) | – | 4x18 |
| clus-100 | ours (neon) | 1e-3 | 0.110 (1.00) | – | 0.048179 (1.00) | – | 4x18 |
| clus-100 | ours (neon) | 1e-4 | 0.120 (1.00) | – | 0.057183 (1.00) | – | 4x18 |
| clus-100 | ours (neon) | 1e-5 | 0.151 (1.00) | – | 0.067448 (1.00) | – | 4x18 |
| clus-100 | ours (neon) | 1e-6 | 0.156 (1.00) | – | 0.071307 (1.00) | – | 4x18 |
| clus-100 | ours (neon) | 1e-7 | 0.238 (1.00) | – | 0.125 (1.00) | – | 4x18 |
| clus-100 | ours (neon) | 1e-8 | 0.259 (1.00) | – | 0.154 (1.00) | – | 4x18 |
| cube-1 | ours (neon) | 1e-3 | 0.070026 (1.00) | – | 0.029073 (1.00) | – | 4x18 |
| cube-1 | ours (neon) | 1e-4 | 0.084505 (1.00) | – | 0.041871 (1.00) | – | 4x18 |
| cube-1 | ours (neon) | 1e-5 | 0.099633 (1.00) | – | 0.042562 (1.00) | – | 4x18 |
| cube-1 | ours (neon) | 1e-6 | 0.104 (1.00) | – | 0.047459 (1.00) | – | 4x18 |
| cube-1 | ours (neon) | 1e-7 | 0.205 (1.00) | – | 0.133 (1.00) | – | 4x18 |
| cube-1 | ours (neon) | 1e-8 | 0.141 (1.00) | – | 0.095789 (1.00) | – | 4x18 |
| cube-10 | ours (neon) | 1e-3 | 0.072811 (1.00) | – | 0.029434 (1.00) | – | 4x18 |
| cube-10 | ours (neon) | 1e-4 | 0.086564 (1.00) | – | 0.043135 (1.00) | – | 4x18 |
| cube-10 | ours (neon) | 1e-5 | 0.103 (1.00) | – | 0.042976 (1.00) | – | 4x18 |
| cube-10 | ours (neon) | 1e-6 | 0.107 (1.00) | – | 0.047789 (1.00) | – | 4x18 |
| cube-10 | ours (neon) | 1e-7 | 0.214 (1.00) | – | 0.137 (1.00) | – | 4x18 |
| cube-10 | ours (neon) | 1e-8 | 0.142 (1.00) | – | 0.095137 (1.00) | – | 4x18 |
| cube-100 | ours (neon) | 1e-3 | 0.146 (1.00) | – | 0.064049 (1.00) | – | 4x18 |
| cube-100 | ours (neon) | 1e-4 | 0.153 (1.00) | – | 0.068463 (1.00) | – | 4x18 |
| cube-100 | ours (neon) | 1e-5 | 0.160 (1.00) | – | 0.074546 (1.00) | – | 4x18 |
| cube-100 | ours (neon) | 1e-6 | 0.170 (1.00) | – | 0.081205 (1.00) | – | 4x18 |
| cube-100 | ours (neon) | 1e-7 | 0.269 (1.00) | – | 0.164 (1.00) | – | 4x18 |
| cube-100 | ours (neon) | 1e-8 | 0.203 (1.00) | – | 0.113 (1.00) | – | 4x18 |
| dp-w1-100 | ours (neon) | 1e-3 | 0.077725 (1.00) | – | 0.035068 (1.00) | – | 4x18 |
| dp-w1-100 | ours (neon) | 1e-6 | 0.094311 (1.00) | – | 0.041029 (1.00) | – | 4x18 |
| dp-w1-100 | ours (neon) | 1e-8 | 0.202 (1.00) | – | 0.111 (1.00) | – | 4x18 |
| dp-w3-100 | ours (neon) | 1e-3 | 4.205 (1.00) | – | 2.927 (1.00) | – | 4x18 |
| dp-w3-100 | ours (neon) | 1e-6 | 4.592 (1.00) | – | 3.310 (1.00) | – | 4x18 |
| dp-w3-100 | ours (neon) | 1e-8 | 4.988 (1.00) | – | 3.973 (1.00) | – | 4x18 |
| plum-1 | ours (neon) | 1e-3 | 0.114 (1.00) | – | 0.060610 (1.00) | – | 4x18 |
| plum-1 | ours (neon) | 1e-4 | 0.127 (1.00) | – | 0.070227 (1.00) | – | 4x18 |
| plum-1 | ours (neon) | 1e-5 | 0.147 (1.00) | – | 0.079605 (1.00) | – | 4x18 |
| plum-1 | ours (neon) | 1e-6 | 0.162 (1.00) | – | 0.092668 (1.00) | – | 4x18 |
| plum-1 | ours (neon) | 1e-7 | 0.269 (1.00) | – | 0.179 (1.00) | – | 4x18 |
| plum-1 | ours (neon) | 1e-8 | 0.299 (1.00) | – | 0.226 (1.00) | – | 4x18 |
| plum-10 | ours (neon) | 1e-3 | 0.115 (1.00) | – | 0.061733 (1.00) | – | 4x18 |
| plum-10 | ours (neon) | 1e-4 | 0.128 (1.00) | – | 0.071804 (1.00) | – | 4x18 |
| plum-10 | ours (neon) | 1e-5 | 0.154 (1.00) | – | 0.082489 (1.00) | – | 4x18 |
| plum-10 | ours (neon) | 1e-6 | 0.164 (1.00) | – | 0.091160 (1.00) | – | 4x18 |
| plum-10 | ours (neon) | 1e-7 | 0.268 (1.00) | – | 0.176 (1.00) | – | 4x18 |
| plum-10 | ours (neon) | 1e-8 | 0.300 (1.00) | – | 0.224 (1.00) | – | 4x18 |
| plum-100 | ours (neon) | 1e-3 | 0.138 (1.00) | – | 0.065175 (1.00) | – | 4x18 |
| plum-100 | ours (neon) | 1e-4 | 0.174 (1.00) | – | 0.080229 (1.00) | – | 4x18 |
| plum-100 | ours (neon) | 1e-5 | 0.189 (1.00) | – | 0.092261 (1.00) | – | 4x18 |
| plum-100 | ours (neon) | 1e-6 | 0.199 (1.00) | – | 0.100 (1.00) | – | 4x18 |
| plum-100 | ours (neon) | 1e-7 | 0.326 (1.00) | – | 0.196 (1.00) | – | 4x18 |
| plum-100 | ours (neon) | 1e-8 | 0.356 (1.00) | – | 0.240 (1.00) | – | 4x18 |
| pot-w1-100 | ours (neon) | 1e-3 | 0.065411 (1.00) | – | 0.022980 (1.00) | – | 4x18 |
| pot-w1-100 | ours (neon) | 1e-6 | 0.084192 (1.00) | – | 0.029382 (1.00) | – | 4x18 |
| pot-w1-100 | ours (neon) | 1e-8 | 0.177 (1.00) | – | 0.081995 (1.00) | – | 4x18 |
| pot-w1-500 | ours (neon) | 1e-3 | 1.618 (1.00) | – | 0.569 (1.00) | – | 4x18 |
| pot-w1-500 | ours (neon) | 1e-6 | 2.178 (1.00) | – | 0.946 (1.00) | – | 4x18 |
| pot-w1-500 | ours (neon) | 1e-8 | 2.547 (1.00) | – | 1.715 (1.00) | – | 4x18 |
| pot-w3-100 | ours (neon) | 1e-3 | 3.118 (1.00) | – | 1.866 (1.00) | – | 4x18 |
| pot-w3-100 | ours (neon) | 1e-6 | 3.479 (1.00) | – | 2.209 (1.00) | – | 4x18 |
| pot-w3-100 | ours (neon) | 1e-8 | 3.693 (1.00) | – | 2.703 (1.00) | – | 4x18 |
| pw-1000 | ours (neon) | 1e-3 | 7.996 (1.00) | – | 3.312 (1.00) | – | 4x18 |
| pw-1000 | ours (neon) | 1e-6 | 10.514 (1.00) | – | 5.006 (1.00) | – | 4x18 |
| pw-1000 | ours (neon) | 1e-8 | 11.378 (1.00) | – | 7.882 (1.00) | – | 4x18 |
| re-w1-100 | ours (neon) | 1e-3 | 0.068002 (1.00) | – | 0.027332 (1.00) | – | 4x18 |
| re-w1-100 | ours (neon) | 1e-6 | 0.084940 (1.00) | – | 0.032478 (1.00) | – | 4x18 |
| re-w1-100 | ours (neon) | 1e-8 | 0.178 (1.00) | – | 0.087248 (1.00) | – | 4x18 |
| re-w1-500 | ours (neon) | 1e-3 | 1.649 (1.00) | – | 0.621 (1.00) | – | 4x18 |
| re-w1-500 | ours (neon) | 1e-6 | 2.184 (1.00) | – | 0.953 (1.00) | – | 4x18 |
| re-w1-500 | ours (neon) | 1e-8 | 2.562 (1.00) | – | 1.741 (1.00) | – | 4x18 |
| re-w3-100 | ours (neon) | 1e-3 | 3.369 (1.00) | – | 2.109 (1.00) | – | 4x18 |
| re-w3-100 | ours (neon) | 1e-6 | 3.796 (1.00) | – | 2.508 (1.00) | – | 4x18 |
| re-w3-100 | ours (neon) | 1e-8 | 4.012 (1.00) | – | 3.015 (1.00) | – | 4x18 |
| sphere-1 | ours (neon) | 1e-3 | 0.061422 (1.00) | – | 0.025462 (1.00) | – | 4x18 |
| sphere-1 | ours (neon) | 1e-4 | 0.064029 (1.00) | – | 0.026984 (1.00) | – | 4x18 |
| sphere-1 | ours (neon) | 1e-5 | 0.089700 (1.00) | – | 0.040394 (1.00) | – | 4x18 |
| sphere-1 | ours (neon) | 1e-6 | 0.094088 (1.00) | – | 0.043756 (1.00) | – | 4x18 |
| sphere-1 | ours (neon) | 1e-7 | 0.132 (1.00) | – | 0.070495 (1.00) | – | 4x18 |
| sphere-1 | ours (neon) | 1e-8 | 0.126 (1.00) | – | 0.076320 (1.00) | – | 4x18 |
| sphere-10 | ours (neon) | 1e-3 | 0.059864 (1.00) | – | 0.024460 (1.00) | – | 4x18 |
| sphere-10 | ours (neon) | 1e-4 | 0.063197 (1.00) | – | 0.027118 (1.00) | – | 4x18 |
| sphere-10 | ours (neon) | 1e-5 | 0.092500 (1.00) | – | 0.039665 (1.00) | – | 4x18 |
| sphere-10 | ours (neon) | 1e-6 | 0.099704 (1.00) | – | 0.044589 (1.00) | – | 4x18 |
| sphere-10 | ours (neon) | 1e-7 | 0.134 (1.00) | – | 0.069427 (1.00) | – | 4x18 |
| sphere-10 | ours (neon) | 1e-8 | 0.130 (1.00) | – | 0.076899 (1.00) | – | 4x18 |
| sphere-100 | ours (neon) | 1e-3 | 0.087687 (1.00) | – | 0.031140 (1.00) | – | 4x18 |
| sphere-100 | ours (neon) | 1e-4 | 0.091299 (1.00) | – | 0.032717 (1.00) | – | 4x18 |
| sphere-100 | ours (neon) | 1e-5 | 0.119 (1.00) | – | 0.042304 (1.00) | – | 4x18 |
| sphere-100 | ours (neon) | 1e-6 | 0.129 (1.00) | – | 0.046991 (1.00) | – | 4x18 |
| sphere-100 | ours (neon) | 1e-7 | 0.179 (1.00) | – | 0.087603 (1.00) | – | 4x18 |
| sphere-100 | ours (neon) | 1e-8 | 0.191 (1.00) | – | 0.094536 (1.00) | – | 4x18 |
| v8-w1-100 | ours (neon) | 1e-3 | 0.273 (1.00) | – | 0.204 (1.00) | – | 4x18 |
| v8-w1-100 | ours (neon) | 1e-6 | 0.361 (1.00) | – | 0.268 (1.00) | – | 4x18 |
| v8-w1-100 | ours (neon) | 1e-8 | 0.812 (1.00) | – | 0.710 (1.00) | – | 4x18 |
| v8-w1-500 | ours (neon) | 1e-3 | 7.673 (1.00) | – | 6.195 (1.00) | – | 4x18 |
| v8-w1-500 | ours (neon) | 1e-6 | 12.202 (1.00) | – | 10.262 (1.00) | – | 4x18 |
| v8-w1-500 | ours (neon) | 1e-8 | 16.767 (1.00) | – | 15.603 (1.00) | – | 4x18 |
| v8-w3-100 | ours (neon) | 1e-3 | 18.878 (1.00) | – | 17.601 (1.00) | – | 4x18 |
| v8-w3-100 | ours (neon) | 1e-6 | 21.662 (1.00) | – | 20.376 (1.00) | – | 4x18 |
| v8-w3-100 | ours (neon) | 1e-8 | 25.515 (1.00) | – | 24.475 (1.00) | – | 4x18 |
| w1-10 | ours (neon) | 1e-3 | 0.002443 (1.00) | – | 0.001086 (1.00) | – | 4x18 |
| w1-10 | ours (neon) | 1e-4 | 0.002485 (1.00) | – | 0.001075 (1.00) | – | 4x18 |
| w1-10 | ours (neon) | 1e-5 | 0.002494 (1.00) | – | 0.001068 (1.00) | – | 4x18 |
| w1-10 | ours (neon) | 1e-6 | 0.002453 (1.00) | – | 0.001086 (1.00) | – | 4x18 |
| w1-10 | ours (neon) | 1e-7 | 0.002396 (1.00) | – | 0.001088 (1.00) | – | 4x18 |
| w1-10 | ours (neon) | 1e-8 | 0.002411 (1.00) | – | 0.001069 (1.00) | – | 4x18 |
| w1-100 | ours (neon) | 1e-3 | 0.071615 (1.00) | 0.118 (1.65) | 0.028174 (1.00) | 0.032135 (1.14) | 4x18 |
| w1-100 | ours (neon) | 1e-4 | 0.078185 (1.00) | 0.124 (1.59) | 0.029848 (1.00) | 0.035395 (1.19) | 4x18 |
| w1-100 | ours (neon) | 1e-5 | 0.083902 (1.00) | 0.126 (1.50) | 0.031358 (1.00) | 0.035146 (1.12) | 4x18 |
| w1-100 | ours (neon) | 1e-6 | 0.090983 (1.00) | 0.131 (1.44) | 0.033804 (1.00) | 0.038062 (1.13) | 4x18 |
| w1-100 | ours (neon) | 1e-7 | 0.168 (1.00) | 0.182 (1.08) | 0.082545 (1.01) | 0.081524 (1.00) | 4x18 |
| w1-100 | ours (neon) | 1e-8 | 0.188 (1.06) | 0.177 (1.00) | 0.091630 (1.02) | 0.089715 (1.00) | 1x72 |
| w1-1000 | ours (neon) | 1e-3 | 8.103 (1.00) | – | 3.347 (1.00) | – | 4x18 |
| w1-1000 | ours (neon) | 1e-6 | 10.541 (1.00) | – | 5.028 (1.00) | – | 4x18 |
| w1-1000 | ours (neon) | 1e-8 | 11.425 (1.00) | – | 7.902 (1.00) | – | 4x18 |
| w1-250 | ours (neon) | 1e-3 | 0.393 (1.00) | – | 0.153 (1.00) | – | 4x18 |
| w1-250 | ours (neon) | 1e-4 | 0.421 (1.00) | – | 0.167 (1.00) | – | 4x18 |
| w1-250 | ours (neon) | 1e-5 | 0.467 (1.00) | – | 0.193 (1.00) | – | 4x18 |
| w1-250 | ours (neon) | 1e-6 | 0.529 (1.00) | – | 0.230 (1.00) | – | 4x18 |
| w1-250 | ours (neon) | 1e-7 | 0.658 (1.00) | – | 0.361 (1.00) | – | 4x18 |
| w1-250 | ours (neon) | 1e-8 | 0.726 (1.00) | – | 0.478 (1.00) | – | 4x18 |
| w1-30 | ours (neon) | 1e-3 | 0.012683 (1.00) | – | 0.002739 (1.00) | – | 4x18 |
| w1-30 | ours (neon) | 1e-4 | 0.014399 (1.00) | – | 0.003051 (1.00) | – | 4x18 |
| w1-30 | ours (neon) | 1e-5 | 0.016195 (1.00) | – | 0.003436 (1.00) | – | 4x18 |
| w1-30 | ours (neon) | 1e-6 | 0.021060 (1.00) | – | 0.005962 (1.00) | – | 4x18 |
| w1-30 | ours (neon) | 1e-7 | 0.044393 (1.00) | – | 0.008201 (1.00) | – | 4x18 |
| w1-30 | ours (neon) | 1e-8 | 0.042978 (1.00) | – | 0.008352 (1.00) | – | 4x18 |
| w1-500 | ours (neon) | 1e-3 | 1.693 (1.00) | 3.715 (2.19) | 0.644 (1.00) | 0.698 (1.08) | 4x18 |
| w1-500 | ours (neon) | 1e-4 | 1.828 (1.00) | 3.868 (2.12) | 0.729 (1.00) | 0.788 (1.08) | 4x18 |
| w1-500 | ours (neon) | 1e-5 | 1.993 (1.00) | 4.000 (2.01) | 0.828 (1.00) | 0.881 (1.06) | 4x18 |
| w1-500 | ours (neon) | 1e-6 | 2.276 (1.00) | 4.245 (1.87) | 1.034 (1.00) | 1.096 (1.06) | 4x18 |
| w1-500 | ours (neon) | 1e-7 | 2.670 (1.00) | 4.651 (1.74) | 1.504 (1.00) | 1.557 (1.04) | 4x18 |
| w1-500 | ours (neon) | 1e-8 | 2.657 (1.00) | 3.587 (1.35) | 1.832 (1.00) | 1.838 (1.00) | 4x18 |
| w2-10 | ours (neon) | 1e-3 | 0.005788 (1.00) | – | 0.002506 (1.00) | – | 4x18 |
| w2-10 | ours (neon) | 1e-4 | 0.006323 (1.00) | – | 0.002734 (1.00) | – | 4x18 |
| w2-10 | ours (neon) | 1e-5 | 0.026173 (1.00) | – | 0.004503 (1.00) | – | 4x18 |
| w2-10 | ours (neon) | 1e-6 | 0.026859 (1.00) | – | 0.005409 (1.00) | – | 4x18 |
| w2-10 | ours (neon) | 1e-7 | 0.037755 (1.00) | – | 0.008429 (1.00) | – | 4x18 |
| w2-10 | ours (neon) | 1e-8 | 0.004885 (1.00) | – | 0.003347 (1.00) | – | 4x18 |
| w2-100 | ours (neon) | 1e-3 | 0.094979 (1.00) | – | 0.039101 (1.00) | – | 4x18 |
| w2-100 | ours (neon) | 1e-4 | 0.104 (1.00) | – | 0.043477 (1.00) | – | 4x18 |
| w2-100 | ours (neon) | 1e-5 | 0.130 (1.00) | – | 0.049788 (1.00) | – | 4x18 |
| w2-100 | ours (neon) | 1e-6 | 0.136 (1.00) | – | 0.052587 (1.00) | – | 4x18 |
| w2-100 | ours (neon) | 1e-7 | 0.214 (1.00) | – | 0.118 (1.00) | – | 4x18 |
| w2-100 | ours (neon) | 1e-8 | 0.245 (1.00) | – | 0.140 (1.00) | – | 4x18 |
| w2-250 | ours (neon) | 1e-3 | 0.535 (1.00) | – | 0.224 (1.00) | – | 4x18 |
| w2-250 | ours (neon) | 1e-4 | 0.573 (1.00) | – | 0.243 (1.00) | – | 4x18 |
| w2-250 | ours (neon) | 1e-5 | 0.639 (1.00) | – | 0.278 (1.00) | – | 4x18 |
| w2-250 | ours (neon) | 1e-6 | 0.718 (1.00) | – | 0.339 (1.00) | – | 4x18 |
| w2-250 | ours (neon) | 1e-7 | 0.945 (1.00) | – | 0.563 (1.00) | – | 4x18 |
| w2-250 | ours (neon) | 1e-8 | 1.083 (1.00) | – | 0.763 (1.00) | – | 4x18 |
| w2-30 | ours (neon) | 1e-3 | 0.017090 (1.00) | – | 0.004880 (1.00) | – | 4x18 |
| w2-30 | ours (neon) | 1e-4 | 0.018792 (1.00) | – | 0.005002 (1.00) | – | 4x18 |
| w2-30 | ours (neon) | 1e-5 | 0.035670 (1.00) | – | 0.005970 (1.00) | – | 4x18 |
| w2-30 | ours (neon) | 1e-6 | 0.040432 (1.00) | – | 0.008030 (1.00) | – | 4x18 |
| w2-30 | ours (neon) | 1e-7 | 0.058460 (1.00) | – | 0.015405 (1.00) | – | 4x18 |
| w2-30 | ours (neon) | 1e-8 | 0.077164 (1.00) | – | 0.035978 (1.00) | – | 4x18 |
| w2-500 | ours (neon) | 1e-3 | 2.343 (1.00) | 5.242 (2.24) | 0.938 (1.00) | 1.013 (1.08) | 4x18 |
| w2-500 | ours (neon) | 1e-4 | 2.497 (1.00) | 5.461 (2.19) | 1.036 (1.00) | 1.135 (1.10) | 4x18 |
| w2-500 | ours (neon) | 1e-5 | 2.715 (1.00) | 5.602 (2.06) | 1.184 (1.00) | 1.272 (1.07) | 4x18 |
| w2-500 | ours (neon) | 1e-6 | 3.020 (1.00) | 5.891 (1.95) | 1.428 (1.00) | 1.512 (1.06) | 4x18 |
| w2-500 | ours (neon) | 1e-7 | 3.773 (1.00) | 6.769 (1.79) | 2.252 (1.00) | 2.332 (1.04) | 4x18 |
| w2-500 | ours (neon) | 1e-8 | 4.088 (1.00) | 5.950 (1.46) | 2.901 (1.00) | 2.972 (1.02) | 4x18 |
| w3-10 | ours (neon) | 1e-3 | 0.005850 (1.00) | – | 0.002477 (1.00) | – | 4x18 |
| w3-10 | ours (neon) | 1e-4 | 0.006345 (1.00) | – | 0.002606 (1.00) | – | 4x18 |
| w3-10 | ours (neon) | 1e-5 | 0.022202 (1.00) | – | 0.003558 (1.00) | – | 4x18 |
| w3-10 | ours (neon) | 1e-6 | 0.022883 (1.00) | – | 0.004031 (1.00) | – | 4x18 |
| w3-10 | ours (neon) | 1e-7 | 0.033538 (1.00) | – | 0.006766 (1.00) | – | 4x18 |
| w3-10 | ours (neon) | 1e-8 | 0.035654 (1.00) | – | 0.008675 (1.00) | – | 4x18 |
| w3-100 | ours (neon) | 1e-3 | 3.528 (1.00) | 7.260 (2.06) | 2.278 (1.00) | 2.382 (1.05) | 4x18 |
| w3-100 | ours (neon) | 1e-4 | 3.702 (1.00) | 7.325 (1.98) | 2.446 (1.00) | 2.550 (1.04) | 4x18 |
| w3-100 | ours (neon) | 1e-5 | 3.772 (1.00) | 7.505 (1.99) | 2.513 (1.00) | 2.609 (1.04) | 4x18 |
| w3-100 | ours (neon) | 1e-6 | 3.923 (1.00) | 7.633 (1.95) | 2.656 (1.00) | 2.722 (1.02) | 4x18 |
| w3-100 | ours (neon) | 1e-7 | 4.471 (1.00) | 8.212 (1.84) | 3.173 (1.00) | 3.214 (1.01) | 4x18 |
| w3-100 | ours (neon) | 1e-8 | 4.134 (1.00) | 6.332 (1.53) | 3.144 (1.00) | 3.196 (1.02) | 4x18 |
| w3-30 | ours (neon) | 1e-3 | 0.079398 (1.00) | – | 0.032218 (1.00) | – | 4x18 |
| w3-30 | ours (neon) | 1e-4 | 0.095880 (1.00) | – | 0.044855 (1.00) | – | 4x18 |
| w3-30 | ours (neon) | 1e-5 | 0.115 (1.00) | – | 0.047195 (1.00) | – | 4x18 |
| w3-30 | ours (neon) | 1e-6 | 0.119 (1.00) | – | 0.053529 (1.00) | – | 4x18 |
| w3-30 | ours (neon) | 1e-7 | 0.243 (1.00) | – | 0.160 (1.00) | – | 4x18 |
| w3-30 | ours (neon) | 1e-8 | 0.167 (1.00) | – | 0.111 (1.00) | – | 4x18 |
| w3u-200 | ours (neon) | 1e-3 | 1.018 (1.00) | – | 0.558 (1.00) | – | 4x18 |
| w3u-200 | ours (neon) | 1e-4 | 1.036 (1.00) | – | 0.582 (1.00) | – | 4x18 |
| w3u-200 | ours (neon) | 1e-5 | 1.073 (1.00) | – | 0.616 (1.00) | – | 4x18 |
| w3u-200 | ours (neon) | 1e-6 | 1.108 (1.00) | – | 0.646 (1.00) | – | 4x18 |
| w3u-200 | ours (neon) | 1e-7 | 1.884 (1.00) | – | 1.385 (1.00) | – | 4x18 |
| w3u-200 | ours (neon) | 1e-8 | 1.613 (1.00) | – | 1.262 (1.00) | – | 4x18 |
| w3u-500 | ours (neon) | 1e-3 | 2.190 (1.00) | 2.923 (1.33) | 1.542 (1.11) | 1.393 (1.00) | 4x18 |
| w3u-500 | ours (neon) | 1e-4 | 2.397 (1.00) | 3.098 (1.29) | 1.726 (1.11) | 1.555 (1.00) | 4x18 |
| w3u-500 | ours (neon) | 1e-5 | 2.556 (1.00) | 3.253 (1.27) | 1.856 (1.10) | 1.682 (1.00) | 4x18 |
| w3u-500 | ours (neon) | 1e-6 | 2.685 (1.00) | 3.369 (1.25) | 1.962 (1.10) | 1.790 (1.00) | 4x18 |
| w3u-500 | ours (neon) | 1e-7 | 3.632 (1.00) | 4.248 (1.17) | 2.862 (1.10) | 2.592 (1.00) | 4x18 |
| w3u-500 | ours (neon) | 1e-8 | 4.009 (1.00) | 4.722 (1.18) | 3.216 (1.07) | 2.998 (1.00) | 4x18 |
- 4x18: build + evaluation gmean ÷ best 1.000 over 231 cases, best on 230; evaluation gmean ÷ best 1.003, best on 223
- 1x72: build + evaluation gmean ÷ best 1.626 over 30 cases, best on 1; evaluation gmean ÷ best 1.047, best on 8
- The node's best split: 4x18; none within 3% of it

</details>

## 2. The flagged cases, traced

`ch9-1c-tables.py flagged` into each machine's `trace.txt`, `ch9-1-runs.sh … trace` (FMM3D's timed build at the flagged
eps, ours at the flagged launch's split with "Levels"), `ch9-1c-tables.py trace`. Kathleen: seven of the eight are the
build on small trees (the largest excess FMM3D's tree and lists against our build, 3–67 ms; no level of ours above
FMM3D's by more than 0.5 ms): CH4.7's cause, which group C's `FormChoice::Matrices` reduced (CH9.1c: 9 such runs on
Kathleen). The eighth, `v8-w3-100` at 10⁻³, is the evaluation with 8 vectors: our P2P 11.3 s against FMM3D's 5.5 s and
the RCR levels 4 and 5 (p 11, 8) 1.9 and 9.3 s against FMM3D's plane waves there, 0.2 and 0.9 s; one vector of the same
case evaluates in 2.95 s (FMM3D's call 7.05 s), so ours with 8 costs 7.7× one, FMM3D's vectorised call 2.5×. Follow-up **CH9.2** (several charge
vectors per call: P2P and the RCR levels per vector), off the list. locust (the trace after the campaign, 23:44–23:54, the gate on): all five flagged cases are the build on small trees,
W2 at kD = 10 (one leaf at its coarse levels) at 10⁻⁵ to 10⁻⁷ and B11's W2 and W3 at kD = 10 at 10⁻⁶: our build exceeds
FMM3D's tree and lists by 17–28 ms, no level of ours FMM3D's by more than 4 ms. CH4.7's cause, as on Kathleen.

#### Kathleen

<details><summary>The traces</summary>

### w1-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 1e-3

FMM3D's call 0.002770 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0002 | 0.0002 |
| M2M | 0.0000 | 0.0000 | -0.0000 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0000 | -0.0001 |
| L2L | 0.0000 | 0.0000 | -0.0000 |
| L2P | 0.0006 | 0.0002 | -0.0004 |
| P2P | 0.0010 | 0.0019 | 0.0009 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0001 | 0.0001 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001136 | 0.068382 | 0.067246 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 18 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 15 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.067246 s); no level (ours at or below FMM3D on each).

### w2-30, node, ε = 1e-5: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 0.069536 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0018 | 0.0008 | -0.0010 |
| M2M | 0.0074 | 0.0006 | -0.0068 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0343 | 0.0136 | -0.0207 |
| L2L | 0.0098 | 0.0005 | -0.0093 |
| L2P | 0.0019 | 0.0016 | -0.0003 |
| P2P | 0.0094 | 0.0058 | -0.0036 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0030 | 0.0030 |
| FMM3D's tree and lists (the call less its steps); our build | 0.004894 | 0.048820 | 0.043926 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 30.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 30.00 | 37 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 15.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 15.00 | 23 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 7.50 | 15 | diagonal 34/34 | 0.0019 | 0.0000 | 0.0050 | 2 | 7.50 | 16 | pw | 0.0075 | 0.0000 | 0.0002 | 0.0043 | -0.0051 |
| 3 | 3.75 | 12 | diagonal 34/34 | 0.0015 | 0.0028 | 0.0000 | 3 | 3.75 | 14 | pw | 0.0030 | 0.0033 | 0.0044 | 0.0035 | -0.0099 |
| 4 | 1.87 | 12 | waves | 0.0024 | 0.0000 | 0.0000 | 4 | 1.87 | 13 | pw | 0.0014 | 0.0033 | 0.0019 | 0.0012 | -0.0055 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.043926 s); no level (ours at or below FMM3D on each).

### w3-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 0.012178 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0010 | 0.0004 | -0.0006 |
| M2M | 0.0011 | 0.0000 | -0.0011 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0034 | 0.0034 | -0.0000 |
| L2L | 0.0011 | 0.0000 | -0.0011 |
| L2P | 0.0005 | 0.0005 | 0.0000 |
| P2P | 0.0021 | 0.0037 | 0.0016 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0007 | 0.0007 |
| FMM3D's tree and lists (the call less its steps); our build | 0.002927 | 0.006105 | 0.003178 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 17 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 13 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 7 | RCR | 0.0034 | 0.0000 | 0.0000 | 2 | 2.50 | 11 | pw | 0.0016 | 0.0000 | 0.0002 | 0.0016 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.003178 s); level 2 (+0.0000 s).

### w3-10, node, ε = 1e-4: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 0.012178 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0010 | 0.0004 | -0.0006 |
| M2M | 0.0011 | 0.0000 | -0.0011 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0034 | 0.0030 | -0.0004 |
| L2L | 0.0011 | 0.0000 | -0.0011 |
| L2P | 0.0005 | 0.0003 | -0.0002 |
| P2P | 0.0021 | 0.0018 | -0.0003 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0005 | 0.0005 |
| FMM3D's tree and lists (the call less its steps); our build | 0.002927 | 0.009401 | 0.006474 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 17 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 13 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 9 | RCR | 0.0030 | 0.0000 | 0.0000 | 2 | 2.50 | 11 | pw | 0.0016 | 0.0000 | 0.0002 | 0.0016 | -0.0004 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.006474 s); no level (ours at or below FMM3D on each).

### w3-10, node, ε = 1e-5: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 0.012178 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0010 | 0.0002 | -0.0008 |
| M2M | 0.0011 | 0.0000 | -0.0011 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0034 | 0.0032 | -0.0002 |
| L2L | 0.0011 | 0.0000 | -0.0011 |
| L2P | 0.0005 | 0.0003 | -0.0002 |
| P2P | 0.0021 | 0.0012 | -0.0009 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0010 | 0.0010 |
| FMM3D's tree and lists (the call less its steps); our build | 0.002927 | 0.016404 | 0.013477 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 17 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 13 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 12 | waves | 0.0032 | 0.0000 | 0.0000 | 2 | 2.50 | 11 | pw | 0.0016 | 0.0000 | 0.0002 | 0.0016 | -0.0002 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.013477 s); no level (ours at or below FMM3D on each).

### v8-w3-100, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 18.242 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.3345 | 0.1028 | -0.2317 |
| M2M | 0.7464 | 0.1422 | -0.6042 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 9.0756 | 11.2957 | 2.2201 |
| L2L | 0.6959 | 0.1222 | -0.5737 |
| L2P | 0.6731 | 0.2697 | -0.4034 |
| P2P | 5.4713 | 11.2506 | 5.7793 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.6578 | 0.6578 |
| FMM3D's tree and lists (the call less its steps); our build | 1.245 | 1.392 | 0.147 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 100.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 100.00 | 103 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 50.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 50.00 | 57 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 25.00 | 28 | diagonal 34/34 | 0.0466 | 0.0000 | 0.0000 | 2 | 25.00 | 34 | pw | 0.0744 | 0.0000 | 0.0004 | 4.5846 | -4.6128 |
| 3 | 12.50 | 16 | diagonal 34/34 | 0.1198 | 0.0000 | 0.0000 | 3 | 12.50 | 22 | pw | 0.0723 | 0.0000 | 0.0001 | 1.6862 | -1.6387 |
| 4 | 6.25 | 11 | RCR | 1.8584 | 0.0000 | 0.0000 | 4 | 6.25 | 17 | pw | 0.2058 | 0.0000 | 0.0002 | 0.7329 | 0.9196 |
| 5 | 3.13 | 8 | RCR | 9.2709 | 0.0000 | 0.0000 | 5 | 3.12 | 15 | pw | 0.9047 | 0.0000 | 0.0002 | 0.4297 | 7.9364 |

Largest excess: stage P2P (+5.779 s); level 5 (+7.9364 s).

### b11-w1-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 1e-3

FMM3D's call 0.002670 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0002 | 0.0002 |
| M2M | 0.0000 | 0.0000 | -0.0000 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0000 | -0.0001 |
| L2L | 0.0000 | 0.0000 | -0.0000 |
| L2P | 0.0006 | 0.0002 | -0.0004 |
| P2P | 0.0010 | 0.0020 | 0.0010 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0001 | 0.0001 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001056 | 0.001630 | 0.000574 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 18 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 15 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage P2P (+0.001019 s); no level (ours at or below FMM3D on each).

### b11-w3-10, node, ε = 1e-3: FMM3D fastker (timed: fastker-timed) at eps = 3e-3

FMM3D's call 0.012123 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0011 | 0.0004 | -0.0007 |
| M2M | 0.0011 | 0.0000 | -0.0011 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0035 | 0.0035 | 0.0000 |
| L2L | 0.0011 | 0.0000 | -0.0011 |
| L2P | 0.0005 | 0.0005 | -0.0000 |
| P2P | 0.0021 | 0.0036 | 0.0015 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0006 | 0.0006 |
| FMM3D's tree and lists (the call less its steps); our build | 0.002741 | 0.006346 | 0.003605 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 17 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 13 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 7 | RCR | 0.0035 | 0.0000 | 0.0000 | 2 | 2.50 | 11 | pw | 0.0019 | 0.0000 | 0.0002 | 0.0009 | 0.0005 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.003605 s); level 2 (+0.0005 s).

</details>

#### locust

<details><summary>The traces</summary>

### w2-10, node, ε = 1e-5: FMM3D default (timed: timed) at eps = 3e-4

FMM3D's call 0.017418 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0005 | 0.0001 | -0.0004 |
| M2M | 0.0010 | 0.0000 | -0.0010 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0060 | 0.0027 | -0.0033 |
| L2L | 0.0010 | 0.0000 | -0.0010 |
| L2P | 0.0010 | 0.0001 | -0.0009 |
| P2P | 0.0064 | 0.0014 | -0.0050 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0002 | 0.0002 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001416 | 0.021701 | 0.020285 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 19 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0008 | 1 | 5.00 | 16 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0008 |
| 2 | 2.50 | 12 | waves | 0.0010 | 0.0004 | 0.0000 | 2 | 2.50 | 15 | pw | 0.0014 | 0.0011 | 0.0023 | 0.0012 | -0.0045 |
| 3 | 1.25 | 12 | waves | 0.0005 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0005 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.020285 s); level 1 (+0.0008 s).

### w2-10, node, ε = 1e-5: FMM3D default (timed: timed) at eps = 1e-7

FMM3D's call 0.015141 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0001 | 0.0001 |
| M2M | 0.0000 | 0.0000 | -0.0000 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0027 | 0.0026 |
| L2L | 0.0000 | 0.0000 | -0.0000 |
| L2P | 0.0017 | 0.0001 | -0.0016 |
| P2P | 0.0124 | 0.0014 | -0.0110 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0002 | 0.0002 |
| FMM3D's tree and lists (the call less its steps); our build | 0.000928 | 0.021701 | 0.020773 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 30 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0008 | 1 | 5.00 | 29 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0008 |
| 2 | 2.50 | 12 | waves | 0.0010 | 0.0004 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0014 |
| 3 | 1.25 | 12 | waves | 0.0005 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0005 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.020773 s); level 2 (+0.0014 s).

### w2-10, node, ε = 1e-6: FMM3D default (timed: timed) at eps = 3e-4

FMM3D's call 0.017418 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0005 | 0.0001 | -0.0004 |
| M2M | 0.0010 | 0.0001 | -0.0009 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0060 | 0.0035 | -0.0025 |
| L2L | 0.0010 | 0.0000 | -0.0010 |
| L2P | 0.0010 | 0.0001 | -0.0009 |
| P2P | 0.0064 | 0.0014 | -0.0050 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0002 | 0.0002 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001416 | 0.021904 | 0.020488 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 19 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0012 | 1 | 5.00 | 16 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0012 |
| 2 | 2.50 | 15 | waves | 0.0011 | 0.0005 | 0.0000 | 2 | 2.50 | 15 | pw | 0.0014 | 0.0011 | 0.0023 | 0.0012 | -0.0043 |
| 3 | 1.25 | 15 | waves | 0.0007 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0007 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.020488 s); level 1 (+0.0012 s).

### w2-10, node, ε = 1e-6: FMM3D default (timed: timed) at eps = 1e-7

FMM3D's call 0.015141 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0001 | 0.0001 |
| M2M | 0.0000 | 0.0001 | 0.0001 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0035 | 0.0034 |
| L2L | 0.0000 | 0.0000 | -0.0000 |
| L2P | 0.0017 | 0.0001 | -0.0016 |
| P2P | 0.0124 | 0.0014 | -0.0110 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0002 | 0.0002 |
| FMM3D's tree and lists (the call less its steps); our build | 0.000928 | 0.021904 | 0.020976 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 30 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0012 | 1 | 5.00 | 29 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0012 |
| 2 | 2.50 | 15 | waves | 0.0011 | 0.0005 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0016 |
| 3 | 1.25 | 15 | waves | 0.0007 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0007 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.020976 s); level 2 (+0.0016 s).

### w2-10, node, ε = 1e-7: FMM3D default (timed: timed) at eps = 1e-6

FMM3D's call 0.025927 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0006 | 0.0002 | -0.0004 |
| M2M | 0.0034 | 0.0002 | -0.0032 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0092 | 0.0060 | -0.0032 |
| L2L | 0.0033 | 0.0001 | -0.0032 |
| L2P | 0.0015 | 0.0002 | -0.0013 |
| P2P | 0.0065 | 0.0016 | -0.0049 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0001 | 0.0001 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001526 | 0.028913 | 0.027387 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 27 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0019 | 1 | 5.00 | 25 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0019 |
| 2 | 2.50 | 28 | waves | 0.0032 | 0.0009 | 0.0000 | 2 | 2.50 | 24 | pw | 0.0020 | 0.0017 | 0.0033 | 0.0021 | -0.0050 |
| 3 | 1.25 | 28 | – | 0.0000 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.027387 s); level 1 (+0.0019 s).

### w2-10, node, ε = 1e-7: FMM3D default (timed: timed) at eps = 1e-7

FMM3D's call 0.015141 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0002 | 0.0002 |
| M2M | 0.0000 | 0.0002 | 0.0002 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0060 | 0.0059 |
| L2L | 0.0000 | 0.0001 | 0.0001 |
| L2P | 0.0017 | 0.0002 | -0.0015 |
| P2P | 0.0124 | 0.0016 | -0.0108 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0001 | 0.0001 |
| FMM3D's tree and lists (the call less its steps); our build | 0.000928 | 0.028913 | 0.027985 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 30 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0019 | 1 | 5.00 | 29 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0019 |
| 2 | 2.50 | 28 | waves | 0.0032 | 0.0009 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0041 |
| 3 | 1.25 | 28 | – | 0.0000 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.027985 s); level 2 (+0.0041 s).

### b11-w2-10, node, ε = 1e-6: FMM3D default (timed: timed) at eps = 3e-4

FMM3D's call 0.017864 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0006 | 0.0001 | -0.0005 |
| M2M | 0.0010 | 0.0001 | -0.0009 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0061 | 0.0035 | -0.0026 |
| L2L | 0.0011 | 0.0000 | -0.0011 |
| L2P | 0.0013 | 0.0001 | -0.0012 |
| P2P | 0.0064 | 0.0014 | -0.0050 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0002 | 0.0002 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001456 | 0.021812 | 0.020356 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 19 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0012 | 1 | 5.00 | 16 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0012 |
| 2 | 2.50 | 15 | waves | 0.0012 | 0.0005 | 0.0000 | 2 | 2.50 | 15 | pw | 0.0014 | 0.0011 | 0.0023 | 0.0013 | -0.0043 |
| 3 | 1.25 | 15 | waves | 0.0006 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0006 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.020356 s); level 1 (+0.0012 s).

### b11-w2-10, node, ε = 1e-6: FMM3D default (timed: timed) at eps = 1e-7

FMM3D's call 0.015240 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0000 | 0.0001 | 0.0001 |
| M2M | 0.0000 | 0.0001 | 0.0001 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0001 | 0.0035 | 0.0034 |
| L2L | 0.0000 | 0.0000 | -0.0000 |
| L2P | 0.0017 | 0.0001 | -0.0016 |
| P2P | 0.0125 | 0.0014 | -0.0111 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0002 | 0.0002 |
| FMM3D's tree and lists (the call less its steps); our build | 0.000926 | 0.021812 | 0.020886 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 9.99 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 9.99 | 30 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0012 | 1 | 5.00 | 29 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0012 |
| 2 | 2.50 | 15 | waves | 0.0012 | 0.0005 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0017 |
| 3 | 1.25 | 15 | waves | 0.0006 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0006 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.020886 s); level 2 (+0.0017 s).

### b11-w3-10, node, ε = 1e-6: FMM3D default (timed: timed) at eps = 3e-4

FMM3D's call 0.015073 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0011 | 0.0001 | -0.0010 |
| M2M | 0.0012 | 0.0000 | -0.0012 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.0043 | 0.0015 | -0.0028 |
| L2L | 0.0010 | 0.0000 | -0.0010 |
| L2P | 0.0004 | 0.0001 | -0.0003 |
| P2P | 0.0051 | 0.0021 | -0.0030 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0003 | 0.0003 |
| FMM3D's tree and lists (the call less its steps); our build | 0.001951 | 0.018950 | 0.016999 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 10.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 10.00 | 19 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 5.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 5.00 | 16 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 2.50 | 15 | waves | 0.0015 | 0.0000 | 0.0000 | 2 | 2.50 | 15 | pw | 0.0025 | 0.0000 | 0.0000 | 0.0016 | -0.0027 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.016999 s); no level (ours at or below FMM3D on each).

</details>

## 3. Accuracy

`ch9-1c-tables.py accuracy <merged>`: per crosscheck (`cross`: FMM3D's reference at 10⁻¹² with its full output, both
codes at the row's ε, `compare --reference` at the node's split) ours' and FMM3D's relative ℓ2 of φ and ∇φ at the 1,000
samples against the direct sum, at every target against the reference, and the worst box (§9.1's box measure against the
reference, ÷ ε). FMM3D runs here at eps = ε, not at matched accuracy. Kathleen ran every crosscheck of d1: tier 1's 27
rows at T3 (`t1-cross`), B11's nine, M16, M18, M21, M22, M26 at real k. locust ran B11's (the accuracy rows were cut,
tier 1's crosscheck not run there: decision 8; the core rows' are CH7.6's).

The extremes of ours over ε (Kathleen, 141 cases): at the samples 0.33 (φ) and 0.93 (∇φ, `m21-750` at 10⁻⁶); at every
target 0.39 (φ, `m22-500` at 10⁻³) and 0.69 (∇φ, `m21-750` at 10⁻⁶); the worst box within D1 (kD ≤ 500) 25.8 ε (`b11-pw-500` at
10⁻⁸, ∇φ), just past it 37.9 ε (`m22-500` at kD = 502.65, 10⁻⁶, φ), beyond it 212.4 ε (`m21-1000` at 10⁻⁸, ∇φ; §9.1 reports it, does not gate it; the H4 gate's W2 constant at kD = 500
was 76.3 ε). The findings:

- **M16** (W1 constant at kD = 350, 700): within ε, worst box 21.3 and 21.6 ε (∇φ, 10⁻⁸ and 10⁻⁶): the high-frequency
  branch holds off its fit grid.
- **M21** (W2 constant at kD = 750, 1000, with B24): within ε at every target; the worst box grows with kD beyond D1
  (83.9 and 212.4 ε at 10⁻⁸, ∇φ), as M21 expected from the levels' count; FMM3D at eps = ε has 1.4 and 1.5 ε there.
- **M22** (W1 constant near kD = 2πn): φ's all-target error 2.46·10⁻⁴, 2.15·10⁻⁷, 1.64·10⁻⁹ at kD = 100.53 against W1@100
  constant's 9.91·10⁻⁵, 8.97·10⁻⁸, 5.77·10⁻¹⁰ (2.4–2.8×; the finding's estimate up to 5×), ∇φ unchanged; at kD = 502.65
  0.39 ε at most; within ε.
- **M26** (the volume grid's constant density, real k): within ε, worst box at most 16.0 ε (kD = 100, 10⁻⁶, ∇φ).
- **M18** (W1 at 30 and 40 points per wavelength, and at kD = 250): within ε, worst box at most 10.9 ε.
- **B19** (the samples against every target on the constant densities): the all-target ℓ2 is 0.47–2.11× the samples' on
  every real-k constant-density row (B19's 4–9× was Yukawa's W1@16; `m26-yk-*` are CH9.1d2's).
- **B11** (both FMM3D builds on the density cases): both builds ran on every B11 row (the times §1, `b11-*`).

#### Kathleen (AVX-512), every crosscheck

<details><summary>`accuracy`</summary>

| row | ε | code | φ | ∇φ | all φ | all ∇φ | worst box φ / ε, ∇φ / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| b11-pw-500 | 1e-3 | ours (avx512) | 7.30e-05 | 1.51e-04 | 7.53e-5 | 1.38e-4 | 13.59 / 20.71 |
| b11-pw-500 | 1e-3 | FMM3D default | 9.21e-05 | 1.10e-04 | 9.29e-5 | 1.09e-4 | 3.04 / 3.20 |
| b11-pw-500 | 1e-3 | FMM3D fastker | 9.18e-05 | 1.10e-04 | 9.29e-5 | 1.09e-4 | 3.05 / 3.20 |
| b11-pw-500 | 1e-6 | ours (avx512) | 2.22e-08 | 5.25e-08 | 3.38e-8 | 6.95e-8 | 10.43 / 17.46 |
| b11-pw-500 | 1e-6 | FMM3D default | 3.66e-08 | 5.91e-08 | 3.43e-8 | 5.30e-8 | 2.22 / 3.19 |
| b11-pw-500 | 1e-6 | FMM3D fastker | 3.62e-08 | 5.84e-08 | 3.38e-8 | 5.14e-8 | 2.19 / 3.13 |
| b11-pw-500 | 1e-8 | ours (avx512) | 2.87e-10 | 4.34e-10 | 3.72e-10 | 6.66e-10 | 16.98 / 25.77 |
| b11-pw-500 | 1e-8 | FMM3D default | 2.64e-11 | 4.32e-11 | 2.85e-11 | 4.67e-11 | 0.43 / 0.67 |
| b11-pw-500 | 1e-8 | FMM3D fastker | 2.63e-11 | 4.32e-11 | 2.84e-11 | 4.67e-11 | 0.43 / 0.67 |
| b11-w1-10 | 1e-3 | ours (avx512) | 9.45e-16 | 1.42e-15 | 1.32e-15 | 1.80e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-3 | FMM3D default | 8.95e-06 | 3.39e-05 | 8.95e-6 | 3.39e-5 | 0.03 / 0.15 |
| b11-w1-10 | 1e-3 | FMM3D fastker | 4.07e-16 | 8.71e-16 | 9.22e-16 | 1.15e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-6 | ours (avx512) | 9.45e-16 | 1.42e-15 | 1.32e-15 | 1.80e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-6 | FMM3D default | 9.11e-16 | 1.22e-15 | 0.00e0 | 0.00e0 | 0.00 / 0.00 |
| b11-w1-10 | 1e-6 | FMM3D fastker | 8.82e-16 | 1.23e-15 | 1.20e-15 | 1.40e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-8 | ours (avx512) | 9.45e-16 | 1.42e-15 | 1.32e-15 | 1.80e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-8 | FMM3D default | 9.11e-16 | 1.22e-15 | 0.00e0 | 0.00e0 | 0.00 / 0.00 |
| b11-w1-10 | 1e-8 | FMM3D fastker | 8.82e-16 | 1.23e-15 | 1.20e-15 | 1.40e-15 | 0.00 / 0.00 |
| b11-w1-100 | 1e-3 | ours (avx512) | 9.53e-05 | 1.70e-04 | 9.91e-5 | 1.75e-4 | 3.56 / 3.63 |
| b11-w1-100 | 1e-3 | FMM3D default | 2.62e-03 | 2.55e-03 | 2.59e-3 | 2.52e-3 | 24.24 / 15.61 |
| b11-w1-100 | 1e-3 | FMM3D fastker | 2.62e-03 | 2.54e-03 | 2.58e-3 | 2.51e-3 | 24.31 / 16.04 |
| b11-w1-100 | 1e-6 | ours (avx512) | 1.02e-07 | 3.59e-07 | 8.97e-8 | 3.30e-7 | 2.52 / 8.12 |
| b11-w1-100 | 1e-6 | FMM3D default | 6.33e-07 | 9.91e-07 | 5.81e-7 | 9.35e-7 | 7.28 / 11.60 |
| b11-w1-100 | 1e-6 | FMM3D fastker | 6.34e-07 | 9.82e-07 | 5.80e-7 | 9.26e-7 | 7.29 / 11.58 |
| b11-w1-100 | 1e-8 | ours (avx512) | 4.35e-10 | 1.52e-09 | 5.77e-10 | 1.85e-9 | 2.17 / 9.54 |
| b11-w1-100 | 1e-8 | FMM3D default | 2.81e-10 | 5.16e-10 | 2.40e-10 | 4.78e-10 | 0.45 / 0.78 |
| b11-w1-100 | 1e-8 | FMM3D fastker | 2.81e-10 | 5.15e-10 | 2.40e-10 | 4.77e-10 | 0.45 / 0.77 |
| b11-w1-30 | 1e-3 | ours (avx512) | 1.15e-05 | 6.07e-05 | 1.24e-5 | 7.07e-5 | 0.24 / 1.19 |
| b11-w1-30 | 1e-3 | FMM3D default | 1.13e-04 | 2.21e-04 | 1.12e-4 | 2.17e-4 | 0.63 / 1.38 |
| b11-w1-30 | 1e-3 | FMM3D fastker | 1.12e-04 | 2.21e-04 | 1.11e-4 | 2.16e-4 | 0.63 / 1.38 |
| b11-w1-30 | 1e-6 | ours (avx512) | 2.22e-08 | 7.49e-08 | 2.51e-8 | 9.19e-8 | 0.49 / 2.19 |
| b11-w1-30 | 1e-6 | FMM3D default | 1.43e-08 | 1.94e-08 | 1.41e-8 | 1.99e-8 | 0.04 / 0.12 |
| b11-w1-30 | 1e-6 | FMM3D fastker | 1.51e-15 | 2.67e-15 | 8.23e-15 | 1.25e-14 | 0.00 / 0.00 |
| b11-w1-30 | 1e-8 | ours (avx512) | 7.88e-13 | 2.01e-12 | 7.07e-13 | 1.63e-12 | 0.00 / 0.00 |
| b11-w1-30 | 1e-8 | FMM3D default | 9.56e-12 | 1.42e-11 | 9.48e-12 | 1.43e-11 | 0.00 / 0.00 |
| b11-w1-30 | 1e-8 | FMM3D fastker | 1.51e-15 | 2.67e-15 | 8.23e-15 | 1.25e-14 | 0.00 / 0.00 |
| b11-w2-10 | 1e-3 | ours (avx512) | 1.14e-15 | 4.58e-15 | 1.45e-15 | 5.65e-15 | 0.00 / 0.00 |
| b11-w2-10 | 1e-3 | FMM3D default | 1.97e-05 | 1.51e-04 | 2.00e-5 | 1.52e-4 | 0.14 / 0.81 |
| b11-w2-10 | 1e-3 | FMM3D fastker | 3.68e-16 | 3.17e-15 | 9.67e-16 | 1.18e-15 | 0.00 / 0.00 |
| b11-w2-10 | 1e-6 | ours (avx512) | 1.14e-15 | 4.58e-15 | 1.45e-15 | 5.65e-15 | 0.00 / 0.00 |
| b11-w2-10 | 1e-6 | FMM3D default | 2.74e-09 | 6.34e-09 | 2.71e-9 | 6.55e-9 | 0.01 / 0.05 |
| b11-w2-10 | 1e-6 | FMM3D fastker | 3.68e-16 | 3.17e-15 | 9.67e-16 | 1.18e-15 | 0.00 / 0.00 |
| b11-w2-10 | 1e-8 | ours (avx512) | 1.14e-15 | 4.58e-15 | 1.45e-15 | 5.65e-15 | 0.00 / 0.00 |
| b11-w2-10 | 1e-8 | FMM3D default | 9.68e-16 | 3.33e-15 | 0.00e0 | 0.00e0 | 0.00 / 0.00 |
| b11-w2-10 | 1e-8 | FMM3D fastker | 3.68e-16 | 3.17e-15 | 9.67e-16 | 1.18e-15 | 0.00 / 0.00 |
| b11-w2-100 | 1e-3 | ours (avx512) | 4.15e-05 | 2.24e-04 | 3.72e-5 | 2.18e-4 | 1.55 / 5.77 |
| b11-w2-100 | 1e-3 | FMM3D default | 1.35e-03 | 3.59e-03 | 1.25e-3 | 3.36e-3 | 15.92 / 33.92 |
| b11-w2-100 | 1e-3 | FMM3D fastker | 1.35e-03 | 3.46e-03 | 1.25e-3 | 3.23e-3 | 15.92 / 34.03 |
| b11-w2-100 | 1e-6 | ours (avx512) | 7.37e-08 | 6.70e-07 | 6.69e-8 | 6.37e-7 | 2.39 / 23.34 |
| b11-w2-100 | 1e-6 | FMM3D default | 2.64e-07 | 1.11e-06 | 2.68e-7 | 1.08e-6 | 11.10 / 40.49 |
| b11-w2-100 | 1e-6 | FMM3D fastker | 2.62e-07 | 1.10e-06 | 2.66e-7 | 1.08e-6 | 11.10 / 40.49 |
| b11-w2-100 | 1e-8 | ours (avx512) | 1.49e-10 | 1.07e-09 | 1.44e-10 | 9.83e-10 | 1.33 / 8.87 |
| b11-w2-100 | 1e-8 | FMM3D default | 9.57e-11 | 4.24e-10 | 1.12e-10 | 4.76e-10 | 0.49 / 2.12 |
| b11-w2-100 | 1e-8 | FMM3D fastker | 9.55e-11 | 4.23e-10 | 1.11e-10 | 4.75e-10 | 0.49 / 2.12 |
| b11-w2-30 | 1e-3 | ours (avx512) | 1.75e-05 | 1.90e-04 | 2.03e-5 | 2.19e-4 | 0.31 / 4.34 |
| b11-w2-30 | 1e-3 | FMM3D default | 6.72e-05 | 3.90e-04 | 7.31e-5 | 4.02e-4 | 1.03 / 2.48 |
| b11-w2-30 | 1e-3 | FMM3D fastker | 6.11e-05 | 1.62e-04 | 6.76e-5 | 1.79e-4 | 1.03 / 2.48 |
| b11-w2-30 | 1e-6 | ours (avx512) | 1.65e-08 | 1.38e-07 | 1.74e-8 | 1.70e-7 | 0.46 / 7.14 |
| b11-w2-30 | 1e-6 | FMM3D default | 1.26e-08 | 2.70e-08 | 1.26e-8 | 2.98e-8 | 0.06 / 0.70 |
| b11-w2-30 | 1e-6 | FMM3D fastker | 7.97e-09 | 1.52e-08 | 7.87e-9 | 1.54e-8 | 0.04 / 0.12 |
| b11-w2-30 | 1e-8 | ours (avx512) | 8.51e-12 | 1.59e-11 | 8.41e-12 | 1.60e-11 | 0.00 / 0.00 |
| b11-w2-30 | 1e-8 | FMM3D default | 8.70e-12 | 1.70e-11 | 8.63e-12 | 1.71e-11 | 0.00 / 0.01 |
| b11-w2-30 | 1e-8 | FMM3D fastker | 8.62e-12 | 1.67e-11 | 8.52e-12 | 1.68e-11 | 0.00 / 0.01 |
| b11-w3-10 | 1e-3 | ours (avx512) | 8.02e-06 | 4.31e-05 | 8.55e-6 | 4.45e-5 | 0.10 / 0.48 |
| b11-w3-10 | 1e-3 | FMM3D default | 1.87e-05 | 3.01e-05 | 1.86e-5 | 3.02e-5 | 0.05 / 0.13 |
| b11-w3-10 | 1e-3 | FMM3D fastker | 1.87e-05 | 3.01e-05 | 1.86e-5 | 3.02e-5 | 0.05 / 0.13 |
| b11-w3-10 | 1e-6 | ours (avx512) | 1.39e-08 | 6.40e-08 | 1.45e-8 | 8.10e-8 | 0.11 / 1.64 |
| b11-w3-10 | 1e-6 | FMM3D default | 1.23e-08 | 1.69e-08 | 1.24e-8 | 1.69e-8 | 0.03 / 0.10 |
| b11-w3-10 | 1e-6 | FMM3D fastker | 1.17e-15 | 8.54e-15 | 2.37e-15 | 2.33e-15 | 0.00 / 0.00 |
| b11-w3-10 | 1e-8 | ours (avx512) | 2.37e-15 | 1.27e-14 | 3.34e-15 | 1.15e-14 | 0.00 / 0.00 |
| b11-w3-10 | 1e-8 | FMM3D default | 1.90e-11 | 2.07e-11 | 1.88e-11 | 2.07e-11 | 0.00 / 0.02 |
| b11-w3-10 | 1e-8 | FMM3D fastker | 1.17e-15 | 8.54e-15 | 2.37e-15 | 2.33e-15 | 0.00 / 0.00 |
| b11-w3-30 | 1e-3 | ours (avx512) | 2.40e-05 | 8.55e-05 | 1.67e-5 | 4.06e-5 | 0.51 / 0.68 |
| b11-w3-30 | 1e-3 | FMM3D default | 1.92e-04 | 2.72e-04 | 1.94e-4 | 1.57e-4 | 1.46 / 0.86 |
| b11-w3-30 | 1e-3 | FMM3D fastker | 1.90e-04 | 2.70e-04 | 1.92e-4 | 1.56e-4 | 1.45 / 0.86 |
| b11-w3-30 | 1e-6 | ours (avx512) | 2.78e-08 | 1.24e-07 | 3.09e-8 | 8.06e-8 | 0.87 / 3.15 |
| b11-w3-30 | 1e-6 | FMM3D default | 3.03e-08 | 4.50e-08 | 3.06e-8 | 2.58e-8 | 0.18 / 0.24 |
| b11-w3-30 | 1e-6 | FMM3D fastker | 3.10e-08 | 3.97e-08 | 3.14e-8 | 2.27e-8 | 0.18 / 0.23 |
| b11-w3-30 | 1e-8 | ours (avx512) | 2.38e-11 | 2.92e-11 | 2.44e-11 | 1.68e-11 | 0.01 / 0.01 |
| b11-w3-30 | 1e-8 | FMM3D default | 2.38e-11 | 3.04e-11 | 2.44e-11 | 1.74e-11 | 0.01 / 0.01 |
| b11-w3-30 | 1e-8 | FMM3D fastker | 2.38e-11 | 3.04e-11 | 2.44e-11 | 1.74e-11 | 0.01 / 0.01 |
| m16-350 | 1e-3 | ours (avx512) | 1.02e-04 | 2.04e-04 | 8.03e-5 | 1.89e-4 | 4.37 / 6.38 |
| m16-350 | 1e-3 | FMM3D default | 5.85e-04 | 1.20e-03 | 6.06e-4 | 1.23e-3 | 4.71 / 7.57 |
| m16-350 | 1e-3 | FMM3D fastker | 5.85e-04 | 1.20e-03 | 6.06e-4 | 1.23e-3 | 4.68 / 7.61 |
| m16-350 | 1e-6 | ours (avx512) | 7.49e-08 | 3.02e-07 | 7.39e-8 | 2.64e-7 | 8.52 / 17.02 |
| m16-350 | 1e-6 | FMM3D default | 9.55e-08 | 2.32e-07 | 9.95e-8 | 2.30e-7 | 1.22 / 2.96 |
| m16-350 | 1e-6 | FMM3D fastker | 9.51e-08 | 2.32e-07 | 9.90e-8 | 2.30e-7 | 1.19 / 2.91 |
| m16-350 | 1e-8 | ours (avx512) | 6.54e-10 | 2.36e-09 | 4.99e-10 | 1.81e-9 | 7.09 / 21.28 |
| m16-350 | 1e-8 | FMM3D default | 4.25e-11 | 1.07e-10 | 4.09e-11 | 1.02e-10 | 0.14 / 0.40 |
| m16-350 | 1e-8 | FMM3D fastker | 4.22e-11 | 1.06e-10 | 4.09e-11 | 1.03e-10 | 0.14 / 0.40 |
| m16-700 | 1e-3 | ours (avx512) | 7.54e-05 | 1.95e-04 | 9.15e-5 | 2.19e-4 | 5.55 / 11.36 |
| m16-700 | 1e-3 | FMM3D fastker | 5.37e-04 | 1.12e-03 | 5.20e-4 | 1.08e-3 | 4.39 / 7.09 |
| m16-700 | 1e-6 | ours (avx512) | 6.35e-08 | 2.99e-07 | 6.03e-8 | 2.64e-7 | 3.59 / 21.63 |
| m16-700 | 1e-6 | FMM3D fastker | 7.11e-08 | 1.80e-07 | 7.22e-8 | 1.80e-7 | 1.32 / 2.98 |
| m16-700 | 1e-8 | ours (avx512) | 4.67e-10 | 1.13e-09 | 6.03e-10 | 1.73e-9 | 4.57 / 13.27 |
| m16-700 | 1e-8 | FMM3D fastker | 3.20e-11 | 7.74e-11 | 3.37e-11 | 8.23e-11 | 0.11 / 0.27 |
| m18-250 | 1e-3 | ours (avx512) | 7.72e-05 | 8.98e-05 | 8.86e-5 | 9.25e-5 | 5.69 / 4.38 |
| m18-250 | 1e-3 | FMM3D default | – | – | – | – | – |
| m18-250 | 1e-3 | FMM3D fastker | 1.83e-04 | 1.06e-04 | 1.83e-4 | 1.04e-4 | 1.33 / 0.69 |
| m18-250 | 1e-6 | ours (avx512) | 8.53e-08 | 1.69e-07 | 6.45e-8 | 1.61e-7 | 4.82 / 8.10 |
| m18-250 | 1e-6 | FMM3D default | 5.91e-08 | 4.61e-08 | 6.31e-8 | 4.85e-8 | 1.16 / 0.64 |
| m18-250 | 1e-6 | FMM3D fastker | 5.88e-08 | 3.92e-08 | 6.29e-8 | 4.14e-8 | 1.16 / 0.65 |
| m18-250 | 1e-8 | ours (avx512) | 3.57e-10 | 2.80e-10 | 4.53e-10 | 3.62e-10 | 6.70 / 5.42 |
| m18-250 | 1e-8 | FMM3D default | 4.55e-11 | 3.47e-11 | 5.17e-11 | 3.89e-11 | 0.17 / 0.12 |
| m18-250 | 1e-8 | FMM3D fastker | 4.53e-11 | 3.22e-11 | 5.17e-11 | 3.62e-11 | 0.17 / 0.12 |
| m18-30 | 1e-3 | ours (avx512) | 5.29e-05 | 4.91e-05 | 5.24e-5 | 5.03e-5 | 2.60 / 2.20 |
| m18-30 | 1e-3 | FMM3D default | 1.07e-03 | 6.31e-04 | 1.10e-3 | 6.22e-4 | 7.36 / 3.21 |
| m18-30 | 1e-3 | FMM3D fastker | 1.07e-03 | 6.15e-04 | 1.10e-3 | 6.04e-4 | 7.46 / 3.14 |
| m18-30 | 1e-6 | ours (avx512) | 8.18e-08 | 1.63e-07 | 9.11e-8 | 1.76e-7 | 4.73 / 8.59 |
| m18-30 | 1e-6 | FMM3D default | 3.00e-07 | 2.55e-07 | 3.05e-7 | 2.37e-7 | 4.55 / 4.55 |
| m18-30 | 1e-6 | FMM3D fastker | 2.99e-07 | 2.53e-07 | 3.05e-7 | 2.33e-7 | 4.53 / 4.49 |
| m18-30 | 1e-8 | ours (avx512) | 1.49e-10 | 1.20e-10 | 1.85e-10 | 1.80e-10 | 1.08 / 1.47 |
| m18-30 | 1e-8 | FMM3D default | 1.34e-10 | 1.24e-10 | 1.32e-10 | 1.22e-10 | 0.27 / 0.33 |
| m18-30 | 1e-8 | FMM3D fastker | 1.34e-10 | 1.24e-10 | 1.32e-10 | 1.21e-10 | 0.27 / 0.33 |
| m18-40 | 1e-3 | ours (avx512) | 5.01e-05 | 6.19e-05 | 5.20e-5 | 5.76e-5 | 1.90 / 1.62 |
| m18-40 | 1e-3 | FMM3D default | 1.10e-03 | 5.02e-04 | 1.11e-3 | 5.10e-4 | 6.69 / 2.79 |
| m18-40 | 1e-3 | FMM3D fastker | 1.10e-03 | 4.95e-04 | 1.11e-3 | 5.04e-4 | 6.71 / 2.84 |
| m18-40 | 1e-6 | ours (avx512) | 1.15e-07 | 2.12e-07 | 9.44e-8 | 1.75e-7 | 5.57 / 10.93 |
| m18-40 | 1e-6 | FMM3D default | 3.11e-07 | 2.01e-07 | 3.05e-7 | 1.95e-7 | 6.27 / 3.27 |
| m18-40 | 1e-6 | FMM3D fastker | 3.11e-07 | 1.99e-07 | 3.05e-7 | 1.92e-7 | 6.30 / 3.25 |
| m18-40 | 1e-8 | ours (avx512) | 1.67e-10 | 1.30e-10 | 1.83e-10 | 1.32e-10 | 1.52 / 1.10 |
| m18-40 | 1e-8 | FMM3D default | 1.32e-10 | 9.81e-11 | 1.28e-10 | 9.91e-11 | 0.38 / 0.37 |
| m18-40 | 1e-8 | FMM3D fastker | 1.31e-10 | 9.65e-11 | 1.27e-10 | 9.68e-11 | 0.39 / 0.37 |
| m21-1000 | 1e-3 | ours (avx512) | 8.99e-05 | 5.81e-04 | 1.03e-4 | 5.46e-4 | 19.22 / 69.86 |
| m21-1000 | 1e-3 | FMM3D fastker | – | – | – | – | – |
| m21-1000 | 1e-6 | ours (avx512) | 5.70e-08 | 5.80e-07 | 6.62e-8 | 4.98e-7 | 18.91 / 41.26 |
| m21-1000 | 1e-6 | FMM3D fastker | 6.91e-08 | 2.37e-07 | 7.15e-8 | 2.35e-7 | 2.15 / 6.81 |
| m21-1000 | 1e-8 | ours (avx512) | 5.23e-10 | 1.57e-09 | 8.87e-10 | 3.32e-9 | 52.56 / 212.38 |
| m21-1000 | 1e-8 | FMM3D fastker | 4.09e-11 | 1.74e-10 | 4.75e-11 | 1.73e-10 | 0.32 / 1.46 |
| m21-750 | 1e-3 | ours (avx512) | 8.36e-05 | 5.47e-04 | 8.36e-5 | 5.17e-4 | 6.29 / 20.25 |
| m21-750 | 1e-3 | FMM3D fastker | – | – | – | – | – |
| m21-750 | 1e-6 | ours (avx512) | 6.95e-08 | 9.32e-07 | 7.34e-8 | 6.87e-7 | 9.37 / 57.59 |
| m21-750 | 1e-6 | FMM3D fastker | 1.19e-07 | 6.65e-07 | 1.17e-7 | 6.41e-7 | 4.59 / 22.05 |
| m21-750 | 1e-8 | ours (avx512) | 3.65e-10 | 1.61e-09 | 4.33e-10 | 1.92e-9 | 15.96 / 83.91 |
| m21-750 | 1e-8 | FMM3D fastker | 4.78e-11 | 2.44e-10 | 5.16e-11 | 2.50e-10 | 0.39 / 1.36 |
| m22-100 | 1e-3 | ours (avx512) | 2.38e-04 | 2.05e-04 | 2.46e-4 | 1.88e-4 | 10.27 / 4.29 |
| m22-100 | 1e-3 | FMM3D default | 6.28e-03 | 2.68e-03 | 6.06e-3 | 2.60e-3 | 56.64 / 15.62 |
| m22-100 | 1e-3 | FMM3D fastker | 6.28e-03 | 2.67e-03 | 6.05e-3 | 2.59e-3 | 56.78 / 16.02 |
| m22-100 | 1e-6 | ours (avx512) | 1.83e-07 | 3.16e-07 | 2.15e-7 | 3.39e-7 | 7.26 / 8.74 |
| m22-100 | 1e-6 | FMM3D default | 1.31e-06 | 9.05e-07 | 1.44e-6 | 1.01e-6 | 17.40 / 13.89 |
| m22-100 | 1e-6 | FMM3D fastker | 1.31e-06 | 8.96e-07 | 1.43e-6 | 1.00e-6 | 17.34 / 13.89 |
| m22-100 | 1e-8 | ours (avx512) | 1.93e-09 | 1.98e-09 | 1.64e-9 | 2.30e-9 | 9.38 / 14.15 |
| m22-100 | 1e-8 | FMM3D default | 5.31e-10 | 4.63e-10 | 6.07e-10 | 5.29e-10 | 1.17 / 0.87 |
| m22-100 | 1e-8 | FMM3D fastker | 5.29e-10 | 4.61e-10 | 6.07e-10 | 5.28e-10 | 1.18 / 0.87 |
| m22-500 | 1e-3 | ours (avx512) | 3.30e-04 | 1.89e-04 | 3.93e-4 | 2.29e-4 | 24.52 / 7.46 |
| m22-500 | 1e-3 | FMM3D default | 6.98e-04 | 3.08e-04 | 6.93e-4 | 3.04e-4 | 4.37 / 1.80 |
| m22-500 | 1e-3 | FMM3D fastker | 7.03e-04 | 3.11e-04 | 6.98e-4 | 3.08e-4 | 4.38 / 1.83 |
| m22-500 | 1e-6 | ours (avx512) | 2.06e-07 | 1.48e-07 | 3.19e-7 | 2.22e-7 | 37.88 / 26.44 |
| m22-500 | 1e-6 | FMM3D default | 2.39e-07 | 1.21e-07 | 2.39e-7 | 1.16e-7 | 5.54 / 2.43 |
| m22-500 | 1e-6 | FMM3D fastker | 2.36e-07 | 1.16e-07 | 2.32e-7 | 1.09e-7 | 5.60 / 2.41 |
| m22-500 | 1e-8 | ours (avx512) | 1.61e-09 | 8.20e-10 | 2.15e-9 | 1.25e-9 | 31.78 / 16.44 |
| m22-500 | 1e-8 | FMM3D default | 2.00e-10 | 1.02e-10 | 1.96e-10 | 1.02e-10 | 0.57 / 0.32 |
| m22-500 | 1e-8 | FMM3D fastker | 1.99e-10 | 1.02e-10 | 1.96e-10 | 1.02e-10 | 0.56 / 0.31 |
| m26-re-100 | 1e-3 | ours (avx512) | 8.54e-05 | 1.58e-04 | 8.46e-5 | 1.49e-4 | 1.30 / 2.81 |
| m26-re-100 | 1e-3 | FMM3D default | 1.36e-03 | 2.25e-03 | 1.33e-3 | 2.23e-3 | 11.20 / 16.96 |
| m26-re-100 | 1e-3 | FMM3D fastker | 1.35e-03 | 2.21e-03 | 1.32e-3 | 2.20e-3 | 11.20 / 16.94 |
| m26-re-100 | 1e-6 | ours (avx512) | 1.29e-07 | 4.13e-07 | 1.32e-7 | 4.79e-7 | 3.07 / 15.98 |
| m26-re-100 | 1e-6 | FMM3D default | 3.42e-07 | 9.00e-07 | 3.65e-7 | 9.05e-7 | 8.58 / 16.87 |
| m26-re-100 | 1e-6 | FMM3D fastker | 3.41e-07 | 8.94e-07 | 3.61e-7 | 9.00e-7 | 8.61 / 16.76 |
| m26-re-100 | 1e-8 | ours (avx512) | 2.29e-10 | 3.95e-10 | 2.34e-10 | 3.70e-10 | 0.40 / 1.24 |
| m26-re-100 | 1e-8 | FMM3D default | 1.72e-10 | 4.14e-10 | 1.80e-10 | 4.40e-10 | 0.61 / 1.38 |
| m26-re-100 | 1e-8 | FMM3D fastker | 1.72e-10 | 4.14e-10 | 1.80e-10 | 4.40e-10 | 0.61 / 1.38 |
| m26-re-30 | 1e-3 | ours (avx512) | 1.23e-05 | 6.92e-05 | 1.33e-5 | 7.04e-5 | 0.29 / 1.00 |
| m26-re-30 | 1e-3 | FMM3D default | 2.01e-04 | 3.82e-04 | 2.01e-4 | 3.78e-4 | 1.58 / 1.99 |
| m26-re-30 | 1e-3 | FMM3D fastker | 2.00e-04 | 3.29e-04 | 2.01e-4 | 3.27e-4 | 1.56 / 1.96 |
| m26-re-30 | 1e-6 | ours (avx512) | 2.60e-08 | 1.29e-07 | 2.56e-8 | 1.32e-7 | 0.46 / 4.12 |
| m26-re-30 | 1e-6 | FMM3D default | 6.61e-08 | 7.75e-08 | 6.56e-8 | 7.56e-8 | 0.16 / 0.33 |
| m26-re-30 | 1e-6 | FMM3D fastker | 3.16e-08 | 4.42e-08 | 3.11e-8 | 4.38e-8 | 0.15 / 0.29 |
| m26-re-30 | 1e-8 | ours (avx512) | 3.89e-11 | 4.26e-11 | 3.81e-11 | 4.21e-11 | 0.01 / 0.01 |
| m26-re-30 | 1e-8 | FMM3D default | 3.89e-11 | 4.25e-11 | 3.81e-11 | 4.21e-11 | 0.01 / 0.01 |
| m26-re-30 | 1e-8 | FMM3D fastker | 3.89e-11 | 4.25e-11 | 3.81e-11 | 4.21e-11 | 0.01 / 0.01 |

</details>

#### locust (NEON), the crosschecks it ran

<details><summary>`accuracy`</summary>

| row | ε | code | φ | ∇φ | all φ | all ∇φ | worst box φ / ε, ∇φ / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| b11-pw-500 | 1e-3 | ours (neon) | 7.39e-05 | 1.63e-04 | 7.71e-5 | 1.56e-4 | 13.67 / 21.05 |
| b11-pw-500 | 1e-3 | FMM3D default | 9.21e-05 | 1.10e-04 | 9.29e-5 | 1.09e-4 | 3.04 / 3.20 |
| b11-pw-500 | 1e-3 | FMM3D fastker | 9.18e-05 | 1.10e-04 | 9.29e-5 | 1.09e-4 | 3.05 / 3.20 |
| b11-pw-500 | 1e-6 | ours (neon) | 2.54e-08 | 7.95e-08 | 3.44e-8 | 7.57e-8 | 10.42 / 17.43 |
| b11-pw-500 | 1e-6 | FMM3D default | 3.66e-08 | 5.91e-08 | 3.43e-8 | 5.30e-8 | 2.22 / 3.19 |
| b11-pw-500 | 1e-6 | FMM3D fastker | 3.62e-08 | 5.84e-08 | 3.38e-8 | 5.14e-8 | 2.19 / 3.13 |
| b11-pw-500 | 1e-8 | ours (neon) | 2.87e-10 | 4.33e-10 | 3.72e-10 | 6.65e-10 | 16.97 / 25.75 |
| b11-pw-500 | 1e-8 | FMM3D default | 2.64e-11 | 4.32e-11 | 2.85e-11 | 4.67e-11 | 0.43 / 0.67 |
| b11-pw-500 | 1e-8 | FMM3D fastker | 2.63e-11 | 4.32e-11 | 2.84e-11 | 4.67e-11 | 0.43 / 0.67 |
| b11-w1-10 | 1e-3 | ours (neon) | 9.54e-16 | 1.42e-15 | 1.33e-15 | 1.81e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-3 | FMM3D default | 8.95e-06 | 3.39e-05 | 8.95e-6 | 3.39e-5 | 0.03 / 0.15 |
| b11-w1-10 | 1e-3 | FMM3D fastker | 4.49e-16 | 9.15e-16 | 9.28e-16 | 1.14e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-6 | ours (neon) | 9.54e-16 | 1.42e-15 | 1.33e-15 | 1.81e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-6 | FMM3D default | 9.11e-16 | 1.22e-15 | 0.00e0 | 0.00e0 | 0.00 / 0.00 |
| b11-w1-10 | 1e-6 | FMM3D fastker | 8.78e-16 | 1.26e-15 | 1.18e-15 | 1.40e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-8 | ours (neon) | 9.54e-16 | 1.42e-15 | 1.33e-15 | 1.81e-15 | 0.00 / 0.00 |
| b11-w1-10 | 1e-8 | FMM3D default | 9.11e-16 | 1.22e-15 | 0.00e0 | 0.00e0 | 0.00 / 0.00 |
| b11-w1-10 | 1e-8 | FMM3D fastker | 8.78e-16 | 1.26e-15 | 1.18e-15 | 1.40e-15 | 0.00 / 0.00 |
| b11-w1-100 | 1e-3 | ours (neon) | 9.55e-05 | 1.70e-04 | 9.94e-5 | 1.76e-4 | 3.57 / 3.65 |
| b11-w1-100 | 1e-3 | FMM3D default | 2.62e-03 | 2.55e-03 | 2.59e-3 | 2.52e-3 | 24.24 / 15.61 |
| b11-w1-100 | 1e-3 | FMM3D fastker | 2.62e-03 | 2.54e-03 | 2.58e-3 | 2.51e-3 | 24.31 / 16.04 |
| b11-w1-100 | 1e-6 | ours (neon) | 1.12e-07 | 4.05e-07 | 1.03e-7 | 3.77e-7 | 2.62 / 8.04 |
| b11-w1-100 | 1e-6 | FMM3D default | 6.33e-07 | 9.91e-07 | 5.81e-7 | 9.35e-7 | 7.28 / 11.60 |
| b11-w1-100 | 1e-6 | FMM3D fastker | 6.34e-07 | 9.82e-07 | 5.80e-7 | 9.26e-7 | 7.29 / 11.58 |
| b11-w1-100 | 1e-8 | ours (neon) | 4.34e-10 | 1.52e-09 | 5.76e-10 | 1.85e-9 | 2.17 / 9.55 |
| b11-w1-100 | 1e-8 | FMM3D default | 2.81e-10 | 5.16e-10 | 2.40e-10 | 4.78e-10 | 0.45 / 0.78 |
| b11-w1-100 | 1e-8 | FMM3D fastker | 2.81e-10 | 5.15e-10 | 2.40e-10 | 4.77e-10 | 0.45 / 0.77 |
| b11-w1-30 | 1e-3 | ours (neon) | 1.83e-05 | 1.34e-04 | 1.72e-5 | 1.13e-4 | 0.23 / 1.32 |
| b11-w1-30 | 1e-3 | FMM3D default | 1.13e-04 | 2.21e-04 | 1.12e-4 | 2.17e-4 | 0.63 / 1.38 |
| b11-w1-30 | 1e-3 | FMM3D fastker | 1.12e-04 | 2.21e-04 | 1.11e-4 | 2.16e-4 | 0.63 / 1.38 |
| b11-w1-30 | 1e-6 | ours (neon) | 2.48e-08 | 1.21e-07 | 2.59e-8 | 1.27e-7 | 0.38 / 2.03 |
| b11-w1-30 | 1e-6 | FMM3D default | 1.43e-08 | 1.94e-08 | 1.41e-8 | 1.99e-8 | 0.04 / 0.12 |
| b11-w1-30 | 1e-6 | FMM3D fastker | 1.31e-15 | 2.43e-15 | 8.51e-15 | 1.28e-14 | 0.00 / 0.00 |
| b11-w1-30 | 1e-8 | ours (neon) | 9.37e-12 | 1.37e-11 | 9.28e-12 | 1.38e-11 | 0.00 / 0.01 |
| b11-w1-30 | 1e-8 | FMM3D default | 9.56e-12 | 1.42e-11 | 9.48e-12 | 1.43e-11 | 0.00 / 0.00 |
| b11-w1-30 | 1e-8 | FMM3D fastker | 1.31e-15 | 2.43e-15 | 8.51e-15 | 1.28e-14 | 0.00 / 0.00 |
| b11-w2-10 | 1e-3 | ours (neon) | 6.19e-06 | 8.30e-05 | 6.15e-6 | 8.35e-5 | 0.04 / 0.97 |
| b11-w2-10 | 1e-3 | FMM3D default | 1.97e-05 | 1.51e-04 | 2.00e-5 | 1.52e-4 | 0.14 / 0.81 |
| b11-w2-10 | 1e-3 | FMM3D fastker | 4.55e-16 | 3.20e-15 | 9.60e-16 | 1.18e-15 | 0.00 / 0.00 |
| b11-w2-10 | 1e-6 | ours (neon) | 7.30e-09 | 8.76e-08 | 7.43e-9 | 9.07e-8 | 0.08 / 1.69 |
| b11-w2-10 | 1e-6 | FMM3D default | 2.74e-09 | 6.34e-09 | 2.71e-9 | 6.55e-9 | 0.01 / 0.05 |
| b11-w2-10 | 1e-6 | FMM3D fastker | 4.55e-16 | 3.20e-15 | 9.60e-16 | 1.18e-15 | 0.00 / 0.00 |
| b11-w2-10 | 1e-8 | ours (neon) | 1.14e-15 | 4.58e-15 | 1.45e-15 | 5.65e-15 | 0.00 / 0.00 |
| b11-w2-10 | 1e-8 | FMM3D default | 9.67e-16 | 3.33e-15 | 0.00e0 | 0.00e0 | 0.00 / 0.00 |
| b11-w2-10 | 1e-8 | FMM3D fastker | 4.55e-16 | 3.20e-15 | 9.60e-16 | 1.18e-15 | 0.00 / 0.00 |
| b11-w2-100 | 1e-3 | ours (neon) | 4.19e-05 | 2.68e-04 | 3.77e-5 | 2.54e-4 | 1.55 / 5.77 |
| b11-w2-100 | 1e-3 | FMM3D default | 1.35e-03 | 3.59e-03 | 1.25e-3 | 3.36e-3 | 15.92 / 33.92 |
| b11-w2-100 | 1e-3 | FMM3D fastker | 1.35e-03 | 3.46e-03 | 1.25e-3 | 3.23e-3 | 15.92 / 34.03 |
| b11-w2-100 | 1e-6 | ours (neon) | 8.11e-08 | 6.83e-07 | 7.43e-8 | 6.63e-7 | 2.92 / 36.48 |
| b11-w2-100 | 1e-6 | FMM3D default | 2.64e-07 | 1.11e-06 | 2.68e-7 | 1.08e-6 | 11.10 / 40.49 |
| b11-w2-100 | 1e-6 | FMM3D fastker | 2.62e-07 | 1.10e-06 | 2.66e-7 | 1.08e-6 | 11.10 / 40.49 |
| b11-w2-100 | 1e-8 | ours (neon) | 1.49e-10 | 1.07e-09 | 1.44e-10 | 9.84e-10 | 1.33 / 8.87 |
| b11-w2-100 | 1e-8 | FMM3D default | 9.57e-11 | 4.24e-10 | 1.12e-10 | 4.76e-10 | 0.49 / 2.12 |
| b11-w2-100 | 1e-8 | FMM3D fastker | 9.55e-11 | 4.23e-10 | 1.11e-10 | 4.75e-10 | 0.49 / 2.12 |
| b11-w2-30 | 1e-3 | ours (neon) | 1.89e-05 | 2.10e-04 | 2.19e-5 | 2.43e-4 | 0.31 / 4.38 |
| b11-w2-30 | 1e-3 | FMM3D default | 6.72e-05 | 3.90e-04 | 7.31e-5 | 4.02e-4 | 1.03 / 2.48 |
| b11-w2-30 | 1e-3 | FMM3D fastker | 6.11e-05 | 1.62e-04 | 6.76e-5 | 1.79e-4 | 1.03 / 2.48 |
| b11-w2-30 | 1e-6 | ours (neon) | 1.72e-08 | 1.49e-07 | 1.80e-8 | 1.90e-7 | 0.46 / 7.14 |
| b11-w2-30 | 1e-6 | FMM3D default | 1.26e-08 | 2.70e-08 | 1.26e-8 | 2.98e-8 | 0.06 / 0.70 |
| b11-w2-30 | 1e-6 | FMM3D fastker | 7.97e-09 | 1.52e-08 | 7.87e-9 | 1.54e-8 | 0.04 / 0.12 |
| b11-w2-30 | 1e-8 | ours (neon) | 8.62e-12 | 1.62e-11 | 8.52e-12 | 1.62e-11 | 0.00 / 0.00 |
| b11-w2-30 | 1e-8 | FMM3D default | 8.70e-12 | 1.70e-11 | 8.63e-12 | 1.71e-11 | 0.00 / 0.01 |
| b11-w2-30 | 1e-8 | FMM3D fastker | 8.62e-12 | 1.67e-11 | 8.52e-12 | 1.68e-11 | 0.00 / 0.01 |
| b11-w3-10 | 1e-3 | ours (neon) | 8.02e-06 | 4.31e-05 | 8.55e-6 | 4.45e-5 | 0.10 / 0.48 |
| b11-w3-10 | 1e-3 | FMM3D default | 1.87e-05 | 3.01e-05 | 1.86e-5 | 3.02e-5 | 0.05 / 0.13 |
| b11-w3-10 | 1e-3 | FMM3D fastker | 1.87e-05 | 3.01e-05 | 1.86e-5 | 3.02e-5 | 0.05 / 0.13 |
| b11-w3-10 | 1e-6 | ours (neon) | 1.39e-08 | 6.40e-08 | 1.45e-8 | 8.10e-8 | 0.11 / 1.64 |
| b11-w3-10 | 1e-6 | FMM3D default | 1.23e-08 | 1.69e-08 | 1.24e-8 | 1.69e-8 | 0.03 / 0.10 |
| b11-w3-10 | 1e-6 | FMM3D fastker | 1.03e-15 | 8.62e-15 | 2.37e-15 | 2.28e-15 | 0.00 / 0.00 |
| b11-w3-10 | 1e-8 | ours (neon) | 1.02e-11 | 8.69e-12 | 9.98e-12 | 8.52e-12 | 0.00 / 0.00 |
| b11-w3-10 | 1e-8 | FMM3D default | 1.90e-11 | 2.07e-11 | 1.88e-11 | 2.07e-11 | 0.00 / 0.02 |
| b11-w3-10 | 1e-8 | FMM3D fastker | 1.03e-15 | 8.62e-15 | 2.37e-15 | 2.28e-15 | 0.00 / 0.00 |
| b11-w3-30 | 1e-3 | ours (neon) | 2.51e-05 | 1.03e-04 | 1.84e-5 | 5.20e-5 | 0.50 / 0.86 |
| b11-w3-30 | 1e-3 | FMM3D default | 1.92e-04 | 2.72e-04 | 1.94e-4 | 1.57e-4 | 1.46 / 0.86 |
| b11-w3-30 | 1e-3 | FMM3D fastker | 1.90e-04 | 2.70e-04 | 1.92e-4 | 1.56e-4 | 1.45 / 0.86 |
| b11-w3-30 | 1e-6 | ours (neon) | 2.96e-08 | 1.77e-07 | 3.24e-8 | 1.07e-7 | 0.95 / 3.58 |
| b11-w3-30 | 1e-6 | FMM3D default | 3.03e-08 | 4.50e-08 | 3.06e-8 | 2.58e-8 | 0.18 / 0.24 |
| b11-w3-30 | 1e-6 | FMM3D fastker | 3.10e-08 | 3.97e-08 | 3.14e-8 | 2.27e-8 | 0.18 / 0.23 |
| b11-w3-30 | 1e-8 | ours (neon) | 2.38e-11 | 2.92e-11 | 2.44e-11 | 1.68e-11 | 0.01 / 0.01 |
| b11-w3-30 | 1e-8 | FMM3D default | 2.38e-11 | 3.04e-11 | 2.44e-11 | 1.74e-11 | 0.01 / 0.01 |
| b11-w3-30 | 1e-8 | FMM3D fastker | 2.38e-11 | 3.04e-11 | 2.44e-11 | 1.74e-11 | 0.01 / 0.01 |

</details>

**NEON on the M6** (the user, 2026-12-18: the cut rows' NEON evidence, ours only, no FMM3D; `ch9-1d-runs.sh m6` and
`m6-t1`, `helmholtz_boxes --study single` at one rank × 6 threads, untimed): §9.1's samples and the box measure over the
direct sum at the samples, two targets per box of the deepest level and every point of the worst and face boxes (its
"all" is over those targets, not every point, and its worst box is over the same reference: a different measure from
the crosscheck's, named). `m21-1000` not run (12.8 million points, 17–32 GB on Kathleen, beyond the M6's 24 GB), `m16-700`
and `m21-750` at 10⁻³ and 10⁻⁶ only (their 10⁻⁸ 17.8 and 19.2 GB on Kathleen); `m26-yk-*` are CH9.1d2's; `m6-t1` adds tier
1's 14 rows new in this task (decision 8). Beside Kathleen's
crosscheck (ours). The M6 within ε at the samples on every case (at most 0.44 ε, `m26-re-100` at 10⁻⁶); over its reference's
targets, weighted to the worst boxes by `--refine`, up to 1.2 ε (`m16-350` at 10⁻⁶ ∇φ, `m22-500` at 10⁻⁸ φ 1.01 ε), where
Kathleen's every-target ℓ2 of the same cases is 0.26 and 0.22 ε: the targets' weighting, not an error above ε over the
points; the worst box at most 40.2 ε (`m22-500` at 10⁻⁶; Kathleen 37.9 ε), each case's within 0.34–3.4× Kathleen's.
`m21-750` did not finish on the M6: both ε stopped at the launch's 2 h (`TIMEOUT`) in the reference direct sum (7.2
million sources); Kathleen's crosscheck stands for it:
| row | ε | here: §9.1 φ, ∇φ | here: the reference's targets φ, ∇φ | here: worst box / ε φ, ∇φ | there: samples φ, ∇φ | there: every target φ, ∇φ | there: worst box / ε φ, ∇φ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| clus-1 | 1e-3 | 4.66e-05, 6.80e-05 | 4.67e-05, 3.78e-05 | 0.75, 0.55 | 4.48e-05, 6.11e-05 | 4.50e-5, 3.39e-5 | 0.75, 0.51 |
| clus-1 | 1e-6 | 7.80e-08, 2.35e-07 | 7.49e-08, 1.09e-07 | 1.71, 3.94 | 7.20e-08, 2.09e-07 | 7.21e-8, 9.75e-8 | 1.76, 3.02 |
| clus-1 | 1e-8 | 2.45e-12, 1.74e-11 | 1.28e-12, 5.37e-12 | 0.01, 0.08 | 8.46e-13, 2.24e-12 | 1.02e-12, 5.48e-12 | 0.01, 0.10 |
| clus-100 | 1e-3 | 4.93e-05, 7.06e-05 | 4.95e-05, 3.94e-05 | 0.73, 0.55 | 4.78e-05, 6.39e-05 | 4.81e-5, 3.57e-5 | 0.73, 0.52 |
| clus-100 | 1e-6 | 7.63e-08, 2.37e-07 | 7.51e-08, 1.11e-07 | 1.77, 3.90 | 7.11e-08, 2.11e-07 | 7.24e-8, 1.00e-7 | 1.84, 3.04 |
| clus-100 | 1e-8 | 4.09e-12, 6.53e-12 | 4.17e-12, 5.11e-12 | 0.00, 0.08 | 3.83e-12, 3.02e-12 | 3.84e-12, 5.43e-12 | 0.00, 0.10 |
| cube-1 | 1e-3 | 4.07e-05, 8.96e-05 | 4.06e-05, 3.28e-05 | 0.51, 0.35 | 3.57e-05, 5.06e-05 | 3.62e-5, 1.99e-5 | 0.47, 0.24 |
| cube-1 | 1e-6 | 6.29e-08, 2.46e-07 | 6.94e-08, 9.54e-08 | 1.86, 3.64 | 5.47e-08, 1.34e-07 | 6.18e-8, 5.91e-8 | 1.69, 1.58 |
| cube-1 | 1e-8 | 1.49e-12, 3.74e-12 | 1.47e-12, 1.58e-12 | 0.00, 0.01 | 1.49e-12, 3.74e-12 | 1.47e-12, 1.59e-12 | 0.00, 0.01 |
| cube-100 | 1e-3 | 7.87e-05, 1.17e-04 | 9.14e-05, 1.03e-04 | 3.01, 2.89 | 7.70e-05, 1.10e-04 | 9.01e-5, 1.00e-4 | 2.97, 2.96 |
| cube-100 | 1e-6 | 9.64e-08, 3.01e-07 | 1.03e-07, 2.25e-07 | 4.42, 8.39 | 3.29e-08, 5.62e-08 | 3.67e-8, 5.23e-8 | 1.33, 2.47 |
| cube-100 | 1e-8 | 1.91e-10, 2.95e-10 | 2.34e-10, 3.47e-10 | 1.30, 1.57 | 1.91e-10, 2.95e-10 | 2.34e-10, 3.47e-10 | 1.30, 1.57 |
| m16-350 | 1e-3 | 1.02e-04, 2.09e-04 | 2.60e-04, 5.43e-04 | 4.37, 6.38 | 1.02e-04, 2.04e-04 | 8.03e-5, 1.89e-4 | 4.37, 6.38 |
| m16-350 | 1e-6 | 8.05e-08, 3.96e-07 | 3.11e-07, 1.20e-06 | 8.52, 18.72 | 7.49e-08, 3.02e-07 | 7.39e-8, 2.64e-7 | 8.52, 17.02 |
| m16-350 | 1e-8 | 6.54e-10, 2.36e-09 | 2.06e-09, 8.36e-09 | 7.09, 21.28 | 6.54e-10, 2.36e-09 | 4.99e-10, 1.81e-9 | 7.09, 21.28 |
| m16-700 | 1e-3 | 7.59e-05, 2.03e-04 | 2.86e-04, 6.37e-04 | 5.55, 11.37 | 7.54e-05, 1.95e-04 | 9.15e-5, 2.19e-4 | 5.55, 11.36 |
| m16-700 | 1e-6 | 6.60e-08, 3.53e-07 | 1.93e-07, 1.07e-06 | 2.85, 19.83 | 6.35e-08, 2.99e-07 | 6.03e-8, 2.64e-7 | 3.59, 21.63 |
| m18-250 | 1e-3 | 7.80e-05, 9.50e-05 | 2.17e-04, 2.01e-04 | 5.69, 4.38 | 7.72e-05, 8.98e-05 | 8.86e-5, 9.25e-5 | 5.69, 4.38 |
| m18-250 | 1e-6 | 8.56e-08, 1.84e-07 | 1.65e-07, 4.09e-07 | 4.76, 8.31 | 8.53e-08, 1.69e-07 | 6.45e-8, 1.61e-7 | 4.82, 8.10 |
| m18-250 | 1e-8 | 3.59e-10, 2.81e-10 | 1.68e-09, 1.65e-09 | 6.76, 5.39 | 3.57e-10, 2.80e-10 | 4.53e-10, 3.62e-10 | 6.70, 5.42 |
| m18-30 | 1e-3 | 5.50e-05, 7.37e-05 | 1.23e-04, 1.45e-04 | 2.66, 2.27 | 5.29e-05, 4.91e-05 | 5.24e-5, 5.03e-5 | 2.60, 2.20 |
| m18-30 | 1e-6 | 8.39e-08, 1.97e-07 | 1.70e-07, 4.66e-07 | 4.97, 12.76 | 8.18e-08, 1.63e-07 | 9.11e-8, 1.76e-7 | 4.73, 8.59 |
| m18-30 | 1e-8 | 1.49e-10, 1.20e-10 | 5.18e-10, 6.77e-10 | 1.08, 1.47 | 1.49e-10, 1.20e-10 | 1.85e-10, 1.80e-10 | 1.08, 1.47 |
| m18-40 | 1e-3 | 5.15e-05, 7.30e-05 | 7.46e-05, 8.49e-05 | 1.90, 1.62 | 5.01e-05, 6.19e-05 | 5.20e-5, 5.76e-5 | 1.90, 1.62 |
| m18-40 | 1e-6 | 1.17e-07, 2.56e-07 | 1.33e-07, 2.95e-07 | 5.57, 10.93 | 1.15e-07, 2.12e-07 | 9.44e-8, 1.75e-7 | 5.57, 10.93 |
| m18-40 | 1e-8 | 1.68e-10, 1.30e-10 | 7.05e-10, 6.43e-10 | 1.54, 1.10 | 1.67e-10, 1.30e-10 | 1.83e-10, 1.32e-10 | 1.52, 1.10 |
| m22-100 | 1e-3 | 2.39e-04, 2.06e-04 | 2.47e-04, 1.90e-04 | 10.31, 4.31 | 2.38e-04, 2.05e-04 | 2.46e-4, 1.88e-4 | 10.27, 4.29 |
| m22-100 | 1e-6 | 2.11e-07, 3.61e-07 | 2.41e-07, 3.86e-07 | 7.26, 8.77 | 1.83e-07, 3.16e-07 | 2.15e-7, 3.39e-7 | 7.26, 8.74 |
| m22-100 | 1e-8 | 1.93e-09, 1.98e-09 | 1.64e-09, 2.30e-09 | 9.39, 14.15 | 1.93e-09, 1.98e-09 | 1.64e-9, 2.30e-9 | 9.38, 14.15 |
| m22-500 | 1e-3 | 3.37e-04, 2.16e-04 | 8.40e-04, 4.90e-04 | 24.53, 7.89 | 3.30e-04, 1.89e-04 | 3.93e-4, 2.29e-4 | 24.52, 7.46 |
| m22-500 | 1e-6 | 3.23e-07, 4.03e-07 | 9.43e-07, 7.52e-07 | 40.18, 29.13 | 2.06e-07, 1.48e-07 | 3.19e-7, 2.22e-7 | 37.88, 26.44 |
| m22-500 | 1e-8 | 1.61e-09, 8.19e-10 | 1.01e-08, 6.72e-09 | 32.96, 17.10 | 1.61e-09, 8.20e-10 | 2.15e-9, 1.25e-9 | 31.78, 16.44 |
| m26-re-100 | 1e-3 | 8.82e-05, 1.90e-04 | 8.71e-05, 1.72e-04 | 0.86, 1.57 | 8.54e-05, 1.58e-04 | 8.46e-5, 1.49e-4 | 1.30, 2.81 |
| m26-re-100 | 1e-6 | 1.35e-07, 4.39e-07 | 1.38e-07, 5.16e-07 | 2.88, 14.76 | 1.29e-07, 4.13e-07 | 1.32e-7, 4.79e-7 | 3.07, 15.98 |
| m26-re-100 | 1e-8 | 2.29e-10, 3.95e-10 | 2.43e-10, 3.85e-10 | 0.36, 0.72 | 2.29e-10, 3.95e-10 | 2.34e-10, 3.70e-10 | 0.40, 1.24 |
| m26-re-30 | 1e-3 | 1.23e-05, 7.00e-05 | 1.39e-05, 7.76e-05 | 0.25, 1.02 | 1.23e-05, 6.92e-05 | 1.33e-5, 7.04e-5 | 0.29, 1.00 |
| m26-re-30 | 1e-6 | 6.51e-08, 1.38e-07 | 6.56e-08, 1.46e-07 | 0.45, 3.81 | 2.60e-08, 1.29e-07 | 2.56e-8, 1.32e-7 | 0.46, 4.12 |
| m26-re-30 | 1e-8 | 3.89e-11, 4.26e-11 | 3.86e-11, 4.32e-11 | 0.01, 0.01 | 3.89e-11, 4.26e-11 | 3.81e-11, 4.21e-11 | 0.01, 0.01 |
| plum-1 | 1e-3 | 6.32e-05, 8.32e-05 | 6.29e-05, 5.21e-05 | 0.82, 0.98 | 6.18e-05, 7.52e-05 | 6.13e-5, 4.60e-5 | 0.79, 0.98 |
| plum-1 | 1e-6 | 1.16e-07, 2.73e-07 | 1.07e-07, 1.41e-07 | 3.10, 5.72 | 1.13e-07, 2.19e-07 | 1.05e-7, 1.24e-7 | 3.10, 5.74 |
| plum-1 | 1e-8 | 2.11e-12, 9.60e-12 | 1.96e-12, 3.95e-12 | 0.01, 0.03 | 1.78e-12, 6.24e-12 | 1.85e-12, 3.16e-12 | 0.01, 0.02 |
| plum-100 | 1e-3 | 8.62e-05, 1.10e-04 | 8.60e-05, 7.01e-05 | 1.37, 1.00 | 8.57e-05, 1.04e-04 | 8.52e-5, 6.53e-5 | 1.37, 1.00 |
| plum-100 | 1e-6 | 1.53e-07, 3.06e-07 | 1.51e-07, 1.67e-07 | 3.89, 5.97 | 1.51e-07, 2.60e-07 | 1.50e-7, 1.52e-7 | 3.96, 5.99 |
| plum-100 | 1e-8 | 9.37e-11, 4.85e-11 | 8.32e-11, 2.60e-11 | 0.13, 0.06 | 9.33e-11, 4.81e-11 | 8.29e-11, 2.57e-11 | 0.13, 0.06 |
| sphere-1 | 1e-3 | 2.13e-05, 5.62e-07 | 2.18e-05, 3.14e-07 | 0.31, 0.00 | 2.05e-05, 4.23e-07 | 2.05e-5, 2.26e-7 | 0.31, 0.00 |
| sphere-1 | 1e-6 | 4.00e-08, 1.75e-09 | 4.21e-08, 7.94e-10 | 1.47, 0.03 | 3.71e-08, 1.11e-09 | 4.07e-8, 6.18e-10 | 1.47, 0.02 |
| sphere-1 | 1e-8 | 9.44e-13, 2.25e-12 | 1.12e-12, 4.60e-12 | 0.02, 0.10 | 8.71e-13, 2.25e-12 | 1.27e-12, 6.75e-12 | 0.02, 0.14 |
| sphere-100 | 1e-3 | 3.31e-05, 1.16e-06 | 3.71e-05, 6.24e-07 | 1.13, 0.02 | 3.30e-05, 1.12e-06 | 3.68e-5, 5.93e-7 | 1.13, 0.02 |
| sphere-100 | 1e-6 | 6.03e-08, 3.61e-09 | 6.44e-08, 2.14e-09 | 2.49, 0.09 | 5.41e-08, 3.02e-09 | 5.82e-8, 1.89e-9 | 2.49, 0.09 |
| sphere-100 | 1e-8 | 1.30e-10, 4.22e-12 | 1.36e-10, 5.27e-12 | 0.60, 0.10 | 1.30e-10, 4.22e-12 | 1.36e-10, 7.23e-12 | 0.60, 0.14 |
| w1-250 | 1e-3 | 9.69e-05, 1.32e-04 | 2.01e-04, 2.74e-04 | 5.33, 6.58 | 9.36e-05, 1.16e-04 | 9.18e-5, 1.15e-4 | 5.30, 6.46 |
| w1-250 | 1e-6 | 5.49e-08, 1.45e-07 | 1.23e-07, 3.40e-07 | 4.15, 12.95 | 4.68e-08, 8.78e-08 | 4.97e-8, 9.65e-8 | 4.30, 6.76 |
| w1-250 | 1e-8 | 3.81e-10, 4.45e-10 | 2.17e-09, 3.39e-09 | 5.58, 8.45 | 3.81e-10, 4.46e-10 | 5.01e-10, 6.49e-10 | 5.60, 8.45 |
| w1-30 | 1e-3 | 2.59e-05, 6.91e-05 | 2.86e-05, 7.39e-05 | 0.50, 0.99 | 1.30e-05, 2.26e-05 | 1.51e-5, 2.78e-5 | 0.28, 0.46 |
| w1-30 | 1e-6 | 5.80e-08, 1.80e-07 | 7.55e-08, 3.01e-07 | 1.63, 12.93 | 4.99e-08, 1.07e-07 | 5.76e-8, 1.58e-7 | 1.18, 5.48 |
| w1-30 | 1e-8 | 5.59e-12, 6.48e-12 | 5.68e-12, 9.38e-12 | 0.01, 0.04 | 8.83e-13, 2.13e-12 | 8.30e-13, 1.65e-12 | 0.00, 0.00 |
| w2-250 | 1e-3 | 6.88e-05, 8.66e-05 | 1.36e-04, 1.68e-04 | 6.78, 4.97 | 6.61e-05, 7.45e-05 | 7.24e-5, 8.45e-5 | 4.33, 2.42 |
| w2-250 | 1e-6 | 6.06e-08, 1.60e-07 | 1.25e-07, 3.78e-07 | 8.77, 18.60 | 5.85e-08, 1.18e-07 | 6.91e-8, 1.79e-7 | 5.57, 14.58 |
| w2-250 | 1e-8 | 2.54e-10, 1.49e-10 | 9.06e-10, 1.11e-09 | 4.67, 6.02 | 2.53e-10, 1.48e-10 | 3.22e-10, 2.58e-10 | 2.95, 3.03 |
| w2-30 | 1e-3 | 3.80e-05, 7.29e-05 | 3.54e-05, 7.57e-05 | 0.51, 1.56 | 3.52e-05, 6.74e-05 | 3.23e-5, 6.85e-5 | 0.50, 1.56 |
| w2-30 | 1e-6 | 5.99e-08, 1.45e-07 | 7.11e-08, 2.16e-07 | 1.69, 9.18 | 5.73e-08, 1.37e-07 | 6.71e-8, 2.06e-7 | 1.70, 9.18 |
| w2-30 | 1e-8 | 2.50e-12, 1.95e-12 | 2.62e-12, 3.03e-12 | 0.00, 0.02 | 2.39e-12, 1.90e-12 | 2.51e-12, 2.95e-12 | 0.00, 0.02 |
| w3-30 | 1e-3 | 4.60e-05, 1.31e-04 | 4.25e-05, 4.40e-05 | 0.51, 0.51 | 4.07e-05, 8.96e-05 | 3.73e-5, 2.91e-5 | 0.48, 0.48 |
| w3-30 | 1e-6 | 9.60e-08, 3.33e-07 | 7.50e-08, 1.14e-07 | 2.69, 3.46 | 9.34e-08, 2.77e-07 | 7.03e-8, 8.34e-8 | 2.60, 2.55 |
| w3-30 | 1e-8 | 5.04e-12, 6.99e-12 | 4.85e-12, 2.01e-12 | 0.01, 0.01 | 5.04e-12, 6.99e-12 | 4.85e-12, 2.01e-12 | 0.01, 0.01 |
| w3u-500 | 1e-3 | 1.46e-04, 2.07e-04 | 1.58e-04, 2.18e-04 | 6.90, 8.00 | 1.44e-04, 2.00e-04 | 1.50e-4, 1.70e-4 | 6.96, 8.43 |
| w3u-500 | 1e-6 | 7.34e-08, 1.00e-07 | 6.12e-08, 8.64e-08 | 3.67, 5.29 | 7.24e-08, 9.94e-08 | 5.96e-8, 7.17e-8 | 8.16, 6.33 |
| w3u-500 | 1e-8 | 5.80e-10, 1.00e-09 | 6.40e-10, 1.01e-09 | 3.45, 5.24 | 5.80e-10, 1.00e-09 | 6.67e-10, 8.68e-10 | 15.27, 12.94 |

Here's reference (`helmholtz_boxes`' "all"): every point; samples + 2 per box of level 5, refined; samples + 2 per box of level 6, refined; samples + 2 per box of level 7, refined.

**B16** (`ch9-1c-tables.py b16 <merged>`: CH4.4b's mapping under the default, `helmholtz_boxes --m2l defaults --pruning
default --study levels,m2l --refine 8 --refine-faces --worst 8`, W1 and W2 at kD = 500, T3, one rank × every core): per
row and ε the defaults' worst box over the reference's targets (§9.1's samples, two per box of the deepest level, the
refined worst and face boxes) and the level with the largest part of the error (its share of Σ|e|² over those targets: the
run less the run with that level raised and on RCR). Within §9.1's 100 ε on both machines (at most 21.4 ε, W2 at 10⁻⁶ ∇φ);
the parts lie on the diagonal form's coarse levels but at 10⁻⁶ on W2, where its deepest level's waves hold half of ∇φ's
error; the study's M2L alternatives (each level on RCR in place of the default's form) move the worst box by at most 5 %
(0.959–1.054× the default's).

#### Kathleen

| row | ε | worst box / ε φ, ∇φ | level with the largest share of φ (share, M2L) | of ∇φ (share, M2L) |
| --- | --- | --- | --- | --- |
| b16-w1-500 | 1e-3 | 13.42, 12.47 | 2 (0.301, diagonal 34/34) | 2 (0.223, diagonal 34/34) |
| b16-w1-500 | 1e-6 | 6.32, 9.32 | 2 (0.399, diagonal 34/34) | 6 (0.524, diagonal 34/34) |
| b16-w1-500 | 1e-8 | 10.67, 14.34 | 2 (0.559, diagonal 34/34) | 2 (0.450, diagonal 34/34) |
| b16-w2-500 | 1e-3 | 13.72, 12.44 | 4 (0.201, diagonal 34/34) | 4 (0.142, diagonal 34/34) |
| b16-w2-500 | 1e-6 | 8.43, 21.42 | 3 (0.208, diagonal 34/34) | 8 (0.469, waves) |
| b16-w2-500 | 1e-8 | 8.76, 8.70 | 2 (0.539, diagonal 34/34) | 2 (0.382, diagonal 34/34) |

#### locust

| row | ε | worst box / ε φ, ∇φ | level with the largest share of φ (share, M2L) | of ∇φ (share, M2L) |
| --- | --- | --- | --- | --- |
| b16-w1-500 | 1e-3 | 13.33, 12.55 | 2 (0.247, diagonal 34/34) | 2 (0.154, diagonal 34/34) |
| b16-w1-500 | 1e-6 | 6.32, 11.78 | 2 (0.303, diagonal 34/34) | 7 (0.453, diagonal 21/34) |
| b16-w1-500 | 1e-8 | 10.31, 14.83 | 2 (0.560, diagonal 34/34) | 2 (0.451, diagonal 34/34) |
| b16-w2-500 | 1e-3 | 13.71, 12.44 | 4 (0.198, diagonal 34/34) | 8 (0.149, RCR) |
| b16-w2-500 | 1e-6 | 8.43, 21.12 | 6 (0.201, diagonal 34/34) | 8 (0.521, waves) |
| b16-w2-500 | 1e-8 | 8.35, 8.76 | 2 (0.544, diagonal 34/34) | 2 (0.387, diagonal 34/34) |

## 4. The far field per level (G9; proposal §9.2's H6 row)

`ch9-1c-tables.py levels <merged> --machine K|L --grid-dir <Kathleen's grid>`: per `levels` row and ε (10⁻⁷, 10⁻⁸), ours'
best launch of the problem's `node` row (its table "Levels") beside each FMM3D build's timed log (CH6.2d's per-level
lines) at that build's closest eps, then the far field summed over the levels: ours M2L + P2L + M2P against FMM3D's M2L,
lists 3 and 4 and the setup it builds in every call (CH6.2d's reading). Ours is below FMM3D's on every level of W1 at
kD = 100 and 500; on W3 at kD = 100 ours' RCR levels 4–5 exceed FMM3D's plane waves there, its diagonal levels 2–3 are far
below FMM3D's setup.

#### Kathleen

The far field summed over the levels: ours M2L + P2L + M2P against FMM3D's M2L + list 3 + list 4 + setup (CH6.2d's reading), seconds:

| row | ε | build | eps | ours' split | ours s | FMM3D s | ours ÷ FMM3D |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| lv-w1-100 | 1e-7 | default | 3e-7 | 4x10 | 0.0511 | 0.5907 | 0.09 |
| lv-w1-100 | 1e-7 | fastker | 3e-7 | 4x10 | 0.0511 | 0.2283 | 0.22 |
| lv-w1-100 | 1e-8 | default | 3e-7 | 1x40 | 0.0761 | 0.5907 | 0.13 |
| lv-w1-100 | 1e-8 | fastker | 3e-7 | 1x40 | 0.0761 | 0.2283 | 0.33 |
| lv-w1-500 | 1e-7 | default | 1e-5 | 4x10 | 0.8800 | 31.7377 | 0.03 |
| lv-w1-500 | 1e-7 | fastker | 1e-5 | 4x10 | 0.8800 | 21.9704 | 0.04 |
| lv-w1-500 | 1e-8 | default | 3e-9 | 4x10 | 1.4960 | 42.2557 | 0.04 |
| lv-w1-500 | 1e-8 | fastker | 3e-9 | 4x10 | 1.4960 | 30.6956 | 0.05 |
| lv-w3-100 | 1e-7 | default | 3e-7 | 4x10 | 3.9072 | 6.1607 | 0.63 |
| lv-w3-100 | 1e-7 | fastker | 3e-7 | 4x10 | 3.9072 | 5.9963 | 0.65 |
| lv-w3-100 | 1e-8 | default | 3e-7 | 4x10 | 4.2870 | 6.1607 | 0.70 |
| lv-w3-100 | 1e-8 | fastker | 3e-7 | 4x10 | 4.2870 | 5.9963 | 0.71 |

<details><summary>Per level at 10⁻⁸, FMM3D's `fastker`</summary>

#### lv-w1-100, ε = 1e-8: FMM3D fastker (timed: fastker-timed) at eps = 3e-7

FMM3D's call 0.598 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0256 | 0.0060 | -0.0196 |
| M2M | 0.0789 | 0.0110 | -0.0679 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.2319 | 0.0761 | -0.1558 |
| L2L | 0.1005 | 0.0094 | -0.0911 |
| L2P | 0.0352 | 0.0134 | -0.0218 |
| P2P | 0.1147 | 0.0487 | -0.0660 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0194 | 0.0194 |
| FMM3D's tree and lists (the call less its steps); our build | 0.011401 | 0.147 | 0.136 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 100.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 100.00 | 116 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 50.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 50.00 | 68 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 25.00 | 39 | diagonal 32/34 | 0.0181 | 0.0000 | 0.0000 | 2 | 25.00 | 43 | pw | 0.0768 | 0.0000 | 0.0002 | 0.0421 | -0.1010 |
| 3 | 12.50 | 32 | waves | 0.0580 | 0.0000 | 0.0000 | 3 | 12.50 | 34 | pw | 0.0738 | 0.0082 | 0.0078 | 0.0194 | -0.0512 |
| 4 | 6.25 | 32 | – | 0.0000 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.136 s); no level (ours at or below FMM3D on each).

#### lv-w1-500, ε = 1e-8: FMM3D fastker (timed: fastker-timed) at eps = 3e-9

FMM3D's call 50.608 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.6184 | 0.1112 | -0.5072 |
| M2M | 5.6514 | 0.3815 | -5.2699 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 30.7279 | 1.4960 | -29.2319 |
| L2L | 8.6497 | 0.3075 | -8.3422 |
| L2P | 1.1577 | 0.2343 | -0.9234 |
| P2P | 3.5092 | 1.4213 | -2.0879 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.1182 | 0.1182 |
| FMM3D's tree and lists (the call less its steps); our build | 0.294 | 1.683 | 1.389 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 500.01 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 500.00 | 492 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 250.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 250.00 | 265 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 125.00 | 135 | diagonal 34/34 | 0.2556 | 0.0000 | 0.0000 | 2 | 125.00 | 148 | ps | 12.9236 | 0.0000 | 0.0000 | 0.0000 | -12.6681 |
| 3 | 62.50 | 76 | diagonal 34/34 | 0.1773 | 0.0000 | 0.0000 | 3 | 62.50 | 87 | ps | 11.9145 | 0.0049 | 0.0001 | 0.0000 | -11.7422 |
| 4 | 31.25 | 45 | diagonal 32/34 | 0.2198 | 0.0001 | 0.0000 | 4 | 31.25 | 56 | pw | 1.8773 | 0.0000 | 0.0326 | 0.5280 | -2.2181 |
| 5 | 15.63 | 32 | diagonal 27/34 | 0.8431 | 0.0001 | 0.0000 | 5 | 15.62 | 45 | pw | 1.9971 | 0.7846 | 0.3907 | 0.2420 | -2.5713 |
| 6 | 7.81 | 32 | – | 0.0000 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+1.389 s); no level (ours at or below FMM3D on each).

#### lv-w3-100, ε = 1e-8: FMM3D fastker (timed: fastker-timed) at eps = 3e-7

FMM3D's call 25.744 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.6768 | 0.2066 | -0.4702 |
| M2M | 0.7718 | 0.2018 | -0.5700 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 6.0460 | 4.2870 | -1.7590 |
| L2L | 0.7096 | 0.2094 | -0.5002 |
| L2P | 1.1652 | 0.4663 | -0.6989 |
| P2P | 15.4233 | 1.3648 | -14.0585 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.2271 | 0.2271 |
| FMM3D's tree and lists (the call less its steps); our build | 0.951 | 1.469 | 0.518 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 100.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 100.00 | 116 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 50.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 50.00 | 68 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 25.00 | 39 | diagonal 32/34 | 0.0172 | 0.0000 | 0.0000 | 2 | 25.00 | 43 | pw | 0.0843 | 0.0000 | 0.0004 | 0.5495 | -0.6170 |
| 3 | 12.50 | 32 | waves | 0.1353 | 0.0000 | 0.0000 | 3 | 12.50 | 34 | pw | 0.1086 | 0.0000 | 0.0030 | 0.2702 | -0.2466 |
| 4 | 6.25 | 32 | waves | 0.5994 | 0.0000 | 0.0000 | 4 | 6.25 | 31 | pw | 0.4814 | 0.0000 | 0.0001 | 0.1800 | -0.0621 |
| 5 | 3.13 | 32 | waves | 3.5351 | 0.0000 | 0.0000 | 5 | 3.12 | 30 | pw | 0.8000 | 1.8830 | 1.4903 | 0.1453 | -0.7836 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.518 s); no level (ours at or below FMM3D on each).

</details>

#### locust

The far field summed over the levels: ours M2L + P2L + M2P against FMM3D's M2L + list 3 + list 4 + setup (CH6.2d's reading), seconds:

| row | ε | build | eps | ours' split | ours s | FMM3D s | ours ÷ FMM3D |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| lv-w1-100 | 1e-7 | default | 3e-7 | 4x18 | 0.0486 | 0.2586 | 0.19 |
| lv-w1-100 | 1e-7 | fastker | 3e-7 | 4x18 | 0.0486 | 0.1094 | 0.44 |
| lv-w1-100 | 1e-8 | default | 3e-7 | 1x72 | 0.0258 | 0.2586 | 0.10 |
| lv-w1-100 | 1e-8 | fastker | 3e-7 | 1x72 | 0.0258 | 0.1094 | 0.24 |
| lv-w1-500 | 1e-7 | default | 1e-5 | 4x18 | 0.6757 | 11.6496 | 0.06 |
| lv-w1-500 | 1e-7 | fastker | 1e-5 | 4x18 | 0.6757 | 7.7519 | 0.09 |
| lv-w1-500 | 1e-8 | default | 3e-9 | 4x18 | 0.7558 | 15.2200 | 0.05 |
| lv-w1-500 | 1e-8 | fastker | 3e-9 | 4x18 | 0.7558 | 10.8645 | 0.07 |
| lv-w3-100 | 1e-7 | default | 3e-7 | 4x18 | 0.8093 | 2.6308 | 0.31 |
| lv-w3-100 | 1e-7 | fastker | 3e-7 | 4x18 | 0.8093 | 2.3277 | 0.35 |
| lv-w3-100 | 1e-8 | default | 3e-7 | 4x18 | 0.8678 | 2.6308 | 0.33 |
| lv-w3-100 | 1e-8 | fastker | 3e-7 | 4x18 | 0.8678 | 2.3277 | 0.37 |

<details><summary>Per level at 10⁻⁸, FMM3D's `fastker`</summary>

#### lv-w1-100, ε = 1e-8: FMM3D fastker (timed: fastker-timed) at eps = 3e-7

FMM3D's call 0.619 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.0099 | 0.0014 | -0.0085 |
| M2M | 0.0483 | 0.0018 | -0.0465 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 0.1126 | 0.0258 | -0.0868 |
| L2L | 0.0468 | 0.0016 | -0.0452 |
| L2P | 0.0160 | 0.0032 | -0.0128 |
| P2P | 0.3581 | 0.0479 | -0.3102 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0080 | 0.0080 |
| FMM3D's tree and lists (the call less its steps); our build | 0.026958 | 0.087697 | 0.060739 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 100.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 100.00 | 116 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 50.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 50.00 | 68 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 25.00 | 39 | diagonal 32/34 | 0.0035 | 0.0000 | 0.0000 | 2 | 25.00 | 43 | pw | 0.0451 | 0.0000 | 0.0000 | 0.0228 | -0.0644 |
| 3 | 12.50 | 32 | waves | 0.0089 | 0.0000 | 0.0000 | 3 | 12.50 | 34 | pw | 0.0254 | 0.0024 | 0.0045 | 0.0092 | -0.0326 |
| 4 | 6.25 | 32 | waves | 0.0134 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0134 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.060739 s); level 4 (+0.0134 s).

#### lv-w1-500, ε = 1e-8: FMM3D fastker (timed: fastker-timed) at eps = 3e-9

FMM3D's call 27.335 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.2545 | 0.0252 | -0.2293 |
| M2M | 3.1145 | 0.0615 | -3.0530 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 10.8947 | 0.7558 | -10.1389 |
| L2L | 3.6555 | 0.0621 | -3.5934 |
| L2P | 0.4561 | 0.0593 | -0.3968 |
| P2P | 8.7802 | 0.8194 | -7.9608 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.0487 | 0.0487 |
| FMM3D's tree and lists (the call less its steps); our build | 0.180 | 0.825 | 0.645 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 500.01 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 500.00 | 492 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 250.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 250.00 | 265 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 125.00 | 135 | diagonal 34/34 | 0.1060 | 0.0000 | 0.0000 | 2 | 125.00 | 148 | ps | 3.8827 | 0.0002 | 0.0003 | 0.0000 | -3.7772 |
| 3 | 62.50 | 76 | diagonal 34/34 | 0.0647 | 0.0000 | 0.0000 | 3 | 62.50 | 87 | ps | 4.6216 | 0.0001 | 0.0003 | 0.0000 | -4.5573 |
| 4 | 31.25 | 45 | diagonal 32/34 | 0.0636 | 0.0001 | 0.0000 | 4 | 31.25 | 56 | pw | 0.8304 | 0.0000 | 0.0131 | 0.2070 | -0.9867 |
| 5 | 15.63 | 32 | waves | 0.2006 | 0.0001 | 0.0000 | 5 | 15.62 | 45 | pw | 0.7422 | 0.2949 | 0.1780 | 0.0938 | -1.1082 |
| 6 | 7.81 | 32 | waves | 0.3207 | 0.0000 | 0.0000 | – | – | – | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.3207 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.645 s); level 6 (+0.3207 s).

#### lv-w3-100, ε = 1e-8: FMM3D fastker (timed: fastker-timed) at eps = 3e-7

FMM3D's call 40.090 s (the timed build's, REPEAT 1). Seconds by stage; ours by kind summed over the levels, each kind the slowest rank's, so their sum can pass the evaluation by the ranks' imbalance (the rest then 0):

| stage | FMM3D s | ours s | ours − FMM3D s |
| --- | ---: | ---: | ---: |
| P2M | 0.1937 | 0.0460 | -0.1477 |
| M2M | 0.2762 | 0.0368 | -0.2394 |
| M2L, lists 3 and 4 (ours M2L, P2L, M2P) | 2.3664 | 0.8678 | -1.4986 |
| L2L | 0.2696 | 0.0368 | -0.2328 |
| L2P | 0.4249 | 0.1096 | -0.3153 |
| P2P | 35.9655 | 1.8915 | -34.0740 |
| the rest of the evaluation (ours: exchanges, waits) | 0.0000 | 0.1555 | 0.1555 |
| FMM3D's tree and lists (the call less its steps); our build | 0.594 | 0.990 | 0.396 |

By level (FMM3D's matched by k w; its M2L CH6.2d's reading, setup built in every call):

| our level | k w | p | M2L | M2L s | P2L s | M2P s | FMM3D level | zkre | nterms | mode | M2L s | list 3 s | list 4 s | setup s | ours − FMM3D s |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | 100.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 0 | 100.00 | 116 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 1 | 50.00 | 0 | – | 0.0000 | 0.0000 | 0.0000 | 1 | 50.00 | 68 | – | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| 2 | 25.00 | 39 | diagonal 32/34 | 0.0105 | 0.0000 | 0.0000 | 2 | 25.00 | 43 | pw | 0.0450 | 0.0000 | 0.0000 | 0.2171 | -0.2517 |
| 3 | 12.50 | 32 | waves | 0.0280 | 0.0000 | 0.0000 | 3 | 12.50 | 34 | pw | 0.0541 | 0.0000 | 0.0003 | 0.1053 | -0.1318 |
| 4 | 6.25 | 32 | waves | 0.1208 | 0.0000 | 0.0000 | 4 | 6.25 | 31 | pw | 0.2388 | 0.0000 | 0.0004 | 0.0702 | -0.1886 |
| 5 | 3.13 | 32 | waves | 0.7085 | 0.0000 | 0.0000 | 5 | 3.12 | 30 | pw | 0.2823 | 0.6547 | 0.6027 | 0.0566 | -0.8878 |

Largest excess: stage FMM3D's tree and lists (the call less its steps); our build (+0.396 s); no level (ours at or below FMM3D on each).

</details>

## 5. Memory (CH9.1a2a's Also; B34's two measures)

`ch9-1c-tables.py memory <merged> --machine K|L`: ours' `mem-*` launches (`--node-memory 100`, untimed): the node's
proportional set sizes summed over its ranks at their peak, the peak's growth over the start, and the ranks' VmHWM summed
(shared pages once per rank); FMM3D's launch peak (`maxrss.py`) at the closest match of the problem's `node` row. Two
measures, not a ratio.

#### Kathleen

| row | ε | split | ours Pss peak GB | ours peak growth GB | ours Σ VmHWM GB | FMM3D build, eps | FMM3D peak GB |
| --- | --- | --- | ---: | ---: | ---: | --- | ---: |
| mem-w1-500 | 1e-3 | 1x40 | 2.800 | 2.592 | 2.798 | fastker, 3e-3 | 26.83 |
| mem-w1-500 | 1e-3 | 4x10 | 3.799 | 3.058 | 4.557 | fastker, 3e-3 | 26.83 |
| mem-w1-500 | 1e-6 | 1x40 | 3.652 | 3.445 | 3.648 | fastker, 3e-4 | 9.45 |
| mem-w1-500 | 1e-6 | 4x10 | 4.776 | 4.036 | 5.803 | fastker, 3e-4 | 9.45 |
| mem-w1-500 | 1e-8 | 1x40 | 4.659 | 4.451 | 4.655 | fastker, 3e-9 | 12.54 |
| mem-w1-500 | 1e-8 | 4x10 | 5.947 | 5.204 | 7.099 | fastker, 3e-9 | 12.54 |
| mem-w2-500 | 1e-3 | 1x40 | 3.584 | 3.271 | 3.583 | fastker, 3e-3 | 51.21 |
| mem-w2-500 | 1e-3 | 4x10 | 4.760 | 3.590 | 5.638 | fastker, 3e-3 | 51.21 |
| mem-w2-500 | 1e-6 | 1x40 | 5.418 | 5.102 | 5.414 | fastker, 3e-4 | 17.55 |
| mem-w2-500 | 1e-6 | 4x10 | 6.921 | 5.754 | 7.959 | fastker, 3e-4 | 17.55 |
| mem-w2-500 | 1e-8 | 1x40 | 7.550 | 7.235 | 7.546 | fastker, 3e-7 | 22.81 |
| mem-w2-500 | 1e-8 | 4x10 | 9.397 | 8.229 | 10.560 | fastker, 3e-7 | 22.81 |
| mem-w3-100 | 1e-3 | 1x40 | 2.568 | 2.180 | 2.568 | fastker, 3e-3 | 15.71 |
| mem-w3-100 | 1e-3 | 4x10 | 3.895 | 2.433 | 3.964 | fastker, 3e-3 | 15.71 |
| mem-w3-100 | 1e-6 | 1x40 | 4.534 | 4.147 | 4.531 | fastker, 3e-4 | 8.95 |
| mem-w3-100 | 1e-6 | 4x10 | 6.456 | 4.997 | 6.564 | fastker, 3e-4 | 8.95 |
| mem-w3-100 | 1e-8 | 1x40 | 7.112 | 6.724 | 7.110 | fastker, 3e-7 | 11.97 |
| mem-w3-100 | 1e-8 | 4x10 | 10.017 | 8.555 | 10.111 | fastker, 3e-7 | 11.97 |
| mem-w3u | 1e-3 | 1x40 | 2.641 | 2.519 | 2.630 | fastker, 3e-3 | 3.97 |
| mem-w3u | 1e-3 | 4x10 | 3.416 | 3.024 | 4.488 | fastker, 3e-3 | 3.97 |
| mem-w3u | 1e-6 | 1x40 | 3.563 | 3.444 | 3.565 | fastker, 3e-4 | 5.00 |
| mem-w3u | 1e-6 | 4x10 | 4.536 | 4.144 | 5.996 | fastker, 3e-4 | 5.00 |
| mem-w3u | 1e-8 | 1x40 | 5.389 | 5.267 | 5.380 | fastker, 3e-7 | 6.30 |
| mem-w3u | 1e-8 | 4x10 | 7.525 | 7.131 | 8.776 | fastker, 3e-7 | 6.30 |

#### locust

| row | ε | split | ours Pss peak GB | ours peak growth GB | ours Σ VmHWM GB | FMM3D build, eps | FMM3D peak GB |
| --- | --- | --- | ---: | ---: | ---: | --- | ---: |
| mem-w1-500 | 1e-3 | 4x18 | 4.926 | 4.190 | 5.700 | fastker, 3e-3 | 27.00 |
| mem-w1-500 | 1e-6 | 4x18 | 7.290 | 6.557 | 8.362 | default, 3e-4 | 47.81 |
| mem-w1-500 | 1e-8 | 4x18 | 8.268 | 7.534 | 9.349 | fastker, 3e-9 | 12.80 |
| mem-w2-500 | 1e-3 | 4x18 | 5.994 | 4.838 | 6.777 | fastker, 3e-3 | 51.38 |
| mem-w2-500 | 1e-6 | 4x18 | 9.563 | 8.406 | 10.652 | fastker, 3e-4 | 17.75 |
| mem-w2-500 | 1e-8 | 4x18 | 11.065 | 9.902 | 12.149 | fastker, 3e-7 | 23.06 |
| mem-w3-100 | 1e-3 | 4x18 | 4.727 | 3.276 | 4.920 | default, 3e-3 | 119.51 |
| mem-w3-100 | 1e-6 | 4x18 | 9.321 | 7.868 | 9.447 | default, 3e-4 | 21.94 |
| mem-w3-100 | 1e-8 | 4x18 | 10.152 | 8.698 | 10.249 | default, 3e-7 | 29.77 |
| mem-w3u | 1e-3 | 4x18 | 9.207 | 8.823 | 10.061 | default, 3e-3 | 23.45 |
| mem-w3u | 1e-6 | 4x18 | 10.230 | 9.847 | 11.351 | fastker, 3e-4 | 5.24 |
| mem-w3u | 1e-8 | 4x18 | 12.918 | 12.534 | 14.167 | fastker, 3e-7 | 6.62 |

## 6. Laplace beside `lfmm3d` (B14, B15)

`ch9-1c-tables.py laplace <merged>`: per row, p and FMM3D build, `tools/fmm3d/run.sh`'s match (FMM3D's φ error closest to
ours over its 1-2-5 eps grid), ours under Laplace's defaults (`t9-fmm3d`, `T9_STRATEGY=auto`: Auto → PlaneWave at f64
p ≥ 7) at T9's split (Kathleen 4 × 10, locust 8 × 9), build and evaluation apart, beside FMM3D's fastest call and its tree;
8 vectors in one call (ours `--rhs 8`, FMM3D's `lfmm3d_s_c_g_vec`) and one thread (ours 1 × 1). B15's own question
("PlaneWave against Rotation" on a constant density) reads ours under the default beside Batched (T9's strategy, Laplace's
default before Phase 6 T11) on the same sphere: within the plan's 1.5× at both p and on both machines, so B15 holds at the
samples; every point and box is not measured for Laplace (`scaling` has no box measure), named. B15's p = 8 is off matched
(FMM3D's φ plateaus at 3.8·10⁻⁶ from eps 10⁻² to 5·10⁻⁴, 8.6× ours' error; CH9.1a2b2 §3), named; its times at p = 8 are
not a matched comparison. Our build at p = 8 on the sphere (the plan 1.45 s of 1.82 s on Kathleen, 0.54 s whole on locust) exceeds
p = 12's (0.66 and 0.21 s): Laplace's default leaf is 64 points below p = 12 and 128 from it, and on the sphere's surface
the leaf-64 tree has 155,593 boxes, 54.6 % empty, and 14.9 million V entries, 83.4 % naming an empty box (one rank; the
locust lane's counts at group G), its plan built twice. Group G (CH4.0g, CH4.0k; #426, merged after these runs) builds
Laplace's plan once with the empty-box rule by default; the sphere rows (`b14-sphere`, `b15-const`) rerun after it in
CH9.1d2's campaign (group G's Also on CH9.1d).

#### Kathleen

| row | p | build | ours φ, ∇φ | FMM3D eps: φ, ∇φ | ours build s | ours evaluate s | FMM3D call s | tree s | (build + evaluate) ÷ call | evaluate ÷ (call − tree) | 8 vectors: ours ÷ FMM3D | one thread: (build + evaluate) ÷ call |
| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| b14-cube | 8 | default | 1.906e-5, 5.967e-5 | 2e-3: 4.055e-5, 9.636e-5 | 0.705 | 0.146 | 0.755 | 0.206 | 1.13 | 0.27 | 0.55 | 0.44 |
| b14-cube | 12 | default | 6.875e-7, 3.056e-6 | 2e-4: 8.242e-8, 4.007e-7 | 0.701 | 0.250 | 1.483 | 0.200 | 0.64 | 0.20 | 0.40 | 0.28 |
| b14-cube | 8 | fastker | 1.906e-5, 5.967e-5 | 2e-3: 3.823e-5, 6.017e-5 | 0.705 | 0.146 | 0.509 | 0.164 | 1.67 | 0.42 | 0.80 | 0.66 |
| b14-cube | 12 | fastker | 6.875e-7, 3.056e-6 | 2e-4: 7.759e-8, 2.695e-7 | 0.701 | 0.250 | 0.646 | 0.158 | 1.47 | 0.51 | 1.10 | 0.76 |
| b14-sphere | 8 | default | 9.769e-6, 3.425e-7 | 2e-3: 1.885e-5, 3.845e-7 | 1.820 | 0.286 | 1.809 | 0.226 | 1.16 | 0.18 | 0.33 | 0.62 |
| b14-sphere | 12 | default | 3.430e-7, 1.054e-8 | 2e-4: 4.170e-8, 1.379e-9 | 0.661 | 0.273 | 2.222 | 0.206 | 0.42 | 0.14 | 0.23 | 0.28 |
| b14-sphere | 8 | fastker | 9.769e-6, 3.425e-7 | 2e-3: 1.808e-5, 2.909e-7 | 1.820 | 0.286 | 1.148 | 0.199 | 1.83 | 0.30 | 0.71 | 1.31 |
| b14-sphere | 12 | fastker | 3.430e-7, 1.054e-8 | 2e-4: 3.691e-8, 6.028e-10 | 0.661 | 0.273 | 0.853 | 0.176 | 1.09 | 0.40 | 0.72 | 0.69 |
| b15-const | 8 | default | 4.465e-7, 1.348e-6 | 2e-3: 3.844e-6, 1.530e-6 | 1.837 | 0.285 | 1.749 | 0.225 | 1.21 | 0.19 | 0.33 | 0.62 |
| b15-const | 12 | default | 1.189e-8, 3.958e-8 | 2e-5: 7.571e-9, 1.836e-9 | 0.658 | 0.273 | 2.525 | 0.197 | 0.37 | 0.12 | 0.19 | 0.24 |
| b15-const | 8 | fastker | 4.465e-7, 1.348e-6 | 5e-3: 3.835e-6, 1.519e-6 | 1.837 | 0.285 | 1.030 | 0.200 | 2.06 | 0.34 | 0.82 | 1.52 |
| b15-const | 12 | fastker | 1.189e-8, 3.958e-8 | 2e-5: 7.258e-9, 1.443e-9 | 0.658 | 0.273 | 1.008 | 0.183 | 0.92 | 0.33 | 0.62 | 0.57 |

B15: ours' errors at the 1,000 samples (8 vectors' RMS, `scaling`), the default (Auto → PlaneWave) beside Batched (T9's strategy), and their ratio:

| row | p | split | default φ, ∇φ | Batched φ, ∇φ | default ÷ Batched φ, ∇φ |
| --- | ---: | --- | --- | --- | --- |
| b15-const | 12 | 4x10 | 1.189e-08, 3.958e-08 | 9.873e-09, 3.984e-08 | 1.20, 0.99 |
| b15-const | 8 | 4x10 | 4.465e-07, 1.348e-06 | 4.704e-07, 1.349e-06 | 0.95, 1.00 |

#### locust

| row | p | build | ours φ, ∇φ | FMM3D eps: φ, ∇φ | ours build s | ours evaluate s | FMM3D call s | tree s | (build + evaluate) ÷ call | evaluate ÷ (call − tree) | 8 vectors: ours ÷ FMM3D | one thread: (build + evaluate) ÷ call |
| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| b14-cube | 8 | default | 1.906e-5, 5.967e-5 | 2e-3: 4.055e-5, 9.636e-5 | 0.210 | 0.071352 | 0.311 | 0.135 | 0.90 | 0.40 | 0.54 | 0.51 |
| b14-cube | 12 | default | 6.875e-7, 3.056e-6 | 2e-4: 8.242e-8, 4.007e-7 | 0.215 | 0.104 | 0.588 | 0.137 | 0.54 | 0.23 | 0.33 | 0.26 |
| b14-cube | 8 | fastker | 1.906e-5, 5.967e-5 | 2e-3: 3.823e-5, 6.017e-5 | 0.210 | 0.071352 | 0.600 | 0.115 | 0.47 | 0.15 | 0.40 | 0.15 |
| b14-cube | 12 | fastker | 6.875e-7, 3.056e-6 | 2e-4: 7.759e-8, 2.695e-7 | 0.215 | 0.104 | 0.646 | 0.110 | 0.49 | 0.19 | 0.52 | 0.18 |
| b14-sphere | 8 | default | 9.769e-6, 3.425e-7 | 2e-3: 1.885e-5, 3.845e-7 | 0.544 | 0.125 | 0.727 | 0.142 | 0.92 | 0.21 | 0.34 | 0.62 |
| b14-sphere | 12 | default | 3.430e-7, 1.054e-8 | 2e-4: 4.170e-8, 1.379e-9 | 0.211 | 0.114 | 0.948 | 0.136 | 0.34 | 0.14 | 0.21 | 0.29 |
| b14-sphere | 8 | fastker | 9.769e-6, 3.425e-7 | 2e-3: 1.808e-5, 2.909e-7 | 0.544 | 0.125 | 0.473 | 0.132 | 1.42 | 0.37 | 0.67 | 0.69 |
| b14-sphere | 12 | fastker | 3.430e-7, 1.054e-8 | 2e-4: 3.691e-8, 6.028e-10 | 0.211 | 0.114 | 0.666 | 0.113 | 0.49 | 0.21 | 0.45 | 0.25 |
| b15-const | 8 | default | 4.465e-7, 1.348e-6 | 2e-3: 3.844e-6, 1.530e-6 | 0.543 | 0.126 | 0.725 | 0.138 | 0.92 | 0.21 | 0.34 | 0.62 |
| b15-const | 12 | default | 1.189e-8, 3.958e-8 | 2e-5: 7.571e-9, 1.836e-9 | 0.211 | 0.113 | 1.095 | 0.136 | 0.30 | 0.12 | 0.18 | 0.25 |
| b15-const | 8 | fastker | 4.465e-7, 1.348e-6 | 5e-3: 3.835e-6, 1.519e-6 | 0.543 | 0.126 | 0.445 | 0.132 | 1.50 | 0.40 | 0.74 | 0.74 |
| b15-const | 12 | fastker | 1.189e-8, 3.958e-8 | 2e-5: 7.258e-9, 1.443e-9 | 0.211 | 0.113 | 0.709 | 0.114 | 0.46 | 0.19 | 0.41 | 0.24 |

B15: ours' errors at the 1,000 samples (8 vectors' RMS, `scaling`), the default (Auto → PlaneWave) beside Batched (T9's strategy), and their ratio:

| row | p | split | default φ, ∇φ | Batched φ, ∇φ | default ÷ Batched φ, ∇φ |
| --- | ---: | --- | --- | --- | --- |
| b15-const | 12 | 8x9 | 1.189e-08, 3.958e-08 | 9.873e-09, 3.984e-08 | 1.20, 0.99 |
| b15-const | 8 | 8x9 | 4.465e-07, 1.348e-06 | 4.704e-07, 1.349e-06 | 0.95, 1.00 |

## 7. The multi-node rows at the closing defaults (CH9.1c2's Also; H8, labelled apart)

`ch9-1c-tables.py nodes 1=<one node> 2=<nodes2> 4=<nodes4>`: CH9.1b's rows (W1 and W2 at kD = 500, W3 at kD = 100, W3 at
10⁶ and kD = 200) on 2 and 4 Kathleen nodes (one `small` job, 693684), at T3, `problems ours`, the top's cap 1 GiB per node
and `MultipoleBuffers::Shared` (the library's defaults since CH8.9 and CH8.8; CH9.1b ran 4 GiB and `PerLevel`); one node's
from `t1a` and `t1b` at 4 × 10 and 1 × 40. FMM3D runs on one node; these rows are never set beside it.
| row | code | ε | nodes | split | build + eval s | efficiency | eval split | eval s | efficiency |
| --- | --- | --- | ---: | --- | ---: | ---: | --- | ---: | ---: |
| w1-500 | ours (avx512) | 1e-3 | 1 | 4x10 | 2.780 | 1.00 | 4x10 | 1.547 | 1.00 |
| w1-500 | ours (avx512) | 1e-3 | 2 | 80x1 | 1.548 | 0.90 | 80x1 | 0.879 | 0.88 |
| w1-500 | ours (avx512) | 1e-3 | 4 | 160x1 | 1.230 | 0.57 | 160x1 | 0.572 | 0.68 |
| w1-500 | ours (avx512) | 1e-6 | 1 | 4x10 | 3.707 | 1.00 | 4x10 | 2.198 | 1.00 |
| w1-500 | ours (avx512) | 1e-6 | 2 | 80x1 | 2.082 | 0.89 | 80x1 | 1.234 | 0.89 |
| w1-500 | ours (avx512) | 1e-6 | 4 | 160x1 | 1.616 | 0.57 | 160x1 | 0.794 | 0.69 |
| w1-500 | ours (avx512) | 1e-8 | 1 | 4x10 | 5.753 | 1.00 | 4x10 | 4.070 | 1.00 |
| w1-500 | ours (avx512) | 1e-8 | 2 | 80x1 | 3.242 | 0.89 | 80x1 | 2.234 | 0.91 |
| w1-500 | ours (avx512) | 1e-8 | 4 | 160x1 | 2.314 | 0.62 | 160x1 | 1.325 | 0.77 |
| w2-500 | ours (avx512) | 1e-3 | 1 | 4x10 | 3.763 | 1.00 | 4x10 | 1.999 | 1.00 |
| w2-500 | ours (avx512) | 1e-3 | 2 | 80x1 | 2.048 | 0.92 | 8x10 | 1.264 | 0.79 |
| w2-500 | ours (avx512) | 1e-3 | 4 | 160x1 | 1.488 | 0.63 | 16x10 | 0.784 | 0.64 |
| w2-500 | ours (avx512) | 1e-6 | 1 | 4x10 | 5.185 | 1.00 | 4x10 | 3.110 | 1.00 |
| w2-500 | ours (avx512) | 1e-6 | 2 | 80x1 | 3.331 | 0.78 | 8x10 | 2.034 | 0.76 |
| w2-500 | ours (avx512) | 1e-6 | 4 | 160x1 | 2.325 | 0.56 | 16x10 | 1.291 | 0.60 |
| w2-500 | ours (avx512) | 1e-8 | 1 | 4x10 | 8.225 | 1.00 | 4x10 | 5.971 | 1.00 |
| w2-500 | ours (avx512) | 1e-8 | 2 | 8x10 | 5.315 | 0.77 | 8x10 | 3.477 | 0.86 |
| w2-500 | ours (avx512) | 1e-8 | 4 | 16x10 | 3.392 | 0.61 | 16x10 | 1.977 | 0.76 |
| w3-100 | ours (avx512) | 1e-3 | 1 | 4x10 | 4.281 | 1.00 | 4x10 | 2.946 | 1.00 |
| w3-100 | ours (avx512) | 1e-3 | 2 | 80x1 | 1.811 | 1.18 | 8x10 | 1.490 | 0.99 |
| w3-100 | ours (avx512) | 1e-3 | 4 | 160x1 | 0.985 | 1.09 | 16x10 | 0.795 | 0.93 |
| w3-100 | ours (avx512) | 1e-6 | 1 | 4x10 | 4.526 | 1.00 | 4x10 | 3.122 | 1.00 |
| w3-100 | ours (avx512) | 1e-6 | 2 | 8x10 | 2.364 | 0.96 | 8x10 | 1.642 | 0.95 |
| w3-100 | ours (avx512) | 1e-6 | 4 | 16x10 | 1.343 | 0.84 | 16x10 | 0.924 | 0.84 |
| w3-100 | ours (avx512) | 1e-8 | 1 | 4x10 | 8.432 | 1.00 | 1x40 | 6.914 | 1.00 |
| w3-100 | ours (avx512) | 1e-8 | 2 | 8x10 | 4.558 | 0.92 | 8x10 | 3.757 | 0.92 |
| w3-100 | ours (avx512) | 1e-8 | 4 | 16x10 | 2.668 | 0.79 | 16x10 | 2.182 | 0.79 |
| w3u-200 | ours (avx512) | 1e-3 | 1 | 4x10 | 1.640 | 1.00 | 4x10 | 1.225 | 1.00 |
| w3u-200 | ours (avx512) | 1e-3 | 2 | 8x10 | 0.982 | 0.84 | 8x10 | 0.695 | 0.88 |
| w3u-200 | ours (avx512) | 1e-3 | 4 | 16x10 | 0.646 | 0.63 | 16x10 | 0.415 | 0.74 |
| w3u-200 | ours (avx512) | 1e-6 | 1 | 4x10 | 1.956 | 1.00 | 4x10 | 1.469 | 1.00 |
| w3u-200 | ours (avx512) | 1e-6 | 2 | 8x10 | 1.186 | 0.82 | 8x10 | 0.837 | 0.88 |
| w3u-200 | ours (avx512) | 1e-6 | 4 | 16x10 | 0.799 | 0.61 | 16x10 | 0.511 | 0.72 |
| w3u-200 | ours (avx512) | 1e-8 | 1 | 4x10 | 2.784 | 1.00 | 1x40 | 2.098 | 1.00 |
| w3u-200 | ours (avx512) | 1e-8 | 2 | 8x10 | 1.771 | 0.79 | 8x10 | 1.213 | 0.86 |
| w3u-200 | ours (avx512) | 1e-8 | 4 | 16x10 | 1.278 | 0.54 | 16x10 | 0.784 | 0.67 |

## 8. The rustfft φ step (A20's other rows)

`ch9-1c-tables.py fft <merged>`: per row, ε and split, the product φ step and rustfft's (`CARGO_TARGET_DIR=target/rustfft`,
the feature `rustfft`), each the smaller of launches a and b; errors within 1 % of each other throughout.

#### Kathleen

| row | ε | split | product: build + evaluate s, evaluate s | rustfft: build + evaluate s, evaluate s | rustfft ÷ product (total, evaluate) | errors within 1 % |
| --- | --- | --- | --- | --- | --- | --- |
| fft-w1-500 | 1e-3 | 1x40 | 4.551, 1.788 | 4.397, 1.666 | 0.97, 0.93 | yes |
| fft-w1-500 | 1e-3 | 4x10 | 2.718, 1.489 | 2.574, 1.346 | 0.95, 0.90 | yes |
| fft-w1-500 | 1e-6 | 1x40 | 5.388, 2.439 | 5.159, 2.247 | 0.96, 0.92 | yes |
| fft-w1-500 | 1e-6 | 4x10 | 3.564, 2.072 | 3.301, 1.824 | 0.93, 0.88 | yes |
| fft-w1-500 | 1e-8 | 1x40 | 7.249, 4.102 | 7.022, 3.878 | 0.97, 0.95 | yes |
| fft-w1-500 | 1e-8 | 4x10 | 5.461, 3.811 | 5.198, 3.534 | 0.95, 0.93 | yes |
| fft-w3-100 | 1e-3 | 1x40 | 7.625, 2.913 | 7.709, 2.895 | 1.01, 0.99 | yes |
| fft-w3-100 | 1e-3 | 4x10 | 3.899, 2.578 | 3.928, 2.584 | 1.01, 1.00 | yes |
| fft-w3-100 | 1e-6 | 1x40 | 8.055, 3.394 | 8.026, 3.290 | 1.00, 0.97 | yes |
| fft-w3-100 | 1e-6 | 4x10 | 4.518, 3.142 | 4.549, 3.170 | 1.01, 1.01 | yes |
| fft-w3-100 | 1e-8 | 1x40 | 11.464, 6.747 | 11.499, 6.706 | 1.00, 0.99 | yes |
| fft-w3-100 | 1e-8 | 4x10 | 8.187, 6.742 | 8.252, 6.807 | 1.01, 1.01 | yes |

#### locust

| row | ε | split | product: build + evaluate s, evaluate s | rustfft: build + evaluate s, evaluate s | rustfft ÷ product (total, evaluate) | errors within 1 % |
| --- | --- | --- | --- | --- | --- | --- |
| fft-w1-500 | 1e-3 | 4x18 | 1.709, 0.655 | 1.655, 0.600 | 0.97, 0.92 | yes |
| fft-w1-500 | 1e-6 | 4x18 | 2.303, 1.042 | 2.204, 0.948 | 0.96, 0.91 | yes |
| fft-w1-500 | 1e-8 | 4x18 | 2.669, 1.830 | 2.604, 1.768 | 0.98, 0.97 | yes |
| fft-w3-100 | 1e-3 | 4x18 | 3.550, 2.252 | 3.537, 2.248 | 1.00, 1.00 | yes |
| fft-w3-100 | 1e-6 | 4x18 | 3.916, 2.612 | 3.935, 2.631 | 1.00, 1.01 | yes |
| fft-w3-100 | 1e-8 | 4x18 | 4.186, 3.160 | 4.193, 3.164 | 1.00, 1.00 | yes |

## 9. What did not run, and the deviations

- **Closed on both machines** (decision 5): `t1-w1-500`, `t1-w3-100`, `t1-w3u-500` (one thread at 2·10⁶–4·10⁶ points:
  13.5 h on Kathleen and 18.7 h on locust by the launch model; B6's question answered by `t1-w1-100`, `t1-w3-30`,
  `t1-cube-10` and `t1-w2-100`, ours 0.30–0.52 of FMM3D's one-thread call on Kathleen).
- **Closed on locust** (the user's cut, 2026-12-18): `t1-w1-100`, `t1-w3-30`, `t1-cube-10`, `t1-w2-100`, `m16-350`,
  `m16-700`, `m22-100`, `m22-500`, `m26-re-30`, `m26-re-100`, `m18-30`, `m18-40`, `m18-250`, `m21-750`, `m21-1000`: covered
  on Kathleen; NEON accuracy on the M6 (ours only) for the accuracy rows (§3), not for `m21-1000` (memory). Ours on locust at
  4 × 18 alone from `t1b` on.
- **Tier 1's crosscheck on locust** (decision 8): not run; the M6's box run for tier 1's 14 new rows (§3); the core rows'
  are CH7.6's.
- **CH9.1d2's**: `ck-*`, `ckc-*`, `yk-*`, `m26-yk-*`, `m33-*`, and CH6.1i (group D's defaults, #420).
- **SCTL on locust** (CH9.1c2's Also; decision 6): FMM3D's `fastker` stays scalar on aarch64 (SCTL's 4-wide double vector
  has no NEON form; CH9.1c §5's disassembly); a NEON SCTL is a port of FMM3D's dependency, not done; locust's FMM3D is the
  weaker build of the two, as CH9.1c reported.
- **Deviations**: the first `t1a` matched its `lv-*` rows at T3 only (the stage `eps` read the matrix's ε, not EPS; fixed,
  `t1a-levels` reran them at D1); `t1a` and `t1b` ran no `cross` (the step list's defect; `t1-cross` on Kathleen); step `e`
  on Kathleen was cut by 693714's 6 h limit (`d`'s `helmholtz_boxes` on W2 at kD = 500 took 1 h per ε, 3× the dry run's
  launch model) and ran alone; locust's run was stopped and relaunched for the user's cut.
- **The launch model** (CH9.1a1's dry runs, `ch9-1-tables.py matrix`, two splits, the margin 1.25) against the campaign:
  Kathleen's single-node jobs took 14.9 h against the model's 23.6 h (most steps 0.36–0.39× the model, `d` 1.14×: its
  `helmholtz_boxes` on W2 at kD = 500 1.6×), locust's run 6.5 h against the model's 15.4 h before the user's cut.

## 10. CH9.1d2: Yukawa, complex k, CH6.1i and A22

Helmholtz task CH9.1d2 (the same record, "CH9.1d2"; the user overlapped it with d1 on 2026-12-19, its own PR): the rows at
Yukawa and complex k under group D's defaults (#420), group G's Also (B14's and B15's sphere rows after its empty-box rule,
#426), CH6.1i and A22. Ours from `main` at aedbc585 (groups D and G merged), rebuilt on Kathleen, locust and the M6. The
campaign protocol as d1's (T3; Kathleen 4 × 10 and 1 × 40, locust 4 × 18; FMM3D's grid on Kathleen in four `srun` streams,
693931, 54 min; the rows 693951 and 693952 beside locust's detached run, 10:10–11:31). Every launch exit 0: Kathleen 370,
locust 284, the M6's 12 box runs and 16 CH6.1i launches. Raw outputs `fmm-archive/{kathleen,locust}/runs/ch9-1d/merged2`,
`fmm-archive/{kathleen,m6}/runs/ch6-1i`, `fmm-archive/kathleen/runs/ch6-1i-a22`.

### 10.1 Yukawa and complex k beside FMM3D (A18's rows)

Ours ÷ FMM3D (closest match, build + one evaluation): **Kathleen 0.36** (39 runs, 0.12–0.77: complex k 0.33, its constant
density 0.34, Yukawa 0.39) and **locust 0.30** (39, 0.11–0.60: 0.26, 0.24, 0.36); none flagged. On 12 of Kathleen's and 15
of locust's runs FMM3D's errors come no closer than 10× ours at any eps of its grid (its steps, and Yukawa at κD = 100,
where FMM3D does not reach its eps, CH5.3): off matched, named by the "(factor)" of the table; over the matched runs
alone 0.33 (27) and 0.30 (24).

#### Kathleen

<details><summary>Every case (`compare`)</summary>

| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB (growth, ranks summed) | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | FMM3D GB (peak) | flag |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| ck-w1-1 | w1@100+1i | ours (avx512) | node | 1e-3 | 4x10 | 0.074975 | 0.055991 | 0.131 | 0.22 | fastker, 1e-3 (67.7), 0.423, 0.007319 | 0.31 | 0.13 | 1 | fastker, 3e-4 (77.5), 0.418, 0.005587 | 0.31 | 0.14 | 1 | 0.67 |  |
| ck-w1-1 | w1@100+1i | ours (avx512) | node | 1e-6 | 4x10 | 0.105 | 0.123 | 0.228 | 0.38 | fastker, 3e-5 (52.4), 0.445, 0.006079 | 0.51 | 0.28 | 1 | fastker, 3e-4 (52.5), 0.418, 0.005587 | 0.54 | 0.30 | 1 | 0.34 |  |
| ck-w1-1 | w1@100+1i | ours (avx512) | node | 1e-8 | 4x10 | 0.167 | 0.178 | 0.345 | 0.66 | fastker, 3e-7 (1.3), 0.597, 0.005816 | 0.58 | 0.30 | 1 | fastker, 3e-7 (1.3), 0.597, 0.005816 | 0.58 | 0.30 | 1 | 0.45 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-3 | 4x10 | 0.083698 | 0.069382 | 0.153 | 0.26 | fastker, 3e-4 (11.2), 0.356, 0.007146 | 0.43 | 0.20 | 1 | fastker, 3e-4 (11.2), 0.356, 0.007146 | 0.43 | 0.20 | 1 | 0.31 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-6 | 4x10 | 0.159 | 0.177 | 0.336 | 0.63 | fastker, 3e-7 (1.7), 0.552, 0.005942 | 0.61 | 0.32 | 1 | fastker, 3e-7 (1.7), 0.552, 0.005942 | 0.61 | 0.32 | 1 | 0.45 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-8 | 1x40 | 0.108 | 0.347 | 0.455 | 0.44 | fastker, 3e-9 (10.7), 0.655, 0.006015 | 0.69 | 0.53 | 1 | fastker, 3e-7 (11.1), 0.552, 0.005942 | 0.82 | 0.64 | 1 | 0.48 |  |
| ck-w1-500 | w1@500+10i | ours (avx512) | node | 1e-3 | 4x10 | 1.208 | 2.090 | 3.298 | 4.80 | fastker, 3e-4 (7.1), 28.266, 0.235 | 0.12 | 0.07 | 1 | fastker, 3e-4 (7.1), 28.266, 0.235 | 0.12 | 0.07 | 1 | 9.16 |  |
| ck-w1-500 | w1@500+10i | ours (avx512) | node | 1e-6 | 1x40 | 1.956 | 4.865 | 6.821 | 5.85 | fastker, 3e-7 (1.4), 40.262, 0.230 | 0.17 | 0.12 | 1 | fastker, 3e-7 (1.4), 40.262, 0.230 | 0.17 | 0.12 | 1 | 11.78 |  |
| ck-w1-500 | w1@500+10i | ours (avx512) | node | 1e-8 | 1x40 | 1.979 | 7.612 | 9.591 | 8.10 | fastker, 1e-9 (6.8), 48.650, 0.230 | 0.20 | 0.16 | 1 | fastker, 1e-7 (6.8), 41.445, 0.225 | 0.23 | 0.18 | 1 | 12.32 |  |
| ck-w3-10 | w3@100+10i | ours (avx512) | node | 1e-3 | 4x10 | 0.949 | 4.040 | 4.989 | 3.26 | fastker, 3e-4 (13.7), 20.153, 0.898 | 0.25 | 0.21 | 1 | fastker, 3e-4 (13.7), 20.153, 0.898 | 0.25 | 0.21 | 1 | 8.46 |  |
| ck-w3-10 | w3@100+10i | ours (avx512) | node | 1e-6 | 4x10 | 1.030 | 7.113 | 8.143 | 8.53 | fastker, 3e-8 (1.4), 26.530, 0.895 | 0.31 | 0.28 | 1 | fastker, 3e-7 (1.4), 25.001, 0.895 | 0.33 | 0.30 | 1 | 12.37 |  |
| ck-w3-10 | w3@100+10i | ours (avx512) | node | 1e-8 | 4x10 | 1.021 | 7.625 | 8.646 | 8.80 | fastker, 3e-8 (14.2), 26.530, 0.895 | 0.33 | 0.30 | 1 | fastker, 3e-7 (14.2), 25.001, 0.895 | 0.35 | 0.32 | 1 | 12.37 |  |
| ckc-w1-1 | w1@100+1i/constant | ours (avx512) | node | 1e-3 | 4x10 | 0.073113 | 0.058009 | 0.131 | 0.22 | fastker, 3e-4 (56.5), 0.416, 0.006102 | 0.32 | 0.14 | 1 | fastker, 3e-4 (56.5), 0.416, 0.006102 | 0.32 | 0.14 | 1 | 0.33 |  |
| ckc-w1-1 | w1@100+1i/constant | ours (avx512) | node | 1e-6 | 4x10 | 0.105 | 0.119 | 0.224 | 0.38 | fastker, 3e-5 (37.9), 0.449, 0.005922 | 0.50 | 0.27 | 1 | fastker, 3e-4 (38.0), 0.416, 0.006102 | 0.54 | 0.29 | 1 | 0.33 |  |
| ckc-w1-1 | w1@100+1i/constant | ours (avx512) | node | 1e-8 | 1x40 | 0.130 | 0.206 | 0.336 | 0.39 | fastker, 3e-7 (2.4), 0.596, 0.005635 | 0.56 | 0.35 | 1 | fastker, 3e-7 (2.4), 0.596, 0.005635 | 0.56 | 0.35 | 1 | 0.45 |  |
| ckc-w1-10 | w1@100+10i/constant | ours (avx512) | node | 1e-3 | 4x10 | 0.084002 | 0.063502 | 0.148 | 0.26 | fastker, 3e-4 (7.3), 0.358, 0.005931 | 0.41 | 0.18 | 1 | fastker, 3e-4 (7.3), 0.358, 0.005931 | 0.41 | 0.18 | 1 | 0.31 |  |
| ckc-w1-10 | w1@100+10i/constant | ours (avx512) | node | 1e-6 | 4x10 | 0.160 | 0.179 | 0.339 | 0.63 | fastker, 3e-8 (1.7), 0.591, 0.005904 | 0.57 | 0.31 | 1 | fastker, 3e-7 (1.7), 0.552, 0.005943 | 0.61 | 0.33 | 1 | 0.46 |  |
| ckc-w1-10 | w1@100+10i/constant | ours (avx512) | node | 1e-8 | 1x40 | 0.108 | 0.349 | 0.457 | 0.43 | fastker, 3e-8 (35.5), 0.591, 0.005904 | 0.77 | 0.60 | 1 | fastker, 3e-7 (35.5), 0.552, 0.005943 | 0.83 | 0.64 | 1 | 0.46 |  |
| ckc-w1-500 | w1@500+10i/constant | ours (avx512) | node | 1e-3 | 4x10 | 1.218 | 2.072 | 3.290 | 4.78 | fastker, 3e-4 (5.8), 28.264, 0.230 | 0.12 | 0.07 | 1 | fastker, 3e-4 (5.8), 28.264, 0.230 | 0.12 | 0.07 | 1 | 9.16 |  |
| ckc-w1-500 | w1@500+10i/constant | ours (avx512) | node | 1e-6 | 1x40 | 1.981 | 4.886 | 6.867 | 5.83 | fastker, 3e-8 (1.6), 42.968, 0.229 | 0.16 | 0.11 | 1 | fastker, 3e-7 (1.7), 40.180, 0.229 | 0.17 | 0.12 | 1 | 11.99 |  |
| ckc-w1-500 | w1@500+10i/constant | ours (avx512) | node | 1e-8 | 1x40 | 1.937 | 7.686 | 9.623 | 8.15 | fastker, 3e-8 (4.3), 42.968, 0.229 | 0.22 | 0.18 | 1 | fastker, 3e-7 (4.3), 40.180, 0.229 | 0.24 | 0.19 | 1 | 11.99 |  |
| yk-w1-1 | w1:1000000@i1 | ours (avx512) | node | 1e-3 | 4x10 | 0.335 | 0.222 | 0.557 | 0.63 | fastker, 3e-3 (2.3), 1.858, 0.114 | 0.30 | 0.13 | 1 | fastker, 3e-3 (2.3), 1.858, 0.114 | 0.30 | 0.13 | 1 | 1.73 |  |
| yk-w1-1 | w1:1000000@i1 | ours (avx512) | node | 1e-6 | 4x10 | 0.252 | 0.477 | 0.729 | 0.61 | fastker, 3e-4 (1.4), 2.107, 0.092307 | 0.35 | 0.24 | 1 | fastker, 3e-4 (1.4), 2.107, 0.092307 | 0.35 | 0.24 | 1 | 1.19 |  |
| yk-w1-1 | w1:1000000@i1 | ours (avx512) | node | 1e-8 | 4x10 | 0.287 | 0.873 | 1.160 | 0.91 | fastker, 3e-7 (2.7), 3.753, 0.087899 | 0.31 | 0.24 | 1 | fastker, 3e-7 (2.7), 3.753, 0.087899 | 0.31 | 0.24 | 1 | 2.56 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-3 | 4x10 | 0.395 | 0.238 | 0.633 | 0.81 | fastker, 1e-3 (5.6), 2.012, 0.113 | 0.31 | 0.13 | 1 | fastker, 3e-3 (5.6), 1.802, 0.112 | 0.35 | 0.14 | 1 | 1.73 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-6 | 4x10 | 0.274 | 0.577 | 0.851 | 0.68 | fastker, 1e-6 (3.7), 2.672, 0.093817 | 0.32 | 0.22 | 1 | fastker, 1e-5 (3.8), 2.423, 0.093219 | 0.35 | 0.25 | 1 | 1.46 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-8 | 4x10 | 0.273 | 1.016 | 1.289 | 1.60 | fastker, 1e-9 (9.3), 5.019, 0.089058 | 0.26 | 0.21 | 1 | fastker, 1e-9 (9.3), 5.019, 0.089058 | 0.26 | 0.21 | 1 | 2.99 |  |
| yk-w1-100 | w1:1000000@i100 | ours (avx512) | node | 1e-3 | 4x10 | 0.476 | 0.276 | 0.752 | 1.11 | fastker, 3e-4 (2.0), 1.836, 0.089869 | 0.41 | 0.16 | 1 | fastker, 3e-4 (2.0), 1.836, 0.089869 | 0.41 | 0.16 | 1 | 1.14 |  |
| yk-w1-100 | w1:1000000@i100 | ours (avx512) | node | 1e-6 | 4x10 | 0.283 | 0.755 | 1.038 | 0.78 | fastker, 1e-9 (1.8), 4.174, 0.089679 | 0.25 | 0.18 | 1 | fastker, 1e-9 (1.8), 4.174, 0.089679 | 0.25 | 0.18 | 1 | 2.73 |  |
| yk-w1-100 | w1:1000000@i100 | ours (avx512) | node | 1e-8 | 4x10 | 0.272 | 1.056 | 1.328 | 1.68 | fastker, 1e-9 (830.5), 4.174, 0.089679 | 0.32 | 0.26 | 1 | fastker, 1e-9 (830.5), 4.174, 0.089679 | 0.32 | 0.26 | 1 | 2.73 |  |
| yk-w3-1 | w3:1000000@i1 | ours (avx512) | node | 1e-3 | 4x10 | 0.303 | 0.484 | 0.787 | 0.57 | default, 3e-3 (2.5), 1.811, 0.214 | 0.43 | 0.30 | 1 | fastker, 3e-3 (2.2), 1.779, 0.168 | 0.44 | 0.30 | 1 | 1.60 |  |
| yk-w3-1 | w3:1000000@i1 | ours (avx512) | node | 1e-6 | 4x10 | 0.243 | 0.645 | 0.888 | 0.74 | fastker, 3e-4 (1.7), 2.026, 0.164 | 0.44 | 0.35 | 1 | fastker, 3e-4 (1.7), 2.026, 0.164 | 0.44 | 0.35 | 1 | 0.66 |  |
| yk-w3-1 | w3:1000000@i1 | ours (avx512) | node | 1e-8 | 4x10 | 0.271 | 1.082 | 1.353 | 1.23 | fastker, 3e-7 (1.6), 2.702, 0.168 | 0.50 | 0.43 | 1 | fastker, 3e-7 (1.6), 2.702, 0.168 | 0.50 | 0.43 | 1 | 1.28 |  |
| yk-w3-10 | w3:1000000@i10 | ours (avx512) | node | 1e-3 | 4x10 | 0.357 | 0.490 | 0.847 | 0.70 | fastker, 1e-3 (7.1), 1.840, 0.173 | 0.46 | 0.29 | 1 | fastker, 3e-3 (7.1), 1.840, 0.167 | 0.46 | 0.29 | 1 | 0.39 |  |
| yk-w3-10 | w3:1000000@i10 | ours (avx512) | node | 1e-6 | 4x10 | 0.262 | 0.974 | 1.236 | 0.52 | fastker, 1e-6 (3.0), 2.336, 0.167 | 0.53 | 0.45 | 1 | fastker, 3e-6 (3.0), 2.279, 0.174 | 0.54 | 0.46 | 1 | 0.80 |  |
| yk-w3-10 | w3:1000000@i10 | ours (avx512) | node | 1e-8 | 4x10 | 0.270 | 1.167 | 1.437 | 1.38 | fastker, 1e-9 (7.6), 3.363, 0.168 | 0.43 | 0.37 | 1 | fastker, 3e-9 (7.7), 3.246, 0.166 | 0.44 | 0.38 | 1 | 1.52 |  |
| yk-w3-100 | w3:1000000@i100 | ours (avx512) | node | 1e-3 | 4x10 | 0.372 | 0.515 | 0.887 | 0.79 | fastker, 1e-4 (1.5), 1.792, 0.165 | 0.49 | 0.32 | 1 | fastker, 1e-4 (1.5), 1.792, 0.165 | 0.49 | 0.32 | 1 | 0.57 |  |
| yk-w3-100 | w3:1000000@i100 | ours (avx512) | node | 1e-6 | 4x10 | 0.262 | 1.033 | 1.295 | 1.21 | fastker, 1e-9 (1496.4), 2.580, 0.167 | 0.50 | 0.43 | 1 | fastker, 1e-9 (1496.4), 2.580, 0.167 | 0.50 | 0.43 | 1 | 1.29 |  |
| yk-w3-100 | w3:1000000@i100 | ours (avx512) | node | 1e-8 | 4x10 | 0.263 | 1.068 | 1.331 | 1.29 | fastker, 1e-9 (1496.4), 2.580, 0.167 | 0.52 | 0.44 | 1 | fastker, 1e-9 (1496.4), 2.580, 0.167 | 0.52 | 0.44 | 1 | 1.29 |  |
- node, ours (avx512): 39 runs; closest gmean 0.36 over 39 (0.12–0.77); within gmean 0.37 over 39 (0.12–0.83); flagged 0

</details>

#### locust

<details><summary>Every case (`compare`)</summary>

| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB (growth, ranks summed) | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | FMM3D GB (peak) | flag |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| ck-w1-1 | w1@100+1i | ours (neon) | node | 1e-3 | 4x18 | 0.039809 | 0.035336 | 0.075145 | 0.27 | fastker, 1e-3 (65.0), 0.297, 0.005745 | 0.25 | 0.12 | 1 | default, 3e-4 (82.0), 0.317, 0.006007 | 0.24 | 0.11 | 1 | 0.67 |  |
| ck-w1-1 | w1@100+1i | ours (neon) | node | 1e-6 | 4x18 | 0.077683 | 0.089715 | 0.167 | 0.86 | default, 1e-5 (16.8), 0.367, 0.005858 | 0.46 | 0.25 | 1 | default, 3e-4 (16.8), 0.317, 0.006007 | 0.53 | 0.29 | 1 | 1.33 |  |
| ck-w1-1 | w1@100+1i | ours (neon) | node | 1e-8 | 4x18 | 0.088979 | 0.113 | 0.202 | 0.84 | fastker, 3e-7 (1.3), 0.614, 0.004630 | 0.33 | 0.19 | 1 | fastker, 3e-7 (1.3), 0.614, 0.004630 | 0.33 | 0.19 | 1 | 0.47 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-3 | 4x18 | 0.044686 | 0.037987 | 0.082673 | 0.34 | default, 3e-4 (12.1), 0.287, 0.005738 | 0.29 | 0.13 | 1 | default, 3e-4 (12.1), 0.287, 0.005738 | 0.29 | 0.13 | 1 | 1.23 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-6 | 4x18 | 0.079159 | 0.113 | 0.192 | 1.02 | fastker, 3e-7 (1.7), 0.584, 0.004317 | 0.33 | 0.19 | 1 | fastker, 3e-7 (1.7), 0.584, 0.004317 | 0.33 | 0.19 | 1 | 0.47 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-8 | 4x18 | 0.076285 | 0.107 | 0.183 | 0.95 | fastker, 3e-9 (10.7), 0.634, 0.004371 | 0.29 | 0.17 | 1 | fastker, 3e-7 (11.1), 0.584, 0.004317 | 0.31 | 0.18 | 1 | 0.49 |  |
| ck-w1-500 | w1@500+10i | ours (neon) | node | 1e-3 | 4x18 | 0.776 | 0.998 | 1.774 | 6.84 | default, 3e-4 (20.3), 16.716, 0.131 | 0.11 | 0.06 | 1 | default, 3e-4 (20.3), 16.716, 0.131 | 0.11 | 0.06 | 1 | 46.86 |  |
| ck-w1-500 | w1@500+10i | ours (neon) | node | 1e-6 | 4x18 | 1.045 | 2.165 | 3.210 | 15.18 | fastker, 3e-7 (1.4), 22.035, 0.106 | 0.15 | 0.10 | 1 | fastker, 3e-7 (1.4), 22.035, 0.106 | 0.15 | 0.10 | 1 | 12.01 |  |
| ck-w1-500 | w1@500+10i | ours (neon) | node | 1e-8 | 4x18 | 0.979 | 3.140 | 4.119 | 11.79 | fastker, 1e-9 (6.4), 25.233, 0.105 | 0.16 | 0.12 | 1 | fastker, 1e-7 (6.4), 22.661, 0.107 | 0.18 | 0.14 | 1 | 12.58 |  |
| ck-w3-10 | w3@100+10i | ours (neon) | node | 1e-3 | 4x18 | 0.789 | 3.045 | 3.834 | 7.56 | default, 3e-4 (14.2), 10.913, 0.587 | 0.35 | 0.29 | 1 | default, 3e-4 (14.2), 10.913, 0.587 | 0.35 | 0.29 | 1 | 20.66 |  |
| ck-w3-10 | w3@100+10i | ours (neon) | node | 1e-6 | 4x18 | 0.800 | 4.039 | 4.839 | 11.73 | default, 3e-8 (1.5), 13.560, 0.598 | 0.36 | 0.31 | 1 | default, 3e-7 (1.5), 12.942, 0.581 | 0.37 | 0.33 | 1 | 30.84 |  |
| ck-w3-10 | w3@100+10i | ours (neon) | node | 1e-8 | 4x18 | 0.715 | 3.940 | 4.655 | 8.94 | default, 3e-8 (14.4), 13.560, 0.598 | 0.34 | 0.30 | 1 | default, 3e-7 (14.5), 12.942, 0.581 | 0.36 | 0.32 | 1 | 30.84 |  |
| ckc-w1-1 | w1@100+1i/constant | ours (neon) | node | 1e-3 | 4x18 | 0.041425 | 0.034603 | 0.076028 | 0.28 | default, 3e-4 (60.3), 0.319, 0.005876 | 0.24 | 0.11 | 1 | default, 3e-4 (60.3), 0.319, 0.005876 | 0.24 | 0.11 | 1 | 1.30 |  |
| ckc-w1-1 | w1@100+1i/constant | ours (neon) | node | 1e-6 | 4x18 | 0.075278 | 0.089107 | 0.164 | 0.86 | default, 3e-4 (25.7), 0.319, 0.005876 | 0.52 | 0.28 | 1 | default, 3e-4 (25.7), 0.319, 0.005876 | 0.52 | 0.28 | 1 | 1.30 |  |
| ckc-w1-1 | w1@100+1i/constant | ours (neon) | node | 1e-8 | 4x18 | 0.088286 | 0.111 | 0.199 | 0.84 | fastker, 3e-7 (2.4), 0.613, 0.004277 | 0.33 | 0.18 | 1 | fastker, 3e-7 (2.4), 0.613, 0.004277 | 0.33 | 0.18 | 1 | 0.47 |  |
| ckc-w1-10 | w1@100+10i/constant | ours (neon) | node | 1e-3 | 4x18 | 0.045692 | 0.037059 | 0.082751 | 0.32 | default, 3e-4 (8.7), 0.284, 0.007279 | 0.29 | 0.13 | 1 | default, 3e-4 (8.7), 0.284, 0.007279 | 0.29 | 0.13 | 1 | 1.24 |  |
| ckc-w1-10 | w1@100+10i/constant | ours (neon) | node | 1e-6 | 4x18 | 0.078134 | 0.113 | 0.191 | 1.02 | fastker, 3e-8 (1.6), 0.605, 0.004116 | 0.32 | 0.19 | 1 | fastker, 3e-7 (1.7), 0.583, 0.004663 | 0.33 | 0.20 | 1 | 0.48 |  |
| ckc-w1-10 | w1@100+10i/constant | ours (neon) | node | 1e-8 | 4x18 | 0.075468 | 0.106 | 0.181 | 0.94 | fastker, 3e-8 (35.5), 0.605, 0.004116 | 0.30 | 0.18 | 1 | fastker, 3e-7 (35.5), 0.583, 0.004663 | 0.31 | 0.18 | 1 | 0.48 |  |
| ckc-w1-500 | w1@500+10i/constant | ours (neon) | node | 1e-3 | 4x18 | 0.762 | 1.006 | 1.768 | 6.85 | default, 3e-4 (13.6), 16.732, 0.134 | 0.11 | 0.06 | 1 | default, 3e-4 (13.6), 16.732, 0.134 | 0.11 | 0.06 | 1 | 46.86 |  |
| ckc-w1-500 | w1@500+10i/constant | ours (neon) | node | 1e-6 | 4x18 | 1.058 | 2.165 | 3.223 | 15.20 | fastker, 3e-8 (1.4), 23.260, 0.102 | 0.14 | 0.09 | 1 | fastker, 3e-7 (1.4), 22.050, 0.104 | 0.15 | 0.10 | 1 | 12.22 |  |
| ckc-w1-500 | w1@500+10i/constant | ours (neon) | node | 1e-8 | 4x18 | 0.985 | 3.136 | 4.121 | 11.85 | fastker, 3e-8 (4.2), 23.260, 0.102 | 0.18 | 0.14 | 1 | fastker, 3e-7 (4.2), 22.050, 0.104 | 0.19 | 0.14 | 1 | 12.22 |  |
| yk-w1-1 | w1:1000000@i1 | ours (neon) | node | 1e-3 | 4x18 | 0.205 | 0.152 | 0.357 | 0.61 | fastker, 3e-3 (2.2), 1.074, 0.060486 | 0.33 | 0.15 | 1 | fastker, 3e-3 (2.2), 1.074, 0.060486 | 0.33 | 0.15 | 1 | 1.74 |  |
| yk-w1-1 | w1:1000000@i1 | ours (neon) | node | 1e-6 | 4x18 | 0.169 | 0.243 | 0.412 | 1.30 | fastker, 3e-4 (2.5), 1.839, 0.051037 | 0.22 | 0.14 | 1 | fastker, 3e-4 (2.5), 1.839, 0.051037 | 0.22 | 0.14 | 1 | 1.21 |  |
| yk-w1-1 | w1:1000000@i1 | ours (neon) | node | 1e-8 | 4x18 | 0.176 | 0.479 | 0.655 | 1.67 | fastker, 3e-8 (5.5), 2.659, 0.050369 | 0.25 | 0.18 | 1 | fastker, 3e-8 (5.5), 2.659, 0.050369 | 0.25 | 0.18 | 1 | 2.76 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-3 | 4x18 | 0.232 | 0.160 | 0.392 | 0.85 | fastker, 1e-3 (5.2), 1.140, 0.061226 | 0.34 | 0.15 | 1 | fastker, 3e-3 (5.2), 1.056, 0.061877 | 0.37 | 0.16 | 1 | 1.74 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-6 | 4x18 | 0.183 | 0.296 | 0.479 | 0.78 | fastker, 1e-6 (3.3), 2.093, 0.052018 | 0.23 | 0.15 | 1 | fastker, 1e-5 (3.5), 1.983, 0.051837 | 0.24 | 0.15 | 1 | 1.49 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-8 | 4x18 | 0.177 | 0.524 | 0.701 | 1.70 | fastker, 1e-9 (7.8), 2.995, 0.050806 | 0.23 | 0.18 | 1 | fastker, 1e-9 (7.8), 2.995, 0.050806 | 0.23 | 0.18 | 1 | 3.06 |  |
| yk-w1-100 | w1:1000000@i100 | ours (neon) | node | 1e-3 | 4x18 | 0.173 | 0.190 | 0.363 | 0.49 | default, 3e-4 (1.9), 1.622, 0.062335 | 0.22 | 0.12 | 1 | default, 3e-4 (1.9), 1.622, 0.062335 | 0.22 | 0.12 | 1 | 4.72 |  |
| yk-w1-100 | w1:1000000@i100 | ours (neon) | node | 1e-6 | 4x18 | 0.185 | 0.393 | 0.578 | 0.93 | fastker, 1e-9 (2.4), 2.618, 0.051497 | 0.22 | 0.15 | 1 | fastker, 1e-9 (2.4), 2.618, 0.051497 | 0.22 | 0.15 | 1 | 2.81 |  |
| yk-w1-100 | w1:1000000@i100 | ours (neon) | node | 1e-8 | 4x18 | 0.184 | 0.540 | 0.724 | 1.76 | fastker, 1e-9 (824.6), 2.618, 0.051497 | 0.28 | 0.21 | 1 | fastker, 1e-9 (824.6), 2.618, 0.051497 | 0.28 | 0.21 | 1 | 2.81 |  |
| yk-w3-1 | w3:1000000@i1 | ours (neon) | node | 1e-3 | 4x18 | 0.273 | 0.140 | 0.413 | 0.78 | default, 3e-3 (2.4), 0.746, 0.136 | 0.55 | 0.23 | 1 | default, 3e-3 (2.4), 0.746, 0.136 | 0.55 | 0.23 | 1 | 1.61 |  |
| yk-w3-1 | w3:1000000@i1 | ours (neon) | node | 1e-6 | 4x18 | 0.244 | 0.312 | 0.556 | 2.26 | default, 3e-4 (1.7), 1.234, 0.136 | 0.45 | 0.28 | 1 | default, 3e-4 (1.7), 1.234, 0.136 | 0.45 | 0.28 | 1 | 3.88 |  |
| yk-w3-1 | w3:1000000@i1 | ours (neon) | node | 1e-8 | 4x18 | 0.174 | 0.770 | 0.944 | 1.31 | fastker, 1e-8 (10.8), 2.191, 0.112 | 0.43 | 0.37 | 1 | fastker, 1e-8 (10.8), 2.191, 0.112 | 0.43 | 0.37 | 1 | 1.43 |  |
| yk-w3-10 | w3:1000000@i10 | ours (neon) | node | 1e-3 | 4x18 | 0.298 | 0.159 | 0.457 | 0.90 | default, 1e-3 (7.0), 0.801, 0.134 | 0.57 | 0.24 | 1 | default, 3e-3 (7.0), 0.749, 0.136 | 0.61 | 0.26 | 1 | 1.75 |  |
| yk-w3-10 | w3:1000000@i10 | ours (neon) | node | 1e-6 | 4x18 | 0.257 | 0.810 | 1.067 | 1.62 | default, 1e-6 (3.8), 1.773, 0.137 | 0.60 | 0.50 | 1 | default, 3e-6 (3.8), 1.663, 0.138 | 0.64 | 0.53 | 1 | 4.97 |  |
| yk-w3-10 | w3:1000000@i10 | ours (neon) | node | 1e-8 | 4x18 | 0.176 | 0.787 | 0.963 | 1.44 | fastker, 1e-9 (7.6), 2.298, 0.113 | 0.42 | 0.36 | 1 | fastker, 3e-9 (7.7), 2.216, 0.115 | 0.43 | 0.37 | 1 | 1.57 |  |
| yk-w3-100 | w3:1000000@i100 | ours (neon) | node | 1e-3 | 4x18 | 0.305 | 0.215 | 0.520 | 1.02 | default, 1e-4 (2.2), 1.010, 0.136 | 0.51 | 0.25 | 1 | default, 1e-4 (2.2), 1.010, 0.136 | 0.51 | 0.25 | 1 | 3.77 |  |
| yk-w3-100 | w3:1000000@i100 | ours (neon) | node | 1e-6 | 4x18 | 0.243 | 0.804 | 1.047 | 1.69 | fastker, 1e-9 (58.2), 2.007, 0.112 | 0.52 | 0.42 | 1 | fastker, 1e-9 (58.2), 2.007, 0.112 | 0.52 | 0.42 | 1 | 1.31 |  |
| yk-w3-100 | w3:1000000@i100 | ours (neon) | node | 1e-8 | 4x18 | 0.175 | 0.775 | 0.950 | 1.36 | fastker, 1e-9 (1496.4), 2.007, 0.112 | 0.47 | 0.41 | 1 | fastker, 1e-9 (1496.4), 2.007, 0.112 | 0.47 | 0.41 | 1 | 1.31 |  |
- node, ours (neon): 39 runs; closest gmean 0.30 over 39 (0.11–0.60); within gmean 0.30 over 39 (0.11–0.64); flagged 0

</details>

### 10.2 The accuracy rows: M26 at Yukawa, M33

The crosscheck (as §3) on both machines, the M6's box run (as §3's NEON) beside it. **M33** (the grid under complex k,
Im kD 5 and 10): ours within ε at every target (at most 0.009 ε) with the worst box at most 0.22 ε; FMM3D at eps = ε
errs up to 2.6 ε there. **M26 at Yukawa**: κD = 10 within ε everywhere; at κD = 100 the crosscheck reads ours above ε over
every target at 10⁻⁸ (3.33 ε, the worst box 485 ε), but ours' all-target errors are the same at 10⁻⁶ and 10⁻⁸ (2.22·10⁻⁹,
3.33·10⁻⁸) while its samples against the direct sum fall to 1.7·10⁻¹⁰: the floor is the reference's, FMM3D at 10⁻¹², which
at κD = 100 errs 1.65·10⁻⁶ even at eps = 10⁻⁸ (it reaches its eps only to Im kD ≈ 30, CH5.3). Against the direct sum (the
M6's box run, NEON) ours is 0.022 ε over its targets and its worst box 1.79 ε at 10⁻⁸. So M26 at Yukawa holds; B19's
reading at κD = 100 (all ÷ samples up to 197×) is the reference's floor, not ours, and the crosscheck's FMM3D reference
is not a trusted path there (a note for any later crosscheck at strong damping).

#### Kathleen (AVX-512)

| row | ε | code | φ | ∇φ | all φ | all ∇φ | worst box φ / ε, ∇φ / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| m26-yk-10 | 1e-3 | ours (avx512) | 7.46e-07 | 2.02e-05 | 7.76e-7 | 2.02e-5 | 0.02 / 0.23 |
| m26-yk-10 | 1e-3 | FMM3D default | 4.53e-05 | 8.40e-04 | 4.95e-5 | 8.75e-4 | 0.61 / 6.29 |
| m26-yk-10 | 1e-3 | FMM3D fastker | 4.32e-05 | 7.96e-04 | 4.73e-5 | 8.30e-4 | 0.60 / 5.98 |
| m26-yk-10 | 1e-6 | ours (avx512) | 3.88e-10 | 2.33e-08 | 5.09e-10 | 2.56e-8 | 0.02 / 0.63 |
| m26-yk-10 | 1e-6 | FMM3D default | 3.14e-08 | 1.42e-07 | 3.13e-8 | 1.54e-7 | 0.11 / 2.33 |
| m26-yk-10 | 1e-6 | FMM3D fastker | 1.74e-08 | 1.29e-07 | 1.74e-8 | 1.42e-7 | 0.09 / 2.34 |
| m26-yk-10 | 1e-8 | ours (avx512) | 1.08e-13 | 4.46e-12 | 1.12e-13 | 4.63e-12 | 0.00 / 0.03 |
| m26-yk-10 | 1e-8 | FMM3D default | 6.09e-12 | 1.17e-10 | 6.19e-12 | 1.39e-10 | 0.01 / 0.50 |
| m26-yk-10 | 1e-8 | FMM3D fastker | 6.08e-12 | 1.17e-10 | 6.19e-12 | 1.39e-10 | 0.01 / 0.50 |
| m26-yk-100 | 1e-3 | ours (avx512) | 1.41e-06 | 2.67e-05 | 1.50e-6 | 3.09e-5 | 0.03 / 0.92 |
| m26-yk-100 | 1e-3 | FMM3D default | 3.94e-04 | 4.83e-03 | 3.98e-4 | 5.21e-3 | 2.09 / 91.80 |
| m26-yk-100 | 1e-3 | FMM3D fastker | 4.32e-04 | 5.06e-03 | 4.36e-4 | 5.52e-3 | 2.69 / 91.63 |
| m26-yk-100 | 1e-6 | ours (avx512) | 2.90e-12 | 1.69e-10 | 2.22e-9 | 3.33e-8 | 0.13 / 4.85 |
| m26-yk-100 | 1e-6 | FMM3D default | 8.16e-06 | 7.69e-05 | 7.35e-6 | 7.33e-5 | 66.59 / 805.41 |
| m26-yk-100 | 1e-6 | FMM3D fastker | 8.16e-06 | 7.69e-05 | 7.35e-6 | 7.33e-5 | 66.60 / 805.80 |
| m26-yk-100 | 1e-8 | ours (avx512) | 2.93e-12 | 1.71e-10 | 2.22e-9 | 3.33e-8 | 12.66 / 485.47 |
| m26-yk-100 | 1e-8 | FMM3D default | 1.30e-07 | 2.17e-06 | 9.26e-8 | 1.65e-6 | 427.41 / 6534.15 |
| m26-yk-100 | 1e-8 | FMM3D fastker | 1.30e-07 | 2.17e-06 | 9.26e-8 | 1.65e-6 | 427.41 / 6534.15 |
| m33-10 | 1e-3 | ours (avx512) | 9.30e-07 | 9.58e-06 | 9.37e-7 | 9.29e-6 | 0.01 / 0.12 |
| m33-10 | 1e-3 | FMM3D default | 1.75e-03 | 8.50e-03 | 1.72e-3 | 8.47e-3 | 13.85 / 43.61 |
| m33-10 | 1e-3 | FMM3D fastker | 1.72e-03 | 8.37e-03 | 1.72e-3 | 8.38e-3 | 14.51 / 46.26 |
| m33-10 | 1e-6 | ours (avx512) | 7.11e-11 | 4.33e-10 | 7.37e-11 | 4.44e-10 | 0.00 / 0.02 |
| m33-10 | 1e-6 | FMM3D default | 2.94e-07 | 1.89e-06 | 3.02e-7 | 1.89e-6 | 3.55 / 19.69 |
| m33-10 | 1e-6 | FMM3D fastker | 2.95e-07 | 1.86e-06 | 3.03e-7 | 1.85e-6 | 3.69 / 19.73 |
| m33-10 | 1e-8 | ours (avx512) | 1.12e-11 | 5.82e-11 | 1.15e-11 | 5.80e-11 | 0.03 / 0.22 |
| m33-10 | 1e-8 | FMM3D default | 9.91e-11 | 8.77e-10 | 1.07e-10 | 9.04e-10 | 0.25 / 1.86 |
| m33-10 | 1e-8 | FMM3D fastker | 9.91e-11 | 8.77e-10 | 1.07e-10 | 9.04e-10 | 0.25 / 1.86 |
| m33-5 | 1e-3 | ours (avx512) | 1.02e-06 | 7.02e-06 | 1.04e-6 | 6.85e-6 | 0.01 / 0.09 |
| m33-5 | 1e-3 | FMM3D default | 2.51e-03 | 9.30e-03 | 2.64e-3 | 9.46e-3 | 21.60 / 48.36 |
| m33-5 | 1e-3 | FMM3D fastker | 2.51e-03 | 9.26e-03 | 2.63e-3 | 9.42e-3 | 21.60 / 48.48 |
| m33-5 | 1e-6 | ours (avx512) | 1.76e-10 | 1.07e-09 | 1.67e-10 | 8.33e-10 | 0.00 / 0.02 |
| m33-5 | 1e-6 | FMM3D default | 2.13e-07 | 1.14e-06 | 2.14e-7 | 1.12e-6 | 2.45 / 11.31 |
| m33-5 | 1e-6 | FMM3D fastker | 1.81e-07 | 9.79e-07 | 1.80e-7 | 9.79e-7 | 2.16 / 10.78 |
| m33-5 | 1e-8 | ours (avx512) | 2.53e-11 | 8.43e-11 | 2.57e-11 | 8.47e-11 | 0.03 / 0.18 |
| m33-5 | 1e-8 | FMM3D default | 1.45e-10 | 9.54e-10 | 1.53e-10 | 9.89e-10 | 0.29 / 1.63 |
| m33-5 | 1e-8 | FMM3D fastker | 1.45e-10 | 9.54e-10 | 1.53e-10 | 9.89e-10 | 0.29 / 1.63 |

#### locust (NEON), the same rows

<details><summary>`accuracy`</summary>

| row | ε | code | φ | ∇φ | all φ | all ∇φ | worst box φ / ε, ∇φ / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| m26-yk-10 | 1e-3 | ours (neon) | 7.47e-07 | 2.07e-05 | 7.78e-7 | 2.08e-5 | 0.02 / 0.24 |
| m26-yk-10 | 1e-3 | FMM3D default | 4.53e-05 | 8.40e-04 | 4.95e-5 | 8.75e-4 | 0.61 / 6.29 |
| m26-yk-10 | 1e-3 | FMM3D fastker | 4.32e-05 | 7.96e-04 | 4.73e-5 | 8.30e-4 | 0.60 / 5.98 |
| m26-yk-10 | 1e-6 | ours (neon) | 3.96e-10 | 3.83e-08 | 5.21e-10 | 4.45e-8 | 0.02 / 2.10 |
| m26-yk-10 | 1e-6 | FMM3D default | 3.14e-08 | 1.42e-07 | 3.13e-8 | 1.54e-7 | 0.11 / 2.33 |
| m26-yk-10 | 1e-6 | FMM3D fastker | 1.74e-08 | 1.29e-07 | 1.74e-8 | 1.42e-7 | 0.09 / 2.34 |
| m26-yk-10 | 1e-8 | ours (neon) | 8.37e-13 | 3.89e-10 | 1.26e-12 | 5.20e-10 | 0.02 / 5.52 |
| m26-yk-10 | 1e-8 | FMM3D default | 6.09e-12 | 1.17e-10 | 6.19e-12 | 1.39e-10 | 0.01 / 0.50 |
| m26-yk-10 | 1e-8 | FMM3D fastker | 6.08e-12 | 1.17e-10 | 6.19e-12 | 1.39e-10 | 0.01 / 0.50 |
| m26-yk-100 | 1e-3 | ours (neon) | 1.50e-06 | 3.72e-05 | 1.62e-6 | 4.20e-5 | 0.03 / 0.93 |
| m26-yk-100 | 1e-3 | FMM3D default | 3.94e-04 | 4.83e-03 | 3.98e-4 | 5.21e-3 | 2.09 / 91.80 |
| m26-yk-100 | 1e-3 | FMM3D fastker | 4.32e-04 | 5.06e-03 | 4.36e-4 | 5.52e-3 | 2.69 / 91.63 |
| m26-yk-100 | 1e-6 | ours (neon) | 5.53e-10 | 6.74e-08 | 2.41e-9 | 1.33e-7 | 0.10 / 8.05 |
| m26-yk-100 | 1e-6 | FMM3D default | 8.16e-06 | 7.69e-05 | 7.35e-6 | 7.33e-5 | 66.59 / 805.41 |
| m26-yk-100 | 1e-6 | FMM3D fastker | 8.16e-06 | 7.69e-05 | 7.35e-6 | 7.33e-5 | 66.60 / 805.80 |
| m26-yk-100 | 1e-8 | ours (neon) | 2.93e-12 | 1.71e-10 | 2.22e-9 | 3.33e-8 | 12.66 / 485.47 |
| m26-yk-100 | 1e-8 | FMM3D default | 1.30e-07 | 2.17e-06 | 9.26e-8 | 1.65e-6 | 427.41 / 6534.15 |
| m26-yk-100 | 1e-8 | FMM3D fastker | 1.30e-07 | 2.17e-06 | 9.26e-8 | 1.65e-6 | 427.41 / 6534.15 |
| m33-10 | 1e-3 | ours (neon) | 1.06e-06 | 1.17e-05 | 1.04e-6 | 1.16e-5 | 0.01 / 0.14 |
| m33-10 | 1e-3 | FMM3D default | 1.75e-03 | 8.50e-03 | 1.72e-3 | 8.47e-3 | 13.85 / 43.61 |
| m33-10 | 1e-3 | FMM3D fastker | 1.72e-03 | 8.37e-03 | 1.72e-3 | 8.38e-3 | 14.51 / 46.26 |
| m33-10 | 1e-6 | ours (neon) | 7.87e-11 | 4.46e-10 | 7.92e-11 | 4.09e-10 | 0.00 / 0.01 |
| m33-10 | 1e-6 | FMM3D default | 2.94e-07 | 1.89e-06 | 3.02e-7 | 1.89e-6 | 3.55 / 19.69 |
| m33-10 | 1e-6 | FMM3D fastker | 2.95e-07 | 1.86e-06 | 3.03e-7 | 1.85e-6 | 3.69 / 19.73 |
| m33-10 | 1e-8 | ours (neon) | 1.40e-11 | 6.57e-11 | 1.46e-11 | 6.68e-11 | 0.02 / 0.22 |
| m33-10 | 1e-8 | FMM3D default | 9.91e-11 | 8.77e-10 | 1.07e-10 | 9.04e-10 | 0.25 / 1.86 |
| m33-10 | 1e-8 | FMM3D fastker | 9.91e-11 | 8.77e-10 | 1.07e-10 | 9.04e-10 | 0.25 / 1.86 |
| m33-5 | 1e-3 | ours (neon) | 1.11e-06 | 8.50e-06 | 1.11e-6 | 8.41e-6 | 0.01 / 0.10 |
| m33-5 | 1e-3 | FMM3D default | 2.51e-03 | 9.30e-03 | 2.64e-3 | 9.46e-3 | 21.60 / 48.36 |
| m33-5 | 1e-3 | FMM3D fastker | 2.51e-03 | 9.26e-03 | 2.63e-3 | 9.42e-3 | 21.60 / 48.48 |
| m33-5 | 1e-6 | ours (neon) | 1.79e-10 | 1.08e-09 | 1.69e-10 | 8.36e-10 | 0.00 / 0.02 |
| m33-5 | 1e-6 | FMM3D default | 2.13e-07 | 1.14e-06 | 2.14e-7 | 1.12e-6 | 2.45 / 11.31 |
| m33-5 | 1e-6 | FMM3D fastker | 1.81e-07 | 9.79e-07 | 1.80e-7 | 9.79e-7 | 2.16 / 10.78 |
| m33-5 | 1e-8 | ours (neon) | 2.59e-11 | 8.58e-11 | 2.63e-11 | 8.60e-11 | 0.03 / 0.18 |
| m33-5 | 1e-8 | FMM3D default | 1.45e-10 | 9.54e-10 | 1.53e-10 | 9.89e-10 | 0.29 / 1.63 |
| m33-5 | 1e-8 | FMM3D fastker | 1.45e-10 | 9.54e-10 | 1.53e-10 | 9.89e-10 | 0.29 / 1.63 |

</details>

#### The M6 (NEON, ours only, the box run against the direct sum)

| row | ε | here: §9.1 φ, ∇φ | here: the reference's targets φ, ∇φ | here: worst box / ε φ, ∇φ | there: samples φ, ∇φ | there: every target φ, ∇φ | there: worst box / ε φ, ∇φ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| m26-yk-10 | 1e-3 | 7.47e-07, 2.07e-05 | 8.10e-07, 2.20e-05 | 0.01, 0.25 | 7.46e-07, 2.02e-05 | 7.76e-7, 2.02e-5 | 0.02, 0.23 |
| m26-yk-10 | 1e-6 | 3.96e-10, 3.83e-08 | 7.35e-10, 5.52e-08 | 0.02, 2.16 | 3.88e-10, 2.33e-08 | 5.09e-10, 2.56e-8 | 0.02, 0.63 |
| m26-yk-10 | 1e-8 | 8.37e-13, 3.89e-10 | 1.53e-12, 6.25e-10 | 0.02, 5.68 | 1.08e-13, 4.46e-12 | 1.12e-13, 4.63e-12 | 0.00, 0.03 |
| m26-yk-100 | 1e-3 | 1.50e-06, 3.72e-05 | 1.61e-06, 4.14e-05 | 0.02, 0.99 | 1.41e-06, 2.67e-05 | 1.50e-6, 3.09e-5 | 0.03, 0.92 |
| m26-yk-100 | 1e-6 | 5.53e-10, 6.74e-08 | 9.91e-10, 1.49e-07 | 0.05, 8.69 | 2.90e-12, 1.69e-10 | 2.22e-9, 3.33e-8 | 0.13, 4.85 |
| m26-yk-100 | 1e-8 | 2.93e-12, 1.71e-10 | 3.01e-12, 2.20e-10 | 0.02, 1.79 | 2.93e-12, 1.71e-10 | 2.22e-9, 3.33e-8 | 12.66, 485.47 |
| m33-10 | 1e-3 | 1.06e-06, 1.17e-05 | 1.01e-06, 1.13e-05 | 0.01, 0.14 | 9.30e-07, 9.58e-06 | 9.37e-7, 9.29e-6 | 0.01, 0.12 |
| m33-10 | 1e-6 | 7.87e-11, 4.46e-10 | 8.51e-11, 4.75e-10 | 0.00, 0.01 | 7.11e-11, 4.33e-10 | 7.37e-11, 4.44e-10 | 0.00, 0.02 |
| m33-10 | 1e-8 | 1.40e-11, 6.57e-11 | 1.42e-11, 6.84e-11 | 0.02, 0.22 | 1.12e-11, 5.82e-11 | 1.15e-11, 5.80e-11 | 0.03, 0.22 |
| m33-5 | 1e-3 | 1.11e-06, 8.50e-06 | 1.09e-06, 8.09e-06 | 0.01, 0.10 | 1.02e-06, 7.02e-06 | 1.04e-6, 6.85e-6 | 0.01, 0.09 |
| m33-5 | 1e-6 | 1.79e-10, 1.08e-09 | 1.88e-10, 9.72e-10 | 0.00, 0.02 | 1.76e-10, 1.07e-09 | 1.67e-10, 8.33e-10 | 0.00, 0.02 |
| m33-5 | 1e-8 | 2.59e-11, 8.58e-11 | 2.65e-11, 8.82e-11 | 0.03, 0.18 | 2.53e-11, 8.43e-11 | 2.57e-11, 8.47e-11 | 0.03, 0.18 |

### 10.3 B14's and B15's sphere rows after group G (its Also)

The rows rerun at `main` aedbc585, the empty-box rule Laplace's default (#426): the sphere's build at p = 8 falls from 1.82 s
to 0.37 s on Kathleen (0.54 → 0.15 s on locust) and at p = 12 from 0.66 to 0.25 s (0.21 → 0.12 s), the evaluation unchanged
(0.19 s); ours ÷ `lfmm3d` now 0.17–0.32 (`default`) and 0.46–0.54 (`fastker`) on Kathleen, 0.19–0.34 and 0.30–0.56 on
locust, at both p. B15 under Batched unchanged (0.95–1.20×, the errors bit for bit with d1's).

#### Kathleen

| row | p | build | ours φ, ∇φ | FMM3D eps: φ, ∇φ | ours build s | ours evaluate s | FMM3D call s | tree s | (build + evaluate) ÷ call | evaluate ÷ (call − tree) | 8 vectors: ours ÷ FMM3D | one thread: (build + evaluate) ÷ call |
| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| b14-sphere | 8 | default | 9.769e-6, 3.425e-7 | 2e-3: 1.885e-5, 3.845e-7 | 0.373 | 0.194 | 1.797 | 0.222 | 0.32 | 0.12 | 0.23 | 0.36 |
| b14-sphere | 12 | default | 3.430e-7, 1.054e-8 | 2e-4: 4.170e-8, 1.379e-9 | 0.251 | 0.193 | 2.158 | 0.202 | 0.21 | 0.10 | 0.18 | 0.18 |
| b14-sphere | 8 | fastker | 9.769e-6, 3.425e-7 | 2e-3: 1.808e-5, 2.909e-7 | 0.373 | 0.194 | 1.117 | 0.205 | 0.51 | 0.21 | 0.49 | 0.75 |
| b14-sphere | 12 | fastker | 3.430e-7, 1.054e-8 | 2e-4: 3.691e-8, 6.028e-10 | 0.251 | 0.193 | 0.848 | 0.169 | 0.52 | 0.28 | 0.56 | 0.45 |
| b15-const | 8 | default | 4.465e-7, 1.348e-6 | 2e-3: 3.844e-6, 1.530e-6 | 0.369 | 0.194 | 1.831 | 0.226 | 0.31 | 0.12 | 0.23 | 0.36 |
| b15-const | 12 | default | 1.189e-8, 3.958e-8 | 2e-5: 7.571e-9, 1.836e-9 | 0.250 | 0.193 | 2.570 | 0.202 | 0.17 | 0.08 | 0.15 | 0.15 |
| b15-const | 8 | fastker | 4.465e-7, 1.348e-6 | 5e-3: 3.835e-6, 1.519e-6 | 0.369 | 0.194 | 1.045 | 0.198 | 0.54 | 0.23 | 0.57 | 0.87 |
| b15-const | 12 | fastker | 1.189e-8, 3.958e-8 | 2e-5: 7.258e-9, 1.443e-9 | 0.250 | 0.193 | 0.970 | 0.166 | 0.46 | 0.24 | 0.47 | 0.37 |
B15: ours' errors at the 1,000 samples (8 vectors' RMS, `scaling`), the default (Auto → PlaneWave) beside Batched (T9's strategy), and their ratio:
| row | p | split | default φ, ∇φ | Batched φ, ∇φ | default ÷ Batched φ, ∇φ |
| --- | ---: | --- | --- | --- | --- |
| b15-const | 12 | 4x10 | 1.189e-08, 3.958e-08 | 9.873e-09, 3.984e-08 | 1.20, 0.99 |
| b15-const | 8 | 4x10 | 4.465e-07, 1.348e-06 | 4.704e-07, 1.349e-06 | 0.95, 1.00 |

#### locust

| row | p | build | ours φ, ∇φ | FMM3D eps: φ, ∇φ | ours build s | ours evaluate s | FMM3D call s | tree s | (build + evaluate) ÷ call | evaluate ÷ (call − tree) | 8 vectors: ours ÷ FMM3D | one thread: (build + evaluate) ÷ call |
| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| b14-sphere | 8 | default | 9.769e-6, 3.425e-7 | 2e-3: 1.885e-5, 3.845e-7 | 0.151 | 0.093639 | 0.726 | 0.139 | 0.34 | 0.16 | 0.24 | 0.37 |
| b14-sphere | 12 | default | 3.430e-7, 1.054e-8 | 2e-4: 4.170e-8, 1.379e-9 | 0.117 | 0.093602 | 0.945 | 0.137 | 0.22 | 0.12 | 0.16 | 0.21 |
| b14-sphere | 8 | fastker | 9.769e-6, 3.425e-7 | 2e-3: 1.808e-5, 2.909e-7 | 0.151 | 0.093639 | 0.471 | 0.130 | 0.52 | 0.27 | 0.48 | 0.41 |
| b14-sphere | 12 | fastker | 3.430e-7, 1.054e-8 | 2e-4: 3.691e-8, 6.028e-10 | 0.117 | 0.093602 | 0.663 | 0.114 | 0.32 | 0.17 | 0.35 | 0.19 |
| b15-const | 8 | default | 4.465e-7, 1.348e-6 | 2e-3: 3.844e-6, 1.530e-6 | 0.151 | 0.093555 | 0.725 | 0.139 | 0.34 | 0.16 | 0.24 | 0.37 |
| b15-const | 12 | default | 1.189e-8, 3.958e-8 | 2e-5: 7.571e-9, 1.836e-9 | 0.119 | 0.093175 | 1.093 | 0.135 | 0.19 | 0.10 | 0.14 | 0.18 |
| b15-const | 8 | fastker | 4.465e-7, 1.348e-6 | 5e-3: 3.835e-6, 1.519e-6 | 0.151 | 0.093555 | 0.438 | 0.131 | 0.56 | 0.30 | 0.51 | 0.45 |
| b15-const | 12 | fastker | 1.189e-8, 3.958e-8 | 2e-5: 7.258e-9, 1.443e-9 | 0.119 | 0.093175 | 0.709 | 0.113 | 0.30 | 0.16 | 0.32 | 0.18 |
B15: ours' errors at the 1,000 samples (8 vectors' RMS, `scaling`), the default (Auto → PlaneWave) beside Batched (T9's strategy), and their ratio:
| row | p | split | default φ, ∇φ | Batched φ, ∇φ | default ÷ Batched φ, ∇φ |
| --- | ---: | --- | --- | --- | --- |
| b15-const | 12 | 8x9 | 1.189e-08, 3.958e-08 | 9.873e-09, 3.984e-08 | 1.20, 0.99 |
| b15-const | 8 | 8x9 | 4.465e-07, 1.348e-06 | 4.704e-07, 1.349e-06 | 0.95, 1.00 |

### 10.4 CH6.1i: the waves' rule near Laplace

`tools/helmholtz/tasks/ch6-1i-runs.sh fmm scan` (accuracy only; Kathleen 693933, AVX-512; the M6, NEON): W1 and W4's clusters
at N = 10⁵, real kD and Yukawa κD at 0.01, 0.1 and 1, ε 10⁻³ to 10⁻⁶, Rotation beside the waves by the rule (iprec 2 at the
level's degree at ε ≥ 10⁻⁶), the library's defaults otherwise (group D's: Yukawa's waves halved); the level scan at 10⁻⁶
(each wave level alone at iprec 1, 2, 3, the rest Rotation). **By the plan's reading the rule is kept**: every case within
0.5 ε (at most 0.216 ε on Kathleen, 0.264 ε on NEON) and within 1.25× Rotation's (at most **1.138×** on Kathleen, 1.112×
on NEON; CH2.1d2b's 1.107–1.156 before group D). The scan puts the excess on the deepest wave level (level 7 of the
clusters, level 4 or 5 of W1): 1.07–1.12× Rotation's ∇φ at iprec 2 on Kathleen, and iprec 3 there no better (1.13–1.15×
on Kathleen, 1.05–1.10× on NEON): the waves' truncation of a degree-p multipole (CH6.1f's finding), not the quadrature's
precision, so no iprec change helps and none is proposed. The pair chain was not rerun (the plan: CH6.1e set this rule on
the level scan; the chain is CH6.1f's study below 10⁻⁶), a deviation from the H6 gate's "both measures", recorded.

<details><summary>Kathleen: the rule against Rotation (`fmm`)</summary>

| case | kD | ε | Rotation φ, ∇φ | rule φ, ∇φ | rule ÷ Rotation φ, ∇φ | rule ÷ ε (max) | waves |
| --- | --- | --- | --- | --- | --- | ---: | --- |
| clusters-real | 0.01 | 1e-3 | 4.48e-05, 6.11e-05 | 4.48e-05, 6.11e-05 | 1.000, 1.000 | 0.061 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 0.01 | 1e-4 | 7.25e-06, 1.14e-05 | 7.25e-06, 1.15e-05 | 1.000, 1.009 | 0.115 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 0.01 | 1e-5 | 7.05e-07, 1.34e-06 | 7.08e-07, 1.36e-06 | 1.004, 1.015 | 0.136 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 0.01 | 1e-6 | 6.85e-08, 1.89e-07 | 7.17e-08, 2.09e-07 | 1.047, 1.106 | 0.209 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 0.1 | 1e-3 | 4.48e-05, 6.11e-05 | 4.48e-05, 6.11e-05 | 1.000, 1.000 | 0.061 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 0.1 | 1e-4 | 7.25e-06, 1.14e-05 | 7.25e-06, 1.15e-05 | 1.000, 1.009 | 0.115 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 0.1 | 1e-5 | 7.05e-07, 1.34e-06 | 7.08e-07, 1.36e-06 | 1.004, 1.015 | 0.136 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 0.1 | 1e-6 | 6.85e-08, 1.89e-07 | 7.18e-08, 2.09e-07 | 1.048, 1.106 | 0.209 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 1 | 1e-3 | 4.48e-05, 6.11e-05 | 4.48e-05, 6.11e-05 | 1.000, 1.000 | 0.061 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 1 | 1e-4 | 7.25e-06, 1.14e-05 | 7.25e-06, 1.15e-05 | 1.000, 1.009 | 0.115 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 1 | 1e-5 | 7.06e-07, 1.34e-06 | 7.08e-07, 1.36e-06 | 1.003, 1.015 | 0.136 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-real | 1 | 1e-6 | 6.85e-08, 1.89e-07 | 7.20e-08, 2.09e-07 | 1.051, 1.106 | 0.209 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-0.01 | 0 + 0.01i | 1e-3 | 5.49e-05, 5.90e-05 | 5.48e-05, 5.90e-05 | 0.998, 1.000 | 0.059 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-0.01 | 0 + 0.01i | 1e-4 | 8.71e-06, 1.15e-05 | 8.67e-06, 1.14e-05 | 0.995, 0.991 | 0.114 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-0.01 | 0 + 0.01i | 1e-5 | 7.60e-07, 1.14e-06 | 7.61e-07, 1.16e-06 | 1.001, 1.018 | 0.116 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-0.01 | 0 + 0.01i | 1e-6 | 8.48e-08, 1.96e-07 | 8.73e-08, 2.16e-07 | 1.029, 1.102 | 0.216 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-0.1 | 0 + 0.1i | 1e-3 | 5.50e-05, 5.90e-05 | 5.49e-05, 5.90e-05 | 0.998, 1.000 | 0.059 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-0.1 | 0 + 0.1i | 1e-4 | 8.72e-06, 1.15e-05 | 8.68e-06, 1.14e-05 | 0.995, 0.991 | 0.114 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-0.1 | 0 + 0.1i | 1e-5 | 7.61e-07, 1.14e-06 | 7.62e-07, 1.16e-06 | 1.001, 1.018 | 0.116 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-0.1 | 0 + 0.1i | 1e-6 | 8.49e-08, 1.96e-07 | 8.75e-08, 2.16e-07 | 1.031, 1.102 | 0.216 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-1 | 0 + 1i | 1e-3 | 5.58e-05, 5.90e-05 | 5.57e-05, 5.90e-05 | 0.998, 1.000 | 0.059 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-1 | 0 + 1i | 1e-4 | 8.85e-06, 1.15e-05 | 8.81e-06, 1.14e-05 | 0.995, 0.991 | 0.114 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-1 | 0 + 1i | 1e-5 | 7.72e-07, 1.14e-06 | 7.74e-07, 1.16e-06 | 1.003, 1.018 | 0.116 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| clusters-yukawa-1 | 0 + 1i | 1e-6 | 8.62e-08, 1.96e-07 | 8.89e-08, 2.16e-07 | 1.031, 1.102 | 0.216 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2 |
| w1-real | 0.01 | 1e-3 | 2.76e-05, 4.32e-05 | 2.77e-05, 4.43e-05 | 1.004, 1.025 | 0.044 | 2:i2,3:i2,4:i2 |
| w1-real | 0.01 | 1e-4 | 4.72e-06, 7.62e-06 | 4.79e-06, 8.03e-06 | 1.015, 1.054 | 0.080 | 2:i2,3:i2,4:i2 |
| w1-real | 0.01 | 1e-5 | 4.04e-07, 6.67e-07 | 4.13e-07, 7.59e-07 | 1.022, 1.138 | 0.076 | 2:i2,3:i2,4:i2 |
| w1-real | 0.01 | 1e-6 | 4.56e-08, 8.38e-08 | 4.64e-08, 8.88e-08 | 1.018, 1.060 | 0.089 | 2:i2,3:i2,4:i2 |
| w1-real | 0.1 | 1e-3 | 2.76e-05, 4.32e-05 | 2.77e-05, 4.43e-05 | 1.004, 1.025 | 0.044 | 2:i2,3:i2,4:i2 |
| w1-real | 0.1 | 1e-4 | 4.72e-06, 7.62e-06 | 4.79e-06, 8.03e-06 | 1.015, 1.054 | 0.080 | 2:i2,3:i2,4:i2 |
| w1-real | 0.1 | 1e-5 | 4.04e-07, 6.67e-07 | 4.14e-07, 7.59e-07 | 1.025, 1.138 | 0.076 | 2:i2,3:i2,4:i2 |
| w1-real | 0.1 | 1e-6 | 4.56e-08, 8.38e-08 | 4.74e-08, 8.89e-08 | 1.039, 1.061 | 0.089 | 2:i2,3:i2,4:i2 |
| w1-real | 1 | 1e-3 | 2.75e-05, 4.32e-05 | 2.76e-05, 4.43e-05 | 1.004, 1.025 | 0.044 | 2:i2,3:i2,4:i2 |
| w1-real | 1 | 1e-4 | 4.71e-06, 7.63e-06 | 4.77e-06, 8.04e-06 | 1.013, 1.054 | 0.080 | 2:i2,3:i2,4:i2 |
| w1-real | 1 | 1e-5 | 4.03e-07, 6.67e-07 | 4.11e-07, 7.59e-07 | 1.020, 1.138 | 0.076 | 2:i2,3:i2,4:i2 |
| w1-real | 1 | 1e-6 | 4.54e-08, 8.38e-08 | 4.63e-08, 8.98e-08 | 1.020, 1.072 | 0.090 | 2:i2,3:i2,4:i2 |
| w1-yukawa-0.01 | 0 + 0.01i | 1e-3 | 2.56e-05, 4.33e-05 | 2.55e-05, 4.41e-05 | 0.996, 1.018 | 0.044 | 2:i2,3:i2,4:i2 |
| w1-yukawa-0.01 | 0 + 0.01i | 1e-4 | 4.28e-06, 7.51e-06 | 4.41e-06, 7.95e-06 | 1.030, 1.059 | 0.080 | 2:i2,3:i2,4:i2 |
| w1-yukawa-0.01 | 0 + 0.01i | 1e-5 | 3.71e-07, 6.71e-07 | 3.78e-07, 7.54e-07 | 1.019, 1.124 | 0.075 | 2:i2,3:i2,4:i2 |
| w1-yukawa-0.01 | 0 + 0.01i | 1e-6 | 4.02e-08, 8.04e-08 | 4.17e-08, 8.78e-08 | 1.037, 1.092 | 0.088 | 2:i2,3:i2,4:i2 |
| w1-yukawa-0.1 | 0 + 0.1i | 1e-3 | 2.59e-05, 4.33e-05 | 2.58e-05, 4.40e-05 | 0.996, 1.016 | 0.044 | 2:i2,3:i2,4:i2 |
| w1-yukawa-0.1 | 0 + 0.1i | 1e-4 | 4.33e-06, 7.51e-06 | 4.46e-06, 7.95e-06 | 1.030, 1.059 | 0.080 | 2:i2,3:i2,4:i2 |
| w1-yukawa-0.1 | 0 + 0.1i | 1e-5 | 3.76e-07, 6.71e-07 | 3.83e-07, 7.54e-07 | 1.019, 1.124 | 0.075 | 2:i2,3:i2,4:i2 |
| w1-yukawa-0.1 | 0 + 0.1i | 1e-6 | 4.06e-08, 8.04e-08 | 4.22e-08, 8.78e-08 | 1.039, 1.092 | 0.088 | 2:i2,3:i2,4:i2 |
| w1-yukawa-1 | 0 + 1i | 1e-3 | 2.81e-05, 4.33e-05 | 2.80e-05, 4.40e-05 | 0.996, 1.016 | 0.044 | 2:i2,3:i2,4:i2 |
| w1-yukawa-1 | 0 + 1i | 1e-4 | 4.70e-06, 7.50e-06 | 4.85e-06, 7.95e-06 | 1.032, 1.060 | 0.080 | 2:i2,3:i2,4:i2 |
| w1-yukawa-1 | 0 + 1i | 1e-5 | 4.09e-07, 6.70e-07 | 4.15e-07, 7.54e-07 | 1.015, 1.125 | 0.075 | 2:i2,3:i2,4:i2 |
| w1-yukawa-1 | 0 + 1i | 1e-6 | 4.42e-08, 8.03e-08 | 4.81e-08, 8.75e-08 | 1.088, 1.090 | 0.087 | 2:i2,3:i2,4:i2 |
Worst ratio 1.138 (w1-real kD 1 ε 1e-5); worst error 0.216 ε (clusters-yukawa-0.01 kD 0 + 0.01i ε 1e-6); 48 cases.

</details>

<details><summary>Kathleen: the level scan at 10⁻⁶ (`scan`)</summary>

| case | kD | level | iprec 1 ÷ Rotation (φ, ∇φ) | iprec 2 | iprec 3 |
| --- | --- | ---: | --- | --- | --- |
| clusters-real | 0.01 | 2 | 24.964, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 0.01 | 3 | 1.460, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 0.01 | 4 | 15.620, 1.037 | 0.999, 1.000 | 1.000, 1.000 |
| clusters-real | 0.01 | 5 | 61.606, 2.487 | 0.994, 0.995 | 1.000, 1.000 |
| clusters-real | 0.01 | 6 | 138.540, 8.677 | 0.978, 0.984 | 1.003, 1.000 |
| clusters-real | 0.01 | 7 | 202.920, 19.153 | 1.070, 1.122 | 1.060, 1.153 |
| clusters-real | 0.1 | 2 | 26.131, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 0.1 | 3 | 1.474, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 0.1 | 4 | 15.620, 1.037 | 0.999, 1.000 | 1.000, 1.000 |
| clusters-real | 0.1 | 5 | 61.898, 2.487 | 0.994, 0.995 | 1.000, 1.000 |
| clusters-real | 0.1 | 6 | 138.686, 8.677 | 0.978, 0.984 | 1.003, 1.000 |
| clusters-real | 0.1 | 7 | 202.920, 19.153 | 1.070, 1.122 | 1.060, 1.153 |
| clusters-real | 1 | 2 | 28.467, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 1 | 3 | 1.391, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 1 | 4 | 11.036, 1.037 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 1 | 5 | 64.380, 2.487 | 0.997, 0.995 | 1.001, 1.000 |
| clusters-real | 1 | 6 | 141.898, 8.677 | 0.980, 0.984 | 1.004, 1.000 |
| clusters-real | 1 | 7 | 204.380, 19.153 | 1.072, 1.122 | 1.060, 1.153 |
| clusters-yukawa-0.01 | 0 + 0.01i | 2 | 32.075, 1.000 | 1.001, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 3 | 1.639, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 4 | 13.915, 1.031 | 0.998, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 5 | 60.731, 2.332 | 0.995, 0.995 | 1.001, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 6 | 129.717, 7.857 | 1.001, 0.980 | 1.009, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 7 | 174.528, 15.867 | 1.031, 1.117 | 1.024, 1.133 |
| clusters-yukawa-0.1 | 0 + 0.1i | 2 | 29.800, 1.000 | 1.001, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 3 | 1.625, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 4 | 13.899, 1.031 | 0.999, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 5 | 60.424, 2.327 | 0.995, 0.995 | 1.001, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 6 | 129.564, 7.806 | 1.002, 0.980 | 1.011, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 7 | 174.323, 15.867 | 1.032, 1.117 | 1.025, 1.133 |
| clusters-yukawa-1 | 0 + 1i | 2 | 20.766, 1.000 | 1.002, 1.000 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 3 | 3.515, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 4 | 14.269, 1.031 | 0.999, 1.000 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 5 | 56.613, 2.281 | 0.995, 0.995 | 1.001, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 6 | 126.450, 7.704 | 1.002, 0.980 | 1.009, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 7 | 171.694, 15.663 | 1.031, 1.117 | 1.023, 1.133 |
| w1-real | 0.01 | 2 | 263.158, 10.871 | 1.004, 0.996 | 1.000, 1.000 |
| w1-real | 0.01 | 3 | 333.333, 21.480 | 1.004, 0.989 | 1.000, 1.005 |
| w1-real | 0.01 | 4 | 254.386, 39.499 | 1.018, 1.074 | 1.015, 1.128 |
| w1-real | 0.1 | 2 | 241.228, 9.988 | 1.018, 0.996 | 1.000, 1.000 |
| w1-real | 0.1 | 3 | 337.719, 21.599 | 1.013, 0.989 | 1.002, 1.005 |
| w1-real | 0.1 | 4 | 254.386, 39.499 | 1.020, 1.074 | 1.015, 1.128 |
| w1-real | 1 | 2 | 220.044, 8.067 | 1.004, 0.998 | 1.000, 1.000 |
| w1-real | 1 | 3 | 314.978, 24.821 | 0.991, 0.992 | 1.002, 1.006 |
| w1-real | 1 | 4 | 248.899, 38.902 | 1.022, 1.082 | 1.015, 1.129 |
| w1-yukawa-0.01 | 0 + 0.01i | 2 | 303.483, 12.935 | 1.005, 0.996 | 1.000, 1.000 |
| w1-yukawa-0.01 | 0 + 0.01i | 3 | 388.060, 24.627 | 1.012, 0.995 | 0.998, 1.006 |
| w1-yukawa-0.01 | 0 + 0.01i | 4 | 251.244, 39.179 | 1.030, 1.101 | 1.017, 1.129 |
| w1-yukawa-0.1 | 0 + 0.1i | 2 | 285.714, 12.102 | 1.007, 0.996 | 1.000, 1.000 |
| w1-yukawa-0.1 | 0 + 0.1i | 3 | 369.458, 23.756 | 1.012, 0.995 | 0.998, 1.006 |
| w1-yukawa-0.1 | 0 + 0.1i | 4 | 246.305, 38.557 | 1.030, 1.101 | 1.017, 1.129 |
| w1-yukawa-1 | 0 + 1i | 2 | 312.217, 12.702 | 1.016, 0.994 | 1.000, 1.000 |
| w1-yukawa-1 | 0 + 1i | 3 | 500.000, 44.832 | 1.061, 0.995 | 0.998, 1.007 |
| w1-yukawa-1 | 0 + 1i | 4 | 337.104, 65.504 | 1.034, 1.103 | 1.018, 1.131 |

</details>

<details><summary>NEON (the M6): the rule against Rotation</summary>

| case | kD | ε | Rotation φ, ∇φ | rule φ, ∇φ | rule ÷ Rotation φ, ∇φ | rule ÷ ε (max) | waves |
| --- | --- | --- | --- | --- | --- | ---: | --- |
| clusters-real | 0.01 | 1e-3 | 4.66e-05, 6.79e-05 | 4.66e-05, 6.80e-05 | 1.000, 1.001 | 0.068 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 0.01 | 1e-4 | 7.52e-06, 1.28e-05 | 7.55e-06, 1.28e-05 | 1.004, 1.000 | 0.128 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 0.01 | 1e-5 | 7.17e-07, 1.38e-06 | 7.14e-07, 1.38e-06 | 0.996, 1.000 | 0.138 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 0.01 | 1e-6 | 7.77e-08, 2.41e-07 | 7.78e-08, 2.35e-07 | 1.001, 0.975 | 0.235 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 0.1 | 1e-3 | 4.66e-05, 6.79e-05 | 4.66e-05, 6.80e-05 | 1.000, 1.001 | 0.068 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 0.1 | 1e-4 | 7.52e-06, 1.28e-05 | 7.55e-06, 1.28e-05 | 1.004, 1.000 | 0.128 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 0.1 | 1e-5 | 7.17e-07, 1.38e-06 | 7.14e-07, 1.38e-06 | 0.996, 1.000 | 0.138 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 0.1 | 1e-6 | 7.77e-08, 2.41e-07 | 7.78e-08, 2.35e-07 | 1.001, 0.975 | 0.235 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 1 | 1e-3 | 4.66e-05, 6.79e-05 | 4.66e-05, 6.80e-05 | 1.000, 1.001 | 0.068 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 1 | 1e-4 | 7.53e-06, 1.28e-05 | 7.55e-06, 1.28e-05 | 1.003, 1.000 | 0.128 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 1 | 1e-5 | 7.17e-07, 1.38e-06 | 7.15e-07, 1.38e-06 | 0.997, 1.000 | 0.138 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-real | 1 | 1e-6 | 7.78e-08, 2.41e-07 | 7.80e-08, 2.35e-07 | 1.003, 0.975 | 0.235 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-0.01 | 0 + 0.01i | 1e-3 | 5.65e-05, 6.56e-05 | 5.66e-05, 6.56e-05 | 1.002, 1.000 | 0.066 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-0.01 | 0 + 0.01i | 1e-4 | 9.30e-06, 1.28e-05 | 9.33e-06, 1.28e-05 | 1.003, 1.000 | 0.128 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-0.01 | 0 + 0.01i | 1e-5 | 7.61e-07, 1.14e-06 | 7.62e-07, 1.16e-06 | 1.001, 1.018 | 0.116 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-0.01 | 0 + 0.01i | 1e-6 | 1.05e-07, 2.74e-07 | 1.05e-07, 2.64e-07 | 1.000, 0.964 | 0.264 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-0.1 | 0 + 0.1i | 1e-3 | 5.66e-05, 6.56e-05 | 5.67e-05, 6.56e-05 | 1.002, 1.000 | 0.066 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-0.1 | 0 + 0.1i | 1e-4 | 9.32e-06, 1.28e-05 | 9.34e-06, 1.28e-05 | 1.002, 1.000 | 0.128 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-0.1 | 0 + 0.1i | 1e-5 | 7.63e-07, 1.14e-06 | 7.64e-07, 1.16e-06 | 1.001, 1.018 | 0.116 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-0.1 | 0 + 0.1i | 1e-6 | 1.05e-07, 2.74e-07 | 1.05e-07, 2.64e-07 | 1.000, 0.964 | 0.264 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-1 | 0 + 1i | 1e-3 | 5.75e-05, 6.56e-05 | 5.75e-05, 6.56e-05 | 1.000, 1.000 | 0.066 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-1 | 0 + 1i | 1e-4 | 9.46e-06, 1.28e-05 | 9.48e-06, 1.28e-05 | 1.002, 1.000 | 0.128 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-1 | 0 + 1i | 1e-5 | 7.74e-07, 1.14e-06 | 7.75e-07, 1.16e-06 | 1.001, 1.018 | 0.116 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| clusters-yukawa-1 | 0 + 1i | 1e-6 | 1.06e-07, 2.74e-07 | 1.07e-07, 2.64e-07 | 1.009, 0.964 | 0.264 | 2:i2,3:i2,4:i2,5:i2,6:i2,7:i2,8:i2 |
| w1-real | 0.01 | 1e-3 | 2.96e-05, 6.12e-05 | 2.98e-05, 6.40e-05 | 1.007, 1.046 | 0.064 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 0.01 | 1e-4 | 4.99e-06, 1.05e-05 | 5.07e-06, 1.10e-05 | 1.016, 1.048 | 0.110 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 0.01 | 1e-5 | 4.24e-07, 9.63e-07 | 4.35e-07, 1.06e-06 | 1.026, 1.101 | 0.106 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 0.01 | 1e-6 | 4.69e-08, 1.07e-07 | 4.80e-08, 1.18e-07 | 1.023, 1.103 | 0.118 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 0.1 | 1e-3 | 2.96e-05, 6.12e-05 | 2.98e-05, 6.40e-05 | 1.007, 1.046 | 0.064 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 0.1 | 1e-4 | 4.99e-06, 1.05e-05 | 5.07e-06, 1.10e-05 | 1.016, 1.048 | 0.110 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 0.1 | 1e-5 | 4.24e-07, 9.63e-07 | 4.35e-07, 1.06e-06 | 1.026, 1.101 | 0.106 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 0.1 | 1e-6 | 4.69e-08, 1.07e-07 | 4.91e-08, 1.18e-07 | 1.047, 1.103 | 0.118 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 1 | 1e-3 | 2.95e-05, 6.12e-05 | 2.97e-05, 6.41e-05 | 1.007, 1.047 | 0.064 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 1 | 1e-4 | 4.98e-06, 1.05e-05 | 5.05e-06, 1.10e-05 | 1.014, 1.048 | 0.110 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 1 | 1e-5 | 4.23e-07, 9.63e-07 | 4.33e-07, 1.06e-06 | 1.024, 1.101 | 0.106 | 2:i2,3:i2,4:i2,5:i2 |
| w1-real | 1 | 1e-6 | 4.68e-08, 1.07e-07 | 4.85e-08, 1.19e-07 | 1.036, 1.112 | 0.119 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-0.01 | 0 + 0.01i | 1e-3 | 2.74e-05, 5.88e-05 | 2.75e-05, 6.02e-05 | 1.004, 1.024 | 0.060 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-0.01 | 0 + 0.01i | 1e-4 | 4.56e-06, 1.04e-05 | 4.62e-06, 1.08e-05 | 1.013, 1.038 | 0.108 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-0.01 | 0 + 0.01i | 1e-5 | 3.88e-07, 9.55e-07 | 3.99e-07, 1.05e-06 | 1.028, 1.099 | 0.105 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-0.01 | 0 + 0.01i | 1e-6 | 4.12e-08, 1.06e-07 | 4.32e-08, 1.15e-07 | 1.049, 1.085 | 0.115 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-0.1 | 0 + 0.1i | 1e-3 | 2.77e-05, 5.88e-05 | 2.78e-05, 6.02e-05 | 1.004, 1.024 | 0.060 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-0.1 | 0 + 0.1i | 1e-4 | 4.61e-06, 1.04e-05 | 4.67e-06, 1.08e-05 | 1.013, 1.038 | 0.108 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-0.1 | 0 + 0.1i | 1e-5 | 3.92e-07, 9.55e-07 | 4.03e-07, 1.05e-06 | 1.028, 1.099 | 0.105 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-0.1 | 0 + 0.1i | 1e-6 | 4.17e-08, 1.06e-07 | 4.37e-08, 1.15e-07 | 1.048, 1.085 | 0.115 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-1 | 0 + 1i | 1e-3 | 3.02e-05, 5.88e-05 | 3.02e-05, 6.01e-05 | 1.000, 1.022 | 0.060 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-1 | 0 + 1i | 1e-4 | 5.02e-06, 1.04e-05 | 5.08e-06, 1.08e-05 | 1.012, 1.038 | 0.108 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-1 | 0 + 1i | 1e-5 | 4.27e-07, 9.54e-07 | 4.38e-07, 1.05e-06 | 1.026, 1.101 | 0.105 | 2:i2,3:i2,4:i2,5:i2 |
| w1-yukawa-1 | 0 + 1i | 1e-6 | 4.54e-08, 1.06e-07 | 4.95e-08, 1.15e-07 | 1.090, 1.085 | 0.115 | 2:i2,3:i2,4:i2,5:i2 |
Worst ratio 1.112 (w1-real kD 1 ε 1e-6); worst error 0.264 ε (clusters-yukawa-0.01 kD 0 + 0.01i ε 1e-6); 48 cases.

</details>

<details><summary>NEON (the M6): the level scan at 10⁻⁶</summary>

| case | kD | level | iprec 1 ÷ Rotation (φ, ∇φ) | iprec 2 | iprec 3 |
| --- | --- | ---: | --- | --- | --- |
| clusters-real | 0.01 | 2 | 22.008, 1.004 | 1.001, 1.000 | 1.000, 1.000 |
| clusters-real | 0.01 | 3 | 1.364, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 0.01 | 4 | 13.771, 1.025 | 0.999, 1.000 | 1.000, 1.000 |
| clusters-real | 0.01 | 5 | 54.311, 2.050 | 0.996, 1.000 | 1.000, 1.000 |
| clusters-real | 0.01 | 6 | 122.780, 6.888 | 0.982, 0.992 | 1.001, 1.000 |
| clusters-real | 0.01 | 7 | 207.207, 17.220 | 1.021, 0.988 | 1.004, 1.012 |
| clusters-real | 0.01 | 8 | 17.632, 3.191 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 0.1 | 2 | 23.037, 1.004 | 1.001, 1.000 | 1.000, 1.000 |
| clusters-real | 0.1 | 3 | 1.377, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 0.1 | 4 | 13.900, 1.025 | 0.999, 1.000 | 1.000, 1.000 |
| clusters-real | 0.1 | 5 | 54.569, 2.050 | 0.996, 1.000 | 1.000, 1.000 |
| clusters-real | 0.1 | 6 | 122.909, 6.888 | 0.982, 0.992 | 1.003, 1.000 |
| clusters-real | 0.1 | 7 | 207.207, 17.220 | 1.021, 0.988 | 1.004, 1.012 |
| clusters-real | 0.1 | 8 | 17.632, 3.187 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 1 | 2 | 25.193, 1.004 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 1 | 3 | 1.311, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-real | 1 | 4 | 9.730, 1.025 | 0.999, 1.000 | 1.000, 1.000 |
| clusters-real | 1 | 5 | 56.684, 2.050 | 0.997, 1.000 | 1.000, 1.000 |
| clusters-real | 1 | 6 | 125.578, 6.888 | 0.982, 0.992 | 1.001, 1.000 |
| clusters-real | 1 | 7 | 208.226, 17.220 | 1.021, 0.988 | 1.004, 1.012 |
| clusters-real | 1 | 8 | 17.738, 3.187 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 2 | 25.905, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 3 | 1.438, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 4 | 11.333, 1.018 | 0.990, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 5 | 49.048, 1.814 | 0.990, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 6 | 106.667, 5.730 | 0.990, 0.989 | 1.000, 1.000 |
| clusters-yukawa-0.01 | 0 + 0.01i | 7 | 177.143, 13.686 | 1.010, 0.971 | 1.000, 1.007 |
| clusters-yukawa-0.01 | 0 + 0.01i | 8 | 6.276, 1.391 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 2 | 24.095, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 3 | 1.438, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 4 | 11.238, 1.018 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 5 | 48.857, 1.810 | 0.990, 1.000 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 6 | 105.714, 5.730 | 0.990, 0.989 | 1.000, 1.000 |
| clusters-yukawa-0.1 | 0 + 0.1i | 7 | 177.143, 13.686 | 1.010, 0.971 | 1.000, 1.007 |
| clusters-yukawa-0.1 | 0 + 0.1i | 8 | 6.276, 1.391 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 2 | 16.887, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 3 | 2.906, 1.000 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 4 | 11.698, 1.015 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 5 | 46.038, 1.781 | 1.000, 1.000 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 6 | 104.717, 5.620 | 1.000, 0.989 | 1.000, 1.000 |
| clusters-yukawa-1 | 0 + 1i | 7 | 175.472, 13.504 | 1.019, 0.971 | 1.009, 1.007 |
| clusters-yukawa-1 | 0 + 1i | 8 | 6.274, 1.387 | 1.000, 1.000 | 1.000, 1.000 |
| w1-real | 0.01 | 2 | 255.864, 8.523 | 1.006, 1.000 | 1.000, 1.000 |
| w1-real | 0.01 | 3 | 324.094, 16.822 | 1.004, 0.991 | 1.000, 1.000 |
| w1-real | 0.01 | 4 | 251.599, 32.243 | 1.019, 1.019 | 1.019, 1.065 |
| w1-real | 0.01 | 5 | 181.237, 38.972 | 1.006, 1.093 | 1.004, 1.103 |
| w1-real | 0.1 | 2 | 234.542, 7.850 | 1.017, 1.000 | 1.000, 1.000 |
| w1-real | 0.1 | 3 | 328.358, 16.916 | 1.011, 0.991 | 1.000, 1.000 |
| w1-real | 0.1 | 4 | 251.599, 32.243 | 1.021, 1.019 | 1.019, 1.065 |
| w1-real | 0.1 | 5 | 181.237, 38.972 | 1.009, 1.093 | 1.004, 1.103 |
| w1-real | 1 | 2 | 213.462, 6.336 | 1.002, 1.000 | 1.000, 1.000 |
| w1-real | 1 | 3 | 305.556, 19.439 | 0.991, 0.991 | 1.000, 1.000 |
| w1-real | 1 | 4 | 243.590, 31.869 | 1.024, 1.028 | 1.017, 1.065 |
| w1-real | 1 | 5 | 172.222, 36.822 | 1.015, 1.103 | 1.002, 1.103 |
| w1-yukawa-0.01 | 0 + 0.01i | 2 | 296.117, 9.811 | 1.007, 1.000 | 1.000, 1.000 |
| w1-yukawa-0.01 | 0 + 0.01i | 3 | 378.641, 18.679 | 1.017, 0.991 | 1.000, 1.000 |
| w1-yukawa-0.01 | 0 + 0.01i | 4 | 262.136, 32.547 | 1.034, 1.047 | 1.022, 1.066 |
| w1-yukawa-0.01 | 0 + 0.01i | 5 | 175.971, 35.660 | 1.010, 1.057 | 1.005, 1.047 |
| w1-yukawa-0.1 | 0 + 0.1i | 2 | 278.177, 9.189 | 1.007, 1.000 | 1.000, 1.000 |
| w1-yukawa-0.1 | 0 + 0.1i | 3 | 359.712, 18.113 | 1.014, 0.991 | 1.000, 1.000 |
| w1-yukawa-0.1 | 0 + 0.1i | 4 | 256.595, 32.075 | 1.034, 1.047 | 1.019, 1.066 |
| w1-yukawa-0.1 | 0 + 0.1i | 5 | 173.861, 35.377 | 1.007, 1.057 | 1.005, 1.047 |
| w1-yukawa-1 | 0 + 1i | 2 | 303.965, 9.623 | 1.018, 1.000 | 1.000, 1.000 |
| w1-yukawa-1 | 0 + 1i | 3 | 486.784, 34.057 | 1.062, 0.991 | 1.000, 1.000 |
| w1-yukawa-1 | 0 + 1i | 4 | 352.423, 55.849 | 1.040, 1.047 | 1.020, 1.066 |
| w1-yukawa-1 | 0 + 1i | 5 | 149.780, 32.547 | 1.009, 1.057 | 1.002, 1.047 |

</details>

### 10.5 A22: the diagonal form's worst box

`ch6-1i-runs.sh a22` (Kathleen 693934): W1@16 (W1 at 10⁵, 16 points per leaf) at kD = 500 + 3i, the constant density
(CH5.4b1's window case), ε = 10⁻⁸, `helmholtz_boxes --study levels` with the form off and on, AVX-512 and AVX2 (`--p2p
avx2`). A22's case reproduced on both classes, the same to the digits shown: the worst box 12.52 ε (∇φ) with the form off,
**65.50 ε** with it on, within §9.1's 100 ε. **The level and class**: level 5 (the deepest with V pairs, the form on 25 of
its 34 classes) carries 0.99 of the error at the worst box (cell (63, 32, 32), the centre of a domain face, 8 targets) and
0.986 of ∇φ's Σ|e|² over the reference's targets; with the form off the same box's error is level 5's waves'. With the form on,
∇φ's ℓ2 over the reference's targets is 3.47·10⁻⁹ against 1.29·10⁻⁹ off (both within ε): its error concentrates on face boxes
with few targets.
`tools/helmholtz/tasks/ch5-4-tables.py form` now prints the box ratio (on CH5.4b1's runs: 5.9 at the most, this case).
Within the bound; no change proposed.

| class | the form | §9.1 φ, ∇φ | all φ, ∇φ | worst box / ε φ, ∇φ | each level's share of ∇φ (M2L) |
| --- | --- | --- | --- | --- | --- |
| AVX-512 | off | 1.84e-11, 7.60e-10 | 2.30e-11, 1.29e-9 | 0.19, 12.52 | 2 RCR (0.026); 3 RCR (0.036); 4 waves (0.035); 5 waves (0.892) |
| AVX-512 | on (the default) | 1.62e-11, 7.84e-10 | 5.09e-11, 3.47e-9 | 1.00, 65.50 | 2 diagonal 32/34 (0.004); 3 diagonal 32/34 (0.005); 4 diagonal 29/34 (0.002); 5 diagonal 25/34 (0.986) |
| AVX2 | off | 1.84e-11, 7.60e-10 | 2.30e-11, 1.29e-9 | 0.19, 12.52 | 2 RCR (0.026); 3 RCR (0.036); 4 waves (0.035); 5 waves (0.892) |
| AVX2 | on (the default) | 1.62e-11, 7.84e-10 | 5.09e-11, 3.47e-9 | 1.00, 65.50 | 2 diagonal 32/34 (0.004); 3 diagonal 32/34 (0.005); 4 diagonal 29/34 (0.002); 5 diagonal 25/34 (0.986) |

## Reproduction

```sh
tools/kathleen/sync.sh; R=/scratch/scratch/ucahtbe/fmm
tools/kathleen/submit.sh --time=01:30:00 -- run.sbatch \
    'cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d --example helmholtz_boxes --example scaling' \
    'cargo build --release -p tetraleaf-bench' \
    'CARGO_TARGET_DIR=target/rustfft cargo build --release -p tetraleaf-validate --features rustfft --example helmholtz_fmm3d'
# Each step one singlenode job (--time=06:00:00 --exclude=node-c11b-004,node-c11b-013,node-c11a-011):
tools/kathleen/submit.sh … -- run.sbatch "IMPORT=$R/logs/ch4-5 tools/helmholtz/tasks/ch9-1d-runs.sh $R/runs/ch9-1d grid"
tools/kathleen/submit.sh … -- run.sbatch "tools/helmholtz/tasks/ch9-1d-runs.sh $R/runs/ch9-1d t1a"   # and t1b, t1-cross, a, b, c, d, e
tools/kathleen/submit.sh --qos=small --nodes=4 --time=02:00:00 … -- run.sbatch "tools/helmholtz/tasks/ch9-1d-runs.sh $R/runs/ch9-1d nodes2 nodes4"
# The trace: ch9-1c-tables.py flagged <merged> --machine K --grid-dir <grid> > $R/runs/ch9-1d/trace/trace.txt, then
tools/kathleen/submit.sh … -- run.sbatch "tools/helmholtz/ch9-1-runs.sh $R/runs/ch9-1d/trace trace"
# locust, after tools/gh200/sync.sh and the same builds, Kathleen's grid tables copied to /data/ucahtbe/runs/ch9-1d/k/grid,
# detached (the user's cut):
GATE=1 SPLITS=4x18 SKIP='^(t1|m16|m18|m21|m22|m26)-' GRID_DIR=/data/ucahtbe/runs/ch9-1d/k/grid \
    tools/helmholtz/tasks/ch9-1d-runs.sh /data/ucahtbe/runs/ch9-1d/l t1a t1b a b c d e
# the M6 (accuracy only), after cargo build --release -p tetraleaf-validate --example helmholtz_boxes --example helmholtz_fmm3d:
HWLOC_COMPONENTS=-darwin FMM3D_ROOT=<archive>/m6/runs/ch9-1d/fmm3d-cache tools/helmholtz/tasks/ch9-1d-runs.sh <archive>/m6/runs/ch9-1d m6 m6-t1
# The tables (each machine's steps copied into one directory, merged/):
T=tools/helmholtz/ch9-1c-tables.py; G=<archive>/kathleen/runs/ch9-1d/grid
python3 $T compare <merged> --machine K --grid-dir $G   # and splits, accuracy, levels, memory, laplace, fft, flagged
python3 $T nodes 1=<one node> 2=<nodes2> 4=<nodes4>; python3 $T trace <trace dir>; python3 $T b16 <merged>
# CH9.1d2 (§10): Kathleen, the grid on 4 nodes, then the rows; locust detached; the M6:
tools/kathleen/submit.sh --qos=small --nodes=4 --time=06:00:00 … -- run.sbatch '<the builds>' "tools/helmholtz/tasks/ch9-1d-runs.sh $R/runs/ch9-1d d2-grid"
tools/kathleen/submit.sh … -- run.sbatch "tools/helmholtz/tasks/ch9-1d-runs.sh $R/runs/ch9-1d d2-ck"   # and d2-yk d2-cross d2-laplace
GATE=1 SPLITS=4x18 GRID_DIR=/data/ucahtbe/runs/ch9-1d/k/grid tools/helmholtz/tasks/ch9-1d-runs.sh /data/ucahtbe/runs/ch9-1d/l2 d2-ck d2-yk d2-cross d2-laplace
HWLOC_COMPONENTS=-darwin FMM3D_ROOT=<archive>/m6/runs/ch9-1d/fmm3d-cache tools/helmholtz/tasks/ch9-1d-runs.sh <archive>/m6/runs/ch9-1d m6-d2
tools/kathleen/submit.sh … -- run.sbatch "tools/helmholtz/tasks/ch6-1i-runs.sh $R/runs/ch6-1i fmm scan a22"   # and on the M6: fmm scan
python3 $T boxes <M6 m6> --cross-dir <Kathleen merged2>; python3 tools/helmholtz/tasks/ch5-4-tables.py form <CH5.4b1's dirs>
```
