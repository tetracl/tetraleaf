# Helmholtz group D: Yukawa on the host (CH2.3h, CH2.3g, CH2.1d3d, CH2.1d3c3, CHA.7d4)

Record: `docs/helmholtz/tasks/group-d.md` (the plan, the decision rules D-1 to D-6 fixed before the runs, the decisions taken
as recommended). Runs: `tools/helmholtz/tasks/group-d-runs.sh` (stages), `tools/helmholtz/tasks/group-d-campaign.sh` (one stream per
node), tables `tools/helmholtz/tasks/group-d-tables.py` (`errors`, `halve`, `time`). Raw outputs under
`~/projects/fmm-archive/{kathleen,locust}/group-d/`.

## 1. Summary

| Member | Decision rule | Result | Default |
| --- | --- | --- | --- |
| CH2.3h, Yukawa and complex k without gradients | D-1: φ within ε, worst box within 100 ε, every case, three classes | φ ≤ 0.191 ε, worst box ≤ 16.4 ε (NEON); x86 ≤ 0.182 ε, 15.8 ε | **the plateau** (`PotentialDegrees::Plateau`): no term without gradients; the evaluation 0.867× (W1, W3 at 10⁶) |
| CH2.3h's A23, complex k with gradients | D-2: φ and ∇φ within ε, worst box within 100 ε, three classes | ∇φ ≤ 0.751 ε, worst box ≤ 62 ε | **the field-norm part alone** (`CH2_3H_COMPLEX`) |
| CH2.3g, pruning by the spacing | D-3: within ε on CH2.3c's 1,128 cases and sparse trees, boxes within 100 ε | one tree misses (W1 at 2 points per leaf, κD = 1000, constant density), the same bits with the clause off and with pruning off | **on**; the evaluation 0.797× (W1, W3 at 10⁶, κD 300 and 1000) |
| CH2.1d3d, the waves halved | D-4: errors within 1.01× of the full waves', no time above 1.02× beyond the spread | errors the full waves' to three digits; build plus one evaluation 0.955× and 0.985× (Kathleen, 10⁵ and 10⁶), 0.984× and 0.988× (NEON) on the cases with waves | **on** (host; priced at the full count, decision 8) |
| CH2.1d3c3, the V rule predicted | D-5: build plus one evaluation ≤ 0.98× `Before`'s | 1.002× and 1.009× (Kathleen), 0.997× and 0.995× (NEON); `Chosen` 1.09× and 1.20× | **`Before` stays**; `Predicted` an opt-in, `Chosen`'s plan in one build |
| CHA.7d4, Yukawa's cost model | D-6: held out below the complex path's | x86 0.068 against 0.746; AVX2's P2P 0.010 against 0.263; NEON 0.098 against 1.378 | **Yukawa's own constants** per class (`helmholtz_costs_for`); B23's Rotation pair 800 + 4.29 q³ (x86) |

## 2. Machines and runs

Kathleen (Xeon Gold 6248, 2 × 20 cores, AVX-512; AVX2 as `--p2p avx2`): job 693680 (4 nodes, `small`, 5 h 26 min: the
accuracy stages and the first time stages), 693689 (4 nodes: the time stages and `halve` on the final pricing, decision 8),
693735 (2 nodes: the fits). locust (Neoverse-V2, 72 cores, NEON): the accuracy stages, then `time-halve`, `time-pred` and
`time-halve-large` with the quiet gate, and the fits (`fit`, `ver`, 72 ranks × 1, 14:35–14:37). Every launch one rank with every core (1 × 40, 1 × 72), `--settings defaults` with the
setting under test named and the other candidates on (`--pruning-spacing on --wave-halving on`), release builds, BLAS at one
thread. A time stage runs each case's settings in the order A B B A A B, one setting per launch, and reads the median of
three launches per setting (build, one evaluation, build plus one evaluation).

Discarded runs (the record, "Pending runs"): jobs 693670, 693673, 693674 and the first NEON stream ran a harness that parsed
and dropped `--pruning-spacing` and `--wave-halving` (fixed in 4d27b913). 693680's time stages and `halve` ran the halved
pricing that decision 8 replaced; their reruns are 693689's.

## 3. CH2.3h: the degrees a build without gradients needs

Stages `deg-y` and `deg-c` (Kathleen 693680 on AVX-512 and AVX2, locust on NEON): `helmholtz_accuracy --no-gradients --rule
ch2-3h-plateau` (a build without gradients, every setting the library's) and `helmholtz_boxes --rule
potentials:ch2-3h-plateau` (the box measure, which always builds with gradients, at the degrees of a build without them; φ's
columns read). Yukawa on CH2.3d2's worst trees (W1 at 10⁵ with 16 points per leaf, W2 at n = 10⁵ with the cap at 10× and
100×, W3 at 10⁵; κD 3–1000; both densities; the six ε) and CH2.1b's 114 cases; complex k on CH5.4b2's `ends` (W1 and W1@16
at Re kD 100–500 × Im kD 1, 2.5 and Re kD 30–500 × Im kD 500, 1000) and CH5.1b's grid (W1@16, W2, W2×100 at Re kD 30–500 ×
Im kD 1–300), the constant density. Measures: relative ℓ2 of φ at §9.1's samples against the sampled direct sum; the worst
box of φ over ε (the box measure).

| class | Yukawa: runs | worst φ / ε | worst box φ / ε | complex k: runs | worst φ / ε | worst box φ / ε |
| --- | ---: | --- | --- | ---: | --- | --- |
| AVX-512 | 402 + 288 | 0.182 (CH2.1b's W4 Plummer sphere, κD = 100, 10⁻⁶) | 15.8 (W2×100, κD = 300, random, 10⁻⁸) | 558 + 558 | 0.103 (W1, 100 + 1i, 10⁻⁶) | 9.97 (W2×100, 500 + 1i, 10⁻⁷) |
| AVX2 | 402 + 288 | 0.182 | 15.8 | 558 + 558 | 0.103 | 9.97 |
| NEON | 402 + 288 | 0.191 | 16.4 (W3 at 10⁵, κD = 100, random, 10⁻⁷) | 558 + 558 | 0.116 | 9.09 (W1@16, 200 + 2.5i, 10⁻⁶) |

Every run within ε and §9.1's 100 ε: **D-1 passes with the first candidate, the plateau** (`PotentialDegrees::Plateau`), on
both kinds; the field-norm candidate was not run (`DEG_C_RULES`). The default: `DegreeRule::CALIBRATED` drops both terms
without gradients (`DegreeRule::for_outputs`; with them the rule is unchanged).

Time (stage `time-deg`, Kathleen 693689, AVX-512, 1 × 40, W1 and W3 at 10⁶, random charges, κD 10, 100, 1000, ε 10⁻³,
10⁻⁶, 10⁻⁸, the terms against the plateau without gradients, A B B A A B, medians of three launches): the evaluation
**0.867×** (geometric mean of 18 cases; 0.810× on the 9 with waves), build plus one evaluation 0.944×, the largest 1.000×;
the most at W1, κD = 100, 10⁻⁶ (0.58× the evaluation).

## 4. CH2.3h's A23: complex k's term without the ramp

Stage `norm` (with gradients, `helmholtz_boxes --rule ch2-3h-norm`: complex k at `CH2_3H_COMPLEX`, CH5.4b2's term without
CH5.1b's ramp, the diagonal form's classes at its ε_l) on the same `ends` and grid, the constant density, the six ε:

| class | runs | worst φ / ε | worst ∇φ / ε | worst box φ / ε | worst box ∇φ / ε |
| --- | ---: | --- | --- | --- | --- |
| AVX-512 | 558 | 0.0355 | 0.667 (W2×100, 500 + 1i, 10⁻⁴) | 4.25 | 62 (W1@16, 500 + 1000i, 10⁻⁸) |
| AVX2 | 558 | 0.0355 | 0.667 | 4.25 | 62 |
| NEON | 558 | 0.0355 | 0.751 (W2×100, 500 + 1i, 10⁻⁴) | 2.7 | 62 |

**D-2 passes**: complex k's default term is the field-norm part alone (`CH2_3H_COMPLEX`), the ramp dropped. Below Im kD ≈ 3.65,
where the ramp was the larger part, the tolerances loosen by up to 10.4× (the record's A23: the need there 1–2.7×); above it the
term is CH5.4b2's.

## 5. CH2.3g: pruning by the points' spacing

Stages `prune` (`helmholtz_accuracy --pruning default --pruning-spacing on`: CH2.3c's 1,128 cases, its `theta`, `large`,
`deep` and `transition` trees, and trees of sparse leaves, W3 and W4's clusters at 10⁵ with 2 and 4 points per leaf and W1 at
10⁵ with 2, at κD 1–1000; both densities; the six ε: 1,548 runs) and `prune-boxes` (the box measure with the clause on, on W1,
W3 at 10⁵ and the sparse trees, κD 30–1000, 336 runs), AVX-512 (the rule reads no machine input).

Every run of CH2.3c's 1,128 cases is within ε. One tree misses: W1 at 10⁵ with 2 points per leaf, κD = 1000, the constant
density: ∇φ 1.26 ε at 10⁻⁸ (samples), the worst box of ∇φ 597 ε at 10⁻⁶ (six runs above 100 ε, all on it). The same
launches on the M6 (correctness only) give the same bits with the clause off and with pruning off (5 levels pruned by the
first clause alone; Rotation without pruning 2,203 ε): the miss is the defaults' on a tree four times sparser than the
calibration's 16 points per leaf (CH2.3d2), not the clause's. D-3's fallback was written for a miss the clause makes; **the
clause is the default** (a reading after the data, recorded as such: the record's decision 9), and the tree goes to CH2.3i.

Time (stage `time-prune`, Kathleen 693689): the evaluation **0.797×** (geometric mean of 12 cases, W1 and W3 at 10⁶, κD 300
and 1000, three ε), build plus one evaluation 0.902×, the largest 0.997×; W3 at κD = 1000 0.528× (10⁻⁶) and 0.339× (10⁻⁸),
where the far field below the spacing's kernel was computed for nothing (A15).

Complex k prunes by the same rule at κ = Im k; its accuracy with the clause on is that of `deg-c` and `norm` (§3, §4), which ran
it (`CANDIDATES`): within ε and the bound on every class. The miss's evidence (the M6, `helmholtz_boxes` and
`helmholtz_accuracy`, W1 at 10⁵ with 2 points per leaf, κD = 1000, the constant density): with the clause, with the first clause
alone, and with pruning off, the same row, 5 levels pruned by both clauses (none with pruning off), degrees 0×2, 15×2, 17,
32×2, 26, 27, at 10⁻⁶ §9.1's φ 5.62·10⁻¹⁰, ∇φ 2.70·10⁻⁷, the worst boxes 1.20 ε and 596.67 ε; at 10⁻⁸ φ 5.40·10⁻¹¹, ∇φ 1.26·10⁻⁸
(the levels the clauses prune hold no V pair the unpruned FMM computes above P2P's floor there).

## 6. CH2.1d3d: the waves halved

The tables' check (`halved_yukawa_waves_are_the_full_ones`) bounds the halved level against the full one after L2P at 10⁻³ of the
quadrature's stated error (the largest 3·10⁻¹⁰), not at 4 u per pair as the plan wrote: the full waves' own sums at small κ
cancel to 10⁻¹³–10⁻¹¹ of a local's largest coefficient, so a coefficient bound measured their rounding, not the fold.

Errors (stage `halve`, `--wave-halving off` and `on`, CH2.1b's 114 cases and the sweep's trees, Kathleen 693689 and locust):
on every class the halved waves' errors are the full waves' to the printed three digits (186 runs each; the worst ratio
1.0000). Within 1.01×.

Pricing (decision 8): first priced at the halved count, Auto on Yukawa moved W3 at κD = 3, 10⁻⁸ and W4's clusters at κD = 1,
10⁻⁶ to one more waves level, which ran slower (1.037× and 1.031× build plus one evaluation, 693680). The rules now price the
full count, so the choices are the full waves' (`check_wave_halving` holds Auto's choice) and only the waves' work halves.

Time (stages `time-halve` at 10⁵, CH2.1d3b's sweep, and `time-halve-large` at 10⁶, W1, W3, W4's cube and clusters at κD 1,
10, 100, 300; three ε; A B B A A B), build plus one evaluation, halved over full, on the cases where some level runs the waves
(D-4's reading, fixed before these runs, the record's decision 8):

| machine | stage | cases with waves | geometric mean (build, evaluation, sum) | largest sum | spread (cases without waves, largest sum) |
| --- | --- | ---: | --- | --- | --- |
| Kathleen (AVX-512) | 10⁵ | 23 | 0.995, 0.920, 0.955 | 1.035 | 1.075 |
| Kathleen (AVX-512) | 10⁶ | 24 | 1.002, 0.970, 0.985 | 1.022 | 1.029 |
| locust (NEON) | 10⁵ | 33 | 0.996, 0.966, 0.984 | 0.995 | 1.022 |
| locust (NEON) | 10⁶ | 32 | 0.999, 0.967, 0.988 | 1.010 | 1.022 |

Every case above 1.02× lies within its stage's spread, and every geometric mean is below 1: **D-4 passes**; the halving is the
host's default (a device backend keeps the full waves, which its kernels read). The gain is CH2.1d3b's estimate's lower end
(7–16 % of an evaluation where the waves run): 3–8 %.

## 7. CH2.1d3c3: the V rule predicted before one plan

`YukawaVPrice::Predicted` counts every computed box's V rows at `Before`'s rule from the keys (`predicted_v_shapes`), lets a probe
operator choose per level, and builds the one plan priced by that choice. On the M6's checks it gives `Chosen`'s choice and
output bit for bit on all 12 cases (`check_yukawa_v_predicted`). The choice the plan's own shapes give differs from the
prediction on 0 of 186 cases on AVX-512 and 2 of 186 on NEON (W4's sphere at κD = 1000, 10⁻⁶, level 5; at κD = 10, 10⁻⁸,
level 4), where the operator runs the predicted choice (as `Chosen` runs its first plan's). Errors at a fixed M2L per level: `Predicted`'s
time runs give `Chosen`'s errors (the largest ratio 1.0 over 186 cases on each machine, where both run the same choice), the worst
φ 0.113 ε and ∇φ 0.237 ε (Kathleen), 0.116 ε and 0.264 ε (NEON), within ε; `NEAR_ERROR_BOUND` holds as for `Chosen`
(`check_yukawa_v_chosen`), whose plan it is.

Time (stage `time-pred`, CH2.1b's 114 cases and CH2.1d3b's sweep, `before`, `chosen`, `predicted`; ratios over `Before`):

| machine | cases | `Chosen` (build, evaluation, sum) | `Predicted` (build, evaluation, sum) |
| --- | --- | --- | --- |
| Kathleen | 114 | 1.175, 0.979, 1.091 | 1.020, 0.980, 1.002 |
| Kathleen | sweep, 72 | 1.161, 0.979, 1.087 | 1.022, 0.978, 1.003 |
| locust | 114 | 1.302, 0.960, 1.205 | 1.015, 0.959, 0.997 |
| locust | sweep, 72 | 1.307, 0.968, 1.216 | 1.009, 0.968, 0.995 |

`Predicted` keeps `Chosen`'s evaluation (0.96–0.98×) at a build 1.5–2.2 % above `Before`'s (the probe operator and the counting),
against `Chosen`'s 16–30 %; build plus one evaluation 0.995–1.003×, short of D-5's 0.98: **`Before` stays the default**,
`Predicted` an opt-in that replaces `Chosen` wherever a measurement wants the priced choice.

## 8. CHA.7d4: Yukawa's cost model, and Yukawa's Rotation per pair

Stages `fit` and `ver` (Kathleen 693735, 40 ranks × 1 thread, one node; Yukawa on W1 at 10⁶ points, ε = 10⁻⁶, `--work --levels
--evaluations 3`, the final defaults): the fit at κD = 3, 30, 300 under the defaults and named Batched, Dense and Rotation
(`fit-w1`, `-bat`, `-den`, `-rot`), AVX2's P2P (`--p2p avx2`); held out at κD = 10, 100. CHA.7d3's fit
(`tools/helmholtz/tasks/group-d-fit.py`, on `cha-7d3-fit.py`): per part Σ |modelled − measured| / Σ measured.

x86 (AVX-512) held out, the refitted constants against the complex path's (the constants these runs were made with):

| part | measured s | complex path's | refitted |
| --- | ---: | ---: | ---: |
| L2L | 5.20 | 0.171 | 0.026 |
| L2P | 16.19 | 0.126 | 0.024 |
| M2L | 241.79 | 0.943 | 0.094 |
| M2M | 4.94 | 1.298 | 0.011 |
| P2M | 9.12 | 0.030 | 0.024 |
| P2P | 83.01 | 0.375 | 0.013 |
| **all** | 360.25 | 0.746 | 0.068 |

**D-6 takes the refitted constants** (`YUKAWA_COSTS_X86`): P2P 3.33 ns per interaction (the complex path's 4.58), Rotation 3.88 q³,
Batched 0.49 q⁴ with a step 0.32 q⁴ from q = 21, Dense 2.85 q⁴ with 0.29 q⁴ from q = 21. AVX2 (`YUKAWA_COSTS_AVX2`): x86's but P2P
7.38 ns (x86's P2M and L2P within 10 % on its rows). Terms no fit run exercised keep the complex path's: P2L and M2P are
`YUKAWA_WX_COSTS_X86`'s (no W or X pair converted), the waves `HELMHOLTZ_COSTS_X86`'s (no fit run kept them: at these κD Auto
runs Batched and Rotation; the waves are priced at their full count, decision 8), the translations' top terms and knees x86's
(no translation above the first far level, Helmholtz CH8.3; no degree near the knees).

Yukawa's V rule's Rotation per pair (B23: 1700 + 4.2 q³ ns, the intercept 44 % of the price at p = 7): refitted on the Rotation
levels of the same runs (q = 17–24) as a + b q³ with a at most the complex path's 800, scaled to the V costs' units by the old
constants' own total over the same levels (1.130, so that the V rule's P2P comparison keeps its calibration): **800 + 4.29 q³**
(the intercept at its bound; free, 1,073 in these units). The same price within 1 % at q = 17–24, 0.78× at q = 8; held out 1.13 %
against the old constants' 1.23 % (D-6). NEON's (270 + 1.46 q³) already has its intercept below the complex path's. AVX2 held out:
its P2P (its one own constant) 0.010 against the complex path's AVX2 constant's 0.263.

NEON (locust, the same stages at 72 ranks × 1 thread on the merged tree, 2026-12-18), held out:

| part | measured s | complex path's | refitted |
| --- | ---: | ---: | ---: |
| L2L | 2.48 | 1.045 | 0.050 |
| L2P | 8.04 | 0.124 | 0.026 |
| M2L | 317.53 | 1.670 | 0.125 |
| M2M | 2.35 | 0.979 | 0.049 |
| P2M | 4.56 | 0.156 | 0.031 |
| P2P | 80.80 | 0.447 | 0.007 |
| **all** | 415.76 | 1.378 | 0.098 |

**`YUKAWA_COSTS_NEON` takes them**: P2P 7.72 ns (the complex path's 11.24), Rotation 1.47 q³ (its V pair's 1.46 q³ agrees within
0.4 %, so B23 leaves NEON's pair as it is), Batched 0.34 q⁴ with 0.19 q⁴ from q = 25, Dense 0.50 q⁴ with 0.63 q⁴ from q = 21; P2L
and M2P `YUKAWA_WX_COSTS_NEON`'s, the rest `HELMHOLTZ_COSTS_NEON`'s, as on x86. Two readings of the fit, fixed in
`group-d-fit.py` before the constants were taken (deviations from the plan's "CHA.7d3's fit as it is"): (1) the waves' rows are
left out (two rows on NEON, `fit-w1-300`'s, against three wave terms made the solve singular, and `cha-7d3-fit.py`'s fallback then
dropped the last-named term, Rotation's, to 0; the waves keep the complex path's constant, as on x86, where no fit run kept them);
(2) the translations' candidates are the hinges `HelmholtzCosts::translation` expresses: NEON's fit otherwise adopts a regular step
at Q ≥ 20 (M2M 0.070 → 0.049, L2L 0.057 → 0.040 on the fit set), a form the model has not; under the hinges none is adopted, and
held out M2M and L2L are still 0.049 and 0.050 against 0.98 and 1.05. x86's constants are the same under both readings.

Neither change has a time run on the final code: Yukawa's cost model moves only the work-weighted cut's partition, the assigned
`Global` locals' rows and the pool's thread count (never a bit), and the Rotation pair moves Yukawa's V crossovers on x86 at low
degrees (0.78× the price at q = 8, the same at q = 17–24; the review measured the old split's effect neutral, 0.992×). Stated, not
timed: the group's campaigns ran before both.

## 9. The calibrations made under the old defaults

- **CH2.3h's degrees without gradients** (Yukawa, complex k): CH2.1d3a (Yukawa's Batched crossover), CH2.1d3b (Auto's waves on
  Yukawa) and CH2.1d3c1 (Yukawa's near-rule constants) priced per pair or per box at a level's degree, measured with gradients;
  a lower degree is priced by the same per-degree constants, and CH2.1d3c1 measured the P2P without gradients apart (0.79 of
  it). They still bind; no refit.
- **CH2.3h's complex-k term** (the ramp dropped): the waves' precision and the diagonal form's classes read ε_l
  (`DiagonalTolerance::Level`, CH5.4b1, CH5.4b2); D-2's runs ran the defaults, the form at the new ε_l, within target. CH5.1b's
  and CH5.4b2's fits are the term's own and are superseded by D-2's verification on their cases.
- **CH2.3g's clause**: the time rule and the cost model price no pruned level; CH2.3c's θ_D stays (the clause's runs at it).
- **CH2.1d3d's halving**: no rule reads the halved count (decision 8); Yukawa's cost model is refitted on the halved runs (§8).

## 10. Checks

On the final tree (bdf0d11d: merged with main at f4cb349a, CHA.19, CHA.22, group F and CH7.7), unless named:

- **The M6** (correctness only; tests at opt-level 1, `target/opt1`): `cargo fmt --all -- --check`; Clippy `-D warnings` of
  tetraleaf-tables, -exec and -validate (all targets) and of exec with `--features cuda`; rustdoc `-D warnings` of exec and
  validate; exec's lib and `tests/helmholtz` (198 passed, 1 ignored); validate's tests; tetraleaf-tables' tests; the Helmholtz MPI executables `helmholtz_fmm`, `_m2l`, `_near`, `_yukawa`, `_node`,
  `_device` at 1, 2 and 4 ranks (18 passed, `run-mpi-tests.sh`); `.github/scripts/repo-checks.py`; `group-d-tables.py selftest`.
- **Kathleen** (2-node `small` jobs, tree 1cc87693: the code but NEON's constants, which no x86 class reads, and the merge with
  CHA.19/CHA.22): `check.sbatch root strict` (693749, node-c11b-[040-041], every step passed, 46 min), `mpi.sbatch 1 2 4 8`
  (693750, the same nodes, passed, 59 min), exec with `--features cpu` before CHA.19 removed it: Clippy, the `device_` operator
  tests, `helmholtz_device` (693751, node-c11a-[077,080], passed).
- **dps31** (`/verify`'s device check, CUDA on the RTX A4000, correctness only): on 1a12c0bc (merged with CHA.19, CHA.22)
  `cargo test -p tetraleaf-exec --features cuda --release` (every executable passed, `helmholtz_device` 234.7 s) and the same with
  `-- --ignored` (every ignored test passed, the longest 2,171 s); on bdf0d11d `helmholtz_device` at one rank (release, 233.5 s)
  and at 2 and 4 ranks (`run-mpi-tests.sh`, opt-level 1, `RUN_TIMEOUT=900`: 366.6 s, 353.9 s), passed. `mpi_exec` with `cuda`
  at 2 and 4 ranks fails on Laplace's debug assertion `device/calls.rs:331` (children 32 against 96), which CH7.7's record
  reports on `main` at dae85a58 identically; group D changes no Laplace or device-exec file (the diff against the merge base is
  empty there): pre-existing, not group D's, and fixed on `main` by #423 (merged into this branch after the run). tetraleaf-kernels' CUDA suite not run (the crate is unchanged).
- **CI** on the PR: every job green or skipped on bdf0d11d (run 50366356178) and on each earlier push.

