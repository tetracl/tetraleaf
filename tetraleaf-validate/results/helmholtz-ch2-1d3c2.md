# Helmholtz CH2.1d3c2: the V rule on Yukawa priced by the M2L the operator runs

Task: docs/helmholtz/tasks/CH2.1d3c2.md (roadmap CH2.1d3c2, CH2.1d3c's second part; item 15 of the
priority list, Yukawa on the host; proposal §5.5, §6.3). The code is
`tetraleaf_exec::helmholtz::{YukawaVPrice, yukawa_raised_crossover}`,
`HelmholtzFmmBuilder::yukawa_v_price`, `HelmholtzFmm::{yukawa_v_price, yukawa_planned_m2l,
yukawa_replanned}` and `HelmholtzOperator::planned_m2l`. Raw outputs are in
`~/projects/fmm-archive/kathleen/runs/ch2-1d3c2/` and `~/projects/fmm-archive/locust/runs/ch2-1d3c2/`; the
launches are `tools/helmholtz/ch2-1d3c2-runs.sh`'s, the tables `tools/helmholtz/ch2-1d3c2-tables.py`'s
(`time`, `sweep`, `accuracy`, `fixed`, `raised`, `worst`).

## 0. Summary

- **The problem** (the roadmap's four Alsos). On Yukawa under Auto the builder decides the V rule before
  the plan, pricing every level within Batched's crossover degree, and every wave candidate, as the
  Batched rule's M2L, grouped per (parent, source) on the candidates; the operator chooses each level's M2L
  after the plan, from the plan's V lists. Where the two disagree the plan converts the wrong pairs: too
  few where Auto then runs Rotation (CH2.1d3a §7.2), too many where Auto keeps the waves (NEON's W3 and
  cube at κD = 1, 10⁻⁶: PlaneWave 0.60× the rule), other pairs where the grouping stays on candidates the
  model drops (AVX2's W1 at κD = 30, 10⁻⁶: 1.22× Auto without waves; CH2.1d3b §4.3).
- **The change.** `YukawaVPrice::Chosen` (opt-in; `Before`, the pricing above, stays the default until
  the sign-off): the first plan as before; on its V lists (summed over the ranks) an unbuilt operator gives
  its M2L per level (`planned_m2l`, the very choices `select_tables` builds from, with no table built);
  each level is priced as the setting that runs its M2L prices it (a level that keeps its waves as under
  named PlaneWave, per pair at p_w and per box on a raised level, grouped per (parent, source); Batched's
  and Rotation's pair per pair); where that changes a price or a grouping on an occupied, unpruned level,
  the plan is built again, before the operator, which keeps the first plan's choice and sizes its buffers
  from the second plan. Real and complex k, named M2L settings and the other V rules ignore it, bit for
  bit. Besides, `raised_crossover` on Yukawa (named PlaneWave below 10⁻⁶) reads Yukawa's own per-box
  model of the waves, `yukawa_raised_crossover`, in place of the complex path's (the fourth Also).
- **Evaluation** (one setting per launch, A B B A; §2). `Chosen` over `Before`, geometric means:

  | class | 114 cases (and 36 at 10⁶) | sweep at 10⁵ (72) | sweep at 10⁶ (36) |
  | --- | ---: | ---: | ---: |
  | AVX-512 (Kathleen 687225) | 0.981 (150) | 0.979 | 0.979 |
  | AVX2 (Kathleen 687226) | – | 0.974 | 0.991 |
  | NEON (locust, round 1) | 0.971 (150) | 0.978 | 0.981 |

  The named cases: NEON's W3 and cube at κD = 1, 10⁻⁶ run 0.68× and 0.70× `Before` (0.0415 and 0.042 s
  against 0.061 and 0.060; PlaneWave's own 0.0415 and 0.0435); AVX2's W1 at κD = 30, 10⁻⁶ 0.81× (0.1035 s
  against 0.127; Auto without waves 0.109). `Chosen` lies above 1.10× the best of `Chosen`, `Before`, Auto
  without waves and PlaneWave on 6, 3 and 5 of the 72 sweep cases (AVX-512, AVX2, NEON) against 18, 14 and
  8 for `Before`.
- **Build: the cost.** The second plan costs about one plan build, a quarter to a third of the build: on
  Kathleen the build is 1.20× (10⁵) and 1.32× (10⁶) `Before`'s, the build plus one evaluation 1.08–1.15×;
  on locust, whose plan is a larger part of its build, 1.36× and 1.42×, and 1.23–1.28× (§2.3). Where
  `Chosen` evaluates faster it repays its build after a median of 3.5–7 evaluations on x86 and 19–36 on
  NEON; on about 40 % of the cases it evaluates no faster (within the launches' noise).
  Every case built the second plan.
- **Accuracy** (§3). Within ε on all 114 cases on both machines (at most 0.24 ε). Where the M2L per level
  is the rules off's, the rules on err at most 1.038× (AVX-512; 88 cases) and 1.024× (NEON; 97) the rules
  off's, against 1.063× and 1.057× under `Before`. At a fixed M2L per level (named Rotation and PlaneWave,
  §3.2) the rules on err at most 1.060× (AVX-512, 216 runs) and 1.034× (NEON, 220). The cases above 1.1×
  (10 AVX-512, 8 NEON under `Chosen`; 10 and 11 under `Before`) each run another M2L on some level than
  the rules off; the worst box of the constant density's 90 worst cases 36.05 ε, unchanged.
- **The fourth Also** (§4): named PlaneWave on Yukawa at 10⁻⁷ and 10⁻⁸ against `main`: the output changes
  on 10 of 48 cases, their evaluation 0.968× (0.893–1.038) and errors at most 1.006× `main`'s.
- **Recommendation** (§6): keep `Before` the default and `Chosen` opt-in (its gain is a few per cent per
  evaluation, its second plan a fifth to two fifths of the build), with a follow-up off the list to price by
  the M2L run in one plan; read `NEAR_ERROR_BOUND` at a fixed M2L per level; adopt Yukawa's per-box price.

## 1. Setup

- Kathleen: one node `singlenode`, Xeon Gold 6248, 1 rank × 40 threads, `--p2p auto` (AVX-512) and
  `--p2p avx2`; slow nodes c11b-004 and c11b-013 excluded. Jobs 687210 (node c11b-005: `accuracy`,
  `fixed`, `time`, `sweep-large`, `worst`, `sweep`), 687209 (c11b-002: AVX2 sweeps), 687224 (c11a-111:
  `raised`, `main` 78368d28 and the branch), then, after the wave counts' fix (c5ae09d6, below), 687225
  (c11a-090: AVX-512 `time`, sweeps, `raised`) and 687226 (AVX2 sweeps). The timings of §2 and §4 are the
  second jobs'; errors and evaluations agree with the first's (the fix changes no bit).
- locust: Neoverse-V2, 1 rank × 72 threads, NEON, behind the quiet gate (`GATE=1`; its first start counted
  Open MPI 5's ranks as contention and was restarted with the gate fixed). Round 1 (d2a0fa67 plus the
  occupied-level fix, the same library code as 50d4bf8d): `accuracy`, `time`, `sweep`, `sweep-large`,
  `fixed`; round 2 (c5ae09d6; 1,176 launches, none failed or repeated): `time`, `sweep`, `sweep-large`.
  NEON's builds in §2 are round 2's, its evaluations and errors round 1's (round 2's agree: §2.1).
- Every launch one rank, Yukawa as `--kd 0 --kim κ` (D = 1), real charges, gradients, §9.1's samples, the
  library's degrees and pruning, the near rules of the cost model (Yukawa's constants, CH2.1d3c1); times
  from launches of one setting, A B B A, `--evaluations 2` (the last evaluation's time).
- The second-plan time is the build's part "replan": the operator's choice on the first plan (with its
  wave counts, which the operator's build then finds cached), the crossovers, the second plan and its
  buffer counts.
- The first round built Yukawa's raised levels' quadratures serially to count their waves (in "counts"
  under named PlaneWave, in "replan" under `Chosen`): at 10⁻⁸ `Chosen`'s build was 1.35× `Before`'s against
  1.20× at 10⁻³. c5ae09d6 counts them once per level on the pool (named PlaneWave) or takes them from the
  operator's cache (`Chosen`), and the timings were run again.

## 2. Time

### 2.1 CH2.1b's 114 cases and the 36 at 10⁶ (`time`, `sweep-large`)

AVX-512 (687225), `Chosen` over `Before`: evaluation 0.981 (1.004 at 10⁻³, 0.967 at 10⁻⁶, 0.975 at 10⁻⁸;
largest 1.125), build plus one evaluation 1.108 (largest 1.358). With a second plan 0.979 (138 cases,
0.821–1.125); without one 1.011 (12, 0.892–1.114: the launches' noise). The first job: 0.984 and 1.129.

NEON (round 1): evaluation 0.971 (1.007, 0.941, 0.970; largest 1.125), with a second plan 0.968 (142,
0.650–1.118), without 1.013 (8). Round 2 (after the fix): evaluation 0.964 (0.990, 0.938, 0.969; largest
1.118), build plus one evaluation 1.241 (largest 1.475); the sweeps 0.964 (10⁵) and 0.980 (10⁶).

The errors under `Chosen` against `Before` (AVX-512's first job): geometric mean 1.010, largest 1.649 (W4's
sphere at κD = 10, 10⁻⁸; both within ε, the largest error of either 0.237 ε).

### 2.2 CH2.1d3b's sweep (`sweep`, `sweep-large`)

Each setting's evaluation over the best of the settings run per case, geometric mean (cases above 1.10):

| class, N | `Chosen` ÷ best | `Before` ÷ best | Auto without waves ÷ best | PlaneWave ÷ best | `Chosen` ÷ `Before` | `Chosen` ÷ Auto without waves |
| --- | --- | --- | --- | --- | --- | --- |
| AVX-512, 10⁵ (72) | 1.029 (6) | 1.051 (18) | 1.193 (32) | 1.308 (50) | 0.979 (0.833–1.213) | 0.863 (0.293–1.197) |
| AVX2, 10⁵ (72) | 1.022 (3) | 1.050 (14) | 1.133 (21) | 1.212 (43) | 0.974 (0.795–1.157) | 0.903 (0.444–1.123) |
| NEON, 10⁵ (72; round 1) | 1.022 (5) | 1.046 (8) | 1.112 (23) | 1.204 (35) | 0.978 (0.680–1.119) | 0.920 (0.538–1.118) |
| AVX-512, 10⁶ (36) | 1.012 (1) | 1.034 (3) | – | – | 0.979 (0.893–1.125) | – |
| AVX2, 10⁶ (36) | 1.015 (0) | 1.025 (3) | – | – | 0.991 (0.880–1.069) | – |
| NEON, 10⁶ (36; round 1) | 1.003 (0) | 1.023 (1) | – | – | 0.981 (0.824–1.025) | – |

At 10⁶ only `Chosen` and `Before` ran, so "best" is the better of the two. The named cases:

| case | class | `Chosen` | `Before` | Auto without waves | PlaneWave |
| --- | --- | ---: | ---: | ---: | ---: |
| W3, κD = 1, 10⁻⁶ | NEON (CH2.1d3b: PlaneWave 0.60× the rule) | 0.0415 | 0.061 | 0.061 | 0.0415 |
| cube, κD = 1, 10⁻⁶ | NEON (likewise) | 0.042 | 0.060 | 0.060 | 0.0435 |
| W1, κD = 30, 10⁻⁶ | AVX2 (CH2.1d3b: 1.219× Auto without waves) | 0.1035 | 0.127 | 0.109 | 0.175 |
| W1, κD = 30, 10⁻⁶ | AVX-512 | 0.083 | 0.096 | 0.0865 | 0.125 |
| W3 at 10⁶, κD = 1, 10⁻⁶ | NEON | 0.3365 | 0.355 | – | – |

Where `Chosen` lies above 1.10× the best (AVX-512, 687225), the best is `Before` or Auto without waves: W1 at
κD = 1, 10⁻⁶ (1.193; Auto without waves), W1 at κD = 10 and 100, 10⁻³ (1.125, 1.213 over `Before`), W1 at
κD = 30, 10⁻⁸ (1.133), the cube at κD = 1, 10⁻⁸ (1.137), the clusters at κD = 10, 10⁻⁸ (1.193; Auto
without waves), W3 at 10⁶, κD = 100, 10⁻⁸ (1.125). On AVX2 three (1.109–1.157), on NEON five (1.10–1.12,
at 10⁻³ and 10⁻⁶ on 0.017–0.035 s runs). The first AVX-512 job put `Chosen` above 1.10 on four 10⁵ cases,
none of them these but the clusters; the launches' spread at these times is about ±10 % (the cases without a
second plan, §2.1), so a single case above 1.10 by less than that is not separated from noise.

### 2.3 The build

| class, N | `Chosen` ÷ `Before`: build | build + one evaluation | "replan" ÷ `Chosen`'s build |
| --- | --- | --- | --- |
| AVX-512, 10⁵ (72) | 1.196 (1.077–1.412) | 1.099 (0.971–1.246) | 0.306 |
| AVX-512, 10⁶ (36) | 1.323 (1.218–1.446) | 1.154 (1.014–1.335) | 0.256 |
| AVX2, 10⁵ (72) | 1.196 (1.072–1.397) | 1.079 (0.995–1.219) | 0.308 |
| AVX2, 10⁶ (36) | 1.322 (1.221–1.443) | 1.129 (0.983–1.320) | 0.256 |
| NEON, 10⁵ (72; round 2) | 1.364 (1.068–1.569) | 1.245 (1.007–1.508) | 0.358 |
| NEON, 10⁶ (36; round 2) | 1.421 (1.205–1.543) | 1.275 (1.048–1.475) | 0.301 |

The second plan costs one plan build on a fresh `BoxIndex` (W1 at 10⁶, κD = 10, 10⁻⁶, AVX2: plan 0.522 s,
replan 0.524 s, build 1.636 s against `Before`'s 1.144). Evaluations needed to repay it, on the cases where
`Chosen` evaluates faster (the build's difference over the evaluation's): median 3.5 (114 cases, AVX-512;
quartiles 1.7–11), 5.5 (10⁵ sweep), 7.4 (10⁶); AVX2 3.5 and 5.5; NEON 19 (114 cases; quartiles 4.3–34),
21 (10⁵ sweep) and 36 (10⁶). On locust the second plan is as dear as on Kathleen in seconds (W1 at 10⁶,
κD = 10, 10⁻⁶: plan 0.425 s, replan 0.437 s, build 1.313 s against `Before`'s 0.888), but the evaluation
at 72 threads is a third of the build, so it repays later. Round 1's builds were 1.45× (114 cases), 1.47×
and 1.45×; the wave counts' fix took 0.03–0.1 off. Every case built the second plan: the
pricing before the plan almost never matches the operator's choice on a level with leaves (a level within
Batched's crossover that the sparse-level term gives Rotation, or a candidate's grouping).

## 3. Accuracy

### 3.1 The rules on against the rules off under Auto (`accuracy`, CH2.1b's 114 cases)

| class | setting | within ε | the M2L per level the rules off's: cases, largest ratio | above 1.1 |
| --- | --- | --- | --- | ---: |
| AVX-512 | `Before` | yes | 88, 1.063 | 10 |
| AVX-512 | `Chosen` | yes | 88, 1.038 | 10 |
| NEON | `Before` | yes | 97, 1.057 | 11 |
| NEON | `Chosen` | yes | 97, 1.024 | 8 |

Every case above 1.1 runs another M2L on some level with the rules on than with them off (CH2.1d3c1 §4.2's
cause: the waves kept with the rules off, dropped once the V rule removed pairs, or the reverse), at most
0.24 ε. AVX-512 under `Chosen`: W4's clusters at κD = 0.01, 0.1, 1, 10⁻⁸ (1.481; `Before` 1.875) and at
κD = 1000, 10⁻⁶ (5.86; 7.17), the Plummer sphere at κD = 0.01–1, 10⁻⁸ (92.2–92.6; 85.2–85.5), at κD = 10,
10⁻⁸ (14.0) and at κD = 100, 10⁻⁶ (612; 627), the sphere at κD = 10, 10⁻⁸ (1.60; new); the clusters at
κD = 10, 10⁻⁸ left the list (1.361 under `Before`). NEON under `Chosen`: W1 at κD = 0.01–1, 10⁻⁸ (60–93;
64–100), the clusters at κD = 100, 10⁻⁶ (2.21), the Plummer sphere at κD = 10 and 100, 10⁻⁶ (1.77, 176),
the sphere at κD = 1 and 10, 10⁻⁸ (30.0, 6.49); W3 and the cube at κD = 100 and W3 at 10⁶ left it.

### 3.2 At a fixed M2L per level (`fixed`: named Rotation and PlaneWave)

The near rules off and on (`--near-v off,cost --near-wx off,cost`) under named Rotation and PlaneWave on the
114 cases: within ε everywhere; the rules on err at most 1.060× the rules off (AVX-512, 216 runs) and
1.034× (NEON, 220), none above 1.1. (At κD = 1000 PlaneWave keeps no level with waves and reports itself as
Rotation, so those runs count once.) So the rules' bound (CH4.0d2's, a rule against the setting it changes)
holds wherever the M2L per level is held; the cases of §3.1 above it are the choice Auto makes after the V
rule, not the near pairs.

### 3.3 The constant density's worst cases (`worst`, Kathleen 687210)

`helmholtz_boxes --m2l defaults --yukawa-v chosen` on CH2.3d2's trees (W1 at 10⁵ with 16 points per leaf, W2
at n = 10⁵ with the cap at 10× and 100×), κD = 3, 30, 100, 300, 1000, D1's six ε: within ε (the largest
§9.1 error 0.306 ε), the worst box 36.05 ε as under `Before` (CH2.1d3c1's job 687188); 43 of the 90 runs
change their error or worst box, the largest rise of a worst box 5.67 → 7.45 ε (W2 at 10×, κD = 3, 10⁻⁶).

## 4. The fourth Also: named PlaneWave's per-box price on Yukawa (`raised`)

`main` (78368d28, the complex path's `DiagonalCosts::plane_wave` over Yukawa's P2P) against the branch
(Yukawa's own a (p_w + 1)³ + b W (p_w + 1)), named PlaneWave with the cost model's V rule, W1, W3 and W4's
cube and clusters at 10⁵, κD = 1–300, 10⁻⁷ and 10⁻⁸, A B B A (Kathleen 687225): the output differs on 10 of
48 cases (the clusters at every κD; elsewhere no level is raised with leaf pairs to convert), their
evaluation 0.968× (0.893–1.038) and build plus one evaluation 0.96–1.08× `main`'s, the errors at most
1.006×; the 38 others the same bits (evaluation 1.013, 0.896–1.110: the noise). Before c5ae09d6 the serial
wave counts made these builds 1.19–1.35× `main`'s (687224).

## 5. Checks

On the M6 (Apple M6; load 2–10):

| command | result |
| --- | --- |
| `cargo fmt --all -- --check` | passed |
| `cargo clippy -- -D warnings`, `--examples`, `--workspace --all-targets` (also `+stable`) | passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` | passed |
| `cargo test` at opt-level 1 (50d4bf8d) | 1,564 passed |
| `cargo test --workspace` at opt-level 1 (50d4bf8d) | 1,608 passed |
| `run-mpi-tests.sh` at 2 and 4 ranks, opt-level 1 (50d4bf8d) | all passed; `helmholtz_fmm` 114.9 s and 106.7 s |
| `helmholtz_fmm` one rank, opt-level 0 (cb883a8b) | passed, 2,138.5 s at load 2.1–4.8 (CH2.1d3c1 2,009 s at load 2–4.8) |
| `helmholtz_fmm` and `helmholtz` one rank, opt-level 1 (c5ae09d6) | passed (129.2 s; 143 passed) |
| `helmholtz_accuracy` one rank, opt-level 1 | passed (32.4 s) |

Tests added: `the_planned_m2l_is_the_m2l_run` (unbuilt against built, every Yukawa cost and real k under four
settings), `yukawas_raised_crossover_is_its_own_waves_per_box`, `check_yukawa_v_chosen` (four Yukawa
scenarios at three costs: the M2L run is the planned one, each crossover by hand, a second plan only with a
changed price or grouping, `Before`'s bits without one, the buffers not grown, within the bound and
`NEAR_ERROR_BOUND` at the rules off's M2L, 2 threads, the one-rank FMM, `VAfterPlan` on top, named Rotation
unchanged, named PlaneWave's raised levels by `yukawa_raised_crossover`), `check_yukawa_v_price_ignored`
(real and complex k), and in `tetraleaf-validate` `check_near_costs`' `Chosen` run.

## 6. Questions for sign-off

1. **The pricing.** `Chosen` prices each level by the M2L the operator runs (both Alsos), within ε and
   tighter against the rules off, and evaluates 0.97–0.98× `Before` (NEON's named cases 0.68–0.70×,
   AVX2's 0.81×), but its second plan makes the build 1.20–1.32× (x86) and 1.36–1.42× (NEON), and the build
   plus one evaluation 1.08–1.15× and 1.23–1.28× (repaid after a median 3.5–7 evaluations on x86, 19–36 on
   NEON). Recommended: keep `Before` the default and `Chosen` opt-in, the Alsos accepted with their measured
   cost under the default (`Before` ÷ best 1.046–1.051 on the 10⁵ sweeps, at most
   1.47), and a follow-up off the priority list (CH2.1d3c3: the operator's choice predicted before the plan
   from the octree's keys, as CH4.3b2d's `PerBox` counts a raised level's V lists, so that one plan prices
   by the M2L run). Alternatives: adopt `Chosen` as the default now (for FMMs evaluated more than a few
   times per build); or put CH2.1d3c3 on the list before CH2.5.
2. **The near rules' bound under Auto on Yukawa.** At a fixed M2L per level the rules on err at most
   1.060× (x86) and 1.034× (NEON) the rules off; the cases above 1.1× under Auto each change the M2L of some
   level and stay within ε (at most 0.24 ε). Recommended: read `NEAR_ERROR_BOUND` at a fixed M2L per level
   (CH4.0d2's comparison of a rule with the setting it changes) and accept the cases where Auto's choice
   changes as named here (the third Also). Alternative: hold Auto to it and price so that the choice holds
   (`Chosen` removes three of NEON's eleven and none of AVX-512's ten).
3. **Yukawa's per-box price under named PlaneWave** (the fourth Also): adopt as built (evaluation 0.968×,
   errors at most 1.006× `main`'s on the cases it changes). Alternative: keep the complex path's.

Signed off 2026-12-03 by the user, "Q1–3 as recommended".
