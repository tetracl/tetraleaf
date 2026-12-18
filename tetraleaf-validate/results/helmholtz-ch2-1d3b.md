# Helmholtz CH2.1d3b: Auto's waves on Yukawa by a cost model

Task: docs/helmholtz/tasks/CH2.1d3b.md (roadmap CH2.1d3b, CH2.1d3's second part; item 15 of the
priority list, Yukawa on the host; proposal §10 CH2.1, §5.3, §5.5). The code is
`tetraleaf_exec::helmholtz::{YukawaM2lCosts, yukawa_m2l_costs, yukawa_wave_choice}` and the operator's
level choice (module docs, "Yukawa"). Raw outputs are in `~/projects/fmm-archive/kathleen/runs/ch2-1d3b/`
and `~/projects/fmm-archive/locust/runs/ch2-1d3b/`, beside CH2.1d3a's levels in `…/ch2-1d3a/`; the
launches are `tools/helmholtz/tasks/ch2-1d3b-runs.sh`'s (and `ch2-1d3a-runs.sh levels` for this task's new
levels), the tables `tools/helmholtz/tasks/ch2-1d3b-tables.py`'s (`fit`, `choice`, `sweep`, `time`,
`accuracy`, `worst`).

## 0. Summary

- **The rule.** `HelmholtzM2l::Auto` on Yukawa (with its waves, the default; f64) takes every level that
  PlaneWave's rule gives a quadrature (CH2.1d2b's precision from the level's tolerance ε_l, raised to
  p_w where ε_l < 10⁻⁶) as a candidate, at any degree and Im κ_l in the tables. After the plan a
  candidate keeps its waves where a cost model of the machine class puts the waves at p_w at most the
  M2L that CH2.1d3a's Batched rule gives the level at p_l (Batched or Rotation), on the level's agreed V
  lists, and the level has V pairs; else that M2L at p_l, not raised. The model, in thread-ns of a
  level call (wall × threads), with q = p + 1, t the boxes with a V row, P the V pairs, W the
  quadrature's waves per direction (`Quadrature::wave_count`, which damping cuts) and m̂ Batched's
  columns per read: waves t (a q³ + b W q) + c P W; Rotation t a q² + P (b + c q³); Batched
  q⁴ (P (a + b/max(m̂, ½)) + c t + 316 d). AVX-512, AVX2 and NEON have constants of their own (§2).
- **Pair evidence.** Unchanged from CH2.1d2 and CH2.1d2b: their pairs are within the stated error on
  every imaginary-axis domain, so this time rule moves no numerics of its own. The FMM's errors
  confirm it (§5).
- **The choice on the measured levels** (§3; 518 candidate levels on each x86 class and 541 on NEON, the
  levels of CH2.1d3a and this task at 10⁵ and 10⁶): the sum of the chosen levels' M2L times is
  1.017× (AVX-512), 1.013× (AVX2) and 1.007× (NEON) the sum of each level's best of the two. Auto
  without waves, CH2.1d3a's rule, is 1.259×, 1.244× and 1.766×, and the waves everywhere 1.836×,
  1.742× and 1.703×. A fit on CH2.1d3a's levels alone, checked on this task's new levels (held out:
  κD 3, 30, 300 and ε 10⁻⁴, 10⁻⁵, 10⁻⁷), gives 1.039×, 1.022× and 1.013× there, against 1.534×,
  1.495× and 1.322× for Auto without waves.
- **Time** (§4, one setting per launch, A B B A). Against Auto without waves:
  - CH2.1b's 114 cases on Kathleen (AVX-512, 1 × 40): 0.945× by geometric mean (0.973 at 10⁻³, 0.990 at
    10⁻⁶, 0.869 at 10⁻⁸), at most 1.139.
  - On locust (NEON, 1 × 72): 0.977× (0.995, 0.993, 0.941), at most 1.168.
  - At 10⁵ over κD 1–300: 0.891× (AVX-512), 0.922× (AVX2), 0.949× (NEON, 1 × 72).
  - At 10⁶: 0.895× (AVX-512), 0.922× (AVX2), 0.902× (NEON).
  - Against the best of the rule, Auto without waves and PlaneWave per case: 1.023×, 1.036×, 1.045× at
    10⁵.
  - The 30 sweep cases above 1.10 (of 324) are named in §4.3:
    - 15 from the V rule's grouping per (parent, source) on candidate levels the model then leaves (up
      to 1.22×, AVX2);
    - 7 from the V rule's price where every candidate keeps its waves (NEON, up to 1.66× PlaneWave);
    - 7 where PlaneWave was faster on levels the model left;
    - 1 launch drift.
- **Accuracy** (§5): CH2.1b's 114 cases within ε (at most 0.219 ε), 0.645× Rotation's errors by
  geometric mean, above 1.1× on 9 (at most 2.03×), each named. The constant density's 90 worst cases
  on CH2.3d2's trees are within ε (at most 0.312 ε), and the worst box falls from 70.51 ε to 36.05 ε.
- **The waves' halving** (§6): where Auto keeps waves they take a median 0.15–0.33 of the evaluation
  (at most 0.48), so halving them by conjugate symmetry would save about an eighth of such an
  evaluation, a quarter at most: recommended as a task of its own, off the priority list
  (question 3).
- **D8's bound Im κ_l < 5π** is not applied to Yukawa (§7; question 2): the kept levels beyond it
  save 17 % of the rule's M2L gain on x86 (502 of 2,949 ms over the measured levels) and 2.5 % on NEON,
  within ε and named where above 1.1× Rotation's.

## 1. Setup

- **Machines.**
  - Kathleen: one exclusive node (2 × 20 Cascade Lake cores, AVX-512), `singlenode`, with the slow
    nodes c11b-004 and c11b-013 excluded.
    - Job 687116 (node-c11a-076): this task's `levels`, AVX-512 and AVX2.
    - Job 687121 (node-c11a-076): `sweep`, `sweep-large`, `accuracy`, `time`, `worst` on AVX-512.
    - Job 687122 (node-c11a-078): `sweep` and `sweep-large` with `--p2p avx2`.
  - locust (GH200, 72 Neoverse V2 cores, NEON), behind the quiet gate (`GATE=1`; other processes at
    most 4 % of a core): `levels`, then `sweep`, `sweep-large` and `time`.
  - The archives' levels are CH2.1d3a's jobs 687034, 687035, 687063 and 687064 and locust's batches 1–6.
- **Builds.** Release, BLAS threads 1, one rank × every core. `levels` ran named methods
  (`rotation`, `batched-fused`, `planewave`) at 2e31cde5, which do not read the model. The verification
  stages ran at 179752a4, the constants and the V rule's pricing of this report. Two earlier
  verification rounds were cancelled when their sweeps showed the pricing's effect (§4.3).
- **The harness.** On Yukawa `helmholtz_accuracy --m2l auto` is CH2.1d3a's rule (Auto's waves named off)
  and `auto-pw` this task's (the library's default); the table "Yukawa's waves" of `--levels` prints each
  candidate's choice. Yukawa as `--kd 0 --kim κ` (D = 1), real charges, gradients, the library's degrees
  (the Yukawa term) and pruning, the V and W/X rules of the cost model.

## 2. The model and its fit

Per class, least squares relative to each level's measured thread-ns. The data are every level with V
pairs of the named-method launches (a/b launches averaged), the waves from `planewave` at their degree
p_w, Rotation's and Batched's at p_l. t is the "Diagonal-form scratch" table's targets at one rank (the
boxes with a V row), and m̂ is the level's columns per read (`LevelShape::batched_columns`).

| class | waves a, b, c | Rotation a, b, c | Batched a, b, c, d | levels (waves, Rotation, Batched) |
| --- | --- | --- | --- | --- |
| AVX-512 | 12.13, 39.98, 2.673 | 426.9, 1257, 4.391 | 0.1277, 0.7409, 1.885, 1.439 | 528, 538, 418 |
| AVX2 | 12.54, 39.27, 2.784 | 441.5, 1117, 4.347 | 0.1775, 0.6561, 3.064, 1.289 | 528, 538, 418 |
| NEON | 3.901, 8.973, 1.182 | 276.4, 266.1, 1.401 | 0.07909, 0.264, 3.354, 1.056 | 557, 546, 359 |

Prediction over measurement, 10th, 50th and 90th percentile:

| class | waves | Rotation | Batched |
| --- | --- | --- | --- |
| AVX-512 | 0.25, 0.89, 1.25 | 0.27, 0.96, 1.17 | 0.18, 0.54, 1.33 |
| AVX2 | 0.24, 0.87, 1.24 | 0.26, 0.95, 1.18 | 0.13, 0.52, 1.32 |
| NEON | 0.11, 0.79, 1.25 | 0.18, 0.93, 1.16 | 0.17, 0.58, 1.24 |

The models fit the large levels within about ±25 % and under-predict the few-box levels at full
threads, where a level call cannot use every thread (CH2.1d3a §3.1). The waves and Rotation are
centred near 1 (medians 0.79–0.89 and 0.93–0.96). Batched is centred at 0.52–0.58: its form fits the
large Batched levels but under-predicts the many few-box and mid-size levels at full threads by about
1.6× relative to the waves. So against Batched the model keeps the waves too rarely, which gives §3's
largest x86 misses (levels 2 and 3 left to Batched at 10⁻⁵). Forms with fewer terms were tried on
CH2.1d3a's levels: t (a q³ + b W q) alone left the waves 0.42–2.15× off on levels of few or many pairs
per box, which the P W term (merge and shift's sums over slots) mends. The model reads no thread count
(constraint 9); the scalar kernel and the M6 take NEON's constants, unmeasured. Batched's dense budget is
not modelled (a level the budget refuses runs Rotation, whose model is the larger).

## 3. The choice on the measured levels

`ch2-1d3b-tables.py choice` (the library's constants) and `fit … --hold` (CH2.1d3a's levels fitted, this
task's new levels held out). A candidate level is one PlaneWave runs with waves and V pairs; its other
M2L is the Batched rule's mirror (CH2.1d3a's constants) on the Rotation launch's degree and m̂. A miss is
a level whose chosen M2L takes over 1.1× and 0.2 ms more than the better of the two.

| class | candidate levels | model keeps waves | waves measured faster | chosen ÷ best | Auto without waves ÷ best | waves everywhere ÷ best | misses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | 518 | 87 | 116 | 1.017 | 1.259 | 1.836 | 26 |
| AVX2 | 518 | 93 | 107 | 1.013 | 1.244 | 1.742 | 22 |
| NEON | 541 | 168 | 158 | 1.007 | 1.766 | 1.703 | 22 |
| AVX-512, held out | 203 | 39 | 57 | 1.039 | 1.534 | 1.648 | 16 |
| AVX2, held out | 203 | 39 | 53 | 1.022 | 1.495 | 1.618 | 11 |
| NEON, held out | 243 | 57 | 65 | 1.013 | 1.322 | 1.612 | 13 |

The misses (the full lists in `choice`'s output), by kind:

- **Levels left to Batched** (x86 at ε = 10⁻⁴–10⁻⁵, p 9–14; NEON at p 9–10). The largest are on
  AVX-512:
  - level 3 of the cube and W3 (512 boxes, 53,352 pairs) at κD = 10, 10⁻⁵: 1.62–1.97×, 10–15 ms each,
    the largest absolute losses after the clusters' level 8 below;
  - level 2 (64 boxes): 2.0–4.9×, 2–9 ms each.

  This is Batched's model bias (§2) on top of CH2.1d3a's few-box residual.
- **Undamped raised levels left to Rotation, near the crossing** (κD ≤ 100, 10⁻⁵–10⁻⁸, the waves at
  p_w = 28–32 against Rotation at p_l = 17–29): 1.10–1.8×. The largest absolute loss of all is 40–43 ms
  (1.13–1.14×) on the clusters' level 8 at 10⁶ (7,370 boxes, 309,284 pairs).
- **Waves kept that lose:**
  - damped few-pair levels: the clusters at κD 10–300, 4–836 V pairs, up to 5.66× on NEON at level 9
    (4 pairs, W = 2,844, 1.28 ms lost). The per-box term under-predicts the waves at few boxes;
  - undamped many-pair levels on NEON: W1 at κD = 1, 10⁻⁶, level 4 (53,289 pairs, p = 15), 1.42–1.69×,
    2–3 ms.

## 4. Time

### 4.1 CH2.1b's 114 cases (Kathleen, AVX-512, 1 × 40)

`time`: each case's evaluation under `auto-pw` (the rule) and `auto` (Auto without waves), one setting and
ε per launch, A B B A, the mean of the two launches each. Geometric mean 0.945, min 0.399 (W4's cube
and W3 at κD = 100, 10⁻⁸: 0.399, 0.406, where the damped levels keep cheap waves), max 1.139; by ε 0.973
(10⁻³), 0.990 (10⁻⁶), 0.869 (10⁻⁸). Above 1.10: W4's sphere at κD = 10, 10⁻⁶ (1.139), the clusters at
κD = 1000 and at κD 0.01, 0.1 and 10, 10⁻⁶ and 10⁻⁸ (1.103–1.134).

On locust (NEON, 1 × 72; three contended launches repeated by the gate) the geometric mean is 0.977, min
0.588, max 1.168; by ε 0.995 (10⁻³), 0.993 (10⁻⁶), 0.941 (10⁻⁸). The ten cases above 1.10 are all at
10⁻⁶, and every one has a plan whose conversions differ from Auto without waves' (§4.3):
- near Laplace, W1 and W4's sphere at κD 0.01–1 (1.149–1.168), 3 of 4 candidates kept: the V rule's price
  on the kept levels and its grouping on the one left;
- W3 and W4's cube at κD 0.01–1 (1.105–1.109), every candidate kept: the V rule's price;
- W4's Plummer sphere at κD = 100 (1.113), 3 of 6 kept.

### 4.2 The sweep: the rule against Auto without waves and PlaneWave

`sweep` (W1, W3 and W4's cube and clusters; 10⁵ at κD 1, 3, 10, 30, 100, 300 and 10⁻³, 10⁻⁶, 10⁻⁸; 10⁶ at κD
1, 10, 100), one setting per launch, A B B A:

| class, N | cases | rule ÷ best of three (gmean, largest) | rule ÷ Auto without waves (gmean, min–max) | above 1.10 | waves' share of the evaluation where kept (median, largest) |
| --- | ---: | --- | --- | ---: | --- |
| AVX-512, 10⁵ | 72 | 1.023, 1.136 | 0.891, 0.365–1.136 | 6 | 0.27, 0.48 |
| AVX2, 10⁵ | 72 | 1.036, 1.219 | 0.922, 0.478–1.219 | 8 | 0.25, 0.37 |
| NEON, 10⁵ | 72 | 1.045, 1.664 | 0.949, 0.531–1.198 | 7 | 0.15, 0.30 |
| AVX-512, 10⁶ | 36 | 1.019, 1.118 | 0.895, 0.449–1.113 | 2 | 0.33, 0.43 |
| AVX2, 10⁶ | 36 | 1.032, 1.298 | 0.922, 0.539–1.142 | 3 | 0.22, 0.34 |
| NEON, 10⁶ | 36 | 1.032, 1.254 | 0.902, 0.585–1.086 | 4 | 0.11, 0.44 |

### 4.3 The V rule on candidate levels, and the cases above 1.10

The builder's V rule decides before the plan which V pairs between leaves convert to P2P. It reads the
levels with waves from `wave_levels`, which on Yukawa are now the candidates; the operator's choice
comes after the plan. Three pricings were run (the cancelled rounds' outputs are archived in
`~/projects/fmm-archive/{kathleen,locust}/runs/ch2-1d3b-old` and `-old2`):

1. **As waves at p_w** (as for real k; the per-box price on raised levels), the first verification round
   at f8216424: wherever the operator then dropped the waves, the plan had converted far more pairs
   (W1 at κD = 3, 10⁻⁶ on AVX2: 44,976 of 45,720 against Auto's 22,014; P2P 0.103 s against 0.042 s), up
   to 1.555× Auto without waves with no waves kept.
2. **At the cheaper of the waves and the Batched rule's M2L** (b0b4e836): the real path's waves price
   in `VCosts` lies below Yukawa's Rotation, so the plan converted fewer pairs than Auto's (the clusters at
   κD = 300, 10⁻⁶: 99,541 against 146,834; M2L 0.205 s against 0.094 s), up to 1.41×.
3. **As the Batched rule's M2L** (179752a4, adopted): Auto without waves' price. Where the model drops
   candidates, the plan still differs from Auto's by the V rule's grouping per (parent, source) on the
   candidate levels, which merge and shift needs wherever waves may run. The grouping converts other
   pairs than Auto's per-pair rule, fewer or more: on the clusters at κD = 3 the plan holds 61,924 V
   pairs against 43,240 (∇φ 1.265× Rotation's, §5); on W1 at κD = 300, 10⁻⁶ (AVX2) it converts 35,671
   against 30,782 on the dropped leaf level 4, and P2P takes 0.088 s against 0.055 s while the level with
   waves gains 7 ms.

Where the model keeps every candidate, pricing as the Batched rule's M2L converts pairs that the waves
would take cheaper. W3 and W4's cube at κD = 1, 10⁻⁶ on NEON: PlaneWave's plan converts none, the rule's
467,038, and PlaneWave runs 0.60× the rule. Pricing each level by the M2L the operator runs needs the
operator's choice before the plan, or a second plan (`VAfterPlan`'s); that is CH2.1d3c's (its Also,
extended in the roadmap). Question 4.

Every sweep case above 1.10 against the best of the three, with its cause (`sweep`'s last column, from
the levels kept, the plan's conversions and the checksums against Auto without waves):

| class, N | case | rule ÷ best | rule ÷ Auto without waves | kept | cause |
| --- | --- | ---: | ---: | --- | --- |
| AVX-512, 10⁵ | W1, κD = 100, 10⁻⁶ | 1.110 | 1.110 | 1/3 | grouping on the levels left |
| | W3, κD = 1, 10⁻⁸ | 1.103 | 0.873 | 1/2 | PlaneWave faster on a level left |
| | clusters, κD = 3, 10⁻⁸ | 1.136 | 1.136 | 0/6 | grouping |
| | clusters, κD = 3, 10⁻⁶ | 1.109 | 1.109 | 0/6 | grouping |
| | clusters, κD = 10, 10⁻⁸ | 1.118 | 1.118 | 1/6 | grouping on the levels left |
| | cube, κD = 10, 10⁻⁶ | 1.120 | 1.120 | 0/2 | drift (Auto without waves' output) |
| AVX2, 10⁵ | W1, κD = 1, 10⁻⁸ | 1.162 | 1.162 | 0/3 | grouping |
| | W1, κD = 1, 10⁻⁶ | 1.105 | 1.105 | 1/3 | grouping on the levels left |
| | W1, κD = 3, 10⁻⁸ | 1.203 | 1.203 | 0/3 | grouping |
| | W1, κD = 10, 10⁻⁶ | 1.122 | 1.122 | 0/3 | grouping |
| | W1, κD = 30, 10⁻⁶ | 1.219 | 1.219 | 0/3 | grouping |
| | W1, κD = 100, 10⁻⁶ | 1.186 | 1.186 | 1/3 | grouping on the levels left |
| | W1, κD = 300, 10⁻⁶ | 1.217 | 1.217 | 1/2 | grouping on the levels left |
| | clusters, κD = 3, 10⁻⁸ | 1.127 | 1.127 | 0/6 | grouping |
| NEON, 10⁵ | W1, κD = 1, 10⁻⁶ | 1.198 | 1.198 | 3/4 | grouping on the levels left |
| | W1, κD = 100, 10⁻⁸ | 1.194 | 0.959 | 3/3 | the V rule's price |
| | W1, κD = 300, 10⁻⁸ | 1.364 | 0.877 | 2/2 | the V rule's price |
| | W3, κD = 1, 10⁻⁶ | 1.653 | 1.106 | 3/3 | the V rule's price |
| | clusters, κD = 100, 10⁻⁸ | 1.104 | 0.854 | 3/6 | PlaneWave faster on a level left |
| | clusters, κD = 300, 10⁻⁸ | 1.162 | 0.812 | 5/5 | the V rule's price |
| | cube, κD = 1, 10⁻⁶ | 1.664 | 1.101 | 3/3 | the V rule's price |
| AVX-512, 10⁶ | W1, κD = 1, 10⁻⁸ | 1.113 | 1.113 | 0/5 | grouping |
| | clusters, κD = 1, 10⁻⁶ | 1.118 | 0.871 | 3/7 | PlaneWave faster on a level left |
| AVX2, 10⁶ | W1, κD = 1, 10⁻⁶ | 1.142 | 1.142 | 1/5 | grouping on the levels left |
| | clusters, κD = 1, 10⁻⁶ | 1.187 | 0.870 | 3/7 | PlaneWave faster on a level left |
| | clusters, κD = 100, 10⁻⁸ | 1.298 | 0.805 | 3/7 | PlaneWave faster on a level left |
| NEON, 10⁶ | W3, κD = 1, 10⁻⁶ | 1.165 | 0.586 | 4/4 | the V rule's price |
| | clusters, κD = 10, 10⁻⁸ | 1.110 | 0.728 | 4/7 | PlaneWave faster on a level left |
| | clusters, κD = 100, 10⁻⁸ | 1.254 | 0.654 | 5/7 | PlaneWave faster on a level left |
| | cube, κD = 1, 10⁻⁶ | 1.164 | 0.585 | 4/4 | the V rule's price |

Against Auto without waves, then, the rule is at most 1.219× (AVX2, W1 at κD = 30, 10⁻⁶). Of the cases
above 1.10 there, all but three come from the grouping: NEON's W3 and cube at κD = 1, 10⁻⁶ (1.106, 1.101)
come from the V rule's price, and one is drift. Where PlaneWave's levels are faster, the rule loses only
against PlaneWave. The drift case gives Auto without waves' checksum (0.10 and 0.11 s against 0.09 and 0.10 s: the harness's
10 ms resolution and Kathleen's launch-to-launch drift, CH2.1d3a's 0.82–1.15×).

## 5. Accuracy

### 5.1 CH2.1b's 114 cases (Kathleen; `accuracy`: `--m2l rotation,auto,auto-pw`, one launch per workload
and κD)

All within ε, the largest error 0.219 ε. The rule's errors over Rotation's are 0.645× by geometric mean
(φ and ∇φ), above 1.1× on 9:

| case | ε | rule ÷ Rotation, φ / ∇φ | Auto without waves ÷ Rotation | cause |
| --- | --- | --- | --- | --- |
| W1, κD = 0.01 | 10⁻⁶ | 1.010 / 1.103 | 1.000 / 1.000 | near Laplace, iprec 2 at the level's degree (CH2.1d2b's named) |
| W1, κD = 0.1 | 10⁻⁶ | 1.010 / 1.102 | 1.000 / 1.000 | the same |
| W1, κD = 100 | 10⁻³ | 1.090 / 1.131 | 1.072 / 1.059 | ε_l ≥ 10⁻⁶ at iprec 2 (CH2.1d2b's named); errors 10⁻³ ε |
| W4 clusters, κD = 0.01 | 10⁻⁸ | 1.046 / 1.265 | 1.000 / 1.000 | no waves kept; the V rule's grouping on candidates (§4.3) leaves 61,924 V pairs on Rotation against 43,240; 0.066 ε |
| W4 clusters, κD = 0.1 | 10⁻⁸ | 1.043 / 1.265 | 1.000 / 1.000 | the same |
| W4 clusters, κD = 1 | 10⁻⁸ | 1.042 / 1.265 | 1.000 / 1.000 | the same |
| W4 clusters, κD = 1000 | 10⁻⁶ | 0.994 / 1.488 | 1.000 / 1.000 | strongly damped; errors below 10⁻³ ε |
| W4 clusters, κD = 1000 | 10⁻⁸ | 2.031 / 1.072 | 1.000 / 1.000 | the 10⁻⁸ clamp (CH2.1d2b's named: 2.161 under PlaneWave) |
| W4 Plummer, κD = 1000 | 10⁻³ | 1.413 / 1.581 | 1.116 / 1.205 | ε_l ≥ 10⁻⁶ at iprec 2 (CH2.1d2b's named); errors below 10⁻⁴ ε |

The rest of CH2.1d2b's named misses fall below 1.1 here: W1 at κD = 1, 10⁻⁶ (1.025/1.096), and the
clusters near Laplace at 10⁻⁶ (1.008/0.965, the model keeping one level's waves of six).

### 5.2 The worst cases (Kathleen; `worst`: `helmholtz_boxes --m2l defaults`)

CH2.3d2's trees (W1 at 10⁵ with 16 points per leaf, W2 at n = 10⁵ with the cap at 10× and 100×), κD 3, 30, 100,
300, 1000, the constant density, D1's six ε: 90 runs, against CH2.1d3a's `worst` (the defaults before:
Auto without waves). All within ε (the largest §9.1 error 0.312 ε). The worst box is lower on 35 runs and
higher on 16, the largest 36.05 ε (W1@16, κD = 300, 10⁻⁶; 37.67 ε before) against 70.51 ε before (W1@16,
κD = 300, 10⁻⁸), within CH2.3d2's 86.5 ε.

### 5.3 Real and complex k

No code of theirs changed: `wave_levels`, the V rule and the operator's choice differ from `main` only on
Yukawa (`k_root.re == 0`), and every real and complex test kept its bits (`/verify`, §8).

## 6. The waves' halving

The waves are complex on Yukawa's real path: their conjugate symmetry could halve the outgoing waves,
merge and shift, and the conversions (CH2.1d2's question 3). Where the rule keeps waves, their level
calls take a median 0.27, 0.25 and 0.15 of the evaluation at 10⁵ (AVX-512, AVX2, NEON) and 0.33 and 0.22
at 10⁶ (x86), at most 0.48. Halving them saves at most half of that, about 7–16 % of such an evaluation
(a quarter at most), and nothing where Auto keeps none. Recommendation (question 3): a task of its own,
off the priority list.

## 7. The bound on Im κ_l

D8 bounds Auto's waves at Im κ_l < 5π for real and complex k (CH6.2g §3: from 5π the field across a V offset
is below 2·10⁻¹⁴ of the near field and the counts' chains err 10⁻⁹–10⁻⁵ absolute). On Yukawa CH2.1d2 found
the pairs within the stated error on every imaginary-axis domain to 12π, and the FMM within ε. The rule
takes candidates to the tables' edge. Over the measured levels it keeps 28 levels at Im κ_l ≥ 5π on each
x86 class and 20 on NEON. They save 502 of the 2,949 ms (AVX-512) and 461 of 2,957 ms (AVX2) that the
choice saves over Auto without waves, and 103 of 4,080 ms on NEON. The accuracy runs include them (κD 100–1000:
§5.1's damped rows are within ε, those above 1.1× with errors below 10⁻³ ε). Question 2.

## 8. Checks

`/verify` on the M6 (the branch at 179752a4 unless named):
- `cargo fmt --all -- --check`, `cargo clippy -- -D warnings`, `cargo clippy --examples`, `cargo doc
  --no-deps` (`-D warnings`), `cargo clippy --workspace --all-targets` and `+stable`: passed.
- At opt-level 1: `cargo test` (1,561 passed) and `cargo test --workspace` (1,605 passed) at 3dbd2b37,
  before the V rule's final pricing; after it `cargo test -p tetraleaf-exec -p tetraleaf-validate` passed
  at b0b4e836 and `helmholtz_fmm` (131 s), the operator's unit tests and `tests/helmholtz` at 179752a4.
- The MPI list (`run-mpi-tests.sh`) at 2 and 4 ranks: passed (`helmholtz_fmm` 105.3 s and 99.6 s), at
  b0b4e836.
- `helmholtz_fmm` at opt-level 0, one rank: 2,003 s at load 2.2–4.6 (CH2.1d3a 2,577 s at load 10–14), at
  b0b4e836; over the crate's one-minute budget, as before.
- `wave_levels_are_the_operators` (debug): 56 s, 43.5 s before (Yukawa's candidates under Auto).

Out of scope: the constant density's worst cases are run for accuracy only (§5.2), not timed; the time
runs are CH2.1b's 114 cases and the sweeps.

## 9. Pending

None.

## 10. Questions for sign-off

Signed off 2026-12-03, the user on #292: "Q1-4 as recommended".

1. **Adopt the rule** as Auto's default on Yukawa, with the constants of §2 per class (AVX-512, AVX2,
   NEON; the scalar kernel and the M6 NEON's)? Recommended: yes (0.945× on the 114 cases, 0.89–0.95× on
   the sweeps; within ε, 0.645× Rotation's errors).
2. **No 5π bound on Yukawa's candidates** (the tables' range, as PlaneWave), or D8's bound? Recommended:
   no bound (17 % of the gain on x86, within ε, the pairs within the stated error to 12π).
3. **The waves' halving**: a task of its own off the priority list (CH2.1d3d), or on it? Recommended:
   off (at most about a quarter of an evaluation where the waves are kept).
4. **The V rule on candidate levels**: price them as the Batched rule's M2L (adopted; the grouping on
   candidates the model leaves costs up to 1.22× Auto without waves, 15 of 324 sweep cases above
   1.10) and leave pricing by the M2L the operator runs, and the grouping on dropped candidates, to
   CH2.1d3c? Recommended: yes.
