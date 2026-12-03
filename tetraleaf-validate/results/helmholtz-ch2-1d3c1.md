# Helmholtz CH2.1d3c1: Yukawa's near-rule constants

Task: docs/helmholtz/tasks/CH2.1d3c1.md (roadmap CH2.1d3c1, CH2.1d3c's first part; item 15 of the
priority list, Yukawa on the host; proposal §5.5, §6.3). The code is
`tetraleaf_exec::helmholtz::{YUKAWA_V_COSTS_X86, YUKAWA_V_COSTS_NEON, YUKAWA_WX_COSTS_X86,
YUKAWA_WX_COSTS_NEON, v_costs_for, wx_costs_for}`, `VCosts::p2p_potential_share`,
`HelmholtzFmmBuilder::wx_costs` and `HelmholtzFmm::wx_crossovers`. Raw outputs are in
`~/projects/fmm-archive/kathleen/runs/ch2-1d3c1/` and `~/projects/fmm-archive/locust/runs/ch2-1d3c1/`; the
launches are `tools/helmholtz/ch2-1d3c1-runs.sh`'s, the tables `tools/helmholtz/ch2-1d3c1-tables.py`'s
(`fit`, `potential`, `time`, `accuracy`, `worst`).

## 0. Summary

- **The change.** Since CH2.1b the V, W and X near rules on Yukawa read the complex path's constants
  (CH4.0d2's `VCosts`, CH4.0d3's `WxCosts`: complex charges, two planes). They now read Yukawa's own,
  measured on its real one-plane path per machine class: `v_costs_for(kind, isa)` and
  `wx_costs_for(kind, isa)` give Yukawa's on Yukawa and the complex path's, unchanged, on real and
  complex k. The P2P's share without gradients became a field of `VCosts` (`p2p_potential_share`), since
  Yukawa's differs (0.79 and 0.76 against 0.67).
- **The constants** (§2; thread-ns, q = p + 1), fitted as CH4.0d2 and CH4.0d3 fitted the complex path's:

  | class | P2P | share without ∇ | Rotation per pair | Batched per pair | waves per pair | M2P per point | P2L per point |
  | --- | ---: | ---: | --- | --- | --- | --- | --- |
  | x86, Yukawa (Kathleen) | 4.4 | 0.79 | 1700 + 4.2 q³ | 0.16 q⁴ | 50 q_w² | 730 + 25.8 q² | 330 + 8.2 q² |
  | x86, complex (CH4.0d2/d3) | 6.5 | 0.67 | 800 + 6.0 q³ | 0.25 q⁴ | 30 q_w² | 274 + 26.4 q² | 339 + 7.85 q² |
  | NEON, Yukawa (locust) | 9.0 | 0.76 | 270 + 1.46 q³ | 0.059 q⁴ | 15 q_w² | 30 + 14.2 q² | 80 + 4.7 q² |
  | NEON, complex (CH4.0d2/d3) | 14.0 | 0.67 | 600 + 2.5 q³ | 0.07 q⁴ | 6 q_w² | 20.2 q² | 129 + 5.67 q² |

  Yukawa's P2P (one real column, with its exponential) costs 0.68× (x86) and 0.64× (NEON) the complex
  path's per interaction; its M2L per pair is close to the complex path's at moderate p on x86 (Rotation
  3.84 µs against 3.87 at p = 7, 18.8 against 25.4 at p = 15) and lower on NEON; its M2P and P2L per point
  are near the complex path's. So the crossovers move by factors of 0.9–1.6: at p = 15 Rotation's from
  3,900 to 4,300 n_s n_t on x86 (NEON 770 to 690), Batched's 2,500 to 2,400 (330 to 430), N_W 1,100 to
  1,700 points (370 to 400), N_X 360 to 550 (110 to 140).
- **Time** (§3; CH2.1b's 114 cases and 36 cases at 10⁶ under the defaults, one setting per launch, A B B A):
  on Kathleen (AVX-512, 1 × 40) Yukawa's constants run 0.998× the complex path's by geometric mean (0.992,
  0.996, 1.006 at 10⁻³, 10⁻⁶, 10⁻⁸; build plus evaluation 0.999×). Where the pairs converted differ the
  ratio is 0.998 (91 cases, 0.875–1.167), where they are the same 0.997 (56 cases, 0.893–1.167): the
  launches' noise at the harness's 5–10 ms resolution spans the whole range. On locust (NEON, 1 × 72):
  NEON_TIME.
- **Accuracy** (§4): Yukawa's constants' errors within 1.034× the complex path's on every case
  (geometric mean 1.000), all within ε. Against the rules off: within ε on all 114 cases and within
  1.063× on the 88 whose M2L per level is the rules off's; ten cases lie above `NEAR_ERROR_BOUND` (1.1),
  each where Auto's choice after the plan takes other M2L on some level once the V rule removed pairs
  (the waves dropped for Rotation at p_l: the rules off's raised waves are far more accurate than ε, up
  to 627× the error with the rules on, which stays at 3.6·10⁻⁹ against ε = 10⁻⁶). They are as large under
  the complex path's constants (within 1.034× of them), so they predate this task: CH2.1d3c2's pricing
  question, its Also (question 2). The constant density's worst cases (CH2.3d2's trees, D1's six ε) are
  unchanged within ε, the worst box 36.05 ε as at CH2.1d3b.
- **Recommendation** (§6): adopt Yukawa's constants (question 1): measured on the path they price,
  neutral in time and accuracy on the cases run, and the potential share per path.

## 1. Setup

- **Machines.**
  - Kathleen: one exclusive node (2 × 20 Cascade Lake cores, AVX-512), `singlenode`, slow nodes c11b-004
    and c11b-013 excluded. Job 687127 (node-c11a-084, at d5c0f619: `calibrate`, `potential`; named
    settings, which read no constants), job 687159 (node-c11b-032, at ddfb6b2c, x86's constants:
    `accuracy`, `time`, `large`, `worst`).
  - locust (GH200, 72 Neoverse V2 cores, NEON), behind the quiet gate (`GATE=1`, other processes at most
    4 % of a core, no launch contended): `calibrate` and `potential` at d5c0f619; `time` and `large` at
    db7b055a, NEON's constants.
- **Builds.** Release, BLAS threads 1, one rank × every core. Yukawa as `--kd 0 --kim κ`, real charges,
  gradients (but `potential`), the library's degrees and pruning.
- **Calibration** (`calibrate`): W1, W3 and W4's four distributions at 10⁵, each at the library's leaf
  size and at 64 points per leaf, κD = 1, 10, 100, ε = 10⁻³, 10⁻⁶, 10⁻⁸, the W and X rule off, Rotation
  and fused Batched (and at 10⁻⁶ and 10⁻⁸ PlaneWave) each with the V rule off and with every V pair
  between leaves converted (`--near-v inf`), each setting a launch of its own, A B B A: 1,168 launches per
  machine, all exit 0. `potential`: W4's cube and Plummer sphere at κD = 1, 10, ε = 10⁻⁶, Rotation with
  the V rule off and on, without gradients.
- **Verification.** `time`: CH2.1b's 114 cases under the defaults (`--m2l auto-pw`, the V, W and X rules
  of the cost model), `--near-costs machine` (Yukawa's, the library's) against `complex` (the complex
  path's named), one setting and ε per launch, A B B A, two evaluations; `large` the same on W1, W3, W4's
  cube and clusters at 10⁶, κD = 1, 10, 100, ε = 10⁻³, 10⁻⁶, 10⁻⁸. `accuracy`: the 114 cases with the
  rules off and on (`--near-v off,cost --near-wx off,cost`). `worst`: `helmholtz_boxes --m2l defaults`
  on CH2.3d2's trees (W1 at 10⁵ with 16 points per leaf, W2 at n = 10⁵ with the cap at 10× and 100×),
  κD = 3, 30, 100, 300, 1000, the constant density, D1's six ε.

## 2. The constants

Per level, from each pair of launches of the same case with the V rule off and with every V pair between
leaves converted (the M2L named, so the same), the M2L's thread time saved per V pair removed and the
P2P's per near interaction added (seconds × threads over the counts), medians per (M2L, degree as run)
over the levels with at least 100 pairs removed (1,416 levels on x86, 1,458 on NEON); Rotation's a + b q³
and Batched's b q⁴ fitted by least squares relative to the medians; the waves' b q_w² from the levels
whose pairs all converted (the level's waves go too, as CH4.0d2); the P2P the median of the per-level
interactions added. M2P and P2L per point from "Leaf operators" (the W and X rule off in every launch),
the medians per degree over the levels with at least 10⁵ interactions of the kind, a + b q² fitted alike.
`ch2-1d3c1-tables.py fit` prints every row; a selection (µs per pair removed, median over levels):

| M2L | p | x86 levels | x86 µs | NEON levels | NEON µs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rotation | 7 | 74 | 3.68 | 78 | 1.01 |
| Rotation | 11 | 10 | 9.34 | 10 | 2.83 |
| Rotation | 15 | 60 | 20.06 | 62 | 6.25 |
| Rotation | 22 | 18 | 55.85 | 22 | 17.91 |
| Rotation | 32 | 30 | 138.10 | 30 | 52.32 |
| Batched | 7 | 74 | 0.68 | 78 | 0.38 |
| Batched | 11 | 10 | 3.77 | 10 | 1.19 |
| Batched | 15 | 60 | 12.22 | 62 | 6.75 |
| Batched | 22 | 18 | 55.79 | 22 | 98.49 |
| Batched | 32 | 30 | 133.67 | 30 | 51.71 |

The waves' levels whose pairs all converted: x86 13.9 µs at p_w = 15 (24 levels), 42.4 at 28 (24), 44.6
at 32 (88), 73.4 at 33 (8); NEON 4.3, 11.7, 13.2, 22.8. The ranges are wide (a level whose M2L at 10⁵
points lasts a few ms is timed at the clock's resolution; negative savings are such levels), so the fits
read the medians. `YukawaM2lCosts`' per-pair parts (CH2.1d3b's level model, fitted on other launches)
agree: Rotation on x86 3.51, 8.84, 19.24, 54.68 µs at p = 7, 11, 15, 22 (the fit 3.84, 8.9, 18.8, 52.4).

M2P and P2L per point (thread-ns, median over levels; levels in parentheses):

| p | x86 P2P | x86 P2L | x86 M2P | NEON P2P | NEON P2L | NEON M2P |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 5.0 (280) | 828 (136) | 2,123 (136) | 9.6 (296) | 371 (152) | 907 (152) |
| 11 | 4.4 (40) | 1,529 (40) | 4,495 (24) | 9.5 (40) | 766 (40) | 2,479 (24) |
| 15 | 4.8 (348) | 2,557 (168) | 7,604 (168) | 9.6 (360) | 1,292 (180) | 3,544 (180) |
| 22 | 4.6 (72) | 4,658 (72) | 15,650 (40) | 9.1 (88) | 2,476 (88) | 8,789 (40) |
| 32 | 4.9 (540) | 9,463 (228) | 29,300 (260) | 10.5 (544) | 5,133 (232) | 15,616 (264) |

The P2P per interaction added (the V rule's) is 4.37 ns on x86 and 9.05 on NEON, the levels' own 4.77 and
9.77 (the W and X crossovers use the former, as on the complex path). The P2P without gradients
(`potential`) takes 0.791 (x86, 8 cases, 0.73–0.86) and 0.756 (NEON) of its time with them; the complex
path's share, CH3.4b's 0.67, stays its own (`V_COSTS_*`' `p2p_potential_share`). The W and X crossovers
are not corrected without gradients, as before (unmeasured).

The constants as built (`YUKAWA_V_COSTS_*`, `YUKAWA_WX_COSTS_*`) are the fits rounded: x86 P2P 4.4,
Rotation [1700, 4.2] (fitted 1702 + 4.17), Batched 0.16 (0.156), waves 50 (49.7), M2P [730, 25.8] (727 +
25.8), P2L [330, 8.2] (333 + 8.16); NEON P2P 9.0 (9.05), Rotation [270, 1.46] (266 + 1.46), Batched
0.059, waves 15 (14.6), M2P [30, 14.2] (31 + 14.2), P2L [80, 4.7] (78 + 4.67). On Yukawa under Auto the
waves' constant prices nothing (CH2.1d3b prices candidates as the Batched rule's M2L); it prices named
PlaneWave.

## 3. Time

### 3.1 Kathleen (AVX-512, 1 × 40; job 687159)

Yukawa's constants over the complex path's, the evaluation, mean of the a and b launches
(`ch2-1d3c1-tables.py time`; 147 cases: 114 at 10⁵ and W3 at 10⁶, and 36 at 10⁶ less the three W3 cases
the 114 hold):

| | cases | geometric mean | range |
| --- | ---: | ---: | --- |
| ε = 10⁻³ | 48 | 0.992 | |
| ε = 10⁻⁶ | 51 | 0.996 | |
| ε = 10⁻⁸ | 48 | 1.006 | |
| all | 147 | 0.998 | 0.875–1.167 |
| pairs converted differ | 91 | 0.998 | 0.875–1.167 |
| pairs converted the same | 56 | 0.997 | 0.893–1.167 |
| build plus one evaluation | 147 | 0.999 | up to 1.091 |

The 15 cases above 1.05 include W3 at 10⁵, κD = 0.1, 10⁻⁸ (1.167; nothing converted under either), W3 at
10⁶, κD = 1, 10⁻³ (1.053; the same conversions): the spread of launches of identical plans covers the
whole range of the others. At 10⁶ (36 cases, 0.3–2.4 s per evaluation) the ratios lie within 0.929–1.055.

### 3.2 locust (NEON, 1 × 72)

NEON_SECTION

## 4. Accuracy

### 4.1 Yukawa's constants against the complex path's (the `time` launches)

The larger of φ's and ∇φ's ratio per case: largest 1.034 (W4's clusters at 10⁵, κD = 100, 10⁻⁶; at
3.7·10⁻³ ε), 1.014 (the clusters at 10⁶, same κD and ε), 1.008 (the Plummer sphere, κD = 10, 10⁻⁶);
geometric mean 1.000; every case within ε under both.

### 4.2 The rules on against the rules off (CH2.1b's 114 cases, Kathleen)

Within ε on all 114 cases (the largest φ 0.11 ε, W3 at 10⁶, κD = 1, 10⁻⁶; ∇φ 0.22 ε, W4's Plummer sphere at κD = 0.01, 10⁻⁸). On the 88
cases whose M2L per level (the column "M2L" before the rules' suffixes) is the rules off's, the rules on
err at most 1.063× the rules off. Ten cases lie above 1.1, every one with another M2L on some level:

| case | ε | φ ratio | ∇φ ratio | errors with the rules on (÷ ε) |
| --- | --- | ---: | ---: | --- |
| W4 clusters, κD = 0.01, 0.1, 1 | 10⁻⁸ | 1.19 | 1.875 | 0.029, 0.066 |
| W4 clusters, κD = 10 | 10⁻⁸ | 1.02 | 1.361 | 0.008, 0.015 |
| W4 clusters, κD = 1000 | 10⁻⁶ | 7.17 | 4.96 | 1.8·10⁻⁴, 1.8·10⁻⁴ |
| W4 Plummer, κD = 0.01, 0.1, 1 | 10⁻⁸ | 9.8 | 85.2–85.5 | 0.040, 0.219 |
| W4 Plummer, κD = 10 | 10⁻⁸ | 14.0 | 7.0 | 0.003, 0.009 |
| W4 Plummer, κD = 100 | 10⁻⁶ | 627 | 407 | 0.004, 0.006 |

In each, Auto's cost model (CH2.1d3b) decides after the plan from the V lists the rule left: on the
Plummer sphere at κD = 100, 10⁻⁶ the rules off keep the waves on levels 2–7 (iprec 3, raised; φ 5.8·10⁻¹²)
and the rules on only on level 2, the others on Rotation at p_l (φ 3.6·10⁻⁹, 3.6·10⁻³ ε). The rules off
are then more accurate than ε asks by orders of magnitude, so the ratio measures the M2L that changed,
not the near pairs. The same cases under the complex path's constants err within 1.034× of these
(§4.1): the ten predate this task. The proposal's bound compares a rule with the setting it changes
(CH4.0d2's), which is no longer one M2L under Auto on Yukawa; whether to hold the comparison at a fixed
M2L, or to price the V rule by the M2L run, is CH2.1d3c2's (question 2).

### 4.3 The constant density's worst cases (Kathleen, `worst`)

CH2.3d2's trees at κD = 3, 30, 100, 300, 1000 and D1's six ε under the defaults: within ε, the worst box
36.05 ε (W1 at 10⁵ with 16 points per leaf, κD = 300, 10⁻⁶), as at CH2.1d3b; every row the same as
CH2.1d3b's but one (W2 with the cap at 100×, κD = 300, 10⁻⁸: the worst box 0.53 → 0.09 ε).

## 5. Checks

CHECKS

## 6. Questions for sign-off

1. **Adopt Yukawa's constants** (§2: `YUKAWA_V_COSTS_*`, `YUKAWA_WX_COSTS_*`, each class's potential
   share) as the near rules' on Yukawa, the complex path's unchanged on real and complex k? Recommended:
   yes (measured on the path they price; time NEON_SHORT and 0.998× on x86, the errors within 1.034× of
   the complex path's constants', within ε, the worst box unchanged). Alternative: keep the complex
   path's on Yukawa (no measured loss either), with the field and the lookups as built.
2. **The ten cases above 1.1× the rules off** (§4.2: within ε, each where Auto's choice after the plan
   takes another M2L; as large under the complex path's constants): accept them as named and give
   CH2.1d3c2 their comparison (the rules on against the rules off at the same M2L per level, or the V
   rule priced by the M2L the operator runs)? Recommended: yes, as an Also of CH2.1d3c2.
