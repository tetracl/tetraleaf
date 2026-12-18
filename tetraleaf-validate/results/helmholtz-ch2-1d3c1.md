# Helmholtz CH2.1d3c1: Yukawa's near-rule constants

Task: docs/helmholtz/tasks/CH2.1d3c1.md (roadmap CH2.1d3c1, CH2.1d3c's first part; item 15 of the
priority list, Yukawa on the host; proposal §5.5, §6.3). The code is
`tetraleaf_exec::helmholtz::{YUKAWA_V_COSTS_X86, YUKAWA_V_COSTS_NEON, YUKAWA_WX_COSTS_X86,
YUKAWA_WX_COSTS_NEON, v_costs_for, wx_costs_for}`, `VCosts::p2p_potential_share`,
`HelmholtzFmmBuilder::wx_costs` and `HelmholtzFmm::wx_crossovers`. Raw outputs are in
`~/projects/fmm-archive/kathleen/runs/ch2-1d3c1/` and `~/projects/fmm-archive/locust/runs/ch2-1d3c1/`; the
launches are `tools/helmholtz/tasks/ch2-1d3c1-runs.sh`'s, the tables `tools/helmholtz/tasks/ch2-1d3c1-tables.py`'s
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
  | x86, Yukawa (Kathleen) | 4.4 | 0.79 | 1700 + 4.2 q³ | 0.16 q⁴ | 50 q_w² | 580 + 27.3 q² | 330 + 8.2 q² |
  | x86, complex (CH4.0d2/d3) | 6.5 | 0.67 | 800 + 6.0 q³ | 0.25 q⁴ | 30 q_w² | 274 + 26.4 q² | 339 + 7.85 q² |
  | NEON, Yukawa (locust) | 9.0 | 0.76 | 270 + 1.46 q³ | 0.059 q⁴ | 15 q_w² | 15.0 q² | 75 + 4.7 q² |
  | NEON, complex (CH4.0d2/d3) | 14.0 | 0.67 | 600 + 2.5 q³ | 0.07 q⁴ | 6 q_w² | 20.2 q² | 129 + 5.67 q² |

  Yukawa's P2P (one real column, with its exponential) costs 0.68× (x86) and 0.64× (NEON) the complex
  path's per interaction; its M2L per pair is close to the complex path's at moderate p on x86 (Rotation
  3.84 µs against 3.87 at p = 7, 18.8 against 25.4 at p = 15) and lower on NEON; its M2P and P2L per point
  are near the complex path's. So at p = 15 the crossovers move by factors of 0.9–1.6: Rotation's from
  3,900 to 4,300 n_s n_t on x86 (NEON 770 to 690), Batched's 2,500 to 2,400 (330 to 430), N_W 1,100 to
  1,700 points (370 to 430), N_X 360 to 550 (110 to 140); at p = 7 by 0.8–1.8 (x86's N_W 1.8×, NEON's
  Rotation 0.8×).
- **Time** (§3; CH2.1b's 114 cases and 36 at 10⁶ under the defaults, 147 in all, one setting per launch,
  A B B A): on Kathleen (AVX-512, 1 × 40) Yukawa's constants run 0.992× the complex path's by geometric
  mean (0.989, 0.996, 0.991 at 10⁻³, 10⁻⁶, 10⁻⁸; build plus evaluation 0.997×); where the pairs converted
  differ 0.989 (91 cases, 0.905–1.092), where they are the same 0.996 (56 cases, 0.846–1.119): the
  launches' noise spans the differences. On locust (NEON, 1 × 72) 0.990× (0.997, 0.982, 0.991; build plus
  evaluation 0.996×), 0.987× where the conversions differ (113 cases, 0.909–1.024), the uniform trees at
  10⁻⁶ and κD ≤ 1 0.91–0.93×.
- **Accuracy** (§4): within ε on every case under both constants (the largest error 0.261 ε). Yukawa's
  constants' errors are within 1.034× the complex path's on x86 (geometric mean 1.000); on NEON 0.964× by
  geometric mean, 14 cases above 1.1 (up to 3.2× at 4·10⁻⁵ ε; 1.12× at 0.217 ε on the uniform trees,
  which convert fewer pairs and run 0.91–0.93×). Against the rules off: within 1.063× (x86) and 1.020×
  (NEON) wherever the M2L per level is the rules off's; ten (x86) and eleven (NEON) cases lie above
  `NEAR_ERROR_BOUND` (1.1), each where Auto's choice after the plan takes other M2L on some level once the
  V rule removed pairs (waves dropped for Rotation at p_l: the rules off's raised waves are far more
  accurate than ε, up to 627× the error with the rules on, which stays at most 0.22 ε). They exceed 1.1
  under the complex path's constants as well, so they predate this task: CH2.1d3c2's pricing question,
  its Also (question 2). The constant density's worst cases (CH2.3d2's trees, D1's six ε) are
  unchanged within ε, the worst box 36.05 ε as at CH2.1d3b.
- **Recommendation** (§6): adopt Yukawa's constants (question 1): measured on the path they price,
  neutral in time and accuracy on the cases run, and the potential share per path.

## 1. Setup

- **Machines.**
  - Kathleen: one exclusive node (2 × 20 Cascade Lake cores, AVX-512), `singlenode`, slow nodes c11b-004
    and c11b-013 excluded. Job 687127 (node-c11a-084, at d5c0f619: `calibrate`, `potential`; named
    settings, which read no constants), job 687188 (node-c11a-002, at abd9917f, the constants as built:
    `accuracy`, `time`, `large`, `worst`). Job 687159 (node-c11b-032, at ddfb6b2c) ran the same stages with
    the first W and X fit (§2); set aside (`round2-biased` in the archive): the same accuracy, the evaluation 0.997× (0.986,
    1.000, 1.006 by ε) against these 0.992×.
  - locust (GH200, 72 Neoverse V2 cores, NEON), behind the quiet gate (`GATE=1`, other processes at most
    4 % of a core, no launch contended): `calibrate` and `potential` at d5c0f619; `time` and `large` (the
    plan named `large` on Kathleen alone; run on both) and `accuracy` at abd9917f, the constants as built
    (a first `time` round at db7b055a, the first W and X fit, stopped after 341 launches, set aside).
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

M2P and P2L per point (thread-ns, median over levels; levels in parentheses), from the Rotation and
Batched launches alone: a raised wave level (PlaneWave at 10⁻⁶ and 10⁻⁸) reports p_w while its M2P and P2L
run on the first p_l degrees (`PlaneWaveRaise::Rule`), so its rows would be read at the wrong degree (the
self-review found it: at "p = 28" those rows took 9,900–10,200 ns per M2P against 20,800–22,700 for the
others, and the first fit's M2P was 727 + 25.8 q² on x86 and 31 + 14.2 q² on NEON; the round of
verification run with them was set aside, §1):

| p | x86 P2P | x86 P2L | x86 M2P | NEON P2P | NEON P2L | NEON M2P |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 5.0 (280) | 828 (136) | 2,123 (136) | 9.6 (296) | 371 (152) | 907 (152) |
| 11 | 4.4 (40) | 1,529 (40) | 4,495 (24) | 9.5 (40) | 766 (40) | 2,479 (24) |
| 15 | 4.7 (232) | 2,510 (112) | 7,486 (112) | 9.5 (240) | 1,291 (120) | 3,554 (120) |
| 22 | 4.6 (72) | 4,658 (72) | 15,650 (40) | 9.1 (88) | 2,476 (88) | 8,789 (40) |
| 32 | 5.1 (112) | 9,212 (40) | 27,486 (56) | 10.4 (112) | 5,125 (40) | 14,917 (56) |

The P2P per interaction added (the V rule's) is 4.37 ns on x86 and 9.05 on NEON, the levels' own 4.75 and
9.65 (the W and X crossovers use the former, as on the complex path). The P2P without gradients
(`potential`) takes 0.791 (x86, 8 cases, 0.73–0.86) and 0.756 (NEON) of its time with them; the complex
path's share, CH3.4b's 0.67, stays its own (`V_COSTS_*`' `p2p_potential_share`). The W and X crossovers
are not corrected without gradients, as before (unmeasured).

The constants as built (`YUKAWA_V_COSTS_*`, `YUKAWA_WX_COSTS_*`) are the fits rounded: x86 P2P 4.4,
Rotation [1700, 4.2] (fitted 1702 + 4.17), Batched 0.16 (0.156), waves 50 (49.7), M2P [580, 27.3] (581 +
27.3), P2L [330, 8.2] (326 + 8.22); NEON P2P 9.0 (9.05), Rotation [270, 1.46] (266 + 1.46), Batched
0.059, waves 15 (14.6), M2P [0, 15.0] (−47 + 15.0, the constant term set to 0 as CH4.0d3 set the complex
path's −87), P2L [75, 4.7] (74 + 4.71). On Yukawa under Auto the
waves' constant prices nothing (CH2.1d3b prices candidates as the Batched rule's M2L); it prices named
PlaneWave.

## 3. Time

### 3.1 Kathleen (AVX-512, 1 × 40; job 687188)

Yukawa's constants over the complex path's, the evaluation from the "Build" table (to the ms), mean of
the a and b launches (`ch2-1d3c1-tables.py time`; 147 cases: CH2.1b's 114, 108 at 10⁵ and six W3 at 10⁶, and `large`'s 36 at
10⁶, three of which the 114 hold, W3 at κD = 1, 10, 100 and 10⁻⁶, their launches pooled; so 108 at 10⁵ and
39 at 10⁶):

| | cases | geometric mean | range |
| --- | ---: | ---: | --- |
| ε = 10⁻³ | 48 | 0.989 | |
| ε = 10⁻⁶ | 51 | 0.996 | |
| ε = 10⁻⁸ | 48 | 0.991 | |
| all | 147 | 0.992 | up to 1.119 |
| pairs converted differ | 91 | 0.989 | 0.905–1.092 |
| pairs converted the same | 56 | 0.996 | 0.846–1.119 |
| at 10⁶ | 39 | 1.004 | 0.938–1.061 |
| build plus one evaluation | 147 | 0.997 | up to 1.050 |

Fourteen cases lie above 1.05; six of them convert nothing under either constants (W3 and the cube at
10⁵), and the launches of identical plans span 0.846–1.119, so no case stands out of the noise. W1 at
10⁶ reads 1.008–1.061 on all nine cases here and 0.972–1.056 (geometric mean 1.003) in the first round
(job 687159, the first M2P constant, the same V pairs converted): the drift between rounds is of the size
of the differences.

### 3.2 locust (NEON, 1 × 72)

The same 147 cases (`time` and `large`, NEON's constants, db7b055a's code with abd9917f's constants; no
launch contended at the quiet gate):

| | cases | geometric mean | range |
| --- | ---: | ---: | --- |
| ε = 10⁻³ | 48 | 0.997 | |
| ε = 10⁻⁶ | 51 | 0.982 | |
| ε = 10⁻⁸ | 48 | 0.991 | |
| all | 147 | 0.990 | up to 1.091 |
| pairs converted differ | 113 | 0.987 | 0.909–1.024 |
| pairs converted the same | 34 | 1.000 | 0.929–1.091 |
| at 10⁶ | 39 | 0.990 | 0.909–1.016 |
| build plus one evaluation | 147 | 0.996 | up to 1.039 |

One case lies above 1.05 (the cube at 10⁵, κD = 100, 10⁻³, 1.091, nothing converted under either). The
clearest difference: on the uniform trees (W3 and W4's cube) at 10⁻⁶ and κD ≤ 1 Yukawa's constants convert
fewer pairs (W3 at 10⁶: 383,551 near pairs against 861,339; NEON's Batched crossover rises from 330 to
430 at p = 15, but these levels' W and X pairs and their M2P share decide) and run 0.909–0.931×, with
errors 1.119× the complex constants' (0.217 ε; §4.1).

## 4. Accuracy

### 4.1 Yukawa's constants against the complex path's (the `time` and `large` launches)

The larger of φ's and ∇φ's ratio per case (the a launches; each run is deterministic):

- **Kathleen:** largest 1.034 (W4's clusters at 10⁵, κD = 100, 10⁻⁶; at 3.7·10⁻³ ε), 1.014 (the clusters at
  10⁶, same κD and ε), 1.008 (the Plummer sphere, κD = 10, 10⁻⁶); geometric mean 1.000; none above 1.1.
- **locust:** geometric mean 0.964; 14 cases above 1.1, all within ε: 3.209 on the cube and W3 at 10⁵,
  κD = 100, 10⁻⁶ (4.2·10⁻¹¹ against 1.7·10⁻¹¹, 4·10⁻⁵ ε: the same M2L per level, different pairs exact),
  1.656 on the clusters at κD = 100, 10⁻⁸ (8·10⁻⁴ ε), 1.225 and 1.202 (below 3·10⁻² ε), and 1.116–1.119 on
  the uniform trees at 10⁻⁶, κD ≤ 1 (0.217 ε), where Yukawa's constants convert fewer pairs and run
  0.91–0.93× (§3.2); against the rules off those errors are 0.88–0.92× (§4.2).

Every case of both machines is within ε under both constants (the largest error 0.261 ε).

### 4.2 The rules on against the rules off (CH2.1b's 114 cases)

Kathleen: within ε on all 114 cases (the largest φ 0.11 ε, W3 at 10⁶, κD = 1, 10⁻⁶; ∇φ 0.22 ε, W4's
Plummer sphere at κD = 0.01, 10⁻⁸). On the 88 cases whose M2L per level (the column "M2L" before the
rules' suffixes) is the rules off's, the rules on err at most 1.063× the rules off. Ten cases lie above 1.1,
every one with another M2L on some level:

| case | ε | φ ratio | ∇φ ratio | errors with the rules on (÷ ε) |
| --- | --- | ---: | ---: | --- |
| W4 clusters, κD = 0.01, 0.1, 1 | 10⁻⁸ | 1.19 | 1.875 | 0.029, 0.066 |
| W4 clusters, κD = 10 | 10⁻⁸ | 1.02 | 1.361 | 0.008, 0.015 |
| W4 clusters, κD = 1000 | 10⁻⁶ | 7.17 | 4.96 | 1.8·10⁻⁴, 1.8·10⁻⁴ |
| W4 Plummer, κD = 0.01, 0.1, 1 | 10⁻⁸ | 9.8 | 85.2–85.5 | 0.040, 0.219 |
| W4 Plummer, κD = 10 | 10⁻⁸ | 14.0 | 7.0 | 0.003, 0.009 |
| W4 Plummer, κD = 100 | 10⁻⁶ | 627 | 407 | 0.004, 0.006 |

locust (`accuracy` at abd9917f): within ε on all 114 (the largest φ 0.115 ε, ∇φ 0.261 ε); within 1.020×
on the 65 cases of the same M2L per level; eleven above 1.1, each with another M2L on some level: W1 at
10⁵, κD = 0.01–1, 10⁻⁸ (29–100×, at most 0.022 ε), the cube and W3 at 10⁵, κD = 100, 10⁻⁶ (7.6×, 4·10⁻⁵ ε),
W3 at 10⁶, κD = 100, 10⁻⁶ (36×, 4·10⁻⁴ ε), the clusters at κD = 100, 10⁻⁶ (2.2×), the Plummer sphere at
κD = 10 and 100, 10⁻⁶ (1.7×, 176×), the sphere at κD = 1 and 10, 10⁻⁸ (30×, 6.5×); none above 0.05 ε. The
uniform trees at 10⁻⁶, κD ≤ 1 of §4.1 err 0.88–0.92× the rules off.

In each case above 1.1, Auto's cost model (CH2.1d3b) decides after the plan from the V lists the rule
left: on Kathleen's Plummer sphere at κD = 100, 10⁻⁶ the rules off keep the waves on levels 2–7 (iprec 3,
raised; φ 5.8·10⁻¹²) and the rules on only on level 2, the others on Rotation at p_l (φ 3.6·10⁻⁹,
3.6·10⁻³ ε). The rules off are then more accurate than ε asks by orders of magnitude, so the ratio
measures the M2L that changed, not the near pairs. Under the complex path's constants the same cases are
above 1.1 too: on Kathleen every error is within 1.034× of the complex constants' (§4.1); on locust the
eleven are 1.68× to 176× the rules off and at most 3.209× the complex constants' (the cube and W3 at
κD = 100: 7.6/3.2 = 2.4× the rules off under the complex constants), so each exceeds 1.1 under either.
These misses predate this task. The proposal's bound compares a rule with the setting it changes (CH4.0d2's),
which under Auto on Yukawa is no longer one M2L; whether to hold the comparison at a fixed M2L, or to price
the V rule by the M2L run, is CH2.1d3c2's (question 2).

### 4.3 The constant density's worst cases (Kathleen, `worst`)

CH2.3d2's trees at κD = 3, 30, 100, 300, 1000 and D1's six ε under the defaults: within ε, the worst box
36.05 ε (W1 at 10⁵ with 16 points per leaf, κD = 300, 10⁻⁶), as at CH2.1d3b; every row the same as
CH2.1d3b's in the worst box but one (W2 with the cap at 100×, κD = 300, 10⁻⁸: 0.53 → 0.09 ε), and in
§9.1's φ but two (W2 with the cap at 10×, κD = 30, 10⁻⁴: 0.044 → 0.045 ε; with the cap at 100×, κD = 300,
10⁻⁷: 0.006 → 0.004 ε); §9.1's largest error 0.312 ε.

## 5. Checks

`/verify` on the M6 (sandboxed builds; MPI and the harness's runs outside the sandbox):

| check | result |
| --- | --- |
| `cargo fmt --all -- --check` | passed |
| `cargo clippy -- -D warnings`, `--examples`, `--workspace --all-targets` (also `+stable`) | passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` | passed |
| `cargo test` at opt-level 1 (d5c0f619…db7b055a's code) | 1,562 passed |
| `cargo test --workspace` at opt-level 1 | 1,606 passed |
| after the self-review's fixes (abd9917f): `cargo test -p tetraleaf-exec -p tetraleaf-validate` at opt-level 1 | 343 passed |
| the MPI list at 2 and 4 ranks (`run-mpi-tests.sh`, opt-level 1) | 24 of 24 passed (`helmholtz_fmm` 106.4 s, 106.3 s); after the fixes `helmholtz_fmm` at 2 and 4: 105.8 s, 100.8 s |
| `helmholtz_fmm` at one rank, opt-level 0 (abd9917f) | passed, 2,009 s at load 2–4.8 (CH2.1d3b 2,003 s at load 2.2–4.6; over the crate's one-minute budget, as before) |
| real and complex k against `main` (81bd0c6c): `helmholtz_accuracy` release, the defaults' M2L with the cost model's near rules, W4's cube at kD = 20 and 20 + 2i, the Plummer sphere at kD = 5 (real charges), W1 at kD = 30, ε = 10⁻³, 10⁻⁶, 10⁻⁸, 1 × 4 | the 12 checksums `main`'s |
| `python3 tools/helmholtz/common.py selftest` | passed |

No manifest change (`cargo deny` not needed). Laplace: not touched (the Helmholtz builder, the harness,
`tools/helmholtz/`).

A self-review by a subagent found one blocking defect: the W and X fit took the leaf operators' rows of the
PlaneWave launches, whose raised levels run them below the p_w they report (§2); fixed, the constants refit
(x86 M2P 727 + 25.8 → 580 + 27.3 q², NEON 31 + 14.2 → 15.0 q²), and both machines' verification rerun with
them. Fixed besides: real k in `check_complex_near_costs` (the cube at kD = 1 beside the cube at kD = 20 + 2i),
the harness's `--near-costs complex` at the builder's ISA (the resolved P2P kernel's), the time tables from
the "Build" table (to the ms; the run row rounds to 10 ms), the scripts' within-ε checks of both constants
and of the worst cases, `machine_class` and `rank_threads` moved into `common.py` with selftest cases, and
the report's wording. Left: `raised_crossover` on Yukawa under named PlaneWave divides the complex path's
`DiagonalCosts::plane_wave` by Yukawa's P2P (CH2.1d3c2's Also).

## 6. Questions for sign-off

Signed off 2026-12-03, the user on #293: "Q1-2 as recommended". No proposal text changes (the proposal
states no near-rule constants for Yukawa).

1. **Adopt Yukawa's constants** (§2: `YUKAWA_V_COSTS_*`, `YUKAWA_WX_COSTS_*`, each class's potential
   share) as the near rules' on Yukawa, the complex path's unchanged on real and complex k? Recommended:
   yes (measured on the path they price; time 0.992× on x86 and 0.990× on NEON, within ε, the worst box
   unchanged; the errors within 1.034× of the complex path's constants' on x86 and up to 3.2× on NEON at
   4·10⁻⁵ ε, 1.119× at 0.217 ε, §4.1). Alternative: keep the complex
   path's on Yukawa (no measured loss either), with the field and the lookups as built.
2. **The cases above 1.1× the rules off** (§4.2: ten on x86, eleven on NEON; within ε, each where Auto's
   choice after the plan takes another M2L; above 1.1 under the complex path's constants too): accept
   them as named and give CH2.1d3c2 their comparison (the rules on against the rules off at the same M2L
   per level, or the V rule priced by the M2L the operator runs)? Recommended: yes, as an Also of
   CH2.1d3c2. The roadmap's *Done when* reads "the errors within `NEAR_ERROR_BOUND` of the rules off",
   which these cases do not meet; the plan allowed each miss named.
