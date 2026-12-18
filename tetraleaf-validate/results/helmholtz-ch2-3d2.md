# Helmholtz CH2.3d2: Yukawa's degrees on the worst cases, and the default

Task plan: `docs/helmholtz/tasks/CH2.3d2.md`. Branch `tbetcke/h-ch2-3d2`. Runs: Kathleen
(`tools/helmholtz/tasks/ch2-3d2-runs.sh`, stages `verify`, `boxes`, `scans`, `domain`, `time`; CH2.3d1's
cases by `tools/helmholtz/tasks/ch2-3d1-runs.sh verify`) and the M6 (the level study of the worst box, and
the grid of terms through `helmholtz_boxes --yukawa c,c₂`); tables by
`tools/helmholtz/tasks/ch2-3d2-tables.py`. Raw outputs: `~/projects/fmm-archive/kathleen/runs/ch2-3d2/`:
- `{probe,verify,boxes,scans,domain,time}`: CH2.3d1's term, c₂ = 0.15, and the plateau;
- `*-d2` and `boxes-w4`: c₂ = 0.125, an intermediate step;
- `*-c010` and `d1-*-c010`: the default as adopted, c₂ = 0.10;
- `d1-verify-c0125-cancelled`: a partial run under 0.125, cancelled when 0.125 was dropped and not used.

The M6's outputs are in `~/projects/fmm-archive/m6/ch2-3d2/`.

## 0. Summary

- **CH2.3d1's term met ε everywhere, but not §9.1's box bound.** We ran CH2.3d1's rule (the plateau
  at ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)), c = 0.5, c₂ = 0.15) on every case CH2.3d names.
  Every ℓ2 error lay within ε. Of the 32 box-measure cases inside the bound's range (κD ≤ 500), one
  missed: W1's constant density with 16-point leaves (W1@16) had its worst box at **103.5 ε** at
  κD = 300 and 10⁻⁸ (§3). The plateau, the default before, had 2,541 ε there and missed ε itself three
  times.
- **The default's term has c₂ = 0.10** (`CH2_3D2_YUKAWA`, §4).
  - **The cause.** At κD = 300, 92 % of the worst box's error came from level 5 (κ a = 8.1), whose
    tolerance the damping side exp(c₂ κ a) had loosened.
  - **First try, c₂ = 0.125.** It mended κD = 300 (71.9 ε). The self-review asked for κD between 300
    and 500, where it left 119 ε (κD = 400) and 122 ε (κD = 500).
  - **The grid** (κD 300–1000; c₂ ∈ {0.10, 0.11}; c = 0.75 with c₂ = 0.15) chose c₂ = 0.10: at most
    86.5 ε over κD = 300–1000. Raising c instead left 122.7 ε at κD = 500.
  - **Coverage.** A smaller c₂ only lowers ε_l, so every degree CH2.3d1's term covered stays covered.
    `DegreeRule::CALIBRATED` carries the new term; `DegreeRule::CH2_3D1` keeps CH2.3d1's.
- **Under the default every case lies within ε and the box bound** (Kathleen jobs 686505 and 686506):
  - W2 at a fixed N: 36 of 36 within ε, at most 0.304 ε.
  - CH2.3d1's 164 cases, rerun: all within ε, at most 0.306 ε. The record's CH2.1c miss (W1 at 10⁶,
    κD = 100, constant, 2.6 ε on the plateau) is at 0.123 ε.
  - The box measure on W1@16, both W2 caps and W3 at κD 3–1000: 56 of 56 within, at most 86.5 ε
    (W1@16, constant, κD = 500, 10⁻⁸).
  - W4's sphere, Plummer and clusters: 30 of 30, at most 8.7 ε.
  - A domain four times the points' extent: 8 of 8, at most 2.2 ε (worst box) and 0.059 ε (ℓ2).
- **Depth does not raise the excess; κ a₀ does** (§5). The refined tree is W2 with its cap refined
  100×, n = 3·10⁴, 16-point leaves: ten levels against W1@16's seven. Its constant density needs at
  most +4 over the plateau, where W1@16 needed +8 at the same κD. All 242 scanned degrees lie at or
  below every term considered; their 28 points above the plateau are a new test set,
  `MEASURED_YUKAWA_REFINED`. The plateau's own +1 with random charges recurs on the deepest levels at
  10⁻⁶, where the term covers it.
- **The pairs' rise at κ a = 16–32 does not show in the FMM** (§6). The levels there are within ε,
  and on the worst box's tree, raising them changes nothing.
- **Cost on random charges** (§8). Build plus one evaluation on W1 and W3 at 10⁶, against the plateau
  in ABBA launches: **1.16× by geometric mean** over 30 cases, the largest 1.48× (W3, κD = 100,
  10⁻⁸), the least 1.01×. CH2.3d1's c₂ gave 1.13× and at most 1.40×.

## 1. Setup

Every run uses Kathleen (`singlenode`, one node of 2 × 20 Cascade Lake cores, 1 rank × 40 threads,
f64), with the slow nodes c11b-004 and c11b-013 excluded. Each run takes the library's defaults with
pruning at its default (θ_D = 0.01), real charges, gradients, and §9.1's 1,000 sampled targets with
φ and ∇φ relative ℓ2. Each rule runs in its own launch.

| job | node | runs | launches |
| --- | --- | --- | ---: |
| 686235 | node-c11b-026 | the probe: the heaviest launch of each stage | 5 |
| 686236 | node-c11a-078 | `verify`, `domain`: c₂ = 0.15 and the plateau | 72 + 16 |
| 686278 | node-c11a-078 | `boxes`: c₂ = 0.15 and the plateau | 80 |
| 686287 | node-c11b-026 | `scans`: the rest of the probe's | 9 |
| 686363 | node-c11a-078 | `time`: c₂ = 0.15 against the plateau | 120 |
| 686425 | node-c11b-014 | `*-d2`: c₂ = 0.125 | 36 + 8 + 120 + 40 |
| 686475 | node-c11b-010 | `boxes-w4`: c₂ = 0.125 | 30 |
| 686505 | node-c11b-033 | `verify`, `domain`, `time`, CH2.3d1's `verify` (128) and its gap (36): c₂ = 0.10 | 36 + 8 + 120 + 164 |
| 686506 | node-c11b-041 | `boxes` (κD 400 and 500 added), `boxes-w4`: c₂ = 0.10 | 56 + 30 |

The trees:
- **W2 at a fixed N.** `w2:100000` is W1's sphere at 10⁵ points with W2's cap at 10× the density,
  160,288 points (`Workload::W2n`). `w2:100000x100` has the cap at 100×, 763,174 points.
- **W1@16 and W3:** W1 and W3 at 10⁵ points; W1@16 has 16 points per leaf.
- **W4:** W4's sphere, Plummer and clusters at 10⁵.
- **The scans' tree:** `w2:30000x100@16`, 228,952 points with 16 points per leaf, ten levels.

The stages:
- `verify`: `helmholtz_accuracy` at D1's six ε, κD 0.01–1000 (nine values), both densities.
- `boxes`: `helmholtz_boxes --m2l defaults` at the six ε, κD 3, 30, 100, 300, (400, 500,) 1000, both
  densities. The reference is the direct sum at every point up to 2·10⁵ points; above that (the
  100× cap) it is the samples plus two targets per box of the deepest level.
- `scans`: `helmholtz_calibrate --scan levels` with CH2.3d1's hold (`--hold 0.30,0.25,2.60,1
  --hold-eps 1e-10 --min-x 0.25 --first 3`), κD 3–300, both densities.
- `domain`: `helmholtz_boxes --margin 1.5` (the domain [−1.5, 2.5]³) on W1 at 10⁵.
- `time`: `helmholtz_accuracy --evaluations 2` on W1 and W3 at 10⁶ with random charges, κD 10–1000, ε
  10⁻³, 10⁻⁶ and 10⁻⁸. Each case runs default:a, plateau:a, plateau:b, default:b, each in its own
  launch.
- CH2.3d1's `verify`: its seven trees at 10⁵ (W1, W3, W4's sphere, Plummer and clusters, W1@16,
  W3@16) and W1 at 10⁶ (κD = 100), plus its gap (W4's cube at 10⁵, W3 at 10⁶), under the new default.

## 2. Within ε: W2 at a fixed N

The largest §9.1 error over ε over the six ε. Each cell reads c₂ = 0.15 / the plateau / c₂ = 0.10:

| tree | density | κD 0.01–3 | 10 | 30 | 100 | 300 | 1000 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| W2, cap 10× | constant | 0.219–0.250, all three | 0.122 / 0.349 / 0.122 | 0.050 / 0.503 / 0.050 | 0.026 / 0.587 / 0.021 | 0.007 / 0.482 / 0.006 | 0.002 / 0.061 / 0.000 |
| W2, cap 10× | random | 0.113, all three | 0.033 / 0.113 / 0.033 | 0.011 / 0.110 / 0.011 | 0.004 / 0.091 / 0.003 | 0.001 / 0.041 / 0.001 | 0.000 / 0.005 / 0.000 |
| W2, cap 100× | constant | 0.279–0.304, all three | 0.133 / 0.413 / 0.133 | 0.061 / 0.614 / 0.061 | 0.028 / 0.806 / 0.022 | 0.013 / 0.719 / 0.007 | 0.004 / 0.343 / 0.002 |
| W2, cap 100× | random | 0.095–0.102 / 0.102 / 0.095–0.102 | 0.021 / 0.102 / 0.021 | 0.009 / 0.102 / 0.009 | 0.002 / 0.098 / 0.002 | 0.001 / 0.081 / 0.001 | 0.000 / 0.035 / 0.000 |

All 36 cases lie within ε under every rule. The term's largest is 0.304 ε; the plateau's is 0.806 ε.
At κD ≤ 3, c κ a₀ ≤ 1.3, so the term is the plateau or one degree above it. W2 was the real-k
record's worst density on the box bound (CH4.8a); on Yukawa its cap stacks no misses.

**CH2.3d1's cases under the default** (job 686505). Its 128 `verify` cases and the 36 of its gap all
lie within ε. The largest is 0.306 ε, on W1@16 at κD = 3 with the constant density, where c κ a₀ =
1.3 and the term is the plateau or one above it. The record's misses under the plateau, taken by
CH2.3d1's term to 0.04–0.19 ε, are now:
- W1 at 10⁶, κD = 100, constant: 0.123 ε (CH2.1c's 2.6 ε);
- W1@16, constant: 0.185 ε at κD = 30, 0.120 ε at κD = 100 and 0.027 ε at κD = 300;
- W1 at 10⁵, κD = 30, constant: 0.104 ε.

## 3. The box measure

The worst box of the deepest level is the largest error at one of a box's targets over the
reference's RMS. The table gives it over ε at its ε, with the ℓ2 error over ε over all the
reference's targets, for the constant density. Each cell reads c₂ = 0.15 | the plateau | c₂ = 0.10:

| tree | κD 3 | 30 | 100 | 300 | 1000 |
| --- | --- | --- | --- | --- | --- |
| W1@16 | 21.9 \| 31.9 \| 21.9 | 28.9 \| **290.3** \| 28.9 | 50.4 \| **1021.7** \| 34.4 | **103.5** \| **2541.2** \| 70.5 | 130.2 \| 436.7 \| 59.0 |
| W2, cap 10× | 11.1 \| 18.8 \| 11.1 | 4.1 \| 45.7 \| 4.1 | 3.0 \| 81.3 \| 2.3 | 2.8 \| 92.8 \| 2.1 | 0.8 \| 20.2 \| 0.3 |
| W2, cap 100× | 10.6 \| 20.3 \| 10.6 | 2.6 \| 49.3 \| 2.6 | 1.6 \| 89.8 \| 1.2 | 1.5 \| **145.1** \| 1.4 | 1.0 \| 127.5 \| 0.3 |
| W3 | 2.4 \| 3.0 \| 2.4 | 0.8 \| 3.2 \| 0.8 | 0.7 \| 2.6 \| 0.3 | 0.0 \| 0.0 \| 0.0 | 0.0 \| 0.0 \| 0.0 |

The ℓ2 errors on these rows are within ε under both terms: at most 0.306 ε (W1@16 at κD = 3, where
the term is the plateau). The plateau misses ε three times (W1@16 at κD 30, 100 and 300: 1.83, 2.84
and 1.68 ε, the record's).

The default (c₂ = 0.10) also ran κD 400 and 500, the bound's edge:

| tree | κD 400 | 500 |
| --- | --- | --- |
| W1@16 | 83.7 | 86.5 |
| W2, cap 10× | 2.0 | 1.6 |
| W2, cap 100× | 1.1 | 0.8 |
| W3 | 0.0 | 0.0 |

The random charges' worst box is at most 12.9 ε under every term (W1@16, κD = 3) and 26.1 ε under
the plateau. W4 (job 686506): at most 8.7 ε (clusters, random, κD = 3) and 2.7 ε with the constant
density, ℓ2 at most 0.240 ε, over its 30 cases.

Summary, with κD ≤ 500 within the bound's range:
- **CH2.3d1's term:** 31 of 32 cases in range within the bound; W1@16 at κD = 300, 10⁻⁸, at 103.5 ε.
  Beyond the range, W1@16 at κD = 1000 reaches 130.2 ε.
- **The plateau:** misses the bound four times, up to 2,541 ε.
- **The default (c₂ = 0.10):** all 48 cases in range within the bound, at most 86.5 ε; beyond, at most
  59.0 ε.

The worst boxes lie at the sphere's tangent points with the bounding cube, as CH4.4a found on real k.
Their worst targets sit near a corner of their box on levels 2–5 (|v|/r = 1.72, 1.71, 1.68, 1.64).

## 4. The amendment: c₂ = 0.10

**Where the error is.** The level study (`helmholtz_boxes --study levels`, M6, 1 × 6, W1@16 with the
constant density at κD = 300 and 10⁻⁸, the reference at every point) gives each level's part of ∇φ's
error under c₂ = 0.15:

| level | κ a | p | raised to | share of Σ\|e\|², ∇φ | at the worst box |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 65.0 | 24 | 42 | 0.000 | – |
| 3 | 32.5 | 24 | 42 | 0.000 | – |
| 4 | 16.2 | 30 | 50 | 0.041 | – |
| 5 | 8.1 | 33 | 54 | 0.916 | 0.95 |

- With every level raised, the worst box is 0.04 ε. Raising level 5 alone takes it to 9.8 ε.
- One, two and three degrees on level 5 (`--raise-by 1,2,3 --raise-levels 5`) take it to 73.6, 53.0
  and 38.7 ε.
- At κD = 1000 the same study puts 99 % on level 5 (κ a = 27.1, p = 29).

**Why c₂.** Level 5's tolerance at κD = 300 is ε e^{0.15 · 8.12} / (0.5 · 259.8) = 2.6·10⁻¹⁰, which
gives 33. That is 3.4× looser than the scale alone would give. The relief exp(c₂ κ a) grows with κ a,
and so does the worst box with κD: 22, 29, 50, 104 and 130 ε from κD = 3 to 1000 at 10⁻⁸. A smaller c₂
lowers ε_l wherever κ a > 0 and leaves it unchanged where κ a = 0. So the degrees never fall,
`MEASURED_YUKAWA` stays covered, and the form and c stand as signed off at CH2.3d1.

**The first value.** Level 5 at κD = 300 needs ε_l ≤ 2.19·10⁻¹⁰ for degree 34, so c₂ ≤ 0.1286.
c₂ = 0.125 gave 71.9 ε there and 77.2 ε at κD = 1000 (job 686425 reran `verify`, `boxes`, `domain` and
`time` under it, all within ε and the bound at the κD they ran). The self-review asked for a box run
between κD = 300 and the bound's edge. There c₂ = 0.125 left **119.3 ε** (κD = 400) and **122.3 ε**
(κD = 500), with level 5 at 33 in both.

**The grid.** We ran W1@16 with the constant density at 10⁻⁷ and 10⁻⁸ on the M6, through
`helmholtz_boxes --yukawa c,c₂`, and took the worst box at 10⁻⁸ (10⁻⁷ is lower everywhere):

| term | κD 300 | 350 | 400 | 450 | 500 | 600 | 700 | 1000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| c = 0.5, c₂ = 0.15 (CH2.3d1) | 103.5 | | | | | | | 130.2 |
| c = 0.5, c₂ = 0.125 | 71.9 | | 119.3 | | 122.3 | | | 77.2 |
| c = 0.5, c₂ = 0.11 | 70.5 | | 83.7 | | 86.7 | | 97.5 | 59.0 |
| **c = 0.5, c₂ = 0.10** | **70.5** | **77.9** | **83.7** | **86.2** | **86.5** | **81.4** | **70.9** | **59.0** |
| c = 0.75, c₂ = 0.15 | 71.9 | | 84.4 | | **122.7** | | **133.7** | |

The level-5 degrees at 10⁻⁸ for κD 300, 400, 500 and 1000:
- CH2.3d1's term: 33, 33, 32, 29;
- c₂ = 0.125: 34, 33, 33, 31;
- c₂ = 0.11 and 0.10: 34, 34, 34, 32;
- c = 0.75: 34, 34, 33, 30.

Raising the scale c tightens every deep level alike. It mends κD = 300 and 400 but not 500, where the
damping relief already exceeds the extra scale. c₂ = 0.11 meets the bound in range but leaves 97.5 ε
at κD = 700. c₂ = 0.10 has the same in-range worst box (86.5 ε) and keeps 70.9 ε at κD = 700, for one
more degree on levels 3–4 at some κD. Kathleen's `boxes-c010` reproduces the M6's values to the digit
at κD 300, 400, 500 and 1000.

## 5. Depth against κ a₀: the refined tree

The scans ran on `w2:30000x100@16` (228,952 points, ten levels: the cap's levels reach level 9).
There were 242 points over κD 3–300, both densities, D1's six ε, at ε/2. The table gives the largest
excess of the measured degree over the plateau, by κD and level, with κ a₀ = (√3/2) κD:

| κD (κ a₀) | constant: levels → excess | random: largest excess |
| --- | --- | --- |
| 3 (2.6) | ≤ −1 everywhere | ≤ −3 |
| 10 (8.7) | +0 (levels 4, 5) | ≤ −2 |
| 30 (26) | +0 (levels 4–6) | ≤ −2 |
| 100 (87) | +1 (levels 6, 7), +2 (level 8, 10⁻⁶ and 10⁻⁸) | +1 (level 8, 10⁻⁶) |
| 300 (260) | +2 (levels 6, 7), +4 (level 8, 10⁻⁸), +2 (level 9) | +1 (level 8, 10⁻⁶) |

**Coverage.** The default's margin over the measured degree (c₂ = 0.10) is at least +1 on the constant
density (κD = 3, level 3, 10⁻³ and 10⁻⁴, where the term is the plateau) and at least +3 on random
charges. No point lies above the term at c₂ = 0.15, 0.125 or 0.10. The 28 points above the plateau
where c κ a₀ > 1 are `MEASURED_YUKAWA_REFINED` in `tetraleaf-exec`'s `tests/helmholtz/degree.rs`
(`ch2-3d2-tables.py measured`). The coverage test now holds both CH2.3d1's rule and the default to
them and to CH2.3d1's 63.

**Depth.** CH2.3d1's excess on W1@16 at the same κD was +5 (κD = 100) and +8 (κD = 300) on levels 5
and 6. Here the levels are three deeper, yet the excess is half of that. Depth alone does not raise
it. That fits CH2.3d1's reading: the misses scale with the constant density's field norm (κ a₀ and
how the points fill the domain), not with a level's place in the tree. The probe's launch (κD = 100,
constant) found the same: +2 at most, against W1@16's +5 at the same κ a₀ = 86.6.

**The plateau's own +1** with random charges (CH2.3d1: W1@16's level 6 at 10⁻⁶ at every κD, the FMM
within 0.17 ε) recurs here on the deepest occupied level, level 8, at κD = 100 and 300, at 10⁻⁶ only.
There c κ a₀ = 43 and 130, so the term puts the degree 7 and 10 above the plateau and covers it.
Where c κ a₀ ≤ 1 (κD ≤ 2.3) the term is the plateau, and the scans at κD = 3 show no excess. The FMM's
random charges stay within 0.113 ε throughout `verify`. We do not amend the plateau for it.

## 6. The pairs' rise at κ a = 16–32

CH2.3d1's pair evidence rose by up to +5 at κ a = 16–32 and 10⁻⁸ (its report §5), and its sign-off
let the FMM bind. The levels with V pairs at κ a in [16, 32] that pruning leaves under the default:

| tree | κD | level | κ a | p (10⁻³–10⁻⁸) | V pairs | the FMM |
| --- | ---: | ---: | ---: | --- | ---: | --- |
| W2, both caps | 100 | 2 | 21.7 | 7–25 | 2,504 | ≤ 0.028 ε |
| W2, both caps | 300 | 4 | 16.2 | 9–30 | 7,356–36,738 (cap 100×) | ≤ 0.013 ε |
| W2, both caps | 1000 | 5 | 27.1 | 9–29 | 16,620–16,750 (cap 100×) | ≤ 0.004 ε |
| W1@16 | 300 | 3, 4 | 32.5, 16.2 | 24, 30 at 10⁻⁸ | 12,216; 54,000 | level 3: share 0.000; level 4: 0.041 |
| scans' tree | 300 | 4 | 16.2 | – | – | −8 and −11 (constant), −18 (random) below the plateau |

(The table's degrees are c₂ = 0.15's, from `verify` and the level study; c₂ = 0.10 raises some by one
or two, and the errors fall.)

In the level study, raising level 3 (κ a = 32.5) by 18 degrees changes no digit of the worst box.
Level 4 (κ a = 16.2) carries 4 % of the error and level 5 (κ a = 8.1) the rest. The scans put the
FMM's degree at κ a ≥ 16 8–18 below the plateau. The pairs' rise does not show in the FMM; the
amendment acts at κ a ≈ 8–27, through the field's scale.

## 7. A large named domain

W1 at 10⁵ points in [−1.5, 2.5]³ (`--margin 1.5`): the domain 4 wide, κ a₀ 4× the points' bounding
cube's, so the term's scale is 4× tighter for the same points. Each cell gives the worst box over ε
and ℓ2 over ε, reading c₂ = 0.15 | the plateau | c₂ = 0.10:

| κD | constant | random |
| ---: | --- | --- |
| 3 | 1.3, 0.059 \| 7.6, 0.241 \| 1.3, 0.059 | 2.2, 0.018 \| 11.1, 0.080 \| 2.2, 0.018 |
| 30 | 1.3, 0.022 \| 67.7, **1.010** \| 0.9, 0.016 | 0.3, 0.002 \| 11.3, 0.058 \| 0.2, 0.001 |
| 100 | 2.0, 0.009 \| **196.7**, 0.568 \| 2.0, 0.006 | 0.1, 0.000 \| 10.5, 0.023 \| 0.1, 0.000 |
| 300 | 1.3, 0.002 \| **108.9**, 0.135 \| 1.1, 0.001 | 0.0, 0.000 \| 2.4, 0.003 \| 0.0, 0.000 |

The term tightens most here, as CH2.3d1's report expected: at most 2.2 ε (worst box) and 0.059 ε
(ℓ2). On the plateau the constant density misses ε at κD = 30 (1.010 ε) and the box bound at
κD = 100 and 300, as on its own cube (CH2.3c: 1.01 ε at κD = 30 with pruning off).

## 8. Cost

Build plus one evaluation (the second of `--evaluations 2`), on W1 and W3 at 10⁶ with random charges,
against the plateau (`ch4-8b`), each setting in its own launch, A B B A per case; the ratio is that of
the pairs' means. Job 686505 (c₂ = 0.10), beside job 686363 (c₂ = 0.15):

| tree | κD | ratio at 10⁻³, 10⁻⁶, 10⁻⁸ (c₂ = 0.10) | evaluation ratio at 10⁻⁸ | geometric mean | c₂ = 0.15: mean (largest) |
| --- | ---: | --- | ---: | ---: | --- |
| W1 | 10 | 1.01, 1.08, 1.13 | 1.27 | 1.07 | 1.07 (1.13) |
| W1 | 30 | 1.02, 1.11, 1.20 | 1.42 | 1.11 | 1.12 (1.20) |
| W1 | 100 | 1.04, 1.15, 1.32 | 1.68 | 1.17 | 1.15 (1.24) |
| W1 | 300 | 1.09, 1.17, 1.34 | 1.72 | 1.20 | 1.16 (1.26) |
| W1 | 1000 | 1.07, 1.12, 1.27 | 1.60 | 1.15 | 1.09 (1.14) |
| W3 | 10 | 1.01, 1.11, 1.21 | 1.29 | 1.11 | 1.12 (1.18) |
| W3 | 30 | 1.03, 1.22, 1.35 | 1.51 | 1.19 | 1.21 (1.35) |
| W3 | 100 | 1.09, 1.29, 1.48 | 1.69 | 1.27 | 1.22 (1.40) |
| W3 | 300 | 1.04, 1.26, 1.43 | 1.60 | 1.23 | 1.19 (1.35) |
| W3 | 1000 | 1.01, 1.10, 1.11 | 1.15 | 1.07 | 1.01 (1.04) |

- **All 30 cases:** 1.16× by geometric mean, the largest 1.48×, the least 1.01×. CH2.3d1's c₂ gave
  1.13×, 1.40× and 0.98×; c₂ = 0.125 (job 686425) gave 1.14× and 1.47×.
- **Build and evaluation.** The build ratio is 0.97–1.02×. The evaluation ratio is up to 1.72×; a
  build plus one evaluation takes 1.3–3.6 s here, so the unchanged build dilutes it. The cost is
  largest at small ε and κD 30–300, where c κ a₀ is large and the damping relief small.
- **Accuracy.** Every run lies within ε: at most 0.037 ε under the default, 0.182 ε under the plateau.
- **Nodes.** The jobs ran on different nodes; the plateau's times agree between jobs 686363 and 686505
  within 4.3 % per case.

The indicative cost on the 10⁵ trees of `verify` and `domain` (one launch each; c₂ = 0.10 from job
686505 against job 686236's plateau, so across nodes), geometric means by κD:

| κD | ≤ 1 | 3 | 10 | 30 | 100 | 300 | 1000 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| c₂ = 0.10 | 0.99–1.00 | 1.02 | 1.08 | 1.16 | 1.22 | 1.20 | 1.20 |
| c₂ = 0.15 | 0.99 | 1.03 | 1.09 | 1.16 | 1.20 | 1.17 | 1.14 |

The largest single case is 1.49× under c₂ = 0.10 and 1.44× under c₂ = 0.15.

## 9. Questions for sign-off

Signed off 2026-12-01 by the user, "Q1-4 as recommended" (PR #287); proposal §3.5 and §5.5 amended
(its Appendix A).

1. Make the Yukawa term the default (`DegreeRule::CALIBRATED`) with c₂ lowered from 0.15 to 0.10
   (`CH2_3D2_YUKAWA`), so that §9.1's box bound holds?
   - Under CH2.3d1's c₂ one worst box (W1@16, constant, κD = 300, 10⁻⁸) lay at 103.5 ε. Under 0.125,
     two lay at 119 and 122 ε (κD 400 and 500).
   - Under 0.10 every case lies within ε and the bound, at most 86.5 ε (§3, §4).
   - `DegreeRule::CH2_3D1` keeps CH2.3d1's term and `CH4_8B` the plateau, both opt-in.
2. Accept the cost on random charges, which the rule cannot avoid, since it reads k, the domain and ε
   only (constraint 9)? It is 1.16× by geometric mean on W1 and W3 at 10⁶, at most 1.48× (§8).
   CH2.3d1's question 3 accepted 1.09–1.22× as indicative.
3. Leave the plateau's own +1 with random charges on the deepest level at 10⁻⁶ unamended (§5)? The FMM
   is within 0.113 ε on W2 and 0.17 ε on W1@16 there.
4. Amend proposal §3.5 and §5.5 to the default with c₂ = 0.10? Both were amended at CH2.3d1: §3.5
   names e^{0.15 κ a_l}, and §5.5 says "opt-in until CH2.3d2 verifies it on the worst cases and makes
   it the default".
