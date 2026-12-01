# Helmholtz CH2.3d2: Yukawa's degrees on the worst cases, and the default

Task plan: `docs/helmholtz/tasks/CH2.3d2.md`. Branch `tbetcke/h-ch2-3d2`. Runs: Kathleen
(`tools/helmholtz/ch2-3d2-runs.sh`, stages `verify`, `boxes`, `scans`, `domain`, `time`) and the M6
(the level study of the one worst box above the bound); tables by `tools/helmholtz/ch2-3d2-tables.py`.
Raw outputs: `~/projects/fmm-archive/kathleen/runs/ch2-3d2/{probe,verify,boxes,scans,domain,time}`
(CH2.3d1's term, c₂ = 0.15), `…/{verify,boxes,domain,time}-d2` (the default as amended, c₂ = 0.125),
and `~/projects/fmm-archive/m6/ch2-3d2/`.

## 0. Summary

- **CH2.3d1's term met ε everywhere, but one worst box missed the 100 ε bound by 3.5 %.** We ran
  CH2.3d1's rule, the plateau at ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)) with c = 0.5 and
  c₂ = 0.15, on every case CH2.3d names. Every ℓ2 error lay within ε. Of the 40 box-measure cases,
  one exceeded §9.1's bound: W1's constant density with 16-point leaves had its worst box at
  **103.5 ε** at κD = 300 and 10⁻⁸ (§3). The plateau, the default before, had 2,541 ε there and
  missed ε itself on three cases.
- **The amendment lowers c₂ from 0.15 to 0.125** (`CH2_3D2_YUKAWA`, §4). 92 % of the worst box's
  error came from level 5 (κ a = 8.1). The term's damping side, exp(c₂ κ a), had loosened that
  level's tolerance. One degree more there gives 73.6 ε, and any c₂ ≤ 0.128 adds that degree.
  - Lowering c₂ only lowers ε_l. Every degree CH2.3d1's term covered stays covered, so no scanned
    point is lost.
  - The worst box under the amended default is 71.9 ε at κD = 300 and 77.2 ε at κD = 1000 (130.2 ε
    before; κD = 1000 is beyond the gate, and is reported).
  - `DegreeRule::CALIBRATED` now carries this term. `DegreeRule::CH2_3D1` keeps the term as signed
    off.
- **Under the amended default every case lies within ε and the box bound** (Kathleen job 686425):
  - `verify`: 36 of 36 cases within ε, at most 0.304 ε.
  - `boxes`: 40 of 40 cases within the bound, the largest 71.9 ε (W1@16, constant, κD = 300,
    10⁻⁸); 77.2 ε at κD = 1000.
  - `domain`: 8 of 8, at most 2.2 ε (worst box) and 0.059 ε (ℓ2).
  - `time`: all within ε, at most 0.043 ε.
- **Depth does not raise the excess; κ a₀ does** (§5). The refined tree is W2 with the 100× cap at
  n = 3·10⁴ and 16-point leaves: 2.3·10⁵ points, ten levels against W1@16's seven. Its constant
  density needs at most +4 over the plateau, on level 8 at κD = 300; W1@16 needed +8 there. All 242
  scanned degrees lie at or below the term under either c₂. The plateau's own +1 with random charges
  recurs on the deepest levels at κD = 100 and 300 (ε = 10⁻⁶), where c κ a₀ > 1 and the term covers
  it.
- **The pairs' rise at κ a = 16–32 does not show in the FMM** (§6). The levels the default leaves
  unpruned there (W2 at κD = 100, 300, 1000, κ a 16.2–27.1) are within ε. On the worst box's tree,
  raising levels 2 and 3 (κ a 65 and 32) by 18 degrees changes nothing.
- **A large named domain is covered** (§7). On W1 in [−1.5, 2.5]³ (κ a₀ four times the points'),
  CH2.3d1's term has its worst box at 2.2 ε and ℓ2 at 0.059 ε. The plateau misses ε once (1.01 ε)
  and the box bound twice (196.7 ε and 108.9 ε).
- **Cost on random charges** (§8): build plus one evaluation on W1 and W3 at 10⁶, against the
  plateau, ABBA in separate launches. The amended default costs 1.14× (geometric mean over 30 cases),
  the largest 1.47× (W3, κD = 100, 10⁻⁸) and the least 0.99×. The build is unchanged; the evaluation
  costs up to 1.71×. CH2.3d1's c₂ gave 1.13× and 1.40×. CH2.3d1's sign-off accepted 1.09–1.22× as
  indicative, which this measures.

## 1. Setup

Every run uses Kathleen (`singlenode`, one node of 2 × 20 Cascade Lake cores, 1 rank × 40 threads,
f64), with the slow nodes c11b-004 and c11b-013 excluded. Each run takes the library's defaults with
pruning at its default (θ_D = 0.01), real charges, gradients, and §9.1's 1,000 sampled targets with
φ and ∇φ relative ℓ2. Each rule runs in its own launch.

| job | node | stage | launches |
| --- | --- | --- | ---: |
| 686235 | node-c11b-026 | the probe: the heaviest launch of each stage | 5 |
| 686236 | node-c11a-078 | `verify`, `domain` (c₂ = 0.15 and the plateau) | 72 + 16 |
| 686278 | node-c11a-078 | `boxes` (c₂ = 0.15 and the plateau) | 80 |
| 686287 | node-c11b-026 | `scans` (the rest of the probe's) | 9 |
| 686363 | node-c11a-078 | `time` (c₂ = 0.15 against the plateau) | 120 |
| 686425 | node-c11b-014 | `verify-d2`, `domain-d2`, `time-d2`, `boxes-d2` (the amended default) | 36 + 8 + 120 + 40 |

The trees:
- **W2 at a fixed N.** `w2:100000` is W1's sphere at 10⁵ points with W2's cap at 10× the density,
  160,288 points (`Workload::W2n`). `w2:100000x100` has the cap at 100×, 763,174 points.
- **W1@16 and W3:** W1 and W3 at 10⁵ points; W1@16 has 16 points per leaf.
- **The scans' tree:** `w2:30000x100@16`, 228,952 points with 16 points per leaf, ten levels.

The stages:
- `verify`: `helmholtz_accuracy` at the six ε of D1. It runs both W2 trees at κD 0.01, 0.1, 1, 3, 10,
  30, 100, 300 and 1000 with both densities.
- `boxes`: `helmholtz_boxes --m2l defaults` at the six ε, one reference per case. It runs W1@16, both
  W2 trees and W3 at κD 3, 30, 100, 300 and 1000 with both densities. The reference is the direct sum
  at every point up to 2·10⁵ points; above that (the 100× cap) it is the samples plus two targets per
  box of the deepest level.
- `scans`: `helmholtz_calibrate --scan levels` with CH2.3d1's hold (`--hold 0.30,0.25,2.60,1
  --hold-eps 1e-10 --min-x 0.25 --first 3`) at κD 3, 10, 30, 100 and 300, both densities.
- `domain`: `helmholtz_boxes --margin 1.5` on W1 at 10⁵ points, κD 3, 30, 100 and 300, both
  densities.
- `time`: `helmholtz_accuracy --evaluations 2` on W1 and W3 at 10⁶ points with random charges, κD 10,
  30, 100, 300 and 1000, and ε 10⁻³, 10⁻⁶ and 10⁻⁸. Each case runs calibrated:a, ch4-8b:a, ch4-8b:b,
  calibrated:b, each in its own launch.

CH2.3d1's `verify` ran CH2.1b's 114 cases and the record's misses under exactly CH2.3d1's rule, so
they were not run again here. The amended term only raises Yukawa's degrees over that rule.

## 2. Within ε: W2 at a fixed N

The largest §9.1 error over ε, over the six ε, under CH2.3d1's term (c₂ = 0.15) and the plateau
(`ch4-8b`):

| tree | density | κD 0.01–3 | 10 | 30 | 100 | 300 | 1000 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| W2, cap 10× | constant | 0.219–0.250 / same | 0.122 / 0.349 | 0.050 / 0.503 | 0.026 / 0.587 | 0.007 / 0.482 | 0.002 / 0.061 |
| W2, cap 10× | random | 0.113 / 0.113 | 0.033 / 0.113 | 0.011 / 0.110 | 0.004 / 0.091 | 0.001 / 0.041 | 0.000 / 0.005 |
| W2, cap 100× | constant | 0.279–0.304 / same | 0.133 / 0.413 | 0.061 / 0.614 | 0.028 / 0.806 | 0.013 / 0.719 | 0.004 / 0.343 |
| W2, cap 100× | random | 0.095–0.102 / 0.102 | 0.021 / 0.102 | 0.009 / 0.102 | 0.002 / 0.098 | 0.001 / 0.081 | 0.000 / 0.035 |

All 36 cases lie within ε under both rules: at most 0.304 ε under the term and 0.806 ε under the
plateau. At κD ≤ 3, c κ a₀ ≤ 1.3 and the term is the plateau or one degree above it. W2 was the real-k
record's worst density on the box bound (CH4.8a); on Yukawa its cap stacks no misses.

Under the amended default (job 686425) all 36 cases lie within ε, at most 0.304 ε (the cap 100×,
κD = 3, constant, 10⁻⁴: the plateau there). The cases at κD ≥ 10 fall a little further (constant,
κD = 300: 0.006 and 0.010 ε).

## 3. The box measure

The worst box of the deepest level is the largest error at one of a box's targets over the
reference's RMS. The table gives it over ε at its ε, with the ℓ2 error over ε over all the
reference's targets, for the constant density. Each cell reads c₂ = 0.15 | plateau:

| tree | κD 3 | 30 | 100 | 300 | 1000 |
| --- | --- | --- | --- | --- | --- |
| W1@16 | 21.9, 0.31 \| 31.9, 0.31 | 28.9, 0.19 \| **290.3, 1.83** | 50.4, 0.12 \| **1021.7, 2.84** | **103.5**, 0.04 \| **2541.2, 1.68** | 130.2, 0.01 \| 436.7, 0.03 |
| W2, cap 10× | 11.1, 0.25 \| 18.8, 0.25 | 4.1, 0.05 \| 45.7, 0.50 | 3.0, 0.03 \| 81.3, 0.59 | 2.8, 0.01 \| 92.8, 0.48 | 0.8, 0.00 \| 20.2, 0.06 |
| W2, cap 100× | 10.6, 0.30 \| 20.3, 0.30 | 2.6, 0.06 \| 49.3, 0.61 | 1.6, 0.03 \| 89.8, 0.81 | 1.5, 0.01 \| **145.1**, 0.72 | 1.0, 0.00 \| 127.5, 0.34 |
| W3 | 2.4, 0.04 \| 3.0, 0.05 | 0.8, 0.01 \| 3.2, 0.11 | 0.7, 0.00 \| 2.6, 0.02 | 0.0 \| 0.0 | 0.0 \| 0.0 |

The random charges' worst box is at most 12.9 ε under the term (W1@16, κD = 3) and 26.1 ε under the
plateau. Under the term, 39 of the 40 cases lie within the bound (κD ≤ 500). The exception is W1@16 at
κD = 300 and 10⁻⁸, at 103.5 ε. Beyond the bound's range, W1@16 at κD = 1000 reaches 130.2 ε. The
plateau misses the bound four times, up to 2,541 ε, and ε three times (W1@16, constant: the record's
1.83, 2.84 and 1.68 ε).

The worst box grows with κD on W1@16 under the term: 22, 29, 50, 104 and 130 ε from κD = 3 to 1000 at
10⁻⁸. The worst boxes lie at the sphere's tangent points with the bounding cube, as CH4.4a found on
real k. Their worst targets sit near a corner of their box on levels 2–5 (|v|/r = 1.72, 1.71, 1.68,
1.64).

## 4. The amendment: c₂ = 0.125

The level study (`helmholtz_boxes --study levels`, M6, 1 × 6, on the case above at 10⁻⁸ alone; the
reference at every point) gives each level's part of ∇φ's error:

| level | κ a | p | raised to | share of Σ\|e\|², ∇φ | at the worst box |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 65.0 | 24 | 42 | 0.000 | – |
| 3 | 32.5 | 24 | 42 | 0.000 | – |
| 4 | 16.2 | 30 | 50 | 0.041 | – |
| 5 | 8.1 | 33 | 54 | 0.916 | 0.95 |

With every level raised, the worst box is 0.04 ε. Raising level 5 alone takes it to 9.8 ε. One, two
and three degrees on level 5 (`--raise-by 1,2,3 --raise-levels 5`) take it to 73.6, 53.0 and 38.7 ε.
At κD = 1000 the same study puts 99 % on level 5 (κ a = 27.1, p = 29).

Level 5's tolerance at κD = 300 is ε e^{0.15 · 8.12} / (0.5 · 259.8) = 2.6·10⁻¹⁰, which gives 33.
That is 3.4× looser than the scale alone (ε / 129.9) would give. The relief exp(c₂ κ a) grows with κ a,
and so does the worst box with κD. So c₂ is the constant to amend, not c. Level 5 needs ε_l at most
2.19·10⁻¹⁰ for degree 34, which means c₂ ≤ 0.1286. At κD = 1000 it needs c₂ ≤ 0.1415 for 30. We take
**c₂ = 0.125**: +1 on level 5 at κD = 300 and +2 at κD = 1000.

A smaller c₂ lowers ε_l wherever κ a > 0 and leaves it unchanged elsewhere. So the degrees never fall,
`MEASURED_YUKAWA` stays covered, and no ℓ2 case can lose. The term's other constant and the form
stand as signed off at CH2.3d1.

The amended default's degrees and worst boxes on W1@16 with the constant density (M6, the reference
at every point; at 10⁻⁸ against c₂ = 0.15):

| κD | p at 10⁻⁸ by level (2–6) | worst box at 10⁻⁶, 10⁻⁷, 10⁻⁸ | before |
| ---: | --- | --- | --- |
| 300 | 24, 26, 31, 34, 35 | 37.7, 63.5, 71.9 | 24, 24, 30, 33, 35: 53.7, 89.6, 103.5 |
| 1000 | 24, 24, 24, 31, 35 | 10.1, 34.7, 77.2 | 24, 24, 24, 29, 34: 12.2, 43.7, 130.2 |

Kathleen's `boxes-d2` (job 686425) reruns all 40 cases under the amended default. The constant
density's worst boxes:

| tree | κD 3 | 30 | 100 | 300 | 1000 |
| --- | --- | --- | --- | --- | --- |
| W1@16 | 21.9, 0.31 | 28.9, 0.19 | 48.8, 0.12 | 71.9, 0.03 | 77.2, 0.01 |
| W2, cap 10× | 11.1, 0.25 | 4.1, 0.05 | 2.7, 0.03 | 2.1, 0.01 | 0.5, 0.00 |
| W2, cap 100× | 10.6, 0.30 | 2.6, 0.06 | 1.4, 0.03 | 1.4, 0.01 | 0.6, 0.00 |
| W3 | 2.4, 0.04 | 0.8, 0.01 | 0.3, 0.00 | 0.0 | 0.0 |

The random charges' worst box is at most 12.9 ε (W1@16, κD = 3, where the term is unchanged). All 40
cases lie within the bound and within ε. Kathleen matches the M6's study to the digit (71.9 and
77.2 ε).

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

The default's margin over the measured degree (c₂ = 0.125) is at least +1 (the constant density at
κD = 3, level 3, 10⁻³ and 10⁻⁴, where the term is the plateau) and at least +3 on random charges. No point lies above the term under either c₂. CH2.3d1's excess on W1@16 at the same κD was
+5 (κD = 100) and +8 (κD = 300) on levels 5 and 6. Here the levels are three deeper, yet the excess
is half of that. Depth alone does not raise it. That fits CH2.3d1's reading, that the misses scale
with the constant density's field norm (κ a₀ and the points' share of the domain), not with a
level's place in the tree. The probe's launch (κD = 100, constant) found the same: +2 at most, against
W1@16's +5 at the same κ a₀ = 86.6.

The plateau's own +1 with random charges (CH2.3d1: W1@16's level 6 at 10⁻⁶ at every κD, the FMM
within 0.17 ε) recurs here on the deepest occupied level, level 8, at κD = 100 and 300, at 10⁻⁶ only.
There c κ a₀ = 43 and 130, so the term puts the degree 7 and 10 above the plateau and covers it. Where c κ a₀ ≤ 1 (κD ≤
2.3) the term is the plateau, and the scans at κD = 3 show no excess. The FMM's random charges stay
within 0.113 ε throughout `verify`. We do not amend the plateau for it.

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

In the level study, raising level 3 (κ a = 32.5) by 18 degrees changes no digit of the worst box.
Level 4 (κ a = 16.2) carries 4 % of the error and level 5 (κ a = 8.1) the rest. The scans put the
FMM's degree at κ a ≥ 16 8–18 below the plateau. The pairs' rise does not show in the FMM; the
amendment acts at κ a ≈ 8 and 27, through the field's scale.

## 7. A large named domain

W1 at 10⁵ points in [−1.5, 2.5]³ (`--margin 1.5`): the domain 4 wide, κ a₀ 4× the points' bounding
cube's, so the term's scale is 4× tighter for the same points. Each cell reads c₂ = 0.15 | plateau
(the worst box over ε at its ε; ℓ2 over ε):

| κD | constant | random |
| ---: | --- | --- |
| 3 | 1.3, 0.059 \| 7.6, 0.241 | 2.2, 0.018 \| 11.1, 0.080 |
| 30 | 1.3, 0.022 \| 67.7, **1.010** | 0.3, 0.002 \| 11.3, 0.058 |
| 100 | 2.0, 0.009 \| **196.7**, 0.568 | 0.1, 0.000 \| 10.5, 0.023 |
| 300 | 1.3, 0.002 \| **108.9**, 0.135 | 0.0, 0.000 \| 2.4, 0.003 |

The term tightens most here, as CH2.3d1's report expected, and the errors fall to at most 2.2 ε
(worst box) and 0.059 ε (ℓ2). On the plateau the constant density misses ε at κD = 30 (1.010 ε) and
the box bound at κD = 100 and 300, as on its own cube (CH2.3c: 1.01 ε at κD = 30 with pruning off).

Under the amended default (job 686425) the domain's eight cases are the same to the first digit or
lower: at most 2.2 ε (worst box) and 0.059 ε (ℓ2).

## 8. Cost

Build plus one evaluation (the second of `--evaluations 2`), on W1 and W3 at 10⁶ points with random
charges, against the plateau (`ch4-8b`). Each setting runs in its own launch in the order A B B A per
case, and the ratio is that of the pairs' means. Job 686363 (c₂ = 0.15) and job 686425 (the amended
default):

| tree | κD | ratio at 10⁻³, 10⁻⁶, 10⁻⁸ (c₂ = 0.125) | geometric mean | c₂ = 0.15: mean (largest) |
| --- | ---: | --- | ---: | --- |
| W1 | 10 | 1.02, 1.07, 1.11 | 1.06 | 1.07 (1.13) |
| W1 | 30 | 1.04, 1.10, 1.20 | 1.11 | 1.12 (1.20) |
| W1 | 100 | 1.04, 1.15, 1.29 | 1.16 | 1.15 (1.24) |
| W1 | 300 | 1.07, 1.19, 1.34 | 1.20 | 1.16 (1.26) |
| W1 | 1000 | 1.05, 1.10, 1.21 | 1.12 | 1.09 (1.14) |
| W3 | 10 | 1.00, 1.12, 1.13 | 1.08 | 1.12 (1.18) |
| W3 | 30 | 1.03, 1.19, 1.34 | 1.18 | 1.21 (1.35) |
| W3 | 100 | 1.07, 1.27, 1.47 | 1.26 | 1.22 (1.40) |
| W3 | 300 | 1.07, 1.24, 1.42 | 1.24 | 1.19 (1.35) |
| W3 | 1000 | 1.02, 0.99, 1.02 | 1.01 | 1.01 (1.04) |

Over all 30 cases: 1.14× (geometric mean), the largest 1.47×, the least 0.99× (c₂ = 0.15: 1.13×,
1.40×, 0.98×). The build ratio is 0.99–1.02×; the evaluation ratio is up to 1.71× (W1, κD = 300,
10⁻⁸). A build plus one evaluation takes 1.3–3.6 s here, so the unchanged build dilutes the
evaluation's ratio. Every run lies within ε (at most 0.043 ε under the default, 0.182 ε under the
plateau). The two jobs ran on different nodes (c11a-078, c11b-014); the plateau's times agree between
them within 3.4 % per case.

The build is unchanged (0.99–1.02×). The evaluation pays for the higher degrees, more at small ε and
at κD 30–300, where c κ a₀ is large and the damping relief is still small; at κD = 1000 most levels
are pruned or damped back to the plateau.

The indicative cost on the 10⁵ trees of `verify` and `domain` (one launch each), the default over the
plateau, geometric means by κD (c₂ = 0.15): 0.99 (κD ≤ 1), 1.03, 1.09, 1.16, 1.20, 1.17, 1.14 (κD 3 to
1000), the largest 1.44. For c₂ = 0.125 (job 686425 against job 686236's plateau, different nodes):
1.02, 0.99, 0.99 (κD ≤ 1), 1.02, 1.08, 1.16, 1.20, 1.20, 1.16. Its largest, 1.60 at κD = 0.01, is one
random-charge case on W2, where both rules give the same degrees; it is the spread between nodes and
launches, not the rule. ABBA in one job (§8, the table above) is the measure.

## 9. Questions for sign-off

1. Make the Yukawa term the default (`DegreeRule::CALIBRATED`) with c₂ lowered from 0.15 to 0.125
   (`CH2_3D2_YUKAWA`), for §9.1's box bound? Under CH2.3d1's c₂ one worst box (W1@16, constant,
   κD = 300, 10⁻⁸) lay at 103.5 ε. `DegreeRule::CH2_3D1` keeps CH2.3d1's term and `CH4_8B` the
   plateau, both opt-in.
2. Accept the cost on random charges (§8: 1.14× by geometric mean on W1 and W3 at 10⁶, at most 1.47×), which the rule cannot avoid, since it reads k,
   the domain and ε only (constraint 9; CH2.3d1's question 3 accepted 1.09–1.22× as indicative)?
3. Leave the plateau's own +1 with random charges on the deepest level at 10⁻⁶ (§5; the FMM within
   0.113 ε on W2, 0.17 ε on W1@16) unamended?
4. Proposal §3.5 and §5.5 (amended at CH2.3d1) call the term opt-in until CH2.3d2 and name c₂ = 0.15.
   Amend them to the default with c₂ = 0.125?
