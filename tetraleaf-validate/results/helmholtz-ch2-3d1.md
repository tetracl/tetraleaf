# Helmholtz CH2.3d1: Yukawa's degrees measured, and a rule

Task plan: `docs/helmholtz/tasks/CH2.3d1.md`. Branch `tbetcke/h-ch2-3d1`. Runs: the pair sweep on the
M6 (`helmholtz_yukawa_pairs`), the FMM's level scans and the verification on Kathleen
(`tools/helmholtz/tasks/ch2-3d1-runs.sh`, stages `scans` and `verify`); tables by
`tools/helmholtz/tasks/ch2-3d1-tables.py`. Raw outputs: `~/projects/fmm-archive/m6/ch2-3d1/` and
`~/projects/fmm-archive/kathleen/runs/ch2-3d1/{scans,scans-fast,verify-probe,verify,verify-gap}`.

## 0. Summary

- **Yukawa's misses follow κ a₀, not κ a: our reading is the field's norm.** The FMM's level scans
  (1,763 points: six trees, κD 10⁻²–10³, both densities, D1's six ε) put every excess above +1 over
  the plateau on the constant density, every one above +2 on W1 with 16-point leaves, levels 5 and 6.
  At matched κ a the excess differs by κD: κ a ≈ 0.65 needs −2 on level 2 at κD = 3 but +5 on level 6
  at κD = 50; the deepest level needs 0, +2, +3, +5, +5, +8 at 10⁻⁶ as κD goes 3–300, already +3 at
  κ a = 0.4, where the damping does nothing. Our explanation, not measured directly: ε is relative to
  the field's ℓ2 norm; the constant density's field is the coherent sum over the domain at low κ and a
  sum over a ball of radius about 1/κ under damping, smaller by about κ a₀ (a₀ the domain's
  circumradius), while a level's own contributions are not. Random charges, whose field cancels far
  away with or without damping, need at most +1 anywhere (§2). The evidence is one tree's deep levels,
  so "deepest level" and κ a₀ are not separated (CH2.3d2's refined tree tests it).
- **The rule.** `DegreeRule::CH2_3D1` (opt-in): on Yukawa, the plateau at
  ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)), c = 0.5, c₂ = 0.15 (`YukawaTerm`; κ a the level's,
  κ a₀ the domain's). It covers every scanned degree (§1's scans) but the plateau's own two (+1 at 10⁻⁶ with random
  charges at κ a₀ = 0.009 and 0.87, where c κ a₀ ≤ 1 and the term is the plateau); c = 0.5 is the least
  scale without a miss of its own, c₂ = 0.15 the most damping relief at it (§3). A table in (κ a, ε),
  the plan's candidate, zigzagged between bands (+8, then −1) and is not used.
- **In the full FMM, within ε everywhere.** Under the rule all 128 cases of `verify` (W1, W3, W4's
  sphere, Plummer sphere and clusters at 10⁵, W1 and W3 with 16-point leaves, κD 10⁻²–10³, both
  densities, six ε; and W1 at 10⁶, κD = 100) lie within ε, the largest 0.306 ε; the default (the
  plateau) misses exactly the five cases the record names, 1.01–2.94 ε, which the rule takes to
  0.04–0.19 ε (§4). The rest of CH2.1b's 114 cases' trees (W4's cube at 10⁵, W3 at 10⁶; 36 cases a
  rule) are within ε under both, at most 0.182 ε (§4.3).
- **Pair evidence and FMM evidence disagree at large κ a**, and the FMM's binds: per pair against its
  own near scale the degree rises by up to +5 at κ a = 16–32 and 10⁻⁸; the FMM's level scans sit 9–18
  below the rule there (§5). The pair degrees, about twice the plateau at every κ a (S7's gap), and
  their rise with κ a do not enter the rule, whose damping side loosens ε_l as κ a grows. Sign-off
  question 2.
- **Cost.** Build plus one evaluation under the rule against the default, one launch each on Kathleen
  (indicative, not a timing decision): 0.99–1.02× (geometric mean) at κD ≤ 3, 1.08–1.22× at κD ≥ 10,
  at most 1.71× (§4.2). The rule cannot tell the densities apart, so random charges pay too (1.09–1.22×).

## 1. Setup

- **Pairs** (M6, f64, MPI-free; `tetraleaf_validate::helmholtz_yukawa_pairs`): S7's chains on
  `tetraleaf_ref`'s Yukawa operators, C1 (P2M → M2L → L2P) and C2 (P2M in the 8 children → M2M → M2L →
  L2L → L2P in the children), over the 16 V classes, uniform and corner placements, two draws; the
  error at the targets over the same sources' direct field at the targets moved into the face-adjacent
  box (the near scale), beside the kernel scale and the pair's own field (S7's norm). The smallest
  degree meeting ε/2 at three degrees in a row (`Curve`).
- **Level scans** (`helmholtz_calibrate --scan levels`, Kathleen, 1 × 40, pruning off): every level
  ≥ 2 scanned in turn, the others held at S7's degree at 10⁻⁸ (W3 with 16-point leaves: at the plateau
  at 10⁻¹⁰, 36, below); trees W1 (`w1:100000`), W3, W4's sphere and clusters at 10⁵ with the default
  leaves, W1 and W3 at 10⁵ with 16 points per leaf; κD 0.01, 1, 3, 10, 30, 50, 100, 300, 1000; random
  and constant densities. Jobs 677775 and 677776 (node-c11a-004, node-c11a-006: every tree but W3 with
  16-point leaves, then cancelled at 5 h 24 min, W3@16 taking an hour a launch), 677975–677978
  (node-c11b-016, node-c11a-121: W3@16 at κD 3–1000 with `--hold 0.30,0.25,2.60,1 --hold-eps 1e-10
  --min-x 0.25 --first 3`, and W1@16 at κD = 30, constant, with the same, as the hold's check: 29 of
  29 points the same degree as under S7's hold; the 30th, degree 3 at 10⁻³, lies below the first
  degree scanned). Not scanned: κD = 0.1 (the plan's list; κD 0.01 and 1 bound it, both on the
  plateau, and `verify` runs it), and on W3 with 16-point leaves the levels at κ a < 0.25 (where W1@16
  has +2 and +3 on its deepest level; W3@16's FMM is within 0.27 ε there, §4.1).
- **Verification** (`helmholtz_accuracy`, Kathleen, 1 × 40, the library's defaults with pruning,
  `--rule calibrated` and `--rule ch2-3d1` one launch each, 1,000 sampled targets, §9.1's norms):
  probe 678098 (node-c11a-029), jobs 678099 and 678100 (node-c11b-041, node-c11b-002), 256 launches;
  job 678101 (node-c11b-002), 72 launches (§4.3).

## 2. The level scans

The largest excess of a scanned degree (at ε/2) over the plateau, by κ a band (both densities; points
in parentheses):

| κ a | 10⁻³ | 10⁻⁴ | 10⁻⁵ | 10⁻⁶ | 10⁻⁷ | 10⁻⁸ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (0, 0.5] | +2 (132) | +3 (142) | +3 (142) | +3 (142) | +2 (142) | +2 (142) |
| (0.5, 1] | +2 (30) | +3 (32) | +4 (32) | +5 (32) | +3 (32) | +2 (32) |
| (1, 2] | +3 (32) | +5 (32) | +5 (34) | +5 (34) | +4 (34) | +4 (34) |
| (2, 3] | +2 (24) | +2 (26) | +3 (26) | +3 (26) | +1 (26) | +1 (26) |
| (3, 4] | +0 (9) | +1 (12) | +0 (14) | +0 (14) | −1 (14) | −1 (14) |
| (4, 6] | +4 (8) | +6 (22) | +6 (24) | +8 (24) | +6 (25) | +5 (26) |
| (6, 8] | −4 (2) | −2 (6) | −2 (10) | −1 (10) | −3 (11) | −3 (12) |
| (8, 12] | −2 (1) | +0 (1) | +2 (11) | +3 (22) | +2 (28) | +3 (28) |
| (12, 16] | – | +2 (1) | +5 (2) | +7 (2) | +6 (2) | +7 (2) |
| (16, 24] | – | – | – | −5 (2) | −4 (4) | −3 (12) |
| (24, 32] | – | – | – | – | −10 (1) | −8 (1) |

Random charges alone: at most +1 in every cell (at 10⁻⁶, κ a ≤ 2 and (4, 6]). Every cell above +2 is
W1's constant density with 16-point leaves, on its two deepest levels (5 and 6). Per level on that
tree (`ch2-3d1-tables.py levels`), the excess at 10⁻⁶:

| κD | level 2 | level 3 | level 4 | level 5 | level 6 | κ a at level 6 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.01 | −2 | −2 | −2 | −2 | −1 | 0.0001 |
| 3 | −2 | −2 | −1 | −2 | +0 | 0.041 |
| 10 | −1 | −1 | +0 | +0 | +2 | 0.135 |
| 30 | −1 | +0 | +1 | +1 | +3 | 0.406 |
| 50 | −5 | +0 | +2 | +2 | +5 | 0.677 |
| 100 | – | −3 | +2 | +3 | +5 | 1.35 |
| 300 | – | – | −5 | +3 | +8 | 4.06 |
| 1000 | – | – | – | – | +7 | 13.5 |

(– : the level met ε/2 at the scan's first degree.) A level's excess grows with κD at small κ a, then
falls once its own damping wins (level 2 at κD ≥ 50, level 4 at 300): the scale of the field against
the level's contributions, then the level's damping. The table in κ a bands mixes the two and zigzags.

## 3. The rule and its fit

`YukawaTerm` (`tetraleaf-exec`, `helmholtz::degree`): on Yukawa a level's degree is the plateau at

```text
ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)),
```

never below the plateau (ε_l ≤ ε), the plateau where c κ a₀ ≤ 1, never falling as ε falls, never
rising as κ a rises or as κ a₀ falls. `ch2-3d1-tables.py fit` over c ∈ {0.25, 0.35, 0.5, 0.75, 1} and
c₂ ∈ {0, 0.1, …, 0.5}, counting the misses where c κ a₀ > 1 (below it a miss is the plateau's):

| c | c₂ | misses (c κ a₀ > 1) | mean degrees above the measured |
| ---: | ---: | ---: | ---: |
| 0.25 | 0 | 4 | 5.88 |
| 0.35 | 0 | 2 | 6.17 |
| 0.5 | 0 | 0 | 6.68 |
| 0.5 | 0.15 | **0** | **6.05** |
| 0.5 | 0.2 | 1 | 5.85 |
| 0.75 | 0.2 | 0 | 6.38 |
| 1.0 | 0.25 | 0 | 6.54 |

The grid is coarse (nothing between c = 0.35 and 0.5 was tried), and "a miss of its own" moves with c
(the threshold c κ a₀ > 1): at c = 0.25 one more point falls below it (κ a₀ < 4). At the chosen c the
two points left out lie at κ a₀ ≤ 0.87. Both are W1 with 16-point leaves, level 6, 10⁻⁶, random
charges, as are all eight random-charge points above the plateau (+1 at every κD from 0.01 to 300; the
term covers the six at κD ≥ 3 incidentally): the plateau itself misses ε/2 by one degree there, whatever
κ, while the FMM stays within ε (0.171 ε). CH2.3d2 names it.

The plateau alone is 4.07 degrees above the measured on the points it covers (a level scan measures
one level; the plateau's margin is for all levels at once). The chosen rule's excess by band is at most
0 everywhere on the constant density and +1 only at the plateau's own two points. `MEASURED_YUKAWA` in
`tetraleaf-exec/tests/helmholtz/degree.rs` holds the 63 (κ a, κ a₀, ε) above the plateau with
c κ a₀ > 1, their largest degree; the rule covers them.

## 4. The full FMM

### 4.1 Errors

The largest error over the six ε (φ or ∇φ, relative ℓ2 over ε) per tree and density over κD
10⁻²–10³, and the cases above ε (`ch2-3d1-tables.py verify`; 128 cases a rule):

| tree | density | default: largest (κD) | above ε | CH2.3d1: largest (κD) | above ε |
| --- | --- | ---: | ---: | ---: | ---: |
| W1 10⁵ | constant | 1.010 (30) | 1 | 0.241 (3) | 0 |
| W1 10⁵ | random | 0.080 (0.01) | 0 | 0.080 (0.01) | 0 |
| W1 10⁵, 16 per leaf | constant | 2.840 (100) | 3 | 0.306 (3) | 0 |
| W1 10⁵, 16 per leaf | random | 0.171 (0.01) | 0 | 0.171 (0.01) | 0 |
| W1 10⁶ (κD = 100) | constant | 2.940 (100) | 1 | 0.140 (100) | 0 |
| W1 10⁶ (κD = 100) | random | 0.072 (100) | 0 | 0.003 (100) | 0 |
| W3 10⁵ | constant | 0.127 (10) | 0 | 0.043 (3) | 0 |
| W3 10⁵ | random | 0.139 (0.01) | 0 | 0.139 (0.01) | 0 |
| W3 10⁵, 16 per leaf | constant | 0.223 (30) | 0 | 0.061 (3) | 0 |
| W3 10⁵, 16 per leaf | random | 0.270 (0.01) | 0 | 0.270 (0.01) | 0 |
| W4 clusters 10⁵ | constant | 0.124 (300) | 0 | 0.046 (0.01) | 0 |
| W4 clusters 10⁵ | random | 0.199 (0.01) | 0 | 0.199 (0.01) | 0 |
| W4 Plummer 10⁵ | constant | 0.199 (300) | 0 | 0.050 (0.01) | 0 |
| W4 Plummer 10⁵ | random | 0.267 (0.01) | 0 | 0.267 (0.01) | 0 |
| W4 sphere 10⁵ | constant | 0.012 (30) | 0 | 0.005 (0.01) | 0 |
| W4 sphere 10⁵ | random | 0.043 (3) | 0 | 0.043 (3) | 0 |

The default's five misses are the record's: W1's constant density at 10⁵ (κD = 30, ∇φ 1.01 ε at
10⁻⁴), with 16-point leaves (κD 30, 100, 300: 1.83, 2.84, 1.68 ε) and at 10⁶ (κD = 100: 2.94 ε at
10⁻⁴; CH2.1c measured 2.6 ε at 10⁻⁶). Under the rule they are 0.104, 0.185, 0.120, 0.038 and 0.140 ε.

### 4.2 Cost

Build plus one evaluation, the rule over the default, per run row (tree, κD, density, ε; 984 rows of
§4.1 and §4.3), per κD (`ch2-3d1-tables.py cost verify verify-gap`; one launch each on Kathleen,
Kathleen's run-order drift of 1.09–1.20× unaddressed: indicative, no decision rests on it):

| κD | 0.01 | 0.1 | 1 | 3 | 10 | 30 | 100 | 300 | 1000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| geometric mean | 0.99 | 0.99 | 1.01 | 1.02 | 1.10 | 1.18 | 1.22 | 1.16 | 1.08 |
| largest | 1.17 | 1.11 | 1.14 | 1.17 | 1.63 | 1.44 | 1.64 | 1.68 | 1.71 |
| random charges: geometric mean | 0.99 | 0.99 | 1.00 | 1.01 | 1.10 | 1.18 | 1.22 | 1.16 | 1.09 |

At κD ≤ 1 the degrees are the plateau's under both rules, so those columns show the spread of two
launches of the same work.

### 4.3 CH2.1b's other cases

CH2.1b's 114 cases also ran W4's cube at 10⁵ and W3 at 10⁶ (random charges, κD 10⁻²–10³, ε 10⁻³,
10⁻⁶, 10⁻⁸). Job 678101 (node-c11b-002) ran both, at the verification's settings, both densities and
the six ε, κD 0.01–1000 (72 launches): 36 cases a rule, none above ε under either; the largest 0.182 ε
under the default (W3 at 10⁶, random, κD = 30) and 0.139 ε under the rule (W4's cube, random,
κD ≤ 1, where the rule is the plateau). With §4.1 every tree and κD of CH2.1b's 114 cases is covered,
at all six ε and both densities. W4's cube at 10⁵ is the same seeded uniform cube as W3 at 10⁵: its
errors equal W3's to three digits (only the checksums differ), so this adds W3 at 10⁶ alone.

## 5. The pair evidence

The smallest degree meeting ε/2 per pair in the near scale (C1; C2 the same at every point), and its
rise over κ a → 0:

| ε | plateau | κ a ≤ 0.1 | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 16 | 24 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10⁻³ | 7 | 11 | +0 | +0 | +0 | −1 | −1 | −2 | −10 | −10 | −10 | −10 |
| 10⁻⁴ | 9 | 19 | +0 | +0 | +0 | +0 | +0 | +0 | +0 | −3 | −18 | −18 |
| 10⁻⁵ | 12 | 26 | +0 | +1 | +2 | +2 | +2 | +3 | +3 | +2 | −2 | −25 |
| 10⁻⁶ | 15 | 34 | +1 | +1 | +1 | +1 | +2 | +2 | +2 | +2 | +1 | −1 |
| 10⁻⁷ | 20 | 43 | +0 | +0 | +0 | +1 | +1 | +2 | +2 | +2 | +2 | +2 |
| 10⁻⁸ | 24 | 50 | +0 | +0 | +1 | +2 | +2 | +3 | +4 | +5 | +5 | +5 |

The pair degrees are about twice the plateau at κ a → 0 (S7's per-pair gap: the FMM's errors at the
plateau lie far below ε). The kernel and own scales grow without bound with κ a (both damp faster than
the error). The near scale's rise with κ a is the addition theorem's (terms decay only
once n² ≳ κ r); it reaches +5 at 10⁻⁸ and κ a ≥ 16, while the FMM's level scans at κ a = 16–32 lie 9–18
below the rule. The pair has no domain in it, so it cannot show the norm's effect, which is what the FMM
misses on; and it argues against the term's κ a side, which loosens ε_l as κ a grows where the pairs ask
more. The pair evidence therefore does not enter the rule: in absolute terms its degrees are about twice
the rule's at every κ a, as S7's per-pair norm was against the plateau, and the FMM, ε's own measure,
binds.

## 6. Questions for sign-off

1. Adopt the form ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)) with c = 0.5, c₂ = 0.15 as CH2.3d1's
   rule (opt-in now; CH2.3d2 verifies it on the worst cases, W2 and a refined tree among them, and
   makes it the default on its sign-off)?
2. Let the FMM's level scans bind over the pair evidence (§5): the pairs' degrees, about twice the rule's
   at every κ a, and their rise at κ a = 16–32 (+5 at 10⁻⁸), where the FMM's levels lie 9–18 below the
   rule, do not enter it?
3. Random charges pay 1.09–1.22× (geometric means) at κD ≥ 10 for the constant density's degrees (§4.2): accept, since
   the rule reads k, the domain and ε only (constraint 9) and cannot know the density?
4. Proposal §3.5 says p_l is calibrated "as a function of (k a_l, ε) and the operator, not per kD
   band". On Yukawa the rule also reads κ a₀ (κ times the domain's circumradius, (√3/2) κD),
   since the misses come from the field's norm, which depends on the domain. Amend §3.5 (and §5.5's
   degrees) to say so, within constraint 9 (k, the domain and ε)?

Signed off 2026-12-01 by the user (PR #286): "Q1-4 as recommended". Proposal §3.5 and §5.5 are amended.
