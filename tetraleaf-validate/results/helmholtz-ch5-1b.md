# Helmholtz CH5.1b: the degree term under damping for complex k

Task plan: `docs/helmholtz/tasks/CH5.1b.md`. Branch `tbetcke/h-ch5-1b`. Proposal §3.5 (the degree rule,
"Complex k", Yukawa's term), §3.6, §5.5, §9.1; §10 CH5.1 (split into CH5.1a–c on 2026-12-04).

Runs: `tools/helmholtz/tasks/ch5-1b-runs.sh`, stages `smoke`, `study`, `scans`, `grid`, `factor`, `w1`. Tables:
`tools/helmholtz/tasks/ch5-1b-tables.py`, modes `summary`, `grid`, `misses`, `degrees`, `factor`, `cost`. Raw
outputs: `~/projects/fmm-archive/kathleen/runs/ch5-1b/` (`avx512`, `avx2`: the first grid, the study and
the factor stage; `v2/avx512`, `v2/avx2`: the candidate) and `~/projects/fmm-archive/locust/runs/ch5-1b/`
(`neon`: the study, the scans, the first grid; `v2/neon`: the candidate).

## 0. Summary

- **The default misses.** Complex k takes its degrees at Re(k) a (the library's "provisionally"). That
  keeps the random charges within target but not the constant density. Under the default, the constant
  density misses on every tree and every class of the grid (§3). On W1@16 it misses 67 of 120 runs on
  x86 and 76 on NEON, with worst 20.6 ε in ℓ2 and a 2,830 ε box. W2 misses 14–23 runs (worst 1.95 ε)
  and W2x100 25–39 runs (worst 1.69 ε, box 174 ε). On CH5.1a's W1 grid it misses 47 runs on AVX2 and 63
  on NEON (worst 49.8 ε, box 3,310 ε). Every miss is in ∇φ. At Im kD = 1 the misses are marginal: 3 runs per
  x86 class and 8 on NEON, on W2, W2x100 and NEON's W1 at Re kD ≥ 100, up to 1.23 ε, every box within
  100 ε. From Im kD = 10 they are large.
- **The cause is the degrees of the deep levels (§2).** On CH5.1a's two worst cases, the binding
  level is a fine one at small k a: level 6 (k a 6.8) at 500 + 10i, and level 5 (k a 8.1) at 300 + 30i.
  The miss is the truncation, not an M2L family:
  - with every M2L on RCR, the error is the same;
  - under Rotation at the rule's degrees, the case misses too;
  - with the binding level's degree raised, the case comes within ε.

  The pair scans (§4) confirm it per level. On 41 of 110 (level, ε) points the default is short of the
  least degree within ε, by up to 6, on the levels with k a ≤ 16. The needed tightening is 10–100× in ε
  (§5). It does not grow with Im k, which is why Yukawa's term (c = 0.5) does not cover it.
- **The roadmap's two readings both miss.** "Yukawa's term at κ = Im k" read as the whole rule at
  Yukawa's ε_l (`Tightened`) misses 12–14 runs on W1@16, worst 2.78 ε and 617 ε. "The larger of the
  two" (`Larger`) misses 32–34 runs, worst 7.29 ε (§3).
- **The candidate meets the acceptance on all three classes (§6).** It is
  `ComplexDegrees::Scaled(ComplexTerm { scale: 12, damping: 0.10, cap: 100 })`. Every level's degree is
  p(Re(k) a, ε_l), with

  ε_l = ε · min(1, e^{0.10 Im(k) a} / min(100, max(1, 12 Im(k) a₀))),

  and the waves' quadrature on complex k reads the same ε_l (as Yukawa's does since CH2.1d2b). The
  grid's three trees and CH5.1a's W1 grid (both densities) were run on AVX-512, AVX2 and NEON: 1,980
  runs in all, **0 outside**. The worst is 0.733 ε in ℓ2 (NEON, W1 constant) and a 57.7 ε box. On the
  pair side the candidate is short of no scanned level at ε (§4).
- **The waves needed the term too.** With the term on the degrees alone, NEON kept one miss: W1@16 at
  300 + 10i, 10⁻⁶, 1.72 ε. That level's waves were resolved at ε. With the quadrature at ε_l the miss
  goes (§6.1).
- **Cost (indicative, accuracy launches).** The build plus one evaluation under the candidate, over the
  default, is 1.10–1.15× in geometric mean on NEON (largest 1.58×) over the cases Im kD ≥ 10. On x86 it is 1.14–1.38× (largest
  2.18×), but those launches ran on different nodes and in different jobs, so the x86 ratio is the
  looser one (§7). Real k and Yukawa are unchanged bit for bit (§8).
- **Signed off 2026-12-05 as recommended (§10), now the default:** the candidate as complex k's default; c₂ = 0.10 rather than 0 (the same errors,
  0.98–1.00× the time); the ramp at Im kD ≈ 1 (1.10–1.31×; it removes the default's marginal misses
  there); and two notes for CH5.1c.

## 1. Setup

Accuracy only. Every launch is `helmholtz_boxes` on one rank with every core, with complex charges,
gradients, the library's defaults (`--m2l defaults`, pruning the library's: θ_D = 0.01 on complex k
since CH5.1a) and D1's six ε (10⁻³ to 10⁻⁸). The references are shared per case (`--reference-cache`).
Unless named, the density is the constant one: the record's worst for the degrees (CH4.3c3, CH4.8).

Within target (§9.1, D1's range): the relative ℓ2 of φ and ∇φ at the samples ≤ ε, and the worst box of
the deepest level ≤ 100 ε. Below, ℓ2 / ε is the larger of φ's and ∇φ's, and box / ε the larger of the
two worst boxes.

Trees:
- W1@16: W1's sphere at N = 10⁵ with 16 points per leaf.
- W2 and W2x100: W2's sphere at 10⁵ with the cap at 10× and at 100×.
- W1: CH5.1a's grid at §9.1's N.

Grid: Re kD ∈ {30, 100, 300, 500} × Im kD ∈ {1, 10, 30, 100, 300}. CH5.1a's grid adds Re kD = 10.

Machines (classes of record, constraint 9):
- **AVX-512:** Kathleen `singlenode`, 1 × 40 (Xeon Gold 6248), native.
- **AVX2:** the same nodes with `--p2p avx2`.
- **NEON:** locust, 1 × 72 Grace cores.

Kathleen jobs: 687987–688003 (study, factor and the grid under the four rules) and 688015–688018 (the
candidate), on node-c11a-008, -010 and -017 (687987 on c11b-046 and 687988 on c11a-128); the slow
c11b-004 and -013 were excluded. Launches on locust: `neon.sh`, `neon2.sh`, `neon3.sh` and `neon4.sh`,
archived with the outputs.

The rules (`helmholtz_boxes --complex`, the library's `ComplexDegrees`):

| rule | degree on level l (complex k, Re k > 0, Im k > 0) |
| --- | --- |
| `real` (the default) | p(Re(k) a, ε) |
| `larger` | max(p(Re(k) a, ε), plateau(ε_Y)), with ε_Y Yukawa's term at κ = Im k (c = 0.5, c₂ = 0.10) |
| `tightened` | p(Re(k) a, ε_Y) |
| `scaled:c,c₂,F` | p(Re(k) a, ε_l), ε_l = ε min(1, e^{c₂ Im(k) a} / min(F, max(1, c Im(k) a₀))); the waves at ε_l |

All four equal the default when Im k = 0. On Yukawa (Re k = 0) every rule gives Yukawa's degree.

## 2. Which level binds (stage `study`)

`--study levels,m2l` on CH5.1a's two worst cases, run on AVX-512 and on NEON with the same results to
the printed digits on W1@16. It did not run on AVX2. That class's M2L choices on these trees match
AVX-512's (§3), and the grid runs Auto with the waves on all three classes. Columns:
- **share:** the binding level's part of ∇φ's error;
- **raised:** that level's degree raised until ℓ2 ≤ ε;
- **RCR:** every M2L family on RCR;
- **Rotation:** Rotation on every level at the rule's degrees.

| tree, k, ε | default ℓ2, box / ε | binding level (k a, p) | share | raised: ℓ2 (, box) / ε | each level on RCR | Rotation ℓ2, box / ε |
| --- | --- | --- | ---: | --- | --- | --- |
| W1, 500 + 10i, 10⁻⁶ | 25.1, 2,061 | 6 (6.77, 17) | 0.983 | level 6 at 30: 4.42; every level: 0.0815, 4.04 | unchanged | 29.0, 2,539 |
| W1@16, 500 + 10i, 10⁻⁶ | 2.06, 157 | 6, the leaf level (no V pairs) | – | every V level: 1.01; every level: 1.01, 49.4 | unchanged | 51.5, 2,336 |
| W1@16, 300 + 30i, 10⁻⁷ | 16.2, 2,731 | 5 (8.12, waves at 28) | – | level 5 at 36: 0.273; every level: 0.0032, 3.22 | unchanged | 28.3, 3,879 |
| W1, 300 + 30i, 10⁻⁷ | 13.1, 2,882 | 5 (8.12, waves at 28) | 1.000 | level 5: 0.20, 40.1; every level: 0.0034, 1.37 | unchanged | 18.9, 3,137 (level 5's share 0.991) |

Rotation runs at the rule's degrees without the waves' raise (p 20 on levels 5 and 6 at 300 + 30i), so
it is the truncation alone.

On NEON the W1 trees are one level deeper (the leaf rule reads the class). There, W1 500 + 10i gives
49.5 ε with a 3,259 ε box, and W1 300 + 30i gives 16.2 ε with a 3,137 ε box. The binding levels are the
same fine ones.

Reading: the miss is the degree of the fine, low-frequency levels (k a ≲ 16), not an M2L family. The M2L
choices leave the error unchanged, Rotation at the same degrees misses, and raising the degrees mends
it. On the leaf level of W1@16, which has no V pairs, the degree still enters through P2M and L2P, so
raising the V levels alone leaves 1.01 ε.

The likely mechanism: with the constant density, ∇φ's far, coherent part is damped away, so the field
is smaller and a fixed truncation error is a larger relative one. The degree rule was fitted on real k,
where that part is present. This is a model, not a proof. It explains why the needed tightening does not
grow with Im k (§5), unlike Yukawa's term, which compensates a different effect (CH2.3f1: the truncated
(S|R) M2L under damping).

## 3. The grid under the default and the roadmap's two readings (stage `grid`)

Constant density, D1's six ε, 20 cases per tree, 120 runs per tree and rule
(`ch5-1b-tables.py summary`):

| class | tree | rule | runs outside | worst ℓ2 / ε | worst box / ε |
| --- | --- | --- | ---: | ---: | ---: |
| AVX-512 | W1@16 | real | 67 | **16.4** | **2,830** |
| AVX-512 | W1@16 | larger | 32 | **6.50** | **616** |
| AVX-512 | W1@16 | tightened | 12 | **2.78** | **617** |
| AVX-512 | W2 | real | 14 | **1.87** | 87.2 |
| AVX-512 | W2 | larger | 1 | **1.04** | 46.8 |
| AVX-512 | W2 | tightened | 1 | **1.04** | 46.8 |
| AVX-512 | W2x100 | real | 25 | **1.50** | **174** |
| AVX-512 | W2x100 | larger | 3 | **1.12** | 56.0 |
| AVX-512 | W2x100 | tightened | 2 | **1.12** | 56.0 |
| AVX2 | (every tree and rule) | | as AVX-512 | as AVX-512 | as AVX-512 |
| NEON | W1@16 | real | 76 | **20.6** | **2,830** |
| NEON | W1@16 | larger | 34 | **7.29** | **616** |
| NEON | W1@16 | tightened | 14 | **2.78** | **617** |
| NEON | W2 | real | 23 | **1.95** | **156** |
| NEON | W2 | larger | 2 | **1.08** | 57.2 |
| NEON | W2 | tightened | 2 | **1.08** | 57.2 |
| NEON | W2x100 | real | 39 | **1.69** | 91.1 |
| NEON | W2x100 | larger | 6 | **1.23** | 55.9 |
| NEON | W2x100 | tightened | 5 | **1.23** | 55.9 |

On x86, AVX2 gives AVX-512's errors to the printed digits on every grid launch: the M2L choices agree
on these trees, and the P2P differs only in rounding (§6).

At Im kD = 1 the default misses marginally, in ∇φ's ℓ2 only (every box ≤ 56 ε):
- x86, 3 runs per class: W2 100 + 1i at 10⁻⁶ (1.04 ε), W2x100 100 + 1i at 10⁻⁶ (1.10 ε) and 300 + 1i at
  10⁻⁵ (1.12 ε);
- NEON, 8 runs: W2 100 + 1i and 300 + 1i (up to 1.08 ε), W2x100 at Re kD 100–500 (up to 1.23 ε), and
  W1 100 + 1i at 10⁻⁶ (1.05 ε, §6; CH5.1a's AVX-512 W1 had none).

`Larger` and `Tightened` miss the same runs there, since Yukawa's term barely moves the degrees at
Im kD = 1. The candidate has no miss at Im kD = 1 (§6).

So the default misses, and neither reading of the roadmap's alternatives mends it. `Tightened` raises
the deep levels by 1–3 (Yukawa's ε_l at c = 0.5 is about ε/4 at Im kD = 10), where the study and the
scans need up to 6.

## 4. Pair evidence: the per-level scans (stage `scans`)

`helmholtz_calibrate --scan levels`: Rotation, pruning off, the constant density, each level scanned
with the others at S7 at 10⁻⁸ (CH2.3d1's form). It ran on W1@16 at 500 + 10i, 300 + 30i, 100 + 10i and
100 + 100i, D1's six ε, levels 2–6: 110 (level, ε) points.

The plan named AVX-512 for this stage; it ran on NEON (locust, 72 threads). The degrees and Rotation
read no class, so the needed degrees are the class's errors only in rounding.

Table: `ch5-1b-tables.py scans scaled_12_0.1_100 <neon> <v2/neon>`. Each point gives the least degree
within ε. Below, that degree is set against each rule's degree on the
same level, from the grid launch of the same case and class. Shortfall = needed − rule's; worst over
the six ε; positive means the rule is short:

| Re kD | Im kD | level | k a | default | candidate |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 500 | 10 | 2 | 108 | −2 | −7 |
| 500 | 10 | 3 | 54.1 | 0 | −4 |
| 500 | 10 | 4 | 27.1 | **+1** | −2 |
| 500 | 10 | 5 | 13.5 | **+2** | −2 |
| 500 | 10 | 6 | 6.77 | **+6** | 0 |
| 300 | 30 | 2 | 65.0 | −10 | −14 |
| 300 | 30 | 3 | 32.5 | −3 | −6 |
| 300 | 30 | 4 | 16.2 | **+1** | −2 |
| 300 | 30 | 5 | 8.12 | **+2** | −2 |
| 300 | 30 | 6 | 4.06 | **+6** | 0 |
| 100 | 10 | 2 | 21.7 | −2 | −5 |
| 100 | 10 | 3 | 10.8 | 0 | −4 |
| 100 | 10 | 4 | 5.41 | **+3** | −1 |
| 100 | 10 | 5 | 2.71 | **+3** | −3 |
| 100 | 10 | 6 | 1.35 | **+5** | −3 |
| 100 | 100 | 3 | 10.8 | −7 | −8 |
| 100 | 100 | 4 | 5.41 | **+2** | −4 |
| 100 | 100 | 5 | 2.71 | **+3** | −2 |
| 100 | 100 | 6 | 1.35 | **+5** | −2 |

- **Default:** short of the needed degree at ε on 41 of the 110 points, and at ε/2 on 51.
- **Candidate:** short at ε on none, and at ε/2 on one (500 + 10i, level 6, 10⁻⁴: 17 against 18).

The candidate's tightest levels are the leaf levels at 10⁻³ and 10⁻⁴, where D8's raise does not act. At
10⁻⁵ and below, the waves' raise (max(p, 28), 32 below 10⁻⁶) sits above the rule on those levels.
The default's shortfall is on the levels with k a ≤ 27, as in the study (§2).

## 5. The tightening a miss needs (stage `factor`)

This stage asks how much tighter than ε each level's degree must be. Each case runs with every level's
degree at p(Re(k) a, ε/f) for f ∈ {1, 10, 100, 1000}. It uses `--complex tightened --yukawa c,0` with
c = f/(Im kD · √3/2), so that c Im(k) a₀ = f and c₂ = 0 (no loosening). These runs change the degrees
only: they predate the waves' term. AVX-512; W1 and W1@16 at Re kD ∈ {100, 300, 500}. The least f
within target over the six ε (`ch5-1b-tables.py factor`):

| tree | Im kD = 1 | 3 | 10 | 30 | 100 | 300 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 (Re kD 100, 300, 500) | – | – | 100 | 100 | 10–100 | 10–100 |
| W1@16 (Re kD 100, 300, 500) | 1 | 10 | 100 | 100 (500: 1000) | 10–100 | 10–100 |
| W1@16 (Re kD 30) | 1 | 10 | 10 | 10 | 10 | 10 |

On W1@16 the need rises from none at Im kD = 1 to about 100 from Im kD ≈ 10, and does not grow beyond. Yukawa's
term instead tightens by c κ a₀ without a cap: about 4× at Im kD = 10 and 130× at 300. That fixes the
candidate's shape:
- c = 12, so that 12 · Im kD · √3/2 ≈ 10 at Im kD = 1 and reaches the cap near Im kD = 10;
- the cap F = 100;
- the loosening e^{c₂ Im(k) a} kept from Yukawa's term, for the coarse levels where damping does the
  work.

The table reads the stage's defaults plus extra launches by overrides: W1@16 at Re kD = 30 and at
Im kD = 3 (`FACTOR_RE`, `FACTOR_IM`), with f = 1 at Im kD = 3 (`FACTORS`). Elsewhere W1@16's f = 1 is
the grid's `real` launch, and W1's f = 1 is not in the stage ("–"). The W1@16 grid does not miss at
Im kD = 1, so f = 1 suffices there; W2's marginal misses at Im kD = 1 (§3) need a little.

One case needed f = 1000 with the degrees alone: W1@16 at 500 + 30i, 10⁻⁷, box 103 ε at f = 100. With
the waves at ε_l it is within target (§6).

f = 1000 is sometimes worse than f = 100: W1 at 500 + 10i, 10⁻⁶, gives ∇φ at 0.696 ε with f = 100 and
2.04 ε with f = 1000. Something other than the degrees binds at the finest tolerances, presumably the
waves' quadrature at ε (§6.1) or the diagonal form's damped bound (CH5.1c). Question 4.

## 6. The candidate on the three classes

`RULES=scaled:12,0.1,100` (grid) and `W1_RULES=…` (CH5.1a's W1 grid, both densities), with the waves
at ε_l. Kathleen jobs 688015–688018; locust `neon3.sh`. `ch5-1b-tables.py summary` over `v2/*`:

| class | tree | density | runs | runs outside | worst ℓ2 / ε | worst box / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | constant | 150 | 0 | 0.319 | 28.8 |
| AVX-512 | W1 | random | 150 | 0 | 0.00839 | 1.47 |
| AVX-512 | W1@16 | constant | 120 | 0 | 0.171 | 55.0 |
| AVX-512 | W2 | constant | 120 | 0 | 0.0967 | 6.96 |
| AVX-512 | W2x100 | constant | 120 | 0 | 0.112 | 5.66 |
| AVX2 | W1 | constant | 150 | 0 | 0.319 | 28.8 |
| AVX2 | W1 | random | 150 | 0 | 0.00839 | 1.47 |
| AVX2 | W1@16 | constant | 120 | 0 | 0.171 | 55.0 |
| AVX2 | W2 | constant | 120 | 0 | 0.0967 | 6.96 |
| AVX2 | W2x100 | constant | 120 | 0 | 0.112 | 5.66 |
| NEON | W1 | constant | 150 | 0 | 0.733 | 57.7 |
| NEON | W1 | random | 150 | 0 | 0.0242 | 1.48 |
| NEON | W1@16 | constant | 120 | 0 | 0.206 | 55.0 |
| NEON | W2 | constant | 120 | 0 | 0.108 | 6.96 |
| NEON | W2x100 | constant | 120 | 0 | 0.123 | 5.58 |

The default on CH5.1a's W1 grid, which CH5.1a ran on AVX-512 only, was run here on AVX2 and on NEON
(the plan's wider scope):

| class | density | runs | runs outside | worst ℓ2 / ε | worst box / ε |
| --- | --- | ---: | ---: | ---: | ---: |
| AVX2 | constant | 150 | 47 | **25.1** | **2,880** |
| AVX2 | random | 150 | 0 | 0.310 | 12.0 |
| NEON | constant | 150 | 63 | **49.8** | **3,310** |
| NEON | random | 150 | 0 | 0.343 | 15.3 |

AVX2 repeats CH5.1a's AVX-512 result (47 misses, 25.1 ε, 2,880 ε). On the candidate, AVX2 and AVX-512
agree to the printed digits in 98 of 110 launch pairs. The 12 that differ are W1 cases at small k with
few V pairs, where the P2P's rounding moves the third digit (e.g. 2.32e-15 against 2.33e-15).

### 6.1 Why the waves read ε_l

The candidate on the degrees alone (`neon2.sh`; `scaled:12,0.1,100` and `scaled:12,0,100` before the
waves' term) left one miss of 120 on NEON's W1@16: 300 + 10i at 10⁻⁶, 1.72 ε. On x86, the first grid's `scaled` launches (partly on
a binary with the term on the degrees alone; the plan's "Deviations") had one: AVX2 W1@16 at 500 + 30i, 10⁻⁷, a 103 ε box,
the case of §5 that needed f = 1000 with the degrees alone. Its binding level was a
wave level whose quadrature was resolved at ε while the level's degree was set at ε_l. That follows
CH2.1d2b's precedent for Yukawa: the waves' tolerance on complex k now takes the term's ε_l, clamped
at min(ε, 10⁻⁸) as Yukawa's is (`wave_tolerance`; the operator's `with_plane_wave_complex_term`, which
the FMM sets from `DegreeRule::complex`). With that change the case is within target (W1@16 worst 0.206 ε
on NEON), and so are the x86 classes.

## 7. Cost (indicative)

`ch5-1b-tables.py cost real scaled_12_0.1_100`: the build plus one evaluation under the candidate over
the default, per (case, ε) present under both, as geometric mean (largest). These are accuracy launches
on one rank, never timed for a decision.
- **NEON:** the default and the candidate ran on locust in different launches.
- **x86:** the default ran in jobs 687991–687998 and the candidate in 688015–688018, on c11a-008, -010
  and -017. The ratio carries Kathleen's run-order drift (1.09–1.20×, CH4.3b2c) and the node.

| class | tree | density | Im kD = 1 | Im kD ≥ 3 |
| --- | --- | --- | ---: | ---: |
| NEON | W1 | constant | 1.10 (1.50) | 1.12 (1.58) |
| NEON | W1 | random | 1.11 (1.50) | 1.12 (1.55) |
| NEON | W1@16 | constant | 1.12 (1.32) | 1.15 (1.35) |
| NEON | W2 | constant | 1.11 (1.32) | 1.15 (1.39) |
| NEON | W2x100 | constant | 1.10 (1.30) | 1.13 (1.31) |
| AVX2 | W1 | constant | 1.19 (1.59) | 1.19 (2.00) |
| AVX2 | W1 | random | 1.22 (1.67) | 1.18 (2.00) |
| AVX2 | W1@16 | constant | 1.17 (1.98) | 1.23 (2.06) |
| AVX2 | W2 | constant | 1.14 (1.67) | 1.20 (1.67) |
| AVX2 | W2x100 | constant | 1.21 (2.02) | 1.22 (2.08) |
| AVX-512 | W1@16 | constant | 1.20 (2.14) | 1.30 (2.16) |
| AVX-512 | W2 | constant | 1.14 (1.62) | 1.23 (1.69) |
| AVX-512 | W2x100 | constant | 1.31 (2.18) | 1.38 (2.14) |

AVX-512's W1 default is CH5.1a's, from another job, so it is not compared here.

c₂ = 0.10 against c₂ = 0, on NEON (both on the degrees alone, `neon2.sh`): the same misses and worst
errors on all three trees, at 0.98–1.00× the time in geometric mean.

At Im kD = 1 the candidate tightens by about 10× (12 · √3/2). That removes the default's marginal misses
there (§3: up to 1.23 ε), at the 1.10–1.31× of the first column (question 3).

## 8. What does not change

- **Real k:** Im k = 0 gives ε_l = ε, and the waves' complex branch needs Im k > 0, so real k is
  unchanged bit for bit (`complex_degrees_by_rule`; every MPI executable passes unchanged).
- **Yukawa:** Re k = 0 takes Yukawa's own term, both for the degrees and for the waves.
- **Laplace:** no Laplace path is touched (constraint 1).
- **The library's default:** `RealPart` until the sign-off; since it (2026-12-05, below §10) `Scaled(CH5_1B_COMPLEX)`.

## 9. The calibrations a changed default re-opens

If the candidate becomes the default, complex k's degrees rise by 1–7 on the fine levels and by 0–6 on
the coarse ones (`ch5-1b-tables.py degrees`), and its waves tighten. What was fitted under the old degrees:
- **D8's waves (the resolving degree, max(p, 28) and 32 below 10⁻⁶; the raise rule):** these read p_l
  and ε. They are unchanged in form. On complex k they now see the raised p_l and ε_l. The errors under
  the resulting choices are §6's, within target on every class, so the rule still binds as written.
- **The diagonal form's time rule and the waves' cost model (Auto):** these choose by modelled cost at
  the level's degree. They are not refitted; they take the new p_l as input. Their errors are §6's;
  their times are not decided here.
- **CH4.3a's damped bound cases (500 + 50i, 100 + 100i; the margin s):** the grid's 500 + 30i/100i and
  100 + 100i are within target under the candidate on all three classes. The bound's damping factor is
  CH5.1c's to refit, under whatever default this sign-off gives.
- **The near rules' constants (c_leaf, the W/X and V rules):** fitted on real k with cost models. They
  are not accuracy rules, and complex k's higher degrees shift their balance only through cost. No refit
  is needed for the acceptance; CH5.1c or a later cost task may look again.
- **CH5.1c (to come):** runs under the signed-off rule, with the two notes of question 4.

## 10. Questions for sign-off

1. **Adopt the candidate as complex k's default?** Recommended: yes,
   `ComplexDegrees::Scaled(ComplexTerm { scale: 12, damping: 0.10, cap: 100 })`, with the waves reading
   the term's ε_l. It gives 0 misses in 1,980 runs on three classes, and no scanned level is short. If
   signed off, a later commit of this PR will:
   - set `DegreeRule::CALIBRATED`'s `complex`;
   - amend proposal §3.5 and §5.5 ("Complex k") and Appendix A;
   - update `tests/helmholtz/degree.rs` and the doctest.

   Alternatives: `Tightened` (12–14 misses on W1@16), `Larger` (32–34 misses), or keep the default
   (67–76).
2. **c₂ = 0.10 or 0?** Recommended: 0.10, Yukawa's, for the same errors at 0.98–1.00× the time.
3. **The ramp at small Im kD.** The term already tightens by about 10× at Im kD = 1, at 1.10–1.31×.
   Recommended: keep it. The default misses marginally there (3 runs per x86 class, 8 on NEON, up to
   1.23 ε), Im kD = 3 already needs 10× (§5), and the rule stays one monotone expression.
4. **Two notes for CH5.1c**, as an "Also" on its line:
   - f = 1000 is sometimes worse than f = 100 (§5), so another error source binds at the finest
     tolerances;
   - the diagonal form's damped bound is to be refitted under the signed-off degrees.

**Signed off 2026-12-05** (PR #304; the user's answer "Sign off Q1–4, then merge (Recommended)"):
questions 1–4 as recommended. `CH5_1B_COMPLEX` (c = 12, c₂ = 0.10, F = 100) is complex k's term in the
default rule (`DegreeRule::CALIBRATED`; the rule before kept as `DegreeRule::CH2_3D2`), and the builder's
default waves read its ε_l; proposal §3.5 ("Calibrated") and §5.6 (complex k's section; §5.5 is Yukawa's)
amended, with Appendix A. Question 4 is on CH5.1c's roadmap line.
