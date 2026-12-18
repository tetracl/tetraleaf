# Workload census: spike report (Helmholtz CH0.8a first pass, CH0.8b final pass; S8)

**The final pass (CH0.8b, 2026-12-12) is Part 2 at the end of this file. Its numbers replace the first
pass's §5 and §6 below and, once signed off, proposal §7's.** Part 1 is the first pass as written.

# Part 1. The first pass (Helmholtz CH0.8a)

Helmholtz task CH0.8a ([docs/helmholtz/tasks/CH0.8a.md](../../docs/helmholtz/tasks/CH0.8a.md)).
The question is proposal §10 CH0.8 (first pass: the formula p and the bound of §3.6 with
C_T = 2 and θ = 1), with §3.5–§3.7, §5.2–§5.4, §6.6, §6.7, §7, §9.1 and decisions D11 and
D12. Written on 2026-10-28 from branch `tbetcke/h-ch0-8a` (main at b345e26 plus this spike), on
the M3 Max (16 cores, 64 GB), release build, one rank, one thread. No FMM is run.

## Summary

1. **The census reproduces §7 and §6.6 from real trees** (§2). W1 at kD = 500 by
   `nd-octree` and `nd-fmm-plan` gives 56, 272, 1,160, 4,760, 18,828 and 73,022 occupied
   boxes on levels 2–7 (§7, from a sampled sphere: 56, 272, 1,160, 4,760, 18,748, 74,337),
   the same regimes and V pairs on RCR (0, 6, 23, 37 %), and M2L counts within 4 %.
   At kD = 1000: H on levels 2–6 with 200·10⁹ against 196, levels 7–8 488·10⁹ against 477,
   peak signature scratch 5.35 GiB against 5.0, and multipoles 4.08 GiB against 4.0. The
   replicated top is 93 and 268 MiB per rank for W1 and 237 MiB for the full cube at
   kD = 500, §6.6's numbers exactly. The first-pass model stands. CH0.8b replaces p and the
   constants, not the counting.
2. **D11's rule as written is degenerate; c_leaf = 1 is proposed by a revised rule** (§3).
   The P2P and leaf costs always fall as c_leaf shrinks, so the rule ("the largest c_leaf
   within 10 % of the best P2P and leaf cost") picks the smallest candidate, 0.25 (0.5 on
   one row). That multiplies the total modelled work 3–15× at kD ≥ 20 (90× on W1 at
   kD = 10), because the far field moves down a level per halving. The leaf rule exists to keep leaves low frequency. The
   revised rule is therefore the largest c_leaf with no high-frequency leaf on any workload
   at ε = 10⁻⁶ and 10⁻⁸, which gives **c_leaf = 1**. Its total modelled cost is within 2 %
   of the best (no limit) on every resolved workload to kD = 200, 22–25 % above it on W1 at
   kD = 500 and 1000, where 1.24 λ leaves become 0.62 λ, and 10.4× above it on the
   under-resolved W3 at kD = 500.
3. **No leaf is high frequency at c_leaf = 1 for ε ≤ 10⁻⁶** (§4), over all 43 trees of the
   sweep. Without a limit, 9 trees have H leaf levels at 10⁻⁶ and one at 10⁻⁸ (W3 at
   kD = 500, 2.5 λ leaves); with c_leaf = 1.5 one tree does at 10⁻⁶. **At ε = 10⁻⁴ the
   first-pass rule calls levels H down to 0.5–1 λ boxes.** The far classes (|t|² up to 27
   w²) pass the bound there, and the hybrid counts fewer operations than RCR, so 14 trees
   at c_leaf = 1 have an H leaf level. Only c_leaf = 0.25 avoids that, at 3–15× the work.
   Since the leaf operators do not depend on the regime (§3.6), this is a question for S6's
   constants and for D1's loosest tolerance, not a correctness issue (question 3).
4. **The under-resolved volume is the memory case of R17** (§5). W3 with 10⁶ points at
   kD = 500 (2.0 points per λ³) at c_leaf = 1 is refined to 0.62 λ leaves holding 1.3
   points each. It carries 10.2 GiB of multipoles, and level 6 (1.24 λ, 256,367 boxes) is H
   with **42 GiB of signature scratch** at 10⁻⁶ (56 GiB at 10⁻⁴). By §3.6's rule that level
   runs RCR under any realistic node budget; the census applies the operation count only.
   W1 needs at most 5.35 GiB (kD = 1000, 10⁻⁶).
5. **Most of the far field is low-frequency work** (§5): 122 of 160·10⁹ M2L at kD = 500
   and 488 of 688·10⁹ at kD = 1000 on W1 (10⁻⁶). At 10⁻⁸ the share is 88 % and 84 %,
   because tighter tolerances push the H levels up. This confirms §7 and D6 (H6 before
   H4).
6. **Batch sizes for S5 and S9** (§6): at 10⁻⁶ on W1 to kD = 1000 the H levels convert 56 to
   19,132 boxes per level call (256,359 on the under-resolved W3), with p from 25 to 261.
   Over every ε, host N_φ ranges from 72 to 1,120 and power-of-two N_φ from 128 to 2,048; the
   transforms of one level call are 2P − 1 rings per box, up to 1.3 million (W1, kD = 1000,
   level 6) and 13 million (W3 under-resolved, level 6).
7. **The workloads (D12)** (§7): W1–W4 as §9.1 states them are buildable on one node. W1
   at kD = 1000 (8.0 million points) builds and counts in 13 s at c_leaf = 1, and the whole
   sweep of 378 trees took 22 minutes and 40 GB at most. W2's high-frequency levels equal
   W1's; it adds W and X lists on the low-frequency levels (1.7·10⁹ M2P and P2L at
   kD = 500). The proposal is to keep the set, with W3 at 10⁶ and kD = 500 named as the
   case for the node-budget fallback.

## 1. Method

### 1.1 The workloads (proposal §9.1)

All in the root cube [0, 1]³, so the wavenumber k is kD with D the root's side
(`src/workloads.rs`):

| ID | Points | kD |
| --- | --- | --- |
| W1 | Fibonacci lattice on the sphere of diameter D (less 2·10⁻⁹), N = ⌈100 (kD)²/(4π)⌉ ≈ 7.96 (kD)², ten per wavelength | 10, 20, 50, 100, 200, 500, 1000 |
| W2 | W1 outside the polar cap of half-angle 30° about +z, and inside it the cap points of the lattice of 10 N: ten times the density, 1.60 N in all | 10, 20, 50, 100, 200, 500 |
| W3 | uniform random (SplitMix64, fixed seed), 1000 per λ³ (N = ⌈1000 (kD/2π)³⌉: 4,030 at kD = 10 to 4.03 million at 100); 10⁶ at kD = 200 and 500 (under-resolved: 2.0 per λ³ at 500) | 10, 20, 50, 100; 200, 500 |
| W4 | the four distributions of the Laplace gates (`nd_fmm_validate::fmm_accuracy::Distribution`: cube, sphere, Plummer, clusters), the same generators and parameters (this spike's seed, not the gates'), mapped from [−1, 1]³ to the root cube; N = 10⁵ and 10⁶ | 1, 10, 100 |

### 1.2 The trees: the prototype maximum leaf width (proposal §3.7)

nd-octree has no maximum leaf width (CH3.0 adds one behind its Laplace check). The spike
refines in Morton keys by nd-octree's own rule, a box with more than n distinct level-16
keys is refined (`create_local_tree`), plus the width rule, a box that holds a point and is
wider than c_leaf λ is refined; nothing below level 16. The leaves of that complete tree go
to `Octree::new` as one level-16 key each with `max_fine_keys = 1`: every refined box then
holds at least eight keys and every leaf one, so nd-octree rebuilds the same tree and 2:1
balances it exactly as it balances the Laplace trees (ghost children on, as `Fmm` builds
them). Test 1 shows the construction equal, leaf for leaf, to `Octree::new` on the points
when there is no width limit, on W1, W2, W3 and the four W4 distributions; test 2 that
with the limit every occupied leaf is at most c_leaf λ wide, no leaf above level 16 holds
more than n keys, and the tree refines the tree without the limit.

n = 128, Laplace's host default from p = 12 (`default_max_points_per_leaf`); n = 64 as a
sensitivity row in the c_leaf study. c_leaf = 0.25, 0.5, 0.75, 1, 1.5, 2 and none. The
width rule sends every occupied leaf to the shallowest level whose width is at most
c_leaf λ, so c_leaf acts in octaves: at kD = 500 (λ = 0.0126) the values 0.25, 0.5, 0.75, 1,
1.5 and 2 give leaf levels 9, 8, 7, 7, 6 and 6 at the shallowest (0.16, 0.31, 0.62, 0.62,
1.24 and 1.24 λ).

### 1.3 The counts (`src/census.rs`)

`Plan::new` of the tree gives the lists; the census counts per level: the boxes the plan
holds and those with a point (occupied); the leaves and the occupied leaves, their points;
the U entries between occupied leaves and the P2P point pairs (n_t Σ n_s over the near list,
the leaf itself included); the V pairs between occupied boxes per distance class
|t|²/w² (15 classes) and per reflection class (34, under x → −x, y → −y, z → −z and
x ↔ y, proposal §5.4); for each occupied box the mask of distance classes it is a V source
(and target) of; the W and X entries between occupied boxes with their point counts. The
plan holds empty boxes in its rows (about half the boxes of a surface workload are empty);
the counts here are those of an FMM that skips them, beside the plan's own entry counts.
Test 3 recomputes every count (boxes, leaves, the entries of every list with and without
empty boxes, the V pairs per distance and per reflection class, the masks, the points of
P2P, W and X) by brute force from the list definitions of
`nd_fmm_plan::interaction_manager` (closed-cube adjacency over every pair of boxes, no use
of the plan) on four small adaptive trees with W and X lists.

### 1.4 The model (`src/model.rs`)

- **p_l** by the formula of §3.5 at k a_l, a_l the circumradius √3 w_l/2 (test 5
  reproduces §3.5's tables). No S7 calibration (CH0.8b).
- **The bound** E(l, c) = C_T k|t_c| u max_{j ≤ 2P−2} (2j + 1)|h_j(k|t_c|)|, C_T = 2,
  θ = 1, u = 2⁻⁵³, |h_j| by the upward recurrence (test 6: within 3.5·10⁻¹⁵ of spike S3's
  arbitrary-precision reference on its 36 real-argument sets). Test 7 reproduces §3.6's
  classes on RCR at kD = 500 (ε = 10⁻⁶ and 10⁻⁸) and its widths from which the nearest
  class passes: E is not monotone in w (p moves in integers), so the first width that passes
  and the width from which every wider box passes bracket §3.6's two-digit values: 1.54 and
  1.90 λ around 1.8 λ at 10⁻⁴, 15.9 and 17.7 λ around 17 λ at 10⁻⁶, 42.3 and 44.0 λ around
  42 λ at 10⁻⁸.
- **The regime** of a level ≥ 2: H if some distance class present passes E ≤ θ ε and the
  hybrid M2L (conversions, diagonal pairs, RCR for the rest) counts fewer operations than
  RCR on every pair; else L (Rotation on every pair). Every passing class present runs
  diagonal: §3.6's per-class test ("faster than RCR for that class") is not applied
  separately, since a diagonal pair, (2P − 1) N_φ ≈ 8P², costs less than an RCR pair, 2P³,
  for every P here once the conversions are paid. Constraint 9 holds: the passing classes
  depend on k, w_l, p_l and ε only, the regime also on the global tree's counts (which
  classes occur, how many pairs and boxes), never on charges or a rank's share. Levels 0
  and 1 carry no V list.
- **Grids**: N_φ on the host the smallest multiple of 4 at least 4P − 3 with no prime factor
  above 7 (§6.7: 588 at p = 144, 1080 at 261, 216 at 50), and as a power of two.
- **Operations**, complex multiply-adds with §7's conventions: an RCR translation 2P³ (from
  p₁ to p₂: P₁³ + P₂³), so M2M and L2L count one translation per occupied box on levels
  ≥ 3; a diagonal pair (2P − 1) N_φ; a conversion S → F or F → R 2P³ + (2P − 1)² N_φ; P2M,
  L2P, M2P and P2L (p + 1)² per point and expansion; P2P in point pairs. Test 8 reproduces
  §7's level 2 of W1 at kD = 500 from §7's own box count (6.5 against 6.6·10⁹; §7 rounds
  the φ step to 16P³).
- **Memory**, f64: multipoles and locals (p + 1)² complex per occupied box (real multipoles
  half); signature scratch (2P − 1) N_φ complex per converted box, sources and targets; the
  transfer functions of the passing reflection classes present; the (S|R) tables of the RCR
  distances present, Σ_{m ≤ p} (p + 1 − m)² complex each; the rotation block sets, one for
  M2M and L2L and 47 more where RCR M2L runs, (p + 1)(2p + 1)(2p + 3)/3 reals each (test 8:
  0.09 MiB at p = 20, 31 MiB at 144, 183 MiB at 261, about 3 MiB per (S|R) table at p = 82).
  The replicated top per rank: the multipoles of levels 2 to the deepest level whose occupied
  boxes from level 2 down stay within Phase 5S's cap of 4,096 boxes, and proposal §6.6's
  levels 2–4; per node at 40 ranks (Kathleen) and 72 (locust).

## 2. Agreement with §7 and §6.6

W1 at kD = 500, ε = 10⁻⁶, c_leaf = 1 (leaves on level 7, as §7 assumed), against §7's table
(from `results/w1-levels.md`):

| Level | Box | p | Occupied (§7) | Mean V (§7) | Regime | V on RCR (§7) | Signatures GiB (§7) | M2L 10⁹ (§7) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 19.9 λ | 144 | 56 (56) | 44.7 (44.7) | H | 0 % (0 %) | 0.28 (0.28) | 6.61 (6.6) |
| 3 | 9.9 λ | 82 | 272 (272) | 44.9 (44.9) | H | 6 % (6 %) | 0.45 (0.44) | 7.01 (7.0) |
| 4 | 5.0 λ | 50 | 1,160 (1,160) | 46.6 (46.6) | H | 23 % (23 %) | 0.75 (0.70) | 9.87 (9.6) |
| 5 | 2.5 λ | 33 | 4,760 (4,760) | 47.9 (47.9) | H | 37 % (37 %) | 1.33 (1.26) | 14.72 (14.7) |
| 6 | 1.2 λ | 25 | 18,828 (18,748) | 46.8 (46.7) | L | all | – | 30.96 (30.8) |
| 7 | 0.6 λ | 23 | 73,022 (74,337) | 45.2 (46.2) | L | all | – | 91.25 (95.0) |

The signature scratch is larger here by the host grid's padding (N_φ = 588, 336, 216, 140
against 4P − 3 = 577, 329, 201, 133). The plan holds 1.1 to 4× more boxes than are
occupied on the levels of W1 (empty boxes inside the sphere and the 2:1 balance).
The counts skip them.

## 3. c_leaf (D11)

`results/c-leaf.md` lists every W1 and W3 tree at n = 128 and 64 with its leaf levels,
occupied leaves, P2P pairs, leaf cost, far field and total (ε = 10⁻⁶, w = 4). The rows
that decide, n = 128:

| Workload | kD | c_leaf | leaf levels | occupied leaves | P2P pairs | leaf cost rel. best | total rel. best |
| --- | --- | --- | --- | --- | --- | --- | --- |
| W1 | 100 | 1 | 4–5 | 1,300 | 7.8·10⁷ | 5.28 | 1.02 |
| W1 | 100 | none | 3–5 | 1,298 | 7.9·10⁷ | 5.59 | 1.00 |
| W1 | 500 | 0.25 | 9 | 949,119 | 5.0·10⁷ | 1.00 | 9.51 |
| W1 | 500 | 1 | 7 | 73,022 | 8.0·10⁸ | 2.39 | 1.25 |
| W1 | 500 | none | 6–7 | 58,685 | 1.1·10⁹ | 9.45 | 1.00 |
| W1 | 1000 | 1 | 8 | 291,855 | 3.2·10⁹ | 2.39 | 1.22 |
| W1 | 1000 | none | 7–8 | 236,282 | 4.5·10⁹ | 9.43 | 1.00 |
| W3 (10⁶) | 500 | 1 | 7 | 795,927 | 1.4·10⁷ | 1.14 | 10.42 |
| W3 (10⁶) | 500 | none | 5 | 32,768 | 7.7·10⁸ | 5.09 | 1.00 |
| W3 (4.0·10⁶) | 100 | any ≥ 0.5 | 5–6 | 103,027 | 7.4·10⁹ | 14.55 | 1.00 |

- **The rule as written.** The leaf cost (w · P2P pairs + P2M + L2P + M2P + P2L) never
  grows as c_leaf shrinks, on any W1 or W3 row, pair weight (2, 4, 8) or leaf size (64,
  128). At n = 128 the largest c_leaf within 10 % of the best is 0.25 on every row but the
  under-resolved W3 at kD = 500 (0.5), so the rule gives 0.25. At n = 64 the resolved W3 at
  kD = 50 and 100 give 2, because the width rule does not bind there. The proposal expected
  0.5 to 1, presumably from a minimum in the leaf cost that does not exist with the formula
  p: P2P falls with the leaf, and P2M and L2P do not grow, because p at a leaf is the
  formula's floor (22–24 at 10⁻⁶) for every c_leaf ≤ 1. What the rule leaves out is the far
  field: each halving of c_leaf adds a level of boxes with M2L at that floor, and the total
  is 3–15× the best at 0.25 for kD ≥ 20 (90× on W1 at kD = 10, where c_leaf ≥ 1 leaves
  two levels and no far field at all).
- **The revised rule.** The leaf rule's purpose (§3.7) is that no leaf is high frequency, and
  the total cost is best for the largest c_leaf. Hence the largest c_leaf with no H leaf
  level on any workload at 10⁻⁶ and 10⁻⁸ (§4): **c_leaf = 1**. Since the width rule acts in
  octaves, 0.75 to 1 give the same trees here; 1 is the round value. The P2P phase k r stays
  below about 22 radians (§5.7's 22 c_leaf).
- **Its cost.** Within 2 % of the best total on every resolved workload to kD = 200 (W1,
  W3 resolved: c_leaf = 1 changes nothing or one level); 22–25 % above it on W1 at
  kD = 500 and 1000 (11 % at n = 64), because 1.24 λ leaves are halved; 10.4× on the
  under-resolved W3 at kD = 500, the price §3.7 accepts for "more, sparser leaves instead of
  high-frequency ones", which S8 was to measure.
- **Sensitivity.** n = 64 (not run for W1 at kD = 1000 and the under-resolved W3 at
  kD = 500, the two most expensive sets) changes no conclusion. The ranks of c_leaf are the same at
  w = 2, 4 and 8.

## 4. High-frequency leaves

`results/leaves.md` gives, for every tree, the widest occupied leaf and the leaf levels that
are H at each ε. Trees with an H leaf level, out of 43 per c_leaf (n = 128, every
workload):

| c_leaf | 10⁻⁴ | 10⁻⁶ | 10⁻⁸ |
| --- | --- | --- | --- |
| 0.25 | 0 | 0 | 0 |
| 0.5 | 1 | 0 | 0 |
| 0.75 | 2 | 0 | 0 |
| 1 | 14 | 0 | 0 |
| 1.5 | 17 | 1 | 0 |
| 2 | 17 | 9 | 0 |
| none | 17 | 9 | 1 |

At 10⁻⁶ the H leaves are 2 λ wide (W1 and W2 at kD = 50–200 and the Plummer sphere at
kD = 100, at c_leaf = 2 or without a limit), 1.24 λ (W3 at kD = 500, c_leaf = 1.5 and 2)
or 2.49 λ (W3 at kD = 500 without a limit, also H at 10⁻⁸). At 10⁻⁴ the first-pass bound
passes the far classes on boxes of 0.5–1 λ: at p from the 10⁻⁴ formula (16–18 there) max (2j + 1)|h_j(k|t|)| at
|t| = 3√3 w is small enough, and with full V lists the conversions cost less than RCR on
those pairs. Whether that survives S6's constants (C_T, θ) and S7's calibrated p is CH0.8b's;
the leaf operators, M2P and P2L do not depend on the regime, so an H leaf level at 10⁻⁴
changes the M2L of that level, not the leaf path.

## 5. The numbers that replace §7

At c_leaf = 1, n = 128, formula p. Every (workload, kD, ε) is in `results/summary.md`; the
per-level tables at 10⁻⁶ in `results/levels.md` (W1, W2, W3 at every kD; W4 at kD = 100), and
W1 at kD = 500 and 1000 at every ε in `results/w1-levels.md`. The headline rows (10⁹
complex multiply-adds; P2P in 10⁹ point pairs):

| Workload | kD | ε | N | H levels | P2P | M2M+L2L | M2L (L) | M2L (H) | multipoles GiB | max signatures GiB | top per rank MiB | top per node GiB (40; 72) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 | 500 | 10⁻⁴ | 2.0 M | 2–6 | 0.80 | 6.9 | 32 | 29 | 0.57 | 1.75 | 76 | 3.0; 5.3 |
| W1 | 500 | 10⁻⁶ | 2.0 M | 2–5 | 0.80 | 12.0 | 122 | 38 | 1.00 | 1.33 | 93 | 3.6; 6.5 |
| W1 | 500 | 10⁻⁸ | 2.0 M | 2–4 | 0.80 | 19.4 | 269 | 35 | 1.51 | 0.86 | 108 | 4.2; 7.6 |
| W1 | 1000 | 10⁻⁴ | 8.0 M | 2–7 | 3.2 | 38 | 130 | 155 | 2.34 | 7.00 | 233 | 9.1; 16.4 |
| W1 | 1000 | 10⁻⁶ | 8.0 M | 2–6 | 3.2 | 60 | 488 | 200 | 4.08 | 5.35 | 268 | 10.5; 18.8 |
| W1 | 1000 | 10⁻⁸ | 8.0 M | 2–5 | 3.2 | 91 | 1,073 | 204 | 6.13 | 3.53 | 299 | 11.7; 21.0 |
| W3 | 100 | 10⁻⁶ | 4.0 M | 2–3 | 7.4 | 6.6 | 273 | 2.4 | 0.96 | 0.12 | 9 | 0.4; 0.7 |
| W3 (10⁶) | 200 | 10⁻⁶ | 1.0 M | 2–4 | 0.77 | 4.4 | 169 | 25 | 0.39 | 0.95 | 20 | 0.8; 1.4 |
| W3 (10⁶) | 500 | 10⁻⁶ | 1.0 M | 2–6 | 0.01 | 100 | 1,526 | 1,652 | 10.2 | 42.1 | 74 | 2.9; 5.2 |

"Top per rank" is the multipoles of levels 2 to the deepest level within Phase 5S's
4,096-box cap (levels 2–4 for the W1 rows, 2–3 for the W3 rows; §6.6 counted levels
2–4); W4 and the small kD in
`summary.md`. The resolved W3 at kD = 100 also does 123·10⁹ of M2P and P2L (its leaves sit
on two levels). The largest table set of one level is the 47 rotation block sets of an
RCR level at p ≥ 144: 1.78 GiB at kD = 500, 10 GiB at kD = 1000 and 10⁻⁸ (p = 271),
which §7 already marked as generated per level call.

What follows:

- **Low-frequency M2L dominates the far field** below kD ≈ 10³ on surfaces (76 % of the M2L
  at kD = 500, 71 % at 1000, 10⁻⁶) and more at tighter ε, as §7 found: H6 before H4 (D6).
- **The node budget binds first on under-resolved volumes**: 42 GiB of signature scratch on
  one level of W3 at kD = 500. CH4.1's chunked target accumulators and the RCR fallback of
  §3.6 are needed there, not on W1.
- **The replicated top grows with the H levels, not with N**: 268 MiB per rank on W1 at
  kD = 1000 (10.5 GiB per Kathleen node at 40 ranks, 3.6 GiB at kD = 500). Whether that
  calls for CH8.1's byte cap depends on the node budget beside the tables, which this
  census does not fix.

## 6. Batch sizes for S5 and S9

`results/batches.md` lists every H level. At 10⁻⁶:

| Workload | kD | Level | p | rings 2P − 1 | N_φ host | N_φ pow2 | boxes converted (each way) | transforms per level call |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 | 500 | 2 | 144 | 289 | 588 | 1024 | 56 | 16,184 |
| W1 | 500 | 5 | 33 | 67 | 140 | 256 | 4,760 | 318,920 |
| W1 | 1000 | 2 | 261 | 523 | 1080 | 2048 | 56 | 29,288 |
| W1 | 1000 | 6 | 33 | 67 | 140 | 256 | 19,132 | 1,281,844 |
| W3 (10⁶) | 500 | 6 | 25 | 51 | 108 | 128 | 256,359 | 13,074,309 |

Over the sweep host N_φ takes 72 to 1,120 and the power of two 128 to 2,048; S5's range
(256 to 2048) covers the top levels, and the lowest H levels (p 25–33) need N_φ = 108–140
on the host, 128–256 as a power of two. A level converts the same boxes in both directions
here (every converted box is both source and target). S9's per-box plans are one plan per
(level, N_φ) with 2P − 1 = 35 to 543 transforms each over every ε (51 to 523 at 10⁻⁶).

## 7. The workloads (D12)

All four as §9.1 states them build on one node, and the census suggests no change of their
definitions:

- **W1** (to kD = 1000, 8.0 million points): 13 s to build and count at c_leaf = 1.
- **W2** (to kD = 500, 3.2 million): the same H levels as W1; its cap adds a level of
  leaves and W and X lists (1.7·10⁹ M2P and P2L at kD = 500).
- **W3** resolved to kD = 100 (4.0 million, all levels L except 2–3), under-resolved at 10⁶
  for kD = 200 and 500; the latter is the node-budget case (§5) and the 10× cost of the leaf
  rule (§3), so it should be named as such in the gates.
- **W4** (N = 10⁵ and 10⁶, kD = 1 to 100): H levels only at kD = 100.

## 8. Limits of this first pass

- p is the formula's, not S7's calibration; the bound's constants are C_T = 2, θ = 1, not
  S6's. Calibration lowers p most on the low-frequency levels, which carry most of the work,
  so the absolute counts fall in CH0.8b. The c_leaf comparison may shift with them.
- The operation counts are §7's conventions (§1.4), not measured costs; a P2P pair is
  weighted as 4 complex multiply-adds (2 and 8 checked).
- The regime rule here uses the operation count only. The node budget (§3.6's third
  condition) is reported, not applied, and neither is the per-class speed test (§1.4).
- P2M and L2P are counted on every leaf, also where a tree of one or two levels has no far
  field (W1 at kD = 10 and 20 with c_leaf ≥ 1); the effect on those small trees is
  negligible in absolute terms.
- The counts skip empty boxes. The Laplace plan holds them in its rows; whether the
  Helmholtz drivers skip them is CH2/CH3's.
- Build times are of the spike's one-thread census (tree, plan and counting), not of a tuned
  builder. The largest tree, W1 at kD = 1000 and c_leaf = 0.25, took 205 s and 24 GB.

## 9. Questions for sign-off

Signed off by the user on 2026-10-28: "1–4 as recommended". D11 and D12 are recorded in
`docs/helmholtz/roadmap.md`'s decision table.

1. **D11: c_leaf = 1**, by the revised rule (the largest c_leaf with no high-frequency leaf
   on any workload at 10⁻⁶ and 10⁻⁸), replacing the rule of §12 ("the largest c_leaf within
   10 % of the best P2P and leaf cost"), which is degenerate (§3). Alternatives: the rule as
   written (c_leaf = 0.25, 3–15× the total work at kD ≥ 20); 1.5 (best total on W1 at kD = 500 and
   1000, but an H leaf level on the under-resolved W3 at 10⁻⁶); 0.5 (no H leaf at 10⁻⁴ except
   one tree, 2.4–3.2× the total work of c_leaf = 1 on W1 at kD ≥ 50).
2. **D12: the workloads of §9.1 unchanged**, with W3 at 10⁶ and kD = 500 named as the
   node-budget and leaf-rule-cost case.
3. **H leaf levels at 10⁻⁴**: accept that the first-pass rule makes levels of 0.5–1 λ high
   frequency at the loosest tolerance (the leaf operators are unaffected), and leave the
   threshold to CH0.8b with S6's constants and S7's p; or require no H leaf at every ε,
   which forces c_leaf = 0.25.
4. **Proposal corrections for the next draft**: §12 D11's rule as in question 1; §7's
   numbers by `results/summary.md` once CH0.8b confirms them; §7's "full cube at kD = 500"
   signature scratch (8.7 GiB on level 5) is 9.2 GiB on level 5 and 42 GiB on level 6 of
   the under-resolved W3 with the leaf rule.

## Files

- `src/workloads.rs`, `src/tree.rs`, `src/census.rs`, `src/model.rs`: the spike.
- `tests/census.rs`: the eight tests of the plan (in six test functions; `trees` owns MPI).
- `examples/census.rs`: the sweep (`-- sweep`, 22 minutes, 40 GB peak) and single trees
  (`-- probe W1 1000 1 128`).
- `results/c-leaf.md`, `leaves.md`, `summary.md`, `levels.md`, `w1-levels.md`,
  `batches.md`: the sweep's output, committed as generated (one cosmetic fix by hand: a
  "-0" from an empty f64 sum in three W1 rows of `summary.md`, since fixed in the code).

# Part 2. The final pass (Helmholtz CH0.8b)

Helmholtz task CH0.8b ([docs/helmholtz/tasks/CH0.8b.md](../../docs/helmholtz/tasks/CH0.8b.md)); proposal §10 CH0.8
(the final pass, as amended at H3.G and H6.G), §7, §3.5–§3.7, §5.3, §5.4, §6.6, D1, D11, D12. Written on 2026-12-12 from
branch `tbetcke/h-ch0-8b` (main at d3bb768c plus this spike). The tables come from three classes:

- **AVX-512** and **AVX2**: Kathleen job 690859 on node-c11a-018, 1 rank × 40 threads. AVX2 is named by
  `p2p_kernel(P2pChoice::Isa(Isa::Avx2))`, so every default that reads `Isa` takes AVX2's constants. Each class ran
  the whole sweep in 12–13 minutes.
- **NEON**: the M6, 1 rank × 4 threads. It ran the cases of at most 10⁶ points: W1 to kD = 200, W2 to 100, W3
  resolved to 50 and at 10⁶ points, and W4 under the defaults. W1 at kD ≥ 500, W2 at 500 and W3 at kD = 100 are not
  in NEON's tables.

The builds are release builds of the spikes' workspace (rustc 1.99.0). **No FMM is evaluated and no clock is read.**

## 2.0 Summary

1. **How it counts.** The final pass reads the library, not a model of it. Each case is built by
   `HelmholtzFmmBuilder` under its every default (c_leaf = 4, `default_max_points_per_leaf`, `DegreeRule::CALIBRATED`,
   S6's constants under `DiagonalTolerance::Level`, `HelmholtzM2l::Auto`, the near rules, the waves budget). The
   census then reads from the built FMM:
   - the degree, M2L and regime per level, and the diagonal form's classes;
   - the stores, the signatures, the waves buffer and the tables;
   - the counts of `level_counts`.

   The first pass's counting runs on the library's plan (§2.1). At the first pass's settings (c_leaf = 1, 128 points
   per leaf, no near rules) the library's tree gives the first pass's counts exactly: occupied boxes, leaves, V by
   class, P2P pairs, W and X points (test 1).
2. **On W1 under the defaults, the whole far field runs the diagonal form** (§2.2). At 10⁻³–10⁻⁶ and kD ≥ 50,
   every level with V pairs runs it, with no V pair on RCR. It reaches 0.99 λ boxes (k a = 5.4) at kD = 50–200 and
   1.24 λ (k a = 6.8) at kD ≥ 500. The exception is level 2 at kD = 20: Batched at 10⁻³, 22 % of pairs on RCR at
   10⁻⁶. The default tree's leaves are 1.0–2.5 λ wide, so no low-frequency level with V pairs is left. W1's M2L at kD = 500 and 10⁻⁶ is 21.6·10⁹ complex
   multiply-adds, against §7's 164·10⁹ (126 of them low frequency). At kD = 1000 it is 122·10⁹ against 196 + 477.
   **The first pass's "most of the far field is low-frequency work" (Part 1, summary 5) does not hold under the
   defaults.** The work has moved into the P2P instead: 4.7·10⁹ point pairs against 0.80 at kD = 500. The cost
   model's modelled thread-seconds there (AVX-512, 10⁻⁶) split as M2L 48 %, P2P 22 %, M2M + L2L 21 % and leaf 9 %.
   On the volumes (W3 resolved, W4) the low-frequency levels run the exponential M2L and still carry most of the M2L.
3. **The calibrated degrees** (§2.3). W1 at kD = 500 runs p = 129, 71, 41, 26 and 17 on levels 2–6, against the
   formula's 144, 82, 50, 33 and 25. On the c1-n128 trees, the M2L counted as RCR falls to 0.51× on W1's
   levels 2–6 at kD = 500 and to 0.30× on its low-frequency level 7. Below 10⁻⁶ the levels with waves run the raised
   p_w (32 against a calibrated 24 at 10⁻⁸), and the stores grow with it: 1.71 against 0.90 GiB on W1 at kD = 500,
   7.86 against 4.47 GiB at kD = 1000.
4. **Memory under the defaults, one rank** (§2.4):
   - Signature scratch peaks at 4.62 GiB (W1, kD = 1000, level 7, 10⁻⁶) and 4.89 GiB at 10⁻⁸.
   - **The under-resolved W3 at kD = 500 needs 1.70 GiB, not the first pass's 42 GiB.** The default tree stops at
     2.49 λ leaves, and the level the first pass called H runs no diagonal form.
   - Stores (multipoles and locals) are at most 7.86 GiB, and tables at most 0.94 GiB.
   - The waves buffer reaches the 8 GiB budget on W1 at kD = 1000 at 10⁻⁸ (12.4 GiB unbounded).
5. **The waves buffer is sized for levels whose V pairs the near rule has moved to P2P** (§2.5). On W1 at
   kD = 500 and 1000 at 10⁻⁸, the defaults' `VNear::CostModel` turns every V pair of the level with waves into P2P.
   This is the leaf level at p_w = 32, and the P2P triples (12.9 against 4.7·10⁹ pairs at kD = 500). Yet the buffer
   is sized for that level: 3.12 GiB and the full 8 GiB at one rank. The same holds for 3.85 GiB on W3 at 10⁶ points
   and kD = 500 at 10⁻⁴–10⁻⁶. The census measures sizes, not residency, so whether those pages are ever touched is
   open. This is a follow-up for the library (question 3).
6. **No leaf level is high frequency below k a = 3.4, on any class** (§2.6). D11 as amended at CH4.3e accepts leaves
   at k a ≥ 2.8, so this is a statement, not a pass or fail. Under the defaults:

   | Class | Trees with an H leaf level, 10⁻³ to 10⁻⁶ | At 10⁻⁸ |
   | --- | --- | --- |
   | AVX-512 | 14–15 of 43 | 4 |
   | AVX2 | 15–16 of 43 | 4 |
   | NEON | 11 of 39 | 1 |

   The H leaf levels are 0.62–3.9 λ wide (k a 3.4–21.3) on the default trees (0.80 λ and up on NEON) and
   0.62–1.0 λ (k a 3.4–5.4) on the first pass's.
7. **S5's range no longer covers the batch sizes** (§2.7). The diagonal form's N_φ runs from 36 to 1,000 on the
   host grid (64 to 1,024 as a power of two). The largest batches are on the lowest levels.
   On the default trees, every level of more than 10⁴ converted boxes has p = 12–32 and N_φ = 52–132, up to 60,378
   boxes (W1 at kD = 1000, level 7); the c1-n128 tree reaches 197,206 boxes at N_φ = 44. CH0.5's range (N_φ
   256–2048) covers only levels 2–4 of the largest W1, and nothing needs 2048 (question 2).
8. **The classes differ in their choices, not in kind** (§2.8):
   - **AVX2 against AVX-512:** the same trees, and the same M2L on all but 22 of their levels. On those, all at
     10⁻³–10⁻⁴, AVX-512's Batched is AVX2's diagonal form (12) or Rotation (10). AVX2's modelled P2P is 2.04× AVX-512's.
   - **NEON against AVX-512:** 128 points per leaf at 10⁻³–10⁻⁶ against x86's 256, so 99 of 188 common trees
     differ. At 10⁻³–10⁻⁴, 63 levels where AVX-512 runs Batched run Rotation on NEON. On the volumes, 20 of
     AVX-512's diagonal levels run waves on NEON. On the under-resolved W3, NEON keeps the waves' V pairs (352 against 140·10⁹ as RCR at kD = 500), where AVX-512's near
     rule moves them to P2P.
9. **Cross-checks** (§2.9):
   - The degrees and held boxes equal CH8.1a's per level, value for value.
   - The source signatures equal CH4.1b's, within its 4–6 higher degrees.
   - CH6.2a's 8.9 and 11.7 GB of waves came from `HelmholtzM2l::PlaneWave` forced on the old trees. Under the defaults
     at 10⁻⁶ W1 at kD = 500 has no level with waves, and W3 at kD = 100 needs 1.56 GiB unbounded.
   - The replicated top per rank is 67 and 212 MiB on W1 at kD = 500 and 1000, against §6.6's 93 and 268. CH8.1a
     measured 58–66 and 187–208 MiB of buffer per rank.

## 2.1 Method

`src/library.rs` builds each case with `HelmholtzFmmBuilder::new(points, k, Degrees::Tolerance(ε))` and nothing else
set, except for:

- the c1-n128 trees, which set `c_leaf(1)`, `max_points_per_leaf(128)` and, in test 1 only, the root cube and both
  near rules off;
- AVX2, which sets `p2p_kernel`.

It reads per level the library's own choices (degree, `LevelM2l`, regime, the diagonal classes, `level_memory`,
`level_counts`, the four table families' bytes, `plane_wave_buffer_bytes`). It counts V pairs by distance class with
the first pass's `Census` on the library's plan. "M2L as RCR" is §7's 2P³ per V pair at the degree run. "M2L as run
(H)" counts, on the levels with the diagonal form, each converted box's S → F and F → R at 2P³ + (2P − 1)² N_φ, each
diagonal pair at (2P − 1) N_φ, and each pair off the form at 2P³ (test 4).

"Modelled s" is `HelmholtzCosts` of the class times `level_counts`, in thread-seconds. These are a model, not a
measurement: held out within 4–8 % on AVX-512 and AVX2 and 13–17 % on NEON at CHA.7d3. They are given at 10⁻⁶ only,
where the constants were fitted (a deviation, recorded in the plan). Memory is the built values × their size, in GiB of
2³⁰ bytes, with no resident size measured. Sweep: W1 at kD 10–1000, W2 at 10–500, W3 resolved at 10–100 and at 10⁶
points at kD 200 and 500, and W4's four distributions at N = 10⁵ and 10⁶ and kD 1, 10 and 100. All at ε = 10⁻³, 10⁻⁴,
10⁻⁶ and 10⁻⁸, on the default trees and, for W1 and W3, on the first pass's c1-n128 tree. Real k only, as in §7.

Tests (`tests/final_pass.rs`, the M6, one rank, all pass):

1. The two passes on one tree: W1 at kD 50 and 100 and W3 at 20, equal per level.
2. On five default cases, the census's V and P2P pairs equal `level_counts`, and a store is held × a size divisible
   by 2(p + 1)². Every degree equals `DegreeRule::CALIBRATED`, or below 10⁻⁶ the waves' `plane_wave_degree` of it.
   One of the five cases holds a diagonal level raised that way.
3. On W1 at kD = 200, the diagonal share from the census's classes equals `LevelM2l::Diagonal`'s, and N_φ ≥ 4P − 3.
   N_φ is derived from the signature size, so "2(2p + 1) N_φ values" is a divisibility check only. The converted
   boxes are checked only as positive.

Untested, shown by the recorded runs alone: the waves buffer (default and unbounded), the top per rank, the table
bytes and the H-leaf lists.
4. The units of §7.

## 2.2 The numbers that replace §7

The defaults, AVX-512, one rank, 10⁹ complex multiply-adds, P2P in 10⁹ point pairs. "M2L (L)" is the levels off the
diagonal form, as RCR at the degree run; on levels with waves or Batched that is §7's convention, not the operator's
work. Every case is in `results/final-summary-<class>.md`; per level at 10⁻⁶ (and W1 at kD = 500 and 1000 at every
ε) in `results/final-levels-<class>.md`.

| Workload | kD | ε | N | leaf levels | H levels | wave levels | P2P | M2L (L) | M2L (H as run) | multipoles + locals GiB | max signatures GiB (level) | waves buffer GiB | tables GiB | top per rank MiB | top per node GiB (40; 72) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 | 500 | 10⁻⁴ | 2.0 M | 5–6 | 2–6 | – | 4.59 | 0 | 15.5 | 0.67 | 0.81 (6) | 0 | 0.15 | 55 | 2.2; 3.9 |
| W1 | 500 | 10⁻⁶ | 2.0 M | 5–6 | 2–6 | – | 4.68 | 0 | 21.6 | 0.90 | 1.16 (6) | 0 | 0.17 | 67 | 2.6; 4.7 |
| W1 | 500 | 10⁻⁸ | 2.0 M | 5–6 | 2–5 | 6 | 12.9 | 0 | 28.9 | 1.71 | 1.22 (5) | 3.12 | 0.25 | 78 | 3.0; 5.5 |
| W1 | 1000 | 10⁻⁴ | 8.0 M | 6–7 | 2–7 | – | 17.8 | 0 | 93.2 | 3.39 | 3.22 (7) | 0 | 0.72 | 185 | 7.2; 13.0 |
| W1 | 1000 | 10⁻⁶ | 8.0 M | 6–7 | 2–7 | – | 18.0 | 0 | 122 | 4.47 | 4.62 (7) | 0 | 0.80 | 212 | 8.3; 14.9 |
| W1 | 1000 | 10⁻⁸ | 8.0 M | 6–7 | 2–6 | 7 | 51.6 | 0 | 155 | 7.86 | 4.89 (6) | 8.00 | 0.94 | 235 | 9.2; 16.5 |
| W3 | 100 | 10⁻⁶ | 4.0 M | 5 | 2–3 | 4–5 | 12.6 | 49.0 | 0.57 | 0.29 | 0.06 (3) | 1.56 | 0.02 | 5 | 0.2; 0.4 |
| W3 (10⁶) | 200 | 10⁻⁶ | 1.0 M | 4–5 | 2–3 | 4 | 5.78 | 14.4 | 1.96 | 0.14 | 0.16 (3) | 0.40 | 0.04 | 14 | 0.5; 1.0 |
| W3 (10⁶) | 500 | 10⁻⁶ | 1.0 M | 5 | 2–4 | 5 | 5.80 | 0 | 33.3 | 1.04 | 1.70 (4) | 3.85 | 0.18 | 57 | 2.2; 4.0 |

M2L (L) = 0 with a wave level means that level's V pairs all went to P2P (§2.5). The modelled thread-seconds at
10⁻⁶ (AVX-512; AVX2 differs only in P2P, 2.04×):

| Workload | kD | P2P | P2M + L2P | M2M + L2L | M2L | total |
| --- | --- | --- | --- | --- | --- | --- |
| W1 | 500 | 14.4 | 5.60 | 13.9 | 31.3 | 65.2 |
| W1 | 1000 | 55.4 | 22.2 | 106 | 163 | 347 |
| W2 | 500 | 20.1 | 9.02 | 15.2 | 54.1 | 98.4 |
| W3 | 100 | 38.6 | 8.83 | 2.61 | 56.1 | 106 |
| W3 (10⁶) | 500 | 17.8 | 5.18 | 40.2 | 63.8 | 127 |

**Per level, W1 at kD = 500, 10⁻⁶** (§7's first table, under the defaults):

| Level | Box | k a | p formula | p run | Occupied | Mean V | M2L | V pairs on RCR | Multipoles MiB | Signatures MiB (sources + targets) | M2L as run 10⁹ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 19.9 λ | 108.3 | 144 | 129 | 56 | 44.7 | diagonal | 0 % | 16.5 | 230 | 4.74 |
| 3 | 9.9 λ | 54.1 | 82 | 71 | 272 | 44.9 | diagonal | 0 % | 40.5 | 342 | 4.11 |
| 4 | 5.0 λ | 27.1 | 50 | 41 | 1,160 | 46.6 | diagonal | 0 % | 103 | 494 | 3.78 |
| 5 | 2.5 λ | 13.5 | 33 | 26 | 4,760 | 47.4 | diagonal | 0 % | 172 | 831 | 4.55 |
| 6 | 1.2 λ | 6.8 | 25 | 17 | 16,333 | 33.5 | diagonal | 0 % | 128 | 1,183 | 4.45 |

Leaves lie on levels 5 and 6, and there is no level 7. §7 had leaves on level 7 at 0.6 λ, levels 6–7 low frequency
with 126 of the 164·10⁹, and 6–37 % of the V pairs of levels 3–5 on RCR. At kD = 1000 (levels 2–7, all diagonal, 0 %
on RCR) the M2L is 122·10⁹. Signature scratch peaks at 4.62 GiB on level 7, and the multipoles are 2.24 GiB, against
§7's 196 + 477, 5.0 and 4.0.

What follows:

- **Under the defaults, W1's far field is high-frequency work.** The leaf rule of D11 (c_leaf = 4 since CH3.0b)
  ends the tree where the diagonal form still pays. The low-frequency M2L that §7 and the first pass found dominant
  is now P2P on 1.0–2.5 λ leaves (1.2–2.5 λ at kD ≥ 500).
  - D6's premise (H6 before H4) was right for the trees it saw, and the exponential M2L carries the volumes' low
    levels (W3 at kD = 100: 49·10⁹ as RCR on levels 4–5, against 0.57 on the diagonal levels 2–3).
  - On surfaces at kD ≥ 200, the high-frequency levels, the P2P and the M2M + L2L carry the time. At kD = 1000,
    M2M + L2L is 31 % of the modelled total, with RCR's O(p³) translations at p = 241 on level 2.
- **The memory binds less than §7 feared.** Every signature level fits the 8 GiB node budget at one rank, and the
  largest is 4.9 GiB. The under-resolved W3 is no longer the node-budget case for signatures (1.70 GiB). It is now the
  case for the waves buffer, which sits on a level without V pairs (§2.5).
- **The replicated top** is 55–235 MiB per rank on W1 (levels 2–4), 2.2–9.2 GiB per Kathleen node at 40 ranks and
  3.9–16.5 GiB at 72 ranks per node. CH8.1b's byte cap is sized against these.

## 2.3 Against the first pass

On the first pass's tree settings (c1-n128: c_leaf = 1 and 128 points per leaf; `results/final-levels-avx512.md`,
last table), the M2L counted as RCR at the formula's p against the degree run. The sweep keeps the near rules on and
the points' bounding box, so these lists are not the first pass's own counts: W1 at kD = 500 has 46,139 V pairs on
level 7 over 73,006 boxes. Each ratio compares two degrees on the same lists:

| Workload | kD | levels | at formula p 10⁹ | at p run 10⁹ | ratio |
| --- | --- | --- | --- | --- | --- |
| W1 | 500 | 2–6 (H in both) | 92.5 | 47.4 | 0.51 |
| W1 | 1000 | 2–7 | 483 | 276 | 0.57 |
| W3 (10⁶) | 500 | 2–6 | 2,215 | 869 | 0.39 |
| W3 | 100 | 2–5 | 171 | 50.6 | 0.30 |

- **The calibrated degrees cut the low-frequency levels most** (p = 15 against 23–25 at k a ≤ 3.4), as §7 expected.
- **S6's constants (C_T = 0.23, θ = 1/2, `DiagonalTolerance::Level`) move the regime boundary down a level or two.**
  The diagonal form now runs whole levels down to k a = 5.4 at 10⁻³ and 3.4 at 10⁻⁴, and part of a level at
  k a = 3.4 at 10⁻⁶ (W2 at kD = 500, share 0.39). On W1 at kD = 500 and 10⁻⁶ the first pass's bound stopped at
  2.5 λ (k a 13.5), with 37 % of that level's pairs on RCR.
- **The default tree is the larger change.** c_leaf = 4 with 256 points per leaf (x86) ends W1 one or two levels
  higher than c_leaf = 1. That trades M2L for P2P, at a modelled total within 5 % of the c1-n128 tree's on W1 (65.2
  against 68.2 s at kD = 500, 347 against 360 at 1000).
- **On the under-resolved W3 at kD = 500 the default tree is 9.5× cheaper** (127 against 1,213 modelled s): the first
  pass's 10× cost of its leaf rule, now avoided by the rule CH3.0b chose.

## 2.4 Memory

All under the defaults at one rank (`final-summary-<class>.md`):

- **Signature scratch** (sources + targets at the level's N_φ):
  - W1: 0.19 GiB at kD = 200, 1.16 GiB at 500 and 4.62 GiB at 1000 (10⁻⁶).
  - 10⁻⁸ moves the peak up a level (4.89 GiB on level 6 at kD = 1000). The levels below it get waves.
  - W3 at 10⁶ points: 0.16 GiB at kD = 200 and 1.70 GiB at 500.
- **Stores** (multipoles + locals, as built, the raised degrees included):
  - W1 at kD = 1000: 3.39, 4.47 and 7.86 GiB at 10⁻⁴, 10⁻⁶ and 10⁻⁸.
  - At 10⁻⁸ the level with waves runs p_w = 32 against a calibrated 24: level 7's multipoles take 1,713 MiB, about
    1.74× (33/25)² what the calibrated degree would hold, within the 1.7–1.9× of §7's H6 paragraph.
  - At 10⁻⁸ seven diagonal levels (shares 0.63–0.97: W1 at kD = 500 and 1000 on both trees, W2 at 500, W4 clusters
    at kD = 100) also run p = 32, against a calibrated 29. These are levels the time rule took from the waves
    (`from_waves` in `HelmholtzOperator`'s degree step), which run the waves' resolving degree
    p_w = `plane_wave_degree`(p, ε) like the levels with waves. Every raised degree of the three sweeps is
    max(p, 32) at 10⁻⁸ (532 levels), and none is raised at 10⁻⁶ or above. Test 2 holds the rule, with W4's clusters
    at kD = 100 and 10⁻⁸ for such a level.
  - On the c1-n128 trees the raised levels are the dense leaf levels: 8.31 against 2.61 GiB on W1 at kD = 500 at
    10⁻⁸ and 10⁻⁶. On the under-resolved W3 they reach 76.5 GiB at 10⁻⁸ (19.2 at 10⁻⁶), against 1.45 and 1.04 on
    the default tree.
- **Tables** (RCR, diagonal, the M2L families' matrices, the exponential M2L's): at most 0.94 GiB. Level 2's tables
  lead: 522 MiB at p = 241 and 568 MiB at 249 (W1 at kD = 1000, 10⁻⁶ and 10⁻⁸; `results/final-levels-avx512.md`).
  The column `Tables MiB` is every family's sum (`LevelRecord::table_bytes`, `src/library.rs`); level 2 runs the diagonal form there (every V
  pair, 0 % on RCR), so its tables are the diagonal form's with RCR's M2M and L2L, not RCR's alone (corrected at
  Helmholtz CHA.9; review 2026-12-14, M37). The split by family, per copy and every level, is in
  `tetraleaf-validate/results/helmholtz-ch8-0d.md` ("Many ranks per node": at kD = 1000 the diagonal tables 499 MB,
  the RCR tables 363 MB).
- **The waves buffer** under the 8 GiB default budget at one rank per node: 0 on W1 at 10⁻³–10⁻⁶, 3.12 and 8.00 GiB
  on W1 at kD = 500 and 1000 at 10⁻⁸, and 1.56 GiB on W3 at kD = 100. `results/final-waves.md` gives the unbounded
  buffer on the headline cases:

  | Case | ε | wave levels | unbounded GiB |
  | --- | --- | --- | --- |
  | W1, kD = 500 | 10⁻⁶ | – | 0 |
  | W1, kD = 500 | 10⁻⁸ | 6 | 3.12 |
  | W1, kD = 1000 | 10⁻⁶ | – | 0 |
  | W1, kD = 1000 | 10⁻⁸ | 7 | 12.4 |
  | W3, kD = 100 | 10⁻⁶ | 4–5 | 1.56 |
  | W3, kD = 100 | 10⁻⁸ | 3–5 | 2.95 |

## 2.5 The waves buffer on levels without V pairs

`HelmholtzOperator::with_plane_wave_boxes` sizes the buffer for every level with waves, from the plan's boxes. The
near rule `VNear::CostModel` decides per pair, after the M2L is chosen, whether a V pair between leaves runs as P2P.
Where it moves every pair of the level, the level keeps its waves tables and its buffer:

- W1 at kD = 500 and 1000 at 10⁻⁸ (levels 6 and 7, p_w = 32): 3.12 and 8.00 GiB.
- W3 at 10⁶ points and kD = 500 at 10⁻⁴–10⁻⁶ (level 5, 30 points per leaf): 3.85 GiB, 5.82 GiB at 10⁻⁸.
- On the c1-n128 trees, 8.00 GiB on W1 at kD = 500 and on W3 at 10⁶, and 3.34 GiB on W3 at kD = 100.

The same happens at 10⁻⁸ on W2 at kD = 500 (3.51 GiB) and on W4 (0.05–1.40 GiB). AVX2 is identical; NEON's near rule
does the same on fewer cases. `vec![0; n]` is zeroed lazily on Linux, so whether the pages become resident depends on
whether the level call writes them, which the census does not measure. Two questions are left to the follow-up
(question 3):

- Should the buffer, and the level's waves tables, be sized only for the levels that keep V pairs after the near
  rules?
- Does the level call with no pair touch the buffer (Pss on W1 at kD = 1000, 10⁻⁸)?

The near rule's choice itself is the cost model's: the P2P triples on those cases.

## 2.6 High-frequency leaves (D11)

`results/final-leaves-<class>.md` lists per case the leaf levels, the widest leaf and its k a, the H levels and the H
leaf levels. Under the defaults, trees with an H leaf level:

| Class | 10⁻³ | 10⁻⁴ | 10⁻⁶ | 10⁻⁸ |
| --- | --- | --- | --- | --- |
| AVX-512, defaults (43 trees) | 14 | 15 | 15 | 4 |
| AVX2, defaults (43) | 15 | 16 | 15 | 4 |
| NEON, defaults (39) | 11 | 11 | 11 | 1 |
| AVX-512, c1-n128 (13) | 4 | 7 | 4 | 0 |
| NEON, c1-n128 (8) | 4 | 4 | 4 | 0 |

The smallest k a of an H level holding leaves is 3.38 (W1 at kD = 500, c1-n128, level 7, 0.62 λ) on AVX-512 and AVX2,
and 4.33 on NEON. D11 as amended at CH4.3e accepts leaves at k a ≥ 2.8, since the leaf operators do not depend on the
regime. The first pass's statement "no leaf is high frequency at c_leaf = 1 for ε ≤ 10⁻⁶" no longer holds: S6's
constants put the diagonal form on 0.62 λ leaves. The amended rule holds on every class.

## 2.7 Batch sizes for S5 and S9

`results/final-batches-<class>.md` lists every level with the diagonal form: p, the rings 2P − 1, N_φ as built and as
a power of two, the boxes converted each way and the transforms of one level call. At 10⁻⁶, AVX-512:

| Workload | kD | level | p | rings | N_φ host | N_φ pow2 | sources | targets | transforms |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 | 500 | 2 | 129 | 259 | 520 | 1024 | 56 | 56 | 29,008 |
| W1 | 500 | 6 | 17 | 35 | 72 | 128 | 14,440 | 16,333 | 1,077,055 |
| W1 | 1000 | 2 | 241 | 483 | 968 | 1024 | 56 | 56 | 54,096 |
| W1 | 1000 | 7 | 17 | 35 | 72 | 128 | 58,321 | 64,756 | 4,307,695 |
| W3 (10⁶) | 500 | 4 | 41 | 83 | 168 | 256 | 4,096 | 4,096 | 679,936 |

Over every case and ε the host N_φ runs from 36 to 1,000 on x86 (44 to 1,000 on AVX-512) and from 40 to 544 on NEON's
smaller cases. As a power of two it runs from 64 to 1,024. These are the default trees, which is all the batch
tables cover. The largest batch there is 60,378 converted boxes (W1 at kD = 1000, 10⁻³, level 7). On the c1-n128
tree of W1 at kD = 1000, level 8 converts 197,206 boxes at 10⁻⁴ (N_φ = 44).

- **S5 (CH0.5):** its roadmap range N_φ = 256–2048 covers levels 2–4 of W1 at kD ≥ 500 only. Most diagonal levels,
  and all of the large batches, need N_φ = 64–256, and nothing needs 2048. The range should be 64–1024 at these
  batch sizes (question 2).
- **S9 (CH0.9, done):** one plan per (level, N_φ) with 2P − 1 = 17 to 499 transforms per box. CH0.9's batch of
  2P − 1 stands.

## 2.8 The machine classes

`results/final-classes.md` compares every case two or three classes ran: points per leaf, whether the leaves agree,
and the M2L per level.

- **AVX2 against AVX-512.** The same points per leaf (256 at 10⁻³–10⁻⁸ under the defaults), the same trees in all 224
  common cases, and the same degrees. The M2L differs on 22 levels, all at 10⁻³–10⁻⁴: AVX-512's Batched becomes the
  diagonal form on 12 (W1 at kD = 500–1000 on the c1-n128 tree, W2, W3, W4 cube and Plummer) and Rotation on 10 (W2
  at kD = 50–200 at 10⁻³, W4 sphere at 10⁻⁴). This is Batched's crossover and the diagonal form's time rule reading AVX2's
  constants. The modelled P2P is 2.04× AVX-512's, and the other kinds are the same.
- **NEON against AVX-512.** 128 points per leaf at 10⁻³–10⁻⁶ under the defaults against 256 (both 256 at 10⁻⁸;
  128 on the c1-n128 trees), so 99 of 188 common cases have other trees. On the same levels:
  - At 10⁻³–10⁻⁴, AVX-512's Batched is NEON's Rotation on 63 levels (W2, W3 and the four W4 distributions), its
    diagonal form on 9 and its waves on 4.
  - AVX-512's diagonal form is NEON's waves on 20 levels of W3 and W4 (cube, Plummer) at every ε. Rotation and
    waves swap on 3 levels of W3.
  - On the under-resolved W3 at kD = 500 and 10⁻⁶, NEON keeps level 5's V pairs on waves (352·10⁹ as RCR, 301
    modelled s) where AVX-512 moves them to P2P (140, 63.8 s). NEON's signature peak there is 0.63 GiB on level 3
    against 1.70 on level 4.

The classes differ where the rules read `Isa` (the points per leaf, Batched's crossover, the near rules, the time
rule). The counts and the units do not.

## 2.9 Cross-checks against measured records

- **CH8.1a** (Kathleen, W1 at 80 ranks): values per box 117,128, 33,800, 10,368, 3,528, 1,458 and 648 on levels 2–7
  at kD = 1000, that is p = 241, 129, 71, 41, 26 and 17. The census's degrees are the same, and so is level 2's held
  count of 64 (57.2 MiB of multipoles here = 64 × 117,128 × 8 bytes).
  - The top per rank (levels 2–4 whole) is 67 and 212 MiB at kD = 500 and 1000. CH8.1a's buffer per rank, of R's
    1,153–1,466 boxes, is 58–66 and 187–208 MiB.
  - The stores per node at 40 ranks (4,882 and 18,308 MiB there) are 5.3× and 4.0× the one-rank stores here
    (0.90 and 4.47 GiB), from the ghosts and the per-rank copies CH8.1a measured.
- **CH4.1b** (Kathleen, W1 at kD = 1000, one rank): source MiB 413, 576 and 749 on levels 2–4 at p = 245, 131 and
  72. The census at p = 241, 129 and 71 gives 400, 559 and 729 MiB per side, within the degree change. The
  measured scratch of the level call (1,314, 1,298 and 1,551 MiB) is 1.59, 1.13 and 1.04× two of its source sides
  (1.01–1.03× on levels 5–7). So the census's "signatures" are a lower bound on the level call's scratch, by up to
  1.6× on the top level.
- **CH6.2a** (Kathleen): 8.9 GB (W1, kD = 500) and 11.7 GB (W3, kD = 100) of waves unbounded, under
  `HelmholtzM2l::PlaneWave` on levels 4–7 and 2–6 of the trees of that time (leaves on level 7 and 6). Under today's
  defaults at 10⁻⁶ W1 at kD = 500 runs no waves and W3 at kD = 100 needs 1.56 GiB (levels 4–5). §7's H6 paragraph
  stands as a measurement of the forced setting, not of the defaults.

## 2.10 Limits

- **Counts and model, not times.** The modelled seconds use constants fitted at 10⁻⁶ and are given only there. At
  other ε the §7 counts stand alone. CH8.2 and CH7.6 take the times.
- **One rank.** Ghosts, the replicated top's copies and the tables per node are CH8.1a's and CH8.0's measurements.
  Signature scratch is the census's lower bound (§2.9).
- **NEON's classes cover N ≤ 10⁶.** W1 at kD ≥ 500, W2 at 500 and W3 at kD = 100 ran on x86 only, and NEON's choices
  there are not shown. The M6 takes NEON's constants, which were measured on locust.
- **Real k only.** Complex k and Yukawa are outside §7, as in the first pass.

## 2.11 Questions for sign-off

Signed off by the user on 2026-12-12: "Q1-3 as recommended". Proposal §7 is amended (and §6.7 and §10 for CH0.5's
range), CH0.5's roadmap line reads N_φ = 64 to 1024, and CH8.5 is in the roadmap off the list.

1. **Replace proposal §7's tables with §2.2's** (the defaults, AVX-512, one rank): the per-level table of W1 at
   kD = 500, the kD = 1000 line, the full cube's line (now W3 at 10⁶ points), and "What follows" by §2.2's. The H3,
   H4 and H6 paragraphs stay as measurements, and the H6 paragraph gains the sentence of §2.9 on the forced setting.
   The amendment would be marked "(amended at CH0.8b)", with its Appendix A line. Alternative: keep §7 as the
   initial model with a pointer to this report.
2. **CH0.5's range**: amend its roadmap line from N_φ = 256–2048 to 64–1024, at the batch sizes of §2.7. CH0.5 is the
   locust lane's next measurement. Alternative: keep 256–2048, and S5 leaves out the levels that carry the largest
   batches.
3. **The waves buffer on levels without V pairs** (§2.5): add a follow-up task, CH8.5, off the priority list. It
   would size the waves buffer, and build the waves tables, only for levels with V pairs after the near rules, and
   measure Pss on W1 at kD = 1000, 10⁻⁸ before and after. Alternative: on the list in the Kathleen lane before CH8.2,
   whose memory per node it would change.

## 2.12 Files

- `src/library.rs`: the final pass, which builds each case with the library's builder and reads its choices.
- `tests/final_pass.rs`: tests 1–4 (one MPI test, one rank).
- `examples/final_pass.rs`: `sweep`, `waves`, `probe` and `report`. Kathleen ran `sweep <out> --threads 40` (AVX-512),
  `--isa avx2` and `waves`. The M6 ran `sweep <out> --max-points 999999`, then `--min-points 1000000
  --defaults-only`. `report <tsv dir> results` wrote the Markdown.
- `results/final-summary-<class>.md`, `final-levels-<class>.md`, `final-batches-<class>.md`,
  `final-leaves-<class>.md`, `final-classes.md`, `final-waves.md`: generated, committed as written. The raw TSVs are
  in `fmm-archive/kathleen/runs/ch0-8b/` (with the job's log) and `fmm-archive/m6/runs/ch0-8b/`.
