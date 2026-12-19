# Helmholtz CH2.3i: Yukawa's degrees on trees sparser than the calibration's

Task plan: `docs/helmholtz/tasks/CH2.3i.md`. Branch `tbetcke/h-ch2-3i`. Runs: the M6 (accuracy only, `helmholtz_boxes` by
hand: the level study and the grid of the term's scale) and Kathleen job 694016 (node-c11a-019, 1 rank × 40 threads,
AVX-512; `tools/helmholtz/tasks/ch2-3i-runs.sh verify before`). Tables by `tools/helmholtz/tasks/ch2-3i-tables.py`. Raw
outputs: `~/projects/fmm-archive/m6/ch2-3i/` and `~/projects/fmm-archive/kathleen/ch2-3i/k1/`.

Every error below is `helmholtz_boxes`' (the reference at every point, N = 10⁵ ≤ `--full-max`): ∇φ's relative ℓ2 at §9.1's
1,000 samples over ε, and the worst box of ∇φ (the largest error at one of a deepest-level box's targets over the
reference's RMS) over ε. φ is the smaller of the two in every run that misses.

## 0. Summary

- **The cause is the degree term's calibration range; the near rules play no part.** On W1 at 10⁵ with 2 points per leaf, the constant
  density, κD = 1000, the level study puts all of ∇φ's error (share 1.000) on level 7, the deepest level whose V pairs run
  an M2L (level 8's are P2P under the V rule): κ a = 6.8, p = 26 on RCR at 10⁻⁶. Raising level 7 alone takes the worst box from
  597 ε to 0.23 ε. The leaves' operators, the near rules and levels 2–6 carry nothing (§2). At κD = 300 the two deepest M2L levels
  (6 and 7, κ a 4.1 and 2.0) share it (109 ε at 10⁻⁶).
- Yukawa's term ε_l = ε min(1, e^{0.10 κ a} / max(1, 0.5 κ a₀)) was fitted (CH2.3d1, CH2.3d2) on trees whose mean points per
  occupied leaf n̄ was at least 3.33 (W3 at 10⁵ with 16 points per leaf; W1@16 6.36). On those trees the deepest M2L level
  lies where the damping relieves it. W1 at 2 points per leaf has n̄ = 1.31, and its deepest M2L level lies two levels deeper,
  where the scale c κ a₀ is short by 4–8× at κD = 1000 (a factor of 4 left 132.9 ε; §3).
- **The mend (the default since CH2.3i):** the term's scale × max(1, n_c / n̄)^β, with n_c = 3.3 and β = 2.5
  (`SparseLeaves`, `CH2_3I_SPARSE`, `DegreeRule::for_leaves`). n̄ is all-reduced in the build, as for CH2.3g's spacing clause
  (constraint 9). Every tree at n̄ ≥ 3.3 keeps its degrees and every bit; that includes the calibration trees and the defaults'
  leaves (n̄ ≈ 90 on W1 at 10⁵).
- **Within ε and the bound on the *Done when*'s set, but for one limit** (§4). W1 and W3 at 10⁵ with 2 and 4 points per
  leaf, κD 30, 100, 300, 1000, both densities, D1's six ε: 64 launches, 384 runs.
  - Every worst box is at most 59.7 ε (before: seven above 100 ε, up to 597 ε; one of them, W1@2 at κD = 300 and 10⁻⁶,
    108.7 ε, inside the bound's gated range).
  - Every run is within ε at the samples but one: W1@2 at κD = 1000, 10⁻⁸, ∇φ 1.26 ε, the same before and after.
- **That one miss is a limit of the exponential M2L, not of the degrees** (§5). Level 7's waves take their tolerance at
  RESOLVING_MIN_TOLERANCE (10⁻⁸) or above, so ∇φ floors at 1.26·10⁻⁸ whatever the degree (f = 4 to 32 alike). Level 7 on RCR at
  degree 60 gives 0.31 ε. Stated as a limit of the defaults; follow-up CH2.3j.
- **Cost** (one launch per setting, reported, not a decision; §6): on the four sparse trees the evaluation runs 1.27–1.64×
  (geometric means), at most 6.1× where the raised degree passes Auto's Batched ceiling (W3@2 at κD = 30, 10⁻⁴). W3, a volume,
  met ε and the bound before (group D); its cost buys nothing. That is recorded as CH2.3k.

## 1. Setup

- The trees: `helmholtz_boxes --workload w1:100000 --leaf-size n` (W1's sphere at a fixed N) and `w3:100000`, n = 2 and 4.
  n̄ = N / the occupied leaves (`helmholtz_accuracy`'s "N per occupied", group D's runs): W1@2 1.31, W3@2 1.22, W3@4 1.93,
  W1@16 6.36, W3@16 3.33, W1 at the default leaves (256) 89.9; W1@4's was not printed (`helmholtz_boxes` has no such column), between 1.31 and 6.36.
- The M6 runs: `--m2l defaults` with the harness's pruning off (group D: the same bits with pruning on; §2's study), complex
  charges, 1 × 8. Kathleen's: `ch2-3i-runs.sh`, real charges, `--m2l defaults --pruning default` (every setting the
  library's), 1 × 40. `verify` runs the default; `before` runs `--sparse-leaves off`, the rule before CH2.3i
  (`DegreeRule::CH2_3H`). The branch's base was `main` at 2de5e370, before #430.
- The box bound: §9.1's 100 ε, gated within κD ≤ 500 and reported at 1000. The reading was fixed in the plan before the
  verification runs.

## 2. Where the error is (the M6, level study)

`helmholtz_boxes --study levels --all-levels`, W1@2, the constant density, κD = 1000. Each level is raised alone to the
rule's degree at ε × 10⁻³, on RCR:

| ε | level (κ a, p, M2L) | share of Σ\|e\|², ∇φ | worst box: defaults → level raised | every level raised |
| --- | --- | ---: | --- | --- |
| 10⁻⁶ | 7 (6.8, 26, RCR) | 1.001 | 596.7 → 0.23 ε | 0.45 ε |
| 10⁻⁶ | 2–6, 8 | 0.000 | unchanged | |
| 10⁻⁸ | 7 (6.8, 38, waves) | 0.964 | 20.5 → 4.4 ε | 0.16 ε |
| 10⁻⁸ | 6 (13.5, 36, waves) | 0.067 | 20.5 → 20.0 ε | |

At κD = 300 and 10⁻⁶ (worst box 108.7 ε) the shares are level 6 (κ a 4.1, p 24) 0.546 and level 7 (2.0, 24) 0.461. Level 8 holds
the leaves: its translations, P2M and L2P carry 0. Its V pairs are P2P under the V rule, so the near rules on two-point leaves
add no error.

Raising level 7 alone at 10⁻⁶ under the setting's M2L (`--raise-by`): +2 → 265.8 ε, +4 (waves, p 32) 14.3 ε, +8 2.9 ε,
+10 0.41 ε.

## 3. The factor (the M6, grid of the scale)

`--rule ch2-3h --yukawa c,0.10` with c = 0.5 f, W1@2, the constant density. Each cell is ∇φ at the samples over ε / the worst
box over ε:

| κD, f | 10⁻³ | 10⁻⁴ | 10⁻⁵ | 10⁻⁶ | 10⁻⁷ | 10⁻⁸ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1000, 1 (before) | 0.65 / 106 | 0.72 / 233 | 0.50 / 435 | 0.27 / 597 | 0.14 / 143 | 1.26 / 20.5 |
| 1000, 4 | 0.248 / 52.5 | 0.189 / 100.2 | 0.078 / 132.9 | 0.014 / 14.3 | 0.126 / 11.8 | 1.260 / 20.5 |
| 1000, 8 | 0.114 / 34.2 | 0.050 / 43.5 | 0.027 / 59.7 | 0.014 / 14.3 | 0.126 / 2.1 | 1.260 / 20.5 |
| 1000, 16 | 0.036 / 15.3 | 0.031 / 29.4 | 0.013 / 39.9 | 0.013 / 6.6 | 0.126 / 2.0 | 1.260 / 20.5 |
| 1000, 32 | 0.019 / 10.0 | 0.008 / 13.3 | 0.001 / 1.4 | 0.013 / 1.2 | 0.126 / 2.0 | 1.260 / 20.5 |
| 300, 4 | 0.124 / 8.1 | 0.081 / 15.4 | 0.069 / 25.0 | 0.009 / 20.4 | 0.020 / 10.0 | 0.188 / 2.5 |

(The first row is group D's, Kathleen.) The need at κD = 1000 is between 4 and 8. κD = 300 is within at 4; κD 30–100
needed none (group D: at most 71 ε). W1 at 4 points per leaf met the bound under the term as fitted on the M6, at most
73.7 ε, with complex charges. With real charges on Kathleen (§4) it missed once, 123.6 ε at κD = 1000 and 10⁻⁵.

The form: the factor reads only the tree's n̄, an integer ratio of the global tree. A κ dependence would fit the need more
closely (none at κD ≤ 100), but no measured rule separates it, and the term already scales with κ a₀. n_c = 3.3 is the
calibration trees' least n̄ (W3@16's 3.33, rounded down so that it keeps its bits). β = 2.5 gives W1@2 a factor of 10.1,
between the grid's 8 and 16. The factor and the term are both read at gradients only: without gradients there is no term
(CH2.3h), so no factor either.

## 4. The verification (Kathleen 694016)

`python3 tools/helmholtz/tasks/ch2-3i-tables.py errors <k1> verify` (and `before`). ∇φ at the samples over ε / the worst box
over ε. W3's 32 launches are all at most 0.006 / 0.3 under both rules (the table's rows `w3-*`), so they are left out here:

| launch | 10⁻³ | 10⁻⁴ | 10⁻⁵ | 10⁻⁶ | 10⁻⁷ | 10⁻⁸ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| W1@2, 30, constant | 0.042 / 1.6 | 0.030 / 2.4 | 0.018 / 3.7 | 0.008 / 4.4 | 0.001 / 5.3 | 0.014 / 0.2 |
| W1@2, 100, constant | 0.040 / 1.9 | 0.024 / 3.6 | 0.020 / 5.8 | 0.008 / 7.1 | 0.002 / 5.7 | 0.012 / 0.1 |
| W1@2, 300, constant | 0.037 / 3.7 | 0.037 / 5.8 | 0.017 / 10.9 | 0.003 / 8.8 | 0.019 / 1.9 | 0.188 / 2.5 |
| W1@2, 1000, constant | 0.072 / 23.3 | 0.050 / 43.5 | 0.027 / 59.7 | 0.006 / 52.1 | 0.126 / 2.0 | **1.260** / 20.5 |
| W1@4, 30, constant | 0.071 / 2.0 | 0.083 / 3.4 | 0.050 / 8.2 | 0.019 / 8.8 | 0.011 / 10.0 | 0.003 / 0.8 |
| W1@4, 100, constant | 0.079 / 3.4 | 0.084 / 5.9 | 0.050 / 11.1 | 0.026 / 14.8 | 0.002 / 1.3 | 0.010 / 0.1 |
| W1@4, 300, constant | 0.070 / 4.5 | 0.051 / 10.1 | 0.054 / 19.4 | 0.024 / 22.1 | 0.013 / 10.0 | 0.103 / 1.4 |
| W1@4, 1000, constant | 0.008 / 0.3 | 0.023 / 21.4 | 0.000 / 0.0 | 0.003 / 0.1 | 0.031 / 0.4 | 0.305 / 4.4 |
| W1, random charges (16 launches) | ≤ 0.009 / 0.7 | ≤ 0.013 / 1.4 | ≤ 0.010 / 1.9 | ≤ 0.004 / 1.7 | ≤ 0.003 / 2.1 | ≤ 0.032 / 0.9 |

- **After:** the worst box over all 384 runs is 59.7 ε (W1@2, κD = 1000, 10⁻⁵). At the samples one run is above ε: W1@2 at
  κD = 1000 and 10⁻⁸, 1.260 ε (§5).
- **Before** (`--sparse-leaves off`, the same launches): seven worst boxes above 100 ε, all on the constant density.
  - W1@2 at κD = 1000: 106.4, 233.0, 435.1, 596.7 and 520.8 ε at 10⁻³ to 10⁻⁷.
  - W1@2 at κD = 300 and 10⁻⁶: 108.7 ε, in the gated range.
  - W1@4 at κD = 1000 and 10⁻⁵: 123.6 ε.
  - The same 10⁻⁸ run at 1.260 ε.

The degrees of every tree with n̄ ≥ 3.3 are the rule before CH2.3i's (`for_leaves` returns `CH2_3H`;
`the_term_on_sparse_trees`). The FMM check `check_sparse_leaves` (in `helmholtz_yukawa`) shows the dense sphere's output
bit for bit at 1, 2 and 4 ranks. So the classes' worst trees of earlier gates, all at n̄ ≥ 3.33, are unchanged and were not
rerun, on AVX2 and NEON too: the factor reads no machine input. The sparse trees themselves ran on AVX-512 only (and W1@2 and
W1@4 on the M6's NEON class in §2–§3, complex charges); AVX2 and NEON with real charges were not run. Earlier runs on sparse
trees (group D's §5, CH2.3c's sparse leaves) repeat only under `--rule ch2-3h` (or `--sparse-leaves off`): the harness's
`Case::new` takes the library's rule. `helmholtz_boxes --study levels` resolves its raise targets without the factor; the
floor of the run's degree plus one keeps a raise above the run.

W1@4 at κD = 1000 reads 0.000 / 0.0 at 10⁻⁵ and 10⁻⁶ because its level 7 runs the waves at p = 32 there, which deliver about
3·10⁻⁹ (as in §5), far below those ε; at 10⁻⁴ level 7 runs p = 19, below the waves (21.4 ε).

## 5. The limit: the waves' range at 10⁻⁸

At κD = 1000 and 10⁻⁸ Auto runs level 7 (and 6) by the exponential M2L. The waves take their tolerance as the level's ε_l kept
at min(ε, `RESOLVING_MIN_TOLERANCE` = 10⁻⁸) or above (CH2.1d2b: the quadratures' range). Below that the degree changes
nothing: ∇φ at the samples is 1.260·10⁻⁸ at every factor from 1 to 32 (§3), and 1.26–1.36·10⁻⁸ wherever level 7 runs waves
at 10⁻⁷ and 10⁻⁶ too (within ε there). The level study's level 7 on RCR at degree 60 gives 3.08·10⁻⁹ (0.31 ε).

So W1@2's constant density at κD = 1000 and ε = 10⁻⁸ is outside ε (1.26 ε at the samples, 1.08 ε over every point) under the
defaults, by the exponential M2L's range. It is stated here as a limit of the defaults. The worst box (20.5 ε) is within
the bound. The remedy is a follow-up, CH2.3j: Auto's choice between the waves and RCR on a level whose ε_l lies below the
waves' range. That choice moves dense trees too, so it re-opens their calibrations.

## 6. Cost

`python3 tools/helmholtz/tasks/ch2-3i-tables.py cost <k1> verify before`: the evaluation's seconds of each run over the same
run before. One launch per setting, 1 × 40, not a decision: the defaults' degrees do not move.

| tree | runs | geometric mean | largest |
| --- | ---: | ---: | ---: |
| W1@2 | 48 | 1.56 | 2.67 |
| W1@4 | 48 | 1.27 | 2.21 |
| W3@2 | 48 | 1.64 | 6.13 (κD = 30, 10⁻⁴: p 12 → 16, past Auto's Batched ceiling) |
| W3@4 | 48 | 1.33 | 5.03 |

W3 at 2 and 4 points per leaf met ε and the bound before (group D: worst box ≤ 1 ε; here ≤ 0.3 ε), so its cost buys
nothing. n̄ does not tell a surface from a volume. A factor that does (the occupied boxes' growth by level, a global count)
is left to CH2.3k, off the list.

## 7. Not covered

- Complex k on sparse trees: its term (`CH2_3H_COMPLEX`, the field-norm part) has no factor, and no sparse tree was run. CH2.3k
  names it.
- Several ranks: the factor reads n̄ all-reduced. `check_sparse_leaves` holds 2 and 4 ranks to the one-rank FMM bit for bit.
  No Kathleen run used several ranks.

## 8. Checks

- The M6: `cargo fmt --check`; `cargo clippy --workspace --all-targets -D warnings`; `cargo doc` with `-D warnings`;
  `cargo test --workspace` at opt-level 1 (`target/opt1`), all passed.
- The Helmholtz MPI executables at 2 and 4 ranks (`run-mpi-tests.sh`, opt-level 1), all passed: `helmholtz_fmm`, `_m2l`,
  `_near`, `_yukawa`, `_node`, `_device`. `check_sparse_leaves` on the sphere at κD = 300: n̄ 1.27, degrees
  [0, 0, 17, 23, 27, 29, 30, 30] against CH2.3h's [0, 0, 15, 18, 21, 23, 24, 24], φ 2.5·10⁻¹², ∇φ 1.9·10⁻¹².
- `repo-checks.py`; `bash -n` of the runs script; the tables script's `selftest`.
- Laplace: not touched (the Helmholtz degree rule and build).
