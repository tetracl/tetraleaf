# CH2.1d3a Auto's M2L rule on Yukawa

Started 2026-12-02 on `tbetcke/h-ch2-1d3a`. Roadmap: CH2.1d3a, CH2.1d3's first part (split on
2026-12-02 by `/next-task`'s size rule), item 15 of the priority list. Proposal: §10 CH2.1 (the parent
of CH2.1d); §2 (constraints 1, 2, 7, 9); §5.3 (the low-frequency strategies), §5.5 ("every strategy of
Section 5.3 applies in real arithmetic"), §6.4 (strategy selection). CONVENTIONS: read, not changed.

## Goal
Give `HelmholtzM2l::Auto` a rule on Yukawa (Rotation on every level since CH2.1b): Batched, the waves
or Rotation per level by Yukawa's own measured constants per machine class, and make it the default
for sign-off.

## Acceptance (the roadmap's *Done when*; proposal §10 CH2.1 is the parent)
"Auto's choice per level on Yukawa among Rotation, Batched (one plane in and out), Classes and
CH2.1d2's waves (with CH2.1d2b's tolerance and raised degrees) is a function of the degrees, κ, ε and
the machine class (constraint 9), with Yukawa's own crossover, m* and smallest degree of the waves,
each measured per machine class on both measures (the M2L per pair at 1–64 columns per offset, and
the FMM's per-level times of every method), on Kathleen (AVX-512, AVX2) and locust (NEON); a level
whose waves are raised above its degree taken only where its measured time beats the level's other
M2L; the FMM's errors (within ε and 1.1× Rotation's, or each miss named) and times against Rotation
alone on CH2.1b's 114 cases and the constant density's worst cases (CH2.3d2's trees) under the
defaults; real and complex k unchanged bit for bit." Also (CH2.1d3's): the raised waves' cost and
CH2.1d2b's named misses weighed here; the waves' halving decided from their share of the evaluation
where Auto takes them, a task of its own if adopted.

## Read first
- `tetraleaf-validate/results/helmholtz-ch3-2d.md` (d_b by end-to-end sweeps), `helmholtz-ch4-0.md` §1–§3
  (m* from the pair fit a/c + b and the level margins), `helmholtz-ch6-2h.md` §1–§2 (d_pw from the FMM's
  per-level times), `helmholtz-ch2-1d2.md`, `helmholtz-ch2-1d2b.md` (Yukawa's waves, the nine named
  misses, the raised degrees from the term's ε_l).
- `tetraleaf-exec/src/helmholtz/operator.rs`: `auto_batched_max_degree`, `auto_plane_wave_min_degree`,
  `auto_batched_min_columns`, `AUTO_PLANE_WAVE_MAX_IM_KAPPA`, `wave_levels`, `auto_takes_plane_waves`,
  `Kernel::{level_degrees, auto_max_degree, auto_min_columns, auto_plane_wave_min_degree,
  auto_takes_plane_waves}`, `select_tables` (Batched's levels under Auto), `max_degree`,
  `plane_wave_min_degree`; module docs "M2L" and "Yukawa".
- `tetraleaf-exec/src/helmholtz/fmm.rs`: the agreed crossover, d_pw and m* (`build`, ~l. 1300–1330 and
  1555–1565), the V rule's cheapest M2L (~l. 1420), `HelmholtzFmm::{m2l_max_degree,
  m2l_plane_wave_min_degree}`.
- Tests: `tests/helmholtz/dense.rs` (`yukawa_levels_by_the_one_plane_bytes`, the Auto rule per ISA),
  `tests/helmholtz/plane_wave.rs` (`yukawas_levels_with_waves`, `yukawas_levels_by_the_terms_tolerance`,
  Auto's choice per level), `tests/helmholtz_fmm.rs` (`check_auto`, `check_auto_plane_wave`,
  `check_yukawa`: "Auto Rotation's bits", `yukawa_scenarios`, `yukawa_term_scenarios`).
- `tetraleaf-validate/examples/helmholtz_m2l.rs` (real and complex k only), `helmholtz_accuracy`'s
  `--m2l` entries (`auto`, `auto:<d>`, `sweep`, `auto-pw[:e]`, `batched-fused`, `classes`,
  `planewave`), `tools/helmholtz/ch2-1d2-runs.sh` (the 114 cases and the worst stage).

## The rule (as proposed; the constants from the runs)
Yukawa's tables take one plane in and one out whatever the charges (one real vector per charge
column), so its costs are a class of their own beside "one plane" (real k, real charges: one plane in,
two out) and "two planes": Batched is one call L += A M per offset (half the one-plane class's), RCR
works on real rotations and coaxial tables, and the waves stay complex (CH2.1d2: not halved). On
Yukawa, per level l ≥ 2 not pruned:

1. **Waves** where p_l ≥ d_pw^Y(isa), `select` (with CH2.1d2b's ε_l^w) gives a quadrature, Im κ_l <
   5π (`AUTO_PLANE_WAVE_MAX_IM_KAPPA`, as for real k), f64 only, and, where the level's waves are
   raised (p_w > p_l: ε_l^w < 10⁻⁶), the raised condition the runs decide (candidates: never; or p_l ≥
   a degree d_r^Y(isa) above which the waves at p_w beat Rotation at p_l on the levels measured; or the
   time rule's per-box waves against RCR's per-pair cost, CH4.3b1's units, with Yukawa's constants).
2. **Batched** where p_l ≤ d_b^Y(isa) and m̂ ≥ m*^Y(isa, p_l), within the dense budget from the finest
   level up (the levels with waves left out), as for real k.
3. **Rotation** otherwise. Classes stays a named setting unless a level's measurements show it
   fastest (then a question).

The new constants as functions of the ISA alone (`auto_yukawa_batched_max_degree(isa)`,
`auto_yukawa_batched_min_columns(isa, p)`, `auto_yukawa_plane_wave_min_degree(isa)`; the names may
change in the implementation), read where the kernel or the builder reads Yukawa (k's kind, never the
charges: Yukawa's complex charges are two real columns of the same class). The builder agrees them
over the ranks as it agrees the real classes' (min, min, max). The scalar kernel takes NEON's,
unmeasured, as for real k. The M6 takes NEON's (locust's) unmeasured: no timing run on the M6 without
the user's go-ahead.

## Changes
- `tetraleaf-exec/src/helmholtz/operator.rs`: the three Yukawa constants; `level_degrees` (Auto on
  Yukawa no longer Rotation), `wave_levels` (Auto with waves on Yukawa, with the raised condition),
  `auto_takes_plane_waves` (Yukawa admitted), `Kernel::{auto_max_degree, auto_min_columns,
  auto_plane_wave_min_degree}` by kind, `max_degree` and `plane_wave_min_degree` report Yukawa's; the
  module docs ("M2L", "Yukawa").
- `tetraleaf-exec/src/helmholtz/fmm.rs`: the agreement by kind; the V rule's cheapest M2L on Yukawa
  under Auto (Batched to d_b^Y, the waves where predicted, else Rotation; the costs stay the complex
  path's until CH2.1d3b); docs.
- `tetraleaf-exec/CLAUDE.md`: the Yukawa paragraph.
- `tetraleaf-validate/examples/helmholtz_m2l.rs`: Yukawa (`--k 0+κ`, k̂ = iκ̂): Rotation, Dense, Classes
  and Batched (one call per offset) on one-plane tables, each checked against Rotation (Batched
  against Dense) before timing; `--columns` as before. `tetraleaf-validate/CLAUDE.md`.
- `tools/helmholtz/ch2-1d3a-runs.sh` (stages below) and `ch2-1d3a-tables.py` (on
  `tools/helmholtz/common.py`: the pair fit of m*, the per-level best, the rule against it, the
  errors and times against Rotation).
- Report `tetraleaf-validate/results/helmholtz-ch2-1d3a.md`.
- No Laplace path, no `tetraleaf-plan` interface, no dependency, no convention.

## Tests that prove it
- `tests/helmholtz/dense.rs` (`yukawa_auto_by_the_rule`, f64, every ISA the machine runs): on a tree's
  degrees, Auto on Yukawa level by level is Batched (Dense's bits, fused) at p ≤ d_b^Y with m̂ ≥ m*^Y,
  Rotation's bits above, a sparse level (named shapes) Rotation's; a named crossover and m* table;
  the constants' order (d_b^Y < d_pw^Y, m*^Y non-decreasing in p).
- `tests/helmholtz/plane_wave.rs` (`yukawas_auto_levels`): Auto on Yukawa takes waves exactly on the
  rule's levels (degrees, κ, ε by hand, unraised and raised by the decided condition), none in f32,
  none at Im κ_l ≥ 5π, none on pruned levels, none with waves off; `wave_levels_are_the_operators` on
  Yukawa under Auto.
- `tests/helmholtz_fmm.rs`: `check_auto` and `check_auto_plane_wave` on `yukawa_scenarios` and
  `yukawa_term_scenarios` (the FMM against the direct sum, within `PLANE_WAVE_RATIO` of Rotation's
  errors, 2 threads and the one-rank FMM bit for bit, the agreed constants, Auto with every constant
  past every degree Rotation's bits); `check_yukawa`'s "Auto Rotation's bits" becomes the rule's
  levels (the behaviour this task changes; Rotation named keeps its check).
- Real and complex k: every existing Auto test unchanged; `print_the_hashes` the tables' hashes.
- `tetraleaf-validate/tests/helmholtz_accuracy.rs`: `check_yukawa_plane_wave` under the defaults (Auto
  takes some level's waves on W1 at κD = 30, 10⁻⁶; within ε and 1.1× Rotation's).

## Checks
`/verify` (fmt, Clippy default, examples, workspace and `+stable`, docs, `cargo test` and
`--workspace` at opt-level 1, the MPI list at 2 and 4 ranks); `cargo test -p tetraleaf-exec` and
`-p tetraleaf-validate`; `print_the_hashes` in release; `helmholtz_fmm` at one rank at opt-level 0 (its
time against CH2.1d2b's 2,352 s).

## Machine runs
`tools/helmholtz/ch2-1d3a-runs.sh <out> <stage…>`, one rank, release, BLAS threads 1; on Kathleen one
setting per launch for every time a decision reads (CH4.3b2c §6), ABBA; on locust behind a quiet gate
(`nvidia-smi`, `uptime`; another session's work named).
- `pairs` (Kathleen `--isa avx512` and `avx2`, locust `neon`): `helmholtz_m2l --k 0+1 --ps 3,…,20
  --columns c` at c = 1, 2, 4, 8, 16, 32, 64, ascending then descending: Yukawa's per-pair ratios and
  m*^Y's fit (CH4.0 §1's method and margins as first values).
- `levels` (both machines, 1 × all cores; Kathleen also `--p2p avx2`): W1 (`w1:100000`), W3
  (`w3:100000`), W4's cube and clusters at 10⁵, κD = 1, 10, 100, ε = 10⁻³, 10⁻⁶, 10⁻⁸, each with
  `--m2l rotation`, `batched-fused`, `classes` and `planewave` in a launch of its own, `--levels
  --evaluations 2`, real charges, the defaults otherwise (`--pruning default`, the near rules of the
  cost model): each level's fastest method, d_b^Y and d_pw^Y, the raised levels' times; the levels'
  margins at one thread on W1 and the cube (CH4.0 §2).
- `sweep` (both machines): the rule at its first constants, `--m2l auto,sweep` and Auto at named d_pw
  on the same cases: the rule against the per-level best, within 1.10 on every case (CH3.2d's,
  CH4.0's acceptance), or each miss named.
- `accuracy` (Kathleen; errors only): CH2.1b's 114 cases under `--m2l rotation,auto` (W1, W3, W4's four
  distributions at 10⁵, κD 10⁻²–10³, ε 10⁻³, 10⁻⁶, 10⁻⁸; W3 at 10⁶ at 10⁻⁶).
- `time` (Kathleen and locust): the 114 cases' evaluation and build under Auto and Rotation, one
  setting per launch, ABBA.
- `worst` (Kathleen; accuracy): `helmholtz_boxes --m2l defaults` on CH2.3d2's trees (W1 at 10⁵ with 16
  points per leaf, W2 at n = 10⁵ with the cap at 10× and 100×), κD = 3, 30, 100, 300, 1000, the constant
  density, D1's six ε: within ε and the box bound (CH2.3d2's 86.5 ε; the defaults' before).
These decide the constants, the raised condition and the sign-off. Kathleen jobs in `singlenode`
(≤ 6 h each), slow nodes c11b-004 and c11b-013 excluded.

## Constraints and risks
- Constraint 9: every input is k, the level's degree and width, ε and the machine class; the shapes
  (m̂) are integers summed over the ranks, as for real k. Constraint 2: each level runs an existing
  level call (Batched's, PlaneWave's, Rotation's), deterministic and rank-invariant as theirs.
  Constraint 7: the batched tables within the dense budget, the waves within their node budget.
- Constraint 1: no Laplace path (the Helmholtz modules of `tetraleaf-exec`, the harness, `tools/`).
- The wider scope widens the verification set (H6 gate rule): Auto now takes Yukawa's waves by
  default, so the cases the record left to PlaneWave named come back: CH2.1d2b's nine misses above
  1.1× (six near Laplace, two at 10⁻³ with iprec 2, W4's clusters at κD = 1000 and 10⁻⁸), CH2.1d2's
  cube at κD = 300 whose one wave level is its leaf level (κ₃ = 37.5i, outside Auto's 5π bound, so
  Rotation under Auto: checked), and the constant density's worst cases at D1's six ε (the `worst`
  stage). A miss above 1.1× is named with its cause or the condition excludes it.
- Pair and FMM evidence both (H6 gate rule): the constants from the pairs, confirmed by the per-level
  times; the waves' accuracy has both from CH2.1d2 and CH2.1d2b; Auto's errors on the 114 and the worst
  cases.
- Risk: the raised waves (iprec 3 at 28 or 32 where the term tightens ε_l below 10⁻⁶) may lose to
  Rotation at p_l on most levels; the condition then takes few levels, and the halving is moot.
- Risk: Kathleen's run-order drift (one setting per launch, ABBA).

## Pending runs
None yet.

## Open questions
None yet.
