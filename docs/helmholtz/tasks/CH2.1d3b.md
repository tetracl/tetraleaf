# CH2.1d3b Auto's waves on Yukawa

Started 2026-12-03 on `tbetcke/h-ch2-1d3b`. Roadmap: CH2.1d3b, CH2.1d3's second part (split on
2026-12-02), item 15 of the priority list, after CH2.1d3a (merged 2026-12-03, 2d79dff). Proposal: §10
CH2.1 (the parent of CH2.1d); §2 (constraints 1, 2, 7, 9); §5.3 ("Exponential (plane-wave) M2L"), §5.5
(Yukawa, amended at CH2.1d3a), §6.4 (strategy selection). CONVENTIONS §3.15 ("Exponential M2L",
"Yukawa's real form"): read, not changed.

## Goal
Let `HelmholtzM2l::Auto` on Yukawa take CH2.1d2's exponential M2L (at CH2.1d2b's tolerance and raised
degrees) on a level where a cost model per machine class, on the level's agreed V shape and its
quadrature's wave count, puts the waves below the M2L CH2.1d3a's rule runs there (Batched or
Rotation); make it the default for sign-off.

## Acceptance (the roadmap's *Done when*; proposal §10 CH2.1 is the parent)
"Auto takes CH2.1d2's waves (CH2.1d2b's tolerance and raised degrees) on a Yukawa level where a cost
model per machine class, on the level's agreed V shape and the quadrature's wave count
(`Quadrature::wave_count`, which damping cuts), puts them below the level's Batched or Rotation […];
fitted on Kathleen and locust from the FMM's per-level times; the FMM's errors (within ε and 1.1×
Rotation's, or each miss named) and times against CH2.1d3a's Auto on CH2.1b's 114 cases and the
constant density's worst cases (CH2.3d2's trees, D1's six ε). Also CH2.1d3's: CH2.1d2b's named misses
weighed here; the waves' halving (conjugate symmetry) decided from their share of the evaluation where
Auto takes them, a task of its own if adopted." Real and complex k unchanged bit for bit (constraint 1
does not bind there, but nothing of theirs should move).

## Read first
- `tetraleaf-validate/results/helmholtz-ch2-1d3a.md` (§3, the levels; the raised waves at 0.06–14×
  Rotation's level time, fastest on strongly damped levels at κD = 100, slowest on the clusters and at
  κD ≤ 10), `helmholtz-ch2-1d2.md`, `helmholtz-ch2-1d2b.md` (the nine named misses; the κD = 300 leaf
  level at κ₃ = 37.5i, 9.7× Rotation's with both errors 10⁵ below ε), `helmholtz-ch4-3b1.md` (the
  form of `DiagonalCosts`: thread-ns of a whole level call, wall × threads, `ch4-3b1-fit.py`),
  `helmholtz-ch6-2h.md` (D8's degree rule for real and complex k), `helmholtz-ch6-2g.md` §3 (the 5π
  bound's reason: real and complex k).
- `tetraleaf-exec/src/helmholtz/operator.rs`: `wave_levels` (Yukawa returns `None` under Auto),
  `auto_takes_plane_waves` (Kernel's excludes Yukawa), `Kernel::level_degrees` (the time rule's block:
  the template of a decision after the plan on the agreed shape), `LevelShape::batched_columns`,
  `auto_yukawa_batched_*`, `AUTO_PLANE_WAVE_MAX_IM_KAPPA`; `operator_diagonal.rs` (`DiagonalCosts`,
  `DiagonalShape`, `diagonal_costs(isa)`); `fmm.rs` (the builder's `wave_levels` before the plan, the
  agreed costs and shapes, `VCosts`, the V rule's cheapest M2L under Auto).
- `tetraleaf_tables::helmholtz::plane_wave::quadrature::Quadrature::{with_reach, wave_count,
  alpha_counts, fourier_counts}`.
- Tests: `tests/helmholtz/plane_wave.rs` (`yukawas_levels_with_waves`,
  `yukawas_levels_by_the_terms_tolerance`), the unit test `wave_levels_are_the_operators`,
  `tests/helmholtz/diagonal.rs` (`the_time_rule_against_the_waves`: named costs), `tests/helmholtz_fmm.rs`
  (`check_yukawa`, `check_yukawa_auto_levels`, `check_yukawa_term_waves`, `yukawa_scenarios`,
  `yukawa_term_scenarios`, `check_diagonal_auto`'s named costs).
- `tetraleaf-validate/examples/helmholtz_accuracy.rs` (`--m2l` entries; `Case::auto_plane_wave`),
  `tools/helmholtz/tasks/ch2-1d3a-runs.sh` and `ch2-1d3a-tables.py` (the archived levels'
  parsers), archives `~/projects/fmm-archive/{kathleen,locust}/runs/ch2-1d3a/`.

## The rule (as planned; the constants from the fit)
On Yukawa under Auto with waves (`auto_plane_wave`, f64), per level l ≥ 2 not pruned:

1. **Candidates**: the levels PlaneWave's rule gives a quadrature (CH2.1d2b: the precision from the
   level's tolerance ε_l, κ_l in the tables' range), at the raised degree p_w where the rule raises.
   `wave_levels` gives them before the plan (the builder's V rule reads them, as for the diagonal time
   rule: a superset of the operator's levels with waves). No 5π bound on Im κ_l (D8's, from real and
   complex k): CH2.1d2 measured Yukawa's pairs within the stated error on every imaginary-axis domain
   and the FMM within ε there, and the damped levels beyond 5π are where the waves gain most (κD = 100's
   level 2, κ₂ ≈ 8πi: 9–14× Rotation's level time). A question for sign-off, with the runs below
   (`Im κ_l < 5π` as the alternative, measured from the same levels).
2. **The choice** after the plan, in `level_degrees` (on the agreed `LevelShape` and `DiagonalShape`,
   counted whatever the setting): the level keeps the waves where the model's waves level at p_w is
   below the model's level of the M2L CH2.1d3a's rule gives it at p_l (Batched where p_l ≤ d_b^Y and
   m̂ ≥ m*^Y(p_l), else Rotation); else that M2L at p_l (no raise). Ties to Rotation/Batched (the
   unraised level).
3. **The model** (`YukawaWaveCosts` per machine class, thread-ns of a whole level call, wall × threads,
   as `DiagonalCosts`): the waves per box with a V row, a function of p_w and the quadrature's counts
   (W = Σ Nₖ, and if the fit needs them M = Σ (2Fₖ + 1), X = Σ Nₖ (2Fₖ + 1)), the form chosen by the
   fit (candidates a (p+1)³ + b W (p+1) + c W, and with X); Rotation per pair a + b (p+1)³ and Batched per
   pair at the level's m̂, both on Yukawa's one-plane path. The counts from `Quadrature::with_reach` at
   κ_l, the precision and the reach (cheap: no tables). Free and dear named costs for the tests
   (`with_yukawa_wave_costs`, the builder's `yukawa_wave_costs`, agreed over the ranks by all-reduce max
   as `diagonal_costs`).
4. The raise's own cost (M2M, L2L and the leaves at p_w under the raise form) is outside the M2L model;
   the fit's report measures it from the per-level kind times, and the model takes a term for it only if
   it changes a decision on the measured levels.

A function of k, the levels' widths and degrees, ε, the machine class and the agreed shapes (constraint
9); each level runs PlaneWave's, Batched's or Rotation's level call unchanged, so the output stays
deterministic and on P ranks the one-rank FMM's (constraint 2). `with_auto_plane_wave(false)` (the
builder's `auto_plane_wave(false)`) gives CH2.1d3a's rule bit for bit: the "before" of every comparison.

## Changes
- `tetraleaf-exec/src/helmholtz/operator.rs` (and `operator_plane_wave.rs` or a small new private module
  if the model grows): `YukawaWaveCosts`, `YUKAWA_WAVE_COSTS_X86`, `YUKAWA_WAVE_COSTS_NEON`,
  `yukawa_wave_costs(isa)`, the model (`yukawa_waves_beat`, public for the tests), the setter and
  getter; `wave_levels` gives Yukawa's candidates under Auto; `Kernel::auto_takes_plane_waves` admits
  Yukawa; `level_degrees` makes the choice; `HelmholtzOperator::taken_from_waves`-like report of the
  levels the model left to Batched or Rotation (or reuse `from_waves` with a reason); module docs
  ("M2L", "Yukawa").
- `tetraleaf-exec/src/helmholtz/fmm.rs`: the costs agreed and passed; `HelmholtzFmmBuilder::
  yukawa_wave_costs`; the V rule's cheapest M2L under Auto on Yukawa prices the candidates as waves (as
  for real k; a level the model then gives to Batched or Rotation is CH2.1d3c's Also, extended); docs.
- `tetraleaf-exec/CLAUDE.md`: the Yukawa paragraph.
- `tetraleaf-validate`: `helmholtz_accuracy --m2l auto-nopw` (Auto without waves, CH2.1d3a's rule) if
  no entry gives it; per-level wave counts already in `--levels` ("waves"); if the fit needs M and X, a
  column or a small MPI-free listing of the quadrature's counts per (κ, precision); `CLAUDE.md`.
- `tools/helmholtz/tasks/ch2-1d3b-runs.sh` (stages below) and `ch2-1d3b-tables.py` (on `common.py`; reads
  CH2.1d3a's archived levels with its own: the fit, the model against each level's best, the rule's
  choices, the errors and times against CH2.1d3a's Auto, the waves' share).
- Report `tetraleaf-validate/results/helmholtz-ch2-1d3b.md`.
- No Laplace path, no `tetraleaf-plan` interface, no dependency, no convention.

## Tests that prove it
- `tests/helmholtz/plane_wave.rs` (`yukawas_auto_waves_by_the_model`, f64, real and complex charges):
  free wave costs → Auto takes every candidate level (PlaneWave's levels, precisions, degrees and
  translation degrees under the rule); dear → none, CH2.1d3a's levels and degrees; named costs that split
  a two-level tree by hand (the model evaluated by hand on the shape); f32 none; real and complex k's
  levels unchanged; pruned levels none; either order of the setters.
- The unit tests: the model by hand (a level's costs from the constants), monotone in W and in the
  pairs; `wave_levels_are_the_operators` on Yukawa under Auto (the operator's levels within the
  function's).
- `tests/helmholtz_fmm.rs` (`check_yukawa_auto_waves` on `yukawa_term_scenarios` and the cube at κD = 150):
  free costs → the output within `PLANE_WAVE_RATIO` of Rotation's errors and PlaneWave's bits where no
  level runs Batched; dear costs → `auto_plane_wave(false)`'s bits; the machine's costs → against the
  direct sum within the bound, 2 threads and the one-rank FMM bit for bit, the agreed costs on every rank;
  `check_yukawa`'s defaults by the new rule (within `PLANE_WAVE_RATIO` of Rotation).
- `tetraleaf-validate` `tests/helmholtz_accuracy.rs`: `auto-nopw` (if added) Rotation's or CH2.1d3a's
  checksum on a small case.
- Real and complex k: every existing test unchanged; the harness's checksums under Auto against `main`'s
  on a few runs (as CH2.1d3a §6.3).

## Checks
`/verify` (fmt, Clippy default, examples, workspace and `+stable`, docs, `cargo test` and `--workspace` at
opt-level 1, the MPI list at 2 and 4 ranks); `helmholtz_fmm` at one rank at opt-level 0 (against
CH2.1d3a's 2,577 s); `cargo deny` not needed (no manifest change).

## Machine runs
`tools/helmholtz/tasks/ch2-1d3b-runs.sh <out> <stage…>`, one rank, release, BLAS threads 1; on Kathleen one
setting per launch for every time a decision reads, ABBA, slow nodes c11b-004 and c11b-013 excluded,
`singlenode` ≤ 6 h; on locust behind the quiet gate (`GATE=1`).
- `fit` (no new runs): CH2.1d3a's archived `levels`, `levels-large` (Kathleen AVX-512 and AVX2 at 1 × 40,
  locust NEON at 1 × 72): the waves' level thread-time per box with a V row against p_w and the counts,
  Rotation's and Batched's per pair; the constants per class; the model's choice against each level's
  measured best of {waves at p_w, the rule's M2L at p_l}.
- `levels` (both machines, before the constants: named methods only): the damping range the archives
  lack, W1, W3, W4's cube and clusters at 10⁵, κD = 3, 30, 300, ε = 10⁻³, 10⁻⁶, 10⁻⁸, and κD = 1, 10, 100 at
  ε = 10⁻⁴, 10⁻⁵, 10⁻⁷ (other precisions and raise forms), `--m2l rotation`, `batched-fused`,
  `planewave` (no Classes), `--levels --evaluations 2`; the held-out check of a fit on the archives.
- `sweep` (both machines, after the constants): the rule (`auto`) against `auto-nopw` and `planewave` on
  the `levels` cases and the archives' (10⁵ and 10⁶): the rule's evaluation against the per-case best of
  the three, within 1.10 or each miss named.
- `accuracy` (Kathleen; errors): CH2.1b's 114 cases under `--m2l rotation,auto,auto-nopw`: within ε,
  within 1.1× Rotation's or each miss named (CH2.1d2b's nine where the rule takes their levels).
- `time` (Kathleen and locust): the 114 cases under `auto` and `auto-nopw`, one setting per launch, ABBA;
  at 10⁶ where the rule takes waves (W1, W3, the cube, the clusters at κD 10–100, ε 10⁻⁶–10⁻⁸).
- `worst` (Kathleen; accuracy): `helmholtz_boxes --m2l defaults` on CH2.3d2's trees (W1 at 10⁵ with 16
  points per leaf, W2 at n = 10⁵ with the cap at 10× and 100×), κD = 3, 30, 100, 300, 1000, the constant
  density, D1's six ε: within ε and the box bound (the defaults' worst 70.51 ε before).
These decide the constants, the bound on Im κ_l and the sign-off.

## Constraints and risks
- Constraint 9: the inputs are k, the levels' widths and degrees, ε, the machine class and the shapes
  summed over the ranks; the costs agreed (max). Constraint 2: existing level calls only. Constraint 7:
  the waves within their node budget (unchanged). Constraint 1: no Laplace path (the Helmholtz modules of
  `tetraleaf-exec`, the harness, `tools/`).
- The wider scope (H6 gate rule): Auto's default on Yukawa now runs waves where it ran Batched or
  Rotation; the cases the record left out for the waves: CH2.1d2b's nine named misses (iprec 2 where
  ε_l ≥ 10⁻⁶; the 10⁻⁸ clamp; near Laplace), the κD = 300 leaf-level case (9.7×), levels beyond 5π
  (D8's bound for real and complex k), W3 at 10⁶; the `accuracy` and `worst` stages run them, the report
  names each miss.
- Pair evidence and FMM evidence (H6 gate rule): this is a time rule over CH2.1d2/CH2.1d2b's numerics
  (their pairs within the stated error on every domain); the FMM's errors confirm on the 114 and the
  worst cases.
- The worst case the record names (H4 gate rule): the constant density on CH2.3d2's trees at D1's six ε
  (`worst`).
- Risk: few-box levels at full threads (CH2.1d3a §3.1): the model per thread-ns cannot see the split; the
  sweep names the misses. Kathleen's run-order drift (one setting per launch, ABBA).
- Risk: the V rule priced waves at a level the model then gives to Batched or Rotation (CH2.1d3c's Also,
  extended to the waves).

## Pending runs
None. Done last: locust (`/data/ucahtbe/logs/ch2-1d3b/verify.sh`, PID 3497093, at 179752a4; outputs
  `/data/ucahtbe/runs/ch2-1d3b/{sweep-large,time}`): `time` on the 114 cases (done; its 10⁶ sweep is
  done and in the report's §4.2). It decides the report's NEON row of §4.1.

Done: Kathleen 687116 (node-c11a-076: `levels`, AVX-512 and AVX2), 687121 (node-c11a-076: `sweep`,
`sweep-large`, `accuracy`, `time`, `worst`), 687122 (node-c11a-078: `sweep`, `sweep-large` with
`--p2p avx2`); locust `levels` and `sweep`. Cancelled (the V rule's earlier pricings, report §4.3):
687117, 687118 (at f8216424), 687119, 687120 (at b0b4e836), and locust's two verify runs at the same
commits (outputs set aside in `runs/ch2-1d3b-old*`, `old*`).

## As built (departures from the plan above)
- The V rule prices a candidate as the Batched rule's M2L, not as its waves (report §4.3; question 4).
- The wave counts are computed once per (κ_l, precision, reach), on the operator's pool, and cached
  (the operator's build grew 0.014 → 0.178 s on the clusters at κD = 300 before).
- No `auto-nopw` harness entry: on Yukawa `auto` already names the waves off (CH2.1d3a's rule) and
  `auto-pw` is the cost model.
- `check_yukawa`'s library defaults are held to the direct sum's bound only (their tree and near rules
  are the library's, so Rotation's run of `builder` is not their reference); `check_yukawa_auto_waves`
  holds the rule to `PLANE_WAVE_RATIO` of Rotation on the same settings, and adds a split by named costs
  (some candidates kept, some left, on every machine).
- The raise's own cost (translations and leaves at p_w) is not in the model: the sweeps' evaluation
  times include it, and the choice's misses (report §3) are not of that kind.

## Open questions
None. The report's §10, questions 1–4, signed off 2026-12-03: "Q1-4 as recommended" (proposal §5.5
amended).
