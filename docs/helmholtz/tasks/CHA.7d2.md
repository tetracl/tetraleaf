# CHA.7d2 The Helmholtz cost model's constants

Started 2026-12-11 on `tbetcke/h-cha-7d2`. Roadmap: CHA.7d2 "A Helmholtz model whose constants per level follow the
degrees and the M2L chosen there, per machine class, fitted from CHA.7d1's per-(level, kind) timings at one rank per
core" (split from CHA.7d on 2026-12-11; review 2026-12-03, L10). Proposal: no §10 entry (section HA); §2 constraint 1
(Laplace protected: nothing of Laplace's paths changes), constraint 2 (determinism: the model is read, never timed, and
changes no bit), constraint 9 (constants per machine class, `Isa`).

## Goal
A fixed-constant model of a Helmholtz rank's compute per level and kind, Σ_l Σ_k α_{l,k} c_{l,k}, whose constants α
follow each level's degrees and the M2L chosen there, with the constants per machine class fitted on one set of runs
and checked on another, so that CHA.7e can weigh blocks by it.

## Acceptance (roadmap *Done when* of CHA.7d2, with constraint 1)
- The model reproduces each rank's compute as scale-out.md §6.1 measures it (W1 at kD = 100 and 500, ε = 10⁻⁶; Kathleen
  40 × 1 and 2 × 40, locust 72 × 1), with the deviation stated per machine class.
- The Alsos: (a) the matrix families (Batched, Dense) at many ranks per node under `NodeTables::PerNode` (CH8.0d's
  1.14–1.2× and 2.4–3.4× against Rotation and the diagonal form on that level) are weighed by constants measured
  there; (b) a diagonal level's M2L time under `PerNode` holds `NodeBuffer::write`'s barriers: the fit and the measured
  compute are net of them.
- Laplace untouched (no file of its paths changes); every output bit for bit (the model is read only by the harness).

## Read first
- `docs/design/scale-out.md` §6.1 (the measure), §6.3 item 4 (the constants live in tetraleaf-exec, per strategy,
  precision and p; only their ratios move a cut; a wrong constant costs balance, never a bit).
- `tetraleaf-exec/src/cost.rs` (`CostModel`, `CALIBRATIONS`, `calibrated`'s scaling in (p + 1)² / ³ / ⁴),
  `cost/helmholtz.rs` (`VCosts`, `WxCosts` and their forms a + b (p + 1)ⁿ per machine class), `DiagonalCosts`
  (`operator_diagonal.rs`: the time rule's a q² + b q³ per unit), `YukawaM2lCosts` (`operator_yukawa.rs`).
- `HelmholtzFmm::level_counts`, `kind_timings` (CHA.7d1, CHA.7c), `HelmholtzOperator::{m2l_on, degree,
  translation_degree, diagonal_classes, diagonal_shapes, plane_wave_waves, skips}`.
- `tetraleaf-validate/src/helmholtz_accuracy.rs` `RankWork`, `WorkFit`, `Row::work_fit`; the example's `--work`.
- CH8.0d's report §3 (the matrix families per node), its runs script `tools/helmholtz/tasks/ch8-0d-runs.sh`.

## Changes
tetraleaf-exec (`cost/helmholtz.rs` and `helmholtz/fmm.rs`, both Helmholtz's paths; not `cost.rs`), tetraleaf-validate
(`helmholtz_accuracy`, its example), `tools/helmholtz/`. No convention, dependency, pin or `tetraleaf-plan` change.

1. **The model** in `cost/helmholtz.rs`: `HelmholtzCosts`, the constants of one machine class in ns per counted unit at
   one rank per core, f64, complex charges, with q = p + 1 at the level's degree:
   - P2M, L2P per point, P2L per source point, M2P per target point: a + b q² (`WxCosts`' form);
   - M2M, L2L per child: a + b q³ at the larger translation degree of the child's level and its parent's (RCR);
   - P2P per interaction, with gradients; without them the potential share `V_P2P_POTENTIAL_SHARE` (unmeasured, named);
   - M2L by the family that runs on the level: RCR per V pair a + b q³; the diagonal form per box with a V row a q² + b q³
     (S → F and F → R) and per diagonal pair a q² + b q³, its RCR pairs at RCR's; the exponential M2L per box with a V
     row a q_w² + b q_w³ at its degree; Batched and Dense per V pair b q⁴ (Classes takes Dense's, named);
   The forms are the starting point; the fit (below) may add a term where the residuals show one (a per-box term of
   RCR, a per-pair term of the waves), recorded with its reason before the verification runs.
   `HELMHOLTZ_COSTS_X86`, `HELMHOLTZ_COSTS_NEON` and `helmholtz_costs(isa)` (NEON's on NEON, x86's elsewhere, as every
   Helmholtz cost table; AVX2 takes x86's). `LevelCosts { alpha: [f64; 8], m2l_box: f64 }`: a level's constants, M2L
   per V pair in `alpha` and per box with a V row in `m2l_box`, `cost(&LevelCounts) -> f64` in ns.
2. **The FMM**: `HelmholtzFmm::level_costs(&self, costs: &HelmholtzCosts) -> Vec<LevelCosts>`: per level from the
   operator's degrees and `m2l_on`, the diagonal levels' share of diagonal pairs from the agreed `diagonal_shapes` and
   classes, a skipped call (`skips`: pruned levels, M2L off) at 0; no communication, the same on every rank.
   Yukawa (real RCR, real waves) takes the complex path's constants, unmeasured, named in the docs (question 1).
3. **The harness**: `Row::work_model` (per rank the model's compute with the machine class's constants against the
   measured compute net of the barriers, `WorkModel` with `error_max`, both max over mean); `Row::rank_work` gains per
   level the model's constants (`RankWork::model`, filled from `level_costs`); `--work`'s table "Work model" gains the
   columns "deviation, model", "modelled max / mean, model" and "compute net of barriers max s" after the existing ones.
4. **Scripts**: `tools/helmholtz/tasks/cha-7d2-runs.sh` (stages below, as `ch8-0d-runs.sh`), `tools/helmholtz/cha-7d2-fit.py` (reads the fit
   stages' tables "Work per level and kind", "M2L per level" and "Diagonal M2L", fits each class's constants by
   weighted least squares on the per-level times, prints them as Rust and the residuals per level and kind),
   `cha-7d2-tables.py` (the report's tables); all on `tools/helmholtz/common.py`.
5. `tetraleaf-exec/CLAUDE.md`'s Map line for `cost/helmholtz.rs` and its Features line; tetraleaf-validate's
   `check_work` line. No narrative.

## Tests that prove it
- `cost/helmholtz.rs` unit tests: `LevelCosts::cost` is Σ α c with M2L per pair plus per box; each form at hand-made
  degrees (q², q³, q⁴ scaling between two degrees, as `calibrations_scale_with_p`); every constant finite and ≥ 0;
  `helmholtz_costs(Isa::Neon)` NEON's, `Avx2` and `Avx512` x86's.
- `helmholtz_fmm`'s `check_level_counts` extended: `level_costs` has one entry per level, the same on every rank
  (agreed), 0 for the kinds `skips` names (checked on a pruned complex-k case), M2L per box nonzero exactly on the
  levels with waves or the diagonal form, and Σ_l `cost(level_counts)` finite and positive.
- `helmholtz_accuracy`'s `check_work`: `RankWork::model` equals `level_costs` level by level; `Row::work_model`'s
  per-rank compute equals Σ α c recomputed from `rank_work`; the deviation printed at 1, 2, 4 ranks, not asserted.
- Bits: `helmholtz_accuracy`'s checksums unchanged (the model is read after the evaluation); the MPI list at 2 and 4.

## Checks
`/verify` (fmt; Clippy default, workspace all targets, `rustfft` (exec, validate); docs `-D warnings`; `cargo test`
and `--workspace` at opt-level 1; the MPI list at 2 and 4); `cpu` check of validate and bench (CHA.15).

## Machine runs
Every run `helmholtz_accuracy` in release at ε = 10⁻⁶, one thread per rank (`--threads 1`), `--work --levels
--evaluations 3` (the last evaluation's times), the library's defaults (`--m2l auto-pw`, `--near-v cost --near-wx
cost --diagonal auto --diagonal-build interpolated --pruning default`, `--node-tables auto`), one setting per launch,
the BLAS threads at 1, ranks bound to cores (`tools/helmholtz/tasks/cha-7d2-runs.sh`). Kathleen jobs exclude the slow
nodes c11b-004 and c11b-013.

**Fit set** (main's binary suffices: the tables exist since CHA.7d1), Kathleen 40 × 1 (one node, `singlenode`) and
locust 72 × 1:
- W1 at kD = 50, 200 and 1000 (degrees 15 to 241 over the levels; the diagonal form, on NEON also the waves);
- W3 (10⁶ points) at kD = 500 (a volume: about 165 V pairs per box against W1's 45, and more P2P);
- `--m2l batched` and `--m2l dense` on W1 at kD = 100 (CH8.0d: the families on level 4 under `PerNode`; Also (a)).

**Verification set** (the branch's binary with the fitted constants), none of it in the fit:
- Kathleen 40 × 1 (AVX-512): W1 at kD = 100 and 500; `--m2l batched` and `--m2l dense` W1 at kD = 500 (level 6);
- Kathleen 2 × 40 (`test`, 80 ranks): W1 at kD = 100 and 500;
- Kathleen 40 × 1 with `--p2p avx2` (the AVX2 class, x86's constants): W1 at kD = 500;
- locust 72 × 1 (NEON): W1 at kD = 100 and 500; `--m2l batched` and `--m2l dense` W1 at kD = 500.
The M6 takes NEON's constants unmeasured (no timing run on it).

**The reading, set before the runs.** The measure is scale-out.md §6.1's per rank: the measured compute is the rank's
level-call seconds of the last evaluation summed over the levels and kinds, less its diagonal barriers; the modelled
compute Σ_l Σ_k α_{l,k} c_{l,k} with the class's constants. A verification case is **within target** when every rank's
modelled compute lies within 10 % of its measured compute and the modelled max over mean within 0.05 of the measured
(Laplace's constants reached 1.0–10.3 % and 0.05, scale-out.md §6.1 and `CALIBRATIONS`). The report states per class
(AVX-512, AVX2, NEON) the largest deviation over its cases and ranks; a case outside the target is reported with the
levels and kinds that carry the difference and raised as a question, not refitted on the verification data.

## Constraints and risks
- Constraint 1: no file of Laplace's paths changes (`cost.rs`, `fmm.rs`, `pipeline.rs`, …; `cost/helmholtz.rs` is
  Helmholtz's by the crate's rule); Laplace's `CostModel` and its constants untouched. No D9 runs.
- Constraint 2: the model is a fixed table read after the plan; no output reads it in this task (CHA.7e's cut will move
  ownership only, never a bit).
- Calibrations made under another default: none re-opened (no default changes); the model's constants are measured
  under the defaults of 2026-12-11 (`NodeTables::Auto`, CH5.4b2's degree rule): a later default change re-opens them,
  named in the module docs.
- A wider scope: this model is new; its scope is stated (real and complex k, f64, complex charges, one thread per rank,
  ε = 10⁻⁶'s degrees and families); Yukawa, f32 and several threads per rank are named as unmeasured.
- Kathleen's run-order drift (1.09–1.20× the second time in a launch): one case per launch.
- Small levels: at kD = 100 a rank's compute is about 70–130 ms (CH8.0d): its levels' times are ms, measurable;
  the deviation there is part of the statement.

## Pending runs
None.

## Outcome (2026-12-11)
Report `tetraleaf-validate/results/helmholtz-cha-7d2.md`.
- The model as planned, with these forms changed from the plan's starting point, each on the fit set's residuals and
  before any verification run: the translations take a `top` Q³ and a `zero` constant where one or both levels have
  degree 0 (levels 0 and 1 hold no expansion; their translations run at the other level's degree, CH8.3's finding);
  RCR per pair b q³ alone (the defaults run RCR only on a diagonal level's other classes, one degree); the waves per box
  W (a q² + b) and per pair c W (W the waves per direction; Yukawa's form fitted no better on three levels). L2L on
  level 0 is 0 (no parent; `skips` was never asked for it and underflowed).
- **Fit-set additions, before the verification**: the stages `fit-pw-200`, `fit-pw-1000`, `fit-pw3-500` (the diagonal
  form off) for x86's waves and RCR, which no x86 default run ran. Not fitted (report §2.2: their waves on the
  high-frequency levels convert every source box of a rank's V lists, which no count per V box holds; NEON's M2L error
  rose 0.235 → 0.351 with them); they give the x86 waves' ratio to NEON's (2.0). x86's P2L and M2P are `WX_COSTS_X86`'s
  (the near rules converted every W and X pair of the x86 fit set).
- **Weights**: 1 / seconds, as the script's default; 1 / seconds² compared on the fit set and worse on every kind but
  L2L (report §2).
- **The diagnostics added after the first verification launch** (c4989cc9; the same constants): `--work`'s per-(level,
  kind) model columns and the table "Work model per rank". The verification set ran a second time with them; the
  report gives both launches. No constant changed after any verification output was read.
- **Departures from the plan's Changes and Tests**: the model's constants per level live on the row
  (`Row::work_costs`, the same on every rank), not per rank (`RankWork::model`); the column "compute net of barriers
  max s" is "net max s"; `check_work` checks the constants' levels and finiteness and the per-rank Σ α c, not their
  equality with `level_costs` (the harness test holds no FMM; `check_level_counts` checks `level_costs` itself).
- **The reading**: within target on AVX-512 at 40 × 1 in the first launches (5.8 %, 9.2 % per rank; max over mean
  +0.035), per rank within 10 % in the second too (5.3 %, 7.4 %) but its max over mean +0.057–0.065; NEON W1 kD = 500 within in the
  second launch (8.3 %). Outside: 2 × 40 (13–28 %), NEON kD = 100 (25 %), AVX2 (26 %), Batched and Dense (12–44 %).
  The causes per level and kind are in the report's §4; the PR asks questions 1–4, and CHA.7d3 is in the roadmap,
  proposed.
- Checks on the M6 (opt-level 1 where CI uses it): fmt; Clippy default, workspace all targets, `rustfft` (exec, validate);
  docs `-D warnings`; `cpu` check of validate and bench; `cost::helmholtz` unit tests; `helmholtz_fmm` at one rank
  (33 s); `tetraleaf-validate`'s `helmholtz_accuracy` at one rank (94 s); `cargo test --workspace` (1,674 passed, 86
  executables; it includes the default members' `cargo test`); the MPI list at 2 and 4 (34 of 34).
- Self-review by a subagent: one blocking (the workspace tests and the `cpu` check unrecorded: run, above); taken: the
  report's 9.3 → 9.2 %, the fit script's docstring (RCR b q³, the degree it reads), the leaf operators' degree under a
  raise named in `LevelWork`'s docs, the plan's departures recorded; left: the per-rank table's two "M2L" columns
  (the setting and the kind; `common.py` numbers the second).

## Open questions
None open. Signed off 2026-12-11 on PR #329, the user: "Q1-4 as recommended" (CHA.7d3 before CHA.7e with AVX2's class
in it; CHA.7d4 for Yukawa, off the list). The questions as asked:
1. The model as CHA.7e's input with its deviations stated per class, or CHA.7d3 first (question 2)? Recommended:
   CHA.7d3 first, since the `top` translations' error is systematic on the ranks that own the coarse boxes.
2. CHA.7d3 (the forms refitted, new fit stages, a new held-out verification at kD = 300 and 700) before CHA.7e?
3. AVX2: a class of its own (x86's constants with its P2P from a fit stage, in CHA.7d3), or x86's until a machine runs
   AVX2 by default? Recommended: in CHA.7d3.
4. Yukawa: the complex path's constants, unmeasured, until a task measures them (off the list), as planned? Recommended.
