# CHA.7d1 The work counts per level and kind

Started 2026-12-11 on `tbetcke/h-cha-7d1`. Roadmap: CHA.7d "A Helmholtz cost model per level and kind" (split from
CHA.7 on 2026-12-10; review 2026-12-03, L10), split here into CHA.7d1 (this task: the counts, the near rules' costs
beside `cost.rs`, the harness's per-rank table and per-run fit) and CHA.7d2 (the model's constants per level from the
degrees and the M2L, fitted and verified on Kathleen and locust). Proposal: no §10 entry (section HA); §2
constraint 1 (Laplace protected: `cost.rs` is one of Laplace's paths), constraint 2 (determinism: the counts change no
bit), constraint 9 (the machine class's constants).

## Goal
One counting function of the work per (level, kind) for both FMMs, read by the Helmholtz FMM and its harness, with the
near rules' cost constants beside Laplace's cost model and the measurement that CHA.7d2's fit needs in the harness.

## Acceptance (roadmap *Done when* of CHA.7d1, with constraint 1)
- `cost::work_counts` by level: one row visitor of the plan's views serves Laplace's blocks (the second cut's weights,
  the same counts and so the same bits) and a new count per level; on every rank the levels' counts sum to the
  blocks' and the rest's, in both M2L units.
- `HelmholtzFmm::level_counts` gives this rank's counts per level and kind from the same function; its P2P, P2L and
  M2P equal `near_interactions` and `far_interactions` level by level; its leaf kinds (P2M, L2P, P2P, M2P) summed over
  the ranks equal the one-rank FMM's.
- The near rules' `VCosts`, `WxCosts`, their constants and crossovers moved from `helmholtz/costs.rs` to
  `cost/helmholtz.rs` (a submodule of `cost`), text unchanged but the imports; every public path the same
  (re-exported from `helmholtz` and `helmholtz::fmm` as today).
- `helmholtz_accuracy` reports per rank the counts and the level calls' times per (level, kind), and the per-run fit
  (scale-out.md §6.1's: per (level, kind) the time summed over the ranks over the count summed over the ranks), with
  the fit's largest deviation from a rank's measured compute and both max over mean; at one rank the fit reproduces
  the measured compute to rounding.
- Laplace bit for bit (`mpi_exec` at 2, 4 and 8 ranks, its **work-weighted cut** scenario among them); no D9 runs
  (question 2, the user).

## Read first
- Review `docs/reviews/2026-12-03-H2.md` L10, checked against the tree on 2026-12-11: still two systems, Laplace's
  `cost::CostModel` (eight α, `cost.rs` 805 lines) and the Helmholtz near rules' `VCosts`, `WxCosts` (moved to
  `helmholtz/costs.rs` at CHA.7a1) with `DiagonalCosts` and `YukawaM2lCosts` in the operator; the Helmholtz FMM still
  has no work cut and counts its near and far interactions with its own loops (`helmholtz/fmm.rs`
  `near_interactions`, `far_interactions`, the same sums as `cost::work_counts_in`'s leaf rows).
- `docs/design/scale-out.md` §6.1 (the measure: per rank Σ_k α_k c_k against the rank's summed kind times, one thread
  per rank, α_k = Σ_ranks time over Σ_ranks count) and §6.3.
- `tetraleaf-validate/src/scaling.rs` `ModelFit`, `PathTimes::fit` (Laplace's per-run fit).
- `HelmholtzFmm::kind_timings` (CHA.7c; per level and kind, `KindTime::levels`), `HelmholtzOperator::skips` (pruned
  levels and M2L left out, untimed).

## Changes
tetraleaf-exec, tetraleaf-validate. No convention, dependency, pin or `tetraleaf-plan` change.

1. **`cost.rs` (Laplace's path)**: `work_counts_in`'s loop over the plan's views becomes a private visitor
   `visit_rows(plan, sources, targets, f(level, key, kind, count))`, emitting the same counts in the same order;
   `work_counts_in` adds them by block as today (M2L in its unit); a new `pub fn level_counts(plan, sources, targets)
   -> Vec<LevelCounts>` adds them by level, `LevelCounts { kinds: KindCounts` (M2L in V pairs)`, v_boxes: u64 }` (the
   boxes with a V row, `M2lUnit::Boxes`' count), so one count serves the pair families, the waves and the diagonal
   form. `CostModel`, `block_weights`, `leaf_point_counts` untouched.
2. **The move**: `helmholtz/costs.rs` → `cost/helmholtz.rs` (`pub(crate) mod helmholtz;` in `cost.rs`, the file not
   moved), its `use super::{…}` → `use crate::helmholtz::{…}`, its module doc's first line naming its new place;
   `helmholtz/mod.rs` drops `mod costs;`, `helmholtz/fmm.rs`'s `pub use super::costs::{…}` →
   `pub use crate::cost::helmholtz::{…}`. Checked by `git diff -M` (a rename, only the import and doc lines changed)
   and rustdoc's item list the same.
3. **The Helmholtz FMM**: `HelmholtzFmm::level_counts() -> Vec<LevelCounts>` (this rank, the plan's levels, the
   ghost leaves' sources from the source exchange, no communication), documented as the plan's work: a pruned level's
   skipped calls are counted (the model weighs them by `skips`, CHA.7d2). `near_interactions` and
   `far_interactions` stay (public, the near rules' reports) and become the oracle of the new count.
4. **The harness** (`helmholtz_accuracy`): new `Row` field `rank_work: Vec<RankWork>` after the existing ones (per
   rank: per level the nine counts and the eight kinds' seconds of the last evaluation; all-gathered, fixed size per
   rank); `Row::work_fit()` (per (level, kind) α in ns per unit, M2L per V pair; the largest relative deviation over
   the ranks of Σ α c from the rank's summed level-call seconds; measured and fitted max over mean); example option
   `--work`: a table "Work per level and kind" (per run, level, kind: count summed, seconds summed, α, and M2L's V
   boxes) and a table "Work model" (per run: ranks × threads, the fit's deviation, both max over mean). `Case`
   unchanged (always collected; the tables only with `--work`).
5. `tetraleaf-exec/CLAUDE.md`: the Map's `cost` line names `cost/helmholtz.rs`; `helmholtz`'s line drops `costs.rs`.
   `tetraleaf-validate`'s example docs name `--work`. No narrative.
6. Roadmap: CHA.7d split into CHA.7d1 and CHA.7d2 (CHA.7d2 *Needs* CHA.7d1; CHA.7e *Needs* CHA.7d2).

## Tests that prove it
- `mpi_exec`'s **work-weighted cut** (Laplace, the second cut off and on bit for bit, at 1, 2, 4, 8 ranks): adds on
  every rank Σ_level `level_counts` = `work_counts_in(…, Pairs).total()` kind by kind, and Σ_level `v_boxes` =
  `work_counts_in(…, Boxes).total()`'s M2L; fails on every rank or none (agreed). Its outputs bit for bit as before.
- `helmholtz_fmm`'s new `check_level_counts` (the core executable; W1-like sphere at kD = 30 and the cube, 8 points
  per leaf, default builder): per level P2P = `near_interactions`, [P2L, M2P] = `far_interactions`; M2L = Σ V row
  lengths, `v_boxes` = rows with a V entry; Σ P2M = the rank's source points, Σ L2P = its target points; on P ranks
  P2M, L2P, P2P and M2P summed over the ranks equal the one-rank FMM's level by level. Under a mutation (the visitor
  dropping the ghost leaves' sources) it fails.
- `helmholtz_accuracy`'s new `check_work` (W1 at about 3,000 points): `rank_work`'s seconds equal `kind_timings`' per
  level and kind, its counts `level_counts`'; at one rank the fit's deviation ≤ 1e-12; the tables print with every
  column. Multi-rank form by hand at 4 ranks (the M6), deviation printed, not asserted.
- The move: `git diff -M main` a rename at ≥ 95 % similarity, only `use` and the first doc line changed; `cargo doc`
  item list of `helmholtz` and `helmholtz::fmm` the same before and after (rustdoc's `all.html` diffed).

## Checks
`/verify` (fmt; Clippy default, workspace all targets; docs `-D warnings`; `cargo test` and `--workspace` at
opt-level 1; the MPI list at 2 and 4); `mpi_exec` at 8 ranks by hand; tetraleaf-validate's tests; `--features
rustfft` Clippy (exec, validate) since the harness changes.

## Machine runs
None for acceptance. A smoke run of `helmholtz_accuracy --work` at 4 ranks on the M6 (not a timing; its numbers are
not taken).

## Constraints and risks
- Constraint 1: `cost.rs` is Laplace's path. The change is build-time only (the second cut's counts, never an
  evaluation), integer counts in the same order, so the weights are the same bits; the evaluation code is untouched,
  hence no D9 runs (question 2, the user), as at CHA.7b's `exchange_traffic` move.
- Under `NodeTables::PerNode` a diagonal level's M2L call includes `NodeBuffer::write`'s barriers (CH8.0c2a): a rank's
  M2L time there holds waiting. CHA.7d2's fit names it (the harness's "barriers s" column) and fits on the times net of
  it, or names the levels it leaves out.
- The count of `Global` boxes' rows is per rank (replicated), as Laplace's; only the leaf kinds are rank-invariant.

## Pending runs
None.

## Outcome (2026-12-11)
- Done as planned, with three departures, none of them in what the change does: (a) `Fmm::level_counts` added to
  Laplace's `Fmm` (four lines, a report method like `kind_counts`), which `mpi_exec`'s checks read; (b) the move is a
  rename at 92 % similarity, not ≥ 95 %: besides the `use` line every intra-doc link target changed from `super::…` to
  `crate::helmholtz::…` (eight lines) and the module doc's last three lines name the new place; (c) the Laplace sums are
  checked on the work-weighted cut's scenario at 2, 4 and 8 ranks (it returns at one rank, nothing to cut), and
  `v_boxes` against the V rows per level in `check_plane_wave` (agreed over the ranks), not as Σ against
  `work_counts_in(…, Boxes)` (no public accessor of a rank's blocks).
- The move: `git diff -M` a rename, only the paths and the module doc changed; rustdoc's `all.html` of tetraleaf-exec on
  `main` and on the branch differ by the two new items alone (`cost::level_counts`, `cost::LevelCounts`): every moved
  item keeps its public path.
- Mutation: the visitor's P2P count lowered by one source per leaf fails `check_level_counts` (level 3 of the sphere,
  P2P 83,752 against `near_interactions`' 84,752); reverted.
- The harness: `check_work` at 1, 2 and 4 ranks (opt-level 1, the M6): at one rank the fit's deviation 0 and 1.1e-16
  (boxes, pairs); at 2 and 4 ranks printed, not asserted. `helmholtz_accuracy --work` at 4 × 1 (W1, kD = 30, 10⁻⁶,
  release; a smoke run, its numbers not taken): both tables, counts and times on the same levels.
- Debug times at one rank, opt-level 0 (the M6, load 2–3): `helmholtz_fmm` 290 s (281.6 s at CHA.7b), `mpi_exec` 175 s,
  `helmholtz_accuracy` 757 s, `main`'s 757 s back to back (tetraleaf-validate's CLAUDE.md updated from CH2.2b3b's 385 s).
- Self-review by a subagent: nothing blocking; taken: `check_work` asserts the one-rank deviation itself, its doc comment
  back in place, the plane-wave assertions agreed, a debug assertion on the levels in `rank_work`; the departures above
  recorded.


## Open questions
None open. Taken at the plan (the user, 2026-12-11):
1. The split into CHA.7d1 (this plan) and CHA.7d2 (the model, the runs on Kathleen 40 × 1, 2 × 40 and locust 72 × 1,
   W1 at kD = 100 and 500, 10⁻⁶; the Also on the matrix families per node): "d1/d2 as proposed (Recommended)".
2. `cost.rs` touched (Laplace's path) by the visitor; bits checked by `mpi_exec`: "No D9 runs (Recommended)".
3. The near rules' costs to `cost/helmholtz.rs` (a submodule of `cost`, `cost.rs` not moved), public paths unchanged:
   "cost/helmholtz.rs (Recommended)".
