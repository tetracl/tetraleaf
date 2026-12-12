# CHA.7e1 The shared cut steps; the Helmholtz counts before the routes

Started 2026-12-11 on `tbetcke/h-cha-7e1` (CHA.7e split here into CHA.7e1 and CHA.7e2, the user: "e1/e2 as proposed
(Recommended)"). Roadmap: "CHA.7e The work-weighted cut in the Helmholtz build" (split from
CHA.7 on 2026-12-10, the user: "b–f as proposed (Recommended)"; *Needs* CHA.7d2, CHA.7d3, both ticked). Proposal: no §10
entry (section HA); §2 constraint 1 (Laplace protected: `fmm.rs`, `pipeline.rs` and `cost.rs` are Laplace's paths),
constraint 2 (rank invariance: the cut moves owners, never a bit), constraint 9 (the machine class's constants, agreed);
§6.6 (the distributed path). Design: `docs/design/scale-out.md` §6 (S3, the work-weighted cut: §6.3 the design, §6.4 why
no bit changes and the default).

## Goal
CHA.7e (the whole): the Helmholtz build cuts its blocks by the modelled cost of CHA.7d's model per level and kind before
any point moves, through the steps it shares with Laplace's build, with every output the one-rank FMM's bits. CHA.7e1
(this task): those shared steps, with Laplace's build on them and the Helmholtz build reordered onto them, no cut yet.

## Acceptance
CHA.7e's roadmap *Done when*, verbatim: "Laplace bit for bit and within D9; every Helmholtz output bit for bit the
one-rank FMM's at 1–4 ranks (CI) and invariant at 80 against 40, 20, 10 ranks on Kathleen; the busiest rank's modelled
and measured compute against the cut by points (W1, kD = 500); a default proposed; what CH8.1 still has to add listed."

CHA.7e1's (the roadmap after the split): Laplace bit for bit (the MPI list at 2, 4, 8, `invariance`, checksums against
`main`), no D9 runs (the user, 2026-12-11: "No D9 runs (Recommended)"); every Helmholtz output bit for bit `main`'s and
the one-rank FMM's (the Helmholtz executables at 1, 2, 4, 6 ranks, the harness's checksums against `main`).

## The tree as it is (main at 070bc3f8)
- Laplace (`fmm.rs`, `FmmBuilder::build`, steps 4–6): the octree cut by points; `Plan::new`; with the near rule the
  counts before the points move (`cost::leaf_point_counts`, one all-to-all-v of counted keys) and the plan again
  (`near_plan`); the second cut (`cost::block_weights`: a `SourceExchange` for the ghost leaves' counts, `work_counts_in`
  per block, `CostModel::cost`; `Octree::repartition` with `WORK_CUT_MIN_GAIN`), and where it moved blocks the plan and
  the near plan again on the recut; then `Points::route` on the final plan's index.
- Helmholtz (`helmholtz/fmm.rs`'s `build`, the steps of `helmholtz/fmm/build.rs`): the octree (`tree`, with the leaf
  rule) and its `BoxIndex`; the points routed **before** the plan (`routes`); `levels` (the largest leaf from the
  routed source counts), `near_prices` (`LeafCounts::exchange_with_boxes` from the routed counts), `first_plan`,
  `plan_shapes` (occupied levels and buffers from the routed counts), the operator, `yukawa_chosen`, the tables,
  `replan_after`. Every read of the routed points before the evaluator is a leaf count, so the counts by
  `leaf_point_counts` (the same values per local leaf) can replace them and the routes can follow the plan, as in
  Laplace's build.
- The model: `HelmholtzCosts::level_costs(&[LevelWork])` per level from the degrees and the M2L that runs there;
  `HelmholtzFmm::level_costs` reads the built operator (`m2l_on`, `diagonal_classes`, `untimed`). Before the tables the
  unbuilt operator gives `planned_m2l()` (the same choice, CH2.1d3c2) from agreed inputs only, so the level costs are
  the same on every rank and for every cut.

## Split (signed off at the plan, 2026-12-11: "e1/e2 as proposed (Recommended)")
One PR would hold a Laplace refactor under constraint 1, a reorder of the Helmholtz build, a new setting with its
model and two machines' runs with a default for sign-off. Proposed:

- **CHA.7e1 The shared cut steps; the Helmholtz counts before the routes.** In `pipeline`: the counts before the points
  move, the plan, the second cut and its plan, behind a crate-private trait that both builders implement (the plan of
  an octree from the leaf counts; the block weights of a plan). `FmmBuilder::build` on it, every Laplace output bit for
  bit and the same collectives in the same order. The Helmholtz build reordered onto it: the counts by
  `leaf_point_counts` before the routes, the plan on the octree before the points move, the routes on the final plan's
  index; no cut yet (the trait's weights unused by Helmholtz until CHA.7e2). *Done when:* Laplace bit for bit (the MPI
  list at 2, 4, 8; `invariance`); every Helmholtz output bit for bit `main`'s (the four executables and `helmholtz_node`
  at 1, 2, 4, 6 ranks); the build timings' steps named as before or the change listed. *Machines:* none.
- **CHA.7e2 `HelmholtzFmmBuilder::work_cut` with CHA.7d's model.** The block weights Σ_l Σ_k α_{l,k} c_{l,k} per block
  (a block-and-level visitor of `cost::visit_rows`, the level costs from the unbuilt operator's `planned_m2l` and the
  machine class's `HelmholtzCosts`, agreed), `Octree::repartition` with Laplace's least gain, the plan and its rules on
  the recut octree; `HelmholtzFmm::work_cut`, `recut`, a `cut` build timing. *Done when:* the rest of CHA.7e's *Done
  when*. *Machines:* Kathleen, locust. *Sign-off:* the default.

The rest of this plan is CHA.7e1's in full and CHA.7e2's in outline; CHA.7e2 gets its own record when it starts.

## CHA.7e1

### Read first
`fmm.rs` `FmmBuilder::build` (steps 4–6, `near_plan`), `cost.rs` (`leaf_point_counts`, `block_weights`, `visit_rows`),
`pipeline.rs` (`octree`, `Points::route`), `helmholtz/fmm.rs` `build`, `helmholtz/fmm/build.rs` (`tree`, `routes`,
`levels`, `near_prices`, `first_plan`, `plan_shapes`, `yukawa_chosen`), `tetraleaf-plan`'s `LeafCounts::exchange_with_boxes`
(its counts' contract: one per local leaf of the index).

### Changes
As planned, with the departures marked (D1–D4, listed again under "Results").
- `pipeline.rs`: `PointCounts` (the counts by key before the points move, `cost::leaf_point_counts` once per
  octree, kept until `forget`), the crate-private trait `CutPlan` (`plan`: the plan of an octree, reading the counts
  through `PointCounts` only where it needs them, so Laplace without the near rule and the cut computes none;
  `block_weights`: the weights of a plan's own blocks), and `cut_plan`, which runs Laplace's sequence (the plan,
  where the cut is on the counts, the weights and `Octree::repartition`, and where it moved blocks the counts
  forgotten and the plan again on the recut) and returns the octree, the plan, `recut` and the plan's and the
  cut's times. It names no operator, strategy, cost model or device.
- `fmm.rs`: `FmmBuilder::build` calls `cut_plan` with `LaplacePlan` (the near rule's crossovers and the cost model);
  `Plan::new`, `near_plan` and `cost::block_weights` behind the trait unchanged, the same collectives in the same
  order.
- `cost.rs`: `leaf_point_counts` takes the `BoxIndex` in place of the `Plan` (D1: the Helmholtz build counts before
  its first plan exists; Laplace passes `plan.index()`, the same index).
- `helmholtz/fmm.rs`, `helmholtz/fmm/build.rs`: `tree` returns the keys and the octree (the index is built in the
  plan step); `HelmholtzPlan` implements `CutPlan`: the index, the counts, on its first call `levels`, `box_counts`
  (`LeafCounts::exchange_with_boxes` where the empty-box or near rules need it) and `near_prices`, on a later call
  (a recut, CHA.7e2) the levels and crossovers kept and the box counts again; then `first_plan`. `levels`,
  `box_counts`, `plan_shapes` and `yukawa_chosen` read the counts in place of `Points`. `routes` runs right after
  the plan step, on the final plan's index (D2: not after `replan_after`; nothing between reads the routed points,
  and the order of the steps after the plan is unchanged). `HelmholtzPlan::block_weights` is `unreachable!` (D3:
  the plan said "no placeholder body"; a trait method needs a body, the build passes no least gain so nothing
  calls it, and CHA.7e2 replaces it).
- Build timings (D4): `octree` no longer holds the box index, `counts` holds the index, the counted keys'
  all-to-all-v, the largest leaf, the box counts' exchange and the crossovers, `plan` the plan with its rules,
  `routes` the same work after the plan. Field names unchanged; `counts` takes the whole step but the plan's own
  time, so the fields still cover the build. Laplace's `FmmBuildTimings`: `plan` still holds the cost model and the
  crossovers (timed apart and added, after the self-review), `cut` is exactly zero without the cut (before, the
  elapsed time of a skipped branch).
- Docs: the module docs of `fmm`, `pipeline`, `helmholtz::fmm` ("Build") and `build.rs`'s step list,
  `tetraleaf-exec/CLAUDE.md` (the map line of `pipeline.rs`).
- No public item added or removed, no convention, no dependency, no `tetraleaf-plan` interface change.

### Tests that prove it
- Laplace: `mpi_exec` (its **work-weighted cut**, **near rule** and every scenario: the one-rank FMM bit for bit) at
  2, 4 and 8 ranks; `invariance` and `mpi_threading` at 2 and 4; `multi_rank` (ignored) at 2, 4, 8 in release.
  Bit for bit `main`'s across the branch: `mpi_exec`'s outputs are compared with the one-rank FMM, not with `main`, so
  one more check: the `scaling` example's checksums (or `basic_evaluation`'s) on `main` and on the branch at 1, 2, 4
  ranks, equal (the cut and the near plan the same partition and plan).
- Helmholtz: the four executables and `helmholtz_node` at 1, 2, 4 ranks (CI's list) and 6 on the M6: every
  check compares the one-rank FMM bit for bit. Across the branch: `helmholtz_accuracy`'s checksums on `main` and the
  branch, W1 small N, the defaults and `default_builder`'s settings, at 1, 2, 4 ranks, equal.
- Mutation: the Helmholtz counts taken from the wrong set (targets for sources) fails `check_level_counts` or the
  near rules' checks (a deliberate break, reverted).

Run as planned but for D5 and D6 ("Results").

### Checks
`/verify`, all on the M6, the tests at opt-level 1 (`CARGO_TARGET_DIR=target/opt1`):

| command | result |
| --- | --- |
| `cargo fmt --all -- --check` | passed |
| `cargo clippy -- -D warnings`, `--examples`, `--workspace --all-targets` | passed |
| `cargo clippy -p tetraleaf-exec -p tetraleaf-validate --all-targets --features rustfft -- -D warnings` | passed |
| `cargo doc --no-deps`, and with `RUSTDOCFLAGS="-D warnings"` | passed |
| `cargo check` validate and bench `--features cpu`, exec `--features cuda` | passed |
| `RUST_MIN_STACK=8388608 cargo test` | 1,631 passed, 0 failed |
| `RUST_MIN_STACK=8388608 cargo test --workspace` | 1,675 passed, 0 failed |
| `run-mpi-tests.sh run <list> 2 4` | the 17 executables and examples at 2 and 4: 34 of 34 runs passed |
| `mpi_exec` at 8, Helmholtz executables at 1 and 6 (by hand) | passed |
| `multi_rank` (ignored, release) at 2, 4, 8 | see "Pending runs" |
| debug test time | no test executable added to: none to time |
| D9 | not run (the user at the plan) |

Private docs (`--document-private-items`) give 5 errors, all also on `main` (`batched.rs`, `operator_phi.rs`,
`operator_diagonal.rs`), none in the files changed.

### Machine runs
None for CHA.7e1 (build-time only; no D9 runs, the user at the plan, 2026-12-11: "No D9 runs (Recommended)").

### Constraints and risks
- Constraint 1: `fmm.rs` and `pipeline.rs` change at build time only; no evaluation code, no table, no layout moves.
  The cut's collectives (the counted keys' all-to-all-v, the source exchange's build, the repartition) run in the same
  order with the same inputs, so the partition and the plan are the same and so every bit. D9's spread is a timing
  of evaluation; not run (the user at the plan).
- Constraint 2: the Helmholtz counts by key are the routed counts per local leaf (both count the points whose key
  falls in the leaf); the plan and every rule read the same values, so the same plan.
- Risk: a Helmholtz step reading a routed quantity other than a count (the coordinates, the radii) before the
  evaluator. Checked above: none before `HelmholtzOperator::unbuilt`, which takes the domain and the largest leaf;
  `with_node_signatures` reads the final plan, not the points.

### Results (2026-12-12, the M6, `tbetcke/h-cha-7e1` at ed138ec2)
Self-review (a subagent, the plan, proposal §2, the branch): no blocking finding; seven notes, of which the timings'
gaps (Laplace's cost model out of `plan`, Helmholtz's span after the plan step in no field) and a doc of
`PointCounts`' keys were fixed, then `cargo test -p tetraleaf-exec` at opt-level 1 (272 passed) and `mpi_exec`,
`invariance`, `helmholtz_fmm`, `helmholtz_near` at 2 ranks passed again; the rest are listed here.
Raw outputs: `~/projects/fmm-archive/m6/cha-7e1/` (outside the repository).

**Laplace bit for bit `main`'s.**
- A probe test (scratch, not committed; `probe/zz_cut_probe.rs` in the archive) in place of the `scaling` example's
  checksums (D5: the probe prints what the plan asked the checksums to stand for, the partition per rank and `recut`
  beside the outputs' hash, so a cut that moved other blocks would show even with equal outputs). 24,000 points,
  near rule off and by the cost model, the cut off and on, 1, 2 and 4 ranks: the 28 lines (per rank: `recut`,
  leaves, points owned, the outputs' hash and the hash over ranks) are the same on `main` (070bc3f8) and the
  branch. The cut moved blocks in 3 of the 6 multi-rank cases (`recut true`), so the recut path ran.
- `mpi_exec` (every scenario, the work-weighted cut and the near rule included, against the one-rank FMM) at 2, 4
  (`run-mpi-tests.sh`) and 8 (by hand): passed. `invariance` and `mpi_threading` at 2 and 4: passed.
- `multi_rank` (ignored, release) at 2, 4, 8: see "Pending runs" (the first attempt stopped by its 30-minute
  external timeout at 57, 47 and 42 of 70 rows, every row run with 0 values differing from one rank, no failure).

**Helmholtz bit for bit.**
- The four executables and `helmholtz_node`: at 2 and 4 (`run-mpi-tests.sh`, with the rest of the list: 34 of 34 runs passed),
  `helmholtz_fmm` at 1 and 6, the others at 6 (by hand): passed. Every check compares the one-rank FMM bit for bit.
- Against `main`: `tools/helmholtz/cha-7a2-runs.sh` (`helmholtz_accuracy`'s checksums; CHA.7a2's stages real,
  rules, after, yukawa, complex, complex300, w2, w3) on `main` and the branch at 1 and 2 ranks: 16 of 16 outputs
  equal, 1,280 rows, 20,240 cells; the V rule's second plan ran in 24 cells and Yukawa's Chosen replan in 216 M2L
  cells, so both replan paths are covered. 4 ranks not run (D6: the script reads `hw.perflevel0.physicalcpu`, 2
  on the M6, and stops for lack of slots at 4, as at CHA.7a2); the 4-rank bits are the MPI list's.
- Mutation (reverted): the Helmholtz plan step given the targets' counts as the sources' fails `helmholtz_fmm` and
  `helmholtz_near` at 2 ranks ("a leaf has 18 source points, more than max_leaf_points = 17": the largest leaf,
  and with it the buffers, from the wrong counts).

**Build timings** (D4 above): the fields keep their names. What moved between them is listed under "Changes".

**Departures from the plan.**
- D1: `cost::leaf_point_counts` takes a `BoxIndex`, not "unchanged but visibility".
- D2: the routes right after the plan step, not after `replan_after`.
- D3: `HelmholtzPlan::block_weights` is `unreachable!` (never called with the cut off), not absent.
- D4: the build timings' contents moved as listed.
- The Helmholtz build now counts by key on every build, before `Redistribution::with_index`: a point outside the
  octree would panic in `leaf_point_counts`' `owner_rank` where `with_index` returned an agreed `InvalidKey`. Not
  reachable (`pipeline::domain` keeps only points strictly inside the domain; Laplace has counted this way since
  Phase 6). Errors of `levels` and `near_prices` can now come before a routes error; all are agreed.
- D5: a probe of partitions, `recut` and output hashes in place of the `scaling` example's checksums.
- D6: the Helmholtz checksums against `main` at 1 and 2 ranks, not 4.

## CHA.7e2 (outline)
- Weights: per own block Σ_l LevelCosts_l.cost(counts of the block on level l) (+ the per-call term once per rank: not
  a block's, left out of the weights and stated), from a visitor by block and level on the first plan with the ghost
  leaves' counts (the `SourceExchange` build of `block_weights`).
- Where: after the first plan and the unbuilt operator's `planned_m2l` (agreed inputs), before `yukawa_chosen`, the
  tables and the routes; where the cut moved blocks, `near_prices`' counts exchange, `first_plan` and `plan_shapes`
  again on the recut (the crossovers and levels are agreed sums, the same for every cut), the operator's per-rank
  buffers from the recut plan.
- Tests: `check_work_cut` (the core family; off and on bit for bit, the one-rank FMM, `recut` on a skewed case at 2–4
  ranks), `invariance`-style checksums in the harness.
- Runs: Kathleen 2 × 40 W1 kD = 500 (`helmholtz_accuracy --work`, the cut off and on, one setting per launch): the
  busiest rank's modelled and measured compute; invariance at 80 against 40, 20, 10 (checksums); locust 72 × 1 the
  same pair. The default proposed (on at several ranks, as Laplace's, if the busiest rank gains).
- What CH8.1 still has to add: listed in its report.

## Pending runs
- The M6, by hand: `multi_rank` (ignored, release) at 2 and 8 ranks under a 4,800 s timeout
  (`hand2.sh` in the archive), rerun after the first attempt's 30-minute limit. Decides: the C5.1 host gate's 70
  rows bit for bit one rank's on the branch. 4 ranks not rerun unless 2 or 8 shows a difference.

## Open questions
None open. At the plan (the user, 2026-12-11): 1. the split, "e1/e2 as proposed (Recommended)"; 2. "No D9 runs
(Recommended)".
