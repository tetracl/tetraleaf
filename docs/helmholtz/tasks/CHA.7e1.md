# CHA.7e1 The shared cut steps; the Helmholtz counts before the routes

Started 2026-12-11 on `tbetcke/h-cha-7e1` (CHA.7e split here into CHA.7e1 and CHA.7e2, the user: "e1/e2 as proposed
(Recommended)"). Roadmap: "CHA.7e The work-weighted cut in the Helmholtz build" (split from
CHA.7 on 2026-12-10, the user: "b–f as proposed (Recommended)"; *Needs* CHA.7d2, CHA.7d3, both ticked). Proposal: no §10
entry (section HA); §2 constraint 1 (Laplace protected: `fmm.rs`, `pipeline.rs` and `cost.rs` are Laplace's paths),
constraint 2 (rank invariance: the cut moves owners, never a bit), constraint 9 (the machine class's constants, agreed);
§6.6 (the distributed path). Design: `docs/design/scale-out.md` §6 (S3, the work-weighted cut: §6.3 the design, §6.4 why
no bit changes and the default).

## Goal
The Helmholtz build cuts its blocks by the modelled cost of CHA.7d's model per level and kind before any point moves,
through the steps it shares with Laplace's build, with every output the one-rank FMM's bits.

## Acceptance (roadmap *Done when*, verbatim)
Laplace bit for bit and within D9; every Helmholtz output bit for bit the one-rank FMM's at 1–4 ranks (CI) and invariant
at 80 against 40, 20, 10 ranks on Kathleen; the busiest rank's modelled and measured compute against the cut by points
(W1, kD = 500); a default proposed; what CH8.1 still has to add listed.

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
- `pipeline.rs`: a crate-private trait (working name `CutPlan`) with the plan of an octree from the leaf counts
  (`Option`: Laplace computes no counts without the near rule and the cut, and keeps that) and the block weights of a
  plan; a function `pipeline::cut_plan` that runs Laplace's sequence (counts where needed, plan, second cut where on,
  the plan again on the recut) and returns the octree, the plan, the counts and whether the cut moved blocks. It names
  no operator, strategy, cost model or device (the crate's rule for `pipeline.rs`).
- `fmm.rs`: `FmmBuilder::build`'s steps 4 (after the octree) to the cut call `cut_plan` with an implementation holding
  the near rule's crossovers and the cost model; `near_plan` and the weights move behind the trait unchanged.
- `cost.rs`: unchanged but visibility where the trait needs it.
- `helmholtz/fmm.rs`, `helmholtz/fmm/build.rs`: the counts by `leaf_point_counts` after `tree` (the keys before the
  routes consume them); `levels`, `near_prices`, `plan_shapes`, `yukawa_chosen` read the counts in place of
  `Points`; `routes` after `replan_after` on the final plan's index (every plan of the octree has the index's local
  leaves). The Helmholtz build takes the shared counts step in CHA.7e1 and its plan through the trait with the cut
  off (the weights a separate method that only a cut calls, so the Helmholtz side of it lands in CHA.7e2 with no
  placeholder body).
- Build timings: `HelmholtzBuildTimings::routes` moves after the plan (the same field, its doc and the module docs'
  step list updated); `counts` includes the counted keys' all-to-all-v.
- Docs: `fmm`'s and `helmholtz::fmm`'s module docs ("Build"), `build.rs`'s step list, `tetraleaf-exec/CLAUDE.md` (the
  map line of `pipeline.rs`).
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

### Checks
`/verify` (fmt, Clippy default and workspace all targets, `rustfft`, docs `-D warnings`, tests at opt-level 1 and
`--workspace`, `run-mpi-tests.sh` at 2 and 4, the Laplace protection). The debug times of the Helmholtz executables at
one rank recorded.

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
(none yet)

## Open questions
None open. At the plan (the user, 2026-12-11): 1. the split, "e1/e2 as proposed (Recommended)"; 2. "No D9 runs
(Recommended)".
