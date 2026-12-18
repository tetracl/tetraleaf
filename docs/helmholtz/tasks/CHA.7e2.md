# CHA.7e2 `HelmholtzFmmBuilder::work_cut` with CHA.7d's model

Started 2026-12-12 on `tbetcke/h-cha-7e2`. Roadmap: "CHA.7e2 `HelmholtzFmmBuilder::work_cut` with CHA.7d's model"
(split from CHA.7e on 2026-12-11, the user: "e1/e2 as proposed (Recommended)"; *Needs* CHA.7e1, ticked). Proposal: no
§10 entry (section HA); §2 constraint 1 (Laplace protected), constraint 2 (rank invariance: the cut moves owners, never a
bit), constraint 9 (the machine class's constants, agreed); §6.6 (the distributed path). Design:
`docs/design/scale-out.md` §6 (S3, the work-weighted cut: §6.3 the design, §6.4 why no bit changes and the default).
CHA.7e1's record (`docs/helmholtz/tasks/CHA.7e1.md`, "CHA.7e2 (outline)") is this plan's outline.

## Goal
The Helmholtz build cuts its blocks again by the modelled cost of CHA.7d's model per level and kind before any point
moves (`HelmholtzFmmBuilder::work_cut`), with every output the one-rank FMM's bits, measured against the cut by points.

## Acceptance (roadmap *Done when*, verbatim)
"every Helmholtz output bit for bit the one-rank FMM's at 1–4 ranks (CI) and invariant at 80 against 40, 20, 10 ranks on
Kathleen; the busiest rank's modelled and measured compute against the cut by points (W1, kD = 500); a default proposed;
what CH8.1 still has to add listed."

## Read first
`pipeline.rs` (`cut_plan`, `CutPlan`, `PointCounts`); `cost.rs` (`visit_rows`, `block_weights`, `work_counts_in`);
`cost/helmholtz.rs` (`HelmholtzCosts::level_costs`, `LevelWork`, `LevelCosts`, `helmholtz_costs`);
`helmholtz/fmm/build.rs` (`HelmholtzPlan`, `plan_shapes`, `operator`); `helmholtz/fmm.rs` (`build`, `level_costs`,
`HelmholtzBuildTimings`); `helmholtz/operator.rs` (`planned_m2l`, `select_tables_on`, `level_degrees`, `matrix_levels`,
`skips`); `fmm.rs`'s `FmmBuilder::work_cut` and `WORK_CUT_MIN_GAIN` (Laplace's, read only).

## Changes
Helmholtz's paths only: `helmholtz/operator.rs`, `helmholtz/fmm.rs`, `helmholtz/fmm/build.rs`, `cost/helmholtz.rs`
(Helmholtz's, per `tetraleaf-exec/CLAUDE.md`), the tests, `tetraleaf-validate`'s `helmholtz_accuracy`, `tools/helmholtz/`.
`cost.rs`, `pipeline.rs` and `fmm.rs` unchanged (`cost/helmholtz.rs` is a child module of `cost` and reads its private
`visit_rows` and `KindCounts`). No convention, dependency, pin or `tetraleaf-plan` interface change.

1. **The model of a level before the tables.** `HelmholtzOperator::level_work(pairs)` (public): the `LevelWork` per level
   that `HelmholtzFmm::level_costs` builds today (moved there, `level_costs` then calls it), from the built operator;
   `HelmholtzOperator::planned_level_work(pairs)` (public): the same from the settings alone, on an unbuilt operator too:
   the degrees and translation degrees of `level_degrees`, the M2L of `planned_m2l`'s choice, the waves per level of
   `planned_wave_counts`, the diagonal form's classes of `diagonal::choose` on the RCR levels (the choice
   `select_tables_on` builds from, factored into one helper both call, the same arguments), the skips of `skips`.
   Equal to `level_work` once the tables are built (a test).
2. **The block weights.** `cost::helmholtz::block_weights(plan, blocks, sources, targets, &[LevelCosts]) -> Vec<f64>`
   (crate-private): per own block Σ_l Σ_k α_{l,k} c_{l,k} + m2l_box_l · v_boxes_{l} over its rows (`super::visit_rows`,
   the block of a key as `work_counts_in`'s), M2L in V pairs plus its per-box term; the per-call term (`m2l_call`, once
   per rank and level) is not a block's and is left out, stated in its docs.
3. **The build.** `HelmholtzPlan::block_weights` (replacing CHA.7e1's `unreachable!`): on the first plan, `plan_shapes`
   and the unbuilt `operator` of the build's settings (the same steps the build runs after the routes), the level costs
   `HelmholtzCosts::level_costs(planned_level_work)` with the builder's costs (`cost_model`, else `helmholtz_costs(isa)`),
   agreed over the ranks (element-wise largest, one all-reduce, as the other costs read from `Isa`), the ghost leaves'
   source counts by a `SourceExchange::<u8>` (as Laplace's `cost::block_weights`), then (2). `build` passes
   `Some(WORK_CUT_MIN_GAIN)` (Laplace's least gain, 2 %) to `cut_plan` where `work_cut` is on and the communicator has
   more than one rank; on a recut `cut_plan` plans again (CHA.7e1's second call: the box counts of the new cut, the
   levels and prices kept, all agreed sums).
4. **The settings and reports.** `HelmholtzFmmBuilder::work_cut(bool)` and `cost_model(HelmholtzCosts)` (the constants
   of the weights; by default the machine class's, agreed); `HelmholtzFmm::work_cut()`, `recut()`;
   `HelmholtzBuildTimings::cut` (the weights and the repartition; the second plan's counts and plan in `counts` and
   `plan`). The default: off until the runs; the PR proposes one for sign-off (below). The builder's settings table and
   the module docs ("Build"); `tetraleaf-exec/CLAUDE.md` ("The Helmholtz FMM has no work cut" corrected, a Features line).
5. **The harness.** `helmholtz_accuracy --work-cut off|on` (`Case::work_cut`), the cut (off, on, recut) in the "Work
   model" table and the build timings' `cut`; `tools/helmholtz/tasks/cha-7e2-runs.sh` and `cha-7e2-tables.py` (on
   `tools/helmholtz/common.py`).

## Tests that prove it
- `tests/helmholtz/` (no MPI): `planned_level_work` equals `level_work` after `build_tables`, field for field, on
  operators with Auto's waves, Batched, the diagonal form (real k, kD where the time rule takes levels), Rotation, Dense,
  Yukawa, complex k with pruning, an `OverrideM2l::Off` level, pairs and levels.
- `cost/helmholtz.rs` unit test: `block_weights` on a hand-made plan equals Σ over the blocks' rows of `LevelCosts::cost`
  without the per-call term; the blocks' weights plus the `Global` rows sum to Σ_l cost(level_counts) − per-call terms.
- `check_work_cut` (`helmholtz_fmm`, the core family; a few seconds): a skewed case (the targets clustered in one octant,
  the sources uniform, so that the cut by points leaves the work uneven), the cut on and off, with `cost_model` named (the
  partition independent of the machine): every output bit for bit the one-rank FMM's (`check_one_rank`) and the off
  build's; `recut()` true at 2–4 ranks on the case (asserted where it holds on every machine, else printed); `recut()`
  false and `work_cut()` false on one rank; the near rules and the empty-box rule on (the recut's second plan with its
  box counts). Under the defaults and under `pair_calls` as well (Batched, the waves, the diagonal form on the levels the
  case reaches).
- The MPI list at 2 and 4 (CI) and the Helmholtz executables at 6 on the M6, every check the one-rank FMM's bits.
- Mutation (reverted): weights from the targets' counts in place of the ghost sources' change `recut` or the partition but
  never a bit (not a failure: the bits are the oracle); weights by block in the wrong order (reversed) must still give
  the same bits — so the mutation that must fail is in the recut's plan: keeping the first plan's box counts after the
  recut (`check_work_cut` fails on the near rules' plans).

## Checks
`/verify` (fmt; Clippy default, `--examples`, workspace all targets, `rustfft` (exec, validate); docs `-D warnings`;
`cpu` check of validate and bench, `cuda` of exec; `cargo test` and `--workspace` at opt-level 1; the MPI list at 2 and 4);
the Helmholtz executables at 6 on the M6. Laplace's protection: no Laplace file changes (`git diff --stat main` on
`fmm.rs`, `pipeline.rs`, `cost.rs`, `driver.rs`, `operator*`, `tables`), so no D9 run.

## Machine runs
The reading, set before the runs: the measure is the busiest rank's **measured compute** (`helmholtz_accuracy --work`'s
"Work model": the ranks' level-call seconds summed, its max, net of the diagonal form's barriers) and its modelled max
over mean, at one thread per rank, the defaults (`H_SETTINGS`-style: `--near-v cost --near-wx cost --diagonal-build
interpolated --pruning default --node-tables auto`), ε = 10⁻⁶, `--evaluations 3` (the last one's), one setting per
launch (the 1.09–1.20× second-launch effect on Kathleen), the evaluation's wall time beside it and the build's `cut`.
**The cut on is proposed as the default** if on every class run the busiest rank's measured compute falls by at least 2 %
(Laplace's least gain) and the evaluation's wall time does not rise by more than its launch-to-launch spread; otherwise
off, stated per class.

1. Kathleen, 2 × 40 (`test`), W1 kD = 500: the cut off, on (AVX-512); `--p2p avx2` off, on (AVX2, constraint 9's class
   rule: the weights read the class). One launch each.
2. Kathleen invariance: W1 kD = 500 with the cut on at 80, 40, 20, 10 ranks (the 80 on 2 × 40, the rest on one node):
   the checksums equal (`helmholtz_accuracy`'s whole-output checksum), with `recut` printed.
3. locust, 72 × 1, W1 kD = 500: the cut off, on (NEON). One launch each, gated on load (`uptime`, `nvidia-smi`, the
   other project's processes).
4. The M6 needs no timed run (correctness only, at 1–6 ranks).

## Constraints and risks
- Constraint 1: no Laplace file changes; Laplace's `WORK_CUT_MIN_GAIN` read, not changed.
- Constraint 2: the cut changes owners only. The plan's rows, the near rules' decisions (agreed crossovers, the box counts
  of subtrees, global), the levels and the M2L choice (agreed sums) do not depend on the cut; CHA.7e1 already plans a
  second cut alike. The risk: a per-rank quantity of the first plan carried into the second (the V rule's parent cache is
  reset; the PerBox raised shapes are sums over the ranks). `check_work_cut` and the invariance runs are the oracle.
- Constraint 9: the weights read the machine class; agreed over the ranks (largest), and only the partition depends on
  them.
- Cost: the weights build `plan_shapes` and the unbuilt operator once more on the first plan (their collectives on every
  rank alike, before the routes); the `cut` timing reports it, and a recut costs a second plan with its box counts.
- A default that changes re-opens calibrations made under it: the cut moves owners, not work units, so CHA.7d's constants
  (per unit) and every accuracy calibration stand; the near rules' crossovers do not read the partition. Stated in the
  report.
- Kathleen at most 2 nodes here (80 ranks), within `tools/kathleen/README.md`.

## Results (2026-12-12)
Report `tetraleaf-validate/results/helmholtz-cha-7e2.md`; raw outputs `~/projects/fmm-archive/{kathleen,locust}/cha-7e2/`.

**As built.** As planned, with these departures:
- D1: `check_work_cut` gained a fourth setting, Rotation everywhere (`default_builder` with `HelmholtzM2l::Rotation`),
  the one whose plan and weights read nothing of the machine: there `recut` and the busiest rank's modelled compute not
  rising are asserted at every rank count above one; under the other three they are printed. On the M6's cube and blob
  under the defaults the modelled busiest rank rose with the cut (13.2 → 13.7 ms at 4 ranks, 9.7 → 10.8 at 6): Batched's
  per-call term (2.3 ms, once per rank and level, CHA.7d3) is not a block's, and the recut gave one more rank a box on
  that level (found with temporary prints of the weights per rank: their busiest fell 10.2 → 8.7 ms).
- D2: the unit test of the weights is on the pure part (`cost::helmholtz::block_weights` over hand-made counts); the
  rows by block and level (`cost::helmholtz::block_level_counts`, a plan needs MPI) are checked in `check_work_cut`
  through a public `HelmholtzFmm::block_level_counts` (added after the self-review): per level the blocks' P2M, L2P,
  M2P and P2P sum to `level_counts`' and the other kinds to at most theirs, on every setting and rank count.
- D3: a fifth setting (after the self-review), Rotation with the near rules by x86's costs (`v_costs`, `wx_costs`
  named): its recut, which plans again with the near rules' box counts, is asserted with Rotation's at 2–6 ranks. The
  plan's mutation, run on it: the recut's plan keeping the first cut's box counts fails `helmholtz_fmm` at 2 and 4
  ranks on every rank ("the plan's rule has no point count of key …"), reverted.
- D5: the skewed case is the cube and blob (`Layout::CubeAndBlob`, sources and targets alike), not clustered targets
  over uniform sources; at kD = 20 and ε = 10⁻³ no level takes the diagonal form, so the cut's weights of a diagonal
  level are checked by `planned_level_work`'s equality tests and the W1 runs (kD = 500, levels 2–6 on the form), not by
  `check_work_cut`.
- D6: `HelmholtzPlan::block_weights` runs the whole `plan_shapes` (its `PlanBuffers` and all-reduces) and an unbuilt
  operator once more on the first plan; W1 kD = 500's `cut` 0.017–0.018 s (2 % of the build).
- D4: the build table's `cut s` column: the runs' binaries (cf24e5ad) print it before `evaluate s`; later commits move
  it after `checksum` in `helmholtz_accuracy` and after the two evaluations in `helmholtz_fmm3d`'s "Build" (the
  crate's rule: new columns last; the self-review found the second), through `BUILD_PARTS_BEFORE_EVALUATE`. The tables
  script reads by name.
- `HelmholtzOperator::level_work` (public) replaces the body of `HelmholtzFmm::level_costs`, which calls it, the same
  values (`check_level_counts` passes).

**Machine runs** (the plan's 1–3): Kathleen jobs 690809 (the build), 690810 (40, 20, 10 ranks on node-c11a-042),
690811 (2 × 40 AVX-512, node-c11b-[039,041]), 690812 (2 × 40 AVX2, node-c11b-[046-047]); locust 08:47–08:48 behind the
gate (a first attempt at 08:42 failed before any launch: the driver sourced `env.sh` outside the repository root;
its outputs kept apart in the archive as `failed-env`). Busiest rank's measured compute, cut on over off: AVX-512
0.976, AVX2 0.966, NEON 0.982; modelled 0.938, 0.918, 0.930; evaluation 0.977, 0.954, 0.948. Checksums: one per class,
equal over every launch, the cut off and on, and on AVX-512 at 80, 40, 20, 10 ranks.

**Checks** (the M6):

| command | result |
| --- | --- |
| `cargo fmt --all -- --check` | passed |
| `cargo clippy -- -D warnings`, `--examples`, `--workspace --all-targets` | passed |
| `cargo clippy -p tetraleaf-exec -p tetraleaf-validate --all-targets --features rustfft -- -D warnings` | passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` | passed |
| `cargo check -p tetraleaf-validate -p tetraleaf-bench --all-targets --features cpu`; `cargo check -p tetraleaf-exec --features cuda` | passed |
| `RUST_MIN_STACK=8388608 cargo test` (opt-level 1) | 1,633 passed, 0 failed |
| `RUST_MIN_STACK=8388608 cargo test --workspace` (opt-level 1) | 1,677 passed, 0 failed |
| `run-mpi-tests.sh run <list> 2 4` (opt-level 1) | 34 of 34 runs passed (the 17 executables and examples) |
| `helmholtz_fmm` at 1, 2, 3, 4, 6 ranks by hand (opt-level 1) | passed |
| mutation: the recut's plan on the first cut's box counts | fails `helmholtz_fmm` at 2 and 4 on every rank (reverted) |
| debug time, opt-level 0, one rank (load 2–4) | `helmholtz_fmm` 309.3 s against `main`'s 283.7 s (+9 %); `the_planned_level_work_is_the_level_work_run` 24.6 s (new); `the_planned_m2l_is_the_m2l_run` 26.7 s against 26.2 s |
| Laplace (D9) | not run: no Laplace file changed |
| Self-review (a subagent: the plan, proposal §2, the branch) | 3 blocking findings fixed (counts by block checked, the near rules' recut asserted, `helmholtz_fmm3d`'s build columns); notes recorded as departures D5, D6 |

**The reading.** AVX-512 on, AVX2 on, NEON off (1.8 % < 2 %): the default stays off; signed off 2026-12-12 (PR #332,
questions 1–2): "Q1 and Q2 as recommended" (off; decided again in CH8.2).

## Pending runs
None.

## Open questions
None open. Signed off 2026-12-12 (PR #332): "Q1 and Q2 as recommended". The questions were:
1. The default of `work_cut`: off, by the plan's reading (Recommended), or on (every class's evaluation 2.3–5.2 % faster;
   NEON's busiest rank 1.8 %, below the reading's 2 %).
2. The default decided again in CH8.2's runs (2–4 nodes, W1 and W3), by the same reading (Recommended; an Also on
   CH8.2), or not revisited.
