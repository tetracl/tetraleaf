# CH8.3 The translations above level 2

Started 2026-12-16 on `tbetcke/h-ch8-3`. Roadmap: "CH8.3 The translations above level 2. Added at CH8.0c3 (its report
§5), off the priority list and not in H8.G's *Needs*." Proposal: §10 has no row of its own (a follow-up of CH8.0c3,
H8's tables per node); §2 constraints 1, 2, 7.

## Goal
Build no translation table, and run no M2M or L2L call, between levels whose expansions no V, W or X pair reads.

## Acceptance (the roadmap's *Done when*, verbatim)
"the translations into and out of the levels without a V list measured (bytes per level, their level calls' seconds)
on W1 at kD = 500 and 1000, and left out where no output reads them, the outputs bit for bit, or kept with the reason."

## Read first
- `tetraleaf-validate/results/helmholtz-ch8-0c3.md` §4–§5. At kD = 1000 the defaults hold 151.2 MB on level 1: the
  two octant y-block sets of degree max(q₁, p₂) = 241. These serve the M2M from level 2 into level 1 and the L2L back.
  They are also the build's largest parts, so they set the parallel fill's time.
- `tetraleaf-tables/src/helmholtz.rs`:
  - `TableChoice` and `BuildPlan::new`: per level pair l ↔ l + 1, the parts `Up(l)`, `Down(l)` and `Pair(l, 0..2)`;
  - `assemble`, `part_lens`, `build_share`, `from_shared`.
- `tetraleaf-exec/src/helmholtz/operator.rs`:
  - "Pruning" in the module docs; `skips`;
  - `FmmOperator::{m2m, l2l}` and the `PairOperator` bodies;
  - `select_tables_on`, `level_work`, `planned_level_work`.
- `tetraleaf-exec/src/helmholtz/near.rs`: `PlanBuffers::of`, the agreed counts the operator reads.
- `tetraleaf-exec/src/helmholtz/fmm/build.rs`: steps 5–9. The plans after the tables (the V rule after the plan, the
  assigned `Global` locals) only remove pairs.
- `tetraleaf-plan/src/operator.rs`: the batch levels.
  - M2M: the parents' level. L2L: the children's level.
  - M2L: the level of its V pairs. P2L: the targets' level.
  - M2P: the target leaves' level, reading the multipoles of the next finer level.

## The rule
- **Reads.** A level's multipoles are read only by its V pairs, by the W pairs of the next coarser level's leaves (M2P)
  and by the M2M into its parent. Its locals are written only by its V and X pairs (M2L, P2L) and by the L2L from its
  parent.
- **The first far level.** Let f be the coarsest level l with a V pair on l, an X pair whose target is on l, or a W pair
  whose source box is on l, on any rank (all-reduce min; the number of levels if there is none).
- **What no output reads.** Every multipole above f is read only by M2M into coarser levels. Every local above f is
  zero, so the L2L out of it adds zeros.
- **What is left out.** The M2M with parents on a level l < f, the L2L with parents on a level l < f, and the
  translation tables of the pairs l ↔ l + 1 with l < f. With pruning the same holds for l < max(f, pruned), since a
  pruned level's translations already return.
- **Bits.** The outputs are the same bits, because the skipped L2L added zeros and the skipped M2M fed only unread
  multipoles. Levels 0 and 1 hold no V, W source or X target in any octree, so f ≥ 2 always. Clustered trees, and
  pruning, raise it further.
- **Kept.** The leaves' P2M and L2P on levels above f still run (their own work, no translation table). The plan, the
  exchanges and the cost model's constants are unchanged.

## Changes
- **`tetraleaf-tables`** (`helmholtz.rs`):
  - `TableChoice::translation_levels: Option<&[bool]>` (one entry per level; pair l ↔ l + 1 built where true; `None`:
    every pair, as before).
  - `HelmholtzTables::has_translation(level)`.
  - `m2m` and `l2l` panic on a pair left out, with a message that names it.
  - The parts' order, keys and values are unchanged; a pair left out is no part.
- **`tetraleaf-exec`**:
  - The operator:
    - `HelmholtzOperator::with_first_far_level(level)` and `first_far_level()` (default 0, every pair).
    - `with_translations_everywhere(bool)`, the test hook: every pair's tables and calls as before CH8.3, the trusted
      path.
    - `select_tables_on` builds the pairs l ≥ max(f, pruned) (every pair under the hook) and rebuilds when they change.
  - The skips:
    - `skips`, `FmmOperator::{m2m, l2l}` and the pair bodies skip the translations with parents above max(f, pruned).
    - The timing wrapper therefore neither times nor counts them, and `level_work`'s `skipped` gives them no cost.
  - The guards:
    - M2L, P2L and M2P on a level whose expansions lie above f, with a pair, panic in every build (as CH8.5's
      guard).
    - A first far level given by hand above a level the plan gives pairs would otherwise drop them silently.
  - The builder:
    - `PlanBuffers::of` counts f on every plan it measures (step 5 and Yukawa's second plan), and the operator takes
      it with the V-source counts.
    - `HelmholtzTuning::translations_everywhere` passes the hook (test setting, off).
  - Docs: the module docs' "Pruning" and "The tables' build" sections, the setters, `tetraleaf-exec/CLAUDE.md` (one
    feature line), `tetraleaf-tables/CLAUDE.md` (the RCR line).
- No convention, dependency, `tetraleaf-plan` interface or Laplace path changes.
- `tools/helmholtz/tasks/ch8-3-runs.sh` and `ch8-3-tables.py` (on `common.py`; the "RCR tables by level" and "Translations
  and leaf expansions" tables of `helmholtz_accuracy --levels`).

## Tests that prove it
- **`tetraleaf-tables`** (`tests/helmholtz/main.rs` or `parts.rs`): a build with `translation_levels`.
  - Its kept pairs, its M2L tables and its blocks are the full build's, bit for bit (applications on the same inputs).
  - Its left-out pairs report `has_translation` false and hold no bytes.
  - Its `part_lens`, `build_share` and `from_shared` agree with it (the held build bit for bit).
- **`tetraleaf-exec` `tests/helmholtz/`** (no MPI):
  - Each level's report (degrees, M2L, waves, classes) is unchanged.
  - Pairs above f, or above the pruned levels, have no tables.
  - `level_work` and `planned_level_work` agree, and M2M and L2L above f are skipped.
  - The level bytes drop by the left-out pairs.
  - The hook restores every pair.
- **`tetraleaf-exec` `helmholtz_fmm`'s new `check_translations`**, at 1, 2 and 4 ranks (CI), on a uniform scenario,
  the adaptive sphere and the complex-k pruning scenario:
  - f is the coarsest level with a V, W-source or X pair over the ranks of the FMM's plan.
  - The tables hold exactly the pairs l ≥ max(f, pruned).
  - The output is the hook's bit for bit, at 2 threads, and the one-rank FMM's (`check_one_rank`).

## Checks
- `/verify`.
  - The M6: `cargo fmt`, Clippy of the touched crates, `cargo test -p tetraleaf-tables`, `tests/helmholtz`, and the
    Helmholtz MPI executables at 1, 2 and 4 ranks.
  - Kathleen: `check.sbatch root strict` and `mpi.sbatch 1 2 4 8`.
- `tests/helmholtz/parts.rs`' ignored `print_the_hashes` before and after: the full build's bits unchanged.

## Machine runs
- **Setup.** Kathleen, one node, 40 × 1, W1 at ε = 10⁻⁶ (CH8.0c3's cases), the library's every default.
  `helmholtz_accuracy --levels --work --top --node-memory 20`, one evaluation.
- **Stages.** before (the branch's base) and after, at kD = 500 and 1000, one setting per launch.
- **Measures.**
  - The bytes of the RCR tables by level.
  - The M2M and L2L level calls' seconds per level, the slowest rank's.
  - The RCR tables' build seconds and the node's peak Pss.
  - The checksums.
- **Reading, fixed before the runs.**
  - The after run's tables on the levels above f must be 0 B, and its checksums must equal the before run's.
  - The seconds and the Pss are reported, not decided on. No default and no time-based decision rests on them; one
    launch each.

## Constraints and risks
- Constraint 1: Laplace untouched (`tetraleaf-tables`' Helmholtz module and `tetraleaf-exec`'s `helmholtz`).
- Constraint 2: the bits and the plan stay the same; f is agreed over the ranks.
- Constraint 7: memory only falls.
- **The range check.** `range::check` still checks every pair's translations, so it refuses as before: conservative,
  never a false acceptance. A tree refused only for pairs above f stays refused (not narrowed here).
- **The cost model.** With M2M and L2L above f skipped, the cost model gives them no cost. Only the work-weighted cut
  (off by default) and the assigned `Global` locals' weights read it: only owners and rows move, never a bit.
- **Later plans.** The plans built after the tables only remove pairs, so f can only rise and the tables built stay
  enough; the level calls' guards catch any case that breaks this.

## Results
Report `tetraleaf-validate/results/helmholtz-ch8-3.md`; raw outputs `~/projects/fmm-archive/kathleen/ch8-3/kathleen-1n/`.
- **Setup.** Kathleen job 693257 (node-c11a-020, 1 × 40, 87 s; `before` built by job 693255 at `225bcd35`, `after` by
  job 693256 at `570d7ae0`), W1 at ε = 10⁻⁶, every default, one launch each.
- **The first far level** is 2 on both cases; levels 0–1 lose their translations.
  - kD = 1000: the RCR tables per node 363.5 → 212.3 MB (level 1's 151.2 MB, the octant y-blocks of degree 241, gone;
    every other level's the same bytes). The M2M into level 1 took 0.818 s and the L2L into level 2 0.094 s (the
    slowest rank's): 0 after. The tables' build 1.100 → 0.913 s; the node's peak Pss −0.143 GB.
  - kD = 500: 57.4 → 34.0 MB (23.4 MB); 0.060 and 0.013 s → 0; build 0.153 → 0.126 s; Pss −0.019 GB.
- **Bits.** The checksums are the same before and after (`674f1ef4da0032c2`, `43c84381e23db8ea`, CH8.0c3's and CH8.1d's).
- **Reading.** The plan's reading holds on both: levels 0–1 hold 0 MB after, the rest unchanged, the bits the same.
- **Times.** Reported only (one launch each): evaluation 14.50 → 12.89 s and 2.47 → 2.34 s.
- **Tests.**
  - `tetraleaf-tables`:
    - `the_translations_of_some_level_pairs_alone`, `m2m_on_a_pair_left_out_is_refused`,
      `l2l_on_a_pair_left_out_is_refused`;
    - `rcr_shared.rs`' fourth choice;
    - the full build's hashes (`print_the_hashes`) unchanged.
  - `tetraleaf-exec`:
    - `the_translations_from_the_first_far_level`, `a_v_pair_above_the_first_far_level_is_refused`;
    - `helmholtz_fmm`'s `check_translations` on five cases. The cube in a corner of its domain (first far level 4,
      unpruned); the cube, the sphere, the clusters (first far level 2); complex k at 30 + 300i (from level 3 by its
      pruning). Each against the hook bit for bit, at 2 threads, and against the one-rank FMM.

## Checks run
- **M6.**
  - Lint: `cargo fmt`; Clippy (the workspace, `tetraleaf-exec` with `cpu` and with `cpu,metal`); `cargo check -p
    tetraleaf-exec --features cuda`; docs with `-D warnings`. Clippy and docs were run again after the self-review's
    fixes.
  - Tests: `cargo test -p tetraleaf-tables` (251 in `helmholtz`, all passed); `tests/helmholtz` (186 passed);
    `print_the_hashes` before and after (the same).
  - MPI: `helmholtz_fmm` at opt-level 1 at 1, 2 and 4 ranks (47.8, 32.1, 29.1 s), and again after the self-review's
    fixes with the cornered case (29.0, 30.4, 24.6 s; all passed).
  - Scripts: `ch8-3-tables.py selftest`; shellcheck.
  - After the Kathleen failures below: `helmholtz_node`, `helmholtz_m2l` (opt-level 1, one rank) and
    `tetraleaf-validate`'s `helmholtz_accuracy` passed; after the merge of `origin/main` (CHA.5e), `tetraleaf-tables`'
    tests and `tests/helmholtz` (185 passed: CHA.5e removed one) passed, Clippy on the three crates and the docs clean.
  - After CI's device failure below: Clippy on `tetraleaf-exec` with and without `cpu`; `helmholtz_device` on the CPU
    runtime (release, one rank), as CI's `run-tests-kernels` runs it.
- **Kathleen, first run** at `570d7ae0`: `check.sbatch root strict` (job 693258) and `mpi.sbatch 1 2 4 8` (job 693260)
  failed in three tests that the M6 checks had not run, each asserting that some RCR part is built:
  `helmholtz_m2l`'s table store check (the sphere under the defaults), `helmholtz_node`'s `check_rcr` (Yukawa's cube
  under Dense) and `tetraleaf-validate`'s table store check (W1 under the defaults). Each tree has three levels and
  its first far level is 2, so it now builds no translation, and those cases no RCR part at all. Every other step
  and executable passed (`strict` runs `--no-fail-fast`). Fixed in `f49671b9`:
  - `helmholtz_m2l` runs the defaults with the hook `translations_everywhere`, so the store still has parts to
    count;
  - `check_rcr` asks for bytes exactly where the per-rank build has parts;
  - the validate check asserts that levels 0–1 hold no part under the defaults.
- **Kathleen, on the merge** `3f07f4ba` (`origin/main` with CHA.5e): `check.sbatch root strict` (job 693269,
  node-c11a-011, 2,134 s: fmt, Clippy, Clippy on the examples, `cargo test`, docs, Clippy on the workspace,
  `cargo test --workspace`, all passed) and `mpi.sbatch 1 2 4 8` (job 693272, node-c11a-051, 2,610 s: the MPI list at
  1, 2, 4 and 8 ranks, all passed).
- **CI** on `3f07f4ba`: every job passed but `run-tests-kernels`, whose `helmholtz_device` (the device FMM on the CPU
  runtime, which neither the M6 nor Kathleen runs) asserted that M2M launches on the device for the complex-k cube.
  Its tree also has three levels, so no level pair is translated and the host runs no M2M or L2L either.
  `check_translations_launch` now expects launches only where some pair is translated, and otherwise asserts that the
  device launches none for that kind. The change is under the `gpu` feature, which the Kathleen jobs above do not
  build.

## Deviations
- **The assigned `Global` locals.** Their weights read the cost model per level and kind, which now gives the skipped
  L2L into the first far level no cost. Where several ranks share a box, its assignee may therefore differ from
  `main`'s.
  - Only rows and owners move, never a bit: `check_translations` compares at 2 and 4 ranks against the hook, whose
    calls, and so whose weights, are the old ones.
  - The plan's "the plan ... unchanged" holds for the near rules' plan, not the assigned plan.
- **The cornered case.** The FMM check's case in a corner of its domain (first far level 4 without pruning) was added
  after the self-review, which noted that only pruning had raised the first translated level above 2.
- **Four tests assumed RCR parts or device translations** on three-level trees (above); the M6 checks of the plan
  had not run them, Kathleen and CI did. Each now states CH8.3's behaviour. `helmholtz_m2l` keeps the store's count
  through the hook; the others keep RCR parts, the store's reuse and device translations in their cases that have
  them (Rotation's, the deeper trees).
- **The device's guard.** The device's own level calls of M2L, P2L and M2P do not run the guard; the docs say so.
  The builder's level is counted on the plan, so the guard there only matters for a level given by hand.

## Pending runs
None.

## Open questions
None.
