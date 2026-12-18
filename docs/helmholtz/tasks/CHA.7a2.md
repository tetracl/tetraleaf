# CHA.7a2 `HelmholtzFmmBuilder::build` in named steps

Started 2026-12-08 on `tbetcke/h-cha-7a2`. Roadmap: "CHA.7a2 `HelmholtzFmmBuilder::build` in named steps.
CHA.7a's *Done when* in `helmholtz/fmm/build.rs`: every Helmholtz output bit for bit (the MPI list at 2 and 4
ranks, `invariance`, a `helmholtz_accuracy` matrix by checksum against `main`'s binary, covering Yukawa's
`Chosen` replan, the V rule after the plan and pruning); Laplace untouched; `build` under 200 lines.
*Needs:* CHA.7a1. *Machines:* Kathleen (the checksums at 40 × 1 and 1 × 40)." Proposal: none (section HA:
the roadmap's *Done when* with constraint 1 of §2). Review 2026-11-24, L1; 2026-12-03, L1; 2026-12-06, L1
("922 lines … 25 `agree` or `all_reduce` calls; the opt-in pricing variants at 20 sites. … H7 (f32) and H8
(the work cut) will both edit it").

Signed off at CHA.7a1's plan, 2026-12-08: the steps go to `helmholtz/fmm/build.rs`, not `pipeline.rs`
(the user: "helmholtz/fmm/build.rs (Recommended)"); the merge of `agree`, `Calls` and `delegate!` with
Laplace's is CHA.7's (the user: "Defer the merge to CHA.7 (Recommended)").

## Goal
Cut `HelmholtzFmmBuilder::build` (`helmholtz/fmm.rs:1308-2230`, 923 lines at 5374aed2) into named
crate-private steps in `helmholtz/fmm/build.rs`, each statement and each collective kept in its order, so
that `build` reads as the list of steps and H8 and H7 edit one step each.

## Acceptance (roadmap *Done when*, verbatim)
Every Helmholtz output bit for bit (the MPI list at 2 and 4 ranks, `invariance`, a `helmholtz_accuracy`
matrix by checksum against `main`'s binary, covering Yukawa's `Chosen` replan, the V rule after the plan
and pruning); Laplace untouched; `build` under 200 lines. With constraint 1 (the HA preamble): no
behaviour or default changes, no public item removed.

## Read first
- Review 2026-12-06 §2.4 L1, checked against the tree at 5374aed2: `build` is 1308–2230 (923 lines), 25
  collectives (`agree` 2, `all_reduce_into` 21, `PlanBuffers::of` 1 or 2, `LeafCounts::exchange_with_boxes`
  1, plus the pipeline's), every one on every rank in the same order whatever the settings.
- `helmholtz/fmm.rs`'s module docs, "Build", steps 1–8 (they stay the user's description; the step
  functions follow them).
- `helmholtz/near.rs` (`v_rule`, `v_group`: the parent cache holds geometry only, the leaf mask and n_P,
  never a crossover, so its sharing between the plans changes no decision), `helmholtz/costs.rs`.

## Changes
`tetraleaf-exec/src/helmholtz/` only:
- `fmm/build.rs` (new, `mod build;` in `fmm.rs`, a child module, so it reads the builder's private
  fields): the steps as `impl HelmholtzFmmBuilder` methods and private structs, in `build`'s order:
  1. `agree_settings` (steps 1–2): the settings' check, the pool, the points' checks, the supplied domain
     (one `agree`); the node split; the points-at-all, ranks-per-node and points-per-leaf all-reduce;
     returns `Agreed { pool, tolerance, isa, ranks_per_node, max_points_per_leaf }`;
  2. `tree` (step 4): the leaf rule, `OctreeOptions`, `pipeline::octree`, `BoxIndex::of_octree`;
  3. `routes` (steps 5–6): `Densities`, `Points::route`;
  4. `levels` (step 7's first part): the largest leaf, the degrees and overrides, Batched's crossover, the
     waves' smallest degree, the diagonal and Yukawa costs, the wave levels and their degrees (each
     all-reduce in its order); returns `Levels`;
  5. `near_prices` (before the plan): the leaf counts' exchange, the cost models, the W/X crossovers, the
     raised levels, the V crossovers and, under `PerBox`, the raised levels' shapes and crossovers;
     returns `NearPrices` (with `leaf_pair` and the V rule's closures as methods);
  6. `first_plan`, on `plan_on` (a free function): `Plan::with_rules_on` with the near rule and
     empty-box rule built from its inputs, used by the first plan and both second plans (three copies
     until now);
  7. `plan_shapes` (after the plan): Auto's level shapes, m*, the dense budget, `PlanBuffers`, the
     diagonal shapes, the occupied level and the pruned levels;
  8. `operator` (the operator's settings, the long setter chain);
  9. `yukawa_chosen` (`YukawaVPrice::Chosen`'s replan; returns the operator, the plan and `Chosen`, the
     crossovers and grouping the plan was built on);
  10. `tables` (the range check, `build_tables`, the φ step's agreement, the degrees run at);
  11. `replan_after` (the V rule after the plan and its second plan; named so, not `v_after_plan`,
      which is the builder's setter);
  12. `build` itself in `fmm.rs`: the steps in order, the clock and timings, the evaluator, the load and
      the `HelmholtzFmm`.
  The closures `wave_degree`, `leaf_pairs`, `raised_price`, `wave_counts_of` become fields or methods of
  the step structs (`wave_degree` a `Vec` computed once: it is a pure function of the agreed settings, and
  `build` already evaluates it on every level). Two helpers: `reduced` (an element-wise all-reduce into a
  new vector, the pattern `build` repeated a dozen times) and `summed_v_shapes` (the raised levels'
  shapes summed, twice in `build`).
- `fmm.rs`: `build` under 200 lines; `lap` and `agree` stay (both used by the steps, through `super::`);
  module docs "Build": one sentence naming `build.rs` as where the steps live (plain text: private).
- `tetraleaf-exec/CLAUDE.md`'s map: `fmm/build.rs`.
No public API (rustdoc's item lists of `helmholtz` and `helmholtz::fmm` the same), conventions,
dependency, default or Laplace file changes; `pipeline.rs`, the crate's `fmm.rs`, `driver.rs`, `operator*`
untouched.

## Tests that prove it
No new test: the change moves statements between functions, no value. The proof:
- The four Helmholtz MPI executables and `invariance` at 2 and 4 ranks (`run-mpi-tests.sh`): the builds
  against the direct sum, the one-rank FMM bit for bit, 2 threads bit for bit, every near rule, Chosen,
  after-plan and pruning check (`check_yukawa_v_chosen`, `check_v_after_plan`, `check_v_raised`,
  `check_pruning`, `check_defaults`, `check_defaults_damped`).
- `cargo test -p tetraleaf-exec` (`tests/helmholtz/`, the build timings' check `check_build_timings`).
- Checksums against `main`'s binary (`tools/helmholtz/tasks/cha-7a2-runs.sh`, a new script; `main` at 5374aed2
  built into its own target directory): `helmholtz_accuracy` in release, the same launches on both
  binaries, every table cell but the times and memory compared by `tools/helmholtz/tasks/cha-7a2-compare.py`
  (on `common.py`'s `tables`). Stages:
  - `real` and `real300`: W1 at kD 30, 100 and at 300, ε 10⁻³, 10⁻⁶, 10⁻⁸, under the library's defaults
    named (`DEFAULTS`: `--m2l auto-pw --diagonal auto --diagonal-build interpolated --near-v cost
    --near-wx cost --pruning default`, as `tools/helmholtz/tasks/ch2-2b3b-runs.sh` names them; `PerBox`: raised
    levels at 10⁻⁸); `rules`: W1 at kD 30, 100, `--m2l rotation,auto` with `--near-v off,cost
    --near-wx off,cost --empty-boxes off,on`;
  - `after`: W1 at kD 100, 300 under the defaults with `--v-after-plan off,taken,all` and
    `--v-raised pair,box` (the after-plan second plan);
  - `yukawa`: Yukawa (`--kd 0 --kim 30,100,300` on `w1:100000`, real charges), the defaults with `--yukawa-v before,chosen` and
    `--pruning off,default` (Chosen's replan, pruning);
  - `complex` (`complex` and `complex300`): complex k on `w1:100000` (kD 100 with Im kD 10, 100; kD 300
    with Im kD 30), the defaults with `--pruning off,default`;
  - `trees` (`w2` and `w3`): W2 (`w2:20000`, constant density) and W3 (`w3:20000`) at kD 100, 300 under
    the defaults, ε 10⁻³, 10⁻⁶.
  On the M6 at 1 and 2 ranks × 1 and 2 threads (not a timing run); on Kathleen (AVX-512, x86's 256-point
  leaves and costs) at 1 × 40 and 40 × 1 in one `run.sbatch` job each for `main` and the branch.
  Each stage's rows show that its setting fired (the "replanned", Chosen and pruned columns), or the
  report says it did not.

## Checks
`/verify` (fmt, Clippy default and workspace all targets, `cargo test` and `--workspace` at opt-level 1,
docs `-D warnings`, the MPI list at 2 and 4 ranks, Laplace protection: no Laplace file in the diff);
`cargo clippy -p tetraleaf-exec --features rustfft --all-targets` (the φ step's agreement moves);
`cargo check -p tetraleaf-exec --features cuda` is not needed (no device code); `shellcheck` on the runs
script; `common.py selftest`.

## Machine runs
- The M6: the checksum stages above, `main` against the branch (accuracy only, not timed; the user's
  go-ahead is for timing runs).
- Kathleen: `tools/kathleen/submit.sh run.sbatch` (one node, `singlenode`): build `main`'s
  `helmholtz_accuracy` and the branch's into binaries under `/scratch/scratch/ucahtbe/fmm/runs/cha-7a2/`,
  then the stages at 1 × 40 and 40 × 1. What it decides: the bits on the AVX-512 class, whose leaves (256)
  and costs give other plans and levels than NEON's.

## Constraints and risks
- Constraint 1: no Laplace file changes (`pipeline.rs`, the crate's `fmm.rs`, `driver.rs`, `operator*`,
  `tetraleaf-plan`, `tetraleaf-simd`, `tetraleaf-octree` untouched).
- Constraint 2 and the root MPI rule: every collective on every rank in the same order; no early return
  moved before a collective another rank reaches. Each step keeps its collectives in `build`'s order, and
  the steps run in that order; a step that returns an error does so where `build` did.
- Constraint 7: the first plan is dropped before a second is built (both replans); the step functions
  take the plan by value where they may drop it.
- Risk: a statement reordered across a collective, or a floating-point expression rewritten. Mitigation:
  moves only (expressions kept as written), the checksums, the MPI list.

## Pending runs
None.

## Open questions
None.

## Results
- `build`: 923 → 129 lines (`helmholtz/fmm.rs` 2,927 → 2,129); `helmholtz/fmm/build.rs` 1,279 lines (the eleven
  steps, five structs and three helpers, formatted). No public item changed; the three intra-doc links of
  `fmm.rs` that resolved through imports the steps took (`min_leaf_level`, `diagonal_costs`, `pruned_levels`)
  name their items by path. One difference in memory, not in values: the first plan's `PlanBuffers` is dropped
  when the operator has its settings, not when `build` returns.
- Checksums (`tools/helmholtz/tasks/cha-7a2-runs.sh`, `cha-7a2-compare.py`; `main` at 5374aed2 against the branch, its
  code at 614bea74, unchanged since but for doc comments):
  - The M6 (NEON), 1 rank and 2 ranks, threads 1 and 2 in each launch: 18 outputs of 18 equal, 4,962 rows, 78,246
    cells; the V rule after the plan replanned in 48 cells (`after`), Chosen's second plan in 432 rows
    (`/vchosen2`, `yukawa`); pruning pruned a level in 36 of 72 Yukawa rows and 14 of 36 complex-k rows per
    rank count. Raw outputs `~/projects/fmm-archive/m6/cha-7a2/` (`compare.txt`).
  - Kathleen (AVX-512, job 689757, node-c11a-033, 14.5 min; both binaries built in the job), 1 × 40 and 40 × 1:
    18 of 18 equal, 2,482 rows, 39,140 cells; 22 cells replanned after the plan, 216 rows of Chosen's second
    plan; pruning in 18 of 36 Yukawa and 6 of 18 complex-k rows per rank count. Raw outputs
    `~/projects/fmm-archive/kathleen/runs/cha-7a2/`.
  - On the M6, 7 of the first 18 output pairs did not compare: Open MPI 5's launcher spliced the oracle's
    `eprintln!` line into a stdout table (CH5.3's defect, in `helmholtz_accuracy`), at 1 rank under `mpirun`
    and at 2. Their intact rows were equal. The script now runs one rank as a singleton and has several
    ranks write their stderr to the `.err` file themselves; the ten launches of the affected stages were
    rerun on both binaries (the spliced files kept in `spliced/`). The harness's fix: an Also on CHA.10.
- Self-review (a subagent on the plan, the roadmap line, §2 and the branch): no bit difference found
  (every collective, early return, parent cache, plan drop and stored field checked against `main`'s
  `build`); its two blocking points were the runs (then pending) and that the comparison did not count
  Chosen's second plans (it now counts `/vchosen2` cells, and the cost models' `model … s` columns are
  compared, no longer skipped as times).
- Checks: in the progress entry.
