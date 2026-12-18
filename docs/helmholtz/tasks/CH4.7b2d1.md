# CH4.7b2d1 The pool capped by the planned work

Started 2026-12-17 on `tbetcke/h-ch4-7b2d1` (`/next-task CH4.7b2`, item 2 of the priority list after H9; this session took
CH4.7b2d, the user: "Take CH4.7b2d (Recommended)", while the locust lane's session runs CH4.7b2a). Roadmap: "CH4.7b2d The
pool by planned work, and the one-leaf path" (CH4.7b2 split into a–d at CH4.7b2a's plan, 1cc7e956; CH4.7b2d split at this
plan into CH4.7b2d1 and CH4.7b2d2). Proposal: §10 CH4.7 (the pool's threads capped by the work); §2 constraints 1, 2, 7, 9.

## The split (at this plan)

CH4.7b2d holds two features of their own size: the pool capped by the planned work (a rule, a constant per machine class
fitted on Kathleen and locust, the pool moved after the plan) and a build of a tree without a far field from only the
steps a direct sum needs (a second build and evaluation path, bit for bit the FMM's). Together they pass the size rule
(two features, two campaigns, two machines). So:

- **CH4.7b2d1 The pool capped by the planned work** (this task). *Needs:* CH4.7a.
- **CH4.7b2d2 The one-leaf path.** A tree without a far field (one leaf) built with only the steps a direct sum needs, bit
  for bit the FMM's; the one-leaf flagged runs' builds against `main` (three launches). *Needs:* CH4.7b2d1 (the same build
  steps; one session).

Both on the priority list under item 2, as CH4.7b2d was. CH4.7b2d stays the parent of both (ticked with the second);
CH4.7b2b's *Needs* names CH4.7b2d, unchanged.

## Goal

Size each rank's pool by the work its plan gives it rather than by its points, so that a small tree whose work per point is
high (W3 at kD = 10, 10⁻⁸ on x86: every V pair converted to P2P) gets the threads its work can use, and one whose work is
low does not pay for threads; every output bit for bit.

## Acceptance

Proposal §10 CH4.7: "the build's fixed steps reduced on small trees (the pool's threads capped by the work, …), bit for
bit". The roadmap's *Done when* for CH4.7b2d, this sub-task's part: "the pool's threads capped by the planned work rather
than the points (CH4.7a §3–§4: Kathleen's W3 at kD = 10, 10⁻⁸, all V pairs converted, 1.06 and 1.18 of the uncapped); …;
bit for bit; the flagged runs' builds against `main` (three launches)."

## Read first

- `tetraleaf-validate/results/helmholtz-ch4-7a.md` §1–§5 (G's reading, the cap alone, the parts), `docs/helmholtz/tasks/CH4.7a.md`.
- `tetraleaf-exec/src/helmholtz/fmm.rs` (`build`: the steps and the pool's place; `PointsPerThread`, `capped_threads`);
  `fmm/build.rs` (`agreed_pool`, `near_prices`' pool uses on raised levels, `operator`'s `with_pool`, `yukawa_chosen`,
  `replan_after`, `agreed_level_costs`).
- `tetraleaf-exec/src/cost/helmholtz.rs` (`HelmholtzCosts::level_costs`, `LevelCosts::cost`, `TableBuildCosts`);
  `cost.rs`' `level_counts`; `operator.rs`' `planned_level_work_counting`, `with_pool`, `modelled_table_builds`;
  `operator_diagonal.rs`' `DiagonalCosts::plane_wave`.
- `helmholtz/machine.rs` (one table per class); `tests/helmholtz/machine.rs`.

## What the record shows

- The points cap (CH4.7a) gives min(T, ⌈n / G⌉), n the most points one rank passes, G 1024 (AVX-512), 512 (AVX2), 256
  (NEON). Its one loss on AVX-512 is W3 at kD = 10, 10⁻⁸ (4 × 10): the V rule converts every V pair (16.3 million near
  interactions on 8,064 points), the cap leaves 2 threads per rank, the evaluation 5.5 → 11.6 ms (1.06 of the uncapped;
  AVX2 at G = 1024 1.18). Its gain is the pool and scratch of threads a small tree cannot use (locust 0.73, AVX-512 0.93).
- The pool is first used before the plan only on raised levels (`near_prices`' V shapes per leaf, Yukawa's wave counts)
  and, from step 6, by the operator (tables, scratch per thread), Yukawa's chosen price and the `Global` weights' counts.
- The cost model per level and kind (`HelmholtzCosts`, CHA.7d3) prices every kind per counted unit in thread-ns per class;
  `TableBuildCosts` (CH4.7b1b) prices the tables' build per family and level at one thread, from the planned degrees and
  forms (Batched p⁵, the diagonal form, the waves and their quadrature by κ and precision, RCR's M2L tables).

## Changes

All in `tetraleaf-exec/src/helmholtz/` and `cost/helmholtz.rs` (Helmholtz's paths), the harness in `tetraleaf-validate`, the
runs in `tools/helmholtz/`. Laplace's paths, `tetraleaf-plan` and `tetraleaf-tables` untouched.

1. **The planned work of a rank** (`cost/helmholtz.rs`, a crate function, and `HelmholtzOperator`): W, in seconds at one
   thread, the modelled time of the build's pool work and one evaluation on this rank's plan:
   - the evaluation: Σ_l `LevelCosts::cost` over `level_counts` of the plan in hand (step 6's), with the class's
     `HelmholtzCosts` (dipoles priced as the cut prices them) on `planned_level_work_counting` with **no waves counted**
     (the quadrature's α counts are the build's dearest fixed step on small trees, CH4.7a §6; counting them here would build
     each level's quadrature twice, CH4.7b2c's subject), and a waves level's M2L priced instead per box with a V row by the
     time rule's per-box model at its degree p_w (`DiagonalCosts::plane_wave`, the class's, the same thread-ns);
   - the tables: the planned levels' `TableBuildCosts` (Batched's matrices, the diagonal form's at its classes, the waves'
     tables and quadrature on levels with V pairs, RCR's M2L tables on RCR levels with V pairs), counted once per rank (an
     overestimate under `NodeTables::PerNode`, named in the docs).
   W is agreed as the largest over the ranks (one all-reduce of one value, on every rank), so every rank builds the same
   count, as under the points cap.
2. **The cap** (`rules::work_capped_threads(threads, work, per_thread)`, beside `capped_threads`): min(T, max(1,
   ⌈W / w⌉)), w the class's **modelled seconds per thread** (`MachineConstants::work_per_thread`, `helmholtz/machine.rs`,
   fitted below; AVX2 its own row as G's). A new setting `HelmholtzTuning::work_per_thread(WorkPerThread)`:
   `Machine` (the class's w), `Seconds(f64)` (the calibration's grid and tests), `Off` (the points cap alone, CH4.7a's
   build). Its default is `Off` until the reading below passes per class; where it passes, `Machine` becomes the default
   (one commit, after the runs), and a class whose reading fails keeps the points cap (the `Machine` value then resolves
   to `Off` on that class: `MachineConstants::work_per_thread: Option<f64>`). `Display`/`FromStr` in `names.rs`.
3. **The pool's place.** With the work cap on: the pool is built after step 6 (the operator's settings, before
   `with_pool`, which moves out of `operator` to there), on W of step 6's plan, before `yukawa_chosen`, `replan_after` and
   the tables, which use it. Where a step before the plan uses the pool (raised levels' V shapes, Yukawa's wave counts in
   `near_prices`; agreed conditions), that step builds the points cap's pool first (CH4.7a's), and step 6 replaces it only
   where its count differs from the work cap's. With the work cap `Off` the pool is where CH4.7a put it (after step 2),
   so `Off` is today's build step for step. The build part "pool" sums both pools' builds; `report().threads()` the final
   count; a new report getter `pool_work()` gives the agreed W (and the per-thread value read).
4. **The harness.** `Case::work_per_thread` (`Off` in `Case::new`, the library's in `Case::defaults`),
   `--work-per-thread machine|off|<seconds>` in `helmholtz_flags` (its table, tests, `apply`), `Row::pool_work` and a
   build-table column "pool work s" after the existing ones; `check_defaults` holds `Case::defaults` to the builder.
5. **Runs and tables.** `tools/helmholtz/ch4-7b2d1-runs.sh` (from `ch4-7a-runs.sh`, the gate copied from
   `ch2-1d3c2-runs.sh`'s line as that script's) and `ch4-7b2d1-tables.py` on `tools/helmholtz/common.py`.

Bytes moved: none changes (the pool's size changes no exchange, residency or copy; one all-reduce of one f64 per build).
Conventions: none. Dependencies: none. `tetraleaf-plan`'s interface: unchanged.

The calibrations made under the points cap, each said in the report to bind or not: CH4.7a's G (kept: the early pool and
`Off`); CH4.7b1b's FMM-build check of `TableBuildCosts` (x86's diagonal and waves 1.3–1.7× at the threads they run on,
the load factor CH4.7b2a fits on those builds: their cases' threads under the work cap listed); CH4.7b1c's scores (its
cases are large; the cap's threads on them listed). No fitted constant of the cost model reads the thread count.

## Tests that prove it

Against the trusted path: the uncapped build (`PointsPerThread::Off`, `WorkPerThread::Off`), bit for bit.

1. `rules`' unit test and doctest of `work_capped_threads` (the bounds, 0 work, no cap); `tests/helmholtz/machine.rs` pins
   w per class (the partition: AVX-512 and scalar x86's, AVX2 its own, NEON its own).
2. `the_pool_work_is_the_models` (`tests/helmholtz/`, no MPI, or in `check_thread_cap` if it needs a plan): the report's W
   equals the cost model over `report().level_counts()` with no waves counted plus the per-box waves term plus
   `modelled_table_builds` of the built operator's levels with V pairs, recomputed from public items, to rounding.
3. `check_thread_cap` (`helmholtz_fmm`, the cube and the sphere) extended: under `WorkPerThread::Seconds(w)` at several w
   the pool has the rule's threads from the agreed W, every output the uncapped build's bit for bit, at 2 threads asked and
   at 8, and on several ranks the one-rank FMM of the same settings bit for bit (`check_one_rank`).
4. The early pool replaced: a case with raised levels (`check_v_free_after_plan`'s sphere at 10⁻⁷, `helmholtz_near`) under
   the work cap at a w that gives another count than the points cap: the final threads the work cap's, outputs bit for bit
   the uncapped build's.
5. `check_defaults` (validate) and the builder's defaults (`check_defaults` in exec) once the default changes:
   `default_builder` names `WorkPerThread::Off` where a check needs the old threads.
6. `tests/helmholtz/names.rs`: the round trip of `WorkPerThread`; `helmholtz_flags`' tests of `--work-per-thread`.

## Checks

`/verify` (fmt; workspace Clippy; `cargo test --workspace` at opt-level 1; the MPI list at 2 and 4 ranks, the Helmholtz
FMM's four executables and `helmholtz_node`; `helmholtz_m2l` with `rustfft`; rustdoc; the Laplace protection: no Laplace
path changes). On Kathleen `check.sbatch root strict` (the workspace checks). The scripts' selftest and `shellcheck`.

## Machine runs

Kathleen (AVX-512, and AVX2 by `--p2p avx2`; one `singlenode` node, the slow nodes excluded) and locust (NEON, `GATE=1`),
release builds, BLAS at 1 thread, `helmholtz_accuracy --settings defaults --levels`, 1,000 samples, the slowest rank's
times, build plus one evaluation, median of three launches.

Cases. **Fit:** CH4.7a's (Kathleen: W1 and W2 at kD = 10, 10⁻³, 2 × 20 and 4 × 10; W3 at kD = 10, 10⁻³ 1 × 40 and 10⁻⁸
4 × 10; W4's sphere 10⁵, 4 × 10; locust: W2 at kD = 10, 10⁻³, 10⁻⁶, 10⁻⁸, 1 × 72; W3 at kD = 10, 10⁻³ and 10⁻⁶, 1 × 72;
W4's cube 10⁵, 4 × 18). **Held out:** CH4.5 §3.4's six rows (W1 and W2 at kD = 30 and W3 at kD = 10, both densities,
10⁻³) at the node's split on both machines, and two cases where ⌈W / w⌉ crosses T (where the rule's form changes: the cap
binding to not binding): W1 at kD = 50 and W3 at kD = 20 at 1 × T, 10⁻⁶. **Large:** CH4.5's (W1 and W3 at kD = 100,
10⁻⁶, 1 × T and the best split).

Stages (one setting per launch, A B B A order where two settings compare):
1. `threads`: every fit and held-out case with both caps off at t = 1, 2, 4, 8, 16, T, three rounds; each launch prints W.
2. `cap`: the work cap at the fitted w against the points cap, both from the branch's binary, A B B A A B.
3. `ab`: `main`'s binary against the branch's defaults, A B B A A B, on the fit cases (the flagged runs: the *Done when*).
4. `large`: the large cases, work cap and points cap, one launch each: the threads and checksums.

**How the reading is made (stated before the runs):**
- *w per class* (from `threads`, the fit cases only): for w in {0.25, 0.5, 1, 2, 4, 8} ms, each case's rule count
  t = min(T, ⌈W / w⌉) and its time (interpolated in log₂ t between measured counts, as CH4.7a), over the case's best measured
  time; per class the geometric mean; the smallest wins, a tie within 2 % going to the larger w (fewer threads). AVX2 takes
  its own reading (CH4.7a's question 1).
- *Adoption per class* (from `cap`, fit and held-out cases, medians of three): the work cap becomes that class's default if
  the geometric mean of build plus one evaluation, work cap ÷ points cap, is at most 0.97, no case is above 1.05 (and above
  its two settings' spreads), and `large` gives every large case the same threads (or, where they differ, times within
  1.03); else the class keeps the points cap and its w is recorded, opt-in.
- *The Done-when's comparison* (`ab`): the flagged runs' build and build plus one evaluation, branch ÷ `main`, reported per
  case; no threshold (it reads what the change gave), every checksum `main`'s.

## Constraints and risks

- Constraint 1: no Laplace path, table, layout or default changes; `fmm.rs` (Laplace's) untouched.
- Constraint 2 (determinism): the thread count changes no bit (CH4.7a); every rank builds the same count (W agreed).
- Constraint 7: the pool is built once per build, or twice only where an early pool exists and the counts differ.
- Constraint 9: w per class read through `MachineClass::of`; W agreed so mixed classes build alike.
- Risks: W's model is coarse (the waves per box, the tables per rank), so w absorbs its bias per class: the held-out cases
  read it. The early pool's double build on raised levels costs its spawn: measured on `check_v_free_after_plan`'s kind of
  case only if a flagged case has raised levels (W3 at kD = 10, 10⁻⁸ does: the report gives its two pools' time).
- Coordination: CH4.7b2a (fmm-lane-locust) changes the M2L choice in the same build; the rule here reads the planned
  forms, whatever chooses them. Timed runs on locust and Kathleen announced to it before they start.

## As built (changes after the plan)

- **The pool's place** (item 3): the plan built the pool after step 6 under a work cap, with an early points-cap pool
  only where a step before the plan ran on it. Kathleen's `large` stage showed W1 and W3 at kD = 100 at 1 × 40 evaluating
  1.20–1.28× slower at the same 40 threads; a diagnostic (jobs 693580–693582) found the late pool's threads starting on the
  build's NUMA node (41 busy threads on 21 physical cores) and spreading slowly. The rule now keeps CH4.7a's pool from
  step 2 and builds a new one only where the work cap's count differs by more than an eighth (report §4; the eighth after
  the self-review's W1 at kD = 50, 39 → 40); the lazy early pool is gone. Every stage was rerun on the final code.
- The self-review (a subagent): the cap, W and the pools' counts agreed in one all-reduce on every rank (a mixed-class
  job would have hung), the model test `pool_work_model` (one rank, 10⁻⁹), `check_defaults`' two threads named, NaN W
  caps nothing, a pruned waves level prices no waves, docs. `pool_work()` gives W alone (not the per-thread value the plan
  named), and W lives in `fmm/build.rs` rather than `cost/helmholtz.rs`.
- `large-ab` (A B B A A B on the large cases) added to the runs; the tables keyed by class (AVX-512 and AVX2 share names).

## Decisions taken as recommended

Under the lane rules of 2026-12-17 (#405: "every question takes the recommended option"), recorded here and in the PR:

1. The split of CH4.7b2d into CH4.7b2d1 and CH4.7b2d2, both on the list (this plan).
2. AVX2 keeps the points cap: its reading chose 4 ms on the final code (8 ms under the first placement; the plan's tie
   rule) and the adoption failed at both (W1 at kD = 10, 1.26 and 1.24); no re-reading at AVX2's best mean (2 ms), which
   would change the reading after the data. 4 ms stays opt-in.
3. The pool's placement as built (above): the evidence called for it; the large cases unchanged.
4. NEON's default by the same readings once locust's runs read; until then the points cap.

## State (checkpoint 2026-12-17 23:35)

- Draft PR #406. Code, tests and Kathleen's runs are done on the final code (c11f8c2c; report 20e7cbe4). x86's
  `WORK_PER_THREAD_X86` is `Some(8e-3)`; AVX2 and NEON are `None`.
- To resume:
  1. When locust is free (`/Volumes/data/agentt/projects/fmm-slots.md`: this lane is second in the queue, after the
     locust lane's CH4.7b2a), sync to locust and build release.
  2. Run `GATE=1 tools/helmholtz/ch4-7b2d1-runs.sh /data/ucahtbe/fmm/runs/ch4-7b2d1/neon threads <bin>`, then read w with
     `ch4-7b2d1-tables.py threads`.
  3. Run `W_SECONDS=<w> … cap` and `large-ab`, then read the adoption with `ch4-7b2d1-tables.py cap`.
  4. If NEON passes: set `WORK_PER_THREAD_NEON`, pin it in `the_work_per_thread_by_class`, and run `ab` against a
     c824185c build on locust.
  5. Fill in report §5, the roadmap tick, the progress entry and the PR. Merge origin/main, mark the PR ready, and merge
     on green.
  6. Write the handoff memory, message fmm-8a "CH4.7b2d1 merged (#406), next group-c", and stop.

## Pending runs

- Kathleen: `check.sbatch root strict`, job 693589 on c11f8c2c: passed (fmt, Clippy root and workspace, tests at opt-level
  1, rustdoc; 2,607 s, node-c11a-026).
- locust: both release builds done (branch `/data/ucahtbe/fmm/tbetcke/h-ch4-7b2d1`, `main` c824185c
  `/data/ucahtbe/fmm/detached-c824185c`). locust held in the ledger from 00:06. `threads` started 00:06, PID 1383593,
  out `/data/ucahtbe/fmm/runs/ch4-7b2d1/neon/threads` (log `neon/threads.log`, `neon/runs.log`): done 00:14, NEON's w
  4 ms (1.108 against 2 ms's 1.092). `cap` (4 ms), `large-ab`, `ab` started 00:16, PID 1406294, log `neon/rest.log`.
- locust (NEON): `threads`, `cap`, `large-ab`, `ab` (above). Waits: NEON's default, report §5, the PR's readiness.

## Open questions

None (the lane rules take each as recommended).
