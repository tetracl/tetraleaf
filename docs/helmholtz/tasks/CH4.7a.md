# CH4.7a The build's fixed steps on small trees

Started 2026-12-17 on `tbetcke/h-ch4-7a` (`/next-task CH4.7`, item 2 of the priority list after H9). Roadmap: "CH4.7a
The build's fixed steps on small trees" (CH4.7 split at this plan). Proposal: §10 CH4.7 (the row added at this plan);
§2 constraints 1, 2, 7, 9.

## Decisions taken at the plan (the user, 2026-12-17)

1. The split: CH4.7a, CH4.7b1, CH4.7b2 on the priority list, CH4.7c (the leaf rules, A9 and A11) off it: "a, b1, b2 on;
   c off (Recommended)".
2. CH4.7b2's form choice weighs the build against n evaluations, n = 1 by default and settable: "n = 1, settable
   (Recommended)".
3. A §10 row CH4.7 (proposal §10 and Appendix A, in this PR): "Add a CH4.7 row (Recommended)".

## Goal

Cut the steps every build pays whatever its size where a small tree pays them for nothing: a pool and scratch sets for
threads the work cannot use, and M2L tables on levels left with no V pair. Every output stays bit for bit.

## Acceptance (proposal §10, CH4.7, the part of this sub-task)

"the build's fixed steps reduced on small trees (the pool's threads capped by the work, no M2L table where no far pair),
bit for bit". The roadmap's *Done when* for CH4.7a: the pool timed apart from the settings, and the build's parts measured
on the nine flagged runs of CH9.1c §3 and on W2 at kD = 10 on locust (A31); the pool's threads capped by the work, the cap's
constant fitted on build plus one evaluation on Kathleen and locust and never binding on CH4.5's large cases; a level left
with no V pair builds no M2L table; every output the uncapped build's, bit for bit, at every rank and thread count.

## Read first

- `tetraleaf-validate/results/helmholtz-ch9-1c.md` §3 (the nine traces), `helmholtz-ch4-5.md` §3.4; review 2026-12-16 A31.
- `tetraleaf-exec/src/helmholtz/fmm/build.rs`: `agree_settings` (steps 1–2; the pool is built in step 1), `tables` (step
  8), `replan_after` (step 9: the V rule after the plan on the raised levels, then the assigned `Global` locals).
- `tetraleaf-exec/src/helmholtz/operator.rs`: `select_tables_on` (the choice and the build in one), `make_scratch_sets`
  (one set per pool thread, each sized for the largest table level), `planned` / `planned_level_work` (the choices from the
  settings alone, CHA.7e2), the RCR tables' `read` mask (no V-pair filter); `operator_plane_wave.rs`'s `split_waves` and
  `v_free` (CH8.5: the waves left out of V-free levels on the agreed counts).
- `tetraleaf-exec/src/driver.rs`' `Execution` (Laplace's; not changed).

## What the record shows

- locust, W2 and W3 at kD = 10, 10⁻⁶, 1 × 72 (1,276 and about 4,000 points): scratch 4.9–6.8 ms of a 14–15 ms build, a
  pool and 72 scratch sets for trees of 8–64 leaves.
- Kathleen, W1 and W2 at kD = 10 (one leaf, 2 × 20 and 4 × 10): settings 1.4–2.1 ms (the pool of 20 or 10 threads, the
  node's split, two all-reduces), scratch 0.5 ms, replan 0.4 ms.
- Kathleen, W3 at kD = 10, 10⁻⁸ (4 × 10): plane-wave tables 41 ms of a 50 ms build, and no M2L time at level 2. On the M6
  (NEON, a correctness run read for its counts only) the same case keeps 1,711 of level 2's 3,096 V pairs after the V
  rule after the plan (crossover 4,026), which runs in step 9, after the tables of step 8. On x86's V costs the rule
  appears to convert them all, so the tables serve no pair. The first Kathleen run checks it ("Near pairs").

## Changes

All in `tetraleaf-exec/src/helmholtz/` (Helmholtz's paths), with the harness in `tetraleaf-validate`; Laplace's paths
(`driver.rs`, `pipeline.rs`, `fmm.rs`) and `tetraleaf-plan` untouched.

1. **The pool after step 2, capped by the work.** `agree_settings` builds the pool after step 2's all-reduce, which already
   agrees the largest rank's points (sources plus targets, `agreed[0]`): threads used = min(`threads`, max(1, ⌈n / G⌉)),
   n that largest count, G a constant per machine class in `helmholtz/machine.rs` (`MachineConstants::points_per_thread`,
   NEON and x86 fitted below). No new collective. MPI's threading check stays where it is, on the requested count. A
   new `HelmholtzTuning::points_per_thread(Option<usize>)`: `None` no cap (today's build, the trusted path and the
   calibration's setting), the default the class's G. `HelmholtzFmmBuilder::threads` documents "at most"; a getter (or
   the existing report) gives the threads used. The pool's build gets its own timing field, `HelmholtzBuildTimings::pool`,
   after the existing fields (the harness's rule).
2. **No M2L table on a level left with no V pair.** The V rule after the plan (step 9's first half) moves before the tables:
   its crossover reads the M2L, degree and diagonal shape of each level, which the unbuilt operator gives from the
   settings (`planned`, as the work-weighted cut does since CHA.7e2), so the second plan is built before step 8. The
   operator takes the final plan's agreed V pairs per level as a leave-out mask only (a new setter beside CH8.5's counts):
   every family (the waves, Batched's matrices, Dense and Classes, the diagonal form, RCR's M2L tables and blocks) leaves
   out such a level's tables, scratch and buffer, while its M2L choice, degrees, classes and cost stay those of the first
   plan's shapes, as CH8.5 keeps them. The level call of such a level returns before any table read.
   `m2l_tables_everywhere` stays the trusted path. The assigned `Global` locals' plan (step 9's second half) stays after
   the tables, unchanged.
3. **The harness.** `Case::points_per_thread` (`None`, no cap, in `Case::new`, which keeps the earlier reports' runs; the
   library's in `Case::defaults`), `--points-per-thread n|off` in `helmholtz_flags`, the build table's column "pool s"
   after the existing ones, and a column for the threads used; `check_defaults` holds `Case::defaults` to the builder.

Bytes moved: none changes (no exchange, residency or copy is touched; the leave-out only skips work).

Conventions: none. Dependencies: none. `tetraleaf-plan`'s interface: unchanged.

## Tests that prove it

All in the core family (`tests/helmholtz_fmm.rs` through `helmholtz_common/`, at 1, 2 and 4 ranks in CI) unless named,
each against its trusted path:

- **The cap, bit for bit.** A small W1-like case (about 3,000 points) at 2 and 4 threads with the cap on (G small enough to
  bind) against `points_per_thread(None)`: the outputs bit for bit (φ and ∇φ, the checksum), and the threads used as the
  rule gives; on several ranks against the one-rank FMM (`check_one_rank`). A unit test of the rule (`tests/helmholtz/`):
  n = 0, n < G, n = G, n ≫ G·threads, threads = 1.
- **The leave-out, bit for bit.** A case whose raised waves level loses every V pair to the rule after the plan (the V costs
  named so that P2P wins on every class, `v_costs`): no plane-wave table on that level (`TableBuild` reports), and the
  output bit for bit that of `m2l_tables_everywhere`; the same for an RCR level and a Batched level with no V pair
  (`OverrideM2l` naming the family), against `m2l_tables_everywhere`. The existing `check_wave_tables`,
  `the_waves_only_where_v_pairs`, `check_m2l_tables` and `check_translations` stay passing.
- **The step order.** The second plan built before the tables equals today's second plan: the V pairs per level and the
  near pairs the same (`level_counts`) on the cases of `check_v_after_plan`, and its outputs bit for bit.
- `check_defaults` (the builder's default holds the cap), `check_build_timings` (the new field in the sum).
- Every existing Helmholtz check and the device's (`helmholtz_device`, the CPU runtime) passes unchanged: the device path
  reads the host operator's tables, so a left-out level must be one the device skips too.

## Checks

`/verify` (fmt, Clippy default and workspace, `cargo test --workspace` at opt-level 1, docs, the MPI list at 2 and 4 ranks,
the kernels' CPU-runtime `helmholtz_device`), and `cargo clippy -p tetraleaf-exec --all-targets --features cpu -- -D
warnings`. Laplace's protection: no Laplace path changed (the diff names the files).

## Machine runs

`tools/helmholtz/ch4-7a-runs.sh` (stages) and `tools/helmholtz/tasks/ch4-7a-tables.py` on `tools/helmholtz/common.py`; `helmholtz_accuracy
--settings defaults --levels`, release, BLAS threads at 1, the split and threads named, `GATE=1`.

- **Cases.** The nine flagged runs of CH9.1c §3 at their splits: Kathleen W1, W2, W3 at kD = 10 (10⁻³; W3 also 10⁻⁸) and
  W4's sphere at kD = 10, 10⁻³; locust W2, W3 at kD = 10 (10⁻⁶; W3 also 10⁻³) and W4's cube at 10⁻³; plus W2 at kD = 10 on
  locust at 10⁻³ and 10⁻⁸ (A31). For the cap's check, CH4.5's large cases at their best split and 1 × N (W1 at kD = 100,
  W3 at kD = 100), one launch each, threads used and checksums only.
- **Stage `base`** (`main`, and the branch with the cap off): the build's parts and the "Near pairs" table, which confirms
  or refutes the conversion on Kathleen's W3 at 10⁻⁸.
- **Stage `threads`** (the branch, the cap off): each case at t = 1, 2, 4, 8, 16 and the split's full count, three launches
  per setting, one setting per launch, A B B A order; Kathleen one job, `--exclude` the slow nodes.
- **Stage `after`** (the branch, the defaults: cap and leave-out on) against `base`: three launches each, the same
  order.

**How the pass is read (stated before the runs).** For G on a grid {256, 512, 1024, 2048} per machine class, the rule's
thread count gives each small case a time from stage `threads` (the median of three launches of build plus one evaluation,
the slowest rank's). The class's G is the grid value with the smallest geometric mean, over that class's small cases, of
the ratio to the case's best thread count. A tie within 2 % goes to the larger G (fewer threads capped). G is at most 2048,
so the cap does not bind on any CH4.5 case of N ≥ 10⁵ at its splits (n ≥ 2·10⁵ / ranks, n / G ≥ the threads). The AVX2
class takes x86's G unless Kathleen's AVX2 run (the same stage with `--p2p avx2`) disagrees by more than one grid step;
then it gets its own. The leave-out needs no reading: it is bit for bit and only skips work. Stage `after` reports each
case's build and evaluation against `base`, median of three, with the spread; no time is asserted.

## Constraints and risks

- Constraint 1: no Laplace path changes; Laplace's `Execution` and pipeline are as they were. No D9 needed.
- Constraint 2: the thread count changes no bit (the crate's guarantee); the leave-out skips levels with no V pair, which
  contribute nothing. Tested bit for bit against the uncapped build and `m2l_tables_everywhere`.
- Constraint 9: the cap reads the agreed points per rank and the class, not the charges; it decides no output.
- Risk: moving the V rule after the plan before the tables needs the planned degree, M2L and shape to equal the built
  ones. CHA.7e2's `planned_level_work` already holds them equal (`the_planned_level_work_is_the_level_work_run`). Where a
  setting changes the choice between the two (a test hook), the old order stays.
- Risk: a reader of a left-out level's tables (the device path, the per-pair bodies, the diagonal level call's RCR pairs)
  panics. Every such reader sits behind the level's V-pair test, and the device and `pair_calls` checks run.
- Default changed: the threads used. Calibrations measured at the old default (the cost model's constants of
  CHA.7d3, fitted per thread-second; the near rules' constants) are counted per thread, not per pool, so they still
  bind. The report says so for each.

## Outcome

Report `tetraleaf-validate/results/helmholtz-ch4-7a.md`. G per class by the reading above: x86 1024 (AVX-512's 1.015,
within 2 % of 512's 1.009), NEON 256 (1.044); AVX2's own reading 512, one grid step away, so x86's by the rule (question
1). The cap alone: locust 0.732, Kathleen AVX-512 0.933, AVX2 1.055; against `main` locust 0.721, Kathleen 1.054; every
checksum the same; the cap binds on no large case. The V rule after the plan empties Kathleen's W3 at kD = 10, 10⁻⁸ (all
3,096 pairs), but its 40 ms are the waves' quadrature, which the level's choice and count need: the leave-out saves the
shift tables and buffers only (report §6); the quadrature goes to CH4.7b1 (an Also), the cap by work and the one-leaf
path to CH4.7b2 (Alsos).

## Deviations

- Implemented before its tests (the cap and the step order first, the tests on the same day before any commit): the
  plan's order "tests first" not kept; every test was run against the change and the trusted paths named above.
- locust's first `threads` run kept the cap on (the example's rows did not take the new field; fixed in 30fbf700) and
  NEON's G was first read from it (512); the valid rerun reads 256, and `ab`, `large` were rerun at 256 (report §8).
- Kathleen's first `threads` job ran a stale `tetraleaf-exec` (rsync mtimes); rerun after touching the files.
- G's reading interpolates in log₂ t where the rule's count was not measured.
- A stage `cap` added after `ab` (the cap apart from the leave-out and `main`'s millisecond cells); it decides nothing.
- `helmholtz_node`'s RCR case takes 8 points per leaf: at 32 its second level with stored M2L blocks had no V pair.
- CI's first run of #395 failed `check_plane_wave_split` (`helmholtz_m2l` at 2 and 4 ranks, `helmholtz_yukawa` at 4,
  `run-tests-rustfft`): on x86's runner G shrank a small scenario's pool of 2 threads to 1, and the check counts the split
  by child at 2 threads; the M6's NEON G (256) left 2, so the local MPI list passed. `helmholtz_common`'s `default_builder`
  now names `PointsPerThread::Off`, the crate's rule for a new default (its old value named there), so its checks see the
  threads they ask for on every class; `check_thread_cap` checks the cap.
- Tests of the plan not written: no leave-out check of an RCR or a Batched level against `m2l_tables_everywhere` (RCR's
  tables on levels without V pairs are covered by `helmholtz_node`'s RCR case and every Helmholtz test's output; Batched
  never takes such a level, its columns being 0); no test of the step order by `level_counts` (the debug assertion holds
  the planned degrees and M2L to the built ones in every debug test, and every checksum of the report's runs is
  `main`'s). "Where a setting changes the choice the old order stays": no setting does, and no old order is kept.
- The assigned `Global` locals' plan moved before the tables with the rest of `replan_after` (the plan said it would stay
  after): its weights already read the planned level work, so nothing changes; `planned_levels` and the planned level work
  now run before the tables' `check_range` refusal (the work cut already did).
- The leave-out is narrower than the plan's "every family": the waves' tables on a level the rule after the plan empties
  (the only levels it can empty) and RCR's M2L tables and blocks on every level without V pairs; the matrix families and
  the diagonal form already choose no such level from the first plan's counts.
- `helmholtz_accuracy`'s table "Build" prints to the microsecond below 0.1 s (CH9.1c2's `compare` rule).
- Two empty files (`docs/helmholtz/tasks/CHA.5g.md`, `tetraleaf-exec/src/helmholtz/fmm/report.rs`) created by a `touch`
  of `git diff --name-only origin/main` after another worktree's fetch, removed before the merge of `origin/main`.

## Pending runs

None.

## Open questions

Signed off by the user, 2026-12-17: "mark it ready now, Q1 as recommended" (AVX2 its own 512, in `machine.rs` and its pin).

1. AVX2's points per thread: its own reading gives 512 (geometric mean 1.017 against the best thread count; 1024's
   1.110), one grid step from x86's 1024, so the plan's rule gives it 1024, where the cap alone measures 1.055 (W3 at
   kD = 10: 1.11 at 10⁻³, 1.18 at 10⁻⁸). *Recommended:* AVX2 its own 512 (a change to `machine.rs`'s AVX2 table and the
   pin, no rerun: `threads` read it). Alternative: keep the rule's 1024.
