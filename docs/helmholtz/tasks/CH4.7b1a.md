# CH4.7b1a No wave count on a level without V pairs

Started 2026-12-17 on `tbetcke/h-ch4-7b1a` (`/next-task CH4.7b1`, item 2 of the priority list after H9). Roadmap: "CH4.7b1a
No wave count on a level without V pairs" (CH4.7b1 split at this plan). Proposal: §10 CH4.7 (its first part: "the build's
fixed steps reduced on small trees … bit for bit"); §2 constraints 1, 2, 7, 9.

## The split (at this plan)

CH4.7b1 as written holds three pieces of work of different kinds: a change to the build (its Also from CH4.7a §6), a new
operator-free harness with a fit of constants per class on two machines, and a timing campaign of the time rule's choices
per level on two machines. The skill's size rule ("a new operator plus measurements on several machines") splits it:

- **CH4.7b1a** (this record): the build computes no quadrature for a level that runs no V pair (CH4.7a §6's second half).
- **CH4.7b1b**: the tables' build cost per form and level, fitted per machine class, the quadrature a term of its own
  (CH4.7b1's *Done when* and the first half of its Also).
- **CH4.7b1c**: the time rule's choices scored per level outside its fit (A10, CH4.6a2 §5–§6).

All three stay under item 2 of the priority list; CH4.7b2 needs the three. No §10 row changes (sub-tasks of CH4.7).
CH4.7b1a goes first: it moves the flagged runs' builds that CH4.7b1b's out-of-sample check reads.

## Goal

A level with waves whose V pairs the near rules convert on every rank builds no quadrature in the build: the 40 ms of
Kathleen's W3 at kD = 10, 10⁻⁸ (CH4.7a §6) go, with every output, plan and assignment bit for bit.

## Acceptance

Proposal §10 CH4.7, the part of this sub-task: "the build's fixed steps reduced on small trees … bit for bit". The
roadmap's *Done when*: no quadrature for a level with waves that runs no V pair on any rank (CH8.5's left-out levels
count their waves only when a report asks; the assigned `Global` locals' weights count none for a raised level the second
plan leaves without V pairs, predicted from the first plan's pairs and held to the second plan's count by a debug
assertion); every output, plan and assignment bit for bit; the build's parts against `main` on CH4.7a's flagged runs on
Kathleen and locust, three launches, A B B A A B.

## What the record shows (CH4.7a §6)

- Kathleen's x86 V costs convert all 3,096 V pairs of W3 at kD = 10, 10⁻⁸ at level 2, a raised waves level, after the
  plan. CH4.7a builds no waves' tables there (`with_v_free_levels`), yet 40 ms remain: `Quadrature::new`'s α counts,
  node by node (64 steps of ρ, Miller's recurrence per node), which only the level's wave count needs.
- At 1 rank they sit in the tables' split (`split_waves`: the left-out level's `(precision, waves)`, CH8.5's, which
  `plane_wave_waves` and `level_work` report); at 4 ranks in "replan": the assigned `Global` locals' weights
  (`agreed_level_costs` → `planned_level_work` → `wave_counts`) count every level with waves before the second plan exists,
  so before the level is known to be V-free (job 693349: 39.5 ms at 4 × 10, 15 µs at 1 × 10).
- A wave count changes no output or plan: in the cost model it multiplies a V entry's or a box's M2L price
  (`global_weight`: `alpha[M2l] · v_entries + m2l_box` where `v_entries > 0`), and a V-free level has no V entry.

## Read first

- `tetraleaf-exec/src/helmholtz/operator_plane_wave.rs`: `split_waves`, `wave_left_out`, `v_free`.
- `tetraleaf-exec/src/helmholtz/operator.rs`: `wave_counts` (the operator's cache by κ and precision), `plane_wave_waves`,
  `plane_wave_precision`, `level_work`, `planned_level_work`, `m2l_on`.
- `tetraleaf-exec/src/helmholtz/fmm/build.rs`: `replan_after` (the raised levels, `v_pairs_after`, the second plan with the
  rule, `v_free` after it), `agreed_level_costs`; `cost/helmholtz.rs`' `global_weight`.
- `tests/helmholtz_near.rs`' `check_v_free_after_plan` (CH4.7a), `tests/helmholtz/plane_wave.rs`' left-out checks (CH8.5).

## Changes

All in `tetraleaf-exec/src/helmholtz/` (Helmholtz's paths); Laplace's paths, `tetraleaf-plan` and `tetraleaf-tables`
untouched.

1. **CH8.5's left-out levels count on demand.** `split_waves` records a left-out level's precision alone; its wave count
   comes from the operator's cache (`wave_counts`, keyed by κ and precision), filled on the first report that asks
   (`plane_wave_waves`, and through it `level_work`), never in the build. What those getters return is unchanged (the
   count is the same function of κ and the precision).
2. **The `Global` weights count no V-free level.** In `replan_after`, where the rule is assigned on several ranks, the V
   pairs the final plan will keep are counted per level on each rank from the first plan and summed (one all-reduce, on
   every rank under the rule): on a raised level the first plan's pairs that the second plan's V rule (`v_pairs_after`)
   keeps, on every other level the first plan's pairs (the final plan's rule there is the first's); a level with none is
   predicted V-free. (Amended after the self-review: the first draft predicted only the raised levels, which left a
   waves level V-free in the first plan counted.) `agreed_level_costs` then takes the levels to price without waves
   (`planned_level_work` with a mask, crate-private): on a predicted V-free level the M2L work counts 0 waves. Every box
   there has `v_entries` 0 in the second plan, so `global_weight` never reads that level's M2L constants and every weight,
   assignment and plan is unchanged. The second plan's own count (CH4.7a's `v_free`) stays the truth for the tables; a
   debug assertion holds the prediction to it on the raised levels (agreed values on every rank, so it fails on all or
   none). This rests on the second plan's V lists lying within the first's (the comment of `replan_after`, CH4.3b2b):
   its V pairs on a level are the first plan's that `v_pairs_after` keeps. The assertion compares the levels' emptiness,
   which is what the weights read, not the lists themselves.
3. Under the test hook `m2l_tables_everywhere` nothing is left out and every level counts its waves (the trusted path).
4. Yukawa under Auto still counts every candidate level's waves before the tables: its choice reads them (CH2.1d3b).

The operator's report getters keep their values; no public API changes but a test hook: which levels the cache holds
(`HelmholtzOperator::counted_wave_levels`, public and `#[doc(hidden)]`, as the integration test needs). The work-weighted
cut (`work_cut`, off by default) still counts every level's waves: it weighs the blocks before any plan with V lists of
the final rule exists.

Bytes moved: none changes (no exchange, residency or copy is touched). Conventions: none. Dependencies: none.
`tetraleaf-plan`'s interface: unchanged. Defaults: none changes, so no calibration re-opens.

## Tests that prove it

In `tests/helmholtz_near.rs` (CH4.7a's `check_v_free_after_plan`, the near-rule family; 1, 2 and 4 ranks in CI):

- **No count in the build.** On the case whose raised waves level the rule empties (`DEAR_WAVES_BOX`): after the build the
  operator's cache holds no count for the V-free level (`counted_wave_levels`), at every rank count (1 rank: CH8.5's
  left-out count; 2 and 4 ranks: also the weights under `GlobalAssignment::Assigned`, `default_builder`'s); then
  `plane_wave_waves` gives the count of the `m2l_tables_everywhere` build, and `level_work` equals its level work.
- **Bit for bit.** The outputs (φ, ∇φ) equal `m2l_tables_everywhere`'s (unchanged from CH4.7a) and, at 2 and 4 ranks, the
  one-rank FMM's (`check_one_rank`); the assigned `Global` locals (`report().global_locals()`) equal those of the
  `m2l_tables_everywhere` build, which counts every level.
- **The prediction.** The debug assertion runs in every debug build of every test with raised levels under `Assigned`
  (CI's opt-level 1 keeps debug assertions).
- Every existing check stays passing, CH8.5's left-out checks (`the_waves_only_where_v_pairs`, `check_wave_tables`)
  among them.

## Checks

`/verify`: fmt, Clippy (default, examples, workspace all targets), docs, `cargo test --workspace` at opt-level 1, the MPI
list at 2 and 4 ranks, the debug-time check of `helmholtz_near`; `cargo clippy -p tetraleaf-exec --all-targets --features
cpu -- -D warnings`. Laplace's protection: no Laplace path changed (the diff names the files).

## Machine runs

`tools/helmholtz/ch4-7a-runs.sh ab <main> <branch>` (CH4.7a's stage, reused: `helmholtz_accuracy --settings defaults
--levels`, release, BLAS threads at 1, A B B A A B, three launches per binary) on CH4.7a's cases: Kathleen's five flagged
runs (one job, `--exclude` the slow nodes) and locust's six (`GATE=1`). Tables by `tools/helmholtz/tasks/ch4-7a-tables.py ab`.

**Reading (stated before the runs).** The change only removes work, so it is adopted on correctness alone; the runs
report it. Per case: the median build and build plus one evaluation, branch ÷ `main`, and the build's parts ("replan",
"operator"). Expected: Kathleen's W3 at kD = 10, 10⁻⁸ loses about 40 ms of its build at 4 × 10; every other case within
the launches' spread (no V-free level there). Every checksum the same.

## Constraints and risks

- Constraint 2 (bit for bit): the prediction feeds only constants that no weight reads; the tests compare the assignment
  and outputs with the trusted path.
- Constraint 7 (collectives agreed): the new all-reduce is on every rank where the plan is built again (`replanned` is
  agreed), in the same place for all.
- Constraint 1: no Laplace path changes.
- Risk: the prediction differs from the second plan (a V pair the second rule keeps that the first plan did not hold). The
  debug assertion catches it in every test; in release it would only price that level's boxes without waves (rows, not
  bits).

## Pending runs

None. Kathleen jobs 693398 (the first draft, superseded), 693399 (the A/B) and 693400 (the first evaluation's P2P);
locust under the quiet gate, 12:26–12:28 GMT. Report `tetraleaf-validate/results/helmholtz-ch4-7b1a.md`.

## Outcome

- Kathleen, W3 at kD = 10, 10⁻⁸, 4 × 10: build 47.5 → 6.7 ms, build plus one evaluation 0.35 of `main`'s, 0.99 of FMM3D's
  call (CH4.7a: 2.85); the other Kathleen cases 0.98–1.02, locust 1.008 (within the spread); every checksum the same.
- The case's level 2 is V-free in the first plan (not raised): CH4.7a §6's reading corrected (report §4).

## Deviations

- The prediction widened after the self-review from the raised levels to every level (the first draft's A/B, job 693398,
  saved nothing on the case; report §4).
- A job added after the data (693400): the branch's first evaluation's P2P 20 % slower than `main`'s on that case, gone by
  the third evaluation (warm-up after a shorter build; report §3).
- Wording of the plan corrected after the self-review (the observer a public doc-hidden hook; the assertion compares
  emptiness).
- A second check (`helmholtz_m2l`'s `check_wave_tables`) added for the levels V-free in the first plan, which the plan's
  one check did not reach.

## Open questions

None.
