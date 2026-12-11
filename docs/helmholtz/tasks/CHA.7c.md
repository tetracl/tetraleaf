# CHA.7c One timing wrapper and one operator wrapper

Started 2026-12-10 on `tbetcke/h-cha-7c`. Roadmap: "CHA.7c One timing wrapper and one operator wrapper. Split from
CHA.7 on 2026-12-10. Review 2026-12-03, L11: one per-(level, kind) timing wrapper over any `FmmOperator`
(`ExecOperator`'s `KindRecorder` and `delegate!` generic over the operator), the Helmholtz FMM's level calls through
it, its `kind_times` by literal index replaced by `OperatorKind`; CHA.7a's deferred merge: `pipeline::agree` and the
Helmholtz builder's `agree` one (generic over the error), the Helmholtz `Calls` and its `delegate!` merged with
`ExecOperator`'s. *Done when:* Laplace bit for bit and within D9 (the M6, locust, Kathleen); every Helmholtz output
bit for bit; the Helmholtz FMM's kind timings per level reported by the harness. *Needs:* CHA.7b. *Machines:* locust,
Kathleen." Proposal: no §10 entry (section HA); §2 constraint 1 (Laplace protected), constraint 2 (determinism).

## Goal
One per-(level, kind) timer for every level call of both FMMs, one `agree`, one way to dispatch an operator enum,
with no output bit changed and Laplace within D9.

## Acceptance (roadmap *Done when*, with constraint 1)
Laplace bit for bit and within D9 (the M6, locust, Kathleen); every Helmholtz output bit for bit; the Helmholtz FMM's
kind timings per level reported by the harness. D9 on locust and Kathleen only (the user, 2026-12-10: "Skip M6 D9").

## Read first
- Review `docs/reviews/2026-12-03-H2.md` L11 (checked against the tree on 2026-12-10: still two mechanisms,
  `ExecOperator`'s `delegate!` with `KindRecorder` in `tetraleaf-exec/src/fmm.rs` ~2652–2967, and
  `HelmholtzOperator`'s `m2l_times`, `p2p_times`, `kind_times: Vec<[Duration; 6]>` indexed 0–5 by
  `TIMED_KINDS` in `helmholtz/operator.rs` ~4740–4840).
- `pipeline::agree` (`pipeline.rs:214`, `FmmError`) and `helmholtz/fmm.rs:1647` (`HelmholtzFmmError`), the same body.
- `helmholtz/fmm.rs` `Calls` (Levels / Pairs) and its `delegate!`; `fmm.rs` `Engine` (Host / Device), matched inside
  `ExecOperator`'s `delegate!`.
- Consumers: `tetraleaf-validate/src/helmholtz_accuracy.rs` (`m2l_seconds`, `p2p_seconds`, `kind_seconds`),
  `tests/helmholtz_common/{checks,m2l}.rs`, `tests/helmholtz_{fmm,m2l,near}.rs`; `tetraleaf-bench` (Laplace's public
  `KindTimings`, unchanged).

## Changes
tetraleaf-exec, tetraleaf-validate. No convention, dependency or `tetraleaf-plan` change.

1. **The timing wrapper** (new crate-private module `tetraleaf-exec/src/kinds.rs`): `KindRecorder`, `CallClock`,
   `EventClock`, `LevelCall` and `level_call!` moved out of `fmm.rs` verbatim; a struct `Timed<O>` (`inner: O`, the
   recorder, the event clock) and the one `delegate!`, now `impl<O: TimedCalls> FmmOperator for Timed<O>`. A
   crate-private trait `TimedCalls: FmmOperator` holds what differs per operator, each with a default: `placement(kind)`
   (Host), `start_call` / `end_call` (the host clock; `Engine`'s override opens and closes device windows and syncs
   under `Synchronous`, the code of today's `ExecOperator::start_call`/`end_call`), and `untimed(kind, level)` (false;
   the Helmholtz operator's: a pruned level or an M2L left out, which return at once and are not timed today, so
   their times stay exactly zero). The order of the checks on the call path stays `mode != Off` first, so Laplace's
   default (`Off`) path is the same comparisons as today. `ExecOperator<T>` becomes `Timed<Engine<T>>`.
2. **One operator-enum dispatch**: a crate-private macro that implements `FmmSizes` and `FmmOperator` for an enum of
   operators by matching its variants; used by `Engine<T>` (Host / Device, the match moved out of today's
   `delegate!`) and the Helmholtz `Calls<T>` (Levels / Pairs, replacing its own `delegate!` and `FmmSizes`).
3. **The Helmholtz FMM through the wrapper**: its evaluator's operator `Timed<Calls<T>>` with the host clock always
   on (today's operator times are always on too); `HelmholtzFmm::kind_timings() -> KindTimings` (Laplace's public type:
   eight kinds by `OperatorKind`, per level, the calls counted) for the last evaluation, cleared at each `evaluate`.
   `HelmholtzOperator::{kind_times, m2l_times, p2p_times}` and `TIMED_KINDS` removed (question 1 below);
   `plane_wave_times` and `diagonal_times` stay in the operator (passes inside one M2L call, which no level-call
   wrapper sees), their docs pointing at the M2L entry of `kind_timings`.
4. **One `agree`**: `pipeline::agree` generic over the error through a crate-private trait (`fn other_rank() -> Self`)
   implemented by `FmmError` and `HelmholtzFmmError`; the Helmholtz copy deleted.
5. **The harness**: `helmholtz_accuracy` reads `m2l_seconds`, `p2p_seconds` and `kind_seconds` from
   `HelmholtzFmm::kind_timings()` (per evaluation, so no "before" subtraction for them); `Row` fields, their order and
   meaning unchanged (`kind_seconds` keeps its six kinds P2M, M2M, L2L, L2P, P2L, M2P, by `OperatorKind` now, the
   order named in the field's doc), so earlier reports' scripts read old and new outputs alike.
6. `tetraleaf-exec/CLAUDE.md`: the per-kind timing rule names `kinds.rs` and both FMMs; the Helmholtz line on the
   operator's timings shortened. No narrative.

Size estimate: 600–900 changed lines, mostly moves (two crates).

## Tests that prove it
- **Laplace bit for bit:** `tests/mpi_exec.rs` at 1, 2, 4, 8 ranks (every case through `evaluate_threaded`); the
  ignored `tests/multi_rank.rs` at 2, 4, 8 in release; `tests/invariance.rs`; the shadow host-data check; the kind
  timing tests (`kind_common/`, the ignored `accuracy.rs` `kind_timings`) unchanged and passing; the device path on
  the CPU runtime (`--features cpu --release`, the ignored gates), Metal's ignored tests by hand, CUDA's on locust
  (the windows move into `Engine`'s `TimedCalls`); D9's runs report the errors equal in every run.
- **Helmholtz bit for bit:** the four Helmholtz FMM executables and `helmholtz_node` at 1, 2, 4 ranks
  (`run-mpi-tests.sh`); `helmholtz_accuracy`'s checksums from this branch's binary against `main`'s on the M6 (the
  CHA.7a2 cases: real k, complex k, Yukawa under the defaults and under `Case::new`), and on Kathleen at 2 × 40.
- **The timings:** `check_leaf_sizes` and the pruning check (`helmholtz_common/checks.rs`) read
  `HelmholtzFmm::kind_timings()` by `OperatorKind`, their assertions as now (L2P and P2L timed where they have work;
  on a pruned level every kind zero; some unpruned M2L timed); a new unit test of `Timed` over a counting operator:
  an untimed call and an empty view are neither timed nor counted, every other call is, the level and kind as given,
  `Off` times nothing; `tetraleaf-validate`'s `check_harness` asserts `kind_seconds`, `m2l_seconds`, `p2p_seconds`
  have one entry per level and are positive where the plan has work. Mutation: `untimed` returning false fails the
  pruning check.
- **`agree`:** the existing error tests (`check_errors`, `mpi_exec`'s error cases) at 2 and 4 ranks (`OtherRank` on
  the ranks that did not fail).

## Checks
`/verify` (fmt, Clippy default / examples / workspace, tests at opt-level 1, docs, MPI list at 2 and 4, Laplace
protection); tetraleaf-exec's "Before finishing" for `Fmm`, the evaluator, the Helmholtz FMM and the device path
(`--features cpu,metal` Clippy, `cuda` check, cpu release tests and ignored gates, Metal by hand outside the sandbox,
locust's CUDA clippy and tests); `mpi_exec` at 8 and `multi_rank` at 2, 4, 8 by hand under a timeout;
tetraleaf-validate's clippy and tests (and `--features rustfft` clippy); `cargo check -p tetraleaf-bench`.

## Machine runs
D9 (constraint 1), as signed off and as run at CH2.0 and CH6.2i: five runs per side, A B B A A B B A A B, A `main`
(1b8a7aac, a detached worktree with its own target directory) against B the branch; each run `tools/bench/run.sh` at
N = 10⁶ on the cube, 10 timed evaluations after 2 warm-ups, host only, every core. The reading, fixed before the runs:
per row the spread is max − min of `main`'s five run medians; the branch fails a row if its median of medians is slower
than `main`'s by more than the spread (a failing row may be repeated once, both reported); faster passes with the
errors equal in all ten runs. Rows (13 per machine): CH2.0's twelve (`auto` f32 and f64 at p = 3, 6, 8; `dense`,
`classes`, `rotation` f32 and f64 at p = 6) with the bench's default `--kinds sync` (as CH6.2i: the timed path that
moves), plus `auto` f64 p = 6 with `--kinds off` (the library's default, untimed path).
- the M6: not run (the user, 2026-12-10: "Skip M6 D9"); named in the report as not run;
- locust: `tools/gh200/sync.sh`, then `remote.sh`; idle checked first;
- Kathleen: one `singlenode` job that builds both trees and alternates them (`run.sbatch`), plus a 2 × 40 job in `test`
  for `helmholtz_accuracy`'s checksums against `main`'s binary.
Not re-measured: the C3S.4 P2P gate (tetraleaf-simd unchanged), the device benchmarks (the device's default
evaluation runs no timer; its timed paths are covered by the device tests), the cost constants.

## Constraints and risks
- Constraint 1 binds: `fmm.rs`, `pipeline.rs` are Laplace's paths. The wrapper is monomorphised (no new dynamic
  dispatch); the call path of `KindTiming::Off` compares the mode and delegates as now; no table, layout, stride or
  driver touched. Risk: inlining across the new generic boundary (`Timed::m2l` → `Engine::m2l` → the operator); kept
  `#[inline]` where the old body was inline. A regression shows in D9's per-kind columns; fallback: Laplace left on its
  own `ExecOperator`, only the recorder shared.
- Constraint 2: timing is clock reads only; no output can change.
- The Helmholtz timings change in two small ways, both reported: the wrapper's clock wraps the dispatch of `Calls`
  (tens of nanoseconds per call), and under `pair_calls` (a test setting) the calls are now timed too.
- Removing `HelmholtzOperator`'s three timing methods is a public API change of the operator (question 1).

## As built (changes from the plan)
- `operator_enum!` implements `FmmOperator` only; `Engine` and `Calls` keep their own `FmmSizes` (both read one host
  operator, not the variant).
- The unit test of `Timed` over a counting operator was not written: a batch needs a `BoxIndex` and the plan's views.
  `kinds.rs` tests `KindRecorder` (`the_recorder_counts_and_clears`: counts, levels, `begin`, `Off`); the wrapper's
  filter is covered by the FMM checks (Laplace's kind-timing tests; `check_pruning`), and the mutation ran: `Calls::untimed`
  false on the level calls fails `check_pruning` ("a pruned level's expansions or calls", the M6, `helmholtz_fmm`).
- `HelmholtzOperator::skips` takes `pairs`: the pair bodies skip pruned levels but not an M2L left out (the
  self-review).
- D9's tables (`tools/helmholtz/cha-7c-d9.py`) compare the summary (untimed) and the kind table's mean evaluation
  (the `sync` build): the bench times its summary with the kinds off (the self-review). The part `off` repeats the
  untimed f64 p = 6 Batched case.
- Kathleen's checksums on one node, 40 × 1 and 1 × 40 (CHA.7a2's script maps ranks within one node), not 2 × 40.
- The checksum runs reuse `tools/helmholtz/cha-7a2-runs.sh` and `cha-7a2-compare.py`.

## Results
Report `tetraleaf-validate/results/helmholtz-cha-7c.md`: every output bit for bit (§2); D9 (§3) within noise on locust
and Kathleen but f32 p = 6 Rotation on locust and f64 p = 6 Rotation on Kathleen, each failing its repeat and equal with
both sides built with `-align-loops=64` (code placement; question 4, the PR's question 1); the harness's kind timings per level (§4).

## Pending runs
The M6, outside the sandbox (correctness, no timing), started 2026-12-11 01:05:
- `multi_rank` (ignored, release) at 2, 4 and 8 ranks, the branch alone, 10,800 s each
  (`mpirun … -n <P> target/release/deps/multi_rank-89ee73e56a44694b --ignored`): Laplace bit for bit to one rank at the
  C5.1 workload points. The first launch at 2 ranks, beside `main`'s and the CPU-runtime tests, reached the 3,600 s
  limit after 69 rows, every one equal to one rank.
- `cargo test -p tetraleaf-exec --features metal --release -- --ignored --skip equal_to_one_rank_at_the_workload_points`:
  the device windows' Metal path.

## Open questions
Asked at the plan (constraint 1), answered by the user on 2026-12-10:
1. The plan as written: "Go ahead (Recommended)".
2. `HelmholtzOperator::{kind_times, m2l_times, p2p_times}` and `TIMED_KINDS` removed in favour of
   `HelmholtzFmm::kind_timings()`: "Remove (Recommended)".
3. D9 on the M6: "Skip M6 D9" (locust and Kathleen only).

For sign-off in the PR:
4. Accept D9's two Rotation rows (locust f32 p = 6 +1.4–1.5 %, Kathleen f64 p = 6 +4.9–7.0 %) as code placement, as
   CH2.0's Kathleen rows were: only the M2L kind moves, both fail their repeat, and both are equal with aligned loops
   (recommended); or keep CHA.7c out until the M2L kernel's placement is pinned.
