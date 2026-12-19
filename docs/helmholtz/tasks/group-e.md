# Group E: CHA.8's `exchange.rs` split (C22), CH2.3e, CH8.6c

Started 2026-12-18 on `tbetcke/h-group-e` (Kathleen lane; `/next-task group-e`, the lane's last group). Roadmap: "The
merged groups (2026-12-17)", group E ("CH2.3e needs a send predicate per level, the one CHA.8 gives `LevelExchange::new`.
CH8.6c has no caller: closed if the recommendation is to close it."). Proposal: §10 CH2.3 (CH2.3e, off the priority list
since CH2.3c) and CH8.6 (CH8.6c); CHA.8 is an HA task (no §10 row; acceptance the roadmap's *Done when* with constraint 1).
§2 (constraints 1, 2, 7), §5.5 (pruning), §6.6 (the replicated top). Review 2026-12-16, C22. The PR is `Part of #142` (H2's
issue, CH2.3e) and names H8's issue for CH8.6c.

## Members

The checkpoint of the group (the lane rules, #405/#407): a session after a summary or a restart resumes from this table,
"Decisions taken as recommended" and "Pending runs".

| # | Member | State | Commits |
| --- | --- | --- | --- |
| 1 | CHA.8 (C22) `tetraleaf-plan/src/exchange.rs` into a module per exchange, `LevelExchange::new` taking the send predicate `LocalLevel` repeats | **code done** (the split: `group-h-check.py moves` 176 items, two signatures re-wrapped; C22: `Sends`, `LocalLevel` gone); **done**: D9 passes on Kathleen and locust | e6fcc09b, 7b116377 |
| 2 | CH2.3e The pruned levels' zeros left out of the exchanges | **code done** (plan: `zero_levels`; exec: `exchange_zeros`; harness); **done**: bits at 1–160 ranks, the evaluation 0.972–1.004× | 219cdac5, cadfb579, 67d8d017 |
| 3 | CH8.6c The assigned `Global` locals in the overlapped far field | **done**: closed by E-1 (roadmap ticked as closed) | ed2fc414 |

## Goal
`exchange.rs` (2,875 lines, six exchanges) as one file per exchange with one per-level exchange for the multipoles, the
reduction and the assigned locals; the Helmholtz FMM's pruned levels (whose multipoles and locals are zero) moved by no
exchange; CH8.6c closed.

## Acceptance
- **CHA.8 (C22)**, the roadmap: "`tetraleaf-plan/src/exchange.rs` (2,875 lines) into a module per exchange,
  `LevelExchange::new` taking the send predicate that `LocalLevel` repeats." CHA.8's *Done when*: "bit for bit; within D9
  with the placement checked (`-align-loops=64` where a time moves)." Review C22: "`LocalLevel` repeats `LevelExchange`'s
  `new` and `forward` with another send predicate (~80 lines)."
- **CH2.3e**, the roadmap's *Done when*: "the multipole exchanges and the replicated top's all-gather move no multipole of
  a pruned level, the outputs bit for bit those before at 1–80 ranks, and the evaluation at 40 and 160 ranks timed against
  them. … `tetraleaf-plan`'s interface (its exchange lists by level)."
- **CH8.6c**: closed by the recommended option (E-1); its *Done when* ("`far_field` posts each level's copies after its
  calls and waits before the next level's L2L … bit for bit with the blocking path") not built.

## Read first
`tetraleaf-plan/src/exchange.rs` (whole), `exchange_tree.rs` (its `super::` imports), `evaluator.rs` (`ExchangeOptions`,
`with_options`), `tests/mpi_regressions/{main,exchanges,recorder,common,global_locals}.rs`; `tetraleaf-exec/src/helmholtz/
pruning.rs` (what is zero on a pruned level), `operator.rs` `skips`, `fmm.rs` (the evaluator's options, step 7),
`fmm/report.rs` `exchange_values`; `tetraleaf-validate/results/helmholtz-ch2-3c.md` §5 (8–33 % of the remote multipoles
on pruned levels, W3 at 10⁶, 40 ranks); `docs/helmholtz/tasks/CH8.6.md` question 4.

## Changes
1. **The split (moves only, its own commit; `tools/helmholtz/tasks/group-h-check.py moves`).** `src/exchange.rs` keeps
   the module docs, `ExchangeError`, the agreement and ghost helpers, `ExchangeTimes`, `Traffic` and the re-exports, so
   every public path stays `tetraleaf_plan::exchange::X`; new private submodules `src/exchange/{flight, source, level,
   multipole, reduction, local, top}.rs` (the non-blocking machinery and in-flight handles; `SourceExchange`;
   `LevelExchange`; `MultipoleExchange` with its routing and buffers; `ReductionExchange`; `LocalExchange`; `TopExchange`
   with `TopCap`). `exchange_tree.rs` and the two `*_tests.rs` stay where they are (the crate's convention, `#[path]`).
2. **One per-level exchange (C22).** `LevelExchange::new` takes the send predicate (`Sends::Computed`, the multipoles'
   and the reduction's: boxes this rank computes; `Sends::Assigned`, the locals': boxes it is the assignee of) and the
   receive order (box order, checked, for the multipoles; the assignees' order for the locals), and `forward` checks the
   layout by the level's window (multipoles: the whole level; locals: `LevelBuffers::boxes`). `LocalLevel` goes; the
   local exchange holds `LevelExchange`s. Laplace's bits and its calls unchanged; the layout panics' messages kept.
3. **The zero levels (CH2.3e).** `ExchangeOptions::zero_levels: usize` (default 0, `default_for` and the routing
   constructors): the levels 0..n whose multipoles and locals are zero on every rank in every evaluation. Built through
   `ReductionExchange::with_zero_levels(plan, comm, sizes, n)` (`new` is n = 0; n agreed with the sizes, taken at most
   the level count) and `LocalExchange::with_zero_levels`; `TopExchange` and `MultipoleExchange` read n from the
   reduction they are built from (`ReductionExchange::zero_levels`). On a zero level the reduction and the multipole
   exchange have no ghost (`multipole_ghosts`, `reduction_ghosts` empty) and skip their neighbour all-to-all (every rank
   knows n), no box of a zero level is a reader's need of the replicated top (so R holds none and is chosen among the
   rest), and the local exchange copies none. Their slots keep `reset`'s zeros. Events: the same kinds, the zero levels'
   lists empty. Laplace passes 0: every list, collective and bit as before.
4. **The Helmholtz FMM (exec).** `zero_levels` = the pruned levels n (`HelmholtzOperator::pruned_levels`), unless the
   measurement setting `HelmholtzTuning::exchange_zeros` (default false; the exchanges before CH2.3e, the oracle) is set.
   Its `CLAUDE.md` line "the plan and the exchanges are unchanged (they move the zeros)" becomes the new rule. The
   harness: `--exchange-zeros` (`helmholtz_flags`), and `helmholtz_accuracy`'s pruning table gains the values the
   exchanges move per evaluation (`ExchangeValues` summed over ranks), so the zeros' share is measured, not inferred.
5. **CH8.6c**: roadmap and record only (E-1).

**Modelled transfer (the H7 gate's rule).** CH2.3c §5: on W3 at 10⁶, 40 ranks, 10⁻⁶, 8.4 % (κD = 100, 3 levels pruned)
and 32.5 % (κD = 300, 1000; 4 levels) of the remote multipoles are on pruned levels; with group D's spacing clause
κD = 1000 prunes more. Those values leave the exchange each evaluation; the kernel work there is zero (skipped), so the
saving is the bytes and the coarse levels' latency (the coarse levels have the most readers: the top's all-gather).

## Tests that prove it
- **Split and C22 (Laplace's bits):** `group-h-check.py moves` on the split commit (every item found once, equal but for
  visibility); `cargo test -p tetraleaf-plan` (unit), `mpi_regressions` at 1, 2, 4 and 8 ranks (every exchange's lists
  against the brute-force oracles, the recorder, the overlapped paths, the assigned locals), `overlap_stress` by hand;
  exec's `mpi_exec`, `invariance`, `tests/shadow/` (through the MPI list) and the Helmholtz executables at 2 and 4 ranks.
- **Zero levels (plan, MPI):** in `mpi_regressions`, per scenario a pass with n = 2 and n = the level count:
  `check_reduction`, `check_top`, `check_multipole_exchange` with the oracles' needs restricted to levels ≥ n (every
  multipole of those read exactly once; none of a level < n received, sent or in R); the local exchange in
  `global_locals.rs` the same; ranks passing different n fail on every rank; the recorder on one scenario with n > 0
  (events in order, the zero levels' lists empty).
- **Zero levels (exec):** a check in `helmholtz_yukawa` (`check_pruned_exchanges`): Yukawa trees with pruned levels
  holding remote boxes, outputs bit for bit `exchange_zeros(true)`'s at every rank count (2 and 4 in CI; 1 rank: equal
  trivially), the exchanged values strictly fewer on ≥ 2 ranks where a pruned level has a remote box, none of a pruned
  level in any list (the per-list emptiness: `mpi_regressions`, above). Yukawa's two pruning scenarios only:
  complex k's pruned levels reach the evaluator by the same `shapes.pruned`, so a complex-k case adds no path. `check_one_rank` holds across rank counts as before. The device
  path's `check_transfers` (CUDA, by hand on dps31) holds each mirrored exchange to `exchange_values` under pruning.

## Checks
`/verify` (the Kathleen lane: `check.sbatch root strict`, `mpi.sbatch 1 2 4 8`; the M6: `cargo fmt`, Clippy and tests of
tetraleaf-plan, tetraleaf-exec's touched executables at 1, 2 and 4 ranks, tetraleaf-validate's Clippy); `cargo doc`;
the device check on dps31 (`helmholtz_device` and `mpi_exec` with `cuda`) since the exchanges' events feed the device
mirrors; `run-repo-checks` script; `cargo deny` not needed (no manifest change).

## Machine runs
- **Kathleen, CH2.3e** (`tools/helmholtz/tasks/group-e-runs.sh`, one 4-node `small` job): W3 at 10⁶, Yukawa κD = 100, 300,
  1000, ε = 10⁻⁶, the library's defaults, evaluations 3; old (`--exchange-zeros`) and new, one setting per launch, A B B A
  B A (three launches a side), at 40 ranks × 1 (one node) and 160 × 1 (four nodes); checksums at 1 × 40, 40 × 1, 80 × 1
  and 160 × 1 under both. Reading, before the runs: the checksums equal across both settings and every rank count, or the
  member fails; the evaluation's median per setting and case, the ratio new / old stated with the old side's spread; the
  default (no zeros moved) stays unless its median is slower than the old's by more than the old's spread on a majority
  of cases (it removes messages only, so a slower median is noise or placement; such a case is rerun once).
- **D9 (Laplace's exchanges refactored, constraint 1)**: Kathleen, `group-a-kathleen.sh` stage `anchor` (host; A the merge
  base, B the branch; c11b-004 and c11b-013 excluded) and `aligned` if a row moves; locust, `group-a-anchor.sh` host (the
  slot ledger, queued behind the locust lane; CUDA not needed: no device code changes), five runs a side, `GATE=1`.
  Rule (D9 as signed off, group H's): a row fails when B's median is slower than A's by more than A's spread; repeated
  once; a row that still moves rerun with `-align-loops=64`, a move that vanishes there is placement.

## Constraints and risks
- Constraint 1: tetraleaf-plan is Laplace's path. The split moves code; C22 changes `LevelExchange::new`'s arguments and
  the locals' layout check; zero levels default 0. Laplace's outputs bit for bit (tests, D9's checksums), times by D9.
- Constraint 2: the outputs on P ranks the one-rank FMM's bits; zero levels only drop copies of zeros.
- Every rank must reach every collective: n is agreed in the reduction's build before any communicator; a zero level's
  skipped all-to-all is skipped on every rank.
- Group G (locust lane, in parallel) edits `Plan::with_rules_on` and routes in tetraleaf-plan, not `exchange.rs`; whichever
  merges second merges `main`.

## Decisions taken as recommended
Each `<question>: <option> (recommended; standing rule, 2026-12-17)`.
- E-1 CH8.6c: closed, not built (recommended; standing rule, 2026-12-17). No caller: the Helmholtz FMM has no overlapped
  path and Laplace never sets the assigned locals; `evaluate_overlapped` keeps refusing the rule on every rank (CH8.6a).
  The roadmap line is ticked as closed; reopening it is a new task.
- E-2 Where the zero levels enter `tetraleaf-plan`: an exchange option (`ExchangeOptions::zero_levels`, levels 0..n), not a
  plan rule or an `FmmOperator` method (recommended; standing rule, 2026-12-17): kernel-agnostic, agreed at build, 0 the
  default, and the plan's lists stay the operator's (CH2.3a: "the plan is unchanged").
- E-3 The replicated top under zero levels: their boxes are no reader's need, so R is chosen among the remaining boxes
  (recommended; standing rule, 2026-12-17), rather than R chosen as before and its zero boxes filtered: the cap is then
  spent on boxes that move values. R's other boxes may change; bits cannot (copies).
- E-4 The reduction's zero levels and the assigned locals' copies of zero levels left out too (recommended; standing rule,
  2026-12-17): both are zero there (pruning.rs: P2M, M2M into, L2L out of, M2L on a pruned level skipped).
- E-5 A zero level's level exchange skips its neighbour all-to-all (recommended; standing rule, 2026-12-17): every rank
  knows n, so no rank is stranded; its rlst build stays (an empty graph) so the levels stay contiguous.
- E-6 The exchanges before CH2.3e kept as the measurement setting `HelmholtzTuning::exchange_zeros` (off by default),
  the oracle of the bit check and the timing's A side (recommended; standing rule, 2026-12-17).
- E-7 The split's layout: `src/exchange.rs` plus `src/exchange/*.rs` (the 2018 layout of group H's `fmm/`),
  `exchange_tree.rs` and the tests files unmoved (recommended; standing rule, 2026-12-17).

## Pending runs
- Kathleen 693841: **done** (291 s, node-c11b-[006,009,042,048], 23:31–23:35): one checksum per κD over 1 × 40, 40,
  80 and 160 ranks, old and new; the evaluation 0.979–1.004×, one case (160 ranks, κD = 100) 1.025× and "slower" by the
  rule, rerun once in 693847 (the same nodes): 0.972×, pass. Raw `~/projects/fmm-archive/kathleen/group-e/`; report §1–§2.
- Kathleen 693842: **done** (813 s, node-c11a-097; A `src/detached-9390844a`, B 67d8d017): D9 host passes, every row's
  Δ median within A's spread (largest f64 p = 3 +1.50 ms against 3.11, f32 p = 8 +1.06 against 1.65), errors equal on
  every row; raw outputs `~/projects/fmm-archive/kathleen/group-e/d9/`. Draft PR #424.
- Kathleen 693843: **done** (2,948 s): `check.sbatch root strict`, every step passed (fmt, Clippy, examples, test, doc,
  workspace Clippy and tests). Kathleen 693848: **done** (3,762 s, node-c11a-097): `mpi.sbatch 1 2 4 8`, the MPI list at
  1, 2, 4 and 8 ranks, every executable passed.
- **Nothing pending**: the Kathleen ledger line removed; the PR marked ready.
- locust D9 host: **done** 2026-12-18 23:44–23:53 (PID 952257, `GATE=1`): every row within A's spread, errors equal, no
  repeat; raw `~/projects/fmm-archive/locust/group-e/d9/`; report §3. Ledger hold removed, the queue messaged.
- dps31: **done** 2026-12-18 23:20: `helmholtz_device` (CUDA, release, `--include-ignored`) at 1 rank passed (235 s), and
  `helmholtz_device` and `mpi_exec` with `cuda` at 2 and 4 ranks passed (opt-level 1). Its one pruning case (the
  defaults on Yukawa's clusters at κD = 30) prunes level 0 alone, which no exchange moves: the mirrors under a zero level
  that held exchanged boxes are not exercised on the device (no device code changed; the mirrors copy the lists given).

## Results so far
- Self-review (one subagent, 2026-12-18): one blocking defect, `tetraleaf-plan/CLAUDE.md`'s code-map row over 400 characters
  (`run-repo-checks`), fixed in cbc72003; no correctness defect; notes in the PR.
- M6 (opt-level 1, CI's profile): `mpi_regressions` at 1, 2, 4 ranks (debug and opt-level 1); `helmholtz_yukawa` at 1, 2, 4
  ranks: `check_pruned_exchanges` bit for bit the old exchanges'; values sent per evaluation, cube κD = 300 (3 levels
  pruned) 201,222 → 184,320 (2 ranks), 81,924 → 65,536 (4); cube and blob 219,143 → 198,912, 76,295 → 59,648. The
  zero levels in `mpi_regressions` (n = 3): 288 multipoles left out at 2 ranks, 14 at 4 (summed over the scenarios).

## Open questions
None (every question takes the recommended option).
