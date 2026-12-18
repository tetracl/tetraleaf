# CH8.6 The `Global` boxes' work at many ranks

Started 2026-12-13 on `tbetcke/h-ch8-6`. Roadmap: H8, "CH8.6 The `Global` boxes' work at many ranks" (added at CH8.2, its
report §2, §5; on the Kathleen lane's list before H8.G, the user on #347: "Before H8.G"). Proposal: no §10 row (added by
the roadmap); §2 (constraints 1, 2, 7, 9); §6.6 (the distributed path). Background: `docs/design/scale-out.md` §4 (the
owned top tree), `docs/design/distributed-fmm.md` §3.6 (P2: the `Global` locals a rank needs).

## Goal
Compute each `Global` box's local once, on one of the ranks that share it, instead of on every one of them, so that the
busiest rank's `Global` rows shrink with the ranks, with every output bit for bit.

## Acceptance (the roadmap's *Done when*, verbatim)
"on W1 at kD = 500 and 1000 and W3 at kD = 500, 4 × 40 on Kathleen, the busiest rank's `Global` rows reduced (their V rows
shared out among the sharing ranks with a fixed-order reduction, or the ranks' `Global` rows as fixed loads in the
repartition, a change to `tetraleaf-octree`, Laplace's path), every output bit for bit, the strong efficiency against
CH8.2's; or the reason none pays."

## What CH8.2 measured, and the estimate
At 160 ranks on W1 at kD = 500 (job 691359, `strong/base-w1k500.r160x1.1.md`, "Work per level and kind", counts summed
over the ranks): level 2 has 64 boxes but 209 rows with a V list (each `Global` box of level 2 computed on 3.3 ranks on
average), modelled 21.6 rank-seconds of M2L (the diagonal form at p = 129: 1.9 ms per V pair and 19.3 ms per box, about
0.10 s per box); level 3 419 V boxes, 7.1 rank-s. The `Global` rows are L2L, M2L (V) and P2L (X) of the shared ancestors;
their global M2M already runs on the owner only (Phase 5S T5). The busiest rank's `Global` rows are 0.514 s of its 0.906 s
modelled compute.

- **Fixed loads in the repartition** (the roadmap's second option) cannot remove the duplicated work: the `Global` rows
  summed over the ranks grow 19.3 → 27.4 → 42.6 rank-s from 40 to 160 ranks, so the best it reaches is the mean (0.581 s,
  −36 % for the busiest rank) at 160 ranks and less as the ranks grow; and the rows a rank shares depend on the blocks the
  cut gives it, so the fixed loads move with the cut (an iteration in `tetraleaf-octree`).
- **Sharing out a box's V row with a reduction** (the roadmap's first option, literally) splits one value's sum over
  ranks: the partial sums change the association, so the output is not bit for bit (the diagonal form sums in wave space).
- **Proposed: one rank per `Global` box.** Each `Global` box of level ≥ 2 gets its downward rows (L2L, V, X) on one of
  its sharers, chosen at the plan's build; that rank forms the local in the documented order (L2L, then V by offset, then
  X by (level, key)), and copies go to the sharers whose L2L rows read it, level by level. A copy is exact, so every value
  has the one-rank bits (as the reduction's copies upward, scale-out.md §4.2). Estimate at 160 ranks, W1 kD = 500: the
  level-2 critical path one box per rank (≈ 0.10 s) and level 3's ≈ 0.02 s, against the busiest rank's 0.514 s now; the
  modelled compute summed over the ranks falls by the duplicates (≈ 15 of the 42.6 rank-s on level 2 alone: 21.6 × (1 − 64/209)). The busiest rank
  ≈ 0.906 → 0.5–0.6 s modelled; the evaluation (1.026 s) perhaps 0.7–0.8 s. The cost: one neighbour exchange per level
  2 … D − 1 in the downward pass (D the deepest block level, 3–4 at 160 ranks), locals of 34 k / 10 k values (p = 129,
  71) per box.

## Split (proposed, question 2)
- **CH8.6a The assigned `Global` locals in `tetraleaf-plan`** (Laplace's path, opt-in, Laplace off): the rule, the
  downward exchange, the evaluator's stage, the host-data events, `tests/mpi_regressions.rs`; Laplace bit for bit and
  event for event when off; D9 on locust and Kathleen. *Needs:* CH8.2.
- **CH8.6b The Helmholtz FMM on it, and the runs**: the builder setting, the weights from the cost model, the harness's
  columns, Kathleen 1, 2, 4 nodes against CH8.2's, the default by the reading below. *Needs:* CH8.6a.

## Read first
- `tetraleaf-plan/src/plan.rs` ("Owners", P2, `needed_globals`, `local_windows`), `evaluator.rs` ("The owned top tree",
  "Host data", `downward`, `downward_level`), `exchange.rs` (`ReductionExchange`: the pattern of a per-level neighbour
  exchange of copies), `operator.rs` ("Host data"), `tests/mpi_regressions.rs` (`check_reduction`,
  `check_against_one_rank`, the recorder's events).
- `tetraleaf-exec/src/cost.rs` (`visit_rows`, `level_counts`), `cost/helmholtz.rs` (`block_level_counts`,
  `block_weights`), `helmholtz/fmm/build.rs` (where the plan's rules are set), `tests/shadow/`.
- `tetraleaf-validate/results/helmholtz-ch8-2.md` §1, §2, §5; `tools/helmholtz/tasks/ch8-2-runs.sh`, `ch8-2-campaign.sh`.

## Changes

### CH8.6a (`tetraleaf-plan`)
1. **The rule.** `PlanRules::global_locals: Option<&GlobalLocals>` (new field; `None` is today's plan bit for bit).
   `GlobalLocals` holds the operator's weight of a `Global` box's downward rows, `Fn(level, v_entries, x_sources) -> u64`
   (kernel-agnostic: the plan holds no cost constant). At the build (collective, only when the rule is set; every rank
   takes the same branch, the option agreed in the existing all-reduce): each rank lists its held `Global` boxes of level
   ≥ 2 with rows (key, weight; every sharer computes the same rows, so the same weight, checked); one all-gather-v of
   the lists; every rank then runs the same assignment: per level, boxes by weight descending (key ascending on ties), each
   to the sharer (the ranks whose coarse blocks descend from it, from the partition map) with the least assigned weight on
   that level so far (lowest rank on ties). Levels 0 and 1 (no V list) keep every sharer's rows.
2. **The rows.** A sharer that is not the box's assignee gets empty V, X and L2L rows for it (rows only emptied, never
   reordered: the empty-box rule's way); the exchanges that follow the rows (sources, the multipole exchange, the
   replicated top's readers) then move less. `Plan::global_assignee(level, i)` and `Plan::assigned_globals(level)`
   report it.
3. **The downward exchange.** `LocalExchange` (`exchange.rs`, beside `ReductionExchange`): per level l = 2 … D − 1, the
   assignee sends the local of each `Global` box it computes to the sharers whose L2L rows on level l + 1 name it (known on
   every rank from the assignment and the partition map; a neighbour graph communicator as the reduction's), into their
   slots of level l of the local store (inside the local window: a parent of an L2L row is covered, `local_windows`).
   Every rank enters every level's exchange, empty lists included.
4. **The evaluator.** `downward`: after level l's calls (l2l, m2l, p2l), the exchange of level l, for every l in 2 … D − 1
   and only with the rule. Host-data events `SendGlobalLocals` and `ReceivedGlobalLocals` per such level, around it
   (fired only with the rule, so Laplace's 5 + nlevels + 2D stays). `evaluate_overlapped` with the rule returns an
   `EvaluatorError` before any collective (question 4; Helmholtz has no overlapped path, Laplace never sets the rule).
5. **Tests** (`tests/mpi_regressions.rs`, its one `#[test]`, every scenario): with a rule of weight = V entries + X
   sources + 1, `check_plan` against the oracle with the rows of non-assignees emptied; every `Global` box of level ≥ 2
   with rows assigned to exactly one sharer over all ranks (gathered), the same assignment on every rank; the
   recorder: every oracle pair issued exactly once over the ranks (no duplicate `Global` V pair); the `Mixer` stores
   against the one-rank plan (`check_against_one_rank`), every non-ghost local the rank holds bit for bit (the received
   ones included); the events (the new kinds, their lists equal to the exchange's, their order among the level calls);
   a repeated evaluation bit for bit; `None` gives `Plan::new`'s plan; at 2 and 4 ranks in CI and 8 by hand. Unit tests
   of the assignment (`global_tests.rs`: deterministic, balanced, ties by key and rank) without MPI.
6. **Docs**: the `evaluator` and `plan` module docs ("The owned top tree", "Host data", the collectives table), the crate
   `CLAUDE.md`'s code map and host-data section; `distributed-fmm.md` §3.6 gets a line (P2's rows, now one sharer's).

### CH8.6b (`tetraleaf-exec` Helmholtz side, `tetraleaf-validate`, `tools/`)
1. `HelmholtzFmmBuilder::global_locals(GlobalLocals::{Shared, Assigned})` (the Helmholtz default by the reading); the
   weight from `HelmholtzCosts`' level constants (L2L + M2L per pair and per box + P2L, the class's constants agreed, as
   the cut's), in `cost/helmholtz.rs` (not `cost.rs`, Laplace's).
2. `check_global_locals` in `tests/helmholtz_fmm.rs` (the core) at 2 and 4 ranks: every output bit for bit with `Shared`
   and with the one-rank FMM, at real k, complex k and Yukawa, with the diagonal form's signatures per node.
3. The harness: `Case::global_locals`, `--global-locals shared|assigned`; "Work model per rank"'s `Global` columns count
   the assigned rows only.
4. `tools/helmholtz/tasks/ch8-6-runs.sh`, `ch8-6-tables.py` on `common.py`; report `tetraleaf-validate/results/helmholtz-ch8-6.md`.

No dependency, no convention, no Laplace default. `tetraleaf-plan`'s interface gains a rule field, two accessors, an
exchange type and two event kinds (question 1).

## Tests that prove it
- Bits: CH8.6a's `mpi_regressions` checks (one-rank bit for bit with the rule, at 2, 4 and 8 ranks); CH8.6b's
  `check_global_locals` (2, 4 ranks, CI's `run-tests-mpi`); `tests/invariance.rs` and `mpi_exec` unchanged (Laplace off);
  the shadow check (`tests/shadow/`) on every rank count (Laplace off: event for event); on Kathleen every checksum of
  the runs equal to CH8.2's of the same case and class.
- Laplace (constraint 1): `Plan::new` with no rule bit for bit (the existing tests), Laplace's outputs bit for bit
  (`mpi_exec`, `invariance`, `multi_rank` at 2, 4, 8 in release by hand), D9 (CHA.7c's thirteen rows, locust and
  Kathleen, one rank; the evaluator gains one branch per level).

## Checks
`/verify` (the Kathleen lane: `check.sbatch root strict`, `mpi.sbatch 1 2 4 8`; on the M6 fmt, Clippy and the tests of the
crates touched); `tetraleaf-plan`'s `mpi_regressions` at 2, 4, 8 ranks under a timeout; `tetraleaf-exec`'s
`mpi_exec` at 2, 4, 8 and the ignored `multi_rank` at 2, 4, 8 in release (Kathleen `mpi.sbatch`); `correctness.sbatch`
(a structural task: rank-count invariance at 80 against 40, 20, 10).

## Machine runs
- CH8.6a: D9 (locust 1 rank, Kathleen one `singlenode` job), as at CHA.7c and CH8.1d: `tools/helmholtz/tasks/cha-7c-d9.sh`
  unchanged (tetraleaf-bench at N = 10⁶ on the cube, host only, every core, 10 timed evaluations after 2 warm-ups), its
  thirteen rows, five runs per side in the order A B B A A B B A A B, A `main` (2e03dc1d, a detached worktree, its own
  target directory), B the branch with `main` merged. **The reading, written down before the results** (2026-12-13,
  23:30, the self-review's should-fix 2; D9's signed-off rule, roadmap D9): per row the spread is max − min of `main`'s
  five run medians; the branch fails a row if its median of the five medians is slower than `main`'s by more than that
  spread, and passes if faster (the outputs bit for bit, as the bench checks); a failing row may be repeated once
  (`PARTS`, `PRECISION`), and both results are reported; a row that fails the repeat is rerun with both sides' loops
  aligned (`RUSTFLAGS="-C llvm-args=-align-loops=64"` on both sides, as at CH8.1d), and a row within the spread aligned
  is reported as code placement and put to the user as a question, as CH8.1d's question 1 was. The change on Laplace's
  path is one range check per level in `Evaluator::downward` and a struct field, so a real slowdown is not expected.
- CH8.6b: Kathleen 1, 2, 4 nodes, 40 × 1 (and 4 × 10 at 4 nodes), `Shared` and `Assigned` in A B B A, one setting per
  launch, W1 kD = 500, 1000 and W3 kD = 500 (N = 1 M), the CH8.2 settings (the library's defaults, `--work --levels
  --top`, `--evaluations 3`); AVX2 (`--isa avx2`) at 4 nodes on W1 kD = 500 and W3 (the weights read the class's
  constants). About 4 node-hours.
- **The reading, fixed before the runs** (question 3): `Assigned` becomes the Helmholtz default if at 4 × 40 the
  evaluation (median of a setting's two launches, slowest rank, last of three) is lower than `Shared`'s by more than
  max(2 %, the larger launch spread) on every case and class run, and at 1 and 2 nodes no slower beyond the spread; else
  it stays opt-in with the reason. Reported beside it: the busiest rank's measured and modelled compute, its `Global`
  share, the downward exchange's time (the evaluation's rest), the strong efficiency 1→2, 1→4 against CH8.2's, the bytes
  sent.

## Constraints and risks
- Constraint 1: CH8.6a changes `tetraleaf-plan` (Laplace's path) and its interface: opt-in, Laplace never sets it; its
  plan, events and outputs bit for bit with the rule off; D9 for the evaluator's branch. No `tetraleaf-octree` change.
- Constraint 2: copies only, no sum across ranks: every value's accumulation order is that of one rank.
- Constraint 9: the weights read the machine class's constants; only the assignment depends on them, never a bit.
- Calibrations under the old default: CHA.7d's cost model was fitted on per-rank level calls with the shared rows; the
  assignment changes which rank runs a row, not the per-row cost, so the constants stay (the report checks the model's
  deviation per rank as CHA.7d2 did). The work-weighted cut's weights (`block_weights`) count blocks only and stay.
- Risk: the per-level exchange adds latency on the critical path (D − 2 levels); the diagonal form's level calls are node
  collectives (signatures per node), so a rank waiting for a parent's local waits in the next level call's barrier:
  measured in the rest column. Risk: the assignment balances per level by the model; where the model misses (NEON,
  CHA.7d3's 13–17 %) the gain shrinks.

## CH8.6b: plan (2026-12-14, `tbetcke/h-ch8-6b`)

Roadmap: "CH8.6b The Helmholtz FMM on the assigned locals" (*Done when:* CH8.6's). The plan above ("CH8.6b", "Machine
runs", the reading signed off as question 3) holds; this section fixes what the code showed.

### Where the rule goes
The operator's agreed shapes (Batched's term, the time rule's V lists, `VAfterPlan`'s and Yukawa `Chosen`'s counts) count
each box's V row on the rank that *computes its multipole* (`Plan::computes`, the owner by the partition map), summed over
the ranks: the same at every rank count. Under the rule a `Global` box's rows live on its assignee, which need not be the
owner, so a plan with the rule would miscount them (and change Auto's choices, not bit for bit). And the weights need the
cost model's level constants, which need the operator's degrees and M2L per level, which need a plan. So the rule goes on
**the final plan only**: every plan before it is built without it (the choices, buffers and crossovers exactly `Shared`'s),
and `replan_after` builds the plan the evaluator runs once more with the rule, with the same near rules as the plan in
hand (its V rule, or the raised one where `VAfterPlan` replans; one build where both apply). Rows are only emptied, so every
buffer sized from the earlier plans holds (as `replan_after`'s own second plan); the signatures per node are formed on the
final plan (`with_node_signatures`, after it), so on the rule's rows.

### Changes
1. `HelmholtzFmmBuilder::global_assignment(GlobalAssignment::{Shared, Assigned})` (`helmholtz::fmm`; named so, not
   `GlobalLocals` as the plan wrote, to keep clear of `tetraleaf_plan::global::GlobalLocals`, the rule it sets). Default
   `Shared` until the runs decide; on one rank it does nothing. Agreed in step 2's all-reduce: ranks that differ fail
   every rank with `HelmholtzFmmError::GlobalAssignment` before any collective of the rule.
2. The weight (`cost/helmholtz.rs`, `global_weight`): with the level constants agreed as the cut's (`planned_level_work`,
   `cost_model` or the class's, the largest over the ranks): α_L2L·[L2L row] + α_M2L·v + m2l_box·[v > 0] + α_P2L·x·n_leaf
   in ns, rounded to `u64` (n_leaf the agreed points per leaf: `GlobalBox` gives the X row's leaves, not their points; on
   W1 and W3 the shared ancestors have no X entries). Only the assignment reads it, never a bit.
3. `HelmholtzFmm::global_assignment()` and `global_locals()` (this rank's boxes left to other ranks, its assigned boxes,
   the locals it sends and receives per evaluation, from the plan and `Evaluator::local_exchange`).
4. The harness: `Case::global_assignment` (`None` the library's; `Case::new` names `Shared`), `--global-assignment
   shared|assigned`, `Row::global` (summed over the ranks: boxes left, locals copied, values sent) with a line in the
   output; "Work model per rank"'s `Global` columns already count the rows a rank keeps (the assigned ones).
5. `tools/helmholtz/tasks/ch8-6-runs.sh` (CH8.2's runs with the setting), `ch8-6-campaign.sh`, `ch8-6-tables.py` on
   `common.py`; report `tetraleaf-validate/results/helmholtz-ch8-6.md`.
6. If the reading adopts `Assigned`: the default, `Case::defaults`, the crate `CLAUDE.md`'s defaults line; `default_builder`
   need not name `Shared` (bit for bit).

No change to `tetraleaf-plan`, `tetraleaf-octree`, Laplace's files, a convention or a dependency.

### Tests that prove it
- `check_global_locals` (`tests/helmholtz_fmm.rs`, the core; CI at 2 and 4 ranks, by hand at 8): on real k (cube kD = 20,
  ε = 10⁻⁶), complex k (cube kD = 20 + 2i) and Yukawa (clusters κD = 30), `default_builder` with `ROUTING_LEAF_POINTS`
  (so that the blocks go deep enough to leave shared ancestors of level ≥ 2): `Assigned` bit for bit `Shared` (every
  output) and the one-rank FMM (`check_one_rank`); the per-level counts (`level_counts`) of L2L, M2L (V pairs and boxes)
  and P2L on levels ≥ 2 summed over the ranks equal the one-rank FMM's under `Assigned` (no row run twice) and are at
  least those under `Shared`; at 4 to 8 ranks some box left to another rank and some local copied (printed); ranks that
  differ in the setting fail every rank with `GlobalAssignment`.
- The diagonal form with its signatures per node (`tests/helmholtz_node.rs`, the defaults' diagonal case per node):
  `Assigned` bit for bit `Shared`.
- The harness (`tests/helmholtz_accuracy.rs`, `check_top`): `Case::global_assignment` reaches the builder, `Row::global`
  zero under `Shared` and on one rank.
- Kathleen: every checksum of the runs equal over both settings, node counts and splits, and to CH8.2's of the same case
  and class (AVX-512, AVX2).
- Laplace: no file of its paths changes; `mpi_exec`, `invariance` unchanged (the `/verify` lists).

### Checks
On the M6: `cargo fmt`; Clippy of `tetraleaf-exec` (default; `cpu,metal`) and `tetraleaf-validate` all targets; `cargo
check -p tetraleaf-exec --features cuda`; docs; `helmholtz_fmm`, `helmholtz_node` at 1, 2, 4 (8 for the core) under a
timeout; `tetraleaf-validate`'s `helmholtz_accuracy` test. Kathleen: `check.sbatch root strict`, `mpi.sbatch 1 2 4 8`.

### Machine runs
Kathleen, `ch8-6-campaign.sh` at 1, 2 and 4 nodes (one job each; 4 nodes in `small`), the slow nodes and c11a-011
excluded: per case `shared`, `assigned`, `assigned`, `shared` (one setting per launch), W1 kD = 500, 1000 and W3 kD = 500,
40 × 1, `--evaluations 3 --work --levels --top`, ε = 10⁻⁶ under the library's defaults (CH8.2's `DEFAULTS` and the byte
cap's default, now 4 GiB per node); at 4 nodes also 4 × 10 (both settings, A B B A) and AVX2 (`--p2p avx2`) on W1 kD = 500
and W3. The reading is the plan's question 3, unchanged, written before the runs: `Assigned` becomes the default if at 4 ×
40 its evaluation (the median of its two launches; a launch's time the slowest rank's last of three) is below `Shared`'s by
more than max(2 %, the larger of the two settings' launch spreads) on every case and class run, and at 1 and 2 nodes no
slower than `Shared` beyond that margin; else it stays opt-in, with the reason. Reported beside it: the busiest rank's
measured and modelled compute and its `Global` share, the evaluation's rest (the copies' waits), the strong efficiency
1→2, 1→4 of both settings against CH8.2's, the build's extra plan, the values copied.

### Calibrations under the old default
The cost model (CHA.7d3) prices rows per kind and level; the rule moves rows between ranks, not their cost, so its
constants still bind (the report shows the model's deviation per rank under both settings). The cut's weights count
blocks only (unchanged; the cut stays off). The near rules, the degree rule and the M2L rules are built before the rule
and read none of its rows.

### Constraints and risks
Constraint 1: Laplace untouched. Constraint 2: copies only (CH8.6a). Constraint 9: the weights read agreed constants; a
wrong one costs balance only. Risk: the extra plan build (twice inside `with_rules_on`) adds build time at 160 ranks;
reported. Risk: the copies' latency on the critical path; measured in the rest.

## CH8.6a: what was built
`tetraleaf-plan`: `global` (`GlobalBox`, `GlobalLocals`, `FIRST_ASSIGNED_LEVEL`, the crate-private `assign` and its four
unit tests), `PlanRules::global_locals`, `Plan::{assigns_global_locals, global_assignee, global_assignees,
global_local_levels}`, `PlanError::{GlobalWeights, GlobalGather}`, `exchange::LocalExchange`, the evaluator's `downward`
with the copies and `Evaluator::local_exchange`, `HostData::{SendGlobalLocals, ReceivedGlobalLocals}`;
`tests/mpi_regressions.rs`' `check_global_locals` (every scenario, the cube and the Plummer sphere). `tetraleaf-exec`:
the new events' arms only (`kinds.rs`, `device.rs` unreachable, `tests/shadow/` mirrored) and `global_locals: None` in
`helmholtz/fmm/build.rs`; the merged CH7.2a Helmholtz device operator ignores the events by its wildcard, right while its
expansions stay in the host stores (CH7.3 decides the exchanges on the device: an Also there if CH8.6b makes the rule a
default).

Checks on the M6 (correctness): fmt; Clippy of `tetraleaf-plan` and `tetraleaf-exec` all targets (default; exec also
`cpu,metal`), `cargo check -p tetraleaf-exec --features cuda`; `cargo doc -p tetraleaf-plan` with `-D warnings`;
`tetraleaf-plan`'s 72 unit tests; `mpi_regressions` (debug) at 1, 2, 4 and 8 ranks: 0, 2, 10 and 26 shared ancestors
left to another rank, 0, 2, 10 and 19 locals copied, every value bit for bit one rank's (5.1, 8.3, 11.7, 30.3 s).

## Deviations (CH8.6a)
- The overlapped path's refusal is a panic on every rank before any communication (`refuse_assigned_locals`), not an
  `EvaluatorError`: `evaluate_overlapped` returns `()`, and the rule is the same on every rank, so no rank is stranded.
  Its docs say so under "# Panics".
- `Data::downward` (the downward pass without the copies) is test-only now; the evaluator's `downward` runs the levels
  itself.
- The plan said "the option agreed in the existing all-reduce": the rule is a precondition instead (every rank passes it,
  or none; `PlanRules::global_locals`' docs), so that Laplace's `Plan::new` keeps its two all-reduces unchanged.
- `with_rules` builds the plan twice under the rule (the offers read the first build's rows; the second leaves the boxes
  of other assignees out), unless no box is left to another rank.

## Pending runs
None. 691567 (`check.sbatch root strict`, node-c11a-050, at 487725ce): fmt, Clippy, Clippy of the examples, the root `cargo test` (opt-level 0, 9,167 s), docs and the workspace's Clippy passed; `cargo test --workspace` passed every executable up to `helmholtz_yukawa` when the four hours ran out (as at CH8.1b and CH8.2; corrected at the HR, H0 and H8 gate, review 2026-12-14, G5), no failure. 692052 (`mpi.sbatch 1 2 4 8`, the final tree 18efb8f6, opt-level 1): every launch passed (2,332 s).

Done: D9 on locust and Kathleen (report §2; Kathleen 691566, 691599, 691600); `multi_rank` at 2, 4 and 8 in release on
the M6 (Kathleen's 691569 was cut by its own timeout at 2 ranks); `mpi_regressions` at 1–8 on the M6.

## Self-review
By a subagent (the plan, the roadmap lines, §2, the branch): no blocking finding (the collectives on every path, the
assignment's determinism, the windows, Laplace's unchanged path traced). Should-fix, taken: the panic as a question
(question 2 above), D9's reading written before the results, copies by level and chained copies counted and asserted
from 4 ranks, the rule with the empty-box rule (a second pass of `check_global_locals`, the `EmptyBoxes` counts under
the rule documented). Nits taken: `saturating_add` in the loads, the tautological receive check commented, the shadow
arms "untested until a caller sets the rule", "of level ≥ 2" in the roadmap, the exact V encoding in `rows_by_key`, the
unit-test count (72), the plan's file name, a long doc line. Noted: the rule is a precondition (every rank or none),
documented, not agreed.

## Test times (CH8.6a)
`mpi_regressions` (debug, the M6) 5.0, 7.9, 11.2, 21.9 s at 1, 2, 4, 8 ranks (CH8.1d's 4.0–5.7, 6.3–9.3, 9.1–13.8 s at
1, 2, 4): `check_global_locals` runs two passes per scenario.

## Open questions
None open. Signed off at the plan, 2026-12-13 (the user, in the session):
1. The approach: "One rank per box (Recommended)".
2. The split: "CH8.6a / CH8.6b (Recommended)".
3. The default's reading: "As in the plan (Recommended)".
4. The overlapped path, after the user asked why implementing it was not recommended (no caller: the Helmholtz FMM has no
   overlapped path and Laplace never sets the rule; `far_field`'s surface in Laplace's crate; the lane's deadline):
   "ok. as recommended by you": refused with an `EvaluatorError`, and an off-list follow-up CH8.6c (the assigned `Global`
   locals in the overlapped far field) recorded in the roadmap.

CH8.6a's questions, signed off 2026-12-14 (the user, in the session):
1. D9 on Kathleen: "Accept as placement (Recommended)": the rows beyond the spread in the unaligned launch and its repeat
   (f64 p = 6 Classes, Dense, f32 Rotation slower, f64 Rotation faster) are code placement, within noise with both sides'
   loops aligned (report §2).
2. The overlapped refusal: "Panic is fine (Recommended)": the documented panic on every rank before any communication,
   not an `EvaluatorError` (the self-review's should-fix 1; the deviation above).

## CH8.6b: what was built
`tetraleaf-exec`: `helmholtz::GlobalAssignment::{Shared, Assigned}` (the default `Assigned` by the reading, below),
`HelmholtzFmmBuilder::global_assignment`, `GlobalLocalsReport`, `HelmholtzFmm::{global_assignment, global_locals}`,
`HelmholtzFmmError::GlobalAssignment` (the setting agreed in step 2's all-reduce); in `helmholtz/fmm/build.rs`
`plan_on`'s rule argument, `agreed_level_costs` (the cut's constants, extracted unchanged and shared), and in
`replan_after` the plan with the rule (alone, or in the same build as `VAfterPlan`'s second plan), with the near rules of
the plan it replaces; `cost::helmholtz::global_weight` (L2L per row, M2L per V pair and per box, P2L per source point at
the agreed leaf size) with its unit test. `tetraleaf-validate`: `Case::global_assignment` (`Shared` in `Case::new`),
`Row::global`, `--global-assignment shared|assigned|default`, three columns at the end of "Work model". Scripts
`tools/helmholtz/tasks/ch8-6-runs.sh`, `ch8-6-campaign.sh`, `ch8-6-tables.py` (on `common.py` and ch8-2-tables.py's reader).
Report `tetraleaf-validate/results/helmholtz-ch8-6.md`. Proposal §6.6 amended (Appendix A).

Tests: `check_global_locals` (`tests/helmholtz_common/checks.rs`): `Assigned` bit for bit `Shared` and the one-rank FMM,
the same second plans and recut under both, the downward rows of levels ≥ 2 summed over the ranks the one-rank FMM's
under `Assigned` (no row twice) and more under `Shared` where a box was left, the copies sent equal those received, the
setting refused on every rank where ranks differ; run by the core (complex k with rank 0 empty, real k on the cube and blob
with the near rules and with the work-weighted cut, which recuts; Yukawa with the near rules), `helmholtz_near` (the
search of `check_v_after_plan`'s settings until `VAfterPlan` plans twice: the sphere, the waves kept) and
`helmholtz_yukawa` (`YukawaVPrice::Chosen` until it plans twice: a cube and blob at κD = 30); from 4 ranks every one
leaves a box and copies a local. `helmholtz_node`'s `check_assigned` (the diagonal form's signatures per node, a cube and
blob at kD = 40 + 2i). `tetraleaf-validate`'s `check_top`: `Case::new`'s `Shared`, `Assigned`'s checksum and report.
`blob_scenario` moved to `helmholtz_common`.

## Deviations (CH8.6b)
- The rule goes on the final plan only (the plan's section "Where the rule goes", found at the plan, before the code).
- `GlobalAssignment` is the builder's enum (the plan's sketch called it `GlobalLocals`, the name of `tetraleaf-plan`'s rule).
- The reading's script, fixed at the self-review **before any timing was read**: its first version read 4 × 10 as "no
  slower" (the plan reads 4 × 40 and 1 and 2 nodes only; 4 × 10 is now reported), let a missing launch drop a case (the
  verdict now needs every launch of the plan's set), and showed the build's `plan s` where the rule's builds are timed in
  `replan s`.
- The VAfterPlan case moved from the core to `helmholtz_near` and became a search, and a `Chosen` case was added to
  `helmholtz_yukawa`: the self-review found the first VAfterPlan case did not plan twice (now asserted).
- `shared` matches CH8.2's `cap4096`, not its `base` (1 GiB, the cap of its time): the report compares with `shared` and
  quotes CH8.2's efficiencies as measured.

## The reading's result (CH8.6b)
`Assigned` passes on every row read (report §1): at 4 × 40 −13.5 % (W1 kD 1000), −19.8 % (W1 kD 500, margin 10.7 %),
−9.4 % (W3) on AVX-512, −10.7 % and −9.3 % on AVX2; at 1 and 2 nodes −2.2 to −12.5 %. 4 × 10 within ±2 % (reported).
So `GlobalAssignment::Assigned` is the Helmholtz default (this PR); `Case::new` keeps `Shared`. The strong efficiency 1→4
rises 0.564 → 0.668, 0.579 → 0.631, 0.683 → 0.737; the busiest rank's `Global` rows at 4 nodes fall 0.514 → 0.306 s,
3.084 → 2.260 s, 0.566 → 0.411 s; every checksum the same (AVX-512 CH8.1d's, AVX2 CH8.2's). The cost model's constants
still price the rows (modelled over measured 0.92–1.07 under both); the per-rank deviation at 4 nodes grows on W1
(question 1).

## Pending runs (CH8.6b)
None. 692075 (`check.sbatch root strict`, node-c11a-072, at b548e56f, the default still `Shared`): fmt, Clippy, Clippy of
the examples, the root `cargo test` (opt-level 0, 9,347 s), docs and the workspace's Clippy passed; `cargo test
--workspace` passed every executable up to `helmholtz_yukawa` when the four hours ran out (as at CH8.6a, CH8.1b and
CH8.2; corrected at the HR, H0 and H8 gate, review 2026-12-14, G5), no failure. 692074 (`mpi.sbatch 1 2 4 8` at b548e56f, node-c11b-001, 2,530 s) and 692077 (`mpi.sbatch 1 2 4 8` on the final
tree at 302b4426, `src/tbetcke_h-ch8-6b`, after the default changed, 2,637 s): every launch passed.

## Self-review (CH8.6b)
By a subagent (the plan, the roadmap lines, §2, the branch): no blocking finding (the rule on the final plan only, the
near rules passed identically in every configuration traced, every new collective on every rank or none, Laplace
untouched). Should-fix, all taken: the reading's 4 × 10, its missing launches and its `replan s` (above); the CH8.2
baseline's cap; the VAfterPlan case shown to plan twice; `Chosen` and the work-weighted cut exercised. Nits taken: the
tables check the built assignment against the file name, AVX2 against CH8.2's checksums, the docs of `replan`,
`replanned`, the step list and `replan_after`'s comment, zero-weight boxes documented as "left", the excludes named in the
report. Not taken: counting only boxes with weight in `left` (documented instead); a device test with `Assigned` (the
Helmholtz device keeps its expansions in the host stores; CH7.3's Also); one fewer one-rank build in the check (times
below).

## Test times (CH8.6b)
On the M6 at opt-level 1 (other lanes running), at 1, 2, 4 ranks: `helmholtz_fmm` 23, 22, 19 s; `helmholtz_m2l` 66, 63,
74 s; `helmholtz_near` 7, 10, 8 s; `helmholtz_yukawa` 69, 59, 54 s; `helmholtz_node` 8, 7, 5 s; `tetraleaf-validate`'s
`helmholtz_accuracy` 38, 32 s and passed at 4. `check_global_locals` builds five FMMs per case (two settings, two
one-rank, the refusal).

## Open questions (CH8.6b)
None open. Signed off 2026-12-14 (the user, in the session): question 1, "Keep constants (Recommended)".
1. The cost model under the new default: its constants (CHA.7d3) still price the rows in aggregate (0.92–1.07), but at 4
   × 40 the largest per-rank deviation grows on W1 (0.26–0.31 under `Assigned`, 0.18–0.29 under `Shared`; AVX2 0.18–0.20
   against 0.13–0.18). Keep the constants (Recommended: only the assignment's balance reads them, never a bit; the gain
   passed the reading as it is), or add an off-list task to refit them under `Assigned` (CHA.7d3's runs).
