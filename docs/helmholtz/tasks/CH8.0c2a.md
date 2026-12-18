# CH8.0c2a The coarse levels' signatures per node

Started 2026-12-09 on `tbetcke/h-ch8-0c2a`. Roadmap: "CH8.0c2a The coarse levels' signatures per node. Under
`NodeTables::PerNode` every diagonal level's source signatures formed once per node: the node's union of the sources
with a diagonal pair, by key, each formed by one rank of the node that holds its multipole (balanced by count, fixed at
build from the final plan), in a writable window of `tetraleaf-node` (`NodeBuffer`: each rank's own segment, a
collective write of two barriers, reads through a borrowed counted guard), a doc-hidden setting keeping them per rank for
the measurement; a level takes the form where its conversions and the node's signatures fit the signature budget per
node undivided and the rank's own scratch its share. *Done when:* as CH8.0b's (bit for bit at 1, 2 and 4 ranks in CI and
at 40 ranks per node on Kathleen), and the form kept on W1 at kD = 1000's levels 2–3 at 40 × 1 (bound by the signatures'
scratch), or the report shows the per-evaluation barrier costs more than the form saves there and the signatures stay
per rank, as a question for sign-off. *Needs:* CH8.0c1. *Machines:* Kathleen." Proposal: none (CH8.0 has no §10 row;
added at CH4.0, #211's question 1; the signatures CH4.1b's question 1, signed off 2026-11-19 on #236); §2 constraints
1, 2, 7 and 9; §5.4; §7. Design: `docs/design/node-tables.md` §7.

## Goal
One copy per node of the diagonal form's source signatures under `NodeTables::PerNode`, each formed once on the node,
the outputs bit for bit the per-rank signatures', so that the form keeps the coarse levels that the per-rank signature
budget sends to RCR at many ranks per node.

## Acceptance (roadmap *Done when*, verbatim)
As CH8.0b's (bit for bit at 1, 2 and 4 ranks in CI and at 40 ranks per node on Kathleen), and the form kept on W1 at
kD = 1000's levels 2–3 at 40 × 1 (bound by the signatures' scratch), or the report shows the per-evaluation barrier costs
more than the form saves there and the signatures stay per rank, as a question for sign-off.

Signed off at this plan, 2026-12-09 (all as recommended):
- CH8.0c2 split into CH8.0c2a (this task) and CH8.0c2b (the parallel fill of CH8.0c1's tables with this task's window
  type) (the user: "c2a sigs, c2b fill (Recommended)");
- the writable window `NodeBuffer<T>` in `tetraleaf-node`'s `window.rs`, new `unsafe` blocks under CH8.0a's exception:
  every rank allocates its own segment of one `MPI_Win_allocate_shared` window (contiguous, checked); `write(&mut self,
  f)` collective over the node: a barrier (no rank still reads), `f` with `&mut` to this rank's own segment alone,
  `MPI_Win_sync`, the barrier, `MPI_Win_sync`; reads through a borrowed guard counted as `NodeWindow`'s (no owned
  guard), so `&mut self` excludes a live read on the rank during a write; the crate's rule "written once, by the leader"
  amended for this type alone (the user: "NodeBuffer as proposed (Recommended)");
- every diagonal level under `PerNode`, the node's union of the sources with a diagonal pair by key, each formed by one
  rank of the node holding its multipole, balanced by count, fixed at build from the final plan; a doc-hidden
  measurement setting keeping them per rank, off by default (the user: "Every diag level, balanced (Recommended)");
- the budget: a level takes the form where its conversions plus the node's signatures (the union's count × vectors, the
  largest over the nodes) fit the signature budget per node undivided, and the rank's own scratch (threads, the floor
  of accumulators) fits the rank's share (the user: "Conversions + sigs per node (Recommended)").

## Why it binds (CH8.0c1's report)
At 40 × 1 on Kathleen, W1 at kD = 1000, 10⁻⁶: levels 2 and 3 stay on RCR, their source signatures 224 MiB and 400 MiB a
rank against a share of 205 MiB (8 GiB / 40). Per node the union is at most the level's boxes (64 and 512; at p = 240 a
signature is about 3.7 MB, at p = 129 about 1.1 MB): about 0.24 and 0.55 GB a node, well inside 8 GiB. Without the budget
the evaluation took 18.0 s against 49.9 s with it (single launches), so the form's gain there is large if the barriers
are cheap.

## Read first
- `docs/design/node-tables.md` §3–§7; `docs/helmholtz/tasks/CH8.0c1.md` ("As built").
- `tetraleaf-node/src/window.rs` (the life of a window, the finalisation guard), `tests/node_window.rs`,
  `tests/finalize_guard.rs`.
- `tetraleaf-exec/src/helmholtz/operator_diagonal.rs` (`DiagonalSettings::fits`, `DiagonalBuffer`, `diagonal_m2l`),
  `node_tables.rs`, `near.rs` (`PlanBuffers::of`), `fmm/build.rs` (`agree_settings`, `operator`, `tables`), `fmm.rs`
  (`build`).
- `tetraleaf-tables/src/helmholtz/diagonal/level.rs` (`Signatures`, `scratch_shape_without_tables`).

## Changes
1. **tetraleaf-node** (`src/window.rs`, the one `unsafe` module): `Node::buffer::<T>(len_on_rank)`, collective over the
   node, returns `NodeBuffer<T>`: one `MPI_Win_allocate_shared` window, each rank its own `len_on_rank` values (lengths
   may differ; 0 allowed), every rank's segment found by `MPI_Win_shared_query` and checked to be contiguous after the
   one before (MPI's default allocation) and aligned, the unified model; the checks agreed (`WindowError::Unshared`,
   `TooLarge`); each rank zeroes its own segment, then sync, barrier, sync. A duplicate of the node's communicator is
   held for the writes' barriers (freed in the drop, not after finalisation). `write(&mut self, f: impl
   FnOnce(&mut [T]))`, collective: `MPI_Win_lock_all(NOCHECK)`, barrier, `f` on this rank's segment, `MPI_Win_sync`,
   barrier, `MPI_Win_sync`, `MPI_Win_unlock_all`. `read(&self) -> BufferRead<'_, T>`: every segment as one `&[T]`,
   counted in `READERS` as the other guards (a read after finalisation panics; a finalisation with one alive aborts).
   `segment(rank) -> Range<usize>`, `len()`, `bytes()`, `bytes_on_rank()`. The drop as `NodeWindow`'s (abort while
   panicking, collective `MPI_Win_free`, nothing after finalisation). README/crate docs and `CLAUDE.md` (the amended
   rule).
2. **tetraleaf-exec**:
   - `PlanBuffers::of` gains a node: under per-node signatures each level's distinct V sources' keys gathered to the
     node's leader (`gather_varcount`), the union counted there, the largest over the nodes agreed in the existing
     all-reduce (`diagonal_node_sources`); otherwise no gather. `agree_settings` keeps the node it splits (under
     `PerNode`), and `tables` uses it rather than splitting again.
   - `DiagonalSettings` gains `node_sources: Option<Vec<usize>>`; `fits` with it (and the tables budget): conversions
     + `Signatures::bytes_for(samples, union × vectors)` ≤ the node budget, and `scratch_shape_without_tables(p, 0,
     accumulators, 1, share)`. Operator setter `with_diagonal_node_sources`.
   - The assignment (`node_tables.rs`, `signatures_on_node`): after the final plan, for each diagonal level, each rank's
     sorted keys of the sources with a diagonal pair gathered to the leader, the union sorted by key, each key's owner
     the rank holding it with the fewest so far (ties to the lower rank), every rank's (owner, index) per key scattered
     back; one `NodeBuffer<Complex<P>>` whose segment on each rank holds its largest share over the levels (share × m ×
     stride); per level, per box of the rank's level, the offset of its first signature in the buffer, and the rank's
     own share's boxes in index order. Held by the operator (`HelmholtzOperator::with_node_signatures`), the buffer
     behind a small trait object at the concrete `P` (as CH8.0c1's `Any`).
   - `diagonal_m2l` under node signatures: step 2 is the buffer's `write`, S → F of the rank's share into its segment
     on the pool (blocks of `BLOCK_BOXES`), step 3 reads each pair's signature at its offset from the buffer's guard;
     every rank of the node calls `write` at every level call of a diagonal level (all ranks call the level call at
     every level, the levels are agreed). The counts: `signatures` counts the rank's share; the per-rank buffer is not
     sized. Without node signatures the path is today's.
   - `fmm/build.rs` and `fmm.rs`: under `PerNode` (agreed), level calls (not `pair_calls`), a signature budget or not,
     and not the measurement setting, the step after the V rule's second plan makes the assignment on the final plan.
     `HelmholtzFmmBuilder::signatures_per_rank(bool)` (doc-hidden, default false). Operator accessors:
     `diagonal_node_signature_bytes()` (the node's) and `..._on_rank()`. Docs: `helmholtz::fmm` "Tables per node",
     `operator_diagonal`'s module docs (the level call, the budget).
3. **tetraleaf-validate**: `helmholtz_accuracy --signatures-per-rank`; the node's signature bytes in the "Diagonal-form
   scratch" table; `tools/helmholtz/tasks/ch8-0c2a-runs.sh` and `ch8-0c2a-tables.py` (importing `tools/helmholtz/common.py`).
4. **Docs**: `docs/design/node-tables.md` §7 (as built), the crates' `CLAUDE.md` (tetraleaf-node's rule and test list,
   tetraleaf-exec's budget line and "Tables per node").

Conventions: none. Laplace: no Laplace path or default. tetraleaf-plan's interface: unchanged. Dependencies: none new.

## Tests that prove it
- **tetraleaf-node, `tests/node_window.rs`** (at 1, 2, 4, 6 ranks on the M6, 2 × 40 on Kathleen): `NodeBuffer` of f64,
  u32 and `Complex<f64>` with segment lengths that differ by rank (one 0): three rounds of writes, each rank's values a
  function of (round, rank, index), every rank reading every segment bit for bit against that function after each
  round; readers on threads; the segments' ranges; the agreed `TooLarge`. `tests/finalize_guard.rs`: a child with a
  buffer guard alive at finalisation dies of `SIGABRT` (the parent's case list).
- **tetraleaf-exec, operator test (no MPI)**: `the_signatures_once_per_node`: `fits` at exact sizes: the budget one byte
  short of conversions + union signatures fails, at it passes; the rank's share at the floor without sources passes,
  one byte short fails (as CH8.0c1's `the_conversions_once_per_node`).
- **tetraleaf-exec, `tests/helmholtz_node.rs`**: the diagonal cases (direct, interpolated f32, two threads, the library's
  defaults) now run per node with the node's signatures: bit for bit per rank and the one-rank FMM as before, plus a
  third run per node with `signatures_per_rank(true)` bit for bit; the signatures formed summed over the node's ranks
  equal the node's union (counted from each rank's own V lists by key in the check), each rank's at most its share, and
  their sum below the ranks' summed per-rank counts where the node has two or more ranks sharing a source. A budget
  check: a signature budget where the union's signatures with the conversions fit once per node but each rank's
  sources do not fit its share: per node keeps the form at every ranks per node, `signatures_per_rank` drops it from
  two ranks per node on; outputs bit for bit the one-rank FMM where the levels agree. Registered already (CI at 2, 4).
- Unchanged and rerun: `helmholtz_m2l` (the diagonal checks, `PerRank`) and the other Helmholtz executables at 2 and 4
  ranks; `tests/helmholtz/` operator tests.

How the pass reads: bit identity is every output value's bits equal (potentials and gradients, two vectors); on Kathleen
the levels taken (column "M2L") and the evaluation's wall time (the harness's "eval" column, single launches, one
setting per launch) decide: the form kept on levels 2–3 at kD = 1000 under per-node signatures, and its evaluation
below the per-rank signatures' (which run RCR there) by more than Kathleen's in-launch drift (1.20×), is "the barrier
costs less than the form saves". At kD = 500 (no level changes) the time difference states the barriers' cost.

## Checks
`/verify` (fmt; Clippy default and workspace all targets; docs `-D warnings`; `cargo test` at opt-level 1 and
`--workspace`; `run-mpi-tests.sh` at 2 and 4 ranks; `cargo deny --locked check licenses`, no `fftw-sys` in the default
graph). `cargo test -p tetraleaf-node`, `node_window` and `helmholtz_node` at 1, 2, 4, 6 ranks on the M6; `grep -rn
unsafe tetraleaf-node/src`; `helmholtz_node`'s debug time at one rank, opt-level 0.

## Machine runs
Kathleen (Cascade Lake, AVX-512), `tools/kathleen/sync.sh` then `submit.sh` (sources touched first: rsync's old mtimes):
1. `node_window` and `helmholtz_node` at 2 nodes × 40 ranks (`test` QoS): bit identity at 40 ranks per node.
2. One node, 40 × 1, `tools/helmholtz/tasks/ch8-0c2a-runs.sh`: W1 at kD = 500 and 1000, 10⁻⁶, the defaults, `--node-tables
   node` with the node's signatures, the same with `--signatures-per-rank`, one launch each; and 1 × 40 (`--node-tables
   node`, one rank per node) for the checksums where the levels agree. Levels, checksums, the evaluation's and the
   build's seconds, the signature bytes per node and per rank. Expected: levels 2–3 at kD = 1000 back on the form under
   the node's signatures, the evaluation near CH8.0c1's 18.0 s without a budget.

## Constraints and risks
- Constraint 1: no Laplace file. Constraint 2: a signature depends on its multipole alone, and every rank holding a
  source holds its multipole's bits (the plan's exchange), so a signature formed on its owner is the one any rank would
  form; each target's accumulator sums its diagonal pairs in row order as before. Constraint 7: the node's signatures
  counted once per node. Constraint 9: the union counts agreed (the largest over the nodes); the levels a function of
  agreed inputs; under `PerNode` the signatures' part no longer depends on the ranks per node.
- Collectives: `write` in every diagonal level call on every rank of the node (the evaluator calls every level's M2L on
  every rank; pruned and overridden levels are agreed and return before it). A rank panicking in S → F leaves the node in
  the barrier: the panic aborts in the buffer's drop (as `NodeWindow`). The assignment's gathers at build, every rank
  alike.
- The rayon workers never call MPI: `write` runs on the calling thread and its closure uses the pool inside.
- Memory: the node's union is at most the level's boxes; on fine diagonal levels the union is about the sum of the ranks'
  sources (little overlap), so per node equals per rank in bytes there, with two barriers per level call more.

## As built (where the plan's names changed)
- tetraleaf-node: `Node::buffer`, `NodeBuffer<T>` (`write`, `read`, `segment`, `len`, `bytes`, `bytes_on_rank`) and
  `BufferRead`, in `src/window.rs` (`allocate_buffer`); the buffer holds a duplicate of the node's communicator for its
  barriers (leaked, not freed, after finalisation); a write counts itself as a guard (`Counted`), so a finalisation
  during it aborts; a scattered segment is reported as `WindowError::Unshared { misaligned }`. Segments are checked
  aligned to `align_of::<T>()`, not to `SIGNATURE_ALIGN`'s 64 bytes (speed only, never bits).
- tetraleaf-exec: the assignment and the buffer in a new private module `helmholtz/node_signatures.rs` (planned in
  `node_tables.rs`): `signatures_on_node`, `assign` (gather to the leader, owners, scatter back), `node_sources` (the
  unions for the budget, gathered to each leader and reduced by max), the buffer behind a trait object at the concrete
  type. The level call's two steps are now functions both stores share (`s2f_blocks`, `targets_pass`), the per-rank
  path's bits unchanged. `HelmholtzOperator::{with_diagonal_node_sources, diagonal_node_sources, node_signatures,
  diagonal_node_signature_bytes, diagonal_node_signature_bytes_on_rank, diagonal_node_union}` (public) and
  `with_node_signatures`, `with_signatures_per_node` (crate); `DiagonalTimes::barriers`. The builder: step 1 agrees
  `signatures_per_rank`, `pair_calls`, whether a signature budget binds and its value (all under `PerNode`) in its
  all-reduce and splits the node it keeps in `Agreed::signature_node`; `tables` still splits its own node for the tables
  (unchanged); the node's signatures attach after the V rule's second plan, their time in `HelmholtzBuildTimings::operator`.
  Under node signatures the rank's own store of signatures is not sized (`DiagonalSettings::signatures_per_node`; the
  self-review found it allocated at build first), and no buffer is made where no level reaches the form.
- tetraleaf-validate: the option is `--signatures rank|node` (planned as `--signatures-per-rank`); `Case::signatures_per_rank`,
  `Row::{node_signature_bytes, diagonal_barriers}`, the column "M2L"'s `; signatures/node <MB> MB/rank <MB>`, the table
  "Diagonal M2L"'s last column "barriers s"; `check_node_tables` checks them.
- Tests: the plan's count "from each rank's own V lists by key" is the operator's own union (the shares over the node sum
  to it, each rank's at most its per-rank count, `check_signatures`); the plan's budget check is `check_signature_budget`
  (a budget from a probe's unions that holds every level once per node: kept per node at 1, 2, 4, 6 ranks bit for bit,
  per rank 1 of 2 levels at 2 ranks per node and 0 at 4 and 6); `check_disagreement` also covers `signatures_per_rank`
  and the budget under `PerNode` (added at the self-review).

## Results
Report: `tetraleaf-validate/results/helmholtz-ch8-0c2a.md`.
- Bit for bit, per node against per rank and `signatures_per_rank` and the one-rank FMM: `helmholtz_node` on the M6 at 1,
  2, 4, 6 ranks and on Kathleen at 2 nodes × 40 (job 690118, node-c11a-[129,138]; at 40 ranks per node rank 0's node
  formed 858 signatures where its ranks formed 10,556 per rank). Mutation (every signature read at the reading rank's own
  segment): both ranks failed at 2 ranks. `node_window` (the buffer) at 1, 2, 4, 6 ranks on the M6 and 2 × 40 on Kathleen
  (job 690127). After the self-review's fixes `helmholtz_node` again at 1, 2, 4, 6 (M6) and 2 × 40 (job 690126).
- Kathleen 40 × 1 and 1 × 40 (job 690119, node-c11b-002), W1 at 10⁻⁶, the defaults with `--node-tables node`, A B B A:
  at kD = 1000 the node's signatures keep levels 2–7 on the form (2–3 back; per rank under the budget 4–7), evaluation
  12.93 s against 53.41 s per rank (medians of 2; 18.03 s per rank without a budget, 13.99 s at 1 × 40), checksum
  674f1ef4da0032c2 as 1 × 40 and the run without a budget; the node's buffer 2.4 GB (largest segment 76 MB) against 8 GiB;
  barriers 1.83 s of the evaluation. At kD = 500 the same levels, 2.58 s against 3.57 s, the same checksum. The
  acceptance's first branch holds; the barrier question does not arise.
- Debug time of `helmholtz_node` at one rank, opt-level 0: 94.7 s (CH8.0c1: 70.4 s; a third run per diagonal case and
  `check_signature_budget`), above tetraleaf-exec's minute, flagged in the PR.

## Pending runs
None. After the self-review's fixes, at 2 nodes × 40 on Kathleen: `helmholtz_node` job 690126 (node-c11a-[006,095];
`check_signature_budget` kept 2 levels per node, 0 per rank at 40 ranks per node) and `node_window` job 690127
(node-c11a-[035-036]), both passed.

## Open questions
None (the four of the plan signed off above).
