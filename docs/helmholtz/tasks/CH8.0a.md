# CH8.0a The node window

Started 2026-12-09 on `tbetcke/h-ch8-0a`. Roadmap: "CH8.0a The node window. A crate `tetraleaf-node`
(`unsafe_code = "deny"`, `#[allow]` on its one module `window`): `Node` (the `split_shared` communicator) and
`NodeWindow<T>`, a safe read-only slice in an `MPI_Win_allocate_shared` window that the node's first rank fills,
freed collectively on drop; the design of CH8.0b–d in `docs/design/node-tables.md` (lifetime, protocol, packing,
memory accounting, Laplace left out). *Done when:* the window's MPI test bit for bit against private copies at
1, 2 and 4 ranks (CI) and at 2 nodes × 40 ranks on Kathleen; every public function safe, a `// SAFETY:` comment on
every block, root `CLAUDE.md`'s `unsafe` rule amended; no Laplace or Helmholtz path changed. *Needs:* CH4.0.
*Machines:* Kathleen. *Sign-off:* the `unsafe` exception." Proposal: none (CH8.0 was added to the roadmap at CH4.0,
#211's question 1; it has no §10 row); §2 constraints 1, 2 and 7; §7 (memory per node).

CH8.0 split on 2026-12-09 into CH8.0a–d (the user: "a–d as proposed (Recommended)"): one copy of the tables per node
needs an `unsafe` exception, a change to how the table store holds its parts, the diagonal form's tables and
signatures and runs on two machines, more than one reviewable PR. Signed off at this plan, 2026-12-09:
- the FFI in a new crate `tetraleaf-node`, every other crate keeping its `forbid` (the user: "New crate
  (Recommended)"); the alternative, a module of tetraleaf-exec moved to `deny`, not taken;
- a window lives as long as the FMM build that made it and is freed collectively when the FMM drops; shared parts
  stay outside the process table store, which keeps its private parts across builds (the user: "Per FMM build
  (Recommended)"); a node-level store with collective eviction not taken;
- Laplace's tables left out, the reason in the design note (the user: "Leave out, with reason (Recommended)").
The permission to call MPI through `mpi-sys` where rsmpi has no safe API is the user's of 2026-10-10 (Phase 5N T3;
`docs/design/node-m2l.md` §6).

## Goal
A safe, tested node-shared read-only buffer, and the design that CH8.0b–d build the shared tables on.

## Acceptance (roadmap *Done when*, verbatim)
The window's MPI test bit for bit against private copies at 1, 2 and 4 ranks (CI) and at 2 nodes × 40 ranks on
Kathleen; every public function safe, a `// SAFETY:` comment on every block, root `CLAUDE.md`'s `unsafe` rule
amended; no Laplace or Helmholtz path changed.

## Read first
- `docs/design/node-m2l.md` §2.6 (the spike: one window per node, the first touch on socket 0), §6 (the options and
  the permission), §11 (the node budget removed from Laplace at CHA.3).
- rsmpi 0.8.2: `mpi::ffi` re-exports `mpi-sys` 0.2.4 (no new dependency); `Communicator::split_shared`;
  `CommunicatorHandle`'s `Drop` (`MPI_Comm_free`, a collective in `Drop`: the precedent for the window's).
- mpi-sys' bindings (`target/*/build/mpi-sys-*/out/functions_and_types.rs`): `MPI_Win_allocate_shared`,
  `MPI_Win_shared_query`, `MPI_Win_lock_all`, `MPI_Win_sync`, `MPI_Win_unlock_all`, `MPI_Win_free`,
  `MPI_Win_get_attr` with `MPI_WIN_MODEL`, `MPI_Is_thread_main`, `MPI_Query_thread`, `MPI_Finalized`.
- The tables' storage: `tetraleaf-tables/src/helmholtz/store.rs` (parts as `Arc`, the cap, eviction),
  `dense.rs`, `batched.rs`, `classes.rs` (`Arc<Vec<T>>` per level), `diagonal/`, `plane_wave/merge.rs`; the node
  budgets in `tetraleaf-exec/src/helmholtz/fmm.rs` (`DEFAULT_DENSE_NODE_BUDGET`, `…_PLANE_WAVE_…`, `…_RCR_…`,
  `DEFAULT_SIGNATURE_NODE_BUDGET`, divided by the ranks per node).

## Changes
1. **`tetraleaf-node`** (new; package `tetraleaf-node`, library `tetraleaf_node`; a workspace member and default
   member; dependencies `mpi` and `thiserror` through `[workspace.dependencies]`; `[lints.rust] unsafe_code = "deny"`):
   - `lib.rs` (no `unsafe`): `Node`, the communicator of `split_shared` (`Node::split(&comm)`, collective over
     `comm`), with `rank`, `size`, `is_leader` (node rank 0), `communicator`; `Node::window`.
   - `window.rs` (`#![allow(unsafe_code)]`, the crate's one `unsafe` module): `Plain`, a sealed trait for the element
     types whose every bit pattern of zeros is a value and that have no padding (f32, f64, u8, u32, u64, i32, i64,
     usize); `NodeWindow<T: Plain>`; `WindowError` (thiserror).
   - `Node::window::<T>(len, fill) -> Result<NodeWindow<T>, WindowError>`: collective over the node. The leader
     allocates `len` elements, every other rank 0; the leader zeroes them (MPI's memory is uninitialised), calls
     `fill(&mut [T])` once, and the window is synchronised (`MPI_Win_lock_all(MPI_MODE_NOCHECK)`, the stores,
     `MPI_Win_sync`, the node's barrier, `MPI_Win_sync`, `MPI_Win_unlock_all`: no epoch stays open, so
     `MPI_Finalize` never meets one). Every other rank takes the leader's base by `MPI_Win_shared_query` and checks its
     size, the alignment of `T` and the window's memory model (`MPI_WIN_UNIFIED`); the node agrees on every check in
     one all-reduce, so an error is every rank's (the window freed first) or none's. `fill` runs on the leader alone.
   - `NodeWindow<T>`: `Deref<Target = [T]>` (read only, the memory never written after the barrier); `len`,
     `bytes` (the node's), `bytes_on_rank` (the leader's `bytes`, 0 elsewhere). `Drop` calls `MPI_Win_free`, a
     collective over the node: every rank drops its windows in the same order, as rsmpi's communicators; it checks
     first that MPI is not finalized (then nothing to free) and that the calling thread may call MPI (`MPI_Query_thread`
     `Multiple`, or `MPI_Is_thread_main`), and panics before any MPI call otherwise. `Sync` and `Send` (stated by
     `unsafe impl`, with the reason), so that tables holding one are shared with the rayon workers, which only read.
   - `CLAUDE.md` (the crate's rules: the one `unsafe` module, the collective drop, the tests); `README.md` as the
     other crates'.
2. **Root `CLAUDE.md`**: the `unsafe` rule names `tetraleaf-node`'s `window` module (the `deny` crate and its one
   `allow`); the crate list of the intro; the MPI test list (`node_window`).
3. **`.github/scripts/run-mpi-tests.sh`**: `test tetraleaf-node node_window` in the list (CI's `run-tests-mpi` runs it at
   2 and 4 ranks; `run-tests` at 1 through `cargo test`).
4. **`docs/design/node-tables.md`** (new): the design of CH8.0b–d. The lifetime (per build, the collective drop, the
   store's parts private); the protocol (every rank knows each shared part's key and length, the leader computes or
   takes it from its process store and fills, the others read; a parallel fill by the node's ranks as a later
   option); packing (one window per family per build, parts at offsets, not one per part: each window is a shared
   segment); how the tables hold a part (an owner trait in tetraleaf-tables, which stays MPI-free, implemented for
   `Vec` and `NodeWindow`); the memory accounting (a budget counts a window once per node; `bytes_on_rank`); the
   first touch on the leader's socket (node-m2l.md §2.6: node and socket within 12 %); the backing store (`/dev/shm`
   on Linux) and its size on Kathleen and locust; the failure modes (a panic in `fill` leaves the node in the
   barrier, as any one-rank panic in a collective); Laplace left out, with the reason (its tables are one set for
   every level, about 17 MB per rank at f64 p = 8, 0.7 GB per node at 40 ranks; Phase 5N found threads give the
   window's gain; constraint 1); bit identity (a shared part is the part the private build computes, the same bits).
5. `docs/design/workspace-structure.md`: the crate in its list, if it lists the crates.

No change to tetraleaf-exec, tetraleaf-tables, tetraleaf-plan, tetraleaf-octree, any Laplace or Helmholtz path, any
convention or `tetraleaf-plan`'s interface. Dependencies: none new (rsmpi's `mpi::ffi`; `thiserror` already in the
workspace); `Cargo.lock` gains the new package only.

## Tests that prove it
One MPI-initialising test, `tetraleaf-node/tests/node_window.rs` (at `Threading::Funneled`, as tetraleaf-exec's),
every check on every rank, failures counted and agreed in one all-reduce so the test fails on every rank or on none:
- For f64, f32, u32 and u64 and lengths 0, 1, 1,000 and 2²⁰ + 3: the window's slice equals, bit for bit, a private
  `Vec` filled by the same function (values that depend on the index and the type, NaN and signed zeros among the
  floats, compared by bits).
- `fill` ran once on the leader and never elsewhere (a counter, summed over the node: 1 per node).
- On a non-leader the slice's address is not its private copy's and `bytes_on_rank` is 0; on the leader it is
  `bytes`; `bytes` the same on every rank of the node.
- Several windows alive at once, of different types, read interleaved, dropped in creation and in reverse order.
- The node: `Node::size` equals the ranks on the host (the run's ranks on one machine; on Kathleen 40 per node), the
  leaders' count over the world equals the nodes (1 on one machine, 2 on Kathleen).
- A length disagreement (a non-leader passing another length) returns `WindowError` on every rank of the node, and
  the node goes on to make a good window after it.
- Threads: a window shared by reference with a rayon-free `std::thread::scope` of 4 threads, each summing the slice:
  the same sums (the `Sync` claim; no MPI call off the main thread).
Unit tests without MPI: none (dropped at the self-review: `Plain`'s zero pattern is a property of the sealed types,
and every type is exercised by the MPI test instead). Added at the self-review: every other `Plain` type (u8, i32,
i64, usize) at length 1,001, and a window kept past the universe, whose read panics (`Deref` checks `MPI_Finalized`).
Ranks and machines: the M6 at 1, 2, 4 and 6 ranks; CI at 1 (`cargo test`), 2 and 4; Kathleen 2 nodes × 40
(`test` QoS) with `MPI_TESTS_ONLY=node_window`. Trusted path: the private `Vec`.

## Checks
`/verify` (fmt, Clippy default and workspace all targets, `cargo test` and `--workspace` at opt-level 1, docs
`-D warnings`, `run-mpi-tests.sh` for `node_window` at 2, 4 and 6 ranks, `cargo deny --locked check licenses`).
`grep` that `unsafe` appears only in `tetraleaf-node/src/window.rs` and that every `unsafe` block has a `// SAFETY:`
comment directly above. Miri cannot run MPI; none.

## Machine runs
Kathleen, `tools/kathleen/submit.sh --qos=test --nodes=2 -- mpi.sbatch 80` with `MPI_TESTS_ONLY=node_window`
(checked to pass through `submit.sh`; otherwise a job of its own): decides the 2-node acceptance (two leaders, the
backing store on a diskless node). Correctness only, no timing.

## Constraints and risks
- Constraint 1: no Laplace path or default touched (a new crate that nothing depends on yet).
- Constraint 2 (determinism): the window holds what the leader's `fill` writes; the test checks bits.
- Soundness: the memory is created by MPI, zeroed before a `&mut [T]` exists, written only by the leader inside
  `fill`, read only after the barrier, freed only by `MPI_Win_free`, which every rank of the node calls before
  MPI unmaps the segment; a slice borrows its window. Risks: an MPI whose shared windows are not unified (checked,
  an error); a drop on a thread that may not call MPI (checked, a panic); a drop on one rank only (a hang, as for any
  collective: documented, the reason the lifetime is the FMM's).
- Kathleen's diskless nodes: `/dev/shm` is memory; a large window counts against the node's 192 GB (CH8.0d).

## Results

- The crate: `tetraleaf-node/src/lib.rs` (`Node`, no `unsafe`), `src/window.rs` (`Plain`, `NodeWindow`, `WindowError`,
  `allocate`; every `unsafe` block under a `// SAFETY:` comment), `tests/node_window.rs`. Dependencies `mpi` and
  `thiserror` only; licences pass.
- `node_window`: passed on the M6 at 1 rank (`cargo test`, 3.8 s at opt-level 0, load 5–7), at 2, 4 and 6 ranks
  (`run-mpi-tests.sh`, 0.5–0.7 s), printing "6 ranks on 1 node(s)"; on Kathleen, job 689832 (nodes
  node-c11b-[035,042], `test` QoS, `mpirun --bind-to core`), at 80 ranks "80 ranks on 2 node(s), 40 on rank 0's"
  (6.6 s) and at 2 (0.9 s), both passed. The test checks that the node sizes add up to the world; the 2-node claim
  rests on that printed line (the test asserts no node count, which depends on the launch).
- A mutation (the leader skipping `fill`) failed on both ranks at 2 ranks (103 failed checks, agreed).
- Self-review by a subagent: one blocking finding, fixed (a window read after `MPI_Finalize` reached freed memory from
  safe code; `Deref` now checks `MPI_Finalized` and panics, tested). Its residue, a finalisation on one thread during a
  read on another, is not excluded by the types: question 1. Non-blocking findings fixed: the test's run instructions,
  the untested `Plain` types, CH8.0c's *Done when* against the note's §7 (the signatures' scratch binds W1 at
  kD = 1000's levels 2–3), the note's rule that only `&` references reach the rayon workers. Not changed: the size
  check stays `==` (MPI-3.1 §11.2.3: `MPI_Win_shared_query` returns the size given at allocation).
- The run-time guard (the user, 2026-12-09, on #319, after the residue of the self-review's finding was put to them:
  "Yes, add the runtime guard to #319"). A deviation from "Changes" item 1: `NodeWindow` no longer dereferences to
  `&[T]`; `NodeWindow::read` returns a `WindowRead` guard, counted in a process-wide reader count, whose slice
  borrows it. Before the first window, `allocate` puts an attribute on `MPI_COMM_SELF` (`MPI_Comm_create_keyval`,
  `MPI_Comm_set_attr`) whose delete callback `MPI_Finalize` calls first (MPI-3.1 §8.7.1): it marks the process
  finalising and aborts it if any guard is alive; a read begun after the mark panics. Counter and mark sequentially
  consistent, so a concurrent read and finalisation cannot both miss each other. The alternative, a `NodeWindow`
  borrowing rsmpi's `Universe`, not taken (a lifetime on every holder, no `Universe` when MPI is initialised outside
  rsmpi, no FMM stored beside its universe).
  - `tests/finalize_guard.rs` (not an MPI-list test: the parent never initialises MPI and runs itself as a singleton
    child twice): a guard alive at `MPI_Finalize` kills the child by `SIGABRT` with the guard's message; the guard
    dropped first lets it exit cleanly. Passed on the M6. A mutation (the callback not aborting) failed it, and the
    child then read `-3.6e-…` from freed memory where it had written 2.0: the hole the guard closes, shown. On
    Kathleen (Open MPI 4.1.6), job 689909 (node-c11b-004, `cargo test -p tetraleaf-node` at e1ca94d1): passed, with
    `node_window` at one rank.
  - `node_window` reads through guards (4 threads each taking one); passed at 1, 2, 4 and 6 ranks on the M6 and on
    Kathleen, job 689910 (node-c11a-[053,056]), at 80 ranks on 2 nodes, 40 per node (6.1 s), and at 2 (0.9 s).
  - The tables' owner type of CH8.0b must hand out a guard or call a closure, not a bare `&[T]`
    (`docs/design/node-tables.md` §5).

## Pending runs
None. The 2-node job again after the self-review's changes to the test: job 689842 (nodes node-c11a-[082,088],
synced at the code of 647b68aa), "80 ranks on 2 node(s), 40 on rank 0's", passed at 80 (4.3 s) and at 2 (0.9 s),
the read after Open MPI 4.1.6's finalisation a panic on every rank.

## Open questions
1. The `unsafe` exception (sign-off): `tetraleaf-node/src/window.rs` as the one module with `unsafe` outside
   tetraleaf-simd, tetraleaf-kernels and spikes/, root `CLAUDE.md`'s rule amended: the shared window's FFI, the read
   guard's slice, and the finalisation watch (two `extern "C"` callbacks on `MPI_COMM_SELF`). The residue of the
   self-review's finding is closed by the run-time guard (the user, 2026-12-09: "Yes, add the runtime guard to
   #319"). **Signed off 2026-12-09 on #319, as recommended (the user: "Q1 signed off as recommended, merge when green").**
