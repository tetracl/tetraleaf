# tetraleaf-node

Purpose: buffers shared by the MPI ranks of one node. `Node` (the communicator of
`split_shared`); `NodeWindow<T>`, a slice in an `MPI_Win_allocate_shared` window that the node's
first rank (the leader) fills and every rank of the node reads (Helmholtz CH8.0a); and `NodeBuffer<T>`,
a window in which each rank writes a segment of its own in a collective `write` and every rank reads
every segment (Helmholtz CH8.0c2a, the diagonal form's source signatures per node; the user at its
plan, 2026-12-09: "NodeBuffer as proposed (Recommended)"). The design of their use for the FMM tables
(CH8.0b–d) in `docs/design/node-tables.md`; the records `docs/helmholtz/tasks/CH8.0a.md` and `CH8.0c2a.md`.

## Rules
- `unsafe` only in `src/window.rs`, which allows it in its file (`#![allow(unsafe_code)]`); the package
  denies it everywhere else (`[lints.rust] unsafe_code = "deny"`). Every `unsafe` block carries a
  `// SAFETY:` comment directly above it, and every public function stays safe. The FFI is rsmpi's
  `mpi::ffi` (mpi-sys 0.2.4); never a direct `mpi-sys` dependency.
- `Node::split`, `Node::window`, `Node::buffer`, `NodeBuffer::write` and the drop of a `NodeWindow` or a
  `NodeBuffer` are collectives: every rank of the node
  calls them in the same order. A window lives as long as the FMM build that made it; never hold one in
  a process-wide cache that ranks may evict at different times.
- A `NodeWindow` is written once, by the leader, inside `Node::window`, and never after. A `NodeBuffer`
  is written only inside its collective `write` (`&mut self`, between two barriers of the node), each
  rank its own segment alone, and has no owned guard: a guard alive on any rank keeps every rank's
  write waiting, which is what makes a read never meet a write. Values are read only through a guard (`NodeWindow::read`, `WindowRead`; or the owned `NodeWindow::read_arc`,
  `SharedRead`, Helmholtz CH8.0b), whose slice borrows the guard: never give `NodeWindow` a `Deref` or
  any other path to its memory that bypasses the guard's count, which is what makes `MPI_Finalize`
  with a read alive abort rather than free memory a slice still reads (`src/window.rs`,
  "Finalisation"). The guards' slices come from the private `counted_values` of each type. Take a borrowed
  guard per level call, not per value; a table that holds its window for its life holds a
  `SharedRead` (the user, 2026-12-09, at CH8.0b's plan: "Owned guard + dependency (Recommended)").
- New element types go into `Plain` only if the bit pattern of zeros is a value and they have no
  padding.
- Every check that one rank makes is agreed over the node before it returns, so an error is every
  rank's or none's.
- Dependencies: `mpi`, `thiserror` and `num-complex` (`Plain` for `Complex<f32>` and `Complex<f64>`,
  Helmholtz CH8.0c1: the user at its plan, 2026-12-09, "node depends on num-complex (Recommended)"),
  through `[workspace.dependencies]`. This crate depends on no
  other tetraleaf crate, and tetraleaf-math, -ref and -tables never depend on it (they stay free of
  MPI): a table holds a window through an owner trait of its own crate.

## Tests and checks
- One MPI-initialising test, `tests/node_window.rs`: every type and length against a private copy bit
  for bit, `fill` once per node, several windows at once, the agreed errors, readers on threads, a read
  after finalisation (a panic), the owned guard (CH8.0b), the complex types (CH8.0c1), the buffer (CH8.0c2a: segments of different
  lengths, one empty, written three times and read back by every rank, on threads, too large, after
  finalisation). It fails on every rank or none. In CI at 1 rank (`cargo test`) and at 2
  and 4 (`run-tests-mpi`, the list of `.github/scripts/run-mpi-tests.sh`); by hand at 6 on the M6 and
  across 2 nodes on Kathleen (`tools/kathleen/submit.sh --qos=test --nodes=2
  --export=ALL,MPI_TESTS_ONLY=node_window -- mpi.sbatch 80`).
- `tests/finalize_guard.rs`: the parent never initialises MPI and runs itself as a child (a
  singleton), five times: with a guard alive at `MPI_Finalize` the child dies of `SIGABRT` with the guard's
  message (and with an owned guard alone holding the window, CH8.0b, and with a buffer's guard, CH8.0c2a), with the guard dropped first it
  exits cleanly; a child that panics with a window alive dies of `SIGABRT` in the window's drop (CH8.0b:
  a drop while panicking aborts rather than wait in `MPI_Win_free`). Under `cargo test` only (it skips under
  `mpirun`); not in the MPI list.
- Before finishing: `cargo clippy -p tetraleaf-node --all-targets -- -D warnings`,
  `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-node`, and the MPI test at 2, 4 and 6 ranks
  (`MPI_TESTS_ONLY=node_window .github/scripts/run-mpi-tests.sh build <list>`, then `run <list> 2 4 6`).
- `grep -rn unsafe tetraleaf-node/src` finds `window.rs` alone, each block under a `// SAFETY:` line.
