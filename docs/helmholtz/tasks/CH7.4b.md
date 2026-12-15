# CH7.4b The diagonal form on the device

Started 2026-12-15 on `tbetcke/h-ch7-4b`. Roadmap: "CH7.4b The diagonal form on the device. `HelmholtzDevice` runs the
diagonal levels' M2L on CH7.4a's kernels by default (S → F of the level's diagonal sources in batches under a device
budget, the pairs, F → R, then the level's RCR pairs on `helmholtz_rcr` in row order), the host stores' regions per
call; the source signatures per rank on the device under every `NodeTables` [...] *Done when:* the device FMM within the
host's error by CH7.1b's reading on diagonal cases (W1 at kD = 100 and above, real and complex k), P ranks bit for bit,
on the CPU runtime and CUDA; the kernels' first-run compile per backend (one variant per kernel, not per degree)."
Proposal: §10 CH7.4; §2 (constraints 1, 2, 4, 7, 8, 9); §5.4 (the level call), §6.5 ("Diagonal M2L", "Transforms").
Decided at CH7.4a (the user, 2026-12-15: "Per rank on device (Recommended)").

## Goal

The Helmholtz device FMM runs the M2L of every level whose host M2L is the diagonal form on the device, with CH7.4a's
kernels, so that a default device FMM at kD ≥ 100 keeps its high-frequency levels on the device.

## Acceptance (proposal §10 CH7.4, verbatim)

"as CH4.2 on the device; device locals against the host's within error (the grids may differ, Section 6.5)". CH7.4a
showed "as CH4.2" per pair and per row (`docs/helmholtz/tasks/CH7.4a.md`); CH7.4b shows the FMM: the device FMM within
the host's error by CH7.1b's reading (CH7.3d's, `tests/helmholtz_device.rs`: the device − host difference, φ and ∇φ
over every target, within a hundredth of the host's error against the direct sum; the errors within 0.1 % of the
host's; P ranks bit for bit the one-rank device FMM), stated here before the runs.

## Read first

- `tetraleaf-exec/src/helmholtz/operator_diagonal.rs` (`diagonal_m2l`, `targets_pass`, `s2f_blocks`): the host level
  call, its slots (the distinct sources with a diagonal pair, ascending), its order per target (the diagonal pairs in
  row order into an accumulator, F → R, then the RCR pairs in row order).
- `tetraleaf-exec/src/helmholtz/device.rs` (CH7.1b's translations: `rcr_call`, `translate_on_device`, the regions).
- `tetraleaf-kernels/src/helmholtz_diagonal.rs` (CH7.4a).
- `tetraleaf-exec/src/helmholtz/fmm.rs`'s `signatures_per_node`; `node_signatures.rs`.

## Changes (`tetraleaf-exec` only)

- **The source signatures per rank with a device** (the decision): `signatures_per_node` is false with a device
  backend, so the node's `NodeBuffer` of signatures is never made: no collective in a diagonal level call, on the
  device or on the host fallback. The levels are those of the same settings with `signatures_per_rank` (they may
  differ from the per-node choice only where a signature budget binds, as that setting's docs say). The conversions'
  and transfer functions' tables stay per node on the host (`NodeTables`), read once at attach.
- **`HelmholtzOperator::diagonal_device_level(level)`** (crate-private, `gpu`): the level's `DiagonalLevel` where the
  host's M2L dispatch reaches the diagonal form (not pruned, not left out, no waves, the form's tables), else `None`.
- **At attach, per diagonal level** (M2L placed on the device): the conversions' and transfers' arrays uploaded
  (`DiagonalConversions`, `DiagonalTransfers`); from the plan's V view of the local window: the slots (the distinct
  sources with a diagonal pair, ascending box index), the targets with a diagonal pair (window rows), their pairs view
  (slot, offset) in row order (`DiagonalPairs`), and the level's other pairs as a grouped view for `helmholtz_rcr`
  (RCR tables of the level, as CH7.1b's M2L) where its degree is within `rcr_max_degree`, else run on the host after the
  download (`HelmholtzTables::m2l` per pair in row order on the host stores, serial). Buffers: the level's signatures
  (slots · m · samples), a `DiagonalScratch` for a batch of columns and the accumulators of a chunk of targets, each
  batch and chunk sized to `DIAGONAL_DEVICE_BUDGET` (256 MiB per buffer).
- **Per level call** (as CH7.1b's translations): the level's multipoles and the window's locals up (two uploads); S → F
  of the slots in batches; per chunk of targets: zero the accumulators, the pairs, F → R into the locals' region; the
  RCR pairs (`helmholtz_rcr` on the filtered view) into the same region; the region down (one download); then the host
  RCR pairs where the degree is above the kernels'. Every rank reaches the same calls; no collective.
- **Counters**: `HelmholtzDeviceCounters::diagonal_launches`, the last evaluation's launches inside diagonal level calls
  (the transfer check's allowance).
- Docs: `helmholtz::device`'s module docs (a section "The diagonal form on the device", the residency table, "Per
  evaluation"), `tetraleaf-exec/CLAUDE.md`'s device lines.

No change to `tetraleaf-kernels`, `tetraleaf-tables`, `tetraleaf-plan`, Laplace's paths, a convention, a dependency or
CI.

## Tests that prove it

`tests/helmholtz_device.rs` (its own MPI executable), on the CPU runtime (CI's `run-tests-kernels` runs it at one
rank; by hand at 2 and 4 ranks) and CUDA (locust), by CH7.1b's reading (stated above):

- **The diagonal form at small sizes** (debug and release): the cube at kD = 20 + 2i, ε = 10⁻³ (complex k) and the cube
  at kD = 20, ε = 10⁻⁶ (real k, release), under `HelmholtzDiagonal::Rule` (diagonal and RCR pairs on a level) and
  `HelmholtzDiagonal::Tolerance(0.1)` (whole levels diagonal), one and three vectors: `check_device` (the default
  placement, every kind on the device) against the host FMM of the same settings; and a check that some level has the
  form and that the device's diagonal calls launch (`diagonal_launches` > 0 on some rank), so the test cannot pass on
  the host fallback.
- **The defaults at kD = 100** (release, `library_defaults`: the diagonal form by the time rule, `NodeTables::Auto`):
  the existing `check_host_bits`, `check_device` and `check_each_kind`, now with the diagonal levels on the device;
  the diagonal launches asserted.
- **W1 at kD = 100 and above** (the roadmap's *Done when*; locust, CUDA, release): `tetraleaf-validate`'s harness has no
  device backend for the Helmholtz FMM, so the W1-like case is the test's clusters at kD = 100 (3,000 points) and a new
  case at kD = 200 (the clusters, ε = 10⁻⁶, release, CUDA and the CPU runtime): the same checks. Real and complex k:
  the cube at kD = 20 + 2i and a clusters case at kD = 100 + 2i (release).
- **The host RCR path of a diagonal level** (degree above `rcr_max_degree`): the CPU runtime's 32 kB shared memory
  (CI's, p ≤ 31) puts the kD = 100 levels' RCR pairs on the host loop; CUDA (p ≤ 84) on the kernel: both paths run.
- **P ranks**: every `check_device` checks the one-rank device FMM bit for bit (`check_one_rank`) at 2 and 4 ranks
  (several ranks of one node: under the host's `NodeTables::Auto`, per node; the device's signatures per rank).
- **The transfers** (`check_transfers`): a diagonal call two uploads and one download as a translation call, its
  launches within `diagonal_launches`.
- **`signatures_per_node`**: a unit test, false with a device backend.

## Checks

`/verify` for the locust lane: on the M6 `cargo fmt`, Clippy of `tetraleaf-exec` (no features, `cpu,metal`), `cargo
check -p tetraleaf-exec --features cuda`, docs, `helmholtz_device` at 1 and 2 ranks on the CPU runtime (debug and
release). On locust: Clippy `cpu,cuda`, `helmholtz_device` with `cpu,cuda` in release at 1, 2 and 4 ranks, the
workspace's Clippy and `cargo test --workspace` at opt-level 1, the MPI list at 2 and 4 ranks, and the compile times
(`CUBECL_DEBUG_LOG`) of the first device FMM per backend.

## Machine runs

locust: the tests above with CUDA (correctness), and once with `CUBECL_DEBUG_LOG` for the diagonal kernels' first-run
compile per backend. No timing (CH7.6).

## Constraints and risks

- Constraint 1: no Laplace path (the Helmholtz device operator and builder only).
- Constraint 2: each target's local is its own diagonal pairs in row order, its F → R and its RCR pairs in row order;
  batches and chunks change no bit (CH7.4a's identities), so P ranks give the one-rank device FMM's bits.
- Constraint 7 and 9: the device's signatures are per rank; the levels the form takes are decided as before, on every
  rank alike (the host's choice; the budget per rank under the device).
- Risk: the signatures of a level on the device (slots · m · samples · 16 bytes) bounded by the host's diagonal budget
  per rank (the choice's), not by the device's memory: a failed allocation is the build's `FmmError::Device`.
- Risk: the host RCR loop (degree above the kernels') is serial; correct, and its time CH7.6's.

## Pending runs

## Open questions
