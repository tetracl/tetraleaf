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

## Results

`tests/helmholtz_device.rs`, release, on the M6's CPU runtime (1 rank) and on locust (Grace's CPU runtime and the H100,
one process with both backends, at 1, 2 and 4 ranks; the final tree 150 s, 156 s and 120 s). Every check passed. The measure is
φ and ∇φ over every target, relative ℓ2, against the host FMM of the same settings; the errors are against the direct
sum, every target, per vector; "the form's effect" is the host FMM with the form against the same host FMM without it
(`HelmholtzDiagonal::Off`).

| Case (the form's levels: classes) | device − host (φ) | host error (φ) | fraction | the form's effect | device error / without the form | / the host's |
| --- | --- | --- | --- | --- | --- | --- |
| cube kD = 20 + 2i, 10⁻³, the rule (2: 34) | 4.6·10⁻¹⁴ | 4.2·10⁻⁵ | 10⁻⁹ | 5.9·10⁻¹⁴ | 1.000 | 1.000 |
| cube kD = 20, 10⁻⁶, Rotation and the rule (2: 29, 3: 1; degree 15) | 4.9·10⁻⁹ | 7.5·10⁻⁸ | 0.065 | 5.2·10⁻⁹ | ≤ 1.0032 | ≤ 1.0012 |
| clusters kD = 100, the defaults (2: 34, 3: 34) | 3.1·10⁻¹¹ | 2.8·10⁻⁸ | 1.1·10⁻³ | 2.0·10⁻⁹ | 1.009 | 1.000 |
| clusters kD = 200, the defaults (2, 3, 4: 34) | 3.1·10⁻¹¹ | 2.2·10⁻⁸ | 1.4·10⁻³ | 3.8·10⁻⁹ | 0.981 | 1.000 |
| clusters kD = 100 + 2i, the defaults (2: 32) | 2.5·10⁻¹³ | 3.1·10⁻¹⁰ | 8·10⁻⁴ | 1.8·10⁻¹² | 1.000 | 1.000 |

The same to two or three digits on all three backends; one and three vectors alike; P ranks bit for bit the one-rank
device FMM at 2 and 4 ranks on both locust backends. `check_diagonal_launch`: every case launches the device's
diagonal calls (24 to 96 launches per evaluation) and none with M2L on the host. The kD = 20 case at 10⁻⁶ runs its
other pairs on `helmholtz_rcr` (degree 15); the kD = 100 + 2i case's other pairs (degree above the CPU runtime's 31, within
the H100's 84) run on the host loop on the CPU runtime and on the kernel on the H100: both paths.

**The machine classes** (the rule's "a rule that reads the machine class runs its worst cases on every class"): the
defaults' levels read the class (Batched's crossover, the waves, the form's time rule). NEON (the M6, Grace) takes the
form on levels 2–3 at kD = 100 and 2–4 at kD = 200; AVX2 (dps31's x86 CPU runtime, correctness only) on level 2 at
kD = 100 and 2–3 at kD = 200, with device − host 1.3·10⁻¹⁴ and 1.1·10⁻¹² (fractions 1.5·10⁻⁶ and 7.8·10⁻⁵ of the host's
error), and there the other pairs' host path runs at the defaults' degrees too (5 pairs). CI's x86 runner took no form
on the debug case under `default_builder`'s Auto (the first CI run); the case now runs under Rotation, the same levels
on every class. AVX-512 (Kathleen) has no device and did not run.

**Compile time** (`CUBECL_DEBUG_LOG`, locust, the first device FMM of each backend; a compile time, not a timing): one
variant per diagonal kernel per backend, seven each, the same variant on every level and degree. Grace's CPU runtime:
gather 19.7 ms, GEMM 58.9 ms, E ± O 14.2 ms, combination 19.2 ms, pairs 24.8 ms, fold 19.8 ms, scatter 18.1 ms
(174 ms in all). The H100: 27.2, 50.0, 14.4, 22.8, 23.3, 21.9 and 21.3 ms (181 ms in all).

**Why one case's device − host is 6.5 % of the host's error, and why that is the form's rounding.** On the cube at
kD = 20, ε = 10⁻⁶, the rule takes the form on low-frequency levels (k a ≈ 2–4, degree 15), where the form's error is
its amplified rounding (CH7.4a: device − host per pair up to 0.033 E, E carrying the rounding term C_T u). There the
form moves the host's output by 5.2·10⁻⁹ (its whole effect), and two roundings of it differ by about as much:
- the host's own two φ-step paths, the product and rustfft (signed off as equal to rounding, CH4.6a1), on the same
  tables, differ by 3.8·10⁻⁹ on this case (a run of the feature `rustfft`, the M6);
- with M2L alone on the device the difference stays (4.5·10⁻⁹), and the device's Rotation M2L on the same levels
  agrees with the host's to 5·10⁻¹⁶: it is the form's levels;
- the device's error against the direct sum is the host's within 0.12 %, and within 0.32 % of the same FMM's without
  the form.
On the planned cases at kD ≥ 100 (W1's distribution) the fraction is 0.08–0.14 %, within CH7.1b's reading.

## Deviations

- **The reading of one case, set after the data** (question 1). The plan stated CH7.1b's reading (device − host
  within 1 % of the host's error, the errors within 0.1 % of each other). It holds on every planned case and on the
  whole-level debug case, and the test asserts it there (`check_diagonal_device` with `strict`). It fails on one case
  the work added to cover mixed levels at real k (the cube at kD = 20, ε = 10⁻⁶ under Rotation and the rule, the form on
  levels at k a ≈ 2–4, degree 15: 6.5 %; error ratio 1.0012), for the reason above. That case is asserted by the
  crate's acceptance of the form ("as CH4.2"): per vector, φ and ∇φ, the device's error against the direct sum within
  `DIAGONAL_RATIO` (1.1) of the same FMM's without the form and of the host's (measured ≤ 1.0032 and ≤ 1.0012), and
  device − host within a quarter of the host's error (`LOW_FREQUENCY_FRACTION`; measured 0.065). Every diagonal case
  also asserts the form's acceptance. The bounds 1.1 and 0.25 were set after the data (the self-review asked for a
  bound on device − host that still discriminates).
- **The kD = 100 defaults' other checks**: `check_device` with M2L on the host (every other kind on the device beside
  the host's diagonal M2L: the coverage before CH7.4b), then the default placement and `check_each_kind` without the
  form, so they keep CH7.3d's and CH7.1b's reading on that case's other kinds; its form on the device is
  `check_diagonal_device`'s (strict).
- **The other pairs' host path** (a diagonal level's degree above the RCR kernels'): no case's degree reaches it on the
  M6's CPU runtime or the H100, so a doc-hidden test aid, `HelmholtzFmmBuilder::diagonal_rcr_on_host`, sends them there;
  the mixed cases run with it too (9,136 and 18 pairs on the host; `diagonal_host_pairs`), asserted to run.
- **A known cost, CH7.8's**: with a device the host operator still sizes its per-rank signature store at build (the
  levels' choice reads the source counts), which a device-run level never fills; per node before CH7.4b (one
  `NodeBuffer`), per rank now.
- **"W1 at kD = 100 and above"**: `tetraleaf-validate`'s harness has no device backend for the Helmholtz FMM, so the
  cases are the test's clusters (W1's distribution) at kD = 100 (3,000 points) and 200 (6,000), not the harness's W1.
- **No `Tolerance(0.1)` case**: at kD = 20 + 2i, ε = 10⁻³ the rule already takes all 34 classes (any tolerance from
  10⁻² to 10⁻⁸ did), so the whole-level case is the rule's; the mixed levels are the kD = 20 Rotation case's and the
  kD = 100 + 2i defaults'.

## Checks

| Command | Where | Result |
| --- | --- | --- |
| `cargo fmt --all -- --check` | M6 | passed |
| `cargo clippy -p tetraleaf-exec --all-targets` (none; `cpu,metal`); `cargo check -p tetraleaf-exec --features cuda`; docs `--features cpu` | M6 | passed |
| `helmholtz_device` `--features cpu --release`, 1 rank; the lib's unit tests | M6 | passed (48 s) |
| `cargo clippy -p tetraleaf-exec --all-targets --features cpu,cuda` | locust | passed (final tree) |
| `helmholtz_device` `cpu,cuda` release at 1, 2, 4 ranks | locust (Grace, H100) | passed (final tree) |
| `helmholtz_device` `--features cpu --release`, 1 rank (x86 AVX2) | dps31 | passed (132 s, the final tree) |
| `cargo clippy -- -D warnings`, `--examples`, `--workspace --all-targets`; `cargo doc --no-deps`; `cargo test`, `cargo test --workspace` at opt-level 1 | locust | passed (the tree before the self-review's fixes, which touch only `helmholtz/device.rs`, `fmm.rs`'s setter and docs, and the test; their Clippy and tests reran above) |
| MPI list (`run-mpi-tests.sh`, opt-level 1) at 2 and 4 ranks | locust | 36 of 36 passed (final tree) |
| Metal, D9 | — | not run: f64 only; no Laplace path changed |

## Pending runs

None.

## Open questions

1. The reading of the low-frequency case (Deviations): the form's acceptance (errors within 1.1 of the FMM's without
   the form and of the host's) and device − host within a quarter of the host's error, where CH7.1b's reading holds on
   every other case. Recommended: accept. Alternative: drop the case (the rule forced on levels the defaults' time rule
   leaves to other M2Ls at this size: level 3's k a ≈ 2.2 is below `DIAGONAL_AUTO_MIN_KA`, 2.8) and find a mixed real-k
   case at kD ≥ 100.
   Signed off 2026-12-15 (the user: "Accept (Recommended)").
