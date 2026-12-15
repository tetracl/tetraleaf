# CH7.4a The device kernels of the diagonal form

Started 2026-12-15 on `tbetcke/h-ch7-4`. Roadmap: "CH7.4 Diagonal M2L and the transforms on the device. cubek-fft where
D10 adopted it, else the transform as a GEMM. *Done when:* as CH4.2 on the device; device locals against the host's within
error", split here into CH7.4a–b. Proposal: §10 CH7.4; §2 (constraints 1, 2, 4, 5, 6, 8); §5.4 (the diagonal level call),
§6.5 ("Diagonal M2L", "Transforms"), §6.7; D10 (signed off 2026-12-12: the transform as a GEMM).

## The split

CH7.4 is the kernels (three transforms, a pair kernel and a batched GEMM in `tetraleaf-kernels`, with read-only accessors
in `tetraleaf-tables`) and their wiring into `HelmholtzDevice` (`tetraleaf-exec`: batching under a device budget, the
level's RCR pairs after F → R, the source signatures per node, the FMM's tests). Each is a reviewable PR of its own, as
CH7.1a–b and CH7.3a–d were, so:

- **CH7.4a** (this task): the kernels against the host's conversions, transfer functions and pair.
- **CH7.4b**: the wiring, the device FMM against the host's, the compile times. Its plan decides the source signatures
  per node (`NodeTables::PerNode`: every level call of a diagonal level is a collective over the node).

## Goal

`tetraleaf-kernels` gains the diagonal form's level-call steps on the device, in f64: S → F of a batch of expansions into
signatures, the pair step over a level's targets, and F → R of accumulators into locals, each restating
`tetraleaf_tables::helmholtz::diagonal`'s computation in its order of operations on the tables' own values.

## Acceptance (proposal §10 CH7.4, verbatim, and this sub-task's reading)

"as CH4.2 on the device; device locals against the host's within error (the grids may differ, Section 6.5)". The device
here uses the host's grid (D10: the transform as a GEMM, on `Conversions`' tables), so the device and the host agree to
rounding on the signatures as well as the locals. CH7.4a reads the criterion per step and per chain; the FMM is CH7.4b's.

**Contracts, stated before the runs** (u = 2⁻⁵³):

1. **S → F and F → R**: per box (signature, or local of one vector), max_i |d_i − h_i| ≤ 256 u · max_i |h_i|, h the host's
   `Conversions::s2f` (`f2r` from a zero local), the conversions' own contract against the reference (CH4.1a,
   `tests/helmholtz/diagonal.rs`); and the same bound against ref's `diagonal::{s2f, f2r}` (the host's test, on the device).
   The ratio max |d − h| / (u max |h|) is reported per case and backend.
2. **The pair**: per accumulator sample, |d − h| ≤ 4 (n + 1) u A, n the target's diagonal entries, h `DiagonalM2l::pair`
   applied entry by entry in row order onto the same initial accumulator, A = |g₀| + Σ_e |w_e| |f_e| (complex moduli).
   The device re-associates the complex product (re: w_r f_r then −w_i f_i, each an `fma`; im: w_r f_i then w_i f_r), as
   CH7.1a's complex coaxial step.
3. **The chain** ("as CH4.2 on the device"): for one target with every V offset of a level (each class at least once), S
   → F of each source, the pairs, F → R: the device local within 256 u (relative ℓ2) of the host chain's
   (`Conversions::s2f`, `DiagonalM2l::pair`, `Conversions::f2r`); and the device local's relative ℓ2 against RCR
   (`HelmholtzTables::m2l` of the same multipoles) within 1.01 times the host chain's plus 256 u, so the device inherits
   CH4.2's 2E (`diagonal_transfer.rs`).

Besides the contracts, bit for bit on every backend (on the AArch64 CPU runtime within `SPLIT_ULPS` where the fma split
of CH7.5f applies, as CH7.1a): two launches; a batch's columns against the same columns launched apart (S → F, F → R);
the pair over a row range against the whole view; vector v of m vectors against the one-vector launch; the GEMM against
a host `mul_add` loop with k ascending, and its layouts against each other.

## Read first

- `tetraleaf-tables/src/helmholtz/diagonal/mod.rs` (`Conversions`: `s2f_block`, `s2f_gather`, `s2f_legendre`,
  `f2r_block`, `f2r_legendre`, `f2r_scatter`, `combine`, `gemm_acc`, `times_i_pow`), `diagonal/transfer.rs`
  (`DiagonalM2l::pair`, `OffsetMap`), `diagonal/level.rs` (`Signatures`).
- `tetraleaf-exec/src/helmholtz/operator_diagonal.rs` (`s2f_blocks`, `targets_pass`, `diagonal_m2l`): the level call
  CH7.4b restates.
- `tetraleaf-kernels/src/helmholtz_rcr.rs` (the module form, refusals, the CPU runtime's one unit),
  `spikes/fft-device/src/kernels.rs` (`gemm_tiled_kernel`, CH0.5's 11 TFLOP/s at p = 249).

## Changes

### `tetraleaf-tables` (read-only accessors; no table, build or application changes)

`Conversions::legendre_offsets()` (per order μ the offsets of [S → F even, S → F odd, F → R even, F → R odd]),
`phi_offsets()` (per residue the forward and transposed tables), `bases()`, `azimuth_map()` (per azimuth J: base j,
reflected, quarter q). A test restates S → F and F → R from these accessors in plain loops and reproduces `s2f` and `f2r`
bit for bit (`tests/helmholtz/diagonal.rs`), so the accessors are the transforms' own.

### `tetraleaf-kernels`: `helmholtz_diagonal` (new module)

- `DiagonalConversionArrays` → `DiagonalConversions::upload`: the Legendre and φ tables as built, the offsets, and per
  base azimuth the azimuths that fold onto it (ascending J).
- `DiagonalTransferArrays` → `DiagonalTransfers::upload`: the stored classes' samples (interleaved re, im) and per V
  offset (316) its class's start (or none), ring flip, start azimuth and direction.
- `DiagonalScratch::new(device, p, columns)`: the gathered expansions X, the ring sums Y and the φ step's Z for a batch of
  `columns` (slot, vector) columns; `DiagonalScratch::bytes(p, columns)` for a caller's budget.
- `diagonal_s2f(device, layout, conversions, inputs, scratch, signatures)`: gather (a box's m expansions of 1 or 2
  planes, widened, times (−i)ⁿ, by a list of (box, vector) columns), the Legendre GEMMs per (μ, parity) batched in one
  launch, E ± O in place, then per residue the φ GEMM and the azimuths' combination (the first residue writes, the others
  add, as the host). Signatures at a column stride ≥ (2p + 1) N_φ complex values.
- `diagonal_f2r(device, layout, conversions, inputs, scratch, locals)`: per residue the fold onto the base azimuths and
  the transposed φ GEMM, E and O of the rings in place, the transposed Legendre GEMMs, and the scatter adding iⁿ times
  the sums into the columns' locals (+=; the columns' (box, vector) distinct, checked).
- `diagonal_pairs(device, layout, transfers, inputs, accumulators)`: per (accumulator column, sample) one unit adding the
  row's diagonal entries (source signature column, offset) in row order; a grouped CSR view of the rows' entries.
- The GEMM (`diagonal_gemm`, crate-private, its own unit test): C = (β C) + A B per batch entry (m, n, k, offsets and
  leading dimensions from a descriptor buffer), A and B row-major, tiles of BM × BN with BK of k in shared memory, each
  element one accumulator, `fma` with k ascending: a host `mul_add` loop's bits. `DiagonalLayout::Cube { units }`: 16 ×
  16 units, 4 × 4 outputs each on GPUs (CH0.5's tile); one unit (a 4 × 4 tile) on the CPU runtime (CH7.3d's rule).
- f64 only (f32 refused, CH7.7), every buffer's owner checked, the lengths and indices validated on the host before an
  unchecked launch, nothing launched for an empty batch, no allocation per launch, no atomics.
- No comptime degree: the degree, N_φ and the batch are run-time scalars, so each kernel compiles once per backend and
  layout, not per degree (the compile times CH7.2c's Also asks for, stated in CH7.4b's record per backend).
- Module docs: the steps, storage, the contracts, layout, order and determinism. `tetraleaf-kernels/CLAUDE.md`: the
  module's line, its checks and test budget.

No `tetraleaf-exec` change (CH7.4b). No convention, dependency, pin, CI or `tetraleaf-plan` change.

## Tests that prove it

`tetraleaf-kernels/tests/kernels/translate/helmholtz_diagonal.rs`, on every backend compiled in (the CPU runtime in CI;
CUDA on locust), f64, against tables built in the test with `tetraleaf-tables` (a dev-dependency already):

- **S → F, F → R** (contract 1): p = 3, 8, 16, 33, 66 (CPU runtime and CUDA), 131 and 245 (CUDA, ignored on the CPU
  runtime); power scale s = 1 and s < 1 (k a < 1, the tables' sⁿ); one and two input planes; m = 1 and 3 vectors; a batch
  of 1, 5 (not a multiple of the host's `BLOCK_BOXES`) and 17 columns; against `Conversions` and ref's `diagonal`.
- **The pair** (contract 2): every V offset of an 8 × 8 × 8 level's interior target (each of the 34 classes stored,
  every symmetry: flips, reversed azimuths, each start), real k̂ and complex k̂ (k̂ = 20 + 2i in level units), p = 8 and
  33 (CUDA also 131); a row range split; m = 1 and 3.
- **The chain** (contract 3): one target, its 189 sources at every V offset, p from the calibrated degree at k a = 6
  and 20 (ε = 10⁻⁶ and 10⁻¹⁰), real and complex k, against the host chain and against RCR.
- **The worst case of the record**: the conversions at p = 245 (the largest degree of CH4.2a's tests, k a = 108), and the
  chain under complex k at the rule's strongest damping that still takes the form (the class with the largest E ≤ θε at
  Im k a = 1, CH5.1c2's range).
- **Identities** (bit for bit; `SPLIT_ULPS` on the AArch64 CPU runtime): two launches; columns apart against one batch;
  row ranges; vectors; the GEMM against its host `mul_add` loop over (m, n, k) ∈ {1, 3, 4, 5, 63, 65, 130} with offsets and
  leading dimensions larger than the shape, β = 0 and 1, every layout.
- **Refusals and panics**: f32; a column or box past its buffer; a degree other than the tables'; a batch larger than the
  scratch; an offset whose class is not stored; repeated F → R columns; mismatched lengths.
- **Compile time**: the first launch of each kernel printed (`CUBECL_DEBUG_LOG` with `compile_times.awk`) on locust's
  Grace and H100: a compile time, not a timing.

## Checks

`/verify` for the locust lane: on the M6 `cargo fmt --all`; Clippy of `tetraleaf-tables` and of `tetraleaf-kernels`
without features, with `cpu` and with `cpu,metal`; `cargo check -p tetraleaf-kernels --features cuda`; the tables' tests;
the kernels' tests with `cpu` in release; docs with `-D warnings`. On locust (`tools/gh200/sync.sh`, `remote.sh`), or
dps31 for correctness if locust is busy: the kernels' tests with `cpu,cuda` in release and the ignored ones, Clippy
`cpu,cuda`, the workspace's Clippy, `cargo test --workspace` at CI's opt-level 1 and the doctests.

## Machine runs

locust: the new tests with `cpu,cuda` (correctness), and once with `CUBECL_DEBUG_LOG` for the compile times. No timing
(CH7.6).

## Constraints and risks

- Constraint 1: no Laplace path changes (new module in `tetraleaf-kernels`, read-only accessors in the Helmholtz part of
  `tetraleaf-tables`; the tables' bits unchanged, checked by the accessor test and the existing diagonal tests).
- Constraint 4: real arithmetic only (complex values as interleaved or split real planes).
- Constraint 5: the tables stay the host's f64 tables (no table derived on the device).
- Constraint 2 (for CH7.4b): each column's signature, accumulator and local depend on that column alone (one owner per
  output value, chains in fixed orders), so batches and launches do not change a bit.
- Constraint 8: f64 on CUDA and the CPU runtime; f32 refused.
- Risk: the scratch at large p (Y and Z about 8 (p + 1)² values per column each; 9 MB per column at p = 250 in f64): the
  caller batches under a budget (CH7.4b), `DiagonalScratch::bytes` names it.
- Risk: the CPU runtime with one unit per cube and many cubes runs the large-degree tests slowly; p ≥ 131 runs on CUDA
  only (ignored there), as CH7.1a kept its large capacities.

## Results

Tests `tetraleaf-kernels/tests/kernels/translate/helmholtz_diagonal.rs` (seven on the CPU runtime, nine on CUDA), the
module's unit tests (the GEMM against a host `mul_add` loop at sides 1, 2 and 4 over (m, n, k) from 1 to 65 with larger
offsets and leading dimensions, two entries per launch, C's other values untouched; the descriptors' bounds), and
`tetraleaf-tables/tests/helmholtz/diagonal.rs`' `the_layout_accessors_restate_the_transforms` (the accessors restate
`s2f` and `f2r` bit for bit at p = 0, 1, 3, 8, 17, 33). Backends: the M6's CPU runtime, Grace's CPU runtime and the H100
(locust, 2026-12-15; another user's vLLM held 63 GB of the GPU, correctness only). The final tree's runs: the M6 and
locust (Grace and the H100, one test at a time).

| Measure | Contract | M6 CPU runtime | Grace CPU runtime | H100 |
| --- | --- | --- | --- | --- |
| S → F against `Conversions` (p 0–66), u of a column's largest value | 256 | ≤ 4.1 | ≤ 2.7 | ≤ 5.1 |
| F → R against `Conversions` (p 0–66) | 256 | ≤ 4.7 | ≤ 1.9 | ≤ 5.3 |
| S → F, F → R at p = 131 and 245 | 256 | — | — | 3.8, 4.6; 5.0, 6.3 |
| The pair, (n + 1) u A (p 1, 8, 33; CUDA 131) | 4 | ≤ 1.47 | ≤ 1.47 | ≤ 1.47 (131: 1.03) |
| The chain per offset, device − host over E (relative ℓ2) | 0.1 (read at CH7.4a) | ≤ 0.032 | ≤ 0.021 | ≤ 0.033 |
| The chain per offset against RCR, over 2E | 1 (CH4.2's) | ≤ 0.480 (host 0.480) | ≤ 0.480 (host 0.480) | ≤ 0.480 (host 0.480) |
| The chain per offset, device error over the host's | 1.1 | 0.98–1.03 | 0.98–1.01 | 0.96–1.03 |
| The whole row in one accumulator, device − host over Σ E ‖RCR‖ | 0.1 | ≤ 0.026 | ≤ 0.026 | ≤ 0.027 |
| The whole row, device error over the host's | 1.1 | ≤ 1.069 | ≤ 1.068 | ≤ 1.061 |

The same against ref's `diagonal::{s2f, f2r}` within 256 u everywhere. On Grace's CPU runtime LLVM splits the fma
(CH7.5f), so the device rounds the products apart as the tables do and often equals them bit for bit. Every call is its
host `mul_add` replica bit for bit on the M6's CPU runtime and the H100 (within 5.5 u_T of it on Grace, `SPLIT_ULPS`
64). The batch against its columns launched apart, two launches, rows split, vector v of three, F → R into initial
locals and GEMM cubes of 1, 2 and 4 units a side (on the H100 also 8 and 16): bit for bit (under the split on Grace). A
box below `first_box`: a zero signature and no write, the other column as launched alone. The chain cases (the degree by
proposal §3.5's formula): k a = 20 at ε 10⁻³ (p 33, all 34 classes, 316 offsets), k a = 6 at 10⁻⁶ (p 25, 9 classes, 92
offsets), k a = 20 at 10⁻¹⁰ (p 51, 15 classes, 164 offsets) and 10⁻⁶ (p 41, 29 classes, 286 offsets), and k a = 20 with
Im(k) a = 1 at 10⁻⁶ (p 41, 27 classes, 262 offsets); per offset one pair, then the whole row (every diagonal offset a
source with its own multipole) in one accumulator and one F → R.

**Compile time** (`CUBECL_DEBUG_LOG`, `compile_times.awk`, locust, the final tree): 28 variants over Grace's CPU runtime
and the H100 together (the GEMM at sides 1, 2, 4, 8 and 16; the six elementwise kernels at their grids), first launches
0.63 s in all, the slowest 0.062 s (the GEMM, f64). No variant depends on the degree. Test times: 5.1 s on the M6's CPU
runtime (seven tests) and 3.1 s for the unit tests; 71 s on locust (sixteen, both backends, one at a time, release).

## Deviations

- **Contract 3 read after the data** (a deviation in the record, the rule of `/next-task` step 3). The plan asked the
  chain's device local within 256 u of the host chain's and its error against RCR within 1.01 times the host's plus
  256 u. The first run measured 1500 u to 3.9·10⁶ u (k a = 6: 4·10⁻¹⁰ relative at E = 2.9·10⁻⁸) and 0.96–1.04 times the
  host's error. Both are the diagonal form's own rounding, which the transfer function amplifies (the bound E's
  rounding term C_T u carries it): two chains that round apart differ by that much. The test now asserts, per offset,
  the device local within 0.1 E of its class from the host chain's (measured ≤ 0.033), within 2E of RCR (CH4.2's
  acceptance; measured ≤ 0.480, the host's own worst) and its error within 1.1 times the host's (measured ≤ 1.03); and
  for a whole row in one accumulator the same against Σ E ‖RCR's local‖ (≤ 0.027; ≤ 1.069). The PR asks for this
  reading (question 1). The 0.1 E and 1.1 were set after the first data too (the self-review asked for bounds that still
  discriminate); they leave 3× and 1.03× of margin.
- The chain's degree is proposal §3.5's formula (the tables' tests' `formula_degree`), not the calibrated rule: the rule
  lives in `tetraleaf-exec`, which the kernels' tests do not depend on.
- The GEMM writes C = A B (no β): every product of the transforms starts from zero, as the tables' `gemm_acc` calls do
  after their fills, so the plan's β = 1 has no caller. The layout is `DiagonalLayout::Cube { side }` (units per side),
  not `{ units }`.
- The pairs view is bound to the offsets it uses: a launch with transfers that lack one of them panics (found by the
  self-review, with a box below `first_box`, which read and wrote out of bounds in release builds before the fix; both
  now tested).

## Pending runs

None.

## Checks

| Command | Where | Result |
| --- | --- | --- |
| `cargo fmt --all -- --check` | M6 | passed |
| `cargo clippy -p tetraleaf-kernels --all-targets` without features, `--features cpu,metal` | M6 | passed |
| `cargo clippy -p tetraleaf-tables --all-targets -- -D warnings` | M6 | passed |
| `cargo check -p tetraleaf-kernels --features cuda` | M6 | passed |
| `cargo doc -p tetraleaf-kernels -p tetraleaf-tables --no-deps` (`-D warnings`) | M6 | passed |
| `cargo test -p tetraleaf-tables`; `cargo test -p tetraleaf-kernels`; `--features cpu --release` | M6 | passed (the last 126 + 7 tests, 84 s) |
| `cargo clippy -- -D warnings`, `--examples`, `--workspace --all-targets`; `cargo doc --no-deps` | locust | passed |
| `cargo clippy -p tetraleaf-kernels --all-targets --features cpu,cuda -- -D warnings` | locust | passed (both trees) |
| `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored` | locust | 248 passed, 861 s (the first tree) |
| the new tests and unit tests, `cpu,cuda`, `--include-ignored`, one at a time | locust | 16 + 2 passed (the final tree) |
| `cargo test`, `cargo test --workspace` at opt-level 1 (`target/opt1`), doctests included | locust | passed (the first tree; the fixes touch only `tetraleaf-kernels`' new module and tests) |
| Metal (`--features metal -- --ignored`) | — | not run: the module is f64 only and has no Metal test |
| MPI script, D9 | — | not run: no `tetraleaf-exec`, `-plan`, `-octree` or Laplace path changed |

## Open questions

1. The chain's reading (Deviations): per offset the device local within 0.1 E of the host chain's, within 2E of RCR and
   within 1.1 times the host's error, and the same for a whole row against Σ E ‖RCR‖. Recommended: accept.
   Signed off 2026-12-15 (the user: "Accept (Recommended)").
