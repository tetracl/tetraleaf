# CH7.5d1 The device kernels of the Helmholtz exponential M2L

Started 2026-12-15 on `tbetcke/h-ch7-5d`. Roadmap: "CH7.5d Exponential M2L on the device, if D8 adopted it on the host.
On CH7.5a's merge and shift kernels, with the Helmholtz conversions (CH6.1c's pair chain) and the quadrature per level
(CH6.1e). *Done when:* as CH6.1 on the device", split here into CH7.5d1–d2. Proposal: §10 CH7.5d; §2 (constraints 1, 2,
4, 5, 6, 8); §5.3 (the exponential M2L), §6.5 ("Exponential M2L"); D8 (signed off 2026-11-08, amended to H2.G).

## The split

CH7.5d is the kernels (`tetraleaf-kernels`, with read-only accessors in `tetraleaf-tables`) and their wiring into
`HelmholtzDevice` (`tetraleaf-exec`: the lists from the V view and the merge geometry, the waves buffer in chunks of
parents under a device budget, the host-store regions, the FMM's tests). Each is a reviewable PR of its own, as CH7.4a–b
and CH7.1a–b were:

- **CH7.5d1** (this task): the kernels against the host's steps, its merge and shift and RCR.
- **CH7.5d2**: the wiring and the device FMM against the host's and against Rotation's (CH6.1's criterion).

## Goal

`tetraleaf-kernels` gains the Helmholtz exponential M2L's level call on the device, in f64: the outgoing waves of a
level's sources, merge, gather and the local step, on one level's tables of `tetraleaf_tables::helmholtz::plane_wave`,
restating each host step in its order of operations.

## Acceptance (proposal §10 CH7.5d, verbatim, and this sub-task's reading)

"as CH6.1 on the device", CH6.1's criterion being "errors within about 1.1× Rotation's, as T13's budget for Laplace". The
FMM's errors are CH7.5d2's. CH7.5d1 reads the criterion per step and per level call: the device restates the host's
steps on the host's tables, so its level call is the host's to rounding, and its error against RCR is the host's.

**Contracts, stated before the runs** (u = 2⁻⁵³). For a value h computed by the host as a chain of L terms, A denotes the
same chain over the terms' magnitudes (each product's |·| |·|, summed), computed in the test alongside h:

1. **Each step against the tables' function** (`rotate_multipole` + `outgoing_modes` + `waves_from_modes`;
   `shift_add`; `add` + `merge::shift`; `sums_from_waves` + `add_local_from_sums` + `add_local_from_frame`): every
   output value |d − h| ≤ 4 L u A, L the length of the value's chain through the steps (the product of the steps'
   lengths bounded by their sum: L = Σ of each step's terms on the value's path). The host rounds every product and sum
   apart and the device fuses (each within L u A of exact), so 2 L u A is the expected worst; 4 is the margin.
2. **The level call against the host's merge and shift** (the test restates `tetraleaf-exec`'s `parent_call` from the
   tables' public steps, the host's order and roundings, over the same lists): per target and vector, the relative ℓ2 of
   device − host ≤ 10⁻¹² (the CH7.1c and CH7.4b readings of "to rounding" for a level's locals).
3. **Against RCR** (`HelmholtzTables::m2l`, per pair, summed in row order; the trusted path of CH6.1): per target, the
   device's relative ℓ2 against RCR ≤ 1.01 × the host merge and shift's + 10⁻¹², so the device inherits the host's
   CH6.1 error and stays within 1.1× Rotation's where the host is.

Besides the contracts, bit for bit on every backend (on the AArch64 CPU runtime within `SPLIT_ULPS` where CH7.5f's fma
split applies, `fma_may_split`):
- every step against a host replica of the kernel's order with `mul_add` (the replica is the test's);
- two launches; the level call with its local items split over two launches against one; the GPU layouts' unit counts
  (32, 128, 256) against each other; vector v of m vectors (columns) against the one-vector launch.

## Read first

- `tetraleaf-tables/src/helmholtz/plane_wave/pair.rs` (`PlaneWaveLevel`: the steps above, `NodeBlock`, the factor and
  trig tables, `frames`), `merge.rs` (`MergeLevel`: source and child shifts, `shift`, `add`).
- `tetraleaf-exec/src/helmholtz/operator_plane_wave.rs` (`plane_wave_m2l`, `outgoing`, `parent_call`): the host level
  call that CH7.5d2 replaces on the device, and the test's restatement here.
- `tetraleaf-kernels/src/plane_wave.rs` (CH7.5a: the lists, merge and gather, the `Cube` layout's staging) and
  `tests/kernels/translate/plane_wave.rs` (`Lists::new`); `helmholtz_rcr.rs` and `helmholtz_diagonal.rs` (the Helmholtz
  modules' form: arrays from the tables' accessors, f64 only, `Cube` only with one unit on the CPU runtime).

## Changes

### `tetraleaf-tables` (read-only accessors; no table, build or application changes)

`PlaneWaveLevel`: `cos_table()`, `sin_table()`, `outgoing_factors()` (re, im), `incoming_factors()` (re, im),
`frame_blocks(frame)` (Oⁿ(Q) of frames 1, 2). `MergeLevel`: `source_shifts()` (the distinct source shifts, 2W reals
each, in index order) and `source_shift_index(direction, slot)`, `child_shifts()` (48 × 2W, direction-major). A test
restates `outgoing_modes`, `waves_from_modes`, `sums_from_waves` and `add_local_from_sums` from the accessors and
reproduces them bit for bit, and the shift accessors equal `source_shift` and `child_shift`.

### `tetraleaf-kernels`: `helmholtz_plane_wave` (new module)

- `HelmholtzPlaneWaveArrays` → `HelmholtzPlaneWaveTables::upload`: p, the nodes (`NodeBlock`'s start, len, orders,
  mode start, trig, factor), whether Yukawa, the trig and factor tables, the two frames' blocks, the shifts.
- `HelmholtzPlaneWavePlan::new(device, &PlaneWaveLists, tables, planes, sources_bound, locals_bound)`: CH7.5a's lists
  (the type reused unchanged), validated against these tables (blocks of 2W, the shift counts).
- `HelmholtzPlaneWaveScratch`: the waves (6 blocks of 2W per source), accumulators, incoming blocks; `bytes_of` for a
  budget.
- `outgoing`, `merge`, `gather`, `local` and `m2l` (the four in order), each one launch over its items; `Cube { units }`
  only (the CPU runtime one unit; CH7.5f's note: GPU layouts only), f64 only.
- The outgoing item (source, frame): the multipole rotated into the frame into shared memory (planes (p + 1)² values;
  per degree the slot's row of Oⁿ times the multipole, j ascending, one `fma` per term); then per node k the node's 8
  (Fₖ' + 1) modes into shared memory (each owner the even and odd n − m chains over n ascending, combined as the host
  does), and its 2Nₖ wave values (orders ascending, A cos then B sin). Shared memory 8 B × (2 (p + 1)² + 8 (p + 1)):
  19.5 kB at p = 32.
- The local item (target column): its local loaded per slot owner; per frame with an incoming block, the frame's local
  zeroed in shared memory; for the up block then the down block, per node k its 4 (Fₖ' + 1) sums into shared memory,
  then each slot owner adds its node-k terms (Yukawa: the real parts alone); then the frame's local rotated back and
  added; stored once.
- Merge and gather: CH7.5a's kernels restated in this module (their Laplace functions are private; copying keeps
  `tetraleaf-kernels`' Laplace kernels untouched): the same lists, the same `fma` chains on blocks of 2W.
- `helmholtz_plane_wave_max_degree(info)`: the degree whose staging fits the cube's shared memory; refused above it.

## Tests that prove it

`tetraleaf-kernels/tests/kernels/translate/helmholtz_plane_wave.rs`, on the CPU runtime (CI, the M6; locust's Grace) and
CUDA (locust's H100, ignored), f64:
- **Cases**: real k (kD with k̂ on levels whose κ lies in the tables: k̂ = 0.4, 1.2), complex k (1.2 + 0.3i), Yukawa
  (k̂ = 0.8i); p = 3, 8, 15 (iprec 2) and p = 28 (iprec 3, the raised degree); one and two multipole planes (Yukawa one).
- **Steps** (contract 1, bit for bit the `mul_add` replica): outgoing for every frame, merge, gather and local over a
  full level's lists.
- **Level call** (contracts 2 and 3): a full level (a parent's 8 children with the 216 slots of its colleagues' children)
  and an adaptive level (random present boxes, CH7.5a's `Lists::new` restated), the targets' locals against the host's
  merge and shift and against RCR.
- **Identities**: two launches; the local items in two launches; units 32, 128, 256 (and the CPU runtime's one); three
  vectors as columns against each vector alone.
- **Refusals**: f32, a degree above the shared memory's, a plan against other tables.

## Checks

`/verify` for `tetraleaf-tables` and `tetraleaf-kernels` (Clippy with `cpu,metal`, `cuda` check, tests with `cpu` in
release, docs); `tetraleaf-tables`' tests. On locust: `cargo test -p tetraleaf-kernels --release --features cpu,cuda --
--include-ignored` and Clippy `cpu,cuda`; the compile times from `CUBECL_DEBUG_LOG`. dps31 (x86, correctness) for the bit
identities where the AArch64 split does not apply.

## Machine runs

locust: the CUDA tests (correctness only; no timing in this sub-task, CH7.6 is H7's campaign). dps31 if locust is busy.

## Constraints and risks

- Constraint 1: Laplace's kernels (`plane_wave.rs`) and every Laplace path untouched; `PlaneWaveLists` reused as a type.
  No D9.
- Constraint 4: real scalars on the device (split planes). Constraint 8: f64 only (D3 on the device, CH7.7 the f32).
- Risk: the shared-memory staging at p = 28–32 on the CPU runtime's 32 kB (CI): 19.5 kB at p = 32 fits; a refusal names
  the degree. The raised levels' p_w = max(p_l, 32) is CH7.5d2's case.
- Risk: the tests' compile time (variants per p): the degree is a run-time scalar within comptime capacities (as
  `helmholtz_rcr`), one variant per kernel.

## Pending runs

## Open questions
