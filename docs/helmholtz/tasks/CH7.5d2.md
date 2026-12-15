# CH7.5d2 The exponential M2L on the device

Started 2026-12-15 on `tbetcke/h-ch7-5d2`. Roadmap: "CH7.5d2 The exponential M2L on the device. `HelmholtzDevice` runs the
M2L of the levels whose host M2L is the waves on CH7.5d1's kernels by default (the lists from the local window's V view
and the merge geometry, the waves buffer in chunks of whole parents under a device budget, the host-store regions per call
as CH7.4b's). *Done when:* as CH6.1 on the device: the device FMM's errors within `PLANE_WAVE_RATIO` (1.1) of the device's
Rotation's, the locals within the host waves' error of the host's (CH7.4b's reading), P ranks bit for bit the one-rank
device FMM, at ε = 10⁻³ to 10⁻⁸ (the raised degrees) on real and complex k and Yukawa." Proposal: §10 CH7.5d ("as CH6.1
on the device"), CH6.1 ("errors within about 1.1× Rotation's"); §2 (constraints 1, 2, 4, 8, 9); §5.3; §6.5 "Exponential
M2L"; D8.

## Goal

The M2L of every level whose host M2L is the exponential M2L runs on CH7.5d1's kernels when the Helmholtz FMM has a device
backend, each target's local the host's merge and shift to rounding.

## Acceptance (proposal §10 CH7.5d, verbatim, and this sub-task's reading)

"as CH6.1 on the device", CH6.1's being "errors within about 1.1× Rotation's, as T13's budget for Laplace". Read, as the
roadmap's *Done when* states, before the runs:

1. **Against Rotation**: per vector, φ and ∇φ over every target against the direct sum, the device FMM's errors (every kind
   on the device, the waves named) within `PLANE_WAVE_RATIO` (1.1) of the device FMM's under `HelmholtzM2l::Rotation`
   (the same settings otherwise).
2. **Against the host**: CH7.4b's reading (`check_close`): device − host (φ, ∇φ, every target, relative L2) within a
   hundredth of the host's error against the direct sum, and the two errors within 0.1 % of each other.
3. **The locals**: with M2L alone on the device (every other kind on the host, so the multipoles are the host's bits), the
   locals of every level with waves within 10⁻¹² relative L2 of the host FMM's (CH7.1c's reading; CH7.5d1 measured
   1.5·10⁻¹⁴ per column).
4. **Determinism**: two evaluations bit for bit; P ranks bit for bit the one-rank device FMM; the device's output at the
   waves budget's floor (`plane_wave_budget(0)`, one parent per chunk) bit for bit the default budget's.
5. **The range**: ε = 10⁻³ (the cube at kD = 20 + 2i, complex k; the clusters at kD = 20, p = 8, real k with one plane),
   10⁻⁶ (the cube at kD = 20; release), 10⁻⁷ and 10⁻⁸ (`resolving_scenarios`: the raised degrees 28 and 32, the clusters'
   deep levels at κ_l ≤ 0.08 and complex k), Yukawa (κD = 1 at 10⁻³; the clusters at κD = 30, 10⁻⁷, raised), one and three
   vectors.
6. **Placement**: some level has waves, the waves' level calls launch on the device on some rank, none with M2L on the
   host (`HelmholtzDeviceCounters::plane_wave_launches`).

## Read first

- `tetraleaf-exec/src/helmholtz/device.rs` (CH7.4b's `DiagonalCall`, CH7.1c's `MatrixCall` and `matrix_on_device`, the
  M2L dispatch), `helmholtz/operator_plane_wave.rs` (`plane_wave_m2l`, `PlaneBuffer::chunk`, `sources_by_slot`,
  `parent_call`: the host's order), `helmholtz/operator.rs` (`diagonal_device_level`, the M2L dispatch).
- `tetraleaf-kernels/src/helmholtz_plane_wave.rs` (CH7.5d1) and its test's `Lists::new`.
- `tests/helmholtz_device.rs` (`check_diagonal_launch`, `check_matrix_locals`, `check_device`),
  `tests/helmholtz_common/m2l.rs` (`check_plane_wave`, `check_resolving_degree`).

## Changes

`tetraleaf-exec` only:
- `HelmholtzOperator::plane_wave_device_level(level)` (crate-private, `gpu`): the level's `MergeLevel` where the host's
  dispatch reaches the waves (not pruned, no override leaving it out), and `plane_wave_geometry()`.
- `helmholtz/device/plane_wave.rs` (private): the lists of a level from the window's V view, by chunks of whole parents.
  Per chunk, per vector v in turn (the kernels' columns: source box b's multipole column b m + v, from box 0 of the level;
  target t's local column (t − window start) m + v), CH7.5d1's lists in the host's order: the window's boxes in index
  order grouped by parent (equal coordinates / 2), each child by its coordinates' parity (`child_bits`), its V row's
  sources into the parent's slots (`slot_of` of the child and the offset), per direction the geometry's accumulators whose
  mask meets the computed children over their slots ascending, per computed child its accumulators in mask order.
  A chunk takes whole parents while its blocks of 2W values (six per distinct source, and per parent its accumulators
  and incoming blocks), times m, fit the operator's waves bound (`plane_wave_buffer`, the builder's `plane_wave_budget`
  over the ranks per node), at least one parent (amended at the self-review: the first build counted the sources'
  waves alone).
- `HelmholtzDevice`: a `PlaneWaveCall` per level (its tables, one plan per chunk, a scratch covering the chunks, the
  layout) built at attach where M2L is on the device, the level has waves and V pairs, and its degree is within
  `helmholtz_plane_wave_max_degree`; per level call the level's multipoles and the window's locals up, `m2l` per chunk,
  the locals down; `HelmholtzDeviceCounters::plane_wave_launches`. A level the device does not take reaches the host
  operator, as before.
- Docs: the module's "The exponential M2L on the device", `tetraleaf-exec/CLAUDE.md`.

No convention, table, dependency or `tetraleaf-plan` change; no Laplace path (the Helmholtz device operator, a crate-private
predicate of the Helmholtz operator, the test).

## Tests that prove it

`tests/helmholtz_device.rs` (CPU runtime at 1, 2 and 4 ranks; CUDA on locust at 1, 2, 4):
- `check_plane_wave_launch` (item 6) on every case below.
- `check_plane_wave_locals` (item 3), one and three vectors.
- `check_plane_wave_device` (items 1, 2, 4): the device FMM against the host FMM of the same settings (`check_close`),
  against the device FMM under Rotation (`PLANE_WAVE_RATIO`), two evaluations, `reference_output`, the budget's floor bit
  for bit, and on P ranks the one-rank device FMM.
- Cases (item 5), each under `HelmholtzM2l::PlaneWave` named on the plan without the empty-box rule (as the host's
  `check_plane_wave`): `scenarios()[0]` (one and three vectors), `scenarios()[2]`, `yukawa_scenarios()[0]`,
  `yukawa_scenarios()[1]` (complex charges, two real columns per vector; one and three vectors; added at the
  self-review), `resolving_scenarios()` (four), Yukawa at κD = 30, 10⁻⁷ (the clusters, raised; release),
  `scenarios()[4]` (release).
  The default placement's existing cases (`check_device` under `default_builder`, D8's `Auto`) now run their waves levels
  on the device where `Auto` takes them, under CH7.3d's reading, unchanged.

## Checks

`/verify` for `tetraleaf-exec`: fmt, Clippy (default, `cpu,metal`), the `cuda` check, docs with `cpu`;
`helmholtz_device` with `cpu` at 1 rank on the M6; on locust (`tools/gh200/`): `helmholtz_device` with `cpu,cuda` at 1, 2
and 4 ranks, Clippy `cpu,cuda`, `cargo test` and `--workspace` at opt-level 1, the MPI list at 2 and 4 ranks; dps31
(x86, RTX A4000) `helmholtz_device` with `cpu,cuda` at 1 rank (CH7.4b's lesson: x86 before CI).

## Machine runs

locust and dps31, correctness only (no timing: CH7.6 is H7's campaign).

## Constraints and risks

- Constraint 1: Laplace not touched. Constraint 2: each target's local depends on its parent's sources in the host's order
  alone, not on the chunk, so P ranks and every budget give the same bits. Constraint 8: f64 only (D3). Constraint 9: the
  device's placement of a level reads the device (its shared memory), the same on every rank of one backend (a device on
  some ranks only is refused).
- The default changes: the waves' levels run on the device by default with a device backend. No calibration was measured
  on the device path (CH7.6 measures it), so none re-opens.
- Risk: the waves buffer at the default budget on a GPU shared by several ranks (8 GiB per node over the ranks per node):
  the same bound as the host's; a device out of memory is a `FmmError::Device` at attach.

## Results

`tests/helmholtz_device.rs`, CPU runtime (the M6, Grace, x86) and CUDA (the H100, the RTX A4000), every kind on the
device. Per case: the levels with waves (level, degree), the locals with M2L alone on the device against the host's
(relative L2, item 3), the device's errors over the device's Rotation's (item 1, worst of φ and ∇φ over the vectors).

| Case | Levels (degree) | Locals vs host | Device / device-Rotation |
| --- | --- | ---: | ---: |
| cube, kD = 20 + 2i, ε = 10⁻³, complex charges (1 and 3 vectors) | 2 (9) | 4.3e-16 | 1.0000 |
| clusters, kD = 20, p = 8, real charges (one plane) | 2–5 (8) | 4.4e-16 | 1.0000 |
| Yukawa, cube, κD = 1, ε = 10⁻³, real charges | 2 (7) | 2.3e-16 | 1.0000 |
| Yukawa, clusters, κD = 30, ε = 10⁻⁶, complex charges (two columns per vector; 1 and 3 vectors) | 2–5 (15) | 5.2e-16 | 0.9731 |
| clusters, kD = 1, ε = 10⁻⁷ (raised) | 2–4 (28) | 3.1e-15 | 0.9849 |
| cube, kD = 20 + 2i, ε = 10⁻⁷ (raised) | 2 (28) | 4.5e-16 | 0.9871 |
| clusters, kD = 1, ε = 10⁻⁸ (raised) | 2–4 (32) | 4.9e-15 | 0.0045 |
| cube, kD = 20 + 2i, ε = 10⁻⁸ (raised) | 2 (32) | 3.4e-15 | 0.0109 |
| cube, kD = 20, ε = 10⁻⁶ (release) | 2–3 (15) | 5.0e-16 | 0.9868 |
| Yukawa, clusters, κD = 30, ε = 10⁻⁷ (raised; release) | 2–4 (28) | 1.4e-15 | 1.0015 |

At 10⁻⁸ the waves' error is far below Rotation's (0.0045, 0.0109): the raised degree 32 resolves more than Rotation's
degree there, as on the host (CH6.1g). Items 2 and 4 (`check_device`'s reading against the host FMM, two evaluations,
`reference_output`, the one-rank device FMM on P ranks) and the budget's floor bit for bit pass on every case; the floor
launches more than the default on some rank (one parent per chunk). The existing checks under `default_builder` (D8's
`Auto`) run their waves levels on the device where `Auto` takes them, under CH7.3d's reading, unchanged.

The waves' working memory: the review (step 7) found the first build held only the sources' waves to the bound, not the
chunk's accumulators and incoming blocks (several times the waves in a dense region). The chunks now count every block
of 2W values (six per source, and per parent its accumulators and six incoming blocks per computed child, an upper
count), so a chunk's buffers stay within the host's waves bound.

## Pending runs

None.

## Open questions

None.
