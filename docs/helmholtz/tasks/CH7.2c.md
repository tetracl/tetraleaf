# CH7.2c Helmholtz P2P on the device

Started 2026-12-14 on `tbetcke/h-ch7-2c`. Roadmap: "CH7.2c Helmholtz P2P on the device. P2P on the device by
default in CH7.2a's operator, dipole sources included (the host P2P by `host_fallback`); the near views, leaf
coordinates and k̂ per level uploaded at build." Proposal: §10 CH7.2; §2 (constraints 1, 2, 4, 8), §5.7, §6.5; the
plan to H9.G, decisions 7 and 11 (roadmap). CH7.2 is done with this task (CH7.2a, CH7.2b1, CH7.2b2 ticked).

## Goal

The Helmholtz device operator of CH7.2a runs P2P with CH7.2b's kernels (`tetraleaf_kernels::helmholtz_p2p`) by
default, charges and dipoles, on real k, complex k and Yukawa, with the host P2P selectable by `host_fallback`.

## Acceptance (roadmap *Done when*; proposal §10 CH7.2: "an accuracy contract as the host's; cost per pair against
the host and Laplace's device P2P")

"the device FMM against the host FMM of the same settings within relative L2 10⁻¹² (φ and ∇φ) and its errors against
the direct sum within 0.1 % of the host's (docs/phase4/README.md's measures), on real k, complex k and Yukawa, charges
and dipoles, at 1 and 2 ranks, on the CPU runtime (CI) and CUDA; the kernels' compile time on the first device run
stated per backend." The cost per pair is CH7.6's (decision 11 of the plan to H9.G; CH7.2a's plan).

**The reading, stated before the runs.**
- *Against the host*: relative L2 over every target of every rank (`helmholtz_common::difference`, every output
  value of φ, then of ∇φ, each against the host FMM's of the same builder) ≤ 10⁻¹², per case, per backend, per rank
  count.
- *Against the direct sum*: the relative L2 error over every target, per vector, against
  `tetraleaf_ref::helmholtz::p2p::direct_sum` (with `direct_sum_dipoles` for moments) in f64 over every rank's
  sources (`helmholtz_common::errors`, `dipoles::dipole_errors`: every point, not samples); "within 0.1 % of the
  host's" read as |e_device / e_host − 1| ≤ 10⁻³ for φ and for ∇φ (where gradients are on), per case and vector.
  docs/phase4/README.md's measure is a root mean square over eight vectors at 1,000 sampled targets; ours is every
  target per vector (stricter: no sampling), named in the report.
- *On P ranks*: in addition, the device FMM at P ranks bit for bit the one-rank device FMM of the same settings over
  the union (`check_one_rank`, the crate's rule; the kernel is deterministic per backend and launch shape does not
  enter a target's sum). If the AArch64 CPU runtime's fma split (CH7.5f) breaks it on Grace, the check takes the
  crate's 100 u_T relative-L2 rule there (`device_common::fma_may_split`) and the record says so.

## Read first

- `tetraleaf-exec/src/helmholtz/device.rs` (CH7.2a's skeleton), `helmholtz/fmm.rs` (`Calls::Device`, the attach after
  step 8, `open_device`), `tests/helmholtz_device.rs`.
- `tetraleaf-kernels/src/helmholtz_p2p.rs` (`HelmholtzP2pInputs`, `HelmholtzP2pKind`, the source chunk with dipoles,
  the refusals: f32, `P2pLayout::Cpu`).
- Laplace's device P2P (`tetraleaf-exec/src/device.rs`: `LevelViews::near`, `DeviceViews`, `point_offsets`,
  `key_index`, `fn p2p`), read only.
- `HelmholtzOperator`'s host P2P (`Kernel::p2p`, `p2p_charges`, `p2p_yukawa`): k̂ = `tables.k_hat(level)`, Yukawa's
  κ̂ = Im k̂, the moments scaled by r̂(s|t).

## Changes

`tetraleaf-exec` only; no Laplace file (`device.rs`, `fmm.rs`, `driver.rs`, `pipeline.rs`, `operator`) changes, and
the two small helpers Laplace's `device.rs` keeps private (`point_offsets`, `key_index`) are restated in the
Helmholtz module rather than made visible.

- `helmholtz/device.rs`:
  - **Views at build** (`attach`, which gains the plan's views as plain arrays taken before the evaluator is
    borrowed mutably): per level the near view (`IndexView` from the plan's `near()` CSR, bounded by every leaf of
    the numbering), the leaves' levels and indices (`LeafCoordinates`, every leaf of the numbering, ghosts
    included), the source and target point offsets (`PointOffsets`), and per level k̂ in f64
    (`HelmholtzTables::k_hat`). The target input store already on the device (CH7.2a) is read now.
  - **P2P on the device** (`OperatorKind::P2p` placed `Device` unless `host_fallback` names it): one
    `helmholtz_p2p` launch per level call whose near view has an entry and whose leaves hold a target, rows
    `batch.leaves`, the level's near view (its rows the batch's, asserted as Laplace's), `kind`:
    `Yukawa { kappa: Im k̂_l, columns: c m }` on Yukawa, else `Complex { k: [Re k̂_l, Im k̂_l], charges: c,
    vectors: m }`, `source_kind` from the densities, gradients from the operator. No download, upload or sync: the
    launch adds into the device target output after the L2P and M2P fallbacks' uploads, in the evaluator's order.
  - **The layout**: on the CPU runtime `P2pLayout::Cube { units: 1 }` (the Helmholtz kernels have no CPU layout,
    and a multi-unit cube's `sync_cube` is a spin barrier there that made ranks sharing cores 140× slower, Phase 6
    T7: correctness only), on CUDA `P2pLayout::default_for` (Cube, 32 units, Phase 4S T7). Checked at attach with
    `check_sources` (a refusal there is the build's `FmmError::Device`, agreed). No layout setting (the layouts'
    bits are CH7.2b's kernel tests'; the tuning is CH7.6's).
  - The module docs: placement (P2P on the device), residency (the views), transfers per evaluation (one P2P launch
    per level with targets and near entries; L2P and M2P fallbacks only).
- `helmholtz/fmm.rs`: `HelmholtzFmmBuilder::host_fallback(kinds)` (Laplace's form: a test aid; ignored by
  `Backend::Host`); the driver built with it; the docs of `backend`. `HelmholtzFmm::placement` reports P2P `Device`.
- `tetraleaf-exec/CLAUDE.md`: the Helmholtz device path's rules (P2P on the device, the layout, the reading of the
  checks) and the feature line.
- No convention, dependency, pin, CI or `tetraleaf-plan` interface change; `helmholtz_device` is already in CI
  (`run-tests-kernels` on the CPU runtime at one rank; `run-tests-mpi` its refusals at 2 and 4).

## Tests that prove it

`tests/helmholtz_device.rs` (one MPI test, `Funneled`), every check on every device backend compiled in and present
(the CPU runtime; CUDA with `--features cpu,cuda` on locust), at 1 and 2 ranks (CI: 1 rank on the CPU runtime; by
hand at 2 on the M6 and on locust):

- **CH7.2a's bit-for-bit checks kept** with every kind on the host, now by `host_fallback(OperatorKind::ALL)`: the
  host FMM's bits (cases and vectors as CH7.2a), the transfers' structure, `reference_output`, charges and dipoles,
  the injected device error.
- **P2P on the device, against the host** (new `check_device_p2p`): the device FMM by default (P2P on the device,
  every other kind on the host) against the host FMM of the same builder, φ and ∇φ relative L2 ≤ 10⁻¹², and both
  FMMs' errors against the direct sum, every target, each vector, |e_d / e_h − 1| ≤ 10⁻³; two evaluations bit for bit;
  on P ranks the one-rank device FMM bit for bit. Cases: real k (the clusters at kD = 20, p = 8, real charges,
  separate targets; the cube at kD = 20, ε = 10⁻⁶, complex charges, gradients, release), complex k (the cube at
  kD = 20 + 2i, ε = 10⁻³, complex charges, gradients, rank 0 empty), Yukawa (κD = 1, the one-plane path, gradients,
  rank 0 empty; κD = 30, complex charges, separate targets); 1 and 3 vectors; the library's defaults at kD = 100
  (release). The worst case the record names for the near field: the kernel's contract binds at large |k̂| r on the
  finest leaves, so the tight-ε cube at kD = 20 and the defaults at kD = 100 are in the set.
- **Dipoles on the device** (new `check_device_dipoles`): dipoles alone and charges with dipoles, real and complex
  moments (`DipoleInputs`), on real k (the cube at kD = 1), complex k (kD = 20 + 2i) and Yukawa (κD = 1, real; κD = 30,
  complex), the same two measures with `dipole_errors`, on P ranks the one-rank device FMM bit for bit
  (`check_one_rank_sources`).
- **The placement and transfers with P2P on the device**: `placement(P2p) == Device`, every other kind `Host`;
  per evaluation at most the zeroing launch plus one launch per level with local leaves, two fallback pairs (L2P,
  M2P) per level, the output's download, one sync per download, no P2P transfer.
- **`host_fallback`**: with P2P named, the host FMM's bits (the CH7.2a checks above) and `placement(P2p) == Host`.

## Checks

`/verify` with this plan, the locust lane: on the M6 `cargo fmt --all`; Clippy of `tetraleaf-exec` without features
and with `cpu,metal`, `cargo check -p tetraleaf-exec --features cuda`, docs with `cpu` and `-D warnings`;
`helmholtz_device` with `cpu` in release at 1 and 2 ranks (correctness, untimed). On locust (`tools/gh200/sync.sh`,
`remote.sh`): `helmholtz_device` with `cpu,cuda` at 1 and 2 ranks; Clippy `cpu,cuda`; the workspace checks (Clippy,
`cargo test --workspace` at CI's opt-level 1, docs) and the MPI list at 2 and 4 ranks.

## Machine runs

locust: `helmholtz_device` with `--features cpu,cuda` at 1 and 2 ranks (correctness). The kernels' compile time on
the first device run, per backend: one run of `helmholtz_device` at one rank with `CUBECL_DEBUG_LOG` set, summarised
by `tetraleaf-kernels/tools/compile_times.awk` (the Helmholtz P2P variants' first launches, CPU runtime on Grace and
CUDA on the H100); a compile time, not a timing of the method, on locust only (no timed run on the M6). No other
timing (CH7.6).

## Constraints and risks

- Constraint 1: no Laplace path changes (no shared file edited); Laplace's outputs unchanged by construction.
- Constraint 2: the device P2P is deterministic per backend (one owner per output value, row and point order);
  P ranks against one rank bit for bit (above).
- Constraint 4: nothing complex on the device (planes, the kernels' rule).
- Constraint 8: f64 only, CPU runtime and CUDA (CH7.2a's refusals unchanged).
- Risk: the CPU runtime's one-unit cube is slow on large trees; the cases are a few thousand points (CI at one rank).
- Risk: dipoles with Yukawa's complex charges: the source chunk's moment columns must be the host's
  (`Densities::moment_index`); the dipole check covers it.
- No default of the host path changes, so no calibration re-opens (the host P2P, its near rules' constants and the
  cost model are unchanged; the device's cost per pair is CH7.6's).

## Pending runs

(filled in step 6)

## Open questions

None at the plan.
