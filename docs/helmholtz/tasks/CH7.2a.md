# CH7.2a The Helmholtz device operator's skeleton

Started 2026-12-13 on `tbetcke/h-ch7-2a`. Roadmap: CH7.2 (split on 2026-12-13 into CH7.2a–c, below), CH7.2a. Proposal:
§10 CH7.2; §2 (constraints 1–4, 8), §5.7, §6.5; the plan to H9.G, decisions 7 and 11 (roadmap).

## The split

CH7.2 as written is three pieces of work in two crates: the Helmholtz device operator's skeleton (`tetraleaf-exec`, a
new module and the builder's setting), the P2P kernels (`tetraleaf-kernels`, a new module with its contract tests),
and the wiring of the kernels into the skeleton with the end-to-end checks (`tetraleaf-exec`). Laplace's counterparts
were three tasks too (Phase 4 T5, T6 and the device half of T6). Each is a PR of its own, in order a, b, c, on
`tbetcke/h-ch7-2a`, `tbetcke/h-ch7-2b` and `tbetcke/h-ch7-2c`; this branch also commits the split. The roadmap lines hold each *Done when*.

The cost per pair (the roadmap's CH7.2 *Done when*) is CH7.6's by the plan to H9.G (decision 11: one timing
campaign per milestone); no task of CH7.2 times anything.

## Goal

A Helmholtz FMM built with a device backend runs through a device operator that wraps `HelmholtzOperator` and runs
every kind on the host path (the fallback per level and kind), with the leaf stores and the target output on the
device, so that CH7.2c (P2P), CH7.3 (the leaf operators), CH7.1 and CH7.4 (M2M, L2L, M2L) each move kinds onto the
device without changing the frame.

## Acceptance (proposal §10, verbatim)

CH7.2: "an accuracy contract as the host's; cost per pair against the host and Laplace's device P2P". CH7.2a carries
none of it (the contract is CH7.2b's and CH7.2c's, the cost CH7.6's); its acceptance is the roadmap's *Done when*:
with every kind on the host, the device FMM's output is the host FMM's bit for bit on real k, complex k and Yukawa,
one and several vectors, with gradients, at 1 and 2 ranks, on the CPU runtime (CI) and CUDA (locust); the refusals
tested.

## Read first

- `tetraleaf-exec/src/device.rs` module docs ("Residency", "Host fallback", "Device errors"), `DeviceDriver`,
  `driver`, `same_type`, `open_device`; `fmm.rs`'s `Engine`, `attach_device`, the device half of `evaluate`.
- `tetraleaf-exec/src/helmholtz/fmm.rs`: `Calls`, `HelmholtzFmmBuilder::build`, `evaluate_charges`,
  `evaluate_sources_into`, `evaluate_loaded`; `fmm/build.rs`'s `agree_settings` (step 1).
- `tetraleaf_plan::operator::HostData` (the events), `Evaluator::evaluate`.
- `tetraleaf-kernels`: `Device` (`open`, `alloc`, `write`, `download`, `sync`), `movement::zero`.

## Changes

`tetraleaf-exec` only (and CI, below); no Laplace file changes (`device.rs`, `fmm.rs`, `driver.rs`,
`pipeline.rs` untouched; `Backend`, `open_device`'s errors and `FmmError::Device` reused as they are).

- `helmholtz/device.rs` (new, feature `gpu`, crate-private but its report): `HelmholtzDevice<E>` for E = f64, behind a
  trait object `HelmholtzDriver<T>` as Laplace's `DeviceDriver` (so `HelmholtzFmm<T>` keeps its bounds; the f32 build
  never constructs one):
  - holds the wrapped `HelmholtzOperator`, the `Device`, the placement per kind (`[Placement; 8]`, all `Host` in
    CH7.2a; `host_fallback` names kinds, which matters from CH7.2c on), and device buffers for the source store and
    target input (the local leaves and the ghost tail, the `LeafStore` layout) and the target output;
  - **residency**: the multipoles and locals stay in the evaluator's host stores (no device copy until a kind that
    writes or reads them runs on the device: CH7.1, CH7.3, CH7.4), so P2M, M2M, M2L, P2L and L2L forward their batch
    to the host operator unchanged (no transfer), and on several ranks every exchange but the sources' runs on the
    host stores as today. L2P, M2P and P2P on the host download their leaves' region of the device target output into
    the batch's own target output slice, run the host operator, and upload the region back (one sync per download);
  - `host_data`: `Reset` zeroes the device target output (`movement::zero`); `ReceivedSources` uploads the ghost tail;
    the other events need nothing while the expansions are on the host;
  - per evaluation, after the evaluator's charge load: one upload of the local source store (coordinates and
    strengths: (3 + w) values per source; the coordinates' re-upload is the skeleton's simplicity, CH7.6 may move
    the strengths alone as Laplace does);
  - after `Evaluator::evaluate`: one download of the device target output into the evaluator's target output store,
    then the existing output pass unchanged (so the host output pass is the oracle of the output by construction);
  - device errors: a failed device call marks the link unhealthy and later device work is skipped; the error is
    agreed in one all-reduce after the download (`FmmError::Device` on the rank, `OtherRank` elsewhere, decision 12
    of Phase 4), as Laplace's.
  - The M2L level call of a level with source signatures per node is a collective over the node: the skeleton
    forwards every call to the host operator with no early return of its own, so every rank reaches it.
- `helmholtz/fmm.rs`: `HelmholtzFmmBuilder::backend(Backend)` (default `Backend::Host`), `host_fallback`; `Calls`
  gains `Device(Box<dyn HelmholtzDriver<T>>)` under `gpu`; the build opens the device in step 1's agreement and
  refuses there, on every rank: a backend not compiled in or without a device (`SettingsError`, as Laplace), f32
  with any device backend and Metal (no f64) (`HelmholtzFmmError::DevicePrecision`, new: the Helmholtz device path
  is f64 only at H7's close, decision 7), `pair_calls` with a device (a measurement setting of the host path);
  `HelmholtzFmm::device_counters` (the counters of the build and of the last evaluation), `placement`; a device
  on some ranks only refused in step 2 (`HelmholtzFmmError::BackendDiffers`, added at the self-review).
- Module docs: `helmholtz::fmm`, "The device path"; `tetraleaf-exec/CLAUDE.md`: "The Helmholtz FMM has no … device
  path" corrected, a feature line, and the Helmholtz device rules (residency, f64 only, no early return before a
  host call).
- CI: a new test executable `tests/helmholtz_device.rs` (MPI, one test) run in `run-tests-kernels` at one rank on
  the CPU runtime (`cargo test -p tetraleaf-exec --features cpu --release --test helmholtz_device`), in the job's
  step for tetraleaf-exec's device tests, which runs on every code change (not gated by the `kernels` area, so
  `changed-areas.py` needs no change). It is also registered in `run-mpi-tests.sh`'s list: without a device feature
  it checks the refusals, so `run-tests-mpi` covers them at 2 and 4 ranks.

No convention, dependency, pin or `tetraleaf-plan` interface changes.

## Tests that prove it

`tests/helmholtz_device.rs` (one MPI test, `Funneled`, prints the backends it ran and the ranks), over
`helmholtz_common`'s builders and scenarios:
- **Bit for bit, every kind on the host**: the device FMM (`Backend::Cpu`; `Backend::Cuda` in an ignored block run on
  locust) against the host FMM of the same settings, every output value bit for bit, on: real k (kD = 10, W1),
  complex k (k D = 10 + 2i), Yukawa (κ D = 10, real charges, the one-plane path) and Yukawa with complex charges; one
  and three vectors; gradients on and off; two evaluations in a row (the reset); at 1 rank, and at 2 ranks against
  the one-rank device FMM (`check_one_rank`'s rule), by hand on the CPU runtime at 2 ranks.
- **The transfers**: per evaluation exactly one upload of (3 + w) N_s values, one download of the target output, the
  L2P, M2P and P2P fallbacks' downloads and uploads per level with leaves (the counters against a formula from the
  plan's levels).
- **Refusals** (every rank, before any table is built): f32 on `Cpu`; `Metal` (where compiled; on the M6 by hand);
  a backend not compiled in (without the feature: `BackendNotCompiled`); `pair_calls` with a device.
- **Device error**: the injected error (`inject_device_error`, doc-hidden, as Laplace's) agreed on every rank.

## Checks

`/verify` with this plan; the locust lane: fmt, Clippy and tests of `tetraleaf-exec` on the M6 (with `cpu`); the
workspace checks through `tools/gh200/remote.sh` on locust; `helmholtz_device` at 1 and 2 ranks on the CPU runtime
(M6) and with CUDA at 1 rank on locust (`--features cpu,cuda -- --include-ignored`); `cargo check -p tetraleaf-exec
--features cuda`; `cargo doc -p tetraleaf-exec --features cpu`. The Helmholtz MPI executables at 2 and 4 ranks (the
`Calls` enum changed).

## Machine runs

locust: the CUDA block of `helmholtz_device` (correctness, untimed). No timed run.

## Constraints and risks

- Constraint 1: no Laplace path changes; `Fmm`'s outputs unchanged by construction (no shared file edited). If an
  item of `device.rs` turns out to need a visibility change, that is the only edit, and the PR says so.
- Constraint 2: the device FMM with every kind on the host is the host FMM bit for bit at every rank count, so it
  inherits rank invariance; CH7.2c's device P2P is deterministic per backend (Laplace's kernel rules).
- Constraint 4: no complex type on the device (nothing runs there yet but copies and zeroing).
- Constraint 8: f64 on the CPU runtime and CUDA only; f32 refused (decision 7).
- Risk: the windowed local store (CH8.1d) — the skeleton never copies locals, so it is unaffected.
- Risk: the node collective in the diagonal form — every call forwarded, tested at 2 ranks with `NodeTables::Auto`
  on one node.

## Decisions taken in the plan (for the PR's questions)

1. The split into CH7.2a–c (above).
2. The expansions stay on the host in CH7.2 (the residency above); the first task that puts a kind reading or writing
   them on the device (CH7.3's P2M) mirrors the exchanges or refuses several ranks, decided at its plan (an Also on
   CH7.3).
3. Dipole sources: proposed, P2P on the host with dipoles; signed off 2026-12-13 otherwise, the user: "Device dipole
   kernels too": CH7.2b writes the Helmholtz dipole pair kernels with their own contract, and CH7.2c runs them.
4. CH7.2b's sine, cosine and exponential: CubeCL's built-ins (`F::sin`, `F::cos`, `F::exp`; CH0.5's spike measured
   f64 sin and cos to 3–4·10⁻¹⁶ on the CPU runtime and CUDA). Decision rule, before the runs: adopted if the pair
   terms meet the host's contract on both backends over the whole domain; otherwise the vectorised polynomials of
   `tetraleaf-simd` (simd-p2p.md §4.9, §4.11) restated as `#[cube]` functions, the plan amended. Signed off
   2026-12-13, the user: "CubeCL built-ins + rule (Recommended)".

## Deviations

- The device operator attaches its stores after the evaluator exists (`HelmholtzDriver::attach`): the source store's
  ghost leaves come from the evaluator's source exchange, and a placeholder operator (Laplace's swap) has no cheap
  Helmholtz form.
- The output pass reads the device operator's mirror, not the evaluator's target output store (`tetraleaf-plan` has
  no mutable accessor to it, and adding one would change its interface); `reference_output` reads the same values.
- The transfers are checked as a structure (a download and an upload per fallback call, three per level with
  targets, at most one source and one ghost upload), not as exact counts or bytes: a balanced tree has levels whose
  local leaves hold no target, whose calls move nothing.
- The evaluation's counters start at the source upload, before the evaluator's `reset`.

## Runs

- The M6 (CPU runtime, release): `helmholtz_device` at 1, 2 and 4 ranks (`mpirun --host localhost:6`), every case
  bit for bit, about 1.7 s per launch; built with `cpu,metal`, the Metal refusal (no Metal device opened).
- locust (GH200; CPU runtime on Grace and CUDA on the H100, `--features cpu,cuda`): `helmholtz_device` at 1, 2 and 4
  ranks, both backends, every case bit for bit (5.1–6.0 s), before and after the merge of `origin/main` (c8b4a7c9,
  e5243503); the workspace's Clippy and tests (1710 passed, 114 ignored; at opt-level 0 before the merge, at CI's
  opt-level 1 after it), docs and doctests, and the MPI list at 2 and 4 ranks (36 of 36 launches).

## Self-review (subagent, 2026-12-13)

Taken: the backend agreed over the ranks in step 2 (`BackendDiffers`; a device on some ranks would have deadlocked in
the attach's all-reduce); the transfer check agreed over the ranks and robust to empty ranks and levels;
`reference_output` reads the device's output (it read the evaluator's zeroed store); a bit-for-bit case with charges
and dipoles; the fallback's copy and the pool on the CPU runtime documented; the plan's names. Not taken: the
`changes` job (the step is not gated by the `kernels` area). The bytes are not asserted (above).

## Pending runs

None.

## Open questions

None.
