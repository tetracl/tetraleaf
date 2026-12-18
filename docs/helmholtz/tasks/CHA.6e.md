# CHA.6e The Helmholtz device's slot step on the `SlotMap`

Started 2026-12-18 on `tbetcke/h-cha-6e` (a solo session, off the lanes; the lane rules apply: every question takes the
recommended option). Roadmap: "CHA.6e The Helmholtz device's slot step on the `SlotMap`. *Done when:* the diagonal call's
source slots in `helmholtz/device.rs` (ascending boxes, two vectors allocated per call) on CHA.6c's `SlotMap`, held by
the device operator and grown once; every device output bit for bit (the CPU runtime, CUDA). *Needs:* CHA.6c." No
proposal §10 entry (section HA); acceptance is the *Done when* with constraint 1. Added at group A's self-review; the same
"distinct sources → slot" step as review 2026-11-24, L2.

## Goal
The device's diagonal level call numbers its slots with the host's `SlotMap` instead of two vectors of its own per call.

## Acceptance (the roadmap's *Done when*)
1. The diagonal call's source slots on `SlotMap` (ascending boxes), held by the device operator and grown once.
2. Every device output bit for bit `main`'s: the CPU runtime and CUDA.

## Read first
- `tetraleaf-exec/src/helmholtz/operator_buffers.rs` (`SlotMap`, CHA.6c) and its use in `operator_diagonal.rs`'s level call.
- `tetraleaf-exec/src/helmholtz/device/diagonal.rs`, `HelmholtzDevice::diagonal_call` (since group B's CHA.8 split the
  roadmap's `helmholtz/device.rs` is `helmholtz/device/`): `slot_of` (one `u32` per box of the level) and `slots` (the
  sources with a diagonal pair, ascending), built per level at attach (`upload_translations`), never in an evaluation.

## Changes
`tetraleaf-exec` only, the Helmholtz device path (no Laplace path, constraint 1 untouched):
- `helmholtz/operator.rs`: the private `buffers` module `pub(super)`; `operator_buffers.rs`: `SlotMap`, `NO_SLOT` and the
  methods the device reads visible in `crate::helmholtz`.
- `helmholtz/device/mod.rs`: `HelmholtzDevice` holds `diagonal_slots: SlotMap`, reserved once in `upload_translations`
  for the largest level's boxes (sources ≤ boxes), before the per-level loop.
- `helmholtz/device/diagonal.rs`: a free `take_slots(map, v, nboxes, diagonal)` (clear, reserve (a no-op after the
  attach's), insert each diagonal pair's source, sort: ascending box order, the old numbering); `diagonal_call` reads the
  pair entries' slots from `map.slots()` and uploads `map.sources()`, then clears the map. The `slot_of`/`slots` vectors
  are gone. Transfers unchanged (the same index arrays, uploaded once at attach); no evaluation touches the map.

## Tests that prove it
- Unit test in `device/diagonal.rs` (built with `gpu`): `take_slots` against the old two-vector builder, kept as a
  test-only oracle, on views with repeated sources, non-diagonal entries, an empty view and a map reused across levels of
  growing and shrinking size (no slot left from the last).
- Bit for bit `main`'s (acceptance 2): `tools/helmholtz/cha-5d-ab.py` on `tools/helmholtz/cha-6b-lines.txt` (A `main`,
  B the branch, `--features cpu` on the M6's CPU runtime; `--backend cuda` with `--features cuda` on dps31). Its first four
  lines take the diagonal form on the device (24–144 diagonal launches at CHA.6b); every checksum, count and error equal.
- The existing device checks: `tests/helmholtz_device.rs` (`check_diagonal_launch`, the diagonal cases) on the CPU
  runtime at 1 rank (CI's `run-tests-kernels` line) and at 2 and 4 ranks; on dps31 the CUDA tests of tetraleaf-exec.

## Checks
`cargo fmt --all`; `/verify` for a tetraleaf-exec device change: Clippy (default, `cpu,metal`, `cuda` check), the crate's
tests, `helmholtz_device` at 1/2/4 ranks on the CPU runtime, `cargo doc --features cpu`; dps31: Clippy `cpu,cuda`, the CUDA
A/B. One build at a time on the M6 (shared by seven sessions).

## Machine runs
dps31 (correctness only, no timing): the CUDA A/B and Clippy `cpu,cuda`. No timed run anywhere: nothing runs per
evaluation, so no D9 (no Laplace code changes).

## Constraints and risks
Constraint 1: no Laplace path touched. Constraint 2: the slots' order is the old one (ascending box), so no bit moves.
Risk: a stale slot left in the map between levels; `take_slots` clears first and the unit test reuses one map.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. Where the map lives: on `HelmholtzDevice`, reserved once at attach for the largest level (recommended), not rebuilt per
   level call. (recommended; standing rule, 2026-12-17)
2. The bit check: CHA.6b's Helmholtz device A/B lines reused as they are (no new lines file). (recommended; standing
   rule, 2026-12-17)

## Progress
- Plan: c08cc14a. The change and its unit test: b82ee8f0.
- The A/B, A `main` at d0cf1ae0 (worktree `../fmm-cha-6e-base`, its own target), B b82ee8f0, `cha-5d-ab.py` on
  `cha-6b-lines.txt`: the M6's CPU runtime 8 lines, 0 differ; dps31's CUDA (`--backend cuda`, trees
  `/local/betcke/fmm/cha-6b-main` and `…/tbetcke/h-cha-6e`) 8 lines, 0 differ. Lines 1–4 run the diagonal form on the
  device (24, 24, 144 and 25 diagonal launches, no host pairs, on both backends).
- `tests/helmholtz_device.rs` on the CPU runtime at 1 rank (release): passed, 217 s.

## Pending runs
- The M6: `helmholtz_device` (release, `--features cpu`) at 2 and 4 ranks.
- dps31: Clippy `cpu,cuda`, `cargo test -p tetraleaf-exec --features cuda --release` (log
  `/local/betcke/fmm/runs/cha-6e-cuda.log`).

## Open questions
None.
