# CHA.6b The device lists on the same traversal

Started 2026-12-17 on `tbetcke/h-cha-6b`. Roadmap: "CHA.6b The device lists on the same traversal. *Done when:* Laplace's
`device.rs` `plane_wave_parents` and the Helmholtz device's `chunk_lists` built from `driver::plane`'s parent runs and slot
table; both lists the same as `main`'s over the device tests' levels; the device outputs bit for bit; CUDA D9 on locust for
Laplace's device path. *Needs:* CHA.6a. *Machines:* locust (dps31 for x86 CUDA correctness). Also (the H5 gate's triage,
review 2026-12-06, L2): the third traversal." Proposal: none (HA); §2 constraint 1.

## Goal
The two device list builders of the plane-wave M2L (Laplace's `plane_wave_parents` in `device.rs`, the Helmholtz
device's `chunk_lists` in `helmholtz/device/plane_wave.rs`) take their parent runs, slot table and per-parent order from
`driver::plane`, so that the host's merge and shift and both devices' lists come from one traversal.

## Acceptance (the roadmap's *Done when*, with constraint 1)
1. Both device builders use `driver::plane`'s parent runs (`parent_end`), slot table (`sources_by_slot`) and the parent
   call's order (`parent_call`, through one new per-parent entry over the three frames); their own copies of the slot
   table, the run search and the accumulator/gather loops are gone (`child_of`, `parents`, the inline `slot_of` loops).
2. Both lists the same as `main`'s: unit tests against the old builders, kept as test-only oracles, over the levels the
   device tests use (uniform and adaptive trees, windows starting mid-parent, one and three vectors, bounded chunks).
3. The device outputs bit for bit `main`'s: Laplace's device FMM on the CPU runtime (the M6) and on CUDA (locust, dps31);
   the Helmholtz device FMM on the CPU runtime (the M6) and CUDA (dps31).
4. Laplace within D9 (decision 1): CUDA on locust, the Laplace device path (`ch7-5f-runs.sh`'s `bench`
   stage at p = 8, whose `Auto` on CUDA is `PlaneWave` since CH7.5e), and the host.

## Read first
- CHA.6a's record and `driver/plane.rs` (the traversal, `PlaneKernel`, `PlaneLevel`); review 2026-12-06 L2.
- `device.rs`: `PlaneWaveParent`, `plane_wave_parents` (built at attach, per level, then cut into `PlaneWaveChunk`s);
  `helmholtz/device/plane_wave.rs`: `parents`, `child_of`, `chunks` (the chunk cut by working blocks) and `chunk_lists`
  (built when a level call is first prepared, `HelmholtzDeviceOperator::plane_wave_call`). Neither runs in an evaluation.

## Changes
`tetraleaf-exec` only:
- `driver/plane.rs`: `PlaneLevel` gets an associated `type Offset: Copy + Into<usize>` (the host's `VList` `u16`, the
  Helmholtz device's `GroupedHost` `u32`); `parent_call` takes the frame as an argument (the host's `merge_and_shift` passes
  `kernel.frame()`); a new `parent_frames(level, kernel, run, plane) -> ([usize; 8], u8)`: the run's sources by slot, then
  `parent_call` for frames 0, 1, 2 with every computed child served and no locals (a list kernel's `convert` records
  nothing), returning the children by index and the computed mask. The host path's code is otherwise unchanged:
  monomorphised as before, no dispatch added.
- `device.rs`: `plane_wave_parents` drives a list kernel (`ParentLists`) through `plane::parent_end` and `parent_frames`
  on `BoxCall { level, index, view: v, input: () }`; the kernel's `merge_source`/`merge_end` give the accumulators'
  entries (position by first use, direction, source shift) and `gather_accumulator`/`gather_end` the incoming blocks
  (child shift 8 d + o); the locals from the returned mask, as before.
- `helmholtz/device/plane_wave.rs`: the parents' runs and child indices from the boxes' Morton keys
  (`morton::from_index_and_level`, the level passed in by `plane_wave_call`) through a `PlaneLevel` over the window's
  rows; `chunk_lists` drives a list kernel the same way (entries 6 i + d with i the chunk position, shift indices, gather
  shifts 8 d + o). `chunks`' cut by working blocks unchanged (CHA.6c's buffers).
- No public item, convention, dependency or table changes. Data movement: none changes (the lists are the same arrays,
  built at the same points; no transfer per evaluation changes).

## Tests that prove it
- New unit tests (no MPI): the old builders moved verbatim into `#[cfg(test)]` oracles and compared array for array:
  - Helmholtz (`helmholtz/device/plane_wave.rs`): full regions of 4³ and 8³ boxes, windows starting and ending
    mid-parent, boxes without rows, vectors 1 and 3, capacities from one parent to unbounded.
  - Laplace (`device.rs`, feature `gpu`): `Plan::from_key_types` on a uniform tree of 4 levels and an adaptive one
    (two octants of level 3 refined once), every level, one rank (no ghosts).
- `driver::plane`'s CHA.6a tests unchanged. `parent_frames` has no test of its own (the recorder writes locals, which
  `parent_frames` does not pass): both oracle tests above run every parent through it.
- Device outputs against `main`: `cha-6a-bits.rs` with a backend argument (`BACKEND=cpu|cuda` in `cha-6a-bits.sh`; host
  unset), 18 files a side (f32/f64, p = 8, cube and sphere with one vector and the cube with three, 1 and 2 ranks) on
  the CPU runtime (the M6) and CUDA (locust), and the host's 216 again; `tools/helmholtz/cha-5d-ab.py` on Helmholtz lines with
  `--backend cpu` (the M6) and `cuda` (dps31): checksums the same.
- The existing device tests: `cargo test -p tetraleaf-exec --features cpu --release` (`device_` operator tests,
  `helmholtz_device`'s `check_plane_wave_*`), CUDA's `device_cuda.rs` and `helmholtz_device` on locust/dps31.

## Checks
`/verify` on the M6 (fmt, Clippy default/workspace/`cpu,metal`/`rustfft`, the CUDA check, docs, the tests at opt-level 1,
the MPI list at 2 and 4 ranks); the device checks of `tetraleaf-exec/CLAUDE.md` ("A change to the device path also"):
`cargo test -p tetraleaf-exec --features cpu --release`, `--ignored` on the CPU runtime, `cargo doc --features cpu`,
Metal's ignored tests outside the sandbox; on locust `cargo clippy --features cpu,cuda`, `cargo test --features cuda
--release` and `-- --ignored`.

## Machine runs
- locust: CUDA bits A/B (above); `ch7-5f-runs.sh`'s `bench` stage (ten launches A B B A …, `GATE=1`, the load average read
  per launch, CHA.6a's lesson); the host D9 (`cha-7c-d9.sh`).
- Kathleen: the host D9 in normal and aligned builds (one job).
- dps31: the Helmholtz device on CUDA (x86), correctness only.
Decision rule, before the runs: D9 as signed off; a row beyond the spread that the aligned set clears is placement
(question for the user, as CHA.6a's); a device row beyond the spread repeated once, then a question.

## Constraints and risks
- Constraint 1: `driver/plane.rs` is Laplace's host path (a type parameter and an argument change, the arithmetic and
  order untouched) and `device.rs` Laplace's device path (the lists, built at attach). Bits are checked against `main` on
  host and device; D9 per question 1.
- Constraint 2: the lists fix the device's summation order; identical lists keep every device output's bits.
- Risk: the Helmholtz device's child index from `child_bits` parity against `morton::child_index`: the oracle test
  compares the lists, so a mismatch fails there.

## Pending runs
None. Kathleen job 693573 (node-c11a-020): bits 216/0, D9 and D9 aligned. locust (22:13–23:59 GMT): CUDA bits 18/0, the
Helmholtz CUDA A/B (4 lines), Clippy `cpu,cuda`, the CUDA tests (343) and ignored ones (16), CUDA D9, host D9. dps31: the
Helmholtz CUDA A/B (8 lines), CUDA bits 18/0. The M6: everything else (report §5). Results: the report,
`tetraleaf-validate/results/helmholtz-cha-6b.md`.

## Decisions (the user, 2026-12-17, at this plan; taken as recommended)
1. Constraint 1 and D9's scope: "Go: CUDA + host D9 (Recommended)": CUDA on locust plus the host on locust and Kathleen
   (normal and aligned).

## Decisions taken as recommended (the lane rules of 2026-12-17, #405)
2. D9: the host rows the change does not run, beyond the spread in Kathleen's normal builds (both ways, up to +11.4 % on
   f64 Classes; all 25 rows within noise aligned) and two of locust's kind-timed rows (+1.6 %, +2.2 %), read as code
   placement, as CHA.6a's question 1 was signed off.
3. The Helmholtz device A/B's lines with the diagonal form off (`--diagonal off`), added after the first four lines
   showed 0 plane-wave launches: the defaults take the diagonal form at those kD.

## Open questions
None.
