# Helmholtz CHA.6b: the device lists on the same traversal

Task record `docs/helmholtz/tasks/CHA.6b.md`; branch `tbetcke/h-cha-6b`, `main` at ad148fad. The two device builders of
the plane-wave M2L's lists now run each parent through `driver::plane` (CHA.6a's traversal): Laplace's
`plane_wave_parents` (`device.rs`, at attach) and the Helmholtz device's `chunk_lists` (`helmholtz/device/plane_wave.rs`,
when a level call is first prepared), each a list-building `PlaneKernel` driven by the new `plane::parent_frames` (the
run's sources by slot, then the parent call of frames 0, 1 and 2, every computed child served). `PlaneLevel` takes an
offset type (`u16` for the plan's `VList`, `u32` for the Helmholtz device's grouped view) and `parent_call` the frame as
an argument; the host's arithmetic and order are unchanged.

## 1. Summary

- One traversal for the host's merge and shift and both devices' lists: the slot table, the parent runs (the Helmholtz
  device's now from the boxes' Morton keys), the per-parent order of merges, gathers and incoming blocks.
- The lists equal `main`'s: the old builders kept as `#[cfg(test)]` oracles and compared array for array (§2).
- Every device output bit for bit `main`'s on the CPU runtime (the M6), CUDA x86 (dps31) and CUDA GH200 (locust), and the
  host's on NEON and AVX-512 (§3).
- D9: §4.

## 2. The lists against the builders before

- Helmholtz (`the_lists_are_the_builders_before_the_shared_traversal`): 96 cases, full regions of 4³ and 8³ boxes,
  three windows (whole, starting and ending mid-parent, a middle part), boxes without a row, one and three vectors,
  capacities 0 (one parent a chunk), 400, 3,000 and unbounded: every list equal.
- Laplace (`plane_wave_parents_are_the_builders_before_the_shared_traversal`): `Plan::from_key_types` (one rank) on a
  uniform tree of level 3 and the same with two octants of level 3 refined once, every level, p = 8: every parent's
  sources, accumulators, incoming blocks and locals equal.

## 3. Outputs against `main`

| what | machine | cases | result |
| --- | --- | --- | --- |
| Laplace host, `cha-6a-bits.sh` | the M6 (NEON) | 216 files (CHA.6a's set) | 0 differences |
| Laplace host | Kathleen (AVX-512), job 693573 | 216 | KATHLEEN_BITS |
| Laplace device, `BACKEND=cpu` | the M6, CPU runtime | 18 files (f32/f64, p = 8, cube and sphere, 1 and 3 vectors, 1 and 2 ranks) | 0 differences |
| Laplace device, `BACKEND=cuda` | locust (H100) | 18 | 0 differences |
| Laplace device, `BACKEND=cuda` | dps31 (RTX A4000, x86) | 18 | 0 differences |
| Helmholtz device, `cha-5d-ab.py` on `cha-6b-lines.txt` | the M6, CPU runtime | 8 lines | 0 differ |
| Helmholtz device, the same with `--backend cuda` | dps31 | 8 lines | 0 differ |
| Helmholtz device, the first 4 lines on CUDA | locust | 4 lines | 0 differ |

The Laplace device runs take `PlaneWave` (the example names it; every file's line says so). Of the Helmholtz device
lines, the first four take the diagonal form under the defaults at these kD (0 plane-wave launches in their "Device"
table, 24–144 diagonal launches), so they check that path unchanged; lines 5–8 turn the form off, and the device then
runs the exponential M2L's lists: 4, 4, 24 and 4 plane-wave launches on the CPU runtime, 0, 4, 16 and 0 on dps31's CUDA
(lines 5 and 8's degrees above the A4000's waves' limit, so their waves ran on the host). Every checksum and error the
same on both sides.

## 4. D9 (constraint 1)

LOCUST_D9

KATHLEEN_D9

## 5. Checks

On the M6: `cargo fmt --all -- --check`; Clippy `-D warnings` (default, `--examples`, `--workspace --all-targets`, exec
`--features cpu,metal`, exec and validate `--features rustfft`); `cargo check -p tetraleaf-exec --features cuda`; docs with
`-D warnings` (default and exec `--features cpu`); at opt-level 1 `cargo test --tests` (CI's skips), `--doc`,
`cargo test --workspace`; `run-mpi-tests.sh` at 2 and 4 ranks (36 launches); `cargo test -p tetraleaf-exec --features cpu
--release` (349 tests) and `-- --ignored` (13): all passed. On locust: `cargo clippy -p tetraleaf-exec --all-targets
--features cpu,cuda -- -D warnings`, `cargo test -p tetraleaf-exec --features cuda --release` and `-- --ignored`: LOCUST_TESTS.
After merging `origin/main` (bench, validate and records; no exec change): CI.
