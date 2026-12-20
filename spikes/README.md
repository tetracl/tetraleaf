# Spikes

Throwaway studies, each with its report (`SPIKE_REPORT.md` or `REPORT.md`) and raw results.
They are finished: what each decided lives in the product crates, the design documents and
`docs/helmholtz/`. They are kept because tests, fixture tools, rustdoc and reports cite their
sources, and some are rerun as references.

## The spikes workspace

Since Helmholtz CHA.1 (2026-11-19; review 2026-11-12, K3 and U1; the user: every spike kept,
"One spikes workspace") the spikes are a workspace of their own, `spikes/Cargo.toml`, outside
the root's (`exclude = ["spikes"]` there):

- its lock file `spikes/Cargo.lock`, committed; seeded from the root's at CHA.1, so the crates
  both use resolve to the same versions;
- its `[workspace.dependencies]`: the product crates by path, the root's CubeCL pins repeated
  (move them together), cubek-fft `=0.3.1` for `fft-device` alone (Helmholtz CH0.5; built on
  the same cubecl 0.11), green-kernels (pinned by commit) and pulp, for `p2p-simd` alone, and
  green-kernels' `[patch]` of rlst to 0.10.2 (`docs/design/simd-p2p.md` §8.4);
- its target directory `target/spikes` at the root (`spikes/.cargo/config.toml`).

One spike is outside it: `fft-plans` (S9, Helmholtz CH0.9) has a `[workspace]` table of its
own and is in `spikes/Cargo.toml`'s `exclude`, so that FFTW's GPL bindings and rustfft enter
neither lock file (proposal §10). Its lock file `fft-plans/Cargo.lock` is committed and its
target directory is `target/spikes-fft-plans` (`fft-plans/.cargo/config.toml`); build it from
`spikes/fft-plans/`, with a system FFTW in both precisions found by pkg-config.

No root check builds a spike, and CI never does; `deny.toml`'s licence check covers the root
alone, so the spikes' licence graphs are not checked. Run every spike command from this
directory: the commands in the reports (`cargo run -p tetraleaf-spike-<name> …`) work as written
from here, and their binaries are under the root's `target/spikes/`, not `target/` (the
scripts in `download-path/` and `plane-wave/tools/` were changed for it at CHA.1). A set
`CARGO_TARGET_DIR` (the opt-level 1 profile in `AGENTS.md`) overrides `target/spikes`, and
`cargo --manifest-path spikes/Cargo.toml` from the root ignores `.cargo/config.toml` here.

```sh
cd spikes
cargo check --all-targets                 # every spike, with each one's default features
cargo test -p tetraleaf-spike-<name>         # one spike's tests (most have ignored long ones)
```

When a task reruns a spike, or changes a product crate that a spike uses in a way the spike
cites, rebuild the spikes here first. A spike that no longer builds is fixed in that task or
recorded as broken in this file, never left silently broken.

The CH6.1j all-target rebuild found a pre-existing build failure in
`device-arith/src/dipoles.rs`, reproduced on `4b8b4c34`. Both `Real`
and `DeviceFloat` define `widen`, making the calls ambiguous.

`spikes/truncation/results/*.csv` (`c1.csv`, `c1_curves.csv`, `f64_all.csv`, `multi.csv`) are tracked inputs, the one
exception to root `AGENTS.md`'s "keep `*.csv` out by hand": `truncation`'s `examples/sweep.rs` resumes from them, and
`tools/helmholtz/tasks/ch4-3c2-pairs.py` reads `c1_curves.csv` (Helmholtz CHA.9, group I).

## The spikes

| Spike | Study | Uses | Cited by (outside `spikes/`) | Build and run |
| --- | --- | --- | --- | --- |
| `cubecl-gemm` | Phase 0 T6, Phase 4 T2: CubeCL GEMM throughput on dense M2L shapes | CubeCL, cubek-matmul | `tetraleaf-validate/src/peaks.rs` and the `*_kernels` examples (its results as the reference shapes), root AGENTS.md (the CubeCL pin) | `cargo run -p tetraleaf-spike-cubecl-gemm --release` (Metal by default; `--no-default-features --features cuda` on locust; the CPU runtime's default until Helmholtz CHA.19) |
| `p2p-simd` | Phase 3S T2, T7; Helmholtz CH2.4b, CH3.4b: SIMD P2P, inverse square roots, against green-kernels | tetraleaf-math, -ref, -simd, -validate, green-kernels, pulp | **C3S.4's reference of D9** (`results-m6.md`, `tools/m6/machine.md`), `tetraleaf-simd`'s rustdoc, the reports of CH2.4b, CH3.4b, CHR.2 and Phase 5N–6 | `cargo run --release -p tetraleaf-spike-p2p-simd --example compare` (also `yukawa`, `helmholtz`); `cargo test -p tetraleaf-spike-p2p-simd` runs the three examples' smoke tests |
| `device-arith` | Phase 4 T3: device arithmetic per backend, the r² = 0 argument, P2P candidates | CubeCL, tetraleaf-kernels and the host crates | `docs/CONVENTIONS.md`, `tetraleaf-kernels`' rustdoc and NOTES.md, `tetraleaf-exec/tests/operator/device_leaf.rs` | `cargo run --release -p tetraleaf-spike-device-arith --features metal -- …` (`REPORT.md`; its CPU-runtime section and smoke test left with that runtime, Helmholtz CHA.19) |
| `download-path` | Phase 4S T11: the device download and upload paths | CubeCL, tetraleaf-kernels, -validate | `tetraleaf-kernels`' rustdoc and NOTES.md, `tetraleaf-bench/results/phase4s-t11-download-path.md` | `cargo run --release -p tetraleaf-spike-download-path --features metal -- --backends metal --precisions f32` |
| `plane-wave` | Phase 6 T10: the plane-wave M2L with merge and shift on one level | tetraleaf-math, -ref, -tables, -simd | `tetraleaf-tables/src/plane_wave/` rustdoc, `tools/fixtures/plane_wave_quadrature.sh` (moved from here) | `cargo test -p tetraleaf-spike-plane-wave --release -- --ignored --nocapture`; `cargo run --release -p tetraleaf-spike-plane-wave --example model`; `--example level` with `tools/sweep.sh` and `tools/run_node.sh` |
| `rotation-blocks` | Helmholtz CH0.1, S1: rotation blocks of large degree | tetraleaf-math | `tetraleaf-math`'s rustdoc, `tools/fixtures/gen_helmholtz_angular.py` (its method and `fixtures/reference.json`), `docs/CONVENTIONS.md` | `cargo test -p tetraleaf-spike-rotation-blocks --release -- --include-ignored` |
| `coaxial` | Helmholtz CH0.2, S2: the coaxial translation coefficients | – | `tetraleaf-math/src/coaxial/`, `tools/fixtures/gen_helmholtz_coaxial.py` (`tools/reference.py`, `fixtures/reference.json`), `docs/CONVENTIONS.md` | `cargo test -p tetraleaf-spike-coaxial --release -- --include-ignored` |
| `radial` | Helmholtz CH0.3, S3: the radial functions | – | `tetraleaf-math/src/radial.rs`, `tools/fixtures/gen_helmholtz_radial.py` (`tools/reference.py`, `fixtures/reference.json`) | `cargo test -p tetraleaf-spike-radial --release -- --include-ignored` |
| `pw-quadrature` | Helmholtz CH0.4, S4: the quadratures of the exponential M2L | tetraleaf-ref, -tables, num-complex, rayon (dev: `plane-wave`) | `tetraleaf-ref`'s generator (bit for bit against `examples/generated.rs`, by hand; `tetraleaf-ref/NOTES.md`), `tools/fixtures/helmholtz_pw_quadrature.sh` (FMM3D's source from `tools/fetch.sh`), `tetraleaf-tables`' rustdoc | `cargo test -p tetraleaf-spike-pw-quadrature`; `cargo run --release -p tetraleaf-spike-pw-quadrature --example generated` |
| `diagonal` | Helmholtz CH0.6, S6: the diagonal M2L's stability; rerun at CH4.0e and CH4.0i as the prototype; extended at CH4.3d1 with the scan of T's length (`src/lengths.rs`) | `truncation` | the proposal, the reports of CH4.0e, CH4.0i and CH4.3d1, `tools/helmholtz/tasks/ch4-0e-tables.py`, `tools/helmholtz/tasks/ch4-3d1-tables.py` | `cargo test -p tetraleaf-spike-diagonal --release -- --include-ignored`; examples `sweep`, `times`, `summary`, `lengths` |
| `truncation` | Helmholtz CH0.7, S7: the truncation degree in double-double | – | `tetraleaf-exec/src/helmholtz/degree.rs` and its test, `tetraleaf-validate`'s calibration, `tetraleaf-math/src/coaxial/` | `cargo test -p tetraleaf-spike-truncation`; `--example sweep` |
| `census` | Helmholtz CH0.8a, S8: the workload census, the leaf rule; CH0.8b, its final pass from the library's builder | tetraleaf-octree, tetraleaf-plan, -validate, -exec, -ref, -tables, mpi | `tetraleaf-validate`'s `helmholtz_workloads` (ported from here; **`tests/ported_workloads.rs` checks it**), `tetraleaf-exec/tests/helmholtz/leaf_rule.rs`, `tetraleaf-exec`'s rustdoc | `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-spike-census`; `--example census`, `--example final_pass` (MPI; on the M6 `HWLOC_COMPONENTS=-darwin`) |
| `fft-plans` | Helmholtz CH0.9, S9: per-box FFT plans of the φ step (FFTW through RLST 0.12, rustfft) against the product: bits per box, fingerprints across ranks, time per box | rlst (`fftw_system`), rustfft, mpi, rayon, tetraleaf-math, -ref, -tables (its own workspace and lock file) | the proposal (§6.7, D7), CHR.3 and CH4.6, `tools/helmholtz/tasks/ch0-9-tables.py` | from `spikes/fft-plans/`: `cargo test --release`; `run.sh <machine>` (the examples `record`, `times`, `fingerprints` under `mpirun -n 2`) |
| `fft-device` | Helmholtz CH0.5, S5: cubek-fft 0.3.1 against the φ transform written as a GEMM on the device, f64 (accuracy against double-double, time at the census's batches on locust's H100 and, until Helmholtz CHA.19, the CPU runtime) | CubeCL, cubek-fft, cubek-matmul, cubek-std, rayon, `truncation` (`Dd`) | the proposal (§6.7, D10), CH7.4, `tools/helmholtz/tasks/ch0-5-tables.py` | `cargo test -p tetraleaf-spike-fft-device --release` (the host references; `--features cuda -- --include-ignored` on locust for the device paths); `run.sh <out>` (the example `s5`: `cases`, `memory`, `accuracy`, `times`) |
