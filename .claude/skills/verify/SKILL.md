---
name: verify
description: Runs the checks for the current branch of the tetraleaf workspace, chosen by what it changed - format, Clippy, tests, docs, the MPI tests at 2 and 4 ranks, crate-specific and machine checks, and the Laplace protection of the Helmholtz proposal's constraint 1 - and reports exactly what ran. Use before calling any task done, and from /next-task.
---

# Verify

Runs what root `CLAUDE.md` ("Checks", "MPI") requires for the change and reports each
command with its result. An unrun check is never reported as passing.

## 1. What changed

`git diff --name-only main...HEAD` and the uncommitted files give the crates touched. If a
task is in progress, read its plan (`docs/helmholtz/tasks/<ID>.md`): "Checks" and "Machine
runs" add to what follows.

## 2. Always

```sh
cargo fmt --all -- --check
cargo clippy -- -D warnings
cargo clippy --examples -- -D warnings
cargo doc --no-deps
cargo clippy --workspace --all-targets -- -D warnings
export CARGO_PROFILE_DEV_OPT_LEVEL=1 CARGO_TARGET_DIR=target/opt1   # the tests as CI runs them
RUST_MIN_STACK=8388608 cargo test
RUST_MIN_STACK=8388608 cargo test --workspace
```

The tests run at opt-level 1, in a target directory of their own so that the opt-level 0
build of Clippy and the docs is kept (root `CLAUDE.md`, "Checks"; since the H6 gate). The
dev profile's debug assertions and overflow checks stay on and no float result changes, so
every test means what it does at opt-level 0, 2–20 times faster: at opt-level 0
`helmholtz_fmm`'s one-rank run had grown to 715 s on a loaded M6 by CH6.1h (CI: 54 s and
103 s at 2 and 4 ranks). The MPI script below takes the same two variables. The opt-level 0
run is kept only for the debug-time check of section 3. The tests of MPI crates need a
working MPI. This `cargo test --workspace` is the one-rank run of the five Helmholtz FMM
executables (`helmholtz_fmm`, `helmholtz_m2l`, `helmholtz_near`, `helmholtz_yukawa`,
`helmholtz_node`): CI skips it since 2026-12-12 and runs them at 2 and 4 ranks only.

## 3. By what changed

- **tetraleaf-simd**: `cargo clippy -p tetraleaf-simd --all-targets -- -D warnings`,
  `cargo test -p tetraleaf-simd -- --show-output`,
  `cargo test -p tetraleaf-simd --release -- --ignored --show-output`, and the other
  architecture: `cargo clippy -p tetraleaf-simd --all-targets --target <other> -- -D warnings`
  (`x86_64-apple-darwin` on Apple silicon).
- **tetraleaf-kernels**: the commands of root `CLAUDE.md` (Clippy with `metal` and with
  `cuda`, the host-side tests; the Metal tests by hand outside the sandbox), and the device
  check below.
- **Device check** (Helmholtz CHA.19: since the CubeCL CPU runtime went, no CI job runs device
  code; this check replaces what CI ran on it). For a branch that changes `tetraleaf-kernels`,
  the device code of `tetraleaf-exec` (`src/device*`, `src/helmholtz/device/`, `src/tune.rs`,
  `tests/device*`, `tests/operator/device_*`, `tests/helmholtz_device.rs`, `tests/mpi_exec/device.rs`),
  `tetraleaf-validate`'s `gpu` code, or a CubeCL pin, run on dps31 (correctness only; check
  `uptime` and `nvidia-smi` first; on locust when dps31 is down, through the slot ledger), after
  `tools/dps31/sync.sh`, each as `tools/dps31/remote.sh '<command>'`:

  ```sh
  cargo test -p tetraleaf-kernels --release --features cuda -- --include-ignored --show-output
  RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release
  RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release -- --ignored
  export CARGO_PROFILE_DEV_OPT_LEVEL=1 CARGO_PROFILE_DEV_DEBUG=line-tables-only CARGO_TARGET_DIR=target/opt1 RUN_TIMEOUT=900
  MPI_TESTS_ONLY="helmholtz_device mpi_exec" MPI_TESTS_FEATURES=cuda .github/scripts/run-mpi-tests.sh build target/opt1/mpi-cuda.txt
  .github/scripts/run-mpi-tests.sh run target/opt1/mpi-cuda.txt 2 4
  ```

  and Metal's on the development Mac outside the sandbox
  (`cargo test -p tetraleaf-kernels --release --features metal -- --ignored --show-output`,
  `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features metal --release -- --ignored`).
  (`helmholtz_device` at one rank inside the second command.) The PR's checks name each command, the machine and the result; a device check not run is said
  to be not run, never passed. A change on Laplace's device path also compares its outputs with
  `main`'s (`tools/helmholtz/tasks/cha-6a-bits.sh`, `BACKEND=cuda` on dps31, `BACKEND=metal` on the Mac).
- **tetraleaf-octree, tetraleaf-plan, tetraleaf-exec, or code they call**:
  `.github/scripts/run-mpi-tests.sh build <list>`, then `run <list> 2 4`, with section 2's
  `CARGO_PROFILE_DEV_OPT_LEVEL=1` and `CARGO_TARGET_DIR` (as CI's `run-tests-mpi`), on macOS with
  `MPIRUN_FLAGS="--mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0"`, under an
  external timeout. For distributed changes also 8 ranks by hand.
- **Debug test time**: for each test executable the change adds to, time its one-rank
  debug run at opt-level 0 (unset `CARGO_PROFILE_DEV_OPT_LEVEL`, the default target
  directory: the tests' `cfg!(debug_assertions)` budgets are set there, and tetraleaf-exec's
  `cfg(tetraleaf_unoptimized)` selections and budgets (CHA.16, CHA.21), each naming the cases it leaves out) and report it
  beside the figure the crate's `CLAUDE.md` records, with the machine's load. Flag a run
  above the crate's budget (tetraleaf-exec: the debug run under a minute) or one that grew
  by more than about 20 %.
- **Spikes**: their own tests, run from `spikes/` (their own workspace since CHA.1,
  `spikes/README.md`; no root command builds them), reported apart.
- **Manifests or pins**: `cargo tree -e normal` on the default members lists no `fftw-sys`;
  `cargo deny check licenses` once CI has it; `cargo check --workspace --all-targets`.

## 4. Laplace protection (proposal §2, constraint 1)

If the change touches code Laplace runs (`tetraleaf-exec`'s Laplace operator or the shared
drivers, `tetraleaf-tables`, `tetraleaf-simd`, `tetraleaf-math` as Laplace uses it, `tetraleaf-octree`,
`tetraleaf-plan`, the Laplace kernels of `tetraleaf-kernels`) or a dependency pin:
- the Laplace fixtures and the bit-identity tests across threads, overlap and ranks
  (`mpi_exec`, `mpi_threading`, `invariance` through the MPI script at 2 and 4 ranks); where
  they do not cover the changed path, Laplace's outputs on `main` and on the branch with the
  same settings, compared bit for bit;
- Laplace's benchmarks within noise as D9 defines it (`docs/helmholtz/roadmap.md`), against
  `main` on the M6, locust and Kathleen (D9, amended 2026-10-31): `tools/bench/run.sh` (on locust through
  `tools/gh200/remote.sh`) and Kathleen's jobs. These are machine runs: pending, with their
  commands, until they have run.

## 5. Machines

What the plan names: on locust `tools/gh200/sync.sh`, then the checks above that are not
Metal through `tools/gh200/remote.sh '<command>'`; on Kathleen `tools/kathleen/sync.sh`,
then `tools/kathleen/submit.sh check.sbatch`, `mpi.sbatch 1 2 4 8`, and
`correctness.sbatch` for structural changes (never on the login node, never more nodes than
`tools/kathleen/README.md` allows); Metal on the M6 outside the sandbox.

## 6. Report

A table: command | where | result (passed; failed, with the first error; not run, and why).
Fix failures and run again. Never weaken, skip or delete a test to get green; if a test
seems wrong, explain why and ask.
