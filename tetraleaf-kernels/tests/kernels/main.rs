//! Tests of `tetraleaf-kernels` on every backend compiled in: one executable, so the
//! CubeCL runtimes link once and each kernel compiles once per backend and process.
//!
//! - No feature: the host-side tests only (`capability`), in seconds.
//! - `--features metal`: the runtime tests on Metal in f32, `#[ignore]`d, run by hand
//!   outside the macOS sandbox with `-- --ignored`.
//! - `--features cuda`: the runtime tests on CUDA in f32 and f64, `#[ignore]`d, run by hand
//!   on locust's H100, or on dps31 for correctness, with `-- --include-ignored`
//!   (tetraleaf-kernels/CLAUDE.md, "CUDA (Phase 4S)").
//!
//! The CubeCL CPU runtime (`--features cpu`) ran every runtime test until Helmholtz CHA.19
//! removed it.
//!
//! Every runtime test prints the device it ran on and a closing line "backends run:
//! …; not run: …"; run with `--show-output` to see them.

mod common;

mod capability;
mod leaf;
mod movement;
mod p2p;
mod properties;
mod round_trip;
mod translate;
mod views;
