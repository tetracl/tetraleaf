//! Phase 4 T3 spike: device arithmetic per CubeCL backend (docs/phase4/T3-device-arithmetic.md).
//! See REPORT.md. Its CPU-shaped P2P (`cpu_p2p`) and the smoke test on the CubeCL CPU runtime
//! were removed with that runtime in Helmholtz CHA.19.

pub mod backend;
pub mod compiler;
pub mod dipoles;
pub mod domain;
pub mod geometry;
pub mod leafops;
pub mod p2p;
pub mod pairs;
pub mod primitives;
pub mod real;
