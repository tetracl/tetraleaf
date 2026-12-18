//! # `tetraleaf-test-support`
//!
//! The scaffolding that the tests of the tetraleaf crates share (Helmholtz CHA.4): a
//! seeded generator, two point sets drawn from it and a relative error norm. The crate
//! has no dependencies, so every crate of the workspace may dev-depend on it, the crates
//! below tetraleaf-validate included.
//!
//! Every value here is fixed by its seed and by the order of the calls, and tests
//! compare against values drawn from it, so the draws never change (`CLAUDE.md`).
//!
//! ## Contents
//!
//! - [`SplitMix64`]: a small seeded generator (Steele, Lea and Flood, 2014), so no `rand`
//!   dependency; tetraleaf-validate re-exports it as `tetraleaf_validate::SplitMix64`.
//! - [`points`]: uniform points in a cube and the truncated Plummer sphere;
//!   tetraleaf-validate's `points` re-exports them.
//! - [`relative_l2`]: the relative L2 difference of two vectors.
//!
//! ```
//! use tetraleaf_test_support::{SplitMix64, points, relative_l2};
//!
//! let mut rng = SplitMix64::new(3);
//! let a = points::cube(&mut rng, 10, [0.0; 3], 1.0);
//! let b: Vec<f64> = a.iter().map(|x| x[0]).collect();
//! assert_eq!(relative_l2(&b, &b), 0.0);
//! ```

mod norms;
pub mod points;
mod rng;

pub use norms::relative_l2;
pub use rng::SplitMix64;
