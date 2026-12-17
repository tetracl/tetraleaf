//! The reference workloads of the Helmholtz FMM (docs/design/helmholtz-fmm-proposal.md
//! §9.1, decision D12), in the root cube [0, 1]³, so D = 1 and kD is k.
//!
//! Ported from the census spike (`spikes/census/src/workloads.rs`, Helmholtz CH0.8a) in
//! Helmholtz CH3.0b, point for point: the same seed, margin and constructions, so the
//! census's trees are these workloads' trees.
//!
//! | ID | Points | N |
//! | --- | --- | --- |
//! | W1 | a sphere surface of diameter D, quasi-uniform (Fibonacci), ten per wavelength | ⌈100 (kD)²/(4π)⌉ ≈ 7.96 (kD)² |
//! | W1 at n | W1's sphere at a fixed N ([`Workload::W1n`]; Yukawa, Helmholtz CH2.1b) | `n` |
//! | W2 | W1 with the polar cap of half-angle 30° about +z at ten times the density | about 1.6 N(W1) |
//! | W2 at n | W2's sphere at a fixed n, the cap at r times the density ([`Workload::W2n`]; Yukawa, Helmholtz CH2.3d2) | about (1 + (r − 1) · 0.067) n |
//! | W3 | uniform random points in the cube | `n`; [`Workload::w3_resolved`] at ten per wavelength (the examples' `w3`; §9.1's W3 is 10⁶ points, `w3:1000000`) |
//! | W4 | a distribution of the Laplace gates ([`Distribution`]) | `n` |
//! | grid | a regular volume grid: the m³ cell centres of the root cube ([`Workload::Grid`]; review 2026-12-03, M26; Helmholtz CH9.1a2b1; the harness's own, not the census's) | m³ |
//!
//! Charges are not part of a workload yet. The module is MPI-free. [`Workload::from_name`] reads
//! the examples' `--workload` names.
//!
//! ```
//! use tetraleaf_validate::helmholtz_workloads::{Workload, w1_count};
//!
//! let points = Workload::W1.points(100.0);
//! assert_eq!(points.len(), w1_count(100.0));
//! assert_eq!(points.len(), 79_578);
//! ```

use std::f64::consts::PI;

use crate::SplitMix64;
use crate::fmm_accuracy::Distribution;

/// The margin that keeps every point strictly inside the root cube.
pub const MARGIN: f64 = 1e-9;

/// The seed of the random workloads (W3, W4).
pub const SEED: u64 = 0x5_8C0;

/// The polar cap of W2: half-angle 30° about +z.
pub const CAP_HALF_ANGLE: f64 = PI / 6.0;

/// The root cube [0, 1]³ as `[xmin, ymin, zmin, xmax, ymax, zmax]`, the domain of every
/// workload (D = 1).
pub const DOMAIN: [f64; 6] = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];

/// One reference workload.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Workload {
    /// W1: a sphere surface of diameter D, quasi-uniform (Fibonacci) at ten points per
    /// wavelength, N = ⌈100 (kD)²/(4π)⌉ ≈ 7.96 (kD)².
    W1,
    /// W1's sphere at `n` points, independent of kD (Helmholtz CH2.1b: Yukawa has no
    /// wavelength to set W1's N); at `n` = [`w1_count`]`(kd)` it is W1's points at kd.
    W1n {
        /// The number of points.
        n: usize,
    },
    /// W2: W1 with the polar cap of half-angle 30° at ten times the density.
    W2,
    /// W2's sphere at `n` points outside the cap and the cap at `refine` times their density,
    /// independent of kD (Helmholtz CH2.3d2: Yukawa has no wavelength to set W2's N, and a cap
    /// refined 100× stacks more levels under it); at `n` = [`w1_count`]`(kd)` and `refine` = 10 it
    /// is W2's points at kd.
    W2n {
        /// The points of the sphere at W1's density (those outside the cap are kept).
        n: usize,
        /// The cap's density over the rest's.
        refine: usize,
    },
    /// W3: uniform random points in the cube, `n` of them.
    W3 {
        /// The number of points.
        n: usize,
    },
    /// W4: a distribution of the Laplace gates (laplace-fmm-plan §8.2) at fixed `n`, with
    /// this module's seed.
    W4 {
        /// The distribution.
        distribution: Distribution,
        /// The number of points.
        n: usize,
    },
    /// A regular volume grid (Helmholtz CH9.1a2b1; review 2026-12-03, M26, and 2026-12-08, M33):
    /// the m³ cell centres ((i + ½)/m, (j + ½)/m, (k + ½)/m) of the root cube, x fastest, then y,
    /// then z; independent of kD. The interior of a lattice cancels more of the field than W1's
    /// sphere does. Not ported from the census spike.
    Grid {
        /// The points per side.
        m: usize,
    },
}

impl Workload {
    /// W3 at ten points per wavelength, 1000 per λ³: N = ⌈1000 (kD/2π)³⌉.
    pub fn w3_resolved(kd: f64) -> Self {
        Workload::W3 {
            n: (1000.0 * (kd / (2.0 * PI)).powi(3)).ceil() as usize,
        }
    }

    /// A short name, e.g. "W1", "W3 (N = 1000000)", "W4 plummer (N = 100000)".
    pub fn name(&self) -> String {
        match self {
            Workload::W1 => "W1".into(),
            Workload::W1n { n } => format!("W1 (N = {n})"),
            Workload::W2 => "W2".into(),
            Workload::W2n { n, refine: 10 } => format!("W2 (n = {n})"),
            Workload::W2n { n, refine } => format!("W2 (n = {n}, cap × {refine})"),
            Workload::W3 { n } => format!("W3 (N = {n})"),
            Workload::W4 { distribution, n } => format!("W4 {} (N = {n})", distribution.name()),
            Workload::Grid { m } => format!("grid (N = {})", m * m * m),
        }
    }

    /// The points at wavenumber `kd` (W1 and W2 depend on it; W1n, W2n, W3, W4 and the grid do
    /// not), each strictly inside [`DOMAIN`].
    pub fn points(&self, kd: f64) -> Vec<[f64; 3]> {
        match *self {
            Workload::W1 => Workload::W1n { n: w1_count(kd) }.points(kd),
            Workload::W1n { n } => fibonacci(n).into_iter().map(on_sphere).collect(),
            Workload::W2 => Workload::W2n {
                n: w1_count(kd),
                refine: 10,
            }
            .points(kd),
            Workload::W2n { n, refine } => {
                let cos_cap = CAP_HALF_ANGLE.cos();
                let outside = fibonacci(n).into_iter().filter(|p| p[2] <= cos_cap);
                let cap = fibonacci(refine * n).into_iter().filter(|p| p[2] > cos_cap);
                outside.chain(cap).map(on_sphere).collect()
            }
            Workload::W3 { n } => {
                let mut rng = SplitMix64::new(SEED);
                (0..n)
                    .map(|_| {
                        let mut p = [0.0; 3];
                        for c in &mut p {
                            *c = rng.range(MARGIN, 1.0 - MARGIN);
                        }
                        p
                    })
                    .collect()
            }
            Workload::W4 { distribution, n } => {
                let mut rng = SplitMix64::new(SEED);
                // [−1, 1]³ to the root cube.
                distribution
                    .points(&mut rng, n)
                    .into_iter()
                    .map(|p| p.map(|c| MARGIN + (1.0 - 2.0 * MARGIN) * 0.5 * (c + 1.0)))
                    .collect()
            }
            Workload::Grid { m } => {
                let centre = |i: usize| (i as f64 + 0.5) / m as f64;
                (0..m * m * m)
                    .map(|p| [centre(p % m), centre(p / m % m), centre(p / (m * m))])
                    .collect()
            }
        }
    }
}

impl Workload {
    /// The workload of an example's `--workload` name at kD (W1, W2 and W3 resolved depend on it):
    /// `w1`, `w2`, `w3` (resolved at ten points per wavelength, N = ⌈1000 (kD/2π)³⌉: 4.0·10⁶ at
    /// kD = 100, 5.0·10⁸ at kD = 500, not §9.1's W3 of 10⁶ points, which is `w3:1000000`; Helmholtz
    /// CHA.5d, review 2026-12-08, B32); `w1:<n>` ([`Workload::W1n`]),
    /// `w2:<n>` ([`Workload::W2n`], the cap at ten times the density) and `w2:<n>x<r>` (at r times),
    /// `w3:<n>`, `w4-<distribution>:<n>` ([`Distribution::from_name`]), `grid:<n>` with n = m³
    /// ([`Workload::Grid`], Helmholtz CH9.1a2b1); `None` for anything else, a count of 0, a grid's
    /// count that is no cube or a cap below the density of the rest (r < 1).
    pub fn from_name(name: &str, kd: f64) -> Option<Self> {
        let count = |n: &str| n.parse::<usize>().ok().filter(|&n| n > 0);
        match name.split_once(':') {
            None => match name {
                "w1" => Some(Workload::W1),
                "w2" => Some(Workload::W2),
                "w3" => Some(Workload::w3_resolved(kd)),
                _ => None,
            },
            Some(("w1", n)) => Some(Workload::W1n { n: count(n)? }),
            Some(("w2", spec)) => {
                let (n, refine) = match spec.split_once('x') {
                    None => (count(spec)?, 10),
                    Some((n, r)) => (count(n)?, count(r)?),
                };
                Some(Workload::W2n { n, refine })
            }
            Some(("w3", n)) => Some(Workload::W3 { n: count(n)? }),
            Some(("grid", n)) => {
                let n = count(n)?;
                let m = (n as f64).cbrt().round() as usize;
                (m.checked_pow(3) == Some(n)).then_some(Workload::Grid { m })
            }
            Some((w4, n)) => Some(Workload::W4 {
                distribution: Distribution::from_name(w4.strip_prefix("w4-")?)?,
                n: count(n)?,
            }),
        }
    }
}

/// N of W1: 100 points per λ² on a sphere of diameter 1, λ = 2π/kD.
pub fn w1_count(kd: f64) -> usize {
    (100.0 * kd * kd / (4.0 * PI)).ceil() as usize
}

/// `n` quasi-uniform points on the unit sphere (the Fibonacci lattice).
fn fibonacci(n: usize) -> Vec<[f64; 3]> {
    let golden = PI * (3.0 - 5f64.sqrt());
    (0..n)
        .map(|i| {
            let z = 1.0 - (2.0 * i as f64 + 1.0) / n as f64;
            let r = (1.0 - z * z).sqrt();
            let phi = golden * i as f64;
            [r * phi.cos(), r * phi.sin(), z]
        })
        .collect()
}

/// A point of the unit sphere on the sphere of diameter 1 − 2·MARGIN centred in the cube.
fn on_sphere(p: [f64; 3]) -> [f64; 3] {
    p.map(|c| 0.5 + (0.5 - MARGIN) * c)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn inside(points: &[[f64; 3]]) -> bool {
        points.iter().flatten().all(|&c| c > 0.0 && c < 1.0)
    }

    #[test]
    fn w1_has_ten_points_per_wavelength_on_its_sphere() {
        for kd in [1.0, 10.0, 100.0] {
            let points = Workload::W1.points(kd);
            assert_eq!(points.len(), w1_count(kd));
            assert!(inside(&points));
            for p in &points {
                let r = p.iter().map(|c| (c - 0.5) * (c - 0.5)).sum::<f64>().sqrt();
                assert!((r - (0.5 - MARGIN)).abs() < 1e-15, "radius {r}");
            }
        }
        // 7.96 (kD)²: 80 thousand at kD = 100, 2.0 million at 500 (§9.1).
        assert_eq!(w1_count(100.0), 79_578);
        assert_eq!(w1_count(500.0), 1_989_437);
    }

    /// W1n (CH2.1b) at W1's count is W1's points, and at any n does not depend on kD.
    #[test]
    fn w1n_is_w1s_sphere_at_a_fixed_count() {
        for kd in [1.0, 30.0] {
            let n = w1_count(kd);
            assert_eq!(Workload::W1n { n }.points(0.0), Workload::W1.points(kd));
        }
        let a = Workload::W1n { n: 5_000 }.points(0.0);
        assert_eq!(a.len(), 5_000);
        assert_eq!(a, Workload::W1n { n: 5_000 }.points(500.0));
        assert!(inside(&a));
    }

    #[test]
    fn w2_has_the_dense_cap() {
        let kd = 30.0;
        let w1 = w1_count(kd);
        let points = Workload::W2.points(kd);
        assert!(inside(&points));
        // The cap holds (1 − cos 30°)/2 of the sphere; at ten times the density the total is
        // (1 + 9 · 0.067) N(W1) ≈ 1.60 N(W1).
        let ratio = points.len() as f64 / w1 as f64;
        assert!((ratio - 1.603).abs() < 0.01, "N(W2)/N(W1) = {ratio}");
        let cos_cap = CAP_HALF_ANGLE.cos();
        let in_cap = points
            .iter()
            .filter(|p| (p[2] - 0.5) / (0.5 - MARGIN) > cos_cap)
            .count();
        let expected = 10.0 * w1 as f64 * (1.0 - cos_cap) / 2.0;
        assert!(
            (in_cap as f64 / expected - 1.0).abs() < 0.01,
            "{in_cap} cap points, expected about {expected}"
        );
    }

    /// W2n (CH2.3d2) at W1's count and refine 10 is W2's points; it does not depend on kD; at
    /// refine 100 the cap holds about 100 · 0.067 n points.
    #[test]
    fn w2n_is_w2s_sphere_at_a_fixed_count() {
        for kd in [1.0, 30.0] {
            let n = w1_count(kd);
            assert_eq!(
                Workload::W2n { n, refine: 10 }.points(0.0),
                Workload::W2.points(kd)
            );
        }
        let w = Workload::W2n {
            n: 20_000,
            refine: 100,
        };
        let points = w.points(0.0);
        assert_eq!(points, w.points(500.0));
        assert!(inside(&points));
        let cos_cap = CAP_HALF_ANGLE.cos();
        let in_cap = points
            .iter()
            .filter(|p| (p[2] - 0.5) / (0.5 - MARGIN) > cos_cap)
            .count();
        let expected = 100.0 * 20_000.0 * (1.0 - cos_cap) / 2.0;
        assert!(
            (in_cap as f64 / expected - 1.0).abs() < 0.01,
            "{in_cap} cap points, expected about {expected}"
        );
        let outside = points.len() - in_cap;
        let expected = 20_000.0 * (1.0 + cos_cap) / 2.0;
        assert!((outside as f64 / expected - 1.0).abs() < 0.01, "{outside}");
    }

    /// The examples' names (their four private parsers before CH2.3d2) and the new ones.
    #[test]
    fn workloads_by_name() {
        let kd = 30.0;
        let w4 = |distribution, n| Some(Workload::W4 { distribution, n });
        assert_eq!(Workload::from_name("w1", kd), Some(Workload::W1));
        assert_eq!(Workload::from_name("w2", kd), Some(Workload::W2));
        assert_eq!(
            Workload::from_name("w3", kd),
            Some(Workload::w3_resolved(kd))
        );
        assert_eq!(
            Workload::from_name("w1:5000", kd),
            Some(Workload::W1n { n: 5000 })
        );
        assert_eq!(
            Workload::from_name("w3:100000", kd),
            Some(Workload::W3 { n: 100_000 })
        );
        assert_eq!(
            Workload::from_name("w4-plummer:1000", kd),
            w4(Distribution::Plummer, 1000)
        );
        assert_eq!(
            Workload::from_name("w4-clusters:7", kd),
            w4(Distribution::Clusters, 7)
        );
        assert_eq!(
            Workload::from_name("w2:100000", kd),
            Some(Workload::W2n {
                n: 100_000,
                refine: 10
            })
        );
        assert_eq!(
            Workload::from_name("w2:30000x100", kd),
            Some(Workload::W2n {
                n: 30_000,
                refine: 100
            })
        );
        for bad in [
            "w5",
            "w1:0",
            "w1:",
            "w1:x",
            "w2:0",
            "w2:10x0",
            "w2:x10",
            "w2:10x",
            "w3:-1",
            "w4:9",
            "w4-cubes:9",
            "",
            "w1:5:5",
        ] {
            assert_eq!(Workload::from_name(bad, kd), None, "{bad}");
        }
    }

    /// The volume grid (Helmholtz CH9.1a2b1): m³ cell centres, x fastest, named by its count.
    #[test]
    fn the_grid_is_the_cell_centres() {
        assert_eq!(
            Workload::from_name("grid:1000000", 30.0),
            Some(Workload::Grid { m: 100 })
        );
        assert_eq!(
            Workload::from_name("grid:1", 30.0),
            Some(Workload::Grid { m: 1 })
        );
        let huge = format!("grid:{}", usize::MAX);
        for bad in [
            "grid:999",
            "grid:0",
            "grid:x",
            "grid:",
            "grid",
            huge.as_str(),
        ] {
            assert_eq!(Workload::from_name(bad, 30.0), None, "{bad}");
        }
        let grid = Workload::Grid { m: 3 };
        let points = grid.points(500.0);
        assert_eq!(points, grid.points(1.0), "independent of kD");
        assert_eq!(points.len(), 27);
        assert!(inside(&points));
        let c = |i: usize| (i as f64 + 0.5) / 3.0;
        for k in 0..3 {
            for j in 0..3 {
                for i in 0..3 {
                    assert_eq!(points[i + 3 * (j + 3 * k)], [c(i), c(j), c(k)]);
                }
            }
        }
        assert_eq!(grid.name(), "grid (N = 27)");
        assert_eq!(Workload::Grid { m: 100 }.name(), "grid (N = 1000000)");
    }

    #[test]
    fn w3_is_uniform_and_seeded() {
        let a = Workload::W3 { n: 10_000 }.points(500.0);
        let b = Workload::W3 { n: 10_000 }.points(1.0);
        assert_eq!(a, b, "W3 does not depend on kD and is seeded");
        assert!(inside(&a));
        let mean: [f64; 3] = core::array::from_fn(|k| a.iter().map(|p| p[k]).sum::<f64>() / 1e4);
        for m in mean {
            assert!((m - 0.5).abs() < 0.01, "mean {m}");
        }
        // 4.0 million at kD = 100 (§9.1).
        assert_eq!(Workload::w3_resolved(100.0), Workload::W3 { n: 4_031_442 });
    }

    #[test]
    fn w4_maps_each_distribution_into_the_cube() {
        for distribution in [
            Distribution::Cube,
            Distribution::Sphere,
            Distribution::Plummer,
            Distribution::Clusters,
        ] {
            let workload = Workload::W4 {
                distribution,
                n: 2_000,
            };
            let points = workload.points(1.0);
            assert_eq!(points.len(), 2_000);
            assert!(inside(&points), "{}", workload.name());
            assert_eq!(points, workload.points(1.0), "seeded");
        }
    }

    #[test]
    fn names() {
        assert_eq!(Workload::W1.name(), "W1");
        assert_eq!(Workload::W1n { n: 9 }.name(), "W1 (N = 9)");
        assert_eq!(Workload::W3 { n: 7 }.name(), "W3 (N = 7)");
        assert_eq!(Workload::W2n { n: 9, refine: 10 }.name(), "W2 (n = 9)");
        assert_eq!(
            Workload::W2n { n: 9, refine: 100 }.name(),
            "W2 (n = 9, cap × 100)"
        );
        let w4 = Workload::W4 {
            distribution: Distribution::Plummer,
            n: 100_000,
        };
        assert_eq!(w4.name(), "W4 plummer (N = 100000)");
    }
}
