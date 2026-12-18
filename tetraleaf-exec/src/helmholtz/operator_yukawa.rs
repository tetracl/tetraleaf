//! Auto's exponential M2L on Yukawa by a cost model (Helmholtz CH2.1d3b; the operator module
//! documentation, "Yukawa"; docs/helmholtz/tasks/CH2.1d3b.md).
//!
//! On Yukawa the waves' cost turns on the quadrature's wave count, which damping cuts (a level
//! at κ_l = 25i needs 4 waves per direction where an undamped one needs about 1,200–2,900), and
//! on the raised degree p_w that the level's tolerance gives them, so no degree threshold
//! separates the levels where they win (CH2.1d3a measured them at 0.06–14× Rotation's level
//! time). [`HelmholtzM2l::Auto`] on Yukawa therefore keeps a candidate level's waves where
//! [`YukawaM2lCosts`] of the machine class puts the waves' level below the level of the M2L that
//! Yukawa's Batched rule (Helmholtz CH2.1d3a) gives it, each modelled on the level's V lists
//! summed over the ranks ([`YukawaLevelShape`]): a function of k, the levels' widths and
//! degrees, ε, the machine class and the global tree (proposal §2, constraint 9).

use super::HelmholtzM2l;
use crate::helmholtz::machine::Machine;

/// The number of constants of [`YukawaM2lCosts`] ([`YukawaM2lCosts::to_array`]).
pub const YUKAWA_M2L_COST_CONSTANTS: usize = 10;

/// The cost model of the M2L on Yukawa's levels for one machine class (Helmholtz CH2.1d3b), in
/// thread-nanoseconds of a whole level call (its wall time × the threads, as
/// [`DiagonalCosts`](super::DiagonalCosts)), at degree p with q = p + 1, on a level of t boxes
/// with a V row, P V pairs and m̂ columns per table read
/// ([`LevelShape::batched_columns`](super::LevelShape::batched_columns)); fitted on the FMM's
/// per-level times (tetraleaf-validate/results/helmholtz-ch2-1d3b.md):
///
/// - the waves at their degree p_w with W waves per direction (`Quadrature::wave_count`):
///   t (a q³ + b W q) + c P W;
/// - Rotation: t a q² + P (b + c q³);
/// - Batched (fused): q⁴ (P (a + b / max(m̂, ½)) + c t + 316 d).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct YukawaM2lCosts {
    /// The waves, [a, b, c].
    pub waves: [f64; 3],
    /// Rotation, [a, b, c].
    pub rotation: [f64; 3],
    /// Batched, [a, b, c, d].
    pub batched: [f64; 4],
}

/// A level's V lists as [`YukawaM2lCosts`] reads them: summed over the ranks, so the same on
/// every rank and at every rank count.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct YukawaLevelShape {
    /// The boxes with a V row ([`DiagonalShape::targets`](super::DiagonalShape::targets)).
    pub targets: u64,
    /// The V pairs.
    pub pairs: u64,
    /// The columns per table read of Batched's blocks
    /// ([`LevelShape::batched_columns`](super::LevelShape::batched_columns)).
    pub columns: f64,
}

impl YukawaM2lCosts {
    /// The waves' level at degree `p_w` with `waves` waves per direction.
    pub fn waves_level(&self, p_w: usize, waves: usize, shape: &YukawaLevelShape) -> f64 {
        let q = (p_w + 1) as f64;
        let w = waves as f64;
        let [a, b, c] = self.waves;
        shape.targets as f64 * (a * q * q * q + b * w * q) + c * shape.pairs as f64 * w
    }

    /// Rotation's level at degree `p`.
    pub fn rotation_level(&self, p: usize, shape: &YukawaLevelShape) -> f64 {
        let q = (p + 1) as f64;
        let [a, b, c] = self.rotation;
        shape.targets as f64 * a * q * q + shape.pairs as f64 * (b + c * q * q * q)
    }

    /// Batched's level at degree `p`.
    pub fn batched_level(&self, p: usize, shape: &YukawaLevelShape) -> f64 {
        let q = (p + 1) as f64;
        let [a, b, c, d] = self.batched;
        q.powi(4)
            * (shape.pairs as f64 * (a + b / shape.columns.max(0.5))
                + c * shape.targets as f64
                + d * tetraleaf_plan::lists::NOFFSETS as f64)
    }

    /// The constants in order (waves, Rotation, Batched), for an agreement over ranks.
    pub fn to_array(&self) -> [f64; YUKAWA_M2L_COST_CONSTANTS] {
        let [w0, w1, w2] = self.waves;
        let [r0, r1, r2] = self.rotation;
        let [b0, b1, b2, b3] = self.batched;
        [w0, w1, w2, r0, r1, r2, b0, b1, b2, b3]
    }

    /// The inverse of [`to_array`](Self::to_array).
    pub fn from_array(c: [f64; YUKAWA_M2L_COST_CONSTANTS]) -> Self {
        Self {
            waves: [c[0], c[1], c[2]],
            rotation: [c[3], c[4], c[5]],
            batched: [c[6], c[7], c[8], c[9]],
        }
    }
}

/// [`YukawaM2lCosts`] of AVX-512 (measured on Kathleen, Xeon Gold 6248, one rank × 40 threads,
/// with Batched's column kernel on AVX-512).
pub const YUKAWA_M2L_COSTS_AVX512: YukawaM2lCosts = YukawaM2lCosts {
    waves: [12.13, 39.98, 2.673],
    rotation: [426.9, 1257.0, 4.391],
    batched: [0.1277, 0.7409, 1.885, 1.439],
};

/// [`YukawaM2lCosts`] of AVX2 (measured on Kathleen as AVX-512's, Batched's column kernel on
/// AVX2).
pub const YUKAWA_M2L_COSTS_AVX2: YukawaM2lCosts = YukawaM2lCosts {
    waves: [12.54, 39.27, 2.784],
    rotation: [441.5, 1117.0, 4.347],
    batched: [0.1775, 0.6561, 3.064, 1.289],
};

/// [`YukawaM2lCosts`] of NEON (measured on locust, Neoverse-V2, one rank × 72 threads; the M6
/// and the scalar kernel take them unmeasured).
pub const YUKAWA_M2L_COSTS_NEON: YukawaM2lCosts = YukawaM2lCosts {
    waves: [3.901, 8.973, 1.182],
    rotation: [276.4, 266.1, 1.401],
    batched: [0.07909, 0.264, 3.354, 1.056],
};

/// The [`YukawaM2lCosts`] of the machine class of `isa` (the column kernel's): AVX-512's,
/// AVX2's, NEON's for NEON and the scalar kernel (`helmholtz/machine.rs`, Helmholtz CHA.13).
pub fn yukawa_m2l_costs(machine: impl Into<Machine>) -> YukawaM2lCosts {
    crate::helmholtz::machine::MachineClass::of(machine)
        .constants()
        .yukawa_m2l
}

/// One candidate level's choice under [`HelmholtzM2l::Auto`] on Yukawa (Helmholtz CH2.1d3b):
/// the model's waves at their degree against the M2L Yukawa's Batched rule gives the level at
/// the degree given.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct YukawaWaveChoice {
    /// The waves per direction of the level's quadrature (`Quadrature::wave_count`).
    pub waves: usize,
    /// The waves' degree p_w (raised where the level's tolerance raises it).
    pub degree: usize,
    /// The model's waves level.
    pub waves_cost: f64,
    /// The M2L the level runs without the waves, at the degree given: Batched or Rotation.
    pub other: HelmholtzM2l,
    /// The model's level of `other`.
    pub other_cost: f64,
    /// Whether the level keeps the waves: it has V pairs and the waves cost at most `other`.
    pub taken: bool,
}

/// The choice of a candidate level of degree `p` (the degree given), whose waves run at `p_w`
/// with `waves` waves per direction, where Yukawa's Batched rule gives it Batched (`batched`)
/// or Rotation: the waves where the level has V pairs and the model's waves cost at most the
/// other's (ties to the waves, as [`wave_level_choice`](super::wave_level_choice)'s); a level
/// without V pairs runs no M2L, so it takes no waves and no raised degree. A function of its
/// arguments alone (constraint 9).
pub fn yukawa_wave_choice(
    costs: &YukawaM2lCosts,
    p: usize,
    p_w: usize,
    waves: usize,
    batched: bool,
    shape: &YukawaLevelShape,
) -> YukawaWaveChoice {
    let waves_cost = costs.waves_level(p_w, waves, shape);
    let (other, other_cost) = if batched {
        (HelmholtzM2l::Batched, costs.batched_level(p, shape))
    } else {
        (HelmholtzM2l::Rotation, costs.rotation_level(p, shape))
    };
    YukawaWaveChoice {
        waves,
        degree: p_w,
        waves_cost,
        other,
        other_cost,
        taken: shape.pairs > 0 && waves_cost <= other_cost,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tetraleaf_simd::Isa;

    fn shape() -> YukawaLevelShape {
        YukawaLevelShape {
            targets: 512,
            pairs: 53_352,
            columns: 21.1,
        }
    }

    /// The three levels by hand from the formulas, at one set of constants.
    #[test]
    fn the_levels_by_hand() {
        let costs = YukawaM2lCosts {
            waves: [1.0, 2.0, 3.0],
            rotation: [4.0, 5.0, 6.0],
            batched: [7.0, 8.0, 9.0, 10.0],
        };
        let s = shape();
        let (t, pairs) = (512.0, 53_352.0);
        let q: f64 = 29.0;
        let w = 1204.0;
        let waves = t * (q.powi(3) + 2.0 * w * q) + 3.0 * pairs * w;
        assert_eq!(costs.waves_level(28, 1204, &s), waves);
        let q: f64 = 15.0;
        assert_eq!(
            costs.rotation_level(14, &s),
            t * 4.0 * q * q + pairs * (5.0 + 6.0 * q.powi(3))
        );
        assert_eq!(
            costs.batched_level(14, &s),
            q.powi(4) * (pairs * (7.0 + 8.0 / 21.1) + 9.0 * t + 10.0 * 316.0)
        );
        // m̂ below ½ reads ½.
        let sparse = YukawaLevelShape { columns: 0.1, ..s };
        assert_eq!(
            costs.batched_level(14, &sparse),
            q.powi(4) * (pairs * (7.0 + 16.0) + 9.0 * t + 10.0 * 316.0)
        );
        assert_eq!(YukawaM2lCosts::from_array(costs.to_array()), costs);
    }

    /// The choice: monotone in the wave count, the other M2L by `batched`, ties to the waves,
    /// none without V pairs.
    #[test]
    fn the_choice_by_the_model() {
        for isa in [Isa::Avx512, Isa::Avx2, Isa::Neon, Isa::Scalar] {
            let costs = yukawa_m2l_costs(isa);
            let s = shape();
            // Strongly damped (4 waves) beats Rotation at p = 20; undamped (2,900) at p_w = 32
            // against p = 14 does not.
            let damped = yukawa_wave_choice(&costs, 20, 32, 4, false, &s);
            assert!(damped.taken, "{isa:?}: {damped:?}");
            assert_eq!(damped.other, HelmholtzM2l::Rotation);
            let undamped = yukawa_wave_choice(&costs, 14, 32, 2900, true, &s);
            assert!(!undamped.taken, "{isa:?}: {undamped:?}");
            assert_eq!(undamped.other, HelmholtzM2l::Batched);
            let mut last = 0.0;
            for waves in [0, 1, 10, 100, 1000, 3000] {
                let c = yukawa_wave_choice(&costs, 14, 28, waves, false, &s);
                assert!(c.waves_cost > last || waves == 0);
                last = c.waves_cost;
            }
            let empty = YukawaLevelShape {
                targets: 0,
                pairs: 0,
                columns: 0.0,
            };
            assert!(!yukawa_wave_choice(&costs, 14, 28, 4, false, &empty).taken);
        }
        let tie = YukawaM2lCosts {
            waves: [0.0; 3],
            rotation: [0.0; 3],
            batched: [0.0; 4],
        };
        assert!(yukawa_wave_choice(&tie, 14, 28, 1000, false, &shape()).taken);
        assert_eq!(yukawa_m2l_costs(Isa::Scalar), YUKAWA_M2L_COSTS_NEON);
    }
}
