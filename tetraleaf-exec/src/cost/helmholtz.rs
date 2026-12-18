//! The near rules' cost models of the Helmholtz FMM (Helmholtz CH4.0d2, CH4.0d3; Yukawa's
//! CH2.1d3c1): the constants of [`VNear::CostModel`](crate::helmholtz::VNear::CostModel) and
//! [`WxNear::CostModel`](crate::helmholtz::WxNear::CostModel) per machine class and kind of k ([`VCosts`],
//! [`WxCosts`]), and the crossovers that
//! [`HelmholtzFmmBuilder::build`](crate::helmholtz::HelmholtzFmmBuilder::build) derives from them: per V
//! pair ([`v_crossover`]), after the plan ([`v_after_plan_crossover`], Helmholtz CH4.3b2b), per
//! box on a raised level ([`raised_crossover`], CH4.3b2d; [`yukawa_raised_crossover`],
//! CH2.1d3c2) and for the W and X pairs ([`wx_crossovers`]). Moved out of the `fmm` module at
//! Helmholtz CHA.7a1 (review 2026-12-03, C12), unchanged, and beside Laplace's cost model at
//! CHA.7d1 (review 2026-12-03, L10); every public item is re-exported from
//! [`helmholtz::fmm`](crate::helmholtz::fmm) and [`helmholtz`](crate::helmholtz).
//!
//! Since Helmholtz CHA.7d2 also the cost model of a rank's compute per level and kind
//! ([`HelmholtzCosts`], [`LevelCosts`]; review 2026-12-03, L10), and since CHA.7e2 the weights of
//! the work-weighted cut by it ([`block_weights`]). Since Helmholtz CH9.0c2b dipole sources scale
//! the P2P, P2M and P2L prices of all three ([`DipolePrices`]).

use tetraleaf_octree::{MortonKey, morton};
use tetraleaf_plan::plan::Plan;
use tetraleaf_tables::helmholtz::plane_wave::Precision;

use super::{LevelCounts, visit_rows};
use crate::fmm::OperatorKind;
use crate::helmholtz::machine::{Machine, MachineClass};
use crate::helmholtz::{
    DiagonalCosts, DiagonalShape, HelmholtzM2l, LeafVShape, WavenumberKind, YukawaM2lCosts,
};
use crate::operator::SourceType;

/// The constants of [`VNear::CostModel`] for one machine class (Helmholtz CH4.0d2), in
/// thread-nanoseconds: the P2P's per interaction (complex charges with gradients, f64), and
/// per V pair Rotation's a + b (p + 1)³, Batched's (also Dense's and Classes') b (p + 1)⁴ and
/// the exponential M2L's b (p_w + 1)² at the degree its level runs. Fitted from the P2P and
/// M2L times per level that the converted pairs added and saved
/// (tetraleaf-validate/results/helmholtz-ch4-0d2.md); the waves' constant from levels whose pairs
/// all converted, where the level's waves go too. Without gradients the P2P is charged its
/// potential share (Helmholtz CH2.1d3c1: a field, Yukawa's measured apart).
///
/// [`VNear::CostModel`]: crate::helmholtz::VNear::CostModel
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VCosts {
    /// The P2P per interaction, with gradients.
    pub p2p: f64,
    /// The share of [`p2p`](Self::p2p) a P2P interaction takes without gradients
    /// ([`V_P2P_POTENTIAL_SHARE`] on the complex path).
    pub p2p_potential_share: f64,
    /// Rotation per pair, [a, b] of a + b (p + 1)³.
    pub rotation: [f64; 2],
    /// Batched per pair, b of b (p + 1)⁴.
    pub batched: f64,
    /// The exponential M2L per pair, b of b (p_w + 1)².
    pub plane_wave: f64,
}

/// [`VCosts`] of x86 (AVX-512 and AVX2; measured on a Xeon Gold 6248 node, one rank ×
/// 40 threads, at Helmholtz CH4.0d2).
pub const V_COSTS_X86: VCosts = VCosts {
    p2p: 6.5,
    p2p_potential_share: V_P2P_POTENTIAL_SHARE,
    rotation: [800.0, 6.0],
    batched: 0.25,
    plane_wave: 30.0,
};

/// [`VCosts`] of NEON (measured on a Neoverse-V2 node, one rank × 72 threads, at Helmholtz
/// CH4.0d2; other NEON machines take them unmeasured).
pub const V_COSTS_NEON: VCosts = VCosts {
    p2p: 14.0,
    p2p_potential_share: V_P2P_POTENTIAL_SHARE,
    rotation: [600.0, 2.5],
    batched: 0.07,
    plane_wave: 6.0,
};

/// The cost model of the W and X pairs' near rule for one machine class (Helmholtz CH4.0d3,
/// [`WxNear::CostModel`]), in thread-nanoseconds: an M2P per target point and a P2L per
/// source point, each a + b (p + 1)² at the degree p of the finer leaf's level, complex
/// charges with gradients in f64 (the P2P per interaction is [`VCosts::p2p`], CH4.0d2's: the
/// calibration of these constants measured 6.9 and 16.6 ns, so the crossovers lie 6 % and 18 %
/// above its own P2P's on x86 and NEON; the rule's gain was measured with them). The fits
/// overestimate M2P at p = 11, a level of few rows (about 1.9×; the report's §2).
///
/// [`WxNear::CostModel`]: crate::helmholtz::WxNear::CostModel
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WxCosts {
    /// M2P per target point, [a, b].
    pub m2p: [f64; 2],
    /// P2L per source point, [a, b].
    pub p2l: [f64; 2],
}

/// [`WxCosts`] of x86 (AVX-512 and AVX2; measured on a Xeon Gold 6248 node, one rank ×
/// 40 threads, P2L at p = 7, 15 and 32, M2P also at 11: tetraleaf-validate/results/helmholtz-ch4-0d3.md).
pub const WX_COSTS_X86: WxCosts = WxCosts {
    m2p: [274.0, 26.4],
    p2l: [339.0, 7.85],
};

/// [`WxCosts`] of NEON (measured on a Neoverse-V2 node, one rank × 72 threads, P2L at p = 7,
/// 15 and 32, M2P also at 11: tetraleaf-validate/results/helmholtz-ch4-0d3.md; the fitted M2P
/// constant term, −87 ns, set to 0; other NEON machines take them unmeasured).
pub const WX_COSTS_NEON: WxCosts = WxCosts {
    m2p: [0.0, 20.2],
    p2l: [129.0, 5.67],
};

/// The [`WxCosts`] of the machine class of `isa` (NEON's for NEON, x86's for AVX-512, AVX2 and the
/// scalar kernel; the class tables of `helmholtz/machine.rs`, Helmholtz CHA.13).
pub fn wx_costs(machine: impl Into<Machine>) -> WxCosts {
    MachineClass::of(machine).constants().wx
}

/// The crossovers [W, X] of a level of degree `p` (Helmholtz CH4.0d3, [`WxNear::CostModel`]):
/// an M2P per target point over the P2P per interaction, in the W leaf's source points, and a
/// P2L per source point over it, in the X leaf's target points. Every constant was measured
/// with gradients; without them the crossovers are not corrected (unmeasured).
///
/// [`WxNear::CostModel`]: crate::helmholtz::WxNear::CostModel
pub fn wx_crossovers(costs: &WxCosts, v_costs: &VCosts, p: usize) -> [f64; 2] {
    let q2 = ((p + 1) * (p + 1)) as f64;
    [
        (costs.m2p[0] + costs.m2p[1] * q2) / v_costs.p2p,
        (costs.p2l[0] + costs.p2l[1] * q2) / v_costs.p2p,
    ]
}

/// The share of the P2P's time per interaction without gradients on the complex path
/// ([`VCosts::p2p_potential_share`] of [`V_COSTS_X86`] and [`V_COSTS_NEON`]): the P2P kernel's
/// potential over its potential and gradient (Helmholtz CH3.4b, Laplace's AVX-512 f64 0.40
/// against 0.60 ns).
pub const V_P2P_POTENTIAL_SHARE: f64 = 0.67;

/// The [`VCosts`] of the machine class of `isa` (NEON's for NEON, x86's for AVX-512, AVX2 and the
/// scalar kernel; the class tables of `helmholtz/machine.rs`, Helmholtz CHA.13).
pub fn v_costs(machine: impl Into<Machine>) -> VCosts {
    MachineClass::of(machine).constants().v
}

/// [`VCosts`] of Yukawa's path on x86 (Helmholtz CH2.1d3c1; AVX-512 and AVX2, measured with AVX-512
/// on a Xeon Gold 6248 node, one rank × 40 threads): its P2P per interaction
/// (`evaluate_yukawa`, one real charge column with gradients, f64; 0.79 of it without gradients) and
/// its M2L per V pair on one plane in and out (Rotation, Batched and the waves on Yukawa's tables),
/// fitted as [`V_COSTS_X86`] was, from the time saved per V pair removed and added per P2P interaction
/// (tetraleaf-validate/results/helmholtz-ch2-1d3c1.md). With complex charges every term counts two
/// columns, so the crossovers are the real charges'. Rotation's pair refitted at Helmholtz group D (B23;
/// `helmholtz-group-d.md` §8): 800 + 4.29 q³, the intercept bounded by the complex path's (1700 + 4.2 q³ before).
pub const YUKAWA_V_COSTS_X86: VCosts = VCosts {
    p2p: 4.4,
    p2p_potential_share: 0.79,
    rotation: [800.0, 4.29],
    batched: 0.16,
    plane_wave: 50.0,
};

/// [`VCosts`] of Yukawa's path on NEON (Helmholtz CH2.1d3c1; measured on a Neoverse-V2 node, one rank
/// × 72 threads; other NEON machines take them unmeasured), as [`YUKAWA_V_COSTS_X86`]
/// (0.76 of the P2P without gradients).
pub const YUKAWA_V_COSTS_NEON: VCosts = VCosts {
    p2p: 9.0,
    p2p_potential_share: 0.76,
    rotation: [270.0, 1.46],
    batched: 0.059,
    plane_wave: 15.0,
};

/// [`WxCosts`] of Yukawa's path on x86 (Helmholtz CH2.1d3c1; AVX-512, one rank × 40 threads):
/// M2P per target point and P2L per source point (`leaf::m2p_yukawa`, `leaf::p2l_yukawa`,
/// one real column with gradients, f64), fitted as [`WX_COSTS_X86`] was, at p = 7 to 33, on the levels
/// of the Rotation and Batched launches (a raised wave level runs them below its p_w).
pub const YUKAWA_WX_COSTS_X86: WxCosts = WxCosts {
    m2p: [580.0, 27.3],
    p2l: [330.0, 8.2],
};

/// [`WxCosts`] of Yukawa's path on NEON (Helmholtz CH2.1d3c1; one rank × 72 threads; the fitted
/// M2P constant term, −47 ns, set to 0, as [`WX_COSTS_NEON`]'s; other NEON machines take them
/// unmeasured), as
/// [`YUKAWA_WX_COSTS_X86`].
pub const YUKAWA_WX_COSTS_NEON: WxCosts = WxCosts {
    m2p: [0.0, 15.0],
    p2l: [75.0, 4.7],
};

/// The [`VCosts`] of the machine class of `isa` for k's `kind` (Helmholtz CH2.1d3c1): Yukawa's own
/// ([`YUKAWA_V_COSTS_X86`], [`YUKAWA_V_COSTS_NEON`]) on Yukawa, [`v_costs`] (the complex path's,
/// CH4.0d2) on real and complex k.
pub fn v_costs_for(kind: WavenumberKind, machine: impl Into<Machine>) -> VCosts {
    let class = MachineClass::of(machine).constants();
    match kind {
        WavenumberKind::Yukawa => class.yukawa_v,
        _ => class.v,
    }
}

/// The [`WxCosts`] of the machine class of `isa` for k's `kind` (Helmholtz CH2.1d3c1): Yukawa's own
/// on Yukawa, [`wx_costs`] (the complex path's, CH4.0d3) on real and complex k.
pub fn wx_costs_for(kind: WavenumberKind, machine: impl Into<Machine>) -> WxCosts {
    let class = MachineClass::of(machine).constants();
    match kind {
        WavenumberKind::Yukawa => class.yukawa_wx,
        _ => class.wx,
    }
}

/// The crossover of n_s n_t on a level of degree `p` whose cheapest M2L is `m2l` (the
/// waves' degree for the exponential M2L), with or without gradients, under `costs`
/// (Helmholtz CH4.0d2, [`VNear::CostModel`]): the M2L's thread time per pair over the
/// P2P's per interaction.
///
/// [`VNear::CostModel`]: crate::helmholtz::VNear::CostModel
pub fn v_crossover(costs: &VCosts, m2l: HelmholtzM2l, p: usize, gradients: bool) -> f64 {
    let q = (p + 1) as f64;
    let m2l = match m2l {
        HelmholtzM2l::Rotation => costs.rotation[0] + costs.rotation[1] * q.powi(3),
        HelmholtzM2l::PlaneWave => costs.plane_wave * q * q,
        _ => costs.batched * q.powi(4),
    };
    let p2p = if gradients {
        costs.p2p
    } else {
        costs.p2p * costs.p2p_potential_share
    };
    m2l / p2p
}

/// The crossover of n_s n_t after the plan on a level that keeps its waves at degree `p` with V
/// lists `shape` (Helmholtz CH4.3b2b, CH4.3b2d; [`VAfterPlan::RaisedLevels`]): the waves' cost
/// per box with a V row from the time rule's `diagonal` costs over the level's pairs, their mean
/// per pair (0 on a level without pairs), over the P2P's per interaction from `v`, with or
/// without gradients. A function of its arguments alone (constraint 9). The diagonal form's and
/// RCR's prices of CH4.3b2b's `VAfterPlan` levels taken from the waves went with them at
/// Helmholtz CHA.5b.
///
/// [`VAfterPlan::RaisedLevels`]: crate::helmholtz::VAfterPlan::RaisedLevels
pub fn v_after_plan_crossover(
    v: &VCosts,
    diagonal: &DiagonalCosts,
    p: usize,
    shape: &DiagonalShape,
    gradients: bool,
) -> f64 {
    let pairs: u64 = shape.class_pairs.iter().sum();
    if pairs == 0 {
        return 0.0;
    }
    let pair = DiagonalCosts::unit(diagonal.plane_wave, p) * shape.targets as f64 / pairs as f64;
    let p2p = if gradients {
        v.p2p
    } else {
        v.p2p * v.p2p_potential_share
    };
    pair / p2p
}

/// The crossover of n_s n_t before the plan on a level whose waves run at the raised degree
/// `p_w` (Helmholtz CH4.3b2d, [`VRaisedPrice::PerBox`]): the waves' cost per box with a V row
/// at p_w ([`DiagonalCosts::plane_wave`]) times the level's leaves with a V entry over their
/// entries (the mean per pair, as [`v_after_plan_crossover`] prices a level that keeps its
/// waves after the plan), over the P2P's per interaction, with or without gradients; 0 on a
/// level without entries. The complex path's per-box cost: on Yukawa
/// [`yukawa_raised_crossover`] (Helmholtz CH2.1d3c2). A function of its arguments alone
/// (constraint 9).
///
/// [`VRaisedPrice::PerBox`]: crate::helmholtz::VRaisedPrice::PerBox
pub fn raised_crossover(
    v: &VCosts,
    diagonal: &DiagonalCosts,
    p_w: usize,
    shape: LeafVShape,
    gradients: bool,
) -> f64 {
    per_box_crossover(
        v,
        DiagonalCosts::unit(diagonal.plane_wave, p_w),
        shape,
        gradients,
    )
}

/// [`raised_crossover`] on Yukawa (Helmholtz CH2.1d3c2): the waves' cost per box with a V row
/// from Yukawa's own model, `YukawaM2lCosts`' per-box part a (p_w + 1)³ + b W (p_w + 1) at
/// `waves` waves per direction (the operator's model of the waves on Yukawa, CH2.1d3b), in
/// place of the complex path's [`DiagonalCosts::plane_wave`], which CH2.1d3c1 divided by
/// Yukawa's P2P. A function of its arguments alone (constraint 9).
pub fn yukawa_raised_crossover(
    v: &VCosts,
    costs: &YukawaM2lCosts,
    p_w: usize,
    waves: usize,
    shape: LeafVShape,
    gradients: bool,
) -> f64 {
    let q = (p_w + 1) as f64;
    let [a, b, _] = costs.waves;
    per_box_crossover(v, a * q * q * q + b * waves as f64 * q, shape, gradients)
}

/// `per_box` thread-ns times the leaves over their V entries, over the P2P's per interaction;
/// 0 without entries.
fn per_box_crossover(v: &VCosts, per_box: f64, shape: LeafVShape, gradients: bool) -> f64 {
    if shape.pairs == 0 {
        return 0.0;
    }
    let pair = per_box * shape.leaves as f64 / shape.pairs as f64;
    let p2p = if gradients {
        v.p2p
    } else {
        v.p2p * v.p2p_potential_share
    };
    pair / p2p
}

/// One machine class's constants of the cost model per level and kind (Helmholtz CHA.7d2), in
/// nanoseconds per counted unit at one rank per core, with q = p + 1 at the level's degree.
///
/// The model of a rank's compute (review 2026-12-03, L10; docs/design/scale-out.md §6.1, Laplace's
/// [`CostModel`](crate::cost::CostModel) per level) is Σ_l Σ_k α_{l,k} c_{l,k} over the counts of
/// [`level_counts`](crate::cost::level_counts), with constants α_{l,k} ([`LevelCosts`],
/// [`level_costs`](Self::level_costs)) that follow the degrees and the M2L of each level
/// ([`LevelWork`]) through these forms:
///
/// | Kind | Per | α |
/// | --- | --- | --- |
/// | P2M, L2P | point | a + b q² |
/// | P2L, M2P | source point, target point (per X, W pair) | a + b q² |
/// | M2M, L2L | child | a + b Q³ + c q³ + h max(0, Q³ − K³), Q and q the larger and smaller degree of the two levels; `top` Q³ + h' max(0, Q³ − K'³) where one of them has degree 0 (levels 0 and 1: the translation runs at the other's), `zero` where both have |
/// | P2P | interaction | c (with gradients; [`V_P2P_POTENTIAL_SHARE`] of it without) |
/// | M2L, RCR | V pair | b q³ |
/// | M2L, the diagonal form | box with a V row, and V pair | a q² + b q³ per box; per pair a q² + b q³ (+ s q² where q ≥ K) for a diagonal class's pair and RCR's for the others, weighed by the level's share of diagonal pairs |
/// | M2L, the waves | box with a V row, and V pair | a W q² + b W per box, c W per pair, W the waves per direction |
/// | M2L, Batched, Dense (Classes) | V pair, and level call | b q⁴ (+ s q⁴ where q ≥ K) per pair; Batched also c q⁴ per level call (a rank with a V row on the level) |
///
/// The constants are in nanoseconds at one rank per core, f64 and complex charges with gradients,
/// fitted per machine class (x86's AVX-512, AVX2, NEON) on the per-(level, kind) times of
/// `tetraleaf-validate`'s `helmholtz_accuracy --work` (`tools/helmholtz/cha-7d3-fit.py`, CHA.7d2's
/// forms with the terms above a degree and Batched's per call that its rule adopted;
/// tetraleaf-validate/results/helmholtz-cha-7d3.md), the M2L net of the diagonal form's barriers
/// under the signatures per node. They were measured under the defaults of Helmholtz CHA.7d3 (real
/// k, ε = 10⁻⁶, `NodeTables::Auto`), fitted on W1 from kD = 50 to 1000 and W3
/// at kD = 500, and verified held out on W1 at kD = 300 and 700 (within 4–11 % per rank on
/// AVX-512 and AVX2 at one rank per core; NEON, Dense and two nodes outside: the report);
/// Yukawa (real RCR, real waves), f32, other tolerances and several threads per rank take them
/// unmeasured. A call that does no work (a pruned level, an M2L left out) costs 0. Only the ratios
/// between ranks move a cut, and a wrong constant costs balance, never a bit of the output.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HelmholtzCosts {
    /// P2M per source point, [a, b] of a + b q².
    pub p2m: [f64; 2],
    /// L2P per target point, [a, b] of a + b q².
    pub l2p: [f64; 2],
    /// P2L per X pair and source point, [a, b] of a + b q².
    pub p2l: [f64; 2],
    /// M2P per W pair and target point, [a, b] of a + b q².
    pub m2p: [f64; 2],
    /// M2M per child, [a, b, c, top, zero] ([`translation`](Self::translation)).
    pub m2m: [f64; 5],
    /// L2L per child, as [`m2m`](Self::m2m).
    pub l2l: [f64; 5],
    /// M2M's terms above a degree (Helmholtz CHA.7d3), [h, K, h', K'] with K and K' compared with
    /// Q, the larger q of the two levels ([`translation`](Self::translation)).
    pub m2m_knees: [f64; 4],
    /// L2L's terms above a degree, as [`m2m_knees`](Self::m2m_knees).
    pub l2l_knees: [f64; 4],
    /// P2P per interaction, with gradients.
    pub p2p: f64,
    /// RCR's M2L per V pair, b of b q³.
    pub rotation: f64,
    /// The diagonal form per box with a V row (S → F and F → R), [a, b] of a q² + b q³.
    pub diagonal_box: [f64; 2],
    /// The diagonal form per pair of a diagonal class, [a, b] of a q² + b q³.
    pub diagonal_pair: [f64; 2],
    /// The diagonal form's step per pair of a diagonal class (Helmholtz CHA.7d3), [s, K]: s q² on
    /// a level of q ≥ K.
    pub diagonal_step: [f64; 2],
    /// The diagonal form's cache term per pair of a diagonal class (Helmholtz CHA.7d5), [s, K]: s q²
    /// on a level whose signatures, its boxes with a V row ([`LevelWork::v_boxes`]) times q² values,
    /// number at least K; below, the level's signatures stay in the last-level cache (NEON's L3:
    /// K ≈ 1.76 × 10⁶ values). [0, 0] where the class has none.
    pub diagonal_cache: [f64; 2],
    /// The waves, [a, b, c] of a W q² + b W per box with a V row and c W per V pair, W the waves
    /// per direction.
    pub plane_wave: [f64; 3],
    /// Batched per V pair, b of b q⁴.
    pub batched: f64,
    /// Batched's step per V pair (Helmholtz CHA.7d3), [s, K]: s q⁴ on a level of q ≥ K.
    pub batched_step: [f64; 2],
    /// Batched per level call (Helmholtz CHA.7d3), c of c q⁴: once per rank with a V row on the
    /// level.
    pub batched_call: f64,
    /// Dense per V pair, b of b q⁴ (Classes takes it).
    pub dense: f64,
    /// Dense's step per V pair (Helmholtz CHA.7d3), [s, K]: s q⁴ on a level of q ≥ K.
    pub dense_step: [f64; 2],
}

/// The M2L a level runs, as [`HelmholtzCosts::level_costs`] weighs it (Helmholtz CHA.7d2).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LevelM2l {
    /// RCR on every pair.
    Rotation,
    /// The diagonal form on the pairs of its classes, RCR on the others: `share` the level's
    /// diagonal pairs over its V pairs.
    Diagonal {
        /// The level's pairs of a diagonal class over its V pairs, in [0, 1].
        share: f64,
    },
    /// The exponential M2L with `waves` waves per direction.
    PlaneWave {
        /// The waves per direction, Σₖ Nₖ of the level's quadrature.
        waves: usize,
    },
    /// Batched.
    Batched,
    /// Dense, and Classes with Dense's constant.
    Dense,
}

/// One level as [`HelmholtzCosts::level_costs`] reads it (Helmholtz CHA.7d2).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LevelWork {
    /// The degree of the level's M2L and leaf operators (`HelmholtzOperator::degree`; under
    /// `PlaneWaveRaise::M2l` the leaf operators run at the translation degree, which the model does
    /// not follow: the constants were fitted at ε = 10⁻⁶, where no level is raised).
    pub degree: usize,
    /// The degree of the level's translations to and from its parent level (0 on levels 0 and
    /// 1, which hold no expansion of their own).
    pub translation: usize,
    /// The M2L the level runs.
    pub m2l: LevelM2l,
    /// Per kind in [`OperatorKind::ALL`](crate::fmm::OperatorKind::ALL) order, whether the level's
    /// calls of that kind do no work (a pruned level, an M2L left out): their constant is 0.
    pub skipped: [bool; 8],
    /// The level's boxes with a V row, summed over the ranks (the diagonal form's time-rule shapes,
    /// `DiagonalShape::targets`; 0 without them), for [`HelmholtzCosts::diagonal_cache`] (Helmholtz
    /// CHA.7d5). The sum, not a node's share: the same on every partition, equal to the node's on one
    /// node, where the term was fitted.
    pub v_boxes: u64,
}

/// A level's constants of the cost model (Helmholtz CHA.7d2), ns per counted unit.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct LevelCosts {
    /// Per kind in [`OperatorKind::ALL`](crate::fmm::OperatorKind::ALL) order, M2L per V pair.
    pub alpha: [f64; 8],
    /// M2L per box with a V row.
    pub m2l_box: f64,
    /// M2L per level call, on a rank with a V row on the level (Helmholtz CHA.7d3).
    pub m2l_call: f64,
}

impl LevelCosts {
    /// The modelled cost of `counts`, Σ_k α_k c_k with M2L per V pair, plus
    /// [`m2l_boxes`](Self::m2l_boxes) of its boxes with a V row, in nanoseconds.
    pub fn cost(&self, counts: &super::LevelCounts) -> f64 {
        counts
            .kinds
            .iter()
            .map(|(kind, count)| self.alpha[kind as usize] * count as f64)
            .sum::<f64>()
            + self.m2l_boxes(counts.v_boxes)
    }

    /// The M2L's part that the V pairs do not carry, on a rank with `v_boxes` boxes with a V row
    /// on the level: [`m2l_box`](Self::m2l_box) per box and [`m2l_call`](Self::m2l_call) once
    /// where it has any, in nanoseconds.
    pub fn m2l_boxes(&self, v_boxes: u64) -> f64 {
        self.m2l_box * v_boxes as f64 + if v_boxes > 0 { self.m2l_call } else { 0.0 }
    }
}

impl HelmholtzCosts {
    /// a + b q² at degree `p`.
    fn quadratic([a, b]: [f64; 2], p: usize) -> f64 {
        let q = (p + 1) as f64;
        a + b * q * q
    }

    /// a q² + b q³ at degree `p`.
    fn unit([a, b]: [f64; 2], p: usize) -> f64 {
        let q = (p + 1) as f64;
        q * q * (a + b * q)
    }

    /// A translation's constant per child between levels of translation degrees `p` and
    /// `other`, from [a, b, c, top, zero] and the terms above a degree [h, K, h', K'] (Helmholtz
    /// CHA.7d3): `zero` where both are 0; `top` Q³ + h' max(0, Q³ − K'³) where one is (levels 0 and
    /// 1 hold no expansion of their own: the translation runs at the other's degree); else
    /// a + b Q³ + c q³ + h max(0, Q³ − K³), with Q and q the larger and the smaller of p + 1 and
    /// other + 1.
    pub fn translation(
        [a, b, c, top, zero]: [f64; 5],
        [h, k, top_h, top_k]: [f64; 4],
        p: usize,
        other: usize,
    ) -> f64 {
        let big = (p.max(other) + 1) as f64;
        let small = (p.min(other) + 1) as f64;
        let cube = big * big * big;
        let above = |k: f64| (cube - k * k * k).max(0.0);
        if p.max(other) == 0 {
            zero
        } else if p.min(other) == 0 {
            top * cube + top_h * above(top_k)
        } else {
            a + b * cube + c * small * small * small + h * above(k)
        }
    }

    /// `s` where q ≥ `k`, else 0 ([s, K] of a step).
    fn step([s, k]: [f64; 2], q: f64) -> f64 {
        if q >= k { s } else { 0.0 }
    }

    /// The constants of each level of `levels` (the levels from 0 down, in order): P2M, L2P, P2L
    /// and M2P at the level's degree; M2M (the level's boxes as parents) between its translation
    /// degree and the next finer level's, L2L (as children) between the next coarser level's and
    /// its own (0 on level 0, which has no parent); M2L by the level's [`LevelM2l`]; P2P per
    /// interaction, its potential share without `gradients`; 0 for the kinds a level skips.
    pub fn level_costs(&self, levels: &[LevelWork], gradients: bool) -> Vec<LevelCosts> {
        use crate::fmm::OperatorKind;
        (0..levels.len())
            .map(|l| {
                let level = &levels[l];
                let p = level.degree;
                let t = level.translation;
                let finer = levels.get(l + 1).map_or(t, |f| f.translation);
                let coarser = if l == 0 { t } else { levels[l - 1].translation };
                let q = (p + 1) as f64;
                let rcr = self.rotation * q * q * q;
                let q4 = q.powi(4);
                let (m2l, m2l_box, m2l_call) = match level.m2l {
                    LevelM2l::Rotation => (rcr, 0.0, 0.0),
                    LevelM2l::Diagonal { share } => {
                        let share = share.clamp(0.0, 1.0);
                        let [cache, cache_k] = self.diagonal_cache;
                        let signatures = level.v_boxes as f64 * q * q;
                        let cache = if cache != 0.0 && signatures >= cache_k {
                            cache
                        } else {
                            0.0
                        };
                        let pair = Self::unit(self.diagonal_pair, p)
                            + (Self::step(self.diagonal_step, q) + cache) * q * q;
                        (
                            share * pair + (1.0 - share) * rcr,
                            Self::unit(self.diagonal_box, p),
                            0.0,
                        )
                    }
                    LevelM2l::PlaneWave { waves } => {
                        let w = waves as f64;
                        let [a, b, c] = self.plane_wave;
                        (c * w, w * (a * q * q + b), 0.0)
                    }
                    LevelM2l::Batched => (
                        (self.batched + Self::step(self.batched_step, q)) * q4,
                        0.0,
                        self.batched_call * q4,
                    ),
                    LevelM2l::Dense => {
                        ((self.dense + Self::step(self.dense_step, q)) * q4, 0.0, 0.0)
                    }
                };
                let p2p = if gradients {
                    self.p2p
                } else {
                    self.p2p * V_P2P_POTENTIAL_SHARE
                };
                let mut alpha = OperatorKind::ALL.map(|kind| match kind {
                    OperatorKind::P2m => Self::quadratic(self.p2m, p),
                    OperatorKind::M2m => Self::translation(self.m2m, self.m2m_knees, t, finer),
                    OperatorKind::M2l => m2l,
                    OperatorKind::P2l => Self::quadratic(self.p2l, p),
                    // Level 0 has no parent: no L2L.
                    OperatorKind::L2l if l == 0 => 0.0,
                    OperatorKind::L2l => Self::translation(self.l2l, self.l2l_knees, t, coarser),
                    OperatorKind::L2p => Self::quadratic(self.l2p, p),
                    OperatorKind::M2p => Self::quadratic(self.m2p, p),
                    OperatorKind::P2p => p2p,
                });
                let (mut m2l_box, mut m2l_call) = (m2l_box, m2l_call);
                for (a, &skipped) in alpha.iter_mut().zip(&level.skipped) {
                    if skipped {
                        *a = 0.0;
                    }
                }
                if level.skipped[OperatorKind::M2l as usize] {
                    m2l_box = 0.0;
                    m2l_call = 0.0;
                }
                LevelCosts {
                    alpha,
                    m2l_box,
                    m2l_call,
                }
            })
            .collect()
    }

    /// Every constant in field order (for their checks).
    pub fn to_array(&self) -> [f64; HELMHOLTZ_COST_CONSTANTS] {
        let mut out = [0.0; HELMHOLTZ_COST_CONSTANTS];
        let parts: [&[f64]; 20] = [
            &self.p2m,
            &self.l2p,
            &self.p2l,
            &self.m2p,
            &self.m2m,
            &self.l2l,
            &self.m2m_knees,
            &self.l2l_knees,
            &[self.p2p],
            &[self.rotation],
            &self.diagonal_box,
            &self.diagonal_pair,
            &self.diagonal_step,
            &self.plane_wave,
            &[self.batched],
            &self.batched_step,
            &[self.batched_call],
            &[self.dense],
            &self.dense_step,
            &self.diagonal_cache,
        ];
        for (o, x) in out.iter_mut().zip(parts.iter().flat_map(|p| p.iter())) {
            *o = *x;
        }
        out
    }
}

/// The number of constants of a [`HelmholtzCosts`].
pub const HELMHOLTZ_COST_CONSTANTS: usize = 46;

/// [`HelmholtzCosts`] of x86's AVX-512 (fitted on a Xeon Gold 6248 node, 40 ranks × 1 thread;
/// Helmholtz CHA.7d3). No run of the fit set converted a W or an X pair or ran the waves on x86:
/// P2L and M2P are [`WX_COSTS_X86`]'s (one rank × 40 threads, thread-ns), the waves NEON's × 2.0
/// (the median ratio of the two classes' waves per box on the levels both ran with the diagonal
/// form off).
pub const HELMHOLTZ_COSTS_X86: HelmholtzCosts = HelmholtzCosts {
    p2m: [247.852, 1.92976],
    l2p: [322.187, 4.39448],
    p2l: WX_COSTS_X86.p2l,
    m2p: WX_COSTS_X86.m2p,
    m2m: [2980.3, 2.46224, 5.86414, 2.29667, 430.381],
    l2l: [6504.48, 3.8649, 0.0, 2.35535, 5349.34],
    m2m_knees: [1.10521, 118.0, 3.52019, 130.0],
    l2l_knees: [3.99546, 130.0, 0.0, 0.0],
    p2p: 4.58016,
    rotation: 2.33921,
    diagonal_box: [916.062, 1.73412],
    diagonal_pair: [9.84833, 0.535735],
    diagonal_step: [33.4202, 90.0],
    diagonal_cache: [0.0, 0.0],
    plane_wave: [2.0 * 1.75728, 0.0, 0.0],
    batched: 1.15969,
    batched_step: [0.0, 0.0],
    batched_call: 567.077,
    dense: 6.0531,
    dense_step: [0.588415, 18.0],
};

/// [`HelmholtzCosts`] of x86's AVX2 (Helmholtz CHA.7d3): [`HELMHOLTZ_COSTS_X86`] but P2P, fitted
/// with the AVX2 kernels (`--p2p avx2`, which also sets the leaf kernels and the leaf size); x86's
/// P2M and L2P are within 10 % of its runs.
pub const HELMHOLTZ_COSTS_AVX2: HelmholtzCosts = HelmholtzCosts {
    p2p: 9.37744,
    ..HELMHOLTZ_COSTS_X86
};

/// [`HelmholtzCosts`] of NEON (fitted on a Neoverse-V2 node, 72 ranks × 1 thread; Helmholtz CHA.7d3;
/// other NEON machines take them unmeasured). RCR's pair and the diagonal form's terms are CHA.7d5's
/// refit (group C, `results/helmholtz-group-c.md` §7): a cache term at K = 1764360, which fits the
/// held-out W1 runs better than a step at q ≥ 90.
pub const HELMHOLTZ_COSTS_NEON: HelmholtzCosts = HelmholtzCosts {
    p2m: [116.735, 0.81847],
    l2p: [272.049, 1.92323],
    p2l: [0.0, 5.5297],
    m2p: [2386.74, 1.45297],
    m2m: [2115.14, 1.01331, 1.5658, 1.30795, 397.154],
    l2l: [796.321, 1.27418, 1.69502, 0.876844, 6700.82],
    m2m_knees: [0.253669, 118.0, 0.0, 0.0],
    l2l_knees: [1.3051, 118.0, 0.0, 0.0],
    p2p: 11.2386,
    rotation: 2.53958,
    diagonal_box: [0.0, 14.8668],
    diagonal_pair: [3.56835, 0.228665],
    diagonal_step: [0.0, 90.0],
    diagonal_cache: [10.4363, 1764360.0],
    plane_wave: [1.75728, 0.0, 0.0],
    batched: 0.923332,
    batched_step: [0.392894, 18.0],
    batched_call: 0.0,
    dense: 2.01483,
    dense_step: [0.508521, 18.0],
};

/// Yukawa's [`HelmholtzCosts`] on x86's AVX-512 (Helmholtz CHA.7d4, group D; `tetraleaf-validate/results/helmholtz-group-d.md`
/// §8): fitted by CHA.7d3's fit (`tools/helmholtz/tasks/group-d-fit.py`) on Yukawa's W1 at 10⁶ points, κD = 3, 30, 300, ε = 10⁻⁶,
/// under the defaults and named Batched, Dense and Rotation, 40 ranks × 1 thread on one Kathleen node (job 693735); held out
/// at κD = 10 and 100 its measure is 0.068 against the complex path's constants' 0.746. P2L and M2P are
/// [`YUKAWA_WX_COSTS_X86`]'s (no run converted a W or X pair; as [`HELMHOLTZ_COSTS_X86`] takes [`WX_COSTS_X86`]'s); the
/// translations' top and zero terms, their knees, the waves (no fit run kept them) and the diagonal form (none on Yukawa) are
/// [`HELMHOLTZ_COSTS_X86`]'s.
pub const YUKAWA_COSTS_X86: HelmholtzCosts = HelmholtzCosts {
    p2m: [258.589, 2.02134],
    l2p: [484.717, 3.44093],
    p2l: YUKAWA_WX_COSTS_X86.p2l,
    m2p: YUKAWA_WX_COSTS_X86.m2p,
    m2m: [
        2371.35,
        2.49224,
        0.950176,
        HELMHOLTZ_COSTS_X86.m2m[3],
        HELMHOLTZ_COSTS_X86.m2m[4],
    ],
    l2l: [
        2555.73,
        1.45789,
        2.16456,
        HELMHOLTZ_COSTS_X86.l2l[3],
        HELMHOLTZ_COSTS_X86.l2l[4],
    ],
    p2p: 3.33375,
    rotation: 3.87719,
    batched: 0.494578,
    batched_step: [0.317465, 21.0],
    batched_call: 0.0,
    dense: 2.84565,
    dense_step: [0.293427, 21.0],
    ..HELMHOLTZ_COSTS_X86
};

/// Yukawa's [`HelmholtzCosts`] on x86's AVX2 (Helmholtz CHA.7d4): [`YUKAWA_COSTS_X86`] but P2P, fitted on the same Kathleen runs
/// with the AVX2 kernels (`--p2p avx2`; x86's P2M and L2P within 10 % there).
pub const YUKAWA_COSTS_AVX2: HelmholtzCosts = HelmholtzCosts {
    p2p: 7.382,
    ..YUKAWA_COSTS_X86
};

/// Yukawa's [`HelmholtzCosts`] on NEON (Helmholtz CHA.7d4, group D; `tetraleaf-validate/results/helmholtz-group-d.md` §8):
/// fitted as [`YUKAWA_COSTS_X86`] on the same cases, 72 ranks × 1 thread on locust's Grace; held out at κD = 10 and 100 its
/// measure is 0.098 against the complex path's constants' 1.378. P2L and M2P are [`YUKAWA_WX_COSTS_NEON`]'s; the
/// translations' top and zero terms, their knees, the waves and the diagonal form are [`HELMHOLTZ_COSTS_NEON`]'s.
pub const YUKAWA_COSTS_NEON: HelmholtzCosts = HelmholtzCosts {
    p2m: [175.657, 0.91192],
    l2p: [282.142, 1.63628],
    p2l: YUKAWA_WX_COSTS_NEON.p2l,
    m2p: YUKAWA_WX_COSTS_NEON.m2p,
    m2m: [
        2511.84,
        0.673679,
        0.401808,
        HELMHOLTZ_COSTS_NEON.m2m[3],
        HELMHOLTZ_COSTS_NEON.m2m[4],
    ],
    l2l: [
        2389.21,
        0.768024,
        0.400585,
        HELMHOLTZ_COSTS_NEON.l2l[3],
        HELMHOLTZ_COSTS_NEON.l2l[4],
    ],
    p2p: 7.72498,
    rotation: 1.46556,
    batched: 0.339835,
    batched_step: [0.190833, 25.0],
    batched_call: 0.0,
    dense: 0.499458,
    dense_step: [0.63036, 21.0],
    ..HELMHOLTZ_COSTS_NEON
};

/// The [`HelmholtzCosts`] of the machine class of `isa`: NEON's for NEON, AVX2's for AVX2 (Helmholtz
/// CHA.7d3), x86's (AVX-512's) for AVX-512 and the scalar kernel (`helmholtz/machine.rs`, Helmholtz CHA.13).
pub fn helmholtz_costs(machine: impl Into<Machine>) -> HelmholtzCosts {
    MachineClass::of(machine).constants().model
}

/// The [`HelmholtzCosts`] of the machine class of `machine` for k's `kind` (Helmholtz CHA.7d4): Yukawa's own
/// on Yukawa, [`helmholtz_costs`] (the complex path's) on real and complex k.
pub fn helmholtz_costs_for(machine: impl Into<Machine>, kind: WavenumberKind) -> HelmholtzCosts {
    let class = MachineClass::of(machine).constants();
    match kind {
        WavenumberKind::Yukawa => class.yukawa_model,
        WavenumberKind::Real | WavenumberKind::Complex => class.model,
    }
}

/// The cost of building one level's M2L tables, per family, for one machine class (Helmholtz
/// CH4.7b1b, `tetraleaf-validate/results/helmholtz-ch4-7b1b.md`): thread-ns at q = p + 1, each
/// part's own clock summed as [`LevelBuild::seconds`](tetraleaf_tables::helmholtz::store::LevelBuild::seconds)
/// sums it (at one thread the wall time). Fitted on one-level builds at one thread by
/// `tools/helmholtz/ch4-7b1b-fit.py`; every input is known before the tables are built (the
/// planned degrees, precisions and classes), so that a form's build can be weighed against its
/// evaluation (CH4.7b2). Fixed constants, never timed in a build; no default reads them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TableBuildCosts {
    /// RCR's M2L tables and stored blocks on a level: c₀ + c₂ q² + c₃ q³, [c₀, c₂, c₃].
    pub rcr_m2l: [f64; 3],
    /// Batched's matrices on a level, their own f64 RCR M2L tables included: c₀ + c₄ q⁴ + c₅ q⁵,
    /// [c₀, c₄, c₅].
    pub batched: [f64; 3],
    /// The diagonal form's transfer functions and conversions on a level under the default
    /// (interpolated) build, m its classes: c₀ + c₂ m q² + c₃ m q³ + d₃ q³, [c₀, c₂, c₃, d₃].
    pub diagonal: [f64; 4],
    /// The exponential M2L's tables on a level without their quadrature, per precision (iprec 1,
    /// 2, 3), at the waves' degree and κ = 2 k̂_l: c₀ + c₂ q² + c₃ q³ + c_κ |κ| q²,
    /// [c₀, c₂, c₃, c_κ].
    pub plane_wave: [[f64; 4]; 3],
    /// The quadrature of a level (`Quadrature::new`: its α and Fourier counts, node by node), per
    /// precision: a + b |κ|, [a, b].
    pub quadrature: [[f64; 2]; 3],
}

impl TableBuildCosts {
    /// Seconds of `c[0] + Σ c[i] q^powers[i]`, c in ns.
    fn poly(c: &[f64], powers: &[i32], p: usize) -> f64 {
        let q = (p + 1) as f64;
        let ns: f64 = c[0]
            + c[1..]
                .iter()
                .zip(powers)
                .map(|(c, &e)| c * q.powi(e))
                .sum::<f64>();
        ns * 1e-9
    }

    /// The modelled seconds of RCR's M2L tables and blocks on a level of degree `p`.
    pub fn rcr_m2l(&self, p: usize) -> f64 {
        Self::poly(&self.rcr_m2l, &[2, 3], p)
    }

    /// The modelled seconds of Batched's matrices on a level of degree `p`.
    pub fn batched(&self, p: usize) -> f64 {
        Self::poly(&self.batched, &[4, 5], p)
    }

    /// The modelled seconds of the diagonal form's tables on a level of degree `p` with
    /// `classes` classes.
    pub fn diagonal(&self, p: usize, classes: usize) -> f64 {
        let [c0, c2, c3, d3] = self.diagonal;
        let m = classes as f64;
        Self::poly(&[c0, c2 * m, c3 * m + d3], &[2, 3], p)
    }

    /// The modelled seconds of the exponential M2L's tables on a level whose waves run at degree
    /// `p_w`, of box-width wavenumber `kappa` (|κ| read) and quadrature `precision`, without
    /// the quadrature ([`quadrature`](Self::quadrature)).
    pub fn plane_wave(&self, p_w: usize, kappa: f64, precision: Precision) -> f64 {
        let [c0, c2, c3, ck] = self.plane_wave[precision.iprec() - 1];
        Self::poly(&[c0, c2 + ck * kappa.abs(), c3], &[2, 3], p_w)
    }

    /// The modelled seconds of a level's quadrature at box-width wavenumber `kappa` (|κ| read) and
    /// `precision`: its count, and the first step of the waves' tables' build.
    pub fn quadrature(&self, kappa: f64, precision: Precision) -> f64 {
        let [a, b] = self.quadrature[precision.iprec() - 1];
        (a + b * kappa.abs()) * 1e-9
    }
}

/// [`TableBuildCosts`] of x86 (a Xeon Gold 6248, one thread; AVX-512, AVX2 and
/// the scalar kernel: no table build reads the ISA). Fitted on real k at k̂ ≤ 32 (RCR's at k̂ ≤ 22:
/// above, its M2L tables cost more per entry, 2.8× the q³ trend at k̂ = 32), ε 10⁻³ to 10⁻⁸ and
/// Batched's p ≤ 20 (its dense budget); no level of the grid took iprec 1, which takes iprec 2's.
pub const TABLE_BUILD_COSTS_X86: TableBuildCosts = TableBuildCosts {
    rcr_m2l: [93709.4, 0.0, 415.511],
    batched: [1.11456e6, 6571.61, 948.99],
    diagonal: [4.9592e6, 8440.36, 0.0, 0.0],
    plane_wave: [
        [8.83674e6, 7041.81, 0.0, 1050.88],
        [8.83674e6, 7041.81, 0.0, 1050.88],
        [1.74239e7, 0.0, 0.0, 1129.95],
    ],
    quadrature: [
        [1.48982e7, 2.13134e6],
        [1.48982e7, 2.13134e6],
        [2.59664e7, 2.36873e6],
    ],
};

/// [`TableBuildCosts`] of NEON (a Neoverse-V2, one thread; other NEON machines take them
/// unmeasured), the ranges of [`TABLE_BUILD_COSTS_X86`].
pub const TABLE_BUILD_COSTS_NEON: TableBuildCosts = TableBuildCosts {
    rcr_m2l: [62877.0, 0.0, 278.086],
    batched: [1.39853e6, 4956.93, 410.526],
    diagonal: [2.34469e6, 3539.32, 0.0, 0.0],
    plane_wave: [
        [5.59456e6, 4030.83, 0.0, 598.181],
        [5.59456e6, 4030.83, 0.0, 598.181],
        [1.10253e7, 0.0, 0.0, 636.16],
    ],
    quadrature: [
        [8.41729e6, 1.11362e6],
        [8.41729e6, 1.11362e6],
        [1.44604e7, 1.21766e6],
    ],
};

/// The load factor λ of x86's builds (Helmholtz CH4.7b2a): a part built in the FMM at full threads
/// over its one-thread [`TableBuildCosts`], the median over CH4.7b1b's FMM levels above 0.5 ms, the
/// families pooled (18 levels on AVX-512 and AVX2, 1.02–1.71; `tetraleaf-validate/results/
/// helmholtz-ch4-7b1b.md` §4).
pub const BUILD_LOAD_X86: f64 = 1.37;

/// The load factor λ of NEON's builds (Helmholtz CH4.7b2a; as [`BUILD_LOAD_X86`], 23 levels,
/// 0.88–1.52).
pub const BUILD_LOAD_NEON: f64 = 1.05;

/// The load factor λ of the machine class of `isa` ([`BUILD_LOAD_X86`], [`BUILD_LOAD_NEON`];
/// `helmholtz/machine.rs`; Helmholtz CH4.7b2a).
pub fn build_load_factor(machine: impl Into<Machine>) -> f64 {
    MachineClass::of(machine).constants().build_load
}

/// The [`TableBuildCosts`] of the machine class of `isa`: NEON's for NEON, x86's for AVX-512, AVX2
/// and the scalar kernel (`helmholtz/machine.rs`; Helmholtz CH4.7b1b).
pub fn table_build_costs(machine: impl Into<Machine>) -> TableBuildCosts {
    MachineClass::of(machine).constants().table_build
}

/// The work of every own block of a rank's plan per level (Helmholtz CHA.7e2): the rows of
/// [`level_counts`](super::level_counts) by the block at or above their box (as
/// [`work_counts_in`](super::work_counts_in) places them) and by level, M2L in V pairs and in
/// boxes with a V row. The `Global` boxes' rows, above every block, are left out.
///
/// # Parameters
///
/// As [`work_counts`](super::work_counts).
pub(crate) fn block_level_counts(
    plan: &Plan,
    blocks: &[MortonKey],
    sources: &[usize],
    targets: &[usize],
) -> Vec<Vec<LevelCounts>> {
    let mut work = vec![vec![LevelCounts::default(); plan.nlevels()]; blocks.len()];
    // The block at or above an own key; `None` for a `Global` key, above every block.
    let block_of = |key: MortonKey| {
        let after = blocks.partition_point(|&block| block <= key);
        after
            .checked_sub(1)
            .filter(|&b| blocks[b] == key || morton::is_ancestor(blocks[b], key))
    };
    visit_rows(plan, sources, targets, |level, key, kind, count| {
        if count == 0 {
            return;
        }
        if let Some(b) = block_of(key) {
            let row = &mut work[b][level];
            row.kinds.add(kind, count);
            if kind == OperatorKind::M2l {
                row.v_boxes += 1;
            }
        }
    });
    work
}

/// The weights of the work-weighted cut of the Helmholtz FMM (Helmholtz CHA.7e2;
/// `HelmholtzTuning::work_cut`): per
/// block of `blocks` ([`block_level_counts`]) Σ_l Σ_k α_{l,k} c_{l,k} plus M2L's per-box term,
/// with `costs` the constants of each level ([`HelmholtzCosts::level_costs`]), in nanoseconds.
/// M2L's per-call term ([`LevelCosts::m2l_call`]) is once per rank and level, not a block's, and
/// is left out.
pub(crate) fn block_weights(blocks: &[Vec<LevelCounts>], costs: &[LevelCosts]) -> Vec<f64> {
    blocks
        .iter()
        .map(|levels| {
            levels
                .iter()
                .zip(costs)
                .map(|(counts, costs)| {
                    counts
                        .kinds
                        .iter()
                        .map(|(kind, count)| costs.alpha[kind as usize] * count as f64)
                        .sum::<f64>()
                        + costs.m2l_box * counts.v_boxes as f64
                })
                .sum()
        })
        .collect()
}

/// The weight of a shared ancestor's downward rows for the assigned `Global` locals (Helmholtz
/// CH8.6b; `HelmholtzTuning::global_assignment`,
/// `tetraleaf_plan::global::GlobalLocals`), in nanoseconds rounded to an integer: with `costs` the
/// constants of the box's level ([`HelmholtzCosts::level_costs`]), L2L's per row, M2L's per V pair
/// and per box with a V row, and P2L's per source point of the X row, taken as `leaf_points` per
/// leaf (the plan names the X row's leaves, not their points). M2L's per-call term is once per rank
/// and level, not a box's, and is left out. The same on every rank for the same box where `costs`
/// and `leaf_points` are agreed; only the assignment reads it, never a bit of the output.
pub(crate) fn global_weight(
    costs: &LevelCosts,
    (l2l, v_entries, x_entries): (bool, usize, usize),
    leaf_points: usize,
) -> u64 {
    let ns = costs.alpha[OperatorKind::L2l as usize] * f64::from(u8::from(l2l))
        + costs.alpha[OperatorKind::M2l as usize] * v_entries as f64
        + if v_entries > 0 { costs.m2l_box } else { 0.0 }
        + costs.alpha[OperatorKind::P2l as usize] * (x_entries * leaf_points) as f64;
    // Non-negative and finite constants (`HelmholtzCosts`); a saturating cast otherwise.
    ns.round() as u64
}

/// The prices of dipole sources (Helmholtz CH9.0c2b): per unit of P2P, P2M and P2L, the dipole
/// part's cost over the charge's, for one machine class and kind of k. Every price of the near
/// rules ([`VCosts`], [`WxCosts`]) and of the cost model ([`HelmholtzCosts`]) was measured with
/// charges; with dipole sources the builder scales the P2P per interaction, the P2M per source
/// point and the P2L per source point by [`factor`](Self::factor) of the source type: 1 for charges,
/// the ratio r for dipoles, 1 + r for a charge and a dipole at each point. M2P (the W rule's other
/// side), M2M, M2L, L2L and L2P do not read the sources (CONVENTIONS §3.15: the expansions are the
/// charges'). Measured from the same trees with charges and with dipoles
/// (tetraleaf-validate/results/helmholtz-ch9-0c2b.md).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DipolePrices {
    /// P2P per interaction, with gradients.
    pub p2p: f64,
    /// P2P per interaction, the potential alone.
    pub p2p_potential: f64,
    /// P2M per source point.
    pub p2m: f64,
    /// P2L per source point.
    pub p2l: f64,
}

impl DipolePrices {
    /// A dipole priced as a charge (every ratio 1; a charge and a dipole at a point then cost two
    /// charges). The builder's default `DipolePricing::Charges` does not scale at all: it prices
    /// every source point as one charge.
    pub const SAME: Self = Self {
        p2p: 1.0,
        p2p_potential: 1.0,
        p2m: 1.0,
        p2l: 1.0,
    };

    /// The factor of a unit priced `ratio` for a dipole: 1 for charges, `ratio` for dipoles,
    /// 1 + `ratio` for a charge and a dipole at each point.
    pub fn factor(ratio: f64, sources: SourceType) -> f64 {
        match sources {
            SourceType::Charges => 1.0,
            SourceType::Dipoles => ratio,
            SourceType::ChargesAndDipoles => 1.0 + ratio,
        }
    }

    /// `costs` for `sources`: the P2P per interaction by [`p2p`](Self::p2p)'s factor, its potential
    /// share so that the potential alone takes [`p2p_potential`](Self::p2p_potential)'s.
    pub fn v_costs(&self, costs: VCosts, sources: SourceType) -> VCosts {
        let gradient = Self::factor(self.p2p, sources);
        let potential = Self::factor(self.p2p_potential, sources);
        VCosts {
            p2p: costs.p2p * gradient,
            p2p_potential_share: costs.p2p_potential_share * potential / gradient,
            ..costs
        }
    }

    /// `costs` for `sources`: the P2L per source point by [`p2l`](Self::p2l)'s factor; M2P, per
    /// target point, as it is.
    pub fn wx_costs(&self, costs: WxCosts, sources: SourceType) -> WxCosts {
        let f = Self::factor(self.p2l, sources);
        WxCosts {
            p2l: costs.p2l.map(|c| c * f),
            ..costs
        }
    }

    /// `costs` for `sources`, with or without `gradients`: P2P per interaction, P2M and P2L per
    /// source point by their factors (the P2P's potential alone by
    /// [`p2p_potential`](Self::p2p_potential)'s, as [`HelmholtzCosts::level_costs`] charges it the
    /// potential share).
    pub fn helmholtz_costs(
        &self,
        costs: HelmholtzCosts,
        sources: SourceType,
        gradients: bool,
    ) -> HelmholtzCosts {
        let p2p = if gradients {
            self.p2p
        } else {
            self.p2p_potential
        };
        let (p2m, p2l) = (
            Self::factor(self.p2m, sources),
            Self::factor(self.p2l, sources),
        );
        HelmholtzCosts {
            p2p: costs.p2p * Self::factor(p2p, sources),
            p2m: costs.p2m.map(|c| c * p2m),
            p2l: costs.p2l.map(|c| c * p2l),
            ..costs
        }
    }
}

/// [`DipolePrices`] of x86's AVX-512 on the complex path (measured at real k; complex k takes them; Helmholtz CH9.0c2b): P2P the median of the
/// in-FMM ratios over the counted levels (CH9.0c2b), P2M's with the batched dipole P2M (Helmholtz
/// CH9.0c3), the potential's P2P CH9.0c2a's per pair (f64); P2L, which
/// no level ran enough of to measure, the P2P's, so that the X rule's choice is the charges'
/// (tetraleaf-validate/results/helmholtz-ch9-0c2b.md, helmholtz-ch9-0c3.md).
pub const DIPOLE_PRICES_X86: DipolePrices = DipolePrices {
    p2p: 1.309,
    p2p_potential: 1.18,
    p2m: 2.074,
    p2l: 1.309,
};

/// [`DipolePrices`] of x86's AVX2 on the complex path (with the AVX2 kernels, `--p2p avx2`; Helmholtz CH9.0c2b): P2P the median of the
/// in-FMM ratios over the counted levels (CH9.0c2b), P2M's with the batched dipole P2M (Helmholtz
/// CH9.0c3), the potential's P2P CH9.0c2a's per pair (f64); P2L, which
/// no level ran enough of to measure, the P2P's, so that the X rule's choice is the charges'
/// (tetraleaf-validate/results/helmholtz-ch9-0c2b.md, helmholtz-ch9-0c3.md).
pub const DIPOLE_PRICES_AVX2: DipolePrices = DipolePrices {
    p2p: 1.592,
    p2p_potential: 1.07,
    p2m: 2.084,
    p2l: 1.592,
};

/// [`DipolePrices`] of NEON on the complex path (other NEON machines take them unmeasured; Helmholtz CH9.0c2b): P2P the median of the
/// in-FMM ratios over the counted levels (CH9.0c2b), P2M's with the batched dipole P2M (Helmholtz
/// CH9.0c3), the potential's P2P CH9.0c2a's per pair (f64); P2L, which
/// no level ran enough of to measure, the P2P's, so that the X rule's choice is the charges'
/// (tetraleaf-validate/results/helmholtz-ch9-0c2b.md, helmholtz-ch9-0c3.md).
pub const DIPOLE_PRICES_NEON: DipolePrices = DipolePrices {
    p2p: 1.349,
    p2p_potential: 1.11,
    p2m: 2.347,
    p2l: 1.349,
};

/// [`DipolePrices`] of x86's AVX-512 on Yukawa (Helmholtz CH9.0c2b): P2P the median of the
/// in-FMM ratios over the counted levels (CH9.0c2b), P2M's with the batched dipole P2M (Helmholtz
/// CH9.0c3), the potential's P2P CH9.0c2a's per pair (f64); P2L, which
/// no level ran enough of to measure, the P2P's, so that the X rule's choice is the charges'
/// (tetraleaf-validate/results/helmholtz-ch9-0c2b.md, helmholtz-ch9-0c3.md).
pub const YUKAWA_DIPOLE_PRICES_X86: DipolePrices = DipolePrices {
    p2p: 1.45,
    p2p_potential: 1.26,
    p2m: 1.801,
    p2l: 1.45,
};

/// [`DipolePrices`] of x86's AVX2 on Yukawa (with the AVX2 kernels; Helmholtz CH9.0c2b): P2P the median of the
/// in-FMM ratios over the counted levels (CH9.0c2b), P2M's with the batched dipole P2M (Helmholtz
/// CH9.0c3), the potential's P2P CH9.0c2a's per pair (f64); P2L, which
/// no level ran enough of to measure, the P2P's, so that the X rule's choice is the charges'
/// (tetraleaf-validate/results/helmholtz-ch9-0c2b.md, helmholtz-ch9-0c3.md).
pub const YUKAWA_DIPOLE_PRICES_AVX2: DipolePrices = DipolePrices {
    p2p: 1.284,
    p2p_potential: 1.22,
    p2m: 1.814,
    p2l: 1.284,
};

/// [`DipolePrices`] of NEON on Yukawa (other NEON machines take them unmeasured; Helmholtz CH9.0c2b): P2P the median of the
/// in-FMM ratios over the counted levels (CH9.0c2b), P2M's with the batched dipole P2M (Helmholtz
/// CH9.0c3), the potential's P2P CH9.0c2a's per pair (f64); P2L, which
/// no level ran enough of to measure, the P2P's, so that the X rule's choice is the charges'
/// (tetraleaf-validate/results/helmholtz-ch9-0c2b.md, helmholtz-ch9-0c3.md).
pub const YUKAWA_DIPOLE_PRICES_NEON: DipolePrices = DipolePrices {
    p2p: 1.321,
    p2p_potential: 1.15,
    p2m: 1.862,
    p2l: 1.321,
};

/// The [`DipolePrices`] of the machine class of `isa` for k's `kind` (Helmholtz CH9.0c2b): NEON's,
/// AVX2's, or x86's (AVX-512's, also the scalar ISA's), Yukawa's own on Yukawa.
pub fn dipole_prices_for(kind: WavenumberKind, machine: impl Into<Machine>) -> DipolePrices {
    let class = MachineClass::of(machine).constants();
    match kind {
        WavenumberKind::Yukawa => class.yukawa_dipoles,
        _ => class.dipoles,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cost::{KindCounts, LevelCounts};
    use crate::fmm::OperatorKind;
    use crate::operator::Isa;

    /// Constants that make each form's terms easy to read: 1 for every first constant, 2 for
    /// every second and so on.
    const SIMPLE: HelmholtzCosts = HelmholtzCosts {
        p2m: [1.0, 2.0],
        l2p: [3.0, 4.0],
        p2l: [5.0, 6.0],
        m2p: [7.0, 8.0],
        m2m: [1.0, 2.0, 3.0, 4.0, 5.0],
        l2l: [6.0, 7.0, 8.0, 9.0, 10.0],
        m2m_knees: [0.0; 4],
        l2l_knees: [0.0; 4],
        p2p: 0.5,
        rotation: 2.0,
        diagonal_box: [1.0, 3.0],
        diagonal_pair: [2.0, 5.0],
        diagonal_step: [0.0, 0.0],
        diagonal_cache: [0.0, 0.0],
        plane_wave: [1.0, 2.0, 3.0],
        batched: 0.25,
        batched_step: [0.0, 0.0],
        batched_call: 0.0,
        dense: 0.75,
        dense_step: [0.0, 0.0],
    };

    fn level(degree: usize, translation: usize, m2l: LevelM2l) -> LevelWork {
        LevelWork {
            v_boxes: 0,
            degree,
            translation,
            m2l,
            skipped: [false; 8],
        }
    }

    #[test]
    fn every_constant_is_finite_and_non_negative() {
        for costs in [
            HELMHOLTZ_COSTS_X86,
            HELMHOLTZ_COSTS_AVX2,
            HELMHOLTZ_COSTS_NEON,
        ] {
            assert!(costs.to_array().iter().all(|c| c.is_finite() && *c >= 0.0));
        }
        assert_eq!(helmholtz_costs(Isa::Neon), HELMHOLTZ_COSTS_NEON);
        assert_eq!(helmholtz_costs(Isa::Avx2), HELMHOLTZ_COSTS_AVX2);
        assert_eq!(helmholtz_costs(Isa::Avx512), HELMHOLTZ_COSTS_X86);
        assert_eq!(helmholtz_costs(Isa::Scalar), HELMHOLTZ_COSTS_X86);
        // AVX2 is x86's but its P2P (Helmholtz CHA.7d3).
        let avx2 = HelmholtzCosts {
            p2p: HELMHOLTZ_COSTS_X86.p2p,
            ..HELMHOLTZ_COSTS_AVX2
        };
        assert_eq!(avx2, HELMHOLTZ_COSTS_X86);
        assert_ne!(HELMHOLTZ_COSTS_AVX2.p2p, HELMHOLTZ_COSTS_X86.p2p);
        // Every field in `to_array`: the last is the diagonal form's cache threshold.
        let mut last = SIMPLE;
        last.diagonal_cache = [0.0, 7.0];
        assert_eq!(last.to_array()[HELMHOLTZ_COST_CONSTANTS - 1], 7.0);
    }

    #[test]
    fn translations_by_the_two_degrees() {
        let t = [1.0, 2.0, 3.0, 4.0, 5.0];
        let none = [0.0; 4];
        // Both degrees zero: `zero`; one zero: `top` Q³ at the other's; else a + b Q³ + c q³.
        assert_eq!(HelmholtzCosts::translation(t, none, 0, 0), 5.0);
        assert_eq!(HelmholtzCosts::translation(t, none, 0, 9), 4.0 * 1000.0);
        assert_eq!(HelmholtzCosts::translation(t, none, 9, 0), 4.0 * 1000.0);
        assert_eq!(
            HelmholtzCosts::translation(t, none, 9, 4),
            1.0 + 2000.0 + 3.0 * 125.0
        );
        assert_eq!(
            HelmholtzCosts::translation(t, none, 4, 9),
            1.0 + 2000.0 + 3.0 * 125.0
        );
        // The terms above a degree (Helmholtz CHA.7d3): h max(0, Q³ − K³) on the translations
        // between levels with expansions, h' max(0, Q³ − K'³) on `top`; nothing at or below K.
        let knees = [0.5, 8.0, 0.25, 6.0];
        assert_eq!(
            HelmholtzCosts::translation(t, knees, 9, 4),
            1.0 + 2000.0 + 3.0 * 125.0 + 0.5 * (1000.0 - 512.0)
        );
        assert_eq!(
            HelmholtzCosts::translation(t, knees, 6, 4),
            1.0 + 2.0 * 343.0 + 3.0 * 125.0
        );
        assert_eq!(
            HelmholtzCosts::translation(t, knees, 0, 9),
            4.0 * 1000.0 + 0.25 * (1000.0 - 216.0)
        );
        assert_eq!(HelmholtzCosts::translation(t, knees, 4, 0), 4.0 * 125.0);
        assert_eq!(HelmholtzCosts::translation(t, knees, 0, 0), 5.0);
    }

    #[test]
    fn the_forms_per_level() {
        // Levels 0 and 1 without expansions, then degrees 9 (q = 10) and 4 (q = 5).
        let levels = [
            level(0, 0, LevelM2l::Rotation),
            level(0, 0, LevelM2l::Rotation),
            level(9, 9, LevelM2l::Diagonal { share: 0.25 }),
            level(4, 4, LevelM2l::PlaneWave { waves: 6 }),
        ];
        let costs = SIMPLE.level_costs(&levels, true);
        assert_eq!(costs.len(), 4);
        let at = |l: usize, kind: OperatorKind| costs[l].alpha[kind as usize];
        // Leaf operators a + b q².
        assert_eq!(at(2, OperatorKind::P2m), 1.0 + 2.0 * 100.0);
        assert_eq!(at(3, OperatorKind::L2p), 3.0 + 4.0 * 25.0);
        assert_eq!(at(3, OperatorKind::P2l), 5.0 + 6.0 * 25.0);
        assert_eq!(at(3, OperatorKind::M2p), 7.0 + 8.0 * 25.0);
        // M2M of level 1 (parent) into level 2's degree: `top`; of level 2 into 3: both degrees.
        // Level 0 has no L2L.
        assert_eq!(at(0, OperatorKind::M2m), 5.0);
        assert_eq!(at(0, OperatorKind::L2l), 0.0);
        assert_eq!(at(1, OperatorKind::L2l), 10.0);
        assert_eq!(at(1, OperatorKind::M2m), 4.0 * 1000.0);
        assert_eq!(at(2, OperatorKind::M2m), 1.0 + 2000.0 + 3.0 * 125.0);
        // L2L of level 2 (child) from level 1: `top`; of level 3 from level 2: both.
        assert_eq!(at(2, OperatorKind::L2l), 9.0 * 1000.0);
        assert_eq!(at(3, OperatorKind::L2l), 6.0 + 7000.0 + 8.0 * 125.0);
        // The diagonal level: a quarter of its pairs diagonal, the rest RCR's b q³.
        let pair = 100.0 * (2.0 + 5.0 * 10.0);
        assert_eq!(at(2, OperatorKind::M2l), 0.25 * pair + 0.75 * 2.0 * 1000.0);
        assert_eq!(costs[2].m2l_box, 100.0 * (1.0 + 3.0 * 10.0));
        // The waves: c W per pair, W (a q² + b) per box.
        assert_eq!(at(3, OperatorKind::M2l), 3.0 * 6.0);
        assert_eq!(costs[3].m2l_box, 6.0 * (25.0 + 2.0));
        // P2P per interaction, its potential share without gradients.
        assert_eq!(at(3, OperatorKind::P2p), 0.5);
        let potential = SIMPLE.level_costs(&levels, false);
        assert_eq!(
            potential[3].alpha[OperatorKind::P2p as usize],
            0.5 * V_P2P_POTENTIAL_SHARE
        );
        // Batched and Dense b q⁴, RCR b q³.
        for (m2l, expected) in [
            (LevelM2l::Batched, 0.25 * 625.0),
            (LevelM2l::Dense, 0.75 * 625.0),
            (LevelM2l::Rotation, 2.0 * 125.0),
        ] {
            let costs = SIMPLE.level_costs(&[level(4, 4, m2l)], true);
            assert_eq!(costs[0].alpha[OperatorKind::M2l as usize], expected);
            assert_eq!(costs[0].m2l_box, 0.0);
        }
    }

    #[test]
    fn skipped_calls_cost_nothing_and_cost_is_the_weighted_sum() {
        let mut pruned = level(4, 4, LevelM2l::PlaneWave { waves: 6 });
        pruned.skipped = OperatorKind::ALL.map(|kind| kind != OperatorKind::P2p);
        let costs = SIMPLE.level_costs(&[pruned], true)[0];
        assert_eq!(costs.m2l_box, 0.0);
        for kind in OperatorKind::ALL {
            let expected = if kind == OperatorKind::P2p { 0.5 } else { 0.0 };
            assert_eq!(costs.alpha[kind as usize], expected);
        }
        let costs = SIMPLE.level_costs(&[level(4, 4, LevelM2l::PlaneWave { waves: 6 })], true)[0];
        let mut kinds = KindCounts::default();
        kinds.add(OperatorKind::M2l, 10);
        kinds.add(OperatorKind::P2p, 4);
        let counts = LevelCounts { kinds, v_boxes: 2 };
        assert_eq!(costs.cost(&counts), 10.0 * 18.0 + 4.0 * 0.5 + 2.0 * 162.0);
        // Batched's per-call term (Helmholtz CHA.7d3): once on a rank with boxes with a V row,
        // never without; 0 on a skipped M2L.
        let mut batched = SIMPLE;
        batched.batched_call = 3.0;
        let costs = batched.level_costs(&[level(4, 4, LevelM2l::Batched)], true)[0];
        assert_eq!(costs.m2l_call, 3.0 * 625.0);
        assert_eq!(costs.m2l_boxes(0), 0.0);
        assert_eq!(costs.m2l_boxes(5), 3.0 * 625.0);
        assert_eq!(
            costs.cost(&counts),
            10.0 * 0.25 * 625.0 + 4.0 * 0.5 + 3.0 * 625.0
        );
        let mut skipped = level(4, 4, LevelM2l::Batched);
        skipped.skipped[OperatorKind::M2l as usize] = true;
        assert_eq!(batched.level_costs(&[skipped], true)[0].m2l_call, 0.0);
        for m2l in [LevelM2l::Dense, LevelM2l::Rotation] {
            assert_eq!(
                batched.level_costs(&[level(4, 4, m2l)], true)[0].m2l_call,
                0.0
            );
        }
    }

    #[test]
    fn the_cache_term_sets_in_at_its_signatures() {
        // Helmholtz CHA.7d5: s q² per diagonal pair where the level's boxes with a V row × q² reach K,
        // nothing below, nothing off the diagonal form.
        let mut costs = SIMPLE;
        costs.diagonal_cache = [3.0, 1000.0];
        let m2l = |boxes: u64, m2l: LevelM2l| {
            let level = LevelWork {
                v_boxes: boxes,
                ..level(9, 9, m2l)
            };
            costs.level_costs(&[level], true)[0].alpha[OperatorKind::M2l as usize]
        };
        let all = LevelM2l::Diagonal { share: 1.0 };
        let base = 100.0 * (2.0 + 5.0 * 10.0);
        // q = 10: 10 boxes give 1000 values, 9 give 900.
        assert_eq!(m2l(10, all), base + 3.0 * 100.0);
        assert_eq!(m2l(9, all), base);
        assert_eq!(m2l(0, all), base);
        assert_eq!(m2l(10, LevelM2l::Rotation), m2l(0, LevelM2l::Rotation));
    }

    #[test]
    fn the_steps_set_in_at_their_degree() {
        // Helmholtz CHA.7d3: the diagonal form's s q² per diagonal pair, Batched's and Dense's s q⁴
        // per pair, each where q ≥ K (q = p + 1), nothing below.
        let mut costs = SIMPLE;
        costs.diagonal_step = [4.0, 10.0];
        costs.batched_step = [0.5, 5.0];
        costs.dense_step = [0.125, 6.0];
        let m2l = |p: usize, m2l: LevelM2l| {
            costs.level_costs(&[level(p, p, m2l)], true)[0].alpha[OperatorKind::M2l as usize]
        };
        let all = LevelM2l::Diagonal { share: 1.0 };
        assert_eq!(m2l(9, all), 100.0 * (2.0 + 5.0 * 10.0) + 4.0 * 100.0);
        assert_eq!(m2l(8, all), 81.0 * (2.0 + 5.0 * 9.0));
        // A half of the pairs diagonal: the step on that half only.
        let half = LevelM2l::Diagonal { share: 0.5 };
        assert_eq!(
            m2l(9, half),
            0.5 * (100.0 * (2.0 + 5.0 * 10.0) + 400.0) + 0.5 * 2.0 * 1000.0
        );
        assert_eq!(m2l(4, LevelM2l::Batched), (0.25 + 0.5) * 625.0);
        assert_eq!(m2l(3, LevelM2l::Batched), 0.25 * 256.0);
        assert_eq!(m2l(5, LevelM2l::Dense), (0.75 + 0.125) * 1296.0);
        assert_eq!(m2l(4, LevelM2l::Dense), 0.75 * 625.0);
    }

    /// The cut's weight of a block is Σ_l `LevelCosts::cost` of its levels without the per-call
    /// term (Helmholtz CHA.7e2).
    #[test]
    fn block_weights_are_the_level_costs_without_the_call() {
        let costs = LevelCosts {
            alpha: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0],
            m2l_box: 10.0,
            m2l_call: 1000.0,
        };
        let mut level = LevelCounts::default();
        for (kind, count) in OperatorKind::ALL.into_iter().zip(1..) {
            level.kinds.add(kind, count);
        }
        level.v_boxes = 2;
        let empty = LevelCounts::default();
        let blocks = vec![vec![level, empty], vec![empty, empty], vec![level, level]];
        let weights = block_weights(&blocks, &[costs, costs]);
        // Σ_k k (k + 1) for k = 0..8 is 1·1 + 2·2 + … + 8·8 = 204, plus 2 boxes × 10.
        let one = 204.0 + 20.0;
        assert_eq!(costs.cost(&level), one + 1000.0);
        assert_eq!(weights, vec![one, 0.0, 2.0 * one]);
    }

    /// The weight of a shared ancestor's rows (Helmholtz CH8.6b): L2L per row, M2L per V pair and
    /// per box with a V row, P2L per source point at the leaf size given, nothing per call.
    #[test]
    fn the_global_weight_is_its_rows_cost() {
        let costs = LevelCosts {
            alpha: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0],
            m2l_box: 10.0,
            m2l_call: 1000.0,
        };
        // L2L α 5, M2L α 3 × 20 pairs + 10, P2L α 4 × 2 leaves × 16 points.
        assert_eq!(global_weight(&costs, (true, 20, 2), 16), 5 + 60 + 10 + 128);
        assert_eq!(global_weight(&costs, (true, 0, 0), 16), 5);
        assert_eq!(global_weight(&costs, (false, 0, 0), 16), 0);
        // Rounded to the nearest nanosecond.
        let half = LevelCosts {
            alpha: [0.0, 0.0, 0.4, 0.0, 0.0, 0.0, 0.0, 0.0],
            ..costs
        };
        assert_eq!(global_weight(&half, (false, 3, 0), 16), 11);
    }

    /// The dipoles' prices (Helmholtz CH9.0c2b): × 1 for charges, × r for dipoles, × (1 + r) for
    /// both, on the P2P, P2M and P2L prices only; `SAME` prices dipoles as charges; the crossovers
    /// move by the ratios of the factors.
    #[test]
    fn the_dipoles_prices() {
        let prices = DipolePrices {
            p2p: 1.5,
            p2p_potential: 1.25,
            p2m: 4.0,
            p2l: 2.0,
        };
        for sources in [
            SourceType::Charges,
            SourceType::Dipoles,
            SourceType::ChargesAndDipoles,
        ] {
            assert_eq!(
                DipolePrices::SAME.v_costs(V_COSTS_X86, SourceType::Charges),
                V_COSTS_X86
            );
            assert_eq!(
                DipolePrices::SAME.v_costs(V_COSTS_X86, SourceType::Dipoles),
                V_COSTS_X86
            );
            let charge = |r: f64| DipolePrices::factor(r, sources);
            let v = prices.v_costs(V_COSTS_X86, sources);
            assert_eq!(v.p2p, V_COSTS_X86.p2p * charge(1.5));
            assert!(
                (v.p2p * v.p2p_potential_share
                    - V_COSTS_X86.p2p * V_COSTS_X86.p2p_potential_share * charge(1.25))
                .abs()
                    < 1e-12
            );
            assert_eq!(
                (v.rotation, v.batched),
                (V_COSTS_X86.rotation, V_COSTS_X86.batched)
            );
            let wx = prices.wx_costs(WX_COSTS_X86, sources);
            assert_eq!(wx.m2p, WX_COSTS_X86.m2p);
            assert_eq!(wx.p2l, WX_COSTS_X86.p2l.map(|c| c * charge(2.0)));
            let [w, x] = wx_crossovers(&wx, &v, 10);
            let [w0, x0] = wx_crossovers(&WX_COSTS_X86, &V_COSTS_X86, 10);
            assert!((w - w0 / charge(1.5)).abs() < 1e-9 * w0);
            assert!((x - x0 * charge(2.0) / charge(1.5)).abs() < 1e-9 * x0);
            let v0 = v_crossover(&V_COSTS_X86, HelmholtzM2l::Rotation, 10, true);
            let v1 = v_crossover(&v, HelmholtzM2l::Rotation, 10, true);
            assert!((v1 - v0 / charge(1.5)).abs() < 1e-9 * v0);
            for gradients in [false, true] {
                let c = prices.helmholtz_costs(SIMPLE, sources, gradients);
                let r = if gradients { 1.5 } else { 1.25 };
                assert_eq!(c.p2p, SIMPLE.p2p * charge(r));
                assert_eq!(c.p2m, SIMPLE.p2m.map(|x| x * charge(4.0)));
                assert_eq!(c.p2l, SIMPLE.p2l.map(|x| x * charge(2.0)));
                assert_eq!((c.l2p, c.m2p, c.m2m), (SIMPLE.l2p, SIMPLE.m2p, SIMPLE.m2m));
                let same = DipolePrices::SAME.helmholtz_costs(SIMPLE, sources, gradients);
                assert_eq!(same.p2p, SIMPLE.p2p * DipolePrices::factor(1.0, sources));
            }
        }
        assert_eq!(DipolePrices::factor(3.0, SourceType::Charges), 1.0);
        assert_eq!(DipolePrices::factor(3.0, SourceType::Dipoles), 3.0);
        assert_eq!(
            DipolePrices::factor(3.0, SourceType::ChargesAndDipoles),
            4.0
        );
    }

    /// The measured ratios per class and kind (Helmholtz CH9.0c2b).
    #[test]
    fn the_measured_dipole_prices() {
        assert_eq!(
            dipole_prices_for(WavenumberKind::Yukawa, Isa::Neon),
            YUKAWA_DIPOLE_PRICES_NEON
        );
        assert_eq!(
            dipole_prices_for(WavenumberKind::Complex, Isa::Avx2),
            DIPOLE_PRICES_AVX2
        );
        assert_eq!(
            dipole_prices_for(WavenumberKind::Real, Isa::Scalar),
            DIPOLE_PRICES_X86
        );
        for kind in [WavenumberKind::Real, WavenumberKind::Yukawa] {
            for isa in [Isa::Neon, Isa::Avx2, Isa::Avx512] {
                let p = dipole_prices_for(kind, isa);
                assert_eq!(p.p2l, p.p2p, "the unmeasured P2L takes the P2P's ratio");
                assert!(p.p2p > 1.0 && p.p2m > p.p2p, "{kind:?} {isa}");
            }
        }
    }
}
