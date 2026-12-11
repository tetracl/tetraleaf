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

use crate::helmholtz::{
    DiagonalCosts, DiagonalShape, HelmholtzM2l, LeafVShape, VLevelM2l, WavenumberKind,
    YukawaM2lCosts,
};
use crate::operator::Isa;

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

/// [`VCosts`] of x86 (AVX-512 and AVX2; measured on Kathleen, Xeon Gold 6248, one rank ×
/// 40 threads).
pub const V_COSTS_X86: VCosts = VCosts {
    p2p: 6.5,
    p2p_potential_share: V_P2P_POTENTIAL_SHARE,
    rotation: [800.0, 6.0],
    batched: 0.25,
    plane_wave: 30.0,
};

/// [`VCosts`] of NEON (measured on locust, Neoverse-V2, one rank × 72 threads; the M6 takes
/// them unmeasured).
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

/// [`WxCosts`] of x86 (AVX-512 and AVX2; measured on Kathleen, Xeon Gold 6248, one rank ×
/// 40 threads, P2L at p = 7, 15 and 32, M2P also at 11: tetraleaf-validate/results/helmholtz-ch4-0d3.md).
pub const WX_COSTS_X86: WxCosts = WxCosts {
    m2p: [274.0, 26.4],
    p2l: [339.0, 7.85],
};

/// [`WxCosts`] of NEON (measured on locust, Neoverse-V2, one rank × 72 threads, P2L at p = 7,
/// 15 and 32, M2P also at 11: tetraleaf-validate/results/helmholtz-ch4-0d3.md; the fitted M2P
/// constant term, −87 ns, set to 0; the M6 takes them unmeasured).
pub const WX_COSTS_NEON: WxCosts = WxCosts {
    m2p: [0.0, 20.2],
    p2l: [129.0, 5.67],
};

/// The [`WxCosts`] of the machine class of `isa` (NEON's for NEON, x86's otherwise).
pub fn wx_costs(isa: Isa) -> WxCosts {
    match isa {
        Isa::Neon => WX_COSTS_NEON,
        _ => WX_COSTS_X86,
    }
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

/// The [`VCosts`] of the machine class of `isa` (NEON's for NEON, x86's otherwise).
pub fn v_costs(isa: Isa) -> VCosts {
    match isa {
        Isa::Neon => V_COSTS_NEON,
        _ => V_COSTS_X86,
    }
}

/// [`VCosts`] of Yukawa's path on x86 (Helmholtz CH2.1d3c1; AVX-512 and AVX2, measured on AVX-512 on
/// Kathleen, Xeon Gold 6248, one rank × 40 threads, job 687127, 1,168 launches): its P2P per interaction
/// (`evaluate_yukawa`, one real charge column with gradients, f64; 0.79 of it without gradients) and
/// its M2L per V pair on one plane in and out (Rotation, Batched and the waves on Yukawa's tables),
/// fitted as [`V_COSTS_X86`] was, from the time saved per V pair removed and added per P2P interaction
/// on 1,416 levels (tetraleaf-validate/results/helmholtz-ch2-1d3c1.md). With complex charges every term counts two
/// columns, so the crossovers are the real charges'.
pub const YUKAWA_V_COSTS_X86: VCosts = VCosts {
    p2p: 4.4,
    p2p_potential_share: 0.79,
    rotation: [1700.0, 4.2],
    batched: 0.16,
    plane_wave: 50.0,
};

/// [`VCosts`] of Yukawa's path on NEON (Helmholtz CH2.1d3c1; measured on locust, Neoverse-V2, one rank
/// × 72 threads, 1,168 launches, 1,458 levels; the M6 takes them unmeasured), as [`YUKAWA_V_COSTS_X86`]
/// (0.76 of the P2P without gradients).
pub const YUKAWA_V_COSTS_NEON: VCosts = VCosts {
    p2p: 9.0,
    p2p_potential_share: 0.76,
    rotation: [270.0, 1.46],
    batched: 0.059,
    plane_wave: 15.0,
};

/// [`WxCosts`] of Yukawa's path on x86 (Helmholtz CH2.1d3c1; AVX-512 on Kathleen, one rank × 40 threads,
/// job 687127): M2P per target point and P2L per source point (`leaf::m2p_yukawa`, `leaf::p2l_yukawa`,
/// one real column with gradients, f64), fitted as [`WX_COSTS_X86`] was, at p = 7 to 33, on the levels
/// of the Rotation and Batched launches (a raised wave level runs them below its p_w).
pub const YUKAWA_WX_COSTS_X86: WxCosts = WxCosts {
    m2p: [580.0, 27.3],
    p2l: [330.0, 8.2],
};

/// [`WxCosts`] of Yukawa's path on NEON (Helmholtz CH2.1d3c1; locust, one rank × 72 threads; the fitted
/// M2P constant term, −47 ns, set to 0, as [`WX_COSTS_NEON`]'s; the M6 takes them unmeasured), as
/// [`YUKAWA_WX_COSTS_X86`].
pub const YUKAWA_WX_COSTS_NEON: WxCosts = WxCosts {
    m2p: [0.0, 15.0],
    p2l: [75.0, 4.7],
};

/// The [`VCosts`] of the machine class of `isa` for k's `kind` (Helmholtz CH2.1d3c1): Yukawa's own
/// ([`YUKAWA_V_COSTS_X86`], [`YUKAWA_V_COSTS_NEON`]) on Yukawa, [`v_costs`] (the complex path's,
/// CH4.0d2) on real and complex k.
pub fn v_costs_for(kind: WavenumberKind, isa: Isa) -> VCosts {
    match (kind, isa) {
        (WavenumberKind::Yukawa, Isa::Neon) => YUKAWA_V_COSTS_NEON,
        (WavenumberKind::Yukawa, _) => YUKAWA_V_COSTS_X86,
        _ => v_costs(isa),
    }
}

/// The [`WxCosts`] of the machine class of `isa` for k's `kind` (Helmholtz CH2.1d3c1): Yukawa's own
/// on Yukawa, [`wx_costs`] (the complex path's, CH4.0d3) on real and complex k.
pub fn wx_costs_for(kind: WavenumberKind, isa: Isa) -> WxCosts {
    match (kind, isa) {
        (WavenumberKind::Yukawa, Isa::Neon) => YUKAWA_WX_COSTS_NEON,
        (WavenumberKind::Yukawa, _) => YUKAWA_WX_COSTS_X86,
        _ => wx_costs(isa),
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

/// The crossover of n_s n_t after the plan on a level that runs `m2l` at degree `p` with V
/// lists `shape` (Helmholtz CH4.3b2b, [`VAfterPlan`]): the M2L's thread time per pair over the
/// P2P's per interaction, with or without gradients. The diagonal form's pair and the waves'
/// cost per box with a V row from the time rule's `diagonal` costs (the waves' over the
/// level's pairs, their mean per pair; 0 on a level without pairs), RCR's pair from `v`'s
/// (as [`v_crossover`]). A function of its arguments alone (constraint 9).
///
/// [`VAfterPlan`]: crate::helmholtz::VAfterPlan
pub fn v_after_plan_crossover(
    v: &VCosts,
    diagonal: &DiagonalCosts,
    m2l: VLevelM2l,
    p: usize,
    shape: &DiagonalShape,
    gradients: bool,
) -> f64 {
    let pair = match m2l {
        VLevelM2l::Waves => {
            let pairs: u64 = shape.class_pairs.iter().sum();
            if pairs == 0 {
                return 0.0;
            }
            DiagonalCosts::unit(diagonal.plane_wave, p) * shape.targets as f64 / pairs as f64
        }
        VLevelM2l::Form => DiagonalCosts::unit(diagonal.pair, p),
        VLevelM2l::Rcr => return v_crossover(v, HelmholtzM2l::Rotation, p, gradients),
    };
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
