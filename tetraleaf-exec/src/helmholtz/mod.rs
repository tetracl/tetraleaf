//! The Helmholtz family's builder (docs/design/helmholtz-fmm-proposal.md §6.1, §6.3): the
//! wavenumber k and its kind (CONVENTIONS §3.15), and the leaf rule of proposal §3.7.
//!
//! [`Wavenumber::new`] classifies k = Re k + i Im k as CONVENTIONS §3.15 ("Kernel and
//! factors", "Inputs and outputs") states: Yukawa for Re k = 0, real for Im k = 0,
//! complex otherwise; k = 0, Re k < 0 and Im k < 0 are rejected.
//!
//! The leaf rule (proposal §3.7, Helmholtz CH3.0b): every box that holds a point and is
//! wider than c_leaf λ is refined, in addition to the points-per-leaf rule, so that every
//! leaf that holds a point lies on a low-frequency level and every P2P pair within about
//! 2√3 c_leaf λ. Empty leaves are refined only as completeness and the 2:1 balance
//! require, so they may be wider: they hold no point and no expansion. In
//! `tetraleaf-octree`'s key space that width is a level: [`rules::min_leaf_level`] gives the shallowest
//! level whose boxes are at most c_leaf λ wide, which the builder passes to
//! `tetraleaf_octree::OctreeOptions::with_min_leaf_level`. The level depends on k, the global
//! domain and c_leaf only, never on a rank's share of the points (proposal §2, constraint
//! 9), so every rank finds the same one. Yukawa has no wavelength and no rule.
//!
//! [`Densities`] (Helmholtz CH3.0c, submodule [`densities`]) fixes the path of an FMM, its
//! leaf chunks and expansion sizes, the complex charges in and the split potentials and
//! gradients out, with the leaf's own P2M and L2P.
//!
//! [`Degrees`] and [`rules::degree`] (Helmholtz CH3.1a, submodule [`degree`](mod@degree)) give the
//! degree of each level: a rule at a tolerance (calibrated in the full FMM, Helmholtz
//! CH3.3), or degrees named per level.
//! [`HelmholtzOperator`] (CH3.1a, submodule [`operator`]) is the operator of the plan for
//! real and complex k, and for Yukawa since CH2.1b: RCR on every level with the per-level tables of
//! `tetraleaf_tables::helmholtz`, the leaf operators of [`Densities`] and `tetraleaf-ref`, and
//! P2P by the vectorised kernel of `tetraleaf-simd` or the reference (CH3.4c).
//!
//! [`HelmholtzFmmBuilder`] and [`HelmholtzFmm`] (Helmholtz CH3.1b, submodule
//! [`fmm`](mod@fmm)) are the FMM on any number of ranks: the point pipeline of `Fmm` with
//! the leaf rule and the Helmholtz operator.
//!
//! [`Pruning`] and [`rules::pruned_levels`] (Helmholtz CH2.3a, submodule [`pruning`]) prune Yukawa's
//! coarse levels, whose far field the kernel's decay makes negligible (proposal §5.5), by default
//! at θ_D = [`rules::DEFAULT_PRUNING_THRESHOLD`] since Helmholtz CH2.3c.
//!
//! The module re-exports its submodules' types; their constants and rule functions (the
//! defaults, the cost tables per machine class, the degree, near-field and M2L rules) are in
//! [`rules`] (Helmholtz CHA.5e), with the leaf rule ([`rules::D11_C_LEAF`],
//! [`rules::min_leaf_level`]).
//!
//! The module is MPI-free but for [`fmm`](mod@fmm).

mod batched;
pub mod degree;
pub mod densities;
#[cfg(feature = "gpu")]
pub mod device;
pub mod fmm;
pub(crate) mod machine;
pub use machine::Machine;
mod names;
mod near;
mod node_signatures;
mod node_tables;
pub mod operator;
pub mod pruning;
pub mod rules;

use std::f64::consts::TAU;

use thiserror::Error;

pub use crate::operator::SourceType;
pub use degree::{
    ComplexDegrees, ComplexTerm, DegreeError, DegreeRule, Degrees, FieldNorm, LevelTolerances,
    PotentialDegrees, ResolvedDegrees, SparseLeaves, TreeShape, YukawaTerm,
};
pub use densities::{
    ChargeKind, Charges, Densities, DensityError, Dipoles, HelmholtzSources, LeafScratch, Output,
    Split,
};
pub use fmm::{
    DipolePrices, DipolePricing, ExchangeValues, FormChoice, GlobalAssignment, GlobalLocalsReport,
    HelmholtzBuildTimings, HelmholtzCosts, HelmholtzFmm, HelmholtzFmmBuilder, HelmholtzFmmError,
    HelmholtzReport, HelmholtzTuning, LeafVShape, LevelCosts, LevelM2l, LevelMemory, LevelWork,
    MultipoleBuffers, PointsPerThread, TableBuildCosts, TableStores, TopBytes, TopCap, VAfterPlan,
    VCosts, VNear, VRaisedPrice, WorkPerThread, WxCosts, WxNear, YukawaVPrice,
};
pub use names::UnknownSetting;
pub use node_tables::NodeTables;
pub use operator::{
    BatchedRows, DampingFactor, DiagonalCosts, DiagonalCounts, DiagonalShape, DiagonalTimes,
    DiagonalTolerance, HelmholtzDiagonal, HelmholtzM2l, HelmholtzOperator, HelmholtzPhiStep,
    LevelFormChoice, LevelShape, M2lOverride, ModelledTableBuilds, OperatorError, OverrideError,
    OverrideM2l, PlaneWaveCounts, PlaneWavePrecision, PlaneWaveRaise, PlaneWaveSplit,
    PlaneWaveTimes, RangeError, RangeLimit, RcrCounts, RcrSplit, Regime, TableTimings,
    TransferBuild, WaveFloor, WaveLevelChoice, Width, YukawaLevelShape, YukawaM2lCosts,
    YukawaWaveChoice,
};
pub use operator::{Built, TableState, Unbuilt};
pub use pruning::{Pruning, PruningError};

/// The kind of a wavenumber (CONVENTIONS §3.15, "Kernel and factors").
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum WavenumberKind {
    /// Real k > 0: the oscillating kernel e^{ikr}/(4πr).
    Real,
    /// Complex k with Re k > 0 and Im k > 0: oscillating and decaying like e^{−Im(k) r}.
    Complex,
    /// Yukawa (modified Helmholtz), k = iκ with κ > 0: the kernel e^{−κr}/(4πr).
    Yukawa,
}

/// Why a wavenumber is rejected (CONVENTIONS §3.15, "Kernel and factors").
#[derive(Clone, Copy, Debug, Error, PartialEq)]
pub enum WavenumberError {
    /// A part is NaN or infinite.
    #[error("the wavenumber must be finite, got {re} + {im}i")]
    NotFinite {
        /// Re k.
        re: f64,
        /// Im k.
        im: f64,
    },
    /// k = 0 is the Laplace FMM, not a Helmholtz case.
    #[error("k = 0 is the Laplace kernel, not a Helmholtz case")]
    Zero,
    /// Re k < 0: incoming waves.
    #[error("Re k must not be negative (incoming waves), got {re}")]
    Incoming {
        /// Re k.
        re: f64,
    },
    /// Im k < 0: a kernel that grows with distance.
    #[error("Im k must not be negative (a growing kernel), got {im}")]
    Growing {
        /// Im k.
        im: f64,
    },
}

/// A validated wavenumber k = Re k + i Im k with Re k ≥ 0, Im k ≥ 0 and k ≠ 0, and its
/// kind (CONVENTIONS §3.15).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wavenumber {
    re: f64,
    im: f64,
    kind: WavenumberKind,
}

impl Wavenumber {
    /// Classifies k = `re` + i `im`: [`WavenumberKind::Yukawa`] for Re k = 0,
    /// [`WavenumberKind::Real`] for Im k = 0, [`WavenumberKind::Complex`] otherwise. A
    /// signed zero counts as zero and is stored as +0.
    ///
    /// # Errors
    ///
    /// In this order: [`WavenumberError::NotFinite`] if a part is NaN or infinite;
    /// [`WavenumberError::Zero`] for k = 0; [`WavenumberError::Incoming`] for Re k < 0;
    /// [`WavenumberError::Growing`] for Im k < 0.
    pub fn new(re: f64, im: f64) -> Result<Self, WavenumberError> {
        if !(re.is_finite() && im.is_finite()) {
            return Err(WavenumberError::NotFinite { re, im });
        }
        if re == 0.0 && im == 0.0 {
            return Err(WavenumberError::Zero);
        }
        if re < 0.0 {
            return Err(WavenumberError::Incoming { re });
        }
        if im < 0.0 {
            return Err(WavenumberError::Growing { im });
        }
        // `x + 0.0` turns −0 into +0 and leaves every other value as it is.
        let (re, im) = (re + 0.0, im + 0.0);
        let kind = if re == 0.0 {
            WavenumberKind::Yukawa
        } else if im == 0.0 {
            WavenumberKind::Real
        } else {
            WavenumberKind::Complex
        };
        Ok(Self { re, im, kind })
    }

    /// Re k.
    pub fn re(&self) -> f64 {
        self.re
    }

    /// Im k.
    pub fn im(&self) -> f64 {
        self.im
    }

    /// The kind of k.
    pub fn kind(&self) -> WavenumberKind {
        self.kind
    }

    /// The wavelength λ = 2π / Re k, or `None` for Yukawa. For complex k it is the
    /// wavelength of the oscillation; Im k only damps it.
    pub fn wavelength(&self) -> Option<f64> {
        match self.kind {
            WavenumberKind::Yukawa => None,
            WavenumberKind::Real | WavenumberKind::Complex => Some(TAU / self.re),
        }
    }
}
