//! Machine classes and their calibration tables for the Helmholtz FMM.
//!
//! [`MachineClass::of`] maps a backend and column ISA to one [`MachineConstants`] table
//! for all rule functions (proposal §2, constraint 9). CUDA uses the NEON table even on
//! x86 hosts. A full host fallback uses the host class. The x86 calibrations use Xeon Gold
//! 6248, the NEON ones Neoverse-V2 and, for Batched crossovers and m*, Apple silicon.
//! The calibration records accompany the constants.
//!
//! The classes do not share one partition of the ISAs, and the tables below say so where they
//! differ: the scalar kernel, unmeasured for most constants, takes x86's costs (the near rules, the
//! time rule, the cost model, the dipoles' prices, the points per leaf) but NEON's Yukawa M2L costs
//! and m* tables, and its own Batched and Yukawa crossovers; AVX2 takes x86's near-rule and time-rule
//! costs, its own cost model, dipole prices, Yukawa M2L costs, m* tables (Yukawa's too) and two-plane
//! crossover, NEON's one-plane crossover and AVX-512's Yukawa crossover (14).
//!
//! Unrecognised ISAs use NEON's table.
//! `tests/helmholtz/machine.rs` pins every function to these choices.
//!
//! Laplace's counterpart is `crate::cost::CALIBRATIONS` (its α per kind and machine), untouched by
//! this module. `auto_m2l_mul_add` reads the scalar ISA with the target's hardware FMA, a property of
//! the kernel rather than a calibrated constant, and stays where it is.

use super::fmm::FormChoice;
use super::operator::{
    DIAGONAL_COSTS_NEON, DIAGONAL_COSTS_X86, DiagonalCosts, YUKAWA_M2L_COSTS_AVX2,
    YUKAWA_M2L_COSTS_AVX512, YUKAWA_M2L_COSTS_NEON, YukawaM2lCosts,
};
use crate::cost::helmholtz::{
    BUILD_LOAD_NEON, BUILD_LOAD_X86, DIPOLE_PRICES_AVX2, DIPOLE_PRICES_NEON, DIPOLE_PRICES_X86,
    DipolePrices, HELMHOLTZ_COSTS_AVX2, HELMHOLTZ_COSTS_NEON, HELMHOLTZ_COSTS_X86, HelmholtzCosts,
    TABLE_BUILD_COSTS_NEON, TABLE_BUILD_COSTS_X86, TableBuildCosts, V_COSTS_NEON, V_COSTS_X86,
    VCosts, WX_COSTS_NEON, WX_COSTS_X86, WxCosts, YUKAWA_COSTS_AVX2, YUKAWA_COSTS_NEON,
    YUKAWA_COSTS_X86, YUKAWA_DIPOLE_PRICES_AVX2, YUKAWA_DIPOLE_PRICES_NEON,
    YUKAWA_DIPOLE_PRICES_X86, YUKAWA_V_COSTS_NEON, YUKAWA_V_COSTS_X86, YUKAWA_WX_COSTS_NEON,
    YUKAWA_WX_COSTS_X86,
};
use crate::fmm::Backend;
use crate::operator::Isa;

/// The machine a constant is chosen for (Helmholtz CH7.9) combines the column
/// kernel's ISA and the FMM's backend. Every rule function that reads a machine class takes
/// `impl Into<Machine>`; an [`Isa`] alone is the host's ([`Backend::Host`]). With
/// [`Backend::Cuda`] every kind runs on the device by default, so the class is the device's
/// (`MachineClass::Cuda`), whatever the host's ISA; a CUDA build with every kind on the host
/// fallback keeps the host's class (the builder passes `Backend::Host` then,
/// `HelmholtzFmmBuilder::machine_backend`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Machine {
    /// The column kernel's ISA.
    pub isa: Isa,
    /// The FMM's backend.
    pub backend: Backend,
}

impl Machine {
    /// The machine of `isa` and `backend`.
    pub fn new(isa: Isa, backend: Backend) -> Self {
        Self { isa, backend }
    }
}

impl From<Isa> for Machine {
    /// The host's machine of `isa`.
    fn from(isa: Isa) -> Self {
        Self::new(isa, Backend::Host)
    }
}

/// A machine class: the class of the column kernel's ISA, or of the device.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum MachineClass {
    /// The portable scalar kernel (the reference).
    Scalar,
    /// NEON (locust; the M6 unmeasured).
    Neon,
    /// AVX2 with FMA (Kathleen with the harness naming the ISA).
    Avx2,
    /// AVX-512 (Kathleen).
    Avx512,
    /// CUDA uses the NEON constants independently of the host ISA (Helmholtz CH7.9).
    Cuda,
}

impl MachineClass {
    /// The class of `machine`: CUDA's with [`Backend::Cuda`], else the ISA's, one per ISA; an ISA
    /// added later takes NEON's class until measured.
    pub(crate) fn of(machine: impl Into<Machine>) -> Self {
        let Machine { isa, backend } = machine.into();
        if backend == Backend::Cuda {
            return Self::Cuda;
        }
        match isa {
            Isa::Scalar => Self::Scalar,
            Isa::Neon => Self::Neon,
            Isa::Avx2 => Self::Avx2,
            Isa::Avx512 => Self::Avx512,
            _ => Self::Neon,
        }
    }

    /// The class's constants.
    pub(crate) fn constants(self) -> &'static MachineConstants {
        match self {
            Self::Scalar => &SCALAR,
            Self::Neon => &NEON,
            Self::Avx2 => &AVX2,
            Self::Avx512 => &AVX512,
            Self::Cuda => &CUDA,
        }
    }
}

/// The constants of one machine class, each read by the public function named.
#[derive(Debug)]
pub(crate) struct MachineConstants {
    /// The V near rule's costs on real and complex k (`v_costs`).
    pub(crate) v: VCosts,
    /// The W and X near rules' costs on real and complex k (`wx_costs`).
    pub(crate) wx: WxCosts,
    /// Yukawa's V costs (`v_costs_for`).
    pub(crate) yukawa_v: VCosts,
    /// Yukawa's W and X costs (`wx_costs_for`).
    pub(crate) yukawa_wx: WxCosts,
    /// The diagonal form's time rule (`diagonal_costs`).
    pub(crate) diagonal: DiagonalCosts,
    /// High-degree iprec 3 quadratic wave unit in thread-ns (`helmholtz-ch4-7d.md`),
    /// `None` on unmeasured classes (fall back to `diagonal.plane_wave`).
    pub(crate) iprec3_plane_wave_unit: Option<f64>,
    /// The cost model per level and kind (`helmholtz_costs`).
    pub(crate) model: HelmholtzCosts,
    /// Yukawa's cost model per level and kind (`helmholtz_costs_for`; Helmholtz CHA.7d4).
    pub(crate) yukawa_model: HelmholtzCosts,
    /// Auto's waves on Yukawa (`yukawa_m2l_costs`).
    pub(crate) yukawa_m2l: YukawaM2lCosts,
    /// The dipoles' prices on real and complex k (`dipole_prices_for`).
    pub(crate) dipoles: DipolePrices,
    /// Yukawa's dipole prices (`dipole_prices_for`).
    pub(crate) yukawa_dipoles: DipolePrices,
    /// Batched's largest degree with one plane and with two (`auto_batched_max_degree`).
    pub(crate) batched_max_degree: [usize; 2],
    /// The waves' smallest degree with one plane and with two where it is not one above Batched's
    /// crossover (`auto_plane_wave_min_degree`).
    pub(crate) plane_wave_min_degree: [Option<usize>; 2],
    /// Yukawa's Batched crossover (`auto_yukawa_batched_max_degree`).
    pub(crate) yukawa_batched_max_degree: usize,
    /// Batched's m* by degree with one plane and with two (`auto_batched_min_columns`).
    pub(crate) batched_min_columns: [&'static [f64]; 2],
    /// Yukawa's m* by degree (`auto_yukawa_batched_min_columns`).
    pub(crate) yukawa_batched_min_columns: &'static [f64],
    /// The points per leaf at ε ≥ 10⁻⁷ (or without a tolerance) and below
    /// (`default_max_points_per_leaf`).
    pub(crate) points_per_leaf: [usize; 2],
    /// The points per thread of the pool's cap (`default_points_per_thread`; Helmholtz CH4.7a).
    pub(crate) points_per_thread: usize,
    /// The modelled seconds per thread of the pool's cap by the planned work, `None` where the
    /// class keeps the points cap (`default_work_per_thread`; Helmholtz CH4.7b2d1).
    pub(crate) work_per_thread: Option<f64>,
    /// The tables' build per family and level (`table_build_costs`; Helmholtz CH4.7b1b).
    pub(crate) table_build: TableBuildCosts,
    /// The builds' load factor at full threads (`build_load_factor`; Helmholtz CH4.7b2a).
    pub(crate) build_load: f64,
    /// The form choice of `FormChoice::Machine` (`default_form_choice`; Helmholtz CH4.7b2b).
    pub(crate) form_choice: FormChoice,
}

/// Batched's m* on AVX-512 with one plane (Helmholtz CH4.0).
const AVX512_ONE: [f64; 16] = [
    0.4, 0.4, 0.4, 0.4, 0.6, 0.8, 0.9, 1.1, 1.6, 2.5, 3.1, 3.8, 4.6, 5.4, 9.1, 11.8,
];
/// Batched's m* on AVX-512 with two planes.
const AVX512_TWO: [f64; 16] = [
    0.7, 0.7, 0.7, 0.7, 0.9, 1.2, 1.3, 1.6, 2.4, 3.9, 4.6, 5.7, 7.0, 10.4, 15.9, 28.2,
];
/// Batched's m* on AVX2 with one plane.
const AVX2_ONE: [f64; 16] = [
    0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 0.9, 1.2, 1.9, 3.1, 3.9, 10.6, 14.5, 16.3, 32.3, 41.3,
];
/// Batched's m* on AVX2 with two planes.
const AVX2_TWO: [f64; 16] = [
    0.6, 0.6, 0.6, 0.6, 0.8, 1.0, 1.4, 2.1, 3.1, 5.6, 7.5, 37.5, 64.0, 64.0, 64.0, 64.0,
];
/// Batched's m* on NEON with one plane (also the scalar kernel's, unmeasured).
const NEON_ONE: [f64; 16] = [
    0.3, 0.3, 0.3, 0.3, 0.6, 0.8, 1.3, 2.1, 3.2, 8.0, 13.7, 13.7, 64.0, 64.0, 64.0, 64.0,
];
/// Batched's m* on NEON with two planes (also the scalar kernel's).
const NEON_TWO: [f64; 16] = [
    0.4, 0.4, 0.4, 0.4, 0.8, 1.2, 2.1, 3.9, 7.5, 23.7, 64.0, 64.0, 64.0, 64.0, 64.0, 64.0,
];
/// Yukawa's m* on AVX-512 (Helmholtz CH2.1d3a).
const YUKAWA_AVX512: [f64; 15] = [
    0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 0.8, 0.9, 1.2, 1.5, 2.1, 2.9, 3.7, 4.6, 7.9,
];
/// Yukawa's m* on AVX2.
const YUKAWA_AVX2: [f64; 15] = [
    0.2, 0.2, 0.2, 0.2, 0.4, 0.6, 0.8, 1.0, 1.1, 1.5, 2.6, 8.0, 11.5, 13.4, 26.5,
];
/// Yukawa's m* on NEON (also the scalar kernel's, unmeasured).
const YUKAWA_NEON: [f64; 13] = [
    0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 1.1, 1.3, 2.4, 3.0, 4.4, 7.0, 21.7,
];

/// Points per thread for AVX-512 and scalar. The cap uses the largest count within 2% of
/// the best geometric mean for build plus one evaluation on the calibration cases
/// (`tetraleaf-validate/results/helmholtz-ch4-7a.md`).
const POINTS_PER_THREAD_X86: usize = 1024;

/// Points per thread for AVX2 (Helmholtz CH4.7a).
const POINTS_PER_THREAD_AVX2: usize = 512;

/// Points per thread for NEON (Helmholtz CH4.7a).
const POINTS_PER_THREAD_NEON: usize = 256;

/// Modelled seconds of planned work per thread on AVX-512. Scalar uses the same cap
/// without a separate fit (`tetraleaf-validate/results/helmholtz-ch4-7b2d1.md`).
const WORK_PER_THREAD_X86: Option<f64> = Some(8e-3);

/// AVX2 retains the points cap after planning (Helmholtz CH4.7b2d1).
const WORK_PER_THREAD_AVX2: Option<f64> = None;

/// NEON retains the points cap after planning (Helmholtz CH4.7b2d1).
const WORK_PER_THREAD_NEON: Option<f64> = None;

/// On AVX-512, price the build and one evaluation on Batched's levels. This keeps the
/// diagonal rule intact (Helmholtz CH4.7b2b, `tetraleaf-validate/results/helmholtz-group-c.md` §8).
const FORM_CHOICE_AVX512: FormChoice = FormChoice::Matrices { evaluations: 1 };

/// On AVX2, price Batched as on AVX-512 (Helmholtz CH4.7b2b, group C §8).
const FORM_CHOICE_AVX2: FormChoice = FormChoice::Matrices { evaluations: 1 };

/// On NEON, price Batched as on AVX-512 (Helmholtz CH4.7b2b, group C §8).
const FORM_CHOICE_NEON: FormChoice = FormChoice::Matrices { evaluations: 1 };

/// The form choice of the scalar kernel's class: the rules alone (no campaign ran it).
const FORM_CHOICE_SCALAR: FormChoice = FormChoice::Rules;

/// High-degree iprec 3 wave unit on AVX-512 (thread-ns, zero cubic term;
/// `tetraleaf-validate/results/helmholtz-ch4-7d.md`).
pub(crate) const IPREC3_AVX512: f64 = 20550.616248;

/// High-degree iprec 3 wave unit on NEON (thread-ns, zero cubic term;
/// `tetraleaf-validate/results/helmholtz-ch4-7d.md`).
pub(crate) const IPREC3_NEON: f64 = 7631.312137;

/// The scalar kernel's class: x86's costs, NEON's Yukawa M2L costs and m* tables, its own
/// crossovers (measured per pair on the M6 and Kathleen, Helmholtz CH3.2d).
const SCALAR: MachineConstants = MachineConstants {
    v: V_COSTS_X86,
    wx: WX_COSTS_X86,
    yukawa_v: YUKAWA_V_COSTS_X86,
    yukawa_wx: YUKAWA_WX_COSTS_X86,
    diagonal: DIAGONAL_COSTS_X86,
    iprec3_plane_wave_unit: None,
    model: HELMHOLTZ_COSTS_X86,
    yukawa_model: YUKAWA_COSTS_X86,
    yukawa_m2l: YUKAWA_M2L_COSTS_NEON,
    dipoles: DIPOLE_PRICES_X86,
    yukawa_dipoles: YUKAWA_DIPOLE_PRICES_X86,
    batched_max_degree: [8, 6],
    plane_wave_min_degree: [None, None],
    // Unmeasured, kept below every measured class.
    yukawa_batched_max_degree: 10,
    batched_min_columns: [&NEON_ONE, &NEON_TWO],
    yukawa_batched_min_columns: &YUKAWA_NEON,
    points_per_leaf: [256, 256],
    points_per_thread: POINTS_PER_THREAD_X86,
    work_per_thread: WORK_PER_THREAD_X86,
    table_build: TABLE_BUILD_COSTS_X86,
    build_load: BUILD_LOAD_X86,
    form_choice: FORM_CHOICE_SCALAR,
};

/// NEON's class (locust; the M6 takes it, measured there for Batched's crossovers and m*).
const NEON: MachineConstants = MachineConstants {
    v: V_COSTS_NEON,
    wx: WX_COSTS_NEON,
    yukawa_v: YUKAWA_V_COSTS_NEON,
    yukawa_wx: YUKAWA_WX_COSTS_NEON,
    diagonal: DIAGONAL_COSTS_NEON,
    iprec3_plane_wave_unit: Some(IPREC3_NEON),
    model: HELMHOLTZ_COSTS_NEON,
    yukawa_model: YUKAWA_COSTS_NEON,
    yukawa_m2l: YUKAWA_M2L_COSTS_NEON,
    dipoles: DIPOLE_PRICES_NEON,
    yukawa_dipoles: YUKAWA_DIPOLE_PRICES_NEON,
    batched_max_degree: [12, 10],
    plane_wave_min_degree: [None, None],
    yukawa_batched_max_degree: 12,
    batched_min_columns: [&NEON_ONE, &NEON_TWO],
    yukawa_batched_min_columns: &YUKAWA_NEON,
    points_per_leaf: [128, 256],
    points_per_thread: POINTS_PER_THREAD_NEON,
    work_per_thread: WORK_PER_THREAD_NEON,
    table_build: TABLE_BUILD_COSTS_NEON,
    build_load: BUILD_LOAD_NEON,
    form_choice: FORM_CHOICE_NEON,
};

/// CUDA shares NEON's calibration (docs/helmholtz/tasks/group-b.md), keeping the base
/// wave unit until high-degree device waves are calibrated.
const CUDA: MachineConstants = MachineConstants {
    iprec3_plane_wave_unit: None,
    ..NEON
};

/// AVX2's class: x86's near-rule and time-rule costs, its own cost model, dipole prices, m* tables
/// and two-plane crossover; NEON's one-plane crossover.
const AVX2: MachineConstants = MachineConstants {
    v: V_COSTS_X86,
    wx: WX_COSTS_X86,
    yukawa_v: YUKAWA_V_COSTS_X86,
    yukawa_wx: YUKAWA_WX_COSTS_X86,
    diagonal: DIAGONAL_COSTS_X86,
    iprec3_plane_wave_unit: None,
    model: HELMHOLTZ_COSTS_AVX2,
    yukawa_model: YUKAWA_COSTS_AVX2,
    yukawa_m2l: YUKAWA_M2L_COSTS_AVX2,
    dipoles: DIPOLE_PRICES_AVX2,
    yukawa_dipoles: YUKAWA_DIPOLE_PRICES_AVX2,
    batched_max_degree: [12, 11],
    plane_wave_min_degree: [None, None],
    yukawa_batched_max_degree: 14,
    batched_min_columns: [&AVX2_ONE, &AVX2_TWO],
    yukawa_batched_min_columns: &YUKAWA_AVX2,
    points_per_leaf: [256, 256],
    points_per_thread: POINTS_PER_THREAD_AVX2,
    work_per_thread: WORK_PER_THREAD_AVX2,
    table_build: TABLE_BUILD_COSTS_X86,
    build_load: BUILD_LOAD_X86,
    form_choice: FORM_CHOICE_AVX2,
};

/// AVX-512's class (Kathleen): x86's costs; the waves from degree 12 with two planes, where they
/// beat Batched on most levels of degree 13 to 15 (Helmholtz CH6.2h).
const AVX512: MachineConstants = MachineConstants {
    v: V_COSTS_X86,
    wx: WX_COSTS_X86,
    yukawa_v: YUKAWA_V_COSTS_X86,
    yukawa_wx: YUKAWA_WX_COSTS_X86,
    diagonal: DIAGONAL_COSTS_X86,
    iprec3_plane_wave_unit: Some(IPREC3_AVX512),
    model: HELMHOLTZ_COSTS_X86,
    yukawa_model: YUKAWA_COSTS_X86,
    yukawa_m2l: YUKAWA_M2L_COSTS_AVX512,
    dipoles: DIPOLE_PRICES_X86,
    yukawa_dipoles: YUKAWA_DIPOLE_PRICES_X86,
    batched_max_degree: [15, 15],
    plane_wave_min_degree: [None, Some(12)],
    yukawa_batched_max_degree: 14,
    batched_min_columns: [&AVX512_ONE, &AVX512_TWO],
    yukawa_batched_min_columns: &YUKAWA_AVX512,
    points_per_leaf: [256, 256],
    points_per_thread: POINTS_PER_THREAD_X86,
    work_per_thread: WORK_PER_THREAD_X86,
    table_build: TABLE_BUILD_COSTS_X86,
    build_load: BUILD_LOAD_X86,
    form_choice: FORM_CHOICE_AVX512,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helmholtz::WavenumberKind;
    use crate::helmholtz::rules::dipole_prices_for;

    /// The dipoles' prices by class, by name (Helmholtz CHA.13; their constants are crate-private, so
    /// `tests/helmholtz/machine.rs` relates them only): x86's for AVX-512 and the scalar kernel,
    /// AVX2's and NEON's own, Yukawa's on Yukawa and the complex path's on real and complex k.
    #[test]
    fn the_dipole_prices_by_name() {
        let cases = [
            (Isa::Scalar, DIPOLE_PRICES_X86, YUKAWA_DIPOLE_PRICES_X86),
            (Isa::Avx512, DIPOLE_PRICES_X86, YUKAWA_DIPOLE_PRICES_X86),
            (Isa::Avx2, DIPOLE_PRICES_AVX2, YUKAWA_DIPOLE_PRICES_AVX2),
            (Isa::Neon, DIPOLE_PRICES_NEON, YUKAWA_DIPOLE_PRICES_NEON),
        ];
        for (isa, complex, yukawa) in cases {
            for kind in [WavenumberKind::Real, WavenumberKind::Complex] {
                assert_eq!(dipole_prices_for(kind, isa), complex, "{isa:?}, {kind:?}");
            }
            assert_eq!(
                dipole_prices_for(WavenumberKind::Yukawa, isa),
                yukawa,
                "{isa:?}"
            );
        }
        let distinct = [
            DIPOLE_PRICES_X86,
            DIPOLE_PRICES_AVX2,
            DIPOLE_PRICES_NEON,
            YUKAWA_DIPOLE_PRICES_X86,
            YUKAWA_DIPOLE_PRICES_AVX2,
            YUKAWA_DIPOLE_PRICES_NEON,
        ];
        for (i, a) in distinct.iter().enumerate() {
            for b in &distinct[i + 1..] {
                assert_ne!(a, b);
            }
        }
    }

    #[test]
    fn iprec3_plane_wave_unit_by_class() {
        assert_eq!(
            MachineClass::Avx512.constants().iprec3_plane_wave_unit,
            Some(IPREC3_AVX512)
        );
        assert_eq!(
            MachineClass::Neon.constants().iprec3_plane_wave_unit,
            Some(IPREC3_NEON)
        );
        for class in [MachineClass::Scalar, MachineClass::Avx2, MachineClass::Cuda] {
            assert_eq!(class.constants().iprec3_plane_wave_unit, None, "{class:?}");
        }
    }
}
