//! The machine classes of the Helmholtz FMM and every constant chosen by them, in one place
//! (Helmholtz CHA.13; review 2026-11-24, C8; 2026-12-14, L13).
//!
//! The ISA of the column kernel stands for the machine class (proposal §2, constraint 9): the
//! constants were measured on Kathleen (AVX-512, AVX2: Xeon Gold 6248), on locust (NEON:
//! Neoverse-V2; the M6 takes NEON's, measured there only for Batched's crossovers and m*) and, for a
//! few, on the scalar kernel. Each class has
//! one [`MachineConstants`]; [`MachineClass::of`] is the one map from an ISA to it, and the public
//! functions that choose a constant by the ISA (`v_costs`, `diagonal_costs`, `helmholtz_costs`,
//! `yukawa_m2l_costs`, `auto_batched_max_degree`, `default_max_points_per_leaf`, …) read it. The
//! constants themselves stay defined beside their types, each with its calibration's record.
//!
//! The classes do not share one partition of the ISAs, and the tables below say so where they
//! differ: the scalar kernel, unmeasured for most constants, takes x86's costs (the near rules, the
//! time rule, the cost model, the dipoles' prices, the points per leaf) but NEON's Yukawa M2L costs
//! and m* tables, and its own Batched and Yukawa crossovers; AVX2 takes x86's near-rule and time-rule
//! costs, its own cost model, dipole prices, Yukawa M2L costs, m* tables (Yukawa's too) and two-plane
//! crossover, NEON's one-plane crossover and AVX-512's Yukawa crossover (14).
//!
//! An ISA added later takes NEON's class until measured. Before Helmholtz CHA.13 each function had
//! its own fallback (NEON's for the crossovers, the m* tables and Yukawa's M2L costs; x86's for the
//! near rules, the time rule, the cost model, the dipoles' prices and the points per leaf), which no
//! one class can repeat; `Isa` has four variants, so no output depends on it.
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

/// The machine a constant is chosen for (Helmholtz CH7.9; review 2026-12-16, L18): the column
/// kernel's ISA and the FMM's backend. Every rule function that reads a machine class takes
/// `impl Into<Machine>`; an [`Isa`] alone is the host's ([`Backend::Host`]). With
/// [`Backend::Cuda`] every kind runs on the device by default, so the class is the device's
/// (`MachineClass::Cuda`), whatever the host's ISA; a CUDA build with every kind on the host
/// fallback keeps the host's class (the builder passes `Backend::Host` then,
/// `HelmholtzFmmBuilder::machine_backend`; the group B fix), and so did the CPU runtime until
/// Helmholtz CHA.19 removed it.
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
    /// CUDA (locust's H100; Helmholtz CH7.9): NEON's table until the device's constants are
    /// measured, so that a build on locust chooses as before, bit for bit.
    Cuda,
}

impl MachineClass {
    /// The class of `machine`: CUDA's with [`Backend::Cuda`], else the ISA's, one per ISA; an ISA
    /// added later takes NEON's class until measured (the crossovers' and m* tables' fallback
    /// before Helmholtz CHA.13).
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

/// The points per thread of the pool's cap on x86 (AVX-512 and the scalar kernel; Helmholtz CH4.7a,
/// `tetraleaf-validate/results/helmholtz-ch4-7a.md`): of {256, 512, 1024, 2048}, the largest within
/// 2 % of the best geometric mean of build plus one evaluation over the best thread count, on the
/// flagged runs of CH9.1c at their splits (Kathleen, AVX-512: 1.015 against 512's 1.009).
const POINTS_PER_THREAD_X86: usize = 1024;

/// The points per thread of the pool's cap on AVX2 (Helmholtz CH4.7a): its own reading, 512 (1.017
/// against 1024's 1.110), where x86's 1024 measured 1.055 of no cap; signed off at CH4.7a's question
/// 1 (the user, 2026-12-17: "Q1 as recommended").
const POINTS_PER_THREAD_AVX2: usize = 512;

/// The points per thread of the pool's cap on NEON (locust; Helmholtz CH4.7a, as
/// [`POINTS_PER_THREAD_X86`]: 256 at 1.044, 512 at 1.111).
const POINTS_PER_THREAD_NEON: usize = 256;

/// The modelled seconds per thread of the pool's cap by the planned work on x86 (AVX-512 and the
/// scalar kernel; Helmholtz CH4.7b2d1, `tetraleaf-validate/results/helmholtz-ch4-7b2d1.md`): of
/// {0.25, 0.5, 1, 2, 4, 8} ms, the largest within 2 % of the best geometric mean of build plus one
/// evaluation over the best thread count on CH4.7a's flagged runs (Kathleen, AVX-512: 1.020 against
/// 4 ms's 1.013), adopted on the work cap against the points cap over those and the held-out cases
/// (0.893, no case above 1.05 net of its spread). The scalar kernel takes it unmeasured.
const WORK_PER_THREAD_X86: Option<f64> = Some(8e-3);

/// The modelled seconds per thread of the pool's cap by the planned work on AVX2 (Helmholtz
/// CH4.7b2d1): none, so the points cap holds. Its reading gave 4 ms (1.051 against 2 ms's 1.038),
/// which failed the adoption (0.982; W1 at kD = 10, 2 × 20: one thread against the points cap's
/// four, 1.26); `WorkPerThread::Seconds(4e-3)` runs it.
const WORK_PER_THREAD_AVX2: Option<f64> = None;

/// The modelled seconds per thread of the pool's cap by the planned work on NEON (Helmholtz
/// CH4.7b2d1): none, so the points cap holds. Its reading gave 4 ms (1.108 against 2 ms's 1.092),
/// which failed the adoption (1.064; W2 at kD = 10 1.31–1.34, four and five threads against the
/// points cap's ten); `WorkPerThread::Seconds(4e-3)` runs it.
const WORK_PER_THREAD_NEON: Option<f64> = None;

/// The form choice on AVX-512 (Helmholtz CH4.7b2b; group C's campaign, `results/helmholtz-group-c.md`
/// §8): the build weighed on Batched's levels at one evaluation, the one candidate that passed the
/// adoption rule (the final binary: geometric mean 0.636 of `Rules`' build plus one evaluation over the
/// flagged runs and CH4.5 §3.4's six rows, the large cases at most 1.025×, every moved case within ε);
/// `Build` failed the large cases (1.040: its moves of the diagonal form), `BuildDecided` gained
/// nothing (1.011).
const FORM_CHOICE_AVX512: FormChoice = FormChoice::Matrices { evaluations: 1 };

/// The form choice on AVX2 (Helmholtz CH4.7b2b; group C's campaign §8): `Matrices { 1 }`, as on
/// AVX-512 (`--p2p avx2` on Kathleen, the final binary: geometric mean 0.574, the large cases at most
/// 1.002×).
const FORM_CHOICE_AVX2: FormChoice = FormChoice::Matrices { evaluations: 1 };

/// The form choice on NEON (Helmholtz CH4.7b2b; group C's campaign §8, locust): `Matrices { 1 }`
/// (geometric mean 0.699 of `Rules`' over the flagged runs and the six rows, the large cases at most
/// 1.014×, every moved case within ε; `Build` failed the large cases at 1.104×, `BuildDecided`
/// gained nothing).
const FORM_CHOICE_NEON: FormChoice = FormChoice::Matrices { evaluations: 1 };

/// The form choice of the scalar kernel's class: the rules alone (no campaign ran it).
const FORM_CHOICE_SCALAR: FormChoice = FormChoice::Rules;

/// The scalar kernel's class: x86's costs, NEON's Yukawa M2L costs and m* tables, its own
/// crossovers (measured per pair on the M6 and Kathleen, Helmholtz CH3.2d).
const SCALAR: MachineConstants = MachineConstants {
    v: V_COSTS_X86,
    wx: WX_COSTS_X86,
    yukawa_v: YUKAWA_V_COSTS_X86,
    yukawa_wx: YUKAWA_WX_COSTS_X86,
    diagonal: DIAGONAL_COSTS_X86,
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

/// CUDA's class (Helmholtz CH7.9): NEON's, locust's host class, until the H100's constants are
/// measured (docs/helmholtz/tasks/group-b.md).
const CUDA: MachineConstants = NEON;

/// AVX2's class: x86's near-rule and time-rule costs, its own cost model, dipole prices, m* tables
/// and two-plane crossover; NEON's one-plane crossover.
const AVX2: MachineConstants = MachineConstants {
    v: V_COSTS_X86,
    wx: WX_COSTS_X86,
    yukawa_v: YUKAWA_V_COSTS_X86,
    yukawa_wx: YUKAWA_WX_COSTS_X86,
    diagonal: DIAGONAL_COSTS_X86,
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
}
