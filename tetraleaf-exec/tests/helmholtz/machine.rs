//! The machine-class constants (Helmholtz CHA.13): every public function that chooses a constant by
//! the machine class pinned, for each of the four ISAs, to what it gave before CHA.13 moved the
//! choice into one class table (`helmholtz/machine.rs`); and the two cost models' prices of the same
//! pairs related per class (review 2026-12-14, L13). The functions take the ISA as an argument, so
//! every class, x86's included, is checked on every machine.

use tetraleaf_exec::fmm::{Backend, OperatorKind};
use tetraleaf_exec::helmholtz::rules::{
    BUILD_LOAD_NEON, BUILD_LOAD_X86, DIAGONAL_COSTS_NEON, DIAGONAL_COSTS_X86, HELMHOLTZ_COSTS_AVX2,
    HELMHOLTZ_COSTS_NEON, HELMHOLTZ_COSTS_X86, TABLE_BUILD_COSTS_NEON, TABLE_BUILD_COSTS_X86,
    V_COSTS_NEON, V_COSTS_X86, WX_COSTS_NEON, WX_COSTS_X86, YUKAWA_COSTS_AVX2, YUKAWA_COSTS_NEON,
    YUKAWA_COSTS_X86, YUKAWA_M2L_COSTS_AVX2, YUKAWA_M2L_COSTS_AVX512, YUKAWA_M2L_COSTS_NEON,
    YUKAWA_V_COSTS_NEON, YUKAWA_V_COSTS_X86, YUKAWA_WX_COSTS_NEON, YUKAWA_WX_COSTS_X86,
    auto_batched_max_degree, auto_batched_min_columns, auto_plane_wave_min_degree,
    auto_yukawa_batched_max_degree, auto_yukawa_batched_min_columns, build_load_factor,
    capped_threads, default_form_choice, default_max_points_per_leaf, default_points_per_thread,
    default_work_per_thread, diagonal_costs, dipole_prices_for, helmholtz_costs,
    helmholtz_costs_for, table_build_costs, v_costs, v_costs_for, work_capped_threads, wx_costs,
    wx_costs_for, yukawa_m2l_costs,
};
use tetraleaf_exec::helmholtz::{
    DiagonalCosts, FormChoice, HelmholtzCosts, LevelM2l, LevelWork, Machine, TableBuildCosts,
    WavenumberKind,
};
use tetraleaf_exec::operator::Isa;
use tetraleaf_tables::helmholtz::plane_wave::Precision;

use Isa::{Avx2, Avx512, Neon, Scalar};

const ISAS: [Isa; 4] = [Scalar, Neon, Avx2, Avx512];

/// The device's class (Helmholtz CH7.9): with CUDA every function gives NEON's constant (locust's
/// host class, CUDA's table until the H100's are measured), whatever the ISA; the host and the CPU
/// runtime give the ISA's class, as the ISA alone does.
#[test]
fn the_device_class() {
    let kinds = [
        WavenumberKind::Real,
        WavenumberKind::Complex,
        WavenumberKind::Yukawa,
    ];
    for isa in ISAS {
        let cuda = Machine::new(isa, Backend::Cuda);
        for (machine, of) in [
            (cuda, Neon),
            (Machine::new(isa, Backend::Host), isa),
            (Machine::new(isa, Backend::Cpu), isa),
        ] {
            let what = format!("{isa:?} on {:?}", machine.backend);
            assert_eq!(v_costs(machine), v_costs(of), "{what}");
            assert_eq!(wx_costs(machine), wx_costs(of), "{what}");
            assert_eq!(diagonal_costs(machine), diagonal_costs(of), "{what}");
            assert_eq!(helmholtz_costs(machine), helmholtz_costs(of), "{what}");
            assert_eq!(yukawa_m2l_costs(machine), yukawa_m2l_costs(of), "{what}");
            assert_eq!(table_build_costs(machine), table_build_costs(of), "{what}");
            assert_eq!(build_load_factor(machine), build_load_factor(of), "{what}");
            assert_eq!(
                default_points_per_thread(machine),
                default_points_per_thread(of),
                "{what}"
            );
            assert_eq!(
                default_work_per_thread(machine),
                default_work_per_thread(of),
                "{what}"
            );
            assert_eq!(
                default_form_choice(machine),
                default_form_choice(of),
                "{what}"
            );
            for kind in kinds {
                assert_eq!(v_costs_for(kind, machine), v_costs_for(kind, of), "{what}");
                assert_eq!(
                    wx_costs_for(kind, machine),
                    wx_costs_for(kind, of),
                    "{what}"
                );
                assert_eq!(
                    dipole_prices_for(kind, machine),
                    dipole_prices_for(kind, of),
                    "{what}"
                );
            }
            for tolerance in [None, Some(1e-3), Some(1e-8)] {
                assert_eq!(
                    default_max_points_per_leaf(tolerance, machine),
                    default_max_points_per_leaf(tolerance, of),
                    "{what}"
                );
            }
            for planes in [1, 2] {
                assert_eq!(
                    auto_batched_max_degree(machine, planes),
                    auto_batched_max_degree(of, planes),
                    "{what}"
                );
                assert_eq!(
                    auto_plane_wave_min_degree(machine, planes),
                    auto_plane_wave_min_degree(of, planes),
                    "{what}"
                );
                for p in 0..20 {
                    assert_eq!(
                        auto_batched_min_columns(machine, planes, p),
                        auto_batched_min_columns(of, planes, p),
                        "{what}"
                    );
                }
            }
            assert_eq!(
                auto_yukawa_batched_max_degree(machine),
                auto_yukawa_batched_max_degree(of),
                "{what}"
            );
            for p in 0..20 {
                assert_eq!(
                    auto_yukawa_batched_min_columns(machine, p),
                    auto_yukawa_batched_min_columns(of, p),
                    "{what}"
                );
            }
        }
    }
}

/// The cost tables by class as they stood before CHA.13: NEON's for NEON, x86's for the others
/// (the scalar kernel included) for the near rules and the time rule; AVX2's own in the cost model;
/// Yukawa's M2L costs by AVX-512, AVX2 and NEON, the scalar kernel taking NEON's.
#[test]
fn the_cost_tables_by_class() {
    for isa in ISAS {
        let neon = isa == Neon;
        assert_eq!(
            v_costs(isa),
            if neon { V_COSTS_NEON } else { V_COSTS_X86 },
            "{isa:?}"
        );
        assert_eq!(
            wx_costs(isa),
            if neon { WX_COSTS_NEON } else { WX_COSTS_X86 },
            "{isa:?}"
        );
        assert_eq!(
            diagonal_costs(isa),
            if neon {
                DIAGONAL_COSTS_NEON
            } else {
                DIAGONAL_COSTS_X86
            },
            "{isa:?}"
        );
        let model = match isa {
            Neon => HELMHOLTZ_COSTS_NEON,
            Avx2 => HELMHOLTZ_COSTS_AVX2,
            _ => HELMHOLTZ_COSTS_X86,
        };
        assert_eq!(helmholtz_costs(isa), model, "{isa:?}");
        // Yukawa's cost model its own on x86 and AVX2 (Helmholtz CHA.7d4); real and complex k the complex path's.
        let yukawa_model = match isa {
            Neon => YUKAWA_COSTS_NEON,
            Avx2 => YUKAWA_COSTS_AVX2,
            _ => YUKAWA_COSTS_X86,
        };
        assert_eq!(
            helmholtz_costs_for(isa, WavenumberKind::Yukawa),
            yukawa_model,
            "{isa:?}"
        );
        for kind in [WavenumberKind::Real, WavenumberKind::Complex] {
            assert_eq!(helmholtz_costs_for(isa, kind), model, "{isa:?}, {kind:?}");
        }
        let yukawa = match isa {
            Avx512 => YUKAWA_M2L_COSTS_AVX512,
            Avx2 => YUKAWA_M2L_COSTS_AVX2,
            _ => YUKAWA_M2L_COSTS_NEON,
        };
        assert_eq!(yukawa_m2l_costs(isa), yukawa, "{isa:?}");
        // Yukawa's near rules' own; real and complex k the complex path's.
        assert_eq!(
            v_costs_for(WavenumberKind::Yukawa, isa),
            if neon {
                YUKAWA_V_COSTS_NEON
            } else {
                YUKAWA_V_COSTS_X86
            },
            "{isa:?}"
        );
        assert_eq!(
            wx_costs_for(WavenumberKind::Yukawa, isa),
            if neon {
                YUKAWA_WX_COSTS_NEON
            } else {
                YUKAWA_WX_COSTS_X86
            },
            "{isa:?}"
        );
        for kind in [WavenumberKind::Real, WavenumberKind::Complex] {
            assert_eq!(v_costs_for(kind, isa), v_costs(isa), "{isa:?}, {kind:?}");
            assert_eq!(wx_costs_for(kind, isa), wx_costs(isa), "{isa:?}, {kind:?}");
        }
    }
    // The tables of different classes differ, so that the equalities above pin the partition.
    assert_ne!(V_COSTS_NEON, V_COSTS_X86);
    assert_ne!(WX_COSTS_NEON, WX_COSTS_X86);
    assert_ne!(YUKAWA_V_COSTS_NEON, YUKAWA_V_COSTS_X86);
    assert_ne!(YUKAWA_WX_COSTS_NEON, YUKAWA_WX_COSTS_X86);
    assert_ne!(DIAGONAL_COSTS_NEON, DIAGONAL_COSTS_X86);
    assert_ne!(HELMHOLTZ_COSTS_AVX2, HELMHOLTZ_COSTS_X86);
    assert_ne!(HELMHOLTZ_COSTS_NEON, HELMHOLTZ_COSTS_X86);
    assert_ne!(YUKAWA_COSTS_X86, HELMHOLTZ_COSTS_X86);
    assert_ne!(YUKAWA_COSTS_AVX2, YUKAWA_COSTS_X86);
    assert_ne!(YUKAWA_COSTS_NEON, YUKAWA_COSTS_X86);
    assert_ne!(YUKAWA_COSTS_NEON, HELMHOLTZ_COSTS_NEON);
    assert_ne!(YUKAWA_M2L_COSTS_AVX512, YUKAWA_M2L_COSTS_AVX2);
    assert_ne!(YUKAWA_M2L_COSTS_NEON, YUKAWA_M2L_COSTS_AVX512);
    assert_ne!(YUKAWA_M2L_COSTS_NEON, YUKAWA_M2L_COSTS_AVX2);
}

/// The dipoles' prices by class (Helmholtz CH9.0c2b): NEON's, AVX2's, and x86's for AVX-512 and the
/// scalar kernel; Yukawa's own on Yukawa, real and complex k alike.
#[test]
fn the_dipole_prices_by_class() {
    for kind in [
        WavenumberKind::Real,
        WavenumberKind::Complex,
        WavenumberKind::Yukawa,
    ] {
        let at = |isa| dipole_prices_for(kind, isa);
        assert_eq!(at(Scalar), at(Avx512), "{kind:?}");
        assert_ne!(at(Neon), at(Avx512), "{kind:?}");
        assert_ne!(at(Avx2), at(Avx512), "{kind:?}");
        assert_ne!(at(Neon), at(Avx2), "{kind:?}");
    }
    for isa in ISAS {
        assert_eq!(
            dipole_prices_for(WavenumberKind::Real, isa),
            dipole_prices_for(WavenumberKind::Complex, isa),
            "{isa:?}"
        );
        assert_ne!(
            dipole_prices_for(WavenumberKind::Yukawa, isa),
            dipole_prices_for(WavenumberKind::Complex, isa),
            "{isa:?}"
        );
    }
}

/// Auto's crossovers by class (Helmholtz CH3.2d, CH6.2h, CH2.1d3a): Batched's largest degree per
/// (ISA, planes), AVX2 with one plane taking NEON's 12; the waves' smallest degree one above it but
/// AVX-512's 12 with two planes; Yukawa's crossover 14 on x86, 10 on the scalar kernel, 12 on NEON.
#[test]
fn the_crossovers_by_class() {
    let batched = [
        (Scalar, [8, 6]),
        (Neon, [12, 10]),
        (Avx2, [12, 11]),
        (Avx512, [15, 15]),
    ];
    for (isa, [one, two]) in batched {
        assert_eq!(auto_batched_max_degree(isa, 1), one, "{isa:?}");
        assert_eq!(auto_batched_max_degree(isa, 2), two, "{isa:?}");
        assert_eq!(auto_plane_wave_min_degree(isa, 1), one + 1, "{isa:?}");
        let waves = if isa == Avx512 { 12 } else { two + 1 };
        assert_eq!(auto_plane_wave_min_degree(isa, 2), waves, "{isa:?}");
    }
    for (isa, p) in [(Scalar, 10), (Neon, 12), (Avx2, 14), (Avx512, 14)] {
        assert_eq!(auto_yukawa_batched_max_degree(isa), p, "{isa:?}");
    }
}

/// Auto's m* by class (Helmholtz CH4.0, CH2.1d3a): the tables of AVX-512, AVX2 and NEON, the scalar
/// kernel taking NEON's, 64 beyond each table.
#[test]
fn the_fewest_columns_by_class() {
    const AVX512_ONE: [f64; 16] = [
        0.4, 0.4, 0.4, 0.4, 0.6, 0.8, 0.9, 1.1, 1.6, 2.5, 3.1, 3.8, 4.6, 5.4, 9.1, 11.8,
    ];
    const AVX512_TWO: [f64; 16] = [
        0.7, 0.7, 0.7, 0.7, 0.9, 1.2, 1.3, 1.6, 2.4, 3.9, 4.6, 5.7, 7.0, 10.4, 15.9, 28.2,
    ];
    const AVX2_ONE: [f64; 16] = [
        0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 0.9, 1.2, 1.9, 3.1, 3.9, 10.6, 14.5, 16.3, 32.3, 41.3,
    ];
    const AVX2_TWO: [f64; 16] = [
        0.6, 0.6, 0.6, 0.6, 0.8, 1.0, 1.4, 2.1, 3.1, 5.6, 7.5, 37.5, 64.0, 64.0, 64.0, 64.0,
    ];
    const NEON_ONE: [f64; 16] = [
        0.3, 0.3, 0.3, 0.3, 0.6, 0.8, 1.3, 2.1, 3.2, 8.0, 13.7, 13.7, 64.0, 64.0, 64.0, 64.0,
    ];
    const NEON_TWO: [f64; 16] = [
        0.4, 0.4, 0.4, 0.4, 0.8, 1.2, 2.1, 3.9, 7.5, 23.7, 64.0, 64.0, 64.0, 64.0, 64.0, 64.0,
    ];
    let tables = [
        (Scalar, &NEON_ONE, &NEON_TWO),
        (Neon, &NEON_ONE, &NEON_TWO),
        (Avx2, &AVX2_ONE, &AVX2_TWO),
        (Avx512, &AVX512_ONE, &AVX512_TWO),
    ];
    for (isa, one, two) in tables {
        for p in 0..=20 {
            let at = |table: &[f64; 16]| table.get(p).copied().unwrap_or(64.0);
            assert_eq!(
                auto_batched_min_columns(isa, 1, p),
                at(one),
                "{isa:?}, p {p}"
            );
            assert_eq!(
                auto_batched_min_columns(isa, 2, p),
                at(two),
                "{isa:?}, p {p}"
            );
        }
    }
    // Yukawa's (Helmholtz CH2.1d3a): AVX-512's and AVX2's own, NEON's for NEON and the scalar kernel.
    const YUKAWA_AVX512: [f64; 15] = [
        0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 0.8, 0.9, 1.2, 1.5, 2.1, 2.9, 3.7, 4.6, 7.9,
    ];
    const YUKAWA_AVX2: [f64; 15] = [
        0.2, 0.2, 0.2, 0.2, 0.4, 0.6, 0.8, 1.0, 1.1, 1.5, 2.6, 8.0, 11.5, 13.4, 26.5,
    ];
    const YUKAWA_NEON: [f64; 13] = [
        0.3, 0.3, 0.3, 0.3, 0.5, 0.7, 1.1, 1.3, 2.4, 3.0, 4.4, 7.0, 21.7,
    ];
    let yukawa: [(Isa, &[f64]); 4] = [
        (Scalar, &YUKAWA_NEON),
        (Neon, &YUKAWA_NEON),
        (Avx2, &YUKAWA_AVX2),
        (Avx512, &YUKAWA_AVX512),
    ];
    for (isa, table) in yukawa {
        for p in 0..=20 {
            let want = table.get(p).copied().unwrap_or(64.0);
            assert_eq!(
                auto_yukawa_batched_min_columns(isa, p),
                want,
                "{isa:?}, p {p}"
            );
        }
    }
}

/// The points per leaf by class (Helmholtz CH4.0d3): NEON's 128, 256 below ε = 10⁻⁷; 256 on every
/// other class, the scalar kernel included.
#[test]
fn the_points_per_leaf_by_class() {
    for isa in ISAS {
        for (tolerance, neon) in [
            (Some(1e-6), 128),
            (Some(1e-7), 128),
            (Some(1e-8), 256),
            (None, 128),
        ] {
            let want = if isa == Neon { neon } else { 256 };
            assert_eq!(
                default_max_points_per_leaf(tolerance, isa),
                want,
                "{isa:?}, {tolerance:?}"
            );
        }
    }
}

/// The points per thread of the pool's cap by class (Helmholtz CH4.7a): NEON's 256, AVX2's 512
/// (question 1), 1024 on AVX-512 and the scalar kernel; and the cap at them.
#[test]
fn the_points_per_thread_by_class() {
    for isa in ISAS {
        let want = match isa {
            Neon => 256,
            Avx2 => 512,
            _ => 1024,
        };
        assert_eq!(default_points_per_thread(isa), want, "{isa:?}");
        assert_eq!(capped_threads(72, 2 * want + 1, Some(want)), 3, "{isa:?}");
    }
    // The rule's edges: n = G gives one thread, one thread asked for stays one, no cap keeps the threads.
    assert_eq!(capped_threads(72, 1024, Some(1024)), 1);
    assert_eq!(capped_threads(72, 1025, Some(1024)), 2);
    assert_eq!(capped_threads(1, 1_000_000, Some(1024)), 1);
    assert_eq!(capped_threads(8, 0, None), 8);
}

/// The modelled seconds per thread of the pool's work cap by class (Helmholtz CH4.7b2d1): 8 ms on
/// AVX-512 and the scalar kernel (x86's), none on AVX2 (its adoption failed) and NEON (the points
/// cap holds); the rule's edges.
#[test]
fn the_work_per_thread_by_class() {
    for isa in ISAS {
        let want = match isa {
            Neon | Avx2 => None,
            _ => Some(8e-3),
        };
        assert_eq!(default_work_per_thread(isa), want, "{isa:?}");
    }
    assert_eq!(work_capped_threads(72, 0.0125, 0.004), 4);
    assert_eq!(work_capped_threads(72, 0.012, 0.004), 3);
    assert_eq!(work_capped_threads(72, 1e3, 0.004), 72);
    assert_eq!(work_capped_threads(72, 0.0, 0.004), 1);
    assert_eq!(work_capped_threads(1, 1e3, 0.004), 1);
}

/// The form choice by class (Helmholtz CH4.7b2b; group C's campaign): the build weighed on Batched's
/// levels at one evaluation on AVX-512, AVX2 and NEON, the rules alone on the scalar kernel; never
/// `Machine` itself.
#[test]
fn the_form_choice_by_class() {
    for isa in ISAS {
        let want = match isa {
            Avx512 | Avx2 | Neon => FormChoice::Matrices { evaluations: 1 },
            _ => FormChoice::Rules,
        };
        assert_eq!(default_form_choice(isa), want, "{isa:?}");
    }
}

/// The tables' build costs by class (Helmholtz CH4.7b1b): x86's for AVX-512, AVX2 and the scalar
/// kernel (one machine, and no table build reads the ISA), NEON's own; every constant finite and
/// non-negative, each family priced above zero at p = 10 on both classes.
#[test]
fn the_table_build_costs_by_class() {
    for isa in ISAS {
        let want = if isa == Neon {
            TABLE_BUILD_COSTS_NEON
        } else {
            TABLE_BUILD_COSTS_X86
        };
        assert_eq!(table_build_costs(isa), want, "{isa:?}");
    }
    for (name, costs) in [
        ("x86", TABLE_BUILD_COSTS_X86),
        ("NEON", TABLE_BUILD_COSTS_NEON),
    ] {
        let constants = costs
            .rcr_m2l
            .iter()
            .chain(&costs.batched)
            .chain(&costs.diagonal)
            .chain(costs.plane_wave.iter().flatten())
            .chain(costs.quadrature.iter().flatten());
        for &c in constants {
            assert!(c.is_finite() && c >= 0.0, "{name}: {c}");
        }
        assert!(costs.rcr_m2l(10) > 0.0, "{name}: RCR");
        assert!(costs.batched(10) > 0.0, "{name}: Batched");
        assert!(costs.diagonal(10, 20) > 0.0, "{name}: diagonal");
        for precision in Precision::ALL {
            assert!(costs.plane_wave(10, 4.0, precision) > 0.0, "{name}: waves");
            assert!(costs.quadrature(4.0, precision) > 0.0, "{name}: quadrature");
        }
    }
    assert_ne!(TABLE_BUILD_COSTS_X86, TABLE_BUILD_COSTS_NEON);
}

/// The builds' load factor by class (Helmholtz CH4.7b2a): x86's for AVX-512, AVX2 and the scalar kernel,
/// NEON's own, each at least 1 and below 2 (CH4.7b1b's FMM builds read 0.88–1.71 of the model).
#[test]
fn the_build_load_factor_by_class() {
    for isa in ISAS {
        let want = if isa == Neon {
            BUILD_LOAD_NEON
        } else {
            BUILD_LOAD_X86
        };
        assert_eq!(build_load_factor(isa), want, "{isa:?}");
    }
    for load in [BUILD_LOAD_X86, BUILD_LOAD_NEON] {
        assert!((1.0..2.0).contains(&load), "{load}");
    }
}

/// `TableBuildCosts`' formulas (Helmholtz CH4.7b1b), each family at q = p + 1 against its form
/// written out, in seconds of constants in ns.
#[test]
fn the_table_build_formulas() {
    let costs = TableBuildCosts {
        rcr_m2l: [1.0, 2.0, 3.0],
        batched: [4.0, 5.0, 6.0],
        diagonal: [7.0, 8.0, 9.0, 10.0],
        plane_wave: [
            [11.0, 12.0, 13.0, 14.0],
            [15.0, 16.0, 17.0, 18.0],
            [19.0, 20.0, 21.0, 22.0],
        ],
        quadrature: [[23.0, 24.0], [25.0, 26.0], [27.0, 28.0]],
    };
    let (p, q) = (9, 10.0f64);
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
    assert!(close(
        costs.rcr_m2l(p),
        (1.0 + 2.0 * q.powi(2) + 3.0 * q.powi(3)) * 1e-9
    ));
    assert!(close(
        costs.batched(p),
        (4.0 + 5.0 * q.powi(4) + 6.0 * q.powi(5)) * 1e-9
    ));
    let m = 12.0;
    let diagonal = 7.0 + 8.0 * m * q.powi(2) + 9.0 * m * q.powi(3) + 10.0 * q.powi(3);
    assert!(close(costs.diagonal(p, 12), diagonal * 1e-9));
    for (i, precision) in Precision::ALL.into_iter().enumerate() {
        let c = costs.plane_wave[i];
        let kappa = -3.0f64; // |κ| is read
        let waves = c[0] + c[1] * q.powi(2) + c[2] * q.powi(3) + c[3] * 3.0 * q.powi(2);
        assert!(
            close(costs.plane_wave(p, kappa, precision), waves * 1e-9),
            "{precision:?}"
        );
        let [a, b] = costs.quadrature[i];
        assert!(
            close(costs.quadrature(kappa, precision), (a + b * 3.0) * 1e-9),
            "{precision:?}"
        );
    }
}

/// A pair's price in the cost model (`HelmholtzCosts::level_costs`' M2L constant per V pair) on a
/// level of degree `p` running `m2l`, a large level (2²⁰ boxes with a V row: NEON's cache term on,
/// Helmholtz CHA.7d5).
fn model_pair(costs: &HelmholtzCosts, p: usize, m2l: LevelM2l) -> f64 {
    let level = LevelWork {
        degree: p,
        translation: p,
        m2l,
        skipped: [false; 8],
        v_boxes: 1 << 20,
    };
    let m2l_index = OperatorKind::ALL
        .iter()
        .position(|&k| k == OperatorKind::M2l)
        .unwrap();
    costs.level_costs(&[level], true)[0].alpha[m2l_index]
}

/// The two cost models' prices of the same pairs (review 2026-12-14, L13; Helmholtz CHA.13): the
/// diagonal form's time rule (`DiagonalCosts`, whole level calls in thread-ns) and the cost model of
/// the cut (`HelmholtzCosts`, ns per unit) differ in units, so they are related by the price of a
/// diagonal pair over an RCR pair at one degree, which decides the form against RCR in both. Each
/// model's relative price lies in (0, 1); the cost model's over the time rule's lies in [1, 5] on
/// every class at p = 10–130 (1.4–4.2 when CHA.13 set the band; the cost model's step from q = 90
/// the largest part). The two are different measures, kept apart (Helmholtz CHA.13a, group C's
/// record and `tetraleaf-validate/results/helmholtz-group-c.md` §4): the diagonal pair measured
/// apart has no step at q ≥ 90 while RCR's pair grows past q³ from p ≈ 50, so the cut's model,
/// fitted per rank on whole levels where the form's levels run RCR on their other classes too,
/// carries that growth in its diagonal step, and the time rule, fitted on the parts measured apart,
/// does not; no choice of the time rule moves for it. A recalibration of one model that moves the
/// relation out of the band fails here and names the other model to look at. Prints the table.
#[test]
fn the_two_models_price_the_pairs_alike() {
    let degrees = [10, 20, 30, 40, 60, 80, 88, 89, 90, 100, 115, 130];
    for isa in ISAS {
        let (rule, model) = (diagonal_costs(isa), helmholtz_costs(isa));
        for p in degrees {
            let in_rule = DiagonalCosts::unit(rule.pair, p) / DiagonalCosts::unit(rule.rotation, p);
            let in_model = model_pair(&model, p, LevelM2l::Diagonal { share: 1.0 })
                / model_pair(&model, p, LevelM2l::Rotation);
            let ratio = in_model / in_rule;
            println!(
                "{isa:?}, p {p}: diagonal pair over RCR pair {in_rule:.3} (time rule), \
                 {in_model:.3} (cost model), ratio {ratio:.2}"
            );
            for (name, price) in [("time rule", in_rule), ("cost model", in_model)] {
                assert!(
                    price > 0.0 && price < 1.0,
                    "{isa:?}, p {p}, {name}: {price}"
                );
            }
            assert!(
                (1.0..=5.0).contains(&ratio),
                "{isa:?}, p {p}: the cost model's relative price {in_model:.3} against the time \
                 rule's {in_rule:.3} ({ratio:.2}): recalibrate the other model or move the band"
            );
        }
    }
}
