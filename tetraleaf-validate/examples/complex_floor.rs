//! Sparse complex-k gradient check on one AVX-512 process (CONVENTIONS §3.15).
//! Write the two unrounded observations to stdout, level and box diagnostics to stderr.

use mpi::{Threading, traits::*};
use tetraleaf_exec::helmholtz::{ChargeKind, Degrees, M2lOverride, OverrideM2l, VNear, WxNear};
use tetraleaf_math::Complex;
use tetraleaf_simd::Isa;
use tetraleaf_tables::helmholtz::plane_wave::{Precision, Quadrature};
use tetraleaf_validate::helmholtz_accuracy::{
    Case, Density, Oracle, Problem, complex_k, run_output,
};
use tetraleaf_validate::helmholtz_boxes::{Errors, Reference, cell, worst_boxes};
use tetraleaf_validate::helmholtz_fmm3d::Grid;
use tetraleaf_validate::helmholtz_workloads::Workload;

fn main() {
    assert_eq!(Isa::detect(), Isa::Avx512);
    let (universe, _) = mpi::initialize_with_threading(Threading::Funneled).unwrap();
    let world = universe.world();
    assert_eq!(world.size(), 1);
    let threads = std::thread::available_parallelism().unwrap().get();
    let base = Case {
        charges: ChargeKind::Real,
        density: Density::Constant,
        max_points_per_leaf: Some(2),
        ..Case::defaults(
            Workload::W1n { n: 100_000 },
            (30., 1000.),
            Degrees::Tolerance(1e-8),
        )
    };
    let problem = Problem::new(&base);
    assert_eq!(problem.sample.len(), 1000);
    let k = complex_k(&base);
    let oracle = Oracle::sharded(k, &problem, true, threads, &world);
    let reference = Reference::every(k, &problem, 0, threads);
    assert_eq!(reference.targets.len(), 100_000);
    assert!(reference.rms()[1] > 0.);
    // Reproduce the near-rule and RCR controls of CH2.3j §5 on levels 6–7.
    for (eps, rcr, near) in [
        (1e-8, false, true),
        (3e-8, false, true),
        (1e-8, true, true),
        (1e-8, false, false),
        (1e-8, true, false),
    ] {
        let mut case = base.clone();
        if !near {
            case.near_v = VNear::Off;
            case.near_wx = WxNear::Off;
        }
        if rcr {
            case.m2l_overrides = [6, 7]
                .map(|level| M2lOverride {
                    level,
                    degree: None,
                    m2l: OverrideM2l::Rcr,
                })
                .to_vec();
        }
        case.degrees = Degrees::Tolerance(eps);
        let run = run_output(&case, &problem, &oracle, threads, &world).unwrap();
        let row = &run.row;
        let sample = row.errors[0][1];
        eprintln!(
            "ε={eps:e} rcr={rcr} near={near} sample={sample:e} degrees={:?}",
            row.degrees
        );
        for (l, precision) in row.plane_wave.iter().enumerate() {
            if let Some(p) = precision {
                eprintln!(
                    "level {l} k_hat={:?} term={:?} iprec={} waves={}",
                    row.table_levels[l].k_hat,
                    row.term_tolerances[l],
                    p.iprec(),
                    row.plane_wave_waves[l]
                );
            }
        }
        let errors = Errors::of(&run.output, 0, &reference);
        let full = errors.l2(&reference)[1];
        assert!(full.is_finite() && sample.is_finite());
        let grid = Grid {
            domain: run.domain,
            level: row.levels - 1,
        };
        let boxes = errors.boxes(&reference, &problem.points, &grid);
        let worst = &worst_boxes(&boxes, 1, 1)[0];
        eprintln!(
            "full={full:e} level={} cell={:?} worst/ε={} above={}",
            grid.level,
            cell(worst.key),
            worst.error[1] / eps,
            boxes.iter().filter(|b| b.error[1] > eps).count()
        );
        if !rcr && near {
            // A3 records the radial rule on level 7. The planner reports
            // the requested precision class. Verify the actual table and
            // that the FMM used its full wave count.
            let (re, im) = row.table_levels[7].k_hat;
            let class = row.plane_wave[7].unwrap();
            assert_eq!(class, Precision::Iprec3);
            let q = Quadrature::new(Complex::new(re, im) * 2., class).unwrap();
            assert_eq!(q.domain(), 212);
            assert_eq!(q.nodes(), 26);
            assert!(q.stated_error() <= 1e-10);
            assert_eq!(q.wave_count(), row.plane_wave_waves[7]);
            let iprec = class.iprec();
            let limited = u8::from(sample > eps || full > eps);
            let sample_excess = (sample - eps).max(0.);
            let full_excess = (full - eps).max(0.);
            println!(
                "w1-100000-leaf2-30+1000i-{eps:e} {iprec} {limited} {sample:e} {full:e} {sample_excess:e} {full_excess:e}"
            );
        }
    }
}
