//! CH9.2 replay and raw A11 observations (CONVENTIONS §3.13, §3.15).
//! Arguments: workload, epsilon, strategy, output directory. Each rank
//! writes its contiguous share. Concatenate in rank order outside MPI.

use mpi::{Threading, traits::*};
use std::io::{BufWriter, Write};
use tetraleaf_exec::helmholtz::{Degrees, HelmholtzDiagonal, HelmholtzM2l};
use tetraleaf_simd::Isa;
use tetraleaf_validate::helmholtz_accuracy::{Case, FORM_COSTS, Oracle, Problem, run_output};
use tetraleaf_validate::helmholtz_workloads::Workload;

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let (universe, support) = mpi::initialize_with_threading(Threading::Funneled).unwrap();
    assert!(support >= Threading::Funneled);
    let world = universe.world();
    let cores = match Isa::detect() {
        Isa::Avx512 => 40,
        Isa::Neon => 72,
        _ => panic!("expected an A11 timing host"),
    };
    assert_eq!(world.size(), 4);
    let (workload, kd) = match args[1].as_str() {
        "w1" => (Workload::W1, 500),
        "w3" => (Workload::w3_resolved(100.), 100),
        _ => unreachable!(),
    };
    let key = format!("v8-{}-{kd}-{}-{cores}", args[1], args[2]);
    let mut case = Case {
        vectors: 8,
        // No sampled errors: compare all targets against separate calls.
        samples: 0,
        m2l: HelmholtzM2l::Auto,
        diagonal: HelmholtzDiagonal::Auto,
        ..Case::defaults(
            workload,
            (kd as f64, 0.),
            Degrees::Tolerance(args[2].parse().unwrap()),
        )
    };
    // At depth seven the default node cap admits one signature
    // column but rejects eight. Fix the same strategy on both sides.
    if cores == 72 && kd == 500 && args[2] == "1e-6" {
        case.diagonal_budget = Some(64 << 30);
    }
    let singles = args[3].ends_with("single");
    match args[3].trim_end_matches("-single") {
        "single" | "batch" => {}
        "form" => {
            case.diagonal_costs = Some(FORM_COSTS);
        }
        "waves" => {
            case.diagonal_costs = Some(tetraleaf_exec::helmholtz::DiagonalCosts {
                plane_wave: [0.; 2],
                pair: [1.; 2],
                ..FORM_COSTS
            });
        }
        _ => unreachable!(),
    };
    let mut problem = Problem::new(&case);
    let oracle = Oracle {
        potential: vec![],
        gradient: vec![],
    };
    for first in 0..if singles { 8 } else { 1 } {
        if singles {
            case.vectors = 1;
            problem.re.swap(0, first);
            problem.im.swap(0, first);
        }
        let run = run_output(&case, &problem, &oracle, cores / 4, &world).unwrap();
        let r = run.row;
        if world.rank() == 0 {
            let mut parts = [0.; 7];
            for ((w, p), d) in r
                .plane_wave_seconds
                .iter()
                .zip(&r.plane_wave_parts)
                .zip(&r.diagonal_seconds)
            {
                for (sum, t) in parts
                    .iter_mut()
                    .zip([w[0], p[1], p[2], p[3], d[2], d[3], d[4]])
                {
                    *sum += t;
                }
            }
            println!(
                "{key} {} {first} {} {} {parts:?} leaf={} p={:?} waves={:?} classes={:?}",
                args[3],
                r.build,
                r.evaluate,
                r.max_points_per_leaf,
                r.degrees,
                r.plane_wave,
                r.diagonal_classes
            );
        }
        let output = run.output;
        let export = || -> std::io::Result<()> {
            for v in 0..case.vectors {
                let path = format!(
                    "{}/{key}-{}.{}.{}",
                    args[4],
                    first + v,
                    args[3],
                    world.rank()
                );
                let mut out = BufWriter::new(std::fs::File::create_new(path)?);
                let phi = output.potential_of(v);
                let g = output.gradient_of(v).unwrap();
                for i in 0..output.ntargets() {
                    for (x, grad) in [
                        (phi.re[i], &g.re[i]),
                        (phi.im.unwrap()[i], &g.im.unwrap()[i]),
                    ] {
                        for y in std::iter::once(&x).chain(grad) {
                            if !y.is_finite() {
                                return Err(std::io::Error::other("non-finite field"));
                            }
                            out.write_all(&y.to_le_bytes())?;
                        }
                    }
                }
                out.flush()?;
            }
            Ok(())
        };
        let mut failed = false;
        world.all_reduce_into(
            &export().is_err(),
            &mut failed,
            mpi::collective::SystemOperation::logical_or(),
        );
        assert!(!failed);
    }
}
