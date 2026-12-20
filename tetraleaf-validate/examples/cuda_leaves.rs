//! One GH200 launch for M1.T9. See tools/helmholtz/tasks/ch7-9a.py.
//! Compare both fields to f64 direct sums (CONVENTIONS §3.15).

use mpi::{Threading, traits::*};
use std::path::Path;
use tetraleaf_exec::fmm::Backend;
use tetraleaf_exec::helmholtz::{Degrees, Machine, SourceType, rules::default_max_points_per_leaf};
use tetraleaf_validate::helmholtz_accuracy::{
    Case, Oracle, Problem, complex_k, errors, run_output,
};
use tetraleaf_validate::helmholtz_workloads::Workload;

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [cache, name, count, kd, eps, sources, leaf] = args.as_slice() else {
        panic!("expected cache workload N kD epsilon sources leaf");
    };
    let (universe, threading) = mpi::initialize_with_threading(Threading::Funneled).unwrap();
    assert!(threading >= Threading::Funneled);
    let world = universe.world();
    assert_eq!(world.size(), 1);
    let kd = kd.parse().unwrap();
    let n = count.parse().unwrap();
    let eps = eps.parse().unwrap();
    let mut case = Case::defaults(
        Workload::from_name(name, kd).unwrap(),
        (kd, 0.0),
        Degrees::Tolerance(eps),
    );
    case.sources = match sources.as_str() {
        "charges" => SourceType::Charges,
        "dipoles" => SourceType::Dipoles,
        _ => panic!("invalid source type"),
    };
    case.backend = Backend::Cuda;
    case.evaluations = 2;
    if leaf != "default" {
        case.max_points_per_leaf = Some(leaf.parse().unwrap());
    }
    let mut problem = Problem::new(&case);
    assert_eq!(problem.len(), n);
    assert_eq!(problem.sample.len(), 1000);
    let oracle = |p: &Problem| {
        Oracle::cached(Path::new(cache), complex_k(&case), p, true, 72, &world)
            .unwrap()
            .0
    };
    let run = run_output(&case, &problem, &oracle(&problem), 72, &world).unwrap();
    let row = run.row;
    assert_eq!(row.backend, Backend::Cuda);
    assert_eq!(
        row.max_points_per_leaf,
        case.max_points_per_leaf.unwrap_or_else(|| {
            let cuda = Machine::new(tetraleaf_simd::Isa::detect(), Backend::Cuda);
            default_max_points_per_leaf(Some(eps), cuda)
        })
    );
    let [p, g] = row.errors[0];
    println!(
        "{n} {} {} {} {p:e} {g:e}",
        row.max_points_per_leaf, row.build, row.evaluate
    );
    if n <= 100_000 {
        problem.sample = (0..n).collect();
        let [p, g] = errors(&run.output, &problem, &(0..n), &oracle(&problem), &world)[0];
        println!("{p:e} {g:e}");
    }
}
