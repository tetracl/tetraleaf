//! A13 producer. In each isolated checkout copy this file to
//! tetraleaf-bench/examples/m1_bits.rs. Run that example in release with
//! M1_LAPLACE set to the side's fresh directory and the core count as
//! argument. Repeat with --features cuda on the GH200. One rank only.

use mpi::traits::Communicator;
use std::io::Write;
use tetraleaf_bench::measure::{Problem, builder};
use tetraleaf_bench::options::{Command, parse};
use tetraleaf_exec::fmm::KindTiming;
use tetraleaf_validate::calibration::Precision;

fn main() {
    let (universe, level) = mpi::initialize_with_threading(mpi::Threading::Funneled).unwrap();
    assert!(level >= mpi::Threading::Funneled);
    let comm = universe.world();
    assert_eq!(comm.size(), 1);
    let cores = std::env::args().nth(1).unwrap();
    let dir = std::path::PathBuf::from(std::env::var_os("M1_LAPLACE").unwrap());
    let problem = Problem::new(1_000_000, 1000);
    let (backend, prefix, parts) = if cfg!(feature = "cuda") {
        ("cuda", "cuda-", "auto dense")
    } else {
        ("host", "", "auto dense classes rotation off")
    };
    for part in parts.split_whitespace() {
        let degrees = if part == "auto" || backend == "cuda" {
            "3,6,8"
        } else {
            "6"
        };
        let precision = if part == "off" { "f64" } else { "f32,f64" };
        let strategy = if part == "off" { "auto" } else { part };
        let Command::Run(options) = parse(&[
            "--backend",
            backend,
            "--degree",
            degrees,
            "--precision",
            precision,
            "--strategy",
            strategy,
        ])
        .unwrap() else {
            unreachable!()
        };
        for case in options.combinations() {
            assert_eq!(case.n, problem.points().len());
            assert_eq!(options.threads(), cores.parse::<usize>().unwrap());
            for (table, mode) in [
                ("summary", KindTiming::Off),
                ("kinds", KindTiming::Synchronous),
            ] {
                if part == "off" && table == "kinds" {
                    continue;
                }
                let key = format!(
                    "{cores}-{}-{}-{prefix}{part}-{table}",
                    case.precision.name(),
                    case.p
                );
                let mut out =
                    std::io::BufWriter::new(std::fs::File::create_new(dir.join(&key)).unwrap());
                macro_rules! emit {
                    ($t:ty) => {{
                        let charges = problem
                            .charges()
                            .iter()
                            .map(|&x| x as $t)
                            .collect::<Vec<_>>();
                        let mut fmm = builder::<$t>(&options, &case)
                            .kind_timings(mode)
                            .build(problem.points(), problem.points(), &comm)
                            .unwrap();
                        let output = fmm.evaluate(&charges).unwrap();
                        let gradient = output.gradient.unwrap();
                        assert_eq!(output.potential.len(), case.n);
                        assert_eq!(gradient.len(), case.n);
                        for x in output.potential.iter().chain(gradient.as_flattened()) {
                            assert!(x.is_finite());
                            out.write_all(&f64::from(*x).to_le_bytes()).unwrap();
                        }
                    }};
                }
                match case.precision {
                    Precision::F32 => emit!(f32),
                    Precision::F64 => emit!(f64),
                }
                out.flush().unwrap();
                println!("{key}");
            }
        }
    }
}
