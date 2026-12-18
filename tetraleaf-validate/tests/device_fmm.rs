//! A smoke run of the core of the `device_fmm` example (Phase 4 T13) on CUDA (by hand on
//! locust or dps31; on the CubeCL CPU runtime until Helmholtz CHA.19 removed it): one small adaptive problem, the Plummer sphere at N = 3,000 with 32 points per
//! leaf (leaves on several levels, non-empty W and X lists, so every operator kind runs),
//! at p = 3 with gradients, against the host path of the same settings.
//!
//! Per precision (f64 under `Dense` and under `Rotation`, f32 under the device's static
//! rule):
//! - the device output within the FMM bounds of the host output (docs/phase4/README.md,
//!   "Accuracy measures"): relative L2 difference over every target and charge vector,
//!   φ and ∇φ, 1e-12 (f64) or 1e-5 (f32);
//! - each of the four errors against the direct sum (φ L2, φ max, ∇φ L2, ∇φ max: the
//!   root mean squares over the charge vectors at the sampled targets) within 0.1% (f64)
//!   or 5% (f32) of the host's;
//! - every kind on the device, one upload, one download and one sync per evaluation, two
//!   evaluations bit-identical, the stages timed synchronously, the strategy as asked.
//!
//! And the Helmholtz harness's device backend (Helmholtz CH7.6, `Case::backend`,
//! `helmholtz_fmm3d compare --backend`): `Case::defaults` on W1 with 20,000 points (a tree of
//! several levels, so that the errors are the FMM's, not round-off) at kD = 10 and 10 + 1i,
//! ε = 10⁻⁶, on CUDA against the host: the errors at the samples within 1.01× the
//! host's (the device contracts' 0.1 %), the work counts per level and kind the host's, every
//! kind on the device, the device's counters reported, and on several ranks the one-rank device
//! run's checksum (on several ranks the Laplace smoke above, a one-rank harness's, is left out
//! and named).
//!
//! Timings are measured but never asserted. Its own executable, because it initialises
//! MPI; feature `cuda`:
//!
//! ```text
//! RUST_MIN_STACK=8388608 cargo test -p tetraleaf-validate --features cuda --release --test device_fmm
//! ```
#![cfg(feature = "cuda")]

use mpi::topology::SimpleCommunicator;
use mpi::traits::Communicator;
use tetraleaf_exec::fmm::{Backend, OperatorKind, Placement};
use tetraleaf_exec::helmholtz::Degrees;
use tetraleaf_exec::tables::M2lStrategy;
use tetraleaf_validate::calibration::{Precision, Reference};
use tetraleaf_validate::device_fmm::{Settings, bounds, compare, error_ratios, measure};
use tetraleaf_validate::fmm_accuracy::{Config, Distribution};
use tetraleaf_validate::helmholtz_accuracy::{Case, Oracle, Problem, Row, complex_k, run};
use tetraleaf_validate::helmholtz_workloads::Workload;

/// The smoke problem: an adaptive Plummer tree small enough for a debug run.
const SMOKE: Config = Config {
    distribution: Distribution::Plummer,
    n: 3000,
    max_level: 16,
    max_points_per_leaf: 32,
    sampled: 200,
    charge_vectors: 2,
    seed: 0x713,
};

/// The degree.
const P: usize = 3;

#[test]
fn device_fmm_core_on_cuda() {
    let universe = mpi::initialize().expect("this test owns MPI initialization");
    let comm = universe.world();
    // Laplace's `device_fmm` harness runs on one rank (the crate's Map); on several ranks only the
    // Helmholtz check runs (Helmholtz CH7.6), named.
    if comm.size() == 1 {
        let reference = Reference::new(&SMOKE);
        for (precision, strategy) in [
            (Precision::F64, M2lStrategy::Dense),
            (Precision::F64, M2lStrategy::Rotation),
            (Precision::F32, M2lStrategy::Auto),
        ] {
            check(&reference, precision, strategy, &comm);
        }
    } else {
        println!(
            "Laplace's device_fmm smoke: one rank only, not run on {} ranks",
            comm.size()
        );
    }
    for k in [(10.0, 0.0), (10.0, 1.0)] {
        check_helmholtz_case(k, &comm);
    }
    println!("backends run: cuda; not run: metal (f32 only, the example by hand)");
}

/// Measures the host and the CPU runtime at `precision` and `strategy` and checks the
/// device against the host.
fn check(
    reference: &Reference,
    precision: Precision,
    strategy: M2lStrategy,
    comm: &SimpleCommunicator,
) {
    let host_strategy = match strategy {
        // The device's static rule in f32 is `Dense` (README decision 13).
        M2lStrategy::Auto => M2lStrategy::Dense,
        fixed => fixed,
    };
    let host = Settings {
        repeats: 2,
        ..Settings::host(1, host_strategy)
    };
    let device = Settings {
        repeats: 2,
        ..Settings::device(Backend::Cuda, strategy)
    };
    let host = measure(&SMOKE, reference, (precision, P), &host, comm).expect("the host builds");
    let device =
        measure(&SMOKE, reference, (precision, P), &device, comm).expect("the device builds");
    let (potential, gradient) = compare(&device, &host);
    let ratios = error_ratios(&device.run, &host.run);
    let (output_bound, error_bound) = bounds(precision);
    let run = device
        .run
        .device
        .as_ref()
        .expect("a device run reports its device");
    let [uploads, _, downloads, _, launches, syncs, _] = run.evaluation;
    println!(
        "{} {} p = {P}: device - host φ {potential:.2e}, ∇φ {gradient:.2e}; error ratios \
         {ratios:.4?}; {launches} launches; evaluate host {:.2} ms, device {:.2} ms; {}",
        precision.name(),
        device.settings,
        host.evaluation.as_secs_f64() * 1e3,
        device.evaluation.as_secs_f64() * 1e3,
        run.device,
    );

    assert!(
        potential <= output_bound && gradient <= output_bound,
        "device - host {potential:e}, {gradient:e} above {output_bound:e}"
    );
    for ratio in ratios {
        assert!(
            (ratio - 1.0).abs() <= error_bound,
            "error ratios {ratios:?} outside 1 ± {error_bound}"
        );
    }
    assert_eq!(
        run.on_device,
        OperatorKind::ALL.to_vec(),
        "every kind on the device"
    );
    assert_eq!(
        (uploads, downloads, syncs),
        (1, 1, 1),
        "the charges up, the output down, one sync"
    );
    assert!(
        device.identical && host.identical,
        "two evaluations bit-identical"
    );
    assert!(device.synchronous && !host.synchronous);
    assert_eq!(device.run.strategy, host_strategy, "the strategy as asked");
    assert!(device.tuning.is_none(), "no tuning without a cache");
    assert!(
        device.run.lists.w > 0 && device.run.lists.x > 0,
        "an adaptive tree with W and X lists"
    );
}

/// The Helmholtz harness's device backend (Helmholtz CH7.6): `Case::defaults` at `k` on W1 with
/// 20,000 points at ε = 10⁻⁶ on CUDA against the host of the same case.
fn check_helmholtz_case(k: (f64, f64), comm: &SimpleCommunicator) {
    let defaults = Case::defaults(Workload::W1n { n: 20_000 }, k, Degrees::Tolerance(1e-6));
    assert_eq!(defaults.backend, Backend::Host, "the library's default");
    let device_case = Case {
        backend: Backend::Cuda,
        ..defaults.clone()
    };
    // The host reference reads CUDA's machine class (the group B fix, #417): on an x86 host the
    // host's class gives other near pairs (the CPU runtime kept the host's class until CHA.19).
    let host_case = Case {
        machine_class_backend: Some(Backend::Cuda),
        ..defaults
    };
    let problem = Problem::new(&host_case);
    let oracle = Oracle::sharded(complex_k(&host_case), &problem, true, 1, comm);
    let host = run(&host_case, &problem, &oracle, 1, comm).expect("the host FMM runs");
    let device = run(&device_case, &problem, &oracle, 1, comm).expect("the device FMM runs");
    assert_eq!(host.backend, Backend::Host);
    assert!(host.device.is_none(), "no device summary on the host");
    assert_eq!(device.backend, Backend::Cuda);
    let summary = device.device.expect("a device run reports its device");
    let [host_errors, device_errors] = [&host, &device].map(|r| *r.errors.last().expect("errors"));
    println!(
        "Helmholtz W1 ({} levels) at k = {k:?}, ε = 1e-6, {} points, {} ranks: errors host {host_errors:?}, \
         cuda {device_errors:?}; evaluation counts {:?}, M2L launches {:?}",
        host.levels,
        problem.len(),
        comm.size(),
        summary.evaluation,
        summary.m2l
    );
    // M2L on some level (the leaf rule reads the machine class: 4 levels on NEON, 3 on x86).
    assert!(host.v_pairs.iter().sum::<usize>() > 0, "a tree with M2L");
    for (d, h) in device_errors.iter().zip(&host_errors) {
        assert!(
            *d <= 1.01 * h,
            "device errors {device_errors:?} beyond 1.01x the host's {host_errors:?}"
        );
    }
    assert_eq!(
        work(&device),
        work(&host),
        "the same work per level and kind"
    );
    assert_eq!(
        summary.placement,
        [Placement::Device; 8],
        "every kind on the device"
    );
    let [uploads, _, downloads, _, launches, syncs, _] = summary.evaluation;
    assert!(
        uploads > 0 && downloads > 0 && launches > 0 && syncs > 0,
        "the evaluation's counts {:?}",
        summary.evaluation
    );
    if comm.size() > 1 {
        let one = SimpleCommunicator::self_comm();
        let single =
            run(&device_case, &problem, &oracle, 1, &one).expect("the one-rank device FMM runs");
        assert_eq!(
            single.checksum, device.checksum,
            "ranks change the device's output"
        );
    }
}

/// A row's work counts per level and kind, summed over the ranks.
fn work(row: &Row) -> Vec<[u64; 9]> {
    let levels = row
        .rank_work
        .iter()
        .map(|r| r.counts.len())
        .max()
        .unwrap_or(0);
    (0..levels)
        .map(|l| {
            let mut sum = [0u64; 9];
            for rank in &row.rank_work {
                if let Some(c) = rank.counts.get(l) {
                    for (s, n) in sum.iter_mut().zip(c) {
                        *s += n;
                    }
                }
            }
            sum
        })
        .collect()
}
