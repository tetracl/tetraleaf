//! The Helmholtz FMM's device path (Helmholtz CH7.2a): its own executable, whose one test
//! initialises MPI at `Threading::Funneled`, over the scenarios of `helmholtz_common/`.
//!
//! - **The refusals** (every build, every rank, before any table): f32 with a device backend
//!   and Metal (`HelmholtzFmmError::DevicePrecision`: the device path is f64 only), a backend
//!   not compiled in (`SettingsError::BackendNotCompiled`), `pair_calls` with a device
//!   (`HelmholtzFmmError::DevicePairCalls`), a device on some ranks only
//!   (`HelmholtzFmmError::BackendDiffers`, several ranks).
//! - **Every kind on the host** (CH7.2a's placement): on each device backend compiled in and
//!   present (the CPU runtime; CUDA where built with `cuda`, on locust), the device FMM's output
//!   is the host FMM's of the same settings bit for bit, on real k, complex k and Yukawa (the
//!   one-plane path and complex charges), one and three vectors, with and without gradients, on
//!   one rank and on P ranks (where also the one-rank device FMM over the union, bit for bit),
//!   in two evaluations in a row; and the library's defaults on the clusters at kD = 100 (the
//!   diagonal form, its source signatures per node on several ranks of one node: every M2L call
//!   reaches the host operator, a collective over the node there), in release builds.
//! - **The transfers** of an evaluation: one upload of the local source store, one zeroing
//!   launch, per level with targets one download and one upload for each of L2P, M2P and P2P,
//!   the output's download, and on several ranks one upload of the ghost tail.
//! - **Charges and dipoles** at every source on the cube at kD = 1, bit for bit, and the output
//!   pass's oracle `reference_output` on every case above, the evaluation's bits.
//! - **A device error** (`inject_device_error` on rank 0): the evaluation fails on rank 0 with
//!   `FmmError::Device` and on the others with `HelmholtzFmmError::OtherRank`.
//!
//! Without a device feature only the refusals run. By hand, on the CPU runtime at 1 and 2 ranks
//! (macOS: `HWLOC_COMPONENTS=-darwin` and the loopback flags of the root `CLAUDE.md`):
//!
//! ```sh
//! RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cpu --release --test helmholtz_device
//! .github/scripts/run-mpi-tests.sh build helmholtz_device   # with MPI_TESTS_FEATURES=cpu
//! ```
//!
//! and with CUDA on locust (`tools/gh200/remote.sh`), `--features cpu,cuda`.

use std::time::Instant;

use mpi::Threading;
use mpi::topology::SimpleCommunicator;
use mpi::traits::Communicator;
use tetraleaf_exec::fmm::{Backend, FmmError, SettingsError};
#[cfg(feature = "gpu")]
use tetraleaf_exec::fmm::{OperatorKind, Placement};
use tetraleaf_exec::helmholtz::{
    ChargeKind, Degrees, HelmholtzFmm, HelmholtzFmmBuilder, HelmholtzFmmError, Output, SourceType,
    Wavenumber,
};

#[allow(
    dead_code,
    reason = "shared by the Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::dipoles::{DipoleInputs, run_sources};
use helmholtz_common::*;

/// The device backends to run: those compiled in whose device comes up.
fn device_backends() -> (Vec<Backend>, Vec<String>) {
    #[cfg_attr(
        not(feature = "gpu"),
        expect(unused_mut, reason = "no device without gpu")
    )]
    let mut run = Vec::new();
    let mut not_run = Vec::new();
    for backend in [Backend::Cpu, Backend::Cuda] {
        if !backend.is_compiled() {
            not_run.push(format!("{backend} (not compiled in)"));
            continue;
        }
        #[cfg(feature = "gpu")]
        match backend.probe() {
            Ok(info) => {
                println!("device {backend}: {} ({})", info.name, info.compiler);
                run.push(backend);
            }
            Err(reason) => not_run.push(format!("{backend} ({reason})")),
        }
    }
    // Metal has no f64, so the Helmholtz device path never runs there (refused).
    not_run.push("metal (refused: f64 only)".to_owned());
    (run, not_run)
}

/// The settings' refusals, each on every rank before any table is built.
fn check_refusals(comm: &SimpleCommunicator) {
    let scenario = &scenarios()[1];
    let inputs = Inputs::new(scenario, 1, comm);
    let builder = default_builder(scenario);
    let not_compiled = |error: &HelmholtzFmmError, backend: Backend| {
        matches!(
            error,
            HelmholtzFmmError::Build(FmmError::InvalidSettings(
                SettingsError::BackendNotCompiled { backend: b }
            )) if *b == backend
        )
    };
    for backend in [Backend::Cpu, Backend::Metal, Backend::Cuda] {
        // f32: refused on every device backend.
        let error = builder
            .clone()
            .backend(backend)
            .build::<f32, _>(&inputs.sources, &inputs.targets, comm)
            .err()
            .unwrap_or_else(|| panic!("f32 on {backend}: built"));
        if backend.is_compiled() {
            assert!(
                matches!(error, HelmholtzFmmError::DevicePrecision(b) if b == backend),
                "f32 on {backend}: {error}"
            );
        } else {
            assert!(not_compiled(&error, backend), "f32 on {backend}: {error}");
        }
        // f64: refused on Metal and where not compiled in.
        if backend == Backend::Metal || !backend.is_compiled() {
            let error = builder
                .clone()
                .backend(backend)
                .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
                .err()
                .unwrap_or_else(|| panic!("f64 on {backend}: built"));
            if backend.is_compiled() {
                assert!(
                    matches!(error, HelmholtzFmmError::DevicePrecision(Backend::Metal)),
                    "f64 on Metal: {error}"
                );
            } else {
                assert!(not_compiled(&error, backend), "f64 on {backend}: {error}");
            }
        }
        // A device on some ranks only: every rank refused (several ranks).
        if comm.size() > 1 && backend.is_compiled() && backend != Backend::Metal {
            let mixed = if comm.rank() == 0 {
                backend
            } else {
                Backend::Host
            };
            let error = builder
                .clone()
                .backend(mixed)
                .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
                .err()
                .unwrap_or_else(|| panic!("{backend} on rank 0 alone: built"));
            assert!(
                matches!(error, HelmholtzFmmError::BackendDiffers),
                "{backend} on rank 0 alone: {error}"
            );
        }
        // pair_calls: a setting of the host path.
        if backend.is_compiled() && backend != Backend::Metal {
            let error = builder
                .clone()
                .backend(backend)
                .pair_calls(true)
                .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
                .err()
                .unwrap_or_else(|| panic!("pair_calls on {backend}: built"));
            assert!(
                matches!(error, HelmholtzFmmError::DevicePairCalls),
                "pair_calls on {backend}: {error}"
            );
        }
    }
}

/// Builds and evaluates `builder` on `backend` twice; the two outputs are the same bits.
fn run_twice<'o>(
    builder: &HelmholtzFmmBuilder,
    backend: Backend,
    inputs: &Inputs,
    kind: ChargeKind,
    comm: &'o SimpleCommunicator,
) -> (HelmholtzFmm<'o, f64>, Output<f64>) {
    let (mut fmm, first) = run(&builder.clone().backend(backend), inputs, kind, comm);
    let second = fmm
        .evaluate(&inputs.charges(kind))
        .unwrap_or_else(|error| panic!("rank {}: the second evaluation: {error}", comm.rank()));
    assert_same(
        &format!("{backend}: a second evaluation"),
        &second,
        &first,
        comm,
    );
    (fmm, first)
}

/// The transfers of the last evaluation of `fmm`, every kind on the host, agreed by every
/// rank: at most one upload of the local source store and one zeroing launch (none where the
/// rank holds no value), per level whose local leaves hold a target a download and an upload
/// for each of L2P, M2P and P2P (a call whose leaves hold no target moves nothing: a balanced
/// tree has empty leaves), the output's download, on several ranks at most one upload of the
/// ghost tail; one sync per download; every kind on the host. The bytes are not asserted.
#[cfg(feature = "gpu")]
fn check_transfers(fmm: &HelmholtzFmm<'_, f64>, what: &str, comm: &SimpleCommunicator) {
    let evaluation = fmm.device_counters().expect("a device FMM").evaluation;
    let leaves = fmm.plan().index().leaves();
    let levels = (0..fmm.plan().nlevels())
        .filter(|&level| !leaves.local(level).is_empty())
        .count() as u64;
    let ghosts = u64::from(!leaves.ghosts().is_empty());
    let fallback = evaluation.downloads.saturating_sub(1);
    let extra = evaluation.uploads.checked_sub(fallback);
    let checks = [
        (evaluation.launches <= 1, "at most the zeroing launch"),
        (
            evaluation.syncs == evaluation.downloads,
            "one sync per download",
        ),
        (evaluation.downloads >= 1, "the output's download"),
        (fallback.is_multiple_of(3), "L2P, M2P and P2P per level"),
        (
            fallback <= 3 * levels,
            "at most the levels with local leaves",
        ),
        (
            extra.is_some_and(|extra| extra <= 1 + ghosts),
            "the uploads: the fallbacks', the sources' and the ghosts'",
        ),
        (
            OperatorKind::ALL
                .iter()
                .all(|&kind| fmm.placement(kind) == Placement::Host),
            "every kind on the host",
        ),
    ];
    let failed: Vec<&str> = checks
        .iter()
        .filter(|(ok, _)| !ok)
        .map(|(_, why)| *why)
        .collect();
    if !failed.is_empty() {
        eprintln!("rank {}: {what}: {failed:?}; {evaluation:?}", comm.rank());
    }
    assert!(everywhere(failed.is_empty(), comm), "{what}: the transfers");
}

/// On `backend`, every kind on the host: the device FMM against the host FMM of `builder`, bit
/// for bit, with `m` vectors; its transfers; on P ranks the one-rank device FMM over the union.
fn check_host_bits(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    m: usize,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let what = format!("{backend}: {} with {m} vectors", scenario.name);
    let inputs = Inputs::new(scenario, m, comm);
    let kind = scenario.charges;
    let builder = builder.clone().vectors(m);
    let (_, host) = run(&builder, &inputs, kind, comm);
    let (fmm, device) = run_twice(&builder, backend, &inputs, kind, comm);
    assert_same(&what, &device, &host, comm);
    #[cfg(feature = "gpu")]
    check_transfers(&fmm, &what, comm);
    // The output pass's oracle reads the device's output too.
    assert_same(
        &format!("{what}: reference_output"),
        &fmm.reference_output(),
        &device,
        comm,
    );
    drop(fmm);
    check_one_rank(
        &what,
        &builder.backend(backend),
        &inputs,
        kind,
        &device,
        comm,
    );
    if comm.rank() == 0 {
        println!("{what}: the host's bits");
    }
}

/// On `backend`, charges and dipoles at every source (the source store's widest points), every
/// kind on the host: the device FMM's output is the host FMM's bit for bit.
fn check_dipoles(backend: Backend, comm: &SimpleCommunicator) {
    let scenario = &scenarios()[1];
    let inputs = DipoleInputs::new(scenario, comm);
    let how = (scenario.charges, SourceType::ChargesAndDipoles);
    let builder = default_builder(scenario);
    let (_, host) = run_sources(&builder, &inputs, how, comm);
    let (_, device) = run_sources(&builder.backend(backend), &inputs, how, comm);
    assert_same(
        &format!("{backend}: charges and dipoles"),
        &device,
        &host,
        comm,
    );
}

/// On `backend`, a device error injected on rank 0 fails the evaluation on every rank.
fn check_device_error(backend: Backend, comm: &SimpleCommunicator) {
    let scenario = &scenarios()[1];
    let inputs = Inputs::new(scenario, 1, comm);
    let builder = default_builder(scenario).backend(backend);
    let (mut fmm, _) = run(&builder, &inputs, scenario.charges, comm);
    if comm.rank() == 0 {
        fmm.inject_device_error();
    }
    let error = fmm
        .evaluate(&inputs.charges(scenario.charges))
        .err()
        .unwrap_or_else(|| panic!("rank {}: the injected error was not returned", comm.rank()));
    let expected = if comm.rank() == 0 {
        matches!(error, HelmholtzFmmError::Build(FmmError::Device(_)))
    } else {
        matches!(error, HelmholtzFmmError::OtherRank)
    };
    assert!(
        everywhere(expected, comm),
        "{backend}: the injected device error, agreed: rank {} returned {error}",
        comm.rank()
    );
}

#[test]
fn helmholtz_device() {
    let (universe, provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("MPI initialises once per test executable");
    assert!(
        provided >= Threading::Funneled,
        "MPI provides {provided:?}, below Funneled"
    );
    let comm = universe.world();
    let start = Instant::now();
    check_refusals(&comm);
    let (backends, not_run) = device_backends();
    let release = !cfg!(debug_assertions);
    // Real k (the clusters at kD = 20, real charges, separate targets; the cube at kD = 1,
    // complex charges, gradients), complex k (kD = 20 + 2i, gradients, rank 0 empty), Yukawa
    // (κD = 1, the one-plane path, gradients, rank 0 empty; κD = 30, complex charges).
    let cases = [
        scenarios()[2].clone(),
        scenarios()[1].clone(),
        scenarios()[0].clone(),
        yukawa_scenarios()[0].clone(),
        yukawa_scenarios()[1].clone(),
    ];
    for &backend in &backends {
        for scenario in &cases {
            for m in [1, 3] {
                check_host_bits(scenario, &default_builder(scenario), m, backend, &comm);
            }
        }
        // The library's defaults (the diagonal form; on several ranks of a node the tables and
        // the source signatures per node) on the clusters at kD = 100.
        if release {
            let scenario = &scenarios()[5];
            let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
            let defaults = HelmholtzFmmBuilder::new(k, Degrees::Tolerance(1e-6))
                .charges(scenario.charges)
                .gradients(scenario.gradients);
            check_host_bits(scenario, &defaults, 1, backend, &comm);
        }
        check_dipoles(backend, &comm);
        check_device_error(backend, &comm);
    }
    if comm.rank() == 0 {
        let names: Vec<String> = backends.iter().map(ToString::to_string).collect();
        println!(
            "helmholtz_device: {} ranks, {:.1} s; backends run: {}; not run: {}",
            comm.size(),
            start.elapsed().as_secs_f64(),
            if names.is_empty() {
                "none".to_owned()
            } else {
                names.join(", ")
            },
            not_run.join(", ")
        );
    }
}
