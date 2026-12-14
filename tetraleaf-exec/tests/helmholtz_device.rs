//! The Helmholtz FMM's device path (Helmholtz CH7.2a, CH7.2c): its own executable, whose one test
//! initialises MPI at `Threading::Funneled`, over the scenarios of `helmholtz_common/`.
//!
//! - **The refusals** (every build, every rank, before any table): f32 with a device backend
//!   and Metal (`HelmholtzFmmError::DevicePrecision`: the device path is f64 only), a backend
//!   not compiled in (`SettingsError::BackendNotCompiled`), `pair_calls` with a device
//!   (`HelmholtzFmmError::DevicePairCalls`), a device on some ranks only
//!   (`HelmholtzFmmError::BackendDiffers`, several ranks).
//! - **Every kind on the host** (CH7.2a's placement, by `host_fallback` since CH7.2c, which puts
//!   P2P on the device by default): on each device backend compiled in and
//!   present (the CPU runtime; CUDA where built with `cuda`, on locust), the device FMM's output
//!   is the host FMM's of the same settings bit for bit, on real k, complex k and Yukawa (the
//!   one-plane path and complex charges), one and three vectors, with and without gradients, on
//!   one rank and on P ranks (where also the one-rank device FMM over the union, bit for bit),
//!   in two evaluations in a row; and the library's defaults on the clusters at kD = 100 (the
//!   diagonal form, its source signatures per node on several ranks of one node: every M2L call
//!   reaches the host operator, a collective over the node there), in release builds.
//! - **The transfers** of an evaluation: one upload of the local source store, one zeroing
//!   launch, per level with targets one download and one upload for each of L2P, M2P and P2P
//!   (with P2P on the device: L2P and M2P, and at most one P2P launch per level), the output's
//!   download, and on several ranks one upload of the ghost tail.
//! - **P2P on the device** (CH7.2c, the default placement): on each backend the device FMM
//!   against the host FMM of the same settings, φ and ∇φ within 10⁻¹² relative L2 over every
//!   target (`difference`), and the errors of both against the direct sum, every target, per
//!   vector (`errors`, `dipole_errors`), within 0.1 % of each other (|e_d / e_h − 1| ≤ 10⁻³);
//!   two evaluations bit for bit; on P ranks the one-rank device FMM bit for bit. Real k, complex
//!   k and Yukawa (real and complex charges), one and three vectors, the defaults at kD = 100
//!   (release); dipoles alone and with charges, real and complex moments, on each kind of k.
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
#[cfg(feature = "gpu")]
use tetraleaf_exec::fmm::Placement;
use tetraleaf_exec::fmm::{Backend, FmmError, OperatorKind, SettingsError};
use tetraleaf_exec::helmholtz::{
    ChargeKind, Degrees, HelmholtzFmm, HelmholtzFmmBuilder, HelmholtzFmmError, Output, SourceType,
    Wavenumber,
};

#[allow(
    dead_code,
    reason = "shared by the Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::dipoles::{DipoleInputs, check_one_rank_sources, dipole_errors, run_sources};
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

/// The device FMM's relative L2 difference from the host FMM of the same settings, φ and ∇φ
/// over every target (Helmholtz CH7.2c's acceptance).
const DEVICE_DIFFERENCE: f64 = 1e-12;

/// The device FMM's errors against the direct sum may differ from the host FMM's by this
/// fraction of the host's (Helmholtz CH7.2c's acceptance, docs/phase4/README.md's 0.1 %).
const ERROR_RATIO: f64 = 1e-3;

/// Every kind on the host fallback: the host FMM's bits.
const EVERY_KIND: [OperatorKind; 8] = OperatorKind::ALL;

/// The transfers of the last evaluation of `fmm`, agreed by every rank: at most one upload of
/// the local source store and one zeroing launch (none where the rank holds no value), per
/// level whose local leaves hold a target a download and an upload for each of L2P, M2P and,
/// with `p2p_on_device` false, P2P (a call whose leaves hold no target moves nothing: a balanced
/// tree has empty leaves), with it at most one P2P launch per such level, the output's download,
/// on several ranks at most one upload of the ghost tail; one sync per download; P2P where
/// `p2p_on_device` says and every other kind on the host. The bytes are not asserted.
#[cfg(feature = "gpu")]
fn check_transfers(
    fmm: &HelmholtzFmm<'_, f64>,
    what: &str,
    p2p_on_device: bool,
    comm: &SimpleCommunicator,
) {
    let evaluation = fmm.device_counters().expect("a device FMM").evaluation;
    let leaves = fmm.plan().index().leaves();
    let levels = (0..fmm.plan().nlevels())
        .filter(|&level| !leaves.local(level).is_empty())
        .count() as u64;
    let ghosts = u64::from(!leaves.ghosts().is_empty());
    let fallback = evaluation.downloads.saturating_sub(1);
    let extra = evaluation.uploads.checked_sub(fallback);
    // The fallback kinds with a download and an upload per level: L2P, M2P and P2P on the host.
    let kinds = if p2p_on_device { 2 } else { 3 };
    let launches = if p2p_on_device { 1 + levels } else { 1 };
    let placed = |kind: OperatorKind| {
        if kind == OperatorKind::P2p && p2p_on_device {
            Placement::Device
        } else {
            Placement::Host
        }
    };
    let checks = [
        (
            evaluation.launches <= launches,
            "at most the zeroing launch and a P2P launch per level",
        ),
        (
            evaluation.syncs == evaluation.downloads,
            "one sync per download",
        ),
        (evaluation.downloads >= 1, "the output's download"),
        (
            fallback.is_multiple_of(kinds),
            "a download per host-fallback kind and level",
        ),
        (
            fallback <= kinds * levels,
            "at most the levels with local leaves",
        ),
        (
            extra.is_some_and(|extra| extra <= 1 + ghosts),
            "the uploads: the fallbacks', the sources' and the ghosts'",
        ),
        (
            OperatorKind::ALL
                .iter()
                .all(|&kind| fmm.placement(kind) == placed(kind)),
            "P2P where placed, every other kind on the host",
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
    let builder = builder.clone().vectors(m).host_fallback(EVERY_KIND);
    let (_, host) = run(&builder, &inputs, kind, comm);
    let (fmm, device) = run_twice(&builder, backend, &inputs, kind, comm);
    assert_same(&what, &device, &host, comm);
    #[cfg(feature = "gpu")]
    check_transfers(&fmm, &what, false, comm);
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
    let builder = default_builder(scenario).host_fallback(EVERY_KIND);
    let (_, host) = run_sources(&builder, &inputs, how, comm);
    let (_, device) = run_sources(&builder.backend(backend), &inputs, how, comm);
    assert_same(
        &format!("{backend}: charges and dipoles"),
        &device,
        &host,
        comm,
    );
}

/// The errors (φ, ∇φ) of the device FMM and of the host FMM against the direct sum, of one vector.
type ErrorPair = ((f64, f64), (f64, f64));

/// The device FMM's output `device` against the host FMM's `host` of the same settings: φ and ∇φ
/// within [`DEVICE_DIFFERENCE`] relative L2 over every target, and each pair of errors against the
/// direct sum (φ, ∇φ; per vector) within [`ERROR_RATIO`] of the host's; agreed (the measures are
/// global sums). Prints the worst of each on rank 0.
fn check_close(
    what: &str,
    (device, host): (&Output<f64>, &Output<f64>),
    errors: &[ErrorPair],
    comm: &SimpleCommunicator,
) {
    let (phi, grad) = difference(device, host, comm);
    assert!(
        phi <= DEVICE_DIFFERENCE && grad <= DEVICE_DIFFERENCE,
        "{what}: the device FMM differs from the host's by {phi:.2e} (φ), {grad:.2e} (∇φ)"
    );
    // A zero host error (∇φ without gradients) asks for a zero device error.
    let ratio = |d: f64, h: f64| {
        if h == 0.0 {
            if d == 0.0 { 0.0 } else { f64::INFINITY }
        } else {
            (d / h - 1.0).abs()
        }
    };
    let mut worst = 0.0f64;
    for &((d_phi, d_grad), (h_phi, h_grad)) in errors {
        let r = ratio(d_phi, h_phi).max(ratio(d_grad, h_grad));
        assert!(
            r <= ERROR_RATIO,
            "{what}: errors against the direct sum {d_phi:.3e}, {d_grad:.3e} (device) and \
             {h_phi:.3e}, {h_grad:.3e} (host): {r:.2e} apart"
        );
        worst = worst.max(r);
    }
    if comm.rank() == 0 {
        let (e_phi, e_grad) = errors[0].1;
        println!(
            "{what}: device − host {phi:.2e} (φ), {grad:.2e} (∇φ); host errors {e_phi:.2e}, \
             {e_grad:.2e}; error ratios within {worst:.2e}"
        );
    }
}

/// On `backend`, P2P on the device (the default placement, Helmholtz CH7.2c): the device FMM of
/// `builder` with `m` vectors against the host FMM ([`check_close`]), two evaluations bit for bit,
/// the placement and transfers, `reference_output`, and on P ranks the one-rank device FMM.
fn check_device_p2p(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    m: usize,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let what = format!(
        "{backend}, P2P on the device: {} with {m} vectors",
        scenario.name
    );
    let inputs = Inputs::new(scenario, m, comm);
    let kind = scenario.charges;
    let builder = builder.clone().vectors(m);
    let (_, host) = run(&builder, &inputs, kind, comm);
    let (fmm, device) = run_twice(&builder, backend, &inputs, kind, comm);
    #[cfg(feature = "gpu")]
    check_transfers(&fmm, &what, true, comm);
    assert_same(
        &format!("{what}: reference_output"),
        &fmm.reference_output(),
        &device,
        comm,
    );
    drop(fmm);
    let errors: Vec<_> = (0..m)
        .map(|v| {
            (
                errors(scenario, &inputs, &device, v, comm),
                errors(scenario, &inputs, &host, v, comm),
            )
        })
        .collect();
    check_close(&what, (&device, &host), &errors, comm);
    check_one_rank(
        &what,
        &builder.backend(backend),
        &inputs,
        kind,
        &device,
        comm,
    );
}

/// On `backend`, P2P on the device with `sources` (dipoles alone, or charges and dipoles; real or
/// complex moments as the scenario's charges): the device FMM against the host FMM
/// ([`check_close`] with `dipole_errors`), and on P ranks the one-rank device FMM.
fn check_device_dipoles(
    scenario: &Scenario,
    sources: SourceType,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let what = format!("{backend}, P2P on the device: {}, {sources}", scenario.name);
    let inputs = DipoleInputs::new(scenario, comm);
    let how = (scenario.charges, sources);
    let builder = default_builder(scenario);
    let (_, host) = run_sources(&builder, &inputs, how, comm);
    let device_builder = builder.backend(backend);
    let (fmm, device) = run_sources(&device_builder, &inputs, how, comm);
    #[cfg(feature = "gpu")]
    check_transfers(&fmm, &what, true, comm);
    drop(fmm);
    let errors = [(
        dipole_errors(scenario, &inputs, sources, &device, comm),
        dipole_errors(scenario, &inputs, sources, &host, comm),
    )];
    check_close(&what, (&device, &host), &errors, comm);
    check_one_rank_sources(&what, &device_builder, &inputs, how, &device, comm);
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
                check_device_p2p(scenario, &default_builder(scenario), m, backend, &comm);
            }
        }
        // The near field at ε = 10⁻⁶ (the kernel's contract against a tight FMM): the cube at
        // kD = 20, complex charges, gradients.
        if release {
            let scenario = &scenarios()[4];
            check_device_p2p(scenario, &default_builder(scenario), 1, backend, &comm);
        }
        // Dipoles on the device: real k (real moments on the clusters at kD = 20; complex on the
        // cube at kD = 1), complex k (kD = 20 + 2i, rank 0 empty), Yukawa (κD = 1, real; κD = 30,
        // complex), alone and with charges.
        for scenario in [
            &scenarios()[2],
            &scenarios()[1],
            &scenarios()[0],
            &yukawa_scenarios()[0],
            &yukawa_scenarios()[1],
        ] {
            for sources in [SourceType::Dipoles, SourceType::ChargesAndDipoles] {
                check_device_dipoles(scenario, sources, backend, &comm);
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
            check_device_p2p(scenario, &defaults, 1, backend, &comm);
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
