//! The Helmholtz FMM's device path (Helmholtz CH7.2a, CH7.2c, CH7.3d, CH7.1b, CH7.4b, CH7.1c): its own executable, whose one test
//! initialises MPI at `Threading::Funneled`, over the scenarios of `helmholtz_common/`.
//!
//! - **The refusals** (every build, every rank, before any table): f32 with a device backend
//!   and Metal (`HelmholtzFmmError::DevicePrecision`: the device path is f64 only), a backend
//!   not compiled in (`SettingsError::BackendNotCompiled`), `pair_calls` with a device
//!   (`HelmholtzFmmError::DevicePairCalls`), a device on some ranks only
//!   (`HelmholtzFmmError::BackendDiffers`, several ranks).
//! - **Every kind on the host** (CH7.2a's placement, by `host_fallback` since CH7.2c, which puts
//!   P2P on the device by default, and CH7.3d the leaf operators): on each device backend compiled in and
//!   present (CUDA where built with `cuda`, on locust or dps31), the device FMM's output
//!   is the host FMM's of the same settings bit for bit, on real k, complex k and Yukawa (the
//!   one-plane path and complex charges), one and three vectors, with and without gradients, on
//!   one rank and on P ranks (where also the one-rank device FMM over the union, bit for bit),
//!   in two evaluations in a row; and the library's defaults on the clusters at kD = 100 (the
//!   diagonal form; with a device backend its source signatures per rank, CH7.4b), in release
//!   builds.
//! - **The transfers** of an evaluation: one upload of the local source store, one zeroing
//!   launch, per level with targets one download and one upload for each of L2P, M2P and P2P on
//!   the host, per level at most a launch for each kind on the device, an upload for each leaf
//!   kind there and a download for P2M and P2L there, the output's download, and on several ranks
//!   one upload of the ghost tail; one sync per download; each kind's `placement`.
//! - **P2P alone on the device** (CH7.2c; the leaf operators by `host_fallback`): on each backend
//!   the device FMM against the host FMM of the same settings, φ and ∇φ within 10⁻¹² relative L2
//!   over every target (`difference`), and the errors of both against the direct sum, every
//!   target, per vector (`errors`, `dipole_errors`), within 0.1 % of each other
//!   (|e_d / e_h − 1| ≤ 10⁻³); two evaluations bit for bit; on P ranks the one-rank device FMM
//!   bit for bit. Real k, complex k and Yukawa (real and complex charges), one and three vectors,
//!   the defaults at kD = 100 (release); dipoles alone and with charges, real and complex moments,
//!   on each kind of k.
//! - **The leaf operators on the device** (CH7.3d, the default placement: P2P, P2M, L2P, M2P and
//!   P2L): the same cases and measures, the difference from the host FMM within a hundredth of
//!   the host's error against the direct sum (docs/helmholtz/tasks/CH7.3d.md, "The reading");
//!   each leaf kind alone beside P2P; the stride path (p < q under `PlaneWaveRaise::M2l`) at
//!   ε = 10⁻⁸; the defaults on Yukawa at κD = 30 (pruning on; release).
//! - **The translations on the device** (CH7.1b, now the default placement with the leaf
//!   operators: M2M, L2L, and M2L on the levels whose M2L is Rotation's): the same cases and
//!   reading; the same under `HelmholtzM2l::Rotation`, so that the device's M2L runs on every level
//!   (asserted per kind that the default placement launches more than the same FMM with M2M, L2L
//!   or M2L on the host, on some rank); each of the seven kinds that move the
//!   expansions alone beside P2P under Rotation; the transfers with two uploads, a launch and a
//!   download per translation call (M2M per pass).
//! - **The diagonal form on the device** (CH7.4b; its M2L by default on the device's diagonal
//!   kernels, the source signatures per rank): `check_diagonal_launch` (some level takes the form,
//!   the device's diagonal calls launch on some rank, and none with M2L on the host) and the same
//!   reading as above, on the cube at kD = 20 + 2i, ε = 10⁻³ under Rotation and
//!   `HelmholtzDiagonal::Rule` (a whole level, one and three vectors), in release on the cube at kD = 20, ε = 10⁻⁶ under
//!   Rotation and the rule (mixed levels: the other pairs on RCR after F → R; one and three
//!   vectors) and the defaults on the clusters at kD = 100 and 200 (whole levels) and 100 + 2i
//!   (mixed); the transfers with the diagonal calls' launches beside the others'.
//! - **The matrix levels on the device** (CH7.1c; the M2L of Batched's and Dense's levels by default
//!   on Laplace's grouped GEMM over the planes' columns): `check_matrix_launch` (some level is a
//!   matrix level, its calls launch on some rank, none with M2L on the host), `check_matrix_locals`
//!   (M2L alone on the device: the locals of every matrix level within 10⁻¹² relative L2 of the
//!   host's) and the reading above, under `HelmholtzM2l::Batched` and `Dense` on real k with two
//!   and one multipole planes, complex k and Yukawa (one and two real columns), Batched with one and
//!   three vectors; in release Batched on the cube at kD = 20, ε = 10⁻⁶ (opt-level 0: Batched with one vector,
//!   Dense on the first case).
//! - **Charges and dipoles** at every source on the cube at kD = 1, bit for bit, and the output
//!   pass's oracle `reference_output` on every case above, the evaluation's bits.
//! - **A device error** (`inject_device_error` on rank 0): the evaluation fails on rank 0 with
//!   `FmmError::Device` and on the others with `HelmholtzFmmError::OtherRank`.
//!
//! "In release" above means every optimised build (opt-level 1 too); at opt-level 0
//! (`cfg(tetraleaf_unoptimized)`, Helmholtz CHA.16, CHA.21) those cases are left out.
//!
//! Without a device feature only the refusals run (CI). By hand with CUDA, at 1 and 2 ranks, on
//! locust (`tools/gh200/remote.sh`) or on dps31 for correctness (`tools/dps31/remote.sh`); the
//! CPU runtime ran it until Helmholtz CHA.19 removed it:
//!
//! ```sh
//! RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release --test helmholtz_device
//! .github/scripts/run-mpi-tests.sh build helmholtz_device   # with MPI_TESTS_FEATURES=cuda
//! ```

use std::time::Instant;

use mpi::Threading;
use mpi::topology::SimpleCommunicator;
use mpi::traits::Communicator;
#[cfg(feature = "gpu")]
use tetraleaf_exec::device::DataKind;
use tetraleaf_exec::fmm::{Backend, FmmError, OperatorKind, Placement, SettingsError};
use tetraleaf_exec::helmholtz::rules::F32_MIN_TOLERANCE;
use tetraleaf_exec::helmholtz::{
    ChargeKind, DegreeRule, Degrees, HelmholtzDiagonal, HelmholtzFmm, HelmholtzFmmBuilder,
    HelmholtzFmmError, HelmholtzM2l, Output, PlaneWaveRaise, SourceType, Wavenumber,
};
#[cfg(feature = "gpu")]
use tetraleaf_exec::helmholtz::{GlobalAssignment, MultipoleBuffers};

#[allow(
    dead_code,
    reason = "shared by the Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::dipoles::{DipoleInputs, check_one_rank_sources, dipole_errors, run_sources};
use helmholtz_common::*;

/// The device backends to run: those compiled in whose device comes up; CUDA runs every check,
/// Metal (no f64) the f32 checks alone (Helmholtz CH7.7).
fn device_backends() -> (Vec<Backend>, Vec<String>) {
    #[cfg_attr(
        not(feature = "gpu"),
        expect(unused_mut, reason = "no device without gpu")
    )]
    let mut run = Vec::new();
    let mut not_run = Vec::new();
    for backend in [Backend::Cuda, Backend::Metal] {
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
    for backend in [Backend::Metal, Backend::Cuda] {
        // f32 below its floor (Helmholtz CH7.7): refused in step 1 before the device opens.
        let tight = default_builder(&Scenario {
            degrees: Degrees::Tolerance(F32_MIN_TOLERANCE / 10.0),
            ..scenario.clone()
        })
        .backend(backend)
        .build::<f32, _>(&inputs.sources, &inputs.targets, comm)
        .err()
        .unwrap_or_else(|| panic!("f32 below the floor on {backend}: built"));
        assert!(
            matches!(tight, HelmholtzFmmError::F32Tolerance(_)),
            "f32 below the floor on {backend}: {tight}"
        );
        // f32 within it: refused only where not compiled in (Helmholtz CH7.7; f64 only before).
        if !backend.is_compiled() {
            let error = builder
                .clone()
                .backend(backend)
                .build::<f32, _>(&inputs.sources, &inputs.targets, comm)
                .err()
                .unwrap_or_else(|| panic!("f32 on {backend}: built"));
            assert!(not_compiled(&error, backend), "f32 on {backend}: {error}");
        }
        // f64: refused on Metal (no f64, as Laplace's) and where not compiled in.
        if backend == Backend::Metal || !backend.is_compiled() {
            let error = builder
                .clone()
                .backend(backend)
                .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
                .err()
                .unwrap_or_else(|| panic!("f64 on {backend}: built"));
            if backend.is_compiled() {
                assert!(
                    matches!(
                        error,
                        HelmholtzFmmError::Build(FmmError::InvalidSettings(
                            SettingsError::PrecisionUnsupported { .. }
                                | SettingsError::NoDevice { .. }
                        ))
                    ),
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
                .tune(|t| t.pair_calls(true))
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
/// over every target, with P2P alone on the device (Helmholtz CH7.2c's acceptance).
const DEVICE_DIFFERENCE: f64 = 1e-12;

/// With the leaf operators on the device (Helmholtz CH7.3d's acceptance, "within error"): the
/// device FMM's relative L2 difference from the host FMM, φ and ∇φ over every target, at most this
/// fraction of the host FMM's relative L2 error against the direct sum (the worst vector's).
const ERROR_FRACTION: f64 = 1e-2;

/// The device FMM's errors against the direct sum may differ from the host FMM's by this
/// fraction of the host's (Helmholtz CH7.2c's acceptance, docs/phase4/README.md's 0.1 %).
const ERROR_RATIO: f64 = 1e-3;

/// Every kind on the host fallback: the host FMM's bits.
const EVERY_KIND: [OperatorKind; 8] = OperatorKind::ALL;

/// The host FMM that is the reference of `builder`'s FMM on `backend`: the same settings, its
/// class-chosen constants read as `backend`'s with the builder's host fallback (the group B fix:
/// CUDA's machine class differs from an x86 host's).
fn host_reference(builder: &HelmholtzFmmBuilder, backend: Backend) -> HelmholtzFmmBuilder {
    builder.clone().tune(|t| t.machine_class_backend(backend))
}

/// The kinds that read or write the expansions: the leaf operators (Helmholtz CH7.3d) and the
/// translations (CH7.1b: M2M, L2L, and M2L on the levels whose M2L is Rotation's). P2P alone on
/// the device names them in `host_fallback`.
const EXPANSION_KINDS: [OperatorKind; 7] = [
    OperatorKind::P2m,
    OperatorKind::P2l,
    OperatorKind::L2p,
    OperatorKind::M2p,
    OperatorKind::M2m,
    OperatorKind::L2l,
    OperatorKind::M2l,
];

/// The kinds with device kernels: P2P (Helmholtz CH7.2c), the leaf operators (CH7.3d) and the
/// translations (CH7.1b), every kind.
const DEVICE_KINDS: [OperatorKind; 8] = OperatorKind::ALL;

/// The kinds of [`DEVICE_KINDS`] not named in `fallback`: those a device FMM with
/// `host_fallback(fallback)` runs on the device.
fn on_device(fallback: &[OperatorKind]) -> Vec<OperatorKind> {
    DEVICE_KINDS
        .into_iter()
        .filter(|kind| !fallback.contains(kind))
        .collect()
}

/// The transfers of the last evaluation of `fmm`, agreed by every rank, with the kinds `device`
/// on the device and every other kind on the host (`placement`), the expansions resident on the
/// device (Helmholtz CH7.8), by kind of data (`evaluation_traffic`):
/// - the local source store's values up at most once, the ghost tail at most once, the output down
///   once and nothing else of the output;
/// - each exchange's packed values exactly its values ([`HelmholtzReport::exchange_values`]): the
///   sent ones down (one download per reduction level and local-exchange level that sends, one for
///   the top and the multipole exchange), the received ones up;
/// - the host-fallback level calls (`host_calls`) alone move the expansions: per call at most two
///   regions down and one up (a diagonal level's other pairs on the host two down and one up), and
///   only where they ran; the kinds that move the target output at most a download and an upload
///   per level whose local leaves hold a target;
/// - no host call of P2P on the device; of another kind at most one per level (M2M per pass): a level
///   above its kernels' degree (`rcr_max_degree` for RCR) or an M2L family the device does
///   not take;
/// - one sync per download; on one rank with every kind on the device and no host call, Laplace's
///   minimum: one upload, one download, one sync.
///
/// The launches: at most the zeroing ones (the output's, and each level's multipoles and locals),
/// one per level and kind on the device (M2M one per pass), the exchanges' gathers and scatters,
/// beside the diagonal, matrix and exponential level calls' own.
#[cfg(feature = "gpu")]
fn check_transfers(
    fmm: &HelmholtzFmm<'_, f64>,
    what: &str,
    device: &[OperatorKind],
    comm: &SimpleCommunicator,
) {
    let counters = fmm.device_counters().expect("a device FMM");
    let evaluation = counters.evaluation;
    let traffic = counters.evaluation_traffic;
    let leaves = fmm.plan().index().leaves();
    let nlevels = fmm.plan().nlevels() as u64;
    let levels = (0..fmm.plan().nlevels())
        .filter(|&level| !leaves.local(level).is_empty())
        .count() as u64;
    let ghosts = u64::from(!leaves.ghosts().is_empty());
    let placed = |kind: OperatorKind| device.contains(&kind);
    let count = |kinds: &[OperatorKind]| kinds.iter().filter(|&&kind| placed(kind)).count() as u64;
    // The host-fallback kinds that move the target output: a download and an upload per level.
    let output_kinds = 3 - count(&[OperatorKind::L2p, OperatorKind::M2p, OperatorKind::P2p]);
    let host_calls: u64 = counters.host_calls.iter().sum();
    let expansion_calls = host_calls - counters.host_calls[OperatorKind::P2p as usize];
    let x = fmm.report().exchange_values();
    let bytes = |values: usize| 8 * values as u64;
    let get = |data: DataKind| traffic.get(data);
    // The zeroing launches (the output's, each level's multipoles and locals), a launch per level
    // and kind on the device (M2M's two passes), and per level at most one gather or scatter for each
    // of the seven exchange events (the reduction's send and receive, the sent multipoles, the top,
    // the received multipoles, the locals' send and receive).
    let launches = 1
        + 2 * nlevels
        + (count(&DEVICE_KINDS) + count(&[OperatorKind::M2m])) * nlevels
        + 7 * nlevels;
    let fallback = [DataKind::FallbackMultipoles, DataKind::FallbackLocals]
        .map(get)
        .iter()
        .fold((0, 0), |(down, up), t| (down + t.downloads, up + t.uploads));
    let output = get(DataKind::FallbackTargetOutput);
    let mut checks = vec![
        (
            evaluation.launches
                - counters.diagonal_launches
                - counters.matrix_launches
                - counters.plane_wave_launches
                <= launches,
            "at most the zeroing launches, a launch per level and kind on the device and the \
             exchanges' gathers and scatters, beside the diagonal, matrix and exponential level \
             calls' launches",
        ),
        (
            counters.diagonal_launches == 0 || placed(OperatorKind::M2l),
            "diagonal launches only with M2L on the device",
        ),
        (
            counters.matrix_launches == 0 || placed(OperatorKind::M2l),
            "matrix launches only with M2L on the device",
        ),
        (
            counters.plane_wave_launches == 0 || placed(OperatorKind::M2l),
            "exponential M2L launches only with M2L on the device",
        ),
        (
            evaluation.syncs == evaluation.downloads,
            "one sync per download",
        ),
        (
            traffic.total().uploads == evaluation.uploads
                && traffic.total().downloads == evaluation.downloads,
            "every transfer counted by its kind of data",
        ),
        (
            get(DataKind::Output).downloads == 1 && get(DataKind::Output).uploads == 0,
            "the output's one download",
        ),
        (
            get(DataKind::Charges).uploads <= 1 && get(DataKind::Charges).downloads == 0,
            "the local source store's one upload",
        ),
        (
            get(DataKind::GhostSources).uploads <= ghosts,
            "the ghost tail's one upload",
        ),
        (
            get(DataKind::SentReduction).download_bytes == bytes(x.sent_reduction)
                && get(DataKind::SentReduction).downloads == x.send_levels[0] as u64
                && get(DataKind::ReceivedReduction).upload_bytes == bytes(x.received_reduction),
            "the upward reduction's values",
        ),
        (
            get(DataKind::SentMultipoles).download_bytes == bytes(x.sent_multipoles)
                && get(DataKind::SentMultipoles).downloads == u64::from(x.sent_multipoles > 0)
                && get(DataKind::TopMultipoles).upload_bytes == bytes(x.received_top)
                && get(DataKind::ReceivedMultipoles).upload_bytes == bytes(x.received_multipoles),
            "the multipole exchange's and the replicated top's values",
        ),
        (
            get(DataKind::SentLocals).download_bytes == bytes(x.sent_locals)
                && get(DataKind::SentLocals).downloads == x.send_levels[1] as u64
                && get(DataKind::ReceivedLocals).upload_bytes == bytes(x.received_locals),
            "the assigned Global locals' values",
        ),
        (
            fallback.0 <= 2 * expansion_calls && fallback.1 <= expansion_calls,
            "the expansions move only for host-fallback level calls",
        ),
        (
            output.downloads <= output_kinds * levels && output.uploads <= output_kinds * levels,
            "the target output's regions only for host-fallback leaf-output kinds",
        ),
        (
            !placed(OperatorKind::P2p) || counters.host_calls[OperatorKind::P2p as usize] == 0,
            "no host call of P2P on the device",
        ),
        (
            OperatorKind::ALL.iter().all(|&kind| {
                // A kind on the device runs a level on the host only above its kernels' degree
                // (the leaf kernels', the RCR kernels': `rcr_max_degree`) or, for M2L,
                // under a family the device does not take: at most once per level and pass.
                let passes = if kind == OperatorKind::M2m { 2 } else { 1 };
                counters.host_calls[kind as usize] <= passes * nlevels
            }),
            "at most one host call per level and kind (M2M per pass)",
        ),
        (
            OperatorKind::ALL.iter().all(|&kind| {
                fmm.placement(kind)
                    == if placed(kind) {
                        Placement::Device
                    } else {
                        Placement::Host
                    }
            }),
            "each kind where placed",
        ),
    ];
    if comm.size() == 1
        && count(&DEVICE_KINDS) == DEVICE_KINDS.len() as u64
        && host_calls == 0
        && counters.diagonal_host_pairs == 0
    {
        checks.push((
            evaluation.uploads <= 1 && evaluation.downloads == 1 && evaluation.syncs == 1,
            "one rank, every kind on the device: one upload, one download, one sync",
        ));
        MINIMUM_CHECKED.with(|checked| checked.set(checked.get() + 1));
    }
    if comm.rank() == 0 {
        println!(
            "{what}: rank 0 evaluation: {} launches, {} uploads, {} downloads, host calls {:?}",
            evaluation.launches, evaluation.uploads, evaluation.downloads, counters.host_calls
        );
    }
    let failed: Vec<&str> = checks
        .iter()
        .filter(|(ok, _)| !ok)
        .map(|(_, why)| *why)
        .collect();
    if !failed.is_empty() {
        eprintln!(
            "rank {}: {what}: {failed:?}; {evaluation:?}; {traffic:?}; {x:?}",
            comm.rank()
        );
    }
    assert!(everywhere(failed.is_empty(), comm), "{what}: the transfers");
}

#[cfg(feature = "gpu")]
thread_local! {
    /// The evaluations whose transfers `check_transfers` held to Laplace's minimum (one rank, every
    /// kind on the device, no host call): at least one per backend on one rank.
    static MINIMUM_CHECKED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// The exchanges of the expansions on the device (Helmholtz CH7.8), on several ranks: the defaults
/// (`library_defaults`) on the cube at kD = 20 + 2i (rank 0 empty) and the clusters at kD = 100 under the
/// assigned `Global` locals with
/// the multipole buffers shared (the library's), and under `GlobalAssignment::Shared` with
/// `MultipoleBuffers::PerLevel`, every kind on the device: the transfers ([`check_transfers`]), each case's
/// exchanges moving multipoles on some rank, locals under `Assigned` only and on some rank in one of the
/// cases, the one-rank device FMM bit for bit, and `device_kind_sync` (a measurement setting) the same
/// bits.
#[cfg(feature = "gpu")]
fn check_exchanges(backend: Backend, comm: &SimpleCommunicator) {
    if comm.size() == 1 {
        if comm.rank() == 0 {
            println!("{backend}: the exchanges on the device: several ranks only");
        }
        return;
    }
    let mut assigned_locals = 0.0;
    for scenario in [&scenarios()[0], &scenarios()[5]] {
        let inputs = Inputs::new(scenario, 1, comm);
        let kind = scenario.charges;
        for (global, buffers) in [
            (GlobalAssignment::Assigned, MultipoleBuffers::Shared),
            (GlobalAssignment::Shared, MultipoleBuffers::PerLevel),
        ] {
            let what = format!(
                "{backend}: exchanges, {global:?} locals, {buffers:?} buffers: {}",
                scenario.name
            );
            let builder = library_defaults(scenario)
                .tune(|t| t.global_assignment(global).multipole_buffers(buffers))
                .backend(backend);
            let (fmm, device) = run(&builder, &inputs, kind, comm);
            check_transfers(&fmm, &what, &DEVICE_KINDS, comm);
            let x = fmm.report().exchange_values();
            let multipoles = global_sum(
                (x.sent_reduction + x.sent_multipoles + x.received_top + x.received_multipoles)
                    as f64,
                comm,
            );
            let locals = global_sum((x.sent_locals + x.received_locals) as f64, comm);
            assert!(multipoles > 0.0, "{what}: no multipole exchanged");
            assert!(
                global == GlobalAssignment::Assigned || locals == 0.0,
                "{what}: locals exchanged without the assigned Global locals"
            );
            if global == GlobalAssignment::Assigned {
                assigned_locals += locals;
            }
            if comm.rank() == 0 {
                println!(
                    "{what}: {multipoles} multipole and {locals} local values exchanged (all ranks)"
                );
            }
            drop(fmm);
            let (_, synced) = run(
                &builder.clone().tune(|t| t.device_kind_sync(true)),
                &inputs,
                kind,
                comm,
            );
            assert_same(&format!("{what}: device_kind_sync"), &synced, &device, comm);
            check_one_rank(&what, &builder, &inputs, kind, &device, comm);
        }
    }
    assert!(
        assigned_locals > 0.0,
        "{backend}: no assigned Global local exchanged in any case"
    );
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
    check_transfers(&fmm, &what, &[], comm);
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
/// within [`DEVICE_DIFFERENCE`] relative L2 over every target with P2P alone on the device
/// (`leaves` false), else within [`ERROR_FRACTION`] of the host's error against the direct sum
/// (the worst vector's, φ and ∇φ apart); and each pair of errors against the direct sum (φ, ∇φ;
/// per vector) within [`ERROR_RATIO`] of the host's; agreed (the measures are global sums).
/// Prints the worst of each on rank 0.
fn check_close(
    what: &str,
    (device, host): (&Output<f64>, &Output<f64>),
    errors: &[ErrorPair],
    leaves: bool,
    comm: &SimpleCommunicator,
) {
    let (phi, grad) = difference(device, host, comm);
    let worst_host = |part: fn(&ErrorPair) -> f64| errors.iter().map(part).fold(0.0, f64::max);
    let (bound_phi, bound_grad) = if leaves {
        (
            ERROR_FRACTION * worst_host(|e| e.1.0),
            ERROR_FRACTION * worst_host(|e| e.1.1),
        )
    } else {
        (DEVICE_DIFFERENCE, DEVICE_DIFFERENCE)
    };
    assert!(
        phi <= bound_phi && grad <= bound_grad,
        "{what}: the device FMM differs from the host's by {phi:.2e} (φ), {grad:.2e} (∇φ), \
         bounds {bound_phi:.2e}, {bound_grad:.2e}"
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
        let (e_phi, e_grad) = (worst_host(|e| e.1.0), worst_host(|e| e.1.1));
        // The difference as a fraction of the host's error (CH7.3d's reading).
        let fraction = |d: f64, e: f64| if e == 0.0 { 0.0 } else { d / e };
        println!(
            "{what}: device − host {phi:.2e} (φ), {grad:.2e} (∇φ); host errors {e_phi:.2e}, \
             {e_grad:.2e}; fractions {:.2e}, {:.2e}; error ratios within {worst:.2e}",
            fraction(phi, e_phi),
            fraction(grad, e_grad)
        );
    }
}

/// On `backend`, the kinds of [`DEVICE_KINDS`] not in `fallback` on the device (P2P alone with
/// `fallback` [`EXPANSION_KINDS`], Helmholtz CH7.2c; the default placement with `fallback` empty,
/// CH7.3d): the device FMM of `builder` with `m` vectors against the host FMM ([`check_close`]),
/// two evaluations bit for bit, the placement and transfers, `reference_output`, and on P ranks
/// the one-rank device FMM.
fn check_device(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    m: usize,
    fallback: &[OperatorKind],
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let device_kinds = on_device(fallback);
    let what = format!(
        "{backend}, {device_kinds:?} on the device: {} with {m} vectors",
        scenario.name
    );
    let inputs = Inputs::new(scenario, m, comm);
    let kind = scenario.charges;
    let builder = builder.clone().vectors(m).host_fallback(fallback.to_vec());
    let (_, host) = run(&host_reference(&builder, backend), &inputs, kind, comm);
    let (fmm, device) = run_twice(&builder, backend, &inputs, kind, comm);
    #[cfg(feature = "gpu")]
    check_transfers(&fmm, &what, &device_kinds, comm);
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
    let leaves = device_kinds.len() > 1;
    check_close(&what, (&device, &host), &errors, leaves, comm);
    check_one_rank(
        &what,
        &builder.backend(backend),
        &inputs,
        kind,
        &device,
        comm,
    );
}

/// The device FMM in f32 may exceed the host f32 FMM's error against the direct sum by at most this
/// factor (Helmholtz CH7.7's reading: the device rounds on its own path; f64's 0.1 % does not carry
/// over to f32's u), and stays within the scenario's bound.
const F32_ERROR_FACTOR: f64 = 2.0;

/// The device FMM in f32 on `backend` (Helmholtz CH7.7), every kind on the device: against the
/// host f32 FMM of the same settings (its class-chosen constants `backend`'s), both against the
/// f64 direct sum (φ and ∇φ, relative L2 over every target) within the scenario's bound and the
/// device's within [`F32_ERROR_FACTOR`] of the host's; two evaluations bit for bit; on P ranks the
/// one-rank device f32 FMM bit for bit. Returns the level calls the host operator ran.
fn check_device_f32(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    backend: Backend,
    comm: &SimpleCommunicator,
) -> u64 {
    let what = format!("{backend}, f32: {}", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let (_, host) = run_in::<f32>(&host_reference(builder, backend), &inputs, kind, comm);
    let device_builder = builder.clone().backend(backend);
    let (fmm, device) = run_in::<f32>(&device_builder, &inputs, kind, comm);
    let placed = OperatorKind::ALL
        .iter()
        .all(|&k| fmm.placement(k) == Placement::Device);
    assert!(placed, "{what}: not every kind on the device");
    #[cfg(feature = "gpu")]
    let host_calls: u64 = fmm
        .device_counters()
        .map_or(0, |c| c.host_calls.iter().sum());
    #[cfg(not(feature = "gpu"))]
    let host_calls = 0u64;
    drop(fmm);
    let (_, again) = run_in::<f32>(&device_builder, &inputs, kind, comm);
    assert_same(&format!("{what}: a second build"), &again, &device, comm);
    let (d_phi, d_grad) = errors(scenario, &inputs, &device, 0, comm);
    let (h_phi, h_grad) = errors(scenario, &inputs, &host, 0, comm);
    let (diff_phi, diff_grad) = difference(&device, &host, comm);
    if comm.rank() == 0 {
        println!(
            "{what}: errors φ {d_phi:.2e}, ∇φ {d_grad:.2e} (host f32 {h_phi:.2e}, {h_grad:.2e}); \
             device − host {diff_phi:.2e}, {diff_grad:.2e}; host level calls {host_calls}"
        );
    }
    let within = |d: f64, h: f64| {
        d < scenario.bound && d <= F32_ERROR_FACTOR * h.max(f64::from(f32::EPSILON))
    };
    assert!(
        within(d_phi, h_phi) && within(d_grad, h_grad),
        "{what}: device errors {d_phi:.2e}, {d_grad:.2e} against the host's {h_phi:.2e}, \
         {h_grad:.2e} (bound {:.1e})",
        scenario.bound
    );
    check_one_rank_in::<f32>(&what, &device_builder, &inputs, kind, &device, comm);
    host_calls
}

/// The f32 cases (Helmholtz CH7.7): real k (the clusters at kD = 20, p = 8, real charges, separate
/// targets; the cube at kD = 1), complex k (the cube at kD = 20 + 2i, rank 0 empty), Yukawa (κD = 1;
/// κD = 30 at f32's floor, complex charges), each under `default_builder`, and the library's
/// defaults at f32's floor on the clusters at kD = 100 (the diagonal form) and kD = 100 + 2i.
fn f32_cases() -> Vec<(Scenario, HelmholtzFmmBuilder)> {
    let floor = |scenario: Scenario, name| Scenario {
        name,
        degrees: Degrees::Tolerance(F32_MIN_TOLERANCE),
        bound: ERROR_FACTOR * F32_MIN_TOLERANCE,
        ..scenario
    };
    let mut cases: Vec<(Scenario, HelmholtzFmmBuilder)> = [
        scenarios()[2].clone(),
        scenarios()[1].clone(),
        scenarios()[0].clone(),
        yukawa_scenarios()[0].clone(),
        floor(
            yukawa_scenarios()[1].clone(),
            "Yukawa, clusters, κD = 30, ε = 1e-4, complex charges, separate targets",
        ),
    ]
    .into_iter()
    .map(|scenario| {
        let builder = default_builder(&scenario);
        (scenario, builder)
    })
    .collect();
    for scenario in [
        floor(
            scenarios()[5].clone(),
            "clusters, kD = 100, ε = 1e-4, complex charges",
        ),
        floor(
            diagonal_scenarios()[2].clone(),
            "clusters, kD = 100 + 2i, ε = 1e-4, complex charges",
        ),
    ] {
        let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
        let builder = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
            .charges(scenario.charges)
            .gradients(scenario.gradients);
        cases.push((scenario, builder));
    }
    cases
}

/// With the form taken on low-frequency levels (CH7.4b's one such case), the device FMM's
/// relative L2 difference from the host's, φ and ∇φ over every target, at most this fraction of the
/// host's error against the direct sum (the record's deviation: there the form's error is its
/// rounding, and two roundings differ by about as much; measured 0.065).
const LOW_FREQUENCY_FRACTION: f64 = 0.25;

/// The diagonal form on the device (Helmholtz CH7.4b), every kind on the device: the device FMM
/// of `builder` (the form on some level) with `m` vectors against the host FMM of the same settings
/// and against the same FMM without the form (`HelmholtzDiagonal::Off`). Per vector, φ and ∇φ over
/// every target against the direct sum, the device's error within [`DIAGONAL_RATIO`] of the FMM's
/// without the form (the crate's acceptance of the form, "as CH4.2") and of the host's with it; and
/// with `strict` CH7.1b's reading ([`check_close`]), else (the low-frequency case, the record's
/// deviation) device − host within [`LOW_FREQUENCY_FRACTION`] of the host's error. Two evaluations,
/// the transfers, `reference_output` and on P ranks the one-rank device FMM bit for bit, as
/// [`check_device`]. Prints the device − host difference beside the host's error and the form's own
/// effect on the host (host − host without the form).
fn check_diagonal_device(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    m: usize,
    strict: bool,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let what = format!(
        "{backend}, the diagonal form on the device: {} with {m} vectors",
        scenario.name
    );
    let inputs = Inputs::new(scenario, m, comm);
    let kind = scenario.charges;
    let builder = builder.clone().vectors(m);
    let (_, host) = run(&host_reference(&builder, backend), &inputs, kind, comm);
    let without = builder.clone().diagonal(HelmholtzDiagonal::Off);
    let (_, plain) = run(&host_reference(&without, backend), &inputs, kind, comm);
    let (fmm, device) = run_twice(&builder, backend, &inputs, kind, comm);
    #[cfg(feature = "gpu")]
    check_transfers(&fmm, &what, &on_device(&[]), comm);
    assert_same(
        &format!("{what}: reference_output"),
        &fmm.reference_output(),
        &device,
        comm,
    );
    drop(fmm);
    let mut worst = (0.0f64, 0.0f64);
    let mut pairs = Vec::with_capacity(m);
    for v in 0..m {
        let d = errors(scenario, &inputs, &device, v, comm);
        let h = errors(scenario, &inputs, &host, v, comm);
        pairs.push((d, h));
        let r = errors(scenario, &inputs, &plain, v, comm);
        let within = |e: (f64, f64), of: (f64, f64)| {
            e.0 <= DIAGONAL_RATIO * of.0 && e.1 <= DIAGONAL_RATIO * of.1
        };
        assert!(
            within(d, r) && within(d, h),
            "{what}, vector {v}: errors against the direct sum {d:?} (device), {h:?} (host), \
             {r:?} (without the form)"
        );
        let ratio = |a: f64, b: f64| if b == 0.0 { 0.0 } else { a / b };
        worst = (
            worst.0.max(ratio(d.0, r.0)).max(ratio(d.1, r.1)),
            worst.1.max(ratio(d.0, h.0)).max(ratio(d.1, h.1)),
        );
    }
    let (phi, grad) = difference(&device, &host, comm);
    let (form_phi, form_grad) = difference(&host, &plain, comm);
    if strict {
        // CH7.1b's reading (CH7.3d's): device − host within a hundredth of the host's error, the
        // errors within 0.1 % of each other.
        check_close(&what, (&device, &host), &pairs, true, comm);
    } else {
        // The low-frequency case, where the form's error is its rounding: device − host within a
        // quarter of the host's smallest error over the vectors (measured 0.065).
        let least =
            |part: fn(&ErrorPair) -> f64| pairs.iter().map(part).fold(f64::INFINITY, f64::min);
        let (h_phi, h_grad) = (least(|e| e.1.0), least(|e| e.1.1));
        assert!(
            phi <= LOW_FREQUENCY_FRACTION * h_phi && grad <= LOW_FREQUENCY_FRACTION * h_grad,
            "{what}: device − host {phi:.2e} (φ), {grad:.2e} (∇φ) beyond {LOW_FREQUENCY_FRACTION} of \
             the host's errors {h_phi:.2e}, {h_grad:.2e}"
        );
    }
    if comm.rank() == 0 {
        let e = errors(scenario, &inputs, &host, 0, comm);
        println!(
            "{what}: device − host {phi:.2e} (φ), {grad:.2e} (∇φ); the form's own effect on the host \
             {form_phi:.2e}, {form_grad:.2e}; host error (vector 0) {:.2e}, {:.2e}; device error over \
             the FMM's without the form ≤ {:.4}, over the host's ≤ {:.4}",
            e.0, e.1, worst.0, worst.1
        );
    } else {
        let _ = errors(scenario, &inputs, &host, 0, comm);
    }
    check_one_rank(
        &what,
        &builder.backend(backend),
        &inputs,
        kind,
        &device,
        comm,
    );
}

/// On `backend`, with `sources` (dipoles alone, or charges and dipoles; real or complex moments as
/// the scenario's charges) and the kinds of [`DEVICE_KINDS`] not in `fallback` on the device: the
/// device FMM against the host FMM ([`check_close`] with `dipole_errors`), and on P ranks the
/// one-rank device FMM.
fn check_device_dipoles(
    scenario: &Scenario,
    sources: SourceType,
    fallback: &[OperatorKind],
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let device_kinds = on_device(fallback);
    let what = format!(
        "{backend}, {device_kinds:?} on the device: {}, {sources}",
        scenario.name
    );
    let inputs = DipoleInputs::new(scenario, comm);
    let how = (scenario.charges, sources);
    let builder = default_builder(scenario).host_fallback(fallback.to_vec());
    let (_, host) = run_sources(&host_reference(&builder, backend), &inputs, how, comm);
    let device_builder = builder.backend(backend);
    let (fmm, device) = run_sources(&device_builder, &inputs, how, comm);
    #[cfg(feature = "gpu")]
    check_transfers(&fmm, &what, &device_kinds, comm);
    drop(fmm);
    let errors = [(
        dipole_errors(scenario, &inputs, sources, &device, comm),
        dipole_errors(scenario, &inputs, sources, &host, comm),
    )];
    let leaves = device_kinds.len() > 1;
    check_close(&what, (&device, &host), &errors, leaves, comm);
    check_one_rank_sources(&what, &device_builder, &inputs, how, &device, comm);
}

/// The diagonal form's cases on the device (Helmholtz CH7.4b; release): the defaults on the
/// clusters at kD = 100 (W1's distribution, the test's size), kD = 200 and kD = 100 + 2i.
fn diagonal_scenarios() -> Vec<Scenario> {
    let base = scenarios()[5].clone();
    vec![
        base.clone(),
        Scenario {
            name: "clusters, kD = 200, ε = 1e-6, complex charges",
            k: (200.0, 0.0),
            n: (6000, None),
            ..base.clone()
        },
        Scenario {
            name: "clusters, kD = 100 + 2i, ε = 1e-6, complex charges",
            k: (100.0, 2.0),
            ..base
        },
    ]
}

/// The library's defaults at the scenario's wavenumber, ε = 10⁻⁶, its charges and gradients.
fn library_defaults(scenario: &Scenario) -> HelmholtzFmmBuilder {
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    HelmholtzFmmBuilder::new(k, Degrees::Tolerance(1e-6))
        .charges(scenario.charges)
        .gradients(scenario.gradients)
}

/// On `backend`, each kind that moves the expansions alone on the device beside P2P (the others
/// by `host_fallback`), so that a failure names its kind ([`check_device`]): the leaf operators
/// (Helmholtz CH7.3d) and the translations (CH7.1b).
fn check_each_kind(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    for kind in EXPANSION_KINDS {
        let fallback: Vec<_> = EXPANSION_KINDS.into_iter().filter(|&k| k != kind).collect();
        check_device(scenario, builder, 1, &fallback, backend, comm);
    }
}

/// On `backend`, that the diagonal form of `builder` runs on the device (Helmholtz CH7.4b): some
/// level has the form (the levels are agreed over the ranks), the default placement's evaluation
/// launches inside diagonal level calls on some rank (agreed), and with M2L on the host none.
/// Prints the levels and their classes (rank 0); returns the other pairs the diagonal calls ran on
/// the host (their degree above the RCR kernels'), summed over the ranks.
fn check_diagonal_launch(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    backend: Backend,
    comm: &SimpleCommunicator,
) -> u64 {
    let inputs = Inputs::new(scenario, 1, comm);
    let device = builder.clone().backend(backend);
    let (fmm, _) = run(&device, &inputs, scenario.charges, comm);
    let operator = fmm.report().operator();
    let levels: Vec<(usize, usize)> = (0..operator.nlevels())
        .filter_map(|l| {
            operator
                .diagonal_classes(l)
                .filter(|c| !c.is_empty())
                .map(|c| (l, c.len()))
        })
        .collect();
    assert!(
        !levels.is_empty(),
        "{backend}: {}: no level takes the diagonal form",
        scenario.name
    );
    #[cfg(feature = "gpu")]
    {
        let launches = |fmm: &HelmholtzFmm<'_, f64>| {
            fmm.device_counters()
                .expect("a device FMM")
                .diagonal_launches
        };
        let with = launches(&fmm);
        let host_pairs = fmm
            .device_counters()
            .expect("a device FMM")
            .diagonal_host_pairs;
        let host_pairs = global_sum(host_pairs as f64, comm) as u64;
        // The host operator holds no store of source signatures for the levels the device takes
        // (Helmholtz CH7.8, the roadmap's CH7.4b Also): with M2L on the device every diagonal level
        // of these cases is the device's.
        let signatures = fmm.report().operator().diagonal_buffer_peak_bytes();
        assert!(
            everywhere(signatures == 0, comm),
            "{backend}: {}: a store of source signatures beside the device's diagonal levels",
            scenario.name
        );
        drop(fmm);
        assert!(
            !everywhere(with == 0, comm),
            "{backend}: {}: the diagonal form launches nothing on the device",
            scenario.name
        );
        let (without, _) = run(
            &device.clone().host_fallback([OperatorKind::M2l]),
            &inputs,
            scenario.charges,
            comm,
        );
        assert!(
            everywhere(launches(&without) == 0, comm),
            "{backend}: {}: diagonal launches with M2L on the host",
            scenario.name
        );
        if comm.rank() == 0 {
            println!(
                "{backend}: {}: the diagonal form on levels (level, classes) {levels:?}, rank 0 {with} \
                 diagonal launches, {host_pairs} other pairs on the host (all ranks)",
                scenario.name
            );
        }
        host_pairs
    }
    #[cfg(not(feature = "gpu"))]
    0
}

/// On `backend`, that each translation of `builder` runs on the device somewhere (Helmholtz
/// CH7.1b): the default placement's evaluation launches more kernels than the same FMM with that
/// kind on the host, on some rank (agreed), for M2M, L2L and M2L (under `HelmholtzM2l::Rotation`,
/// the device's M2L on every level whose degree its kernels take). M2M and L2L run only between
/// the levels from the first far level and the pruned ones down (Helmholtz CH8.3): where no level
/// pair is translated (a tree of three levels), neither launches anything, on every rank. Prints
/// the levels whose M2L is Rotation's with V pairs and the launches (rank 0).
fn check_translations_launch(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let inputs = Inputs::new(scenario, 1, comm);
    let device = builder.clone().backend(backend);
    let (fmm, _) = run(&device, &inputs, scenario.charges, comm);
    let operator = fmm.report().operator();
    let lists = fmm.plan().levels();
    let rotation: Vec<usize> = (2..operator.nlevels())
        .filter(|&l| operator.m2l_on(l) == HelmholtzM2l::Rotation && !lists[l].v().is_empty())
        .collect();
    #[cfg(feature = "gpu")]
    {
        // Some level pair l ↔ l + 1 translated: l from the first far level and the pruned ones.
        let translated =
            operator.first_far_level().max(operator.pruned_levels()) + 1 < operator.nlevels();
        let launches = |fmm: &HelmholtzFmm<'_, f64>| {
            fmm.device_counters()
                .expect("a device FMM")
                .evaluation
                .launches
        };
        let all = launches(&fmm);
        drop(fmm);
        for kind in [OperatorKind::M2m, OperatorKind::L2l, OperatorKind::M2l] {
            let (without, _) = run(
                &device.clone().host_fallback([kind]),
                &inputs,
                scenario.charges,
                comm,
            );
            let fewer = launches(&without);
            if kind != OperatorKind::M2l && !translated {
                assert!(
                    everywhere(all == fewer, comm),
                    "{backend}: {}: {kind:?} launches on the device with no level pair translated \
                     ({all} launches with it, {fewer} without)",
                    scenario.name
                );
                continue;
            }
            assert!(
                !everywhere(all == fewer, comm),
                "{backend}: {}: {kind:?} launches nothing on the device ({all} launches with it, \
                 {fewer} without, on every rank)",
                scenario.name
            );
            if comm.rank() == 0 {
                println!(
                    "{backend}: {}: {kind:?} on the device, rank 0 {all} launches, {fewer} with it \
                     on the host",
                    scenario.name
                );
            }
        }
    }
    if comm.rank() == 0 {
        println!(
            "{}: Rotation's M2L with V pairs on levels {rotation:?} (rank 0)",
            scenario.name
        );
    }
}

/// The largest degree of a matrix level the device's grouped GEMM takes (order (p + 1)² ≤ 441): a
/// level above runs its M2L on the host (Helmholtz CH7.1c).
const MATRIX_MAX_DEGREE: usize = 20;

/// The levels of `fmm` whose M2L is Batched's or Dense's with V pairs on some rank and whose degree
/// the device's GEMM takes ([`MATRIX_MAX_DEGREE`]), with their degrees (the same on every rank: the
/// levels' M2L is agreed).
fn matrix_levels(fmm: &HelmholtzFmm<'_, f64>, comm: &SimpleCommunicator) -> Vec<(usize, usize)> {
    let operator = fmm.report().operator();
    let lists = fmm.plan().levels();
    (2..operator.nlevels())
        .filter(|&l| {
            matches!(
                operator.m2l_on(l),
                HelmholtzM2l::Batched | HelmholtzM2l::Dense
            ) && !everywhere(lists[l].v().is_empty(), comm)
        })
        .map(|l| (l, operator.degree(l)))
        .filter(|&(_, p)| p <= MATRIX_MAX_DEGREE)
        .collect()
}

/// On `backend`, that the matrix levels of `builder` (Batched's or Dense's M2L) run on the device's
/// grouped GEMM (Helmholtz CH7.1c): some level has them, the default placement's evaluation launches
/// inside matrix level calls on some rank (agreed), and with M2L on the host none. Prints the
/// levels, their degrees and the launches (rank 0).
fn check_matrix_launch(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let inputs = Inputs::new(scenario, 1, comm);
    let device = builder.clone().backend(backend);
    let (fmm, _) = run(&device, &inputs, scenario.charges, comm);
    let levels = matrix_levels(&fmm, comm);
    assert!(
        !levels.is_empty(),
        "{backend}: {}: no level runs Batched's or Dense's M2L",
        scenario.name
    );
    #[cfg(feature = "gpu")]
    {
        let launches = |fmm: &HelmholtzFmm<'_, f64>| {
            fmm.device_counters().expect("a device FMM").matrix_launches
        };
        let with = launches(&fmm);
        drop(fmm);
        assert!(
            !everywhere(with == 0, comm),
            "{backend}: {}: the matrix levels launch nothing on the device",
            scenario.name
        );
        let (without, _) = run(
            &device.clone().host_fallback([OperatorKind::M2l]),
            &inputs,
            scenario.charges,
            comm,
        );
        assert!(
            everywhere(launches(&without) == 0, comm),
            "{backend}: {}: matrix launches with M2L on the host",
            scenario.name
        );
        if comm.rank() == 0 {
            println!(
                "{backend}: {}: the matrix levels (level, degree) {levels:?}, rank 0 {with} matrix \
                 launches",
                scenario.name
            );
        }
    }
}

/// The relative L2 difference of the locals on the matrix levels, M2L alone on the device, from the
/// host FMM's of the same settings (Helmholtz CH7.1c's reading, stated before the runs).
const MATRIX_LOCALS_DIFFERENCE: f64 = 1e-12;

/// On `backend`, M2L alone on the device (every other kind on the host, so that the multipoles are
/// the host's bits): on every matrix level of `builder` with `m` vectors, the window's locals (every
/// vector and plane, summed over the ranks) within [`MATRIX_LOCALS_DIFFERENCE`] relative L2 of the
/// host FMM's (Helmholtz CH7.1c, "device locals within the host's error on those levels"). Prints
/// the worst level (rank 0).
fn check_matrix_locals(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    m: usize,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let what = format!("{backend}: {} with {m} vectors", scenario.name);
    let inputs = Inputs::new(scenario, m, comm);
    let fallback: Vec<_> = EVERY_KIND
        .into_iter()
        .filter(|&kind| kind != OperatorKind::M2l)
        .collect();
    let builder = builder.clone().vectors(m).host_fallback(fallback);
    let (mut host, _) = run(
        &host_reference(&builder, backend),
        &inputs,
        scenario.charges,
        comm,
    );
    let (mut device, _) = run(
        &builder.clone().backend(backend),
        &inputs,
        scenario.charges,
        comm,
    );
    let levels = matrix_levels(&device, comm);
    assert!(!levels.is_empty(), "{what}: no matrix level");
    let mut worst = (0.0f64, 0);
    for &(level, _) in &levels {
        let (d, h) = (device.expansions(level).1, host.expansions(level).1);
        let (d, h) = (d.as_slice(), h.as_slice());
        // Agreed before the sums, so that a failure stops every rank.
        assert!(
            everywhere(d.len() == h.len(), comm),
            "{what}: level {level}'s locals differ in length on some rank"
        );
        let squares = |x: &[f64]| x.iter().map(|v| v * v).sum::<f64>();
        let diff: Vec<f64> = d.iter().zip(h).map(|(a, b)| a - b).collect();
        let (diff, norm) = (
            global_sum(squares(&diff), comm).sqrt(),
            global_sum(squares(h), comm).sqrt(),
        );
        let relative = if norm == 0.0 { diff } else { diff / norm };
        assert!(
            relative <= MATRIX_LOCALS_DIFFERENCE,
            "{what}: level {level}'s locals differ from the host's by {relative:.2e} relative L2"
        );
        if relative >= worst.0 {
            worst = (relative, level);
        }
    }
    if comm.rank() == 0 {
        println!(
            "{what}: M2L alone on the device: the locals on the matrix levels {levels:?} within \
             {:.2e} of the host's (level {})",
            worst.0, worst.1
        );
    }
}

/// The degree every device of the tests takes in the exponential M2L's kernels: the smallest of
/// `helmholtz_plane_wave_max_degree` over them (a 32 kB cube; the H100 takes 47). A level above it
/// would run on the host and leave the device's checks without their level.
const PLANE_WAVE_DEVICE_DEGREE: usize = 35;

/// The levels of `fmm` whose M2L is the exponential M2L with V pairs on some rank, with their
/// degrees (the same on every rank: the levels' M2L is agreed). Every such level's degree is within
/// the device kernels' (at most 32, the raised degree; a 32 kB cube, the CPU runtime's until Helmholtz CHA.19,
/// takes 35).
fn plane_wave_levels(
    fmm: &HelmholtzFmm<'_, f64>,
    comm: &SimpleCommunicator,
) -> Vec<(usize, usize)> {
    let operator = fmm.report().operator();
    let lists = fmm.plan().levels();
    (2..operator.nlevels())
        .filter(|&l| {
            operator.m2l_on(l) == HelmholtzM2l::PlaneWave
                && !everywhere(lists[l].v().is_empty(), comm)
        })
        .map(|l| (l, operator.degree(l)))
        .collect()
}

/// The exponential M2L's builder on `scenario` (the host's `check_plane_wave`'s: `PlaneWave`
/// named on the plan without the empty-box rule).
fn plane_wave_builder(scenario: &Scenario) -> HelmholtzFmmBuilder {
    builder(scenario)
        .tune(|t| t.empty_boxes(false))
        .m2l(HelmholtzM2l::PlaneWave)
}

/// On `backend`, that the exponential M2L of `builder` runs on the device (Helmholtz CH7.5d2): some
/// level has waves, the default placement's evaluation launches inside the waves' level calls on
/// some rank (agreed), and with M2L on the host none. Prints the levels, their degrees and the
/// launches (rank 0).
fn check_plane_wave_launch(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let inputs = Inputs::new(scenario, 1, comm);
    let device = builder.clone().backend(backend);
    let (fmm, _) = run(&device, &inputs, scenario.charges, comm);
    let levels = plane_wave_levels(&fmm, comm);
    assert!(
        !levels.is_empty(),
        "{backend}: {}: no level has waves",
        scenario.name
    );
    assert!(
        levels.iter().all(|&(_, p)| p <= PLANE_WAVE_DEVICE_DEGREE),
        "{backend}: {}: a level with waves above the device kernels' degree: {levels:?}",
        scenario.name
    );
    #[cfg(feature = "gpu")]
    {
        let launches = |fmm: &HelmholtzFmm<'_, f64>| {
            fmm.device_counters()
                .expect("a device FMM")
                .plane_wave_launches
        };
        let with = launches(&fmm);
        drop(fmm);
        assert!(
            !everywhere(with == 0, comm),
            "{backend}: {}: the waves launch nothing on the device",
            scenario.name
        );
        let (without, _) = run(
            &device.clone().host_fallback([OperatorKind::M2l]),
            &inputs,
            scenario.charges,
            comm,
        );
        assert!(
            everywhere(launches(&without) == 0, comm),
            "{backend}: {}: exponential M2L launches with M2L on the host",
            scenario.name
        );
        if comm.rank() == 0 {
            println!(
                "{backend}: {}: the waves on levels (level, degree) {levels:?}, rank 0 {with} \
                 exponential M2L launches",
                scenario.name
            );
        }
    }
}

/// The relative L2 difference of the locals on the levels with waves, M2L alone on the device, from
/// the host FMM's of the same settings (Helmholtz CH7.5d2's reading, stated before the runs;
/// CH7.5d1 measured 1.5·10⁻¹⁴ per column).
const PLANE_WAVE_LOCALS_DIFFERENCE: f64 = 1e-12;

/// On `backend`, M2L alone on the device (every other kind on the host, so that the multipoles are
/// the host's bits): on every level with waves of `builder` with `m` vectors, the window's locals
/// (every vector and plane, summed over the ranks) within [`PLANE_WAVE_LOCALS_DIFFERENCE`] relative
/// L2 of the host FMM's. Prints the worst level (rank 0).
fn check_plane_wave_locals(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    m: usize,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    let what = format!("{backend}: {} with {m} vectors", scenario.name);
    let inputs = Inputs::new(scenario, m, comm);
    let fallback: Vec<_> = EVERY_KIND
        .into_iter()
        .filter(|&kind| kind != OperatorKind::M2l)
        .collect();
    let builder = builder.clone().vectors(m).host_fallback(fallback);
    let (mut host, _) = run(
        &host_reference(&builder, backend),
        &inputs,
        scenario.charges,
        comm,
    );
    let (mut device, _) = run(
        &builder.clone().backend(backend),
        &inputs,
        scenario.charges,
        comm,
    );
    let levels = plane_wave_levels(&device, comm);
    assert!(!levels.is_empty(), "{what}: no level with waves");
    let mut worst = (0.0f64, 0);
    for &(level, _) in &levels {
        let (d, h) = (device.expansions(level).1, host.expansions(level).1);
        let (d, h) = (d.as_slice(), h.as_slice());
        assert!(
            everywhere(d.len() == h.len(), comm),
            "{what}: level {level}'s locals differ in length on some rank"
        );
        let squares = |x: &[f64]| x.iter().map(|v| v * v).sum::<f64>();
        let diff: Vec<f64> = d.iter().zip(h).map(|(a, b)| a - b).collect();
        let (diff, norm) = (
            global_sum(squares(&diff), comm).sqrt(),
            global_sum(squares(h), comm).sqrt(),
        );
        let relative = if norm == 0.0 { diff } else { diff / norm };
        assert!(
            relative <= PLANE_WAVE_LOCALS_DIFFERENCE,
            "{what}: level {level}'s locals differ from the host's by {relative:.2e} relative L2"
        );
        if relative >= worst.0 {
            worst = (relative, level);
        }
    }
    if comm.rank() == 0 {
        println!(
            "{what}: M2L alone on the device: the locals on the levels with waves {levels:?} within \
             {:.2e} of the host's (level {})",
            worst.0, worst.1
        );
    }
}

/// The exponential M2L on the device (Helmholtz CH7.5d2), every kind on the device: CH7.1b's
/// reading against the host FMM of the same settings with two evaluations, the transfers,
/// `reference_output` and the one-rank device FMM on P ranks ([`check_device`]); per vector, φ and
/// ∇φ over every target against the direct sum, the device's errors within [`PLANE_WAVE_RATIO`] of
/// the device FMM's under Rotation ("as CH6.1 on the device"); and the device's output at the waves
/// budget's floor (one parent per chunk) bit for bit the default budget's.
fn check_plane_wave_device(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    m: usize,
    backend: Backend,
    comm: &SimpleCommunicator,
) {
    check_device(scenario, builder, m, &[], backend, comm);
    let what = format!(
        "{backend}, the exponential M2L on the device: {} with {m} vectors",
        scenario.name
    );
    let inputs = Inputs::new(scenario, m, comm);
    let kind = scenario.charges;
    let waves = builder.clone().vectors(m).backend(backend);
    let (_, device) = run(&waves, &inputs, kind, comm);
    let (_, rotation) = run(
        &waves.clone().m2l(HelmholtzM2l::Rotation),
        &inputs,
        kind,
        comm,
    );
    let mut worst = 0.0f64;
    for v in 0..m {
        let d = errors(scenario, &inputs, &device, v, comm);
        let r = errors(scenario, &inputs, &rotation, v, comm);
        assert!(
            d.0 <= PLANE_WAVE_RATIO * r.0 && d.1 <= PLANE_WAVE_RATIO * r.1,
            "{what}, vector {v}: errors against the direct sum {d:?} (waves), {r:?} (Rotation)"
        );
        let ratio = |a: f64, b: f64| if b == 0.0 { 0.0 } else { a / b };
        worst = worst.max(ratio(d.0, r.0)).max(ratio(d.1, r.1));
    }
    let (fmm, floor) = run(
        &waves.clone().tune(|t| t.plane_wave_budget(0)),
        &inputs,
        kind,
        comm,
    );
    #[cfg(feature = "gpu")]
    {
        // The floor takes one parent per chunk: more launches than the default's, on some rank.
        let launches = |fmm: &HelmholtzFmm<'_, f64>| {
            fmm.device_counters()
                .expect("a device FMM")
                .plane_wave_launches
        };
        let (default_fmm, _) = run(&waves, &inputs, kind, comm);
        let more = launches(&fmm) > launches(&default_fmm);
        assert!(
            !everywhere(!more, comm),
            "{what}: the budget's floor chunks no more than the default"
        );
    }
    drop(fmm);
    assert_same(
        &format!("{what}: the budget's floor"),
        &floor,
        &device,
        comm,
    );
    if comm.rank() == 0 {
        let e = errors(scenario, &inputs, &device, 0, comm);
        println!(
            "{what}: device error (vector 0) {:.2e} (φ), {:.2e} (∇φ); over the device's Rotation's \
             ≤ {worst:.4}; the budget's floor bit for bit",
            e.0, e.1
        );
    } else {
        let _ = errors(scenario, &inputs, &device, 0, comm);
    }
}

/// Prints the host FMM's relative L2 difference between its batched leaf kernels and the
/// per-point reference (`reference_leaves`), the host's own spread of P2M and L2P, beside the
/// device's (CH7.3d's record; not a pass).
fn print_reference_leaves(
    scenario: &Scenario,
    builder: &HelmholtzFmmBuilder,
    comm: &SimpleCommunicator,
) {
    let inputs = Inputs::new(scenario, 1, comm);
    let (_, batched) = run(builder, &inputs, scenario.charges, comm);
    let reference = builder.clone().tune(|t| t.reference_leaves(true));
    let (_, per_point) = run(&reference, &inputs, scenario.charges, comm);
    let (phi, grad) = difference(&batched, &per_point, comm);
    if comm.rank() == 0 {
        println!(
            "{}: host batched leaves − reference leaves {phi:.2e} (φ), {grad:.2e} (∇φ)",
            scenario.name
        );
    }
}

/// That `builder` prunes a level on the scenario (the defaults' pruning, CH7.3d), agreed, and
/// prints how many. Pruning stops above the coarsest occupied leaf (`helmholtz::pruning`), so
/// no leaf call has work on a pruned level: the device's skip mirrors the host's guard.
fn check_pruned(scenario: &Scenario, builder: &HelmholtzFmmBuilder, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let (fmm, _) = run(builder, &inputs, scenario.charges, comm);
    assert!(
        everywhere(fmm.report().pruned_levels() > 0, comm),
        "{}: the library's defaults prune no level",
        scenario.name
    );
    if comm.rank() == 0 {
        println!(
            "{}, the library's defaults: {} pruned levels of {}",
            scenario.name,
            fmm.report().pruned_levels(),
            fmm.nlevels()
        );
    }
}

/// That `builder` raises a level whose leaf operators stay at its translation degree (the
/// stride path of the device's leaf calls, p < q) and that a raised level holds leaf work on
/// some rank (local leaves, X lists, or W lists into it from the level above), on the host;
/// agreed.
fn check_raised(scenario: &Scenario, builder: &HelmholtzFmmBuilder, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let (fmm, _) = run(builder, &inputs, scenario.charges, comm);
    let operator = fmm.report().operator();
    let raised: Vec<usize> = (0..operator.nlevels())
        .filter(|&l| operator.translation_degree(l) < operator.degree(l))
        .collect();
    assert!(
        everywhere(!raised.is_empty(), comm),
        "{}: no level raised under PlaneWaveRaise::M2l",
        scenario.name
    );
    let plan = fmm.plan();
    let lists = plan.levels();
    let work = |l: usize| {
        !plan.index().leaves().local(l).is_empty()
            || !lists[l].x().is_empty()
            || (l > 0 && !lists[l - 1].w().is_empty())
    };
    let here = raised.iter().any(|&l| work(l));
    assert!(
        !everywhere(!here, comm),
        "{}: no raised level holds leaf work",
        scenario.name
    );
    if comm.rank() == 0 {
        println!("{}: raised levels {raised:?}", scenario.name);
    }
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
    // Every optimised build, opt-level 1 too: only opt-level 0 leaves the larger cases out.
    let release = !cfg!(tetraleaf_unoptimized);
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
    // The f32 device path (Helmholtz CH7.7) on every backend run, Metal's only checks.
    for &backend in &backends {
        if comm.size() == 1 {
            // More than two LOAD_GRAIN chunks in total. default_builder disables thread caps.
            let mut scenario = scenarios().swap_remove(1);
            scenario.n = (4097, Some(4096));
            let inputs = Inputs::new(&scenario, 1, &comm);
            let evaluate = |threads| {
                let b = default_builder(&scenario).backend(backend).threads(threads);
                let (actual_threads, output) = match backend {
                    Backend::Metal => {
                        let (fmm, out) = run_in::<f32>(&b, &inputs, scenario.charges, &comm);
                        (fmm.report().threads(), out)
                    }
                    _ => {
                        let (fmm, out) = run(&b, &inputs, scenario.charges, &comm);
                        (fmm.report().threads(), out)
                    }
                };
                assert_eq!(actual_threads, threads);
                output
            };
            assert_same("pooled Morton keys", &evaluate(2), &evaluate(1), &comm);
        }
        let mut host_calls = 0;
        for (scenario, builder) in f32_cases() {
            // The kD = 100 cases in optimised builds only (the f64 checks' rule).
            if !release && scenario.k.0 >= 100.0 {
                continue;
            }
            host_calls += check_device_f32(&scenario, &builder, backend, &comm);
        }
        if comm.rank() == 0 {
            println!(
                "{backend}, f32: {host_calls} level calls on the host operator over the cases"
            );
        }
    }
    for &backend in backends.iter().filter(|&&b| b != Backend::Metal) {
        for scenario in &cases {
            for m in [1, 3] {
                let builder = default_builder(scenario);
                check_host_bits(scenario, &builder, m, backend, &comm);
                // P2P alone on the device (CH7.2c), then the default placement (CH7.3d, CH7.1b),
                // then Rotation on every level, so that the device's M2L runs on each (CH7.1b).
                check_device(scenario, &builder, m, &EXPANSION_KINDS, backend, &comm);
                check_device(scenario, &builder, m, &[], backend, &comm);
                let rotation = builder.clone().m2l(HelmholtzM2l::Rotation);
                if m == 1 {
                    check_translations_launch(scenario, &rotation, backend, &comm);
                }
                check_device(scenario, &rotation, m, &[], backend, &comm);
            }
        }
        // The near field and the leaf operators at ε = 10⁻⁶ (the kernels' contracts against a
        // tight FMM): the cube at kD = 20, complex charges, gradients.
        if release {
            let scenario = &scenarios()[4];
            let builder = default_builder(scenario);
            check_device(scenario, &builder, 1, &EXPANSION_KINDS, backend, &comm);
            check_device(scenario, &builder, 1, &[], backend, &comm);
        }
        // Each kind that moves the expansions alone on the device beside P2P (CH7.3d, CH7.1b), so
        // that a failure names its kind: the cube at kD = 20 + 2i, gradients, rank 0 empty, under
        // Rotation (so that M2L runs on the device on every level).
        let scenario = &scenarios()[0];
        let rotation = default_builder(scenario).m2l(HelmholtzM2l::Rotation);
        check_each_kind(scenario, &rotation, backend, &comm);
        // The stride path (leaf operators at p < q on the raised levels, `PlaneWaveRaise::M2l`)
        // at the tightest shared tolerance, ε = 10⁻⁸: the cube at kD = 20 + 2i, real charges,
        // gradients.
        let scenario = &resolving_scenarios()[3];
        let raised = default_builder(scenario).tune(|t| t.plane_wave_raise(PlaneWaveRaise::M2l));
        check_raised(scenario, &raised, &comm);
        check_device(scenario, &raised, 1, &[], backend, &comm);
        // Dipoles on the device: real k (real moments on the clusters at kD = 20; complex on the
        // cube at kD = 1), complex k (kD = 20 + 2i, rank 0 empty), Yukawa (κD = 1, real; κD = 30,
        // complex), alone and with charges; P2P alone, then the default placement.
        for scenario in [
            &scenarios()[2],
            &scenarios()[1],
            &scenarios()[0],
            &yukawa_scenarios()[0],
            &yukawa_scenarios()[1],
        ] {
            for sources in [SourceType::Dipoles, SourceType::ChargesAndDipoles] {
                check_device_dipoles(scenario, sources, &EXPANSION_KINDS, backend, &comm);
                check_device_dipoles(scenario, sources, &[], backend, &comm);
            }
        }
        // The library's defaults (the diagonal form; on several ranks of a node the tables per node,
        // with a device the source signatures per rank, CH7.4b) on the clusters at kD = 100, and on
        // Yukawa at κD = 30 (pruning on: the pruned levels' calls skipped as the host's). The
        // default placement, with the form's M2L on the device, is `check_diagonal_device`'s (below).
        if release {
            let scenario = &scenarios()[5];
            let defaults = library_defaults(scenario);
            check_host_bits(scenario, &defaults, 1, backend, &comm);
            check_device(scenario, &defaults, 1, &EXPANSION_KINDS, backend, &comm);
            // The case whose device − host difference is the largest (CH7.3d's record): each
            // kind alone, without the form (whose M2L on the device is read by CH7.4b's reading),
            // and the host's own two leaf paths' difference beside it.
            // Every kind but M2L on the device beside the host's diagonal M2L (the coverage before
            // CH7.4b), then without the form.
            check_device(scenario, &defaults, 1, &[OperatorKind::M2l], backend, &comm);
            let without = defaults.clone().diagonal(HelmholtzDiagonal::Off);
            check_device(scenario, &without, 1, &[], backend, &comm);
            check_each_kind(scenario, &without, backend, &comm);
            print_reference_leaves(scenario, &defaults, &comm);
            let scenario = &yukawa_scenarios()[1];
            let defaults = library_defaults(scenario);
            check_pruned(scenario, &defaults, &comm);
            check_device(scenario, &defaults, 1, &[], backend, &comm);
        }
        // The diagonal form on the device (CH7.4b): the cube at kD = 20 + 2i, ε = 10⁻³ under Rotation
        // and the rule (level 2 whole: all 34 classes), one and three vectors; in release the cube at kD = 20,
        // ε = 10⁻⁶ under Rotation and the rule (levels 2 and 3 mixed: 29 and 1 classes, their other
        // pairs on RCR after F → R; real k), and the defaults on the clusters at kD = 100 and 200
        // (whole levels) and kD = 100 + 2i (level 2 mixed: 32 classes).
        // Under Rotation, so that no level's M2L depends on the machine class (Batched's crossover
        // and the waves read it, and CI's x86 runner took no form under `default_builder`).
        let scenario = &scenarios()[0];
        let builder = default_builder(scenario)
            .m2l(HelmholtzM2l::Rotation)
            .diagonal(HelmholtzDiagonal::Rule);
        check_diagonal_launch(scenario, &builder, backend, &comm);
        for m in [1, 3] {
            check_diagonal_device(scenario, &builder, m, true, backend, &comm);
        }
        if release {
            let scenario = &scenarios()[4];
            let builder = default_builder(scenario)
                .m2l(HelmholtzM2l::Rotation)
                .diagonal(HelmholtzDiagonal::Rule);
            let mut host_pairs = check_diagonal_launch(scenario, &builder, backend, &comm);
            for m in [1, 3] {
                check_diagonal_device(scenario, &builder, m, false, backend, &comm);
            }
            for scenario in diagonal_scenarios() {
                let defaults = library_defaults(&scenario);
                host_pairs += check_diagonal_launch(&scenario, &defaults, backend, &comm);
                check_diagonal_device(&scenario, &defaults, 1, true, backend, &comm);
            }
            // The other pairs' host path (a level's degree above the RCR kernels'), on every backend
            // through the test aid: the mixed cases again, the host path asserted to run.
            for (scenario, builder) in [
                (scenarios()[4].clone(), builder.clone()),
                (
                    diagonal_scenarios()[2].clone(),
                    // CH5.4b2's rule (group D's default drops CH5.1b's ramp, which loosens the level's
                    // classes until the form takes all of them): level 2 mixed.
                    library_defaults(&diagonal_scenarios()[2])
                        .tune(|t| t.degree_rule(DegreeRule::CH5_4B)),
                ),
            ] {
                let on_host = builder.tune(|t| t.diagonal_rcr_on_host(true));
                let pairs = check_diagonal_launch(&scenario, &on_host, backend, &comm);
                assert!(
                    pairs > 0,
                    "{backend}: {}: no other pair on the host",
                    scenario.name
                );
                let strict = scenario.k.0 >= 100.0;
                check_diagonal_device(&scenario, &on_host, 1, strict, backend, &comm);
            }
            if comm.rank() == 0 {
                println!(
                    "{backend}: the diagonal levels' other pairs on the host at the defaults' degrees: \
                     {host_pairs}"
                );
            }
        }
        // The matrix levels on the device (CH7.1c): Batched and Dense named (Auto's crossover reads the
        // machine class), on the cube at kD = 1 (complex charges: two multipole planes), the clusters
        // at kD = 20, p = 8 (real charges: one plane), the cube at kD = 20 + 2i (complex k, rank 0
        // empty), Yukawa at κD = 1 (one real column) and κD = 30 (complex charges, two real columns);
        // Batched with one and three vectors; in release Batched on the cube at kD = 20, ε = 10⁻⁶.
        // Opt-level 0 runs Batched with one vector and Dense on the first case alone (the opt-level 0
        // run took 1151 s on a loaded M6 with every case; CI runs this executable in release).
        let mut matrix_cases: Vec<(Scenario, HelmholtzM2l, &[usize])> = Vec::new();
        let batched_vectors: &[usize] = if release { &[1, 3] } else { &[1] };
        for (i, scenario) in [
            scenarios()[1].clone(),
            scenarios()[2].clone(),
            scenarios()[0].clone(),
            yukawa_scenarios()[0].clone(),
            yukawa_scenarios()[1].clone(),
        ]
        .into_iter()
        .enumerate()
        {
            matrix_cases.push((scenario.clone(), HelmholtzM2l::Batched, batched_vectors));
            if release || i == 0 {
                matrix_cases.push((scenario, HelmholtzM2l::Dense, &[1]));
            }
        }
        if release {
            matrix_cases.push((scenarios()[4].clone(), HelmholtzM2l::Batched, &[1]));
        }
        for (scenario, m2l, vectors) in &matrix_cases {
            let builder = default_builder(scenario).m2l(*m2l);
            check_matrix_launch(scenario, &builder, backend, &comm);
            for &m in *vectors {
                check_matrix_locals(scenario, &builder, m, backend, &comm);
                check_device(scenario, &builder, m, &[], backend, &comm);
            }
        }
        // The exponential M2L on the device (CH7.5d2): `PlaneWave` named on the host check's plan
        // (`check_plane_wave`'s), ε = 10⁻³ on the cube at kD = 20 + 2i (complex k, rank 0 empty;
        // one and three vectors) and the clusters at kD = 20, p = 8 (real k, one plane), Yukawa at
        // κD = 1 (real charges) and κD = 30 (complex charges: two real columns per vector; one and
        // three vectors), the resolving degrees at 10⁻⁷ and 10⁻⁸ (raised to 28 and 32: the clusters at
        // kD = 1, deep levels at κ_l ≤ 0.08, and the cube at kD = 20 + 2i); in release ε = 10⁻⁶ on
        // the cube at kD = 20 and Yukawa's clusters at κD = 30, 10⁻⁷ (raised).
        let mut wave_cases: Vec<(Scenario, &[usize])> = vec![
            (scenarios()[0].clone(), &[1, 3]),
            (scenarios()[2].clone(), &[1]),
            (yukawa_scenarios()[0].clone(), &[1]),
            // Yukawa with complex charges: two real columns per vector.
            (yukawa_scenarios()[1].clone(), &[1, 3]),
        ];
        for scenario in resolving_scenarios() {
            wave_cases.push((scenario, &[1]));
        }
        if release {
            wave_cases.push((scenarios()[4].clone(), &[1]));
            wave_cases.push((
                Scenario {
                    name: "Yukawa, clusters, κD = 30, ε = 1e-7, real charges, gradients",
                    layout: Layout::Clusters,
                    n: (1000, None),
                    k: (0.0, 30.0),
                    degrees: Degrees::Tolerance(1e-7),
                    bound: ERROR_FACTOR * 1e-7,
                    charges: ChargeKind::Real,
                    gradients: true,
                    debug: true,
                    empty_rank0: false,
                },
                &[1],
            ));
        }
        for (scenario, vectors) in &wave_cases {
            let builder = plane_wave_builder(scenario);
            check_plane_wave_launch(scenario, &builder, backend, &comm);
            for &m in *vectors {
                check_plane_wave_locals(scenario, &builder, m, backend, &comm);
                check_plane_wave_device(scenario, &builder, m, backend, &comm);
            }
        }
        check_dipoles(backend, &comm);
        check_device_error(backend, &comm);
        #[cfg(feature = "gpu")]
        {
            check_exchanges(backend, &comm);
            let minimum = MINIMUM_CHECKED.with(std::cell::Cell::take);
            assert!(
                comm.size() > 1 || minimum > 0,
                "{backend}: no evaluation held to the one-rank minimum"
            );
            if comm.rank() == 0 {
                println!("{backend}: {minimum} evaluations at the one-rank minimum");
            }
        }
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
