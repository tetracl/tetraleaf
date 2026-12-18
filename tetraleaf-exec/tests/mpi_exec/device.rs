//! The device path (Phase 4 T5–T8, Phase 5 T8): the backends compiled in and their closing line,
//! the device backends scenario, and the device errors and tuning on several ranks.

use super::*;

/// The device runs of `evaluate_threaded` per backend compiled in (`device_backends`),
/// for the closing report line.
#[cfg(feature = "gpu")]
#[derive(Clone, Copy, Debug)]
pub struct DeviceRuns {
    pub backend: Backend,
    pub f32_runs: usize,
    pub f64_runs: usize,
    /// The largest relative L2 differences of the default placement from the host path,
    /// [φ, ∇φ, multipoles, locals, the root's multipole], in f32 and in f64.
    pub worst: [[f64; 5]; 2],
    /// The variant evaluations compared bit for bit (Phase 6 T7).
    pub variants: usize,
}

/// The device backends every `Fmm` scenario is repeated on: the CPU runtime if it is
/// compiled in. Metal runs in its own ignored executable (`tests/device_metal.rs`),
/// outside the macOS sandbox, and CUDA in its own (`tests/device_cuda.rs`), by hand on
/// locust.
#[cfg(feature = "gpu")]
pub fn device_backends() -> Vec<Backend> {
    [Backend::Cpu]
        .into_iter()
        .filter(|b| b.is_compiled())
        .collect()
}

/// The device runs of one backend for [`backends_line`]: the backend, f32 and f64 runs,
/// the largest differences of the default placement in f32 and f64 ([φ, ∇φ,
/// multipoles, locals, root]) and the variant evaluations compared (Phase 6 T7).
type Runs = (Backend, usize, usize, [[f64; 5]; 2], usize);

/// "backends run on P rank(s): …; not run: …" for this test.
pub fn backends_line(
    ranks: i32,
    #[cfg_attr(
        not(feature = "gpu"),
        allow(
            unused_variables,
            reason = "the device runs are counted with `gpu` only"
        )
    )]
    tally: &Tally,
) -> String {
    #[cfg(feature = "gpu")]
    let runs: Vec<Runs> = tally
        .device_runs
        .lock()
        .unwrap()
        .iter()
        .map(|r| (r.backend, r.f32_runs, r.f64_runs, r.worst, r.variants))
        .collect();
    #[cfg(not(feature = "gpu"))]
    let runs: Vec<Runs> = Vec::new();
    let mut ran = vec!["host (every scenario)".to_owned()];
    ran.extend(
        runs.iter()
            .filter(|(_, f32_runs, f64_runs, _, _)| f32_runs + f64_runs > 0)
            .map(|(backend, f32_runs, f64_runs, worst, variants)| {
                format!(
                    "{backend} ({f32_runs} f32 and {f64_runs} f64 scenarios: on the host \
                     fallback bit for bit; with every kind on the device (M2L by rotation \
                     under Rotation) within the FMM bounds, largest relative L2 difference φ {:.1e} / ∇φ {:.1e}, per \
                     level multipoles {:.1e} (root, the global M2M: {:.1e}) / locals {:.1e} \
                     (f32); {:.1e} / {:.1e}, {:.1e} ({:.1e}) / {:.1e} (f64); {variants} \
                     evaluations of the fused gather, the walking reduction and the \
                     shared-memory GEMM bit for bit the hand-written device evaluation)",
                    worst[0][0],
                    worst[0][1],
                    worst[0][2],
                    worst[0][4],
                    worst[0][3],
                    worst[1][0],
                    worst[1][1],
                    worst[1][2],
                    worst[1][4],
                    worst[1][3]
                )
            }),
    );
    let not_run: Vec<String> = Backend::ALL
        .into_iter()
        .filter(|b| b.is_device() && !runs.iter().any(|(r, ..)| r == b))
        .map(|b| match (b, b.is_compiled()) {
            (_, false) => format!("{b} (not compiled)"),
            (Backend::Metal, true) => format!("{b} (ignored test tests/device_metal.rs)"),
            (Backend::Cuda, true) => format!("{b} (ignored test tests/device_cuda.rs)"),
            _ => format!("{b} (not run)"),
        })
        .collect();
    format!(
        "backends run on {ranks} rank(s): {}; not run: {}",
        ran.join(", "),
        not_run.join(", ")
    )
}

/// The backend setting (module documentation, "device backends"): the default, a
/// backend not compiled in, its agreement across ranks, and the threads rule of the CPU
/// runtime.
pub fn device_backends_scenario(comm: &SimpleCommunicator, tally: &Tally) {
    let rank = comm.rank();
    let mut rng = SplitMix64::new(0x78a0);
    let points = share(&unit_cube_points(&mut rng, 400), comm);

    // `Host` is the default, with every kind on the host.
    if let Some(fmm) = built(
        FmmBuilder::<f64>::new(3).build(&points, &points, comm),
        comm,
    ) {
        assert_eq!(fmm.backend(), Backend::Host);
        for kind in OperatorKind::ALL {
            assert_eq!(fmm.placement(kind), Placement::Host);
        }
    }
    assert_eq!(
        FmmBuilder::<f64>::new(3).build(&[], &[], comm).err(),
        Some(FmmError::NoPoints)
    );

    // `KindTiming::Device` needs a device that times on itself (Phase 4S T5): refused on
    // the host and on the CPU runtime at step 1, on every rank.
    for backend in [Backend::Host, Backend::Cpu]
        .into_iter()
        .filter(|b| b.is_compiled())
    {
        let error = FmmBuilder::<f64>::new(3)
            .backend(backend)
            .kind_timings(KindTiming::Device)
            .build(&points, &points, comm)
            .err();
        assert_eq!(
            error,
            Some(FmmError::InvalidSettings(
                SettingsError::KindTimingUnsupported { backend }
            )),
            "rank {rank}: kind_timings(Device) on {backend}"
        );
    }
    if let Some(mut fmm) = built(
        FmmBuilder::<f64>::new(3).build(&points, &points, comm),
        comm,
    ) {
        assert_eq!(
            fmm.set_kind_timings(KindTiming::Device),
            Err(SettingsError::KindTimingUnsupported {
                backend: Backend::Host
            }),
            "set_kind_timings(Device) on the host"
        );
        let output = fmm.evaluate(&vec![1.0; points.len()]).unwrap();
        assert_eq!(output.timings.kinds, None, "the refused mode is not set");
    }

    // `OutputPass::Device` needs a device with f64 arithmetic (Phase 4S T9): refused on the
    // host at step 1, on every rank; the host path runs the output pass on the host.
    let error = FmmBuilder::<f64>::new(3)
        .output_pass(OutputPass::Device)
        .build(&points, &points, comm)
        .err();
    assert_eq!(
        error,
        Some(FmmError::InvalidSettings(
            SettingsError::OutputPassUnsupported {
                backend: Backend::Host
            }
        )),
        "rank {rank}: output_pass(Device) on the host"
    );
    for pass in [OutputPass::Auto, OutputPass::Host] {
        if let Some(fmm) = built(
            FmmBuilder::<f64>::new(3)
                .output_pass(pass)
                .build(&points, &points, comm),
            comm,
        ) {
            assert_eq!(fmm.output_pass(), Placement::Host, "{pass:?} on the host");
        }
    }

    // Every backend that is not compiled in is refused at step 1, on every rank; and
    // when only rank 0 asks for one, rank 0 returns the error and the others `OtherRank`:
    // the check is an input error of step 1, agreed by its existing all-reduce.
    let missing: Vec<Backend> = Backend::ALL
        .into_iter()
        .filter(|b| !b.is_compiled())
        .collect();
    for &backend in &missing {
        let error = FmmBuilder::<f64>::new(3)
            .backend(backend)
            .build(&points, &points, comm)
            .err();
        let expected = SettingsError::BackendNotCompiled { backend };
        assert_eq!(
            error,
            Some(FmmError::InvalidSettings(expected)),
            "{backend}"
        );
    }
    if let Some(&backend) = missing.first() {
        let mine = if rank == 0 { backend } else { Backend::Host };
        let error = FmmBuilder::<f64>::new(3)
            .backend(mine)
            .build(&points, &points, comm)
            .err();
        match (rank, &error) {
            (
                0,
                Some(FmmError::InvalidSettings(SettingsError::BackendNotCompiled { backend: b })),
            ) if *b == backend => {}
            (r, Some(FmmError::OtherRank)) if r != 0 => {}
            _ => panic!("rank {rank}: {backend} on rank 0 only: {error:?}"),
        }
    }

    // The threads rule with the CPU runtime: no rayon pool, the units capped at n, and on
    // several ranks at the node's cores over its ranks (Phase 5 T8, design §7.4).
    #[cfg(feature = "cpu")]
    {
        let charges = random_charges(&mut rng, points.len());
        let builder = FmmBuilder::<f64>::new(3).backend(Backend::Cpu).threads(4);
        match builder.build(&points, &points, comm) {
            Ok(mut fmm) => {
                assert_eq!(fmm.threading().threads, 1, "{}", fmm.threading());
                assert_eq!(fmm.operator().threads(), 1);
                let report = fmm.device_report().expect("a device backend");
                let placement = report.ranks;
                assert_eq!(
                    (placement.rank, placement.ranks, placement.threads),
                    (rank as usize, comm.size() as usize, 4),
                    "{report}"
                );
                assert!(placement.local_rank < placement.local_ranks);
                assert!(placement.local_ranks <= placement.ranks);
                let cores = std::thread::available_parallelism().map_or(1, usize::from);
                let units = 4.min((cores / placement.local_ranks).max(1));
                assert_eq!(report.cpu_units, Some(units as u32), "{report}");
                let report = report.to_string().replace('\n', "; ");
                let output = fmm
                    .evaluate(&charges)
                    .expect("the CPU-runtime FMM evaluates");
                let mut host = built(
                    FmmBuilder::<f64>::new(3).build(&points, &points, comm),
                    comm,
                )
                .expect("the host FMM builds");
                // P2P and the leaf operators on the device (T6, T7): within the FMM bound
                // of the host output, and the units cap changes no bit (each unit owns
                // whole boxes and target leaves).
                let host_output = host.evaluate(&charges).unwrap();
                let (potential, _) = device_common::relative_l2(&output, &host_output);
                assert!(
                    potential <= 1e-12,
                    "threads(4): {potential:e} from the host"
                );
                let want = output_bits(&output);
                let mut one_unit = builder
                    .clone()
                    .threads(1)
                    .build(&points, &points, comm)
                    .expect("the FMM builds");
                assert_eq!(
                    output_bits(&one_unit.evaluate(&charges).unwrap()),
                    want,
                    "one unit against four"
                );
                // The cube layout of the leaf operators (T7; correctness only on the CPU
                // runtime, which allows one unit per core): within the FMM bound of the
                // host output too.
                let units = std::thread::available_parallelism()
                    .map_or(1, |n| n.get() as u32)
                    .min(8);
                let tile = units.min(4);
                let mut cube = builder
                    .clone()
                    .device_leaf_layout(tetraleaf_exec::fmm::DeviceLeafLayout::Cube { units, tile })
                    .build(&points, &points, comm)
                    .expect("the FMM builds");
                assert_eq!(
                    cube.device_report().unwrap().leaf_layout.to_string(),
                    format!("cube ({units} units, tile {tile})")
                );
                let (potential, _) =
                    device_common::relative_l2(&cube.evaluate(&charges).unwrap(), &host_output);
                assert!(
                    potential <= 1e-12,
                    "the cube leaf layout: {potential:e} from the host"
                );
                // The scratch budget of M2M, L2L and M2L (T8, T9): with room for one column per
                // chunk, every level call runs in as many chunks as it has pairs (three
                // launches each), with the same output bit for bit; and the hand-written
                // GEMM, which the CPU runtime runs anyway, gives the same bits.
                let mut chunked = builder
                    .clone()
                    .device_scratch_budget(1)
                    .build(&points, &points, comm)
                    .expect("the FMM builds");
                let translations = &chunked.device_report().unwrap().translations;
                assert!(!translations.is_empty());
                assert!(
                    translations.iter().all(|t| t.chunks == t.pairs),
                    "one column per chunk: {translations:?}"
                );
                let calls = translations.len();
                assert_eq!(
                    output_bits(&chunked.evaluate(&charges).unwrap()),
                    want,
                    "M2M, L2L and M2L in chunks of one column"
                );
                let mut hand = builder
                    .clone()
                    .device_gemm(tetraleaf_exec::fmm::DeviceGemm::HandWritten)
                    .build(&points, &points, comm)
                    .expect("the FMM builds");
                assert_eq!(
                    output_bits(&hand.evaluate(&charges).unwrap()),
                    want,
                    "the hand-written GEMM"
                );
                // The host's source store (Phase 4S T9): an evaluation fills it only when
                // P2M, P2L or P2P runs on the host fallback. Each alone on the host reads the
                // charges there (P2L where the tree has an X list): the output within the
                // FMM bound of the host's, and bit for bit the old output pass.
                for kind in [OperatorKind::P2m, OperatorKind::P2l, OperatorKind::P2p] {
                    let mut partial = builder
                        .clone()
                        .host_fallback([kind])
                        .build(&points, &points, comm)
                        .expect("the FMM builds");
                    let output = partial.evaluate(&charges).unwrap();
                    let (potential, _) = device_common::relative_l2(&output, &host_output);
                    assert!(
                        potential <= 1e-12,
                        "{kind} on the host fallback: {potential:e} from the host"
                    );
                    device_common::check_reference(
                        &format!("{kind} on the host fallback"),
                        &mut partial,
                        &output,
                    );
                }
                // Synchronous stages: seven more syncs (after the charge upload and each
                // of the six stages), the same output.
                let syncs = fmm.device_counters().unwrap().evaluation.syncs;
                let mut synchronous = builder
                    .clone()
                    .synchronous_stages(true)
                    .build(&points, &points, comm)
                    .expect("the FMM builds");
                let output = synchronous.evaluate(&charges).unwrap();
                assert_eq!(output_bits(&output), want, "synchronous stages");
                let counters = synchronous.device_counters().unwrap().evaluation;
                assert_eq!(counters.syncs, syncs + 7, "syncs of synchronous stages");
                eprintln!(
                    "rank {rank}: threads(4) with the CPU runtime: no pool; M2M, L2L and M2L in \
                     chunks of one column ({calls} level calls) bit for bit; synchronous \
                     stages: {} syncs against {syncs}; {report}",
                    counters.syncs
                );
            }
            Err(error) => panic!("rank {rank}: CPU runtime with threads(4): {error}"),
        }
    }
    // The octree's own partition (the input of Phase 4's `device backends`): four points in
    // every level-3 box of the unit cube, each rank passing those of its share of the
    // level-1 octants (2, 4 or 8 ranks; one rank, or a count that does not divide 8, all
    // of them, so that every rank passes every point). No point moves where the partition
    // falls on octant boundaries; the device path runs on it on every rank count, in
    // `device_common::check_backend` (Phase 5 T8).
    let size = comm.size() as usize;
    let owned: Vec<[f64; 3]> = (0..512)
        .filter(|&b: &usize| {
            let octant = 4 * (b >> 8) + 2 * ((b >> 5) & 1) + ((b >> 2) & 1);
            8 % size != 0 || octant * size / 8 == rank as usize
        })
        .flat_map(|b| {
            let index = [b >> 6, (b >> 3) & 7, b & 7];
            (0..4)
                .map(|_| core::array::from_fn(|k| (index[k] as f64 + rng.range(0.05, 0.95)) / 8.0))
                .collect::<Vec<[f64; 3]>>()
        })
        .collect();
    let builder = FmmBuilder::<f64>::new(3)
        .max_level(3)
        .max_points_per_leaf(1)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
    let owned_charges = random_charges(&mut rng, owned.len());
    let (mut fmm, output) =
        evaluate_threaded(&builder, (&owned, &owned), &owned_charges, &[], comm, tally)
            .expect("the FMM builds");
    check_synchronous("device backends", &mut fmm, &owned_charges, &output);
    eprintln!(
        "rank {rank}: device backends: the octant shares on {size} rank(s), {} of {} \
         sources passed here owned here",
        fmm.owned_points().0,
        owned.len()
    );
    eprintln!(
        "rank {rank}: device backends: Host the default; not compiled in and refused: {}",
        missing
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    );
}

/// The device path's errors and tuning on several ranks (Phase 5 T8, decision 12; module
/// documentation, "device errors and tuning on several ranks"), on the CPU runtime.
pub fn device_ranks(comm: &SimpleCommunicator) {
    #[cfg(feature = "cpu")]
    {
        device_errors(comm);
        device_tuning(comm);
    }
    #[cfg(not(feature = "cpu"))]
    eprintln!(
        "rank {}: device errors and tuning: skipped, the CPU runtime is not compiled in",
        comm.rank()
    );
}

/// The lowest rank for which `mine` holds, agreed on every rank (`size` if none).
#[cfg(feature = "cpu")]
fn lowest_rank_with(mine: bool, comm: &SimpleCommunicator) -> i32 {
    let mut lowest = 0i32;
    let candidate = if mine { comm.rank() } else { comm.size() };
    comm.all_reduce_into(&candidate, &mut lowest, SystemOperation::min());
    lowest
}

/// A device error injected on one rank at the mid-evaluation sync (the download of the
/// sent multipoles; `Fmm::inject_device_error`) is agreed on every rank: that rank returns
/// `FmmError::Device`, the others `FmmError::OtherRank`, from that evaluation on, and no
/// rank blocks (the external timeout of the run). Blocking, and with the exchanges
/// overlapped (Phase 5 T9), whose first output equals the blocking build's bit for bit.
#[cfg(feature = "cpu")]
fn device_errors(comm: &SimpleCommunicator) {
    for overlap in [false, true] {
        device_errors_with(comm, overlap);
    }
}

/// [`device_errors`] with `overlap` on the build that fails.
#[cfg(feature = "cpu")]
fn device_errors_with(comm: &SimpleCommunicator, overlap: bool) {
    let (rank, size) = (comm.rank(), comm.size());
    let mut rng = SplitMix64::new(0x7808);
    let points = share(&unit_cube_points(&mut rng, 1200), comm);
    let charges = random_charges(&mut rng, points.len());
    let mut fmm = FmmBuilder::<f64>::new(4)
        .gradients(true)
        .backend(Backend::Cpu)
        .overlap(overlap)
        .build(&points, &points, comm)
        .unwrap_or_else(|error| panic!("rank {rank}: the CPU-runtime FMM does not build: {error}"));
    let first = fmm.evaluate(&charges).expect("the device FMM evaluates");
    // The failing rank: the lowest that sends multipoles, so that its injection lands on a
    // real mid-evaluation sync (on one rank, rank 0 without one).
    let sizes = fmm.exchange_sizes();
    let sends = sizes.sent_top + sizes.sent_boxes.iter().sum::<usize>() > 0;
    let failing = if size == 1 {
        0
    } else {
        lowest_rank_with(sends, comm)
    };
    assert!(
        failing < size,
        "a rank that sends multipoles on {size} ranks"
    );
    // Every check is a defect agreed on every rank, so that a failure stops every rank.
    let mut defects = Vec::new();
    // One sync for the output, one for the sent multipoles, one per reduction level at
    // which the rank sends (Phase 5S T6).
    let reduction_sends = sizes.sent_reduction.iter().filter(|&&n| n > 0).count() as u64;
    let syncs = fmm.device_counters().unwrap().evaluation.syncs;
    if syncs != 1 + u64::from(sends) + reduction_sends {
        defects.push(format!(
            "{syncs} syncs in an evaluation, {reduction_sends} reduction levels sent"
        ));
    }
    if rank == failing {
        fmm.inject_device_error();
    }
    for round in ["the evaluation with the error", "the next evaluation"] {
        match (rank == failing, fmm.evaluate(&charges)) {
            (true, Err(FmmError::Device(reason)))
                if round != "the evaluation with the error" || reason.contains("injected") => {}
            (false, Err(FmmError::OtherRank)) => {}
            (_, other) => defects.push(format!(
                "{round} (failing rank {failing}): {:?}",
                other.map(|o| o.potential.len())
            )),
        }
    }
    // A new build evaluates again, bit for bit the first output.
    let mut again = FmmBuilder::<f64>::new(4)
        .gradients(true)
        .backend(Backend::Cpu)
        .build(&points, &points, comm)
        .expect("the CPU-runtime FMM builds");
    let output = again.evaluate(&charges).expect("the device FMM evaluates");
    if output_bits(&output) != output_bits(&first) {
        defects.push("a new build after the error differs".into());
    }
    let mut failed = 0usize;
    comm.all_reduce_into(&defects.len(), &mut failed, SystemOperation::sum());
    assert!(
        failed == 0,
        "rank {rank}: device errors: {failed} defects on all ranks, here: {defects:?}"
    );
    eprintln!(
        "rank {rank}: device errors (overlap {overlap}): injected on rank {failing} of {size} \
         at the mid-evaluation sync ({}): Device there{}, twice, without a hang",
        if sends {
            "the download of the sent multipoles"
        } else {
            "one rank: no download"
        },
        if size > 1 {
            ", OtherRank elsewhere"
        } else {
            ""
        }
    );
}

/// Tuning on several ranks (docs/design/distributed-fmm.md §7.6): with a tuning cache,
/// rank 0 tunes and stores, and broadcasts its M2L strategy; the other ranks take it,
/// with the static rule for the rest, and read and write no cache. Every rank resolves
/// the same strategy, and a second build from the same cache gives the same bits on
/// every rank.
#[cfg(feature = "cpu")]
fn device_tuning(comm: &SimpleCommunicator) {
    use tetraleaf_exec::tune::{CacheState, Decision, Source};
    let (rank, size) = (comm.rank(), comm.size());
    let dir = std::path::PathBuf::from(concat!(env!("CARGO_TARGET_TMPDIR"), "/mpi_exec_tuning"))
        .join(format!("ranks{size}"));
    // Only rank 0 touches the directory, so it may start afresh.
    if rank == 0 {
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("the tuning directory");
    }
    comm.barrier();
    let mut rng = SplitMix64::new(0x7806);
    let points = share(&unit_cube_points(&mut rng, 2000), comm);
    let charges = random_charges(&mut rng, points.len());
    let builder = FmmBuilder::<f64>::new(6)
        .backend(Backend::Cpu)
        .tuning_cache(&dir)
        .tuning_budget(std::time::Duration::from_secs(5));
    // Every check is a defect agreed on every rank, so that a failure stops every rank.
    let mut defects = Vec::new();
    let mut bits = Vec::new();
    let mut strategies = Vec::new();
    let mut sources = Vec::new();
    for build in ["first", "second"] {
        let mut fmm = builder
            .build(&points, &points, comm)
            .unwrap_or_else(|error| panic!("rank {rank}, {build}: {error}"));
        let report = fmm.device_report().expect("a device backend");
        let follower = size > 1 && rank != 0;
        if report.ranks.follows_rank0 != follower {
            defects.push(format!("{build} build: follows rank 0: {report}"));
        }
        let tuning = report.tuning.as_ref().expect("the tuning report");
        if follower && tuning.cache != CacheState::NoDirectory {
            defects.push(format!("{build} build: a follower read a cache: {tuning}"));
        }
        sources.push(tuning.decision(Decision::Strategy).map(|d| d.source));
        strategies.push(fmm.strategy());
        bits.push(output_bits(
            &fmm.evaluate(&charges).expect("the device FMM evaluates"),
        ));
    }
    // Rank 0 tunes the strategy and the second build reads it from the cache, unless its
    // largest V level is too small to tune (fewer than 512 pairs, as at 8 ranks here):
    // then both builds take the static rule.
    let tuned = sources[0] == Some(Source::Tuned);
    if rank == 0
        && sources[..] != [Some(Source::Tuned), Some(Source::Cached)]
        && sources[..] != [Some(Source::Static), Some(Source::Static)]
    {
        defects.push(format!("rank 0's strategy decisions: {sources:?}"));
    }
    let code = |s: M2lStrategy| s as i32;
    let (mut lo, mut hi) = (0i32, 0i32);
    comm.all_reduce_into(&code(strategies[0]), &mut lo, SystemOperation::min());
    comm.all_reduce_into(&code(strategies[0]), &mut hi, SystemOperation::max());
    if lo != hi {
        defects.push("the ranks resolve different strategies".into());
    }
    if strategies[0] != strategies[1] {
        defects.push("the second build's strategy differs".into());
    }
    if bits[0] != bits[1] {
        defects.push("two builds from one tuning cache differ".into());
    }
    let mut failed = 0usize;
    comm.all_reduce_into(&defects.len(), &mut failed, SystemOperation::sum());
    assert!(
        failed == 0,
        "rank {rank}: device tuning: {failed} defects on all ranks, here: {defects:?}"
    );
    eprintln!(
        "rank {rank}: device tuning on {size} rank(s): {:?} on every rank ({}); the second \
         build bit for bit the first",
        strategies[0],
        match (size == 1, rank == 0, tuned) {
            (true, _, true) => "tuned here, then cached",
            (false, true, true) => "tuned here and broadcast, then cached",
            (_, true, false) => "the static rule here: too few V pairs to tune",
            _ => "rank 0's, the static rule for the rest",
        }
    );
}
