//! `evaluate_threaded`, which every `Fmm` scenario evaluates through, and the checks it runs on
//! each evaluation: the output pass before Phase 4S T9, the one-rank reference, threads, overlap,
//! every P2P kernel and the synchronous kind timings (the module docs in `main.rs`).

use super::*;

/// Checks `output`, the last evaluation of `fmm`, against the output pass before Phase 4S
/// T9 (`Fmm::reference_output`, the test oracle) bit for bit.
pub fn check_reference<T: Stored + SimdScalar + Equivalence + Default>(
    what: &str,
    fmm: &mut Fmm<'_, T>,
    output: &Output<T>,
    tally: &Tally,
) {
    let reference = fmm.reference_output().expect("the reference output");
    assert_eq!(
        output_bits(output),
        output_bits(&reference),
        "{what}: the output pass differs from the pass before T9"
    );
    assert_eq!(output.gradient.is_some(), reference.gradient.is_some());
    tally
        .reference_checks
        .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
}

/// On several ranks, the one-rank reference (docs/phase5/README.md, "The oracles"): the
/// `Fmm` of `builder` at one thread over the union of every rank's sources, targets and
/// charges in rank order, built by rank 0 on `SimpleCommunicator::self_comm()`, whose
/// output at each rank's targets must equal `output`, the multi-rank output, bit for bit
/// (requirement 2, decision 7: docs/design/distributed-fmm.md §5.3, §5.4). The union is
/// gathered on every rank (all-gathers), rank 0 broadcasts the reference's output, each
/// rank compares its own targets, and an all-reduce agrees the verdict, so the check fails
/// on every rank or on none. Nothing on one rank, where a run is its own reference.
pub fn check_one_rank<T: Stored + SimdScalar + Equivalence + Default>(
    what: &str,
    builder: &FmmBuilder<T>,
    (sources, targets): (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    output: &Output<T>,
    comm: &SimpleCommunicator,
    tally: &Tally,
) {
    if comm.size() == 1 {
        return;
    }
    let rank = comm.rank();
    let (all_sources, _) = union_points(sources, comm);
    let (all_targets, first) = union_points(targets, comm);
    let (all_charges, _) = union(charges, comm);
    // φ of every target, then ∇φ, as bit patterns.
    let gradients = output.gradient.is_some();
    let n = all_targets.len();
    let mut reference = vec![0u64; if gradients { 4 * n } else { n }];
    if rank == 0 {
        let one = SimpleCommunicator::self_comm();
        let mut fmm = builder
            .clone()
            .threads(1)
            .build(&all_sources, &all_targets, &one)
            .unwrap_or_else(|error| panic!("rank 0: {what}: the one-rank FMM: {error}"));
        let all = fmm
            .evaluate(&all_charges)
            .expect("the one-rank FMM evaluates");
        reference.copy_from_slice(&output_bits(&all));
    }
    comm.process_at_rank(0).broadcast_into(&mut reference[..]);
    let (phi, grad) = reference.split_at(n);
    let local = targets.len();
    let mut want = phi[first..first + local].to_vec();
    if gradients {
        want.extend_from_slice(&grad[3 * first..3 * (first + local)]);
    }
    let got = output_bits(output);
    assert_eq!(got.len(), want.len(), "{what}");
    let differing = got.iter().zip(&want).filter(|(a, b)| a != b).count();
    if differing > 0 {
        let as_f64 =
            |bits: &[u64]| -> Vec<f64> { bits.iter().map(|&b| f64::from_bits(b)).collect() };
        eprintln!(
            "rank {rank}: {what}: {differing} of {} values differ from the one-rank FMM over \
             the union in rank order (relative L2 on this rank {:.1e})",
            got.len(),
            local_difference(&as_f64(&got), &as_f64(&want))
        );
    }
    let total = global_sum(differing, comm);
    assert_eq!(
        total, 0,
        "rank {rank}: {what}: {total} values of all ranks differ from the one-rank FMM over \
         the union in rank order"
    );
    tally
        .one_rank_checks
        .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
}

#[path = "../ranks_common/laplace.rs"]
mod laplace;

/// Builds the FMM of `builder` at one thread and evaluates `charges`, then builds it
/// again at each count of `threads` and checks the threaded evaluation
/// (`check_threaded`) against the one-thread output (C3.5). Returns the one-thread FMM
/// and its output, or `None` if the points are not owned (`built`).
///
/// Every build loads its tables from [`TABLE_CACHE`], building and storing them once.
pub fn evaluate_threaded<'o, T: Stored + SimdScalar + Equivalence + Default>(
    builder: &FmmBuilder<T>,
    (sources, targets): (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    threads: &[usize],
    comm: &'o SimpleCommunicator,
    tally: &Tally,
) -> Option<(Fmm<'o, T>, Output<T>)> {
    let builder = builder.clone().table_cache(TABLE_CACHE);
    let mut fmm = built(
        builder.clone().threads(1).build(sources, targets, comm),
        comm,
    )?;
    assert_eq!(fmm.threading().threads, 1);
    assert_eq!(fmm.operator().threads(), 1);
    // Per-kind timings (Phase 4S T5): with repeats, the one-thread evaluation runs with
    // `KindTiming::Synchronous` (`set_kind_timings`, the same build), and the `Off`
    // repeats at 2 and 8 threads must give its bits. A scenario whose calls have no
    // repeats checks it with `check_synchronous`.
    let mode = if threads.is_empty() {
        KindTiming::Off
    } else {
        KindTiming::Synchronous
    };
    fmm.set_kind_timings(mode)
        .expect("the host times synchronously");
    let output = fmm.evaluate(charges).expect("the FMM evaluates");
    check_reference("host, one thread", &mut fmm, &output, tally);
    check_shadow_once((sources, targets), charges, &output, &fmm, comm, tally);
    // The one-rank reference of the resolved strategy (Phase 5N T4): the guarantee is per
    // resolved strategy.
    check_one_rank(
        "host, one thread",
        &builder.clone().strategy(fmm.strategy()),
        (sources, targets),
        charges,
        &output,
        comm,
        tally,
    );
    let reference = output_bits(&output);
    laplace::record("mpi_exec", comm, &reference);
    check_batched(
        &builder,
        (sources, targets),
        charges,
        &mut fmm,
        (&output, &reference),
        threads,
        comm,
        tally,
    );
    check_near_rule(
        &builder,
        (sources, targets),
        charges,
        &fmm,
        &output,
        threads,
        comm,
        tally,
    );
    check_empty_boxes(
        &builder,
        (sources, targets),
        charges,
        &fmm,
        &output,
        threads,
        comm,
        tally,
    );
    check_plane_wave(
        &builder,
        (sources, targets),
        charges,
        (&output, fmm.strategy(), near_as(&fmm)),
        threads,
        comm,
        tally,
    );
    let calls = kind_common::check_kinds("host, one thread", &fmm, &output, mode);
    if mode != KindTiming::Off {
        kind_common::record("host", calls);
    }
    fmm.set_kind_timings(KindTiming::Off)
        .expect("Off is always accepted");
    assert!(
        !fmm.overlap() && output.timings.overlap.is_none(),
        "blocking by default"
    );
    // Overlap (Phase 5 T9): the repeats at 2, 4 and 8 threads overlap the exchanges, and
    // without repeats one more evaluation on this build does; bit for bit either way.
    if threads.is_empty() {
        check_overlapped(&mut fmm, charges, &reference, tally);
    }
    #[cfg(feature = "gpu")]
    for backend in device_backends() {
        let difference = device_common::check_backend(
            &builder,
            (sources, targets),
            charges,
            &mut fmm,
            &output,
            backend,
            comm,
        );
        let mut runs = tally.device_runs.lock().unwrap();
        let entry = match runs.iter().position(|r| r.backend == backend) {
            Some(i) => &mut runs[i],
            None => {
                runs.push(DeviceRuns {
                    backend,
                    f32_runs: 0,
                    f64_runs: 0,
                    worst: [[0.0; 5]; 2],
                    variants: 0,
                });
                runs.last_mut().unwrap()
            }
        };
        let precision = usize::from(size_of::<T>() == 8);
        let worst = &mut entry.worst[precision];
        for (w, d) in worst.iter_mut().zip([
            difference.potential,
            difference.gradient,
            difference.multipoles,
            difference.locals,
            difference.root,
        ]) {
            *w = w.max(d);
        }
        if precision == 0 {
            entry.f32_runs += 1;
        } else {
            entry.f64_runs += 1;
        }
        entry.variants += difference.variants;
    }
    // Several charge vectors (Phase 6 T5, C6.3): checked after the scenario, on its
    // cheapest evaluation.
    offer_vectors(&builder, (sources, targets), charges, &fmm, &output, comm);
    assert!(
        threads.is_empty() || threads.iter().any(|&n| n != KIND_THREADS),
        "a repeat without kind timings"
    );
    for &n in threads {
        // At four threads with `Synchronous` kind timings (Phase 4S T5).
        let mode = if n == KIND_THREADS {
            KindTiming::Synchronous
        } else {
            KindTiming::Off
        };
        let builder = builder.clone().threads(n).kind_timings(mode).overlap(true);
        let mut threaded = built(builder.build(sources, targets, comm), comm)?;
        let output = check_threaded(&mut threaded, charges, &reference, n);
        assert!(output.timings.overlap.is_some(), "{n} threads: overlapped");
        tally
            .overlap_checks
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if n == KIND_THREADS {
            check_reference(&format!("host, {n} threads"), &mut threaded, &output, tally);
        }
        let calls = kind_common::check_kinds(
            &format!("host, {mode:?}, {n} threads"),
            &threaded,
            &output,
            mode,
        );
        if mode != KindTiming::Off {
            kind_common::record("host", calls);
        }
    }
    Some((fmm, output))
}

/// Evaluates `charges` again on `fmm` with the exchanges overlapped (Phase 5 T9,
/// `Fmm::set_overlap`): the bits of `reference`, the blocking evaluation's, and the times
/// of the overlapped exchanges reported. Leaves overlap off.
fn check_overlapped<T: Stored + SimdScalar + Equivalence + Default>(
    fmm: &mut Fmm<'_, T>,
    charges: &[T],
    reference: &[u64],
    tally: &Tally,
) {
    fmm.set_overlap(true);
    let output = fmm.evaluate(charges).expect("the FMM evaluates");
    fmm.set_overlap(false);
    assert!(output.timings.overlap.is_some(), "overlapped");
    let bits = output_bits(&output);
    assert_eq!(bits.len(), reference.len());
    let differing = bits.iter().zip(reference).filter(|(a, b)| a != b).count();
    assert_eq!(
        differing,
        0,
        "overlap: {differing} of {} values differ from the blocking evaluation",
        bits.len()
    );
    tally
        .overlap_checks
        .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
}

/// Evaluates `charges` again on `fmm`, at one thread, with `KindTiming::Synchronous`
/// (Phase 4S T5), for a scenario whose `evaluate_threaded` calls have no repeats: the
/// bits of `output`, its `Off` evaluation of the same charges, and the calls of the plan
/// (`kind_common::check_kinds`). Leaves the mode `Off`.
pub fn check_synchronous<T: Stored + SimdScalar + Equivalence + Default>(
    what: &str,
    fmm: &mut Fmm<'_, T>,
    charges: &[T],
    output: &Output<T>,
) {
    fmm.set_kind_timings(KindTiming::Synchronous)
        .expect("the host times synchronously");
    let timed = fmm.evaluate(charges).expect("the FMM evaluates");
    fmm.set_kind_timings(KindTiming::Off)
        .expect("Off is always accepted");
    assert_eq!(
        output_bits(&timed),
        output_bits(output),
        "{what}: kind_timings(Synchronous) differs from Off"
    );
    let calls = kind_common::check_kinds(what, fmm, &timed, KindTiming::Synchronous);
    kind_common::record("host", calls);
}

/// The P2P kernels besides `Auto` that [`evaluate_every_kernel`] runs: `Reference` and
/// every ISA this machine offers.
pub fn p2p_choices() -> Vec<P2pChoice> {
    std::iter::once(P2pChoice::Reference)
        .chain(Isa::available().map(P2pChoice::Isa))
        .collect()
}

/// The largest relative L2 difference of an ISA's output from the `Reference` output of
/// the same settings (C3S.5): 1e-13 in f64, 1e-6 in f32.
pub fn kernel_tolerance<T: RealScalar>() -> f64 {
    if size_of::<T>() == 4 { 1e-6 } else { 1e-13 }
}

/// [`evaluate_threaded`] with the builder's P2P kernel (`Auto`, unless it sets one), and
/// again with `Reference` and with every ISA this machine offers (C3S.5). Each kernel's
/// output is bit-identical at one thread and at every count of `threads`; `Auto` runs
/// the ISA of `Isa::detect` and gives its output bit for bit, so that ISA repeats only
/// the one-thread run; and every ISA's potential and gradient lie within
/// [`kernel_tolerance`] of the `Reference` output (relative L2 over all ranks). Prints
/// the kernels it ran. Returns the `Auto` run, or `None` if the points are not owned.
pub fn evaluate_every_kernel<'o, T: Stored + SimdScalar + Equivalence + Default>(
    builder: &FmmBuilder<T>,
    sets: (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    threads: &[usize],
    comm: &'o SimpleCommunicator,
    tally: &Tally,
) -> Option<(Fmm<'o, T>, Output<T>)> {
    let (fmm, output) = evaluate_threaded(builder, sets, charges, threads, comm, tally)?;
    let detected = P2pChoice::Isa(Isa::detect());
    assert_eq!(fmm.p2p_kernel(), detected, "Auto runs the detected ISA");
    let mut reference = None;
    let mut isas = Vec::new();
    for choice in p2p_choices() {
        let builder = builder.clone().p2p_kernel(choice);
        let repeats = if choice == detected { &[][..] } else { threads };
        let (kernel, kernel_output) =
            evaluate_threaded(&builder, sets, charges, repeats, comm, tally)?;
        assert_eq!(kernel.p2p_kernel(), choice);
        if choice == detected {
            assert_eq!(
                output_bits(&kernel_output),
                output_bits(&output),
                "Auto and {choice} differ"
            );
        }
        match choice {
            P2pChoice::Reference => reference = Some(kernel_output),
            _ => isas.push((choice, kernel_output)),
        }
    }
    let reference = reference.expect("`p2p_choices` holds Reference");
    let tolerance = kernel_tolerance::<T>();
    let mut differences = Vec::new();
    for (choice, kernel_output) in &isas {
        let potential = difference(&kernel_output.potential, &reference.potential, comm);
        let gradient = match (&kernel_output.gradient, &reference.gradient) {
            (Some(g), Some(r)) => difference(g.as_flattened(), r.as_flattened(), comm),
            _ => 0.0,
        };
        assert!(
            potential < tolerance && gradient < tolerance,
            "{choice}: relative L2 difference from Reference {potential:e} (φ), {gradient:e} \
             (∇φ), tolerance {tolerance:e}"
        );
        differences.push(match kernel_output.gradient {
            Some(_) => format!("{choice} {potential:.1e} (φ), {gradient:.1e} (∇φ)"),
            None => format!("{choice} {potential:.1e} (φ)"),
        });
    }
    let names: Vec<String> = isas.iter().map(|(c, _)| c.to_string()).collect();
    eprintln!(
        "rank {}: P2P kernels auto ({detected}), reference, {}, each bit for bit at 1 and \
         {threads:?} threads; relative L2 difference from reference: {}",
        comm.rank(),
        names.join(", "),
        differences.join("; ")
    );
    Some((fmm, output))
}

/// Evaluates `charges` with `fmm`, built with `n` threads, and checks its threading
/// report, the capacity of every per-thread scratch set before and after, and the output
/// bit for bit against `reference`. Returns the output.
fn check_threaded<T: Stored + SimdScalar + Equivalence + Default>(
    fmm: &mut Fmm<'_, T>,
    charges: &[T],
    reference: &[u64],
    n: usize,
) -> Output<T> {
    let report = fmm.threading();
    assert_eq!(report.threads, n, "{report}");
    assert!(report.mpi >= Threading::Funneled, "{report}");
    assert_eq!(fmm.operator().threads(), n);
    let capacities = fmm.operator().scratch_capacities();
    assert_eq!(
        capacities,
        vec![fmm.max_leaf_points(); n],
        "one scratch set per thread"
    );
    let output = fmm.evaluate(charges).expect("the threaded FMM evaluates");
    assert_eq!(
        fmm.operator().scratch_capacities(),
        capacities,
        "{n} threads: a scratch set reallocated"
    );
    let bits = output_bits(&output);
    assert_eq!(bits.len(), reference.len());
    let differing = bits.iter().zip(reference).filter(|(a, b)| a != b).count();
    assert_eq!(
        differing,
        0,
        "{n} threads: {differing} of {} values differ from one thread",
        bits.len()
    );
    output
}
