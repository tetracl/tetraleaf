//! The plane-wave M2L's checks (Phase 6 T13; on the device Helmholtz CH7.5b), run by
//! `evaluate_threaded` once per scenario and precision.

use super::*;

/// The plane-wave M2L's checks (Phase 6 T13, C6.5), for the closing line: the checks per
/// precision (f32, f64), the largest ratio of an error against the direct sum under
/// `PlaneWave` to the scenario's own (φ and ∇φ) per precision, and the seconds.
pub static PLANE_CHECKS: std::sync::Mutex<([usize; 2], [f64; 2], f64)> =
    std::sync::Mutex::new(([0; 2], [0.0; 2], 0.0));

/// The device's merge and shift (Helmholtz CH7.5b) in [`check_plane_wave`], for the closing
/// line: the checks, the largest relative L2 difference of the output (φ, ∇φ) and of a
/// level's locals from the host's `PlaneWave`.
#[cfg(feature = "gpu")]
pub static PLANE_DEVICE_CHECKS: std::sync::Mutex<(usize, f64, f64)> =
    std::sync::Mutex::new((0, 0.0, 0.0));

/// The (scenario, value size) whose plane waves [`check_plane_wave`] checked.
static PLANE_SEEN: std::sync::Mutex<Vec<(&'static str, usize)>> = std::sync::Mutex::new(Vec::new());

/// At opt-level 0 (`cfg(tetraleaf_unoptimized)`; Helmholtz CHA.21), the longest evaluation
/// (the slowest rank's) on which [`check_plane_wave`] runs, in seconds: a scenario whose first
/// evaluation takes longer is checked by the optimised runs only (CI's and Kathleen's at
/// opt-level 1, release), so that the local debug run keeps its time.
pub const DEBUG_PLANE_BUDGET: f64 = 0.5;

/// The scenarios the opt-level-0 run left to the optimised runs ([`DEBUG_PLANE_BUDGET`]).
pub static PLANE_SKIPPED: std::sync::Mutex<Vec<&'static str>> = std::sync::Mutex::new(Vec::new());

/// The bound of [`check_plane_wave`] on an error against the direct sum under `PlaneWave`,
/// relative to the error of the scenario's exact M2L: the error budget of C6.5 (Phase 6
/// T13, docs/phase6/README.md, requirement 1 for an approximate operator; the quadrature
/// of each degree keeps the plane waves' error within 0.1× the M2L truncation,
/// `tetraleaf_tables::plane_wave::nodes_for_degree`).
const PLANE_ERROR_BOUND: f64 = 1.1;

/// The plane-wave M2L (Phase 6 T13, C6.5; `M2lStrategy::PlaneWave`) on the scenario, once
/// per scenario and precision (the first evaluation; `output` the scenario's at one
/// thread, of its own strategy): against the direct sum over every rank's sources at this
/// rank's targets, φ and ∇φ (relative L2 over all ranks), within [`PLANE_ERROR_BOUND`] of
/// the scenario's error and differing from its output by at most that error; two
/// evaluations bit for bit; a second build at the most threads of `threads`, overlapped,
/// bit for bit; the plane-wave kernels on the P2P kernel's ISA; on several ranks the
/// one-rank `Fmm` of `PlaneWave` over the union bit for bit (`check_one_rank`).
/// The split of the plane-wave M2L's merge and shift (Helmholtz CH6.2i): `Children` and
/// `Parents` named, at one thread (`fmm`), at the most threads overlapped (`threaded`) and at
/// four threads, each bit for bit the default's output `bits`; the default (`Auto`) never by
/// child at one thread and by child at four on some rank with V pairs (the level of 64 boxes
/// is one piece of the split by parents, at most a quarter of the threads); on several ranks
/// `Children` at two threads against the one-rank `Fmm`.
fn check_plane_wave_split<'a, T: Stored + SimdScalar + Equivalence + Default>(
    (plane, fmm, threaded): (&FmmBuilder<T>, &mut Fmm<'a, T>, &mut Fmm<'a, T>),
    (sources, targets): (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    bits: &[u64],
    comm: &SimpleCommunicator,
) {
    let scenario = *SCENARIO.lock().unwrap();
    let rank = comm.rank();
    assert_eq!(fmm.plane_wave_split(), PlaneWaveSplit::Auto);
    assert_eq!(
        fmm.plane_wave_by_child(),
        0,
        "rank {rank}: {scenario}: Auto at one thread splits by parents"
    );
    for split in [PlaneWaveSplit::Children, PlaneWaveSplit::Parents] {
        for (fmm, name) in [
            (&mut *fmm, "one thread"),
            (&mut *threaded, "the most threads"),
        ] {
            fmm.set_plane_wave_split(split);
            let before = fmm.plane_wave_by_child();
            let output = fmm.evaluate(charges).expect("the plane-wave FMM evaluates");
            assert!(
                output_bits(&output) == bits,
                "rank {rank}: {scenario}: PlaneWave split {split:?} at {name}"
            );
            let by_child = fmm.plane_wave_by_child() > before;
            let pairs = (0..fmm.plan().nlevels()).any(|l| !fmm.plan().level(l).v().is_empty());
            assert_eq!(
                by_child,
                split == PlaneWaveSplit::Children && pairs,
                "rank {rank}: {scenario}: {split:?} at {name}, split by child"
            );
            fmm.set_plane_wave_split(PlaneWaveSplit::Auto);
        }
    }
    let mut four = built(plane.clone().threads(4).build(sources, targets, comm), comm)
        .expect("the plane-wave FMM builds");
    let output = four
        .evaluate(charges)
        .expect("the plane-wave FMM evaluates");
    assert!(
        output_bits(&output) == bits,
        "rank {rank}: {scenario}: PlaneWave at four threads"
    );
    let v_pairs: usize = (0..four.plan().nlevels())
        .map(|l| four.plan().level(l).v().len())
        .sum();
    let local = [usize::from(four.plane_wave_by_child() > 0), v_pairs];
    let mut global = [0usize; 2];
    comm.all_reduce_into(&local[..], &mut global[..], SystemOperation::sum());
    assert!(
        global[1] == 0 || global[0] > 0,
        "rank {rank}: {scenario}: Auto at four threads split no level call by child \
         ({} V pairs over the ranks)",
        global[1]
    );
    if comm.size() > 1 {
        let children = plane
            .clone()
            .plane_wave_split(PlaneWaveSplit::Children)
            .threads(2);
        let mut fmm = built(children.clone().build(sources, targets, comm), comm)
            .expect("the plane-wave FMM builds");
        let output = fmm.evaluate(charges).expect("the plane-wave FMM evaluates");
        check_one_rank(
            &format!("{scenario}, PlaneWave by child"),
            &children,
            (sources, targets),
            charges,
            &output,
            comm,
        );
    }
}

pub fn check_plane_wave<T: Stored + SimdScalar + Equivalence + Default>(
    builder: &FmmBuilder<T>,
    (sources, targets): (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    (output, strategy, near): (&Output<T>, M2lStrategy, NearRuleChoice),
    threads: &[usize],
    comm: &SimpleCommunicator,
) {
    // The scenario's near pairs for every build here, so that only M2L differs (since
    // Phase 6 T11 the near rule is on by default, its crossovers from each strategy's
    // cost model).
    let builder = &builder.clone().near_rule(near);
    let scenario = *SCENARIO.lock().unwrap();
    {
        let key = (scenario, size_of::<T>());
        let mut seen = PLANE_SEEN.lock().unwrap();
        if seen.contains(&key) {
            return;
        }
        seen.push(key);
    }
    // At opt-level 0 a scenario whose evaluation takes longer than the budget is left to
    // the optimised runs (the time agreed, so every rank decides alike).
    let local = output.timings.total().as_secs_f64();
    let mut time = 0.0;
    comm.all_reduce_into(&local, &mut time, SystemOperation::max());
    if cfg!(tetraleaf_unoptimized) && time > DEBUG_PLANE_BUDGET {
        PLANE_SKIPPED.lock().unwrap().push(scenario);
        return;
    }
    let start = std::time::Instant::now();
    let rank = comm.rank();
    let (all_sources, _) = union_points(sources, comm);
    let (all_charges, _) = union(charges, comm);
    let all_charges: Vec<f64> = all_charges.iter().map(|&q| RealScalar::to_f64(q)).collect();
    let (phi, grad) = exact(&all_sources, &all_charges, targets);
    let errors = |output: &Output<T>| -> [f64; 2] {
        [
            relative_l2(&output.potential, &phi, comm),
            output
                .gradient
                .as_ref()
                .map_or(0.0, |g| relative_l2_vectors(g, &grad, comm)),
        ]
    };
    // Where the scenario resolved `PlaneWave` itself (`Auto`'s choice at f64 p ≥ 7 and f32
    // p ≥ 8 since Phase 6 T11), `Rotation` named is the exact M2L.
    let exact_build;
    let output = if strategy == M2lStrategy::PlaneWave {
        let mut exact = built(
            builder
                .clone()
                .strategy(M2lStrategy::Rotation)
                .threads(1)
                .build(sources, targets, comm),
            comm,
        )
        .expect("the exact FMM builds");
        exact_build = exact.evaluate(charges).expect("the exact FMM evaluates");
        &exact_build
    } else {
        output
    };
    let exact_m2l = errors(output);
    let plane = builder.clone().strategy(M2lStrategy::PlaneWave);
    let mut fmm = built(plane.clone().threads(1).build(sources, targets, comm), comm)
        .expect("the plane-wave FMM builds");
    assert_eq!(fmm.strategy(), M2lStrategy::PlaneWave);
    let isa = match fmm.p2p_kernel() {
        P2pChoice::Isa(isa) => isa,
        _ => Isa::Scalar,
    };
    assert_eq!(
        fmm.operator().wave_kernel().map(|kernel| kernel.isa()),
        Some(isa),
        "the plane-wave kernels run on the P2P ISA"
    );
    // The cost model counts M2L per box (Phase 6 T13): the boxes with a V row.
    assert_eq!(fmm.cost_model().m2l_unit(), M2lUnit::Boxes);
    let plan = fmm.plan();
    let v_boxes: usize = (0..plan.nlevels())
        .map(|l| {
            let v = plan.level(l).v();
            (0..v.nrows()).filter(|&t| !v.row(t).0.is_empty()).count()
        })
        .sum();
    assert_eq!(
        fmm.kind_counts().get(OperatorKind::M2l),
        v_boxes as u64,
        "PlaneWave counts M2L per box"
    );
    // The levels' counts (Helmholtz CHA.7d1): M2L in both units, level by level, agreed.
    let levels = fmm.level_counts();
    let mut differ = Vec::new();
    if levels.len() != plan.nlevels() {
        differ.push(format!(
            "{} levels, the plan's {}",
            levels.len(),
            plan.nlevels()
        ));
    }
    for (l, counts) in levels.iter().enumerate() {
        let v = plan.level(l).v();
        let rows = (0..v.nrows()).filter(|&t| !v.row(t).0.is_empty()).count();
        let pairs: usize = (0..v.nrows()).map(|t| v.row(t).0.len()).sum();
        let got = [counts.m2l(M2lUnit::Boxes), counts.m2l(M2lUnit::Pairs)];
        if got != [rows as u64, pairs as u64] {
            differ.push(format!(
                "level {l}: [boxes, pairs] {got:?}, the V rows' [{rows}, {pairs}]"
            ));
        }
    }
    let wrong = global_sum(usize::from(!differ.is_empty()), comm);
    assert!(
        wrong == 0,
        "rank {rank}: {scenario}: the levels' M2L counts on {wrong} rank(s): {differ:?}"
    );
    let waves = fmm.evaluate(charges).expect("the plane-wave FMM evaluates");
    let bits = output_bits(&waves);
    let again = fmm.evaluate(charges).expect("the plane-wave FMM evaluates");
    assert!(
        output_bits(&again) == bits,
        "rank {rank}: {scenario}: two plane-wave evaluations"
    );
    let with = errors(&waves);
    let change = [
        difference(&waves.potential, &output.potential, comm),
        match (&waves.gradient, &output.gradient) {
            (Some(a), Some(b)) => difference(a.as_flattened(), b.as_flattened(), comm),
            _ => 0.0,
        },
    ];
    // (No target on any rank leaves no error to compare.)
    for k in (0..2).filter(|&k| exact_m2l[k].is_finite()) {
        assert!(
            with[k] <= exact_m2l[k] * PLANE_ERROR_BOUND && change[k] <= exact_m2l[k],
            "rank {rank}: {scenario}, PlaneWave: error {:.3e} against {:.3e} with the exact              M2L, a change of {:.3e} ({})",
            with[k],
            exact_m2l[k],
            change[k],
            ["φ", "∇φ"][k]
        );
    }
    let most = threads.iter().copied().max().unwrap_or(1);
    let mut threaded = built(
        plane
            .clone()
            .threads(most)
            .overlap(true)
            .build(sources, targets, comm),
        comm,
    )
    .expect("the plane-wave FMM builds");
    let output_threaded = threaded.evaluate(charges).expect("the FMM evaluates");
    assert!(
        output_bits(&output_threaded) == bits,
        "rank {rank}: {scenario}: PlaneWave at {most} threads, overlapped"
    );
    check_plane_wave_split(
        (&plane, &mut fmm, &mut threaded),
        (sources, targets),
        charges,
        &bits,
        comm,
    );
    check_one_rank(
        &format!("{scenario}, PlaneWave"),
        &plane,
        (sources, targets),
        charges,
        &waves,
        comm,
    );
    // On a device with `DevicePlaneWave::Dense` it runs as `Dense` (the device path's dense
    // tables): the device `Fmm` under `PlaneWave` is the device `Fmm` under `Dense` bit for
    // bit.
    #[cfg(feature = "gpu")]
    for backend in device_backends() {
        let device = |strategy: M2lStrategy| {
            let mut fmm = built(
                builder
                    .clone()
                    .strategy(strategy)
                    .device_plane_wave(DevicePlaneWave::Dense)
                    .threads(1)
                    .backend(backend)
                    .build(sources, targets, comm),
                comm,
            )
            .expect("the device FMM builds");
            let name = fmm.device_report().map(|r| r.strategy_name());
            let output = fmm.evaluate(charges).expect("the device FMM evaluates");
            (name, output_bits(&output))
        };
        let (name, waves) = device(M2lStrategy::PlaneWave);
        assert_eq!(
            name.as_deref(),
            Some("PlaneWave, run as dense on the device"),
            "{backend}: the strategy"
        );
        let (_, dense) = device(M2lStrategy::Dense);
        assert!(
            waves == dense,
            "rank {rank}: {scenario}: PlaneWave on {backend} differs from Dense"
        );
        // Merge and shift on the device (Helmholtz CH7.5b): against the host's PlaneWave
        // within the FMM bounds, run to run, the budgets, three vectors, the transfers.
        let d =
            device_common::check_plane_waves(builder, (sources, targets), charges, backend, comm);
        let mut device_checks = PLANE_DEVICE_CHECKS.lock().unwrap();
        device_checks.0 += 1;
        device_checks.1 = device_checks.1.max(d.potential).max(d.gradient);
        device_checks.2 = device_checks.2.max(d.locals);
        drop(device_checks);
        // On several ranks, M2L alone on the device: the one-rank `Fmm` of the same
        // settings bit for bit (the other kinds' device kernels differ from rank count to
        // rank count by rounding, the host's do not).
        if comm.size() == 1 {
            continue;
        }
        let alone = builder
            .clone()
            .strategy(M2lStrategy::PlaneWave)
            .device_plane_wave(DevicePlaneWave::Kernels)
            .backend(backend)
            .host_fallback(
                OperatorKind::ALL
                    .into_iter()
                    .filter(|&kind| kind != OperatorKind::M2l),
            );
        let mut fmm = built(alone.clone().threads(1).build(sources, targets, comm), comm)
            .expect("the device FMM builds");
        assert_eq!(fmm.placement(OperatorKind::M2l), Placement::Device);
        let output = fmm.evaluate(charges).expect("the device FMM evaluates");
        check_one_rank(
            &format!("{scenario}, PlaneWave on {backend}, M2L alone on the device"),
            &alone,
            (sources, targets),
            charges,
            &output,
            comm,
        );
    }
    let precision = usize::from(size_of::<T>() == 8);
    let mut checks = PLANE_CHECKS.lock().unwrap();
    checks.0[precision] += 1;
    for k in 0..2 {
        if exact_m2l[k] > 0.0 && exact_m2l[k].is_finite() {
            checks.1[precision] = checks.1[precision].max(with[k] / exact_m2l[k]);
        }
    }
    checks.2 += start.elapsed().as_secs_f64();
}
