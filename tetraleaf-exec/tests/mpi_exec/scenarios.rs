//! The scenarios of `Fmm` (T9) and its threads (T10): the uniform cube under every strategy,
//! distinct and nested point sets, gradients, the uniform tree, a single leaf, no targets on a
//! rank, the input errors, f32 against f64, repeatability, reusable outputs, ownership, and threads
//! under every strategy and precision.

use super::*;

/// Uniform cube, sources equal to targets, p ∈ {2, 4, 6, 8}, every strategy (module
/// documentation).
pub fn uniform_cube_strategies(comm: &SimpleCommunicator, tally: &Tally) {
    let mut rng = SplitMix64::new(0x7893);
    let points = unit_cube_points(&mut rng, 2000);
    let charges = random_charges(&mut rng, points.len());
    let (sources, local_charges) = (share(&points, comm), share(&charges, comm));
    let (phi, _) = exact(&points, &charges, &sources);
    let strategies = [
        M2lStrategy::Dense,
        M2lStrategy::Classes,
        M2lStrategy::Rotation,
    ];
    let ps = [2, 4, 6, 8];
    let mut errors = [[0.0f64; 4]; 3];
    for (k, &p) in ps.iter().enumerate() {
        let mut outputs: Vec<Vec<f64>> = Vec::new();
        for (s, &strategy) in strategies.iter().enumerate() {
            // The near rule off: the strategies compared on M2L alone (Phase 6 T11).
            let builder = FmmBuilder::<f64>::new(p)
                .strategy(strategy)
                .near_rule(NearRuleChoice::Off);
            let sets = (&sources[..], &sources[..]);
            let Some((fmm, output)) =
                evaluate_threaded(&builder, sets, &local_charges, &THREADS, comm, tally)
            else {
                return;
            };
            assert_eq!(fmm.strategy(), strategy);
            errors[s][k] = relative_l2(&output.potential, &phi, comm);
            outputs.push(output.potential);
        }
        for s in 1..strategies.len() {
            let difference = relative_l2(&outputs[s], &outputs[0], comm);
            assert!(
                difference < 1e-12,
                "p = {p}: {:?} differs from Dense by {difference:e} (relative L2)",
                strategies[s]
            );
        }
    }
    for (s, strategy) in strategies.iter().enumerate() {
        eprintln!(
            "rank {}: uniform cube, N = {}, {strategy:?}: relative L2 error of φ at p = \
             {ps:?}: {}",
            comm.rank(),
            points.len(),
            errors[s].map(|e| format!("{e:.3e}")).join(", ")
        );
        assert!(
            errors[s].windows(2).all(|e| e[1] < e[0]),
            "{strategy:?}: the error does not decrease with p: {:?}",
            errors[s]
        );
        assert!(
            errors[s][3] < 1e-4,
            "{strategy:?}: p = 8: {:e}",
            errors[s][3]
        );
    }
}

/// Sources and targets disjoint, and sources a subset of the targets (module
/// documentation). Tolerance 1e-3, ten times the p = 6 error of the strategy scenario:
/// a smoke check of the permutations, which a wrong order fails by O(1).
pub fn distinct_and_nested(comm: &SimpleCommunicator, tally: &Tally) {
    let mut rng = SplitMix64::new(0x7894);
    let sources = unit_cube_points(&mut rng, 1500);
    let charges = random_charges(&mut rng, sources.len());
    let others = unit_cube_points(&mut rng, 1000);
    // The sources in the middle of the targets, so their positions shift.
    let nested: Vec<[f64; 3]> = others[..500]
        .iter()
        .chain(&sources)
        .chain(&others[500..])
        .copied()
        .collect();
    let (local_sources, local_charges) = (share(&sources, comm), share(&charges, comm));
    for (name, targets) in [("disjoint", &others), ("nested", &nested)] {
        let local_targets = share(targets, comm);
        let builder = FmmBuilder::<f64>::new(6);
        let sets = (&local_sources[..], &local_targets[..]);
        let Some((fmm, output)) =
            evaluate_threaded(&builder, sets, &local_charges, &THREADS, comm, tally)
        else {
            return;
        };
        // Auto at f64 p = 6: Batched on every count of ranks per node (Phase 6 T11).
        let ranks = fmm.threading().ranks_per_node;
        assert_eq!(
            fmm.strategy(),
            M2lStrategy::Batched,
            "Auto at p = 6 on {ranks} ranks per node"
        );
        assert_eq!(
            (fmm.nsources(), fmm.ntargets()),
            (local_sources.len(), local_targets.len())
        );
        assert_eq!(output.potential.len(), local_targets.len());
        assert!(output.gradient.is_none());
        let (phi, _) = exact(&sources, &charges, &local_targets);
        let error = relative_l2(&output.potential, &phi, comm);
        eprintln!(
            "rank {}: {name}: {} sources, {} targets, p = 6: relative L2 error of φ {error:.3e}",
            comm.rank(),
            sources.len(),
            targets.len()
        );
        assert!(error < 1e-3, "{name}: {error:e}");
    }
}

/// Gradients against the `direct_sum` gradient (module documentation). Tolerance 1e-2,
/// the smoke tolerance of the batched-against-per-pair scenario.
pub fn gradients(comm: &SimpleCommunicator, tally: &Tally) {
    let mut rng = SplitMix64::new(0x7895);
    let points = unit_cube_points(&mut rng, 2000);
    let charges = random_charges(&mut rng, points.len());
    let (sources, local_charges) = (share(&points, comm), share(&charges, comm));
    let builder = FmmBuilder::<f64>::new(6).gradients(true);
    let sets = (&sources[..], &sources[..]);
    let Some((fmm, output)) =
        evaluate_every_kernel(&builder, sets, &local_charges, &THREADS, comm, tally)
    else {
        return;
    };
    assert!(fmm.gradients());
    let gradient = output.gradient.as_ref().expect("gradients requested");
    assert_eq!(gradient.len(), sources.len());
    let (phi, grad) = exact(&points, &charges, &sources);
    let potential_error = relative_l2(&output.potential, &phi, comm);
    let gradient_error = relative_l2_vectors(gradient, &grad, comm);
    eprintln!(
        "rank {}: gradients, N = {}, p = 6: relative L2 error {potential_error:.3e} (φ), \
         {gradient_error:.3e} (∇φ)",
        comm.rank(),
        points.len()
    );
    assert!(potential_error < 1e-3, "φ: {potential_error:e}");
    assert!(gradient_error < 1e-2, "∇φ: {gradient_error:e}");

    // The potentials do not depend on whether gradients are computed: bit for bit with
    // the reference P2P, which computes each term alike either way. The SIMD kernels
    // compute φ += q ρ with one fma without gradients, and t = q ρ, φ + t with them
    // (`tetraleaf_simd`, "The kernel"), so there the potentials agree to rounding, within
    // the tolerance of an ISA against the reference.
    let builder = FmmBuilder::<f64>::new(6);
    let Some((_, without)) =
        evaluate_threaded(&builder, sets, &local_charges, &THREADS, comm, tally)
    else {
        return;
    };
    let kernel_difference = difference(&without.potential, &output.potential, comm);
    assert!(
        kernel_difference < kernel_tolerance::<f64>(),
        "{kernel_difference:e}"
    );
    let mut reference = Vec::new();
    for gradients in [false, true] {
        let builder = builder
            .clone()
            .gradients(gradients)
            .p2p_kernel(P2pChoice::Reference);
        let Some((_, output)) = evaluate_threaded(&builder, sets, &local_charges, &[], comm, tally)
        else {
            return;
        };
        reference.push(output.potential);
    }
    assert_eq!(bits(&reference[0]), bits(&reference[1]), "Reference");
    eprintln!(
        "rank {}: gradients: φ with and without gradients bit for bit with the reference \
         P2P, relative L2 difference {kernel_difference:.1e} with {}",
        comm.rank(),
        P2pChoice::Auto.resolve().unwrap()
    );
}

/// A uniform level-3 tree: no W or X list (module documentation).
pub fn uniform_tree(comm: &SimpleCommunicator, tally: &Tally) {
    let mut rng = SplitMix64::new(0x7896);
    // Four points in every level-3 box of the unit cube, away from its faces.
    let points: Vec<[f64; 3]> = (0..512)
        .flat_map(|b: usize| {
            let index = [b >> 6, (b >> 3) & 7, b & 7];
            (0..4)
                .map(|_| core::array::from_fn(|k| (index[k] as f64 + rng.range(0.05, 0.95)) / 8.0))
                .collect::<Vec<[f64; 3]>>()
        })
        .collect();
    let charges = random_charges(&mut rng, points.len());
    let (sources, local_charges) = (share(&points, comm), share(&charges, comm));
    let builder = FmmBuilder::<f64>::new(4)
        .max_level(3)
        .max_points_per_leaf(1)
        .empty_boxes(false)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
    let sets = (&sources[..], &sources[..]);
    let Some((fmm, output)) =
        evaluate_threaded(&builder, sets, &local_charges, &THREADS, comm, tally)
    else {
        return;
    };
    assert_eq!(fmm.nlevels(), 4);
    let leaves = fmm.plan().index().leaves();
    assert!(
        (0..fmm.nleaves()).all(|j| leaves.level(j) == 3),
        "every leaf lies on level 3"
    );
    assert_eq!(global_sum(fmm.nleaves(), comm), 512);
    let sizes = fmm.list_sizes();
    let (w, x) = (global_sum(sizes.w, comm), global_sum(sizes.x, comm));
    assert_eq!((w, x), (0, 0), "W and X lists of a uniform tree");
    assert!(global_sum(sizes.v, comm) > 0 && global_sum(sizes.u, comm) > 0);
    let (phi, _) = exact(&points, &charges, &sources);
    let error = relative_l2(&output.potential, &phi, comm);
    eprintln!(
        "rank {}: uniform level-3 tree, N = {}, p = 4: {} V and {} U pairs; relative L2 \
         error of φ {error:.3e}",
        comm.rank(),
        points.len(),
        global_sum(sizes.v, comm),
        global_sum(sizes.u, comm)
    );
    assert!(error < 1e-2, "{error:e}");
}

/// The root as the only leaf: P2P alone (module documentation). Error measure: relative
/// L2 against the direct sum, 1e-14.
pub fn single_leaf(comm: &SimpleCommunicator, tally: &Tally) {
    let mut rng = SplitMix64::new(0x7897);
    let points = unit_cube_points(&mut rng, 200);
    let charges = random_charges(&mut rng, points.len());
    let (sources, local_charges) = (share(&points, comm), share(&charges, comm));
    let builder = FmmBuilder::<f64>::new(3).max_level(0).gradients(true);
    let sets = (&sources[..], &sources[..]);
    let (fmm, output) =
        evaluate_every_kernel(&builder, sets, &local_charges, &THREADS, comm, tally)
            .expect("the FMM builds");
    // One block, the root: one rank owns the leaf and every point, the others none (O4).
    assert_eq!(fmm.nlevels(), 1);
    assert_eq!(global_sum(fmm.nleaves(), comm), 1);
    if fmm.nleaves() == 1 {
        assert_eq!(fmm.owned_points(), (points.len(), points.len()));
    }
    let (phi, grad) = exact(&points, &charges, &sources);
    let potential_error = relative_l2(&output.potential, &phi, comm);
    let gradient_error = relative_l2_vectors(output.gradient.as_ref().unwrap(), &grad, comm);
    eprintln!(
        "rank {}: single leaf, N = {}: {} leaf here; relative L2 error {potential_error:.3e} \
         (φ), {gradient_error:.3e} (∇φ)",
        comm.rank(),
        points.len(),
        fmm.nleaves()
    );
    assert!(potential_error < 1e-14, "φ: {potential_error:e}");
    assert!(gradient_error < 1e-14, "∇φ: {gradient_error:e}");
}

/// Rank 0 has no targets (module documentation).
pub fn no_targets_on_this_rank(comm: &SimpleCommunicator, tally: &Tally) {
    let mut rng = SplitMix64::new(0x7898);
    let points = unit_cube_points(&mut rng, 500);
    let charges = random_charges(&mut rng, points.len());
    let targets = unit_cube_points(&mut rng, 300);
    let (sources, local_charges) = (share(&points, comm), share(&charges, comm));
    let local_targets = if comm.rank() == 0 {
        Vec::new()
    } else {
        share(&targets, comm)
    };
    let builder = FmmBuilder::<f64>::new(4).gradients(true);
    let sets = (&sources[..], &local_targets[..]);
    let Some((fmm, output)) =
        evaluate_every_kernel(&builder, sets, &local_charges, &THREADS, comm, tally)
    else {
        return;
    };
    assert_eq!(output.potential.len(), local_targets.len());
    assert_eq!(output.gradient.as_ref().unwrap().len(), local_targets.len());
    if comm.rank() == 0 {
        assert_eq!(fmm.ntargets(), 0);
    }
    // On one rank no leaf holds a target; on several, rank 0 owns the targets other ranks
    // passed in its leaves.
    if comm.size() == 1 {
        assert!(fmm.target_counts().iter().all(|&n| n == 0));
    }
    assert_eq!(
        global_sum(fmm.owned_points().1, comm),
        global_sum(local_targets.len(), comm)
    );
    eprintln!(
        "rank {}: no targets on rank 0: {} targets here",
        comm.rank(),
        output.potential.len()
    );
}

/// Every input error gives its `FmmError`, agreed on every rank (module documentation).
pub fn input_errors(comm: &SimpleCommunicator) {
    let (rank, last) = (comm.rank(), comm.size() - 1);
    let mut rng = SplitMix64::new(0x7899);
    // Rank 0 needs at least 4 points (its point 3 is moved outside the domain below):
    // 400 up to 100 ranks, 4 per rank beyond (a round-robin share gives rank 0 the most).
    let npoints = 400.max(4 * comm.size() as usize);
    let points = share(&unit_cube_points(&mut rng, npoints), comm);
    let unit = PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);

    // A supplied domain that is not a cube: the same on every rank.
    let builder =
        FmmBuilder::<f64>::new(4).domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 2.0]));
    let error = builder.build(&points, &points, comm).err();
    assert!(
        matches!(
            error,
            Some(FmmError::InvalidDomain(GeometryError::NotCubic { .. }))
        ),
        "{error:?}"
    );

    // A source of rank 0 outside the supplied domain.
    let mut outside = points.clone();
    if rank == 0 {
        outside[3] = [1.5, 0.5, 0.5];
    }
    let builder = FmmBuilder::<f64>::new(4).domain(unit);
    let error = builder.build(&outside, &points, comm).err();
    match (rank, &error) {
        (
            0,
            Some(FmmError::PointOutsideDomain {
                set, index, point, ..
            }),
        ) => {
            assert_eq!(
                (*set, *index, *point),
                (PointSet::Sources, 3, [1.5, 0.5, 0.5])
            );
        }
        (r, Some(FmmError::OtherRank)) if r != 0 => {}
        _ => panic!("rank {rank}: point outside the domain: {error:?}"),
    }

    // A target of the last rank that is not finite.
    let mut non_finite = points.clone();
    if rank == last {
        non_finite[0] = [0.5, f64::NAN, 0.5];
    }
    let error = FmmBuilder::<f64>::new(4)
        .build(&points, &non_finite, comm)
        .err();
    match (rank, &error) {
        (r, Some(FmmError::NonFinitePoint { set, index, .. })) if r == last => {
            assert_eq!((*set, *index), (PointSet::Targets, 0));
        }
        (r, Some(FmmError::OtherRank)) if r != last => {}
        _ => panic!("rank {rank}: non-finite point: {error:?}"),
    }

    // Settings out of range.
    for (builder, expected) in [
        (
            FmmBuilder::<f64>::new(21),
            SettingsError::DegreeTooLarge { p: 21 },
        ),
        // The plane-wave quadratures end at the same degree (Phase 6 T13).
        (
            FmmBuilder::<f64>::new(21).strategy(M2lStrategy::PlaneWave),
            SettingsError::DegreeTooLarge { p: 21 },
        ),
        (
            FmmBuilder::<f64>::new(4).max_level(17),
            SettingsError::MaxLevelTooDeep { max_level: 17 },
        ),
        (
            FmmBuilder::<f64>::new(4).max_points_per_leaf(0),
            SettingsError::ZeroPointsPerLeaf,
        ),
        (
            FmmBuilder::<f64>::new(4).threads(0),
            SettingsError::ZeroThreads,
        ),
        (
            FmmBuilder::<f64>::new(4).near_rule(NearRuleChoice::Crossovers { w: -1.0, x: 8.0 }),
            SettingsError::NearCrossover,
        ),
        (
            FmmBuilder::<f64>::new(4).near_rule(NearRuleChoice::Crossovers {
                w: 8.0,
                x: f64::NAN,
            }),
            SettingsError::NearCrossover,
        ),
    ] {
        let error = builder.build(&points, &points, comm).err();
        assert_eq!(error, Some(FmmError::InvalidSettings(expected)));
    }

    // A P2P kernel on an ISA this machine cannot run (NEON on x86_64, AVX2 and AVX-512
    // on aarch64 and on x86_64 CPUs without them). The check is local; `build` agrees it with every
    // other input error of step 1, so on mixed CPUs the ranks that can run the ISA
    // return `OtherRank`.
    let unavailable: Vec<Isa> = Isa::all().filter(|isa| !isa.is_available()).collect();
    assert!(!unavailable.is_empty(), "NEON and AVX2 exclude each other");
    for &isa in &unavailable {
        let builder = FmmBuilder::<f64>::new(4).p2p_kernel(P2pChoice::Isa(isa));
        let error = builder.build(&points, &points, comm).err();
        let expected = SettingsError::P2pIsaUnavailable { isa };
        assert_eq!(error, Some(FmmError::InvalidSettings(expected)), "{isa}");
    }

    // No points on any rank, and points that span no volume.
    let error = FmmBuilder::<f64>::new(4).build(&[], &[], comm).err();
    assert_eq!(error, Some(FmmError::NoPoints));
    let error = FmmBuilder::<f64>::new(4)
        .build(&[[0.5; 3]], &[[0.5; 3]], comm)
        .err();
    assert_eq!(error, Some(FmmError::DegenerateExtent { extent: 0.0 }));

    // A charge vector of the wrong length on rank 0.
    let Some(mut fmm) = built(
        FmmBuilder::<f64>::new(2).build(&points, &points, comm),
        comm,
    ) else {
        return;
    };
    let charges = vec![1.0; points.len() - usize::from(rank == 0)];
    // The same with the exchanges overlapped (Phase 5 T9): refused before any stage.
    for overlap in [false, true] {
        fmm.set_overlap(overlap);
        let error = fmm.evaluate(&charges).err();
        match (rank, &error) {
            (0, Some(FmmError::ChargesLength { expected, actual })) => {
                assert_eq!((*expected, *actual), (points.len(), points.len() - 1));
            }
            (r, Some(FmmError::OtherRank)) if r != 0 => {}
            _ => panic!("rank {rank}: wrong charge length, overlap {overlap}: {error:?}"),
        }
    }
    eprintln!(
        "rank {rank}: input errors as expected, the P2P kernel on {} among them",
        unavailable
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    );
}

/// f32 at p = 6 against f64 (module documentation). The f64 run and the oracle use the
/// f32 charges, so only the arithmetic differs. Tolerances: the f32 output within 1e-5
/// of the f64 output (relative L2, about 100 ε₃₂), and its error against the direct sum
/// within 1e-5 of the f64 error.
pub fn f32_against_f64(comm: &SimpleCommunicator, tally: &Tally) {
    let mut rng = SplitMix64::new(0x789a);
    let points = unit_cube_points(&mut rng, 2000);
    let charges32: Vec<f32> = random_charges(&mut rng, points.len())
        .iter()
        .map(|&q| q as f32)
        .collect();
    let charges: Vec<f64> = charges32.iter().map(|&q| f64::from(q)).collect();
    let sources = share(&points, comm);
    let (local32, local64) = (share(&charges32, comm), share(&charges, comm));
    let sets = (&sources[..], &sources[..]);
    let builder = FmmBuilder::<f32>::new(6).gradients(true);
    let Some((_, output32)) =
        evaluate_every_kernel(&builder, sets, &local32, &THREADS, comm, tally)
    else {
        return;
    };
    let builder = FmmBuilder::<f64>::new(6).gradients(true);
    let Some((_, output64)) =
        evaluate_every_kernel(&builder, sets, &local64, &THREADS, comm, tally)
    else {
        return;
    };
    let (phi, _) = exact(&points, &charges, &sources);
    let difference = relative_l2(&output32.potential, &output64.potential, comm);
    let gradient_difference = relative_l2_vectors(
        output32.gradient.as_ref().unwrap(),
        output64.gradient.as_ref().unwrap(),
        comm,
    );
    let (error32, error64) = (
        relative_l2(&output32.potential, &phi, comm),
        relative_l2(&output64.potential, &phi, comm),
    );
    eprintln!(
        "rank {}: f32 against f64, N = {}, p = 6: relative L2 difference {difference:.3e} (φ), \
         {gradient_difference:.3e} (∇φ); error of φ {error32:.3e} (f32), {error64:.3e} (f64)",
        comm.rank(),
        points.len()
    );
    assert!(difference < 1e-5, "φ: {difference:e}");
    assert!(gradient_difference < 1e-5, "∇φ: {gradient_difference:e}");
    assert!(
        (error32 - error64).abs() < 1e-5,
        "{error32:e} against {error64:e}"
    );
}

/// Two evaluations agree bit for bit, and a second charge vector gives the output of a
/// fresh build (module documentation).
pub fn repeatability(comm: &SimpleCommunicator) {
    let mut rng = SplitMix64::new(0x789b);
    let points = unit_cube_points(&mut rng, 1000);
    let first = random_charges(&mut rng, points.len());
    let second = random_charges(&mut rng, points.len());
    let sources = share(&points, comm);
    let (first, second) = (share(&first, comm), share(&second, comm));
    let builder = FmmBuilder::<f64>::new(4).gradients(true);
    let Some(mut fmm) = built(builder.build(&sources, &sources, comm), comm) else {
        return;
    };
    let a = fmm.evaluate(&first).unwrap();
    let b = fmm.evaluate(&first).unwrap();
    assert_eq!(output_bits(&a), output_bits(&b), "two evaluations differ");
    // Overlapped (Phase 5 T9), twice, between blocking evaluations.
    fmm.set_overlap(true);
    for round in ["first", "second"] {
        let c = fmm.evaluate(&first).unwrap();
        assert_eq!(
            output_bits(&c),
            output_bits(&a),
            "the {round} overlapped evaluation differs"
        );
    }
    fmm.set_overlap(false);
    let again = fmm.evaluate(&second).unwrap();
    let Some(mut fresh) = built(builder.build(&sources, &sources, comm), comm) else {
        return;
    };
    let reference = fresh.evaluate(&second).unwrap();
    assert_eq!(
        output_bits(&again),
        output_bits(&reference),
        "a second charge vector differs from a fresh build"
    );
    assert_ne!(output_bits(&a), output_bits(&again));

    // Threaded (C3.5): two evaluations, a serial one on the same `Fmm` in between and a
    // threaded one after it, and the second charge vector, each bit for bit.
    let Some(mut threaded) = built(
        builder.clone().threads(4).build(&sources, &sources, comm),
        comm,
    ) else {
        return;
    };
    for (name, serial, overlap) in [
        ("first threaded", false, false),
        ("second threaded", false, false),
        ("serial", true, false),
        ("threaded after serial", false, false),
        ("threaded, overlapped", false, true),
        ("serial, overlapped", true, true),
        ("threaded after overlapped", false, false),
    ] {
        threaded.set_serial(serial);
        threaded.set_overlap(overlap);
        assert_eq!(threaded.operator().threads(), if serial { 1 } else { 4 });
        let output = threaded.evaluate(&first).unwrap();
        assert_eq!(output_bits(&output), output_bits(&a), "{name} evaluation");
    }
    let output = threaded.evaluate(&second).unwrap();
    assert_eq!(
        output_bits(&output),
        output_bits(&again),
        "second charge vector"
    );
    eprintln!(
        "rank {}: repeatability: {} values bit for bit, serial and at 4 threads, blocking and \
         overlapped",
        comm.rank(),
        output_bits(&a).len()
    );
}

/// `Fmm::evaluate_into` (Phase 4S T9, decision 11; module documentation), in f64 and f32.
pub fn reusable_outputs(comm: &SimpleCommunicator) {
    reusable_outputs_in::<f64>(comm);
    reusable_outputs_in::<f32>(comm);
}

/// [`reusable_outputs`] in `T`: on the host at one and four threads and, if compiled in,
/// on CUDA with the output pass on the device and on the host; gradients off
/// and on.
fn reusable_outputs_in<T: Stored + SimdScalar + Equivalence + Default>(comm: &SimpleCommunicator) {
    let rank = comm.rank();
    let mut rng = SplitMix64::new(0x78a1);
    let points = share(&unit_cube_points(&mut rng, 800), comm);
    let charges: Vec<Vec<T>> = (0..3)
        .map(|_| {
            share(&random_charges(&mut rng, 800), comm)
                .iter()
                .map(|&q| T::from_f64(q))
                .collect()
        })
        .collect();
    let mut builds = vec![
        ("host, one thread", FmmBuilder::<T>::new(4).threads(1)),
        ("host, four threads", FmmBuilder::<T>::new(4).threads(4)),
    ];
    if comm.size() == 1 && Backend::Cuda.is_compiled() {
        let cuda = FmmBuilder::<T>::new(4).backend(Backend::Cuda);
        builds.push(("CUDA, device pass", cuda.clone()));
        builds.push(("CUDA, host pass", cuda.output_pass(OutputPass::Host)));
    }
    let mut checked = 0;
    for (name, builder) in builds {
        for gradients in [false, true] {
            let what = format!("{name}, gradients {gradients}");
            let builder = builder
                .clone()
                .gradients(gradients)
                .table_cache(TABLE_CACHE);
            let Some(mut fmm) = built(builder.build(&points, &points, comm), comm) else {
                return;
            };
            // Wrong lengths, and gradients present where there are none and absent where
            // there are: resized, not refused.
            let mut reused = Output {
                potential: vec![T::zero(); 3],
                gradient: (!gradients).then(|| vec![[T::zero(); 3]; 5]),
                timings: Default::default(),
            };
            let mut buffers = None;
            for (e, q) in charges.iter().enumerate() {
                // The second evaluation into the reused output overlaps the exchanges
                // (Phase 5 T9).
                fmm.set_overlap(e == 1);
                fmm.evaluate_into(q, &mut reused)
                    .expect("the FMM evaluates into the output");
                fmm.set_overlap(false);
                let fresh = fmm.evaluate(q).expect("the FMM evaluates");
                assert_eq!(
                    output_bits(&reused),
                    output_bits(&fresh),
                    "rank {rank}: {what}: evaluation {e} into a reused output differs from \
                     evaluate"
                );
                assert_eq!(reused.potential.len(), fmm.ntargets(), "{what}");
                assert_eq!(
                    reused.gradient.as_ref().map(Vec::len),
                    gradients.then_some(fmm.ntargets()),
                    "{what}: the gradients"
                );
                // From the second evaluation on, the buffers are reused, not reallocated.
                let pointers = (
                    reused.potential.as_ptr(),
                    reused.gradient.as_ref().map(|g| g.as_ptr()),
                );
                if e > 0 {
                    assert_eq!(Some(pointers), buffers, "{what}: the buffers moved");
                }
                buffers = Some(pointers);
                checked += 1;
            }
            // Charges of the wrong length on rank 0: `ChargesLength` there, `OtherRank`
            // on the others, as from `evaluate`; the output is left as it was.
            let before = output_bits(&reused);
            let mut wrong = charges[0].clone();
            if rank == 0 {
                wrong.push(T::zero());
            }
            let errors = [
                fmm.evaluate_into(&wrong, &mut reused).err(),
                fmm.evaluate(&wrong).err(),
            ];
            for error in errors {
                match (rank, error) {
                    (0, Some(FmmError::ChargesLength { expected, actual }))
                        if expected == points.len() && actual == points.len() + 1 => {}
                    (r, Some(FmmError::OtherRank)) if r != 0 => {}
                    (_, error) => panic!("rank {rank}: {what}: wrong charges gave {error:?}"),
                }
            }
            assert_eq!(output_bits(&reused), before, "{what}: the output changed");
        }
    }
    eprintln!(
        "rank {rank}: reusable outputs ({}): {checked} evaluations into a reused output bit \
         for bit `evaluate`, wrong sizes resized, wrong charges refused",
        if size_of::<T>() == 4 { "f32" } else { "f64" }
    );
}

/// The same points in two distributions that keep their order within every leaf, all on
/// rank 0 and in consecutive blocks by rank: equal outputs bit for bit (module
/// documentation).
pub fn ownership(comm: &SimpleCommunicator, tally: &Tally) {
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    let mut rng = SplitMix64::new(0x789c);
    let points = unit_cube_points(&mut rng, 600);
    let charges = random_charges(&mut rng, points.len());
    let builder = FmmBuilder::<f64>::new(4);
    let mut outputs = Vec::new();
    // On one rank the two are the same input: run it once.
    let distributions: &[&str] = if size == 1 {
        &["all on rank 0"]
    } else {
        &["all on rank 0", "blocks"]
    };
    for &name in distributions {
        let mine: Vec<usize> = (0..points.len())
            .filter(|&i| match name {
                "blocks" => i * size / points.len() == rank,
                _ => rank == 0,
            })
            .collect();
        let local: Vec<[f64; 3]> = mine.iter().map(|&i| points[i]).collect();
        let local_charges: Vec<f64> = mine.iter().map(|&i| charges[i]).collect();
        let (_, output) = evaluate_threaded(
            &builder,
            (&local, &local),
            &local_charges,
            &THREADS,
            comm,
            tally,
        )
        .expect("the FMM builds");
        let (phi, _) = exact(&points, &charges, &local);
        let error = relative_l2(&output.potential, &phi, comm);
        eprintln!(
            "rank {rank}: ownership: {name}, {} points here, relative L2 error of φ \
             {error:.3e} (p = 4)",
            local.len()
        );
        assert!(error < 1e-2, "{name}: {error:e}");
        // Every rank's output in the order of `points`: the union in rank order.
        outputs.push(union(&output.potential, comm).0);
    }
    if let [first, second] = &outputs[..] {
        assert_eq!(
            bits(first),
            bits(second),
            "all on rank 0 and in blocks: the outputs differ"
        );
        eprintln!(
            "rank {rank}: ownership: all on rank 0 and in blocks over {size} ranks: {} \
             values bit for bit",
            first.len()
        );
    }
}

/// An adaptive tree with W and X lists, in f32 and f64, every strategy, gradients off
/// and on, at 1, 2, 4 and 8 threads, bit for bit (module documentation).
pub fn threads_every_strategy(comm: &SimpleCommunicator, tally: &Tally) {
    let mut rng = SplitMix64::new(0x789d);
    // A cloud over the unit cube and a dense blob near one corner: a graded tree.
    let mut points = unit_cube_points(&mut rng, 200);
    points.extend((0..200).map(|_| -> [f64; 3] { core::array::from_fn(|_| rng.range(0.02, 0.1)) }));
    let charges = random_charges(&mut rng, points.len());
    let (sources, charges64) = (share(&points, comm), share(&charges, comm));
    let charges32: Vec<f32> = charges64.iter().map(|&q| q as f32).collect();
    let configurations = threads_every_strategy_in::<f64>(&sources, &charges64, comm, tally)
        + threads_every_strategy_in::<f32>(&sources, &charges32, comm, tally);
    eprintln!(
        "rank {}: threads: {configurations} configurations (f32 and f64, Dense, Classes, \
         Rotation, gradients off and on) bit for bit at 1, 2, 4 and 8 threads",
        comm.rank()
    );
}

/// The configurations of `threads_every_strategy` in precision `T`; returns how many
/// ran.
fn threads_every_strategy_in<T: Stored + SimdScalar + Equivalence + Default>(
    sources: &[[f64; 3]],
    charges: &[T],
    comm: &SimpleCommunicator,
    tally: &Tally,
) -> usize {
    let mut configurations = 0;
    for strategy in [
        M2lStrategy::Dense,
        M2lStrategy::Classes,
        M2lStrategy::Rotation,
    ] {
        for gradients in [false, true] {
            // The empty-box rule off (its default since Helmholtz CH4.0g): this tree's W lists
            // name empty boxes only, and the scenario exists for its W and X lists.
            let builder = FmmBuilder::<T>::new(3)
                .strategy(strategy)
                .gradients(gradients)
                .max_points_per_leaf(8)
                .empty_boxes(false);
            // Every P2P kernel with Dense; the strategies do not touch P2P.
            let evaluate = if strategy == M2lStrategy::Dense {
                evaluate_every_kernel
            } else {
                evaluate_threaded
            };
            let Some((fmm, output)) =
                evaluate(&builder, (sources, sources), charges, &THREADS, comm, tally)
            else {
                return configurations;
            };
            let sizes = fmm.list_sizes();
            let (w, x) = (global_sum(sizes.w, comm), global_sum(sizes.x, comm));
            assert!(w > 0 && x > 0, "W and X lists: {w}, {x}");
            assert_eq!(output.gradient.is_some(), gradients);
            configurations += 1;
        }
    }
    configurations
}
