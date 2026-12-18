//! The scenarios of several ranks (Phase 5 T6, Phase 5S T7, T8s): input distributions, the
//! work-weighted cut, multipole routing and the tiny problem.

use super::*;

/// A seeded hash of `i`, for the random share of [`distribute`] (SplitMix64's finaliser).
fn hash(seed: u64, i: usize) -> u64 {
    let mut z = seed ^ (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The input distributions of docs/phase5/README.md ("Workloads") and design §10.2, each
/// derived locally on every rank.
const DISTRIBUTIONS: [&str; 4] = ["all on rank 0", "random share", "one empty rank", "owners"];

/// The positions in `points` this rank passes under the distribution `name`
/// ([`DISTRIBUTIONS`]): every point on rank 0; point i on rank `hash(seed, i) % P`; that
/// share with the last rank's points given to rank 0; or every point on the rank that owns
/// its leaf, by the octree of an `Fmm` of `builder` with every point on rank 0, as a source
/// and as a target (the partition does not depend on the input: the first cut weighs the
/// keys, Phase 5 T4, the second the work of the points per leaf, Phase 5S T7, so this is
/// the FMM's own).
fn distribute<T: Stored + SimdScalar + Equivalence + Default>(
    name: &str,
    points: &[[f64; 3]],
    (domain, builder): (&Domain, &FmmBuilder<T>),
    comm: &SimpleCommunicator,
) -> Vec<usize> {
    let (rank, size) = (comm.rank() as usize, comm.size());
    let share = |i: usize| (hash(0x5eed, i) % size as u64) as usize;
    match name {
        "all on rank 0" => (0..points.len()).filter(|_| rank == 0).collect(),
        "random share" => (0..points.len()).filter(|&i| share(i) == rank).collect(),
        "one empty rank" => (0..points.len())
            .filter(|&i| {
                let owner = share(i);
                (if owner == size as usize - 1 { 0 } else { owner }) == rank
            })
            .collect(),
        "owners" => {
            let keys: Vec<MortonKey> = points
                .iter()
                .map(|&x| {
                    morton::from_physical_point(x, &domain.physical_box(), DEEPEST_LEVEL as usize)
                })
                .collect();
            let mine: &[[f64; 3]] = if rank == 0 { points } else { &[] };
            let fmm = builder
                .build(mine, mine, comm)
                .expect("the FMM of every point on rank 0 builds");
            (0..points.len())
                .filter(|&i| fmm.octree().owner_rank(keys[i]).expect("a valid key") == rank)
                .collect()
        }
        _ => unreachable!("{name} is not a distribution"),
    }
}

/// The work-weighted cut (Phase 5S T7): the second cut off and on, bit for bit, the points
/// it moves and the work by kind against one rank (module documentation).
pub fn work_weighted_cut(comm: &SimpleCommunicator, tally: &Tally) {
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    if size == 1 {
        eprintln!(
            "rank 0: work-weighted cut: one rank, nothing to cut (every other scenario builds \
             with it on)"
        );
        return;
    }
    let mut rng = SplitMix64::new(0x78b7);
    // A uniform cloud and a dense blob whose leaves, capped at level 5, hold hundreds of
    // points: the blob's work per point (P2P) is many times the cloud's.
    let mut points = unit_cube_points(&mut rng, 1500);
    points
        .extend((0..1500).map(|_| -> [f64; 3] { core::array::from_fn(|_| rng.range(0.3, 0.33)) }));
    let charges = random_charges(&mut rng, points.len());
    let (local, local_charges) = (share(&points, comm), share(&charges, comm));
    let builder = FmmBuilder::<f64>::new(5)
        .strategy(M2lStrategy::Rotation)
        .max_level(5)
        .max_points_per_leaf(16);

    // Without and with the near rule (Phase 6 T12): with the rule the cut weighs the
    // converted plan, and a recut builds the plan with the rule again for the new owners.
    for rule in [NearRuleChoice::Off, NearRuleChoice::CostModel] {
        let builder = builder.clone().near_rule(rule);
        // The work by kind of the one-rank FMM over every point.
        let one = SimpleCommunicator::self_comm();
        let reference = builder
            .clone()
            .build(&points, &points, &one)
            .expect("the one-rank FMM builds")
            .kind_counts();

        let mut outputs = Vec::new();
        let mut owned = Vec::new();
        let mut balance = Vec::new();
        let mut converted = Vec::new();
        for on in [false, true] {
            let (fmm, output) = evaluate_threaded(
                &builder.clone().work_cut(on),
                (&local, &local),
                &local_charges,
                &[],
                comm,
                tally,
            )
            .expect("the FMM builds");
            assert_eq!(fmm.work_cut(), on, "rank {rank}: work_cut");
            // The blob gains far more than the 2 % the second cut needs to move blocks.
            assert_eq!(fmm.recut(), on, "rank {rank}: recut");
            let counts = fmm.kind_counts();
            // The levels' counts (Helmholtz CHA.7d1) are the rank's by level: they sum to
            // the blocks' and the rest's kind by kind (M2L in V pairs under Rotation).
            let levels = fmm.level_counts();
            let by_level = levels
                .iter()
                .fold(KindCounts::default(), |sum, level| sum.sum(&level.kinds));
            let same = global_sum(usize::from(by_level != counts), comm) == 0;
            assert!(
                same,
                "rank {rank}: {rule}, cut {on}: the levels' counts against the blocks' on some \
                 rank: {by_level:?} against {counts:?}"
            );
            for (kind, count) in counts.iter() {
                let mut total = 0u64;
                comm.all_reduce_into(&count, &mut total, SystemOperation::sum());
                let one_rank = reference.get(kind);
                match kind {
                    OperatorKind::M2l | OperatorKind::P2l | OperatorKind::L2l => assert!(
                        total >= one_rank,
                        "rank {rank}: {rule}, cut {on}: {kind} over the ranks {total} < \
                         {one_rank}"
                    ),
                    _ => assert_eq!(
                        total, one_rank,
                        "rank {rank}: {rule}, cut {on}: {kind} over the ranks against one rank"
                    ),
                }
            }
            let pairs = fmm.near_rule().pairs;
            converted.push(global_sum(pairs.w_converted + pairs.x_converted, comm));
            let cost = fmm.cost_model().cost(&counts);
            let costs = union(&[cost], comm).0;
            let mean = costs.iter().sum::<f64>() / size as f64;
            balance.push(costs.iter().copied().fold(0.0f64, f64::max) / mean);
            owned.push(fmm.owned_points());
            outputs.push(output_bits(&output));
        }
        assert_eq!(
            outputs[0], outputs[1],
            "rank {rank}: {rule}: the second cut changes the output"
        );
        assert_eq!(
            converted[0], converted[1],
            "rank {rank}: {rule}: the second cut changes the pairs converted"
        );
        assert_eq!(
            converted[0] > 0,
            rule != NearRuleChoice::Off,
            "rank {rank}: {rule}: pairs converted"
        );
        let moved = global_sum(usize::from(owned[0] != owned[1]), comm);
        assert!(
            moved > 0,
            "rank {rank}: {rule}: the second cut moves no point"
        );
        if rank == 0 {
            eprintln!(
                "rank 0: work-weighted cut on {size} rank(s), near rule {rule}: output bit for \
                 bit; points moved on {moved} rank(s); pairs converted {}; modelled cost \
                 max/mean {:.3} by points, {:.3} by cost",
                converted[0], balance[0], balance[1]
            );
        }
    }
}

/// Every input distribution of [`DISTRIBUTIONS`] on the uniform cube (f64 and f32) and on
/// the Plummer sphere (f64), p = 6 with gradients: each bit for bit its own one-rank
/// reference (`evaluate_threaded`), each within 100 u_T of the one-rank `Fmm` over the
/// points in their order, and the random share within it of every other distribution
/// (module documentation). On one rank every distribution is the same input, so the
/// scenario says so and stops.
pub fn input_distributions(comm: &SimpleCommunicator, tally: &Tally) {
    if comm.size() == 1 {
        eprintln!(
            "rank 0: input distributions: one rank, every distribution the same input (the \
             other scenarios run it)"
        );
        return;
    }
    let mut rng = SplitMix64::new(0x78a3);
    let cube = unit_cube_points(&mut rng, 1500);
    let plummer = plummer_points(&mut rng, 1500, [0.5; 3], 0.04);
    let charges = random_charges(&mut rng, 1500);
    let domain = Domain::new(&PhysicalBox::new([-0.5, -0.5, -0.5, 1.5, 1.5, 1.5])).unwrap();
    distributions_in::<f64>("cube", &cube, &charges, &domain, comm, tally);
    distributions_in::<f32>("cube", &cube, &charges, &domain, comm, tally);
    distributions_in::<f64>("plummer", &plummer, &charges, &domain, comm, tally);
}

/// [`input_distributions`] for one point set in precision `T`.
fn distributions_in<T: Stored + SimdScalar + Equivalence + Default>(
    workload: &str,
    points: &[[f64; 3]],
    charges: &[f64],
    domain: &Domain,
    comm: &SimpleCommunicator,
    tally: &Tally,
) {
    let rank = comm.rank();
    let precision = if size_of::<T>() == 4 { "f32" } else { "f64" };
    let charges: Vec<T> = charges.iter().map(|&q| T::from_f64(q)).collect();
    let leaf = 32;
    let builder = FmmBuilder::<T>::new(6)
        .gradients(true)
        .max_points_per_leaf(leaf)
        .domain(domain.physical_box());
    // The one-rank FMM over the points in their order, on rank 0, broadcast.
    let n = points.len();
    let (mut reference_phi, mut reference_grad) = (vec![T::zero(); n], vec![T::zero(); 3 * n]);
    if rank == 0 {
        let one = SimpleCommunicator::self_comm();
        let mut fmm = builder
            .clone()
            .build(points, points, &one)
            .expect("the one-rank FMM builds");
        let output = fmm.evaluate(&charges).expect("it evaluates");
        reference_phi.copy_from_slice(&output.potential);
        reference_grad.copy_from_slice(output.gradient.expect("gradients").as_flattened());
    }
    comm.process_at_rank(0)
        .broadcast_into(&mut reference_phi[..]);
    comm.process_at_rank(0)
        .broadcast_into(&mut reference_grad[..]);
    // Each distribution, as every point's output in the order of `points`.
    let mut outputs: Vec<(Vec<T>, Vec<T>)> = Vec::new();
    // u_T: 2⁻⁵³ in f64, 2⁻²⁴ in f32.
    let unit = if size_of::<T>() == 4 {
        2f64.powi(-24)
    } else {
        2f64.powi(-53)
    };
    let tolerance = 100.0 * unit;
    let mut report = Vec::new();
    for name in DISTRIBUTIONS {
        let mine = distribute(name, points, (domain, &builder), comm);
        let local: Vec<[f64; 3]> = mine.iter().map(|&i| points[i]).collect();
        let local_charges: Vec<T> = mine.iter().map(|&i| charges[i]).collect();
        let (fmm, output) =
            evaluate_threaded(&builder, (&local, &local), &local_charges, &[], comm, tally)
                .expect("the FMM builds");
        if name == "owners" {
            assert_eq!(
                fmm.owned_points(),
                (local.len(), local.len()),
                "rank {rank}: {workload}: the octree's partition moves no point"
            );
        }
        let empty = match name {
            "all on rank 0" => rank != 0,
            "one empty rank" => rank == comm.size() - 1,
            _ => false,
        };
        assert!(
            !empty || local.is_empty(),
            "rank {rank}: {name}: an empty rank"
        );
        // Every point's output in the order of `points`: scattered by position, summed.
        let mut phi = vec![0.0f64; n];
        let mut grad = vec![0.0f64; 3 * n];
        for (r, &i) in mine.iter().enumerate() {
            phi[i] = RealScalar::to_f64(output.potential[r]);
            for (c, &g) in output.gradient.as_ref().unwrap()[r].iter().enumerate() {
                grad[3 * i + c] = RealScalar::to_f64(g);
            }
        }
        let (mut all_phi, mut all_grad) = (vec![0.0f64; n], vec![0.0f64; 3 * n]);
        comm.all_reduce_into(&phi[..], &mut all_phi[..], SystemOperation::sum());
        comm.all_reduce_into(&grad[..], &mut all_grad[..], SystemOperation::sum());
        let as_t = |v: &[f64]| -> Vec<T> { v.iter().map(|&x| T::from_f64(x)).collect() };
        let (all_phi, all_grad) = (as_t(&all_phi), as_t(&all_grad));
        let [phi_l2, grad_l2, phi_max] = [
            local_difference(&all_phi, &reference_phi),
            local_difference(&all_grad, &reference_grad),
            relative_max(&all_phi, &reference_phi),
        ];
        report.push(format!(
            "{name} {phi_l2:.1e} / {grad_l2:.1e} (max φ {phi_max:.1e})"
        ));
        assert!(
            phi_l2 <= tolerance && grad_l2 <= tolerance,
            "rank {rank}: {workload}, {precision}, {name}: φ {phi_l2:e}, ∇φ {grad_l2:e} from \
             the one-rank FMM, tolerance 100 u_T = {tolerance:e}"
        );
        outputs.push((all_phi, all_grad));
    }
    // Between distributions: the random share against every other.
    let between: Vec<String> = (0..outputs.len())
        .filter(|&k| k != 1)
        .map(|k| {
            let phi = local_difference(&outputs[1].0, &outputs[k].0);
            let grad = local_difference(&outputs[1].1, &outputs[k].1);
            assert!(
                phi <= tolerance && grad <= tolerance,
                "rank {rank}: {workload}, {precision}: random share against {}: φ {phi:e}, \
                 ∇φ {grad:e}, tolerance {tolerance:e}",
                DISTRIBUTIONS[k]
            );
            format!("{} {phi:.1e} / {grad:.1e}", DISTRIBUTIONS[k])
        })
        .collect();
    eprintln!(
        "rank {rank}: input distributions, {workload}, {precision}, p = 6, {} ranks: each bit \
         for bit its one-rank reference; relative L2 φ / ∇φ from the one-rank FMM in point \
         order: {}; random share against {}; tolerance 100 u_T = {tolerance:.1e}",
        comm.size(),
        report.join(", "),
        between.join(", ")
    );
}

/// The relative max difference max |a − b| / max |b| over this rank's values.
fn relative_max<T: RealScalar>(a: &[T], b: &[T]) -> f64 {
    let (mut difference, mut size) = (0.0f64, 0.0f64);
    for (&x, &y) in a.iter().zip(b) {
        let (x, y) = (RealScalar::to_f64(x), RealScalar::to_f64(y));
        difference = difference.max((x - y).abs());
        size = size.max(y.abs());
    }
    difference / size.max(f64::MIN_POSITIVE)
}

/// **multipole routing** (Phase 5S T8s): the forwarding tree, narrow and default, against
/// the direct exchange, bit for bit (module docs).
pub fn multipole_routing(comm: &SimpleCommunicator, tally: &Tally) {
    let (rank, size) = (comm.rank(), comm.size());
    let mut rng = SplitMix64::new(0x7a5e);
    let points = plummer_points(&mut rng, 3000, [0.5, 0.5, 0.5], 0.1);
    let charges = random_charges(&mut rng, points.len());
    let (local, local_charges) = (share(&points, comm), share(&charges, comm));
    let builder = FmmBuilder::<f64>::new(5)
        .strategy(M2lStrategy::Rotation)
        .max_points_per_leaf(16);
    let mut outputs = Vec::new();
    let mut lines = Vec::new();
    for routing in [
        MultipoleRouting::Tree { fan_out: 2 },
        MultipoleRouting::default(),
        MultipoleRouting::Direct,
    ] {
        let builder = builder.clone().multipole_routing(routing);
        let (fmm, output) =
            evaluate_threaded(&builder, (&local, &local), &local_charges, &[], comm, tally)
                .expect("the FMM builds");
        assert_eq!(fmm.multipole_routing(), routing, "rank {rank}");
        let traffic = fmm.exchange_traffic();
        match routing {
            MultipoleRouting::Tree { fan_out } => assert!(
                traffic.multipole_fan_out <= fan_out,
                "rank {rank}: {routing:?} sends a box to {} ranks",
                traffic.multipole_fan_out
            ),
            MultipoleRouting::Direct => assert_eq!(traffic.multipole_forwarded, 0),
        }
        if routing == (MultipoleRouting::Tree { fan_out: 2 }) {
            check_shadow(
                (&local, &local),
                &[(&local_charges, &output)],
                &fmm,
                &[false, true],
                comm,
                tally,
            );
        }
        let sent: usize = traffic.multipoles.iter().map(|t| t.messages_sent).sum();
        let mut busiest = [0usize; 2];
        comm.all_reduce_into(
            &[sent, traffic.multipole_depth][..],
            &mut busiest[..],
            SystemOperation::max(),
        );
        let forwarded = global_sum(traffic.multipole_forwarded, comm);
        // From 4 ranks some box has three readers or more; at many ranks the 3,000 points
        // leave too few per rank for a box below R to (80 ranks on Kathleen: none).
        if routing == (MultipoleRouting::Tree { fan_out: 2 }) && (4..=8).contains(&size) {
            assert!(
                forwarded > 0,
                "rank {rank}: the narrow tree forwarded nothing"
            );
        }
        lines.push(format!(
            "{routing:?}: busiest sender {} messages, depth {}, {forwarded} chunks forwarded",
            busiest[0], busiest[1]
        ));
        outputs.push(output_bits(&output));
    }
    assert!(
        outputs.windows(2).all(|pair| pair[0] == pair[1]),
        "rank {rank}: the routings give different outputs"
    );
    if rank == 0 {
        for line in lines {
            eprintln!("rank 0: multipole routing on {size} ranks: {line}");
        }
    }
}

/// Three points on any number of ranks: one coarse block, the root, so every rank but its
/// owner has no leaf (O4, Phase 5 T4), on every rank count; P2P alone, against the direct
/// sum (module documentation).
pub fn tiny_problem(comm: &SimpleCommunicator, tally: &Tally) {
    let points = [[0.1, 0.2, 0.3], [0.7, 0.5, 0.9], [0.4, 0.8, 0.2]];
    let charges = [1.0, -0.5, 0.25];
    // Point i on rank i % P.
    let (sources, local_charges) = (share(&points, comm), share(&charges, comm));
    let builder = FmmBuilder::<f64>::new(3).gradients(true);
    let sets = (&sources[..], &sources[..]);
    let (fmm, output) = evaluate_threaded(&builder, sets, &local_charges, &[], comm, tally)
        .expect("the FMM builds");
    let with_leaves = global_sum(usize::from(fmm.nleaves() > 0), comm);
    assert_eq!((fmm.nlevels(), global_sum(fmm.nleaves(), comm)), (1, 1));
    assert_eq!(with_leaves, 1, "one rank holds the root");
    let (phi, grad) = exact(&points, &charges, &sources);
    let potential_error = relative_l2(&output.potential, &phi, comm);
    let gradient_error = relative_l2_vectors(output.gradient.as_ref().unwrap(), &grad, comm);
    eprintln!(
        "rank {}: tiny problem: 3 points on {} ranks, {with_leaves} rank with a leaf; \
         relative L2 error {potential_error:.1e} (φ), {gradient_error:.1e} (∇φ)",
        comm.rank(),
        comm.size()
    );
    assert!(potential_error < 1e-14 && gradient_error < 1e-14);
}
