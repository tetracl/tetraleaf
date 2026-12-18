//! The scenarios on hand-built trees, without `Fmm`: **table order against the plan** and **batched
//! against per-pair** (the module docs in `main.rs`).

use super::*;

/// The dyadic domain of Phase 2, a = (−1.25, 0.5, 2) and w = 3: every centre, centre
/// difference and half-width on levels 0–16 is exact in f64.
fn dyadic_domain() -> Domain {
    Domain::new(&PhysicalBox::new([-1.25, 0.5, 2.0, 1.75, 3.5, 5.0])).unwrap()
}

/// The midpoint of `morton::physical_box(key)`, per axis.
fn midpoint(key: MortonKey, domain: &Domain) -> [f64; 3] {
    let c = morton::physical_box(key, &domain.physical_box()).coordinates();
    core::array::from_fn(|k| (c[k] + c[k + 3]) / 2.0)
}

/// Checks the octant of every pair of a parent–child view, rows and batches: `child`
/// and `parent` give the keys of an entry's child and parent.
fn check_octants<G: Copy + Into<usize>>(
    view: &GroupedCsr<G>,
    pair: impl Fn(usize, usize) -> (MortonKey, MortonKey),
) -> usize {
    for t in 0..view.nrows() {
        let (sources, groups) = view.row(t);
        for (&s, &o) in sources.iter().zip(groups) {
            let (child, parent) = pair(t, s as usize);
            assert_eq!(morton::child_index(child), o.into(), "row {t}");
            assert_eq!(morton::parent(child), Some(parent));
        }
    }
    let mut pairs = 0;
    for o in 0..view.ngroups() {
        let (targets, sources) = view.batch(o);
        for (&t, &s) in targets.iter().zip(sources) {
            let (child, parent) = pair(t as usize, s as usize);
            assert_eq!(morton::child_index(child), o, "octant batch {o}");
            assert_eq!(morton::parent(child), Some(parent));
            pairs += 1;
        }
    }
    pairs
}

/// The table order of `tetraleaf-tables` against the views of the plan (module
/// documentation). Error measure: exact equality (integers, and centre differences that
/// are exact in the dyadic domain).
pub fn table_order(comm: &SimpleCommunicator) {
    let domain = dyadic_domain();
    // One point at the centre of every level-3 box: a uniform level-3 tree.
    let points: Vec<[f64; 3]> = (0..512)
        .map(|j| {
            let index = [j >> 6, (j >> 3) & 7, j & 7];
            midpoint(morton::from_index_and_level(index, 3), &domain)
        })
        .collect();
    let octree = octree(&points, &domain, 3, 1, comm);
    let plan = Plan::new(&octree).expect("the plan builds");
    let index = plan.index();
    let mut counts = [0usize; 3];
    for level in 0..plan.nlevels() {
        let lists = plan.level(level);
        let r = radius(level, &domain);
        let v = lists.v();
        let check_pair = |t: usize, s: usize, d: usize| {
            let (target, source) = (index.key(level, t), index.key(level, s));
            let ((_, ti), (_, si)) = (morton::decode(target), morton::decode(source));
            let offset: [i64; 3] = core::array::from_fn(|k| ti[k] as i64 - si[k] as i64);
            assert_eq!(
                offset, V_LIST_DIRECTIONS[d],
                "level {level}, offset index {d}"
            );
            assert_eq!(m2l_offset_index(offset), Some(d));
            let (ct, cs) = (midpoint(target, &domain), midpoint(source, &domain));
            let shift: [f64; 3] = core::array::from_fn(|k| ct[k] - cs[k]);
            assert_eq!(shift, offset.map(|dk| 2.0 * r * dk as f64), "level {level}");
        };
        for t in 0..v.nrows() {
            let (sources, offsets) = v.row(t);
            for (&s, &d) in sources.iter().zip(offsets) {
                check_pair(t, s as usize, d as usize);
            }
        }
        for d in 0..v.ngroups() {
            let (targets, sources) = v.batch(d);
            for (&t, &s) in targets.iter().zip(sources) {
                check_pair(t as usize, s as usize, d);
                counts[0] += 1;
            }
        }
        for children in [lists.m2m_local(), lists.m2m_global()] {
            counts[1] += check_octants(children, |t, c| {
                (index.key(level + 1, c), index.key(level, t))
            });
        }
        counts[2] += check_octants(lists.l2l(), |t, p| {
            (index.key(level, t), index.key(level - 1, p))
        });
    }
    let mut total = [0usize; 3];
    comm.all_reduce_into(&counts[..], &mut total[..], SystemOperation::sum());
    eprintln!(
        "rank {}: table order: {} V pairs, {} M2M pairs, {} L2L pairs checked ({} in all)",
        comm.rank(),
        counts[0],
        counts[1],
        counts[2],
        total.iter().sum::<usize>()
    );
    assert!(
        total.iter().all(|&n| n > 0),
        "every view has pairs: {total:?}"
    );
}

/// The points of the adaptive scenario: a cloud over the whole domain and a dense blob
/// near one corner, so the tree is graded and has W and X lists.
fn adaptive_points(domain: &Domain) -> Vec<[f64; 3]> {
    let mut rng = SplitMix64::new(0x7891);
    let (a, w) = (domain.lower(), domain.side());
    let mut points: Vec<[f64; 3]> = (0..80)
        .map(|_| core::array::from_fn(|k| a[k] + w * rng.range(0.001, 0.999)))
        .collect();
    points.extend(
        (0..80).map(|_| -> [f64; 3] { core::array::from_fn(|k| a[k] + w * rng.range(0.03, 0.09)) }),
    );
    points
}

/// The points of `points` that lie in each local leaf of `index`, in point order.
fn points_by_leaf(points: &[[f64; 3]], index: &BoxIndex, domain: &Domain) -> Vec<Vec<usize>> {
    let mut leaves = vec![Vec::new(); index.leaves().nlocal()];
    for (j, &x) in points.iter().enumerate() {
        let fine = morton::from_physical_point(x, &domain.physical_box(), DEEPEST_LEVEL as usize);
        if let Some(leaf) = index.local_leaf_containing(fine) {
            leaves[leaf as usize].push(j);
        }
    }
    leaves
}

/// Runs the evaluator with `operator` on the points loaded by leaf, its overlapped stages
/// with `overlapped` (Phase 5 T9); returns the target output store, every local leaf
/// after another.
pub fn evaluate<Op: FmmOperator<Value = f64>>(
    plan: &Plan,
    comm: &SimpleCommunicator,
    (operator, overlapped): (Op, bool),
    domain: &Domain,
    (sources, charges, source_leaves): (&[[f64; 3]], &[f64], &[Vec<usize>]),
    (targets, target_leaves): (&[[f64; 3]], &[Vec<usize>]),
) -> Vec<f64> {
    let index = plan.index();
    let source_counts: Vec<usize> = source_leaves.iter().map(Vec::len).collect();
    let target_counts: Vec<usize> = target_leaves.iter().map(Vec::len).collect();
    let mut evaluator = Evaluator::new(plan, comm, operator, &source_counts, &target_counts)
        .expect("the evaluator builds");
    for (leaf, (in_sources, in_targets)) in source_leaves.iter().zip(target_leaves).enumerate() {
        let key = index.leaf_key(leaf);
        let chunk = evaluator.sources_mut(leaf);
        let n = in_sources.len();
        for (r, &j) in in_sources.iter().enumerate() {
            chunk[3 * r..3 * r + 3]
                .copy_from_slice(&leaf_coordinates::<f64>(sources[j], key, domain));
            chunk[3 * n + r] = charges[j];
        }
        let chunk = evaluator.target_input_mut(leaf);
        for (r, &j) in in_targets.iter().enumerate() {
            chunk[3 * r..3 * r + 3]
                .copy_from_slice(&leaf_coordinates::<f64>(targets[j], key, domain));
        }
    }
    if overlapped {
        evaluator.evaluate_overlapped();
    } else {
        evaluator.evaluate();
    }
    evaluator.target_output_store().as_slice().to_vec()
}

/// Runs the evaluator with a [`shadow::Shadow`] of `operator` (the host-data hook on) on
/// the points loaded by leaf, which only the shadow holds, its overlapped stages with
/// `overlapped` (Phase 5 T9); returns the shadow's target output, every local leaf after
/// another (Phase 5 T7).
fn evaluate_shadow(
    plan: &Plan,
    comm: &SimpleCommunicator,
    (operator, overlapped): (LaplaceOperator<f64>, bool),
    domain: &Domain,
    (sources, charges, source_leaves): (&[[f64; 3]], &[f64], &[Vec<usize>]),
    (targets, target_leaves): (&[[f64; 3]], &[Vec<usize>]),
) -> Vec<f64> {
    let index = plan.index();
    let source_counts: Vec<usize> = source_leaves.iter().map(Vec::len).collect();
    let target_counts: Vec<usize> = target_leaves.iter().map(Vec::len).collect();
    let shadow = shadow::Shadow::new(operator, Hook::On);
    let mut evaluator = Evaluator::new(plan, comm, shadow, &source_counts, &target_counts)
        .expect("the evaluator builds");
    let (mut points, mut leaf_charges, mut target_points) = (Vec::new(), Vec::new(), Vec::new());
    for (leaf, (in_sources, in_targets)) in source_leaves.iter().zip(target_leaves).enumerate() {
        let key = index.leaf_key(leaf);
        for &j in in_sources {
            points.extend(leaf_coordinates::<f64>(sources[j], key, domain));
            leaf_charges.push(charges[j]);
        }
        for &j in in_targets {
            target_points.extend(leaf_coordinates::<f64>(targets[j], key, domain));
        }
    }
    let counts = shadow::counts(evaluator.source_store());
    let shadow = evaluator.operator_mut();
    shadow.attach(plan, &counts, &target_counts);
    shadow.load_points(&points, &target_points);
    shadow.begin_evaluation(&leaf_charges);
    if overlapped {
        evaluator.evaluate_overlapped();
    } else {
        evaluator.evaluate();
    }
    assert!(
        evaluator
            .target_output_store()
            .as_slice()
            .iter()
            .all(|&v| v == 0.0),
        "the shadow writes the evaluator's target output"
    );
    evaluator.operator().target_output().as_slice().to_vec()
}

/// The batched operator against the per-pair adapter, and a smoke check against the
/// direct sum (module documentation).
pub fn batched_against_per_pair(comm: &SimpleCommunicator, tally: &Tally) {
    let domain = dyadic_domain();
    let sources = adaptive_points(&domain);
    let mut rng = SplitMix64::new(0x7892);
    let charges: Vec<f64> = sources.iter().map(|_| rng.range(-1.0, 1.0)).collect();
    // The targets: the sources (coincident pairs excluded) and a few other points.
    let mut targets = sources.clone();
    let (a, w) = (domain.lower(), domain.side());
    targets.extend(
        (0..20)
            .map(|_| -> [f64; 3] { core::array::from_fn(|k| a[k] + w * rng.range(0.001, 0.999)) }),
    );

    let octree = octree(&sources, &domain, 6, 4, comm);
    let plan = Plan::new(&octree).expect("the plan builds");
    let index = plan.index();
    let source_leaves = points_by_leaf(&sources, index, &domain);
    let target_leaves = points_by_leaf(&targets, index, &domain);

    // The tree must exercise every list.
    let local = [
        (0..plan.nlevels())
            .map(|l| plan.level(l).w().len())
            .sum::<usize>(),
        (0..plan.nlevels())
            .map(|l| plan.level(l).x().len())
            .sum::<usize>(),
        (0..plan.nlevels())
            .map(|l| plan.level(l).v().len())
            .sum::<usize>(),
    ];
    let mut lists = [0usize; 3];
    comm.all_reduce_into(&local[..], &mut lists[..], SystemOperation::sum());
    assert!(lists.iter().all(|&n| n > 0), "W, X and V pairs: {lists:?}");

    // The scratch must hold the largest source leaf of any rank.
    let local_max = source_leaves.iter().map(Vec::len).max().unwrap_or(0);
    let mut max_leaf_points = 0usize;
    comm.all_reduce_into(&local_max, &mut max_leaf_points, SystemOperation::max());

    // Dense named: `Auto` resolved to it here before Phase 6 T11 (now Batched, whose
    // kernel debug builds run slower; the strategies have their own scenarios).
    let p = 6;
    let op = LaplaceOperator::new(Tables::build(p, M2lStrategy::Dense), true, max_leaf_points);
    assert_eq!(
        op.p2p_kernel(),
        P2pChoice::Isa(Isa::detect()),
        "Auto by default"
    );
    let input = (&sources[..], &charges[..], &source_leaves[..]);
    for choice in p2p_choices() {
        let op = op
            .clone()
            .with_p2p(choice)
            .expect("an available P2P kernel");
        let batched = evaluate(
            &plan,
            comm,
            (op.clone(), false),
            &domain,
            input,
            (&targets, &target_leaves),
        );
        // The same operator with a pool: bit-identical to the serial operator (C3.5), with
        // the exchanges overlapped (Phase 5 T9).
        for n in THREADS {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .expect("the pool builds");
            let threaded = op.clone().with_pool(std::sync::Arc::new(pool));
            assert_eq!(threaded.threads(), n);
            let output = evaluate(
                &plan,
                comm,
                (threaded, true),
                &domain,
                input,
                (&targets, &target_leaves),
            );
            assert_eq!(
                bits(&output),
                bits(&batched),
                "{choice}: {n} threads against serial"
            );
        }
        // The shadow check of the host-data hook (Phase 5 T7), with one kernel, blocking
        // and overlapped (Phase 5 T9).
        if choice == P2pChoice::Reference {
            for overlapped in [false, true] {
                let shadowed = evaluate_shadow(
                    &plan,
                    comm,
                    (op.clone(), overlapped),
                    &domain,
                    input,
                    (&targets, &target_leaves),
                );
                assert_eq!(
                    bits(&shadowed),
                    bits(&batched),
                    "the shadow operator, overlapped {overlapped}"
                );
                tally
                    .shadow_checks
                    .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
        }
        let per_pair = evaluate(
            &plan,
            comm,
            (PerPair(op), false),
            &domain,
            input,
            (&targets, &target_leaves),
        );
        assert_eq!(batched.len(), per_pair.len());
        let differing = batched
            .iter()
            .zip(&per_pair)
            .filter(|(a, b)| a.to_bits() != b.to_bits())
            .count();
        assert_eq!(
            differing, 0,
            "{choice}: batched and per-pair output differ in {differing} values"
        );

        // Smoke check against the direct sum over all sources: φ = φ̂ / r_t, ∇φ = ĝ / r_t²
        // (1/|x − y| units, no 4π), relative L2 over the local targets.
        let mut offset = 0;
        let mut sums = [0.0f64; 4];
        for (leaf, in_targets) in target_leaves.iter().enumerate() {
            let r = radius(index.leaves().level(leaf), &domain);
            let n = in_targets.len();
            let (potential, gradient) = batched[offset..offset + 4 * n].split_at(n);
            offset += 4 * n;
            let x: Vec<[f64; 3]> = in_targets.iter().map(|&j| targets[j]).collect();
            let mut phi = vec![0.0; n];
            let mut grad = vec![[0.0; 3]; n];
            direct_sum(&sources, &charges, &x, &mut phi, Some(&mut grad));
            for j in 0..n {
                sums[0] += (potential[j] / r - phi[j]).powi(2);
                sums[1] += phi[j].powi(2);
                for k in 0..3 {
                    sums[2] += (gradient[3 * j + k] / (r * r) - grad[j][k]).powi(2);
                    sums[3] += grad[j][k].powi(2);
                }
            }
        }
        assert_eq!(offset, batched.len());
        let mut total = [0.0f64; 4];
        comm.all_reduce_into(&sums[..], &mut total[..], SystemOperation::sum());
        let (potential_error, gradient_error) =
            ((total[0] / total[1]).sqrt(), (total[2] / total[3]).sqrt());
        eprintln!(
            "rank {}: P2P kernel {choice}: batched = per-pair = 2, 4, 8 threads overlapped bit \
             for bit ({} values); W, X, V pairs {lists:?}; p = {p}: relative L2 error vs direct sum \
             {potential_error:.3e} (potential), {gradient_error:.3e} (gradient)",
            comm.rank(),
            batched.len()
        );
        assert!(potential_error < 1e-3, "potential: {potential_error:e}");
        assert!(gradient_error < 1e-2, "gradient: {gradient_error:e}");
    }

    // The plane-wave M2L (Phase 6 T13): merge and shift (the level calls) against each pair
    // translated directly along the same direction (`PerPair`, `Tables::m2l_at`), to
    // rounding (relative L2 over all ranks), and at 2, 4 and 8 threads, overlapped, bit
    // for bit the serial operator.
    let plane = LaplaceOperator::new(
        Tables::build(p, M2lStrategy::PlaneWave),
        true,
        max_leaf_points,
    );
    let merged = evaluate(
        &plan,
        comm,
        (plane.clone(), false),
        &domain,
        input,
        (&targets, &target_leaves),
    );
    for n in THREADS {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .expect("the pool builds");
        let threaded = plane.clone().with_pool(std::sync::Arc::new(pool));
        let output = evaluate(
            &plan,
            comm,
            (threaded, true),
            &domain,
            input,
            (&targets, &target_leaves),
        );
        assert_eq!(
            bits(&output),
            bits(&merged),
            "PlaneWave: {n} threads against serial"
        );
    }
    let pairwise = evaluate(
        &plan,
        comm,
        (PerPair(plane), false),
        &domain,
        input,
        (&targets, &target_leaves),
    );
    let change = difference(&merged, &pairwise, comm);
    eprintln!(
        "rank {}: PlaneWave: merge and shift against pair by pair {change:.1e} (relative \
         L2); 2, 4, 8 threads overlapped bit for bit",
        comm.rank()
    );
    assert!(
        change <= 1e-13,
        "PlaneWave: merge and shift against pairs {change:e}"
    );
}
