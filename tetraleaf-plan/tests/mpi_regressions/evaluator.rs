//! The `Evaluator`'s checks with the `Mixer` operator: repeated evaluations bit for bit, and the
//! evaluation against the one-rank plan (`check_against_one_rank`).

use super::*;

/// A target count per leaf that every rank can recompute from the key, independent of
/// [`hashed_count`]; zero for about one key in five.
pub fn hashed_target_count(key: u64) -> usize {
    hashed_count(key ^ 0x5bd1_e995)
}

/// A per-pair test operator whose values do not matter. Every call mixes into each output
/// value a hash of all its inputs and of the keys of the pair, so the values depend on
/// every input, received sources and multipoles included, and a stale or doubled value
/// shows; the mixing does not commute, so a contribution in another order shows too
/// (Phase 5S T5). It checks that an evaluation repeats bit for bit, and that several
/// ranks give a value the bits of one rank, not that it is right.
#[derive(Clone, Copy, Debug)]
pub struct Mixer;

/// The start of [`mix`]'s hash (FNV-1a), so that the root key and empty inputs still
/// give a nonzero hash.
pub const OFFSET_BASIS: u64 = 0xcbf2_9ce4_8422_2325;

/// Mix a hash of `inputs` and `keys` into every value of `output`: rotate, then add, so
/// that two contributions in the other order give other bits.
fn mix(inputs: [&[u32]; 2], keys: [u64; 2], output: &mut [u32]) {
    let hash = inputs.iter().flat_map(|input| input.iter()).fold(
        OFFSET_BASIS ^ keys[0] ^ keys[1].rotate_left(32),
        |hash, &value| (hash ^ u64::from(value)).wrapping_mul(0x0100_0000_01b3),
    );
    for (k, value) in output.iter_mut().enumerate() {
        *value = value.rotate_left(7).wrapping_add((hash >> (k % 32)) as u32);
    }
}

impl FmmSizes for Mixer {
    type Value = u32;

    fn multipole_size(&self, level: usize) -> usize {
        1 + level % 3
    }

    fn local_size(&self, _level: usize) -> usize {
        2
    }

    fn source_point_size(&self) -> usize {
        2
    }

    fn target_input_point_size(&self) -> usize {
        1
    }

    fn target_output_point_size(&self) -> usize {
        2
    }
}

impl PairOperator for Mixer {
    fn p2m(&mut self, leaf: u64, sources: &[u32], multipole: &mut [u32]) {
        mix([sources, &[]], [leaf, leaf], multipole);
    }

    fn m2m(&mut self, child: u64, parent: u64, _: usize, input: &[u32], output: &mut [u32]) {
        mix([input, &[]], [child, parent], output);
    }

    fn m2l(&mut self, source: u64, target: u64, _: usize, input: &[u32], output: &mut [u32]) {
        mix([input, &[]], [source, target], output);
    }

    fn p2l(&mut self, source: u64, target: u64, sources: &[u32], local: &mut [u32]) {
        mix([sources, &[]], [source, target], local);
    }

    fn l2l(&mut self, parent: u64, child: u64, _: usize, input: &[u32], output: &mut [u32]) {
        mix([input, &[]], [parent, child], output);
    }

    fn l2p(&mut self, leaf: u64, local: &[u32], target_input: &[u32], output: &mut [u32]) {
        mix([local, target_input], [leaf, leaf], output);
    }

    fn m2p(
        &mut self,
        source: u64,
        target: u64,
        multipole: &[u32],
        target_input: &[u32],
        output: &mut [u32],
    ) {
        mix([multipole, target_input], [source, target], output);
    }

    fn p2p(
        &mut self,
        source: u64,
        target: u64,
        sources: &[u32],
        target_input: &[u32],
        output: &mut [u32],
    ) {
        mix([sources, target_input], [source, target], output);
    }
}

/// Fill every local leaf's chunk of `values` from its key and `salt`.
pub fn fill_by_key(plan: &Plan, mut values: LeafSliceMut<'_, u32>, salt: u64) {
    let leaves = plan.index().leaves();
    for (j, chunk) in values.chunks_mut().enumerate() {
        for (k, value) in chunk.iter_mut().enumerate() {
            *value = ghost_value(leaves.key(j) ^ salt, k) as u32;
        }
    }
}

/// The stores an evaluation writes: target output, multipoles, locals and sources
/// (ghosts included).
type Stores = (
    LeafStore<u32>,
    LevelBuffers<u32>,
    LevelBuffers<u32>,
    LeafStore<u32>,
);

/// Return the [`Stores`] of `evaluator`.
pub fn stores<C: CommunicatorCollectives, P: Borrow<Plan>>(
    evaluator: &Evaluator<'_, C, PerPair<Mixer>, P>,
) -> Stores {
    (
        evaluator.target_output_store().clone(),
        evaluator.multipoles().clone(),
        evaluator.locals().clone(),
        evaluator.source_store().clone(),
    )
}

/// Evaluate with [`Mixer`] and seeded variable counts (zeros included), and check that
/// evaluations are bit-identical: twice on one evaluator, and on an evaluator that owns
/// a copy of the plan. Collective.
pub fn check_repeated_evaluation<C: CommunicatorCollectives>(name: &str, comm: &C, plan: &Plan) {
    let leaves = plan.index().leaves();
    let sources: Vec<usize> = (0..leaves.nlocal())
        .map(|j| hashed_count(leaves.key(j)))
        .collect();
    let targets: Vec<usize> = (0..leaves.nlocal())
        .map(|j| hashed_target_count(leaves.key(j)))
        .collect();
    let mut borrowing = Evaluator::new(plan, comm, PerPair(Mixer), &sources, &targets)
        .unwrap_or_else(|error| panic!("{name}: evaluator: {error}"));
    // This one owns a copy of the plan; it must agree with the borrowing one.
    let mut owning = Evaluator::new(plan.clone(), comm, PerPair(Mixer), &sources, &targets)
        .unwrap_or_else(|error| panic!("{name}: evaluator: {error}"));
    fill_by_key(plan, borrowing.local_sources_mut(), 0);
    fill_by_key(plan, borrowing.local_target_inputs_mut(), 1);
    fill_by_key(plan, owning.local_sources_mut(), 0);
    fill_by_key(plan, owning.local_target_inputs_mut(), 1);
    borrowing.evaluate();
    owning.evaluate();
    let first = stores(&borrowing);

    // The check is not vacuous: some rank holds a nonzero multipole.
    let local_nonzero = first.1.as_slice().iter().any(|&value| value != 0);
    let mut nonzero = false;
    comm.all_reduce_into(&local_nonzero, &mut nonzero, SystemOperation::logical_or());
    assert!(nonzero, "{name}: every multipole is zero");

    borrowing.evaluate();
    assert!(
        stores(&borrowing) == first,
        "{name}: two evaluations differ"
    );
    assert!(
        stores(&owning) == first,
        "{name}: the evaluator that owns its plan differs"
    );

    // The overlapped evaluation (Phase 5 T9) gives the same stores bit for bit, after a
    // blocking one, after itself, and followed by a blocking one.
    borrowing.evaluate_overlapped();
    assert!(
        stores(&borrowing) == first,
        "{name}: the overlapped evaluation differs from the blocking one"
    );
    owning.evaluate_overlapped();
    owning.evaluate_overlapped();
    assert!(
        stores(&owning) == first,
        "{name}: two overlapped evaluations differ"
    );
    owning.evaluate();
    assert!(
        stores(&owning) == first,
        "{name}: a blocking evaluation after an overlapped one differs"
    );

    // Every routing of the multipole exchange gives the stores of the default bit for bit
    // (Phase 5S T8s), blocking and overlapped.
    let direct = direct_routing();
    for (label, options) in [("direct", direct), ("narrow tree", narrow_tree(comm))] {
        let mut other =
            Evaluator::with_options(plan, comm, PerPair(Mixer), &sources, &targets, options)
                .unwrap_or_else(|error| panic!("{name}, {label}: evaluator: {error}"));
        fill_by_key(plan, other.local_sources_mut(), 0);
        fill_by_key(plan, other.local_target_inputs_mut(), 1);
        other.evaluate();
        assert!(
            stores(&other) == first,
            "{name}, {label}: the stores differ"
        );
        other.evaluate_overlapped();
        assert!(
            stores(&other) == first,
            "{name}, {label}: the overlapped stores differ"
        );
    }

    // The buffers shared between the levels (Helmholtz CH8.8) under every routing: the
    // stores of the default, repeated, and the overlapped evaluation refused on every rank,
    // after which a blocking one still gives them.
    for (label, options) in [
        ("shared", shared(default_routing(comm))),
        ("direct, shared", shared(direct)),
        ("narrow tree, shared", shared(narrow_tree(comm))),
    ] {
        let mut other =
            Evaluator::with_options(plan, comm, PerPair(Mixer), &sources, &targets, options)
                .unwrap_or_else(|error| panic!("{name}, {label}: evaluator: {error}"));
        fill_by_key(plan, other.local_sources_mut(), 0);
        fill_by_key(plan, other.local_target_inputs_mut(), 1);
        other.evaluate();
        assert!(
            stores(&other) == first,
            "{name}, {label}: the stores differ"
        );
        other.evaluate();
        assert!(
            stores(&other) == first,
            "{name}, {label}: two evaluations differ"
        );
        assert!(
            panics(|| other.evaluate_overlapped()),
            "{name}, {label}: the overlapped evaluation was not refused"
        );
        other.evaluate();
        assert!(
            stores(&other) == first,
            "{name}, {label}: an evaluation after the refusal differs"
        );
    }
}

/// The stores of a [`Mixer`] evaluation of `plan` on `comm` (hashed counts, data by key,
/// as [`check_repeated_evaluation`]), and per level the boxes whose multipoles the
/// evaluation received: through the reduction, the replicated top and the multipole
/// exchange. Collective.
pub fn mixed<C: CommunicatorCollectives>(
    plan: &Plan,
    comm: &C,
    top_cap: TopCap,
) -> (Stores, Vec<Vec<u32>>) {
    let leaves = plan.index().leaves();
    let sources: Vec<usize> = (0..leaves.nlocal())
        .map(|j| hashed_count(leaves.key(j)))
        .collect();
    let targets: Vec<usize> = (0..leaves.nlocal())
        .map(|j| hashed_target_count(leaves.key(j)))
        .collect();
    let options = capped(ExchangeOptions::default_for(comm.rank() as usize), top_cap);
    let mut evaluator =
        Evaluator::with_options(plan, comm, PerPair(Mixer), &sources, &targets, options)
            .unwrap_or_else(|error| panic!("evaluator: {error}"));
    assert_eq!(
        evaluator.top_exchange().cap(),
        top_cap,
        "the evaluator's cap"
    );
    fill_by_key(plan, evaluator.local_sources_mut(), 0);
    fill_by_key(plan, evaluator.local_target_inputs_mut(), 1);
    evaluator.evaluate();
    let mut received = vec![Vec::new(); plan.nlevels()];
    let reduction = evaluator.reduction_exchange();
    for level in reduction.levels() {
        received[level].extend_from_slice(reduction.receive_boxes(level));
    }
    let top = evaluator.top_exchange();
    for &r in top.received_keys() {
        let (level, i) = top.slot(r).unwrap();
        received[level].push(i);
    }
    let multipoles = evaluator.multipole_exchange();
    for (level, received) in received.iter_mut().enumerate() {
        received.extend_from_slice(multipoles.receive_boxes(level));
        received.sort_unstable();
    }
    (stores(&evaluator), received)
}

/// The bytes of the uncapped replicated top's gathered buffer of the [`Mixer`] evaluator on
/// `plan` (Helmholtz CH8.1b), the same on every rank. Collective.
pub fn mixer_top_bytes<C: CommunicatorCollectives>(plan: &Plan, comm: &C) -> usize {
    let leaves = plan.index().leaves();
    let counts: Vec<usize> = (0..leaves.nlocal())
        .map(|j| hashed_count(leaves.key(j)))
        .collect();
    let evaluator = Evaluator::new(plan, comm, PerPair(Mixer), &counts, &counts)
        .unwrap_or_else(|error| panic!("evaluator: {error}"));
    size_of_val(evaluator.top_exchange().gathered())
}

/// Evaluate the order-sensitive [`Mixer`] on `plan` and on the plan of the one-rank tree
/// over every rank's `fine_keys` (built on `self_comm`), with the same counts and data
/// by key, and check by key (Phase 5S T5; docs/design/scale-out.md §9.1): every multipole
/// this rank computes or receives, the shared ancestors' among them, the local of every
/// box it holds but a ghost, and the output of every local leaf are bit for bit the
/// one-rank values; every other multipole is zero. The leaves of the two trees agree.
/// The verdict is agreed on every rank (one all-reduce), so the check fails on every rank
/// or on none. Returns the number of `Global` multipoles this rank formed. Collective.
pub fn check_against_one_rank<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    plan: &Plan,
    fine_keys: &[u64],
    options: OctreeOptions,
    rule: Option<(ScenarioRule, ScenarioPoints<'_>)>,
    top_cap: TopCap,
) -> usize {
    let comm = octree.comm();
    let rank = comm.rank();
    let all_keys = gather_to_all(fine_keys, comm);
    let mut leaves = gather_to_all(octree.leaf_keys(), comm);
    leaves.sort_unstable();
    let single_comm = SimpleCommunicator::self_comm();
    let single = Octree::new(&all_keys, options, &single_comm);
    assert_eq!(single.leaf_keys(), &leaves, "{name}: the one-rank tree");
    let one = Plan::new(&single).unwrap_or_else(|error| panic!("{name}: one rank: {error}"));
    // With the near rule (Phase 6 T12) or the empty-box rule (Helmholtz CH4.0d1), the
    // one-rank plan of the same rule and counts.
    let one = match rule {
        None => one,
        Some((ScenarioRule::Near, points)) => {
            let counts = near_counts(name, &single_comm, &one, points);
            Plan::with_rules(
                &single,
                &PlanRules {
                    near: Some(&NearRule::new(&counts, &near_predicate)),
                    ..PlanRules::default()
                },
            )
            .unwrap_or_else(|error| panic!("{name}: one rank, near rule: {error}"))
        }
        Some((ScenarioRule::EmptyBoxes, points)) => {
            let index = BoxIndex::of_octree(&single)
                .unwrap_or_else(|error| panic!("{name}: one rank, index: {error}"));
            let counts = box_counts(name, &single, &index, points);
            let rules = PlanRules {
                empty_boxes: Some(&counts),
                ..PlanRules::default()
            };
            Plan::with_rules_on(&single, index, &rules)
                .unwrap_or_else(|error| panic!("{name}: one rank, empty boxes: {error}"))
        }
        Some((ScenarioRule::NearV, points)) => {
            let index = BoxIndex::of_octree(&single)
                .unwrap_or_else(|error| panic!("{name}: one rank, index: {error}"));
            let counts = box_counts(name, &single, &index, points);
            let rule = NearRule::new(&counts, &near_predicate).with_v_pairs(&near_v_predicate);
            let rules = PlanRules {
                near: Some(&rule),
                ..PlanRules::default()
            };
            Plan::with_rules_on(&single, index, &rules)
                .unwrap_or_else(|error| panic!("{name}: one rank, near rule with V: {error}"))
        }
    };

    let ((outputs, multipoles, locals, _), received) = mixed(plan, comm, top_cap);
    let ((one_outputs, one_multipoles, one_locals, _), _) =
        mixed(&one, &single_comm, TopCap::default());
    let index = plan.index();
    let one_index = one.index();
    // The defects of this rank (the first few named), agreed on every rank below, so that
    // the check fails on every rank or on none.
    let mut defects = 0usize;
    let mut named = Vec::new();
    let mut defect = |what: String| {
        defects += 1;
        if named.len() < 4 {
            named.push(what);
        }
    };
    let mut formed = 0;
    for (level, received) in received.iter().enumerate() {
        for i in 0..index.len(level) {
            let key = index.key(level, i);
            let kind = index.kind(level, i);
            let (one_level, j) = one_index.find(key).expect("the same tree");
            let had = plan.computes(level, i) || received.binary_search(&(i as u32)).is_ok();
            if had {
                if multipoles.chunk(level, i) != one_multipoles.chunk(one_level, j as usize) {
                    defect(format!("multipole of {key} ({kind:?})"));
                }
                formed += usize::from(kind == KeyType::Global && plan.computes(level, i));
            } else if multipoles.chunk(level, i).iter().any(|&v| v != 0) {
                defect(format!("multipole of {key} ({kind:?}) written"));
            }
            // The local window (Helmholtz CH8.1d) holds no ghost; a box outside it has no
            // local, read as zero, as is a box without rows on one rank.
            if kind.is_ghost() && locals.boxes(level).contains(&i) {
                defect(format!("{key} ({kind:?}) in the local window"));
            } else if !kind.is_ghost()
                && local_or_zero(&locals, level, i)
                    != local_or_zero(&one_locals, one_level, j as usize)
            {
                defect(format!("local of {key} ({kind:?})"));
            }
        }
    }
    let leaves = index.leaves();
    let one_leaves = one_index.leaves();
    for j in 0..leaves.nlocal() {
        let key = leaves.key(j);
        let k = one_index.find_leaf(key).expect("the same leaves") as usize;
        if k >= one_leaves.nlocal() || outputs.chunk(j) != one_outputs.chunk(k) {
            defect(format!("output of leaf {key}"));
        }
    }
    let mut total = 0usize;
    comm.all_reduce_into(&defects, &mut total, SystemOperation::sum());
    assert!(
        total == 0,
        "rank {rank}: {name}: {total} values differ from one rank's over all ranks, here \
         {defects}: {named:?}"
    );
    formed
}
