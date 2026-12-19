//! The assigned `Global` locals (Helmholtz CH8.6a, `check_global_locals`).

use super::*;

/// The weight of a `Global` box under the test rule of the assigned `Global` locals
/// (Helmholtz CH8.6a): its rows' entries, plus one.
pub fn global_weight(global: GlobalBox) -> u64 {
    (global.v_entries + global.x_entries + usize::from(global.l2l) + 1) as u64
}

/// The rows of box `i` of `level` of `plan` by key: V (offset, key, flattened), X (leaf keys), L2L
/// (parent keys), the local and global M2M rows (child keys), and for a local leaf its near,
/// W and L2P rows (keys).
fn rows_by_key(plan: &Plan, level: usize, i: usize) -> [Vec<u64>; 8] {
    let index = plan.index();
    let lists = plan.level(level);
    let boxes = |l: usize, row: &[u32]| row.iter().map(|&j| index.key(l, j as usize)).collect();
    let leaf_keys = |row: &[u32]| row.iter().map(|&j| index.leaf_key(j as usize)).collect();
    let (v, offsets) = lists.v().row(i);
    let v = v
        .iter()
        .zip(offsets)
        .flat_map(|(&j, &d)| [u64::from(d), index.key(level, j as usize)])
        .collect();
    let parents = match level {
        0 => Vec::new(),
        _ => boxes(level - 1, lists.l2l().row(i).0),
    };
    let mut rows = [
        v,
        leaf_keys(lists.x().row(i)),
        parents,
        boxes(level + 1, lists.m2m_local().row(i).0),
        boxes(level + 1, lists.m2m_global().row(i).0),
        Vec::new(),
        Vec::new(),
        Vec::new(),
    ];
    if !index.kind(level, i).is_ghost()
        && let Some(leaf) = index.box_leaf(level, i)
    {
        let r = leaf as usize - index.leaves().local(level).start;
        rows[5] = leaf_keys(lists.near().row(r));
        rows[6] = boxes(level + 1, lists.w().row(r));
        rows[7] = boxes(level, lists.l2p().row(r));
    }
    rows
}

/// What [`check_global_locals`] counts on one rank: the shared ancestors left to another
/// rank; the locals received, of them those of level ≥ 3; and the boxes this rank is the
/// assignee of whose parent's local it received (a copy read by a box that is itself copied
/// on).
pub type GlobalCounts = [usize; 4];

/// Check the assigned `Global` locals (Helmholtz CH8.6a; `PlanRules::global_locals` with
/// [`global_weight`], added to `extra`, the scenario's other rules) against `plan`, the
/// plan of `extra` alone on `octree`, and `one`, the one-rank plan of `extra` over the same
/// tree: the plan of `with_rules`
/// that of `with_rules_on`; every row that of `plan` but the V, X and L2L rows of the shared
/// ancestors of level ≥ 2 left to another rank, which are empty; one assignee per such box,
/// a sharer, the same on every rank; every such box's rows on exactly one rank; the pairs a
/// recorder is issued those of `plan` without duplicates, its calls and events in order with
/// the local exchange's lists; the `Mixer` stores bit for bit the one-rank values (every
/// local this rank forms or receives, every other local zero), twice and under `Direct`; the
/// overlapped evaluation refused on every rank. Every verdict agreed. Returns this rank's
/// [`GlobalCounts`]. Collective.
pub fn check_global_locals<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    (plan, one): (&Plan, &Plan),
    extra: PlanRules<'_>,
) -> GlobalCounts {
    let comm = octree.comm();
    let rank = comm.rank() as usize;
    let weight = global_weight;
    let rule = GlobalLocals::new(&weight);
    let rules = PlanRules {
        global_locals: Some(&rule),
        ..extra
    };
    let assigned = Plan::with_rules(octree, &rules)
        .unwrap_or_else(|error| panic!("{name}: global locals: {error}"));
    let index = BoxIndex::of_octree(octree).unwrap_or_else(|error| panic!("{name}: {error}"));
    let on = Plan::with_rules_on(octree, index, &rules)
        .unwrap_or_else(|error| panic!("{name}: global locals on the index: {error}"));
    assert!(on == assigned, "{name}: with_rules_on is with_rules");
    // The rule on the plan in hand (Helmholtz CH8.7): `plan` is built on `extra`, without it.
    let index = BoxIndex::of_octree(octree).unwrap_or_else(|error| panic!("{name}: {error}"));
    let later = plan
        .clone()
        .with_global_locals_on(octree, index.clone(), &rules)
        .unwrap_or_else(|error| panic!("{name}: global locals on the plan in hand: {error}"));
    assert!(
        later == assigned,
        "{name}: with_global_locals_on is with_rules"
    );
    let unchanged = plan
        .clone()
        .with_global_locals_on(octree, index, &extra)
        .unwrap_or_else(|error| panic!("{name}: no rule on the plan in hand: {error}"));
    assert!(unchanged == *plan, "{name}: with no rule, the plan given");
    assert!(
        !plan.assigns_global_locals() && plan.global_local_levels().is_empty(),
        "{name}: the plan without the rule assigns nothing"
    );
    assert!(assigned.assigns_global_locals(), "{name}");
    let deepest = plan.deepest_block_level();
    assert_eq!(assigned.global_local_levels(), 2..deepest.max(2), "{name}");

    // The rows, by key; the assignees.
    let mut defects = Vec::new();
    let mut left = 0usize;
    let mut offered: Vec<u64> = Vec::new();
    let index = plan.index();
    for level in 0..plan.nlevels() {
        assert_eq!(index.keys(level), assigned.index().keys(level), "{name}");
        for i in 0..index.len(level) {
            let key = index.key(level, i);
            let kind = index.kind(level, i);
            let assignee = assigned.global_assignee(level, i);
            let shared = kind == KeyType::Global && level >= 2;
            if assignee.is_some() != shared {
                defects.push(format!("{key}: an assignee {assignee:?} for {kind:?}"));
            }
            let mut expected = rows_by_key(plan, level, i);
            if let Some(a) = assignee {
                offered.extend([key, a as u64, rank as u64]);
                if a != rank {
                    left += 1;
                    expected[..3].iter_mut().for_each(Vec::clear);
                }
            }
            if rows_by_key(&assigned, level, i) != expected {
                defects.push(format!("{key} ({kind:?}): rows"));
            }
        }
    }
    // Over the ranks: one assignee per box, among the ranks that share it.
    let offered = gather_to_all(&offered, comm);
    let mut by_key: HashMap<u64, (u64, Vec<u64>)> = HashMap::new();
    for entry in offered.as_chunks::<3>().0 {
        let (assignee, sharers) = by_key.entry(entry[0]).or_insert((entry[1], Vec::new()));
        if *assignee != entry[1] {
            defects.push(format!("{}: the ranks disagree on the assignee", entry[0]));
        }
        sharers.push(entry[2]);
    }
    if by_key.values().any(|(a, sharers)| !sharers.contains(a)) {
        defects.push("an assignee that does not share its box".into());
    }

    // The recorder: the pairs of `plan` without duplicates over the ranks, the calls and
    // events in order.
    let nlocal = index.leaves().nlocal();
    let counts: Vec<usize> = (0..nlocal)
        .map(|j| hashed_count(index.leaf_key(j)))
        .collect();
    let record = |plan: &Plan| {
        let recorder = Recorder {
            plan,
            calls: Vec::new(),
            pairs: Vec::new(),
            events: Vec::new(),
            shape_errors: Vec::new(),
        };
        let mut evaluator = Evaluator::new(plan, comm, recorder, &counts, &counts)
            .unwrap_or_else(|error| panic!("{name}: evaluator: {error}"));
        evaluator.evaluate();
        let levels = evaluator.local_exchange().levels();
        let recorder = evaluator.operator();
        (
            recorder.calls.clone(),
            recorder.pairs.clone(),
            recorder.events.clone(),
            recorder.shape_errors.clone(),
            levels,
        )
    };
    let downward = |pairs: &[(&'static str, u64, u64)]| -> Vec<u64> {
        pairs
            .iter()
            .filter(|(method, _, _)| ["m2l", "l2l", "p2l"].contains(method))
            .flat_map(|&(method, target, source)| {
                let m = ["m2l", "l2l", "p2l"]
                    .iter()
                    .position(|&n| n == method)
                    .unwrap();
                [m as u64, target, source]
            })
            .collect()
    };
    let (_, base_pairs, _, _, base_levels) = record(plan);
    assert!(
        base_levels.is_empty(),
        "{name}: no local exchange without the rule"
    );
    let (calls, pairs, events, shape_errors, levels) = record(&assigned);
    let triples = |flat: Vec<u64>| -> Vec<[u64; 3]> { flat.as_chunks::<3>().0.to_vec() };
    let mut base_all = triples(gather_to_all(&downward(&base_pairs), comm));
    base_all.sort_unstable();
    base_all.dedup();
    let mut all = triples(gather_to_all(&downward(&pairs), comm));
    all.sort_unstable();
    // Levels 0 and 1 keep every sharer's rows; from level 2 no pair is issued twice.
    let twice = all
        .windows(2)
        .filter(|w| w[0] == w[1] && morton::level(w[0][1]) >= 2)
        .count();
    all.dedup();
    if twice > 0 {
        defects.push(format!("{twice} downward pairs from level 2 issued twice"));
    }
    if all != base_all {
        defects.push(format!(
            "{} downward pairs over the ranks, {} distinct without the rule",
            all.len(),
            base_all.len()
        ));
    }
    let mut expected_calls = expected_calls(plan.nlevels(), plan.reduction_levels());
    for level in levels.clone().rev() {
        let p2l = expected_calls
            .iter()
            .position(|&call| call == ("p2l", level, None))
            .unwrap();
        expected_calls.insert(p2l + 1, ("received global locals", level, None));
        expected_calls.insert(p2l + 1, ("send global locals", level, None));
    }
    if calls != expected_calls {
        defects.push("the order of the calls and events".into());
    }
    if !shape_errors.is_empty() {
        defects.push(format!("events of the wrong shape: {shape_errors:?}"));
    }
    let sizes = vec![1; plan.nlevels()];
    let mut expected_events =
        expected_events(name, comm, &assigned, &counts, default_routing(comm));
    let exchange = LocalExchange::<u32>::new(&assigned, comm, &sizes)
        .unwrap_or_else(|error| panic!("{name}: local exchange: {error}"));
    for level in exchange.levels() {
        let as_usize = |boxes: &[u32]| boxes.iter().map(|&i| i as usize).collect::<Vec<_>>();
        expected_events.push((
            "send global locals",
            level,
            vec![as_usize(exchange.send_boxes(level))],
        ));
        expected_events.push((
            "received global locals",
            level,
            vec![as_usize(exchange.receive_boxes(level))],
        ));
    }
    if events != expected_events {
        defects.push("the events' lists".into());
    }
    // The received locals: the parents of this rank's L2L rows left to other ranks (the
    // formula of the exchange's own ghosts, so a check of its build; the `Mixer` values below
    // are what show every local a row reads to be there).
    let mut received = vec![Vec::new(); plan.nlevels()];
    for level in exchange.levels() {
        let mut parents: Vec<u32> = assigned.level(level + 1).l2l().sources().to_vec();
        parents.sort_unstable();
        parents.dedup();
        parents.retain(|&i| {
            assigned
                .global_assignee(level, i as usize)
                .is_some_and(|a| a != rank)
        });
        let mut boxes = exchange.receive_boxes(level).to_vec();
        boxes.sort_unstable();
        if boxes != parents {
            defects.push(format!("level {level}: the received locals"));
        }
        received[level] = boxes;
    }
    // The zero levels (Helmholtz CH2.3e): levels below 3 copy nothing, the others as without.
    let zeroed = LocalExchange::<u32>::with_zero_levels(&assigned, comm, &sizes, 3)
        .unwrap_or_else(|error| panic!("{name}: local exchange, zero levels: {error}"));
    for level in exchange.levels() {
        let (sent, got) = (zeroed.send_boxes(level), zeroed.receive_boxes(level));
        let as_without = if level < 3 {
            sent.is_empty() && got.is_empty()
        } else {
            sent == exchange.send_boxes(level) && got == exchange.receive_boxes(level)
        };
        if !as_without {
            defects.push(format!("level {level}: the copies under zero levels"));
        }
    }
    let copied: usize = received.iter().map(Vec::len).sum();
    let deep: usize = received.iter().skip(3).map(Vec::len).sum();
    // The boxes this rank is the assignee of whose parent it received: a chain of copies.
    let mut chained = 0usize;
    for level in exchange.levels() {
        let lists = assigned.level(level + 1);
        for &(i, assignee) in assigned.global_assignees(level + 1) {
            let parent = lists.l2l().row(i as usize).0;
            if assignee as usize == rank
                && parent
                    .first()
                    .is_some_and(|p| received[level].binary_search(p).is_ok())
            {
                chained += 1;
            }
        }
    }

    // The values against one rank, bit for bit, and repeated.
    let single_comm = SimpleCommunicator::self_comm();
    let ((outputs, multipoles, locals, sources), mixed_received) =
        mixed(&assigned, comm, TopCap::default());
    let ((one_outputs, one_multipoles, one_locals, _), _) =
        mixed(one, &single_comm, TopCap::default());
    let one_index = one.index();
    for (level, mixed_received) in mixed_received.iter().enumerate() {
        for i in 0..index.len(level) {
            let key = index.key(level, i);
            let kind = index.kind(level, i);
            let (one_level, j) = one_index.find(key).expect("the same tree");
            let had =
                assigned.computes(level, i) || mixed_received.binary_search(&(i as u32)).is_ok();
            if had && multipoles.chunk(level, i) != one_multipoles.chunk(one_level, j as usize) {
                defects.push(format!("multipole of {key}"));
            }
            if kind.is_ghost() {
                continue;
            }
            let forms = assigned.global_assignee(level, i).is_none_or(|a| a == rank);
            let expected = if forms || received[level].binary_search(&(i as u32)).is_ok() {
                local_or_zero(&one_locals, one_level, j as usize)
            } else {
                vec![0; one_locals.size(one_level)]
            };
            if local_or_zero(&locals, level, i) != expected {
                defects.push(format!("local of {key} ({kind:?}, forms {forms})"));
            }
        }
    }
    let leaves = index.leaves();
    for j in 0..nlocal {
        let k = one_index.find_leaf(leaves.key(j)).expect("the same leaves") as usize;
        if outputs.chunk(j) != one_outputs.chunk(k) {
            defects.push(format!("output of leaf {}", leaves.key(j)));
        }
    }
    let first = (outputs, multipoles, locals, sources);
    let sources: Vec<usize> = (0..nlocal).map(|j| hashed_count(leaves.key(j))).collect();
    let targets: Vec<usize> = (0..nlocal)
        .map(|j| hashed_target_count(leaves.key(j)))
        .collect();
    let direct = direct_routing();
    for (label, options) in [
        ("default", default_routing(comm)),
        ("direct", direct),
        ("shared", shared(default_routing(comm))),
    ] {
        let mut evaluator =
            Evaluator::with_options(&assigned, comm, PerPair(Mixer), &sources, &targets, options)
                .unwrap_or_else(|error| panic!("{name}, {label}: evaluator: {error}"));
        fill_by_key(&assigned, evaluator.local_sources_mut(), 0);
        fill_by_key(&assigned, evaluator.local_target_inputs_mut(), 1);
        evaluator.evaluate();
        evaluator.evaluate();
        if stores(&evaluator) != first {
            defects.push(format!("{label}: a repeated evaluation differs"));
        }
        if label == "default" && !panics(|| evaluator.evaluate_overlapped()) {
            defects.push("the overlapped evaluation was not refused".into());
        }
    }

    let mut failed = 0usize;
    comm.all_reduce_into(&defects.len(), &mut failed, SystemOperation::sum());
    assert!(
        failed == 0,
        "rank {rank}: {name}: {failed} defects of the assigned `Global` locals on all ranks, \
         here: {:?}",
        &defects[..defects.len().min(6)]
    );
    [left, copied, deep, chained]
}
