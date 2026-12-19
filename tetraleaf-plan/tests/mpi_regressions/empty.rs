//! The empty-box rule (Helmholtz CH4.0d1, `check_empty_boxes`), with the counts of
//! `BoxIndex::of_octree`.

use super::*;

/// The empty-box rule's counts on `index`, the octree's box index before a plan
/// (`BoxIndex::of_octree`, Helmholtz CH4.0d1b): every local leaf's points of the scenario,
/// and the subtree counts from `LeafCounts::exchange_with_boxes`. Collective.
pub fn box_counts<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    index: &BoxIndex,
    (sources, targets): ScenarioPoints<'_>,
) -> LeafCounts {
    let leaves = index.leaves();
    let local = |points: &[u64]| -> Vec<usize> {
        (0..leaves.nlocal())
            .map(|j| points_in(points, leaves.key(j)))
            .collect()
    };
    LeafCounts::exchange_with_boxes(octree, index, &local(sources), &local(targets))
        .unwrap_or_else(|error| panic!("{name}: box counts: {error}"))
}

/// The true counts of every held box of `index` from `empty` (both subtree counts), of every
/// held leaf (its sources) and of every local leaf (its targets): what any rule reads. The
/// counts of CH4.0d1's plans, which came from the plan's rows.
fn true_counts(index: &BoxIndex, empty: &EmptyOracle) -> LeafCounts {
    let mut counts = LeafCounts::new();
    for level in 0..index.nlevels() {
        for (&key, &kind) in index.keys(level).iter().zip(index.kinds(level)) {
            counts.set_box_sources(key, empty.sources(key));
            counts.set_box_targets(key, empty.targets(key));
            if matches!(kind, KeyType::LocalLeaf | KeyType::GhostLeaf(_)) {
                counts.set_sources(key, empty.sources(key));
            }
            if kind == KeyType::LocalLeaf {
                counts.set_targets(key, empty.targets(key));
            }
        }
    }
    counts
}

/// Check the index of `BoxIndex::of_octree` (Helmholtz CH4.0d1b) against `plan`'s, built by
/// `Plan::new`: the same keys, kinds, children and local leaves, and no ghost leaf.
fn check_index_of(name: &str, index: &BoxIndex, plan: &Plan) {
    let planned = plan.index();
    assert_eq!(index.nlevels(), planned.nlevels(), "{name}: index levels");
    for level in 0..index.nlevels() {
        assert_eq!(index.keys(level), planned.keys(level), "{name}: index keys");
        assert_eq!(
            index.kinds(level),
            planned.kinds(level),
            "{name}: index kinds"
        );
        assert_eq!(
            index.first_children(level),
            planned.first_children(level),
            "{name}: index children"
        );
    }
    let (leaves, planned_leaves) = (index.leaves(), planned.leaves());
    let nlocal = planned_leaves.nlocal();
    assert_eq!(leaves.len(), nlocal, "{name}: the index has no ghost leaf");
    assert_eq!(leaves.nlocal(), nlocal, "{name}: local leaves");
    assert_eq!(
        leaves.keys(),
        &planned_leaves.keys()[..nlocal],
        "{name}: leaf keys"
    );
    assert_eq!(
        leaves.levels(),
        &planned_leaves.levels()[..nlocal],
        "{name}: leaf levels"
    );
    assert_eq!(
        leaves.boxes(),
        &planned_leaves.boxes()[..nlocal],
        "{name}: leaf boxes"
    );
}

/// The oracle lists with the empty-box rule applied: a box whose subtree holds no target
/// has no V, W or X entries, and the other boxes' V and W entries whose subtrees hold no
/// source go. Also returns the [`EmptyBoxes`] this rank's plan must report, from the
/// held keys' rows (`needs_local` for the L2L rows of P2).
fn empty_oracle(
    held: &HashMap<u64, KeyType>,
    coarse_blocks: &[u64],
    oracle: &OracleLists,
    empty: &EmptyOracle,
    computed: impl Fn(u64) -> bool,
) -> (OracleLists, EmptyBoxes) {
    let mut left_out = EmptyBoxes::default();
    let mut lists = OracleLists::new();
    for (&key, [u, v, w, x]) in oracle {
        let kind = held[&key];
        let pruned = !needs_local(held, coarse_blocks, key);
        let (v, w, x) = if !pruned && empty.targets(key) == 0 {
            left_out.target_boxes += 1;
            left_out.v_without_targets += v.len();
            left_out.w_without_targets += w.len();
            left_out.x_without_targets += x.len();
            left_out.l2l_without_targets += usize::from(morton::parent(key).is_some());
            (Vec::new(), Vec::new(), Vec::new())
        } else {
            let kept = |list: &[u64], dropped: &mut usize| {
                let kept: Vec<u64> = list
                    .iter()
                    .copied()
                    .filter(|&e| empty.sources(e) > 0)
                    .collect();
                *dropped += list.len() - kept.len();
                kept
            };
            (
                kept(v, &mut left_out.v_without_sources),
                kept(w, &mut left_out.w_without_sources),
                x.clone(),
            )
        };
        // The M2M rows this rank keeps: a local box's, an owned `Global` box's.
        if kind == KeyType::LocalInterior || (kind == KeyType::Global && computed(key)) {
            left_out.m2m_without_sources += morton::children(key)
                .unwrap()
                .iter()
                .filter(|&&child| empty.sources(child) == 0)
                .count();
        }
        lists.insert(key, [u.clone(), v, w, x]);
    }
    (lists, left_out)
}

/// Check the empty-box rule (Helmholtz CH4.0d1; `tetraleaf_plan::empty`) on a scenario, with
/// the counts of its points: the counts the rule reads are the subtrees' points (local
/// boxes', top-tree keys' from every rank's blocks, ghost boxes' from their owners); the
/// plan with the rule has the oracle's lists with the rule applied ([`empty_oracle`]) and
/// passes every check of [`check_plan`], its M2M and L2L rows and ghost leaves among them,
/// and reports its [`EmptyBoxes`]; the source exchange, the reduction, the replicated top
/// and the multipole exchange follow its rows, the multipole exchange receiving no more
/// than without the rule; the evaluator issues exactly its pairs and gives one rank's bits
/// on the one-rank plan of the same rule; and counts without a zero give the plan of
/// `Plan::new`. Returns the totals of [`EmptyBoxes`] over the ranks, in its field order, and
/// of the multipoles from other ranks that the ranks no longer read. Collective.
pub fn check_empty_boxes<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    (held, oracle): (&HashMap<u64, KeyType>, &OracleLists),
    plan: &Plan,
    points: ScenarioPoints<'_>,
    (fine_keys, options): (&[u64], OctreeOptions),
) -> [usize; 9] {
    let comm = octree.comm();
    let rule_name = &format!("{name}, empty boxes");
    let index = plan.index();
    let empty = EmptyOracle::new(points);
    // The counts on the octree's index before any plan (Helmholtz CH4.0d1b).
    let index_of =
        BoxIndex::of_octree(octree).unwrap_or_else(|error| panic!("{name}: index: {error}"));
    check_index_of(name, &index_of, plan);
    let counts = box_counts(name, octree, &index_of, points);

    // The counts the rule reads, the whole subtree's: the source count of every held box,
    // the target count of every box with rows and every top-tree key, and the leaves'
    // counts the near rule reads (every held leaf's sources, the local leaves' targets).
    // Every box a V, W or M2M row names is held.
    let map = octree.partition_map();
    let mut defects = Vec::new();
    for level in 0..index.nlevels() {
        for (i, &key) in index.keys(level).iter().enumerate() {
            let kind = index.kind(level, i);
            if counts.box_sources(key) != Some(empty.sources(key)) {
                defects.push(format!("source count of {key}"));
            }
            if (!kind.is_ghost() || map.top_kind(key).is_some())
                && counts.box_targets(key) != Some(empty.targets(key))
            {
                defects.push(format!("target count of {key}"));
            }
            if matches!(kind, KeyType::LocalLeaf | KeyType::GhostLeaf(_))
                && counts.sources(key) != Some(empty.sources(key))
            {
                defects.push(format!("leaf source count of {key}"));
            }
            if kind == KeyType::LocalLeaf && counts.targets(key) != Some(empty.targets(key)) {
                defects.push(format!("leaf target count of {key}"));
            }
        }
    }
    let mut failed = 0usize;
    comm.all_reduce_into(&defects.len(), &mut failed, SystemOperation::sum());
    assert!(
        failed == 0,
        "rank {}: {rule_name}: {failed} counts wrong on all ranks, here: {:?}",
        comm.rank(),
        &defects[..defects.len().min(4)]
    );

    let rules = PlanRules {
        empty_boxes: Some(&counts),
        ..PlanRules::default()
    };
    let rule_plan = Plan::with_rules_on(octree, index_of.clone(), &rules)
        .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    // One build is CH4.0d1's plan bit for bit (Helmholtz CH4.0d1b): `Plan::with_rules` on
    // the true counts of every held box, which a plan reads only where its rows name a box,
    // as CH4.0d1's counts were taken. With the near rule as well.
    let truth = true_counts(index, &empty);
    let reference = Plan::with_rules(
        octree,
        &PlanRules {
            empty_boxes: Some(&truth),
            ..PlanRules::default()
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    assert!(rule_plan == reference, "{rule_name}: the plan of one build");
    let (near, near_truth) = (
        NearRule::new(&counts, &near_predicate),
        NearRule::new(&truth, &near_predicate),
    );
    // On a pool of three threads (Helmholtz CH4.0k): the serial build's plan bit for bit.
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(3)
        .build()
        .expect("a pool of three threads");
    let both = Plan::with_rules_on(
        octree,
        index_of.clone(),
        &PlanRules {
            near: Some(&near),
            empty_boxes: Some(&counts),
            global_locals: None,
            pool: Some(&pool),
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}, near rule: {error}"));
    let both_reference = Plan::with_rules(
        octree,
        &PlanRules {
            near: Some(&near_truth),
            empty_boxes: Some(&truth),
            global_locals: None,
            pool: None,
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}, near rule: {error}"));
    assert!(
        both == both_reference,
        "{rule_name}, near rule: the plan of one build"
    );
    // Without a rule, the plan on the index is `Plan::new`'s.
    let plain = Plan::with_rules_on(octree, index_of.clone(), &PlanRules::default())
        .unwrap_or_else(|error| panic!("{name}: {error}"));
    assert!(plain == *plan, "{name}: the plan on the index");
    let (rule_oracle, left_out) =
        empty_oracle(held, octree.coarse_tree_leafs(), oracle, &empty, |key| {
            computes(octree, held, key)
        });
    check_plan(
        rule_name,
        held,
        &rule_oracle,
        &rule_plan,
        octree.coarse_tree_leafs(),
        |key| computes(octree, held, key),
        Some(&empty),
    );
    assert_eq!(rule_plan.empty_boxes(), left_out, "{rule_name}: left out");

    let points_of = |key| points_in(points.0, key);
    check_source_exchange(rule_name, comm, &rule_plan, points_of);
    let sizes: Vec<usize> = (0..rule_plan.nlevels()).map(|level| level + 1).collect();
    let (reduction, _) = check_reduction(
        rule_name,
        octree,
        held,
        &rule_plan,
        (&sizes, 0),
        Some(&empty),
    );
    let (top, _) = check_top(
        rule_name,
        octree,
        held,
        &rule_oracle,
        &rule_plan,
        &sizes,
        (&reduction, TopCap::default()),
    );
    check_multipole_exchange(
        rule_name,
        octree,
        held,
        &rule_oracle,
        &rule_plan,
        &sizes,
        (&reduction, &top),
    );
    // The multipoles this rank reads from other ranks (through any exchange) are among
    // those it reads without the rule.
    let (with_rule, without) = (remote_reads(&rule_plan), remote_reads(plan));
    assert!(
        with_rule
            .iter()
            .all(|key| without.binary_search(key).is_ok()),
        "{rule_name}: a multipole read only with the rule"
    );
    let reads_left_out = without.len() - with_rule.len();
    check_batches(
        rule_name,
        octree,
        (&rule_oracle, Some(&empty)),
        &rule_plan,
        false,
        default_routing(comm),
    );
    check_against_one_rank(
        rule_name,
        octree,
        &rule_plan,
        fine_keys,
        options,
        Some((ScenarioRule::EmptyBoxes, points)),
        TopCap::default(),
    );

    // Counts without a zero leave nothing out: the plan of `Plan::new`.
    let mut full = LeafCounts::new();
    for level in 0..index.nlevels() {
        for &key in index.keys(level) {
            full.set_box_sources(key, 1);
            full.set_box_targets(key, 1);
        }
    }
    let unchanged = Plan::with_rules(
        octree,
        &PlanRules {
            empty_boxes: Some(&full),
            ..PlanRules::default()
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    assert_eq!(unchanged.index(), plan.index(), "{name}: nothing left out");
    assert_eq!(
        unchanged.levels(),
        plan.levels(),
        "{name}: nothing left out"
    );

    let EmptyBoxes {
        target_boxes,
        v_without_targets,
        x_without_targets,
        w_without_targets,
        l2l_without_targets,
        v_without_sources,
        w_without_sources,
        m2m_without_sources,
    } = left_out;
    let local = [
        target_boxes,
        v_without_targets,
        x_without_targets,
        w_without_targets,
        l2l_without_targets,
        v_without_sources,
        w_without_sources,
        m2m_without_sources,
        reads_left_out,
    ];
    let mut total = [0usize; 9];
    comm.all_reduce_into(&local[..], &mut total[..], SystemOperation::sum());
    total
}
