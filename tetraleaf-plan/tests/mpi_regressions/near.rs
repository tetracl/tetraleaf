//! The near rule (Phase 6 T12, `check_near_rule`) and with V pairs (Helmholtz CH4.0d2,
//! `check_near_v_rule`).

use super::*;

/// The sorted fine keys of a scenario's sources and targets, over every rank.
pub type ScenarioPoints<'a> = (&'a [u64], &'a [u64]);

/// A rule of the plan that a scenario's one-rank comparison applies.
#[derive(Clone, Copy, Debug)]
pub enum ScenarioRule {
    /// The near rule with [`near_predicate`] (Phase 6 T12).
    Near,
    /// The empty-box rule (Helmholtz CH4.0d1).
    EmptyBoxes,
    /// The near rule with [`near_predicate`] and the V pairs of [`near_v_predicate`]
    /// (Helmholtz CH4.0d2), on the counts of `LeafCounts::exchange_with_boxes`.
    NearV,
}

/// The predicate of the near-rule checks (Phase 6 T12): kernel-agnostic, and converting
/// some pairs of each list and keeping others.
pub fn near_predicate(pair: LeafPair) -> bool {
    match pair {
        LeafPair::W { sources, .. } => sources % 3 != 1,
        LeafPair::X { targets, .. } => targets % 2 == 0,
    }
}

/// The V predicate of the near-rule checks (Helmholtz CH4.0d2): kernel-agnostic, and
/// converting some pairs and keeping others.
pub fn near_v_predicate(pair: VPair) -> bool {
    (pair.sources * 7 + pair.targets) % 3 != 1
}

/// The near rule's counts on `plan` (without a rule): every local leaf's points of the
/// scenario, and the W rows' ghost leaves' from their owners. Collective.
pub fn near_counts<C: CommunicatorCollectives>(
    name: &str,
    comm: &C,
    plan: &Plan,
    (sources, targets): ScenarioPoints<'_>,
) -> LeafCounts {
    let leaves = plan.index().leaves();
    let local = |points: &[u64]| -> Vec<usize> {
        (0..leaves.nlocal())
            .map(|j| points_in(points, leaves.key(j)))
            .collect()
    };
    LeafCounts::exchange(plan, comm, &local(sources), &local(targets))
        .unwrap_or_else(|error| panic!("{name}: near counts: {error}"))
}

/// The oracle lists with the conversions of [`near_predicate`] applied, from the true
/// counts of the scenario's points: a W entry of a local leaf that is a leaf, and an X
/// entry of a local leaf, that the predicate names move to the U-list (the near row
/// without the leaf itself). Also returns the [`NearPairs`] this rank's plan must report.
fn near_oracle(
    held: &HashMap<u64, KeyType>,
    oracle: &OracleLists,
    global_leaves: &[u64],
    (sources, targets): ScenarioPoints<'_>,
    v_pairs: bool,
) -> (OracleLists, NearPairs) {
    let mut pairs = NearPairs::default();
    let mut converted = OracleLists::new();
    for (&key, [u, v, w, x]) in oracle {
        if held[&key] != KeyType::LocalLeaf {
            converted.insert(key, [u.clone(), v.clone(), w.clone(), x.clone()]);
            continue;
        }
        let (mut u, mut v_kept, mut w_kept, mut x_kept) =
            (u.clone(), Vec::new(), Vec::new(), Vec::new());
        // With V pairs (Helmholtz CH4.0d2): a V entry that is a leaf moves to the U-list
        // where [`near_v_predicate`] holds.
        for &s in v {
            if v_pairs && global_leaves.binary_search(&s).is_ok() {
                pairs.v_leaf_pairs += 1;
                if near_v_predicate(VPair {
                    target: key,
                    source: s,
                    sources: points_in(sources, s),
                    targets: points_in(targets, key),
                }) {
                    pairs.v_converted += 1;
                    u.push(s);
                    continue;
                }
            }
            v_kept.push(s);
        }
        for &s in w {
            if global_leaves.binary_search(&s).is_ok() {
                pairs.w_leaf_pairs += 1;
                if near_predicate(LeafPair::W {
                    target: key,
                    source: s,
                    sources: points_in(sources, s),
                }) {
                    pairs.w_converted += 1;
                    u.push(s);
                    continue;
                }
            }
            w_kept.push(s);
        }
        for &t in x {
            pairs.x_leaf_pairs += 1;
            if near_predicate(LeafPair::X {
                target: key,
                source: t,
                targets: points_in(targets, key),
            }) {
                pairs.x_converted += 1;
                u.push(t);
            } else {
                x_kept.push(t);
            }
        }
        u.sort_unstable();
        converted.insert(key, [u, v_kept, w_kept, x_kept]);
    }
    (converted, pairs)
}

/// Check the near rule (Phase 6 T12, C6.9; `tetraleaf_plan::near`) on a scenario, with the
/// counts of its points: the counts the rule reads are the leaves' points, the ghost
/// leaves of the W rows' from their owners; the plan with [`near_predicate`] has the
/// oracle's lists with the conversions applied ([`near_oracle`]) and passes every check of
/// [`check_plan`], its ghost leaves among them; the source exchange delivers every ghost
/// leaf, the converted W entries included, with its owner's count; the reduction, the
/// replicated top and the multipole exchange follow the converted rows; the evaluator
/// issues every converted pair as P2P and no M2P or P2L for it, and gives one rank's bits
/// on a one-rank plan of the same rule; and a rule that converts nothing gives the plan of
/// `Plan::new`. Returns the W and X pairs of leaves and the converted ones, and the
/// converted ghost W leaves, summed over the ranks. Collective.
pub fn check_near_rule<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    (held, oracle, global_leaves): (&HashMap<u64, KeyType>, &OracleLists, &[u64]),
    plan: &Plan,
    points: ScenarioPoints<'_>,
    (fine_keys, options): (&[u64], OctreeOptions),
) -> [usize; 5] {
    let comm = octree.comm();
    let rule_name = &format!("{name}, near rule");
    let index = plan.index();
    let counts = near_counts(name, comm, plan, points);
    for level in 0..index.nlevels() {
        let w = plan.level(level).w();
        for &s in w.entries() {
            let (key, kind) = (
                index.key(level + 1, s as usize),
                index.kind(level + 1, s as usize),
            );
            if matches!(kind, KeyType::LocalLeaf | KeyType::GhostLeaf(_)) {
                assert_eq!(
                    counts.sources(key),
                    Some(points_in(points.0, key)),
                    "{rule_name}: the source count of W leaf {key}"
                );
            }
        }
    }
    let rule_plan = Plan::with_rules(
        octree,
        &PlanRules {
            near: Some(&NearRule::new(&counts, &near_predicate)),
            ..PlanRules::default()
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    let (rule_oracle, pairs) = near_oracle(held, oracle, global_leaves, points, false);
    check_plan(
        rule_name,
        held,
        &rule_oracle,
        &rule_plan,
        octree.coarse_tree_leafs(),
        |key| computes(octree, held, key),
        None,
    );
    assert_eq!(
        rule_plan.near_pairs(),
        pairs,
        "{rule_name}: pairs converted"
    );

    // The ghost leaves that only a converted W pair names.
    let named: Vec<u64> = plan
        .index()
        .leaves()
        .ghosts()
        .map(|j| plan.index().leaf_key(j))
        .collect();
    let leaves = rule_plan.index().leaves();
    let ghost_w = leaves
        .ghosts()
        .filter(|&j| named.binary_search(&leaves.key(j)).is_err())
        .count();
    let points_of = |key| points_in(points.0, key);
    check_source_exchange(rule_name, comm, &rule_plan, points_of);

    let sizes: Vec<usize> = (0..rule_plan.nlevels()).map(|level| level + 1).collect();
    let (reduction, _) = check_reduction(rule_name, octree, held, &rule_plan, (&sizes, 0), None);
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
    check_batches(
        rule_name,
        octree,
        (&rule_oracle, None),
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
        Some((ScenarioRule::Near, points)),
        TopCap::default(),
    );

    // Without the rule nothing changes: a rule that converts nothing gives `Plan::new`'s
    // plan.
    let never = |_: LeafPair| false;
    let unchanged = Plan::with_rules(
        octree,
        &PlanRules {
            near: Some(&NearRule::new(&counts, &never)),
            ..PlanRules::default()
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    assert_eq!(unchanged.index(), plan.index(), "{name}: never converted");
    assert_eq!(unchanged.levels(), plan.levels(), "{name}: never converted");

    let local = [
        pairs.w_leaf_pairs,
        pairs.w_converted,
        pairs.x_leaf_pairs,
        pairs.x_converted,
        ghost_w,
    ];
    let mut total = [0usize; 5];
    comm.all_reduce_into(&local[..], &mut total[..], SystemOperation::sum());
    total
}

/// The distinct multipoles `plan`'s V and W rows read that this rank does not compute
/// (through any exchange), by key.
pub fn remote_reads(plan: &Plan) -> Vec<u64> {
    let index = plan.index();
    let mut keys: Vec<u64> = (0..plan.nlevels())
        .flat_map(|level| {
            let lists = plan.level(level);
            let v = lists.v().sources().iter().map(move |&j| (level, j));
            let w = lists.w().entries().iter().map(move |&j| (level + 1, j));
            v.chain(w)
        })
        .filter(|&(level, j)| !plan.computes(level, j as usize))
        .map(|(level, j)| index.key(level, j as usize))
        .collect();
    keys.sort_unstable();
    keys.dedup();
    keys
}

/// Check the near rule with V pairs (Helmholtz CH4.0d2; `NearRule::with_v_pairs`) on a
/// scenario, with [`near_predicate`] and [`near_v_predicate`] on the counts of
/// `LeafCounts::exchange_with_boxes` (every V row's ghost leaf's from its owner): the plan
/// of one build on `BoxIndex::of_octree` is `Plan::with_rules`' with the same rule;
/// it has the oracle's lists with the W, X and V conversions applied ([`near_oracle`]) and
/// passes every check of [`check_plan`], its ghost leaves among them; the source exchange
/// delivers every ghost leaf, the converted V entries included (a halo of up to three
/// leaves), with its owner's count; the reduction, the replicated top and the multipole
/// exchange follow the converted rows, and the multipoles this rank reads from others are
/// among those it reads without V pairs; the evaluator issues every converted pair as P2P
/// and no M2L for it, and gives one rank's bits on a one-rank plan of the same rule; and a
/// V predicate that converts nothing gives the plan of the rule without V pairs. Returns
/// the V pairs of leaves and the converted ones, the converted ghost V leaves and the
/// multipoles from other ranks no longer read, summed over the ranks. Collective.
pub fn check_near_v_rule<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    (held, oracle, global_leaves): (&HashMap<u64, KeyType>, &OracleLists, &[u64]),
    plan: &Plan,
    points: ScenarioPoints<'_>,
    (fine_keys, options): (&[u64], OctreeOptions),
) -> [usize; 4] {
    let comm = octree.comm();
    let rule_name = &format!("{name}, near rule with V");
    let index_of =
        BoxIndex::of_octree(octree).unwrap_or_else(|error| panic!("{name}: index: {error}"));
    let counts = box_counts(name, octree, &index_of, points);
    let rule = NearRule::new(&counts, &near_predicate).with_v_pairs(&near_v_predicate);
    let rules = PlanRules {
        near: Some(&rule),
        ..PlanRules::default()
    };
    let rule_plan = Plan::with_rules_on(octree, index_of.clone(), &rules)
        .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    let reference = Plan::with_rules(
        octree,
        &PlanRules {
            near: Some(&rule),
            ..PlanRules::default()
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    assert!(rule_plan == reference, "{rule_name}: the plan of one build");
    let (rule_oracle, pairs) = near_oracle(held, oracle, global_leaves, points, true);
    check_plan(
        rule_name,
        held,
        &rule_oracle,
        &rule_plan,
        octree.coarse_tree_leafs(),
        |key| computes(octree, held, key),
        None,
    );
    assert_eq!(
        rule_plan.near_pairs(),
        pairs,
        "{rule_name}: pairs converted"
    );

    // The ghost leaves that only a converted V pair names: not those of the rule without V.
    let without_v = Plan::with_rules(
        octree,
        &PlanRules {
            near: Some(&NearRule::new(&counts, &near_predicate)),
            ..PlanRules::default()
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    let named: Vec<u64> = without_v
        .index()
        .leaves()
        .ghosts()
        .map(|j| without_v.index().leaf_key(j))
        .collect();
    let leaves = rule_plan.index().leaves();
    let ghost_v = leaves
        .ghosts()
        .filter(|&j| named.binary_search(&leaves.key(j)).is_err())
        .count();
    let points_of = |key| points_in(points.0, key);
    check_source_exchange(rule_name, comm, &rule_plan, points_of);

    let sizes: Vec<usize> = (0..rule_plan.nlevels()).map(|level| level + 1).collect();
    let (reduction, _) = check_reduction(rule_name, octree, held, &rule_plan, (&sizes, 0), None);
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
    // The multipoles read from other ranks are among those read without V pairs.
    let (with_v, without) = (remote_reads(&rule_plan), remote_reads(&without_v));
    assert!(
        with_v.iter().all(|key| without.binary_search(key).is_ok()),
        "{rule_name}: a multipole read only with V pairs"
    );
    let reads_left_out = without.len() - with_v.len();
    check_batches(
        rule_name,
        octree,
        (&rule_oracle, None),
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
        Some((ScenarioRule::NearV, points)),
        TopCap::default(),
    );

    // A V predicate that converts nothing gives the rule's plan without V pairs, and with
    // no W or X conversion `Plan::new`'s.
    let never_v = |_: VPair| false;
    let unchanged = Plan::with_rules(
        octree,
        &PlanRules {
            near: Some(&NearRule::new(&counts, &near_predicate).with_v_pairs(&never_v)),
            ..PlanRules::default()
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    assert!(
        unchanged.index() == without_v.index() && unchanged.levels() == without_v.levels(),
        "{rule_name}: never converted"
    );
    let never = |_: LeafPair| false;
    let unchanged = Plan::with_rules(
        octree,
        &PlanRules {
            near: Some(&NearRule::new(&counts, &never).with_v_pairs(&never_v)),
            ..PlanRules::default()
        },
    )
    .unwrap_or_else(|error| panic!("{rule_name}: {error}"));
    assert!(
        unchanged.index() == plan.index() && unchanged.levels() == plan.levels(),
        "{rule_name}: nothing converted"
    );

    let local = [
        pairs.v_leaf_pairs,
        pairs.v_converted,
        ghost_v,
        reads_left_out,
    ];
    let mut total = [0usize; 4];
    comm.all_reduce_into(&local[..], &mut total[..], SystemOperation::sum());
    total
}
