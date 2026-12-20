//! Public-API regression tests. Keep MPI initialization in one test: MPI cannot
//! be initialized again after finalization within the same process.
use std::{borrow::Borrow, collections::HashMap, ops::Range};

use mpi::{collective::SystemOperation, topology::SimpleCommunicator, traits::*};
use rlst::{
    distributed_tools::{GhostCommunicator, all_to_allv, array_tools::gather_to_all},
    rlst_dynamic_array,
};
use tetraleaf_octree::{
    Octree, OctreeOptions, PhysicalBox,
    constants::DEEPEST_LEVEL,
    morton,
    morton::is_ancestor,
    octree::{KeyType, PartitionMap},
    points_to_morton,
};
use tetraleaf_plan::{
    empty::EmptyBoxes,
    evaluator::{Evaluator, ExchangeOptions},
    exchange::{
        self, ExchangeError, LocalExchange, MultipoleBuffers, MultipoleExchange, MultipoleRouting,
        ReductionExchange, SourceExchange, TOP_MAX_BOXES, TOP_READER_FRACTION, TopCap, TopExchange,
    },
    global::{GlobalBox, GlobalLocals},
    index::BoxIndex,
    interaction_manager::V_LIST_DIRECTIONS,
    lists::{GroupedCsr, offset_index},
    near::{LeafCounts, LeafPair, NearPairs, NearRule, VPair},
    operator::{
        FmmOperator, FmmSizes, HostData, L2l, L2p, M2l, M2m, M2p, P2l, P2m, P2p, PairOperator,
        PerPair, UpwardPass,
    },
    plan::{Plan, PlanError, PlanRules},
    redistribute::{Redistribution, RedistributionError},
    store::{LeafSliceMut, LeafStore, LevelBuffers},
};

mod common;
mod empty;
mod evaluator;
mod exchanges;
mod global_locals;
mod near;
mod oracle;
mod plan;
mod recorder;
mod redistribution;
use common::*;
use empty::*;
use evaluator::*;
use exchanges::*;
use global_locals::*;
use near::*;
use oracle::*;
use plan::*;
use recorder::*;
use redistribution::*;

#[test]
fn distributed_tree_regressions() {
    let universe = mpi::initialize().expect("this test owns MPI initialization");
    let comm = universe.world();
    let rank = comm.rank() as usize;
    let cloud: Vec<_> = (0..48)
        .map(|i| {
            let j = i + 17 * rank;
            [
                ((13 * j + 7) % 97) as f64 / 97.0,
                ((29 * j + 3) % 89) as f64 / 89.0,
                ((11 * j + 5) % 83) as f64 / 83.0,
            ]
        })
        .collect();
    let mut reversed = cloud.clone();
    reversed.reverse();
    // A dense blob filling the 64 level-6 cells of one level-4 cell. Next to the
    // sparse cloud it forces a strongly graded tree, so local leaves meet much
    // coarser remote neighbours and the V- and W-lists reach deep into other
    // ranks. The blob sits in a different, well separated level-4 cell on every
    // rank — a rank-independent blob would collapse into a single owner's
    // subdomain and lose the per-rank deep/shallow contrast.
    let blob: Vec<[f64; 3]> = {
        // Eight level-6 cells per step, so the blobs never touch, and an offset of
        // 0.005 keeps the points off the cell boundaries.
        let corner = |n: usize| 0.005 + (n % 8) as f64 / 8.0;
        let origin = [corner(rank), corner(3 * rank + 1), corner(5 * rank + 2)];
        (0..64usize)
            .map(|i| {
                let coordinate = |k: usize, d: usize| origin[d] + (k % 4) as f64 / 64.0;
                [
                    coordinate(i, 0),
                    coordinate(i / 4, 1),
                    coordinate(i / 16, 2),
                ]
            })
            .collect()
    };
    let graded: Vec<[f64; 3]> = cloud.iter().chain(blob.iter()).copied().collect();
    let mut cases = vec![
        (
            "unsorted unequal populations",
            cloud.clone(),
            reversed[..31].to_vec(),
            6,
            8,
        ),
        ("identical populations", cloud.clone(), cloud.clone(), 6, 8),
        (
            "coarse refinement cap",
            cloud.clone(),
            reversed.clone(),
            2,
            2,
        ),
        (
            "large leaf capacity",
            cloud.clone(),
            reversed.clone(),
            6,
            10000,
        ),
        (
            "duplicate keys",
            vec![[0.125; 3]; 17],
            vec![[0.875; 3]; 9],
            3,
            4,
        ),
        (
            "single point per population",
            vec![[0.125; 3]],
            vec![[0.875; 3]],
            3,
            4,
        ),
        ("no sources", vec![], cloud.clone(), 4, 8),
        ("no targets", cloud.clone(), vec![], 4, 8),
        (
            "uneven rank populations",
            cloud[..(rank % cloud.len()) + 1].to_vec(),
            reversed[..(rank % 5) + 2].to_vec(),
            4,
            8,
        ),
        (
            "graded corner blob",
            graded,
            reversed.iter().chain(blob.iter()).copied().collect(),
            6,
            1,
        ),
        (
            "dense max-level leaf",
            if rank == 0 {
                cloud
                    .iter()
                    .copied()
                    .chain([[0.3, 0.6, 0.4]; 1000])
                    .collect()
            } else {
                cloud.clone()
            },
            reversed.clone(),
            5,
            8,
        ),
        (
            "empty input ranks",
            if rank == 0 { cloud.clone() } else { vec![] },
            if rank + 1 == comm.size() as usize {
                reversed.clone()
            } else {
                vec![]
            },
            4,
            8,
        ),
    ];
    // With many ranks the replicated top can carry every level-2
    // multipole of the clouds above. Split two opposite octants, with
    // four occupied leaves in all. Once the top requires more than four
    // readers, their far pairs exercise the ordinary multipole exchange
    // and its omission of levels 0..3 under the zero-level rule.
    if (comm.size() as usize).div_ceil(TOP_READER_FRACTION) > 4 {
        cases.push((
            "sparse level-2 readers",
            vec![[0.125; 3], [0.375; 3]],
            vec![[0.625; 3], [0.875; 3]],
            2,
            1,
        ));
    }
    // The chunks the narrow forwarding tree forwarded over every scenario, summed over the
    // ranks (Phase 5S T8s).
    let mut tree_forwarded = 0usize;
    let mut zero_left_out = 0usize;
    let mut top_left_out = 0usize;
    // The held boxes outside the local windows and the ghosts, over every scenario, on this
    // rank (Helmholtz CH8.1d).
    let mut outside_windows = [0usize; 2];
    // The near rule's W and X pairs kept and converted, and the converted ghost leaves,
    // over every scenario, summed over the ranks (Phase 6 T12).
    let mut near_totals = [0usize; 5];
    let mut near_v_totals = [0usize; 4];
    let mut empty_totals = [0usize; 9];
    // The assigned `Global` locals (Helmholtz CH8.6a): per-rank counts, alone and with the
    // empty-box rule (`GlobalCounts`).
    let mut global_totals: GlobalCounts = [0; 4];
    let mut global_empty_totals: GlobalCounts = [0; 4];
    for (name, sources, targets, max_level, capacity) in cases {
        eprintln!("rank {rank}: {name}");
        // One tree serves both populations, as in an FMM with distinct
        // sources and targets. The ghost-children layer makes every list entry
        // a key of the tree.
        let mut fine_keys = keys(&sources);
        fine_keys.extend(keys(&targets));
        let options = OctreeOptions::new()
            .with_max_level(max_level)
            .with_max_fine_keys(capacity)
            .with_ghost_children(true);
        let octree = Octree::new(&fine_keys, options, &comm);
        let leaves = octree.leaf_keys();
        assert!(leaves.windows(2).all(|pair| pair[0] < pair[1]));

        // The oracle needs the global tree, so the gather is entered by every rank.
        let mut global_leaves = gather_to_all(leaves, &comm);
        global_leaves.sort_unstable();
        assert!(morton::is_complete_linear_and_balanced(&global_leaves));
        // The index-form plan, against the oracle. Building it is collective.
        let plan =
            Plan::new(&octree).unwrap_or_else(|error| panic!("rank {rank}: {name}: {error}"));
        let held = held_keys(&plan);
        let oracle = oracle_of(&held, &global_leaves, octree.coarse_tree_leafs());
        check_plan(
            name,
            &held,
            &oracle,
            &plan,
            octree.coarse_tree_leafs(),
            |key| computes(&octree, &held, key),
            None,
        );
        // The held set is H, the locally essential keys (Phase 5S T5).
        let [essential, top] = check_held_keys(name, &comm, &held, &octree, &global_leaves);
        let mut most = [0usize; 2];
        comm.all_reduce_into(&[essential, top][..], &mut most[..], SystemOperation::max());
        if rank == 0 && name == "graded corner blob" {
            println!(
                "held keys on {} ranks, {name}, max over the ranks: H {}, top-tree keys of H {}",
                comm.size(),
                most[0],
                most[1]
            );
        }
        // The graded tree has `Global` boxes on every rank count and spreads its lists
        // over several ranks, so the global pass and the ghost leaves are exercised.
        let local_pairs: usize = plan.levels().iter().map(|l| l.m2m_global().len()).sum();
        let mut global_pairs = 0usize;
        comm.all_reduce_into(&local_pairs, &mut global_pairs, SystemOperation::sum());
        let mut ghost_leaves = 0usize;
        comm.all_reduce_into(
            &plan.index().leaves().ghosts().len(),
            &mut ghost_leaves,
            SystemOperation::sum(),
        );
        // Every `Global` box is a shared ancestor (Phase 5S T5), so P2 drops no row.
        let local_pruned = held
            .keys()
            .filter(|&&key| !needs_local(&held, octree.coarse_tree_leafs(), key))
            .count();
        let mut pruned = 0usize;
        comm.all_reduce_into(&local_pruned, &mut pruned, SystemOperation::sum());
        if name == "graded corner blob" {
            assert!(global_pairs > 0, "{name}: no global M2M pair");
            assert!(
                comm.size() == 1 || ghost_leaves > 0,
                "{name}: no ghost leaf"
            );
        }
        // (On one rank the root is the block, `Global` and without rows.)
        if comm.size() > 1 {
            assert_eq!(pruned, 0, "{name}: a `Global` box without downward rows");
        }

        // The exchanges. Sources: counts of one, counts from a hash of the key (zeros
        // included), and the real source points per leaf.
        let mut source_points = gather_to_all(&keys(&sources), &comm);
        source_points.sort_unstable();
        let ones = check_source_exchange(name, &comm, &plan, |_| 1).total(&comm);
        let hashed = check_source_exchange(name, &comm, &plan, hashed_count).total(&comm);
        let points =
            check_source_exchange(name, &comm, &plan, |key| points_in(&source_points, key))
                .total(&comm);
        // One ghost key per ghost leaf, whatever the counts.
        assert_eq!(ones.keys, ghost_leaves, "{name}: source ghost keys");
        assert_eq!(ones.values, ghost_leaves * SOURCE_POINT_SIZE, "{name}");
        assert_eq!(hashed.keys, ghost_leaves, "{name}: source ghost keys");
        assert_eq!(points.keys, ghost_leaves, "{name}: source ghost keys");
        // Multipole sizes per level: uniform in one scenario, growing with the level in
        // the others.
        let sizes: Vec<usize> = (0..plan.nlevels())
            .map(|level| {
                if name == "identical populations" {
                    3
                } else {
                    level + 1
                }
            })
            .collect();
        let (reduction, reduced) = check_reduction(name, &octree, &held, &plan, (&sizes, 0), None);
        let reduced = reduced.total(&comm);
        for level in 0..plan.nlevels() {
            let index = plan.index();
            outside_windows[0] += index.len(level) - plan.local_window(level).len();
            outside_windows[1] += (0..index.len(level))
                .filter(|&i| index.kind(level, i).is_ghost())
                .count();
        }
        let (top, top_size) = check_top(
            name,
            &octree,
            &held,
            &oracle,
            &plan,
            &sizes,
            (&reduction, TopCap::default()),
        );
        top_left_out += check_top_caps(
            name,
            &octree,
            (&held, &oracle),
            &plan,
            &sizes,
            (&reduction, &top),
        );
        let (multipoles, forwarded) = check_multipole_exchange(
            name,
            &octree,
            &held,
            &oracle,
            &plan,
            &sizes,
            (&reduction, &top),
        );
        let multipoles = multipoles.total(&comm);
        tree_forwarded += forwarded;
        // The zero levels (Helmholtz CH2.3e): fewer multipoles received than without.
        let zeroed_multipoles = check_zero_levels(name, &octree, (&held, &oracle), &plan, &sizes);
        assert!(
            zeroed_multipoles.keys <= multipoles.keys,
            "{name}: more multipoles received with zero levels"
        );
        zero_left_out += multipoles.keys - zeroed_multipoles.keys;
        if comm.size() > 1 && name == "graded corner blob" {
            assert!(
                ones.keys > 0 && multipoles.keys > 0,
                "{name}: no ghost exchanged"
            );
        }
        if name == "dense max-level leaf" {
            let leaves = plan.index().leaves();
            let local_max = (0..leaves.nlocal())
                .map(|j| points_in(&source_points, leaves.key(j)))
                .max()
                .unwrap_or(0);
            let mut dense = 0usize;
            comm.all_reduce_into(&local_max, &mut dense, SystemOperation::max());
            assert!(dense >= 1000, "{name}: the dense leaf holds {dense} points");
        }
        if rank == 0 && (name == "graded corner blob" || name == "dense max-level leaf") {
            println!(
                "traffic on {} ranks, {name}: ghost keys / values received, summed over ranks",
                comm.size()
            );
            println!("  sources, counts of one:  {ones:?}");
            println!("  sources, hashed counts:  {hashed:?}");
            println!("  sources, source points:  {points:?}");
            println!("  reduction:               {reduced:?}");
            println!("  multipoles:              {multipoles:?}");
            println!(
                "  replicated top, per rank: {top_size:?} (threshold {})",
                top.threshold()
            );
        }

        // The evaluator: determinism with variable counts, the bits of one rank, and the
        // batches it issues.
        check_repeated_evaluation(name, &comm, &plan);
        check_against_one_rank(
            name,
            &octree,
            &plan,
            &fine_keys,
            options,
            None,
            TopCap::default(),
        );
        // The assigned `Global` locals (Helmholtz CH8.6a), alone.
        let single_comm = SimpleCommunicator::self_comm();
        let single = Octree::new(&gather_to_all(&fine_keys, &comm), options, &single_comm);
        let one = Plan::new(&single).unwrap_or_else(|error| panic!("{name}: one rank: {error}"));
        let counts = check_global_locals(name, &octree, (&plan, &one), PlanRules::default());
        for (total, n) in global_totals.iter_mut().zip(counts) {
            *total += n;
        }
        // Under a cap of half R's boxes (Helmholtz CH8.1b; with a byte cap no smaller than
        // any buffer, the largest one agreed, so that the integer thresholds apply whatever
        // the operator's sizes):
        // the one-rank bits and the batches and events of a top the exchange completes.
        let half = TopCap {
            boxes: top.keys().len() / 2,
            bytes: Some(i64::MAX as usize),
        };
        let half_name = &format!("{name}, half top");
        check_against_one_rank(half_name, &octree, &plan, &fine_keys, options, None, half);
        // Under half the bytes of the evaluator's own uncapped buffer: a byte cap that binds.
        let bytes = TopCap {
            bytes: Some(mixer_top_bytes(&plan, &comm) / 2),
            ..TopCap::default()
        };
        let bytes_name = &format!("{name}, half the top's bytes");
        check_against_one_rank(bytes_name, &octree, &plan, &fine_keys, options, None, bytes);
        for overlapped in [false, true] {
            check_batches(
                half_name,
                &octree,
                (&oracle, None),
                &plan,
                overlapped,
                capped(default_routing(&comm), half),
            );
        }
        check_batches(
            name,
            &octree,
            (&oracle, None),
            &plan,
            false,
            default_routing(&comm),
        );
        // The evaluator under zero levels (Helmholtz CH2.3e): the same batches, the events'
        // lists those of exchanges built with them.
        check_batches(
            &format!("{name}, zero levels"),
            &octree,
            (&oracle, None),
            &plan,
            false,
            zeroed(default_routing(&comm), 3),
        );
        check_batches(
            name,
            &octree,
            (&oracle, None),
            &plan,
            true,
            default_routing(&comm),
        );
        let narrow = &format!("{name}, narrow tree");
        check_batches(
            narrow,
            &octree,
            (&oracle, None),
            &plan,
            false,
            narrow_tree(&comm),
        );
        check_batches(
            narrow,
            &octree,
            (&oracle, None),
            &plan,
            true,
            narrow_tree(&comm),
        );
        // The buffers shared between the levels (Helmholtz CH8.8): the same calls, pairs,
        // groupings, events and lists, blocking.
        check_batches(
            &format!("{name}, shared buffers"),
            &octree,
            (&oracle, None),
            &plan,
            false,
            shared(default_routing(&comm)),
        );
        check_batches(
            &format!("{name}, narrow tree, shared buffers"),
            &octree,
            (&oracle, None),
            &plan,
            false,
            shared(narrow_tree(&comm)),
        );

        // The near rule (Phase 6 T12, C6.9), with counts per leaf from the scenario's points.
        let mut target_points = gather_to_all(&keys(&targets), &comm);
        target_points.sort_unstable();
        let pairs = check_near_rule(
            name,
            &octree,
            (&held, &oracle, &global_leaves),
            &plan,
            (&source_points, &target_points),
            (&fine_keys, options),
        );
        for (total, count) in near_totals.iter_mut().zip(pairs) {
            *total += count;
        }
        // With V pairs (Helmholtz CH4.0d2), on the counts of every held box.
        let pairs = check_near_v_rule(
            name,
            &octree,
            (&held, &oracle, &global_leaves),
            &plan,
            (&source_points, &target_points),
            (&fine_keys, options),
        );
        for (total, count) in near_v_totals.iter_mut().zip(pairs) {
            *total += count;
        }

        // The empty-box rule (Helmholtz CH4.0d1), with the subtrees' points.
        let left_out = check_empty_boxes(
            name,
            &octree,
            (&held, &oracle),
            &plan,
            (&source_points, &target_points),
            (&fine_keys, options),
        );
        for (total, count) in empty_totals.iter_mut().zip(left_out) {
            *total += count;
        }
        // The assigned `Global` locals with the empty-box rule (Helmholtz CH8.6a; the Helmholtz
        // FMM's rules), against the plans of the empty-box rule alone.
        {
            let points = (&source_points[..], &target_points[..]);
            let index = BoxIndex::of_octree(&octree)
                .unwrap_or_else(|error| panic!("{name}: index: {error}"));
            let counts = box_counts(name, &octree, &index, points);
            let empty = PlanRules {
                empty_boxes: Some(&counts),
                ..PlanRules::default()
            };
            let base = Plan::with_rules_on(&octree, index, &empty)
                .unwrap_or_else(|error| panic!("{name}: empty boxes: {error}"));
            let single_comm = SimpleCommunicator::self_comm();
            let single = Octree::new(&gather_to_all(&fine_keys, &comm), options, &single_comm);
            let one_index = BoxIndex::of_octree(&single)
                .unwrap_or_else(|error| panic!("{name}: one rank, index: {error}"));
            let one_counts = box_counts(name, &single, &one_index, points);
            let one_rules = PlanRules {
                empty_boxes: Some(&one_counts),
                ..PlanRules::default()
            };
            let one = Plan::with_rules_on(&single, one_index, &one_rules)
                .unwrap_or_else(|error| panic!("{name}: one rank, empty boxes: {error}"));
            let empty_name = &format!("{name}, empty boxes");
            let counts = check_global_locals(empty_name, &octree, (&base, &one), empty);
            for (total, n) in global_empty_totals.iter_mut().zip(counts) {
                *total += n;
            }
        }

        // The redistribution of the sources and of the targets, from every input
        // distribution of the scenario's global points (every rank's, in rank order).
        let global_sources = gather_to_all(&keys(&sources), &comm);
        let global_targets = gather_to_all(&keys(&targets), &comm);
        check_redistribution(name, &octree, &plan, "sources", &global_sources);
        check_redistribution(name, &octree, &plan, "targets", &global_targets);
        check_redistribution_errors(name, &octree, &plan, &global_sources);
    }
    if rank == 0 {
        println!(
            "narrow forwarding tree on {} ranks: {tree_forwarded} chunks forwarded",
            comm.size()
        );
    }
    // The local windows (Helmholtz CH8.1d): no ghost holds a local, so every rank leaves at
    // least its ghosts out of its windows; on several ranks there are ghosts.
    let mut windows = [0usize; 2];
    comm.all_reduce_into(
        &outside_windows[..],
        &mut windows[..],
        SystemOperation::sum(),
    );
    if rank == 0 {
        println!(
            "local windows on {} ranks: {} held boxes outside them, {} ghosts",
            comm.size(),
            windows[0],
            windows[1]
        );
    }
    let short = u64::from(outside_windows[0] < outside_windows[1]);
    let mut any_short = 0u64;
    comm.all_reduce_into(&short, &mut any_short, SystemOperation::max());
    assert_eq!(any_short, 0, "a rank holds a ghost's local");
    if comm.size() > 1 {
        assert!(windows[1] > 0, "no ghost on several ranks");
    }
    // The zero levels (Helmholtz CH2.3e): on several ranks levels 0..3 hold multipoles the
    // exchange would otherwise move in some scenario.
    if rank == 0 {
        println!(
            "zero levels on {} ranks: {zero_left_out} multipoles left out under 3 zero levels",
            comm.size()
        );
    }
    if comm.size() > 1 {
        assert!(zero_left_out > 0, "the zero levels left no multipole out");
    }
    // The byte cap (Helmholtz CH8.1b): from 4 ranks R holds boxes in some scenario, and half
    // its bytes leave some of them out.
    if rank == 0 {
        println!(
            "replicated top on {} ranks: {top_left_out} boxes left out under half the bytes",
            comm.size()
        );
    }
    if (4..=8).contains(&comm.size()) {
        assert!(top_left_out > 0, "the half byte cap left no box out of R");
    }
    // From 4 ranks some box of the scenarios has three readers or more; at many ranks the
    // scenarios' few points per rank may leave none below R.
    if (4..=8).contains(&comm.size()) {
        assert!(tree_forwarded > 0, "the narrow tree forwarded nothing");
    }
    // The near rule converted and kept pairs of both lists, and on several ranks named a
    // ghost leaf for a converted W pair.
    if rank == 0 {
        println!(
            "near rule on {} ranks: W pairs of leaves {}, converted {}; X pairs of leaves {}, \
             converted {}; converted ghost W leaves {}",
            comm.size(),
            near_totals[0],
            near_totals[1],
            near_totals[2],
            near_totals[3],
            near_totals[4]
        );
    }
    assert!(
        0 < near_totals[1]
            && near_totals[1] < near_totals[0]
            && 0 < near_totals[3]
            && near_totals[3] < near_totals[2],
        "the near rule converted nothing or everything: {near_totals:?}"
    );
    if comm.size() > 1 {
        assert!(near_totals[4] > 0, "no converted ghost W leaf");
    }
    // With V pairs: some converted and some kept; on several ranks some converted V entry
    // a ghost leaf.
    if rank == 0 {
        println!(
            "near rule with V on {} ranks: V pairs of leaves {}, converted {}; converted ghost \
             V leaves {}; multipoles from other ranks no longer read {}",
            comm.size(),
            near_v_totals[0],
            near_v_totals[1],
            near_v_totals[2],
            near_v_totals[3]
        );
    }
    assert!(
        0 < near_v_totals[1] && near_v_totals[1] < near_v_totals[0],
        "the V rule converted nothing or everything: {near_v_totals:?}"
    );
    if comm.size() > 1 {
        assert!(near_v_totals[2] > 0, "no converted ghost V leaf");
    }
    // The empty-box rule left out every kind of entry over the scenarios.
    if rank == 0 {
        println!(
            "empty-box rule on {} ranks, summed over the scenarios and ranks: boxes without \
             targets {}, their V {}, X {}, W {}, L2L {}; entries without sources: V {}, W {}, \
             M2M {}",
            comm.size(),
            empty_totals[0],
            empty_totals[1],
            empty_totals[2],
            empty_totals[3],
            empty_totals[4],
            empty_totals[5],
            empty_totals[6],
            empty_totals[7]
        );
    }
    assert!(
        empty_totals[..8].iter().all(|&n| n > 0),
        "the empty-box rule left out no entry of some kind: {empty_totals:?}"
    );
    // On several ranks some multipole from another rank is no longer read.
    if rank == 0 {
        println!(
            "empty-box rule on {} ranks: {} multipoles from other ranks no longer read",
            comm.size(),
            empty_totals[8]
        );
    }
    if comm.size() > 1 {
        assert!(
            empty_totals[8] > 0,
            "the rule left out no multipole from another rank"
        );
    }

    // The owned top tree against one rank on the cube and the Plummer sphere (Phase 5S T5):
    // 200 points per rank, generated by index, each rank its own range.
    let nranks = comm.size() as usize;
    for (name, points) in [
        ("cube", cube(200 * rank..200 * (rank + 1))),
        ("Plummer sphere", plummer(200 * rank..200 * (rank + 1))),
    ] {
        eprintln!("rank {rank}: {name}");
        let fine_keys = keys(&points);
        let options = OctreeOptions::new()
            .with_max_level(8)
            .with_max_fine_keys(16)
            .with_ghost_children(true);
        let octree = Octree::new(&fine_keys, options, &comm);
        let plan =
            Plan::new(&octree).unwrap_or_else(|error| panic!("rank {rank}: {name}: {error}"));
        let formed = check_against_one_rank(
            name,
            &octree,
            &plan,
            &fine_keys,
            options,
            None,
            TopCap::default(),
        );
        let single_comm = SimpleCommunicator::self_comm();
        let single = Octree::new(&gather_to_all(&fine_keys, &comm), options, &single_comm);
        let one = Plan::new(&single).unwrap_or_else(|error| panic!("{name}: one rank: {error}"));
        let counts = check_global_locals(name, &octree, (&plan, &one), PlanRules::default());
        for (total, n) in global_totals.iter_mut().zip(counts) {
            *total += n;
        }
        let mut total = 0usize;
        comm.all_reduce_into(&formed, &mut total, SystemOperation::sum());
        let mut deepest = 0usize;
        comm.all_reduce_into(
            &plan.reduction_levels().len(),
            &mut deepest,
            SystemOperation::max(),
        );
        if rank == 0 {
            println!(
                "{name} on {nranks} ranks: {total} `Global` multipoles formed on their owners, \
                 {deepest} reduction levels, all bit for bit one rank's"
            );
        }
    }

    // The assigned `Global` locals (Helmholtz CH8.6a): on several ranks some shared ancestor
    // is left to another rank and (alone) some local is copied; from 4 ranks, also with the
    // empty-box rule, some local is copied, some copy lies on level 3 or deeper and some
    // assigned box reads a copied parent (the copies chain).
    for (label, totals) in [
        ("alone", global_totals),
        ("with empty boxes", global_empty_totals),
    ] {
        let mut global = [0usize; 4];
        comm.all_reduce_into(&totals[..], &mut global[..], SystemOperation::sum());
        if rank == 0 {
            println!(
                "assigned `Global` locals on {nranks} ranks, {label}: {} shared ancestors left to \
                 another rank, {} locals copied ({} on level 3 or deeper), {} assigned boxes \
                 reading a copied parent, all bit for bit one rank's",
                global[0], global[1], global[2], global[3]
            );
        }
        // With the empty-box rule a box left to another rank may have no reader (at 2 ranks the
        // one left box's children have no targets), so its copies are asserted from 4 ranks.
        let copies_from = if label == "alone" { 2 } else { 4 };
        if nranks > 1 {
            assert!(
                global[0] > 0,
                "{label}: no `Global` box left to another rank: {global:?}"
            );
        }
        if nranks >= copies_from {
            assert!(global[1] > 0, "{label}: no local copied: {global:?}");
        }
        if nranks >= 4 {
            assert!(
                global[2] > 0 && global[3] > 0,
                "{label}: no copy on level 3 or deeper, or no chained copy: {global:?}"
            );
        }
    }
}
