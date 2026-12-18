//! The strategy rule and the tables on the node (Phase 5N T4).

use super::*;

/// The strategy code of `strategy`, for agreements over the ranks.
fn strategy_code(strategy: M2lStrategy) -> u8 {
    match strategy {
        M2lStrategy::Dense => 0,
        M2lStrategy::Classes => 1,
        M2lStrategy::Rotation => 2,
        M2lStrategy::Auto => 3,
        M2lStrategy::Batched => 4,
        M2lStrategy::PlaneWave => 5,
    }
}

/// Whether `value` is the same on every rank (an all-reduce of the minimum and one of the
/// maximum).
fn same_on_every_rank(value: u64, comm: &SimpleCommunicator) -> bool {
    let (mut least, mut most) = (0u64, 0u64);
    comm.all_reduce_into(&value, &mut least, SystemOperation::min());
    comm.all_reduce_into(&value, &mut most, SystemOperation::max());
    least == most
}

/// The rule of `M2lStrategy::Auto` on several ranks and the table loading with a cache
/// (module documentation, "The strategy rule and the tables on the node").
pub fn strategy_on_the_node(comm: &SimpleCommunicator, tally: &Tally) {
    let rank = comm.rank();
    let p = 4;
    let mut rng = SplitMix64::new(0x5a0de);
    let points = unit_cube_points(&mut rng, 600);
    let charges = random_charges(&mut rng, points.len());
    let (local_points, local_charges) = (share(&points, comm), share(&charges, comm));
    let sets = (&local_points[..], &local_points[..]);

    // The ranks per node as the test sees them: the largest `split_shared` size, and the
    // nodes (the ranks that are first on theirs).
    let node = comm.split_shared(rank);
    let mut ranks_per_node = 0usize;
    comm.all_reduce_into(
        &(node.size() as usize),
        &mut ranks_per_node,
        SystemOperation::max(),
    );
    let nodes = global_sum(usize::from(node.rank() == 0), comm);
    let first_on_node = node.rank() == 0;
    drop(node);

    let mut lines = Vec::new();
    for named in [M2lStrategy::Auto, M2lStrategy::Dense, M2lStrategy::Rotation] {
        let builder = FmmBuilder::<f64>::new(p).strategy(named);
        let (fmm, _) = evaluate_threaded(&builder, sets, &local_charges, &[], comm, tally)
            .expect("the FMM builds");
        let report = fmm.threading();
        assert_eq!(report.ranks_per_node, ranks_per_node, "rank {rank}");
        let want = if named == M2lStrategy::Auto {
            M2lStrategy::Auto.choose(&NodeContext::new(p, 8))
        } else {
            StrategyChoice::Named(named)
        };
        assert_eq!(report.m2l, Some(want), "rank {rank}, {named:?}");
        assert_eq!(fmm.strategy(), want.strategy(), "rank {rank}");
        assert_ne!(fmm.strategy(), M2lStrategy::Auto);
        if named == M2lStrategy::Auto {
            // The rule of Phase 6 T11: Batched at f64 p = 4.
            assert_eq!(fmm.strategy(), M2lStrategy::Batched, "rank {rank}");
        }
        let agreed = same_on_every_rank(u64::from(strategy_code(fmm.strategy())), comm)
            && same_on_every_rank(report.ranks_per_node as u64, comm)
            && same_on_every_rank(report.to_string().len() as u64, comm);
        assert!(
            agreed,
            "rank {rank}: the ranks resolve different strategies"
        );
        lines.push(format!("{named:?}: {want}"));
    }

    // A cold cache: a fresh directory, named by rank 0's process id.
    let mut id = u64::from(std::process::id());
    comm.process_at_rank(0).broadcast_into(&mut id);
    let dir = std::path::PathBuf::from(format!(
        "{}/mpi_exec_cold_cache_{id}",
        env!("CARGO_TARGET_TMPDIR")
    ));
    if rank == 0 {
        let _ = std::fs::remove_dir_all(&dir);
    }
    comm.barrier();
    let mut filled = Vec::new();
    for strategy in [M2lStrategy::Dense, M2lStrategy::Rotation] {
        let builder = FmmBuilder::<f64>::new(p).strategy(strategy);
        let mut cached = built(
            builder
                .clone()
                .table_cache(&dir)
                .build(sets.0, sets.1, comm),
            comm,
        )
        .expect("the FMM builds");
        let outcomes = cached.cache_outcomes();
        assert!(!outcomes.is_empty());
        let is_loaded = |outcome: &CacheOutcome| matches!(outcome, CacheOutcome::Loaded);
        let is_built = |outcome: &CacheOutcome| matches!(outcome, CacheOutcome::Built);
        // On several nodes that share the directory, a later node's first rank may load
        // what an earlier one stored.
        let fine = outcomes.iter().all(|(_, outcome)| {
            if first_on_node {
                is_built(outcome) || (nodes > 1 && is_loaded(outcome))
            } else {
                is_loaded(outcome)
            }
        });
        let built_here = outcomes.iter().filter(|(_, o)| is_built(o)).count();
        let builds = global_sum(built_here, comm);
        let wrong = global_sum(usize::from(!fine), comm);
        assert_eq!(
            wrong, 0,
            "rank {rank}: {strategy:?}: outcomes {outcomes:?} (first on its node: \
             {first_on_node})"
        );
        assert!(
            builds >= outcomes.len() && builds <= nodes * outcomes.len(),
            "{strategy:?}: {builds} families built on {nodes} node(s)"
        );
        // Every rank loads tables equal to a fresh build.
        let (loaded, loads) = Tables::<f64>::load_or_build(p, strategy, &TableCache::new(&dir));
        let equal =
            loads.iter().all(|(_, o)| is_loaded(o)) && loaded == Tables::<f64>::build(p, strategy);
        assert_eq!(
            global_sum(usize::from(!equal), comm),
            0,
            "rank {rank}: {strategy:?}: the cached tables differ from a build"
        );
        // And the cached build evaluates as the uncached one, bit for bit.
        let mut plain = built(builder.build(sets.0, sets.1, comm), comm).expect("the FMM builds");
        let a = cached.evaluate(&local_charges).expect("the FMM evaluates");
        let b = plain.evaluate(&local_charges).expect("the FMM evaluates");
        let differing = output_bits(&a)
            .iter()
            .zip(output_bits(&b))
            .filter(|(x, y)| **x != *y)
            .count();
        assert_eq!(
            global_sum(differing, comm),
            0,
            "{strategy:?}: cached against built"
        );
        filled.push(format!("{strategy:?} {builds} families built"));
    }
    comm.barrier();
    if rank == 0 {
        let _ = std::fs::remove_dir_all(&dir);
    }
    eprintln!(
        "rank {rank}: strategy rule: {ranks_per_node} rank(s) per node on {nodes} node(s); {}; \
         cold cache filled once per node ({}), every rank loading tables equal to a build",
        lines.join("; "),
        filled.join(", ")
    );
}
