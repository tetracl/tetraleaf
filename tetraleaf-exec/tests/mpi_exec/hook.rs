//! The host-data hook (Phase 5 T7): the shadow check of every evaluation, and the **host-data
//! hook** scenario.

use super::*;

/// The shadow evaluations [`check_shadow`] compared, for the closing line.
pub static SHADOW_CHECKS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// The shadow check of the host-data hook (Phase 5 T7, docs/design/distributed-fmm.md
/// §6.4; `shadow::check_fmm`): the plan's evaluator with a shadow of `fmm`'s operator that
/// learns of the evaluator's data movements only through its events gives, for every
/// `(charges, output)` in turn, the output of `fmm` bit for bit, by the blocking stages
/// and by the overlapped ones (Phase 5 T9) as `paths` says. The verdict is agreed on every
/// rank.
pub fn check_shadow<T: Stored + SimdScalar + Equivalence + Default>(
    sets: (&[[f64; 3]], &[[f64; 3]]),
    evaluations: &[(&[T], &Output<T>)],
    fmm: &Fmm<'_, T>,
    paths: &[bool],
    comm: &SimpleCommunicator,
) {
    for &overlapped in paths {
        let verdict = shadow::check_fmm(fmm, sets, evaluations, (Hook::On, overlapped), comm);
        assert_eq!(
            verdict,
            shadow::Verdict {
                values: verdict.values,
                ..Default::default()
            },
            "rank {}: the shadow operator differs from the FMM, overlapped {overlapped}",
            comm.rank()
        );
        SHADOW_CHECKS.fetch_add(evaluations.len(), std::sync::atomic::Ordering::Relaxed);
    }
}

/// What [`check_shadow_once`] has checked: (scenario, bytes per value, gradients, levels,
/// largest leaf, and over every rank the leaves, sources and targets).
type ShadowKey = (&'static str, usize, bool, usize, usize, [usize; 3]);

/// The keys [`check_shadow_once`] has checked.
static SHADOWED: std::sync::Mutex<Vec<ShadowKey>> = std::sync::Mutex::new(Vec::new());

/// [`check_shadow`] of the one-thread evaluation of `evaluate_threaded`, by the overlapped
/// stages (Phase 5 T9; the blocking ones in **host-data hook** and **batched against
/// per-pair**), once per tree, precision and output kind of each scenario: which data the
/// evaluator moves depends on the tree and the value type, not on p, the strategy or the
/// P2P kernel, and a check of every evaluation would take the debug run past its minute.
/// The key is the same on every rank (one all-reduce), so every rank decides alike.
pub fn check_shadow_once<T: Stored + SimdScalar + Equivalence + Default>(
    sets: (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    output: &Output<T>,
    fmm: &Fmm<'_, T>,
    comm: &SimpleCommunicator,
) {
    let mut tree = [0usize; 3];
    comm.all_reduce_into(
        &[fmm.nleaves(), sets.0.len(), sets.1.len()][..],
        &mut tree[..],
        SystemOperation::sum(),
    );
    let key = (
        *SCENARIO.lock().unwrap(),
        size_of::<T>(),
        fmm.gradients(),
        fmm.nlevels(),
        fmm.max_leaf_points(),
        tree,
    );
    let mut shadowed = SHADOWED.lock().unwrap();
    if shadowed.contains(&key) {
        return;
    }
    shadowed.push(key);
    drop(shadowed);
    check_shadow(sets, &[(charges, output)], fmm, &[true], comm);
}

/// The host-data hook (Phase 5 T7; module documentation): the shadow with the hook through
/// two evaluations, and without it.
pub fn host_data_hook(comm: &SimpleCommunicator) {
    let mut rng = SplitMix64(0x7a07);
    let points = unit_cube_points(&mut rng, 1500);
    let first = random_charges(&mut rng, points.len());
    let second = random_charges(&mut rng, points.len());
    let sources = share(&points, comm);
    let (first, second) = (share(&first, comm), share(&second, comm));
    let builder = FmmBuilder::<f64>::new(4).gradients(true);
    let sets = (&sources[..], &sources[..]);
    let (mut fmm, output) =
        evaluate_threaded(&builder, sets, &first, &[], comm).expect("the FMM builds");
    let again = fmm.evaluate(&second).expect("the FMM evaluates");

    // The data the exchanges move on this tree, over every rank.
    let index = fmm.plan().index();
    let ghost_boxes = (0..index.nlevels())
        .map(|l| {
            (0..index.len(l))
                .filter(|&i| index.kind(l, i).is_ghost())
                .count()
        })
        .sum::<usize>();
    let ghosts = [
        global_sum(index.leaves().ghosts().len(), comm),
        global_sum(ghost_boxes, comm),
    ];
    assert!(
        comm.size() == 1 || ghosts.iter().all(|&n| n > 0),
        "ghost leaves and boxes on several ranks: {ghosts:?}"
    );

    // With the hook, two evaluations in turn: the second relies on `Reset`.
    let both = [(&first[..], &output), (&second[..], &again)];
    check_shadow(sets, &both, &fmm, &[false, true], comm);
    // Without it, one evaluation: on one rank no event carries data; on several the
    // ghosts and the received multipoles stay zero.
    let off = shadow::check_fmm(&fmm, sets, &both[..1], (Hook::Off, false), comm);
    // Without it, two evaluations: the second adds to the first on every rank count.
    let off_twice = shadow::check_fmm(&fmm, sets, &both, (Hook::Off, false), comm);
    // Without the events of the owned top tree alone (Phase 5S T6), one evaluation: on
    // several ranks the children the owners of `Global` boxes receive and the boxes of the
    // replicated top stay zero.
    let sizes = fmm.exchange_sizes();
    let top_tree = [
        global_sum(sizes.received_reduction.iter().sum(), comm),
        global_sum(sizes.received_top, comm),
    ];
    assert!(
        comm.size() == 1 || top_tree[0] > 0,
        "children received by the reduction on several ranks: {top_tree:?}"
    );
    let top_off = shadow::check_fmm(&fmm, sets, &both[..1], (Hook::WithoutTopTree, false), comm);
    eprintln!(
        "rank {}: host-data hook: {} ghost leaves and {} ghost boxes on {} ranks; the \
         shadow equals the FMM bit for bit through two evaluations; without the hook {} of \
         {} values differ after one evaluation, {} of {} after two; {} children of the \
         reduction and {} boxes of the replicated top received, without their events {} of \
         {} values differ",
        comm.rank(),
        ghosts[0],
        ghosts[1],
        comm.size(),
        off.differing,
        off.values,
        off_twice.differing,
        off_twice.values,
        top_tree[0],
        top_tree[1],
        top_off.differing,
        top_off.values
    );
    if comm.size() == 1 {
        assert_eq!(off.differing, 0, "one rank: no event carries data");
        assert_eq!(
            top_off.differing, 0,
            "one rank: no top-tree event carries data"
        );
    } else {
        assert!(off.differing > 0, "without the hook the shadow must differ");
        assert!(
            top_off.differing > 0,
            "without the top tree's events the shadow must differ"
        );
    }
    assert!(
        off_twice.differing > 0,
        "without `Reset` the shadow must differ"
    );
}
