//! The checks of the core executable (`helmholtz_fmm.rs`) that Yukawa's (`helmholtz_yukawa.rs`)
//! repeats on its scenarios: [`check`] (the direct sum, the output pass, threads, the pair calls
//! and the one-rank FMM; [`check_shipped`] the same under the library's defaults), the P2P kernels, the batched P2M and L2P, several vectors, and the
//! pruning ([`check_pruning`]: Yukawa's in `helmholtz_yukawa.rs`, complex k's in the core since
//! Helmholtz CH5.1a). What each
//! checks is in `helmholtz_fmm.rs`'s module docs and the function's.

use super::*;
use mpi::traits::Communicator;
use std::time::{Duration, Instant};
use tetraleaf_exec::helmholtz::rules::pruned_levels;
use tetraleaf_exec::helmholtz::{ChargeKind, Output, Regime};
use tetraleaf_exec::operator::{Isa, P2pChoice};

/// The scenario's checks.
pub fn check(scenario: &Scenario, comm: &SimpleCommunicator) {
    let start = Instant::now();
    let rank = comm.rank();
    let inputs = Inputs::new(scenario, 1, comm);
    let builder = builder(scenario);
    let kind = scenario.charges;
    let (fmm, output) = run(&builder, &inputs, kind, comm);

    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    if rank == 0 {
        println!(
            "{}: {} levels, degrees {:?}, leaf level {}, {} leaves on rank 0, largest leaf {}: \
             relative L2 φ {phi:.2e}, ∇φ {grad:.2e} (bound {:.1e})",
            scenario.name,
            fmm.nlevels(),
            fmm.degrees(),
            fmm.report().min_leaf_level(),
            fmm.report().nleaves(),
            fmm.report().max_leaf_points(),
            scenario.bound,
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{}: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum, bound {:.1e}",
        scenario.name,
        scenario.bound
    );

    assert_same(
        &format!(
            "{}: the output pass against write_leaf_output",
            scenario.name
        ),
        &output,
        &fmm.reference_output(),
        comm,
    );
    drop(fmm);

    // 2 threads in optimised builds only (opt-level 0's budget; `tetraleaf_unoptimized`).
    let threads: &[usize] = if cfg!(tetraleaf_unoptimized) {
        &[4]
    } else {
        &[2, 4]
    };
    for &threads in threads {
        let (_, threaded) = run(&builder.clone().threads(threads), &inputs, kind, comm);
        assert_same(
            &format!("{}: {threads} threads", scenario.name),
            &threaded,
            &output,
            comm,
        );
    }

    let (_, pairs) = run(
        &builder.clone().tune(|t| t.pair_calls(true)),
        &inputs,
        kind,
        comm,
    );
    assert_same(
        &format!("{}: pair by pair", scenario.name),
        &pairs,
        &output,
        comm,
    );

    check_one_rank(scenario.name, &builder, &inputs, kind, &output, comm);
    if rank == 0 {
        println!(
            "{}: checks passed in {:.1?}",
            scenario.name,
            start.elapsed()
        );
    }
}

/// [`check`]'s guarantees under the library's defaults ([`shipped_builder`]: only the tree named;
/// review 2026-12-08, T10; Helmholtz group H): the errors against the direct sum within the
/// scenario's bound, the output pass against `write_leaf_output`, 2 threads (both pool caps off for
/// that run, so that a small tree keeps them) and on P ranks the one-rank FMM bit for bit. The pair
/// calls are left out: under the defaults' waves and diagonal form they agree to rounding only. Real
/// k's family is `helmholtz_fmm.rs`'s `check_defaults`; this runs complex k's (the core) and Yukawa's
/// (`helmholtz_yukawa.rs`).
pub fn check_shipped(scenario: &Scenario, comm: &SimpleCommunicator) {
    let start = Instant::now();
    let name = &format!("{}, the library's defaults", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let builder = shipped_builder(scenario);
    let kind = scenario.charges;
    let (fmm, output) = run(&builder, &inputs, kind, comm);
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{name}: {} levels, degrees {:?}, {} points per leaf: relative L2 φ {phi:.2e}, \
             ∇φ {grad:.2e} (bound {:.1e})",
            fmm.nlevels(),
            fmm.degrees(),
            fmm.max_points_per_leaf(),
            scenario.bound,
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum, bound {:.1e}",
        scenario.bound
    );
    assert_same(
        &format!("{name}: the output pass against write_leaf_output"),
        &output,
        &fmm.reference_output(),
        comm,
    );
    drop(fmm);
    let two = builder.clone().threads(2).tune(|t| {
        t.points_per_thread(PointsPerThread::Off)
            .work_per_thread(WorkPerThread::Off)
    });
    let (fmm, threaded) = run(&two, &inputs, kind, comm);
    assert!(
        everywhere(fmm.report().threads() == 2, comm),
        "{name}: {} threads with both caps off",
        fmm.report().threads()
    );
    drop(fmm);
    assert_same(&format!("{name}: 2 threads"), &threaded, &output, comm);
    check_one_rank(name, &builder, &inputs, kind, &output, comm);
    if comm.rank() == 0 {
        println!("{name}: checks passed in {:.1?}", start.elapsed());
    }
}

/// The P2P kernels (module documentation): `Reference` and every available ISA.
pub fn check_kernels(scenario: &Scenario, comm: &SimpleCommunicator) {
    let rank = comm.rank();
    let inputs = Inputs::new(scenario, 1, comm);
    let builder = builder(scenario);
    let kind = scenario.charges;
    let (fmm, reference) = run(
        &builder.clone().p2p_kernel(P2pChoice::Reference),
        &inputs,
        kind,
        comm,
    );
    assert_eq!(fmm.report().p2p_kernel(), P2pChoice::Reference);
    drop(fmm);
    for isa in Isa::all().filter(|isa| isa.is_available()) {
        let (fmm, output) = run(
            &builder.clone().p2p_kernel(P2pChoice::Isa(isa)),
            &inputs,
            kind,
            comm,
        );
        assert_eq!(fmm.report().p2p_kernel(), P2pChoice::Isa(isa));
        drop(fmm);
        if isa == Isa::Scalar {
            // P2P's scalar kernel is the reference's bits; the batched P2M and L2P are not, so the
            // identity holds with the reference's leaves (Helmholtz CH4.9a2b, CH4.9b2).
            let (fmm, scalar) = run(
                &builder
                    .clone()
                    .p2p_kernel(P2pChoice::Isa(isa))
                    .tune(|t| t.reference_leaves(true)),
                &inputs,
                kind,
                comm,
            );
            assert!(!fmm.report().operator().leaves_batched());
            drop(fmm);
            assert_same(
                &format!(
                    "{}: Isa::Scalar with the reference's leaves against Reference",
                    scenario.name
                ),
                &scalar,
                &reference,
                comm,
            );
        }
        if isa == Isa::detect() {
            let (fmm, auto) = run(&builder, &inputs, kind, comm);
            assert_eq!(fmm.report().p2p_kernel(), P2pChoice::Isa(isa));
            assert_same(
                &format!("{}: Auto against Isa({isa})", scenario.name),
                &auto,
                &output,
                comm,
            );
        }
        let (phi, grad) = difference(&output, &reference, comm);
        let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
        if rank == 0 {
            println!(
                "{}: {isa} against Reference: relative L2 φ {phi:.2e}, ∇φ {grad:.2e}; \
                 against the direct sum φ {error_phi:.2e}, ∇φ {error_grad:.2e}",
                scenario.name
            );
        }
        assert!(
            phi <= KERNEL_TOLERANCE && grad <= KERNEL_TOLERANCE,
            "{}: {isa} against Reference: φ {phi:e}, ∇φ {grad:e}, tolerance {KERNEL_TOLERANCE:e}",
            scenario.name
        );
        assert!(
            error_phi < scenario.bound && error_grad < scenario.bound,
            "{}: {isa}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against the direct sum",
            scenario.name
        );
    }
    if rank == 0 {
        println!("{}: P2P kernels passed", scenario.name);
    }
}

/// The batched P2M and L2P (Helmholtz CH4.9a2b, CH4.9b2; module documentation): the default (the
/// kernels under `Auto`) against the reference's P2M and L2P on the same P2P kernel, within
/// `LEAF_TOLERANCE`, the errors against the direct sum within `LEAF_RATIO` of the reference's, and
/// on P ranks the one-rank FMM bit for bit with the reference's leaves (the default's is in
/// [`check`]).
pub fn check_leaf_kernel(scenario: &Scenario, comm: &SimpleCommunicator) {
    let name = scenario.name;
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let builder = builder(scenario);
    let (fmm, batched) = run(&builder, &inputs, kind, comm);
    assert!(
        fmm.report().operator().leaves_batched(),
        "{name}: the default runs the batched P2M and L2P"
    );
    drop(fmm);
    let reference_builder = builder.clone().tune(|t| t.reference_leaves(true));
    let (fmm, reference) = run(&reference_builder, &inputs, kind, comm);
    assert!(!fmm.report().operator().leaves_batched());
    assert!(fmm.report().operator().reference_leaves());
    drop(fmm);
    let (phi, grad) = difference(&batched, &reference, comm);
    let ours = errors(scenario, &inputs, &batched, 0, comm);
    let theirs = errors(scenario, &inputs, &reference, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{name}: batched P2M and L2P against the reference's: relative L2 φ {phi:.2e}, ∇φ \
             {grad:.2e}; errors φ {:.4e} against {:.4e} ({:.4}×), ∇φ {:.4e} against {:.4e}",
            ours.0,
            theirs.0,
            ours.0 / theirs.0,
            ours.1,
            theirs.1
        );
    }
    assert!(
        phi <= LEAF_TOLERANCE && grad <= LEAF_TOLERANCE,
        "{name}: batched P2M and L2P against the reference's: φ {phi:e}, ∇φ {grad:e}"
    );
    assert!(
        ours.0 <= LEAF_RATIO * theirs.0 && ours.1 <= LEAF_RATIO * theirs.1,
        "{name}: errors {ours:?} against the reference leaves' {theirs:?}"
    );
    check_one_rank(
        &format!("{name}, the reference's P2M and L2P"),
        &reference_builder,
        &inputs,
        kind,
        &reference,
        comm,
    );
}

/// Two vectors: each bit for bit its one-vector FMM, the second against its direct sum;
/// and a reused output.
pub fn check_vectors(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 2, comm);
    let builder = builder(scenario);
    let kind = scenario.charges;
    let (mut fmm, both) = run(&builder.clone().vectors(2), &inputs, kind, comm);
    for v in 0..2 {
        let one = Inputs {
            sources: inputs.sources.clone(),
            targets: inputs.targets.clone(),
            charges: vec![inputs.charges[v].clone()],
        };
        let (_, single) = run(&builder, &one, kind, comm);
        let column = |output: &Output<f64>, v: usize| {
            let phi = output.potential_of(v);
            let mut bits: Vec<u64> = phi
                .re
                .iter()
                .chain(phi.im.unwrap_or(&[]))
                .map(|x| x.to_bits())
                .collect();
            if let Some(g) = output.gradient_of(v) {
                let im = g.im.unwrap_or(&[]);
                bits.extend(g.re.iter().chain(im).flatten().map(|x| x.to_bits()));
            }
            bits
        };
        let same = column(&both, v) == column(&single, 0);
        assert!(
            everywhere(same, comm),
            "{}: vector {v} of two is not the one-vector FMM bit for bit",
            scenario.name
        );
    }
    // Vector 1 against its own direct sum.
    let (phi, grad) = errors(scenario, &inputs, &both, 1, comm);
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{}: vector 1 of two: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum",
        scenario.name
    );
    // A reused output of another path is replaced; one of this path is rewritten.
    let mut reused = Output::<f64>::new(
        &tetraleaf_exec::helmholtz::Densities::new(
            tetraleaf_exec::helmholtz::WavenumberKind::Real,
            ChargeKind::Complex,
            1,
        ),
        3,
        false,
    );
    for _ in 0..2 {
        fmm.evaluate_into(&inputs.charges(kind), &mut reused)
            .expect("evaluate_into");
        assert_same(
            &format!("{}: evaluate_into", scenario.name),
            &reused,
            &both,
            comm,
        );
    }
    if comm.rank() == 0 {
        println!("{}: two vectors passed", scenario.name);
    }
}

/// The pruning of the coarse levels of Yukawa (Helmholtz CH2.3a) and complex k (Helmholtz CH5.1a;
/// in the core, `helmholtz_fmm.rs`) at θ_D = 1: the levels
/// `pruned_levels` gives from the coarsest level holding an occupied leaf (summed over the ranks),
/// the same on every rank, more than levels 0 and 1; on every pruned level every multipole and
/// local zero after the evaluation (some not without pruning) and no M2L, P2M, M2M, L2L, L2P, P2L
/// or M2P level call timed there, nor the L2L out of the last one, while some unpruned level's M2L
/// is; within the scenario's bound of the direct sum (the distance to the unpruned output
/// printed); 2 threads and the pair calls bit for bit, and on P ranks the one-rank FMM;
/// `Pruning::Off` named, and a θ_D that prunes nothing, the unpruned output bit for bit; each
/// pruned level's regime `Decaying`, no other level's (Helmholtz CH5.1a). Returns whether some
/// rank's own coarsest occupied leaf level differs from the agreed one.
pub fn check_pruning(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    let rank = comm.rank();
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let off = builder(scenario);
    let pruning = off.clone().tune(|t| t.pruning(Pruning::Threshold(1.0)));
    let (mut fmm_off, unpruned) = run(&off, &inputs, kind, comm);
    assert_eq!(fmm_off.report().pruning(), Pruning::Off);
    assert_eq!(
        fmm_off.report().pruned_levels(),
        0,
        "{}: off",
        scenario.name
    );
    let (mut fmm, output) = run(&pruning, &inputs, kind, comm);
    assert_eq!(fmm.report().pruning(), Pruning::Threshold(1.0));
    let n = fmm.report().pruned_levels();

    // The rule's levels, from the coarsest level with an occupied leaf over every rank.
    let local: Vec<u64> = fmm
        .report()
        .leaves_by_level()
        .iter()
        .map(|counts| counts[1] as u64)
        .collect();
    let mut occupied = vec![0u64; local.len()];
    comm.all_reduce_into(&local[..], &mut occupied[..], SystemOperation::sum());
    let leaf_level = occupied
        .iter()
        .position(|&c| c > 0)
        .expect("a leaf holds a point");
    // This rank's own coarsest occupied leaf level (none on a rank without points).
    let own = local.iter().position(|&c| c > 0).unwrap_or(usize::MAX);
    let differs = global_sum(f64::from(u8::from(own != leaf_level)), comm) > 0.0;
    let Degrees::Tolerance(epsilon) = scenario.degrees else {
        panic!("{}: pruning needs a tolerance", scenario.name)
    };
    // The same on every rank (agreed before any rank asserts), and the rule's.
    let (mut low, mut high) = (0u64, 0u64);
    comm.all_reduce_into(&(n as u64), &mut low, SystemOperation::min());
    comm.all_reduce_into(&(n as u64), &mut high, SystemOperation::max());
    assert_eq!(
        (low, high),
        (n as u64, n as u64),
        "{}: the pruned levels differ over the ranks",
        scenario.name
    );
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    assert_eq!(
        n,
        pruned_levels(&k, fmm.domain(), epsilon, 1.0, leaf_level),
        "{}: the rule's levels (occupied leaves from level {leaf_level})",
        scenario.name
    );
    assert!(
        n > 2,
        "{}: no level with V pairs pruned ({n})",
        scenario.name
    );
    let regimes = fmm.report().regimes();
    assert!(
        regimes
            .iter()
            .enumerate()
            .all(|(l, &r)| (r == Regime::Decaying) == (l < n)),
        "{}: the regimes {regimes:?}, {n} levels pruned",
        scenario.name
    );

    // On the pruned levels: zero expansions and no level call; some unpruned M2L timed.
    // Every kind but P2P (Helmholtz CHA.7c: by `HelmholtzFmm::kind_timings`, in place of the
    // operator's `m2l_times` and `kind_times`).
    let far: Vec<Vec<Duration>> = OperatorKind::ALL
        .into_iter()
        .filter(|&kind| kind != OperatorKind::P2p)
        .map(|kind| level_times(&fmm, kind))
        .collect();
    let m2l = level_times(&fmm, OperatorKind::M2l);
    let l2l = level_times(&fmm, OperatorKind::L2l);
    let (mut ok, mut nonzero_off, mut timed) = (true, 0usize, 0usize);
    ok &= far.iter().all(|times| times.len() == fmm.nlevels());
    for level in 0..fmm.nlevels() {
        if level < n {
            let (multipoles, locals) = fmm.expansions(level);
            ok &= multipoles.iter().chain(&locals).all(|&x| x == 0.0);
            ok &= far
                .iter()
                .all(|times| times.get(level).is_none_or(Duration::is_zero));
            let (multipoles, locals) = fmm_off.expansions(level);
            nonzero_off += multipoles
                .iter()
                .chain(&locals)
                .filter(|&&x| x != 0.0)
                .count();
        } else {
            // The L2L out of the last pruned level (L2L's level is the children's).
            ok &= level > n || l2l.get(level).is_none_or(Duration::is_zero);
            timed += usize::from(m2l.get(level).is_some_and(|t| *t > Duration::ZERO));
        }
    }
    assert!(
        everywhere(ok, comm),
        "{}: a pruned level's expansions or calls (rank {rank})",
        scenario.name
    );
    assert!(
        global_sum(nonzero_off as f64, comm) > 0.0,
        "{}: the pruned levels hold nothing without pruning either",
        scenario.name
    );
    assert!(
        global_sum(timed as f64, comm) > 0.0,
        "{}: no unpruned level's M2L ran",
        scenario.name
    );
    drop(fmm);
    drop(fmm_off);

    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    let (off_phi, off_grad) = errors(scenario, &inputs, &unpruned, 0, comm);
    let (d_phi, d_grad) = difference(&output, &unpruned, comm);
    if rank == 0 {
        println!(
            "{}: levels 0–{} pruned (occupied leaves from level {leaf_level}; some rank's own \
             coarsest level other: {differs}): relative L2 φ {phi:.2e}, ∇φ {grad:.2e} (unpruned \
             {off_phi:.2e}, {off_grad:.2e}; the outputs {d_phi:.2e}, {d_grad:.2e} apart)",
            scenario.name,
            n - 1
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{}: pruned: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum, bound {:.1e}",
        scenario.name,
        scenario.bound
    );

    let (_, threaded) = run(&pruning.clone().threads(2), &inputs, kind, comm);
    assert_same(
        &format!("{}: pruned, 2 threads", scenario.name),
        &threaded,
        &output,
        comm,
    );
    let (_, pairs) = run(
        &pruning.clone().tune(|t| t.pair_calls(true)),
        &inputs,
        kind,
        comm,
    );
    assert_same(
        &format!("{}: pruned, pair by pair", scenario.name),
        &pairs,
        &output,
        comm,
    );
    check_one_rank(
        &format!("{}: pruned", scenario.name),
        &pruning,
        &inputs,
        kind,
        &output,
        comm,
    );

    let (_, named_off) = run(
        &off.clone().tune(|t| t.pruning(Pruning::Off)),
        &inputs,
        kind,
        comm,
    );
    assert_same(
        &format!("{}: Pruning::Off named", scenario.name),
        &named_off,
        &unpruned,
        comm,
    );
    let none = off.clone().tune(|t| t.pruning(Pruning::Threshold(1e-200)));
    let (fmm, nothing) = run(&none, &inputs, kind, comm);
    assert_eq!(
        fmm.report().pruned_levels(),
        0,
        "{}: θ_D = 1e-200",
        scenario.name
    );
    drop(fmm);
    assert_same(
        &format!("{}: nothing pruned", scenario.name),
        &nothing,
        &unpruned,
        comm,
    );
    differs
}

/// A path of the build that a case of [`check_global_locals`] must reach.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reached {
    /// `VAfterPlan`'s second plan (`HelmholtzReport::replanned`): the rule shares its build.
    Replanned,
    /// `YukawaVPrice::Chosen`'s second plan (`HelmholtzReport::yukawa_replanned`).
    YukawaReplanned,
    /// The work-weighted cut moved blocks (`HelmholtzReport::recut`): the final plan on the new cut.
    Recut,
}

/// What [`check_global_locals`] saw, agreed over the ranks: the boxes left to another rank and the
/// locals copied per evaluation, summed over the ranks, and the second plans and the recut of the
/// build (the same under both settings).
#[derive(Clone, Copy, Debug, Default)]
pub struct GlobalCheck {
    pub left: usize,
    pub sent: usize,
    pub replanned: bool,
    pub yukawa_replanned: bool,
    pub recut: bool,
}

impl GlobalCheck {
    /// Whether the build reached `path`.
    pub fn reached(&self, path: Reached) -> bool {
        match path {
            Reached::Replanned => self.replanned,
            Reached::YukawaReplanned => self.yukawa_replanned,
            Reached::Recut => self.recut,
        }
    }
}

/// The assigned `Global` locals (Helmholtz CH8.6b, `HelmholtzTuning::global_assignment`) under
/// `builder` (whose leaves must lie deep enough to leave shared ancestors of level ≥ 2 on several
/// ranks): `Assigned` gives `Shared`'s output bit for bit and the one-rank FMM's, with the same second
/// plans and recut (every choice made before the rule's plan is `Shared`'s); it reports `Assigned` on
/// several ranks and `Shared` on one, `Shared` reports no box and no copy; the copies sent equal those
/// received over the ranks; and the downward rows of levels ≥ 2 (L2L, M2L in V pairs and in boxes,
/// P2L; `level_counts`) summed over the ranks are the one-rank FMM's under `Assigned` (no row runs
/// twice) and at least those under `Shared`, more where a box was left. Ranks that differ in the
/// setting fail every rank with `HelmholtzFmmError::GlobalAssignment`. Returns what it saw
/// ([`GlobalCheck`]); on every rank or none.
pub fn check_global_locals(
    label: &str,
    scenario: &Scenario,
    builder: HelmholtzFmmBuilder,
    comm: &SimpleCommunicator,
) -> GlobalCheck {
    use tetraleaf_exec::fmm::OperatorKind;
    use tetraleaf_exec::helmholtz::{GlobalAssignment, GlobalLocalsReport, HelmholtzFmmError};
    let (rank, size) = (comm.rank(), comm.size());
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let name = &format!("{}, the assigned locals, {label}", scenario.name);
    // The downward rows of levels ≥ 2: L2L, M2L's pairs and boxes, P2L, per level.
    let downward = |fmm: &HelmholtzFmm<'_, f64>| -> Vec<u64> {
        fmm.report()
            .level_counts()
            .iter()
            .skip(2)
            .flat_map(|c| {
                [
                    c.kinds.get(OperatorKind::L2l),
                    c.kinds.get(OperatorKind::M2l),
                    c.v_boxes,
                    c.kinds.get(OperatorKind::P2l),
                ]
            })
            .collect()
    };
    let summed = |local: &[u64]| -> Vec<u64> {
        let mut total = vec![0u64; local.len()];
        comm.all_reduce_into(local, &mut total[..], SystemOperation::sum());
        total
    };
    let paths = |fmm: &HelmholtzFmm<'_, f64>| {
        (
            fmm.report().replanned(),
            fmm.report().yukawa_replanned(),
            fmm.report().recut(),
        )
    };
    let shared = builder
        .clone()
        .tune(|t| t.global_assignment(GlobalAssignment::Shared));
    let assigned = builder.tune(|t| t.global_assignment(GlobalAssignment::Assigned));
    let (fmm, reference) = run(&shared, &inputs, kind, comm);
    let quiet = fmm.report().global_assignment() == GlobalAssignment::Shared
        && fmm.report().global_locals() == GlobalLocalsReport::default();
    let shared_paths = paths(&fmm);
    let shared_rows = summed(&downward(&fmm));
    drop(fmm);
    let (fmm, output) = run(&assigned, &inputs, kind, comm);
    let report = fmm.report().global_locals();
    let reported = fmm.report().global_assignment();
    let assigned_paths = paths(&fmm);
    let expected = if size > 1 {
        GlobalAssignment::Assigned
    } else {
        GlobalAssignment::Shared
    };
    let assigned_rows = summed(&downward(&fmm));
    drop(fmm);
    let left = global_sum(report.left as f64, comm) as usize;
    let sent = global_sum(report.sent as f64, comm) as usize;
    let received = global_sum(report.received as f64, comm) as usize;
    assert_same(
        &format!("{name}: Assigned against Shared"),
        &output,
        &reference,
        comm,
    );
    check_one_rank(
        &format!("{name}: Assigned"),
        &assigned,
        &inputs,
        kind,
        &output,
        comm,
    );
    // The one-rank FMM's rows, built on every rank.
    let (sources, _) = union_points(&inputs.sources, comm);
    let (targets, _) = union_points(&inputs.targets, comm);
    let charges: Vec<(Vec<f64>, Vec<f64>)> = inputs
        .charges
        .iter()
        .map(|(re, im)| (union(re, comm).0, union(im, comm).0))
        .collect();
    let union_inputs = Inputs {
        sources,
        targets,
        charges,
    };
    let one = SimpleCommunicator::self_comm();
    let (fmm, _) = run(&assigned, &union_inputs, kind, &one);
    let one_rows = downward(&fmm);
    drop(fmm);
    let rows = assigned_rows == one_rows
        && shared_rows.len() == one_rows.len()
        && shared_rows.iter().zip(&one_rows).all(|(s, o)| s >= o)
        && (left == 0 || shared_rows != one_rows);
    let good = quiet
        && reported == expected
        && shared_paths == assigned_paths
        && sent == received
        && (size > 1 || left + sent == 0);
    assert!(
        everywhere(good && rows, comm),
        "{name} (rank {rank}: Shared quiet {quiet}, reported {reported:?} for {expected:?}, {report:?}; \
         second plans and recut Shared {shared_paths:?}, Assigned {assigned_paths:?}; {left} left, {sent} sent, \
         {received} received over the ranks; rows of levels ≥ 2 (L2L, V pairs, V boxes, P2L) Assigned \
         {assigned_rows:?}, Shared {shared_rows:?}, one rank {one_rows:?})"
    );
    // Ranks that differ in the setting.
    let differing = if rank == 0 {
        assigned.clone()
    } else {
        assigned
            .clone()
            .tune(|t| t.global_assignment(GlobalAssignment::Shared))
    };
    let result = differing.build::<f64, _>(&inputs.sources, &inputs.targets, comm);
    let refused = if size == 1 {
        result.is_ok()
    } else {
        matches!(result, Err(HelmholtzFmmError::GlobalAssignment))
    };
    drop(result);
    assert!(
        everywhere(refused, comm),
        "{name}: ranks that differ in the setting were not refused on rank {rank}"
    );
    let (replanned, yukawa_replanned, recut) = assigned_paths;
    if rank == 0 {
        println!(
            "{name} on {size} ranks: {left} boxes left to another rank, {sent} locals copied; replanned \
             {replanned}, Yukawa replanned {yukawa_replanned}, recut {recut}"
        );
    }
    GlobalCheck {
        left,
        sent,
        replanned,
        yukawa_replanned,
        recut,
    }
}
