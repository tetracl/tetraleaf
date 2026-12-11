//! The checks of the core executable (`helmholtz_fmm.rs`) that Yukawa's (`helmholtz_yukawa.rs`)
//! repeats on its scenarios: [`check`] (the direct sum, the output pass, threads, the pair calls
//! and the one-rank FMM), the P2P kernels, the batched P2M and L2P, several vectors, and the
//! pruning ([`check_pruning`]: Yukawa's in `helmholtz_yukawa.rs`, complex k's in the core since
//! Helmholtz CH5.1a). What each
//! checks is in `helmholtz_fmm.rs`'s module docs and the function's.

use super::*;
use mpi::traits::Communicator;
use std::time::{Duration, Instant};
use tetraleaf_exec::helmholtz::{ChargeKind, Output, Regime, pruned_levels};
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
            fmm.min_leaf_level(),
            fmm.nleaves(),
            fmm.max_leaf_points(),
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

    // 2 threads in release builds only (the debug budget).
    let threads: &[usize] = if cfg!(debug_assertions) {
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

    let (_, pairs) = run(&builder.clone().pair_calls(true), &inputs, kind, comm);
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
    assert_eq!(fmm.p2p_kernel(), P2pChoice::Reference);
    drop(fmm);
    for isa in Isa::all().filter(|isa| isa.is_available()) {
        let (fmm, output) = run(
            &builder.clone().p2p_kernel(P2pChoice::Isa(isa)),
            &inputs,
            kind,
            comm,
        );
        assert_eq!(fmm.p2p_kernel(), P2pChoice::Isa(isa));
        drop(fmm);
        if isa == Isa::Scalar {
            // P2P's scalar kernel is the reference's bits; the batched P2M and L2P are not, so the
            // identity holds with the reference's leaves (Helmholtz CH4.9a2b, CH4.9b2).
            let (fmm, scalar) = run(
                &builder
                    .clone()
                    .p2p_kernel(P2pChoice::Isa(isa))
                    .reference_leaves(true),
                &inputs,
                kind,
                comm,
            );
            assert!(!fmm.operator().leaves_batched());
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
            assert_eq!(fmm.p2p_kernel(), P2pChoice::Isa(isa));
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
        fmm.operator().leaves_batched(),
        "{name}: the default runs the batched P2M and L2P"
    );
    drop(fmm);
    let reference_builder = builder.clone().reference_leaves(true);
    let (fmm, reference) = run(&reference_builder, &inputs, kind, comm);
    assert!(!fmm.operator().leaves_batched());
    assert!(fmm.operator().reference_leaves());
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
    let pruning = off.clone().pruning(Pruning::Threshold(1.0));
    let (fmm_off, unpruned) = run(&off, &inputs, kind, comm);
    assert_eq!(fmm_off.pruning(), Pruning::Off);
    assert_eq!(fmm_off.pruned_levels(), 0, "{}: off", scenario.name);
    let (fmm, output) = run(&pruning, &inputs, kind, comm);
    assert_eq!(fmm.pruning(), Pruning::Threshold(1.0));
    let n = fmm.pruned_levels();

    // The rule's levels, from the coarsest level with an occupied leaf over every rank.
    let local: Vec<u64> = fmm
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
    let regimes = fmm.regimes();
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
            ok &= multipoles.iter().chain(locals).all(|&x| x == 0.0);
            ok &= far
                .iter()
                .all(|times| times.get(level).is_none_or(Duration::is_zero));
            let (multipoles, locals) = fmm_off.expansions(level);
            nonzero_off += multipoles
                .iter()
                .chain(locals)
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
    let (_, pairs) = run(&pruning.clone().pair_calls(true), &inputs, kind, comm);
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

    let (_, named_off) = run(&off.clone().pruning(Pruning::Off), &inputs, kind, comm);
    assert_same(
        &format!("{}: Pruning::Off named", scenario.name),
        &named_off,
        &unpruned,
        comm,
    );
    let none = off.clone().pruning(Pruning::Threshold(1e-200));
    let (fmm, nothing) = run(&none, &inputs, kind, comm);
    assert_eq!(fmm.pruned_levels(), 0, "{}: θ_D = 1e-200", scenario.name);
    drop(fmm);
    assert_same(
        &format!("{}: nothing pruned", scenario.name),
        &nothing,
        &unpruned,
        comm,
    );
    differs
}
