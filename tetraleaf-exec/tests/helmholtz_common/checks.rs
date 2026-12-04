//! The checks of the core executable (`helmholtz_fmm.rs`) that Yukawa's (`helmholtz_yukawa.rs`)
//! repeats on its scenarios: [`check`] (the direct sum, the output pass, threads, the pair calls
//! and the one-rank FMM), the P2P kernels, the batched P2M and L2P, and several vectors. What each
//! checks is in `helmholtz_fmm.rs`'s module docs and the function's.

use super::*;
use mpi::traits::Communicator;
use std::time::Instant;
use tetraleaf_exec::helmholtz::{ChargeKind, Output};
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
