//! The leaf kernels of `LaplaceOperator` by P2P choice (Helmholtz CH4.9c): under
//! `P2pChoice::Reference` P2M (charges, dipoles) and L2P are `tetraleaf_ref::leaf`'s per-point
//! operators at the unit frame, bit for bit; under each available ISA, L2P is still the
//! reference's bits and P2M is `tetraleaf_simd::LeafKernel`'s on that ISA, bit for bit (its
//! contract against the reference is tetraleaf-simd's `tests/leaf.rs`). Several vectors give each
//! vector the one-vector operator's bits. Error measure: exact equality.

use tetraleaf_exec::operator::{LaplaceOperator, P2pChoice, SourceType};
use tetraleaf_exec::tables::M2lStrategy;
use tetraleaf_ref::{Frame, Workspace, leaf};
use tetraleaf_simd::{LeafKernel, LeafScratch};
use tetraleaf_test_support::SplitMix64;

use crate::common::{len, p2p_choices, source_chunk, tables, target_chunk};

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

fn unit() -> Frame<f64> {
    Frame {
        centre: [0.0; 3],
        radius: 1.0,
    }
}

/// n points of a leaf in its scaled coordinates, |u| ≤ √3.
fn points(rng: &mut SplitMix64, n: usize) -> Vec<[f64; 3]> {
    (0..n)
        .map(|_| core::array::from_fn(|_| 2.0 * rng.uniform() - 1.0))
        .collect()
}

#[test]
fn the_leaf_operators_follow_the_p2p_choice() {
    let mut rng = SplitMix64::new(0x4c9c);
    for p in [3, 8, 12] {
        let n = 37;
        let u = points(&mut rng, n);
        let q: Vec<f64> = (0..n).map(|_| 2.0 * rng.uniform() - 1.0).collect();
        let d: Vec<[f64; 3]> = points(&mut rng, n);
        let local: Vec<f64> = (0..len(p)).map(|_| rng.uniform() - 0.5).collect();
        let mut ws = Workspace::new(p);
        let mut want_l2p = vec![0.0; 4 * n];
        {
            let (potential, gradient) = want_l2p.split_at_mut(n);
            leaf::l2p(
                p,
                &unit(),
                &local,
                &u,
                &mut ws,
                potential,
                Some(gradient.as_chunks_mut::<3>().0),
            );
        }
        for choice in p2p_choices("the_leaf_operators_follow_the_p2p_choice") {
            let op = LaplaceOperator::new(tables(M2lStrategy::Rotation, p).clone(), true, n)
                .with_p2p(choice)
                .unwrap();
            // P2M of charges.
            let mut got = vec![0.0; len(p)];
            op.clone().p2m_leaf(&source_chunk(&u, &q), &mut got);
            let mut want = vec![0.0; len(p)];
            match choice {
                P2pChoice::Reference => leaf::p2m(p, &unit(), &u, &q, &mut ws, &mut want),
                P2pChoice::Isa(isa) => LeafKernel::new(isa).unwrap().p2m(
                    p,
                    [0.0; 3],
                    1.0,
                    &u,
                    &q,
                    &mut LeafScratch::new(p, 1),
                    &mut want,
                ),
                P2pChoice::Auto => unreachable!("p2p_choices names the ISAs"),
            }
            assert_eq!(bits(&got), bits(&want), "P2M, {choice}, p = {p}");
            // L2P with gradients: the reference's bits under every choice.
            let mut output = vec![0.0; 4 * n];
            op.clone().l2p_leaf(&local, &target_chunk(&u), &mut output);
            assert_eq!(bits(&output), bits(&want_l2p), "L2P, {choice}, p = {p}");
            // P2M of dipoles (the moments in the leaf's units).
            let mut dipole_op =
                LaplaceOperator::new(tables(M2lStrategy::Rotation, p).clone(), true, n)
                    .with_sources(SourceType::Dipoles)
                    .with_p2p(choice)
                    .unwrap();
            let chunk: Vec<f64> = u
                .iter()
                .flatten()
                .chain(d.iter().flatten())
                .copied()
                .collect();
            let mut got = vec![0.0; len(p)];
            dipole_op.p2m_leaf(&chunk, &mut got);
            let mut want = vec![0.0; len(p)];
            match choice {
                P2pChoice::Reference => leaf::p2m_dipoles(p, &unit(), &u, &d, &mut ws, &mut want),
                P2pChoice::Isa(isa) => LeafKernel::new(isa).unwrap().p2m_dipoles(
                    p,
                    [0.0; 3],
                    1.0,
                    &u,
                    &d,
                    &mut LeafScratch::new(p, 1),
                    &mut want,
                ),
                P2pChoice::Auto => unreachable!("p2p_choices names the ISAs"),
            }
            assert_eq!(bits(&got), bits(&want), "dipole P2M, {choice}, p = {p}");
        }
    }
}
