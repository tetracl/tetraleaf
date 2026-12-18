//! The dipole P2P and direct sum (Helmholtz CH9.0a; CONVENTIONS §3.15, "Dipole sources"):
//! against central differences of the charge direct sum, P2P against the direct sum, k = 0
//! against Laplace's dipoles (§3.7) and Yukawa two ways.
//!
//! Error measure: per target, the potential relative to the dipole term magnitudes
//! Σⱼ |dⱼ| |1 − ikrⱼ| |e^{ikrⱼ}|/rⱼ² and the gradient (the Euclidean norm of the complex
//! 3-vector) relative to Σⱼ |dⱼ| |e^{ikrⱼ}| (|1 − ikrⱼ| + |k²rⱼ² − 3 + 3ikrⱼ|)/rⱼ³, which bound
//! the terms; whole cases in the relative ℓ2 norm of proposal §9.1. |dⱼ| is the Euclidean
//! norm of the complex moment.

use tetraleaf_ref::helmholtz::p2p;
use tetraleaf_ref::p2p as laplace;

use crate::common::{
    C, Draws, SplitMix64, Worst, distance, gradient_error, rel_l2, rel_l2_gradient,
};
use crate::leaf_common::{KINDS, Kind, wavenumber};

/// `n` complex moments, each part of each component uniform in [−1, 1].
pub fn complex_moments(rng: &mut SplitMix64, n: usize) -> Vec<[C; 3]> {
    (0..n)
        .map(|_| core::array::from_fn(|_| C::new(rng.range(-1.0, 1.0), rng.range(-1.0, 1.0))))
        .collect()
}

/// `n` real moments, each component uniform in [−1, 1].
pub fn real_moments(rng: &mut SplitMix64, n: usize) -> Vec<[f64; 3]> {
    (0..n)
        .map(|_| core::array::from_fn(|_| rng.range(-1.0, 1.0)))
        .collect()
}

/// Real moments as complex ones with zero imaginary parts.
pub fn complexify_moments(d: &[[f64; 3]]) -> Vec<[C; 3]> {
    d.iter().map(|d| d.map(|x| C::new(x, 0.0))).collect()
}

/// The Euclidean norm of a complex 3-vector.
pub fn moment_norm(d: [C; 3]) -> f64 {
    d.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt()
}

/// The dipole term magnitudes of a target x (module documentation).
fn magnitudes(k: C, sources: &[[f64; 3]], dipoles: &[[C; 3]], x: [f64; 3]) -> (f64, f64) {
    let i = C::new(0.0, 1.0);
    let (mut potential, mut gradient) = (0.0, 0.0);
    for (&y, &d) in sources.iter().zip(dipoles) {
        if x == y {
            continue;
        }
        let r = distance(x, y);
        let decay = (-k.im * r).exp();
        let one_minus = (1.0 - i * k * r).norm();
        let c = (k * k * r * r - 3.0 + 3.0 * i * k * r).norm();
        potential += moment_norm(d) * one_minus * decay / (r * r);
        gradient += moment_norm(d) * decay * (one_minus + c) / (r * r * r);
    }
    (potential, gradient)
}

/// Sources in [0, 1]³ and targets in [−0.5, 1.5]³ at least `gap` from every source.
fn points(rng: &mut SplitMix64, sources: usize, targets: usize, gap: f64) -> [Vec<[f64; 3]>; 2] {
    let s = rng.points(sources, [0.5; 3], 0.5);
    let mut t = Vec::new();
    while t.len() < targets {
        let x = rng.points(1, [0.5; 3], 1.0)[0];
        if s.iter().all(|&y| distance(x, y) >= gap) {
            t.push(x);
        }
    }
    [s, t]
}

/// The dipole field by the fourth-order central difference of the charge direct sum in the
/// source positions: Σⱼ Σₖ dⱼ,ₖ ∂/∂yₖ of the field of a unit charge at yⱼ, as one direct sum
/// over the shifted points with the stencil's weights times the moments as charges.
fn differenced(
    k: C,
    sources: &[[f64; 3]],
    dipoles: &[[C; 3]],
    targets: &[[f64; 3]],
    h: f64,
) -> (Vec<C>, Vec<[C; 3]>) {
    let stencil = [(2.0, -1.0), (1.0, 8.0), (-1.0, -8.0), (-2.0, 1.0)];
    let (mut points, mut charges) = (Vec::new(), Vec::new());
    for (&y, d) in sources.iter().zip(dipoles) {
        for (axis, &dk) in d.iter().enumerate() {
            for (step, weight) in stencil {
                let mut shifted = y;
                shifted[axis] += step * h;
                points.push(shifted);
                charges.push(dk * (weight / (12.0 * h)));
            }
        }
    }
    let mut potential = vec![C::new(0.0, 0.0); targets.len()];
    let mut gradient = vec![[C::new(0.0, 0.0); 3]; targets.len()];
    p2p::direct_sum(
        k,
        &points,
        &charges,
        targets,
        &mut potential,
        Some(&mut gradient),
    );
    (potential, gradient)
}

/// The direct sum against the differenced charge sum, potential and gradient, for the four
/// kinds of k at |k| up to 30 (|k| r up to about 50 over the points), complex moments.
#[test]
fn direct_sum_against_differences() {
    let (mut potential_worst, mut gradient_worst) = (Worst::default(), Worst::default());
    let mut rng = SplitMix64::new(0x090a_2026);
    let [sources, targets] = points(&mut rng, 30, 30, 0.1);
    let dipoles = complex_moments(&mut rng, sources.len());
    for kind in KINDS {
        for modulus in [0.5, 5.0, 30.0] {
            let k = wavenumber(kind, modulus);
            let mut phi = vec![C::new(0.0, 0.0); targets.len()];
            let mut grad = vec![[C::new(0.0, 0.0); 3]; targets.len()];
            p2p::direct_sum_dipoles(k, &sources, &dipoles, &targets, &mut phi, Some(&mut grad));
            let (phi_d, grad_d) = differenced(k, &sources, &dipoles, &targets, 1e-4);
            for (t, &x) in targets.iter().enumerate() {
                let (mp, mg) = magnitudes(k, &sources, &dipoles, x);
                let label = || format!("{kind:?} |k| = {modulus}, target {t}");
                potential_worst.record((phi[t] - phi_d[t]).norm() / mp, label);
                gradient_worst.record(gradient_error(grad[t], grad_d[t]) / mg, label);
            }
        }
    }
    potential_worst.check(1e-9, "dipole potential against differences");
    gradient_worst.check(1e-9, "dipole gradient against differences");
}

/// P2P against the direct sum: the same terms, summed in another order.
#[test]
fn p2p_against_the_direct_sum() {
    let mut worst = Worst::default();
    let mut rng = SplitMix64::new(0x090a_2027);
    let [sources, targets] = points(&mut rng, 200, 50, 1e-3);
    let dipoles = complex_moments(&mut rng, sources.len());
    for kind in KINDS {
        for modulus in [0.5, 5.0, 30.0] {
            let k = wavenumber(kind, modulus);
            let zero = || vec![C::new(0.0, 0.0); targets.len()];
            let zero_g = || vec![[C::new(0.0, 0.0); 3]; targets.len()];
            let (mut phi, mut grad) = (zero(), zero_g());
            p2p::p2p_dipoles(k, &sources, &dipoles, &targets, &mut phi, Some(&mut grad));
            let (mut exact, mut exact_g) = (zero(), zero_g());
            p2p::direct_sum_dipoles(
                k,
                &sources,
                &dipoles,
                &targets,
                &mut exact,
                Some(&mut exact_g),
            );
            let label = || format!("{kind:?} |k| = {modulus}");
            worst.record(rel_l2(&phi, &exact), label);
            worst.record(rel_l2_gradient(&grad, &exact_g), label);
            // Without the gradient, the potential is the same.
            let mut alone = zero();
            p2p::p2p_dipoles(k, &sources, &dipoles, &targets, &mut alone, None);
            assert_eq!(alone, phi, "{kind:?} |k| = {modulus}: potential alone");
        }
    }
    worst.check(1e-13, "dipole P2P against the direct sum, relative ℓ2");
}

/// k = 0 with real moments: the real parts are Laplace's dipole P2P and direct sum bit for
/// bit, the imaginary parts zero.
#[test]
fn zero_k_is_laplace_bit_for_bit() {
    let mut rng = SplitMix64::new(0x090a_2028);
    let [sources, targets] = points(&mut rng, 100, 40, 1e-3);
    let real = real_moments(&mut rng, sources.len());
    let dipoles = complexify_moments(&real);
    let k = C::new(0.0, 0.0);
    let n = targets.len();
    for direct in [false, true] {
        let (mut phi, mut grad) = (vec![C::new(0.0, 0.0); n], vec![[C::new(0.0, 0.0); 3]; n]);
        let (mut lphi, mut lgrad) = (vec![0.0; n], vec![[0.0; 3]; n]);
        if direct {
            p2p::direct_sum_dipoles(k, &sources, &dipoles, &targets, &mut phi, Some(&mut grad));
            laplace::direct_sum_dipoles(&sources, &real, &targets, &mut lphi, Some(&mut lgrad));
        } else {
            p2p::p2p_dipoles(k, &sources, &dipoles, &targets, &mut phi, Some(&mut grad));
            laplace::p2p_dipoles(&sources, &real, &targets, &mut lphi, Some(&mut lgrad));
        }
        for t in 0..n {
            assert_eq!(phi[t].re, lphi[t], "direct {direct}: potential at {t}");
            assert_eq!(
                phi[t].im, 0.0,
                "direct {direct}: imaginary potential at {t}"
            );
            for c in 0..3 {
                assert_eq!(
                    grad[t][c].re, lgrad[t][c],
                    "direct {direct}: gradient at {t}"
                );
                assert_eq!(
                    grad[t][c].im, 0.0,
                    "direct {direct}: imaginary gradient at {t}"
                );
            }
        }
    }
}

/// Yukawa two ways: the complex dipole term at k = iκ with real moments against the real
/// one, bit for bit from zeroed outputs, P2P and direct sum.
#[test]
fn yukawa_two_ways_bit_for_bit() {
    let mut rng = SplitMix64::new(0x090a_2029);
    let [sources, targets] = points(&mut rng, 100, 40, 1e-3);
    let real = real_moments(&mut rng, sources.len());
    let dipoles = complexify_moments(&real);
    let n = targets.len();
    for kappa in [1e-3, 0.5, 5.0, 30.0] {
        let k = C::new(0.0, kappa);
        for direct in [false, true] {
            let (mut phi, mut grad) = (vec![C::new(0.0, 0.0); n], vec![[C::new(0.0, 0.0); 3]; n]);
            let (mut yphi, mut ygrad) = (vec![0.0; n], vec![[0.0; 3]; n]);
            if direct {
                p2p::direct_sum_dipoles(k, &sources, &dipoles, &targets, &mut phi, Some(&mut grad));
                p2p::direct_sum_dipoles_yukawa(
                    kappa,
                    &sources,
                    &real,
                    &targets,
                    &mut yphi,
                    Some(&mut ygrad),
                );
            } else {
                p2p::p2p_dipoles(k, &sources, &dipoles, &targets, &mut phi, Some(&mut grad));
                p2p::p2p_dipoles_yukawa(
                    kappa,
                    &sources,
                    &real,
                    &targets,
                    &mut yphi,
                    Some(&mut ygrad),
                );
            }
            for t in 0..n {
                assert_eq!(phi[t].re, yphi[t], "κ = {kappa}, direct {direct}: at {t}");
                assert_eq!(phi[t].im, 0.0, "κ = {kappa}, direct {direct}: at {t}");
                for c in 0..3 {
                    assert_eq!(grad[t][c].re, ygrad[t][c], "κ = {kappa}: gradient at {t}");
                    assert_eq!(grad[t][c].im, 0.0, "κ = {kappa}: gradient at {t}");
                }
            }
        }
    }
}

/// Targets at the sources: each coincident pair adds nothing, so the sum over the sources
/// equals the sum over the other sources, and the output is finite.
#[test]
fn coincident_pairs_are_skipped() {
    let mut rng = SplitMix64::new(0x090a_2030);
    let sources = rng.points(20, [0.5; 3], 0.5);
    let dipoles = complex_moments(&mut rng, sources.len());
    let k = wavenumber(Kind::Complex, 3.0);
    let n = sources.len();
    let (mut phi, mut grad) = (vec![C::new(0.0, 0.0); n], vec![[C::new(0.0, 0.0); 3]; n]);
    p2p::p2p_dipoles(k, &sources, &dipoles, &sources, &mut phi, Some(&mut grad));
    for t in 0..n {
        let (others, moments): (Vec<_>, Vec<_>) = sources
            .iter()
            .zip(&dipoles)
            .enumerate()
            .filter(|&(j, _)| j != t)
            .map(|(_, (&y, &d))| (y, d))
            .unzip();
        let (mut one, mut one_g) = ([C::new(0.0, 0.0)], [[C::new(0.0, 0.0); 3]]);
        p2p::p2p_dipoles(
            k,
            &others,
            &moments,
            &sources[t..=t],
            &mut one,
            Some(&mut one_g),
        );
        assert!(phi[t].re.is_finite() && phi[t].im.is_finite());
        assert_eq!(phi[t], one[0], "potential at {t}");
        assert_eq!(grad[t], one_g[0], "gradient at {t}");
    }
}
