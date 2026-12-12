//! The dipole P2M and P2L (Helmholtz CH9.0a; CONVENTIONS §3.15, "Dipole sources").
//!
//! - The series P2M → M2P and P2L → L2P against `p2p::direct_sum_dipoles`, on the box and
//!   points of `leaf_series` (the centre and the corners among the P2M sources): relative ℓ2
//!   over the targets, potential and gradient separately; at p₀ ≤ 1e-12, above 1e-7 at a
//!   lower pₜ, falling from pₜ to (pₜ + p₀)/2 to p₀.
//! - The coefficients against the fourth-order central difference of the charge P2M and P2L
//!   in the source positions (the independent path for the derivative code): ‖·‖₂ of the
//!   difference over both planes relative to ‖·‖₂ of the dipole coefficients, ≤ 1e-8.
//! - Real k and real moments: an exactly real multipole.
//! - Yukawa two ways: the real forms against the complex ones at k = iκ through
//!   M̂^Y = i⁻ⁿ M̂ and L̂^Y = iⁿ L̂, bit for bit (the complex operators at k = iκ perform the
//!   real ones' operations plus operations on exact zeros), and their series against
//!   `p2p::direct_sum_dipoles_yukawa`.
//! - k → 0 against Laplace's dipole P2M and P2L (§3.7) under the diagonal map of proposal
//!   §3.4 (`leaf_limit`'s), per degree relative to the mapped magnitudes of the sources one
//!   at a time: P2M (e^β M̂, undamped) within 0.55 (|k| a)² and P2L (e^{−β} L̂) within
//!   1.1 (|k| ρ_max)², each plus 1e-13, at |k| a = 10⁻², 10⁻⁴, 10⁻⁶. The dipole's remainder
//!   is that of the charge's basis function and its derivative: for P2M
//!   (|k|a)² (1/(2(2n + 3)) + 1/(n(2n + 3))) ≤ 0.3 (|k|a)², for P2L
//!   (|k|ρ)² (1/(2(2n − 1)) + 1/((n + 1)(2n − 1))) and (|k|ρ)²/2 at degree 0, where
//!   (1 − ikρ) e^{ikρ} − 1 = k²ρ²/2 + O(k³ρ³). Degree 0 of P2M has no Laplace counterpart
//!   (M̃₀⁰ = 0): |M̂₀⁰| ≈ Y₀⁰ (|k|²ρ/3) |d · ρ̂| ≤ Y₀⁰ |k|² a Σ|dⱼ| / 2.
//! - The translations apply unchanged: P2M → M2M → M2P, P2L → L2L → L2P and
//!   P2M → M2L → L2P through RCR against the direct sum, as `translation_series`.

use tetraleaf_ref::helmholtz::{Level, Workspace, leaf, p2p};
use tetraleaf_ref::{Workspace as LaplaceWorkspace, leaf as laplace};

use crate::common::{C, SplitMix64, Worst, distance, rel_l2, rel_l2_gradient};
use crate::dipoles_p2p::{complex_moments, complexify_moments, moment_norm, real_moments};
use crate::leaf_common::{
    CENTRE, Field, HALF, KINDS, Kind, circumradius, frame, inside, level, shell, wavenumber,
};
use crate::leaf_limit::{MODULI, P, PATHS, Path, coefficients, map_local, map_multipole, slots};
use crate::translation_common::{Method, Translation};

const CONVERGED: f64 = 1e-12;
const TRUNCATED: f64 = 1e-7;
const AT_ROUND_OFF: f64 = 1e-13;

/// Dipole P2M or P2L of complex moments at degree p on the test box, both planes.
fn form(p: usize, k: C, multipole: bool, sources: &[[f64; 3]], dipoles: &[[C; 3]]) -> Vec<f64> {
    let (level, frame, mut ws) = (level(k), frame(), Workspace::new(p));
    let mut out = vec![0.0; 2 * (p + 1) * (p + 1)];
    if multipole {
        leaf::p2m_dipoles(p, &level, &frame, sources, dipoles, &mut ws, &mut out);
    } else {
        leaf::p2l_dipoles(p, &level, &frame, sources, dipoles, &mut ws, &mut out);
    }
    out
}

/// The field of an expansion of the test box at the targets (M2P or L2P), with gradients.
fn evaluate(p: usize, k: C, multipole: bool, coefficients: &[f64], targets: &[[f64; 3]]) -> Field {
    let (level, frame, mut ws) = (level(k), frame(), Workspace::new(p));
    let mut field = Field::zero(targets.len());
    let (phi, grad) = (&mut field.potential, Some(&mut field.gradient[..]));
    if multipole {
        leaf::m2p(p, &level, &frame, coefficients, targets, &mut ws, phi, grad);
    } else {
        leaf::l2p(p, &level, &frame, coefficients, targets, &mut ws, phi, grad);
    }
    field
}

fn exact(k: C, sources: &[[f64; 3]], dipoles: &[[C; 3]], targets: &[[f64; 3]]) -> Field {
    let mut field = Field::zero(targets.len());
    p2p::direct_sum_dipoles(
        k,
        sources,
        dipoles,
        targets,
        &mut field.potential,
        Some(&mut field.gradient),
    );
    field
}

fn errors(field: &Field, exact: &Field) -> [f64; 2] {
    [
        rel_l2(&field.potential, &exact.potential),
        rel_l2_gradient(&field.gradient, &exact.gradient),
    ]
}

/// The two targets on the z-axis through the centre at distance d.
fn on_axis(d: f64) -> [[f64; 3]; 2] {
    [d, -d].map(|z| [CENTRE[0], CENTRE[1], CENTRE[2] + z])
}

/// Sources, moments and targets of one series.
struct Problem {
    multipole: bool,
    sources: Vec<[f64; 3]>,
    dipoles: Vec<[C; 3]>,
    targets: Vec<[f64; 3]>,
}

impl Problem {
    fn new(multipole: bool, seed: u64) -> Self {
        let a = circumradius();
        let mut rng = SplitMix64::new(seed);
        let (sources, mut targets) = if multipole {
            let s = inside(&mut rng, 60, true);
            (s, shell(&mut rng, 40, 2.5 * a))
        } else {
            let s = shell(&mut rng, 60, 2.5 * a);
            (s, inside(&mut rng, 40, true))
        };
        targets.extend(on_axis(if multipole { 2.5 * a } else { 0.5 * a }));
        let dipoles = complex_moments(&mut rng, sources.len());
        Self {
            multipole,
            sources,
            dipoles,
            targets,
        }
    }

    fn errors(&self, p: usize, k: C, exact: &Field) -> [f64; 2] {
        let c = form(p, k, self.multipole, &self.sources, &self.dipoles);
        errors(&evaluate(p, k, self.multipole, &c, &self.targets), exact)
    }
}

fn check_series(kind: Kind, ka: f64, [pt, p0]: [usize; 2], worst: &mut Worst) {
    let k = wavenumber(kind, ka / circumradius());
    let pm = (pt + p0) / 2;
    for multipole in [true, false] {
        let problem = Problem::new(multipole, 0x090a_003b + p0 as u64);
        let exact = exact(k, &problem.sources, &problem.dipoles, &problem.targets);
        let errors = [pt, pm, p0].map(|p| problem.errors(p, k, &exact));
        let names = if multipole {
            ["P2M→M2P φ", "P2M→M2P ∇φ"]
        } else {
            ["P2L→L2P φ", "P2L→L2P ∇φ"]
        };
        for (j, name) in names.iter().enumerate() {
            let [truncated, middle, full] = errors.map(|e| e[j]);
            println!(
                "{kind:?} |k|a = {ka}: dipole {name} p = {pt}: {truncated:.1e}, {pm}: {middle:.1e}, {p0}: {full:.1e}"
            );
            assert!(
                truncated > TRUNCATED,
                "{kind:?} |k|a = {ka} {name}: {truncated:.1e} at p = {pt} is not truncated"
            );
            assert!(
                truncated > middle && (middle > full || middle <= AT_ROUND_OFF),
                "{kind:?} |k|a = {ka} {name}: the error does not fall"
            );
            worst.record(full, || format!("{kind:?} |k|a = {ka} {name} p = {p0}"));
        }
    }
}

#[test]
fn dipole_series_against_the_direct_sum() {
    let mut worst = Worst::default();
    for kind in KINDS {
        for (ka, degrees) in [(0.5, [12, 40]), (5.0, [12, 48]), (30.0, [36, 76])] {
            check_series(kind, ka, degrees, &mut worst);
        }
    }
    worst.check(CONVERGED, "dipole series at p₀");
}

/// Strong damping, as `leaf_series`: Im(k) a = 100 (Yukawa) and about 70 (arg k = π/4).
#[test]
fn dipole_series_under_strong_damping() {
    let mut worst = Worst::default();
    for kind in [Kind::Imaginary, Kind::Complex] {
        check_series(kind, 100.0, [60, 116], &mut worst);
    }
    worst.check(CONVERGED, "dipole series at p₀, strong damping");
}

/// The charge P2M or P2L of the fourth-order central difference in the source positions,
/// with the moments times the stencil's weights as charges.
fn differenced(
    p: usize,
    k: C,
    multipole: bool,
    sources: &[[f64; 3]],
    dipoles: &[[C; 3]],
    h: f64,
) -> Vec<f64> {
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
    let (level, frame, mut ws) = (level(k), frame(), Workspace::new(p));
    let mut out = vec![0.0; 2 * (p + 1) * (p + 1)];
    if multipole {
        leaf::p2m(p, &level, &frame, &points, &charges, &mut ws, &mut out);
    } else {
        leaf::p2l(p, &level, &frame, &points, &charges, &mut ws, &mut out);
    }
    out
}

fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>().sqrt()
}

#[test]
fn coefficients_against_differences() {
    let p = 30;
    let mut worst = Worst::default();
    let a = circumradius();
    let mut rng = SplitMix64::new(0x090a_003c);
    let inner = inside(&mut rng, 20, true);
    let outer = shell(&mut rng, 20, 2.5 * a);
    let moments = complex_moments(&mut rng, 20 + 9);
    for kind in KINDS {
        for ka in [1e-3, 0.5, 5.0, 30.0] {
            let k = wavenumber(kind, ka / a);
            for (multipole, sources) in [(true, &inner), (false, &outer)] {
                let dipoles = &moments[..sources.len()];
                let got = form(p, k, multipole, sources, dipoles);
                let want = differenced(p, k, multipole, sources, dipoles, 1e-5);
                let diff: Vec<f64> = got.iter().zip(&want).map(|(g, w)| g - w).collect();
                worst.record(norm(&diff) / norm(&got), || {
                    format!("{kind:?} |k|a = {ka}, multipole {multipole}")
                });
            }
        }
    }
    worst.check(1e-8, "dipole coefficients against differences, relative ℓ2");
}

#[test]
fn real_k_and_real_moments_give_a_real_multipole() {
    let p = 20;
    let mut rng = SplitMix64::new(0x090a_003d);
    let sources = inside(&mut rng, 20, true);
    let dipoles = complexify_moments(&real_moments(&mut rng, sources.len()));
    for ka in [1e-3, 0.5, 5.0, 30.0] {
        let k = wavenumber(Kind::Real, ka / circumradius());
        let m = form(p, k, true, &sources, &dipoles);
        let (re, im) = m.split_at(m.len() / 2);
        assert!(norm(re) > 0.0);
        assert!(im.iter().all(|&x| x == 0.0), "|k|a = {ka}: imaginary plane");
    }
}

/// iⁿ.
fn i_pow(n: usize) -> C {
    [
        C::new(1.0, 0.0),
        C::new(0.0, 1.0),
        C::new(-1.0, 0.0),
        C::new(0.0, -1.0),
    ][n % 4]
}

#[test]
fn yukawa_two_ways() {
    let mut worst = Worst::default();
    let a = circumradius();
    let mut rng = SplitMix64::new(0x090a_003e);
    let inner = inside(&mut rng, 30, true);
    let outer = shell(&mut rng, 30, 2.5 * a);
    let real = real_moments(&mut rng, 30 + 9);
    for ka in [1e-3, 0.5, 5.0, 30.0, 100.0] {
        let p = if ka > 50.0 { 60 } else { 30 };
        let kappa = ka / a;
        let k = C::new(0.0, kappa);
        let level = Level::new(k, HALF);
        let frame = frame();
        let mut ws = Workspace::new(p);
        let len = (p + 1) * (p + 1);
        for (multipole, sources) in [(true, &inner), (false, &outer)] {
            let d = &real[..sources.len()];
            let complex = form(p, k, multipole, sources, &complexify_moments(d));
            let mut yukawa = vec![0.0; len];
            if multipole {
                leaf::p2m_dipoles_yukawa(p, &level, &frame, sources, d, &mut ws, &mut yukawa);
            } else {
                leaf::p2l_dipoles_yukawa(p, &level, &frame, sources, d, &mut ws, &mut yukawa);
            }
            let (mut diff, mut size) = (0.0, 0.0);
            for n in 0..=p {
                // M̂^Y = i⁻ⁿ M̂, L̂^Y = iⁿ L̂.
                let rotate = if multipole {
                    i_pow(4 - n % 4)
                } else {
                    i_pow(n)
                };
                for i in n * n..(n + 1) * (n + 1) {
                    let c = C::new(complex[i], complex[len + i]) * rotate;
                    diff += (c - C::new(yukawa[i], 0.0)).norm_sqr();
                    size += yukawa[i] * yukawa[i];
                }
            }
            worst.record((diff / size).sqrt(), || {
                format!("κa = {ka}, multipole {multipole}")
            });
        }
    }
    worst.check(
        0.0,
        "Yukawa dipole forms against the complex ones, bit for bit",
    );
}

#[test]
fn yukawa_series_against_the_direct_sum() {
    let mut worst = Worst::default();
    let a = circumradius();
    for (ka, p) in [(0.5, 40), (5.0, 48), (30.0, 76)] {
        let kappa = ka / a;
        let k = C::new(0.0, kappa);
        let (level, frame) = (Level::new(k, HALF), frame());
        let mut ws = Workspace::new(p);
        for multipole in [true, false] {
            let problem = Problem::new(multipole, 0x090a_003f);
            let mut rng = SplitMix64::new(0x090a_0040);
            let d = real_moments(&mut rng, problem.sources.len());
            let n = problem.targets.len();
            let mut c = vec![0.0; (p + 1) * (p + 1)];
            let (mut phi, mut grad) = (vec![0.0; n], vec![[0.0; 3]; n]);
            if multipole {
                leaf::p2m_dipoles_yukawa(p, &level, &frame, &problem.sources, &d, &mut ws, &mut c);
                leaf::m2p_yukawa(
                    p,
                    &level,
                    &frame,
                    &c,
                    &problem.targets,
                    &mut ws,
                    &mut phi,
                    Some(&mut grad),
                );
            } else {
                leaf::p2l_dipoles_yukawa(p, &level, &frame, &problem.sources, &d, &mut ws, &mut c);
                leaf::l2p_yukawa(
                    p,
                    &level,
                    &frame,
                    &c,
                    &problem.targets,
                    &mut ws,
                    &mut phi,
                    Some(&mut grad),
                );
            }
            let (mut ephi, mut egrad) = (vec![0.0; n], vec![[0.0; 3]; n]);
            p2p::direct_sum_dipoles_yukawa(
                kappa,
                &problem.sources,
                &d,
                &problem.targets,
                &mut ephi,
                Some(&mut egrad),
            );
            let to_c = |v: &[f64]| v.iter().map(|&x| C::new(x, 0.0)).collect::<Vec<_>>();
            let to_cg = |g: &[[f64; 3]]| {
                g.iter()
                    .map(|g| g.map(|x| C::new(x, 0.0)))
                    .collect::<Vec<_>>()
            };
            let label = || format!("κa = {ka}, multipole {multipole}");
            worst.record(rel_l2(&to_c(&phi), &to_c(&ephi)), label);
            worst.record(rel_l2_gradient(&to_cg(&grad), &to_cg(&egrad)), label);
        }
    }
    worst.check(CONVERGED, "Yukawa dipole series at p₀");
}

/// The dipole P2M or P2L of real moments on a path of `leaf_limit`, per slot.
fn limit_form(path: Path, k: C, multipole: bool, sources: &[[f64; 3]], d: &[[f64; 3]]) -> Vec<C> {
    let level = Level::new(k, HALF);
    let frame = frame();
    let mut ws = Workspace::new(P);
    let len = (P + 1) * (P + 1);
    match path {
        Path::Complex(_) => coefficients(
            path,
            &form(P, k, multipole, sources, &complexify_moments(d)),
        ),
        Path::Yukawa => {
            let mut out = vec![0.0; len];
            if multipole {
                leaf::p2m_dipoles_yukawa(P, &level, &frame, sources, d, &mut ws, &mut out);
            } else {
                leaf::p2l_dipoles_yukawa(P, &level, &frame, sources, d, &mut ws, &mut out);
            }
            coefficients(path, &out)
        }
    }
}

/// Laplace's dipole P2M or P2L (§3.7) on the test box.
fn laplace_form(multipole: bool, sources: &[[f64; 3]], d: &[[f64; 3]]) -> Vec<f64> {
    let mut ws = LaplaceWorkspace::new(P);
    let mut out = vec![0.0; (P + 1) * (P + 1)];
    if multipole {
        laplace::p2m_dipoles(P, &frame(), sources, d, &mut ws, &mut out);
    } else {
        laplace::p2l_dipoles(P, &frame(), sources, d, &mut ws, &mut out);
    }
    out
}

/// Per degree n ≥ 1 (P2M) or n ≥ 0 (P2L): ‖undamp Ĉₙ − D C̃ₙ‖₂ / Bₙ, with Bₙ from the
/// sources one at a time; and |Ĉ₀⁰| for P2M.
fn limit_errors(
    path: Path,
    k: C,
    multipole: bool,
    sources: &[[f64; 3]],
    d: &[[f64; 3]],
    undamp: f64,
) -> (Vec<f64>, f64) {
    let phase = path.phase(k);
    let map = |n, m| {
        if multipole {
            map_multipole(phase, n, m)
        } else {
            map_local(phase, n, m)
        }
    };
    let helmholtz = limit_form(path, k, multipole, sources, d);
    let all = laplace_form(multipole, sources, d);
    let mut magnitude = [0.0; P + 1];
    for (&y, &dj) in sources.iter().zip(d) {
        let single = laplace_form(multipole, &[y], &[dj]);
        for (n, b) in magnitude.iter_mut().enumerate() {
            let norm: f64 = slots(n)
                .map(|(m, i)| (map(n, m) * single[i]).norm_sqr())
                .sum();
            *b += norm.sqrt();
        }
    }
    let first = usize::from(multipole);
    let errors = (first..=P)
        .map(|n| {
            let diff: f64 = slots(n)
                .map(|(m, i)| (helmholtz[i] * undamp - map(n, m) * all[i]).norm_sqr())
                .sum();
            diff.sqrt() / magnitude[n]
        })
        .collect();
    (errors, (helmholtz[0] * undamp).norm())
}

#[test]
fn limit_k_to_zero_against_laplace() {
    let a = circumradius();
    let mut rng = SplitMix64::new(0x090a_0041);
    let inner = inside(&mut rng, 30, true);
    let outer = shell(&mut rng, 30, 2.5 * a);
    let d_inner = real_moments(&mut rng, inner.len());
    let d_outer = real_moments(&mut rng, outer.len());
    let rho_max = outer
        .iter()
        .map(|&y| distance(y, CENTRE))
        .fold(0.0, f64::max);
    let y00 = (1.0 / (4.0 * std::f64::consts::PI)).sqrt();
    let total: f64 = d_inner
        .iter()
        .map(|d| moment_norm(d.map(|x| C::new(x, 0.0))))
        .sum();
    let (mut m_worst, mut m0_worst, mut l_worst) =
        (Worst::default(), Worst::default(), Worst::default());
    for path in PATHS {
        for ka in MODULI {
            let k = path.k(ka);
            let km = k.norm();
            let beta = k.im * a;
            let (errors, degree0) = limit_errors(path, k, true, &inner, &d_inner, beta.exp());
            for (n, e) in (1..).zip(errors) {
                m_worst.record(e / (0.55 * ka * ka + AT_ROUND_OFF), || {
                    format!("{path:?} |k|a = {ka:e} n = {n}: {e:.1e}")
                });
            }
            m0_worst.record(
                degree0 / (y00 * km * km * a * total / 2.0 + AT_ROUND_OFF),
                || format!("{path:?} |k|a = {ka:e}: {degree0:.1e}"),
            );
            let x = km * rho_max;
            let (errors, _) = limit_errors(path, k, false, &outer, &d_outer, (-beta).exp());
            for (n, e) in errors.into_iter().enumerate() {
                l_worst.record(e / (1.1 * x * x + AT_ROUND_OFF), || {
                    format!("{path:?} |k|a = {ka:e} n = {n}: {e:.1e}")
                });
            }
        }
    }
    m_worst.check(1.0, "dipole P2M undamped against Laplace, error / bound");
    m0_worst.check(1.0, "dipole P2M degree 0, |M̂₀⁰| / bound");
    l_worst.check(1.0, "dipole P2L undamped against Laplace, error / bound");
}

/// The dipole input of a translation (P2M or P2L in its input box).
fn chain_input(t: Translation, k: C, p: usize, sources: &[[f64; 3]], d: &[[C; 3]]) -> Vec<f64> {
    let (from, _) = t.frames();
    let level = Level::new(k, from.radius);
    let mut ws = Workspace::new(p);
    let mut out = vec![0.0; 2 * (p + 1) * (p + 1)];
    if t.input_is_multipole() {
        leaf::p2m_dipoles(p, &level, &from, sources, d, &mut ws, &mut out);
    } else {
        leaf::p2l_dipoles(p, &level, &from, sources, d, &mut ws, &mut out);
    }
    out
}

#[test]
fn translations_apply_unchanged() {
    let mut worst = Worst::default();
    let chains = [
        (Translation::M2m(3), [(0.5, 40), (5.0, 48), (30.0, 80)]),
        (Translation::L2l(4), [(0.5, 40), (5.0, 48), (30.0, 80)]),
        (
            Translation::M2l([3, 2, -2]),
            [(0.5, 24), (5.0, 32), (30.0, 80)],
        ),
    ];
    for (t, cases) in chains {
        let mut rng = SplitMix64::new(0x090a_0042);
        let (_, to) = t.frames();
        let a_out = 3.0_f64.sqrt() * to.radius;
        let sources = t.sources(&mut rng, 30);
        let d = complex_moments(&mut rng, sources.len());
        let targets = if t.output_is_multipole() {
            crate::translation_common::shell(&mut rng, 30, &to, 2.5 * a_out)
        } else {
            crate::translation_common::in_box(&mut rng, 30, &to, true)
        };
        for kind in KINDS {
            for (ka, p) in cases {
                let k = wavenumber(kind, ka / circumradius());
                let input = chain_input(t, k, p, &sources, &d);
                let output = t.apply(Method::Rcr, k, p, p, &input);
                let field = t.evaluate(k, p, &output, &targets);
                let want = exact(k, &sources, &d, &targets);
                let [e_phi, e_grad] = errors(&field, &want);
                let label = || format!("{t:?} {kind:?} |k|a = {ka} p = {p}");
                worst.record(e_phi, label);
                worst.record(e_grad, label);
            }
        }
    }
    worst.check(CONVERGED, "dipole chains through RCR");
}
