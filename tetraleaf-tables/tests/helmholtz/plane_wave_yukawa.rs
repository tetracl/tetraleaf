//! Yukawa's exponential M2L (Helmholtz CH2.1d2; `tetraleaf_tables::helmholtz::plane_wave::pair`,
//! "Yukawa"): FMM3D's quadratures at κ = 2k̂ = 2iκ̂ on the imaginary axis (the first column of
//! its domains) and the pair chain's real path, one real multipole plane in and one real local
//! plane out, against Yukawa's RCR (`HelmholtzTables::m2l` with k̂₀ = iκ̂₀, CH2.1a).
//!
//! Error measure: `plane_wave_pair`'s, on Yukawa's real form: the multipole of real point charges
//! in the source box (Σ|q| = 1, `p2m_yukawa` in stored form) translated to every V offset along
//! every direction merge and shift gives it, both locals evaluated by `l2p_yukawa` at the 27 points
//! {−½, 0, ½}³ of the target box, the largest |Δ| over them in box widths, twice the level units'
//! r_l φ̃ (the quadrature's absolute norm, in which FMM3D states its errors). The bound is
//! [`CHAIN_BOUND`] times the domain's stated error, at degrees that resolve the multipole
//! ([`resolved`]). Where RCR itself lies farther than the stated error from the direct sum
//! Σ q e^{−κ̂|u|}/|u| (strongly damped domains at iprec 1's degrees: at κ = 22i and p = 40 RCR
//! errs by 1.3·10⁻⁹ against a stated 1.1·10⁻¹⁰, and by 6·10⁻¹² at p = 60), the waves are held to
//! the direct sum within the same bound instead, as Helmholtz CH4.2a holds the diagonal form to
//! RCR's own error at E's floor.

use tetraleaf_math::{Complex, Layout};
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::{Level, Workspace, leaf};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, m2l_offsets};
use tetraleaf_tables::helmholtz::plane_wave::quadrature::{IM_BREAKS, NX, NY, domain_of};
use tetraleaf_tables::helmholtz::plane_wave::{PlaneWaveLevel, Precision, Quadrature};
use tetraleaf_tables::helmholtz::{DEFAULT_BLOCK_BUDGET, HelmholtzTables};

use super::plane_wave_pair::{CHAIN_BOUND, PRECISIONS, directions, resolved, sources, targets};

type C = Complex<f64>;

/// The errors of one κ, precision and degree: the waves against RCR (the module documentation),
/// and each against the direct sum Σ q e^{−κ̂|u|}/|u| (level units), in the same measure.
#[derive(Clone, Copy, Debug)]
struct Errors {
    against_rcr: f64,
    waves: f64,
    rcr: f64,
    stated: f64,
}

/// The largest errors ([`Errors`]) of level 2 of a Yukawa tree with κ = 2k̂₂ = iκ at `precision`
/// and degree p, over the offsets `step` apart.
fn yukawa_pair_error(kappa: f64, precision: Precision, p: usize, step: usize) -> Errors {
    // κ₂ = 2k̂₂ = k̂₀/2.
    let k_root = C::new(0.0, 2.0 * kappa);
    let rcr = HelmholtzTables::<f64>::build(k_root, &[0, 0, p], DEFAULT_BLOCK_BUDGET);
    let k_hat = rcr.k_hat(2);
    assert_eq!(2.0 * k_hat, C::new(0.0, kappa));
    let quadrature = Quadrature::new(2.0 * k_hat, precision).expect("κ in the tables");
    let waves = PlaneWaveLevel::<f64>::new(k_hat, p, &quadrature);
    assert!(waves.is_yukawa());
    assert_eq!(waves.local_planes(), 1);
    let len = Layout::new(p).len();
    let level = Level::new(k_hat, 1.0);
    let mut ws = Workspace::new(p);
    let (points, charges) = sources(true, 2);
    let charges: Vec<f64> = charges.iter().map(|q| q.re).collect();
    let mut multipole = vec![0.0; len];
    leaf::p2m_yukawa(
        p,
        &level,
        &Frame::new([0.0; 3], 1.0),
        &points,
        &charges,
        &mut ws,
        &mut multipole,
    );
    let mut rcr_scratch = rcr.scratch();
    let mut scratch = waves.scratch();
    let (mut worst, mut waves_direct, mut rcr_direct) = (0.0f64, 0.0f64, 0.0f64);
    for index in (0..M2L_OFFSET_COUNT).step_by(step) {
        let d = m2l_offsets()[index];
        let to = Frame::new(d.map(|x| 2.0 * x as f64), 1.0);
        let targets = targets(d);
        let direct: Vec<f64> = targets
            .iter()
            .map(|x| {
                points
                    .iter()
                    .zip(&charges)
                    .map(|(y, q)| {
                        let r = (0..3).map(|a| (x[a] - y[a]).powi(2)).sum::<f64>().sqrt();
                        q * (-k_hat.im * r).exp() / r
                    })
                    .sum()
            })
            .collect();
        let mut expected = vec![0.0; len];
        rcr.m2l(2, index, &multipole, 1, &mut expected, 1, &mut rcr_scratch);
        let mut reference = vec![0.0; targets.len()];
        leaf::l2p_yukawa(
            p,
            &level,
            &to,
            &expected,
            &targets,
            &mut ws,
            &mut reference,
            None,
        );
        for (a, b) in reference.iter().zip(&direct) {
            rcr_direct = rcr_direct.max(2.0 * (a - b).abs());
        }
        for direction in directions(index) {
            let mut local = vec![0.0; len];
            waves.m2l(index, direction, &multipole, 1, &mut local, &mut scratch);
            let mut got = vec![0.0; targets.len()];
            leaf::l2p_yukawa(p, &level, &to, &local, &targets, &mut ws, &mut got, None);
            for ((a, b), c) in got.iter().zip(&reference).zip(&direct) {
                worst = worst.max(2.0 * (a - b).abs());
                waves_direct = waves_direct.max(2.0 * (a - c).abs());
            }
        }
    }
    Errors {
        against_rcr: worst,
        waves: waves_direct,
        rcr: rcr_direct,
        stated: quadrature.stated_error(),
    }
}

/// Checks one κ at one precision (the degree [`resolved`] from the precision's base): within
/// [`CHAIN_BOUND`] times the stated error; returns the ratio.
fn check(kappa: f64, precision: Precision, step: usize) -> f64 {
    let base = PRECISIONS[precision.iprec() - 1].1;
    let p = resolved(base, C::new(0.0, kappa));
    let e = yukawa_pair_error(kappa, precision, p, step);
    let (error, stated) = (e.against_rcr, e.stated);
    // The trusted path: RCR, or the direct sum where RCR errs beyond the stated error.
    let rcr_trusted = e.rcr <= stated;
    let ratio = if rcr_trusted { error } else { e.waves } / stated;
    println!(
        "κ = {kappa:.4}i (domain {}), {precision:?}, p = {p}: {error:.2e} against RCR; against \
         the direct sum: waves {:.2e}, RCR {:.2e}; {ratio:.2} × the stated {stated:.1e} \
         against {}",
        domain_of(C::new(0.0, kappa)).expect("in the tables"),
        e.waves,
        e.rcr,
        if rcr_trusted { "RCR" } else { "the direct sum" }
    );
    assert!(
        ratio <= CHAIN_BOUND,
        "κ = {kappa}i, {precision:?}: {ratio:.2}×"
    );
    ratio
}

/// Debug: both node maps (Im κ < π/2 and ≥ π/2) and a strongly damped domain, offsets 7 apart.
#[test]
fn yukawa_against_rcr_with_fmm3ds_quadratures() {
    for (kappa, precision) in [
        (0.03, Precision::Iprec2),
        (1.2, Precision::Iprec1),
        (2.0, Precision::Iprec2),
        (3.0 * core::f64::consts::PI + 0.5, Precision::Iprec2),
        (11.5 * core::f64::consts::PI, Precision::Iprec1),
    ] {
        check(kappa, precision, 7);
    }
}

/// Every domain of the imaginary axis (19 per precision) near both of its corners and at its
/// centre, every offset and direction, iprec 1 to 3 (release; the report's table).
#[test]
#[ignore = "release: 19 domains × 3 points × 3 precisions, every offset"]
fn yukawa_against_rcr_on_every_domain() {
    let mut worst = [0.0f64; 3];
    for iy in 0..NY {
        let (lower, upper) = (IM_BREAKS[iy], IM_BREAKS[iy + 1]);
        let width = upper - lower;
        for kappa in [
            lower + 0.01 * width,
            0.5 * (lower + upper),
            upper - 0.01 * width,
        ] {
            assert_eq!(domain_of(C::new(0.0, kappa)), Some(1 + iy * NX));
            for (i, &(precision, _)) in PRECISIONS.iter().enumerate() {
                worst[i] = worst[i].max(check(kappa, precision, 1));
            }
        }
    }
    println!("the worst ratio per precision (iprec 1–3): {worst:.2?}");
}

/// The up and down waves of a Yukawa multipole represent its field above and below the box:
/// against `m2p_yukawa` at points two to three boxes away, within [`CHAIN_BOUND`] times the
/// stated error.
#[test]
fn yukawa_waves_represent_the_multipole() {
    let k_hat = C::new(0.0, 1.3);
    let p = 30;
    let q = Quadrature::new(2.0 * k_hat, Precision::Iprec2).expect("κ in the tables");
    let waves = PlaneWaveLevel::<f64>::new(k_hat, p, &q);
    let level = Level::new(k_hat, 1.0);
    let len = Layout::new(p).len();
    let mut ws = Workspace::new(p);
    let (points, charges) = sources(true, 1);
    let charges: Vec<f64> = charges.iter().map(|q| q.re).collect();
    let mut multipole = vec![0.0; len];
    leaf::p2m_yukawa(
        p,
        &level,
        &Frame::new([0.0; 3], 1.0),
        &points,
        &charges,
        &mut ws,
        &mut multipole,
    );
    let w = waves.wave_len();
    let (mut up, mut down) = (vec![0.0; w], vec![0.0; w]);
    let mut scratch = waves.scratch();
    waves.waves_of(0, &multipole, 1, &mut up, &mut down, &mut scratch);
    for u in [[0.3, -0.2, 2.0], [1.5, 2.5, 3.0], [-3.5, 0.5, 2.5]] {
        for (sign, x) in [(1.0, &up), (-1.0, &down)] {
            let point = [2.0 * u[0], 2.0 * u[1], 2.0 * sign * u[2]];
            let mut expected = [0.0];
            leaf::m2p_yukawa(
                p,
                &level,
                &Frame::new([0.0; 3], 1.0),
                &multipole,
                &[point],
                &mut ws,
                &mut expected,
                None,
            );
            let got = waves.evaluate(x, [u[0], u[1], sign * u[2]], sign > 0.0);
            let error = 2.0 * (got - C::new(expected[0], 0.0)).norm();
            assert!(
                error <= CHAIN_BOUND * q.stated_error(),
                "u = {u:?}, sign {sign}: {error:e} of {:e}",
                q.stated_error()
            );
        }
    }
}

/// Real and complex k keep two local planes; Yukawa's level one.
#[test]
fn the_local_planes_by_the_kind() {
    for (k_hat, planes) in [
        (C::new(1.0, 0.0), 2),
        (C::new(1.0, 0.5), 2),
        (C::new(0.0, 1.0), 1),
    ] {
        let q = Quadrature::new(2.0 * k_hat, Precision::Iprec1).expect("κ in the tables");
        let waves = PlaneWaveLevel::<f64>::new(k_hat, 6, &q);
        assert_eq!(waves.local_planes(), planes);
        assert_eq!(waves.is_yukawa(), planes == 1);
    }
}

#[test]
#[should_panic(expected = "2 multipole planes on Yukawa")]
fn two_multipole_planes_on_yukawa_are_refused() {
    let k_hat = C::new(0.0, 1.0);
    let q = Quadrature::new(2.0 * k_hat, Precision::Iprec1).expect("κ in the tables");
    let waves = PlaneWaveLevel::<f64>::new(k_hat, 4, &q);
    let len = Layout::new(4).len();
    let (mut up, mut down) = (vec![0.0; waves.wave_len()], vec![0.0; waves.wave_len()]);
    let mut scratch = waves.scratch();
    waves.waves_of(0, &vec![0.0; 2 * len], 2, &mut up, &mut down, &mut scratch);
}

#[test]
#[should_panic(expected = "local lengths")]
fn a_two_plane_local_on_yukawa_is_refused() {
    let k_hat = C::new(0.0, 1.0);
    let q = Quadrature::new(2.0 * k_hat, Precision::Iprec1).expect("κ in the tables");
    let waves = PlaneWaveLevel::<f64>::new(k_hat, 4, &q);
    let len = Layout::new(4).len();
    waves.add_local_from_frame(1, &vec![0.0; 2 * len], &mut vec![0.0; 2 * len]);
}

#[test]
#[should_panic(expected = "Yukawa's Re = 0 and Im > 0")]
fn a_zero_k_is_refused() {
    let q = Quadrature::new(C::new(0.0, 2.0), Precision::Iprec1).expect("κ in the tables");
    let nodes = tetraleaf_tables::helmholtz::plane_wave::pair::Nodes {
        lambda: q.lambda(),
        t: q.t(),
        weights: q.weights(),
        alpha: q.alpha_counts(),
        fourier: q.fourier_counts(),
    };
    let _ = PlaneWaveLevel::<f64>::from_nodes(C::new(0.0, 0.0), 4, nodes);
}
