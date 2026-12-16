//! The diagonal form's rounding per pair under damping, in the input-relative measure (Helmholtz
//! CH5.1c1; docs/helmholtz/tasks/CH5.1c1.md): the pair evidence for the damping factor of the bound
//! of proposal §3.6.
//!
//! The bound of an offset class c on a level of circumradius a and degree p,
//!
//! ```text
//! E = C_T u |k||t| max_{j ≤ 2p} (2j + 1)|h_j(k|t|)| e^{Im(k)(|t| + 2a)} + C₀ u,
//! ```
//!
//! takes its damping factor from spike S6, which fitted it in the per-pair relative norm: the error
//! over the pair's own field, which decays like e^{−Im(k) d} over the pair's distances d while the
//! rounding keeps the size of the undamped terms. In the input-relative measure (CH1.3c's input-side
//! weighting) the same difference is taken over the field of the same charges with k replaced by
//! Re k, and there the factor over-predicts by up to 10²⁵ while E′, the bound without it, under-predicts
//! by up to 3.4·10⁶ (CH4.3a's report §5). This module measures, per pair, what a factor between the two
//! must cover:
//!
//! ```text
//! E_d(β_t, β_a) = (E′ − C₀ u) e^{Im(k)(β_t |t| + β_a 2a)} + C₀ u,
//! ```
//!
//! with E′ = (E − C₀ u) e^{−Im(k)(|t| + 2a)} + C₀ u (the rows keep E′ − C₀ u, [`PairRow::term`]): S6's factor at (1, 1), E′ at (0, 0), the factor of
//! the radii alone at (0, β_a). Every form is a function of k, the level, p and the class (proposal §2,
//! constraint 9).
//!
//! # The chain and the measures
//!
//! One pair of boxes of half-width 1 (circumradius a = √3), the source box at the origin and the
//! target box at the class's representative offset t = 2 rep, k̂ = (k a / a)(1 + iη) in the level's
//! units (as `tetraleaf-tables`' CH4.3a study, `the_bound_on_the_fmms_levels`, from which the chain is
//! ported): the multipole of complex charges by ref's P2M at degree p, then
//!
//! - the tables' diagonal M2L ([`DiagonalM2l`] of the build, S → F, the pair, F → R into a zero local),
//! - ref's RCR M2L at (p, p) of the same multipole,
//!
//! both locals evaluated by ref's L2P at the target box's points. Per pair:
//!
//! - **per pair** ([`PairRow::per_pair`]): the larger of the relative ℓ2 errors of φ̃ and ∇φ̃ of the
//!   diagonal form against RCR (CH1.3d1's, CH4.3a's measure; within 2E under S6's factor);
//! - **input-relative** ([`PairRow::input`]): the ℓ2 norm of the same differences over the ℓ2 norm of
//!   the charges' undamped direct field (k replaced by Re k) at the targets, the larger of φ̃'s and
//!   ∇φ̃'s. Where it lies near E's floor (2 C₀u < input < [`EXTENDED_BELOW`] C₀u) the difference is
//!   taken against ref's chain in double-double ([`ExtendedM2l`], CH4.3c1) instead, so that RCR's own
//!   rounding is not taken for the diagonal form's ([`PairRow::extended`]).
//!
//! # The units
//!
//! A unit is (k a, η, p) ([`Unit`]). Two sets ([`Set`]):
//!
//! - [`Set::S6`]: S6's damped kinds (`spikes/diagonal/SPIKE_REPORT.md` §1.4), η ∈ [`S6_ETAS`],
//!   k a = 2^{j/2} for j = 3 ..= [`S6_MAX_J`] (2.83 … 128), the degrees of the default rule at x = Re(k) a
//!   and ε / f for ε of [`D1_TOLERANCES`] and f ∈ [`S6_FACTORS`] (the tolerances CH5.1b's complex-k term
//!   asks: ε_l ≥ ε / 100);
//! - [`Set::W1`]: the FMM's levels on CH5.1a's damped W1 grid, Re kD ∈ [`W1_RE`] × Im kD ∈ [`W1_IM`], the
//!   domain the unit cube (a₀ = √3/2), levels l ≥ 2 with k a_l = Re kD √3 / 2^{l+1} ≥ [`MIN_KA`], D1's six
//!   ε, the degrees `DegreeRule::CH5_1B.degree_for` (CH5.1b's complex-k term, the default's when the set
//!   was made; named since Helmholtz CH5.4b2 changed the default, so that CH5.1c1's units repeat).
//!
//! In both a level is kept only where the default pruning (θ_D = [`DEFAULT_PRUNING_THRESHOLD`]) keeps it
//! at ε with its leaves one level below, the least pruning any tree gives it ([`pruned`]); the
//! diagonal form takes no pruned level. A unit two origins reach is measured once ([`units`]).
//!
//! # The placements
//!
//! [`Placement::Uniform`]: [`UNIFORM_SOURCES`] uniform points in the source box and its eight corners,
//! [`UNIFORM_TARGETS`] and the corners in the target box (CH4.3a's). [`Placement::Far`]: a cluster of
//! [`FAR_SOURCES`] points at the source box's corner farthest from the target box and one of
//! [`FAR_TARGETS`] at the target box's corner farthest from the source, within [`CORNER_REACH`] of the
//! box's width: the largest source–target distances, up to |t| + 2a (S6's W1 patches, whose points
//! sat beyond |t|). Complex charges with parts uniform in [−1, 1).

use tetraleaf_exec::geometry::Domain;
use tetraleaf_exec::helmholtz::rules::{DEFAULT_PRUNING_THRESHOLD, pruned_levels};
use tetraleaf_exec::helmholtz::{DegreeRule, TransferBuild, Wavenumber};
use tetraleaf_math::Complex;
use tetraleaf_octree::PhysicalBox;
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::diagonal::{ExtendedLocal, ExtendedM2l, Grid, classes};
use tetraleaf_ref::helmholtz::{Level, Workspace, leaf, rcr};
use tetraleaf_tables::geometry::m2l_offset_index;
use tetraleaf_tables::helmholtz::diagonal::{
    CLASS_COUNT, Conversions, DiagonalM2l, LevelBuffers, class_bounds, m2l_level,
};
use tetraleaf_tables::parts::Serial;

use crate::SplitMix64;

type C = Complex<f64>;

/// D1's six tolerances (decision D1: 10⁻³ to 10⁻⁸).
pub const D1_TOLERANCES: [f64; 6] = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8];

/// S6's damped kinds, η = Im k / Re k.
pub const S6_ETAS: [f64; 2] = [0.1, 1.0];

/// The largest j of S6's k a = 2^{j/2} kept here (128: the FMM's levels in D1 reach k a = 108).
pub const S6_MAX_J: u32 = 14;

/// The factors f of [`Set::S6`]'s tolerances ε / f.
pub const S6_FACTORS: [f64; 3] = [1.0, 10.0, 100.0];

/// Re kD of [`Set::W1`] (CH5.1a's W1 grid).
pub const W1_RE: [f64; 5] = [10.0, 30.0, 100.0, 300.0, 500.0];

/// Im kD of [`Set::W1`] (CH5.1a's, with 3 added).
pub const W1_IM: [f64; 6] = [1.0, 3.0, 10.0, 30.0, 100.0, 300.0];

/// The smallest k a of a [`Set::W1`] level (CH4.3a's lower end; the bound's rule reaches below S6's
/// 2.8, the time rule does not).
pub const MIN_KA: f64 = 1.35;

/// The uniform points of a [`Placement::Uniform`] source box (its eight corners added).
pub const UNIFORM_SOURCES: usize = 40;

/// The uniform points of a [`Placement::Uniform`] target box (its eight corners added).
pub const UNIFORM_TARGETS: usize = 24;

/// The points of a [`Placement::Far`] source cluster.
pub const FAR_SOURCES: usize = 48;

/// The points of a [`Placement::Far`] target cluster.
pub const FAR_TARGETS: usize = 32;

/// How far a [`Placement::Far`] point lies from its corner, at most, per coordinate, in units of
/// the box's width.
pub const CORNER_REACH: f64 = 0.05;

/// Below this many C₀ u an input-relative difference above 2 C₀ u is read against the chain in
/// double-double (module documentation).
pub const EXTENDED_BELOW: f64 = 1e3;

/// A unit: the level's k a = Re(k) a, η = Im k / Re k, and the degree p.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Unit {
    /// Re(k) a, a the level's circumradius.
    pub ka: f64,
    /// Im k / Re k.
    pub eta: f64,
    /// The degree.
    pub p: usize,
}

impl Unit {
    /// k̂ in the units of a box of half-width 1 (a = √3).
    pub fn k_hat(&self) -> C {
        let re = self.ka / 3f64.sqrt();
        C::new(re, self.eta * re)
    }
}

/// The two sets of units (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Set {
    /// S6's damped kinds at the default rule's degrees.
    S6,
    /// The FMM's levels on CH5.1a's damped W1 grid at CH5.1b's degrees.
    W1,
}

impl Set {
    /// The set's name in the example's options and outputs.
    pub fn name(self) -> &'static str {
        match self {
            Self::S6 => "s6",
            Self::W1 => "w1",
        }
    }
}

/// Where a unit comes from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Origin {
    /// [`Set::S6`]: k a = 2^{j/2}, η, and the degree at ε / f.
    S6 {
        /// The FMM's tolerance ε.
        epsilon: f64,
        /// The factor f.
        factor: f64,
    },
    /// [`Set::W1`]: the case (Re kD, Im kD), the level and ε.
    W1 {
        /// Re kD.
        re_kd: f64,
        /// Im kD.
        im_kd: f64,
        /// The level.
        level: usize,
        /// The FMM's tolerance ε.
        epsilon: f64,
    },
}

impl Origin {
    /// The FMM's tolerance ε of the origin.
    pub fn epsilon(&self) -> f64 {
        match *self {
            Self::S6 { epsilon, .. } | Self::W1 { epsilon, .. } => epsilon,
        }
    }

    /// A short label: `s6:<ε>/<f>` or `w1:<re>+<im>i/l<level>/<ε>`.
    pub fn label(&self) -> String {
        match *self {
            Self::S6 { epsilon, factor } => format!("s6:{epsilon:e}/{factor}"),
            Self::W1 {
                re_kd,
                im_kd,
                level,
                epsilon,
            } => format!("w1:{re_kd}+{im_kd}i/l{level}/{epsilon:e}"),
        }
    }
}

/// Whether the default pruning drops a level of box width w (in any unit) at κ = Im k in its inverse
/// and tolerance ε, with the leaves one level below: `pruned_levels` on the unit cube at level 2 with
/// leaf level 3 and k scaled to the same κ w, which reads e^{−κ (w − w/2)} (w/2)/w ≤ θ_D ε. The least
/// pruning any tree gives the level (finer leaves prune more).
pub fn pruned(kappa_w: f64, epsilon: f64) -> bool {
    if kappa_w <= 0.0 {
        return false;
    }
    // On the unit cube level 2 has width 1/4: κ = 4 κ w there.
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
        .expect("the unit cube is a domain");
    let k = Wavenumber::new(1.0, 4.0 * kappa_w).expect("a complex wavenumber");
    pruned_levels(&k, &domain, epsilon, DEFAULT_PRUNING_THRESHOLD, 3) > 2
}

/// κ w of a unit: Im(k) times the box's width 2a/√3.
fn kappa_w(ka: f64, eta: f64) -> f64 {
    eta * ka * 2.0 / 3f64.sqrt()
}

/// The units of [`Set::S6`] with their origins, in the order η, j, ε, f (repeats kept; [`units`]
/// merges them).
pub fn s6_units() -> Vec<(Unit, Origin)> {
    let rule = DegreeRule::CALIBRATED;
    let mut out = Vec::new();
    for &eta in &S6_ETAS {
        for j in 3..=S6_MAX_J {
            let ka = 2f64.powf(f64::from(j) / 2.0);
            for &epsilon in &D1_TOLERANCES {
                if pruned(kappa_w(ka, eta), epsilon) {
                    continue;
                }
                for &factor in &S6_FACTORS {
                    let p = rule.degree(ka, epsilon / factor);
                    out.push((Unit { ka, eta, p }, Origin::S6 { epsilon, factor }));
                }
            }
        }
    }
    out
}

/// The units of [`Set::W1`] with their origins, in the order Re kD, Im kD, level, ε (repeats kept).
pub fn w1_units() -> Vec<(Unit, Origin)> {
    let rule = DegreeRule::CH5_1B;
    let a0 = 3f64.sqrt() / 2.0;
    let mut out = Vec::new();
    for &re_kd in &W1_RE {
        for &im_kd in &W1_IM {
            let k = Wavenumber::new(re_kd, im_kd).expect("a complex wavenumber");
            for level in 2usize.. {
                let a = 3f64.sqrt() / f64::from(1u32 << (level + 1));
                let ka = re_kd * a;
                if ka < MIN_KA {
                    break;
                }
                let eta = im_kd / re_kd;
                for &epsilon in &D1_TOLERANCES {
                    if pruned(kappa_w(ka, eta), epsilon) {
                        continue;
                    }
                    let p = rule.degree_for(&k, a, a0, epsilon);
                    let origin = Origin::W1 {
                        re_kd,
                        im_kd,
                        level,
                        epsilon,
                    };
                    out.push((Unit { ka, eta, p }, origin));
                }
            }
        }
    }
    out
}

/// The units of `sets`, each once with every origin, in the order first reached.
pub fn units(sets: &[Set]) -> Vec<(Unit, Vec<Origin>)> {
    let mut out: Vec<(Unit, Vec<Origin>)> = Vec::new();
    for set in sets {
        let list = match set {
            Set::S6 => s6_units(),
            Set::W1 => w1_units(),
        };
        for (unit, origin) in list {
            match out.iter_mut().find(|(u, _)| same_unit(u, &unit)) {
                Some((_, origins)) => origins.push(origin),
                None => out.push((unit, vec![origin])),
            }
        }
    }
    out
}

/// Two units are the same where p agrees and k a and η agree to 10⁻¹².
fn same_unit(a: &Unit, b: &Unit) -> bool {
    a.p == b.p && (a.ka - b.ka).abs() <= 1e-12 * a.ka && (a.eta - b.eta).abs() <= 1e-12 * a.eta
}

/// The placements of the module documentation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Placement {
    /// Uniform in each box with its eight corners (CH4.3a's).
    Uniform,
    /// Clusters at the two farthest corners.
    Far,
}

impl Placement {
    /// The placement's name in the example's options and outputs.
    pub fn name(self) -> &'static str {
        match self {
            Self::Uniform => "uniform",
            Self::Far => "far",
        }
    }

    /// The sources (in the box of half-width 1 at the origin) and the targets (in the box at `t`)
    /// of a pair at offset `t` (in half-widths), from `seed`.
    pub fn points(self, t: [f64; 3], seed: u64) -> (Vec<[f64; 3]>, Vec<[f64; 3]>) {
        let mut rng = SplitMix64::new(0xC5_1C1 ^ seed);
        match self {
            Self::Uniform => (
                uniform(&mut rng, [0.0; 3], UNIFORM_SOURCES),
                uniform(&mut rng, t, UNIFORM_TARGETS),
            ),
            Self::Far => {
                // The source corner away from t, the target corner beyond it; a zero component
                // takes +1 at the source and −1 at the target, so the two are 2 apart there.
                let away: [f64; 3] = core::array::from_fn(|i| if t[i] > 0.0 { -1.0 } else { 1.0 });
                let source_corner = away;
                let target_corner: [f64; 3] = core::array::from_fn(|i| t[i] - away[i]);
                (
                    cluster(&mut rng, [0.0; 3], source_corner, FAR_SOURCES),
                    cluster(&mut rng, t, target_corner, FAR_TARGETS),
                )
            }
        }
    }
}

/// `n` uniform points in the box of half-width 1 at `centre`, then its eight corners.
fn uniform(rng: &mut SplitMix64, centre: [f64; 3], n: usize) -> Vec<[f64; 3]> {
    let mut points: Vec<[f64; 3]> = (0..n)
        .map(|_| core::array::from_fn(|i| centre[i] + rng.range(-1.0, 1.0)))
        .collect();
    for corner in 0..8 {
        let sign = |bit: usize| if corner >> bit & 1 == 1 { 1.0 } else { -1.0 };
        points.push(core::array::from_fn(|i| centre[i] + sign(i)));
    }
    points
}

/// `n` points of the box of half-width 1 at `centre` within [`CORNER_REACH`] of its width (2) from
/// its corner `corner`, per coordinate.
fn cluster(rng: &mut SplitMix64, centre: [f64; 3], corner: [f64; 3], n: usize) -> Vec<[f64; 3]> {
    let reach = 2.0 * CORNER_REACH;
    (0..n)
        .map(|_| {
            core::array::from_fn(|i| {
                let inward = (centre[i] - corner[i]).signum();
                corner[i] + inward * reach * rng.uniform()
            })
        })
        .collect()
}

/// Complex charges with parts uniform in [−1, 1).
fn charges(n: usize, seed: u64) -> Vec<C> {
    let mut rng = SplitMix64::new(0x00C5_1C1C ^ seed);
    (0..n)
        .map(|_| C::new(rng.range(-1.0, 1.0), rng.range(-1.0, 1.0)))
        .collect()
}

/// One measured (unit, build, placement, class).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairRow {
    /// The class (an index into `tetraleaf_ref::helmholtz::diagonal::classes()`).
    pub class: usize,
    /// |t| in half-widths.
    pub distance: f64,
    /// E′ − C₀ u: the bound's Hankel term of the build's constants without the damping factor and
    /// without the floor, kept apart from the floor so that the rows never form E′ − C₀ u from E′ (it is
    /// formed once, as (E − C₀ u) e^{−x}, which rounds only where the term with S6's factor lies below
    /// about u C₀ u).
    pub term: f64,
    /// The floor C₀ u.
    pub floor: f64,
    /// Im(k̂) |t|.
    pub x_distance: f64,
    /// Im(k̂) 2a.
    pub x_radii: f64,
    /// The per-pair relative error against RCR (module documentation).
    pub per_pair: f64,
    /// The input-relative error (module documentation).
    pub input: f64,
    /// Whether `input` was read against the chain in double-double.
    pub extended: bool,
}

impl PairRow {
    /// E_d(β_t, β_a) of the module documentation.
    pub fn bound(&self, beta_t: f64, beta_a: f64) -> f64 {
        bound_damped(
            self.term,
            self.floor,
            beta_t * self.x_distance + beta_a * self.x_radii,
        )
    }

    /// The least β_a with `input` ≤ 2 E_d(β_t, β_a) ([`least_radii_exponent`]).
    pub fn least_beta_a(&self, beta_t: f64) -> f64 {
        least_radii_exponent(
            self.input,
            self.term,
            self.floor,
            beta_t * self.x_distance,
            self.x_radii,
        )
    }
}

/// τ e^x + f: a bound's Hankel term τ = E′ − C₀ u without its damping factor, times the factor e^x,
/// plus the floor f = C₀ u.
pub fn bound_damped(term: f64, floor: f64, x: f64) -> f64 {
    term * x.exp() + floor
}

/// The Hankel term τ = E′ − C₀ u of a bound `e` with S6's factor e^{x} and floor `floor`: (e − f) e^{−x}.
pub fn undamped_term(e: f64, floor: f64, x: f64) -> f64 {
    (e - floor) * (-x).exp()
}

/// The least y such that `measured` ≤ 2 (τ e^{x_t + y x_a} + f): y = (ln((m/2 − f)/τ) − x_t)/x_a; −∞
/// where m/2 ≤ f (no factor needed) and +∞ where x_a = 0 and a factor would be needed (real k: no
/// exponent helps).
pub fn least_radii_exponent(measured: f64, term: f64, floor: f64, x_t: f64, x_a: f64) -> f64 {
    let half = measured / 2.0;
    if half <= floor {
        return f64::NEG_INFINITY;
    }
    let need = ((half - floor) / term).ln() - x_t;
    if x_a > 0.0 {
        need / x_a
    } else if need <= 0.0 {
        f64::NEG_INFINITY
    } else {
        f64::INFINITY
    }
}

/// The field at targets: φ̃ and ∇φ̃.
struct Field {
    potential: Vec<C>,
    gradient: Vec<[C; 3]>,
}

impl Field {
    fn gradient_flat(&self) -> Vec<C> {
        self.gradient.iter().flatten().copied().collect()
    }
}

/// ℓ2 norm.
fn norm(v: &[C]) -> f64 {
    v.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt()
}

/// ℓ2 norm of a − b.
fn norm_diff(a: &[C], b: &[C]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).norm_sqr())
        .sum::<f64>()
        .sqrt()
}

/// max(‖φ̃_a − φ̃_b‖ / ‖φ̃_s‖, ‖∇φ̃_a − ∇φ̃_b‖ / ‖∇φ̃_s‖).
fn error_over(a: &Field, b: &Field, scale: &Field) -> f64 {
    let phi = norm_diff(&a.potential, &b.potential) / norm(&scale.potential);
    let grad = norm_diff(&a.gradient_flat(), &b.gradient_flat()) / norm(&scale.gradient_flat());
    phi.max(grad)
}

/// max(‖φ̃_d‖ / ‖φ̃_s‖, ‖∇φ̃_d‖ / ‖∇φ̃_s‖) of a field `d` over `scale`.
fn size_over(d: &Field, scale: &Field) -> f64 {
    (norm(&d.potential) / norm(&scale.potential))
        .max(norm(&d.gradient_flat()) / norm(&scale.gradient_flat()))
}

/// L2P of `local` at `x` in the box of half-width 1 at `centre`.
fn evaluate(
    p: usize,
    level: &Level<f64>,
    centre: [f64; 3],
    local: &[f64],
    x: &[[f64; 3]],
) -> Field {
    let mut field = Field {
        potential: vec![C::new(0.0, 0.0); x.len()],
        gradient: vec![[C::new(0.0, 0.0); 3]; x.len()],
    };
    leaf::l2p(
        p,
        level,
        &Frame::new(centre, 1.0),
        local,
        x,
        &mut Workspace::new(p),
        &mut field.potential,
        Some(&mut field.gradient),
    );
    field
}

/// The field of charges `q` at `sources` on the targets `x`, Σ q e^{ikr}/r and its gradient in x, in
/// the units of `leaf::l2p` on a level of half-width 1 (1/(4π) left out, §3.1).
fn direct_field(k: C, sources: &[[f64; 3]], q: &[C], x: &[[f64; 3]]) -> Field {
    let i = C::new(0.0, 1.0);
    let mut field = Field {
        potential: vec![C::new(0.0, 0.0); x.len()],
        gradient: vec![[C::new(0.0, 0.0); 3]; x.len()],
    };
    for (t, xt) in x.iter().enumerate() {
        for (y, &qj) in sources.iter().zip(q) {
            let d: [f64; 3] = core::array::from_fn(|c| xt[c] - y[c]);
            let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let e = (i * k * r).exp() * qj;
            field.potential[t] += e / r;
            let radial = e * (i * k * r - 1.0) / (r * r * r);
            for (g, &dc) in field.gradient[t].iter_mut().zip(&d) {
                *g += radial * dc;
            }
        }
    }
    field
}

/// The frame of the box at offset `o` (in boxes) on a level of half-width 1.
fn frame(o: [i32; 3]) -> Frame<f64> {
    Frame::new(o.map(|x| 2.0 * f64::from(x)), 1.0)
}

/// The tables' level call for one pair: S → F, the pair, F → R into a zero local.
fn tables_local(
    m2l: &DiagonalM2l<f64>,
    conversions: &Conversions<f64>,
    offset: usize,
    multipole: &[f64],
) -> Vec<f64> {
    let mut local = vec![0.0; multipole.len()];
    let mut buffers = LevelBuffers::new(conversions, 1, 1);
    m2l_level(
        conversions,
        multipole,
        &[0],
        &mut local,
        &[0],
        &[0, 1],
        &[0],
        &mut buffers,
        |_, _, signature, accumulator| m2l.pair(offset, signature, accumulator),
    );
    local
}

/// The measured rows of one unit: per build of `builds`, per placement of `placements`, the 34
/// classes, in that order. The transfer functions are built once per build, RCR's M2L table once
/// per class; a row's points and charges come from `seed`, the class and the placement alone, so
/// the builds see the same pairs.
pub fn measure(
    unit: Unit,
    builds: &[TransferBuild],
    placements: &[Placement],
    seed: u64,
) -> Vec<(TransferBuild, Placement, PairRow)> {
    let p = unit.p;
    let k = unit.k_hat();
    let level = Level::new(k, 1.0);
    let a = 3f64.sqrt();
    let all: Vec<usize> = (0..CLASS_COUNT).collect();
    let conversions = Conversions::<f64>::new(p, level.scale());
    let built: Vec<(TransferBuild, DiagonalM2l<f64>, Vec<f64>, f64)> = builds
        .iter()
        .map(|&build| {
            let constants = build.bound_constants(false);
            let floor = constants.c_0 * constants.unit_roundoff;
            let m2l = DiagonalM2l::<f64>::build(p, k, &all, build, &Serial, None);
            (build, m2l, class_bounds(p, k, constants), floor)
        })
        .collect();
    let grid = Grid::<f64>::new(p);
    let extended = ExtendedM2l::new(&grid, &level);
    let undamped_k = C::new(k.re, 0.0);
    let mut rows = Vec::new();
    // Per class: RCR's table, then per placement the pair, then per build the diagonal form.
    let mut per_class: Vec<Vec<(TransferBuild, Placement, PairRow)>> = Vec::new();
    for (c, class) in classes().iter().enumerate() {
        let o = class.representative;
        let (from, to) = (frame([0; 3]), frame(o));
        let centre = to.centre;
        let distance = 2.0 * f64::from(o[0] * o[0] + o[1] * o[1] + o[2] * o[2]).sqrt();
        let offset = m2l_offset_index(o.map(i64::from)).expect("a V offset");
        let table = rcr::m2l_table(p, p, &level, &from, &to);
        let mut extended_transfer = None;
        let mut out = Vec::new();
        for &placement in placements {
            let s = seed
                .wrapping_mul(1_000_003)
                .wrapping_add(97 * c as u64 + placement as u64);
            let (sources, targets) = placement.points(centre, s);
            let q = charges(sources.len(), s);
            let mut m = vec![0.0; 2 * (p + 1) * (p + 1)];
            leaf::p2m(
                p,
                &level,
                &from,
                &sources,
                &q,
                &mut Workspace::new(p),
                &mut m,
            );
            let mut rcr_local = vec![0.0; m.len()];
            rcr::m2l(
                p,
                p,
                &level,
                &from,
                &to,
                &table,
                &mut Workspace::new(p),
                &m,
                &mut rcr_local,
            );
            let reference = evaluate(p, &level, centre, &rcr_local, &targets);
            let undamped_field = direct_field(undamped_k, &sources, &q, &targets);
            let mut exact: Option<ExtendedLocal> = None;
            for (build, m2l, bounds, floor) in &built {
                let local = tables_local(m2l, &conversions, offset, &m);
                let got = evaluate(p, &level, centre, &local, &targets);
                let per_pair = error_over(&got, &reference, &reference);
                let mut input = error_over(&got, &reference, &undamped_field);
                let mut read_extended = false;
                if input > 2.0 * floor && input < EXTENDED_BELOW * floor {
                    let transfer = extended_transfer
                        .get_or_insert_with(|| extended.transfer(&grid, &from, &to));
                    let exact = exact.get_or_insert_with(|| extended.apply(transfer, &m));
                    let delta = evaluate(p, &level, centre, &exact.difference(&local), &targets);
                    input = size_over(&delta, &undamped_field);
                    read_extended = true;
                }
                let x_distance = k.im * distance;
                let x_radii = k.im * 2.0 * a;
                let row = PairRow {
                    class: c,
                    distance,
                    term: undamped_term(bounds[c], *floor, x_distance + x_radii),
                    floor: *floor,
                    x_distance,
                    x_radii,
                    per_pair,
                    input,
                    extended: read_extended,
                };
                out.push((*build, placement, row));
            }
        }
        per_class.push(out);
    }
    // Reorder to build, placement, class.
    for &build in builds {
        for &placement in placements {
            for class_rows in &per_class {
                rows.extend(
                    class_rows
                        .iter()
                        .filter(|(b, pl, _)| *b == build && *pl == placement)
                        .copied(),
                );
            }
        }
    }
    rows
}
