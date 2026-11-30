//! Yukawa's truncation per pair in the near field's scale (Helmholtz CH2.3d1;
//! docs/helmholtz/tasks/CH2.3d1.md): the pair evidence for a Yukawa term of the degree rule.
//!
//! Spike S7 (`spikes/truncation`, its report §6) measured the chains P2M → M2L → L2P for k = iκ in
//! the per-pair relative norm, the error over the pair's own field, and found Yukawa asking 2–2.5
//! times the formula at κ a = 16–32: across a V offset the damped field is decades below the
//! terms of its expansion. In the full FMM a target's field is dominated by its near field, so this
//! module measures the same chains against **the near scale**: the ℓ2 error at the target box's
//! targets over the ℓ2 of the same sources' direct field at those targets moved into the box
//! face-adjacent to the source box, offset (1, 0, 0): the field a neighbour's targets see from these
//! sources, near-adjacent pairs included, as a target's near field in the FMM includes them (the
//! measure of the H1 gate's G3, `tetraleaf-exec`'s `yukawa_strong_damping_loss_is_pruned`, against
//! the near chain's output). Two scales are kept beside it:
//!
//! - **the kernel scale**, √n_t ‖q‖₂ K(w), K(w) the kernel at one box width, e^{−κ w}/w for φ and
//!   (κ w + 1) e^{−κ w}/w² for ∇φ: pruning's reference shape (proposal §5.5), with no
//!   near-adjacent pair, so conservative; at the nearest offset's corners it is about the pair's
//!   own field;
//! - **the pair's own field** (S7's per-pair relative norm, the upper bound: S7 §6).
//!
//! The per-pair worst case lies far above what the full FMM needs at every κ a (S7's p* is about
//! twice the FMM's plateau, CH3.3), so the evidence a Yukawa term reads from here is how the degree
//! moves with κ a against its value at κ a → 0, not the degree itself.
//!
//! The chains, on `tetraleaf_ref`'s Yukawa operators in f64, with the M2L level's boxes of width 1
//! (half-width ½, circumradius a = √3/2) and κ = κ a / a:
//!
//! - [`Chain::C1`]: P2M in the source box S at degree p, the RCR M2L to the target box T at
//!   (p, p), L2P at T's targets;
//! - [`Chain::C2`]: P2M in S's eight children at p, M2M to S at p, the M2L at (p, p), L2L to T's
//!   eight children at p, L2P at each child's targets: one level more on each side at κ a / 2.
//!
//! Every V offset up to the cube's symmetries (the 16 classes of [`offsets`], (2, 0, 0) …
//! (3, 3, 3)), two placements ([`Placement`]) and [`DRAWS`] draws of the points and charges; a
//! degree's error is the largest over them, φ and ∇φ apart ([`PairErrors`]). Real charges uniform
//! in [−1, 1]. The smallest degree meeting a target is `helmholtz_calibration::Curve`'s, at three
//! degrees in a row.

use tetraleaf_math::Complex;
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::{Level, Workspace, leaf, p2p, rcr};

use crate::SplitMix64;
use crate::helmholtz_calibration::Curve;

/// The draws of points and charges per offset and placement.
pub const DRAWS: usize = 2;

/// The random points per box of a [`Placement::Uniform`] draw (its eight corners added).
pub const UNIFORM_POINTS: usize = 48;

/// The points near each corner of a [`Placement::Corners`] draw.
pub const CORNER_POINTS: usize = 6;

/// How far from its corner a [`Placement::Corners`] point lies, at most, per coordinate, in units
/// of the box's width.
pub const CORNER_REACH: f64 = 0.05;

/// The chain of the module documentation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Chain {
    /// P2M → M2L → L2P on one level.
    C1,
    /// P2M in the children → M2M → M2L → L2L → L2P in the children.
    C2,
}

impl Chain {
    /// The name, `c1` or `c2`.
    pub fn name(self) -> &'static str {
        match self {
            Self::C1 => "c1",
            Self::C2 => "c2",
        }
    }

    /// The chain of a name.
    pub fn from_name(name: &str) -> Option<Self> {
        match name {
            "c1" => Some(Self::C1),
            "c2" => Some(Self::C2),
            _ => None,
        }
    }
}

/// Where the points of a box lie, sources and targets alike.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Placement {
    /// [`UNIFORM_POINTS`] uniform in the box and its eight corners.
    Uniform,
    /// [`CORNER_POINTS`] within [`CORNER_REACH`] of each corner, and the corners (S7's worst
    /// placement at low frequency).
    Corners,
}

impl Placement {
    /// Both placements.
    pub const ALL: [Self; 2] = [Self::Uniform, Self::Corners];

    /// The name, `uniform` or `corners`.
    pub fn name(self) -> &'static str {
        match self {
            Self::Uniform => "uniform",
            Self::Corners => "corners",
        }
    }

    /// The points of a box of centre `c` and half-width `h`.
    fn points(self, rng: &mut SplitMix64, c: [f64; 3], h: f64) -> Vec<[f64; 3]> {
        let corner = |i: usize| -> [f64; 3] {
            std::array::from_fn(|d| c[d] + if i >> d & 1 == 1 { h } else { -h })
        };
        let mut points: Vec<[f64; 3]> = match self {
            Self::Uniform => (0..UNIFORM_POINTS)
                .map(|_| std::array::from_fn(|d| c[d] + rng.range(-h, h)))
                .collect(),
            Self::Corners => (0..8)
                .flat_map(|i| {
                    let k = corner(i);
                    (0..CORNER_POINTS)
                        .map(|_| {
                            std::array::from_fn(|d| {
                                // Inward from the corner by up to the reach.
                                let inward = if k[d] > c[d] { -1.0 } else { 1.0 };
                                k[d] + inward * rng.range(0.0, 2.0 * h * CORNER_REACH)
                            })
                        })
                        .collect::<Vec<_>>()
                })
                .collect(),
        };
        points.extend((0..8).map(corner));
        points
    }
}

/// The 16 V offsets up to the cube's symmetries: (i, j, k) with 3 ≥ i ≥ j ≥ k ≥ 0 and i ≥ 2.
pub fn offsets() -> Vec<[i32; 3]> {
    let mut out = Vec::new();
    for i in 2..=3 {
        for j in 0..=i {
            for k in 0..=j {
                out.push([i, j, k]);
            }
        }
    }
    out
}

/// A chain's errors at one degree, the largest over the offsets, placements and draws, in the
/// three scales of the module documentation; each [φ, ∇φ].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PairErrors {
    /// The errors over the near scale.
    pub near: [f64; 2],
    /// The errors over the kernel scale √n_t ‖q‖₂ K(w).
    pub kernel: [f64; 2],
    /// The errors over the pair's own field (S7's per-pair relative norm).
    pub own: [f64; 2],
}

impl PairErrors {
    fn max(self, other: Self) -> Self {
        let m = |a: [f64; 2], b: [f64; 2]| [a[0].max(b[0]), a[1].max(b[1])];
        Self {
            near: m(self.near, other.near),
            kernel: m(self.kernel, other.kernel),
            own: m(self.own, other.own),
        }
    }
}

/// A field at targets: potentials and gradients.
#[derive(Clone, Debug, PartialEq)]
pub struct Field {
    /// φ at each target.
    pub potential: Vec<f64>,
    /// ∇φ at each target.
    pub gradient: Vec<[f64; 3]>,
}

impl Field {
    fn zero(n: usize) -> Self {
        Self {
            potential: vec![0.0; n],
            gradient: vec![[0.0; 3]; n],
        }
    }

    /// The ℓ2 norms of φ and of ∇φ (over the 3-vectors).
    pub fn norms(&self) -> [f64; 2] {
        let phi = self.potential.iter().map(|v| v * v).sum::<f64>().sqrt();
        let grad = self
            .gradient
            .iter()
            .flatten()
            .map(|v| v * v)
            .sum::<f64>()
            .sqrt();
        [phi, grad]
    }

    /// The ℓ2 norms of `self − other`.
    pub fn distance(&self, other: &Self) -> [f64; 2] {
        let phi = self
            .potential
            .iter()
            .zip(&other.potential)
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<f64>()
            .sqrt();
        let grad = self
            .gradient
            .iter()
            .flatten()
            .zip(other.gradient.iter().flatten())
            .map(|(a, b)| (a - b) * (a - b))
            .sum::<f64>()
            .sqrt();
        [phi, grad]
    }
}

/// The Yukawa direct field e^{−κr}/r of the charges at the targets (no 1/(4π), as the chains).
pub fn direct(kappa: f64, sources: &[[f64; 3]], charges: &[f64], targets: &[[f64; 3]]) -> Field {
    let mut field = Field::zero(targets.len());
    p2p::direct_sum_yukawa(
        kappa,
        sources,
        charges,
        targets,
        &mut field.potential,
        Some(&mut field.gradient),
    );
    field
}

/// The kernel scale of the module documentation, [φ, ∇φ], for boxes of width 1: √n_t ‖q‖₂ e^{−κ}
/// and √n_t ‖q‖₂ (κ + 1) e^{−κ}.
pub fn kernel_scale(kappa: f64, charges: &[f64], targets: usize) -> [f64; 2] {
    let scale = (targets as f64).sqrt() * charges.iter().map(|q| q * q).sum::<f64>().sqrt();
    let kernel = (-kappa).exp();
    [scale * kernel, scale * (kappa + 1.0) * kernel]
}

/// The circumradius of the M2L level's boxes (width 1).
pub fn circumradius() -> f64 {
    3f64.sqrt() / 2.0
}

/// One pair problem: a source box at the origin, a target box at an offset, their points and
/// charges, the exact field at the targets and the near scale.
#[derive(Clone, Debug)]
pub struct Pair {
    /// κ in the units of the M2L level's box width.
    pub kappa: f64,
    /// The chain.
    pub chain: Chain,
    /// The target box's centre (the offset).
    pub offset: [i32; 3],
    /// The sources in the source box.
    pub sources: Vec<[f64; 3]>,
    /// Their charges.
    pub charges: Vec<f64>,
    /// The targets in the target box.
    pub targets: Vec<[f64; 3]>,
    /// The exact field at the targets.
    pub exact: Field,
    /// The near scale: the norms of the same sources' field at the targets moved into the box
    /// face-adjacent to the source box, [φ, ∇φ].
    pub near: [f64; 2],
    /// The kernel scale √n_t ‖q‖₂ K(w), [φ, ∇φ] ([`kernel_scale`]).
    pub kernel: [f64; 2],
}

impl Pair {
    /// The pair at κ a (a the circumradius of the M2L level), offset, placement and draw.
    pub fn new(
        kappa_a: f64,
        chain: Chain,
        offset: [i32; 3],
        placement: Placement,
        draw: u64,
    ) -> Self {
        assert!(
            kappa_a.is_finite() && kappa_a > 0.0,
            "κ a must be finite and positive, got {kappa_a}"
        );
        let kappa = kappa_a / circumradius();
        let seed = draw
            ^ (offset[0] as u64) << 8
            ^ (offset[1] as u64) << 16
            ^ (offset[2] as u64) << 24
            ^ (placement as u64) << 32;
        let mut rng = SplitMix64::new(0xC2_3D1 ^ seed);
        let centre_t = offset.map(f64::from);
        let sources = placement.points(&mut rng, [0.0; 3], 0.5);
        let charges: Vec<f64> = sources.iter().map(|_| rng.range(-1.0, 1.0)).collect();
        let targets = placement.points(&mut rng, centre_t, 0.5);
        let exact = direct(kappa, &sources, &charges, &targets);
        let moved: Vec<[f64; 3]> = targets
            .iter()
            .map(|x| std::array::from_fn(|d| x[d] - centre_t[d] + if d == 0 { 1.0 } else { 0.0 }))
            .collect();
        let near = direct(kappa, &sources, &charges, &moved).norms();
        let kernel = kernel_scale(kappa, &charges, targets.len());
        Self {
            kappa,
            chain,
            offset,
            sources,
            charges,
            targets,
            exact,
            near,
            kernel,
        }
    }

    /// The chain's field at the targets at degree p.
    pub fn chain_field(&self, p: usize) -> Field {
        let k = Complex::new(0.0, self.kappa);
        let mut ws = Workspace::new(p);
        let parent = Level::new(k, 0.5);
        let s = Frame::new([0.0; 3], 0.5);
        let t = Frame::new(self.offset.map(f64::from), 0.5);
        let n = (p + 1) * (p + 1);
        let mut multipole = vec![0.0; n];
        match self.chain {
            Chain::C1 => leaf::p2m_yukawa(
                p,
                &parent,
                &s,
                &self.sources,
                &self.charges,
                &mut ws,
                &mut multipole,
            ),
            Chain::C2 => {
                let child = Level::new(k, 0.25);
                let table = rcr::m2m_table(p, p, &child);
                for c in 0..8 {
                    let frame = child_frame(&s, c);
                    let (points, charges): (Vec<[f64; 3]>, Vec<f64>) = self
                        .sources
                        .iter()
                        .zip(&self.charges)
                        .filter(|(y, _)| child_of(&s, y) == c)
                        .map(|(y, q)| (*y, *q))
                        .unzip();
                    let mut m = vec![0.0; n];
                    leaf::p2m_yukawa(p, &child, &frame, &points, &charges, &mut ws, &mut m);
                    rcr::m2m_yukawa(
                        p,
                        p,
                        &child,
                        &parent,
                        &frame,
                        &s,
                        &table,
                        &mut ws,
                        &m,
                        &mut multipole,
                    );
                }
            }
        }
        let mut local = vec![0.0; n];
        let table = rcr::m2l_table(p, p, &parent, &s, &t);
        rcr::m2l_yukawa(
            p, p, &parent, &s, &t, &table, &mut ws, &multipole, &mut local,
        );
        let mut field = Field::zero(self.targets.len());
        match self.chain {
            Chain::C1 => leaf::l2p_yukawa(
                p,
                &parent,
                &t,
                &local,
                &self.targets,
                &mut ws,
                &mut field.potential,
                Some(&mut field.gradient),
            ),
            Chain::C2 => {
                let child = Level::new(k, 0.25);
                let table = rcr::l2l_table(p, p, &child);
                for c in 0..8 {
                    let frame = child_frame(&t, c);
                    let mut l = vec![0.0; n];
                    rcr::l2l_yukawa(
                        p, p, &parent, &child, &t, &frame, &table, &mut ws, &local, &mut l,
                    );
                    let which: Vec<usize> = (0..self.targets.len())
                        .filter(|&i| child_of(&t, &self.targets[i]) == c)
                        .collect();
                    let points: Vec<[f64; 3]> = which.iter().map(|&i| self.targets[i]).collect();
                    let mut part = Field::zero(points.len());
                    leaf::l2p_yukawa(
                        p,
                        &child,
                        &frame,
                        &l,
                        &points,
                        &mut ws,
                        &mut part.potential,
                        Some(&mut part.gradient),
                    );
                    for (j, &i) in which.iter().enumerate() {
                        field.potential[i] += part.potential[j];
                        field.gradient[i] = part.gradient[j];
                    }
                }
            }
        }
        field
    }

    /// The chain's errors at degree p.
    pub fn errors(&self, p: usize) -> PairErrors {
        let distance = self.chain_field(p).distance(&self.exact);
        let own = self.exact.norms();
        PairErrors {
            near: [distance[0] / self.near[0], distance[1] / self.near[1]],
            kernel: [distance[0] / self.kernel[0], distance[1] / self.kernel[1]],
            own: [distance[0] / own[0], distance[1] / own[1]],
        }
    }
}

/// The child (0..8, bit d set for the upper half in coordinate d) of the box of `frame` that holds
/// `x`; a point on a midplane goes to the upper child.
fn child_of(frame: &Frame<f64>, x: &[f64; 3]) -> usize {
    (0..3)
        .map(|d| usize::from(x[d] >= frame.centre[d]) << d)
        .sum()
}

/// The frame of child `c` of the box of `frame`.
fn child_frame(frame: &Frame<f64>, c: usize) -> Frame<f64> {
    let h = frame.radius / 2.0;
    Frame::new(
        std::array::from_fn(|d| frame.centre[d] + if c >> d & 1 == 1 { h } else { -h }),
        h,
    )
}

/// The pairs of a chain at κ a: every offset of [`offsets`], placement and draw.
pub fn pairs(kappa_a: f64, chain: Chain) -> Vec<Pair> {
    let mut out = Vec::new();
    for offset in offsets() {
        for placement in Placement::ALL {
            for draw in 0..DRAWS as u64 {
                out.push(Pair::new(kappa_a, chain, offset, placement, draw));
            }
        }
    }
    out
}

/// The largest errors over `pairs` at degree p.
pub fn worst(pairs: &[Pair], p: usize) -> PairErrors {
    pairs
        .iter()
        .map(|pair| pair.errors(p))
        .fold(PairErrors::default(), PairErrors::max)
}

/// The curves of a chain's errors over degrees from 1 in the three scales, [near, kernel, own],
/// until the near errors meet `goal` at three degrees in a row or the degree passes `max_degree`.
pub fn curves(pairs: &[Pair], goal: f64, max_degree: usize) -> [Curve; 3] {
    let mut out = [Curve::new(1), Curve::new(1), Curve::new(1)];
    while !out[0].reached(goal) && out[0].next_degree() <= max_degree {
        let e = worst(pairs, out[0].next_degree());
        for (curve, errors) in out.iter_mut().zip([e.near, e.kernel, e.own]) {
            curve.push(errors);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 16 classes: 7³ − 3³ = 316 offsets in all, each class's orbit counted.
    #[test]
    fn the_offsets_are_the_v_classes() {
        let classes = offsets();
        assert_eq!(classes.len(), 16);
        let mut all = 0;
        for o in -3i32..=3 {
            for p in -3i32..=3 {
                for q in -3i32..=3 {
                    if o.abs().max(p.abs()).max(q.abs()) < 2 {
                        continue;
                    }
                    let mut key = [o.abs(), p.abs(), q.abs()];
                    key.sort_unstable_by(|a, b| b.cmp(a));
                    assert!(classes.contains(&key), "{key:?}");
                    all += 1;
                }
            }
        }
        assert_eq!(all, 316);
    }

    /// Every chain at a high degree is the direct sum, in the near scale, at κ a = 0.1, 3, 16: within
    /// 10⁻¹² at p = 40 at (3, 0, 0) and (3, 3, 3), and within 10⁻¹⁰ at p = 50 at the nearest offset
    /// (2, 0, 0), whose corners converge slowest (about a decade per seven degrees;
    /// 1.1–2.8·10⁻¹¹ on the M6).
    #[test]
    fn the_chains_converge_to_the_direct_sum() {
        for chain in [Chain::C1, Chain::C2] {
            for kappa_a in [0.1, 3.0, 16.0] {
                for (offset, p, bound) in [
                    ([3, 0, 0], 40, 1e-12),
                    ([3, 3, 3], 40, 1e-12),
                    ([2, 0, 0], 50, 1e-10),
                ] {
                    let pair = Pair::new(kappa_a, chain, offset, Placement::Corners, 0);
                    let e = pair.errors(p);
                    assert!(
                        e.near[0] < bound && e.near[1] < bound,
                        "{chain:?} at κ a = {kappa_a}, {offset:?}, p = {p}: {e:?}"
                    );
                }
            }
        }
    }

    /// The errors fall with the degree (by orders of magnitude from p = 4 to 16).
    #[test]
    fn the_errors_fall_with_the_degree() {
        let pair = Pair::new(2.0, Chain::C1, [2, 1, 0], Placement::Uniform, 1);
        let (low, high) = (pair.errors(4), pair.errors(16));
        assert!(high.near[0] < 1e-3 * low.near[0], "{low:?} {high:?}");
        assert!(high.near[1] < 1e-3 * low.near[1], "{low:?} {high:?}");
    }

    /// The scales by hand. The kernel scale: two charges ±1 and four targets give 2 √2 e^{−κ}, and
    /// the gradient's (κ + 1) times it. The near scale: one charge at the source box's centre and
    /// one target at the target box's centre (2, 0, 0), moved to (1, 0, 0): e^{−κ} and (κ + 1)
    /// e^{−κ}; a pair's are its own charges' and targets'.
    #[test]
    fn the_scales_by_hand() {
        let kappa = 3.0;
        let [phi, grad] = kernel_scale(kappa, &[1.0, -1.0], 4);
        let expected = 2.0 * 2f64.sqrt() * (-kappa).exp();
        assert!((phi - expected).abs() < 1e-15 * expected);
        assert!((grad - (kappa + 1.0) * expected).abs() < 1e-15 * expected);
        let [phi, grad] = direct(kappa, &[[0.0; 3]], &[1.0], &[[1.0, 0.0, 0.0]]).norms();
        assert!((phi - (-kappa).exp()).abs() < 1e-15);
        assert!((grad - (kappa + 1.0) * (-kappa).exp()).abs() < 1e-15);
        let pair = Pair::new(
            kappa * circumradius(),
            Chain::C1,
            [2, 0, 0],
            Placement::Uniform,
            0,
        );
        let moved: Vec<[f64; 3]> = pair
            .targets
            .iter()
            .map(|x| [x[0] - 1.0, x[1], x[2]])
            .collect();
        assert_eq!(
            pair.near,
            direct(pair.kappa, &pair.sources, &pair.charges, &moved).norms()
        );
        assert_eq!(
            pair.kernel,
            kernel_scale(pair.kappa, &pair.charges, pair.targets.len())
        );
    }

    /// The near scale lies above the pair's own field (the target box is farther), so the near
    /// errors are below the own errors, and the more so as κ grows.
    #[test]
    fn the_near_errors_lie_below_the_own() {
        for kappa_a in [0.5, 8.0] {
            let pair = Pair::new(kappa_a, Chain::C1, [3, 2, 1], Placement::Uniform, 0);
            let e = pair.errors(6);
            assert!(e.near[0] < e.own[0] && e.near[1] < e.own[1], "{e:?}");
        }
        let ratio = |kappa_a: f64| {
            let e = Pair::new(kappa_a, Chain::C1, [3, 2, 1], Placement::Uniform, 0).errors(6);
            e.own[0] / e.near[0]
        };
        assert!(ratio(8.0) > 100.0 * ratio(0.5));
    }
}
