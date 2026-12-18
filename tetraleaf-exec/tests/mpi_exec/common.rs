//! The helpers every scenario family shares: the table cache and thread counts, the seeded
//! generator, points and charges, the octree, sharing and gathering over the ranks, the differences
//! and error measures, bit patterns, and the name of the running scenario.

use super::*;

/// The table cache of `evaluate_threaded`, in the scratch directory Cargo provides for
/// integration tests.
pub const TABLE_CACHE: &str = concat!(env!("CARGO_TARGET_TMPDIR"), "/mpi_exec_tables");

/// The thread counts every `Fmm` scenario is repeated at, besides one thread.
pub const THREADS: [usize; 3] = [2, 4, 8];

/// The thread count of `THREADS` whose repeat runs with `KindTiming::Synchronous`
/// (Phase 4S T5).
pub const KIND_THREADS: usize = 4;

pub use crate::ranks_common::{share, union, union_points};
pub use tetraleaf_test_support::SplitMix64;

/// The draws beyond the shared generator's (Helmholtz CHA.4: its `range` is this file's copy's,
/// bit for bit).
pub trait Draws {
    /// A standard normal number: Box–Muller, the cosine branch.
    fn normal(&mut self) -> f64;
    /// A direction uniform on the unit sphere, by rejection in the unit ball.
    fn direction(&mut self) -> [f64; 3];
}

impl Draws for SplitMix64 {
    fn normal(&mut self) -> f64 {
        let radius = (-2.0 * (1.0 - self.range(0.0, 1.0)).ln()).sqrt();
        radius * (2.0 * std::f64::consts::PI * self.range(0.0, 1.0)).cos()
    }

    fn direction(&mut self) -> [f64; 3] {
        loop {
            let v: [f64; 3] = core::array::from_fn(|_| self.range(-1.0, 1.0));
            let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if (1e-3..=1.0).contains(&norm) {
                return v.map(|vk| vk / norm);
            }
        }
    }
}

/// The octree of this rank's share of `points` (every `size`-th point from `rank`), with
/// the ghost-children layer that `Plan::new` requires.
pub fn octree<'c>(
    points: &[[f64; 3]],
    domain: &Domain,
    max_level: usize,
    capacity: usize,
    comm: &'c SimpleCommunicator,
) -> Octree<'c, SimpleCommunicator> {
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    let fine_keys: Vec<MortonKey> = points
        .iter()
        .skip(rank)
        .step_by(size)
        .map(|&x| morton::from_physical_point(x, &domain.physical_box(), DEEPEST_LEVEL as usize))
        .collect();
    let options = OctreeOptions::new()
        .with_max_level(max_level)
        .with_max_fine_keys(capacity)
        .with_ghost_children(true);
    Octree::new(&fine_keys, options, comm)
}

/// `n` points uniform in the unit cube [0, 1)³.
pub fn unit_cube_points(rng: &mut SplitMix64, n: usize) -> Vec<[f64; 3]> {
    (0..n)
        .map(|_| core::array::from_fn(|_| rng.range(0.0, 1.0)))
        .collect()
}

/// `n` charges uniform in [−1, 1).
pub fn random_charges(rng: &mut SplitMix64, n: usize) -> Vec<f64> {
    (0..n).map(|_| rng.range(-1.0, 1.0)).collect()
}

/// The FMM; panics on an error. On several ranks every scenario runs distributed: the FMM
/// moves the points to the ranks that own their leaves (Phase 5 T6). An `Option`, so that
/// a scenario could still stop where a rank count cannot run it.
pub fn built<'o, T: Stored + SimdScalar + Equivalence + Default>(
    result: Result<Fmm<'o, T>, FmmError>,
    comm: &SimpleCommunicator,
) -> Option<Fmm<'o, T>> {
    match result {
        Ok(fmm) => Some(fmm),
        Err(error) => panic!("rank {}: the FMM does not build: {error}", comm.rank()),
    }
}

/// The relative L2 difference ‖a − b‖₂ / ‖b‖₂ over this rank's values only.
pub fn local_difference<T: RealScalar>(a: &[T], b: &[T]) -> f64 {
    let mut sums = [0.0f64; 2];
    for (&x, &y) in a.iter().zip(b) {
        let (x, y) = (RealScalar::to_f64(x), RealScalar::to_f64(y));
        sums[0] += (x - y).powi(2);
        sums[1] += y * y;
    }
    (sums[0] / sums[1].max(f64::MIN_POSITIVE)).sqrt()
}

/// The scenario running, for [`check_shadow_once`].
pub static SCENARIO: std::sync::Mutex<&str> = std::sync::Mutex::new("");

/// The relative L2 difference ‖a − b‖₂ / ‖b‖₂ over the values of all ranks, or ‖a‖₂
/// if b is zero on every rank (a scenario without targets).
pub fn difference<T: RealScalar>(a: &[T], b: &[T], comm: &SimpleCommunicator) -> f64 {
    assert_eq!(a.len(), b.len());
    let mut sums = [0.0f64; 2];
    for (&x, &y) in a.iter().zip(b) {
        let (x, y) = (RealScalar::to_f64(x), RealScalar::to_f64(y));
        sums[0] += (x - y).powi(2);
        sums[1] += y * y;
    }
    let mut total = [0.0f64; 2];
    comm.all_reduce_into(&sums[..], &mut total[..], SystemOperation::sum());
    if total[1] > 0.0 {
        (total[0] / total[1]).sqrt()
    } else {
        total[0].sqrt()
    }
}

/// The exact potential (and gradient) of `charges` at `sources` at every target:
/// `direct_sum` divided by 4π.
pub fn exact(
    sources: &[[f64; 3]],
    charges: &[f64],
    targets: &[[f64; 3]],
) -> (Vec<f64>, Vec<[f64; 3]>) {
    let mut phi = vec![0.0; targets.len()];
    let mut grad = vec![[0.0; 3]; targets.len()];
    direct_sum(sources, charges, targets, &mut phi, Some(&mut grad));
    let scale = 4.0 * std::f64::consts::PI;
    (
        phi.iter().map(|v| v / scale).collect(),
        grad.iter().map(|g| g.map(|gk| gk / scale)).collect(),
    )
}

/// The relative L2 error ‖a − e‖₂ / ‖e‖₂ over the values of all ranks.
pub fn relative_l2<T: RealScalar>(approx: &[T], exact: &[f64], comm: &SimpleCommunicator) -> f64 {
    assert_eq!(approx.len(), exact.len());
    let mut sums = [0.0f64; 2];
    for (&a, &e) in approx.iter().zip(exact) {
        sums[0] += (RealScalar::to_f64(a) - e).powi(2);
        sums[1] += e * e;
    }
    let mut total = [0.0f64; 2];
    comm.all_reduce_into(&sums[..], &mut total[..], SystemOperation::sum());
    (total[0] / total[1]).sqrt()
}

/// The relative L2 error of 3-vectors over all ranks, with the Euclidean norm per
/// vector.
pub fn relative_l2_vectors<T: RealScalar>(
    approx: &[[T; 3]],
    exact: &[[f64; 3]],
    comm: &SimpleCommunicator,
) -> f64 {
    let approx: Vec<T> = approx.iter().flatten().copied().collect();
    let exact: Vec<f64> = exact.iter().flatten().copied().collect();
    relative_l2(&approx, &exact, comm)
}

/// The values as f64 bit patterns (the conversion to f64 is exact).
pub fn bits<T: RealScalar>(values: &[T]) -> Vec<u64> {
    values
        .iter()
        .map(|&v| RealScalar::to_f64(v).to_bits())
        .collect()
}

/// The near rule that gives another build the near pairs of `fmm`: its crossovers named,
/// or off (Phase 6 T11: with the rule on by default, each strategy's cost model gives its
/// own crossovers, so strategies compared at equal near pairs name these).
pub fn near_as<T, C>(fmm: &Fmm<'_, T, C>) -> NearRuleChoice
where
    T: Stored + SimdScalar + Equivalence + Default,
    C: mpi::traits::CommunicatorCollectives,
{
    match fmm.near_rule().crossovers {
        Some([w, x]) => NearRuleChoice::Crossovers { w, x },
        None => NearRuleChoice::Off,
    }
}

/// The output's values as bit patterns: potentials, then gradients.
pub fn output_bits<T: RealScalar>(output: &Output<T>) -> Vec<u64> {
    let mut values = bits(&output.potential);
    if let Some(gradient) = &output.gradient {
        values.extend(bits(gradient.as_flattened()));
    }
    values
}

/// The sum of `local` over all ranks.
pub fn global_sum(local: usize, comm: &SimpleCommunicator) -> usize {
    let mut total = 0usize;
    comm.all_reduce_into(&local, &mut total, SystemOperation::sum());
    total
}

/// `n` points of a Plummer sphere of scale `a` about `centre`, truncated at 10 a, by
/// inverse transform of the cumulative mass: the rule of
/// `tetraleaf_test_support::points::plummer`, kept here because its rejection tests the norm, not
/// its square, so that the two may part at the ball's edges.
pub fn plummer_points(rng: &mut SplitMix64, n: usize, centre: [f64; 3], a: f64) -> Vec<[f64; 3]> {
    let mass = 1000.0 / 101.0f64.powf(1.5);
    (0..n)
        .map(|_| {
            let u = mass * rng.range(0.0, 1.0);
            let r = if u > 0.0 {
                a / (u.powf(-2.0 / 3.0) - 1.0).sqrt()
            } else {
                0.0
            };
            let v = rng.direction();
            core::array::from_fn(|k| centre[k] + r * v[k])
        })
        .collect()
}
