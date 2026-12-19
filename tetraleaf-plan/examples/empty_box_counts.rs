//! Count the empty boxes of Laplace's trees and the list entries the empty-box rule leaves
//! out (Helmholtz CH4.0g; docs/helmholtz/tasks/group-g.md). Counts only, no timing; one rank.
//!
//! For each distribution, N points are the sources and the targets (as in `tetraleaf-bench`), in
//! a cubic domain about them; the octree is the one Laplace's `FmmBuilder` builds (finest keys,
//! `with_max_fine_keys(leaf size)`, the deepest level, the ghost-children layer), and the plan is
//! built twice on one `BoxIndex::of_octree`: without a rule (`Plan::new`'s plan, Laplace's) and
//! with `PlanRules::empty_boxes` from the points per leaf. Per level it prints the boxes and
//! leaves, those whose subtree holds no point, and the V, W, X and M2M entries of both plans
//! (the rule leaves out entries only); the last row of each table sums the levels, and a check
//! line holds the sums to the plan's own `EmptyBoxes` counts.
//!
//! The distributions are those of `tetraleaf_validate::fmm_accuracy::Distribution` (the cube
//! [−1, 1]³, the unit sphere's surface, a Plummer sphere of scale 0.1 truncated at 10 scale
//! radii, five Gaussian clusters of width 0.02), copied here because this crate does not depend
//! on tetraleaf-validate. Leaf sizes: Laplace's host default is 64 points per leaf for p < 12
//! and 128 from p = 12 (`tetraleaf_exec::fmm::default_max_points_per_leaf`).
//!
//! ```text
//! cargo run --release -p tetraleaf-plan --example empty_box_counts -- [N, 1000000] [leaf sizes, 64,128]
//! ```

use std::collections::HashSet;

use rlst::SliceArray;
use tetraleaf_octree::{
    MortonKey, Octree, constants::DEEPEST_LEVEL, geometry::PhysicalBox, morton,
    octree::OctreeOptions, points_to_morton,
};
use tetraleaf_plan::{
    index::BoxIndex,
    near::LeafCounts,
    plan::{Plan, PlanRules},
};
use tetraleaf_test_support::{
    SplitMix64,
    points::{cube, in_unit_ball, plummer},
};

/// The five cluster centres of `fmm_accuracy` (`CLUSTER_CENTRES`).
const CLUSTER_CENTRES: [[f64; 3]; 5] = [
    [-0.5, -0.5, -0.5],
    [0.5, -0.4, 0.3],
    [-0.3, 0.6, 0.2],
    [0.4, 0.5, -0.6],
    [0.6, -0.3, 0.45],
];

/// A standard normal value (Box–Muller, as `tetraleaf_validate::points`).
fn normal(rng: &mut SplitMix64) -> f64 {
    let radius = (-2.0 * (1.0 - rng.uniform()).ln()).sqrt();
    radius * (2.0 * std::f64::consts::PI * rng.uniform()).cos()
}

/// The `n` points of a distribution, seeded as `fmm_accuracy` seeds none in particular.
fn points(distribution: &str, n: usize) -> Vec<[f64; 3]> {
    let mut rng = SplitMix64::new(0x4e0e);
    match distribution {
        "cube" => cube(&mut rng, n, [0.0; 3], 1.0),
        "sphere" => (0..n)
            .map(|_| {
                let v = in_unit_ball(&mut rng, 1e-3);
                let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                v.map(|c| c / norm)
            })
            .collect(),
        "plummer" => plummer(&mut rng, n, [0.0; 3], 0.1),
        "clusters" => {
            let k = CLUSTER_CENTRES.len();
            let mut out = Vec::with_capacity(n);
            for (j, c) in CLUSTER_CENTRES.iter().enumerate() {
                let count = n / k + usize::from(j < n % k);
                out.extend((0..count).map(|_| {
                    let z = loop {
                        let z: [f64; 3] = std::array::from_fn(|_| normal(&mut rng));
                        if z.iter().map(|x| x * x).sum::<f64>() <= 16.0 {
                            break z;
                        }
                    };
                    std::array::from_fn(|i| c[i] + 0.02 * z[i])
                }));
            }
            out
        }
        other => panic!("unknown distribution {other}"),
    }
}

/// A cubic box about the points, padded by a millionth of its width on every side.
fn domain(points: &[[f64; 3]]) -> PhysicalBox {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for x in points {
        for k in 0..3 {
            lo[k] = lo[k].min(x[k]);
            hi[k] = hi[k].max(x[k]);
        }
    }
    let width = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max) * (1.0 + 2e-6);
    let centre: [f64; 3] = std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]));
    PhysicalBox::new([
        centre[0] - 0.5 * width,
        centre[1] - 0.5 * width,
        centre[2] - 0.5 * width,
        centre[0] + 0.5 * width,
        centre[1] + 0.5 * width,
        centre[2] + 0.5 * width,
    ])
}

/// The entries of a plan per level: V, W, X, M2M (local and global).
fn entries(plan: &Plan, level: usize) -> [usize; 4] {
    let lists = plan.level(level);
    [
        lists.v().len(),
        lists.w().len(),
        lists.x().len(),
        lists.m2m_local().len() + lists.m2m_global().len(),
    ]
}

fn run<C: mpi::traits::CommunicatorCollectives>(
    distribution: &str,
    n: usize,
    leaf: usize,
    comm: &C,
) {
    let points = points(distribution, n);
    let domain = domain(&points);
    let flat: Vec<f64> = points.iter().flatten().copied().collect();
    let array = SliceArray::from_shape(&flat, [3, n]);
    let keys = points_to_morton(&array, DEEPEST_LEVEL as usize, &domain);
    let options = OctreeOptions::new()
        .with_max_fine_keys(leaf)
        .with_ghost_children(true);
    let octree = Octree::new(&keys, options, comm);
    let index = BoxIndex::of_octree(&octree).expect("the index of the octree");

    // The points per local leaf, in the index's leaf order: each key's leaf by the sorted
    // leaves (the leaves are complete and linear).
    let leaves = index.leaves();
    let nlocal = leaves.nlocal();
    let local: Vec<MortonKey> = leaves.keys()[..nlocal].to_vec();
    let mut order: Vec<usize> = (0..nlocal).collect();
    order.sort_by_key(|&j| local[j]);
    let sorted: Vec<MortonKey> = order.iter().map(|&j| local[j]).collect();
    let mut counts = vec![0usize; nlocal];
    for &key in &keys {
        let at = sorted.partition_point(|&leaf| leaf <= key) - 1;
        debug_assert!(sorted[at] == key || morton::is_ancestor(sorted[at], key));
        counts[order[at]] += 1;
    }
    // Every box with a point in its subtree.
    let mut occupied = HashSet::new();
    for (j, &count) in counts.iter().enumerate() {
        if count > 0 {
            let mut key = local[j];
            while occupied.insert(key) {
                match morton::parent(key) {
                    Some(parent) => key = parent,
                    None => break,
                }
            }
        }
    }

    let leaf_counts = LeafCounts::exchange_with_boxes(&octree, &index, &counts, &counts)
        .expect("the counts exchange");
    let off = Plan::with_rules_on(&octree, index.clone(), &PlanRules::default())
        .expect("the plan without the rule");
    let on = Plan::with_rules_on(
        &octree,
        index.clone(),
        &PlanRules {
            empty_boxes: Some(&leaf_counts),
            ..PlanRules::default()
        },
    )
    .expect("the plan with the rule");

    println!("\n### {distribution}, N = {n}, leaf size {leaf}\n");
    println!(
        "| level | boxes | empty boxes | leaves | empty leaves | V | V left out | W | W left out | X | X left out | M2M | M2M left out |"
    );
    println!(
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
    );
    let mut total = [0usize; 12];
    for level in 0..index.nlevels() {
        let keys = index.keys(level);
        let kinds = index.kinds(level);
        let held: Vec<MortonKey> = keys
            .iter()
            .zip(kinds)
            .filter(|(_, kind)| !kind.is_ghost())
            .map(|(&key, _)| key)
            .collect();
        let boxes = held.len();
        let empty = held.iter().filter(|key| !occupied.contains(*key)).count();
        let level_leaves: Vec<usize> = (0..nlocal).filter(|&j| leaves.level(j) == level).collect();
        let empty_leaves = level_leaves.iter().filter(|&&j| counts[j] == 0).count();
        let [v0, w0, x0, m0] = entries(&off, level);
        let [v1, w1, x1, m1] = entries(&on, level);
        let row = [
            boxes,
            empty,
            level_leaves.len(),
            empty_leaves,
            v0,
            v0 - v1,
            w0,
            w0 - w1,
            x0,
            x0 - x1,
            m0,
            m0 - m1,
        ];
        for (t, r) in total.iter_mut().zip(row) {
            *t += r;
        }
        println!("| {level} | {} |", row.map(|r| r.to_string()).join(" | "));
    }
    println!("| all | {} |", total.map(|r| r.to_string()).join(" | "));
    let pct = |a: usize, b: usize| 100.0 * a as f64 / (b.max(1)) as f64;
    println!(
        "\nsummary: {distribution} N={n} leaf={leaf} empty boxes {:.1} %, empty leaves {:.1} %, V left out {:.1} %, W {:.1} %, X {:.1} %, M2M {:.1} %",
        pct(total[1], total[0]),
        pct(total[3], total[2]),
        pct(total[5], total[4]),
        pct(total[7], total[6]),
        pct(total[9], total[8]),
        pct(total[11], total[10]),
    );
    let e = on.empty_boxes();
    let check = e.v_without_targets + e.v_without_sources == total[5]
        && e.w_without_targets + e.w_without_sources == total[7]
        && e.x_without_targets == total[9]
        && e.m2m_without_sources == total[11];
    println!(
        "check: the plan's EmptyBoxes {e:?} against the sums: {}",
        if check { "equal" } else { "DIFFER" }
    );
}

pub fn main() {
    let universe = mpi::initialize().expect("MPI is initialised once");
    let comm = mpi::topology::SimpleCommunicator::self_comm();
    let _world = universe.world();
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).map_or(1_000_000, |a| a.parse().expect("N"));
    let leaves: Vec<usize> = args.get(2).map_or(vec![64, 128], |a| {
        a.split(',')
            .map(|s| s.parse().expect("a leaf size"))
            .collect()
    });
    for distribution in ["cube", "sphere", "plummer", "clusters"] {
        for &leaf in &leaves {
            run(distribution, n, leaf, &comm);
        }
    }
}
