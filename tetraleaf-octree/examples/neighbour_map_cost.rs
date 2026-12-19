//! Measure the octree's construction and its neighbour map on N points, on any number of ranks
//! (Helmholtz CHA.14; docs/helmholtz/tasks/group-g.md).
//!
//! Each rank draws N / P points (uniform in the unit cube, or a Plummer sphere truncated at ten
//! scale radii), seeded by its rank, and builds `Octree::new` on their finest keys with the
//! leaf size given, with the ghost-children layer as the FMMs build it. It reports the slowest
//! rank's time of `Octree::new` (which since CHA.14 does not build the map) and of the first
//! `Octree::neighbour_map` call (the map's build, which `Octree::new` included before), and the
//! map's heap bytes, counted from its entries and capacities (the slowest rank's and the sum
//! over the ranks), with the held keys for scale. Nothing is asserted; a timing tool, not
//! registered for `run-examples`. Run it in release:
//!
//! ```text
//! mpirun -n <P> target/release/examples/neighbour_map_cost <N> <cube|plummer> [leaf size, 64] [repeats, 3]
//! ```

use std::time::Instant;

use mpi::{
    collective::SystemOperation,
    traits::{Communicator, CommunicatorCollectives},
};
use rand::{RngExt, SeedableRng};
use rand_chacha::ChaCha8Rng;
use tetraleaf_octree::{
    MortonKey, Octree, constants::DEEPEST_LEVEL, morton, octree::OctreeOptions,
};

/// One point in [0, 1)³ of the distribution.
fn point(distribution: &str, rng: &mut ChaCha8Rng) -> [f64; 3] {
    match distribution {
        "cube" => [rng.random(), rng.random(), rng.random()],
        "plummer" => loop {
            // r = (u^(-2/3) - 1)^(-1/2), a uniform direction; truncated at r = 10.
            let u: f64 = rng.random_range(1e-12..1.0);
            let r = 1.0 / (u.powf(-2.0 / 3.0) - 1.0).sqrt();
            if r >= 10.0 {
                continue;
            }
            let z: f64 = rng.random_range(-1.0..1.0);
            let phi: f64 = rng.random_range(0.0..std::f64::consts::TAU);
            let s = (1.0 - z * z).sqrt();
            let x = [r * s * phi.cos(), r * s * phi.sin(), r * z];
            break x.map(|c| (c + 10.0) / 20.0);
        },
        other => panic!("unknown distribution {other}: cube or plummer"),
    }
}

/// The finest key of a point in [0, 1)³.
fn key(x: [f64; 3]) -> MortonKey {
    let n = (1usize << DEEPEST_LEVEL) as f64;
    let index = x.map(|c| ((c * n) as usize).min((1 << DEEPEST_LEVEL) - 1));
    morton::from_index_and_level(index, DEEPEST_LEVEL as usize)
}

/// The slowest rank's value and the sum over the ranks.
fn max_sum<C: CommunicatorCollectives>(value: f64, comm: &C) -> (f64, f64) {
    let (mut max, mut sum) = (0.0, 0.0);
    comm.all_reduce_into(&value, &mut max, SystemOperation::max());
    comm.all_reduce_into(&value, &mut sum, SystemOperation::sum());
    (max, sum)
}

pub fn main() {
    let universe = mpi::initialize().expect("MPI is initialised once");
    let comm = universe.world();
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        panic!("usage: neighbour_map_cost <N> <cube|plummer> [leaf size] [repeats]");
    }
    let n: usize = args[1].parse().expect("N is a number");
    let distribution = args[2].as_str();
    let leaf: usize = args.get(3).map_or(64, |a| a.parse().expect("a leaf size"));
    let repeats: usize = args
        .get(4)
        .map_or(3, |a| a.parse().expect("a repeat count"));

    let local = n / size + usize::from(rank < n % size);
    let mut rng = ChaCha8Rng::seed_from_u64(0xc4a14 + rank as u64);
    let keys: Vec<MortonKey> = (0..local)
        .map(|_| key(point(distribution, &mut rng)))
        .collect();
    let options = OctreeOptions::new()
        .with_max_fine_keys(leaf)
        .with_ghost_children(true);

    if rank == 0 {
        println!(
            "| N | distribution | ranks | leaf size | run | held keys (max) | map entries (max) | new (s) | map (s) | map / new | map MB (max) | map MB (sum) |"
        );
        println!(
            "| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
        );
    }
    for run in 0..repeats {
        comm.barrier();
        let start = Instant::now();
        let tree = Octree::new(&keys, options, &comm);
        let new_time = start.elapsed().as_secs_f64();
        comm.barrier();
        let start = Instant::now();
        let map = tree.neighbour_map();
        let map_time = start.elapsed().as_secs_f64();
        // The heap the map holds: the table's slots (key, vector header, one control byte
        // each) and every vector's buffer.
        let slot = size_of::<MortonKey>() + size_of::<Vec<MortonKey>>() + 1;
        let bytes = map.capacity() * slot
            + map
                .values()
                .map(|v| v.capacity() * size_of::<MortonKey>())
                .sum::<usize>();
        let (new_max, _) = max_sum(new_time, &comm);
        let (map_max, _) = max_sum(map_time, &comm);
        let (bytes_max, bytes_sum) = max_sum(bytes as f64, &comm);
        let (held_max, _) = max_sum(tree.all_keys().len() as f64, &comm);
        let (entries_max, _) = max_sum(map.len() as f64, &comm);
        if rank == 0 {
            println!(
                "| {n} | {distribution} | {size} | {leaf} | {run} | {held_max} | {entries_max} | {new_max:.3} | {map_max:.3} | {:.3} | {:.1} | {:.1} |",
                map_max / new_max,
                bytes_max / 1e6,
                bytes_sum / 1e6
            );
        }
    }
}
