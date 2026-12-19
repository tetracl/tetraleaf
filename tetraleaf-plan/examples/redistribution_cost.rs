//! Measure the time and traffic of `Redistribution::new` and the time of each part of its
//! `forward` and `backward`, on any number of ranks (Helmholtz CHA.22, CHA.22a).
//!
//! N points uniform in the unit cube (point i from a hash of i, so that every rank can
//! generate its own share), held all on rank 0, by a seeded random share, or by the ranks
//! that own their leaves (the octree of the share's). The octree is built from the share
//! with leaves of at most 64 distinct keys, as `Fmm` does. Reports per input the items that
//! change rank, the bytes `new` sends (key and position) and its median time; then for
//! `forward` with `W` (default 1, the charges) and `backward` with `O` (default 4, the
//! potential and gradient) `f64` per item, on each path (`full`: every part on every rank,
//! as before CHA.22, the reorders in place by cycles; `short`: the library's, the gathers of
//! CHA.22a where items move), the median over the repeats of the slowest
//! rank's time of each part (copy, pack, exchange, unpack; `RedistributionTimes`) and of
//! the whole call, the two paths alternated, and whether their outputs are equal bit for
//! bit. Nothing is asserted. Run in release mode, under an external timeout, for example:
//! `cargo build --release -p tetraleaf-plan --example redistribution_cost` and then
//! `timeout 600 mpirun -n 4 target/release/examples/redistribution_cost 1000000 5`
//! (on macOS with the loopback flags of the root `CLAUDE.md`).

use std::time::{Duration, Instant};

use mpi::{collective::SystemOperation, traits::*};
use rlst::rlst_dynamic_array;
use tetraleaf_octree::{
    Octree, OctreeOptions, PhysicalBox, constants::DEEPEST_LEVEL, points_to_morton,
};
use tetraleaf_plan::{
    plan::Plan,
    redistribute::{Redistribution, RedistributionTimes},
};

/// Point i of the cube: three coordinates from a hash of i, in (0, 1).
fn point(i: usize) -> [f64; 3] {
    let mut state = (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ 0x2545_f491_4f6c_dd1d;
    [0, 1, 2].map(|_| {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        ((z >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    })
}

/// The rank of point i in the seeded share.
fn share_rank(i: usize, nranks: usize) -> usize {
    ((i as u64 ^ 0x5bd1_e995).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32) as usize % nranks
}

fn keys(points: &[[f64; 3]]) -> Vec<u64> {
    let mut array = rlst_dynamic_array!(f64, [3, points.len()]);
    for (j, point) in points.iter().enumerate() {
        for i in 0..3 {
            array[[i, j]] = point[i];
        }
    }
    points_to_morton(
        &array,
        DEEPEST_LEVEL as usize,
        &PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
    )
}

/// The median over `repeats` runs of `f` of the slowest rank's time, in ms; every rank
/// starts each run together.
fn timed<C: CommunicatorCollectives, T>(comm: &C, repeats: usize, mut f: impl FnMut() -> T) -> f64 {
    let mut times: Vec<f64> = (0..repeats)
        .map(|_| {
            comm.barrier();
            let start = Instant::now();
            let result = f();
            let local = start.elapsed().as_secs_f64() * 1e3;
            drop(result);
            let mut slowest = 0.0;
            comm.all_reduce_into(&local, &mut slowest, SystemOperation::max());
            slowest
        })
        .collect();
    times.sort_by(f64::total_cmp);
    times[times.len() / 2]
}

/// The parts of one timed call and its wall time, in ms, the slowest rank's of each.
fn slowest<C: CommunicatorCollectives>(
    comm: &C,
    times: RedistributionTimes,
    wall: Duration,
) -> [f64; 5] {
    let ms = |d: Duration| d.as_secs_f64() * 1e3;
    let local = [
        ms(times.copy),
        ms(times.pack),
        ms(times.exchange),
        ms(times.unpack),
        ms(wall),
    ];
    let mut all = [0.0; 5];
    comm.all_reduce_into(&local[..], &mut all[..], SystemOperation::max());
    all
}

/// The median of each column.
fn medians(rows: &mut [[f64; 5]]) -> [f64; 5] {
    std::array::from_fn(|c| {
        let mut column: Vec<f64> = rows.iter().map(|row| row[c]).collect();
        column.sort_by(f64::total_cmp);
        column[column.len() / 2]
    })
}

/// Whether `a` and `b` are equal bit for bit on every rank.
fn equal_everywhere<C: CommunicatorCollectives>(comm: &C, a: &[f64], b: &[f64]) -> bool {
    let local = a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits());
    let mut all = false;
    comm.all_reduce_into(&local, &mut all, SystemOperation::logical_and());
    all
}

fn main() {
    let universe = mpi::initialize().expect("MPI is initialised once");
    let comm = universe.world();
    let rank = comm.rank() as usize;
    let nranks = comm.size() as usize;
    let mut args = std::env::args().skip(1);
    let n: usize = args.next().map_or(1_000_000, |a| a.parse().expect("N"));
    let repeats: usize = args.next().map_or(5, |a| a.parse().expect("repeats"));
    let read = |name: &str, default: usize| {
        std::env::var(name).map_or(default, |v| v.parse().expect("a count"))
    };
    let (w, o) = (read("W", 1), read("O", 4));

    if rank == 0 {
        println!(
            "redistribution cost: cube, N = {n}, {nranks} ranks, median of {repeats}, forward {w} f64 per item, backward {o}"
        );
        println!(
            "| input | moved items | moved per rank (max) | local ranks | new: MB sent | new (ms) |"
        );
        println!("| --- | ---: | ---: | ---: | ---: | ---: |");
    }
    let share: Vec<usize> = (0..n).filter(|&i| share_rank(i, nranks) == rank).collect();
    let share_keys = keys(&share.iter().map(|&i| point(i)).collect::<Vec<_>>());
    let options = OctreeOptions::new()
        .with_max_fine_keys(64)
        .with_ghost_children(true);
    let octree = Octree::new(&share_keys, options, &comm);
    let plan = Plan::new(&octree).expect("a plan of the octree");
    let mut parts = Vec::new();
    for label in ["all on rank 0", "random share", "owners"] {
        let held: Vec<usize> = match label {
            "all on rank 0" => (0..n).filter(|_| rank == 0).collect(),
            "random share" => share.clone(),
            _ => {
                // Every rank keys every point and keeps those whose leaves it owns.
                let all = keys(&(0..n).map(point).collect::<Vec<_>>());
                (0..n)
                    .filter(|&i| octree.owner_rank(all[i]) == Ok(rank))
                    .collect()
            }
        };
        let keys = keys(&held.iter().map(|&i| point(i)).collect::<Vec<_>>());

        let new_ms = timed(&comm, repeats, || {
            Redistribution::new(&octree, &plan, &keys).expect("valid keys")
        });
        let short = Redistribution::new(&octree, &plan, &keys).expect("valid keys");
        let full = Redistribution::new(&octree, &plan, &keys)
            .expect("valid keys")
            .with_full_paths();

        // Items that change rank: received from another rank.
        let moved = short
            .origins()
            .iter()
            .filter(|&&(origin, _)| origin as usize != rank)
            .count();
        let mut total = 0usize;
        let mut most = 0usize;
        let mut local = 0usize;
        comm.all_reduce_into(&moved, &mut total, SystemOperation::sum());
        comm.all_reduce_into(&moved, &mut most, SystemOperation::max());
        comm.all_reduce_into(
            &usize::from(short.stays_local()),
            &mut local,
            SystemOperation::sum(),
        );
        if rank == 0 {
            println!(
                "| {label} | {total} | {most} | {local} | {:.1} | {new_ms:.1} |",
                (total * 12) as f64 / 1e6
            );
        }

        let charges: Vec<f64> = (0..keys.len() * w).map(|i| i as f64 + 0.5).collect();
        let results: Vec<f64> = (0..short.nreceived() * o).map(|i| i as f64 - 0.5).collect();
        let mut received = [
            vec![0.0; short.nreceived() * w],
            vec![0.0; short.nreceived() * w],
        ];
        let mut returned = [vec![0.0; keys.len() * o], vec![0.0; keys.len() * o]];
        let mut rows = [[Vec::new(), Vec::new()], [Vec::new(), Vec::new()]];
        for _ in 0..repeats {
            for (p, redistribution) in [&full, &short].into_iter().enumerate() {
                comm.barrier();
                let start = Instant::now();
                let times = redistribution.forward_into_timed(&charges, w, &mut received[p]);
                rows[p][0].push(slowest(&comm, times, start.elapsed()));
                comm.barrier();
                let start = Instant::now();
                let times = redistribution.backward_into_timed(&results, o, &mut returned[p]);
                rows[p][1].push(slowest(&comm, times, start.elapsed()));
            }
        }
        let equal = [
            equal_everywhere(&comm, &received[0], &received[1]),
            equal_everywhere(&comm, &returned[0], &returned[1]),
        ];
        for (call, name) in ["forward", "backward"].into_iter().enumerate() {
            for (p, path) in ["full", "short"].into_iter().enumerate() {
                let m = medians(&mut rows[p][call]);
                parts.push(format!(
                    "| {label} | {name} | {path} | {:.2} | {:.2} | {:.2} | {:.2} | {:.2} | {} |",
                    m[0],
                    m[1],
                    m[2],
                    m[3],
                    m[4],
                    if equal[call] { "yes" } else { "**no**" }
                ));
            }
        }
    }
    if rank == 0 {
        println!();
        println!(
            "| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |"
        );
        println!("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |");
        for line in &parts {
            println!("{line}");
        }
    }
}
