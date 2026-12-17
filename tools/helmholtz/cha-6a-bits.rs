//! tools/helmholtz/cha-6a-bits.rs: Helmholtz CHA.6a's A/B of Laplace's plane-wave M2L, `main` against
//! the branch (docs/helmholtz/tasks/CHA.6a.md, "Tests that prove it"). Copy it into
//! `tetraleaf-validate/examples/` of both checkouts (uncommitted there), then in each:
//!
//!     cargo run --release -p tetraleaf-validate --example cha-6a-bits -- <out-dir>
//!
//! and compare the two out-dirs with `cmp` file by file (`tools/helmholtz/cha-6a-bits.sh`, which also
//! runs it on 2 ranks under `mpirun`). For f32 and f64, p = 6 and 8, the cube and the sphere's
//! surface (2·10⁴ points in all, rank r passing every point i with i mod P = r), one charge vector
//! and three (`evaluate_many`), the strategy `PlaneWave` with gradients, every split (auto,
//! parents, children) at 1 and 4 threads: writes each rank's φ and ∇φ of one evaluation,
//! little-endian, to `<out-dir>/<precision>-p<p>-<dist>-m<vectors>-n<P>r<rank>-<split>-t<threads>.bin`.
//! The splits and thread counts must give the same bytes on each side too (the crate's
//! guarantee); this compares across the two sides. On several ranks the level windows start
//! mid-parent. A correctness run only: no time is read. On macOS set `HWLOC_COMPONENTS=-darwin`.

use std::io::Write;

use mpi::Threading;
use mpi::traits::Communicator;
use tetraleaf_exec::fmm::FmmBuilder;
use tetraleaf_exec::operator::PlaneWaveSplit;
use tetraleaf_exec::tables::M2lStrategy;

const N: usize = 20_000;

/// A xorshift generator of uniform values in [0, 1).
fn xorshift(mut state: u64) -> impl FnMut() -> f64 {
    move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// The points of `dist` ("cube": uniform in the unit cube; "sphere": on the sphere of radius
/// 1/2 about the cube's centre).
fn points(dist: &str) -> Vec<[f64; 3]> {
    let mut uniform = xorshift(0x2545_f491_4f6c_dd1d);
    (0..N)
        .map(|_| {
            let p = [uniform(), uniform(), uniform()];
            if dist == "cube" {
                return p;
            }
            let d = p.map(|x| 2.0 * x - 1.0);
            let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-12);
            d.map(|x| 0.5 + 0.5 * x / r)
        })
        .collect()
}

macro_rules! run {
    ($t:ty, $name:expr, $world:expr, $out:expr) => {{
        let (rank, size) = ($world.rank() as usize, $world.size() as usize);
        let mine = |i: &usize| i % size == rank;
        let charges: Vec<Vec<$t>> = (0..3u64)
            .map(|k| {
                let mut uniform = xorshift(0x9e37_79b9_7f4a_7c15 ^ k);
                (0..N)
                    .map(|_| (uniform() - 0.5) as $t)
                    .enumerate()
                    .filter(|(i, _)| mine(i))
                    .map(|(_, q)| q)
                    .collect()
            })
            .collect();
        for p in [6, 8] {
            for (dist, m) in [("cube", 1), ("sphere", 1), ("cube", 3)] {
                let points: Vec<[f64; 3]> = points(dist)
                    .into_iter()
                    .enumerate()
                    .filter(|(i, _)| mine(i))
                    .map(|(_, x)| x)
                    .collect();
                for (split, setting) in [
                    ("auto", PlaneWaveSplit::Auto),
                    ("parents", PlaneWaveSplit::Parents),
                    ("children", PlaneWaveSplit::Children),
                ] {
                    for threads in [1, 4] {
                        let mut fmm = FmmBuilder::<$t>::new(p)
                            .strategy(M2lStrategy::PlaneWave)
                            .plane_wave_split(setting)
                            .gradients(true)
                            .vectors(m)
                            .threads(threads)
                            .build(&points, &points, $world)
                            .expect("the FMM builds");
                        let (potential, gradient) = if m == 1 {
                            let output = fmm.evaluate(&charges[0]).expect("the FMM evaluates");
                            (output.potential, output.gradient.expect("gradients"))
                        } else {
                            let vectors: Vec<&[$t]> = charges.iter().map(Vec::as_slice).collect();
                            let output = fmm.evaluate_many(&vectors).expect("the FMM evaluates");
                            (output.potential, output.gradient.expect("gradients"))
                        };
                        let mut bytes = Vec::new();
                        for x in &potential {
                            bytes.extend_from_slice(&x.to_le_bytes());
                        }
                        for g in &gradient {
                            for x in g {
                                bytes.extend_from_slice(&x.to_le_bytes());
                            }
                        }
                        let file = format!(
                            "{}/{}-p{p}-{dist}-m{m}-n{size}r{rank}-{split}-t{threads}.bin",
                            $out, $name
                        );
                        std::fs::File::create(&file)
                            .and_then(|mut f| f.write_all(&bytes))
                            .expect("the output is written");
                        println!(
                            "{file}: strategy {:?}, {} levels, {} bytes",
                            fmm.strategy(),
                            fmm.nlevels(),
                            bytes.len()
                        );
                    }
                }
            }
        }
    }};
}

fn main() {
    let out = std::env::args().nth(1).expect("usage: cha-6a-bits <out-dir>");
    std::fs::create_dir_all(&out).expect("the out-dir");
    let (universe, _) =
        mpi::initialize_with_threading(Threading::Funneled).expect("MPI initialises once");
    let world = universe.world();
    run!(f32, "f32", &world, out);
    run!(f64, "f64", &world, out);
}
