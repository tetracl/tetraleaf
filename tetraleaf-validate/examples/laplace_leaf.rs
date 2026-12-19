//! Laplace's leaf kernels against the reference per point (Helmholtz CH4.9d;
//! docs/helmholtz/tasks/CH4.9d.md). Prints Markdown on stdout.
//!
//! `tetraleaf-exec` runs Laplace's P2M and L2P on `tetraleaf_simd::LeafKernel` (Helmholtz CH4.9c)
//! at the unit frame, a leaf's points as the lanes of vectors, and on
//! `tetraleaf_ref::leaf::{p2m_many, l2p_many}` for the reference P2P choice. For each degree of
//! `--ps` (default 3, 8, 12, 18), one leaf of `--points` uniform points in [−1, 1)³ (default 64)
//! and one vector, in f64 on one thread, this times per point:
//!
//! - **L2P φ** and **L2P φ, ∇φ**: `l2p_many` and `LeafKernel::l2p` without and with gradients, on
//!   one random local expansion. The kernel's potentials and gradients are checked bit for bit
//!   against the reference's before any timing (the column "bits": "equal", or the run stops).
//! - **P2M**: `p2m_many` and `LeafKernel::p2m` on random charges; the kernel sums into 16 partials
//!   (new bits), checked within its contract, 2 (n + 4) u Σ|terms| per coefficient (`tests/leaf.rs`'
//!   bound), before timing.
//!
//! Every ISA this machine runs (`Isa::available`, `--isa` to choose one) is a row; "kernel ÷ ref" is
//! the kernel's time over the reference's. Each time is `bench::median_time_per_call` of one call
//! over the leaf (the median of 15 batches of at least 20 ms), divided by the points.
//!
//! ```text
//! cargo run --release -p tetraleaf-validate --example laplace_leaf -- --ps 3,8,12,18 --points 64
//! ```
//!
//! It times and asserts nothing about the times; it is not registered for `run-examples`.

use std::hint::black_box;
use std::time::Instant;

use tetraleaf_ref::{Frame, Workspace, leaf};
use tetraleaf_simd::{Isa, LeafKernel, LeafScratch};
use tetraleaf_validate::SplitMix64;
use tetraleaf_validate::bench::{cores, cpu_model, median_time_per_call, target};

/// The options.
struct Options {
    ps: Vec<usize>,
    points: usize,
    isa: Option<Isa>,
}

fn fail(message: &str) -> ! {
    eprintln!("laplace_leaf: {message}");
    std::process::exit(2);
}

fn options() -> Options {
    let mut options = Options {
        ps: vec![3, 8, 12, 18],
        points: 64,
        isa: None,
    };
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut rest = args.as_slice();
    while let [flag, value, tail @ ..] = rest {
        match flag.as_str() {
            "--ps" => {
                options.ps = value
                    .split(',')
                    .map(|p| p.parse().unwrap_or_else(|_| fail(&format!("--ps: {p}"))))
                    .collect();
            }
            "--points" => {
                options.points = value
                    .parse()
                    .ok()
                    .filter(|&n| n > 0)
                    .unwrap_or_else(|| fail(&format!("--points: {value}")));
            }
            "--isa" => {
                options.isa = Some(
                    Isa::available()
                        .find(|isa| isa.to_string() == *value)
                        .unwrap_or_else(|| fail(&format!("--isa: {value} is not available here"))),
                );
            }
            _ => fail(&format!("unknown option {flag}")),
        }
        rest = tail;
    }
    if !rest.is_empty() {
        fail(&format!("{} has no value", rest[0]));
    }
    options
}

/// Seconds per call of `call`.
fn time(mut call: impl FnMut()) -> f64 {
    median_time_per_call(|calls| {
        let start = Instant::now();
        for _ in 0..calls {
            call();
        }
        start.elapsed()
    })
}

/// One kind's reference time and each ISA's kernel time, as table rows.
fn rows(kind: &str, p: usize, n: usize, reference: f64, kernels: &[(Isa, f64)], check: &str) {
    let per_point = |t: f64| t / n as f64 * 1e9;
    for &(isa, t) in kernels {
        println!(
            "| {p} | {kind} | {isa} | {:.1} | {:.1} | {:.3} | {check} |",
            per_point(reference),
            per_point(t),
            t / reference
        );
    }
}

fn main() {
    let options = options();
    let isas: Vec<Isa> = match options.isa {
        Some(isa) => vec![isa],
        None => Isa::available().collect(),
    };
    let n = options.points;
    println!("# Laplace's leaf kernels against the reference\n");
    println!(
        "Machine: {} ({}), {}; one thread, f64, {n} points per leaf, one vector; ns per point, the \
         median of 15 batches.\n",
        cpu_model(),
        cores(),
        target()
    );
    println!("| p | kind | ISA | reference ns | kernel ns | kernel ÷ ref | bits |");
    println!("| ---: | --- | --- | ---: | ---: | ---: | --- |");
    let mut rng = SplitMix64::new(0x4c32_5039_6400_0001);
    let unit = Frame::new([0.0; 3], 1.0);
    for &p in &options.ps {
        let len = (p + 1) * (p + 1);
        let points: Vec<[f64; 3]> = (0..n)
            .map(|_| core::array::from_fn(|_| rng.range(-1.0, 1.0)))
            .collect();
        let local: Vec<f64> = (0..len).map(|_| rng.range(-1.0, 1.0)).collect();
        let charges: Vec<f64> = (0..n).map(|_| rng.range(-1.0, 1.0)).collect();
        let mut ws = Workspace::new(p);
        let mut scratch = LeafScratch::new(p, 1);
        let kernels: Vec<LeafKernel<f64>> = isas
            .iter()
            .map(|&isa| LeafKernel::new(isa).expect("an available ISA"))
            .collect();

        // L2P, potentials only and with gradients: the bits first.
        for gradients in [false, true] {
            let mut phi_ref = vec![0.0; n];
            let mut grad_ref = vec![[0.0; 3]; n];
            leaf::l2p_many(
                p,
                &unit,
                &local,
                &points,
                &mut ws,
                &mut phi_ref,
                gradients.then_some(grad_ref.as_mut_slice()),
            );
            for kernel in &kernels {
                let mut phi = vec![0.0; n];
                let mut grad = vec![[0.0; 3]; n];
                kernel.l2p(
                    p,
                    [0.0; 3],
                    1.0,
                    &local,
                    &points,
                    &mut scratch,
                    &mut phi,
                    gradients.then_some(grad.as_mut_slice()),
                );
                let same = phi
                    .iter()
                    .zip(&phi_ref)
                    .all(|(a, b)| a.to_bits() == b.to_bits())
                    && grad
                        .iter()
                        .flatten()
                        .zip(grad_ref.iter().flatten())
                        .all(|(a, b)| a.to_bits() == b.to_bits());
                if !same {
                    fail(&format!(
                        "L2P on {} at p = {p} differs from the reference",
                        kernel.isa()
                    ));
                }
            }
            let mut phi = vec![0.0; n];
            let mut grad = vec![[0.0; 3]; n];
            let reference = time(|| {
                leaf::l2p_many(
                    p,
                    &unit,
                    black_box(&local),
                    black_box(&points),
                    &mut ws,
                    &mut phi,
                    gradients.then_some(grad.as_mut_slice()),
                );
                black_box(&phi);
            });
            let times: Vec<(Isa, f64)> = kernels
                .iter()
                .map(|kernel| {
                    let t = time(|| {
                        kernel.l2p(
                            p,
                            [0.0; 3],
                            1.0,
                            black_box(&local),
                            black_box(&points),
                            &mut scratch,
                            &mut phi,
                            gradients.then_some(grad.as_mut_slice()),
                        );
                        black_box(&phi);
                    });
                    (kernel.isa(), t)
                })
                .collect();
            let kind = if gradients { "L2P φ, ∇φ" } else { "L2P φ" };
            rows(kind, p, n, reference, &times, "equal");
        }

        // P2M: within the contract first.
        let mut m_ref = vec![0.0; len];
        leaf::p2m_many(p, &unit, &points, &charges, &mut ws, &mut m_ref);
        let mut bound = vec![0.0; len];
        for (point, &q) in points.iter().zip(&charges) {
            let mut one = vec![0.0; len];
            leaf::p2m_many(p, &unit, &[*point], &[q.abs()], &mut ws, &mut one);
            for (b, v) in bound.iter_mut().zip(&one) {
                *b += v.abs();
            }
        }
        let u = f64::EPSILON / 2.0;
        for kernel in &kernels {
            let mut m = vec![0.0; len];
            kernel.p2m(p, [0.0; 3], 1.0, &points, &charges, &mut scratch, &mut m);
            for ((a, b), s) in m.iter().zip(&m_ref).zip(&bound) {
                if (a - b).abs() > 2.0 * (n + 4) as f64 * u * s {
                    fail(&format!(
                        "P2M on {} at p = {p} is outside its contract",
                        kernel.isa()
                    ));
                }
            }
        }
        let mut m = vec![0.0; len];
        let reference = time(|| {
            leaf::p2m_many(
                p,
                &unit,
                black_box(&points),
                black_box(&charges),
                &mut ws,
                &mut m,
            );
            black_box(&m);
        });
        let times: Vec<(Isa, f64)> = kernels
            .iter()
            .map(|kernel| {
                let t = time(|| {
                    kernel.p2m(
                        p,
                        [0.0; 3],
                        1.0,
                        black_box(&points),
                        black_box(&charges),
                        &mut scratch,
                        &mut m,
                    );
                    black_box(&m);
                });
                (kernel.isa(), t)
            })
            .collect();
        rows("P2M", p, n, reference, &times, "within contract");
    }
}
