//! The P2P kernels whose block set-ups Helmholtz CHA.24 measured, per call on one thread
//! (docs/helmholtz/tasks/CHA.24.md). Prints Markdown on stdout.
//!
//! On x86_64 the block set-ups of `P2pKernel::evaluate_many` and of the Helmholtz family's P2P
//! (charges and dipoles, with gradients) load their targets, potentials and gradients through
//! closures over the vector layer that LLVM keeps out of line, every load an intrinsic called once
//! per block of target vectors; CHA.24 moved AVX-512's `evaluate_many` set-up into loops and kept
//! the others (loops moved their source loops' registers). This times those kernels per call, so
//! that two builds give a change's cost per call as the difference of their times, against the
//! kernel's work at each source count, and their bits as equal hashes.
//!
//! For each precision of `--precision` (default f32,f64), each ISA this machine runs (`--isa` to
//! choose one), each source count of `--sources` (default 8, 64, 1728) and one leaf of `--targets`
//! targets (default 64), uniform in [0, 1)³ with the sources, every kind runs without and with
//! gradients: `laplace` (`evaluate`, the control), `many 4` and `many 8` (`evaluate_many` with 4 and
//! 8 vectors), `helmholtz q` and `helmholtz cq` (`evaluate_helmholtz` with real and complex charges,
//! k = 2), `helmholtz d` and `helmholtz cd` (`evaluate_helmholtz_dipoles`, real and complex moments,
//! k = 2), `yukawa d` (`evaluate_yukawa_dipoles`, κ = 2), and since Helmholtz CH9.2b `helmholtz cq 8`
//! (`evaluate_helmholtz_many`, 8 vectors of complex charges, k = 2), `yukawa` and `yukawa 8`
//! (`evaluate_yukawa` and `evaluate_yukawa_many` with 8 columns, κ = 2). Each row gives the ns per call
//! (`bench::median_time_per_call`: the median of 15 batches of at least 20 ms), the ns per pair
//! (per call over targets × sources × vectors) and `bits`, an FNV-1a hash of every output bit of
//! one call into zeroed outputs, equal between two builds exactly when their outputs are.
//!
//! ```text
//! cargo run --release -p tetraleaf-validate --example p2p_blocks -- --sources 8,64,1728
//! ```
//!
//! It times and asserts nothing about the times; it is not registered for `run-examples`.

use std::hint::black_box;
use std::time::Instant;

use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_simd::{HelmholtzCharges, HelmholtzMoments, Isa, P2pKernel, SimdScalar};
use tetraleaf_validate::SplitMix64;
use tetraleaf_validate::bench::{cores, cpu_model, median_time_per_call, target};

/// The options.
struct Options {
    sources: Vec<usize>,
    targets: usize,
    isa: Option<Isa>,
    precisions: Vec<String>,
}

fn fail(message: &str) -> ! {
    eprintln!("p2p_blocks: {message}");
    std::process::exit(2);
}

fn options() -> Options {
    let mut options = Options {
        sources: vec![8, 64, 1728],
        targets: 64,
        isa: None,
        precisions: vec!["f32".into(), "f64".into()],
    };
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut rest = args.as_slice();
    let count = |value: &str| -> usize {
        value
            .parse()
            .ok()
            .filter(|&n| n > 0)
            .unwrap_or_else(|| fail(&format!("not a positive count: {value}")))
    };
    while let [flag, value, tail @ ..] = rest {
        match flag.as_str() {
            "--sources" => options.sources = value.split(',').map(count).collect(),
            "--targets" => options.targets = count(value),
            "--isa" => {
                options.isa = Some(
                    Isa::available()
                        .find(|isa| isa.to_string() == *value)
                        .unwrap_or_else(|| fail(&format!("--isa: {value} is not available here"))),
                );
            }
            "--precision" => {
                options.precisions = value.split(',').map(str::to_owned).collect();
                if let Some(p) = options
                    .precisions
                    .iter()
                    .find(|p| !["f32", "f64"].contains(&p.as_str()))
                {
                    fail(&format!("--precision: {p}"));
                }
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

/// FNV-1a over the bits of `values` (as f64, exact for f32).
fn hash<T: SimdScalar>(values: &[T]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for v in values {
        for byte in RealScalar::to_f64(*v).to_bits().to_le_bytes() {
            h = (h ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
        }
    }
    h
}

/// One call's inputs, every kind's charges included.
struct Inputs<T> {
    sources: Vec<[T; 3]>,
    targets: Vec<[T; 3]>,
    /// Sixteen values per source: the real charges, `evaluate_many`'s vectors (point-major), the
    /// complex charges (Re, Im) and the several-vector kinds' take what they need from the front
    /// (the last eight from a stream of their own).
    charges: Vec<T>,
    dipoles: Vec<[T; 3]>,
    complex_dipoles: Vec<[T; 6]>,
}

/// The kinds, each one call into `potential` and `gradient` (sized for the kind).
const KINDS: [(&str, usize, usize); 11] = [
    // (name, vectors, output planes)
    ("laplace", 1, 1),
    ("many 4", 4, 1),
    ("many 8", 8, 1),
    ("helmholtz q", 1, 2),
    ("helmholtz cq", 1, 2),
    ("helmholtz d", 1, 2),
    ("helmholtz cd", 1, 2),
    ("yukawa d", 1, 1),
    // Helmholtz CH9.2b: the several-vector kernels, against `helmholtz cq` and `yukawa` per pair.
    ("helmholtz cq 8", 8, 2),
    ("yukawa", 1, 1),
    ("yukawa 8", 8, 1),
];

fn call<T: SimdScalar>(
    kernel: &P2pKernel<T>,
    kind: &str,
    x: &Inputs<T>,
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    let n_s = x.sources.len();
    let two = T::from_f64(2.0);
    let k = Complex::new(two, T::zero());
    match kind {
        "laplace" => kernel.evaluate(
            &x.sources,
            &x.charges[..n_s],
            &x.targets,
            potential,
            gradient,
        ),
        "many 4" | "many 8" => {
            let m = if kind == "many 4" { 4 } else { 8 };
            kernel.evaluate_many(
                &x.sources,
                &x.charges[..m * n_s],
                m,
                &x.targets,
                potential,
                gradient,
            );
        }
        "helmholtz q" => kernel.evaluate_helmholtz(
            k,
            &x.sources,
            HelmholtzCharges::Real(&x.charges[..n_s]),
            &x.targets,
            potential,
            gradient,
        ),
        "helmholtz cq" => kernel.evaluate_helmholtz(
            k,
            &x.sources,
            HelmholtzCharges::Complex(&x.charges[..2 * n_s]),
            &x.targets,
            potential,
            gradient,
        ),
        "helmholtz d" => kernel.evaluate_helmholtz_dipoles(
            k,
            &x.sources,
            HelmholtzMoments::Real(&x.dipoles),
            &x.targets,
            potential,
            gradient,
        ),
        "helmholtz cd" => kernel.evaluate_helmholtz_dipoles(
            k,
            &x.sources,
            HelmholtzMoments::Complex(&x.complex_dipoles),
            &x.targets,
            potential,
            gradient,
        ),
        "yukawa d" => kernel
            .evaluate_yukawa_dipoles(two, &x.sources, &x.dipoles, &x.targets, potential, gradient),
        "helmholtz cq 8" => kernel.evaluate_helmholtz_many(
            k,
            &x.sources,
            HelmholtzCharges::Complex(&x.charges[..16 * n_s]),
            8,
            &x.targets,
            potential,
            gradient,
        ),
        "yukawa" => kernel.evaluate_yukawa(
            two,
            &x.sources,
            &x.charges[..n_s],
            &x.targets,
            potential,
            gradient,
        ),
        "yukawa 8" => kernel.evaluate_yukawa_many(
            two,
            &x.sources,
            &x.charges[..8 * n_s],
            8,
            &x.targets,
            potential,
            gradient,
        ),
        _ => unreachable!("a kind of KINDS"),
    }
}

fn run<T: SimdScalar>(precision: &str, options: &Options, isas: &[Isa], rng: &mut SplitMix64) {
    let n_t = options.targets;
    let point = |rng: &mut SplitMix64| -> [T; 3] {
        core::array::from_fn(|_| T::from_f64(rng.range(0.0, 1.0)))
    };
    let targets: Vec<[T; 3]> = (0..n_t).map(|_| point(rng)).collect();
    for &n_s in &options.sources {
        let x = Inputs {
            sources: (0..n_s).map(|_| point(rng)).collect(),
            targets: targets.clone(),
            charges: (0..8 * n_s)
                .map(|_| T::from_f64(rng.range(-1.0, 1.0)))
                .collect(),
            dipoles: (0..n_s)
                .map(|_| core::array::from_fn(|_| T::from_f64(rng.range(-1.0, 1.0))))
                .collect(),
            complex_dipoles: (0..n_s)
                .map(|_| core::array::from_fn(|_| T::from_f64(rng.range(-1.0, 1.0))))
                .collect(),
        };
        // Helmholtz CH9.2b's kinds take 16 values per source: the other 8 from a stream of their
        // own, so that every earlier kind's inputs, at every source count, and so their `bits`,
        // stay those of the builds before.
        let mut x = x;
        let mut extra = SplitMix64::new(0x0092_b000 + n_s as u64);
        x.charges
            .extend((0..8 * n_s).map(|_| T::from_f64(extra.range(-1.0, 1.0))));
        for &isa in isas {
            let kernel = P2pKernel::<T>::new(isa).expect("an available ISA");
            for (kind, vectors, planes) in KINDS {
                for gradients in [false, true] {
                    let len = vectors * planes * n_t;
                    let mut potential = vec![T::zero(); len];
                    let mut gradient = vec![[T::zero(); 3]; len];
                    call(
                        &kernel,
                        kind,
                        &x,
                        &mut potential,
                        gradients.then_some(gradient.as_mut_slice()),
                    );
                    let mut bits = potential.clone();
                    if gradients {
                        bits.extend(gradient.iter().flatten());
                    }
                    let bits = hash(&bits);
                    let t = time(|| {
                        call(
                            &kernel,
                            kind,
                            black_box(&x),
                            &mut potential,
                            gradients.then_some(gradient.as_mut_slice()),
                        );
                        black_box(&potential);
                    });
                    let outputs = if gradients { "φ, ∇φ" } else { "φ" };
                    println!(
                        "| {precision} | {isa} | {kind} | {outputs} | {n_s} | {:.1} | {:.3} | {bits:016x} |",
                        t * 1e9,
                        t * 1e9 / (n_t * n_s * vectors) as f64
                    );
                }
            }
        }
    }
}

fn main() {
    let options = options();
    let isas: Vec<Isa> = match options.isa {
        Some(isa) => vec![isa],
        None => Isa::available().collect(),
    };
    println!("# The P2P kernels' blocks per call\n");
    println!(
        "Machine: {} ({}), {}; one thread, {} targets per call; ns per call (the median of 15 \
         batches) and per pair (targets × sources × vectors); bits: FNV-1a of every output bit.\n",
        cpu_model(),
        cores(),
        target(),
        options.targets
    );
    println!("| precision | ISA | kind | outputs | sources | ns per call | ns per pair | bits |");
    println!("| --- | --- | --- | --- | ---: | ---: | ---: | --- |");
    let mut rng = SplitMix64::new(0x5032_5042_4c4b_0024);
    for precision in &options.precisions {
        match precision.as_str() {
            "f32" => run::<f32>("f32", &options, &isas, &mut rng),
            _ => run::<f64>("f64", &options, &isas, &mut rng),
        }
    }
}
