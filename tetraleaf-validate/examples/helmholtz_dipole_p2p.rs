//! The cost per pair of the Helmholtz family's dipole P2P (Helmholtz CH9.0c2a;
//! docs/helmholtz/tasks/CH9.0c2a.md): `tetraleaf-simd`'s dipole kernels (CH9.0c1) against the
//! reference the FMM ran before them, and against the charges' kernels of the same ISA. Prints
//! Markdown on stdout and progress on stderr. MPI-free.
//!
//! The inputs are the W1 cells of `p2p_kernels` (`tetraleaf_validate::p2p_kernels`,
//! docs/design/simd-p2p.md §8.2): a target leaf of n_t points in [−1, 1]³ (leaf-scaled, leaf width 2)
//! and the 27 leaves of its 3 × 3 × 3 block, per pair (27 calls) and gathered (one call), in f32 and
//! f64, with the potential only and with gradients. k is in the same units (`--k`, default 1;
//! `--im`, default 0.1, the damping of the damped variants). The moments are made from the cell's
//! charges q: d = (q_j, q_{n−1−j}, q_j / 2), the imaginary parts of complex moments
//! (q_{n−1−j}, −q_j / 2, q_j). On each cell, one thread, every code:
//!
//! - **dipoles**: `P2pKernel::evaluate_helmholtz_dipoles` with real moments at real k ("real d"),
//!   complex moments at real k ("complex d") and at the damped k ("damped d"), and
//!   `evaluate_yukawa_dipoles` at κ = Re k ("Yukawa d");
//! - **charges**: `evaluate_helmholtz` with real charges at real k ("real q"), complex ones at real
//!   k ("complex q") and at the damped k ("damped q"), and `evaluate_yukawa` ("Yukawa q"), the
//!   prices CH9.0c2b relates the dipoles to;
//! - **the reference**: `tetraleaf_ref::helmholtz::p2p::p2p_dipoles` per target, as the operator
//!   called it before CH9.0c2a (complex d and damped d), and `p2p_dipoles_yukawa` over the targets
//!   (Yukawa d).
//!
//! "speed-up" is the kernel's pairs per second over the reference's on the same variant and cell;
//! "d / q" the dipole kernel's time per pair over the charges' kernel's of the same kind and ISA
//! (real d / real q, complex d / complex q, damped d / damped q, Yukawa d / Yukawa q). Before any
//! timing, every dipole variant of each code (the kernels' four, the reference's three) is measured
//! against
//! `direct_sum_dipoles` and `direct_sum_dipoles_yukawa` on the first four sets of the cell (the
//! charges' kernels are CH3.4b's and CH2.4b's, checked in their own tests): the
//! largest error of either part, relative per target to Σ |d| (1 + |k| r) e^{−Im(k) r} / r² (φ) and
//! Σ |d| (1 + |k| r)² e^{−Im(k) r} / r³ (each part of each ∇φ component), within 1e-5 (f32) and
//! 1e-13 (f64), CH9.0c1's sum tolerances; the example stops otherwise.
//!
//! ```text
//! OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
//!     VECLIB_MAXIMUM_THREADS=1 RAYON_NUM_THREADS=1 \
//!     cargo run --release -p tetraleaf-validate --example helmholtz_dipole_p2p [-- --quick] [--k k] [--im d]
//! ```
//!
//! `--quick` runs the cell n_t = 24 alone. Timings are reported, never asserted, and never taken on
//! the development Mac (`tools/helmholtz/tasks/ch9-0c2a-runs.sh pairs` on locust and Kathleen).

use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_ref::helmholtz::p2p::{
    direct_sum_dipoles, direct_sum_dipoles_yukawa, p2p_dipoles, p2p_dipoles_yukawa,
};
use tetraleaf_simd::{HelmholtzCharges, HelmholtzMoments, Isa, P2pKernel, SimdScalar};
use tetraleaf_validate::bench::{cores, cpu_model, performance_cores, target, toolchain};
use tetraleaf_validate::p2p_kernels::{
    CHECKED_SETS, Cell, Form, Set, W1_TARGETS, pairs_per_second, precision_name,
};

/// The timed variants, in the tables' order.
const VARIANTS: [Variant; 8] = [
    Variant::RealD,
    Variant::ComplexD,
    Variant::DampedD,
    Variant::YukawaD,
    Variant::RealQ,
    Variant::ComplexQ,
    Variant::DampedQ,
    Variant::YukawaQ,
];

/// What is timed.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Variant {
    RealD,
    ComplexD,
    DampedD,
    YukawaD,
    RealQ,
    ComplexQ,
    DampedQ,
    YukawaQ,
}

impl Variant {
    fn name(self) -> &'static str {
        match self {
            Variant::RealD => "real d",
            Variant::ComplexD => "complex d",
            Variant::DampedD => "damped d",
            Variant::YukawaD => "Yukawa d",
            Variant::RealQ => "real q",
            Variant::ComplexQ => "complex q",
            Variant::DampedQ => "damped q",
            Variant::YukawaQ => "Yukawa q",
        }
    }

    /// The charges' variant of a dipole variant.
    fn charges(self) -> Option<Variant> {
        match self {
            Variant::RealD => Some(Variant::RealQ),
            Variant::ComplexD => Some(Variant::ComplexQ),
            Variant::DampedD => Some(Variant::DampedQ),
            Variant::YukawaD => Some(Variant::YukawaQ),
            _ => None,
        }
    }

    /// Whether the reference has this variant.
    fn has_reference(self) -> bool {
        matches!(
            self,
            Variant::ComplexD | Variant::DampedD | Variant::YukawaD
        )
    }
}

/// The codes timed on a cell.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Code {
    /// `tetraleaf-simd` on an ISA.
    Kernel(Isa),
    /// `tetraleaf_ref`'s dipole P2P, as the operator called it.
    Reference,
}

impl Code {
    fn name(self) -> String {
        match self {
            Code::Kernel(isa) if isa == Isa::detect() => format!("tetraleaf-simd {isa} (default)"),
            Code::Kernel(isa) => format!("tetraleaf-simd {isa}"),
            Code::Reference => "reference".into(),
        }
    }
}

/// One call of a set's form: the sources, real charges, complex charges (Re q, Im q per source),
/// real moments, complex moments (Re, Im per component) and the complex moments as triples.
struct Call<T> {
    sources: Vec<[T; 3]>,
    real_q: Vec<T>,
    complex_q: Vec<T>,
    real_d: Vec<[T; 3]>,
    complex_d: Vec<[T; 6]>,
    triples: Vec<[Complex<T>; 3]>,
}

/// The calls of one set.
fn calls<T: SimdScalar>(set: &Set<T>, form: Form) -> Vec<Call<T>> {
    let parts: Vec<(&[[T; 3]], &[T])> = match form {
        Form::Gathered => vec![(&set.sources, &set.charges)],
        Form::PerPair => set
            .leaves
            .iter()
            .map(|l| (&l.sources[..], &l.charges[..]))
            .collect(),
    };
    let half = T::from_f64(0.5);
    parts
        .into_iter()
        .map(|(sources, q)| {
            let n = q.len();
            let real_d: Vec<[T; 3]> = (0..n).map(|j| [q[j], q[n - 1 - j], half * q[j]]).collect();
            let imag: Vec<[T; 3]> = (0..n)
                .map(|j| [q[n - 1 - j], -(half * q[j]), q[j]])
                .collect();
            let complex_d = real_d
                .iter()
                .zip(&imag)
                .map(|(r, i)| [r[0], i[0], r[1], i[1], r[2], i[2]])
                .collect();
            let triples = real_d
                .iter()
                .zip(&imag)
                .map(|(r, i)| core::array::from_fn(|c| Complex::new(r[c], i[c])))
                .collect();
            Call {
                sources: sources.to_vec(),
                real_q: q.to_vec(),
                complex_q: q
                    .iter()
                    .zip(q.iter().rev())
                    .flat_map(|(&a, &b)| [a, b])
                    .collect(),
                real_d,
                complex_d,
                triples,
            }
        })
        .collect()
}

/// The outputs of one set: two planes (the kernels'), and complex values (the reference's).
struct Outputs<T> {
    potential: Vec<T>,
    gradient: Vec<[T; 3]>,
    complex_potential: Vec<Complex<T>>,
    complex_gradient: Vec<[Complex<T>; 3]>,
}

impl<T: SimdScalar> Outputs<T> {
    fn new(n: usize) -> Self {
        let zero = Complex::new(T::zero(), T::zero());
        Self {
            potential: vec![T::zero(); 2 * n],
            gradient: vec![[T::zero(); 3]; 2 * n],
            complex_potential: vec![zero; n],
            complex_gradient: vec![[zero; 3]; n],
        }
    }
}

/// One evaluation of `set` by `code` in `variant` at k (Yukawa: κ = Re k), adding into `out`.
fn evaluate<T: SimdScalar>(
    code: Code,
    variant: Variant,
    k: Complex<T>,
    set: &Set<T>,
    calls: &[Call<T>],
    g: bool,
    out: &mut Outputs<T>,
) {
    let n = set.targets.len();
    let targets = &set.targets;
    let real_k = Complex::new(k.re, T::zero());
    for call in calls {
        let x = &call.sources;
        match code {
            Code::Kernel(isa) => {
                let kernel = P2pKernel::<T>::new(isa).expect("an available ISA");
                let (p, gr) = (&mut out.potential, &mut out.gradient);
                match variant {
                    Variant::RealD | Variant::ComplexD | Variant::DampedD => {
                        let (moments, kk) = match variant {
                            Variant::RealD => (HelmholtzMoments::Real(&call.real_d), real_k),
                            Variant::ComplexD => {
                                (HelmholtzMoments::Complex(&call.complex_d), real_k)
                            }
                            _ => (HelmholtzMoments::Complex(&call.complex_d), k),
                        };
                        let gr = g.then_some(&mut gr[..]);
                        kernel.evaluate_helmholtz_dipoles(kk, x, moments, targets, p, gr);
                    }
                    Variant::YukawaD => {
                        let gr = g.then_some(&mut gr[..n]);
                        kernel.evaluate_yukawa_dipoles(
                            k.re,
                            x,
                            &call.real_d,
                            targets,
                            &mut p[..n],
                            gr,
                        );
                    }
                    Variant::RealQ | Variant::ComplexQ | Variant::DampedQ => {
                        let (charges, kk) = match variant {
                            Variant::RealQ => (HelmholtzCharges::Real(&call.real_q), real_k),
                            Variant::ComplexQ => {
                                (HelmholtzCharges::Complex(&call.complex_q), real_k)
                            }
                            _ => (HelmholtzCharges::Complex(&call.complex_q), k),
                        };
                        let gr = g.then_some(&mut gr[..]);
                        kernel.evaluate_helmholtz(kk, x, charges, targets, p, gr);
                    }
                    Variant::YukawaQ => {
                        let gr = g.then_some(&mut gr[..n]);
                        kernel.evaluate_yukawa(k.re, x, &call.real_q, targets, &mut p[..n], gr);
                    }
                }
            }
            Code::Reference => match variant {
                Variant::ComplexD | Variant::DampedD => {
                    // Per target, as the operator's reference path (`each_target`).
                    let kk = if variant == Variant::ComplexD {
                        real_k
                    } else {
                        k
                    };
                    for i in 0..n {
                        let phi = &mut out.complex_potential[i..=i];
                        let gr = g.then_some(&mut out.complex_gradient[i..=i]);
                        p2p_dipoles(kk, x, &call.triples, &targets[i..=i], phi, gr);
                    }
                }
                Variant::YukawaD => {
                    let gr = g.then_some(&mut out.gradient[..n]);
                    let p = &mut out.potential[..n];
                    p2p_dipoles_yukawa(k.re, x, &call.real_d, targets, p, gr);
                }
                _ => unreachable!("the reference has complex d, damped d and Yukawa d only"),
            },
        }
    }
}

/// The largest errors, relative per target as the module documentation says, of φ and ∇φ (as
/// complex values, f64) against the direct sum of `set`'s calls at `k` (Yukawa: real moments,
/// κ = Re k).
fn errors<T: SimdScalar>(
    k: Complex<f64>,
    yukawa: bool,
    kind: Moments,
    set: &Set<T>,
    calls: &[Call<T>],
    potential: &[Complex<f64>],
    gradient: Option<&[[Complex<f64>; 3]]>,
) -> (f64, f64) {
    let widen =
        |p: &[[T; 3]]| -> Vec<[f64; 3]> { p.iter().map(|x| x.map(RealScalar::to_f64)).collect() };
    let targets = widen(&set.targets);
    let n = targets.len();
    let zero = Complex::new(0.0, 0.0);
    let (mut want_p, mut want_g) = (vec![zero; n], vec![[zero; 3]; n]);
    let mut scale_p = vec![0.0; n];
    let mut scale_g = vec![0.0; n];
    for call in calls {
        let sources = widen(&call.sources);
        let moments: Vec<[Complex<f64>; 3]> = call
            .triples
            .iter()
            .map(|d| {
                d.map(|c| {
                    let im = if yukawa || kind == Moments::Real {
                        0.0
                    } else {
                        c.im.to_f64()
                    };
                    Complex::new(c.re.to_f64(), im)
                })
            })
            .collect();
        if yukawa {
            let real: Vec<[f64; 3]> = moments.iter().map(|d| d.map(|c| c.re)).collect();
            let (mut p, mut g) = (vec![0.0; n], vec![[0.0; 3]; n]);
            direct_sum_dipoles_yukawa(k.re, &sources, &real, &targets, &mut p, Some(&mut g));
            for i in 0..n {
                want_p[i] += Complex::new(p[i], 0.0);
                for c in 0..3 {
                    want_g[i][c] += Complex::new(g[i][c], 0.0);
                }
            }
        } else {
            direct_sum_dipoles(
                k,
                &sources,
                &moments,
                &targets,
                &mut want_p,
                Some(&mut want_g),
            );
        }
        let kk = if yukawa { k.re } else { k.norm() };
        let damping = if yukawa { k.re } else { k.im };
        for (i, x) in targets.iter().enumerate() {
            for (y, d) in sources.iter().zip(&moments) {
                let r2: f64 = (0..3).map(|c| (x[c] - y[c]).powi(2)).sum();
                if r2 > 0.0 {
                    let r = r2.sqrt();
                    let dn = d.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt();
                    let e = (-damping * r).exp();
                    scale_p[i] += dn * (1.0 + kk * r) * e / r2;
                    scale_g[i] += dn * (1.0 + kk * r).powi(2) * e / (r2 * r);
                }
            }
        }
    }
    let (mut ep, mut eg) = (0.0f64, 0.0f64);
    for i in 0..n {
        let d = potential[i] - want_p[i];
        ep = ep.max(d.re.abs().max(d.im.abs()) / scale_p[i]);
        if let Some(g) = gradient {
            for c in 0..3 {
                let d = g[i][c] - want_g[i][c];
                eg = eg.max(d.re.abs().max(d.im.abs()) / scale_g[i]);
            }
        }
    }
    (ep, eg)
}

/// φ and, with gradients, ∇φ as complex values in f64.
type Complex64Outputs = (Vec<Complex<f64>>, Option<Vec<[Complex<f64>; 3]>>);

/// `code`'s outputs of a dipole `variant` as complex values in f64.
fn outputs_f64<T: SimdScalar>(
    code: Code,
    variant: Variant,
    n: usize,
    out: &Outputs<T>,
    g: bool,
) -> Complex64Outputs {
    let w = |v: T| v.to_f64();
    let wc = |v: Complex<T>| Complex::new(v.re.to_f64(), v.im.to_f64());
    let yukawa = variant == Variant::YukawaD;
    if code == Code::Reference && !yukawa {
        let p = out.complex_potential.iter().map(|&v| wc(v)).collect();
        let gr = g.then(|| out.complex_gradient.iter().map(|x| x.map(wc)).collect());
        return (p, gr);
    }
    let im = |i: usize| if yukawa { 0.0 } else { w(out.potential[n + i]) };
    let p = (0..n)
        .map(|i| Complex::new(w(out.potential[i]), im(i)))
        .collect();
    let gr = g.then(|| {
        (0..n)
            .map(|i| {
                core::array::from_fn(|c| {
                    let im = if yukawa {
                        0.0
                    } else {
                        w(out.gradient[n + i][c])
                    };
                    Complex::new(w(out.gradient[i][c]), im)
                })
            })
            .collect()
    });
    (p, gr)
}

/// The largest errors of `code` over the first [`CHECKED_SETS`] sets, on every dipole variant it
/// runs (real d, complex d and Yukawa d at real k or κ = Re k, damped d at k), against the direct sums.
fn accuracy<T: SimdScalar>(
    code: Code,
    k: Complex<T>,
    pool: &[Set<T>],
    form: Form,
    g: bool,
) -> (f64, f64) {
    let mut worst = (0.0f64, 0.0f64);
    for set in pool.iter().take(CHECKED_SETS) {
        let n = set.targets.len();
        let calls = calls(set, form);
        for variant in [
            Variant::RealD,
            Variant::ComplexD,
            Variant::DampedD,
            Variant::YukawaD,
        ] {
            if code == Code::Reference && !variant.has_reference() {
                continue;
            }
            let mut out = Outputs::new(n);
            evaluate(code, variant, k, set, &calls, g, &mut out);
            let (p, gr) = outputs_f64(code, variant, n, &out, g);
            let im = if variant == Variant::DampedD {
                k.im.to_f64()
            } else {
                0.0
            };
            let k64 = Complex::new(k.re.to_f64(), im);
            let moments = if variant == Variant::RealD {
                Moments::Real
            } else {
                Moments::Complex
            };
            let e = errors(
                k64,
                variant == Variant::YukawaD,
                moments,
                set,
                &calls,
                &p,
                gr.as_deref(),
            );
            worst = (worst.0.max(e.0), worst.1.max(e.1));
        }
    }
    worst
}

/// The moments a check compares with: the real parts alone (real d, Yukawa d) or complex ones.
#[derive(Clone, Copy, PartialEq)]
enum Moments {
    Real,
    Complex,
}

/// One code on one cell and output: Gpairs/s per variant (NaN where the code has none) and its
/// accuracy.
struct Row {
    cell: Cell,
    precision: &'static str,
    gradients: bool,
    code: Code,
    rates: [f64; 8],
    errors: (f64, f64),
}

fn measure_cell<T: SimdScalar>(cell: Cell, k: Complex<T>, tolerance: f64) -> Vec<Row> {
    let pool = cell.pool::<T>();
    let form = cell.form();
    let detected = Isa::detect();
    let codes: Vec<Code> = std::iter::once(detected)
        .chain(Isa::available().filter(|&isa| isa != detected))
        .map(Code::Kernel)
        .chain([Code::Reference])
        .collect();
    let n = pool[0].targets.len();
    let all_calls: Vec<Vec<Call<T>>> = pool.iter().map(|set| calls(set, form)).collect();
    let mut rows = Vec::new();
    for gradients in [false, true] {
        eprintln!(
            "{} {} {}",
            precision_name::<T>(),
            cell.label(),
            if gradients { "φ, ∇φ" } else { "φ" }
        );
        for &code in &codes {
            let errors = accuracy(code, k, &pool, form, gradients);
            assert!(
                errors.0 <= tolerance && errors.1 <= tolerance,
                "{} on {}: errors {errors:?} above {tolerance:e}",
                code.name(),
                cell.label()
            );
            let rates = VARIANTS.map(|variant| {
                if code == Code::Reference && !variant.has_reference() {
                    return f64::NAN;
                }
                let mut outs: Vec<Outputs<T>> = pool.iter().map(|_| Outputs::new(n)).collect();
                pairs_per_second(pool[0].pairs(), pool.len(), |i| {
                    evaluate(
                        code,
                        variant,
                        k,
                        &pool[i],
                        &all_calls[i],
                        gradients,
                        &mut outs[i],
                    );
                }) / 1e9
            });
            rows.push(Row {
                cell,
                precision: precision_name::<T>(),
                gradients,
                code,
                rates,
                errors,
            });
        }
    }
    rows
}

fn main() {
    let mut quick = false;
    let (mut re_k, mut im_k) = (1.0f64, 0.1f64);
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut rest = args.as_slice();
    while let Some((flag, tail)) = rest.split_first() {
        rest = match (flag.as_str(), tail) {
            ("--quick", _) => {
                quick = true;
                tail
            }
            ("--k", [value, tail @ ..]) => {
                re_k = value.parse().expect("--k takes a number");
                tail
            }
            ("--im", [value, tail @ ..]) => {
                im_k = value.parse().expect("--im takes a number");
                tail
            }
            _ => {
                eprintln!("usage: helmholtz_dipole_p2p [--quick] [--k k] [--im d]; got {args:?}");
                std::process::exit(2);
            }
        };
    }
    let targets: &[usize] = if quick { &[24] } else { &W1_TARGETS };
    let cells: Vec<Cell> = targets
        .iter()
        .flat_map(|&n| [Form::PerPair, Form::Gathered].map(|form| Cell::W1 { targets: n, form }))
        .collect();
    let mut rows = Vec::new();
    for &cell in &cells {
        rows.extend(measure_cell::<f32>(
            cell,
            Complex::new(re_k as f32, im_k as f32),
            1e-5,
        ));
    }
    for &cell in &cells {
        rows.extend(measure_cell::<f64>(cell, Complex::new(re_k, im_k), 1e-13));
    }
    print_header(quick, re_k, im_k);
    for precision in ["f32", "f64"] {
        for gradients in [false, true] {
            print_table(&rows, precision, gradients);
        }
    }
    print_summary(&rows);
}

/// The machine, the toolchain and the method.
fn print_header(quick: bool, re_k: f64, im_k: f64) {
    println!("# The Helmholtz family's dipole P2P: cost per pair (Helmholtz CH9.0c2a)");
    println!();
    println!("| item | value |");
    println!("| --- | --- |");
    println!("| CPU | {} |", cpu_model());
    println!(
        "| cores | {}{} |",
        cores(),
        performance_cores().map_or(String::new(), |p| format!(", {p} performance"))
    );
    println!("| target | {} |", target());
    println!("| toolchain | {} |", toolchain());
    println!(
        "| tetraleaf-simd | default `P2pKernel::detect()` = {}; ISAs available: {} |",
        Isa::detect(),
        Isa::available()
            .map(|isa| isa.to_string())
            .collect::<Vec<_>>()
            .join(", ")
    );
    println!(
        "| thread variables | {} |",
        [
            "OPENBLAS_NUM_THREADS",
            "OMP_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS",
            "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS",
            "RAYON_NUM_THREADS",
        ]
        .iter()
        .map(|k| format!(
            "{k}={}",
            std::env::var(k).unwrap_or_else(|_| "unset".into())
        ))
        .collect::<Vec<_>>()
        .join(", ")
    );
    println!(
        "| mode | {}, k = {re_k}, damped k = {re_k} + {im_k}i, Yukawa κ = {re_k} (leaf-scaled, leaf width 2) |",
        if quick {
            "--quick (W1 n_t = 24)"
        } else {
            "full"
        }
    );
    println!("| timing | median of 15 batches of ≥ 20 ms, one thread |");
    println!();
    println!(
        "- Gpairs/s counts n_s n_t pairs per evaluation, coincident ones included. The reference is \
         `p2p_dipoles` per target (complex d, damped d) and `p2p_dipoles_yukawa` (Yukawa d)."
    );
    println!(
        "- Accuracy (every dipole variant of the code) against the direct sums on the first {CHECKED_SETS} \
         sets, relative per target to Σ |d| (1 + |k| r) e^(−Im(k) r) / r² (φ) and \
         Σ |d| (1 + |k| r)² e^(−Im(k) r) / r³ (∇φ), checked before timing."
    );
    println!();
}

/// One table per precision and output: a row per cell and code.
fn print_table(rows: &[Row], precision: &str, gradients: bool) {
    println!(
        "## {precision}, {}",
        if gradients {
            "potential and gradient"
        } else {
            "potential"
        }
    );
    println!();
    let names: Vec<&str> = VARIANTS.iter().map(|v| v.name()).collect();
    println!("| cell | code | {} | max φ | max ∇φ |", names.join(" | "));
    println!(
        "| --- | --- |{} ---: | ---: |",
        " ---: |".repeat(VARIANTS.len())
    );
    for row in rows
        .iter()
        .filter(|r| r.precision == precision && r.gradients == gradients)
    {
        let rates: Vec<String> = row
            .rates
            .iter()
            .map(|v| {
                if v.is_nan() {
                    "–".into()
                } else {
                    format!("{v:.3}")
                }
            })
            .collect();
        println!(
            "| {} | {} | {} | {:.1e} | {} |",
            row.cell.label(),
            row.code.name(),
            rates.join(" | "),
            row.errors.0,
            if gradients {
                format!("{:.1e}", row.errors.1)
            } else {
                "–".into()
            }
        );
    }
    println!();
}

/// The geometric means over the cells: per kernel ISA, the speed-up over the reference and d / q.
fn print_summary(rows: &[Row]) {
    println!("## Summary: geometric means over the cells");
    println!();
    println!(
        "| precision | output | code | speed-up complex d | speed-up damped d | speed-up Yukawa d | \
         real d / q | complex d / q | damped d / q | Yukawa d / q |"
    );
    println!("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |");
    let gmean = |v: &[f64]| (v.iter().map(|x| x.ln()).sum::<f64>() / v.len() as f64).exp();
    let index = |v: Variant| VARIANTS.iter().position(|&w| w == v).expect("a variant");
    for precision in ["f32", "f64"] {
        for gradients in [false, true] {
            let sel: Vec<&Row> = rows
                .iter()
                .filter(|r| r.precision == precision && r.gradients == gradients)
                .collect();
            let mut codes: Vec<Code> = Vec::new();
            for r in &sel {
                if !codes.contains(&r.code) && r.code != Code::Reference {
                    codes.push(r.code);
                }
            }
            for code in codes {
                let mine: Vec<&&Row> = sel.iter().filter(|r| r.code == code).collect();
                let speedup = |v: Variant| {
                    let x: Vec<f64> = mine
                        .iter()
                        .filter_map(|r| {
                            sel.iter()
                                .find(|o| o.code == Code::Reference && o.cell == r.cell)
                                .map(|o| r.rates[index(v)] / o.rates[index(v)])
                        })
                        .collect();
                    format!("{:.2}", gmean(&x))
                };
                let ratio = |d: Variant| {
                    let q = d.charges().expect("a dipole variant");
                    let x: Vec<f64> = mine
                        .iter()
                        .map(|r| r.rates[index(q)] / r.rates[index(d)])
                        .collect();
                    format!("{:.2}", gmean(&x))
                };
                println!(
                    "| {precision} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
                    if gradients { "φ, ∇φ" } else { "φ" },
                    code.name(),
                    speedup(Variant::ComplexD),
                    speedup(Variant::DampedD),
                    speedup(Variant::YukawaD),
                    ratio(Variant::RealD),
                    ratio(Variant::ComplexD),
                    ratio(Variant::DampedD),
                    ratio(Variant::YukawaD),
                );
            }
        }
    }
    println!();
    println!(
        "\"speed-up\": the kernel's Gpairs/s over the reference's on the variant; \"d / q\": the \
         dipole kernel's time per pair over the charges' kernel's of the same kind (above 1: the \
         dipoles cost more)."
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One cell of each precision: every code within the sum tolerances of the direct sums, and the
    /// kernels' complex d equal to the reference's within them.
    #[test]
    fn smoke() {
        let cell = Cell::W1 {
            targets: 16,
            form: Form::PerPair,
        };
        for g in [false, true] {
            for code in [Code::Kernel(Isa::detect()), Code::Reference] {
                let pool = cell.pool::<f64>();
                let e = accuracy(code, Complex::new(1.0, 0.0), &pool, cell.form(), g);
                assert!(e.0 < 1e-13 && e.1 < 1e-13, "{code:?} f64: {e:?}");
                let pool = cell.pool::<f32>();
                let e = accuracy(code, Complex::new(1.0f32, 0.0), &pool, cell.form(), g);
                assert!(e.0 < 1e-5 && e.1 < 1e-5, "{code:?} f32: {e:?}");
            }
        }
    }
}
