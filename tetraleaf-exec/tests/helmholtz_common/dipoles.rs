//! The Helmholtz FMM's dipole sources (Helmholtz CH9.0b1; docs/helmholtz/tasks/CH9.0b1.md), run
//! by the core executable `helmholtz_fmm.rs`: per scenario and source type (dipoles, charges and
//! dipoles), against the direct sum (`tetraleaf_ref::helmholtz::p2p::direct_sum_dipoles`, with
//! `direct_sum` for the charges, f64, 1/(4π) applied, every rank's sources) at the scenario's
//! degrees and at degree 20, 2 threads bit for bit one, on P ranks the one-rank FMM over the union
//! bit for bit, the sum of the charges' and the dipoles' FMMs, real moments against complex ones
//! with Im d = 0, the charges' FMM unchanged, the defaults and the errors. Every comparison is
//! agreed by an all-reduce.

use std::f64::consts::PI;

use mpi::topology::SimpleCommunicator;
use mpi::traits::Communicator;
use tetraleaf_exec::fmm::{FmmError, OperatorKind, SettingsError};
use tetraleaf_exec::helmholtz::{
    ChargeKind, Charges, Degrees, DensityError, Dipoles, HelmholtzFmm, HelmholtzFmmBuilder,
    HelmholtzFmmError, HelmholtzM2l, HelmholtzSources, Output, PlaneWaveRaise, SourceType,
    Wavenumber,
};
use tetraleaf_exec::operator::{Isa, P2pChoice};
use tetraleaf_octree::PhysicalBox;
use tetraleaf_ref::helmholtz::p2p;

use super::{
    C, Inputs, KERNEL_TOLERANCE, Scenario, assert_same, bits, builder, difference, everywhere,
    global_sum, share_of, union, union_points, values,
};

/// The two source types with dipoles.
pub const DIPOLE_TYPES: [SourceType; 2] = [SourceType::Dipoles, SourceType::ChargesAndDipoles];

/// The error against the direct sum at degree 20 on every level, Rotation's M2L: the operators,
/// with the truncation far below the scenarios' bounds (measured at most 1.2e-8 on the M6, the
/// cube at kD = 20 + 2i; a moment in the wrong units errs by O(1)).
pub const P20_BOUND: f64 = 1e-7;

/// The sum of the charges' FMM and the dipoles' FMM against the FMM of both (relative L2 of φ and
/// of ∇φ over every rank's targets): the same multipoles and locals summed in another order.
pub const SUM_TOLERANCE: f64 = 1e-13;

/// Real moments on the real path against complex moments with Im d = 0 on the complex path.
pub const REAL_TOLERANCE: f64 = 1e-13;

/// A scenario's inputs with one charge vector and moments, this rank's share.
pub struct DipoleInputs {
    pub inputs: Inputs,
    /// Re d and Im d (zero for real moments) of this rank's sources.
    pub moments: (Vec<[f64; 3]>, Vec<[f64; 3]>),
}

impl DipoleInputs {
    /// The scenario's points and charges (`Inputs::new`) and moments in [−1, 1)³ from their own
    /// seeds; Im d zero for real charges.
    pub fn new(scenario: &Scenario, comm: &SimpleCommunicator) -> Self {
        let inputs = Inputs::new(scenario, 1, comm);
        let ns = scenario.n.0;
        let triples = |seed| -> Vec<[f64; 3]> {
            let all: Vec<[f64; 3]> = values(3 * ns, seed).as_chunks::<3>().0.to_vec();
            share_of(&all, scenario.empty_rank0, comm)
        };
        let re = triples(200);
        let im = match scenario.charges {
            ChargeKind::Real => vec![[0.0; 3]; re.len()],
            ChargeKind::Complex => triples(201),
        };
        Self {
            inputs,
            moments: (re, im),
        }
    }

    /// The strengths of `sources` for the path `kind`.
    pub fn sources(&self, kind: ChargeKind, sources: SourceType) -> HelmholtzSources<'_, f64> {
        let (re, im) = &self.inputs.charges[0];
        let charges = match kind {
            ChargeKind::Real => Charges::Real(re),
            ChargeKind::Complex => Charges::Complex { re, im },
        };
        let (d_re, d_im) = &self.moments;
        let dipoles = match kind {
            ChargeKind::Real => Dipoles::Real(d_re),
            ChargeKind::Complex => Dipoles::Complex { re: d_re, im: d_im },
        };
        match sources {
            SourceType::Charges => HelmholtzSources::charges(charges),
            SourceType::Dipoles => HelmholtzSources::dipoles(dipoles),
            _ => HelmholtzSources::charges_and_dipoles(charges, dipoles),
        }
    }
}

/// Builds `builder` for `sources` and evaluates them; panics on an error.
pub fn run_sources<'o>(
    builder: &HelmholtzFmmBuilder,
    inputs: &DipoleInputs,
    (kind, sources): (ChargeKind, SourceType),
    comm: &'o SimpleCommunicator,
) -> (HelmholtzFmm<'o, f64>, Output<f64>) {
    let mut fmm = builder
        .clone()
        .charges(kind)
        .sources(sources)
        .build(&inputs.inputs.sources, &inputs.inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {}: the build: {error}", comm.rank()));
    let output = fmm
        .evaluate_sources(&inputs.sources(kind, sources))
        .unwrap_or_else(|error| panic!("rank {}: the evaluation: {error}", comm.rank()));
    (fmm, output)
}

/// The relative L2 errors of φ and ∇φ of `output` against the direct sum of `sources` over every
/// rank's sources, at this rank's targets, summed over every rank (∇φ's 0 without gradients).
pub fn dipole_errors(
    scenario: &Scenario,
    inputs: &DipoleInputs,
    sources: SourceType,
    output: &Output<f64>,
    comm: &SimpleCommunicator,
) -> (f64, f64) {
    let k = C::new(scenario.k.0, scenario.k.1);
    let (all_sources, _) = union_points(&inputs.inputs.sources, comm);
    let targets = &inputs.inputs.targets;
    let n = targets.len();
    let zero = C::new(0.0, 0.0);
    let mut phi = vec![zero; n];
    let mut grad = vec![[zero; 3]; n];
    if sources.has_charges() {
        let (re, im) = &inputs.inputs.charges[0];
        let (re, _) = union(re, comm);
        let (im, _) = union(im, comm);
        let charges: Vec<C> = re.iter().zip(&im).map(|(&r, &i)| C::new(r, i)).collect();
        p2p::direct_sum(
            k,
            &all_sources,
            &charges,
            targets,
            &mut phi,
            Some(&mut grad),
        );
    }
    if sources.has_dipoles() {
        let (re, _) = union(inputs.moments.0.as_flattened(), comm);
        let (im, _) = union(inputs.moments.1.as_flattened(), comm);
        let moments: Vec<[C; 3]> = re
            .as_chunks::<3>()
            .0
            .iter()
            .zip(im.as_chunks::<3>().0)
            .map(|(r, i)| core::array::from_fn(|a| C::new(r[a], i[a])))
            .collect();
        let (mut d_phi, mut d_grad) = (vec![zero; n], vec![[zero; 3]; n]);
        p2p::direct_sum_dipoles(
            k,
            &all_sources,
            &moments,
            targets,
            &mut d_phi,
            Some(&mut d_grad),
        );
        for (p, d) in phi.iter_mut().zip(&d_phi) {
            *p += *d;
        }
        for (g, d) in grad.iter_mut().zip(&d_grad) {
            *g = core::array::from_fn(|a| g[a] + d[a]);
        }
    }
    let scale = 1.0 / (4.0 * PI);
    let potential = output.potential_of(0);
    let mut sums = [0.0f64; 4];
    for i in 0..n {
        let got = C::new(potential.re[i], potential.im.map_or(0.0, |im| im[i]));
        let want = phi[i] * scale;
        sums[0] += (got - want).norm_sqr();
        sums[1] += want.norm_sqr();
        if let Some(g) = output.gradient_of(0) {
            for a in 0..3 {
                let got = C::new(g.re[i][a], g.im.map_or(0.0, |im| im[i][a]));
                let want = grad[i][a] * scale;
                sums[2] += (got - want).norm_sqr();
                sums[3] += want.norm_sqr();
            }
        }
    }
    let sums = sums.map(|s| global_sum(s, comm));
    let gradient = if scenario.gradients {
        (sums[2] / sums[3]).sqrt()
    } else {
        0.0
    };
    ((sums[0] / sums[1]).sqrt(), gradient)
}

/// On several ranks, the one-rank FMM of `builder` for `sources` over the union of every rank's
/// inputs in rank order (built by every rank on `self_comm`), whose output at each rank's targets
/// must equal `output` bit for bit.
pub fn check_one_rank_sources(
    what: &str,
    builder: &HelmholtzFmmBuilder,
    inputs: &DipoleInputs,
    (kind, sources): (ChargeKind, SourceType),
    output: &Output<f64>,
    comm: &SimpleCommunicator,
) {
    if comm.size() == 1 {
        return;
    }
    let (all_sources, _) = union_points(&inputs.inputs.sources, comm);
    let (targets, first) = union_points(&inputs.inputs.targets, comm);
    let (re, im) = &inputs.inputs.charges[0];
    let triples = |local: &[[f64; 3]]| -> Vec<[f64; 3]> {
        union(local.as_flattened(), comm)
            .0
            .as_chunks::<3>()
            .0
            .to_vec()
    };
    let all = DipoleInputs {
        inputs: Inputs {
            sources: all_sources,
            targets,
            charges: vec![(union(re, comm).0, union(im, comm).0)],
        },
        moments: (triples(&inputs.moments.0), triples(&inputs.moments.1)),
    };
    let one = SimpleCommunicator::self_comm();
    let (fmm, reference) = run_sources(&builder.clone().threads(1), &all, (kind, sources), &one);
    let reference = bits(&reference);
    let n = all.inputs.targets.len();
    let columns = fmm.densities().output_columns();
    let local = inputs.inputs.targets.len();
    let (phi, grad) = reference.split_at(columns * n);
    let mut want = Vec::new();
    for column in 0..columns {
        want.extend_from_slice(&phi[column * n + first..column * n + first + local]);
    }
    if output.gradient.is_some() {
        for column in 0..columns {
            let at = 3 * (column * n + first);
            want.extend_from_slice(&grad[at..at + 3 * local]);
        }
    }
    let same = bits(output) == want;
    if !same {
        eprintln!(
            "rank {}: {what}: differs from the one-rank FMM",
            comm.rank()
        );
    }
    assert!(
        everywhere(same, comm),
        "{what}: not the one-rank FMM over the union in rank order, bit for bit"
    );
}

/// Prints and asserts the errors of `what` within `bound`, on every rank alike.
fn assert_errors(what: &str, (phi, grad): (f64, f64), bound: f64, comm: &SimpleCommunicator) {
    if comm.rank() == 0 {
        println!("{what}: φ {phi:.2e}, ∇φ {grad:.2e} (bound {bound:.1e})");
    }
    assert!(
        phi <= bound && grad <= bound,
        "{what}: errors φ {phi:.2e}, ∇φ {grad:.2e} above {bound:.1e}"
    );
}

/// The dipoles of `scenario` (module documentation), with the dipoles' bound `bound` at the
/// scenario's degrees: for each source type with dipoles, by Rotation (`builder`) against the
/// direct sum, at degree 20 within [`P20_BOUND`], 2 threads and on P ranks the one-rank FMM bit
/// for bit; the sum of the charges' and the dipoles' FMMs within [`SUM_TOLERANCE`] of both's; the
/// charges' FMM's `evaluate_sources` its `evaluate` bit for bit; for real moments the complex path
/// with Im d = 0 within [`REAL_TOLERANCE`].
pub fn check_dipoles(scenario: &Scenario, bound: f64, comm: &SimpleCommunicator) {
    let inputs = DipoleInputs::new(scenario, comm);
    let kind = scenario.charges;
    let rotation = builder(scenario);
    let mut outputs = Vec::new();
    for sources in DIPOLE_TYPES {
        let what = format!("{}, {sources}", scenario.name);
        let (_, output) = run_sources(&rotation, &inputs, (kind, sources), comm);
        let errors = dipole_errors(scenario, &inputs, sources, &output, comm);
        assert_errors(&what, errors, bound, comm);

        let (_, threaded) =
            run_sources(&rotation.clone().threads(2), &inputs, (kind, sources), comm);
        assert_same(&format!("{what}, 2 threads"), &threaded, &output, comm);
        check_one_rank_sources(&what, &rotation, &inputs, (kind, sources), &output, comm);

        let p20 = builder(&Scenario {
            degrees: Degrees::PerLevel(vec![20; 17]),
            ..scenario.clone()
        });
        let (_, high) = run_sources(&p20, &inputs, (kind, sources), comm);
        let errors = dipole_errors(scenario, &inputs, sources, &high, comm);
        assert_errors(&format!("{what}, degree 20"), errors, P20_BOUND, comm);

        if kind == ChargeKind::Real {
            // The complex path with Im d = 0 (and Im q = 0).
            let (_, complex) =
                run_sources(&rotation, &inputs, (ChargeKind::Complex, sources), comm);
            let (phi, grad) = real_difference(&output, &complex, comm);
            if comm.rank() == 0 {
                println!("{what}: real against complex moments: φ {phi:.1e}, ∇φ {grad:.1e}");
            }
            assert!(
                phi < REAL_TOLERANCE && grad < REAL_TOLERANCE,
                "{what}: real moments differ from complex ones with Im d = 0 by {phi:.1e}, {grad:.1e}"
            );
        }
        outputs.push(output);
    }

    // The charges' FMM: evaluate_sources is evaluate, and with the dipoles' sums to both's.
    let charges = (kind, SourceType::Charges);
    let (mut fmm, as_sources) = run_sources(&rotation, &inputs, charges, comm);
    let as_charges = fmm
        .evaluate(&[inputs.sources(kind, SourceType::Charges).charges.unwrap()])
        .unwrap();
    assert_same(
        &format!("{}, charges by evaluate_sources", scenario.name),
        &as_sources,
        &as_charges,
        comm,
    );
    let mut sum = outputs[0].clone();
    for (s, c) in sum.potential.iter_mut().zip(&as_charges.potential) {
        *s += c;
    }
    if let (Some(s), Some(c)) = (sum.gradient.as_mut(), &as_charges.gradient) {
        for (s, c) in s.as_flattened_mut().iter_mut().zip(c.as_flattened()) {
            *s += c;
        }
    }
    let (phi, grad) = difference(&sum, &outputs[1], comm);
    if comm.rank() == 0 {
        println!(
            "{}: charges' FMM plus dipoles' against both's: φ {phi:.1e}, ∇φ {grad:.1e}",
            scenario.name
        );
    }
    assert!(
        phi < SUM_TOLERANCE && grad < SUM_TOLERANCE,
        "{}: the sum of the charges' and the dipoles' FMMs differs from both's by {phi:.1e}, {grad:.1e}",
        scenario.name
    );
}

/// The dipoles' P2P kernels (Helmholtz CH9.0c2a): for each source type with dipoles, every ISA this
/// machine runs (`P2pChoice::Isa`, the kernels of `tetraleaf-simd`) against `P2pChoice::Reference`
/// (the reference's dipole P2P) within [`KERNEL_TOLERANCE`] (relative L2 of φ and ∇φ over every
/// rank's targets) and within `bound` of the direct sum; `Isa::Scalar` with the reference's leaves
/// equals `Reference` bit for bit (its kernels are the reference's loops), and `Auto` equals
/// `Isa::detect()`'s bits.
pub fn check_dipole_kernels(scenario: &Scenario, bound: f64, comm: &SimpleCommunicator) {
    let inputs = DipoleInputs::new(scenario, comm);
    let kind = scenario.charges;
    let rotation = builder(scenario);
    for sources in DIPOLE_TYPES {
        let what = format!("{}, {sources}", scenario.name);
        let reference_builder = rotation.clone().p2p_kernel(P2pChoice::Reference);
        let (fmm, reference) = run_sources(&reference_builder, &inputs, (kind, sources), comm);
        assert_eq!(fmm.report().p2p_kernel(), P2pChoice::Reference);
        drop(fmm);
        for isa in Isa::all().filter(|isa| isa.is_available()) {
            let isa_builder = rotation.clone().p2p_kernel(P2pChoice::Isa(isa));
            let (fmm, output) = run_sources(&isa_builder, &inputs, (kind, sources), comm);
            assert_eq!(fmm.report().p2p_kernel(), P2pChoice::Isa(isa));
            drop(fmm);
            let (phi, grad) = difference(&output, &reference, comm);
            let errors = dipole_errors(scenario, &inputs, sources, &output, comm);
            if comm.rank() == 0 {
                println!(
                    "{what}: {isa} against Reference: relative L2 φ {phi:.2e}, ∇φ {grad:.2e}; \
                     against the direct sum φ {:.2e}, ∇φ {:.2e}",
                    errors.0, errors.1
                );
            }
            assert!(
                phi <= KERNEL_TOLERANCE && grad <= KERNEL_TOLERANCE,
                "{what}: {isa} against Reference: φ {phi:e}, ∇φ {grad:e}, tolerance {KERNEL_TOLERANCE:e}"
            );
            assert_errors(&format!("{what}, {isa}"), errors, bound, comm);
            if isa == Isa::Scalar {
                let scalar_builder = isa_builder.clone().tune(|t| t.reference_leaves(true));
                let (fmm, scalar) = run_sources(&scalar_builder, &inputs, (kind, sources), comm);
                assert!(!fmm.report().operator().leaves_batched());
                drop(fmm);
                assert_same(
                    &format!("{what}: Isa::Scalar with the reference's leaves against Reference"),
                    &scalar,
                    &reference,
                    comm,
                );
            }
            if isa == Isa::detect() {
                let (fmm, auto) = run_sources(&rotation, &inputs, (kind, sources), comm);
                assert_eq!(fmm.report().p2p_kernel(), P2pChoice::Isa(isa));
                assert_same(
                    &format!("{what}: Auto against Isa({isa})"),
                    &auto,
                    &output,
                    comm,
                );
            }
        }
    }
    if comm.rank() == 0 {
        println!("{}: dipole P2P kernels passed", scenario.name);
    }
}

/// The dipoles' errors with the batched leaf kernels (the default; the dipole P2M and P2L by
/// `LeafDipoles`, Helmholtz CH9.0c3) against the direct sum at most [`LEAVES_RATIO`] times the per-point
/// reference leaves' (`reference_leaves`) of the same settings, φ and ∇φ, and the two outputs within
/// [`LEAVES_TOLERANCE`] of each other, each source type with dipoles; the P2L rows of the plan summed
/// over the ranks are returned (the near rules off, so that X pairs run P2L).
pub fn check_dipole_leaves(scenario: &Scenario, comm: &SimpleCommunicator) -> u64 {
    let inputs = DipoleInputs::new(scenario, comm);
    let kind = scenario.charges;
    let batched = builder(scenario);
    let mut p2l = 0;
    for sources in DIPOLE_TYPES {
        let what = format!("{}, {sources}", scenario.name);
        let (fmm, reference) = run_sources(
            &batched.clone().tune(|t| t.reference_leaves(true)),
            &inputs,
            (kind, sources),
            comm,
        );
        assert!(!fmm.report().operator().leaves_batched());
        drop(fmm);
        let (fmm, output) = run_sources(&batched, &inputs, (kind, sources), comm);
        assert!(
            fmm.report().operator().leaves_batched(),
            "{what}: the default leaves"
        );
        let rows: u64 = fmm
            .report()
            .level_counts()
            .iter()
            .map(|c| c.kinds.get(OperatorKind::P2l))
            .sum();
        p2l = p2l.max(global_sum(rows as f64, comm) as u64);
        drop(fmm);
        let (phi, grad) = difference(&output, &reference, comm);
        let want = dipole_errors(scenario, &inputs, sources, &reference, comm);
        let got = dipole_errors(scenario, &inputs, sources, &output, comm);
        if comm.rank() == 0 {
            println!(
                "{what}: batched leaves against the reference's: relative L2 φ {phi:.2e}, ∇φ \
                 {grad:.2e}; against the direct sum φ {:.3e} ({:.3e}), ∇φ {:.3e} ({:.3e}); {p2l} P2L rows",
                got.0, want.0, got.1, want.1
            );
        }
        assert!(
            phi <= LEAVES_TOLERANCE && grad <= LEAVES_TOLERANCE,
            "{what}: the batched leaves against the reference's: φ {phi:e}, ∇φ {grad:e}"
        );
        assert!(
            got.0 <= LEAVES_RATIO * want.0 && got.1 <= LEAVES_RATIO * want.1,
            "{what}: the batched leaves' errors φ {:e}, ∇φ {:e} against the reference leaves' {:e}, {:e}",
            got.0,
            got.1,
            want.0,
            want.1
        );
    }
    p2l
}

/// The batched leaves' FMM errors over the reference leaves' (Helmholtz CH9.0c3's *Done when*).
pub const LEAVES_RATIO: f64 = 1.01;

/// The batched leaves' output against the reference leaves' (relative L2 of φ and of ∇φ over every
/// rank's targets): the kernel's contract, far below any FMM error (measured about 10⁻¹⁶ on the M6).
pub const LEAVES_TOLERANCE: f64 = 1e-10;

/// The relative L2 differences of φ and ∇φ of a real-path output `real` (one column per vector on
/// Yukawa's real path, else two) from `complex`'s, over every rank's targets.
fn real_difference(
    real: &Output<f64>,
    complex: &Output<f64>,
    comm: &SimpleCommunicator,
) -> (f64, f64) {
    let pairs = |a: &[f64], b: &[f64]| -> [f64; 2] {
        [
            a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum(),
            b.iter().map(|y| y * y).sum(),
        ]
    };
    let (r, c) = (real.potential_of(0), complex.potential_of(0));
    let mut sums = pairs(r.re, c.re);
    if let (Some(ri), Some(ci)) = (r.im, c.im) {
        let [d, n] = pairs(ri, ci);
        sums = [sums[0] + d, sums[1] + n];
    } else if let Some(ci) = c.im {
        sums[0] += ci.iter().map(|y| y * y).sum::<f64>();
    }
    let [d, n] = sums.map(|s| global_sum(s, comm));
    let phi = (d / n).sqrt();
    let grad = match (real.gradient_of(0), complex.gradient_of(0)) {
        (Some(r), Some(c)) => {
            let mut sums = pairs(r.re.as_flattened(), c.re.as_flattened());
            if let (Some(ri), Some(ci)) = (r.im, c.im) {
                let [d, n] = pairs(ri.as_flattened(), ci.as_flattened());
                sums = [sums[0] + d, sums[1] + n];
            } else if let Some(ci) = c.im {
                sums[0] += ci.as_flattened().iter().map(|y| y * y).sum::<f64>();
            }
            let [d, n] = sums.map(|s| global_sum(s, comm));
            (d / n).sqrt()
        }
        _ => 0.0,
    };
    (phi, grad)
}

/// The library's defaults with dipoles (the builder with the domain alone: Auto, the near rules,
/// pruning on Yukawa and complex k, the form where the time rule takes it) on `scenario`, against
/// the direct sum within `bound`, for each source type with dipoles.
pub fn check_dipole_defaults(scenario: &Scenario, bound: f64, comm: &SimpleCommunicator) {
    let inputs = DipoleInputs::new(scenario, comm);
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
    for sources in DIPOLE_TYPES {
        let what = format!("{}, {sources}, the defaults", scenario.name);
        let (_, output) = run_sources(&defaults, &inputs, (scenario.charges, sources), comm);
        let errors = dipole_errors(scenario, &inputs, sources, &output, comm);
        assert_errors(&what, errors, bound, comm);
    }
}

/// The exponential M2L with the leaf operators at the levels' translation degrees
/// (`PlaneWaveRaise::M2l`: P2M, P2L, M2P and L2P below the level's degree, Helmholtz CH6.1h) with
/// dipoles on `scenario` (a tolerance below 10⁻⁶, so that the levels with waves are raised),
/// against the direct sum within `bound`.
pub fn check_dipole_raise(scenario: &Scenario, bound: f64, comm: &SimpleCommunicator) {
    let inputs = DipoleInputs::new(scenario, comm);
    let raised = builder(scenario)
        .m2l(HelmholtzM2l::PlaneWave)
        .tune(|t| t.plane_wave_raise(PlaneWaveRaise::M2l));
    for sources in DIPOLE_TYPES {
        let what = format!("{}, {sources}, PlaneWaveRaise::M2l", scenario.name);
        let (fmm, output) = run_sources(&raised, &inputs, (scenario.charges, sources), comm);
        let errors = dipole_errors(scenario, &inputs, sources, &output, comm);
        assert_errors(&what, errors, bound, comm);
        let raised_levels = (0..fmm.nlevels())
            .filter(|&l| fmm.degrees()[l] > fmm.report().operator().translation_degree(l))
            .count();
        if comm.rank() == 0 {
            println!("{what}: {raised_levels} levels with leaf operators below the degree");
        }
        // The first-degree buffer of P2M and P2L ran on some level.
        assert!(
            everywhere(raised_levels > 0, comm),
            "{what}: no level ran its leaf operators below its degree"
        );
    }
}

/// The errors of dipoles, each on every rank alike (or, for one rank's input, on that rank and
/// `OtherRank` elsewhere): `evaluate` on an FMM of dipoles; `evaluate_sources` with charges only,
/// with real moments on the complex path, with a moment missing on one rank; dipoles with two
/// vectors at build.
pub fn check_dipole_errors(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = DipoleInputs::new(scenario, comm);
    let rank = comm.rank();
    let kind = scenario.charges;
    let (mut fmm, _) = run_sources(
        &builder(scenario),
        &inputs,
        (kind, SourceType::Dipoles),
        comm,
    );

    let charges = inputs.sources(kind, SourceType::Charges).charges.unwrap();
    let error = fmm.evaluate(&[charges]).err();
    assert!(
        matches!(
            error,
            Some(HelmholtzFmmError::Charges(DensityError::SourceType {
                expected: SourceType::Dipoles,
                actual: Some(SourceType::Charges),
            }))
        ),
        "rank {rank}: evaluate on dipoles: {error:?}"
    );
    let both = inputs.sources(kind, SourceType::ChargesAndDipoles);
    let error = fmm.evaluate_sources(&both).err();
    assert!(
        matches!(
            error,
            Some(HelmholtzFmmError::Charges(DensityError::SourceType { .. }))
        ),
        "rank {rank}: charges and dipoles on dipoles: {error:?}"
    );
    let only_charges = inputs.sources(kind, SourceType::Charges);
    let error = fmm.evaluate_sources(&only_charges).err();
    assert!(
        matches!(
            error,
            Some(HelmholtzFmmError::Charges(DensityError::SourceType {
                expected: SourceType::Dipoles,
                actual: Some(SourceType::Charges),
            }))
        ),
        "rank {rank}: charges alone on dipoles: {error:?}"
    );
    // Strengths missing on an FMM of charges and dipoles: the moments alone.
    let (mut both_fmm, _) = run_sources(
        &builder(scenario),
        &inputs,
        (kind, SourceType::ChargesAndDipoles),
        comm,
    );
    let dipoles_only = inputs.sources(kind, SourceType::Dipoles);
    let error = both_fmm.evaluate_sources(&dipoles_only).err();
    assert!(
        matches!(
            error,
            Some(HelmholtzFmmError::Charges(DensityError::SourceType {
                expected: SourceType::ChargesAndDipoles,
                actual: Some(SourceType::Dipoles),
            }))
        ),
        "rank {rank}: dipoles alone on charges and dipoles: {error:?}"
    );
    if kind == ChargeKind::Complex {
        let real = HelmholtzSources::dipoles(Dipoles::Real(&inputs.moments.0));
        let error = fmm.evaluate_sources(&real).err();
        assert!(
            matches!(
                error,
                Some(HelmholtzFmmError::Charges(DensityError::DipoleKind))
            ),
            "rank {rank}: real moments on the complex path: {error:?}"
        );
    }
    // A moment missing on the last rank: `Charges` there, `OtherRank` elsewhere.
    let last = rank == comm.size() - 1;
    let n = inputs.moments.0.len();
    let short = if last { n.saturating_sub(1) } else { n };
    let (re, im) = (&inputs.moments.0[..short], &inputs.moments.1[..short]);
    let dipoles = match kind {
        ChargeKind::Real => Dipoles::Real(re),
        ChargeKind::Complex => Dipoles::Complex { re, im },
    };
    let error = fmm
        .evaluate_sources(&HelmholtzSources::dipoles(dipoles))
        .err();
    let ok = if n == 0 && last {
        // Nothing to shorten on an empty last rank: no error anywhere.
        error.is_none()
    } else if last {
        matches!(
            error,
            Some(HelmholtzFmmError::Charges(
                DensityError::DipoleLength { .. }
            ))
        )
    } else {
        matches!(error, Some(HelmholtzFmmError::OtherRank))
    };
    assert!(
        ok,
        "rank {rank}: a moment missing on the last rank: {error:?}"
    );

    let error = builder(scenario)
        .sources(SourceType::Dipoles)
        .vectors(2)
        .build::<f64, _>(&inputs.inputs.sources, &inputs.inputs.targets, comm)
        .err();
    assert!(
        matches!(
            error,
            Some(HelmholtzFmmError::Build(FmmError::InvalidSettings(
                SettingsError::SourcesWithVectors { .. }
            )))
        ),
        "rank {rank}: dipoles with two vectors: {error:?}"
    );
    if rank == 0 {
        println!("{}: the dipoles' errors", scenario.name);
    }
}
