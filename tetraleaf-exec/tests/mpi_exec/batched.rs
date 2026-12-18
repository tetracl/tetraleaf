//! The batched M2L's checks (Phase 6 T2), run by `evaluate_threaded`.

use super::*;

/// The batched M2L's checks (Phase 6 T2, C6.6), for the closing line: the evaluations
/// bit for bit `Dense`, the fused evaluations within the bound, and the largest relative
/// L2 difference of a fused evaluation from `Dense` in f32 and f64.
pub static BATCHED_CHECKS: std::sync::Mutex<(usize, usize, [f64; 2])> =
    std::sync::Mutex::new((0, 0, [0.0; 2]));

/// The (scenario, value size, gradients, p) whose batched M2L [`check_batched`] ran.
type BatchedKey = (&'static str, usize, bool, usize);

/// The keys [`check_batched`] has seen.
static BATCHED_SEEN: std::sync::Mutex<Vec<BatchedKey>> = std::sync::Mutex::new(Vec::new());

/// The batched M2L (Phase 6 T2, C6.6; docs/design/optimisation.md §2.3) where `fmm`, at
/// one thread with output `dense` (its bits `reference`), resolved `Dense` (or, since
/// Phase 6 T11, where it resolved `Batched`, `Auto`'s choice at low p, against `Dense`
/// named and built here at one thread): the same
/// settings with `M2lStrategy::Batched` give `reference` bit for bit, serially
/// (`Fmm::set_serial`), once per scenario, precision, p and output kind (its other
/// evaluations repeat a tree with another P2P kernel, threads or overlap, which reach M2L
/// with the same inputs, or another tree of the same kind; a build in debug mode costs
/// more than the evaluation).
/// Once per scenario and precision (the first such evaluation) the same build also runs
/// at the most threads of `threads` (bit for bit), and in the fused mode
/// (`Fmm::set_m2l_mul_add` with `MulAdd::Fused`) serially within the bound of requirement
/// 1 of docs/phase6/README.md (relative L2 1e-12 in f64, 1e-5 in f32, over every rank's
/// φ and ∇φ) and at those threads with the same bits; on several ranks the fused output
/// is bit for bit the one-rank fused `Fmm` over the union (rank-count invariance). Nothing
/// under another strategy.
pub fn check_batched<'o, T: Stored + SimdScalar + Equivalence + Default>(
    builder: &FmmBuilder<T>,
    points: (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    fmm: &mut Fmm<'o, T>,
    (dense, reference): (&Output<T>, &[u64]),
    threads: &[usize],
    comm: &'o SimpleCommunicator,
) {
    if !matches!(fmm.strategy(), M2lStrategy::Dense | M2lStrategy::Batched) {
        return;
    }
    // The scenario's near pairs for every build here (Phase 6 T11: the near rule is on by
    // default, its crossovers from each strategy's cost model).
    let builder = &builder.clone().near_rule(near_as(fmm));
    let (sources, targets) = points;
    let scenario = *SCENARIO.lock().unwrap();
    let (full, any) = {
        let mut seen = BATCHED_SEEN.lock().unwrap();
        let full = !seen
            .iter()
            .any(|(s, bytes, ..)| *s == scenario && *bytes == size_of::<T>());
        let key = (
            scenario,
            size_of::<T>(),
            fmm.gradients(),
            fmm.operator().p(),
        );
        let any = !seen.contains(&key);
        if any {
            seen.push(key);
        }
        (full, any)
    };
    if !any {
        return;
    }
    // Where the scenario resolved `Batched` (`Auto`'s choice at f64 p ≤ 6 and f32 p ≤ 7
    // since Phase 6 T11), `Dense` named at one thread is the reference.
    let dense_build;
    let dense_bits;
    let (dense, reference) = if fmm.strategy() == M2lStrategy::Batched {
        let mut named = built(
            builder
                .clone()
                .strategy(M2lStrategy::Dense)
                .threads(1)
                .build(sources, targets, comm),
            comm,
        )
        .expect("the dense FMM builds");
        dense_build = named.evaluate(charges).expect("the dense FMM evaluates");
        dense_bits = output_bits(&dense_build);
        (&dense_build, &dense_bits[..])
    } else {
        (dense, reference)
    };
    // Separate named: the default is fused from p = 6 (Phase 6 T11).
    let batched = builder
        .clone()
        .strategy(M2lStrategy::Batched)
        .m2l_mul_add(MulAdd::Separate);
    // Where the scenario resolved `Batched` its own FMM (one thread) is switched between
    // the modes (`Fmm::set_m2l_mul_add`) and restored at the end; its threads are the
    // scenario's own checks. Otherwise a build at the most threads.
    let reused = fmm.strategy() == M2lStrategy::Batched;
    let restore = fmm.threading().m2l_kernel.map(|(_, mode)| mode);
    let mut own;
    let (fmm, most) = if reused {
        fmm.set_m2l_mul_add(MulAdd::Separate);
        (fmm, 1)
    } else {
        let most = if full {
            threads.iter().copied().max().unwrap_or(1)
        } else {
            1
        };
        own = built(
            batched.clone().threads(most).build(sources, targets, comm),
            comm,
        )
        .expect("the batched FMM builds");
        (&mut own, most)
    };
    assert_eq!(fmm.strategy(), M2lStrategy::Batched);
    let p2p = match fmm.p2p_kernel() {
        P2pChoice::Isa(isa) => isa,
        _ => Isa::Scalar,
    };
    assert_eq!(
        fmm.threading().m2l_kernel,
        Some((p2p, MulAdd::Separate)),
        "the column kernel runs on the P2P ISA, separate as named"
    );
    // Every rank evaluates alike, so every comparison is agreed by a sum over the ranks.
    let evaluate = |fmm: &mut Fmm<'_, T>, serial: bool| {
        fmm.set_serial(serial);
        let output = fmm.evaluate(charges).expect("the batched FMM evaluates");
        (output_bits(&output), output)
    };
    let differing =
        |a: &[u64], b: &[u64]| global_sum(a.iter().zip(b).filter(|(x, y)| x != y).count(), comm);
    let mut separate = 0;
    for serial in [true, false].into_iter().take(if most > 1 { 2 } else { 1 }) {
        let (bits, _) = evaluate(fmm, serial);
        let n = if serial { 1 } else { most };
        assert_eq!(
            differing(&bits, reference),
            0,
            "rank {}: Batched at {n} thread(s): values differ from Dense",
            comm.rank()
        );
        separate += 1;
    }
    let mut checks = BATCHED_CHECKS.lock().unwrap();
    checks.0 += separate;
    if !full {
        if let (true, Some(mode)) = (reused, restore) {
            fmm.set_m2l_mul_add(mode);
        }
        return;
    }
    fmm.set_m2l_mul_add(MulAdd::Fused);
    assert_eq!(fmm.threading().m2l_kernel, Some((p2p, MulAdd::Fused)));
    let (fused_bits, fused) = evaluate(fmm, true);
    let mut worst = difference(&fused.potential, &dense.potential, comm);
    if let (Some(a), Some(b)) = (&fused.gradient, &dense.gradient) {
        worst = worst.max(difference(a.as_flattened(), b.as_flattened(), comm));
    }
    let bound = if size_of::<T>() == 8 { 1e-12 } else { 1e-5 };
    assert!(
        worst <= bound,
        "the fused batched M2L differs from Dense by {worst:e} > {bound:e}"
    );
    checks.1 += 1;
    if most > 1 {
        let (bits, _) = evaluate(fmm, false);
        assert_eq!(
            differing(&bits, &fused_bits),
            0,
            "rank {}: the fused batched M2L at {most} threads differs from one thread",
            comm.rank()
        );
        checks.1 += 1;
    }
    let precision = usize::from(size_of::<T>() == 8);
    checks.2[precision] = checks.2[precision].max(worst);
    drop(checks);
    if let (true, Some(mode)) = (reused, restore) {
        fmm.set_m2l_mul_add(mode);
    }
    check_one_rank(
        "host, fused batched M2L",
        &batched.m2l_mul_add(MulAdd::Fused),
        (sources, targets),
        charges,
        &fused,
        comm,
    );
}
