//! The empty-box rule's checks (Helmholtz CH4.0g; `FmmBuilder::empty_boxes`), run by
//! `evaluate_threaded` once per scenario and precision.

use super::*;

/// What [`Tally::empty_checks`] holds: the checks, the scenarios among them whose plan left
/// entries out, the V, W, X and M2M entries left out (summed over the ranks and the checks),
/// the device comparisons, and the seconds.
pub type EmptyTally = (usize, usize, [usize; 4], usize, f64);

/// The (scenario, value size) whose rule [`check_empty_boxes`] checked.
static EMPTY_SEEN: std::sync::Mutex<Vec<(&'static str, usize)>> = std::sync::Mutex::new(Vec::new());

/// The output's values as f64, potentials then gradients: compared with `==`, so −0 and +0
/// are equal.
fn values<T: RealScalar>(output: &Output<T>) -> Vec<f64> {
    let mut values: Vec<f64> = output.potential.iter().map(|&v| v.to_f64()).collect();
    if let Some(gradient) = &output.gradient {
        values.extend(gradient.as_flattened().iter().map(|&v| v.to_f64()));
    }
    values
}

/// The empty-box rule (Helmholtz CH4.0g; on by default since group G) on the scenario's builder,
/// once per scenario and precision (the first evaluation; `fmm` the scenario's FMM, for its leaf
/// size, and `_scenario_output` its output): the FMM with the rule and the FMM without it, each
/// named and at one thread. With the rule the output is the rule off's as values, −0 and +0
/// equal; two of its evaluations bit for bit; a second build at the most threads of `threads`,
/// overlapped, bit for bit; on several ranks the one-rank `Fmm` of the rule over the union bit
/// for bit (`check_one_rank`); the rule off leaves nothing out, and where the rule leaves nothing
/// out its plan is the rule off's. With the feature `gpu`, on each compiled device backend the
/// device FMM with the rule gives the device FMM without it as values. The closing line counts
/// the scenarios whose plan left entries out, so that the check is shown to reach the rule.
#[allow(
    clippy::too_many_arguments,
    reason = "the check's inputs, and the `Tally` it counts into (CHA.8)"
)]
pub fn check_empty_boxes<T: Stored + SimdScalar + Equivalence + Default>(
    builder: &FmmBuilder<T>,
    (sources, targets): (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    fmm: &Fmm<'_, T>,
    _scenario_output: &Output<T>,
    threads: &[usize],
    comm: &SimpleCommunicator,
    tally: &Tally,
) {
    let scenario = *SCENARIO.lock().unwrap();
    {
        let key = (scenario, size_of::<T>());
        let mut seen = EMPTY_SEEN.lock().unwrap();
        if seen.contains(&key) {
            return;
        }
        seen.push(key);
    }
    let start = std::time::Instant::now();
    let rank = comm.rank();
    // The scenario's tree: its leaf size named, since the default depends on the backend.
    let named = builder
        .clone()
        .max_points_per_leaf(fmm.max_points_per_leaf());
    let mut plain = built(
        named
            .clone()
            .empty_boxes(false)
            .threads(1)
            .build(sources, targets, comm),
        comm,
    )
    .expect("the FMM without the empty-box rule builds");
    let off = &plain
        .evaluate(charges)
        .expect("the FMM without the empty-box rule evaluates");
    assert_eq!(
        plain.plan().empty_boxes(),
        Default::default(),
        "{scenario}: the rule off leaves nothing out"
    );
    let rule = named.empty_boxes(true);
    let mut on = built(rule.clone().threads(1).build(sources, targets, comm), comm)
        .expect("the FMM with the empty-box rule builds");
    let output = on.evaluate(charges).expect("the FMM evaluates");
    let bits = output_bits(&output);
    assert!(
        output_bits(&on.evaluate(charges).expect("the FMM evaluates")) == bits,
        "rank {rank}: {scenario}: the empty-box rule, two evaluations"
    );
    assert!(
        values(&output) == values(off),
        "rank {rank}: {scenario}: the empty-box rule changes the output's values"
    );
    let most = threads.iter().copied().max().unwrap_or(1);
    let mut threaded = built(
        rule.clone()
            .threads(most)
            .overlap(true)
            .build(sources, targets, comm),
        comm,
    )
    .expect("the FMM with the empty-box rule builds");
    assert!(
        output_bits(&threaded.evaluate(charges).expect("the FMM evaluates")) == bits,
        "rank {rank}: {scenario}: the empty-box rule at {most} threads, overlapped"
    );
    check_one_rank(
        "empty-box rule",
        &rule.clone().strategy(on.strategy()),
        (sources, targets),
        charges,
        &output,
        comm,
        tally,
    );
    let left = on.plan().empty_boxes();
    let local = [
        left.v_without_targets + left.v_without_sources,
        left.w_without_targets + left.w_without_sources,
        left.x_without_targets,
        left.m2m_without_sources,
    ];
    let summed = local.map(|n| global_sum(n, comm));
    // Where the rule leaves nothing out on any rank, its plan is the rule off's (built once on
    // the box index instead of twice): every row, index and count.
    if summed == [0; 4] {
        assert!(
            on.plan() == plain.plan(),
            "rank {rank}: {scenario}: nothing left out, but the plan differs from the rule off's"
        );
    }
    #[cfg_attr(
        not(feature = "gpu"),
        allow(unused_mut, reason = "counted on the device backends")
    )]
    let mut devices = 0;
    #[cfg(feature = "gpu")]
    for backend in device_backends() {
        let device = |rule: bool| {
            let mut fmm = built(
                builder
                    .clone()
                    .max_points_per_leaf(fmm.max_points_per_leaf())
                    .threads(1)
                    .backend(backend)
                    .empty_boxes(rule)
                    .build(sources, targets, comm),
                comm,
            )
            .expect("the device FMM builds");
            fmm.evaluate(charges).expect("the device FMM evaluates")
        };
        assert!(
            values(&device(true)) == values(&device(false)),
            "rank {rank}: {scenario}: the empty-box rule changes the device output's values on \
             {backend:?}"
        );
        devices += 1;
    }
    let mut checks = tally.empty_checks.lock().unwrap();
    checks.0 += 1;
    checks.1 += usize::from(summed.iter().any(|&n| n > 0));
    for (total, n) in checks.2.iter_mut().zip(summed) {
        *total += n;
    }
    checks.3 += devices;
    checks.4 += start.elapsed().as_secs_f64();
}
