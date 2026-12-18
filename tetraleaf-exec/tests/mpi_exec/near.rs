//! The near rule's checks (Phase 6 T12), run by `evaluate_threaded` once per scenario and
//! precision.

use super::*;

/// The near rule's checks (Phase 6 T12, C6.9), for the closing line: per rule of
/// [`NEAR_RULES`] the checks and the W and X pairs between leaves and those converted,
/// summed over the ranks and the checks, and per precision (f32, f64) the largest ratio of
/// an error against the direct sum with the rule to the error without it (φ and ∇φ); and
/// the seconds the checks took.
pub static NEAR_CHECKS: std::sync::Mutex<NearTally> =
    std::sync::Mutex::new(([(0, [0; 4], [0.0; 2]); 2], 0.0));

/// What [`NEAR_CHECKS`] holds: per rule (checks, [W pairs, converted, X pairs,
/// converted], the largest error ratios (f32, f64)), and the seconds.
type NearTally = ([(usize, [usize; 4], [f64; 2]); 2], f64);

/// The bound of [`check_near_rule`] on an error against the direct sum with the near rule,
/// relative to the error without it. A converted pair loses its truncation error, but
/// where the truncation errors of different pairs cancel the sum can grow: on the
/// work-weighted cut's tree (3,000 points, `Rotation`, one rank) the φ error grows by 2.1 %
/// at p = 5 with the cost model's crossovers and by 1.2 % at p = 5 and 0.6 % at p = 16 with
/// every pair converted, and on the strongly graded tree by 1.5 % at p = 8 with crossovers
/// 12 and 6, while elsewhere it falls; the change from the rule off is about a tenth of the
/// error and falls with p as the error does. So not requirement 1's 0.1 %: the form of
/// C6.5's budget, 1.1 times (tetraleaf-validate/results/phase6-near.md).
const NEAR_ERROR_BOUND: f64 = 1.1;

/// The rules of [`check_near_rule`]: the cost model's crossovers, and crossovers within
/// the leaf sizes of the scenarios (at most 64 points), which convert some pairs and keep
/// others.
pub const NEAR_RULES: [NearRuleChoice; 2] = [
    NearRuleChoice::CostModel,
    NearRuleChoice::Crossovers { w: 12.0, x: 6.0 },
];

/// The (scenario, value size) whose near rule [`check_near_rule`] checked.
static NEAR_SEEN: std::sync::Mutex<Vec<(&'static str, usize)>> = std::sync::Mutex::new(Vec::new());

/// The near rule (Phase 6 T12, C6.9; docs/design/optimisation.md §8a) where the tree of
/// `fmm`, the scenario's FMM at one thread with output `off` (the rule off, or since Phase
/// 6 T11 the default rule of the cost model, against the rule-off FMM built here), has W
/// or X lists on some rank, once per scenario and precision (the first such evaluation; a
/// build in debug mode costs more than the evaluation), in f32 with the cost model's rule
/// only. The rules of [`NEAR_RULES`], each
/// against the direct sum over every rank's sources at this rank's targets, φ and ∇φ
/// (relative L2 over all ranks): within [`NEAR_ERROR_BOUND`] of the rule-off error (P2P
/// is exact, so the error falls but where the pairs' truncation errors cancel), and
/// differing from the rule-off output by at most the rule-off error; two evaluations bit
/// for bit; for the cost model's rule a second build at the most threads of `threads`,
/// overlapped, bit for bit; on several ranks the
/// one-rank `Fmm` of the same rule over the union bit for bit (`check_one_rank`); the
/// report (the choice, the crossovers of the cost model). The rule of the cost model is
/// the default since Phase 6 T11, so every other check of the scenario runs it.
pub fn check_near_rule<T: Stored + SimdScalar + Equivalence + Default>(
    builder: &FmmBuilder<T>,
    (sources, targets): (&[[f64; 3]], &[[f64; 3]]),
    charges: &[T],
    fmm: &Fmm<'_, T>,
    off: &Output<T>,
    threads: &[usize],
    comm: &SimpleCommunicator,
) {
    let scenario = *SCENARIO.lock().unwrap();
    {
        let key = (scenario, size_of::<T>());
        let mut seen = NEAR_SEEN.lock().unwrap();
        if seen.contains(&key) {
            return;
        }
        let sizes = fmm.list_sizes();
        if global_sum(sizes.w + sizes.x, comm) == 0 {
            return;
        }
        seen.push(key);
    }
    let start = std::time::Instant::now();
    let rank = comm.rank();
    let what = |choice: NearRuleChoice| format!("{scenario}, near rule {choice}");
    // The direct sum at this rank's targets over every rank's sources.
    let (all_sources, _) = union_points(sources, comm);
    let (all_charges, _) = union(charges, comm);
    let all_charges: Vec<f64> = all_charges.iter().map(|&q| RealScalar::to_f64(q)).collect();
    let (phi, grad) = exact(&all_sources, &all_charges, targets);
    let errors = |output: &Output<T>| -> [f64; 2] {
        [
            relative_l2(&output.potential, &phi, comm),
            output
                .gradient
                .as_ref()
                .map_or(0.0, |g| relative_l2_vectors(g, &grad, comm)),
        ]
    };
    // Since Phase 6 T11 the scenario runs the rule of the cost model by default: then the
    // FMM with the rule off is built here, at one thread, as the reference.
    let scenario_output = off;
    let off_build;
    let off = if fmm.near_rule().choice == NearRuleChoice::Off {
        off
    } else {
        let mut plain = built(
            builder
                .clone()
                .near_rule(NearRuleChoice::Off)
                .threads(1)
                .build(sources, targets, comm),
            comm,
        )
        .expect("the FMM without the near rule builds");
        off_build = plain
            .evaluate(charges)
            .expect("the FMM without the near rule evaluates");
        &off_build
    };
    let without = errors(off);
    let most = threads.iter().copied().max().unwrap_or(1);
    let precision = usize::from(size_of::<T>() == 8);
    // In f32 the cost model's rule only.
    let rules = if precision == 1 { 2 } else { 1 };
    for (r, choice) in NEAR_RULES.into_iter().enumerate().take(rules) {
        let rule = builder.clone().near_rule(choice);
        // The scenario's own rule (since Phase 6 T11 the cost model's, the default): its
        // output and report, whose threads, overlap and one-rank reference the scenario's
        // own checks covered.
        let own = fmm.near_rule().choice == choice;
        let on_build;
        let output_build;
        let (report, cost_model, strategy, output) = if own {
            (
                fmm.near_rule(),
                fmm.cost_model(),
                fmm.strategy(),
                scenario_output,
            )
        } else {
            let mut on = built(rule.clone().threads(1).build(sources, targets, comm), comm)
                .expect("the FMM with the near rule builds");
            output_build = on.evaluate(charges).expect("the FMM evaluates");
            let bits = output_bits(&output_build);
            let again = on.evaluate(charges).expect("the FMM evaluates");
            assert!(
                output_bits(&again) == bits,
                "{}: two evaluations",
                what(choice)
            );
            on_build = on;
            (
                on_build.near_rule(),
                on_build.cost_model(),
                on_build.strategy(),
                &output_build,
            )
        };
        let bits = output_bits(output);
        assert_eq!(report.choice, choice, "{}", what(choice));
        assert_eq!(
            report.crossovers,
            choice.crossovers(&cost_model),
            "{}",
            what(choice)
        );
        let with = errors(output);
        // The change from the rule off is the truncation error the converted pairs had,
        // within the error without the rule; a wrong pair would change the output by O(1).
        let change = [
            difference(&output.potential, &off.potential, comm),
            match (&output.gradient, &off.gradient) {
                (Some(a), Some(b)) => difference(a.as_flattened(), b.as_flattened(), comm),
                _ => 0.0,
            },
        ];
        // (No target on any rank leaves no error to compare.)
        for k in (0..2).filter(|&k| without[k].is_finite()) {
            assert!(
                with[k] <= without[k] * NEAR_ERROR_BOUND && change[k] <= without[k],
                "rank {rank}: {}: error {:.3e} against {:.3e} without the rule, a change of \
                 {:.3e} ({})",
                what(choice),
                with[k],
                without[k],
                change[k],
                ["φ", "∇φ"][k]
            );
        }
        // The cost model's rule, the one for runs: a second build at the most threads,
        // overlapped (the scenario's own checks did it where it runs that rule).
        if choice == NearRuleChoice::CostModel && !own {
            let mut threaded = built(
                rule.clone()
                    .threads(most)
                    .overlap(true)
                    .build(sources, targets, comm),
                comm,
            )
            .expect("the FMM with the near rule builds");
            let output_threaded = threaded.evaluate(charges).expect("the FMM evaluates");
            assert!(
                output_bits(&output_threaded) == bits,
                "rank {rank}: {}: a second build at {most} threads, overlapped",
                what(choice)
            );
        }
        if !own {
            check_one_rank(
                &what(choice),
                &rule.clone().strategy(strategy),
                (sources, targets),
                charges,
                output,
                comm,
            );
        }
        let pairs = report.pairs;
        let local = [
            pairs.w_leaf_pairs,
            pairs.w_converted,
            pairs.x_leaf_pairs,
            pairs.x_converted,
        ];
        let mut total = [0usize; 4];
        comm.all_reduce_into(&local[..], &mut total[..], SystemOperation::sum());
        let mut checks = NEAR_CHECKS.lock().unwrap();
        checks.0[r].0 += 1;
        for (sum, count) in checks.0[r].1.iter_mut().zip(total) {
            *sum += count;
        }
        for k in 0..2 {
            if without[k] > 0.0 && without[k].is_finite() {
                checks.0[r].2[precision] = checks.0[r].2[precision].max(with[k] / without[k]);
            }
        }
    }
    NEAR_CHECKS.lock().unwrap().1 += start.elapsed().as_secs_f64();
}
