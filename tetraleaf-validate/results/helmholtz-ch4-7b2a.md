# Helmholtz CH4.7b2a: the form choice on the build, opt-in

Record `docs/helmholtz/tasks/CH4.7b2a.md`. Branch `tbetcke/h-ch4-7b2a`, 2026-12-17. Machines:
- Kathleen (Xeon Gold 6248; job 693574, first run, superseded; job 693575, after the fix);
- locust (Neoverse-V2): NEON_PENDING.

## Summary

- **The rule.** `FormChoice::Build { evaluations: n }` (a `HelmholtzTuning` setting; `Rules`, today's choice, the default)
  moves a level with V pairs to RCR at its degree where
  λ × RCR's M2L tables' build + n × RCR's evaluation is below the same for the form the rules give it:
  - the builds are `TableBuildCosts`' (CH4.7b1b);
  - the evaluations are the cost model's (`HelmholtzCosts`, on the level's agreed V pairs and boxes);
  - λ is a load factor per class: x86 1.37, NEON 1.05, the medians of CH4.7b1b's FMM builds over the one-thread model.

  A moved level is bit for bit `M2lOverride::Rcr` there (the test). Auto only, real and complex k only. No default
  changes.
- **The flagged small trees.** At one evaluation the rule moves Batched's levels to RCR. Kathleen, one launch each:
  - W3 at kD = 10, 10⁻³ (1 × 40): build 27.7 → 5.4 ms (AVX-512), 25.6 → 6.3 ms (AVX2);
  - W4's sphere (4 × 10): 142 → 39 ms (AVX-512), 142 → 38 ms (AVX2);
  - the evaluations within a launch's spread;
  - the one-leaf W1, W2 at kD = 10 and W3 at 10⁻⁸ weigh no level (no V pair).
- **CH4.5's large cases.** It moves the diagonal form's levels 2–4 on W1 at kD = 100 and level 2 and the waves' level 4
  on W3 at kD = 100 to RCR. One launch reads W1's build 0.15 → 0.10 s and evaluation 0.11 → 0.15 s, W3's evaluation
  1.06–1.08× (AVX-512) and 1.04–1.05× (AVX2). Where the cost model's evaluations disagree with the time rule (CH4.7b1c), the
  rule follows the model. CH4.7b2b's campaign, with its no-loss guard on the large cases, reads the times; this task acts
  on none.
- **Errors.** On every case whose choice changes, φ and ∇φ (samples) stay within ε, equal to the rules' to two digits, on
  AVX-512 and AVX2. NEON: NEON_PENDING.
- **A fix found by the runs.** The rule's planned work first counted every waves level's quadrature, which put CH4.7b1a's
  40 ms back on W3 at kD = 10, 10⁻⁸ (47.8 ms against 6.7 ms). It now counts no waves on a level without V pairs: 6.6 ms
  against 6.6 ms. `check_wave_tables` holds it.
- **CH4.7b1c's misses at n = 1.** On the levels where the rule keeps the waves against a faster form, forcing the form
  everywhere costs more build plus one evaluation on most cases: 1.02–1.65× the rule's on 9 of 18 case–class pairs, within
  1 % on 7, below only on W3 at kD = 500, 10⁻⁸ (NEON 0.82×, AVX2 0.94×). The rule moves no level to the form, by design (§4).

## 1. Method

- `tools/helmholtz/ch4-7a-runs.sh form`: each of CH4.7a's flagged cases at its split, and CH4.5's large cases (W1, W3 at
  kD = 100, 10⁻⁶ at 4 × 10 and 1 × 40; locust 4 × 18 and 1 × 72), under `--form-choice rules` and `build`, one launch each.
  `helmholtz_accuracy --settings defaults --levels`, release, BLAS threads at 1.
- `tools/helmholtz/ch4-7b2a-tables.py moves` gives the table "Form choice" per case: each level weighed, its form's and
  RCR's modelled cost, which runs. `errors` gives the samples' φ and ∇φ under both settings against ε, the times and the
  checksums.
- The reading (the plan's): within ε where a choice changes. The times are printed, not read: CH4.7b2b's campaign (three
  launches per setting) reads them.

## 2. The levels moved (Kathleen; AVX-512 and AVX2 alike)

| case | level | form | form's cost s | RCR's cost s | runs |
| --- | ---: | --- | ---: | ---: | --- |
| W3, kD = 10, 10⁻³, 1 × 40 | 2 | Batched | 0.098 | 0.004 | RCR |
| W4 sphere, kD = 10, 10⁻³, 4 × 10 | 2, 3, 4 | Batched | 0.095, 0.141, 0.279 | 0.003, 0.015, 0.050 | RCR |
| W1, kD = 100, 10⁻⁶ | 2, 3, 4 | the form (share 1) | 0.692, 0.617, 0.581 | 0.300, 0.355, 0.273 | RCR |
| W3, kD = 100, 10⁻⁶ | 2 | the form | 0.714 | 0.365 | RCR |
| W3, kD = 100, 10⁻⁶ | 3 | the form | 1.099 | 1.526 | kept |
| W3, kD = 100, 10⁻⁶ | 4 | the waves (2,136 waves) | 7.93 | 5.60 | RCR |
| W3, kD = 100, 10⁻⁶ | 5 | the waves (1,599 waves) | 47.19 | 51.73 | kept |

- On Batched's levels the build decides: 0.06–0.25 s of matrices (× λ) against milliseconds of RCR's tables.
- On the large cases' levels it is the evaluation: the cost model prices RCR's pairs below the form's and the waves' there,
  against the time rule (`DiagonalCosts`), which CH4.7b1c found right on these levels within 1.05× (it took the form on W1's
  levels 2–4 and on W3's level 2). The cost model's M2L constants carry 4–44 % (CHA.7d3).

## 3. Errors and times (Kathleen, job 693575)

ERRORS_TABLE

## 4. The waves against the form at n = 1 (CH4.7b1c's misses)

The rule moves a form only to RCR. It never moves the waves to the form, whose tables cost more to build. CH4.7b1c's runs
give each setting's build plus one evaluation (medians of three launches). The `form` setting forces the form wherever a
class passes, not only on the missed level, so the comparison is per case:

| class | case | rules s | form forced s | form ÷ rules |
| --- | --- | ---: | ---: | ---: |
| AVX-512 | W3, kD = 500, 10⁻⁸ | 9.130 | 9.320 | 1.021 |
| AVX-512 | W1, kD = 200, 10⁻⁷ | 1.030 | 1.040 | 1.010 |
| AVX-512 | W1, kD = 500, 10⁻⁸ | 7.200 | 7.210 | 1.001 |
| AVX-512 | W2, kD = 250, 10⁻⁸ | 2.700 | 2.740 | 1.015 |
| AVX-512 | W2, kD = 500, 10⁻⁸ | 11.070 | 11.040 | 0.997 |
| AVX-512 | W3, kD = 200, 10⁻⁸ | 3.130 | 5.160 | 1.649 |
| AVX2 | W3, kD = 500, 10⁻⁸ | 9.810 | 9.170 | 0.935 |
| AVX2 | W1, kD = 200, 10⁻⁷ | 1.180 | 1.190 | 1.008 |
| AVX2 | W1, kD = 500, 10⁻⁸ | 8.700 | 8.700 | 1.000 |
| AVX2 | W2, kD = 250, 10⁻⁸ | 3.180 | 3.210 | 1.009 |
| AVX2 | W2, kD = 500, 10⁻⁸ | 13.030 | 13.030 | 1.000 |
| AVX2 | W3, kD = 200, 10⁻⁸ | 3.880 | 6.380 | 1.644 |
| NEON | W3, kD = 500, 10⁻⁸ | 4.760 | 3.910 | 0.821 |
| NEON | W1, kD = 200, 10⁻⁷ | 0.640 | 0.680 | 1.062 |
| NEON | W1, kD = 500, 10⁻⁸ | 3.640 | 4.480 | 1.231 |
| NEON | W2, kD = 250, 10⁻⁸ | 1.440 | 1.630 | 1.132 |
| NEON | W2, kD = 500, 10⁻⁸ | 5.990 | 6.720 | 1.122 |
| NEON | W3, kD = 200, 10⁻⁸ | 1.940 | 3.080 | 1.588 |

At one evaluation the form forced is no better (within 1 % or worse) on 16 of 18 case–class pairs. The two exceptions are W3 at kD = 500 on
NEON and AVX2, the case whose level-4 miss is the largest. CH4.7b2b's campaign reads those two cases under the rule.

## 5. Deviations

- λ was read from CH4.7b1b's FMM data, which the plan saw before stating the reading (the plan says so).
- The test "with n large no level flips" became "consistent and monotone in n": the cost model and the time rule disagree
  on the evaluation of some levels, where RCR wins at any n (record).
- The first Kathleen run (job 693574) found the waves counted on V-free levels. It was fixed and rerun (job 693575); both
  runs are kept.
- The `form` stage went into CH4.7a's runs script rather than a new one: the same cases, splits and gate.

## Reproduction

```sh
tools/helmholtz/ch4-7a-runs.sh <out>/avx512 form target/release/examples/helmholtz_accuracy            # Kathleen
P2P=avx2 tools/helmholtz/ch4-7a-runs.sh <out>/avx2 form target/release/examples/helmholtz_accuracy     # Kathleen
GATE=1 tools/helmholtz/ch4-7a-runs.sh <out>/neon form target/release/examples/helmholtz_accuracy      # locust
python3 tools/helmholtz/ch4-7b2a-tables.py moves|errors avx512=<out>/avx512/form avx2=… neon=…
```

Raw outputs: `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-7b2a/`.
