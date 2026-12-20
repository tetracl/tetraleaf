# NEON leaf size for one solve and repeated evaluations

Keep the [current default](../../tetraleaf-exec/src/helmholtz/fmm.rs)
and the explicit `max_points_per_leaf` override. A single kD threshold
would give conflicting advice even at the same tolerance. For example,
at kD = 250 and ε = 10⁻⁶, 256 wins one solve on W1 and 128 wins on W2
at both layouts. The builder also has to make the same choice across
rank counts. No tree selection or fitted price changes here.

## What to choose

- For one evaluation on W1 at kD = 250, 500 or 1000 and ε = 10⁻⁶, set
  256. At 1 × 72 switch to 128 for at least 3, 4 or 5 evaluations,
  respectively. At 4 × 18 switch at 2 in all three cases.
- On W2 at the same tolerance use 128 at 250. At 500 and 1000 use 256
  for one evaluation at 1 × 72 and 128 from the second evaluation.
  At 4 × 18 the one-solve advantage of 128 is under 1% in both cases
  and the ranges overlap. Use 128 for reuse.
- In [group C §10](helmholtz-group-c.md), 256 won all 12 one-solve
  comparisons. Here it wins 8. At 128 the evaluation still costs less
  in all 12, but the extra build cost is smaller. For example, at W2
  kD = 250, 1 × 72, it fell from 285 to 32 ms. The new evaluation saves
  65 ms, enough to pay for that build on the first call. This comparison
  spans multiple changes and does not isolate their effects.
- On the [CH4.0d3 matrix](helmholtz-ch4-0d3.md), 256 wins 8, 10 and
  13 of 17 one-solve comparisons at 10⁻³, 10⁻⁶ and 10⁻⁸ respectively.
  The geometric means of 256 / 128 in that order are 0.690, 0.690,
  0.701 for the build, 1.454, 1.247, 0.945 for evaluation and 0.957,
  0.905, 0.829 for their sum. As in CH4.0d3, the two coarser tolerances
  trade a shorter build for a longer evaluation on average. The sphere
  and Plummer cases favor opposite sizes for one solve at every matching
  kD and tolerance. Use the individual rows for these distributions.
  The original report excluded short cases from its geometric means
  and compared several near rules. These means cover every A8 case
  in the matrix with current defaults.

## Calibrations affected by a change

On NEON, 128 is the refinement target for named degrees and ε ≥ 10⁻⁷.
Tighter tolerances already select 256. The width cap can force additional
refinement. These are the dependencies to revisit before adopting a new
rule for the coarser tolerances.

- **Near work.** The [V](helmholtz-ch4-0d2.md) and [W/X](helmholtz-ch4-0d3.md)
  comparisons use point counts and the degrees of the leaves. The W/X fit
  used 64 and 256. The joint sweep selected 128. The [width sweep](helmholtz-ch4-3e.md)
  then used 128 on the coarser NEON trees. Recheck conversion rates,
  the width factor of four (`DEFAULT_C_LEAF`) and the accuracy of the resulting trees.
- **Translations.** [CH4.3b1 §6](helmholtz-ch4-3b1.md) shows how 128 adds a
  level. Recheck the Batched crossover, the waves versus diagonal time
  rule and its residual RCR work. The [A4 fit](helmholtz-ch4-7d.md) used
  128 at 10⁻⁷ and 256 at 10⁻⁸. Replay both when changing tree selection.
- **Partition and cache costs.** [CHA.7d3](helmholtz-cha-7d3.md) fitted the
  NEON work model on W1 at 10⁻⁶ and 72 × 1. [Group C §7](helmholtz-group-c.md)
  refitted the diagonal cache term. Different box counts change the work
  mix and can move a level across the cache threshold.
- **Build and thread choices.** Recheck the [table model](helmholtz-ch4-7b1b.md)
  against FMM builds, its [load factor](helmholtz-ch4-7b2a.md) and group C
  §8's one-evaluation matrix choice. The isolated table units depend on
  degree and class. Their application depends on which levels occur.
  [Pool sizing](helmholtz-ch4-7a.md) uses 256 points per thread on NEON.
  The [work cap](helmholtz-ch4-7b2d1.md) is off. Both decisions used small
  default trees, including cases at 128.
- **Yukawa and dipoles.** The [Yukawa V and W/X fits](helmholtz-ch2-1d3c1.md)
  included the NEON default at 10⁻³ and 10⁻⁶ alongside 64-point leaves.
  The [Yukawa work model](helmholtz-group-d.md) in §8 and the [dipole
  prices](helmholtz-ch9-0c2b.md) for both kernels used the default at
  10⁻⁶. Points per leaf affect the dipole-to-charge P2M cost ratio.
- **CUDA inheritance.** The [machine table](../../tetraleaf-exec/src/helmholtz/machine.rs)
  copies all NEON constants into CUDA. Separate the host and device
  leaf targets before changing the NEON entry to preserve CUDA behavior.

## Method

The [first set](helmholtz-group-c.md) repeats §10 at ε = 10⁻⁶ with three
fresh launches per size in order A B B A A B (A = 128, B = 256). Each
launch times one evaluation. The [second set](helmholtz-ch4-0d3.md)
uses all 17 matrix cases at each tolerance, including short runs. It
uses A B B A with a fresh process per setting and times evaluation two
after a warm-up, as in the original matrix. Compare within each row.
The two sets use different evaluation protocols and point distributions.

Both use the release host harness at `abe5acc6`, f64, complex random
charges, gradients and library defaults with only the leaf target set
explicitly. Each rank has one BLAS thread and a pool capped by the
library. Layouts give the requested threads. Ranks bind to disjoint
cores on one 72-core Neoverse-V2 GH200. The pre-run one-minute load
samples were 1.88, 0.76 and 0.28.

Use the separate medians of the slowest rank's build and evaluation
seconds from the Build table. It prints microseconds below 0.1 s and
milliseconds otherwise. [A8](m1/A8) stores the case, winner, then build
and evaluation for 128 followed by the same pair for 256 in microseconds.
This preserves half-microseconds from averaging two launches. A dagger
marks overlap between the observed ranges of the two launch totals.
Small differences and late crossovers are sensitive to noise and rounding.

For each size use B + nE with one build B and n evaluations at cost E.
Choose the lower total at n = 1, taking 128 on ties. If that winner
evaluates more slowly, the other size first wins strictly at
⌊(B_other − B_winner) / (E_winner − E_other)⌋ + 1. A dash means it
never wins strictly. These are projections at constant evaluation cost.

During the campaign the sampled one-minute load peaked at 56.71 and
ended at 37.75. Process and GPU samples every 20 seconds showed no
competing build or run. The idle GPU reported 345 MHz for SM and
2619 MHz for memory before timing. The clocks were unlocked.

Across 276 launches the maximum sampled direct-sum relative ℓ₂ errors
were 0.153 ε for potential and 0.333 ε for gradient. At each fixed leaf
target the output checksums matched across repeats and, where measured,
both layouts. The harness reported each requested override.

## Measurements

| Case | Build / eval 128 (ms) | Build / eval 256 (ms) | Winner | Switch at n |
| --- | ---: | ---: | ---: | ---: |
| w1-250-1e-6-1x72 | 320 / 236 | 254 / 263 | 256 | 3 |
| w1-250-1e-6-4x18 | 228 / 233 | 179 / 265 | 256 | 2 |
| w1-500-1e-6-1x72 | 1109 / 1074 | 799 / 1177 | 256 | 4 |
| w1-500-1e-6-4x18 | 761 / 1011 | 567 / 1161 | 256 | 2 |
| w1-1000-1e-6-1x72 | 4586 / 5096 | 3372 / 5399 | 256 | 5 |
| w1-1000-1e-6-4x18 | 3164 / 5014 | 2349 / 5436 | 256 | 2 |
| w2-250-1e-6-1x72 | 403 / 335 | 371 / 400 | 128 | – |
| w2-250-1e-6-4x18 | 285 / 327 | 245 / 399 | 128 | – |
| w2-500-1e-6-1x72 | 1532 / 1469 | 1178 / 1649 | 256 | 2 |
| w2-500-1e-6-4x18 | 940 / 1380 | 730 / 1609 | 128† | – |
| w2-1000-1e-6-1x72 | 6283 / 6600 | 5091 / 7266 | 256 | 2 |
| w2-1000-1e-6-4x18 | 3744 / 6462 | 2957 / 7274 | 128† | – |
| w1-10-1e-3-1x72 | 1.1945 / 1.9605 | 1.0425 / 1.955 | 256† | – |
| w1-10-1e-6-1x72 | 1.028 / 1.968 | 1.0325 / 1.95 | 256† | – |
| w1-10-1e-8-1x72 | 1.0475 / 1.9365 | 1.058 / 1.955 | 128† | – |
| w1-30-1e-3-1x72 | 13.3835 / 3.369 | 9.4745 / 4.908 | 256 | 3 |
| w1-30-1e-6-1x72 | 18.762 / 6.602 | 12.1215 / 5.2225 | 256 | – |
| w1-30-1e-8-1x72 | 21.3905 / 8.3645 | 16.922 / 7.4065 | 256 | – |
| w1-100-1e-3-1x72 | 70.8625 / 29.1265 | 59.9405 / 39.9415 | 256† | 2 |
| w1-100-1e-6-1x72 | 78.944 / 33.4885 | 69.014 / 45.847 | 128 | – |
| w1-100-1e-8-1x72 | 85.725 / 90.835 | 73.043 / 85.7785 | 256 | – |
| w3-10-1e-3-1x72 | 3.9085 / 2.9595 | 3.833 / 2.848 | 256† | – |
| w3-10-1e-6-1x72 | 9.671 / 3.893 | 9.6665 / 3.6355 | 256† | – |
| w3-10-1e-8-1x72 | 12.031 / 7.0025 | 11.9965 / 7.017 | 256† | 3 |
| w3-30-1e-3-1x72 | 76.573 / 34.705 | 42.2565 / 92.074 | 128 | – |
| w3-30-1e-6-1x72 | 110.5 / 50.5195 | 53.679 / 94.707 | 256 | 2 |
| w3-30-1e-8-1x72 | 114 / 151 | 55.6635 / 108.5 | 256 | – |
| cube-1-1e-3-1x72 | 71.3375 / 32.631 | 36.5255 / 74.1155 | 128 | – |
| cube-1-1e-6-1x72 | 100.4025 / 44.706 | 46.193 / 78.274 | 256 | 2 |
| cube-1-1e-8-1x72 | 117 / 117.5 | 52.6115 / 90.3485 | 256 | – |
| cube-10-1e-3-1x72 | 69.8605 / 32.521 | 36.2905 / 74.589 | 128 | – |
| cube-10-1e-6-1x72 | 98.461 / 46.244 | 45.7445 / 77.6295 | 256 | 2 |
| cube-10-1e-8-1x72 | 117 / 116.5 | 52.2565 / 87.9145 | 256 | – |
| cube-100-1e-3-1x72 | 111 / 57.7325 | 57.975 / 83.629 | 256 | 3 |
| cube-100-1e-6-1x72 | 118.5 / 69.4705 | 62.952 / 88.4635 | 256 | 3 |
| cube-100-1e-8-1x72 | 136.5 / 134 | 70.1155 / 100.9215 | 256 | – |
| sphere-1-1e-3-1x72 | 84.0635 / 28.0185 | 47.718 / 34.264 | 256 | 6 |
| sphere-1-1e-6-1x72 | 97.746 / 46.7185 | 58.336 / 44.9385 | 256 | – |
| sphere-1-1e-8-1x72 | 103.5 / 79.887 | 64.2425 / 74.126 | 256 | – |
| sphere-10-1e-3-1x72 | 85.611 / 29.05 | 47.117 / 35.5495 | 256 | 6 |
| sphere-10-1e-6-1x72 | 97.7805 / 47.606 | 58.5715 / 44.8395 | 256 | – |
| sphere-10-1e-8-1x72 | 104 / 78.542 | 64.993 / 75.4785 | 256 | – |
| sphere-100-1e-3-1x72 | 106.5 / 32.284 | 68.8265 / 40.418 | 256 | 5 |
| sphere-100-1e-6-1x72 | 121 / 48.0285 | 77.3135 / 45.68 | 256 | – |
| sphere-100-1e-8-1x72 | 122 / 97.0375 | 83.5515 / 84.672 | 256 | – |
| plummer-1-1e-3-1x72 | 87.943 / 64.8785 | 63.4565 / 100.1525 | 128 | – |
| plummer-1-1e-6-1x72 | 106.5 / 87.2515 | 79.659 / 132 | 128 | – |
| plummer-1-1e-8-1x72 | 122.5 / 186.5 | 91.975 / 219.5 | 128† | – |
| plummer-10-1e-3-1x72 | 88.5015 / 66.052 | 63.807 / 98.3435 | 128 | – |
| plummer-10-1e-6-1x72 | 107 / 87.169 | 80.8615 / 131.5 | 128 | – |
| plummer-10-1e-8-1x72 | 124 / 184 | 93.362 / 216.5 | 128 | – |
| plummer-100-1e-3-1x72 | 110 / 68.4185 | 85.468 / 100.1495 | 128 | – |
| plummer-100-1e-6-1x72 | 128.5 / 93.504 | 100.893 / 135.5 | 128 | – |
| plummer-100-1e-8-1x72 | 140.5 / 192.5 | 109.5 / 224 | 128† | – |
| clusters-1-1e-3-1x72 | 89.0935 / 54.1805 | 73.766 / 71.512 | 128 | – |
| clusters-1-1e-6-1x72 | 107.5 / 73.328 | 88.745 / 95.841 | 128 | – |
| clusters-1-1e-8-1x72 | 119.5 / 148.5 | 101.5 / 155 | 256 | 3 |
| clusters-10-1e-3-1x72 | 89.9875 / 54.515 | 74.279 / 72.227 | 128 | – |
| clusters-10-1e-6-1x72 | 108.5 / 74.3795 | 89.0535 / 95.218 | 128 | – |
| clusters-10-1e-8-1x72 | 122 / 146 | 101 / 152.5 | 256 | 4 |
| clusters-100-1e-3-1x72 | 99.7845 / 54.6275 | 83.398 / 74.5415 | 128 | – |
| clusters-100-1e-6-1x72 | 113.5 / 74.8915 | 96.8935 / 95.79 | 128 | – |
| clusters-100-1e-8-1x72 | 129.5 / 147 | 110.5 / 153.5 | 256 | 3 |

## Reproduction

Use the [GH200 environment](../../tools/gh200/README.md) and the
[load checks](../../AGENTS.md#measurement) before timing. Monitor
competing activity throughout and use a fresh output directory.
From the workspace root run the [group C driver](../../tools/helmholtz/tasks/group-c-runs.sh),
the [matrix driver](../../tools/helmholtz/tasks/ch4-7e-runs.sh) and the
[summary script](../../tools/helmholtz/tasks/ch4-7e-tables.py).

```sh
cargo build --locked --release -p tetraleaf-validate --example helmholtz_accuracy
binary="${CARGO_TARGET_DIR:-target}/release/examples/helmholtz_accuracy"
out="$PWD/target/a8"
mkdir "$out"
GATE=1 MACHINE=L bash tools/helmholtz/tasks/group-c-runs.sh "$out" leaves "$binary"
test "$(grep -c 'exit 0,' "$out/runs.log")" = 72 || exit 1
bash tools/helmholtz/tasks/ch4-7e-runs.sh "$out/matrix" "$binary"
python3 -B -I tools/helmholtz/tasks/ch4-7e-tables.py "$out"
M1_RESULTS="$out" cargo test -p tetraleaf-validate --test m1 m1_host_leaves -- --exact
```
