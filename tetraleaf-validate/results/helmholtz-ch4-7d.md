# High-precision waves versus the diagonal form

## Recommendation

Use the fitted wave unit for the default host comparison on AVX-512 and
NEON at iprec 3 and p_w ≥ 41. Keep the resolving degree, scratch guard,
class bound, explicit prices and [choice order](helmholtz-ch4-3b2a.md)
unchanged. The same price applies at every rank count. Use the base unit
on unmeasured classes. This fit concerns the time rule alone. It does
not recalibrate near pairs, the work cut, pool sizing or Yukawa.

## Experiment

W3, N = 1,000,000, kD = 500, complex random charges, gradients, the
library defaults with the [group C](helmholtz-group-c.md) launch isolation.
For each layout and tolerance, run fresh processes for forced waves
(diagonal off), forced form where eligible, and the refitted machine rule.
As in CH4.3b2a, take level 4 M2L wall seconds on the slowest rank in
evaluation two. The paths agree on 4,096 targets with V rows and 584,136
pairs. At ε = 10⁻⁷ all 34 classes pass at degree 43. At ε = 10⁻⁸ only
32 pass at degree 45, leaving 21,504 pairs on RCR. The price includes
these residual pairs. All three runs keep these degrees.

| Layout | ε | Predicted waves | Predicted form | Forced waves | Forced form | Machine (form) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1 × 40 | 1e-7 | 4.0741 | 1.6852 | 2.3835 | 1.4492 | 1.5829 |
| 1 × 40 | 1e-8 | 4.4529 | 2.2582 | 2.4752 | 2.1040 | 1.7112 |
| 40 × 1 | 1e-7 | 4.0741 | 1.6852 | 17.1120 | 1.3331 | 1.3299 |
| 40 × 1 | 1e-8 | 4.4529 | 2.2582 | 17.8720 | 1.8353 | 1.7770 |
| 1 × 72 | 1e-7 | 0.8405 | 0.4045 | 0.4618 | 0.4526 | 0.4702 |
| 1 × 72 | 1e-8 | 0.9186 | 0.5292 | 0.4761 | 0.5499 | 0.5517 |
| 72 × 1 | 1e-7 | 0.8405 | 0.4045 | 7.4067 | 0.5757 | 0.5691 |
| 72 × 1 | 1e-8 | 0.9186 | 0.5292 | 7.0029 | 0.6451 | 0.6616 |

All choices match the independent prices. The form is faster in seven
forced comparisons. At 1 × 72 and 10⁻⁸ it costs 15.5% more, a loss of
0.074 s. At 72 × 1 the same decision saves 6.358 s. The old price of
0.363 s missed that case. AVX-512's old 2.087 s at degree 45 also kept
waves. This is a tradeoff across layouts, with one launch per setting
and no claim of statistical significance. In particular the one-rank
NEON result at degree 43 is close. The forced settings can change other
levels and near work, so these comparisons concern level 4 alone.

In all 24 launches the sampled relative ℓ₂ errors against the direct sum
at 1,000 targets stayed within ε. The maxima for potential and gradient
were 5.86e-9 and 9.01e-9 at 1e-7, 5.80e-10 and 1.00e-9 at 1e-8. For
each host, setting and ε, the two layouts gave matching output checksums.

## Fit and replay

Use the [CH4.3b1 fit](../../tools/helmholtz/ch4-3b1-fit.py) on the four
forced wave observations per host. For q = p_w + 1, predict time
t = 4096 (a q² + b q³) / (C 10⁹) with C cores. Minimise the sum of
(t − w)² / w for measured times w, subject to nonnegative coefficients.
Both optima are on b = 0. The quadratic coefficients in thread-ns are
20550.616248 on AVX-512 and 7631.312137 on NEON. A4 checks the stationary
quadratic coefficient and the sign of the cubic derivative independently.
The fit overpredicts time at one rank and underpredicts it at many ranks.
The test verifies selection, without inferring unseen performance from two
nearby degrees or scoring the calibration rows as independent validation.

Forced runs used the executor at e85dacc4. Machine runs used the refit
in this change. Use the pinned release environment in each machine guide,
one node, core binding and BLAS threads set to one. Slurm jobs 694314
and 694316 ran on Xeon Gold 6248. On GH200 Neoverse-V2 the three one-minute
load readings before each campaign were 0.04, 0.01, 0.05 and 1.49, 0.54,
0.20. Process, load and GPU checks before, during and after showed no
competing job. The peak observed one-minute load was 58.51.

Run the [driver](../../tools/helmholtz/tasks/ch4-7d-runs.sh) under the
machine rules for both hosts. Give each build its own target directory
and put the output directory outside the synced source. Combine both
sets of Markdown files in one directory for the
[reader](../../tools/helmholtz/tasks/ch4-7d-fit.py).

```sh
cargo build --release --locked -p tetraleaf-validate --example helmholtz_accuracy
bash tools/helmholtz/tasks/ch4-7d-runs.sh "$out" forced
bash tools/helmholtz/tasks/ch4-7d-runs.sh "$out" machine
python3 tools/helmholtz/tasks/ch4-7d-fit.py "$combined" --fit
python3 tools/helmholtz/tasks/ch4-7d-fit.py "$combined" --replay > "$combined/A4"
M1_RESULTS="$combined" cargo test -p tetraleaf-validate --test m1 m1_wave_choice
```

Use an absolute path for the combined directory. With no flag the reader
produces the original [A4 table](m1/A4) from the calibration launches.
For T5 use --replay on each ownership policy to keep the original prices.
After the case key the columns are iprec, wave degree, form degree, priced
sources (targets by default), targets, diagonal pairs, residual pairs,
passing classes, forced wave and form seconds, observed choice (waves 0,
form 1, RCR 2), predicted wave and form seconds.

## Post-T5 replay (shared wave tables)

After M1.T5 ([CH8.10](helmholtz-ch8-10.md)) enabled per-node wave table
sharing under `NodeTables::Auto`, multi-rank forced wave times dropped by
nearly half while single-rank times stayed private. Replaying A4 at the
M1 gate (`b5d976dc`; Slurm job 694712 on Xeon Gold 6248 and quiet GH200
Neoverse-V2) gave the following level 4 M2L wall seconds in evaluation two:

| Layout | ε | Predicted waves | Predicted form | Forced waves | Forced form | Machine choice |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| 1 × 40 | 1e-7 | 4.0741 | 1.6852 | 2.3090 | 1.7780 | form |
| 1 × 40 | 1e-8 | 4.4529 | 2.2582 | 2.4688 | 1.7069 | form |
| 40 × 1 | 1e-7 | 4.0741 | 1.6852 | 9.9976 | 1.3422 | form |
| 40 × 1 | 1e-8 | 4.4529 | 2.2582 | 10.3411 | 1.7764 | form |
| 1 × 72 | 1e-7 | 0.8405 | 0.4045 | 0.4797 | 0.4598 | form |
| 1 × 72 | 1e-8 | 0.9186 | 0.5292 | 0.5091 | 0.5426 | form |
| 72 × 1 | 1e-7 | 0.8405 | 0.4045 | 3.8581 | 0.5408 | form |
| 72 × 1 | 1e-8 | 0.9186 | 0.5292 | 3.8013 | 0.6400 | form |

Refitting to these post-T5 forced runs would give 18644.298102 thread-ns on
AVX-512 (−9.3%) and 7594.678362 thread-ns on NEON (−0.5%), both still at
b = 0. The diagonal form still wins seven of eight rows, and all eight
machine runs still select `form` under both the retained constants and the
post-T5 refit (the 1 × 72, ε = 10⁻⁸ miss narrows to +6.6% / 0.033 s while
72 × 1 still saves 3.16–3.32 s). The retained calibration constants
(20550.616248 on AVX-512, 7631.312137 on NEON) are therefore kept unchanged,
and `m1_wave_choice` verifies both the original calibration table
([A4](m1/A4)) and this post-T5 replay ([A4-post-t5](m1/A4-post-t5)).
