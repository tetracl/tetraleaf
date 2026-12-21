# Multi-vector plane-wave and diagonal passes (CH9.3)

## Recommendation

Pair adjacent charge columns in the host plane-wave M2L whenever the existing
wave buffer budget fits two full columns of the level. Leave diagonal
conversions in their existing batches and diagonal products in contiguous
signature order. There is no change to leaf selection, cost constants, public
interfaces, table layouts, MPI communication, or floating-point accumulation
order; every vector matches its independent one-vector result bit for bit.

## Per-pass design and rationale

- **Plane-wave outgoing Fourier synthesis (`waves_from_modes_pair`) and
  incoming Fourier analysis (`sums_from_waves_pair`):** Two adjacent columns
  share trigonometric table reads, pool traversal, slot masks, and source and
  child shift lookups while keeping identical per-column accumulation order.
  Buffers hold at most two columns at once even for `m = 8`. If a level
  cannot fit two full columns within `plane_wave_budget`, it falls back to
  single-column chunks rather than shrinking chunks and recomputing halo
  outgoing transforms. A final odd column and halved Yukawa incoming sums
  follow the single-column path.
- **Plane-wave multipole rotation, degree-to-mode products, and local
  rotation back:** Kept separate per expansion; pairing them would duplicate
  rotation scratch and compete with live Fourier accumulators.
- **Diagonal `S → F` and `F → R` conversions:** Already gather consecutive
  `(source, vector)` and `(target, vector)` blocks across all `m` vectors.
- **Diagonal products (kept contiguous):** Already share target row, offset
  classification, and source lookup. Moving the vector loop inside the
  transfer ring loop (holding up to eight source slices) passed all 316
  offset checks for nine columns, but on GH200 Neoverse-V2 increased W1
  product worker-seconds from 53.70 to 77.07 (`10⁻⁶`) and 31.43 to 36.87
  (`10⁻⁸`) while only trimming AVX-512 from 44.30 to 42.22 and 33.28 to
  31.35. The extra strided streams and duplicated symmetry logic did not
  justify adopting that loop order, so the trial was dropped.

## Experiment

CH9.2 §3 host comparison on an exclusive 40-core Xeon Gold 6248 node
(`4 × 10`) and a quiet 72-core GH200 Neoverse-V2 node (`4 × 18`), one
BLAS/OpenMP thread, pinned release builds. Seeded W1 (1,989,437 points,
`kD = 500`) and W3 (4,031,442 points, `kD = 100`), `f64` random complex
charges with gradients, `m = 8` vectors versus eight independent `m = 1`
evaluations, comparing full potential and gradient fields bit for bit in
original target order (`1,541,345,024` `f64` words per side across all 64
vectors in [A11](m1/A11)).

On GH200 W1 at `ε = 10⁻⁶`, the default 8 GiB `diagonal_budget` admits 21
diagonal classes at level 7 for `m = 1` but selects `iprec 2` waves for
`m = 8` because signatures and accumulators scale with `vectors` (both on
baseline `aabe0f52` and after this change). To compare identical M2L
strategies without changing production defaults, the harness sets a 64 GiB
diagonal budget for that case (and for its forced waves/form controls); all
other cases keep the default 8 GiB budget.

Baseline (`main`) is `aabe0f52` with the harness overlaid; `trial` is the
dropped diagonal ring-grouping prototype; `final`/`batch` is the adopted
paired-wave implementation (merged in `#469`, `507c4768`). `Single` is the
component-wise median of the eight separate one-vector runs. `Out` is wall
seconds on the slowest rank summed over levels; `Merge`, `Child`, `In`,
`S→F`, `Products`, and `F→R` are worker-seconds summed over levels.

### Xeon Gold 6248 (40 cores, 4 × 10)

| Case | Main build / eval | Trial eval | Final build / eval | Single eval median | Batch ÷ single | Final ÷ main |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-500 1e-6 | 2.362 / 13.252 | 12.953 | 2.245 / 13.264 | 2.150 | 6.17 | 1.001 |
| w1-500 1e-8 | 2.610 / 20.099 | 19.990 | 2.499 / 19.967 | 4.042 | 4.94 | 0.993 |
| w3-100 1e-6 | 0.915 / 19.736 | 19.041 | 0.908 / 18.616 | 3.472 | 5.36 | 0.943 |
| w3-100 1e-8 | 0.958 / 54.241 | 51.077 | 0.959 / 49.949 | 8.223 | 6.07 | 0.921 |

| Case | Run | Build | Eval | Out | Merge | Child | In | S→F | Products | F→R |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-500 1e-6 | main | 2.362 | 13.252 | 0.000 | 0.000 | 0.000 | 0.000 | 11.897 | 44.304 | 15.241 |
| w1-500 1e-6 | trial | 2.301 | 12.953 | 0.000 | 0.000 | 0.000 | 0.000 | 11.670 | 42.219 | 15.581 |
| w1-500 1e-6 | single | 1.218 | 2.150 | 0.000 | 0.000 | 0.000 | 0.000 | 1.383 | 4.672 | 1.797 |
| w1-500 1e-6 | batch | 2.245 | 13.264 | 0.000 | 0.000 | 0.000 | 0.000 | 11.627 | 44.441 | 15.408 |
| w1-500 1e-6 | waves single | 1.134 | 6.214 | 0.948 | 0.541 | 0.358 | 10.976 | 0.000 | 0.000 | 0.000 |
| w1-500 1e-6 | waves | 1.153 | 30.268 | 6.212 | 5.004 | 3.126 | 74.144 | 0.000 | 0.000 | 0.000 |
| w1-500 1e-6 | form single | 1.223 | 2.189 | 0.000 | 0.000 | 0.000 | 0.000 | 1.385 | 4.686 | 1.786 |
| w1-500 1e-6 | form | 2.411 | 13.268 | 0.000 | 0.000 | 0.000 | 0.000 | 11.680 | 44.370 | 15.409 |
| w1-500 1e-8 | main | 2.610 | 20.099 | 0.000 | 0.000 | 0.000 | 0.000 | 10.294 | 33.285 | 12.056 |
| w1-500 1e-8 | trial | 2.600 | 19.990 | 0.000 | 0.000 | 0.000 | 0.000 | 10.010 | 31.346 | 12.539 |
| w1-500 1e-8 | single | 1.403 | 4.042 | 0.000 | 0.000 | 0.000 | 0.000 | 1.164 | 3.259 | 1.420 |
| w1-500 1e-8 | batch | 2.499 | 19.967 | 0.000 | 0.000 | 0.000 | 0.000 | 10.130 | 33.276 | 12.181 |
| w1-500 1e-8 | waves single | 1.295 | 9.698 | 1.926 | 0.834 | 0.652 | 23.567 | 0.000 | 0.000 | 0.000 |
| w1-500 1e-8 | waves | 1.295 | 50.544 | 12.282 | 7.331 | 5.320 | 156.309 | 0.000 | 0.000 | 0.000 |
| w1-500 1e-8 | form single | 1.414 | 4.109 | 0.000 | 0.000 | 0.000 | 0.000 | 1.157 | 3.290 | 1.387 |
| w1-500 1e-8 | form | 2.543 | 19.763 | 0.000 | 0.000 | 0.000 | 0.000 | 10.115 | 33.453 | 11.720 |
| w3-100 1e-6 | main | 0.915 | 19.736 | 4.844 | 8.094 | 2.741 | 58.413 | 0.308 | 2.048 | 0.328 |
| w3-100 1e-6 | trial | 0.915 | 19.041 | 4.144 | 9.862 | 3.135 | 55.900 | 0.291 | 2.033 | 0.352 |
| w3-100 1e-6 | single | 0.812 | 3.472 | 0.635 | 1.021 | 0.347 | 7.867 | 0.041 | 0.194 | 0.046 |
| w3-100 1e-6 | batch | 0.908 | 18.616 | 4.129 | 9.853 | 3.002 | 53.057 | 0.299 | 2.009 | 0.351 |
| w3-100 1e-6 | waves single | 0.837 | 3.561 | 0.727 | 1.146 | 0.360 | 8.265 | 0.000 | 0.000 | 0.000 |
| w3-100 1e-6 | waves | 0.880 | 19.452 | 4.696 | 11.431 | 3.187 | 56.693 | 0.000 | 0.000 | 0.000 |
| w3-100 1e-6 | form single | 0.833 | 3.361 | 0.530 | 0.881 | 0.295 | 6.809 | 0.164 | 1.306 | 0.224 |
| w3-100 1e-6 | form | 1.121 | 18.188 | 3.497 | 8.695 | 2.643 | 46.589 | 1.262 | 11.017 | 1.499 |
| w3-100 1e-8 | main | 0.958 | 54.241 | 17.481 | 17.211 | 6.743 | 208.106 | 0.092 | 0.279 | 0.084 |
| w3-100 1e-8 | trial | 0.959 | 51.077 | 16.026 | 20.536 | 7.522 | 190.633 | 0.082 | 0.219 | 0.086 |
| w3-100 1e-8 | single | 0.898 | 8.223 | 2.298 | 2.126 | 0.867 | 27.075 | 0.010 | 0.021 | 0.011 |
| w3-100 1e-8 | batch | 0.959 | 49.949 | 15.413 | 20.467 | 7.445 | 185.368 | 0.081 | 0.227 | 0.088 |
| w3-100 1e-8 | waves single | 0.893 | 8.294 | 2.331 | 2.164 | 0.880 | 27.181 | 0.000 | 0.000 | 0.000 |
| w3-100 1e-8 | waves | 0.929 | 50.281 | 15.965 | 20.337 | 7.242 | 183.669 | 0.000 | 0.000 | 0.000 |
| w3-100 1e-8 | form single | 0.908 | 12.881 | 0.355 | 0.232 | 0.106 | 3.123 | 0.069 | 0.145 | 0.104 |
| w3-100 1e-8 | form | 1.073 | 49.353 | 2.258 | 2.163 | 0.894 | 21.464 | 0.559 | 1.406 | 0.649 |

### GH200 Neoverse-V2 (72 cores, 4 × 18)

| Case | Main build / eval | Trial eval | Final build / eval | Single eval median | Batch ÷ single | Final ÷ main |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-500 1e-6 | 2.135 / 7.677 | 9.830 | 1.956 / 7.688 | 1.036 | 7.42 | 1.001 |
| w1-500 1e-8 | 0.985 / 10.919 | 11.352 | 0.975 / 10.579 | 1.821 | 5.81 | 0.969 |
| w3-100 1e-6 | 0.613 / 11.103 | 11.363 | 0.601 / 10.933 | 2.649 | 4.13 | 0.985 |
| w3-100 1e-8 | 0.548 / 13.917 | 14.114 | 0.548 / 13.821 | 3.167 | 4.36 | 0.993 |

| Case | Run | Build | Eval | Out | Merge | Child | In | S→F | Products | F→R |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-500 1e-6 | main | 2.135 | 7.677 | 0.000 | 0.000 | 0.000 | 0.000 | 8.580 | 59.221 | 9.759 |
| w1-500 1e-6 | trial | 1.411 | 9.830 | 0.854 | 2.226 | 0.995 | 16.086 | 5.374 | 77.070 | 7.166 |
| w1-500 1e-6 | single | 0.748 | 1.036 | 0.000 | 0.000 | 0.000 | 0.000 | 1.051 | 3.511 | 0.915 |
| w1-500 1e-6 | batch | 1.956 | 7.688 | 0.000 | 0.000 | 0.000 | 0.000 | 8.558 | 59.614 | 10.012 |
| w1-500 1e-6 | base 8 GiB | 1.481 | 8.386 | 0.839 | 2.228 | 0.994 | 16.145 | 5.397 | 53.703 | 7.231 |
| w1-500 1e-6 | fourier 8 GiB | 1.441 | 8.459 | 0.839 | 2.329 | 1.012 | 16.266 | 5.422 | 53.992 | 7.277 |
| w1-500 1e-6 | waves single | 0.674 | 1.844 | 0.264 | 0.743 | 0.272 | 4.536 | 0.000 | 0.000 | 0.000 |
| w1-500 1e-6 | waves | 0.710 | 9.286 | 1.944 | 5.993 | 2.364 | 35.578 | 0.000 | 0.000 | 0.000 |
| w1-500 1e-6 | form single | 0.751 | 1.047 | 0.000 | 0.000 | 0.000 | 0.000 | 1.055 | 3.548 | 0.911 |
| w1-500 1e-6 | form | 2.085 | 7.862 | 0.000 | 0.000 | 0.000 | 0.000 | 8.533 | 59.845 | 9.896 |
| w1-500 1e-8 | main | 0.985 | 10.919 | 1.667 | 2.848 | 1.563 | 33.988 | 2.748 | 31.431 | 4.585 |
| w1-500 1e-8 | trial | 0.962 | 11.352 | 1.673 | 3.004 | 1.905 | 34.148 | 2.746 | 36.874 | 4.144 |
| w1-500 1e-8 | single | 0.632 | 1.821 | 0.215 | 0.368 | 0.189 | 4.314 | 0.336 | 1.194 | 0.343 |
| w1-500 1e-8 | batch | 0.975 | 10.579 | 1.428 | 3.123 | 1.888 | 31.962 | 2.724 | 31.592 | 4.534 |
| w1-500 1e-8 | waves single | 0.654 | 2.546 | 0.307 | 0.514 | 0.238 | 5.302 | 0.000 | 0.000 | 0.000 |
| w1-500 1e-8 | waves | 0.701 | 11.917 | 2.056 | 4.297 | 2.329 | 40.179 | 0.000 | 0.000 | 0.000 |
| w1-500 1e-8 | form single | 0.637 | 2.673 | 0.000 | 0.000 | 0.000 | 0.000 | 0.592 | 1.676 | 0.526 |
| w1-500 1e-8 | form | 1.256 | 11.619 | 0.000 | 0.000 | 0.000 | 0.000 | 4.841 | 38.513 | 6.695 |
| w3-100 1e-6 | main | 0.613 | 11.103 | 1.941 | 12.162 | 2.758 | 37.429 | 0.038 | 0.101 | 0.029 |
| w3-100 1e-6 | trial | 0.610 | 11.363 | 1.980 | 13.670 | 3.400 | 37.966 | 0.038 | 0.091 | 0.028 |
| w3-100 1e-6 | single | 0.560 | 2.649 | 0.251 | 1.515 | 0.354 | 4.720 | 0.004 | 0.009 | 0.003 |
| w3-100 1e-6 | batch | 0.601 | 10.933 | 1.723 | 14.515 | 3.519 | 35.515 | 0.038 | 0.102 | 0.027 |
| w3-100 1e-6 | waves single | 0.571 | 2.591 | 0.255 | 1.509 | 0.350 | 4.671 | 0.000 | 0.000 | 0.000 |
| w3-100 1e-6 | waves | 0.607 | 11.266 | 1.788 | 14.627 | 3.566 | 35.832 | 0.000 | 0.000 | 0.000 |
| w3-100 1e-6 | form single | 0.569 | 2.572 | 0.230 | 1.349 | 0.324 | 4.437 | 0.059 | 0.465 | 0.042 |
| w3-100 1e-6 | form | 0.743 | 11.421 | 1.583 | 12.726 | 3.234 | 34.381 | 0.484 | 8.255 | 0.422 |
| w3-100 1e-8 | main | 0.548 | 13.917 | 2.667 | 12.938 | 3.025 | 48.941 | 0.049 | 0.100 | 0.037 |
| w3-100 1e-8 | trial | 0.543 | 14.114 | 2.647 | 13.656 | 3.745 | 48.317 | 0.050 | 0.118 | 0.040 |
| w3-100 1e-8 | single | 0.510 | 3.167 | 0.340 | 1.720 | 0.386 | 6.187 | 0.004 | 0.011 | 0.004 |
| w3-100 1e-8 | batch | 0.548 | 13.821 | 2.373 | 14.181 | 3.740 | 46.595 | 0.049 | 0.101 | 0.038 |
| w3-100 1e-8 | waves single | 0.505 | 3.105 | 0.347 | 1.724 | 0.402 | 6.159 | 0.000 | 0.000 | 0.000 |
| w3-100 1e-8 | waves | 0.526 | 14.181 | 2.436 | 14.129 | 3.769 | 47.548 | 0.000 | 0.000 | 0.000 |
| w3-100 1e-8 | form single | 0.497 | 15.140 | 0.051 | 0.180 | 0.049 | 0.725 | 0.030 | 0.062 | 0.026 |
| w3-100 1e-8 | form | 0.588 | 45.389 | 0.351 | 1.377 | 0.441 | 5.509 | 0.248 | 1.266 | 0.266 |

On W3 at `10⁻⁸` on AVX-512, outgoing waves dropped from 17.481 to 15.413 wall
seconds and incoming Fourier conversions from 208.106 to 185.368 worker-seconds,
reducing total evaluation time by 4.29 s (−7.9%). All 64 matched vectors and
128 forced-strategy control fields agreed bit for bit with independent
one-vector calls and with `main`, and the M1 gate live replay at `b5d976dc`
(Slurm jobs 694712/694715 and quiet GH200 Neoverse-V2) passed
`vector_translations_host` on both architectures.

## Reproduction

```sh
v=tetraleaf-validate/results/m1/vectors
bash "$v/run.sh" "$C" "$base" batch single
bash "$v/run.sh" "$C" "$batch" batch single waves form
python3 "$v/compare.py" "$C" "$base" "$batch"
M1_RESULTS="$batch" cargo test --locked --release -p tetraleaf-validate --test m1 \
    vector_translations_host -- --ignored
bash "$v/run.sh" "$C" "$controls" waves-single form-single
python3 "$v/compare.py" "$C" --controls "$batch" "$controls"
```
