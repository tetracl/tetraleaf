# Sparse complex-wavenumber gradients

Retain iprec 3 and report the limit at the current degrees. Raising the
radial precision everywhere misses the full gradient at 3e-8. Raising
it on level 7 alone passes both A3 cases but turns a full-gradient
pass at 1e-7 into a miss on the same tree. Tighter angular counts
alone leave the original miss. These trials support neither a general
replacement nor a change to the public precision classes.

The [measured excesses](m1/A3) at 1e-8 are 2.136486500025269e-8
on the sample and 1.7528548411681464e-8 over all targets. At 3e-8
the sample excess is 1.3188761705463652e-9 and the full excess is zero.

## Measurement

[Design §5](../../docs/design.md#5-accuracy-and-translation-choices) and
[CH2.3j §5](helmholtz-ch2-3j.md#5-complex-k-the-waves-kept-the-m6).
W1 with 100,000 points, a leaf limit of two, constant real unit charges,
kD = 30 + 1000i, the default builder and f64 gradients. One AVX-512 process,
40 workers, pinned Rust, opt-level 1. The direct sums in `Oracle::sharded`
and `Reference::every` use the original points and exclude self pairs.
The sample and all columns are relative gradient ℓ₂ errors divided by ε,
independently over the 1,000 seeded targets and all 100,000. The worst box
uses the largest pointwise gradient error divided by the all-target
reference RMS and ε, on level 8. Beyond |kD| = 500 it is diagnostic.
“Original” denotes the retained defaults. A level named alone uses
iprec 4 there and iprec 3 on the other wave levels.

| ε | rule | sample | all | worst | cell | boxes above ε |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| 1e-8 | original | 3.13649 | 2.75285 | 52.91 | 126,183,243 | 26120 |
| 3e-8 | original | 1.04396 | 0.93015 | 33.84 | 255,128,128 | 7940 |
| 1e-8 | level 7 only | 0.20927 | 0.32669 | 44.96 | 255,128,128 | 462 |
| 3e-8 | level 7 only | 0.07296 | 0.64308 | 102.82 | 243,93,85 | 93 |
| 1e-8 | level 6 only | 3.15117 | 2.79444 | 73.91 | 247,171,119 | 25822 |
| 3e-8 | level 6 only | 1.04865 | 1.61644 | 208.82 | 248,172,124 | 8078 |
| 1e-8 | all iprec 4 | 0.01958 | 0.52831 | 75.04 | 248,172,124 | 108 |
| 3e-8 | all iprec 4 | 0.03941 | 1.46823 | 208.35 | 248,172,124 | 260 |
| 1e-8 | tighter counts | 3.13630 | 2.75287 | 52.90 | 126,183,243 | 26121 |
| 3e-8 | tighter counts | 1.04391 | 0.93016 | 33.84 | 255,128,128 | 7941 |
| 1e-8 | generated | 0.15985 | 0.97407 | 96.26 | 186,132,13 | 382 |
| 3e-8 | generated | 0.25311 | 1.82188 | 186.10 | 243,93,85 | 674 |

## Near-field and rotation controls

At ε = 1e-8, switch off both near rules (V and W/X) or force RCR
on levels 6 and 7 with `M2lOverride`. Units and box grid as above.

| rule | near | sample | all | worst | cell | boxes above ε |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| original | off | 3.93886 | 3.80040 | 174.90 | 30,88,54 | 36406 |
| level 7 only | off | 1.21001 | 1.49916 | 174.09 | 30,88,54 | 2419 |
| RCR | on | 0.03786 | 4.13881 | 444.19 | 160,127,251 | 207 |
| RCR | off | 1.18580 | 10.08311 | 2094.51 | 138,165,6 | 2167 |

The original waves reproduce §5 to its displayed precision. The RCR
rows agree across the two builds, including their full-norm misses.
Their worst boxes match §5 in magnitude, but the counts differ and
the sample with near rules off was 0.088ε there. That study used an
earlier build on Arm that suppressed waves on these levels. This one
uses the current override on AVX-512. The comparison does not isolate
the cause of that difference.

## Why the sample can mislead

The [pinned FMM3D source](https://github.com/flatironinstitute/FMM3D/blob/70455e020be1ff64445757cf71ae361f741ea282/src/Helmholtz/hwts_3d_iprec4.txt)
does contain iprec 4, as [the quadrature spike](../../spikes/pw-quadrature/SPIKE_REPORT.md)
records. The original tables span iprec 1 through 3. On levels 6, 7, 8
the domains are 259, 212, 188. With iprec 4 throughout, wave counts
per direction rise from 1468, 2327, 2648 to 3345, 4078, 5282.
The maximum real λ rises from 24.62, 25.45, 25.26 to 33.07, 31.93, 36.04.
The angular bound controls Bessel tails for a given radial rule. On the
axis at z = 1 all angles agree. The derivative there is
−Σ λⱼwⱼ exp(−λⱼ), versus (iκ − 1) exp(iκ) for the exact kernel.
At level 6 the relative difference with iprec 3 is 3.90e-5, independent
of angular counts. This single-pair diagnostic has a different scale
from the FMM norm.

The tabulated bound is absolute for the potential. The truncated
multipole also needs to resolve the quadrature's large-λ tail
([CONVENTIONS §3.15](../../docs/CONVENTIONS.md#exponential-m2l)).
The degrees on levels 6–8 fall from 36, 38, 39 to 33, 35, 36 when ε
rises. At the looser tolerance a single point in the worst iprec 4 box
contributes (208.35 / √100000)² ≈ 0.434 to the squared
all-target error in units of ε². A sample can miss that point entirely.

The generated rule at 1e-13 met the absolute kernel target on its grid
at all three levels (72, 73, 68 nodes, no shortfall). It also missed
the full gradient at 3e-8. Keeping level 8 at iprec 3 and raising 6–7
alone reproduced the all-level iprec 4 errors at both tolerances.

## Why the level 7 refinement is unsafe at the current degrees

On domain 212 (0.2 ≤ Re κ < 0.4 and 2π ≤ Im κ < 3π), the trial
substituted 35 nodes for 26 on requests for class 3. The CH6.1a
Bessel bound used the new stated error of 9.76e-14. On level 7
the wave count grew 75% and the relative axial derivative error
fell from 5.58e-10 to below 1e-12. At 3e-8 the worst box rose from
33.84ε to 102.82ε. At 1e-7 the level's degree is only 32.

| ε | rule | sample | all | worst | cell | boxes above ε |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| 1e-7 | original | 0.32064 | 0.34488 | 24.90 | 157,167,245 | 1742 |
| 1e-7 | level 7 only | 0.05505 | 1.45115 | 248.64 | 243,93,85 | 201 |

A unit source at (1,1,1) and target (1,1,3) in half-width units
isolate truncation. Use the centre of domain 212, offset (0,0,2)
in box widths, P2M, one exponential M2L and L2P. Relative potential
errors against the direct sum on Arm in release mode follow.

| degree | original | refined | RCR |
| ---: | ---: | ---: | ---: |
| 28 | 9.790e-4 | 3.617e-3 | 4.270e-3 |
| 32 | 3.825e-5 | 5.773e-4 | 1.231e-3 |
| 35 | 1.580e-6 | 9.545e-5 | 4.860e-4 |

Moving both points 1% inwards towards their own box centres still
gives 7.80e-7 versus 5.01e-5 at degree 35. Agreement with RCR alone
can mislead. On AVX-512, the seeded complex charges of
[`pair_error`](../../tetraleaf-tables/tests/helmholtz/plane_wave_pair.rs)
at level 2 and the same κ and offset give smaller absolute differences
from RCR for the refinement at all three degrees. At 35 the maximum
in box widths fell from 2.71e-8 to 2.08e-8.

As a separate check inside the box range, use W1 and W3 at 100,000
points, the default leaf size, the same charges, and ε in 1e-5, 1e-6,
1e-7 and 1e-8. Both rules passed both gradient norms throughout.
At ε = 1e-8 the ratios (sample, all, worst) were

| workload | kD | original | domain 212 refined |
| --- | --- | --- | --- |
| W1 | 1.2 + 32i | 0.000994, 0.00115, 0.0302 | 0.000740, 0.000882, 0.0231 |
| W3 | 1.2 + 32i | 0.000570, 0.000214, 0.0114 | 0.000914, 0.000532, 0.0410 |
| W1 | 5 + 128i | 0.0120, 0.00978, 0.647 | 0.0118, 0.0177, 1.607 |
| W3 | 5 + 128i | 0.000711, 0.000868, 0.106 | 0.000711, 0.000868, 0.106 |

The last case did not use waves on level 4. The other cases show
why a finer radial rule needs a fresh degree study before adoption.

## Reproduce

On an AVX-512 node with enough memory for the default buffers (the
two-build trial peaked at 29,064,008 KiB), use the workspace test
profile and the MPI environment in [AGENTS.md](../../AGENTS.md#checks).
Run the single-process example from the root. Only the two default
rows go to standard output. The controls go to standard error.

```sh
export M1_RESULTS="$PWD/target/m1"
mkdir -p "$M1_RESULTS"
cargo run --locked -p tetraleaf-validate --example complex_floor > "$M1_RESULTS/A3" &&
cargo test --locked -p tetraleaf-validate --test m1 complex_floor -- --include-ignored
```

The [A3 summary](m1/A3) stores the case key, level 7 radial iprec,
limitation flag, sample error, full error and their respective positive
excesses. The reader checks both subtractions at f64 precision.
The named test always reads the saved AVX-512 input file at runtime,
checks the level 7 wave count and compares both pairs of excesses
with the values printed above. It also checks the external rows
whenever `M1_RESULTS` is set. The command above also runs
`complex_floor_live`, which requires the external file, checks both
excess subtractions exactly, and compares each excess against the report
within `1e-15` so both `opt-level 1` and release builds pass. The axial and
corner tests always evaluate the current rule against the direct sum.

To repeat the quadrature trials, use disposable source copies and keep
the degrees and planner unchanged. Read the errors from the diagnostics.
In a scratch copy of the example omit the final `if !rcr && near`
block that verifies and exports the retained rule. For the other
controls, vary the tolerance list, workload, kD and leaf setting
(`None` for default) as above. Use `complex_floor_corner` for the
single source and `pair_error` with k̂₀ = 0.6 + 5πi, two planes and
the single offset for the seeded comparison.

- For the full iprec 4 trial, use the pinned source and a scratch
  copy of the [extractor](../../tools/fixtures/helmholtz_pw_quadrature.sh)
  with its loop restricted to `p=4`. Keep the NIST notice.
  In `tetraleaf-tables/src/helmholtz/plane_wave/quadrature.rs`,
  point the third `include_str!` at that extracted table. For a subset,
  parse it separately and in `QuadratureNodes::new` take that table's
  `domain - 1` entry only for the named domains. Keep the Bessel counts
  based on each entry's own stated error.
- For the count-only trial keep the original nodes and weights. Replace
  the numerator in `share` with `table.stated_error.min(1e-13)`, keeping
  the denominator 4s and the full lateral reach.
- For the generated rule use `tetraleaf_ref::helmholtz::plane_wave::generate(kappa, 1e-13)`
  in the same constructor. Require no shortfall. Copy λ, t and weights,
  set the error to 1e-13 and recompute both counts with the same bound,
  sharing that error over the generated nodes.
