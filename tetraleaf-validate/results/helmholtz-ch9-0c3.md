# Helmholtz CH9.0c3: a batched host dipole P2M and P2L

Record: `docs/helmholtz/tasks/CH9.0c3.md`. Runs, 2026-12-15, ε 10⁻⁶ under the library's defaults (as CH9.0c2b's: the
settings of `tools/helmholtz/tasks/ch8-6-runs.sh`, `--global-assignment assigned --work-cut off --top-bytes default`), one rank
per core, `tools/helmholtz/tasks/ch9-0c2b-runs.sh`'s stages `ratios` and `kernel` (CH9.0c3 added `kernel`):
- **Kathleen** job 692691, node-c11b-039, 40 × 1: AVX-512, and AVX2 by `--p2p avx2`.
  - Branch binary 1ce5bbbe; `main`'s binary f733b1d2, built in its own tree in the same job.
  - The ratios 09:30–09:41 (AVX-512) and 09:35–09:41 (AVX2); the kernel A/B 09:41–09:47 (AVX-512).
- **locust**: NEON, 72 × 1, the quiet gate on, and the locust lane idle by agreement.
  - The ratios 09:25–09:29 and the kernel A/B 09:29–09:33.
  - Another user's vLLM held GPU memory and at times one core.
- **The cases**: W1 and W3 (w3:1000000) at kD 100 and 500 (complex charges and moments), and Yukawa on w1:1000000 at
  κD 10 and 100 (real charges and moments).

Raw outputs: `fmm-archive/{kathleen,locust}/ch9-0c3/`. Tables: `tools/helmholtz/tasks/ch9-0c2b-tables.py kernel|ratios`.

## 1. Summary

- **The dipoles' P2M takes 0.18–0.24× its time under `main`** on every class and case: the batched kernel `LeafDipoles`
  in place of the reference per source point.
  - The evaluations take 0.77–0.95× on AVX-512 and 0.89–0.99× on NEON.
  - The errors (the samples, φ and ∇φ) are the reference's to the three digits the harness prints, in every case.
  - The plan's reading keeps the kernel.
- **A dipole's P2M now costs about twice a charge's**, against 8–11× before (CH9.0c2b's report §2):

  | class | P2M complex | P2M Yukawa | before (CH9.0c2b) |
  | --- | ---: | ---: | --- |
  | AVX-512 | 2.074 | 1.801 | 11.04, 8.79 |
  | AVX2 | 2.084 | 1.814 | 11.01, 8.75 |
  | NEON | 2.347 | 1.862 | 11.29, 8.19 |

  `DipolePrices`' P2M constants are these. They enter only under `DipolePricing::Measured`, which stays opt-in; the
  default prices dipoles as charges (CH9.0c2b).
- **P2P's ratios reproduce CH9.0c2b's within 3 %.** For complex k / Yukawa: AVX-512 1.346 / 1.459 against 1.309 / 1.450,
  AVX2 1.590 / 1.256 against 1.592 / 1.284, NEON 1.351 / 1.312 against 1.349 / 1.321. The P2P constants stay CH9.0c2b's.
- **P2L runs on the kernel too, but its work is still not measurable.**
  - No level reached 10⁴ units: the W/X rule converts nearly every X pair.
  - The A/B's P2L seconds are at most 0.015 s per case.
  - Its price stays the P2P's ratio.
  - Its correctness is the kernel's contract test and `check_dipole_leaves` (4,986 P2L rows on each clusters scenario).
- **The kernel against the reference** (`tetraleaf-tables/tests/helmholtz/leaf_dipoles.rs`): the worst error is 0.42 of
  the derived contract before C = 10 (P2M f64), 0.36 (P2L f64), 0.43 and 0.23 in f32, and 0.33 for Yukawa at κa = 250.

## 2. The kernel A/B

`kernel`: dipoles under the defaults, A = this branch's `helmholtz_accuracy` (the batched dipole P2M and P2L), B =
`main`'s at the merge base (the reference per source point). Three launches each, A B B A A B, one setting per launch.
- "P2M s" and "P2L s" are the table "Work per level and kind" summed over the levels, each level the slowest rank's;
  medians of the three launches.
- "evaluation s" is the table "Leaves"' evaluate column; median.
- The errors are the samples' relative L2 (§9.1), φ and ∇φ.

The reading (plan): keep the kernel if every case's P2M of A is below B's and every A run's errors are at most 1.01×
B's. AVX2's A/B was not run: the leaf kernels read no machine class (they are the same code under `--p2p avx2`), and its
P2M ratio is in §3.

### Kathleen avx512

| case | P2M s A (kernel) | B (reference) | A / B | P2L s A | B | evaluation s A | B | A / B | φ, ∇φ error A | B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| w1k100 | 0.1442 | 0.7079 | 0.204 | 0.0000 | 0.0000 | 0.079 | 0.103 | 0.767 | 2.670e-07, 3.350e-07 | 2.670e-07, 3.350e-07 |
| w1k500 | 4.0797 | 20.8852 | 0.195 | 0.0013 | 0.0014 | 2.550 | 2.995 | 0.851 | 9.340e-08, 1.580e-07 | 9.340e-08, 1.580e-07 |
| w3k100 | 1.5873 | 7.8816 | 0.201 | 0.0000 | 0.0000 | 1.780 | 1.869 | 0.952 | 1.980e-07, 8.880e-09 | 1.980e-07, 8.880e-09 |
| w3k500 | 4.3225 | 20.2781 | 0.213 | 0.0000 | 0.0000 | 4.623 | 5.030 | 0.919 | 8.360e-08, 2.520e-08 | 8.360e-08, 2.520e-08 |
| y10 | 1.8520 | 8.2058 | 0.226 | 0.0006 | 0.0006 | 0.787 | 0.947 | 0.831 | 1.860e-08, 1.150e-08 | 1.860e-08, 1.150e-08 |
| y100 | 2.4561 | 11.7726 | 0.209 | 0.0006 | 0.0007 | 0.991 | 1.225 | 0.809 | 2.750e-09, 2.270e-09 | 2.750e-09, 2.270e-09 |

reading: keep the kernel

### locust neon

| case | P2M s A (kernel) | B (reference) | A / B | P2L s A | B | evaluation s A | B | A / B | φ, ∇φ error A | B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| w1k100 | 0.0616 | 0.3182 | 0.194 | 0.0053 | 0.0152 | 0.045 | 0.050 | 0.900 | 2.920e-07, 3.600e-07 | 2.920e-07, 3.600e-07 |
| w1k500 | 1.7133 | 8.2507 | 0.208 | 0.0036 | 0.0036 | 1.284 | 1.380 | 0.930 | 1.660e-07, 2.950e-07 | 1.660e-07, 2.950e-07 |
| w3k100 | 0.8258 | 3.8728 | 0.213 | 0.0000 | 0.0000 | 0.896 | 0.935 | 0.958 | 2.090e-07, 1.120e-08 | 2.090e-07, 1.120e-08 |
| w3k500 | 1.8522 | 10.1268 | 0.183 | 0.0000 | 0.0000 | 7.288 | 7.352 | 0.991 | 8.500e-08, 2.560e-08 | 8.500e-08, 2.560e-08 |
| y10 | 0.9677 | 4.0568 | 0.239 | 0.0006 | 0.0006 | 0.396 | 0.442 | 0.896 | 2.580e-08, 2.350e-08 | 2.580e-08, 2.350e-08 |
| y100 | 1.2107 | 5.8294 | 0.208 | 0.0006 | 0.0006 | 0.511 | 0.574 | 0.890 | 3.320e-09, 3.550e-09 | 3.320e-09, 3.550e-09 |

reading: keep the kernel

## 3. The ratios

`ratios`: the same case with `--sources charges` (A) and `--sources dipoles` (B), three launches each, on this branch's
binary. The ratio is B / A per kind and level with at least 10⁴ units (the counts of A and B agree, so the trees and
pairs are the same); the constant is the median over the counted levels and cases.

Kathleen avx512:

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 1.801 | 1.800 | 1.819 | 4 | 1.01 |
| Yukawa | P2P | 1.459 | 1.440 | 1.467 | 4 | 1.02 |
| complex | P2M | 2.074 | 2.006 | 2.144 | 7 | 1.07 |
| complex | P2P | 1.346 | 1.302 | 1.353 | 7 | 1.04 |

Kathleen avx2:

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 1.814 | 1.804 | 1.824 | 4 | 1.01 |
| Yukawa | P2P | 1.256 | 1.246 | 1.268 | 4 | 1.02 |
| complex | P2M | 2.084 | 2.043 | 2.145 | 7 | 1.05 |
| complex | P2P | 1.590 | 1.539 | 1.592 | 7 | 1.03 |

locust neon:

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 1.862 | 1.855 | 1.906 | 4 | 1.03 |
| Yukawa | P2P | 1.312 | 1.279 | 1.333 | 4 | 1.04 |
| complex | P2M | 2.347 | 2.156 | 2.420 | 5 | 1.12 |
| complex | P2P | 1.351 | 1.341 | 1.354 | 7 | 1.01 |

## 4. Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy          # this branch, and main's in its own tree
tools/kathleen/submit.sh --time=02:30:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch '<both builds>' \
    'tools/helmholtz/tasks/ch9-0c2b-runs.sh <out>/avx512 ratios' "EXTRA='--p2p avx2' tools/helmholtz/tasks/ch9-0c2b-runs.sh <out>/avx2 ratios" \
    'REFERENCE=<main tree>/target/release/examples/helmholtz_accuracy tools/helmholtz/tasks/ch9-0c2b-runs.sh <out>/avx512 kernel'
GATE=1 tools/helmholtz/tasks/ch9-0c2b-runs.sh <out>/neon ratios                           # locust
GATE=1 REFERENCE=<main's binary> tools/helmholtz/tasks/ch9-0c2b-runs.sh <out>/neon kernel
tools/helmholtz/tasks/ch9-0c2b-tables.py kernel <out>/avx512 <out>/neon
tools/helmholtz/tasks/ch9-0c2b-tables.py ratios <out>/avx512 <out>/avx2 <out>/neon
```
