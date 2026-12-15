# Helmholtz CH9.0c2b: the dipoles' prices

Record: `docs/helmholtz/tasks/CH9.0c2b.md`. Runs, 2026-12-15, ε 10⁻⁶ under the library's defaults, one rank per core:
- Kathleen jobs 692634 (the ratios, node-c11a-014) and 692642 (the A/B, node-c11a-011): AVX-512, and AVX2 by
  `--p2p avx2`; 40 × 1.
- locust: NEON, 72 × 1, the quiet gate on. The ratios ran 06:54–07:08. The A/B ran 07:43–07:47, a rerun: the first
  pass, 07:10–07:18, overlapped the locust lane's builds and is set aside as `ab-perturbed`, unread.

Raw outputs: `fmm-archive/{kathleen,locust}/ch9-0c2b/`. Tables: `tools/helmholtz/ch9-0c2b-tables.py ratios|ab`.

## 1. Summary

- **What a dipole costs** (in the FMM, the same tree and pairs, dipoles over charges):
  - P2P 1.31 (AVX-512), 1.59 (AVX2) and 1.35 (NEON) on the complex path; 1.45, 1.28 and 1.32 on Yukawa.
  - P2M 11.0, 11.0 and 11.3 on the complex path; 8.8, 8.7 and 8.2 on Yukawa. The dipole terms run the reference per
    source point, and the charges the batched kernel.
  - P2L unmeasured: no level ran 10⁴ units (the W/X rule converts nearly every X pair). It stays at the charges' price.
- **Adopted on NEON, not on x86** (the reading fixed in the plan):
  - NEON: the evaluations are 0.997× (geometric mean) with the measured prices, and no case is slower beyond its spread.
  - AVX-512: 1.010×, W3 at kD 100 and 500 slower beyond their spreads.
  - AVX2: 0.994×, W3 at kD 500 slower beyond its spread.

  `DipolePricing::Measured`, the default, applies NEON's ratios and leaves x86 at the charges' prices
  (`adopted_dipole_prices`).
- **The choices move as priced.** With the measured prices the V rule converts fewer pairs (W1 at kD 500 on NEON: 105,249
  against 137,130; W3 at kD 100 on AVX-512: 26,682 against 135,935), and the X rule a few fewer. Every A run is within ε
  (at most 3.6·10⁻⁷ at 10⁻⁶).
- **The effect is small either way:** at most 4.9 % faster (AVX2, W3 at kD 100, where B's launches spread 17 %; on NEON
  at most 1.2 %, Yukawa at κD 100) and 4 % slower (AVX-512, W1 at kD 500). The FMM's time on these cases is not in P2P's price. The large cost the runs show is the dipoles' P2M, 8–11×
  the charges' per source point: a batched host dipole P2M (and P2L) is the follow-up worth having (question 2).

## 2. The ratios

`ratios`: the same case with `--sources charges` and `--sources dipoles`, three launches each, A B B A A B. The table
"Work per level and kind", per kind and level with at least 10⁴ units, gives the median seconds (each the slowest rank's)
and the ratio. The counts of the two settings agree on every level, so the trees and pairs are the same.

Kathleen avx512:

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 8.788 | 8.195 | 9.320 | 4 | 1.14 |
| Yukawa | P2P | 1.450 | 1.439 | 1.463 | 4 | 1.02 |
| complex | P2M | 11.036 | 9.606 | 12.230 | 7 | spread above 25 % |
| complex | P2P | 1.309 | 1.252 | 1.338 | 7 | 1.07 |

Kathleen avx2:

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 8.747 | 8.178 | 9.302 | 4 | 1.14 |
| Yukawa | P2P | 1.284 | 1.278 | 1.295 | 4 | 1.01 |
| complex | P2M | 11.005 | 9.638 | 12.288 | 7 | spread above 25 % |
| complex | P2P | 1.592 | 1.539 | 1.598 | 7 | 1.04 |

locust neon:

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 8.192 | 7.506 | 9.136 | 4 | 1.22 |
| Yukawa | P2P | 1.321 | 1.315 | 1.329 | 4 | 1.01 |
| complex | P2M | 11.285 | 11.061 | 12.701 | 5 | 1.15 |
| complex | P2P | 1.349 | 1.341 | 1.353 | 7 | 1.01 |

- **The spread.** x86's complex-path P2M spreads by 1.27 (9.6–12.3), above the plan's 25 %. Its ratio grows with the
  degree: 12.1–12.3 at p = 22–26, 9.6–11.1 at p = 15. It is moot here, because x86 did not adopt (§3); question 1 asks
  whether a degree-dependent form is wanted for later.
- **The potential's P2P ratio.** The runs had gradients, so it is CH9.0c2a's per-pair f64 φ ratio: 1.18, 1.07 and 1.11
  (complex path), 1.26, 1.22 and 1.15 (Yukawa). On AVX-512 the in-FMM gradient ratio, 1.31, matches CH9.0c2a's per pair,
  1.31.

Every level's ratio:

### Kathleen avx512

| case | kind | level | p | units | charges s | dipoles s | dipoles / charges |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| w1k100 | P2M | 3 | 22 | 10642 | 0.0133 | 0.1605 | 12.089 |
| w1k100 | P2P | 3 | 22 | 44988266 | 0.2719 | 0.3405 | 1.252 |
| w1k100 | P2M | 4 | 15 | 68936 | 0.0536 | 0.5451 | 10.177 |
| w1k100 | P2P | 4 | 15 | 106377774 | 0.5403 | 0.6881 | 1.274 |
| w1k500 | P2M | 5 | 26 | 150307 | 0.2476 | 3.0285 | 12.230 |
| w1k500 | P2P | 5 | 26 | 905633479 | 4.1006 | 5.4119 | 1.320 |
| w1k500 | P2M | 6 | 17 | 1839130 | 1.6082 | 17.8393 | 11.093 |
| w1k500 | P2P | 6 | 17 | 3678277937 | 16.5625 | 21.6770 | 1.309 |
| w3k100 | P2M | 4 | 15 | 768563 | 0.5523 | 6.0954 | 11.036 |
| w3k100 | P2P | 4 | 15 | 4453124756 | 19.5942 | 26.0790 | 1.331 |
| w3k100 | P2M | 5 | 15 | 231437 | 0.1884 | 1.8102 | 9.606 |
| w3k100 | P2P | 5 | 15 | 1215074504 | 5.8673 | 7.8491 | 1.338 |
| w3k500 | P2M | 5 | 26 | 1000000 | 1.8872 | 20.2344 | 10.722 |
| w3k500 | P2P | 5 | 26 | 5799980318 | 30.6404 | 39.5977 | 1.292 |
| y10 | P2M | 5 | 18 | 316947 | 0.3032 | 2.5931 | 8.553 |
| y10 | P2P | 5 | 18 | 1122271175 | 3.6357 | 5.2497 | 1.444 |
| y10 | P2M | 6 | 18 | 683053 | 0.6833 | 5.5998 | 8.195 |
| y10 | P2P | 6 | 18 | 2207223650 | 7.4180 | 10.8515 | 1.463 |
| y100 | P2M | 5 | 22 | 316947 | 0.3992 | 3.7209 | 9.320 |
| y100 | P2P | 5 | 22 | 1179912750 | 3.8175 | 5.4944 | 1.439 |
| y100 | P2M | 6 | 22 | 683053 | 0.8879 | 8.0122 | 9.023 |
| y100 | P2P | 6 | 22 | 2238857078 | 7.5514 | 10.9956 | 1.456 |

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 8.788 | 8.195 | 9.320 | 4 | 1.14 |
| Yukawa | P2P | 1.450 | 1.439 | 1.463 | 4 | 1.02 |
| complex | P2M | 11.036 | 9.606 | 12.230 | 7 | spread above 25 % |
| complex | P2P | 1.309 | 1.252 | 1.338 | 7 | 1.07 |

### Kathleen avx2

| case | kind | level | p | units | charges s | dipoles s | dipoles / charges |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| w1k100 | P2M | 3 | 22 | 10642 | 0.0132 | 0.1605 | 12.114 |
| w1k100 | P2P | 3 | 22 | 44988266 | 0.4424 | 0.7071 | 1.598 |
| w1k100 | P2M | 4 | 15 | 68936 | 0.0536 | 0.5457 | 10.173 |
| w1k100 | P2P | 4 | 15 | 106377774 | 1.0164 | 1.6087 | 1.583 |
| w1k500 | P2M | 5 | 26 | 150307 | 0.2479 | 3.0462 | 12.288 |
| w1k500 | P2P | 5 | 26 | 905633479 | 8.4847 | 13.5191 | 1.593 |
| w1k500 | P2M | 6 | 17 | 1839130 | 1.6078 | 17.8580 | 11.107 |
| w1k500 | P2P | 6 | 17 | 3678277937 | 34.5275 | 54.7813 | 1.587 |
| w3k100 | P2M | 4 | 15 | 768563 | 0.5526 | 6.0815 | 11.005 |
| w3k100 | P2P | 4 | 15 | 4453124756 | 41.2437 | 65.6472 | 1.592 |
| w3k100 | P2M | 5 | 15 | 231437 | 0.1874 | 1.8066 | 9.638 |
| w3k100 | P2P | 5 | 15 | 1215074504 | 11.7706 | 18.7516 | 1.593 |
| w3k500 | P2M | 5 | 26 | 1000000 | 1.8838 | 20.2151 | 10.731 |
| w3k500 | P2P | 5 | 26 | 5799980318 | 59.9913 | 92.3532 | 1.539 |
| y10 | P2M | 5 | 18 | 316947 | 0.3028 | 2.5922 | 8.562 |
| y10 | P2P | 5 | 18 | 1122271175 | 8.1747 | 10.4584 | 1.279 |
| y10 | P2M | 6 | 18 | 683053 | 0.6841 | 5.5950 | 8.178 |
| y10 | P2P | 6 | 18 | 2207223650 | 16.3257 | 21.1466 | 1.295 |
| y100 | P2M | 5 | 22 | 316947 | 0.4003 | 3.7235 | 9.302 |
| y100 | P2P | 5 | 22 | 1179912750 | 8.5970 | 10.9890 | 1.278 |
| y100 | P2M | 6 | 22 | 683053 | 0.8983 | 8.0248 | 8.933 |
| y100 | P2P | 6 | 22 | 2238857078 | 16.6215 | 21.4039 | 1.288 |

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 8.747 | 8.178 | 9.302 | 4 | 1.14 |
| Yukawa | P2P | 1.284 | 1.278 | 1.295 | 4 | 1.01 |
| complex | P2M | 11.005 | 9.638 | 12.288 | 7 | spread above 25 % |
| complex | P2P | 1.592 | 1.539 | 1.598 | 7 | 1.04 |

### locust neon

| case | kind | level | p | units | charges s | dipoles s | dipoles / charges |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| w1k100 | P2P | 3 | 22 | 2438898 | 0.0283 | 0.0382 | 1.348 |
| w1k100 | P2M | 4 | 15 | 75732 | 0.0268 | 0.2969 | 11.068 |
| w1k100 | P2P | 4 | 15 | 79888814 | 0.8749 | 1.1823 | 1.351 |
| w1k100 | P2P | 5 | 15 | 3810424 | 0.0427 | 0.0576 | 1.349 |
| w1k500 | P2M | 6 | 17 | 519370 | 0.2159 | 2.4940 | 11.550 |
| w1k500 | P2P | 6 | 17 | 822569880 | 9.0962 | 12.3080 | 1.353 |
| w1k500 | P2M | 7 | 15 | 1470067 | 0.5119 | 5.6622 | 11.061 |
| w1k500 | P2P | 7 | 15 | 1067394913 | 11.8726 | 16.0430 | 1.351 |
| w3k100 | P2M | 5 | 15 | 1000000 | 0.3411 | 3.8489 | 11.285 |
| w3k100 | P2P | 5 | 15 | 774251188 | 8.7496 | 11.7636 | 1.344 |
| w3k500 | P2M | 5 | 26 | 1000000 | 0.7857 | 9.9793 | 12.701 |
| w3k500 | P2P | 5 | 26 | 774251188 | 9.2219 | 12.3682 | 1.341 |
| y10 | P2M | 5 | 18 | 75354 | 0.0405 | 0.3043 | 7.506 |
| y10 | P2P | 5 | 18 | 228614894 | 1.8604 | 2.4582 | 1.321 |
| y10 | P2M | 6 | 18 | 924646 | 0.4680 | 3.7212 | 7.951 |
| y10 | P2P | 6 | 18 | 1045535222 | 8.1028 | 10.7693 | 1.329 |
| y100 | P2M | 5 | 22 | 75354 | 0.0518 | 0.4366 | 8.432 |
| y100 | P2P | 5 | 22 | 233422329 | 1.9087 | 2.5093 | 1.315 |
| y100 | P2M | 6 | 22 | 924646 | 0.5827 | 5.3241 | 9.136 |
| y100 | P2P | 6 | 22 | 1319109008 | 10.2539 | 13.5370 | 1.320 |

| kind of k | operator | constant (median) | min | max | levels | spread |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Yukawa | P2M | 8.192 | 7.506 | 9.136 | 4 | 1.22 |
| Yukawa | P2P | 1.321 | 1.315 | 1.329 | 4 | 1.01 |
| complex | P2M | 11.285 | 11.061 | 12.701 | 5 | 1.15 |
| complex | P2P | 1.349 | 1.341 | 1.353 | 7 | 1.01 |



## 3. The A/B

`ab`: dipoles with `--dipole-prices measured` (A) against `charges` (B), three launches each, A B B A A B. The table
"Leaves" gives the evaluation, the build, the W and X entries left and the errors (the samples, §9.1), and "Near pairs"
gives the V pairs converted.

### Kathleen avx512

| case | evaluation s A (measured) | B (charges) | A / B | spreads A, B | build + evaluation A / B | V conv., W, X entries A | B | largest error A |
| --- | ---: | ---: | ---: | --- | ---: | --- | --- | ---: |
| w1k100 | 0.096 | 0.095 | 1.011 | 2.1%, 2.1% | 1.005 | 4805, 0, 0 | 6682, 0, 0 | 3.38e-07 |
| w1k500 | 3.080 | 2.962 | 1.040 | 4.8%, 0.5% | 1.036 | 83567, 0, 8623 | 98646, 0, 8623 | 1.58e-07 |
| w3k100 | 1.969 | 1.937 | 1.017 | 0.7%, 0.1% | 1.015 | 26682, 0, 0 | 135935, 0, 0 | 1.98e-07 |
| w3k500 | 5.031 | 5.010 | 1.004 | 0.2%, 0.0% | 1.006 | 5386976, 0, 0 | 5398888, 0, 0 | 8.36e-08 |
| y10 | 0.951 | 0.956 | 0.995 | 1.5%, 0.5% | 1.002 | 320215, 0, 6563 | 351291, 0, 6563 | 1.95e-08 |
| y100 | 1.227 | 1.233 | 0.995 | 0.2%, 1.3% | 0.995 | 357031, 0, 6563 | 359397, 0, 6563 | 2.75e-09 |

6 cases whose pairs differ; geometric mean A / B 1.010; slower beyond the spread: w3k100, w3k500; reading: keep Charges

### Kathleen avx2

| case | evaluation s A (measured) | B (charges) | A / B | spreads A, B | build + evaluation A / B | V conv., W, X entries A | B | largest error A |
| --- | ---: | ---: | ---: | --- | ---: | --- | --- | ---: |
| w1k100 | 0.141 | 0.142 | 0.993 | 0.7%, 1.4% | 1.000 | 4493, 0, 0 | 6682, 0, 0 | 3.39e-07 |
| w1k500 | 4.090 | 4.098 | 0.998 | 0.5%, 0.2% | 1.001 | 72236, 0, 8623 | 98646, 0, 8623 | 1.59e-07 |
| w3k100 | 3.342 | 3.513 | 0.951 | 0.6%, 17.2% | 0.955 | 3543, 0, 0 | 135935, 0, 0 | 1.98e-07 |
| w3k500 | 6.636 | 6.424 | 1.033 | 1.4%, 1.0% | 1.030 | 5312242, 0, 0 | 5398888, 0, 0 | 8.36e-08 |
| y10 | 1.352 | 1.361 | 0.993 | 7.5%, 1.0% | 0.993 | 332170, 0, 6563 | 351291, 0, 6563 | 1.95e-08 |
| y100 | 1.640 | 1.642 | 0.999 | 4.9%, 21.6% | 0.998 | 358297, 0, 6563 | 359397, 0, 6563 | 2.75e-09 |

6 cases whose pairs differ; geometric mean A / B 0.994; slower beyond the spread: w3k500; reading: keep Charges

### locust neon

| case | evaluation s A (measured) | B (charges) | A / B | spreads A, B | build + evaluation A / B | V conv., W, X entries A | B | largest error A |
| --- | ---: | ---: | ---: | --- | ---: | --- | --- | ---: |
| w1k100 | 0.050 | 0.050 | 1.000 | 0.0%, 2.0% | 0.993 | 1307, 46, 3280 | 2037, 46, 717 | 3.61e-07 |
| w1k500 | 1.372 | 1.366 | 1.004 | 0.1%, 0.7% | 1.006 | 105249, 0, 37200 | 137130, 0, 32733 | 2.95e-07 |
| w3k100 | 0.928 | 0.928 | 1.000 | 0.3%, 0.6% | 0.999 | 0, 0, 0 | 0, 0, 0 (same) | 2.09e-07 |
| w3k500 | 7.342 | 7.345 | 1.000 | 0.7%, 1.2% | 1.001 | 0, 0, 0 | 0, 0, 0 (same) | 8.50e-08 |
| y10 | 0.436 | 0.438 | 0.995 | 0.5%, 1.1% | 0.997 | 158475, 0, 8585 | 187306, 0, 8585 | 2.58e-08 |
| y100 | 0.565 | 0.572 | 0.988 | 0.2%, 0.5% | 0.990 | 224151, 0, 8585 | 289599, 0, 8585 | 3.54e-09 |

4 cases whose pairs differ; geometric mean A / B 0.997; slower beyond the spread: none; reading: adopt



The reading (plan): a class adopts if, over its cases whose pairs differ, the geometric mean of A / B is at most 1.00 and
no case's A is slower than its B by more than the larger spread. W3 on NEON converts no V pair under either price (both
"same"), so it does not count.

## 4. Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
tools/kathleen/submit.sh --time=06:00:00 -- run.sbatch '<build>' 'tools/helmholtz/ch9-0c2b-runs.sh <out>/avx512 ratios' \
    "EXTRA='--p2p avx2' tools/helmholtz/ch9-0c2b-runs.sh <out>/avx2 ratios"           # job 692634; ab: 692642
GATE=1 tools/helmholtz/ch9-0c2b-runs.sh <out>/neon ratios ab                         # locust
tools/helmholtz/ch9-0c2b-tables.py ratios <out>/avx512 <out>/avx2 <out>/neon; … ab …
```
