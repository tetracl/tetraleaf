# Helmholtz CH9.0c2b: the dipoles' prices

Record: `docs/helmholtz/tasks/CH9.0c2b.md`. Runs, 2026-12-15, ε 10⁻⁶ under the library's defaults (as
`tools/helmholtz/tasks/ch8-6-runs.sh` names them; the form's `DiagonalTolerance` stays the harness's `Fmm`, which the harness
has no option for), one rank per core:
- Kathleen jobs 692634 (the ratios, node-c11a-014) and 692642 (the A/B, node-c11a-011): AVX-512, and AVX2 by
  `--p2p avx2`; 40 × 1.
- locust: NEON, 72 × 1, the quiet gate on.
  - The ratios ran 06:54–07:08.
  - The A/B ran three times:
    - 07:10–07:18: overlapped the locust lane's builds; set aside unread (`ab-perturbed`);
    - 07:43–07:47: clean, but with the unmeasured P2L at ratio 1, which moved the X rule the wrong way (§3); superseded
      (`ab-p2l1`);
    - 08:08–08:13: the reading's run, with P2L at the P2P's ratio.

Raw outputs: `fmm-archive/{kathleen,locust}/ch9-0c2b/`. Tables: `tools/helmholtz/tasks/ch9-0c2b-tables.py ratios|ab`.

## 1. Summary

- **What a dipole costs.** In the FMM, on the same tree and pairs, a dipole costs:
  - P2P: 1.31 (AVX-512), 1.59 (AVX2) and 1.35 (NEON) times a charge on the complex path; 1.45, 1.28 and 1.32 on Yukawa.
  - P2M: 11.0, 11.0 and 11.3 on the complex path; 8.8, 8.7 and 8.2 on Yukawa. The dipole terms run the reference per
    source point, and the charges the batched kernel.
  - P2L: unmeasured. No level ran 10⁴ units, because the W/X rule converts nearly every X pair. It takes the P2P's ratio,
    which leaves the X rule's choice as the charges'.
- **No class adopts the measured prices** (the reading fixed in the plan):

  | class | evaluations, geometric mean A / B | slower beyond the spread |
  | --- | ---: | --- |
  | AVX-512 | 1.010 | W3 at kD 100 and 500 |
  | AVX2 | 0.994 | W3 at kD 500 |
  | NEON | 1.002 | none |

  The default stays `DipolePricing::Charges`, the prices before this task. `DipolePricing::Measured` (the ratios above)
  and `Named` are opt-in.
- **The choices move as priced, and the times do not.**
  - With the measured prices the V rule converts fewer pairs: W1 at kD 500 on NEON 105,249 against 137,130; W3 at kD 100
    on AVX-512 26,682 against 135,935.
  - The evaluations stay within −4.9 % and +4 %. At the far end, AVX2's W3 at kD 100 had a B spread of 17 % and
    AVX-512's W1 at kD 500 was 4 % slower.
  - Every A run is within ε, at most 3.6·10⁻⁷ at 10⁻⁶.
  - The near rules' charge prices were as good for dipoles here.
- **The large cost is the dipoles' P2M**, 8–11× a charge's per source point. A batched host dipole P2M (and P2L) is the
  follow-up with a measurable gain (question 2).

## 2. The ratios

`ratios`: the same case with `--sources charges` and `--sources dipoles`, three launches each, A B B A A B, on the binary
before the pricing code (cdd92846). The table "Work per level and kind" gives the median seconds per kind and level
with at least 10⁴ units, each the slowest rank's, and their ratio. The counts of the two settings agree on every level,
so the trees and pairs are the same.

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

- **The spread.** x86's complex-path P2M spreads by 1.27 (9.6–12.3), above the plan's 25 %:
  - W1 at p = 22–26 gives 12.1–12.3, W3 at p = 26 10.7, and p = 15 9.6–11.1;
  - so the ratio is not a function of the degree alone (the workload's points per leaf enter);
  - question 1 asks whether a fuller form is wanted later, which is moot while no class adopts.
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

- Kathleen ran binary 5803b1ed: the measured ratios with P2L at 1. On x86 A and B leave the same W and X entries in
  every case, so P2L's price did not enter there.
- NEON's reading run is binary ca4f40d3, with P2L at the P2P's ratio.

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
| w1k100 | 0.050 | 0.049 | 1.020 | 0.0%, 2.0% | 1.007 | 1307, 46, 717 | 2037, 46, 717 | 3.61e-07 |
| w1k500 | 1.382 | 1.376 | 1.004 | 1.0%, 1.2% | 1.007 | 105249, 0, 32733 | 137130, 0, 32733 | 2.95e-07 |
| w3k100 | 0.931 | 0.947 | 0.983 | 4.8%, 6.1% | 0.984 | 0, 0, 0 | 0, 0, 0 (same) | 2.09e-07 |
| w3k500 | 7.405 | 7.362 | 1.006 | 1.0%, 0.4% | 1.006 | 0, 0, 0 | 0, 0, 0 (same) | 8.50e-08 |
| y10 | 0.438 | 0.439 | 0.998 | 1.4%, 2.5% | 0.995 | 158475, 0, 8585 | 187306, 0, 8585 | 2.58e-08 |
| y100 | 0.560 | 0.569 | 0.984 | 0.5%, 1.1% | 0.980 | 224151, 0, 8585 | 289599, 0, 8585 | 3.54e-09 |

4 cases whose pairs differ; geometric mean A / B 1.002; slower beyond the spread: none; reading: keep Charges



The superseded NEON pass (07:43–07:47, P2L at 1): the X rule kept 3,280 X entries against 717 on W1 at kD 100. P2L priced
below P2P lowers X's crossover by 1/1.35, the wrong direction: the one measured level says dipole P2L costs 2.4× a
charge's. Its reading would have been "adopt", from an X rule moving the wrong way:

### locust neon, the superseded pass (P2L ratio 1)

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
tools/kathleen/submit.sh --time=06:00:00 -- run.sbatch '<build>' 'tools/helmholtz/tasks/ch9-0c2b-runs.sh <out>/avx512 ratios' \
    "EXTRA='--p2p avx2' tools/helmholtz/tasks/ch9-0c2b-runs.sh <out>/avx2 ratios"     # job 692634 (cdd92846)
# The same with `ab` (job 692642, binary 5803b1ed); with this branch's final binary
# `--dipole-prices measured` runs the ratios with P2L at the P2P's.
GATE=1 tools/helmholtz/tasks/ch9-0c2b-runs.sh <out>/neon ratios ab                   # locust (ab: ca4f40d3)
tools/helmholtz/tasks/ch9-0c2b-tables.py ratios <out>/avx512 <out>/avx2 <out>/neon; … ab …
```
