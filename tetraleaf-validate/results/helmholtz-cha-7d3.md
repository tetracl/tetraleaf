# Helmholtz CHA.7d3: the cost model's forms refitted

Record: `docs/helmholtz/tasks/CHA.7d3.md`. Branch `tbetcke/h-cha-7d3`; `main` at 1bb73c10. Roadmap: CHA.7d3 (CHA.7d2's
report §2.3, §4; questions 1–3 of PR #329, signed off 2026-12-11: "Q1-4 as recommended"). Machines: Kathleen (Xeon Gold
6248, AVX-512; 40 × 1 on one node, 2 × 40 on two in `test`), locust (Neoverse-V2, NEON; 72 × 1). Every run
`helmholtz_accuracy` in release, W1 at ε = 10⁻⁶, one thread per rank, `--work --levels --evaluations 3` (the last
evaluation's times), the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
--diagonal-build interpolated --pruning default --node-tables auto`) unless the stage names otherwise (`--m2l batched`,
`--m2l dense`, `--p2p avx2`), one setting per launch (`tools/helmholtz/cha-7d3-runs.sh`).

## Summary

- **The forms** (§1): the translations gain a term above a degree, h max(0, Q³ − K³) (K = 118 or 130: the
  translations out of or into a level of Q = 242 cost 5–7 Q³ against 4 Q³ below), and on x86 the same on the `top`
  M2M (out of level 2 into level 1); the diagonal form a step s q² per diagonal pair from q = 90; Batched and Dense a
  step s q⁴ from q = 18 (on x86's Batched a per-call term c q⁴ in its place); AVX2 a class of its own
  (`HELMHOLTZ_COSTS_AVX2`: x86's but P2P, 9.38 against 4.58 ns per interaction). Each term was adopted by the plan's
  rule (a quarter of its kind's time-weighted error on the fit set), before any verification run.
- **The fit** (§2): CHA.7d2's fit set and verification outputs with W1 at kD = 450, 650, 850, the matrix families at
  kD = 200 and 1000, AVX2 at 200 and 1000. Per kind or M2L family the time-weighted error falls from 0.007–0.220 to 0.005–0.070
  where a term was adopted.
- **The held-out verification** (§3, W1 at kD = 300 and 700, two launches each; no level of them at a degree of the
  fit set but p = 15, the floor, and p = 20): **within target on AVX-512 40 × 1 under the defaults in 3 of 4 launches
  (5.5–7.1 %; one 10.9 %), on Batched in 4 of 4 (6.5–7.5 %), and on AVX2 in 4 of 4 (4.4–6.1 %)**, against CHA.7d2's
  5–9 %, 12–44 % and 26 %. Outside: **Dense** on x86 (17–24 %, the modelled max over mean 0.09–0.14 off) and on NEON
  (9–22 %); **NEON** under the defaults (13–17 %) and Batched (8.8–11.4 %); **2 × 40** (13–19 %, CHA.7d2's 13–28 %).
- **What carries the rest** (§4): on NEON the diagonal form on the small levels of kD = 300 (M2L 1.21 of the measured,
  1.5–1.6 at kD ≤ 200 in the fit set): a cache effect in the level's size, which a term in the level's signatures per
  node models and the plan's time weighting did not adopt (question 2); on Dense the per-rank spread of a
  memory-bound family (M2L 0.80–1.43 by rank), not a count; on 2 × 40 the ranks of the second node, as at CHA.7d2.

## 1. The forms

`HelmholtzCosts`' forms after this task (q = p + 1 at the level's degree; Q and q the larger and smaller of a
translation's two levels'); new terms in bold:

| Kind | Per | α |
| --- | --- | --- |
| P2M, L2P, P2L, M2P | point | a + b q² |
| M2M, L2L | child | a + b Q³ + c q³ **+ h max(0, Q³ − K³)**; `top` Q³ **+ h' max(0, Q³ − K'³)** out of or into levels 0 and 1; `zero` between them |
| P2P | interaction | c (AVX2 its own) |
| M2L, RCR | V pair | b q³ |
| M2L, the diagonal form | box with a V row; V pair | a q² + b q³ per box; per diagonal pair a q² + b q³ **+ s q² where q ≥ K**, RCR's for the others |
| M2L, the waves | box with a V row; V pair | W (a q² + b) per box, c W per pair |
| M2L, Batched, Dense | V pair; level call | b q⁴ **+ s q⁴ where q ≥ K** per pair; **Batched c q⁴ per level call** (a rank with a V row on the level) |

`LevelCosts` gains `m2l_call` and `m2l_boxes(v_boxes)` (per box and per call); `helmholtz_costs(Isa::Avx2)` returns
`HELMHOLTZ_COSTS_AVX2`. No form reads anything but the level's degrees, its M2L and a rank's counts: the constants per
level stay the same on every rank, without communication.

## 2. The fit

`tools/helmholtz/cha-7d3-fit.py` per class on: CHA.7d2's fit stages (W1 kD = 50, 200, 1000; W3 kD = 500; Batched and
Dense at kD = 100) and its 40 × 1 and 72 × 1 verification outputs (W1 kD = 100, 500; Batched, Dense at kD = 500; both
launches); new, Kathleen job 690688 (node-c11a-047) and locust 20:38–20:42: W1 at kD = 450, 650, 850 (p by level
117, 65, 38, 24, 16; 163, 89, 50, 30, 20, 15; 208, 112, 62, 37, 23, 16), Batched and Dense at kD = 200 and 1000, AVX2
(`--p2p avx2`) at 200 and 1000 with CHA.7d2's `ver-avx2-500`. The diagonal form off (`fit-pw*`) stays out, as at
CHA.7d2. Weights 1 / seconds, constants non-negative (CHA.7d2's).

**The rule** (the plan's, set before the runs): a candidate term is adopted when it lowers its kind's measure
Σ |modelled − measured| / Σ measured by at least a quarter of CHA.7d2's form's value on the same fit set, greedily;
a threshold K takes the measured degree of least error. Four departures, all decided on the fit set before any
verification run (the record): the rule per M2L family (their rows share only RCR's constant, and the matrix families'
3,000 s hid the others); the candidate `diagonal_cache` (s q² per diagonal pair where the level's boxes × q² ≥ K)
after the fit set showed NEON's small-kD over-model in kD, not in q; Batched's and Dense's per-call and per-box terms
in slots of their own, with a step s q⁴ from q ≥ K added (the fit set's q = 16 and 18 differ by more than q⁴; K = 18
lies on the fine levels the held-out cases share with the fit set, so the verification tests the step's constants on
new trees, not its K); and the translations' term in Q, the larger of the two levels' q (the plan: the input's).

| class | kind or family | adopted | measure, CHA.7d2's form → refitted |
| --- | --- | --- | --- |
| x86 | M2M | hinge Q ≥ 118, `top` hinge Q ≥ 130 | 0.075 → 0.017 |
| x86 | L2L | hinge Q ≥ 130 | 0.220 → 0.029 |
| x86 | M2L, diagonal | step q ≥ 90 | 0.079 → 0.057 |
| x86 | M2L, Batched | per call | 0.049 → 0.028 |
| x86 | M2L, Dense | step q ≥ 18 | 0.007 → 0.005 |
| NEON | M2M | hinge Q ≥ 118 | 0.049 → 0.023 |
| NEON | L2L | hinge Q ≥ 118 | 0.164 → 0.030 |
| NEON | M2L, diagonal | step q ≥ 90 | 0.097 → 0.070 |
| NEON | M2L, Batched | step q ≥ 18 | 0.175 → 0.020 |
| NEON | M2L, Dense | step q ≥ 18 | 0.111 → 0.007 |
| AVX2 | P2P | its own (x86's measure on its rows 0.51) | 0.002 |
| AVX2 | P2M, L2P | x86's (x86's measure 0.007, 0.033: within 0.10) | – |

Not adopted: the regular steps, Batched's and Dense's per box, Dense per call, NEON's `top` hinge (0.0225 → 0.0148),
`diagonal_cache` (x86 0.0568 → 0.0563, NEON 0.0698 → 0.0638 after the q step). Unchanged: x86's P2L, M2P and waves
(no x86 fit run converts a W or X pair or runs the waves: CHA.7d2's `WX_COSTS_X86` and NEON's waves × 2.0), NEON's
waves (0.35, CHA.7d2 §2.2's form).

**The weights compared.** With each case weighed alike (`CASES=1`: weights also 1 / the kind's seconds in the file,
the measure per file then the mean; `~/projects/fmm-archive/fits/cha-7d3/fit-cases.txt`) the rule adopts on NEON
`diagonal_cache` at boxes × q² ≥ 1.73 × 10⁶ (0.156 → 0.097 per case) instead of the q step, and on x86 neither the
diagonal step nor the `top` hinge (0.0407 → 0.0267, under a quarter of 0.058); it moves NEON's waves constant from 1.76 to
0.48 on one 0.07 s row. The plan's weights were kept.

Per fit file, the model's seconds over the measured (Σ over the rows; two launches summed where CHA.7d2's ran two):

| class | file | Σ | M2L | translations |
| --- | --- | ---: | ---: | ---: |
| x86 | fit-w1-50 | 0.908 | 1.101 | 0.897 |
| x86 | fit-w1-200 | 1.040 | 1.110 | 1.002 |
| x86 | fit-w1-450 | 0.994 | 0.984 | 1.002 |
| x86 | fit-w1-650 | 0.998 | 1.003 | 1.000 |
| x86 | fit-w1-850 | 0.999 | 0.993 | 1.006 |
| x86 | fit-w1-1000 | 1.021 | 1.029 | 1.003 |
| x86 | fit-w3-500 | 0.965 | 0.997 | 0.993 |
| x86 | fit-bat-100, 200, 1000 | 1.044, 1.020, 1.005 | 1.073, 1.038, 1.008 | 1.017, 1.016, 0.993 |
| x86 | fit-den-100, 200, 1000 | 1.050, 0.987, 0.995 | 1.061, 0.989, 0.996 | 0.977, 0.994, 0.985 |
| x86 | ver-w1-100, 500 (CHA.7d2's) | 1.012, 1.000 | 1.143, 0.980 | 0.966, 1.018 |
| x86 | ver-bat-500, ver-den-500 (CHA.7d2's) | 0.974, 1.003 | 0.957, 1.002 | 1.017, 1.015 |
| NEON | fit-w1-50 | 1.125 | 1.501 | 0.989 |
| NEON | fit-w1-200 | 1.192 | 1.565 | 1.032 |
| NEON | fit-w1-450 | 1.030 | 1.052 | 0.994 |
| NEON | fit-w1-650 | 1.028 | 1.029 | 1.039 |
| NEON | fit-w1-850 | 0.998 | 0.984 | 0.996 |
| NEON | fit-w1-1000 | 0.993 | 0.983 | 1.002 |
| NEON | fit-w3-500 | 0.891 | 0.884 | 0.974 |
| NEON | fit-bat-100, 200, 1000 | 0.827, 0.979, 1.003 | 0.779, 0.963, 1.004 | 0.840, 0.998, 0.998 |
| NEON | fit-den-100, 200, 1000 | 1.138, 1.095, 0.993 | 1.172, 1.120, 0.995 | 0.916, 0.961, 0.980 |
| NEON | ver-w1-100, 500 (CHA.7d2's) | 1.188, 1.010 | 1.603, 1.009 | 1.021, 1.018 |
| NEON | ver-bat-500, ver-den-500 (CHA.7d2's) | 0.985, 0.999 | 0.982, 0.999 | 1.015, 1.006 |

### 2.1 The constants (ns, one rank per core)

| constant | x86 (AVX-512; AVX2 but P2P) | NEON |
| --- | --- | --- |
| P2M [a, b] | 247.9, 1.930 | 116.7, 0.818 |
| L2P [a, b] | 322.2, 4.394 | 272.0, 1.923 |
| P2L [a, b] | 339, 7.85 (`WX_COSTS_X86`) | 0, 5.530 |
| M2P [a, b] | 274, 26.4 (`WX_COSTS_X86`) | 2387, 1.453 |
| M2M [a, b, c, top, zero] | 2980, 2.462, 5.864, 2.297, 430.4 | 2115, 1.013, 1.566, 1.308, 397.2 |
| M2M above [h, K, h', K'] | 1.105, 118, 3.520, 130 | 0.254, 118, 0, – |
| L2L [a, b, c, top, zero] | 6504, 3.865, 0, 2.355, 5349 | 796.3, 1.274, 1.695, 0.877, 6701 |
| L2L above [h, K, h', K'] | 3.995, 130, 0, – | 1.305, 118, 0, – |
| P2P | 4.580 (AVX2 9.377) | 11.24 |
| RCR per pair b | 2.339 | 2.748 |
| diagonal per box [a, b] | 916.1, 1.734 | 0, 6.740 |
| diagonal per pair [a, b]; step [s, K] | 9.848, 0.5357; 33.42, 90 | 17.64, 0.2412; 29.85, 90 |
| waves [a, b, c] | 3.515, 0, 0 (NEON's × 2.0) | 1.757, 0, 0 |
| Batched b; step [s, K]; per call c | 1.160; –; 567.1 | 0.9233; 0.3929, 18; – |
| Dense b; step [s, K] | 6.053; 0.5884, 18 | 2.015; 0.5085, 18 |

## 3. The verification

The branch's binary with the constants above (61fe80d2), nothing of it in the fit. Kathleen jobs 690689 and 690691
(40 × 1, node-c11a-005; the second launch after the first), 690690 and 690692 (2 × 40, node-c11a-[041,047]); locust
21:03–21:04 and 21:10–21:11, each launch after a gate (1-minute load below 3 and no other build or test for three
minutes; the first attempt, launched 20:50–20:53, overlapped another job's build on the node, load 97, and was stopped and
discarded). "Deviation": the largest |modelled − measured| / measured over the ranks, the measured a rank's level-call
seconds of the last evaluation less its diagonal barriers. Each cell: the first launch / the second. Every checksum
equals across the launches of a case, and 2 × 40's equal 40 × 1's.

| class | layout | stage | net max s | measured max / mean | modelled max / mean | deviation | modelled / measured, Σ | within target |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| AVX-512 | 40 × 1 | W1 kD = 300 | 0.6944 / 0.7174 | 1.136 / 1.159 | 1.160 / 1.160 | 0.055 / 0.071 | 0.967 / 0.954 | yes / yes |
| AVX-512 | 40 × 1 | W1 kD = 700 | 5.0849 / 5.0874 | 1.161 / 1.162 | 1.209 / 1.209 | 0.109 / 0.060 | 1.013 / 1.014 | no / yes |
| AVX-512 | 40 × 1 | Batched kD = 300 | 0.7801 / 0.7785 | 1.178 / 1.173 | 1.178 / 1.178 | 0.065 / 0.066 | 0.993 / 0.991 | yes / yes |
| AVX-512 | 40 × 1 | Batched kD = 700 | 6.3891 / 6.3262 | 1.159 / 1.146 | 1.155 / 1.155 | 0.075 / 0.072 | 1.014 / 1.013 | yes / yes |
| AVX-512 | 40 × 1 | Dense kD = 300 | 0.9610 / 0.9549 | 1.257 / 1.255 | 1.344 / 1.344 | 0.236 / 0.228 | 1.026 / 1.030 | no / no |
| AVX-512 | 40 × 1 | Dense kD = 700 | 14.551 / 14.532 | 1.192 / 1.193 | 1.054 / 1.054 | 0.179 / 0.173 | 0.976 / 0.978 | no / no |
| AVX-512 | 2 × 40 | W1 kD = 300 | 0.4031 / 0.4107 | 1.222 / 1.235 | 1.223 / 1.223 | 0.167 / 0.192 | 0.943 / 0.935 | no / no |
| AVX-512 | 2 × 40 | W1 kD = 700 | 2.9350 / 2.9480 | 1.245 / 1.249 | 1.277 / 1.277 | 0.126 / 0.129 | 1.002 / 1.000 | no / no |
| AVX2 | 40 × 1 | W1 kD = 300 | 0.9092 / 0.9069 | 1.115 / 1.113 | 1.122 / 1.122 | 0.061 / 0.061 | 0.962 / 0.962 | yes / yes |
| AVX2 | 40 × 1 | W1 kD = 700 | 6.1567 / 6.1431 | 1.152 / 1.153 | 1.190 / 1.190 | 0.044 / 0.046 | 1.005 / 1.008 | yes / yes |
| NEON | 72 × 1 | W1 kD = 300 | 0.3144 / 0.3150 | 1.141 / 1.138 | 1.169 / 1.169 | 0.171 / 0.165 | 1.116 / 1.111 | no / no |
| NEON | 72 × 1 | W1 kD = 700 | 2.1244 / 2.1287 | 1.141 / 1.135 | 1.210 / 1.210 | 0.134 / 0.127 | 1.044 / 1.036 | no / no |
| NEON | 72 × 1 | Batched kD = 300 | 0.6806 / 0.6748 | 1.167 / 1.162 | 1.117 / 1.117 | 0.088 / 0.110 | 1.032 / 1.036 | yes / no |
| NEON | 72 × 1 | Batched kD = 700 | 3.8978 / 3.9441 | 1.163 / 1.169 | 1.182 / 1.182 | 0.114 / 0.113 | 1.056 / 1.049 | no / no |
| NEON | 72 × 1 | Dense kD = 300 | 1.0831 / 1.0969 | 1.109 / 1.120 | 1.135 / 1.135 | 0.095 / 0.089 | 1.044 / 1.041 | yes / yes |
| NEON | 72 × 1 | Dense kD = 700 | 6.2313 / 6.2274 | 1.138 / 1.130 | 1.182 / 1.182 | 0.222 / 0.100 | 1.039 / 1.032 | no / no |

Per class and layout over both launches (`cha-7d3-tables.py`, "Per class and layout"): AVX-512 40 × 1 7 of 12 within
(the defaults and Batched 7 of 8, largest 0.109; Dense 0 of 4, 0.236), AVX2 4 of 4 (0.061), NEON 3 of 12 (0.222), 2 × 40
0 of 4 (0.192).

### 3.1 Per kind

The model's seconds over the measured, summed over the ranks, and in parentheses the smallest and largest over the ranks
(second launches; "uncounted": P2L calls timed on levels whose leaves hold no X pair, which no count holds):

| class | layout | stage | P2M | M2M | M2L | L2L | L2P | P2P |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | 40 × 1 | W1 kD = 300 | 0.96 (0.94–0.98) | 1.09 (1.04–1.15) | 0.88 (0.84–0.94) | 1.04 (0.93–1.10) | 1.00 (0.98–1.02) | 1.00 (0.98–1.03) |
| AVX-512 | 40 × 1 | W1 kD = 700 | 0.94 (0.93–0.95) | 1.06 (1.03–1.08) | 1.02 (0.95–1.10) | 1.02 (0.92–1.09) | 0.99 (0.97–1.00) | 0.98 (0.98–0.99) |
| AVX-512 | 40 × 1 | Batched kD = 300 | 0.96 (0.93–0.97) | 1.07 (1.04–1.11) | 0.98 (0.87–1.08) | 1.04 (0.93–1.10) | 0.97 (0.91–1.12) | 0.99 (0.97–1.01) |
| AVX-512 | 40 × 1 | Batched kD = 700 | 0.94 (0.93–0.96) | 1.05 (1.01–1.07) | 1.02 (0.93–1.12) | 1.01 (0.91–1.09) | 0.97 (0.90–1.06) | 0.97 (0.96–1.02) |
| AVX-512 | 40 × 1 | Dense kD = 300 | 0.96 (0.93–0.97) | 1.08 (1.04–1.14) | **1.05 (0.86–1.43)** | 1.04 (0.99–1.10) | 0.98 (0.90–1.06) | 0.99 (0.97–1.06) |
| AVX-512 | 40 × 1 | Dense kD = 700 | 0.94 (0.93–0.96) | 1.06 (1.01–1.08) | **0.97 (0.80–1.22)** | 1.01 (0.91–1.08) | 0.94 (0.86–1.08) | 0.97 (0.93–1.03) |
| AVX-512 | 2 × 40 | W1 kD = 300 | 0.96 (0.93–0.99) | 1.12 (1.08–1.17) | **0.86 (0.67–1.03)** | **0.97 (0.59–1.16)** | 1.00 (0.97–1.04) | 1.01 (0.97–1.05) |
| AVX-512 | 2 × 40 | W1 kD = 700 | 0.94 (0.92–0.96) | 1.09 (0.97–1.16) | 1.00 (0.82–1.23) | 0.99 (0.83–1.14) | 0.98 (0.96–1.00) | 0.98 (0.98–0.99) |
| AVX2 | 40 × 1 | W1 kD = 300 | 0.96 (0.94–0.97) | 1.09 (1.04–1.17) | 0.89 (0.83–0.93) | 1.05 (0.92–1.12) | 1.01 (0.98–1.03) | 0.99 (0.98–1.01) |
| AVX2 | 40 × 1 | W1 kD = 700 | 0.94 (0.93–0.95) | 1.06 (1.02–1.10) | 1.02 (0.95–1.10) | 1.02 (0.92–1.09) | 0.98 (0.97–0.99) | 0.98 (0.97–1.00) |
| NEON | 72 × 1 | W1 kD = 300 | 1.02 (0.98–1.05) | 1.05 (1.01–1.13) | **1.21 (1.05–1.34)** | 1.01 (0.88–1.08) | 1.06 (1.02–1.10) | 1.02 (1.00–1.03) |
| NEON | 72 × 1 | W1 kD = 700 | 1.03 (0.96–1.05) | 1.05 (1.02–1.12) | 1.04 (0.91–1.19) | **1.07 (0.79–1.27)** | 1.09 (1.05–1.12) | 1.03 (1.01–1.04) |
| NEON | 72 × 1 | Batched kD = 300 | 1.01 (0.96–1.05) | 1.04 (0.99–1.14) | 1.04 (0.98–1.14) | 1.00 (0.90–1.07) | 1.03 (0.92–1.09) | 1.01 (0.99–1.02) |
| NEON | 72 × 1 | Batched kD = 700 | 1.03 (0.95–1.05) | 1.05 (1.02–1.11) | 1.06 (1.00–1.13) | **1.06 (0.77–1.26)** | 1.07 (1.03–1.11) | 1.02 (1.00–1.03) |
| NEON | 72 × 1 | Dense kD = 300 | 0.96 (0.88–1.02) | 1.00 (0.94–1.11) | 1.05 (0.99–1.10) | 1.00 (0.90–1.06) | 0.90 (0.79–1.03) | 1.00 (0.98–1.02) |
| NEON | 72 × 1 | Dense kD = 700 | 1.02 (0.97–1.05) | 1.04 (1.00–1.10) | 1.03 (0.97–1.11) | **1.07 (0.81–1.24)** | 1.01 (0.96–1.07) | 1.01 (0.99–1.02) |

## 4. The reading, and what carries the differences

The plan's reading (CHA.7d2's): a case is within target when every rank's modelled compute lies within 10 % of its
measured compute net of the barriers and the modelled max over mean within 0.05 of the measured, per launch.

- **AVX-512 and AVX2 at 40 × 1, the defaults and Batched**: 11 of 12 launches within (4.4–7.5 %); the one outside is
  W1 at kD = 700's first launch (10.9 %, 6.0 % in the second). The `top` translations no longer carry the busiest
  ranks (M2M 1.05–1.09 summed, 1.01–1.17 by rank, against CHA.7d2's 1.06–1.12 and 0.96–1.28). AVX2's P2P, at 0.50 of the measured
  under x86's constants, is 0.98–0.99. Batched's 1.42 of CHA.7d2 is 0.98–1.02.
- **Dense** (x86 17–24 %, NEON 9–22 %): the totals are within 5 % (0.98–1.04), the per-rank M2L spreads (x86
  0.80–1.43): Dense's q⁴ matrices are read from memory by every rank of the node at once, and a rank's share of that
  bandwidth follows its neighbours, not its counts. No per-level form holds it; Dense is not a default at ε = 10⁻⁶
  (the defaults run it on no level of these cases).
- **NEON under the defaults** (W1 13–17 %): at kD = 300 the M2L is 1.21 of the measured (1.05–1.34 by rank), the small
  diagonal levels (levels 2–4 at p = 83, 47, 29, of 64, 512 and 3,776 boxes) costing per pair what the fit set's
  kD ≤ 200 levels cost: about 11 q² per pair less than the same q on the large levels of kD ≥ 450. The level's
  signatures per node (its boxes with a V row, summed over the ranks, × q²) below about 1.7 × 10⁶ values (some 56 MB of
  complex pairs, against the Grace's 114 MB L3) are the feature (§2's comparison: the case-weighted fit takes it); the time-weighted rule did not. At kD = 700, and on Batched
  and Dense at 700, L2L by rank (0.77–1.27) carries it: L2L into the coarse levels on the ranks that own them.
- **2 × 40** (13–19 %; CHA.7d2's 13–28 %): the totals 0.94–1.00, the spread on the second node's ranks (M2L 0.67–1.23,
  L2L 0.59–1.17 by rank), as CHA.7d2 §4 found (a rank of the second node slower on every kind at small kD); not a form.

## 5. Questions (the PR's)

Signed off 2026-12-11 on PR #330, the user: "Q1-3 as recommended, merge when green".

1. The refitted model as CHA.7e's input, with its deviations stated per class (AVX-512 and AVX2 40 × 1 within 4–8 %
   under the defaults and Batched, one launch at 10.9 %; NEON 13–17 %; 2 × 40 13–19 %; Dense 9–24 %)? Recommended:
   yes; CHA.7e measures the busiest rank's modelled and measured compute against the cut by points itself.
2. NEON's small diagonal levels (the L3 term in the level's signatures per node, adopted by the case-weighted fit, not by
   the plan's): a task off the priority list (CHA.7d5: the term fitted and verified held out, with the case weights
   compared), or into CHA.7d3 now? Recommended: CHA.7d5 off the list; the cut's balance on NEON at kD ≤ 300 is the
   case it would move.
3. Dense's per-rank spread and 2 × 40's second node stated as the model's limits (no form), with no task?
   Recommended.

## 6. Constraints and calibrations

- Constraint 1: no file of Laplace's paths changed (`cost.rs`, `LevelCounts` untouched; `cost/helmholtz.rs`,
  `helmholtz/` and the harness are Helmholtz's); no D9 runs.
- Constraint 2: the model is read after the evaluation by the harness alone; every checksum of the verification equals
  across its launches, and 2 × 40's 40 × 1's.
- Constraint 9: constants per machine class, AVX2 now its own (`helmholtz_costs(Isa::Avx2)`).
- Calibrations: none re-opened (no default changed). The constants were measured under the defaults of 2026-12-11.

## Reproduction

`tools/helmholtz/cha-7d3-runs.sh <binary> <out-dir> <ranks> <stages>` (fit: `fit-w1-450 fit-w1-650 fit-w1-850
fit-bat-200 fit-bat-1000 fit-den-200 fit-den-1000 fit-avx2-200 fit-avx2-1000`, the last two on Kathleen only;
verification: `ver-w1-300 ver-w1-700 ver-bat-300 ver-bat-700 ver-den-300 ver-den-700 ver-avx2-300 ver-avx2-700`, AVX2 on
Kathleen only, `ver-w1-*` also at 2 × 40) on Kathleen inside `run.sbatch` (`--exclude=node-c11b-004,node-c11b-013`;
2 × 40 with `--qos=test --nodes=2`) and on locust through a quiet gate; `tools/helmholtz/cha-7d3-fit.py <fit outputs>`
for §2 (with CHA.7d2's fit and verification outputs; `CASES=1` for the comparison), `tools/helmholtz/cha-7d3-tables.py
<out-dirs>` for §3. Raw outputs: `~/projects/fmm-archive/{kathleen,locust}/cha-7d3/`, the fits'
`~/projects/fmm-archive/fits/cha-7d3/`.
