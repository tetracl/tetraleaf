# Helmholtz CHA.7d2: the Helmholtz cost model's constants

Record: `docs/helmholtz/tasks/CHA.7d2.md`. Branch `tbetcke/h-cha-7d2`; `main` at dec4a6a7. Review 2026-12-03, L10.
Machines: Kathleen (Xeon Gold 6248, AVX-512; 40 × 1 on one node, 2 × 40 on two in `test`), locust (Neoverse-V2, NEON;
72 × 1). Every run `helmholtz_accuracy` in release, W1 or W3 at ε = 10⁻⁶, one thread per rank, `--work --levels
--evaluations 3` (the last evaluation's times), the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost
--near-wx cost --diagonal-build interpolated --pruning default --node-tables auto`) unless the stage names otherwise,
one setting per launch (`tools/helmholtz/tasks/cha-7d2-runs.sh`).

## Summary

- **The model.** `HelmholtzCosts` (`tetraleaf_exec::helmholtz`, in `cost/helmholtz.rs`): per machine class 29
  constants of fixed forms in q = p + 1 (leaf operators a + b q², translations a + b Q³ + c q³ with a `top` form for
  the translations out of levels 0 and 1, P2P per interaction, M2L by the family on the level: RCR b q³ per pair, the
  diagonal form per box and per pair, the waves per box in W q², Batched and Dense b q⁴ per pair).
  `HelmholtzFmm::level_costs` turns them into each level's constants from its degrees and the M2L that runs there;
  with `level_counts` a rank's compute is Σ_l Σ_k α_{l,k} c_{l,k}. No output reads it (CHA.7e will).
- **The fit** (§2): on the stages under the defaults, W1 at kD = 50, 200, 1000, W3 at kD = 500 and W1 at kD = 100
  with Batched and with Dense, per class by weighted least squares on the per-(level, kind) times (the M2L net of the
  diagonal form's barriers). Per kind the time-weighted error is 0.7–6.7 % but for L2L (17–22 %) and locust's M2L
  (24 %).
- **The verification** (§3, nothing of it in the fit). **AVX-512 at 40 × 1 reproduces every rank's compute within
  5.3–9.2 %** (W1 at kD = 100 and 500, two launches each; the model's total 0.997–1.005 of the measured), its max
  over mean 0.035–0.065 above the measured. Outside the plan's 10 %: **AVX-512 at 2 × 40 (13–28 %), NEON (8–12 % at
  kD = 500, 25–26 % at kD = 100), AVX2 on x86's constants (26 %, its P2P at half AVX-512's speed), and the matrix
  families at kD = 500 (Batched 12–44 %, Dense 26–27 %)**. The causes are named per level and kind in §4.
- **The reading** (set in the plan): within target on AVX-512 at 40 × 1 in the first launch of each case and on NEON
  W1 at kD = 500 in the second; every other case outside it. Questions 1–4 of the PR ask how to go on (§5).

## 1. The model

`HelmholtzCosts`' forms, q = p + 1 at the level's degree (`HelmholtzOperator::degree`; the translations at
`translation_degree`, 0 on levels 0 and 1, which hold no expansion of their own):

| Kind | Count (CHA.7d1's `level_counts`) | α per unit |
| --- | --- | --- |
| P2M, L2P | the leaf's source, target points | a + b q² |
| P2L, M2P | X pairs × source points, W pairs × target points | a + b q² |
| M2M (row of the parent level l) | children, on l + 1 | `translation`: a + b Q³ + c q³, Q, q the larger and smaller of the two levels' q; `top` Q³ where one level has p = 0; `zero` where both have |
| L2L (row of the child level l) | children, parent on l − 1 | as M2M (0 on level 0) |
| P2P | near interactions | c (`V_P2P_POTENTIAL_SHARE` of it without gradients) |
| M2L, RCR | V pairs | b q³ |
| M2L, the diagonal form | boxes with a V row; V pairs | per box a q² + b q³; per pair s (a q² + b q³) + (1 − s) RCR's, s the level's share of diagonal pairs (the agreed `diagonal_shapes`) |
| M2L, the waves | boxes with a V row; V pairs | per box W (a q² + b), per pair c W, W the waves per direction |
| M2L, Batched; Dense (and Classes) | V pairs | b q⁴ |

A level call that does no work (a pruned level, an M2L left out; `HelmholtzOperator::skips`) has constant 0. The
model's levels are the FMM's, the same on every rank (`check_level_counts` asserts the bits agreed over the ranks).

## 2. The fit

`tools/helmholtz/cha-7d2-fit.py` on the fit set, per class, weights 1 / seconds (the rows carrying the time decide;
weights 1 / seconds² made every kind worse but L2L, §2.3), coefficients kept non-negative. Kathleen job 690662
(node-c11a-007), locust 2026-12-11 18:55–19:00 (load 1.6 before).

| class | stage | N | kD | p by level | evaluate s | modelled / measured, Σ | M2L's share | M2L modelled / measured |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| x86 | fit-w1-50 | 19,895 | 50 | 0×2, 22, 15 | 0.02 | 0.878 | 0.43 | 1.032 |
| x86 | fit-w1-200 | 318,310 | 200 | 0×2, 59, 35, 22, 15 | 0.30 | 1.044 | 0.43 | 1.091 |
| x86 | fit-w1-1000 | 7,957,748 | 1000 | 0×2, 241, 129, 71, 41, 26, 17 | 12.52 | 0.983 | 0.46 | 0.996 |
| x86 | fit-w3-500 | 10⁶ | 500 | 0×2, 129, 71, 41, 26 | 4.39 | 0.982 | 0.47 | 0.970 |
| x86 | fit-bat-100 | 79,578 | 100 | 0×2, 35, 22, 15 | 0.15 | 1.006 | 0.74 | 1.016 |
| x86 | fit-den-100 | 79,578 | 100 | 0×2, 35, 22, 15 | 0.31 | 1.004 | 0.87 | 1.007 |
| NEON | fit-w1-50 | 19,895 | 50 | 0×2, 22, 15 | 0.01 | 1.102 | 0.25 | 1.416 |
| NEON | fit-w1-200 | 318,310 | 200 | 0×2, 59, 35, 22, 15×2 | 0.18 | 1.199 | 0.31 | 1.578 |
| NEON | fit-w1-1000 | 7,957,748 | 1000 | 0×2, 241, 129, 71, 41, 26, 17, 15 | 6.21 | 0.983 | 0.58 | 0.982 |
| NEON | fit-w3-500 | 10⁶ | 500 | 0×2, 129, 71, 41, 26 | 7.43 | 0.887 | 0.92 | 0.877 |
| NEON | fit-bat-100 | 79,578 | 100 | 0×2, 35, 22, 15×2 | 0.12 | 1.026 | 0.76 | 1.040 |
| NEON | fit-den-100 | 79,578 | 100 | 0×2, 35, 22, 15×2 | 0.13 | 1.019 | 0.81 | 1.025 |

("Σ" over the run's levels, kinds and ranks; the seconds summed over the ranks.) Per kind, Σ |modelled − measured| /
Σ measured over the fit set: x86 P2M 0.025, M2M 0.062, M2L 0.067, L2L 0.221, L2P 0.023, P2P 0.061; NEON P2M 0.007,
M2M 0.042, M2L 0.235, P2L 0.016, L2L 0.171, L2P 0.025, M2P 0.043, P2P 0.007.

### 2.1 The constants (ns, one rank per core)

| constant | x86 (AVX-512) | NEON |
| --- | --- | --- |
| P2M [a, b] | 141.3, 2.106 | 122.9, 0.791 |
| L2P [a, b] | 70.1, 4.998 | 229.2, 2.052 |
| P2L [a, b] | 339, 7.85 (`WX_COSTS_X86`) | 1414, 0 |
| M2P [a, b] | 274, 26.4 (`WX_COSTS_X86`) | 3028, 0 |
| M2M [a, b, c, top, zero] | 9624, 3.894, 0, 4.200, 367 | 5736, 1.388, 0, 1.386, 306 |
| L2L [a, b, c, top, zero] | 0, 4.475, 0, 2.428, 4248 | 1858, 1.926, 0, 0.962, 5851 |
| P2P | 4.658 | 11.16 |
| RCR per pair b | 6.817 | 2.341 |
| diagonal per box [a, b] | 1080, 1.068 | 0, 18.45 |
| diagonal per pair [a, b] | 0, 0.7133 | 12.92, 0.1501 |
| waves [a, b, c] | 3.515, 0, 0 (NEON's × 2.0) | 1.757, 0, 0 |
| Batched b | 2.139 | 1.284 |
| Dense b | 5.733 | 1.740 |

Two x86 rows are not fitted: no x86 run of the fit set converted a W or an X pair (the near rules took them all) or
ran the waves (the time rule took every such level to the diagonal form). P2L and M2P take CH4.0d3's `WX_COSTS_X86`
(one rank × 40 threads, thread-ns: the same unit at one thread per core); the waves take NEON's constant × 2.0, the
median of the two machines' ratio of the waves' time per box W q² on the six levels both ran with the diagonal form
off (Kathleen job 690663, locust 19:01–19:06: 1.42, 1.83, 1.89, 2.10, 2.35, 2.95).

### 2.2 What the fit left out: the diagonal form off

The stages `fit-pw-200`, `fit-pw-1000` and `fit-pw3-500` (the diagonal form off) run the waves and RCR on the
high-frequency levels, where the defaults run the diagonal form. They were added to the fit set before any verification
run (for x86's waves and RCR, which the defaults do not run) and then not fitted: their waves cost per box W q² rises
with the level's κ (Kathleen 1.7–9.3 ns, locust 0.4–6.0 ns from the finest to the coarsest level), because on the
coarse levels each rank converts every source box of its V lists (replicated on the top levels), which no count per V
box holds; and RCR by pairs at q ≥ 72 is memory-bound (locust 0.62–1.72 of a q³ fit). Fitted with them, NEON's M2L
error rose from 0.235 to 0.351. They serve the x86 waves' ratio above alone.

### 2.3 Where the fit is weak

- **NEON's diagonal levels at small kD.** At the same degree a diagonal pair costs 1.4–1.6× more at kD = 1000 than at
  kD ≤ 200 on locust (q = 23: 9.1 k ns per pair at kD = 200, against 13–15 k ns expected from kD = 1000's levels), and
  the fit, weighted by time, follows kD = 1000: the model's M2L is 1.42–1.58 of the measured at kD = 50 and 200. On
  Kathleen the same comparison is within 0.83–1.14.
- **The translations at the largest degrees.** L2L into level 3 at kD = 1000 (q = 242 → 130) costs 7.2 Q³ against
  about 4.0 Q³ on the levels below; the `top` translations (out of levels 0 and 1) grow faster than Q³ between
  Q = 60 and 242 (1.9, 2.4, 5.3 Q³ at Q = 60, 130, 242 on Kathleen's M2M).

## 3. The verification

The branch's binary with the fitted constants (c4989cc9, `--work`'s per-rank table), nothing of it in the fit. Kathleen
jobs 690671 (40 × 1, node-c11a-051) and 690672 (2 × 40, node-c11a-[009,011]); locust 19:23–19:27. The first launch of
each case (the binary of 3f43b879: the same constants, without the per-rank table) in jobs 690666 (node-c11a-076) and
690667 (node-c11a-[081-082]) and on locust 19:20–19:22. "Deviation": the largest |modelled − measured| / measured over the ranks, the measured a rank's level-call
seconds of the last evaluation less its diagonal barriers.

| class | layout | stage | net max s | measured max / mean | modelled max / mean | deviation | modelled / measured, Σ | within target |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| AVX-512 | 40 × 1 | W1 kD = 100 | 0.0582 / 0.0600 | 1.142 / 1.172 | 1.207 / 1.207 | 0.074 / 0.092 | 1.005 / 1.001 | no / yes |
| AVX-512 | 40 × 1 | W1 kD = 500 | 2.197 / 2.253 | 1.147 / 1.169 | 1.204 / 1.204 | 0.053 / 0.058 | 1.003 / 0.997 | no / yes |
| AVX-512 | 2 × 40 | W1 kD = 100 | 0.0390 / 0.0398 | 1.313 / 1.280 | 1.258 / 1.258 | 0.206 / 0.281 | 0.923 / 0.881 | no / no |
| AVX-512 | 2 × 40 | W1 kD = 500 | 1.287 / 1.318 | 1.210 / 1.230 | 1.276 / 1.276 | 0.146 / 0.129 | 0.957 / 0.949 | no / no |
| AVX2 | 40 × 1 | W1 kD = 500, `--p2p avx2` | 2.833 / 2.890 | 1.139 / 1.159 | 1.204 / 1.204 | 0.261 / 0.261 | 0.773 / 0.771 | no / no |
| AVX-512 | 40 × 1 | W1 kD = 500, Batched | 3.712 / 3.701 | 1.152 / 1.163 | 1.109 / 1.109 | 0.416 / 0.435 | 1.302 / 1.318 | no / no |
| AVX-512 | 40 × 1 | W1 kD = 500, Dense | 11.61 / 11.65 | 1.242 / 1.255 | 1.069 / 1.069 | 0.267 / 0.270 | 0.889 / 0.895 | no / no |
| NEON | 72 × 1 | W1 kD = 100 | 0.0296 / 0.0296 | 1.322 / 1.319 | 1.314 / 1.314 | 0.259 / 0.253 | 1.177 / 1.175 | no / no |
| NEON | 72 × 1 | W1 kD = 500 | 1.135 / 1.116 | 1.146 / 1.128 | 1.184 / 1.184 | 0.083 / 0.120 | 1.000 / 1.000 | yes / no |
| NEON | 72 × 1 | W1 kD = 500, Batched | 3.678 / 3.751 | 1.165 / 1.177 | 1.137 / 1.137 | 0.147 / 0.115 | 1.088 / 1.077 | no / no |
| NEON | 72 × 1 | W1 kD = 500, Dense | 6.139 / 6.149 | 1.100 / 1.109 | 1.134 / 1.134 | 0.260 / 0.260 | 0.787 / 0.792 | no / no |

(each cell: the second launch / the first.) The two launches of a case differ by up to 4 points of deviation and 0.03
of measured max over mean: the noise of one evaluation's per-rank times.

### 3.1 Per kind

The model's seconds over the measured, summed over the ranks, and in parentheses the smallest and largest over the ranks
(second launches; "uncounted": level calls timed on leaves without the kind's points, which no count holds):

| class | layout | stage | P2M | M2M | M2L | L2L | L2P | M2P | P2P |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | 40 × 1 | W1 kD = 100 | 0.90 (0.85–0.95) | 1.06 (0.96–1.24) | 1.11 (1.00–1.26) | 1.01 (0.94–1.12) | 0.77 (0.66–0.98) | – | 0.94 (0.91–0.96) |
| AVX-512 | 40 × 1 | W1 kD = 500 | 0.95 (0.94–0.96) | 1.11 (1.02–1.26) | 0.94 (0.87–1.00) | 1.13 (1.03–1.24) | 1.01 (0.99–1.03) | – | 1.04 (1.03–1.10) |
| AVX-512 | 2 × 40 | W1 kD = 100 | 0.88 (0.79–0.95) | 1.04 (0.92–1.35) | 0.96 (0.77–1.24) | 1.00 (0.90–1.13) | 0.75 (0.61–0.94) | – | 0.89 (0.78–0.94) |
| AVX-512 | 2 × 40 | W1 kD = 500 | 0.95 (0.93–0.96) | 1.07 (0.97–1.30) | 0.88 (0.73–1.07) | 1.06 (0.87–1.22) | 1.00 (0.96–1.11) | – | 1.03 (1.02–1.04) |
| AVX2 | 40 × 1 | W1 kD = 500 | 0.95 (0.94–0.96) | 1.11 (1.02–1.25) | 0.93 (0.87–1.00) | 1.12 (1.02–1.23) | 1.01 (1.00–1.10) | – | **0.50** (0.49–0.50) |
| AVX-512 | 40 × 1 | Batched | 0.95 (0.94–0.96) | 1.12 (1.02–1.28) | **1.42** (1.26–1.64) | 1.13 (1.05–1.23) | 1.00 (0.94–1.04) | – | 1.02 (1.01–1.03) |
| AVX-512 | 40 × 1 | Dense | 0.96 (0.94–1.00) | 1.12 (1.02–1.28) | **0.87** (0.70–1.14) | 1.13 (1.02–1.26) | 0.98 (0.92–1.05) | – | 1.02 (1.00–1.09) |
| NEON | 72 × 1 | W1 kD = 100 | 0.96 (0.91–1.02) | 1.09 (1.01–1.22) | **1.55** (0.82–1.77) | 1.10 (1.03–1.17) | 1.04 (0.98–1.10) | 0.95 (0.83–1.00) | 1.02 (0.91–1.03) |
| NEON | 72 × 1 | W1 kD = 500 | 0.99 (0.68–1.02) | 1.06 (0.96–1.15) | 0.99 (0.87–1.10) | 1.06 (0.82–1.19) | 0.99 (0.89–1.03) | – | 1.00 (0.98–1.01) |
| NEON | 72 × 1 | Batched | 0.99 (0.67–1.02) | 1.05 (0.76–1.15) | 1.10 (1.03–1.17) | 1.07 (0.79–1.19) | 0.99 (0.91–1.04) | – | 0.99 (0.91–1.01) |
| NEON | 72 × 1 | Dense | 0.98 (0.45–1.03) | 1.04 (0.84–1.14) | **0.77** (0.72–0.83) | 1.05 (0.78–1.16) | 0.94 (0.85–1.01) | – | 0.99 (0.93–1.00) |

## 4. The reading, and what carries the differences

The plan's reading: a case is within target when every rank's modelled compute lies within 10 % of its measured
compute net of the barriers and the modelled max over mean within 0.05 of the measured.

- **AVX-512, 40 × 1** (W1 at kD = 100 and 500): within 10 % on every rank in both launches (5.3–9.2 %), the totals
  within 0.5 %; the max over mean within 0.05 in the first launches (+0.035), 0.057–0.065 above in the second. The
  busiest modelled ranks (0 and 34) hold the M2M and L2L out of and into levels 0 and 1: level 1's M2M at kD = 500 is
  modelled 0.517 s against 0.291 s measured (the `top` Q³ form, §2.3), and those rows stay with their ranks.
- **AVX-512, 2 × 40**: 13–15 % (kD = 500) and 21–28 % (kD = 100); the model's total 0.92–0.96. The most
  under-modelled rank is rank 49 (the second node) in both launches of the second job, at kD = 100 on every kind
  (P2P 0.80, L2P 0.64 of the measured: a slower core, not a count), at kD = 500 on M2L (0.73). A rank computes 40 ms
  at kD = 100; CHA.7d1's per-run fit, whose constants come from the run itself, deviates 19–23 % per rank in the same
  launches (its measure includes the barriers): the counts per level do not hold every rank's time there.
- **NEON, 72 × 1**: kD = 500 within 10 % in one launch (8.3 %) and 12 % in the other; kD = 100 at 25–26 % with the
  M2L at 1.55 of the measured (per rank 0.82–1.77), the fit's weakness of §2.3 (the diagonal levels at small kD).
- **AVX2** (x86's constants): the P2P at 0.50 of the measured on every rank, AVX2's kernel at half AVX-512's speed;
  every other kind as AVX-512's. The class needs its own P2P constant (question 3).
- **The matrix families** (CH8.0d's Also; W1 at kD = 500, level 6 at q = 18, the fit's at kD = 100 on level 4 at
  q = 16): Batched modelled 1.42 (x86) and 1.10 (NEON) of the measured, Dense 0.87 and 0.77, per rank 0.70–1.64.
  The b q⁴ forms do not carry between the two levels' sizes (the tables per node read by 40 or 72 ranks).

## 5. Questions (the PR's)

1. The model as CHA.7e's input with its deviations stated per class (AVX-512 40 × 1 within 5–9 % per rank, max over
   mean +0.04–0.07; 2 × 40 13–28 %; NEON 8–12 % at kD = 500, 25 % at kD = 100), or a refit first (question 2)?
   Recommended: a refit first; the `top` translations' error is systematic, on the ranks that own the coarse boxes.
2. CHA.7d3 (in the roadmap, proposed) before CHA.7e: the forms of the translations out of levels 0 and 1, NEON's
   diagonal pairs at small kD, Batched and Dense across level sizes, with new fit stages and a new held-out
   verification (W1 at kD = 300 and 700)? Recommended.
3. AVX2: a class of its own (x86's constants with its P2P from a fit stage, in CHA.7d3), or x86's until a machine runs
   AVX2 by default? Recommended: in CHA.7d3.
4. Yukawa: the complex path's constants, unmeasured, until a task measures them (off the list), as the plan proposed?
   Recommended.

## 6. Constraints and calibrations

- Constraint 1: no file of Laplace's paths changed (`cost.rs` untouched; `cost/helmholtz.rs`, `helmholtz/fmm.rs` are
  Helmholtz's); no D9 runs.
- Constraint 2: the model is read after the evaluation by the harness alone; every checksum of the verification runs
  equals across the launches of a case.
- Constraint 9: constants per machine class (`helmholtz_costs(isa)`: NEON's on NEON, x86's elsewhere).
- Calibrations: none re-opened (no default changed). The model's constants were measured under the defaults of
  2026-12-11; a change of the M2L rule, the degree rule or the tables per node re-opens them
  (`tetraleaf-exec/CLAUDE.md`).

## Reproduction

`tools/helmholtz/tasks/cha-7d2-runs.sh <binary> <out-dir> <ranks> <stages>` (fit: `fit-w1-50 fit-w1-200 fit-w1-1000 fit-w3-500
fit-bat-100 fit-den-100`, and `fit-pw-200 fit-pw-1000 fit-pw3-500`; verification: `ver-w1-100 ver-w1-500 ver-bat-500
ver-den-500 ver-avx2-500`) on Kathleen inside `run.sbatch` (`--exclude=node-c11b-004,node-c11b-013`; 2 × 40 with
`--qos=test --nodes=2`) and on locust through `tools/gh200/remote.sh`; `tools/helmholtz/cha-7d2-fit.py <fit outputs>`
for §2, `tools/helmholtz/cha-7d2-tables.py <out-dirs>` for §3. Raw outputs: `~/projects/fmm-archive/{kathleen,locust}/cha-7d2/`.
