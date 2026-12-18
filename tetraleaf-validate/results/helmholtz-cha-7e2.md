# Helmholtz CHA.7e2: the work-weighted cut in the Helmholtz build

Record: `docs/helmholtz/tasks/CHA.7e2.md`. Branch `tbetcke/h-cha-7e2`; `main` at 37f6bcda; every run from the branch at
cf24e5ad. Roadmap: CHA.7e2 (CHA.7e split at CHA.7e1, the user, 2026-12-11: "e1/e2 as proposed (Recommended)").
Machines: Kathleen (Xeon Gold 6248, AVX-512; 2 × 40 in `test`, 1 × 40 in `singlenode`), locust (Neoverse-V2, NEON;
72 × 1). Every run `helmholtz_accuracy` in release, W1 at kD = 500 (N = 1,989,437), ε = 10⁻⁶, one thread per rank, bound
one per core, `--work --levels`, the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
--diagonal-build interpolated --pruning default --node-tables auto`), `--work-cut off` or `on`, one setting per launch in
A B B A order (`tools/helmholtz/tasks/cha-7e2-runs.sh`; tables by `tools/helmholtz/tasks/cha-7e2-tables.py`). Raw outputs:
`~/projects/fmm-archive/{kathleen,locust}/cha-7e2/` (outside the repository).

## Summary

- **The cut** (`HelmholtzFmmBuilder::work_cut`, off by default): before any point moves, each own block's work per
  level and kind on the plan of the cut by points, weighed by CHA.7d's cost model per level and kind of the operator's
  levels before its tables (`HelmholtzOperator::planned_level_work`, equal to the built operator's `level_work`), the
  constants the class's (or `cost_model`'s), the largest over the ranks; `Octree::repartition` with Laplace's least
  gain (2 %); where it moved blocks, the box counts and the plan again on the new cut. M2L's per-call term and the
  `Global` boxes' rows are not a block's and are left out of the weights.
- **Bits** (§2): every output the cut by points' and the one-rank FMM's: `check_work_cut` at 1–6 ranks on the M6
  (four settings, the cut moving blocks at 2–6 ranks); W1 at kD = 500 the same checksum with the cut on at 80 (2 × 40),
  40, 20 and 10 ranks and off at 80, on AVX-512; AVX2's and NEON's pairs equal within each class.
- **The busiest rank** (§1): with the cut, its measured compute (net of the diagonal form's barriers) falls **2.4 %**
  on AVX-512 2 × 40, **3.4 %** on AVX2 2 × 40, **1.8 %** on NEON 72 × 1; its modelled compute 6.2 %, 8.2 % and 7.0 %;
  the evaluation 2.3 %, 4.6 % and 5.2 %. The build's `cut` costs 0.017–0.018 s (2 % of the build).
- **The default** (§3): by the reading fixed before the runs (the cut on where the measured compute falls by at least
  2 % on every class run, the evaluation within its spread), **off**: NEON falls 1.8 %. Signed off 2026-12-12 (PR #332,
  questions 1–2): "Q1 and Q2 as recommended" (off; decided again in CH8.2's runs).

## 1. The busiest rank, the cut off and on

Medians of two launches each (A B B A); "busiest net" is "Work model"'s `net max s` (the largest rank's level-call
seconds net of the diagonal form's barriers), "busiest modelled" the largest `modelled s` of "Work model per rank"
(the cost model on the built FMM, `HelmholtzFmm::level_costs`, the class's constants), "evaluate" the slowest rank's
last evaluation. The spread is the larger over the smaller evaluation of a setting's two launches.

| machine | class | ranks × threads | cut on | busiest net s off | on | on / off | busiest modelled s off | on | on / off | evaluate s off | on | on / off | spread off, on | reading |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| Kathleen (690811) | AVX-512 | 80 × 1 | recut | 1.3072 | 1.2759 | 0.9760 | 1.3198 | 1.2384 | 0.9383 | 1.5260 | 1.4905 | 0.9767 | 0.5 %, 0.2 % | on |
| Kathleen (690812) | AVX2 | 80 × 1 | recut | 1.5904 | 1.5363 | 0.9660 | 1.6490 | 1.5143 | 0.9183 | 1.8510 | 1.7650 | 0.9535 | 0.3 %, 0.0 % | on |
| locust | NEON | 72 × 1 | recut | 1.1092 | 1.0890 | 0.9818 | 1.1937 | 1.1096 | 0.9295 | 1.3170 | 1.2490 | 0.9484 | 6.9 %, 0.5 % | off |

Max over mean of the ranks' measured compute, off → on: AVX-512 1.217 → 1.179, AVX2 1.187 → 1.139, NEON 1.133 → 1.110;
of the modelled: 1.290 → 1.205, 1.271 → 1.160, 1.194 → 1.114. The measured imbalance falls by 29–45 % of what the
modelled one falls (0.038 of 0.085, 0.048 of 0.111, 0.023 of 0.080): the model's per-rank deviation at these layouts (CHA.7d3's report: 13–19 % per rank at
2 × 40, 13–17 % on NEON) is as large as the imbalance, so the ranks the model calls busiest are not all the measured
busiest. W1 is uniform: the cut by points is near balanced already, and the cut's gain is bounded by the model's
accuracy here, not by the partition.

Every launch, with the build and its part `cut`:

| machine | stage | launch | ranks × threads | cut | busiest net s | net max / mean | busiest modelled s | modelled max / mean | evaluate s | build s | cut s | checksum |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Kathleen | off-500 | 1 | 80 × 1 | off | 1.3050 | 1.2151 | 1.3198 | 1.2904 | 1.5300 | 0.920 | 0.000 | 43c84381e23db8ea |
| Kathleen | on-500 | 1 | 80 × 1 | recut | 1.2727 | 1.1770 | 1.2384 | 1.2050 | 1.4890 | 0.966 | 0.017 | 43c84381e23db8ea |
| Kathleen | on-500 | 2 | 80 × 1 | recut | 1.2791 | 1.1814 | 1.2384 | 1.2050 | 1.4920 | 0.935 | 0.018 | 43c84381e23db8ea |
| Kathleen | off-500 | 2 | 80 × 1 | off | 1.3095 | 1.2188 | 1.3198 | 1.2904 | 1.5220 | 0.891 | 0.000 | 43c84381e23db8ea |
| Kathleen | avx2off-500 | 1 | 80 × 1 | off | 1.5881 | 1.1870 | 1.6490 | 1.2707 | 1.8480 | 0.901 | 0.000 | 202baabdcc3f0ab2 |
| Kathleen | avx2on-500 | 1 | 80 × 1 | recut | 1.5357 | 1.1389 | 1.5143 | 1.1604 | 1.7650 | 0.936 | 0.017 | 202baabdcc3f0ab2 |
| Kathleen | avx2on-500 | 2 | 80 × 1 | recut | 1.5370 | 1.1393 | 1.5143 | 1.1604 | 1.7650 | 0.984 | 0.017 | 202baabdcc3f0ab2 |
| Kathleen | avx2off-500 | 2 | 80 × 1 | off | 1.5927 | 1.1871 | 1.6490 | 1.2707 | 1.8540 | 0.979 | 0.000 | 202baabdcc3f0ab2 |
| locust | off-500 | 1 | 72 × 1 | off | 1.1153 | 1.1433 | 1.1937 | 1.1938 | 1.3610 | 0.542 | 0.000 | d595fb7bd8b0db2a |
| locust | on-500 | 1 | 72 × 1 | recut | 1.0862 | 1.1102 | 1.1096 | 1.1138 | 1.2460 | 0.585 | 0.018 | d595fb7bd8b0db2a |
| locust | on-500 | 2 | 72 × 1 | recut | 1.0919 | 1.1097 | 1.1096 | 1.1138 | 1.2520 | 0.592 | 0.018 | d595fb7bd8b0db2a |
| locust | off-500 | 2 | 72 × 1 | off | 1.1031 | 1.1227 | 1.1937 | 1.1938 | 1.2730 | 0.539 | 0.000 | d595fb7bd8b0db2a |

Where: Kathleen job 690811 (node-c11b-[039,041], 08:42–08:43 on 2026-12-12), 690812 (node-c11b-[046-047],
08:43–08:44); locust 08:47–08:48 behind a gate (load < 3 and no other build or test, three checks a minute apart; the
sampler's load stayed ≤ 0.05 with no other process). The binaries: Kathleen job 690809, locust's tree, both at cf24e5ad
(its Build table prints `cut s` before `evaluate s`; later commits move it after `checksum`, read by name here).

## 2. Bits and invariance

| checksum | outputs (ranks, cut) |
| --- | --- |
| 43c84381e23db8ea | AVX-512: 80 off (2 launches), 80 recut (3 launches: two timed, `inv-500`), 40 recut, 20 recut, 10 on (no block moved: below the least gain) |
| 202baabdcc3f0ab2 | AVX2 (`--p2p avx2`: its own leaf size and kernels): 80 off (2), 80 recut (2) |
| d595fb7bd8b0db2a | NEON: 72 off (2), 72 recut (2) |

The 40, 20 and 10 ranks ran in Kathleen job 690810 (node-c11a-042, one node). With the cut on the 80 ranks' checksum
is the 40, 20 and 10 ranks' (the roadmap's invariance at 80 against 40, 20, 10) and the cut by points'. On the M6,
`check_work_cut` (`helmholtz_fmm`) at 1, 2, 3, 4 and 6 ranks, five settings (`default_builder`, the library's defaults,
the pair bodies, Rotation, Rotation with the near rules by x86's costs): every output is the cut off's and the one-rank
FMM's bit for bit; the counts by block sum to the rank's per level; the cut moves blocks under both Rotation settings at
every rank count from 2 (asserted: neither their plan nor their weights read the machine) and under the defaults at 2–6
(printed). Keeping the first cut's box counts in the recut's plan (a mutation, reverted) fails it on every rank.

## 3. The default

The plan's reading, fixed before the runs: the cut on is proposed as the default if on every class run the busiest
rank's measured compute falls by at least 2 % (Laplace's least gain) and the evaluation does not rise by more than its
launch-to-launch spread; otherwise off, stated per class. Per class: AVX-512 on (2.4 %), AVX2 on (3.4 %), NEON off
(1.8 %; its evaluation fell 5.2 %, but the cut-off pair's spread is 6.9 %). So **the default stays off**, signed off
2026-12-12 (PR #332, question 1: "Q1 and Q2 as recommended"; the alternative was on, every class's evaluation 2.3–5.2 %
faster), and is decided again in CH8.2 (question 2). The cut moves owners only, so no
calibration measured under the cut by points (the degree rule, the near rules' crossovers, the M2L rule, CHA.7d's
constants per unit of work) is re-opened by either answer.

## 4. What CH8.1 still has to add

- **The replicated top's work.** The weights leave out the `Global` boxes' rows (counted on every rank) and M2L's
  per-call term (once per rank and level with a V row). On the M6's cube and blob under the defaults the per-call term
  of a Batched level was a sixth of a rank's model, and the cut gave one more rank that level: the modelled busiest
  rose (13.2 → 13.7 ms at 4 ranks). CH8.1's byte cap for the replicated top moves boxes out of `Global`; their rows
  then become block work the weights must hold, and a per-rank term needs a cut that knows which levels a rank enters.
- **Memory.** The weights are compute only; a recut can raise a rank's buffers (sized from its plan) and its share of
  the exchanged high-frequency levels. CH8.1's memory bound per rank and node is to be checked under the cut on.
- **The replans after the cut.** The weights are taken on the first plan; the V rule after the plan and Yukawa's
  Chosen replan change the plan after the cut and are not reweighed.
- **The model's accuracy per rank** bounds the gain (§1: 29–45 % of the modelled gain realised); CH8.2's scaling runs
  (2–4 nodes, W1 and a nonuniform workload) are where the default can be decided again (question 2).
