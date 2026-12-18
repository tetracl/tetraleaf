# Helmholtz group E: the exchanges split (CHA.8, C22), the pruned levels' zeros left out of the exchanges (CH2.3e), CH8.6c

Record: `docs/helmholtz/tasks/group-e.md`. Scripts: `tools/helmholtz/tasks/group-e-runs.sh` (the Kathleen runs),
`group-e-tables.py` (§1, §2), `group-a-anchor.sh` and `group-a-tables.py` (D9, §3). Raw outputs:
`~/projects/fmm-archive/kathleen/group-e/` (`campaign/`, `rerun/`, `d9/`) and `~/projects/fmm-archive/locust/group-e/d9/`.

## 0. Summary
- **CH2.3e**: with the pruned levels as the evaluator's zero levels (`ExchangeOptions::zero_levels`), the exchanges move
  none of their zero multipoles or locals. The outputs are one checksum per κD over every launch: 1 × 40, 40 × 1, 80 × 1
  and 160 × 1, old and new. The evaluation is 0.972–1.004× the old exchanges' (`--exchange-zeros on`), within the old
  side's spread or faster on every case after the one rerun the plan's rule asks for. The time gained is small even where
  everything moved is zero. At κD = 1000 every level is pruned (since group D's spacing clause) and 5.2–5.6 M values
  (summed over the ranks) no longer move per evaluation: 0.994× at 40 ranks, 0.979× at 160. At κD = 100
  and 300 the zeros were 0.3–2.6 % of the values moved. CH2.3c's 8–33 % counted the multipoles read, not the values
  moved: the coarse levels' multipoles are few, and the replicated top already sends each once.
- **CHA.8 (C22)**: `exchange.rs` as a module per exchange, moves only (`group-h-check.py`: 176 items), then one
  `LevelExchange` for the multipoles, the reduction and the locals. Laplace's bits are unchanged (the tests; D9's errors
  equal on every row), and its times are within D9's spread on Kathleen and locust (§3).
- **CH8.6c**: closed, not built (decision E-1).

## 1. CH2.3e: the evaluation, old against new (Kathleen)

Job 693841 (`small`, node-c11b-[006,009,042,048], 2026-12-18 23:31–23:35); rerun 693847 (the same nodes, 23:42).
- The case: Yukawa on W3 at N = 10⁶, κD = 100, 300, 1000, ε = 10⁻⁶, real charges, under the library's every setting
  (`--settings defaults --pruning default`). The default pruning prunes 3, 4 and 6 of the 6 levels.
- Ranks × threads: 40 × 1 (one node) and 160 × 1 (four nodes), `--map-by slot:PE=1 --bind-to core`.
- One setting per launch, in the order old new new old old new. Each launch runs three evaluations, and its time is the
  last one's (the slowest rank's).
- "values sent": the reduction's, the top's, the multipole exchange's and the assigned locals' values per evaluation,
  summed over the ranks (`HelmholtzReport::exchange_values`).
- Verdict, the plan's rule set before the runs: "slower" when new's median exceeds old's by more than old's spread (max −
  min); such a case is rerun once, and the rerun counts.

| ranks | κD | pruned | values sent old | values sent new | old s (run order) | new s (run order) | median old | median new | spread old | new ÷ old | verdict |
| ---: | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | --- |
| 40 | 100 | 3 | 18777346 | 18725355 | 2.0100, 1.9910, 1.9960 | 1.9940, 2.0190, 2.0040 | 1.9960 | 2.0040 | 0.0190 | 1.004 | pass |
| 40 | 300 | 4 | 18294122 | 18025128 | 1.0520, 1.1430, 1.0390 | 1.0440, 1.0420, 1.0430 | 1.0520 | 1.0430 | 0.1040 | 0.991 | pass |
| 40 | 1000 | 6 | 5564327 | 0 | 0.5410, 0.5400, 0.5390 | 0.5370, 0.5420, 0.5360 | 0.5400 | 0.5370 | 0.0020 | 0.994 | pass |
| 160 | 100 | 3 | 17468838 | 17370639 | 0.9900, 1.0030, 0.9910 | 1.0160, 1.0180, 0.9890 | 0.9910 | 1.0160 | 0.0130 | 1.025 | slower |
| 160 | 300 | 4 | 16698030 | 16265304 | 0.3920, 0.3890, 0.3860 | 0.3910, 0.3860, 0.3880 | 0.3890 | 0.3880 | 0.0060 | 0.997 | pass |
| 160 | 1000 | 6 | 5165415 | 0 | 0.1450, 0.1460, 0.1530 | 0.1440, 0.1430, 0.1400 | 0.1460 | 0.1430 | 0.0080 | 0.979 | pass |


The rerun of the one "slower" case (693847), which counts:

| ranks | κD | pruned | values sent old | values sent new | old s (run order) | new s (run order) | median old | median new | spread old | new ÷ old | verdict |
| ---: | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | --- |
| 160 | 100 | 3 | 17468838 | 17370639 | 0.9800, 1.0020, 0.9910 | 0.9610, 0.9630, 0.9880 | 0.9910 | 0.9630 | 0.0220 | 0.972 | pass |


**Every case passes**: new ÷ old 0.972–1.004 (the 160-rank κD = 100 case 1.025 in the first launch set, 0.972 in the rerun).
The default (no zeros exchanged) stays, as the plan's rule said it would unless a majority of cases were slower.

## 2. CH2.3e: the outputs, 1–160 ranks

Every launch of §1 and the `bits` stage (1 rank × 40 threads, 80 × 1 on two nodes), old and new, per κD:

| κD | launches | checksums | one |
| ---: | ---: | --- | --- |
| 100 | 16 | b4891cfd28e40454 | yes |
| 300 | 16 | b8d017692faad299 | yes |
| 1000 | 16 | 02cd9a87984a8ec9 | yes |

The rerun's six launches give κD = 100's checksum again. Errors against the sampled direct sum (the harness's samples,
relative L2; the one-rank launches, new): φ 1.40·10⁻¹¹, 4.79·10⁻¹³, 7.03·10⁻¹⁴ and ∇φ 1.08·10⁻¹¹, 1.72·10⁻¹³, 1.14·10⁻¹³
at κD = 100, 300, 1000. They are the same bits on every launch of a κD.

The M6 (opt-level 1, CI's profile): `helmholtz_yukawa`'s `check_pruned_exchanges` (θ_D = 1, three levels pruned) gives
bit for bit the old exchanges' output at 1, 2 and 4 ranks, and fewer values sent per evaluation:
- the cube at κD = 300: 201,222 → 184,320 (2 ranks) and 81,924 → 65,536 (4 ranks);
- the cube and blob: 219,143 → 198,912 and 76,295 → 59,648.

`tetraleaf-plan`'s `mpi_regressions` checks the zero levels' lists against the brute-force oracles at n = 3 and n = the
level count, at 1, 2 and 4 ranks. On dps31 the CUDA `helmholtz_device` passes at 1, 2 and 4 ranks. Its one pruning case
prunes level 0 alone, so the device mirrors never meet a zero level that held exchanged boxes.

## 3. D9 (constraint 1: Laplace's exchanges refactored)

The bench is one rank × all cores (`tools/bench/run.sh`, CHR.2's command, host, f32 and f64, p = 3, 6, 8). One rank
builds every exchange but exchanges nothing, so D9 times the build path and the code placement, not the messages; the
multi-rank Laplace paths are the tests' (`mpi_exec`, `invariance`, `mpi_regressions` in `mpi.sbatch` and CI).

### Kathleen (AVX-512): job 693842, node-c11a-097, A `main` 9390844a (the merge base), B 67d8d017

**Every row within A's spread; errors equal on every row. Pass.**

### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 56.09, 55.63, 56.13, 54.04, 55.63 | 56.91, 55.54, 55.82, 56.06, 56.26 | 2.09 | +0.42 (+0.8%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 81.71, 81.71, 82.74, 82.36, 81.06 | 80.47, 81.56, 80.36, 81.08, 80.77 | 1.68 | -0.94 (-1.2%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 108.42, 107.51, 106.92, 106.77, 108.40 | 111.11, 111.24, 108.37, 108.57, 105.94 | 1.65 | +1.06 (+1.0%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 90.70, 90.29, 88.02, 88.54, 87.59 | 90.03, 86.99, 91.79, 89.68, 91.72 | 3.11 | +1.50 (+1.7%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 119.78, 120.99, 130.83, 128.39, 131.39 | 128.90, 129.69, 120.31, 129.51, 125.75 | 11.61 | +0.51 (+0.4%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 165.48, 169.30, 168.60, 160.98, 169.99 | 173.41, 167.01, 165.39, 167.79, 170.43 | 9.00 | -0.81 (-0.5%) | overlap | yes |

### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.66 | 0.66 | 1.19 | 1.19 | 19.39 | 18.94 | 55.45 | 54.89 |
| host | f32 | 6 | chr2 | 0.65 | 0.65 | 1.23 | 1.21 | 19.17 | 19.37 | 80.59 | 82.14 |
| host | f32 | 8 | chr2 | 0.63 | 0.65 | 1.23 | 1.18 | 18.31 | 18.89 | 107.19 | 108.14 |
| host | f64 | 3 | chr2 | 0.87 | 0.87 | 1.40 | 1.58 | 32.17 | 26.89 | 87.64 | 82.33 |
| host | f64 | 6 | chr2 | 0.86 | 0.87 | 1.56 | 1.56 | 26.86 | 26.90 | 124.75 | 124.98 |
| host | f64 | 8 | chr2 | 0.84 | 0.85 | 1.53 | 1.57 | 30.92 | 25.01 | 170.35 | 162.15 |

### locust (NEON): 2026-12-18 23:44–23:53, `GATE=1`, A `main` 9390844a, B f5981b77 (no code change since 67d8d017)

**Every row within A's spread; errors equal on every row; no run repeated (others' peak 4–5 % of a core). Pass.**

### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 25.56, 25.39, 25.00, 25.69, 24.86 | 25.36, 25.39, 25.31, 25.20, 25.63 | 0.84 | -0.03 (-0.1%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 34.53, 34.41, 34.54, 34.47, 34.59 | 34.62, 34.32, 34.30, 34.46, 34.62 | 0.17 | -0.07 (-0.2%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 38.16, 38.16, 38.34, 38.46, 38.67 | 38.33, 38.35, 38.23, 38.45, 38.38 | 0.51 | +0.02 (+0.0%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 48.14, 48.47, 48.28, 47.67, 48.33 | 47.58, 48.14, 47.71, 47.75, 48.11 | 0.80 | -0.53 (-1.1%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 65.28, 64.92, 64.94, 66.59, 65.15 | 65.10, 65.20, 65.20, 65.54, 65.62 | 1.67 | +0.04 (+0.1%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 72.35, 71.72, 72.39, 71.17, 72.27 | 71.75, 72.37, 72.61, 71.42, 71.93 | 1.22 | -0.34 (-0.5%) | overlap | yes |

### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.22 | 0.23 | 0.60 | 0.61 | 9.04 | 8.99 | 25.31 | 25.33 |
| host | f32 | 6 | chr2 | 0.22 | 0.22 | 0.59 | 0.59 | 9.50 | 9.62 | 34.54 | 34.66 |
| host | f32 | 8 | chr2 | 0.28 | 0.28 | 0.61 | 0.61 | 9.20 | 9.29 | 38.64 | 38.43 |
| host | f64 | 3 | chr2 | 0.31 | 0.32 | 0.65 | 0.65 | 11.84 | 11.76 | 48.24 | 48.06 |
| host | f64 | 6 | chr2 | 0.33 | 0.32 | 0.66 | 0.65 | 11.89 | 12.05 | 65.18 | 65.39 |
| host | f64 | 8 | chr2 | 0.35 | 0.35 | 0.63 | 0.64 | 11.27 | 10.88 | 71.97 | 72.26 |
