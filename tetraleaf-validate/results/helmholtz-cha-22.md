# Helmholtz CHA.22: the redistribution on one rank and the evaluation's "other"

Task record `docs/helmholtz/tasks/CHA.22.md`; branch `tbetcke/h-cha-22`, `main` at 311ebdae. Raw outputs
`~/projects/fmm-archive/{kathleen,locust}/cha-22/`.

## 1. Summary

- **The parts** (§2). `Redistribution::forward_into` and `backward_into` measured by part (copy, pack, exchange, unpack)
  at 1, 2 and 40 ranks on Kathleen (N = 10⁶, the cube; forward 1 f64 per item as the charges, backward 4 as the
  potential and gradient). On one rank the full path spent forward 8.8–9.1 ms (copy 1.5, rlst's own-block copy 1.4, the
  receiver's cycles 5.8–6.2) and backward 33.8–35.2 ms (copy 5.4–5.6, the receiver's inverse cycles 22.7–24.0, rlst's
  copy 5.5–5.6): only the reorder is needed there.
- **The paths.** A rank that `stays_local` (every item it sends stays, every item it receives is its own: one rank, or
  the items on their owners) moves the values in one pass between the caller's slices, a gather by each received item's
  origin forward and by each item's received slot backward, chunks of 1–4 values moved as arrays; values already in send
  order are sent from the caller's slice on any rank. One rank: forward 6.25–6.28 ms (−30 %), backward 10.5–15.4 ms
  (−56 to −70 %); 2 ranks on the owners: 4.8 → 3.2 and 17.5 → 7.7 ms. Every output bit for bit the full path's (every
  row "bits equal", and `tests/mpi_regressions`' `check_paths` on every scenario at 1, 2, 4 ranks). Ranks that exchange
  keep every part: 2 ranks of a random share 8.2 and 31 ms, rank 0 holding all at 40 ranks 10.6 and 33.6 ms, unchanged
  (the follow-up CHA.22a, §5).
- **Laplace, Kathleen D9** (§3, job 693690): every host row of the benchmark 10.7–19.7 % faster than `main`, normal and
  aligned builds, every range apart, errors equal (D9 is one-sided: faster with equal bits passes); "other" 52–54 → 27–33 ms (f64) and 35–36 → 19 ms (f32).
- **Laplace, locust D9** (§4): every row faster, host and CUDA, ranges apart, errors equal; CUDA f64 p = 8 (`Dense`,
  B42's row) 54.5–59.3 → 30.4–30.5 ms, its "other" 32.1 → 7.1 ms; host 29.6–43.1 % faster. locust's parts at one rank:
  forward 8.2–9.2 → 3.1–3.3 ms, backward 16.5–21.0 → 4.5–5.1 ms.

## 2. The parts (Kathleen)

`tools/helmholtz/tasks/cha-22-parts.sh` (tetraleaf-plan's `examples/redistribution_cost.rs`), job 693690, node-c11a-002, one
node, ranks bound to cores, at 5328e3ee; release; the median over 7 repeats of the slowest rank's time per part, the
full path (`with_full_paths`, every part as on `main`) and the library's ("short") alternated. A part a path leaves out
reads 0; the local path's one pass reads as forward's unpack and backward's pack. The three inputs are one input on one
rank (the same items in the same order), so their spread is the run's (backward short 10.45–15.43 ms).

### One rank

| input | moved items | moved per rank (max) | local ranks | new: MB sent | new (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| all on rank 0 | 0 | 0 | 1 | 0.0 | 135.9 |
| random share | 0 | 0 | 1 | 0.0 | 136.4 |
| owners | 0 | 0 | 1 | 0.0 | 135.8 |

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 1.46 | 0.00 | 1.45 | 6.08 | 8.99 | yes |
| all on rank 0 | forward | short | 0.00 | 0.00 | 0.00 | 6.28 | 6.28 | yes |
| all on rank 0 | backward | full | 5.42 | 22.72 | 5.53 | 0.00 | 33.77 | yes |
| all on rank 0 | backward | short | 0.00 | 15.43 | 0.00 | 0.00 | 15.43 | yes |
| random share | forward | full | 1.55 | 0.00 | 1.41 | 5.82 | 8.80 | yes |
| random share | forward | short | 0.00 | 0.00 | 0.00 | 6.28 | 6.28 | yes |
| random share | backward | full | 5.64 | 23.90 | 5.63 | 0.00 | 35.19 | yes |
| random share | backward | short | 0.00 | 10.45 | 0.00 | 0.00 | 10.45 | yes |
| owners | forward | full | 1.57 | 0.00 | 1.37 | 6.16 | 9.07 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 6.25 | 6.25 | yes |
| owners | backward | full | 5.64 | 23.98 | 5.61 | 0.00 | 35.22 | yes |
| owners | backward | short | 0.00 | 10.45 | 0.00 | 0.00 | 10.46 | yes |

### Two ranks

| input | moved items | moved per rank (max) | local ranks | new: MB sent | new (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| all on rank 0 | 500601 | 500601 | 0 | 6.0 | 106.3 |
| random share | 499816 | 250208 | 0 | 6.0 | 84.2 |
| owners | 0 | 0 | 2 | 0.0 | 59.8 |

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 1.60 | 7.26 | 9.62 | 3.38 | 12.98 | yes |
| all on rank 0 | forward | short | 1.55 | 6.33 | 8.61 | 3.61 | 12.23 | yes |
| all on rank 0 | backward | full | 2.96 | 12.58 | 6.05 | 25.11 | 46.45 | yes |
| all on rank 0 | backward | short | 2.94 | 12.55 | 6.03 | 24.27 | 45.57 | yes |
| random share | forward | full | 0.85 | 3.36 | 0.83 | 3.20 | 8.17 | yes |
| random share | forward | short | 0.84 | 3.38 | 0.81 | 3.28 | 8.26 | yes |
| random share | backward | full | 2.93 | 13.41 | 4.39 | 11.62 | 31.11 | yes |
| random share | backward | short | 2.94 | 13.36 | 4.42 | 11.29 | 30.83 | yes |
| owners | forward | full | 0.81 | 0.00 | 0.71 | 3.31 | 4.82 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 3.18 | 3.18 | yes |
| owners | backward | full | 2.86 | 11.88 | 2.85 | 0.00 | 17.52 | yes |
| owners | backward | short | 0.00 | 7.71 | 0.00 | 0.00 | 7.71 | yes |

### 40 ranks

| input | moved items | moved per rank (max) | local ranks | new: MB sent | new (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| all on rank 0 | 974466 | 25730 | 0 | 11.7 | 51.4 |
| random share | 975046 | 25080 | 0 | 11.7 | 5.3 |
| owners | 0 | 0 | 40 | 0.0 | 2.6 |

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 1.77 | 8.37 | 10.48 | 0.10 | 10.57 | yes |
| all on rank 0 | forward | short | 1.75 | 8.43 | 10.57 | 0.11 | 10.67 | yes |
| all on rank 0 | backward | full | 0.34 | 0.43 | 8.48 | 24.52 | 33.64 | yes |
| all on rank 0 | backward | short | 0.34 | 0.44 | 8.31 | 25.52 | 34.48 | yes |
| random share | forward | full | 0.07 | 0.11 | 0.41 | 0.11 | 0.68 | yes |
| random share | forward | short | 0.07 | 0.12 | 0.41 | 0.11 | 0.68 | yes |
| random share | backward | full | 0.28 | 0.38 | 0.69 | 0.37 | 1.57 | yes |
| random share | backward | short | 0.28 | 0.38 | 0.67 | 0.35 | 1.56 | yes |
| owners | forward | full | 0.06 | 0.00 | 0.05 | 0.17 | 0.29 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 0.21 | 0.21 | yes |
| owners | backward | full | 0.16 | 0.47 | 0.17 | 0.00 | 0.80 | yes |
| owners | backward | short | 0.00 | 0.52 | 0.00 | 0.00 | 0.52 | yes |

**How the local pass was chosen** (the task's decision 5). Job 693677 (at 3021bc8d) ran the plan's design, forward a
scatter by each arrival's slot: one rank forward 8.4 ms against the full path's 9.0 (its cycles alone 6.1), backward a
gather by slot 13.6 against 35.1. Job 693688 (cbed1e42) gathered forward by origin: 8.7–9.0 ms, no better. Both moved
each chunk as a slice of runtime length, a `memcpy` call per item; moving chunks of 1–4 values as arrays (5328e3ee,
job 693690) gives forward 6.3 and backward 10.5 ms. The modelled transfer of the plan (one read and one write of each
value against the full path's three) holds for backward; forward's 8 MB pass is bound by its random reads, as the
cycles are.

## 3. Laplace's D9 on Kathleen

`tools/helmholtz/tasks/group-a-kathleen.sh` stages `anchor aligned` (`group-a-anchor.sh`: `tools/bench/run.sh` of each side, N
= 10⁶, the cube with gradients, 2 warm-ups, 10 timed evaluations, host, f32 and f64, p = 3, 6, 8, each side's defaults;
five runs a side in the order A B B A A B B A A B; every BLAS thread variable at 1); A = `main` 311ebdae, B = the branch
5328e3ee; job 693690, node-c11a-002, rustc 1.99.0. Tables `tools/helmholtz/tasks/group-a-tables.py`. The reading (the plan's,
stated before the runs): D9 passes where every row of the same strategy overlaps `main`'s range with equal errors; here
every row is apart, the branch faster, by the one change the branch makes to Laplace's evaluation (its "other").

### Normal builds

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 76.04, 77.67, 74.83, 80.33, 78.91 | 60.93, 63.34, 63.24, 62.36, 62.05 | 5.51 | -15.31 (-19.7%) | apart, branch faster | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 118.20, 116.76, 114.34, 117.83, 114.82 | 100.19, 103.25, 105.09, 102.49, 103.56 | 3.86 | -13.51 (-11.6%) | apart, branch faster | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 155.46, 153.30, 155.20, 154.64, 157.58 | 135.62, 138.54, 137.15, 134.27, 141.40 | 4.28 | -18.05 (-11.6%) | apart, branch faster | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 111.87, 114.97, 111.54, 104.65, 112.42 | 97.56, 95.14, 94.42, 96.39, 95.78 | 10.32 | -16.09 (-14.4%) | apart, branch faster | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 161.69, 160.83, 164.53, 158.92, 159.12 | 133.34, 143.51, 138.38, 133.10, 137.87 | 5.61 | -22.96 (-14.3%) | apart, branch faster | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 206.41, 211.83, 202.08, 207.19, 205.35 | 176.94, 174.09, 174.88, 180.82, 184.53 | 9.75 | -29.47 (-14.3%) | apart, branch faster | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.65 | 0.66 | 1.23 | 1.23 | 34.51 | 19.60 | 77.44 | 63.67 |
| host | f32 | 6 | chr2 | 0.66 | 0.66 | 1.22 | 1.23 | 36.84 | 19.44 | 116.78 | 100.81 |
| host | f32 | 8 | chr2 | 0.65 | 0.62 | 1.25 | 1.22 | 36.34 | 19.41 | 155.46 | 138.11 |
| host | f64 | 3 | chr2 | 0.83 | 0.86 | 1.56 | 1.59 | 54.16 | 26.59 | 115.48 | 88.64 |
| host | f64 | 6 | chr2 | 0.79 | 0.86 | 1.44 | 1.45 | 53.21 | 28.30 | 160.98 | 136.79 |
| host | f64 | 8 | chr2 | 0.81 | 0.86 | 1.57 | 1.61 | 51.83 | 33.17 | 206.02 | 185.72 |

### Aligned builds (`-C llvm-args=-align-loops=64`)

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 78.33, 76.70, 78.63, 77.32, 79.75 | 63.18, 61.88, 63.36, 63.06, 63.25 | 3.05 | -15.16 (-19.3%) | apart, branch faster | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 120.51, 119.43, 119.34, 119.32, 113.20 | 99.66, 99.17, 103.99, 102.36, 102.32 | 7.31 | -17.02 (-14.3%) | apart, branch faster | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 156.91, 156.09, 161.12, 156.16, 155.79 | 140.50, 137.68, 139.43, 134.61, 140.50 | 5.33 | -16.73 (-10.7%) | apart, branch faster | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 113.38, 111.27, 116.82, 114.59, 110.60 | 95.80, 95.25, 93.48, 95.98, 91.55 | 6.22 | -18.14 (-16.0%) | apart, branch faster | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 162.71, 166.26, 163.10, 163.56, 163.75 | 135.17, 143.06, 130.69, 131.09, 136.71 | 3.55 | -28.39 (-17.4%) | apart, branch faster | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 200.41, 209.17, 203.11, 201.00, 206.84 | 180.04, 179.43, 183.18, 190.75, 178.04 | 8.76 | -23.07 (-11.4%) | apart, branch faster | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.66 | 0.66 | 1.19 | 1.21 | 36.24 | 19.41 | 79.85 | 62.47 |
| host | f32 | 6 | chr2 | 0.64 | 0.65 | 1.21 | 1.20 | 35.90 | 19.72 | 118.76 | 101.72 |
| host | f32 | 8 | chr2 | 0.65 | 0.64 | 1.24 | 1.23 | 36.38 | 18.59 | 155.94 | 136.91 |
| host | f64 | 3 | chr2 | 0.81 | 0.86 | 1.58 | 1.60 | 53.87 | 27.44 | 114.60 | 89.75 |
| host | f64 | 6 | chr2 | 0.79 | 0.86 | 1.55 | 1.53 | 53.65 | 27.81 | 163.24 | 139.50 |
| host | f64 | 8 | chr2 | 0.81 | 0.86 | 1.56 | 1.62 | 52.10 | 27.19 | 207.10 | 179.45 |

The earlier versions measured the same way: 3021bc8d (job 693677, normal builds) every row 6.5–15.5 % faster, "other"
f64 52 → 33 ms; cbed1e42 (job 693688) 5.7–13.1 %, "other" 52–54 → 35–38 ms. The remaining "other" at one rank (19 ms
f32, 27–33 ms f64) holds the redistribution (in f64 6.3 + 10.5–15.4 ms by §2) and the rest of the evaluation outside
the kinds, the load and the output pass (the copy of the returned values into the caller's output among it), not
measured apart here.

## 4. locust (host and CUDA)

2026-12-18 13:43–14:08 GMT, locust (72 Neoverse V2 cores, the H100), the slot ledger's hold, GATE=1 (no run contended:
every run's other processes at most 7 % of a core). A = `main` 311ebdae, B = the branch at 03a49dc8 (5328e3ee's code and
documentation commits), rustc 1.99.0, `--features cuda`.

### D9 (`group-a-anchor.sh`, parts `chr2` and `dense`, five runs a side)

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| cuda | f32 | 3 | chr2 | Dense | Dense | 22.70, 22.26, 21.95, 21.55, 22.12 | 10.98, 11.15, 10.98, 10.84, 10.92 | 1.16 | -11.14 (-50.4%) | apart, branch faster | yes |
| cuda | f32 | 3 | dense | Dense | Dense | 21.95, 22.01, 22.16, 21.55, 21.70 | 10.84, 11.07, 11.30, 10.84, 11.17 | 0.61 | -10.88 (-49.6%) | apart, branch faster | yes |
| cuda | f32 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 23.67, 24.25, 23.64, 24.41, 24.20 | 12.45, 12.33, 12.34, 12.40, 12.52 | 0.77 | -11.80 (-48.7%) | apart, branch faster | yes |
| cuda | f32 | 6 | dense | Dense | Dense | 25.07, 25.77, 26.36, 25.29, 27.13 | 14.10, 14.16, 14.16, 14.10, 14.26 | 2.06 | -11.61 (-45.1%) | apart, branch faster | yes |
| cuda | f32 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 25.79, 25.42, 26.04, 25.47, 25.30 | 13.62, 13.80, 13.99, 13.94, 13.75 | 0.74 | -11.67 (-45.8%) | apart, branch faster | yes |
| cuda | f32 | 8 | dense | Dense | Dense | 32.04, 31.05, 31.19, 30.82, 32.65 | 19.98, 20.07, 20.00, 20.11, 19.91 | 1.83 | -11.19 (-35.9%) | apart, branch faster | yes |
| cuda | f64 | 3 | chr2 | Dense | Dense | 44.55, 39.88, 43.41, 44.09, 39.58 | 15.45, 15.65, 15.39, 15.39, 16.04 | 4.98 | -27.95 (-64.4%) | apart, branch faster | yes |
| cuda | f64 | 3 | dense | Dense | Dense | 40.50, 41.52, 42.01, 43.21, 40.66 | 16.23, 15.35, 16.22, 15.33, 16.27 | 2.71 | -25.30 (-60.9%) | apart, branch faster | yes |
| cuda | f64 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 47.41, 47.86, 46.75, 47.27, 43.29 | 18.54, 17.97, 17.83, 18.87, 18.01 | 4.57 | -29.25 (-61.9%) | apart, branch faster | yes |
| cuda | f64 | 6 | dense | Dense | Dense | 49.34, 45.21, 45.70, 46.01, 45.40 | 20.40, 21.50, 21.32, 21.01, 21.38 | 4.13 | -24.38 (-53.3%) | apart, branch faster | yes |
| cuda | f64 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 45.71, 45.29, 48.50, 48.89, 45.07 | 20.99, 20.31, 20.15, 20.93, 20.02 | 3.82 | -25.41 (-55.6%) | apart, branch faster | yes |
| cuda | f64 | 8 | dense | Dense | Dense | 57.31, 54.92, 54.54, 59.26, 55.05 | 30.51, 30.54, 30.41, 30.47, 30.47 | 4.72 | -24.58 (-44.6%) | apart, branch faster | yes |
| host | f32 | 3 | chr2 | Batched | Batched | 44.71, 46.15, 45.35, 44.23, 45.31 | 25.58, 25.44, 25.80, 26.09, 26.21 | 1.91 | -19.51 (-43.1%) | apart, branch faster | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 60.07, 59.66, 58.74, 59.44, 59.25 | 36.72, 37.17, 36.95, 36.97, 36.84 | 1.33 | -22.49 (-37.8%) | apart, branch faster | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 64.36, 63.91, 64.54, 63.77, 64.08 | 42.59, 42.69, 42.73, 42.53, 42.57 | 0.77 | -21.48 (-33.5%) | apart, branch faster | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 78.22, 77.15, 79.26, 78.14, 77.92 | 48.96, 48.23, 48.24, 47.87, 47.76 | 2.11 | -29.92 (-38.3%) | apart, branch faster | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 99.12, 99.12, 99.01, 99.47, 100.56 | 65.55, 65.93, 65.58, 65.84, 65.67 | 1.55 | -33.45 (-33.8%) | apart, branch faster | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 101.31, 102.90, 103.01, 102.31, 104.00 | 72.05, 72.41, 73.08, 72.42, 72.79 | 2.70 | -30.48 (-29.6%) | apart, branch faster | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cuda | f32 | 3 | chr2 | 0.25 | 0.32 | 0.94 | 0.93 | 15.39 | 5.64 | 20.60 | 10.90 |
| cuda | f32 | 3 | dense | 0.26 | 0.32 | 0.94 | 0.96 | 15.64 | 5.77 | 20.86 | 11.13 |
| cuda | f32 | 6 | chr2 | 0.26 | 0.33 | 1.02 | 0.94 | 15.47 | 5.67 | 22.50 | 12.71 |
| cuda | f32 | 6 | dense | 0.26 | 0.33 | 1.05 | 1.00 | 15.56 | 5.61 | 24.20 | 14.24 |
| cuda | f32 | 8 | chr2 | 0.26 | 0.33 | 0.95 | 1.01 | 15.51 | 5.63 | 23.86 | 13.99 |
| cuda | f32 | 8 | dense | 0.26 | 0.34 | 1.04 | 1.03 | 15.81 | 5.66 | 30.25 | 20.10 |
| cuda | f64 | 3 | chr2 | 0.47 | 0.68 | 1.36 | 1.24 | 31.66 | 7.80 | 39.55 | 15.74 |
| cuda | f64 | 3 | dense | 0.48 | 0.68 | 1.41 | 1.27 | 31.02 | 7.07 | 38.98 | 15.04 |
| cuda | f64 | 6 | chr2 | 0.48 | 0.68 | 1.38 | 1.25 | 33.92 | 7.03 | 44.21 | 17.38 |
| cuda | f64 | 6 | dense | 0.48 | 0.68 | 1.33 | 1.34 | 33.79 | 7.70 | 46.75 | 20.77 |
| cuda | f64 | 8 | chr2 | 0.48 | 0.68 | 1.39 | 1.30 | 32.96 | 7.03 | 45.69 | 19.73 |
| cuda | f64 | 8 | dense | 0.48 | 0.68 | 1.34 | 1.34 | 32.10 | 7.08 | 54.13 | 29.15 |
| host | f32 | 3 | chr2 | 0.22 | 0.22 | 0.60 | 0.60 | 29.66 | 8.78 | 46.81 | 25.83 |
| host | f32 | 6 | chr2 | 0.22 | 0.24 | 0.59 | 0.60 | 31.80 | 9.23 | 59.58 | 36.91 |
| host | f32 | 8 | chr2 | 0.22 | 0.30 | 0.62 | 0.60 | 29.37 | 9.09 | 62.55 | 42.50 |
| host | f64 | 3 | chr2 | 0.25 | 0.32 | 0.63 | 0.64 | 43.42 | 11.44 | 79.77 | 47.91 |
| host | f64 | 6 | chr2 | 0.26 | 0.34 | 0.65 | 0.67 | 45.31 | 12.04 | 99.45 | 66.07 |
| host | f64 | 8 | chr2 | 0.27 | 0.34 | 0.64 | 0.62 | 40.65 | 10.76 | 102.40 | 72.45 |

Every row faster, ranges apart, errors equal. CUDA f64 p = 8 under `Dense` (B42's row): 54.5–59.3 → 30.4–30.5 ms, its
"other" 32.1 → 7.1 ms; the gap to `device-path.md` §18's 25.79 ms (Phase 4S, before Phase 5 T6) is now 4.6 ms. The host
rows 29.6–43.1 % faster ("other" f64 40.7–45.3 → 10.8–12.0 ms). The "load" column (the charge load into the leaf stores)
reads 0.07–0.20 ms more on the branch, on CUDA f64 0.48 → 0.68 ms, against the 25 ms the evaluation saves; the load
reads the forward's output, now written in order by the gather instead of left by the in-place cycles.

### The parts (`cha-22-parts.sh` 1 2 40, ranks bound to cores)

One rank:

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 0.35 | 0.00 | 0.35 | 8.54 | 9.24 | yes |
| all on rank 0 | forward | short | 0.00 | 0.00 | 0.00 | 3.25 | 3.25 | yes |
| all on rank 0 | backward | full | 1.26 | 18.39 | 1.34 | 0.00 | 20.97 | yes |
| all on rank 0 | backward | short | 0.00 | 4.54 | 0.00 | 0.00 | 4.54 | yes |
| random share | forward | full | 0.34 | 0.00 | 0.32 | 7.52 | 8.19 | yes |
| random share | forward | short | 0.00 | 0.00 | 0.00 | 3.12 | 3.13 | yes |
| random share | backward | full | 1.26 | 14.19 | 1.22 | 0.00 | 16.68 | yes |
| random share | backward | short | 0.00 | 5.07 | 0.00 | 0.00 | 5.07 | yes |
| owners | forward | full | 0.35 | 0.00 | 0.32 | 7.71 | 8.37 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 3.17 | 3.17 | yes |
| owners | backward | full | 1.27 | 14.00 | 1.21 | 0.00 | 16.47 | yes |
| owners | backward | short | 0.00 | 5.02 | 0.00 | 0.00 | 5.02 | yes |

Two ranks:

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 0.45 | 6.30 | 7.10 | 3.76 | 11.02 | yes |
| all on rank 0 | forward | short | 0.45 | 6.23 | 7.03 | 3.74 | 10.82 | yes |
| all on rank 0 | backward | full | 0.95 | 6.08 | 1.43 | 14.72 | 22.98 | yes |
| all on rank 0 | backward | short | 0.96 | 6.37 | 1.42 | 13.86 | 22.54 | yes |
| random share | forward | full | 0.23 | 3.08 | 0.45 | 3.98 | 7.55 | yes |
| random share | forward | short | 0.23 | 3.05 | 0.39 | 4.01 | 7.64 | yes |
| random share | backward | full | 0.94 | 7.12 | 1.47 | 8.25 | 17.37 | yes |
| random share | backward | short | 0.94 | 6.97 | 1.24 | 8.64 | 17.61 | yes |
| owners | forward | full | 0.18 | 0.00 | 0.16 | 3.83 | 4.20 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 1.51 | 1.51 | yes |
| owners | backward | full | 0.65 | 7.71 | 0.65 | 0.00 | 8.99 | yes |
| owners | backward | short | 0.00 | 2.56 | 0.00 | 0.00 | 2.56 | yes |

40 ranks:

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 0.48 | 7.50 | 8.52 | 0.06 | 8.58 | yes |
| all on rank 0 | forward | short | 0.49 | 7.46 | 8.48 | 0.06 | 8.55 | yes |
| all on rank 0 | backward | full | 0.12 | 0.21 | 1.63 | 11.15 | 13.10 | yes |
| all on rank 0 | backward | short | 0.12 | 0.21 | 1.63 | 10.95 | 12.84 | yes |
| random share | forward | full | 0.04 | 0.06 | 0.35 | 0.06 | 0.48 | yes |
| random share | forward | short | 0.04 | 0.06 | 0.34 | 0.06 | 0.47 | yes |
| random share | backward | full | 0.18 | 0.30 | 0.71 | 0.24 | 1.31 | yes |
| random share | backward | short | 0.17 | 0.30 | 0.72 | 0.25 | 1.33 | yes |
| owners | forward | full | 0.02 | 0.00 | 0.01 | 0.05 | 0.07 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 0.06 | 0.06 | yes |
| owners | backward | full | 0.05 | 0.34 | 0.03 | 0.00 | 0.41 | yes |
| owners | backward | short | 0.00 | 0.15 | 0.00 | 0.00 | 0.15 | yes |

One rank: forward 8.2–9.2 → 3.1–3.3 ms, backward 16.5–21.0 → 4.5–5.1 ms; on the owners at 2 ranks 4.2 → 1.5 and
9.0 → 2.6 ms; ranks that exchange unchanged, every row's bits equal.

## 5. Follow-up

**CHA.22a** (roadmap): the multi-rank pack and unpack out of place. Where items move, the in-place cycles stay: 2 ranks
of a random share spend 13.4 ms packing and 11.3 ms unpacking of backward's 31 ms, rank 0 holding all at 40 ranks 24.5
ms unpacking. A gather into the send buffer (no copy) and out of a receive scratch would replace each pair of passes
with one, at the price of a scratch buffer per call; a decision for that task with its measurement.

## 6. Reproduction

- The parts: `tools/helmholtz/tasks/cha-22-parts.sh <out> 1 2 40` (in a Kathleen job: `tools/kathleen/submit.sh -- run.sbatch
  '<that command>'`; on locust through `tools/gh200/remote.sh`, detached).
- D9 on locust: `GATE=1 tools/helmholtz/tasks/group-a-anchor.sh <main tree> <branch tree> <out>` (host and CUDA).
- D9 on Kathleen: `STAGES='anchor aligned' tools/helmholtz/tasks/group-a-kathleen.sh <main tree> <main tree> <out>` in a
  `singlenode` job from the branch's tree; tables `python3 tools/helmholtz/tasks/group-a-tables.py <out>/anchor main branch`.
