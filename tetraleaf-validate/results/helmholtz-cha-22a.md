# Helmholtz CHA.22a: the redistribution's pack and unpack out of place on ranks that exchange

Task record `docs/helmholtz/tasks/CHA.22a.md`; branch `tbetcke/h-cha-22a`, `main` at 8b600320. Raw outputs
`~/projects/fmm-archive/{kathleen,locust}/cha-22a/`.

## 1. Summary

- **The change.** Where items move, `Redistribution::forward` and `backward` no longer copy the caller's values into a
  send buffer and reorder it in place by the permutation's cycles, nor reorder what arrived in place: each side keeps its
  permutation as two index arrays (the slot of every element and its inverse), the send buffer is collected by one gather
  from the caller's slice, the exchange writes into a receive scratch, and one gather moves the scratch into the caller's
  slice (chunks of 1–4 values as arrays, CHA.22's moves). `with_full_paths` keeps every part as before (the copy, the
  cycles in place): the oracle, bit for bit on every call (`check_paths` on every scenario at 1, 2, 4, 8 ranks, every row
  "bits equal" here).
- **The parts** (§2, N = 10⁶, the slowest rank's median of 21, at fa350d48). Kathleen: 2 ranks forward 11.6 → 5.4 ms
  (all on rank 0) and 7.9 → 4.1 ms (random share), backward 44.0 → 21.5 and 29.0 → 13.4 ms; 40 ranks, rank 0 holding all,
  forward 10.2 → 5.5, backward 35.8 → 24.4 ms. locust: 2 ranks forward 11.7 → 2.7 and 8.7 → 2.1 ms, backward 24.9 → 6.5
  and 20.4 → 5.2 ms; 40 ranks forward 6.6 → 3.8, backward 16.4 → 3.9 ms. The one call slower: Kathleen's backward of a
  random share at 40 ranks (25k items per rank, 0.8 MB), 1.73 → 1.92 ms (+0.19 ms, +11 %; 1.62 → 1.84 at 1c345cc9 with
  7 repeats); locust's same call 1.23 → 1.02 ms. Adopted in both directions (§4, the plan's reading departed from).
- **Memory.** Kept per item: 8 bytes on each side whose order is not the identity (the cycles: at most 6); per call: the
  send buffer as before, plus a receive scratch of the values that arrive where they do not arrive in the target order
  (§3).
- **Laplace's D9** (§5; the one-rank evaluation, whose local path keeps CHA.22's reads and writes): Kathleen normal and
  aligned builds and locust host and CUDA, every row overlapping `main`'s range or apart with the branch faster, errors
  equal.

## 2. The parts

`tools/helmholtz/tasks/cha-22-parts.sh <out> 2 40` with `REPEATS=21` (tetraleaf-plan's `examples/redistribution_cost.rs`;
N = 10⁶ of the cube; forward W = 1, backward O = 4 `f64` per item; `full` = `with_full_paths`, the cycles in place,
`short` = the library's, the gathers; alternated; the median over the repeats of the slowest rank's time per part, each
part's median taken alone, so the parts need not sum to the call). Ranks bound to cores, release, BLAS threads 1. On the
gathers' path `copy` is the receive scratch's allocation (zero-filled), `pack` the gather that builds the send buffer,
`unpack` the gather out of the scratch. The owners' rows are CHA.22's local path (unchanged).

### Kathleen (job 694001, node-c11a-037, at fa350d48)

Two ranks:

| input | moved items | moved per rank (max) | local ranks | new: MB sent | new (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| all on rank 0 | 500601 | 500601 | 0 | 6.0 | 82.6 |
| random share | 499816 | 250208 | 0 | 6.0 | 65.5 |
| owners | 0 | 0 | 2 | 0.0 | 60.9 |

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 1.59 | 5.86 | 8.22 | 3.38 | 11.58 | yes |
| all on rank 0 | forward | short | 0.58 | 1.96 | 2.71 | 2.15 | 5.44 | yes |
| all on rank 0 | backward | full | 3.07 | 12.52 | 6.89 | 22.87 | 44.02 | yes |
| all on rank 0 | backward | short | 4.43 | 6.19 | 11.26 | 5.32 | 21.46 | yes |
| random share | forward | full | 0.81 | 3.04 | 0.87 | 3.28 | 7.91 | yes |
| random share | forward | short | 0.56 | 0.99 | 0.57 | 1.99 | 4.08 | yes |
| random share | backward | full | 2.91 | 11.92 | 3.55 | 11.20 | 29.01 | yes |
| random share | backward | short | 2.23 | 5.30 | 3.63 | 2.64 | 13.40 | yes |
| owners | forward | full | 0.76 | 0.00 | 0.70 | 3.21 | 4.68 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 2.79 | 2.79 | yes |
| owners | backward | full | 2.89 | 11.87 | 2.87 | 0.00 | 17.53 | yes |
| owners | backward | short | 0.00 | 7.68 | 0.00 | 0.00 | 7.68 | yes |

40 ranks:

| input | moved items | moved per rank (max) | local ranks | new: MB sent | new (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| all on rank 0 | 974466 | 25730 | 0 | 11.7 | 41.1 |
| random share | 975046 | 25080 | 0 | 11.7 | 3.7 |
| owners | 0 | 0 | 40 | 0.0 | 2.7 |

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 1.53 | 8.20 | 10.11 | 0.12 | 10.22 | yes |
| all on rank 0 | forward | short | 0.08 | 5.07 | 5.38 | 0.08 | 5.49 | yes |
| all on rank 0 | backward | full | 0.28 | 0.46 | 8.94 | 26.16 | 35.75 | yes |
| all on rank 0 | backward | short | 4.78 | 0.47 | 13.13 | 10.95 | 24.41 | yes |
| random share | forward | full | 0.10 | 0.12 | 0.36 | 0.10 | 0.64 | yes |
| random share | forward | short | 0.04 | 0.13 | 0.37 | 0.07 | 0.56 | yes |
| random share | backward | full | 0.50 | 0.39 | 0.77 | 0.42 | 1.73 | yes |
| random share | backward | short | 0.16 | 0.51 | 0.90 | 0.37 | 1.92 | yes |
| owners | forward | full | 0.06 | 0.00 | 0.05 | 0.12 | 0.22 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 0.15 | 0.16 | yes |
| owners | backward | full | 0.17 | 0.38 | 0.21 | 0.00 | 0.73 | yes |
| owners | backward | short | 0.00 | 0.50 | 0.00 | 0.00 | 0.50 | yes |

The first run (job 693981, node-c11a-038, at 1c345cc9: the send buffer filled with default values before its gather, 7
repeats) read the same: 2 ranks forward 11.7 → 6.4 and 7.9 → 4.6 ms, backward 43.1 → 21.8 and 29.9 → 15.6 ms; 40 ranks
rank 0 forward 9.1 → 6.3, backward 34.0 → 23.8 ms, the random share forward 0.72 → 0.61, backward 1.62 → 1.84 ms.

### locust (2026-12-19 12:24, at fa350d48, no other process above 4 % of a core)

Two ranks:

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 0.44 | 6.75 | 7.58 | 4.12 | 11.70 | yes |
| all on rank 0 | forward | short | 0.04 | 0.92 | 1.29 | 1.38 | 2.71 | yes |
| all on rank 0 | backward | full | 0.73 | 6.92 | 1.77 | 15.84 | 24.94 | yes |
| all on rank 0 | backward | short | 0.48 | 2.73 | 2.10 | 1.70 | 6.50 | yes |
| random share | forward | full | 0.23 | 3.90 | 1.14 | 4.29 | 8.71 | yes |
| random share | forward | short | 0.04 | 0.47 | 0.31 | 1.28 | 2.10 | yes |
| random share | backward | full | 0.72 | 8.77 | 1.33 | 9.66 | 20.38 | yes |
| random share | backward | short | 0.25 | 2.79 | 1.87 | 0.87 | 5.19 | yes |
| owners | forward | full | 0.19 | 0.00 | 0.24 | 3.62 | 3.97 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 1.46 | 1.46 | yes |
| owners | backward | full | 0.64 | 7.55 | 0.63 | 0.00 | 8.80 | yes |
| owners | backward | short | 0.00 | 2.47 | 0.00 | 0.00 | 2.47 | yes |

40 ranks:

| input | call | path | copy (ms) | pack (ms) | exchange (ms) | unpack (ms) | call (ms) | bits equal |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| all on rank 0 | forward | full | 0.33 | 5.62 | 6.52 | 0.06 | 6.57 | yes |
| all on rank 0 | forward | short | 0.00 | 3.17 | 3.77 | 0.03 | 3.80 | yes |
| all on rank 0 | backward | full | 0.08 | 0.21 | 1.63 | 14.55 | 16.43 | yes |
| all on rank 0 | backward | short | 0.46 | 0.16 | 2.09 | 1.70 | 3.91 | yes |
| random share | forward | full | 0.04 | 0.06 | 0.24 | 0.06 | 0.38 | yes |
| random share | forward | short | 0.01 | 0.08 | 0.21 | 0.03 | 0.30 | yes |
| random share | backward | full | 0.17 | 0.34 | 0.59 | 0.26 | 1.23 | yes |
| random share | backward | short | 0.06 | 0.35 | 0.72 | 0.11 | 1.02 | yes |
| owners | forward | full | 0.01 | 0.00 | 0.01 | 0.05 | 0.07 | yes |
| owners | forward | short | 0.00 | 0.00 | 0.00 | 0.04 | 0.04 | yes |
| owners | backward | full | 0.05 | 0.32 | 0.03 | 0.00 | 0.39 | yes |
| owners | backward | short | 0.00 | 0.13 | 0.00 | 0.00 | 0.13 | yes |

The first run (12:18, at 1c345cc9, 7 repeats): every call faster, 2 ranks backward 26.2 → 6.7 and 18.5 → 5.2 ms, 40
ranks rank 0 backward 15.9 → 3.8 ms, the random share backward 1.41 → 1.16 ms.

**Where the time goes.** The cycles cost each value a copy and, per moved chunk, a swap (two reads and two writes),
twice per call; the gathers read each value once at random and write it once in order, twice per call. On Kathleen rank
0 at 40 ranks backward, 24.4 ms remain: the scratch's 32 MB zero fill 4.8 ms (`copy`), the exchange 13.1 ms (8.9 ms
into the caller's warm slice on the full path: the scratch's pages are written for the first time in it) and the gather
10.9 ms (26.2 ms for the cycles). Kathleen's one slower call has 25k items per rank: the parts there are within 0.1 ms of
each other (scratch 0.16 against the copy's 0.50, the gather 0.51 against the cycles' 0.39, the exchange 0.90 against
0.77).

## 3. Memory

| | full path (as on `main` for ranks that exchange) | gathers (this task) |
| --- | --- | --- |
| kept per item, origin | the sender's cycles, ≤ 6 bytes | slots and sources, 8 bytes (none where the identity) |
| kept per item, owner | origins 8 + the receiver's cycles ≤ 6 bytes | origins 8 + slots and sources 8 bytes (none where the identity) |
| per `forward` call | send buffer 8 W bytes per sent item | the same, plus a scratch of 8 W bytes per received item where the received order is not the arrival order |
| per `backward` call | send buffer 8 O bytes per received item | the same, plus a scratch of 8 O bytes per returned item where the send order is not the caller's |
| `new`, peak | the routed keys once, 16 bytes per item | twice where the items move (32 bytes per item), once where they are in send order |

At N = 10⁶ on one rank holding every item of 40: forward's scratch 0.2 MB per rank (25k items), backward's 32 MB on rank
0 (O = 4), alive for the call alone; kept arrays +4 MB on rank 0 against the cycles. A local rank (one rank, the owners)
allocates no scratch, as since CHA.22.

## 4. The decision

The plan's reading, stated before the runs: the gathers adopted for a call where its median is below the cycles' at 2
and 40 ranks on the inputs that move items on both machines, a call where they are not keeping the cycles. Read
strictly, backward fails it by Kathleen's 40-rank random share (+0.19 ms, +11 %, both runs) and would keep the cycles,
giving up 15.6 ms (2 ranks, random share), 22.6 ms (2 ranks, rank 0) and 11.3 ms (40 ranks, rank 0) on Kathleen and
every locust case (−0.21 ms on the same 40-rank call). The gathers are adopted in both directions, a change of reading
after the data with that margin (the task record's decision 4; standing rule, 2026-12-17: "where a run refutes a
recommended option, take the measured one and say so"). A per-size choice (the cycles below some items per rank) was
not built: no data places a crossover, and the call it would serve takes 2 ms.

## 5. Laplace's D9

`tools/helmholtz/tasks/group-a-anchor.sh` (`tools/bench/run.sh` of each side, N = 10⁶, the cube with gradients, 2 warm-ups, 10
timed evaluations, each side's defaults; five runs a side, A B B A A B B A A B; BLAS threads 1), A = `main` 8b600320, B =
the branch at 1c345cc9, rustc 1.99.0; tables `tools/helmholtz/tasks/group-a-tables.py`. The benchmark runs one rank: its
redistribution is CHA.22's local path, whose reads and writes this task keeps (its forward gathers by the receiver's
`sources` instead of `origins`' positions: the same indices, 4 bytes read per item instead of 8). fa350d48 changes only
the send buffers of ranks that exchange and `new`'s key exchange (the build, not the evaluation), so these runs stand
for it. Reading (the plan's): every row overlaps `main`'s range or is apart with the branch faster, errors equal.

### Kathleen, normal builds (job 693981, node-c11a-038)

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 56.28, 55.27, 54.87, 55.57, 55.75 | 54.32, 53.56, 51.69, 54.01, 54.27 | 1.41 | -1.56 (-2.8%) | apart, branch faster | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 82.79, 80.79, 81.90, 80.74, 79.49 | 81.22, 79.31, 79.90, 77.20, 80.08 | 3.30 | -0.89 (-1.1%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 109.78, 113.55, 110.12, 111.09, 109.15 | 108.96, 106.00, 109.45, 105.91, 108.61 | 4.40 | -1.51 (-1.4%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 88.05, 86.78, 88.03, 87.24, 89.78 | 86.80, 88.22, 87.31, 85.99, 84.36 | 3.00 | -1.23 (-1.4%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 129.58, 125.47, 134.44, 128.61, 131.31 | 125.23, 124.95, 125.73, 123.73, 128.42 | 8.97 | -4.35 (-3.4%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 164.44, 168.68, 158.68, 177.58, 173.00 | 169.07, 169.72, 168.77, 168.46, 160.09 | 18.90 | +0.09 (+0.1%) | overlap | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.62 | 0.63 | 1.15 | 1.17 | 19.09 | 18.37 | 54.86 | 54.27 |
| host | f32 | 6 | chr2 | 0.62 | 0.61 | 1.17 | 1.20 | 19.41 | 18.35 | 81.51 | 79.83 |
| host | f32 | 8 | chr2 | 0.64 | 0.61 | 1.19 | 1.19 | 19.04 | 17.83 | 109.95 | 110.16 |
| host | f64 | 3 | chr2 | 0.85 | 0.86 | 1.55 | 1.33 | 32.66 | 25.40 | 88.52 | 80.59 |
| host | f64 | 6 | chr2 | 0.85 | 0.85 | 1.46 | 1.56 | 27.94 | 31.40 | 128.85 | 130.45 |
| host | f64 | 8 | chr2 | 0.85 | 0.83 | 1.53 | 1.43 | 26.86 | 31.86 | 166.63 | 171.16 |

### Kathleen, aligned builds (`-C llvm-args=-align-loops=64`)

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| host | f32 | 3 | chr2 | Batched | Batched | 55.44, 55.90, 54.97, 54.98, 55.64 | 54.36, 54.32, 54.44, 53.24, 53.67 | 0.93 | -1.11 (-2.0%) | apart, branch faster | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 80.47, 81.71, 80.32, 82.33, 85.10 | 82.14, 81.62, 80.63, 81.50, 80.00 | 4.78 | -0.22 (-0.3%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 108.83, 109.03, 110.53, 109.00, 109.04 | 108.40, 106.83, 105.92, 109.41, 110.63 | 1.70 | -0.63 (-0.6%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 89.61, 86.42, 86.98, 88.75, 88.04 | 88.24, 85.69, 90.68, 90.60, 87.27 | 3.19 | +0.20 (+0.2%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 129.99, 124.57, 128.00, 127.29, 123.18 | 133.60, 125.94, 129.81, 127.59, 130.25 | 6.81 | +2.53 (+2.0%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 170.69, 168.94, 162.08, 169.19, 173.66 | 159.94, 160.01, 163.98, 174.16, 165.56 | 11.58 | -5.22 (-3.1%) | overlap | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| host | f32 | 3 | chr2 | 0.60 | 0.63 | 1.17 | 1.20 | 19.38 | 18.08 | 55.48 | 54.11 |
| host | f32 | 6 | chr2 | 0.66 | 0.64 | 1.20 | 1.19 | 19.62 | 17.89 | 82.46 | 78.94 |
| host | f32 | 8 | chr2 | 0.64 | 0.61 | 1.14 | 1.19 | 18.81 | 17.86 | 109.67 | 107.88 |
| host | f64 | 3 | chr2 | 0.83 | 0.81 | 1.30 | 1.48 | 33.12 | 24.95 | 89.15 | 81.64 |
| host | f64 | 6 | chr2 | 0.86 | 0.80 | 1.43 | 1.52 | 26.24 | 30.98 | 126.14 | 132.94 |
| host | f64 | 8 | chr2 | 0.86 | 0.85 | 1.45 | 1.52 | 26.99 | 25.46 | 167.60 | 163.89 |

### locust, host and CUDA (2026-12-19 12:03–12:18, `GATE=1`, no run contended: others at most 4 % of a core)

#### Untimed (the summary's median of 10 evaluations)

| backend | precision | p | part | strategy main | strategy branch | main (ms) | branch (ms) | spread main (ms) | Δ median | ranges | errors equal |
| --- | --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| cuda | f32 | 3 | chr2 | Dense | Dense | 11.05, 10.86, 11.01, 11.05, 10.80 | 10.69, 10.56, 10.68, 10.40, 10.92 | 0.25 | -0.33 (-3.0%) | overlap | yes |
| cuda | f32 | 3 | dense | Dense | Dense | 10.68, 11.17, 10.91, 11.02, 11.04 | 10.88, 10.85, 10.90, 10.74, 10.80 | 0.50 | -0.18 (-1.6%) | overlap | yes |
| cuda | f32 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 12.63, 12.40, 12.41, 12.55, 12.60 | 12.60, 12.32, 12.32, 12.67, 12.44 | 0.24 | -0.11 (-0.9%) | overlap | yes |
| cuda | f32 | 6 | dense | Dense | Dense | 14.27, 14.10, 13.98, 14.04, 14.10 | 13.99, 14.03, 14.12, 13.92, 14.16 | 0.29 | -0.08 (-0.6%) | overlap | yes |
| cuda | f32 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 13.82, 13.91, 13.76, 13.95, 13.91 | 14.14, 13.82, 14.13, 14.18, 13.85 | 0.19 | +0.22 (+1.6%) | overlap | yes |
| cuda | f32 | 8 | dense | Dense | Dense | 20.06, 19.81, 19.72, 19.81, 20.05 | 19.88, 19.67, 19.97, 19.93, 19.88 | 0.34 | +0.06 (+0.3%) | overlap | yes |
| cuda | f64 | 3 | chr2 | Dense | Dense | 16.39, 15.39, 15.43, 15.45, 15.59 | 16.12, 16.42, 15.35, 16.27, 16.24 | 1.00 | +0.79 (+5.1%) | overlap | yes |
| cuda | f64 | 3 | dense | Dense | Dense | 16.53, 16.37, 15.58, 15.37, 16.35 | 15.42, 16.28, 15.64, 16.28, 16.18 | 1.16 | -0.17 (-1.0%) | overlap | yes |
| cuda | f64 | 6 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 18.61, 17.85, 18.81, 18.79, 18.00 | 17.60, 17.89, 17.85, 18.58, 17.73 | 0.95 | -0.76 (-4.1%) | overlap | yes |
| cuda | f64 | 6 | dense | Dense | Dense | 21.37, 21.52, 22.13, 20.85, 21.43 | 21.54, 21.50, 21.44, 21.45, 21.76 | 1.28 | +0.07 (+0.3%) | overlap | yes |
| cuda | f64 | 8 | chr2 | PlaneWave, merge and shift on the device | PlaneWave, merge and shift on the device | 21.09, 20.28, 20.97, 20.77, 20.00 | 21.01, 20.22, 21.01, 20.20, 20.07 | 1.08 | -0.55 (-2.6%) | overlap | yes |
| cuda | f64 | 8 | dense | Dense | Dense | 30.71, 30.66, 30.59, 29.61, 30.49 | 30.65, 30.55, 30.57, 29.57, 30.98 | 1.10 | -0.02 (-0.1%) | overlap | yes |
| host | f32 | 3 | chr2 | Batched | Batched | 24.91, 24.96, 24.82, 24.64, 25.32 | 24.81, 25.05, 24.83, 24.68, 25.21 | 0.68 | -0.07 (-0.3%) | overlap | yes |
| host | f32 | 6 | chr2 | Batched | Batched | 34.49, 34.34, 34.46, 34.40, 34.20 | 34.15, 34.05, 34.32, 34.07, 34.00 | 0.29 | -0.33 (-1.0%) | overlap | yes |
| host | f32 | 8 | chr2 | PlaneWave | PlaneWave | 38.49, 38.25, 38.17, 38.51, 38.34 | 38.03, 37.92, 38.22, 38.09, 37.95 | 0.33 | -0.31 (-0.8%) | overlap | yes |
| host | f64 | 3 | chr2 | Batched | Batched | 48.12, 47.91, 48.26, 48.09, 48.31 | 48.20, 48.11, 48.26, 47.59, 47.93 | 0.40 | -0.01 (-0.0%) | overlap | yes |
| host | f64 | 6 | chr2 | Batched | Batched | 65.07, 64.95, 64.88, 65.31, 64.98 | 65.22, 65.39, 64.99, 65.12, 64.98 | 0.43 | +0.14 (+0.2%) | overlap | yes |
| host | f64 | 8 | chr2 | PlaneWave | PlaneWave | 71.56, 71.61, 71.28, 71.66, 71.27 | 71.81, 71.78, 71.54, 71.74, 71.09 | 0.39 | +0.18 (+0.3%) | overlap | yes |

#### Kinds timed (`sync`: medians over the runs of the kind table's means)

| backend | precision | p | part | load main | load branch | output main | output branch | other main | other branch | evaluation main | evaluation branch |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cuda | f32 | 3 | chr2 | 0.30 | 0.30 | 0.93 | 0.91 | 5.70 | 5.64 | 10.87 | 10.81 |
| cuda | f32 | 3 | dense | 0.30 | 0.29 | 0.94 | 1.01 | 5.70 | 5.66 | 11.01 | 10.92 |
| cuda | f32 | 6 | chr2 | 0.34 | 0.34 | 1.02 | 1.01 | 5.77 | 5.62 | 12.76 | 12.71 |
| cuda | f32 | 6 | dense | 0.30 | 0.30 | 1.01 | 1.01 | 5.65 | 5.61 | 14.26 | 14.20 |
| cuda | f32 | 8 | chr2 | 0.34 | 0.33 | 1.01 | 1.01 | 5.79 | 5.66 | 14.23 | 14.11 |
| cuda | f32 | 8 | dense | 0.30 | 0.31 | 1.01 | 1.04 | 5.74 | 5.61 | 20.06 | 20.02 |
| cuda | f64 | 3 | chr2 | 0.67 | 0.68 | 1.33 | 1.34 | 6.94 | 7.05 | 15.00 | 15.12 |
| cuda | f64 | 3 | dense | 0.68 | 0.67 | 1.33 | 1.33 | 7.93 | 7.00 | 15.96 | 15.02 |
| cuda | f64 | 6 | chr2 | 0.68 | 0.68 | 1.32 | 1.33 | 6.95 | 6.87 | 17.47 | 17.38 |
| cuda | f64 | 6 | dense | 0.68 | 0.67 | 1.31 | 1.32 | 7.83 | 7.97 | 20.90 | 21.05 |
| cuda | f64 | 8 | chr2 | 0.68 | 0.68 | 1.29 | 1.31 | 7.62 | 6.96 | 20.32 | 19.72 |
| cuda | f64 | 8 | dense | 0.68 | 0.67 | 1.32 | 1.34 | 7.94 | 7.88 | 29.99 | 29.97 |
| host | f32 | 3 | chr2 | 0.22 | 0.21 | 0.59 | 0.60 | 8.76 | 8.80 | 24.91 | 24.91 |
| host | f32 | 6 | chr2 | 0.22 | 0.22 | 0.61 | 0.59 | 9.37 | 9.15 | 34.22 | 34.18 |
| host | f32 | 8 | chr2 | 0.28 | 0.28 | 0.61 | 0.59 | 9.16 | 9.09 | 38.12 | 38.05 |
| host | f64 | 3 | chr2 | 0.32 | 0.32 | 0.66 | 0.66 | 11.84 | 11.54 | 48.07 | 48.05 |
| host | f64 | 6 | chr2 | 0.33 | 0.33 | 0.64 | 0.65 | 11.72 | 11.92 | 65.16 | 65.33 |
| host | f64 | 8 | chr2 | 0.35 | 0.34 | 0.65 | 0.65 | 10.75 | 11.15 | 71.38 | 71.68 |

Every row overlaps or is faster, errors equal: D9 passes on both machines.

## 6. Reproduction

- The parts: `REPEATS=21 tools/helmholtz/tasks/cha-22-parts.sh <out> 2 40` (Kathleen: `tools/kathleen/submit.sh -- run.sbatch
  '<that command>'`; locust through `tools/gh200/remote.sh`, detached).
- D9: `GATE=1 tools/helmholtz/tasks/group-a-anchor.sh <main tree> <branch tree> <out>` on locust; on Kathleen
  `STAGES=anchor` and `STAGES=aligned tools/helmholtz/tasks/group-a-kathleen.sh <main tree> <main tree> <out>` in a
  `singlenode` job from the branch's tree; tables `python3 tools/helmholtz/tasks/group-a-tables.py <out>/anchor main branch`.
