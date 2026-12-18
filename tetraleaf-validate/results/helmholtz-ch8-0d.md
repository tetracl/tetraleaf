# Helmholtz CH8.0d: the node window's measurements and default

Task record `docs/helmholtz/tasks/CH8.0d.md`; design `docs/design/node-tables.md`. Runs by `tools/helmholtz/tasks/ch8-0d-runs.sh`,
tables by `tools/helmholtz/tasks/ch8-0d-tables.py` (on `tools/helmholtz/common.py`); raw outputs in
`~/projects/fmm-archive/kathleen/runs/ch8-0d/` and `~/projects/fmm-archive/locust/runs/ch8-0d/`. Reproduce (Kathleen, one
node, `<R>` an out-dir, `<B>` `target/release/examples/helmholtz_accuracy`):

```sh
MEMORY=1 tools/helmholtz/tasks/ch8-0d-runs.sh <B> <R>/mem 40 1 rank-100 node-100 rank-500 node-500 rank-1000 node-1000 \
    sigrank-500 sigrank-1000 batrank-100 batnode-100 batrank-500 batnode-500 w2rank-30 w2node-30
MEMORY=1 tools/helmholtz/tasks/ch8-0d-runs.sh <B> <R>/mem-w3 40 1 w3rank-500 w3node-500
MEMORY=1 tools/helmholtz/tasks/ch8-0d-runs.sh <B> <R>/mem 10 4 rank-100 node-100 rank-500 node-500 rank-1000 node-1000  # and 1 40
tools/helmholtz/tasks/ch8-0d-runs.sh <B> <R>/a 40 1 rank-100 node-100 … batrank-500 batnode-500  # pass a; 4 10, 1 40 (node)
tools/helmholtz/tasks/ch8-0d-runs.sh <B> <R>/b 40 1 batnode-500 batrank-500 … node-100 rank-100  # pass b, reversed
tools/helmholtz/tasks/ch8-0d-tables.py <R>/a <R>/b <R>/mem <R>/mem-w3
```

locust the same at 72 × 1, 8 × 9 and 1 × 72 (`rank`, `node`; the timed passes at kD = 100 and 500), and the passes `shm-a`,
`shm-b`, `shm-mem` with Open MPI's backing directories set to `/dev/shm` (§5).

Machines: Kathleen, Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores, 192 GB, Open MPI 4.1.6, one node per job, `--map-by
slot:PE=<40/ranks> --bind-to core`, BLAS threads 1: memory job 690390 (node-c11b-018) and 690395 (W3), timed job 690391
(node-c11a-066, both passes on the same node), the 2-node check 690392 (node-c11a-[066,062]). locust, NVIDIA Grace
(Neoverse-V2, NEON), 72 cores, 470 GB, Open MPI 5.0.10, `--map-by slot:PE=<72/ranks> --bind-to core`; load 1.6 before the
runs and between them (the GPU idle; 86 GB of its memory held by another user), our own launches the only load during them.
Every case W1 (and W2, W3 where named) at ε = 10⁻⁶, the library's defaults with the pruning (`--near-v cost --near-wx cost
--m2l auto-pw --diagonal auto --diagonal-build interpolated --pruning default`), `--evaluations 3`; "evaluate s" is the
third evaluation's, the slowest rank's.

## 1. The measure: the resident memory per node

`helmholtz_accuracy`'s `Row::memory` sums the ranks' `VmRSS`/`VmHWM`, and a page of a shared window counts once for every
rank that read it, so the sum cannot show what the window saves (the column Σ VmHWM below: 30.7 GB per node with the
windows against 29.3 GB without at kD = 500, 40 × 1). The new `tetraleaf_validate::node_memory` (`--node-memory ms`,
`Row::node_memory`) samples each rank's **proportional set size** (`Pss` of `/proc/self/smaps_rollup`: a page shared by n
processes counts 1/n in each) every 20 ms with a wall-clock stamp, from before the build to after the last evaluation, and
sums the series over the node by time: the node's sum before the build, its peak and its end, shared pages once. The node's
first rank also samples `/proc/meminfo`'s used memory (MemTotal − MemAvailable). Memory launches are not timed (the sampler
reads the page tables under the memory-map lock). The harness's column "samples" counts the node's sum's instants, every
rank's samples together (about the ranks times each rank's); at 20 ms a run of 0.4 s has about 20 per rank (1 × 40 and
1 × 72 at kD = 100: 19–20 and 11 in all), so a peak shorter than 20 ms can be missed there.

Checks of the measure: on Kathleen's exclusive nodes the node's used memory grows with the Pss sum within 0.04–1.3 GB on
every 40 × 1 case (kD = 1000 per rank: 112.5 against 113.7 GB; per node 38.8 against 39.6 GB). The 2-node launch (job
690392, 80 ranks, W1 at kD = 500 per node) reported 2 nodes of 40 ranks, the larger peak 10.6 GB growth, and the 40 × 1
checksum. On locust Open MPI backs the windows with files under `TMPDIR` on `/data` (XFS, `tools/gh200/env.sh`), which
`/proc/meminfo` counts as reclaimable page cache: its used growth there misses the windows (72 × 1, kD = 100 per node:
0.06 GB against a Pss growth of 1.85 GB), so the Pss sum is the measure on both machines. `VmHWM` comes from the kernel's
per-thread RSS counters, which lag the pages: a one-rank sum read 113.1 MB against a Pss of 115.4 MB (job 690393), so it is
not a bound on Pss (the test's first check assumed one and was corrected).

## 2. The resident memory per node

The growth of the node's Pss sum over the run (GB; before: the harness's own arrays and MPI's, the points and the oracle's
share): peak and at the end of the third evaluation. "same" or "other" levels: whether the two settings' checksums agree
(the per-node budgets admit levels the per-rank budgets send elsewhere).

**Kathleen**

| layout | kD | setting | Pss before | peak growth | end growth | Σ VmHWM | node ÷ rank (peak) | levels |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 40 × 1 | 100 | rank / node | 0.49 | 1.557 / 0.796 | 1.557 / 0.796 | 3.36 / 3.70 | 0.51 | same |
| 40 × 1 | 500 | rank / node | 4.16 | 24.20 / 12.49 | 24.20 / 12.49 | 29.3 / 30.7 | 0.52 | same |
| 40 × 1 | 1000 | rank / node | 15.6 | 113.7 / 39.6 | 113.7 / 39.5 | 130.3 / 108.0 | 0.35 | other (per rank: levels 2–3 RCR) |
| 40 × 1 | 500 | node, signatures per rank | 4.16 | 16.72 | 16.72 | 28.9 | 0.75 (node ÷ this) | same |
| 40 × 1 | 1000 | node, signatures per rank | 15.6 | 45.39 | 45.24 | 126.5 | 0.87 (node ÷ this) | other (as per rank) |
| 40 × 1 | 100 | `--m2l batched` rank / node | 0.49 | 1.556 / 1.278 | 1.556 / 1.112 | 3.37 / 10.2 | 0.82 | other (per node: Batched on level 4, 331 MB) |
| 40 × 1 | 500 | `--m2l batched` rank / node | 4.16 | 24.21 / 12.86 | 24.21 / 12.86 | 29.3 / 43.9 | 0.53 | other (per node: Batched on level 6, 531 MB) |
| 40 × 1 | 100 | `--m2l dense` rank / node | 0.49 | 1.556 / 1.134 | 1.556 / 1.112 | 3.37 / 10.2 | 0.73 | other (per node: Dense on level 4, 331 MB) |
| 40 × 1 | 500 | `--m2l dense` rank / node | 4.16 | 24.21 / 12.86 | 24.21 / 12.86 | 29.3 / 43.9 | 0.53 | other (per node: Dense on level 6, 531 MB) |
| 40 × 1 | 500 | W3 (10⁶ points) rank / node | 2.26 | 26.44 / 13.80 | 26.44 / 13.80 | 30.4 / 34.7 | 0.52 | same |
| 40 × 1 | 30 | W2 rank / node | 0.36 | 0.602 / 0.402 | 0.602 / 0.402 | 2.32 / 2.38 | 0.67 | same |
| 10 × 4 | 100 | rank / node | 0.13 | 0.545 / 0.347 | 0.545 / 0.347 | 0.78 / 0.83 | 0.64 | same |
| 10 × 4 | 500 | rank / node | 1.04 | 8.475 / 5.836 | 8.475 / 5.836 | 9.62 / 10.2 | 0.69 | same |
| 10 × 4 | 1000 | rank / node | 3.91 | 31.82 / 21.68 | 31.34 / 21.05 | 35.9 / 38.5 | 0.68 | same |
| 1 × 40 | 100 | rank / node | 0.04 | 0.203 / 0.207 | 0.203 / 0.207 | 0.23 / 0.23 | 1.02 | same |
| 1 × 40 | 500 | rank / node | 0.13 | 3.492 / 3.568 | 3.333 / 3.409 | 3.62 / 3.69 | 1.02 | same |
| 1 × 40 | 1000 | rank / node | 0.41 | 14.15 / 14.28 | 13.64 / 13.77 | 14.6 / 14.7 | 1.01 | same |

**locust**

| layout | kD | setting | Pss before | peak growth | end growth | Σ VmHWM | node ÷ rank (peak) | levels |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 72 × 1 | 100 | rank / node | 0.71 | 3.212 / 1.851 | 3.212 / 1.851 | 6.33 / 6.86 | 0.58 | same |
| 72 × 1 | 500 | rank / node | 7.27 | 47.90 / 22.91 | 47.90 / 22.91 | 59.1 / 56.9 | 0.48 | other (per rank: level 2 RCR) |
| 72 × 1 | 1000 | rank / node | 27.9 | 208.3 / 69.7 | 208.3 / 69.7 | 241.6 / 191.5 | 0.33 | other |
| 8 × 9 | 100 | rank / node | 0.08 | 0.599 / 0.453 | 0.599 / 0.453 | 0.76 / 0.79 | 0.76 | same |
| 8 × 9 | 500 | rank / node | 0.82 | 9.474 / 7.709 | 9.474 / 7.709 | 10.4 / 11.1 | 0.81 | same |
| 8 × 9 | 1000 | rank / node | 3.11 | 36.71 / 29.10 | 36.26 / 28.59 | 40.0 / 42.0 | 0.79 | same |
| 1 × 72 | 100 | rank / node | 0.02 | 0.303 / 0.306 | 0.303 / 0.306 | 0.30 / 0.31 | 1.01 | same |
| 1 × 72 | 500 | rank / node | 0.11 | 6.002 / 6.042 | 5.843 / 5.883 | 6.11 / 6.15 | 1.01 | same |
| 1 × 72 | 1000 | rank / node | 0.39 | 24.02 / 23.95 | 23.51 / 23.44 | 24.4 / 24.3 | 1.00 | same |

- **Many ranks per node.** At one rank per core the windows halve the node's growth at the same levels (0.51–0.52× on W1
  at kD = 100 and 500 and on W3, Kathleen; 0.58× at kD = 100 on locust) and cut it to a third where per rank sends levels
  to RCR (0.35× at kD = 1000 on Kathleen: 39.6 against 113.7 GB; 0.33× on locust: 69.7 against 208.3 GB). What per rank
  holds 40 or 72 times and per node once: the diagonal tables (130 MB at kD = 500, 499 MB at kD = 1000), the RCR tables
  (57 and 363 MB a copy; 1.68 GB a rank where per rank runs levels 2–3 on RCR), the conversions; the node's signature buffer
  (2.4 GB at kD = 1000, 40 × 1) replaces each rank's own signatures (`sigrank`: 45.4 against 39.6 GB).
- **One rank per node, and the fill's second copy.** At one rank per node every table is built once either way, and per
  node's peak is 1–2 % above per rank's on Kathleen (+4, +76, +131 MB at kD = 100, 500, 1000) and −0.3 to +1 % on locust.
  The end growth is above by the same amounts, so the excess is not the fill's transient second copy (the buffers beside
  the windows, which would raise the peak alone); not diagnosed (a likely cause: the allocator keeping the pages of the
  private shares freed after their copy into the buffers, which Pss counts). No run isolates the transient copy either: at
  40 × 1 the peak and the end growth are equal, the evaluations' buffers dominating. With many ranks per node both sit inside
  the saving (one node copy, 0.5 GB at kD = 1000, against 40 private ones).
- **The matrix families' windows.** Under the defaults W1 runs no Dense, Batched or Classes level on AVX-512 or NEON, and W2
  at kD = 30 runs none on AVX-512 either (Rotation and the waves; CH8.0b's Batched sphere was the test's scenario, not W2).
  Under `--m2l batched` and `--m2l dense` per node keeps the finest level's tables in one window (331 and 531 MB), where
  per rank sends that level to Rotation and the diagonal form; the node then holds 0.53–0.82× of per rank's growth. Classes
  was not run (CH8.0b's bit identity covers its window; its tables are Dense's by class).
- **CH8.0c1's Also** (with a store the leader kept its private diagonal tables beside the window): argued, not run. Since
  CH8.0c2b each rank's store keeps its share only; these runs use no store (the library's default: none).

## 3. The evaluation and the build

Medians of two launches (passes a and b, A B B A), the spread max − min of each setting's evaluation; seconds, the slowest
rank's. The builds' spreads are at most 0.03 s but one: per rank at kD = 500, 40 × 1, 12.3 s with a spread of 3.6 s (the
per-rank diagonal tables, 9.6 s at CH8.0c2b), which leaves its gap to per node's 0.95 s.

**Kathleen** (job 690391, node-c11a-066; the `--m2l dense` rows job 690399, added after the self-review)

| kD | setting | 40 × 1 evaluate | spread | 40 × 1 build | 4 × 10 evaluate | 4 × 10 build | 1 × 40 evaluate | 1 × 40 build | levels at 40 × 1 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 100 | rank | 0.128 | 0.001 | 0.915 | 0.079 | 0.142 | – | – | same |
| 100 | node | 0.074 | 0.001 | 0.104 | 0.075 | 0.092 | 0.094 | 0.145 | same |
| 500 | rank | 3.599 | 0.039 | 12.32 | 2.284 | 1.801 | – | – | same |
| 500 | node | 2.522 | 0.001 | 0.946 | 2.242 | 1.438 | 2.657 | 2.776 | same |
| 500 | node, signatures per rank | 3.633 | 0.007 | 0.878 | – | – | – | – | same |
| 1000 | rank | 54.01 | 0.04 | 47.61 | 11.73 | 7.282 | – | – | other (levels 2–3 RCR) |
| 1000 | node | 13.07 | 0.02 | 4.022 | 11.70 | 6.293 | 13.63 | 13.23 | – |
| 1000 | node, signatures per rank | 55.16 | 0.10 | 5.178 | – | – | – | – | other (as rank) |
| 100 | `--m2l batched` rank | 0.127 | 0.000 | 0.917 | – | – | – | – | other (per node Batched 4) |
| 100 | `--m2l batched` node | 0.154 | 0.002 | 3.038 | – | – | – | – | |
| 500 | `--m2l batched` rank | 3.575 | 0.033 | 10.58 | – | – | – | – | other (per node Batched 6) |
| 500 | `--m2l batched` node | 4.075 | 0.000 | 6.057 | – | – | – | – | |
| 100 | `--m2l dense` rank | 0.129 | 0.001 | 1.058 | – | – | – | – | other (per node Dense 4) |
| 100 | `--m2l dense` node | 0.311 | 0.001 | 2.379 | – | – | – | – | |
| 500 | `--m2l dense` rank | 3.482 | 0.031 | 10.43 | – | – | – | – | other (per node Dense 6) |
| 500 | `--m2l dense` node | 11.90 | 0.017 | 4.863 | – | – | – | – | |

**locust** (72 cores)

| kD | setting | 72 × 1 evaluate | spread | 72 × 1 build | 8 × 9 evaluate | 8 × 9 build | 1 × 72 evaluate | 1 × 72 build | levels at 72 × 1 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 100 | rank | 0.068 | 0.010 | 0.368 | 0.037 | 0.065 | – | – | same |
| 100 | node | 0.048 | 0.002 | 0.204 | 0.035 | 0.055 | 0.038 | 0.088 | same |
| 500 | rank | 3.377 | 0.056 | 2.853 | 1.211 | 0.865 | – | – | other (level 2 RCR) |
| 500 | node | 1.351 | 0.023 | 1.079 | 1.120 | 1.001 | 1.118 | 2.965 | – |

Errors (relative ℓ2 at the 1,000 samples, §9.1) wherever the levels differ, per node: φ 5.9–6.5e-8, ∇φ 1.0–2.1e-7 (W1 at
kD = 1000 on both machines, kD = 500 on locust), within ε = 10⁻⁶; `--m2l batched` per node 5.7–7.0e-8 and 1.2–1.9e-7. Every pair at the
same levels has one checksum over both passes and the three layouts (Kathleen 3b2814f5…, 43c84381…, 674f1ef4…; locust
9d5d35bb…, d595fb7b…, 7e73acbf…).

- **At one rank per core per node is faster everywhere the defaults run.** At the same levels 0.074 against 0.128 s
  (kD = 100) and 2.52 against 3.60 s (kD = 500) on Kathleen, 0.048 against 0.068 s on locust: the signatures once per node
  (CH8.0c2a; per node with the signatures per rank takes per rank's 3.63 s). Where per rank changes the levels the gap is
  4.1× (13.1 against 54.0 s, Kathleen kD = 1000) and 2.5× (1.35 against 3.38 s, locust kD = 500). The build: 0.95 against
  12.3 s and 4.0 against 47.6 s on Kathleen (the parallel fills, CH8.0c2b and CH8.0c3), 0.20 against 0.37 s and 1.08 against
  2.85 s on locust.
- **40 × 1 against 4 × 10 and 1 × 40** (the acceptance's comparison, per node): at kD = 100 0.074, 0.075 and 0.094 s; at
  kD = 500 2.52, 2.24 and 2.66 s; at kD = 1000 13.07, 11.70 and 13.63 s. With the windows 40 × 1 is within 13 % of 4 × 10
  and faster than 1 × 40; without them it was 1.6× (kD = 500) and 4.6× (kD = 1000) slower than 4 × 10. On locust 72 × 1
  per node takes 1.35 s against 1.12 s at 8 × 9 and 1 × 72 (kD = 500).
- **The matrix families from a window are slower here.** Under `--m2l batched` and `--m2l dense` per node keeps a level
  that per rank sends to Rotation and the form, and evaluates slower: Batched 1.2× and 1.14× (0.154 against 0.127 s, 4.08
  against 3.58 s), Dense 2.4× and 3.4× (0.311 against 0.129 s, 11.90 against 3.48 s). The per-rank budget's fallback was the
  faster choice at 40 × 1 for these levels; with the node's budget the only limit is the bytes, and at the finest levels of
  degree 15 the matrices are slower than Rotation and the form whichever memory holds them (Dense is not a default anywhere
  since Phase 6). The leader alone fills the matrix windows (CH8.0b): 2.4–3.0 s at kD = 100 for 331 MB. Neither binds the
  defaults, which run no matrix level on these workloads (§2), but `PerNode` as a default would let an explicit
  `HelmholtzM2l::Dense` or `Batched`, or Auto on a workload where it takes Batched, keep such levels; a time rule that weighs
  the matrix families against the form at many ranks per node is CHA.7d's cost model per level and kind (an Also there).

## 4. The reading (set in the plan before the runs)

The plan: propose `PerNode` on if, at 40 × 1 on Kathleen and 72 × 1 on locust, on every timed case at the same levels per
node's evaluation is not slower than per rank's by more than the larger spread, where per node changes the levels its errors
are within ε = 10⁻⁶, and per node's peak Pss growth is not above per rank's on any memory case; otherwise propose it off,
with the case that fails.

- Time at 40 × 1 and 72 × 1: passes (every same-level pair faster per node; every other-level pair within ε, which is all
  the reading asks of them: under `--m2l batched` and `dense` per node is 1.14–3.4× slower on other levels, §3).
- Memory: fails on the 1 × 40 and 1 × 72 cases by 1–2 % (Kathleen: +4 MB at kD = 100, +76 MB at kD = 500, +131 MB at
  kD = 1000; locust: +3 and +40 MB, and −73 MB at kD = 1000); passes on every case with more than one rank per node
  (0.33–0.82×).

So the reading as written proposes the window **off**, for the one-rank-per-node layouts, where the window has nothing to
share. The PR's question 1 recommends instead the window on wherever a node holds more than one rank (per rank at one rank
per node), which passes the reading on every case it would apply to; that is a change of the reading after the data, and is
recorded as such (its margin: no case fails; at one rank per node it keeps today's behaviour). The budgets with it (question
2): per node chose the same levels at 40 × 1, 10 × 4 and 1 × 40 on every case (one checksum per
kD), the levels of one rank per node, so no node budget sent a level elsewhere under per node here, and the values stay: `DEFAULT_DENSE_NODE_BUDGET` and the signature
budget 8 GiB per node, undivided under `PerNode`, `block_budget` 512 MiB per node.

**Signed off** by the user on 2026-12-10, "Q1-3 as recommended": the default is `NodeTables::Auto`, resolved at build to
`PerNode` where the largest number of ranks on one node is above 1 and to `PerRank` otherwise; the budgets are kept;
locust's `tools/gh200/env.sh` backs the one-sided windows in `/dev/shm` (§5). Proposal §6.4 amended.

## 5. The backing store

- Kathleen: `/dev/shm/tetraleaf-<user>-<job>` (`tools/kathleen/env.sh` sets `TMPDIR` there in jobs), tmpfs of 95 GB (half
  the node's RAM), counted in the node's memory. At 40 × 1 rank 0 maps 45 shared files, 0.96 GB at kD = 500 and 3.44 GB at
  kD = 1000. A node's windows at kD = 1000 under the defaults fit it 27 times over.
- locust: `/data/ucahtbe/tmp` on XFS (`tools/gh200/env.sh` points Open MPI's `btl_sm`, `osc_sm`, `osc_rdma` and `shmem_mmap`
  backing directories at `TMPDIR`, a 2026-10-05 choice against singleton tests leaving 16 MiB files in `/dev/shm`, with the
  note "Phase 5 may want /dev/shm back for multi-rank timings"); the disk is 96 % full (86 GB free); 76 files, 2.8 GB at
  kD = 500 and 7.8 GB at kD = 1000 for 72 × 1. With the four backing directories at `/dev/shm` (tmpfs, 236 GB; passes
  `shm-a`, `shm-b`, `shm-mem`) the evaluation is the same (kD = 500: 1.337 against 1.351 s; kD = 100: 0.052 against
  0.048 s), the memory the same (22.89 against 22.91 GB), and the per-node build faster: 0.669 against 1.079 s at kD = 500,
  0.134 against 0.204 s at kD = 100 (the windows' pages written into a file system's page cache). The PR's question 3.

## 6. Constraints and calibrations

- Bit identity: per node and per rank give one checksum at the same levels on every layout and pass (§3); 80 ranks over
  two nodes give the 40 × 1 checksum (job 690392).
- The calibrations of record (the degree rules, the near rules' constants, the diagonal form's time rule, D8's crossovers)
  were fitted at one rank × threads. At 1 × 40 and 1 × 72 per node and per rank chose the same levels on every case
  (equal checksums), so none of them changes level under either proposal; under the recommendation one rank per node keeps
  `PerRank` outright.
- Laplace: no Laplace file touched.
