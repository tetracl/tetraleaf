# Helmholtz CH8.1b: the byte cap

Task record `docs/helmholtz/tasks/CH8.1b.md`; proposal §6.6 (amended at CH8.1a: the replicated top capped in bytes,
multipoles exchanged); CH8.1a's question 1, signed off 2026-12-12 on #333 ("Q1-3 as recommended"): R's all-gather
buffers at most 1 GiB per node, each rank's 1 GiB over the ranks per node, the most-read boxes first, the rest through the
multipole exchange. The plan's sign-off (2026-12-12): questions 1–4 as recommended (`TopCap` with
`TopExchange::with_cap` and `Evaluator::with_options`; every integer threshold under a byte cap; the gathered buffer
counted alone; no D9). Runs by `tools/helmholtz/tasks/ch8-1b-runs.sh`, tables by `tools/helmholtz/tasks/ch8-1b-tables.py` (on
`tools/helmholtz/common.py` and `tools/helmholtz/tasks/ch8-1a-tables.py`); raw outputs in `~/projects/fmm-archive/kathleen/ch8-1b/`.
Reproduce (`<R>` an out-dir, `<B>` `target/release/examples/helmholtz_accuracy`):

```sh
tools/helmholtz/tasks/ch8-1b-runs.sh <B> <R>/kathleen-2n 80 cap-500 off-500 w3cap-500 w3off-500 cap-1000 off-1000    # 2 nodes, test
tools/helmholtz/tasks/ch8-1b-runs.sh <B> <R>/kathleen-4n 160 cap-500 off-500 w3cap-500 w3off-500 cap-1000 off-1000   # 4 nodes, small
tools/helmholtz/tasks/ch8-1b-tables.py <R>/kathleen-2n <R>/kathleen-4n
```

Machine: Kathleen, Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores, 192 GB per node, Open MPI 4.1.6 over Omni-Path, one rank
per core (`--map-by ppr:20:socket:PE=1 --bind-to core`), BLAS threads 1: job 690851 (2 nodes, `test`, node-c11a-[105,110]),
690850 (4 nodes, `small`, node-c11a-[036,057,116,120]); the build 690848. Every case at ε = 10⁻⁶ under the library's
defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost --diagonal-build interpolated --pruning default
--node-tables auto`), the work-weighted cut off, one evaluation, `--levels --top --node-memory 20`: W1 at kD = 500
(N = 1,989,437) and 1000 (7,957,748), W3 at 10⁶ points and kD = 500; each under the new default cap (`--top-bytes
default`, 1 GiB per node, 26,843,545 bytes per rank at 40 ranks per node) and without a byte cap (`--top-bytes off`,
CH8.1a's top), one launch each, in one job per node count. Bits, memory and traffic: the node-memory sampler runs in every
launch, and the evaluation's seconds are printed but read by nothing here (decision 11 of the plan to H9.G: they are CH8.2's).
The jobs ran the harness before its exact-bytes columns (added at the review, the same binary otherwise): the tables take
the buffer per rank exactly from the per-level table (R's boxes × a multipole's values × 8) and the cap as the default's.

## 1. The change

- `tetraleaf-plan`: `TopCap { boxes, bytes }` (default `TOP_MAX_BOXES` boxes and no byte cap, `TopExchange::new`'s);
  `TopExchange::with_cap`: without a byte cap the threshold ladder of before (max(2, ⌈P/16⌉), then powers of two), with one
  every integer from max(2, ⌈P/16⌉) to P, the first at which R holds at most `boxes` boxes and its gathered buffer at most
  `bytes` bytes; one all-reduce carries the boxes (and under a byte cap the values) per candidate; the cap agreed with the
  sizes (a different cap on any rank is `SizesDisagree` on every rank). `Evaluator::with_options(…, ExchangeOptions {
  routing, node, top_cap })`; `new` and `with_routing` build the default cap, so Laplace's `Fmm` (which calls
  `with_routing`) is unchanged. The multipole exchange already left out what R and the reduction deliver, so a box the cap
  moves out of R is sent to its readers by it; no change there.
- `tetraleaf-exec`: `TopBytes::{PerNode(bytes), Unbounded}`, default `PerNode(TOP_NODE_BYTES)` = 1 GiB;
  `HelmholtzFmmBuilder::top_bytes`; the evaluator's cap per rank the node's bytes over `ranks_per_node` (the largest number
  of ranks on a node, the tables' divisor); `HelmholtzFmm::top_cap`, `top_threshold`.
- `tetraleaf-validate`: `Case::top_bytes` (`Unbounded` in `Case::new`, the library's in `Case::defaults`), `--top-bytes
  off|default|node:MiB` (the example's own default `off`, as before), `Row::top`, `RankMemory::messages`; the table "Top
  and stores per rank and node" gains, after the checksum, the cap and the buffer per rank in bytes, the threshold, and the
  multipole exchange's values and messages received.

## 2. Per launch

| out-dir | stage | ranks × threads | nodes | ranks per node | cap MiB per rank | threshold | top boxes | buffer MiB per rank | top MiB node | stores MiB node | Pss peak GB | exchange MiB | exchange messages | evaluate s | checksum |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| kathleen-2n | cap-1000 | 80 × 1 | 2 | 40 | 25.600 | 66 | 28 | 25.02 | 1980.2 | 14407.9 | 46.014 | 4173.0 | 4953 | 10.088 | 674f1ef4da0032c2 |
| kathleen-2n | cap-500 | 80 × 1 | 2 | 40 | 25.600 | 17 | 178 | 24.09 | 1650.2 | 3977.7 | 14.442 | 587.5 | 3113 | 1.761 | 43c84381e23db8ea |
| kathleen-2n | off-1000 | 80 × 1 | 2 | 40 | – | 5 | 1392 | 202.15 | 11023.0 | 14407.9 | 48.187 | 778.5 | 2281 | 10.193 | 674f1ef4da0032c2 |
| kathleen-2n | off-500 | 80 × 1 | 2 | 40 | – | 5 | 1392 | 63.94 | 3432.8 | 3977.7 | 15.577 | 231.2 | 1581 | 1.788 | 43c84381e23db8ea |
| kathleen-2n | w3cap-500 | 80 × 1 | 2 | 40 | 25.600 | 28 | 171 | 24.96 | 1801.3 | 4477.8 | 14.390 | 1354.7 | 2472 | 3.060 | 90a8b29d243bb93b |
| kathleen-2n | w3off-500 | 80 × 1 | 2 | 40 | – | 5 | 3595 | 138.26 | 6972.9 | 4477.8 | 17.208 | 90.0 | 353 | 3.100 | 90a8b29d243bb93b |
| kathleen-4n | cap-1000 | 160 × 1 | 4 | 40 | 25.600 | 131 | 28 | 25.02 | 1992.8 | 12453.1 | 41.993 | 7650.9 | 10448 | 7.360 | 674f1ef4da0032c2 |
| kathleen-4n | cap-500 | 160 × 1 | 4 | 40 | 25.600 | 30 | 190 | 25.04 | 1703.0 | 3529.9 | 13.514 | 995.5 | 6629 | 1.250 | 43c84381e23db8ea |
| kathleen-4n | off-1000 | 160 × 1 | 4 | 40 | – | 10 | 1185 | 187.97 | 10395.0 | 12453.1 | 43.835 | 1403.9 | 5795 | 7.328 | 674f1ef4da0032c2 |
| kathleen-4n | off-500 | 160 × 1 | 4 | 40 | – | 10 | 1185 | 59.03 | 3215.0 | 3529.9 | 14.488 | 424.1 | 4283 | 1.296 | 43c84381e23db8ea |
| kathleen-4n | w3cap-500 | 160 × 1 | 4 | 40 | 25.600 | 49 | 177 | 25.44 | 1831.9 | 3821.5 | 13.084 | 2325.0 | 5125 | 2.046 | 90a8b29d243bb93b |
| kathleen-4n | w3off-500 | 160 × 1 | 4 | 40 | – | 10 | 2733 | 115.06 | 5926.5 | 3821.5 | 15.284 | 371.1 | 1598 | 2.053 | 90a8b29d243bb93b |


"cap MiB per rank" 25.600 is 1 GiB over 40 ranks; "buffer MiB per rank" R's gathered buffer (the same on every rank);
"top MiB node" the largest node's buffers and the slots the gather writes (CH8.1a's measure); "stores MiB node" the
largest node's multipole and local stores; "Pss peak GB" the node's summed `Pss` at its peak (`--node-memory`); "exchange"
the multipole exchange's values (MiB) and messages received per evaluation, summed over the ranks and levels; "evaluate
s" the slowest rank's evaluation, one launch with the sampler on (not read here).

## 3. Capped against uncapped

| out-dir | case | ranks × threads | buffer MiB per rank, off → cap | buffers removed GiB per node | Pss peak GB, off → cap | Pss fall GB | fall / removed | exchange MiB, off → cap | exchange ratio | messages, off → cap | messages ratio |
| --- | --- | --- | --- | ---: | --- | ---: | ---: | --- | ---: | --- | ---: |
| kathleen-2n | W1 kD = 1000 | 80 × 1 | 202.15 → 25.02 | 6.919 | 48.187 → 46.014 | 2.173 | 0.29 | 778.5 → 4173.0 | 5.36 | 2281 → 4953 | 2.17 |
| kathleen-2n | W1 kD = 500 | 80 × 1 | 63.94 → 24.09 | 1.557 | 15.577 → 14.442 | 1.135 | 0.68 | 231.2 → 587.5 | 2.54 | 1581 → 3113 | 1.97 |
| kathleen-2n | W3 (N = 1000000) kD = 500 | 80 × 1 | 138.26 → 24.96 | 4.426 | 17.208 → 14.390 | 2.818 | 0.59 | 90.0 → 1354.7 | 15.06 | 353 → 2472 | 7.00 |
| kathleen-4n | W1 kD = 1000 | 160 × 1 | 187.97 → 25.02 | 6.365 | 43.835 → 41.993 | 1.842 | 0.27 | 1403.9 → 7650.9 | 5.45 | 5795 → 10448 | 1.80 |
| kathleen-4n | W1 kD = 500 | 160 × 1 | 59.03 → 25.04 | 1.328 | 14.488 → 13.514 | 0.974 | 0.68 | 424.1 → 995.5 | 2.35 | 4283 → 6629 | 1.55 |
| kathleen-4n | W3 (N = 1000000) kD = 500 | 160 × 1 | 115.06 → 25.44 | 3.501 | 15.284 → 13.084 | 2.200 | 0.59 | 371.1 → 2325.0 | 6.26 | 1598 → 5125 | 3.21 |


"buffers removed" is the buffer per rank removed times the 40 ranks of a node; "fall / removed" the node's peak `Pss` fall
over it (GB over GB).

## 4. The reading (stated in the plan before the runs)

1. **Bits.** Every checksum of a case is the same under the cap and without it, at 80 and 160 ranks, and equal to
   CH8.1a's (W1 kD = 500 `43c84381e23db8ea`, kD = 1000 `674f1ef4da0032c2`, W3 `90a8b29d243bb93b`), which equal CH8.0b's
   and CH8.0c2b's on `main` for the same settings: the cap moves only routes. Passed. The one-rank FMM's bits on P ranks
   under each cap (`Unbounded`, the default, half the unbounded buffer, 0 bytes): `check_top_cap` at 1–6 ranks on the M6,
   2 and 4 in CI, and 80 on Kathleen (`mpi.sbatch 80`, §6).
2. **The cap holds.** The gathered buffer per rank is within 26,843,545 bytes on all 6 capped launches (24.09–25.44 MiB
   against 25.600), so the buffers per node are within 1 GiB. Passed.
3. **Memory against CH8.1a.** The cap removes 1.33–1.56 GiB of buffers per node at kD = 500, 6.37–6.92 at kD = 1000 and
   3.50–4.43 on W3, and the node's peak `Pss` falls on every run: 0.97–1.14 GB, 1.84–2.17 GB and 2.20–2.82 GB. At
   kD = 500 and on W3 the fall is 0.59–0.68 of the buffers removed, above the plan's half; **at kD = 1000 it is 0.27–0.29,
   below it** on both node counts. There the multipole exchange receives 5.4× the values it did (summed over the ranks,
   778.5 → 4,173.0 MiB at 80 ranks, 1,403.9 → 7,650.9 at 160: 1.5–1.7 GiB more per node), and its send and forwarding
   buffers grow with it: the exchange's own buffers take most of what R's buffers gave. As the plan's reading says, a
   question asks whether the exchange's buffers need their own count (question 1).
4. **Traffic** (for CH8.2). R falls from 1,185–1,392 boxes (threshold 5 at 80 ranks, 10 at 160) to 178–190 at kD = 500
   (threshold 17, 30), 28 at kD = 1000 (66, 131) and 171–177 on W3 (28, 49), from 2,733–3,595. The exchange's values
   received grow 2.35–2.54× at kD = 500, 5.36–5.45× at kD = 1000 and 6.26–15.06× on W3; its messages 1.55–1.97×,
   1.80–2.17× and 3.21–7.00×. The evaluation's seconds (one launch each, the sampler on) are within 4 % of the uncapped
   ones in both directions; they are CH8.2's to time.

Not run: locust (the roadmap names Kathleen alone for CH8.1b; CH8.1a's locust runs at 72 × 1 give a cap of 14.2 MiB per
rank there, which CH8.2 meets with its timings) and 40 × 1 on one node (the *Done when* names 2 × 40 and 4 × 40).

## 5. What the cap does not change

- The stores: every capped launch holds the same stores as its uncapped twin (the slots of a box R no longer delivers
  are filled by the exchange); the ghosts' locals are CH8.1d's.
- The default's integer ladder applies whenever the byte cap is set, also where 1 GiB does not bind: where the box cap
  binds alone (more than 4,096 boxes at the minimum threshold, none of these runs), R can then differ from `Unbounded`'s
  at the same counts. Only routes differ.
- No calibration read the old top: the degree rules, the near rules' constants, Batched's crossover, the waves' cost model
  and CHA.7d's cost model (compute only) see no exchange. The work-weighted cut's weights (CH8.1c's *Done when*, now
  CH8.2's) leave the exchange out, as before.

## 6. Checks

Kathleen: the code at 91074bb4 (690855–690857), the same as the PR's but for its records, and at 96036530 (690875,
690902: with `main`'s CH9.0a, `tetraleaf-ref` only). The later merge of `main` (CH0.8b, CH9.0b1, CH9.0b2) is CI's.

- `check.sbatch root strict`, job 690855 (node-c11b-001): `cargo fmt -- --check`, Clippy (default and `--examples`),
  `cargo test` (every default member at one rank, opt-level 0, the Helmholtz executables and `tetraleaf-validate`'s
  `helmholtz_accuracy` included: 8,987 s), `cargo doc`, `cargo clippy --workspace --all-targets -- -D warnings`: all
  passed. `cargo test --workspace` (a repeat of `cargo test` with `tetraleaf-kernels` without a backend) passed every
  executable up to `helmholtz_node` and was cut by the job's 4-hour limit in `helmholtz_yukawa`.
- `mpi.sbatch 1 2 4 8`, job 690856 (node-c11a-018): `mpi_regressions`, `mpi_exec`, `mpi_threading`, `invariance` and
  `helmholtz_fmm` passed at 1, 2, 4 and 8 ranks (each twice: 690857's build wrote the same list); cut by the 2-hour limit.
- `mpi.sbatch 80`, job 690857 (2 nodes, `test`): the same five passed at 80 ranks (twice); cut by the 1-hour limit.
- `mpi.sbatch 8 80` with `MPI_TESTS_ONLY` the rest of the list (`helmholtz_m2l`, `helmholtz_near`, `helmholtz_yukawa`,
  `helmholtz_node`, `node_window`), job 690875 (2 nodes, `small`, node-c11b-[001,004]): `helmholtz_near` at 8,
  `helmholtz_node` and `node_window` at 8 and 80 passed; `helmholtz_m2l` at 8 and 80, `helmholtz_near` at 80 and
  `helmholtz_yukawa` at 8 and 80 reached RUN_TIMEOUT's 900 s at opt-level 0, each still passing checks when stopped
  (`helmholtz_m2l` took 2,664 s at one rank in 690855). Jobs 690871 and 690874 (the same list, launched together) raced on
  the list's file and were cancelled or failed in the build.
- The same three at CI's opt-level 1 (RUN_TIMEOUT 1800 s), job 690902 (2 nodes, `small`, node-c11a-[002-003]):
  `helmholtz_near` and `helmholtz_yukawa` passed at 8 and 80 ranks. `helmholtz_m2l` failed at 8 and 80 in
  `check_table_store` ("the defaults" on the sphere: under the default tables per node, CH8.0d, rank 7's share of the
  table parts is empty and the check asks every rank for one). `main` at bb0c5fcc fails the same way (job 690908,
  node-c11b-032, 8 ranks): not this task's; CHA.18 added to the roadmap. `helmholtz_m2l`'s checks after
  `check_table_store` have not run above 4 ranks.
- Not run on Kathleen: the octree examples (unchanged), `check.sbatch`'s simd and kernels groups (unchanged crates; CI).

The M6 (opt-level 1, `HWLOC_COMPONENTS=-darwin`): `cargo fmt --all`; Clippy `-D warnings` of `tetraleaf-plan`,
`tetraleaf-exec` and `tetraleaf-validate` with `--all-targets`, and of exec and validate with `rustfft`; `cargo check
--features cpu` of exec, validate and bench, all targets; `cargo doc` with `-D warnings`; `mpi_regressions` at 1, 2, 4, 6,
8 ranks (and 1, 2, 4, 6 after the review); `helmholtz_fmm` at 1, 2, 4; `helmholtz_accuracy` (validate) at 1 and 2; after the
merge of `main` at bb0c5fcc, Clippy of the three crates and `helmholtz_accuracy` at one rank. All passed. CI runs on the
PR (#336).
