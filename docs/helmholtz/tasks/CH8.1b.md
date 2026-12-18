# CH8.1b The byte cap

Started 2026-12-12 on `tbetcke/h-ch8-1b`. Roadmap: "CH8.1b The byte cap" (split from CH8.1 on 2026-12-12, the user: "a
measure, b cap, c weights (Recommended)"; *Needs* CH8.1a, ticked on `main`; *Sign-off:* the plan, for constraint 1 and
`tetraleaf-plan`'s interface). Proposal: §10 CH8.1 ("bit for bit the one-rank output on P ranks; memory per rank and per
node bounded"); §6.6 (amended at CH8.1a: the replicated top capped in bytes, multipoles exchanged); §2 constraints 1, 2,
9. Design: `docs/design/scale-out.md` §4.3 (R by readers, K = 16, R_max = 4,096 boxes). The cap's value: CH8.1a's
question 1, signed off 2026-12-12 on #333 ("Q1-3 as recommended").

## Goal
Cap the replicated top's all-gather buffers in bytes as well as boxes, as an option of `tetraleaf-plan` that Laplace does
not take, and make Helmholtz's default 1 GiB of buffers per node, the boxes above the cap reaching their readers through
the multipole exchange, with every output bit for bit.

## Acceptance (roadmap *Done when*, as split)
"`TopExchange` capped in bytes as well as boxes (an option of `tetraleaf-plan`; Laplace's evaluator keeps 4,096 boxes and
no byte cap, its outputs bit for bit), the Helmholtz build passing CH8.1a's signed-off cap (the all-gather buffers at most
1 GiB per node, each rank's 1 GiB over the ranks per node, the most-read boxes first; the rest to their readers through
the multipole exchange), counted per node with the tables; the evaluation and the multipole exchange's traffic under the
cap against the uncapped top (W1 at kD = 500, 1000, W3; 2 × 40 and 4 × 40); every Helmholtz output the one-rank FMM's
bits at 1–4 ranks (CI) and 2 × 40 on Kathleen; memory per rank and per node measured against CH8.1a's on the same runs."
Also (the plan to H9.G, 2026-12-12, decision 11): the evaluation's times under the cap go to CH8.2's campaign; this task
keeps the bits, the traffic and the memory.

## Read first
`tetraleaf-plan/src/exchange.rs` (`TopExchange::new`, the threshold ladder, `agree`, `level_sizes`;
`MultipoleExchange::new`, which leaves out what R delivers); `tetraleaf-plan/src/evaluator.rs` (`new`, `with_routing`);
`tetraleaf-plan/tests/mpi_regressions.rs` (`check_top`, `check_against_one_rank`, the multipole exchange's "received
exactly once over the three"); `tetraleaf-exec/src/helmholtz/fmm.rs` (the evaluator's build, `multipole_routing`,
`level_memory`, `exchange_traffic`, `ranks_per_node`) and `helmholtz/fmm/build.rs` (`Agreed::ranks_per_node`, the
budgets divided by it); `tetraleaf-exec/tests/helmholtz_fmm.rs` (`check_routing`, `check_level_memory`);
`tetraleaf-validate/examples/helmholtz_accuracy.rs` (`--top`, `--routing`); CH8.1a's report §2–§4 and
`tools/helmholtz/tasks/ch8-1a-runs.sh`.

## Changes

### `tetraleaf-plan` (constraint 1: an option Laplace does not take; the interface, for sign-off)
1. **`TopCap`** (public, `exchange.rs`): `boxes: usize` (R_max) and `bytes: Option<usize>` (the gathered buffer's bytes
   per rank, the same on every rank). `TopCap::default()` is `{ boxes: TOP_MAX_BOXES, bytes: None }`, today's cap.
2. **`TopExchange::with_cap(plan, comm, sizes, reduction, cap)`**; `new` is `with_cap` with the default.
   - Without a byte cap the threshold is chosen as today: max(2, ⌈P/16⌉), raised to the next power of two while more than
     `boxes` boxes reach it. The same keys, threshold, slots and gather, bit for bit (Laplace).
   - With a byte cap the candidates are every integer from max(2, ⌈P/16⌉) to P (question 2), and the threshold is the
     first at which R holds at most `boxes` boxes and its gathered buffer (Σ over R of the level's size ×
     `size_of::<T>()`) at most `bytes`. One all-reduce carries the error, the boxes and the values per candidate, as
     today's carries the boxes. A box enters R only with all the boxes read by more ranks, so the most-read boxes come
     first; boxes with as many readers as the threshold less one are all left out together, so R does not depend on
     tie-breaking. At P, which no box reaches, R is empty, so a cap of 0 bytes is valid.
   - The cap enters the existing `agree` with the sizes: ranks that pass different caps get `SizesDisagree` (or a new
     `ExchangeError::CapDisagrees`, whichever reads better in the code) on every rank.
   - `TopExchange::cap()` returns the cap as built. The buffer's values are `gathered().len()` already.
   - What the cap counts: the gathered buffer only (CH8.1a's question 1: "The cap counts the buffers only"). The send
     buffer holds this rank's own boxes of R; over all ranks the send buffers sum to one gathered buffer, so a node's
     send buffers add at most one gathered buffer. The slots the gather writes are store slots the rank holds anyway.
3. **`Evaluator::with_options(plan, comm, operator, source_counts, target_counts, options: ExchangeOptions)`**, with
   `ExchangeOptions { routing: MultipoleRouting, node: usize, top_cap: TopCap }` (public, `evaluator.rs`; a struct rather
   than an eighth argument, which Clippy's `too_many_arguments` refuses). `with_routing` calls it with
   `TopCap::default()`; `new` is unchanged. Laplace's `Fmm` keeps calling `with_routing`: no Laplace file outside
   `tetraleaf-plan` changes.
4. The `exchange` and `evaluator` module docs and the crate `CLAUDE.md`'s code map: the byte cap in one sentence each.

The multipole exchange needs no change: it already leaves out exactly what R and the reduction deliver, so a box the
cap moves out of R is sent to its readers by the exchange (the forwarding tree by default). The host-data events keep
their kinds and order; their lists follow R (`SendMultipoles` names the top's sent keys, `ReceivedTop` its written
slots), as they did for every R.

### `tetraleaf-exec` (Helmholtz paths only)
5. **`TopBytes`** (public, `helmholtz/fmm.rs`): `PerNode(usize)` or `Unbounded`; default `PerNode(TOP_NODE_BYTES)` with
   `TOP_NODE_BYTES` = 1 GiB. **`HelmholtzFmmBuilder::top_bytes(TopBytes)`**: under `PerNode(b)` the evaluator is built
   with `TopCap { boxes: TOP_MAX_BOXES, bytes: Some(b / ranks_per_node) }`, `ranks_per_node` the largest number of ranks
   on one node (`Agreed::ranks_per_node`, the divisor of the tables' budgets: "counted per node with the tables");
   `Unbounded` is today's top (CH8.1a's), the comparison. One rank holds no R whatever the cap.
6. **`HelmholtzFmm::top_cap()`** (the `TopCap` as built) and **`top_threshold()`** (the readers' threshold chosen), for
   the reports. `level_memory`'s `top_boxes`, `top_sent` and `top_written` already count R as built.
7. Module docs of `helmholtz/fmm.rs` ("The replicated top", a short paragraph); `tetraleaf-exec/CLAUDE.md` one line.

### `tetraleaf-validate`
8. `helmholtz_accuracy`: `Case::top_bytes` and the example's `--top-bytes node:<MiB>|off` (default the library's,
   `node:1024`); the row records the cap per rank and the threshold; the `--top` table prints both. Columns after the
   existing ones.

### Tools and the report
9. `tools/helmholtz/tasks/ch8-1b-runs.sh` (on CH8.1a's script), `tools/helmholtz/tasks/ch8-1b-tables.py` (on
   `tools/helmholtz/common.py`), the report `tetraleaf-validate/results/helmholtz-ch8-1b.md`.

No convention, dependency or pin. Nothing of `tetraleaf-octree`, `tetraleaf-simd`, `tetraleaf-kernels` or Laplace's
operators, tables and drivers.

## Tests that prove it
- **`tetraleaf-plan`, `mpi_regressions`' `check_top`** (every scenario, the cube and the sphere; CI at 2 and 4 ranks, by
  hand at 1–8): with the default cap, R exactly as before (the existing brute force over every rank's needs with the
  power-of-two ladder). New, with byte caps of 0, half the uncapped buffer's bytes and the uncapped buffer's bytes: R
  exactly the top-tree keys with at least t readers, t the smallest integer ≥ max(2, ⌈P/16⌉) at which the brute-force
  count is ≤ 4,096 and the brute-force bytes ≤ the cap; the buffer's bytes ≤ the cap on every rank; a cap of 0 gives
  an empty R; a cap at the uncapped buffer's bytes gives an R that holds the uncapped one (the finer ladder may hold more
  only if the ladder had skipped thresholds; it is asserted equal where the ladder's threshold is the minimum). With each
  capped top: the multipole exchange built on it, every multipole a list reads received exactly once over the reduction,
  R and the exchange (the existing check); `check_against_one_rank` on an evaluator built with `with_options` and the
  half cap, bit for bit; the recorder's events and lists (`check_batches`) under the half cap. Ranks passing different
  caps fail on every rank. Over the scenarios on 4 ranks the half cap leaves out some box (asserted over the scenarios,
  printed).
- **`tetraleaf-exec`, `check_top_cap` in `tests/helmholtz_fmm.rs`** (next to `check_routing`; the sphere and one cube
  of `scenarios()`, defaults under `default_builder`, 1–6 ranks): the output under `TopBytes::Unbounded`, the default
  and a cap per node of half the unbounded buffer times the ranks per node, and `PerNode(0)` (R empty), each the same
  bits as the one-rank FMM's (`check_one_rank`) and as each other; on every rank the gathered buffer's bytes ≤ the cap
  per rank (`level_memory`'s `top_boxes × multipole_size × size_of::<T>()`, summed over the levels); `PerNode(0)` holds
  no R and its multipole exchange receives at least the unbounded's received multipoles plus its written slots
  (`exchange_traffic`); `top_cap()` the cap passed divided by `ranks_per_node()`. Every verdict agreed over the ranks.
  CI's MPI jobs run it at 2 and 4 ranks; the default cap does not bind on CI's tiny trees (1 GiB over at most 4 ranks), so
  the half cap and the zero cap are the ones that move boxes.
- **`tetraleaf-validate`, `check_top`** (`tests/helmholtz_accuracy.rs`): the row's cap per rank and threshold; the
  buffer per rank ≤ the cap; `--top-bytes off` gives CH8.1a's top on the same case.
- **Laplace's outputs bit for bit**: `tetraleaf-exec`'s `mpi_exec`, `invariance` and `mpi_threading` at 2 and 4 ranks
  (CI) and in `mpi.sbatch` on Kathleen (1, 2, 4, 8); the Laplace evaluator builds the default `TopCap`, whose R is
  checked unchanged by `check_top`.

## Checks
`/verify`, under "Lanes" on Kathleen for the workspace: `check.sbatch` (root, strict, simd, kernels) and
`mpi.sbatch 1 2 4 8`; on the Mac `cargo fmt --all`, Clippy and the tests of the three crates touched
(`tetraleaf-plan`'s `mpi_regressions` at 1, 2, 4, 6 ranks; `helmholtz_fmm` at 1–4; `tetraleaf-validate`'s
`helmholtz_accuracy` at one rank), `cargo doc` with `-D warnings`, `cargo deny --locked check licenses` (no manifest
change expected). The report says where each ran.

## Machine runs
Kathleen only (AVX-512), memory, traffic and bits; no time decides anything here (decision 11: the times go to CH8.2).
Every run W at ε = 10⁻⁶ under the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
--diagonal-build interpolated --pruning default --node-tables auto`), `--levels --top --evaluations 1 --node-memory 20`,
one thread per rank, CH8.1a's cases: W1 at kD = 500 and 1000, W3 (10⁶ points) at kD = 500; at 2 × 40 (`test`) and
4 × 40 (`small`); `--top-bytes node:1024` (the new default) and `--top-bytes off` (CH8.1a's top), cut off. Twelve runs,
two jobs; the slow nodes (c11b-004, c11b-013) excluded. Before the jobs: `sync.sh`, a dry run of the script.

The reading, stated before the runs:
1. **Bits.** Every checksum of a case equal under the cap and without it, at 80 and 160 ranks, and equal to CH8.1a's
   (`43c84381e23db8ea`, `674f1ef4da0032c2`, `90a8b29d243bb93b`) and so to the one-rank FMM's bits through CH8.1a's
   chain. Any difference fails the task.
2. **The cap holds.** On every rank the gathered buffer ≤ 1 GiB / 40 = 26,843,545 bytes (exact, from the exchange), so
   per node ≤ 1 GiB. Any excess is a defect.
3. **Memory against CH8.1a.** Reported per rank and per node (the stores, the top's buffers, `node_memory`'s peak Pss)
   under the cap and uncapped, on the same launches. Expected: the node's peak Pss falls by about the buffers removed
   (1.3–2.3 GiB per node at kD = 500, 7 GiB at kD = 1000, from CH8.1a §2) less the multipole exchange's buffers for the
   moved boxes. If on some run the node's peak Pss under the cap is not below the uncapped one by at least half the
   buffer bytes removed, the report says so and a question asks whether the exchange's buffers need their own count.
4. **Traffic.** The multipole exchange's messages and values per level under the cap against uncapped, and R's boxes
   and threshold: reported for CH8.2, no line drawn.

The evaluation's seconds are printed by the harness and copied into the report's raw tables, without a conclusion.

## Constraints and risks
- **Constraint 1.** `tetraleaf-plan` changes (the top's build and one constructor), but Laplace takes the default
  `TopCap`, whose threshold ladder, keys, slots and gather are today's; the one difference on Laplace's path is the cap's
  two values in `agree`'s all-reduce at build (question 4). No level call, store, exchange order or accumulation
  changes. Laplace's outputs: the MPI tests at 1–8 ranks. D9: not run (question 4).
- **Constraint 2** (rank invariance): R and the exchange only move copies of the same multipoles; every Helmholtz output
  is the one-rank FMM's bits under every cap, checked at 1–6 ranks and at 80, 160 on Kathleen.
- **Constraint 9:** the cap is set by the caller and the threshold by counts at build, agreed on every rank; nothing
  depends on timings.
- **Defaults re-opened.** The default top changes for Helmholtz on more than one rank. No numerical calibration was
  measured under it (the degree rules, the near rules' constants, Batched's crossover and the waves' cost model see no
  exchange); the cost model of CHA.7d models compute only, and the work-weighted cut's weights (CH8.1c's *Done when*,
  now CH8.2's) are CH8.2's to rerun with the cap. The cases the H5 gate and CH8.1a ran on several ranks are CH8.2's to
  rerun under the new default (decision 11).
- **Risk:** under the cap a box with many readers goes through the forwarding tree; on W3 at 160 ranks CH8.1a's R was
  1.5× the node's stores, so the exchange's messages grow most there. Measured, for CH8.2.
- **Risk:** the finer ladder (question 2) changes nothing for Laplace (it applies only with a byte cap), but makes R
  under a byte cap differ from the ladder's at the same counts; both are copies of the same values.

## Pending runs
None. Kathleen 690848 (the build), 690851 (2 nodes, `test`, node-c11a-[105,110]), 690850 (4 nodes, `small`,
node-c11a-[036,057,116,120]); `/verify`'s Kathleen part (report §6): 690855 (`check.sbatch root strict`), 690856 (the MPI
list at 1, 2, 4, 8 ranks), 690857 (2 × 40), each passing all it reached before its time limit; the rest of the list at 8
and 80 ranks 690875 (opt-level 0: three executables over RUN_TIMEOUT) and 690902 (opt-level 1: all passed but
`helmholtz_m2l`'s `check_table_store`, which fails the same on `main`, job 690908: CHA.18). The first check and MPI jobs
(690849, 690852) ran the tree before the review's fixes and were cancelled; 690871 and 690874 raced on the MPI list's file.

## Results
Report `tetraleaf-validate/results/helmholtz-ch8-1b.md`; raw outputs `~/projects/fmm-archive/kathleen/ch8-1b/`.
- Bits: every case one checksum under the cap and without, at 80 and 160 ranks, equal to CH8.1a's (W1 kD = 500, 1000;
  W3). `check_top_cap`: the one-rank FMM's bits under `Unbounded`, the default, half the buffer and 0 bytes at 1–6 ranks.
- The cap: the buffer per rank 24.09–25.44 MiB against 25.600 (exact in bytes) on every capped launch.
- Memory: the node's peak Pss falls on every run, 0.97–1.14 GB (W1 kD = 500), 1.84–2.17 GB (kD = 1000), 2.20–2.82 GB
  (W3): 0.59–0.68 of the buffers removed at kD = 500 and on W3, 0.27–0.29 at kD = 1000, below the plan's half; there the
  exchange receives 5.4× the values. Question 1.
- Traffic: R 1,185–3,595 boxes → 28–190; the exchange's values ×2.35–15.06, messages ×1.55–7.00. The evaluation's seconds
  (one launch, the sampler on) within 4 % of uncapped, for CH8.2.

Deviations from the plan:
- The example's `--top-bytes` keeps the example's own default `off` (the crate's rule: examples keep their defaults), not
  `node:1024`; the runs pass `default` or `off` explicitly.
- `tetraleaf-plan`'s evaluator checks run a cap of half R's boxes (with the largest byte cap, the integer ladder) for the
  one-rank bits and the batches, and, after the self-review, also half the evaluator's own buffer in bytes for the
  one-rank bits; the plan named half the bytes for both.
- `tetraleaf-validate`'s `check_top` runs at one rank (CI's), where R is empty: it checks the cap per rank, the threshold,
  the buffer within the cap and the checksums; the cap's effect on R is `check_top_cap`'s (exec, 1–6 ranks).
- The Kathleen runs used the harness before its exact-bytes columns (added at the self-review): the tables take the
  buffer from the per-level table (R's boxes × values × 8, exact) and the cap as the default's.
- `check_top_cap`'s upper bound on the zero cap's exchange holds where nothing is forwarded (≤ 8 ranks here).

Self-review by a subagent: no blocking finding; two to fix, taken: caps that `agree` read alike could act differently
(`None` against `Some(b ≥ 2⁶³)`: the cap is now agreed as a flag, boxes and bytes, each taken at most `i64::MAX`, with a
`None` against `Some` case in `check_top_caps`), and `tetraleaf-validate`'s `check_top` asserted no threshold or buffer;
nits taken: exact bytes in the harness and tables, a binding byte cap in the evaluator check, `saturating_sub` and the
forwarded case in `check_top_cap`.

## Test times
At opt-level 1 on the M6 (shared with the other lanes): `helmholtz_fmm` at one rank 25.9 s against CH8.1a's 15.4 s
(`check_top_cap`'s eight builds; the load unrecorded), at 2 ranks 21.1 and 24.9 s, at 4 ranks 32.2 and 22.7 s (before and after the review's fixes); `tetraleaf-validate`'s
`helmholtz_accuracy` at one rank 57.5 and 80.6 s against CH8.1a's 36.5 s (two more runs in `check_top`), at 2 ranks 173.5 s;
`tetraleaf-plan`'s `mpi_regressions` (debug) 4.4, 7.1, 11.3 s at 1, 2, 4 ranks before the review's checks.

## Open questions
Question 1 of the PR (from the reading's item 3), signed off 2026-12-12: "Keep, measure in CH8.2 (Recommended)": the
default stays 1 GiB per node counting the gathered buffer; CH8.2 measures the multipole exchange's buffers per node under
the cap and unbounded and keeps or raises the default on the times and memory together (CH8.2's line, Also).

The plan's questions, signed off 2026-12-12 (in this session): "Options struct (Recommended)", "Every integer
(Recommended)", "Gathered buffer only (Recommended)", "No D9 (Recommended)", questions 1–4 below as recommended.

For the plan's sign-off (the roadmap's *Sign-off*: the plan, constraint 1 and `tetraleaf-plan`'s interface):
1. **The interface.** Recommended: `TopCap { boxes, bytes: Option<usize> }`, `TopExchange::with_cap`, and
   `Evaluator::with_options` with `ExchangeOptions { routing, node, top_cap }`; `new` and `with_routing` unchanged, so
   Laplace's call sites stay as they are. Alternative: an eighth argument on `with_routing` (Laplace's `Fmm` and the tests
   change their calls; Clippy needs an `allow`).
2. **The threshold under a byte cap.** Recommended: every integer from max(2, ⌈P/16⌉) to P, the first that fits, so that
   R comes as close to the cap as whole reader counts allow. Alternative: today's power-of-two ladder (at 80 ranks 5, 8,
   16, 32, 64, 80: one step can halve R or empty it, leaving much of the 1 GiB unused).
3. **The Helmholtz default.** Recommended: `TopBytes::PerNode(1 GiB)` divided by the largest number of ranks on a node
   (the tables' divisor), the box cap 4,096 kept, counting the gathered buffer only (the send buffers add at most one
   buffer per node); `TopBytes::Unbounded` for comparisons; the harness's `--top-bytes`. Alternative: also count the
   send buffer (the cap then depends on each rank's share of R, and each rank's buffer on the others').
4. **Laplace's evidence.** Recommended: no D9 runs, since Laplace's evaluation code does not change (the build's
   `agree` carries two more values in its one all-reduce; the threshold rule, R and the gather are today's); its outputs
   checked bit for bit by the MPI tests at 1–8 ranks on the Mac, CI and Kathleen. Alternative: D9 on Kathleen and locust.
