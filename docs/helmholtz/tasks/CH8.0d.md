# CH8.0d The window's measurements and default

Started 2026-12-10 on `tbetcke/h-ch8-0d`. Roadmap: "CH8.0d The window's measurements and default. *Done when:* the
resident memory per node at 40 × 1, 10 × 4 and 1 × 40 against private copies; the evaluation at 40 × 1 against 4 × 10
and 1 × 40 on W1 at kD = 100 and 500 at 10⁻⁶, on Kathleen and locust (72 × 1); a default proposed (the window on or off,
the budgets with it)", with its Alsos (CH8.0b's report §3: the matrix families' windows where they bind; CH8.0c1: the
leader's store beside the window; CH8.0c2b: the parallel fill's second copy; CH8.0c2a: the node's signature buffer, the
evaluation with and without it; CH8.0c3: the RCR tables per node, their transient second copy, the default
`block_budget`). *Needs:* CH8.0c1, CH8.0c2a, CH8.0c2b, CH8.0c3 (all ticked). *Machines:* Kathleen, locust. *Sign-off:*
the default. Proposal: none (CH8.0 has no §10 row; added at CH4.0, #211's question 1); §2 constraints 1, 2, 7 and 9.
Design: `docs/design/node-tables.md` §3, §7, §9.

## Goal
Measure what `NodeTables::PerNode` costs and saves (the resident memory per node, its peak, the evaluation's and
build's times) against private tables at several ranks × threads on Kathleen and locust, and propose the default.

## Acceptance (roadmap *Done when*, verbatim)
The resident memory per node at 40 × 1, 10 × 4 and 1 × 40 against private copies; the evaluation at 40 × 1 against
4 × 10 and 1 × 40 on W1 at kD = 100 and 500 at 10⁻⁶, on Kathleen and locust (72 × 1); a default proposed (the window on
or off, the budgets with it).

## Read first
- `docs/design/node-tables.md` (all; §7 the budgets, §9 placement and the backing store).
- The reports of CH8.0b, CH8.0c1, CH8.0c2a, CH8.0c2b, CH8.0c3 (`tetraleaf-validate/results/helmholtz-ch8-0*.md`).
- `tetraleaf-validate/src/helmholtz_accuracy.rs`: `run_output` (the peak reset before the build, `Memory::reduce`
  after the evaluations), `Memory`, `reset_peak_resident`, `peak_resident`.
- `tools/helmholtz/tasks/ch8-0c3-runs.sh` (the launches), `tools/kathleen/jobs/run.sbatch`, `tools/gh200/remote.sh`.

## Design: the resident memory per node
The harness's `Memory` sums `VmRSS`/`VmHWM` over the ranks. A shared window's pages count in the resident size of every
process that touched them, so that sum counts a window up to once per rank and cannot show what the window saves. The
measure here is the **proportional set size** (`Pss` of `/proc/self/smaps_rollup`, Linux): a page shared by n processes
counts 1/n in each, so the sum over a node's ranks counts every page once, the windows, MPI's own shared segments and
each rank's private memory alike. It is process-scoped, so other users of a shared machine (locust) do not enter it.

`Pss` has no peak counter, and the per-node peak is the point (the fill's transient second copies). So each rank runs a
sampler thread from right before the build's barrier to right after the last evaluation, reading its `Pss` every
`interval` (20 ms in the runs) with a wall-clock stamp (`SystemTime`, one clock for every process of a node); the node's
first rank also reads `/proc/meminfo` (MemTotal − MemAvailable, the node's used memory: a second, node-wide measure, exact
on Kathleen's exclusive nodes, noisy on locust). After the run the series are gathered to the node's first rank, which
merges them by time (each rank's latest sample holds until its next) and takes the sum's first value, its largest and its
last. The ranks' nodes are `split_shared`'s. Reported per run, for the node with the largest peak (on one node, the
node): Pss before, peak and end, the growths (peak − before, end − before), the samples, Σ `VmHWM` over the node's ranks
(what private accounting would read), meminfo's used growth (peak and end), and the leader's shared file mappings at the
end (from `/proc/self/maps`, entries with `s` in their permissions: the directory with the most bytes, its files and
bytes; the backing store of design §9). The sampler is off unless asked (`Case::node_memory`, example `--node-memory ms`):
its reads take the process's memory-map lock, so timed launches run without it, and the memory launches are not timed.

A sampling interval misses a peak shorter than it; the CH8.0c3 fill's second copy lasts about the RCR step (0.15–1.0 s)
and the diagonal fill's 0.5–1.9 s, both above 20 ms. The report states the samples per run.

## Changes
- `tetraleaf-validate/src/helmholtz_accuracy.rs`: `NodeMemory` (the reduction), the sampler (`NodeMemorySampler`:
  start, stop), the parsers (`smaps_rollup`'s `Pss`, `/proc/meminfo`, the shared mappings of `/proc/self/maps`), the
  merge of the series (a pure function, unit-tested); `Case::node_memory: Option<Duration>` (`None` in both
  constructors); `Row::node_memory: Option<NodeMemory>` (after the existing fields). Collective: the node split, the
  gather over the node and the reduction over the nodes run on every rank where the case asks for the sampler, which
  every rank's case does alike; a rank that cannot read `/proc` reports nothing and the row is `None` on every rank.
- `tetraleaf-validate/examples/helmholtz_accuracy.rs`: `--node-memory ms`; a table "Node memory" after "Build" when any
  run sampled.
- `tetraleaf-validate/tests/helmholtz_accuracy.rs`: `check_node_memory`.
- `tools/helmholtz/tasks/ch8-0d-runs.sh`, `tools/helmholtz/tasks/ch8-0d-tables.py` (on `tools/helmholtz/common.py`: `cells`,
  `number`, `tables`, `gmean`).
- The report `tetraleaf-validate/results/helmholtz-ch8-0d.md`; `docs/design/node-tables.md` (§9 the backing store as
  measured; §7 the memory as measured); tetraleaf-validate `CLAUDE.md` (a line under "The Helmholtz harness").
- If the default is signed off as on: `HelmholtzFmmBuilder`'s default `NodeTables::PerNode`, `Case::defaults` with it,
  `check_defaults`, the docs (the drop is collective), in this PR after the sign-off. No change before it.
- No convention; no dependency; no change to `tetraleaf-node`, `tetraleaf-plan` or Laplace's paths.

## Tests that prove it
- Unit tests (no MPI) in `helmholtz_accuracy.rs`: the merge of hand-made series (three ranks, interleaved stamps, a rank
  with one sample, the peak at an instant no single rank peaks; the result against a sum written by hand); the `Pss`,
  meminfo and maps parsers on hand-made text (a `rw-s` mapping counted, `rw-p` and anonymous ones not; the directory
  with the most bytes).
- `check_node_memory` (MPI, `tests/helmholtz_accuracy.rs`, the small W1 case): on Linux (CI) `Some` with samples ≥ 2,
  before ≤ peak, end ≤ peak, Σ `VmHWM` > 0; with `--node-memory` off `None`; on macOS `None`; the run's checksum the same
  with and without the sampler (the sampler reads, never changes the output). At 1 rank in CI; at 2 and 4 ranks by hand
  on the M6 (`None` there: macOS) and in the Kathleen correctness job below (Linux, several ranks per node: per node
  `Pss` before ≤ Σ `VmHWM`).
- The trusted path for the measure itself: on Kathleen, Pss growth per node against meminfo's used growth on the same
  launch (an exclusive node: they agree within the page cache's drift), and the per-rank runs' Pss growth against
  `growth_sum` of the existing `Memory` (no shared pages beyond MPI's: they agree within MPI's segments).

## Checks
`/verify` (fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; `cargo test` and `--workspace` at
opt-level 1; `run-mpi-tests.sh` at 2 and 4 ranks). `cargo clippy -p tetraleaf-validate --all-targets -- -D warnings`,
`cargo test -p tetraleaf-validate`. On Kathleen `cargo test -p tetraleaf-validate --test helmholtz_accuracy` inside a
job (Linux: the sampler's branch).

## Machine runs
All through `tools/helmholtz/tasks/ch8-0d-runs.sh <bin> <out> <ranks> <threads> <stage…>`, W1 (and W2, W3 where named) at
ε = 10⁻⁶, the library's defaults with the pruning (`--near-v cost --near-wx cost --m2l auto-pw --diagonal auto
--diagonal-build interpolated --pruning default`) unless a stage names otherwise, `--levels`, `--evaluations 3`, release,
BLAS threads 1, `--map-by slot:PE=<cores/ranks> --bind-to core`. Stages (`<setting>-<kd>`): `rank`, `node` (the
defaults, `--node-tables rank|node`); `sigrank` (`node` with `--signatures rank`); `batrank`, `batnode` (`--m2l
batched`); `w3rank`, `w3node` (W3 at kD = 500); `w2rank`, `w2node` (W2 at kD = 30, Auto takes Batched on AVX-512).
`MEMORY=1` adds `--node-memory 20` and writes `<stage>.r<ranks>t<threads>.mem.md`.

Kathleen, one node per job (`singlenode`; slow nodes c11b-004 and c11b-013 excluded), the job's node, binding and id named:
1. **Memory** (`MEMORY=1`, one launch each, not timed): at 40 × 1, 10 × 4 and 1 × 40, `rank` and `node` at kD = 100, 500
   and 1000; at 40 × 1 also `sigrank` at 500 and 1000, `batrank`/`batnode` at 100 and 500, `w3rank`/`w3node` at 500,
   `w2rank`/`w2node` at 30. The backing store: `df -h /dev/shm "$TMPDIR"` in the job beside the launches.
2. **Time** (no sampler, one setting per launch, two passes A B B A): at 40 × 1 `rank`, `node`; at 4 × 10 `rank`,
   `node`; at 1 × 40 `node`; kD = 100 and 500 (the acceptance) and 1000; at 40 × 1 also `sigrank` (500, 1000) and
   `batrank`/`batnode` (100, 500).
3. **Correctness** of the sampler on Linux: `cargo test -p tetraleaf-validate --test helmholtz_accuracy` in a job, and
   `helmholtz_accuracy` at 2 × 40 (2 nodes, `test`) with `--node-memory 20` (two nodes reported, the largest's chosen).

locust (shared: `uptime` and `nvidia-smi` checked before, the load named; 72 cores, NEON), the same script: memory
(`MEMORY=1`) at 72 × 1, 8 × 9 and 1 × 72, `rank` and `node` at kD = 100, 500, 1000; time at 72 × 1 `rank`, `node`, at
8 × 9 `rank`, `node`, at 1 × 72 `node`, kD = 100 and 500, two passes A B B A. The backing store with `df -h /dev/shm`.

No M6 timing (the user's rule: ask first; none needed, the M6 is one node of 6 cores and macOS has no `Pss`).

**How the runs are read (set before them).**
- Memory: the measure is the node's Pss growth over the run (peak − before, and end − before), GB, the node with the
  largest peak; per node against per rank at the same layout is the saving, reported per case, not gated. The levels and
  checksums of the two settings are named beside it (where per rank runs other levels, the row says so).
- Time: "evaluate s" (the slowest rank's, the last of the three evaluations) and the build's seconds, medians of the two
  launches, with the spread (max − min) of each setting.
- The default: propose `PerNode` on if, at 40 × 1 on Kathleen and 72 × 1 on locust, on every timed case at the same
  levels, per node's evaluation is not slower than per rank's by more than the larger of the two settings' spreads, and
  per node's peak Pss growth is not above per rank's on any memory case; and where per node changes the levels (kD = 1000,
  `--m2l batched`) its φ and ∇φ errors at the samples are within ε = 10⁻⁶. Otherwise propose it off, with the case that
  fails. 4 × 10 and 1 × 40 are reported against 40 × 1 (the acceptance's comparison), not part of the reading. The
  budgets: kept at their values unless a memory run shows a node budget binding where the node's copy would fit (then a
  value proposed, as a separate question).
- What else weighs (named in the question, not measured): under `PerNode` dropping a `HelmholtzFmm` is collective over
  the node and must happen before `MPI_Finalize` (design §3), and a drop on a thread that may not call MPI panics.

## Constraints and risks
- Constraint 1 (Laplace): no Laplace file touched (the harness's Helmholtz module, scripts, docs). If the default is
  signed off, only the Helmholtz builder's default changes.
- Constraint 2 (determinism): the sampler reads `/proc` and never touches the FMM's data; `check_node_memory` holds the
  checksum with and without it. `PerNode` is bit for bit per rank at the same levels (CH8.0b–c3).
- Constraints 7 and 9: the budgets' levels are agreed functions of the node's size; nothing here changes a rule.
- A default that changes re-opens the calibrations made under it: at one rank per node `PerNode` admits the same dense
  levels (`min(dense_budget, node budget)` against `node budget / 1`) and a looser signature check (design §7); every
  calibration of record (the degree rules, the near rules' constants, the time rule's costs, D8's crossovers) was fitted at
  one rank × threads, where the levels can differ only where the signature budget binds. The 1 × 40 and 1 × 72 runs of
  both settings name the levels and checksums, and the report says whether any calibration's case changes level.
- A rule that reads the machine class: `PerNode` reads no `Isa`; what it changes is which levels the budgets admit, which
  depends on the M2L the class's rules choose (Batched on AVX-512 only), so the runs cover AVX-512 (Kathleen) and NEON
  (locust). AVX2 is not run: no budget depends on it beyond Batched's crossover, which `--m2l batched` forces on both.
- The sampler perturbs timings: off in timed launches.
- Kathleen's second-run-in-a-launch slowdown: one setting per launch.

## As built (where the plan changed)
- The sampler is its own module, `tetraleaf_validate::node_memory` (`NodeMemorySampler`, `NodeMemory::reduce`, `merge`,
  the parsers), not inside `helmholtz_accuracy.rs`.
- `check_node_memory` does not assert Σ `VmHWM` ≥ the node's first `Pss`, as the plan had it: the kernel keeps `VmHWM`
  from per-thread counters that lag the pages, and Kathleen job 690389 (then 690393, with the values) read a one-rank
  `VmHWM` of 113.1 MB against a `Pss` of 115.4 MB. It asserts `VmHWM` read (> 0); rerun green on Kathleen (job 690396).
- W3 is run at 10⁶ points (`w3:1000000`, D12's case), not `--workload w3`, which resolves ten points per wavelength
  (about 5 × 10⁸ at kD = 500): the first W3 pair (job 690390) was OOM-killed on both settings and rerun (job 690395).
- The tables script takes the times from the table "Build" (three decimals; the run table prints two).
- Added after the self-review: `denrank`/`dennode` (`--m2l dense`, CH8.0b's Also named Dense), Kathleen job 690399, timed
  A B B A and memory at 40 × 1, kD = 100 and 500. Classes not run.
- Added on locust: the passes `shm-a`, `shm-b` and `shm-mem` at 72 × 1 with Open MPI's backing directories at `/dev/shm`
  (`tools/gh200/env.sh` points them at `TMPDIR` on XFS), after the first memory launch showed the windows backed there.
- Not done as planned: the per-rank runs' Pss growth against `Memory::growth_sum` (the example prints no `Row::memory`;
  the trusted path of the measure is Kathleen's meminfo, report §1); `check_node_memory` at 2 and 4 ranks on the M6 (its
  Linux branch is the one that asserts; the multi-rank Linux path ran in the example at 4, 40 and 80 ranks on Kathleen);
  no quiet gate in the runs script (Kathleen's nodes are exclusive; locust's load read by `uptime` in the drivers, 1.6
  before and between the passes).
- `check_node_memory` runs W1 at 4,000 points twice: `tests/helmholtz_accuracy.rs` at opt-level 1 on the M6 took 53.9 s
  with it (one test), on Kathleen 125.8 s (job 690396).
- The reading (below) fails as written on the one-rank-per-node memory cases by 1–2 %; question 1 recommends a default
  that keeps `PerRank` there, a change of the reading after the data, recorded in the report §4.

## Results
Report `tetraleaf-validate/results/helmholtz-ch8-0d.md`. Kathleen jobs 690389 (the sampler's check), 690390 and 690395
(memory), 690391 (time, both passes), 690392 (2 × 40), 690393 and 690396 (the test); locust, the drivers
`/data/ucahtbe/runs/ch8-0d/driver.sh` and `driver2.sh`.
- Memory per node (Pss growth, peak): at 40 × 1 per node 0.51–0.52× per rank's at the same levels (W1 kD = 100, 500; W3),
  0.35× at kD = 1000 (39.6 against 113.7 GB; per rank runs levels 2–3 on RCR); 10 × 4 0.64–0.69×; 1 × 40 1.01–1.02×.
  locust 72 × 1 0.33–0.58×, 8 × 9 0.76–0.81×, 1 × 72 1.00–1.01×.
- Evaluation per node at 40 × 1: 0.074 against 0.128 s (kD = 100), 2.52 against 3.60 s (kD = 500), 13.1 against 54.0 s
  (kD = 1000, other levels); against 4 × 10 and 1 × 40: 0.075 and 0.094 s, 2.24 and 2.66 s, 11.7 and 13.6 s. locust 72 × 1:
  0.048 against 0.068 s, 1.35 against 3.38 s (other levels).
- The reading: time passes on both machines; memory fails only at one rank per node (+4 to +131 MB).

## The sign-off and the default
Signed off by the user on 2026-12-10: "Q1-3 as recommended" (PR #326, questions 1–3 below). Done on the branch after it:
- **The default** (question 1): a new variant `NodeTables::Auto`, the builder's default, resolved in step 1 of the build
  (`agree_settings`): one all-reduce on every rank, whatever the setting, of the setting's three flags and the node's size,
  before the existing one; a setting that differs over the ranks fails every rank there (`HelmholtzFmmError::NodeTables`);
  `Auto` becomes `PerNode` where the largest number of ranks on one node is above 1, else `PerRank`, the same on every rank
  (on nodes of mixed sizes, `PerNode` everywhere). The resolved setting is carried in step 1's `Agreed` to the dense budget,
  the conversions' budget, the tables' build and `HelmholtzFmm::node_tables`, which never reports `Auto`. The rest of the
  build is unchanged, so under `Auto` the FMM is the resolved setting's bit for bit.
- **Tests.** `helmholtz_node`'s `check_default` (the library's builder, `node_tables` not named, under Dense on the kD = 1
  cube: the resolved setting by the ranks per node, and that setting's bits, levels and bytes on the rank) and
  `check_disagreement` with `Auto` against `PerRank` and against `PerNode`; `helmholtz_fmm`'s `check_defaults` asserts the
  resolved setting and names it in its builder of named settings; `default_builder` names `PerRank` (the old default), so
  the other checks keep their references; tetraleaf-validate's `Case::defaults` takes `Auto` (`Case::new` keeps `PerRank`),
  `check_node_tables` runs it, and `helmholtz_accuracy --node-tables` takes `auto` (its own default stays `rank`, as
  tetraleaf-validate's rule keeps the examples' defaults, so the earlier scripts' runs repeat; the self-review's finding).
  `check_default` also holds the agreed ranks per node against the test's own node split (at least its size).
- **The budgets** (question 2): unchanged.
- **locust** (question 3): `tools/gh200/env.sh` backs `osc_sm` and `osc_rdma` in `/dev/shm`, `btl_sm` and `shmem_mmap`
  stay in `TMPDIR` (`tools/gh200/README.md`).
- **The proposal**: §6.4 amended (the tables per node by default above one rank per node), Appendix A.
- **Found by the tests under the new default**: `helmholtz_m2l`'s `check_diagonal_store` (built with
  `HelmholtzFmmBuilder::new`, so per node at 2 and 4 ranks) failed: at k doubled rank 1 of 2 rebuilt level 4's 16 parts,
  since per node each rank's store holds its share and the shares fall to other ranks at another k. The check and
  `check_table_store`'s octave now name `PerRank` (the per-node store on one k is `helmholtz_node`'s `check_fill_store`);
  the sweep's reuse under per node is CH8.4 (off the list).

## Pending runs
None.

## Open questions
Answered 2026-12-10 ("Q1-3 as recommended"), above. As asked:
1. The default (the roadmap's sign-off): `NodeTables::PerNode` wherever a node holds more than one rank and `PerRank` at
   one rank per node (a resolved default, recommended); or `PerNode` everywhere; or `PerRank` (the reading as written).
   Under either `PerNode`, an explicit Dense or Batched M2L keeps levels the per-rank budget sent to Rotation, 1.14–3.4×
   slower at 40 × 1 (report §3; an Also on CHA.7d); the defaults ran no matrix level on the cases measured.
2. The budgets with it: kept (8 GiB dense and signature node budgets undivided under `PerNode`, `block_budget` 512 MiB per
   node), recommended.
3. locust's Open MPI backing directories for the one-sided windows (`osc_sm`, `osc_rdma`) at `/dev/shm` rather than
   `TMPDIR` on XFS (the per-node build 1.5–1.6× faster, the evaluation the same; measured with all four of `env.sh`'s
   directories at `/dev/shm`, the windows being the files that grow, 2.8 GB at kD = 500 for 72 × 1), `btl_sm` and
   `shmem_mmap` left in `TMPDIR` for the singleton tests' files (recommended); or as is.
