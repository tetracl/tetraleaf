# CH8.1a The replicated top and the held stores measured

Started 2026-12-12 on `tbetcke/h-ch8-1a`. Roadmap: "CH8.1a The replicated top and the held stores measured" (split from
CH8.1 on 2026-12-12, the user: "a measure, b cap, c weights (Recommended)"; *Needs* CH4.4, CHA.7b–CHA.7e2, all ticked).
Proposal: §10 CH8.1 ("bit for bit the one-rank output on P ranks; memory per rank and per node bounded"), of which this
part measures; §6.6 (the distributed path: "The replicated top needs a byte cap, not a box cap", and the open question
of the high-frequency levels' exchange); §2 constraints 1, 2, 9. Design: `docs/design/scale-out.md` §4.3 (the
replicated top R by readers, K = 16, R_max = 4,096 boxes); `docs/design/node-tables.md` (the node budget).

## Goal
Report, per level and per rank and node, the bytes of the replicated top and of the stores a Helmholtz rank holds, and
the exchanges' values, on Kathleen and locust at kD of a few hundred to 1000, so that CH8.1b's byte cap and the
high-frequency levels' exchange are decided on measured numbers, not on §6.6's estimate.

## Acceptance (roadmap *Done when*, as split)
"the replicated top's boxes and bytes and the multipole and local stores' bytes per level reported per rank and per node
(`HelmholtzFmm::level_memory`, the harness's `--top`), bit for bit no output changed; Kathleen W1 at kD = 500 and 1000
and W3 at kD = 500, ε = 10⁻⁶, under the defaults at 40 × 1, 2 × 40 and 4 × 40, with the work-weighted cut off and on;
locust 72 × 1; the multipoles' and signatures' values per high-frequency level; questions for sign-off: the byte cap's
value and what it counts, and the exchange of the high-frequency levels."

## Why a measurement first
`TopExchange` (`tetraleaf-plan/src/exchange.rs`) caps R at `TOP_MAX_BOXES` = 4,096 boxes, sized for Laplace at p = 8
(2.65 MB in f64). A Helmholtz box on level 2 at kD = 1000, 10⁻⁶ holds (p + 1)² complex values with p ≈ 240, about
0.9 MB, so 4,096 such boxes would be 3.7 GB per rank; §6.6 estimates 93 MiB (W1, kD = 500) to 662 MiB (cube, kD = 1000)
for levels 2–4 replicated whole. No report has measured R for Helmholtz: the harness prints no top column
(`ExchangeTraffic::top_sent`/`top_received` exist; only Laplace's `scaling` reads them). R also costs twice on a rank
that holds a box of it: the gathered buffer (every rank's R, `TopExchange::gathered`) and the slot in the multipole
store. And the stores of the held boxes (H, the locally essential set, multipoles and locals per held box at the level's
size) may bind before R does. CH8.1b's cap needs these numbers; the split puts them first.

## Read first
`tetraleaf-plan/src/exchange.rs` (`TopExchange::new`, `keys`, `rank_keys`, `received_keys`, `slot`, `gathered`;
read only); `tetraleaf-plan/src/evaluator.rs` (`top_exchange`, `multipoles`, `locals`); `tetraleaf-plan/src/store.rs`
(`LevelBuffers::len`, `size`); `tetraleaf-exec/src/fmm.rs` (`exchange_traffic`, `ExchangeTraffic`; read only);
`tetraleaf-exec/src/helmholtz/fmm.rs` (`exchange_traffic`, `level_counts`, `HelmholtzFmm`'s fields);
`tetraleaf-exec/src/helmholtz/operator.rs` and `operator_diagonal.rs` (the diagonal levels, their samples per box);
`tetraleaf-validate/src/helmholtz_accuracy.rs` (`Row::rank_work`, `node_memory`), the example's `--work` tables;
`tools/helmholtz/tasks/ch8-0d-runs.sh`, `cha-7e2-runs.sh`, `ch8-0d-tables.py`.

## Changes
Helmholtz's paths only: `tetraleaf-exec/src/helmholtz/fmm.rs`, `helmholtz/operator.rs` (an accessor), the tests;
`tetraleaf-validate`'s `helmholtz_accuracy` (module and example); `tools/helmholtz/tasks/ch8-1a-runs.sh`, `ch8-1a-tables.py`
(on `tools/helmholtz/common.py`). No file of Laplace's paths (`fmm.rs`, `pipeline.rs`, `driver.rs`, `cost.rs`), no
`tetraleaf-plan` change (every number comes from its public accessors), no convention, dependency or pin.

1. **`HelmholtzFmm::level_memory() -> Vec<LevelMemory>`** (public, local, no collective), one per level, in values of
   `T` (bytes are values × `size_of::<T>()`):
   - `held`, `computed`: the boxes the rank holds on the level (`BoxIndex::len`) and those it computes
     (`Plan::computes`);
   - `multipole_size`, `local_size`: values per box; `multipoles`, `locals`: the stores' values on the level
     (`LevelBuffers::len × size`);
   - `top_boxes`: R's boxes on the level (the same on every rank); `top_sent`: the values of this rank's boxes of R on
     the level; `top_written`: the values the all-gather writes into this rank's slots on the level
     (`received_keys` by level). The gathered buffer is Σ_l `top_boxes` × `multipole_size` on every rank;
   - `signature_values`: a source signature's values per box on a level whose M2L calls reach the diagonal form,
     `None` elsewhere (`HelmholtzOperator::diagonal_signature_values(level)`);
   - `ghosts` (added after the first pass): the held ghost boxes, whose locals no level call writes.
   The multipole exchange's and the reduction's values per level are `exchange_traffic()`'s.
2. **The harness.** `Row::rank_memory` (`RankMemory` per rank: its node, `LevelMemory` per level and the multipole
   exchange's and the reduction's values received per level, all-gathered in rank order on every run, as `rank_work`;
   no `Case` field, nothing in the run changes) and `--top`, the tables: the table "Top and stores per level" per run and level: R's boxes and
   MiB (the gathered buffer, the same on every rank), the slots written, the stores' MiB (multipoles, locals; the largest
   rank's and the largest node's sum), the multipoles received per level (exchange + top written + reduction), and on a
   diagonal level the values the same boxes would take as signatures and their ratio to the multipoles'; and per run
   the totals per rank and node beside `Row::memory` and `Row::node_memory` where sampled. Columns after the existing
   ones (the crate's rule).
3. **The runs' script and tables** (`tools/helmholtz/tasks/ch8-1a-runs.sh`, `ch8-1a-tables.py`), and the report
   `tetraleaf-validate/results/helmholtz-ch8-1a.md`.

## Tests that prove it
- `check_level_memory` in `tests/helmholtz_fmm.rs` (the core; small: the cube and blob of `check_work_cut`, defaults
  under `default_builder` plus the diagonal form on one level, 1–6 ranks): on every rank, per level, `multipoles` =
  `held × multipole_size` and `locals` = `held × local_size` (against the evaluator's stores' total length summed over
  the levels); `top_boxes` the same on every rank (all-reduce min = max); Σ over the ranks of `top_sent` =
  `top_boxes × multipole_size`, and Σ_l of that = `exchange_traffic().top_sent` summed; Σ_l `top_written` ≤
  `top_received`; on one rank `top_boxes` = 0 and `computed` = `held` but the ghosts; `signature_samples` `Some` exactly
  on the levels with the form; the output the same bits with and without the accessor called (it only reads). Every
  verdict agreed over the ranks.
- `check_top` in `tetraleaf-validate/tests/helmholtz_accuracy.rs` (W1 at 3,000 points, kD = 30, the form by its
  rule): a `RankMemory` per rank with the row's levels; the stores `held` times the sizes; the top's boxes the same on
  every rank and the sent values summed over the ranks its buffer, none on one rank; the largest rank at most the
  largest node at most the sum; the received multipoles at least the written slots; the signatures exactly on the
  form's levels.
- No output changes: the CHA.7a2 probe's Helmholtz checksums (`cha-7a2-runs.sh` at 1 and 2 ranks) against `main`.

## Checks
`/verify` (fmt; Clippy default, `--workspace --all-targets`, `rustfft` of exec and validate; docs `-D warnings`; the
`cpu` check of validate and bench; `cargo test` and `--workspace` at opt-level 1; the MPI list at 2 and 4); the
Helmholtz executables at 1–6 ranks on the M6; `cargo test -p tetraleaf-validate --test helmholtz_accuracy`.

## Machine runs
Memory and counts, no time decides anything here: the runs may share launches, and `--node-memory 20` runs beside them
(its sampler slows the ranks, which matters to no number read). Every run W at ε = 10⁻⁶ under the library's defaults
(`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost --diagonal-build interpolated --pruning default
--node-tables auto`), `--levels --top --evaluations 1 --node-memory 20`, one thread per rank:
- **Kathleen** (AVX-512): W1 at kD = 500 and 1000, W3 (10⁶ points) at kD = 500; at 40 × 1 (one node, `singlenode`),
  2 × 40 (`test`), 4 × 40 (`small`); `--work-cut off` and `on` (CHA.7e2's Also: memory with the cut on). Six launches
  per node count.
- **locust** (NEON, 72 × 1): W1 at kD = 500 and 1000, W3 at kD = 500, cut off.
- **The M6** (6 ranks, a smoke run of the script and tables): W1 at kD = 100. Not timed (a test-sized run): no quiet
  gate.
They decide (the reading, stated before the runs):
1. **Whether R binds memory.** R binds where, at some measured configuration, its bytes on a node (the gathered buffer
   on each of its ranks plus the slots written) exceed 10 % of the node's measured resident memory (`node_memory`'s
   peak), or exceed the node's stores (the multipoles and locals of its ranks' held boxes). Where it binds, CH8.1b's cap is proposed as the bytes per rank
   of the gathered buffer at the largest configuration where it does not bind, rounded down to a power of two MiB;
   where it never binds, the cap is proposed as the smallest power of two MiB above the largest R measured, so that the
   cap changes nothing measured, and the report says so.
2. **Whether the held stores bind before R.** Reported per level against R's bytes: if the stores of the held boxes on
   the high-frequency levels exceed R's bytes on every configuration, the question names it, and CH8.1b counts them too
   (or a task is proposed for them).
3. **The high-frequency levels' exchange** (§6.6's open question). Multipoles stay the exchanged quantity unless, on
   some diagonal level, the signatures' values per box are below the multipoles' (then the question proposes
   signatures for that level). §6.6 expects signatures about 8× more per box. With the product φ step the conversion is
   bit for bit on every rank (CH4.6a2, CH8.0c2a), so either keeps rank invariance; the per-node signatures of CH8.0c2a
   already form a node's union once.

## Constraints and risks
- Constraint 1: no Laplace path touched; `fmm.rs`'s `exchange_traffic` read, not changed. No D9 runs.
- Constraint 2: the accessor reads; no value, exchange or order changes. Checked by the checksums and `check_level_memory`.
- Constraint 9: nothing decided from the data at run time.
- Risk: W1 at kD = 1000 on one node (8 × 10⁶ points at 40 × 1) ran in CH8.0d (job 690229 and others); 4 × 40 needs
  the `small` QoS's queue. W3 at 4 × 40 holds few points per rank (6,250); fine for memory.
- Risk: `Row::memory` sums `VmHWM` over the ranks and counts the node windows once per rank; the node figure is
  `node_memory`'s Pss.

## Pending runs
None. Kathleen 690822 (the build), 690823 (1 node, node-c11b-032), 690825 (2 nodes, `test`, node-c11a-[097,105]), 690824
(4 nodes, `small`, node-c11a-[025-026,031,037]); locust 72 × 1 (load 0.01 before). The first passes (Kathleen 690817,
690818; locust), before `LevelMemory::ghosts`, agree with these in every column they share; the 2- and 4-node jobs of that
pass (690819, 690820) were cancelled while still queued, to run with the ghosts' column.

## Results
Report `tetraleaf-validate/results/helmholtz-ch8-1a.md`; raw outputs `~/projects/fmm-archive/{kathleen,locust}/ch8-1a/`.
- R binds on all 21 launches: its bytes per node 20–25 % of the node's peak Pss on W1, 22–43 % on W3 (the plan's line
  10 %). The buffer per rank does not shrink with the ranks (58–65 MiB at kD = 500, 187–208 MiB at 1000, 1–4 nodes).
- The plan's rule for the cap's value takes the largest buffer where R does not bind; there is none. A deviation from
  the reading as stated, named in the report (§4) and replaced by question 1's proposal.
- The stores: 1.04–1.75× the top per node on W1; the ghosts' locals (held, no level call writes them) about 40–50 % of
  them. Reading 2 applied to the totals over the levels rather than per level (named in the report, §4).
- Signatures 7.75–7.98× multipoles on every level with the form: multipoles stay.
- The work-weighted cut on: the top −1 to +5 % in bytes, the stores −3 to +2 %; checksums equal at 40, 80 and 160
  ranks, cut on and off, and equal to CH8.0b's and CH8.0c2b's on `main` (kD = 500, 1000).

Deviations from the plan: no `Case::top` (the rows always gather `rank_memory`; `--top` only prints); the CHA.7a2 probe
against `main` replaced by the Kathleen checksums equal to `main`'s reports for the same settings; `LevelMemory::ghosts`
and the column "ghost locals" added after the first pass, to answer the reading's item 2 with a number.

## CI
The first CI run of #333 failed `helmholtz_fmm` (run-tests, and run-tests-mpi at 2 ranks): on x86 no level of
`check_level_memory`'s settings ran the diagonal form, which the M6 (NEON) gave on levels 2–4. The form takes RCR's
levels only, and `default_builder`'s Auto M2L gives Batched and the waves by the machine class's crossover. The third
setting now names Rotation with the form by its rule (`HelmholtzDiagonal::Rule`, the tolerance alone; the leaf size is
named in `default_builder`): the form on levels 2–3 (sphere) and 2–6 (cube and blob) whatever the class.

## Test times
Debug (opt-level 0), one rank, on the M6 (load 4.0 at the start, 1.4 between, 8.6 at the end): `helmholtz_fmm` 336.0 s
against CHA.7e2's 309.3 s (+9 %, `check_level_memory`'s six builds); `tetraleaf-validate`'s `helmholtz_accuracy` 797 s
against CHA.7d1's 757 s (+5 %, `check_top`). At opt-level 1: 15.4 s and 36.5 s.

## Open questions
Signed off 2026-12-12 on #333, the user: "Q1-3 as recommended". Recorded in the roadmap (CH8.1a's line, CH8.1b's *Done
when*, the new CH8.1d before CH8.2) and the proposal (§6.6 and Appendix A, amended at CH8.1a). The questions (the PR's
1–3, the report's §6):
1. The byte cap: R's buffers at most 1 GiB per node (1 GiB over the ranks per node per rank), most-read first; Laplace
   unchanged.
2. The ghosts' locals: a task CH8.1d (the local store without ghosts, `tetraleaf-plan`), after CH8.1c, before CH8.2.
3. The exchange: multipoles; proposal §6.6's open question closed, amended in this PR.
