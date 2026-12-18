# Helmholtz CH8.0c3: the RCR tables per node

Task record `docs/helmholtz/tasks/CH8.0c3.md`; design `docs/design/node-tables.md` §1, §4, §5, §7. Runs by
`tools/helmholtz/tasks/ch8-0c3-runs.sh`, tables by `tools/helmholtz/tasks/ch8-0c3-tables.py` (on `tools/helmholtz/common.py`); raw
outputs in `~/projects/fmm-archive/kathleen/runs/ch8-0c3/` (passes `a` and `b`, and `c` for the per-rank run at the
per-node levels). Reproduce: `tools/helmholtz/tasks/ch8-0c3-runs.sh <helmholtz_accuracy> <out>/a 40 1 rank-500 node-500
rank-1000 node-1000 rotrank-100 rotnode-100`, `<out>/b 40 1 node-500 rank-500 node-1000 rank-1000`, `<out>/a 1 40 ref-500
ref-1000 rotref-100`, `<out>/c 40 1 rankmax-1000`; then `tools/helmholtz/tasks/ch8-0c3-tables.py <out>/a <out>/b <out>/c`.

## 1. What changed

Under `HelmholtzFmmBuilder::node_tables(NodeTables::PerNode)` the RCR tables (`tetraleaf_tables::helmholtz::
HelmholtzTables`: M2M, L2L, the octant y-blocks, the M2L coaxial tables and the stored M2L y-blocks) are one copy per
node. The unit of the fill is one part of their build: per level pair the M2M step, the L2L step and the two octant
block sets, per level its 15 M2L coaxial steps and its stored M2L block sets. `HelmholtzTables::part_lens` gives the
parts' lengths from the agreed inputs alone, `assign_units` (CH8.0c2b's LPT by values) gives each an owner, each rank
builds its share (`HelmholtzTables::build_share`, with its store), writes it into its segment of one `NodeBuffer`, the
leader copies every part into one window in the build's order, and every rank makes the tables from the window
(`HelmholtzTables::from_shared`). There is no leader's fill. The tables hold each part's values as `SharedValues`, and
the applications take a part's slice once per call. `block_budget` bounds the node's one copy of the stored M2L blocks
(it was never divided by the ranks per node, so the same levels store blocks); `rcr_budget` stays per rank.

## 2. The measurement first

The roadmap asked for the bytes per level at 40 × 1 first. CH8.0c2b's outputs (Kathleen job 690141, W1, ε = 10⁻⁶, the
defaults under `--node-tables node`, where the RCR tables were still every rank's) gave 57.4 MB per rank at kD = 500 and
363.5 MB at kD = 1000: 2.3 and 14.5 GB of private copies per node. Not small; the task went ahead (§4 measures them
again, with the per-rank runs).

## 3. Bit identity

- `tetraleaf-tables/tests/helmholtz/rcr_shared.rs` (no MPI): tables from held copies of the parts (built in one share,
  in three shares, and each part alone) are the built tables bit for bit in every M2M, L2L, M2L and M2L contribution, for
  real k, complex k and Yukawa, f32 and f64, with every table, with M2L tables on some levels and blocks stored on one
  and formed per call on another, and without translations; with a store, a second build of the shares takes every part
  from it; the bytes per level and on the rank as the holder says; wrong lengths, counts and shares refused.
- `print_the_hashes` (tetraleaf-tables, ignored, release): the same eleven hashes before and after (the private tables'
  bits unchanged).
- `tetraleaf-exec/tests/helmholtz_node.rs`: every case's per-node run now holds its RCR tables per node, so its existing
  checks (every output bit for bit the per-rank run's and, in f64, the one-rank FMM's) cover them; `check_rcr` adds the
  same bytes, the node's copy on the leader and none on the other ranks, every part built once over the node and, with
  several ranks and parts, not all by one rank; a new case, Rotation alone on the kD = 1 cube with M2L blocks stored on
  two levels; the store rebuild (`check_fill_store`: the second build takes each rank's share from its store); and
  `check_private_rebuild` (an operator built per node, then rebuilt by a setter, holds private tables on every rank, bit
  for bit).

| where | ranks | RCR parts over rank 0's node (Rotation; Auto; diagonal f32; Dense) | at most on one rank |
| --- | ---: | --- | --- |
| M6 | 1 | 140; 76; 140; 12 | 140; 76; 140; 12 |
| M6 | 2 | 140; 76; 140; 12 | 70; 41; 73; 6 |
| M6 | 4 | 140; 76; 140; 12 | 36; 20; 39; 4 |
| M6 | 6 | 140; 76; 140; 12 | 24; 14; 27; 4 |
| Kathleen job 690215 (node-c11a-[098,100]) | 2 × 40 | 140; 76; 140; 12 | 4; 2; 8; 1 |

With 12 parts and 40 ranks most shares are empty (the self-review's finding: the store check first required every rank
to build a part, which would have failed at 2 × 40; fixed to the node's sum, and its first job, 690212, cancelled before it
ran).
Mutation by hand: the leader copying each part from its own segment rather than its owner's failed both ranks at 2 ranks
(the first case, "the tables per node differ from the tables per rank").

## 4. The bytes and the build at 40 × 1

Kathleen job 690211 (node-c11a-137), one node, 40 × 1 (`--map-by slot:PE=1 --bind-to core`), BLAS threads 1, release;
W1 at ε = 10⁻⁶. The defaults with the pruning at kD = 500 and 1000 (`--node-tables rank` and `node`, passes `a` and `b`
in A B B A order, one setting per launch), and at kD = 100 under `--m2l rotation --diagonal off` (every level from 2
RCR, its M2L blocks stored); 1 × 40 (40 threads) for the checksums. The MB are the table "RCR tables by level"'s, the
largest rank's: per rank under `rank`, the node's one copy under `node` (its leader's window). The node's private copies
are 40 times the rank's.

| kD | setting | RCR MB by level | MB, largest rank | GB per node | RCR tables s | evaluate s | checksum |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| 500 | rank | 1: 23.4, 2: 27.9, 3: 4.8, 4: 1.0, 5: 0.3 | 57.4 | 2.30 | 0.240 | 3.57 | 43c84381e23db8ea |
| 500 | node | the same | 57.4 | 0.057 | 0.148 | 2.51 | 43c84381e23db8ea |
| 500 | 1 × 40 | the same | 57.4 | 0.057 | 0.109 | 2.78 | 43c84381e23db8ea |
| 1000 | rank | 1: 151.2, 2: 1319.1, 3: 205.7, 4: 4.8, 5: 1.0, 6: 0.3 | 1682.1 | 67.3 | 38.450 | 50.16 | 2172ec6404dacb57 |
| 1000 | rank, `--diagonal-budget max` (job 690229) | 1: 151.2, 2: 178.3, 3: 27.9, 4: 4.8, 5: 1.0, 6: 0.3 | 363.5 | 14.5 | 1.708 | 17.80 | 674f1ef4da0032c2 |
| 1000 | node | 1: 151.2, 2: 178.3, 3: 27.9, 4: 4.8, 5: 1.0, 6: 0.3 | 363.5 | 0.36 | 1.038 | 13.36 | 674f1ef4da0032c2 |
| 1000 | 1 × 40 | the same | 363.5 | 0.36 | 0.727 | 13.90 | 674f1ef4da0032c2 |
| 100, Rotation | rank | 1: 0.5, 2: 16.7, 3: 4.4, 4: 1.4 | 23.0 | 0.92 | 0.043 | 0.26 | ed4625f582f6d003 |
| 100, Rotation | node | the same | 23.0 | 0.023 | 0.032 | 0.26 | ed4625f582f6d003 |
| 100, Rotation | 1 × 40 | the same | 23.0 | 0.023 | 0.022 | 0.25 | ed4625f582f6d003 |

Times are medians of the two passes (spreads at most 0.06 s at kD = 500, 0.60 s at kD = 1000 for "evaluate s", 0.06 s
for "RCR tables s"); kD = 100's are single launches. "RCR tables s" is the build's step, the slowest rank's (the waits
in the buffer's and the window's barriers included).

- **Bytes.** Per node the RCR tables are one copy, the rank's private size: 0.057 GB against 2.30 GB at kD = 500,
  0.36 GB against 14.5 GB at kD = 1000 at the same levels (the per-rank run with `--diagonal-budget max`, Kathleen job 690229 on the same node, one launch), 0.023 GB against 0.92 GB under Rotation at
  kD = 100 (blocks stored on levels 2–4).
- **kD = 1000 per rank runs other levels.** Under the defaults per rank the diagonal form's signature budget (205 MiB a
  rank) sends levels 2–3 to RCR (CH8.0c1, CH8.0c2a), which then need their M2L tables: 1.68 GB of RCR tables per rank,
  67 GB per node, built in 38.5 s, and 50.2 s per evaluation. Per node the signatures per node keep levels 2–7 on the
  form (CH8.0c2a), so its checksum differs from this per-rank run's and equals 1 × 40's.
- **Checksums.** At the same levels every setting gives the same checksum: kD = 500 (rank, node, 1 × 40), kD = 1000
  (node, 1 × 40, and per rank with `--diagonal-budget max`), kD = 100 under Rotation (rank, node, 1 × 40).
- **The build.** At the same levels the parallel fill is faster than the private build: 0.148 against 0.240 s at
  kD = 500, 1.038 against 1.708 s (a single per-rank launch) at kD = 1000. Its time is about its largest part's: the defaults' tables have 24 parts at
  kD = 500 and 28 at kD = 1000 (no M2L tables: the form takes every offset of its levels), so at 40 ranks 16 and 12 ranks
  build nothing, and the largest parts (the octant block sets of degree 241 on level 1, 75 MB each) set the time.
- **Evaluation.** Read as the plan set it (a per-node evaluation slower than per rank by more than the spread is
  flagged): none is slower. Per node is faster at kD = 500 (2.51 against 3.57 s) and at kD = 1000 at the same levels
  (13.36 against 17.80 s, one per-rank launch), from CH8.0c2a's signatures per node (its report: 2.58 against 3.57 s at
  kD = 500), not the RCR tables; under Rotation at kD = 100, where every M2L reads the window's
  tables and blocks, the two take 0.26 s. The placement of the window's pages is CH8.0d's question.

## 5. Observations for later tasks

- At kD = 1000 the defaults hold 151 MB a rank (75 MB twice) on level 1: the octant y-blocks of degree
  max(q₁, p₂) = 241 for the M2M from level 2 into level 1 and the L2L back, where level 1 has degree 0 and no V list.
  Per node it is one copy (151 MB), so CH8.0c3 removes the cost at 40 × 1; whether the translations above level 2 are
  needed at all is a question for a later task (a roadmap line, off the list).
- The parallel fill holds the tables twice per node while the window fills (the buffer beside it), 0.36 GB at kD = 1000;
  CH8.0d's peak of the resident memory per node shows it.
