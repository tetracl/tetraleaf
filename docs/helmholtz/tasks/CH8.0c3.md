# CH8.0c3 The RCR tables per node

Started 2026-12-10 on `tbetcke/h-ch8-0c3`. Roadmap: "CH8.0c3 The RCR tables per node. The RCR tables (the translations,
the M2L tables, the octants' and M2L's y-blocks) in node windows under the same option, the block budget per node; their
bytes per level at 40 × 1 measured first, and the task closed with the measurement as the reason if they are small (as
CH8.0b left the exponential M2L's tables per rank). *Done when:* as CH8.0b's; the RCR tables' bytes per rank and per
node at 40 × 1 reported against private copies. Also (CH8.0b's plan, 2026-12-09): `rcr_budget` bounds each rank's RCR
contributions by pairs, an evaluation buffer, not tables, so it stays per rank. *Needs:* CH8.0c1. *Machines:* Kathleen."
Proposal: none (CH8.0 has no §10 row; added at CH4.0, #211's question 1); §2 constraints 1, 2, 7 and 9. Design:
`docs/design/node-tables.md` §1, §4–§7.

## Goal
Under `NodeTables::PerNode` the RCR tables (`tetraleaf_tables::helmholtz::HelmholtzTables`: M2M, L2L, the octant
y-blocks, the M2L coaxial tables and the stored M2L y-blocks) one copy per node, filled by the node's ranks in parallel
and read by every rank from a window, the outputs bit for bit the per-rank tables'.

## Acceptance (roadmap *Done when*, verbatim, with CH8.0b's)
"As CH8.0b's; the RCR tables' bytes per rank and per node at 40 × 1 reported against private copies." CH8.0b's: the
outputs bit for bit the private tables' at 1, 2 and 4 ranks (CI) and at 40 ranks per node on Kathleen.

## The measurement first (done before this plan)
The roadmap asks for the bytes per level at 40 × 1 first, and to close the task if they are small. CH8.0c2b's Kathleen
runs (job 690141, node-c11a-098; W1, ε = 10⁻⁶, the library's defaults, `--node-tables node`, `--levels`; raw outputs in
`~/projects/fmm-archive/kathleen/runs/ch8-0c2b/a/`) already print the table "RCR tables by level" (each rank builds
every level privately today, so its MB column is every rank's):

| kD | level 1 | 2 | 3 | 4 | 5 | 6 | per rank | per node at 40 × 1 | "RCR tables s" |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 500 | 23.4 | 27.9 | 4.8 | 1.0 | 0.3 | 0 | 57.4 MB | 2.3 GB | 0.26 (thread-s) |
| 1000 | 151.2 | 178.3 | 27.9 | 4.8 | 1.0 | 0.3 | 363 MB | 14.5 GB | 1.92 |

(kD = 1000's levels shifted by one: its level 1 is the octant blocks of degree 241, its level 2 the M2M/L2L at 241 and
its octant blocks. No level of the defaults holds M2L tables there: the diagonal form takes every offset of its levels,
so they have no RCR pair; 4 parts a level, 28 in all, the column "built".) 14.5 GB per node is above the dense node budget (8 GiB) and 7.6 % of a
Kathleen node's 192 GB, against 0.5 GB for the diagonal tables after CH8.0c1: not small. The task goes ahead. Under
`--m2l rotation` every level from 2 also stores its M2L y-blocks within `block_budget` per rank (512 MiB by default, not
divided by the ranks per node), up to 20 GiB per node at 40 × 1; the runs below measure that case too.

## Read first
- `docs/design/node-tables.md` §4 (the parallel fill), §5 (packing, `SharedValues`), §7 (budgets).
- `tetraleaf-tables/src/helmholtz.rs`: `build_with` (the tasks Up, Down, Pair, M2l, Blocks; `sources`; the assembly in
  part order), `set_m2l_blocks_with`, `Shift`, `LevelTables`, `translate`, `level_bytes`; `store.rs` (`Stored`).
- `tetraleaf-exec/src/helmholtz/node_tables.rs` (`assign_units`, `shared_as`, `by_ranks`), `operator.rs`
  (`select_tables_on`, the RCR step at its end).

## Design
**Units.** The RCR build already runs in independent parts, each a function of its key alone (module docs, "Parts"):
per level pair the M2M table, the L2L table and the two octant block sets; per level with M2L tables its 15 coaxial
tables (one per distance key); per level that stores M2L blocks one set per polar-angle key (49). The unit of the
parallel fill is one such part. At kD = 1000 on W1 the defaults' tables have 28 parts (4 per level pair; no M2L tables
or blocks), from kilobytes to 75 MB, fewer than 40 ranks: LPT by values (`assign_units`, CH8.0c2b's) gives each of the 28
largest-first to an idle rank, so the fill takes about its largest part's time and 12 ranks build nothing. Under
`--m2l rotation` every level from 2 adds 15 M2L tables and 49 block sets.

**The fill** (each rank of the node, under `PerNode`), as CH8.0c2b's:
1. every rank computes the parts' lengths from the agreed inputs (k̂₀, the degrees, the `TableChoice`), agreed over the
   node; owners by `assign_units`;
2. each rank builds its share on its pool (with its table store, which then holds its share);
3. its lengths checked, agreed over the node before any buffer or window;
4. one `NodeBuffer` of `T`: each rank writes its parts into its segment, then drops its own copies (but what its store
   holds);
5. one window of `T` holds every part at offsets in the build's part order, the leader copying each from its owner's
   segment; the buffer dropped;
6. every rank makes its tables from the window's ranges (`HelmholtzTables::from_shared`).

The leader's fill (CH8.0b's) is not kept as a setting: CH8.0c2b measured the parallel fill 17–19× faster on the
diagonal tables and adopted it, and the oracle here is the per-rank build, not the leader's (a part is the same
function of its key on any rank). One window and one buffer per build, made and dropped in the same order on every rank
of the node.

**`tetraleaf-tables`** (MPI-free; the values through `shared::SharedValues`, as CH8.0b and CH8.0c1):
- `Shift` holds its real parts then its imaginary parts in one `SharedValues<T>` (with the split), the octant and M2L
  block sets each a `SharedValues<T>`; `translate` takes the slices once per call, so no inner loop changes.
- `HelmholtzTables::part_lens(k̂₀, degrees, choice)`: each part's values in the build's order (a coaxial step's real
  then imaginary parts, a block set's blocks).
- `HelmholtzTables::build_share(k̂₀, degrees, choice, share, parts, store)`: only the parts `share` names, their values
  in that layout, and the report of the parts built or taken from the store.
- `HelmholtzTables::from_shared(k̂₀, degrees, choice, values, report)`: the tables from one `SharedValues` per part.
- `level_bytes` stays the level's values (the same on every rank); `level_bytes_on_rank` the bytes this process
  allocated (a held part counts on the rank whose holder allocated it), and the report's bytes per level become the
  latter, so per rank they are as now and per node the leader's are the node's copy (the harness's "RCR tables by
  level" MB, the largest rank's).
- `build_with` is cut into the plan of its parts, their computation and the assembly, which `build_share` and
  `from_shared` share: the assembly of the private build and of the shared one is one function.

**`tetraleaf-exec`**: `node_tables::rcr_per_node` (the fill above); `select_tables_on` builds the RCR tables through it
where `node` is given (always a full build: the per-rank path's `set_m2l_blocks` shortcut is for private tables), and a
later private rebuild (a setter, `node` none) of tables that hold shared parts builds them again in full, privately, on
every rank alike (as the families' rule, node-tables.md §3). The bytes through the tables (`HelmholtzOperator::tables`'s
`bytes` and `bytes_on_rank`; no operator accessor of its own).

**Budgets.** `block_budget` under `PerNode` bounds the node's one copy of the stored M2L blocks, undivided: the same
levels store blocks as per rank (the budget was never divided by the ranks per node), so no level changes; what changes
is one copy per node instead of one per rank. Its default (512 MiB) is left to CH8.0d's proposal. `rcr_budget` stays per
rank (the roadmap's Also: an evaluation buffer).

## Changes
- `tetraleaf-tables/src/helmholtz.rs` (and `store.rs`'s byte count): above; module docs ("Parts", a new paragraph "Held
  values").
- `tetraleaf-exec/src/helmholtz/node_tables.rs`: `rcr_per_node`; module docs. `operator.rs`: the RCR step, docs of
  `build_tables_on_node`, `table_build`. `fmm.rs`: "Tables per node" docs; `node_tables`' doc.
- `tetraleaf-validate`: `check_node_tables` gains the RCR tables' bytes per node (`src/helmholtz_accuracy.rs`); the
  example's docs say what the MB column of "RCR tables by level" is under `node`. No new option.
- `tools/helmholtz/tasks/ch8-0c3-runs.sh`, `tools/helmholtz/tasks/ch8-0c3-tables.py` (on `tools/helmholtz/common.py`).
- Docs: `docs/design/node-tables.md` (§1 "As built", §4, §5, §7), tetraleaf-exec and tetraleaf-tables `CLAUDE.md` (a
  line each), the report `tetraleaf-validate/results/helmholtz-ch8-0c3.md`.
- No convention; no dependency; no change to `tetraleaf-node`, `tetraleaf-plan` or Laplace's paths; no default changes
  (`NodeTables::PerRank` stays the default).

## Tests that prove it
- `tetraleaf-tables/tests/helmholtz/rcr_shared.rs` (new, no MPI; trusted path the private serial build):
  - `from_shared` from held copies of every part (a test `ValuesHolder` over a `Vec`): M2M, L2L and M2L on every level,
    and `m2l_contribution`, bit for bit the built tables', for real k (real shifts), complex k and Yukawa (one plane),
    f32 and f64, with and without translations, M2L tables on some levels, M2L blocks stored on some levels and formed
    per call on others; `level_bytes` equal, `level_bytes_on_rank` 0 where the holder says so.
  - `build_share`: any share of the parts (each part alone, a strided subset, all) gives each part's values bit for bit
    the full build's, with and without a store (`build_in`'s store reuse: a second share takes its parts from the store),
    and `part_lens` matches every part's values.
  - wrong lengths or counts refused (`#[should_panic]`).
- `print_the_hashes` (ignored) before and after: the same hashes (the private tables' bits unchanged).
- `tetraleaf-exec/tests/helmholtz_node.rs`: every existing case's per-node run now holds its RCR tables per node too
  (every case has RCR translations), so their bit-for-bit checks against per rank and the one-rank FMM cover it; added
  to `check_case`: the RCR tables' bytes equal, on the leader the node's copy, on the other ranks none; the RCR parts
  built over the node's ranks equal the per-rank build's parts (each once; agreed by a sum over the node), and with at
  least two ranks per node and two parts no rank built all of them. A new case, Rotation with stored M2L blocks on the
  cube at kD = 1 (every level from 2 RCR, blocks stored), f64; Yukawa's real tables through the existing Yukawa cases.
  A rebuild with a table store per rank: the second build takes each rank's share from its store, bit for bit
  (`check_rcr_store`). At 1, 2, 4 and 6 ranks on the M6 (CI: 2 and 4) and 2 × 40 on Kathleen.
- Mutation by hand (recorded): the leader copying each part from its own segment rather than its owner's; the bits check
  must fail on every rank at two ranks.
- `check_node_tables` (`tetraleaf-validate`): the per-node run's RCR bytes per node equal the per-rank run's per rank.

## Checks
`/verify` (fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; `cargo deny --locked check
licenses`; `cargo test` and `--workspace` at opt-level 1; `run-mpi-tests.sh` at 2 and 4 ranks). `cargo test -p
tetraleaf-tables`, its `print_the_hashes` in release before and after. `helmholtz_node` at 1, 2, 4 and 6 ranks on the M6;
its debug time at one rank, opt-level 0, recorded (CH8.0c2b: 126.2 s; CHA.16 trims it later).

## Machine runs
Kathleen (no M6 timing):
- correctness: `tools/kathleen/submit.sh --qos=test --nodes=2 --export=ALL,MPI_TESTS_ONLY=helmholtz_node -- mpi.sbatch
  80` (2 × 40, bit for bit).
- the bytes and the build, one node, 40 × 1, `tools/helmholtz/tasks/ch8-0c3-runs.sh`, each stage one launch with `--levels`:
  W1 at kD = 500 and 1000, ε = 10⁻⁶, the library's defaults with the pruning, `--node-tables rank` and `node`, in
  A B B A order over two passes; W1 at kD = 100, `--m2l rotation --diagonal off` (every level RCR, M2L blocks stored),
  `rank` and `node`, one launch each; and a 1 × 40 launch of each W1 case for the checksum.

**How the runs are read (before them):** the measure is the table "RCR tables by level"'s MB per level, the largest
rank's: per rank under `rank` (×40 the node's private copies), the node's one copy under `node`. The acceptance's bytes
are reported, not gated. The checksums must be equal across `rank`, `node` and 1 × 40 (else the PR is a draft with the
defect). The build's "RCR tables s" (the slowest rank's) and "evaluate s", medians of two launches each, are reported
for CH8.0d; a per-node evaluation slower than per rank by more than the larger launch-to-launch spread of the two at
either kD is flagged in the PR and as an Also on CH8.0d (the window's pages sit on the leader's socket, node-tables.md
§9), not a reason to hold the task. `NodeTables::PerRank` stays the default (CH8.0d proposes one).

## Constraints and risks
- Constraint 1 (Laplace): no Laplace file touched (`HelmholtzTables` is the Helmholtz family's).
- Constraint 2 (determinism): a part is a function of its key alone, so where it is built changes no bit; the assembly
  of private and shared tables is one function; the tests check per rank, the one-rank FMM and `print_the_hashes`.
- Constraints 7 and 9: no choice of levels changes (the RCR tables' levels, degrees and block levels are those the
  per-rank build would make, from agreed inputs).
- Collectives: one buffer and one window per build, every rank of the node in the same order; each rank's build of its
  share must not panic after the agreement (the f64 range is checked before any table, CH2.3b).
- Every per-node build now makes an RCR window, also where no other family has one: the operator's drop is collective
  under `PerNode` already (the diagonal and matrix windows, the signatures).
- Memory: the transient copy (the buffer beside the window, the tables once more for the copy), recorded for CH8.0d.
- Speed of the RCR level calls: the slices taken once per call; the per-node tables are read from the leader's pages
  (measured above, the decision CH8.0d's).

## As built (where the plan changed)
- No operator accessor `rcr_bytes_on_rank`: the bytes through `HelmholtzOperator::tables()` (`bytes`, `bytes_on_rank`).
- The part count at kD = 1000 is 28, not the plan's first estimate of about 114 (no M2L tables under the defaults: the
  form takes every offset of its levels); corrected above.
- The self-review (a subagent, on the plan, proposal §2 and the branch): nothing blocking in the library. Fixed: the store
  check required every rank to compute an RCR part (at 2 × 40 the diagonal case has 12 parts for 40 ranks, so it would
  have failed; now the node's sum, the first correctness job 690212 cancelled before it ran); the setter after a
  per-node build had no test (`check_private_rebuild` added); stale docs (`table_build`, `build_report`,
  `LevelBuild::bytes`, `shared`'s module docs, `select_tables_on`, `build_tables_on_node`, `NodeTables::PerNode`); the
  tables tests gained each part alone, an out-of-range share and a narrower panic message; the tables script survives a
  failed launch. Left: `check_node_tables` discriminates only at more than one rank (CI runs it at one; `helmholtz_node`
  covers several).
- The runs gained `rankmax-1000` (job 690229): per rank under the defaults kD = 1000 runs levels 2–3 on RCR (the
  signature budget per rank, CH8.0c2a), so its checksum differs from per node's; with `--diagonal-budget max` the
  per-rank run takes the per-node levels and its checksum equals per node's and 1 × 40's. The plan's reading ("the
  checksums equal across rank, node and 1 × 40") holds at the same levels.
- `helmholtz_node`'s debug time at one rank, opt-level 0: 193.8 s on the M6 at load 17–21 (CH8.0c2b: 126.2 s at load
  3–4); CHA.16's line updated.

## Results
Report `tetraleaf-validate/results/helmholtz-ch8-0c3.md`.
- Bit for bit: `rcr_shared.rs` (held, shares, each part alone, a store); `print_the_hashes` the same before and after;
  `helmholtz_node` at 1, 2, 4, 6 ranks on the M6 and 2 × 40 on Kathleen (job 690215, node-c11a-[098,100]); mutation (the
  leader copying from its own segment) failed both ranks at 2.
- Bytes at 40 × 1 (job 690211, node-c11a-137; W1, 10⁻⁶): per node 57.4 MB at kD = 500 and 363.5 MB at kD = 1000 against
  2.30 and 14.5 GB of private copies (the latter at the same levels, job 690229; 67.3 GB per rank under the defaults,
  where levels 2–3 run RCR); 23 MB against 0.92 GB under Rotation at kD = 100.
- Build: "RCR tables s" 0.148 against 0.240 s (kD = 500) and 1.038 against 1.708 s (kD = 1000, same levels). Evaluation:
  per node no slower anywhere (kD = 100 Rotation 0.26 s both).

## Pending runs
None.

## Open questions
None.
