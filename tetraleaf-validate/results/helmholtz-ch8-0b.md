# Helmholtz CH8.0b: the M2L families' tables per node

Record: `docs/helmholtz/tasks/CH8.0b.md`. Design: `docs/design/node-tables.md`. Runs: `tools/helmholtz/tasks/ch8-0b-runs.sh`,
tables by `tools/helmholtz/tasks/ch8-0b-tables.py` (on `tools/helmholtz/common.py`). Accuracy and checksums only; nothing here
is timed (CH8.0d times).

## 1. What was built

`HelmholtzFmmBuilder::node_tables(NodeTables::PerNode)` (default `PerRank`, the behaviour before) puts the matrix M2L
families' tables, Dense, Batched and Classes, in one window of MPI's shared memory per family and node
(`tetraleaf-node`): the node's first rank builds the family as before and copies its levels in, every rank of the node
reads them (`tetraleaf_tables::helmholtz::shared::SharedValues`, held through `tetraleaf_node::SharedRead`, the owned read
guard). The other ranks build no matrix. The dense budget then counts the node's one copy: a rank's budget is
`min(dense_budget, dense_node_budget)`, not divided by the ranks per node. The exponential M2L's tables, the waves, RCR
and signature budgets stay per rank (the plan's sign-offs, 2026-12-09).

## 2. Bit identity at 1, 2, 4, 6 and 80 ranks

`tetraleaf-exec/tests/helmholtz_node.rs` builds each case per rank and per node at the same levels (node budget off)
and compares every output's bits (two vectors, potentials and gradients), the M2L per level, the bytes per rank, and on
several ranks the one-rank FMM: Dense, Classes, Batched on the cube at kD = 1 (two levels of tables, so a window holds
levels at offsets), Dense in f32, Dense at 2 threads, the library's Auto on that cube and on the sphere at kD = 30,
Yukawa's one-plane Dense and Batched. Every case bit for bit:

| machine | ranks | ranks per node | job | result |
| --- | ---: | ---: | --- | --- |
| M6 (NEON) | 1, 2, 4, 6 | as many | – | passed |
| Kathleen (AVX-512) | 80 | 40 (node-c11a-[013,023]) | 689973 | passed (91.0 s in the test) |

On AVX-512 the sphere under Auto also runs a Batched level (its crossover), on NEON none: the case covers a window on
Kathleen and no window on the M6. Kathleen's first run (job 689961) passed on the code before the self-review's fixes;
689973 ran the final code (its log compiles `tetraleaf-exec`).

The budget (`check_budget`): with a node budget of the finest level's Dense tables (20.7 MB), per node keeps that level
at every number of ranks per node, per rank sends it to Rotation from 2 ranks per node on (at 40 ranks per node on
Kathleen: per node `[R, R, R, Dense]`, per rank `[R, R, R, R]`). Ranks that set `node_tables` differently all fail the
build with `HelmholtzFmmError::NodeTables` (`check_disagreement`, at 2–80 ranks).

## 3. The levels the budgets admit at 40 × 1 (Kathleen, job 689972, node-c11a-046)

W1 at ε = 10⁻⁶ under the library's defaults (pruning on), and with `--m2l batched` (Batched on every level its budget
admits, the others RCR with the diagonal form); per rank and per node, at 40 × 1 and 1 × 40. Column "M2L" as
`helmholtz_accuracy` prints it (levels with tables and their MB per rank; `/node <MB>` the largest rank's bytes of
them, a node leader's). Errors: relative ℓ2 of φ and ∇φ at the 1,000 samples (§9.1). Checksum: every output value.

| setting | layout | kD | M2L (matrix levels) | φ | ∇φ | checksum |
| --- | --- | ---: | --- | ---: | ---: | --- |
| batched, per rank | 40 × 1 | 100 | rotation (level 4 to the diagonal form) | 6.98e-8 | 1.89e-7 | 9da97dab3410e1a6 |
| batched, per node | 40 × 1 | 100 | batched 4 (331 MB), node 331 MB | 6.97e-8 | 1.89e-7 | e01ebc7f3e8dbbff |
| batched, per rank | 1 × 40 | 100 | batched 4 (331 MB) | 6.97e-8 | 1.89e-7 | e01ebc7f3e8dbbff |
| batched, per rank | 40 × 1 | 500 | rotation (level 6 to the diagonal form) | 5.67e-8 | 1.17e-7 | 62efcc3cf34a09c0 |
| batched, per node | 40 × 1 | 500 | batched 6 (531 MB), node 531 MB | 5.66e-8 | 1.17e-7 | 10a75fc6a43825cd |
| batched, per rank | 1 × 40 | 500 | batched 6 (531 MB) | 5.66e-8 | 1.17e-7 | 10a75fc6a43825cd |
| defaults, per rank and per node | 40 × 1, 1 × 40 | 100 | none | 7.94e-8 | 2.32e-7 | 3b2814f58c3e9de5 |
| defaults, per rank and per node | 40 × 1, 1 × 40 | 500 | none | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |

- **Under Batched the budget binds at 40 × 1.** Per rank the dense budget is 8 GiB / 40 = 205 MiB, below the finest
  level's 331 MB (kD = 100) and 531 MB (kD = 500), so that level goes to Rotation (and the diagonal form); per node it is
  min(1 GiB, 8 GiB) and the level keeps Batched, as at 1 × 40, bit for bit 1 × 40's output. The node holds one copy of
  331 MB or 531 MB on its leader, where 40 private copies would be 13.2 GB or 21.2 GB.
- **With the node budget off** (`bits` stages), per rank and per node give the same levels and checksums at 40 × 1
  (e01ebc7f…, 10a75fc6…), and the same as `levels-node`: the acceptance's bit identity on the FMM at 40 ranks per node,
  for a window of one Batched level (331 MB and 531 MB).
- **Under the defaults W1 runs no matrix level on AVX-512** at ε = 10⁻³, 10⁻⁶ and 10⁻⁸, kD = 100 and 500 (the
  high-frequency levels take the diagonal form, the others Rotation, at 10⁻⁸ some levels the waves): no window is
  made, and per node equals per rank (checksums a00a86d4…, 3b2814f5…, f4c768b4…, 2ed8903f…, 43c84381…, f482dfd9…). The
  problem CH8.0 was added for at CH4.0 (Batched levels sent to Rotation at 40 ranks per node under the default) does not
  arise on W1 under today's defaults; it does under Batched or Dense and wherever Auto takes Batched (the sphere at kD = 30
  on AVX-512, §2).

Raw outputs: `~/projects/fmm-archive/kathleen/runs/ch8-0b-final/` (and `ch8-0b/`, the same checksums on the code before
the self-review's fixes, jobs 689962 and 689968).

## 4. What it does not show

- Time and memory: CH8.0d (the resident memory per node at 40 × 1, 10 × 4, 1 × 40; the evaluation's time, the leader's
  window on its socket; the leader's transient copy during the fill, up to twice a family's bytes).
- The other tables: RCR, the diagonal form's (which the defaults run on W1's high-frequency levels) and the coarse
  signatures, CH8.0c.
