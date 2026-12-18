# Helmholtz CH8.0c2a: the coarse levels' signatures per node

Task record `docs/helmholtz/tasks/CH8.0c2a.md`; design `docs/design/node-tables.md` §7. Runs by
`tools/helmholtz/tasks/ch8-0c2a-runs.sh`, tables by `tools/helmholtz/tasks/ch8-0c2a-tables.py` (on `tools/helmholtz/common.py`); raw
outputs in `~/projects/fmm-archive/kathleen/runs/ch8-0c2a/` (passes `a` and `b`).

## 1. What changed

Under `NodeTables::PerNode` the diagonal form's source signatures are formed once per node. At build, on the final plan,
each rank's sources with a diagonal pair are gathered by key to the node's leader, which gives each key of the node's
union an owner (the holding rank that owns the fewest so far, ties to the lower rank) and an index; one
`tetraleaf_node::NodeBuffer` holds every rank's share. At every level call of a level with the form each rank forms its
share by S → F into its own segment inside the buffer's collective write (two node barriers), and the targets read each
pair's signature at its owner's segment. A level takes the form where its conversions and the node's union of its V
sources' signatures fit the signature budget per node (8 GiB) undivided, and the threads' scratch and the floor of
accumulators fit the rank's share. `HelmholtzFmmBuilder::signatures_per_rank` (doc-hidden) keeps them per rank for the
measurement; `helmholtz_accuracy --signatures rank|node`.

## 2. Bit identity

`tetraleaf-exec/tests/helmholtz_node.rs`, the four diagonal cases (the cube at kD = 40 + 2i, ε = 10⁻⁴, rank 0 empty:
direct, interpolated in f32, two threads, the library's defaults), each run per rank, per node with the node's
signatures and per node with `signatures_per_rank`: every output bit for bit (potentials and gradients, two vectors)
across the three and the one-rank FMM; over each node the shares sum to the node's unions × 2 vectors, each rank's at most
what it formed per rank.

| machine | ranks | signatures formed on rank 0's node, per node / per rank (direct case) | result |
| --- | ---: | --- | --- |
| M6 | 1 | 1,102 / 1,102 | passed |
| M6 | 2 | 1,102 / 1,720 | passed |
| M6 | 4 | 1,102 / 2,700 | passed |
| M6 | 6 | 1,102 / 4,082 | passed |
| Kathleen, job 690118 (node-c11a-[129,138]) | 2 × 40 | 858 / 10,556 | passed (157.8 s) |
| Kathleen, job 690126 (node-c11a-[006,095]), after the self-review's fixes | 2 × 40 | as 690118 | passed (156.0 s) |

A mutation (every signature read at the reading rank's own segment rather than its owner's) failed both ranks at 2 ranks
on the M6. `tetraleaf-node`'s `node_window` (the buffer: segments of different lengths, one empty, written three times
and read back by every rank) passed at 1, 2, 4 and 6 ranks on the M6 and at 2 × 40 on Kathleen (job 690127).

The budget (`check_signature_budget`, added at the self-review): a signature budget, from a probe's node unions, that holds
both diagonal levels once per node keeps both per node at every number of ranks per node, bit for bit the probe; per rank
(`signatures_per_rank`) the same budget keeps 1 of the 2 at 2 ranks per node and none at 4, 6 (M6) and 40 (job 690126).

## 3. Kathleen, W1 at 40 × 1 and 1 × 40

Job 690119 (node-c11b-002, one node, AVX-512), W1 at kD = 500 (N = 1,989,437) and kD = 1000 (N = 7,957,748), ε = 10⁻⁶, the
library's defaults with the pruning and `--node-tables node`; φ and ∇φ relative ℓ2 at the samples; build and evaluation
seconds the slowest rank's; one setting per launch, kD = 1000 and 500 each in the order node, rank, rank, node (passes
`a` then `b`), then `free` and 1 × 40 once. Stages: `node` the node's signatures (the library's under `PerNode`), `rank`
`--signatures rank` (per rank under the signature budget, CH8.0c1's behaviour), `free` per rank with `--diagonal-budget
max`, `ref` 1 × 40.

| pass | stage | ranks × threads | kD | levels with the form (classes of 34) | signatures MB, node / largest segment | build s | evaluate s | barriers s | φ | ∇φ | checksum |
| --- | --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| a | node | 40 × 1 | 1000 | 2–7 (34 each) | 2400 / 76 | 35.05 | 12.90 | 1.832 | 5.92e-8 | 9.93e-8 | 674f1ef4da0032c2 |
| a | rank | 40 × 1 | 1000 | 4–7 (34 each) | – | 44.06 | 53.48 | – | 5.92e-8 | 9.93e-8 | 2172ec6404dacb57 |
| b | rank | 40 × 1 | 1000 | 4–7 (34 each) | – | 43.70 | 53.33 | – | 5.92e-8 | 9.93e-8 | 2172ec6404dacb57 |
| b | node | 40 × 1 | 1000 | 2–7 (34 each) | 2400 / 76 | 35.13 | 12.96 | 1.847 | 5.92e-8 | 9.93e-8 | 674f1ef4da0032c2 |
| a | free | 40 × 1 | 1000 | 2–7 (34 each) | – | 34.61 | 18.03 | – | 5.92e-8 | 9.93e-8 | 674f1ef4da0032c2 |
| a | ref | 1 × 40 | 1000 | 2–7 (34 each) | 2400 / 2400 | 13.35 | 13.99 | – | 5.92e-8 | 9.93e-8 | 674f1ef4da0032c2 |
| a | node | 40 × 1 | 500 | 2–6 (34 each) | 598 / 21 | 10.13 | 2.58 | 0.341 | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| a | rank | 40 × 1 | 500 | 2–6 (34 each) | – | 9.98 | 3.57 | – | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| b | rank | 40 × 1 | 500 | 2–6 (34 each) | – | 9.97 | 3.57 | – | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| b | node | 40 × 1 | 500 | 2–6 (34 each) | 598 / 21 | 10.10 | 2.58 | 0.332 | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| a | ref | 1 × 40 | 500 | 2–6 (34 each) | 598 / 598 | 2.77 | 2.76 | – | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |

("barriers s": the S → F passes' seconds outside a rank's own S → F, summed over the levels, the slowest rank's per level:
the node's two barriers and the waits for the node's slowest share.)

**The levels.** At kD = 1000 the node's signatures bring levels 2 and 3 back to the form at 40 × 1, the levels of 1 × 40
and of the run without a budget, with their checksum (674f1ef4da0032c2); per rank under the budget they stay on RCR
(CH8.0c1: their signatures 400 and 224 MiB a rank against a share of 205 MiB). The node's buffer is 2.4 GB at kD = 1000
(the largest segment 76 MB) against the 8 GiB node budget; per rank without a budget the same levels held up to about
400 MiB of signatures on each of 40 ranks. At kD = 500 every setting takes levels 2–6 and the checksums agree.

**The time.** The acceptance's alternative ("the per-evaluation barrier costs more than the form saves") does not occur.
At kD = 1000 the evaluation takes 12.93 s per node against 53.41 s per rank (medians of two launches each, 4.1×), and
also less than per rank without a budget (18.03 s), since each signature is formed once per node rather than on every rank
that reads it: level 2's M2L 1.52 s per node against 5.27 s per rank without a budget (its S → F pass 0.21 s against
4.43 s) and 36.0 s on RCR under the budget; level 3's 1.64 s against 1.98 s and 10.8 s. The barriers are 1.83 s of the
12.9 s, mostly level 3's 0.81 s (waiting for the node's slowest share). At kD = 500, where no level changes, the
evaluation takes 2.58 s per node against 3.57 s per rank (0.72×): the shared S → F saves more than the barriers (0.34 s)
cost. 1 × 40 takes 13.99 s and 2.76 s.

**The build.** The assignment's gathers add nothing visible: 35.05 s per node against 34.61 s per rank without a budget at
kD = 1000 (the same levels), 10.13 s against 9.98 s at kD = 500 (single launches; Kathleen's in-launch drift is 1.09–1.20×).
The 44 s per rank under the budget at kD = 1000 includes the RCR M2L tables of levels 2–3.

## 4. Checks

See the task record ("Results") and the PR for the command list and results.
