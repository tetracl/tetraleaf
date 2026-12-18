# Helmholtz CH8.0c2b: the diagonal tables filled in parallel on the node

Task record `docs/helmholtz/tasks/CH8.0c2b.md`; design `docs/design/node-tables.md` §4. Runs by
`tools/helmholtz/tasks/ch8-0c2b-runs.sh`, tables by `tools/helmholtz/tasks/ch8-0c2b-tables.py` (on `tools/helmholtz/common.py`); raw
outputs in `~/projects/fmm-archive/kathleen/runs/ch8-0c2b/` (passes `a` and `b`).

## 1. What changed

Under `HelmholtzFmmBuilder::node_tables(NodeTables::PerNode)` the diagonal form's tables (each chosen level's classes'
transfer functions, and the distinct conversions) are built by every rank of the node, each a share, rather than by the
node's leader alone (CH8.0c1). A unit is one class of one level or one distinct conversion; the units go to the ranks
longest first, each to the least loaded rank by values (`node_tables.rs`'s `assign_units`, a function of the agreed
choice and the node's size). Each rank builds its units on its pool (with its table store, if any), the lengths are
agreed over the node, each rank writes its units into its segments of two `tetraleaf_node::NodeBuffer`s (complex values
for the classes, real for the conversions), the leader copies every unit from its owner's segment into the two windows of
CH8.0c1's layout, and the buffers are dropped. The tables then live in the same windows as before and are read the same
way. The leader's fill stays as a doc-hidden measurement setting, `HelmholtzFmmBuilder::diagonal_tables_by_leader`
(harness `--diagonal-fill leader`), agreed over the ranks in the build's first step.

## 2. Bit identity

A class built alone, or with any subset of the classes, is the full build's class bit for bit, by both builds, f32 and
f64, with and without a store (`tetraleaf-tables/tests/helmholtz/diagonal_shared.rs`,
`a_share_of_the_classes_is_the_full_builds`): each part of the build is a function of p, k̂, the class, the ring and the
build alone.

`tetraleaf-exec/tests/helmholtz_node.rs`, each of the four diagonal cases (the cube at kD = 40 + 2i, ε = 10⁻⁴, rank 0
empty: the rule by the direct build, by the interpolated build in f32, at two threads, and the library's defaults): the
ranks' fill, the leader's fill and the per-rank tables give every output bit for bit, the same classes and bytes, and in
f64 the one-rank FMM's output; over the node's ranks the ranks' fill built every class once and each distinct conversion
once, and with several ranks per node no rank built them all; the leader's fill built them on the leader alone
(`check_fill`). With a table store per rank, built twice, the second build takes every rank's share from its store and
builds none, bit for bit the storeless run (`check_fill_store`). Ranks that differ in `diagonal_tables_by_leader` all fail
with `HelmholtzFmmError::NodeTables`.

| where | ranks | parts built over rank 0's node (direct; f32; 2 threads; defaults) | at most on one rank |
| --- | ---: | --- | --- |
| M6 | 1 | 70; 47; 70; 35 | 70; 47; 70; 35 |
| M6 | 2 | 70; 47; 70; 35 | 36; 25; 36; 18 |
| M6 | 4 | 70; 47; 70; 35 | 18; 13; 18; 9 |
| M6 | 6 | 70; 47; 70; 35 | 12; 9; 12; 6 |
| Kathleen, job 690140 (node-c11a-[065,068]) | 2 × 40 | 70; 47; 70; 35 | 3; 2; 3; 1 |

A mutation (the leader copying every unit from its own segment rather than its owner's) failed on both ranks at 2 ranks.

## 3. Kathleen, the build at 40 × 1

Job 690141 (node-c11a-098, the slow nodes excluded), W1 at kD = 500 (N = 1,989,437) and kD = 1000 (N = 7,957,748),
ε = 10⁻⁶, the library's defaults with the pruning and `--node-tables node` (so the source signatures per node, CH8.0c2a,
and levels 2–6 or 2–7 on the form, 34 classes each), one setting per launch in two passes, `a` leader then node, `b` node
then leader; 1 × 40 (40 threads) once for reference. Rust 1.99.0, Open MPI 4.1.6, `--map-by slot:PE=1 --bind-to core`.
"Diagonal tables s" and "build s" are the slowest rank's (the table "Build"), so the node's wall time:

| pass | fill | ranks × threads | kD | diagonal tables MB | build s | diagonal tables s | evaluate s | checksum |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| a | leader | 40 × 1 | 500 | 130 | 10.11 | 9.556 | 2.48 | 43c84381e23db8ea |
| a | node | 40 × 1 | 500 | 130 | 1.06 | 0.509 | 2.47 | 43c84381e23db8ea |
| b | node | 40 × 1 | 500 | 130 | 1.05 | 0.510 | 2.49 | 43c84381e23db8ea |
| b | leader | 40 × 1 | 500 | 130 | 10.14 | 9.600 | 2.48 | 43c84381e23db8ea |
| a | node (ref) | 1 × 40 | 500 | 130 | 2.74 | 0.595 | 2.77 | 43c84381e23db8ea |
| a | leader | 40 × 1 | 1000 | 499 | 35.36 | 32.485 | 12.44 | 674f1ef4da0032c2 |
| a | node | 40 × 1 | 1000 | 499 | 4.81 | 1.931 | 12.44 | 674f1ef4da0032c2 |
| b | node | 40 × 1 | 1000 | 499 | 4.84 | 1.916 | 12.40 | 674f1ef4da0032c2 |
| b | leader | 40 × 1 | 1000 | 499 | 35.38 | 32.508 | 12.56 | 674f1ef4da0032c2 |
| a | node (ref) | 1 × 40 | 1000 | 499 | 12.79 | 2.151 | 13.46 | 674f1ef4da0032c2 |

Medians of the two launches: at kD = 500 the diagonal tables take 0.510 s against the leader's 9.578 s (18.8×), the build
1.06 s against 10.12 s; at kD = 1000 1.923 s against 32.496 s (16.9×), the build 4.82 s against 35.37 s. The two launches
of each setting agree within 1 %. Every checksum of a kD is the same over the fills and 1 × 40 (the same levels and
classes), and the evaluation is unchanged. At 40 × 1 the node's ranks now build the tables faster than one rank's 40
threads do (1.92 s against 2.15 s at kD = 1000).

The plan's reading (before the runs): the parallel fill is adopted under `PerNode` if its diagonal tables' wall time is
below the leader fill's at both kD with every checksum equal. It is, by 17–19×: **adopted**, the leader's fill kept as the
measurement setting.

**Why not 40×.** The slowest rank's build per level (the table "Diagonal M2L", transfer functions and conversions; kD =
1000): level 2 (p = 241) 0.97 s and 0.49 s, level 3 0.80 s and 0.07 s, against the leader's 21.97 s and 0.48 s, 6.39 s and
0.08 s. A unit is a whole class, and one class of level 2 takes about 0.65 s on an idle core (21.97 s / 34) and about 1 s
with 40 ranks building at once (shared memory bandwidth); the total over 40 ranks would be about 0.8 s, so one unit already
bounds the build near 1 s. The rest of the 1.92 s is the two buffers and windows (allocated and zeroed in shared memory),
the barriers, and the leader's copy of the 499 MB into the windows. The assignment weighs a unit by its values, which
overweights the conversions (level 2's has about 60 times a class's values but takes 0.49 s against a class's 0.65–1 s):
the rank given it builds nothing else, which costs nothing here, since a class of level 2 is still the longest unit. A
finer unit (rings, which would build a class's angle table on every rank holding one of its rings) or a cost model per
unit could bring the build towards 1 s; not pursued, the build at 40 × 1 being 4.8 s with the RCR tables (1.9 s) now beside
the diagonal ones.

**Memory.** The node holds the diagonal tables twice while the windows are filled (the buffers: 130 MB at kD = 500,
499 MB at kD = 1000, beside the windows); each rank's own copy of its share is dropped before. Not measured here; CH8.0d
measures the resident memory per node.

## 4. Checks

On the M6 (load 2–4): fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; `cargo deny --locked
check licenses`; no `fftw-sys` in the default graph; at opt-level 1 `cargo test` (1,611 passed) and `--workspace`
(1,655); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 executables passed (`helmholtz_node` 8.2 and 5.1 s);
`helmholtz_node` at 1, 2, 4 and 6 ranks. Debug time of `helmholtz_node` at one rank, opt-level 0: 126.2 s (load 3–4;
CH8.0c2a: 94.7 s), above tetraleaf-exec's minute and 33 % more, from the leader's fill run in each diagonal case and the
store check's three builds. `print_the_hashes` not run: no source of `tetraleaf-tables` changed (a test only).
