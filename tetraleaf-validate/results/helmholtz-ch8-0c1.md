# Helmholtz CH8.0c1: the diagonal form's tables per node

Record: `docs/helmholtz/tasks/CH8.0c1.md`. Design: `docs/design/node-tables.md` (§5, §7). Runs:
`tools/helmholtz/tasks/ch8-0c1-runs.sh`, tables by `tools/helmholtz/tasks/ch8-0c1-tables.py` (on `tools/helmholtz/common.py`); raw
outputs in `~/projects/fmm-archive/kathleen/runs/ch8-0c1/`. Accuracy, bytes and checksums only; nothing here is timed
(CH8.0d times), and the seconds quoted come from single launches.

## 1. What was built

Under `HelmholtzFmmBuilder::node_tables(NodeTables::PerNode)` the diagonal form's tables, each level's transfer
functions (per class) and conversions (the Legendre and φ tables), are one copy per node, as CH8.0b made the matrix
families': every rank chooses the levels and their classes alike (`diagonal::choose`, from agreed inputs), the node's
leader builds them as per rank (its pool, its store), one window of `Complex<T>` holds every chosen level's classes at
offsets and one window of `T` the distinct conversions (by degree and power scale) once each, and every rank makes its
levels from them (`DiagonalM2l::from_shared`, `Conversions::from_shared`); the φ step's plans stay per rank. Complex
values enter a window through `tetraleaf-node`'s `Plain` for `num_complex::Complex<f32>` and `Complex<f64>`
(`#[repr(C)]`; a dependency on num-complex, which the workspace already locks). Under `PerNode` a level's conversions
count once per node in the form's scratch check: the level fits where its conversions fit the signature budget per
node, undivided, and the rest of its scratch (the threads', the sources' signatures, the floor of accumulators) fits
the rank's share (`with_diagonal_tables_budget`, `scratch_shape_without_tables`). Both as signed off at the plan.

## 2. Bit identity

`tetraleaf-exec/tests/helmholtz_node.rs` (CH8.0b's executable) gains the diagonal form: on the cube at kD = 40 + 2i,
ε = 10⁻⁴ (rank 0 empty), Rotation with the rule by the direct build (levels 2 and 3, 34 classes each), by the
library's interpolated build in f32 (27 and 18 classes; D3) and at two threads, and the library's defaults with the
leaf size and the time rule's costs named (level 2 by the time rule). (A case with the interpolated build in f64 at one
thread ran in the M6's runs and in job 690065 and was then dropped, the f32 and two-thread cases covering that build,
to keep the executable's debug run near a minute.) Per node against per rank with the signature budget off (the same levels):
every output's bits, the classes per level, the tables' bytes, the node's copy on its leader alone (a non-leader holds
the offsets' maps and the conversions' layouts, under a tenth), and the one-rank FMM.

| machine | ranks | ranks per node | job | result |
| --- | ---: | ---: | --- | --- |
| M6 (NEON) | 1, 2, 4, 6 | as many | – | passed |
| Kathleen (AVX-512) | 80 | 40 | 690030 | failed: the defaults case vacuous (below) |
| Kathleen (AVX-512) | 80 | 40 | 690065 (node-c11a-[064,112]) | passed (170 s in the launch) |

Job 690030 (node-c11b-[027,030]) passed every case but the library's defaults, which on AVX-512 built a two-level tree
(x86's default leaves are larger) where no level took the form, so the check that the case ran the form failed on every
rank. The case now names what reads the machine class (32 points per leaf, NEON's costs of the time rule), as
tetraleaf-exec's rules ask of a test whose levels must not depend on the machine; in job 690065 it takes level 2 by the
time rule at 40 ranks per node and passes with every other case. A check of the builder's wiring
(`check_diagonal_wiring`: the conversions' budget passed under `PerNode` alone, undivided) came after job 690065 and
ran on the M6 only.

A mutation (the leader's transfer functions never copied into the window) failed the direct case on both ranks at 2
ranks on the M6.

## 3. Kathleen, W1 at 40 × 1 and 1 × 40

Job 690029 (node-c11a-112), W1 at kD = 500 (N = 1,989,437) and kD = 1000 (N = 7,957,748), ε = 10⁻⁶, the library's
defaults with the pruning (`tools/helmholtz/tasks/ch8-0c1-runs.sh`; φ and ∇φ relative ℓ2 at the samples):

| stage | ranks × threads | kD | levels with the form (classes) | diagonal tables MB / MB on the node's leader (per node) | φ | ∇φ | checksum |
| --- | --- | ---: | --- | --- | ---: | ---: | --- |
| levels-rank | 40 × 1 | 500 | 2–6 (34 each) | 130 / – | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| levels-node | 40 × 1 | 500 | 2–6 (34 each) | 130 / 130 | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| bits-rank | 40 × 1 | 500 | 2–6 (34 each) | 130 / – | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| bits-node | 40 × 1 | 500 | 2–6 (34 each) | 130 / 130 | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| levels-rank | 1 × 40 | 500 | 2–6 (34 each) | 130 / – | 5.71e-8 | 1.20e-7 | 43c84381e23db8ea |
| levels-rank | 40 × 1 | 1000 | 4–7 (34 each) | 38 / – | 5.92e-8 | 9.93e-8 | 2172ec6404dacb57 |
| levels-node | 40 × 1 | 1000 | 4–7 (34 each) | 38 / 38 | 5.92e-8 | 9.93e-8 | 2172ec6404dacb57 |
| bits-rank | 40 × 1 | 1000 | 2–7 (34 each) | 499 / – | 5.92e-8 | 9.93e-8 | 674f1ef4da0032c2 |
| bits-node | 40 × 1 | 1000 | 2–7 (34 each) | 499 / 499 | 5.92e-8 | 9.93e-8 | 674f1ef4da0032c2 |
| levels-rank | 1 × 40 | 1000 | 2–7 (34 each) | 499 / – | 5.92e-8 | 9.93e-8 | 674f1ef4da0032c2 |

`levels-*` run the library's signature budget (8 GiB per node, 205 MiB a rank at 40 × 1), `bits-*` none
(`--diagonal-budget max`). The bits: per node and per rank agree at 40 × 1 at both kD with and without the budget, and
both equal 1 × 40's output wherever they take its levels (kD = 500 always, kD = 1000 without the budget).

**Bytes per node.** Per rank every rank holds the tables: at 40 × 1 that is 40 × 130 MB = 5.2 GB per node at kD = 500,
40 × 38 MB = 1.5 GB at kD = 1000 under the budget, and 40 × 499 MB = 20.0 GB at kD = 1000 with levels 2–3. Per node the
leader holds 130, 38 and 499 MB and the other ranks the maps and layouts alone. (With a table store, which these runs
do not use, the leader also keeps its private copy in the store beside the window, about twice what it reports; CH8.0d
measures the resident memory.)

**The levels the scratch check admits.** Counting the conversions once per node changes no level here: per node and
per rank take the same levels at 40 × 1, and at kD = 1000 neither takes levels 2–3, which 1 × 40 takes. The
harness's scratch table ("Diagonal-form scratch", as if every V pair ran the form) says why: level 3's (p = 129)
largest rank's source signatures alone are 224 MiB against the 205 MiB share (15 of 40 ranks over), level 2's
(p = 241) 400 MiB (all 40 over); the conversions (17.7 MB at p = 129, 113.9 MB at p = 241, f64 values) are not what binds. As
CH4.3b2c §7 and the roadmap's CH8.0c2 say, only the signatures per node bring the form back there. (This table counted
the conversions per rank under `--node-tables node` in these runs too; the harness now leaves them out under it, the
rule the library applies.) The plan expected the conversions might admit level 3 at kD = 1000; they do not, so
CH8.0c1's change of levels is nil on W1 and its gain is the memory above.

**The build.** The leader builds the tables serially, as every rank did, so the build's wall time is unchanged: the
diagonal tables took 9.5 s per node and 9.9 s per rank at kD = 500 (40 × 1), 32.3 s and 33.6 s at kD = 1000 without the
budget (levels 2–7), against 0.5 s and 2.3 s at 1 × 40 (40 threads). Filling them on the node's ranks in parallel is
CH8.0c2's Also. Single launches, not timed for a decision.

**For CH8.0c2.** With no signature budget the evaluation at kD = 1000, 40 × 1 took 18.0 s against 49.9 s under the
budget (levels 2–3 on the form rather than RCR by pairs; single launches, about 400 MiB of signatures a rank at level 2):
the size of what the shared signatures are to recover.

## 4. Checks

On the M6 (load 2–4): fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; `cargo deny --locked check licenses`; no `fftw-sys` or rustfft in the default graph; at opt-level 1 `cargo test` (1,608 passed) and `--workspace` (1,652); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 executables passed (`helmholtz_node` 6.9 and 4.5 s); `helmholtz_node` and `node_window` at 1, 2, 4, 6; `print_the_hashes` equal before and after. Debug time of `helmholtz_node` at one rank, opt-level 0: 70.4 s (load 3–4), above tetraleaf-exec's minute (CH8.0b: 42.4 s), flagged in the PR. Self-review by a subagent: no code defect; the builder's wiring check added, stale docs fixed.
Kathleen: `helmholtz_node` at 2 nodes × 40, job 690065 (passed).
