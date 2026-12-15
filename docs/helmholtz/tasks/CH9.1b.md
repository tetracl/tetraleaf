# CH9.1b The Kathleen runs

Started 2026-12-15 on `tbetcke/h-ch9-1b`. Roadmap: "CH9.1b The Kathleen runs. *Done when:* the tiers on one Kathleen
node and our multi-node rows (H8, labelled apart), the node quiet for each run, the jobs and nodes named; the dipole
rows once CH9.0b is merged, labelled as the reference P2P's until CH9.0c (CH9.0b1's question 1). From CH9.1a1's
question 3 (the two-hour budget): the 20 rows of `tetraleaf-validate/results/helmholtz-ch9-1a.md` §6 …, `EPS=T3
SPLITS=2x20 REPEAT=1`, CH4.5's grid imported, about 1.75 h. Also (review 2026-12-14, A27, risk 2): the split read under
`GlobalAssignment::Assigned` …". Proposal: §10 CH9.1 (the final comparison with FMM3D; the H9 milestone); §2, §9.1.

## Goal

Run CH9.1's campaign on Kathleen as signed off on #344 (the two-hour budget), with ours at four splits so that the
node's split is read under `Assigned` (A27) and 1 × N is in the record (B6), plus our multi-node rows at 2 and 4 nodes
on the same problems, and record the outputs, jobs and nodes for CH9.1c2's report.

## Acceptance (proposal §10, verbatim)

CH9.1 (the roadmap's line; the proposal's §10 row is the comparison's): "the report has these tables on the two
machines; every case where FMM3D is more than 1.1× faster at matched accuracy is traced to its stage and level, with its
cause or a follow-up task". CH9.1b's part is the Kathleen half of the tables' inputs (the roadmap's *Done when* above);
the report, the flags and the traces are CH9.1c2's.

## Decisions taken for this task

The user, 2026-12-15 (this session, before the plan):
- "4 splits (Recommended)": ours at 40 × 1, 4 × 10, 2 × 20 and 1 × 40 on every one-node row in place of #344's one
  split (2 × 20, the dry run's, chosen under `Shared`); ours read at each case's best split, as CH4.5 did (CH9.1c1's
  `compare` already does); 1 × 40 is B6's 1 × N. About +0.35 h, so about 2.1 h against the two-hour budget.
- "As proposed (Recommended)": the multi-node rows in one 4-node `small` job, ours only, on the one-node rows' problem
  files: W1 and W2 at kD = 500, W3 at kD = 100, W3 at N = 10⁶ and kD = 200 (`w1-500`, `w2-500`, `w3-100`, `w3u-200`),
  ε 10⁻³, 10⁻⁶, 10⁻⁸, at 2 and 4 nodes, at 40 × 1 and 4 × 10 per node, launches a and b.

## Read first

- `tetraleaf-validate/results/helmholtz-ch9-1a.md` §5–§7 (the seconds per case, the budget, the launch line);
  `docs/helmholtz/tasks/CH9.1a1.md`, `CH9.1c1.md` (the comparison's reading, fixed before the runs).
- `tools/helmholtz/ch9-1-runs.sh` (stages, the store, `mpi`), `ch9-1-matrix.txt`, `ch9-1c-tables.py`.
- `docs/reviews/2026-12-14-H8.md` A27 (40 × 1 under `Assigned` beats 4 × 10 at four nodes, reversing CH8.2); review
  2026-11-19 B6 (ours at the node's best split and at 1 × N).
- `tools/kathleen/README.md` (jobs, QoS, the slow nodes); `tetraleaf-validate/results/helmholtz-ch8-6.md` (H8's rows
  under `Assigned`).

## Changes

No Rust. Tools only:
- `tools/helmholtz/ch9-1-runs.sh`: `NODES` (default 1): a split's ranks are the total over `NODES` nodes, bound
  `ppr:<ranks ÷ (2 · NODES)>:socket:PE=<threads>` under Slurm; refused when the ranks do not divide. One node
  unchanged.
- `tools/helmholtz/ch9-1c-tables.py`: `splits <out-dir>` (per row and ε, each split's build + evaluation and evaluation,
  the minimum over launches a and b, the case's best marked; per split the geometric mean over the cases of its time ÷
  the case's best, the cases it is best on) and `nodes 1=<dir> 2=<dir> 4=<dir>` (per row and ε, the best split per node
  count, and the strong efficiency T₁ ÷ (n · Tₙ) of build + evaluation and of the evaluation alone, against the one
  node's best split). On `common.py`'s `compare_rows`; cases in its `selftest`.
- The report `tetraleaf-validate/results/helmholtz-ch9-1b.md`: the jobs and nodes, the launches and failures, the
  split table, the multi-node table, `compare`'s table and `notrun`'s (the reading is CH9.1c2's: no cause is written
  here).

## How the runs are read (fixed before the runs)

- **Ours per case** (row, ε, split): the smaller `build s` + `run s` (one evaluation, the second of the launch's two)
  of launches a and b; CH9.1c1's reading.
- **The node's split under `Assigned` (A27).** Over the one-node rows' `node` cases (row × ε), per split the geometric
  mean of its time ÷ the case's best and the number of cases it is best on, both on build + evaluation and on the
  evaluation alone. The split with the smallest mean on build + evaluation is "the node's best split"; splits within
  3 % of it are named a tie (Kathleen's run-order drift, CH4.3b2c §6). No library default is read on these times (the
  split is a launch setting), so B36's three launches do not bind; the reading is CH9.1c1's minimum over two.
- **The comparison** takes each case's best split (`ch9-1c-tables.py compare`, CH4.5's reading); 1 × 40 is reported
  apart as B6's 1 × N.
- **Multi-node** (labelled apart, never beside FMM3D): per row, ε and node count the better of 40 × 1 and 4 × 10 per
  node; the strong efficiency against one node's best split.
- **Dipole rows** (`dp-w1-100`, `cd-w1-100`): labelled as the reference P2P's (CH9.0c2 not merged).

## Tests that prove it

- `python3 tools/helmholtz/ch9-1c-tables.py selftest`: `splits` on made-up outputs (four splits, two ε; the best per
  case, the means, a tie within 3 %), `nodes` (the efficiency on a hand-computed case; a missing node count shown "–").
- `ch9-1-runs.sh` with `DRY_RUN=1` under a faked `SLURM_JOB_ID`: `NODES=4 SPLITS="160x1 16x10"` prints `ppr:20:socket`
  and `ppr:2:socket:PE=10` with `-n 160`, `-n 16`; one node unchanged (`ppr:20:socket:PE=1` for 40 × 1); `NODES=4` with
  `SPLITS=6x1` refused. `shellcheck`.
- The runs' own checks: every launch exits 0 or its failure is named (the dry run's known ones: none in these rows);
  each node-count's checksums for one row and ε equal across splits and node counts where the defaults resolve the same
  (rank invariance per resolved configuration, review B35), named where they differ.

## Checks

`/verify` (tools only: `shellcheck`, the Python selftests, `common.py selftest`; no crate changed); `DRY_RUN=1` of both
jobs' commands on the Kathleen login node after `sync.sh` (the remote copy's content).

## Machine runs

All on Kathleen from this branch's tree (`src/tbetcke_h-ch9-1b`), out-dirs at the root (`runs/ch9-1b/…`), never in the
tree; release builds, BLAS threads 1; the slow nodes and node-c11a-011 excluded.

1. Build, `singlenode`: `cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d --example
   helmholtz_boxes`, and `CARGO_TARGET_DIR=target/rustfft cargo build --release -p tetraleaf-validate --features
   rustfft --example helmholtz_fmm3d`.
2. One node, `singlenode`, `--time=05:00:00`:
   `EPS=T3 SPLITS="40x1 4x10 2x20 1x40" CROSS_SPLIT=2x20 REPEAT=1 TIER=1,2 IMPORT=<root>/logs/ch4-5 ROWS='^(w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|lv-w1-100|t1-w1-100|ck-w1-10|yk-w1-10|dp-w1-100|cd-w1-100|fft-w1-500)$' tools/helmholtz/ch9-1-runs.sh <root>/runs/ch9-1b/node tier`
   (`CROSS_SPLIT` the dry run's 2 × 20; the crosscheck is accuracy only).
3. Four nodes, `small`, `--time=01:30:00`, beside job 2: `EPS=T3 TIER=1 ROWS='^(w1-500|w2-500|w3-100|w3u-200)$'`
   `NODES=2 SPLITS="80x1 8x10" … <root>/runs/ch9-1b/nodes2 problems ours`, then `NODES=4 SPLITS="160x1 16x10" …
   <root>/runs/ch9-1b/nodes4 problems ours`. The oracle's cache is shared with job 2 (written through a temporary file
   and a rename) and holds these problems from the dry run.

Outputs to `~/projects/fmm-archive/kathleen/runs/ch9-1b/`; the report carries the tables only.

## Constraints and risks

- §2 constraint 1: Laplace untouched (no Rust; the tools are Helmholtz's).
- Scratch at 82 % (44 GiB free): the crosscheck's full outputs are removed after each row; the references are kept in
  the store (W1 kD = 500's about 1 GB).
- FMM3D `default` on W2 at kD = 500 runs out of memory at 10⁻³ (the H5 and HR/H0/H8 gates): known, named in the report.
- The 4-node `small` queue can wait (median 12 s, up to an hour): job 3 is independent of job 2.

## Pending runs

None. Ran on 2026-12-15 (report `tetraleaf-validate/results/helmholtz-ch9-1b.md`): Kathleen 692476 (the builds,
node-c11a-091, 126 s), 692477 (the campaign, node-c11a-091, 1 h 26 min, 1,031 launches, all exit 0), 692478 (the
multi-node rows, node-c11a-098, -099, -101, -103, 8 min 40 s, 96 launches, all exit 0), 692513 (the dipole rows again
after CH9.0c2a merged, node-c11a-091, 1 min 53 s, 48 launches, all exit 0). Outputs in
`fmm-archive/kathleen/runs/ch9-1b/`.

## Results

- The node's split under `Assigned`: 4 × 10 (geometric mean 1.070 of each case's best over 51 cases; 2 × 20 1.187, 1 × 40
  1.229, 40 × 1 1.943; no tie within 3 %), read as the plan fixed it.
- The comparison (CH9.1c1's reading, each case's best split): ours ÷ FMM3D gmean 0.53 (closest) and 0.58 (within 5 %)
  over 51 cases (the dipole rows on CH9.0c2a's SIMD P2P); 9 flagged above 1.1× (the kD = 10 rows, W4's sphere at
  10⁻³), for CH9.1c2. The first run's dipole rows (the reference P2P) were flagged at 10⁻⁸ too (1.36, 1.55); on the SIMD
  P2P 0.33–0.65.
- Multi-node: strong efficiency to 4 nodes 0.46–0.74 (build + evaluation), 0.61–0.92 (evaluation).
- Every case of ours one checksum over splits, launches and node counts; ours within ε at the samples (≤ 0.335 ε) and
  every target (≤ 0.24 ε); worst box ≤ 15.7 ε.

## Deviations

- Ours at four splits in place of #344's one (the user, 2026-12-15); the crosscheck at 2 × 20 (`CROSS_SPLIT`).
- The login node's `DRY_RUN=1` of the campaign ran the `grid` stage's import, which copied CH4.5's grid outputs into the
  store (the same files the job's stage would have copied; the import is not guarded by `DRY_RUN`).
- The dipole rows run again, ours only (job 692513), after `main`'s CH9.0c2a (#361) merged during the campaign: the
  roadmap labels them "as the reference P2P's until CH9.0c", and the SIMD P2P was there by the report. The comparison
  takes the rerun; the first run is kept and shown beside it (report §3).
- The plan's risk line on FMM3D `default` at W2 kD = 500: the matrix runs `fastker` alone there on Kathleen, so no
  `default` launch was made.

## Self-review

A subagent on the plan, the roadmap, the proposal's §2, the rules and the raw outputs: nothing blocking; every table of
the report regenerated byte for byte from the archive. Taken: one tie-break in `compare` and `splits` (the split with
more ranks, SPLITS' order; it moved four tied cases' split, no time or flag), `nodes` keyed on the code with the
evaluation's split named and the missing-count case in the selftest, `NODES` refused for other stages and for a count
that is not positive, the measures named in §4 and §5, the levels row named, 692478's time (8 min 40 s), the launch
count (606), the split summary's wording. Left: a split missing from a case shortens its mean's set (shown as "over N
cases"; none missing here).

## Open questions

None.
