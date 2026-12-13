# CHA.18 `helmholtz_m2l` above four ranks per node

Started 2026-12-13 on `tbetcke/h-cha-18`. Roadmap: "CHA.18 `helmholtz_m2l` above four ranks per node" (added at
CH8.1b). Proposal: none (a task of "Architecture and cleanup (HA)": its acceptance is the roadmap's *Done when* with
constraint 1; no issue, no `Part of`).

## Goal
`helmholtz_m2l` passes at 8 and 80 ranks on Kathleen under the default tables per node, and Kathleen's MPI jobs build the
list at CI's opt-level 1, so that the gate run of HR, H0 and H8 runs the whole list at 8 and 80 ranks.

## Acceptance (the roadmap's *Done when*, verbatim)
"the check counts the node's parts (summed over its ranks) or names `PerRank`, as CH8.0d did for the octave;
`helmholtz_m2l` passes at 8 and 80 ranks on Kathleen; `mpi.sbatch` builds at CI's opt-level 1 (or names its timeout per
executable)."

## Read first
- `tetraleaf-exec/tests/helmholtz_m2l.rs`, `check_table_store`: "the defaults" builds with `HelmholtzFmmBuilder::new`,
  so `NodeTables::Auto`, per node above one rank per node (CH8.0d). Under `PerNode` the RCR tables are built by every rank
  of the node a share (CH8.0c3, `node_tables.rs`: "The tables' report counts this rank's share"); with a store each rank's
  store holds its share. At 8 ranks per node rank 7's share is empty, and the cold run asks every rank for `built() > 0`.
  The rank-local equalities (`built + reused == parts`, the store's bytes, warm `built == 0 && reused == parts`) hold for
  an empty share too, since the share is the same in the three runs (one k, one plan).
- CH8.0d's record (`docs/helmholtz/tasks/CH8.0d.md`, "Found by the tests under the new default"): the octave named
  `PerRank`; the per-node store on one k is `helmholtz_node`'s `check_fill_store`.
- `tools/kathleen/jobs/mpi.sbatch` and `correctness.sbatch`'s part `mpi`: both build `run-mpi-tests.sh`'s list in the
  dev profile at opt-level 0 (CI: opt-level 1 and `line-tables-only` since 2026-10-31 and 2026-12-12). CH8.1b's job 690875
  found `helmholtz_m2l`, `helmholtz_near` and `helmholtz_yukawa` over RUN_TIMEOUT's 900 s at opt-level 0; CH8.1b and
  CH8.1d passed `CARGO_PROFILE_DEV_OPT_LEVEL=1` by hand with `RUN_TIMEOUT=1800`. Both write the list to
  `target/mpi-executables.txt`: two jobs in one tree race on it (CH8.1b's 690871 and 690874).

## Changes
- `tetraleaf-exec/tests/helmholtz_m2l.rs`, `check_table_store`: under "the defaults" the cold run's check that the store
  built something counts the node's parts: `built()` summed over the ranks of the node (`tetraleaf_node::Node::split`, an
  all-reduce on its communicator) above 0 where the FMM resolved `PerNode`, each rank's own where it resolved `PerRank`
  (Rotation names `PerRank`, so its check is unchanged). The rank-local equalities stay. The check asserts which setting
  the defaults resolved (`PerNode` exactly when some node holds more than one rank: `ranks_per_node`, the largest node's
  agreed count), so the branch taken is the one meant.
  The doc comment says so. No library code changes.
- `tools/kathleen/jobs/mpi.sbatch` and `correctness.sbatch` (part `mpi`), after the runs also `submit.sh` and
  `mpi.sbatch`'s `--time` (Results): export `CARGO_PROFILE_DEV_OPT_LEVEL=1` and
  `CARGO_PROFILE_DEV_DEBUG=line-tables-only` unless the submission sets them (CI's build), into `target/opt1` (an
  opt-level 0 build in the same tree, `check.sbatch`'s, would re-link the examples the job launches; the self-review's
  finding); the list file per job (`target/mpi-executables-$SLURM_JOB_ID.txt`). `launcher.sbatch`'s header (it builds its
  own example). RUN_TIMEOUT by the rule below. Their header comments and
  `tools/kathleen/README.md` (the jobs table, "Timeouts", the correctness job's table) say so.
- Public API, conventions, dependencies, `tetraleaf-plan`: none.

## Tests that prove it
- `helmholtz_m2l` at 1, 2, 4 ranks on the M6 (opt-level 1): unchanged outcome (`PerRank` at 1, `PerNode` at 2 and 4, where
  every share is non-empty), so the changed check still passes where it passed.
- `helmholtz_m2l` at 8 ranks on one Kathleen node and at 80 ranks on two (opt-level 1): passes, the first runs above 4
  ranks of the checks after `check_table_store`. Should one of them fail, it is this task's to fix the same way (a check
  written for one rank per node), or a library defect to report as a question.
- The whole MPI list at 1, 2, 4, 8 and 80 ranks on Kathleen with `mpi.sbatch` as changed (no exported variables): every
  launch passes; the job's output shows the build at opt-level 1.

## Checks
`/verify` for a test-only change of `tetraleaf-exec` and a tools change: on the M6 `cargo fmt --all`, `cargo clippy -p
tetraleaf-exec --all-targets -- -D warnings`, `helmholtz_m2l` at 1, 2, 4 (opt-level 1, `run-mpi-tests.sh` with
`MPI_TESTS_ONLY=helmholtz_m2l`). On Kathleen (the lane's machine): `mpi.sbatch 1 2 4 8 80` on 2 nodes (the whole list);
`check.sbatch root strict` is not needed (no library code; Clippy of the test file on the M6; CI runs the rest).

## Machine runs
Kathleen only, correctness, no timing decides anything:
1. `MPI_TESTS_ONLY=helmholtz_m2l` `mpi.sbatch 8 80` on 2 nodes (`test`, `--time=01:00:00`, the QoS's limit): the fix at
   8 and 80, and the later checks. Open MPI maps by slot, so the 8 ranks share the first node.
2. `mpi.sbatch 1 2 4 8 80` on 2 nodes (`small`, `--time=03:00:00`): the whole list at opt-level 1 (`RUN_TIMEOUT=1800`
   exported for the times; submitted before the target directory changed, so into `target/`).
3. `mpi.sbatch 1 2` on one node (`singlenode`), the final script with nothing exported: the build into `target/opt1`.

**The timeout's reading, set before the runs:** RUN_TIMEOUT's default stays 900 s if every launch of run 2 takes at most
600 s (two thirds of it, the project's margin for CI limits); otherwise the default becomes the next multiple of 300 s at
or above 1.5 × the slowest launch, and the job's `--time` is checked against the sum. The report lists each executable's
slowest launch.

## Constraints and risks
- Constraint 1: no file of Laplace's paths; the tools change only how the MPI list is built (CI's profile), not what it
  runs. No Laplace output can change.
- The check must fail on every rank or none: the node sum is an all-reduce on the node's communicator (every rank of the
  node), then `everywhere` over the world, as before.
- `Node::split` is a collective (`MPI_Comm_split_type`): it runs on every rank, outside any branch.

## Results
- **The check.** `check_table_store` counts the cold build's parts over the node under the tables per node; the
  rank-local equalities stay, and the resolved setting is asserted. No other check of `helmholtz_m2l` asserts a rank's
  share (the self-review read them all: the rest name `PerRank` or assert agreed or summed values).
- **The M6** (opt-level 1, `HWLOC_COMPONENTS=-darwin`, oversubscribed by slot): `helmholtz_m2l` passed at 1, 2, 4 ranks
  (60.8, 58.9, 58.5 s) and at 8 ranks on the one node (72.0 s), where `main` fails (the empty share).
- **Kathleen**, Open MPI 4.1.6, `mpirun --bind-to core`:
  - job 691339 (`test`, node-c11a-[026,031], a204b943): `MPI_TESTS_ONLY=helmholtz_m2l mpi.sbatch 8 80` (opt-level 1,
    `RUN_TIMEOUT=1500`): passed at 8 ranks (208.2 s, on the first node, Open MPI's mapping by slot) and at 80 (227.5 s),
    the executable's checks after `check_table_store` their first runs above 4 ranks;
  - job 691338 (`small`, node-c11a-[037,097], a204b943, `RUN_TIMEOUT=1800` exported for the times): `mpi.sbatch 1 2 4 8
    80`, the whole list (17 targets) at opt-level 1, 85 of 85 launches passed in 2,985 s after a 161 s build (52 min);
  - job 691340 (`singlenode`, node-c11a-009, 12901f5c, the final script with nothing exported): `mpi.sbatch 1 2` built
    into `target/opt1` (the job's line "dev profile: opt-level 1, debug line-tables-only, into target/opt1; RUN_TIMEOUT
    900 s"), 34 of 34 launches passed.
- **The timeout** (the plan's reading): the slowest launch of 691338 is `helmholtz_m2l` at one rank, 250.5 s (then
  `helmholtz_yukawa` at 1, 237.0 s; `helmholtz_fmm` at 1, 86.0 s; `mpi_exec` at 80, 55.3 s; `helmholtz_near` at 80,
  38.4 s; every other below 30 s), within 600 s: RUN_TIMEOUT's default stays 900 s. The sums per rank count: 696, 646,
  535, 504 and 602 s at 1, 2, 4, 8 and 80 ranks. So `mpi.sbatch`'s default run (1, 2, 4, 8 on one node) is 2,381 s plus
  the build, 71 % of its hour: its `--time` is now 1 h 30 (`singlenode` allows 6 h), and the `test` examples (at most an
  hour there) name `--time=00:30:00` (root `CLAUDE.md`, the README). `correctness.sbatch`'s part `mpi` (2, 4, 8, 80:
  2,287 s plus the build, about 41 min) leaves too little of `test`'s hour for `invariance smoke`: the README now submits
  it alone (the gate run of HR, H0 and H8).
- **`submit.sh`**: a submission whose `--time` exceeded `test`'s limit stopped without a word (`set -e` on the
  command substitution, sbatch's error to `/dev/null`); it now prints sbatch's last line ("Job violates accounting/QOS
  policy …", checked by hand) and exits 1.

## Self-review
By a subagent (the plan, the roadmap line, §2, the branch): nothing blocking. Should-fix taken: run 2's `--time` named
(it was submitted with 3 h), the opt-level 1 build into a target directory of its own (`target/opt1`: an opt-level 0
build in the same tree re-links the examples the list launches). Nits taken: the README's and the job's wording of the
opt-level 0 timeouts, `correctness.sbatch` echoes its profile, `launcher.sbatch`'s stale header, the plan's "some node";
the 8-rank launch's placement stated (Open MPI by slot; the M6's 8 ranks share one node by construction). Noted: the
per-job list files stay in `target/` (removed with it).

## Pending runs
None.

## Open questions
None.
