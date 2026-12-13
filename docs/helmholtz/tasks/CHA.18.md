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
- `tools/kathleen/jobs/mpi.sbatch` and `correctness.sbatch` (part `mpi`): export `CARGO_PROFILE_DEV_OPT_LEVEL=1` and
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

## Pending runs
None yet.

## Open questions
None.
