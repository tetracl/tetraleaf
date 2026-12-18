---
name: next-task
description: The default development loop of the Helmholtz FMM work. Syncs the open task PRs, picks the next runnable task from docs/helmholtz/roadmap.md, plans it, implements it tests first, verifies it, logs it and pushes it as a PR. Use whenever the user says "continue", "next" or "keep going", names a roadmap ID such as CHR.2 or CH3.1, or asks what to do next.
---

# Next task

One pass takes one roadmap task as far as it can go here and leaves it as a pull request:
ready for the user's merge, or a draft that says what it waits for. The user's part is to
answer the questions this loop asks and to merge.

## Permissions

Invoking `/next-task` is the user's request to create the task's branch, commit to it, push
it, and open or update its PR (root `CLAUDE.md`, "Working agreement"). Merging, pushing to
`main`, force-pushing, rewriting history, deleting a branch and closing a PR each need a yes
in the current message. One standing yes for merging,
under "Lanes" below (the user, 2026-12-12; extended to the merged groups, 2026-12-17).

## Lanes and merging

From 2026-12-18 the open tasks run as **merged groups in three lanes** (the roadmap's "The merged
groups"; the user, 2026-12-17), under the rules below. A lane takes the next group of its own row of
that section's "Order and lanes", after finishing its work in flight as it is. A group is one branch
(`tbetcke/h-group-<letter>`), one plan file (`docs/helmholtz/tasks/group-<letter>.md`), one progress
entry and one PR that ticks every member's line; `/next-task group-<letter>` names one. Its plan takes
every member's *Done when* and settles every member's questions by the recommended option, before the runs. "One timing
campaign per milestone" below reads "one per group and machine". **Machine slots** are kept in the
slot ledger below; locust has one holder at a time, Kathleen's exclusive nodes let several lanes' jobs
run at once.

Three rules keep a long-running lane safe across context summaries and restarts (the user,
2026-12-17: "yes, do both and handle the restarts via rex"):

- **Checkpoints in the group's plan.** After each member done, each decision taken and each run
  submitted or finished, update `docs/helmholtz/tasks/group-<letter>.md`: "Members" (each done, in
  progress or next, with its commits), "Decisions taken as recommended", and "Pending runs" (machine,
  Slurm job ID or locust PID, output path, what waits on it). Commit and push it. The plan file and the
  branch alone must be enough to resume; a session after a summary or a restart resumes from them (step
  0), never from its memory of the conversation. A lone task (CHA.19, CH7.7, CH9.1d) does the same in
  its plan file.
- **The slot ledger** `/Volumes/data/agentt/projects/fmm-slots.md`, outside every worktree and outside
  git, is the record of who holds a machine; messages are only a courtesy. One line per hold under
  "Holds": `<machine> | <session name> | <task or group> | <what runs> | <since> | <expected end>`, and
  a "Queue" for locust. Before a timed run read it. locust: take it only when no line holds it (or the
  holder hands it over by message), add your line, remove it when the run ends and message the first
  lane queued. Kathleen: add a line per campaign and remove it at the end; jobs on other nodes may run
  beside it. Edit only your own lines, in one short read-and-write; date times as
  `YYYY-MM-DD HH:MM`. A hold past its expected end by more than a few hours: message its holder
  before taking the machine.
- **Restarts at group boundaries.** When a group's PR is merged (or a lone task's), the lane writes its
  handoff memory as before, messages the coordinating session (named in the ledger's header) "group
  <letter> merged (#<n>), next <group>", and stops: it takes no next group itself. The coordinating
  session ends it (`/exit` in its Rex pane) and starts a fresh one in the lane's worktree through Rex:
  `claude -n fmm-lane-<lane> --permission-mode auto "/next-task group-<next>"`. The new session reads
  the rules, the roadmap and the plan files as any first pass does.

The open milestones ran in three lanes until H9.G (the roadmap's "The plan to H9.G"; the user,
2026-12-12), and on 2026-12-17 the priority list after H9 ran in one session.
Every session runs on the development Mac and drives locust and Kathleen through `tools/` (the
user: "I can only run it on the Mac").

- **By name.** A session is started with a task or group of its lane (`/next-task CH7.2`,
  `/next-task group-b`) and stays in that lane. Without a name, say which group each lane has next
  and ask.
- **Its own PRs.** Step 1 covers `main`'s CI and the PRs of this lane's tasks. Another lane's
  failing, commented or pending PR gets one line in the report and is left alone.
- **Its own worktree.** One worktree per lane, with its own `target/`: never point
  `CARGO_TARGET_DIR` at a directory another worktree builds into (two worktrees on one target
  directory replace each other's binaries, and cargo runs the stale one). A worktree cannot
  check out `main` while another holds it: in steps 0 and 4, `git fetch origin` and
  `git switch -c tbetcke/h-<id> --no-track origin/main`.
- **Heavy checks on the lane's machine.** Three lanes share the Mac's 12 cores and 24 GB. The
  Kathleen lane runs `/verify`'s workspace checks as `check.sbatch` and `mpi.sbatch`, the locust
  lane through `tools/gh200/remote.sh`; the Mac keeps `cargo fmt`, the checks of the crates the
  task touched and the Mac lane's own. The report says where each check ran. Long locust runs
  start detached; a session waiting in `submit.sh` or `remote.sh` stops if the Mac sleeps.
- **No timed run on the M6** (the user, 2026-12-12: "All timed runs should be outside the M6"):
  D9 and every timing on locust and Kathleen. Correctness tests on the M6 stay, Metal's
  included.
- **One timing campaign per milestone** (CH8.2 for H8, CH7.6 for H7): the tasks before them
  prove correctness, bits and memory and leave their times to the campaign. D9 stays in the
  task that changes Laplace's code.
- **The roadmap and the log.** Only the Kathleen lane rewrites the roadmap's Status paragraph
  (step 8); the other lanes tick their lines and append their progress entry. Before marking a
  PR ready, merge `origin/main` into the branch (never a rebase: a force-push needs a yes) and
  resolve `roadmap.md` and `progress.md` by keeping both sides. `main` requires an up-to-date
  branch, so another lane's merge means this merge and a new CI run.
- **Merging.** A PR that ends with no question for the user and no pending run is merged by its
  session (`gh pr merge <n> --merge`) once every job of its latest CI run is green, not only
  the required `run-tests`, or skipped by the `changes` job (a pull request of documentation
  alone, the kernel and SIMD tests where their crates did not change; root `CLAUDE.md`,
  "Checks"), and the branch holds `origin/main`. Under the merged groups a PR asks no question
  (the rule below), so only a pending run holds it. Nothing else of "Permissions" changes.
- **Every question takes the recommended option; the lanes run autonomously** (the user,
  2026-12-17: "whenever the agents have questions about the implementation the recommended option
  should be chosen", then "choice of recommended option should be interpreted broadly. the
  remaining implementation steps should be able to run autonomously"). No question goes to the
  user and no work waits for an answer: the approach, splits, API shapes, dependencies, changes on
  Laplace's paths and to `tetraleaf-plan`'s interface, new output bits and defaults (Laplace's
  under constraint 1 included, with its D9 runs and bit checks still done), a member's *Sign-off*,
  closing a roadmap task, a check CI loses (CHA.19), a CONVENTIONS change (made as the convention
  rules say, `CONVENTION_VERSION` with it), a departure from an acceptance criterion or a decision
  where the evidence calls for one. The plan names the options and takes the recommended one; the
  roadmap's decision table, the plan and the PR's "Decisions taken as recommended" record it as
  `<question>: <option> (recommended; standing rule, 2026-12-17)`, so the user can read and revert
  it after the merge. Where a run refutes a recommended option, take the measured one and say so.
  Unchanged, because they are limits or actions, not questions: no timed run on the M6; Kathleen
  jobs within `tools/kathleen/README.md` (at most 4 nodes); one campaign per machine at a time;
  and the yes that force-pushing, rewriting history and closing a PR need.
- **Questions first.** A default gets its decision rule in the plan, before its runs (step 3's
  last rule). Where a lane's plans are written ahead, their questions go to the user in one
  batch.

## 0. Orient

- Read root `CLAUDE.md`, the last three entries of `docs/helmholtz/progress.md` and
  `docs/helmholtz/roadmap.md` (its rules, the decisions, the tasks). Keep
  `docs/design/helmholtz-fmm-proposal.md` at hand: §2 (constraints) always, §10 for the
  task's acceptance, and the sections the task cites.
- `git fetch origin`. If the working tree has changes: on a `tbetcke/h-*` branch this is an
  unfinished task, so resume it where its plan file (`docs/helmholtz/tasks/<ID>.md`) and the
  commits show it stopped; on any other branch stop and ask (never stash or discard work).
- Otherwise `git switch main` and `git pull --ff-only`.

## 1. Sync the open task PRs

First `main`'s CI: `gh run list --branch main --limit 5`. Report every job that failed or
was cancelled since the last pass (`gh run view <id> --json jobs`). A job cancelled by its
`timeout-minutes` is a defect of its own: say so and propose a separate small fix before
the next task is taken. A cancellation on `main` after a merge is seen by no other step.

Then `gh pr list --state open --author "@me" --json number,title,headRefName,isDraft,url`,
the branches `tbetcke/h-*`. For each, in roadmap order:
(under "Lanes": this lane's only)

1. **CI failing** (`gh pr checks <n>`): fixing it is this run's task. Switch to its branch,
   fix, `/verify`, push, update the PR, and go to step 10.
2. **Review comments from the user not yet answered** (`gh pr view <n> --comments` and
   `gh api repos/{owner}/{repo}/pulls/<n>/comments`): addressing them is this run's task, in
   the same way.
3. **Draft waiting for machine runs** (its plan's "Pending runs"): check each job. Kathleen:
   `tools/kathleen/remote.sh 'sacct -j <id> --format=JobID,State,Elapsed'`; locust: the log
   the plan names. Finished: fetch the output, write the results into the report, check the
   acceptance again, update the plan and the progress entry, push, and if nothing else is
   pending `gh pr ready <n>`. Still queued or running: note it and go on.
4. **Draft waiting for a sign-off**: if the roadmap's decision table or the user's message
   now has the answer, record it (step 2's wording) on that branch, push and mark it ready.
5. **Ready and green**: it waits for the user's merge. Compare each job's time on its
   latest run with the job's `timeout-minutes` (`gh run view <id> --json jobs`: `startedAt`
   and `completedAt`); above about two thirds of the limit, note it in the PR and propose
   raising the limit.

Merged PRs need no bookkeeping: their roadmap tick and progress entry were part of them. If
item 1 or 2 applied, that was this run's task: stop at step 10 after it.

## 2. Pick

- If the user named a task or group, take it; if its *Needs* are not met, say which and ask.
- Under the merged groups (from 2026-12-18), take the next group of this lane's row in the
  roadmap's "Order and lanes" that is runnable (no branch or open PR, every member's *Needs*
  outside the group met); "task" below reads "group" for it.
- Otherwise take the first task in roadmap order that is runnable (the roadmap's "How
  `/next-task` reads this file"): open, no branch or open PR, every task in *Needs* ticked on
  `main`, every decision in *Needs* signed off, and D0 signed off.
- If the first task in order waits only for decisions, ask the user for them now: one
  question per decision, the proposal's recommendation first, then the alternatives §12
  names. Record each answer in the decision table as
  `signed off <YYYY-MM-DD>: <the answer as given>`, never stronger than what the user said;
  commit it on the task's branch (step 4). Then take that task.
- If nothing is runnable, say which PRs to merge, which decisions to take or which runs to
  wait for, and stop.
- **Size.** Size alone no longer splits a task or a group (the user, 2026-12-17: PRs may be much
  larger than before). Split only where a sign-off or a machine run would otherwise hold work that
  need not wait for it: lettered sub-tasks in the roadmap, each with *Done when* and *Needs*; commit
  the split on the branch and take the first. Keep a large PR reviewable by its commits: moves
  apart from changes, one member's change apart from another's.

Say in one line which task you take and why it is next.

## 3. Plan

If the task's roadmap text cites a review ("review <date>, <ID>"), read that finding in
`docs/reviews/<date>-<milestone>.md` first, and check it against the tree as it is now: a
finding is a reviewer's claim from that date, and its line numbers move. A task of the
section "Architecture and cleanup (HA)" (CHA.<n>) has no proposal §10 entry and no issue:
its acceptance is the roadmap's *Done when* with constraint 1, and its PR has no `Part of`.

Write `docs/helmholtz/tasks/<ID>.md`:

```
# <ID> <title>

Started <YYYY-MM-DD> on `tbetcke/h-<id>`. Roadmap: <the line>. Proposal: §10 <ID>; §…

## Goal
<one sentence>

## Acceptance (proposal §10, verbatim)
<the criterion>

## Read first
<files, sections, code>

## Changes
<crates and files; public API; tables; conventions (none, or a proposal for sign-off); a report
script's imports from `tools/helmholtz/common.py`>

## Tests that prove it
<each against its trusted path (fixtures, identities, tetraleaf-ref, the direct sum, FMM3D
fixtures, the one-rank run), with the tolerance or bit identity, threads and ranks>

## Checks
<`/verify`, and this task's own commands>

## Machine runs
<machine, command, what it decides; or none>

## Constraints and risks
<the constraints of proposal §2 that bind; the effect on Laplace>

## Pending runs
<filled in step 6>

## Open questions
<filled when they arise>
```

Nine rules for "Tests that prove it", "Machine runs" and "Changes" (the first two from the H6 gate,
`docs/helmholtz/gates/H6.md` §7, the third from the H4 gate, `gates/H4.md` §8, the next two from the
H2 gate, `gates/H2.md` §8, the next three from the H5 gate, `gates/H5.md` §8 and §0.9, the last from
the H7 gate, `gates/H7.md` §8):
- **A wider scope widens the verification set.** If the task lifts a bound, widens a default
  or moves a rule's range (a tolerance, a degree, a κ limit, a machine class), list the cases
  that earlier sign-offs or reports left out for the old scope ("left to Rotation", "not
  run", "excluded"; search the progress entries and reports of the tasks it builds on), and
  put them in the plan's runs, or record why each is not needed. CH6.1e's sign-off left the
  large cases out at 10⁻⁸ because Rotation ran there; CH6.1g and CH6.1h put waves there and
  did not bring them back, and the gate had to.
- **Pair evidence and FMM evidence, both.** A numerical rule (a quadrature, a precision, a
  degree, a count or a reach) changes only on both measures: the worst case per pair or per
  domain over everything the rule covers, and the FMM's errors on the cases. A study on one
  measure may recommend; the other confirms before the PR asks to adopt it. CH6.1f's pair
  chain recommended iprec 2 at 10⁻⁷ and the FMM refuted it (CH6.1g); CH6.2e's FMM held at
  reach 4.5 and the worst pair refuted it (CH6.2g).
- **A bound is checked on the worst case the record names.** Where the task states or gates
  a bound (an error, a worst box, a ratio), its runs include the density, workload or
  distribution that the record calls worst, over the bound's whole range, or the report says
  it did not run them. CH4.3c3 named the constant density the worst; CH4.4a and CH4.4b ran it
  only to kD = 100 and stated the worst box within D1 without it; the H4 gate's run found W2
  with it outside ε at kD = 500 (review 2026-11-24, M15).
- **A default that changes re-opens the calibrations made under it.** If the task changes a
  default (an M2L choice, a cost model, a rule), list in the plan the calibrations whose
  fitted constants were measured under the old default (a degree rule fitted under one M2L, the
  near rules' constants under one cost model, a crossover at one degree), and say in the report
  whether each still binds. If one may not, the PR asks whether to recalibrate, as a question
  for sign-off, or the roadmap gets the task. CH2.3d1 and CH2.3d2 fitted Yukawa's degree term
  with RCR on every level; two days later CH2.1d3b put the waves on its binding levels, the
  worst-case stage showed the improvement (86.5 → 0.22 ε at the same degrees), and nobody asked
  whether the term still had to cost 1.16× (review 2026-12-03, A14; CH2.3f). The same task reruns,
  or names as not rerun, every case the last gate ran under the old default for "the defaults on
  the cases they now cover": CH5.4b2 changed complex k's default, and the H5 gate's second run had
  to repeat the first run's W3 and W4 matrix and CH5.3's FMM3D crosscheck under the new one.
- **A rule that reads the machine class runs its worst cases on every class.** Where a
  default's choice depends on `Isa` (Batched's crossover, the time rule, the waves' cost model,
  the near rules' constants), the errors depend on the class too, not only the times. The
  worst-case runs go on each class of record: AVX-512 (Kathleen), NEON (locust; the M6 takes
  NEON's constants) and AVX2 (Kathleen, with the harness naming the ISA). Where one cannot run,
  the report names it and its bound is stated per class. The same W1@16 case gave 36.05 ε on
  AVX-512 and 0.32 ε on NEON, and AVX2's choices never ran on the worst trees (review
  2026-12-03, A16; review 2026-11-25, M19 at the H4 gate).
- **A fitted rule's verification runs where its form changes, and states its range.** Where a
  rule is fitted at points (decades of Im kD, of κD, of ε), its verification runs the midpoints
  between fit points where the fit changes form (a ramp's knee, a cap's onset); where a model of
  the need exists, the model chooses them. The report states the verified range. CH5.1b fitted the
  complex-k term at Im kD 1, 10, 30, 100, 300, CH5.2 added 3 and 10, and the linear ramp missed
  the exponential need at Im kD 6–7, which no grid ran (review 2026-12-06, M28; CH5.4).
- **A default that hides a range leaves the setting that reaches it to be checked.** When a
  default makes a configuration unreachable (pruning hiding strongly damped levels), one check
  runs the public setting that reaches it, at the range's edge, for finite output and the
  target. Complex k with pruning off returned NaN at Im kD ≥ 800, silently, and the same NaN
  was reachable under the defaults where the leaves stop the pruning (the H5 gate's G1; CH5.5).
- **A calibration states how it reads its pass before its runs.** The plan says which default
  counts, which measure (samples, every point, worst box) and which margin decides "the need"
  or "within target"; a change of reading after the data is a deviation in the record, with the
  margin it gives. CH5.1c1, CH5.1c2 and CH5.4b1 each set their reading after the data (review
  2026-12-06, A19; review 2026-12-08, A21).
- **A plan that fixes how data moves states its modelled transfer per evaluation.** Where the
  plan decides where data lives or how it crosses between host and device, or between ranks or
  nodes (a residency, a copy per call, an exchange), "Changes" states the bytes moved per level
  call and per evaluation against the kernel's work there, so that the choice is priced when it is
  made. CH7.1a's plan chose per-call host-store regions on correctness grounds, before any timing;
  CH7.6 found them the device's main cost (its evaluation 1.18× the host's 1 × 72; review
  2026-12-16, A30).

Stop and ask, with the plan, before going on if the plan (under "Lanes", none of these stops
the work: each takes the recommended option and is recorded):
- changes code on Laplace's paths (constraint 1 of proposal §2: the host drivers, tables and
  layouts, `tetraleaf-simd`, `tetraleaf-kernels`' Laplace kernels, `tetraleaf-octree`, `tetraleaf-plan`) or a
  Laplace default;
- changes `docs/CONVENTIONS.md` (only CH1.1 does, and only as a proposal for sign-off);
- adds or moves a dependency or a pin;
- changes `tetraleaf-plan`'s interface;
- departs from the proposal's acceptance criterion or from a signed-off decision;
- needs a larger Kathleen job than `tools/kathleen/README.md` allows.

Otherwise go on without asking.

## 4. Branch

`git switch -c tbetcke/h-<id>` from `main`, the ID lower-cased with dots as dashes
(`tbetcke/h-chr-2`, `tbetcke/h-ch3-1a`); a merged group's `tbetcke/h-group-<letter>`, its commits
`Helmholtz group <letter> (<member ID>): …`. Commit the plan, and any decision or split, as
`Helmholtz <ID>: plan` (`Helmholtz group <letter>: plan`).

## 5. Implement

- Tests first: the plan's tests, failing for the right reason; then the code until they
  pass. Never weaken, skip or delete a test to get green; if one seems wrong, say why and ask.
- Root `CLAUDE.md`'s working rules: `cargo fmt --all` after every Rust edit; numeric code
  generic over `T: RealScalar`; no allocation in hot loops; `unsafe` only where allowed;
  every public item documented; crate `CLAUDE.md` tables updated.
- A crate `CLAUDE.md` gains a rule, a check or a one-line pointer (the module docs, the task
  record), never the task's narrative: the history goes to `docs/helmholtz/tasks/<ID>.md` and
  the progress entry. The harness loads only the first part of a long file: at the H2 gate
  `tetraleaf-exec/CLAUDE.md` (1,915 lines) was cut at line 1,703, past its "Before finishing"
  checks and "Test oracle" (review 2026-12-03, K11; CHA.9a). When a file is shown truncated,
  read the rest with an offset before relying on it.
- A new test that runs more than a few seconds goes into the test executable of its
  family, or a new executable of the family, not the largest one. `tests/helmholtz_fmm.rs`
  reached 6,979 lines behind one `#[test]` (130 s at opt-level 1), where a failure hides every
  later check (review 2026-12-03, T2; CHA.8a). A new MPI executable is registered in
  `.github/scripts/run-mpi-tests.sh`'s list, CI's MPI jobs and the root `CLAUDE.md`.
- Small steps that build, each committed as `Helmholtz <ID>: <what>`.
- Spikes (H0) go in `spikes/<name>/` with a `SPIKE_REPORT.md`, as members of the spikes'
  workspace (`spikes/Cargo.toml`, `spikes/README.md`), never of the root's; S9 has a
  `[workspace]` table of its own (listed in the spikes workspace's `exclude`) so FFTW enters
  neither lock file.
- Measurements: release builds, the BLAS thread variables at 1, the machine and ranks ×
  threads named (on Kathleen also the nodes, binding and job id), no timing asserted in a
  test; the report at the path the plan names (`tetraleaf-validate/results/helmholtz-<id>.md`
  unless the task says otherwise).
- On Kathleen, one setting per launch for any time a decision rests on: the same setting runs
  1.09–1.20× slower the second time in a launch there, undiagnosed (CH4.3b2c §6; review
  2026-11-24, B12; CH4.3f diagnoses it). Accuracy and checksums may share a launch.
- A default read on times runs at least three launches per setting, so that a setting's median is
  not the mean of two: CH8.2's and CH8.6b's pairs held one 11.8 % outlier and a 10.7 % spread (review
  2026-12-14, B36).
- A run that claims "the defaults" runs the library's every setting: `helmholtz_fmm3d --settings
  defaults` (`H_SETTINGS=defaults`), or `helmholtz_boxes --m2l defaults` with every setting the
  harness keeps its own named (`--pruning default`: its pruning is off unless told), or the report
  lists the settings the harness overrides. The H5 gate's first M6 pass claimed the defaults and
  ran without pruning (G2).
- Every error column names its measure: the samples, every point (against which reference), or
  the samples plus two targets per box (`helmholtz_boxes`' "all targets" above `--full-max`), and
  every worst box the same. A conclusion compares one measure: the record compared 61.6, 76.3 and
  86.3 ε across two box measures (review 2026-12-06, B24), and CH5.4b2's "all targets" 1.01–1.09 ε
  read 0.35–0.37 ε over every point (review 2026-12-08, B27).
- A new report script in `tools/helmholtz/tasks/` imports the shared `tools/helmholtz/common.py`
  (CHA.10a; the import recipe in its docstring) for what it holds rather than defining its own:
  `cells`, `number`, `tables`, the parsers of `helmholtz_accuracy`, `helmholtz_boxes` and
  `helmholtz_fmm3d compare`, `bold`, `gmean` (review 2026-11-24, K2: 69 scripts, fourteen with
  their own `cells`). What two scripts need beyond it goes into it, with a case in its `selftest`.

## 6. Verify

Run `/verify` with this task's plan. Machine runs go through `tools/`: locust
`tools/gh200/sync.sh`, then `tools/gh200/remote.sh '<command>'`; Kathleen
`tools/kathleen/sync.sh`, then `tools/kathleen/submit.sh <job>` (never on the login node);
Metal on the M6 outside the sandbox. No timed run on the M6 ("Lanes"; before 2026-12-12: ask the user
first, they run other jobs on it). Run long jobs in the background and keep working.
A run that has not finished when the rest is done goes under "Pending runs" with machine,
command, job id and what it decides. Never report an unrun check as passing.

## 7. Self-review

Give a subagent the plan file, the proposal's §10 row and §2, and the branch name, not your
summary. It checks that every acceptance item has a test or a recorded run that shows it,
that the change stays in scope, that constraint 1 holds where Laplace is touched, and the
rules of root `CLAUDE.md`. Fix what blocks; list the rest in the PR text.

## 8. Record

On the branch:
- tick the task in `docs/helmholtz/roadmap.md`, adding the report's path, and cut its line to
  two or three lines: the result, the report or record, the sign-offs in the user's words.
  The plan's detail lives in the record, the history in the progress entry; a ticked line
  is not a log (the H6 gate condensed H3's and H6's);
- when the task is the last open sub-task of a parent line (CH8.1 with CH8.1a–d), tick the parent
  too, with one line naming its sub-tasks: CH8.1 stayed open two days after its text said it was done
  (review 2026-12-14, G4);
- rewrite the roadmap's status line to the current state, one short paragraph: the date,
  the milestones closed, the task just done, what comes next. Rewrite it, do not append (under "Lanes", the Kathleen lane only);
- give every follow-up that a sign-off or the work creates ("a follow-up before H4", "left
  to CH4.3") a roadmap line in the same PR: a new task with *Done when* and *Needs*, or a
  sentence in the task it belongs to. The progress entry's follow-ups name that line. A
  follow-up that names another task ("relevant to CH2.3") becomes an "Also" on that task's
  line, and a decision signed off with "a later task" gets that task now, named in the
  decision table (the H1 gate: CH1.3c's finding never reached CH2.3, D5's dipole task never
  existed). A new task off the priority list goes into its milestone but not into the gate
  line's *Needs*, which names the gate's components and the tasks on the list (the H4 gate).
  A new task outside the proposal's §10 (not a sub-task of one of its rows) names the §10 row to add
  as a question for sign-off, or says why none is needed: CH9.0 and CH9.1 lived only in the roadmap
  until the H9 gate added their phase (G11);
- a deviation that drops a measurement (a run, a column, a split of a time) names the task line
  that asked for it and gives it an owner: this task's report with a reason, or a roadmap line in
  the same PR. CH7.2's line left "the cost per pair" to CH7.6; the device P2P's asynchrony left
  CH7.6's leaf step one sum, and its deviation did not say what CH7.2 had left to it (the H7 gate's
  G6, `gates/H7.md` §8);
- append to `docs/helmholtz/progress.md`, using its template;
- where the work shows the proposal wrong, do not edit it silently: put the correction in
  the PR as a question for sign-off;
- when a signed-off answer amends the proposal, edit it in the same PR with an inline
  "(amended at <ID>)" and a line in its Appendix A. That includes an answer worded "for the
  proposal's next draft": nothing waits for a later draft (the H1 gate applied CH1.4's
  question 3, signed off three weeks before). The Appendix A line reads "Amended at <ID>,
  <YYYY-MM-DD>", the report, the PR and the user's words, and the sections changed. CH0.4, CH6.2h, CH6.1g and
  CH6.1h amended it inline only, and the H6 gate added their lines.

Commit as `Helmholtz <ID>: roadmap and progress`.

## 9. Push and the PR

`git push -u origin <branch>`. Write `target/pr-<id>.md` (ignored by git): the title
`Helmholtz <ID>: <title>`; a summary; the acceptance items, each with the test or run behind
it, ticked; the checks with their commands and results; the pending runs; the questions for
sign-off, numbered; the decisions taken as recommended ("Lanes"); the effect on Laplace; the files and crates touched; and a last line
`Part of #<n>`, the milestone's issue (`python3 tools/roadmap/sync_issues.py --issue-of
<ID>`; tools/roadmap/README.md), which ticks the task when the PR is merged.
`gh pr create --base main --title "…" --body-file target/pr-<id>.md`, with `--draft` while a
run is pending or a sign-off or open question blocks. An existing PR is updated with
`gh pr edit <n> --body-file …`.

## 10. Report and next

A few lines: the task and its PR (ready, or draft and why); checks run and pending;
questions waiting for the user; the open task PRs and their states; the next runnable task.
If every task of a milestone that is on the priority list, and every gate component, is
ticked on `main` and its gate line is open, suggest `/milestone-gate <milestone>`, naming the
milestone's open tasks off the list.
