# CH9.1c2 The report from the campaign

Started 2026-12-16 on `tbetcke/h-ch9-1c2` (the user's `/next-task CH9.1c2`, in the locust lane's worktree: the lane
finished at H7.G, the Mac lane's worktree holds CHA.5f). Roadmap: "CH9.1c2 The report from the campaign. CH9.1c's *Done
when* on CH9.1c1's tools: the `trace` stage on each machine's flagged cases, each traced case's cause or follow-up task,
the rows not run each with its follow-up, the off-list tasks ranked by the cases they would move", with its Alsos
(review 2026-12-14, B34; CH9.1b; CH8.9; review 2026-12-16, B38 with the H7 gate's "Rerun on Kathleen (Recommended)", A31,
B39–B41, A30). Proposal: §10 CH9.1 (the H9 milestone's gate component); §2, §9.1.

## Goal
CH9.1's report on locust and Kathleen at one library state, the defaults H9 closes with: ours rerun on both machines
beside the campaign's FMM3D calls, every case where FMM3D is more than 1.1× faster traced to its stage and level with its
cause or a follow-up task, the rows not run with their follow-ups, and the off-list tasks ranked by the cases they would
move.

## Acceptance (proposal §10 CH9.1 and the roadmap, verbatim)
CH9.1: "the report has these tables on the two machines; every case where FMM3D is more than 1.1× faster at matched
accuracy is traced to its stage and level, with its cause or a follow-up task; CH4.5's and CH7.6's results cited where
unchanged." CH9.1c: "the rows not run listed, each with a follow-up; the open tasks off the list ranked by the cases they
would move." The Alsos:
- B34: the memory column names peak or growth, on both sides.
- CH9.1b: ours read at each case's best split of four, ties to the split with more ranks (CH9.1c1's `compare`).
- CH8.9: CH9.1b's multi-node rows ran under the 4 GiB cap; the report names it beside them.
- B38 (signed off: "Rerun on Kathleen (Recommended)"): ours rerun on Kathleen's 17 rows at the current `main`, FMM3D's
  calls reused, so that both machines' "ours" are the defaults H9 closes with.
- A31: the traces name the stage of all the flags (the build on each).
- B40: times printed in µs below 0.1 s; a problem with identical trees over ε counted once.
- B41: the machines reported apart, never pooled, with FMM3D's compiler, threads, binding and whether `fastker`
  vectorises on aarch64.
- B39: the device rows led by their evaluation ratios, W1 at kD = 10 counted once.
- A30: the ranking of off-list tasks puts CH7.8 first for the device rows (CH7.6 §4 its baseline).

## Read first
- `docs/helmholtz/tasks/CH9.1c1.md` ("How the comparison reads", fixed before the runs), `CH9.1b.md`, `CH7.6.md`.
- `tetraleaf-validate/results/helmholtz-ch9-1b.md` §3 (Kathleen's comparison and trace list), `helmholtz-ch7-6.md` §2–§4,
  §6; `helmholtz-ch9-1a.md` §4, §6 (the matrix and the budget).
- `docs/reviews/2026-12-16-H7.md` A30, A31, B38–B41, risk 1; `docs/reviews/2026-12-14-H8.md` B34.
- `tools/helmholtz/ch9-1-runs.sh` (`ours`, `trace`), `ch9-1c-tables.py`, `common.py`; `tools/fmm3d/README.md`.

## Changes
- `tetraleaf-validate/examples/helmholtz_fmm3d.rs` (B40): `compare`'s main table prints ours' `build s` and `run s` to
  the microsecond (six decimals) below 0.1 s, to the millisecond above, as before. No other column, no library change.
- `tools/helmholtz/ch9-1c-tables.py`:
  - FMM3D's call and tree seconds from the launch logs' `seconds=` and `tree_s=` lines (`time/<id>-<build>-<a|b>.log`,
    full precision; the `errors` tables print the millisecond), the table's value where a log is missing (B40);
  - seconds below 0.1 s printed in µs resolution (six decimals) in every table (B40);
  - **one run counted once** (B40, B39): in a row, the cases at several ε whose ours (or the device's) checksum is the same
    and whose matches are the same build and eps under both rules are one run: the table keeps each line, marked "= the
    run at <ε>", and the means, ranges and flag counts take it once (at its largest ε);
  - the memory columns named: "ours GB (growth, ranks summed)" (`Row::memory`: the resident growth over the build and
    evaluations after a peak reset, a lower bound) and "FMM3D GB (peak)" (`maxrss.py`: the launch's peak resident size)
    (B34);
  - `device`'s summary led by the evaluation ratios (device evaluation ÷ (FMM3D call − tree), and ÷ the host's), then
    build + evaluation (B39);
  - `versus <old-dir> <new-dir>` (B38): per row and ε, ours in the campaign's run and in the rerun (build + evaluation at
    each's best split), their ratio, and whether the checksums agree;
  - cases in `selftest` for each.
- The report `tetraleaf-validate/results/helmholtz-ch9-1c.md`: CH9.1's final tables per machine (never pooled), the
  traces, the causes and follow-ups, the rows not run, the ranking; the multi-node rows cited from CH9.1b with their cap.
- Docs: `tetraleaf-validate/CLAUDE.md` (a line), roadmap (CH9.1c2, CH9.1c, CH9.1 ticked if done; follow-ups), progress.
- Conventions: none. Dependencies: none. Data movement (step 3's last rule): none decided here.

## How the report reads (fixed before the runs)
- **Ours** per case: CH9.1c1's reading (the smaller build + one evaluation of launches a and b, the case's best of four
  splits, ties to the split with more ranks), from the **rerun**; FMM3D's calls and matches the campaign's (CH9.1b on
  Kathleen, CH7.6 on locust; FMM3D does not depend on our code). The campaign's own reading is kept beside it
  (`versus`), so the report shows what the rerun moved.
- **The flag**: ours ÷ FMM3D's faster build > 1.1 under either match (CH9.1c1), on the µs-resolution seconds; a run
  counted once (above) is one flag.
- **The crosscheck** (accuracy at every target, the worst box): CH9.1b's and CH7.6's stand for every case whose rerun's
  checksum equals the campaign's; a case whose checksum differs gets its `cross` launch again on that machine, or the
  report names it.
- **A traced case's cause**: the trace's largest excess (stage, level) read against FMM3D's tree and lists and our build
  parts (`compare`'s "Build" table); a cause names the part and its seconds; where the cause is a choice the library could
  make differently, the follow-up is the task that owns that choice (an existing off-list task where one fits, else a new
  one, off the list).
- **The ranking of off-list tasks**: per task the flagged cases (and, for the device, the device rows) it would move, by
  the excess it addresses in seconds over each case's FMM3D call; CH7.8 first for the device rows (A30).
- **The device rows** (locust): led by the evaluation ratios; W1 at kD = 10 counted once (one leaf at every ε).

## Tests that prove it
- `python3 tools/helmholtz/ch9-1c-tables.py selftest` and `common.py selftest`: the logs' seconds read over the table's
  (and the table's kept without a log), the µs print below 0.1 s, a run counted once (equal checksums and matches; not
  where a match differs), the device summary's order, `versus` (agreeing and differing checksums, a missing case).
- The example's print: a smoke `compare` on the M6 (W1 at kD = 10, 2 × 3, correctness only) shows `build s` and `run s`
  to six decimals, and the tables tool reads it.
- The reruns' own checks: every launch exit 0; each case one checksum over its splits and launches (CH9.1b §6).

## Checks
`/verify` for `tetraleaf-validate` (an example changes): `cargo fmt`, Clippy of `tetraleaf-validate` all targets (and with
`rustfft`), `cargo doc`; the selftests; `shellcheck` if a script changes. No library crate changes.

## Machine runs
From this branch's tree (`main` at 94e4059f and the example's print), release builds, BLAS threads 1:
1. **Kathleen**, one `singlenode` job (the campaign's node node-c11a-091 where free; the slow nodes and node-c11a-011
   excluded): build `helmholtz_fmm3d`; a new out-dir `runs/ch9-1c2/node` with the campaign's FMM3D files copied from
   `runs/ch9-1b/node` (`time/`, `t1/`, `time-*.md`, `t1-*.md`, `grid-*.md`, `time-eps.txt`); stage `problems ours` at
   `EPS=T3 SPLITS="40x1 4x10 2x20 1x40"` on the 17 one-node rows and `t1-w1-100`; then `ch9-1c-tables.py flagged` into
   `trace.txt` and stage `trace`. About 35 min.
2. **locust**, detached, `GATE=1` (shared): the same with `SPLITS="72x1 4x18 2x36 1x72" DEVICE_SPLITS=1x72` (the device
   at the current `main` too, so both its rows and the host's are at one state), FMM3D's files from `runs/ch7-6/node`,
   `GRID_DIR` Kathleen's grid as CH7.6; then `flagged` and `trace`. About 55 min.
3. **B41 on locust** (no timing): FMM3D's build information (compiler, flags) of both builds on both machines, and the
   `fastker` library's direct kernels disassembled (`objdump -d`): NEON vector arithmetic on `.2d` registers or scalar.
4. Where a checksum differs from the campaign's: that row's `cross` stage on its machine.

Outputs to `fmm-archive/{kathleen,locust}/runs/ch9-1c2/`; the report carries the tables only.

## Constraints and risks
- Constraint 1: Laplace untouched (an example's print, tools, a report).
- The Mac lane's CHA.5f may merge meanwhile (`Plan`'s near-rule forms; outputs bit for bit): the runs name the commit
  they built.
- The rerun on another Kathleen node than the campaign's FMM3D calls: the nodes are one model (exclusive); the report
  names both.
- The trace's levels on the build-dominated cases are milliseconds: the stage table and the build parts carry the cause.

## Done (2026-12-17)
- `helmholtz_fmm3d compare`: ours' `build s` and `run s` to the microsecond below 0.1 s (`seconds_cell`).
- `ch9-1c-tables.py`: FMM3D's call and tree seconds from the launch logs (`log_seconds`); `f` prints seconds to the
  microsecond below 0.1 s; one run counted once (`Case.run_key`, `same_runs`; the device's in `device`); the memory columns
  named; `device`'s summary led by the evaluation ratios; `versus`. Selftest cases for each.
- The report `tetraleaf-validate/results/helmholtz-ch9-1c.md`; the roadmap: CH9.1c2, CH9.1c and CH9.1 ticked, Alsos on
  CH4.7 and CH9.1d; `tetraleaf-validate/CLAUDE.md` a line.

## Results of the checks
- `ch9-1c-tables.py selftest`, `common.py selftest`: ok.
- `cargo fmt --check`; `cargo clippy -p tetraleaf-validate --all-targets` with and without `rustfft`; `cargo doc
  --no-deps -p tetraleaf-validate` with `-D warnings`: clean (the M6). The example built on Kathleen (job 693293) and on
  locust with and without `cuda`.
- The M6 smoke (correctness only): `compare` on W1 at kD = 10, 2 × 3, ε 10⁻³ and 10⁻⁶: `build s`, `run s` to six
  decimals, read by `common.compare_rows`; one checksum at both ε.
- The reruns: Kathleen 414 launches, locust 510, every one exit 0; each case one checksum over its splits and launches;
  ours within ε at the samples on every launch (at most 0.335 ε and 0.360 ε). Checksums against the campaigns: equal but
  Kathleen's six dipole cases (CH9.0c3, merged after CH9.1b), which have no crosscheck in the matrix: the crosschecks
  stand.

## Deviations
- **locust rerun too** (beyond the sign-off's "Rerun on Kathleen"): B38's aim was both machines' "ours" at the defaults
  H9 closes with, and CH7.6 ran at dd7dc6e9, before CH8.3, CH8.5 and CHA.5e; the host and the device reran there
  (51 min). The rerun moved locust's cases by a geometric mean of 1.025, every checksum the same.
- **locust's first start was stopped** before any launch: the Mac lane's D9 (CHA.5f) held locust (its `tetraleaf-bench`
  is counted by the gate, so ours waited); the campaign started at 01:07 after the D9 runs, both lanes told.
- **Kathleen's rerun ran on node-c11a-037**, its trace on node-c11a-002, FMM3D's calls on node-c11a-091 (CH9.1b): one
  node model, exclusive.
- **The traces' one launch of ours** is noisier than the campaign's best of two at milliseconds (W1 at kD = 10: 35.8 ms
  against 5.5 ms of build): the causes read the build's parts of each case's best launch, the trace the stage.
- **B41's compiler**: locust's `fastker` C++ kernels were compiled by clang 17.0.6 (its Fortran by GCC 11.4.1), not GCC
  alone as the review read.

## Self-review
A subagent on the plan, the proposal's §2 and §10, the roadmap, the reviews and the branch: nothing blocking. Taken: the
rows not run beyond the budget on both machines 60 (not 58); the dipole rows' gain 5–12 % (build + evaluation); the
one-leaf trees' fixed steps named as the "Build" table has them (3.8–4.2 ms; 0.76 of FMM3D's call on W2, above it on W1);
the evaluation's stages, not only its levels, bounded (≤ 3.7 ms); the machines' gap is ours' (locust ÷ Kathleen 0.58)
more than FMM3D's (0.81), the scalar `fastker`'s effect unmeasured; the flags 9 → 5 by counting once alone; Kathleen's
414 launches and 5 traces; locust's kD ≥ 100 range with the dipoles 0.08–0.37; the Reproduction's `ROWS` regex; the
Status's H9 sentences; the trace's stage cells at 0.1 ms (ours from "Levels"); `versus` prints "–" without checksums;
A31's 13 flags named as 9 runs. Left: `log_seconds` reads a line without `threads=` (the driver writes it on every line).

## Pending runs
None.

## Open questions
None.
