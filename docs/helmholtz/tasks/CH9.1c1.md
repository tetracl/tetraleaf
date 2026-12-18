# CH9.1c1 The report's tools: the comparison, the flags, the trace by stage and level

Started 2026-12-14 on `tbetcke/h-ch9-1c` (the Mac lane, while CH9.1b and CH7.6 wait for CH8.6b and CH7.2c–7.5e; the
user, 2026-12-14: "yes, start option 1", to prepare CH9.1c ahead). Roadmap: CH9.1c, split here into CH9.1c1 (this
task: the tools, no machine runs) and CH9.1c2 (the report from CH9.1b's and CH7.6's tables). Proposal: §10 CH9.1;
§9.1 (the measures), §2 (constraints).

## Goal
Everything CH9.1c needs from CH9.1b's and CH7.6's output directories ready and tested before they land: the comparison
at matched accuracy, the cases where FMM3D is more than 1.1× faster flagged by a rule fixed now, each flagged case's
time by stage and by level on both codes, the accuracy table and the rows not run.

## Acceptance (CH9.1c's *Done when*, the part that is tooling)
CH9.1c: "CH9.1's *Done when* on the two machines, from CH9.1b's and CH7.6's tables: every case where FMM3D is more than
1.1× faster at matched accuracy traced to its stage and level, with its cause or a follow-up task; the rows not run
listed, each with a follow-up; the open tasks off the list ranked by the cases they would move."

CH9.1c1 is done when:
- `helmholtz_fmm3d compare` prints our time per level and kind (a table "Levels"), at no cost to the run it reports;
- `tools/helmholtz/ch9-1c-tables.py` makes from a campaign's directories: the comparison table (ours, FMM3D at both
  matches and both builds, the ratios, the evaluations after which ours is ahead, the memory), the flags under the
  rule below, the trace list, the trace tables, the accuracy table (`cross`) and the rows not run with their
  follow-ups, each with a case in its `selftest`;
- `ch9-1-runs.sh` has a stage `trace` that runs FMM3D's timed builds and ours on the flagged cases;
- an M6 smoke run (correctness only, no time read) goes through `tier`, `flagged`, `trace` and every table.

CH9.1c2 is the rest: the report from the campaign's tables, each flagged case's cause or follow-up, the off-list tasks
ranked.

## How the comparison reads (fixed before the runs: SKILL step 3, rule 8)
As amended at the self-review (2026-12-14, before any campaign run; "Deviations" below).
- **Ours** per row, ε and machine: the smallest `build s` + `run s` (one evaluation, the second of the launch's two)
  over the split's launches a and b (CH4.5's reading; over the splits too where several ran, CH4.5's best split). At
  1 × 1 the same over the `t1` launches.
- **FMM3D** per row, ε, build and match: the smaller call of the `time` launches a and b at the matched eps
  (`time-<id>.md`, `t1-<id>.md` at one thread), its tree apart (`tree s`).
- **The matches** as CH9.1a1's `eps` stage: closest, and fastest within 5 % (B13), from the grid of GRID_DIR (locust's
  from Kathleen's). Per match the builds whose *closest* match is within a factor 10 of the closest build's (CH4.5's
  `fastest`: `fastker`'s closest match on small trees can be far off ours), timed or not, and of those the faster
  call at the rule's eps. Under both rules the eligibility reads the closest match, so a within-5 % match more
  accurate than ours keeps its build. Where no eligible build has a call (it failed, or `eps` timed another eps), the
  cell says "no call" with the build and eps to time; no ratio, no flag.
- **The flag**: ours ÷ FMM3D's faster build > 1.1 under either match. The table also gives our evaluation alone over
  FMM3D's call less its tree, and n*, the fewest evaluations after which ours (one build, n evaluations) is strictly
  below n FMM3D calls: ⌊build ÷ (call − evaluation)⌋ + 1, "never" where our evaluation is not below the call.
- **The trace** of a flagged case (`trace` stage): FMM3D's timed build of the faster build at the matched eps (CH6.2d's
  patch, `tools/fmm3d/README.md`), REPEAT 1, and ours at the flagged launch's split (written into `trace.txt`) with the
  "Levels" table, one launch each (ours once per case and ε), quiet gate as the campaign's. Stages: FMM3D's six step timers (`t1` P2M, `t2` M2M, `t3` M2L with lists 3 and 4, `t4`
  L2L, `t5` L2P, `t6` P2P; `hfmm3d.f`'s steps 1–6; the per-level setup is inside `t3`) and its tree and lists (the
  call less the steps), beside ours by kind summed over the levels (P2M, M2M, M2L + P2L + M2P, L2L, L2P, P2P) and our
  build. Levels: matched by |k| w, |k| times the box side (FMM3D's |zk| from `zkre` and `zkim`; ours the table's
  `abs(k) w`), so Yukawa's imaginary k matches as real k does; each FMM3D level to our level nearest in log |k| w,
  within a factor √2 (else unmatched); per level FMM3D's M2L (CH6.2d's: setup, multipoles to waves and the parents' loop, list 3 and list 4 apart)
  beside ours (M2L, P2L, M2P). The tables name the stage and the level with the largest excess (ours − FMM3D); the cause
  is CH9.1c2's, by hand.
- Seconds are ours the slowest rank's per level and kind (`Row::kind_seconds`, `m2l_seconds`, `p2p_seconds`), FMM3D's
  wall per step; CH6.2d's caveat holds (FMM3D's per-level M2L splits the parents' loop by thread-seconds).
- The device rows (CH7.6) are read where its outputs keep this table's format, grouped by the `code` cell (`ours
  (cuda)` beside `ours (neon)`); CH7.6 fixes its format and this script follows it there if needed.

## Read first
- `tools/helmholtz/ch9-1-runs.sh`, `ch9-1-tables.py` (matches, matrix), `ch9-1-matrix.txt`, `common.py`.
- `tools/helmholtz/tasks/ch4-5-tables.py` (`compare`, `fastest`), `ch6-2d-tables.py` (FMM3D's levels, matched by κ).
- `tools/fmm3d/README.md` ("Per level"), `tools/fmm3d/hfmm3d-levels.patch`.
- `tetraleaf-validate/examples/helmholtz_fmm3d.rs` (`compare`), `src/helmholtz_accuracy.rs` (`Row`).
- `tetraleaf-validate/results/helmholtz-ch9-1a.md` §6, §7 (the campaign's rows and launch lines).

## Changes
- `tetraleaf-validate/examples/helmholtz_fmm3d.rs`: a table "Levels" after "Build" (per ε and level: |k| w, p, V pairs,
  the M2L that ran, and the seconds of P2M, M2M, M2L, L2L, L2P, P2P, P2L, M2P, each the slowest rank's of the last
  evaluation). It prints fields `Row` already holds; no public API, no library change.
- `tools/helmholtz/ch9-1-runs.sh`: stage `trace` (reads `<out>/trace.txt`, `<id> <node|t1> <build> <eps> <ε> <split>`),
  not in `tier`.
- `tools/helmholtz/ch9-1c-tables.py` (new; imports `common.py` and `ch9-1-tables.py`): `compare`, `flagged`, `trace`,
  `accuracy`, `notrun`, `selftest`.
- `common.py`: what both scripts need, if anything (`fmm3d_steps`: the timed log's last call per token).
- Docs: `tools/fmm3d/README.md` (a line), `tetraleaf-validate/CLAUDE.md` (a line), roadmap (the split), progress.
- Conventions: none. Dependencies: none.

## Tests that prove it
- `ch9-1c-tables.py selftest` (and `common.py selftest`): the ours reading (min over launches), the matches and the
  faster build within a factor 10, the flag at 1.1 under either rule, n* (ahead at once, after n, never), a timed log's
  last call per token (a trimmed real log of the dry run: steps and levels), the level matching by k w, the trace's
  largest excess, the rows not run with CH9.1d and CH9.1a2 follow-ups, the accuracy table's cells.
- The "Levels" table: on the M6 smoke run, each level's seconds ≥ 0, the per-level sums at most the evaluation's
  (+1 %), the rows of every level and ε; `compare`'s other tables unchanged (the same rows and checksums as before the
  change at the same seed).
- The trace stage: `DRY_RUN=1` lists the launches; an M6 smoke run writes the timed logs and the trace's tables.

## Checks
`/verify`'s for `tetraleaf-validate` (an example changes): fmt, Clippy of `tetraleaf-validate` all targets (and with
`rustfft`), docs; `tests/helmholtz_accuracy.rs` at opt-level 1 is not affected (no library change) and is not rerun.
`shellcheck` of the runs script, both selftests. No library crate changes: no MPI script, no workspace tests.

## Machine runs
None timed. The M6 smoke (correctness only): `tier` on W1 at kD = 10, then `flagged` with the flag threshold lowered
(`--threshold 0`, so every case is traced), `trace`, and every table.

## Constraints and risks
- Constraint 1: no Laplace path changes (an example's output only).
- If this merges before CH9.1b and CH7.6 launch, their runs carry the "Levels" table and the trace reruns only FMM3D's
  timed builds; if not, `trace` reruns ours too (it always does: one launch per flagged case and ε, minutes).
- The flag rule is fixed here; CH9.1c2 reports under it and names any deviation.

## Done (2026-12-14)
- `helmholtz_fmm3d compare`'s table "Levels" (`level_rows`), after "Build"; module docs.
- `common.py`: `compare_levels` (`CompareLevel`, `LEVEL_KINDS`), `fmm3d_timed` (`Fmm3dTimed`, the timed log's last call
  per token; the driver's checks before `helmholtz: problem` and a launch without its token line left out),
  `fmm3d_level_m2l` (CH6.2d's reading), each with a selftest case.
- `tools/helmholtz/ch9-1c-tables.py`: `compare`, `flagged`, `trace`, `accuracy`, `notrun`, `selftest` (on synthetic
  outputs: the launches' minimum, the factor-10 build choice, both matches differing, a failed FMM3D call, the flag,
  n* ahead at once / after n / never, the trace list, the stage and level tables with an unmatched FMM3D level, the
  excess line, the rows not run: partly run with its failed launch, beyond the budget, after CH9.1a2).
- `ch9-1-runs.sh`: stage `trace` (`row_of`, `do_trace`; our launch once per case and ε), not in `tier`.

## Results of the checks
- The "Levels" table changes nothing else: `main`'s binary and this one, W1 at kD = 100, 2 ranks × 3 threads, ε 10⁻³
  and 10⁻⁶ on the M6: the same degrees, errors and checksums (6a9aee5ddc519f06, f0bc40426e97730d).
- The M6 smoke (correctness only, no time read), rerun after the self-review's fixes with the final binary and scripts:
  `tier` on `w1-100` and `lv-w1-100` at ε 10⁻³ (GRID 3e-3…1e-4, SPLITS 2x3, REPEAT 1, a scratch store), exit 0, every
  launch exit 0; `flagged --threshold 0` wrote `trace.txt` (two lines: `fastker` at 3e-3 closest, `default` at 3e-4
  within 5 %, 206× more accurate and faster, B13), `trace` ran three launches (ours once), and `compare`, `trace` (FMM3D's
  levels 0–4 matched one to one by |k| w, our level 5 without one), `accuracy` and `notrun` (2 rows run, 97 not run)
  read them. The smokes found 2 cores: `ch9-1-runs.sh` read `hw.perflevel0.physicalcpu` alone (since CH9.1a1),
  which on the M6 is its 2 Super cores; FMM3D ran on two threads there, in a smoke that reads no time.
- **The M6's cores** (the user, 2026-12-14: the M6 has three core types; check its technical data): the M6 has 2
  Super, 4 Performance and 6 Efficiency cores (`tools/m6/machine.md`, `sysctl hw.perflevel<i>`), and the project uses
  Super and Performance, 6. `ch9-1-runs.sh` now sums every core level but Efficiency, as
  `tetraleaf_validate::bench::performance_cores` does (6 on the M6, default splits 1x6 and 2x3, FMM3D on 6 threads;
  `DRY_RUN=1` checked). The older runs scripts that read level 0 alone (57 under `tools/helmholtz/`, the M3 Max's
  habit, where level 0 was the Performance cores) are records and stay as they are.

## Deviations
- **The self-review's amendments to the reading** (all before any campaign run): the factor 10 measured from the
  closest build's closest match, timed or not, with "no call" where no eligible build has one (it was measured among
  timed builds only, which could take a build 20–100× off when the closer build's call failed); eligibility by the
  closest match under the within-5 % rule too; n* strict (a tie is not ahead); the levels matched by |k| w (by Re k w
  Yukawa's levels had none); ours traced at the flagged launch's split (it was the first split of SPLITS); `notrun`
  with each failed launch resolved to its own row and an FMM3D table without a call counted as missing; `--machine`
  required. The plan's tests gained a selftest case for each, and for `accuracy` and `compare`'s printed table.
- **The "Levels" sums.** The plan expected the per-level sums within the evaluation +1 %; they are 0.998–1.049 of it
  (five outputs). Each kind's seconds are the slowest rank's, so their sum can pass the slowest rank's evaluation by
  the ranks' imbalance (it stays below ranks × the evaluation); the rounding to 0.1 ms explains up to 2 %. The trace's
  text says so, and its "rest of the evaluation" is then 0.

## Pending runs
None.

## Open questions
None.
