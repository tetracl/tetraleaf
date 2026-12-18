# CH9.1a1 The matrix, the harness and the dry run

Started 2026-12-13 on `tbetcke/h-ch9-1a1`. Roadmap: "CH9.1a The harness and the matrix" (the Mac lane, item
23), split here into CH9.1a1 (this task) and CH9.1a2 (the harness for the rows it cannot run yet), each with its
own *Done when* in the roadmap. Proposal: no §10 row (CH9.1 is the roadmap's task of 2026-11-07, the user: "can
you schedule an in depth comparison with fmm3d when all optimizations are applied?"); §2 constraints 1 and 9,
§9.1 (the workloads and the measures), §9.2 (FMM3D, setup apart, the eps chosen by its error); the plan to H9.G,
decisions 3, 9, 11 and 12.

## Goal

CH9.1's matrix written out in tiers with each row's machine and its time from a dry run on Kathleen and on
locust, and one runs script that runs a tier per launch, keeps FMM3D's results and the sampled direct sums for
reuse and names the settings and the φ step it ran, so that CH9.1b (Kathleen) and CH7.6 (locust) only launch it.

## Acceptance (the roadmap's *Done when* of CH9.1a, verbatim, and the split)

CH9.1a: "CH9.1's matrix written out in tiers (the core rows first: W1–W4 over D1's range under the defaults,
both FMM3D builds, matched accuracy; then the "Also" rows by the gate that asked for them), each row with its
machine and its time from a dry run, the total within about 12 hours per machine and the rows beyond it listed
as not run; the harness runs a tier per launch, keeps FMM3D's results and the sampled direct sums for reuse
(they do not depend on our code), and names the settings and the φ step it ran; a dry run on Kathleen and on
locust gives the seconds per case. FMM3D's runs, the references and the one-rank rows may start once the dry
run passes, before H8.G."

Split (this task's own): CH9.1a1 is all of it for the rows the harness can run today (`helmholtz_fmm3d`'s
`problem`, `compare`, `errors`, the driver's charges and dipoles, the timed builds); the rows that need a
harness feature not yet there (several vectors, potentials only, our per-level times and memory per node in
`compare`, the regular volume grid, Laplace's constant density) are in the matrix with an estimated time and
the mark "CH9.1a2", and CH9.1a2 adds the features and measures their dry-run times.

## How the pass is read (before the runs)

- **A row's time** is the modelled sum over its launches of the dry run's seconds per launch on that machine
  (wall seconds from `runs.log`, the launch's whole process: MPI start, problem, oracle or its cache, build,
  evaluations, output), by the launch model of `ch9-1-tables.py matrix` (below), times **1.25** (Kathleen's
  second launch of a setting runs 1.09–1.20× slower, CH4.3b2c §6, and the job's own start). Seconds at an ε the
  dry run did not run are interpolated in log ε between its 10⁻³ and 10⁻⁸ launches (FMM3D's grid: between its
  3·10⁻³ and 10⁻⁹ by the same line).
- **The budget** is 12 hours per machine (decision 9) for CH9.1's host rows on one node (CH9.1b's tiers on
  Kathleen; CH7.6's host and FMM3D rows on locust, its device rows its own). Tiers fill in order, rows in the
  matrix file's order within a tier; a row is in when the machine's running total with it is at most 12 hours,
  else it is listed as not run, with its time, and the next row is tried (a smaller row may still fit). The
  report says per machine which rows are in, the total, and the rows not run.
- **The dry run passes** when every launch of `dry` exits 0 on both machines and each output parses: its
  rows, its oracle line (computed or read), its settings line naming `Case::defaults` and the φ step. A launch
  that fails is fixed (harness) or its row marked with the failure (FMM3D out of memory, as CH4.5's `default` at
  kD = 1000) before the matrix is final.

## Read first

- The roadmap's CH9.1 (the list and its four "Also" sentences) and CH9.1a–c, CH7.6; the plan to H9.G.
- CH4.5's record and report (`docs/helmholtz/tasks/CH4.5.md`, `tetraleaf-validate/results/helmholtz-ch4-5.md`)
  and `tools/helmholtz/tasks/ch4-5-runs.sh`, `ch4-5-tables.py` (the stages this harness generalises: grid, ours,
  time, bind; the matches, closest and one-sided); CH5.3's and CH2.5's runs (complex k and Yukawa beside
  FMM3D), CH9.0b2's (dipoles), CH6.2d's (`timed` builds, FMM3D per level).
- `tools/fmm3d/README.md`, `run.sh`, `driver.f90`, `maxrss.py`; `tetraleaf-validate/examples/helmholtz_fmm3d.rs`,
  `src/helmholtz_fmm3d.rs`, `src/helmholtz_accuracy.rs` (`Case`, `Problem`, `Oracle`), `tools/helmholtz/common.py`.
- CH4.5's run logs on Kathleen (`logs/ch4-5/runs.log`, 57,514 s of launches over five stages) and locust
  (`/data/ucahtbe/logs/ch4-5`): the seconds per launch the dry run is checked against, and FMM3D's grid outputs
  (same FMM3D build, v2.1.0 built 2026-11-07 on both machines) that question 1 proposes to reuse.

## Changes

`tetraleaf-validate` (the harness) and `tools/` only; no library crate changes, nothing of Laplace's.

- **The oracle's cache** (`helmholtz_accuracy`): `Problem::fingerprint()`, a 64-bit mix (the module's `mix`)
  over N, the sample, every charge and moment's bits and the source type; `Oracle::cached(dir, k, problem,
  gradients, threads, comm) -> (Oracle, OracleSource)`: the file `dir/oracle-<16 hex>.bin`, its name the mix of
  the fingerprint, k's bits and the gradients flag, holds a header (magic `NDHORC01`, the key, N, samples,
  vectors, gradients, k) and the values as raw f64. Every rank reads it before any collective where it exists
  and its header matches (a mismatch is a `HarnessError` on every rank: a collision or a corrupt file, never
  silently recomputed); else `Oracle::sharded` and rank 0 writes it (a temporary file, then a rename, so a
  killed launch leaves none half written). `OracleSource::{Computed(seconds), Read}`. Same values bit for bit
  either way.
- **`helmholtz_fmm3d`**: `--oracle-cache DIR` for `compare` and `errors` (absent: today's behaviour); a log
  line `oracle: computed in <s> s, written to <file>` or `oracle: read from <file>`. `--phi-step product|rustfft`
  for `compare` (`Case::phi_step`; `rustfft` refused before MPI without the feature, as `helmholtz_accuracy`
  does), and the header's settings line names the φ step as built (`Row::phi_step`) on every run, also the
  default product.
- **The matrix**: `tools/helmholtz/ch9-1-matrix.txt`, one row per line: tier, id, case
  (`<workload>@<kD>[/<density>]`, the examples' names; `i<x>` imaginary, `<x>+<y>i` complex), charges, sources,
  eps (`D1` = 10⁻³ … 10⁻⁸ by decades, `T3` = 10⁻³, 10⁻⁶, 10⁻⁸), runs (below), machines (`K`, `L`, `K:fastker`
  where only `fastker` fits Kathleen's 180 GB), needs (`-` or `a2`), origin (CH9.1, or the gate and finding).
  The runs: `node` (ours under the defaults at every split of SPLITS, A and B; FMM3D's grid, both builds; FMM3D
  timed at the matched eps, both builds, A and B), `t1` (ours 1 × 1, FMM3D on one thread at the matched eps),
  `cross` (the full-target crosscheck against FMM3D at 10⁻¹² and the worst box, `compare --reference`),
  `levels` (FMM3D's `timed` builds per level; ours per level `a2`), `memory` (ours per node `a2`; FMM3D's peak is
  every launch's), `rustfft` (ours with the rustfft φ step beside the product), `vec8`, `pot` (`a2`), `boxes`
  (`helmholtz_boxes --m2l defaults`), `laplace` (Laplace's T9 harness beside `lfmm3d`).
- **The runs script** `tools/helmholtz/ch9-1-runs.sh <out-dir> <stage…>`, `TIER` (a list) or `ROWS` (a regular
  expression on ids) choosing rows: stages `problems`, `grid`, `ours`, `eps` (calls `ch9-1-tables.py eps`),
  `time`, `t1`, `cross`, `levels`, `dry`, and `tier` (every stage of the chosen rows in order, one launch).
  FMM3D's results live in a store outside the tree (`FMM3D_STORE`, default `$FMM3D_ROOT/store`), one directory
  per problem file named by its MD5, with the problem's MD5 and the build's `build-info.txt` MD5 in each log:
  a driver launch whose sampled output and `helmholtz:` line exist there for the same build is not run again
  (`IMPORT` names earlier run directories, CH4.5's, to copy from after the same two checks). The oracle's cache
  is `$FMM3D_STORE/oracle`. Ours goes to `<out-dir>`; everything is kept but per-ε full outputs (the reference's
  full output at 10⁻¹² is kept in the store). The quiet gate and the per-launch lines of CH4.5's script
  (`runs.log`, the load and free memory off Slurm); Kathleen excludes its slow nodes in the job line.
- **The tables** `tools/helmholtz/ch9-1-tables.py` on `common.py`: `eps` (the matched eps per row, closest and
  the fastest within 5 % of the closest error, B13, both builds; `time-eps.txt`), `matrix <dry-dir>…` (the launch
  model below and the report's tiers with times per machine, the budget cut, the rows not run), `dry` (the dry
  run's seconds per case and per launch kind).
- **The launch model** (`matrix`): per row and machine, problem once; oracle once (the dry run's computed time,
  then cache reads); `grid`: 14 eps × builds, less what the store holds; `node`: eps × splits × 2 launches of
  ours, and the matched eps (at most 2 per ε and build, deduplicated) × builds × 2 launches of FMM3D; `t1`:
  eps × 2 launches of ours 1 × 1 and FMM3D's one thread at the matched eps; `cross`: the reference once, FMM3D at
  each ε with its full output, one `compare`; `levels`: FMM3D's two timed builds at the matched eps; `boxes`,
  `laplace`: the dry run's launch × its count.
- **The report** `tetraleaf-validate/results/helmholtz-ch9-1a.md`: the matrix by tier with each row's time per
  machine and status (in, not run, `a2`), the dry run's seconds per case on both machines against CH4.5's, the
  reuse (what the store and the import hold), the settings and φ step lines. CH9.1a2 adds its rows' times.
- `tools/fmm3d/README.md` and `tetraleaf-validate/CLAUDE.md`: a line each.

## The matrix (draft; the dry run gives the times)

Tier 1, CH9.1's core (W1–W4 over D1's range, both builds, matched accuracy; random complex charges, one vector,
gradients, `D1` eps, `node` and `cross` unless named):
- W1 at kD = 10, 30, 100, 250, 500; W2 at 10, 30, 100, 250, 500 (`K:fastker` at 500: CH4.5's `default` failed
  there); W3 resolved at 10, 30, 100 and at N = 10⁶, kD = 200, 500; W4's cube, sphere, Plummer and clusters at
  N = 10⁵, kD = 1, 10, 100.
- `t1` (T3) on W1 at 100, W3 at 30, W4's cube at 10; `levels` (T3) on W1 at 100 and 500, W3 at 100; `memory`
  (T3, `a2`) on W1, W2 at 500, W3 at 100 and N = 10⁶ at 500.

Tier 2, CH9.1's other kinds (T3, `node` unless named): real charges on W1 at 100 and 500, W3 at 100; complex k
where FMM3D meets its eps (CH5.3: Im kD ≤ 30) on W1 at 100 + 1i, 100 + 10i, 500 + 10i and W3 at 100 + 10i,
random and constant density (A18: the match names its density); Yukawa where FMM3D meets its eps (CH2.5) on W1
and W3 at N = 10⁶, κD = 1, 10, 100, real charges; dipoles (labelled the reference P2P's, CH9.0b1's question 1)
on W1 and W3 at 100, charges and dipoles on W1 at 100; `rustfft` on W1 at 500 and W3 at 100 (A20); `vec8` (8
vectors, FMM3D's vectorised interface) and `pot` (potentials only) on W1 at 100 and 500, W3 at 100 (`a2`).

Tier 3, the H4 gate (2026-11-24, 2026-11-25; T3, `node` and `cross` unless named): B11's density cases, both
builds (W1, W2 at 10, 30, 100 and W3 at 10, 30 with the constant density; W1 at 500 with the plane wave); M16
(W1 constant at kD = 350, 700); M21 (W2 constant at kD = 750, 1000, `cross` only, the worst box in §9.1's
measure, B24; `L` and `K:fastker`); M22 (W1 constant at kD = 100.53, 502.65); B16 (CH4.4b's mapping by level
and class under the default, `boxes`); B13 is the `eps` stage's second match on every row; B14 and B15
(Laplace at f64 p = 8 and 12 under its defaults beside `lfmm3d`: random charges on the cube and the sphere's
surface run today through `tools/scaling/run.sh t9-fmm3d` and `tools/fmm3d/run.sh`; the constant density
`a2`).

Tier 4, the H2 gate (2026-12-04): B19 is the `cross` stage's all-target ℓ2 on every constant-density row;
M26 (a regular volume grid with the constant density, real k at kD = 30, 100 and Yukawa at κD = 10, 100; `a2`);
L8 (Helmholtz and Yukawa in tetraleaf-bench) a recorded no in CH9.1c (`helmholtz_accuracy` and
`helmholtz_fmm3d` are the Helmholtz benchmark), no run.

Tier 5, the H5 gate (2026-12-07, 2026-12-08): A18 and A20 in tier 2 and on every header; B24 in M21's row;
M33 (M26's grid under complex k, Im kD = 5, 10; `a2`); M18 (real k at 30 and 40 points per wavelength: W1 at
fixed N on its sphere, `w1:716000@100`, `w1:1274000@100`, `w1:4478000@250`; T3, `node` and `cross`).

Tier 6, beyond the budget unless it fits: `t1` on every tier-1 row; D1's six eps on the Also rows; W1 at
kD = 1000 and its plane wave (beyond D1; CH4.5's rows cited). Multi-node rows are CH9.1b's (H8, labelled apart)
and device rows CH7.6's (its stage), neither in this budget.

## Tests that prove it

- `check_oracle_cache` in `tests/helmholtz_accuracy.rs` (one rank, the existing MPI test; W1 at 3,000 points,
  10 samples, real and complex k, charges and dipoles): `Oracle::cached` into an empty directory computes and
  writes one file and returns `Computed`; a second call reads it (`Read`) and equals `Oracle::sharded` bit for bit;
  another k, gradients flag, density or source type gives another file; a file whose header disagrees with its
  name is refused (`HarnessError`), never recomputed; `Problem::fingerprint` differs for the charges' stream and
  the moments'. A few seconds at opt-level 0.
- The example's options by a smoke on the M6 (amended at the self-review: the integration tests run no
  example): `compare` on W1 at kD = 30, ε = 10⁻³ and 10⁻⁶, two ranks, without `--oracle-cache`, then twice with
  it (computed and written, then read): the same rows, errors and checksums; the settings line ends `the φ
  step: product`; `--phi-step rustfft` refused (exit 2) in a build without the feature.
- `ch9-1-tables.py selftest`: the matrix file's parser (every row's fields; a row refused for an unknown run or
  case), the launch model on a made-up dry run, the budget cut (a row that does not fit skipped and the next
  fitting one taken), the matches (closest and fastest within 5 %, CH4.5's selftest cases), `common.py selftest`.
- `ch9-1-runs.sh` with `DRY_RUN=1` for every tier and stage on the M6 (the commands only), `shellcheck`; a smoke
  of `dry` on the M6 on two tiny rows (W1 at kD = 10, W4's cube at kD = 1; correctness only, no time read).

## Checks

`/verify` (the Mac lane: fmt; Clippy of `tetraleaf-validate` all targets, also `--features rustfft`; its tests at
opt-level 1; docs; `cargo clippy --workspace --all-targets` and `cargo test --workspace` at opt-level 1 on the
M6, the lane's own); `python3 tools/helmholtz/ch9-1-tables.py selftest`, `common.py selftest`; `shellcheck`. No
library crate changes, so no MPI script beyond the crate's test.

## Machine runs

- Kathleen, one node (`singlenode`, slow nodes excluded), job `run.sbatch 'tools/helmholtz/ch9-1-runs.sh
  <root>/runs/ch9-1a-dry-<t1|t2> dry'` with the release build of `helmholtz_fmm3d` (and the rustfft build in its
  own target directory for the `rustfft` rows), two jobs (tier 1; tiers 2–6) on two nodes: every row that runs
  today, at 10⁻³ and 10⁻⁸ (T3 rows the same), ours at one split (the second of SPLITS, 2 × 20) and 1 × 1 where
  `t1`, FMM3D both builds at the two eps on every core and
  one thread where `t1`, the 10⁻¹² reference where `cross` (kept), the timed builds where `levels`. Decides each
  row's time. About 2 hours by CH4.5's log; `--time=04:00:00`.
- locust, the same from `tools/gh200/remote.sh`, detached (`nohup`), every tier in one run, `GATE=1`, the load
  and other users' processes sampled beside it; 2 × 36 and 1 × 1; started only when no other lane times there
  (the gate cannot see another lane's `helmholtz_*` launches: one user).
- Not timed in the sense of CH9.1: the dry run's seconds budget the matrix and are never compared with FMM3D.
  Nothing runs on the M6 but the smoke (decision 3).

## Constraints and risks

- Constraint 1: no file of Laplace's paths; `tetraleaf-validate` and `tools/` only. The Laplace rows (B14, B15)
  are measured by CH9.1b through the existing T9 harness.
- Constraint 9 (FMM3D outside the workspace): the store and FMM3D's outputs stay outside the tree and the repo.
- Risk: locust shared (the user's tetraloma builds): the dry run's seconds there carry the load sampled beside
  them; a launch under load is rerun.
- Risk: the store's reuse across builds: guarded by the build-info MD5 in each log; a rebuilt FMM3D reruns.
- Risk: FMM3D's memory (W2 at kD ≥ 500 `default` on Kathleen, W2 at kD = 1000 on locust): the dry run finds it
  and the row is marked.

## Pending runs

None. The dry runs ran on 2026-12-13: Kathleen jobs 691281 (node-c11a-067, tier 1, 235 launches) and 691282
(node-c11a-066, tiers 2–6, 234 launches, cancelled in tier 5 at 2:35); locust 10:28–12:38 locust time (484 launches,
`GATE=1`), stopped then with the user's question "can it be shortened further?": the rows they did not reach (M18, tier
6, B16's W2 box study on Kathleen) and locust's dipole rows (its driver predates CH9.0b2) take labelled analogues
(`ANALOGUES`), every one of them beyond the 12-hour cut. Report `tetraleaf-validate/results/helmholtz-ch9-1a.md`.

## Deviations (in the record)

- The dry split is the second of SPLITS (2 × 20, 2 × 36), not the 4 × 10 and 4 × 18 first written here.
- The example's options are checked by the M6 smoke, not in `check_fmm3d_measures` (Tests, amended at the self-review).
- The store's first layout keyed FMM3D's outputs by the problem's MD5 alone (no k): found by the dry run, fixed
  (e8948f09); the tables count a grid as held only where the row's own import brought it.
- The accuracy rows of the gates (M16, M18, M21, M22, M26, M33) run `cross` alone (question 4), changed after the dry
  run's totals.
- A first locust start (09:30) overlapped the Kathleen lane's D9 for 15 minutes (a kill that missed: `setsid`); that lane
  reran its D9; the seconds here come from the second start only.

## Open questions

Answered on #344, 2026-12-13, by the user in the Kathleen lane and relayed by that lane: Q1 "Yes", Q2 "Yes", Q3 "the two-hour budget (Kathleen lane's proposal)". Question 3's answer
replaced the options: at most two hours per machine, ε at T3, ours at one split, FMM3D's timed launches at REPEAT 1 (A
and B kept); 20 rows on Kathleen (1.75 h), 16 on locust (1.64 h), checked with this task's launch model on its dry run
(report §6). Question 4 is moot (tiers 3–5 do not run); question 5 superseded by the protocol. The rest of the matrix
is CH9.1d (off the list), CH9.1a2 off the list with it. The questions as asked:


1. Import CH4.5's FMM3D grid on Kathleen (the same build, built before CH4.5's runs; problem files equal byte for
   byte): 5.0 h of tiers 1–5. Recommended: yes.
2. locust's matches from Kathleen's grid (`GRID_DIR`), as CH4.5 did (FMM3D's errors the same on both machines to the
   digits shown): no grid on locust, about 8 h of tiers 1–5. Recommended: yes.
3. The budget. Decision 9's 12 hours per machine holds tier 1 and most of tier 2 (54 rows on Kathleen, 51 on locust);
   tiers 1–5 need about 28 h on each. (a) Recommended: 28 hours per machine for tiers 1–5 (CH9.1b as about five
   `singlenode` jobs of at most 6 h; CH7.6 two nights on locust; FMM3D's grid and references start now, before
   H8.G), tier 6 not run, each of its rows a follow-up in CH9.1c. (b) Keep 12 hours: the rest of tier 2 and tiers 3–5
   not run, each a follow-up task after H9.G. (c) 12 hours with the gates' "Also" tiers before tier 2's other kinds.
4. The gates' accuracy findings (M16, M18, M21, M22, M26, M33) run `cross` alone, not the timed protocol (about 7 h
   per machine saved). Recommended: yes.
5. As planned: tier 1 at D1's six ε, the "Also" rows at three; ours at four splits (two would save 0.7 h of Kathleen's
   tier 1); one thread on three tier-1 cases, tier 6's four one-thread rows (about 19 h per machine) not run.
   Recommended: as planned.
