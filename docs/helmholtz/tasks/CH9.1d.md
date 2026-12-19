# CH9.1d The matrix beyond the two-hour budget (with CH6.1i's runs)

Started 2026-12-18 on `tbetcke/h-ch9-1d` (`/next-task CH9.1d`, a solo session off the lanes, started by `fmm-8a` under the
user's standing instruction of 2026-12-18; the roadmap's "The merged groups", *Alone*: "CH9.1d (with CH6.1i's runs) last,
by the first lane free once B and C are merged, so that it measures the final defaults"). Groups B (#413) and C (#411) are
merged; group D (Yukawa and complex k without gradients, pruning, the waves' halving on Yukawa) is open.
Roadmap: CH9.1d's line with its Alsos (CH9.1c2; the H9 gate's G9; CH9.1a2a §3; CH9.1a2b2) and CH6.1i's line with its Also
(A22). Proposal: §10 CH9.1 (the final comparison; no row of its own: CH9.1d is CH9.1's matrix completed), §9.1 (the
measures, the worst box's 100 ε within D1), §9.2's H6 row (G9), §2.

## Goal
Every row of `tools/helmholtz/ch9-1-matrix.txt` that the two-hour campaigns (CH9.1b on Kathleen, CH7.6 on locust; ours
rerun in CH9.1c2) left out runs at `main`'s final defaults on Kathleen and locust, or is closed with a reason, and the
gates' findings that asked CH9.1 for them (B11, B14, B15, B16, M16, M18, M21 with B24, M22, M26, B19, M33, A18, A20, G9)
are answered in one report.

## The split (decision 1)
- **CH9.1d1 Real k and Laplace** (this branch's first PR): every remaining row at real k and Laplace's, the tools, the
  Alsos that are not Yukawa's or complex k's. Group D does not touch real k's or Laplace's defaults (its plan
  `docs/helmholtz/tasks/group-d.md`: D-1 to D-5 are Yukawa's and complex k's), so these rows measure the final defaults now.
- **CH9.1d2 Yukawa, complex k and CH6.1i** (after group D merges): `ck-*`, `ckc-*`, `yk-*`, `m26-yk-*`, `m33-*`, and
  CH6.1i (W1 and W4's clusters at kD and κD ≤ 1, Yukawa's waves, which D's halving changes; A22's W1@16 500 + 3i).
  Recommended over one PR held until D merges: the split lets d1's rows merge without waiting on another lane, and d2's
  runs measure D's defaults (fmm-8a, 2026-12-18: "Run your Yukawa and complex-k rows after group D merges").

## CH9.1d2 (planned 2026-12-19, on resuming; the user overlapped d1 and d2, separate PRs)
Group D's defaults (#420) and group G's (#426) are merged; every lane has stopped.
- **The rows**: `ck-*`, `ckc-*` (A18), `yk-*` on Kathleen (4 × 10, 1 × 40) and locust (4 × 18), T3, the campaign protocol;
  FMM3D's grid on Kathleen first (`d2-grid`, a 4-node `small` job, four `srun` streams by row: the user's request), copied
  to locust; `m26-yk-*` (M26 at Yukawa) and `m33-*` (M33) crosschecked on Kathleen and locust (no rows cut) and NEON's box
  run on the M6 (`m6-d2`); B14's and B15's sphere rows rerun after group G (its Also; `d2-laplace`, B15 under Batched
  again); the steps of `tools/helmholtz/tasks/ch9-1d-runs.sh`. Read as d1's rows (§1–§3 of the report).
- **CH6.1i** (`tools/helmholtz/tasks/ch6-1i-runs.sh`, accuracy only, Kathleen's AVX-512 and the M6's NEON): `fmm`, W1 and
  W4's clusters at N = 10⁵, real kD and Yukawa κD at 0.01, 0.1, 1, ε 10⁻³–10⁻⁶, Rotation and the waves by the rule (the
  library's defaults otherwise); `scan`, the same at 10⁻⁶ with each wave level alone at iprec 1, 2, 3 (CH6.1e's level scan).
  **Reading, fixed before the runs**: the rule (iprec 2 at the level's degree at ε ≥ 10⁻⁶) is kept, with the ratio
  stated, if under it every case's φ and ∇φ at the samples are within 0.5 ε and its errors within 1.25× Rotation's (CH6.1's
  "about 1.1×", read beside CH2.1d2b's 1.107–1.156 on the record); else the scan names the levels, and iprec 3 on them is
  recommended where it brings the case within 1.1× (a change of `precision_for_tolerance`, Helmholtz only, CH6.1e's tests).
  The pair chain (CH6.1c's measure, the spikes' workspace) is not rerun: CH6.1e set this rule on the level scan, the pair
  chain being CH6.1f's study below 10⁻⁶ (a deviation from the H6 gate's "pair evidence and FMM evidence, both", recorded).
- **A22** (`ch6-1i-runs.sh a22`, Kathleen, AVX-512 and AVX2 by `--p2p avx2`): W1@16 at kD = 500 + 3i, 10⁻⁸,
  `helmholtz_boxes --study levels`, the diagonal form off and on (the default): the level and class of the worst box with
  the form on; `tools/helmholtz/tasks/ch5-4-tables.py form` gains the box ratio (done, aedbc585).

## Acceptance (the roadmap's CH9.1d, verbatim)
"the rows of `tools/helmholtz/ch9-1-matrix.txt` the two-hour campaign leaves out run or each closed with a reason, among
them the gates' findings that asked CH9.1 for them: the H4 gate's B11 (both FMM3D builds on the density cases), B14 and
B15 (Laplace at p = 8 and 12 under its defaults beside `lfmm3d`, a sphere's surface and the constant density), B16
(CH4.4b's mapping under the default), M16 (W1 constant at kD = 350, 700), M21 (W2 constant at kD = 750, 1000, the worst
box in §9.1's measure, with B24), M22 (W1 constant near kD = 2πn); the H2 gate's M26 (the volume grid's constant density,
real k and Yukawa) and B19 (the constant density's all-target ℓ2); the H5 gate's M33 (the grid under complex k) and M18
(real k at 30–40 points per wavelength); A18's and A20's other rows; tier 1's kD = 30, 250 and W3 at N = 10⁶, kD = 500, W4
at kD = 1 and 100; the rest of tier 2; tier 6; D1's six ε and the four splits on the core rows. Report CH9.1a1's dry-run
times." The Alsos:
- CH9.1c2: CH9.1b's multi-node rows rerun at the closing defaults (the top's cap 1 GiB, `MultipoleBuffers::Shared`); the
  rows read as CH9.1c2's (µs below 0.1 s, one run at several ε counted once); FMM3D's locust reference with SCTL
  vectorised there, or stated scalar.
- G9: proposal §9.2's H6 row per level at 10⁻⁷ and 10⁻⁸: the per-level table of the exponential M2L against FMM3D's from
  `lv-w1-100` (FMM3D's timed builds per level at the matched eps) beside ours' "Levels" at 10⁻⁸, then `lv-w1-500` and
  `lv-w3-100`.
- CH9.1a2a §3: `v8-w1-500` and `v8-w3-100` on `fastker` alone; Kathleen's `v8-w1-500` grid without its 3·10⁻³ (killed at
  188 GB), its matches from the remaining eps, named; the `memory` rows beside FMM3D's launch peak, two measures.
- CH9.1a2b2: `ch9-1c-tables.py`'s `expected_outputs` taught the `laplace` run; B15 at p = 8 compared off matched accuracy
  (FMM3D's plateau, 8.6× ours' error), named.
CH6.1i (d2): "CH6.1e's precision at ε ≥ 10⁻⁶ (iprec 2 at the level's degree) re-checked on W1 and W4's clusters at 10⁵
points at kD and κD ≤ 1, where the FMM errs 1.107–1.156× Rotation's on both paths …, with the pair evidence and the FMM's
…; the rule kept with the ratio stated, or changed"; Also A22: the form's worst box beside its ℓ2 (W1@16 500 + 3i, 10⁻⁸,
AVX-512), one `helmholtz_boxes --levels` run with the form off and on; the `form` tables gain the box ratio.

## Read first
- `tetraleaf-validate/results/helmholtz-ch9-1a.md` §1–§6 (the matrix, the dry run, the budget), `helmholtz-ch9-1b.md`,
  `helmholtz-ch9-1c.md` (the reading; §2 multi-node; §5 FMM3D on the two machines; §8 accuracy), `helmholtz-ch9-1a2a.md`,
  `-1a2b1.md`, `-1a2b2.md`; `docs/helmholtz/tasks/CH9.1c1.md` ("How the comparison reads").
- `tools/helmholtz/ch9-1-runs.sh`, `ch9-1-tables.py`, `ch9-1c-tables.py`, `common.py`.
- Reviews: `2026-11-24-H4.md` B11, B14, B15, M16; `2026-11-25-H4.md` M21, M22, B16; `2026-12-03-H2.md` M26, B19;
  `2026-12-08-H5.md` M18, M33; `2026-12-06-H5.md` A18, A20; `2026-12-16-H7.md` G9 (gate `gates/H9.md`).

## How the runs read (fixed before the runs)
- **Times** (`node`, `t1`, `vec8`, `pot`, `rustfft`, the Laplace rows): CH9.1c1's and CH9.1c2's reading unchanged: ours ÷
  FMM3D, build + one evaluation against FMM3D's call, at the closest match and the fastest within 5 % (B13), ours at the
  better of the splits run (ties to more ranks), the faster of launches a and b; a case flagged above 1.1×; µs below 0.1 s;
  a run at several ε with one checksum and the same matches counted once (B40); each machine its own, never pooled.
- **Accuracy rows** (`cross`): ours and FMM3D against FMM3D's reference at 10⁻¹² at every point (ℓ2 of φ and ∇φ) and
  against the sampled direct sum; pass: ours' all-target ℓ2 ≤ ε and at the samples ≤ ε; the worst box in §9.1's measure
  (the largest error at one of a box's targets over the reference's RMS over all targets) reported against §9.1's 100 ε
  within D1 (kD ≤ 500), reported, not gated, beyond it (M16's kD = 700, M21's 750 and 1000; §9.1 as amended at CH4.4b).
  M22 reads φ's error at kD = 100.53 and 502.65 against `b11-w1-100` and W1 constant at kD = 500 (the estimate: up to
  5×). B19 reads the samples' ℓ2 against every point's on each constant-density row.
- **B16** (`boxes`): CH4.4b's mapping (`--study levels,m2l`) under the default, W1 and W2 at kD = 500, T3; read as CH4.4b
  §2–§5 read it: each level's worst box and its class; no pass threshold beyond §9.1's 100 ε.
- **B14, B15** (`laplace`): Laplace at p = 8 and 12 (`T9_STRATEGY=auto`, the library's defaults) beside `lfmm3d` at
  matched accuracy, `tools/fmm3d/run.sh`'s reading (CH9.1a2b2); B15's p = 8 named off matched where FMM3D plateaus.
  B15's own question (PlaneWave on a constant density, "against Rotation"): ours on the same sphere under Batched (T9's
  strategy, Laplace's default before T11) at p = 8 and 12, the errors at the samples side by side; PlaneWave holds if its
  φ and ∇φ are within 1.5× of Batched's at each p (the factor T9 read between Laplace's strategies' errors). Every point
  and box is not measured for Laplace (no box measure in `scaling`): named in the report.
- **G9** (`levels`): FMM3D's timed builds' per-level lines at the matched eps of 10⁻⁷ and 10⁻⁸ beside ours' "Levels"
  table at the same ε (the split read), per level the M2L seconds of each.
- **memory**: ours' memory per node (`--node-memory`, the ranks' `Pss` summed over the node, the peak over the run) beside
  FMM3D's launch peak (`maxrss.py`, the launch's peak resident size) at the same ε: two measures, named, never a ratio
  read as like for like.
- **Multi-node rows** (Also): CH9.1b §2's reading (`ch9-1c-tables.py nodes`): strong efficiency from one node's best split
  to 2 and 4 nodes, build + evaluation and the evaluation alone, at the closing defaults (no flag), set beside CH9.1b's.

## Protocol (decisions 2–5)
- **2. The campaign protocol of #344's question 3** (REPEAT 1 with launches A and B, matches as CH9.1a1, locust's matches
  from Kathleen's grid), but each row at **its own ε from the matrix** (D1 on tier 1's `node` rows, T3 elsewhere) and the
  `levels` rows at D1 (G9's 10⁻⁷ among them; they share the directory of their problems' `node` rows).
- **3. Ours at two splits**: the node's split (`splits`, CH9.1c2: Kathleen 4 × 10, locust 4 × 18) and one rank of every
  core (1 × 40, 1 × 72; the best split on CH9.1c2's small flagged trees); `CROSS_SPLIT` the node's split. Recommended over
  four splits (the four were measured in CH9.1b and CH9.1c2 on the core rows: the node's split is within 1.04–1.08 of each
  case's best) and over one (the small trees' best is 1 × cores).
- **4. Tier 1's core rows rerun at D1 whole** (ours and FMM3D's timed calls at this binary), not only their three missing
  ε: one campaign at one library state (group C's `FormChoice::Matrices` moved the small trees' builds). About 1 h more on
  Kathleen. "The four splits on the core rows": done (CH9.1b and CH9.1c2 ran ours at four splits on both machines; §3
  above), cited.
- **5. Tier 6**: `t1-w2-100` and `w1-1000`, `pw-1000` run (`fastker` alone, the matrix's). `t1-w1-500`, `t1-w3-100`,
  `t1-w3u-500` closed: 13.5 h on Kathleen and 18.7 h on locust for three rows (FMM3D on one thread at 10⁶–2.4·10⁶ points
  in 1–3 h per launch), and B6's question (ours on one thread) is answered by four `t1` rows (W1 at kD = 100, W3 at 30, W4's
  cube at 10, W2 at 100); the report states their ratios and the closed rows' estimates.
- **6. SCTL on locust**: stated scalar (CH9.1c2 §5's disassembly), no NEON build: SCTL's 4-wide double vector has no NEON
  form, so a vectorised `fastker` on aarch64 is a port of FMM3D's dependency, outside this project; the report repeats the
  statement beside locust's tables. Recommended over porting.
- **7. The Kathleen `v8-w1-500` grid** runs without 3·10⁻³ (`GRID` without it for that row's launch; its matches named).

## Changes
- `tools/helmholtz/ch9-1c-tables.py`: `expected_outputs` knows the `laplace` run (`laplace-<id>/`,
  `laplace-<id>-fmm3d/matched.txt`); a `memory` table (ours' node memory beside FMM3D's peak, two measures); a `cross`
  table (both codes per row and ε: all-target ℓ2, samples ℓ2, worst box and its level, the samples ÷ all-target ratio for
  B19); a `levels` table for G9 if `trace`'s parser does not already serve it; `selftest` cases for each.
- `tools/helmholtz/tasks/ch9-1d-runs.sh`: the campaign's jobs (the rows, ε and splits per job, `GRID_DIR`), one place for the
  commands the report's reproduction names.
- Report `tetraleaf-validate/results/helmholtz-ch9-1d.md` (d1's sections; d2 appends its own).
- Docs: `tetraleaf-validate/CLAUDE.md` (one line), roadmap (CH9.1d split into d1 and d2; d1 ticked; CH6.1i under d2),
  progress.
- No library code; Laplace untouched (its rows run its defaults).

Data movement: none changed (no library code).

## Tests that prove it
- `ch9-1-tables.py selftest`, `ch9-1c-tables.py selftest` (new cases: the `laplace` outputs, the `memory`, `cross` and
  `levels` tables).
- Every launch's errors within ε at the samples (the harness's line), every case one checksum across splits and launches
  on a machine; the accuracy rows per their reading above.

## Checks
`/verify` for a branch of scripts and documents (Python `selftest`s; `cargo` only if a crate changes, which none should).

## Machine runs (CH9.1d1)
The launch model (`ch9-1-tables.py matrix`, CH9.1a1's dry runs, margin 1.25, two splits): Kathleen about 23 h, locust
about 15 h (tier 6's closed rows out).
- **Kathleen**, `singlenode` jobs of at most 6 h, one at a time beside the lanes' (the per-user cap of 2), the slow nodes
  excluded (c11b-004, c11b-013, c11a-011), into `/scratch/scratch/ucahtbe/fmm/runs/ch9-1d/<job>`:
  - `k-grid`: `problems grid` for every d1 `node` row (resumable: the store skips what it holds); its directory is every
    later job's `GRID_DIR` and locust's.
  - Then the steps of `tools/helmholtz/tasks/ch9-1d-runs.sh`, one job each (or two where short), into `runs/ch9-1d/<step>`:
    `t1a` (tier 1 at D1: W1 at kD = 100, 500, W2 at 500, W3 at 100, W3 at 10⁶ and kD = 500, and `lv-*`, whose problems' ours
    must share the directory), `t1b` (the other tier-1 `node` rows at D1), `a` (the `t1`, `memory`, real-k, dipole and
    rustfft rows), `b` (`pot-*`, `b11-*`, M16, M22, M26 at real k, M18), `c` (`v8-*`, M21), `d` (Laplace's rows with B15
    under Batched, `b16-*`, `w1-1000`), `e` (`pw-1000`). The `lv-*` rows at D1 (10⁻⁷ among them, G9).
  - `k-nodes`: one `small` job, 4 nodes: CH9.1b's multi-node rows (W1, W2 at kD = 500, W3 at 100, W3 at 10⁶ and kD = 200)
    with `NODES=2` and `NODES=4`, `problems ours`, T3, after group D frees its nodes.
- **locust**, detached, `GATE=1`, after Kathleen's `k-grid` (the grid tables copied to `GRID_DIR`) and the locust queue:
  the same rows (`t1-w1-100` included: Kathleen ran it in CH9.1b, locust never), in the same groups, one launch of the
  script per group.

## Constraints and risks
- Constraint 1: no Laplace code touched; Laplace's rows read its defaults.
- No timed run on the M6. Kathleen within `tools/kathleen/README.md` (singlenode, 6 h; 4 nodes at most). One campaign per
  machine at a time (the slot ledger).
- Risk: Kathleen's singlenode cap shared with the lanes; the chain runs one job at a time and yields to the lanes' checks.
- Risk: FMM3D's memory at the large rows (W1 at 1000, the v8 rows): the matrix's builds per machine already narrow them;
  a launch out of memory is named and its matches taken from the remaining eps (as CH9.1a2a).
- Risk: a large run on locust during another lane's hold: `GATE=1` and the ledger.

## The user's cut of locust's run (2026-12-18, relayed by fmm-8a)
1. Ours on locust at the node's split 4 × 18 only (from `t1b` on; `t1a` ran both splits and is read at its best).
2. Closed on locust, covered on Kathleen: `m16-350`, `m16-700`, `m22-100`, `m22-500`, `m26-re-30`, `m26-re-100`, `m18-30`,
   `m18-40`, `m18-250`, `m21-750`, `m21-1000` (accuracy only).
3. Closed on locust, covered on Kathleen (B6): `t1-w1-100`, `t1-w3-30`, `t1-cube-10`, `t1-w2-100`.
The cut kept by the user after hearing CH7.7 needs no locust (2026-12-18, relayed by fmm-8a): no row or split added back.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. Split into CH9.1d1 and CH9.1d2 (above).
2. The campaign protocol with each row's own ε, `levels` adding 10⁻⁷.
3. Two splits (the node's and 1 × cores).
4. Tier 1's core rows rerun whole at D1; the four splits cited as done.
5. Tier 6: three one-thread rows closed with their cost; the rest run.
6. SCTL on locust stated scalar.
7. Kathleen's `v8-w1-500` grid without 3·10⁻³.
8. Tier 1's crosscheck (`cross`), which `t1a` and `t1b` left out (a defect of the step list, found by `notrun`): on Kathleen
   for all 27 tier-1 rows (step `t1-cross`, T3); on locust not run (the user's cut freed locust), NEON's evidence for the 14
   rows new in CH9.1d from the M6's box run (step `m6-t1`), as for the cut accuracy rows; the core rows' locust crosscheck
   is CH7.6's.
10. d1 and d2: d1's PR (#425) separate and merged when ready, d2 in its own PR (the user, 2026-12-19, through fmm-8a:
   overlap them to finish sooner); d2's campaign once per machine, group G's Also (B14/B15's sphere rows) in it.
9. The trace's new cause (8 vectors on W3 at kD = 100) becomes CH9.2 (several charge vectors per call), off the list, with
   no proposal §10 row now: CH9.1's interface rows (`vec8`) are CH9.1a2a's, inside CH9.1's row; whether several vectors
   get a row of their own is the next gate's question.

## Members (checkpoint)
- CH9.1d1: in progress. Plan (d563d8e8); the campaign script `tools/helmholtz/tasks/ch9-1d-runs.sh` and `ch9-1c-tables.py`'s
  `levels`, `memory`, `laplace`, potentials only in `compare`, the `notrun` outputs (and `main`'s stale `vec8` fixture of the
  selftest fixed). Kathleen: build 693679 done (07:24); grid 693682 done 07:24–09:56 (9,142 s; every launch exit 0
  but `v8-w1-500-grid-fastker-1e-3`, killed out of memory, exit 137: like CH9.1a2a's 3·10⁻³, its matches from the
  remaining eps; W1 at kD = 1000 and the plane wave at 1000 imported from CH4.5's grid). Step `a` 693700 done 09:57–10:58
  (314 launches, every one exit 0; archived `fmm-archive/kathleen/runs/ch9-1d/a`). Step `t1a` 693683 done 09:57–11:10 (214
  launches, exit 0), but its `lv-*` rows matched at the matrix's T3 only: the stage `eps` read each row's ε from the
  matrix, not EPS (fixed in 9586dd26: `ch9-1-tables.py eps --eps`, passed by `ch9-1-runs.sh`); step `t1a-levels` reruns
  their matches and timed builds at D1 (10⁻⁵ and 10⁻⁷'s matches added), keeping the node rows' lines: 693715 done
  13:54–14:05, every case of `levels` (10⁻⁷, 10⁻⁸) traced.
  The multi-node rows 693684 (4 nodes `small`, after group D's 693680) done 12:46–12:55, every step passed (archived
  `nodes2`, `nodes4`; one node's from `t1a` and, for W3 at 10⁶ and kD = 200, `t1b`).
  Steps `b` + `c` 693712 done 10:58–13:54 (b 4,877 s, 446 launches; c 5,661 s, 70): exit 0 but FMM3D's own failures at
  10⁻³, `cross-m18-250-default-1e-3` and `cross-m21-750-fastker-1e-3` (`ier = 8`, the plane-wave workspace, as CH9.1a2a's
  coarse eps) and `cross-m21-1000-fastker-1e-3` (killed out of memory; the job's OOM state): those FMM3D cells are missing,
  ours ran on every row and ε (all-target ℓ2 within ε everywhere; the worst boxes beyond D1 up to 212 ε, M21 at kD = 1000
  and 10⁻⁸ ∇φ, reported, not gated).
- CH9.1d2: next, after group D merges. Note (fmm-8a, 2026-12-18): on `main` `helmholtz_accuracy` ignores the shared flags
  its loop does not copy (`--wave-sources`, group D's new ones) until group D's 4d27b913 merges; d2's CH6.1i runs through
  `helmholtz_accuracy` after that merge.

- Kathleen findings so far (for the report): steps `t1b` (693714 step 1, 24 min, 932 launches) and `d` (5.1 h, 32 launches,
  `helmholtz_boxes` on W2 at kD = 500 about an hour per ε) exit 0; step `e` cut by the job's limit and resubmitted alone
  (693813). The merged comparison (`fmm-archive/kathleen/runs/ch9-1d/merged`): 213 node runs, ours ÷ FMM3D gmean 0.36
  (closest), 8 flagged; the trace (693815, `trace/`): seven the build on small trees (CH4.7's cause), one `v8-w3-100` at
  10⁻³ (8 vectors: ours' P2P 11.3 s against FMM3D's 5.5 and the RCR levels 4–5 9.3 s against 0.9 at level 5, linear in the
  vectors where FMM3D's vectorised call amortises; a follow-up). `v8-w1-500` at 10⁻³ matched 2,057× off (FMM3D's coarse eps
  out of memory): off matched, named. B15: PlaneWave 0.95–1.20× Batched's errors on the constant-density sphere (within
  the plan's 1.5×). Laplace's sphere at p = 8 builds in 1.8 s (the plan 1.45 s) against p = 12's 0.66 s: a note for group G.
- M6 (the user, 2026-12-18, relayed by fmm-8a): NEON accuracy, ours only, on the real-k accuracy rows closed on locust
  (`ch9-1d-runs.sh m6`, `helmholtz_boxes --study single`), running from 17:25 into `fmm-archive/m6/runs/ch9-1d/m6`;
  m21-1000 not run (does not fit 24 GB), m16-700 and m21-750 at 10⁻³ and 10⁻⁶ only; `m26-yk-*` with CH9.1d2.

- locust: done 16:09–22:48 (1,438 launches, every one exit 0; archived `fmm-archive/locust/runs/ch9-1d/l`); 224 node runs,
  ours ÷ FMM3D gmean 0.29, 5 flagged (W2, W3 at kD = 10): their trace queued in the ledger behind groups G and E.
- Report draft `tetraleaf-validate/results/helmholtz-ch9-1d.md` from `ch9-1c-tables.py`'s tables (its builder outside the
  repository, the tables regenerated from the archive); waits for locust's trace and the M6.
- The Laplace sphere's build at p = 8: the leaf of 64 points and the empty boxes (the locust lane's counts), group G's
  (CH4.0g, CH4.0k, in flight): a pointer in the report, no Also (the locust lane, 2026-12-18).

## Pending runs (CH9.1d2, branch `tbetcke/h-ch9-1d2`; CH9.1d1 merged as #425, 49aff5d3)
- Done: Kathleen 693931 (4 nodes `small`, 09:15–10:10): the rebuild at aedbc585 (groups D, G merged) and the d2 grid in four
  `srun` streams, 13 tables, every launch exit 0; 693931's CH6.1i job 693933 (09:08–09:15, `fmm scan a22`, 20 launches exit
  0) and the A22 rerun on the constant density 693934 (09:16–09:21); archived `fmm-archive/kathleen/runs/{ch6-1i,ch6-1i-a22}`.
- Kathleen 693951 (`d2-ck`) and 693952 (`d2-yk`, `d2-cross`, `d2-laplace`), `singlenode`, from 10:10, in the tree
  `src/tbetcke_h-ch9-1d` (`TETRALEAF_KATHLEEN_DIR`: the d2 branch has no tree there).
- locust: detached from 10:10, `GATE=1 SPLITS=4x18 GRID_DIR=/data/ucahtbe/runs/ch9-1d/k/grid
  tools/helmholtz/tasks/ch9-1d-runs.sh /data/ucahtbe/runs/ch9-1d/l2 d2-ck d2-yk d2-cross d2-laplace` (log `l2.log`).
- The M6: `m6-d2` (from 09:05) then CH6.1i's `fmm scan` (`ch6-1i-chain.sh`, into `fmm-archive/m6/runs/ch6-1i`).

## What is left
1. CH9.1d1: the locust trace (above); the M6's tables (`ch9-1c-tables.py boxes <m6> --cross-dir <Kathleen merged>`); the
   report `tetraleaf-validate/results/helmholtz-ch9-1d.md` (the draft's PENDING marks: locust's traces, the M6 rows); its
   builder, prose and tables copied to `fmm-archive/m6/runs/ch9-1d/report-builder/` (`build_report.py` reads its
   `prose/`, `k-tables/`, `l-tables/`, `m6-tables/` beside it: copy it back to a scratch directory or point its `S` there;
   the tables come from the archive's `merged/` directories by `ch9-1c-tables.py`); the
   roadmap (tick CH9.1d1, the parent's line stays open for d2), the progress entry, `/verify`, the self-review, the PR
   ready and merged on green.
2. CH9.1d2 (after d1): the `ck-*`, `ckc-*`, `yk-*`, `m26-yk-*`, `m33-*` rows under group D's defaults (#420 merged) on
   Kathleen and locust, `m26-yk-*` also on the M6 (NEON, ours only, as `m6`), and CH6.1i (its plan still to write).

## Open questions
None (each taken as recommended above).
