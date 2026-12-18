# Group C: CH4.7b2c, CH4.7b2d2, CHA.13a, CHA.7d5, CH4.3f, CH4.7b2b, CH4.7c

Started 2026-12-18 on `tbetcke/h-group-c` (Kathleen lane; `/next-task group-c`). Roadmap: "The merged groups
(2026-12-17)", group C ("CH4.7b2b's choice is priced by the time rule and `HelmholtzCosts`, which CHA.13a, CHA.7d5 and
CH4.3f refit; apart, each refit moves the choices and CH4.7b2b's campaign runs again. CH4.3f's drift diagnosis and
CHA.13a's isolating stage come first; CH4.7c runs on the same cases."). Proposal: §10 CH4.7 (CH4.7b2b–c, CH4.7b2d2,
CH4.7c), CH4.3 (CH4.3f); CHA.13a and CHA.7d5 are HA tasks (no §10 row; acceptance the roadmap's *Done when* with
constraint 1). The PR is `Part of #145` (H4's issue) for the CH4 members.

## Members

The checkpoint of the group (the lane rules, #405/#407): each member's state and commits; a session after a summary or
a restart resumes from this table, "Decisions taken as recommended" and "Pending runs".

| # | Member | State | Commits |
| --- | --- | --- | --- |
| 1 | CH4.7b2c The counted quadrature handed to the build | Kathleen done; locust's 4 × 18 parts in the locust session | 681e3aa0 |
| 2 | CH4.7b2d2 The build without a far field | code done (depth ≤ 1: the box counts and near prices skipped; no waves geometry where no level has waves); bit for bit at 1, 2, 4 ranks; first A/B (depth 0 only) 0.94–0.97; depth-1 A/B job 693632 | 9f2f7168, c1227692 |
| 3 | CH4.3f The time rule's costs at many ranks per node | drift diagnosed (693614); waves explained (693617); the waves' source pass per source (σ = 0.36) committed; verification job 693631 (Kathleen), locust's in the campaign | 08cec142 |
| 4 | CHA.13a The two cost models' diagonal pair | **done** (decision 8; report §4); NEON isolate in the locust session | – |
| 5 | CHA.7d5 NEON's small diagonal levels in the cost model | both candidates reproduced from CHA.7d3's archive (`group-c-tables.py cache`); held-out W1 at kD = 250, 350, 400 in the locust session; reading: time weights, the lower held-out measure over the five W1 files | 36f6aeb4 (stage) |
| 6 | CH4.7b2b The rule as the default | x86 done: `Matrices { 1 }` the AVX-512 and AVX2 default (`FormChoice::Machine`); NEON in the locust session (its default `Rules` until then) | aada3eb4, 211ebba6, ddfbff68, 79fe7948 |
| 7 | CH4.7c The leaf rules | A9 considered (decision 10); A11's `leaves` stage in the locust session | |

### Results so far
- **CH4.3f's drift (job 693614, node-c11a-037, `main`'s binary, W3 at kD = 200, three rounds;
  `group-c-tables.py drift`).** At 1 × 40 the same setting's evaluation runs 1.20× (10⁻⁶) and 1.23× (10⁻⁸) slower by the
  fourth build of a launch (medians: 1.79 → 2.20 → 2.37 → 2.14 s; 2.24 → 2.68 → 2.74 → 2.77 s), its pages 85–94 % on NUMA
  node 0 against 70–73 % in a launch of one build; at 2 × 20 (a rank per socket) the four builds run alike (1.004–1.006×,
  pages 50/50) and as fast as the first 1 × 40 build; under `numactl --interleave=all` the drift goes (1.02–1.03×) but every
  build runs 1.04–1.06× slower than the first 1 × 40 one. Within one build four evaluations run alike (1 × 40, `eval4`:
  1.78 s, the first build's). The drift is the placement of a later build's memory: pages the process freed and reuses stay
  on node 0, where the build's thread first touched them. The reading fixed in the plan holds (≥ 1.05× in 1 × 40, ≤ 1.03×
  at 2 × 20 and interleaved, numastat on one node).

- **CH4.7b2c (job 693616, node-c11a-079, `ab main b2c`, three launches A B B A A B, `--settings defaults`; `group-c-tables.py
  ab`).** Every checksum `main`'s. CH4.5's large cases at 4 × 10: the waves' tables part 15.1 → 7.6 ms (W1 at kD = 100,
  10⁻⁸), 10.8 → 3.9 ms and 34.3 → 13.5 ms (W3 at kD = 100, 10⁻⁶ and 10⁻⁸: the assigned `Global` locals' weights count the
  quadratures first); builds 0.96–0.995×; "replan" unchanged (its count is the one now handed on). The flagged runs within
  spread (0.98–1.02×), as none counts twice under the defaults; under `--form-choice build` 0.98–1.00×.
- **CH4.7b2d2's baseline (the same job's `main` side).** The one-leaf builds: W1 at kD = 10, 2 × 20: 3.07 ms (counts
  0.80, operator 0.60 with RCR tables 0.18 and the waves' geometry 0.10, evaluator 0.40, octree 0.41, settings 0.27, routes
  0.22), the evaluation 1.91 ms at one thread (1.94 ms in job 693632's branch launches); W2 at kD = 10, 4 × 10: 4.65 ms (counts 1.18). FMM3D's calls 2.7 and 5.0 ms.
- **CH4.7b2b's fold (aada3eb4).** `planned_builds` (quadrature, the form's tables, RCR's M2L tables per level) serves the
  pool's work and the form choice; the form choice prices a waves level without its counted quadrature and the diagonal
  form with its RCR tables, at the form's planned degree (`helmholtz_m2l` passes at 1 rank).

## Goal
One PR that settles the Helmholtz host's choices for small and large trees on refitted cost models: the counted quadrature
reused by the build (1), a direct-sum path for one-leaf trees (2), the Kathleen drift diagnosed and the time rule's costs
read per ranks per node (3), the two models' diagonal pair explained (4), NEON's small diagonal levels priced (5), then one
campaign per machine that adopts (or not, per class) CH4.7b2a's build-aware form choice (6) and weighs the leaf rules (7).

## Acceptance (the roadmap's *Done when*, verbatim)
- **CH4.7b2c:** `PlaneWaveM2l::build` takes a level's quadrature where the operator counted it first (the `Global` weights
  on several ranks, Yukawa's Auto choice, CH4.7b2a's form choice on every waves level with V pairs), so that no level
  counts its nodes twice; the tables bit for bit; the build's "replan" and waves parts against `main` on CH4.5's large
  cases at 4 × 10 and 4 × 18 (three launches).
- **CH4.7b2d2:** a tree without a far field (one leaf) built with only the steps a direct sum needs, bit for bit the FMM
  path's at every rank count; the one-leaf flagged runs' builds against `main` (W1 and W2 at kD = 10 on Kathleen, W2 at
  kD = 10, 10⁻⁸ on locust; three launches).
- **CH4.3f:** the waves' cost per box at one rank per core on W3's dense levels explained (Kathleen 40 × 1, W3 at
  kD = 500, 10⁻⁸, level 4: 20.5 s against 2.5 s at 1 × 40, the form 2.6 s; CH4.3b2c's report §8) and the time rule's
  costs fitted per ranks per node (or read from the rank's share), the dense-level misses at one rank per node (3.5 % and
  2.2 % of the levels' time, its §5) refitted or closed, verified as CH4.3b2a on Kathleen and locust at 1 × N and N × 1.
  Also (B12): first Kathleen's drift within a launch diagnosed (CH4.3b2c §6: the same setting 1.09–1.20× slower the
  second time; an `off, off` launch, `numastat`, 2 × 20 against 1 × 40), before constants are fitted again.
- **CHA.13a:** the step's cause found and the time rule refitted on it, or the difference kept and stated as two
  measures; the `the_two_models_price_the_pairs_alike` band moved with the record. Also (A32): before either model is
  refitted, a stage that isolates the diagonal pair from the box (a level with the form forced, pairs per box varied) and
  one that runs RCR.
- **CHA.7d5:** the term fitted (CHA.7d3's `diagonal_cache`, with the case weights compared) and verified held out on W1
  at kD where the levels cross it, or the deviation kept and stated.
- **CH4.7b2b:** the campaign (three launches per setting) on CH9.1c's nine flagged runs, CH4.5 §3.4's six Kathleen rows
  and CH4.5's large cases, on Kathleen and locust, reads the adoption rule (geometric mean of build plus one evaluation
  over the flagged runs and the six rows at most 0.95 of today's, no large case slower than 1.03×, every changed choice
  within ε; else the class keeps today's rule) per class; the default changed where it passes (the calibrations made
  under the old default listed and each said to bind or not); each flagged run against FMM3D's call, those that stay
  named with the cause. Alsos: restrict the moves to levels where the build decides (read by the campaign); the waves
  priced without wasting their count (1 does it); fold `planned_table_builds` with `planned_form_builds`, one planned
  build model; re-read the pool's caps on the refitted models.
- **CH4.7c:** A9's density-aware leaf rule weighed beside c_leaf, and A11's 128 against 256 points per leaf on NEON (W1
  and W2 at kD = 250–1000 on locust at 1 × 72 and 4 × 18, the build and the evaluation apart), each adopted or recorded
  as considered.

## Read first
- Records: `docs/helmholtz/tasks/CH4.7a.md`, `CH4.7b1b.md`, `CH4.7b1c.md`, `CH4.7b2a.md`, `CH4.7b2d1.md`, `CHA.13.md`,
  `CHA.7d3.md`; reports `helmholtz-ch4-3b2c.md` §6 (drift), §8 (many ranks per node), `helmholtz-ch4-7a.md` §3a–§4 (the
  one-leaf builds' parts), `helmholtz-ch4-7b2a.md`, `helmholtz-ch4-7b2d1.md`, `helmholtz-cha-7d3.md` §4.
- Code: `tetraleaf-tables/src/helmholtz/plane_wave/merge.rs` (`PlaneWaveM2l::build`, `build_levels`) and `quadrature.rs`;
  `tetraleaf-exec/src/helmholtz/operator.rs` (`Kernel::wave_counts` and its cache, the build at "PlaneWaveM2l::build",
  `planned_form_builds`, `planned_table_builds`, `plane_wave_waves`); `helmholtz/fmm/build.rs` (`Levels::wave_counts`,
  the build's steps); `cost/helmholtz.rs` (`TableBuildCosts`, `HelmholtzCosts`, `DiagonalCosts`); `helmholtz/machine.rs`;
  `tests/helmholtz/machine.rs` (`the_two_models_price_the_pairs_alike`).

## Changes

**1. CH4.7b2c** (tetraleaf-tables, tetraleaf-exec; Helmholtz only):
- `PlaneWaveM2l::build(k_root, degrees, precisions, reach, counted, parts, store)`: `counted: &[Option<Quadrature>]`,
  empty or one per level; a level whose `counted[l]` is `Some` takes it in place of counting its nodes (asserted to be
  the level's: κ_l's bits, the precision, the reach), so the tables are the counted build's bit for bit. One `build` per
  family stays (CHA.5e); every caller passes `&[]` where it counted nothing.
- `Kernel::wave_counts`' cache keeps the quadratures (`Arc<Quadrature>`), the counts read from them; the operator's
  build hands the cached quadratures of the levels it builds. The builder's own count before the operator exists
  (`Levels::wave_counts`, Yukawa's raised price, CH2.1d3c2) goes into the operator's cache through a crate-private seed,
  so it is not counted a second time either.
- Data movement: none (host tables).

**2. CH4.7b2d2** (tetraleaf-exec; Helmholtz only; as built, decision 6): on a tree of depth ≤ 1 (the agreed octree's)
the build counts no box's subtree and prices no near rule (`far_field`, `no_near_prices`), and no level without waves
builds the merge's geometry; the evaluator's P2P is the direct sum and stays, so the output is the FMM path's bit for
bit (the trusted path `HelmholtzTuning::far_steps_everywhere`). The plan's first idea, a direct evaluator in place of the
plan and the operator, was not built (decision 6).

**3. CH4.3f** (no code unless the fit needs it): stages `drift` and `ranks` of `tools/helmholtz/group-c-runs.sh`
(below); the time rule's constants per ranks per node where the diagnosis gives a per-rank-share term, in
`helmholtz/machine.rs`.

**4. CHA.13a**: stage `isolate`: W1 and W3 (pairs per box high and low), the diagonal form forced
(`--diagonal-costs form`) and RCR forced (`--diagonal-costs rcr`), `--levels`, at 1 × 40 and 1 × 72, the levels' times
against pairs and boxes; the fit separates a per-box term (conversions) from the per-pair product. Refit
`DiagonalCosts` or `HelmholtzCosts`' diagonal term on it, or state the two measures; move the test's band.

**5. CHA.7d5**: the `diagonal_cache` term of CHA.7d3 fitted on locust (the levels' signature values per node against the
L3), verified held out on W1 at the kD where the levels cross 1.7 × 10⁶ values.

**6. CH4.7b2b**: `FormChoice::Build { n: 1 }` the default per class where the adoption rule passes; one planned build
model (`planned_table_builds` and `planned_form_builds` folded); the moves restricted to build-decided levels if the
campaign reads that; the pool caps re-read.

**7. CH4.7c**: the leaf rules weighed on 6's cases; no default change unless the campaign gives one.

## Tests that prove it
- 1: tables: `build` with each level's `Quadrature::with_reach` handed equals the build without (bit for bit, every
  level's tables and shifts; a store run too), a mismatched quadrature panics; `print_the_hashes` before and after.
  exec: a counter of quadrature counts (test hook) shows one count per level on the form choice, Yukawa's Auto and
  `Global` weights paths; the FMM's outputs bit for bit `main`'s (the harness A/B `cha-5d-ab.py`).
- 2: a one-leaf FMM (W1 and W2 at kD = 10's sizes, a few hundred points; charges, dipoles, gradients on and off, several
  vectors) against the FMM path forced (a test hook) bit for bit at 1, 2, 4 ranks (`helmholtz_fmm`'s MPI executable),
  and against `direct_sum` within the P2P contract; the report says the path taken.
- 3–7: runs (below); the time rule's and cost models' unit tests move with any refit, the machine tests' bands with the
  record.

## Checks
`/verify`: the M6 `cargo fmt`, Clippy and the tests of the crates touched (tables, exec, validate), the MPI list at 2 and
4 ranks; Kathleen `check.sbatch root strict` and `mpi.sbatch` for the workspace checks (the Kathleen lane's rule);
`print_the_hashes` before and after 1.

## Machine runs
- **Kathleen** (slot ledger, one line per campaign; `singlenode`, c11b-004 and c11b-013 excluded):
  - `drift` (CH4.3f, first; built from `main`'s code, the runs need no change): W3 at N = 10⁶, kD = 200, ε 10⁻⁶ and 10⁻⁸,
    `--diagonal off,off,off,off` at 1 × 40 and at 2 × 20 (a rank per socket), `numastat -p` of the ranks after each run,
    and the same at 1 × 40 with `numactl --interleave=all`; plus `--evaluations 4` in one build. Reading, fixed now: the
    drift is "within the launch" if the second `off` is ≥ 1.05× the first in both layouts' medians of three launches; its
    cause is NUMA placement if the interleaved or 2 × 20 launch removes it (≤ 1.03×) and numastat shows the 1 × 40
    launch's pages on one node.
  - `ranks` (CH4.3f): W3 at kD = 500, 10⁻⁸ and W1 at kD = 500, 10⁻⁶, 10⁻⁸ at 40 × 1, 2 × 20, 4 × 10 and 1 × 40,
    `--levels`, the waves' level 4 per box and its sources per rank (ghosts) against the one-rank constant.
  - `isolate` (CHA.13a), the campaign of 6 (`flagged`, `rows`, `large`, A B B A, three launches per setting), 1's
    "replan"/waves parts at 4 × 10 and 2's one-leaf builds against `main`.
- **locust** (one holder; queued behind the Mac lane's hold to 2026-12-18 05:30): CHA.7d5's fit and held-out runs, 1's
  parts at 4 × 18, 2's W2 at kD = 10, 10⁻⁸, 3's 72 × 1 and 1 × 72, 4's `isolate` on NEON, 6's campaign, 7's A11 runs.
- Decision rules, before the runs: as each member's acceptance states; a time read on medians of three launches; errors
  on `helmholtz_accuracy`'s samples (relative ℓ2 of φ and ∇φ against the sampled direct sum), the target ε.

## Constraints and risks
Constraint 1: no Laplace path is touched (tetraleaf-tables' change is in `helmholtz::plane_wave`, Laplace's `plane_wave`
untouched; no tetraleaf-plan, octree, simd or Laplace kernel change), so no D9. Constraint 9 (rules functions of k, w, p,
ε): the per-ranks-per-node constants read the layout, which is a machine input like the class, stated in the record.
Risk: the group is large; each member is its own commits and its own checkpoint here.

## Decisions taken as recommended
(standing rule, 2026-12-17; each also in the roadmap's decision table and the PR)
1. CH4.7b2c's interface: a `counted` slice on the one `build` (recommended) rather than a second constructor.
2. The builder's pre-operator count seeds the operator's cache (recommended), so Yukawa's raised price counts once too.
3. CH4.7b2d2's condition: the agreed tree's depth (recommended), not a point count, so the path is exactly the case with
   no far field; depth 0 at the plan, widened to depth ≤ 1 after the A/B showed the flagged trees are depth 1 (8 leaves on
   level 1: the root's children all touch, so no V, W or X pair).
4. CH4.3f's drift reading as fixed under "Machine runs" before the runs.
5. CH4.3f's drift: no library change in this group (the first build of a process is unaffected and a rank per socket
   removes it); Kathleen's timed launches keep one setting per launch (or a rank per socket), as the skill's rule says,
   now with its cause. A first touch of the build's stores on the pool's threads is a follow-up line (recommended), not
   this group's.
6. CH4.7b2d2's design: one build path; on a tree whose agreed octree has depth 0 the build counts no box's subtree and
   prices no near rule, and no level without waves gets the merge's geometry (`split_waves`, every tree); the evaluator's
   P2P stays (it is the direct sum). The trusted path is the hidden `HelmholtzTuning::far_steps_everywhere` (recommended
   over a second evaluator, which every getter of `HelmholtzFmm` would have to serve, for at most ~1 ms more).
7. CH4.7b2b's fold: the form choice's waves priced without their quadrature (counted by the pricing, handed to the build
   since CH4.7b2c), the diagonal form with its RCR tables, at its planned degree (recommended; an opt-in rule's pricing).
8. CHA.13a: the difference kept and stated as two measures, no refit (recommended): the isolated pair has no step at
   q ≥ 90, RCR grows past q³ from p ≈ 50, and pricing that growth in the time rule moves no choice (the form beats RCR
   1.15–11× wherever a class passes, and the rule gives it those levels); the test's band [1, 5] stays, its docs naming
   the record.
9. CH4.7b2b's candidates and reading (fixed 2026-12-18 02:10, before the `matrices` runs; the AVX-512 rounds of `build`
   and `decided` read before it, the record says so): the campaign weighs `build` (CH4.7b2a's rule), `decided` (moves
   only where the build decides, the Also) and `matrices` (Batched's levels alone, added after `build`'s first AVX-512
   rounds showed its losses all moves of the diagonal form). Per class the default becomes the candidate that passes the
   adoption rule (geometric mean of build plus one evaluation over the flagged runs and the six rows ≤ 0.95 of
   `rules`', no large case above 1.03×, every case whose choice moves within ε) with the lowest geometric mean; where none
   passes, the class keeps `rules`.
10. CH4.7c's A9 (the density-aware leaf rule): recorded as considered, not built (recommended): CH4.3e's c_leaf 4 gain
   is the under-resolved W3's alone, and the P2P phase contract already caps the work per leaf; a width cap only above a
   point count changes only trees the time rule and the near rules already price.

11. CH4.3f's price per source a rank computes as an opt-in (`HelmholtzTuning::rank_wave_sources`, `--wave-sources ranks`),
   not the default (recommended; the self-review's B1): the summed sources depend on the partition, and constraint 9
   forbids a per-level decision from a rank's share of the boxes, which constraint 2 (P ranks bit for bit the one-rank FMM)
   rests on. A departure from CH4.3f's "or read from the rank's share" for the defaults, stated with the opt-in's measured
   gain (W3 at kD = 500, 10⁻⁸, 40 × 1: 23.76 → 6.59 s) and the existing advice (a few ranks per node with threads). The x86
   campaign (693633, 693641, 693643) ran with the price on; `rules` against `matrices` reruns on the final binary.

## Pending runs
PR #411 (draft).

| machine | job | what | output | waits on it |
| --- | --- | --- | --- | --- |
| Kathleen | 693644, then the MPI job | `check.sbatch root strict`, then `mpi.sbatch 1 2 4 8` (79fe7948) | `/scratch/scratch/ucahtbe/fmm/logs/` | `/verify` |
| locust | queued (slot ledger, after 03:30) | rebuild the branch binary, then `tools/helmholtz/group-c-locust.sh /data/ucahtbe/fmm/runs/group-c/bin/main-helmholtz_accuracy /data/ucahtbe/fmm/runs/group-c/bin/branch-helmholtz_accuracy /data/ucahtbe/fmm/runs/group-c` detached | `/data/ucahtbe/fmm/runs/group-c` | NEON's members |

Finished and read: 693614 drift, 693616 and 693628/693632 `ab`, 693617 `ranks`, 693618 `isolate`, 693631 CH4.3f's verification, 693633 and 693641 the campaigns, 693643 AVX2's large cases again.
Raw outputs are fetched to `~/projects/fmm-archive/kathleen/group-c/` (`rsync … --exclude bin`).

## Open questions
None (the lane rules: each question takes the recommended option, recorded above).
