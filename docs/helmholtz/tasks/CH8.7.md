# CH8.7 The cut and the assigned locals beyond uniform workloads

Started 2026-12-15 on `tbetcke/h-ch8-7`. Roadmap: H8, "CH8.7 The cut and the assigned locals beyond uniform workloads"
(added at the HR, H0 and H8 gate, review 2026-12-14, A24, A25, A26, B35, with A27's and L15's Also; the user, 2026-12-14:
"Accept all (Recommended)"; off the priority list, taken by name on the Kathleen lane, whose list is done). Proposal: no
§10 row (a gate's follow-up); §2 (constraints 1, 2, 7, 9); §6.6 (the distributed path); §9.1 (W1–W4).

## Goal
Read the work-weighted cut and the 4 GiB cap again under `GlobalAssignment::Assigned` on workloads beyond uniform ones
(W2, W4's Plummer sphere), check 10⁻⁸ and complex k at 4 × 40 for bits and memory, and stop the default multi-rank
build from building its plan once more than it needs.

## Acceptance (the roadmap's *Done when*, verbatim)
"at 4 × 40 on Kathleen under `Assigned`, the cut off and on on W1 and W2 at kD = 500 and W4's Plummer sphere, three
launches per setting, read on the evaluation time (a reading stated before the runs); the cap 1 against 4 GiB on W1 at
kD = 1000, three launches each; one launch at 10⁻⁸ and one at complex k at 4 × 40, bits against fewer ranks and memory,
untimed. Also (A27, L15): the second plan skipped where no box would be copied (4 × 10 copies none), and the 40 × 1
against 4 × 10 reversal under `Assigned` measured."

## What the findings say, checked against the tree (2026-12-15)
- **A24** (`helmholtz-ch8-2.md` §5): the cut stayed off by the busiest rank's net compute while the evaluation was faster
  with it in 11 of 12 pairs; all under `Shared`. No cut-on launch exists under `Assigned`.
- **A25**: W2 and W4 never ran on several nodes in H8; W3 is uniform (§9.1).
- **A26**: the 4 GiB cap rests on W1 kD = 1000 at 2 nodes (3.6 %), which CH8.6's `Shared` rows did not reproduce.
- **B35**: H8's evidence is ε = 10⁻⁶, real k, charges.
- **A27, L15, and where the cost is.** `Plan::with_assignment` (`tetraleaf-plan/src/plan.rs`) already skips its own
  rebuild when the assignment leaves no box to another rank. The extra build A27 measured is in
  `helmholtz/fmm/build.rs`' `replan_after`: under `Assigned` without a raised V level it drops the plan in hand and builds
  a fresh one with the rule (`plan_on` → `Plan::with_rules_on`), whose first build is the plan it dropped, bit for bit (the
  same index, keys, map and near rules: the comment there says so). So the default multi-rank build makes the first plan,
  the same plan again, and the rule's rebuild where a box is left: three builds where two suffice, and two where one
  suffices (W3 at 4 × 10 leaves none). "Where no box would be copied" read as where no box is left: a box left with rows
  moves work though no copy goes (W1 at 4 × 10: 7 left, none copied, the busiest rank's `Global` seconds 0.666 → 0.553,
  `helmholtz-ch8-6.md` §4), so skipping there would lose it; a box left without rows changes no row, and the remaining
  rebuild in that case is a small cost not worth a second test path (reported, not changed).

## Changes
1. **`tetraleaf-plan`** (question 1: an interface change, opt-in, Laplace never calls it):
   `Plan::with_global_locals_on(self, octree, index, rules) -> Result<Plan, PlanError>`: with `self` the plan of
   `Plan::with_rules_on(octree, _, rules)` built with `rules.global_locals` `None`, it returns what
   `Plan::with_rules_on(octree, index, rules)` returns, bit for bit, without the first build: the offers' all-gather, the
   assignment, and the rebuild on `index` only where a box is left (`with_assignment`, unchanged). With
   `rules.global_locals` `None` it returns `self`. `index` must be `BoxIndex::of_octree`'s (checked as `with_rules_on`
   checks it, `PlanError::IndexMismatch`, agreed). Collective as the rule's part of `with_rules_on` (an all-gather, an
   all-gather-v, one all-reduce). `with_rules_on`, `with_rules` and `Plan::new` are unchanged.
2. **`tetraleaf-exec`** (`helmholtz/fmm/build.rs`, `replan_after`): without a raised level, under `Assigned`, the plan in
   hand goes through `with_global_locals_on` with the same rules instead of being dropped and built again. With a raised
   level nothing changes (the second plan is a new plan, built with the rule as now). Every output, choice and buffer is
   as before: only the number of builds falls.
3. **`tetraleaf-validate`**: no change expected (the harness has `--workload w2`, `w4-plummer:<n>`, `--kim`, `--eps`,
   `--work-cut`, `--top-bytes`, `--node-memory`, `--global-assignment`).
4. **`tools/helmholtz/`**: `ch8-7-runs.sh` (ch8-6-runs.sh's launcher with this task's cases and settings),
   `ch8-7-campaign.sh` (the order below), `ch8-7-tables.py` on `common.py` (the readings, the launches per setting, the
   build's `replan` part, the `Global` columns, the checksums, Pss). Report `tetraleaf-validate/results/helmholtz-ch8-7.md`.
5. If a reading adopts a default (the cut on): `HelmholtzFmmBuilder`'s default, `Case::defaults`, the crate `CLAUDE.md`'s
   defaults line, `default_builder` naming the old value where a check needs it.

No convention, no dependency, no Laplace default, no change to `tetraleaf-octree`.

## Tests that prove it
- `tetraleaf-plan` `tests/mpi_regressions.rs`, `check_global_locals` (every scenario, the cube, the Plummer sphere): the
  plan of `with_global_locals_on` on the rule-less plan equals `with_rules_on` with the rule (every row by key, the
  assignees, `global_local_levels`, the local windows), and with no rule it is the plan it was given; an index of other
  keys is `IndexMismatch` on every rank. 2 and 4 ranks (CI), 8 by hand on the M6 under a timeout.
- `tetraleaf-exec`: `check_global_locals` (`helmholtz_fmm`, the core) and `helmholtz_node`'s `check_assigned` unchanged
  and passing (`Assigned` bit for bit `Shared` and the one-rank FMM, the per-level counts) at 1, 2, 4 ranks, 8 for the
  core, on the M6; the shadow and `invariance` lists unchanged (Laplace off). A new assertion in `check_global_locals`:
  `HelmholtzFmm::global_locals()` (boxes left, sent, received) the same as before the change is implicit in the bits; the
  build-count saving is shown by the code path and the Kathleen `replan` column, not asserted (no timing in a test).
- Kathleen: every case's checksum equal across the cut, the cap, the splits and the rank counts (40, 80, 160), and for W1
  kD = 500 and 1000 equal to CH8.6's.

## Checks
`/verify` on the Kathleen lane: on the M6 `cargo fmt`, Clippy of `tetraleaf-plan` and `tetraleaf-exec` (all targets;
exec also `cpu,metal`), `cargo check -p tetraleaf-exec --features cuda`, docs; `mpi_regressions` at 1, 2, 4, 8;
`helmholtz_fmm` at 1, 2, 4, 8 and `helmholtz_node` at 1, 2, 4. Kathleen: `check.sbatch root strict`, then `mpi.sbatch
1 2 4 8` in the same tree, one after the other (CHA.20).

## Machine runs
Kathleen, binary `helmholtz_accuracy` in release from this branch (job `build.sbatch`), every job with
`--exclude=node-c11b-004,node-c11b-013,node-c11a-011`. One setting per launch; per case the settings in the order
A B B A A B (three launches each). Every timed launch ε = 10⁻⁶ under the library's defaults (ch8-6-runs.sh's `DEFAULTS`,
`--top-bytes default` = 4 GiB per node, `--global-assignment` the default `Assigned`), `--work --levels --top
--evaluations 3`.

Cases: `w1k500` W1 kD = 500 (1.99 M); `w1k1000` W1 kD = 1000 (7.96 M); `w2k500` W2 kD = 500 (§9.1's N, about 1.6 ×
W1's); `w3k500` W3 kD = 500 with 10⁶ points; `w4p` W4's Plummer sphere, `w4-plummer:10000000` at kD = 100 (the top of
W4's range in §9.1; N as Phase 5S's Plummer runs).

**Job A, 4 nodes (`small`), 160 ranks at 40 × 1:**
1. *cut*: `w1k500`, `w2k500`, `w4p`: `--work-cut off` / `on`; AVX2 (`--p2p avx2`, the cut's weights read the class's
   constants) on `w1k500` and `w4p`.
2. *cap*: `w1k1000`: `--top-bytes node:1024` / `default` (4096).
3. *split*: `w1k500`, `w1k1000`, `w3k500`: 40 × 1 / 4 × 10 (16 ranks of 10 threads), the reversal A27 names, and the
   build's `replan` part against CH8.6's.
4. *untimed*: `w1k500` at ε = 10⁻⁸, and W1 at kD = 500 + 10i (`--kim 10`, complex k with its pruning default), each at 160
   ranks and at 40 ranks (10 per node), `--evaluations 1 --node-memory 20`: checksums equal, the errors against ε, the
   node's peak Pss.

**Job B, 2 nodes, 80 ranks at 40 × 1:** *cut* on `w1k500`, `w2k500`, `w4p` and *cap* on `w1k1000`, as in Job A (A26's
case was at 2 nodes).

### The readings, fixed before the runs
A launch's time is the slowest rank's last evaluation of three; a setting's time the median of its three launches; its
spread the largest over the smallest of its three, minus one; a pair's margin max(2 %, the larger of the two spreads).
- **The cut** (question 2): `work_cut` becomes on by default if at 4 × 40 the evaluation with the cut is below the
  evaluation without it by more than the margin on each of `w1k500`, `w2k500`, `w4p` and on the AVX2 runs, and at 2 × 40
  no case is slower with it beyond the margin. Otherwise it stays off, and where it is faster on some cases the PR says
  which and asks. The build time with and without the cut is reported beside it (the cut builds a second octree), not
  read. NEON is not run (locust is one node and carries the locust lane's campaign); the report states the reading per
  class.
- **The cap** (question 3): 4 GiB stays the default if at 4 × 40 and at 2 × 40 on `w1k1000` it is no slower than 1 GiB
  beyond the margin; if it is slower beyond the margin at either, the PR asks whether to return to 1 GiB.
- **The split**: measured and reported (no library default reads it); the report names what it means for CH9.1b's split
  (4 × 10 at one node, A27).
- **10⁻⁸ and complex k**: pass if the checksums at 160 and 40 ranks are equal and the sampled errors are within ε (the
  sampled targets, against the direct sum); memory reported (the node's peak Pss, the top's bytes under the cap).

### Calibrations under a changed default
If the cut becomes on: it moves the partition only, so no fitted constant (the cost model's, CHA.7d3; the near rules';
the degree rule) was measured under its old value in a way the partition changes (the model prices per level and kind,
from the rows; the cut reads it, not the reverse); the H8 gate's runs at 4 × 10 ran with the cut off: the report names
them as not rerun under the new default, their checksums being partition-independent. The cap and the split change no
default here.

## Constraints and risks
- Constraint 1: `tetraleaf-plan` gains one public method, used only by the Helmholtz build; `Plan::new`, `with_rules`,
  `with_rules_on`, the evaluator and every exchange are unchanged, so Laplace's plan, events and outputs are bit for bit
  and no Laplace runtime path changes (no D9: no code Laplace runs changes).
- Constraint 2: only the number of plan builds changes; the plan is the same bits.
- Constraint 7: the plan in hand is kept instead of dropped and rebuilt: the peak during the build falls (one plan and its
  rebuild at most, as before).
- Constraint 9: the cut's weights and the assignment read the agreed class constants; a wrong one costs balance only.
- Risk: W4's Plummer sphere at 10⁷ points may run far longer than W1 at 160 ranks; the job's time covers 3× CH8.6's
  per-launch average, and TIMEOUT is per launch.
- Risk (B12, CH4.3b2c): the same setting runs slower later in a launch on Kathleen; one setting per launch, A B B A A B.

## Pending runs
None. Kathleen: the release binary by job 692962 (`ebc451ea`); the campaign jobs 692963 (4 nodes,
node-c11a-[098-099,101,103], 798 s) and 692964 (2 nodes, node-c11b-[022,024], 554 s), 82 launches, every one exit 0;
`check.sbatch root strict` 692965 (every step passed, 38 min); `mpi.sbatch 1 2 4 8` 692985 after it in the same tree
(the MPI list, 18 executables at 1, 2, 4 and 8 ranks: 72 launches passed, 42 min).

## Results (2026-12-15; report `tetraleaf-validate/results/helmholtz-ch8-7.md`)
- The cut, by the reading: it stays off. At 4 × 40: W1 kD = 500 +8.0 % (AVX2 +7.4 %), W2 +0.4 %, the Plummer sphere
  −6.7 % (AVX2 +4.3 %); at 2 × 40: W1 −1.8 %, W2 −2.1 %, the Plummer sphere +7.5 %. The one faster case went to the
  user as the plan said: "Keep off (Recommended)", 2026-12-15.
- The cap, by the reading: 4 GiB stays (−0.3 % at 2 × 40, +0.3 % at 4 × 40 against 1 GiB, margin 2 %).
- The split at 4 nodes: 40 × 1 faster than 4 × 10 by 4.8–8.2 %, beyond the margin on all three cases.
- 10⁻⁸ and complex k at 4 × 40: the checksums equal at 160 and 40 ranks; 0.059 ε and 5.4 · 10⁻⁵ ε; Pss 14.8 and
  15.2 GB per node at 40 ranks per node.
- The plan in hand: the build's `replan` part at 4 × 10 0.154 → 0.037 s (W3), 0.133 → 0.080 s and 0.564 → 0.315 s (W1
  kD = 500, 1000) against CH8.6's (other jobs); at 40 × 1 within the drift between jobs.
- Bits: every case's checksum the same over every launch of its class; W1's and W3's CH8.1d's.
- Deviations from the plan: none in the readings. The campaign script's smoke option (`SMOKE=1`) was added for the M6's
  untimed check of the scripts and tables; the Kathleen jobs ran without it.

## Open questions
None open. Signed off at the plan, 2026-12-15 (the user): question 1, the new public method
`Plan::with_global_locals_on` on `tetraleaf-plan` (Changes, 1): "Add it (Recommended)"; question 2, the cut's reading
(Machine runs, "The cut"): "As proposed (Recommended)"; question 3, the cap's reading (Machine runs, "The cap"): "As
proposed (Recommended)".
