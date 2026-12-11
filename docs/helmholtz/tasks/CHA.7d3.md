# CHA.7d3 The cost model's forms refitted

Started 2026-12-11 on `tbetcke/h-cha-7d3`. Roadmap: CHA.7d3 "the translations out of levels 0 and 1 in a form that
follows Q between 60 and 242, NEON's diagonal pairs at small kD, Batched and Dense across level sizes, and AVX2 a machine
class of its own (x86's constants with its P2P from a fit stage; `helmholtz_costs` by `Isa`), each with new fit stages and
a held-out verification (W1 at kD = 300 and 700)" (added at CHA.7d2, questions 1–3 of PR #329, signed off 2026-12-11: "Q1-4
as recommended"; before CHA.7e). Proposal: no §10 entry (section HA); §2 constraint 1 (Laplace protected), constraint 2
(the model is read, never timed, and changes no bit), constraint 9 (constants per machine class, `Isa`).

## Goal
`HelmholtzCosts`' forms changed where CHA.7d2's report §2.3 and §4 found them wrong (the translations by their input
degree, NEON's diagonal pairs by q, Batched and Dense by the level), AVX2 a class of its own, refitted on a wider fit set
and verified on cases whose levels the fit saw at no degree but the low-frequency floor's.

## Acceptance (roadmap *Done when* of CHA.7d3, with constraint 1)
- The held-out cases (W1 at kD = 300 and 700, ε = 10⁻⁶) within CHA.7d2's reading, or the deviation named per class and
  kind.
- AVX2 a class of its own: `helmholtz_costs(Isa::Avx2)` its constants, x86's but where its fit stages differ (its P2P at
  least).
- Laplace untouched (no file of its paths changes); every output bit for bit (the model is read only by the harness).

## What CHA.7d2's data already show (its archived outputs, `~/projects/fmm-archive/{kathleen,locust}/cha-7d2/`)
Read before the plan, to choose the candidate forms; none of it is a result of this task.
- **Translations.** Per child over Q³ (Q the larger degree + 1), Kathleen: the regular M2M and L2L 3.5–4.3 for Q ≤ 130
  (4.7–5.8 at Q = 23, where the a term shows); `top` M2M (level 2 into level 1) 1.7–1.9 at Q = 23–60, 2.1–2.4 at 130,
  **5.3 at 242**; `top` L2L (level 1 into 2) 1.9–2.5 at every Q; the regular L2L from level 2 at Q = 242 into 130
  **7.2** (4.0 from 130 into 72), the regular M2M into level 2 at Q = 242 4.3. The jump is where the *input* is at
  Q = 242 (the M2M out of level 2, the L2L out of level 2), not the output: a form in the input and output degrees with
  a term that sets in between Q = 130 and 242, which no fit stage ran. locust the same shape (`top` M2M 0.93–1.02, 1.50
  at 242; L2L out of level 2 at 242 not measured apart).
- **NEON's diagonal pairs.** Per pair on locust 8.8–9.9 k ns at q = 23 (kD = 50, 100, 200), 21–22 k ns at q = 27
  (kD = 500, 1000): 2.4× for (27/23)³ = 1.6×, then 57–62 k at q = 42, 0.18–0.25 M at 72, 1.6–1.9 M at 130. Per pair
  over q² it steps from about 17 (q ≤ 23) to 30–35 (q = 27–42): the step is in q, not in kD (CHA.7d2 §2.3 read it as
  kD, since its small-kD levels are its small-q levels). Kathleen's step at the same q is 1.56× (q³'s 1.6×). The
  level's transfer functions (34 classes of about 2q² complex values) cross the core's 1 MiB L2 between q = 23 and 27.
- **Batched and Dense.** Per pair, x86 Batched 140 k ns at q = 16 (level 4, kD = 100, 773 boxes with a V row) against
  130 k at q = 18 (level 6, kD = 500, 13,961 boxes); NEON Batched 84 k at q = 16 (1,133 boxes), 62 k at q = 16 (43,443)
  and 144 k at q = 18 (18,829); Dense x86 376 k (q = 16) and 689 k (q = 18), NEON 114 k (q = 16, small level), 134 k
  (q = 16, large level), 262 k (q = 18). Batched gets cheaper per pair on larger levels (a per-call cost, the table
  reads, amortised), Dense dearer (a q⁴-byte matrix per pair, memory-bound). Only two level sizes were measured per
  family; this task adds two.

## Read first
- `tetraleaf-validate/results/helmholtz-cha-7d2.md` (§2.3, §3.1, §4), `docs/helmholtz/tasks/CHA.7d2.md`.
- `tetraleaf-exec/src/cost/helmholtz.rs` (`HelmholtzCosts`, `LevelWork`, `LevelCosts`, `helmholtz_costs`),
  `HelmholtzFmm::level_costs` (`helmholtz/fmm.rs`), `cost::LevelCounts` (read only: Laplace's file, not changed).
- `tetraleaf-validate/src/helmholtz_accuracy.rs` (`Row::work_costs`, `Row::work_model`, the ISA it takes from
  `p2p_kernel`), `tools/helmholtz/cha-7d2-{runs.sh,fit.py,tables.py}`.

## Changes
tetraleaf-exec (`cost/helmholtz.rs`, `helmholtz/fmm.rs`'s `level_costs`: Helmholtz's paths), tetraleaf-validate (the
harness's model columns only if a new form needs a count the row lacks), `tools/helmholtz/`. No convention, dependency,
pin, `tetraleaf-plan` or Laplace change (`cost.rs` and `LevelCounts` untouched: a per-call term reads `v_boxes > 0`).

1. **Scripts.** `tools/helmholtz/cha-7d3-runs.sh` (CHA.7d2's script with this task's stages, below; `--p2p avx2` stages),
   `cha-7d3-fit.py` (CHA.7d2's fit with the candidate forms below, the form chosen per kind by the rule below, the
   constants printed as Rust per class), `cha-7d3-tables.py` (the report's tables, the verification as CHA.7d2's §3 and
   §3.1); all on `tools/helmholtz/common.py`.
2. **The forms** in `HelmholtzCosts`, each adopted only by the rule below (otherwise CHA.7d2's stays):
   - translations by their input and output degrees (M2M: input the child level's, L2L: the parent level's), with a
     term that sets in above a degree K fitted on the grid of the measured degrees (a step or a hinge in Q_in³), for the
     regular and the `top` translations (`top` its own constants);
   - the diagonal form per pair a q² + b q³ with a step s q² from q ≥ K (K fitted on the grid), per class;
   - Batched and Dense per pair b q⁴ with a per-call term (per rank and level with a V row, `v_boxes > 0`) or a per-box
     term, whichever the rule takes, per family and class;
   - AVX2: `HELMHOLTZ_COSTS_AVX2`, x86's constants with P2P, and P2M and L2P if they differ by more than 10 % on its fit
     stages, from those stages; `helmholtz_costs(Isa::Avx2)` returns it.
3. **The constants** of every class refitted on the new fit set (below); `HELMHOLTZ_COST_CONSTANTS` and `to_array` follow
   the new fields; the module docs' table of forms; the `tetraleaf-exec/CLAUDE.md` Features line (scripts' names).

**The rule for a form, set before the fit runs.** Per kind and class, on the fit set, by CHA.7d2's weighted least squares
(weights 1 / seconds, constants non-negative), the measure Σ |modelled − measured| / Σ measured per kind: a candidate term
is adopted when it lowers that measure by at least a quarter of CHA.7d2's form's value on the same fit set; a threshold K
takes the grid point of least error. The chosen forms and their fit-set errors are recorded in this file before any
verification run, and no constant or form changes after a verification output is read.

## Tests that prove it
- `cost/helmholtz.rs` unit tests: each new form at hand-made degrees (the step or hinge below and above K; Batched's and
  Dense's per-call term counted once per level with a V row, none without); every constant finite and ≥ 0 for every
  class; `helmholtz_costs` NEON's, AVX2's and x86's (`Avx512`, `Scalar`) by `Isa`; `LevelCosts::cost` Σ α c plus the
  per-box and per-call terms.
- `check_level_counts` and `check_complex_pruning_default` (`helmholtz_fmm`) as CHA.7d2's, for every class.
- `helmholtz_accuracy`'s `check_work`: the per-rank Σ α c with the new terms.
- Bits: `helmholtz_accuracy`'s checksums of the verification runs equal across launches and classes' settings; the MPI
  list at 2 and 4 ranks.

## Checks
`/verify` (fmt; Clippy default, workspace all targets, `rustfft` (exec, validate); docs `-D warnings`; `cargo test` and
`--workspace` at opt-level 1; the MPI list at 2 and 4; `cpu` check of validate and bench).

## Machine runs
Every run `helmholtz_accuracy` in release at ε = 10⁻⁶, one thread per rank, `--work --levels --evaluations 3` (the last
evaluation), the library's defaults as CHA.7d2's (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
--diagonal-build interpolated --pruning default --node-tables auto`) unless the stage names otherwise, one setting per
launch, BLAS threads at 1, ranks bound one per core; Kathleen jobs exclude node-c11b-004 and -013.

**The kD values.** A level's degree depends on k times its box size, so W1 at kD and at 2kD have the same degrees one
level apart: CHA.7d2's fit and verification ran two such families (kD = 50, 100, 200 and 500, 1000). The held-out kD = 300
and 700 are two more; the new fit stages take three others, whose levels' degrees lie between theirs: kD = 450, 650 and
850 (level 2 at about Q = 120, 165 and 210 by the degree rule, the held-out 700's about 175 between them, 300's about 85
between 200's 60 and 450's 120; at the fine levels q from 16 to 40 in steps the earlier families left out).

**Fit set** (main's binary: the tables exist since CHA.7d2), Kathleen 40 × 1 (`singlenode`) and locust 72 × 1:
- CHA.7d2's fit outputs (W1 kD = 50, 200, 1000; W3 kD = 500; Batched and Dense at kD = 100), and its verification outputs
  at 40 × 1 and 72 × 1 (W1 kD = 100 and 500, Batched and Dense at kD = 500, both launches): they were CHA.7d2's held-out
  cases and are fit data here;
- W1 at kD = 450, 650, 850 (the translations' Q between 130 and 242; NEON's step between q = 23 and 27);
- `--m2l batched` and `--m2l dense` at kD = 200 and 1000 (with kD = 100 and 500: four level sizes per family, q = 16 at
  level 4, 5, 7 and 8);
- Kathleen only: `--p2p avx2` at kD = 200 and 1000 (AVX2's own leaf size and kernels), with CHA.7d2's `ver-avx2-500`.
The stages with the diagonal form off (`fit-pw*`) stay out, as at CHA.7d2 (its §2.2).

**Verification set** (the branch's binary with the refitted constants), two launches each (separate jobs on Kathleen, as
CHA.7d2's), none in the fit:
- Kathleen 40 × 1: W1 at kD = 300 and 700; `--m2l batched` and `--m2l dense` W1 at kD = 300 and 700; `--p2p avx2` W1 at
  kD = 300 and 700;
- Kathleen 2 × 40 (`test`): W1 at kD = 300 and 700;
- locust 72 × 1: W1 at kD = 300 and 700; `--m2l batched` and `--m2l dense` W1 at kD = 300 and 700.
The M6 takes NEON's constants unmeasured (no timing run on it).

**The reading, set before the runs** (CHA.7d2's): the measured compute of a rank is its level-call seconds of the last
evaluation summed over the levels and kinds, less its diagonal barriers; the modelled Σ_l Σ_k α_{l,k} c_{l,k} with the
class's constants. A case is **within target** when every rank's modelled compute lies within 10 % of its measured
compute and the modelled max over mean within 0.05 of the measured, read per launch. The report states per class
(AVX-512, AVX2, NEON) and layout the largest deviation over its cases, ranks and launches; a case outside is reported
with the levels and kinds that carry the difference and raised as a question, not refitted on the verification data.
The verified range: W1 at ε = 10⁻⁶, kD from 50 to 1000 (Q up to 242), the defaults and the two matrix families at one
thread per rank; outside it (W3 beyond its one case, other ε, Yukawa, f32, threads) the constants are unverified, named.

## Constraints and risks
- Constraint 1: no file of Laplace's paths changes (`cost.rs`, `LevelCounts` read only); no D9 runs.
- Constraint 2: the model is a fixed table read by the harness alone; no output reads it until CHA.7e.
- Constraint 9: constants per class; AVX2's now its own, selected by `Isa` (the P2P kernel's ISA in the harness, the
  build's in CHA.7e).
- Calibrations made under another default: none re-opened (no default changes).
- A wider scope: the verification adds two kD families; the matrix families and AVX2 at two new kD each. 2 × 40's
  CHA.7d2 deviation (a slower rank at kD = 100, §4 there) is not a form and is not refitted; it is read again at
  kD = 300 and 700.
- Overfitting: each added term must earn a quarter of its kind's error on the fit set (the rule above), and the held-out
  kD families share no level degree with the fit set's but the fine levels' (q = 16 to 18, the low-frequency floor).
- Kathleen's run-order drift: one setting per launch; the verification read per launch.

## The fit (recorded 2026-12-11, before any verification run)
Fit set: Kathleen job 690688 (node-c11a-047; the branch at 45529fba, main's code; `~/projects/fmm-archive/kathleen/cha-7d3/kathleen-fit`)
with CHA.7d2's fit and 40 × 1 verification outputs; locust 2026-12-11 20:38–20:42 (load 1.4 before;
`~/projects/fmm-archive/locust/cha-7d3/locust-fit`) with CHA.7d2's. `tools/helmholtz/cha-7d3-fit.py` (outputs
`~/projects/fmm-archive/fits/cha-7d3/fit-time.txt`, the rule's, and `fit-cases.txt`, the comparison below).

**Departures from the plan, each decided on the fit set's outputs, before any verification run:**
- *What the data showed against the plan's reading of CHA.7d2.* NEON's diagonal pairs at small kD are over-modelled at
  every q of the kD = 50–200 family (1.4–1.7×, q = 16 to 60), and modelled within 0.86–1.10 at the same q on the
  kD ≥ 450 levels: the plan's q step between 23 and 27 is not the cause. The small levels' per-node signatures
  (boxes × q², ≲ 1.8 × 10⁶ values, about 56 MB) are cheaper per pair, a cache effect in the level's size. A candidate
  `diagonal_cache` (s q² per diagonal pair where boxes × q² ≥ K) was added to the fit script.
- *The measure per M2L family.* The M2L's time-weighted measure is dominated by the matrix families wherever they run
  (Batched and Dense at kD = 1000 hold 3,000 s of the fit set's M2L), so a diagonal term could not earn a quarter of
  it; the rule is applied per M2L family (diagonal, Batched, Dense, RCR, the waves: their rows share only RCR's
  constant), the constants still fitted jointly.
- *The matrix families' candidates.* The plan offered Batched and Dense a per-call or a per-box term (one of the two);
  the fit script gave each its own slot and added a step s q⁴ from q ≥ K (`batched_step`, `dense_step`), since the fit
  set's q = 16 and 18 levels differ by more than q⁴ (NEON's Batched 62 k against 144 k ns per pair). The step is the
  form adopted for Dense on both classes and for NEON's Batched. Its K = 18 lies on the fine levels (q = 16–18) that
  the held-out cases share with the fit set: the verification tests the step's constants on new trees, not its K.
- *The translations' degree.* The plan named the term in the input degree (Q_in³); the fit and the code take Q, the
  larger of the two levels' q, as CHA.7d2's form: for an L2L and a `top` M2M that is the input's, for a regular M2M the
  output's.
- *Kept as planned: the weights.* With each case weighed alike (the measure per file, then the mean; `CASES=1`) the
  rule adopts `diagonal_cache` on NEON (0.156 → 0.097 per case) and not the q step; on x86 it does not adopt the
  `top` M2M hinge (0.0407 → 0.0267, under a quarter of 0.058), and it moves NEON's waves constant (1.76 → 0.48) to
  one 0.07 s row. The plan's time weights stay; the case-weighted forms are the report's evidence for a question if
  the small-kD cases fail.

**The forms adopted** (the plan's rule, measure Σ |modelled − measured| / Σ measured per kind and M2L family, under
CHA.7d2's form → refitted):

| class | kind or family | adopted | measure |
| --- | --- | --- | --- |
| x86 | M2M | hinge Q ≥ 118, `top` hinge Q ≥ 130 | 0.075 → 0.017 |
| x86 | L2L | hinge Q ≥ 130 | 0.220 → 0.029 |
| x86 | M2L diagonal | step q ≥ 90 | 0.079 → 0.057 |
| x86 | M2L Batched | per call | 0.049 → 0.028 |
| x86 | M2L Dense | step q ≥ 18 | 0.007 → 0.005 |
| NEON | M2M | hinge Q ≥ 118 | 0.049 → 0.023 |
| NEON | L2L | hinge Q ≥ 118 | 0.164 → 0.030 |
| NEON | M2L diagonal | step q ≥ 90 | 0.097 → 0.070 |
| NEON | M2L Batched | step q ≥ 18 | 0.175 → 0.020 |
| NEON | M2L Dense | step q ≥ 18 | 0.111 → 0.007 |
| AVX2 | P2P | its own, 9.38 ns (x86's 4.58: measure 0.51) | 0.002 |
| AVX2 | P2M, L2P | x86's (measure 0.007, 0.033 ≤ 0.10) | – |

Not adopted anywhere: the regular step forms, Batched and Dense per box, Dense per call, `diagonal_cache` (0.0568 →
0.0563 x86, 0.0698 → 0.0638 NEON after the q step). Unchanged and outside this task: x86's P2L, M2P and waves (no fit
run converts a W or X pair or runs the waves on x86), NEON's waves (measure 0.35, CHA.7d2 §2.2's form), RCR on x86
(one 0.004 s row; its constant now from the diagonal levels' RCR pairs). The constants are in `HELMHOLTZ_COSTS_X86`,
`_AVX2`, `_NEON`.

## Pending runs
None. The verification ran in Kathleen jobs 690689, 690691 (40 × 1, node-c11a-005) and 690690, 690692 (2 × 40,
node-c11a-[041,047]), and on locust at 21:03–21:04 and 21:10–21:11 behind a quiet gate (the first attempt, its build from 20:42 and its
launch from 20:50:15 to 20:53, overlapped another job's build on locust, load 97: stopped and discarded, its outputs kept apart as
`locust-ver-contaminated` in the archive).

## Outcome (2026-12-11)
Report `tetraleaf-validate/results/helmholtz-cha-7d3.md`.
- **Within the reading**: AVX-512 40 × 1 under the defaults 3 of 4 launches (5.5–7.1 %; W1 kD = 700's first 10.9 %),
  Batched 4 of 4 (6.5–7.5 %), AVX2 4 of 4 (4.4–6.1 %).
- **Outside, the deviation named** (report §4): Dense on x86 (17–24 %) and NEON (8.9–22 %), its per-rank M2L spread
  (memory bandwidth shared on the node, not a count); NEON under the defaults (13–17 %: the small diagonal levels at
  kD = 300, M2L 1.21; at 700 L2L by rank 0.79–1.27) and Batched (8.8–11.4 %); 2 × 40 (13–19 %, the second node's ranks,
  as at CHA.7d2).
- **Departures from the plan** (all before any verification run, "The fit" above): the rule per M2L family; the
  candidate `diagonal_cache`; the q-step and per-box/per-call candidates as separate slots; the case weights kept as a
  comparison only; the Batched and Dense steps and the translations' Q (above). After the runs: no constant or form
  changed after a verification output was read; the fit script gained a per-file summary that prints only (39205150,
  after the Kathleen verification had started; its constants unchanged, `fit-time.txt` regenerated and compared).
- **Departures in Changes**: no harness column was needed (the per-call term reads `v_boxes`); `LevelCosts::m2l_boxes`
  added for the harness's three sums; `HelmholtzCosts::translation` takes the terms above a degree as a second array.
- Checks on the M6 (opt-level 1 where CI uses it): fmt; Clippy default, `--examples`, workspace all targets, `rustfft`
  (exec, validate); docs `-D warnings`; `cpu` check of validate and bench; `common.py selftest`; `cost::helmholtz` unit
  tests (5); `cargo test --workspace` (1,675 passed, 86 executables; `helmholtz_fmm` 22.7 s, `helmholtz_accuracy`
  47.2 s at one rank); the MPI list at 2 and 4 (34 of 34 passed).

## Open questions
None open. Signed off 2026-12-11 on PR #330, the user: "Q1-3 as recommended, merge when green". The questions as asked
(report §5): 1. the refitted model as CHA.7e's input with its deviations stated (recommended: yes); 2. NEON's small
diagonal levels as CHA.7d5 off the list (recommended); 3. Dense's per-rank spread and 2 × 40's second node as the
model's stated limits, no task (recommended).
