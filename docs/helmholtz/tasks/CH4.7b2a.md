# CH4.7b2a The form chosen on build plus n evaluations: the rule, opt-in

Started 2026-12-17 on `tbetcke/h-ch4-7b2a` (`/next-task CH4.7b2`, item 2 of the priority list after H9). Roadmap: "CH4.7b2a
The rule, opt-in" (CH4.7b2 split at this plan). Proposal: §10 CH4.7 ("each level's M2L form chosen on its tables' build
plus n evaluations (n = 1 by default, settable), the build's constants per machine class; the FMM's errors within ε where
a choice changes"); §2 constraints 1, 2, 7, 9.

## Decisions taken at the plan (the user, 2026-12-17)

1. The split into CH4.7b2a–d, all on the priority list: "b2a–b2d, all on list (Recommended)".
   - b2a: this rule, opt-in.
   - b2b: the default, read by the campaign.
   - b2c: the counted quadrature handed to the build.
   - b2d: the pool by planned work, and the one-leaf path.
2. Each candidate's evaluation is priced by the cost model per level and kind, `HelmholtzCosts`: "HelmholtzCosts, every
   form (Recommended)".
3. CH4.7b2b's adoption rule, per class: "Gain on flagged, none lost (Recommended)".
   - the geometric mean of build plus one evaluation over CH9.1c's flagged runs and CH4.5 §3.4's rows at most 0.95 of
     today's;
   - no CH4.5 large case slower than 1.03×;
   - every case whose choice changes within ε.

   Else that class keeps today's rule. The roadmap's CH4.7b2 line holds all three.

(The user also started `/next-task CH4.7b2` in the fmm-lane-kathleen session, after this plan's questions. The user then
chose that session to take CH4.7b2d, in parallel with this one; CH4.7b2c stays unassigned.)

## Goal

Let the build choose a level's M2L where one evaluation is the use. Each level with V pairs runs RCR instead of the form
today's rules give it (Batched's matrices, the waves, the diagonal form), where λ × RCR's build + n × RCR's evaluation is
below the same for that form. Opt-in here; b2b reads the campaign to make it the default.

## Acceptance (roadmap CH4.7b2a)

- A `HelmholtzTuning` setting `FormChoice`, today's rule by default. It puts a level with V pairs on RCR where λ × the build
  plus n × the evaluation of RCR's M2L is below that of the form the rules choose:
  - the build by `TableBuildCosts`;
  - the evaluation by `HelmholtzCosts` on the level's agreed shapes;
  - λ a load factor per class, fitted on CH4.7b1b's FMM builds.
- The choice agreed over the ranks, and bit for bit the setting's RCR where it flips.
- The FMM's errors within ε on every case whose choice flips, on AVX-512, AVX2 and NEON (CH4.7a's flagged runs and CH4.5's
  large cases).
- The waves against the form at ε ≤ 10⁻⁷ priced by the model at n = 1 (CH4.7b1c's levels).
- No default changes.

## The rule

- **Where.** In `HelmholtzFmmBuilder::build`, after the operator's settings, once the plan's shapes are agreed
  (`LevelShape`, the V pairs and the boxes with a V row per level, summed over the ranks), before Yukawa's chosen plan, the
  V rule after the plan and the tables.
- **Which levels.** For each level l ≥ 2 with V pairs, not pruned, whose planned M2L (`planned_level_work`) is not
  Rotation:
  - F = the planned form: Batched, Dense or Classes, the waves, or the diagonal form with its classes;
  - R = RCR at the same degree, the M2L degree it runs at (an override's `Rcr` keeps the waves' resolving degree).
- **The costs**, in thread-ns:

  cost(X) = λ_class · build_X + n · eval_X

  - build_F is `TableBuildCosts`' family at the level's degree. The waves take p_w, κ_l and the precision, with their
    quadrature; the diagonal form takes its classes; Batched takes p. Dense and Classes are not modelled, so their levels
    keep F.
  - build_R is `TableBuildCosts::rcr_m2l(p)`.
  - eval_X = α_M2l(X) · P + m2l_box(X) · B + m2l_call(X), from `HelmholtzCosts::level_costs` of the class (or
    `cost_model`'s) for the level's `LevelWork` under X, with P the level's V pairs and B its boxes with a V row (agreed).
    Every rank has the same inputs and constants, so every rank decides alike. The cost model's constants are agreed as
    for the cut.
- **The decision.** The level runs R where cost(R) < cost(F); a tie keeps F.
- **The settings.** `FormChoice::Rules`, the default (today's choice), and `FormChoice::Build { evaluations: n }`, with n = 1
  b2b's candidate. Only under `HelmholtzM2l::Auto` and only on real and complex k. Yukawa keeps its own Auto choice, and a
  named M2L is never changed.
- **The mechanism.** The levels flipped join the `forced_rcr` that an `M2lOverride::Rcr` sets, through a crate-private
  operator setter (`with_build_rcr_levels`), never through the measurement setting itself. So a flipped level is bit for bit
  the same level under the override.
- **λ.** A per-class constant in `helmholtz/machine.rs` (`MachineConstants::build_load`): the median of measured ÷ modelled
  over CH4.7b1b's FMM levels above 0.5 ms, families pooled. x86 (AVX-512, AVX2, scalar) 1.37 over 18 levels (1.02–1.71);
  NEON 1.05 over 23 levels (0.88–1.52). These numbers come from CH4.7b1b's data, which predates this reading (a deviation,
  recorded).
- **Not changed:**
  - the near rules' crossovers, which are priced by the first plan's M2L before the rule runs. A flipped level's V pairs
    stay as that plan has them; a converted pair is exact, so no error moves.
  - the waves' choice against the form (the time rule): CH4.7b1c's misses are priced here by the model at n = 1 (the report)
    and left to b2b's reading.
- **The report.** `HelmholtzReport::build_choice()` (doc-hidden) gives, per level, F, the two costs and whether it flipped.

## Changes

- **`tetraleaf-exec`** (Helmholtz paths): `FormChoice` (with `Display` and `FromStr`, `helmholtz/names.rs`), the tuning
  setter, the rule in `fmm/build.rs`, the operator's `with_build_rcr_levels`, `MachineConstants::build_load` with
  `rules::build_load_factor(isa)`, the report getter.
- **`tetraleaf-validate`**: `Case::form_choice` (`None`: the library's), `--form-choice rules|build[:n]`, and the run's
  flipped levels in the table "Build choice" (one row per level, after the existing tables).
- **Tools:** `tools/helmholtz/ch4-7b2a-runs.sh` (correctness: errors and choices, one launch per setting) and
  `ch4-7b2a-tables.py`.

Conventions, dependencies, `tetraleaf-plan`: none. Defaults: none change, so no calibration re-opens here (b2b lists them).

## Tests that prove it

In `helmholtz_m2l.rs` (the M2L family; 1, 2 and 4 ranks in CI) unless named:
- **Off is today.** `FormChoice::Rules`' outputs are the default build's, bit for bit (the setting's default).
- **A flip is the override.** On a small case where `Build { evaluations: 1 }` flips a Batched level, a waves level and a
  diagonal level (each forced to exist by the settings: Batched at a low p, the waves at their degree, the form's time-rule
  costs named), the output is bit for bit the build with `M2lOverride::Rcr` on the flipped levels. The flipped levels are
  `build_choice()`'s; at 2 and 4 ranks the one-rank FMM's (`check_one_rank`).
- **Consistent and monotone in n.** Each level weighed moves exactly where RCR's modelled cost is the lower, and the
  levels moved at n = 10¹⁸ are among those moved at n = 1. (The plan first said "with n large no level flips". That holds
  only where the cost model agrees with the rules on the evaluation. On the test's scenario the form is forced by free
  time-rule costs, and the cost model puts RCR's evaluation below the form's on a level, so RCR wins there at any n. A
  deviation, recorded.)
- **Errors.** On the flipped case, φ and ∇φ errors (samples) within the rule-off run's × `NEAR_ERROR_BOUND` and within the
  scenario's bound: RCR is the reference.
- `tests/helmholtz/machine.rs`: `build_load_factor` by class.
- `tests/helmholtz/names.rs`: `FormChoice`'s round trip.
- `tetraleaf-validate`: `check_defaults` holds `Case::defaults` to the builder; the flag's row in `helmholtz_flags`' tests.

## Checks

`/verify`:
- fmt, Clippy (default, examples, workspace all targets, `cpu`, `rustfft`), docs;
- `cargo test --workspace` and `--doc` at opt-level 1;
- the MPI list at 2 and 4 ranks;
- the debug-time check of `helmholtz_m2l`.

## Machine runs

`ch4-7b2a-runs.sh`: `helmholtz_accuracy --settings defaults --levels`, the setting `rules` and `build:1`, one launch each.
- **Cases:** CH4.7a's flagged runs at their splits, and CH4.5's large cases at the best split and 1 × N.
- **Machines:** Kathleen (AVX-512, and AVX2 with `--p2p avx2`) and locust (NEON).
- **What it decides:** the flipped levels per case and class, and the errors where a level flips (within ε by the plan's
  measure: the samples, φ and ∇φ, against ε). The times are read but not acted on: they are b2b's campaign.

## Constraints and risks

- Constraint 2: a flipped level runs the override's RCR, bit for bit; every rank decides alike.
- Constraint 7: no new collective (the shapes and the cost constants are agreed already).
- Constraint 9: λ and the costs per class.
- Constraint 1: Laplace untouched.
- **Risk:** the cost model's M2L constants carry 4–44 % errors per class (CHA.7d3). A flip within that margin may be wrong;
  b2b's campaign reads the result, not the model.

## Pending runs

Checkpoint 2026-12-17 23:35 (the rules of #407):
- **Done:** the code (`FormChoice`, the rule on the operator, the report getter, the harness's flag and table); the tests
  (`check_form_choice`, `check_wave_tables`' addition, machine and names); `/verify` on the M6 (all passed); Kathleen's
  `form` stage (jobs 693574, superseded, and 693575 after the fix; outputs in `~/projects/fmm-archive/kathleen/runs/
  ch4-7b2a/`); the self-review and its notes; the report draft; the roadmap tick; the progress entry. The branch is pushed
  (8b99c805).
- **Running (2026-12-18 00:01):** locust's NEON `form` stage, PID 1363274 (the build and the stage), held in
  `/Volumes/data/agentt/projects/fmm-slots.md`. Started as:
  `tools/gh200/sync.sh`, then on locust `GATE=1 tools/helmholtz/ch4-7a-runs.sh /data/ucahtbe/fmm/runs/ch4-7b2a/neon form
  target/release/examples/helmholtz_accuracy` (after a release build of `helmholtz_accuracy`), detached, log
  `/data/ucahtbe/fmm/runs/ch4-7b2a/locust.log`; then fill the report's NEON_PENDING and the errors table with
  `ch4-7b2a-tables.py errors|moves neon=<dir>/form`.
- **Then:** merge `origin/main` (keep both sides of `roadmap.md` and `progress.md`), the PR (no question), merge on green,
  the handoff memory, the message to fmm-8a "CH4.7b2a merged (#n), next group-b", and stop.

## Outcome (Kathleen; NEON pending)

- The rule moves Batched's levels on the flagged small trees and the form's and a waves level on CH4.5's large cases to
  RCR. The errors stay within ε on every moved case on AVX-512 and AVX2.
- One fix from the runs: the rule counted the waves of V-free levels (CH4.7b1a's 40 ms back); now it does not.
- CH4.7b1c's misses priced at n = 1: forcing the form costs more build plus one evaluation on 16 of 18 case–class pairs
  (within 1 % or worse). The rule moves no waves level to the form.

## Decisions taken as recommended

Under the lane rules of 2026-12-17 (#405: every question takes the recommended option), none were left open. The plan's
three decisions were the user's (above).

## The rule's known biases (the self-review)

- One copy's build is weighed against the evaluation summed over the ranks; the waves' tables are built by every rank.
- `LevelShape::targets` counts every box of the level, not only those with a V row, which favours RCR a little.
- The per-call constant is counted once, not once per rank.
- A diagonal level's own RCR tables (classes off the form) are left out of the form's build.
- "Bit for bit the override" holds with the near rules off. Under the defaults an override prices the V crossover by RCR,
  while the rule keeps the plan the near rules built for the form.
- On CH4.5's large cases every move the evaluation decided made the evaluation slower (§2–§3 of the report): the cost
  model's M2L constants disagree with the time rule there. That is an Also on CH4.7b2b.

## Deviations

- The getter is `HelmholtzReport::form_choices` (and the operator's), not `build_choice()`. The rule is applied in
  `fmm.rs`'s build, not `fmm/build.rs`. The operator setter is `with_form_choice`.
- The test's moved levels are the form's and the waves' (no Batched level on its scenario). Batched's moves are shown by
  the Kathleen runs on the flagged cases. The test also holds each level's build part to the built operator's model (n = 1
  against n = 2).
- The plan's "the waves against the form at ε ≤ 10⁻⁷ priced by the model at n = 1" is priced instead by CH4.7b1c's
  measured build plus one evaluation per case (report §4), which needs no model.
- λ was read from CH4.7b1b's data, which predates the plan's reading.
- The large-n test became "consistent and monotone in n" (above).
- The waves counted on V-free levels: found by the first Kathleen run, fixed, checked by `check_wave_tables`, rerun.
- The runs as a stage `form` of CH4.7a's runs script.

## Open questions

None.
