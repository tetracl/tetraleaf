# CH4.0m Auto's Batched term on 64-box levels on AVX-512

Started 2026-12-19 on `tbetcke/h-ch4-0m` (a solo session, `fmm-solo-ch4-0m`, Kathleen only). Roadmap: "CH4.0m Auto's
Batched term on 64-box levels on AVX-512" (H4, off the list; added at group F, its report §1). Proposal: no §10 row of its
own (a follow-up of CH4.0 and CH4.0f, §10 CH4.0's row); §2 constraints 1, 2, 9; §5.3 (Auto's term, amended at CH4.0).

## Goal
Auto's Batched term stops giving Batched to the 64-box levels where it loses at full threads, so that W1 kD = 30 and W3
kD = 10 at 10⁻³ run within 1.10 of the per-level best on Kathleen at 1 × 40, by a rule of the machine class and the level
alone.

## Acceptance (roadmap *Done when*, verbatim; no §10 row)
The term's m* on AVX-512 (or its columns estimate on a level of one block) refit so these cases run within 1.10 of the
per-level best, CH6.2h's matrix and the defaults' errors unchanged elsewhere, a function of the machine class and the level
alone (constraint 9).

## Read first
- `tetraleaf-validate/results/helmholtz-group-f.md` §1 (both machines' rows, the slices) and `docs/helmholtz/tasks/group-f.md`.
- `tetraleaf-exec/src/helmholtz/operator.rs`: the module docs "M2L" (the term), `LevelShape::batched_columns`,
  `auto_batched_min_columns`, `batched_block_targets`, `select_tables` (Auto's `sparse` clause) and the Yukawa wave choice's
  `batched` flag (the same term); `helmholtz/machine.rs` (the m* tables).
- `tetraleaf-validate/results/helmholtz-ch4-0.md` §1–§2 (m*'s fit: per pair at one thread, the level margin).

## The diagnosis (from group F's data, before any run)
Level 2 of a full tree holds 64 boxes, one block of `M2L_BLOCK_TARGETS`, with m̂ ≈ 7.9 (W1) to 9.8 (a full 4 × 4 × 4 grid):
above AVX-512's m* for p ≤ 14 with one plane (m*(12) = 4.6, m*(7) = 1.1), so Auto gives it Batched. At 40 threads the level
call narrows the one block to `M2L_MIN_BLOCK_TARGETS` (8), so 8 blocks share 40 threads, and each narrow block reads its
tables for about a sixth of m̂'s columns, while Rotation runs by boxes or by pairs on every thread. Forced Batched on every
64-box level of CH6.2h's matrix ran 2.1–31× Rotation's on Kathleen (1 × 40) and 2.8–60× on locust (1 × 72); the row split
(CH4.0f) and finer slices did not help (the level has 64 rows). m* was fitted per pair at one thread (CH4.0), where a
64-wide block meets m̂ columns; no refit of m* by degree separates a 64-box level from a 512-box one at the same p without
also moving the large levels Batched wins (W3 kD = 30 level 3, W4's levels 3–7 at p = 7: 0.43–0.69× Rotation), and the
term reads no thread count (constraint 9, §5.3: "The choice reads no thread count").

## Options (the question, taken as recommended under the standing rule)
1. **(recommended)** A level of at most one block runs Rotation under Auto's term: Batched only where the level has more
   than `M2L_BLOCK_TARGETS` boxes (a new rule constant `AUTO_BATCHED_MIN_TARGETS` = 65) and m̂ reaches m*(p), on every
   machine class and every kind of k (one term: real and complex k's tables and Yukawa's, and Yukawa's waves choice, which
   judges the waves against the Batched the term would give). A function of the level alone (its box count, an integer of
   the global tree), so every rank chooses alike with no new agreement. Supported on both classes of record (every 64-box
   level loses at full threads on Kathleen and locust). Its cost: a one-thread run, where a 64-box level's single block of
   64 may beat Rotation, now runs Rotation there (measured below at 1 × 1, a level of milliseconds).
2. Raise AVX-512's m*(p) for p 7–14 above the 64-box m̂ (≈ 10): moves the 512-box levels of p 7–8 where Batched wins
   (W3 kD = 30 level 3 m̂ ≈ 6, W4) and leaves NEON's 64-box levels at p ≤ 8 on Batched (locust 2.8–6.4×).
3. m̂ of a one-block level estimated at the narrowest blocks (8): 1.3–1.7 columns, still above AVX-512's m*(7) = 1.1, so
   W3 kD = 10 stays at 1.27×; and the estimate would then assume full threads.

## Changes
- `tetraleaf-exec/src/helmholtz/operator.rs`: `AUTO_BATCHED_MIN_TARGETS`; `LevelShape::batched_term(&self, min_columns)`
  (targets ≥ the constant and m̂ ≥ m*), read by `select_tables`' `sparse` and the Yukawa waves choice's `batched`; the module
  docs "M2L", `with_level_shapes`', `auto_batched_min_columns`' and `auto_yukawa_batched_min_columns`' docs.
  `rules.rs`: the constant in the re-export list. No change to `LevelShape::batched_columns` (the harness's m̂ column and
  Yukawa's cost model read it).
- Tests: the term's oracles in `tests/helmholtz_common/m2l.rs` (`check_batched_term`), `tests/helmholtz_yukawa.rs` and
  `tests/helmholtz/dense.rs` spell the new condition out; a unit test of `batched_term` at 64 and 65 boxes.
- `tetraleaf-validate`: none (the harness prints m̂ and the level's choice already).
- Proposal §5.3 amended inline ("(amended at CH4.0m)") and Appendix A; roadmap line ticked; progress entry.
- No CONVENTIONS change; no Laplace path (the Helmholtz operator only; constraint 1 holds: no shared driver, table or
  `tetraleaf-plan` code changes); no dependency; no `tetraleaf-plan` interface change.
- Data movement: none changes (the level's tables are not built; Rotation's RCR tables of the level are built as for any
  Rotation level).

## A default that changes re-opens calibrations
- m* (CH4.0, CH2.1d3a): fitted per pair at one thread; unchanged, binds on the levels of more than one block as before.
- `HelmholtzCosts` (CHA.7d3, group C's refit) and Yukawa's M2L costs (group D's CHA.7d4): per-pair costs of each M2L, fitted
  on whatever levels ran them; a 64-box level moving to Rotation adds no pair class the fits did not cover. Not refitted.
- The time rule and the form choice (CH4.7b2b): they compare the diagonal form and RCR on wave levels, not Batched; unchanged.
- The degree rule: errors of Rotation and Batched are the same translations to rounding; unchanged.

## Tests that prove it
- `batched_term`: 64 boxes refused at any m̂, 65 admitted where m̂ ≥ m*; `batched_columns` unchanged (`tests/helmholtz/dense.rs`).
- `check_batched_term` (`helmholtz_m2l`, 1, 2, 4 ranks): every level's choice equals the spelled-out rule; the shapes agreed;
  the one-rank FMM bit for bit; within `DENSE_TOLERANCE` of Rotation.
- Yukawa's term check (`helmholtz_yukawa`): the waves choice judged against the new Batched flag.
- The rest of the workspace's tests unchanged (`/verify`).

## Checks
`/verify` (format, Clippy, `cargo test --workspace` at opt-level 1, the Helmholtz MPI executables at 2 and 4 ranks via
`run-mpi-tests.sh`, docs). On Kathleen, `check.sbatch` is not needed for a change of one rule (the M6 runs the workspace's
tests; no Laplace path). No device code changes (`/verify`'s device check not required; the device reads the same choice).

## Machine runs
Kathleen, one `singlenode` job (1 × 40, AVX-512), `tools/helmholtz/tasks/ch4-0m-runs.sh <A> <B> <out> build matrix defaults
kinds one`, A = `main` at the branch point, B = the branch; release builds, BLAS threads 1, one setting per launch, A B B A
A B over three launches a side:
- `matrix` (the acceptance): CH6.2h's matrix as group F's `rows` (W1 kD 10, 30, 100; W3 kD 10, 30; W4 cube, sphere, plummer,
  clusters at N = 10⁵, kD 1, 100; ε 10⁻³, 10⁻⁶), `--levels --evaluations 2 --threads 40`: `--m2l auto` A and B, and on B
  `--m2l rotation` and `--m2l batched` (the per-level best: Rotation's evaluation with each level's M2L the smaller of the two).
- `defaults`: the same matrix under `--settings defaults`, one launch a side: the errors and checksums of A and B.
- `kinds` (the wider scope: complex k's two planes and Yukawa): W1 kD 30 + 3i and W3 κD 10 (`--kd 0 --kim 10`) at 10⁻³ and
  10⁻⁶, `--m2l auto` A and B, `rotation` and `batched` on B.
- `one`: W1 kD 30 and W3 kD 10 at 10⁻³, `--threads 1`, `--m2l auto` A and B, `rotation` and `batched` on B: what the rule
  costs one thread.

Reading, fixed before the runs: the acceptance passes when B's `--m2l auto` evaluation (median of three launches) is at most
1.10 × the per-level best on W1 kD 30 and W3 kD 10 at 10⁻³ (1 × 40). "Unchanged elsewhere": on every case and ε of `matrix`
and `defaults` whose levels' choices are the same on A and B, the checksum is equal (bit for bit); where a level of at most
64 boxes moved from Batched to Rotation, φ and ∇φ errors (sampled, against the direct sum) agree with A's to within 1 % of
their value (Rotation and Batched are the same translations to rounding) and no other level's choice moves. Every other
case's evaluation is reported against A, not gated (the move only takes Batched off levels where Batched lost by 2.1–31×).
The one-thread stage is reported, not gated: the level's cost of the rule at 1 × 1.

## Constraints and risks
- Constraint 9: the rule reads the level's box count (global tree, summed over the ranks) alone. Constraint 2: no bit depends
  on threads or ranks; P ranks against one rank bit for bit (the checks).
- Constraint 1: no Laplace path touched.
- Risk: a one-thread or one-rank-per-core run (40 × 1) loses Batched on a level of ≤ 64 boxes where it won; measured at 1 × 1.

## Pending runs
None. Done: Kathleen job 693990 (node-c11a-047; build, matrix, defaults, kinds, one; 8 min; the `kinds` Yukawa case exited 1,
W3's N being 0 at kD 0) and job 694000 (node-c11a-030; yukawa at `w3:4032`, ranks at 40 × 1). Raw outputs
`~/projects/fmm-archive/kathleen/runs/ch4-0m/`. Added after the first job's one-thread cost: the `ranks` stage (40 × 1, Kathleen's
split of record), to see which side of the thread trade-off the default split lies on (the many-core side: 0.53× and 0.84×).

## Members, decisions and checkpoints
- Decisions taken as recommended (standing rule, 2026-12-17): the rule's form: option 1 (recommended; standing rule,
  2026-12-17); every class and kind (recommended; standing rule, 2026-12-17); the measured 1 × 1 cost accepted (recommended;
  standing rule, 2026-12-17), since the choice reads no thread count.
- Done: plan; the rule and its tests; `helmholtz_node`'s Auto case at 8 points per leaf; the runs; the report; roadmap, progress,
  the proposal's §5.3 and Appendix A.

## Open questions
None (the standing rule).

## Test times (the five Helmholtz FMM executables, one rank, opt-level 1, the M6, `cargo test --workspace`)
`helmholtz_fmm` 37.4 s, `helmholtz_m2l` 88.4 s, `helmholtz_near` 11.2 s, `helmholtz_node` 7.9 s (its Auto case now a deeper
tree, 8 points per leaf), `helmholtz_yukawa` 101.3 s, the workspace's tests in 391 s with the M6 otherwise lightly loaded
(another solo session's work on Kathleen and locust).

## Self-review
One subagent pass (the skill's step 7): nothing blocking. Applied: `HelmholtzTuning::batched_term`'s doc names the one-block
rule; "no faster than at one thread" corrected to the measured scaling (Batched 2.5×, Rotation 17× over 40 threads); these
test times. Noted, not acted on: NEON and CUDA (NEON's table) change by the same rule on group F's locust data alone, with no
device run under Auto here (the device's outputs are checked against the host of the same settings, so the choice moves both
alike).
