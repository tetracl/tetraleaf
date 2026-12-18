# CH2.3d2 Yukawa's degrees on the worst cases, and the default

Started 2026-12-01 on `tbetcke/h-ch2-3d2`. Roadmap: "CH2.3d2 Yukawa's degrees on the worst cases,
and the default" (CH2.3d's second part; CH2.3d1 merged in #286). Proposal: §10 CH2.3; §3.5 and §5.5
(amended at CH2.3d1: Yukawa's degrees read κ a₀); §9.1 (norms, workloads, the box measure and its
100 ε bound); §2 constraints 1, 2, 9.

## Goal

Run CH2.3d1's rule (`DegreeRule::CH2_3D1`) on the worst cases the record names for Yukawa, amend it
where they miss, and make its Yukawa term the default (`DegreeRule::CALIBRATED`), timed against the
plateau.

## Acceptance (proposal §10, verbatim)

CH2.3: "relative error within target for κ D from 10⁻² to 10³; on pruned levels V, W and X lists
empty and buffers zeroed; the same levels pruned on every rank of a two-rank run; θ_D set".

CH2.3a–c met all but the first clause; CH2.3d1 met it under its rule on CH2.1b's cases and the misses
the record named. CH2.3d2's *Done when* (the roadmap): CH2.3d's Alsos under CH2.3d1's rule (the
constant density beside the random charges; a fixed-N W2 beside W1, W3, W4; all six ε; the box measure
beside ℓ2; the constant density on a tree with more plateau levels, a cap or surface refined 100×),
within ε and the box bound, or the rule amended until they are; the term the default
(`DegreeRule::CALIBRATED`), times against the plateau. Its Alsos (CH2.3d1, report §2, §4.2, §5): a
domain much larger than the points' extent (κ a₀ tightens the term most there); the pair evidence's
rise at κ a = 16–32 (+5 at 10⁻⁸) against the FMM's levels there; random charges' cost (1.09–1.22× at
κD ≥ 10) timed against the plateau with the default; the refined tree separating depth from κ a₀; the
plateau's own +1 on W1@16's level 6 at 10⁻⁶ with random charges.

The box bound (§9.1): the worst box at most 100 ε within D1 (κD ≤ 500 read as D1's range for Yukawa,
whose D1 is κD 10⁻²–10³: beyond 500 reported, as for real k at kD = 1000).

## Read first

- `tetraleaf-exec/src/helmholtz/degree.rs` (`DegreeRule`, `YukawaTerm`, `degree_for`,
  `resolve_with`); `tests/helmholtz/degree.rs` (`rules_without_a_yukawa_term_are_unchanged`,
  `MEASURED_YUKAWA`).
- `tetraleaf-validate/src/helmholtz_workloads.rs` (W2 refined by Re k: on Yukawa it holds no point);
  the four examples' private `workload()` parsers (`helmholtz_accuracy`, `helmholtz_calibrate`,
  `helmholtz_boxes`, `helmholtz_fmm3d`, the same function four times).
- `helmholtz_boxes` (`--margin`, `--offset`: a named domain; `--pruning`; `--rule`).
- Reports: `helmholtz-ch2-3d1.md` (the rule, §2–§5), `helmholtz-ch2-3c.md` (the box measure under
  pruning), `helmholtz-ch4-8a.md` and `helmholtz-ch4-8b.md` (W2's cap stacking levels, the box bound),
  `tools/helmholtz/tasks/ch2-3d1-runs.sh` and `ch2-3d1-tables.py`.

## Changes

**Workloads** (`tetraleaf-validate`, `helmholtz_workloads`):

- `Workload::W2n { n, refine }`: W1's sphere at n points with W2's polar cap at `refine` times the
  density (n outside the cap's share, `refine · n` Fibonacci points filtered to the cap); at
  n = `w1_count(kd)` and `refine` = 10 it is W2's points at kd, bit for bit. Yukawa's W2 (CH2.3d's
  "fixed-N W2"), and with `refine` = 100 the "cap refined 100×" (more plateau levels under the cap).
- `Workload::from_name(name, kd)`: the four examples' parser in one place, with `w2:<n>` (refine 10)
  and `w2:<n>x<r>`; the examples call it (their copies removed; the same names as before parse to the
  same workloads, unit-tested).

**The rule** (`tetraleaf-exec`, `helmholtz::degree` only):

- `DegreeRule::CALIBRATED` gains `yukawa: Some(CH2_3D1_YUKAWA)` (the default on Yukawa; real and
  complex k unchanged, `degree_for` reads the term on Yukawa only). `DegreeRule::CH4_8B` the default
  before (the plateau on Yukawa), kept for the runs before and after; `CH2_3D1` stays, now equal to
  the default. If a run below misses, the term's constants are amended here and `MEASURED_YUKAWA`
  gains the points (a recalibration, rerun as the crate's `CLAUDE.md` says).
- `--rule ch4-8b` in `helmholtz_accuracy` and `helmholtz_boxes`.
- Module docs, `tetraleaf-exec/CLAUDE.md`, `tetraleaf-validate/CLAUDE.md`.
- Conventions: none. `tetraleaf-plan`: none. Laplace: none (Yukawa's degrees only; real and complex
  k's degrees bit for bit, tested).

**Scripts:** `tools/helmholtz/tasks/ch2-3d2-runs.sh` (stages below), `ch2-3d2-tables.py` (on
`tools/helmholtz/common.py`; what it shares with `tools/helmholtz/tasks/ch2-3d1-tables.py` moved into `common.py` with a
selftest case). Report `tetraleaf-validate/results/helmholtz-ch2-3d2.md`.

## Tests that prove it

- `tests/helmholtz/degree.rs`: the default's Yukawa degrees are `CH2_3D1`'s (a grid of κ a, κ a₀, ε),
  real and complex k's the default before (`CH4_8B`) bit for bit; `CH4_8B` the plateau on Yukawa;
  every rule without a term unchanged; `MEASURED_YUKAWA` covered by the default (and the points
  CH2.3d2 adds, if any).
- `helmholtz_workloads` unit tests: `W2n` at W1's count and refine 10 is `W2` bit for bit; the cap's
  share at refine 100; `from_name` of every name the examples took before (same workload) and the new
  ones; refused names.
- `tests/helmholtz_accuracy.rs` `check_yukawa_rule`: the library's default now the rule's degrees per
  level (`degree_for`), `--rule ch4-8b`'s on the plateau; within ε.
- `tests/helmholtz_fmm.rs`: `check_yukawa`'s default case runs the new default (checks as before).
- The FMM (Kathleen, below): the sampled direct sum, §9.1's norms (φ and ∇φ relative ℓ2), and the
  box measure against `helmholtz_boxes`' reference, f64, 1 × 40.

## Checks

`/verify` (fmt; Clippy default, examples, workspace, `+stable`; `cargo test` and `--workspace` at
opt-level 1; docs; the MPI list at 2 and 4 ranks, since `tetraleaf-exec` changes); `cargo clippy -p
tetraleaf-validate --all-targets -- -D warnings`; `RUST_MIN_STACK=8388608 cargo test -p
tetraleaf-validate`; `cargo test -p tetraleaf-exec --test helmholtz degree`; `python3
tools/helmholtz/common.py selftest`, `python3 tools/helmholtz/tasks/ch2-3d2-tables.py selftest`.

## Machine runs

Kathleen, `singlenode`, 1 × 40, slow nodes excluded (c11b-004, c11b-013), real charges, gradients,
§9.1's samples, pruning at the default. Before submitting a sweep, the most expensive launch of each
stage is timed alone (CH2.3d1's lesson). Stages of `tools/helmholtz/tasks/ch2-3d2-runs.sh`:

- `verify` (accuracy; one launch per rule): `helmholtz_accuracy` on W2 at 10⁵ (`w2:100000`, 1.6 × 10⁵
  points) and with the cap refined 100× (`w2:100000x100`, about 7.6 × 10⁵), κD 0.01, 0.1, 1, 3, 10, 30,
  100, 300, 1000, both densities, the six ε, under the default and `ch4-8b`. Decides: within ε, W2's
  forms.
- `boxes` (the box measure beside ℓ2): `helmholtz_boxes` under the default on W1@16 (`w1:100000`, 16
  points per leaf: the record's worst, 134 ε at κD = 100, 10⁻⁸ under the plateau), W2 at 10⁵ (both
  caps), W3 at 10⁵; κD 3, 30, 100, 300, 1000; both densities; the six ε (one reference per case).
  Decides: the worst box within 100 ε at κD ≤ 500 (reported beyond).
- `scans` (depth against κ a₀): `helmholtz_calibrate --scan levels` on W2 with the 100× cap at
  n = 3 × 10⁴ (about 2.3 × 10⁵ points, the cap's levels deeper than any of CH2.3d1's trees), κD 3, 10,
  30, 100, 300, both densities, the six ε, with CH2.3d1's cheap hold (`--hold 0.30,0.25,2.60,1
  --hold-eps 1e-10 --min-x 0.25 --first 3`). Decides: whether the term covers the deeper levels (the
  excess by level against κ a₀), or the rule is amended. Also the levels at κ a = 16–32 that the
  default leaves unpruned, from `verify`'s "Pruning" tables: if any, scanned here (the pairs' rise).
- `domain` (κ a₀ from a domain much larger than the points): `helmholtz_boxes --margin 1.5` (the
  domain 4 wide, κ a₀ 4×) on W1 at 10⁵, κD 3, 30, 100, 300, both densities, the six ε, under the
  default and `ch4-8b`: errors, the worst box, the degrees and the time (indicative).
- `time` (cost against the plateau; one setting per launch): `helmholtz_accuracy` on W1 and W3 at 10⁶,
  random charges, κD 10, 30, 100, 300, 1000, ε 10⁻³, 10⁻⁶, 10⁻⁸, the default and `ch4-8b` each in its
  own launch, in both orders (ABBA by case): build plus one evaluation. Decides: the cost of the default
  on random charges (CH2.3d1's sign-off accepted 1.09–1.22× as indicative).

## Constraints and risks

- Constraint 9: the term reads k, the domain and ε (CH2.3d1's sign-off). Constraint 2: the degrees
  agree on every rank (one function of agreed values). Constraint 1: no Laplace code or default
  changes (real and complex k's degrees bit for bit), so no D9.
- **A wider scope widens the verification set** (H6 gate): the default now raises Yukawa's degrees
  everywhere CH2.1b–CH2.3c measured the plateau; CH2.3d1's `verify` ran CH2.1b's 114 cases and the
  record's misses under exactly this rule (`CH2_3D1` = the new default), so they are not run again;
  the cases they left out for the old scope are this task's runs: W2 (no Yukawa form before), a refined
  cap, the box measure at every ε, a large named domain, the cost on 10⁶ trees.
- **Pair and FMM evidence, both** (H6 gate): CH2.3d1 signed off the FMM binding over the pairs (its
  question 2); the pairs' rise at κ a = 16–32 is checked against the FMM's levels there (`scans`). An
  amendment of the constants needs both measures: the level scans' degrees (per level) and the FMM's
  errors on the cases.
- **The worst case the record names** (H4 gate): W1's constant density with 16-point leaves (2.84 ε ℓ2,
  134 ε worst box under the plateau) is in `boxes`; W2's constant density (the real-k record's worst
  box, CH4.8b) in `verify` and `boxes`; the refined cap is the deepest tree run.
- Risk: the 100× cap at 10⁵ is about 7.6 × 10⁵ points; `helmholtz_boxes`' reference grows with the
  boxes; the first launch of each stage is timed first and the sizes cut (n, κD, ε) if a stage would not
  fit a 6-hour job, said in the report.

## As built

- As planned: `Workload::W2n` and `Workload::from_name` (the four examples' parsers in one place);
  `--rule ch4-8b`; the term the default (`DegreeRule::CALIBRATED`), `CH4_8B` the default before;
  `tests/helmholtz_fmm.rs`'s `default_builder` and `check_table_store`'s doubled κ name `CH4_8B`
  (the store check needs the same degree on every level, which the term no longer gives);
  `tools/helmholtz/tasks/ch2-3d2-runs.sh` and `ch2-3d2-tables.py`; `common.py` gained `accuracy_worst`,
  `plateau`, `yukawa_degree` and `yukawa_points` (`ch2-3d1-tables.py` on them, byte-identical).
- **The rule amended** (the *Done when*'s "or the rule amended until they are"), in two steps.
  - Under CH2.3d1's term (c₂ = 0.15) one worst box missed §9.1's bound: W1@16, constant, κD = 300,
    10⁻⁸, 103.5 ε (job 686278). The M6's level study put 92 % of it on level 5 (κ a = 8.1), whose
    tolerance the damping side had loosened.
  - c₂ = 0.125 mended κD = 300 (71.9 ε; reruns job 686425). The self-review asked for κD between 300
    and 500, where 0.125 left 119 ε and 122 ε (M6).
  - A grid on the M6 (`helmholtz_boxes --yukawa c,c₂`, added; c₂ ∈ {0.10, 0.11}, c = 0.75 with
    c₂ = 0.15; κD 300–1000) chose c₂ = 0.10, at most 86.5 ε; c = 0.75 left 122.7 ε at κD = 500.
  - `CH2_3D2_YUKAWA` (c = 0.5, c₂ = 0.10) is the default's term; `DegreeRule::CH2_3D1` keeps
    CH2.3d1's (no longer equal to the default; its Yukawa degrees at most the default's). A smaller c₂
    only lowers ε_l, so `MEASURED_YUKAWA` and every scanned point stay covered.
- Tests:
  - `the_default_carries_the_yukawa_term`: the default against `CH2_3D2_YUKAWA` by hand, and ≥
    `CH2_3D1`.
  - `ch2_3d1_reads_the_domains_circumradius`: the default gives [0, 0, 19, 20, 20, 20, 21] at κ = 40,
    10⁻⁶; `CH2_3D1` gives [0, 0, 18, 19, …].
  - `ch2_3d1_covers_the_measured_yukawa_degrees`: both rules against `MEASURED_YUKAWA` and the new
    `MEASURED_YUKAWA_REFINED` (the refined tree's 28 points; `ch2-3d2-tables.py measured`).
  - `check_yukawa_rule`: `CH2_3D1` named gives its own `degree_for`, at most the default's and below
    it on some level. The checksum equality is dropped, since the rules now differ.
- The final runs under c₂ = 0.10 (jobs 686505, 686506): `verify`, `domain`, `time`, `boxes` with
  κD 400 and 500 added, W4's box stage, and CH2.3d1's 164 `verify` cases (the self-review: the claim
  that higher degrees cannot lose was an assumption, now run). The scans need no rerun: they measure
  degrees, and the term only rose.
- The self-review's other points, all taken: the "39 of 40" counts split by the bound's range; the
  c-against-c₂ alternative shown (the grid); the coverage test on both rules; `MEASURED_YUKAWA_REFINED`;
  a stale comment and an assertion message in `helmholtz_fmm.rs`; `common.py`'s docstring; a
  strictly-above assertion in `check_yukawa_rule`. Not taken: a doc line on `W2n`'s 10⁷ Fibonacci points
  at `w2:100000x100` (its docs give the construction).

## Pending runs

None. Kathleen: probe 686235; c₂ = 0.15 and the plateau: `verify` and `domain` 686236, `boxes`
686278, `scans` 686287, `time` 686363; c₂ = 0.125: 686425, 686475; c₂ = 0.10: 686505, 686506. The
M6: the level study and the grid of terms (accuracy only, not timed).

## Open questions

Signed off 2026-12-01 by the user, "Q1-4 as recommended" (#287, the report's §9): the term as the default with c₂ = 0.10; the cost on
random charges (1.16× by geometric mean, at most 1.48×); the plateau's own +1 with random charges
left; proposal §3.5 and §5.5 to the default with c₂ = 0.10.
