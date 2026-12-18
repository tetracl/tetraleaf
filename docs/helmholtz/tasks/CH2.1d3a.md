# CH2.1d3a Auto's Batched rule on Yukawa

Started 2026-12-02 on `tbetcke/h-ch2-1d3a`. Roadmap: CH2.1d3a, CH2.1d3's first part (split on
2026-12-02 by `/next-task`'s size rule into CH2.1d3a–c; narrowed the same day, after the first Kathleen
levels, from "Auto's M2L rule" to Batched and Rotation: the waves are CH2.1d3b's), item 15 of the priority list. Proposal: §10 CH2.1 (the parent
of CH2.1d); §2 (constraints 1, 2, 7, 9); §5.3 (the low-frequency strategies), §5.5 ("every strategy of
Section 5.3 applies in real arithmetic"), §6.4 (strategy selection). CONVENTIONS: read, not changed.

## Goal
Give `HelmholtzM2l::Auto` a rule on Yukawa (Rotation on every level since CH2.1b): Batched or Rotation
per level by Yukawa's own measured crossover and m* per machine class, and make it the default for
sign-off. No waves under Auto on Yukawa (CH2.1d3b).

## Acceptance (the roadmap's *Done when*; proposal §10 CH2.1 is the parent)
"Auto's choice per level on Yukawa between Batched (one plane in and out) and Rotation is a function of
the degrees and the machine class (constraint 9), by Yukawa's own crossover and m* (the term on the
levels' V lists), each measured per machine class on both measures (the M2L per pair at 1–64 columns
per offset, and the FMM's per-level times of Rotation, Batched and Classes), on Kathleen (AVX-512,
AVX2) and locust (NEON); no waves under Auto on Yukawa until CH2.1d3b; the FMM's errors (within ε) and
times against Rotation alone on CH2.1b's 114 cases; real and complex k unchanged bit for bit."

## Read first
- `tetraleaf-validate/results/helmholtz-ch3-2d.md` (d_b by end-to-end sweeps), `helmholtz-ch4-0.md` §1–§3
  (m* from the pair fit a/c + b and the level margins), `helmholtz-ch6-2h.md` §1–§2 (d_pw from the FMM's
  per-level times), `helmholtz-ch2-1d2.md`, `helmholtz-ch2-1d2b.md` (Yukawa's waves, the nine named
  misses, the raised degrees from the term's ε_l).
- `tetraleaf-exec/src/helmholtz/operator.rs`: `auto_batched_max_degree`, `auto_plane_wave_min_degree`,
  `auto_batched_min_columns`, `AUTO_PLANE_WAVE_MAX_IM_KAPPA`, `wave_levels`, `auto_takes_plane_waves`,
  `Kernel::{level_degrees, auto_max_degree, auto_min_columns, auto_plane_wave_min_degree,
  auto_takes_plane_waves}`, `select_tables` (Batched's levels under Auto), `max_degree`,
  `plane_wave_min_degree`; module docs "M2L" and "Yukawa".
- `tetraleaf-exec/src/helmholtz/fmm.rs`: the agreed crossover, d_pw and m* (`build`, ~l. 1300–1330 and
  1555–1565), the V rule's cheapest M2L (~l. 1420), `HelmholtzFmm::{m2l_max_degree,
  m2l_plane_wave_min_degree}`.
- Tests: `tests/helmholtz/dense.rs` (`yukawa_levels_by_the_one_plane_bytes`, the Auto rule per ISA),
  `tests/helmholtz/plane_wave.rs` (`yukawas_levels_with_waves`, `yukawas_levels_by_the_terms_tolerance`,
  Auto's choice per level), `tests/helmholtz_fmm.rs` (`check_auto`, `check_auto_plane_wave`,
  `check_yukawa`: "Auto Rotation's bits", `yukawa_scenarios`, `yukawa_term_scenarios`).
- `tetraleaf-validate/examples/helmholtz_m2l.rs` (real and complex k only), `helmholtz_accuracy`'s
  `--m2l` entries (`auto`, `auto:<d>`, `sweep`, `auto-pw[:e]`, `batched-fused`, `classes`,
  `planewave`), `tools/helmholtz/tasks/ch2-1d2-runs.sh` (the 114 cases and the worst stage).

## The rule (as built; the constants from the runs)
Yukawa's tables take one plane in and one out whatever the charges (one real vector per charge
column), so its costs are a class of their own beside "one plane" (real k, real charges: one plane in,
two out) and "two planes": Batched is one call L += A M per offset (half the one-plane class's), RCR
works on real rotations and coaxial tables. On Yukawa, per level l ≥ 2 not pruned:

1. **Batched** where p_l ≤ d_b^Y(isa) and m̂ ≥ m*^Y(isa, p_l), within the dense budget from the finest
   level up, as for real k (CH3.2d, CH4.0).
2. **Rotation** otherwise. Classes stays a named setting unless a level's measurements show it the
   fastest (then a question). No waves under Auto (`wave_levels` gives none; `plane_wave_min_degree`
   `None`): CH2.1d3b's cost model on the wave count.

The constants as functions of the ISA alone (`auto_yukawa_batched_max_degree(isa)`,
`auto_yukawa_batched_min_columns(isa, p)`), read where the kernel or the builder reads Yukawa (k's
kind, never the charges: Yukawa's complex charges are two real columns of the same class). The builder
agrees them over the ranks as it agrees the real classes' (min, max). The scalar kernel takes NEON's,
unmeasured, as for real k. The M6 takes NEON's (locust's) unmeasured: no timing run on the M6 without
the user's go-ahead.

## Changes
- `tetraleaf-exec/src/helmholtz/operator.rs`: the two Yukawa constants; `level_degrees` (Auto on Yukawa
  no longer Rotation), `Kernel::{auto_max_degree, auto_min_columns}` by kind, `max_degree` reports
  Yukawa's; `wave_levels` and `auto_takes_plane_waves` keep Yukawa without waves under Auto; the module
  docs ("M2L", "Yukawa").
- `tetraleaf-exec/src/helmholtz/fmm.rs`: the agreement by kind; the V rule's cheapest M2L on Yukawa
  under Auto (Batched to d_b^Y, else Rotation; the costs stay the complex path's until CH2.1d3c); docs.
- `tetraleaf-exec/CLAUDE.md`: the Yukawa paragraph.
- `tetraleaf-validate/examples/helmholtz_m2l.rs`: Yukawa (`--k 0+κ`, k̂ = iκ̂): Rotation, Dense, Classes
  and Batched (one call per offset) on one-plane tables, each checked against Rotation (Batched
  against Dense) before timing; `--columns` as before. `tetraleaf-validate/CLAUDE.md`.
- `tools/helmholtz/tasks/ch2-1d3a-runs.sh` (stages below) and `ch2-1d3a-tables.py` (on
  `tools/helmholtz/common.py`: the pair fit of m*, the per-level best, the rule against it, the
  errors and times against Rotation).
- Report `tetraleaf-validate/results/helmholtz-ch2-1d3a.md`.
- No Laplace path, no `tetraleaf-plan` interface, no dependency, no convention.

## Tests that prove it
- `tests/helmholtz/dense.rs` (`yukawa_auto_by_the_rule`, f64, every ISA the machine runs and the
  reference, real and complex charges, either order of the calls): Auto on Yukawa takes Yukawa's
  crossover and m*; Batched (fused Batched's bits, the one-plane bytes) on the levels of degree at
  most the crossover, Rotation's bits above (a named crossover), a sparse level (named shapes, Yukawa's
  m*) Rotation's; `yukawas_constants_are_ordered` (m* finite, positive, not falling in p; the scalar
  crossover the smallest).
- `tests/helmholtz/plane_wave.rs` (`yukawas_levels_with_waves`): Auto on Yukawa takes no waves, even
  from a smallest degree of 0.
- `tests/helmholtz_fmm.rs`: `check_yukawa`'s "Auto Rotation's bits" becomes the rule's levels (the
  behaviour this task changes): the library's Auto on `yukawa_scenarios` against the direct sum,
  within `DENSE_TOLERANCE` of Rotation's output, Batched on the levels the rule names, the agreed
  crossover and m*, 2 threads and the one-rank FMM bit for bit; Rotation named keeps its check.
- Real and complex k: every existing Auto test unchanged; `print_the_hashes` the tables' hashes.

## Checks
`/verify` (fmt, Clippy default, examples, workspace and `+stable`, docs, `cargo test` and
`--workspace` at opt-level 1, the MPI list at 2 and 4 ranks); `cargo test -p tetraleaf-exec` and
`-p tetraleaf-validate`; `print_the_hashes` in release; `helmholtz_fmm` at one rank at opt-level 0 (its
time against CH2.1d2b's 2,352 s).

## Machine runs
`tools/helmholtz/tasks/ch2-1d3a-runs.sh <out> <stage…>`, one rank, release, BLAS threads 1; on Kathleen one
setting per launch for every time a decision reads (CH4.3b2c §6), ABBA; on locust behind a quiet gate
(`nvidia-smi`, `uptime`; another session's work named).
- `pairs` (Kathleen `--isa avx512` and `avx2`, locust `neon`): `helmholtz_m2l --k 0+1 --ps 3,…,20
  --columns c` at c = 1, 2, 4, 8, 16, 32, 64, ascending then descending: Yukawa's per-pair ratios and
  m*^Y's fit (CH4.0 §1's method and margins as first values).
- `levels` (both machines, 1 × all cores; Kathleen also `--p2p avx2`): W1 (`w1:100000`), W3
  (`w3:100000`), W4's cube and clusters at 10⁵, κD = 1, 10, 100, ε = 10⁻³, 10⁻⁶, 10⁻⁸, each with
  `--m2l rotation`, `batched-fused`, `classes` and `planewave` in a launch of its own, `--levels
  --evaluations 2`, real charges, the defaults otherwise (`--pruning default`, the near rules of the
  cost model): each level's fastest method and d_b^Y; the waves' levels are CH2.1d3b's data. The same
  at 10⁶ points (`levels-large`: the 10⁵ trees evaluate in 0.1–0.4 s at 1 × 40, their levels in ms);
  the levels' margins at one thread on W1 and the cube (CH4.0 §2).
- `sweep` (both machines): the rule at its constants, `--m2l auto` and `sweep` (Auto at every
  crossover that chooses differently) on the same cases: the rule against the per-level best of
  Rotation and Batched, within 1.10 on every case (CH3.2d's, CH4.0's acceptance), or each miss named.
- `accuracy` (Kathleen; errors only): CH2.1b's 114 cases under `--m2l rotation,auto` (W1, W3, W4's four
  distributions at 10⁵, κD 10⁻²–10³, ε 10⁻³, 10⁻⁶, 10⁻⁸; W3 at 10⁶ at 10⁻⁶).
- `time` (Kathleen and locust): the 114 cases' evaluation and build under Auto and Rotation, one
  setting per launch, ABBA.
- `worst` (Kathleen; accuracy): `helmholtz_boxes --m2l defaults` on CH2.3d2's trees (W1 at 10⁵ with 16
  points per leaf, W2 at n = 10⁵ with the cap at 10× and 100×), κD = 3, 30, 100, 300, 1000, the constant
  density, D1's six ε: within ε and the box bound (CH2.3d2's 86.5 ε; the defaults' before). Batched is
  Dense to rounding, so this confirms the default's worst cases unchanged rather than testing a new bound.
These decide the constants and the sign-off. Kathleen jobs in `singlenode`
(≤ 6 h each), slow nodes c11b-004 and c11b-013 excluded.

## Constraints and risks
- Constraint 9: every input is k, the level's degree and width, ε and the machine class; the shapes
  (m̂) are integers summed over the ranks, as for real k. Constraint 2: each level runs an existing
  level call (Batched's, PlaneWave's, Rotation's), deterministic and rank-invariant as theirs.
  Constraint 7: the batched tables within the dense budget, the waves within their node budget.
- Constraint 1: no Laplace path (the Helmholtz modules of `tetraleaf-exec`, the harness, `tools/`).
- The wider scope (H6 gate rule): Auto's default on Yukawa now runs Batched where it ran Rotation;
  Batched is Dense to rounding (CH2.1d1: within 1e-14 per pair), so the errors move by rounding; the
  114 cases and the worst stage confirm it. The record's Yukawa misses (CH2.1d2b's nine) are the
  waves', which Auto does not take here (CH2.1d3b).
- Pair and FMM evidence both (H6 gate rule): the constants from the pairs, confirmed by the per-level
  times and the sweep.
- Finding that narrowed the task (Kathleen job 687035, AVX2, 1 × 40, 10⁵ points): the raised waves at
  p_w = 28 or 32 took 0.06–11× Rotation's level time, faster on strongly damped levels (κD = 100: few
  waves) and slower on the clusters and at κD ≤ 10; no degree threshold separates them, so their rule is
  a cost model on the quadrature's wave count (CH2.1d3b).
- Risk: Kathleen's run-order drift (one setting per launch, ABBA).

## Pending runs
None. Done:
- Kathleen 687034 (node-c11a-091: `pairs` AVX-512 and AVX2, `levels` AVX-512), 687035 (node-c11b-015:
  `levels` with `--p2p avx2`, `levels1`), 687063 (node-c11a-091: `pairs-high`, `levels-large` AVX-512 at
  ε 10⁻³–10⁻⁶), 687064 (node-c11a-142: `levels-large` AVX2, `levels1` at 10⁻³), 687088 (node-c11a-091:
  `sweep` at 10⁵ and 10⁶ with AVX-512 and AVX2, `accuracy`), 687089 (node-c11b-003: `time`, `worst`),
  687098 (node-c11a-053: Auto against Rotation at 10⁶, ε 10⁻³–10⁻⁵, AVX-512 and AVX2, ABBA).
- locust batches 1–6 (quiet gate; others ≤ 4 % of a core): `pairs`, `pairs-high`, `levels`,
  `levels-large` (10⁻³, 10⁻⁴, 10⁻⁵, 10⁻⁶, 10⁻⁸), `levels1`, `sweep` (10⁵, 10⁶), `time`, Auto against
  Rotation at 10⁶.
- Added beyond the plan: the 10⁶ ABBA time (`time` at 10⁵ runs Auto as Rotation at 10⁻⁶ and 10⁻⁸, so
  it says little about Batched); real and complex k against `main` by checksum on the M6 (report §6.3).

## Open questions
- The margin by thread count (for the PR). CH4.0 set m* at one thread's margins (1.15–1.45) and
  accepted Batched's loss at many threads. On Yukawa the loss at full threads is large: at 1 × 40
  (Kathleen, AVX-512 and AVX2) and 1 × 72 (locust) Batched loses every level of p ≥ 15 (0.05–0.76×
  Rotation) where at one thread it wins the cube's level 3 at p = 15 and 18 (1.88×, 1.28×) and the pairs
  predict 2–3× at 16+ columns. The rule cannot read the threads (constraint 9 as amended at H6.G), so
  the crossover is chosen where the full-thread levels still win, and the one-thread loss below it is
  stated.
- Answered in the report (§3, §4): the crossover is cut where the full-thread levels still win (x86 14,
  NEON 12), NEON's margin raised to 1.45; the report's question 1 asked for the sign-off.
- Signed off 2026-12-03, the report's questions 1–3: "Q1-3 as recommended" (the constants adopted;
  the sweep's misses accepted as named; the V rule's price under Auto left to CH2.1d3c). Proposal §5.5
  amended.
