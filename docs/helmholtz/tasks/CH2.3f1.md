# CH2.3f1 What Yukawa's degree term compensates, and the levels under Auto per class

Started 2026-12-04 on `tbetcke/h-ch2-3f1`. Roadmap: "CH2.3f1 What Yukawa's degree term compensates, and
the levels under Auto per class" (CH2.3f split on 2026-12-04 into f1 and f2; item 17 of the priority list).
Proposal: §10 CH2.3 (no row of its own: CH2.3f was added at H2.G); §3.5 and §5.5 (the term, amended at
CH2.3d1, CH2.3d2 and H2.G); §9.1 (the box measure and its 100 ε bound); §2 constraints 1, 2, 9. Review
2026-12-03, M24, A14, A16, A17 (`docs/reviews/2026-12-03-H2.md` §1.2–1.3).

## Goal

Measure what Yukawa's degree term compensates now that Auto runs the waves on damped levels, rescan the
levels it raises under Auto on every machine class, and recommend for sign-off whether the term stays,
is relaxed where the waves run, or Auto prefers the waves or pruning where it raises the degree.

## Acceptance (the roadmap's *Done when*; no §10 row)

M24's three runs on W1@16's constant density at κD = 300, 500 and 1000, D1's six ε (`helmholtz_boxes`:
named PlaneWave under the plateau, `ch4-8b`, and under the default; Rotation under the plateau with level
5's M2L left out, a measurement override `OverrideM2l::Off`, since the pruning rule cannot prune the
coarsest occupied leaf level, A15; level 5's M2L alone raised); the plateau and the default under the
library's defaults on CH2.3d2's worst trees (W1@16, W2 at 10× and 100×; constant density, κD 3–1000 with
400 and 500), per machine class (AVX-512 and AVX2 on Kathleen, AVX2 through a `--p2p` setting of
`helmholtz_boxes`; NEON on locust), each level that binds under the plateau rescanned (raised from the
plateau under Auto's M2L until within ε and the bound); φ's worst box beside ∇φ's (A17); a report
recommending the remedy for sign-off, and the term's cause in proposal §3.5 and §5.5 stated as measured.

The bound (§9.1, as CH2.3d2 read it): the worst box of the deepest level at most 100 ε for κD ≤ 500 (D1's
range for Yukawa); reported beyond.

## Read first

- `tetraleaf-validate/results/helmholtz-ch2-3d2.md` §3–§4 (the term's calibration: 92 % of W1@16's worst
  box at κD = 300 on level 5; the c₂ grid), `helmholtz-ch2-3d1.md` §0, `helmholtz-ch2-1d2.md` §2 (RCR's
  error under damping), `helmholtz-ch2-5.md` §4 (86.5 → 0.22 ε), `docs/helmholtz/gates/H2.md` §1.7 (NEON's
  class: 24.0 ε; AVX-512: 36.05 ε).
- `tetraleaf-exec/src/helmholtz/operator.rs`: `M2lOverride`, `OverrideM2l`, `level_degrees`, the level
  calls' pruning checks; `pruning.rs` (`pruned_levels`: levels below the coarsest occupied leaf level only).
- `tetraleaf-validate/examples/helmholtz_boxes.rs` (`--m2l`, `--rule`, `--raise-by`, `--raise-levels`,
  `--study levels`, `--pruning`); `tools/helmholtz/ch2-3d2-runs.sh` (`boxes`), `ch2-1d3c2-runs.sh` (the
  quiet gate to copy).

## Probe (the M6, 2026-12-04, before the plan)

W1@16 (`w1:100000`, 16-point leaves), constant density, κD = 300, 10⁻⁸, plateau (`ch4-8b`), pruning off,
1 × 6: Rotation's worst box 7,403 ε (ℓ2 of ∇φ over every target 72.8 ε); named PlaneWave and the defaults
32.4 ε (ℓ2 0.023 ε). `--pruning θ` with θ up to 10⁷ prunes levels 0–4 only: level 5 holds the coarsest
occupied leaves, so the rule never prunes it (A15). Hence the override.

## Changes

- **tetraleaf-exec** (Helmholtz only): `OverrideM2l::Off`, a measurement setting like the others (no
  default sets one): the level's M2L level call does nothing, its tables are RCR's (as `Rcr`, so no waves,
  diagonal form or matrix tables are built for it), every other call of the level as the setting gives it
  (P2L, M2P, the translations). Documented in `OverrideM2l` and the module's "Pruning"/overrides text;
  `m2l_on` reports the level's M2L as RCR. No change on Laplace's paths, `tetraleaf-plan` or any default.
- **tetraleaf-validate**: `helmholtz_boxes --p2p auto|reference|<isa>` (`Case::p2p`; the machine class the
  library's rules read, refused before MPI if the machine lacks the ISA, as `helmholtz_accuracy` does), and
  `--m2l-off l,…` (one `OverrideM2l::Off` per level, beside the run's other overrides), named in the column
  "run". The example's header documents both.
- **tools/helmholtz/ch2-3f1-runs.sh** (stages `smoke`, `m24`, `classes`, `rescan`) and
  **ch2-3f1-tables.py** on `common.py`.
- Report `tetraleaf-validate/results/helmholtz-ch2-3f1.md`.
- Conventions: none.

## Tests that prove it

- tetraleaf-exec, `tests/helmholtz_m2l.rs` (the overrides' family), the trusted path the near field:
  - with `Off` on every level from 2 and the leaf size `N + 1` (uniform leaves, no W or X list), the FMM's
    output equals the direct sum over each target's adjacent leaves (`tetraleaf_ref::helmholtz::p2p`) to
    rounding, on Helmholtz and on Yukawa, φ and ∇φ;
  - with `Off` on a level without V pairs the output is bit for bit the setting's;
  - additivity (the M2L contributions are linear in the multipoles and pass down by L2L): under
    Rotation, the near field (every level `Off`) plus Σ_l (the full output − the output with level l
    `Off`) equals the full output to rounding, and each level with V pairs contributes a nonzero part;
  - at 1, 2 and 4 ranks (the MPI executable), bit for bit across ranks.
- tetraleaf-validate, `tests/helmholtz_accuracy.rs`: `check_box_study` gains the override (`m2l_off`) on a
  small Yukawa case, its row naming it and its error at least the setting's where the level has V pairs.
- The class setting: `--p2p` reaches `Case::p2p` (the library's rules read it); a check that a Yukawa case
  run with `P2pChoice::Isa(Isa::Scalar)` and with the machine's ISA reports each level's choice as
  `yukawa_wave_choice` of that class (on the M6, NEON against the scalar class's NEON tables: same; the
  test asserts the parsed choice only, the class's effect is in the runs).

## Checks

`/verify` (tetraleaf-exec and tetraleaf-validate changed: fmt, Clippy workspace and all targets, also on
stable, docs with `-D warnings`, `cargo test --workspace` at opt-level 1, the MPI list's `helmholtz_m2l`
at 1, 2 and 4 ranks; constraint 1: no Laplace path touched).

## Machine runs

All accuracy only (the times reported, never decided on); one rank, 1 × cores, release, BLAS at 1.
- **M24** (`m24`): W1@16 constant, κD 300, 500, 1000, D1's six ε, pruning default and off: Rotation under
  the plateau, the plateau with level 5 off, the plateau with level 5 raised by 1, 2, 4, 8 (Rotation),
  named PlaneWave under the plateau and the default, the defaults under the plateau and the default; the
  level study (`--study levels`) on Rotation under the plateau. On every class (the runs name M2Ls, so
  the class changes only the P2P kernel and Auto's runs).
- **Classes** (`classes`): CH2.3d2's worst trees (W1@16, `w2:100000`, `w2:100000x100`), constant density,
  κD 3, 30, 100, 300, 400, 500, 1000, D1's six ε, `--m2l defaults --pruning default`, the plateau and the
  default, each in its own launch: Kathleen AVX-512 (native) and AVX2 (`--p2p avx2`), locust NEON.
- **Rescan** (`rescan`): every (tree, κD, ε) where the plateau under the defaults misses ε or the bound on
  a class, its binding levels (`--study levels`'s largest share) raised from the plateau by 1–8 under
  Auto's M2L (`--raise-levels l --raise-by …`, `OverrideM2l::Setting`), per class; the degree that meets
  the bound against the default's.
- What they decide: whether the term compensates RCR's error (Rotation's miss gone with level 5 off or
  under waves) or the field norm (the waves' plateau misses as RCR's does); where Auto leaves RCR on a
  binding level; the remedy recommended.

## Constraints and risks

- Constraint 1: no Laplace path, layout, table or default changes; the override is Helmholtz-only and
  off by default. Constraint 2: the override is a per-level setting agreed on every rank (checked with the
  others). Constraint 9: unchanged (no rule reads data).
- A wider scope (H6's first rule): this task changes no default; f2 lists the cases if one changes.
- Worst cases (H4's rule): CH2.3d2 named W1@16's constant density the worst; it runs over the bound's whole
  range κD ≤ 500 plus 1000.
- Every class (H2's rule): AVX-512, AVX2 and NEON all run; the M6 takes NEON's constants and is the probe's
  machine only.
- Calibrations under the term (H2's rule): listed in f2's line (Batched rule, waves' cost model, near
  rules' constants); this task changes none.
- Kathleen is near full (191 of 192 nodes allocated on 2026-12-04): the jobs may queue; `singlenode`, one
  setting per launch, slow nodes c11b-004 and c11b-013 excluded.

## Pending runs

(filled in step 6)

## Open questions

(filled when they arise)
