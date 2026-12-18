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
  `--study levels`, `--pruning`); `tools/helmholtz/tasks/ch2-3d2-runs.sh` (`boxes`), `tools/helmholtz/ch2-1d3c2-runs.sh` (the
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
  (P2L, M2P, the translations). Documented in `OverrideM2l` and on `HelmholtzFmmBuilder::m2l_overrides`
  (the operator's module docs have no overrides section); `m2l_on` reports the level's M2L as RCR. No change on Laplace's paths, `tetraleaf-plan` or any default.
- **tetraleaf-validate**: `helmholtz_boxes --p2p auto|reference|<isa>` (`Case::p2p`; the machine class the
  library's rules read, refused before MPI if the machine lacks the ISA, as `helmholtz_accuracy` does), and
  `--m2l-off l,…` (one `OverrideM2l::Off` per level, beside the run's other overrides), named in the column
  "run". The example's header documents both.
- **tools/helmholtz/tasks/ch2-3f1-runs.sh** (stages `smoke`, `m24`, `classes`, `rescan`) and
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
- tetraleaf-exec, `tests/helmholtz/m2l_override.rs` (`the_overrides_per_level`): `Off` on each level
  chooses the level's tables as `Rcr` does (Rotation, no waves, no classes, the degree as run), every
  other level the setting's.
- tetraleaf-validate: no new test (no new column or `Row` field). The two options are exercised by the
  runs script's `smoke` stage on each machine (the row names `M2L off on 4` and the class; `--p2p avx2`
  refused before MPI on the M6), and `--m2l-off` by every `m24` launch.

As built (2026-12-04): the FMM check is `check_m2l_off` on the cube at kD = 60 and at κD = 60 (Yukawa);
the uniform tree at kD = 20 had three levels only, and Yukawa's leaf rule bounds no width, so its tree
is level 3 named with 4 points per leaf. Every M2L left out: the near field within 5.6·10⁻¹⁶; each
level's part 0.45–0.55 (real k), 1.6·10⁻⁸ and 6.7·10⁻⁵ (Yukawa, levels 2 and 3).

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

None. Done on 2026-12-04:
- locust (NEON), by hand: `smoke m24 classes rescan` 20:13–20:46, level 6 left out (`OFF_LEVELS=6`) at
  20:46, `rescan2` 21:11–21:17; outputs `~/projects/fmm-archive/locust/ch2-3f1/neon/`.
- Kathleen 687908 (AVX-512, node-c11a-093, 58:46) and 687909 (AVX2, node-c11a-095, 1:00:50): `smoke m24
  classes rescan`; 687920 (`rescan2`, both classes, 29:59) and 687921 (`rescan2`'s x86-only cases,
  21:39); every launch exit 0; outputs `~/projects/fmm-archive/kathleen/runs/ch2-3f1/{avx512,avx2}/`.

## Checks run

`cargo fmt --all -- --check`; Clippy default, `--examples`, `--workspace --all-targets` (also on stable);
`RUSTDOCFLAGS="-D warnings" cargo doc --no-deps`; at opt-level 1 `cargo test` (1,567) and `--workspace`
(1,611) passed; `.github/scripts/run-mpi-tests.sh` over every MPI executable at 2 and 4 ranks (30
launches) passed. `helmholtz_m2l` at one rank, opt-level 1, the M6: 70.4 s at load about 3 (CHA.8a's
65.6 s; the new check adds a few seconds); at 2 and 4 ranks 70.7 and 64.0 s on a loaded M6. A self-review
by a subagent: two blocking findings (a misread cell, PlaneWave at κD = 500, 10⁻⁷; the rescan too narrow),
both fixed (the report; the stage `rescan2` over every plateau miss on each class); its non-blocking ones
applied (the report's wording, `--m2l-off` refused with a study or a repeated level before MPI, the
exec CLAUDE.md line, this record, the tables' shares near rounding).

## Findings that changed the plan

- On the plateau under RCR the binding level at κD = 300 and 500, 10⁻⁸, is the deepest (level 6: 92 %
  and 97 % of ∇φ's Σ|e|²), not level 5 as under CH2.3d2's term, which had raised level 6 already. Level 5
  binds under the defaults, where the V rule makes level 6's V pairs near pairs (exact; 0 V pairs left there). The `m24` stage's `--raise-by` raises the level
  of the largest share (6 there); the `rescan` stage reads level 5 under Auto.

## Open questions

The report's §7, questions 1–4, signed off on #302 (the user on #302, 2026-12-04: "Q1-4 as recommended"):
1. the term kept as it is;
2. proposal §3.5 and §5.5 amended to the measured cause, with an Also on CH5.1;
3. CH2.3h (the plateau when no gradients are asked) added off the priority list;
4. CH2.3f2 closed with question 2's amendment and no change to the rule; named Rotation with the near rules
   off stated in §5.5 as outside the term's cover.
