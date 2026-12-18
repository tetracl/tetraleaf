# CHA.7f The level tolerance once

Started 2026-12-15 on `tbetcke/h-cha-7f`. Roadmap: "CHA.7f The level tolerance once. Split from CHA.7 on
2026-12-10. Review 2026-12-08, L12: ε_l computed once (`Degrees::resolve_with` returns it with the degrees) and
handed to the operator in one setter, in place of `degree_for`'s and `operator::term_tolerance`'s two derivations,
every output bit for bit. *Needs:* none. Not a *Need* of CH8.1." Proposal: none (a task of section HA: its
acceptance is the *Done when* with constraint 1).

## Goal
One derivation of each level's tolerance ε_l, the degree rule's, handed to `HelmholtzOperator` in one setter, every
output bit for bit.

## Acceptance (roadmap, verbatim)
ε_l computed once (`Degrees::resolve_with` returns it with the degrees) and handed to the operator in one setter, in
place of `degree_for`'s and `operator::term_tolerance`'s two derivations, every output bit for bit.

## Read first
- Review 2026-12-08, L12 (`docs/reviews/2026-12-08-*.md` §2.4), checked against the tree on 2026-12-15:
  - `DegreeRule::degree_for` (`helmholtz/degree.rs`) derives ε_l from the `Wavenumber` and the circumradii
    a = √3 radius(l, domain), a₀ = √3 radius(0, domain): on complex k under `ComplexDegrees::Scaled` the complex
    term's tolerance at Im(k) a, Im(k) a₀, |k| a₀; on Yukawa with a term the Yukawa term's at κ a, κ a₀.
  - `operator::term_tolerance` (`helmholtz/operator.rs`) derives it again from k̂₀ = `tables.k_hat(0)` with its own
    √3 and 2⁻ˡ: Im a₀ = √3 Im k̂₀, Im a = Im a₀ 2⁻ˡ, |k| a₀ = √3 |k̂₀|. It reads the FMM's ε
    (`with_plane_wave_tolerance`), the Yukawa term (`with_plane_wave_term`) and the complex term
    (`with_plane_wave_complex_term`): three setters, which the builder calls with the rule's parts
    (`fmm/build.rs`, the operator step). `wave_tolerance` is it with the floor min(ε, 10⁻⁸); the waves'
    precision, resolving degree and raise form read that, the diagonal form's classes under
    `DiagonalTolerance::Level` read `term_tolerance` itself.
  - The builder's step `levels` derives it a third time for the waves before the plan (`WaveSettings` with the
    two terms, `level_tolerance(k_root, l)`).
- Where the two differ in meaning, not only in rounding: under `ComplexDegrees::Larger` and `Tightened` (CH5.1b's
  measurement rules, not the default) `degree_for` reads the Yukawa term's tolerance on complex k, the operator ε
  (it reads a complex term only, which those rules lack). Bit for bit means the operator's ε there.
- Where they differ in rounding: Im(k) (√3 r_l) against (√3 (Im(k) r₀)) 2⁻ˡ. Powers of two are exact, so on a
  dyadic domain (the operator tests' unit cube) the two agree; on a domain of any side they can differ in the last
  bits, and the tolerance then too. Every reader of ε_l is a discrete choice (a precision by thresholds, a degree
  by a ceiling, a class by a bound ≤ ε_l), so an ulp moves an output only at a tie.

## Changes
`tetraleaf-exec` only (`src/helmholtz/degree.rs`, `operator.rs`, `operator_diagonal.rs`'s docs, `fmm.rs`'s docs,
`fmm/build.rs`), its tests, and `tetraleaf-validate`'s doc line on `plane_wave_tolerance` if needed.
- `degree.rs`:
  - `LevelTolerances` (public): the FMM's ε and each level's ε_l (`epsilon()`, `level(l)`, `levels()`;
    `uniform(ε, nlevels)`).
  - `DegreeRule::level_tolerance(k, a, a₀, ε)`: the one formula (complex k under `Scaled`: the complex term's;
    Yukawa with a term: the Yukawa term's; else ε, so `Larger` and `Tightened` keep ε for the waves and the form,
    as now). `degree_for` reads it on its `Scaled` and Yukawa branches (same arguments, so its degrees keep their
    bits); `Larger` and `Tightened` keep their own Yukawa tolerance, documented.
  - `DegreeRule::level_tolerances(k, domain, nlevels, ε)` and `Degrees::resolve_levels(rule, k, domain, nlevels)
    -> ResolvedDegrees { degrees, tolerances: Option<LevelTolerances> }` (`None` for named degrees);
    `resolve_with` returns `resolve_levels(…).degrees`, so its callers stay (a new method in place of a new return
    type of `resolve_with`: the degrees and ε_l from one call, without changing ten callers).
- `operator.rs`:
  - The kernel's `plane_wave_tolerance`, `plane_wave_term`, `plane_wave_complex_term` become one
    `tolerances: Option<LevelTolerances>`; the one setter `with_level_tolerances(Option<LevelTolerances>)`
    (panics on fewer levels than the operator's); `with_plane_wave_tolerance(Some(ε))` stays as its uniform form
    (ε_l = ε on every level: what no term gave). `with_plane_wave_term`, `with_plane_wave_complex_term` and their
    getters removed; `level_tolerances()` the getter. Re-selects the tables where any of the three did.
  - `term_tolerance` reads the vector (no k̂₀, no √3); `wave_tolerance` = it with the floor. `WaveSettings` carries
    `Option<&LevelTolerances>` in place of ε and the two terms.
- `fmm/build.rs`: step `levels` takes ε_l from `resolve_levels` with the degrees and carries it in `Levels`; its
  `WaveSettings` reads it; the operator step calls `with_level_tolerances` once in place of the three setters.
- Conventions: none. Public API: `HelmholtzOperator`'s two term setters and getters removed (the review's P19 asks
  for the setters' drift to be cut with L12), `with_level_tolerances`, `level_tolerances`, `LevelTolerances`,
  `ResolvedDegrees`, `DegreeRule::level_tolerance(s)`, `Degrees::resolve_levels` added.

## Tests that prove it
- **One derivation, handed** (new, `tests/helmholtz/degree.rs`, no MPI): over real, complex and Yukawa k (with and
  without each term; rules `CALIBRATED`, `CH5_1B`, `CH2_3D2`, `CH4_8B`, `Larger`, `Tightened`), ε 10⁻³…10⁻⁸ and
  dyadic and non-dyadic domains (sides 1, 0.73, 3.1e-3, 517): `resolve_levels`' degrees equal `resolve_with`'s, and
  on `Scaled` complex k each degree is `degree(Re(k) a, ε_l)`, on Yukawa with a term `plateau(ε_l)`, ε_l the
  vector's (the tolerance the level's degree meets); real k, `RealPart`, `Larger`, `Tightened`, no term: ε_l = ε.
- **The old derivation against the new** (the same test file): a replica of the removed `term_tolerance` (from
  k̂₀ = k r₀, √3, 2⁻ˡ) against `level_tolerances` on the grid above, bit for bit where the domain is dyadic; on the
  others the largest difference in ulps is printed. If any differs, the checksums below decide the outputs.
- **The FMM hands the vector** (`helmholtz_fmm.rs`'s complex-k default check, `helmholtz_yukawa.rs`'s
  `check_yukawa_term_waves`): `fmm.operator().level_tolerances()` equals `Degrees::resolve_levels`' for the FMM's
  rule, k, domain and levels, bit for bit (replacing the two term getters' assertions).
- The operator tests that set a term (`tests/helmholtz/plane_wave.rs`' `yukawas_levels_by_the_terms_tolerance`,
  `complex_levels_by_the_complex_terms_tolerance`, `complex_levels_by_the_field_norm`;
  `tests/helmholtz/diagonal.rs`' form-at-ε_l tests) take their vector from `DegreeRule::level_tolerances` on their
  unit cube, their by-hand values unchanged (dyadic: the same bits as before).
- **Every output bit for bit:**
  - The Helmholtz MPI list (`helmholtz_fmm`, `helmholtz_m2l`, `helmholtz_near`, `helmholtz_yukawa`,
    `helmholtz_node`, `helmholtz_device`'s refusals) and `invariance` at 2 and 4 ranks; `cargo test -p
    tetraleaf-exec` (the operator tests' by-hand ε_l and degrees).
  - Checksums against `main`'s binary (`main` at the branch point built into its own target directory):
    `helmholtz_accuracy` in release, `tools/helmholtz/tasks/cha-7a2-runs.sh` and `cha-7a2-compare.py` (every table cell
    but times and memory), stages `real`, `yukawa`, `complex`, `trees` (the term's stages, Yukawa and complex k
    with the pruning off and on, on W1's non-dyadic domains; real k and the trees where ε_l = ε) at 1 and 2 ranks
    × 1 thread on the M6. Not a timing run. Read: every compared cell equal, or the task stops and reports the
    cell.

## Checks
`/verify` on the M6 (Mac lane): fmt; Clippy default and workspace all targets; `cargo test` and `--workspace` at
opt-level 1; docs `-D warnings`; the MPI list at 2 and 4 ranks; the Laplace protection (no Laplace path in the
diff). `cargo clippy -p tetraleaf-exec --features rustfft --all-targets` and `cargo check -p tetraleaf-exec
--features cuda` (the device operator reads the operator's settings); Clippy of `tetraleaf-validate`.

## Machine runs
None off the M6: ε_l's derivation reads no machine class, and its readers' choices that do (the waves' smallest
degree, the form's costs) read the same ε_l as before wherever the bits are equal. If the old-against-new test
finds a difference, the checksums on the M6 decide; Kathleen's AVX-512 checksums would be added only if a cell
moved on the M6 or the difference sits on a level whose choice is x86's alone (then named in the report).

## Constraints and risks
- Constraint 1: no Laplace path (only `helmholtz/`); Laplace untouched, no D9.
- Constraint 2 (determinism): ε_l a function of k, the agreed domain and ε, the same on every rank.
- Constraint 9: unchanged (no machine class read).
- Risk: an ulp of ε_l at a tie of a discrete choice on a non-dyadic domain; the old-against-new test and the
  checksums show it or its absence.

## Results (2026-12-15)
- **The derivation:** `DegreeRule::level_tolerance` is the one formula; `degree_for` reads it on its `Scaled` and
  Yukawa branches, `level_tolerances` on every level, `Degrees::resolve_levels` returns it with the degrees
  (`ResolvedDegrees`). The builder takes both in step `levels`, its waves read the vector (`WaveSettings::tolerances`),
  and the operator step calls `with_level_tolerances` once. The operator's `term_tolerance` and `wave_tolerance` read
  the vector (no k̂₀, no √3); `with_plane_wave_term`, `with_plane_wave_complex_term` and their getters are gone.
  `with_plane_wave_tolerance` stays as the uniform form.
- **Old against new** (`the_level_tolerance_against_the_removed_derivation`, 5,040 tolerances: 5 sides × 7 k × 6
  rules × 3 ε × 8 levels): bit for bit on the dyadic sides. 134 differ on the others, by at most 3 ulps; the test
  bounds it at 8. The review's "bit for bit by construction" holds for ε_l on dyadic domains only. Elsewhere the
  outputs are bit for bit because no discrete choice sat at a tie, as the checksums show.
- **Checksums against `main`** (`main` at f9202510 built in its own worktree; `tools/helmholtz/tasks/cha-7a2-runs.sh` stages
  `real`, `yukawa`, `complex`, `trees` at 1 and 2 ranks × 1 thread on the M6, not timed; `cha-7a2-compare.py`):
  every compared cell is equal. 12 files, 8,760 cells, 55 checksums; Yukawa's Chosen second plan fired (108 M2L cells
  `/vchosen2`). The harness passes no domain, so each run's domain is the points' bounding box, a side that is not a
  power of two: the case where ε_l may move by an ulp. Raw outputs: `~/projects/fmm-archive/m6/cha-7f/`.
- **The FMM hands the vector:** `check_complex_pruning_default` (the defaults on complex k) and
  `check_yukawa_term_waves` hold the operator's `level_tolerances()` equal to `resolve_levels`' bit for bit.
- **The operator tests** that set a term (`plane_wave.rs`' three, `diagonal.rs`' three) take their vector from
  `DegreeRule::level_tolerances` on their unit cube. Their by-hand ε_l are unchanged and pass.

## Deviations
- `Degrees::resolve_levels` is a new method. `resolve_with` keeps its return type and returns its degrees, so its
  ten callers stay. The roadmap's wording had `resolve_with` return ε_l itself.
- The public result type is `ResolvedDegrees`, not the plan's `LevelDegrees`: the self-review found a private
  `operator::LevelDegrees`.
- `with_plane_wave_tolerance(Some(ε))` now panics unless 0 < ε < 1 (through `LevelTolerances::uniform`; documented).
  No caller passes any other ε, and the builder refuses one in `Degrees::resolve`.
- No Kathleen checksums: ε_l reads no machine class, and the M6's checksums moved no cell (plan, "Machine runs").

## Pending runs
None.

## Open questions
None.
