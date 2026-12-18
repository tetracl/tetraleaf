# CH5.1b The degree term under damping for complex k

Started 2026-12-05 on `tbetcke/h-ch5-1b`. Roadmap: "CH5.1b The degree term under damping for complex k"
(CH5.1 split into a–c on 2026-12-04). Proposal: §10 CH5.1; §3.5 (the degree rule, "Complex k", Yukawa's
term), §3.6, §5.5, §9.1, §2.

## Goal
Find which levels and M2L families make complex k's constant density miss ε under damping (CH5.1a §3.1),
and give complex k a degree rule that keeps W1@16, W2 (cap 10× and 100×) and CH5.1a's grid within ε and
the 100 ε box on AVX-512, AVX2 and NEON, for sign-off as the default.

## Acceptance (roadmap *Done when*; proposal §10 CH5.1, verbatim: "regimes as Section 3.6, with S6's damped results; error within target over a grid of (Re k D, Im k D) on W1")
"the constant density on W1@16 and W2 (cap 10× and 100×) over a grid of (Re kD, Im kD), D1's six ε,
under the defaults on AVX-512, AVX2 (Kathleen) and NEON (locust): whether complex k at Re(k) a (the
default) stays within ε and the bound, against Yukawa's term at κ = Im k and the larger of the two; a
degree rule for complex k for sign-off if the default misses, with pair evidence (per level, CH2.3d1's
scans) and FMM evidence; CH5.1a's grid within target under the result on the three classes." Within
target (§9.1): relative ℓ2 of φ and ∇φ at the samples ≤ ε, the worst box ≤ 100 ε (kD ≤ 500).

Reading of "Yukawa's term at κ = Im k" and "the larger of the two". Yukawa's degree is the plateau at
ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)) (`YukawaTerm`, c = 0.5, c₂ = 0.10). On complex k at high
Re(k) a the plateau alone lies below the high-frequency branch, so the term by itself is not a rule
there. Two complex-k rules are measured beside the default (`ComplexDegrees`, below):
- `Larger`: max(p(Re(k) a, ε), plateau(ε_l)), with κ = Im k: the larger of the default and Yukawa's
  degree, the roadmap's "larger of the two";
- `Tightened`: p(Re(k) a, ε_l): the whole rule at Yukawa's tolerance, the term applied to complex k
  (the roadmap's "Yukawa's term at κ = Im k" read as the term, not as Yukawa's plateau).
Both equal the default at Im k = 0 (ε_l = ε), so real k is unchanged bit for bit; on Yukawa (Re k = 0)
both are Yukawa's degree, unchanged. `Tightened` ≥ `Larger` ≥ the default on every level.

## Read first
- `tetraleaf-validate/results/helmholtz-ch5-1a.md` §3.1 (the misses; worst W1 500 + 10i at 10⁻⁶, 25.1 ε
  ℓ2; W1 300 + 30i at 10⁻⁷, 2,880 ε box).
- `tetraleaf-exec/src/helmholtz/degree.rs` (`DegreeRule::degree_for`, `YukawaTerm`, the docs' "Complex
  k takes Re(k) a, provisionally").
- Records: CH2.3d1 (the Yukawa scans, the term's model), CH2.3d2 (c₂ = 0.10, W2 at 100×), CH2.3f1
  (what the term compensates under Auto: the truncated (S|R) M2L under damping; rescans by `--study
  levels` and `--raise-by`), CH4.3c3 and CH4.8b (the constant density's branch and margin).
- `tetraleaf-validate/examples/helmholtz_boxes.rs` (`--m2l defaults`, `--study levels,m2l`,
  `--raise-by`, `--rule`, `--yukawa`, `--p2p`, `--reference-cache`), `helmholtz_calibrate.rs` (`--scan
  levels`, `--kim`), `tools/helmholtz/tasks/ch2-3f1-runs.sh`, `ch5-1a-runs.sh`, `common.py`.

## Changes
- tetraleaf-exec `helmholtz::degree`: a public `ComplexDegrees { RealPart, Larger, Tightened,
  Scaled(ComplexTerm) }` and a field `DegreeRule::complex` (after `yukawa`), read by `degree_for` on
  complex k only (Im k > 0 and Re k > 0). `Larger` and `Tightened` use the rule's Yukawa term at κ = Im k;
  `Scaled` its own `ComplexTerm { scale, damping, cap }`: ε_l = ε min(1, e^{damping Im(k) a} / min(cap,
  max(1, scale Im(k) a₀))), the whole rule at ε_l (added at the factor stage, below). Every existing rule
  keeps `RealPart`, so no default changes in this PR unless signed off. Docs: the complex-k paragraph.
- tetraleaf-exec `helmholtz::operator` and `fmm`: the waves' quadrature tolerance on complex k reads the
  `ComplexTerm`'s ε_l, clamped at min(ε, 10⁻⁸) as Yukawa's (`wave_tolerance`, `WaveSettings::complex`,
  `HelmholtzOperator::with_plane_wave_complex_term`, set by the FMM from `DegreeRule::complex.term()`;
  CH2.1d2b's precedent). None without a `Scaled` rule: bit for bit as before.
- tetraleaf-validate `helmholtz_boxes`: `--complex real|larger|tightened|scaled:c,c₂,F` (the rule's
  `complex`; unnamed the library's), named in the column "run"; `helmholtz_calibrate`: complex k's
  `point:` lines get the kind `complex` (as Yukawa's `yukawa`), which `fit` and `refit` leave out.
- `tools/helmholtz/tasks/ch5-1b-runs.sh` (stages smoke, study, scans, grid, factor, w1) and `ch5-1b-tables.py`
  (summary, grid, misses, degrees, factor, cost) on `common.py`.
- Report `tetraleaf-validate/results/helmholtz-ch5-1b.md`.
- If a rule is signed off as the default: `DegreeRule::CALIBRATED` takes it (in a later commit of this
  PR, after the sign-off), proposal §3.5/§5.5 amended with Appendix A, `tests/helmholtz/degree.rs` and the
  doctest updated. As done (sign-off below): `CH5_1B_COMPLEX` and `DegreeRule::CH2_3D2` (the default before,
  kept) added, `CALIBRATED` = `CH2_3D2` with `Scaled(CH5_1B_COMPLEX)`; proposal §3.5 and §5.6 (complex k's
  section, not §5.5, Yukawa's) amended with Appendix A; the doctest (real k) needed no change.
- Conventions: none. Dependencies: none. tetraleaf-plan: untouched.

## Tests that prove it
- `tests/helmholtz/degree.rs` (no MPI): `complex_degrees_by_rule`: on real k (Im k = 0) every
  `ComplexDegrees` gives the default's degrees bit for bit; on Yukawa every one gives Yukawa's term's;
  on complex k `RealPart` is p(Re(k) a, ε), `Larger` max of it and `plateau(ε_l)`, `Tightened`
  p(Re(k) a, ε_l), against hand values at named (k, a, a₀, ε); `Tightened` ≥ `Larger` ≥ `RealPart` over
  a grid; the degree never falls as ε falls (each rule).
- `Degrees::resolve` on complex k with a `Tightened` rule reads a₀ (the domain), like Yukawa's.
- tetraleaf-validate: `--complex` parsed and named in the run column (a small `helmholtz_boxes` case
  is not in the test executable; the option's parse is checked by `cargo run` in the smoke stage).
- The FMM evidence is the machine runs below (no new FMM test: the rule changes degrees only, and the
  FMM's tests of named degrees cover the paths).

## Checks
`/verify` (fmt, Clippy default and workspace all targets, also `cargo +stable clippy`; docs `-D
warnings`; `cargo test` and `--workspace` at opt-level 1; the four Helmholtz MPI executables at 2 and 4
ranks; Clippy with `--features rustfft`). Laplace protection: no Laplace path (the `helmholtz::degree`
module, the Helmholtz harness).

## Machine runs
Accuracy only, one rank with every core, `helmholtz_boxes` (and `helmholtz_calibrate` for the scans),
complex charges, gradients, the constant density unless named, the library's defaults (`--m2l
defaults`), pruning the library's. Kathleen `singlenode` 1 × 40 (AVX-512 native, AVX2 by `--p2p avx2`),
slow nodes c11b-004 and c11b-013 excluded; locust 1 × 72 (NEON). Outputs at the root's
`runs/ch5-1b/<class>`, archived to `~/projects/fmm-archive/<machine>/runs/ch5-1b/`.
`tools/helmholtz/tasks/ch5-1b-runs.sh` stages:
1. `study` (AVX-512 first, then NEON): CH5.1a's worst misses, W1 (§9.1's N) at 500 + 10i, 10⁻⁶ and
   300 + 30i, 10⁻⁷, and W1@16 (10⁵, 16 per leaf) at the same: `--study levels,m2l` with the binding
   level raised by 1, 2, 3, 4, 6, 8 (CH2.3f1's rescan), and Rotation on every level with `--study
   levels` (truncation alone). Decides: which level binds, under which M2L family (diagonal form, waves,
   RCR), and whether the miss is the degrees' (Rotation misses too) or a family's.
2. `scans` (AVX-512): `helmholtz_calibrate --scan levels` (Rotation, pruning off) on W1@16 at Re kD ∈
   {100, 300, 500} × Im kD ∈ {10, 30, 100}, the constant density, D1's six ε: each level's needed degree
   at (Re(k) a, Im(k) a, Im(k) a₀) against the three rules (pair-side evidence, CH2.3d1's form).
3. `grid` (all three classes): W1@16, W2 at 10⁵ with the cap at 10× and 100× at Re kD ∈ {30, 100,
   300, 500} × Im kD ∈ {1, 10, 30, 100, 300}, D1's six ε, under `--complex real`, `larger`,
   `tightened` (one launch per rule, the reference shared by `--reference-cache`).
4. `w1` (all three classes, the rule chosen from 1–3, and the default on NEON and AVX2, which CH5.1a
   did not run): CH5.1a's grid (W1 at §9.1's N, Re kD 10–500 × Im kD 1–300, random and constant).
Each decides the acceptance on its class; a rule's times are not decided here (accuracy only; the cost
of the degrees is reported from the build and evaluation columns, not timed for a decision).

## Constraints and risks
- Constraint 9: the degrees depend on k, the domain, ε (and the term's constants), never the machine
  class; the M2L choices under them read the class, so the errors are measured on all three.
- Constraint 1: no Laplace path.
- A wider scope: complex k's degrees rise from Re(k) a; CH5.1a ran AVX-512 only, so AVX2 and NEON on
  CH5.1a's grid (stage 4) are this task's.
- A default that changes re-opens its calibrations: the degrees under complex k feed D8's waves'
  resolving degree and the diagonal form's time rule (both read p_l), CH4.3a's damped bound cases
  (500 + 50i, 100 + 100i; the margin s) and CH5.1c (the bound's damping factor, to come). The report
  says for each whether it still binds.
- Pair and FMM evidence both: the scans (stage 2) and the grid (stages 3–4).
- Risk: CH5.1a's misses (up to 25 ε, 2,880 ε box) are far larger than Yukawa's before its term (2.94 ε);
  `Tightened` at Im kD = 10 tightens ε_l by about 4× only, which may not cover 25×. If stage 1 shows
  a family's error (the diagonal form or the waves under damping), the remedy is not the degrees: the
  report says so and the PR asks where it goes (CH5.1c for the form's bound).

## Deviations
- **A third rule shape, `Scaled`.** The study and the factor stage (a stage added for it: every level at
  ε/f, f ∈ {10, 100, 1000}) showed that the miss needs 10–100× in ε from Im kD ≈ 10 on, not growing with
  Im k, which neither `Larger` nor `Tightened` gives. `ComplexTerm` (c = 12, c₂ = 0.10, cap 100) is fitted
  to that table and is the candidate for sign-off.
- **The waves read the term.** With the term on the degrees alone NEON kept one miss (W1@16 300 + 10i,
  10⁻⁶, 1.72 ε) on a wave level resolved at ε; the operator change above mends it.
- **The scans ran on NEON**, not AVX-512 (the degrees and Rotation read no class).
- **The first x86 grid** (jobs 687991–687998) ran partly on a binary without `Scaled` or the waves'
  term: only its `real`, `larger` and `tightened` launches are used; the candidate's are the `v2` runs
  (688015–688018).

## Checks run
`/verify` on the M6 (2026-12-05): `cargo fmt --all -- --check`; Clippy default, `--examples`,
`--workspace --all-targets`, `cargo +stable clippy --workspace --all-targets`, exec and validate with
`--features rustfft`: clean; `cargo doc --no-deps`: no warnings; at opt-level 1 `cargo test` 1,572
passed, `--workspace` 1,616 passed; `run-mpi-tests.sh` at 2 and 4 ranks: all 15 passed. New tests about
4 s at opt-level 0 (`tests/helmholtz`, no MPI). Laplace: not touched.

Machine runs: all finished (report §1 names the jobs and launches). Raw outputs archived to
`~/projects/fmm-archive/{kathleen,locust}/runs/ch5-1b/`.

After the sign-off commit (M6, 2026-12-05): fmt; Clippy default, `--examples`, workspace all targets,
`+stable`, exec and validate with `--features rustfft`: clean; docs: no warnings; at opt-level 1 `cargo test`
1,572 and `--workspace` 1,616 passed (`--no-fail-fast`; the first run failed in `check_diagonal_store`,
fixed by naming `CH2_3D2` there); `run-mpi-tests.sh` at 2 and 4 ranks: all passed.

## Pending runs
None.

## Open questions
The report's §10, for sign-off: (1) `Scaled(12, 0.10, 100)` with the waves at ε_l as complex k's
default; (2) c₂ = 0.10 rather than 0; (3) the ramp at Im kD ≈ 1 kept; (4) two notes for CH5.1c (f = 1000
worse than 100; the damped bound under the new degrees).

Signed off 2026-12-05, the user's answer "Sign off Q1–4, then merge (Recommended)": questions 1–4 as
recommended. Applied in the commit "the sign-off": `CH5_1B_COMPLEX` the default's complex-k term
(`DegreeRule::CALIBRATED`), the waves at its ε_l through the builder; `tests/helmholtz/degree.rs` (the
constants, the default's degree at 100 + 10i by hand, `CH2_3D2` where a test meant Re(k) a) and
`check_complex_pruning_default` (the default's degrees and the waves' term, in `helmholtz_fmm`);
`check_diagonal_store` names `CH2_3D2` (the term reads Im(k) a₀, so k doubled no longer moves complex k's
degrees one level down, as on Yukawa); proposal
§3.5, §5.6 and Appendix A; question 4 is CH5.1c's Also on the roadmap.
