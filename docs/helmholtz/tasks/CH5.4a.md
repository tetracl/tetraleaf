# CH5.4a The need over the window, and the term's form

Started 2026-12-07 on `tbetcke/h-ch5-4a`. Roadmap: "CH5.4a The need over the window, and the term's form"
(CH5.4, "Complex k's degree term by the field's norm", added at the H5 gate and split into CH5.4a and CH5.4b on
2026-12-07). Proposal: §10 CH5.1 (the acceptance complex k's degrees serve); §3.5 ("Complex k", the calibrated
rule), §5.6, §9.1, §2. Gate: `docs/helmholtz/gates/H5.md` §1.8, §2; review `docs/reviews/2026-12-06-H5.md`, M28,
M29, A19, B26.

## Goal
Measure how much tighter than ε complex k's levels must be across the window Im kD 3–10 at Re kD 100–500, where
`CH5_1B_COMPLEX`'s linear ramp misses (H5 gate: ∇φ 1.10 ε AVX-512, 1.29 ε NEON at W1 500 + 7i, 10⁻⁵), and give
complex k an opt-in term of the need's form, min(e^{Im kD}, |k|D/2) (review M28), whose constants cover it, as
CH5.4b's candidate.

## Acceptance (roadmap *Done when*)
"the least tightening f (every level and the waves at ε/f, f ∈ {10, 30, 100, 300, 1000}) within target measured
on W1 at §9.1's N and on W1@16, the constant density, at Re kD 100, 300, 500 × Im kD 3–8 and 10, D1's six ε,
on AVX-512 (Kathleen) and NEON (locust); per-level scans (pair evidence) at the window's worst cases; an opt-in
complex-k term of the need's form (proposal §3.5's min(e^{Im kD}, |k|D/2), `ComplexTerm`'s field-norm part), its
constants the least that cover every measured need, within target on the window (Re kD 100–500 in steps of 100,
Im kD 3–10) on both classes; the default unchanged."

Within target (§9.1, D1's range): relative ℓ2 of φ and ∇φ at the samples ≤ ε and the worst box ≤ 100 ε
(`helmholtz_boxes`' measure). The proposal's §10 CH5.1 criterion ("error within target over a grid of (Re kD,
Im kD) on W1") is what the term serves; CH5.4 as a whole closes the window the H5 gate found in it. CH5.4b
carries the rest of CH5.4's *Done when* (AVX2, the ramp's ends, random charges, the form's added error, CH5.1b's
runs repeated, the cost A B B A, the scan to Im kD = 1,000, the default and the proposal).

## The model (review M28, re-derived at the gate)
For the unit density on a sphere of radius R = D/2 and x = kR, ∇φ's mean normal component at the surface is
e^{2ix}/2 − sin x e^{ix}/x. For real k |∇φ| ≈ 1/2; under damping it falls to about e^{−Im kD}/2 plus a floor
1/(|k|D). ε is relative to that norm, so an unchanged absolute truncation error needs ε tightened by about

    N(k) = min(e^{Im kD}, |k|D/2).

In the units of `ComplexTerm` (a₀ = D √3/2, the domain's circumradius): e^{Im kD} = e^{s Im(k) a₀} with
s = 2/√3 ≈ 1.155, and |k|D/2 = n |k| a₀ with n = 1/√3 ≈ 0.577. `CH5_1B_COMPLEX`'s scale min(100, 12 Im(k) a₀)
= min(100, 10.4 Im kD) lies below N at Re kD = 500 from Im kD ≈ 4.5 (52–73 against 125–250 at Im kD 5–7), and
the misses sit there.

## Read first
- `docs/helmholtz/gates/H5.md` §1.8 (the window's runs: `fmm-archive/{kathleen,locust}/runs/h5-gate/m28-*`), §2.
- `docs/reviews/2026-12-06-H5.md` §1.2 (M28, M29), §1.3 (A18, A19), §1.4 (B26).
- `tetraleaf-validate/results/helmholtz-ch5-1b.md` §2, §4, §5 (the factor stage, its least f), §6, §9;
  `docs/helmholtz/tasks/CH5.1b.md`.
- `tetraleaf-exec/src/helmholtz/degree.rs` (`ComplexTerm`, `ComplexDegrees::Scaled`, `degree_for`),
  `operator.rs` (`wave_tolerance`), `tests/helmholtz/degree.rs`, `tests/helmholtz/plane_wave.rs`
  (`complex_levels_by_the_complex_terms_tolerance`).
- `tetraleaf-validate/examples/helmholtz_boxes.rs` (`--complex`), `helmholtz_calibrate.rs` (`--scan levels`);
  `tools/helmholtz/tasks/ch5-1b-runs.sh`, `ch5-1b-tables.py`, `common.py`.

## Changes
- tetraleaf-exec `helmholtz::degree`: `ComplexTerm` gains `norm: Option<FieldNorm>`, a public
  `FieldNorm { rate, size }` (s per Im(k) a₀, n per |k| a₀). Its scale becomes

      S = max(min(F, max(1, c Im(k) a₀)), min(e^{s Im(k) a₀}, n |k| a₀)),   ε_l = ε min(1, e^{c₂ Im(k) a} / S),

  with `norm: None` exactly today's (`CH5_1B_COMPLEX` keeps `None`: every output bit for bit). The ramp stays
  the floor, so the candidate is never looser than the default (CH5.1b's question 3 kept the ramp at
  Im kD ≈ 1). `ComplexTerm::tolerance` takes |k| a₀ beside Im(k) a and Im(k) a₀ (`degree_for` and
  `wave_tolerance` pass it). ε_l ≤ ε and ε_l is ε times a factor of k and the radii, so the degree never falls
  as ε falls. A constant `FieldNorm::MODEL` (s = 2/√3, n = 1/√3). The default rule does not change in this
  task. Docs: the complex-k paragraph of the module and `ComplexTerm`.
- tetraleaf-exec `helmholtz::operator`: `wave_tolerance` passes |k̂_0| √3 (|k| a₀).
- tetraleaf-validate `helmholtz_boxes`: `--complex norm:c,c₂,F,s,n` (a `ComplexTerm` with the field-norm part);
  the column "run" names it as `scaled` does.
- `tools/helmholtz/tasks/ch5-4-runs.sh` (stages `smoke`, `need`, `scans`, `window`; CH5.4b adds its own) and
  `tools/helmholtz/tasks/ch5-4-tables.py` on `common.py` (modes `need`, `summary`, `window`, `scans`, `degrees`).
- Report `tetraleaf-validate/results/helmholtz-ch5-4a.md`.
- Public API: `FieldNorm`, the field `ComplexTerm::norm`, `ComplexTerm::tolerance`'s argument; no
  tetraleaf-plan change; no convention; no dependency.

## Tests that prove it
- `tests/helmholtz/degree.rs`: a term with the field-norm part by hand (S at points on both sides of each
  min and max, ε_l against the formula); `norm: None` equals the old formula at every point of the existing
  by-hand test; the candidate's degrees ≥ `CH5_1B_COMPLEX`'s on a grid of (Re kD, Im kD, ε, level), equal at
  Im k = 0 and on Yukawa (real k and Yukawa unchanged bit for bit); the degree never falls as ε falls.
- `tests/helmholtz/plane_wave.rs`: the waves' tolerance under a term with the field-norm part is the term's
  ε_l at the level's Im(k) a, Im(k) a₀ and |k| a₀ (clamped at min(ε, 10⁻⁸)).
- tetraleaf-validate `tests/helmholtz_accuracy.rs` (existing): `check_defaults` unchanged (the default not
  changed); the harness's `--complex norm:` parse refuses malformed constants (a small unit test in the
  example, as the other options').
- The MPI executables at 2 and 4 ranks unchanged (no default moved).

## Checks
`/verify` (fmt, Clippy default and workspace all targets with `cargo +stable clippy` too, docs `-D warnings`,
`cargo test` and `--workspace`, the four Helmholtz MPI executables at 2 and 4 ranks, Clippy `--features
rustfft`). Laplace protection: none touched (the Helmholtz degree module, the operator's wave tolerance, the
harness). `python3 tools/helmholtz/common.py` selftest if `common.py` changes; `shellcheck` on the runs script.

## Machine runs
Accuracy only, never timed for a decision: one rank with every core, `helmholtz_boxes` (`helmholtz_calibrate`
for the scans), complex charges, gradients, the constant density (the record's worst for the degrees, CH4.3c3,
CH4.8, CH5.1b), `--m2l defaults --pruning default`, D1's six ε, references cached per case. Kathleen
`singlenode` 1 × 40, AVX-512 native, slow nodes c11b-004 and c11b-013 excluded, one stage per job; locust
1 × 72, NEON, `uptime` checked first. Outputs at the root's `runs/ch5-4a/<class>` (outside the synced tree),
archived to `~/projects/fmm-archive/<machine>/runs/ch5-4a/`. `tools/helmholtz/tasks/ch5-4-runs.sh`:
1. `smoke` (the M6 or locust): W1@16 at 500 + 7i, 10⁻⁵, under the default, `scaled:1e9,0,100` and the model.
2. `need` (AVX-512, NEON): W1 at §9.1's N and W1@16 at Re kD ∈ {100, 300, 500} × Im kD ∈ {3, 4, 5, 6, 7, 8,
   10}, under the default and under every level and the waves at ε/f (`--complex scaled:1e9,0,f`: the ramp
   at its cap F = f on every level, no loosening) for f ∈ {10, 30, 100, 300, 1000}: 252 launches per class.
   Decides: the least f within target per case over D1's six ε, against N(k) and the default's scale.
3. `scans` (NEON; the scans read no class but rounding): `helmholtz_calibrate --scan levels` (Rotation,
   pruning off) on W1@16 at 500 + 6i, 500 + 7i, 300 + 7i, D1's six ε: each level's least degree within ε
   against the default's and the candidate's. Pair evidence (the five rules' second).
4. `window` (AVX-512, NEON): the candidate (and the default beside it, from `need`) on W1 at §9.1's N and
   W1@16 at Re kD ∈ {100, 200, 300, 400, 500} × Im kD ∈ {3, …, 10}: 80 launches per class. Decides: the
   candidate within target on the window on two classes (FMM evidence).

The candidate: the model (s = 2/√3, n = 1/√3) first. If a measured least f lies above its S at a case, n
(then s) rises by the least multiple in {1.5, 2, 3} that covers every case on both classes; the constants and
the cases that set them are stated. If the candidate misses in `window`, the same step once more, and the
report says so.

## Constraints and risks
- Constraint 1 (Laplace): no Laplace path is touched. Constraint 2 (determinism) and 9 (a function of k, the
  domain and ε alone, agreed over ranks): the term reads k and the radii only.
- The five rules: a wider scope (the term covers more of (Re kD, Im kD) than `CH5_1B_COMPLEX`'s cap): the cases
  earlier reports left out are the window (never run before the gate) and Im kD > 300 (M29), both in CH5.4's
  verification, the window here, the range in CH5.4b. Pair and FMM evidence: `scans` and `window`. The worst
  case the record names: the constant density on W1's sphere (the gate's misses). A changed default re-opens
  calibrations: no default changes here; CH5.4b lists them (CH5.1b §9's list). The machine class: the term
  reads no `Isa`, but the tree depth does (the leaf rule; review risk 3): two classes here, AVX2 in CH5.4b.
- Risk: |k|D/2 grows with Re kD and with Im kD at strong damping, where CH5.1b measured needs of only 10–100
  (Im kD 100–300); the candidate's cost there is CH5.4b's to time, and its sign-off may cap it.
- Risk: f = 1000 was sometimes worse than f = 100 (CH5.1b §5), now with the waves at ε/f too; the report reads
  the least f, not the least error.

## Pending runs
None. Every stage ran: 746 launches (376 NEON, 370 AVX-512), all exit 0. Kathleen jobs 688898, 688899 (need) and 688916, 688917
(window), on nodes c11a-132, c11a-133 and c11a-032. locust: smoke, need and scans in one detached run, then the
window, plus one cause check (`rotation-w1-500-7-default-native`: W1 500 + 7i, 10⁻³ and 10⁻⁵, `--m2l
rotation`). Raw outputs are in `~/projects/fmm-archive/{kathleen,locust}/runs/ch5-4a/`. Report
`tetraleaf-validate/results/helmholtz-ch5-4a.md`.

## Deviations
- "Tests that prove it" named a small unit test of the `--complex norm:` parse in the example. The example has
  no unit tests (none of its options has one), so none was added. Checked by hand instead (M6, the release
  build at a3fceee4): `norm:` with s = −1, n = 0, four values, s = inf or s = NaN, and `scaled:` with five
  values each print the usage and run nothing; `norm:12,0.1,100,1.7320508,0.8660254` runs. The smoke stage
  and every window launch exercised the accepted form.
- The candidate rule raised both n and s by 1.5. 500 + 7i (|k|D/2 binds) needs n, and 500 + 4i
  (e^{Im kD} binds, AVX-512 W1@16's 10⁻⁸ box) needs s; n alone could not reach it. The report says so
  (§5).
- One extra run outside the plan: the Rotation check of §4 (one launch, accuracy only).

## Record
- Debug test time (opt-level 0, M6, load about 5): `tetraleaf-exec`'s `helmholtz` test executable 166 s;
  the new tests 8 s together.

## Open questions
The report's §10: (1) the form and constants √3, √3/2 as CH5.4b's candidate; (2) the 10⁻³ margin and
f = 1000's misses to CH5.4b's A19 item; (3) the default unchanged here.

Signed off 2026-12-07, the user: "Q1–3 as recommended".
