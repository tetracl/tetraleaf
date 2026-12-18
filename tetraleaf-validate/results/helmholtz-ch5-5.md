# Helmholtz CH5.5: complex k's f64 range on the diagonal form's levels

Task plan: `docs/helmholtz/tasks/CH5.5.md`. Branch `tbetcke/h-ch5-5`. Roadmap: CH5.5 (added on 2026-12-07 at the H5
gate, its finding G1, `docs/helmholtz/gates/H5.md` §1.8; the Also of CH5.4b2). Proposal §3.6 (the rule and its bound
E, "Complex k"), §5.4, §5.6; §2 constraints 1, 2, 6 and 9.

Runs: `tools/helmholtz/tasks/ch5-5-runs.sh`, stages `g1` and `ends`, with `main`'s `helmholtz_boxes` (989f3bb1) and this
branch's (db88a780), each into its own directory. Tables: `tools/helmholtz/tasks/ch5-5-tables.py`, modes `runs` and
`same`. Raw outputs and both binaries: `~/projects/fmm-archive/m6/runs/ch5-5/` (`main`, `branch`). The M6, one rank ×
6 threads, accuracy only (nothing timed), D1's six ε, the constant density, complex charges.

## 0. Summary

1. **The cause: two underflows of e^{iz}, z = k̂|t|, in `tetraleaf_ref::helmholtz::diagonal`.** On W1's level 2 at
   kD = 30 + 1000i (k̂ = 3.75 + 125i in the level's units, |t| from 4 to 2√27 ≈ 10.4) Im z reaches 1,299. e^{iz}
   underflows to zero from Im z ≈ 745, in f64 and in double-double:
   - **the bound** E (`bound.rs`): its Hankel term read −∞, so E read its floor C₀ u and the rule took the 25 classes
     with |t| > 5.96 (the H5 gate's "25/34" on level 2); their true E under S6's factor is about e^{Im k̂ 2a} ≈ 10¹⁸⁸;
   - **the transfer function** (`transfer.rs`, `Series::new`): the coefficients e^{Im z} (2l + 1) iˡ hₗ(z) formed
     hₗ from e^{iz} (0) and multiplied by e^{Im z} (∞ from 709): 0 · ∞ = NaN in every sample, so NaN in every output.
2. **The fix: from Im z = 600 the modulus e^{−Im z} is never formed.** The bound keeps it in log space; the
   coefficients start the Hankel recursion from e^{i Re z}, the e^{Im z} hₗ(z) of the stored normalisation directly
   (`dd::hankel_damped`). Below Im z = 600 both are formed as before, bit for bit (§2). No public API, convention,
   dependency or Laplace path changes.
3. **No NaN at Im kD up to 1,000, pruning on or off (§3, §4).** Under S6's factor (the default) every strongly damped
   class goes to RCR, which is within target there; under the radii's factor (an option for studies) the form takes
   them with finite tables and the same errors as the form off. G1's cases (W1@16, 30 + 700i, 800i, 1000i, pruning
   off, three forms, six ε): 54 of 54 runs within target on the branch, 29 of 54 NaN on `main`. Nothing is refused
   before the build: the *Done when*'s second option ("or sent to RCR").
4. **No finite run on record changes (§5).** Only runs with Im kD ≥ 462 reach Im z ≥ 600 on level 2; CH5.4b2's `ends`
   at Im kD 500 and 1,000 are all of them. Rerun with both binaries (96 runs each): 15 of 16 launches the same as
   `main` in every printed cell but the times; the 16th, W1 at §9.1's N at 30 + 1000i (the Also of CH5.4b2), was NaN
   at all six ε on `main` and is within target now (ℓ2 ≤ 2.9·10⁻⁵ ε; level 2 on RCR where `main` took 25 classes).
   Every run within target on the branch (worst ℓ2 0.114 ε, worst box 62 ε).
5. **The test at the range's edge (§3)**: `check_diagonal_range` in `helmholtz_m2l` (kD = 30 + 1000i, four settings,
   finite, within 10 ε of the direct sum, 2 threads and the one-rank FMM bit for bit) at 1, 2 and 4 ranks; it fails
   before the fix (NaN) under the pruning-off setting and the defaults' route at free form costs.

## 1. The cause, by numbers

| quantity | level 2 at kD = 30 + 1000i | where it leaves f64 |
| --- | --- | --- |
| Im z = Im k̂ \|t\| over the 34 classes | 500 (\|t\| = 4) … 1,299 (\|t\| = 2√27) | e^{iz} = 0 from Im z ≈ 745 (\|t\| > 5.96: 25 classes) |
| e^{Im z} in `Series::new` (double-double) | up to e^{1299} | ∞ from Im z ≈ 709 |
| double-double's low part of e^{iz} | e^{−Im z} · 10⁻³² | subnormal from Im z ≈ 634 |
| S6's E, true value (C_T u \|z\| max (2j+1)\|hⱼ\| e^{Im k̂(\|t\| + 2a)}) | ≈ e^{Im k̂ 2a} ≈ 10¹⁸⁸ | read C₀ u = 2.2·10⁻¹⁴ before CH5.5 |
| the radii's E (factor e^{Im k̂ 2a}) | ≈ e^{−Im k̂(\|t\| − 2a)}: C₀ u on the far classes | (finite; legitimately passes) |

Reproduced on the M6 before the fix: `helmholtz_boxes --workload w1 --kd 30 --kim 1000 --eps 1e-5 --density constant
--charges complex --pruning default --m2l defaults` printed level 2 "diagonal 25/34, largest E/(θ ε) 0.000" and NaN in
every error; with the bound fixed alone the defaults' output was finite (level 2 on RCR) and `--diagonal radii` still
NaN (both levels on the form, the transfer functions' 0 · ∞); with both fixed both are finite.

## 2. The fix and why it keeps every bit below the threshold

`DAMPING_FACTORED_FROM` = 600 (`tetraleaf-ref`, crate-private): e^{−600} = 2.6·10⁻²⁶¹, inside f64's normal range with
the low part of a double-double normal too, so both forms agree to rounding at the threshold (tested).

- `log10_hankel_term(z, l_max)`: below 600 `(i z).exp()` as before, plus `0.0` (no bit changes); from 600
  `exp(i Re z)` and `− Im z · log₁₀ e` added. Tested against `tetraleaf_math::radial::hankel_h` (which returns e^{Im z}
  hₗ, an independent f64 implementation) within 10⁻¹² in log₁₀ at Im z = 600, 750, 1,300, 3,000; the old form's bits at
  Im z = 0.3, 500, 599 (l_max 0, 1, 30); both forms within 10⁻¹² at 600; the old form's −∞ at Im z = 750.
- `Series::new` (shared by `Transfer`, `AngleTable` and `ExtendedTransfer`): below 600 `hankel` then e^{Im z} as
  before; from 600 `hankel_damped` (the same recursion from e^{i Re z}) and no factor. Tested: the two forms at
  z = 30 + 600i within 10⁻²⁸ relative per coefficient (double-double); the old form NaN at Im z = 1,300, the new one
  finite; `Transfer` of the farthest class at k̂ = 3.75 + 125i, p = 15 against Σ (2l + 1) iˡ ĥₗ Pₗ from `hankel_h` within
  10⁻¹² of max |cₗ| at every sample (and the nearest class's, below the threshold). The existing hash test
  `the_transfer_samples_as_before_the_split` keeps the samples below it; `print_the_hashes` is the same on `main` and
  the branch.
- The tables' scalar factor 4π ik̂ e^{2β − Im k̂|t|} has the exponent Im k̂(2√3 − |t|) < 0 on every class: it
  underflows to 0 (0 · finite), never overflows; the self-review found no other formation of e^{iz} or e^{Im z} on
  the form's path that can reach NaN at Im kD ≤ 1,000 under any public damping factor.

## 3. Tests

| crate | test | what it shows |
| --- | --- | --- |
| tetraleaf-ref | `bound::the_hankel_term_at_strong_damping` | the term finite and right from the threshold; the old bits below it |
| tetraleaf-ref | `bound::the_bound_at_strong_damping` | level 2's 34 classes: S6's E > 1, never NaN; the old floor on exactly 25; the radii's E finite |
| tetraleaf-ref | `transfer::the_damped_hankel_functions_at_the_threshold`, `the_transfer_function_at_strong_damping` | the series at the threshold; the samples finite and right at Im z = 1,299 |
| tetraleaf-tables | `diagonal_transfer::the_bounds_and_tables_at_strong_damping` | no class under S6 at any of D1's ε, both builds' constants; all 34 classes' tables finite, direct and interpolated |
| tetraleaf-exec | `diagonal::the_rule_at_strong_damping` | `diagonal_rule_classes` empty under S6 on every level at D1's six ε, both builds; the radii's takes the farthest class; the operator holds no level |
| tetraleaf-exec | `helmholtz_m2l`'s `check_diagonal_range` | kD = 30 + 1000i on the sphere, ε = 10⁻⁶, four settings (below) |

`check_diagonal_range` (1,500 points on W1's sphere, the unit domain, complex charges, gradients): the library's
defaults with 32 points per leaf named (the library's leaf size reads the machine class: on x86 this tree has no
level 2); the defaults with the time rule at free form costs; Rotation, pruning off, the form by the rule (S6);
the same under the radii's factor. Each: level 2 in the tree and not pruned, every output finite, φ and ∇φ within 10 ε
in relative ℓ2 of the direct sum, 2 threads and (on several ranks) the one-rank FMM bit for bit; S6's settings take no
class, the radii's takes level 2 with its farthest class. Results (identical errors on 1, 2 and 4 ranks to the printed
digits but ∇φ's last ones): φ 2.8·10⁻¹⁶, ∇φ 1.2–1.5·10⁻¹⁶ in every setting; the radii's factor takes all 34 classes on
levels 2 and 3. Before the fix (`main`'s `tetraleaf-ref` sources, by hand, NEON): NaN under the defaults (with the
leaf size named), under "the defaults, free form costs" and under "pruning off, the rule". The roadmap's Also (W1 at
§9.1's N, 7,162 points, under the defaults) is run on the M6 (§5); the test takes the defaults on the smaller tree
(question 2). The free form costs keep the defaults' route on the form on x86, whose time rule reads other costs.

## 4. G1's cases (the H5 gate's): W1@16 with pruning off

W1@16 (10⁵ points on the sphere, 16 per leaf), Re kD = 30, pruning off, `--m2l defaults`; `default` is the
library's form (Auto, S6's factor, `Level`), `radii` the radii's factor, `off` the form off. ℓ2 at §9.1's samples
over ε (φ, ∇φ), box the worst ∇φ box of the deepest level over ε, classes on the form from level 2.

| kD | form | branch: worst ℓ2 / ε | worst box / ε | classes, levels 2–3 | `main`: NaN runs of 6 |
| --- | --- | ---: | ---: | --- | ---: |
| 30 + 700i | default | 0.0277 | 71 | 0 0 | 0 |
| 30 + 700i | off | 0.0277 | 71 | 0 0 | 0 |
| 30 + 700i | radii | 0.0277 | 71 | 34 34 | 6 |
| 30 + 800i | default | 0.017 | 58.2 | 0 0 | 5 |
| 30 + 800i | off | 0.017 | 58.2 | 0 0 | 0 |
| 30 + 800i | radii | 0.017 | 58.2 | 34 34 | 6 |
| 30 + 1000i | default | 0.0047 | 45 | 0 0 | 6 |
| 30 + 1000i | off | 0.0047 | 45 | 0 0 | 0 |
| 30 + 1000i | radii | 0.0047 | 45 | 34 34 | 6 |

On `main` 29 of the 54 runs are NaN: `default` at 800i from 10⁻⁴ and at 1000i at every ε (11), `radii` at every case and ε (18). At 700i `main`'s `default` ran level 2 on RCR at every ε (its bound underflowed
only on the classes with |t| > 8.51, and none of them ran on the form; at 800i, from 10⁻⁴, 12 classes did). On the branch the three forms give the same
errors at every printed digit: the form's pairs contribute e^{−Im k̂(|t| − 2a)} ≲ 10⁻¹¹⁰ relative.

## 5. Nothing else changes: CH5.4b2's ends at Im kD ≥ 500 with both binaries

Only a class with Im k̂|t| ≥ 600 can see the change: on level 2 (k̂ = kD/8, |t| ≤ 10.4) from Im kD ≈ 462, on deeper
levels later. Of the runs on record only CH5.4b2's `ends` at Im kD 500 and 1,000 (and the H5 gate's M29 scan, the same
cases on W1@16) are there; CH5.1b's grids, CH5.2's and the window stop at Im kD 300. They rerun with `main`'s binary
and the branch's under today's defaults (W1 at §9.1's N and W1@16; Re kD 30, 100, 300, 500 × Im kD 500, 1,000; six ε;
pruning by default):

| tree | kD | branch: worst ℓ2 / ε | worst box / ε | `main`: NaN runs of 6 | the same as `main` but for times |
| --- | --- | ---: | ---: | ---: | --- |
| W1 | 30 + 500i | 2.04e-05 | 0 | 0 | yes |
| W1 | 100 + 500i | 0.0123 | 3.65 | 0 | yes |
| W1 | 300 + 500i | 0.0399 | 3.67 | 0 | yes |
| W1 | 500 + 500i | 0.114 | 12.2 | 0 | yes |
| W1 | 30 + 1000i | 2.87e-05 | 0 | 6 | **no** |
| W1 | 100 + 1000i | 0.000299 | 0.01 | 0 | yes |
| W1 | 300 + 1000i | 0.00584 | 1.51 | 0 | yes |
| W1 | 500 + 1000i | 0.0402 | 5.88 | 0 | yes |
| W1@16 | 30 + 500i | 0.0619 | 9.99 | 0 | yes |
| W1@16 | 100 + 500i | 0.0647 | 10.7 | 0 | yes |
| W1@16 | 300 + 500i | 0.0903 | 14 | 0 | yes |
| W1@16 | 500 + 500i | 0.00404 | 0.45 | 0 | yes |
| W1@16 | 30 + 1000i | 0.0047 | 45 | 0 | yes |
| W1@16 | 100 + 1000i | 0.00552 | 45.5 | 0 | yes |
| W1@16 | 300 + 1000i | 0.00501 | 50.6 | 0 | yes |
| W1@16 | 500 + 1000i | 0.00329 | 62 | 0 | yes |

W1 at 30 + 1000i: `main` printed regimes DDHL and 25 classes on level 2 at every ε (NaN); the branch DDLL, no class,
ℓ2 1.8·10⁻¹¹–1.8·10⁻⁶ relative (2.9·10⁻⁵ ε in ∇φ at most), box 0.00 ε. Every other launch prints the same degrees,
leaves, errors, boxes, regimes and classes as `main`: no finite run on record changes. W1@16 at 30 + 1000i under the
defaults was finite before and is unchanged (its levels 0–4 pruned at the leaf size 16, the H5 gate's M29).

## 6. What changes and what does not

- Changes: the bound E and the transfer series where Im k̂|t| ≥ 600, so on levels with Im k̂ ≥ 57.7 (W1's level 2 from
  Im kD ≈ 462). Under S6's factor those classes went to RCR before wherever the bound was finite (Im z < 745) and go to
  RCR now everywhere; the NaN cases are finite now. Under the radii's factor (an option for studies) the tables of
  such classes are the same values with double-double's precision restored (no run on record took it beyond Im kD 300).
- Does not change: any bit below the threshold (every run of the window, CH5.1b's grids, CH5.2's cases, every real-k
  and Yukawa run); any default; the decisions' inputs (constraint 9: functions of k̂, p, the class and the factor);
  Laplace (no Laplace path touched).
- The machine class: the bound and the series read no `Isa`; the trees differ by class (the leaf rule), but on every
  tree the change touches only classes whose S6 bound was astronomically above every tolerance or NaN-producing, so
  the per-class runs of rule 5 are not repeated (AVX-512 and AVX2 not run; NEON on the M6).

## 7. Checks

On the M6 (load 18–30 from other jobs): fmt; Clippy default, `--examples`, workspace all targets, `+stable`; docs
`-D warnings`; at opt-level 1 `cargo test` (1,593 passed) and `--workspace` (1,637); `run-mpi-tests.sh` at 2 and 4 ranks
(all 15 executables); `print_the_hashes` on `main` and the branch; the ignored `the_bound_on_the_fmms_levels`;
`ch5-5-tables.py selftest`; `shellcheck`. Debug times at opt-level 0, one rank: tetraleaf-exec's `helmholtz` 279 s
(CH5.4b2: 204 s at load 11–15), `helmholtz_m2l` 1,762 s (at opt-level 1 83 s; CHA.8a's 66 s).

## 8. Questions for sign-off

Signed off 2026-12-08, the user: "Q1-2 as recommended". Question 1 is applied in the proposal (§3.5, §3.6 "Complex k",
§5.6, Appendix A); question 2 in the roadmap's CH5.5 line.

1. **The proposal amended to the fix.** §3.6 "Complex k" gains: "(Amended at CH5.5.) Where Im(k)|t| ≥ 600 the bound's
   Hankel term keeps e^{−Im(k)|t|} in log space and the transfer function's coefficients are formed without it (before
   CH5.5 e^{ik|t|} underflowed: E read its floor C₀ u and the samples 0 · ∞; the H5 gate's G1); S6's factor then sends
   every such class to RCR." §3.5's last sentences and §5.6's (the NaN "CH5.5's", "CH5.5 guards such levels") read that
   the NaN is mended and the verified range of §3.5 includes W1 at 30 + 1000i; Appendix A gains the line.
   Recommended: yes.
2. **"Sent to RCR", not refused, and the Also by the M6 run.** The *Done when* allows either; the fix sends the classes
   to RCR under the default factor and keeps the form finite under the others, so nothing is refused. The Also asks
   the test to take W1 at §9.1's N under the defaults: the test takes the defaults' route (free form costs) on a
   1,500-point sphere, and W1 at §9.1's N itself is the M6 run of §5 (within target, NaN on `main`). Recommended: accept.
