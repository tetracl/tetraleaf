# CH5.5 Complex k's f64 range on the diagonal form's levels

Started 2026-12-08 on `tbetcke/h-ch5-5`. Roadmap: "CH5.5 Complex k's f64 range on the diagonal form's levels"
(added on 2026-12-07 at the H5 gate, its finding G1, `docs/helmholtz/gates/H5.md` §1.8 and §2; the Also of CH5.4b2:
W1 at 30 + 1000i under the defaults). Proposal: §10 has no CH5.5 row (a gate's task); §3.6 (the rule and its bound
E), §5.4 (the diagonal form), §5.6 (complex k; amended at the H5 gate and at CH5.4b2, naming CH5.5); §2 constraints
1, 2, 6 and 9.

## Goal

No NaN from the diagonal form at any damping up to Im kD = 1,000, pruning on or off: a strongly damped class goes to
RCR under the bound's default factor, and the form's tables stay finite under every factor.

## Acceptance (roadmap *Done when*; CH5.5 has no §10 row)

No NaN at Im kD up to 1,000 with pruning off: such levels refused before the build, as CH2.3b's `range` refuses
Yukawa's f64 range, or sent to RCR; a test at the range's edge (finite output, or the refusal); the same answer on
every rank, checked at 2 and 4 ranks (constraint 9). Also (CH5.4b2): W1 at §9.1's N at 30 + 1000i returns NaN under
the defaults; the test takes this case too.

## The cause (found 2026-12-08 on the M6)

Reproduced: `helmholtz_boxes --workload w1 --kd 30 --kim 1000 --eps 1e-5 --density constant --charges complex
--pruning default --m2l defaults` gives NaN in every output; level 2 (k a 6.49, k̂ = 3.75 + 125i in its units) takes
25 of 34 classes on the form, "largest E/(θ ε) 0.000". Two defects in `tetraleaf_ref::helmholtz::diagonal`, each
0 · ∞ from forming e^{iz} (z = k̂|t|, |t| from 4 to 10.4) in f64 or double-double where Im z exceeds the exponent
range:

1. **The bound** (`bound.rs`, `log10_hankel_term`): e^{iz} underflows to 0 from Im z ≈ 745, so the log term is
   −∞ and E is its floor C₀ u: every class with |t| > 745/125 = 5.96 "passes". The true E there is about
   e^{Im k̂ 2a} ≈ 10¹⁸⁸ (S6's factor e^{Im k̂(|t| + 2a)} times |hⱼ| ≈ e^{−Im k̂|t|}): every class belongs on RCR. The
   9 classes that failed are the near ones (|t| ≤ 5.96, Im z ≤ 745, nothing underflows).
2. **The transfer function** (`transfer.rs`, `Series::new`): the coefficients e^{Im z} (2l + 1) iˡ hₗ(z) form hₗ
   from e^{iz} in double-double (0 from Im z ≈ 745) and multiply by e^{Im z} (∞ from 709): NaN. Reached by any
   class whose bound passes at such Im z: under the factor of the radii (`DampingFactor::RADII`, an option for
   studies, `--diagonal radii`) E ≈ e^{−Im k̂(|t| − 2a)} is small and legitimately passes, and the output was NaN
   with the bound fixed. In double-double the low part of e^{iz} leaves the normal range from Im z ≈ 634 already
   (the extended precision lost before the NaN).

Prototype (this branch, the M6): with both fixed, the case is finite under the defaults (level 2 on RCR, every
error 0.000 ε) and under `--diagonal radii` (both levels on the form, 0.000 ε).

## Read first

- `docs/helmholtz/gates/H5.md` §1.8 (M29, G1), §2; `tetraleaf-validate/results/helmholtz-ch5-4b2.md` §9 (the NaN case).
- `tetraleaf-ref/src/helmholtz/diagonal/{mod.rs, bound.rs, transfer.rs, dd.rs, angles.rs}`.
- `tetraleaf-tables/src/helmholtz/diagonal/transfer.rs` (`class_bounds_damped`; W_c = 4π ik̂ e^{2β − Im k̂|t|} T̂_c,
  the factor's exponent Im k̂(2√3 − |t|) < 0 on every class, so it underflows to 0, never overflows).
- `tetraleaf-exec/src/helmholtz/operator_diagonal.rs` (`diagonal_rule_classes`); `tests/helmholtz_m2l.rs`
  (`check_diagonal_damping`, the model of the new check).

## Changes

- `tetraleaf-ref` (`helmholtz::diagonal`): `DAMPING_FACTORED_FROM` = 600 (crate-private, `mod.rs`): from Im z ≥ 600
  the bound's Hankel term starts its recursion from e^{i Re z} and adds −Im z log₁₀ e in log space, and the
  transfer coefficients take e^{Im z} hₗ(z) from the same recursion from e^{i Re z} (`dd::hankel_damped`) without
  the factor e^{Im z}. Below 600 both are formed as before, bit for bit (so every class choice and every table of
  every run on record below Im z = 600 is unchanged). No public API changes; no value changes below the threshold.
- No change in `tetraleaf-tables` or `tetraleaf-exec`'s library code: the rule (`diagonal_rule_classes`) reads the
  corrected bound; the tables read the corrected series (both builds: `Transfer` and `AngleTable` share `Series`).
- Why "sent to RCR" and not "refused": under S6's factor (the default) the corrected bound sends every such class to
  RCR, which the H5 gate and CH5.4b2 measured within target with the form off (`--diagonal off`, 2·10⁻¹³ on W1 at
  30 + 1000i); RCR's own f64 range is CH2.3b's `check_range`. Nothing is refused.
- Docs: `tetraleaf-ref`'s `diagonal` module docs and `Transfer`'s; `tetraleaf-ref/CLAUDE.md` one line;
  `tetraleaf-exec/CLAUDE.md`'s feature list one line.
- Conventions: none. CONVENTIONS §3.15 states T̂ = e^{Im z} T; computing it from e^{i Re z} is the same value.

## Tests that prove it

- `tetraleaf-ref`, `bound.rs` unit tests:
  - `log10_hankel_term` from the threshold on against `tetraleaf_math::radial::hankel_h` (which returns e^{Im z}
    hₗ, an independent f64 implementation): log₁₀(|z| max (2j + 1)|h̃ⱼ|) − Im z log₁₀ e within 10⁻¹² at Im z =
    600, 750, 1,300 and 3,000 (finite where the old form is −∞);
  - continuity at the threshold: the old form at Im z = 600 (formed by hand) and the new within 10⁻¹² in log₁₀;
  - the case's bound: k̂ = 3.75 + 125i, a = √3, p = 15, every |t| of the 34 classes: S6's E > 1 (finite or +∞,
    never NaN); the old form's floor reproduced by hand for |t| > 5.96 (the regression shown).
- `tetraleaf-ref`, `transfer.rs` unit tests: the series' coefficients from the threshold on against the old form at
  Im z just below it (599.9 against 600.1 is not the same z; instead the two recursions at one z = 30 + 600i, by hand,
  relative 10⁻²⁸ in double-double); `Transfer` at k̂ = 3.75 + 125i, |t| = 10.4, p = 15: every sample finite, and
  equal to Σ (2l + 1) iˡ h̃ₗ Pₗ from `hankel_h` within 10⁻¹² relative to max |cₗ|. The existing hash test
  `the_transfer_samples_as_before_the_split` keeps the bits below the threshold.
- `tetraleaf-tables`, `tests/helmholtz/diagonal_transfer.rs`: at k̂ = 3.75 + 125i, p = 15, `class_bounds` (S6) all
  above 10⁻³ (no class at any of D1's ε) and every bound finite or +∞; `DiagonalM2l::build_by` of all 34 classes,
  direct and interpolated: every sample finite.
- `tetraleaf-exec`, `tests/helmholtz/diagonal.rs`: `diagonal_rule_classes::<f64>` at the case's k̂ and p for ε 10⁻³ to
  10⁻⁸, both builds: empty under S6, every class under RADII (finite bound).
- `tetraleaf-exec`, `tests/helmholtz_m2l.rs`, new `check_diagonal_range` (the range's edge in the FMM): points on the
  sphere (W1's shape), k D = 30 + 1000i on the unit domain, ε = 10⁻⁶, complex charges, gradients; (a) the library's
  defaults; (b) `default_builder` with pruning off and the form by the rule (S6): no class on any level; (c) the same
  under RADII: some level on the form. Each: every output finite, φ and ∇φ within `ERROR_FACTOR` ε of the direct sum,
  at 2 threads bit for bit, and on several ranks the one-rank FMM bit for bit (`check_one_rank`); the check fails on
  every rank or none. It must fail before the fix (NaN), shown by reverting `tetraleaf-ref`'s two changes by hand.
  Run at 1, 2 and 4 ranks (`run-mpi-tests.sh`).

## Checks

`/verify` (fmt; Clippy default, workspace all targets, `+stable`; docs `-D warnings`; `cargo test` and `--workspace`
at opt-level 1; `run-mpi-tests.sh` at 2 and 4 ranks; tetraleaf-ref's, -tables' and -exec's own checks). tetraleaf-ref
and tetraleaf-tables tests by crate. `cargo test -p tetraleaf-tables --release -- --ignored the_bound_on_the_fmms_levels`
(the bound on the FMM's levels, which reads `class_bounds`).

## Machine runs

The M6 only, accuracy, nothing timed (one rank, `helmholtz_boxes`, the binaries of `main` at 989f3bb1 and of this
branch, each built right before):
- **G1's cases**: W1@16 (10⁵ points) at 30 + 800i and 30 + 1000i with pruning off, six ε, under S6 (the default) and
  the radii's factor; and the reachable case, W1 at §9.1's N at 30 + 1000i under the defaults, six ε. Decides: no
  NaN, within target.
- **Nothing else changed**: CH5.4b2's `ends` stage at Im kD 500 and 1,000 (W1 and W1@16, Re kD 30–500, the candidate
  now the default, six ε) with `main`'s and this branch's binaries; the reports' error columns identical but for the
  NaN cases. Decides the claim that no finite run on record changes.

The fix reads no machine class (`Isa`): the bound and the transfer series are functions of k̂, p and the class alone;
the trees differ by class, but on every tree the change only touches classes with Im k̂|t| ≥ 600, where S6's bound is
astronomically above every tolerance before and after (so a finite run's choices are the same on every class).
Rule 5's runs on AVX-512, AVX2 and NEON are therefore not repeated; the report says so.

## Constraints and risks

- Constraint 1: `tetraleaf-ref`'s `helmholtz::diagonal` is not on Laplace's paths; Laplace not touched.
- Constraint 2, 9: the bound and the series are functions of k̂, p, the class and the factor alone; every rank takes
  the same classes; the MPI check confirms at 2 and 4 ranks.
- Constraint 6: the new paths are checked against `tetraleaf_math`'s f64 Hankel functions (independent) and the old
  forms where both are finite.
- Risk: double-double's low part degrades from Im z ≈ 634; the threshold 600 lies below it.
- A default changes? No: under the defaults (S6's factor) only the NaN cases change (bits below the threshold, and
  above it every class failed before and fails now). No calibration reopened. Under the radii's factor (an option for
  studies) a class with Im z between 600 and 745 kept a finite table before and now takes the new series' (the same
  value; the old one's double-double low part degraded from Im z ≈ 634): on level 2 from Im kD ≈ 462; no run on
  record took the radii's factor there (CH5.1c2's reached Im kD 300).

## Record (2026-12-08)

- **The test fails before the fix** (shown by hand: `git checkout main -- tetraleaf-ref/src`, the test run at
  opt-level 1, one rank, then `git checkout HEAD -- tetraleaf-ref/src`): "Rotation, pruning off, the rule: an output is
  not finite" (the first run, before the free-cost setting existed) and, with it added, "the defaults, free form
  costs: an output is not finite". The library's defaults on this 1,500-point tree keep level 2 on RCR by the time rule
  with or without the fix (W1 at §9.1's N, 7,162 points, took it under the defaults: the `ends` runs).
- **Self-review** (a subagent on the plan, the roadmap's *Done when*, §2 and the branch): nothing blocking; applied:
  level 2 in the tree and not pruned asserted for every setting, the farthest class (Im z = 1,299) asserted on level
  2 under the radii's factor, the transfer test against max |cₗ| (the plan's measure; Σ |cₗ| before), the check's
  doc comment, the radii caveat above. Its Q2: no other place of the form's pipeline (the tables' factor
  e^{2β − Im k̂|t|}, `AngleTable`, `ExtendedTransfer`, `operator_diagonal`) forms e^{iz} or e^{Im z} so that it
  can reach NaN at Im kD ≤ 1,000 under any public factor (the factor's exponent is negative, it underflows to 0).
- **Checks (the M6, load 18–30 from other jobs)**: fmt; Clippy default, `--examples`, workspace all targets,
  `+stable`; docs `-D warnings`; at opt-level 1 `cargo test` (1,593 passed) and `--workspace` (1,637);
  `run-mpi-tests.sh` at 2 and 4 ranks, all 15 executables passed (`helmholtz_m2l` 150 s and 182 s); the
  `print_the_hashes` of `main` and the branch the same; the ignored `the_bound_on_the_fmms_levels` (54 s);
  `ch5-5-tables.py selftest`; `shellcheck`. Debug times at opt-level 0, one rank: `helmholtz` 279 s (CH5.4b2: 204
  s at load 11–15; here 22–30), `helmholtz_m2l` 1,762 s (no opt-level 0 figure on record; at opt-level 1, one rank,
  83 s against CHA.8a's 66 s; 77 s with the check's first three settings; `main`'s not re-timed under this load).
- **CI on the first push** (run 48042771066): `helmholtz_m2l` failed in `run-tests`, both MPI jobs and
  `run-tests-rustfft` on the self-review's new assert: on x86 the library's leaf size (it reads the machine class)
  gives the 1,500-point sphere two levels, no level 2. Fixed by naming 32 points per leaf on the two defaults settings
  (the crate's rule for tests whose levels must not depend on the machine). With it the plain defaults setting also
  returns NaN before the fix (on NEON: `main`'s `tetraleaf-ref` by hand, "the defaults: an output is not finite"), so
  the test takes the Also's defaults case directly. After it: one rank 182 s at opt-level 1, 2 ranks 257 s, 4 ranks
  276 s (`RUN_TIMEOUT=900`, CI's; the script's local default 300 s timed out at load 30), the M6.
- **Runs**: `~/projects/fmm-archive/m6/runs/ch5-5/` (`main`, `branch`; the binaries copied beside them).

## Pending runs

None.

## Open questions

The report's §8, signed off 2026-12-08, the user: "Q1-2 as recommended": (1) proposal §3.6 "Complex k", §3.5 and
§5.6 amended to the fix, Appendix A's line; (2) the classes sent to RCR, nothing refused, and CH5.4b2's Also (W1 at
§9.1's N) shown by the M6 run, the test taking the defaults' route on a 1,500-point tree.
