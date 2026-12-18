# CH9.0b2 Dipoles on W1 and W3, and FMM3D's

Started 2026-12-13 on `tbetcke/h-ch9-0b2`. Roadmap: "CH9.0b2 Dipoles on W1 and W3, and FMM3D's" (the Mac
lane, item 23; CH9.0b's second part after CH9.0b1, #340). Proposal: no §10 row (CH9.0 is the H1 gate's task,
D5's "dipoles get a later, separate task"); §1.2 (dipoles through C6.4's source-type interface), §2
constraints 1, 2, 6 and 9, §9.1 (the measures), §9.2 (FMM3D); CONVENTIONS §3.15 "Dipole sources" (version 5,
CH9.0a; its FMM3D item: "Helmholtz CH9.0b checks it against FMM3D's direct routine").

## Goal

The harnesses take dipoles, and the host FMM's dipoles are measured within ε on W1 and W3 under the library's
defaults for real, complex and imaginary k, with FMM3D's `hfmm3d` dipoles beside them as a check.

## Acceptance (the roadmap's *Done when*, verbatim)

"the harness takes dipoles (`helmholtz_accuracy`, `helmholtz_fmm3d`); W1 and W3 under the library's defaults at
kD 10–500 (W3 also under-resolved), real, complex (Im kD 1–30) and imaginary k (κD 1–100), ε 10⁻³, 10⁻⁶ and
10⁻⁸, real and complex moments; "within ε" read before the runs as the samples' relative ℓ2 errors of φ and of
∇φ against `direct_sum_dipoles` at most ε, the charges' measure; FMM3D's `hfmm3d` with `dipvec` against the
same sum at its eps (its sign of CONVENTIONS §3.15) where it meets it. A case outside ε asks, as a question for
sign-off, for a dipole term of the degree rule (the smallest Δp per kind of k that brings every case within
ε), before any default changes."

## How the pass is read (before the runs)

- **The default.** `helmholtz_fmm3d compare --settings defaults` (`Case::defaults`: every builder setting
  the library's, `check_defaults`' case), the sources `--sources dipoles`, one vector, gradients on, 1,000
  samples (§9.1), `Degrees::Tolerance(ε)` with the library's rule. The harness overrides nothing else (its
  `--p2p` stays `auto`, the library's; on Kathleen `--p2p avx2` names AVX2's class where that stage says so).
- **The measure.** The samples' relative ℓ2 errors of φ and of ∇φ (§9.1; `helmholtz_accuracy::errors` over
  the 1,000 sampled targets) against `Oracle`: `direct_sum_dipoles` in f64 (plus `direct_sum` where the
  sources carry charges too), times 1/(4π).
- **The margin.** None: a case is within ε when both errors are ≤ ε at that ε. A case above ε, on any machine
  class, is outside; the report lists it with its error over ε and the charges' error on the same case and
  tree (a second launch with `--sources charges`), and the PR asks question "a dipole term" (above).
- **FMM3D.** "Meets its eps" is FMM3D's same two errors against the same oracle ≤ eps. Its sign is shown
  twice: the driver's two-point check (`hfmm3d_s_d_g` at eps 10⁻¹² and `h3ddirectdg` against §3.15's closed
  form with d = `dipvec`, to 10⁻¹² relative, else the driver stops), and FMM3D's errors against our oracle
  (a flipped sign errs by 2, not by eps). A case where FMM3D misses its eps is reported as such, not as ours.

## Read first

- CH9.0b1's record (`docs/helmholtz/tasks/CH9.0b1.md`): `HelmholtzFmmBuilder::sources`,
  `HelmholtzFmm::evaluate_sources`, `HelmholtzSources`, `Dipoles`, the one-vector rule.
- `tetraleaf-validate/src/helmholtz_accuracy.rs`: `Case`, `Problem`, `Oracle`, `run_output`, `errors`.
- `tetraleaf-validate/src/helmholtz_fmm3d.rs` (`problem_bytes`) and `examples/helmholtz_fmm3d.rs`
  (`compare`); `tools/fmm3d/driver.f90` (`helmholtz` mode, `helmholtz_check`), `tools/fmm3d/run.sh`
  (`helmholtz_case`), FMM3D 2.1.0's `hfmm3d_s_d_g`, `hfmm3d_s_cd_g`, `h3ddirectdg`, `h3ddirectcdg`.
- `tetraleaf_ref::helmholtz::p2p::direct_sum_dipoles`.

## Changes

`tetraleaf-validate` (the harness) and `tools/` only; no library crate changes.

- **`helmholtz_accuracy`**:
  - `Case::sources: SourceType` (`Charges` in `Case::new` and `Case::defaults`, the library's; every
    earlier run repeats) and `Case::moments: Moments` (`Random` in both).
  - `Moments::{Random, Normal}`: `Random` each component of Re d and of Im d uniform in [−1, 1) from the
    generator of `seed + DIPOLE_SEED_OFFSET` (its own stream; the charges' streams unchanged); `Normal`
    d_j = μ_j r̂_j with μ_j charge vector 0's value at point j (so `--density` applies: `constant` gives
    the double layer of constant density on W1's sphere, the coherent field §9.1's constant density
    stands for, real for real moments) and r̂_j the unit vector from `DOMAIN`'s centre (W1's sphere's
    normal).
  - `Problem`: `sources`, `dipole_re`, `dipole_im` (empty without dipoles; `dipole_im` empty for real
    moments); the charge vectors drawn as today whatever the sources, so a charges problem is unchanged
    bit for bit; `complex_dipoles()`.
  - `Oracle::of_samples`: the charges' `direct_sum` where the sources have charges, `direct_sum_dipoles`
    into the same sums where they have dipoles, then 1/(4π).
  - `run_output`: `builder.sources(case.sources)`; with dipoles `evaluate_sources` (`HelmholtzSources` of
    the rank's block) in place of `evaluate`; charges' path unchanged.
  - `HarnessError`-style refusal: dipoles with `vectors > 1` (the library's `SourcesWithVectors`), refused
    before MPI in both examples.
  - `Row::sources` appended after the existing fields.
- **`examples/helmholtz_accuracy.rs`**: `--sources charges|dipoles|both` and `--moments random|normal`, named
  in a line "Sources:" under the density's when not charges.
- **`helmholtz_fmm3d`**: `problem_bytes` of a dipole problem writes a new layout, magic `NDFMMHD1`
  (`'NDFMMHD1'`, int64 n, s, t, seed, kind (1 dipoles, 2 charges and dipoles); real(8) sources(3,n);
  complex(16) charges(n) for kind 2; complex(16) dipvec(3,n); int64 sampled(s)); a charges problem stays
  `NDFMMHP1` byte for byte. `examples/helmholtz_fmm3d.rs`: `--sources`, `--moments` for `problem`,
  `compare` and `errors`, named in the header's line.
- **`tools/fmm3d/driver.f90`**: the `helmholtz` mode reads either magic; with `NDFMMHD1` it runs a dipole
  two-point check first (below), then `hfmm3d_s_d_g` / `hfmm3d_s_cd_g` per eps and `h3ddirectdg` /
  `h3ddirectcdg` for `direct`; targets (t > 0) refused for dipoles. A mode `helmholtz-dipole-check` runs the
  check alone. The two-point check: dipvec v = (0.3 − 0.7i, 0.2 + 0.1i, −0.5 + 0.4i) at x₂ = (1, 0, 0), the
  target x₁ = (0, 0, 0) (a second source with zero moment at x₁, so that the FMM sees two points), for k = 1,
  2.5, 1 + 0.5i, 2.5 + i, 0.5i, 3i; φ(x₁) and ∇φ(x₁) against §3.15's closed form with d = v to 10⁻¹²
  relative, both routines; stop 1 otherwise. `README.md`'s file table.
- **`tools/fmm3d/run.sh`**: `H_SOURCES` (default `charges`) and `H_MOMENTS` (default `random`) passed to
  `problem` and `compare`, a tag in the names where not charges.
- **`tools/helmholtz/tasks/ch9-0b2-runs.sh`** (stages below) and **`ch9-0b2-tables.py`** on `common.py`.
- Crate `CLAUDE.md`: one line in "Features" (Helmholtz). Module and example docs.

## Tests that prove it

In `tests/helmholtz_accuracy.rs` (the one MPI test; a small case, W1 at about 3,000 points), a new
`check_dipoles`:

1. **The problem.** A dipole problem's charge vectors equal the charges problem's bit for bit; its moments
   are the documented streams (the first moment's components from `SplitMix64::new(seed + offset)`);
   real moments have no imaginary part; `Normal` moments are μ_j r̂_j to 1e-15 and orthogonal to the sphere's
   tangent (|d × r̂| ≤ 1e-15 |d|).
2. **The oracle.** For `ChargesAndDipoles` the oracle equals the `Charges` oracle plus the `Dipoles` oracle
   to 1e-14 relative (linearity of the two direct sums); the dipole oracle at one sample equals a hand
   loop of `tetraleaf_ref::helmholtz::p2p::p2p_dipoles` over the sources to 1e-13 relative.
3. **The run.** `run` with `Case::defaults` and `--sources dipoles`, complex moments, at ε 10⁻⁶ on W1 at kD =
   20 (real), 20 + 2i (complex) and the Yukawa W1 at 3,000 points with κD = 10: both errors ≤ ε; the row's
   `sources` is `Dipoles`; checksums equal at 1 and 2 threads.
4. **The refusal.** Dipoles with two vectors are refused before the build (the harness's error).
5. **The FMM3D file.** `problem_bytes` of a dipole problem: the magic, the header (kind), the moments'
   bytes at their offsets, its length; a charges problem's bytes equal the old layout (the existing check
   of the file, unchanged, passes).

The driver's dipole check (FMM3D's sign) runs on the M6 against the M6's FMM3D build (the record's output in
the report); it is not a cargo test (FMM3D is outside the workspace).

## Checks

`cargo fmt --all`; `cargo clippy -p tetraleaf-validate --all-targets -- -D warnings` (and `--features
rustfft`: untouched options, but CI's job runs it); `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-validate`
(opt-level 1 target dir `target/opt1`); `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps -p
tetraleaf-validate`; `/verify` (the Mac lane: on the M6); `bash -n` and `shellcheck` on the scripts;
`python3 tools/helmholtz/common.py selftest` if it changes; the driver built by `tools/fmm3d/build.sh` on
the M6 and Kathleen.

## Machine runs

`tools/helmholtz/tasks/ch9-0b2-runs.sh <out> <stage…>`, accuracy only, nothing timed; each launch one case at ε
10⁻³, 10⁻⁶ and 10⁻⁸ (one oracle), `--settings defaults --sources dipoles`, both moment kinds (`--charges
real|complex`, the moments' kind):

- `w1`: W1 (§9.1's N) at real kD 10, 30, 100, 300, 500; complex kD 10, 100, 500 × Im kD 1, 10, 30;
  imaginary on `w1:100000` at κD 1, 10, 100. Random moments, real and complex (34 launches).
- `w1-normal`: the same k on W1 with `--moments normal --density constant --charges real` (the double layer
  of constant density, real moments; 17 launches).
- `w3`: W3 resolved (ten points per wavelength) at kD 10 and 30 (N ≈ 4.0·10³, 1.1·10⁵); under-resolved
  `w3:100000` at kD 100, 300, 500 and at the nine complex k; imaginary on `w3:100000` at κD 1, 10, 100.
  Random moments, real and complex (34 launches).
- `fmm3d`: `tools/fmm3d/run.sh helmholtz` with `H_SOURCES=dipoles H_SETTINGS=defaults`, complex moments, FMM3D
  default at ε 10⁻³, 10⁻⁶, 10⁻⁸ and the reference 10⁻¹² (the crosscheck's worst box, recorded, not
  decisive): W1 at kD 10, 100, 100 + 10i, i10 (`w1:100000`), W3 at kD 30 and `w3:100000` at kD 100.
- `charges`: for each case outside ε (if any), the same launch with `--sources charges` (the comparison
  the question needs).

Where: the M6 (NEON's constants) runs every stage for N ≤ 7.2·10⁵ (W1 to kD 300; W1 at kD 500, 2.0·10⁶
points, goes to Kathleen for memory: three lanes share the M6's 24 GB). Kathleen (AVX-512, one node in
`singlenode`, 4 × 10, `run.sbatch`) runs `w1`, `w1-normal`, `w3` and `fmm3d` whole. AVX2's class: the five
cases with the largest error over ε of the two other classes, on Kathleen with `--p2p avx2` (the rule of a
machine-read default: `Auto`'s crossovers and the near rules read the class; the dipole P2P itself does
not).

## Constraints and risks

- Constraint 1: no library or Laplace file changes; the harness's charges path keeps its bits (`Case::new`
  and `Case::defaults` unchanged in what they build; the existing checks unchanged).
- Constraint 2: checksums at 1 and 2 threads in the test; the runs print the checksum.
- Constraint 9: the moments enter no decision (the library's).
- Risk: the dipoles' errors exceed the charges' at the same degrees (Laplace's C6.4: 30–150×). CH9.0b1's
  small trees stayed within 0.19 ε; W1's sphere at high kD and 10⁻⁸ is the test. A miss is a question, not a
  change here.
- Risk: the reference dipole P2P (no SIMD kernel, CH9.0c) makes W1 at kD 500 slow; it runs on Kathleen.
- Risk: the near rules and the work cut price dipoles' P2P as charges' (time only, CH9.0c).

## Results

The report: `tetraleaf-validate/results/helmholtz-ch9-0b2.md`. On 2026-12-13, the M6 (NEON, 1 × 4, loaded by the other
lanes) and Kathleen (jobs 690903 build and driver, 690904 and 690905 the stages, 690907 AVX2; node-c11b-032, 4 × 10):

- **Within ε everywhere.** 498 rows (cases × ε) under the defaults, both errors at most ε in each: 219 NEON, 255
  AVX-512, 24 AVX2; the largest 0.363 ε (NEON, W1 at kD 30, complex moments, 10⁻⁶), 0.335 ε on AVX-512 and AVX2 (W1 at
  kD 100, 10⁻⁶). Complex k at most 0.007 ε on random moments; the double layer of constant density on W1 at most
  0.245 ε (500 + 10i, 10⁻⁸), its ∇φ below 0.001 ε (the near field dominates it on the sphere). No case outside ε, so
  the roadmap's question (a dipole term of the degree rule) is not asked.
- **FMM3D.** The driver's two-point check: FMM3D's dipoles are §3.15's with d = `dipvec` to 3·10⁻¹⁶ (both routines,
  six k, the M6 and Kathleen). On six cases FMM3D's dipoles meet their eps against our oracle at 10⁻⁶ and 10⁻⁸ and in
  four of six at 10⁻³; W1 and W3 at kD 100 miss at 10⁻³ by 1.22× and 2.28×, as FMM3D's charges do on the same cases
  (1.23×, 1.99×).
- **Beside the charges** (W1 and W3 at kD 100 on the M6): the dipoles' sampled errors 0.4–3.6× the charges' at the
  same degrees; the crosscheck's worst box (recorded, not gated) the charges' size (W1, 10⁻⁶: ∇φ 9.75 ε, charges 9.82 ε).
- The harness test `check_dipoles` (W1 at 3,000 points under the defaults, 10⁻⁶): real k with complex moments, complex
  k with real moments and Yukawa with charges and real moments within ε; printed in the test's output.

- After the self-review: FMM3D's charges-and-dipoles path (`H_SOURCES=both`, kind 2) on W1 at kD 30 and `w1:100000`
  at κD 10, ours at most 0.364 ε, FMM3D within its eps in all six rows; and W1 at kD 30 with charges and with dipoles
  alone, where the box measure's ∇φ (not gated) is 12.9 ε for charges and 14.9 ε for dipoles under the defaults (the
  record's charge boxes reach 36–86 ε; CH9.1 takes the measure up). The test's closed form gained ∇φ; the normal
  moments refuse a point at the domain's centre.

Deviations from the plan, recorded:
- The oracle's single-term check compares with §3.15's closed form written in the test, not a loop over
  `p2p_dipoles`: independent of `tetraleaf-ref`, which the oracle itself calls.
- Two vectors with dipoles: refused by the library's build (`SettingsError::SourcesWithVectors`, what the test asserts)
  and by both examples' argument checks; no harness error type of its own.
- AVX2 ran eight cases, not five: the `worst` table's five were all real k, so complex k's, imaginary k's largest and
  W1 at kD 500 were added (the rule of a machine-read default asks for the worst of every kind).
- The charges ran beside two FMM3D cases (`run.sh` with `H_SOURCES=charges`), for the comparison, though no case missed
  ε; the M6's FMM3D stage ran at 1 × 4 with FMM3D on 4 threads.

## Pending runs

None.

## Open questions

None.
