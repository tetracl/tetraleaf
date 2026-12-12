# CH9.0a The dipole convention and the reference

Started 2026-12-12 on `tbetcke/h-ch9-0a`. Roadmap: "CH9.0a The dipole convention and the reference"
(CH9.0 split on 2026-12-12 by the plan to H9.G; the Mac lane, item 23). Proposal: §10 CH9.0 (D5's
task, added at the H1 gate), §1.2 (dipoles through C6.4's source-type interface), §2 constraints 1
and 6; CONVENTIONS §3.7 "Dipole sources" (Laplace's), §3.15, §3.10.

## Goal

Fix the Helmholtz family's dipole sources in CONVENTIONS §3.15, with CH2.3b's f64 range statement in
"Precision and range", in one version bump (4 → 5) proposed in the PR, and give `tetraleaf-ref` the
dipole direct sum, P2P and the dipole P2M and P2L that CH9.0b's host FMM is tested against.

## Acceptance (roadmap *Done when*; the §10 row is CH9.0's, split)

CONVENTIONS §3.15's dipole convention, with §3.15 "Precision and range" (the f64 limits of CH2.3b's
record, its wording in #284; moved here from CH7.1), in one version bump proposed in the PR first;
the dipole direct sum and leaf operators in `tetraleaf-ref` against the direct sum and k → 0 against
Laplace's dipoles. *Sign-off:* the convention.

## Read first

- CONVENTIONS §3.7 "Dipole sources" (Laplace: d · ∇_y 1/|x − y|, coefficients d̂ · ∇ of the basis),
  §3.15 (kernel, basis, stored forms, level units, storage, precision and range, verification),
  §3.10 (versions 2–4 as precedent: fixtures regenerated, headers only).
- `docs/helmholtz/tasks/CH2.3b.md` and #284's question 1 (the range text, signed off "Q1 as
  recommended" for CH7.1's bump; the plan to H9.G moved it here).
- `tetraleaf-ref/src/helmholtz/{p2p.rs, leaf.rs}`, Laplace's `tetraleaf-ref/src/{p2p.rs, leaf.rs}`
  (`p2p_dipoles`, `direct_sum_dipoles`, `p2m_dipoles`, `p2l_dipoles`) and `tests/dipoles/`.
- `tools/fixtures/check_3_15.py` (the mpmath check of §3.15) and `tools/fixtures/gen_*.py` (the
  version in the fixture headers).

## Changes

- **CONVENTIONS** (the proposal for sign-off, version 5):
  - §3.15 "Dipole sources" (new subsection after "Radial functions and scaling"): a dipole of moment
    d ∈ ℂ³ at y has φ(x) = d · ∇_y G_k(x, y) = d · (x − y)(1 − ikr) e^{ikr}/(4π r³), the double-layer
    kernel ∂G_k/∂n_y for d = μ n_y; its gradient in x; k → 0 gives §3.7's; FMM3D's −v · ∇_x G (its
    documentation) is the same, CH9.0b checks it. Coefficients M_n^m = Σ d · ∇_ρ [j_n(kρ) Y_n^m(ρ̂)],
    L_n^m = 4π ik Σ d · ∇_ρ [h_n(kρ) Y_n^m(ρ̂)], the stored forms with the exponential, scale and
    damping held constant under ∇ (as for L2P's and M2P's gradients), the evaluation formulas
    unchanged; Yukawa's real form; moments in level units d/r ("Level units"); a moment is never
    conjugated; real k with real moments gives a real multipole (the storage table's real-k row).
  - §3.15 "Precision and range": CH2.3b's statement, as worded in #284.
  - §3.15's introduction (dipoles no longer "added by a later task"), "Storage" (moments for
    charges), "Inputs and outputs" (moments as complex triples, the real flag; the memory layout
    CH9.0b's, as the leaf chunks), "Verification" (the new check 19).
  - §3.10: `CONVENTION_VERSION = 5`, its line. `tetraleaf-math`'s `CONVENTION_VERSION`, the eight
    fixtures' headers (by their generators, `convention_version` only), `crosscheck_scipy.py`'s
    docstring and any other "version 4" in code.
- **`tools/fixtures/check_3_15.py`**: check 19, the dipole items in mpmath at 40 digits (the kernel
  against a numerical derivative in y, its gradient in x, k → 0 against §3.7; the dipole P2M → M2P
  and P2L → L2P in stored form against the dipole direct sum, every exponent non-positive; real k and
  real moments give a real multipole; Yukawa's M^Y and L^Y real for real moments). Optional check
  names on the command line, so that one check runs alone.
- **`tetraleaf-ref`** (`helmholtz`), new public items, nothing existing changed:
  - `p2p::{p2p_dipoles, direct_sum_dipoles}` (complex k, moments `[Complex<T>; 3]`) and
    `p2p::{p2p_dipoles_yukawa, direct_sum_dipoles_yukawa}` (κ, real moments), as the charge pairs.
  - `leaf::{p2m_dipoles, p2l_dipoles}` (complex) and `leaf::{p2m_dipoles_yukawa, p2l_dipoles_yukawa}`
    (real), the moments in the units of the points (the reference works in them); M2P and L2P
    unchanged. A new private helper for the basis gradients; `evaluate` (L2P/M2P) untouched, so
    every existing output keeps its bits.
  - Crate `CLAUDE.md`: one paragraph (CH9.0a's items, where tested).
- No other crate's code; no dependency; no `tetraleaf-plan` interface.

## Tests that prove it

New test modules `tests/helmholtz/dipoles_p2p.rs` and `tests/helmholtz/dipoles_leaf.rs` (in the
existing `helmholtz` test executable; each a few seconds), plus panics in `panics.rs`:

1. **Direct sum against central differences** of the charge `direct_sum` in the source position
   (d · ∇_y φ̃ by a fourth-order stencil, h = 10⁻⁴, targets at least 0.1 from the sources), real,
   complex, weakly damped and imaginary k, |k| up to 30, complex moments; the gradient against the
   same stencil applied to the charge gradient (the mixed partials commute). Per target relative to the term magnitudes Σ |d||1 − ikr||e^{ikr}|/r²; ≤ 1e-9
   (the stencil's truncation and cancellation).
2. **P2P against the direct sum**: relative ℓ2 ≤ 1e-13 (summation order only).
3. **k = 0 against Laplace's** `p2p_dipoles`/`direct_sum_dipoles` with real moments: the real part
   bit for bit (the same operations, as for charges), the imaginary part exactly zero.
4. **Yukawa two ways**: `p2p_dipoles` at k = iκ with real moments against `p2p_dipoles_yukawa`, bit
   for bit from zeroed outputs (as `yukawa.rs` does for charges); the direct sums the same.
5. **Coincident pairs** skipped (targets = sources), finite output.
6. **Leaf series** P2M_dipoles → M2P and P2L_dipoles → L2P against `direct_sum_dipoles`, potential and
   gradient, the four kinds of k at |k| a = 0.5, 5, 30 (and strong damping at 100), complex moments,
   sources in the box with its corners and centre (P2M) and at 2.5 a (P2L): converged (≤ 1e-12
   relative ℓ2 at p₀), truncated above 1e-7 at pₜ, and falling (as `leaf_series.rs`).
7. **Coefficients against central differences of the charge P2M and P2L** in the source position
   (the independent path for the derivative code, the centre and corners included): relative to the
   coefficients' ℓ2 norm, ≤ 1e-8.
8. **Real k, real moments**: `p2m_dipoles`'s imaginary plane exactly zero.
9. **Yukawa two ways**: `p2m_dipoles_yukawa`/`p2l_dipoles_yukawa` against the complex operators at
   k = iκ through M̂^Y = i⁻ⁿ M̂, L̂^Y = iⁿ L̂, bit for bit, and their M2P/L2P series
   against `direct_sum_dipoles_yukawa`.
10. **k → 0 against Laplace's dipole coefficients** (`leaf::p2m_dipoles`, `leaf::p2l_dipoles`) under
   the diagonal map of proposal §3.4 (`leaf_limit.rs`'s map, shared), at |k| a = 10⁻², 10⁻⁴, 10⁻⁶,
   per degree relative to the mapped per-source magnitudes, undamped (e^β M̂, e^{−β} L̂): within the
   second-order bounds 0.55 (|k| a)² (P2M, n ≥ 1) and 1.1 (|k| ρ_max)² (P2L), each plus 1e-13, on every
   path, Yukawa included, so falling with |k|²; P2M's degree 0 (no Laplace counterpart) within
   Y₀⁰ |k|² a Σ|dⱼ| / 2 (the bounds derived in `dipoles_leaf.rs`'s module documentation).
11. **The translations apply unchanged**: P2M_dipoles → `rcr::m2m` → `rcr::m2l` → `rcr::l2l` → L2P
   against `direct_sum_dipoles` on one octree-like geometry per kind of k, within the charge chain's
   tolerance (`translation_series.rs`).
12. **Panics**: length mismatches, a P2L dipole at the centre, the Yukawa forms on a non-Yukawa level.

`check_3_15.py` check 19 (mpmath, 40 digits) is the convention's own check.

## Checks

`cargo fmt --all`; `cargo clippy -p tetraleaf-ref --all-targets -- -D warnings`; `cargo test -p
tetraleaf-ref` (plus `-p tetraleaf-math` for the version test and the fixtures' headers);
`RUSTDOCFLAGS="-D warnings" cargo doc --no-deps -p tetraleaf-ref`; `uv run
tools/fixtures/check_3_15.py dipoles` (and the full script once); each generator's `--check` where it
has one after the header change; `/verify` (Mac lane: the workspace checks on the Mac, no timed
run). Laplace: no code on its paths; the version bump rebuilds cached tables, as at versions 2–4.

## Machine runs

None (no timing, no FMM; CH9.0b runs the FMM).

## Constraints and risks

- Constraint 1: no Laplace code changes; `tetraleaf-ref`'s Laplace items untouched. The bump changes
  the fixtures' headers and invalidates the on-disk table cache (rebuilt), as every bump has.
- Constraint 6: every new operator against the direct sum, central differences of the trusted charge
  operators, Laplace's dipoles at k → 0 and mpmath.
- Risk: the convention is the user's sign-off; the PR is a draft until it is given, and CH9.0b
  builds on it.

## Pending runs

None: no machine run (the checks of the progress entry, all on the M6).

## Open questions

#338's questions, signed off 2026-12-12 (the user: "Q1-2 as recommended"):
1. The dipole convention of §3.15 as written (complex moments d ∈ ℂ³, φ = d · ∇_y G_k, FMM3D's sign): as
   recommended.
2. "Precision and range": CH2.3b's text as worded in #284, with this bump: as recommended.
