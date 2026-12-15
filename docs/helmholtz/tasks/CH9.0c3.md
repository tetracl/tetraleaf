# CH9.0c3 A batched host dipole P2M and P2L

Started 2026-12-15 on `tbetcke/h-ch9-0c3`, the user's `/next-task CH9.0c3`. Off the priority list (CH9.0c2b's question 2,
signed off on #365: "1-3 as recommended"). Roadmap: "the dipole terms of P2M and P2L by a batched kernel of
`tetraleaf_tables::helmholtz::leaf` (the charges' `LeafP2m` the pattern) in place of the reference per source point, which
costs 8–11× a charge's P2M (CH9.0c2b's report §2). *Done when:* the kernel within a derived contract of the reference, the
FMM's dipole errors within 1.01× the reference's, the dipoles' P2M (and P2L) ratios and `DipolePrices` remeasured, the
time on locust and Kathleen. *Needs:* CH9.0c2b." Proposal: §10 CH9.0 (dipoles); §2; §5.8 (the leaf operators);
CONVENTIONS §3.15 "Dipole sources".

## Goal

The dipole terms of a leaf's P2M (and of a P2L) by one batched call over the leaf's points, sixteen lanes at a time, in
place of one reference call per source point, with the reference kept as the trusted path (`reference_leaves`).

## Acceptance (the roadmap's *Done when*)

1. The kernel within a derived contract of `tetraleaf_ref::helmholtz::leaf::{p2m_dipoles, p2l_dipoles}` and their Yukawa
   forms.
2. The FMM's dipole errors within 1.01× the reference's (the per-point reference leaves of the same settings).
3. The dipoles' P2M (and P2L) ratios and `DipolePrices` remeasured.
4. The time on locust and Kathleen.

## Read first

- `tetraleaf-tables/src/helmholtz/leaf.rs`: `LeafP2m` (its batch steps, `dot`, the Yukawa flush), `LeafL2p`'s
  gradients (`derivative_columns`, `LeafDirections`, the centre's limit).
- `tetraleaf-math/src/orthonormal/leaf.rs` (`derivative_columns`: Q̄, ∂θ Q̄, U = Q̄/sin θ); `radial.rs` (`hankel_h`,
  `modified_i`, `modified_k` with derivatives, `bessel_j_real_derivatives`).
- `tetraleaf-ref/src/helmholtz/leaf.rs`: `p2m_dipoles`, `p2l_dipoles`, the `_yukawa` forms, `form_gradient`, `Polar::of`.
- `tetraleaf-exec/src/helmholtz/densities.rs` (`p2m_dipoles`, `p2m_kernel`), `operator.rs` (`p2m`, `p2l`,
  `p2l_yukawa`, `leaves_batched`).
- CH9.0c2b's report §2 and `tools/helmholtz/ch9-0c2b-runs.sh`, `ch9-0c2b-tables.py`.

## Changes

- **tetraleaf-tables** `helmholtz::leaf`: `LeafDipoles<T>` with `p2m` and `p2l`, `DipoleScratch<T>`, `LeafMoments`
  (the moments of one vector, real or complex, point-major). The coefficient of a dipole at ρ is
  w d · ∇̂(fₙ Yₙᵐ)(ρ), which with d_r = d · ρ̂, d_θ = d · θ̂, d_φ = d · φ̂ is
  w (k fₙ′ d_r Yₙᵐ + tₙ d_θ ∂θ Yₙᵐ + tₙ d_φ (1/sin θ) ∂φ Yₙᵐ), tₙ = fₙ/ρ (the centre's limit for n = 1). Per batch:
  ρ, the directions (`LeafDirections`), fₙ and fₙ′ (ĵ for P2M, ĥ for P2L, î and k̂ on Yukawa), the factor w per lane
  (P2M e^{Im(k)ρ − β}; P2L 4πik e^{β − Im(k)ρ}; Yukawa e^{κρ − β}, 4πκ e^{β − κρ}), per degree the three weights
  aₙ = w k fₙ′ d_r, bₙ = w tₙ d_θ, cₙ = w tₙ d_φ, then per order m from `derivative_columns`
  M̂ₙᵐ += Σⱼ (aₙ Q̄ cos mφ + bₙ ∂θQ̄ cos mφ − cₙ m U sin mφ), M̂ₙ⁻ᵐ += Σⱼ (aₙ Q̄ sin mφ + bₙ ∂θQ̄ sin mφ + cₙ m U cos mφ), the
  lanes summed pairwise as `LeafP2m`'s. One plane for real k with real moments (P2M) and for Yukawa with real moments;
  otherwise two (Yukawa's: the columns of Re d and Im d). Padded lanes carry zero moments at the centre (finite).
- **tetraleaf-exec**: under `leaves_batched()` `Densities::p2m_dipoles_kernel` and the operator's P2L call the kernel; the
  reference per point stays with `reference_leaves` and `P2pChoice::Reference`. P2M and P2L keep adding the charges'
  terms first. Scratch at construction.
- **DipolePrices**: the measured P2M (and P2L where counted) constants replaced by this task's ratios; `Measured` stays
  opt-in (the default `Charges` unchanged).
- **tools**: `ch9-0c2b-runs.sh` gains a stage `kernel` (A = this branch's `helmholtz_accuracy`, B = `REFERENCE`, `main`'s
  at the merge base, dipoles, the defaults); `ch9-0c2b-tables.py` a command `kernel`.
- Conventions: none. Dependencies: none. Laplace: untouched (`helmholtz::leaf` and `helmholtz` of tetraleaf-exec are not
  Laplace's paths).

## Tests that prove it

- `tetraleaf-tables/tests/helmholtz/leaf_dipoles.rs` (new), against the reference's dipole operators, f64 and f32:
  - P2M within C u wₙ Σⱼ eⱼ |dⱼ| (|k| (((n + 1)² + N + 3) |fₙ′| + |xⱼ| |fₙ|) + ((n + 1)³ + n(n + 1) + N) tⱼₙ) per
    coefficient (wₙ = √((2n + 1)/(4π)), x = kρ, tⱼₙ = |fₙ(xⱼ)|/ρⱼ or its centre limit; L2P's gradient contract with N
    for the sum over points; P2L with |4πk| e^{β − Im(k)ρ}), C = 10, for p ∈ {0, 1, 2, 5, 8, 17, 26, 45}, the charges'
    KS (|k| a from 10⁻⁶ to 16, Im k to 2), N ∈ {1, 5, 16, 17, 40, 200} with the centre, poles and corners; Yukawa κa to
    the charges' range; P2L sources at 1.5–3 a.
  - Bit identities: real moments are complex moments with Im d = 0's real plane (real k, P2M); Yukawa's complex moments'
    planes are the real kernel on Re d and Im d; accumulation (+=); a leaf's bits independent of the scratch.
- `tetraleaf-exec`:
  - `helmholtz_common/dipoles.rs`' new `check_dipole_leaves` (run by `helmholtz_fmm.rs` at 1, 2, 4 ranks): dipoles and
    charges-and-dipoles on the scenarios of `check_dipole_kernels` (real and complex k, Yukawa, real and complex
    moments): the batched leaves' errors against the direct sum (samples, φ and ∇φ, relative L2) at most 1.01× the
    `reference_leaves` run's; `leaves_batched()` true by default; the one-rank bits (the existing `check_one_rank`).
  - Charges alone keep their bits (`check_dipole_kernels`' `Isa::Scalar` + `reference_leaves` against `Reference` stays,
    and `SourceType::Charges` runs no dipole code).

## Checks

`cargo fmt`; Clippy of tetraleaf-tables and tetraleaf-exec (all targets); `cargo test -p tetraleaf-tables`; tetraleaf-exec's
`--test helmholtz` and lib tests; the Helmholtz FMM's MPI executables at 1, 2 and 4 ranks (`run-mpi-tests.sh`, opt-level
1) on the M6; workspace Clippy on the M6; `/verify`'s workspace tests through CI (Mac lane: the M6 keeps the touched
crates' checks).

## Machine runs

- Kathleen (one job, 40 × 1, `--exclude` the slow nodes): `ch9-0c2b-runs.sh ratios` (AVX-512, and AVX2 by
  `EXTRA='--p2p avx2'`) on this branch's binary, and `kernel` on AVX-512 against `main`'s binary built in its own tree.
- locust (72 × 1, `GATE=1`, after checking the locust lane's use): the same `ratios` and `kernel` on NEON.

**The reading, fixed before the runs.**
- *The kernel* (a default path changes: the dipoles' P2M under batched leaves) is kept if, on every class and case, the
  dipoles' P2M seconds (the work table, summed over levels, the median of three launches) of A are below B's, and every
  A run's errors (samples, φ and ∇φ) are at most 1.01× B's. Else the PR asks.
- *The constants*: CH9.0c2b's reading (levels with ≥ 10⁴ units, the medians per class and kind of k; spread flagged at
  25 %); P2L's only where a level reaches 10⁴ units, else it stays the P2P's.
- *Calibrations re-opened*: `DipolePrices` (remeasured here); `HelmholtzCosts` and the near rules' constants were fitted
  with charges and stay; CH9.0c2b's A/B (no class adopted the measured prices) is not rerun: the P2M ratio enters only
  under `Measured`, opt-in.

## Constraints and risks

- Constraint 1 (Laplace): untouched. Constraint 2 (determinism): a leaf's multipole depends on its points and moments in
  order alone; the lanes summed in a fixed order. Constraint 9: nothing reads the class.
- The derivatives of the harmonics near the poles (U = Q̄/sin θ is formed by its recurrence, finite at θ = 0) and the
  centre (θ = 0, φ = 0 as the reference's `Polar::of`); padded lanes must stay finite (their zero moments must not meet a
  NaN).
- f32: the flushes of `bessel_j_real_derivatives` and the Yukawa routines as `LeafP2m`'s.

## Pending runs

None yet.

## Open questions

None yet.
