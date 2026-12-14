# CH7.3c The device dipole terms of P2M and P2L

Started 2026-12-14 on `tbetcke/h-ch7-3c`. Roadmap: CH7.3 (split on 2026-12-14 into CH7.3a–d), CH7.3c. Proposal: §10
CH7.3; §2 (constraints 1, 2, 4, 6, 8), §6.5 ("Leaf operators", "Precision"); CONVENTIONS §3.13 ("Source chunks",
"Device kernels"), §3.15 ("Dipole sources", "Radial functions and scaling", "Storage").

## Goal

The dipole terms of P2M and P2L on the device, for the three paths of the Helmholtz family: the stored multipole of a
box's own leaf's dipoles and the stored local of a box's X-list leaves' dipoles, each entry's charges before its
moments, within a contract against `tetraleaf_ref::helmholtz::leaf::{p2m_dipoles, p2l_dipoles}` and their Yukawa forms,
the operators the host itself runs (`Densities::p2m_dipoles`, `HelmholtzOperator::p2l`).

## Acceptance (proposal §10, verbatim)

CH7.3: "against the host operators within error". CH7.3c's part, from the roadmap: "against
`tetraleaf_ref::helmholtz::leaf::{p2m_dipoles, p2l_dipoles}` and their Yukawa forms within a contract stated in its
plan, each entry's charges before its moments, on the CPU runtime and CUDA."

**The contract (stated before the runs).** The host runs the reference for the dipole terms (no batched kernel), so
the contract is of CH7.3a's and CH7.3b's form: the reference's operations, the recurrences' growth, and the condition of
ρ through the radial function and its derivative. A dipole's coefficient is d · ∇̂(fₙ Yₙᵐ) = (d · ρ̂) k̂ fₙ′ Yₙᵐ +
tₙ ((d · θ̂) ∂θ Yₙᵐ + (d · φ̂) (1/sin θ) ∂φ Yₙᵐ), tₙ = fₙ/ρ: the transpose of L2P's (and M2P's) gradient per target,
whose contracts at C = 10 held at 1.65 (CH7.3a) and 1.05 (CH7.3b). So the bound per coefficient takes the gradient
component's form, the multipole's sum Sₙ replaced by the moment's size and the N points' summation added, with
wₙ = √((2n + 1)/(4π)), xⱼ = k̂ρⱼ, Dⱼ = |dⱼ,x| + |dⱼ,y| + |dⱼ,z| (the moduli of the complex components) and C = 10:

- **Dipole P2M**, per coefficient (n, m), the N points of the box's leaf, fₙ = ĵₙ, eⱼ = e^{Im(k̂)ρⱼ − β}:

  ```text
  C u wₙ Σⱼ Dⱼ eⱼ (|k̂| (((n + 1)² + N + 2) |fₙ′(xⱼ)| + |xⱼ| |fₙ(xⱼ)| + |xⱼ| |fₙ′(xⱼ)|)
                   + ((n + 1)³ + n(n + 1) + N + |xⱼ|) tₙⱼ)
  ```

  with tₙⱼ = |fₙ(xⱼ)|/ρⱼ, and at ρⱼ = 0 the reference's limit |k̂|/(3s) for n = 1 and 0 otherwise.
- **Dipole P2L**, per coefficient, over the N points of every X-list entry of the row, fₙ = ĥₙ,
  eⱼ = e^{β − Im(k̂)ρⱼ}, in the leaf's units, the moments times r̂(t|s) (exact, as the host passes them): the same form
  times |4π k̂|, with Dⱼ of the moments times r̂.
- **Yukawa:** the same forms with îₙ (P2M), k̂ₙ (P2L), κ̂ and 4πκ̂.
- **Charges and dipoles in one call:** per coefficient the charges' contract (CH7.3a's P2M, CH7.3b's P2L) plus the
  dipoles', against the reference's charge operator then its dipole operator into the same expansion.

**How the pass is read:** every coefficient of every row (the modulus over both planes, or Yukawa's real difference),
over every case below, within its bound at C = 10, on both backends, from zero outputs; the worst ratio reported per
operator and source kind. The identities below hold bit for bit; on the AArch64 CPU runtime a comparison across kernels
(another source kind, another layout) may differ within `SPLIT_ULPS` (`fma_may_split`, CH7.5f), the same launch repeated
bit for bit.

## Read first

- `tetraleaf_ref::helmholtz::leaf::{p2m_dipoles, p2l_dipoles, p2m_dipoles_yukawa, p2l_dipoles_yukawa}` (`form_gradient`,
  `Polar::cartesian`, the centre's limit).
- `tetraleaf_exec::helmholtz::Densities::{moment_index, p2m_dipoles}` (the source chunk: 3n coordinates, then the c n
  charges when present, then per point 3c moment values, part fastest; one vector), `HelmholtzOperator::{p2m, p2l,
  p2l_yukawa}` (charges' terms, then the dipoles'; the moments times r̂ in P2L).
- `tetraleaf-kernels/src/helmholtz_leaf.rs`: P2M's and P2L's staging and coefficient owners (CH7.3a, CH7.3b), L2P's
  derivative columns Uₙᵐ and ∂θ Q̄ₙᵐ (order 0 from Q̄ₙ¹); `src/helmholtz_p2p.rs`'s `source_kind` (the same chunk, the
  one-vector assertion); `src/leaf.rs`'s Laplace dipole flags (`with_dipoles`, charges before moments per entry).

## Changes

`tetraleaf-kernels` only: CH7.3a's module, its tests, its `CLAUDE.md` rule. No Laplace kernel changes.

- `HelmholtzP2mInputs::source_kind` and `HelmholtzP2lInputs::source_kind` (`SourceKind`, as `HelmholtzP2pInputs`'): the
  store holds 3 + (charges: w) + (dipoles: 3w) values per point, w the charge columns; dipoles carry one vector on the
  complex path (asserted, as the P2P's); Yukawa's w columns each their own moments (column v's component a at
  3w j + w a + v after the charges).
- The P2M and P2L kernels take comptime `charges` and `dipoles` flags; the charge pass's operations are unchanged. Per
  entry, the charge pass's tiles and then a dipole pass's tiles:
  - **Staging** (one unit per point): ρ, the directions, the radial values and derivatives (ĵ/î, or ĥ/k̂ with their
    derivatives), the point's weight W (e, or 4π ik̂ e with the moments times r̂), the projections d_r = d · ρ̂,
    d_θ = d · θ̂, d_φ = d · φ̂ (complex), and per degree Aₙ = (W k̂ d_r) fₙ′, Bₙ = (W d_θ) tₙ and Cₙ = (W d_φ) tₙ
    (tₙ = fₙ (1/ρ), P2M's centre limit k̂/(3s) at n = 1), with the diagonal Q̄ₘᵐ, cos mφ, sin mφ and cos θ as before.
  - **Owners** (orders m ≡ u mod U, the tile's points in order): the column Q̄ₙᵐ and the derivative columns Uₙᵐ,
    ∂θ Q̄ₙᵐ = n cos θ Uₙᵐ − cₙₘ Uₙ₋₁ᵐ as L2P's (order 0: ∂θ Q̄ₙ⁰ = −√(n(n + 1)/2) Q̄ₙ¹, the owner running order 1's
    column alongside), adding Aₙ Q̄ cos mφ + Bₙ ∂θQ̄ cos mφ − Cₙ m U sin mφ into (n, m) and
    Aₙ Q̄ sin mφ + Bₙ ∂θQ̄ sin mφ + Cₙ m U cos mφ into (n, −m).
  - Shared helpers (`#[cube]`) for the staging and the owner's column, used by both kernels.
  - Shared memory per staged point: 5 cap + 1 values for charges, 9 cap + 1 with dipoles (A, B, C complex, the diagonal,
    the phases); `check_layout` takes the source kind, and `default_layout_for(info, p, source_kind)` fits the tile to it
    (`default_layout` is its charges' case, unchanged).
- `CLAUDE.md` of `tetraleaf-kernels`: the rule extended by one sentence.

Not here: the order of operations is not the reference's (`Polar::cartesian` then the dot product per slot); the
projections are formed once per point. The contract, not bits, is the measure (as CH7.3a's).

## Tests that prove it

A new file `tetraleaf-kernels/tests/kernels/leaf/helmholtz/dipoles.rs` (under CH7.3a's module, beside CH7.3b's
`far.rs`), each test on the CPU runtime and on CUDA (`#[ignore]`d, on locust), in f64:

1. **Dipole P2M against the reference**, per coefficient within the contract: every path of CH7.3a's `paths(1)` (real
   k̂ 10⁻⁶ to 100 with real moments of one and two planes and complex moments, complex k̂ to Im 100, Yukawa κ̂ to 250 and
   two columns), p = 0, 1, 8, 20, 30, 45 and 62, leaves of 0, 1, 9 and 17 points (the centre, the corners, the z-axis
   and next to the pole among them), sources `Dipoles` and `ChargesAndDipoles`.
2. **Dipole P2L against the reference**, per coefficient within the contract: CH7.3b's X lists from integer coordinates
   (target boxes on levels 2, 9 and 16, entries spread over every direction, leaves of 9, 0, 30 and 1 points), the same
   paths and degrees, both source kinds.
3. **Large degrees**: p = 120, 245 and 300 (k̂ = 62, 125 and 150), P2M and P2L, both source kinds, within the contract.
4. **Identities, bit for bit**:
   - **the order**: a `ChargesAndDipoles` call against, entry position by entry position, the `Charges` launch of the
     rows' k-th entries and then the `Dipoles` launch of the same (the host's order per entry), from one store each;
   - Yukawa's two columns each the one-column launch on its column;
   - a call split at every row, and repeated launches;
   - at stride q > p the first degrees the stride-p launch's, the rest untouched;
   - the layouts (CPU runtime 1 and 4 units, CUDA 1, 7 and 32), and adding into initial values (the output from zero
     plus them, within 2 (N + 1) u per value as CH7.3a's).
5. **Edges and refusals**: rows without entries and leaves without points add nothing, an empty call launches nothing;
   dipoles with three vectors and a short store panic; f32, `LeafLayout::Cpu`, p = 511 and a tile whose 9 cap + 1 values
   exceed the device's shared memory refused.

CH7.3a's and CH7.3b's tests keep their cases with `source_kind: Charges` (their bits unchanged: the charge pass's code
is the same, compiled under `charges = true, dipoles = false`).

## Checks

`/verify` for a `tetraleaf-kernels` change:
- **The M6:** fmt; Clippy with `cpu` and with `cpu,metal`; `cargo check` with `cuda` of `tetraleaf-kernels` and
  `tetraleaf-exec`; docs with `-D warnings`; the Helmholtz leaf tests with `cpu` in release.
- **locust:** the leaf tests on `cuda` and on `cpu`, each with its own compile log; the kernels with `cpu,cuda` and the
  ignored tests; Clippy of `tetraleaf-kernels`, `tetraleaf-exec` and the workspace; docs; `cargo test --workspace` at
  opt-level 1.

## Machine runs

locust (correctness only): the runs above. The first-run compile time per dipole variant is stated, not gated.

## Constraints and risks

- **Constraint 1:** no Laplace path changes; the Helmholtz module only (`SourceKind` is read, not changed).
- **Constraint 4:** split planes. **Constraint 6:** the reference is the oracle. **Constraint 8:** f64 on CUDA and the
  CPU runtime only.
- **Risk:** shared memory at capacity 512 with dipoles: 9 · 512 + 1 values (36.9 KB) per point, so CUDA's tile shrinks
  to 6 points (232 KB); the default layout fits it.
- **Risk:** the dipole kernels are larger variants (more registers, longer compiles); the compile time is stated.

## Pending runs

None yet.

## Open questions

None.
