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
    the phases; 7 cap + 5 as built, "Deviations" below); `check_layout` takes the source kind, and `default_layout_for(info, p, source_kind)` fits the tile to it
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
   dipoles with three vectors and a short store panic; f32, `LeafLayout::Cpu`, p = 511 and a tile whose dipoles' values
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
  to 6 points (232 KB); the default layout fits it. (It bit on CI's CPU runtime: "Deviations".)
- **Risk:** the dipole kernels are larger variants (more registers, longer compiles); the compile time is stated.

## Results

Worst error over every case as a ratio to the contract, times C (the contract allows 10), on the final kernel a8cf4f47
(the same ratios as on 09f03a19 before the restaging, "Deviations").
The cases: P2M's leaves of 0, 1, 9 and 17 points (the centre, the corners, the z-axis and next to the pole among them),
P2L's target boxes on levels 2, 9 and 16 with the X entries spread over every direction; real k̂ from 10⁻⁶ to 100 (real
moments into one and two planes, complex moments), complex k̂ up to Im k̂ = 100, Yukawa κ̂ up to 250 and two columns at
κ̂ = 30, all in the points' units; p up to 62.

| Operator, sources | CPU runtime (M6, Grace) | CUDA (H100) |
| --- | --- | --- |
| P2M, dipoles | 0.619 | 0.619 |
| P2M, charges and dipoles | 0.620 | 0.620 |
| P2L, dipoles | 0.559 | 0.559 |
| P2L, charges and dipoles | 0.559 | 0.559 |
| P2M, p = 120, 245, 300: dipoles; with charges | 0.157; 0.280 | 0.154; 0.272 |
| P2L, p = 120, 245, 300: dipoles; with charges | 0.175; 0.243 | 0.175; 0.243 |

**Identities.** On CUDA bit for bit: the order (a call with charges and dipoles equals, entry position by entry position,
the charges' launch and then the moments' launch, P2L's rows of up to three entries), Yukawa's two columns each the
one-column launch, repeats, splits at every row, the stride (q = p + 3), the layouts (the default, 7 units with a tile
of 3, one unit), adding into initial values within 2 (N + 1) u. On the AArch64 CPU runtime the comparisons across
kernels (the order's launches, the layouts) hold within `SPLIT_ULPS` (`fma_may_split`), the rest bit for bit.

**Refusals.** f32, `LeafLayout::Cpu` and p = 511 refused; dipoles with three vectors and a store of charges read as one
with dipoles panic with their messages (P2M and P2L); the largest tile of charges at capacity 512 is refused with dipoles
and runs with charges (tile 11 on CUDA, 3 on Grace, 4 on the M6).

**First-run compile time per dipole variant** (the variants of the dipole tests that CH7.3a's and CH7.3b's tests do not
compile, among them one charge variant each at capacity 512 with the refusal's tile; `CUBECL_DEBUG_LOG`, one backend
per log, locust, tree a8cf4f47):

| Backend | P2M | P2L |
| --- | --- | --- |
| CUDA | 67 variants, 0.21–0.91 s | 47 variants, 0.22–0.87 s |
| CPU runtime (Grace) | 38 variants, 0.08–0.20 s | 31 variants, 0.10–0.19 s |

The five dipole tests take 7.5 s on the M6's CPU runtime and 12.4 s on Grace's (release), 51 s on CUDA.

## Deviations

- **The staged values per point: 7 cap + 5, not 9 cap + 1.** The PR's first CI run failed `dipole_large_degrees` on
  the CPU runtime: CI's runner (AMD EPYC 9V74) has a 32 kB L1 data cache, the CPU runtime's shared memory, and one staged
  point at capacity 512 needed 36,872 B, so p = 300 was refused (correctly, `UnsupportedLayout`); charges need 20,488 B
  there. The kernels now stage tₙ per degree and the point's W d_θ and W d_φ, and each owner forms Bₙ = (W d_θ) tₙ and
  Cₙ = (W d_φ) tₙ by the same products the staging formed: 7 cap + 5 values, 28,712 B at capacity 512. Every ratio and
  identity is unchanged (the M6, Grace, the H100).

## Runs

- **The M6** (correctness only): fmt; Clippy of `tetraleaf-kernels` without features, with `cpu` and with `cpu,metal`;
  `cargo check` with `cuda` of `tetraleaf-kernels` and `tetraleaf-exec`; docs with `-D warnings` with and without `cpu`;
  `cargo test -p tetraleaf-kernels` (no features); the Helmholtz leaf tests with `cpu` in release, 16 of 16 (CH7.3a's
  and CH7.3b's 11 unchanged, the 5 dipole tests), and the dipole tests after every change. A mutation (the sign of the
  (n, m) azimuthal term) fails `dipole_p2m_against_the_reference`.
- **locust**, tree d3909ebd (logs `/data/ucahtbe/logs/ch7-3c/`, `run.sh`; the GPU idle, load 1.8):
  - the dipole tests and the other Helmholtz leaf tests on `cuda` and on `cpu`, each with its own compile log: 5 and 11
    of each;
  - `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored`: 265 passed;
  - Clippy of `tetraleaf-kernels` and `tetraleaf-exec` with `cpu,cuda`, of the workspace; docs (`-D warnings`);
  - `cargo test --workspace` at opt-level 1 (`target/opt1`): 1715 passed, 0 failed.
- **locust**, tree 09f03a19 (`final/`): the dipole tests on `cuda` and on `cpu`, 5 of 5 each; Clippy of
  `tetraleaf-kernels` with `cpu,cuda`.
- **CI**, the PR's first run: `run-tests-kernels (CPU runtime)` failed `dipole_large_degrees` ("Deviations"); every other
  job green.
- **The M6 and locust**, final kernel a8cf4f47 (`final2/`): on the M6 Clippy with `cpu,metal`, the `cuda` check, docs and
  the Helmholtz leaf tests (16 of 16); on locust the Helmholtz leaf tests on `cuda` and on `cpu`, 16 of 16 each, and
  Clippy of `tetraleaf-kernels` with `cpu,cuda`.

## Self-review (subagent, 2026-12-14)

- **Blocking:** none in the code; the runs it asked for are the ones above.
- **Should-fix, taken:** the shared-memory refusal at capacity 512, where it runs on the CPU runtime too (it was skipped
  at capacity 64 on machines with a small L1d), with the charges' run of the same layout; the panic tests matching their
  messages, and P2L's short store.
- **Nits, taken:** Yukawa's two columns against the reference; the large degrees per source kind; the SAFETY sentence on
  the one-value arrays without dipoles. **Not taken:** the dipole-only variants still compile the charge loop (skipped at
  run time, `k0 = n_s`); a comptime block around it would re-indent the charge pass for a compile-time gain only.

## Pending runs

None.

## Open questions

None.
