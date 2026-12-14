# CH7.3b The device P2L and M2P kernels

Started 2026-12-14 on `tbetcke/h-ch7-3b`. Roadmap: CH7.3 (split on 2026-12-14 into CH7.3a–d), CH7.3b. Proposal: §10
CH7.3; §2 (constraints 1, 2, 4, 6, 8), §3.1, §6.5 ("Leaf operators", "Precision"); CONVENTIONS §3.13 ("Relative
frames", "Device kernels"), §3.15 ("Radial functions and scaling", "Storage", "Where the factors go").

## Goal

The local of a box from the points of its X list (P2L) and the potential and gradient of the multipoles of a leaf's W
list at its targets (M2P) on the device, for the three paths of the Helmholtz family, within a contract against
`tetraleaf_ref::helmholtz::leaf`, the operators the host itself runs.

## Acceptance (proposal §10, verbatim)

CH7.3: "against the host operators within error". CH7.3b's part, from the roadmap: P2L and M2P against
`tetraleaf_ref::helmholtz::leaf::{p2l, m2p}` and their Yukawa forms within a contract stated here, the identities bit
for bit, on the CPU runtime and CUDA.

**The contract (stated before the runs).** The host runs the reference for P2L and M2P, so it has no batched kernel
and no contract to restate. The contract below has the form of CH7.3a's: the reference's operations, the recurrences'
(n + 1)² u, and the condition of r (computed as `sqrt` here, `hypot` in the reference) through the radial function and
the exponential factor. Both operators use x = k̂ρ (or k̂|v|) and wₙ = √((2n + 1)/(4π)), with C = 10.

- **P2L**, per coefficient, for N points with weights Qⱼ = |4π k̂| |qⱼ| r̂ eⱼ, where eⱼ = e^{β − Im(k̂)ρⱼ}:

  ```text
  C u wₙ Σⱼ Qⱼ (((n + 1)² + N) |ĥₙ(xⱼ)| + |xⱼ| (|ĥₙ′(xⱼ)| + |ĥₙ(xⱼ)|))
  ```

- **M2P**, per target, where e = e^{β − Im(k̂)r}, Sₙ = Σₘ |M̂ₙᵐ| and tₙ = |ĥₙ|/r:
  - the potential:

    ```text
    C u |4π k̂| e Σₙ wₙ Sₙ (((n + 1)² + 2n + 1) |ĥₙ| + |x| (|ĥₙ′| + |ĥₙ|))
    ```

  - each gradient component:

    ```text
    C u |4π k̂| e Σₙ wₙ Sₙ (|k̂| (((n + 1)² + 2n + 3) |ĥₙ′| + |x| |ĥₙ| + |x| |ĥₙ′|) + ((n + 1)³ + n(n + 1) + |x|) tₙ)
    ```

- **Yukawa:** the same forms with k̂ₙ and κ̂.

**How the pass is read:** every coefficient (P2L) and every part of every target's potential and gradient component
(M2P), over every case below, within its bound at C = 10, on both backends, from zero outputs. The worst ratio is
reported per operator. The order, vector, split, stride and layout identities hold bit for bit; on the CPU runtime a
comparison across kernels may differ under `fma_may_split` (CH7.3a).

## Read first

- `tetraleaf_ref::helmholtz::leaf::{p2l, m2p, p2l_yukawa, m2p_yukawa}` (`four_pi_ik`, `Polar`, `evaluate`);
  `tetraleaf_math::radial::{hankel_h, modified_k}`.
- `HelmholtzOperator::{p2l, m2p}` and their Yukawa forms:
  - **P2L** works in the source leaf's units at (ĉ(t|s), r̂(t|s)), with k̂ of the leaf's level, the charges times r̂, and
    p, q of the target's level.
  - **M2P** works in the target leaf's units at (ĉ(s|t), r̂(s|t)), with k̂ of the leaf's level, p and q of the box's level,
    and a real multipole widened to two planes.
- `tetraleaf-kernels/src/helmholtz_leaf.rs` (CH7.3a's routines and layouts), `src/frame.rs` (exact frames),
  `src/leaf.rs` (Laplace's P2L and M2P views: `BoxCoordinates`, `LeafCoordinates`).
- `tetraleaf_plan::operator::{P2l, M2p}`: P2L's rows are the boxes of the level's local window, its entries the X list
  (leaves on the level above); M2P's rows are leaves, its entries the W list (boxes on the level below).

## Changes

`tetraleaf-kernels` only: CH7.3a's module, its tests, its `CLAUDE.md` rule. No Laplace kernel changes.

- `src/helmholtz_leaf.rs`:
  - the routines ĥₙ (`hankel_h`, complex z) and k̂ₙ (`modified_k`), with derivatives, as `#[cube]` functions;
  - `HelmholtzP2lInputs`, with rows the boxes `first_box + r` of `level` and entries the X-list leaves, and
    `helmholtz_p2l(device, layout, inputs, locals)`. The locals hold a block per row; their kind is complex with
    2 planes, or Yukawa;
  - `HelmholtzM2pInputs`, with rows the leaves `first_leaf + r` and entries W-list boxes on `box_level`, and
    `helmholtz_m2p(device, layout, gradients, inputs, multipoles, target_output)`. The multipoles of `box_level` hold a
    block per box; a multipole of 1 plane is read with its imaginary plane as zero;
  - frames exact from the coordinates (`frame::centre`, `frame::ratio`), and the charges times r̂(t|s), exact;
  - the per-call k̂, s and β are those of the points' units, the host's `Level::new(k̂, r̂)`. Every entry lies one level
    from its row: P2L's on `level − 1`, M2P's on `level + 1`, which the plan's X and W lists are; a wrapper documents it.
  - The same layouts as CH7.3a: P2L as P2M (coefficient owners, a tile of staged points per entry), M2P as L2P (a unit
    per target, the entries in row order).
- `CLAUDE.md` of `tetraleaf-kernels`: the rule extended.

## Tests that prove it

These go in `tetraleaf-kernels/tests/kernels/leaf/helmholtz.rs` (CH7.3a's file). Each runs on the CPU runtime and on
CUDA (`#[ignore]`d, on locust), in f64.

1. **P2L against the reference**, per coefficient within the contract:
   - X lists formed from integer coordinates (leaves on the level above that touch the target's parent but not the
     target), with targets on levels 2, 9 and 16;
   - real k̂ (10⁻⁶ to 100 at the target's level), complex k̂ (Im to 100) and Yukawa (κ̂ to 250);
   - real and complex charges, p = 0, 1, 8, 20, 30, 45 and 62;
   - leaves of 0, 1, 9 and 30 points.
2. **M2P against the reference**, potential and gradient per target within the contract: W lists formed from integer
   coordinates (children of the target's neighbours that do not touch it), the same paths and degrees, multipoles of 1
   and 2 planes.
3. **Large degrees**: p = 120, 245 and 300, for P2L and M2P, within the contract.
4. **Identities, bit for bit**:
   - several vectors (Yukawa's columns) against the one-vector launch;
   - a call split at every row, and repeated launches;
   - at stride q > p, the first degrees against the stride-p launch, with the rest untouched;
   - the potentials with and without gradients, and the layouts (on the CPU runtime 1 and 4 units, on CUDA 1, 7 and 32),
     both under `fma_may_split`;
   - adding into initial values.
5. **Edges and refusals**: empty rows and calls; f32, `LeafLayout::Cpu` and p > 510 refused; q < p panics.

## Checks

`/verify` for a `tetraleaf-kernels` change:
- **The M6:** fmt; Clippy with `cpu` and with `cpu,metal`; `cargo check` with `cuda` of `tetraleaf-kernels` and
  `tetraleaf-exec`; the kernels' tests with `cpu` in release; docs with `-D warnings`.
- **locust:** the kernel tests with `cpu,cuda` and the ignored ones; Clippy of `tetraleaf-kernels`, `tetraleaf-exec` and
  the workspace; docs; `cargo test --workspace` at opt-level 1; the final tree's leaf tests, one backend per compile log.

## Machine runs

locust (correctness only): the runs above. The first-run compile time per variant is stated, not gated.

## Constraints and risks

- **Constraint 1:** no Laplace path changes; the module is the Helmholtz one.
- **Constraint 4:** split planes.
- **Constraint 6:** the reference is the oracle.
- **Constraint 8:** f64 on CUDA and the CPU runtime only.
- **Risk:** the singular functions grow like (2n − 1)!!/xⁿ⁺¹. At the leaf degrees the stored form's sⁿ keeps them in range
  (the reference's own range, `tetraleaf_ref`'s tested range), and the contract scales with |ĥₙ|.

## Pending runs

None yet.

## Open questions

None.
