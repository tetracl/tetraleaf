# CH7.3a The device P2M and L2P kernels

Started 2026-12-14 on `tbetcke/h-ch7-3a`. Roadmap: CH7.3 (split on 2026-12-14 into CH7.3a–d), CH7.3a. Proposal: §10
CH7.3; §2 (constraints 1, 2, 4, 6, 8), §3.1, §6.5 ("Leaf operators", "Precision"); CONVENTIONS §3.13 ("Device
kernels"), §3.15 ("Radial functions and scaling", "Storage", "Angular basis").

## The split

CH7.3 is four operators on two radial families (ĵ, î by Miller's method; ĥ, k̂ upward), the harmonics and their
derivatives, three paths (real k, complex k, Yukawa), charges and dipoles, gradients, several vectors and the
raised-degree stride, then their wiring in `tetraleaf-exec` and the FMM's runs on two backends at 1, 2 and 4 ranks.
CH7.2 at the same scope took three PRs and the kernels two of them. By the size rule (one reviewable PR, about 1,000
lines) it is split:

- **CH7.3a** (this): P2M and L2P on the device, charges, every path, `tetraleaf-kernels` only.
- **CH7.3b**: P2L and M2P on the device, charges, every path (the frames of the X and W lists, ĥ and k̂).
- **CH7.3c**: the dipole terms of P2M and P2L.
- **CH7.3d**: the four kinds on the device in `HelmholtzDevice`, the FMM against the host's at 1, 2 and 4 ranks on the
  CPU runtime and CUDA, the compile times per degree.

**The several ranks (CH7.3's Also, decided here).** The multipoles and locals stay in the evaluator's host stores, as
CH7.2a's skeleton keeps them. A device P2M, P2L, L2P or M2P call (CH7.3d) uploads the region of the host store its
batch reads or adds into, launches, and downloads the region it added into, as the skeleton's host-fallback calls do
for the target output. Every exchange of several ranks (the ghost multipoles, the coarse blocks, CH8.6's
`SendGlobalLocals`) then runs on the host stores unchanged, so the device mirrors none and refuses no rank count. The
transfers per call are the transitional cost of a device without resident expansions; making the expansions resident
(and mirroring the exchanges, Laplace's Phase 5 T8) is CH7.1's, when M2M and L2L move: an Also on its line.

## Goal

A box's multipole from its leaf's points (P2M) and the potential and gradient of a box's local at its leaf's targets
(L2P) on the device, for the three paths of the Helmholtz family, within the host batched kernels' contracts of
`tetraleaf_ref::helmholtz::leaf`.

## Acceptance (proposal §10, verbatim)

CH7.3: "against the host operators within error". CH7.3a's part: device P2M and L2P against
`tetraleaf_ref::helmholtz::leaf::{p2m, l2p, p2m_yukawa, l2p_yukawa}` (the trusted path, which the host's batched kernels
`LeafP2m` and `LeafL2p` restate) within the per-term (P2M) and per-target (L2P) contracts of
`tetraleaf_tables::helmholtz::leaf` with C = 10, f64, on the CPU runtime and CUDA.

How the pass is read (stated before the runs): every coefficient of every box (P2M) and every part of every target's
potential and gradient component (L2P) of every case below within its bound at C = 10, on both backends; the worst
ratio to the bound is reported per operator and path. The order, vector, split and stride identities bit for bit.

## Read first

- `tetraleaf_ref::helmholtz::leaf` (`p2m`, `l2p`, their `_yukawa` forms, the stored form), `tetraleaf_math::radial`
  (`bessel_j`'s Miller ratios and start order, `modified_i`), `tetraleaf_math::orthonormal::leaf` (the plain recurrence,
  its coefficients, the derivative columns, the centre and the z-axis).
- `tetraleaf_tables::helmholtz::leaf` (the steps and the contracts; `tests/helmholtz/{leaf,l2p,leaf_yukawa,l2p_yukawa}.rs`).
- `tetraleaf-kernels/src/leaf.rs` (Laplace's device leaf operators: `LeafLayout`, the coefficient-owner scheme),
  `src/helmholtz_p2p.rs` (the f64-only refusals, the cubes along z per vector, the launch wrapper's checks).
- `tetraleaf-exec`'s `HelmholtzOperator::{p2m, l2p}` and `Densities` (the source chunk, the box blocks of m expansions
  of 1 or 2 planes, the output columns, the first degrees at p within a level of degree q).

## Changes

`tetraleaf-kernels` only: a new module, its tests, its `CLAUDE.md` rule; no change to a Laplace kernel.

- `src/helmholtz_leaf.rs` (new, `pub mod helmholtz_leaf`):
  - `HelmholtzLeafKind`: `Complex { k: [f64; 2], charges: usize, vectors: usize, multipole_planes: usize }` (c = 1 or 2
    real charge columns per vector; the multipole 1 plane for real k and real charges, else 2; locals 2 planes) and
    `Yukawa { kappa: f64, columns: usize }` (one real plane per column).
  - `HelmholtzLeafLevel { scale: f64, damping: f64 }`: the level's s and β of the stored form (`tetraleaf_ref::helmholtz::Level`).
  - `HelmholtzP2mInputs` (row t box t of the level, its entries the box's own leaf, as Laplace's `SourceInputs`; the
    source offsets and store; kind, level, degree p, stride q ≥ p: each plane holds (q + 1)² coefficients and P2M adds
    into its first (p + 1)², `PlaneWaveRaise::M2l`'s first degrees) and `helmholtz_p2m(device, layout, inputs,
    multipoles)`.
  - `HelmholtzL2pInputs` (row r the target leaf `first_leaf + r`, its entry its box; the target offsets and input;
    kind, level, p, q) and `helmholtz_l2p(device, layout, gradients, inputs, locals, target_output)`.
  - The device routines as `#[cube]` functions, f64: ĵₙ of complex z by `bessel_j`'s Miller ratios (the start order by
    its f64 forward test, per point), ĵ₀ and ĵ₁ by its series below |z| = 0.5 and closed forms above (CubeCL's `sin`,
    `cos`, `exp`, adopted at CH7.2b1); îₙ by `modified_i`'s (î₀ as 1 − e^{−2x} over 2x above 0.5, where no cancellation
    occurs, since CubeCL has no `expm1`); the harmonics by `orthonormal::leaf`'s recurrence per order (its coefficients
    aₙₘ, bₙₘ, dₘ formed in f64 in the kernel by correctly rounded `sqrt` and division, the host's values), cos mφ and
    sin mφ by the recursion of (x + iy)/ρ, the derivative columns Uₙᵐ for L2P's gradient, the 2⁶⁰⁰ scale next to the
    z-axis and the centre; no trigonometric call in the harmonics (CONVENTIONS §3.5).
- **Layouts.** `LeafLayout::Cube { units, tile }` only (`Cpu` refused, the GPU layouts only, CH7.5f's note); f32
  refused (CH7.7). The cubes along z are the vectors (complex path) or the columns (Yukawa), each the one-vector kernel.
  - P2M: one cube per box; per tile of `tile` points, each of the first `tile` units stages one point's weights
    wₙ = (q e) ĵₙ (n ≤ p), its diagonal Q̄ₘᵐ, its cos mφ, sin mφ and cos θ in shared memory; after `sync_cube`, unit u
    owns the orders m ≡ u (mod U) and for each point of the tile in point order forms its column Q̄ₙᵐ (n = m … p) and adds
    wₙ Q̄ₙᵐ cos mφ (and sin mφ for −m) into its slots, which it loaded once and stores at the end. Coefficient owners, no
    atomics: a box's multipole depends on its points in their order alone.
  - L2P: one cube per target leaf, unit u owning the targets u, u + U, …; per target ĵₙ (and ĵₙ′), then per order m and
    degree n the per-degree sums of the host's step 2, then the degree loop of its step 3 (the gradient in Cartesian
    components from the harmonics' own directions), added (+=) into the output. No unit reads another's target.
  - The degree is a run-time scalar; the per-unit arrays (radial values and derivatives, the per-degree sums) are local
    arrays of a comptime capacity, the smallest of 32, 64, 128, 256 and 512 above p + 2, so an FMM compiles one variant
    per capacity its degrees reach, not one per degree (CH7.2c's note on compile time); the tile shrinks to fit the
    shared memory at the capacity. Degrees above 510 are refused.
- `CLAUDE.md` of `tetraleaf-kernels`: the rule (module, layouts, contracts, tests), one entry.

## Tests that prove it

`tetraleaf-kernels/tests/kernels/leaf/helmholtz.rs` (new, under the `leaf` module of the kernels' test executable), each
on the CPU runtime (`cpu`, CI's kernel job) and CUDA (`cuda`, `#[ignore]`d, run on locust), f64:

1. **P2M against the reference**, per coefficient within the P2M contract (C = 10): real k (k̂ a from 10⁻⁶ to 100), complex
   k (Im k̂ a to 100), Yukawa (κ̂ a to 433), real and complex charges, 1 and 3 vectors, p = 0, 1, 8, 20, 45; points at the
   corners, the centre, the z-axis, next to the poles and random in the box; leaves of 0, 1, 17 and 70 points.
2. **L2P against the reference**, potential and gradient per target within the L2P contract (C = 10): the same paths and
   degrees, locals of random stored coefficients of order one, targets at the centre, corners, z-axis and random.
   The degrees include the capacity edges p = 30 and 62.
3. **Large degrees** (the capacities): P2M and L2P at p = 120, 245 and 300 (k̂ a = 108, 216 and 260, the diagonal
   form's levels a coarse leaf can take; capacities 128, 256 and 512) within the contracts; under a second on the CPU
   runtime, so not ignored (planned ignored; changed when it measured 0.4 s).
4. **Identities, bit for bit**: vector v of an m-vector launch the one-vector launch on vector v; a call split at any row
   the whole call; two launches the same bits; at stride q > p the first (p + 1)² of each plane the stride-p launch's and
   the rest untouched; the potentials with gradients those without; Yukawa's complex charges each column the real
   launch's; the layouts of 1, 7 and 32 units (and tiles 1, 3 and the default; on the CPU runtime 1 and 4 units) the
   same bits, except that another kernel (gradients, layouts) may differ within `SPLIT_ULPS` where the CPU runtime
   splits CubeCL's fmas (`fma_may_split`, CH7.5f). The contracts are checked from zero outputs, as the host's tests;
   adding into initial values is checked against the output from zero plus them.
5. **Edges and refusals**: rows without entries and leaves without points add nothing and an empty call launches
   nothing; an L2P entry below `first_box` adds nothing; f32, `LeafLayout::Cpu` and p above 510 refused for P2M and L2P;
   q < p and a short source store panic.

## Checks

`/verify` for a `tetraleaf-kernels` change: fmt; `cargo clippy -p tetraleaf-kernels --all-targets --features cpu,metal`
(the M6); `cargo check -p tetraleaf-kernels --features cuda` and `cargo check -p tetraleaf-exec --features cuda`; `cargo
test -p tetraleaf-kernels --features cpu --release`; docs with `-D warnings`. locust: `cargo clippy -p tetraleaf-kernels
--all-targets --features cpu,cuda`, `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored`
(CUDA and the large degrees), the workspace's Clippy and `cargo test --workspace` at opt-level 1 (target/opt1).

## Machine runs

locust (correctness only, no timing): the kernel tests above on CUDA and the CPU runtime with `CUBECL_DEBUG_LOG`, the
compile time per variant read by `compile_times.awk` (stated, not gated: CH7.3d states it per FMM).

## Constraints and risks

- Constraint 1: no Laplace path changes (a new module; `leaf.rs`, `p2p.rs` untouched but for a `pub(crate)` if a helper
  is shared). Constraint 4: split planes, no complex type on the device. Constraint 6: the reference is the oracle.
  Constraint 8: f64 on CUDA and the CPU runtime only.
- Risk: the start order's f64 loop and the per-unit local arrays at capacity 512 spill to local memory on CUDA (slow,
  correct); CH7.6 times it. Risk: CubeCL's `sin`/`cos`/`exp` at |z| up to a few hundred (the closed forms of ĵ₀, ĵ₁) are
  within CH7.2b1's measured range (Re(k) r ≤ 2¹⁰); the contract's test decides.

## Results

Worst error over every case as a ratio to its contract, times C (the contract allows 10):

| Operator | CPU runtime (M6, Grace) | CUDA (H100) |
| --- | --- | --- |
| P2M, p ≤ 62 (every path, layout, 1 vector) | 1.47 | 1.47 |
| L2P potential, p ≤ 62 | 2.82 | 2.82 |
| L2P gradient, p ≤ 62 | 1.65 (M6), 1.59 (Grace) | 1.59 |
| P2M, p = 120, 245, 300 | 0.70 | 0.70 |
| L2P, p = 120, 245, 300 | 0.16 | 0.78 |

The paths cover real k̂ from 10⁻⁶ to 100, complex k̂ up to Im k̂ = 100, and Yukawa κ̂ up to 250 (κ̂ a = 433). The host batched
kernels' tests measured about 1 (P2M) and 1.9 (L2P) on the same contracts.

The identities hold bit for bit on CUDA: vectors, splits, repeats, the stride, layouts of 1 to 32 units with tiles of 1, 3
and the default, and the potentials with and without gradients. On the CPU runtime on AArch64 (M6, Grace) the
potentials with gradients differ from those without in a few values by at most 1.31 u_T max |want|: another kernel,
whose fmas LLVM splits (`fma_may_split`). The layouts of 1 and 4 units agree bit for bit there.

First-run compile time (`CUBECL_DEBUG_LOG`, the first launch of each variant, one backend per log, locust):

| Backend | P2M | L2P |
| --- | --- | --- |
| CUDA | 33 variants, 0.18–0.46 s each | 24 variants, 0.20–1.27 s each |
| CPU runtime (Grace) | 19 variants, 0.06–0.09 s each | 16 variants, 0.06–0.17 s each |

These are the tests' variants: every capacity, path, flag and layout the tests run. An FMM compiles one variant per
capacity its leaf degrees reach, path and gradient flag. CH7.3d states the variants per FMM.

## Runs

- **The M6** (correctness only):
  - fmt; Clippy of `tetraleaf-kernels` with `cpu` and with `cpu,metal`;
  - `cargo check` with `cuda` of `tetraleaf-kernels` and `tetraleaf-exec`;
  - docs with `-D warnings`;
  - `cargo test -p tetraleaf-kernels --features cpu --release`: 104 passed, then 6 of 6 of the Helmholtz leaf tests after
    the self-review's additions.
- **locust**, tree ff6b720c (logs `/data/ucahtbe/logs/ch7-3a/`):
  - the leaf tests on `cpu,cuda`: 12 of 12;
  - `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored`: 202 passed;
  - Clippy of `tetraleaf-kernels` and `tetraleaf-exec` with `cpu,cuda`;
  - docs;
  - Clippy of the workspace and `cargo test --workspace` at opt-level 1 (`target/opt1`): 1715 passed, 0 failed.
- **locust**, final tree f61c6dc1 (`final/`): the leaf tests on `cuda` and on `cpu`, each with its own compile log, 6 of 6
  each.

## Self-review (subagent, 2026-12-14)

- **Blocking, fixed.** The L2P wrapper did not require a block of locals when the view has entries. The kernel reads
  block `first_box` in place of an entry below it, so empty locals would have been read out of bounds. It now asserts a
  block, its docs say that an entry below `first_box` adds nothing, and a test checks it.
- **Should-fix, taken:**
  - multi-unit layouts on the CPU runtime (4 units, tile 3, in the identities);
  - capacity 512 (p = 300) and the capacity edges p = 30 and 62;
  - L2P's refusals (f32, the CPU layout, p = 511);
  - the panics (q < p, a short store);
  - the plan's text on the large degrees.
- **Nits, taken:**
  - L2P no longer checks P2M's multipole planes;
  - P2M checks the stores' 32-bit range.
- **Nit, left:** a row without entries adds +0.0 to its targets, which turns a −0.0 into +0.0.

## Pending runs

None.

## Open questions

None.
