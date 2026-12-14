# CH9.0c1 The Helmholtz and Yukawa dipole P2P kernels

Started 2026-12-14 on `tbetcke/h-ch9-0c`. Roadmap: "CH9.0c A SIMD dipole P2P for Helmholtz" (off the priority list;
taken by name, the user on 2026-12-14: `/next-task CH9.0c`). It is split here into two tasks:
- CH9.0c1 (this task): the kernels in `tetraleaf-simd`, their contract and their tests on every ISA;
- CH9.0c2: the FMM's P2P on them, the near rules' and the cost model's prices for dipoles, and the times on locust and
  Kathleen.

The roadmap's *Done when* covers a new kernel family on three vector ISAs, the FMM's path, a recalibration of the
prices and timings on two machines. That is more than one reviewable PR (`next-task`, "Size"). Proposal: no §10 row
(CH9.0c was added at CH9.0b1). It binds §2 constraint 1 (`tetraleaf-simd` is Laplace's path) and constraint 9 (the
machine classes). CONVENTIONS §3.13 ("Fast kernels", "Range of the terms in f32") and §3.15 ("Dipole sources").
Design: docs/design/simd-p2p.md §4.8 (Laplace's dipoles), §4.10 (Yukawa) and §4.12 (Helmholtz).

## Goal

`P2pKernel` gains the dipole P2P of the Helmholtz family, the potential d · ∇_y e^{ikr}/r and its gradient. It covers:
- complex k (Re k ≥ 0, Im k ≥ 0), with real and complex moments;
- Yukawa, k = iκ with real moments.

These are vector kernels on NEON, AVX2 and AVX-512, with the semantics of `tetraleaf_ref::helmholtz::p2p::{p2p_dipoles,
p2p_dipoles_yukawa}` and a derived accuracy contract. Laplace's kernels stay the same instruction for instruction.

## Acceptance (the roadmap's *Done when*, this task's part)

- The kernels are within their accuracy contract of the reference on every ISA:
  - NEON is measured on the M6;
  - AVX2 and AVX-512 on Kathleen, as real hardware, never Rosetta 2;
  - the scalar ISA is the reference bit for bit wherever r² ≠ 0.
- Laplace's kernels are unchanged bit for bit (constraint 1). Per the crate's rule, every existing function of the
  crate stays identical to `main`'s, on aarch64 and x86_64, at the default settings and with one codegen unit. Where
  one is not identical, the report names it and D9 runs for it on locust and Kathleen (never on the M6).
- CH9.0c2 has: the FMM's dipole errors within 1.01× the reference's, the near rules' and the cost model's prices, and
  the dipole P2P's time against the reference's on locust and Kathleen.

## Read first

- `tetraleaf-simd/CLAUDE.md` (every rule; "The P2P skeleton", `evaluate_dipoles`, `evaluate_yukawa`,
  `evaluate_helmholtz`, "Inlining check").
- `tetraleaf-simd/src/kernel.rs` (`evaluate_dipoles`, `evaluate_helmholtz`, `HelmholtzCharges`), `src/arch/p2p.rs`:
  - `PairKernel`;
  - `p2p_skeleton` (QP charge planes, OP output planes);
  - `Yukawa`, `Helmholtz<V, DAMPED>`;
  - `p2p_dipoles_body`.
- `src/arch/{mod.rs, scalar.rs, neon.rs, avx2.rs, avx512.rs}` (the dispatch, the entry points per ISA);
  `tests/p2p/{dipoles.rs, helmholtz.rs, yukawa.rs}`.
- `tetraleaf-ref/src/helmholtz/p2p.rs`, "Dipoles" (the term's operations: a = ikr, c = 3 (a − 1) − a a, the potential
  (s ((1 − a) e)) / r³, the gradient (((1 − a) dₖ + ((s c) / r²) wₖ) e) / r³).
- `tetraleaf-exec/src/helmholtz/densities.rs`, "Dipoles" (the chunk's moments, the CH9.0c2 caller's layout).

## Changes

Only `tetraleaf-simd` changes, plus docs/design/simd-p2p.md §4.13 (new). No other crate, no dependency, no convention.

**Public API** (`src/kernel.rs`):

- `P2pKernel::evaluate_helmholtz_dipoles(k, sources, moments: HelmholtzMoments<'_, T>, targets, potential, gradient)`:
  - the semantics of `tetraleaf_ref::helmholtz::p2p::p2p_dipoles`: +=, no 1/(4π), sources in input order, r² = 0
    skipped, chunk and target-position invariance;
  - the outputs in `evaluate_helmholtz`'s split planes;
  - it panics as `evaluate_helmholtz` does.
- `HelmholtzMoments::{Real(&[[T; 3]]), Complex(&[[T; 6]])}`. The complex layout is the source chunk's: Re d_x, Im d_x,
  Re d_y, Im d_y, Re d_z, Im d_z per point (`Densities`, "Dipoles"). So CH9.0c2 passes the chunk where s = t, and
  otherwise a scaled copy.
- `P2pKernel::evaluate_yukawa_dipoles(kappa, sources, dipoles: &[[T; 3]], targets, potential, gradient)`: the semantics
  of `p2p_dipoles_yukawa`, with one output plane.

**The skeleton.** `p2p_skeleton` takes QP ∈ {1, 2, 3, 6}: only its `const` assert changes. With 3 or 6 planes the
charges are broadcast by `Simd::broadcast` (plane 0) and `splat` (the others), as the code does now for QP = 2.

**The pair kernels** (`src/arch/p2p.rs`):

`HelmholtzDipole<V, DAMPED>`, QP = 3 or 6, OP = 2. With g = Im(k) r, f = 1 + g, θ = Re(k) r, s = d · w (complex), and
1 − a = f − iθ, the arithmetic per lane is:

```text
ρ = rsqrt_masked(r²);  r = r² ρ;  θ = Re(k) r;  (sn, cs) = sincos(θ);  DAMPED: E = exp((−Im k) r)
ρ² = ρ ρ;  ρ³ = ρ ρ²
s = fma(d_z, w_z, fma(d_y, w_y, d_x w_x))      for each part of d
e = e^{iθ} E                                   (cs E, sn E; undamped cs, sn)
P = (f − iθ) e                                 complex product
potential only:  φ += (s P) ρ³                 complex, each part an fma into φ
with gradients:  φ += (s P) ρ³
                 c = (θ θ − (3 f + g g)) + i θ (3 + 2 g)       undamped: (θ θ − 3) + 3 i θ
                 A = (s c) ρ²
                 Hₖ = (f − iθ) dₖ + A wₖ                       complex; fma for the A wₖ part
                 gₖ += ρ³ (Hₖ e)                               complex; fma into g
```

The gradient is formed as ρ³ (…), never with ρ⁵, so f32 stays in range (as Laplace's dipoles, CONVENTIONS §3.13).
The order of the operations is chosen so that:

- with real moments at k = 0, the real plane takes exactly the steps of Laplace's dipole kernel. There c = −3 makes
  A = −(3 s) ρ² exactly, Hₖ = fma(A, wₖ, dₖ) = fnma((3 s) ρ², wₖ, dₖ), and e = 1, so the real plane is
  `evaluate_dipoles`'s bit for bit;
- at k = iκ with real moments, the real plane is `evaluate_yukawa_dipoles`'s bit for bit.

Both are tested on every vector ISA and kept, as the charges' identities are. If an order that gives them costs a
measurable range or accuracy, the report says so and the identity is dropped as a deviation, never silently.

`YukawaDipole<V>`, QP = 3, OP = 1: e = exp((−κ) r), f = fma(κ, r, 1), φ += (s f e) ρ³; with gradients
c = −(3 f + g g), gₖ += ρ³ ((f dₖ + A wₖ) e). At κ = 0 every step is Laplace's dipole kernel's.

**Entry points.** Each is `#[inline(never)]` and `#[target_feature]` for its ISA:
- Helmholtz: per precision, moment kind, damping and output, 16 per ISA;
- Yukawa: per precision and output, 4 per ISA.

One selector per precision is chosen once per call, as `evaluate_helmholtz`'s is. The scalar ISA runs the reference's
loops. Blocks: K = 1 target vector on every ISA (`HELMHOLTZ_K`'s reasoning: the constants, the sine, cosine and
exponential, and eight accumulators fill the registers). There is no K sweep: K's speed is CH9.0c2's to measure.

**Contract** (docs/design/simd-p2p.md §4.13, derived before the large-sample run). The method is §4.12's: per term and
part, against the reference's term in the same precision, to first order in u_T.
- The potential's bound has the form (C_φ + c_φ |k| r) u_T, relative to |d| (1 + |k| r) e^{−Im(k) r} / r².
- The gradient's has the form (C_g + c_g |k| r) u_T per part of each component, relative to
  |d| (1 + |k| r)² e^{−Im(k) r} / r³; |c| ≤ 3 + 3 |k| r + |k|² r² bounds that factor.
- The domain is §4.12's: Re(k) r ≤ 2¹⁰ and Im(k) r ≤ 64 (f32) or 512 (f64). In f32 the gradient holds where
  (1 + |k| r)² / r³ ≤ 2¹²⁶.
- Yukawa's bound is the same at Re k = 0.

The constants come from the derivation, not from the measurement. Where a measured term exceeds the derived bound, the
derivation is wrong: it is corrected and the record names it. The bound is never raised to the data.

## Tests that prove it

`tests/p2p/helmholtz_dipoles.rs` (new), every ISA this machine runs (`common::kernels`, which prints the ones it ran
and skips AVX-512 where absent):

1. **Scalar = reference** bit for bit wherever r² ≠ 0, outputs from +0. It covers real and complex moments, k real,
   complex, imaginary and 0, potential only and with gradients, f32 and f64.
2. **Terms within the contract**, every vector ISA:
   - the debug run takes a strided subset of seeded pairs, `#[ignore]` 10⁶ pairs per precision in release
     (`helmholtz_dipole_terms_*_large`);
   - r² is log-uniform over the kernel domain; Re(k) r is log-uniform in [10⁻⁶, 2¹⁰], with 0 for every sixteenth group;
   - Im(k) r is 0 for a third and log-uniform in [10⁻⁶, 64 or 512] otherwise;
   - real and complex moments, 2⁻²⁰ ≤ |d| ≤ 1;
   - the largest error per |k| r band is printed in u_T.
3. **Sums against `direct_sum_dipoles`**, f64 at 1e-13 and f32 at 1e-5 relative to Σ |d| (1 + |k| r) E / r² (and
   (1 + |k| r)² / r³ for ∇φ), as `tests/p2p/dipoles.rs` does for Laplace.
4. **Identities**, bit for bit on every vector ISA, in the skeleton on every layer (`src/arch/tests.rs`) and through
   the public API:
   - k = 0 with real moments: the real plane equals `evaluate_dipoles`;
   - k = iκ with real moments: the real plane equals `evaluate_yukawa_dipoles`;
   - κ = 0: `evaluate_yukawa_dipoles` equals `evaluate_dipoles`.
5. **Invariance**: chunk and target-position invariance and determinism, bit for bit, as the charges' tests. Coincident
   pairs add zeros; the tail lengths cover 1 to 2W − 1.
6. **Yukawa** (`tests/p2p/yukawa_dipoles.rs`): the same items 1–3 and 5 against `p2p_dipoles_yukawa` and
   `direct_sum_dipoles_yukawa`.
7. **Panics**: a negative or non-finite k or κ, and the lengths, with `evaluate_helmholtz`'s messages.

The debug run of `cargo test -p tetraleaf-simd` stays under 30 s.

## Checks

On the M6 (NEON, correctness only):
- `cargo fmt --all -- --check`;
- `cargo clippy -p tetraleaf-simd --all-targets -- -D warnings`, and `--target x86_64-apple-darwin`;
- `cargo test -p tetraleaf-simd -- --show-output`, and `--release -- --ignored --show-output`;
- `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps -p tetraleaf-simd`.

**Constraint 1, the code.** Every existing function of `tetraleaf-simd` is compared with `main`'s:
- in both release test binaries (aarch64 native; x86_64 by `--target x86_64-apple-darwin`);
- at the default settings and with `-C codegen-units=1`;
- with `objdump -d` per symbol, as CH3.4b did (its report §2).

The new entry points' source loops are reported with `tools/inner_loops.awk`: their instruction counts and that they
make no call.

No library crate besides `tetraleaf-simd` changes, so the workspace's tests would see no new code. `/verify` still
runs its Laplace protection. CI's `run-tests-simd` runs on x86_64 and arm64.

## Machine runs

- **Kathleen**, correctness only: `tools/kathleen/submit.sh check.sbatch simd`. It runs Clippy, the tests and the
  ignored release tests on Cascade Lake, so AVX-512 and AVX2 are measured against the contract. The job id and node
  go in the report.
- **D9** only if constraint 1's comparison finds a Laplace function changed: the CH3.4b procedure on Kathleen and
  locust, never on the M6.
- No timing otherwise: the kernel's time is CH9.0c2's.

## Constraints and risks

- **Constraint 1:** `tetraleaf-simd` is Laplace's path. The change adds code and one `const` assert; the CH2.4a
  partition effect (adding items moves rustc's codegen units) is the risk, and the two-setting comparison checks it.
- **Constraint 9:** K = 1 on every ISA; nothing reads the machine class beyond the ISA dispatch.
- Unsafe only in `src/arch/` and the dispatch, each block with `// SAFETY:`; no allocation.
- **Effect on Laplace:** none intended. Proven by the code comparison above, not by timings.
- **CH9.1b's dipole rows:** they stay labelled as the reference P2P until CH9.0c2 puts the kernels in the FMM.

## Pending runs

(filled in step 6)

## Open questions

None. The plan was signed off before implementation, 2026-12-14, because it changes `tetraleaf-simd`, which is on
constraint 1's path:
- Q1, on the Laplace path: "Go ahead (Recommended)". Implement under the disassembly check, with D9 only if a Laplace
  function differs from `main`'s.
- Q2, on the split: "Split c1/c2 (Recommended)".
