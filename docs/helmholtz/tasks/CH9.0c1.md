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

None.

## Done (2026-12-14)

The kernels, their contract (docs/design/simd-p2p.md §4.13) and their tests, as planned. Every acceptance item is met;
one range condition was added to the contract after a run (Deviations).

### Results

**The contract**: (76 + 12 |k| r) u_T for φ and (400 + 48 |k| r) u_T for ∇φ, derived before the runs.
- 10⁶ seeded pairs per precision, Helmholtz (real and complex moments, real, complex and imaginary k) and Yukawa.
- NEON on the M6; AVX2 and AVX-512 on Kathleen (job 692347, node-c11a-100, Xeon Gold 6248, `check.sbatch simd`: Clippy,
  the tests and the ignored release tests, every step passed).
- Largest errors: 10.5u (φ) and 35.1u (∇φ) at |k| r < 1; at most 8.6u and 15.3u per unit of |k| r beyond. The design
  §4.13 table has them per ISA and precision.
- Sums against the direct sums: f32 within 1.1e-6 and 1.9e-6 (tolerance 1e-5), f64 2.0e-15 and 3.8e-15 (1e-13).
- The scalar ISA is the references' bits (grid-valued inputs, both moment kinds, k = 0, real, complex, imaginary).

**Identities**, bit for bit on NEON, AVX2 and AVX-512, in the skeleton (n_t from 0 to 12W + 1, K = 1, 2, 4) and through
the public API: with real moments the real plane at k = 0 is `evaluate_dipoles`'s and at k = iκ
`evaluate_yukawa_dipoles`'s; Yukawa's at κ = 0 is `evaluate_dipoles`'s. Complex moments with Im d = 0 give the real
moments' values. Chunk and target-position invariance bit for bit.

**Constraint 1, the code.** Every function of `tetraleaf-simd`'s release rlib on `main` (99949047) and on the branch,
disassembled with `objdump -d -C` and compared function by function, with page offsets, addresses and symbolic targets
normalised:

| target | default settings | one codegen unit |
| --- | --- | --- |
| aarch64 macOS | 176 of 176 identical | 116 of 116 |
| aarch64 Linux | 180 of 180 | 116 of 116 |
| x86_64 macOS | 266 of 266 present identical; 4 renamed | 198 of 198; 7 renamed |
| x86_64 Linux | as macOS | as macOS |

The "renamed" functions are the outlined closures of the skeleton's `block` that load the gradient planes, for
`Helmholtz` (two planes) and with one codegen unit also `Yukawa`. Each is byte for byte identical to the new
`HelmholtzDipole` instantiation's closure, and LLVM merged the two under the new name. The callers' code is identical.
No Laplace function differs, so D9 did not run (the plan's rule, signed off).

**Inlining check** (release test binaries, `tools/inner_loops.awk`; the innermost loops with the square root, whole
blocks then the tail). No call in any of them:

| entry point (real / complex, damped, output) | NEON f32 | NEON f64 | AVX2 f32 | AVX2 f64 | AVX-512 f32 | AVX-512 f64 |
| --- | --- | --- | --- | --- | --- | --- |
| real φ | 71/71 | 96/91 | 86/82 | 108/106 | 79/61 | 97/72 |
| real φ ∇φ | 125/127 | 143/138 | 155/153 | 177/178 | 105/104 | 116/115 |
| real damped φ | 134/105 | 156/136 | 120/115 | 157/153 | 94/82 | 118/103 |
| real damped φ ∇φ | 172/173 | 210/188 | 197/198 | 231/230 | 143/143 | 167/179 |
| complex φ | 112/82 | 101/99 | 96/91 | 117/115 | 84/66 | 102/77 |
| complex φ ∇φ | 159/152 | 168/151 | 170/172 | 198/194 | 124/122 | 134/132 |
| complex damped φ | 134/111 | 164/144 | 129/125 | 168/161 | 97/87 | 123/108 |
| complex damped φ ∇φ | 188/197 | 239/224 | 220/216 | 256/252 | 165/164 | 202/190 |
| Yukawa φ | 49/49 | 63/63 | 69/59 | 91/80 | 43/43 | 55/53 |
| Yukawa φ ∇φ | 90/72 | 106/87 | 95/91 | 112/113 | 88/66 | 105/75 |

### Checks run

| command | where | result |
| --- | --- | --- |
| `cargo fmt --all -- --check` | M6 | passed |
| `cargo clippy -p tetraleaf-simd --all-targets -- -D warnings`, and `--target x86_64-apple-darwin` | M6 | passed |
| `cargo clippy --workspace --all-targets -- -D warnings`, `cargo clippy --examples -- -D warnings` | M6 | passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` (workspace and `-p tetraleaf-simd`) | M6 | passed |
| `cargo test -p tetraleaf-simd -- --show-output` (scalar, NEON; 7.4 s debug, under the 30 s budget) | M6 | passed |
| `cargo test -p tetraleaf-simd --release -- --ignored --show-output` | M6 | passed (after the range condition) |
| `check.sbatch simd` (Clippy, tests, ignored release tests; scalar, AVX2, AVX-512) | Kathleen 692347 | passed |
| the rlib comparison and the inlining check above | M6 (all four targets cross-built) | as above |

Job 692347 ran commit 2aa579db. The commit after it changed docs, added three panic tests and set the real moments'
unread imaginary part to zero instead of an alias (dead code: the same results, checked on NEON and by the rlib
comparison). No other crate changed, so the workspace tests and the MPI list ran in CI only (`run-tests`,
`run-tests-mpi`, `run-tests-simd` on x86_64 and arm64).

### Deviations

- **The contract's normal-range condition.** The first 10⁶-pair f32 Yukawa run failed at κr = 60.8 with
  |d| r ≈ 4·10⁻¹⁷: s (f e) ≈ 10⁻⁴¹ is subnormal, 1,193u against 805u. The derivation had assumed normal intermediates.
  The range now requires |d| r (1 + |k| r) e^{−Im(k) r}, and with gradients |d| (1 + |k| r)² e^{−Im(k) r}, at least
  2^(e_min). This always holds in f64 on the domain; in f32 it is the counterpart of Yukawa's charges' "where the term's
  products stay normal". The constants did not change; the tests sample inside the condition.
- **The f32 gradient range** is 4 (1 + |k| r)² / r³ ≤ 2¹²⁶, not the plan's (1 + |k| r)² / r³: the factor 4 is |H|'s bound.
- **One test file.** The plan's `tests/p2p/yukawa_dipoles.rs` is part of `tests/p2p/helmholtz_dipoles.rs`.
- **The sums' tolerance** is the larger of 1e-5 (f32) or 1e-13 (f64) and twice the reference P2P's own error (C3S.4's
  rule, as the charges' tests), not the flat values; no check needed the second term.
- **The debug term run** takes the first 4,096 (Helmholtz) or 2,048 (Yukawa) pairs of the seeded stream, not a strided
  subset; the release run takes 10⁶.
- **Complex moments with Im d = 0 equal real ones** (an identity of the charges' kernel, not in the plan): to keep it, the
  real path forms D_i as the complex path does at d_i = 0.

### Self-review

By a subagent: no blocking finding in the code. The arithmetic, the three identities and the scalar paths were checked
operation by operation, and the derivation's sums re-added. Its blocking items were this record's, now written. Taken:
- the dipoles' f32 range stated in the crate `CLAUDE.md` and `evaluate_yukawa_dipoles`' docs;
- the deviations listed above;
- "the P2P skeleton", not "Laplace's loop"; `HelmholtzMoments` cites `Densities` only;
- the real moments' imaginary part a zero, not an alias;
- panic tests for a negative Re k and Yukawa's lengths;
- the long line in the crate `CLAUDE.md`.

Left: an explicit "coincident pairs add exact zeros" check, which the grid identities and the skeleton tests cover; and
public invariance lengths at every tail, which the skeleton test covers (n_t from 0 to 12W + 1).

## Open questions

None. The plan was signed off before implementation, 2026-12-14, because it changes `tetraleaf-simd`, which is on
constraint 1's path:
- Q1, on the Laplace path: "Go ahead (Recommended)". Implement under the disassembly check, with D9 only if a Laplace
  function differs from `main`'s.
- Q2, on the split: "Split c1/c2 (Recommended)".
