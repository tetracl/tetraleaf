# tetraleaf-ref

Purpose: the f64 reference operators of both families (leaf operators, direct O(p⁴) and rotation
O(p³) translations, P2P, the direct-sum oracle), the trusted path every fast path is tested against;
clarity over speed. What each module does is in its module docs; why it was added and what was
measured, in its task record (Laplace `docs/phase1/`, `docs/phase6/`; Helmholtz
`docs/helmholtz/tasks/<ID>.md`). The full file before it was cut to its rules (Helmholtz group I):
`git show 311ebdae:tetraleaf-ref/CLAUDE.md`.

## Map
- `leaf`, `p2p`, `direct`, `rotation`, `frame`, `workspace` (Phase 1, C1.1–C1.4): Laplace's oracle;
  `leaf::*_many` (Phase 6 T5), the dipole operators `leaf::{p2m,p2l}_dipoles` and
  `p2p::*_dipoles` (Phase 6 T8; `tests/dipoles/`, `fixtures/dipoles.json`).
- `helmholtz::p2p` (CH1.3a, dipoles CH9.0a): the Helmholtz and Yukawa P2P and direct sum (§3.15);
  `tests/helmholtz/`, `fixtures/helmholtz_fmm3d.json` (FMM3D's `h3ddirectcg`, CH1.4).
- `helmholtz::{Level, Workspace, leaf}` (CH1.3b, dipoles CH9.0a): leaf operators in the stored form.
- `helmholtz::{rcr, direct}` (CH1.3c): the translations, RCR and projection; identical signatures
  apart from RCR's table.
- `helmholtz::diagonal` (CH1.3d1, CH4.1a–b, CH4.2a, CH4.2c1, CH4.3c1, CH5.5): the diagonal form,
  its bound E, the double-double chain `Extended*` and `AngleTable`; `tests/helmholtz/diagonal.rs`
  (large degrees ignored, release).
- `helmholtz::plane_wave` (CH6.1b, CH6.1f): the quadratures of the exponential M2L, `generate`
  and `generate_for_degree`; `tests/helmholtz/plane_wave.rs`.

## Rules
- Read docs/CONVENTIONS.md before changing any formula; never change a convention here.
  Translations implement §3.11; leaf operators implement §3.6 and §3.7. The Helmholtz
  family (`helmholtz`) implements §3.15.
- Coefficients are always the scaled ones of §3.7 (the stored ones of §3.15 for
  `helmholtz`, whose operators also take the `helmholtz::Level`). Operators take the input
  and output `Frame` (centre, radius) explicitly, never a bare shift vector.
- Every operator accumulates (+=) into its output. No 1/(4π) anywhere (§3.1).
- Generic over T: RealScalar; no allocation in operators: temporaries come from a
  caller-owned `Workspace`.
- `direct` and `rotation` keep identical signatures.
- The `_many` leaf operators (Phase 6 T5) form each point's harmonics once and give every
  vector exactly the single-vector operator's operations in its order; the single-vector
  operators are their m = 1 case with their own panic messages. Vector v of the result is
  the single-vector operator on vector v bit for bit (`tests/leaf/many.rs`).
- `helmholtz::diagonal` (Helmholtz CH1.3d1) computes every transfer-function sample in
  double-double and rounds it once (proposal §3.6), never in the working precision; its
  transforms are the O(p³) reference, not CH4.1's fast ones.
- `helmholtz::plane_wave` (Helmholtz CH6.1b) is a builder of quadratures, not an
  operator: f64 only, allocating, slow (its tests' 35 κ and ε take 14 s in release on the
  M6). It keeps the
  spike's order of operations, its own Gauss–Legendre rule and Jₙ included, so that its
  values are the spike's bit for bit; a change to its arithmetic reruns
  `examples/generated.rs` and says so. It reports where it stops short of ε
  (`Quadrature::shortfall`) instead of returning silently. `generate_for_degree` (CH6.1f) shares
  its panels (`rule::panel_rule_to`, of which `panel_rule` is the kernel's contour, the same
  arithmetic) and `compress`; its own code is in `degree.rs`, so `generate`'s bits do not
  depend on it. Its ε is against RCR at its degree, per unit charge, on its samples.
- `helmholtz::diagonal` has two forms joined at `DAMPING_FACTORED_FROM` (Im z = 600,
  `src/helmholtz/diagonal/mod.rs`; CH5.5): below it the earlier forms of the bound and the transfer
  series, kept for their bits; from it the factored forms (e^{−Im z} in log space or dropped against
  e^{Im z}), which do not underflow. Continuity at the threshold is tested (`transfer.rs`,
  `bound.rs`). One form everywhere at the next recalibration that moves these bits anyway (review
  2026-12-08, C15).
- This crate is the oracle: clarity over speed. Optimisation belongs in tetraleaf-tables,
  tetraleaf-kernels, tetraleaf-simd and tetraleaf-exec.
- The host FMM's leaf operators are this crate's, called per leaf (a decision, review 2026-11-19,
  C4): Laplace's P2L and M2P (`leaf::*_many`, `leaf::p2l_dipoles` in tetraleaf-exec's `operator.rs`)
  and Helmholtz's charge P2L and M2P (`helmholtz/operator.rs`). There is no second trusted path below
  them, and a change to this crate's leaf arithmetic moves the FMM's times. Batched leaf kernels only
  where a profile showed it: Helmholtz P2M and L2P and dipole P2M and P2L, in
  `tetraleaf_tables::helmholtz::leaf` (CH4.9a2b, CH4.9b2, CH9.0c3), and Laplace's P2M and L2P in
  `tetraleaf_simd::LeafKernel` (CH4.9c, which restates `harmonics` and `l2p_many` per lane), tested
  against this crate; `P2pChoice::Reference` runs these operators.
- Tests name their error measure (docs/phase1/README.md, "Error measures").
- Before finishing: `cargo clippy -p tetraleaf-ref --all-targets -- -D warnings`
  and `cargo test -p tetraleaf-ref` must pass.

## Allowed dependencies
tetraleaf-math (with its re-exported `Complex` for the Helmholtz family), num-traits;
dev-dependencies: proptest, serde_json (the dipole fixture, Phase 6 T8, and the
Helmholtz fixture, CH1.3a), tetraleaf-test-support (the tests' generator, Helmholtz CHA.4).
No MPI, no octree, no CubeCL, and no dependency on tetraleaf-validate (not even as a
dev-dependency). Anything else needs a note in the PR.

## Test oracle
Exact 1/|x − y| and its gradient; the truncated Legendre series for same-degree checks;
exactness identities (M2M after P2M equals P2M at the parent, L2L exact on local
polynomials, composition); `direct` checks `rotation`; `direct_sum` checks every chain
within its truncation bound. Helmholtz: FMM3D's direct sum (the fixture, itself checked
at 30 digits), Laplace's operators in the limit k → 0 with the tolerances of proposal §9,
and the Yukawa real path against the complex one at k = iκ.
