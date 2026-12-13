# CH7.2b1 The device P2P kernels for charges

Started 2026-12-13 on `tbetcke/h-ch7-2b1`. Roadmap: CH7.2b (split on 2026-12-13 into CH7.2b1 and CH7.2b2), CH7.2b1.
Proposal: §10 CH7.2; §2 (constraints 1, 4, 6, 8), §5.7, §6.5 ("P2P", "Precision"); docs/design/simd-p2p.md §4.12 (the
host kernel's formulation and contract); CONVENTIONS §3.13 ("Device kernels"), §3.15.

## The split

CH7.2b with the dipole kernels the user asked for (CH7.2a's question 1) is about 1,600 lines in `tetraleaf-kernels`:
the charge kernels (two families, ten comptime variants), their launch wrapper, the dipole kernels (Helmholtz's dipole
term has no host kernel to restate: the host runs the reference) and the tests of both. CH7.2b1 is the charges, CH7.2b2
the dipoles on CH7.2b1's kernels.

## Goal

The Helmholtz and Yukawa near field of one level on the device, in real arithmetic on split planes, under the host
kernel's accuracy contract, for `tetraleaf-exec` to launch in CH7.2c.

## Acceptance (proposal §10, verbatim)

CH7.2: "an accuracy contract as the host's; cost per pair against the host and Laplace's device P2P". The cost per pair
is CH7.6's (the plan to H9.G, decision 11). CH7.2b1's part, from the roadmap: the pair terms within the host's contract
((32 + 12 |k| r) u_T for each part of φ̂, (66 + 12 |k| r) u_T for each part of each component of ĝ, simd-p2p.md §4.12)
of `tetraleaf_ref::helmholtz::p2p` over Re(k) r ≤ 2¹⁰ and Im(k) r ≤ 512, the sums within 10⁻¹⁴ of `direct_sum` (or twice
the reference's error), the order, vector and layout identities bit for bit, the built-ins' rule decided, on the CPU
runtime and CUDA.

## Read first

- `tetraleaf-kernels/src/p2p.rs` (Laplace's kernels, the tiled layouts, `check_rows`, `cube_grid`, the frames).
- simd-p2p.md §4.12 (the arithmetic per pair), `tetraleaf_ref::helmholtz::p2p` (the term), `HelmholtzOperator`'s P2P
  (`p2p_charges`, `p2p_yukawa`: the charge columns and output columns, k̂ in the target leaf's units).
- `tetraleaf-kernels/tests/kernels/p2p.rs` (the harness: `Leaf`, `Problem`, `fmm_rows`, `near_keys`).

## Changes

`tetraleaf-kernels` only (a new module, its tests, its `CLAUDE.md` rule); one visibility change in `p2p.rs`
(`check_rows` to `pub(crate)`), no change to a Laplace kernel.

- `src/helmholtz_p2p.rs` (new, `pub mod helmholtz_p2p`): `HelmholtzP2pInputs` (the near view, first leaf, leaf
  coordinates, offsets and stores as `P2pInputs`, plus `HelmholtzP2pKind`: `Complex { k: [f64; 2], charges: 1 | 2,
  vectors: m }`, the complex path, charge planes c per vector at 3n + j c m + c v + part and the output columns 2v,
  2v + 1; or `Yukawa { kappa: f64, columns: w }`, the real path, real charge column v at 3n + j w + v into output column
  v), and `helmholtz_p2p(device, layout, gradients, inputs, target_output)`. k̂ is the target leaf's wavenumber in its
  units (one per level call, as the host's), rounded once to T at the launch.
- The pair arithmetic is simd-p2p.md §4.12's, term for term, with the device rules of CONVENTIONS §3.13 (ŷ by an
  explicit `fma`, ρ = `select(r² == 0, 0, inverse_sqrt(r²))`, every result that must be pinned an explicit `fma`):
  r = r² ρ; θ = Re(k̂) r; (s, c) = (sin θ, cos θ); damped (Im k̂ > 0, a comptime flag chosen per launch from the value):
  E = exp(−Im(k̂) r), u = q E; then the charge product (real or complex), the potential fmas, and with gradients
  t = p ρ, h = t (f − iθ) with f = 1 + Im(k̂) r, ĝₖ −= (h ρ²) dₖ by fmas. Yukawa's real path: p = q E, h = t f. A lane
  with r² = 0 adds zeros (ρ = r = θ = 0, s = 0, c = 1, E = 1).
- Layouts: `P2pLayout::Cube` and `Plane` (the GPU layouts, CH7.5f's note: no CPU-runtime layout of its own; the CPU
  runtime runs them for correctness), one cube per target leaf, a shared-memory tile of mapped sources (3 + c values per
  source), the cube's vector along z. `P2pLayout::Cpu` refused (`KernelError::UnsupportedLayout`), f32 refused
  (`KernelError::UnsupportedPrecision`: f64 only at H7's close, decision 7), and dipole source kinds refused until
  CH7.2b2 (a panic of the wrapper's precondition).
- sin, cos, exp: CubeCL's built-ins (`F::sin`, `F::cos`, `F::exp`). **Decision rule** (CH7.2a's question 2, signed off
  "CubeCL built-ins + rule (Recommended)"), read before the runs: the built-ins are adopted if the pair terms over the
  whole domain below meet the contract on both the CPU runtime and CUDA (worst term per part, in u_T, against
  (32 + 12 |k| r) and (66 + 12 |k| r)); otherwise `tetraleaf-simd`'s polynomials (simd-p2p.md §4.9, §4.11) restated as
  `#[cube]` functions, the plan amended, the same test deciding again.

No convention, dependency or `tetraleaf-plan` change.

## Tests that prove it

`tests/kernels/p2p/helmholtz.rs` (a module of `p2p.rs`, its harness), f64, on the CPU runtime (`tests_on!(cpu: …)`,
CI) and CUDA (`tests_on!(cuda: …)`, ignored, locust), on `Cube` and `Plane`; every test prints the device and its
worst errors:
- **Pair terms** against `tetraleaf_ref::helmholtz::p2p::p2p` (and `p2p_yukawa`) in f64: one source and one target per
  row, r² log-uniform over the kernel domain (2⁻¹⁰⁸ ≤ r² ≤ 2⁷), q with 2⁻²⁰ ≤ |q| ≤ 1 (and zeros), launches at k̂ chosen so
  that Re(k̂) r covers [10⁻⁶, 2¹⁰] log-uniformly (and 0) and Im(k̂) r covers 0 and [10⁻⁶, 512], real and complex charges,
  potential and gradients, and Yukawa's path at κ̂ r ∈ [10⁻⁶, 512]: per part within (32 + 12 |k| r) u_T relative to
  |q| e^{−Im(k) r}/r, and each part of each gradient component within (66 + 12 |k| r) u_T relative to
  |q| (1 + |k| r) e^{−Im(k) r}/r². The measured maxima, at |k| r < 1 and per unit |k| r above, go to the record (the host
  table's form). This is the built-ins' rule.
- **Sums** against `direct_sum` (and `direct_sum_yukawa`) in f64 on the inputs as rounded (the mapped ŷ): `fmm_rows`'
  FMM-shaped rows (levels 2, 9, 16, mapped neighbours, coincident pairs, leaves from 0 to three tiles + 1) at k̂ = 0.1,
  1, 10 + i and κ̂ = 1, real and complex charges: per target and part within 10⁻¹⁴ relative to Σ |q| e^{−Im(k) r}/r
  (φ̂) and Σ |q| (1 + |k| r) e^{−Im(k) r}/r² (ĝ), or twice the reference's own error on the same inputs where larger.
- **Bits**: splitting the rows into calls at any leaf boundary, and repeated launches, give the same bits; vector v of
  an m-vector launch (m = 3) equals the one-vector launch on vector v; `Cube` and `Plane` (and two tile widths) agree
  bit for bit; a launch adds into the values already in the output; a call without rows or entries moves nothing.
- **Coincident pairs**: a target at a source of its own leaf adds nothing (φ̂ and ĝ exactly as before).
- **Refusals**: f32, the `Cpu` layout, a store of the wrong size, a foreign buffer.

## Checks

`/verify` for `tetraleaf-kernels` (the locust lane): on the M6 fmt, Clippy (`--all-targets`, `--features cpu,metal`),
`cargo check --features cuda`, `cargo test -p tetraleaf-kernels` and `--features cpu --release` (the CPU runtime),
docs; on locust Clippy `cpu,cuda`, `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored`
and the workspace checks. No Metal run (f64 refused there; the Metal kernel tests are Laplace's, unchanged).

## Machine runs

locust: the CUDA tests (correctness; they decide the built-ins' rule on CUDA). No timed run.

## Constraints and risks

- Constraint 1: no Laplace kernel changes (one visibility change in `p2p.rs`, no code); Laplace's kernel tests unchanged.
- Constraint 4: real arithmetic on split planes, no complex type on the device.
- Constraint 8: f64 on the CPU runtime and CUDA; f32 refused (the f32 contract and A7/M17's phase bound are CH7.7's).
- Risk: the built-ins' accuracy at large arguments (θ up to 2¹⁰) on one backend; the rule above decides.
- Risk: the CPU runtime's cost of f64 sin, cos and exp in the tests' budget (no default test over 30 s): the pair test
  takes about 10⁵ pairs there, the CUDA test more.

## Results

The pair terms (207,750 per layout and gradient setting: real and complex charges, Yukawa; every term with
Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512), largest errors in u_T, potential / gradient:

| backend (machine) | layouts | \|k̂\| r < 1 | per unit \|k̂\| r, \|k̂\| r ≥ 1 | worst over its bound |
| --- | --- | --- | --- | --- |
| CPU runtime (M6) | cube 8, plane 4 × 1 | 5.64 / 9.30 | 4.33 / 6.52 | 0.273 / 0.248 |
| CUDA (locust's H100) | cube 64, cube 32, plane 2 × 32 | 5.64 / 9.30 | 5.16 / 6.52 | 0.273 / 0.248 |

against the contract's 32 / 66 and 12 / 12: the host kernel's measured range (simd-p2p.md §4.12's table: 7.1 / 9.6 and
6.9 / 7.2 in f64 on NEON). **The rule decides: CubeCL's `sin`, `cos` and `exp` are adopted** (within the contract on
both backends over the whole domain); no polynomial port. The sums: within 1.5·10⁻¹⁵ (φ̂) and 3.8·10⁻¹⁵ (ĝ) of the
term magnitudes on the CPU runtime, 1.9·10⁻¹⁵ and 4.9·10⁻¹⁵ on CUDA (bound 10⁻¹⁴). Every bit identity held on both.

## Runs

- The M6: `cargo test -p tetraleaf-kernels --features cpu --release` 92 passed, 3 ignored, 72.6 s (the Helmholtz tests
  3 s, 4.8 s after the review added the potential-only runs).
- locust: `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored` 178 passed on 0cd8f5bb
  and on 21c2ac65 (the review's potential-only runs: the same worst ratios); Clippy `cpu,cuda`; the workspace's Clippy
  and tests at opt-level 1 (1710 passed, 114 ignored).

## Self-review (subagent, 2026-12-13)

Taken: the potential-only variants checked against the reference (blocking: only their bits were tested); the
refusals of a foreign buffer and of stores of the wrong size; a minimum count of checked terms per path; an undamped
case in the bit identities; Yukawa's `damped` flag fixed off (two identical variants); the Panics docs and the SAFETY
comment's column bound; the CPU-layout refusal's output length. The docs' "adopted" now stands on both backends'
results. Left: several vectors on one layout only (the layouts agree bit for bit elsewhere), one split point per row.

## Pending runs

None.

## Open questions

None.
