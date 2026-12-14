# CH7.2b2 The device P2P kernels for dipoles

Started 2026-12-14 on `tbetcke/h-ch7-2b2`. Roadmap: CH7.2b (split on 2026-12-13 into CH7.2b1 and CH7.2b2), CH7.2b2.
Proposal: §10 CH7.2; §2 (constraints 1, 4, 6, 8), §5.7, §6.5 ("P2P", "Precision"); CONVENTIONS §3.13 ("Device
kernels", "Dipoles"), §3.15 ("Dipole sources"); docs/helmholtz/tasks/CH7.2b1.md (the charge kernels).

## Goal

The dipole half of the Helmholtz and Yukawa device P2P: sources with dipole moments (alone, or with a charge at
every point) on CH7.2b1's kernels and layouts, per source leaf its charges first and then its moments (as Laplace's
Phase 6 T8d), within a contract stated here against `tetraleaf_ref::helmholtz::p2p::p2p_dipoles`, for
`tetraleaf-exec` to launch in CH7.2c.

## Acceptance (proposal §10, verbatim)

CH7.2: "an accuracy contract as the host's; cost per pair against the host and Laplace's device P2P". The cost per pair
is CH7.6's (the plan to H9.G, decision 11). CH7.2b's dipole items, from the roadmap: "the dipole kernels (charges then
moments per source leaf, as Laplace's T8d; CH7.2a's question 1, the user, 2026-12-13: "Device dipole kernels too"),
GPU layouts only (CH7.5f's note), f64 only (f32 refused, its contract CH7.7's)"; *Done when* "the dipole terms within a
contract stated in the plan against `tetraleaf_ref::helmholtz::p2p::p2p_dipoles`, the order and vector identities bit
for bit, on the CPU runtime and CUDA". The sums, as for charges, within 10⁻¹⁴ of `direct_sum_dipoles` (or twice the
reference's error).

## The contract (stated before the runs)

The host has no dipole kernel (the host operator runs the reference per target, CH9.0b1), so there is no host
contract to restate. The contract joins the two contracts it sits between: Laplace's device dipole kernel's
constants (CONVENTIONS §3.13, "Device kernels", dipoles: 32 u_T for φ̂, 176 u_T for ĝ), which this kernel becomes at
k̂ = 0, and the Helmholtz charge kernel's slope in |k̂| r (12 u_T per unit, simd-p2p.md §4.12; CH7.2b1 measured
4.3–5.2 for φ̂ and 6.5 for ĝ), the phase error that multiplies every part of a dipole term as it does a charge term.
Per pair, against `p2p_dipoles` (`p2p_dipoles_yukawa`) in f64, with d_t = r̂(s|t) d̂ the moment in the target's units
and |d_t| its Euclidean norm (√Σₖ |d_t,ₖ|²):

- each part of φ̂ within **(32 + 12 |k̂| r) u_T** relative to |d_t| (1 + |k̂| r) e^{−Im(k̂) r}/r²;
- each part of each component of ĝ within **(176 + 12 |k̂| r) u_T** relative to |d_t| (1 + |k̂| r)² e^{−Im(k̂) r}/r³;

on the kernel domain of §3.13 (2⁻¹⁰⁸ ≤ r² ≤ 2⁷) for Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512, the charges' range. The
magnitudes are the term's (|w| ≤ r, |1 − ik̂r| ≤ 1 + |k̂| r, |k̂²r² − 3 + 3ik̂r| ≤ 3 (1 + |k̂| r)²). **Reading:** the
largest error over its bound over every term of the domain, every layout, both gradient settings, real and complex
moments and Yukawa, on each backend, at most 1. A miss is not met by widening the bound: the PR then asks, with the
measured maxima. The CubeCL built-ins stay (CH7.2b1's rule decided them on the same domain); a miss traced to them
reopens that rule as a question.

## Read first

- `tetraleaf-kernels/src/helmholtz_p2p.rs` (CH7.2b1's kernel and wrapper), `src/p2p.rs`'s
  `p2p_dipole_tiled_kernel` (Laplace's dipole tiles: the charge stage, then the moment stage staged as ŷ and r̂ d̂).
- `tetraleaf_ref::helmholtz::p2p` ("Dipoles": `DipoleTerm`, `YukawaDipoleTerm`), `tetraleaf-exec`'s
  `HelmholtzOperator::p2p` and `p2p_yukawa` (the moments times r̂(s|t), charges before dipoles, Yukawa per column),
  `helmholtz::densities` ("Dipoles": the chunk layout).
- `tetraleaf-kernels/tests/kernels/p2p/helmholtz.rs` (CH7.2b1's harness), `tests/kernels/p2p/dipoles.rs`
  (Laplace's dipole tests: the order identity).

## Changes

`tetraleaf-kernels` only: `src/helmholtz_p2p.rs`, its tests, its `CLAUDE.md` rule. No Laplace file changes
(`p2p.rs`, `sources.rs` and Laplace's kernels unchanged; `SourceKind` reused as it is).

- `HelmholtzP2pInputs` gains `source_kind: SourceKind` (`Charges`, `Dipoles`, `ChargesAndDipoles`), as Laplace's
  `P2pInputs`. The source chunk is `helmholtz::densities`' (CONVENTIONS §3.15, "Storage"): per leaf of n points the n
  triples, then with charges the n points' w charge columns, then with dipoles the n points' moments, 3w values each
  (point j, component a, column or part v at 3n + q w n + 3w j + w a + v, q = 1 with charges), where w is the charge
  columns of the path: c (1 real, 2 complex) on the complex path, whose launches with dipoles have one vector
  (asserted, as Laplace's), and Yukawa's w columns, column v's moments its own real triples (the host's
  `moment_column`). 3 + q w + 3 w values per point.
- A kernel of its own for dipole sources, `helmholtz_dipole_tiled_kernel`, with the charge kernel's rows, groups,
  tiles and order: per entry of a row first the leaf's charges (if any: the charge stage of `helmholtz_tiled_kernel`
  operation for operation, staged in the same tile arrays) and then its moments, staged as ŷ and r̂ d̂ (exact, a power of
  two; d̂ for the leaf itself). The charge kernel is unchanged. The tile holds 3 + 6 values per source (complex
  moments), checked against the device's shared memory in the wrapper (`P2pLayout::check_sources` checks Laplace's
  6; the wrapper adds the 9-array check itself, without touching `p2p.rs`).
- The moment arithmetic per pair, the reference's term (`DipoleTerm`) in the device rules of §3.13 (ŷ and the
  coincident rule as for charges; every result that must be pinned an explicit `fma`; never r⁻⁵), with w = u_t − ŷ,
  d = d_t (parts dᵣ, dᵢ), m = Im(k̂) r:

  ```text
  r² = fma(w₂, w₂, fma(w₁, w₁, w₀ w₀));  ρ = select(r² == 0, 0, inverse_sqrt(r²));  r = r² ρ;  ρ₂ = ρ ρ;  ρ₃ = ρ ρ₂
  s = fma(d₂, w₂, fma(d₁, w₁, d₀ w₀))   (each part; sᵢ = 0 for real moments)
  θ = Re(k̂) r;  (sn, cs) = (sin θ, cos θ);  damped: E = exp((−Im k̂) r), e = (E cs, E sn), f = fma(Im k̂, r, 1);
                                            undamped: e = (cs, sn), f = 1
  u = (1 − ik̂r) e:  uᵣ = fma(θ, eᵢ, f eᵣ);  uᵢ = fma(−θ, eᵣ, f eᵢ)       (f eᵣ is eᵣ when undamped)
  φ:  P = s u (complex product, fmas as the charges'), φ = fma(P, ρ₃, φ) per part
  ĝ:  c = k̂²r² − 3 + 3ik̂r:  cᵣ = fma(θ, θ, −fma(m, m, 3 f)), cᵢ = θ fma(2, m, 3)   (undamped: fma(θ, θ, −3), 3θ)
      B = (s c) ρ₂;  G = B e;  ĝₖ = fma(ρ₃, fma(G, wₖ, u dₖ), ĝₖ) per part (u dₖ a complex product by fma)
  Yukawa (real, column v):  E = exp((−κ̂) r);  f = fma(κ̂, r, 1);  u = f E;  φ = fma(s u, ρ₃, φ);
      c = −fma(m, m, 3 f);  G = ((s c) ρ₂) E;  ĝₖ = fma(ρ₃, fma(G, wₖ, u dₖ), ĝₖ)
  ```

  A lane with r² = 0 adds zeros (ρ = ρ₃ = 0, s = 0, everything finite). At k̂ = 0 the terms are Laplace's
  (s ρ³ and ρ³ (dₖ − 3 s ρ² wₖ)) to rounding.
- f32 and the `Cpu` layout refused as for charges; a dipole launch on the complex path with more than one vector
  panics (the wrapper's precondition).

No convention, dependency or `tetraleaf-plan` change.

## Tests that prove it

`tests/kernels/p2p/helmholtz/dipoles.rs` (a module of `helmholtz.rs`, its harness with moments added), f64, on the CPU
runtime (`tests_on!(cpu: …)`, CI) and CUDA (`tests_on!(cuda: …)`, ignored, locust), on `Cube` and `Plane` (every GPU
layout `layouts` gives); every test prints the device and its worst errors:
- **Pair terms** against `p2p_dipoles` (`p2p_dipoles_yukawa`) in f64: one source and one target per row (the leaf
  itself; the mapping d_t = r̂ d̂ is the sums' FMM rows', since an O(1) frame centre cannot hold r near 2⁻⁵⁴: an
  amendment while writing the tests, before any run), r² log-uniform over 2⁻¹⁰⁸ … 2⁷, moment
  components with 2⁻²⁰ ≤ |dₖ| ≤ 1 and random signs (zeros one time in 64, and whole zero moments), at the CH7.2b1 grid
  of k̂ (Re k̂ ∈ {0, 10⁻³, 1, 30, 300, 1000} × Im k̂ ∈ {0, 0.1, 10, 100}, with 10 + 10i and 100 + 100i, and Yukawa at κ̂ ∈ {10⁻³, 0.1, 10, 100}),
  real and complex moments, potential only and with gradients: every term within the contract above; the maxima, at
  |k̂| r < 1 and per unit |k̂| r above, go to the record. A zero moment gives an exact zero term.
- **Sums** against `direct_sum_dipoles` (`direct_sum_dipoles_yukawa`), plus `direct_sum` for the charges with both
  kinds, in f64 on the inputs as rounded (the mapped ŷ, the moments times r̂): `fmm_rows`' FMM-shaped rows (levels 2,
  9, 16, mapped neighbours on three levels, coincident pairs, leaves from 0 to three tiles + 1) at k̂ = 0.1, 1, 10 + i
  and κ̂ = 1 (two columns), real and complex, `Dipoles` and `ChargesAndDipoles`: per target and part within 10⁻¹⁴
  relative to the sum of the term magnitudes (the contract's, plus the charges' Σ |q| e^{−Im(k̂) r}/r and
  Σ |q| (1 + |k̂| r) e^{−Im(k̂) r}/r²), or twice the reference's own error (`p2p` over the charges and `p2p_dipoles` over the moments, summed apart
  and added: an estimate of the allowance, not the kernel's interleaved order) where larger.
- **Order** (bits): charges and dipoles in one launch equal, entry by entry, the charge launch (`Charges`, CH7.2b1's
  kernel) of that entry and then the dipole launch (`Dipoles`) of it, from random initial outputs, potential only and
  with gradients, on the complex path (real and complex, damped and undamped) and Yukawa: the charge stage is the
  charge kernel's bits.
- **Bits**: each row's entries split over two launches, repeated launches, every layout against the first (and the
  two tile widths a backend gives), Yukawa's column v of a two-column launch against the one-column launch on column
  v, on `Dipoles` and `ChargesAndDipoles`.
- **Coincident pairs and empty calls**: a target at a source of its own leaf (with charge and moment) leaves the
  output's bits unchanged; a call without rows or entries moves nothing.
- **Refusals**: f32, the `Cpu` layout, a store of the wrong size for the source kind, more than one vector with
  dipoles on the complex path (each panic identified by its message), and a cube layout whose tile fits 6 arrays but
  not the dipole kernel's 9 where the device has one (neither the CPU runtime, 12 units and 96 KiB on the M6, 72 and
  64 KiB on Grace, nor CUDA, 1024 units and 227 KiB, has: the test says so).
- CH7.2b1's tests unchanged but for the new field (`source_kind: SourceKind::Charges`), passing as before.

## Checks

`/verify` for `tetraleaf-kernels` (the locust lane): on the M6 `cargo fmt --all`, Clippy (`--all-targets`, without
features and with `cpu,metal`), `cargo check --features cuda`, `cargo test -p tetraleaf-kernels` and `--features cpu
--release` (the CPU runtime), docs `-D warnings`; on locust Clippy `cpu,cuda`, `cargo test -p tetraleaf-kernels
--release --features cpu,cuda -- --include-ignored` (the CUDA tests decide the contract on CUDA), and the workspace's
Clippy and tests. No Metal run (f64 refused there; Metal's kernel tests are Laplace's and unchanged).

## Machine runs

locust: the CUDA tests (correctness). No timed run.

## Constraints and risks

- Constraint 1: no Laplace code changes (`p2p.rs`, `sources.rs` unchanged); Laplace's kernel tests pass unchanged.
- Constraint 4: real arithmetic on split planes. Constraint 8: f64 on the CPU runtime and CUDA; f32 refused (CH7.7).
- Risk: cancellation in cᵣ = θ² − m² − 3 − 3m near θ ≈ m on damped k̂; bounded relative to (1 + |k̂| r)², which the
  contract's magnitude carries. The pair test adds k̂ = 10 + 10i and 100 + 100i to CH7.2b1's grid for it.
- Risk: the test budget on the CPU runtime (f64 sin, cos and exp; four new comptime families); the pair test
  takes about 2 × 10⁵ terms per layout, as CH7.2b1's.

## Results

The pair terms (221,328 per layout and gradient setting: real and complex moments on the complex path and Yukawa's
real moments; every term with Re(k̂) r ≤ 2¹⁰ and Im(k̂) r ≤ 512), largest errors in u_T, potential / gradient:

| backend (machine) | layouts | \|k̂\| r < 1 | per unit \|k̂\| r, \|k̂\| r ≥ 1 | worst over its bound |
| --- | --- | --- | --- | --- |
| CPU runtime (M6; Grace the same) | cube 8, plane 4 × 1 | 7.91 / 32.42 | 4.99 / 8.35 | 0.247 / 0.194 |
| CUDA (locust's H100) | cube 64, cube 32, plane 2 × 32 | 7.91 / 32.42 | 5.01 / 8.35 | 0.247 / 0.194 |

against the contract's 32 / 176 and 12 / 12: **within the contract on both backends** over the whole domain (the
reading stated before the runs). The sums (9 paths, dipoles alone and with charges; worst error relative to the
magnitude sum, the maximum over every target and part, including those the reference's own error allows):

| backend | φ̂ | ĝ, the terms' bounds (asserted, ≤ 10⁻¹⁴) | ĝ, the plan's first reading |
| --- | --- | --- | --- |
| CPU runtime (M6, Grace) | 2.3·10⁻¹⁵ | 5.3·10⁻¹⁵ | 2.0·10⁻¹⁴ |
| CUDA | 3.7·10⁻¹⁵ | 4.3·10⁻¹⁵ | 1.4·10⁻¹⁴ |

(Deviations, below.) The identities: on CUDA every one bit for bit (the per-entry order of charges then moments, the
split rows, repeated launches, every layout against the first, Yukawa's columns); on the M6's CPU runtime every one
bit for bit; on Grace's CPU runtime the repeated launches, the split rows, the per-entry order and the columns bit for
bit, the plane layout against the cube layout within 3.5 u_T of the largest value (up to 857 of 960 values differing,
the documented AArch64 fma split; Deviations). The x86 CPU runtime (CI's `run-tests-kernels`, where `fma_may_split` is
false) holds every identity bit for bit or fails. Coincident pairs and empty calls left the output's bits unchanged,
and every refusal fired with its message on both backends; the 9-array shared-memory refusal is reachable on neither
(the CPU runtime: 12 units per cube and 96 KiB on the M6, 72 and 64 KiB on Grace; CUDA: 1024 units, 227 KiB).

## Runs

- The M6: `cargo test -p tetraleaf-kernels --features cpu --release` 98 passed, 3 ignored, 55 s (the six dipole tests
  9–21 s together with the other tests of the filter running in parallel; none near the 30 s limit); without features
  86 passed.
- locust: `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored` 190 passed on 570c2a1e
  (523 s, the CUDA and the ignored CPU tests); Clippy `cpu,cuda`. On 570ca447 (the self-review's fixes): the 24
  Helmholtz kernel tests with `cpu,cuda` including the ignored (81 s; Grace's layouts 1,390–1,999 values within
  `SPLIT_ULPS` per kind, the order 0, CUDA 0 everywhere), Clippy `cpu,cuda`, and `/verify`'s workspace checks: fmt,
  Clippy (default, examples, `--workspace --all-targets`), docs `-D warnings`, `cargo test` and `cargo test --workspace`
  at opt-level 1 (1,710 passed, 114 ignored).

## Deviations

- **The sums' measure for ĝ (changed after the data).** The plan read the sums relative to "the contract's"
  magnitudes, Σ |d| (1 + |k̂| r)² e^{−Im(k̂) r}/r³ for ĝ. That normalisation is the contract's scale, not a bound of the
  term: at |k̂| r → 0 the term is (d − 3 (d · w) w/r²)/r³, up to 4 |d|/r³. CH7.2b1's sums measure was each term's own
  bound (|q| (1 + |k̂| r) e^{−Im(k̂) r}/r² for charges). The first run (M6, CPU runtime) failed one target by 5 %:
  1.84·10⁻¹⁰ against 1.75·10⁻¹⁰ (relative 1.05·10⁻¹⁴, k̂ = 0.1, complex moments with charges, cube layout). The test
  now asserts against the terms' bounds Σ |d| (|1 − ik̂r| + |k̂²r² − 3 + 3ik̂r|) e^{−Im(k̂) r}/r³ (the charges' as
  before) and prints the worst error under the plan's first reading too (Results). PR question 1 asks to accept the
  corrected measure. Laplace's dipole sums allow 10⁻¹³ in f64 relative to Σ |d_t|/r³ (`tests/kernels/p2p/dipoles.rs`).
- **The shape identities on the AArch64 CPU runtime.** The first locust run failed `invariance_and_layouts` on the
  CPU runtime on Grace: the plane layout against the cube layout, 189 of 240 values differing in their bits (dipoles,
  k̂ = 10 + i, potential only); the repeated launch and the split rows of each layout were bit for bit there. That
  is the crate's documented effect (CH7.5f; `tetraleaf-kernels/CLAUDE.md`, "Arithmetic": LLVM may split an explicit
  `fma` in a vectorised loop on the CPU runtime on AArch64), and the crate's rule holds launches of different shapes
  to each other within `SPLIT_ULPS` there (`fma_may_split`, `assert_same_or_split`). The dipole tests now apply that
  rule to the comparisons of different shapes (the layouts, split rows, the per-entry order, Yukawa's columns); a
  repeated launch stays bit for bit everywhere, and every identity stays bit for bit on x86 and the GPUs. The plan
  had not named the rule; CH7.2b1's tests passed on Grace bit for bit and keep their strict checks.

## Pending runs

None (CI's `run-tests-kernels` runs the x86 CPU runtime's strict identities on the PR).

## Open questions

1. The sums' measure for ĝ (Deviations): accept the terms' bounds Σ |d| (|1 − ik̂r| + |k̂²r² − 3 + 3ik̂r|) e^{−Im(k̂) r}/r³
   at 10⁻¹⁴ (recommended; the analogue of CH7.2b1's measure; worst 5.3·10⁻¹⁵), or keep the plan's first reading and
   raise its tolerance to Laplace's dipole 10⁻¹³ (worst 2.0·10⁻¹⁴ there).
   Signed off 2026-12-14: "Accept the term bound (Recommended)". The test stays as it is.
