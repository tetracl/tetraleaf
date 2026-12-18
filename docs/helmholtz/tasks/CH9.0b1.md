# CH9.0b1 The host FMM's dipole source type

Started 2026-12-12 on `tbetcke/h-ch9-0b1`. Roadmap: "CH9.0b The host FMM's dipoles" (the Mac lane, item 23),
split here into CH9.0b1 (this task: the library and its tests) and CH9.0b2 (the harness, the W1 and W3
matrix and FMM3D's dipoles). Proposal: §10 CH9.0 (D5's task), §1.2 (dipoles through C6.4's source-type
interface), §2 constraints 1, 2, 6 and 9; CONVENTIONS §3.15 "Dipole sources", "Level units", "Storage",
"Inputs and outputs" (version 5, CH9.0a).

## Goal

The Helmholtz FMM takes point dipoles, or a charge and a dipole at every source point, for real, complex
and imaginary k, through the source-type interface of Laplace's C6.4 (`SourceType`), on the host, on any
number of ranks and threads with the crate's determinism, the charges' outputs unchanged.

## Acceptance

The split of the roadmap's *Done when* ("the host FMM's dipole source type (the interface of Laplace's
C6.4) within ε on W1 and W3 for real, complex and imaginary k; FMM3D's dipoles as a check where it meets
its eps"): this task builds the source type and proves it on the small trees of the MPI tests (the direct
sum, the one-rank FMM, threads, the charges' path unchanged); CH9.0b2 runs W1 and W3 and FMM3D.

## Read first

- CONVENTIONS §3.15 "Dipole sources" (the kernel, the coefficients d · ∇, the stored forms, Yukawa's
  real form, "Level units": moments as d/r_s in a leaf, P2L scales them by r_t/r_s as it scales
  charges), "Storage" (dipoles take the charges' path: real moments as real charges), "Inputs and
  outputs" (moments as (Re d, Im d) or Re d with the real flag; their chunk layout is this task's, not
  versioned).
- Laplace's C6.4: `tetraleaf-exec/src/fmm.rs` "Dipoles", `SourceType`, `Sources`, `evaluate_sources`;
  `operator.rs` "Dipoles" (the frames of P2M, P2L, P2P with d̂); `pipeline.rs`'s `StrengthLayout` (d̂ =
  `T::from_f64(d.to_f64() / r)`).
- `tetraleaf_ref::helmholtz::{p2p, leaf}`'s dipole operators (CH9.0a).
- `tetraleaf-exec/src/helmholtz/{densities.rs, operator.rs, fmm.rs}`: the chunks, the leaf bodies
  (`p2m`, `p2l`, `p2l_yukawa`, `p2p`, `p2p_yukawa`), `evaluate_into`.

## Changes

`tetraleaf-exec` only (Helmholtz's paths; no Laplace file changes: `SourceType` is imported from
`operator` as it is):

- **`Densities`** gains the source type (`with_sources`, `sources()`; `SourceType::Charges` by default,
  so every existing `Densities::new` is unchanged). Dipoles carry one vector (m = 1). The source chunk
  (not versioned, CONVENTIONS §3.15 "Inputs and outputs"): u₀ … uₙ₋₁; then, with charges, the n points'
  charge columns as today (c per point: q, or Re q, Im q); then, with dipoles, the n points' moments,
  3c values per point, component by component with the parts inside (Re d_x, Im d_x, Re d_y, …; d_x,
  d_y, d_z for real moments), each in the leaf's units d̂ = d / r_s. So the charges' part is the
  charges-only chunk's, value for value, and every charge reader (the batched P2M, P2P's kernel)
  reads it unchanged. `source_point_size` = 3 + c (q + 3), `strengths()`, `moment_index`, and
  `check_sources` for the evaluation's input.
- **The leaf bodies** (`HelmholtzOperator`'s `Kernel`): each adds the leaf's charge terms as today
  (only with charges), then its dipole terms by `tetraleaf_ref::helmholtz`'s dipole operators, per
  source in point order, accumulating:
  - P2M in the leaf's unit frame, d̂ (`Densities::p2m_dipoles`: `leaf::p2m_dipoles`; real k with
    real moments through the complex sum's real plane, as the charges; Yukawa `p2m_dipoles_yukawa`
    per real column);
  - P2L at (ĉ(t|s), r̂(t|s)) with d̂ r̂(t|s) (`p2l_dipoles`, `p2l_dipoles_yukawa` per column);
  - P2P with the sources mapped into the target's units and d̂ r̂(s|t) (d̂ itself for s = t):
    `p2p::p2p_dipoles` per target (as the reference path of charges), `p2p_dipoles_yukawa` per
    column. There is no SIMD dipole kernel: `tetraleaf-simd` is Laplace's path (constraint 1), so a
    Helmholtz dipole kernel there is a question for sign-off (below), not this task.
  - Under `PlaneWaveRaise::M2l` the dipoles go through the same first-degree buffer as the charges.
  - Scratch: the moments of one leaf as complex and as real triples, sized at construction
    (`max_leaf_points`), empty without dipoles.
- **`HelmholtzFmmBuilder::sources(SourceType)`** (default `Charges`), with `charges(ChargeKind)` the
  real flag of both charges and moments; dipoles with more than one vector refused at build
  (`HelmholtzFmmError::Build(FmmError::InvalidSettings(SettingsError::SourcesWithVectors))`, Laplace's error).
- **`HelmholtzFmm::evaluate_sources(&HelmholtzSources)`** and `evaluate_sources_into`; `HelmholtzSources
  { charges: Option<Charges>, dipoles: Option<Dipoles> }`, `Dipoles::{Real(&[[T; 3]]), Complex { re,
  im }}`. The strengths packed point-major (c (q + 3) per source), forwarded, and laid into the chunks by
  the Helmholtz load: the charge columns copied, every moment value `T::from_f64(d.to_f64() / r_s)`
  (Laplace's rounding). `evaluate` on an FMM built for dipoles, and `evaluate_sources` with strengths
  of another type, kind or length, return `HelmholtzFmmError::Charges(DensityError::…)`, agreed on
  every rank. `evaluate`'s path for charges is untouched.
- Module docs (`helmholtz::fmm` "Dipoles", `densities` "The leaf chunks", `operator` "Dipoles"), crate
  `CLAUDE.md` one line in "Features", the root `CLAUDE.md` nothing.

## Tests that prove it

`tests/helmholtz/densities.rs` (no MPI): the chunk indices and sizes for each source type and kind;
`check_sources`' refusals; `Densities::new` unchanged.

`tests/helmholtz_fmm.rs` (the core MPI executable), a new `check_dipoles` over scenarios of
`helmholtz_common` (complex k with complex moments and rank 0 empty; real k with real moments; real k
with complex moments; the clusters with separate targets, so X and W lists; Yukawa with real and with
complex moments), each with `Dipoles` and `ChargesAndDipoles`:

1. **The direct sum** (`direct_sum_dipoles` plus `direct_sum` for the charges, f64, every rank's
   sources): relative ℓ2 of φ and ∇φ over every rank's targets, (a) at degree 20 on every level with
   Rotation (truncation below the operators' rounding: the bound 1e-9, the operators' exactness; 1e-7 after
   the data, "Results"), (b) at
   the scenario's degrees, within a bound per scenario: the charges' `ERROR_FACTOR` ε or `P8_BOUND` where
   it holds; where it does not, the measured error times 10 named in the test with the measured value,
   and the gap reported to CH9.0b2 (whose question it is).
2. **Charges unchanged**: an FMM built for `Charges` gives `evaluate_sources(charges only)` =
   `evaluate` bit for bit, and its output equals the output before this task (the existing checks run
   unchanged).
3. **Linearity**: `ChargesAndDipoles` within 1e-13 (relative ℓ2) of the `Charges` FMM's output plus the
   `Dipoles` FMM's on the same points.
4. **Real moments**: on real k the real path (real multipole) within 1e-14 (1e-13 after the data,
   "Results") of complex moments with Im d = 0 on the complex path; on Yukawa the same.
5. **Determinism**: 2 threads bit for bit one; on P ranks the one-rank FMM over the union in rank
   order bit for bit (`check_one_rank` with sources).
6. **The defaults** (`HelmholtzFmmBuilder::new` with the domain only: Auto, the near rules, pruning on
   Yukawa and complex k, the form where the rule takes it) with dipoles on one scenario per kind of k,
   within the bound of 1(b).
7. **PlaneWaveRaise::M2l** at ε = 10⁻⁸ on one scenario with waves (leaf operators below the level's
   degree), within the bound of 1(b).
8. **Errors**: `evaluate` on a dipole FMM, `evaluate_sources` with missing or extra strengths, another
   moment kind, a wrong length on one rank (agreed: `Charges` there, `OtherRank` elsewhere), dipoles with
   two vectors at build.

## Checks

`cargo fmt --all`; `cargo clippy -p tetraleaf-exec --all-targets -- -D warnings`; `cargo test -p
tetraleaf-exec` (opt-level 1 target dir); `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps -p
tetraleaf-exec`; the Helmholtz MPI executables at 2 and 4 ranks (`run-mpi-tests.sh`); `/verify` (Mac
lane: on the M6). No timed run.

## Machine runs

None (CH9.0b2 runs W1 and W3; no timing).

## Constraints and risks

- Constraint 1: no Laplace file changes; `SourceType` and `SettingsError::SourcesWithVectors` reused
  as they are. The charges' Helmholtz path keeps its bits (test 2 and every existing check).
- Constraint 2: the dipole terms run in the leaf bodies in a fixed order; tests 5.
- Constraint 9: nothing reads the machine for dipoles (the reference operators everywhere).
- Risk: dipoles at the charges' degrees may miss ε (Laplace's C6.4: 30–150× the charge error at the
  same p). This task measures it on the small trees; CH9.0b2 decides on W1 and W3, with a degree term
  for dipoles as a question for sign-off if needed.
- Risk: the near rules (V, W and X conversions) and the work cut price P2P by the charge kernel; with
  the reference dipole P2P they misprice dipoles' time, never their output (a converted pair is exact).
  Times are CH9.1b's.

## Results

All on the M6 (the Mac lane), 2026-12-12; accuracy and bits only, nothing timed.

The dipole errors against the direct sum (relative ℓ2 over every rank's targets, φ and ∇φ; one rank; the same at
2 and 4 ranks, where the one-rank FMM over the union holds bit for bit):

| scenario | moments | Rotation at its degrees | degree 20 | the defaults |
| --- | --- | --- | --- | --- |
| cube, kD = 20 + 2i, ε = 10⁻³ | complex | 7.60e-5, 1.54e-5 | 7.53e-9, 4.48e-9 | 3.59e-6, 9.17e-7 |
| cube, kD = 20 + 2i, p = 8 | complex | 2.55e-4, 5.45e-5 | 1.20e-8, 9.12e-9 | |
| clusters, kD = 20, p = 8, separate targets | real (real k) | 3.79e-5 (with gradients: ∇φ 6.88e-6) | 7.06e-9 (∇φ 5.85e-9) | |
| cube, kD = 1, ε = 10⁻³ | complex | 7.33e-5, 1.63e-5 | 9.78e-9, 6.38e-9 | |
| Yukawa cube, κD = 1, ε = 10⁻³ | real | 7.06e-5, 1.23e-5 | 6.11e-9, 2.79e-9 | |
| Yukawa clusters, κD = 30, ε = 10⁻⁶, separate targets | complex | 1.90e-7 | 9.38e-9 | 1.45e-10 |
| sphere, kD = 30, ε = 10⁻³ | complex | | | 4.18e-7, 1.13e-8 |
| cube, kD = 20 + 2i, ε = 10⁻⁸, `PlaneWaveRaise::M2l` (1 level below its degree) | real | 4.72e-10, 2.67e-10 | | |

The rows are the `Dipoles` FMM's; `ChargesAndDipoles` gives the same to three digits (the dipoles' field dominates the
norm). Every case is within the charges' bound (`ERROR_FACTOR` ε, `P8_BOUND`), at most 0.19 ε (Yukawa at 10⁻⁶), so
the tests use those bounds. The sum of the charges' FMM and the dipoles' agrees with both's to 3.7e-16–6.6e-16; real
moments on the real path against complex ones with Im d = 0 to 0 (Yukawa, real k's dipoles) and 4.5e-17 (real k with
charges and dipoles); 2 threads bit for bit.

Deviations from the plan's readings, after the data:
- Degree 20's bound: the plan expected truncation below rounding and named 1e-9; the trees' truncation at p = 20 is
  4.5e-9–1.2e-8 (the cube at kD = 20 + 2i), so the bound is 1e-7 (`P20_BOUND`), 8× the largest. A moment in the
  wrong units errs by O(1), which is what the check is for.
- Real moments' tolerance: the plan named 1e-14, the test 1e-13 (`REAL_TOLERANCE`), with the measured differences
  at 0 and 4.5e-17.
- The charges unchanged (test 2) is shown by `main`'s `helmholtz_accuracy` against the branch's on CHA.7a2's
  checksum stages (`tools/helmholtz/tasks/cha-7a2-runs.sh … 1 1 complex yukawa trees real`, then `cha-7a2-compare.py`):
  every file equal, 476 rows and 53 checksums (complex k with pruning off and on, Yukawa with `Chosen`'s second plan in
  108 cells, W2 and W3, real k under the defaults), besides `evaluate_sources(charges)` = `evaluate` bit for bit.

The self-review (a subagent on the plan, §2 and the branch) found no implementation bug; taken from it: the raise
check asserts a level ran below its degree (one did), the clusters again with gradients (real k's real multipole's
∇φ), "missing strengths" at the FMM (charges alone on dipoles, dipoles alone on both), `strengths` = `columns` for
charges with three vectors, four stale doc lines, and the plan's two bounds annotated. Not taken: f32's rounding of the
moments' load (f64 only, as the plan).

The test executables' times (opt-level 1, one rank, the M6 loaded by the other lanes): `helmholtz_fmm` 21.4–25.7 s (9 s at
CHA.8a; the dipole checks about 15 s of it); at 2 and 4 ranks 18.0–22.5 and 16.5–25.0 s.

## Pending runs

None.

## Open questions

#340's question, signed off 2026-12-12 (the user: "Q1 as recommended"):
1. A SIMD dipole P2P for Helmholtz in `tetraleaf-simd` (constraint 1's path): CH9.0c, off the list; CH9.1b's
   dipole rows labelled as the reference P2P's.
