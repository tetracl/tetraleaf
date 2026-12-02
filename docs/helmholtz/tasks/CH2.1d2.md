# CH2.1d2 The exponential M2L for k = iκ

Started 2026-12-02 on `tbetcke/h-ch2-1d2`. Roadmap: CH2.1d2, the second part of CH2.1d (item 15 of
the priority list, Yukawa on the host; split on 2026-12-01 at CH2.1d1). Proposal: §10 CH2.1 (the
parent); §2 (constraints 1, 2, 5, 6, 9); §5.3 ("Exponential (plane-wave) M2L"); §5.5 ("every strategy
of Section 5.3 applies in real arithmetic"); §6.4. CONVENTIONS §3.15 ("Exponential M2L", "Yukawa's
real form").

## Goal
Run Yukawa's exponential M2L under `HelmholtzM2l::PlaneWave`: FMM3D's quadratures at κ_l = iκ̂ w_l, a
level's real multipole in and real local out, held against RCR per pair and against Rotation in the
FMM; or the measured reason to leave it out.

## Acceptance (the roadmap's *Done when*; proposal §10 CH2.1 is the parent)
"the quadratures for κ_l = iκ̂ w_l on the levels Yukawa keeps after pruning (FMM3D's tables where
`domain_of` covers the imaginary axis, CH1.4's R12 on FMM3D's imaginary zk read first) and a one-plane
real path of the pair chain, each against RCR within 3× the stated error on every domain the levels
reach, and the FMM under `PlaneWave` within `PLANE_WAVE_RATIO` of Rotation's error; or the measured
reason to leave it out (pair and FMM evidence both, H6 gate §7)."

## Read first
- CH1.4's R12 (progress 2026-10-28): `hfmm3d` with imaginary zk misses its eps at κD 50–300 and
  eps ≤ 10⁻⁹ by up to 12,000×; the hypothesis there is FMM3D's decay cut-off leaving an M2L level with
  Im(k) w ≳ 12 active. That is FMM3D's whole FMM, not its quadrature tables: this task measures the
  tables themselves per domain against RCR, and the FMM against Rotation, so R12 is a warning about
  strongly damped levels, which the pair test covers to Im κ = 12π (the tables' edge) and the FMM's
  pruning (θ_D, CH2.3c) mostly removes.
- `tetraleaf-tables/src/helmholtz/plane_wave/{quadrature,pair,merge}.rs`; `tests/helmholtz/plane_wave_pair.rs`
  (`pair_error`, `check_fmm3d`), `plane_wave_merge.rs`, `m2l_store.rs`, `parts.rs`.
- `tetraleaf-exec/src/helmholtz/{operator.rs (wave_levels, yukawa_serves, select_tables,
  multipole_columns, local_columns), operator_plane_wave.rs, fmm.rs (YukawaM2l)}`;
  `tests/helmholtz/plane_wave.rs`, `tests/helmholtz_fmm.rs` (`check_plane_wave`, `check_yukawa`,
  `check_errors`); `tetraleaf-validate/tests/helmholtz_accuracy.rs` (`PLANE_WAVE_RATIO` 1.1).

## The mathematics (no convention changes)
With k = iκ, κ_l = 2k̂_l = 2iκ̂_l lies on the imaginary axis, Re κ = 0, in FMM3D's first column of
domains (Re κ ∈ [0, 0.02), Im κ to 12π: 19 domains per precision). Both node maps give real nodes:
type 1 (Im κ ≥ π/2) λ = √(x² + |κ|²), t = x, weight w x/λ; type 2 (Im κ < π/2, a = Re κ = 0)
λ = 100x + |κ|, t = √(λ² − |κ|²), weight 100 w. The factor Pₖ(n, m) = i⁻ⁿ cₙₘ 𝒫̄ₙᵐ((s/κ) iλ, (s/κ) t; s²)
has (s/κ) iλ real and (s/κ) t imaginary, so Pₖ(n, m) = i⁻ⁿ (−i)ᵐ × real.

Yukawa's real form (CONVENTIONS §3.15) stores M̂^Y = i⁻ⁿ M̂ and L̂^Y = iⁿ L̂ of the same field. So the
complex chain at k = iκ with M̂ = iⁿ M̂^Y gives L̂, and L̂^Y = iⁿ L̂: fold iⁿ into the level's outgoing and
incoming factors (Pₖ's i⁻ⁿ cancels: the factors are cₙₘ 𝒫̄ₙᵐ times the weights, exactly, no rounding
added) and keep the real part of the local. The modes, waves, shifts and sums stay complex as they
are. One real multipole plane in, one real local plane out: Yukawa's real path through the existing
complex waves. Not halved: the waves of a real path are conjugate-symmetric in α (X(α + π) = X̄(α)),
which could halve them where Nₖ is even, as §3.14 halves Laplace's; that is a cost question for
CH2.1d3, if Auto takes the waves at all (recorded as an open question, not built here).

## Changes
`tetraleaf-tables` and `tetraleaf-exec`, their Helmholtz modules only; `tetraleaf-validate`'s tests and
harness only where Yukawa is refused under the waves.

- `tetraleaf_tables::helmholtz::plane_wave::pair`: `LevelLayout::new` (and `PlaneWaveLevel::{new,
  from_nodes}`) accept k̂ = iκ̂ (Re k̂ = 0, Im k̂ > 0), folding iⁿ into both factor tables;
  `PlaneWaveLevel::{is_yukawa, local_planes}` (1 on Yukawa, else 2); `add_local_from_sums` and
  `add_local_from_frame` write `local_planes` planes (one: the real part alone); `rotate_multipole`
  and `outgoing_modes` refuse two multipole planes on Yukawa; `m2l` writes `local_planes` planes;
  the scratch's frame local sized by them. Real and complex k unchanged (the code paths with two
  planes untouched; the tables' hashes and `Debug` text `main`'s).
- `merge`: `select` serves Re k̂₀ = 0 (Im > 0); `MergeLevel`, `PlaneWaveM2l` follow from the level.
- `tetraleaf-exec`: `wave_levels` gives Yukawa its levels under `PlaneWave` (Auto on Yukawa stays
  Rotation until CH2.1d3); `yukawa_serves` and `HelmholtzFmmError::YukawaM2l` go (no setting is
  refused any more); the plane-wave level call and pair body take `multipole_columns` and
  `local_columns` (one plane per real charge column on Yukawa); its scratch's locals by the local
  planes. Module docs ("Yukawa", "M2L"), crate `CLAUDE.md`s.
- No convention, no dependency, no `tetraleaf-plan` change, no Laplace path, no default changed
  (Auto on Yukawa stays Rotation).

## Tests that prove it
Pair evidence (`tetraleaf-tables/tests/helmholtz/plane_wave_pair.rs`; `pair_error`'s measure: Σ|q| = 1
point charges in the source box, P2M in stored form, both locals by L2P at the 27 points of the target
box, the largest |Δ| in box widths; RCR is Yukawa's `HelmholtzTables::m2l`, P2M and L2P
`tetraleaf_ref`'s `p2m_yukawa`, `l2p_yukawa`):
- `yukawa_against_rcr_with_fmm3ds_quadratures` (debug): every precision on levels whose κ_l covers
  both node maps (Im κ < π/2 and ≥ π/2) and a strongly damped domain, offsets 7 apart: within
  `CHAIN_BOUND` (3) × the stated error.
- `yukawa_against_rcr_on_every_domain` (ignored, release): each of the 19 imaginary-axis domains at
  iprec 1–3, κ_l at the domain's centre and near both of its corners, every offset and direction,
  at `resolved`'s degrees: within 3× the stated error, the ratios printed (the report's table).
- `yukawa_waves_are_the_complex_chain_folded`: the Yukawa level's up waves of M̂^Y equal the complex
  formula's waves of iⁿ M̂^Y (`up_waves_represent_the_multipole`'s check on Yukawa: the waves evaluated
  against the multipole's field at points above the box), and the local's discarded imaginary part
  is round-off.
- The refusals: two multipole planes on Yukawa; Re k̂ = 0 with Im k̂ = 0.
- `m2l_store.rs`, `parts.rs`: the Yukawa waves cold and warm in a store and on the reversed
  three-thread map bit for bit `build_on` serial; `print_the_hashes` unchanged for real and complex k.
Operator (`tetraleaf-exec/tests/helmholtz/plane_wave.rs`):
- Yukawa's precisions per level under the rule and named (a level beyond Im κ = 12π keeps RCR), the
  pair body bit for bit `PlaneWaveLevel::m2l` with one plane per column, complex charges as two real
  vectors bit for bit; Auto on Yukawa takes no waves.
FMM (`tests/helmholtz_fmm.rs`, 1, 2 and 4 ranks):
- `check_yukawa_plane_wave` on Yukawa's scenarios (the κD = 0.01 cube, the κD = 30 clusters with
  complex charges, one strongly damped case): the direct sum, within `PLANE_WAVE_RATIO` of
  Rotation's errors, against the pair path within `PLANE_PAIR_TOLERANCE`, 2 threads and the one-rank
  FMM bit for bit, two vectors each the one-vector FMM, 10⁻⁷ with raised levels.
- `check_errors`: no Yukawa refusal left.
- `tetraleaf-validate` `tests/helmholtz_accuracy.rs`: a Yukawa case under PlaneWave within
  `PLANE_WAVE_RATIO` of Rotation.

## Checks
`/verify` (fmt, Clippy default and workspace, also `+stable`; tests at opt-level 1, the MPI list at 2
and 4 ranks; docs); `cargo test -p tetraleaf-tables --release -- --ignored yukawa`; `cargo test -p
tetraleaf-exec --test helmholtz`.

## Machine runs
Kathleen, accuracy only (one `singlenode` job per stage, 1 × 40), `tools/helmholtz/ch2-1d2-runs.sh`:
- `accuracy`: CH2.1b's 114 cases (W1, W3, W4's four at 10⁵; κD 10⁻²–10³; 10⁻³, 10⁻⁶, 10⁻⁸; W3 at
  10⁶ at 10⁻⁶) under `planewave` and under `rotation`, each case's errors as the ratio;
- `worst`: the record's worst cases (CH2.3d2): the constant density on W1 with 16-point leaves at
  κD 3–1000 and on W2 with its cap at 10× and 100×, at 10⁻⁶ and 10⁻⁸, both settings, with §9.1's
  box measure.
The decision: adopt the waves as a Yukawa setting (CH2.1d3 then weighs their cost), or leave them out
with the case that misses. Times are not taken (CH2.1d3's).

## Constraints and risks
- Constraint 1: Laplace untouched (the Helmholtz modules only; Laplace's `plane_wave` module and
  `WaveKernel` not touched). Real and complex k bit for bit (`print_the_hashes`, the existing tests).
- Constraint 2 and 9: the levels with waves a function of k, the widths, the degrees and ε; the level
  call's order unchanged.
- Risk: strongly damped domains (Im κ near 12π) where the stated error is near round-off and RCR's
  own error under damping (CH2.1a) dominates; the absolute measure in box widths holds both to the
  stated error. Risk: the type-2 contour at a = 0 is a degenerate case of FMM3D's map (no bend); the
  pair test on every domain decides.
- Risk (R12): FMM3D's own FMM misses at κD 50–300, ε ≤ 10⁻⁹. Our ε stops at 10⁻⁸, and the `worst`
  stage runs κD to 1000 at 10⁻⁸.

## Pending runs
<filled in step 6>

## Open questions
1. The waves stay complex (not halved by their conjugate symmetry). Whether to halve them is a cost
   question for CH2.1d3 (only if Auto would take the waves on Yukawa).
