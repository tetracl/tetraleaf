# CH2.1d1 Yukawa's Batched and Classes M2L

Started 2026-12-01 on `tbetcke/h-ch2-1d1`. Roadmap: CH2.1d1, the first part of CH2.1d (item 15 of the
priority list, Yukawa on the host; CH2.1d added at CH2.1b, after CH2.3, the user on #274,
2026-11-28: "Q1 and Q2 as recommended"). Proposal: §10 CH2.1; §2 (constraints 1, 2, 5, 6, 9); §5.3
(Classes, Batched); §5.5 ("every strategy of Section 5.3 applies in real arithmetic"); §6.4.
CONVENTIONS §3.12 (classes, the cube group), §3.15 ("Yukawa's real form").

## Size: CH2.1d split

CH2.1d as written holds three pieces of work: the one-plane Batched and Classes tables in
`tetraleaf-tables` with their level calls in `tetraleaf-exec`; the exponential M2L for k = iκ (FMM3D's
quadratures on the imaginary axis and a real path through `PlaneWaveLevel`, which refuses Yukawa
today, or the reason to leave it out); and Auto's rule on Yukawa with the near rules' costs, measured
per machine class on Kathleen and locust, with the FMM's errors and times on CH2.1b's cases for
sign-off. That is the skill's rule for a split (an operator plus measurements on several machines):

- **CH2.1d1** (this plan): Batched and Classes on Yukawa, named, tested against Dense and Rotation.
  Auto unchanged (Rotation on every level). No machine run, no sign-off.
- **CH2.1d2**: the exponential M2L for k = iκ, or the reason to leave it out.
- **CH2.1d3**: Auto's choice on Yukawa and the near rules' costs; the FMM's errors and times against
  Rotation on CH2.1b's cases; the sign-off.

The three lines, with *Done when* and *Needs*, are in the roadmap (committed with this plan).

## Goal
Give Yukawa's real path one-plane `BatchedM2l` and `ClassM2l` tables and run them under
`HelmholtzM2l::Batched` and `HelmholtzM2l::Classes`, each Dense's and Rotation's output as for real k.

## Acceptance (proposal §10 CH2.1, the parent; CH2.1d's *Done when*, this part)
CH2.1d: "each against Dense and Rotation as for real k; Auto's choice per level a function of the
degrees, κ and the machine class (constraint 9); the FMM's errors and times against Rotation alone on
CH2.1b's cases."

CH2.1d1's part: Batched and Classes on Yukawa each against Dense and Rotation as for real k:
- tables: Batched's matrix of every offset Dense's bit for bit; Classes' class matrices Dense's of the
  representatives bit for bit, every offset's M2L within the real and complex tables' measure of
  Dense and Rotation (FMM-weighted, `BOUND` × the conditioning), a representative into a zero local
  Dense bit for bit; f32 the f64 tables rounded; build in parts and in a store bit for bit; bytes and
  selection with one local plane;
- operator: every offset of levels 2–4 on Yukawa, Batched in the separate mode Dense bit for bit, the
  fused mode and every ISA as for real k, Classes within `CLASSES_BOUND` of Rotation;
- FMM: under each, against Rotation within `DENSE_TOLERANCE`, the direct sum within the scenario's
  bound, 2 threads, the level call against the pair body and the one-rank FMM bit for bit; Batched
  Dense's output bit for bit (one plane);
- real and complex k unchanged (no arithmetic of theirs touched; their tests unchanged and passing).

## Read first
- `tetraleaf-tables/src/helmholtz/{dense,batched,classes}.rs`: Dense's one-plane layout (CH2.1a:
  `local_planes`, `level_bytes_for`, `select_for`, `apply` with one plane into `l.len()` rows);
  Batched's `split` and `planes`; Classes' `m2l` (two local planes hard-coded) and `select`.
- `tetraleaf-exec/src/helmholtz/batched.rs` (the block and pair body; `local_size = 2n`),
  `operator.rs`: `yukawa_serves`, `with_m2l`'s assert, `select_tables` (the families' selection),
  `Kernel::m2l`, `Kernel::batched`; `fmm.rs`'s `check_settings` (`YukawaM2l`).
- Tests: `tetraleaf-tables/tests/helmholtz/{yukawa,batched,classes,m2l_store,parts}.rs`;
  `tetraleaf-exec/tests/helmholtz/{dense,operator,build}.rs`; `tests/helmholtz_fmm.rs`
  (`check_tables`, `check_yukawa`, `check_errors`).

## Changes
`tetraleaf-tables` and `tetraleaf-exec`, their Helmholtz modules only:

- `helmholtz::batched`: Yukawa (k̂₀ = iκ̂₀) builds one real n × n matrix per offset, Dense's matrix as
  it lies (already column-major n × n: `split` copies it unchanged); `local_planes()`,
  `level_bytes_for(p, planes)`, `select_within_for(degrees, budget, max_degree, planes)` (`select`,
  `select_within` and `level_bytes` the two-plane case, unchanged); `matrix(level, d)` the one-plane
  matrix; `planes` refuses a one-plane table. The guard on Re k̂₀ goes.
- `helmholtz::classes`: the 16 class matrices with the local's planes (one n × n for Yukawa),
  `local_planes()`, `level_bytes_for`, `select_for`; `m2l` into locals of `local_planes` planes (one
  for Yukawa, one multipole plane only; the transform of the one local plane); the transforms
  unchanged. The commutation of §3.12's identity holds for the real path: Yukawa's factors
  (i^{n+n′} Ê, 4πκ e^{2β − κ|t|}, s_l^n) are per degree or per |t|, and Oⁿ is per degree.
- `tetraleaf-exec` `helmholtz::batched`: `Batched::local_planes`; one local plane: L += A M (one call).
- `helmholtz::operator`: `yukawa_serves` adds Batched and Classes (PlaneWave still refused until
  CH2.1d2); `select_tables` selects them by the one-plane bytes on Yukawa; `Kernel::batched` passes the
  local planes and Yukawa's multipole planes and columns (`multipole_columns`); Auto on Yukawa stays
  Rotation (CH2.1d3). Module docs ("Yukawa", "M2L"), `with_m2l`'s panics, `HelmholtzFmmError::YukawaM2l`'s
  text and the fmm module docs.
- Crate `CLAUDE.md`s: the Yukawa paragraphs.
- No convention, no dependency, no `tetraleaf-plan` change, no Laplace path, no default changed.

## Tests that prove it
Tables (`tetraleaf-tables/tests/helmholtz/yukawa.rs`; the FMM-weighted measure of `main.rs`):
- `yukawa_batched_is_dense`: κ̂₀ ∈ {0.01, 2, 40}, levels 2–4 at p 7, 6, 5: every offset's matrix
  Dense's bit for bit, f32 the f64 rounded, bytes = `level_bytes_for(p, 1)` per level,
  `select_within_for` with one plane (two one-plane levels where one two-plane level fits), `planes`
  refused on Yukawa.
- `yukawa_classes_match_dense_and_rotation`: the same κ̂₀ and levels: class matrices Dense's of the
  representatives bit for bit; every offset (316) with two vectors against Dense and Rotation within
  `BOUND` × the conditioning, each vector the one-vector call bit for bit; a representative into a zero
  local Dense bit for bit; f32; bytes and `select_for`; two multipole planes refused.
- The refusal tests `batched_refuses_yukawa`, `classes_refuse_yukawa` go (they test the old refusal).
- `m2l_store.rs`: the Yukawa case extended to Batched and Classes (cold, warm, k̂ doubled, bit for bit).
- `parts.rs`: Batched and Classes on Yukawa on the reversed three-thread map bit for bit serial.
  As built: `m2l_store.rs`' `check_family` builds each family cold on that map (`Threads`) against
  `build_on` serial, so the Yukawa cases there (f64 and f32, both families) cover it; `parts.rs`'s
  helper reads Batched through `matrix` (the same values in the same order).
Operator (`tetraleaf-exec/tests/helmholtz/dense.rs` or `operator.rs`):
- every offset of levels 2–4 on Yukawa (real and complex charges, two vectors): Batched separate Dense
  bit for bit, fused and every ISA as real k's tests hold them, Classes within `CLASSES_BOUND` of
  Rotation and Dense; `with_m2l` accepts Batched and Classes on Yukawa and still refuses PlaneWave.
FMM (`tests/helmholtz_fmm.rs`, 1, 2 and 4 ranks):
- `check_tables` on Yukawa's third scenario (κD = 0.01, p = 8) under Classes and Batched beside Dense,
  and on the second (clusters, κD = 30, 10⁻⁶, complex charges) under Batched: against Rotation within
  `DENSE_TOLERANCE`, the direct sum, 2 threads, pair by pair, one rank; Batched Dense's output bit for
  bit (Yukawa is one plane), two vectors' level call against the pair body, the fused mode.
- `check_errors`: Yukawa refused under PlaneWave only.
- `check_yukawa` unchanged: Auto is Rotation on every level.
- As built, after the self-review: `yukawa_under_strong_damping` (`tests/helmholtz/dense.rs`, κ = 20
  from zero locals: every pair within the real-k bounds, Batched Dense's bits); the batched block's
  column lists sized by Yukawa's charge columns (2m with complex charges), so the level call does
  not allocate.

## Checks
`/verify` (fmt, Clippy default and workspace, also `+stable`; tests at opt-level 1, the MPI list at 2
and 4 ranks; docs), and `cargo test -p tetraleaf-tables`, `cargo test -p tetraleaf-exec --test helmholtz`.

## Machine runs
None. The FMM's errors and times on CH2.1b's cases under the new settings are CH2.1d3's (with Auto).

## Constraints and risks
- Constraint 1: no Laplace path touched (only `helmholtz` modules); `driver.rs` unchanged.
- Constraint 2: the level call and pair body share one chain (`Batched::apply`), so threads and ranks
  keep their bit identities; the FMM checks show it.
- Constraint 5: tables built in f64 from `HelmholtzTables<f64>` and rounded.
- Constraint 6: Dense and Rotation are the trusted paths.
- Constraint 9: the selection reads the degrees, the budget and the local planes only.
- Risk: the class identity on Yukawa's real tables; the 316-offset test against Dense decides it.
- Effect on real and complex k: none in arithmetic; the new `*_for` functions leave the two-plane
  functions as they are.

## Pending runs
None.

## Open questions
None so far.
