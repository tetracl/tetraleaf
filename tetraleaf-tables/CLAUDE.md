# tetraleaf-tables

Purpose: precomputed, level-independent operator tables, built in f64 from tetraleaf-ref,
and a versioned on-disk cache. The tables are M2M and L2L for the 8 child octants, M2L
for the 316 V-list offsets and their 16 symmetry classes, and the rotation and coaxial
tables of point-and-shoot translation.
Phase and components: Phase 2, C2.1–C2.4 (tasks T1 and T3–T7 in docs/phase2/); Phase 6
C6.5 (task T13: `plane_wave`, the tables of plane-wave M2L, CONVENTIONS §3.14);
Helmholtz CH3.1a (`helmholtz`, the per-level RCR tables of the Helmholtz family,
CONVENTIONS §3.15); Helmholtz CH3.2a (`helmholtz::dense`, the dense M2L tables); Helmholtz
CH3.2b (`helmholtz::classes`, the class M2L tables and the cube-group transforms); Helmholtz
CH3.2c (`helmholtz::batched`, Dense's matrices in split planes for the batched M2L); Helmholtz
CH6.1a (`helmholtz::plane_wave::quadrature`, the quadratures of the exponential M2L); Helmholtz
CH6.1c (`helmholtz::plane_wave::pair`, the exponential M2L's conversions, shifts and pair
translation on one level, CONVENTIONS §3.15 "Exponential M2L"); Helmholtz CH6.1d
(`helmholtz::plane_wave::merge`, the merge's shifts and each level's quadrature), the
rule of which Helmholtz CH6.1e measured; Helmholtz CH4.0h (`parts`, the parts of a build on
a caller's threads); Helmholtz CH4.0j (the exponential M2L's tables in parts within a
level); Helmholtz CH4.1a (`helmholtz::diagonal`, S → F and F → R of the diagonal form as
products over a batch of boxes); Helmholtz CH4.1b (`helmholtz::diagonal::level`, the level's
signature buffers, scratch and driver, and `signed_permutation`); Helmholtz CH4.2a
(`helmholtz::diagonal::transfer`, the transfer functions per (level, class) and the pair);
Helmholtz CH4.2b1 (`Signatures::{strides_mut, relayout, fits}` and `Conversions::s2f_strides`, for
tetraleaf-exec's threaded level call); Helmholtz CH4.2c1 (`TransferBuild`, the interpolated build
and the build by ring); Helmholtz CH4.6a1
(`Conversions::{s2f_modes, f2r_modes}`, the conversions' halves around the φ step); Helmholtz
CH4.9a2b (`helmholtz::leaf`, the batched P2M of a leaf); Helmholtz CH4.9b2 (`helmholtz::leaf`'s
`LeafL2p`, the batched L2P with gradients); Helmholtz CH2.1a (Yukawa's real RCR and dense M2L
tables in `helmholtz` and `helmholtz::dense`); Helmholtz CH2.1c (`LeafP2m` on Yukawa); Helmholtz
CH2.1e (`LeafL2p` on Yukawa); Helmholtz CH2.2a (`helmholtz::store`, the RCR tables' parts keyed
per level in a store shared by builds); Helmholtz CH2.2b2 (the diagonal form's tables in that store);
Helmholtz CH2.2b3a (Dense's, Batched's, Classes' and the exponential M2L's tables in that store);
Helmholtz CH2.2c (`TableStore::begin_build`, one store build over several `build_in` calls);
Helmholtz CH2.3b (`helmholtz::range`, the f64 range of the RCR tables); Helmholtz CH2.1d1 (Yukawa's
one-plane Batched and Classes tables); Helmholtz CH2.1d2 (`helmholtz::plane_wave::{pair, merge}` on
Yukawa, the exponential M2L for k = iκ).

## Rules
- Read docs/CONVENTIONS.md before changing any formula; never change a convention here.
  - Geometry, table layout and symmetry follow §3.12.
  - The translations are those of §3.11, reached only through tetraleaf-ref.
- Tables are built in f64 by applying tetraleaf-ref operators at the canonical frames of
  §3.12. An f32 table is the f64 table rounded entry by entry. Never build in f32, and
  never re-derive an operator formula here.
- The exception, `plane_wave` (Phase 6 T13): the plane-wave M2L has no operator in
  tetraleaf-ref, so its tables follow the formulas of CONVENTIONS §3.14 (built in f64, rounded
  to T) and are checked against `tetraleaf_ref::direct::m2l` (levels 2, 9 and 16, within the
  quadrature's bound; the ignored `pair_m2l_every_degree` at every p ≤ 20). FMM3D's
  quadratures (`quadrature_data.rs`, NIST's notice kept) are regenerated only by
  `tools/fixtures/plane_wave_quadrature.sh`. The degree's quadrature
  (`nodes_for_degree`) is the study of the ignored `level_every_degree` (the spike's
  matched rule on level 3); a change to it changes the FMM's errors, so rerun the gates of
  tetraleaf-exec. The functions that a `tetraleaf-simd` `WaveKernel` loop restates
  (`waves_from_modes`, `sums_from_waves`, `shift_add`, `shift`, `add`) define its chains
  with `mul_add`; keep the two in step. The other steps round products and sums apart: an
  x86_64 build without `fma` turns `mul_add` into a library call. The plane-wave tables
  are not cached (milliseconds to build). The accessors `outgoing_powers`,
  `incoming_powers`, `multipole_rotation`, `local_rotation` and `child_shifts` (Helmholtz
  CH7.5a) give `tetraleaf-kernels`' device kernels the arrays behind the steps, in their
  storage; `arrays_match_the_steps` checks them against the steps.
- The second exception, `helmholtz` (Helmholtz CH3.1a; its module docs): the coaxial
  tables come from `tetraleaf_ref::helmholtz::rcr::{m2m_table, l2l_table, m2l_table}`, but
  the stored form's factors folded into them and the three steps of the application
  restate `rcr`'s private `translate` in its order of operations; keep the two in step.
  Its tables are keyed by exact integer classes of the shifts, as `rotation`'s are (15
  values of |d|², 49 polar angles, the azimuth per offset from (d_x, d_y)/gcd), their
  values formed from the integers by correctly rounded square roots and quotients, so the
  classes are the same on every machine; never key a table by a floating-point value.
  `rcr` forms its angles with `hypot`, so the two agree to rounding: `tests/helmholtz/`
  compares them in the FMM-weighted measure within 2e-13 times max(1, |k̂| a) (1.7e-14
  measured on the M6). Its y-blocks are built in T, as `rcr`
  builds them per call, so that stored and per-call blocks agree; the M2L blocks are
  stored from the finest level up within a byte budget. Not in the on-disk `TableCache`: since
  Helmholtz CH2.2a (docs/helmholtz/tasks/CH2.2a.md; `helmholtz::store`'s module docs) a
  `HelmholtzTables::build_in` (and `set_m2l_blocks_in`) takes each part from an in-memory
  `TableStore` where it is there and puts it there where it is built, keyed by the part's inputs
  alone (the translations by the child's k̂ as bits and the two degrees, an M2L coaxial table by
  k̂_l, q_l and |d|², a y-block set by degree and polar key, no k̂), with a byte cap and
  least-recently-used eviction by build (ties in key order); the levels hold their parts by `Arc`.
  A part's value is the same function of its key wherever it is built, so a build with a store is
  `build_by`'s bit for bit; keep every key holding every input of its part (a new input of a part
  goes into its key). `build_report` (`TableBuild`, per level the parts built and reused, their
  thread-seconds, the level's bytes, with or without a store). `tests/helmholtz/store.rs` checks
  cold and warm builds against `build_by` through every application (`to_bits`, real, complex,
  Yukawa, f32, on `Serial` and `Threads`), the octave shift (k̂₀ then 2k̂₀ with the degrees one level
  down: every part of the levels from 3 reused), another k at the same degrees, blocks shared by
  degree, `set_m2l_blocks_in`, the cap (0 keeps nothing; LRU keeps the last build's parts, the
  same on every run) and two threads sharing a store; a key without k̂ fails five of them.
  Since Helmholtz CH2.2b2 (docs/helmholtz/tasks/CH2.2b2.md) the store also holds the diagonal
  form's parts (`PartKey::{Transfer, Conversions}`, after CH2.2a's keys so their eviction ties keep
  their order; the cap counts each part's bytes, `Stored::bytes`): `DiagonalM2l::build_in` takes
  each class's transfer functions, every ring, keyed by (k̂ as bits, p, the class, the
  `TransferBuild`), and computes only the classes the store lacks (under `Interpolated` only their
  angle tables), `build_by`'s parts each a function of its key and ring alone, so bit for bit;
  `DiagonalM2l` holds one `Arc` per class (`class_samples` unchanged), and `build_report` (a
  `LevelBuild`: classes built and reused, thread-seconds, bytes) is filled by `build_by` too;
  `Conversions::build_in(p, s, store)` returns `new`'s tables by `Arc`, keyed by (p, s as bits),
  with its `LevelBuild`. Each `build_in` call is one build of the LRU order.
  `tests/helmholtz/diagonal_store.rs` checks cold and warm against `build_by` (every class's and
  offset's samples by `to_bits`, both builds, real and damped k̂, f64 and f32, `Serial` and
  `Threads`), the samples shared by `Arc`, a superset building only the new classes, every input in
  the key (k̂ by one bit, Im k̂, the degree, the build; a key without the build fails it), the
  conversions' applications bit for bit and shared, the cap of 0, and RCR and diagonal parts in one
  store with its bytes.
  Since Helmholtz CH2.2b3a (docs/helmholtz/tasks/CH2.2b3a.md) the store also holds the M2L families'
  parts (`PartKey::{Matrices, Transforms, Waves}`, after CH2.2b2's keys): `DenseM2l`, `BatchedM2l`
  and `ClassM2l::build_in` take each chosen level's values keyed by (`MatrixFamily`, k̂_l as bits,
  p_l) and build the f64 RCR M2L tables of the missing levels alone (`dense::level_parts`, shared by
  the three; a level's M2L reads only its own tables, so its matrices are a function of the key),
  `ClassM2l`'s transforms keyed by their degree (reported on the finest level of that degree);
  `PlaneWaveM2l::build_with_reach_in` takes each level (`MergeLevel`, by `Arc`) keyed by (k̂_l as
  bits, p_l, the `Precision`, the reach's bits) and builds the others alone (`build_levels` times
  each part per level). Each family holds its levels by `Arc` and has `build_report` (a
  `TableBuild`), filled by `build_on` too; `PlaneWaveM2l`'s `Debug` leaves the report out (its times
  vary), so its text is the tables' alone as before. `tests/helmholtz/m2l_store.rs` checks each
  family cold (reversed three-thread map) and warm against `build_on` bit for bit (`to_bits`; real,
  damped and Yukawa k̂, f64 and f32; the waves by `Debug` text), the reports, the octave (k̂₀ doubled,
  the degrees one level down: every level from 3 reused), every input in the keys (k̂ by one bit,
  Im k̂, the degree, the family, the precision, the reach; transforms shared by degree), the cap of
  0 and all families in one store; a key without the family fails two of them.
  Since Helmholtz CH2.2c (docs/helmholtz/tasks/CH2.2c.md) `TableStore::begin_build` returns a
  `StoreBuild` guard: while one is open every `build_in` in the store takes the open build's number
  in the LRU order (`begin`) and `insert` evicts nothing; the outermost guard's drop evicts down to
  the cap (guards nest; a build on any thread joins an open one). Inside it the store may exceed its
  cap by the build's new parts, which the build's tables hold anyway. Without a guard each `build_in`
  is its own build, as before. `tests/helmholtz/store_build.rs` checks the octave in a store capped
  at the bytes of the operator at k̂₀ but below the operator at 2k̂₀ (an operator-like sequence:
  per level the diagonal classes and conversions, coarse first, then the RCR tables): each call its
  own build loses level 3's parts (CH2.2b3b's report §5), one store build keeps the unbounded store's
  reuse and fits the cap after it, the tables bit for bit; nested guards, a cap of 0 shared within a
  build and empty after it, the parts kept the same on every run and found by the next build;
  `ClassM2l::build_in` holds a store build over its matrices and transforms, so the matrices' insert
  never evicts the transforms before their lookup (`the_class_matrices_never_evict_their_transforms`).
  Since Helmholtz CH2.3b (docs/helmholtz/tasks/CH2.3b.md; review 2026-11-19, M13; `range`'s module
  docs) `helmholtz::range` states and checks the two f64 limits before a build:
  `translations_in_range(k̂_{l+1}, q_l)` (M2M's and L2L's factor (s_c/s_P)ⁿ s_P^{n−n′} at its largest
  entry (0, q_l), s_P^{−q_l}, formed by the build's `power_ratio`; q_l log₁₀(1/s_P) ≲ 308),
  `m2l_in_range(k̂_l, q_l)` (`tetraleaf_math::coaxial::m2l_in_range` at the 15 distances, the build's
  arguments; 2 q_l ≈ 175 when s < 1), `translation_limit`, `m2l_limit` (the largest degree in range
  below a refused one, by bisection) and `check(k̂₀, q, m2l_levels)` (`RangeError`, the first level
  out of range); keep them in step with the parts of `build_by`, whose `Shift::new` asserts every
  coefficient finite in f64 (since CH3.1a; the net under the check). f32 tables are the f64 tables
  rounded, and the rounding is not checked: their M2L coefficients overflow f32 from q = 18 on
  level 2 (CH2.3b's probe), which CH7.1 states and refuses. `tests/helmholtz/range.rs` checks each
  limit (translations at s_P 10⁻⁶–10⁻¹², Yukawa, real, complex; M2L on level 2) against the build at
  the limit and one above it, `check`'s levels and masks, and CH2.1b's matrix on 17 levels.
  Since Helmholtz CH4.0i `HelmholtzTables::m2l_contribution` writes the terms `m2l` adds
  (step 3 stores instead of adding) and `add_m2l_contribution` adds them, the two in turn
  `m2l` bit for bit (`to_bits`), so a caller may compute a level's pairs in any order and
  add them in each row's order; `m2l_classes(d)` gives an offset's (angle, distance), and a
  `HelmholtzScratch` keeps the per-call y-blocks it formed last with their degree and
  (cos θ, sin θ), forming them again only for another (the same function of the same
  inputs). `tests/helmholtz/contribution.rs` checks the split, a row added in order, and
  kept blocks against fresh ones in three orders, bit for bit.
  Since Helmholtz CH6.1h `HelmholtzTables::build_with_m2l_degrees` gives each level a
  second degree q_l ≥ p_l (`m2l_degree`): its expansions and M2L at q_l, the M2M into it
  from the children's first p_{l+1} degrees into q_l, the L2L from q_l into the children's
  first p_{l+1}; `translate` reads and writes the first degrees of each plane of a larger
  expansion. `build` is it with q = p (bit for bit as before). `tests/helmholtz/main.rs`
  checks the translations on the first degrees against `rcr` (the degrees above NaN, or
  left untouched) and M2L bit for bit the tables built at q.
  Since Helmholtz CH2.1a (docs/helmholtz/tasks/CH2.1a.md; the module docs, "Yukawa") a k̂₀ = iκ̂₀
  builds Yukawa's real tables (`is_yukawa`, `local_planes` 1): M2M, L2L and M2L the real parts of
  `rcr`'s `_yukawa` coefficients (i^{n−n′} Ê, i^{n′−n} Ê ½, −i^{n+n′} Ê 4πκ e^{2β − κ|t|}) formed in
  f64 and rounded once, applied by the real step; M2L from one multipole plane (two refused) into
  one local plane, `m2l_contribution_len` counting it. `DenseM2l` then holds one real n × n matrix
  per offset (`local_planes`, `level_bytes_for`, `select_for`; `level_bytes` and `select` the
  two-plane case, unchanged); `BatchedM2l` and `ClassM2l` refused Yukawa until CH2.1d1 (below).
  `tests/helmholtz/yukawa.rs` checks M2M, L2L (8 octants, rectangular and raised degrees) and M2L
  (316 offsets) against `rcr`'s `_yukawa` forms in the FMM-weighted measure within `BOUND` × the
  conditioning at κ̂₀ = 0.01, 2, 40 (κ̂ a 10⁻³ to 17; at most 6.7e-15 on the M6) and under strong
  damping (κ̂ a 69 and 173 on level 2, outputs 10⁻¹⁶ and 10⁻⁴¹ of their inputs: within the bound
  relative to the output, 1.3e-15), Dense against Rotation and `rcr`, the vectors, stored blocks,
  contributions and the build in parts bit for bit, f32, the bytes and the selection, and the
  refusals; `print_the_hashes` gave `main`'s hashes for real and complex k after the change.
  Since Helmholtz CH2.1d1 (docs/helmholtz/tasks/CH2.1d1.md) `BatchedM2l` and `ClassM2l` build
  Yukawa's one-plane tables too (`local_planes` 1, `level_bytes_for`, `select_within_for` and
  `select_for`; the two-plane functions unchanged): Batched stores Dense's n × n matrix as it lies
  (`matrix(level, d)`; `planes` refuses one plane), Classes the 16 representatives' n × n matrices
  with the same transforms (§3.12's identity holds: Yukawa's factors are per degree or per |t|), its
  `m2l` from one multipole plane into one real local. `tests/helmholtz/yukawa.rs` checks Batched
  Dense's matrices bit for bit and Classes against Dense and Rotation on the 316 offsets of levels
  2–4 (κ̂₀ 0.01, 2, 40; at most 3.4e-15 over the conditioning on the M6, `BOUND` 2e-13), representatives
  Dense bit for bit, f32, bytes, selection and the refusals; `m2l_store.rs` both on Yukawa cold, warm
  and threaded; `print_the_hashes` gave `main`'s hashes after the change.
  `helmholtz::dense` (Helmholtz CH3.2a; its module docs): `DenseM2l`, per level and offset
  the complex M2L as one 2n × n column-major matrix [A_r; A_i], column j Rotation's M2L of
  e_j built by `HelmholtzTables<f64>` and rounded to T (so Dense equals Rotation to
  rounding: 4e-14 in the FMM-weighted measure on the M6); levels chosen within a byte
  budget from the finest up (`select`, a function of the degrees and the budget). Its
  application's chain (one plane: k ascending over 2n rows; two planes: one pass,
  L_r + A_r M_r − A_i M_i and L_i + A_i M_r + A_r M_i per k) is what a batched form must
  equal bit for bit, or say it does not (CH3.2c). Not in the on-disk cache; in the in-memory
  `TableStore` since Helmholtz CH2.2b3a (above).
  `helmholtz::batched` (Helmholtz CH3.2c; its module docs): `BatchedM2l`, Dense's matrices
  re-laid as A_r then A_i, each n × n column-major, bit for bit Dense's entries; Dense's
  `select` and `level_bytes`; `select_within` (Helmholtz CH3.2d) the same choice among the
  levels of degree at most a crossover only (`tetraleaf-exec`'s `HelmholtzM2l::Auto`). Its
  application is `tetraleaf-exec`'s (the column kernel takes
  square matrices): one plane Dense's chain bit for bit, two planes the real plane's
  products of a column before the imaginary plane's, Dense to rounding. Not in the on-disk
  cache; in the `TableStore` since Helmholtz CH2.2b3a.
  `helmholtz::classes` (Helmholtz CH3.2b; its module docs): `ClassM2l`, per level the 16
  class matrices of §3.12 built by `DenseM2l`'s rule (bit for bit its matrices of the
  representatives), and `CubeTransforms`, Oⁿ(P) of the orthonormal coefficients of §3.15
  for the 48 elements (Oⁿ(P) = (−1)ⁿ Oⁿ(−P) for improper P; T_M = T_L = Oⁿ): rotations
  factored into quarter turns about z and y, the y-block of π/2 from
  `orthonormal::rotation::y_blocks` at cos 0 and sin 1 exactly, so the 16 elements that fix
  the z-axis are exact signed permutations and the 32 others dense per-degree blocks. Per
  pair O(Pᵀ), the class matrix by Dense's chain into zeroed scratch, then O(P) added: Dense to
  rounding (3.7e-14 in the FMM-weighted measure on the M6), a representative into a zero
  local Dense bit for bit. `select` charges the transforms of the largest chosen degree. The
  transforms follow from §3.12 and §3.15 as they stand (no convention of their own). Not in
  the on-disk cache; in the `TableStore` since Helmholtz CH2.2b3a.
  `helmholtz::plane_wave` (Helmholtz CH6.1a; its `quadrature` module docs): the quadratures
  of the Helmholtz exponential M2L per level, FMM3D's tables for iprec 1–3
  (`hwts_iprec{1,2,3}.txt` beside the module, NIST's notice and a dated change note kept,
  FMM3D's literals with D written as e), regenerated only by
  `tools/fixtures/helmholtz_pw_quadrature.sh` and parsed on first use; `hwts3e`'s lookup
  (`domain_of`, `Precision::for_tolerance`) and node maps; the α and Fourier counts not
  FMM3D's (`hnumphys` misses the stated error at the region's corner) but a Bessel bound per
  node with the share e/(4s) of the stated error, |J_m| of complex argument by Miller's
  recurrence normalised by e^{iz} at Im z ≤ 0. A function of κ and the precision only.
  `Quadrature::with_reach`, `MergeLevel::with_reach` and `PlaneWaveM2l::build_with_reach`
  (Helmholtz CH6.2e, for the measurements) take the α counts for lateral offsets ρ ≤ a
  reach in place of the corner's `RHO_MAX` = 4√2 (the Fourier counts unchanged; the corner's
  reach is `new` and `build` bit for bit); `the_counts_for_a_smaller_reach` checks the kernel
  on ρ ≤ 4 within 2× at reach 4 on the fixture's domains, the ignored
  `the_counts_for_a_smaller_reach_on_every_domain` (reaches 4 and 4.5, about 8 minutes in
  release) on every domain, with the waves and the corner's error printed
  (tetraleaf-validate/results/helmholtz-ch6-2e.md §1). The corner stays the default (Helmholtz
  CH6.2g, tetraleaf-validate/results/helmholtz-ch6-2g.md): at the largest V offsets the FMM's
  chain errs by up to 2·10⁴× the stated error with the counts for reach 4.5 at high κ,
  tetraleaf-exec's `tests/helmholtz/plane_wave_reach.rs`. The
  trusted path is the kernel e^{iκ|u|}/|u| on the region: `tests/helmholtz/` checks the
  kernel within 2× and the point-to-point chain within 3× the stated error (on every domain
  in the ignored `the_counts_on_every_domain`, about 6 minutes in release). A change to
  the counts changes the waves of every level, so rerun that test and the spike's
  `examples/counts.rs` (the wave counts against FMM3D's, docs/helmholtz/tasks/CH6.1a.md).
  Not cached.
  `helmholtz::plane_wave::pair` (Helmholtz CH6.1c; its module docs): `PlaneWaveLevel`, one
  level's factors Pₖ(n, m) (solid normalised Legendre polynomials at (s/κ)(iλₖ, tₖ),
  `harmonic_factors`), the cos and sin of mαⱼ, and the frames' Oⁿ(Q) (`classes`'
  `rotation_blocks`, bit for bit `CubeTransforms`' blocks), built in f64 from either
  quadrature (CH6.1a's `Quadrature`, or any `Nodes`, `tetraleaf_ref`'s generated ones
  included) and rounded to T; the steps of CONVENTIONS §3.15 "Exponential M2L" and the
  pair `m2l` in `HelmholtzTables`' units and slices (one or two multipole planes, two
  local planes). Since Helmholtz CH2.1d2 (docs/helmholtz/tasks/CH2.1d2.md; the module docs, "Yukawa")
  also Yukawa's real path, k̂ = iκ̂: κ on the imaginary axis (FMM3D's first column of domains, every
  node real), iⁿ folded into both factor tables (cancelling Pₖ's i⁻ⁿ exactly, so no rounding added;
  `is_yukawa`), one multipole plane (two refused), one real local plane (`local_planes` 1, the real
  part in `add_local_from_sums`), the waves complex as for real k (not halved by their conjugate
  symmetry); k̂ = 0 refused. Real and complex k's tables `main`'s (`print_the_hashes` unchanged).
  `tests/helmholtz/plane_wave_yukawa.rs` holds it to Yukawa's RCR within `CHAIN_BOUND` × the stated
  error, or to the direct sum where RCR itself errs beyond the stated error (the strongly damped
  domains at iprec 1's and 2's degrees), `pair_error`'s measure with `p2m_yukawa`/`l2p_yukawa`; its
  ignored `yukawa_against_rcr_on_every_domain` runs all 19 imaginary-axis domains at iprec 1–3 (about
  40 s in release on the M6; worst 0.90, 0.75, 0.98 of the stated error), and
  `yukawa_waves_represent_the_multipole` the waves against `m2p_yukawa`; `m2l_store.rs` (Yukawa's waves
  cold, warm, threaded) and `parts.rs` (two Yukawa cases of `PLANE_WAVE_CASES`). `plane_wave_yukawa.rs`'
  ignored `yukawa_pairs_at_the_fmms_degrees` (Helmholtz CH2.1d2b, about 35 s in release) runs every (κ_l,
  degree, precision) that tetraleaf-exec's default rule gives a Yukawa level with waves on the unit cube
  (κD 10⁻²–10³, D1's six ε, levels 2–10; the rule's Yukawa term and plateau restated, as CH4.3a restates
  the calibrated degree), the waves against the direct sum within RCR's own error at the same degree
  plus `CHAIN_BOUND` × the stated error (0.03 × measured), and prints the choice by ε beside. The trusted path is RCR: `tests/helmholtz/plane_wave_pair.rs`
  checks every V offset along every direction merge and shift gives it within 3× the
  stated error (FMM3D's) or 3ε (generated), at degrees that resolve the multipoles of
  in-box charges (`resolved`: base 20, 36, 60 for iprec 1–3, plus ⌈0.9 |κ|⌉); below
  them the chain also errs on the truncated multipole's tail, which the ignored
  `degree_study` records (docs/helmholtz/tasks/CH6.1c.md) and CH6.1d's choice of the
  quadrature per degree must answer. Every product and sum rounded apart (no `mul_add`
  yet: no SIMD kernel restates these steps). Not cached. Helmholtz CH6.1f
  (tetraleaf-validate/results/helmholtz-ch6-1f.md) added
  `against_rcr_with_degree_matched_quadratures` (`tetraleaf_ref`'s `generate_for_degree` through
  `PlaneWaveLevel` against RCR at its degree, within 3ε; its ignored `…_at_the_fmms_degrees`)
  and the ignored `degree_matched_study` (about 35 minutes in release): the four candidates of
  CH6.1f at the FMM's degrees of 10⁻⁷ and 10⁻⁸, each level between children at p as in the
  FMM, against the direct sum over RCR's (FMM3D's tables at p and at a raised degree, the
  generator at a chosen ε, the degree-matched quadrature).
  `helmholtz::plane_wave::merge` (Helmholtz CH6.1d; its module docs): `MergeLevel`, a
  level's `PlaneWaveLevel` with the merge's shift factors of CONVENTIONS §3.14's geometry
  (`crate::plane_wave::geometry`, read only): the source shifts slot → parent, one table
  per distinct (rotated offset, up or down), and the child shifts parent → child, each
  `shift_factors`' 2W reals; `PlaneWaveM2l`, a tree's levels; `shift` and `add`, the
  merge's complex steps (rounded apart, `shift` is `shift_add` from zero bit for bit but
  for the sign of a zero);
  `precision_for_tolerance`, `precision_for_degree` and `select` (Yukawa's k̂₀ = iκ̂₀ too since Helmholtz CH2.1d2, a level of κ_l beyond Im κ = 12π none), each level's precision
  where κ_l lies in the tables (a function of k, w_l, p_l and ε: constraint 9), measured
  in the FMM by Helmholtz CH6.1e (tetraleaf-validate/results/helmholtz-ch6-1e.md): iprec 2 at
  the FMM's tolerance ε ≥ `PLANE_WAVE_MIN_TOLERANCE` (10⁻⁶) at the level's degree; below,
  since Helmholtz CH6.1g (CH6.1f's resolving degree, tetraleaf-validate/results/helmholtz-ch6-1g.md),
  iprec 3 to `RESOLVING_MIN_TOLERANCE` (10⁻⁸) at `plane_wave_degree` = max(p_l,
  `resolving_degree`): 28 to `RESOLVING_STEP_TOLERANCE` (10⁻⁷), 32 below (iprec 2's own
  error lies above Rotation's at 10⁻⁷ whatever the degree), which tetraleaf-exec's operator
  raises the level to, and none below 10⁻⁸; without a
  tolerance (named degrees) iprec 2 to `MAX_PLANE_WAVE_DEGREE` (15, the calibrated plateau
  at 10⁻⁶), none above and never raised. iprec 1 misses 1.1× Rotation's error from ε = 10⁻³, iprec 3 at the
  level's degree on the clustered trees' deep levels at 10⁻⁷ and 10⁻⁸. A change to the rule changes the FMM's
  errors under `HelmholtzM2l::PlaneWave`: rerun the report's verification
  (`tools/helmholtz/ch6-1e-runs.sh verify`) and tetraleaf-exec's `tests/helmholtz_fmm.rs`.
  `tests/helmholtz/plane_wave_merge.rs` checks slot shift × child shift against the pair's
  shift on every direction, slot and child within 1e-12 relative (7.5e-14 measured on the
  M6), the shared tables bit for bit each slot's own, and the rule. Not in the on-disk cache
  (about 50 ms a level in debug builds); each level in the `TableStore` since Helmholtz CH2.2b3a.
- The third exception, `helmholtz::diagonal` (Helmholtz CH4.1a; its module docs):
  `Conversions`, the tables of S → F and F → R of a level's degree and power scale, built in
  f64 from `tetraleaf_ref::helmholtz::diagonal::Grid`'s θ-factors, weights and azimuth tables
  (`Grid::theta`, `Grid::weight`, `Grid::azimuth_tables`) times sⁿ (and the weight for F → R),
  rounded once to T; nothing derived that the reference does not hold. The transforms are not
  the reference's order of operations (the Legendre step by the rings' parity, the φ step per
  residue μ mod 4 at the base azimuths 0 ≤ j ≤ N_φ/8 and the others by signs), so they agree
  with `tetraleaf_ref::helmholtz::diagonal::{s2f, f2r}` to rounding: `tests/helmholtz/diagonal.rs`
  checks 256 u of the largest value (p ≤ 24; p = 41, 72, 131 ignored, in release), the
  round trip s²ⁿ M̂, f32, and every box of a batch bit for bit the box alone. Every product is
  one column kernel (`gemm_acc`: each element its chain over the inner index ascending, product
  and sum rounded apart, from its own row and column), so a box's bits never depend on its
  batch, position, `BLOCK_BOXES` or `RING_BLOCK`; keep it so (no `mul_add`, no reassociation,
  no sum across boxes). Matrices here are row-major (the products' natural form); the
  expansions are §3.15's two planes, the signatures §3.15's samples, interleaved complex, box
  after box (the level's buffers are CH4.1b's). `s2f` overwrites its signatures, as the
  reference does (the one exception to "every application accumulates"); `f2r` adds. Not in the
  on-disk cache; in the in-memory `TableStore` since Helmholtz CH2.2b2 (above).
  Since Helmholtz CH4.1b (`diagonal::level`, its module docs; docs/helmholtz/tasks/CH4.1b.md):
  `Signatures`, a level's signatures box after box, each box's first sample on a 64-byte line
  (`SIGNATURE_ALIGN`; the stride the samples rounded up to whole lines, the padding zero and
  never read; aligned from the allocation's address in safe Rust, `is_aligned`), interleaved
  complex in §3.15's sample order; this layout is the crate's, not a convention.
  `Conversions::{s2f_into, f2r_from}` convert into and out of it, each box `s2f`'s and `f2r`'s
  bits. `m2l_level` is the serial level driver (S → F of every source once per call, then
  the targets in chunks of `LevelBuffers::chunk`: each accumulator zeroed, its pairs in its
  row's order by the caller's closure, F → R of the chunk by blocks, the locals gathered and
  scattered by copies), so every local is the same bits at every chunk size; tetraleaf-exec's
  threaded level call (CH4.2) keeps that order. `scratch_shape` sizes it under a byte budget
  per rank (`DEFAULT_SIGNATURE_NODE_BUDGET` 8 GiB per node, divided by the caller over the
  node's ranks): the tables (`Conversions::bytes_for`, the Legendre tables (p + 1)²(p + 2)
  values), a `ConversionScratch` and gather buffer per thread, the sources' signatures whole,
  the largest chunk of accumulators that fits, `None` below `BLOCK_BOXES` targets (CH4.3's
  fallback to RCR). Since Helmholtz CH4.2b1 a threaded caller splits the held boxes'
  strides (`strides_mut`, one slice) into blocks and converts each with `s2f_strides` (each box
  `s2f`'s bits at every split), and lays one allocation out again for another degree
  (`relayout`: the padding zeroed, the samples left until written, no allocation; `fits`
  tells whether a layout fits the allocation);
  `tests/helmholtz/diagonal_level.rs` checks both. Since Helmholtz CH4.6a1 (the module docs,
  "Modes") `Conversions::{s2f_modes, f2r_modes, rings}` stop S → F after the Legendre step and
  start F → R after the φ step, for tetraleaf-exec's optional FFT: each ring's modes
  c_{±μ} = (aᵤ ∓ i bᵤ)/2 in a run laid out as an inverse DFT's input (c_m at slot m, at
  `ring_len` + m for m < 0, zero between), and āᵤ, b̄ᵤ from a forward DFT's X_{±μ}. The gather,
  the Legendre steps and the scatter are the product's own code (moved into helpers; `s2f` and
  `f2r` bit for bit, by hash at the change), and no FFT is linked here;
  `tests/helmholtz/diagonal_modes.rs` checks the halves with the φ step as a plain DFT over the
  grid's tables against the reference and the product within 256 u, the run layout, the padding
  untouched, a box's bits in every batch, f32 and the refusals. `signed_permutation` names ref's `diagonal::Symmetry` (flips, then the
  x ↔ y swap) as the element of O_h acting the same on offsets (review 2026-11-19, C5).
  `tests/helmholtz/diagonal_level.rs` checks the alignment (f64 and f32, padded and not), the
  store conversions bit for bit, the level call against the sum of `tetraleaf_ref`'s
  `diagonal::m2l` over each target's pairs (256 u; p = 6 and 12, p = 17 ignored in release),
  chunks of 1, 2, 3, 4, 5, 7 and all bit for bit (f64, and a padded f32 stride), clones aligned,
  the shapes by hand, the sizes without building,
  and ref's 316 offsets the tables' set with each of the 34 classes inside one of the 16.
  Since Helmholtz CH4.2a (`diagonal::transfer`, its module docs; docs/helmholtz/tasks/CH4.2a.md):
  `DiagonalM2l`, one level's transfer functions in level units (k̂_l, half-width 1, |t| = 2|d|)
  for the classes a caller names (indices into ref's `classes()`), each stored once as
  W = 4π ik̂ e^{2β − Im(k̂)|t|} T̂_rep: T̂ from ref's `Transfer::<f64>` (double-double, rounded
  once), the factor formed in f64 as `HelmholtzTables` forms the RCR M2L's and multiplied in
  f64, then rounded to T; built one part per class (`build_on`; per (class, ring) since
  CH4.2c1). Each V offset reads its class
  through an `OffsetMap` (the ring flip and the azimuth map j ↦ (start ± j) mod N_φ, derived
  from ref's `Symmetry::sample`), so `pair` (g = g + w · f per sample, product and sum rounded
  apart, two contiguous runs per ring) needs no table per offset; `offset_samples`
  materialises an offset's W. `class_bounds` is ref's `bound` per class at |t| = 2|rep|, a = √3:
  the rule's input, not the rule (CH4.2b, CH4.3). `tests/helmholtz/diagonal_transfer.rs`
  checks the maps against ref's symmetries on every sample, the stored samples and every
  offset's bit for bit ref's `Transfer` (and `permuted`) times the factor, the pair bit for bit
  its naive loop (f64, f32), the build in parts bit for bit, and the acceptance: the tables'
  level call against ref's RCR within 2E (CH1.3d1's measure) on the 34 classes (real and
  damped k), the 316 offsets and f32 (k a = 16 ignored, in release), and the ignored large
  degrees (k a 32–108; there, at E's floor, an offset above 2E against RCR passes if the
  diagonal form lies no farther than max(2E, RCR's error) from ref's projection); and
  a level with each target's RCR pairs added after F → R in row order, bit for bit at every
  chunk size and within 2E of the level with every pair RCR.
  Since Helmholtz CH4.2c1 (docs/helmholtz/tasks/CH4.2c1.md; the module docs, "Two builds" and
  "The build in parts"): `TransferBuild::{Direct, Interpolated}` and
  `DiagonalM2l::build_by(p, k̂, classes, build, parts)` (`build` and `build_on` are `Direct`).
  `Interpolated` is S6's `Interp`: ref's `AngleTable` (T̂ at M = `interpolation_steps(p)` =
  6p + 1 steps of [0, π] in ψ, double-double rounded once, and each sample's position in
  double-double) read by the Gaussian-regularised sinc series, `INTERPOLATION_TERMS` = 36 terms
  each side, summed in f64; its bound has C_T = 0.23 (`TransferBuild::bound_constants`: F64,
  F64_INTERPOLATED, F32 for f32 tables either way). Both builds run one part per (class, ring)
  (`Transfer::ring_samples`, bit for bit `Transfer::new`'s ring), the interpolated build first
  one part per class for its angle tables, put together in (class, ring) order: the direct
  build is CH4.2a's tables bit for bit (checked by hash against `main` at the change). The
  interpolated tables call libm (`atan2`, `sin`, `exp`): the same on every thread and rank of a
  run, not bit for bit between libms. `tests/helmholtz/diagonal_transfer.rs` checks every
  interpolated sample against the direct build within 32 ε of the class's largest (3.3–4.1 ε on
  the M6), the interpolated tables' M2L against RCR and against the direct build within 2E at
  C_T = 0.23 on the 34 classes (k a 2.83, 8, damped 8), the 316 offsets (k a 5) and f32 (`F32`'s
  bound), both builds on the reversed three-thread map bit for bit serial, f32 the f64 tables
  rounded; the ignored `interpolated_at_large_degrees` (k a 16–108, release) and
  `time_one_class` (one class's build, direct against interpolated, at p = 41–245; prints).
  Since Helmholtz CH4.3a (docs/helmholtz/tasks/CH4.3a.md; tetraleaf-validate/results/helmholtz-ch4-3a.md)
  the ignored `the_bound_on_the_fmms_levels` (release, 9–15 minutes on a loaded M6, one case per
  thread): the 34 classes at the (k a, p) of the FMM's levels (k a 1.35–108, the calibrated
  degree restated from tetraleaf-exec's `DegreeRule::CALIBRATED` at 10⁻³–10⁻⁸; real k, η = 0.1, and
  η = 1 to k a 21.65), both builds, against RCR within 2E per pair (`against`'s measure and floor
  reading) asserted for real k everywhere and for damped k in S6's range k a ≥ 2.8 (`S6_MIN_KA`;
  below it a damped class above 2E is printed as a finding), and the input-relative error (over the field of the same charges at Re k, the direct
  sum) over E with and without the damping factor printed. A change to the degree rule's
  constants changes `calibrated_degree` here too.
- The fourth exception, `helmholtz::leaf` (Helmholtz CH4.9a2b; its module docs): `LeafP2m`
  restates `tetraleaf_ref::helmholtz::leaf::p2m` (its products in the reference's order: q e, times
  ĵₙ, times Q̄ₙᵐ cos mφ) for all the points of a leaf, `LANES` = 16 at a time, on
  `tetraleaf-math`'s leaf routines (`LeafHarmonics::columns`; `bessel_j_real` for real k, `bessel_j`
  per lane for complex k), each term's sum over the lanes pairwise in a fixed order and added to
  the coefficient; keep the two in step. No table: only the harmonics' coefficients, built in f64
  by `LeafHarmonics::new`. ρ is `sqrt` of the squares (the reference's `hypot`), so the two agree
  to a contract, not bit for bit: `tests/helmholtz/leaf.rs` holds every coefficient to
  C u √((2n + 1)/(4π)) Σⱼ |qⱼ eⱼ| (((n + 1)² + N) |ĵₙ| + |kρⱼ| |ĵₙ′|) with C = 10 (about 1
  measured, f64 to p = 45 and f32 against the f64 reference to p = 32), and checks vector v the
  one-vector call's bits, real charges the real plane of complex ones with Im q = 0 bit for bit,
  accumulation, the scratch's degree. A leaf's values depend on its points and
  charges in order alone; no `mul_add`, no allocation in `p2m` (`P2mScratch`, sized by the degree
  and the vectors).
  Since Helmholtz CH2.1c (docs/helmholtz/tasks/CH2.1c.md; the module docs, "Yukawa") `LeafP2m` also
  restates `p2m_yukawa` (k = iκ): îₙ by `modified_i` per lane at the reference's length p + 1,
  e = e^{κρ − β} per lane, real weights (q e) îₙ per real charge column, then the same columns and
  lane sums; `planes` is 1 for real charges, 2 for complex ones (Re q's and Im q's real multipoles,
  each the real-charge kernel's bits); îₙ and e below the under-range τ (restated from
  `tetraleaf-math`: 2⁻¹⁰⁰ in f32, 2⁻⁹⁰⁰ in f64) set to zero, as `bessel_j_real` does.
  `tests/helmholtz/leaf_yukawa.rs` holds every coefficient to
  C u √((2n + 1)/(4π)) Σⱼ |qⱼ eⱼ| (((n + 1)² + N) îₙ + κρⱼ (|îₙ′| + îₙ)) with C = 10 (0.80 measured in
  f64 to p = 45 and κ̂ to 250; 1.54 in f32 against the f64 reference to p = 32 and κ̂ 60, beside the
  f32 level's own rounding of s and β, 2 (β + n) u held apart, and the flushes' floor), the vectors
  and the complex charges' planes bit for bit, accumulation, the lengths refused.
  Since Helmholtz CH4.9b2 `LeafL2p` restates `tetraleaf_ref::helmholtz::leaf::l2p` (its `evaluate`:
  per degree the three sums Σₘ L̂ Y, Σₘ L̂ ∂θ Y, Σₘ L̂ (1/sin θ) ∂φ Y, then the radial functions, their
  derivatives and the tangential factor ĵₙ/r with the centre's limit k/(3s), the Cartesian gradient,
  times e) for all the targets of a leaf, 16 at a time, on `LeafHarmonics::{columns,
  derivative_columns}`, `bessel_j_real(_derivatives)` for real k and `bessel_j` per lane for
  complex k, with the terms of ±m taken together (A = c⁺ cos mφ + c⁻ sin mφ, B = c⁻ cos mφ −
  c⁺ sin mφ) and the gradient's unit vectors from `LeafDirections`; keep the two in step. The output
  is `LeafOutput`, `tetraleaf-exec`'s target output chunk (two columns per vector), accumulated. No
  lane reads another, so a target's outputs depend on its offset and the locals alone (any leaf,
  position, batch); vector v is the one-vector call's bits; the potentials with gradients those
  without bit for bit. `tests/helmholtz/l2p.rs` holds each output per target to the module docs'
  contract (φ: C u e Σₙ wₙ Sₙ (((n + 1)² + 2n + 1)|ĵₙ| + |x||ĵₙ′|); each gradient component:
  C u e Σₙ wₙ Sₙ (|k| (((n + 1)² + 2n + 3)|ĵₙ′| + |x||ĵₙ|) + ((n + 1)³ + n(n + 1)) tₙ)) with C = 10
  (1.9 measured in f64 to p = 45, 1.3 in f32 against the f64 reference to p = 32, on the M6), and
  the bits above, accumulation, the refusals. No `mul_add`, no allocation in `l2p` (`L2pScratch`).
  Since Helmholtz CH2.1e (docs/helmholtz/tasks/CH2.1e.md; the module docs, "L2P") `LeafL2p` also
  restates `l2p_yukawa` (k = iκ): îₙ and îₙ′ by `modified_i` per lane at the reference's length, e =
  e^{κr − β} per lane, the three flushed below τ as P2M's, the per-degree sums per real plane, the
  reference's real degree loop with κ and the centre's limit κ/(3s); `LeafOutput::planes` (the output
  columns per vector: 2, or 1 on Yukawa's real path, `LeafL2p::planes`), each real local into its own
  column (complex charges: Re q's into 2v, Im q's into 2v + 1, each the one-plane kernel's bits). Real
  and complex k's arithmetic unchanged (their outputs hashed bit for bit against `main` at the
  change). `tests/helmholtz/l2p_yukawa.rs` holds each output to the module docs' Yukawa contract
  (CH4.9b2's with ĵ → î, k → κ and e's condition x = κr added) with C = 10 (1.9 measured in f64 to
  p = 45 and κ̂ to 250; 0.6 in f32 to p = 32 and κ̂ 60, beside the f32 level's rounding, held apart),
  the bits (vectors, columns, positions, leaves of 1/16/40, with and without gradients),
  accumulation, the refusals.
- Matrices are column-major with output = A · input. Every application accumulates
  (+=), and none applies 1/(4π) (§3.1).
- Builds are deterministic: the same inputs give bit-identical tables and cache files.
  This crate runs no thread. Since Helmholtz CH4.0h (`parts`; amended from "serial", signed
  off by the user on #221, 2026-11-16) a
  builder may cut its work into independent parts and hand them to a caller's
  `parts::Parts` (`Serial`, the calling thread, or `tetraleaf-exec`'s pool): each part a
  function of the build's inputs and its number alone, the results put together in part
  order, so the tables are the serial build's bit for bit on any map. So far
  `HelmholtzTables::build_by` (with a `TableChoice`: the M2L degrees, the block budget,
  translations or none, the levels with M2L tables and with stored blocks; and
  `set_m2l_blocks`), `DenseM2l`, `BatchedM2l` and `ClassM2l::build_on` (their f64 tables
  now hold the M2L of their own levels alone, no translations),
  `DiagonalM2l::build_on` (Helmholtz CH4.2a, one part per class; since CH4.2c1 `build_by`, one
  part per (class, ring), and per class for the interpolated build's angle tables) and
  `PlaneWaveM2l::build_with_reach_on` (since Helmholtz CH4.0j within a level too, every
  level's parts in three maps: each node's quadrature counts (`QuadratureNodes`), each
  node's values and each frame's rotation blocks (`LevelLayout`), each shift table, the
  shift tables kept one allocation each; `merge`'s module docs, "The build in parts").
  `tests/helmholtz/parts.rs` checks every build on a map that runs the parts in reverse on
  three threads against the serial build, bit for bit
  through every application (and the matrices, and the plane-wave tables' `Debug` text),
  the restricted builds' M2L against the full build's, the refusals, and the blocks of
  named levels; its ignored `print_the_hashes` prints the applications' hashes, which were
  the same before and after the change on the M6 (docs/helmholtz/tasks/CH4.0h.md; again at
  CH4.0j, docs/helmholtz/tasks/CH4.0j.md). Since CH4.0j it also checks every level of the
  exponential M2L built in parts against the level formed from the public steps one by one
  (`every_level_in_parts_is_the_level_by_its_steps`; the steps run the same node and level
  parts, so the hashes are what hold them to the build before), and its ignored
  `time_a_levels_parts` prints a level's build by part on one thread (no time asserted; the time on many threads
  is the FMM's, `helmholtz_accuracy`'s build part "plane-wave tables").
- Generic over T: RealScalar. Allocate only in builders and constructors, never in
  apply functions: their temporaries come from caller-owned scratch.
- The octant and offset order are restated here from §3.12, not imported from
  tetraleaf-octree or tetraleaf-plan. Phase 3 (C3.1) tests that they agree.
- Tests name their error measure (docs/phase1/README.md, "Error measures", and
  docs/phase2/README.md). A table is compared with tetraleaf-ref on other levels in a
  dyadic domain.
- Keep the debug-mode test run under a minute. Large-p checks go into `#[ignore]` tests.
- Before finishing: `cargo clippy -p tetraleaf-tables --all-targets -- -D warnings` and
  `cargo test -p tetraleaf-tables` must pass. Tasks that add ignored tests must also pass
  `cargo test -p tetraleaf-tables --release -- --ignored`.

## Allowed dependencies
tetraleaf-math, tetraleaf-ref, num-traits; thiserror (from T7, for cache errors);
dev-dependencies: proptest.
Not allowed:
- MPI, tetraleaf-octree, tetraleaf-plan or CubeCL;
- rlst, which waits for SVD compression (C6.2). When it comes, it is used without
  its `mpi` feature, so `cargo test -p tetraleaf-tables` still needs no MPI;
- serde or another serialiser;
- rayon;
- tetraleaf-validate, not even as a dev-dependency.

Anything else needs a note in the PR.

## Test oracle
- `tetraleaf_ref::direct` for every table, and `tetraleaf_ref::rotation` for the rotation
  tables, at the canonical frames and on other levels.
- The Phase 1 physical chains (M2M after P2M, L2L exact on local polynomials).
- The symmetry identities of §3.12: the class form against the dense tables.
- A cold build for the cache.
