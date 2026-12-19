# tetraleaf-tables

Purpose: precomputed operator tables, built in f64 and stored in f64 or f32, and a versioned on-disk
cache. Laplace: level-independent M2M and L2L for the 8 child octants, M2L for the 316 V-list offsets
and their 16 symmetry classes, the rotation and coaxial tables of point-and-shoot translation, and the
plane-wave M2L. The Helmholtz family (Helmholtz, Yukawa): per-level RCR tables, the M2L families
(Dense, Batched, Classes, the exponential M2L, the diagonal form), the leaf P2M and L2P, and an
in-memory store of the tables' parts. This file holds the crate's rules and checks. What each module
does, its formulas, layouts and error contracts are in its module docs (`lib.rs`, "Contents"); why it
was added and what was measured, in the task record that added it (Laplace: `docs/phase2/`,
`docs/phase6/T13-plane-wave-m2l.md`; Helmholtz: `docs/helmholtz/tasks/<ID>.md` and
`docs/helmholtz/progress.md`). The full file before it was cut to its rules (Helmholtz CHA.9a3):
`git show c5331c30:tetraleaf-tables/CLAUDE.md`.

## Map
- Laplace (Phase 2, C2.1–C2.4): `MatrixSet`, `geometry` (octants, offsets, canonical frames of
  §3.12), `octant` (M2M, L2L), `m2l` (dense and 16-class M2L), `rotation` (rotation and coaxial
  tables), `symmetry` (the cube group O_h, the classes, T_M and T_L), `cache` (`TableCache`).
- `plane_wave` (Phase 6 T13, C6.5): the plane-wave M2L of CONVENTIONS §3.14.
- `parts` (Helmholtz CH4.0h): a build's parts on a caller's map.
- `helmholtz` (CONVENTIONS §3.15): `HelmholtzTables` (RCR, per level; Yukawa's real tables), `store`
  (`TableStore`), `range` (the f64 limits), `dense`, `batched`, `classes` (the matrix M2L families),
  `shared` (their values owned or held by a caller, CH8.0b; the diagonal form's CH8.0c1),
  `plane_wave` (with `quadrature`, `pair`, `merge`: the exponential M2L), `diagonal` (with `level`,
  `transfer`, `symmetry`: the diagonal form), `leaf` (`LeafP2m`, `LeafL2p`, `LeafDipoles`), `device` (read-only arrays of the RCR
  translations for `tetraleaf-kernels`' `helmholtz_rcr`, CH7.1a).

## Rules
- Conventions: read docs/CONVENTIONS.md before changing any formula, cite it as `CONVENTIONS §3.x`, and
  never change a convention here. Geometry, table layout and symmetry follow §3.12; the Laplace
  translations are those of §3.11, reached only through tetraleaf-ref; the Helmholtz family's are
  §3.15's.
- `unsafe_code = "forbid"` (`Cargo.toml`). Generic over `T: RealScalar`. Allocate only in builders and
  constructors, never in applications: their temporaries come from caller-owned scratch
  (`M2lScratch`, `RotationScratch`, `HelmholtzScratch`, `P2mScratch`, `L2pScratch`, the diagonal
  form's `LevelBuffers`).

### Built from the oracle, in f64
- A table is built in f64 by applying tetraleaf-ref's operators at the canonical frames of §3.12
  (column k: the operator on the k-th unit vector into a zeroed output), and an f32 table is the f64
  table rounded entry by entry. Never build in f32; never re-derive an operator formula here.
- Four exceptions restate a formula or an application. Each keeps in step with what it restates, is
  checked against its trusted path (below, "Features"), and is not in the on-disk cache:
  - `plane_wave`: Laplace's plane-wave M2L has no operator in tetraleaf-ref; its tables follow §3.14's
    formulas (built in f64, rounded to T), checked against `tetraleaf_ref::direct::m2l`.
  - `helmholtz` (RCR): the coaxial tables come from `tetraleaf_ref::helmholtz::rcr::{m2m_table,
    l2l_table, m2l_table}`, but the stored form's factors folded into them, and the three steps of
    the application, restate `rcr`'s private `translate` in its order of operations; Yukawa's real
    tables (k̂₀ = iκ̂₀) are the real parts of `rcr`'s `_yukawa` coefficients, formed in f64 and rounded
    once. `dense`, `batched` and `classes` are built from it (Rotation's M2L of e_j), and the
    exponential M2L (`helmholtz::plane_wave`) from CONVENTIONS §3.15 "Exponential M2L", checked
    against RCR.
  - `helmholtz::diagonal`: the conversions from `tetraleaf_ref::helmholtz::diagonal::Grid`'s θ-factors,
    weights and azimuth tables times sⁿ, and the transfer functions from ref's `Transfer` (or its
    `AngleTable`, interpolated) times the RCR M2L's factor formed as `HelmholtzTables` forms it; nothing
    derived that the reference does not hold. The transforms are not ref's order of operations, so they
    agree to rounding.
  - `helmholtz::leaf`: `LeafP2m` and `LeafL2p` restate `tetraleaf_ref::helmholtz::leaf::{p2m, l2p}`
    (and their `_yukawa` forms) in the reference's order of products, for a leaf's points 16 lanes at a
    time; no table but the harmonics' coefficients. `LeafDipoles` (CH9.0c3) restates `p2m_dipoles` and
    `p2l_dipoles` (and the `_yukawa` forms) on the same routines, the gradient projected on ρ̂, θ̂, φ̂
    rather than formed in Cartesian components. ρ is `sqrt` of the squares (ref: `hypot`), so they
    meet a contract (the module docs', C = 10), not ref's bits. The under-range τ (2⁻¹⁰⁰ in f32, 2⁻⁹⁰⁰
    in f64) is restated from tetraleaf-math.
- Fixture data are regenerated only by their scripts, their notices kept: FMM3D's Laplace quadratures
  (`plane_wave/quadrature_data.rs`) by `tools/fixtures/plane_wave_quadrature.sh`, its Helmholtz ones
  (`helmholtz/plane_wave/hwts_iprec{1,2,3}.txt`, NIST's notice and a dated change note) by
  `tools/fixtures/helmholtz_pw_quadrature.sh`.

### Keys, the store and the range
- Tables are keyed by exact integer classes of their shifts, never by a floating-point value
  (`rotation`'s and `helmholtz`'s: 15 values of |d|², 49 polar angles, the azimuth per offset from
  (d_x, d_y)/gcd), their values formed from the integers by correctly rounded square roots and
  quotients, so the classes are the same on every machine.
- The Helmholtz family is not in the on-disk `TableCache`. Each family has one `build(…, parts, store)`
  (CHA.5e): given an in-memory `TableStore`, it takes each part from it where it is there and puts it
  there where it is built. A part's value is the same function of its key wherever it is built, so a build
  with a store is the build without one bit for bit. Keep every key holding every input of its part: a new
  input of a part goes into its key (`store`'s module docs, "Keys"). The store tests check every input of
  a key (a part built with one input changed is not reused); a key without one of its inputs fails them,
  which CH2.2a, CH2.2b2 and CH2.2b3a showed by hand (their records). New `PartKey` variants go after the
  old, so the eviction's ties keep their order; `Stored::bytes` counts a new part's bytes.
- Eviction: least recently used by build, ties in key order, down to a byte cap. Without a guard each
  build call with a store is one build; `TableStore::begin_build`'s `StoreBuild` guard makes every such
  call while it is open (on any thread) one build, inserts evict nothing, and the outermost guard's drop
  evicts down to the cap. A build that looks a part up after inserting others holds a guard
  (`ClassM2l::build`'s transforms).
- `helmholtz::range` states the f64 limits of the RCR tables (the translations' power factor, the M2L's
  recursion) and `check` refuses a tree's degrees before any table is built, from k̂₀, the degrees and
  the levels alone (constraint 9). Keep it in step with `HelmholtzTables::build`'s parts; `Shift::new`'s
  finiteness assert is the net under it. f32 tables (the f64 rounded): `check_for` with `Width::F32` also
  holds every stored M2L coefficient (and M2M's and L2L's) to f32's largest value (CH7.7).

### Order of operations and bits
- Builds are deterministic: the same inputs give bit-identical tables and cache files. The crate runs no
  thread. A builder may cut its work into parts for a caller's `parts::Parts` (`Serial`, or
  `tetraleaf-exec`'s pool; amended from "serial" at CH4.0h, the user on #221): each part a function of
  the build's inputs and its number alone, the results put together in part order, so the tables are
  the serial build's bit for bit on any map (`tests/helmholtz/parts.rs`, a reversed three-thread map).
- `mul_add` only where a `tetraleaf-simd` kernel restates the chain: Laplace `plane_wave`'s
  `waves_from_modes`, `sums_from_waves`, `shift_add` and `shift` use `mul_add`, and `add` is the plain
  sum; they define `WaveKernel`'s chains (keep the two in step); everything else rounds products and sums
  apart (an x86_64 build without `fma` makes `mul_add` a library call). The Helmholtz exponential M2L,
  the diagonal form and the leaf operators use none.
- The diagonal form's products are one column kernel (`tetraleaf_simd::DiagonalKernel::product`, Helmholtz
  CH4.2d; the tests' `gemm_acc` restates its chain: each element its chain over the inner index ascending),
  so a box's bits never depend on its batch, position, `BLOCK_BOXES`, `RING_BLOCK` or the ISA: no `mul_add`,
  no reassociation, no sum across boxes. `pair_with` runs the pair through `DiagonalKernel::pair`;
  `pair`, the scalar loop, is its oracle (`tests/helmholtz/diagonal_isa.rs`) and tetraleaf-exec's level call (faster on short runs, group F). Its level driver (`m2l_level`) fixes the order of
  each target's pairs, and tetraleaf-exec's threaded level call keeps it. The leaf operators: `LeafP2m`
  sums the lanes pairwise in a fixed order, so a leaf's multipole depends on its points and charges in
  their order alone; in `LeafL2p` no lane reads another, so a target's outputs depend on its offset and
  the locals alone. In both, vector v is the one-vector call's bits.
- The orders that must agree bit for bit, and say so when they do not: Dense's application chain is what
  Batched must equal (one plane bit for bit; two planes to rounding, said); a class's representative into
  a zero local is Dense's bits; `m2l_contribution` then `add_m2l_contribution` is `m2l`; `build` with
  `TableChoice::new` is `with_m2l_degrees` at q = p; the exponential M2L's `shift` is `shift_add` from
  zero but for the sign of a zero; the gather, Legendre steps and scatter of `s2f_modes` and `f2r_modes`
  are `s2f`'s and `f2r`'s code, bit for bit (the φ step between differs, to rounding); the potentials with
  gradients are those without; several vectors by columns (`scratch_for`, CH9.2a) are each vector's call with `scratch()`.
- The interpolated diagonal tables call libm (`atan2`, `sin`, `exp`): the same on every thread and rank
  of a run, not bit for bit between libms.
- A change meant to keep the tables' bits shows it: `tests/helmholtz/parts.rs`'s ignored
  `print_the_hashes` before and after, the result in the pull request.

### Layout
- The translation matrices (`MatrixSet`'s families; Dense's, Batched's and Classes' matrices) are
  column-major with output = A · input. The per-degree blocks (rotation, coaxial, y-blocks, Oⁿ) and the
  diagonal form's product tables are row-major, as their module docs state.
- Every operator application (M2M, L2L, M2L, F → R, P2M, L2P) accumulates (+=). The ones that write
  their output say so in their docs: the diagonal form's S → F (`s2f` and its `_into`, `_strides` and
  `_modes` forms, as the reference does), `m2l_contribution`, and the plane-wave steps. No table holds
  1/(4π) (§3.1).
- The signature buffers' layout (`diagonal::level`: each box's first sample on a 64-byte line, aligned
  in safe Rust) is the crate's, not a convention.
- The octant and offset order are restated here from §3.12, not imported from tetraleaf-octree or
  tetraleaf-plan; tetraleaf-exec's `tests/geometry/table_order.rs` checks that they agree (C3.1).

### Rules that read a rule elsewhere
- The exponential M2L's precision per level (`merge::select`, `precision_for_tolerance`,
  `precision_for_degree`; the thresholds `PLANE_WAVE_MIN_TOLERANCE`, `RESOLVING_STEP_TOLERANCE`,
  `RESOLVING_MIN_TOLERANCE`, `MAX_PLANE_WAVE_DEGREE`) is a function of k, w_l, p_l and ε (constraint 9).
  A change to it changes the FMM's errors: rerun `tools/helmholtz/ch6-1e-runs.sh verify` and
  tetraleaf-exec's `tests/helmholtz_m2l.rs` and `tests/helmholtz_yukawa.rs` (split from `helmholtz_fmm.rs`
  at Helmholtz CHA.8a).
- The quadratures' counts (Helmholtz: a Bessel bound per node, not FMM3D's; the corner's reach the
  default, CH6.2g; Laplace: `nodes_for_degree`, the study of the ignored `level_every_degree`) change the
  waves of every level: rerun the ignored `the_counts_on_every_domain` (or `level_every_degree`),
  `spikes/pw-quadrature`'s `examples/counts.rs` (Helmholtz; the wave counts against FMM3D's) and
  tetraleaf-exec's gates.
- Tests that restate tetraleaf-exec's degree rule (this crate cannot depend on it):
  `plane_wave_yukawa.rs`' `term_tolerance` and `plateau` (the Yukawa term, `DegreeRule::plateau`) and
  `plane_wave_merge.rs`' `the_rule_pairs_degrees_with_precisions` (`MAX_PLANE_WAVE_DEGREE`, the
  calibrated plateau at `PLANE_WAVE_MIN_TOLERANCE`) follow the default rule; a change to its constants
  changes them too. `diagonal_transfer.rs`' and `plane_wave_pair.rs`' `calibrated_degree` restate
  `DegreeRule::CH3_3`, frozen for their studies (CH4.3a, CH6.1f), and do not follow it.
- `diagonal::transfer`'s `class_bounds` is the diagonal rule's input, not the rule (tetraleaf-exec's).

## Features
One line each: the module docs, the record, the tests (`tests/<family>/`); ignored tests run in release.
Laplace (records `docs/phase2/T*.md`, `docs/phase6/T13-plane-wave-m2l.md`):
- Octant and M2L tables (C2.1, C2.2; T3–T5): `octant`, `m2l`, `symmetry`; `tests/{octant,m2l,symmetry}/`.
- Rotation tables (C2.3; T6): `rotation`; `tests/rotation/`.
- The cache (C2.4; T7): `cache`; `tests/cache/` (a cold build the oracle).
- Plane-wave M2L (C6.5; T13): `plane_wave`; `src/plane_wave/tests.rs` (levels 2, 9 and 16 within the
  quadrature's bound; ignored `pair_m2l_every_degree`, `level_every_degree`); device arrays (Helmholtz
  CH7.5a): `outgoing_powers`, `incoming_powers`, `multipole_rotation`, `local_rotation`,
  `child_shifts`, checked by `arrays_match_the_steps`.

Helmholtz (records `docs/helmholtz/tasks/<ID>.md`; tests in `tests/helmholtz/`):
- RCR tables (CH3.1a; two degrees CH6.1h; contributions CH4.0i; some level pairs' translations alone,
  `TableChoice::translation_levels`, CH8.3; several vectors by columns, `scratch_for`, CH9.2a): `helmholtz`; `main.rs`
  (against `rcr` within 2e-13 × max(1, |k̂| a) in the FMM-weighted measure), `contribution.rs`, `parts.rs`'
  `the_translations_of_some_level_pairs_alone`, `columns.rs` (every vector the one-vector call's bits).
- The device's arrays (CH7.1a): `helmholtz::device`; `device_arrays.rs` (the three steps restated from them, the
  applications bit for bit). Keep them in step with `translate`'s order.
- Yukawa's tables (CH2.1a; Batched and Classes CH2.1d1): `helmholtz`, "Yukawa"; `yukawa.rs`.
- Dense, Batched, Classes (CH3.2a, CH3.2c, CH3.2b; `select_within` CH3.2d): `dense`, `batched`,
  `classes`; `dense.rs`, `batched.rs`, `classes.rs`.
- Their values held by a caller (CH8.0b; `from_shared`, `level_values`; the diagonal form's
  `DiagonalM2l` and `Conversions` CH8.0c1; the RCR tables' `part_lens`, `build_share`, `from_shared`
  CH8.0c3): `shared`, `helmholtz` "Held values"; `shared.rs`, `diagonal_shared.rs`, `rcr_shared.rs`
  (the built tables bit for bit). The crate never sees MPI: tetraleaf-exec's holder reads a node window.
- Builds in parts (CH4.0h; the exponential M2L within a level CH4.0j): `parts`, `merge` "The build in
  parts"; `parts.rs` (ignored `print_the_hashes`, `time_a_levels_parts`).
- The store (CH2.2a RCR, CH2.2b2 diagonal, CH2.2b3a M2L families, CH2.2c `begin_build`): `store`;
  `store.rs`, `diagonal_store.rs`, `m2l_store.rs`, `store_build.rs`.
- The f64 range (CH2.3b): `range`; `range.rs`.
- Exponential M2L: quadratures (CH6.1a; reach CH6.2e, corner kept CH6.2g), `quadrature`,
  `plane_wave_quadrature.rs` (ignored `the_counts_on_every_domain`, about 6 min;
  `the_counts_for_a_smaller_reach_on_every_domain`, about 8 min); the pair (CH6.1c; degree-matched
  study CH6.1f), `pair`, `plane_wave_pair.rs` (RCR within 3× the stated error at resolving degrees;
  ignored `degree_study`, `degree_matched_study`, about 35 min); the merge and its precision rule
  (CH6.1d, CH6.1e, CH6.1g), `merge`, `plane_wave_merge.rs`; the read-only accessors for a device (CH7.5d1:
  `cos_table`, `sin_table`, `outgoing_factors`, `incoming_factors`, `frame_blocks`, `source_shift_index`,
  `source_shift_at`), restated bit for bit by `plane_wave_device.rs`; Yukawa (CH2.1d2, CH2.1d2b),
  `pair` "Yukawa", `plane_wave_yukawa.rs` (ignored `yukawa_against_rcr_on_every_domain`,
  `yukawa_pairs_at_the_fmms_degrees`); Yukawa's halved layout (group D's CH2.1d3d: `build`'s `halved`, keyed in
  `PartKey::Waves`; `PlaneWaveLevel::halved`, `NodeBlock::full`, `Quadrature::halved_wave_count`; the fold in
  `sums_from_waves`; real and complex k unchanged; a device reads full waves only), `halved_yukawa_waves_are_the_full_ones`.
- Diagonal form: conversions (CH4.1a; modes CH4.6a1; the layout's accessors for a device, CH7.4a:
  `legendre_offsets`, `phi_offsets`, `bases`, `azimuth_map`, restated bit for bit by
  `the_layout_accessors_restate_the_transforms`), `diagonal`, `diagonal.rs` (256 u),
  `diagonal_modes.rs`; the level's buffers and driver (CH4.1b; strides and relayout CH4.2b1),
  `diagonal::level`, `diagonal_level.rs`; the classes as O_h elements (CH4.1b, review 2026-11-19, C5),
  `diagonal::symmetry`, `diagonal_level.rs`; transfer functions (CH4.2a; interpolated build and build by
  ring CH4.2c1; bound on the FMM's levels CH4.3a), `diagonal::transfer`, `diagonal_transfer.rs` (within
  2E of RCR; ignored large degrees, `time_one_class`, `the_bound_on_the_fmms_levels`, 9–15 min).
- Leaf P2M and L2P (CH4.9a2b, CH4.9b2; Yukawa CH2.1c, CH2.1e): `leaf`; `leaf.rs`, `l2p.rs`,
  `leaf_yukawa.rs`, `l2p_yukawa.rs` (the module docs' contracts, C = 10). The dipoles' P2M and P2L
  (CH9.0c3): `leaf::dipoles`; `leaf_dipoles.rs` (the contract, C = 10; real moments as complex ones'
  real plane, Yukawa's columns, bit for bit).

## Tests
- Every fast path is tested against a slower trusted path ("Test oracle"); a test names its error
  measure (`lib.rs`, "Error measures"; docs/phase1/README.md and docs/phase2/README.md). A table is
  compared with tetraleaf-ref on other levels in a dyadic domain, or with a documented tolerance that
  accounts for the centres' rounding.
- Keep the debug-mode test run under a minute; large-p and every-domain checks go into `#[ignore]`
  tests, and the record notes their time.
- The tests need no MPI.

## Before finishing
- `cargo clippy -p tetraleaf-tables --all-targets -- -D warnings` and `cargo test -p tetraleaf-tables`.
- A task that adds or touches ignored tests: `cargo test -p tetraleaf-tables --release -- --ignored`
  (or the named ones; the longest take 35 minutes).
- A change to a restated application: the consumer's checks too (tetraleaf-exec's, and
  `cargo clippy -p tetraleaf-simd --all-targets -- -D warnings` with its tests for `WaveKernel`'s
  chains; for the device arrays (`arrays_match_the_steps`) tetraleaf-kernels' checks, root AGENTS.md).

## Allowed dependencies
tetraleaf-math, tetraleaf-ref, num-traits, thiserror (the cache's errors), tetraleaf-simd (the diagonal form's
kernels, Helmholtz CH4.2d; so its `Conversions` and `pair_with` take `SimdScalar`); dev-dependencies: proptest,
tetraleaf-test-support (the tests' generator, Helmholtz CHA.4).
Not allowed: MPI, tetraleaf-octree, tetraleaf-plan or CubeCL; rlst (foreseen for C6.2's SVD
compression, dropped at Phase 6 T1; if it comes, without its `mpi` feature, so that the tests still
need no MPI); serde or another serialiser; rayon (threads come from the caller's `Parts`);
tetraleaf-validate, not even as a dev-dependency. Anything else needs a note in the PR.

## Test oracle
- Laplace: `tetraleaf_ref::direct` for every table, `tetraleaf_ref::rotation` for the rotation tables,
  at the canonical frames and on other levels; the Phase 1 physical chains (M2M after P2M, L2L exact on
  local polynomials); the symmetry identities of §3.12 (the class form against the dense tables); a
  cold build for the cache.
- Helmholtz: `tetraleaf_ref::helmholtz::rcr` (and its `_yukawa` forms) for the RCR tables and, through
  Rotation, the M2L families and the exponential M2L; ref's `diagonal` (`s2f`, `f2r`, `m2l`,
  `Transfer`) for the diagonal form, and RCR for its error bound 2E; ref's `leaf::{p2m, l2p}` for the
  leaf operators; the kernel e^{iκ|u|}/|u| for the quadratures, and the direct sum where RCR itself errs
  beyond the stated error; the serial build, bit for bit, for every build in parts or with a store.
