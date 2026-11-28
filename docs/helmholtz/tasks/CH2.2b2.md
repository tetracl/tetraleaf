# CH2.2b2 The diagonal form's tables per level in the store

Started 2026-11-28 on `tbetcke/h-ch2-2b2`. Roadmap: CH2.2b2 (item 15 of the priority list, after
CH2.2b1; split from CH2.2b on 2026-11-28). Proposal: §10 CH2.2 ("Per-level tables in
`tetraleaf-tables` with per-level cache keys | build cost and memory reported; reuse of levels
across an octave sweep shown | CH2.1"), for which this task is the diagonal form's share (CH2.2b3
the other M2L families and the sweep on Kathleen); §6.3 ("Table cache", the in-memory store since
CH2.2a's sign-off), §5.4 (the diagonal form's tables), §7 ("Build cost"); §2 (constraints 1, 2,
7, 9).

## Goal
Key the diagonal form's tables in CH2.2a's `TableStore`: each class's transfer functions per
(k̂_l, p, class, transfer build) and the conversions per (p, the level's power scale), the levels
holding them by `Arc`, so that an operator at the same k, or at k doubled on the same domain,
takes the diagonal parts of the levels it shares with an earlier one, every output bit for bit
the storeless one.

## Acceptance (the roadmap's *Done when*)
- Tables and outputs with the store bit for bit without it, cold and warm (tests: the transfer
  functions' samples and the conversions' applications in `tetraleaf-tables`; the operator's pair
  bodies; the FMM, 2 threads and on P ranks).
- At k doubled the diagonal levels from 3 reused (tests: every diagonal part of those levels taken
  from the store).

## Read first
- `tetraleaf-tables/src/helmholtz/store.rs` (keys, `Stored`, the cap's accounting by values).
- `tetraleaf-tables/src/helmholtz.rs`, `build_with` (`sources`, the report, `count_bytes`).
- `tetraleaf-tables/src/helmholtz/diagonal/transfer.rs` (`DiagonalM2l::build_by`, the parts per
  (class, ring), the interpolated build's angle tables per class) and `diagonal/mod.rs`
  (`Conversions::new`, `bytes`).
- `tetraleaf-exec/src/helmholtz/operator_diagonal.rs`, `select` and `DiagonalLevel`;
  `operator.rs`, `select_tables` (the call of `diagonal::select`, `TableTimings::diagonal`).
- Report `tetraleaf-validate/results/helmholtz-ch2-2b1.md` §3 (the diagonal tables 1.7–1.8 s at
  kD = 1000, the build's largest table part).

## Changes
- `tetraleaf-tables`:
  - `store.rs`: two keys, `PartKey::Transfer { k_hat, degree, class, build }` (one class's
    samples, every ring) and `PartKey::Conversions { degree, scale }` (the power scale's bits),
    added after the others (the key order of CH2.2a's parts, and so their eviction ties,
    unchanged); `Stored::{Samples, Conversions}`; the cap counts each part's bytes
    (`Stored::bytes`; the shifts and blocks as before). Module docs: the store holds the RCR
    tables' and the diagonal form's parts; the keys table.
  - `diagonal/transfer.rs`: `DiagonalM2l` holds each stored class's samples by `Arc` (one per
    class, the values and their order unchanged); `DiagonalM2l::build_in(p, k̂, classes, build,
    parts, store)`: the classes the store holds taken, the others built by `build_by`'s parts
    (the interpolated build's angle tables only for those), put in; `DiagonalM2l::build_report`
    (a `LevelBuild`: the classes built and reused, the computed parts' thread-seconds, the bytes),
    filled by `build_by` too. `TransferBuild` gains the key's tag.
  - `diagonal/mod.rs`: `Conversions::build_in(p, scale, store) -> (Arc<Conversions<T>>,
    LevelBuild)`, keyed by (p, s as bits).
  - The crate `CLAUDE.md` paragraph.
- `tetraleaf-exec`:
  - `operator_diagonal.rs`: `select` takes the operator's store; with one, `build_in` for both
    parts; `DiagonalLevel::conversions` an `Arc<Conversions<T>>`, `DiagonalLevel::report` the
    level's `LevelBuild` (transfer functions and conversions summed).
  - `operator.rs`: `HelmholtzOperator::diagonal_table_build()` (a `TableBuild`: per level the
    diagonal parts, the store's bytes after the build); module docs "The table store";
    `with_table_store`'s docs.
  - `fmm.rs`: `HelmholtzFmm::diagonal_table_build()`.
  - The crate `CLAUDE.md` paragraph.
- No harness change (CH2.2b3's sweep reports the families), no convention, no dependency,
  `tetraleaf-plan` and every Laplace path untouched.

## Tests that prove it
- `tetraleaf-tables/tests/helmholtz/diagonal_store.rs` (new, in the `helmholtz` test binary):
  - `DiagonalM2l::build_in` cold and warm against `build_by`: every class's samples and every
    offset's `offset_samples` bit for bit (`to_bits`), both builds, real and damped k̂, f64 and
    f32, `Serial` and the reversed three-thread map; the report (cold: every class built; warm:
    every class reused, no time); a second build with a superset of the classes builds only the
    new ones; the samples shared by `Arc` with the store.
  - Every input in the key: another k̂, another degree, the other build at one store each build
    their own classes (a key without the build or the degree fails).
  - `Conversions::build_in` cold and warm: S → F and F → R of a batch bit for bit `Conversions::new`'s,
    the second the first's `Arc`; another scale or degree its own.
  - The cap: the store's bytes the parts' (`DiagonalM2l::bytes` less the maps, `Conversions::bytes`);
    a cap of 0 keeps nothing and the tables stay whole; RCR and diagonal parts in one store.
- `tetraleaf-exec/tests/helmholtz/build.rs`, `the_operator_builds_its_diagonal_tables_in_a_store`:
  the operator under Rotation with `HelmholtzDiagonal::Tolerance` (levels with every class and
  with some; both builds), cold, warm and at k doubled: every pair body bit for bit the storeless
  operator's, the classes and bytes the same, the report (warm built 0; at k doubled every
  diagonal level from 3 reused, built 0), the store's bytes.
- `tetraleaf-exec/tests/helmholtz_fmm.rs`, `check_diagonal_store` (in `check_diagonal`, Rotation
  with the rule, both builds): cold at 1 thread, warm at 2 threads, each the storeless output bit
  for bit; warm built 0 on every rank; k doubled with the same points, the output bit for bit the
  storeless one at 2k, every diagonal level from 3 reused on every rank and at least one such
  level; on P ranks the one-rank FMM through `check_diagonal`'s own checks.
- Every existing diagonal test runs on the `Arc`-held tables (the pair, the level call, the
  modes).

H6/H4 gate rules: no bound, degree, tolerance or rule changes (only where tables come from), so no
wider scope, no pair or FMM evidence to pair and no bound to gate.

## Checks
`/verify` (fmt; Clippy default, all-targets, workspace; `cargo test`, `--workspace` at opt-level
1; docs; the MPI list at 2 and 4 ranks; tables' and exec's crate checks); `cargo deny` not needed
(no manifest change).

## Machine runs
None: the sweep with each level's build cold and warm on Kathleen is CH2.2b3's.

## Constraints and risks
- Constraint 1: no Laplace path (`tetraleaf-tables`' Helmholtz store and diagonal tables, the
  Helmholtz operator, tests).
- Constraint 2: a part is the same function of its key wherever built (each (class, ring) part a
  function of p, k̂, the class, the ring and the build alone, CH4.2c1), so the tables are bit for
  bit; the interpolated tables call libm, the same in one process.
- Constraint 7: the parts are shared by `Arc`, never copied; the store's cap counts them.
- Risk: the pair reads a class through one more pointer (`Arc`): no change to its loop.

## Pending runs
None (no machine run: CH2.2b3's).

## Results
- Bit for bit, store and no store (tests): every class's and offset's samples and the conversions'
  applications (both builds, real and damped k̂, f64 and f32, serial and the reversed three-thread
  map); the operator's pair bodies cold, warm and at k doubled (both builds); the FMM cold at 1
  thread, warm at 2 and at k doubled, at 1, 2 and 4 ranks.
- Reuse: warm, every diagonal part from the store; at k doubled on both FMM scenarios (the cube at
  kD = 40 + 2i, the clusters at 20; both builds) levels 3 and 4 take all 35 parts (34 classes and the
  conversions), level 2 builds its own; in the operator test every diagonal level from 3.
- Costs of the tests on the M6: `helmholtz_fmm` at opt-level 1 63 s at one rank (CH2.2b1 55–57 s),
  56.9 and 53.6 s at 2 and 4 ranks; at opt-level 0 the tables' `helmholtz` 43.3 s (CH2.2a 41.9 s),
  exec's `helmholtz` 124.8 s (CH2.2b1 122 s), `helmholtz_fmm` 1,063 s at load 3.5–6 (CH2.2b1 985 s
  at load 3–6, +8 %).
- The self-review (a subagent) found no blocking defect. Fixed after it: `diagonal_bytes` counts
  conversions shared by levels once; the operator test asserts a level taken whole and one in part;
  `Conversions::build_in` in f32; docs (`LevelBuild::bytes`, the harness's `--table-store` and
  `Case::table_store` in `tetraleaf-validate`, docs only, `Conversions` no longer "not cached", wraps,
  an import). Left as a note for CH2.2b3 (its roadmap line): each `build_in` is its own build of
  the LRU order, so under a cap the diagonal parts, built before the RCR tables, go first.

## Open questions
None.
