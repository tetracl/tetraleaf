# CH2.2c One store build per operator

Started 2026-11-29 on `tbetcke/h-ch2-2c`. Roadmap: "CH2.2c One store build per operator" (H2,
priority item 15, before CH2.3; added at CH2.2b3b, signed off 2026-11-29: "Q1 as recommended",
#281). Proposal: §10 CH2.2 (the parent row; CH2.2c has no row of its own); §6.3 "Table cache"
(as built since CH2.2a); §2 constraints 2 and 7.

## Goal
A store capped below one operator's tables keeps the octave's reuse: the operator's table builds
form one build of the store's least-recently-used order, with eviction at its end.

## Acceptance (roadmap, CH2.2c's *Done when*; the parent row of proposal §10, CH2.2: "build cost and memory reported; reuse of levels across an octave sweep shown")
A store build spans several `build_in` calls with eviction at its end (`tetraleaf-tables`' store
API), and `select_tables` makes one across its families and levels (`tetraleaf-exec`); the capped
sweep (`tools/helmholtz/tasks/ch2-2b3b-runs.sh capped`, 256 MiB) reuses at every kD what the uncapped
store reuses, outputs bit for bit (tests: a cap below one operator's tables, warm and at k
doubled).

## Read first
- `tetraleaf-validate/results/helmholtz-ch2-2b3b.md` §5 (the loss and its cause: each `build_in` is
  one LRU build; the diagonal form makes two per level, coarse first, so level 2's insert at
  kD = 1000 evicts levels 3–6's and the RCR tables' parts of kD = 500 before they are read).
- `tetraleaf-tables/src/helmholtz/store.rs` (`TableStore::{begin, get, insert}`, "Memory and
  eviction"); the six `build_in`s (`HelmholtzTables::build_in` and `set_m2l_blocks_in`,
  `DenseM2l`, `BatchedM2l`, `ClassM2l`, `PlaneWaveM2l::build_with_reach_in`, `DiagonalM2l`,
  `Conversions`), each `begin` then `get` then `insert`.
- `tetraleaf-exec/src/helmholtz/operator.rs` `select_tables` (waves, matrices, diagonal form via
  `operator_diagonal::select`, then the RCR tables), "The table store" module docs.
- `tetraleaf-validate/src/helmholtz_accuracy.rs` `table_levels` (`Row::table_store_bytes`, the
  "store MB" the tables script reads as the store after the run).

## Changes
- `tetraleaf-tables` (`helmholtz::store`): `TableStore::begin_build(&self) -> StoreBuild<'_, T>`,
  a guard. While one is open every `build_in` on the store takes the open build's number in the
  LRU order (`begin`) and `insert` puts its parts without evicting; when the last open guard drops,
  the store evicts the least recently used (by build, ties in key order) until it fits its cap.
  Guards nest (a count); a `build_in` with no guard open is its own build, as before. Builds on
  other threads during an open guard join it (documented). Within an open build the store may hold
  more than its cap: the cap plus the build's new parts, which its tables hold anyway, so what the
  store alone keeps alive stays within the cap (constraint 7). Module docs ("Memory and eviction")
  and the crate `CLAUDE.md` updated. No `build_in` signature changes.
- `tetraleaf-exec` (`helmholtz::operator`): `select_tables` opens one store build before the waves'
  build and drops it after the RCR tables' (`build_in` or `set_m2l_blocks_in`), so all four families
  and every level are one build. `HelmholtzOperator::table_store_bytes()` and
  `HelmholtzFmm::table_store_bytes()`: the store's bytes after the operator's store build (after its
  eviction), `None` without a store. The families' `TableBuild::store_bytes` stay the store's bytes
  after each family's build, now inside the operator's store build (before its eviction): docs say so.
  Module docs ("The table store") and crate `CLAUDE.md`.
- `tetraleaf-validate` (`helmholtz_accuracy`): `Row::table_store_bytes` from
  `HelmholtzFmm::table_store_bytes` (the store after the operator's build, the largest rank's)
  in place of the RCR report's `store_bytes`, so the "store MB" column the tables script reads as
  the store after the run is that, with eviction. Docs of `--table-store`.
- No convention, no dependency, no `tetraleaf-plan` change, no Laplace path. No new report script:
  the sweep runs the existing `ch2-2b3b-runs.sh` and `ch2-2b3b-tables.py capped`.

## Tests that prove it
- `tetraleaf-tables/tests/helmholtz/store_build.rs`, new tests (no MPI):
  - `a_store_build_spans_several_builds`: the CH2.2b3b loss in small. A store filled by an
    operator-like sequence at k̂₀ (two `DiagonalM2l::build_in` levels and their `Conversions`, then
    `HelmholtzTables::build_in`), capped at exactly the bytes it holds; then the sequence at 2k̂₀,
    degrees one level down, coarse first. Without a store build the coarse level's insert evicts the
    finer level's parts (the finer level reused 0, asserted, the loss as CH2.2b3b measured); inside
    one `begin_build` every finer level and the RCR levels from 3 are reused as with an unbounded
    store, and after the guard drops the store fits its cap. Tables bit for bit `build_by`'s.
  - `eviction_at_the_end_of_a_store_build`: nested guards evict only when the outer one drops; the
    parts kept are the most recent by build, ties in key order, the same on two runs; a cap of 0
    inside a store build shares parts across its `build_in` calls (a second call reads the first's
    part: built 0) and keeps nothing after it.
- `tetraleaf-exec/tests/helmholtz/build.rs`, `a_capped_store_keeps_the_octave` (Rotation with the
  diagonal form at 10⁻¹⁰, Direct build, k = 30 then 60, the degrees one level down, as
  `the_operator_builds_its_diagonal_tables_in_a_store`; a pool of 3):
  - at k doubled, a store capped at the bytes of the operator at k (it fits) but below the operator
    at 2k: every family's parts built and reused per level equal the unbounded store's (RCR and
    diagonal reports), the store after the build within its cap (`table_store_bytes`), every pair
    body bit for bit the storeless operator's at 2k;
  - warm, a cap below one operator's tables (half its bytes): the second operator at k builds
    exactly the parts the store did not keep (built = the cold build's parts − the store's entries),
    the store within its cap after each build, pair bodies bit for bit;
  - fails on `main`'s store (no store build): the octave rebuilds every level from 3 (checked by
    hand by leaving `select_tables`' store build out, restored).
  - (Added after the self-review.) `the_class_matrices_never_evict_their_transforms`:
    `ClassM2l::build_in` puts its matrices before it looks its transforms up, so under a cap the
    matrices' insert evicted the transforms (one LRU number since CH2.2b3a, two inserts); one store
    build inside the call keeps them (fails without it: the transforms built again).
- `tetraleaf-validate/tests/helmholtz_accuracy.rs` `check_family_tables`: `table_store_bytes` the
  store's bytes after the run (unbounded: the RCR report's, as before).
- `tests/helmholtz_fmm.rs`: none new; `check_table_store`, `check_diagonal_store` and
  `check_m2l_store` (storeless bits, unbounded stores) must stay green with the store build.

## Checks
`/verify` (fmt; Clippy default, all-targets, workspace, stable 1.100; `cargo test` and
`--workspace` at opt-level 1; docs; the MPI list at 2 and 4 ranks, since `tetraleaf-exec`'s
operator changes; `tetraleaf-tables`' and `tetraleaf-exec`'s crate checks; the debug run of
`tests/helmholtz_accuracy.rs`); `cargo deny` not needed (no manifest change).

## Machine runs
Kathleen, `run.sbatch`, `singlenode`, one node, 1 × 40, `--exclude=node-c11b-004,node-c11b-013`:
the release build of `helmholtz_accuracy`, then `tools/helmholtz/tasks/ch2-2b3b-runs.sh <out> real capped`
(CAP_MB 256, the default): the uncapped sweep (store and cold launches) and the capped one, W1 at
10⁶ points, kD 62.5–1000, ε = 10⁻⁶, the defaults named. Decides the acceptance: `ch2-2b3b-tables.py
capped` shows the capped store's built and reused equal to the uncapped store's at every kD
(CH2.2b3b: 197 built and 2 reused against 43 and 156 at kD = 1000), checksums the cold launch's, the
store after each kD within 256 MiB. Counts and checksums decide; times are reported only, each
setting its own launch (review 2026-11-24, B12). Report: `tetraleaf-validate/results/helmholtz-ch2-2c.md`.

## Constraints and risks
- Constraint 1: no Laplace path (`tetraleaf-tables`' Helmholtz store, the Helmholtz operator, the
  Helmholtz harness).
- Constraint 2: a part from the store is the part built from its key, so outputs are bit for bit
  the storeless ones whatever the store holds; the tests and checksums hold it.
- Constraint 7: inside the operator's build the store may exceed its cap by the operator's new
  parts, which its tables hold anyway; the store's extra memory stays the cap. Stated in the docs
  and the report.
- Risk: the LRU order within one operator changes (its parts now tie and fall back to key order), so
  which parts a capped store keeps after an operator changes; no output depends on it.
- Risk: a build on another thread while a guard is open joins the open build (documented; the
  operator's builds run from its calling thread).

## Pending runs
None. Kathleen job 677498 on node-c11a-023, 2026-11-29 13:07–13:11 (`run.sbatch`, `singlenode`,
`--exclude=node-c11b-004,node-c11b-013`): the release build of `helmholtz_accuracy` at cec8199, then
`tools/helmholtz/tasks/ch2-2b3b-runs.sh <out> real capped`; every launch exit 0 (the later commits: docs,
records and the Classes build, which these runs do not reach). Outputs in
`~/projects/fmm-archive/kathleen/runs/ch2-2c/` with the job's log.

## Results (the report `tetraleaf-validate/results/helmholtz-ch2-2c.md`)
- The capped sweep at 256 MiB builds and reuses at every kD what the uncapped store does (kD = 1000:
  43 built, 156 reused; CH2.2b3b 197 and 2); checksums the cold launch's; the store after each kD
  within the cap (263.9 MB of 268.4 MB at kD = 1000), 543 MB inside the operator's build there; rank
  0's peak resident 8,008 MB against 8,006 MB uncapped; capped tables 2.22 s, uncapped 2.22 s, cold
  2.62 s (reported only).
- The uncapped sweep's parts, bytes and store sizes are CH2.2b3b's at every kD.
- Tests: `store_build.rs` (2) and `a_capped_store_keeps_the_octave` pass, and fail with the guard
  disabled (no eviction inside the build) or `select_tables`' store build left out (every level
  from 3 rebuilt: the CH2.2b3b loss in small), both checked by hand and restored; and the Classes
  build's own store build (the self-review's finding; its test fails without it).

## Open questions
None so far.
