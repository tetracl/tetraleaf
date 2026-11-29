# CH2.2b3a Dense, Classes, Batched and the exponential M2L in the store

Started 2026-11-28 on `tbetcke/h-ch2-2b3a`. Roadmap: CH2.2b3 (item 15 of the priority list, after
CH2.2b2), split here into CH2.2b3a (this: the four families in the store, tests only) and CH2.2b3b
(the harness's reports of every family's parts and the sweep on Kathleen) by `/next-task`'s size
rule (three crates and a Kathleen sweep). Proposal: §10 CH2.2 ("Per-level tables in
`tetraleaf-tables` with per-level cache keys | build cost and memory reported; reuse of levels
across an octave sweep shown | CH2.1"), of which this is the last table families' share; §6.3
("Table cache", the in-memory store since CH2.2a's sign-off), §5.3 (Dense, Classes, Batched), §5.4
and CONVENTIONS §3.15 "Exponential M2L" (the waves' tables), §7 ("Build cost"); §2 (constraints 1,
2, 7, 9).

## Goal
Key the tables of Dense, Classes, Batched and the exponential M2L per level in CH2.2a's
`TableStore` (each level's matrices by (k̂_l, p_l) and family, the class transforms by degree, an
exponential M2L level by (k̂_l, p_l, the precision, the reach)), the families holding them by
`Arc`, so that an operator at the same k, or at k doubled on the same domain, takes the levels it
shares with an earlier one, every output bit for bit the storeless one.

## Acceptance (the roadmap's *Done when*, CH2.2b3's first half)
- Each family with the store bit for bit without it, cold and warm (tests: every matrix, class
  matrix, transform and wave table in `tetraleaf-tables`; the operator's pair bodies under each
  setting; the FMM at 1 and 2 threads and on P ranks).
- At k doubled the levels from 3 reused (tests: every part of those levels taken from the store).
- CH2.2b3b: the sweep under the library's defaults (W1 at 10⁶ points, kD 62.5–1000) with each
  level's build cold and warm, on Kathleen, and the harness's reports of every family.

## Read first
- `tetraleaf-tables/src/helmholtz/store.rs` (keys, `Stored`, `LevelBuild`, `TableBuild`).
- `tetraleaf-tables/src/helmholtz/dense.rs` (`build_on`, `m2l_tables`, `matrices_on`),
  `batched.rs` (`build_on`, `split`), `classes.rs` (`ClassM2l::build_on`, `CubeTransforms::new`),
  `plane_wave/merge.rs` (`PlaneWaveM2l::build_with_reach_on`, `build_levels`).
- `tetraleaf-tables/src/helmholtz/diagonal/transfer.rs`, `build_with` (CH2.2b2's pattern).
- `tetraleaf-exec/src/helmholtz/operator.rs`, `select_tables` (the four builds, `TableTimings`).

## Changes
- `tetraleaf-tables`:
  - `store.rs`: keys after CH2.2b2's (their order, and so the eviction ties of the parts before,
    unchanged): `PartKey::Matrices { family, k_hat, degree }` (one level's 316 dense matrices,
    316 batched pairs or 16 class matrices; `MatrixFamily::{Dense, Batched, Classes}`, Yukawa's
    one plane following from k̂ as in the RCR keys), `PartKey::Transforms { degree }` (the class
    transforms), `PartKey::Waves { k_hat, degree, precision, reach }` (one level's `MergeLevel`,
    the reach's bits); `Stored::{Matrices, Transforms, Waves}`; module docs' keys table.
  - `dense.rs`, `batched.rs`, `classes.rs`: each `levels` holds its values by `Arc`;
    `build_in(k̂₀, degrees, levels, parts, store)` beside `build_on`: per chosen level the store's
    part where it holds one, else the f64 RCR tables of the missing levels alone (`m2l_tables`:
    a level's M2L depends on its own k̂_l and degree only) and their matrices, put in; ClassM2l's
    transforms by degree likewise; `build_report()` (a `TableBuild`: per level the part built or
    reused, its time, its bytes; the transforms on the level of their degree, the finest such),
    filled by `build_on` too. A shared helper in `dense.rs` for the three.
  - `plane_wave/merge.rs`: `PlaneWaveM2l` holds each level by `Arc<MergeLevel>`;
    `build_with_reach_in(k̂₀, degrees, precisions, reach, parts, store)`: the store's levels taken,
    `build_levels` on the others alone (its parts per level, so each level the same bits);
    `build_report()`, its per-level time the level's parts' clocks summed (`build_levels` times
    each part).
  - The crate `CLAUDE.md`.
- `tetraleaf-exec`:
  - `operator.rs`: `select_tables` builds Dense, Classes, Batched and the waves in the operator's
    store when it has one; `HelmholtzOperator::{matrix_table_build, plane_wave_table_build}`
    (`TableBuild`s, per level; the store's bytes after each family's build).
  - `fmm.rs`: `HelmholtzFmm::{matrix_table_build, plane_wave_table_build}`.
  - The crate `CLAUDE.md`; the module docs' "The table store".
- No harness change (CH2.2b3b), no convention, no dependency, `tetraleaf-plan` and every Laplace
  path untouched (Laplace's `plane_wave` tables and `TableCache` are not these).

## Tests that prove it
- `tetraleaf-tables/tests/helmholtz/m2l_store.rs` (new, in the `helmholtz` binary):
  - Dense, Batched and Classes `build_in` cold and warm against `build_on`: every level's
    matrices (`matrix`, `planes`, class `matrix`) and the transforms' blocks bit for bit (`to_bits`),
    real, complex and (Dense) Yukawa k̂, f64 and f32, `Serial` and the reversed three-thread map;
    the reports (cold every chosen level built, warm reused, no time), `build_on`'s report.
  - The octave: k̂₀ then 2k̂₀ with the degrees one level down: every level from 3 reused.
  - Every input in the key: another k̂, another degree, another family at one store build their
    own; the class transforms shared by degree.
  - `PlaneWaveM2l::build_with_reach_in` cold and warm against `build_with_reach_on` (the levels'
    `Debug` text, as `tests/helmholtz/parts.rs` compares them), the octave, another precision and
    reach their own levels; the cap of 0 (nothing kept, the tables whole); all families in one
    store with its bytes.
- `tetraleaf-exec/tests/helmholtz/build.rs`, `the_operator_builds_its_m2l_tables_in_a_store`:
  Dense, Classes, Batched, PlaneWave and Auto at 10⁻⁶ (waves and Batched), Dense on Yukawa: cold,
  warm and at k doubled, every pair body bit for bit the storeless operator's, the bytes, the
  reports (warm built 0; at k doubled the family's levels from 3 reused, built 0).
- `tetraleaf-exec/tests/helmholtz_fmm.rs`, `check_m2l_store` (the sphere at kD = 30): Batched and
  PlaneWave (the library's defaults are `check_table_store`'s, Auto with waves and Batched and Dense
  the operator test's; amended at the self-review and the debug-time check), cold at 1 thread and
  warm at 2, each the storeless output
  bit for bit, warm built 0 on every rank; Dense and PlaneWave at k doubled, the storeless output
  at 2k, the levels from 3 reused on every rank; on P ranks the one-rank FMM through the existing
  checks of each setting.
- Every existing test of the four families runs on the `Arc`-held tables.

H6/H4 gate rules: no bound, degree, tolerance or rule changes (only where tables come from), so no
wider scope, no pair or FMM evidence to pair and no bound to gate.

## Checks
`/verify` (fmt; Clippy default, all-targets, workspace, and on stable; `cargo test`, `--workspace`
at opt-level 1; docs; the MPI list at 2 and 4 ranks; tables' and exec's crate checks, the opt-level
0 debug runs); `cargo deny` not needed (no manifest change).

## Machine runs
None: the sweep is CH2.2b3b's.

## Constraints and risks
- Constraint 1: no Laplace path (`tetraleaf-tables`' Helmholtz families, the Helmholtz operator).
- Constraint 2: a level's part is a function of its key alone (its matrices of the level's own
  RCR M2L tables, which `m2l_tables` builds bit for bit with any set of chosen levels; a wave level
  of its own (k̂_l, p, precision, reach), its parts in any map), so the tables are bit for bit.
- Constraint 7: parts shared by `Arc`, never copied; the cap counts them. Dense at 1 GiB a level
  may fill a capped store: the LRU order stands (CH2.2b2's note, reported in CH2.2b3b).
- Risk: the debug test time (Dense's f64 builds); keep the degrees small.

## Pending runs
None (no machine run: CH2.2b3b's).

## Results
- Bit for bit, store and no store (tests): every level's dense matrices, batched planes, class
  matrices and transform blocks (`to_bits`; real, damped and Yukawa k̂, f64 and f32, serial and the
  reversed three-thread map) and every wave level (`Debug` text); the operator's pair bodies under
  Dense, Classes, Batched, PlaneWave, Auto at 10⁻⁶ and Yukawa's Dense, cold, warm and at k doubled;
  the FMM under Batched and PlaneWave cold at 1 thread and warm at 2, at 1, 2 and 4 ranks (under
  Dense too before the last commit).
- Reuse: warm, every family part from the store; at k doubled every family level from 3 (the
  tables' octave on levels 3–5, the operator's, the FMM's levels 3 and 4 under Dense (before the
  last commit), Batched and PlaneWave on the sphere at kD = 30), the new coarse level built.
- Keys: a key without the family fails `every_input_of_a_matrix_part_is_in_its_key` and
  `the_m2l_families_share_a_store_and_its_cap` (checked by hand, then restored).
- Not mentioned in the plan: `PlaneWaveM2l` got a hand-written `Debug` that leaves the build's report
  out, so its text (which `tests/helmholtz/parts.rs` and the hashes compare) is the tables' alone, as
  derived before.
- Costs of the tests on the M6, at load 9–20 (another project's jobs; not comparable with CH2.2b2's
  quiet figures): `helmholtz_fmm` at opt-level 1 89 s at one rank (CH2.2b2 63 s at load 5), 147.6 and
  66.6 s at 2 and 4 ranks (CH2.2b2 56.9 and 53.6 s); the tables' new tests 12–13 s in debug, the
  operator test 22.5 s. At opt-level 0: tables' `helmholtz` 45.4 s (CH2.2b2 43.3 s), exec's
  `helmholtz` 132 s (124.8 s), `helmholtz_fmm` 1,426 s at load 6–14 with Dense in `check_m2l_store`
  (CH2.2b2 1,063 s at load 3.5–6). The FMM check then dropped Dense (Batched builds the same
  matrices through the same helper; the operator test holds Dense): 1,717 s at load 9–15, so the
  load's noise exceeds the check's cost; a quiet re-time is open. After that commit `helmholtz_fmm`
  at opt-level 1 88.3 s at one rank (load 11), 121.3 and 98.8 s at 2 and 4 ranks (load 10–15).
- The self-review (a subagent) found no blocking defect. Fixed after it: one LRU build per
  `ClassM2l::build_in` (`level_parts` takes the build number its caller began, so the matrices and
  the transforms share it), the waves and Classes under a cap of 0, the docs of `TableBuild` and
  `LevelBuild::bytes`, this plan's FMM check (Batched in place of the library's defaults, which
  `check_table_store` and the operator test's Auto at 10⁻⁶ cover). Left as notes: the operator test's
  octave relies on the dense budget choosing the same levels one down at 2k (it does at 64 MiB with
  these degrees).

## Open questions
None.
