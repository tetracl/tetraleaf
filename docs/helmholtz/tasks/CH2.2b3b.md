# CH2.2b3b The harness's table reports and the sweep

Started 2026-11-29 on `tbetcke/h-ch2-2b3b`. Roadmap: CH2.2b3b (item 15 of the priority list, after
CH2.2b3a; the second half of CH2.2b3, and with it the last of CH2.2b and CH2.2). Proposal: §10 CH2.2
("Per-level tables in `tetraleaf-tables` with per-level cache keys | build cost and memory reported;
reuse of levels across an octave sweep shown | CH2.1"); §6.3 ("Table cache", the in-memory store
since CH2.2a's sign-off), §7 ("Build cost"); §2 (constraints 1, 2, 7).

## Goal
Report every table family's build per level in `helmholtz_accuracy` (the RCR tables' since CH2.2a;
now the exponential M2L's, the matrices' of Dense, Classes and Batched, and the diagonal form's), and
run the octave sweep under the library's defaults on Kathleen with each level's build cold and warm,
so that CH2.2's "build cost and memory reported; reuse of levels across an octave sweep shown" holds
for every family.

## Acceptance (the roadmap's *Done when*, and CH2.2's proposal §10 row)
- The harness reports every family's parts per level (the RCR tables', the diagonal form's, the
  matrices', the waves'): built, reused, thread-seconds, bytes, the store's bytes (test).
- The sweep under the library's defaults (W1 at 10⁶ points, kD 62.5–1000) with each level's build
  cold and warm, on Kathleen; outputs with the store the storeless outputs (checksums).
- CH2.2b2's Also: the diagonal form's parts per level in the harness, and the docs of
  `--table-store` saying that every family counts against its cap, in the LRU order of the builds
  (waves, matrices, diagonal form, RCR tables).
- CH2.2 as a whole: build cost and memory reported (the tables "Build", "RCR tables by level" and
  the new "M2L tables by level"); reuse of levels across an octave sweep shown for every family the
  defaults build, and for Dense, Classes, Batched and the waves named (the `families` stage).

## Read first
- `tetraleaf-validate/src/helmholtz_accuracy.rs`: `TableLevel`, `table_levels`, `Row::{table_levels,
  table_store_bytes}`, `BUILD_PARTS`.
- `tetraleaf-validate/examples/helmholtz_accuracy.rs`: `--table-store`, `table_lines`, the table
  "RCR tables by level".
- `tetraleaf-exec/src/helmholtz/fmm.rs`: `HelmholtzFmm::{table_build, diagonal_table_build,
  matrix_table_build, plane_wave_table_build}`; `operator.rs`, `select_tables` (the build order:
  waves, matrices, diagonal, RCR; each report's `store_bytes` after its own build).
- `tools/helmholtz/ch2-2a-runs.sh`, `ch2-2a-tables.py`; report `results/helmholtz-ch2-2a.md`.

## Changes
- `tetraleaf-validate/src/helmholtz_accuracy.rs`:
  - `TableFamily` (`PlaneWaves`, `Matrices`, `Diagonal`; `name()`: `waves`, `matrices`, `diagonal`)
    and `FamilyTables { family, levels: Vec<TableLevel>, store_bytes: Option<usize> }`;
    `Row::family_tables: Vec<FamilyTables>` (the three, in the build's order), from the FMM's
    three reports reduced over the ranks as `table_levels` reduces the RCR one (the same helper,
    taking a `&TableBuild`). `TableLevel`'s k̂_l, p_l and q_l stay the level's (the tables');
    "RCR tables by level" and `Row::table_levels` unchanged, so CH2.2a's script still reads them.
- `tetraleaf-validate/examples/helmholtz_accuracy.rs`: a table "M2L tables by level" (with
  `--table-store` or `--levels`) after "RCR tables by level": a row per run, family and level with
  a part (built or reused), columns as "RCR tables by level" plus "family", its "store MB" the
  store after that family's build; the module docs of `--table-store` (every family in the store
  and its cap, the order of the builds).
- `tetraleaf-validate/CLAUDE.md`: the CH2.2b3b paragraph.
- `tools/helmholtz/ch2-2b3b-runs.sh` (CH2.2a's script's form; stages `smoke`, `real`, `repeat`,
  `families`, `capped`) and `ch2-2b3b-tables.py` (on `common.py`: `sweep`, `levels`, `families`,
  `selftest`).
- Report `tetraleaf-validate/results/helmholtz-ch2-2b3b.md`.
- No library change, no convention, no dependency, no Laplace path, `tetraleaf-plan` untouched.

## Tests that prove it
- `tetraleaf-validate/tests/helmholtz_accuracy.rs`, `check_family_tables` (new, in the one MPI
  test; W1 at 3,000 points, ε = 10⁻⁴, `case`'s tree): Batched, PlaneWave and Rotation with the
  diagonal form by its rule, each sharing a store over kD = 15, 30, 30:
  - every run's three families, `levels.len()` the tree's levels; the storeless run's rows the same
    parts (built + reused) and bytes per level, its `store_bytes` `None`, the stored runs' `Some`;
  - the family's levels with parts exactly the levels its M2L runs on (`Row::dense_levels` for
    Batched, `Row::plane_wave` for the waves, `Row::diagonal_classes` > 0 for the form) and none
    elsewhere;
  - at kD = 30 after 15, Batched's and the waves' levels from 3 built 0 (the octave); at kD = 30
    again every family's parts built 0, no thread-seconds (the same k);
  - checksums and errors the storeless run's.
- `check_table_store` (CH2.2a's) unchanged: the RCR rows as before.
- `ch2-2b3b-tables.py selftest`: the parsers on a synthetic launch.

H6/H4 gate rules: nothing lifts a bound, widens a default or changes a rule (a report and a sweep),
so no wider scope, no pair or FMM evidence to pair, and no bound gated.

## Checks
`/verify` (fmt; Clippy default, all-targets, workspace, and on stable; `cargo test`, `--workspace`
at opt-level 1; docs; the MPI list at 2 and 4 ranks; the validate crate's checks, the debug run of
`tests/helmholtz_accuracy.rs`); `python3 tools/helmholtz/ch2-2b3b-tables.py selftest`, `common.py
selftest`; `cargo deny` not needed (no manifest change).

## Machine runs
Kathleen, `run.sbatch`, `singlenode`, one node, 1 × 40, `--exclude=node-c11b-004,node-c11b-013`;
the release build of `helmholtz_accuracy`, then `tools/helmholtz/ch2-2b3b-runs.sh <out> <stage…>`:
- `smoke`: W1 at 20,000 points, kD = 15, 30, the defaults named.
- `real`: W1 at 10⁶ points, kD 62.5, 125, 250, 500, 1000, ε = 10⁻⁶, the library's defaults named
  (CH2.2a's `DEFAULTS`), a launch with `--table-store 65536` (warm from the second kD) and one
  without (every kD cold); checksums equal.
- `repeat`: kD = 1000 twice under the defaults, store and cold (the same k again).
- `families`: the same sweep at kD 62.5–500 under `--m2l dense`, `classes`, `batched`, `planewave`
  (each a launch with the store and one without): every family's octave reuse, beyond the defaults'.
- `capped`: the defaults' sweep with the store at 1,024 MB (eviction in the LRU order), checksums
  `real`'s.
Decides nothing: it reports the build per family and level, cold and warm. Times are compared
across launches only (cold and warm are separate launches; review 2026-11-24, B12).

## Constraints and risks
- Constraint 1: no Laplace path (the Helmholtz harness and its scripts only).
- Constraint 2: the store's outputs are the storeless ones (checksums in every launch pair).
- Constraint 7: the store's bytes reported per family and per run; the capped stage shows eviction.
- Risk: Dense at kD = 500 builds large matrices within its 1 GiB budget per level; its launch's
  time is bounded by the runs script's timeout.
- Risk: the families' rows' degrees are the tables' (p_l, q_l), not a raised level's p_w; the
  column is the level's, said in the docs.

## Pending runs
<filled in step 6>

## Open questions
None.
