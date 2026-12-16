# CH8.5 The waves buffer for the levels with V pairs

Started 2026-12-16 on `tbetcke/h-ch8-5`. Roadmap: H8, "CH8.5 The waves buffer for the levels with V pairs" (added at
CH0.8b, its report §2.5, question 3, the user on #339: "Q1-3 as recommended"; off the priority list and not in a gate's
*Needs*, taken by name on the Kathleen lane, whose list is done). Proposal: no §10 row (a census follow-up); §2
(constraints 1, 2, 7, 9); §7 (the census, "the waves buffer", line 1580).

## Goal
Build the exponential M2L's waves tables, and size its waves buffer, only on the levels that keep a V pair after the
near rules, with every output bit for bit, and measure the node's Pss before and after on W1 at kD = 1000, 10⁻⁸.

## Acceptance (the roadmap's *Done when*, verbatim)
"the waves buffer and the waves tables sized and built only for the levels that keep V pairs after the near rules, the
outputs bit for bit, and the node's Pss on W1 at kD = 1000, 10⁻⁸ measured before and after (or the reason the pages
were never resident)."

## Read first
- `spikes/census/SPIKE_REPORT.md` §2.5 and finding 5 (W1 kD = 500 and 1000 at 10⁻⁸: the leaf level's waves at
  p_w = 32, every V pair moved to P2P by `VNear::CostModel`, the buffer 3.12 and 8.00 GiB at one rank; W3 with 10⁶ points
  at kD = 500, 10⁻⁴–10⁻⁶: 3.85 GiB; AVX2 the same, NEON on fewer cases).
- `tetraleaf-exec/src/helmholtz/operator.rs`: `select_tables_on` (the waves' build from `level_degrees`' precisions,
  the RCR levels `rcr`, the RCR M2L tables `read`), `m2l_on`, `plane_wave_waves`, `plane_wave_precision`,
  `level_work` / `planned_level_work` (equal once built), `with_diagonal_sources` (each level's distinct V sources, the
  largest over the ranks: a level of count 0 has no V pair on any rank and already takes no diagonal tables),
  `with_m2l_tables_everywhere` (the test hook), `FmmOperator::m2l`'s dispatch, the device predicates
  (`rotation_level`, `matrix_device_level`, `diagonal_device_level`, `plane_wave_device_level`).
- `tetraleaf-exec/src/helmholtz/operator_plane_wave.rs`: `PlaneBuffer::size` (every level of `kernel.plane_waves`,
  `vec![T::zero(); values]`, a zeroed allocation), `plane_wave_m2l` (returns before touching the buffer when the level's
  pairs are empty).
- `tetraleaf-exec/src/helmholtz/fmm/build.rs`: `PlanBuffers::of` (agreed `diagonal_sources`) from the plan the tables
  are built for (the second plan where one is built), `operator()`, `tables()`; `runs_waves` read through `m2l_on`.
- `tetraleaf-exec/tests/helmholtz_m2l.rs`'s `check_m2l_tables` (the model of this task's check).

## What the code does now
A level's waves are chosen from the settings and degrees alone (`wave_levels`; before the plan, so the V rule groups
by parent there). `select_tables_on` builds a `PlaneWaveM2l` level for every chosen level, `PlaneBuffer::size` sizes
the buffer for the largest of them, and the threads' `PlaneScratch` for the largest tables. Where the near rule then
moves every V pair of the level to P2P, the level call returns at once (`pairs.is_empty()`), so the tables and buffer
are never read there. The buffer is a zeroed allocation, so on Linux its pages are probably never made resident; the
tables are built and resident.

## Changes
Crate `tetraleaf-exec`, Helmholtz only (`helmholtz/operator.rs`, `helmholtz/operator_plane_wave.rs`); no public type
or setter added.
1. **The levels without V pairs.** The operator reads them from `with_diagonal_sources`' agreed counts (0: no V pair on
   any rank; `None`, the operator's default without a plan: every level has V pairs, as before). The builder already
   passes them from the plan the tables are built for. A crate-private `Kernel::v_free(level)`.
2. **The waves' build.** In `select_tables_on` the `PlaneWaveM2l` is built from the chosen precisions less the
   `v_free` levels (unless `m2l_tables_everywhere`); every other reader keeps the chosen precisions: the degrees (the
   raised p_w and the RCR tables at it), `from_waves`, the matrix levels, the range check. The level keeps its M2L
   choice: a new `Kernel::chosen_waves: Vec<Option<(Precision, usize)>>` (the precision and the waves per direction of
   each chosen level, the latter from `wave_counts`, the cache `planned_level_work` reads), so `m2l_on` (PlaneWave),
   `plane_wave_precision` and `plane_wave_waves` answer as before, and with them `level_work`, the cost model, the
   cut, the builder's `runs_waves` and the harness's columns. `rcr` (the RCR levels) leaves the chosen levels out as
   before, so no diagonal form, RCR M2L tables or blocks move there.
3. **The buffer and scratch** follow the built tables (`PlaneBuffer::size` and `make_scratch_sets` read
   `kernel.plane_waves`): sized for the levels with V pairs only.
4. **The dispatch.** `FmmOperator::m2l` returns on a chosen level without tables (its pairs are empty on every rank by
   construction; a `debug_assert!`). The timer still times the call as before (no change to `skips`, so `kind_timings`
   keeps its rows). The device: `plane_wave_device_level` gives `None` there, and the other predicates exclude the level
   through `m2l_on`, so the device hands the call to the host operator, which returns.
5. **The test hook** `with_m2l_tables_everywhere(true)` also builds the waves on every chosen level (the tables before
   CH8.5), the trusted path of the check below; its docs say so.
6. **Docs:** the operator's module docs ("Memory"/"M2L"), `plane_wave_buffer_bytes`, `plane_wave_table_build`,
   `with_diagonal_sources`; the crate `CLAUDE.md`'s waves line (one pointer).
7. **Scripts and report:** `tools/helmholtz/ch8-5-runs.sh` (from `ch8-9-runs.sh`: two binaries, before and after),
   `ch8-5-tables.py` (on `common.py`, with a `selftest`), report `tetraleaf-validate/results/helmholtz-ch8-5.md`.

No convention, dependency, `tetraleaf-plan` interface or default changes. Laplace untouched (no file of its paths).

## Tests that prove it
1. **Operator test, no MPI** (`tests/helmholtz/plane_wave.rs`, `the_waves_only_where_v_pairs`): an operator under
   `HelmholtzM2l::PlaneWave` (and one under `Auto` with waves at 10⁻⁸, the raised case) given counts with 0 on a level with
   waves: that level has no waves tables (`plane_wave_table_build`, `plane_wave_bytes` lower) and the buffer is sized
   for the other levels (`plane_wave_buffer_bytes` the largest of theirs; 0 where none is left); `m2l_on`,
   `plane_wave_precision`, `plane_wave_waves`, `degree`, `translation_degree`, `level_work` and `planned_level_work`
   equal to the operator without counts; `with_m2l_tables_everywhere(true)` builds them back (bytes equal to the
   countless operator's).
2. **FMM check, MPI** (`helmholtz_m2l.rs`, `check_wave_tables`, on the M2L family's scenarios with waves): under the
   defaults with `v_costs` named so that the near rule converts every V pair of the levels with waves on a scenario
   (and on one where it does not, so both branches run): on every rank the levels with waves tables are exactly the
   chosen levels with a V pair on some rank, the buffer sized for them; `m2l_on` the same as with the hook; the output
   bit for bit with `m2l_tables_everywhere(true)` (the trusted path: the tables before CH8.5), which holds the tables
   and at least as many bytes; at 2 threads bit for bit; on several ranks the one-rank FMM bit for bit
   (`check_one_rank`). At 1, 2 and 4 ranks (CI's 2 and 4).
3. **The existing checks unchanged:** `check_m2l_tables`, `check_auto_plane_wave`, `check_plane_wave`,
   `the_planned_level_work_is_the_level_work_run`, `check_defaults`, the device's `check_plane_wave_launch` (CPU runtime,
   CI's `run-tests-kernels`), `helmholtz_node`.

## Checks
`/verify` on the Kathleen lane: the M6 `cargo fmt`, Clippy (`tetraleaf-exec` all targets, with `cpu`; the workspace),
docs, `tests/helmholtz/` (`cargo test -p tetraleaf-exec --test helmholtz`), `helmholtz_m2l` at 1, 2 and 4 ranks
(opt-level 1), `helmholtz_device` at 1 rank on the CPU runtime; Kathleen `check.sbatch root strict` then
`mpi.sbatch 1 2 4 8` in the same tree, one after the other.

## Machine runs
Kathleen, one node (`singlenode`), 40 ranks × 1 thread, one rank per core, the library's every default (ch8-9's
`DEFAULTS`), `--work --levels --top --evaluations 1 --node-memory 20` (memory, **never timed**; no decision rests on a
time), one launch per binary and case: `before` (the harness built from this branch's base, `origin/main` at the plan),
`after` (the branch). Cases: W1 kD = 1000 at 10⁻⁸ (the *Done when*'s), W1 kD = 500 at 10⁻⁸ and W3 (10⁶) kD = 500 at
10⁻⁶ (the census's other two). Order per case: before, after.

**The reading, stated before the runs.**
- *Sized and built only where V pairs*: in every `after` row the waves buffer bytes and the waves tables' bytes
  (`plane_wave_bytes` less the buffer) are those of the levels with V pairs (0 where none: the census's cases), against
  the `before` row's.
- *Bits*: every `after` checksum equals its `before` checksum.
- *Pss*: the node's peak Pss of `after` against `before`. The pages of the buffer count as "never resident" if the drop
  in the peak is within 0.25 GiB of the waves tables' bytes per node removed (the tables are resident, the buffer
  allocation zeroed and unwritten), and as resident if it is at least the tables' plus half the buffer's bytes per node;
  anything between is reported as it is, with the sampler's spread (one launch each; CH8.9's two pairs reproduced CH8.8's
  within 0.01 GB).

## Constraints and risks
- Constraint 2 (determinism): no level call that does work changes; the check holds every output bit for bit to the
  hook and to the one-rank FMM.
- Constraint 9 (agreed choices): the counts are the all-reduced maximum already passed for the diagonal form, so every
  rank leaves out the same levels; no collective is added or moved.
- Constraint 7 (memory): only less is held.
- Constraint 1: Laplace untouched (`operator_plane_wave.rs` of the crate root is Laplace's and is not touched; only
  `helmholtz/`'s).
- Risk: a reader of `plane_wave_level` that meant "the level's M2L is the waves" now sees `None` on such a level; every
  reader is listed in step 2 and 4 and moved to the chosen waves where it meant the choice.
- Risk: the second plan after the tables (`VAfterPlan::RaisedLevels` under `PerPair`, a measurement setting) may empty a
  level later; it keeps its tables, as now (no rebuild after the tables).

## Pending runs
(filled in step 6)

## Open questions
None at the plan.
