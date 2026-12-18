# CHA.5e The Helmholtz module's layout

Started 2026-12-16 on `tbetcke/h-cha-5e`. Roadmap: "CHA.5e The Helmholtz module's layout. Split from CHA.5 on
2026-12-15 (review 2026-11-19, P7; 2026-12-03, P14; 2026-12-08, P20). *Done when:* a `helmholtz::rules` submodule for
the constants and rule functions in place of the flat re-exports; one `build(…, parts, Option<&TableStore<T>>)` per
Helmholtz table family in place of `build_on`/`build_by`/`build_in`; `HelmholtzOperator`'s unbuilt state a type that
`build_tables` consumes; every output bit for bit. *Needs:* CHA.5c." Proposal: none (section HA: no §10 entry, no
issue); constraint 1 of §2 binds.

## Goal
Three layout changes of the Helmholtz API, each bit for bit: the rules apart from the types, one table build per
family, and the operator's unbuilt state checked by the compiler.

## Acceptance (the roadmap's *Done when*, with constraint 1)
1. `tetraleaf_exec::helmholtz::rules` holds the constants and rule functions; `helmholtz`'s flat re-exports keep the
   types alone (P14).
2. Each Helmholtz table family (`HelmholtzTables`, `DenseM2l`, `BatchedM2l`, `ClassM2l`, `DiagonalM2l`, and the
   diagonal form's `Conversions`, the eighth store match in exec) has one `build(…, parts, Option<&TableStore<T>>)`;
   `build_on`, `build_by`, `build_in` and `HelmholtzTables::build_with_m2l_degrees` are gone, and exec's eight
   `match store { Some => build_in, None => build_on }` sites pass the store through (P20).
3. `HelmholtzOperator`'s unbuilt state is a type: `build_tables` consumes `HelmholtzOperator<T, Unbuilt>` and returns
   the built `HelmholtzOperator<T>`; only the built operator runs level calls (`FmmOperator`, `PairOperator`,
   `FmmSizes`); the run-time `unbuilt: bool` is gone (P7).
4. Every output bit for bit; Laplace untouched (constraint 1).

## Read first
- Reviews: `docs/reviews/2026-11-19-H1.md` P7, `2026-12-03-H2.md` P14, `2026-12-08-H5.md` P20 (checked against the
  tree on 2026-12-16: `helmholtz/mod.rs` re-exports 158 names; the eight store matches are `operator.rs` 2283, 2293,
  2303, 2420, `node_tables.rs` 706, 723, `operator_diagonal.rs` 1012, 1018; `unbuilt: bool` read at seven sites).
- `tetraleaf-exec/src/helmholtz/mod.rs`, `operator.rs` (the struct, `unbuilt`, `build_tables`,
  `build_tables_on_node`, `select_tables_on`, `with_pool`, `size_rcr_buffer`, `with_phi_product`), `fmm/build.rs` (the
  unbuilt operator's planning queries), `node_tables.rs`, `operator_diagonal.rs`.
- `tetraleaf-tables/src/helmholtz.rs` (`TableChoice`, `HelmholtzTables::build*`), `helmholtz/dense.rs`, `batched.rs`,
  `classes.rs`, `diagonal/transfer.rs` (`DiagonalM2l`), `diagonal/mod.rs` (`Conversions`); `tetraleaf-tables/CLAUDE.md`
  ("Keys, the store and the range", "Order of operations and bits": `print_the_hashes` before and after).

## Changes
- **tetraleaf-tables** (Helmholtz modules only):
  - `HelmholtzTables::build(k_root, degrees, &TableChoice, parts, store: Option<&TableStore<T>>)`, the body of today's
    private `build_with`; `build_by`, `build_in`, `build_with_m2l_degrees` removed; the old `build(k, p, budget)` is
    `build(k, p, &TableChoice::new(budget), &Serial, None)`. `TableChoice::with_m2l_degrees(budget, q)`, a constructor
    for the two-degree choice (today's `build_with_m2l_degrees`), so the callers stay one line.
  - `DenseM2l`, `BatchedM2l`, `ClassM2l::build(k_root, degrees, levels, parts, store)`; `build_on`, `build_in` removed.
  - `DiagonalM2l::build(p, k_hat, stored, TransferBuild, parts, store)`; `build_on`, `build_by`, `build_in` removed.
  - `Conversions::build(p, scale, store) -> (Arc<Self>, LevelBuild)`, without a store `new`'s tables with the report
    exec forms today (one built, its seconds and bytes); `build_in` removed; `new` stays (the tables themselves).
  - Found while implementing, the same pattern, folded alike: `PlaneWaveM2l::build(k_root, degrees, precisions, reach,
    parts, store)` in place of `build`, `build_with_reach`, `build_with_reach_on`, `build_with_reach_in` (exec's ninth
    store match); `HelmholtzTables::set_m2l_blocks(…, parts, store)` in place of `set_m2l_blocks_in` (a tenth).
  - The callers in the crate's tests, tetraleaf-kernels' Helmholtz tests (`tests/kernels/translate/helmholtz_*.rs`),
    tetraleaf-validate's examples and `helmholtz_diagonal_pairs.rs`, rewritten mechanically.
- **tetraleaf-exec**:
  - `helmholtz/rules.rs`, `pub mod rules`: the leaf rule moved there verbatim (`C_LEAF`, `min_leaf_level`), and every
    constant and rule function the flat list re-exports today (`DEFAULT_*`, the cost tables `*_COSTS_*`, the degree
    rules' constants `CH2_3D1_YUKAWA`…, `degree`, `s7_degree`, `v_crossover`, `auto_batched_max_degree`, …) re-exported
    from where they are defined. `helmholtz`'s flat `pub use` keeps the types (settings, builder, errors, reports,
    cost structs). No item is moved between the defining modules; `operator::X` and `fmm::X` paths stay.
  - `HelmholtzOperator<T: SimdScalar, S: TableState = Built>`, with the zero-sized markers `Unbuilt` and `Built` and the
    sealed trait `TableState` (`const BUILT: bool`) in `operator`, re-exported flat. `HelmholtzOperator::<T>::unbuilt(…)`
    returns `HelmholtzOperator<T, Unbuilt>` (kept on the built type's name so that the callers read as today:
    a default type parameter is not inferred in an expression path). Setters and queries stay generic over `S` (the
    planning queries of `fmm/build.rs` run on the unbuilt operator); `self.unbuilt` reads become `!S::BUILT`;
    `build_tables` and `build_tables_on_node` on `Unbuilt` alone, returning `Built`; `new` and `with_block_budget`
    build through them; `with_node_signatures` and the trait impls (`FmmOperator`, `PairOperator`, `FmmSizes`) on
    `Built` alone.
  - Exec's eight store matches become one call each; the callers of the moved names (exec's tests, validate's src and
    examples, `spikes/census` if it names one) take `helmholtz::rules::…`.
- No convention, dependency, pin or `tetraleaf-plan` interface changes. Laplace's modules of tetraleaf-tables and
  tetraleaf-exec are not touched.

## Tests that prove it
- **Tests first:** a `compile_fail` doctest on `HelmholtzOperator`'s docs: an unbuilt operator used as an
  `FmmOperator` does not compile (fails today for the wrong reason only if the type did not exist; written first, it
  compiles on `main`, so it "fails" as a `compile_fail` test there). A doctest that `unbuilt(…).build_tables()` gives a
  `HelmholtzOperator<f64>` (the type spelled out).
- **The build entry points:** every existing test of the families keeps its assertion with the call rewritten: the
  store against no store bit for bit (`store.rs`, `m2l_store.rs`, `diagonal_store.rs`, `store_build.rs`), parts
  against serial (`parts.rs`: a reversed three-thread map), held values against built (`shared.rs`,
  `diagonal_shared.rs`, `rcr_shared.rs`). `tests/helmholtz/parts.rs`' ignored `print_the_hashes` in release on `main`
  and on the branch: every hash the same (tetraleaf-tables CLAUDE.md, "Order of operations and bits").
- **The unbuilt type:** `tests/helmholtz/build.rs`' `the_unbuilt_operator_builds_the_settings_tables` (the unbuilt
  operator's setters in any order then `build_tables` equal the built operator's setters, bit for bit), `range.rs`,
  `pruning.rs`, `m2l_override.rs`' `the_planned_level_work_is_the_level_work_run`, `helmholtz_node`'s private against
  per node, unchanged in substance.
- **Every output bit for bit:** `tools/helmholtz/cha-5d-ab.py` (CHA.5d's A/B, reused) on `main`'s and the branch's
  release `helmholtz_accuracy`, `helmholtz_boxes` and `helmholtz_fmm3d` over `tools/helmholtz/tasks/cha-5e-lines.txt`: the
  lines of `cha-5d-lines.txt` that run an FMM (every M2L family, the waves, the diagonal form with both builds, the
  near rules, Yukawa and complex k with pruning, `helmholtz_fmm3d --settings defaults`, the table store, and at two
  ranks the tables per node with the store); the rows the same with times masked (checksums and errors in
  scientific notation compared), the exit codes equal. Reading fixed now: the pass is "every line the same", no
  margin; a difference is a defect of this task.
- The MPI list at 2 and 4 ranks (`helmholtz_fmm`, `_m2l`, `_near`, `_yukawa`, `_node`, `_device`): one-rank against
  P ranks bit for bit within the branch, unchanged.

## Checks
`/verify` on the M6 (the Mac lane): `cargo fmt --all`; Clippy default, `--workspace --all-targets`, tetraleaf-exec and
-validate with `rustfft`, tetraleaf-kernels with `cpu,metal` (its Helmholtz tests change), the `cuda` check of
kernels and exec, the `cpu` check of exec, validate, bench; `cargo doc` with `-D warnings`; at opt-level 1 (CI's
profile, own target dir) CI's tests, the doc tests, `--workspace`; the MPI list at 2 and 4 ranks;
`cargo test -p tetraleaf-kernels --features cpu --release` (its Helmholtz translate tests);
`cargo test -p tetraleaf-tables` and the ignored `print_the_hashes`; `cargo deny` not needed (no manifest change);
`spikes/census` Clippy and tests if it is touched.

## Machine runs
None (no timing; correctness on the M6 only; the A/B is untimed).

## Constraints and risks
- Constraint 1: no Laplace path touched (tetraleaf-tables' Laplace modules, exec's `driver.rs`, `pipeline.rs`,
  `operator`, `fmm`, `tables`, `cost`; kernels' Laplace kernels). No D9.
- Constraint 2 (determinism): nothing numeric changes; the A/B and the hashes show it.
- Risk: the size. About 600–900 changed lines over four crates (tables, exec, validate, kernels' tests), almost all
  mechanical (call rewrites, `use` lists). Kept as one PR: each part is bit for bit by construction and reviewable as
  a rename; the three parts are three commit groups.
- Risk: a name moved to `rules` breaking an intra-doc link or a crate `CLAUDE.md`'s path: rustdoc `-D warnings` and a
  grep of the CLAUDE.md files.

## Pending runs
None.

## Open questions
None.

## Results (2026-12-16)
- **Commits.** `5f6510e8` the table builds (43 files, +1,148 −907, nearly all call rewrites and rustfmt's line breaks
  of the longer calls); `05823b3c` the unbuilt state (12 files, +217 −102); `5dc272f9` `helmholtz::rules` (41 files,
  +320 −230). Exec's ten store matches are single calls.
- **The tables' bits.** `tests/helmholtz/parts.rs`' ignored `print_the_hashes` (release) on `main` (`225bcd35`) and on
  the branch: the 11 hashes the same (RCR at three k̂₀, the matrix families at two, the waves at four, the diagonal
  form at two).
- **Every output.** `tools/helmholtz/cha-5d-ab.py` with `tools/helmholtz/tasks/cha-5e-lines.txt` on `main`'s and the
  branch's release `helmholtz_accuracy`, `helmholtz_boxes`, `helmholtz_fmm3d` (the M6, untimed, one launch at a
  time): 27 command lines, 0 differ, every exit code 0; 5 of them at two ranks, 3 with `--node-tables node` and
  the table store (the matrix families, the interpolated diagonal form, the H8 settings); 2 with `--settings
  defaults` on `helmholtz_fmm3d`. One line (boxes' `--diagonal …,1:1`, copied from CHA.5d's list) was refused on both sides
  (exit 2: `1:1` is not the flag's form); fixed to `off,s6,radii,level,fmm` and rerun alone: the same.
- **The type.** Two `compile_fail` doctests on `HelmholtzOperator` (an unbuilt operator is no `FmmOperator`, E0277;
  a built one has no `build_tables`, E0599) and one that `unbuilt(…).build_tables()` is a `HelmholtzOperator<f64>`;
  written first, they failed on `main` for the right reasons (no `Unbuilt`; the unbuilt operator taken as an
  `FmmOperator`).

- **Checks (the M6).** As the progress entry lists: fmt, Clippy (every feature set the plan names), the `cuda` and
  `cpu` checks, docs with `-D warnings`, tables' tests, CI's tests (1,573) and `--workspace` (1,625) at opt-level 1,
  every doc test (after `helmholtz::degree`'s doctest took its rules from `helmholtz::rules`: the first run's one
  failure, its flat import, which the script rewriting `use` lines did not reach inside a doc comment), the MPI list
  at 2 and 4 ranks (36 passed), kernels' 16 Helmholtz translate tests on the CPU runtime, `spikes/census`.

## Deviations
- The scope: `PlaneWaveM2l`'s four forms and `set_m2l_blocks_in` folded too (above); the review counted eight sites.
- `HelmholtzOperator::unbuilt` stays an associated function of the built type's name and returns
  `HelmholtzOperator<T, Unbuilt>`: Rust applies a default type parameter in an expression path, so
  `HelmholtzOperator::<f64>::unbuilt` would not find a function defined on `Unbuilt` alone.
- `tests/helmholtz/build.rs`' `build_tables_on_a_built_operator_does_nothing` removed: the call no longer compiles.
  Its claim is now the `compile_fail` doctest (a built operator has no `build_tables`), stronger than the run-time
  check it replaces.
- `rules` re-exports the constants and functions from the modules that define them (no definition moved but the
  leaf rule's, `C_LEAF` and `min_leaf_level`, from `helmholtz/mod.rs`); `operator::X` and `fmm::X` paths stay.
- `plane_wave_merge.rs`' `build_with_reach_takes_the_counts_of_the_reach` renamed `build_takes_the_counts_of_the_reach`
  (its first comparison, `build` against `build_with_reach(…, RHO_MAX)`, is now two equal calls: kept as a
  determinism check); `store.rs`' `set_m2l_blocks_in_a_store_is_set_m2l_blocks` renamed
  `set_m2l_blocks_with_a_store_is_without_one`; `m2l_store.rs`' test trait `Family` has one `build`.
- `TableChoice::with_m2l_degrees` is a method on a choice (`TableChoice::new(budget).with_m2l_degrees(&q)`), not
  the plan's constructor `(budget, q)`.
- The self-review's fixes: the level calls' impl blocks in `operator_rcr.rs`, `operator_plane_wave.rs` and
  `operator_diagonal.rs` on the built operator alone (not generic over the state); the passing doctest also builds by
  `new` with the `compile_fail` E0599 block's arguments, since stable rustdoc does not check a `compile_fail` block's
  error code (each block was compiled once as an ordinary doctest: E0277 `HelmholtzOperator<f64, Unbuilt>:
  FmmOperator` not satisfied, E0599 no `build_tables` on `HelmholtzOperator<f64>`); exec's `CLAUDE.md` map names
  `rules`; the import groups of `fmm.rs` and `fmm/build.rs`; the long doc lines of the new text wrapped.
- One PR over about 2,600 changed lines and four crates (tables, exec, validate, kernels' Helmholtz tests) and
  `spikes/census`: above the rule of thumb, kept whole as planned (three commits, each mechanical and bit for bit).
