# Group H: CHA.4, the rest of CHA.8

Started 2026-12-18 on `tbetcke/h-group-h` (Mac lane; `/next-task group-h`). Roadmap: "The merged groups (2026-12-17)",
group H ("CHA.8 makes `mpi_exec.rs` and `mpi_regressions.rs` directories of modules; CHA.4 moves the same tests' `union`,
`share` and `union_points`. CHA.8's 'one PR per file' is dropped. It lands early or in a quiet hour: it moves files every
lane touches."). Both members are HA tasks: no proposal §10 row, no issue, no `Part of`; acceptance is each line's *Done
when* with constraint 1. "The rest of CHA.8" is CHA.8 without group B's part (`device_shared.rs`, the
`helmholtz/device/` split; review 2026-12-16, C19) and group E's (`tetraleaf-plan/src/exchange.rs`, C22).

## Members

| Member | State | Commits |
| --- | --- | --- |
| H1 CHA.4: the crate `tetraleaf-test-support` | done: `src/{lib,rng,points,norms}.rs` (`SplitMix64` moved from validate with its reference-sequence test; `points::{cube, plummer, in_unit_ball, PLUMMER_TRUNCATION}`; `relative_l2` on `&[f64]`), its `CLAUDE.md`, no dependencies, `forbid`; validate re-exports (paths and draws unchanged); root `CLAUDE.md`, `workspace-structure.md` | b7679a77 |
| H2 CHA.4: the copies of the generator, `relative_l2`, `cube`, `plummer` replaced | done: 39 of the 61 files with the constant replaced (with `fmm.rs`' tests and `mpi_exec`), 22 kept (hashes and seed mixers, xorshift generators the constant only seeds, `redistribution_cost.rs`' other map; list below); `relative_l2` 2 of 3 `&[f64]` copies (`adaptive.rs` divides two roots); `cube` in `device_cuda.rs`, `device_metal.rs`, `device_fmm.rs`, `plummer` in `adaptive.rs` (checked bit for bit over 200,000 draws on 7 seeds); every touched crate's tests pass with their fixed values unedited | b346c68a, bbc56d5e, 004d6c35, a3b2d3e4, c8e64da0, 0de9d6db, 1695ec42 |
| H3 CHA.4: the device examples' helpers (K9); the MPI tests' `union`, `share`, `union_points` in one place | done: `tetraleaf_validate::device_examples` (gpu: `time`, `warm_up`, the spike constants, `relative_l2<T: RealScalar>`); `tests/ranks_common/` (`share`, `union`, `union_points`, `share_rank(seed, …)` for `multi_rank`'s and `device_ranks`' seeded shares), used by `helmholtz_common`, `multi_rank`, `device_ranks`, `mpi_exec` | 98c5d456, d974c1f2, 1695ec42 |
| H4 CHA.8: `mpi_exec.rs` and `mpi_regressions.rs` as directories of modules, one `Tally` each | done: `tests/mpi_exec/` (main 737 lines + 14 modules, 161–810), `tests/mpi_regressions/` (main 752 + 10 modules, 80–880); `group-h-check.py moves` 0 problems (mpi_exec 144 items, the `Tally` plumbing allowed and undone by script to the old text; mpi_regressions 137 items, no allow); one-rank output the same lines (162, 46; durations masked); 2 and 4 ranks pass (the M6). `Tally`: mpi_exec's 13 counters; mpi_regressions has no process-global counter (no `Tally`) | a9c3f6f4, 3df193a5, 0803cf18, ef5f2cd8, a58c5969 |
| H5 CHA.8: `fmm.rs`'s option enums and report types, `translate.rs`, `implementation.rs` into submodules | done: `fmm/options.rs` (462 lines, 12 setting types), `fmm/report.rs` (449, 12 report types), `fmm.rs` 4,010; `translate/{options,plan,call,kernels,tests}.rs` (root 343); `octree/implementation/{routing,coarse,partition,balance,checks,lookup,essential,neighbours,test}.rs` (root 47); every public path the same (rustdoc lists the same items). `group-h-check.py`: 0 problems with three intra-doc links `self#` → `super#` (`OutputPass`, `NearRuleChoice`, `DeviceStage`; rendered to the same anchors) and four rustfmt reflows of a signature or a dedented test allowed (equal but for whitespace and trailing commas). Clippy (workspace, `cpu,metal`, `cpu`, octree `strict`), the CUDA checks, docs, octree's tests and MPI examples at 2 and 4 ranks, exec's lib/operator/doc tests, kernels on the CPU runtime and Metal: pass | 2a42e6d5, 558e356a, 5afbefb0, cf2c7712, 5a49d3f9 |
| H6 CHA.8: `checks.rs`'s `check` under the defaults; `default_builder` without `NodeTables::PerRank` | done: `check_shipped` on complex k (core) and Yukawa (real k's is `check_defaults`'), pair calls left out (to rounding under the defaults' waves and form); one rank, opt-level 1, the M6: each 75 ms, the core 43.4 s, Yukawa 102.3 s; the MPI list at 2 and 4 ranks with `/verify` | e6260a39 |
| H7 CHA.8: `device.rs` into modules, `DeviceOperator::new` in two phases | done: `device.rs` the root (1,571 lines: imports, `DataKind`, `Traffic`, `TrafficByData`, `Link`, the `DeviceDriver` trait and impl, `point_offsets`, `same_type`, the tests: every item group B edits) + `device/{settings,report,output,views,state,translations,plane_wave,build,tuning,evaluation,calls}.rs` (80–1,269); `new` = `host_phase` (everything before the first device allocation, the memory check last) then `device_phase` (from `Link` on, in order), `new` assembling `Self` (the host tables borrowed by the views stay in `new`); `group-h-check.py`: 0 problems but the allowed phases, rustfmt reflows, `self#`→`super#` doc links and the inherent impl in three blocks; a trial merge of `origin/tbetcke/h-group-b` (561514f6): `device.rs` merges clean, the merged tree builds (B's own conflict with `main` in `operator_diagonal.rs` and five errors exist without H7); Clippy `cpu,metal`, CUDA check, docs, `--features cpu --release` tests and every ignored gate on the CPU runtime, Metal's `device_metal` and `device_fmm` gates, `device_ranks` at 2 ranks: pass | ba798602, f5e4d0b9, 182a7368, a14fa973 |
| H8 D9 on locust (host, CUDA) and Kathleen | Kathleen done (job 693647, pass); locust after H7 | |

### CHA.4's copies (H2, by file)
- **Replaced (39):** exec `examples/overlap_timing.rs`, `src/fmm.rs` (tests), `tests/{dipoles,accuracy,adaptive,multi_rank,
  device_ranks,device_cuda,device_metal,device_fmm,invariance}.rs`, `tests/{output_common,tune_common,geometry/common,
  operator/common,helmholtz_common/mod,helmholtz/common,device_common/mod,mpi_exec/common}.rs`; kernels
  `tests/kernels/common.rs`; math `tests/harmonics/common.rs`; plan `src/{exchange_tree_tests,redistribute_tests}.rs`; ref
  `tests/{dipoles,direct,helmholtz,leaf,p2p}/common.rs`, `tests/helmholtz/plane_wave.rs`; simd `src/arch/tests.rs`,
  `tests/{exp,rsqrt,sincos,p2p}/common.rs`, `tests/{matrix,waves}.rs`, `tests/p2p/many.rs`; tables `src/matrix_set.rs`,
  `tests/support/mod.rs`, `tests/helmholtz/plane_wave_quadrature.rs`; validate `examples/plane_wave_parts.rs`, `src/rng.rs`
  (moved). A draw the shared type lacks stays as a local trait or function with its formula (`Draws`, `Signed`, …).
- **Kept (22):** the constant as a hash or seed mixer: plan `src/{empty,evaluator,exchange,near,plan}_tests.rs`,
  `tests/overlap_stress.rs`, `tests/mpi_regressions/` (`hashed_unit`), node `tests/node_window.rs`, tables
  `tests/helmholtz/plane_wave_device.rs`, exec `tests/invariance.rs`' `hash`; xorshift generators the constant only seeds:
  tables `tests/helmholtz/{diagonal_level,diagonal_modes,diagonal_shared,diagonal_transfer,diagonal,main,plane_wave_pair}.rs`,
  exec `src/helmholtz/operator_diagonal.rs`, kernels `src/helmholtz_diagonal.rs`; another map: plan
  `examples/redistribution_cost.rs`. Also kept: `mpi_exec`'s `plummer_points` (its rejection tests the norm, not its
  square), `device_fmm.rs`' Plummer (another rejection), the `relative_l2`s over complex values, `Output<T>` or an MPI
  reduction, and `adaptive.rs`' (a quotient of two roots).
- `accuracy.rs`' `relative_l2` now returns ‖a − b‖ where ‖b‖ = 0 (the old copy divided by zero, a case its gates never reach).

## Goal
CHA.4: one test-support crate holding the scaffolding the test directories copy, and the copies replaced where their
values stay bit for bit. CHA.8: the large files of tetraleaf-exec, tetraleaf-plan's MPI test, tetraleaf-kernels'
`translate.rs` and tetraleaf-octree's `implementation.rs` split into modules, moving code only, every output bit for
bit and Laplace's benchmarks within D9.

## Acceptance (the roadmap's *Done when*, verbatim)
- **CHA.4:** "the copies of the generator (41 at the first review, 52 files at the second, review 2026-11-19) and the
  copies of `relative_l2` (eleven), `plummer` and `cube` replaced where the draws stay the same (checked per file by the
  tests' own fixed values); `workspace-structure.md` has the crate." Also (the H4 gate's second run; review 2026-11-25,
  K9, T1): "the device examples' shared helpers (`time` and `warm_up` …; the spike reference constants; `relative_l2`) in
  one `gpu`-gated module of tetraleaf-validate; the MPI tests' `union`, `share` and `union_points` (`mpi_exec.rs`,
  `helmholtz_common/mod.rs`, `multi_rank.rs`, `device_ranks.rs`) in one place."
- **CHA.8 (its rest):** "`device.rs` into modules and `DeviceOperator::new` into staged constructors; `fmm.rs`'s option
  enums and report types into submodules; `tests/mpi_exec.rs` into `tests/mpi_exec/main.rs` with one module per
  scenario, and the same for … `tetraleaf-plan/tests/mpi_regressions.rs` … Moves only. *Done when:* bit for bit; within
  D9 with the placement checked (`-align-loops=64` where a time moves)." Alsos: `DeviceOperator::new` in two phases;
  `mpi_exec.rs` and `mpi_regressions.rs` on CHA.8a's pattern, with one `Tally` for the scenarios' counts (review
  2026-12-06, C2, K4); `tetraleaf-kernels/src/translate.rs` and `tetraleaf-octree/src/octree/implementation.rs` into
  submodules by heading, moves only; `checks.rs`'s `check` (direct sum, 2 threads, one rank) once more per Helmholtz
  scenario family under `HelmholtzFmmBuilder::new` with only the tree named, its test time measured at opt-level 1
  (review 2026-12-08, C14, T10); `default_builder` no longer pinning `NodeTables::PerRank`; `mpi_regressions.rs` and
  `mpi_exec.rs` as directories of modules (review 2026-12-14, T10, T11). *Machines:* locust, Kathleen.

## Read first
- Reviews (checked against the tree on 2026-12-18): 2026-11-12-H6 C2, C3, K4, T1, T2, U2; 2026-11-19-H1 T1 (52 files,
  eleven `relative_l2`); 2026-11-25-H4 K9, T1; 2026-12-06-H5 K4 (`mpi_exec.rs` tallies in about 20 process-global
  statics); 2026-12-08-H5 C14, T10; 2026-12-14-H8 T10, T11. Today: `device.rs` 6,370 lines, `fmm.rs` 4,893,
  `mpi_exec.rs` 5,837, `mpi_regressions.rs` 4,996, `translate.rs` 3,910, `implementation.rs` 3,382; the SplitMix64
  constant in 61 `.rs` files of nine crates (some of them hashes, not generators: `mix`, `Mixer`); `relative_l2`
  defined ten times (three on `&[f64]`, the others on complex values, `Output<T>`, f32, `Value`, `DeviceScalar`, or an
  MPI reduction); `cube` and `plummer` in tetraleaf-validate's `points`, `device_cuda.rs`, `device_metal.rs` and
  `mpi_regressions.rs` (other `cube`s are different functions).
- CHA.8a's record `docs/helmholtz/tasks/CHA.8a.md` (the pattern: executable names kept, shared modules, the moves
  checked by script, the output compared).
- Group B's branch (`tbetcke/h-group-b`, in flight): it moves `Link`, `point_offsets`, `source_kind`, `same_type` out of
  `device.rs` into `device_shared.rs` and splits `helmholtz/device.rs`; it edits `helmholtz_common/checks.rs` (8 lines).
  Group C's edits `helmholtz_fmm.rs`, `helmholtz_m2l.rs` and Helmholtz library files this group does not move.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. The crate's name: `tetraleaf-test-support` (library `tetraleaf_test_support`), no dependencies, `publish = false`,
   `unsafe_code = "forbid"`, a member and default member, in `[workspace.dependencies]`; tetraleaf-octree names it by
   path (it declares its own dependencies). (recommended; standing rule, 2026-12-17)
2. Its contents: `SplitMix64` (tetraleaf-validate's, moved; validate re-exports it at `tetraleaf_validate::SplitMix64`),
   `points::{cube, plummer}` (validate's, moved; `tetraleaf_validate::points` re-exports them, so every path and draw
   stays), `relative_l2` on `&[f64]`. The machine facts and `ErrorAccumulator` stay in tetraleaf-validate:
   tetraleaf-bench needs validate's `Workload`, `Oracle`, `Distribution` and `Precision` too, so the "where that is all
   it needs" clause finds no case and bench keeps its dependency. (recommended; standing rule, 2026-12-17)
3. A copy is replaced only where its values stay bit for bit: the same `next_u64` and the same float map
   (`(x >> 11) as f64 * 2⁻⁵³` and `/ 2⁵³` are the same number), call sites renamed (`next` → `next_u64`/`uniform`); a
   copy with another map or another use of the constant (a hash) stays and is listed in the record. The tests' own fixed
   values and every test passing are the per-file check. (recommended; standing rule, 2026-12-17)
4. The MPI tests' `union`, `share`, `union_points` in one shared test module of tetraleaf-exec,
   `tests/ranks_common/mod.rs` (every user is a tetraleaf-exec test, so the crate stays free of MPI).
   (recommended; standing rule, 2026-12-17)
5. The device examples' helpers in `tetraleaf_validate::device_examples`, gated on `gpu`. (recommended; standing
   rule, 2026-12-17)
6. `mpi_exec` and `mpi_regressions` keep their executable names (`run-mpi-tests.sh` and the records' commands run
   unchanged): `tests/<name>/main.rs` with the `#[test]` and one module per scenario family; the process-global tallies
   become one `Tally` passed to the scenarios, asserted with the same values at the end. (recommended; standing rule,
   2026-12-17)
7. `fmm.rs`'s option enums into `fmm/options.rs` and report types into `fmm/report.rs`, re-exported at their paths
   (public API unchanged); the option enums are not gated on `gpu` (review 2026-11-12, U2), which would change the
   host-only API, so U2 stays open as a note. (recommended; standing rule, 2026-12-17)
8. `device.rs` without waiting for group B: `device.rs` stays the module root and keeps every item B's branch edits, so
   that B's merge of `main` applies its hunks unchanged (a trial merge shows it); one D9 set after every move (H8).
   (recommended; standing rule, 2026-12-17; refined from "after B's merge" at the split)
9. `default_builder` drops the `NodeTables::PerRank` pin (the per-node default then runs under every check; node tables
   change where tables live, not values, which the checks' bit-for-bit assertions show). (recommended; standing rule,
   2026-12-17)

10. `Tally` holds the counters the `#[test]` asserts at the end (13); the five `*_SEEN`/`SHADOWED` statics (records
    of which checks ran, not counts), `SCENARIO` and the thread-local `PENDING_VECTORS` queue stay as they were; the two
    checks that now take 8 arguments carry `clippy::too_many_arguments` with a reason, as the crate's other such items.
    (recommended; standing rule, 2026-12-17)

## Changes
**H1–H3 (CHA.4):** the crate `tetraleaf-test-support/` (`lib.rs`, `rng.rs`, `points.rs`, `norms.rs`), manifests,
`deny.toml` unaffected (no dependency), root `CLAUDE.md` (the `forbid` list, the crates), `workspace-structure.md`;
tetraleaf-validate's `rng.rs` and `points.rs`' two functions re-exported; the copies replaced in the test files and
`#[cfg(test)]` modules of tetraleaf-math, -ref, -tables, -simd, -plan, -exec, -kernels, -node, -validate (dev-dependency
each); `tetraleaf_validate::device_examples` for `m2l_kernels.rs`, `rotation_kernels.rs`, `gemm_variants.rs`,
`translation_kernels.rs` (and `leaf_kernels.rs`' `relative_l2` where equal); `tetraleaf-exec/tests/ranks_common/mod.rs`.
No library code path changes but validate's re-exports.

**H4–H7 (CHA.8):** moves only, but for `Tally` (H4), the two phases of `DeviceOperator::new` (H7) and the added checks
(H6):
- `tetraleaf-exec/tests/mpi_exec/main.rs` + modules; `tetraleaf-plan/tests/mpi_regressions/main.rs` + modules.
- `tetraleaf-exec/src/fmm/{options,report}.rs` (`fmm.rs` stays the module root, as `helmholtz/fmm.rs` does).
- `tetraleaf-kernels/src/translate/` and `tetraleaf-octree/src/octree/implementation/` by heading, tests apart.
- `tetraleaf-exec/src/device/` (`device.rs` the root) by type group; `DeviceOperator::new` a host phase (layouts,
  lists, the plan's views) and a device phase (uploads, kernels), each a private function, the same order of work.
- `tetraleaf-exec/tests/helmholtz_common/{checks.rs,mod.rs}`: `check` once more per scenario family under
  `HelmholtzFmmBuilder::new` with only the tree named, called from the executables that run the families.
- Data movement (the H7 gate's rule): none changes; every move keeps the transfers of the device path as they are.

## Tests that prove it
- **Moves:** `tools/helmholtz/group-h-check.py moves <old> <new files>` per split file (every item of the old file once
  in the new files, its text equal but for visibility and whitespace; impl members one by one), the old file from
  `git show origin/main:<path>` rustfmt-ed. Allowed differences named per file: `Tally` (H4: the statics and the
  functions that touch them), `new` and its two phases (H7), the `#[test]`s' call paths.
- **Same results:** `mpi_exec` and `mpi_regressions` at 1 rank (opt-level 1) print the same lines as `main`'s
  executables (timings masked; `cha-8a-check.py output`), and pass at 2 and 4 ranks (`run-mpi-tests.sh`).
- **CHA.4's draws:** every test of every touched crate passes with its fixed values unchanged (no expected value edited);
  the shared `SplitMix64` keeps validate's reference-sequence test.
- **H6:** the new `check` calls pass (direct sum, 2 threads, one rank, bit for bit as `check` asserts); their time at
  opt-level 1 recorded; every existing check passes without the `PerRank` pin (bit for bit where they assert it).
- **H5, H7 bits:** the existing bit-for-bit tests of the moved code (the operator, device, kernel and octree tests), and
  D9's runs' checksums equal between `main` and the branch.

## Checks
`/verify` on the M6 (fmt, Clippy default, workspace, `cpu,metal`, `rustfft`, the CUDA check, docs, the tests at
opt-level 1, the MPI list at 2 and 4 ranks, `helmholtz_device` on the CPU runtime, the kernel tests on the CPU runtime;
Metal's ignored kernel tests unsandboxed for `translate.rs`); the SIMD crate's other-architecture Clippy (H2 touches its
tests); `cargo deny --locked check licenses` (a manifest change); the moves script per file.

## Machine runs
- **H8 D9** (correctness and time of Laplace's paths moved in H5 and H7): locust (slot ledger, queued behind group C),
  `tools/helmholtz/group-a-anchor.sh` with A = the branch's `origin/main` merge base and B = the branch, part `chr2`
  (host and CUDA), five runs a side, `GATE=1`; Kathleen, `tools/helmholtz/group-a-kathleen.sh`'s `chr2` part, one
  `singlenode` job, c11b-004 and c11b-013 excluded.
- Decision rule, before the runs (D9 as signed off): a row fails when B's median is slower than A's by more than A's
  spread (max − min of A's five run medians); a failing row is repeated once and the repeat counts; a row that still
  moves is rerun with both sides at `-C llvm-args=-align-loops=64` (placement, B33), and a move that vanishes there is
  placement, recorded as such (CH8.1d's and CHA.5f's reading). Checksums equal or the move is not a move.

## Constraints and risks
- Constraint 1: Laplace's code moves (H5, H7) but no line of it changes but for paths, visibility and `new`'s two
  phases; outputs bit for bit (the tests, D9's checksums), times by D9.
- Conflicts: group B edits `device.rs` (decision 8) and `checks.rs`; group C edits `helmholtz_fmm.rs` and
  `helmholtz_m2l.rs` (H2's generator edits there are a few lines). The splits go first and fast; the other lanes merge
  `main` after.
- Risk: a copy replaced whose draws differ: caught by its test's fixed values, and avoided by decision 3's reading.
- Risk: dead code warnings in shared test modules: the scoped `allow(dead_code, reason = …)` on the `mod` declaration
  (CHA.8a's precedent).

## Pending runs
- Draft PR #412 (opened 2026-12-18 02:45 so that CI runs the merged moves early).
- Kathleen job 693647: **done** (1,703 s, node-c11a-020): D9 passes on every row of the normal set, errors equal; aligned
  set f64 p = 8 B +4.37 ms against A's spread 3.95 (ranges overlap), recorded; `tetraleaf-validate/results/helmholtz-group-h.md` §1.
- `/verify` on the M6: **done**, every step passed after 80055a32 (the MPI list at 2 and 4 ranks, `helmholtz_m2l` with
  `rustfft` at 1 and 2, release Clippy); H7's device checks in its worktree (section Members). The self-review: done, its
  four fixes in e5864cbe.
- locust D9 (host and CUDA): **running**, the one pending run. Started 2026-12-18 05:28 (ledger hold `fmm-lane-mac`;
  group B released locust at 05:25), PID 1812090 (setsid), `GATE=1 BACKENDS=host,cuda PARTS=chr2
  tools/helmholtz/group-a-anchor.sh` A = locust:`/data/ucahtbe/fmm/detached-3e4cce46` (`origin/main` 3e4cce46), B =
  locust:`/data/ucahtbe/fmm/tbetcke/h-group-h` (73e7ac0c), out `/data/ucahtbe/fmm/runs/group-h-d9` (`chain.log`,
  `runs.log`). Then: tables by `group-a-tables.py <out> main branch` into the report's §2 and progress.md's placeholder,
  the ledger line removed, `origin/main` merged, the PR ready.

## Open questions
None (standing rule: every question takes the recommended option).
