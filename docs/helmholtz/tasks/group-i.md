# Group I: CHA.9, CHA.10

Started 2026-12-18 on `tbetcke/h-group-i` (Mac lane; `/next-task group-i`). Roadmap: "The merged groups (2026-12-17)",
group I ("Documents, scripts and manifests, no timings; CHA.9's 'one crate per PR' is dropped. CHA.10's octree manifest
migration taken as recommended."). Both members are HA tasks: no proposal §10 row, no issue, no `Part of`; acceptance is
each line's *Done when* with constraint 1. CHA.9a (exec's, validate's and tables' CLAUDE.md) and CHA.10a (`common.py`) are
done.

## Members

| Item | Member, findings | State | Commits |
| --- | --- | --- | --- |
| I1 | CHA.9: the names (L4, C13, K7's descriptions), exec's `lib.rs` (two families, §3.15, P17's facades), tables' `lib.rs` (CHA.9a3's self-review), `helmholtz/fmm.rs`'s "Not yet" lines (P21, G3), bench as Laplace's (K18) | done (with I2's commits): the descriptions, exec's and tables' `lib.rs`, `helmholtz/fmm.rs`' head and "Not yet" lines, bench as Laplace's | 1a4548bb, 23397a11, 74380e59 |
| I2 | CHA.9: public rustdoc says what is (K1), bounded (decision 1) | done by two subagents: comments only (checked: no code line in the diff); exec's public `///` with an ID 1,314 → 1,250, narration 188 → 63 (the rest private, tests or a plain "before"); validate 34 → 4, the other crates to 0–7 | 23397a11 |
| I3 | CHA.9: CLAUDE.md files cut to their rules (K13, K15, C4, C15, the time rule) and the size check | done by a subagent: ref 10.5 → 6.1 KB, kernels 46.7 → 14.8, plan 44.8 → 20.2, simd 21.9 → 20.4, octree 16.6 → 15.6, exec 59.1 → 38.6, math; traced in `group-i-claude-md.md` | b9f2b5d0 |
| I4 | CHA.9/CHA.10: design documents and records: `workspace-structure.md` as built (C16, K1, K14 §5.2 and §6), `laplace-fmm-plan.md` §2.5 (M10), the proposal's §3.6 table (M17, M31), the census's level 2 (M37), the reports' stale figures (M34) | done by a subagent: as listed; Appendix A line | af895020 |
| I5 | CHA.9: the precision dispatch in one place (C9, C17) | done: `precision.rs` (`Width`, `of`, `cast`, `cast_ref`); the host chains (the φ step, `TableStores::of`, the f64 check, node signatures, four node-table chains) and, after group B's #413, the device's `same_type` (`device_shared.rs`, removed) and `is_f64`: no `TypeId` or downcast in tetraleaf-exec outside `precision.rs`; `helmholtz_device` and the device operator tests on the CPU runtime pass | 167bfc60, the commit after e9025d1a |
| I6 | CHA.10: `tools/helmholtz/`'s one-off scripts apart from the living tools, every reproduction line valid (K2) | done: 19 living, 208 moved to `tasks/`, 1,612 paths in 443 files; every script imports from /tmp under `python3 -I`, every `.sh` parses | a326bb23 |
| I7 | CHA.10: `tools/scaling/run.sh`'s task-named sweeps apart (K2) | done: `records.sh` (24 sweeps, their helpers and docs), the 32 sweeps' dry runs on macOS identical | a326bb23 |
| I8 | CHA.10: manifests: tetraleaf-octree on `[workspace.dependencies]` (U3; itertools 0.16, main's weekly check of 2026-12-18), its unused feature, module, files and `tools` (C11, K16), `approx` (K5), plan's `mpi` features (K7), validate's `[[example]]` list (U6), the truncation CSVs (K14) | done: octree on the workspace (itertools 0.16), `tools` test-only, the examples' generator their own, `types`/`battleship`/vtk/py removed, `approx` out, plan's `mpi`, validate's 11 examples | b74c1e69 |
| I9 | CHA.10: `Plan`'s constructors (P13) | done: `from_key_types` removed, 15 test calls | 72182840 |
| I10 | CHA.10: CI: `submodules`, timeouts, one composite package action, `run-examples` through `apt-install.sh` (U7, U11), simd x86_64's limit (G8), `run-mpi-tests.sh`'s list path (K12), the device graph's licences (U8), the repository checks (T12, U12, the CLAUDE.md size, I6's paths) | done: as listed; `repo-checks.py` passes | 74380e59 |
| I11 | CHA.10: Helmholtz tidies: `ComplexDegrees`' default, `C_LEAF` (P10), `helmholtz_accuracy`'s one-write lines (CHA.7a2), the "all targets" reference in `common.py` (B27) | done: as listed (the existing default assertion of `complex_degrees_by_rule` now reads the builder's term) | 1a4548bb |
| I12 | CHA.10: tetraleaf-kernels' `common.rs` and the frame wrappers once (L14, L17) | done: `common.rs`, `frame::leaf_*`; the two one-line `capacity` lookups left with their modules; the CPU runtime's 181 tests pass | 9b4838f2 |
| I13 | D9 on locust (host, CUDA) and Kathleen; the checks | done: Kathleen job 693675 and locust 2026-12-18 13:16–13:42, every row within `main`'s spread, errors equal; `/verify` on the M6 | a7dabecb, this commit |

## Goal
CHA.9: the documentation says what the code is and why its defaults are what they are, the history in the records.
CHA.10: the repository's tools, manifests and CI tidied as the reviews list, every output bit for bit.

## Acceptance (the roadmap's *Done when*, condensed; the full lines in `roadmap.md`, "Architecture and cleanup")
- **CHA.9:** "the rustdoc of public items says what the item does and why its default is what it is, the history in
  `progress.md` and the phase documents; each crate CLAUDE.md cut to its rules and checks (the time rule of
  `tetraleaf-exec/CLAUDE.md` restated to what holds); `docs/design/workspace-structure.md` has the Helmholtz modules; the
  crate descriptions and `tetraleaf-exec/src/lib.rs` name Helmholtz; `laplace-fmm-plan.md` §2.5's 0.76ᵖ named as the M2L's
  ratio (M10)", with the Alsos: C4 recorded in ref's and exec's CLAUDE.md; the device's and the φ step's downcasts; the
  proposal's §3.6 table; `helmholtz/fmm.rs`'s "Not yet" and build step 4; tables' `lib.rs`; C9's third instance and one
  helper (C17: one exec-private precision dispatch in place of the `TypeId` chains); P17 in `lib.rs`; ref's and kernels'
  CLAUDE.md; `DAMPING_FACTORED_FROM` (C15); M34's figures; `workspace-structure.md` as built (C16); plan's and kernels'
  CLAUDE.md cut with a size check (K15); the census's families (M37).
- **CHA.10:** "the one-off scripts of `tools/helmholtz/` and the task-named cases of `tools/scaling/run.sh` are apart from
  the living tools, each report's reproduction line still valid; `tetraleaf-octree/Cargo.toml` takes its versions from
  `[workspace.dependencies]` … and points at the GitHub repository; its unused features removed if no example or test
  names them", with the Alsos: `approx`; plan's `mpi` `complex`; the descriptions; validate's `[[example]]` list; octree's
  `types`, `battleship`, `_test_sphere.vtk`, `tools`, `find_examples.py`; `Plan`'s constructors; the workflows'
  `submodules`, timeouts, `apt-install.sh` and one composite action; `run-mpi-tests.sh`'s list path; `ComplexDegrees`;
  `C_LEAF`; the device graph's licences; the "all targets" reference; the truncation CSVs; `workspace-structure.md` §5.2
  and §6; `helmholtz_accuracy`'s one-write lines; `frame_centre`/`frame_ratio` once; the MPI executables listed or named
  one-rank; the spikes' CubeCL pins; kernels' `common.rs` and one `times_i_pow`; bench as Laplace's; simd x86_64's limit.

## Read first
- Reviews (checked against the tree on 2026-12-18 by two read-only subagents; their reports summarised in "Changes"):
  2026-11-12-H6 K1, K2, L4, M10, U3; 2026-11-19-H1 C4, K5; 2026-11-24-H4 C9, K1, K7, M17, U6; 2026-11-25-H4 C11, P13, U7;
  2026-12-03-H2 C9, C13, K11, K12; 2026-12-06-H5 C9, G3, K13, M31, P10, P17, U8; 2026-12-08-H5 B27, C15, K14, M34, U11;
  2026-12-14-H8 C16, C17, K15, K16, L14, M37, P21, T12, U12; 2026-12-16-H7 K18, L17, P21; `gates/H7.md` G8.
- CHA.9a's records (`CHA.9a1.md`–`CHA.9a3.md`: every old paragraph traced, the full text by `git show`).
- `main`'s weekly `run-dependency-checks` failed on 2026-12-18 (run 50228774060: octree's `itertools@0.15.0`, 0.16.0 out).

## Changes
- **I1** manifests' `description` of exec, ref, tables, kernels, simd, octree, bench name what they hold (Laplace and the
  Helmholtz family); exec `lib.rs`'s head and Conventions (§3.15), its `helmholtz` entry, a section "The two FMMs" (P17);
  tables `lib.rs`'s `helmholtz` entry (its ten submodules; RCR "to rounding") and "Serial and deterministic" (builds in
  parts); `helmholtz/fmm.rs`'s head, its "Not yet" lines (:126, :191); bench's CLAUDE.md, description, root `CLAUDE.md`.
- **I2** decision 1's reading over every crate's public `///`, exec first. Before/after counts in the report.
- **I3** ref's CLAUDE.md (137 lines, 86 of history) to its rules with C4 and C15, `approx` gone; kernels' (46.7 KB), plan's
  (44.8 KB, one line of 10,358 characters), simd's head, octree's map cell, exec's (59 KB: the time rule, the device section
  out of "Before finishing", Features one line each, C4, I5's module), each traced as CHA.9a did, the full text by `git show`;
  the size check (decision 2) in I10's job.
- **I4** `workspace-structure.md`: a section "As built (2026-12)" after the rename note (the twelve crates, the graph from
  the manifests, the Helmholtz modules, §5.1's rules by pointer), §5.2 and §6 marked as records with a pointer;
  `laplace-fmm-plan.md` §2.5 (0.76ᵖ the M2L's, 0.58 the evaluation's); proposal §3.6's p_l 129, 71, 41, 26 (Appendix A
  line); `spikes/census/SPIKE_REPORT.md` level 2's `Tables MiB` every family; `helmholtz-ch5-4b2.md` :46, :233 (five cases
  with CH5.4b1 §7), `helmholtz-ch2-2b1.md` :27 (0.26×).
- **I5** decision 3: `tetraleaf-exec/src/precision.rs` (crate-private): `Width { F32, F64 }`, `of::<T>()` (the one `TypeId`
  test, the one `unreachable!`), `cast`/`cast_ref`; the chains of `device.rs` (`same_type`), `helmholtz/device.rs`
  (`same_type`, `is_f64`), `operator_phi.rs` (`plans`), `fmm.rs` (`TableStores::of`, the f64 check), `node_signatures.rs`,
  `node_tables.rs` on it. Exec's CLAUDE.md names it the one place.
- **I6** decision 5: `git mv` every one-off of `tools/helmholtz/` into `tools/helmholtz/tasks/`; living at the top:
  `common.py`, `ch9-1-runs.sh`, `ch9-1-matrix.txt`, `ch9-1-tables.py`, `ch9-1c-tables.py`, `cha-5d-ab.py`,
  `ch2-1d3c2-runs.sh`, with a `README.md`; the moved scripts' imports and root paths fixed; every `tools/helmholtz/<moved>`
  path in the repository rewritten (records edited by path only); the path check of I10.
- **I7** decision 6: `tools/scaling/run.sh` keeps the living sweeps (`t9-fmm3d` among them) and the shared launch code;
  the task-named sweeps go into `tools/scaling/records.sh`, which `run.sh` hands any sweep it does not know, so every
  `tools/scaling/run.sh <sweep>` line stays valid.
- **I8** decision 7: octree `edition`, `license`, `homepage`, `repository` from `[workspace.package]`; `mpi`, `rlst`,
  `rand_chacha` from the workspace, `itertools = "0.16"` and `rand = "0.10"` added there; `battleship`, `types.rs`,
  `_test_sphere.vtk`, `find_examples.py` removed, `strict` kept (decision 8); `tools` behind `cfg(test)`, `rand`
  and `rand_chacha` dev-dependencies, the three examples' key generator in their shared module (decision 9); `approx` out
  of the root and two CLAUDE.md files; plan's `mpi` from the workspace (rlst unifies `complex` in); validate's eleven
  undeclared examples declared; the truncation CSVs named as tracked inputs (decision 13); root `CLAUDE.md`'s rule on
  octree's manifest.
- **I9** decision 10: `Plan::from_key_types` removed (no library caller; 15 test calls to
  `from_key_types_with_rules(…, &PlanRules::default())`); `with_global_locals_on` kept (a step, not a constructor).
- **I10** `submodules` out of `run-tests.yml`, `run-examples.yml`, `run-dependency-checks.yml`; the last gets
  `timeout-minutes: 15`; `.github/actions/apt-packages/` (cache key, cache, `apt-install.sh`, the explanation) used by
  `run-tests`, `run-tests-kernels`, `run-tests-rustfft`, `run-tests-mpi` and `run-examples`; `run-tests-simd`'s limit 15
  minutes (trimming its release step left to group F, which owns tetraleaf-simd); `run-mpi-tests.sh build` refuses a list
  inside the work tree unless under `target/` or ignored (decision 11); `deny.toml` and root `CLAUDE.md` state the device
  graph unchecked with the licences measured (decision 12); `.github/scripts/repo-checks.py` (every MPI test executable
  listed or named one-rank, the spikes' CubeCL pins equal the root's, the CLAUDE.md sizes, every `tools/helmholtz/` and
  `tools/scaling/` path in the repository present) in a new job `run-repo-checks` (decision 19).
- **I11** `ComplexDegrees`' `Default` the builder's `Scaled(CH5_4B_COMPLEX)` (decision 14); `C_LEAF` renamed (decision
  15); `log_line!` in `tetraleaf-validate/src`, used by `helmholtz_accuracy` and `helmholtz_boxes` (decision 16);
  `common.py`'s `boxes_reference` with a selftest case.
- **I12** decision 17: `tetraleaf-kernels/src/common.rs` (`degree_of`, `cpu_units`, `require_f64`, `times_i_pow` on
  `(re, im, k)` with `k % 4`, `capacity(p, &CAPACITIES)` where the shape agrees); `frame_centre`/`frame_ratio` once in
  `frame.rs`. Arithmetic unchanged.
- Conventions: none. Dependencies: itertools 0.16 for octree (a fifth version in the lock; 0.15 stays for rlst and CubeCL).

## Tests that prove it
- No test changes its expected value. I5, I8, I9, I11, I12 are refactors: the existing tests (exec's Helmholtz executables at
  one, 2 and 4 ranks, the device tests on the CPU runtime and Metal, kernels on the CPU runtime and Metal, octree's examples at
  2 and 4 ranks, plan's `mpi_regressions`) pass unedited but for the renamed paths.
- I6/I7: the repository check (every referenced script path exists); `common.py selftest`; `python3 -m py_compile` and
  `bash -n` over every moved script; one moved report script rerun on a committed output, its output byte-identical.
- I8: `cargo tree -e normal` (no fftw-sys), `cargo deny --locked check licenses`, `.github/scripts/dependency-check.sh` clean
  but for the exempt pins.
- I12, constraint 1: the kernels' tests (CPU runtime, Metal), the CUDA tests on locust; D9.

## Checks
`/verify` on the M6 (fmt, Clippy default/examples/workspace, `cpu,metal`, `cpu`, CUDA check, docs, `cargo test` and
`--workspace` at opt-level 1, the MPI list at 2 and 4 ranks, octree `strict`, kernels on the CPU runtime and Metal, the
device gates on the CPU runtime), `cargo deny`, the repository check, the dependency check, the composite action by CI.

## Machine runs
D9 (decision 18): the Laplace code changes (octree's itertools and `tools`, plan's constructors, kernels' shared helpers,
`device.rs`'s cast) run D9 on locust (host and CUDA) and Kathleen, the group's one campaign per machine, as group H did.

## Constraints and risks
Constraint 1: Laplace code touched in I5 (`device.rs`), I8 (octree), I9 (plan), I12 (kernels); outputs bit for bit by the
tests, times by D9. I6 rewrites paths in ~270 record files: a mechanical `sed` limited to the moved names, checked by the
path check. I10 changes `.github/`: every CI job runs.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. K1's reading: public items' `///` lose narration (a removed setting, a superseded rule, "since X / until Y", a date, a
   machine time); a default keeps one sentence of why and one pointer to the record that measured it; `//!` and private
   comments left. Exec, validate, tables first.
2. The CLAUDE.md size check: each crate's file at most 40,000 bytes and no line over 400 characters.
3. The precision dispatch: a crate-private module with an enum (C17's sealed trait would rebind ~125 Helmholtz bounds and
   make the trait public; recorded for CH7.7, which reopens f32).
4. `workspace-structure.md`: a section "As built" at the top, the old sections kept as the record they declare themselves.
5. The one-offs move to `tools/helmholtz/tasks/`, the living tools stay; records' paths rewritten, nothing else in them.
6. `tools/scaling/`: `records.sh` behind `run.sh`'s fallback, so no record's line changes.
7. octree on `[workspace.dependencies]`, itertools to 0.16 (its breaking changes touch nothing octree uses).
8. `strict` kept: octree's CLAUDE.md check names it.
9. octree's `tools` under `cfg(test)`, `rand` and `rand_chacha` dev-dependencies, the examples' copy in their module.
10. `from_key_types` removed; `with_global_locals_on` kept.
11. `run-mpi-tests.sh`: a list inside the work tree must be under `target/` or ignored; outside the tree (CI's
    `$RUNNER_TEMP`) allowed. A departure from the literal "outside `target/`", which would refuse CI's own lists.
12. The device graph's licences stated unchecked, with the non-permissive ones measured (MPL-2.0, Zlib, BSL-1.0, CDLA,
    LLVM exception; no GPL), not a second blocking check.
13. The truncation CSVs kept as tracked inputs of `sweep.rs` and `ch4-3c2-pairs.py`, named in `spikes/README.md`.
14. `ComplexDegrees::default()` returns the builder's `Scaled(CH5_4B_COMPLEX)` (no caller; the API kept).
15. `C_LEAF` renamed `D11_C_LEAF` (the leaf rule's constant of D11, read by tests; `DEFAULT_C_LEAF` the builder's).
16. `log_line!` moved to `tetraleaf-validate`'s library.
17. Kernels' helpers shared including Laplace's (`degree_of`, `cpu_units`, the frame wrappers): the same `#[cube]` bodies.
18. D9 on locust and Kathleen for the Laplace code touched (the row's "no timings" predates I5, I8, I9, I12's code).
19. The repository checks in a job of their own (`run-repo-checks`), not in `changes`, whose failure would skip
    `run-tests` and pass the required check.

## Pending runs
- Self-review (a subagent): done; fixed B1 (the path check scanned its own exemptions), N1 (`records.sh`'s hand-off
  read `launch`'s global `status` and suspended `set -e`: now `is_record_sweep`, then a plain call; dry runs identical
  again), N2 (17 short sibling names qualified), N3, N4, N5; B2 (the ticks before I5's device part and D9) is the draft
  state recorded here.
- Kathleen job 693675: **done** (1,707 s, node-c11a-023; A `main` 311ebdae, B 167bfc60): D9 passes on every row of the
  normal set, errors equal; aligned set f64 p = 8 B +4.10 ms against A's spread 3.59 (ranges overlap), recorded as group
  H's; the report §1; raw outputs `~/projects/fmm-archive/kathleen/group-i/d9/`; the ledger hold removed.
- locust D9 (host and CUDA, parts chr2 and dense, `GATE=1`): **done** 2026-12-18 13:16–13:42 (PID 2823230; A `main`
  b258393d, B 90146907): every row within `main`'s spread, errors equal, no run repeated; host f64 p = 6's ranges apart
  within the spread, recorded; the report §2; raw outputs `~/projects/fmm-archive/locust/group-i/d9/`; the ledger hold
  removed, CHA.22's session told. Nothing pending.
- `/verify` on the M6: **done**, every step passed: fmt, Clippy (default, examples, workspace, octree `strict`, validate
  and exec `rustfft`, exec and kernels `cpu,metal`, x86 SIMD), the CUDA checks, docs (also exec with `cpu`), `cargo deny`
  (no fftw-sys or rustfft by default), `repo-checks.py`, `common.py selftest`; at opt-level 1 CI's `cargo test`, the
  doctests, `cargo test --workspace` (the one-rank Helmholtz FMM runs included) and the MPI list at 2 and 4 ranks (every
  launch passed); kernels on the CPU runtime (181) and Metal by hand (67, ignored set); after the merge of group B:
  Clippy (workspace, `cpu,metal`, `rustfft`), the CUDA check, docs, `helmholtz_device` and the device operator tests on the
  CPU runtime, exec's unit tests. By hand on the branch: `run-dependency-checks` and `run-examples` (both green).
- I5's device part: **done** after merging `origin/main` with group B (e9025d1a).

## Open questions
none (standing rule).
