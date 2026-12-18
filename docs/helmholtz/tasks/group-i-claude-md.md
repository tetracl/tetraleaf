# Group I, item I3: the crate CLAUDE.md files cut to their rules (trace)

The method of CHA.9a1–CHA.9a3: keep every rule and check, one line per feature pointing at the module
docs and the task record, the history in the records. The full text before the cut of each file:
`git show 311ebdae:<crate>/CLAUDE.md` (`origin/main` at the cut). Limits (decision 2): every
`tetraleaf-*/CLAUDE.md` at most 40,000 bytes, no line over 400 characters.

| File | Before (lines, bytes) | After (lines, bytes) |
| --- | --- | --- |
| `tetraleaf-ref/CLAUDE.md` | 137, 10,469 | 84, 6,065 |
| `tetraleaf-kernels/CLAUDE.md` | 542, 46,704 | 176, 14,757 |
| `tetraleaf-plan/CLAUDE.md` | 293, 44,771 (12 lines > 400, one of 10,358) | 288, 20,163 |
| `tetraleaf-simd/CLAUDE.md` | 271, 21,884 | 254, 20,434 |
| `tetraleaf-octree/CLAUDE.md` | 232, 16,611 (1 line > 400) | 230, 15,633 |
| `tetraleaf-exec/CLAUDE.md` | 645, 59,051 | 451, 38,637 |
| `tetraleaf-math/CLAUDE.md` | 69, 5,104 | 69, 5,096 |
| `tetraleaf-validate/CLAUDE.md`, `tetraleaf-tables/CLAUDE.md` | 24,605; 19,741 | unchanged (within the limits) |

Legend: **kept** (as it was or reworded without loss), **condensed** (the rule kept, the detail in the
place named), **module docs** (the crate's module docs hold it), **record** (a task record, report or
design document holds it), **dropped** (history or obsolete, with the reason).

## tetraleaf-ref

| Old paragraph | Where it went |
| --- | --- |
| Purpose (:3–5) | kept, with a pointer line to the module docs, the records and `git show` |
| Phase 1, Phase 6 T5, T8 (:6–12) | condensed into the map's first line; tests and fixture named |
| CH1.3a (:13–17) | map line `helmholtz::p2p`; checks in `tests/helmholtz/` (module docs) |
| CH1.3b (:18–23) | map line `helmholtz::{Level, Workspace, leaf}`; checks: module docs, CH1.3b record |
| CH1.3c (:24–30) | map line `helmholtz::{rcr, direct}`, the identical-signature rule kept there |
| CH6.1b, CH6.1f (:31–43) | map line `helmholtz::plane_wave`; the rules were already in "Rules" (kept) |
| CH1.3d1 (:44–51) | map line `helmholtz::diagonal`; the double-double rule already in "Rules" (kept) |
| CH4.1a, CH4.1b (:52–55) | dropped: history (accessors made public, a rename; no value changed) |
| CH4.2a (:56–61) | condensed (map: large degrees ignored, release); test detail in `CH4.2a.md` |
| CH4.3c1, CH4.2c1 (:62–75) | map line (`Extended*`, `AngleTable`); the hash checks in their records |
| CH5.5 (:77–80) | new rule "two forms joined at `DAMPING_FACTORED_FROM`" (review 2026-12-08, C15) |
| CH9.0a (:82–88) | map lines `helmholtz::p2p`, `leaf` (dipoles); checks in the CH9.0a record |
| Rules (:90–122) | kept; new rule C4 (review 2026-11-19): the host FMM's leaf operators are this crate's |
| Allowed dependencies | kept, `approx` removed (no member uses it; I8) |
| Test oracle | kept |

## tetraleaf-kernels

| Old paragraph | Where it went |
| --- | --- |
| Purpose (:3–23, one task list) | condensed into Purpose and a map, one line per module with task and tests |
| Views (:28–30) | kept |
| Transfers without a host copy (:31–49) | condensed: two rules (drop a view before the next download; the debug-log launch panic); tests in Phase 4S T11 record |
| Output gather (:50–62) | condensed: the rounding rule, the f64 refusal, "never fuse…" kept; tests in module docs |
| Column scatter (:63–70) | condensed: assignment, distinct indices, −0.0 kept |
| CPU units (:71–74) | kept |
| P2P (:75–87) | condensed; layout defaults in module docs and device-path.md §18; the sign-off rule kept |
| Helmholtz P2P (:88–103) | condensed: GPU layouts only, f64 only, built-ins, dipoles' order, sign-off; contracts and tests in `CH7.2b1.md`, `CH7.2b2.md`, module docs |
| Helmholtz P2M…M2P (:104–124) | condensed: restated routines, `CAPACITIES` (≤ 510), `Cube`, f64, order, sign-off; contracts in `CH7.3a–c.md` |
| RCR, diagonal, exponential M2L (:125–167) | condensed into two rules (no tables dependency, `Cube`, f64, the shared-memory refusals, step order; the GEMM and descriptor checks); contracts, tests, times in `CH7.1a.md`, `CH7.4a.md`, `CH7.5d1.md` |
| Several charge vectors (:168–177) | kept (condensed) |
| Dipole sources (:178–201) | condensed: own P2P kernels, charges then moments, never r⁻⁵, comptime flags; contracts and test counts in Phase 6 T8d record |
| Leaf operators (:202–218) | condensed: operation for operation, frames exact, plan's order, operator bounds; layouts in module docs |
| Grouped translations (:219–265) | condensed into four rules ((B) and (A); the hand-written GEMM's order; the library GEMM's guard; coefficient-major kept tested, `VERSION`); layouts, budgets, files in module docs; T12's measurement in `tune` docs |
| Phase 6 T7 items (:266–297) | condensed into two rules (the bits of Phase 4; the shared layout on the CPU runtime, `UNROLLED_LOADS`); tests in module docs |
| Rotation M2L (:298–316) | condensed: step for step, explicit `fma`, sign-off; layouts in module docs |
| Plane-wave M2L (:317–342) | condensed: one owner, replica bit for bit, distinct columns, skipped frames, sign-off; `covering` in the map |
| Timing windows (:343–353) | condensed (the `None` rule, two syncs, never autotune) |
| Generic, Unsafe, Backend coverage, Accumulation, Arithmetic (:354–397) | kept, each as bullets of ≤ 4 lines; the AArch64 split rule kept |
| Kernel tests (:398–401) | kept |
| Test budget (:402–436) | condensed: the 2-minute and 30-s rule and `#[ignore]` kept; per-task test times dropped (in each task record); compile-time commands kept |
| CubeCL features (:437–446) | condensed; the source lines of the `persistence` finding in device-path.md §3.4 |
| Environment variables, Sandbox, Before finishing (:447–466) | kept ("M3 Max" now "the development Mac") |
| CUDA (:468–528) | condensed to rules (running, `#[ignore]`, `GPU_MAX_CUBES`, defaults tested, the TF32 guard, `PLANE_POS`, bit identities); the device facts, counts and times dropped to device-path.md §18 (the measured record) |
| Allowed dependencies, Test oracle | kept; the oracle gains the Helmholtz kernels' line (from the old rules) |

## tetraleaf-plan

| Old paragraph | Where it went |
| --- | --- |
| Project (:6–27) | kept; Redistribution's sentence into the map; pointer line added |
| Code map cells (:34–57) | one line each; the rules inside them moved to "The interaction lists" and "Stores and exchanges" (bit for bit without a rule, rows only shortened, P1/P2, `chunk(t)` and `first()`, every multipole once, `Direct` the oracle, `Shared` refused when overlapped, `LocalExchange` no collective without the rule, the order within a leaf); mechanisms to module docs |
| `*_tests.rs` cells (:44, :47–54) | one line ("72 serial unit tests, no MPI"); the lists of what each checks are in the files |
| `tests/mpi_regressions/` cell (:56, 10,358 characters) | one line; the check list is in the test's module docs and code (each check function named there) |
| `plan_build_cost.rs` (:58) | kept (the crate's one `unsafe`) |
| The interaction lists (:71–115) | kept; `from_key_types` now `from_key_types_with_rules(…, &PlanRules::default())` (I9, P13); Phase 5S history dropped; the global-locals rule added from the map |
| Host data (Phase 5 T7) (:117–148) | section renamed "Host data"; kept; `ReceivedCoarse` history and "untested until a caller sets the rule" dropped (history) |
| Overlap (Phase 5 T9) (:150–187) | renamed "Overlap"; kept; the overlapped order's detail condensed (module docs, "Overlap"); `OverlapTimes`' contents to module docs |
| Dependencies (:189–202) | kept; rlst's version history dropped (the lock file holds it); `mpi` with `complex` gone (the workspace entry, I8) |
| Crate checks, Multi-rank runs (:204–244) | kept; "M3 Max" now "the development Mac", `HWLOC_COMPONENTS` added from the root file; the "72 unit tests" count dropped (it changes) |
| Octree input and MPI discipline | kept |
| Conventions (:261–293) | kept; the coverage paragraph condensed; Phase 3 and Phase 5 T2 history reduced to their rules |

## tetraleaf-simd

| Old paragraph | Where it went |
| --- | --- |
| Purpose and Phase (:3–34) | condensed into Purpose and a five-line map (kernel: task, contract section of simd-p2p.md §4, tests); pointer line added |
| Rest | unchanged |

## tetraleaf-octree

| Old paragraph | Where it went |
| --- | --- |
| Map cell `implementation.rs` (:28, 1,177 characters) | one line of the submodules (≤ 300 characters); the machinery in the module docs |
| `tools.rs` row (:30) | now `#[cfg(test)]`; the examples define their own `seeded_rng` (and `generate_random_keys`) as copies |
| `types.rs` row (:31), `find_examples.py` row (:35) | dropped: the files are removed in I8 |
| `battleship` (:39–40) | dropped: the feature is removed in I8; `strict` kept (decision 8) |
| Rule on `tools::…` (:229) | kept, the test-only module and the examples' copies named |
| `_test_sphere.vtk` (:232) | dropped (the file is removed in I8); "VTK output stays out of commits" kept |

## tetraleaf-exec

| Old paragraph | Where it went |
| --- | --- |
| Purpose | kept; second pointer `git show 311ebdae:…` added |
| Map (:13–46) | condensed (files and types; their contents in module docs) |
| Rules for every path | kept; two new rules: C4 (review 2026-11-19) and the precision dispatch in `src/precision.rs` (review 2026-12-14, C17; I5) |
| Laplace's paths (constraint 1) | kept |
| Helmholtz's paths: the cut, the defaults (:126–148) | kept; task IDs of each default dropped (history); `TopBytes` and `MultipoleBuffers::Shared` added to the list from Features |
| `default_builder` (:141–148) | condensed; which settings it names is in `tests/helmholtz_common/` |
| Machine class (:149–164) | condensed: one table per class, the agreement, the settings a test names; the list of class-chosen constants is `machine.rs` |
| Per-node budgets (:160–164) | kept |
| Tables per node (:165–177) | kept as rule; who builds which share (leader, shares, NodeBuffers) to module docs ("Tables per node") and CH8.0b–c3; the octave-sweep measurement to CH8.4 (`results/helmholtz-ch8-4.md`) |
| Source signatures per node (:178–184) | kept |
| Determinism, RCR readers, kind of k, dipoles, approximate M2Ls (:185–202) | kept |
| Builder and `HelmholtzFmm` (:203–212) | condensed: the rules kept; the getter lists in `HelmholtzFmm`'s docs (CHA.5h) |
| `rules`, typestate, names, measurement settings, degree rule, range, leaf kernels, φ step, pruning, timings (:213–248) | kept (`far_steps_everywhere` added to the settings and the oracle, from Features) |
| Features (:250–418) | one line each (record, module docs, main checks); the rules inside moved to "Helmholtz's paths": the cost models fixed and re-opened by a default change; settings that move only data or threads change no bit; the assigned locals on the evaluator's plan; locals by position via `first()`; no late pool (NUMA); no default reads the partition (CH4.3f); ε_l derived once. Mechanism and secondary check names: module docs and records |
| Threads and BLAS | kept |
| Tests and MPI: executables (:430–442) | condensed (each file's gate in its module docs) |
| The time rule (:473–477) | restated to what holds: tests sized for CI's opt-level 1; a slow case under `cfg(tetraleaf_unoptimized)`, `#[ignore]` or a validate example; the five Helmholtz FMM executables the recorded exception, their opt-level-1 times in the task record; the 2,100-s and per-executable times dropped (CHA.8a's record) |
| `cfg(tetraleaf_unoptimized)` (:478–482) | kept; `DEBUG_PLANE_BUDGET`, `DEBUG_VECTORS_BUDGET` moved here from `mpi_exec`'s bullet |
| CI's MPI list (:467–469) | kept; `helmholtz_device` added (it is in `run-mpi-tests.sh`'s list) |
| The device path | kept; the Helmholtz exception of residency moved into the Helmholtz subsection |
| "### The Helmholtz device path (CH7.2a)" (:542–595, inside "Before finishing") | moved under "The device path", condensed: refusals, fallback bit for bit, on-device kinds, checks, host stores, never return early, no node collective with a device; per-kind launch details, views, degrees and counters to `helmholtz::device`'s module docs and CH7.2c, CH7.3d, CH7.1b, CH7.1c, CH7.4b, CH7.5d2 |
| Before finishing | kept |
| CUDA (:597–614) | condensed; the 16-min run time and the pre-CH7.5e rule dropped (device-path.md §18, CH7.5e) |
| Allowed dependencies, Test oracle | kept |

## tetraleaf-math

| Old paragraph | Where it went |
| --- | --- |
| Allowed dependencies (:56) | `approx` removed (no member uses it; I8) |
