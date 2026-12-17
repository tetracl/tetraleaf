# CHA.5h The report's public types and the facade's last choices

Started 2026-12-17 on `tbetcke/h-cha-5h`. Roadmap: "CHA.5h The report's public types and the facade's last choices. Added
at CHA.5g (its self-review), off the priority list. Since CHA.5g, the public types read only through the hidden
`HelmholtzReport` (`HelmholtzBuildTimings`, `LevelMemory`, `GlobalLocalsReport`, `LeafVShape`, `TableTimings`,
`HelmholtzDeviceCounters`, `Regime`) are documented while their source is not, and public docs
(`HelmholtzFmmBuilder::max_points_per_leaf`, `table_store`, `NodeTables::Auto`, the module's P2P note) name the hidden
report. *Done when:* each type hidden or kept with its reason; `placement` and `device_counters` (where each kind ran
under the public `backend`) and `build_timings`, `kind_timings` (profiling) decided, facade or report, against Laplace's
`Fmm`, which keeps them; every output bit for bit. *Needs:* CHA.5g." Taken by name (the user, 2026-12-17:
`/next-task CHA.5h`). Proposal: none (HA); §2 constraint 1.

## Goal
A user of the public docs finds every getter and type that describes their own settings' outcome on `HelmholtzFmm`, as
on Laplace's `Fmm`, and is never pointed at the hidden report.

## Acceptance (the roadmap's *Done when*, with constraint 1)
- Each of the seven types hidden or kept, with its reason.
- `placement`, `device_counters`, `build_timings`, `kind_timings` decided, facade or report, against Laplace's `Fmm`.
- Public docs no longer name the hidden report.
- Every output bit for bit; Laplace untouched.

## Read first
- CHA.5g's record (`docs/helmholtz/tasks/CHA.5g.md`): the split rule. The facade keeps the evaluations and the problem.
  Its self-review's finding 6 is this task.
- Laplace's `Fmm` (`tetraleaf-exec/src/fmm.rs`): `placement`, `device_report`, `device_counters`, `build_timings`,
  `max_points_per_leaf` are public getters. Its per-kind timings reach every user through `evaluate`'s
  `StageTimings::kinds` (opt-in by `FmmBuilder::kind_timings`); there is no getter.
- `helmholtz/fmm/report.rs` (60 getters), `helmholtz/fmm.rs` (the facade, 15 public methods).

## Changes
`tetraleaf-exec` (Helmholtz only), with callers in tetraleaf-validate and `spikes/census`.

**The rule, added to CHA.5g's.** The facade also keeps a getter where Laplace's `Fmm` gives the same thing to every user:
how the user's own public setting resolved, and the profiling Laplace's facade reports. The report keeps the rest:
how the build chose, counted and measured under settings of the hidden `HelmholtzTuning`, and the operator.

**Five getters back on `HelmholtzFmm`.** Same name, signature, docs and body (`self.fmm.x` → `self.x`), removed from the
report:

| getter | Laplace's `Fmm` | why on the facade |
| --- | --- | --- |
| `placement(kind)` | `Fmm::placement` | where each kind ran under the public `backend` and `host_fallback` |
| `device_counters()` (feature `gpu`) | `Fmm::device_counters` | the same: the device's transfers, launches and syncs |
| `build_timings()` | `Fmm::build_timings` | profiling of the build, every user's |
| `kind_timings()` | `StageTimings::kinds`, from `evaluate` | profiling of an evaluation. Helmholtz's `evaluate` returns `Output<T>` without timings, so the getter is its one public reach |
| `max_points_per_leaf()` | `Fmm::max_points_per_leaf` | the public setter's resolved default |

Not moved, with the reason:
- `p2p_kernel`: the public `p2p_kernel` setter's resolved value. Laplace's `Fmm` has no such getter; it reads it from the
  operator, as `HelmholtzOperator::p2p_kernel` does. The operator stays on the report (CHA.5g).
- `dense_budget`, `table_build` and the other table builds: measurement.
- `node_tables`: its setter is `HelmholtzTuning`'s.
- `operator`: Laplace's `Fmm::operator` is public, but `HelmholtzOperator` carries the tables and every choice the build
  made, the report's matter. It stays on the report, CHA.5g's decision, and is this rule's one exception. The `fmm`
  module's P2P note names `HelmholtzOperator::p2p_kernel` for an operator built on its own.

The facade then has 20 public methods (4 of them doc-hidden: `reference_output`, `inject_device_error`,
`expansions`, `report`) and the report 55.

**The seven types.**

| type | decision | reason |
| --- | --- | --- |
| `HelmholtzBuildTimings` | kept | returned by `HelmholtzFmm::build_timings` |
| `TableTimings` | kept | a field of `HelmholtzBuildTimings`; also `HelmholtzOperator::table_timings`, public on a public type |
| `HelmholtzDeviceCounters` | kept | returned by `HelmholtzFmm::device_counters` |
| `Regime` | kept | `HelmholtzOperator::regimes`, public on a public type (the operator is built on its own too) |
| `LevelMemory` | `#[doc(hidden)]` | its one source is `HelmholtzReport::level_memory` (H8's memory measure, the harness's) |
| `GlobalLocalsReport` | `#[doc(hidden)]` | its one source is `HelmholtzReport::global_locals` (a measurement of `HelmholtzTuning::global_assignment`) |
| `LeafVShape` | `#[doc(hidden)]` | its one source is `HelmholtzReport::raised_v_shapes` (a measurement of the V rule) |

The other report getters' return types were checked: each has a public source or is a setting type of
`HelmholtzTuning` (CHA.5c kept those documented).
- Public sources: `LevelShape` (`HelmholtzOperator::level_shapes`), `TopCap` (`TopBytes::cap`), `DipolePrices`
  (`dipole_prices_for`), `LevelCosts` (`HelmholtzCosts::level_costs`).
- Laplace's: `LevelCounts`, `ExchangeTraffic`.
- tetraleaf-tables': `TableBuild`.

**Public docs.**
- Each public doc that names a moved getter links it on `HelmholtzFmm`: the operator's `kind_timings` notes, the device
  module's placement, `HelmholtzBuildTimings`, the builder's `max_points_per_leaf`.
- Each user-facing doc that names a getter staying hidden is reworded without it:
  - the `fmm` module's P2P note (→ `HelmholtzOperator::p2p_kernel`);
  - `HelmholtzFmmBuilder::table_store`;
  - `NodeTables::Auto`.
- Docs inside hidden items (`HelmholtzTuning`'s setters, the hidden types) and crate-private comments keep naming the
  report, as code text.
- The code text `HelmholtzReport::<moved>` becomes `HelmholtzFmm::<moved>` in the harness's and the CLAUDE.md files'
  prose. The records keep their names.

No new dependency or feature, no convention, no numeric change.

## Tests that prove it
- **The bits.** No getter's body changes. `tools/helmholtz/cha-5d-ab.py` over `tools/helmholtz/cha-5e-lines.txt` (27
  lines, 5 at two ranks), `main`'s release binaries against the branch's: every row the same, timings masked, and
  every exit code equal.
- **The existing tests** read the moved getters from the facade, at 1 rank (`cargo test --workspace`) and at 2 and 4
  ranks (the MPI list). They include `helmholtz_device` (`placement`, `device_counters`), `check_build_timings`, the
  leaf-size checks (`max_points_per_leaf`) and the kind-timings checks.
- **The docs.** `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps`, also exec with `cpu`. A grep of the public docs for
  `HelmholtzReport` lists only hidden items, private comments and the report's own module, recorded.
- **The surface.** Before and after: `HelmholtzFmm` 15 → 20 public methods (4 doc-hidden), `HelmholtzReport` 60 → 55.

## Checks
`/verify` on the M6:
- fmt;
- Clippy: default, examples, workspace all targets; exec and validate with `cpu` and with `rustfft`;
- `cargo check -p tetraleaf-exec --features cuda`; exec, validate and bench `--all-targets --features cpu`;
- docs with `-D warnings`;
- at opt-level 1, `cargo test --workspace`, the MPI list at 2 and 4 ranks, and the CPU-runtime `helmholtz_device`;
- `spikes/census`' Clippy and tests.

## Machine runs
None: no timing, and the A/B runs on the M6 are untimed comparisons of rows.

## Constraints and risks
- Constraint 1: Laplace's `Fmm` and the shared drivers untouched; no D9.
- Risk: a moved name shared with Laplace (`placement`, `build_timings`, `device_counters`, `max_points_per_leaf`)
  rewritten on a Laplace receiver. Prevented by rewriting only the `.report().x(` spans that the compiler rejects.
  Laplace's device driver's `driver.report().placement(kind)` in `fmm.rs` is not one of them.

## Pending runs
None.

## Open questions
None blocking. The split rule is stated above and in the PR.
