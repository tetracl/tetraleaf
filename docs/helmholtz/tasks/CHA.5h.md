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
- **The bits.** No getter's body changes. `tools/helmholtz/cha-5d-ab.py` over `tools/helmholtz/tasks/cha-5e-lines.txt` (27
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

## Results
- **The surface.** `HelmholtzFmm`: 15 public methods on `main`, 20 now. The five moved getters are `placement`,
  `device_counters`, `build_timings`, `kind_timings` and `max_points_per_leaf`. The 20 include 4 doc-hidden ones:
  `reference_output`, `inject_device_error`, `expansions`, `report`. `HelmholtzReport` has 55 getters, 60 before.
- **The move.** Bodies, docs and signatures are `main`'s report versions, with `self.fmm.` changed to `self.`.
  - 21 call sites were rewritten from the compiler's E0599 spans on `HelmholtzReport`: exec's tests 15, validate's
    harness 6.
  - One call site in `spikes/census`, also from the compiler.
  - The span-driven pass ran over the root workspace's targets with the features `cpu`, `rustfft` and `cuda`.
  - Laplace's `driver.report().placement(kind)` (`fmm.rs`, the device driver's report) is untouched.
- **The types.** `LevelMemory`, `GlobalLocalsReport` and `LeafVShape` are `#[doc(hidden)]`, each naming its one source.
  The other four are kept, with the sources in the table above (the self-review checked each against the code).
- **The docs.** After the change, `HelmholtzReport` appears in exec's sources only in:
  - the hidden `HelmholtzTuning` impl, the three hidden types, the hidden `report()` and `expansions()`;
  - the report module itself;
  - one crate-private function in Laplace's `fmm.rs` (CHA.5g's `exchange_traffic` note).

  `kinds.rs`' crate-private module doc names `HelmholtzFmm::kind_timings`.
- **The bits.** `tools/helmholtz/cha-5d-ab.py` over `tools/helmholtz/tasks/cha-5e-lines.txt`, comparing `main`'s (c34397fb)
  release `helmholtz_accuracy`, `helmholtz_boxes` and `helmholtz_fmm3d` with the branch's (each in its own target
  directory): 27 of 27 lines the same after masking times, every exit code 0 on both sides.

### Checks (the M6)
| command | result |
| --- | --- |
| `cargo fmt --all -- --check` | passed |
| `cargo clippy -- -D warnings`, `--examples`, `--workspace --all-targets` | passed |
| Clippy: exec and validate `--all-targets` with `cpu` and with `rustfft` | passed |
| `cargo check -p tetraleaf-exec --features cuda`; exec, validate, bench `--all-targets --features cpu` | passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` (and exec's with `cpu`) | passed |
| opt-level 1: `cargo test --workspace --no-fail-fast` (unit, integration, doc tests) | 1,799 passed, 0 failed |
| the MPI list at 2 and 4 ranks (`run-mpi-tests.sh`, opt-level 1) | 36 launches passed |
| `cargo test -p tetraleaf-exec --features cpu --release --test helmholtz_device` (CI's kernels job) | passed (241 s) |
| `spikes/`: `cargo clippy -p tetraleaf-spike-census --all-targets -- -D warnings` | passed |
| `spikes/`: `cargo test -p tetraleaf-spike-census` (opt-level 1, `target/spikes-opt1`) | 8 passed |
| the A/B above | 27 of 27 the same |

## Deviations
- The rule's one exception: `operator` stays on the report (the table above; the self-review's first finding).
- The first census test run was stopped after 37 minutes. It had been launched without `HWLOC_COMPONENTS=-darwin` and
  spun in the M6's hwloc (root `CLAUDE.md`, "MPI"). The rerun with the variable, at opt-level 1, passed in seconds.

## Open questions
None blocking. The split rule is stated above and in the PR.
