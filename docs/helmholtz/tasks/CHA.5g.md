# CHA.5g `HelmholtzFmm`'s report apart

Started 2026-12-17 on `tbetcke/h-cha-5g`. Roadmap: "CHA.5g `HelmholtzFmm`'s report apart. Added at the H7 gate
(2026-12-16, the user: "Accept all (Recommended)"; review 2026-12-16, P22, P23), off the priority list; triaged as an Also
on CHA.5e, which merged (#388) before the gate. *Done when:* `HelmholtzFmm`'s ~55 report getters behind a doc-hidden
`HelmholtzReport<'_>` from `fmm.report()`; the hidden `HelmholtzTuning`'s consumers outside the crate (tetraleaf-validate,
`spikes/census`) named, with P5's feature if it becomes a boundary; every output bit for bit. *Needs:* CHA.5e."
Proposal: none (HA); §2 constraint 1.

## Goal
`HelmholtzFmm` shows what a user calls to evaluate and what describes the problem it solves; how the build chose,
counted and measured moves to a doc-hidden report.

## Acceptance (the roadmap's *Done when*, with constraint 1)
- The report getters on a doc-hidden `HelmholtzReport<'_>` from a doc-hidden `HelmholtzFmm::report()`.
- `HelmholtzTuning`'s consumers outside tetraleaf-exec named; a feature only if the tuning becomes a boundary.
- Every output bit for bit.
- Laplace untouched (constraint 1).

## Read first
- Review 2026-12-16 (`docs/reviews/2026-12-16-H7.md` §2.5): P22, "`HelmholtzFmm` is now the wide type: 74 public methods,
  about 55 report getters (`helmholtz/fmm.rs:2443-3347`). Change: a doc-hidden `HelmholtzReport<'_>` from
  `fmm.report()`." P23, "The hidden `HelmholtzTuning` has consumers outside the crate (`spikes/census`, validate):
  `doc(hidden)` is a naming convention, not a boundary (P5)." Checked on 2026-12-17: 74 `pub fn` in `HelmholtzFmm`'s
  impl (`helmholtz/fmm.rs` 2456–3360).
- Review 2026-11-12, P5 (eight doc-hidden test hooks on public types; a `test-util` feature as the alternative).
- CHA.5c's record (the builder's user setters against `HelmholtzTuning`), the model this split follows.

## Changes
`tetraleaf-exec` (Helmholtz only):
- **The rule.** `HelmholtzFmm` keeps:
  - the evaluations: `evaluate`, `evaluate_into`, `evaluate_sources`, `evaluate_sources_into`;
  - the problem as built: `octree`, `plan`, `domain`, `degrees`, `nlevels`, `densities`, `gradients`;
  - the three doc-hidden test hooks, which P5 owns, not P22: `reference_output`, `inject_device_error`, `expansions`;
  - the new `report()`.

  Everything else is a report of how the build chose, counted or measured, and moves to `HelmholtzReport` with the same
  name, signature, docs and body (`self.x` → `self.fmm.x`): the operator, placements and device counters, the choices
  and budgets, the node and exchange settings, the timings and tables, the counts, memory, costs and interactions, the
  near rules' crossovers, pruning and regimes, and the leaves. That is 60 getters.
- **The report.** `pub struct HelmholtzReport<'a, 'o, T, C>`, a borrow of the facade, `#[doc(hidden)]`, in a new child
  module `helmholtz/fmm/report.rs` (it reads the facade's private fields as a descendant module), re-exported beside
  `HelmholtzFmm`. Bodies move unchanged; `fmm.rs` shrinks by about 900 lines (as built: 3,397 → 2,864 lines, the doc and `report()`
  added).
- **The callers.** Every caller of a moved getter (exec's tests, tetraleaf-validate, `spikes/census`; tetraleaf-bench
  calls none) calls `fmm.report().x(…)`, rewritten from the compiler's errors by script, not by name (`plan`,
  `octree`, `kind_timings` and others are also Laplace `Fmm`'s, which keeps them).
- **P23.** `HelmholtzTuning`'s consumers outside tetraleaf-exec named in its docs and in `tetraleaf-exec/CLAUDE.md`:
  tetraleaf-validate (the harness: `src/helmholtz_accuracy.rs`, `examples/helmholtz_accuracy.rs`,
  `examples/helmholtz_boxes.rs`) and `spikes/census` (`src/library.rs`). No feature: both are this workspace's measurement
  tools, built with the crate. A `test-util`-style feature would only move the `doc(hidden)` convention into their
  manifests, so `HelmholtzTuning` stays a documented, hidden convention, not a boundary. The decision is recorded here and
  in the PR; P5's feature stays open on CHA.5's line of history (review 2026-11-12) for the test hooks.
- No new dependency or feature, no convention, no numeric change.

## Tests that prove it
- **The bits.** No getter's body changes, and the evaluations are untouched. The harness prints the report's getters in
  its rows (choices, counts, levels, timings' columns aside), so `tools/helmholtz/cha-5d-ab.py` over
  `tools/helmholtz/cha-5e-lines.txt` (27 command lines, 5 at two ranks), with `main`'s and the branch's release
  binaries, must give every row the same (timings excepted, as at CHA.5d/5e) and equal exit codes.
- **The existing tests.** The Helmholtz FMM executables (`helmholtz_fmm`, `helmholtz_m2l`, `helmholtz_near`,
  `helmholtz_yukawa`, `helmholtz_node`, `helmholtz_device`) at 1 rank (`cargo test --workspace`) and at 2 and 4 ranks
  (the MPI list), `tests/helmholtz`, validate's tests: they read the moved getters through `report()`.
- **The docs.** A doctest on `HelmholtzReport` (`no_run`, MPI) shows `fmm.report().level_counts()`.
- **The surface.** A count of `HelmholtzFmm`'s public methods before (74) and after (15), recorded.

## Checks
`/verify` on the M6 (Mac lane): fmt; Clippy (default, examples, workspace all targets; exec and validate with `cpu`
and with `rustfft`); `cargo check` exec `--features cuda`, exec/validate/bench `--all-targets --features cpu`; docs with
`-D warnings`; at opt-level 1 `cargo test --workspace` (and its doc tests); the MPI list at 2 and 4 ranks; `spikes/census`'
Clippy and tests from `spikes/`. The CPU-runtime `helmholtz_device` test (kernels' CI job runs it) on the M6.

## Machine runs
None. No timing (the task moves getters), and the A/B harness runs on the M6 are untimed comparisons of rows.

## Constraints and risks
- Constraint 1: Laplace's `Fmm`, `FmmBuilder` and every shared driver untouched; only `helmholtz/` and Helmholtz
  callers change. No D9.
- Risk: a moved name shared with Laplace's `Fmm` (`plan`, `octree`, `kind_timings`, `work_cut`, …) rewritten on a
  Laplace receiver. Prevented by rewriting from the compiler's E0599 spans on `HelmholtzFmm` only.
- Risk: size. About 60 moved methods and their call sites over four crates; mechanical, one commit per part.

## Pending runs
(filled in step 6)

## Open questions
None blocking. The split rule and P23's "no feature" are recorded above; the PR states both.
