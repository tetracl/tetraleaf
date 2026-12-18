# CHA.7a1 The Helmholtz cost models and V rule out of `helmholtz/fmm.rs`

Started 2026-12-08 on `tbetcke/h-cha-7a1`. Roadmap: "CHA.7a1 The Helmholtz cost models and V rule out of
`helmholtz/fmm.rs`. Review 2026-12-03, C12. `helmholtz/costs.rs` (the near rules' cost structs, constants
and crossovers) and `helmholtz/near.rs` (`leaf_v_shapes`, `PlanBuffers`, `v_rule`, `v_group`) as pure
moves; the public paths kept by re-export. *Done when:* moves only (each moved item's body unchanged,
checked by script); every Helmholtz output bit for bit (CI's MPI list at 2 and 4 ranks, `invariance`);
Laplace's files untouched; the public API the same (`cargo doc`, the re-exports). *Needs:* –."
Proposal: none (section HA: the roadmap's *Done when* with constraint 1 of §2). Review 2026-12-03, C12
(and 2026-12-06, C12: "not done"; 2026-12-08, C12).

CHA.7a split on 2026-12-08 into CHA.7a1 (these moves, the H2 gate's "first … as pure moves") and CHA.7a2
(the named steps of `build`): together more than one reviewable PR (about 1,100 lines moved, then about
2,000 changed). Signed off at this plan, 2026-12-08, for CHA.7a2: the steps go to `helmholtz/fmm/build.rs`,
not `pipeline.rs` (the user: "helmholtz/fmm/build.rs (Recommended)"); the merge of `agree`, `Calls` and
`delegate!` with Laplace's moves to CHA.7 (the user: "Defer the merge to CHA.7 (Recommended)").

## Goal
Take the near rules' cost models and the V rule's counting out of `helmholtz/fmm.rs` (3,472 lines) into
two private sibling modules, without changing a statement, so that CHA.7a2 restructures a file that
holds only the builder, its build and the facade.

## Acceptance (roadmap *Done when*, verbatim)
Moves only (each moved item's body unchanged, checked by script); every Helmholtz output bit for bit
(CI's MPI list at 2 and 4 ranks, `invariance`); Laplace's files untouched; the public API the same
(`cargo doc`, the re-exports). With constraint 1 (the HA preamble): no behaviour or default changes.

## Read first
- `docs/reviews/2026-12-03-H2.md` C12, checked against the tree at a158ea44: the region is
  `helmholtz/fmm.rs:2288-2838` (the review's 2256–2800 has moved by about 30 lines): `VCosts` and its two
  constants, `WxCosts` and its two, `wx_costs`, `wx_crossovers`, `V_P2P_POTENTIAL_SHARE`, `v_costs`,
  Yukawa's four constants, `v_costs_for`, `wx_costs_for`, `v_crossover`, `v_after_plan_crossover`
  (2288–2509); `leaf_v_shapes` (2511–2639); `raised_crossover`, `yukawa_raised_crossover`,
  `per_box_crossover` (2641–2695); `PlanBuffers`, `v_rule`, `v_group` (2697–2838).
- `helmholtz/mod.rs`'s `pub use fmm::{…}`: every public item of the region is re-exported from
  `helmholtz`, and `helmholtz::fmm` is a public module, so both paths stay.

## Changes
`tetraleaf-exec/src/helmholtz/` only:
- `costs.rs` (new, private `mod costs`): the public cost structs, constants and crossover functions above,
  and the private `per_box_crossover`; module docs naming CH4.0d2, CH4.0d3, CH4.3b2b, CH4.3b2d,
  CH2.1d3c1, CH2.1d3c2.
- `near.rs` (new, private `mod near`): `leaf_v_shapes`, `PlanBuffers`, `v_rule`, `v_group`, at
  `pub(super)` visibility (private before; the fields of `PlanBuffers` alike).
- `fmm.rs`: the region removed; `pub use super::costs::{…}` for the public items (so
  `tetraleaf_exec::helmholtz::fmm::VCosts` and every other path still resolve) and `use super::near::{…}`.
  `LeafVShape` and `VLevelM2l` stay in `fmm.rs` with the builder's other setting types.
- `mod.rs`: the two `mod` lines; its `pub use fmm::{…}` unchanged.
- Intra-doc links in the moved docs that resolved in `fmm.rs`'s scope get a path where the new scope
  needs one (documentation only).
- `tetraleaf-exec/CLAUDE.md`'s map: the two modules.
No public API, conventions, dependency, default or Laplace file changes; `pipeline.rs`, `fmm.rs` (the
crate's), `driver.rs`, `operator*` untouched.

## Tests that prove it
No new test: moves change no value. The proof:
- `tools/helmholtz/tasks/cha-7a1-check.py`: every item removed from `helmholtz/fmm.rs` appears in `costs.rs` or
  `near.rs` with the same text but for its visibility keyword and doc links, and nothing else is added to
  either (CHA.8a's script, `cha-8a-check.py`, as the pattern).
- The four Helmholtz MPI executables and `invariance` at 2 and 4 ranks (`run-mpi-tests.sh`): they hold
  the builds against the direct sum, the one-rank FMM bit for bit, 2 threads bit for bit.
- `cargo test -p tetraleaf-exec` (the unit tests of the cost functions in `tests/helmholtz/`, through the
  public paths).

## Checks
`/verify` (fmt, Clippy default and workspace all targets, `cargo test` and `--workspace` at opt-level 1,
docs `-D warnings`, the MPI list at 2 and 4 ranks, Laplace protection: no Laplace file in the diff);
`cargo clippy -p tetraleaf-exec --features rustfft --all-targets`; the script above.

## Machine runs
None: no value or path changes (Kathleen's checksums are CHA.7a2's, where statements move between
functions).

## Constraints and risks
Constraint 1: no Laplace file changes. Constraint 2: nothing to change it (same statements). Risk: a
doc link resolving to another item after the move; `cargo doc -D warnings` catches broken ones, the
script compares the link targets.

## Pending runs
None.

## Open questions
None.

## Results
- Moves: `tools/helmholtz/tasks/cha-7a1-check.py <a158ea44's fmm.rs> tetraleaf-exec/src/helmholtz/{fmm,costs,near}.rs`:
  "551 lines moved, 279 + 273 in costs.rs and near.rs (normalised), 9 lines added to fmm.rs", ok. Eight link
  definitions, each `super::X` for `[`X`]`. The three crossovers of the second run
  (`raised_crossover`, `yukawa_raised_crossover`, `per_box_crossover`) now follow `v_after_plan_crossover`
  in `costs.rs`; on `main` they stood between `leaf_v_shapes` and `PlanBuffers`.
- Public API: rustdoc's item lists of `helmholtz::fmm` (39) and `helmholtz` the same as `main`'s; the one new
  directory, `helmholtz/costs/`, holds rustdoc's redirect pages to `helmholtz::fmm`'s items.
- Self-review (a subagent on the plan, the roadmap line, §2 and the branch): nothing blocking; it found three
  holes in the check script (an added indented line, a further `pub use`, its docstring's "in order"), closed
  in 8974f8bf and each shown to fail now.
- Checks: in the progress entry.
