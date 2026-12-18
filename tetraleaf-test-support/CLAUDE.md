# tetraleaf-test-support

Purpose: the scaffolding the tests of the tetraleaf crates share (Helmholtz CHA.4): `SplitMix64`,
`points::{cube, plummer}` (with `PLUMMER_TRUNCATION` and `in_unit_ball`, the direction draw) and
`relative_l2` on `&[f64]`. tetraleaf-validate re-exports the generator and the two point sets at their
old paths (`tetraleaf_validate::SplitMix64`, `tetraleaf_validate::points::{cube, plummer}`). The record:
`docs/helmholtz/tasks/group-h.md`; the crate's place: `docs/design/workspace-structure.md`.

## Rules
- No dependencies at all, not even dev-dependencies: every crate of the workspace may dev-depend on
  it, tetraleaf-math and the other crates below tetraleaf-validate included, without a cycle.
  tetraleaf-octree would name it by path (it declares its own dependencies; it has no copy today); the others through
  `[workspace.dependencies]`, as a dev-dependency (a library's own code never depends on it, but
  tetraleaf-validate, which re-exports it).
- Every value stays bit for bit: tests across the workspace hold fixed values drawn from this
  generator and these point sets, so never change a draw, the order of the draws, a float map or a
  formula. A different map or norm is a new item beside the old one, never an edit of it.
- An item comes here only where the copies it replaces give the same values bit for bit; a copy that
  differs stays where it is (the record lists them).
- Document every public item; `unsafe_code = "forbid"` (root `CLAUDE.md`).

## Checks
`cargo clippy -p tetraleaf-test-support --all-targets -- -D warnings` and
`cargo test -p tetraleaf-test-support` (no MPI); after a change, the tests of every crate that
dev-depends on it.
