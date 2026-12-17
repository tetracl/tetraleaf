# CH9.1a2b1 The volume grid

Started 2026-12-17 on `tbetcke/h-ch9-1a2b1`. Roadmap: "CH9.1a2b The new problems: the volume grid and Laplace's rows"
(the priority list after H9, item 6), split here into CH9.1a2b1 (this task, Helmholtz) and CH9.1a2b2 (Laplace's rows:
the Laplace harness, `tetraleaf-bench` and `tools/scaling/`), each with its own *Done when*. Proposal: §10 CH9.1 (its
other rows the roadmap's CH9.1d, whose harness this is); §2 constraints 1 and 9; §9.1 (the workloads and the measures);
the review findings M26 (2026-12-03, H2: "a regular volume grid with a constant density is in no workload") and M33
(2026-12-08, H5: the same grid under complex k at Im kD 5–10).

## Goal

A regular volume grid workload in the harness, so that the matrix's six `m26` and `m33` rows run, with their dry-run
seconds and the matrix's cut redone; no default and no other workload changes.

## Acceptance (the roadmap's *Done when*, verbatim)

"a regular volume grid workload (`grid:<n>`, n = m³ points at the cell centres of the root cube; M26, M33) in
`helmholtz_workloads` and the harness, W1–W4 unchanged point for point (the census spike's port check); the FMM within ε
on a small grid at real, imaginary and complex k with the constant density; the matrix's six `m26` and `m33` rows with
their dry-run seconds on Kathleen and locust and the matrix's cut redone with them."

## How the pass is read (before the runs)

- The small grid's check: the errors at every point (`samples = usize::MAX`) against the f64 direct sum, φ and ∇φ, each at
  most ε under `Case::defaults` at ε = 10⁻⁶ (as `check_fmm3d_measures`' cases), at real k (kD = 10), Yukawa (κD = 10,
  real charges) and complex k (kD = 10 + 5i), the constant density. A failure here is a finding for the report and the PR
  (M26/M33's question), not a reason to change the test's bound.
- The dry run passes as CH9.1a1's and CH9.1a2a's: every launch of ours exits 0 on both machines and each output parses
  (`ch9-1-tables.py dry`). FMM3D's failures are recorded as the row's, as there.
- Not a measurement of M26 or M33 themselves: those rows' accuracy is CH9.1d's (`cross` at T3); the dry run's errors are
  read only to see that they are finite.

## Read first

- `tetraleaf-validate/src/helmholtz_workloads.rs` (the workloads, `from_name`), `spikes/census/tests/ported_workloads.rs`
  (the port check), the matrix rows `m26-*`, `m33-*` (`tools/helmholtz/ch9-1-matrix.txt`).
- `docs/reviews/2026-12-03-H2.md` M26, `docs/reviews/2026-12-08-H5.md` M33; proposal §9.1.
- CH9.1a2a's record (the dry run's protocol and the cut).

## Changes

`tetraleaf-validate` and `tools/` only; no library crate, nothing of Laplace's.

- `helmholtz_workloads::Workload::Grid { m }`: m³ points at the cell centres ((i + ½)/m, (j + ½)/m, (k + ½)/m) of the root
  cube, x fastest, independent of kD (like W3 at a fixed N); `name` "grid (N = m³)"; `from_name("grid:<n>")` where n is a
  perfect cube m³ ≥ 1 (otherwise `None`, as a count of 0). The module table gains the row. No other variant's code moves.
- The examples take it through `Workload::from_name` (`--workload grid:<n>`); `ch9-1-runs.sh`'s `parse` names its problem
  `grid-n<n>-kd…` like `w3:<n>`; the matrix's six rows lose their `a2`; `ch9-1-tables.py`'s `estimate` for `grid:` rows
  stays the fallback for a machine without their dry run.
- Docs: the module docs, `tetraleaf-validate/CLAUDE.md` (a Feature line), the report
  `tetraleaf-validate/results/helmholtz-ch9-1a2b1.md`.
- Modelled transfer: none (no data path).

## Tests that prove it

- Unit tests in `helmholtz_workloads` (no MPI): `from_name("grid:1000000")` is `Grid { m: 100 }`, `grid:999`, `grid:0`
  and `grid:x` are `None`; `grid:27`'s points are the 27 cell centres in x-fastest order, each strictly inside the cube,
  distinct, spaced 1/3; the count is m³ and does not depend on kD.
- W1–W4 unchanged: `spikes/census`'s `tests/ported_workloads.rs` from `spikes/` (by hand, as the crate's CLAUDE.md says),
  and the existing tests of the crate (their checksums and counts).
- `check_grid` in `tests/helmholtz_accuracy.rs` (one rank, the existing MPI test; `grid:4096`, 16³ points, every point
  sampled): `Case::defaults` at ε = 10⁻⁶, the constant density, at kD = 10 (complex charges), κD = 10 (`--kd 0 --kim 10`,
  real charges) and kD = 10 + 5i: φ and ∇φ errors ≤ ε at every point; a few seconds at opt-level 1.
- On the M6 (correctness only): `helmholtz_fmm3d problem` and `compare` on `grid:32768` at kD = 30 with the constant
  density beside FMM3D's call, 2 ranks; `ch9-1-runs.sh` `DRY_RUN=1` over the six rows; `ch9-1-tables.py selftest`.

## Checks

`/verify`: `cargo fmt`; Clippy of `tetraleaf-validate` (also `rustfft`); its tests at opt-level 1 on the M6; rustdoc; the
census spike's port check from `spikes/`; `check.sbatch root strict` on Kathleen (the workspace checks); the tables'
selftest, `shellcheck`. No library crate changes: no MPI list beyond the crate's test.

## Machine runs

- Kathleen, one node (`singlenode`, slow nodes excluded): `run.sbatch` with the release build and
  `TIER="4 5" ROWS='^m(26|33)-' tools/helmholtz/ch9-1-runs.sh /scratch/scratch/ucahtbe/fmm/runs/ch9-1a2b1-dry dry`.
- locust, the same detached with `GATE=1`, after asking the other sessions (their gates cannot see this user's launches).
- Decides each row's seconds; not timed in CH9.1's sense.

## Constraints and risks

- Constraint 1: none of Laplace's paths. Constraint 9: FMM3D and its outputs outside the workspace.
- `helmholtz_workloads` is ported point for point from the census spike: the new variant is the harness's own (the
  census has none), and the port check covers the rest.
- A lattice can put points on box faces: at m = 100, 12.5/100 = 1/8, a face of level 3. The octree's half-open boxes take
  them; at m = 16 none falls on a face of levels up to 4, so the dry run's m = 100 is the run with face points.
- The cross rows' FMM3D reference at 10⁻¹² on 10⁶ lattice points: its memory is read from the dry run.

## What was done

- `Workload::Grid` as "Changes" says; its unit test, `check_grid` (14 s of the harness test at opt-level 1: 52 → 66 s),
  the census spike's port check (bit for bit), the M6 smoke beside FMM3D with the crosscheck (report §2); the matrix's six
  rows runnable (`needs` `-`), the tables' estimate kept as the fallback for grid rows without a dry run.
- The dry runs: Kathleen job 693489 (node-c11a-016) and locust (15:41–15:46, `GATE=1`), 48 launches each, none failed,
  every output of ours parsed with finite errors; the six rows 0.10 h (Kathleen) and 0.12 h (locust) of the matrix, against
  CH9.1a1's estimate of 1.45 h and 1.31 h.
- Report `tetraleaf-validate/results/helmholtz-ch9-1a2b1.md`.

## Deviations

- Kathleen's first `check.sbatch` (job 693490) failed on the full lustre quota (251 of 250 GiB); with the user's yes
  ("Delete merged trees (Recommended)") the 92 trees of merged branches under `src/` were deleted, and job 693508 reran it.
- `check_grid` takes about 14 s at opt-level 1, more than the plan's "a few seconds" (three FMMs on 4,096 points with every
  point's direct sum; a fourth on x86).
- `check_grid` also exercises the far field (the self-review): on x86 the defaults' near rules convert every V pair of the
  complex case at 16³ (CI's runner; dps31's AVX2: 3,096 V pairs at kD = 10, 384 at κD = 10, none at kD = 10 + 5i), so a case
  without V pairs runs again with the near rules off and must keep V pairs within ε; passed on the M6 and on dps31.

## Pending runs

None.

## Open questions

None.
