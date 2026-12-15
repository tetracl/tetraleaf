# CHA.16 `helmholtz_node`'s debug time

Started 2026-12-15 on `tbetcke/h-cha-16`, the user's `/next-task CHA.16`. Roadmap: "Added at CH8.0c2b: the executable's
one-rank debug run (opt-level 0) took 42.4 s at CH8.0b, 70.4 s at CH8.0c1, 94.7 s at CH8.0c2a and 126.2 s at CH8.0c2b
(the M6, load 3–4), and 193.8 s at CH8.0c3 (load 17–21: a Rotation case, the private rebuild), each task adding a run
per diagonal case, above tetraleaf-exec's minute (8 s at opt-level 1 in CI). *Done when:* the debug run under a minute on
the M6 with every check kept (a smaller diagonal scenario, shared runs between the checks, or the larger cases behind
the debug budgets of `tests/mpi_exec.rs`), the checks' coverage named before and after. *Needs:* none." An HA task: no
proposal §10 entry and no issue; its acceptance is the *Done when* with constraint 1.

## Goal

`tetraleaf-exec/tests/helmholtz_node.rs`'s one-rank debug run (opt-level 0, `cargo test --workspace` on the M6) under a
minute, every check still run by CI's and Kathleen's opt-level-1 runs.

## Acceptance (the roadmap's *Done when*)

1. The debug run under a minute on the M6 (opt-level 0, one rank).
2. Every check kept.
3. The coverage named before and after.

## Read first

- `tetraleaf-exec/tests/helmholtz_node.rs` (the cases, `check_case`'s runs), `tests/mpi_exec.rs`' `DEBUG_PLANE_BUDGET`.
- `.github/workflows/run-tests.yml` (the MPI jobs at `CARGO_PROFILE_DEV_OPT_LEVEL=1`), `tools/kathleen/jobs/mpi.sbatch`
  and `check.sbatch` (opt-level 1 since CHA.18 and CHA.20).

## The measurement (before)

On `main` (418dc572), the M6 at load about 2, one rank, opt-level 0: **141.5 s**. Per part (timestamps of the output;
a run's build and evaluation by a temporary print, not committed):

| part | s | runs × s per run |
| --- | ---: | --- |
| the matrix cases (Dense, Classes, Batched, f32, 2 threads, Rotation, Auto, the waves, Yukawa ×2) | 26 | 2 each, 0.5–2.5 |
| the diagonal form, direct | 20.5 | 4 × 4.8–5.3 |
| `check_fill_store` (direct) | 8 | 3 |
| the diagonal form, f32 | 35 | 4 × 10–15 (RCR's translations in f32 unoptimised) |
| the diagonal form, 2 threads | 11.6 | 4 × 2.9 |
| the library's defaults (diagonal) | 9 | 4 × 1.7 |
| `check_assigned` | 10.3 | 2 × 5 |
| `check_diagonal_wiring`, `check_signature_budget` | 13.5 | 3 × 2.8–5.3 for the budget |
| `check_budget`, `check_default`, `check_disagreement`, `check_private_rebuild` | 8 | |

At one rank `check_one_rank` returns at once. The time is the tables' builds and RCR's translations of the diagonal
scenario (a sample: `tetraleaf_ref::helmholtz::diagonal`'s double-double transfer functions in the direct build, RCR's
`translate` in f32), not its points: a smaller point count would not shorten it, and a smaller wavenumber or tolerance
would move the levels the cases need (two with the form, so that a window holds levels at offsets).

## Changes

- **A build script for tetraleaf-exec** (`tetraleaf-exec/build.rs`, new): it declares `cfg(tetraleaf_unoptimized)` and
  sets it where cargo's `OPT_LEVEL` is 0. No library code reads it; it gates tests only.
- **`helmholtz_node.rs`**: under `tetraleaf_unoptimized` the cases whose runs take seconds unoptimised are left to the
  opt-level-1 runs, each named in the output (`UNOPTIMIZED_SKIPPED`), and the end line says how many:
  - the diagonal form by the direct build and `check_fill_store`;
  - the diagonal form in f32 and at two threads;
  - `check_assigned`;
  - `check_signature_budget`.

  The matrix cases, the library's defaults on the diagonal scenario (the form on one level, with its signatures per node
  and the parallel fill), `check_private_rebuild`, `check_diagonal_wiring`, `check_budget`, `check_default` and
  `check_disagreement` keep running at opt-level 0.
- **Why not a time budget as `mpi_exec`'s**: its budget is `cfg!(debug_assertions)` and a time, which CI's opt-level 1
  also meets (the debug assertions stay on there), and `helmholtz_node` has no release run to leave the cases to. A
  case skipped there would run nowhere. The optimisation level decides here, at build time, so CI and Kathleen (opt-level
  1) run every case as before.
- The module docs, tetraleaf-exec's CLAUDE.md ("Tests and MPI": the cfg and where it may be used).
- Laplace: no code changes; the build script sets a cfg that only this test reads.

## Tests that prove it

- The opt-level-0 run at one rank on the M6: under 60 s; its output names every case left out.
- The opt-level-1 runs (`run-mpi-tests.sh` at 1, 2 and 4 ranks on the M6; CI's at 2 and 4): every case runs, the
  output names none left out, and the checks pass as before.
- A check that the cfg is set where it should be: the opt-level-0 run prints "opt-level 0" and the list; the opt-level-1
  run prints neither.

## Checks

`cargo fmt`; `cargo clippy -p tetraleaf-exec --all-targets -- -D warnings` (opt-level 0 and 1, so that both branches of
the cfg build); the opt-level-0 and opt-level-1 runs above; CI.

## Machine runs

None (the M6's run is a test's duration, the *Done when*'s own measure, not a timing).

## Constraints and risks

- Constraint 1: no Laplace code changes.
- The minute is on the M6 at its load. The three lanes share it, so the record names the load.
- A build script reruns when its inputs change; `OPT_LEVEL` is part of the profile, so each opt level builds its own.

## Pending runs

None.

## Open questions

None.
