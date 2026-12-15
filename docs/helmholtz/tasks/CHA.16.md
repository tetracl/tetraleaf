# CHA.16 `helmholtz_node`'s debug time

Started 2026-12-15 on `tbetcke/h-cha-16`, the user's `/next-task CHA.16`. Roadmap: "Added at CH8.0c2b: the executable's
one-rank debug run (opt-level 0) took 42.4 s at CH8.0b, 70.4 s at CH8.0c1, 94.7 s at CH8.0c2a and 126.2 s at CH8.0c2b
(the M6, load 3–4), and 193.8 s at CH8.0c3 (load 17–21: a Rotation case, the private rebuild), each task adding a run
per diagonal case, above tetraleaf-exec's minute (8 s at opt-level 1 in CI). *Done when:* the debug run under a minute on
the M6 with every check kept (a smaller diagonal scenario, shared runs between the checks, or the larger cases behind
the debug budgets of `tests/mpi_exec.rs`), the checks' coverage named before and after. *Needs:* none." An HA task: no
proposal §10 entry and no issue; its acceptance is the *Done when* with constraint 1.

## Goal

`tetraleaf-exec/tests/helmholtz_node.rs`'s one-rank debug run (opt-level 0 on the M6: a local `cargo test` and
`/verify`'s debug-time check; `/verify`'s tests run at opt-level 1) under a minute, every check still run by the
opt-level-1 runs (CI, Kathleen, `/verify`).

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
  opt-level-1 runs, each named in the output (`runs_here`), and the end line says how many:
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

## Done (2026-12-15)

- **After**: the one-rank opt-level-0 run on the M6 takes **41.1 s** at load 5–6 (65.5 s at load 25, another lane
  building), against 141.5 s on `main` at load 2. Its output names the five cases left out.
- **At opt-level 1** (`run-mpi-tests.sh` on the M6): every case runs ("0 cases left to the opt-level-1 runs") at 1, 2
  and 4 ranks, in 8.5, 7.4 and 6.1 s.

### Coverage before and after

| check | opt-level 0 before | opt-level 0 after | opt-level 1 (CI at 2 and 4 ranks, Kathleen's list, by hand) |
| --- | --- | --- | --- |
| the matrix cases (Dense, Classes, Batched; f32; 2 threads; Rotation; Auto; the waves; Yukawa ×2) | run | run | run |
| the library's defaults on the diagonal scenario (the form, signatures per node, the parallel fill, `check_rcr`) | run | run | run |
| the diagonal form by the direct build, and `check_fill_store` | run | left out, named | run |
| the diagonal form in f32 | run | left out, named | run |
| the diagonal form at two threads | run | left out, named | run |
| `check_assigned` | run | left out, named | run |
| `check_signature_budget` | run | left out, named | run |
| `check_private_rebuild`, `check_diagonal_wiring`, `check_budget`, `check_default`, `check_disagreement` | run | run | run |

### Checks run

| command | where | result |
| --- | --- | --- |
| `cargo fmt --all -- --check`; `cargo clippy -p tetraleaf-exec --all-targets -- -D warnings` at opt-level 0 and 1 | M6 | passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps -p tetraleaf-exec`; `cargo test -p tetraleaf-exec --lib` | M6 | passed |
| `cargo test -p tetraleaf-exec --test helmholtz_node` (opt-level 0, one rank) | M6 | passed, 41.1 s |
| `run-mpi-tests.sh` (opt-level 1) `helmholtz_node` at 1, 2 and 4 ranks | M6 | passed |
| the workspace's checks | CI | on the PR |

### Deviations

- **The optimisation level, not a time, decides.** The *Done when* offered `mpi_exec`'s debug budgets. Those are
  `cfg!(debug_assertions)` plus a time, which CI's opt-level 1 also meets, and `helmholtz_node` has no release run to
  leave the cases to. The build script's cfg keeps every case in CI and on Kathleen.
- **A build script in tetraleaf-exec**: new, with no dependency, and no library code reads its cfg.
- **The margin**: the run is 41.1 s at load 5–6 and 65.5 s at load 25, so the minute holds on a quiet M6 but not with
  another lane building.

### Self-review

By a subagent; nothing blocking. It built a test crate with this `build.rs` on cargo 1.99.0 in one target directory:
the cfg is set at opt-level 0 and not at opt-level 1 (with or without `line-tables-only`) or in release, with no stale
output when switching. CI, Kathleen and `/verify`'s tests build at opt-level 1, so every case runs there. Taken: the
Goal's wording (the opt-level-0 run is a local `cargo test` and `/verify`'s debug-time check), the note in `/verify`'s
debug-time item and the root CLAUDE.md, the CLAUDE.md rule as its own bullet, the module docs' list, the record's name
of `runs_here`, and the margin with its load.
