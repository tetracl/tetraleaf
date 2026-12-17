# CHA.21 Exec's test case selection by `tetraleaf_unoptimized`

Started 2026-12-17 on `tbetcke/h-cha-21`. Roadmap: "Added at the H7 gate (2026-12-16, the user: "Accept all
(Recommended)"; review 2026-12-16, T14), off the priority list. 20 `cfg!(debug_assertions)` case selections in seven
test files of `tetraleaf-exec` (`helmholtz_m2l.rs`, `helmholtz_common/m2l.rs`, `mpi_exec.rs`, `helmholtz_device.rs`, …)
against the crate rule (`tetraleaf-exec/CLAUDE.md`, "never `cfg!(debug_assertions)` for this"): CI's opt-level 1 keeps
debug assertions, so those cases run only in release runs by hand. *Done when:* each moved to
`cfg(tetraleaf_unoptimized)` or kept with its reason, CI's time per job stated before and after. *Needs:* CHA.16." An
HA task: no proposal §10 entry and no issue; its acceptance is the *Done when* with constraint 1.

## Goal

Every case that `tetraleaf-exec`'s tests leave out of unoptimised runs is chosen by the optimisation level
(`cfg(tetraleaf_unoptimized)`, CHA.16's build script), so that CI's opt-level-1 runs run it; what depends on debug
assertions themselves keeps `debug_assertions`, with its reason.

## Acceptance (the roadmap's *Done when*)

1. Each use moved to `cfg(tetraleaf_unoptimized)` or kept with its reason (the inventory below).
2. CI's time per job before (below) and after (the PR's run, "Pending runs").

## Read first

- `tetraleaf-exec/CLAUDE.md`, "Tests and MPI" (the cfg's rule; `DEBUG_PLANE_BUDGET`, `DEBUG_VECTORS_BUDGET`).
- Review 2026-12-16 (`docs/reviews/2026-12-16-H7.md` §2.7), T14.
- `docs/helmholtz/tasks/CHA.16.md`, `tetraleaf-exec/build.rs`, `tests/helmholtz_node.rs`' `runs_here`.
- `.github/workflows/run-tests.yml` (the jobs' `timeout-minutes`, `RUN_TIMEOUT`), `.github/scripts/run-mpi-tests.sh`.

## The inventory

`git grep debug_assertions tetraleaf-exec/tests` finds 21 lines in eight files, the same at the review's tree
(225bcd35): 18 `cfg!(debug_assertions)`, one `cfg!(not(debug_assertions))` and two `#[cfg(debug_assertions)]`
attributes. The review's "20 in seven files" counted the 19 `cfg!` selections in seven files (one off); the attributes
are the eighth file. Which runs each reaches: the five Helmholtz FMM executables run in CI at 2 and 4 ranks
(`run-tests-mpi`, opt-level 1), `helmholtz_m2l` also at 1 and 2 ranks with `rustfft` (`run-tests-rustfft`, opt-level
1); `mpi_exec` and the `helmholtz` operator tests at one rank in `run-tests` (opt-level 1) and `mpi_exec` at 2 and 4;
`helmholtz_device`'s device cases only with a device feature, in CI in release (`run-tests-kernels`).

| # | where | what it leaves out of debug builds | class | CI jobs that gain the case |
| --- | --- | --- | --- | --- |
| 1 | `helmholtz_common/checks.rs:57` (`check`) | 2 threads (4 kept) | (a) move | mpi 2, 4 (`helmholtz_fmm`, `helmholtz_yukawa`) |
| 2 | `helmholtz_common/m2l.rs:109` (`check_tables`) | Dense and Batched on every level of a deeper tree (finest level alone, RCR above) | (a) move | mpi 2, 4 (`helmholtz_m2l`, `helmholtz_yukawa`); rustfft |
| 3 | `helmholtz_common/m2l.rs:473` (`check_batched_term`) | Batched's term at 2 threads | (a) move | as 2 |
| 4 | `helmholtz_common/m2l.rs:507` (`check_batched_term`) | block widths (1, 2), (7, 1), (64, 1), (64, 2) | (a) move | as 2 |
| 5 | `helmholtz_common/m2l.rs:761` (`check_plane_wave`) | the pair path on every level with waves (finest alone) | (a) move | as 2 |
| 6 | `helmholtz_common/m2l.rs:1029` (`check_plane_wave_buffer`) | the unbounded buffer | (a) move | as 2 |
| 7 | `helmholtz_m2l.rs:416` (`check_resolving_degree`) | `check_time_rule_raised` on the cubes | (a) move | mpi 2, 4 (`helmholtz_m2l`); rustfft |
| 8 | `helmholtz_m2l.rs:455` (`check_time_rule_raised`) | the machine's costs; 2 threads at free RCR costs | (a) move | as 7 |
| 9 | `helmholtz_m2l.rs:553` (`check_m2l_override`) | two overrides' one-rank FMM (lines 678, 783; on P ranks) | (a) move | as 7 |
| 10 | `helmholtz_m2l.rs:1152` (`check_diagonal`) | 4 threads | (a) move | as 7 |
| 11 | `helmholtz_m2l.rs:1157` (`check_diagonal`) | chunk widths 2, 5, 7 | (a) move | as 7 |
| 12 | `helmholtz_m2l.rs:1522` (`check_phi_step`, feature `rustfft`) | 4 threads | (a) move | rustfft |
| 13 | `helmholtz_m2l.rs:2708` (`helmholtz_m2l`) | `check_plane_wave`'s bounds on scenario 0 | (a) move | as 7 |
| 14 | `helmholtz_fmm.rs:1796` (`helmholtz_fmm`) | the two scenarios with `debug: false` (ε = 10⁻⁶) in `check` and `check_leaf_kernel` | (a) move | mpi 2, 4 (`helmholtz_fmm`) |
| 15 | `helmholtz/plane_wave.rs:1343` (`the_pair_body_is_the_pair_translation`) | every offset on levels 2 and 3 (every fourth) | (a) move | run-tests (the `helmholtz` operator tests) |
| 16 | `helmholtz_device.rs:1370` (`release`) | the device's larger cases | (a) move | none: CI runs the device cases in release only (`run-tests-kernels`); without a device feature the loop has no backend |
| 17 | `mpi_exec.rs:1954` (`DEBUG_PLANE_BUDGET`) | plane-wave scenarios whose evaluation exceeds 0.5 s | (a) move | run-tests, mpi 2, 4, where an evaluation at opt-level 1 exceeds 0.5 s (none at 2 and 4 ranks in main's logs) |
| 18 | `mpi_exec.rs:2457` (`DEBUG_VECTORS_BUDGET`) | several-vector scenarios whose evaluation exceeds 0.5 s | (a) move | as 17 |
| 19 | `mpi_exec.rs:2559` (`release`, `check_vectors`) | eight vectors, the blocking path, `Batched` with three | (a) move | run-tests, mpi 2, 4 (`mpi_exec`) |
| 20, 21 | `operator/panics.rs:38, 47` (`#[cfg(debug_assertions)]`) | two `should_panic` tests | (b) keep | — |

(b), the reason: the two tests expect the panic of `driver::debug_check_octant`'s `debug_assert!` ("is not the parent
of"), which exists only where debug assertions are on; at opt-level 1 they are, so CI runs them already, and in release
the assertion and so the panic are gone. That is a dependence on debug assertions, not a case selection.

## Changes

- `tetraleaf-exec/tests/`: each (a) above reads `cfg!(tetraleaf_unoptimized)` (one `const UNOPTIMIZED` per executable
  or module, as `helmholtz_node.rs`), its comment and module docs saying "opt-level 0" / "optimised builds" where they
  say "debug" / "release builds"; `Scenario::debug`'s doc likewise. The budgets keep their names
  (`DEBUG_PLANE_BUDGET`, `DEBUG_VECTORS_BUDGET`; the CLAUDE.md names them), their docs saying opt-level 0.
- `tetraleaf-exec/CLAUDE.md`: "Tests and MPI" (the budgets at opt-level 0) if a rule or figure changes.
- No library code, no Laplace code path: tests only (constraint 1 holds; `mpi_exec`'s Laplace checks gain cases, none
  changes).

## Tests that prove it

- At opt-level 1 (CI's profile) every moved case runs and passes: the affected executables at 1, 2 and 4 ranks
  (`run-mpi-tests.sh`), the `helmholtz` operator tests at one rank, the workspace's tests.
- At opt-level 0 the same cases as before are left out: each changed executable's one-rank run at opt-level 0, its
  time against `tetraleaf-exec/CLAUDE.md`'s figures (unchanged expected).
- In release nothing changes (`tetraleaf_unoptimized` and `debug_assertions` both unset).

## Checks

`/verify`'s set: `cargo fmt --all -- --check`; `cargo clippy --workspace --all-targets -- -D warnings` (and at
opt-level 1, so that both branches of the cfg type-check); `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps`; at
opt-level 1 `cargo test --workspace`; the MPI list at 2 and 4 ranks (`RUN_TIMEOUT=900`); with `rustfft`
`helmholtz_m2l` at opt-level 1 (case 12); `helmholtz_device.rs` changes, so `cargo clippy -p tetraleaf-exec
--all-targets --features cpu,metal -- -D warnings` and `cargo check -p tetraleaf-exec --features cuda`.

## Machine runs

None. The M6's runs are tests' durations, correctness runs (no benchmark).

## CI's time per job before

From the last two successful runs of `run-tests.yml` on `main` (job wall time; the run step and the executables'
times from the logs):

| job (timeout) | 50069504705 (e6234b2e, #398) | 50059970787 (2778dfe0, #397) |
| --- | ---: | ---: |
| `run-tests` (45 min) | 10 m 33 s (unit tests 9 m 23 s) | 10 m 44 s (9 m 31 s) |
| `run-tests-mpi (2 ranks)` (60; run step 25) | 10 m 05 s (run 7 m 07 s) | 12 m 01 s (8 m 29 s) |
| `run-tests-mpi (4 ranks)` (60; run step 25) | 9 m 11 s (run 6 m 53 s) | 15 m 50 s (12 m 12 s) |
| `run-tests-rustfft` (45; run step 25) | 5 m 23 s (run 3 m 36 s) | 8 m 08 s (6 m 03 s) |
| `run-tests-kernels (CPU runtime)` (40) | 21 m 26 s | 22 m 13 s |
| `run-tests-simd` x86_64 / arm64 (10) | 4 m 46 s / 2 m 43 s | 6 m 18 s / 1 m 51 s |
| `run-licence-check`, `changes` | 22 s, 5 s | 24 s, 8 s |

The affected executables in the MPI jobs (s; run 50069504705 / 50059970787): at 2 ranks `mpi_exec` 28.1 / 34.4,
`helmholtz_fmm` 67.3 / 80.4, `helmholtz_m2l` 150.1 / 180.9, `helmholtz_yukawa` 121.0 / 141.6; at 4 ranks 24.5 / 42.9,
66.2 / 116.6, 151.4 / 274.6, 108.5 / 190.2; `run-tests-rustfft`'s `helmholtz_m2l` at 1 and 2 ranks 105.6 and 110.4 /
179.8 and 182.8. Neither run's MPI logs name a scenario `mpi_exec` left to the release runs.

The limits that bind: `RUN_TIMEOUT` 900 s per launch (two thirds: 600 s), the MPI run steps' 25 minutes (two thirds:
16.7), `run-tests`' 45 minutes (30). If the M6's opt-level-1 runs put a job past two thirds of its limit, scaled by the
CI/M6 ratio of the baseline, the move stops there and asks.

## Constraints and risks

- Constraint 1: no Laplace code changes; `mpi_exec` (Laplace) gains checks at opt-level 1, none changes.
- The opt-level-1 runs get longer: CI, Kathleen's `check.sbatch` and `mpi.sbatch` (opt-level 1 since CHA.18, CHA.20) and
  `/verify`'s `cargo test --workspace`. The M6 is shared with another task's checks: times are noisy; the record names
  the load.

## Pending runs

None. The PR's CI run (#402, run 50107291767, all jobs green, SIMD skipped), each job's time after:

| job | job time | run step |
| --- | --- | --- |
| run-tests | 13m23 | 12m09 (unit tests) |
| run-tests-mpi (2 ranks) | 11m33 | 8m23 |
| run-tests-mpi (4 ranks) | 19m54 | 16m38 (limit 25) |
| run-tests-rustfft | 7m22 | 5m26 |
| run-tests-kernels | 11m44 | – |

Per executable at 4 ranks, the PR's run against `main`'s 50104369691 (s): `helmholtz_yukawa` 353.8 / 158.4, `helmholtz_m2l`
340.8 / 225.7, `helmholtz_fmm` 136.1 / 96.4; and the unchanged ones, the runner's own speed, `helmholtz_near` 56.7 / 47.0,
`helmholtz_node` 27.8 / 21.9, `mpi_exec` 53.7 / 35.6, `invariance` 16.8 / 12.7 (1.2–1.5× on this runner). Net of the
runner, `helmholtz_yukawa` about 1.7×, `helmholtz_m2l` 1.15×, `helmholtz_fmm` 1.08×: about 2.5 min more per 4-rank step on
a normal runner, but this slow runner's step came to 16m38 of its 25 min, two thirds (question 1).

## Open questions

1. `run-tests-mpi`'s step "Run at N ranks" took 16m38 of its 25-minute `timeout-minutes` at 4 ranks on #402's run (a slow
   runner, 1.2–1.5× on unchanged executables; `helmholtz_yukawa` now 354 s there). Raise the step's limit to 35 min, the
   job's 60 unchanged (recommended), or keep 25 and watch. Signed off 2026-12-17: "Raise to 35 min (Recommended)"; raised on #402.

## Done (2026-12-17)

- **Moved** (cases 1–19 of the inventory): every case selection of `tetraleaf-exec`'s tests reads
  `cfg!(tetraleaf_unoptimized)`; their comments and module docs say "opt-level 0" and "optimised builds" for "debug"
  and "release". `helmholtz_fmm`'s left-out scenarios are now named "left to the optimised runs (this build is
  opt-level 0)"; `mpi_exec`'s budgets keep their names and their messages say opt-level 0. `helmholtz_device`'s
  `release` keeps its name, its docs saying that it means every optimised build.
- **Kept** (cases 20, 21): `tests/operator/panics.rs`' two `#[cfg(debug_assertions)]` tests, with their reason in the
  module docs (the panic is the library's `debug_assert!`).
- `tetraleaf-exec/CLAUDE.md`, "Tests and MPI": the budgets at opt-level 0; the cfg's rule for every test, and where
  `debug_assertions` stays.

### What the opt-level-1 runs gain

On the M6 (one rank, `cargo test --workspace` at opt-level 1, and `run-mpi-tests.sh`): `helmholtz_fmm` runs its two
ε = 10⁻⁶ scenarios (1–6 s with their checks); `mpi_exec`'s vectors check 10 evaluations of eight vectors and 64 of
three under `Batched` (0 and 16 on `main`), and its blocking path; the `helmholtz` operator test
`the_pair_body_is_the_pair_translation` every offset (1.2 → 2.5 s). Neither budget of `mpi_exec` skipped a scenario at
opt-level 1 on `main` (here or in CI's logs), so cases 17 and 18 add no run there now; they keep a slow runner from
dropping one.

### The opt-level-1 times (the M6, shared with another task's checks: load 7–27)

Wall times of `run-mpi-tests.sh` launches (s). The first pair at 1, 2 and 4 ranks; the A/B, alternating main's binaries
(built at e6234b2e, opt-level 1) and the branch's at 2 ranks, two rounds; the verification run at 2 and 4.

| executable | `main` 1 / 2 / 4 | branch 1 / 2 / 4 | A/B at 2: `main` | A/B at 2: branch | verification 2 / 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| `mpi_exec` | 25.8 / 37.6 / 32.9 | 28.0 / 47.9 / 20.2 | 19.9, 33.8 | 18.9, 18.2 | 18.1 / 15.9 |
| `helmholtz_fmm` | 45.4 / 49.8 / 30.6 | 45.9 / 112.8 / 69.6 | 42.1, 38.9 | 34.7, 33.3 | 38.0 / 30.3 |
| `helmholtz_m2l` | 83.8 / 103.7 / 122.9 | 92.7 / 94.2 / 95.1 | 82.0, 78.7 | 85.9, 81.7 | 91.9 / 85.9 |
| `helmholtz_yukawa` | 83.4 / 85.9 / 80.2 | 102.6 / 103.6 / 93.0 | 68.5, 61.0 | 175.9 (load 25), 91.1 | 107.3 / 92.3 |

The load moves single launches by up to 2× (`helmholtz_fmm` at 2 ranks: 49.8 and 112.8 s in the first pair, 33–42 s
in the A/B). Read on the A/B: `mpi_exec`, `helmholtz_fmm` and `helmholtz_m2l` within the noise (at most a few
percent); `helmholtz_yukawa` about +20–30 s a launch (+25–45 %), its Dense and Batched tables on every level of the
deeper Yukawa trees (case 2), its widths and threads (cases 1, 3, 4).

**The estimate for CI** (its runner 1.5–2× the M6 on these executables): `helmholtz_yukawa` +30–60 s per launch, the
others under +10 s, so each `run-tests-mpi` run step +0.5–1.5 min (6.9–12.2 min on `main`, two thirds of its 25 are
16.7), `helmholtz_yukawa` at most about 250 s against `RUN_TIMEOUT`'s 900; `run-tests` a few seconds (`mpi_exec`
and the operator test at one rank); `run-tests-rustfft` within its noise (`helmholtz_m2l` with case 12's 4 threads).
No job near two thirds of a limit, so nothing stopped for a question. Kathleen's `check.sbatch` and `mpi.sbatch` (opt-
level 1) gain the same cases; not run here.

### The opt-level-0 times (the debug-time check)

One rank, the default target directory, the M6 at load 2–10: `mpi_exec` 177.6 s, the `helmholtz` operator tests
180.0 s, `operator` 12.7 s, `helmholtz_device` 0.1 s (no device feature), `helmholtz_fmm` 621.1 s,
`helmholtz_yukawa` 966.6 s, `helmholtz_m2l` 1,125.7 s. At opt-level 0 `tetraleaf_unoptimized` and `debug_assertions` are
set alike, so these runs select the cases `main` does by construction (the outputs name those left out: `mpi_exec`'s four
scenarios over each budget, `helmholtz_fmm`'s two ε = 10⁻⁶ scenarios): the change moves no opt-level-0 time. All
are above the crate's minute, as recorded for the Helmholtz executables before (`tetraleaf-exec/CLAUDE.md`, "Keep the
debug-mode test run under a minute"); `mpi_exec`'s 177.6 s at load 2–4 is near the 160 s the workflow's comment gives
for 2026-10-31.

### Checks run

| command | where | result |
| --- | --- | --- |
| `cargo fmt --all -- --check` | M6 | passed |
| `cargo clippy --workspace --all-targets -- -D warnings` | M6 | passed |
| `cargo clippy -p tetraleaf-exec --all-targets --features cpu,metal -- -D warnings`; `cargo check -p tetraleaf-exec --features cuda` | M6 | passed |
| `cargo clippy -p tetraleaf-exec --all-targets --features rustfft -- -D warnings` | M6 | passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` | M6 | passed |
| `RUST_MIN_STACK=8388608 cargo test --workspace` at opt-level 1 (`target/opt1`) | M6 | passed (554 s; `helmholtz_fmm` 44.2 s, `helmholtz_m2l` 87.7, `helmholtz_near` 13.8, `helmholtz_yukawa` 115.1, `helmholtz_node` 8.5, `mpi_exec` 21.2) |
| `run-mpi-tests.sh` the whole list at 2 and 4 ranks, opt-level 1, `RUN_TIMEOUT=900` | M6 | passed (all 36 launches) |
| `run-mpi-tests.sh` `helmholtz_m2l` with `rustfft` at 1 and 2 ranks, opt-level 1 | M6 | passed (75.9 and 75.3 s, load 3–5; the φ step's checks ran) |
| the opt-level-0 one-rank runs above | M6 | passed |
| CI | the PR | pending |

### Deviations

- **The count**: 21 lines, not 20 (inventory); none was dropped.
- **The CI estimate rests on the M6** under another task's load; CI's own times come from the PR's run ("Pending
  runs").
- `.claude/skills/verify/SKILL.md` ("Debug test time": "the tests' `cfg!(debug_assertions)` budgets are set there") and
  the root `CLAUDE.md` ("Checks": "its `cfg!(debug_assertions)` time budgets") still name `debug_assertions` for
  exec's budgets; outside this task's crates, left to the main session.
