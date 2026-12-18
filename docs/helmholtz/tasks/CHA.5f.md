# CHA.5f `Plan`'s near-rule forms folded

Started 2026-12-16 on `tbetcke/h-cha-5f`. Roadmap: "CHA.5f `Plan`'s near-rule forms folded. Split from CHA.5 on
2026-12-15 (review 2026-11-19, P6). *Done when:* `Plan`'s `with_near_rule` and `from_key_types_with_near_rule` folded
into the `with_rules` forms (`tetraleaf-plan`'s interface; constraint 1: Laplace's outputs bit for bit, D9 on locust and
Kathleen). *Needs:* CHA.5e. *Machines:* locust, Kathleen. *Sign-off:* the user, 2026-12-15: "Include, last, with D9
(Recommended)"." Proposal: none (HA); §2 constraint 1.

## Goal
`Plan` keeps five constructors, not seven: the two near-rule forms go, and their callers pass the rule in `PlanRules`.

## Acceptance (the roadmap's *Done when*, with constraint 1)
- `Plan::with_near_rule` and `Plan::from_key_types_with_near_rule` removed; every caller uses `Plan::with_rules` or
  `Plan::from_key_types_with_rules` with `PlanRules { near: Some(&rule), ..PlanRules::default() }`.
- Laplace's outputs bit for bit.
- Laplace within D9 on locust and Kathleen.

## Read first
- Review 2026-11-19, P6 (`docs/reviews/2026-11-19-H1.md`): "`Plan` has seven constructors. `with_near_rule` and
  `from_key_types_with_near_rule` have one use each in `src`, and the `with_rules` forms subsume them." Checked against
  the tree on 2026-12-16: still true. `src` has one caller of each (`tetraleaf-exec/src/fmm.rs`' `near_plan`, Laplace's
  near rule; `tetraleaf-plan/src/near_tests.rs`' `plan_with`), and `tests/mpi_regressions.rs` six of `with_near_rule`.
- `tetraleaf-plan/src/plan.rs` (`PlanRules`, the seven constructors): each removed form is a one-line call of its
  `with_rules` form with `PlanRules { near: Some(rule), ..PlanRules::default() }`.

## Changes
- `tetraleaf-plan`:
  - `src/plan.rs`: the two forms and their docs removed; the module docs' link names `with_rules`.
  - `src/lib.rs`, `src/near.rs`: doc links to `Plan::with_rules`.
  - `src/near_tests.rs`' `plan_with`, `tests/mpi_regressions.rs`' six calls: the `with_rules` forms.
  - `CLAUDE.md`: the near rule's row and `mpi_regressions`' row name the `with_rules` forms.
- `tetraleaf-exec/src/fmm.rs`: `near_plan` calls `Plan::with_rules(octree, &PlanRules { near: Some(&rule), ..default })`,
  the exact body of the removed form; the module docs' and `near_plan`'s docs name it.
- Docs: `docs/design/optimisation.md` (§8a's line) names the `with_rules` forms, with the old names until CHA.5f; the
  records keep the old names, `docs/design/workspace-structure.md`'s Phase 6 T12 lines among them (what was built).
- No new public item (no `PlanRules` shorthand), no convention, no dependency.

## Tests that prove it
- The near rule's tests, unchanged in what they check, now through the `with_rules` forms: `near_tests.rs`' 7 tests,
  `empty_tests.rs`, and `mpi_regressions`' `check_near_rule` and `check_near_v_rule` at 1, 2 and 4 ranks (the plans of
  the rule against the brute-force oracle, the one-rank plan bit for bit).
- Laplace's bits: the removed form was the call now written at its caller, so the plan and every output are the same
  by construction; the existing bit-identity tests cover it (`mpi_exec`, `mpi_threading`, `invariance` at 2 and 4
  ranks, `tests/operator`, the Laplace fixtures), and D9's ten runs report the errors equal on every row.

## Checks
`/verify` on the M6 (the Mac lane): fmt, Clippy (default, examples, workspace all targets), docs with `-D warnings`,
`cargo test` and `cargo test --workspace` at opt-level 1, the doc tests, the MPI list at 2 and 4 ranks
(`run-mpi-tests.sh`, `mpi_regressions`, `mpi_exec`, `mpi_threading`, `invariance` among them). No kernels, SIMD or
device change.

## Machine runs
D9 (constraint 1.4), as at CHA.7c, CH8.1d and CH8.6a: `tools/helmholtz/tasks/cha-7c-d9.sh` unchanged, five runs per side,
A B B A A B B A A B, A `main` (a detached checkout at the branch's base with its own target directory), B the branch;
tetraleaf-bench at N = 10⁶ on the cube, 10 timed evaluations after 2 warm-ups, host only, every core, its 13 rows (Auto
f32/f64 p = 3, 6, 8; Dense, Classes, Rotation f32/f64 p = 6; Auto f64 p = 6 untimed). The bench's Laplace FMM takes
the near rule by default (`NearRuleChoice::Auto`), so every row runs the changed call.
- locust: `tools/gh200/remote.sh`, `GATE=1` (the other lanes' runs), idle checked first.
- Kathleen: one `singlenode` job.
- Not on the M6 (no timed run there).
- Not re-measured: the C3S.4 P2P gate (tetraleaf-simd unchanged), the device benchmarks, the cost constants.

The reading, stated before the runs: per row the spread is max − min of `main`'s five run medians; the branch fails a
row if its median of medians is slower than `main`'s by more than the spread (a failing row may be repeated once, both
reported); faster passes with the errors equal in all ten runs. A row beyond the spread that a repeat confirms is
reported with the loops aligned (`-align-loops=64` on both sides, CH8.1d), and asked about as code placement only if
it falls within noise there.

## Constraints and risks
- Constraint 1 binds: `tetraleaf-plan` and Laplace's `Fmm` (`fmm.rs`' `near_plan`) are Laplace's paths. 1.1: no
  dispatch added; the call is the removed form's body. 1.2: no layout. 1.3: bits by construction and the tests above.
  1.4: D9 on locust and Kathleen.
- Risk: code placement. Moving the call into the generic `near_plan` (monomorphised in exec either way) may move
  host times by a few percent (CHA.7c, CH8.1d); the aligned repeat separates it.
- Risk: other callers outside the root workspace. `spikes/` checked by grep: none.

## Pending runs
None.

## Results
### Checks (the M6, Mac lane)
| command | result |
| --- | --- |
| `cargo fmt --all -- --check` | passed |
| `cargo clippy -- -D warnings`, `--examples`, `--workspace --all-targets` | passed |
| `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` | passed |
| opt-level 1: `cargo test --workspace` (unit, integration and doc tests) | 1,798 passed, 0 failed |
| MPI list at 2 and 4 ranks (`run-mpi-tests.sh`, opt-level 1): `mpi_regressions`, `mpi_exec`, `mpi_threading`, `invariance`, the Helmholtz five, `helmholtz_device`, `node_window`, the octree examples | 36 launches passed |

Not run: kernels, SIMD and device checks (no change there); `spikes/` (no caller, checked by grep).

### D9 (constraint 1.4)
`tools/helmholtz/tasks/cha-7c-d9.sh`, A = `main` at 837a698c (a detached worktree, its own target directory), B = the branch at
88ec7f30 (the code of the PR; later commits change documents only). Each table cell lists the five run values of a side;
"spread" is max − min of `main`'s five. Two tables per machine: "Untimed" is the bench summary (Laplace's default,
untimed path); "Kinds timed" is the per-kind timed build's mean evaluation.

**Kathleen**, job 693294 (`singlenode`, node-c11a-011, 40 cores, 40 min 40 s): all 25 rows within noise, one faster
beyond (f64 p = 6 Dense untimed, −1.5 %); the errors equal in all ten runs of every row.

#### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | Batched (auto) | 76.21, 75.40, 74.07, 77.42, 74.03 | 76.18, 80.38, 76.78, 75.00, 76.50 | 3.39 | +1.11 (+1.5%) | yes | yes |
| f32 | 6 | Batched (auto) | 114.60, 109.76, 111.75, 111.99, 110.32 | 111.56, 110.26, 111.67, 110.53, 113.20 | 4.85 | -0.19 (-0.2%) | yes | yes |
| f32 | 6 | Classes (classes) | 270.47, 276.14, 274.37, 270.61, 272.25 | 275.91, 278.25, 276.53, 277.79, 277.98 | 5.67 | +5.54 (+2.0%) | yes | yes |
| f32 | 6 | Dense (dense) | 188.36, 192.55, 193.40, 191.88, 191.65 | 194.44, 193.35, 196.42, 192.54, 192.92 | 5.04 | +1.47 (+0.8%) | yes | yes |
| f32 | 6 | Rotation (rotation) | 322.02, 317.73, 322.69, 323.89, 321.22 | 318.62, 321.75, 319.27, 321.87, 319.60 | 6.15 | -2.42 (-0.8%) | yes | yes |
| f32 | 8 | PlaneWave (auto) | 149.87, 152.65, 151.09, 151.07, 151.60 | 152.10, 150.89, 150.93, 153.02, 151.87 | 2.78 | +0.78 (+0.5%) | yes | yes |
| f64 | 3 | Batched (auto) | 102.09, 110.38, 120.11, 113.72, 107.83 | 109.69, 113.26, 111.96, 112.95, 106.32 | 18.02 | +1.59 (+1.4%) | yes | yes |
| f64 | 6 | Batched (auto) | 157.37, 153.04, 155.43, 154.92, 157.79 | 158.33, 155.14, 161.59, 152.12, 154.21 | 4.75 | -0.29 (-0.2%) | yes | yes |
| f64 | 6 | Batched (off) | 153.93, 148.62, 149.54, 157.92, 154.37 | 147.60, 149.77, 156.99, 158.75, 152.57 | 9.30 | -1.35 (-0.9%) | yes | yes |
| f64 | 6 | Classes (classes) | 390.32, 384.50, 394.14, 388.29, 388.33 | 382.79, 386.81, 400.01, 394.85, 391.14 | 9.65 | +2.81 (+0.7%) | yes | yes |
| f64 | 6 | Dense (dense) | 313.12, 315.57, 315.59, 313.35, 316.89 | 317.35, 310.84, 310.22, 309.05, 314.88 | 3.77 | -4.74 (-1.5%) | faster beyond | yes |
| f64 | 6 | Rotation (rotation) | 347.10, 345.61, 349.53, 352.62, 357.25 | 350.07, 348.43, 344.00, 355.60, 358.55 | 11.64 | +0.54 (+0.2%) | yes | yes |
| f64 | 8 | PlaneWave (auto) | 197.21, 198.16, 205.07, 204.77, 204.10 | 205.07, 194.33, 195.87, 206.93, 197.87 | 7.86 | -6.23 (-3.1%) | yes | yes |

#### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | auto | 79.17, 76.92, 75.67, 76.37, 76.37 | 77.89, 77.04, 75.85, 76.42, 74.36 | 3.50 | +0.05 (+0.1%) | yes | – |
| f32 | 6 | auto | 111.97, 111.64, 110.47, 111.71, 114.28 | 111.65, 110.37, 111.90, 111.57, 113.34 | 3.81 | -0.06 (-0.1%) | yes | – |
| f32 | 6 | classes | 270.21, 276.54, 286.29, 276.07, 276.12 | 278.74, 274.40, 283.48, 279.22, 282.19 | 16.08 | +3.11 (+1.1%) | yes | – |
| f32 | 6 | dense | 196.15, 191.74, 196.67, 192.87, 193.05 | 196.65, 193.73, 196.55, 197.84, 196.34 | 4.92 | +3.50 (+1.8%) | yes | – |
| f32 | 6 | rotation | 325.72, 323.38, 323.15, 330.36, 322.46 | 329.45, 332.13, 323.33, 329.37, 324.97 | 7.90 | +5.98 (+1.9%) | yes | – |
| f32 | 8 | auto | 151.54, 149.61, 150.14, 149.59, 151.08 | 150.82, 154.53, 149.68, 151.20, 151.85 | 1.95 | +1.05 (+0.7%) | yes | – |
| f64 | 3 | auto | 109.92, 113.21, 108.91, 111.08, 108.52 | 106.84, 111.55, 108.95, 112.38, 107.06 | 4.69 | -0.96 (-0.9%) | yes | – |
| f64 | 6 | auto | 152.57, 158.28, 154.59, 159.12, 152.22 | 157.61, 155.15, 156.75, 157.85, 156.75 | 6.90 | +2.16 (+1.4%) | yes | – |
| f64 | 6 | classes | 391.68, 387.02, 391.89, 388.12, 394.22 | 387.35, 392.52, 392.10, 392.59, 393.67 | 7.20 | +0.84 (+0.2%) | yes | – |
| f64 | 6 | dense | 312.00, 311.79, 314.50, 314.17, 315.57 | 315.50, 313.04, 317.09, 311.81, 319.07 | 3.78 | +1.33 (+0.4%) | yes | – |
| f64 | 6 | rotation | 342.92, 352.88, 348.18, 349.20, 357.28 | 351.63, 353.30, 350.42, 352.39, 350.40 | 14.36 | +2.43 (+0.7%) | yes | – |
| f64 | 8 | auto | 201.85, 204.69, 202.53, 203.81, 207.33 | 204.72, 199.69, 208.78, 200.90, 204.80 | 5.48 | +0.91 (+0.4%) | yes | – |

**locust** (the GH200's 72 cores; `GATE=1`, each run started with the other processes at most 150 % of a core; the
heaviest seen at a run's end 355 %, after run 1): 24 of 25 rows within noise, the errors equal in all ten runs of every
row. Beyond the spread: f32 p = 3 auto, kinds timed, +2.4 % (spread 0.65 ms).

#### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | Batched (auto) | 44.71, 45.20, 45.59, 44.50, 45.19 | 50.76, 45.72, 49.00, 45.34, 45.69 | 1.08 | +0.53 (+1.2%) | yes | yes |
| f32 | 6 | Batched (auto) | 59.97, 60.01, 59.10, 59.04, 58.75 | 60.23, 59.54, 60.49, 59.61, 58.91 | 1.26 | +0.52 (+0.9%) | yes | yes |
| f32 | 6 | Classes (classes) | 93.18, 93.53, 91.91, 93.45, 93.22 | 93.41, 93.39, 94.60, 94.15, 94.42 | 1.62 | +0.93 (+1.0%) | yes | yes |
| f32 | 6 | Dense (dense) | 76.96, 76.38, 78.59, 77.59, 77.39 | 76.56, 76.73, 77.94, 77.60, 76.52 | 2.21 | -0.66 (-0.9%) | yes | yes |
| f32 | 6 | Rotation (rotation) | 139.43, 90.45, 90.53, 90.03, 90.04 | 91.62, 92.24, 91.15, 91.30, 91.24 | 49.40 | +0.85 (+0.9%) | yes | yes |
| f32 | 8 | PlaneWave (auto) | 63.47, 64.69, 63.98, 63.68, 63.88 | 80.85, 63.60, 63.05, 63.53, 62.56 | 1.23 | -0.35 (-0.5%) | yes | yes |
| f64 | 3 | Batched (auto) | 77.53, 81.26, 77.10, 79.69, 80.23 | 78.99, 80.23, 77.58, 76.55, 76.99 | 4.15 | -2.11 (-2.7%) | yes | yes |
| f64 | 6 | Batched (auto) | 98.42, 99.51, 98.95, 100.88, 99.30 | 99.12, 99.28, 99.07, 98.97, 99.66 | 2.46 | -0.18 (-0.2%) | yes | yes |
| f64 | 6 | Batched (off) | 101.93, 99.10, 100.19, 96.14, 97.55 | 97.11, 96.82, 96.62, 96.72, 96.58 | 5.78 | -2.39 (-2.4%) | yes | yes |
| f64 | 6 | Classes (classes) | 152.31, 143.95, 143.58, 145.34, 147.10 | 146.00, 144.37, 148.17, 146.09, 143.06 | 8.74 | +0.66 (+0.5%) | yes | yes |
| f64 | 6 | Dense (dense) | 138.17, 137.00, 138.27, 138.96, 139.49 | 138.21, 137.46, 136.76, 139.30, 136.81 | 2.48 | -0.81 (-0.6%) | yes | yes |
| f64 | 6 | Rotation (rotation) | 137.06, 124.37, 127.89, 126.42, 124.88 | 125.34, 124.96, 128.57, 128.20, 123.48 | 12.69 | -1.08 (-0.9%) | yes | yes |
| f64 | 8 | PlaneWave (auto) | 100.57, 103.65, 102.56, 102.85, 99.70 | 99.54, 102.34, 102.66, 101.93, 101.92 | 3.95 | -0.62 (-0.6%) | yes | yes |

#### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | auto | 46.09, 46.45, 46.74, 46.38, 46.52 | 47.98, 47.56, 49.26, 46.42, 46.44 | 0.65 | +1.10 (+2.4%) | **no** | – |
| f32 | 6 | auto | 59.35, 58.95, 59.34, 58.22, 59.10 | 77.04, 58.98, 60.57, 59.20, 58.15 | 1.13 | +0.10 (+0.2%) | yes | – |
| f32 | 6 | classes | 95.77, 92.60, 92.97, 93.17, 93.44 | 93.18, 93.45, 93.40, 94.50, 93.27 | 3.17 | +0.23 (+0.2%) | yes | – |
| f32 | 6 | dense | 77.34, 78.39, 77.89, 77.86, 77.63 | 77.88, 77.62, 78.11, 77.56, 78.03 | 1.05 | +0.02 (+0.0%) | yes | – |
| f32 | 6 | rotation | 170.84, 90.51, 90.40, 90.26, 90.83 | 91.54, 90.95, 92.06, 91.65, 91.11 | 80.58 | +1.03 (+1.1%) | yes | – |
| f32 | 8 | auto | 62.95, 62.49, 62.55, 62.77, 62.10 | 74.32, 62.75, 62.85, 61.58, 61.52 | 0.84 | +0.21 (+0.3%) | yes | – |
| f64 | 3 | auto | 78.33, 81.01, 80.81, 81.09, 79.60 | 81.47, 78.81, 77.18, 80.61, 80.13 | 2.75 | -0.68 (-0.8%) | yes | – |
| f64 | 6 | auto | 99.02, 98.74, 98.92, 99.60, 97.74 | 98.59, 99.30, 99.52, 97.71, 99.81 | 1.86 | +0.38 (+0.4%) | yes | – |
| f64 | 6 | classes | 151.44, 144.82, 143.67, 146.92, 146.91 | 145.67, 145.77, 146.42, 145.45, 145.31 | 7.77 | -1.24 (-0.8%) | yes | – |
| f64 | 6 | dense | 138.09, 139.78, 138.30, 138.39, 139.95 | 138.61, 137.62, 139.14, 139.23, 137.71 | 1.86 | +0.22 (+0.2%) | yes | – |
| f64 | 6 | rotation | 141.17, 126.47, 126.25, 127.18, 126.56 | 128.94, 127.51, 125.35, 127.78, 126.38 | 14.91 | +0.95 (+0.7%) | yes | – |
| f64 | 8 | auto | 98.69, 99.07, 100.08, 102.07, 102.34 | 98.90, 102.53, 101.04, 102.44, 101.98 | 3.65 | +1.90 (+1.9%) | yes | – |

The repeat of the f32 auto part (D9's one repeat; `PARTS=auto PRECISION=f32`): f32 p = 3 kinds timed again beyond
(+2.8 %), and f32 p = 6 untimed, within noise in the first launch, beyond (+1.1 %, spread 0.59 ms).

#### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | Batched (auto) | 44.67, 45.09, 45.77, 45.97, 44.28 | 45.99, 45.14, 45.92, 43.88, 45.41 | 1.69 | +0.32 (+0.7%) | yes | yes |
| f32 | 6 | Batched (auto) | 58.66, 58.91, 59.26, 59.00, 59.05 | 59.03, 59.62, 59.66, 58.89, 60.27 | 0.59 | +0.62 (+1.1%) | **no** | yes |
| f32 | 8 | PlaneWave (auto) | 62.54, 63.70, 63.16, 65.67, 63.49 | 63.16, 63.55, 63.57, 63.37, 64.15 | 3.14 | +0.07 (+0.1%) | yes | yes |

#### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | auto | 46.57, 46.02, 46.62, 45.74, 46.49 | 47.89, 46.97, 47.82, 46.16, 47.77 | 0.88 | +1.28 (+2.8%) | **no** | – |
| f32 | 6 | auto | 58.53, 58.66, 58.63, 59.06, 58.78 | 58.59, 58.48, 59.61, 58.66, 59.56 | 0.53 | +0.00 (+0.0%) | yes | – |
| f32 | 8 | auto | 62.85, 63.50, 66.56, 63.84, 63.30 | 61.99, 61.73, 62.28, 62.54, 63.09 | 3.71 | -1.22 (-1.9%) | yes | – |

The same part with both sides' loops aligned (`-C llvm-args=-align-loops=64` appended to locust's target `RUSTFLAGS`,
the separate target directories `target-aligned`): f32 p = 3 kinds timed within noise (+0.8 %); f32 p = 6 untimed
beyond again (+1.8 %, spread 0.99 ms), while the same case kinds timed is within noise in all three launches (+0.2 %,
0.0 %, −0.3 %).

#### Untimed (the summary's median of 10 evaluations)

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | Batched (auto) | 44.86, 45.66, 44.46, 45.95, 44.79 | 45.21, 45.82, 44.67, 45.51, 45.77 | 1.50 | +0.66 (+1.5%) | yes | yes |
| f32 | 6 | Batched (auto) | 60.28, 59.34, 59.29, 59.85, 59.49 | 60.64, 60.88, 58.52, 60.06, 60.58 | 0.99 | +1.10 (+1.8%) | **no** | yes |
| f32 | 8 | PlaneWave (auto) | 63.07, 64.07, 64.05, 64.37, 64.60 | 64.73, 63.39, 64.19, 65.37, 64.54 | 1.53 | +0.47 (+0.7%) | yes | yes |

#### Kinds timed (`sync`: the kind table's mean evaluation)

| precision | p | part | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- |
| f32 | 3 | auto | 47.60, 47.12, 46.61, 47.40, 46.16 | 47.50, 47.88, 46.99, 47.64, 47.26 | 1.44 | +0.39 (+0.8%) | yes | – |
| f32 | 6 | auto | 59.76, 59.38, 58.91, 60.19, 59.80 | 59.59, 59.64, 58.97, 59.52, 60.09 | 1.28 | -0.17 (-0.3%) | yes | – |
| f32 | 8 | auto | 62.14, 63.53, 64.31, 62.15, 63.56 | 63.00, 62.60, 63.04, 64.64, 62.87 | 2.17 | -0.52 (-0.8%) | yes | – |

The reading: the changed line runs in `FmmBuilder::build` only (the plan with the near rule, the same bits); not one
line an evaluation runs changed, so the evaluation times can move only by code placement. Every Kathleen row is within
noise; on locust two f32 rows fall beyond the spread by 1–3 %. One of them is within noise aligned; the other is beyond
in two of three launches, aligned included, while the same case under the per-kind timers is within noise in all three.
Both are put to the user as code placement (question 2), as CH8.1d's and CHA.7c's were.

## Open questions
1. The shape, asked with the plan: remove both forms and write the `PlanRules` literal at each caller (no new item), or
   add a `PlanRules::near(rule)` shorthand. Signed off 2026-12-16: "PlanRules literal (Recommended)".
2. D9 on locust: accept locust's two f32 rows beyond the spread (p = 3 auto kinds timed +2.4 %, +2.8 % repeated,
   +0.8 % aligned; p = 6 auto untimed +0.9 %, +1.1 % repeated, +1.8 % aligned) as code placement, since no line an
   evaluation runs changed (recommended); or investigate them further before merging. Signed off 2026-12-17: "Accept as
   placement (Recommended)".
