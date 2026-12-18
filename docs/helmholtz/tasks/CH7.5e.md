# CH7.5e The device `Auto` on `PlaneWave`

Started 2026-12-15 on `tbetcke/h-ch7-5e`. Roadmap: "CH7.5e The device `Auto` on `PlaneWave`" (H7; locust lane,
the plan to H9.G, item 22; decisions 3 and 8: CUDA only, Metal's `Auto` unchanged, no timed run on the M6; leaves
H7.G's *Needs* if not merged by the night of 2026-12-16). Proposal: §10 CH7.5 (CH7.5a–c's row: "adopted where it wins
at p ≥ 12 (T13's gate)"); §2 constraint 1 (Laplace); CH7.5c's question 2 (signed off 2026-11-06 as recommended).

## Goal

Measure the Laplace device FMM's `M2lStrategy::Auto` today (CUDA: `Dense` at every p, Phase 4S decision 9) against
`PlaneWave` on merge and shift (`DevicePlaneWave::Kernels`, CH7.5c's default) by precision, p, N and distribution on
locust's H100, and make the device `Auto` resolve to `PlaneWave` on CUDA where it wins, on sign-off.

## Acceptance (roadmap *Done when*; the §10 row is CH7.5a–c's)

"the report gives the device `Auto`'s rule by backend, precision and p with `PlaneWave` in it where it wins, adopted
on sign-off; Laplace's device gates and benchmarks within noise (D9)." With the plan's decisions 3 and 8: the rule
measured on CUDA only; Metal and the CPU runtime keep theirs.

## Read first

- `tetraleaf-exec/src/tune.rs`: module docs "The static rule", `static_strategy`, `STATIC_F64_DENSE_MAX_P`, the test
  `the_static_strategy_follows_the_readme_rule`.
- `tetraleaf-exec/src/device.rs`: `tune_strategy` / `strategy` (the strategy decision, `StrategyBench`).
- `tetraleaf-exec/src/fmm.rs`: `device_strategy` (Auto with M2L on the device), the near rule's cost model under
  `Auto` (`CostModel::calibrated` of the *host* rule's strategy, `fmm.rs` step 4), `strategy_code`.
- `tetraleaf-exec/tests/device_cuda.rs` (`strategy at f64 p = 12`, asserting `Dense`, Phase 4S decision 9),
  `tests/device_tune.rs`, `tests/device_common/` (`check_plane_waves`).
- `tetraleaf-validate/examples/layout_sweep.rs` (part `planewave`, CH7.5c), `tetraleaf-validate/results/helmholtz-ch7-5c.md`.
- docs/phase4/README.md "Strategy selection"; docs/design/device-path.md §18.2 (Phase 4S T7: on the H100 rotation/dense
  1.06–3.3 in f64, 1.27–3.7 in f32, so `Rotation` is not a candidate here).

## What is known

- CH7.5c (N = 10⁶, 10⁷, the cube and the Plummer sphere): `PlaneWave` M2L 0.19–0.38× `Dense`'s, the evaluation
  0.47–0.90× at f64 p = 8, 12, 18 and f32 p = 8. Those rows named each strategy, so each took its own cost model's
  near pairs.
- The device gate at N = 10⁵ (printed, unasserted): `PlaneWave` behind on the cube (11.8 vs 3.7 ms at f32 p = 8; 13.4
  vs 10.2 ms at f64 p = 12), ahead on the Plummer sphere; also with each strategy's own near pairs.
- Under `Auto` the near rule's cost model is the host rule's (`Batched` below `auto_plane_wave_min_p`, f64 p ≥ 7 and
  f32 p ≥ 8 `PlaneWave`), whatever the device resolves to. So a device `Auto` that resolves to `PlaneWave` keeps
  today's near pairs; the fair comparison is `PlaneWave` with `Auto`'s cost model against `Auto` as it is.
- The plane-wave quadratures reach p = 20 (`tetraleaf_tables::plane_wave::MAX_DEGREE`).

## Changes

1. **The sweep** (`tetraleaf-validate`, not a Laplace path): `layout_sweep --part auto` (only when named). Per p: the
   FMM built as `Auto` (the static rule; "Auto (today)") and as `PlaneWave` with `Kernels` and `Auto`'s cost model
   (`cost_model(CostModel::calibrated(M2lStrategy::Auto, bytes, p))`; "PlaneWave (Auto's near pairs)"), in A B B A
   order within a launch; for each build the resolved strategy, the build time, the evaluation's wall time (the median
   of `--repeats` after one warm-up), the M2L kind time (`KindTiming::Device`, a second build), the near pairs of each
   (checked equal; a difference is printed and fails the row), and the errors of φ and ∇φ against the direct sum at
   the samples (`fmm_accuracy`'s oracle, 1,000 sampled targets, relative ℓ2). `--n` takes a list.
2. **The rule** (`tetraleaf-exec`, a Laplace path, on sign-off only): `tune::static_strategy` returns `PlaneWave` on
   CUDA where the report says (precision, p range, and an N term only if the decision rule below needs one).
   - With an N term, the input is the global number of sources, the same on every rank (agreed before the strategy is
     resolved; a new argument of `static_strategy`, a public function of `tetraleaf-exec`, not `tetraleaf-plan`).
   - Where the static rule gives `PlaneWave`, the strategy decision is not tuned and not stored
     (`record_static`, as at p ≥ 12 without a table cache today): the tuner's candidates (Rotation, the dense GEMMs)
     hold no plane-wave candidate, and a cached `Dense` from an older file must not override the rule, so the static
     rule is read before the cache there. `CANDIDATE_SET_VERSION` unchanged (the candidate sets do not change).
   - Metal and the CPU runtime unchanged.
   - Docs: `tune`'s "The static rule", `FmmBuilder::strategy`'s and `M2lStrategy::Auto`'s device sentences, the
     tetraleaf-exec `CLAUDE.md` CUDA bullet ("The static M2L rule on CUDA is `Dense` at every p"), docs/phase4/README.md
     "Strategy selection" (a dated note, not a rewrite), device-path.md §18.2 (a note).
3. **Tests**: `the_static_strategy_follows_the_readme_rule` to the new rule; `tests/device_cuda.rs`' f64 p = 12 strategy
   check to the new resolution (and `Auto`'s errors there within 1.1× named `Dense`'s, the CH7.5b reading);
   `tests/device_tune.rs` unchanged (CPU runtime). Conventions: none. No dependency change.

## Decision rule (stated before the runs; skill step 3, last rule)

Measure: the evaluation's wall time, `Fmm::evaluate` with charges up and the output down, the median of 10 after one
warm-up, per build; per case three launches on locust (A B B A within each); a case's ratio is the median over the
three launches of PlaneWave over Auto (today). M2L times are reported, not decided on.

1. **Accuracy first.** At every (precision, p) the rule could take, PlaneWave's φ and ∇φ errors at the samples are
   within 1.1× Auto (today)'s on both distributions at every N run (CH7.5b's reading, T13's requirement 1). A p that
   fails is out of the rule whatever its time.
2. **A p enters** (per precision) where the ratio is ≤ 0.97 on both distributions at N = 10⁶ (and at 10⁷ where run).
   The rule takes the contiguous range of such p ending at the largest measured p; an isolated winning p below a gap
   is reported, not adopted.
3. **An N term** only if, at a p that entered, a measured N below 10⁶ gives a ratio > 1.03 on either distribution;
   the term is then "N ≥ N*", N* the smallest measured N from which every larger measured N has ratio ≤ 1.00 on both
   distributions (the measured grid point, no interpolation). Otherwise no N term, and the losses below 3 % are named.
4. Ties (0.97 < ratio ≤ 1.03 at 10⁶) stay `Dense`.

## Tests that prove it

- The sweep's own errors (rule 1 above): PlaneWave against Auto (today) at the samples, per case, on the H100 —
  this is the accuracy evidence for every p the rule takes, including those CH7.5b did not run (f64 p = 7, 10, 14, 16,
  20 and f32 p ≠ 8: the wider scope's verification set).
- `tests/device_cuda.rs` (locust, by hand): the f64 p = 12 strategy check updated; the whole ignored CUDA run.
- `tune.rs`' unit test of the rule (every backend, precision, p ≤ 20).
- Unchanged and bit for bit: Metal, the CPU runtime, the host (`static_strategy` returns their old values; the CPU
  runtime tests of `tetraleaf-exec --features cpu` and `device_tune.rs`).
- The near pairs of `Auto` before and after on CUDA equal (printed by the sweep per case; the rule changes no near
  pair, since the cost model under `Auto` is the host rule's).

## Checks

`/verify` (the Laplace protection: tetraleaf-exec is touched). On the Mac: `cargo fmt --all`, Clippy and tests of
`tetraleaf-exec` and `tetraleaf-validate` (with `--features cpu`), `cargo check -p tetraleaf-exec --features cuda`.
Workspace checks on locust (`tools/gh200/remote.sh`, the lane's machine), with the CUDA checks of tetraleaf-exec
(`--features cuda --release` and `-- --ignored`).

## Machine runs

locust only (decision 3), after `nvidia-smi` and `uptime` show the H100 idle and the load low; the other projects'
processes named (memory: locust shared with tetraloma).

1. `tools/helmholtz/tasks/ch7-5e-runs.sh sweep`: `layout_sweep --device cuda --part auto`, `--repeats 10`,
   `--table-cache` (the dense tables at p ≥ 12):
   - f64 p = 4, 6, 7, 8, 10, 12, 14, 16, 18, 20 at N = 10⁴, 10⁵, 10⁶; p = 8, 12, 16, 20 also at 10⁷;
   - f32 p = 4, 6, 7, 8, 10 at N = 10⁴, 10⁵, 10⁶; p = 8 also at 10⁷;
   - the cube and the Plummer sphere; three launches per (precision, dist, N) list. Estimate 2–3 h.
   Decides the rule (above).
2. D9 after the rule is in: `tetraleaf-bench --backend cuda` A B B A against `main` (`tools/bench/run.sh`), f32 and
   f64: rows whose resolution does not change within noise; rows it changes reported with their gain. The device
   gates (`tests/device_cuda.rs`, `device_fmm.rs` ignored) pass.

## Constraints and risks

- Constraint 1: this changes a Laplace default (the device `Auto` on CUDA) and code on Laplace's paths (`tune.rs`,
  docs of `fmm.rs`/`tables.rs`): the plan stops for sign-off (skill step 3), and the adoption is the roadmap's
  sign-off. The host, Metal and the CPU runtime keep their bits; on CUDA `Auto`'s output changes (by design) only where
  the rule takes `PlaneWave`, within 1.1× Dense's errors.
- A default that changes re-opens calibrations made under it: the near rule's cost model under `Auto` is the host's
  (Kathleen-calibrated) and stays; the device has no cost model of its own (the roadmap's "the near rule's cost
  models on the device" is not measured here: proposed as an off-list follow-up, since the near pairs under `Auto` do
  not move). The tuner's strategy decision on CUDA no longer runs where the rule gives `PlaneWave`.
- Determinism: the resolution must be the same on every rank (it is without an N term; with one, from the global N).
- Time: the sweep is the long part; if it runs past the night of 2026-12-16 the task leaves H7.G's *Needs*
  (decision 8).

## Results

- The sweep (48 launches, locust, 2026-12-15 22:41 – 2026-12-16 02:12 UTC): the rule read as stated, f64 p = 6–20 and f32
  p = 6–10, no N term; report §2.
- D9 (30 launches, 2026-12-16 03:44–04:00 UTC): within `main`'s spread where the rule changes nothing, 1.19–1.73× faster
  where it does; report §4.
- The CUDA gates: passed after two test helpers learned a device `PlaneWave` (report §5).
- Self-review (a subagent on the plan, the proposal's §2 and §10 and the branch): fixed: D9's reading without the 3 %
  floor this plan never stated (D9 is the spread alone), the docs that still stated the old CUDA rule (`fmm.rs`,
  `device.rs`, `tune.rs`, the gates' module docs, device-path.md §18.2 and its tables, docs/phase4/README.md), an offered
  `PlaneWave` candidate refused rather than timed as Rotation, the near-pair check made to fail a row, the report's
  details. The proposal's §10 CH7.5a–c row said "at p ≥ 12": amended (question 2).

## Pending runs

None (the verify chain on locust is reported in the PR).

## Open questions

1. Sign off the plan (constraint 1: a Laplace default on CUDA; the decision rule above; CUDA only). Signed off
   2026-12-15 (the user: "Go ahead (Recommended)").
2. The near rule's device cost model: left out here as an off-list follow-up. Signed off 2026-12-15 (the user:
   "Off-list follow-up (Recommended)"): a roadmap line in step 8.
3. Adopt the rule (PR #381, question 1). Signed off 2026-12-16 (the user: "Adopt (Recommended)").
4. Proposal §10's CH7.5a–c row (question 2). Signed off 2026-12-16 (the user: "Amend inline (Recommended)"): amended inline
   with an Appendix A line.
