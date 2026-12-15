# CH7.1b M2M, L2L and Rotation's M2L on the device

Started 2026-12-15 on `tbetcke/h-ch7-1b`. Roadmap: "CH7.1b M2M, L2L and Rotation's M2L on the device. `HelmholtzDevice`
runs CH7.1a's kernels by default (`host_fallback` the host's): M2M and L2L on every level pair, M2L on the levels whose
host M2L is Rotation's (the others, Batched, Dense, Classes, the waves and the diagonal form, on the host per level until
CH7.1c, CH7.5d and CH7.4), a level above the kernels' degree on the host; the host stores' regions per call; every M2L
call still reaching every rank (a diagonal level is a collective over the node)." Proposal: §10 CH7.1 ("device output
within the host's error"); §2 (constraints 1, 2, 4, 8); §5.2, §5.3 Rotation, §6.5; the plan to H9.G, decisions 7 and 11.
The split and the residency: CH7.1a's record (the user, 2026-12-15: "a, b; c after CH7.4", "Keep per-call regions
(Recommended)").

## Goal

The Helmholtz device FMM runs M2M, L2L and the Rotation levels' M2L with `tetraleaf_kernels::helmholtz_rcr` by default,
beside CH7.2c's P2P and CH7.3d's leaf operators, each selectable back to the host by `host_fallback`, the expansions
staying in the evaluator's host stores.

## Acceptance (proposal §10 CH7.1, verbatim: "device output within the host's error")

**The reading, stated before the runs**: CH7.3d's, unchanged. Per case, backend, rank count and vector:

- *Within error*: the device FMM against the host FMM of the same builder, relative L2 over every target of every rank
  (φ, then ∇φ where gradients are on) ≤ 0.01 · e_h, e_h the host FMM's relative L2 error against the direct sum (every
  target; the worst vector's).
- *The direct sum's errors kept*: |e_d / e_h − 1| ≤ 10⁻³ for φ and ∇φ.
- *P ranks*: the device FMM at P ranks bit for bit the one-rank device FMM of the same settings over the union.
- *Two evaluations* of one FMM bit for bit.
- *The compile time* of the kernels on the first device run stated per backend and degree (CH7.2c's Also): the RCR kernel
  compiles per capacity (CH7.1a), so per backend, path and capacity, with the degrees each capacity serves.

## Read first

- `tetraleaf-exec/src/helmholtz/device.rs` (CH7.3d: `PlanArrays`, `Views`, `Stores`, the leaf calls, `host_data`),
  `helmholtz/fmm.rs` (the attach), `tests/helmholtz_device.rs`.
- `HelmholtzOperator`'s `FmmOperator::{m2m, l2l, m2l}` (`operator.rs`), `Kernel::{m2m, l2l, m2l}`, `rotation_m2l`
  (`operator_rcr.rs`), `multipole_columns`, `local_columns`, `skips`, `m2l_on`.
- `tetraleaf_kernels::helmholtz_rcr` and `tetraleaf_tables::helmholtz::device` (CH7.1a).
- `tetraleaf-plan`: `LevelLists::{m2m_local, m2m_global, l2l, v}` (`GroupedCsr`), the evaluator's `m2m` (one call per
  pass) and `downward_level`, `Plan::local_window` (CH8.1d: L2L's and M2L's rows lie in the window).

## Changes

`tetraleaf-exec` only (no Laplace file: `device.rs`, `fmm.rs`, `driver.rs`, `pipeline.rs`, `operator` unchanged).

- `helmholtz/operator.rs`: crate-private `rotation_level(level)`: whether the host's M2L of `level` is Rotation's level call
  (not pruned, no override `Off`, no waves, no diagonal form, no Batched, Dense or Classes tables), the predicate of its
  own `m2l` dispatch; and the column counts the device needs (`multipole_columns`, `local_columns` exposed crate-private).
  No host body changes.
- `helmholtz/device.rs`:
  - **`PlanArrays`** gains per level the grouped views `m2m_local`, `m2m_global` (rows every box of the level), `l2l` and
    `v` (rows re-based to the level's local window, every row outside it empty, asserted, as CH7.3d's X view).
  - **At attach**, per level and kind, where the kind is on the device: the view and its `HelmholtzRcrPlan`, and the
    tables (`HelmholtzRcrTables` from `tetraleaf_tables::helmholtz::device`'s arrays: M2M into level l, L2L into level l,
    M2L on each level where `rotation_level` holds, its blocks stored or formed on the host by `y_blocks` as the
    application forms them), but only where the kernels take the level's degree (max(p_in, p_out) ≤ `rcr_max_degree` of
    the device and the path). A second region buffer (`inputs`, the largest of a level's multipoles and a window's
    locals) beside CH7.3d's `expansions`.
  - **The three kinds on the device** (placed `Device` unless `host_fallback` names them), each as the host's level call:
    none where the host skips (`skips`: pruned levels, M2L's override `Off`), none without entries.
    - M2M (each pass): the child level's multipoles up into `inputs`, the level's into `expansions`, one launch, the
      level's down.
    - L2L into level l: the parent window's locals up into `inputs` (first input its window's start), the child window's
      into `expansions`, one launch, the child window's down.
    - M2L on a Rotation level: the level's multipoles up into `inputs`, the window's locals into `expansions`, one launch,
      the window's locals down.
    - A level without device tables (its degree above the kernels', or its M2L not Rotation's) runs the host operator on
      the host stores, as every host-placed kind does: no transfer. M2L reaches the host operator on every level that
      is not the device's, so a diagonal level's collective over the node is met on every rank.
  - `ON_DEVICE` gains M2M, L2L and M2L; `host_data`'s reasons say that every device call moves its region.
  - The module docs: placement (M2L's per level), the regions, the transfers per evaluation.
- `helmholtz/fmm.rs`: `placement`'s and `host_fallback`'s docs.
- `tetraleaf-exec/CLAUDE.md`: the Helmholtz device path's rules (the three kinds, the levels, the checks).
- No convention, dependency, pin, CI or `tetraleaf-plan` interface change.

## Tests that prove it

`tests/helmholtz_device.rs` (its one MPI test), on every device backend compiled in and present (the CPU runtime;
CUDA with `--features cpu,cuda` on locust), at 1 and 2 ranks (CI: 1 rank on the CPU runtime; 2 and 4 by hand):

- **CH7.2a's bits kept** (every kind on the host) and **P2P alone** (CH7.2c: `host_fallback` the leaf and translation
  kinds), unchanged in substance.
- **The default placement** (P2P, the four leaf kinds, M2M, L2L, M2L on the device): every case of CH7.3d's
  `check_device` by the reading above, its transfers, `reference_output`, P ranks. `default_builder`'s M2L is `Auto`
  (Batched to its crossover, the waves on real k), so M2M and L2L run on every level and M2L where Rotation runs.
- **Rotation on every level** (`HelmholtzM2l::Rotation`, so the device's M2L runs on every level with V pairs): the
  same five cases (real k: clusters kD = 20, cube kD = 1 with complex charges and gradients; complex k kD = 20 + 2i;
  Yukawa κD = 1 and κD = 30), one and three vectors; asserted that a level ran the device's M2L.
- **Each kind alone beside P2P** (`check_each_kind`, the seven expansion kinds), the cube at kD = 20 + 2i, so that a
  failure names its kind.
- **The stride path**: CH7.3d's raised case (`PlaneWaveRaise::M2l`, ε = 10⁻⁸): the translations read and fill the first
  p_l of q_l on the raised levels.
- **Dipoles** on the default placement (the translations are the charges'; CH7.3d's cases).
- **The defaults** (release): kD = 100 on the clusters (the diagonal form's levels' M2L on the host, its collective met;
  levels above CI's capacity 31 on the host there) and Yukawa κD = 30 (pruning: the pruned levels' translations skipped).
- **The transfers** of the default placement per evaluation, the formula extended: per level and pass at most two
  uploads, one launch and one download for M2M; per level at most two uploads, one launch and one download for each of
  L2L and M2L; one sync per download; `placement` of all eight kinds `Device`.
- **The rule of the largest degree** (unit test in `device.rs`): a level above `rcr_max_degree` takes the host operator.

## Checks

`/verify` for the locust lane: on the M6 `cargo fmt --all`; Clippy of `tetraleaf-exec` without features and with
`cpu,metal`; `cargo check -p tetraleaf-exec --features cuda`; docs with `cpu` and `-D warnings`; the unit tests;
`helmholtz_device` with `cpu` in release at 1 and 2 ranks. On locust: `helmholtz_device` with `cpu,cuda` in release at 1,
2 and 4 ranks; Clippy `cpu,cuda`; the workspace's Clippy, `cargo test --workspace` at opt-level 1, the doctests and the
MPI list at 2 and 4 ranks.

## Machine runs

locust: `helmholtz_device` (correctness) as above, and once per backend (`--features cuda`, `--features cpu`) at one rank
with `CUBECL_DEBUG_LOG` for the compile time per variant (a compile time, not a timing). No timing (CH7.6).

## Constraints and risks

- Constraint 1: no Laplace path. Constraint 2: each kernel output one owner's, rows in order; P ranks bit for bit.
  Constraint 4: planes. Constraint 8: f64, CPU runtime and CUDA.
- The transfers grow: per level up to six region uploads and three downloads more (the per-call model, the user's
  choice); their cost is CH7.6's, their removal CH7.8's.
- Device memory: the M2L's tables of a Rotation level (15 coaxial steps and 49 block sets, about 34 q³ values: 17 MB at
  q = 40) are uploaded once per FMM.
- No default of the host path changes, so no calibration re-opens.

## Results

Correctness only. The numbers are the test's own printout (rank 0). "Fraction" is the device − host difference over the
host's error against the direct sum (relative L2, every target), the plan's reading (≤ 10⁻²); "error ratio" is
|e_d / e_h − 1| (≤ 10⁻³). Worst over every case with more than P2P on the device:

| | CPU runtime (M6) | CPU runtime (Grace) | CPU runtime (dps31, x86) | CUDA (H100) | CUDA (dps31, A4000) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Worst fraction | 1.1·10⁻³ | 1.05·10⁻³ | 6.8·10⁻⁵ | 1.05·10⁻³ | 6.6·10⁻⁵ |
| Worst error ratio | 6.3·10⁻⁶ | 6.4·10⁻⁶ | 3.2·10⁻⁷ | 8.5·10⁻⁶ | 2.2·10⁻⁷ |
| P2P alone, device − host (worst) | 3.1·10⁻¹⁶ | 3.0·10⁻¹⁶ | 9.4·10⁻¹⁶ | 3.6·10⁻¹⁶ | 9.4·10⁻¹⁶ |

- **The worst fraction** is CH7.3d's case, P2M at kD = 100 under the defaults: P2M alone gives 1.12·10⁻³ on the M6, which
  matches the host's own two P2M paths (batched against reference, 2.93·10⁻¹¹ relative L2). The worst new kind there is
  M2M alone, at 2.3·10⁻⁴ (device − host 6.4·10⁻¹²). On every other case the fractions are at most 3·10⁻⁶ (the raised case
  at ε = 10⁻⁸). On x86 (dps31) the host's own P2M spread is smaller, and so is the worst fraction.
- **P ranks and repeats**: the device FMM at 2 and 4 ranks is bit for bit the one-rank device FMM, and two evaluations
  are bit for bit, on every backend.
- **The kernels run on the device** (`check_translations_launch`): with Rotation on every level, the default placement
  launches more kernels than the same FMM with M2M, L2L or M2L on the host, on every case. For example, on the clusters at
  kD = 20 on the M6: 30 launches, against 25 without M2M, 25 without L2L, and 26 without M2L.
- **Rotation's levels with V pairs** (rank 0): levels 2–5 on the clusters (kD = 20; Yukawa κD = 30), level 2 on the cubes.
- **Compile time on the first device run**. Measured on locust with the node quiet (load 1.3–1.5, after the quiet gate
  below), one rank, one executable per backend, `CUBECL_DEBUG_LOG` and `compile_times.awk`:
  - **CUDA**: 11 RCR variants of the 58 in the run, 0.048–0.299 s each, 1.03 s in all; every kernel 4.85 s.
  - **Grace's CPU runtime**: 11 RCR variants, 0.087–0.318 s each, 1.61 s in all; every kernel 5.16 s.
  - **Per degree**: a variant is (path, input planes, capacity), so a degree compiles its capacity's variant. Degrees
    0–7 use capacity 7, 8–15 use 15, 16–31 use 31, 32–47 use 47, 48–63 use 63, 64–84 use 84 (85–119 real only, 119).
    Per FMM the variants are the levels' capacities times the kinds' paths, not one per level.
  - An earlier run under load 38–60, overlapping another lane's timed runs, gave up to 1.55 s; it is discarded.

## Checks run

- **The M6** (CPU runtime, release): `helmholtz_device` at 1 and 2 ranks (`mpirun --host localhost:6`), on fdbfe7f5 and
  again on the final tree 9e77c305. Clippy of `tetraleaf-exec` without features and with `cpu,metal`;
  `check --features cuda`; docs `-D warnings` with `cpu`; the unit tests `the_largest_rcr_degree_on_the_device` and
  `the_largest_leaf_degree_on_the_device`.
- **dps31** (correctness only; fdbfe7f5; `/local/betcke/fmm/runs/ch7-1b/`):
  - `helmholtz_device` with `cpu,cuda` at 1, 2 and 4 ranks (A4000 and x86 CPU runtime);
  - the crate's unit tests;
  - Clippy of `tetraleaf-exec` with `cpu,cuda`, and of the workspace;
  - `cargo test --workspace` at CI's opt-level 1 (1749 passed, 0 failed, 120 ignored), and the doctests (184 passed);
  - the MPI list at 2 and 4 ranks (36 of 36 launches passed).
- **locust** (`/data/ucahtbe/fmm/runs/ch7-1b/`):
  - fdbfe7f5: `helmholtz_device` with `cpu,cuda` at 1, 2 and 4 ranks, the `cuda`-only and `cpu`-only executables, Clippy
    `cpu,cuda`;
  - the final tree 9e77c305 (`final/`): the two compile-time runs, `helmholtz_device` with `cpu,cuda` at 1 and 2 ranks,
    and Clippy `cpu,cuda`.

## Deviations

- **The workspace checks** ran on dps31, not locust. locust was running another lane's timing campaign (CH9.0c2b), so I
  moved the checks off it. dps31 is the correctness machine the root `CLAUDE.md` names for these checks.
- **A collision on locust**:
  - My first locust run (07:09–07:21) overlapped the other lane's A/B phase (07:10–07:18). That lane reran the phase
    (07:43–07:47) after a message between the sessions.
  - My final run waited for a quiet node (load below 2 and no `examples/helmholtz_*` process) before its compile-time
    step, and ended at 07:43:08, before that rerun.
  - The first run's compile times are discarded.
- **The degree rule's host path** is not asserted by a test that forces a level above the cap. The unit test checks the
  rule, and the kD = 100 defaults run levels above CI's capacity on the host there, but assert nothing about it
  (self-review).

## Self-review

A subagent (the plan, proposal §10 and §2, the branch) found nothing blocking. It verified:
- the equivalence with the host's calls: levels, skips, regions, re-based rows, planes, degrees, and the blocks formed at
  attach;
- the collectives;
- the transfer formula.

Its should-fixes, taken:
- `check_rotation` asserted only that some level is Rotation's, not that the device's M2L ran; it is now
  `check_translations_launch`, launches against each kind's host fallback, agreed across ranks;
- the docs' nits: the unit tests' doc comments, the region comment, `rotation_level`'s doc, the crate `CLAUDE.md` map.

Not taken: allocating `inputs` only when some translation runs on the device. It costs one buffer of the expansions'
size per FMM.

## Pending runs

None.

## Open questions

None.
