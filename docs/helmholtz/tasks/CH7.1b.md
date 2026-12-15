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

## Pending runs

## Open questions
