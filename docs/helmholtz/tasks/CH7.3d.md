# CH7.3d The leaf operators on the device

Started 2026-12-14 on `tbetcke/h-ch7-3d`. Roadmap: "CH7.3d The leaf operators on the device. `HelmholtzDevice` runs P2M,
L2P, M2P and P2L by default (`host_fallback` the host's), the host stores' regions per call (CH7.3's decision)." with its
Also (review 2026-12-14, C18: the explicit event list of `host_data`). Proposal: §10 CH7.3; §2 (constraints 1, 2, 4, 8),
§6.5 ("Leaf operators"); the plan to H9.G, decisions 7 and 11 (roadmap). CH7.3 is done with this task (CH7.3a–c ticked).

## Goal

The Helmholtz device operator of CH7.2a runs P2M, L2P, M2P and P2L with CH7.3a–c's kernels
(`tetraleaf_kernels::helmholtz_leaf`) by default, charges and dipoles, on real k, complex k and Yukawa, with each kind's
host operator selectable by `host_fallback`; the multipoles and locals stay in the evaluator's host stores.

## Acceptance (roadmap *Done when*; proposal §10 CH7.3: "against the host operators within error")

"the device FMM against the host's within error and the direct sum's errors kept, P ranks the one-rank device FMM's bits,
on the CPU runtime and CUDA; the kernels' compile time on the first device run stated per backend and capacity."

**The reading, stated before the runs.** Every case below, per backend, per rank count, per vector:

- *Within error*: the device FMM (P2P, P2M, L2P, M2P, P2L on the device) against the host FMM of the same builder,
  relative L2 over every target of every rank (`helmholtz_common::difference`, φ, then ∇φ where gradients are on)
  ≤ 0.01 · e_h, e_h the host FMM's relative L2 error against the direct sum in the same measure (every target, per
  vector; `errors`, `dipole_errors`; the worst vector's e_h bounds the difference of all, which is over every vector).
  The device's departure from the host is at most a hundredth of the method's error. The difference itself is printed
  and reported against CH7.2c's 10⁻¹² (information, not the pass: the leaf kernels' contracts are per term, C = 10, and
  their sums meet the expansions' dynamic range, where P2P's terms did not).
- *The direct sum's errors kept*: |e_d / e_h − 1| ≤ 10⁻³ for φ and ∇φ (CH7.2c's `ERROR_RATIO`, docs/phase4/README.md's
  0.1 %, on every target rather than samples).
- *P ranks*: the device FMM at P ranks bit for bit the one-rank device FMM of the same settings over the union
  (`check_one_rank`): each kernel's output value has one owner and depends on its row's entries in their order alone
  (CH7.3a–c), and the evaluator's stages run in the same order at every rank count. On Grace's CPU runtime, if the
  AArch64 fma split (CH7.5f) breaks it across launch shapes, the crate's 100 u_T relative-L2 rule there
  (`device_common::fma_may_split`) and the record says so.
- *Two evaluations* of one FMM bit for bit.

## Read first

- `tetraleaf-exec/src/helmholtz/device.rs` (CH7.2a's skeleton, CH7.2c's P2P), `helmholtz/fmm.rs` (the attach after step
  8), `tests/helmholtz_device.rs`.
- `tetraleaf-kernels/src/helmholtz_leaf.rs`: `HelmholtzLeafKind`, `HelmholtzLeafLevel`, the four inputs and wrappers,
  `default_layout_for`, `HELMHOLTZ_LEAF_MAX_DEGREE`; the rows and blocks each takes.
- `HelmholtzOperator`'s leaf bodies (`Kernel::{p2m, l2p, p2l, m2p}` and their Yukawa forms, `leaf_degree`, `p`,
  `k_hat`, `Densities::leaf_level`, `skips`): which k̂, s, β, p and q each call uses.
- `tetraleaf-plan`: `LevelLists::{p2m, x, w, l2p}`, `Plan::local_window`, the batches `P2m`, `P2l`, `L2p`, `M2p`, and
  `HostData`'s ten events.
- Laplace's device operator (`tetraleaf-exec/src/device.rs`: `LevelViews`, the box indices, `expand_on_device`,
  `evaluate_on_device`), read only.

## Changes

`tetraleaf-exec` only; no Laplace file (`device.rs`, `fmm.rs`, `driver.rs`, `pipeline.rs`, `operator`) changes.

- `helmholtz/device.rs`:
  - **Views at attach** (`PlanArrays` gains them): per level the P2M view (the plan's `p2m` CSR, rows every box of the
    level), the P2L view (the `x` CSR's rows of the level's local window, re-based, so that row r is box
    `window.start + r`; rows outside the window are empty, asserted), the M2P view (`w`, rows the local leaves) and the
    L2P view (`l2p`, rows the local leaves); the box coordinates of every level (`BoxCoordinates`); per level the
    boxes and the local window, which size one device buffer for the expansions (`expansions`, the largest of a level's
    multipoles, the next level's multipoles and a window's locals).
  - **The four kinds on the device** (each placed `Device` unless `host_fallback` names it), each call as the host's
    level call: none on a pruned level (`HelmholtzOperator::skips`), none without rows or entries, none on a level whose
    leaf degree exceeds `HELMHOLTZ_LEAF_MAX_DEGREE` (510: that level's call runs the host operator, the fallback per
    level; documented, unit-tested on the rule).
    - P2M on level l: upload the level's multipoles (the batch's `LevelSliceMut`, box 0 on), launch
      `helmholtz_p2m`, download them into the batch. k̂ = k r_l in f64 (`Densities::leaf_level`'s product), the
      stored form's `Level::new(k̂, 1)`, p = `leaf_degree(l)`, q = `p(l)`.
    - P2L on level l: upload the window's locals, launch `helmholtz_p2l` (`first_box` the window's start, `box_level`
      l), download them. k̂ = `tables.k_hat(l − 1)` (the X leaves'), `Level::new(k̂, 1/2)`, p = `leaf_degree(l)`, q = `p(l)`.
    - L2P on level l: upload the window's locals (`first_box` its start), launch `helmholtz_l2p` into the device target
      output. k̂ = k r_l, `Level::new(k̂, 1)`, p = `leaf_degree(l)`, q = `p(l)`.
    - M2P on level l: upload level l + 1's multipoles, launch `helmholtz_m2p` into the device target output. k̂ =
      `tables.k_hat(l)`, `Level::new(k̂, 1/2)`, p = `leaf_degree(l + 1)`, q = `p(l + 1)`.
    - `HelmholtzLeafKind`: Yukawa `{ kappa: Im k̂, columns: w }`; else `Complex { k, charges: c, vectors: m,
      multipole_planes }` (the densities'), `source_kind` from the densities; the layout `default_layout_for(info, p,
      source_kind)` per call (CPU runtime a cube of one unit and a tile of one; CUDA 32 units, the tile fitted to the
      shared memory).
  - **`host_data`**: the explicit list of the ten events (C18), each no-op with its reason: `SendSources` (the exchange
    reads the host's source store, which the FMM keeps current), the reductions, `SendMultipoles`, `ReceivedTop`,
    `ReceivedMultipoles`, `SendGlobalLocals`, `ReceivedGlobalLocals` (the expansions live in the evaluator's host
    stores, CH7.3's decision: each device call uploads what it reads). A later kind that keeps expansions on the device
    must then decide each.
  - The module docs: placement, residency (the expansions' regions per call), the transfers per evaluation.
- `helmholtz/operator.rs`: crate-private accessors the device needs (the leaf degree, the level's radius); no change to
  a host body.
- `helmholtz/fmm.rs`: `placement` and the docs of `backend` and `host_fallback`.
- `tetraleaf-exec/CLAUDE.md`: the Helmholtz device path's rules (the four kinds, the per-call regions, the reading of
  the checks) and the feature line.
- No convention, dependency, pin, CI or `tetraleaf-plan` interface change; `helmholtz_device` is already in CI
  (`run-tests-kernels` on the CPU runtime at one rank; `run-tests-mpi` its refusals at 2 and 4).

## Tests that prove it

`tests/helmholtz_device.rs` (one MPI test, `Funneled`), on every device backend compiled in and present (the CPU
runtime; CUDA with `--features cpu,cuda` on locust), at 1 and 2 ranks (CI: 1 rank on the CPU runtime; by hand at 2 and
4 on the M6 and locust):

- **CH7.2a's bit-for-bit checks kept** (every kind on the host, `host_fallback(OperatorKind::ALL)`), unchanged.
- **CH7.2c's checks kept on their placement**: `check_device_p2p` and `check_device_dipoles` name
  `host_fallback([P2m, L2p, M2p, P2l])`, so that they still test P2P alone on the device against 10⁻¹².
- **The leaf kinds on the device** (new `check_device_leaves`, the default placement: P2P and the four kinds on the
  device): against the host FMM by the reading above, two evaluations bit for bit, `reference_output`, the placement,
  the transfers (below), on P ranks the one-rank device FMM bit for bit. Cases: real k (the clusters at kD = 20, p = 8,
  real charges, separate targets: one-plane multipoles; the cube at kD = 1, complex charges, gradients), complex k
  (kD = 20 + 2i, ε = 10⁻³, gradients, rank 0 empty), Yukawa (κD = 1, gradients, rank 0 empty; κD = 30, complex
  charges); 1 and 3 vectors; in release also the cube at kD = 20, ε = 10⁻⁶; the library's defaults at kD = 100 (the
  clusters) and on Yukawa at κD = 30 (pruning on: pruned levels skip the device calls as the host's).
- **Each kind alone on the device** (P2P and one of the four, the others by `host_fallback`), on the cube at kD = 20 + 2i,
  gradients: the same reading, so that a failure names its kind.
- **The stride path and the worst case for "within error"**: the cube at kD = 20 + 2i, ε = 10⁻⁸, real charges,
  gradients, under `PlaneWaveRaise::M2l` (raised levels' leaf operators at p < q; asserted that a level has
  `translation_degree < degree`). The record names the tight tolerance where the device's rounding is largest against
  the method's error; ε = 10⁻⁸ is the tightest of the shared scenarios.
- **Dipoles on the device** (`check_device_dipoles` again, the default placement): dipoles alone and with charges, real
  and complex moments, on real k (clusters kD = 20, cube kD = 1), complex k (kD = 20 + 2i) and Yukawa (κD = 1, κD = 30):
  the reading above with `dipole_errors`, on P ranks the one-rank device FMM bit for bit.
- **The transfers** of the default placement per evaluation: the source store's upload, the zeroing launch, per level
  at most one upload, one launch and one download for each of P2M and P2L, one upload and one launch for each of L2P
  and M2P, one P2P launch, the output's download, on several ranks the ghost tail's upload; one sync per download;
  `placement` of the five kinds `Device`, M2M, M2L and L2L `Host`.
- **The rule of the largest degree** (unit test in `device.rs`): a level above `HELMHOLTZ_LEAF_MAX_DEGREE` takes the host
  operator.

## Checks

`/verify` with this plan, the locust lane: on the M6 `cargo fmt --all`; Clippy of `tetraleaf-exec` without features and
with `cpu,metal`, `cargo check -p tetraleaf-exec --features cuda`, docs with `cpu` and `-D warnings`; `helmholtz_device`
with `cpu` in release at 1 and 2 ranks (correctness, untimed); the crate's unit tests. On locust (`tools/gh200/sync.sh`,
`remote.sh`): `helmholtz_device` with `cpu,cuda` in release at 1, 2 and 4 ranks; Clippy `cpu,cuda`; the workspace checks
(Clippy, `cargo test --workspace` at CI's opt-level 1, docs) and the MPI list at 2 and 4 ranks.

## Machine runs

locust: `helmholtz_device` in release (`RUST_MIN_STACK=8388608`) with `--features cpu,cuda` at 1, 2 and 4 ranks
(correctness). The kernels' compile time on the first device run per backend and capacity: two executables, `--features
cuda` and `--features cpu`, each run once at one rank with `CUBECL_DEBUG_LOG`, summarised by
`tetraleaf-kernels/tools/compile_times.awk` and by kernel name and capacity (a compile time on locust, not a timing of
the method; no timed run on the M6). No other timing (CH7.6).

## Constraints and risks

- Constraint 1: no Laplace path changes; Laplace's outputs unchanged by construction.
- Constraint 2: each kernel deterministic per backend; P ranks against one rank bit for bit (above).
- Constraint 4: nothing complex on the device (planes).
- Constraint 8: f64 only, CPU runtime and CUDA (CH7.2a's refusals unchanged).
- The transfers per call (a level's multipoles or a window's locals up, and down after P2M and P2L) are CH7.3's decision,
  transitional until CH7.1 makes the expansions resident; their cost is CH7.6's to measure, not this task's.
- Risk: the CPU runtime's one-unit cubes on larger trees (the defaults at kD = 100); release only, as CH7.2c.
- Risk: the X view's rows outside the local window must be empty (the plan's statement); asserted at attach.
- No default of the host path changes, so no calibration re-opens (the host's leaf operators, near rules and cost
  model are unchanged; the device placement's costs are CH7.6's).

## Runs

Correctness only; the device − host differences and the error ratios below are the test's own printout (rank 0).

- **The M6** (CPU runtime, release, `--features cpu`): `helmholtz_device` at 1, 2 and 4 ranks (`mpirun --host localhost:6`),
  every check passing, 11.6–14.9 s per launch; after the self-review's fixes again at 1 and 2 ranks (17.1, 17.2 s).
  Clippy of `tetraleaf-exec` without features, with `cpu` and with `cpu,metal`; `check --features cuda`; docs
  `-D warnings` with and without `cpu`; the unit test `the_largest_leaf_degree_on_the_device`.
- **locust** (GH200: the CPU runtime on Grace, CUDA on the H100; idle at the start, load 0.01, GPU 0 %; the driver
  `/data/ucahtbe/logs/ch7-3d/run.sh`, CH7.2c's with this task's paths): the `cuda`-only and `cpu`-only executables once
  each at one rank with `CUBECL_DEBUG_LOG` (34.2 s and 30.1 s), the `cpu,cuda` executable at 1, 2 and 4 ranks (67.8 s at
  one), every check passing on both backends; Clippy of `tetraleaf-exec` with `cpu,cuda` and of the workspace.
  `cargo test --workspace` at CI's opt-level 1 (1741 passed, 0 failed, 120 ignored) and the doctests (184 passed); the MPI
  list at 2 and 4 ranks (36 of 36 launches passed); docs `-D warnings`. After the self-review's fixes, the final tree:
  `helmholtz_device` with `cpu,cuda` at 1 and 2 ranks (62.3, 57.5 s; the raised level 2 with leaf work, one pruned level
  asserted) and Clippy `cpu,cuda`, all passing.

**The acceptance's numbers** (every case of the plan; relative L2 over every target; the errors per vector against the
direct sum over every target; "fraction" the device − host difference over the host's error, the plan's reading):

| | CPU runtime (M6) | CPU runtime (Grace) | CUDA (H100) |
| --- | --- | --- | --- |
| P2P alone: device − host (worst, φ; ∇φ) | 5.6·10⁻¹⁶; 4.2·10⁻¹⁶ | 5.7·10⁻¹⁶; 4.2·10⁻¹⁶ | 5.7·10⁻¹⁶; 4.2·10⁻¹⁶ |
| five kinds: device − host, kD = 100 defaults (φ) | 3.1·10⁻¹¹ | 2.9·10⁻¹¹ | 2.9·10⁻¹¹ |
| five kinds: fraction, kD = 100 defaults | 1.1·10⁻³ | 1.0·10⁻³ | 1.05·10⁻³ |
| five kinds: fraction, every other case (worst) | 8.6·10⁻⁶ | 8.3·10⁻⁶ | 4.2·10⁻⁶ |
| five kinds: \|e_d / e_h − 1\| (worst) | 6.3·10⁻⁶ (kD = 100) | 5.9·10⁻⁶ | 8.4·10⁻⁶ |

against the plan's 10⁻² (fraction) and 10⁻³ (ratio). Every case but kD = 100 puts device − host at 0.4–5.8·10⁻¹⁶ (every backend) with the
leaf operators on the device too, including the stride path at ε = 10⁻⁸ (fraction 3.1·10⁻⁶, host error 9.0·10⁻¹¹; level 2
raised, with leaf work). P ranks: at 2 and 4 every output bit for bit the one-rank device FMM's, on the M6's and Grace's
CPU runtime and on CUDA (the AArch64 fma split did not appear across rank counts; the plan's fallback rule was not needed).
Two evaluations bit for bit everywhere.

**The kD = 100 case, localised.** Each kind alone beside P2P: P2M gives the whole 2.9–3.1·10⁻¹¹, P2L, L2P and M2P each
3.0–3.2·10⁻¹⁶. The host's own two P2M paths (the batched kernels against the per-point reference, `reference_leaves`)
differ by 2.9·10⁻¹¹ (M6) and 3.0·10⁻¹¹ (Grace) on the same case: the device's P2M departs from the host's batched one by
as much as the host's two paths depart from each other. The P2M terms are within their contract (CH7.3a, at most 0.28 of
it); the library's defaults at kD = 100 amplify the multipoles' rounding (the coarse levels' degrees and the diagonal
form) into the output, the same for every P2M path. It is 10⁻³ of the method's error.

**Pruning.** The Yukawa defaults at κD = 30 prune one level of four (asserted). Pruning stops above the coarsest occupied
leaf (`helmholtz::pruning`), so no leaf call has work on a pruned level by construction; the device's skip mirrors the
host's guard and no case can exercise it further.

**The kernels' compile time on the first device run** (CubeCL's log, the first launch of each variant, compilation
included; the whole test's variants, more than one FMM needs; per kernel and comptime capacity, `caps.py` beside the
logs):

| Kernel | Capacity | CUDA (H100): variants, per variant | CPU runtime (Grace): variants, per variant |
| --- | --- | --- | --- |
| P2M | 32 | 10, 0.19–0.54 s | 11 in all, 0.061–0.158 s |
| P2M | 64 | 1, 0.25 s | (in the 11) |
| P2L | 32 | 9, 0.15–0.41 s | 9, 0.057–0.123 s |
| L2P | 32 | 4, 0.19–0.36 s | 5 in all, 0.058–0.116 s |
| L2P | 64 | 1, 0.27 s | (in the 5) |
| M2P | 32 | 4, 0.14–0.30 s | 4, 0.056–0.089 s |
| P2P (charges, dipoles) | — | 7 + 10, 0.040–0.098 s | 7 + 10, 0.036–0.084 s |

47 variants in all, 9.3 s of first launches on CUDA and 3.5 s on Grace. The CPU runtime's log names no comptime values;
its counts per kernel are CUDA's, so its capacities are too. Capacity 64 is the stride case's (ε = 10⁻⁸, degrees 31–62).
One FMM launches one variant per kernel and capacity it reaches (the path, the sources, gradients fixed per FMM): at
capacity 32 at most 0.54 + 0.41 + 0.36 + 0.30 s on CUDA and 0.16 + 0.12 + 0.12 + 0.09 s on Grace for the four leaf
kinds on the first evaluation, plus P2P's (CH7.2c). The variants depend on the capacity, not the degree (CH7.3a), so
the concern of the roadmap's CH7.2 note (a compile per degree) is bounded here by the five capacities; it returns with
the translations (CH7.1, CH7.4).

## Self-review (subagent, 2026-12-14)

Nothing blocking: every device call's k̂, units, degree, stride, path and view checked against the host's level call.
Taken: the pruned case asserted (it only printed); `check_raised` asserts that a raised level holds leaf work; the crate
rule "one sync per evaluation" scoped to Laplace's device path with the Helmholtz exception named; a `debug_assert` that
P2L's `first_box` is the window the view was re-based on; the builder docs' wording; `check_each_kind` on the feature
line. Not taken: `window_rows` returning an error instead of panicking (it states the plan's invariant, as the other
view checks at attach do); `check_transfers` per level and kind rather than in aggregate (the placement check and the
per-kind runs localise a stray transfer). CI's time (#360's run): `helmholtz_device` at one rank on the CPU runtime in
`run-tests-kernels` 37.0 s (16.2 s at CH7.2c), the job 5.0 min of its 40-minute limit; every job green, `run-tests-simd`
skipped by the `changes` job.

## Pending runs

None.

## Open questions

None.
