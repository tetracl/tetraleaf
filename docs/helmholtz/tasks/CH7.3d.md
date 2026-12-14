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

## Pending runs

## Open questions
