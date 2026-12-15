# CH7.1a The device RCR kernels: M2M, L2L and Rotation's M2L

Started 2026-12-15 on `tbetcke/h-ch7-1`. Roadmap: "CH7.1 Rotation and translation kernels on complex planes. Real
coaxial steps of M2M and L2L, the complex (S|R) step of the M2L, the stacked GEMM where Dense applies. *Done when:*
device output within the host's error", split here into CH7.1a–c. Proposal: §10 CH7.1; §2 (constraints 1, 2, 4, 5, 6,
8); §5.2, §5.3 (Rotation), §6.5 ("Split planes, real kernels", "Rotation and coaxial kernels"); the plan to H9.G,
decisions 7 and 11 (roadmap).

## The split and the residency (the user, 2026-12-15)

Asked before the plan, with CH7.1's size and H7's date (2026-12-18):

- **Split** ("a, b; c after CH7.4"): CH7.1a the kernels (this task); CH7.1b their wiring into `HelmholtzDevice` (M2M,
  L2L and the Rotation levels' M2L on the device by default; CH7.1 then done for CH7.4's and CH7.5d's *Needs*);
  CH7.1c the stacked GEMM of the Batched and Dense levels, after CH7.4 and before H7.G, on the priority list.
- **Residency** ("Keep per-call regions (Recommended)"): CH7.3's decision holds for CH7.1. The expansions stay in the
  evaluator's host stores, each device call uploads the region it reads or adds into and downloads what it wrote, so
  every exchange of several ranks runs on the host stores (no mirror, no refusal). The expansions resident on the
  device, with the exchanges mirrored (Laplace's Phase 5 T8), are a new task off the list (CH7.8), its need read from
  CH7.6's transfers.

## Goal

`tetraleaf-kernels` gains the device level calls of the Helmholtz family's RCR translations (rotate, coaxial step,
rotate back), for M2M, L2L and Rotation's M2L, on real k, complex k and Yukawa, in f64, each a restatement of
`tetraleaf_tables::helmholtz::HelmholtzTables::{m2m, l2l, m2l}` within a stated contract; `tetraleaf-tables` gains the
read-only arrays the kernels upload.

## Acceptance (proposal §10 CH7.1, verbatim, and this sub-task's reading)

"device output within the host's error". CH7.1a is the kernels against the host's level operators, per output value;
the FMM's error (the device FMM against the host's and the direct sum) is CH7.1b's.

**The contract, stated before the runs.** For every output value i of a level call (every slot of every plane of
every vector of every row):

  |d_i − h_i| ≤ C · (p + 1) · u · A_i,  C = 10, u = 2⁻⁵³, p = max(p_in, p_out),

d the device output, h the host's (`HelmholtzTables::{m2m, l2l, m2l}` applied entry by entry in the row's order,
adding into the same initial output), A the magnitude chain: the same five steps on absolute values (|x|, the
rotations' |cos mφ| and |sin mφ|, the blocks' and the coaxial coefficients' absolute values, the complex products as
|re| |x_r| + |im| |x_i|), summed over the row's entries, plus |the initial output|. Each of the five steps has at most
p + 1 terms per sum, or a phase recursion of at most p steps, in both computations; C = 10 covers the two (5 · 2) with
the depth (p + 1). The ratio max_i |d_i − h_i| / ((p + 1) u A_i) is reported per case and backend (the contract allows
10). A covers Yukawa's cancellation under strong damping (the output far below the terms) without a relative measure.

Besides the contract, bit for bit on every backend (CUDA; on the AArch64 CPU runtime within `SPLIT_ULPS` where the fma
split of CH7.5f, cubecl #1833, applies, as CH7.3a–c): two launches; a launch over a row range against the whole
view's rows; vector v of m vectors against the one-vector launch; the layouts (units per cube) against each other.

## Read first

- `tetraleaf-tables/src/helmholtz.rs`: `translate` (the three steps), `rotate_z`, `apply_y`, `Shift::row`, `octants`,
  `offsets`, `m2l_angles`, `Blocks` (stored, or per call by `tetraleaf_math::orthonormal::rotation::y_blocks`).
- `tetraleaf-kernels/src/rotation.rs` (Laplace's device Rotation M2L: the cube layout, ownership by slot, the steps in
  shared memory), `helmholtz_leaf.rs` (comptime capacities, `default_layout_for`, the f64 refusal, the single-body
  `#[comptime]` form of review 2026-11-24, L9), `view.rs` (`GroupedView`).
- CONVENTIONS §3.6 (layout), §3.13 ("Device kernels"), §3.15 ("Rotations", "Coaxial translations", "Yukawa's real
  form").
- `tetraleaf-plan`: `M2m::children` (`Children`: row a parent, entries its children by octant), `L2l::parents`
  (`Parents`: row a child, entry its parent and octant), `M2l::pairs` (`VList`: row a target, entries (source, d) by d).

## Changes

### `tetraleaf-tables` (the Helmholtz module only; read-only)

`helmholtz::device` (new public module, the arrays of a level's RCR translations for a device, as CH7.5a's
`PlaneWaveTables` accessors were for Laplace's waves; no table, build or application changes):

- `HelmholtzTables::coaxial(step) -> CoaxialArrays<'_, T>` for `RcrStep::{M2m(l), L2l(l), M2l(l, distance)}`: p_in,
  p_out, the order starts, the real parts and the imaginary parts (empty for a real step), in `Shift`'s row layout.
- `HelmholtzTables::octant_geometry(o) -> (cos φ, sin φ, polar key)` (M2M's shift −s_o; L2L's is the opposite angle
  and azimuth, documented), `pair_blocks(l, key) -> &[T]`.
- `HelmholtzTables::m2l_geometry(d) -> (distance, angle, cos φ, sin φ)`, `m2l_angle(angle) -> (cos θ, sin θ)`,
  `m2l_blocks(l, angle) -> Option<&[T]>` (the stored set, `None` where the level forms them per call; the device then
  forms them with `y_blocks` from `m2l_angle`, as `translate` does).
- A test (`tests/helmholtz/device_arrays.rs`): the three steps restated from these arrays in `translate`'s order of
  operations reproduce `m2m`, `l2l` and `m2l` bit for bit (real k, complex k, Yukawa; one and two planes; stored and
  per-call blocks; a raised level, p_l < q_l), so the arrays are the application's.

### `tetraleaf-kernels`: `helmholtz_rcr` (new module)

- `HelmholtzRcrTables::upload(device, arrays)`: a level call's tables in four buffers: the coaxial steps (one for
  M2M and L2L; the level's 15 distances for M2L), the block sets (the two octant sets; or the M2L angles' sets, stored
  or formed on the host by `y_blocks`), and per selector (octant o, or offset d) the step, the block set and
  (cos φ, sin φ). One upload per level and kind; CH7.1b keeps them for the FMM's life.
- `HelmholtzRcrKind`: `Real { planes }` (real k's M2M and L2L, and Yukawa's every step, one plane: each plane apart),
  `Complex { in_planes }` (complex k's M2M and L2L, and every M2L but Yukawa's: in_planes 1 for real k with real
  charges, 2 else; out 2).
- `helmholtz_rcr(device, layout, inputs, output)`: one launch per level call. The view a `GroupedView` (row: the
  output box `first_out + r`; entries (input box, selector) in the row's order); the input expansions by box index
  from `first_in` (the plan's slices); m vectors, each of the kind's planes at stride degree q_in and q_out, the step
  reading degrees ≤ p_in and filling ≤ p_out (raised levels). Per row and vector the owner units start their
  accumulators from the output, and per entry: z by −φ (the phase recursion as `rotate_z`), the transposed y-block, the
  coaxial step per order (real per plane, or the complex product of the parts), the y-block, z by φ; the accumulators
  add each entry's value (the host's `local[i] + y[i]`) and are stored once per row and vector.
- Layout: `RcrLayout::Cube { units }`, one cube per row, unit u owning slots u, u + U, …; two working vectors per
  plane in shared memory (the rotated input, the shifted output), `sync_cube` after each step. Comptime: the kind's
  planes, real or complex, and the slots per unit (a capacity, not the degree: one compile per capacity and kind).
  `default_layout_for(info, p, kind)`: U = (p + 1)² rounded up to the plane size, capped by the device's units per
  cube (on the CPU runtime one unit, CH7.3d's rule: a multi-unit cube spins there). Shared memory 2 · planes ·
  (p + 1)² values: a call whose degree does not fit is refused (`KernelError`), and `rcr_max_degree(info, kind)` names
  the largest degree that fits (CI's 32 kB: p = 31 with two planes; the H100's 227 KB: p = 84), so CH7.1b can put a
  level above it on the host.
- Explicit `fma` chains in the host's order (columns ascending in a y-block row, input degrees ascending in the coaxial
  step, the complex product as re·x_r − im·x_i then re·x_i + im·x_r); no atomics; f64 only (f32 refused, CH7.7);
  `Device::check_f64`-style refusal as the other Helmholtz kernels.
- Module docs: what a call computes, storage, the contract, the layout and its limits, order and determinism.
- `tetraleaf-kernels/CLAUDE.md`: the module's line in the map and its checks.

No `tetraleaf-exec` change (CH7.1b). No convention, dependency, pin, CI or `tetraleaf-plan` change.

## Tests that prove it

`tetraleaf-kernels/tests/kernels/translate/helmholtz_rcr.rs` (the kernels' test tree), on every backend compiled in
(the CPU runtime in CI; CUDA on locust with `--features cpu,cuda`), f64, against `HelmholtzTables` built in the test
(`tetraleaf-kernels` dev-depends on `tetraleaf-tables` already, CH7.5a):

- **The contract above**, per kind and operator:
  - M2M, L2L: real k (kD = 20: real shifts, one and two planes), complex k (kD = 20 + 2i, complex shifts), Yukawa
    (κD = 1 and 30), on levels 2–5 of a full level and an adaptive one (rows with fewer than 8 children, empty rows);
  - M2L: the same wavenumbers, all 316 offsets on a level with every V pair (a 8 × 8 × 8 level's interior), stored and
    per-call blocks, in_planes 1 and 2;
  - degrees: p = 3, 8, 16 and 31 (CI's capacity), on CUDA also 48 and 84 (the H100's capacity); p_in ≠ p_out (M2M
    from p_{l+1} to q_l, L2L from q_l to p_{l+1}, as a tree's levels give them) and a raised level (p < q stride);
  - vectors m = 1 and 3.
- **The worst case of the record**: Yukawa's M2L under strong damping (κD = 30 on level 2: the output about e^{−κ(|t| −
  2a)} of the input, the coaxial sum cancelling; `tetraleaf-tables`' `yukawa.rs` names it) and complex k's M2L at the
  top of the f64 range of `helmholtz::range` (the largest p that `check` admits on level 2 at kD = 100): the contract
  holds through A.
- **Identities** (bit for bit; `SPLIT_ULPS` on the AArch64 CPU runtime): two launches; row ranges (a view's rows in
  two launches against one); vector v against the one-vector launch; units per cube 32 against the default; the
  output added into a non-zero initial output against zero plus the add.
- **Refusals and panics**: f32, a degree above the capacity, a view's entry past the input, a selector past the tables,
  mismatched lengths.
- **Compile time**: the first launch per variant printed (`CUBECL_DEBUG_LOG` with `compile_times.awk` on locust, CUDA
  and Grace's CPU runtime), stated in the record per backend, kind and capacity (a compile time, not a timing).

## Checks

`/verify` for the locust lane: on the M6 `cargo fmt --all`; Clippy of `tetraleaf-tables` and of `tetraleaf-kernels`
without features, with `cpu` and with `cpu,metal`; `cargo check -p tetraleaf-kernels --features cuda`; the tables'
tests; the kernels' new tests with `cpu` in release; docs with `-D warnings`. On locust (`tools/gh200/sync.sh`,
`remote.sh`): the kernels' tests with `cpu,cuda` in release and the ignored ones, Clippy `cpu,cuda`, the workspace's
Clippy, `cargo test --workspace` at CI's opt-level 1 and the doctests.

## Machine runs

locust: the new tests with `cpu,cuda` (correctness), and once with `CUBECL_DEBUG_LOG` for the compile times. No
timing (CH7.6).

## Constraints and risks

- **Constraint 1**: no Laplace path; `tetraleaf-tables`' change is read-only accessors in the Helmholtz module, no
  table's bits change (`print_the_hashes` before and after, recorded). Laplace's `rotation.rs` is read, not changed.
- **Constraint 2**: each output value one owner's, its entries in row order: the launch shape changes no bit.
- **Constraint 4**: planes; the complex product in real arithmetic. **Constraint 5**: the tables in f64 on the host,
  rounded by the host build; the device uploads them as they are. **Constraint 6**: the host tables the oracle (pinned
  to `rcr` by `tetraleaf-tables`' tests). **Constraint 8**: f64 on CUDA and the CPU runtime.
- **Risk**: shared memory bounds the degree (above). The Helmholtz levels that run Rotation in the defaults have p of
  7–38 on low-frequency levels (proposal §5.3); higher degrees are the diagonal form's levels (CH7.4) and their failing
  classes. CH7.1b states which levels fall to the host on each backend.
- **Risk**: per-call blocks on the device: a level without stored blocks needs its 49 angle sets formed on the host
  and uploaded (about 2/3 p³ values each, 16 MB at p = 30). CH7.1b's budget decides; this task's tests cover both
  sources of blocks.
- No default of the host path changes, so no calibration re-opens.

## Results

Final tree b64819fb. The worst ratio |d − h| / ((p + 1) u A) over every value of every case (the contract allows C = 10),
from the tests' printed lines (locust: `/data/ucahtbe/fmm/runs/ch7-1a/final/rcr-{cpu,cuda}.log`):

| Test | CPU runtime (M6) | CPU runtime (Grace) | CUDA (H100) |
| --- | ---: | ---: | ---: |
| M2M and L2L, levels 2–4, every wavenumber, raised level | 0.596 | 0.596 | 0.596 |
| M2M and L2L at q = 16, 31 (CUDA also 48, 84), child two degrees below | 0.106 | 0.106 | 0.106 |
| M2L, 316 offsets, q = 3, 8, 16, 31 (CUDA also 48, 84), stored and per-call blocks | 0.674 | 0.674 | 0.674 |
| At f64's range: translations at q = 41 (at most the capacity), M2L at the capacity below the M2L limit 86–87 | 0.074 (q = 41, 47) | 0.101 (q = 31) | 0.099 (q = 41, 84) |

The worst values are at small p, where the contract's factor p + 1 is small: on CUDA the M2L's worst falls from 0.674 at
q = 3 to 0.423 (8), 0.195 (16), 0.107 (31), 0.058 (48) and 0.043 (84); the translations at q = 84 at most 0.022. Yukawa's
M2L at κD = 30, the record's cancelling case, is the 0.674 (q = 3); the contract holds through A there.

**Identities**: two launches, a split by rows, vector v of three against the one-vector launch, and 7 units (CI's CPU runtime: 4, its most) against the
default, bit for bit on CUDA and on both CPU runtimes (no value under `fma_may_split` on Grace or the M6), on complex k,
real k with one and two planes, and Yukawa. **The arrays**: the three steps restated from
`tetraleaf_tables::helmholtz::device`'s arrays give `HelmholtzTables::{m2m, l2l, m2l}` bit for bit. **The test catches a
defect**: with the sign of the z-rotation's −m slot flipped the M2L test fails at its first case by 1.8·10¹² of the
contract (checked by hand on the M6, then restored).

**Capacity** (`rcr_max_degree`): the complex path to 31 on CI's 32 kB (the CPU runtime's shared memory is its L1d), 31 on
Grace, 47 on the M6 (the range test's "below 32" and "below 48"), 84 on the H100; the real path to 31 on CI and 119 on the H100 (the unit
test's figures). The M2L tables' f64 limit lies at 86–87 for every
k̂₂ ≤ 10⁻² (`range::m2l_limit`), so the device's capacity binds first everywhere; the translations' limit (41 at
k̂₂ = 10⁻⁸) is within the capacities of the M6 and the H100, not of CI or Grace (31).

**Compile time** (the first launch of each variant, compilation included; `CUBECL_DEBUG_LOG` and
`compile_times.awk`, one test thread per backend on locust): CUDA 27 variants, 0.09–1.44 s each, 13.1 s in all; Grace's
CPU runtime 16 variants, 0.09–0.41 s, 2.4 s in all. A variant is (path, input planes, capacity, units): one compile per
capacity, not per degree; the larger capacities compile longest. CH7.1b states it per backend and degree on the first
device FMM.

**Constraint 1**: `tests/helmholtz/parts.rs`' ignored `print_the_hashes` gives the same eleven hashes on `main` (c468452e)
and the branch on the M6 (the accessors read, never build).

## Checks run

- **The M6**: `cargo fmt --all`; Clippy of `tetraleaf-tables` and of `tetraleaf-kernels` without features and with
  `cpu,metal`; `cargo check -p tetraleaf-kernels --features cuda`; docs of both with `-D warnings`; `cargo test -p
  tetraleaf-tables` (debug: 238 + 39 + 24 + 18 passed); `cargo test -p tetraleaf-kernels` (no features) and with `cpu` in
  release (118 passed, on 877534b1; the RCR tests again on b64819fb, 6 of 6); `print_the_hashes` on both trees.
- **locust** (877534b1, `/data/ucahtbe/fmm/runs/ch7-1a/`): the RCR tests with `cpu,cuda` and `--include-ignored` (8 of 8);
  `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored` (277 passed); Clippy of the kernels
  with `cpu,cuda` and of the workspace; `cargo test -p tetraleaf-tables --release` (385 passed); `cargo test --workspace`
  at CI's opt-level 1 (1748 passed, 120 ignored); the doctests (184 passed). On b64819fb (`final/`): the RCR tests per
  backend (6 of 6 each) and Clippy with `cpu,cuda`.
- Not run: the MPI list (no MPI crate changed; CI's `run-tests-mpi`), Metal (f64 only).

## Deviations

- **The identity "into a non-zero output against zero plus the add"** is not an identity: the owner starts from the
  output and adds each entry, so (X + y₁) + y₂ ≠ ((0 + y₁) + y₂) + X in general. The contract covers the non-zero initial
  output instead (every case starts from random outputs).
- **M2M and L2L on levels 2–4**, not 2–5: level 5 would be 32,768 parents per call; the levels' work is the same per
  entry, and the high-degree cases (q to 84) run at levels 1 and 2.
- **The worst case at f64's range**: the plan named complex k's M2L at the range's top at kD = 100. At kD = 100 level 2 is
  not a recursion level, and the M2L tables' limit is 86–87 at small k̂ (above every capacity), so the test runs the M2L
  at the largest capacity below it (84 on the H100, three degrees below), and adds the translations at their own limit
  (q = 41 at k̂₂ = 10⁻⁸), which the M6 and the H100 take (CI and Grace stop at 31).
- **Added after the self-review**: the high-degree translations, the identities on Yukawa and one plane, four refusals,
  and the kernel's skip of an entry below the input slice (below).

## Self-review

A subagent (the plan, proposal §10 and §2, the branch) found one blocking defect: the wrapper checked the plan against the
view by their counts only, and the plan's smallest source came from the plan's own arrays, so a plan of another view of the
same shape could let `sources[e] − first_input` underflow and read out of bounds from a safe function. Fixed: the kernel
skips an entry below the input slice (the entry is the cube's, so every unit skips it alike), and the SAFETY comment states
it. Its should-fixes taken: the high-degree M2M and L2L (q to 84), the refusals of no vector, a stride below the step, more
groups than the tables, the input's start with an input of the right length; the module docs on the complex step's
re-association (each term's two products added in turn, not the rounded complex product); the 32-bit checks of the
tables and the vectors against the cubes along z; no `DeviceInfo` clone in the wrapper. Its other notes are in the
deviations above.

## CI

The first CI run (#362) failed `run-tests-kernels` on the identities: the test named 7 units per cube and CI's CPU runtime
allows 4 (its cores). The test now takes 7 or the device's most, skipping the comparison where that is the default.

## Pending runs

None.

## Open questions

None.
