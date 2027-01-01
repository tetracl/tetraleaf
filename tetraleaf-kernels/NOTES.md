# tetraleaf-kernels

Purpose: every CubeCL (`#[cube]`) kernel of the FMM behind safe wrappers: backend selection and the
f64 capability check, device buffers, data movement, the plan's views on the device, and the
operator kernels of both families (Laplace: P2P, the leaf operators, the grouped translations,
rotation and plane-wave M2L; the Helmholtz family: P2P, the leaf operators, RCR, the diagonal form and
the exponential M2L). Design: docs/design/device-path.md. What each module does, its layouts, contract
and tests are in its module docs; why it was added and what was measured, in its task record
(`docs/phase4/`, `docs/phase4s/`, `docs/phase5/`, `docs/phase6/`, `docs/helmholtz/tasks/<ID>.md`). The
full file before this cut (Helmholtz group I): `git show 311ebdae:tetraleaf-kernels/CLAUDE.md`.

## Map (module: task, tests)
- `device`, `buffer`, `error`: Phase 4 T4 (C4.1); `Device::download_view`, `write_owned` Phase 4S T11
  (C4S.10, spikes/download-path/REPORT.md); `tests/kernels/{round_trip,capability}.rs`. Timing
  windows (`Device::open_window`): T11 (device-path.md §8.3).
- `view`: T5. `movement`: gathers and scatters; `gather_output` Phase 4S T9 (device-path.md §18.4),
  `scatter_columns` Phase 5 T8 (distributed-fmm.md §7.3); `tests/kernels/movement.rs`.
- `p2p` (`P2pLayout`): T6, several vectors Phase 6 T5, dipoles T8d; `tests/kernels/p2p.rs`, `p2p/`.
- `leaf` (`LeafLayout`, p ≤ `MAX_DEGREE` = 20): T7, T5, T8d; `tests/kernels/leaf.rs`, `leaf/`.
- `translate` (grouped M2M, L2L, dense M2L): T8, T9, T12 (`Orientation`), Phase 6 T7 (the fused
  gather, the reduction by chunk, the shared GEMM); files split at CHA.8; `tests/kernels/translate.rs`.
- `rotation` (T10, device-path.md §6.6): `tests/kernels/translate/rotation.rs`.
- `plane_wave` (CH7.5a, CONVENTIONS §3.14; `PlaneWaveScratch::covering` CH7.5b):
  `tests/kernels/translate/plane_wave.rs`. `plane_wave::shared` (CHA.19a): the merge and gather
  kernels, the plan's validation and the scratch of both plane-wave modules.
- `helmholtz_p2p` (CH7.2b1, dipoles CH7.2b2): `tests/kernels/p2p/helmholtz.rs`, `helmholtz/dipoles.rs`.
- `helmholtz_leaf` (CH7.3a P2M, L2P; CH7.3b P2L, M2P; CH7.3c dipoles): `tests/kernels/leaf/helmholtz*`.
- `helmholtz_rcr` (CH7.1a): `tests/kernels/translate/helmholtz_rcr.rs`.
- `helmholtz_diagonal` (CH7.4a): `tests/kernels/translate/helmholtz_diagonal.rs`.
- `helmholtz_plane_wave` (CH7.5d1): `tests/kernels/translate/helmholtz_plane_wave.rs`.

## Rules
- Read docs/CONVENTIONS.md before changing any formula; never change a convention here.
  Device kernels follow §3.13, "Device kernels".
- Views are uploaded from plain `u32` arrays in the layout of the plan's `Csr` and `GroupedCsr` (no
  `tetraleaf-plan` dependency), validated on the host, one `IndexBuffer` per array (its bound covers
  the whole buffer); a malformed view panics.
- `Device::download_view` owns CubeCL's host buffer (no `unsafe`, `download`'s counters, checks and
  errors); `write_owned` skips `write`'s copy with `write`'s counters. Drop a view before the next
  download (held across one, CubeCL's host pool keeps a second buffer).
- With `CUBECL_DEBUG_LOG` on, a failed launch panics in the launch itself (CubeCL's design); a test of
  a launch error accepts that panic and no other.
- The output gather converts each value to f64, divides by its leaf's f64 scale and rounds once to T:
  bit for bit tetraleaf-exec's host pass where the device divides f64 correctly. It needs f64 and
  refuses without it (Metal). Never fuse the scaling, multiply by a reciprocal or divide in f32.
- The column scatter is an assignment (a received −0.0 stays −0.0), its indices distinct per launch
  (checked in debug builds).
- P2P: one launch per level call, two layouts of one formulation (`Cube`, `Plane`; the CPU runtime's
  `Cpu` went at Helmholtz CHA.19); every layout adds each target's sources in near-row and point order
  from the value in the output, so every test runs on every layout. Frames in integer arithmetic. Do not
  change the formulation, tile structure or order without a sign-off; report a faster variant instead.
- Laplace's leaf operators follow `tetraleaf_math::harmonics` and `tetraleaf_ref::leaf` operation for
  operation, in their order; frames as (u − ĉ) · 2^k, exact; every output's contributions in the
  plan's order. Bit identity with the host does not apply (contraction, T3 rule 6): operator bounds.
- Several charge vectors: the one-vector grid repeated along z, the cube at z = v running the
  one-vector kernel on vector v, so vector v of every output equals the one-vector launch bit for bit
  on every layout. The grouped translations and rotation M2L take m columns per box from exec.
- Laplace's dipoles: P2P runs kernels of its own (the charge kernels unchanged), per source leaf its
  charges first, then its moments staged as ŷ and r̂ d̂, never r⁻⁵; P2M and P2L take comptime flags
  with the charge path's operations unchanged; dipoles with one vector (asserted).
- The Helmholtz P2P (`helmholtz_p2p`): GPU layouts only (`Cpu` refused), f32 and f64 (f32 since
  CH7.7), CubeCL's `sin`, `cos`, `exp`; dipoles a kernel of their own, per entry the charges then the
  moments. Do not change the formulation or the order without a sign-off.
- The Helmholtz leaf operators (`helmholtz_leaf`): `tetraleaf_math`'s routines restated in the kernel,
  the degree a run-time scalar within comptime `CAPACITIES` (refused above 510), `Cube` only, f32 and
  f64 (CH7.7: f32's τ and rescale, as `tetraleaf_math`'s); dipoles per entry after the charges. Do not
  change the arithmetic or the order without a sign-off.
- `helmholtz_rcr`, `helmholtz_diagonal`, `helmholtz_plane_wave` restate tetraleaf-tables' steps on the
  tables' own values handed over by tetraleaf-exec (no `tetraleaf-tables` dependency): `Cube` only, f32 and
  f64, refused where shared memory does not fit (`rcr_max_degree`, `helmholtz_plane_wave_max_degree`).
  Do not change the order of a step without a sign-off.
- The diagonal form's GEMM: `fma` with k ascending; its scatter adds into distinct boxes; every GEMM
  launch checks its descriptors against the operands, and a pairs view panics on transfers that lack
  one of its classes. The Helmholtz exponential M2L: every term an explicit `fma` in the host's order;
  its merge, gather, validation and scratch Laplace's (`plane_wave::shared`, CHA.19a), each module's
  checks and messages its own; a change there is a change to both families (bits and D9).
- Grouped translations: structure (B) of device-path.md §6.4; (A) (`PerGroupPlan`) is the bit-for-bit
  test reference. The hand-written GEMM: one accumulator per output from zero, `fma` with k ascending,
  stored once (bit for bit a host `mul_add` loop); chunks, layouts and orientations never change its
  bits. Do not change the summation order without a sign-off.
- The library GEMM (`GemmPolicy::Auto`, f32, p ≥ 8, GPU only) only if a probe launch of every chunk
  shape succeeds at build and the input-precision guard passes (T kept at every stage; a CMMA form
  with T operands registered); else the hand-written kernel, decided at build by shape alone.
- Coefficient-major orientation is not registered by tetraleaf-exec (slower on Metal f32); keep it
  tested. `tetraleaf_kernels::VERSION` keys the tuning cache.
- Phase 6 T7's options (fused gather, `Reduction::ByChunk`, `GemmLayout::Shared`) each keep one
  accumulator per output, `fma` with k ascending and the reduction's row order (Phase 4's bits). A
  library plan keeps the separate gather; coefficient-major refuses the fused one.
- `GemmLayout::Shared`: load loops over `UNROLLED_LOADS` (32) per unit stay rolled.
- Rotation M2L repeats `ShiftTables::apply` step for step, an explicit `fma` per term in the host's
  order (bit for bit a host `mul_add` replica, not `RotationTables::m2l`), on the tables' storage
  unconverted. Do not change the step order or the device table layout without a sign-off.
- Laplace's plane-wave M2L: one owner per output, each chain in its host function's order, bit for
  bit a host `mul_add` replica of every step; local items' columns distinct (checked), a frame with
  neither incoming block skipped. Do not change the step order or table layout without a sign-off.
- Timing windows wrap `profile_start`/`profile_end`; a window without a launch gives `None` on every
  backend; a window on Metal, or not timed on the device, counts two syncs, and windows cannot nest on
  Metal (ADR-0003). Never call CubeCL's `profile` closure form,
  autotune or throughput measurement.
- Generic over `DeviceFloat` (f32, f64) and comptime parameters; a kernel's float scalar is `F`, formed in
  f64 on the host and rounded once (`DeviceFloat::round_from`), never an `f64` argument (MSL has no double:
  Metal refused the Helmholtz kernels until CH7.7); the backend is a run-time value
  (`BackendKind`, `Device`), never an `R: Runtime` parameter. Every kernel runs on every runtime,
  layouts per backend from `DeviceInfo`. No allocation per launch; buffers are allocated at build.
- `unsafe` only for CubeCL launches (`launch_unchecked`) and buffer views (`BufferArg::from_raw_parts`),
  each with a `// SAFETY:` comment naming the bounds the wrapper checked (`unsafe_op_in_unsafe_fn` and
  `clippy::undocumented_unsafe_blocks` denied). Every public function is safe and checks on the host.
- Backend coverage: every runtime test prints its device and a closing "backends run: …; not run: …"
  line (`tests/kernels/common.rs`, `tests_on!`). A report lists the backends that ran, from the test
  output, and never reports one that did not run as passing.
- Determinism: each output value has one owning unit per launch, which loads it, adds in the target's
  row order and stores it (split rows give the same bits). No atomics; reductions in a fixed order;
  scatters with distinct indices per launch. No strategy chosen per call (never `Strategy::Auto`), and
  every launch from the thread that owns the `Device`.
- Arithmetic (§3.13, spikes/device-arith/REPORT.md): assume only what §3.13 lists (any `a · b ± c` may
  fuse: write `fma` where the result must be pinned); no compensated summation, no `x − x` or `x + 0.0`
  tricks, nothing on the sign of a zero; bit identity with host loops only where §3.13 rule 6 allows.
- P2P: ŷ = `fma(r̂, u_s, ĉ)`, `inverse_sqrt` without a Newton step, masking by compare and select.
- Identities are bit for bit on every backend (`assert_same`; CH7.5f's `fma_may_split` allowance for
  the AArch64 CPU runtime went with it at Helmholtz CHA.19).
- Kernel tests build and run without MPI; one `Device` per backend per test process
  (`tests/kernels/common.rs`); few comptime variants per test, column sizes (p + 1)² for p ∈ {0, 3,
  8, 20}.
- Test budget: the runtime tests run on CUDA (`--features cuda -- --include-ignored`, dps31 or locust)
  and Metal (`--features metal -- --ignored`, the M6); no CI job runs them (Helmholtz CHA.19), the
  device checks are in `AGENTS.md`. Larger shapes and sweeps `#[ignore]`; a sweep skips and names a
  layout the device refuses at its degree. Without features it builds and passes in seconds.
- Compile times: `CUBECL_DEBUG_LOG=<file> cargo test -p tetraleaf-kernels --features cuda --release
  -q`, then `awk -f tetraleaf-kernels/tools/compile_times.awk <file>`.
- CubeCL features: the workspace entries set `default-features = false`; with `metal` CubeCL's
  `persistence` is on regardless (an empty `target/environment/default.db`, accepted, device-path.md
  §3.4). Never enable `[compilation] cache`; run `cargo tree -p tetraleaf-kernels -e features
  --features <backend>` after any dependency change.
- Never read an environment variable to choose a backend or device. CubeCL's own variables
  (`CUBECL_DEBUG_LOG`) and `cubecl.toml` are documented, not set.
- Sandbox (macOS): the `cuda` feature's `tracel-llvm` bundle (`~/.cache/tracel/`, `~/Library/Application
  Support/tracel/`; CubeCL's NVPTX compiler) works sandboxed; Metal fails inside it: build with `cargo build --tests -p
  tetraleaf-kernels --release --features metal`, run the Metal tests outside it, and say so.
- Before finishing:
  - `cargo clippy -p tetraleaf-kernels --all-targets -- -D warnings` and the same with
    `--features metal` and with `--features cuda`;
  - `cargo test -p tetraleaf-kernels`, and on dps31 or locust `cargo test -p tetraleaf-kernels
    --release --features cuda -- --include-ignored --show-output`;
  - by hand on the development Mac: `cargo test -p tetraleaf-kernels --release --features metal --
    --ignored --show-output`;
  - `cargo doc -p tetraleaf-kernels --no-deps`.

## CUDA (Phase 4S)
Measurements (device facts, test counts and times, the CUDA defaults' timings): device-path.md §18.
- Running: outside the sandbox, `tools/gh200/sync.sh`, then `tools/gh200/remote.sh 'cargo test -p
  tetraleaf-kernels --release --features cuda -- --include-ignored --show-output'`. dps31
  (`tools/dps31/`) runs the same for correctness only, never timings.
- Clippy with `--features cuda`. CUDA tests are `#[ignore = "CUDA: run by hand on locust"]`,
  registered with `tests_on!(cuda: …)`: Metal's list plus every f64 test and the property tests.
- `GPU_MAX_CUBES` stays 65,535 on every backend (lifting it on CUDA was slower, Phase 4S T7).
- CUDA's defaults (`CUDA_CUBE_UNITS`, `CUDA_LEAF_UNITS`, `CUDA_GEMM_*`, `CUDA_SCRATCH_BYTES`) are
  existing layouts parameterised, tested on every backend; Metal keeps its own.
- f32 library GEMM: CUDA registers no CMMA form with f32 operands, so the input-precision guard
  (`registers_cmma`, `src/translate/call.rs`) rejects the TF32 probe and the hand-written kernel runs
  (`docs/design/cubecl-upstream.md` entry 4).
- Do not read `PLANE_POS`; derive it from `UNIT_POS` in a 1-D cube (it was not lowered for NVPTX before
  0.11.0; moving back to the builtin is a separate change).
- Every bit-for-bit test holds on CUDA in f32 and f64, and every operator within the Phase 4 bounds.

## Allowed dependencies
cubecl, cubek-matmul, cubek-std (the pinned workspace entries), tetraleaf-math, thiserror;
dev-dependencies: tetraleaf-ref, tetraleaf-tables, proptest. No MPI, no tetraleaf-plan, no
rayon. Anything else needs asking first.

Optional, behind the feature `tetrabridge` (off by default, ADR-0002): tetrabridge, pinned by its
full git revision. Its rule for a new revision is ADR-0004: a pull request of its own, and CubeCL
moves in Tetrabridge first. It shares the one CubeCL of the workspace and takes it with
`default-features = false`, so it does not turn on CubeCL's `persistence`. `tests/m2.rs`
(`m2_dependency_isolation`, on the host) checks this, and that `llvm-sys` stays below 231.0.6, which
does not compile with the CUDA backend of CubeCL 0.11.4:
`cargo test -p tetraleaf-kernels --features tetrabridge --test m2`.

## Test oracle
Plain host loops (buffers, zeroing, gather, scatter), bit for bit; `tetraleaf-ref`
(`direct`, `leaf`, `p2p`), `tetraleaf-math` and `tetraleaf-tables` (`MatrixSet::apply`,
`RotationTables`; for rotation M2L also a host `mul_add` replica of the kernel, bit for
bit; for plane-wave M2L a host `mul_add` replica of every step bit for bit, and
`tetraleaf_tables::plane_wave`'s functions and `PlaneWaveTables::m2l` per pair to rounding)
for the operator kernels, at the canonical frames, levels 2, 9 and 16 of a dyadic
domain. The Helmholtz kernels: `tetraleaf_ref::helmholtz` and tetraleaf-tables' Helmholtz steps
within their contracts (C = 10), and host `mul_add` replicas bit for bit.
