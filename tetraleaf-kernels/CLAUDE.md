# tetraleaf-kernels

Purpose: every CubeCL (`#[cube]`) kernel of the FMM behind safe wrappers: backend
selection and the f64 capability check, device buffers, the data movement primitives,
the plan's views on the device (`view`, from T5), and (from T6) the operator kernels:
P2P (`p2p`, T6), the leaf operators P2M, L2P, P2L and M2P (`leaf`, T7), the grouped
translations M2M and L2L (`translate`, T8), dense M2L (`translate`, T9) and rotation M2L
(`rotation`, T10) (docs/design/device-path.md §3.1), (Phase 4S T9) the output pass of
`tetraleaf-exec` on the device (`movement::gather_output`), and (Phase 5 T8) the scatter of
an exchange's packed receive buffer (`movement::scatter_columns`), and (Helmholtz CH7.5a)
Laplace's plane-wave M2L, merge and shift (`plane_wave`).
Phase and components: Phase 4, C4.1 (T4, T5), C4.2–C4.6 (T6–T10) and the timing windows
of C4.8 (T11) in docs/phase4/; Phase 4S, C4S.8 (T9) and C4S.10 (T11: transfers without a
host copy) in docs/phase4s/; Phase 5, C5.2's device-resident ghost buffers (T8) in
docs/phase5/; Phase 6, C6.3 (T5: several charge vectors in the leaf operators, P2P and the
output gather) and C6.1 (T7: the fused gather, the reduction by chunk and the shared-memory
GEMM of the grouped translations) and C6.4 (T8d: dipole sources in P2P, P2M and P2L);
Helmholtz CH7.5a (docs/helmholtz/tasks/CH7.5a.md: the plane-wave kernels, which CH7.5b
runs in `tetraleaf-exec` and CH7.5c measures); Helmholtz CH7.2b1 and CH7.2b2 (the Helmholtz and
Yukawa P2P, `helmholtz_p2p`, for charges and dipoles); Helmholtz CH7.3a, CH7.3b and CH7.3c (the Helmholtz and Yukawa
P2M, L2P, P2L and M2P, `helmholtz_leaf`, with dipoles in P2M and P2L); Helmholtz CH7.1a (the Helmholtz family's RCR
M2M, L2L and Rotation M2L, `helmholtz_rcr`); Helmholtz CH7.4a (the diagonal form's S → F, pairs and F → R,
`helmholtz_diagonal`); Helmholtz CH7.5d1 (the Helmholtz exponential M2L's merge and shift, `helmholtz_plane_wave`).

## Rules
- Read docs/CONVENTIONS.md before changing any formula; never change a convention here.
  Device kernels follow §3.13, "Device kernels".
- Views (`view`, T5): uploaded from plain `u32` arrays in the layout of the plan's
  `Csr` and `GroupedCsr` (no `tetraleaf-plan` dependency), validated on the host, one
  `IndexBuffer` per array (its bound covers the whole buffer); a malformed view panics.
- Transfers without a host copy (Phase 4S T11, C4S.10, decision 14;
  spikes/download-path/REPORT.md): `Device::download_view(slice)` returns a
  `HostValues<E>` that owns CubeCL's host buffer of the download (pinned memory from
  CUDA's pool, a mapped staging buffer on wgpu) and derefs to `&[E]` through
  `CubeElement::from_bytes` (no `unsafe`); it counts one download and one sync and has
  `download`'s checks and errors (a launch error surfaces at it, device-path.md §12).
  `download` is the copy of a view. `Device::write_owned(slice, Vec<E>)` hands the `Vec`
  to `Bytes::from_elems` without the copy `write` makes (`write` is `write_owned` of a
  `to_vec`), with `write`'s counters and checks. Drop a view before the next download:
  held across one, it makes CubeCL's host pool keep a second buffer. Tests: the view
  equals `download` and `write_owned` equals `write` bit for bit and in their counters
  (`tests/kernels/round_trip.rs`: f32, f64 and u32, 0, 1, 7 and 10⁵ values at an odd
  offset and whole), the refusals of a foreign buffer (`capability.rs`), and a launch
  error at both (the unit tests of `device`: a plane sum on the CPU runtime, which does
  not lower it, and a cube larger than the device allows on Metal and CUDA). With
  CubeCL's profiling log on (`CUBECL_DEBUG_LOG`, as in the CPU-runtime CI job), CubeCL
  profiles every launch and a failed launch panics in the launch itself, by design
  (cubecl-runtime `Client::launch_inner`); the error is still attached to the buffer, and
  the test accepts that panic and no other.
- The output gather (Phase 4S T9, `movement::gather_output`, device-path.md §18.4): φ and
  ∇φ in the caller's order from the leaf-ordered target output, each value converted to
  f64, divided by its leaf's f64 scale and rounded once to T (`F::cast_from(f64::cast_from(x)
  / s)`), so bit for bit `tetraleaf-exec`'s host pass `T::from_f64(x.to_f64() / s)` where the
  device divides f64 correctly rounded (the CPU runtime, CUDA, F33). Its input is a
  `movement::OutputOrder` (the leaves' offsets, every target's point and leaf, two f64
  scales per leaf), validated at upload (every point within its leaf) so that the launch
  reads without bounds checks; its upload and the gather need f64 arithmetic and refuse
  without it (`KernelError::UnsupportedPrecision`, Metal). One elementwise launch, the
  units capped on the CPU runtime. Never fuse the scaling, multiply by a reciprocal or
  divide in f32: that changes output bits. Tested against the host loop bit for bit
  (`tests/kernels/movement.rs`: f32 and f64, 0, 1, 7 and 10⁵ targets, an empty leaf, with
  and without gradients; the bound checks; the refusal on Metal).
- The column scatter (Phase 5 T8, `movement::scatter_columns`, docs/design/
  distributed-fmm.md §7.3): `x[:, idx[j]] = y[:, j]`, the assignment counterpart of
  `scatter_add_columns`, the indices of one launch distinct (checked in debug builds);
  `tetraleaf-exec` writes the packed coarse blocks and ghost multipoles an exchange received
  into their slots with it. A copy, so a received −0.0 stays −0.0 (a scatter-add into
  zeroed slots would not). Tested against the host loop bit for bit
  (`tests/kernels/movement.rs`: f32, f64 and u32, every column size, empty, one and
  permuted indices onto other values; the bound check and the repeated-index refusal).
- CPU units: `Device::limit_units(n)` caps the units per cube of the CPU runtime's
  elementwise launches (default `CPU_MAX_UNITS`); `tetraleaf-exec` passes `threads(n)`
  (device-path.md §11). Every later CPU layout honours the cap (the CPU layout of P2P
  does: at most the cap, one unit per contiguous range of target leaves).
- P2P (T6, `p2p`): one launch per level call, three layouts of one formulation
  (`P2pLayout`): `Cube` (one cube per target leaf, a shared-memory tile of U sources,
  default on Metal with U = 64 and on CUDA with U = 32, Phase 4S T7), `Plane` (one plane per target leaf, several per
  cube, `sync_plane`, plane and lane from `UNIT_POS` (CUDA, below); a candidate for
  T12) and `Cpu` (targets in `Vector<T, N>` lanes of the host's width, K N = 8 per
  block, default on the CPU runtime). Every layout adds
  each target's sources in near-row order and point order from the value in the output,
  so every test runs on every layout, and the GPU layouts also run on the CPU runtime
  (correctness only: planes of one unit, at most one unit per core). Frames come from
  `LeafCoordinates` in integer arithmetic (`near_frames` writes them for tests); the
  leaf stores' offsets are `PointOffsets`, validated at upload. Do not change the
  formulation, the tile structure or the order without a sign-off; report a faster
  variant instead.
- The Helmholtz P2P (Helmholtz CH7.2b1, `helmholtz_p2p`; docs/helmholtz/tasks/CH7.2b1.md): the complex path (c = 1
  or 2 charge columns per vector, vector v into output columns 2v and 2v + 1) and Yukawa's real path (column v into
  column v), one launch per level call, the cubes along z the vectors or columns; simd-p2p.md §4.12's arithmetic term
  for term under the device rules above, with CubeCL's `sin`, `cos` and `exp` (adopted by the plan's rule: the pair
  terms within the host's contract on the CPU runtime and CUDA). GPU layouts only (`Cube`, `Plane`; `Cpu` refused),
  f64 only (f32 refused; CH7.7), k̂ passed as f64 scalars and cast in the kernel. Tests `tests/kernels/p2p/helmholtz.rs`:
  pair terms against `tetraleaf_ref::helmholtz::p2p` within (32 + 12 |k̂| r) and (66 + 12 |k̂| r) u_T, sums within
  1e-14, the split rows, layouts and vectors bit for bit, coincident pairs and empty calls, the refusals (3 s on the
  CPU runtime). Dipoles (Helmholtz CH7.2b2; docs/helmholtz/tasks/CH7.2b2.md): `HelmholtzP2pInputs::source_kind`, the
  source chunk of `tetraleaf-exec`'s densities (3 + q w + 3w values per point, the moments after the charges, one vector
  on the complex path), a kernel of its own (`helmholtz_dipole_tiled_kernel`: per entry the charges, the charge
  kernel's stage operation for operation, then the moments staged as ŷ and r̂ d̂; a tile of 9 values per source, checked
  in the wrapper), contract (32 + 12 |k̂| r) u_T (φ̂) and (176 + 12 |k̂| r) u_T (ĝ) against `p2p_dipoles`; tests
  `tests/kernels/p2p/helmholtz/dipoles.rs` (pair terms, sums, the order against the charge launch then the dipole
  launch per entry, split rows, layouts and Yukawa's columns bit for bit, coincident pairs, refusals). Do not change
  the formulation or the order without a sign-off.
- The Helmholtz P2M and L2P (Helmholtz CH7.3a, `helmholtz_leaf`; docs/helmholtz/tasks/CH7.3a.md): the box's own frame,
  the stored form of §3.15 (s and β of the level passed as f64), the complex path (c = 1 or 2 charge columns per vector,
  multipoles of 1 or 2 planes, locals of 2) and Yukawa's real path, the first (p + 1)² of planes of (q + 1)² (q ≥ p);
  `tetraleaf_math`'s routines restated in the kernel (Miller's ĵₙ and îₙ, the plain harmonic recurrence and its
  derivative columns, the 2⁶⁰⁰ directions, τ = 2⁻⁹⁰⁰), the degree a run-time scalar within comptime capacities
  (`CAPACITIES`, refused above 510). `LeafLayout::Cube` only (P2M: coefficient owners by order, a tile of staged points;
  L2P: a unit per target), f64 only, the cubes along z the vectors. Tests `tests/kernels/leaf/helmholtz.rs`: against
  `tetraleaf_ref::helmholtz::leaf` within the host batched kernels' contracts (C = 10), from zero outputs; adding into
  initial values; vectors, splits, repeats and the stride bit for bit; the potentials with gradients and the layouts
  bit for bit but under `fma_may_split`; p = 120 and 245 (under a second on the CPU runtime). P2L and M2P (Helmholtz
  CH7.3b; docs/helmholtz/tasks/CH7.3b.md): the X and W lists' exact frames from `BoxCoordinates` and `LeafCoordinates`,
  ĥₙ and k̂ₙ upward, the factor 4π ik̂ (4πκ̂), k̂, s and β of the leaf per call (`Level::new(k̂, 1/2)`); tests
  `tests/kernels/leaf/helmholtz/far.rs` against `tetraleaf_ref::helmholtz::leaf::{p2l, m2p}` within the plan's contract
  (C = 10) on levels 2, 9 and 16 (M2P's leaves on 15), and the identities as P2M's and L2P's. Dipoles in P2M and P2L
  (Helmholtz CH7.3c; docs/helmholtz/tasks/CH7.3c.md): `source_kind` on their inputs (the densities' chunk, 3w moment
  values per point after the charges, one vector on the complex path), comptime flags, the charge pass unchanged, per
  entry its charges then its moments (the moments' projections formed once per point, L2P's derivative columns per
  owner; 7 cap + 5 staged values per point, `default_layout_for`); tests `tests/kernels/leaf/helmholtz/dipoles.rs`
  against `p2m_dipoles`, `p2l_dipoles` and their Yukawa forms within the plan's contract (C = 10), the order against
  the charges' launch then the moments' per entry. Do not change the arithmetic or the order
  without a sign-off.
- The Helmholtz RCR translations (Helmholtz CH7.1a, `helmholtz_rcr`; docs/helmholtz/tasks/CH7.1a.md): M2M, L2L and
  Rotation's M2L as one level call each over a grouped view (rows the output boxes, entries (input box, group): the
  octant, or the V offset index), `HelmholtzTables`' three steps (z by −φ by the phase recursion, the transposed y-block,
  the coaxial step real per plane or complex on the parts, the y-block, z by φ, added) from `HelmholtzRcrArrays`, the
  tables' own values (`tetraleaf_tables::helmholtz::device`, handed over by `tetraleaf-exec`; no tables dependency),
  `RcrSelector` per group; p_in ≠ p_out and stride degrees q ≥ p (raised levels); the degrees run-time scalars within
  comptime `CAPACITIES` (7 to 119), the working vectors in shared memory (refused where they do not fit:
  `rcr_max_degree`, 31 on CI's 32 kB, 84 complex and 119 real on the H100); `RcrLayout::Cube` only (one unit on the CPU
  runtime), the cubes along z the vectors, f64 only (f32 refused; CH7.7). Contract: every value within C (p + 1) u A of
  the tables (C = 10, A the magnitude chain). Tests `tests/kernels/translate/helmholtz_rcr.rs`: the contract on real k,
  complex k, Yukawa and low frequency, M2M and L2L on levels 2–4 (full and adaptive, a raised level) and at q to 84, M2L
  over the 316 offsets at q = 3, 8, 16, 31 (CUDA also 48, 84), stored and per-call blocks, both at f64's range; two
  launches, a split by rows, vectors and units bit for bit (`fma_may_split`); refusals and panics (17 s on Grace's CPU
  runtime, 91 s on CUDA). Do not change the step order without a sign-off.
- The Helmholtz diagonal form (Helmholtz CH7.4a, `helmholtz_diagonal`; docs/helmholtz/tasks/CH7.4a.md): S → F, the pairs
  and F → R of `tetraleaf_tables::helmholtz::diagonal` restated on the tables' own values (`DiagonalConversionArrays`
  from `Conversions`' layout accessors, `DiagonalTransferArrays` from `DiagonalM2l`'s classes and offset maps; no tables
  dependency): the gather, the Legendre and φ products as one batched shared-memory GEMM (`fma` with k ascending,
  descriptors per level built at upload), E ± O, the azimuths' combination and fold (each base's azimuths ascending),
  the scatter (+=, the batch's boxes distinct); the pair one unit per accumulator sample, the row's entries in row
  order, the complex product as two `fma`s per part. The degree, N_φ and the batch are run-time scalars (one variant
  per kernel and layout), `DiagonalScratch` per batch (`bytes` for a budget), `DiagonalLayout::Cube { side }` (16 on a
  GPU, 1 on the CPU runtime), f64 only. Tests `tests/kernels/translate/helmholtz_diagonal.rs`: S → F and F → R within
  256 u of a column's largest value against `Conversions` and ref's `diagonal` (p to 66; CUDA to 245), the pair within
  4 (n + 1) u A, the chain within 0.1 E of the tables' and 2E of RCR (per offset and a whole row), every call bit for
  bit a host `mul_add` replica (`fma_may_split`), batches, launches, rows, vectors and GEMM sides bit for bit, a box
  below `first_box` skipped, refusals (5 s on the M6's CPU runtime, 71 s on locust with CUDA); the GEMM's unit test
  against a host loop (3 s). Every GEMM launch checks its descriptors against the operands' lengths, and a pairs view
  panics with transfers that lack one of its classes. Do not change the order of a step without a sign-off.
- The Helmholtz exponential M2L (Helmholtz CH7.5d1, `helmholtz_plane_wave`; docs/helmholtz/tasks/CH7.5d1.md): the
  outgoing waves, merge, gather and local steps of `tetraleaf_tables::helmholtz::plane_wave` on one level's tables
  (`HelmholtzPlaneWaveArrays`: the accessors of `PlaneWaveLevel` and `MergeLevel`; no tables dependency), over CH7.5a's
  `PlaneWaveLists` (the type reused; merge and gather restated in the module, CH7.5a's Laplace kernels untouched); real
  and complex k, Yukawa's real path, one or two multipole planes, vectors as the caller's columns. Blocks of 2W (every
  wave complex, none halved); the outgoing step stages the rotated multipole and one node's modes, the local step the
  frame's local and one node's sums (the up block's nodes before the down block's), in shared memory sized by the
  comptime capacity (`CAPACITIES` 7 to 47; the degree a run-time scalar; `helmholtz_plane_wave_max_degree`, 35 on a
  32 kB cube, 47 on the H100). `Cube` only (one unit on the CPU runtime), f64 only. Every term an explicit `fma` in
  the host's order: bit for bit a host `mul_add` replica of each step (`fma_may_split`), every value within 4 L u A of
  the host's steps; a level call within 10⁻¹² of the host's merge and shift and within 1.01× its error against RCR (the
  coefficients and the potentials at points). Tests `tests/kernels/translate/helmholtz_plane_wave.rs` (full and
  adaptive regions, p = 3, 8, 15 and the raised 28; layouts, vectors, a split local step bit for bit; refusals; 2.6 s
  on the M6's CPU runtime). Do not change a step's order without a sign-off.
- Several charge vectors (Phase 6 T5; `SourceInputs::vectors`, `TargetInputs::vectors`,
  `P2pInputs::vectors`, `movement::gather_output`'s `(gradients, vectors)`; CONVENTIONS
  §3.13, "Several charge vectors"): one launch per level call as before, the grid of one
  vector repeated along z, the cube at z = v running the one-vector kernel on vector v
  (its charges at `i m + v`, its expansion at column `b m + v`, its outputs at `v n` and
  `m n + 3 v n` of the leaf's chunk); the output gather loops over the vectors. So vector
  v of every output equals the one-vector launch on vector v bit for bit, on every layout
  (`tests/kernels/{p2p,leaf}.rs`, `several_vectors`; `movement.rs`, the gather at 1 and 3
  vectors). The grouped translations and rotation M2L need no change: `tetraleaf-exec` gives
  them views with m columns per box.
- Dipole sources (Phase 6 T8d, C6.4; `SourceKind`, `P2pInputs::source_kind`,
  `SourceInputs::source_kind`; CONVENTIONS §3.7, "Dipole sources", and §3.13, "Source
  chunks" and "Device kernels", "Dipoles"): source stores of 3 + m (charges), 6 (dipoles)
  or 7 (both) values per point, dipoles with one vector (asserted). P2P with dipoles runs
  its own kernels (`p2p_dipole_tiled_kernel`, `p2p_dipole_vector_kernel`, every layout; the
  charge kernels unchanged): per source leaf of a row its charges first (the charge
  formulation operation for operation) and then its moments, staged as ŷ and r̂ d̂ (exact),
  φ̂ += s ρ³ by an fma and ĝₖ += ρ³ (dₖ − (3 s) ρ² wₖ) by fmas, never r⁻⁵; the GPU tile holds 6
  values per source (`P2pLayout::check_sources`). Contract 32 u_T (φ̂) and 176 u_T (ĝ), where
  subnormals flush for d_t = 0 or |d_t| r ≥ 2⁻⁹⁶. P2M and P2L with dipoles take comptime flags
  in the existing kernels (the charge path's operations unchanged): the harmonics to degree
  p (P2L: p + 1), the gradient `ladder`, contracted per slot as `tetraleaf_ref::leaf::
  {p2m_dipoles, p2l_dipoles}` (`directional`, `stage_dipole`, `add_dipole`; on the CPU
  runtime the CPU layout stages them and adds in a run-time loop, Helmholtz CH7.5f), each
  entry's charges before its moments; P2L takes d̂ · 2^(l_t − l_s). Tests (`tests/kernels/p2p/
  dipoles.rs`, `tests/kernels/leaf/dipoles.rs`): pair terms, sums against
  `direct_sum_dipoles`, coincident pairs and domain ends with moments, P2M and P2L against
  `tetraleaf_ref::leaf` on levels 2, 9 and 16 (p = 20 in the ignored sweep), and bit for bit
  invariance, determinism and the order (charges and dipoles in one launch equal the
  charges' launch and then the moments', entry by entry), every layout; with
  `spikes/device-arith`'s section `dipoles` (the coincident-pair rule on its adversarial
  pairs with moments). They add 8 runtime tests per backend: the CPU runtime's 83 default
  tests in 54 s (release, the M3 Max), the ignored p = 20 sweep (with the dipole P2M and
  P2L) 82 s; on CUDA every test passes (locust).
- Leaf operators (T7, `leaf`): P2M, P2L, L2P and M2P, one launch per level call, p
  comptime up to `MAX_DEGREE` (20). The harmonics follow `tetraleaf_math::harmonics`
  operation for operation (coefficients formed in the kernel, integers comptime, one
  `inv_r2` per point, M2P's gradient from the recursion run to p + 1), the loops over n
  and m unrolled (`#[unroll]`) into a local `Array`; the contractions and gradient
  ladders are `tetraleaf_ref::leaf`'s and `harmonics`'s, in their order. Frames come from
  `BoxCoordinates` and `LeafCoordinates` through `frame.rs` (shared with P2P), applied as
  (u − ĉ) · 2^k, exact. Two layouts (`LeafLayout`): `Cube { units, tile }` (one cube per
  box or target leaf; P2M and P2L by coefficient owners with `tile` points' harmonics in
  shared memory, L2P and M2P one unit per target with each entry's coefficients staged in
  shared memory; default on Metal with 64 units and on CUDA with 32 (Phase 4S T7), tiles
  of up to 32 points)
  and `Cpu` (one unit per core, contiguous rows, no shared memory; default on the CPU
  runtime, units capped by `Device::limit_units`). Both add every output's
  contributions in the plan's order; tests run every layout on every backend. Bit
  identity with the host does not apply (contraction, T3 rule 6): tests use the operator
  bounds.
- Grouped translations (T8, T9, `translate`; its files since Helmholtz CHA.8: `translate.rs` the root with the
  module docs, the constants and the re-exports; `translate/options.rs` the layouts and choices,
  `translate/plan.rs` the schedules, tables and plans, `translate/call.rs` the level call and the GEMM dispatch,
  `translate/kernels.rs` the `#[cube]` kernels, `translate/tests.rs` the unit tests): structure (B) of device-path.md §6.4, for
  M2M and L2L (8 octant groups) and dense M2L (the 316 offsets in index order, `u16`
  groups, multipoles and locals in separate buffers). Tables are uploaded once as
  `Tables` (matrix g at g n²; with `library` also the library copy at 256-byte aligned
  strides, `library_stride`). Per level call and chunk (contiguous batch entries within
  the scratch budget, `default_scratch_bytes`), three launches: `movement::gather_columns` in
  batch order, one grouped GEMM over a tile schedule built at build (`TileSchedule`:
  group, first column, columns per tile), and `Accumulate::Rows` (a reduction per target
  in row order, reading the view's row-to-batch map; M2M, M2L) or `Accumulate::Scatter`
  (`scatter_add_columns`; L2L); the budget by device, `default_scratch_bytes` (128 MB, on
  CUDA 2 GB, at most an eighth of the device memory; Phase 4S T7: the reduction walks
  every entry of each row once per chunk, so its cost grows with the chunks). Structure (A) (`PerGroupPlan`, `per_group`: one gather,
  GEMM and scatter-add per group with a column) is the test reference, bit for bit (B)
  with the same GEMM; `grouped_stage` runs one stage of every chunk, for profiling.
  The hand-written GEMM (`GemmLayout`): `Cube { rows, columns, per_unit }` (one cube per
  tile; default on Metal: up to 32 units along the rows, 64 in all, 4 columns per unit;
  on CUDA (Phase 4S T7): the power of two at or above n / 4 units along the rows, 16 to
  128, 64 units in all (more where the rows need them), 8 columns per unit) and `Cpu { block, per_unit }` (one cube, units capped by
  `Device::units_cap`, contiguous tiles; default on the CPU runtime); each output one
  accumulator from zero, `fma` with k ascending, stored once (β = 0): bit for bit a host
  `mul_add` loop in that order, on Metal, CUDA and the CPU runtime (T3 rule 6;
  tested). The library GEMM (`GemmPolicy::Auto`, f32, p ≥ 8, GPU only): `cubek-matmul`'s
  `Strategy::MultiLevel(SimpleCyclicCmma)` named explicitly, one batched launch per
  chunk: runs of contiguous groups padded to the run's widest batch ([G_c, k, n]; a
  group wider than the budget in pieces), reading the library copy of the tables from
  the chunk's first group (wgpu binds only aligned offsets), only if a probe launch of
  every chunk shape succeeds at build and the resolved `MatmulElems` keep T for every
  stage and register type and the device registers a CMMA form with T operands (the
  input-precision guard; tested with lowered types; the second part since Phase 5S T1s,
  CUDA section below); else
  the hand-written kernel for the whole view, decided at build by the shape alone
  (`GroupedPlan::gemm`, `library_rejection`, `gemm_columns` for the padding). Chunks and
  layouts never change the bits of the hand-written path (tested); on Metal the library
  measured bit for bit the hand-written kernel, across chunkings and against (A) (T9;
  not assumed elsewhere). Do not change the summation order without a sign-off.
  From T12 `PlanSettings::orientation` (`Orientation`): box-major (the default, §6.4) or
  coefficient-major (blocks of w columns, coefficient k of column c of block b at
  (b n + k) w + c; the gather `movement::gather_coefficients`, the same hand-written
  units, accumulators and k order, so its products are box-major's bit for bit, tested on
  every layout and chunking; the library reads the tables as column-major A; L2L then
  takes the reduction). Measured slower than the best box-major choice on every FMM level
  of Metal f32 (`tetraleaf-exec`'s `tune` docs), so `tetraleaf-exec` does not register it; keep
  it tested. `Tables::release_library_copy` frees a library copy no plan needs (T12), and
  `VERSION` keys the tuning cache.
- The grouped translations' Phase 6 T7 items (C6.1; the `translate` module docs, "The fused
  gather", "The reduction by chunk", "The shared-memory GEMM"), each a `PlanSettings`
  option of the hand-written kernel, each keeping one accumulator per output, `fma` with k
  ascending and the row order of the reduction, so each gives the bits of Phase 4's path:
  - `gather: Gather::Fused`: the GEMM reads chunk column c at the batch's source
    `batch_sources[start + c]` of the input (`gemm_gathered` for one GEMM); no gather
    launch (two launches per chunk, `GroupedPlan::launches_per_chunk`) and no X: the budget
    holds Y alone, chunks twice as wide (`PlanSize::gathered`, `gathered_columns`,
    `TranslationScratch::split`). Box-major; a
    library plan keeps the separate gather (`GroupedPlan::gather`), coefficient-major is
    refused (`PlanSettings::check`);
  - `reduction: Reduction::ByChunk` (the default): per chunk the rows it touches, each with
    its first entry in the chunk, listed at build (two `u32` per (row, chunk),
    `chunk_row_pairs`, bounded in `PlanSettings::size`, which takes the rows); the launch
    walks each listed row from that entry while the batch positions lie in the chunk.
    `Reduction::Walk` is Phase 4's reduction, kept as the counterpart and for measurement;
  - `GemmLayout::Shared { rows, columns, per_unit, depth }`: steps of `depth` k staged in
    shared memory (the table's rows padded to `rows · tm`, the tile's columns), `sync_cube`
    around each step's products, the last step the n mod `depth` k left; the cube's shared
    memory checked by `GemmLayout::check_for` (n and the precision), `shared_for` the
    default per device (on the CPU runtime one unit, correctness only: its `sync_cube` is
    a yielding spin barrier, and a multi-unit cube on 4 ranks of the M3 Max made
    `tests/mpi_exec.rs` 140× slower; the kernel tests name multi-unit layouts). Load loops of
    more than `UNROLLED_LOADS` (32) per unit are not unrolled (a CPU-runtime cube of 8
    units would compile hundreds of loads per step).
  Tested on every layout (the shared one included) in f32 and f64: the GEMM at p ∈ {0, 1,
  3, 8, 12, 20} with the fused gather bit for bit the gathered one (on the CPU runtime at
  p = 20 only in its own layout; the ignored 1000-column sweep runs the rest), and every
  level call (M2M- and L2L-shaped, M2L over the 316 offsets; at p = 12 and 20 in the
  default layout) in both orientations, with the fused gather and both reductions, at
  chunks of one column to the whole view, bit for bit the host rows; `chunk_rows` and the
  shared layout's fit in unit tests.
- Rotation M2L (T10, `rotation`, device-path.md §6.6): the M2L family of the Phase 2
  rotation tables uploaded once as `RotationTables` from plain arrays in the storage of
  `tetraleaf_tables::rotation::ShiftTables` (`RotationArrays`: forward and backward y-blocks
  per polar angle, azimuth factors, coaxial factors, and per offset four `u32`: alignment,
  polar, azimuth, distance; no `tetraleaf-tables` dependency, no conversion of the storage).
  `RotationPlan` uploads the rows of a V view with a pair; `m2l` is one launch per level.
  Two layouts (`RotationLayout`): `Cube { units }` (one cube per row with a pair, unit u
  the owner of slots u, u + U, …, two working vectors of (p + 1)² values in shared memory,
  `sync_cube` after each step; default on Metal and CUDA: (p + 1)² units rounded up to the
  plane size, one slot each, the fastest of the layouts measured on CUDA, Phase 4S T7) and `Cpu` (one unit per core, at most `Device::units_cap`,
  contiguous rows, local arrays; default on the CPU runtime). Each pair repeats
  `ShiftTables::apply` step for step (z-rotation, forward y-blocks, coaxial step, backward
  y-blocks, z-rotation back added into the owner's accumulator; `Up`/`Down` the coaxial
  step alone, added term by term into the accumulator, with the parity for `Down`), each
  output one accumulator from zero with an explicit `fma` per term in the host's order:
  bit for bit a host `mul_add` replica on every layout and backend (tested on the CPU
  runtime, Metal and CUDA), not `RotationTables::m2l`, which rounds each product
  (tolerance, T3 rule 6; 35–100% of the values agree bit for bit). Do not change the step order or
  the device table layout without a sign-off.
- Plane-wave M2L (Helmholtz CH7.5a, `plane_wave`; CONVENTIONS §3.14; the module docs): the
  tables of `tetraleaf_tables::PlaneWaveTables` uploaded once as `PlaneWaveTables` from plain
  arrays (`PlaneWaveArrays`: the λ nodes, the powers, cos and sin, the frame rotations, the
  source and child shifts, each the tables crate's accessor; no `tetraleaf-tables`
  dependency), a level call's lists (`PlaneWaveLists`: the sources' multipole columns, the
  accumulators' (wave block, source shift) entries, the incoming blocks' child shifts and
  accumulators, the local items' columns and six incoming blocks or `NO_BLOCK`) validated
  and uploaded as `PlaneWavePlan`, and `PlaneWaveScratch` (the waves, 6 blocks of 2H per
  source, the accumulators and the incoming blocks) allocated at build. `m2l` is four
  launches, one per step (`outgoing`, `merge`, `gather`, `local`), none for a step without
  items. Two layouts (`PlaneWaveLayout`): `Cube { units }` (one cube per item, units
  striding over its outputs; `outgoing` and `local` stage (p + 1)² + 4F values in shared
  memory with `sync_cube` between their steps; default on Metal and CUDA with `GPU_UNITS`
  = 128, measured in CH7.5c, where `tetraleaf-exec` takes 256 units on CUDA from p = 13) and `Cpu` (one unit per core, contiguous
  items, local arrays; default on the CPU runtime). Each output has one owner and every
  chain the order of the host function it restates; the loops the tables write with
  `mul_add` (`waves_from_modes`, `shift_add`, `add` + `shift`, `sums_from_waves`) are the
  same fmas, the steps the tables round apart (`rotate_multipole`, `outgoing_modes`,
  `local_from_sums`, `add_local_from_frame`) one fma per term: bit for bit a host `mul_add`
  replica of every step (tested), the tables' functions to rounding. The local items'
  columns are distinct (checked at the plan's build), and a frame with neither incoming
  block is skipped, as the host skips it. A scratch may serve several plans (Helmholtz
  CH7.5b, `PlaneWaveScratch::covering`, the widest's buffers; a launch checks that the
  scratch holds at least its plan's), and `PlaneWaveTables::bytes_of`,
  `PlaneWaveLists::bytes` and `PlaneWaveScratch::bytes_of` give the bytes before any
  upload. Do not change the step order or the device table layout without a sign-off.
- Timing windows (T11, device-path.md §8.3): `Device::open_window` and `close_window`
  wrap CubeCL's `profile_start`/`profile_end`; `WindowTime::resolve` reads the time after
  the work has run. `Device::times_on_device` is true only on a GPU backend whose runtime
  times on the device (Metal with timestamp queries, CUDA): there a window submits the
  queued work without waiting. The CPU runtime reports device timing but drains its
  stream at both ends of a window, so `close_window` counts two syncs for every window
  not timed on the device (`Counters::windows`, `Counters::syncs`). A window without a
  launch measures nothing (`resolve` gives `None`) on every backend: `Device` counts the
  launches inside it and drops the time CUDA's events and the CPU runtime's clock give
  an empty window (Phase 4S T2). Never call CubeCL's `profile` closure form, autotune or
  throughput measurement for this.
- Generic over the float type (`DeviceFloat`: f32, f64) and comptime parameters (p, n,
  layouts); the backend is a run-time value (`BackendKind`, `Device`), never an
  `R: Runtime` type parameter (device-path.md §3.2). Every kernel runs on every runtime;
  layouts are chosen per backend from `DeviceInfo`. No allocation per launch: launch
  wrappers allocate nothing, and buffers are allocated at build.
- Unsafe (root CLAUDE.md, device-path.md requirement 9): only CubeCL launches
  (`launch_unchecked`) and buffer views (`BufferArg::from_raw_parts`). Every block has a
  `// SAFETY:` comment naming the bounds the wrapper checked; the crate denies
  `unsafe_op_in_unsafe_fn` and `clippy::undocumented_unsafe_blocks`. Every public
  function is safe: a wrapper checks lengths, owners and index bounds on the host
  (`IndexBuffer::bound`) before launching unchecked, and panics on a violated
  precondition.
- Backend coverage: every runtime test prints the device it ran on and a closing line
  "backends run: …; not run: …" (`tests/kernels/common.rs`, `run` and the `tests_on!`
  macro). A task report lists which backends ran, from the test output, and never
  reports a backend that did not run as passing. A backend compiled in but not run by a
  test is "in its own test" (CPU) or "in its own ignored test" (Metal, CUDA).
- Accumulation and determinism (README requirements 4–6, device-path.md §6.1):
  - each output value has one owning unit per launch; the owner loads it, adds its
    contributions one by one in the target's row order, and stores it, so splitting a
    row into several launches gives the same bits;
  - no atomics anywhere; reductions use shared memory or plane operations in a fixed
    order; scatters require distinct indices per launch (debug builds check);
  - no kernel or matmul strategy chosen per call (never `Strategy::Auto`), and every
    launch from the thread that owns the `Device`, so one stream runs them in order.
- Arithmetic (signed off with T3, CONVENTIONS §3.13 "Device kernels";
  spikes/device-arith/REPORT.md, "Recommendation"):
  - assume only what §3.13 lists: `+ − ×` correctly rounded; any `a · b ± c` may be
    fused (a lone one by cubecl-opt's `InstCombinePass` on every backend, any one on
    CUDA, where LLVM's NVPTX back end also fuses products with other uses; Phase 4S T3),
    so write `fma` where the result must be pinned; `sqrt`, division, `inverse_sqrt` within 2.5 u_T on normal
    arguments; subnormals may flush (Metal does in arithmetic, not in copies);
  - no compensated summation, no `x − x` or `x + 0.0` tricks, nothing that depends on
    the sign of a zero;
  - P2P: ŷ = `fma(r̂, u_s, ĉ)`, `inverse_sqrt` without a Newton step, masking by
    compare and select;
  - bit identity with host loops only where §3.13 rule 6 allows it (copies, scatters,
    zeroing, frames, a GEMM in the host order with `mul_add`); tolerances elsewhere.
  - the CPU runtime on AArch64 (CubeCL from 0.11.1, cubecl #1833) may split an explicit `fma`
    in a loop LLVM vectorizes (an in-order vector reduction): there the tests hold a kernel to
    its host `mul_add` replica, and launches of different shapes to each other, within
    `SPLIT_ULPS` (64) u_T of the largest value (`tests/kernels/common.rs`, `fma_may_split`,
    `assert_same_or_split`); the same launch repeated stays bit for bit, and x86 and the GPUs
    keep every identity (Helmholtz CH7.5f; docs/design/cubecl-upstream.md entry 6).
- Kernel tests: `tetraleaf-kernels` builds and tests without MPI. Each test process
  shares one `Device` per backend (`tests/kernels/common.rs`), because CubeCL compiles
  kernels once per process. Keep comptime variants few per test; reuse the column
  sizes (p + 1)² for p ∈ {0, 3, 8, 20}.
- Test budget (T4, measured on the M3 Max): `cargo test -p tetraleaf-kernels --features
  cpu --release` runs under **2 minutes** warm (test run only, build excluded), no
  default test over **30 s**; larger shapes and sweeps (p = 20 at full size, B > 10³)
  are `#[ignore]`. T4's suite: 30 tests in 0.4 s (release), 32 in 1.1 s (debug). T6's
  P2P tests (`tests/kernels/p2p.rs`, every layout in f32 and f64) add 8 runtime tests
  of a few seconds together. T7's leaf tests (`tests/kernels/leaf.rs`, p ∈ {0, 3, 8},
  both layouts, f32 and f64) add 8 runtime tests of about 4 s together (104 kernel
  variants, 3.9 s of first launches, the slowest 0.24 s); the p = 20 sweep in f64
  (`degree_20_sweep_on_the_cpu_runtime`, 17 variants, up to 2.5 s each to compile, 20 s)
  is `#[ignore]`. T8's translation tests (`tests/kernels/translate.rs`: the GEMM at
  p ∈ {0, 1, 3, 8, 12, 20} and k ∈ {0, 1, 7, 64}, level calls, chunks and per-octant
  structure at p ∈ {0, 3, 8}, both layouts, f32 and f64) add 4 runtime tests of about
  4 s together; the GEMM of 1000 columns on the CPU runtime is `#[ignore]`. T10's
  rotation tests (`tests/kernels/translate/rotation.rs`: random V rows at p ∈ {0, 3, 8}
  and the special offsets at p ∈ {1, 3, 8}, both layouts, f32 and f64) add 3 runtime
  tests of about 1.2 s together. T12 runs the level-call tests in both orientations and
  the gather coefficient-major too (no new test functions). Phase 6 T7 adds the shared
  layout to every GEMM and level-call test, the fused gather and both reductions to every
  level call (no new test functions): `gemm_equals_the_host_loop` 21.5 s (its variants'
  compilation; the fused gather at p = 20 on the CPU runtime only in the CPU layout), the
  level calls 9.5 s (with p = 12 and 20 in the default layout), M2L 5.0 s; the CPU
  runtime's 75 default tests in about 40 s (release, the M3 Max).
  Helmholtz CH7.5a's plane-wave tests (`tests/kernels/translate/plane_wave.rs`: the
  full and adaptive regions at p ∈ {3, 8} in f32 and f64, both layouts, the direct check
  at p ∈ {3, 8}, the refusals) add 3 runtime tests of about 1.3 s together (release, the
  M6); the ignored `plane_wave_every_degree_on_the_cpu_runtime` (every p ≤ 20 against
  `direct::m2l`, the level calls at p = 12, 18, 20) 8.6 s.
  `cargo test -p tetraleaf-kernels` without features builds and passes in seconds.
  Kernel compilation, from CubeCL's profiling log (the first launch of each variant
  includes its compilation): `CUBECL_DEBUG_LOG=<file> cargo test -p tetraleaf-kernels
  --features cpu --release -q`, then `awk -f tetraleaf-kernels/tools/compile_times.awk
  <file>` (T4: 34 variants, 0.27 s on the M3 Max). In CI the log comes from the job's
  one test run, which sets `CUBECL_DEBUG_LOG` (Phase 4S T10: the test output, the test
  count and the "backends run" lines are the same with the log on), and the awk summary
  is the next step.
- CubeCL features: the workspace entries set `default-features = false`, so `cpu` and
  `cuda` build without CubeCL's `persistence`. With `metal` it is on regardless:
  `cubecl-wgpu` 0.11.0-pre.4 takes `cubecl-cpp` with its defaults, which enable
  `cubecl-runtime/default` (still so in 0.11.0, Phase 5S T1s: `cubecl-wgpu` Cargo.toml
  lines 133-136, `cubecl-cpp` line 40, `cubecl-runtime` line 48). A Metal run then creates an empty store
  `target/environment/default.db` (T4; accepted at its sign-off, device-path.md §3.4).
  Never call CubeCL's autotune or throughput
  measurement, and never enable `[compilation] cache`, so that nothing is recorded in
  it. Check with `cargo tree -p tetraleaf-kernels -e features --features <backend>` after
  any dependency change.
- Never read an environment variable to choose a backend or device. CubeCL's own
  variables (`CUBECL_CPU_STACK_MB`, `CUBECL_DEBUG_LOG`) and `cubecl.toml` are documented,
  not set.
- Sandbox (macOS, Claude Code):
  - the `cpu` feature's first build downloads the `tracel-llvm` bundle into
    `~/.cache/tracel/` and installs it into `~/Library/Application Support/tracel/`
    (Linux: `~/.local/share/tracel/`); both are allowed in the sandbox;
  - Metal needs GPU access and fails inside the sandbox ("No possible adapter
    available", or `NoDevice`). Build sandboxed with `cargo build --tests -p
    tetraleaf-kernels --release --features metal`, then run `cargo test -p tetraleaf-kernels
    --release --features metal -- --ignored --show-output` outside it, and say so.
- Before finishing:
  - `cargo clippy -p tetraleaf-kernels --all-targets -- -D warnings` and the same with
    `--features cpu,metal`;
  - `cargo check -p tetraleaf-kernels --features cuda`;
  - `cargo test -p tetraleaf-kernels` and `cargo test -p tetraleaf-kernels --features cpu
    --release -- --show-output`;
  - by hand on the M3 Max: `cargo test -p tetraleaf-kernels --release --features metal --
    --ignored --show-output`;
  - `cargo doc -p tetraleaf-kernels --no-deps`.

## CUDA (Phase 4S)
Measured on locust's H100 (GH200) on 2026-10-06 (Phase 4S T2; docs/design/device-path.md
§18.1 has the facts with their sources).
- Running the suite: on the development Mac, outside the sandbox, `tools/gh200/sync.sh`, then
  `tools/gh200/remote.sh 'cargo test -p tetraleaf-kernels --release --features cpu,cuda --
  --ignored --show-output'` (the CUDA tests and the ignored CPU ones); without
  `--ignored`, the CPU runtime's tests on Grace. For correctness checks only (never timings),
  the same commands also run on dps31's RTX A4000 and x86 Threadripper via `tools/dps31/sync.sh`
  and `tools/dps31/remote.sh` (Helmholtz CHA.17). `cpu` and `cuda` combine in one build.
  Clippy: `--features cpu,cuda`. CUDA tests are `#[ignore = "CUDA: run by hand on
  locust"]` and are registered with `tests_on!(cuda: …)`: Metal's list plus every f64
  test and the property tests, 56 tests (58 from Phase 4S T9, with the output gather in
  f32 and f64; Metal's list gains its f64 refusal instead; 77 on 2026-11-05, Helmholtz
  CH7.5a, the three plane-wave tests included, all passing on locust's H100).
- `DeviceInfo`: `cuda (cuda), NVIDIA GH200 480GB, CubeCL 0.11.4, f32 f64` (0.11.0-pre.4
  until Phase 5S T1s, 0.11.0 until Helmholtz CH7.5f); plane
  size 32 (fixed), shared memory 232,448 B per cube (the opt-in maximum; Metal 32 KB),
  1024 units per cube, cube counts (2³¹ − 1, 65,535, 65,535), memory 102,005,473,280 B.
  `GPU_MAX_CUBES` stays 65,535 for every backend: measured in Phase 4S T7, lifting it on
  CUDA made `zero` and `gather_columns` 1.2–1.7× slower over 2²⁶–2²⁸ values (striding
  units win; device-path.md §18.2).
- Defaults on CUDA (Phase 4S T7, measured on the H100, device-path.md §18.2): P2P `Cube`
  of 32 units (`CUDA_CUBE_UNITS`), the leaf operators `Cube` of 32 units with tiles of 32
  (`CUDA_LEAF_UNITS`), the GEMM with the power of two at or above n / 4 rows (16 to 128),
  64 units and 8 columns per unit (`CUDA_GEMM_*`), the chunk budget 2 GB
  (`CUDA_SCRATCH_BYTES`, `default_scratch_bytes`), the rotation layout as on Metal. Each
  is an existing layout parameterised, tested on every backend by the kernel tests (the
  CPU runtime with fewer units: the GEMM with 8 columns per unit, the P2P and leaf cube
  layouts), and on CUDA with its own values. Metal and the CPU runtime keep theirs.
- Precisions: f32 and f64 registered with arithmetic. TF32 is registered for
  conversion; it does not come into play, because the library probe already fails:
  `cubek-matmul`'s `SimpleCyclicCmma` refuses every f32 shape the tests build ("No tile
  size is available for the problem"), so `GemmPolicy::Auto` takes the hand-written
  kernel (tested on CUDA: `library_level_call`, `m2l_library`). Changed with CubeCL
  0.11.0 (Phase 5S T1s): the probe succeeds and computes f32 at TF32 precision while
  reporting F32 types (`docs/design/cubecl-upstream.md` entry 4). The input-precision
  guard's second part (the device must register a CMMA form with T operands;
  `registers_cmma` in `src/translate/call.rs`) rejects it, since CUDA registers none for f32,
  so the hand-written kernel still runs.
- Compiler path: LLVM to NVPTX (`client.name()` is `"cuda"`; it does not name the
  path). `PLANE_POS` is not lowered for NVPTX: compiling a kernel that reads it panics on
  CubeCL's server thread, and the launch is dropped silently (a later download returns
  the buffer's old contents, no error). Fixed upstream after 0.11.0-pre.4
  (tracel-ai/cubecl#1714, merged 2026-09-25, not yet released). Until the pin includes
  it, do not use `PLANE_POS`; derive it from `UNIT_POS` in a 1-D cube. (Fixed in the
  0.11.0 pin, Phase 5S T1s: `cubecl-llvm` src/shared/builtins.rs:136-141 sets `PlanePos`
  for every GPU target; the kernels still derive it, and moving back to the builtin is a
  separate change.) `UNIT_POS_PLANE` (the reproducer), `sync_plane` and
  `sync_cube` (the tests) work.
- Every bit-for-bit test holds on CUDA in f32 and f64 (copies, scatters, frames, the
  hand-written GEMM, (B) against (A), rotation against its `mul_add` replica, P2P and
  leaf layouts against each other), and every operator stays within the Phase 4 bounds.
  The P2P pair-terms test passes on CUDA without Metal's subnormal-flushing allowance
  (CUDA's subnormal arithmetic itself is T3's to measure).
- Test budget (release, H100, one process per test file): the 56 CUDA tests in 34 s
  wall, 537 kernel variants and 18 s of first launches (compilation included), the
  slowest 0.54 s (`HarmonicsKernel`, f64). On the first run the leaf tests' first
  launches took 11.1 s against 7.2 s on the second (the driver's PTX cache in
  `CUDA_CACHE_PATH`, presumably). The whole ignored run (CUDA plus the CPU runtime's
  p = 20 sweep and GEMM of 1000 columns) in 55 s; the CPU runtime's 91 default tests on
  Grace in 24 s.

## Allowed dependencies
cubecl, cubek-matmul, cubek-std (the pinned workspace entries), tetraleaf-math, thiserror;
dev-dependencies: tetraleaf-ref, tetraleaf-tables, proptest. No MPI, no tetraleaf-plan, no
rayon. Anything else needs asking first.

## Test oracle
Plain host loops (buffers, zeroing, gather, scatter), bit for bit; `tetraleaf-ref`
(`direct`, `leaf`, `p2p`), `tetraleaf-math` and `tetraleaf-tables` (`MatrixSet::apply`,
`RotationTables`; for rotation M2L also a host `mul_add` replica of the kernel, bit for
bit; for plane-wave M2L a host `mul_add` replica of every step bit for bit, and
`tetraleaf_tables::plane_wave`'s functions and `PlaneWaveTables::m2l` per pair to rounding)
for the operator kernels, at the canonical frames, levels 2, 9 and 16 of a dyadic
domain.
