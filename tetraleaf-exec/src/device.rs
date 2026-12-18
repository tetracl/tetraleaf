//! The device path (Phase 4, C4.1; feature `gpu`): [`DeviceOperator`], the Laplace
//! operator with its data on a device of `tetraleaf-kernels`, and what an
//! [`Fmm`](crate::fmm::Fmm) reports about it ([`DeviceReport`], [`DeviceCounters`]).
//! The design is docs/design/device-path.md, signed off on 2026-10-03; its sections are
//! cited as §x.
//!
//! # Backends
//!
//! [`Backend`] chooses where the operators run: [`Backend::Host`] (the default, the host
//! path of [`operator`](crate::operator)), or a device of `tetraleaf-kernels`, a run-time
//! value, never a type parameter (§3.2):
//!
//! | Backend | Feature | Precisions | Runs here |
//! | --- | --- | --- | --- |
//! | [`Cpu`](Backend::Cpu) | `cpu` | f32, f64 | the CubeCL CPU runtime: the correctness backend |
//! | [`Metal`](Backend::Metal) | `metal` | f32 | wgpu with the MSL compiler, outside the macOS sandbox |
//! | [`Cuda`](Backend::Cuda) | `cuda` | f32, f64 | LLVM to NVPTX; type-checked in CI, run by hand on an H100 (Phase 4S) |
//!
//! Each feature enables `gpu`. A backend that is not compiled in, a device that cannot be
//! opened and a precision the device does not do arithmetic in (f64 on Metal) are
//! refused by [`FmmBuilder::build`](crate::fmm::FmmBuilder::build) with a
//! [`SettingsError`], agreed on every rank by step 1's
//! existing all-reduce of input errors. [`Backend::probe`] opens a device and returns
//! why it is unavailable, which the `Copy` error cannot carry. A device backend runs on
//! any number of ranks ([Several ranks](#several-ranks-phase-5-t8)).
//!
//! # Residency (§4.1, §4.3 option (a))
//!
//! Everything is allocated on the device at build, so no evaluation allocates there:
//!
//! | Data | On the device | Uploaded | Downloaded |
//! | --- | --- | --- | --- |
//! | multipoles, locals | one buffer each, the `LevelBuffers` layout, ghost boxes included | never (zeroed by a kernel), but on several ranks the received ghost multipoles and those of the replicated top, packed | never, but by host-fallback calls and on several ranks the sent multipoles, packed |
//! | source store | the `LeafStore` layout of CONVENTIONS §3.13, every leaf of the numbering (the ghost leaves last) | coordinates once at build; the charges (with dipoles the strengths, Phase 6 T8d) every evaluation, scattered into their slots; on several ranks the ghost tail every evaluation | never |
//! | target input | the `LeafStore` layout | once at build | never |
//! | target output | the `LeafStore` layout | never (zeroed) | once per evaluation (without the output pass on the device), and by host-fallback calls |
//! | output order (Phase 4S T9) | with the output pass on the device: every target's point in leaf order and leaf, the leaves' offsets (u32) and scales (f64), [`OutputOrder`] | once at build | never |
//! | caller-ordered output (Phase 4S T9) | with the output pass on the device: φ, then ∇φ, of every target in the caller's order, o N_t values | never (written by `gather_output`) | once per evaluation, instead of the target output |
//! | plan views | one index buffer per array ([`DeviceViews`]) | once at build | never |
//! | geometry | box and leaf indices ([`BoxCoordinates`], [`LeafCoordinates`]) | once at build | never |
//! | tables | the dense octant tables of M2M and L2L; the dense M2L tables under `Dense`, expanded from the classes under `Classes` (§6.8); the M2L family of the rotation tables under `Rotation` (T10); for a family whose level calls may take the library GEMM, also its library copy (matrices at 256-byte aligned strides) | once at build | never |
//! | translation plans (T8, T9, T10) | per M2M, L2L and dense M2L level call on the device: the tile schedule of the hand-written GEMM, or the padded gather indices of the library GEMM; per rotation M2L level call, its rows with a pair | once at build | never |
//! | translation scratch (T8, T9) | the gathered inputs and products of the widest chunk, shared by every level call | never (allocated at build) | never |
//! | exchange buffers (Phase 5 T8) | on several ranks: the packed sent multipoles, the packed received boxes of the replicated top, one level's packed received ghost multipoles, one reduction level's packed sent multipoles and received children (Phase 5S T6), and their columns (u32) | the columns once at build; the received values every evaluation | the sent values every evaluation |
//!
//! Before allocating, [`DeviceOperator::new`] sums the bytes of every buffer and refuses a
//! configuration that does not fit in the memory the device reports as available
//! ([`SettingsError::DeviceMemory`]), because CubeCL panics when an allocation fails
//! (§4.6).
//!
//! The `Evaluator` keeps its host stores. It tells the operator of every data movement
//! outside the operator calls through `FmmOperator::host_data` (`tetraleaf_plan::operator::
//! HostData`, Phase 5 T7), and the device mirrors each one. On one rank the only one that
//! moves data is `reset`'s zeroing (§4.2), at whose `HostData::Reset` the device zeroes
//! its stores; [`begin_evaluation`](DeviceOperator::begin_evaluation) then uploads the
//! charges and scatters them into the source store. The exchanges move nothing on one
//! rank; on several the device mirrors them too ([Several
//! ranks](#several-ranks-phase-5-t8)). The points are uploaded once per build by
//! [`load_points`](DeviceOperator::load_points), from copies of the evaluator's source
//! store and target input that `build` takes after its step 8.
//! [`read_output`](DeviceOperator::read_output) downloads the target output once, or with
//! the output pass on the device (Phase 4S T9, [`OutputPass`]) first makes φ and ∇φ in the
//! caller's order on the device (`tetraleaf_kernels::movement::gather_output`, one launch) and
//! downloads those instead: as many values, so the transfers below do not change. Since
//! Phase 4S T11 the download is read in place in CubeCL's host memory
//! ([`DeviceOutput`], [`OutputValues`], `Device::download_view`): the operator keeps no
//! host copy of the target output, only a mirror for host-fallback calls of L2P, M2P and
//! P2P ([`DeviceReport::host_mirror_bytes`]); and the charges are uploaded from the
//! caller's buffer without a copy (`Device::write_owned`).
//!
//! **Per evaluation**, with every kind on the device (T11): one upload of N_s s bytes
//! (the charges), one download of o N_t s bytes (the target output) and one sync (the
//! download), for N_s sources, N_t targets, s bytes per value and o = 1, or 4 with
//! gradients; on several ranks the exchanges' transfers and one more sync, and one per
//! level of the upward reduction at which the rank sends (Phase 5S T6; [Several
//! ranks](#several-ranks-phase-5-t8)). Host-fallback calls add their own transfers (next
//! section).
//!
//! # Host fallback (§7)
//!
//! Every operator kind can run on the host ([`OperatorKind`], [`Placement`]); a kind
//! runs there if [`FmmBuilder::host_fallback`](crate::fmm::FmmBuilder::host_fallback)
//! names it. **From T10, every kind has a device kernel under every strategy** (next
//! sections), so a kind runs on the host only by request. A host-fallback level call
//!
//! 1. downloads its device inputs and its output region into host mirrors (exact
//!    copies);
//! 2. builds the same batch with the call's own level, index and views, the mirrors for
//!    multipoles, locals and target output, and the evaluator's own slices for sources
//!    and target input (which `Fmm` keeps current on the host);
//! 3. runs the wrapped [`LaplaceOperator`]'s own method, so the bodies are those of the
//!    host path, serially or on the `Fmm`'s pool;
//! 4. uploads its output region.
//!
//! | Kind (level l) | Downloaded before | Uploaded after |
//! | --- | --- | --- |
//! | P2M | multipoles of l | multipoles of l |
//! | M2M (either pass) | multipoles of l and l + 1 (one range) | multipoles of l |
//! | M2L | multipoles of l, locals of l | locals of l |
//! | P2L | locals of l | locals of l |
//! | L2L | locals of l − 1 and l (one range) | locals of l |
//! | L2P | locals of l, the level's target output | the level's target output |
//! | M2P | multipoles of l + 1, the level's target output | the level's target output |
//! | P2P | the level's target output | the level's target output |
//!
//! A call whose view has no entry, or a leaf call whose leaves have no target, adds
//! nothing and moves nothing. Every download is one sync. With every kind on the host
//! the device path's output equals the host path's bit for bit (§7.3): the device stores
//! start from the same +0.0, every transfer is a copy, and the same operator, built as
//! `build` builds the host operator, runs on the same data in the same order.
//!
//! # P2P on the device (T6)
//!
//! P2P runs on the device by default: one launch of `tetraleaf_kernels::p2p::p2p` per level
//! whose near view has an entry and whose leaves have a target, from the level's near view,
//! the leaf indices, the point offsets and the device stores, adding into the device target
//! output. It moves no data, so the P2P rows of the table above vanish from an evaluation's
//! transfers; L2P and M2P before it on the same level (on the device, or on the host
//! fallback, which uploads its output region first) add to the target output before P2P
//! does (the order of `evaluate_leaves`, all on one stream). The layout is fixed at
//! build ([`DeviceReport::p2p_layout`]): by default the CPU layout on the CPU runtime, whose
//! units per cube `threads(n)` caps, and the cube layout of 64 units on Metal and CUDA
//! (device-path.md §6.2). The kernel follows CONVENTIONS §3.13, "Device kernels", and adds
//! each target's sources in the order of the host path, so its output agrees with the host
//! P2P within the device P2P contract (docs/phase4/README.md, "Accuracy measures"), not bit
//! for bit; `host_fallback` with [`OperatorKind::P2p`] restores the host P2P.
//!
//! # The leaf operators on the device (T7)
//!
//! P2M, P2L, L2P and M2P run on the device by default: one launch of
//! `tetraleaf_kernels::leaf::{p2m, p2l, l2p, m2p}` per level whose view has an entry (and,
//! for L2P and M2P, whose leaves have a target), from the level's view, the box and leaf
//! indices, the point offsets and the device stores, adding into the device multipoles
//! (P2M), locals (P2L) or target output (L2P, M2P). They move no data, so their rows of
//! the table above vanish from an evaluation's transfers. The order of every target is
//! the host path's (the plan's rows, points in point order), the frames are formed on the
//! device from the integer indices, and the harmonics by the recursion of `tetraleaf-math`
//! (CONVENTIONS §3.5, §3.13), so the output agrees with the host path within the FMM
//! bounds, not bit for bit (contraction, device-path.md §9.2). The layout is fixed at
//! build ([`DeviceReport::leaf_layout`]): by default the CPU layout on the CPU runtime,
//! whose units per cube `threads(n)` caps, and the cube layout of 64 units with tiles of
//! 32 points on Metal and CUDA (device-path.md §6.3;
//! [`FmmBuilder::device_leaf_layout`](crate::fmm::FmmBuilder::device_leaf_layout)).
//! `host_fallback` with any of the four kinds restores its host operator.
//!
//! # M2M and L2L on the device (T8)
//!
//! M2M (both passes) and L2L run on the device by default, for every strategy: the
//! grouped translation of `tetraleaf_kernels::translate` with the dense octant tables (built
//! here under `Rotation`, through `table_cache` when given), per level call a gather of
//! the view's input columns in batch order, one grouped GEMM over the level's octants and
//! a reduction per parent in row order (M2M) or a scatter-add (L2L, one parent per child):
//! three launches per chunk, with no transfer (device-path.md §6.4). The plans (chunks,
//! tile schedules) are built and uploaded at build, one per level and view, and the
//! scratch is allocated once, sized by the widest chunk under the scratch budget
//! ([`FmmBuilder::device_scratch_budget`](crate::fmm::FmmBuilder::device_scratch_budget),
//! default 128 MB, 2 GB on CUDA); the chunks do not change the bits. The GEMM is fixed per level call at
//! build ([`DeviceReport::translations`]): the hand-written kernel in the backend's layout
//! ([`DeviceReport::gemm_layout`]), or, under
//! [`DeviceGemm::Auto`] and [`DeviceGemm::Library`] in f32 at p ≥ 8 on a GPU, the library
//! matmul (CMMA, named explicitly) where a probe at build accepts the level's shape and
//! its element types keep f32 (the input-precision guard). The hand-written GEMM sums each
//! product in a fixed order with explicit fmas and adds it into the output once, so the
//! device and the host (`MatrixSet::apply`, which adds each product into the output)
//! differ by rounding: the output agrees with the host path within the FMM bounds, not
//! bit for bit; under `Rotation` the host's M2M and L2L are rotations, the device's dense.
//! `host_fallback` with [`OperatorKind::M2m`] or [`OperatorKind::L2l`] restores the host
//! operator.
//!
//! # Dense M2L on the device (T9)
//!
//! M2L runs on the device by default under `Dense` and `Classes`: per level the same
//! grouped translation with the level's V view, grouped by the 316 offsets in index
//! order, and the dense M2L tables (`M2lTables`, through `table_cache` when given; under
//! `Classes` the 316 matrices of `M2lClasses::expand`, uploaded once and dropped on the
//! host, which keeps its class tables for the fallback; [`DeviceReport::strategy_name`]
//! says "Classes, run as dense on the device"; §6.8). Per chunk of offsets within the
//! scratch budget: a gather of the source multipoles in batch order, one grouped GEMM and
//! a reduction that adds each box's products into its local in row order, so each box
//! meets its offsets in index order; three launches per chunk, no transfer. The GEMM is
//! fixed per level at build ([`DeviceReport::translations`]): by default
//! ([`DeviceGemm::Auto`]) the hand-written kernel at every p and precision, because the
//! library's padding made it slower on every FMM level measured (see [`DeviceGemm`]);
//! under [`DeviceGemm::Library`], in f32 at p ≥ 8 on a GPU, the library matmul (CMMA,
//! named explicitly) where every chunk shape passes a probe and the input-precision
//! guard, padded per chunk to its widest offset batch
//! ([`TranslationReport::gemm_columns`]), and the hand-written kernel otherwise. The output
//! agrees with the host path within the FMM bounds, not bit for bit (the GEMM adds each
//! product into the local once, the host each term). Under `Rotation` M2L runs the rotation
//! kernel (next section); `host_fallback` with [`OperatorKind::M2l`] restores the host
//! operator under every strategy.
//!
//! # The fused gather, the reduction by chunk and the shared-memory GEMM (Phase 6 T7)
//!
//! The grouped level calls of M2M, L2L and dense M2L take three settings of
//! `tetraleaf_kernels::translate` (C6.1; its module docs), none of which changes a bit of the
//! output: the gather ([`FmmBuilder::device_gather`](crate::fmm::FmmBuilder::device_gather):
//! separate, or fused into the hand-written GEMM's loads, two launches per chunk instead of
//! three and no gathered scratch: its chunks fill the budget with products alone, twice as
//! wide, and the scratch holds gathered columns only for the plans that gather), the
//! reduction ([`FmmBuilder::device_reduction`](crate::fmm::FmmBuilder::device_reduction):
//! by chunk, the default, which visits each row's entries once per level call, or Phase 4's
//! walk of every row once per chunk) and the shared-memory GEMM (`DeviceGemm::Shared`).
//! Under [`DeviceGemm::Auto`] the static rule takes the layout and the gather by backend,
//! precision and p (`tune::static_layout`, `tune::static_gather`), and the tuner offers the
//! shared-memory layout and the other gather as candidates; a gather the builder names holds
//! for every level call. [`TranslationReport`] gives each call's gather and reduction, and
//! [`TranslationReport::launches`] its launches. `tests/device_common` checks every variant
//! against the hand-written device evaluation bit for bit in every device scenario.
//!
//! The 316 dense tables take 316 (p + 1)⁴ values on the device, in MB (10⁶ bytes); the
//! library copy, uploaded only where the library may run (f32, p ≥ 8, a GPU, under
//! [`DeviceGemm::Library`]), as much
//! again (each matrix padded to 256 bytes):
//!
//! | p | 3 | 8 | 12 | 16 | 18 | 20 |
//! | --- | ---: | ---: | ---: | ---: | ---: | ---: |
//! | f32 | 0.32 | 8.29 | 36.1 | 106 | 165 | 246 |
//! | f64 | 0.65 | 16.6 | 72.2 | 211 | 329 | 492 |
//!
//! # Rotation M2L on the device (T10)
//!
//! Under `Rotation` M2L runs on the device by default: one launch of
//! `tetraleaf_kernels::rotation::m2l` per level whose V view has a pair, from the level's V
//! view and the M2L family of the host's `RotationTables`, uploaded once in its own storage
//! (the accessors of `ShiftTables` concatenated, the geometry of each offset as four `u32`;
//! `tetraleaf-tables` unchanged), adding into the device locals. Each box's row is one cube
//! of the cube layout (or a unit's share of the CPU layout), which walks the row in offset
//! order and repeats `ShiftTables::apply` step for step for each pair (z-rotation,
//! y-blocks, coaxial step, y-blocks back, z-rotation back; the coaxial step alone on the z
//! axis), with an explicit fma per multiply–add and the last step added into the box's
//! accumulator, which started from the local as L2L left it (device-path.md §6.6). It
//! moves no data. Its rows are uploaded at build; the layout is fixed at build
//! ([`DeviceReport::rotation_layout`]): the CPU layout on the CPU runtime, whose units per
//! cube `threads(n)` caps, and a cube of (p + 1)² units rounded up to the plane size on
//! Metal and CUDA. M2M and L2L stay the dense octant GEMMs (previous sections), whose
//! tables are built or loaded here under `Rotation`. The host rounds every product before
//! adding it and the kernel fuses them, so the output agrees with the host path within the
//! FMM bounds, not bit for bit. The tables take 94 B + 64 p + 15 C values with
//! B = (p + 1)(2p + 1)(2p + 3)/3 and C = (p + 1)(p + 2)(2p + 3)/6, and 5,056 bytes of
//! geometry, in MB:
//!
//! | p | 3 | 8 | 12 | 16 | 18 | 20 |
//! | --- | ---: | ---: | ---: | ---: | ---: | ---: |
//! | f32 | 0.04 | 0.39 | 1.16 | 2.58 | 3.59 | 4.85 |
//! | f64 | 0.07 | 0.77 | 2.31 | 5.15 | 7.18 | 9.69 |
//!
//! # Plane-wave M2L on the device (Helmholtz CH7.5b)
//!
//! Under `PlaneWave` M2L runs merge and shift on the device ("PlaneWave, merge and shift on
//! the device"; docs/helmholtz/tasks/CH7.5b.md), the kernels of `tetraleaf_kernels::plane_wave`
//! (CONVENTIONS §3.14; Helmholtz CH7.5a), the default since Helmholtz CH7.5c measured it
//! (tetraleaf-validate/results/helmholtz-ch7-5c.md; signed off 2026-11-06). With
//! [`FmmBuilder::device_plane_wave`](crate::fmm::FmmBuilder::device_plane_wave)`(`[`DevicePlaneWave::Dense`]`)`
//! it runs as `Dense` instead ("PlaneWave, run as dense on the device", Phase 6 T13: the
//! dense tables, built or loaded here, and the output of `Dense` bit for bit). The device's
//! `Auto` resolves to `PlaneWave` on CUDA at f64 p = 6–20 and f32 p = 6–10 since Helmholtz
//! CH7.5e (`tune::static_strategy`), and never on Metal or the CPU runtime. Merge and shift:
//!
//! - **tables**: the host operator's `PlaneWaveTables` (its λ nodes, powers, cos and sin,
//!   frame rotations, source and child shifts) uploaded once, as they are; no dense M2L
//!   tables;
//! - **lists**, built at build from each level's V view in the host's order
//!   (`src/operator_plane_wave.rs`): the parents in index order (consecutive boxes of one
//!   parent key), each with its computed children (those with a V row), its sources by
//!   slot from their rows, per direction (`Direction::ALL`) every accumulator whose mask
//!   meets the computed children over its slots present in ascending order, and per
//!   computed child with any accumulator an incoming block (its accumulators in order,
//!   then its child shift) and a local item (its six incoming blocks), the frames added
//!   0, 1, 2 into the local as L2L left it;
//! - **chunks**: a level call runs in chunks of whole parents whose scratch (six wave
//!   blocks per distinct source, the accumulators and the incoming blocks, 2H values each,
//!   for all m vectors) fits
//!   [`device_plane_wave_budget`](crate::fmm::FmmBuilder::device_plane_wave_budget)
//!   (default [`default_plane_wave_budget`]: 1 GB on Metal, the translation scratch budget
//!   elsewhere; Helmholtz CH7.5c), at least one
//!   parent each; the m vectors are columns, the chunk's lists repeated per vector on the
//!   columns b m + v; four launches per chunk (`outgoing`, `merge`, `gather`, `local`), no
//!   transfer; one scratch for the widest chunk, allocated at build and counted in the
//!   memory check with the tables and lists;
//! - **layout**: [`DevicePlaneWaveLayout::resolve`], the CPU layout on the CPU runtime
//!   (units capped by `threads(n)`), a cube of 128 units on Metal and on CUDA to p = 12 and
//!   of 256 units on CUDA from p = 13 (Helmholtz CH7.5c, measured), unless
//!   [`FmmBuilder::device_plane_wave_layout`](crate::fmm::FmmBuilder::device_plane_wave_layout)
//!   names a cube (Helmholtz CH7.5c; every layout the same bits)
//!   ([`DeviceReport::plane_wave_layout`]); the calls in [`DeviceReport::plane_waves`].
//!
//! Every accumulator, incoming block and local has one owner and sums in a fixed order
//! that depends on the geometry and the V rows of its computed children alone, so the
//! output is the same at every budget, from evaluation to evaluation and build to build,
//! and on P ranks the one-rank device output's bit for bit wherever the other kinds are
//! (with them on the host fallback: `tests/mpi_exec/`). The kernels fuse each product
//! into its sum where the host rounds products apart, so the output agrees with the host's
//! `PlaneWave` within the FMM bounds, not bit for bit (CH7.5a: each step bit for bit a host
//! `mul_add` replica). `host_fallback` with [`OperatorKind::M2l`] runs the host's
//! `PlaneWave`.
//!
//! # Transfer accounting
//!
//! The operator counts every upload and download (calls and bytes), every launch, every
//! sync and every timing window, of the build and of the last evaluation
//! ([`DeviceCounters`]), and splits the transfers by the data they move ([`DataKind`],
//! [`Traffic`]).
//!
//! # The device FMM (T11): scheduling, syncs and stage timing (§8)
//!
//! **By default every operator kind runs on the device**, under every strategy, and
//! [`DeviceReport::placement`] says so; [`host_fallback`](crate::fmm::FmmBuilder::host_fallback)
//! stays as a test aid. The data stay on the device for the whole evaluation, and an
//! evaluation moves the design's minimum: the charges up (one upload of N_s s bytes) and
//! the output down (one download of o N_t s bytes), nothing else.
//!
//! Every level call queues its launches on the one stream and returns: no launch waits
//! for another, and **an evaluation syncs once**, at the download of the output, where
//! launch errors also surface (§8.2). The top levels stay on the device, since a host
//! call there would cost a sync (§6.7). The launches per evaluation (§8.1), with c the
//! offset chunks of a dense M2L level call (one with the default scratch budget, unless
//! a level's V batches exceed it):
//!
//! | Stage | Launches |
//! | --- | --- |
//! | `reset`, `begin_evaluation` | 3 zero kernels at `HostData::Reset` (multipoles, locals, target output; none for an empty store) and the charge scatter |
//! | the exchanges, several ranks (Phase 5 T8) | per reduction level (Phase 5S T6) the gather of the multipoles the upward reduction sends (if the rank sends at the level) and the scatter of the children it receives (if it receives); the gather of the sent multipoles (if the rank sends), the scatter of the received boxes of the replicated top (if any), the scatter of each level's received ghost multipoles (per level with a ghost box) |
//! | upward, local pass | per level: P2M 1; M2M 3 per chunk (gather, GEMM, reduction; 2 with the fused gather, Phase 6 T7) |
//! | upward, global pass | per level the M2M of the owned `Global` boxes (Phase 5S T5): 3 per chunk (2 fused); on one rank the root's: 3 (2 fused), none if the root is a leaf |
//! | downward | per level: L2L 3 per chunk (gather, GEMM, scatter-add; 2 fused); M2L 3 c (dense; 2 c fused) or 1 (rotation); P2L 1 |
//! | leaves | per level: L2P 1, M2P 1, P2P 1 |
//! | `read_output` | with the output pass on the device (Phase 4S T9): the gather, if there is a target |
//!
//! A level call whose view has no entry launches nothing. The level calls of dense M2L
//! are not merged into one GEMM over every level (§6.7 allows it): it would save at most
//! two launches per level with a V list, which T11 measured as a negligible share of an
//! evaluation. On Metal and CUDA neither uploads nor launches wait; on the CPU runtime
//! the stream drains before a host write and before every launch with shared memory
//! (F10), which costs time but no extra sync of the operator and changes no value.
//!
//! **Stage timing** ([`StageTiming`], [`DeviceReport::stage_timing`]): `Fmm` times every
//! stage on the host, which on a device measures the enqueueing of its launches (the
//! default, [`StageTiming::Enqueue`]); [`synchronous_stages`](crate::fmm::FmmBuilder::synchronous_stages)
//! times them whole on every backend, at a sync per stage. With
//! [`device_timestamps`](crate::fmm::FmmBuilder::device_timestamps), where the device
//! times on itself (Metal with timestamp queries, CUDA by events;
//! `tetraleaf_kernels::Device::times_on_device`), each stage with device work also runs in a
//! timing window ([`open_stage`](DeviceOperator::open_stage),
//! [`close_stage`](DeviceOperator::close_stage); five per evaluation, one per
//! [`DeviceStage`]), which submits the queued work without waiting for it; the windows
//! are read after the download, and `Fmm` returns their times in
//! [`StageTimings::device`](crate::fmm::StageTimings::device). They add no sync, launch
//! nothing and change no bit (tested on Metal), but they are opt-in: on Metal the device
//! runs independent passes of neighbouring stages concurrently, so the windows overlap
//! and their sum exceeds the evaluation's wall time (T11 measured 11.9 ms of stage spans
//! in a 7.3 ms evaluation), adjacent windows sometimes report the same span, and the
//! flushes double the enqueue time (about 0.3–0.6 ms). A stage's time is its span on the
//! device, not its share of the evaluation. A window the device did not time itself (it
//! waited: a wgpu stream that found the device's timestamp queries spent) turns the
//! windows off for the later evaluations of the operator. The CPU runtime drains its
//! stream at both ends of a window, so there no window is opened.
//!
//! **Kind timing** (Phase 4S T5, [`KindTiming`](crate::fmm::KindTiming)): `Fmm` times
//! every level call with an entry in its view around the operator's method, which does not
//! change. With `Synchronous` it calls [`sync`](DeviceOperator::sync) after each such call
//! (on the device or the host fallback) and once after
//! [`begin_evaluation`](DeviceOperator::begin_evaluation); with `Device`, where the device
//! times on itself, it brackets each call of a device kind with
//! [`open_call_window`](DeviceOperator::open_call_window) and
//! [`close_call_window`](DeviceOperator::close_call_window), one window per call and no
//! sync, and resolves the windows after [`read_output`](DeviceOperator::read_output). Both
//! are counted in [`DeviceCounters::evaluation`] (syncs, windows). On Metal the call
//! windows overlap and misattribute time between calls, so they are not a breakdown
//! there; on CUDA they do not overlap (`KindTiming::Device`).
//!
//! # Autotune (T12, C4.7; [`crate::tune`])
//!
//! Every grouped level call keeps the GEMM choice it was built with (the GEMM, the layout
//! of its operands and the chunk budget; [`TranslationReport`]), and the P2P layout is one
//! choice: under `DeviceGemm::Auto` and `DeviceP2pLayout::Auto` each is the choice of its
//! decision, one per (kind, pair bucket) and one per points-per-leaf bucket. At build the
//! operator takes them from the decisions taken earlier in the build (the M2L GEMM timed
//! with the strategy), from the tuning cache, or by the static rule, and builds every plan
//! with its choice. With a tuning cache that lacks a decision, the operator provides for
//! every candidate (the library copies of the tables where the library applies, the
//! scratch of its padded layout), times the candidates at the end of
//! [`new`](DeviceOperator::new) (the GEMMs, on its own buffers, each on the largest level
//! call of its bucket) and in [`load_points`](DeviceOperator::load_points) (P2P, after the
//! points are uploaded), rebuilds the plans whose choice changed, and releases what no
//! chosen plan needs; the report's tables, scratch and memory follow. The M2L strategy
//! itself is decided before the operator exists (`tune_strategy`), since it decides
//! the tables. Every decision, with where its choice came from and its candidates' times,
//! is in [`DeviceReport::tuning`]. Tuning launches belong to the build counters; an
//! evaluation zeroes every buffer the tuning wrote, so the output does not depend on it.
//!
//! # Determinism (requirement 6)
//!
//! Every launch and transfer is issued from the thread that calls the operator, so they
//! run in order on one CubeCL stream; host-fallback calls are bit-identical for every
//! thread count. The launch sequence, the chunks, the tile schedules, the layouts and the
//! GEMM of every level call are fixed at build from the plan, the device and the choices
//! of the build (static rule, cache or tuning, T12), so for a fixed tree, backend, device,
//! build and choices the output is bit-identical from evaluation to evaluation, and from
//! build to build of the same input with the same choices (tested on every
//! `tests/mpi_exec/` scenario, and for builds from one tuning cache in
//! `tests/device_tune.rs`). Timing windows change nothing.
//!
//! # Differences from the host path (§9.2)
//!
//! With every kind on the device the output agrees with the host path's within the FMM
//! bounds of docs/phase4/README.md (relative L2 1e-12 in f64, 1e-5 in f32, φ and ∇φ),
//! not bit for bit: the device GEMMs add each product into the output once, in their own
//! order, the rotation and leaf kernels fuse multiply–adds, and P2P follows the device
//! formulation of CONVENTIONS §3.13, "Device kernels". The errors against the direct sum
//! are those of the host path (`tests/device_fmm.rs`, the C4.8 gate). Under `Rotation`
//! the host translates M2M and L2L by rotation and the device by the dense octant
//! tables; `Classes` runs as dense on the device.
//!
//! # Errors (§12)
//!
//! A failed upload or allocation at build is
//! [`FmmError::Device`], agreed on every rank by `build`'s one all-reduce after the
//! device operator's build (Phase 5 T8). During an evaluation the operator
//! keeps the first failure, skips its remaining device work (the evaluator's stages
//! still run to the end), and [`read_output`](DeviceOperator::read_output) returns it;
//! `Fmm::evaluate` then returns `FmmError::Device`, and so does every later evaluation.
//! On several ranks a failure can surface at a mid-evaluation download of sent
//! multipoles (the reduction's or the exchanges'), after which the rank sends the host
//! store's zeros and its neighbours
//! compute wrong values without knowing: `Fmm::evaluate` agrees every rank's outcome by
//! one all-reduce after the output's download, before the backward move, so the rank that
//! failed returns `FmmError::Device` and the others `FmmError::OtherRank`; from then on
//! the kept error rides on the agreement of the charge length (docs/design/
//! distributed-fmm.md §7.5, decision 12). No rank blocks in an exchange while another has
//! failed: every rank runs the stages to the end. [`inject_error`](DeviceOperator::inject_error)
//! (doc-hidden, `Fmm::inject_device_error`) is the test hook. A violated invariant (a
//! malformed view, an exchange list naming a box the plan does not hold) panics, as on the
//! host path.
//!
//! # Threads (§11)
//!
//! With [`Backend::Cpu`] no rayon pool is built: `threads(n)` caps the units per cube of
//! the CPU runtime's launches at n ([`tetraleaf_kernels::Device::limit_units`]), and at the
//! node's cores over its ranks where that is smaller (Phase 5 T8, [`RankPlacement::cpu_units`];
//! the report says so), so the rank keeps at most n of CubeCL's workers busy in them (the
//! movement kernels and the CPU layouts of P2P, the leaf operators and the GEMM), and
//! host-fallback kinds run serially. Kernels with shared memory
//! or barriers (the GPU layouts of P2P, if chosen there) keep their own cube size on the
//! CPU runtime. With Metal or CUDA the pool of `threads(n)` is built as on the
//! host path and serves only host-fallback kinds; a fallback call waits for the device
//! (its download) before its body runs on the pool, and every launch is issued from the
//! calling thread, so the pool is idle whenever device work runs. Worker threads never
//! launch and never call MPI.
//!
//! # Several charge vectors (Phase 6 T5)
//!
//! With `FmmBuilder::vectors` m > 1 (C6.3; docs/design/optimisation.md §4) the device holds
//! m columns of (p + 1)² values per box, 3 + m values per source and m or 4 m per target,
//! the layouts of the host (CONVENTIONS §3.13, "Several charge vectors"), and every kernel
//! gives each vector the one-vector operations, so vector v of the output is the one-vector
//! device `Fmm`'s on vector v, bit for bit, where the choices of the build are the same
//! (on the CPU runtime and CUDA always; on Metal the library GEMM, whose acceptance depends
//! on the shape, may take one m and not another):
//!
//! - **the grouped translations and rotation M2L** run on views with m columns per box
//!   (`Columns`: box b's vector v is column b m + v; row t m + v has the entries of row t
//!   with sources s m + v; each batch's pairs (t, s) become (t m + v, s m + v)), so the
//!   GEMM's columns grow by m, each column meeting its sources in the plan's row order, and
//!   no kernel changes. The GEMM decisions are keyed by the plan's pairs, so a tuning
//!   cache gives an FMM of any m the same choices; the chunks are sized by the m columns,
//!   and unless the builder names a budget a choice's budget is per vector (m times its
//!   bytes, at most an eighth of the device's memory; `vector_settings`), since Phase 4's
//!   reduction of `Accumulate::Rows` walked every entry of a row once per chunk and m
//!   times the chunks cost m² (measured on Metal); with the reduction by chunk (Phase 6
//!   T7) a smaller budget costs only the chunks' own work, so on Metal the budget adds up
//!   at most [`METAL_BUDGET_VECTORS`] vectors' worth and on CUDA one vector's; the M2L
//!   strategy is tuned on one vector's shapes;
//! - **P2M, P2L, L2P, M2P and P2P** launch once per level call as before, the cubes of the
//!   vectors along z (`SourceInputs::vectors`, `TargetInputs::vectors`,
//!   `P2pInputs::vectors`): the cube at z = v runs the one-vector kernel on vector v's
//!   charges or expansions and outputs (the harmonics and distances formed per vector);
//! - **the charges** are uploaded once, m per source (`strength_slots` with m), and the
//!   output downloaded once, o m per target; with the output pass on the device
//!   `gather_output` makes the m vectors' outputs one after the other;
//! - **the exchanges** gather and scatter one column of m (p + 1)² values per box, the
//!   ghost tail (3 + m) values per point.
//!
//! **Per evaluation**: the transfers of the formulas below with m times the bytes of the
//! charges, the output, the ghost tail and the multipoles moved, and the same launches and
//! syncs (`tests/device_common::expected_evaluation`, extended; docs/design/device-path.md
//! §14). [`DeviceReport::vectors`] names m, [`TranslationReport::pairs`] counts m pairs per
//! pair of the plan.
//!
//! # Dipoles (Phase 6 T8, T8d)
//!
//! With dipole sources (`FmmBuilder::sources`, C6.4; docs/design/optimisation.md §7.4,
//! §7.5) P2M, P2L and P2P, the kinds that read the source chunks, run the dipole kernels of
//! `tetraleaf-kernels` (Phase 6 T8d; `SourceKind`, the host's `SourceType`): P2P
//! `tetraleaf_kernels::p2p` with the moments' terms after each source leaf's charges, P2M and
//! P2L `tetraleaf_kernels::leaf` with the gradient ladders (CONVENTIONS §3.13, "Device
//! kernels", "Dipoles"). Phase 6 T8 ran them on the host fallback; T8 measured it at
//! 55–97 % of a device evaluation on Metal (`tetraleaf-validate/results/phase6-dipoles.md`).
//!
//! - **The source store** holds the chunk layout of 6 or 7 values per point with the
//!   strengths: [`begin_evaluation`](DeviceOperator::begin_evaluation) uploads w = 3 or 4
//!   values per local source (its charge, if any, then its moment in units of its leaf, as
//!   the host's charge load scales it: `Fmm` scales the forwarded moments on the host before
//!   the upload) and scatters them by the strength slots ([`DeviceViews::charge_slots`]):
//!   one upload of w N_s s bytes and one launch, as for charges with w = m.
//! - **Placement**: every kind on the device by default; `host_fallback` keeps a kind on the
//!   host, and with every kind there the output is the host path's bit for bit (the device
//!   still takes the strengths, as it takes the charges).
//! - **Layouts**: the P2P layout under `DeviceP2pLayout::Auto` is the static rule with
//!   dipoles, never a tuned or cached one (the tuning cache's P2P decisions are the charge
//!   kernel's); a named layout is checked for the dipole tile (6 values per source,
//!   `P2pLayout::check_sources`).
//! - **Several ranks**: unchanged; the ghost tail carries 6 or 7 values per point.
//!
//! # Several ranks (Phase 5 T8)
//!
//! docs/design/distributed-fmm.md §7, signed off on 2026-10-08. A device backend runs on
//! any number of ranks, and every check of the device path holds there against the host
//! path on the same ranks: every kind on the host fallback bit for bit, the default
//! placement within the FMM bounds.
//!
//! **Residency.** The device stores have the plan's layouts, ghost slots included: the
//! multipoles and locals of every held box (the ghost boxes and the other ranks' boxes of
//! the replicated top too), and the source store of every leaf of the numbering, the ghost leaves
//! last, with their owners' counts, which `Fmm::build` takes from the evaluator's source
//! exchange; the device operator is therefore built after the evaluator and swapped in
//! for its host operator. The ghost data never stage through a host copy of a device
//! store (C5.2): the packed buffers are the exchanges' own, and the host holds them only
//! between a transfer and MPI.
//!
//! **The exchanges on the device.** At each `HostData` event of the evaluator
//! ([`ExchangeLists`], the index lists the build copies from the exchanges; G_s ghost
//! source points, S^red_l and R^red_l the boxes the upward reduction of level l sends and
//! receives (Phase 5S T6; docs/design/scale-out.md §4.5), B_o and B_r this rank's boxes
//! of the replicated top and the other ranks' that this rank holds (Phase 5S T5; before it
//! the coarse blocks of the coarse gather), S_l and R_l the boxes sent and received on
//! level l, n_c = (p + 1)²):
//!
//! | Event | On the device | Transfers |
//! | --- | --- | --- |
//! | `Reset` | the three zero kernels | none |
//! | `SendSources` | nothing: `Fmm` writes the charges of the sent leaves into the host's source chunks, where the exchange reads them (the coordinates are there from the build) | none |
//! | `ReceivedSources` | one upload of the host's ghost tail (coordinates and charges) into the device's | 4 G_s s up |
//! | `SendMultipoles` | one `gather_columns` of this rank's boxes of the top and every level's sent boxes into a packed buffer, one download, and the host writes each column into its slot of the host store | (B_o + Σ_l S_l) n_c s down, 1 sync |
//! | `ReceivedTop` | one upload of the other ranks' boxes of the top it holds (packed on the host from the gathered buffer) and one `scatter_columns` into the multipoles | B_r n_c s up |
//! | `SendReduction(l)` | one `gather_columns` of the level's sent boxes (own blocks and the owned `Global` boxes the global M2M of the level formed on the device) into a packed buffer, one download, and the host writes each column into its slot of the host store | S^red_l n_c s down, 1 sync |
//! | `ReceivedReduction(l)` | one upload of the level's receive buffer and one `scatter_columns` into the multipoles, before the global M2M that reads them | R^red_l n_c s up |
//! | `ReceivedMultipoles(l)` | one upload of the level's receive buffer and one `scatter_columns` into the multipoles | R_l n_c s up |
//!
//! A call with nothing to move does nothing. **Per evaluation**, with every kind on the
//! device: up N_s s + 4 G_s s + Σ_l R^red_l n_c s + B_r n_c s + Σ_l R_l n_c s in one call
//! for the charges, one if G_s > 0, one per reduction level with R^red_l > 0, one if
//! B_r > 0 and one per level with R_l > 0; down o N_t s + Σ_l S^red_l n_c s + (B_o + Σ_l
//! S_l) n_c s in one call for the output, one per reduction level with S^red_l > 0 and
//! one if anything else is sent; so **1 + [anything sent] + r_s syncs, at most 2 + r_s**,
//! r_s the reduction levels at which the rank sends (scale-out.md §4.5: Phase 5's two
//! syncs become 2 + r_s, because the multipoles a level sends are formed on the device by
//! the global M2M of that level and must reach the host before that level's exchange,
//! which comes before the next level's M2M; at most 7 levels measured, T5); one gather
//! launch per download of sent multipoles and one scatter per upload of received ones
//! (design §7.2). On one rank every list is empty, and an evaluation is Phase 4's minimum:
//! the charges up, the output down, one sync. [`DeviceCounters`] count the exchanges'
//! transfers by [`DataKind`] (`GhostSources`, `SentReduction`, `ReceivedReduction`,
//! `SentMultipoles`, `TopMultipoles`, `ReceivedMultipoles`; the received multipoles per
//! level in [`DeviceCounters::received_levels`], the reduction's in
//! [`DeviceCounters::reduction_levels`]); `tests/device_common` checks them against
//! `Fmm::exchange_sizes` on every scenario and rank count. The scatters assign (`tetraleaf_kernels::movement::scatter_columns`): a
//! scatter-add into zeroed slots would turn a received −0.0 into +0.0, and so break the
//! bit identity of the host fallback.
//!
//! **Memory** added per rank, allocated at build, nothing per evaluation: the packed sent
//! multipoles (B_o + Σ S_l) n_c s, the replicated top's receive buffer B_r n_c s, one receive buffer
//! of max_l R_l n_c s reused level after level (one stream orders each upload after the
//! scatter that read the buffer before it), the upward reduction's (Phase 5S T6) send
//! buffer of max_l S^red_l n_c s (each level's download waits for its gather) and receive
//! buffer of max_l R^red_l n_c s, reused level after level likewise, and the columns
//! (u32), in [`DeviceReport::exchange_bytes`]; the ghost slots of the stores in
//! [`DeviceReport::ghost_bytes`]. Both are counted in the memory check before anything is
//! allocated.
//!
//! **A device per rank** (design §7.4). `Fmm::build` splits the communicator by node once
//! (`split_shared`) and records the rank's place ([`RankPlacement`],
//! [`DeviceReport::ranks`]). `tetraleaf_kernels::Device::open` takes no index, and both
//! machines of the phase have one GPU: every rank opens the default device of its
//! backend. On the CPU runtime the ranks of a node share its cores: the units per cube are
//! `threads(n)`, capped at the cores over the node's ranks (GPU-shaped layouts chosen by
//! the builder keep their own cube size). With Metal every rank opens the one GPU; with
//! CUDA every rank opens the one H100 in its own process, time-sliced (no MPS), compiling
//! the kernels once per process. Ranks sharing a device are a correctness check only, never
//! timed as scaling (docs/phase5/README.md, decision 3).
//!
//! **Tuning** (design §7.6). Tuned choices can change bits, and ranks tuning alone on a
//! shared device would time each other's work. With a tuning cache on several ranks, rank
//! 0 alone tunes, reads and writes the cache, and broadcasts its M2L strategy before the
//! tables are built (one broadcast per build); every other rank takes it, with the static
//! rule for the GEMMs and the P2P layout, and touches no cache file
//! ([`RankPlacement::follows_rank0`]). Every rank so resolves the same strategy, and two
//! runs with the same cache give the same bits on every rank. Without a cache every rank
//! takes the static rule, as on one rank.
//!
//! **Errors**: one all-reduce per evaluation agrees a device error of any rank
//! ([Errors](#errors-12)).
//!
//! # Example
//!
//! The FMM of the crate example on the CPU runtime, which with every kind on the host
//! fallback gives the host path's output bit for bit:
//!
//! ```no_run
//! use tetraleaf_exec::fmm::{Backend, FmmBuilder};
//!
//! let universe = mpi::initialize().expect("MPI initialises once");
//! let comm = universe.world();
//! let points: Vec<[f64; 3]> = (0..10_000)
//!     .map(|i| {
//!         let t = i as f64;
//!         [(0.37 * t).sin(), (0.71 * t).cos(), (0.13 * t).sin()]
//!     })
//!     .collect();
//! let charges = vec![1.0; points.len()];
//!
//! let builder = FmmBuilder::<f64>::new(6).gradients(true);
//! let mut host = builder.build(&points, &points, &comm).unwrap();
//! let mut device = builder
//!     .clone()
//!     .backend(Backend::Cpu)
//!     .build(&points, &points, &comm)
//!     .expect("the CPU runtime is compiled in");
//! assert_eq!(host.evaluate(&charges).unwrap(), device.evaluate(&charges).unwrap());
//! let report = device.device_report().expect("a device backend");
//! let counters = device.device_counters().expect("a device backend");
//! println!("{report}\nlast evaluation: {:?}", counters.evaluation);
//! ```

use std::any::Any;
use std::collections::{HashMap, HashSet};
use std::fmt;
use std::ops::{Deref, Range};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use mpi::traits::Equivalence;
use tetraleaf_kernels::leaf::{LeafLayout, SourceInputs, TargetInputs};
use tetraleaf_kernels::movement::{
    OutputOrder, gather_columns, gather_output, scatter_columns, scatter_values, zero,
};
use tetraleaf_kernels::p2p::{P2pInputs, P2pLayout};
pub use tetraleaf_kernels::plane_wave::PlaneWaveLayout;
use tetraleaf_kernels::plane_wave::{
    CHILDREN as PLANE_CHILDREN, DIRECTIONS, LambdaNode, NO_BLOCK, PlaneWaveArrays, PlaneWaveLists,
    PlaneWavePlan, PlaneWaveScratch, PlaneWaveTables as DevicePlaneWaves,
};
pub use tetraleaf_kernels::rotation::RotationLayout;
use tetraleaf_kernels::rotation::{
    Alignment as DeviceAlignment, RotationArrays, RotationPlan, RotationTables as DeviceRotation,
    Shift as DeviceShift,
};
use tetraleaf_kernels::translate::{
    Accumulate, DEFAULT_SCRATCH_BYTES, GroupedPlan, Operands, Orientation, PlanSettings, PlanSize,
    Tables, TranslationScratch, default_scratch_bytes, grouped,
};
pub use tetraleaf_kernels::translate::{Gather, Gemm, GemmLayout, Reduction};
use tetraleaf_kernels::view::{
    BoxCoordinates, GroupedArrays, GroupedView, IndexView, LeafCoordinates, PointOffsets,
};
pub use tetraleaf_kernels::view::{CsrImage, GroupedImage};
use tetraleaf_kernels::{
    BackendKind, Device, DeviceBuffer, DeviceElement, DeviceFloat, DeviceSlice, DeviceSliceMut,
    HostValues, IndexBuffer, KernelError, SourceKind, TimingWindow, WindowTime,
};
pub use tetraleaf_kernels::{Counters, DeviceInfo};
use tetraleaf_octree::morton;
use tetraleaf_plan::exchange::{MultipoleExchange, ReductionExchange, TopExchange};
use tetraleaf_plan::index::BoxIndex;
use tetraleaf_plan::lists::{Csr, GroupedCsr, VList};
use tetraleaf_plan::operator::{
    FmmOperator, FmmSizes, HostData, L2l, L2p, M2l, M2m, M2p, P2l, P2m, P2p, UpwardPass,
};
use tetraleaf_plan::plan::Plan;
use tetraleaf_plan::store::{LeafStore, LevelBuffers};
use tetraleaf_tables::cache::{Stored, TableKind};
#[cfg(test)]
use tetraleaf_tables::geometry::m2l_offsets;
#[cfg(test)]
use tetraleaf_tables::plane_wave::geometry::{SLOTS, slot_of};
use tetraleaf_tables::plane_wave::{Direction, MergeGeometry};
use tetraleaf_tables::rotation::{Alignment, Operator as RotationOperator, ShiftTables};
use tetraleaf_tables::{
    CacheOutcome, L2lTables, M2lTables, M2mTables, MatrixSet,
    PlaneWaveTables as HostPlaneWaveTables, RotationTables as HostRotationTables, TableCache,
};

use crate::driver::BoxCall;
use crate::driver::plane::{self, Part, PlaneKernel, Slots};
use crate::fmm::{
    Backend, DeviceGather, DeviceGemm, DeviceLeafLayout, DeviceP2pLayout, DevicePlaneWave,
    DevicePlaneWaveLayout, DeviceReduction, DeviceStage, DeviceStageTimings, FmmError, MAX_LEVELS,
    OperatorKind, OutputPass, Placement, SettingsError,
};
use crate::operator::{LaplaceOperator, SimdScalar, SourceType};
use crate::tables::M2lStrategy;
use crate::tune::{
    Candidate, Decision, GemmChoice, GemmKind, MIN_TUNED_PAIRS, Rejection, Tuner, TuningReport,
    bucket, gemm_candidates, library_applies, p2p_candidates, static_gemm, static_p2p,
    static_strategy, time_launches,
};

mod build;
mod calls;
mod evaluation;
mod output;
mod plane_wave;
mod report;
mod settings;
mod state;
mod translations;
mod tuning;
mod views;

use calls::output_mirror;
use evaluation::{MIRRORS, device_error};
use output::DevicePass;
pub use output::{CallerOrder, DeviceOutput, OutputValues};
#[cfg(test)]
use plane_wave::plane_wave_parents_before;
use plane_wave::{PlaneWaveChunk, PlaneWaveHostArrays, plane_wave_chunks, plane_wave_parents};
pub use report::{
    DeviceCounters, DeviceReport, DeviceTable, PlaneWaveReport, RotationReport, StageTiming,
    TranslationReport,
};
pub(crate) use settings::open_device;
pub use settings::{
    CUDA_PLANE_WAVE_WIDE_FROM, CUDA_PLANE_WAVE_WIDE_UNITS, DeviceOptions, ExchangeLists,
    METAL_PLANE_WAVE_BUDGET, RankPlacement, default_plane_wave_budget,
};
use state::{
    CallId, DeviceStores, DeviceTables, Exchanges, GROUPED, LevelCall, Packed, Translations,
};
pub use translations::{METAL_BUDGET_VECTORS, RotationHostArrays};
use translations::{
    ScratchColumns, key_index, named_gather, plan_level_call, translation_reports, vector_settings,
};
pub(crate) use tuning::{precision_of, tune_strategy};
use views::{ColumnViews, Columns};
pub use views::{DeviceViews, LevelViews, LevelViewsImage, ViewsImage};

/// The precisions of the device operator, f32 and f64: the bounds of the host operator
/// and of the table cache, and a float type of `tetraleaf-kernels`.
pub trait DeviceScalar: DeviceFloat + SimdScalar + Stored + Equivalence + Default {}

impl<T: DeviceFloat + SimdScalar + Stored + Equivalence + Default> DeviceScalar for T {}

/// The kinds of data the device operator moves, for the transfer accounting
/// ([`DeviceCounters`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DataKind {
    /// The leaf-scaled source coordinates (with zero charges) and target positions:
    /// once per build.
    Points,
    /// The plan views, the point offsets of the leaf stores, the charge slots, the plans
    /// of the device translations (T8, T9) and, with the output pass on the device, the
    /// output order (Phase 4S T9: every target's point and leaf, the leaves' offsets and
    /// scales): once per build.
    Indices,
    /// The box and leaf indices: once per build.
    Geometry,
    /// The translation tables: once per build.
    Tables,
    /// The charges (with dipoles the strengths, Phase 6 T8d): once per evaluation.
    Charges,
    /// The target output: once per evaluation.
    Output,
    /// The ghost tail of the source store, which the source exchange received (Phase 5
    /// T8): one upload per evaluation on a rank with ghost leaves.
    GhostSources,
    /// The multipoles the upward reduction sends to the owners of their parents, packed
    /// (Phase 5S T6): one download per reduction level at which the rank sends
    /// ([`DeviceCounters::reduction_levels`]).
    SentReduction,
    /// The children the upward reduction received, packed (Phase 5S T6): one upload per
    /// reduction level at which the rank receives ([`DeviceCounters::reduction_levels`]).
    ReceivedReduction,
    /// The multipoles the evaluation sends, this rank's boxes of the replicated top and
    /// every level's sent boxes, packed (Phase 5 T8): one download per evaluation on a
    /// rank that sends.
    SentMultipoles,
    /// The other ranks' boxes of the replicated top that this rank holds, which its
    /// all-gather received (Phase 5S T5; the coarse blocks of the coarse gather before):
    /// one upload per evaluation on a rank that holds one.
    TopMultipoles,
    /// The ghost multipoles the multipole exchange received, packed (Phase 5 T8): one
    /// upload per level with a ghost box ([`DeviceCounters::received_levels`]).
    ReceivedMultipoles,
    /// Multipoles moved by host-fallback calls.
    FallbackMultipoles,
    /// Locals moved by host-fallback calls.
    FallbackLocals,
    /// Target output moved by host-fallback calls.
    FallbackTargetOutput,
}

impl DataKind {
    /// Every kind, in report order.
    pub const ALL: [Self; 15] = [
        Self::Points,
        Self::Indices,
        Self::Geometry,
        Self::Tables,
        Self::Charges,
        Self::Output,
        Self::GhostSources,
        Self::SentReduction,
        Self::ReceivedReduction,
        Self::SentMultipoles,
        Self::TopMultipoles,
        Self::ReceivedMultipoles,
        Self::FallbackMultipoles,
        Self::FallbackLocals,
        Self::FallbackTargetOutput,
    ];

    /// A short name for reports.
    pub fn name(self) -> &'static str {
        match self {
            Self::Points => "points",
            Self::Indices => "indices",
            Self::Geometry => "geometry",
            Self::Tables => "tables",
            Self::Charges => "charges",
            Self::Output => "output",
            Self::GhostSources => "ghost sources",
            Self::SentReduction => "sent reduction",
            Self::ReceivedReduction => "received reduction",
            Self::SentMultipoles => "sent multipoles",
            Self::TopMultipoles => "replicated top",
            Self::ReceivedMultipoles => "received multipoles",
            Self::FallbackMultipoles => "fallback multipoles",
            Self::FallbackLocals => "fallback locals",
            Self::FallbackTargetOutput => "fallback target output",
        }
    }
}

impl fmt::Display for DataKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Uploads and downloads of one kind of data: calls and bytes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Traffic {
    /// Host-to-device copies.
    pub uploads: u64,
    /// Bytes copied to the device.
    pub upload_bytes: u64,
    /// Device-to-host copies, each one sync.
    pub downloads: u64,
    /// Bytes copied to the host.
    pub download_bytes: u64,
}

impl Traffic {
    /// The transfers between two readings of a device's counters.
    fn between(before: Counters, after: Counters) -> Self {
        Self {
            uploads: after.uploads - before.uploads,
            upload_bytes: after.upload_bytes - before.upload_bytes,
            downloads: after.downloads - before.downloads,
            download_bytes: after.download_bytes - before.download_bytes,
        }
    }

    /// The sum of two.
    fn plus(self, other: Self) -> Self {
        Self {
            uploads: self.uploads + other.uploads,
            upload_bytes: self.upload_bytes + other.upload_bytes,
            downloads: self.downloads + other.downloads,
            download_bytes: self.download_bytes + other.download_bytes,
        }
    }
}

/// The transfers of a build or an evaluation by [`DataKind`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TrafficByData([Traffic; DataKind::ALL.len()]);

impl TrafficByData {
    /// The transfers of one kind of data.
    pub fn get(&self, data: DataKind) -> Traffic {
        self.0[data as usize]
    }

    /// The transfers of every kind together.
    pub fn total(&self) -> Traffic {
        self.0.iter().fold(Traffic::default(), |a, &b| a.plus(b))
    }

    fn add(&mut self, data: DataKind, traffic: Traffic) {
        self.0[data as usize] = self.0[data as usize].plus(traffic);
    }
}

/// The kinds with a device kernel (T6, T7, T8, T9, T10): on the device unless
/// `host_fallback` names them; M2L under every strategy (dense under `Dense` and
/// `Classes`, T9; the rotation kernel under `Rotation`, T10).
const DEVICE_KINDS: [OperatorKind; 8] = [
    OperatorKind::P2m,
    OperatorKind::M2m,
    OperatorKind::M2l,
    OperatorKind::P2l,
    OperatorKind::L2l,
    OperatorKind::L2p,
    OperatorKind::M2p,
    OperatorKind::P2p,
];

/// The strengths of the device's source store for the host's source type (Phase 6 T8d;
/// module documentation, "Dipoles").
fn source_kind(sources: SourceType) -> SourceKind {
    match sources {
        SourceType::Charges => SourceKind::Charges,
        SourceType::Dipoles => SourceKind::Dipoles,
        SourceType::ChargesAndDipoles => SourceKind::ChargesAndDipoles,
    }
}

/// The leaf operators among them (T7).
const LEAF_KINDS: [OperatorKind; 4] = [
    OperatorKind::P2m,
    OperatorKind::P2l,
    OperatorKind::L2p,
    OperatorKind::M2p,
];

/// The host copies of the multipoles and locals that host-fallback calls work on.
#[derive(Debug)]
struct Mirrors<T> {
    multipoles: LevelBuffers<T>,
    locals: LevelBuffers<T>,
    /// The target output, with L2P, M2P or P2P on the host: the kinds that write it
    /// (Phase 4S T11; before, the operator always held it, as the download target).
    target_output: Option<LeafStore<T>>,
}

/// The device with the accounting of its transfers and the first failure of an
/// evaluation.
#[derive(Debug)]
struct Link {
    device: Device,
    traffic: TrafficByData,
    error: Option<KernelError>,
}

impl Link {
    /// Runs `op` on the device unless an earlier operation failed, counts its transfers
    /// as `data`, and keeps its failure.
    fn run<R>(
        &mut self,
        data: DataKind,
        op: impl FnOnce(&mut Device) -> Result<R, KernelError>,
    ) -> Option<R> {
        if self.error.is_some() {
            return None;
        }
        let before = self.device.counters();
        let result = op(&mut self.device);
        self.traffic
            .add(data, Traffic::between(before, self.device.counters()));
        result.map_err(|error| self.error = Some(error)).ok()
    }

    /// [`run`](Self::run) at build, where a failure ends the build.
    fn build<R>(
        &mut self,
        data: DataKind,
        op: impl FnOnce(&mut Device) -> Result<R, KernelError>,
    ) -> Result<R, FmmError> {
        match self.run(data, op) {
            Some(value) => Ok(value),
            None => Err(FmmError::Device(
                self.error
                    .take()
                    .map_or_else(String::new, |error| error.to_string()),
            )),
        }
    }
}

/// Which level store a host-fallback transfer moves.
#[derive(Clone, Copy, Debug)]
enum Level {
    Multipoles,
    Locals,
}

/// The Laplace operator with its data on a device, and a host fallback per operator
/// kind; see the [module documentation](self).
///
/// It wraps the [`LaplaceOperator`] that runs its host-fallback kinds, built as
/// `FmmBuilder::build` builds the host operator, and implements [`FmmSizes`] and
/// [`FmmOperator`] for the `Evaluator`, whose `host_data` mirrors the evaluator's data
/// movements on the device. [`Fmm`](crate::fmm::Fmm) drives the evaluation boundary:
/// [`begin_evaluation`](Self::begin_evaluation) after the evaluator's `reset`,
/// [`read_output`](Self::read_output) after its stages.
pub struct DeviceOperator<T: DeviceScalar> {
    host: LaplaceOperator<T>,
    link: Link,
    placement: [Placement; 8],
    /// The layout of the device P2P, fixed at build.
    p2p_layout: P2pLayout,
    /// The layout of the device leaf operators, fixed at build.
    leaf_layout: LeafLayout,
    stores: DeviceStores<T>,
    /// `nlevels + 1` offsets of the levels in the multipole and local buffers, in values.
    level_offsets: Vec<usize>,
    views: DeviceViews,
    tables: DeviceTables<T>,
    translations: Translations<T>,
    mirrors: Option<Mirrors<T>>,
    /// The point offsets of the target leaves (`nleaves + 1`) in the target output's
    /// `LeafStore` layout, on the device and in [`DeviceOutput::LeafOrder`].
    output_offsets: Vec<usize>,
    /// The values per target point of the target output: 4 with gradients, else 1.
    output_point_size: usize,
    /// With the output pass on the device (Phase 4S T9): its order and output buffer.
    pass: Option<DevicePass<T>>,
    /// The exchanges' packed buffers and lists (Phase 5 T8).
    exchanges: Exchanges<T>,
    report: DeviceReport,
    build_counters: Counters,
    build_traffic: TrafficByData,
    evaluation_counters: Counters,
    /// Whether stages are timed by timing windows ([`StageTiming::DeviceTimestamps`]);
    /// turned off for good if a window was not timed on the device.
    stage_windows: bool,
    /// The open timing window of the current stage.
    window: Option<TimingWindow>,
    /// The closed windows of this evaluation, resolved by `read_output`.
    pending: Vec<(DeviceStage, WindowTime)>,
    /// The device times of the stages of the last evaluation.
    stage_timings: Option<DeviceStageTimings>,
    /// The settings the operator was built with.
    options: DeviceOptions,
    /// The tuner until the points are loaded (T12): the translations are tuned at the end
    /// of [`new`](Self::new), P2P in [`load_points`](Self::load_points), which ends it.
    tuner: Option<Tuner>,
    /// Per level, the local leaves of its P2P level call and their near-field pairs
    /// (targets times sources over the near list), for the P2P decision.
    p2p_levels: Vec<(Range<usize>, usize)>,
    /// The mean points per local leaf, (N_s + N_t) / (2 leaves) rounded up: the bucket of
    /// the P2P decision.
    mean_points: usize,
}

impl<T: DeviceScalar> fmt::Debug for DeviceOperator<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("DeviceOperator")
            .field("report", &self.report)
            .field("error", &self.link.error)
            .finish_non_exhaustive()
    }
}

/// The bytes of a CSR view of `nrows` rows and `len` entries on the device.
fn csr_bytes(nrows: usize, len: usize) -> u64 {
    Device::buffer_bytes::<u32>(nrows + 1) + Device::buffer_bytes::<u32>(len)
}

/// The bytes of the views of every level, the grouped ones with m columns per box.
fn view_bytes(plan: &Plan, columns: &ColumnViews) -> u64 {
    plan.levels()
        .iter()
        .zip(&columns.levels)
        .map(|(lists, grouped)| {
            let csr = |view: &Csr| csr_bytes(view.nrows(), view.len());
            csr(lists.p2m())
                + grouped.m2m_local.bytes()
                + grouped.m2m_global.bytes()
                + grouped.l2l.bytes()
                + grouped.v.bytes()
                + csr(lists.x())
                + csr(lists.near())
                + csr(lists.w())
                + csr(lists.l2p())
        })
        .sum()
}

/// CSR point offsets of `counts`, as `u32`.
fn point_offsets(counts: &[usize]) -> Result<Vec<u32>, KernelError> {
    let mut offsets = Vec::with_capacity(counts.len() + 1);
    let mut total = 0usize;
    offsets.push(0);
    for &n in counts {
        total += n;
        offsets.push(u32::try_from(total).map_err(|_| KernelError::TooLarge {
            what: "leaf store",
            len: total,
        })?);
    }
    Ok(offsets)
}

/// The position of every strength in a source store with `counts` points per leaf and the
/// strengths of `kind` (m = `vectors` charges, a moment, or a charge and a moment per
/// point; CONVENTIONS §3.13, "Source chunks" and "Several charge vectors"), in the order of
/// the evaluation's upload: leaf order, the w strengths of a point together (its charges,
/// or its charge and then its moment). With s values per point and P_j the first point of
/// leaf j: charge v of point k at s P_j + 3 n_j + m k + v; with dipoles (m = 1) moment
/// component c of point k at s P_j + 3 n_j + q n_j + 3 k + c, q = 1 with charges and 0
/// without, and its charge at s P_j + 3 n_j + k.
fn strength_slots(
    counts: &[usize],
    kind: SourceKind,
    vectors: usize,
) -> Result<Vec<u32>, KernelError> {
    let total: usize = counts.iter().sum();
    let size = kind.point_size(vectors);
    let charges = if kind.has_charges() { vectors } else { 0 };
    let strengths = size - 3;
    let mut slots = Vec::with_capacity(strengths * total);
    let slot = |at: usize| {
        u32::try_from(at).map_err(|_| KernelError::TooLarge {
            what: "source store",
            len: size * total,
        })
    };
    let mut start = 0usize;
    for &n in counts {
        let first = start + 3 * n;
        for k in 0..n {
            for v in 0..charges {
                slots.push(slot(first + charges * k + v)?);
            }
            if kind.has_dipoles() {
                for c in 0..3 {
                    slots.push(slot(first + charges * n + 3 * k + c)?);
                }
            }
        }
        start += size * n;
    }
    Ok(slots)
}

/// The arrays of a grouped view of the plan.
fn grouped_arrays<G: Copy + Into<usize>>(view: &GroupedCsr<G>) -> GroupedArrays<'_, G> {
    GroupedArrays {
        row_offsets: view.row_offsets(),
        sources: view.sources(),
        groups: view.groups(),
        batch_offsets: view.batch_offsets(),
        batch_targets: view.batch_targets(),
        batch_sources: view.batch_sources(),
    }
}

/// What [`Fmm`](crate::fmm::Fmm) needs of a device operator, for either precision: the
/// operator is created for the concrete f32 or f64 ([`driver`]) and held as
/// `Box<dyn DeviceDriver<T>>`, so `Fmm` keeps its bounds.
pub(crate) trait DeviceDriver<T: SimdScalar>: FmmOperator<Value = T> + Send {
    fn host(&self) -> &LaplaceOperator<T>;
    fn host_mut(&mut self) -> &mut LaplaceOperator<T>;
    fn load_points(
        &mut self,
        sources: &LeafStore<T>,
        target_input: &LeafStore<T>,
    ) -> Result<(), FmmError>;
    fn begin_evaluation(&mut self, charges: Vec<T>);
    fn open_stage(&mut self);
    fn close_stage(&mut self, stage: DeviceStage);
    fn stage_timings(&self) -> Option<DeviceStageTimings>;
    fn sync(&mut self);
    fn open_call_window(&mut self) -> Option<TimingWindow>;
    fn close_call_window(&mut self, window: TimingWindow) -> Option<WindowTime>;
    fn read_output(&mut self) -> Result<DeviceOutput<'_, T>, KernelError>;
    fn download_target_output(&mut self) -> Result<LeafStore<T>, KernelError>;
    fn report(&self) -> &DeviceReport;
    fn counters(&self) -> DeviceCounters;
    fn download_views(&mut self) -> Result<ViewsImage, KernelError>;
    fn download_expansions(&mut self) -> Result<(Vec<T>, Vec<T>), KernelError>;
    fn inject_error(&mut self);
}

impl<T: DeviceScalar> DeviceDriver<T> for DeviceOperator<T> {
    fn host(&self) -> &LaplaceOperator<T> {
        DeviceOperator::host(self)
    }
    fn host_mut(&mut self) -> &mut LaplaceOperator<T> {
        DeviceOperator::host_mut(self)
    }
    fn load_points(
        &mut self,
        sources: &LeafStore<T>,
        target_input: &LeafStore<T>,
    ) -> Result<(), FmmError> {
        DeviceOperator::load_points(self, sources, target_input)
    }
    fn begin_evaluation(&mut self, charges: Vec<T>) {
        DeviceOperator::begin_evaluation(self, charges);
    }
    fn open_stage(&mut self) {
        DeviceOperator::open_stage(self);
    }
    fn close_stage(&mut self, stage: DeviceStage) {
        DeviceOperator::close_stage(self, stage);
    }
    fn stage_timings(&self) -> Option<DeviceStageTimings> {
        DeviceOperator::stage_timings(self)
    }
    fn sync(&mut self) {
        DeviceOperator::sync(self);
    }
    fn open_call_window(&mut self) -> Option<TimingWindow> {
        DeviceOperator::open_call_window(self)
    }
    fn close_call_window(&mut self, window: TimingWindow) -> Option<WindowTime> {
        DeviceOperator::close_call_window(self, window)
    }
    fn read_output(&mut self) -> Result<DeviceOutput<'_, T>, KernelError> {
        DeviceOperator::read_output(self)
    }
    fn download_target_output(&mut self) -> Result<LeafStore<T>, KernelError> {
        DeviceOperator::download_target_output(self)
    }
    fn report(&self) -> &DeviceReport {
        DeviceOperator::report(self)
    }
    fn counters(&self) -> DeviceCounters {
        DeviceOperator::counters(self)
    }
    fn download_views(&mut self) -> Result<ViewsImage, KernelError> {
        DeviceOperator::download_views(self)
    }
    fn download_expansions(&mut self) -> Result<(Vec<T>, Vec<T>), KernelError> {
        DeviceOperator::download_expansions(self)
    }
    fn inject_error(&mut self) {
        DeviceOperator::inject_error(self);
    }
}

/// `value` as a `U`, where `T` and `U` are one type: `SimdScalar` is implemented for f32
/// and f64 only, so generic code that has checked the type may convert between `T` and
/// the concrete type it names.
fn same_type<T: 'static, U: 'static>(value: T) -> U {
    *(Box::new(value) as Box<dyn Any>)
        .downcast::<U>()
        .unwrap_or_else(|_| panic!("the two types are one"))
}

/// Creates the device operator of `host` for the precision of `T` ([`DeviceOperator::new`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn driver<T: SimdScalar + Stored + Equivalence + Default>(
    host: LaplaceOperator<T>,
    device: Device,
    plan: &Plan,
    counts: (&[usize], &[usize]),
    exchanges: &ExchangeLists,
    caller: CallerOrder<'_>,
    options: &DeviceOptions,
    tuner: Tuner,
) -> Result<Box<dyn DeviceDriver<T>>, FmmError> {
    #[allow(clippy::too_many_arguments)]
    fn concrete<E: DeviceScalar, T: SimdScalar>(
        host: LaplaceOperator<T>,
        device: Device,
        plan: &Plan,
        counts: (&[usize], &[usize]),
        exchanges: &ExchangeLists,
        caller: CallerOrder<'_>,
        options: &DeviceOptions,
        tuner: Tuner,
    ) -> Result<Box<dyn DeviceDriver<T>>, FmmError> {
        let host: LaplaceOperator<E> = same_type(host);
        let operator = DeviceOperator::new(
            host, device, plan, counts, exchanges, caller, options, tuner,
        )?;
        let boxed: Box<dyn DeviceDriver<E>> = Box::new(operator);
        Ok(same_type(boxed))
    }
    match T::PRECISION {
        tetraleaf_tables::cache::Precision::F32 => concrete::<f32, T>(
            host, device, plan, counts, exchanges, caller, options, tuner,
        ),
        tetraleaf_tables::cache::Precision::F64 => concrete::<f64, T>(
            host, device, plan, counts, exchanges, caller, options, tuner,
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The trees of the oracle test: uniform at level 3, and the same with two octants of level 3
    /// refined once (balanced), as one rank's key types.
    fn test_trees() -> Vec<
        std::collections::HashMap<tetraleaf_octree::MortonKey, tetraleaf_octree::octree::KeyType>,
    > {
        use tetraleaf_octree::octree::KeyType;
        let uniform: Vec<_> = (0..512)
            .map(|i| morton::from_index_and_level([i % 8, (i / 8) % 8, i / 64], 3))
            .collect();
        let refined = [
            morton::from_index_and_level([0, 0, 0], 3),
            morton::from_index_and_level([5, 2, 6], 3),
        ];
        let mut adaptive: Vec<_> = uniform
            .iter()
            .copied()
            .filter(|k| !refined.contains(k))
            .collect();
        for &k in &refined {
            adaptive.extend(morton::children(k).expect("children"));
        }
        [uniform, adaptive]
            .into_iter()
            .map(|mut leaves| {
                leaves.sort_unstable();
                assert!(morton::is_complete_linear_and_balanced(&leaves));
                let mut map = std::collections::HashMap::new();
                for key in morton::get_interior_keys(&leaves) {
                    map.insert(key, KeyType::LocalInterior);
                }
                for &leaf in &leaves {
                    map.insert(leaf, KeyType::LocalLeaf);
                }
                map
            })
            .collect()
    }

    /// `plane_wave_parents` against the builder before Helmholtz CHA.6b, list for list, on every
    /// level of a uniform and an adaptive tree (p = 8).
    #[test]
    fn plane_wave_parents_are_the_builders_before_the_shared_traversal() {
        use tetraleaf_plan::plan::{Plan, PlanRules};
        let tables = HostPlaneWaveTables::<f64>::build(8);
        let mut parents = 0;
        for map in test_trees() {
            let nlevels = map.keys().map(|&k| morton::level(k)).max().expect("keys") + 1;
            let root = morton::root();
            let partition =
                tetraleaf_octree::octree::PartitionMap::new(vec![root], vec![0, 1], &[false], 0);
            let plan =
                Plan::from_key_types_with_rules(&map, nlevels, &partition, &PlanRules::default())
                    .expect("a plan");
            for (level, lists) in plan.levels().iter().enumerate() {
                let ours = plane_wave_parents(plan.index(), level, lists.v(), &tables);
                let before = plane_wave_parents_before(plan.index(), level, lists.v(), &tables);
                assert_eq!(ours.len(), before.len(), "level {level}");
                for (a, b) in ours.iter().zip(&before) {
                    assert_eq!(a.sources, b.sources, "level {level}");
                    assert_eq!(a.accumulators, b.accumulators, "level {level}");
                    assert_eq!(a.incoming, b.incoming, "level {level}");
                    assert_eq!(a.locals, b.locals, "level {level}");
                }
                parents += ours.len();
            }
        }
        assert!(parents > 64, "{parents} parents compared");
    }

    #[test]
    fn strength_slots_follow_the_source_chunks() {
        let charges = |counts: &[usize], m| strength_slots(counts, SourceKind::Charges, m);
        // Leaves of 2, 0 and 3 points: chunks of 8, 0 and 12 values.
        assert_eq!(charges(&[2, 0, 3], 1).unwrap(), vec![6, 7, 17, 18, 19]);
        assert_eq!(point_offsets(&[2, 0, 3]).unwrap(), vec![0, 2, 2, 5]);
        assert!(charges(&[], 1).unwrap().is_empty());
        // Two vectors (Phase 6 T5): chunks of 10, 0 and 15 values, the two charges of a
        // point together after the coordinates.
        assert_eq!(
            charges(&[2, 0, 3], 2).unwrap(),
            vec![6, 7, 8, 9, 19, 20, 21, 22, 23, 24]
        );
        // Dipoles (Phase 6 T8d): chunks of 12 and 18 values, the three components of a
        // moment together after the coordinates.
        assert_eq!(
            strength_slots(&[2, 3], SourceKind::Dipoles, 1).unwrap(),
            vec![6, 7, 8, 9, 10, 11, 21, 22, 23, 24, 25, 26, 27, 28, 29]
        );
        // Charges and dipoles: chunks of 14 and 21 values; per point its charge, then its
        // moment, the charges of a leaf before its moments.
        assert_eq!(
            strength_slots(&[2, 3], SourceKind::ChargesAndDipoles, 1).unwrap(),
            vec![
                6, 8, 9, 10, 7, 11, 12, 13, 23, 26, 27, 28, 24, 29, 30, 31, 25, 32, 33, 34
            ]
        );
    }

    /// The chunk budget of several vectors (Phase 6 T5): per vector unless named, capped at
    /// an eighth of the device's memory, the choice's own settings for one vector.
    #[test]
    fn vector_settings_scale_the_budget_unless_named() {
        let info = DeviceInfo {
            backend: tetraleaf_kernels::BackendKind::Metal,
            name: "Test Device".into(),
            compiler: "test<msl>".into(),
            cubecl_version: tetraleaf_kernels::CUBECL_VERSION,
            f32: true,
            f64: false,
            plane_size: (32, 32),
            max_shared_memory: 32_768,
            max_units_per_cube: 1024,
            max_cube_count: (65_535, 65_535, 65_535),
            max_memory: None,
        };
        let n = 81;
        let choice = GemmChoice {
            budget: 128 << 20,
            ..GemmChoice::hand_written(GemmLayout::default_for(&info, n))
        };
        assert_eq!(
            vector_settings(&choice, &info, (n, 1), None, DeviceReduction::ByChunk),
            choice.settings(&info, n)
        );
        let budget = |info: &DeviceInfo, m, named| {
            vector_settings(&choice, info, (n, m), named, DeviceReduction::ByChunk).budget
        };
        assert_eq!(budget(&info, 8, None), 8 * (128 << 20));
        assert_eq!(budget(&info, 8, Some(16 << 20)), 128 << 20);
        // On Metal at most eight vectors' worth, on CUDA one vector's (Phase 6 T7); on the
        // CPU runtime m.
        assert_eq!(budget(&info, 32, None), 8 * (128 << 20));
        let on = |backend| DeviceInfo {
            backend,
            ..info.clone()
        };
        assert_eq!(
            budget(&on(tetraleaf_kernels::BackendKind::Cuda), 32, None),
            128 << 20
        );
        assert_eq!(
            budget(&on(tetraleaf_kernels::BackendKind::Cpu), 32, None),
            32 * (128 << 20)
        );
        // An eighth of 4 GB is 512 MB: four vectors' worth, never below one vector's.
        let small = DeviceInfo {
            max_memory: Some(4 << 30),
            ..info.clone()
        };
        assert_eq!(budget(&small, 32, None), 512 << 20);
        let tiny = DeviceInfo {
            max_memory: Some(256 << 20),
            ..info
        };
        assert_eq!(budget(&tiny, 32, None), 128 << 20);
    }

    /// The plane-wave defaults by backend (Helmholtz CH7.5c): the layout by backend and p,
    /// a named cube as named; the budget 1 GB on Metal within an eighth of the memory, the
    /// translation budget elsewhere.
    #[test]
    fn plane_wave_defaults_follow_the_backend_and_p() {
        use tetraleaf_kernels::BackendKind::{Cpu, Cuda, Metal};
        let on = |backend, max_memory| DeviceInfo {
            backend,
            name: "Test Device".into(),
            compiler: "test".into(),
            cubecl_version: tetraleaf_kernels::CUBECL_VERSION,
            f32: true,
            f64: backend != Metal,
            plane_size: (32, 32),
            max_shared_memory: 32_768,
            max_units_per_cube: 1024,
            max_cube_count: (65_535, 65_535, 65_535),
            max_memory,
        };
        let auto = |info: &DeviceInfo, p| DevicePlaneWaveLayout::Auto.resolve(info, p);
        let cube = |units| PlaneWaveLayout::Cube { units };
        for p in [3, 12, 13, 20] {
            assert_eq!(auto(&on(Cpu, None), p), PlaneWaveLayout::Cpu);
            assert_eq!(auto(&on(Metal, None), p), cube(128));
            assert_eq!(
                DevicePlaneWaveLayout::Cube { units: 32 }.resolve(&on(Cuda, None), p),
                cube(32)
            );
        }
        assert_eq!(auto(&on(Cuda, None), 12), cube(128));
        assert_eq!(auto(&on(Cuda, None), 13), cube(256));
        assert_eq!(auto(&on(Cuda, None), 20), cube(256));
        let narrow = DeviceInfo {
            max_units_per_cube: 192,
            ..on(Cuda, None)
        };
        assert_eq!(auto(&narrow, 18), cube(192));

        assert_eq!(default_plane_wave_budget(&on(Metal, None)), 1 << 30);
        assert_eq!(
            default_plane_wave_budget(&on(Metal, Some(24 << 30))),
            1 << 30
        );
        assert_eq!(
            default_plane_wave_budget(&on(Metal, Some(4 << 30))),
            512 << 20
        );
        assert_eq!(
            default_plane_wave_budget(&on(Metal, Some(256 << 20))),
            128 << 20
        );
        assert_eq!(default_plane_wave_budget(&on(Cpu, None)), 128 << 20);
        assert_eq!(default_plane_wave_budget(&on(Cuda, None)), 2 << 30);
        assert_eq!(
            default_plane_wave_budget(&on(Cuda, Some(96 << 30))),
            default_scratch_bytes(&on(Cuda, Some(96 << 30)))
        );
    }

    /// The column views of several vectors (Phase 6 T5): rows and batches with m columns
    /// per box, v ascending within a box, and the plan's own arrays for one vector.
    #[test]
    fn columns_expand_rows_and_batches() {
        // Rows: box 0 takes sources 4 (group 1) and 1 (group 5), box 1 nothing, box 2
        // source 0 (group 2); the batches of groups 0 to 5 hold the same pairs.
        let view = GroupedArrays::<u8> {
            row_offsets: &[0, 2, 2, 3],
            sources: &[4, 1, 0],
            groups: &[1, 5, 2],
            batch_offsets: &[0, 0, 1, 2, 2, 2, 3],
            batch_targets: &[0, 2, 0],
            batch_sources: &[4, 0, 1],
        };
        let one = Columns::of(&view, 1);
        assert_eq!(one.row_offsets, view.row_offsets);
        assert_eq!(one.sources, view.sources);
        assert_eq!(one.groups, view.groups);
        assert_eq!(one.batch_offsets, view.batch_offsets);
        assert_eq!(one.batch_targets, view.batch_targets);
        assert_eq!(one.batch_sources, view.batch_sources);
        let two = Columns::of(&view, 2);
        assert_eq!(two.row_offsets, vec![0, 2, 4, 4, 4, 5, 6]);
        assert_eq!(two.sources, vec![8, 2, 9, 3, 0, 1]);
        assert_eq!(two.groups, vec![1, 5, 1, 5, 2, 2]);
        assert_eq!(two.batch_offsets, vec![0, 0, 2, 4, 4, 4, 6]);
        assert_eq!(two.batch_targets, vec![0, 1, 4, 5, 0, 1]);
        assert_eq!(two.batch_sources, vec![8, 9, 0, 1, 2, 3]);
    }

    #[test]
    fn traffic_by_data_adds_up() {
        let mut by = TrafficByData::default();
        let t = Traffic {
            uploads: 1,
            upload_bytes: 8,
            downloads: 2,
            download_bytes: 16,
        };
        by.add(DataKind::Charges, t);
        by.add(DataKind::Output, t);
        by.add(DataKind::Output, t);
        assert_eq!(by.get(DataKind::Output).downloads, 4);
        assert_eq!(by.total().upload_bytes, 24);
        assert_eq!(DataKind::ALL.len(), 15);
        assert!(
            DataKind::ALL
                .iter()
                .enumerate()
                .all(|(i, &k)| k as usize == i)
        );
    }

    #[test]
    fn same_type_converts_only_between_equal_types() {
        let x: f32 = same_type::<f32, f32>(1.5);
        assert_eq!(x, 1.5);
        assert!(std::panic::catch_unwind(|| same_type::<f32, f64>(1.5)).is_err());
    }
}
