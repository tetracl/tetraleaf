//! The MPI scenarios of `tetraleaf-exec`. Keep MPI initialisation in this one test: MPI
//! cannot be initialised again after finalisation within the same process. Add
//! scenarios to `cases`, not new `#[test]`s (T9, T10 and T11 extend it).
//!
//! Every scenario runs on any rank count: CI's root job runs one rank, its `run-tests-mpi`
//! job 2 and 4, and 8 run by hand (under an external timeout, with the loopback flags of
//! the root `CLAUDE.md` on macOS). Every rank generates the same global point set. The
//! two scenarios that drive the plan's evaluator directly pass the octree each rank's
//! share of the keys and load the points that fall into the rank's own leaves; the `Fmm`
//! scenarios pass each rank its share of the points, which `Fmm` moves to the ranks that
//! own their leaves (Phase 5 T6). "Several ranks (Phase 5 T6)" below lists what runs only
//! there.
//!
//! Scenarios:
//! - **table order against the plan** (CONVENTIONS §3.12): on a uniform level-3 tree in
//!   the dyadic domain, every (level, offset) batch of the V-list view has the offset
//!   index of its direction, both as its position in `V_LIST_DIRECTIONS` and as
//!   `m2l_offset_index`; every octant batch of the M2M and L2L views has the child
//!   index of its children; and the centre difference of every V pair, from
//!   `morton::physical_box`, is 2 r_l d exactly.
//! - **batched against per-pair**: on a small adaptive tree with W and X lists, points
//!   loaded by hand in the leaf-scaled layout of §3.13, the evaluator with
//!   `LaplaceOperator` and with `PerPair<LaplaceOperator>` gives bit-identical target
//!   output. As a smoke check (not the C3.2 gate, which is T9's), its potentials and
//!   gradients match the direct sum to a loose tolerance.
//!
//! The scenarios of `Fmm` (T9) compare with `direct_sum` in f64 over all sources at
//! every target, divided by 4π (the oracle expands 1/|x − y|, `Fmm` returns
//! Σ q / (4π |x − y|)). Error measure: relative L2 error over all targets of all ranks
//! (docs/phase3/README.md, "Error measures"), charges uniform in [−1, 1).
//! - **uniform cube, every strategy**: N = 2,000, sources equal to targets, the default
//!   tree; for p ∈ {2, 4, 6, 8} and `Dense`, `Classes` and `Rotation`, the error
//!   decreases with p and is below 1e-4 at p = 8, and the three strategies agree to
//!   1e-12 (relative L2 between them).
//! - **distinct and nested point sets**: sources and targets disjoint, and the sources
//!   a subset of the targets, p = 6.
//! - **gradients**: ∇φ against the `direct_sum` gradient, p = 6; the potentials equal
//!   those of the FMM without gradients bit for bit with the reference P2P, and to the
//!   tolerance of an ISA against the reference with the SIMD kernel (its potential-only
//!   loop contracts φ + q ρ into one fma).
//! - **uniform tree**: `max_level` 3, `max_points_per_leaf` 1, four points in every
//!   level-3 box of a supplied unit-cube domain: every leaf lies on level 3, the W and X
//!   lists are empty.
//! - **single leaf**: `max_level` 0, the root the only leaf: P2P alone, equal to the
//!   direct sum to 1e-14. On several ranks the root is the one coarse block: one rank
//!   owns the leaf and every point, the others have no leaf (O4, Phase 5 T4).
//! - **no targets on this rank**: rank 0 passes no targets and gets empty output; on
//!   several ranks it still owns the targets other ranks passed in its leaves.
//! - **input errors**: a supplied non-cubic domain, a point outside a supplied domain,
//!   p > 20, a non-finite point and a charge vector of the wrong length each give
//!   their `FmmError`, agreed on every rank.
//! - **f32 against f64**: p = 6; the f32 output against the f64 output, and both
//!   against the direct sum.
//! - **repeatability**: `evaluate` twice gives bit-identical output, and a second charge
//!   vector gives bit for bit the output of a fresh build with it.
//! - **ownership**: the same 600 points in two distributions that keep the order within
//!   every leaf, all on rank 0 and in consecutive blocks by rank: the outputs, gathered in
//!   point order, are equal bit for bit (Phase 5 T6; on one rank one run).
//!
//! Threads (T10, C3.5). MPI is initialised with `Threading::Funneled`, so that `Fmm` may
//! use threads. Error measure: exact equality of the bit patterns.
//! - Every `Fmm` evaluation above runs at one thread and again in a fresh build at 2, 4
//!   and 8 threads, through `evaluate_threaded`; every output equals the one-thread
//!   output bit for bit. Each threaded build reports its threads and MPI level
//!   (`Fmm::threading`), and the P2P buffer of every per-thread scratch set keeps its
//!   capacity through the evaluation (no allocation per pair). These builds share a
//!   table cache in `CARGO_TARGET_TMPDIR`, which loads tables bit for bit, so each
//!   table set is built once: in debug mode the table builds, not the evaluations,
//!   would otherwise take most of the minute the test may run.
//! - **batched against per-pair** also runs the operator with a pool of 2, 4 and 8
//!   threads (`LaplaceOperator::with_pool`), bit-identical to the serial operator.
//! - **threads, every strategy and precision**: an adaptive tree with W and X lists, in
//!   f32 and f64, `Dense`, `Classes` and `Rotation`, gradients off and on, at 1, 2, 4
//!   and 8 threads.
//! - **repeatability** also checks that two threaded evaluations agree bit for bit, and
//!   a threaded evaluation after a serial one (`Fmm::set_serial`) on the same `Fmm`.
//! - **input errors** also checks that `threads(0)` is rejected.
//!
//! Adaptive trees (T11, C3.3), where the W and X lists (M2P and P2L) are non-empty. Error
//! measure: as for T9, relative L2 against `direct_sum` divided by 4π over all targets,
//! unless stated otherwise. The distributions follow the rules of
//! `tetraleaf_validate::points` (this crate cannot depend on it), scaled to N = 2,000.
//! - **clustered distributions**: points on a sphere surface, in a Plummer sphere and in
//!   two Gaussian clusters, sources equal to targets, each with the largest refinement
//!   target of 16, 32 and 64 points per leaf at which its leaves lie on three levels.
//!   The leaves span at least three levels and W and X are non-empty. At p = 4 `Dense`,
//!   `Classes` and `Rotation` agree to 1e-12 (relative L2 between them); at p = 4 and 8
//!   the error is within twice that of the uniform cube at the same N (the C3.3 rule).
//!   In debug mode every strategy at p = 8 would take the whole minute, so p = 8 runs
//!   `Dense` alone here; every strategy at p = 8 on the trees of C3.3 is checked by the
//!   ignored `tests/adaptive.rs`.
//! - **strongly graded tree**: a dense blob of side 2⁻⁶ next to a sparse cloud, leaves
//!   on levels six or more apart, p = 8, φ and ∇φ.
//! - **coincident points in a level-16 leaf**: four refinement targets of points per
//!   leaf, and one level-16 leaf with 100 points (ten copies each of four positions, and
//!   60 points within 10⁻³ of its half-width of its centre) next to its seven siblings,
//!   in the unit domain, where the leaf-scaled coordinates are exact. The cloud around
//!   it carries no charge, so at the cluster every contribution is a P2P term: the
//!   largest error there, relative to the sum of the term magnitudes, is below 1e-14.
//!   Every output is finite, and copies of a point get the same output bit for bit
//!   (coincident pairs are excluded, as in `direct_sum`); the far field of the cluster
//!   at the cloud matches to 1e-2 (p = 4).
//! - **sources-only next to targets-only leaves**: sources and targets disjoint, by the
//!   parity of their level-2 cell, so every leaf holds one kind; some of each kind are
//!   U-list neighbours. p = 6, φ and ∇φ.
//! - **points on box faces and domain corners**: the points of the unit domain closest
//!   to its 8 corners, 12 edge midpoints and 6 face centres, and points with dyadic
//!   coordinates j / 2^m (m = 1–10) on the faces, edges and corners of boxes, half of
//!   them in a corner blob. p = 6, φ and ∇φ.
//!
//! Each runs through `evaluate_threaded` at 2, 4 and 8 threads, except the p = 8
//! evaluations and `Classes` and `Rotation` at p = 4 (one thread), to keep the debug
//! run under a minute.
//!
//! P2P kernels (Phase 3S T6, C3S.5). Every `Fmm` above runs the default kernel,
//! `P2pChoice::Auto` (the SIMD kernel on the ISA of `Isa::detect`). Error measures: exact
//! equality of the bit patterns, and the relative L2 difference of potential and
//! gradient from the `Reference` output over all ranks, 1e-13 in f64 and 1e-6 in f32.
//! - **batched against per-pair** runs the operator with `Reference` and with every
//!   ISA the machine offers: per-pair and 2, 4 and 8 threads equal the batched output
//!   bit for bit for each.
//! - `evaluate_every_kernel` repeats a scenario with `Reference` and every available
//!   ISA, each at 1, 2, 4 and 8 threads bit for bit, checks that `Auto` gives the output
//!   of the detected ISA bit for bit and that every ISA lies within the tolerance of
//!   `Reference`, and prints the kernels it ran. It runs in **gradients**, **single
//!   leaf**, **no targets on this rank**, **f32 against f64**, **threads, every
//!   strategy and precision** (`Dense`, f32 and f64, gradients off and on), **coincident
//!   points in a level-16 leaf** and **points on box faces and domain corners**: P2P
//!   alone, both precisions and both outputs, the coincident-pair rule and the extreme
//!   coordinates. The other scenarios run `Auto` only, to keep the debug run under a
//!   minute; the ignored `tests/accuracy.rs` and `tests/adaptive.rs` compare `Auto` with
//!   `Reference` on the large problems of C3.2 and C3.3.
//! - **input errors** also checks that a P2P kernel on an ISA the machine cannot run is
//!   rejected with `SettingsError::P2pIsaUnavailable`.
//!
//! Device path (Phase 4 T5, C4.1; T6, C4.2; T7, C4.3; T8, C4.4; Phase 5 T8, C5.1 device),
//! with the `gpu` feature. Error
//! measures:
//! exact equality of the bit patterns, counts and bytes, and the relative L2 difference
//! of φ and ∇φ from the host output over all targets.
//! - Every `evaluate_threaded` call above, and so every `Fmm` scenario (uniform and
//!   adaptive trees, gradients on and off, empty leaves, coincident points, every
//!   strategy, f32 and f64, every P2P kernel of `evaluate_every_kernel`), is repeated at
//!   one thread on every device backend compiled in (`device_backends`: CUDA, by hand on
//!   locust or dps31, the CPU runtime until Helmholtz CHA.19; Metal runs in the ignored
//!   `tests/device_metal.rs`), through
//!   `device_common::check_backend`, twice:
//!   - with every operator kind on the host fallback: the output equals the host path's
//!     bit for bit for the scenario's charges, a second charge vector and the first
//!     again; the transfers, launches and syncs of each evaluation equal the formula of
//!     docs/design/device-path.md §4.1 and §7.2; no evaluation moves points, views,
//!     geometry or tables; and every view on the device equals the plan's;
//!   - with the default placement (T10: every kind on the device under every strategy;
//!     `Classes` runs as dense on the device, `Rotation` M2L by the rotation kernel): the
//!     output within the FMM bounds of the host output (1e-12 in f64, 1e-5 in f32), and
//!     so the multipoles and locals of every level (relative L2 per level; on one rank
//!     the root's multipole is the global pass's M2M), two evaluations bit-identical, and
//!     the transfers of the formula with each device kind's fallback transfers replaced by
//!     one launch per level call, three per chunk for M2M, L2L and dense M2L.
//!
//!   On several ranks (Phase 5 T8) every check runs as on one rank, against the host path
//!   on the same ranks, with the formula extended by the exchanges' transfers on the rank
//!   (`Fmm::exchange_sizes`: the ghost tail up; per reduction level the multipoles the
//!   upward reduction sends down in one more sync and the children it receives up (Phase
//!   5S T6); the sent multipoles down in one more sync, the boxes of the replicated top and
//!   each level's ghost multipoles up, a launch each). The test prints the backends and the
//!   ranks it ran, and the largest differences, at the end. (Between Phase 5S T5 and T6 the
//!   device did not mirror the reduction, and the device repeats on several ranks were not
//!   run.)
//! - **device backends**: `Host` is the default and reports every kind on the host; a
//!   backend not compiled in gives `BackendNotCompiled`, also when only rank 0 asks for
//!   it (the others return `OtherRank`: the check rides on step 1's agreement); with CUDA
//!   (by hand; the CPU runtime's rule of `threads(4)`, its units per cube capped at 4, went
//!   with it at Helmholtz CHA.19), `threads(4)` within 1e-12 of the host's output and one
//!   thread bit for bit four; the cube layout of the leaf operators (8 units, tiles of 4
//!   points) within 1e-12 of the host's too; M2M, L2L and M2L with a scratch budget of one
//!   column per chunk (as many chunks as pairs) and with the hand-written GEMM bit for bit
//!   the default; `synchronous_stages` adds seven syncs (after the charge upload and each
//!   stage) and changes no bit. On several ranks (Phase 5 T8) all of it runs too, every
//!   rank with its place on the node in the report; through `device_common`
//!   so does the device repeat of the octree's own partition (each rank passing its share
//!   of the level-1 octants of a uniform level-3 tree).
//! - **device errors and tuning on several ranks** (Phase 5 T8, decision 12; design §7.5,
//!   §7.6; CUDA, by hand): a device error injected on one rank at the mid-evaluation
//!   sync (`Fmm::inject_device_error`, on the lowest rank that sends multipoles) gives
//!   `FmmError::Device` there and `FmmError::OtherRank` on every other rank, in that
//!   evaluation and the next, without a hang, and a new build evaluates bit for bit as
//!   before; with a tuning cache (f64, p = 6, `Auto`), rank 0 tunes (or, where its largest
//!   V level has fewer than 512 pairs, takes the static rule in both builds), the other
//!   ranks follow (`RankPlacement::follows_rank0`, no cache of their own), every rank
//!   resolves the same strategy, and a second build from the cache gives the same bits on
//!   every rank; the verdict is agreed on every rank.
//!
//! Per-kind timings (Phase 4S T5, C4S.5; `tests/kind_common`). Error measures: exact
//! equality of the bit patterns and of the call counts.
//! - In `evaluate_threaded` with repeats, the one-thread evaluation runs with
//!   `KindTiming::Synchronous` (`Fmm::set_kind_timings` on the same build) and so does the
//!   four-thread repeat (`kind_timings`), while the repeats at 2 and 8 threads run `Off`:
//!   all four outputs are bit for bit the same. Every scenario has such a call, except
//!   **strongly graded tree** and the owned build of **device backends**, which evaluate
//!   again with `Synchronous` and compare with their `Off` output (`check_synchronous`).
//!   Each timed evaluation has the calls of the plan per kind and level (the non-empty
//!   views), zero time where there is none, each kind's placement, and a sum over the
//!   kinds of at most the stages that call operators; each `Off` evaluation has none.
//! - With CUDA, `device_common::check_backend` repeats it on the device:
//!   `Synchronous` bit for bit the default placement, with one sync after the charge
//!   upload and one per call besides the download's.
//! - **device backends**: `KindTiming::Device` is refused with
//!   `SettingsError::KindTimingUnsupported` on the host at build,
//!   on every rank, and by `Fmm::set_kind_timings` on the host, which leaves the mode.
//!
//! The test prints the evaluations with kind timings and their calls at the end.
//!
//! Dipole sources (Phase 6 T8, C6.4; docs/design/optimisation.md §7). Error measures: as
//! for T9, relative L2 against `direct_sum` and `direct_sum_dipoles` divided by 4π over
//! all targets; exact equality of the bit patterns.
//! - **dipole sources**: the uniform cube and the Plummer sphere (the `clustered
//!   distributions` sphere of a = 0.04), N = 2,000, sources equal to targets, moments and
//!   charges uniform in [−1, 1)³ and [−1, 1), for `SourceType::Dipoles` and
//!   `ChargesAndDipoles`, f64 with gradients: the error decreases from p = 4 to p = 8 and is
//!   within [`DIPOLE_SMOKE`] at p = 8 (the C3.2 and C3.3 gates are the ignored
//!   `tests/accuracy.rs` and `tests/adaptive.rs`). At p = 6: the evaluation at 4 threads
//!   and overlapped bit for bit; `P2pChoice::Reference` within the tolerance of an ISA;
//!   f32 within 1e-4 of f64 (relative L2); on several ranks the one-rank `Fmm` over the
//!   union bit for bit; with the `gpu` feature the device check of `device_common::
//!   check_dipoles` (every kind on the fallback bit for bit, every kind on the device,
//!   Phase 6 T8d, within the device bounds, with the transfers of the formula and the
//!   overlapped stages bit for bit the blocking ones). On the cube: charges and
//!   dipoles together equal charges alone plus dipoles alone to 1e-13 (linearity, f64);
//!   `Sources::charges` on a charge FMM is `evaluate` bit for bit; `evaluate` and a
//!   mismatched `Sources` on a dipole FMM give `FmmError::SourceType`, a moment slice of
//!   the wrong length `FmmError::DipolesLength`, on every rank; dipoles with two vectors
//!   `SettingsError::SourcesWithVectors`.
//!
//! Several ranks (Phase 5 T6, C5.1; docs/phase5/README.md, "The oracles", "Accuracy
//! measures", "Workloads"; docs/design/distributed-fmm.md §5, §10). Every `Fmm` scenario
//! but **ownership** and **input distributions** passes each rank its share of the
//! points (every `size`-th), which generally lie in leaves of other ranks; `Fmm` moves
//! them. The checks against the direct sum run as on one rank, over every rank's targets.
//! Error measures: exact equality of the bit patterns; relative L2 over every target, φ
//! and ∇φ, between input distributions.
//! - **The one-rank reference.** Every evaluation of `evaluate_threaded` (so every `Fmm`
//!   scenario, and in `evaluate_every_kernel` every P2P kernel) is checked against the
//!   `Fmm` of the same settings at one thread over the union of every rank's sources,
//!   targets and charges in rank order, built by every rank on
//!   `SimpleCommunicator::self_comm()`: the output at the rank's own targets must be bit
//!   for bit the reference's (decision 7). The union is gathered (two all-gathers per
//!   point set); the reference needs no communication. Not on one rank, where a run is its
//!   own reference, so the one-rank debug run costs nothing more.
//! - Threads: `evaluate_threaded` repeats every scenario at 2, 4 and 8 threads per rank,
//!   bit for bit the one-thread output, on every rank count.
//! - **input distributions** (several ranks; on one rank every distribution is the same
//!   input, and the scenario says so): the uniform cube (f64 and f32) and the Plummer
//!   sphere (f64), N = 1,500, p = 6 with gradients, from four distributions of the
//!   README: every point on rank 0, a seeded random share, that share with the last rank's
//!   points on rank 0 (one empty rank), and the octree's own partition (every point on the
//!   rank that owns its leaf, from an octree of the same keys; it moves no point). Each is
//!   bit for bit its own one-rank reference, each within 100 u_T (1.1e-14 in f64, 6.0e-6
//!   in f32; design §5.4) of the one-rank `Fmm` over the points in their order, and the
//!   random share within 100 u_T of each of the other three; the relative max is printed.
//! - **work-weighted cut** (Phase 5S T7, S3; docs/design/scale-out.md §6;
//!   `FmmBuilder::work_cut`, on by default, so every other scenario runs it too): a
//!   uniform cloud and a dense blob, N = 3,000, p = 5 `Rotation`, 16 points per leaf and
//!   `max_level` 5 (so the blob's leaves hold hundreds of points and its P2P outweighs its
//!   points), shared by rank, built with the second cut off and on. Both are bit for bit
//!   their one-rank reference and each other; `Fmm::work_cut` says whether it ran (on
//!   several ranks with the setting on) and `Fmm::recut` that it moved blocks (its gain
//!   is far above `WORK_CUT_MIN_GAIN`). On several ranks the cut moves points on some
//!   rank (the owned points differ, agreed over the ranks). The work by kind
//!   (`Fmm::kind_counts`) summed over the ranks equals the one-rank `Fmm`'s for the kinds
//!   no rank repeats (P2M, M2M, L2P, M2P, P2P) and is at least it for the others (M2L,
//!   P2L, L2L, which the sharers of a `Global` box each compute), with the cut on and
//!   off. Rank 0 prints the modelled cost's max over mean, first cut against second. On
//!   one rank, where the cut does nothing, the scenario says so and stops.
//! - **multipole routing** (Phase 5S T8s, S8; tetraleaf-validate/results/phase5s-t8s.md §1;
//!   `FmmBuilder::multipole_routing`, the forwarding tree by default, so every other
//!   scenario runs it too): a Plummer sphere, N = 3,000, p = 5 `Rotation`, 16 points per
//!   leaf, built with the tree at its narrowest (fan-out 2, so that a box with three
//!   readers or more is forwarded at 4–8 ranks), the default tree and the direct exchange.
//!   Each is bit for bit its one-rank reference and the others, blocking and overlapped;
//!   the shadow check runs on the narrow tree in both paths. `Fmm::exchange_traffic`
//!   reports no box sent to more ranks than the fan-out and, on 4 to 8 ranks, chunks
//!   forwarded by the narrow tree; the direct exchange forwards none. Rank 0 prints the
//!   busiest sender's messages and the depth of each.
//! - **tiny problem**: three points, one per rank on the first three, default settings:
//!   one coarse block, so on more than one rank every rank but the root's owner has no
//!   leaf (O4; no error, no hang); P2P alone, equal to the direct sum to 1e-14. It also
//!   runs on one rank.
//!
//! The host-data hook (Phase 5 T7, C5.1 device; docs/design/distributed-fmm.md §6.4;
//! `tests/shadow`). A shadow operator wraps `LaplaceOperator`, keeps its own copies of the
//! five stores, computes every batch on them, and learns of the evaluator's data movements
//! only through `FmmOperator::host_data`. Error measure: exact equality of the bit
//! patterns, agreed on every rank.
//! - Every `Fmm` scenario: the one-thread evaluation of `evaluate_threaded` is repeated
//!   by the plan's `Evaluator` with the shadow on the `Fmm`'s octree and plan (the points
//!   and charges moved by the test's own `Redistribution`s, the leaf-scaled points and the
//!   charges handed to the shadow alone), and its output, scaled as `Fmm` scales it and
//!   moved back, equals the `Fmm`'s bit for bit; the evaluator's own target output and
//!   locals stay zero, and every evaluation fires 5 + nlevels + 2 r events (r the
//!   reduction levels, Phase 5S T5). Once per tree,
//!   precision and output kind of each scenario (`check_shadow_once`: which data move
//!   depends on those, not on p, the strategy or the P2P kernel), to keep the debug run
//!   under a minute.
//! - **batched against per-pair** runs the shadow on its hand-loaded tree, bit for bit
//!   the batched operator's target output.
//! - **host-data hook**: the cube, N = 1,500, p = 4 with gradients, shared by rank. The
//!   shadow equals the `Fmm` through two evaluations of different charges on one
//!   evaluator (the second relies on `Reset`). With the hook disabled (the shadow ignores
//!   every event) one evaluation is still exact on one rank, where no event carries data,
//!   and differs on several ranks, where the received multipoles stay zero (the test
//!   asserts that the tree has ghost leaves and boxes there); two
//!   evaluations differ on every rank count. With only the events of the owned top tree
//!   disabled (Phase 5S T6, `shadow::Hook::WithoutTopTree`: `SendReduction`,
//!   `ReceivedReduction`, `ReceivedTop`) one evaluation is exact on one rank and differs
//!   on several, where the children the owners of `Global` boxes receive and the boxes of
//!   the replicated top stay zero (the test asserts that the reduction receives a child
//!   there). It prints the ghosts, the children and boxes of the top tree received, and
//!   how many values differ.
//!
//! Overlap (Phase 5 T9, C5.2; docs/design/distributed-fmm.md §8; `FmmBuilder::overlap`,
//! `Fmm::set_overlap`). Error measure: exact equality of the bit patterns.
//! - Every scenario that evaluates an `Fmm`: in `evaluate_threaded` the repeats at 2, 4
//!   and 8 threads run with `overlap(true)` against the blocking one-thread output, and a
//!   call without repeats evaluates once more on the same build with the exchanges
//!   overlapped (`check_overlapped`); **repeatability** alternates blocking and
//!   overlapped evaluations, serial and at 4 threads; **reusable outputs** evaluates
//!   into the reused output overlapped once; **input errors** refuses a wrong charge
//!   length overlapped as blocking; every overlapped evaluation reports
//!   `StageTimings::overlap`, every blocking one none. **table order against the plan**
//!   evaluates nothing.
//! - **batched against per-pair**: the evaluator with the operator at 2, 4 and 8 threads
//!   runs `Evaluator::evaluate_overlapped`, bit for bit the serial blocking output.
//! - The shadow check (above) runs the shadow's evaluator overlapped in every scenario,
//!   and both ways in **batched against per-pair** and **host-data hook**: the events of
//!   the overlapped stages keep the shadow bit for bit the `Fmm`.
//! - The device (feature `gpu`): every kind on the host fallback with `overlap(true)` is
//!   bit for bit the blocking host path, with the transfers of the formula (the device
//!   runs the overlapped stages with the same events; design §13, question 10); **device
//!   errors and tuning on several ranks** runs the injected error with overlap off and on.
//!
//! The strategy rule and the tables on the node (Phase 5N T4, decision 7;
//! docs/design/node-m2l.md §5; the rule of Phase 6 T11, `M2lStrategy::resolve_on_node`). The
//! one-rank reference of every scenario (`check_one_rank`) is built with the strategy the
//! multi-rank `Fmm` resolved (`Fmm::strategy`): Phase 5's guarantee, per resolved strategy.
//! Error measures: exact equality of strategies, counts, outcomes, tables and bit patterns,
//! agreed on every rank.
//! - **the strategy rule on the node**: the cube, N = 600, f64 p = 4, shared by rank. The
//!   ranks per node of `Fmm::threading` equal the largest `split_shared` size, which the
//!   test computes itself; under `Auto` every rank resolves `Batched`, the strategy of the
//!   rule at f64 p = 4, with the same reason (`ThreadingReport::m2l`), and through
//!   `evaluate_threaded` the output is bit for bit the one-rank `Fmm` of that strategy; a
//!   named `Dense` and a named `Rotation` stay as named (`StrategyChoice::Named`). With a
//!   cold table cache (a fresh directory, f64 p = 4,
//!   `Dense` and `Rotation`) the lowest rank of each node reports every family `Built`,
//!   and every other rank `Loaded` (decision 7: one rank per node first, the others after
//!   the node's barrier), so on one node the directory is filled once; every rank then
//!   loads tables equal to a fresh build, and the cached build's output equals the
//!   uncached one's bit for bit.
//!
//! The near rule (Phase 6 T12, C6.9; docs/design/optimisation.md §8a;
//! `FmmBuilder::near_rule`). Error measures: relative L2 against `direct_sum` over every
//! rank's sources at the targets of all ranks (φ and ∇φ), relative L2 from the rule-off
//! output, and exact equality of the bit patterns.
//! - Every scenario whose tree has W or X lists on some rank, once per scenario and
//!   precision (`check_near_rule`, from `evaluate_threaded`): with the cost model's
//!   crossovers (`NearRuleChoice::CostModel`, nearly every pair between leaves converts at
//!   these leaf sizes) two evaluations and a second build at the most threads, overlapped,
//!   bit for bit, and on several ranks the one-rank `Fmm` of the same rule bit for bit; in
//!   f64 also with crossovers within the leaf sizes (W 12, X 6: some pairs convert, others
//!   keep M2P and P2L), two evaluations and the one-rank `Fmm` bit for bit. Each within
//!   `NEAR_ERROR_BOUND` (1.1) of the rule-off error against the direct sum (where the
//!   pairs' truncation errors cancel, converting some can raise it by a few per cent), and
//!   differing from the rule-off output by at most the rule-off error. The rule off is the
//!   default: every other check runs it, unchanged.
//! - **work-weighted cut** also runs with the cost model's rule: the second cut moves
//!   points and keeps the output bit for bit and the pairs converted, and the counts by
//!   kind summed over the ranks are those of the one-rank `Fmm` with the rule.
//! - **input errors**: negative and NaN crossovers are `SettingsError::NearCrossover`.
//!
//! The near checks added about 30 s to the one-rank debug run on the M3 Max (140 → 171 s).
//!
//! The plane-wave M2L (Phase 6 T13, C6.5; `M2lStrategy::PlaneWave`). Error measures:
//! relative L2 against `direct_sum` over every rank's sources at the targets of all ranks
//! (φ and ∇φ), relative L2 from the scenario's output, and exact equality of the bit
//! patterns.
//! - Every scenario evaluated through `evaluate_threaded`, once per scenario and
//!   precision (`check_plane_wave`; at opt-level 0, `cfg(tetraleaf_unoptimized)`, only where
//!   the scenario's evaluation takes at most `DEBUG_PLANE_BUDGET`, 0.5 s, the others left to
//!   the optimised runs, as for several vectors): under `PlaneWave` within `PLANE_ERROR_BOUND` (1.1, the
//!   budget of C6.5) of the scenario's error against the direct sum with its exact M2L,
//!   and differing from its output by at most that error; two evaluations, and a second
//!   build at the most threads, overlapped, bit for bit; the plane-wave kernels on the P2P
//!   kernel's ISA; on several ranks the one-rank `Fmm` of `PlaneWave` bit for bit; with the
//!   `gpu` feature, on every device backend compiled in (CUDA, by hand), with
//!   `DevicePlaneWave::Dense` named "PlaneWave, run as dense on the device" and the device
//!   `Fmm` under `Dense` bit for bit; and since Helmholtz CH7.5b with
//!   `DevicePlaneWave::Kernels` (merge and shift on the device, the default since CH7.5c),
//!   `device_common::check_plane_waves` (within the FMM bounds of the host's `PlaneWave`,
//!   its locals per level too, run to run, a second build and one parent per chunk bit for
//!   bit, three vectors, the transfers of the formula) and, on several ranks, M2L alone on
//!   the device (every other kind on the host fallback) against the one-rank `Fmm` of the
//!   same settings bit for bit.
//! - **batched against per-pair** also runs the evaluator with `LaplaceOperator` and with
//!   `PerPair<LaplaceOperator>` under `PlaneWave`: merge and shift against each pair
//!   translated directly along the same direction, to rounding.
//!
//! The test prints, at the end, how many shadow evaluations matched, how many overlapped
//! evaluations matched the blocking path, and how many evaluations matched their one-rank
//! reference.

use mpi::Threading;
use mpi::collective::SystemOperation;
use mpi::topology::SimpleCommunicator;
use mpi::traits::*;
use tetraleaf_exec::cost::{KindCounts, M2lUnit};
#[cfg(feature = "gpu")]
use tetraleaf_exec::fmm::DevicePlaneWave;
use tetraleaf_exec::fmm::{
    Backend, Fmm, FmmBuilder, FmmError, KindTiming, MultipoleRouting, NearRuleChoice, OperatorKind,
    Output, OutputMany, OutputPass, Placement, PlaneWaveSplit, PointSet, SettingsError, SourceType,
    Sources,
};
use tetraleaf_exec::geometry::{Domain, GeometryError, leaf_coordinates, radius};
use tetraleaf_exec::operator::{Isa, LaplaceOperator, MulAdd, P2pChoice, SimdScalar};
use tetraleaf_exec::tables::{M2lStrategy, NodeContext, StrategyChoice, Tables};
use tetraleaf_math::RealScalar;
use tetraleaf_octree::{
    MortonKey, Octree, OctreeOptions, PhysicalBox, constants::DEEPEST_LEVEL, morton,
};
use tetraleaf_plan::evaluator::Evaluator;
use tetraleaf_plan::index::BoxIndex;
use tetraleaf_plan::interaction_manager::V_LIST_DIRECTIONS;
use tetraleaf_plan::lists::GroupedCsr;
use tetraleaf_plan::operator::{FmmOperator, PerPair};
use tetraleaf_plan::plan::Plan;
use tetraleaf_ref::p2p::{direct_sum, direct_sum_dipoles};
use tetraleaf_tables::cache::Stored;
use tetraleaf_tables::geometry::m2l_offset_index;
use tetraleaf_tables::{CacheOutcome, TableCache};

#[cfg(feature = "gpu")]
#[path = "../device_common/mod.rs"]
mod device_common;
#[path = "../kind_common/mod.rs"]
mod kind_common;
#[path = "../ranks_common/mod.rs"]
#[allow(
    dead_code,
    reason = "shared by the MPI test executables, each using a part"
)]
mod ranks_common;
#[path = "../shadow/mod.rs"]
mod shadow;
use shadow::Hook;

mod adaptive;
mod batched;
mod common;
mod device;
mod dipoles;
mod empty;
mod evaluate;
mod hook;
mod near;
mod node;
mod operator;
mod plane_wave;
mod ranks;
mod scenarios;
mod vectors;
use adaptive::*;
use batched::*;
use common::*;
use device::*;
use dipoles::*;
use empty::*;
use evaluate::*;
use hook::*;
use near::*;
use node::*;
use operator::*;
use plane_wave::*;
use ranks::*;
use scenarios::*;
use vectors::*;

type Scenario = fn(&SimpleCommunicator, &Tally);

/// The counts of the scenarios for the closing lines (review 2026-12-06, K4): one
/// field per tally that was a process-global static, created by the test and passed to
/// the scenarios and checks that count.
#[derive(Default)]
struct Tally {
    /// The device runs of `evaluate_threaded` per backend ([`DeviceRuns`]), for
    /// [`backends_line`].
    #[cfg(feature = "gpu")]
    device_runs: std::sync::Mutex<Vec<DeviceRuns>>,
    /// The host evaluations [`check_reference`] compared, for the closing line.
    reference_checks: std::sync::atomic::AtomicUsize,
    /// The one-rank `Fmm`s [`check_one_rank`] compared, for the closing line.
    one_rank_checks: std::sync::atomic::AtomicUsize,
    /// The near rule's checks (Phase 6 T12, C6.9), for the closing line: per rule of
    /// [`NEAR_RULES`] the checks and the W and X pairs between leaves and those converted,
    /// summed over the ranks and the checks, and per precision (f32, f64) the largest ratio of
    /// an error against the direct sum with the rule to the error without it (φ and ∇φ); and
    /// the seconds the checks took.
    near_checks: std::sync::Mutex<NearTally>,
    /// The empty-box rule's checks (Helmholtz CH4.0g), for the closing line ([`EmptyTally`]).
    empty_checks: std::sync::Mutex<EmptyTally>,
    /// The plane-wave M2L's checks (Phase 6 T13, C6.5), for the closing line: the checks per
    /// precision (f32, f64), the largest ratio of an error against the direct sum under
    /// `PlaneWave` to the scenario's own (φ and ∇φ) per precision, and the seconds.
    plane_checks: std::sync::Mutex<([usize; 2], [f64; 2], f64)>,
    /// The device's merge and shift (Helmholtz CH7.5b) in [`check_plane_wave`], for the closing
    /// line: the checks, the largest relative L2 difference of the output (φ, ∇φ) and of a
    /// level's locals from the host's `PlaneWave`.
    #[cfg(feature = "gpu")]
    plane_device_checks: std::sync::Mutex<(usize, f64, f64)>,
    /// The scenarios the opt-level-0 run left to the optimised runs ([`DEBUG_PLANE_BUDGET`]).
    plane_skipped: std::sync::Mutex<Vec<&'static str>>,
    /// The batched M2L's checks (Phase 6 T2, C6.6), for the closing line: the evaluations
    /// bit for bit `Dense`, the fused evaluations within the bound, and the largest relative
    /// L2 difference of a fused evaluation from `Dense` in f32 and f64.
    batched_checks: std::sync::Mutex<(usize, usize, [f64; 2])>,
    /// The scenarios the opt-level-0 run left to the optimised runs ([`DEBUG_VECTORS_BUDGET`]).
    vectors_skipped: std::sync::Mutex<Vec<&'static str>>,
    /// The evaluations of several vectors [`check_vectors`] compared vector by vector with
    /// single-vector evaluations, for the closing line: with one vector (`evaluate_many` on an
    /// FMM of one), three and eight, the batched M2L of three among them, and on the device.
    vector_checks: std::sync::Mutex<[usize; 5]>,
    /// The time [`check_vectors`] took per scenario, for the closing line.
    vector_times: std::sync::Mutex<Vec<(&'static str, f64)>>,
    /// The overlapped evaluations compared with the blocking path, for the closing line.
    overlap_checks: std::sync::atomic::AtomicUsize,
    /// The shadow evaluations [`check_shadow`] compared, for the closing line.
    shadow_checks: std::sync::atomic::AtomicUsize,
}

#[test]
fn distributed_scenarios() {
    let (universe, provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("this test owns MPI initialization");
    assert!(
        provided >= Threading::Funneled,
        "the threaded scenarios need MPI at Funneled, it provides {provided:?}"
    );
    let comm = universe.world();
    let tally = &Tally::default();
    let cases: [(&str, Scenario); 28] = [
        ("table order against the plan", |comm, _| table_order(comm)),
        ("batched against per-pair", batched_against_per_pair),
        ("uniform cube, every strategy", uniform_cube_strategies),
        ("distinct and nested point sets", distinct_and_nested),
        ("gradients", gradients),
        ("uniform tree", uniform_tree),
        ("single leaf", single_leaf),
        ("no targets on this rank", no_targets_on_this_rank),
        ("input errors", |comm, _| input_errors(comm)),
        ("f32 against f64", f32_against_f64),
        ("repeatability", |comm, _| repeatability(comm)),
        ("reusable outputs", |comm, _| reusable_outputs(comm)),
        ("ownership", ownership),
        (
            "threads, every strategy and precision",
            threads_every_strategy,
        ),
        ("clustered distributions", clustered_distributions),
        ("strongly graded tree", strongly_graded_tree),
        ("coincident points in a level-16 leaf", coincident_points),
        ("sources-only next to targets-only leaves", one_sided_leaves),
        ("points on box faces and domain corners", faces_and_corners),
        ("device backends", device_backends_scenario),
        ("device errors and tuning on several ranks", |comm, _| {
            device_ranks(comm)
        }),
        ("input distributions", input_distributions),
        ("work-weighted cut", work_weighted_cut),
        ("multipole routing", multipole_routing),
        ("tiny problem", tiny_problem),
        ("host-data hook", host_data_hook),
        ("the strategy rule on the node", strategy_on_the_node),
        ("dipole sources", dipole_sources),
    ];
    for (name, scenario) in cases {
        *SCENARIO.lock().unwrap() = name;
        eprintln!("rank {}: {name}", comm.rank());
        let start = std::time::Instant::now();
        scenario(&comm, tally);
        run_vector_checks(&comm, tally);
        eprintln!(
            "rank {}: {name}: {:.1} s",
            comm.rank(),
            start.elapsed().as_secs_f64()
        );
    }
    eprintln!(
        "rank {}: {}",
        comm.rank(),
        backends_line(comm.size(), tally)
    );
    eprintln!("rank {}: {}", comm.rank(), kind_common::summary());
    eprintln!(
        "rank {}: output pass (Phase 4S T9): {} host evaluations at one and four threads bit \
         for bit the pass before T9",
        comm.rank(),
        tally
            .reference_checks
            .load(std::sync::atomic::Ordering::Relaxed)
    );
    eprintln!(
        "rank {}: host-data hook (Phase 5 T7): {} shadow evaluations bit for bit the FMM",
        comm.rank(),
        tally
            .shadow_checks
            .load(std::sync::atomic::Ordering::Relaxed)
    );
    eprintln!(
        "rank {}: overlap (Phase 5 T9): {} overlapped evaluations bit for bit the blocking \
         path",
        comm.rank(),
        tally
            .overlap_checks
            .load(std::sync::atomic::Ordering::Relaxed)
    );
    let (separate, fused, worst) = *tally.batched_checks.lock().unwrap();
    eprintln!(
        "rank {}: batched M2L (Phase 6 T2): {separate} evaluations bit for bit Dense; \
         {fused} fused evaluations within the bound, largest relative L2 from Dense \
         {:.1e} (f32), {:.1e} (f64)",
        comm.rank(),
        worst[0],
        worst[1]
    );
    let [one, three, eight, batched, device] = *tally.vector_checks.lock().unwrap();
    eprintln!(
        "rank {}: several charge vectors (Phase 6 T5): {one} evaluations of one vector, \
         {three} of three and {eight} of eight (opt-level 0: overlapped; optimised: blocking \
         and overlapped), {batched} of three under Batched and {device} of three on the device, \
         each vector bit for bit its single-vector evaluation; {:.1} s",
        comm.rank(),
        tally
            .vector_times
            .lock()
            .unwrap()
            .iter()
            .map(|t| t.1)
            .sum::<f64>()
    );
    for (scenario, time) in tally.vector_times.lock().unwrap().iter() {
        eprintln!(
            "rank {}: several charge vectors: {scenario}: {time:.1} s",
            comm.rank()
        );
    }
    let skipped = tally.vectors_skipped.lock().unwrap();
    if !skipped.is_empty() {
        eprintln!(
            "rank {}: several charge vectors: left to the optimised runs (an evaluation above \
             {DEBUG_VECTORS_BUDGET} s at opt-level 0): {}",
            comm.rank(),
            skipped.join(", ")
        );
    }
    let (rules, seconds) = *tally.near_checks.lock().unwrap();
    for (choice, (checks, [w, w_converted, x, x_converted], worst)) in
        NEAR_RULES.into_iter().zip(rules)
    {
        eprintln!(
            "rank {}: near rule (Phase 6 T12), {choice}: {checks} checks; W pairs between \
             leaves {w}, converted {w_converted}; X pairs between leaves {x}, converted \
             {x_converted}; largest error with the rule over the error without it {:.6} \
             (f32), {:.6} (f64)",
            comm.rank(),
            worst[0],
            worst[1]
        );
        assert!(
            checks > 0 && w_converted > 0 && x_converted > 0,
            "{choice}: the near rule converted nothing"
        );
    }
    let [_, (mid_checks, [w, w_converted, x, x_converted], _)] = rules;
    assert!(
        mid_checks > 0 && w_converted < w && x_converted < x,
        "the crossovers within the leaf sizes converted every pair"
    );
    let (checks, reached, [v, w, x, m2m], devices, empty_seconds) =
        *tally.empty_checks.lock().unwrap();
    eprintln!(
        "rank {}: empty-box rule (Helmholtz CH4.0g): {checks} checks, the rule off's values; {reached} \
         of them with entries left out (V {v}, W {w}, X {x}, M2M {m2m}); {devices} device \
         comparisons; {empty_seconds:.1} s",
        comm.rank()
    );
    assert!(
        checks > 0 && reached > 0 && v > 0 && m2m > 0,
        "the empty-box rule left nothing out"
    );
    eprintln!(
        "rank {}: near rule (Phase 6 T12): {seconds:.1} s",
        comm.rank()
    );
    let (plane_checks, plane_worst, plane_seconds) = *tally.plane_checks.lock().unwrap();
    eprintln!(
        "rank {}: plane-wave M2L (Phase 6 T13): {} checks in f32, {} in f64; largest error \
         under PlaneWave over the exact M2L's {:.6} (f32), {:.6} (f64); {plane_seconds:.1} s",
        comm.rank(),
        plane_checks[0],
        plane_checks[1],
        plane_worst[0],
        plane_worst[1]
    );
    assert!(
        plane_checks.iter().all(|&c| c > 0),
        "the plane-wave check ran in both precisions"
    );
    let skipped = tally.plane_skipped.lock().unwrap();
    if !skipped.is_empty() {
        eprintln!(
            "rank {}: plane-wave M2L: left to the optimised runs (an evaluation above \
             {DEBUG_PLANE_BUDGET} s at opt-level 0): {}",
            comm.rank(),
            skipped.join(", ")
        );
    }
    drop(skipped);
    #[cfg(feature = "gpu")]
    {
        let (checks, output, locals) = *tally.plane_device_checks.lock().unwrap();
        eprintln!(
            "rank {}: plane-wave M2L on the device (Helmholtz CH7.5b): {checks} checks; \
             largest difference from the host's PlaneWave {output:.2e} (output), {locals:.2e} \
             (a level's locals)",
            comm.rank()
        );
        assert!(
            device_backends().is_empty() || checks > 0,
            "the device plane-wave check ran"
        );
    }
    let checks = tally
        .one_rank_checks
        .load(std::sync::atomic::Ordering::Relaxed);
    eprintln!(
        "rank {}: one-rank reference (Phase 5 T6): {}",
        comm.rank(),
        if comm.size() == 1 {
            "one rank, every run its own reference".to_owned()
        } else {
            format!(
                "{checks} evaluations on {} ranks bit for bit the one-rank FMM over the union \
                 in rank order",
                comm.size()
            )
        }
    );
}
