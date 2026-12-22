//! The Helmholtz family's operator of the plan (Helmholtz CH3.1a;
//! docs/design/helmholtz-fmm-proposal.md §5.1–§5.3, §5.7, §6.2, §6.3; CONVENTIONS §3.15):
//! [`HelmholtzOperator`], for real and complex k and Yukawa (Helmholtz CH2.1b, "Yukawa"
//! below) with real and complex charges and dipoles. RCR is the standalone operator's
//! default. The FMM builder selects M2L per level.
//!
//! # Levels and units
//!
//! Each level l works in the units of its boxes (half-width r_l = 1), with the wavenumber
//! k̂_l = k r_l formed in f64 and rounded to T once, as the leaf operators of
//! [`Densities`] form it; the expansions of level l carry the stored form of
//! `tetraleaf_ref::helmholtz::Level::new(k̂_l, 1)` and have degree p_l (the
//! [`degree`](mod@super::degree) module). The chunks and box blocks are those of [`Densities`]
//! at p_l: m expansions per box, one after the other, each of
//! [`Densities::multipole_planes`] or [`Densities::local_planes`] planes.
//!
//! # Operators
//!
//! | Kind | Body |
//! | --- | --- |
//! | P2M | [`Densities::p2m_kernel`] in the leaf's own frame (the batched kernel of `tetraleaf_tables::helmholtz::leaf`), or [`Densities::p2m`] (the reference per point) for [`P2pChoice::Reference`] and under [`with_reference_leaves`](HelmholtzOperator::with_reference_leaves) |
//! | L2P | [`Densities::l2p_kernel`] in the leaf's own frame (the batched kernel of `tetraleaf_tables::helmholtz::leaf`), or [`Densities::l2p`] (the reference per target) for [`P2pChoice::Reference`] and under [`with_reference_leaves`](HelmholtzOperator::with_reference_leaves) |
//! | M2M, L2L, M2L | `tetraleaf_tables::helmholtz::HelmholtzTables` (RCR with the level's tables; real shifts on each plane for real k) |
//! | M2L under [`HelmholtzM2l::Dense`] | `tetraleaf_tables::helmholtz::dense::DenseM2l` on the levels whose tables fit the budget, RCR on the others |
//! | M2L under [`HelmholtzM2l::Classes`] | `tetraleaf_tables::helmholtz::classes::ClassM2l` on the levels whose tables fit the budget, RCR on the others |
//! | M2L under [`HelmholtzM2l::Batched`] | `tetraleaf_tables::helmholtz::batched::BatchedM2l` by `tetraleaf_simd::MatrixKernel`, block by block, on the levels whose tables fit the budget, RCR on the others |
//! | M2L under [`HelmholtzM2l::PlaneWave`] | `tetraleaf_tables::helmholtz::plane_wave::merge::PlaneWaveM2l`, merge and shift on the levels with a quadrature, RCR on the others |
//! | P2L | `tetraleaf_ref::helmholtz::leaf::p2l` in the source leaf's units, at (ĉ(t\|s), r̂(t\|s)) |
//! | M2P | `tetraleaf_ref::helmholtz::leaf::m2p` in the target leaf's units, at (ĉ(s\|t), r̂(s\|t)) |
//! | P2P | `tetraleaf_simd::P2pKernel::evaluate_helmholtz_many` (every vector in one call, Helmholtz CH9.2b; Yukawa's `evaluate_yukawa_many` over its columns) on the ISA of the [`P2pChoice`], or `tetraleaf_ref::helmholtz::p2p::p2p` for [`P2pChoice::Reference`], in the target leaf's units, the sources mapped as ĉ(s\|t) + r̂(s\|t) u |
//!
//! A box of level l holds r_l φ̃ in its own units, as a leaf's chunk does (CONVENTIONS
//! §3.13 and §3.15, "Level units"; `tetraleaf_tables::helmholtz`, "Levels and units"). P2L
//! forms the local in the source leaf's units, so it scales the charges by r̂(t|s) =
//! r_t / r_s (exact, a power of two); M2P needs nothing, as a multipole's factor 4π ik̂ carries the change of units.
//! P2L and M2P pass the reference a `Level` in the points' units: the wavenumber of the
//! leaf whose points they read, and the frame's radius as the other box's half-width, so
//! its power scale and damping are the other box's level's (the half-widths differ by
//! powers of two, which scale exactly). A W box lies on a finer level than the leaf, an X
//! leaf on a coarser one than the box; the operator finds their levels from the frame's
//! radius. M2P widens a real multipole (real k, real charges) to two planes in scratch.
//!
//! P2P, M2P and L2P accumulate into the target output chunk: M2P, and P2P with the
//! reference, load each target's two output columns of a vector as complex values, let the
//! reference operator add its terms to them, and store them back; L2P is
//! [`Densities::l2p`]'s. For a fixed per-level M2L strategy, every operator gives each charge
//! vector bit-for-bit the one-vector operator, and adds (+=); when the diagonal form is
//! enabled ([`HelmholtzDiagonal::Auto`], [`HelmholtzDiagonal::Rule`], or
//! [`HelmholtzDiagonal::Tolerance`]) with a finite `diagonal_budget`, increasing `vectors`
//! increases signature and accumulator scratch and can move a level off the diagonal form.
//! None applies 1/(4π) or the leaf radius (the output pass does, CONVENTIONS §3.13).
//!
//! # Dipoles
//!
//! With dipole sources (Helmholtz CH9.0b1; [`Densities::with_sources`], CONVENTIONS §3.15
//! "Dipole sources") the source chunk holds the moments in the leaf's units d̂ = d / r_s after
//! the charges ([`Densities`], "Dipoles"), and only P2M, P2L and P2P change: each adds the leaf's
//! charge terms first, by the bodies above, and then its dipole terms: P2M and P2L by the batched
//! kernel `tetraleaf_tables::helmholtz::leaf::LeafDipoles` where the leaves are batched (Helmholtz
//! CH9.0c3; the reference's values to its contract), else by the reference's dipole operators of
//! `tetraleaf_ref::helmholtz` per source in point order, as Laplace's operator does (its
//! "Dipoles"), and P2P by `tetraleaf-simd`'s dipole kernels (the reference's under
//! [`P2pChoice::Reference`]; Helmholtz CH9.0c2a):
//!
//! | Kind | Dipole part, after the charges' |
//! | --- | --- |
//! | P2M | [`Densities::p2m_dipoles_kernel`] in the leaf's own frame, d̂ (`LeafDipoles::p2m` over the leaf), or [`Densities::p2m_dipoles`] (`leaf::p2m_dipoles`, Yukawa's `p2m_dipoles_yukawa` per real column) with the reference's leaves |
//! | P2L | `LeafDipoles::p2l` on the offsets from ĉ(t\|s) at r̂(t\|s) (per real column on Yukawa), or `leaf::p2l_dipoles` (Yukawa's `p2l_dipoles_yukawa` per column) at (ĉ(t\|s), r̂(t\|s)) with the reference's leaves; the moments times r̂(t\|s) as the charges |
//! | P2P | `tetraleaf_simd::P2pKernel::evaluate_helmholtz_dipoles` over the leaf's targets into the vector's two output planes (Yukawa's `evaluate_yukawa_dipoles` per column), or `p2p::p2p_dipoles` per target (Yukawa's `p2p_dipoles_yukawa`) for [`P2pChoice::Reference`]; the sources mapped and the moments times r̂(s\|t) (the chunk's own for s = t) |
//!
//! Dipole P2P uses the selected ISA or the reference under [`P2pChoice::Reference`].
//! Each chunk stores moments in kernel order (Re and Im per component, [`Densities`],
//! "Dipoles"). Under [`PlaneWaveRaise::M2l`] dipole terms pass through the same
//! first-degree buffer as charges. Translations, M2P and L2P use the charge operators
//! because the multipole and local expansions represent φ̃ in the same forms (§3.15).
//! The near rules and work model use charge prices by default.
//! `DipolePricing::Measured` selects the calibrated dipole prices (CH9.0c2b).
//!
//! # P2P kernel
//!
//! P2P runs the kernel of a [`P2pChoice`] (Helmholtz CH3.4c), set by
//! [`with_p2p`](HelmholtzOperator::with_p2p) and by default [`P2pChoice::Auto`], as
//! Laplace's operator does: `tetraleaf_simd::P2pKernel::evaluate_helmholtz` (Helmholtz CH3.4b)
//! on the default ISA of the machine (`Isa::detect`) or on a named one, and
//! [`P2pChoice::Reference`] keeps `tetraleaf_ref::helmholtz::p2p::p2p`, the trusted slower
//! path. The kernel takes every vector of all the leaf's targets in one call
//! (`P2pKernel::evaluate_helmholtz_many`, Helmholtz CH9.2b; for one vector `evaluate_helmholtz`
//! itself): the chunk's charges as they lie (each source's m vectors, Re q and Im q together),
//! and the output chunk's planes as they lie, since the potentials of output columns 2v and
//! 2v + 1 are 2 n_t adjacent values after vector v − 1's and their gradients 2 n_t adjacent
//! triples, the kernel's layout; each vector's output is the one-vector call's bits (the pair's
//! values that do not depend on the charge are formed once per pair and shared by the
//! vectors). Each ISA is within the kernel's accuracy
//! contract of the reference (docs/design/simd-p2p.md §4.12), and `Isa::Scalar` is the
//! reference bit for bit. For one machine, ISA and build the output is deterministic, the
//! same at every thread count and on P ranks (constraint 2);
//! [`p2p_kernel`](HelmholtzOperator::p2p_kernel) reports the kernel that runs.
//!
//! # Leaf kernels
//!
//! The choice of P2P also chooses P2M and L2P (Helmholtz CH4.9a2b and CH4.9b2): under every ISA a
//! leaf's P2M and its L2P are one call each of the batched kernels
//! (`tetraleaf_tables::helmholtz::leaf::{LeafP2m, LeafL2p}`, safe Rust without ISA dispatch, so the
//! same bits on every ISA of a machine), and under [`P2pChoice::Reference`] the reference's
//! per-point calls, the trusted path. The kernels agree with the reference to their contracts (per
//! coefficient, per target), not bit for bit, so `Isa::Scalar` is the reference's output bit for
//! bit only with [`with_reference_leaves`](HelmholtzOperator::with_reference_leaves) (a
//! measurement and test setting: the reference's P2M and L2P whatever the P2P kernel). A leaf's
//! multipole depends on its chunk alone and a target's output on its offset and the local alone,
//! so the output stays the same at every thread count and on P ranks the one-rank FMM's, and each
//! vector the one-vector FMM's. On Yukawa P2M (Helmholtz CH2.1c) and L2P (Helmholtz CH2.1e) follow
//! the same choice.
//!
//! # Own defaults
//!
//! The operator's defaults before a setter are the trusted, low-level ones: [`HelmholtzM2l::Rotation`],
//! the diagonal form [`HelmholtzDiagonal::Off`] and its classes at the FMM's ε
//! ([`DiagonalTolerance::Fmm`]). They differ from `HelmholtzFmmBuilder`'s (Auto, the form's Auto,
//! [`DiagonalTolerance::Level`], `DiagonalTolerance`'s `Default`) on purpose: the operator's tests take
//! Rotation as their baseline, and the builder names every setting it changes.
//!
//! # M2L
//!
//! M2L runs by the level's RCR tables ([`HelmholtzM2l::Rotation`], the operator's default
//! until [`with_m2l`](HelmholtzOperator::with_m2l); `HelmholtzFmmBuilder`'s is
//! [`HelmholtzM2l::Auto`]), or under
//! [`HelmholtzM2l::Dense`] (Helmholtz CH3.2a; proposal §5.3) by one complex matrix per
//! offset on each level whose tables fit a byte budget, chosen from the finest level up
//! (`DenseM2l::select`, a function of the degrees and the budget only, so every rank
//! chooses alike), and by RCR on the others: [`with_m2l`](HelmholtzOperator::with_m2l).
//! The dense tables are Rotation's coefficients applied to unit multipoles in f64 and
//! rounded to T, so Dense agrees with Rotation to rounding, not bit for bit. Dense combines
//! the four real products of a complex M2L pair by pair, in the target's row order as every
//! body, so its output is the same at every thread count and on P ranks the one-rank
//! output; it adds no per-target epilogue and no driver change.
//!
//! Under [`HelmholtzM2l::Classes`] (Helmholtz CH3.2b; proposal §5.3) a level whose tables
//! fit the same budget (`ClassM2l::select`, from the finest level up) holds the 16 class
//! matrices of CONVENTIONS §3.12 in Dense's layout, bit for bit Dense's matrices of the
//! representatives, and the cube-group transforms of the orthonormal coefficients: each pair
//! takes its multipole through O(Pᵀ), the class matrix by Dense's chain and O(P) into the
//! local, signed permutations for the elements that fix the z-axis and dense per-degree
//! blocks for the others. So Classes agrees with Dense, and with Rotation, to rounding, and
//! is deterministic and rank-invariant as Dense is.
//!
//! Under [`HelmholtzM2l::Batched`] (Helmholtz CH3.2c; proposal §5.3) a level whose tables
//! fit the same budget (Dense's `select`) holds Dense's matrices in split planes, A_r and
//! A_i each n × n (`BatchedM2l`), and its M2L level call runs as Laplace's batched M2L
//! does, with a layout specific to split planes. In blocks of `M2L_BLOCK_TARGETS`
//! consecutive targets it visits the offset
//! indices d in order, the pairs of the grouped view's `batch(d)` whose target lies in the
//! block, m columns a pair, through `tetraleaf_simd::MatrixKernel::accumulate_columns` (on the
//! ISA of the P2P kernel, the scalar path for [`P2pChoice::Reference`]), each table read
//! once per block. Per offset, on each column, in the default [`MulAdd::Separate`] mode
//! (`MatrixSet::apply`'s steps, product and sum rounded apart):
//!
//! - real multipoles (real k, real charges): L_r += A_r M, then L_i += A_i M, Dense's chain
//!   bit for bit;
//! - complex multipoles: L_r += A_r M_r; L_r −= A_i M_i (L_r negated, A_i M_i added and L_r
//!   negated back, exact); L_i += A_i M_r; L_i += A_r M_i. Each column sums the real plane's
//!   products before the imaginary plane's where Dense alternates them per k, so Batched is
//!   Dense to rounding here (Helmholtz CH3.2a), with no per-target epilogue;
//! - Yukawa (one real plane in and out, Helmholtz CH2.1d1; "Yukawa" below): L += A M, Dense's
//!   chain bit for bit, its levels by the one-plane bytes (`BatchedM2l::select_within_for`).
//!
//! In the opt-in [`MulAdd::Fused`] mode ([`with_m2l_mul_add`](HelmholtzOperator::with_m2l_mul_add))
//! each step is one fma: Dense to rounding also with real multipoles (per element within
//! about n u of the separate form, relative to the sum of its terms' magnitudes).
//! See `tetraleaf-validate/results/helmholtz-ch3-2c.md`.
//!
//! An element depends on its own column only, and a target meets the offsets in the order
//! of its row, so the level call is the pair body (the same calls with one column per
//! vector) bit for bit: the same at every thread count, block split and ISA, and on P ranks
//! the one-rank output. Levels without tables run target by target by RCR.
//!
//! [`HelmholtzM2l::Auto`] (Helmholtz CH3.2d) is the rule per level: Batched in the fused
//! mode on every vector ISA ([`auto_m2l_mul_add`]; unless
//! [`with_m2l_mul_add`](HelmholtzOperator::with_m2l_mul_add) names a mode) on the levels of degree p_l at most a crossover that fit the budget, from
//! the finest level up (`BatchedM2l::select_within`), RCR on the others. The crossover is
//! [`auto_batched_max_degree`] of the column kernel's ISA and the multipole planes, or the
//! degree named by [`with_m2l_max_degree`](HelmholtzOperator::with_m2l_max_degree); so the
//! choice is a function of the degrees, the budget and the machine class only (proposal
//! §2, constraint 9), and each level runs Batched's or Rotation's level call as those
//! settings do, deterministic and rank-invariant alike. `HelmholtzFmmBuilder` agrees the
//! crossover over the ranks.
//!
//! Since Helmholtz CH4.0 Auto also reads each level's V list over the whole tree, a
//! [`LevelShape`] of its pairs and boxes ([`with_level_shapes`](HelmholtzOperator::with_level_shapes),
//! which `HelmholtzFmmBuilder` counts and sums over the ranks): Batched reads each offset's
//! table once per block and offset met, so on a level whose blocks meet few pairs per offset
//! (a sparse level: a surface's boxes have short V rows; or a coarse one: level 2 is a single
//! block) it reads n² values for few columns and loses to Rotation. A level then runs
//! Batched only where the estimate of its columns per table read,
//! [`LevelShape::batched_columns`], is at least [`auto_batched_min_columns`] of the ISA, the
//! planes and its degree (and p_l at most the crossover). A
//! level of one block (at most [`M2L_BLOCK_TARGETS`] boxes; level 2 of a full tree) runs Rotation
//! whatever its estimate ([`AUTO_BATCHED_MIN_TARGETS`], [`LevelShape::batched_term`]): its level
//! call has at most eight narrowed blocks to share among the threads (CH4.0m). The shapes are integers
//! summed over the ranks, so this term is a function of the global tree (constraint 9) and
//! every rank chooses alike. Batched's level call also narrows its blocks on a level with
//! fewer blocks than threads ([`batched_block_targets`]; or a width named by
//! [`with_m2l_block_targets`](HelmholtzOperator::with_m2l_block_targets)), so that every thread
//! has a block: a split of the execution only, since the call is the pair chain bit for bit
//! at every width. Under [`BatchedRows::Auto`] (Helmholtz CH4.0f; opt-in, measured neutral) such a
//! level keeps full blocks of [`M2L_BLOCK_TARGETS`] and cuts each into row slices instead
//! ([`batched_row_slices`]; `MatrixKernel::accumulate_rows`): each (block, slice) a task, every
//! element the same chain, so again no bit moves. The term cannot read the thread count (Batched's bits are not Rotation's).
//!
//! By default (Helmholtz CH6.2h, decision D8,
//! [`with_auto_plane_wave`](HelmholtzOperator::with_auto_plane_wave) turns it off) Auto takes
//! the exponential M2L first: on each level of degree p_l at least
//! [`auto_plane_wave_min_degree`] of the ISA and the planes (or the degree named by
//! [`with_m2l_plane_wave_min_degree`](HelmholtzOperator::with_m2l_plane_wave_min_degree)) to
//! which the precision rule below gives a quadrature, at the level's own degree for
//! ε ≥ 10⁻⁶ or no tolerance and at the raised degree for 10⁻⁸ ≤ ε < 10⁻⁶ (Helmholtz
//! CH6.1g, CH6.1h), with Im κ_l below
//! [`AUTO_PLANE_WAVE_MAX_IM_KAPPA`], in f64 only; then Batched on the other levels as before
//! (the levels with waves take no batched tables and none of the budget), RCR on the rest.
//! A function of k, the levels' widths and degrees, the tolerance and the machine class
//! (constraint 9); each level runs PlaneWave's, Batched's or Rotation's level call
//! unchanged, so the output is deterministic and rank-invariant as theirs.
//! `HelmholtzFmmBuilder` agrees the smallest degree over the ranks. On Yukawa Auto takes the
//! waves by a cost model instead, with no smallest degree and no bound on Im κ_l (Helmholtz
//! CH2.1d3b; below, "Yukawa").
//!
//! Under [`HelmholtzM2l::PlaneWave`] (Helmholtz CH6.1d; opt-in; CONVENTIONS §3.14, "Merge
//! and shift", with the conversions and shifts of §3.15, "Exponential M2L") a level runs the
//! exponential M2L where its [`PlaneWavePrecision`] gives it a quadrature: by the rule
//! (`tetraleaf_tables::helmholtz::plane_wave::merge::select`, measured in the FMM in Helmholtz
//! CH6.1e: iprec 2 at the FMM's tolerance ε ≥ 10⁻⁶;
//! [`with_plane_wave_tolerance`](HelmholtzOperator::with_plane_wave_tolerance), or without
//! one by the level's degree; a function of k, the level's width, its degree and ε) or
//! named per level, and only where κ_l = k w_l lies in the quadrature's tables; RCR on the
//! others. Below ε = 10⁻⁶ the rule raises the degree of each level with a quadrature
//! (Helmholtz CH6.1g, CH6.1f's resolving degree; `merge::plane_wave_degree`): iprec 3 at
//! p_w = max(p_l, 28) for 10⁻⁷ ≤ ε < 10⁻⁶ and at max(p_l, 32) for 10⁻⁸ ≤ ε < 10⁻⁷, none
//! below 10⁻⁸. The operator then builds its RCR tables at those degrees (again at the
//! degrees given when a later setting takes the waves away), so the level's stores, its M2L
//! and its leaves' operators run at p_w ([`degree`](HelmholtzOperator::degree);
//! [`base_degree`](HelmholtzOperator::base_degree) the degree given), and by
//! [`PlaneWaveRaise`] ([`with_plane_wave_raise`](HelmholtzOperator::with_plane_wave_raise);
//! Helmholtz CH6.1h) its translations too ([`PlaneWaveRaise::Level`]) or not:
//! under [`PlaneWaveRaise::Leaves`] and [`PlaneWaveRaise::M2l`] the M2M from the level to
//! its parent reads, and the L2L into it fills, the first p_l degrees of its expansions
//! ([`translation_degree`](HelmholtzOperator::translation_degree);
//! `TableChoice::with_m2l_degrees`), while the M2M from its children fills, and the
//! L2L to them reads, all p_w; under [`PlaneWaveRaise::M2l`] its leaves' operators (P2M, L2P,
//! P2L into and M2P from its boxes) also work on the first p_l degrees, through a scratch
//! expansion at p_l. The default, [`PlaneWaveRaise::Rule`], runs `M2l`
//! at 10⁻⁷ ≤ ε < 10⁻⁶ and `Leaves` at 10⁻⁸ ≤ ε < 10⁻⁷. Named precisions and named degrees
//! raise nothing. Under the rule the FMM's errors stay within about 1.1×
//! Rotation's at the degrees given on CH3.1c's cases (`tetraleaf-validate/results/helmholtz-ch6-1e.md`)
//! and, below 10⁻⁶, on CH6.1e's cases at 10⁻⁷ and 10⁻⁸
//! (`tetraleaf-validate/results/helmholtz-ch6-1g.md`). The quadratures' α counts bound the
//! region's corner, lateral offsets to 4√2 box widths (`RHO_MAX`, CH6.2g). The level call
//! follows Laplace's
//! (`crate::operator`, "The plane-wave M2L") without its vector kernels, by chunks of
//! parents (Helmholtz CH6.2a): the level is cut, in index order, into chunks of consecutive
//! whole parents whose computed children's distinct V sources fit the waves buffer (each
//! parent joins the chunk while they fit; one parent's sources, at most its 216 slots, always
//! do). For each chunk, each group of one or two charge columns and each frame f = 0, 1, 2,
//!
//! 1. **outgoing**: the up and down waves of frame f of the chunk's sources, own and ghost
//!    boxes (the multipole rotated into the frame by Oⁿ(Q), its modes and the waves, 2W
//!    reals each, every value complex), the pool splitting the sources;
//! 2. **merge and shift**, parent by parent (consecutive boxes with one parent key), the
//!    pool splitting the chunk at parent boundaries: the parent's computed children (with
//!    a V row) and their sources by slot; for the up and then the down direction of f,
//!    every accumulator whose (geometric) mask holds a computed child sums its slots
//!    present in ascending order, each source's waves times its source shift, from zero;
//!    every computed child adds its accumulators in ascending mask order and multiplies the
//!    sum by its child shift; then each computed child with waves converts its up and then
//!    its down waves into a local in the frame and adds it, rotated back by Oⁿ(Q)ᵀ.
//!    Or by child ([`PlaneWaveSplit`]; Helmholtz CH6.2f), one task per box of the chunk:
//!    each computed child finds its parent's run and their sources by slot, sums the
//!    accumulators whose mask holds it, adds them and converts, the steps above for this
//!    child alone (its siblings' shared accumulators computed again by each). The shared
//!    drivers' split by parents never cuts a piece below `PARENT_GRAIN` = 64 boxes, so a
//!    level of 64 boxes ran on one thread; [`PlaneWaveSplit::Auto`] takes the split by child
//!    on a chunk whose split by parents makes at most half as many pieces holding a computed
//!    box as the pool has threads.
//!
//! Every local receives frame 0, then 1, then 2, each a fixed chain of its parent's
//! accumulators, which depend on the geometry of the slots alone, and a box's waves are a
//! function of its multipole alone, so the output is the same at every thread count and
//! every bound of the buffer and, as Laplace's argument goes, on P ranks the one-rank output
//! bit for bit, under either split (a child's chain is the same whichever task runs it). A
//! source read by two chunks has its waves computed in each. The pair body
//! ([`PairOperator`]) translates each pair by `PlaneWaveLevel::m2l` along the direction
//! merge and shift gives it (`PlaneWaveTables::pair_direction` of the offset and the
//! target's child index), which the level call equals to rounding (its two shift factors
//! are the pair's to rounding). It approximates M2L within its quadrature's error, so it is
//! not Rotation's output. The waves buffer holds one frame of a chunk's sources, 4W reals
//! per box per column (2W per direction). Pair columns only when the entire paired level fits the byte bound
//! ([`with_plane_wave_buffer`](HelmholtzOperator::with_plane_wave_buffer); none: a whole
//! level; at least [`MIN_BUFFER_BOXES`] boxes of each level), with a position per box of the
//! largest level and the chunk's source list, sized from the plan by `HelmholtzFmmBuilder`
//! ([`with_plane_wave_boxes`](HelmholtzOperator::with_plane_wave_boxes)), which bounds it
//! by its node budget over the ranks per node (proposal §2, constraint 7); each scratch set
//! holds a level's buffers and the pair scratch of every level with waves;
//! [`plane_wave_bytes`](HelmholtzOperator::plane_wave_bytes) reports them with the tables,
//! and [`plane_wave_counts`](HelmholtzOperator::plane_wave_counts) the chunks and the waves
//! computed.
//! A level with waves but no V pair on any rank (the near rules moved them all to P2P;
//! [`with_diagonal_sources`](HelmholtzOperator::with_diagonal_sources)' count 0) takes no
//! tables, buffer or scratch: its level call has no pair and returns, while it keeps the
//! choice, its degrees and what [`m2l_on`](HelmholtzOperator::m2l_on), the precision, the
//! waves per direction and the cost model report (Helmholtz CH8.5; the census found 8 GiB
//! sized so on W1 at kD = 1000, 10⁻⁸).
//! f64 only (§3.15, "Precision and range"): f32's range is untested (the factors reach
//! about 10³⁴ at iprec 3).
//!
//! The diagonal form (Helmholtz CH4.2b1; proposal §3.6, §5.4;
//! [`with_diagonal`](HelmholtzOperator::with_diagonal), the operator's default
//! [`HelmholtzDiagonal::Off`], the builder's [`HelmholtzDiagonal::Auto`])
//! runs on the levels whose M2L is RCR's under the setting above (no waves, no Dense, Classes
//! or Batched tables), so it composes with every [`HelmholtzM2l`]: each offset class c of
//! such a level with E(l, c) ≤ θ ε ([`diagonal_rule_classes`]: the bound of
//! `tetraleaf_tables::helmholtz::diagonal::class_bounds`, θ = 1/2, S6's constants of f64 for the
//! transfer functions' build, or of f32 at ε ≥ 10⁻⁴ only, decision D3) takes `DiagonalM2l`'s
//! transfer function; the others stay on RCR. The transfer functions are interpolated in ŝ · t̂
//! from a double-double table ([`TransferBuild::Interpolated`], C_T = 0.23, the default
//! [`DEFAULT_DIAGONAL_BUILD`]) or built per sample in double-double
//! ([`TransferBuild::Direct`], C_T = 0.15, so a class may pass at a tighter tolerance; the
//! trusted path; Helmholtz CH4.2c2,
//! [`with_diagonal_build`](HelmholtzOperator::with_diagonal_build)).
//! [`HelmholtzDiagonal::Rule`] reads the FMM's tolerance
//! ([`with_plane_wave_tolerance`](HelmholtzOperator::with_plane_wave_tolerance)),
//! [`HelmholtzDiagonal::Tolerance`] a named one. A level takes it only where its scratch fits
//! the budget ([`with_diagonal_budget`](HelmholtzOperator::with_diagonal_budget)) at the largest
//! count of its V sources over the ranks
//! ([`with_diagonal_sources`](HelmholtzOperator::with_diagonal_sources)), else the whole level
//! runs RCR, the same on every rank. Its level call forms the signature of every distinct
//! source of a diagonal pair and vector once (S → F, blocks over the pool), then, in chunks of
//! consecutive targets over the pool, zeroes each target's accumulator per vector, adds its
//! diagonal pairs in row order, F → R into its local, then its RCR pairs in row order: each
//! local's chain is its own row's, so the output is the same at every thread count and chunk
//! width ([`with_diagonal_chunk`](HelmholtzOperator::with_diagonal_chunk)) and on P ranks the
//! one-rank output (proposal §5.4, step 3). [`m2l_on`](HelmholtzOperator::m2l_on) reports such
//! a level as [`HelmholtzM2l::Rotation`], [`diagonal_classes`](HelmholtzOperator::diagonal_classes)
//! its classes, [`diagonal_counts`](HelmholtzOperator::diagonal_counts) its pairs. The pair body
//! ([`PairOperator`]) takes a diagonal offset by S → F, the pair and F → R of the pair alone,
//! the level call to rounding. Its tables are built in the table store where the operator has
//! one ("The table store"); their build time is [`TableTimings::diagonal`]. The φ step of its
//! S → F and F → R is the product by default; with the feature `rustfft` or `fftw`,
//! [`with_phi_step`](HelmholtzOperator::with_phi_step)'s [`HelmholtzPhiStep`] may make it rustfft's
//! FFT per box and ring (Helmholtz CH4.6a1) or FFTW's per box (CH4.6b, GPL-licensed; proposal §6.7,
//! D7), the product to rounding, with the same guarantees of bits;
//! [`phi_step_on`](HelmholtzOperator::phi_step_on) reports each level's, and
//! [`phi_fingerprints`](HelmholtzOperator::phi_fingerprints) and
//! [`with_phi_product`](HelmholtzOperator::with_phi_product) are the builder's agreement of the
//! ranks.
//!
//! The time rule (Helmholtz CH4.3b1, [`HelmholtzDiagonal::Auto`]) takes the bound's classes
//! of a level only where a cost model of the level calls puts the diagonal
//! level below the M2L the level would run otherwise ([`DiagonalCosts`], per machine class,
//! [`diagonal_costs`]; named by [`with_diagonal_costs`](HelmholtzOperator::with_diagonal_costs)):
//! S → F and F → R per box with a V row, the diagonal pair per pair of a diagonal class, RCR's
//! pair per pair of the others, the exponential M2L per box with a V row, each a (p + 1)² +
//! b (p + 1)³ thread-ns. For iprec 3 at p_w ≥ 41 the measured host classes have
//! a separate wave unit (CH4.7d), unless the costs are named. It reads the level's V lists
//! ([`DiagonalShape`]: the boxes with a V
//! row and the pairs per class,
//! [`with_diagonal_shapes`](HelmholtzOperator::with_diagonal_shapes), which the builder counts
//! in its plan and sums over the ranks; the uniform level's without them): on an RCR level
//! against RCR ([`diagonal_beats_rcr`]); under [`HelmholtzM2l::Auto`] on a level with waves the
//! waves unless the form beats them, then the cheaper of the form and RCR
//! ([`wave_level_choice`]; the waves cost per box, the form per pair, so the order turns on the
//! pairs per box; RCR never against the waves alone, Helmholtz CH4.3b2a: at the resolving
//! degree RCR's constant under-predicts RCR on sparse levels). A
//! level with waves keeps its resolving degree p_w whatever the time rule gives it (Helmholtz
//! CH4.3b2a, matched accuracy: at 10⁻⁸ the raise made the defaults 1.07–2.2× more accurate than
//! the form at p_l, CH4.3b1): its stores, its M2L and its leaves' operators at p_w, its
//! translations as `PlaneWaveRaise` gives the waves, the form's classes the bound's at p_w (at a
//! higher degree the bound's rounding term passes fewer classes at low k a); the form's scratch
//! at p_w must fit the budget, or the level keeps its waves. A level taken
//! from the waves takes no batched tables
//! ([`taken_from_waves`](HelmholtzOperator::taken_from_waves)). The builder's V rule reads
//! `wave_levels` before the plan, a superset of the operator's levels with waves; its grouping
//! per (parent, source) converts exact pairs under every M2L. Each choice is a function of
//! agreed counts, (p, k̂, ε, T) and agreed constants, so the same on every rank and at every
//! rank count; the scratch budget's whole-level fallback comes first. It takes no level below
//! k a = [`DIAGONAL_AUTO_MIN_KA`] (2.8, S6's calibrated range), and there leaves the waves too.
//!
//! Every level call of the Helmholtz FMM, of every kind and under every setting, is timed on
//! the calling thread's clock per level and kind by the crate's one timing wrapper, outside
//! the operator
//! ([`HelmholtzFmm::kind_timings`](crate::helmholtz::HelmholtzFmm::kind_timings); Helmholtz
//! CHA.7c) with two clock reads per call, preserving every value. The exponential M2L's
//! level call also times its two passes per chunk, column group and frame, the waves and merge and
//! shift
//! ([`plane_wave_times`](HelmholtzOperator::plane_wave_times); Helmholtz CH6.2d): four clock
//! reads more, no value changed; and merge and shift's thread-seconds by part, on each
//! worker's own clock (Helmholtz CH6.2f): its tasks (busy), the accumulators' shifts, the
//! children's sums and shifts, and the conversions, a few clock reads per parent or child
//! and frame, drained from the scratch sets after the level call. The diagonal level call
//! times its two passes, S → F and the targets, and the workers' thread-seconds of S → F, the
//! diagonal pairs, F → R and the RCR pairs, the same way
//! ([`diagonal_times`](HelmholtzOperator::diagonal_times); Helmholtz CH4.2b2), with each
//! level's tables' build ([`diagonal_build_time`](HelmholtzOperator::diagonal_build_time)).
//!
//! # The tables' build
//!
//! Every setting that changes the tables chooses them again (`select_tables`), each level's
//! M2L first (the diagonal form's classes included, since Helmholtz CH2.2b1), then the RCR
//! tables: built again only where their degrees or their levels with M2L tables change. RCR's
//! M2L coaxial tables and stored M2L y-blocks are built only on the levels with an RCR pair
//! (Helmholtz CH2.2b1; the y-blocks since CH4.0h on the levels whose M2L is RCR's): a level
//! with waves, Batched, Dense or Classes never reads them, nor a level that the diagonal form
//! takes whole, with every V offset in its classes (under the defaults at kD ≥ 500 every level
//! of W1; `tetraleaf-validate/results/helmholtz-ch2-2b1.md`). The tables of a level are the
//! same function of the same inputs whichever levels are built, so the output is that of RCR
//! M2L tables on every level bit for bit; the doc-hidden
//! `HelmholtzOperator::with_m2l_tables_everywhere` builds them so, the tests' trusted path.
//! The translations (M2M, L2L and their octant y-blocks) are built only for the level pairs
//! from the first far level, the coarsest level whose expansions a V, W or X pair reads, and not
//! on a pruned level (Helmholtz CH8.3; "Pruning" below): above it no output reads a multipole and
//! every local is zero. On W1 at kD = 1000 this leaves out level 1's two octant y-block sets of
//! degree 241 (151 MB, CH8.0c3's report §5); the doc-hidden
//! `HelmholtzOperator::with_translations_everywhere` builds every pair, the tests' trusted path.
//! The builds run their parts
//! (`tetraleaf_tables::parts`) on the operator's pool, each part a function of its inputs alone,
//! so the tables, and the output, are the serial build's bit for bit at every thread count;
//! the scratch sets, one per thread, are made on the pool too. An operator from
//! [`HelmholtzOperator::unbuilt`] builds nothing until
//! [`build_tables`](HelmholtzOperator::build_tables) consumes it (its state
//! [`Unbuilt`]). The builder sets the pool and all settings before this single build.
//! Only a built operator runs level calls. [`HelmholtzOperator::table_timings`] reports the build by part.
//!
//! # The table store
//!
//! With [`with_table_store`](HelmholtzOperator::with_table_store) (Helmholtz CH2.2a;
//! `HelmholtzFmmBuilder::table_store`) the RCR tables are built in a
//! `tetraleaf_tables::helmholtz::store::TableStore` that other operators of the process share:
//! each part (a translation, an M2L coaxial table, a y-block set) is keyed by its own inputs (k̂
//! of its level, its degrees, the integer class of its shift), taken from the store where it is
//! there and put into it where it is built. An operator at the same k on the same domain, or at
//! k doubled (k̂_{l+1}(2k) = k̂_l(k) exactly), takes the levels it shares with an earlier one;
//! the tables, and so every output, are those built without a store, bit for bit.
//! [`table_build`](HelmholtzOperator::table_build) reports the build per level: the parts built
//! and reused, their thread-seconds and the level's bytes. Since Helmholtz CH2.2b2 the diagonal
//! form's tables are built in the same store: each class's transfer functions keyed by (k̂_l,
//! the degree, the class, the transfer build) and the conversions by (the degree, the power
//! scale), the levels holding them by `Arc`, so an octave takes every diagonal level but the new
//! coarse ones, and the levels of one degree share their conversions;
//! [`diagonal_table_build`](HelmholtzOperator::diagonal_table_build) reports them per level. Since
//! Helmholtz CH2.2b3a so are the tables of Dense, Classes and Batched (each level's matrices keyed
//! by (the family, k̂_l, p_l), Classes' transforms by their degree) and of the exponential M2L
//! (each level's keyed by (k̂_l, its degree, its precision, the reach `RHO_MAX`)), reported by
//! [`matrix_table_build`](HelmholtzOperator::matrix_table_build) and
//! [`plane_wave_table_build`](HelmholtzOperator::plane_wave_table_build). The store is per
//! process: each rank has its own. Since Helmholtz CH2.2c the operator's table builds (the
//! exponential M2L's, the matrices', the diagonal form's level by level, coarse first, and the RCR
//! tables) are one build of the store's least-recently-used order
//! (`TableStore::begin_build`), so the store evicts once, after the RCR tables: under a cap
//! below one operator's tables a level's new parts no longer evict parts that a later build of the
//! same operator reads, and an octave keeps the reuse of an unbounded store. Within it the store
//! may exceed its cap by the operator's new parts, which its tables hold anyway;
//! [`table_store_bytes`](HelmholtzOperator::table_store_bytes) gives the store after it.
//!
//! # Execution
//!
//! The level calls run on the shared drivers of `tetraleaf-exec` (Helmholtz CH2.0, CH3.5),
//! target by target in the plan's order, serially or on the operator's pool
//! ([`HelmholtzOperator::with_pool`]), each thread with its own scratch; the output is the
//! same at every thread count. The shared batched M2L does not apply (`driver::m2l_block`
//! assumes Laplace's layout); under [`HelmholtzM2l::Batched`] the M2L level call of a level
//! with tables runs the operator's own block instead, and under [`HelmholtzM2l::PlaneWave`]
//! a level with waves merge and shift ("M2L"). [`PairOperator`] runs the same
//! bodies pair by pair.
//!
//! A Rotation (RCR) level splits by pairs where its boxes are few (Helmholtz CH4.0i;
//! [`RcrSplit`], [`with_rcr_split`](HelmholtzOperator::with_rcr_split)): target by target
//! one task holds a box's whole V row, so a level of fewer boxes than threads leaves threads
//! idle (level 2 of W1 at kD = 500, 64 boxes at p = 131). By pairs, the level's V pairs in
//! the plan's order run in chunks that fit a buffer
//! ([`with_rcr_buffer`](HelmholtzOperator::with_rcr_buffer)): every pair of a chunk writes
//! its contribution, the terms `HelmholtzTables::m2l` adds to the local, into a slot of its
//! own on the pool, the chunk's pairs by polar angle and distance so that consecutive pairs
//! share their y-blocks (which the scratch keeps where they are formed per call) and coaxial
//! table; then every target adds its pairs' slots in its row's order. Each value of a local
//! receives the same terms, computed by the same operations and added in the same order, so
//! the output is target by target's bit for bit under every split, thread count and buffer,
//! and [`RcrSplit::Auto`] may read the pool's threads: by pairs on a level of degree at least
//! [`RCR_PAIR_MIN_DEGREE`], and of degree at least [`RCR_PAIR_FEW_DEGREE`] where its targets
//! with a V row are fewer than [`RCR_PAIR_SHARE`] times them ([`rcr_by_pairs`]).
//!
//! # Yukawa
//!
//! Yukawa (k = iκ, Helmholtz CH2.1b; proposal §5.5) runs on the same level calls with real
//! tables (`tetraleaf_tables::helmholtz`, Helmholtz CH2.1a): each real charge column is one
//! real vector of one plane, so the tables take one plane and c m vectors (m with real charges;
//! 2m with complex ones, Re q⁰, Im q⁰, …, the storage of [`Densities`]' two planes per vector),
//! and so do P2L (`leaf::p2l_yukawa`), M2P (`leaf::m2p_yukawa`, output column j for charge
//! column j) and P2P (`P2pKernel::evaluate_yukawa_many` over every column in one call, Helmholtz
//! CH9.2b, each column `evaluate_yukawa`'s bits; or `p2p::p2p_yukawa` per column under
//! [`P2pChoice::Reference`]); P2M is the batched kernel as for real and complex k (Helmholtz
//! CH2.1c: `LeafP2m` restates `p2m_yukawa` per real column), and so is L2P (Helmholtz CH2.1e:
//! `LeafL2p` restates `l2p_yukawa` per real local).
//! Its M2L is [`HelmholtzM2l::Rotation`] or [`HelmholtzM2l::Dense`] (one real matrix per offset),
//! or since Helmholtz CH2.1d1 [`HelmholtzM2l::Classes`] (16 one-plane class matrices, the same
//! transforms) and [`HelmholtzM2l::Batched`] (Dense's one matrix per offset, one column-kernel call
//! per offset, Dense's chain bit for bit), their levels chosen by the one-plane bytes;
//! and since Helmholtz CH2.1d2 [`HelmholtzM2l::PlaneWave`] (FMM3D's quadratures at κ_l = iκ̂ w_l on
//! the imaginary axis, a real multipole plane in and a real local plane out through the complex
//! waves, `tetraleaf_tables::helmholtz::plane_wave::pair`'s "Yukawa"; its levels by the same rule
//! as for real k, a level with κ_l beyond the tables on RCR). Since Helmholtz CH2.1d2b, with a
//! tolerance and the degree rule's Yukawa term (the levels' tolerances
//! [`with_level_tolerances`](HelmholtzOperator::with_level_tolerances), the builder's
//! `degree_rule`'s; Helmholtz CHA.7f), each level's precision, resolving degree and raise form
//! read the term's
//! ε_l = ε min(1, e^{c₂ κ a}/max(1, c κ a₀)), the tolerance its degree meets, kept at min(ε, 10⁻⁸)
//! or above, in place of ε ([`plane_wave_tolerance`](HelmholtzOperator::plane_wave_tolerance)):
//! read from ε, the waves stopped at the quadrature's error while Rotation at the same degrees
//! converged to ε_l (up to 41.8× Rotation's error at 10⁻⁶ on the constant density,
//! tetraleaf-validate/results/helmholtz-ch2-1d2.md §3.3);
//! [`HelmholtzM2l::Auto`] (Helmholtz CH2.1d3a; Rotation on every level before) runs Batched or
//! Rotation by Yukawa's own constants: Yukawa's tables take one plane in and one out whatever the
//! charges (one call L += A M per offset, half the one-plane class's arithmetic) and RCR runs on
//! real rotations, so its costs are a class of their own, [`auto_yukawa_batched_max_degree`] and
//! [`auto_yukawa_batched_min_columns`] of the column kernel's ISA in place of the real classes'
//! crossover and m* (the same term on the levels' V lists, the same budget), agreed over the ranks
//! by `HelmholtzFmmBuilder` as theirs are. Since Helmholtz CH2.1d3b Auto with its waves
//! ([`with_auto_plane_wave`](HelmholtzOperator::with_auto_plane_wave), the default) also takes
//! the exponential M2L on Yukawa, by a cost model rather than a degree
//! ([`plane_wave_min_degree`](HelmholtzOperator::plane_wave_min_degree) `None`): the waves' cost
//! follows the quadrature's wave count, which damping cuts (4 waves per direction at κ_l = 25i,
//! about 1,200–2,900 undamped), and the raised degree p_w their tolerance gives them, so no degree
//! separates the levels where they win. Every level PlaneWave's rule gives a quadrature is a
//! candidate (`wave_levels`, before the plan; at every degree and Im κ_l in the tables, without
//! real k's bound [`AUTO_PLANE_WAVE_MAX_IM_KAPPA`]); after the plan a candidate keeps its waves
//! where [`YukawaM2lCosts`] of the machine class ([`yukawa_m2l_costs`] of the column kernel's ISA,
//! or named by [`with_yukawa_m2l_costs`](HelmholtzOperator::with_yukawa_m2l_costs), which the
//! builder agrees over the ranks) puts the waves' level at p_w at most the level of the M2L the
//! Batched rule above gives it at p_l, each on the level's agreed V lists (the diagonal shapes'
//! boxes with a V row and pairs, the level shapes' m̂; [`yukawa_wave_choice`]), and has V pairs;
//! else that M2L at p_l, without the raise. [`yukawa_wave_choice`](HelmholtzOperator::yukawa_wave_choice)
//! reports each candidate's. A function of k, the levels' widths and degrees, ε, the machine
//! class and the global tree (constraint 9); each level runs PlaneWave's, Batched's or Rotation's
//! level call unchanged, so the output stays deterministic and rank-invariant. No level
//! takes the diagonal form, since the high-frequency regime does not occur. The kind is a
//! field of the operator, read per level call or leaf body, never in an inner loop
//! (decision D4).
//!
//! # Pruning
//!
//! [`with_pruned_levels`](HelmholtzOperator::with_pruned_levels)`(n)` prunes the levels 0..n
//! (Helmholtz CH2.3a; proposal §5.5 and §6.3; the rule is [`crate::helmholtz::pruning`], which
//! the builder applies to Yukawa and, since Helmholtz CH5.1a, complex k): on a pruned level the
//! M2L, P2L and M2P level calls, and P2M and L2P, return at once, without reading the clock; the M2M call whose parents lie on a
//! pruned level and the L2L call whose parents do return too. No call writes a pruned level's
//! multipoles or locals, so they keep the evaluator's zeros, and an L2L out of a pruned level
//! would add those zeros. The pair bodies (`PairOperator`) skip the same pairs, from the keys'
//! levels, so the pair path stays the level calls' bit for bit. No translation table between a
//! pruned level and its child level (Helmholtz CH8.3), no RCR M2L table or block, and no
//! Dense, Classes or Batched table, and no exponential M2L's level (Helmholtz CH2.1d2: Yukawa under
//! PlaneWave; neither its waves nor its raised degree), and the diagonal form takes no pruned level
//! (Helmholtz CH5.1a: no transfer functions, signatures or buffer there). A pruned level is the
//! regime D of proposal §3.6 ([`regimes`](HelmholtzOperator::regimes)). The plan and its
//! exchanges are unchanged; [`m2l_on`](HelmholtzOperator::m2l_on) reports the M2L a pruned level
//! would run. The first clause leaves no occupied leaf on a pruned level, so the leaves' own calls
//! there hold no point; under the second, by the points' spacing (Helmholtz CH2.3g), or with a level
//! named by hand, a pruned level may hold leaves: their targets lose their far field from that
//! level's lists and their sources drop out of every other box's (their P2M is skipped too), but a
//! leaf's M2P, whose W sources lie on the next level, runs unless that level is pruned too.
//!
//! The levels above the first far level
//! ([`with_first_far_level`](HelmholtzOperator::with_first_far_level); Helmholtz CH8.3) are left
//! alone the same way for their translations only: no V, W or X pair
//! reads their expansions (the coarsest level such a pair reads, over every rank, which the
//! builder counts on its plan; levels 0 and 1 never, in any octree), so the M2M calls into them
//! and the L2L calls out of them return at once, and the tables hold no translation between them.
//! No M2M forms their multipoles (their leaves' P2M and L2P still run), which only the exchanges
//! move, and their locals are zeros either way; the output is the same bits. A V, W
//! or X pair that reads expansions above it panics in its level call or pair body, in every build.

use std::collections::HashMap;
use std::marker::PhantomData;
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use mpi::traits::Equivalence;
use rayon::ThreadPool;
use rayon::prelude::*;
use tetraleaf_math::{Complex, Layout};
use tetraleaf_node::Node;
use tetraleaf_octree::{MortonKey, morton};
use tetraleaf_plan::lists::NOFFSETS;
use tetraleaf_plan::operator::{
    FmmOperator, FmmSizes, L2l, L2p, M2l, M2m, M2p, P2l, P2m, P2p, PairOperator,
};
use tetraleaf_plan::plan::Plan;
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::{Level, Workspace, leaf, p2p};
use tetraleaf_simd::{
    HelmholtzCharges, HelmholtzMoments, Isa, IsaUnavailable, MatrixKernel, MulAdd, P2pKernel,
    SimdScalar,
};
use tetraleaf_tables::MatrixSet;
use tetraleaf_tables::geometry::M2L_OFFSET_COUNT;
use tetraleaf_tables::helmholtz::batched::BatchedM2l;
use tetraleaf_tables::helmholtz::classes::{ClassM2l, ClassScratch};
use tetraleaf_tables::helmholtz::dense::DenseM2l;
use tetraleaf_tables::helmholtz::diagonal::Conversions;
use tetraleaf_tables::helmholtz::leaf::LeafMoments;
use tetraleaf_tables::helmholtz::plane_wave::Precision;
#[cfg(feature = "gpu")]
use tetraleaf_tables::helmholtz::plane_wave::merge::MergeLevel;
use tetraleaf_tables::helmholtz::plane_wave::merge::{
    PlaneWaveM2l, RESOLVING_MIN_TOLERANCE, RESOLVING_STEP_TOLERANCE, plane_wave_degree,
    precision_for_tolerance, select,
};
use tetraleaf_tables::helmholtz::plane_wave::quadrature::{Quadrature, RHO_MAX, domain_of};
use tetraleaf_tables::helmholtz::range;
pub use tetraleaf_tables::helmholtz::range::{RangeError, RangeLimit, Width};
use tetraleaf_tables::helmholtz::store::{TableBuild, TableStore};
use tetraleaf_tables::helmholtz::{
    DEFAULT_BLOCK_BUDGET, HelmholtzScratch, HelmholtzTables, TableChoice,
};
use tetraleaf_tables::parts::Parts;
#[cfg(feature = "gpu")]
use tetraleaf_tables::plane_wave::MergeGeometry;
use thiserror::Error;

use super::batched::Batched;
use super::degree::LevelTolerances;
use super::machine::{Machine, MachineClass};
use super::node_signatures::{self, FormLevel, NodeSignatures};
use super::node_tables;
use super::{Densities, LeafScratch, Wavenumber, WavenumberKind};
use crate::cost::helmholtz::{LevelCosts, LevelM2l, LevelWork, TableBuildCosts};
use crate::driver::{self, Columns, Execution, HostKernel, debug_check_octant, offset_index};
use crate::fmm::OperatorKind;
use crate::geometry::{Domain, radius, relative_frame};
use crate::operator::{M2L_BLOCK_TARGETS, P2pChoice};

#[path = "operator_buffers.rs"]
pub(super) mod buffers;
#[path = "operator_diagonal.rs"]
pub(super) mod diagonal;
#[path = "operator_phi.rs"]
mod phi;
#[path = "operator_plane_wave.rs"]
mod plane_wave;
#[path = "operator_rcr.rs"]
mod rcr;
#[path = "operator_yukawa.rs"]
mod yukawa;

pub use diagonal::{
    DEFAULT_DIAGONAL_BUILD, DEFAULT_DIAGONAL_DAMPING, DIAGONAL_AUTO_MIN_KA,
    DIAGONAL_COST_CONSTANTS, DIAGONAL_COSTS_NEON, DIAGONAL_COSTS_X86, DIAGONAL_F32_MIN_TOLERANCE,
    DiagonalCosts, DiagonalCounts, DiagonalShape, DiagonalTimes, DiagonalTolerance,
    HelmholtzDiagonal, PLANE_WAVE_SOURCE_SHARE, WaveLevelChoice, diagonal_auto_in_range,
    diagonal_beats_plane_waves, diagonal_beats_rcr, diagonal_chunk_targets, diagonal_costs,
    diagonal_rule_classes, offset_class, wave_level_choice,
};
use diagonal::{DiagonalBuffer, DiagonalLevel, DiagonalScratch, DiagonalSettings};
#[cfg(feature = "fftw")]
pub use phi::fftw_version;
pub use phi::{HelmholtzPhiStep, RUSTFFT_VERSION, rustfft_cpu_features};
pub use plane_wave::{MIN_BUFFER_BOXES, PlaneWaveCounts, PlaneWaveSplit, PlaneWaveTimes};
use plane_wave::{PlaneBuffer, PlaneScratch, WavesLeftOut};
use rcr::RcrBuffer;
pub use rcr::{
    DEFAULT_RCR_BUFFER, RCR_PAIR_FEW_DEGREE, RCR_PAIR_MIN_DEGREE, RCR_PAIR_SHARE, RcrCounts,
    RcrSplit, rcr_by_pairs,
};
pub use tetraleaf_ref::helmholtz::diagonal::DampingFactor;
pub use tetraleaf_tables::helmholtz::diagonal::TransferBuild;
pub use yukawa::{
    YUKAWA_M2L_COST_CONSTANTS, YUKAWA_M2L_COSTS_AVX2, YUKAWA_M2L_COSTS_AVX512,
    YUKAWA_M2L_COSTS_NEON, YukawaLevelShape, YukawaM2lCosts, YukawaWaveChoice, yukawa_m2l_costs,
    yukawa_wave_choice,
};

/// One level's degree or M2L in place of the setting's, a measurement setting (Helmholtz
/// CH4.4b: the box errors mapped to levels and classes; `HelmholtzTuning::m2l_overrides`,
/// [`HelmholtzOperator::with_m2l_overrides`]). The other levels run as the setting gives them.
/// Not a rule: no default sets one.
#[derive(Clone, Debug, PartialEq)]
pub struct M2lOverride {
    /// The level, at least 2; a level beyond the tree is ignored.
    pub level: usize,
    /// The level's degree in place of the one given (the rule's at the tolerance): the
    /// settings' rules then read it, as they read the degree given (the waves' resolving
    /// degree, the time rule, the form's classes); `None` keeps the degree given.
    pub degree: Option<usize>,
    /// The level's M2L.
    pub m2l: OverrideM2l,
}

/// The M2L of a level an [`M2lOverride`] names.
#[derive(Clone, Debug, PartialEq)]
pub enum OverrideM2l {
    /// The setting's choice on the level, at the override's degree.
    Setting,
    /// RCR (Rotation's level call), and no waves, diagonal form, Batched, Dense or Classes
    /// tables there, at the level's degree: the degree named, else the degree it would run at
    /// (the waves' resolving degree p_w where the setting raises it). So the level's M2L is
    /// exact to its truncation; its translations' degree is the setting's
    /// ([`PlaneWaveRaise`]), or the degree named.
    Rcr,
    /// The setting's choice on the level, with these diagonal classes (indices into
    /// `tetraleaf_ref::helmholtz::diagonal::classes()`) run by RCR where the setting gives the
    /// level the diagonal form: the classes are chosen first (the bound, the time rule), then
    /// these taken off; with none left the level runs RCR.
    RcrClasses(Vec<usize>),
    /// No M2L on the level (Helmholtz CH2.3f1: the part of a level's M2L in the error, where the
    /// pruning rule cannot prune the level, the coarsest occupied leaf level among them): its M2L
    /// level call returns at once, so the level's V pairs add nothing to its locals; its tables are
    /// chosen as under [`Rcr`](Self::Rcr) (no waves, diagonal form or matrix tables), which
    /// [`HelmholtzOperator::m2l_on`] reports as Rotation; every other call of the level (P2M,
    /// M2M, P2L, M2P, L2L, L2P, P2P) and every other level as the setting gives it. The V pairs a
    /// near rule converts still run, as near pairs. The level's degree is the one named, else the
    /// one given.
    Off,
}

/// Why an [`M2lOverride`] is refused.
#[derive(Clone, Debug, Error, PartialEq)]
pub enum OverrideError {
    /// The level is below 2 (levels 0 and 1 have no M2L).
    #[error("an M2L override names level {0}; the M2L runs on levels 2 and below")]
    Level(usize),
    /// A class index is not one of the diagonal form's classes.
    #[error("an M2L override names class {class} of {count}")]
    Class {
        /// The class named.
        class: usize,
        /// The number of classes.
        count: usize,
    },
    /// Two overrides name the same level.
    #[error("two M2L overrides name level {0}")]
    Repeated(usize),
}

impl M2lOverride {
    /// Checks a list of overrides: levels at least 2, each named once, and the classes
    /// within `tetraleaf_ref::helmholtz::diagonal::classes()`.
    ///
    /// # Errors
    ///
    /// The first [`OverrideError`] of the list.
    pub fn check(overrides: &[M2lOverride]) -> Result<(), OverrideError> {
        let count = tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT;
        for (i, o) in overrides.iter().enumerate() {
            if o.level < 2 {
                return Err(OverrideError::Level(o.level));
            }
            if overrides[..i].iter().any(|p| p.level == o.level) {
                return Err(OverrideError::Repeated(o.level));
            }
            if let OverrideM2l::RcrClasses(classes) = &o.m2l
                && let Some(&class) = classes.iter().find(|&&c| c >= count)
            {
                return Err(OverrideError::Class { class, count });
            }
        }
        Ok(())
    }
}

/// Why [`HelmholtzOperator::new`] refused its inputs.
#[derive(Clone, Copy, Debug, Error, PartialEq)]
pub enum OperatorError {
    /// The densities are of another kind of k.
    #[error("the densities are for {densities:?} k, the wavenumber is {k:?}")]
    KindMismatch {
        /// The kind of the densities.
        densities: WavenumberKind,
        /// The kind of the wavenumber.
        k: WavenumberKind,
    },
    /// No degrees, so no levels.
    #[error("no levels")]
    NoLevels,
    /// A level's RCR tables would leave f64's range (Helmholtz CH2.3b;
    /// [`HelmholtzOperator::check_range`]).
    #[error("the RCR tables: {0}")]
    Range(#[from] RangeError),
}

/// A level's regime (proposal §3.6, "Regimes"; Helmholtz CH5.1a; [`HelmholtzOperator::regimes`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Regime {
    /// D, decaying: the level is pruned (proposal §5.5; Yukawa and complex k), no M2L, P2L or M2P.
    Decaying,
    /// L, low frequency: no class takes the diagonal form, or the form does not pay; a
    /// low-frequency M2L (Rotation, Dense, Classes, Batched, the exponential M2L) or RCR.
    Low,
    /// H, high frequency: the diagonal form on the classes it takes, RCR on the rest.
    High,
}

impl Regime {
    /// The regime's letter in proposal §3.6: `D`, `L` or `H`.
    pub fn letter(self) -> char {
        match self {
            Self::Decaying => 'D',
            Self::Low => 'L',
            Self::High => 'H',
        }
    }
}

/// The M2L of the Helmholtz operator's levels (module documentation, "M2L"; proposal §5.3).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HelmholtzM2l {
    /// RCR on every level (the operator's default before
    /// [`with_m2l`](HelmholtzOperator::with_m2l)): rotation, coaxial translation, rotation
    /// back.
    Rotation,
    /// One complex matrix per offset on the levels whose tables fit the dense budget, from
    /// the finest level up; RCR on the others.
    Dense,
    /// The 16 class matrices per level and the cube-group transforms, on the levels whose
    /// tables fit the dense budget, from the finest level up; RCR on the others.
    Classes,
    /// Dense's matrices in split planes, applied block by block by the column kernel, on the
    /// levels whose tables fit the dense budget, from the finest level up; RCR on the others.
    Batched,
    /// The exponential M2L by merge and shift (Helmholtz CH6.1d; opt-in) on the levels with
    /// a quadrature of the [`PlaneWavePrecision`] setting
    /// ([`with_plane_wave_precision`](HelmholtzOperator::with_plane_wave_precision)), RCR on
    /// the others. f64 only (CONVENTIONS §3.15, "Precision and range"): in f32 the factors,
    /// up to about 10³⁴ at iprec 3, are untested and the setting is not refused.
    PlaneWave,
    /// The rule per level (Helmholtz CH3.2d): the exponential M2L first (Helmholtz CH6.2h,
    /// decision D8; off with
    /// [`with_auto_plane_wave`](HelmholtzOperator::with_auto_plane_wave)), on the levels of
    /// degree at least [`auto_plane_wave_min_degree`] with a quadrature of the rule and Im κ_l
    /// below [`AUTO_PLANE_WAVE_MAX_IM_KAPPA`], in f64 only; then Batched, in
    /// [`auto_m2l_mul_add`]'s mode (fused on every vector ISA) unless one is named,
    /// on the levels of degree at most the crossover of the machine class
    /// ([`auto_batched_max_degree`]) whose tables fit the dense budget, from the finest level
    /// up; RCR on the others. The default of `HelmholtzFmmBuilder` and of this type.
    #[default]
    Auto,
}

/// The precision of each level's quadrature under [`HelmholtzM2l::PlaneWave`] (Helmholtz
/// CH6.1d; module documentation, "M2L").
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum PlaneWavePrecision {
    /// `tetraleaf_tables::helmholtz::plane_wave::merge::select`: on each level with a V list
    /// whose κ_l = k w_l lies in the quadrature's tables, the precision
    /// `precision_for_tolerance` gives the FMM's tolerance
    /// ([`HelmholtzOperator::with_plane_wave_tolerance`]), or without one the precision
    /// `precision_for_degree` gives the level's degree (measured in the FMM, Helmholtz
    /// CH6.1e), none elsewhere. Below a tolerance of 10⁻⁶ each level with a precision runs
    /// at the raised degree `plane_wave_degree` gives (Helmholtz CH6.1g; module
    /// documentation, "M2L"). On Yukawa with the degree rule's term each level reads the
    /// term's tolerance in place of the FMM's, and is raised where that lies below 10⁻⁶
    /// (Helmholtz CH2.1d2b; [`HelmholtzOperator::plane_wave_tolerance`]). A function of k, the
    /// level's width, its degree and the tolerance only (proposal §2, constraint 9).
    #[default]
    Rule,
    /// The precision of each level by index, `None` for RCR, for the measurements and the
    /// tests, at the levels' degrees as given (never raised). Entries for levels 0 and 1 (no V list) and beyond the tree are ignored, and
    /// levels beyond the list take none; a level whose κ_l lies outside the tables runs RCR
    /// whatever it names.
    PerLevel(Vec<Option<Precision>>),
}

/// Which operators of a level with waves run at the resolving degree p_w where
/// [`PlaneWavePrecision::Rule`] raises it below ε = 10⁻⁶ (Helmholtz CH6.1g, CH6.1h; module
/// documentation, "M2L"). In every form the level's stores (and so the ghost exchange) and
/// its M2L are at p_w, and so are the M2M from its children (it fills all p_w degrees from
/// the children's) and the L2L to them (it reads all p_w). The outputs of the forms differ;
/// each is deterministic and rank-invariant.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PlaneWaveRaise {
    /// The rule (the default): [`Self::M2l`] at
    /// 10⁻⁷ ≤ ε < 10⁻⁶ and [`Self::Leaves`] at 10⁻⁸ ≤ ε < 10⁻⁷, where `M2l` alone exceeds
    /// Rotation's error (measured at Helmholtz CH6.1h, tetraleaf-validate/results/helmholtz-ch6-1h.md), a
    /// function of ε only ([`resolved`](Self::resolved)).
    #[default]
    Rule,
    /// Every operator of the level at p_w (Helmholtz CH6.1g): also the M2M to its parent
    /// and the L2L from it, and its leaves' operators (P2M, L2P, P2L into and M2P from its
    /// boxes). Superseded by [`Self::Rule`] at CH6.1h and kept as the oracle of [`Self::Leaves`]
    /// and [`Self::M2l`] (their raised stores, M2L and leaf operators `Level`'s bit for bit;
    /// Helmholtz CHA.5b).
    Level,
    /// The leaves' operators at p_w, the M2M to the parent from the first p_l degrees and
    /// the L2L from the parent into them (Helmholtz CH6.1h).
    Leaves,
    /// The M2L alone at p_w (Helmholtz CH6.1h): the leaves' operators, the M2M to the parent
    /// and the L2L from it on the first p_l degrees. A leaf's multipole then has no degree
    /// above p_l, and its L2P reads none.
    M2l,
}

impl PlaneWaveRaise {
    /// The form that runs at a tolerance (the FMM's, or on Yukawa a level's: Helmholtz CH2.1d2b,
    /// [`HelmholtzOperator::plane_wave_tolerance`]): [`Self::Rule`]'s choice, [`Self::M2l`]
    /// for ε ≥ 10⁻⁷ (`RESOLVING_STEP_TOLERANCE`; also without a tolerance, where nothing is
    /// raised) and [`Self::Leaves`] below; a named form as named.
    pub fn resolved(self, tolerance: Option<f64>) -> Self {
        match self {
            Self::Rule => match tolerance {
                Some(epsilon) if epsilon < RESOLVING_STEP_TOLERANCE => Self::Leaves,
                _ => Self::M2l,
            },
            named => named,
        }
    }
}

/// The crossover degree of [`HelmholtzM2l::Auto`] (Helmholtz CH3.2d; the operator module
/// documentation, "M2L"): the largest p_l at which the rule runs the fused Batched M2L, for
/// the column kernel's ISA (the machine class) and the multipole's planes (1 for real k with
/// real charges, 2 otherwise). A function of these two alone, so every rank of one machine
/// class chooses alike (proposal §2, constraint 9). Set from the end-to-end crossover sweeps
/// of tetraleaf-validate/results/helmholtz-ch3-2d.md, one per machine class; the scalar kernel
/// from its cost per pair.
pub fn auto_batched_max_degree(machine: impl Into<Machine>, planes: usize) -> usize {
    MachineClass::of(machine).constants().batched_max_degree[usize::from(planes != 1)]
}

/// The smallest degree at which [`HelmholtzM2l::Auto`] with the exponential M2L
/// ([`HelmholtzOperator::with_auto_plane_wave`]; Helmholtz CH6.2h, D8) takes it, for the
/// column kernel's ISA and the multipole's planes: one above Batched's crossover
/// ([`auto_batched_max_degree`]), so the exponential M2L takes the levels Rotation ran,
/// except AVX-512 with two planes, 12, where it beats Batched on most levels of degree 13
/// to 15 (tetraleaf-validate/results/helmholtz-ch6-2b.md, §5; helmholtz-ch6-2h.md). A function
/// of these two alone, so every rank of one machine class chooses alike (proposal §2,
/// constraint 9).
pub fn auto_plane_wave_min_degree(machine: impl Into<Machine>, planes: usize) -> usize {
    let machine = machine.into();
    MachineClass::of(machine).constants().plane_wave_min_degree[usize::from(planes != 1)]
        .unwrap_or_else(|| auto_batched_max_degree(machine, planes) + 1)
}

// Minimum resolving degree where the per-class iprec 3 wave fit applies
// (`MachineConstants::iprec3_plane_wave_unit`, `helmholtz-ch4-7d.md`).
const IPREC3_WAVE_MIN_DEGREE: usize = 41;

/// Reduce the fitted quadratic separately from the ordinary `[a, b]` unit.
/// Otherwise a mixed communicator could add a fallback cubic term to a
/// fit that already accounts for the full cost of waves.
pub(super) fn iprec3_unit(machine: Machine, named: Option<DiagonalCosts>) -> [f64; 3] {
    if let Some(costs) = named {
        return [0.0, costs.plane_wave[0], costs.plane_wave[1]];
    }
    if machine.backend == crate::fmm::Backend::Host
        && let Some(fit) = MachineClass::of(machine).constants().iprec3_plane_wave_unit
    {
        return [fit, 0.0, 0.0];
    }
    let [a, b] = diagonal_costs(machine).plane_wave;
    [0.0, a, b]
}

fn wave_costs(
    mut costs: DiagonalCosts,
    [fit, a, b]: [f64; 3],
    p_w: usize,
    precision: Option<Precision>,
) -> DiagonalCosts {
    if p_w >= IPREC3_WAVE_MIN_DEGREE && precision == Some(Precision::Iprec3) {
        costs.plane_wave = if fit > 0.0
            && DiagonalCosts::unit([fit, 0.0], p_w) > DiagonalCosts::unit([a, b], p_w)
        {
            [fit, 0.0]
        } else {
            [a, b]
        };
    }
    costs
}

/// Yukawa's crossover degree of [`HelmholtzM2l::Auto`] (Helmholtz CH2.1d3a; the operator module
/// documentation, "Yukawa"): the largest p_l at which the rule runs the fused Batched M2L on
/// Yukawa, for the column kernel's ISA. Yukawa's tables take one plane in and one out whatever
/// the charges (one call L += A M per offset, half the one-plane class's arithmetic), and RCR runs
/// on real rotations, so its costs are a class of their own beside [`auto_batched_max_degree`]'s.
/// A function of the ISA alone (proposal §2, constraint 9). Set from the pair and level
/// measurements of tetraleaf-validate/results/helmholtz-ch2-1d3a.md: per pair Batched wins to
/// p ≈ 18 on AVX-512 and p ≈ 13 on NEON, but at full threads it loses most levels above 14
/// (x86) and 12 (NEON), so the crossover sits where the full-thread levels still win; on one
/// thread that leaves some levels' gains to Rotation, the price of a rule that reads no thread
/// count.
pub fn auto_yukawa_batched_max_degree(machine: impl Into<Machine>) -> usize {
    MachineClass::of(machine)
        .constants()
        .yukawa_batched_max_degree
}

/// The bound on Im κ_l, κ_l = k w_l the level's wavenumber in box widths, below which
/// [`HelmholtzM2l::Auto`] with the exponential M2L takes it (Helmholtz CH6.2h): 5π, the
/// domains whose default counts tetraleaf-exec's `tests/helmholtz/plane_wave_reach.rs` guards.
/// From 5π the field across a V offset is below about 2·10⁻¹⁴ of the near field and both
/// counts' chains err 10⁻⁹–10⁻⁵ absolute (tetraleaf-validate/results/helmholtz-ch6-2g.md, §3);
/// such levels run Batched or RCR.
pub const AUTO_PLANE_WAVE_MAX_IM_KAPPA: f64 = 5.0 * std::f64::consts::PI;

/// F of [`WaveFloor::Below`], the default (Helmholtz CH2.3j): on Yukawa at ε below
/// [`AUTO_WAVE_FLOOR_MAX_TOLERANCE`], [`HelmholtzM2l::Auto`] takes no waves on a level whose ε_l
/// lies below ε / F. The term's tightening ε_l / ε (a property of the tree and the level, not of
/// ε) puts the one level whose waves' floor reached the output at 4.5·10⁻⁴ (level 7 of W1 at 10⁵
/// with 2 points per leaf, κD = 1000) and every other wave level of the measured trees at
/// 9.4·10⁻⁴ or above (CH2.3i's sparse W1 trees at κD 30–1000, W1 and W3 at the default and 16
/// points per leaf, W4). The threshold 1 / F = 6.7·10⁻⁴ lies between these cases
/// (Helmholtz CH2.3j, `tetraleaf-validate/results/helmholtz-ch2-3j.md`).
pub const AUTO_WAVE_FLOOR_FACTOR: f64 = 1500.0;

/// The FMM tolerance below which [`WaveFloor::Below`] reads the levels (Helmholtz CH2.3j): twice
/// `RESOLVING_MIN_TOLERANCE`. At their floor Yukawa's waves deliver about 1.3·10⁻⁸ of the field
/// whatever the level's degree (∇φ 1.26·10⁻⁸ at the samples on W1 at 10⁵ with 2 points per
/// leaf, κD = 1000, the worst of CH2.3i's set), within 0.63 ε from here up.
pub const AUTO_WAVE_FLOOR_MAX_TOLERANCE: f64 = 2.0 * RESOLVING_MIN_TOLERANCE;

/// What [`HelmholtzM2l::Auto`] runs on a Yukawa level whose tolerance ε_l (the degree rule's
/// term's) lies far below the FMM's ε near the exponential M2L's floor (Helmholtz CH2.3j). The
/// waves take their precision at min(ε, `RESOLVING_MIN_TOLERANCE`) = 10⁻⁸ or above
/// (`HelmholtzOperator::plane_wave_tolerance`), so a level's waves deliver their floor, about
/// 10⁻⁸ of the field, whatever its degree; on a level that carries most of the field (ε_l ≪ ε)
/// that floor reaches the output where ε lies near it (W1 at 10⁵ with 2 points per leaf, κD =
/// 1000, ε = 10⁻⁸: ∇φ 1.26 ε). A function of k, the level and ε alone (proposal §2, constraint
/// 9). Real k (ε_l = ε) and complex k never change: on complex k RCR at the level's degree meets
/// the samples but not every point (W1@2 at kD = 30 + 1000i, ε = 10⁻⁸: 4.1 ε over every point and
/// a worst box of 444 ε, against the waves' 2.75 ε and 53 ε), so its waves keep their floor (a
/// limit of the defaults, CH2.3j's report). Under [`HelmholtzM2l::PlaneWave`] the waves run as
/// named.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum WaveFloor {
    /// The waves at their floor, as before Helmholtz CH2.3j (the records' runs).
    Kept,
    /// The default, with F = [`AUTO_WAVE_FLOOR_FACTOR`]: on Yukawa at ε <
    /// [`AUTO_WAVE_FLOOR_MAX_TOLERANCE`] a level whose ε_l lies below ε / F takes no waves, and
    /// Auto runs Batched or Rotation there at the level's own degree. F ≥ 1.
    Below(f64),
}

impl Default for WaveFloor {
    fn default() -> Self {
        Self::Below(AUTO_WAVE_FLOOR_FACTOR)
    }
}

impl WaveFloor {
    /// Whether a Yukawa level of tolerance `level_tolerance` (its ε_l before the waves' floor) in
    /// an FMM at tolerance `epsilon` leaves its waves out under this setting.
    pub fn below_range(self, epsilon: f64, level_tolerance: f64) -> bool {
        match self {
            Self::Kept => false,
            Self::Below(factor) => {
                epsilon < AUTO_WAVE_FLOOR_MAX_TOLERANCE && level_tolerance * factor < epsilon
            }
        }
    }
}

/// A level's matrix M2L tables, as the device operator reads them (Helmholtz CH7.1c;
/// [`HelmholtzOperator`]'s `matrix_device_level`).
#[cfg(feature = "gpu")]
#[derive(Clone, Copy, Debug)]
pub(in crate::helmholtz) enum MatrixTables<'a, T: SimdScalar> {
    /// Batched's split planes: per offset A_r then A_i, each n × n column-major (Yukawa's one n × n).
    Batched(&'a BatchedM2l<T>),
    /// Dense's matrices: per offset [A_r; A_i], 2n × n column-major (Yukawa's one n × n).
    Dense(&'a DenseM2l<T>),
}

/// The settings that choose the levels whose M2L is the exponential one ([`wave_levels`]):
/// those of [`HelmholtzOperator`] and `HelmholtzFmmBuilder` alike, the builder's agreed over
/// the ranks (Helmholtz CHA.11).
#[derive(Clone, Copy, Debug)]
pub(crate) struct WaveSettings<'a> {
    /// The M2L setting ([`HelmholtzOperator::with_m2l`]).
    pub(crate) m2l: HelmholtzM2l,
    /// The precisions under [`HelmholtzM2l::PlaneWave`]
    /// ([`HelmholtzOperator::with_plane_wave_precision`]).
    pub(crate) precision: &'a PlaneWavePrecision,
    /// Whether [`HelmholtzM2l::Auto`] may take the exponential M2L
    /// ([`HelmholtzOperator::with_auto_plane_wave`]).
    pub(crate) auto_plane_wave: bool,
    /// The smallest degree at which [`HelmholtzM2l::Auto`] takes it
    /// ([`HelmholtzOperator::plane_wave_min_degree`]).
    pub(crate) min_degree: usize,
    /// The FMM's tolerance and its levels' ε_l, if it has a tolerance
    /// ([`HelmholtzOperator::with_level_tolerances`]; Helmholtz CHA.7f): on Yukawa and complex k
    /// with the degree rule's term each level's waves take [`wave_tolerance`]'s tolerance in place
    /// of ε (Helmholtz CH2.1d2b, CH5.1b).
    pub(crate) tolerances: Option<&'a LevelTolerances>,
    /// What [`HelmholtzM2l::Auto`] runs on a Yukawa level near the waves' floor
    /// ([`HelmholtzOperator::with_wave_floor`]; Helmholtz CH2.3j).
    pub(crate) floor: WaveFloor,
}

impl WaveSettings<'_> {
    /// The FMM's tolerance ε, if it has one.
    pub(crate) fn tolerance(&self) -> Option<f64> {
        self.tolerances.map(LevelTolerances::epsilon)
    }

    /// The tolerance the waves of `level` are chosen for ([`wave_tolerance`]).
    pub(crate) fn level_tolerance(&self, level: usize) -> Option<f64> {
        wave_tolerance(self.tolerances, level)
    }

    /// Whether Auto leaves `level`'s waves out on Yukawa ([`WaveFloor`]); never without a
    /// tolerance.
    fn below_range(&self, level: usize) -> bool {
        match (self.tolerance(), term_tolerance(self.tolerances, level)) {
            (Some(epsilon), Some(level_tolerance)) => {
                self.floor.below_range(epsilon, level_tolerance)
            }
            _ => false,
        }
    }
}

/// The tolerance the exponential M2L of `level` is chosen for (Helmholtz CH2.1d2b; module
/// documentation, "Yukawa"): the level's ε_l ([`term_tolerance`], the degree rule's
/// `DegreeRule::level_tolerance`, handed in with the FMM's tolerance ε; Helmholtz CHA.7f) kept at
/// min(ε, `RESOLVING_MIN_TOLERANCE`) or above, so within the quadratures' range wherever ε is;
/// `None` without a tolerance (named degrees). On Yukawa with the degree rule's Yukawa term ε_l is
/// the term's ε min(1, e^{c₂ κ a} / max(1, c κ a₀)) at the level's κ a and the domain's κ a₀; on
/// complex k with its complex-k term ([`ComplexTerm`], `ComplexDegrees::Scaled`; Helmholtz CH5.1b)
/// the term's at Im(k) a, Im(k) a₀ and |k| a₀ (its field-norm part, Helmholtz CH5.4a): the waves'
/// error, like the truncation's, is measured against the damped field; ε itself for real k and
/// without a term. A function of k, the level and ε alone (proposal §2, constraint 9): the
/// precision, the resolving degree and the raise form of the level read it.
pub(crate) fn wave_tolerance(tolerances: Option<&LevelTolerances>, level: usize) -> Option<f64> {
    let floor = tolerances?.epsilon().min(RESOLVING_MIN_TOLERANCE);
    term_tolerance(tolerances, level).map(|e| e.max(floor))
}

/// [`wave_tolerance`] before its floor: the degree rule's term's ε_l of `level` itself (the
/// tolerance the level's degree meets; Helmholtz CHA.7f: handed in, not derived here), ε for real
/// k and without a term, `None` without a tolerance. The diagonal form's classes read it under
/// `DiagonalTolerance::Level` (Helmholtz CH5.4b1): the bound has no quadrature's range to keep
/// within, and a smaller ε_l only moves classes to RCR.
pub(crate) fn term_tolerance(tolerances: Option<&LevelTolerances>, level: usize) -> Option<f64> {
    tolerances.map(|t| t.level(level))
}

/// `merge::select`'s precisions, each level's from its [`wave_tolerance`] (Helmholtz
/// CH2.1d2b): `select` with the FMM's tolerance on real and complex k, a tighter precision on
/// Yukawa's levels whose term tightens it.
fn rule_precisions(
    settings: &WaveSettings<'_>,
    k_root: Complex<f64>,
    base: &[usize],
) -> Vec<Option<Precision>> {
    select(k_root, base, settings.tolerance())
        .into_iter()
        .enumerate()
        .map(|(l, precision)| {
            let precision = precision?;
            // `select` gives one only where ε ≥ 10⁻⁸, so the level's tolerance has one too.
            Some(
                settings
                    .level_tolerance(l)
                    .and_then(precision_for_tolerance)
                    .unwrap_or(precision),
            )
        })
        .collect()
}

/// κ_l = 2 k̂_l, the box-width wavenumber of level `l` that the exponential M2L's quadratures
/// are keyed by, from k̂₀ (`Kernel::wave_counts`).
fn level_kappa(k_root: Complex<f64>, level: usize) -> Complex<f64> {
    k_root * (0.5f64).powi(level as i32) * 2.0
}

/// Level `level`'s quadrature at `precision`, as the operator counts it for Yukawa's cost model
/// (Helmholtz CH2.1d3b), for the builder's V rule before the operator exists (Helmholtz
/// CH2.1d3c2; its waves per direction `Quadrature::wave_count`), and handed to the operator
/// ([`HelmholtzOperator::with_counted_quadratures`]) so that its build counts it no more
/// (Helmholtz CH4.7b2c).
///
/// # Panics
///
/// If κ_l lies outside the quadratures' tables: `wave_levels` gives a precision only inside.
pub(crate) fn level_quadrature(
    k_root: Complex<f64>,
    level: usize,
    precision: Precision,
) -> Quadrature {
    Quadrature::new(level_kappa(k_root, level), precision)
        .expect("a level with a precision has a quadrature")
}

/// The levels whose M2L is the exponential one, each with its quadrature's precision (`None`
/// on the others), or `None` where the setting runs no exponential M2L on any level (Helmholtz
/// CHA.11): under [`HelmholtzM2l::PlaneWave`] the rule's (`merge::select` of k̂_0 = k r_0, the
/// degrees `base` the levels were given and the tolerance) or the named precisions on the
/// levels from 2 whose κ_l = 2 k̂_0 / 2^l lies in the tables (`domain_of`; the tables build
/// none elsewhere); under [`HelmholtzM2l::Auto`] with waves, in f64 only, the rule's on the
/// levels of degree at least the smallest with Im κ_l < [`AUTO_PLANE_WAVE_MAX_IM_KAPPA`]
/// (Helmholtz CH6.2h, D8), and on Yukawa every level of the rule's, the candidates of its cost
/// model (Helmholtz CH2.1d3b). A function of the settings and the degrees alone:
/// `HelmholtzFmmBuilder` reads these levels before the plan for the V rule (Helmholtz
/// CH4.0d2), and the operator builds their tables, less, under [`HelmholtzDiagonal::Auto`],
/// those the diagonal form's time rule takes after the plan (Helmholtz CH4.3b1), and on
/// Yukawa those its cost model gives to Batched or Rotation after the plan: the operator's
/// levels with waves are these or fewer, never more. The V rule's grouping per
/// (parent, source) converts exact pairs under every M2L, so a level the form takes keeps
/// an exact plan.
pub(crate) fn wave_levels<T>(
    settings: &WaveSettings<'_>,
    k_root: Complex<f64>,
    base: &[usize],
) -> Option<Vec<Option<Precision>>> {
    // Yukawa (Re k = 0) under Auto: every level the rule gives a quadrature is a candidate, at
    // every degree and Im κ_l in the tables (Helmholtz CH2.1d3b): the operator keeps a
    // candidate's waves after the plan where its cost model puts them below the level's
    // Batched or Rotation (`yukawa_wave_choice`; module documentation, "Yukawa").
    let yukawa = k_root.re == 0.0;
    // `HelmholtzTables`' k̂_l, doubled, as `PlaneWaveM2l` forms it.
    let kappa = |l: usize| k_root * (0.5f64).powi(l as i32) * 2.0;
    match settings.m2l {
        HelmholtzM2l::PlaneWave => Some(match settings.precision {
            PlaneWavePrecision::Rule => rule_precisions(settings, k_root, base),
            PlaneWavePrecision::PerLevel(named) => (0..base.len())
                .map(|l| {
                    named
                        .get(l)
                        .copied()
                        .flatten()
                        .filter(|_| l >= 2 && domain_of(kappa(l)).is_some())
                })
                .collect(),
        }),
        m2l if auto_takes_plane_waves::<T>(m2l, settings.auto_plane_wave) => Some(
            rule_precisions(settings, k_root, base)
                .into_iter()
                .enumerate()
                .map(|(l, precision)| {
                    precision.filter(|_| {
                        (yukawa
                            || (base[l] >= settings.min_degree
                                && kappa(l).im < AUTO_PLANE_WAVE_MAX_IM_KAPPA))
                            && !(yukawa && settings.below_range(l))
                    })
                })
                .collect(),
        ),
        _ => None,
    }
}

/// Whether the setting is [`HelmholtzM2l::Auto`] with the exponential M2L, which runs in f64
/// only (CONVENTIONS §3.15, "Precision and range").
fn auto_takes_plane_waves<T>(m2l: HelmholtzM2l, auto_plane_wave: bool) -> bool {
    m2l == HelmholtzM2l::Auto
        && auto_plane_wave
        && std::mem::size_of::<T>() == std::mem::size_of::<f64>()
}

/// The column kernel's mode of [`HelmholtzM2l::Auto`] on `isa` unless one is named
/// (Helmholtz CH3.2d): [`MulAdd::Fused`], where each step is one hardware fma, but
/// [`MulAdd::Separate`] for the scalar kernel in a build whose target has no fma
/// instruction (x86_64 without the `fma` target feature), where `mul_add` is a library
/// call, many times Rotation's cost per pair (measured at Helmholtz CH3.2d,
/// tetraleaf-validate/results/helmholtz-ch3-2d.md, §3). A function of the ISA and the build only,
/// so every rank of one machine class and build chooses alike.
pub fn auto_m2l_mul_add(isa: Isa) -> MulAdd {
    let hardware_fma = cfg!(any(target_arch = "aarch64", target_feature = "fma"));
    match isa {
        Isa::Scalar if !hardware_fma => MulAdd::Separate,
        _ => MulAdd::Fused,
    }
}

/// The V list of one level over the whole tree (Helmholtz CH4.0): its pairs and its boxes,
/// each counted once over the ranks, by the rank that computes the box (`Plan::computes`,
/// the replicated top included). Integers summed over the ranks, so the same on every rank
/// and at every rank count; `HelmholtzFmmBuilder` counts them from its plan
/// ([`with_level_shapes`](HelmholtzOperator::with_level_shapes)).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LevelShape {
    /// The V pairs whose target is a box of the level.
    pub pairs: u64,
    /// The boxes of the level.
    pub targets: u64,
}

impl LevelShape {
    /// m̂, the estimate of the columns per table read of Batched's level call on this level
    /// at one rank (the operator module documentation, "M2L"): the pairs over the (block,
    /// offset) visits of ⌈targets / 64⌉ blocks of [`M2L_BLOCK_TARGETS`] consecutive boxes,
    /// each block of b̄ boxes (the mean) meeting 316 (1 − (1 − L̄/316)^b̄) distinct offsets of
    /// the 316, L̄ = pairs / targets the mean V row. 0 without pairs. A function of the two
    /// counts alone, so every rank computes the same value.
    pub fn batched_columns(&self) -> f64 {
        if self.pairs == 0 || self.targets == 0 {
            return 0.0;
        }
        let (pairs, targets) = (self.pairs as f64, self.targets as f64);
        let blocks = self.targets.div_ceil(M2L_BLOCK_TARGETS as u64) as f64;
        let per_block = targets / blocks;
        let offsets = NOFFSETS as f64;
        let row = (pairs / targets).min(offsets);
        let visited = offsets * (1.0 - (1.0 - row / offsets).powf(per_block));
        pairs / (blocks * visited)
    }

    /// Whether [`HelmholtzM2l::Auto`]'s term gives this level Batched at m* = `min_columns`
    /// (the operator module documentation, "M2L"): the level holds at least
    /// [`AUTO_BATCHED_MIN_TARGETS`] boxes (more than one block of [`M2L_BLOCK_TARGETS`]) and
    /// [`batched_columns`](Self::batched_columns) is at least m*. A function of the two counts
    /// and m* alone, so every rank decides alike (proposal §2, constraint 9).
    pub fn batched_term(&self, min_columns: f64) -> bool {
        self.targets >= AUTO_BATCHED_MIN_TARGETS && self.batched_columns() >= min_columns
    }
}

/// The fewest boxes of a level to which [`HelmholtzM2l::Auto`]'s term gives Batched, 65: more
/// than one block of [`M2L_BLOCK_TARGETS`] (Helmholtz CH4.0m,
/// tetraleaf-validate/results/helmholtz-ch4-0m.md). A level of one block (level 2 of a full tree
/// holds 64 boxes) runs Batched's level call on at most [`M2L_BLOCK_TARGETS`] /
/// [`M2L_MIN_BLOCK_TARGETS`] = 8 narrowed blocks, each reading its tables for a fraction of
/// [`LevelShape::batched_columns`]' columns. Rotation can use every thread
/// (`tetraleaf-validate/results/helmholtz-group-f.md` §1). To keep the choice independent
/// of thread count (proposal §2, constraint 9), the rule excludes Batched on these levels
/// even at one thread, where a single full block may be faster.
pub const AUTO_BATCHED_MIN_TARGETS: u64 = M2L_BLOCK_TARGETS as u64 + 1;

/// m*, the fewest columns per table read at which [`HelmholtzM2l::Auto`] runs Batched on a
/// level of degree p (Helmholtz CH4.0), for the column kernel's ISA and the multipole's
/// planes (tetraleaf-validate/results/helmholtz-ch4-0.md, §1–§2): the column count c at which the
/// fused Batched M2L per pair reaches the class's margin over Rotation's speed in
/// `helmholtz_m2l`, from a fit of Batched's cost as a/c + b per degree, the margin the
/// level call needs over the pair (1.45 on AVX-512 and AVX2 with two planes, 1.2 with one,
/// 1.15 on NEON, from the FMM's per-level times at one thread); never falling as p grows;
/// 64 (a full block's columns, which no level reaches) from p = 16 and where Batched never
/// reaches the margin. NEON's is the larger of the two NEON machines measured (at p = 11 with
/// one plane the one whose pairs are monotone in c); the scalar kernel (the reference path)
/// takes NEON's, unmeasured. Auto runs Batched on a level only where
/// [`LevelShape::batched_columns`] is at least this on a level of at least
/// [`AUTO_BATCHED_MIN_TARGETS`] boxes ([`LevelShape::batched_term`]) and p_l at most its crossover
/// ([`auto_batched_max_degree`] or the degree named), a condition of its own. A function of
/// the machine class and p alone (proposal §2, constraint 9).
pub fn auto_batched_min_columns(machine: impl Into<Machine>, planes: usize, p: usize) -> f64 {
    MachineClass::of(machine).constants().batched_min_columns[usize::from(planes != 1)]
        .get(p)
        .copied()
        .unwrap_or(M2L_BLOCK_TARGETS as f64)
}

/// Yukawa's m*, the fewest columns per table read at which [`HelmholtzM2l::Auto`] runs Batched
/// on a Yukawa level of degree p (Helmholtz CH2.1d3a), for the column kernel's ISA: the pair fit
/// a/c + b of CH4.0's method on Yukawa's one-plane tables (`helmholtz_m2l --k 0+1`, 1 to 64
/// columns), m* = a/(1/μ − b) at μ = 1.2 on x86 (CH4.0's one-plane x86 margin) and μ = 1.45 on
/// NEON (above CH4.0's 1.15: at 72 threads the few-box levels of p 9–10 lose where 1.15 takes
/// them), rounded up to 0.1; never falling as p grows; 64 beyond the table, whose last entry is
/// [`auto_yukawa_batched_max_degree`]'s. A function of the
/// machine class and p alone (proposal §2, constraint 9). Set from
/// tetraleaf-validate/results/helmholtz-ch2-1d3a.md.
pub fn auto_yukawa_batched_min_columns(machine: impl Into<Machine>, p: usize) -> f64 {
    MachineClass::of(machine)
        .constants()
        .yukawa_batched_min_columns
        .get(p)
        .copied()
        .unwrap_or(M2L_BLOCK_TARGETS as f64)
}

/// The narrowest block of Batched's level call under the split of
/// [`batched_block_targets`] (Helmholtz CH4.0).
pub const M2L_MIN_BLOCK_TARGETS: usize = 8;

/// The width of Batched's blocks on a level of `rows` boxes run on `threads` threads
/// (Helmholtz CH4.0): [`M2L_BLOCK_TARGETS`] on one thread; on more, ⌈rows / threads⌉ within
/// [`M2L_MIN_BLOCK_TARGETS`] to [`M2L_BLOCK_TARGETS`], so that a level of fewer than
/// `threads` full blocks still gives each thread a block. An execution split: the level call
/// is the pair chain bit for bit at every width (the operator module documentation, "M2L";
/// proposal §2, constraint 9 as amended at H6.G).
pub fn batched_block_targets(rows: usize, threads: usize) -> usize {
    if threads <= 1 {
        return M2L_BLOCK_TARGETS;
    }
    rows.div_ceil(threads)
        .clamp(M2L_MIN_BLOCK_TARGETS, M2L_BLOCK_TARGETS)
}

/// How Batched's level call splits a level of few blocks over the pool (Helmholtz CH4.0f;
/// module documentation, "M2L"). The output is the same bit for bit under every setting. `Off`
/// is the default. The other settings allow comparisons of row slicing
/// (`tetraleaf-validate/results/helmholtz-group-f.md`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum BatchedRows {
    /// Blocks of [`M2L_BLOCK_TARGETS`] cut into [`batched_row_slices`] row slices where a
    /// level has fewer such blocks than the pool has threads; elsewhere CH4.0's blocks
    /// ([`batched_block_targets`]).
    Auto,
    /// CH4.0's blocks on every level: narrower blocks, no row slices.
    #[default]
    Off,
    /// Every Batched level call cut into this many row slices (at most one per row, at least
    /// one), also serially, with the blocks' width as under `Off`: for the tests.
    Slices(usize),
}

/// The rows of a group of Batched's row slices (Helmholtz CH4.0f): a slice holds whole groups
/// but the last, which takes the rest. 32, the rows of the widest row block of the column
/// kernel (AVX-512 in f64, 4 vectors of 8; 64 in f32), so that a slice keeps whole blocks.
pub const M2L_ROW_GROUP: usize = 32;

/// The row slices of a Batched level call of `boxes` targets on `threads` threads with
/// matrices of order n under [`BatchedRows::Auto`] (Helmholtz CH4.0f): with B = ⌈boxes /
/// [`M2L_BLOCK_TARGETS`]⌉ blocks, 1 (no split) on one thread or where B ≥ threads, else
/// ⌈threads / B⌉ within 1 to ⌊n / [`M2L_ROW_GROUP`]⌋, so that each thread gets a task and each
/// slice whole groups. An execution split: no bit depends on it (constraint 9).
pub fn batched_row_slices(boxes: usize, threads: usize, n: usize) -> usize {
    let blocks = boxes.div_ceil(M2L_BLOCK_TARGETS).max(1);
    if threads <= 1 || blocks >= threads {
        return 1;
    }
    threads.div_ceil(blocks).min(n / M2L_ROW_GROUP).max(1)
}

/// The cuts of `slices` row slices of n rows (Helmholtz CH4.0f): from 0 to n, ascending, at
/// multiples of [`M2L_ROW_GROUP`] where n holds a group per slice (the groups shared as
/// evenly as their count allows), else at every ⌈n / slices⌉ rows.
pub fn batched_row_cuts(n: usize, slices: usize) -> Vec<usize> {
    let slices = slices.clamp(1, n.max(1));
    let groups = n / M2L_ROW_GROUP;
    let mut cuts: Vec<usize> = if groups >= slices {
        (0..slices)
            .map(|s| s * groups / slices * M2L_ROW_GROUP)
            .collect()
    } else {
        let step = n.div_ceil(slices);
        (0..slices).map(|s| (s * step).min(n)).collect()
    };
    cuts.push(n);
    cuts.dedup();
    cuts
}

/// The default byte budget of the dense or class M2L tables of one rank, 1 GiB.
pub const DEFAULT_DENSE_BUDGET: usize = 1 << 30;

/// The wall time of building the operator's tables, by part, summed over its construction
/// and every later choice of its M2L ([`HelmholtzOperator::table_timings`]; Helmholtz
/// CH4.0h). This rank's, on the calling thread's clock.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TableTimings {
    /// The RCR tables (`HelmholtzTables`): the translations' and M2L's coaxial tables and
    /// the y-blocks, every time they are built.
    pub rcr: Duration,
    /// The matrices of Dense, Classes and Batched (their own f64 RCR tables included).
    pub matrices: Duration,
    /// The exponential M2L's tables (`PlaneWaveM2l`).
    pub plane_waves: Duration,
    /// The diagonal form's transfer functions and conversions (`DiagonalM2l`, `Conversions`;
    /// Helmholtz CH4.2b1).
    pub diagonal: Duration,
    /// The scratch sets of every thread, sized for the tables.
    pub scratch: Duration,
}

impl TableTimings {
    /// The sum of the parts.
    pub fn total(&self) -> Duration {
        self.rcr + self.matrices + self.plane_waves + self.diagonal + self.scratch
    }
}

/// The levels the form choice on the build weighs (Helmholtz CH4.7b2b; `FormChoice`'s variants).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FormsWeighed {
    /// Every level whose form the build model prices (`FormChoice::Build`).
    All,
    /// The same, a level moved only where the evaluation alone keeps the form
    /// (`FormChoice::BuildDecided`).
    Decided,
    /// Batched's levels alone (`FormChoice::Matrices`).
    Matrices,
}

/// One level's modelled tables' build before the tables, in seconds at one thread
/// ([`HelmholtzOperator::planned_builds`]; Helmholtz CH4.7b2b, the one planned build model of the
/// form choice and the pool's work cap).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct PlannedBuild {
    /// The waves' quadrature (0 on the other levels).
    pub(crate) quadrature: f64,
    /// The planned form's tables: the waves' without their quadrature, Batched's matrices (Dense's
    /// and Classes' priced as Batched's), the diagonal form's at its classes; 0 on an RCR level.
    pub(crate) form: f64,
    /// RCR's M2L tables, on the levels from 2 that run RCR or the diagonal form.
    pub(crate) rcr_m2l: f64,
    /// Whether the form choice weighs the level: the waves, Batched, or the diagonal form.
    pub(crate) weighed: bool,
}

impl PlannedBuild {
    /// Every table the level builds.
    pub(crate) fn total(&self) -> f64 {
        self.quadrature + self.form + self.rcr_m2l
    }
}

/// One level the form choice on the build weighed (Helmholtz CH4.7b2a;
/// [`HelmholtzOperator::form_choices`]): the planned form, its cost and RCR's in seconds (λ × the build
/// plus n × the evaluation), and whether the level moved to RCR. A measurement report.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LevelFormChoice {
    /// The level.
    pub level: usize,
    /// The form the rules give it (the cost model's [`LevelM2l`]).
    pub form: LevelM2l,
    /// The form's modelled cost, seconds.
    pub form_cost: f64,
    /// RCR's modelled cost, seconds.
    pub rcr_cost: f64,
    /// Whether the level runs RCR.
    pub to_rcr: bool,
}

/// The modelled build of an operator's tables per level (Helmholtz CH4.7b1b;
/// [`HelmholtzOperator::modelled_table_builds`]), seconds of [`TableBuildCosts`], 0 on a level
/// without the family's tables. A measurement report.
#[doc(hidden)]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ModelledTableBuilds {
    /// The exponential M2L's tables, their quadrature included (as
    /// [`plane_wave_table_build`](HelmholtzOperator::plane_wave_table_build) times them).
    pub plane_waves: Vec<f64>,
    /// Of [`plane_waves`](Self::plane_waves), the quadrature.
    pub quadrature: Vec<f64>,
    /// Batched's matrices (Dense's and Classes' are not modelled: 0).
    pub matrices: Vec<f64>,
    /// The diagonal form's transfer functions and conversions.
    pub diagonal: Vec<f64>,
}

/// The Helmholtz-family operator (module documentation).
///
/// Its state `S` says whether its tables are built (Helmholtz CHA.5e):
/// [`HelmholtzOperator::unbuilt`] gives `HelmholtzOperator<T, Unbuilt>`, whose setters record
/// their settings and build nothing, and [`build_tables`](HelmholtzOperator::build_tables)
/// consumes it and returns the built `HelmholtzOperator<T>` (`S` = [`Built`], the default).
/// Only a built operator runs level calls:
///
/// ```
/// use tetraleaf_exec::geometry::Domain;
/// use tetraleaf_exec::helmholtz::{
///     ChargeKind, Densities, HelmholtzOperator, Unbuilt, Wavenumber,
/// };
/// use tetraleaf_octree::PhysicalBox;
/// use tetraleaf_plan::operator::FmmOperator;
///
/// fn runs_level_calls(_: &impl FmmOperator) {}
///
/// let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
/// let k = Wavenumber::new(4.0, 0.0).unwrap();
/// let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
/// let unbuilt: HelmholtzOperator<f64, Unbuilt> =
///     HelmholtzOperator::unbuilt(k, densities, &domain, &[0, 0, 6], false, 8, 0).unwrap();
/// let built: HelmholtzOperator<f64> = unbuilt.build_tables();
/// runs_level_calls(&built);
///
/// // Built at once: the same type.
/// let k = Wavenumber::new(4.0, 0.5).unwrap();
/// let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
/// let built = HelmholtzOperator::<f64>::new(k, densities, &domain, &[0, 0, 6, 5], false, 8);
/// runs_level_calls(&built.unwrap());
/// ```
///
/// The two that follow do not compile (stable rustdoc does not check their error codes, so each
/// differs from the example above by its one call alone). An unbuilt operator runs no level call:
///
/// ```compile_fail,E0277
/// use tetraleaf_exec::geometry::Domain;
/// use tetraleaf_exec::helmholtz::{ChargeKind, Densities, HelmholtzOperator, Wavenumber};
/// use tetraleaf_octree::PhysicalBox;
/// use tetraleaf_plan::operator::FmmOperator;
///
/// fn runs_level_calls(_: &impl FmmOperator) {}
///
/// let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
/// let k = Wavenumber::new(4.0, 0.0).unwrap();
/// let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
/// let unbuilt =
///     HelmholtzOperator::<f64>::unbuilt(k, densities, &domain, &[0, 0, 6], false, 8, 0).unwrap();
/// runs_level_calls(&unbuilt);
/// ```
///
/// A built operator's tables are built once: it has no `build_tables` (its setters build again
/// what their settings change).
///
/// ```compile_fail,E0599
/// use tetraleaf_exec::geometry::Domain;
/// use tetraleaf_exec::helmholtz::{ChargeKind, Densities, HelmholtzOperator, Wavenumber};
/// use tetraleaf_octree::PhysicalBox;
///
/// let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
/// let k = Wavenumber::new(4.0, 0.5).unwrap();
/// let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
/// let built = HelmholtzOperator::<f64>::new(k, densities, &domain, &[0, 0, 6, 5], false, 8);
/// let _ = built.unwrap().build_tables();
/// ```
pub struct HelmholtzOperator<T: SimdScalar, S: TableState = Built> {
    kernel: Kernel<T>,
    execution: Execution<Scratch<T>>,
    /// Under [`HelmholtzM2l::PlaneWave`], the level call's waves of one frame of a chunk's
    /// sources, up and down, and their positions.
    plane_buffer: PlaneBuffer<T>,
    /// The Rotation M2L's buffer of contributions by pairs (Helmholtz CH4.0i).
    rcr_buffer: RcrBuffer<T>,
    /// The diagonal M2L's source signatures and slots (Helmholtz CH4.2b1).
    diagonal_buffer: DiagonalBuffer<T>,
    /// The diagonal M2L's source signatures once per node, where the FMM formed them so
    /// (Helmholtz CH8.0c2a, [`with_node_signatures`](Self::with_node_signatures)); its level calls
    /// then read them rather than `diagonal_buffer`'s.
    node_signatures: Option<NodeSignatures<T>>,
    /// The exponential M2L's passes per level since the tables were last chosen
    /// ([`plane_wave_times`](HelmholtzOperator::plane_wave_times)).
    plane_wave_times: Vec<PlaneWaveTimes>,
    /// The tables' build time by part since construction
    /// ([`table_timings`](HelmholtzOperator::table_timings)).
    table_timings: TableTimings,
    /// Whether the tables wait for [`build_tables`](HelmholtzOperator::build_tables)
    /// ([`Unbuilt`]) or are built ([`Built`]).
    state: PhantomData<S>,
}

/// The state of a [`HelmholtzOperator`]'s tables (Helmholtz CHA.5e): [`Unbuilt`] or [`Built`].
/// Sealed: no other type implements it.
pub trait TableState: sealed::Sealed {
    /// Whether the tables are built.
    const BUILT: bool;
}

/// The state of an operator whose setters record their settings and build no table
/// ([`HelmholtzOperator::unbuilt`]), until [`build_tables`](HelmholtzOperator::build_tables)
/// consumes it.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct Unbuilt;

/// The state of an operator with its tables built (the default of [`HelmholtzOperator`]): its
/// setters build the tables their settings change again, and it runs level calls.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct Built;

impl TableState for Unbuilt {
    const BUILT: bool = false;
}

impl TableState for Built {
    const BUILT: bool = true;
}

/// The seal of [`TableState`].
mod sealed {
    /// Implemented by [`Unbuilt`](super::Unbuilt) and [`Built`](super::Built) alone.
    pub trait Sealed {}
    impl Sealed for super::Unbuilt {}
    impl Sealed for super::Built {}
}

/// The parts of a table build on the operator's pool, or on the calling thread without one
/// (Helmholtz CH4.0h; `tetraleaf_tables::parts`): rayon's indexed collect keeps the parts'
/// order, so the tables are the serial build's bit for bit.
struct PoolParts<'a>(Option<&'a ThreadPool>);

impl Parts for PoolParts<'_> {
    fn map<R: Send>(&self, n: usize, f: &(dyn Fn(usize) -> R + Sync)) -> Vec<R> {
        match self.0 {
            Some(pool) => pool.install(|| (0..n).into_par_iter().map(f).collect()),
            None => (0..n).map(f).collect(),
        }
    }
}

/// A quadrature's key in the wave counts' cache: κ_l's real and imaginary bits, the precision
/// (Helmholtz CH2.1d3b).
type WaveKey = (u64, u64, Precision);

/// The degrees and M2L choices of an operator's settings ([`Kernel::level_degrees`]).
struct LevelDegrees {
    /// The levels an override puts on RCR.
    forced_rcr: Vec<bool>,
    /// The diagonal classes an override takes off a level.
    classes_off: Vec<Option<Vec<usize>>>,
    /// The levels with waves and their precisions.
    precisions: Option<Vec<Option<Precision>>>,
    /// The levels the time rule took from the waves.
    from_waves: Vec<bool>,
    /// Yukawa's candidate levels' choices under Auto (Helmholtz CH2.1d3b), per level.
    yukawa_choices: Vec<Option<YukawaWaveChoice>>,
    /// The degrees as run (the M2L degrees q_l).
    degrees: Vec<usize>,
    /// The translations' degrees p_l.
    translation: Vec<usize>,
}

/// The levels of each M2L matrix family under the setting (`Kernel::matrix_levels`): `None` for
/// a family the setting does not build.
struct MatrixLevels {
    /// Dense's levels.
    dense: Option<Vec<bool>>,
    /// Classes' levels.
    classes: Option<Vec<bool>>,
    /// Batched's levels (also under Auto).
    batched: Option<Vec<bool>>,
}

/// What the bodies read: the path, the levels and the tables.
struct Kernel<T: SimdScalar> {
    k: Wavenumber,
    densities: Densities,
    gradients: bool,
    max_leaf_points: usize,
    /// r_l of each level, in the units of the points.
    radii: Vec<f64>,
    /// The degrees the operator was given; the tables' may be raised (Helmholtz CH6.1g).
    base_degrees: Vec<usize>,
    /// The byte budget of the stored M2L y-blocks, for the tables built again.
    block_budget: usize,
    tables: HelmholtzTables<T>,
    /// The store of the RCR tables' and the diagonal form's parts, shared with other operators
    /// (Helmholtz CH2.2a, CH2.2b2).
    table_store: Option<Arc<TableStore<T>>>,
    /// The diagonal form's build per level when the tables were last chosen (Helmholtz CH2.2b2;
    /// [`HelmholtzOperator::diagonal_table_build`]).
    diagonal_report: TableBuild,
    /// The build of Dense's, Classes' or Batched's tables per level (Helmholtz CH2.2b3a).
    matrix_report: TableBuild,
    /// The store's bytes after the operator's store build, when the tables were last chosen
    /// (Helmholtz CH2.2c; [`HelmholtzOperator::table_store_bytes`]).
    table_store_bytes: Option<usize>,
    /// The build of the exponential M2L's tables per level (Helmholtz CH2.2b3a).
    plane_wave_report: TableBuild,
    /// RCR M2L tables on every level from 2, read or not, and the exponential M2L's on every
    /// level with waves, V pairs or not (the test hook
    /// [`HelmholtzOperator::with_m2l_tables_everywhere`]; Helmholtz CH2.2b1, CH8.5).
    m2l_tables_everywhere: bool,
    /// The coarsest level whose expansions a V, W or X pair reads (Helmholtz CH8.3;
    /// [`HelmholtzOperator::with_first_far_level`]): no translation runs, or is built, with parents
    /// above it.
    first_far_level: usize,
    /// The levels with no V pair on any rank in the plan the level calls run, where the plan that
    /// sized the operator has some (Helmholtz CH4.7a; [`HelmholtzOperator::with_v_free_levels`]):
    /// they take no M2L tables, as the levels without a V source count (CH8.5).
    v_free_levels: Option<Vec<bool>>,
    /// Every level pair's translations built, and run but on the pruned levels (the test hook
    /// [`HelmholtzOperator::with_translations_everywhere`]; Helmholtz CH8.3).
    translations_everywhere: bool,
    /// The M2L setting.
    m2l: HelmholtzM2l,
    /// The byte budget of the M2L tables ([`HelmholtzOperator::with_m2l`]).
    dense_budget: usize,
    /// The crossover degree named for [`HelmholtzM2l::Auto`], or `None` for the rule's.
    max_degree: Option<usize>,
    /// Whether [`HelmholtzM2l::Auto`] takes the exponential M2L (Helmholtz CH6.2h).
    auto_plane_wave: bool,
    /// What [`HelmholtzM2l::Auto`] runs on a Yukawa level near the waves' floor (Helmholtz CH2.3j).
    wave_floor: WaveFloor,
    /// The smallest degree at which Auto takes the exponential M2L if named, else `None`
    /// for the rule's ([`auto_plane_wave_min_degree`]).
    plane_wave_min_degree: Option<usize>,
    /// The levels' V lists over the whole tree, which Auto's term for Batched reads
    /// (Helmholtz CH4.0); `None`: no term.
    shapes: Option<Vec<LevelShape>>,
    /// m* by degree if named (an agreement over ranks), else `None` for
    /// [`auto_batched_min_columns`]'s.
    min_columns: Option<Vec<f64>>,
    /// The width of Batched's blocks if named, else `None` for [`batched_block_targets`].
    block_targets: Option<usize>,
    /// How Batched's level call splits a level of few blocks (Helmholtz CH4.0f).
    batched_rows: BatchedRows,
    /// The batched M2L's multiply–add mode if named, else `None` (the setting's default).
    mul_add: Option<MulAdd>,
    /// The dense M2L tables of the levels that have them, under [`HelmholtzM2l::Dense`].
    dense: Option<DenseM2l<T>>,
    /// The class M2L tables of the levels that have them, under [`HelmholtzM2l::Classes`].
    classes: Option<ClassM2l<T>>,
    /// The batched M2L tables of the levels that have them, under [`HelmholtzM2l::Batched`].
    batched: Option<BatchedM2l<T>>,
    /// The quadratures' precisions under [`HelmholtzM2l::PlaneWave`].
    plane_wave_precision: PlaneWavePrecision,
    /// Whether Yukawa's waves are halved by their conjugate symmetry (Helmholtz CH2.1d3d).
    wave_halving: bool,
    /// The FMM's tolerance, which [`PlaneWavePrecision::Rule`] reads, and its levels' ε_l, which
    /// the waves' tolerance ([`wave_tolerance`]; Helmholtz CH2.1d2b, CH5.1b) and the diagonal
    /// form's under `DiagonalTolerance::Level` read, if it has one (Helmholtz CHA.7f).
    tolerances: Option<LevelTolerances>,
    /// Which operators of a raised level run at p_w (Helmholtz CH6.1h).
    plane_wave_raise: PlaneWaveRaise,
    /// The exponential M2L's tables of the levels that have them, under
    /// [`HelmholtzM2l::PlaneWave`].
    plane_waves: Option<PlaneWaveM2l<T>>,
    /// The levels whose M2L is the exponential one but which take no tables, having no V pair
    /// on any rank (Helmholtz CH8.5; `with_diagonal_sources`' count 0): each with its
    /// quadrature's precision and waves per direction, so that it reports and costs its M2L as
    /// a built level does. Empty where every level with waves has its tables.
    waves_left_out: WavesLeftOut,
    /// The diagonal M2L's settings (Helmholtz CH4.2b1).
    diagonal_settings: DiagonalSettings,
    /// The diagonal M2L's tables per level, where a level takes it.
    diagonal: Vec<Option<DiagonalLevel<T>>>,
    /// The levels the time rule took from the waves (Helmholtz CH4.3b2a), per level.
    from_waves: Vec<bool>,
    /// The cost model of Auto's waves on Yukawa, if named (Helmholtz CH2.1d3b; else the column
    /// kernel's ISA's, [`yukawa_m2l_costs`]).
    yukawa_costs: Option<YukawaM2lCosts>,
    /// Yukawa's candidate levels' choices under Auto (Helmholtz CH2.1d3b), per level.
    yukawa_choices: Vec<Option<YukawaWaveChoice>>,
    /// The quadratures whose wave counts the cost model and the choices read, by (κ_l's bits,
    /// the precision): each counted once, the candidates of a call on the pool (Helmholtz
    /// CH2.1d3b), and handed to the exponential M2L's build, which
    /// then counts none of them again (Helmholtz CH4.7b2c).
    wave_counts: Mutex<HashMap<WaveKey, Arc<Quadrature>>>,
    /// The levels' degrees or M2L in place of the setting's (Helmholtz CH4.4b), a
    /// measurement setting; empty by default.
    overrides: Vec<M2lOverride>,
    /// The levels the form choice on the build moves to RCR (Helmholtz CH4.7b2a;
    /// `with_form_choice`), joined to an override's RCR.
    build_rcr: Vec<bool>,
    /// The form choice's costs per level considered, empty without it (Helmholtz CH4.7b2a).
    form_choices: Vec<LevelFormChoice>,
    /// The batched M2L's column kernel, on the P2P kernel's ISA (scalar for the reference).
    matrix: MatrixKernel<T>,
    /// The P2P kernel of `tetraleaf-simd`, or `None` for the reference.
    p2p: Option<P2pKernel<T>>,
    /// P2M by the reference's per-point calls whatever the P2P kernel (Helmholtz CH4.9a2b).
    reference_leaves: bool,
    /// The levels 0..`pruned` are pruned (Helmholtz CH2.3a; module documentation, "Pruning").
    pruned: usize,
}

/// One thread's scratch.
struct Scratch<T: SimdScalar> {
    leaf: LeafScratch<T>,
    workspace: Workspace<T>,
    tables: HelmholtzScratch<T>,
    /// The class M2L's rotated multipole and translated local.
    classes: ClassScratch<T>,
    /// The leaf operators' expansions at a level's translation degree, under
    /// [`PlaneWaveRaise::M2l`] (Helmholtz CH6.1h): m locals at the largest degree.
    first: Vec<T>,
    /// Another leaf's sources in the target's units (P2P).
    mapped: Vec<[T; 3]>,
    /// One vector's charges.
    charges: Vec<Complex<T>>,
    /// One real column's charges of a Yukawa chunk (Yukawa's P2L and its reference P2P; the P2P
    /// kernels read the chunk itself since Helmholtz CH9.2b).
    strengths: Vec<T>,
    /// One leaf's dipole moments as complex triples (Helmholtz CH9.0b1); empty without dipoles.
    moments: Vec<[Complex<T>; 3]>,
    /// One column of a leaf's dipole moments, Yukawa's (Helmholtz CH9.0b1); empty without dipoles.
    real_moments: Vec<[T; 3]>,
    /// One leaf's dipole moments in the P2P kernel's order, 3 or 6 values per source, the chunk's
    /// times r̂(s|t) (Helmholtz CH9.0c2a); empty without dipoles.
    kernel_moments: Vec<T>,
    /// One multipole of two planes (M2P of a real multipole).
    widened: Vec<T>,
    /// The batched M2L's packing buffer and column lists (sized for the batched levels).
    columns: Columns<T>,
    /// The batched M2L's column indices of the imaginary planes, in its level call by rows
    /// (Helmholtz CH4.0f; sized as the column lists).
    imaginary_columns: Vec<usize>,
    /// The exponential M2L's buffers, under [`HelmholtzM2l::PlaneWave`].
    plane: Option<PlaneScratch<T>>,
    /// The diagonal M2L's buffers, where a level takes it (Helmholtz CH4.2b1).
    diagonal: Option<DiagonalScratch<T>>,
}

impl<T: SimdScalar> HelmholtzOperator<T> {
    /// The operator of an octree on `domain` with `degrees.len()` levels of degrees p_l,
    /// for `k` and the path `densities` (its kind must be k's), with gradients in the
    /// target output if `gradients`, for leaves with at most `max_leaf_points` source
    /// points (every leaf P2P reads, local and ghost: on several ranks a global maximum).
    /// Builds the tables of every level with the default block budget
    /// ([`DEFAULT_BLOCK_BUDGET`]) and one scratch set; runs serially until
    /// [`with_pool`](Self::with_pool), with the P2P kernel of [`P2pChoice::Auto`] until
    /// [`with_p2p`](Self::with_p2p).
    ///
    /// # Errors
    ///
    /// [`OperatorError`]: a kind mismatch, no degrees, and the f64 range of the RCR tables
    /// ([`OperatorError::Range`], [`check_range`](Self::check_range)).
    pub fn new(
        k: Wavenumber,
        densities: Densities,
        domain: &Domain,
        degrees: &[usize],
        gradients: bool,
        max_leaf_points: usize,
    ) -> Result<Self, OperatorError> {
        Self::with_block_budget(
            k,
            densities,
            domain,
            degrees,
            gradients,
            max_leaf_points,
            DEFAULT_BLOCK_BUDGET,
        )
    }

    /// As [`new`](Self::new), with `block_budget` bytes for the stored M2L y-blocks
    /// (`HelmholtzTables::build`); the output does not depend on it.
    ///
    /// # Errors
    ///
    /// As [`new`](Self::new).
    pub fn with_block_budget(
        k: Wavenumber,
        densities: Densities,
        domain: &Domain,
        degrees: &[usize],
        gradients: bool,
        max_leaf_points: usize,
        block_budget: usize,
    ) -> Result<Self, OperatorError> {
        let operator = Self::unbuilt(
            k,
            densities,
            domain,
            degrees,
            gradients,
            max_leaf_points,
            block_budget,
        )?;
        operator.check_range()?;
        Ok(operator.build_tables_checked())
    }

    /// As [`with_block_budget`](Self::with_block_budget), but without the tables
    /// (Helmholtz CH4.0h), in the state [`Unbuilt`] (Helmholtz CHA.5e): the setters record their
    /// settings and build nothing, and
    /// [`build_tables`](HelmholtzOperator::build_tables) then builds the tables of
    /// the settings once, on the pool's threads if [`with_pool`](Self::with_pool) gave one, and
    /// returns the built operator, with the same tables as the setters applied to
    /// [`with_block_budget`](Self::with_block_budget)'s operator in any order. Until then the
    /// operator reports the degrees given and no M2L tables, and runs no level call (it is no
    /// `FmmOperator`). `HelmholtzFmmBuilder` builds its operator so.
    ///
    /// # Errors
    ///
    /// A kind mismatch, no degrees ([`OperatorError`]); the range of the tables is
    /// [`check_range`](Self::check_range)'s, before
    /// [`build_tables`](HelmholtzOperator::build_tables).
    pub fn unbuilt(
        k: Wavenumber,
        densities: Densities,
        domain: &Domain,
        degrees: &[usize],
        gradients: bool,
        max_leaf_points: usize,
        block_budget: usize,
    ) -> Result<HelmholtzOperator<T, Unbuilt>, OperatorError> {
        if densities.kind() != k.kind() {
            return Err(OperatorError::KindMismatch {
                densities: densities.kind(),
                k: k.kind(),
            });
        }
        if degrees.is_empty() {
            return Err(OperatorError::NoLevels);
        }
        let radii: Vec<f64> = (0..degrees.len()).map(|l| radius(l, domain)).collect();
        let k_root = Complex::new(k.re() * radii[0], k.im() * radii[0]);
        let mut table_timings = TableTimings::default();
        // No table yet: the levels and their degrees alone.
        let none = vec![false; degrees.len()];
        let choice = TableChoice {
            translations: false,
            m2l_levels: Some(&none),
            ..TableChoice::new(block_budget)
        };
        let tables = HelmholtzTables::build(k_root, degrees, &choice, &PoolParts(None), None);
        let kernel = Kernel {
            k,
            densities,
            gradients,
            max_leaf_points,
            radii,
            base_degrees: degrees.to_vec(),
            block_budget,
            tables,
            table_store: None,
            diagonal_report: TableBuild::default(),
            matrix_report: TableBuild::default(),
            table_store_bytes: None,
            plane_wave_report: TableBuild::default(),
            m2l_tables_everywhere: false,
            first_far_level: 0,
            v_free_levels: None,
            translations_everywhere: false,
            m2l: HelmholtzM2l::Rotation,
            dense_budget: DEFAULT_DENSE_BUDGET,
            max_degree: None,
            auto_plane_wave: true,
            wave_floor: WaveFloor::default(),
            plane_wave_min_degree: None,
            shapes: None,
            min_columns: None,
            block_targets: None,
            batched_rows: BatchedRows::Off,
            mul_add: None,
            dense: None,
            classes: None,
            batched: None,
            plane_wave_precision: PlaneWavePrecision::Rule,
            wave_halving: false,
            tolerances: None,
            plane_wave_raise: PlaneWaveRaise::Rule,
            plane_waves: None,
            waves_left_out: Vec::new(),
            diagonal_settings: DiagonalSettings::default(),
            diagonal: Vec::new(),
            from_waves: Vec::new(),
            yukawa_costs: None,
            yukawa_choices: Vec::new(),
            wave_counts: Mutex::new(HashMap::new()),
            overrides: Vec::new(),
            build_rcr: Vec::new(),
            form_choices: Vec::new(),
            matrix: MatrixKernel::detect(MulAdd::Separate),
            p2p: Some(P2pKernel::detect()),
            reference_leaves: false,
            pruned: 0,
        };
        let clock = Instant::now();
        let execution = Execution {
            scratch: vec![Mutex::new(Scratch::new(&kernel))],
            pool: None,
            serial: false,
        };
        table_timings.scratch += clock.elapsed();
        let plane_wave_times = vec![PlaneWaveTimes::default(); kernel.tables.nlevels()];
        Ok(HelmholtzOperator {
            kernel,
            execution,
            plane_buffer: PlaneBuffer::default(),
            rcr_buffer: RcrBuffer::default(),
            diagonal_buffer: DiagonalBuffer::default(),
            node_signatures: None,
            plane_wave_times,
            table_timings,
            state: PhantomData,
        })
    }
}

impl<T: SimdScalar> HelmholtzOperator<T, Unbuilt> {
    /// Builds the tables of the operator's settings ([`unbuilt`](HelmholtzOperator::unbuilt)),
    /// once, on the pool's threads if it has one, and returns the built operator.
    ///
    /// # Panics
    ///
    /// If the settings' degrees leave f64's range ([`check_range`](Self::check_range), which
    /// says so as an error first; Helmholtz CH2.3b), before any table is built.
    pub fn build_tables(self) -> HelmholtzOperator<T> {
        let mut operator = self.into_built();
        operator.select_tables();
        operator
    }

    /// As [`build_tables`](Self::build_tables), skipping the range check because the caller just
    /// verified [`check_range`](Self::check_range) on this unmodified unbuilt operator.
    pub(crate) fn build_tables_checked(self) -> HelmholtzOperator<T> {
        let mut operator = self.into_built();
        operator.select_tables_on_checked(None, false);
        operator
    }

    /// As [`build_tables`](Self::build_tables), with the tables of the exponential and matrix M2L families (Dense,
    /// Batched, Classes; Helmholtz CH8.0b), of the diagonal form (its transfer functions and
    /// conversions; Helmholtz CH8.0c1) and the RCR tables (Helmholtz CH8.0c3) one copy per node
    /// (`NodeTables::PerNode`): `node`'s leader builds them (the diagonal form's every rank of the
    /// node a share, Helmholtz CH8.0c2b, unless
    /// [`with_diagonal_tables_by_leader`](Self::with_diagonal_tables_by_leader); the RCR tables every
    /// rank of the node a share, with no leader's fill), in one window of MPI's shared memory per
    /// family (two for the diagonal form, three for the exponential), and every rank of the node reads them.
    /// The tables are the private build's bit for bit, so is every output. Collective over `node`: every rank of the node calls it with the same settings. The operator's drop is then
    /// collective over the node too (it frees the windows), on the thread that calls MPI; drop it
    /// before the MPI universe (with the operator alive, `MPI_Finalize` aborts the process). A
    /// setter that changes the tables later builds them on each rank again, privately, and drops the
    /// shared ones: on every rank of the node alike.
    ///
    /// # Panics
    ///
    /// As [`build_tables`](Self::build_tables), and on every rank of the node if a window cannot be
    /// made.
    pub fn build_tables_on_node(self, node: &Node) -> HelmholtzOperator<T> {
        let mut operator = self.into_built();
        operator.select_tables_on(Some(node));
        operator
    }

    /// As [`build_tables_on_node`](Self::build_tables_on_node), skipping the range check because
    /// the caller just verified [`check_range`](Self::check_range) on this unmodified unbuilt
    /// operator.
    pub(crate) fn build_tables_on_node_checked(self, node: &Node) -> HelmholtzOperator<T> {
        let mut operator = self.into_built();
        operator.select_tables_on_checked(Some(node), false);
        operator
    }

    /// The same operator in the built state, its tables not yet chosen: every field moved.
    fn into_built(self) -> HelmholtzOperator<T> {
        let Self {
            kernel,
            execution,
            plane_buffer,
            rcr_buffer,
            diagonal_buffer,
            node_signatures,
            plane_wave_times,
            table_timings,
            state: PhantomData,
        } = self;
        HelmholtzOperator {
            kernel,
            execution,
            plane_buffer,
            rcr_buffer,
            diagonal_buffer,
            node_signatures,
            plane_wave_times,
            table_timings,
            state: PhantomData,
        }
    }
}

impl<T: SimdScalar> HelmholtzOperator<T> {
    /// Forms the diagonal form's source signatures once per node (Helmholtz CH8.0c2a; module
    /// `node_signatures`): on `plan`, the plan the operator's level calls will run, each level with
    /// the form gets the node's union of its sources with a diagonal pair, each formed at every level
    /// call by one rank of `node` that holds it, in a `tetraleaf_node::NodeBuffer` every rank reads.
    /// The outputs are the per-rank signatures' bit for bit. Collective over `node`, on every rank of
    /// the node with the same settings (the levels with the form agreed); so is every level call of a
    /// level with the form afterwards, and the operator's drop. A setter that changes the tables
    /// drops them (every rank alike) and the level calls form the signatures per rank again. Call it
    /// on built tables, with the plan the level calls run.
    pub(in crate::helmholtz) fn with_node_signatures(mut self, node: &Node, plan: &Plan) -> Self {
        let kernel = &self.kernel;
        let forms: Vec<Option<FormLevel<'_, T>>> = (0..kernel.diagonal.len())
            .map(|l| {
                let form = kernel.diagonal_level(l)?;
                // The level calls that reach the form (`FmmOperator::m2l`'s dispatch).
                if kernel.pruned(l) || kernel.m2l_off(l) || kernel.plane_wave_level(l).is_some() {
                    return None;
                }
                Some(FormLevel {
                    samples: form.conversions.samples(),
                    m2l: &form.m2l,
                })
            })
            .collect();
        // No level reaches the form: no buffer (every rank alike, the levels agreed).
        if forms.iter().all(Option::is_none) {
            return self;
        }
        let signatures = node_signatures::signatures_on_node::<T>(
            node,
            plan,
            &forms,
            kernel.densities.vectors(),
        );
        self.node_signatures = Some(signatures);
        // The rank's own store of signatures is not read any more.
        self.diagonal_buffer.release_signatures();
        self
    }
}

impl<T: SimdScalar, S: TableState> HelmholtzOperator<T, S> {
    /// Whether the RCR tables built by the operator's settings stay within `T`'s range (Helmholtz
    /// CH2.3b, CH7.7; `tetraleaf_tables::helmholtz::range`), before any table is built: M2M and
    /// L2L on level pairs where translations are built (unpruned levels from the first far level
    /// down, or every level pair including pruned ones when
    /// [`with_translations_everywhere`](Self::with_translations_everywhere) is set), and the
    /// coaxial M2L tables on every level `l >= 2` that builds them (matrix M2L levels `Dense`,
    /// `Classes`, and `Batched`, plus unpruned, non-v-free RCR levels that the diagonal form does
    /// not cover across all 34 classes, or every level `l >= 2` under
    /// [`with_m2l_tables_everywhere`](Self::with_m2l_tables_everywhere)). For `f64` this checks
    /// the build's own range (s_P^{−q_l} and the `(S|R)` recursion); for `f32` it also checks
    /// every stored table entry against `f32`'s finite range, in parallel across the operator's
    /// thread pool. It reads the degrees and M2L choices as [`build_tables`](Self::build_tables)
    /// would build them from the settings so far, and k̂; with inputs agreed over the ranks, every
    /// rank answers the same. [`with_block_budget`](Self::with_block_budget) and
    /// `HelmholtzFmmBuilder::build` call it; a setter that rebuilds the tables past the range
    /// panics.
    ///
    /// # Errors
    ///
    /// [`OperatorError::Range`]: the first level out of range, with the largest degree in range.
    pub fn check_range(&self) -> Result<(), OperatorError> {
        let parts = PoolParts(self.execution.pool.as_deref());
        let level_degrees = self.kernel.level_degrees(&parts);
        Ok(self.kernel.range(&level_degrees, &parts)?)
    }

    /// Whether the diagonal form's source signatures are formed once per node (Helmholtz CH8.0c2a:
    /// `HelmholtzFmmBuilder` under `NodeTables::PerNode`, the module `node_signatures`).
    pub fn node_signatures(&self) -> bool {
        self.node_signatures.is_some()
    }

    /// The bytes of the node's buffer of source signatures (Helmholtz CH8.0c2a): every rank's
    /// segment, the same on every rank of the node; 0 without it.
    pub fn diagonal_node_signature_bytes(&self) -> usize {
        self.node_signatures
            .as_ref()
            .map_or(0, NodeSignatures::bytes)
    }

    /// The bytes of the node's buffer of source signatures that this rank allocated, its own
    /// segment (Helmholtz CH8.0c2a); 0 without it.
    pub fn diagonal_node_signature_bytes_on_rank(&self) -> usize {
        self.node_signatures
            .as_ref()
            .map_or(0, NodeSignatures::bytes_on_rank)
    }

    /// The values of one box's source signature on level l, where the level's M2L calls reach the
    /// diagonal form (Helmholtz CH8.1a; the levels of the crate's `with_node_signatures`: tables
    /// of the form, neither pruned, nor left out by an override, nor on the waves): (2p + 1) N_φ
    /// complex samples per vector, two values each, every vector; `None` elsewhere. Beside the values of the box's multipole
    /// ([`Densities::multipole_size`](crate::helmholtz::Densities::multipole_size)), what the level
    /// would exchange per box as signatures rather than multipoles (proposal §6.6).
    pub fn diagonal_signature_values(&self, level: usize) -> Option<usize> {
        let kernel = &self.kernel;
        if kernel.pruned(level) || kernel.m2l_off(level) || kernel.plane_wave_level(level).is_some()
        {
            return None;
        }
        kernel
            .diagonal_level(level)
            .map(|d| 2 * d.samples() * kernel.densities.vectors())
    }

    /// The node's union of level l's sources with a diagonal pair, where its signatures are formed
    /// once per node (Helmholtz CH8.0c2a).
    pub fn diagonal_node_union(&self, level: usize) -> Option<usize> {
        self.node_signatures
            .as_ref()
            .and_then(|n| n.level(level))
            .map(|l| l.union)
    }

    /// Runs every level call in `pool`, each target on one of its threads, with one
    /// scratch set per thread. The output is bit for bit the serial operator's.
    pub fn with_pool(mut self, pool: Arc<ThreadPool>) -> Self {
        if !S::BUILT {
            // `build_tables` makes the scratch sets, one per thread, for the tables.
            self.execution.pool = Some(pool);
            return self;
        }
        let n = pool.current_num_threads().max(1);
        let clock = Instant::now();
        self.execution.scratch = (0..n)
            .map(|_| Mutex::new(Scratch::new(&self.kernel)))
            .collect();
        self.table_timings.scratch += clock.elapsed();
        self.execution.pool = Some(pool);
        self.size_rcr_buffer();
        self
    }

    /// The pool `pool` in place of the one set before, or none (Helmholtz CH4.7b2d1: the builder's
    /// pool of the work cap replaces the early one), before the tables only.
    ///
    /// # Panics
    ///
    /// On a built operator.
    pub(crate) fn replace_pool(mut self, pool: Option<Arc<ThreadPool>>) -> Self {
        assert!(!S::BUILT, "the pool is replaced before the tables only");
        self.execution.pool = pool;
        self
    }

    /// Runs M2L by `choice` (module documentation, "M2L"): under [`HelmholtzM2l::Dense`]
    /// builds the dense tables of the levels that fit in `dense_budget` bytes from the
    /// finest level up (`DenseM2l::select`; [`DEFAULT_DENSE_BUDGET`] is a default), under
    /// [`HelmholtzM2l::Classes`] the class tables within the same budget
    /// (`ClassM2l::select`, the transforms included), under [`HelmholtzM2l::Batched`]
    /// Dense's tables in split planes (`BatchedM2l::select`, Dense's), RCR on the others;
    /// under [`HelmholtzM2l::Auto`] Dense's tables in split planes on the levels of degree at
    /// most the crossover ([`max_degree`](Self::max_degree)) that fit the budget
    /// (`BatchedM2l::select_within`), RCR on the others, with the column kernel in
    /// [`auto_m2l_mul_add`]'s mode unless [`with_m2l_mul_add`](Self::with_m2l_mul_add) named
    /// one (before or after; the other settings' default is [`MulAdd::Separate`]);
    /// under [`HelmholtzM2l::Rotation`] ignores the budget. The tables are built in f64,
    /// O(p⁵) per offset and level (16 offsets a level for Classes, 316 for Dense), on the
    /// pool's threads if [`with_pool`](Self::with_pool) came first (module documentation,
    /// "The tables' build").
    pub fn with_m2l(mut self, choice: HelmholtzM2l, dense_budget: usize) -> Self {
        self.kernel.m2l = choice;
        self.kernel.dense_budget = dense_budget;
        let mul_add = self.kernel.mul_add_for(self.kernel.matrix.isa());
        self.kernel.matrix = MatrixKernel::new(self.kernel.matrix.isa(), mul_add)
            .expect("the kernel's own ISA is available");
        self.select_tables();
        self
    }

    /// Names the crossover degree of [`HelmholtzM2l::Auto`] (`None`: the rule's,
    /// [`auto_batched_max_degree`] of the column kernel's ISA and the multipole planes), for
    /// the measurements, the tests and an agreement over ranks; the other settings ignore
    /// it. Under Auto the levels are chosen again if the degree changes.
    pub fn with_m2l_max_degree(mut self, max_degree: Option<usize>) -> Self {
        let before = self.kernel.auto_max_degree();
        self.kernel.max_degree = max_degree;
        if self.kernel.m2l == HelmholtzM2l::Auto && self.kernel.auto_max_degree() != before {
            self.select_tables();
        }
        self
    }

    /// The crossover degree under [`HelmholtzM2l::Auto`]: the named one, else the rule's for
    /// the column kernel's ISA and the multipole planes (on Yukawa
    /// [`auto_yukawa_batched_max_degree`] of the ISA, Helmholtz CH2.1d3a); `None` under the
    /// other settings.
    pub fn max_degree(&self) -> Option<usize> {
        (self.kernel.m2l == HelmholtzM2l::Auto).then(|| self.kernel.auto_max_degree())
    }

    /// Gives [`HelmholtzM2l::Auto`] the levels' V lists over the whole tree, one
    /// [`LevelShape`] per level (Helmholtz CH4.0; module documentation, "M2L"): a level then
    /// runs Batched only where [`LevelShape::batched_term`] admits it, its
    /// [`LevelShape::batched_columns`] at least [`auto_batched_min_columns`] of the ISA, the
    /// planes and its degree on a level of more than one block (Helmholtz CH4.0m). `None` (the
    /// operator's default): no such term, CH3.2d's rule. Under Auto the levels are chosen
    /// again; the other settings ignore it.
    ///
    /// # Panics
    ///
    /// If the shapes are not one per level.
    pub fn with_level_shapes(mut self, shapes: Option<Vec<LevelShape>>) -> Self {
        if let Some(shapes) = &shapes {
            assert_eq!(
                shapes.len(),
                self.kernel.base_degrees.len(),
                "one level shape per level"
            );
        }
        if self.kernel.shapes != shapes {
            self.kernel.shapes = shapes;
            if self.kernel.m2l == HelmholtzM2l::Auto {
                self.select_tables();
            }
        }
        self
    }

    /// The byte budget of the M2L tables ([`with_m2l`](Self::with_m2l)).
    pub fn dense_budget(&self) -> usize {
        self.kernel.dense_budget
    }

    /// The levels' V lists Auto's term reads ([`with_level_shapes`](Self::with_level_shapes)),
    /// if given.
    pub fn level_shapes(&self) -> Option<&[LevelShape]> {
        self.kernel.shapes.as_deref()
    }

    /// Names m*, Auto's fewest columns per table read for Batched, by degree: entry p for a
    /// level of degree p, [`M2L_BLOCK_TARGETS`] beyond the table (`None`, the default: the
    /// rule's, [`auto_batched_min_columns`] of the column kernel's ISA and the multipole
    /// planes), for an agreement over ranks (`HelmholtzFmmBuilder::build` names the largest
    /// of every rank's, so ranks of different ISAs choose alike) and the tests. Under Auto
    /// with level shapes the levels are chosen again; the other settings ignore it.
    pub fn with_m2l_min_columns(mut self, table: Option<Vec<f64>>) -> Self {
        if self.kernel.min_columns != table {
            self.kernel.min_columns = table;
            if self.kernel.m2l == HelmholtzM2l::Auto && self.kernel.shapes.is_some() {
                self.select_tables();
            }
        }
        self
    }

    /// m* of degree p that Auto's term reads: the named table's, else the rule's.
    pub fn m2l_min_columns(&self, p: usize) -> f64 {
        self.kernel.auto_min_columns(p)
    }

    /// Names the width of Batched's blocks in its level call (`None`, the default:
    /// [`batched_block_targets`] of the level's boxes and the pool's threads), for the
    /// measurements and the tests; at least 1, and above [`M2L_BLOCK_TARGETS`] run at that.
    /// The output does not depend on it (module documentation, "M2L").
    ///
    /// # Panics
    ///
    /// If the width is 0.
    pub fn with_m2l_block_targets(mut self, targets: Option<usize>) -> Self {
        assert_ne!(
            targets,
            Some(0),
            "a block of Batched holds at least one target"
        );
        self.kernel.block_targets = targets;
        self
    }

    /// The width of Batched's blocks if named
    /// ([`with_m2l_block_targets`](Self::with_m2l_block_targets)).
    pub fn m2l_block_targets(&self) -> Option<usize> {
        self.kernel.block_targets
    }

    /// Splits Batched's level calls by rows on the levels of few blocks under `rows` (default
    /// [`BatchedRows::Off`]; Helmholtz CH4.0f; module documentation, "M2L"). The output is
    /// the same bit for bit under every setting.
    pub fn with_batched_rows(mut self, rows: BatchedRows) -> Self {
        self.kernel.batched_rows = rows;
        self
    }

    /// How Batched's level calls split by rows ([`with_batched_rows`](Self::with_batched_rows)).
    pub fn batched_rows(&self) -> BatchedRows {
        self.kernel.batched_rows
    }

    /// Lets [`HelmholtzM2l::Auto`] take the exponential M2L (Helmholtz CH6.2h, D8; module
    /// documentation, "M2L"; on by default): on each level
    /// of degree at least
    /// [`plane_wave_min_degree`](Self::plane_wave_min_degree) to which the precision rule
    /// (`tetraleaf_tables::helmholtz::plane_wave::merge::select`, with the tolerance of
    /// [`with_plane_wave_tolerance`](Self::with_plane_wave_tolerance)) gives a quadrature and
    /// whose Im κ_l is below [`AUTO_PLANE_WAVE_MAX_IM_KAPPA`], in f64 only, the level at
    /// the rule's raised degree below 10⁻⁶ (Helmholtz CH6.1g, CH6.1h); Batched and RCR on the other levels. Before or after [`with_m2l`](Self::with_m2l); under
    /// Auto the levels are chosen again; the other settings ignore it.
    pub fn with_auto_plane_wave(mut self, on: bool) -> Self {
        if self.kernel.auto_plane_wave != on {
            self.kernel.auto_plane_wave = on;
            if self.kernel.m2l == HelmholtzM2l::Auto {
                self.select_tables();
            }
        }
        self
    }

    /// What [`HelmholtzM2l::Auto`] runs on a Yukawa level whose ε_l lies far below ε near the
    /// exponential M2L's floor ([`WaveFloor`]; default [`WaveFloor::Below`] at
    /// [`AUTO_WAVE_FLOOR_FACTOR`]; Helmholtz CH2.3j). Before or after
    /// [`with_m2l`](Self::with_m2l); under Auto with the exponential M2L the levels are chosen
    /// again; the other settings ignore it.
    ///
    /// # Panics
    ///
    /// If a factor is below 1 or not finite.
    pub fn with_wave_floor(mut self, floor: WaveFloor) -> Self {
        if let WaveFloor::Below(factor) = floor {
            assert!(
                factor.is_finite() && factor >= 1.0,
                "the waves' floor factor must be finite and at least 1, got {factor}"
            );
        }
        if self.kernel.wave_floor != floor {
            self.kernel.wave_floor = floor;
            if self.kernel.auto_takes_plane_waves() {
                self.select_tables();
            }
        }
        self
    }

    /// What [`HelmholtzM2l::Auto`] runs on a Yukawa level near the waves' floor
    /// ([`with_wave_floor`](Self::with_wave_floor)).
    pub fn wave_floor(&self) -> WaveFloor {
        self.kernel.wave_floor
    }

    /// Names the smallest degree at which [`HelmholtzM2l::Auto`] takes the exponential M2L
    /// (`None`: the rule's, [`auto_plane_wave_min_degree`] of the column kernel's ISA and the
    /// multipole planes), for the measurements, the tests and an agreement over ranks; read
    /// only with [`with_auto_plane_wave`](Self::with_auto_plane_wave). Under Auto with the
    /// exponential M2L the levels are chosen again if the degree changes.
    pub fn with_m2l_plane_wave_min_degree(mut self, min_degree: Option<usize>) -> Self {
        let before = self.kernel.auto_plane_wave_min_degree();
        self.kernel.plane_wave_min_degree = min_degree;
        if self.kernel.auto_takes_plane_waves()
            && self.kernel.auto_plane_wave_min_degree() != before
        {
            self.select_tables();
        }
        self
    }

    /// The smallest degree at which [`HelmholtzM2l::Auto`] takes the exponential M2L: the
    /// named one, else the rule's; `None` unless Auto with
    /// [`with_auto_plane_wave`](Self::with_auto_plane_wave), and on Yukawa, whose Auto chooses
    /// its levels with waves by a cost model and no degree (Helmholtz CH2.1d3b).
    pub fn plane_wave_min_degree(&self) -> Option<usize> {
        (self.kernel.auto_takes_plane_waves() && !self.kernel.yukawa())
            .then(|| self.kernel.auto_plane_wave_min_degree())
    }

    /// Takes each level's quadrature under [`HelmholtzM2l::PlaneWave`] by `precision`
    /// ([`PlaneWavePrecision::Rule`] by default), before or after
    /// [`with_m2l`](Self::with_m2l); the other settings ignore it. Under PlaneWave the levels'
    /// tables are built again.
    pub fn with_plane_wave_precision(mut self, precision: PlaneWavePrecision) -> Self {
        self.kernel.plane_wave_precision = precision;
        if self.kernel.m2l == HelmholtzM2l::PlaneWave {
            self.select_tables();
        }
        self
    }

    /// Halves Yukawa's waves by their conjugate symmetry (default off, the full waves: the trusted
    /// path; Helmholtz CH2.1d3d; `tetraleaf_tables::helmholtz::plane_wave::pair`'s module
    /// documentation, "Yukawa"): each level's nodes with an even α count keep half their values, so
    /// the outgoing waves, merge and shift and the sums run on about half, the local the full waves'
    /// up to rounding. Real and complex k are unchanged. The rules (Auto's choice on Yukawa, the V rule's
    /// price, the cost model) price the waves at their full count, so every choice is the full waves'
    /// and only the waves' work halves (group D's decision 8: priced at the halved count, Auto moved
    /// levels to waves that ran slower); [`plane_wave_waves`](Self::plane_wave_waves) reports the values
    /// run. Under PlaneWave and Auto the levels' tables are built again.
    pub fn with_wave_halving(mut self, on: bool) -> Self {
        self.kernel.wave_halving = on;
        if matches!(
            self.kernel.m2l,
            HelmholtzM2l::PlaneWave | HelmholtzM2l::Auto
        ) {
            self.select_tables();
        }
        self
    }

    /// Whether Yukawa's waves are halved ([`with_wave_halving`](Self::with_wave_halving)).
    pub fn wave_halving(&self) -> bool {
        self.kernel.wave_halving
    }

    /// Gives the operator the FMM's tolerance ε and each level's ε_l (`None`, the default, for named
    /// degrees, when the rules read each level's degree; Helmholtz CHA.7f: the one setter, the
    /// tolerances derived once, by `Degrees::resolve_levels`), before or after
    /// [`with_m2l`](Self::with_m2l). [`PlaneWavePrecision::Rule`] and [`HelmholtzDiagonal::Rule`]
    /// read ε (Helmholtz CH4.2b1); each level's waves read ε_l with a floor
    /// ([`plane_wave_tolerance`](Self::plane_wave_tolerance): on Yukawa the degree rule's Yukawa
    /// term's, Helmholtz CH2.1d2b, on complex k its complex-k term's, CH5.1b), and the diagonal
    /// form's classes under `DiagonalTolerance::Level` ε_l itself (CH5.4b1).
    /// `HelmholtzFmmBuilder` passes its degrees' (`DegreeRule::level_tolerances`). Under PlaneWave,
    /// Auto with waves, the diagonal rule and the form at the level's tolerance the levels' tables
    /// are built again.
    ///
    /// # Panics
    ///
    /// If the tolerances name fewer levels than the operator's.
    pub fn with_level_tolerances(mut self, tolerances: Option<LevelTolerances>) -> Self {
        if let Some(t) = &tolerances {
            assert!(
                t.levels().len() >= self.nlevels(),
                "{} levels' tolerances for {} levels",
                t.levels().len(),
                self.nlevels()
            );
        }
        self.kernel.tolerances = tolerances;
        let form_reads_it = self.kernel.diagonal_settings.tolerance == DiagonalTolerance::Level
            && self.kernel.diagonal_settings.choice != HelmholtzDiagonal::Off;
        if self.kernel.m2l == HelmholtzM2l::PlaneWave
            || self.kernel.auto_takes_plane_waves()
            || self.kernel.diagonal_settings.choice == HelmholtzDiagonal::Rule
            || form_reads_it
        {
            self.select_tables();
        }
        self
    }

    /// [`with_level_tolerances`](Self::with_level_tolerances) with ε on every level
    /// ([`LevelTolerances::uniform`]: the tolerances without a degree rule's term), or `None`.
    ///
    /// # Panics
    ///
    /// Unless 0 < ε < 1 (`Degrees::Tolerance` refuses any other; Helmholtz CHA.7f).
    pub fn with_plane_wave_tolerance(self, tolerance: Option<f64>) -> Self {
        let nlevels = self.nlevels();
        self.with_level_tolerances(tolerance.map(|e| LevelTolerances::uniform(e, nlevels)))
    }

    /// The FMM's tolerance and its levels' ε_l
    /// ([`with_level_tolerances`](Self::with_level_tolerances)).
    pub fn level_tolerances(&self) -> Option<&LevelTolerances> {
        self.kernel.tolerances.as_ref()
    }

    /// The tolerance by which `level`'s waves take their precision, resolving degree and raise
    /// form (Helmholtz CH2.1d2b): on Yukawa with the term ε_l, and on complex k with the
    /// complex-k term ε_l (Helmholtz CH5.1b), each kept at min(ε, 10⁻⁸) or above; else the FMM's
    /// ε; `None` without a tolerance. Defined on every level, with waves or not.
    ///
    /// # Panics
    ///
    /// Beyond the operator's levels, with a tolerance.
    pub fn plane_wave_tolerance(&self, level: usize) -> Option<f64> {
        self.kernel.wave_tolerance(level)
    }

    /// Runs the translations of each raised level by `raise` (default
    /// [`PlaneWaveRaise::Rule`]; Helmholtz CH6.1h), before or after
    /// [`with_m2l`](Self::with_m2l). The operator rebuilds tables for wave levels raised
    /// by the precision rule in the range 10⁻⁸ ≤ ε < 10⁻⁶ under PlaneWave or Auto.
    pub fn with_plane_wave_raise(mut self, raise: PlaneWaveRaise) -> Self {
        self.kernel.plane_wave_raise = raise;
        if self.kernel.m2l == HelmholtzM2l::PlaneWave || self.kernel.auto_takes_plane_waves() {
            self.select_tables();
        }
        self
    }

    /// Which operators of a raised level run at p_w
    /// ([`with_plane_wave_raise`](Self::with_plane_wave_raise)).
    pub fn plane_wave_raise(&self) -> PlaneWaveRaise {
        self.kernel.plane_wave_raise
    }

    /// The waves per direction every rule prices on `level`: [`plane_wave_waves`](Self::plane_wave_waves)'s,
    /// but the full count on a halved Yukawa level (Helmholtz CH2.1d3d, group D's decision 8).
    fn priced_waves(&self, level: usize) -> usize {
        let kernel = &self.kernel;
        match kernel.plane_wave_level(level) {
            Some(l) => l.tables().blocks().iter().map(|b| b.full).sum(),
            None => kernel.wave_left_out(level).map_or(0, |precision| {
                let mut levels = vec![None; level + 1];
                levels[level] = Some(precision);
                let parts = PoolParts(self.execution.pool.as_deref());
                kernel.wave_counts(kernel.tables.k_hat(0), &levels, &parts)[level]
            }),
        }
    }

    /// The waves per direction of `level`, Σₖ Nₖ of its quadrature, under
    /// [`HelmholtzM2l::PlaneWave`] (or [`HelmholtzM2l::Auto`] with waves); 0 where the level
    /// runs another M2L; on a halved Yukawa level the values run (Helmholtz CH2.1d3d).
    ///
    /// On a level left without its tables (no V pair on any rank, Helmholtz CH8.5) the count is
    /// its quadrature's, built on the first call and kept (Helmholtz CH4.7b1a: never in the build).
    pub fn plane_wave_waves(&self, level: usize) -> usize {
        let kernel = &self.kernel;
        match kernel.plane_wave_level(level) {
            Some(l) => l.tables().wave_len() / 2,
            None => kernel.wave_left_out(level).map_or(0, |precision| {
                let mut levels = vec![None; level + 1];
                levels[level] = Some(precision);
                let parts = PoolParts(self.execution.pool.as_deref());
                let full = kernel.wave_counts(kernel.tables.k_hat(0), &levels, &parts)[level];
                // The values a halved Yukawa level would run (Helmholtz CH2.1d3d).
                if kernel.wave_halving && kernel.yukawa() {
                    let kappa = level_kappa(kernel.tables.k_hat(0), level);
                    let cache = kernel.wave_counts.lock().expect("the wave counts' lock");
                    cache[&(kappa.re.to_bits(), kappa.im.to_bits(), precision)].halved_wave_count()
                } else {
                    full
                }
            }),
        }
    }

    /// Per level, whether the operator's cache of wave counts holds a count of the level's κ_l
    /// (Helmholtz CH4.7b1a): which levels' quadratures were built for their counts. A test hook:
    /// the build counts no level left without its tables.
    #[doc(hidden)]
    pub fn counted_wave_levels(&self) -> Vec<bool> {
        let kernel = &self.kernel;
        let k_root = kernel.tables.k_hat(0);
        let cache = kernel.wave_counts.lock().expect("the wave counts' lock");
        (0..self.nlevels())
            .map(|l| {
                let kappa = level_kappa(k_root, l);
                let key = (kappa.re.to_bits(), kappa.im.to_bits());
                cache.keys().any(|&(re, im, _)| (re, im) == key)
            })
            .collect()
    }

    /// The precision of `level`'s quadrature under [`HelmholtzM2l::PlaneWave`] (or
    /// [`HelmholtzM2l::Auto`] with waves), `None` where the level runs another M2L.
    pub fn plane_wave_precision(&self, level: usize) -> Option<Precision> {
        let kernel = &self.kernel;
        match kernel.plane_wave_level(level) {
            Some(l) => Some(l.precision()),
            None => kernel.wave_left_out(level),
        }
    }

    /// Sizes the buffers of the exponential M2L's level call for levels of `boxes[l]` boxes
    /// (each level's own and ghost boxes), so that no level call grows them; nothing unless
    /// a level has waves ([`HelmholtzM2l::PlaneWave`], or [`HelmholtzM2l::Auto`] with
    /// waves) and its tables (not a level without V pairs, Helmholtz CH8.5).
    /// `HelmholtzFmmBuilder` sizes them from the plan, after the bound
    /// ([`with_plane_wave_buffer`](Self::with_plane_wave_buffer)): sized before it, the
    /// buffer holds every box of the largest level until the bound is set.
    pub fn with_plane_wave_boxes(mut self, boxes: &[usize]) -> Self {
        self.plane_buffer.level_boxes = boxes.to_vec();
        self.plane_buffer.size(
            self.kernel.plane_waves.as_ref(),
            self.kernel.multipole_columns().1,
        );
        self
    }

    /// Bounds the waves buffer of the exponential M2L's level call at `bytes` (`None`: every
    /// box of a level, the default). A level call then runs by chunks of whole parents whose
    /// sources' waves fit the bound, at least [`MIN_BUFFER_BOXES`] boxes of each level
    /// ("M2L" in the module documentation); the output is the same at every bound.
    /// `HelmholtzFmmBuilder` sets it from its node budget
    /// (`HelmholtzTuning::plane_wave_budget`).
    pub fn with_plane_wave_buffer(mut self, bytes: Option<usize>) -> Self {
        self.plane_buffer.budget.bound = bytes;
        self.plane_buffer.size(
            self.kernel.plane_waves.as_ref(),
            self.kernel.multipole_columns().1,
        );
        self
    }

    /// Splits the exponential M2L's merge and shift over the pool by `split` (default
    /// [`PlaneWaveSplit::Auto`]; Helmholtz CH6.2f). The output is the same bit for bit under
    /// every setting.
    pub fn with_plane_wave_split(mut self, split: PlaneWaveSplit) -> Self {
        self.plane_buffer.split = split;
        self
    }

    /// How merge and shift splits over the pool
    /// ([`with_plane_wave_split`](Self::with_plane_wave_split)).
    pub fn plane_wave_split(&self) -> PlaneWaveSplit {
        self.plane_buffer.split
    }

    /// The waves buffer's byte bound ([`with_plane_wave_buffer`](Self::with_plane_wave_buffer)).
    pub fn plane_wave_buffer(&self) -> Option<usize> {
        self.plane_buffer.budget.bound
    }

    /// The bytes of the waves buffer as sized (part of
    /// [`plane_wave_bytes`](Self::plane_wave_bytes)), for the levels with waves and V pairs
    /// (Helmholtz CH8.5).
    pub fn plane_wave_buffer_bytes(&self) -> usize {
        self.plane_buffer.wave_bytes()
    }

    /// The most bytes the waves buffer held since the operator was built: at least
    /// [`plane_wave_buffer_bytes`](Self::plane_wave_buffer_bytes), more if it was sized for
    /// the plan's boxes before its bound was set (Helmholtz CH4.0c).
    pub fn plane_wave_buffer_peak_bytes(&self) -> usize {
        self.plane_buffer.budget.peak
    }

    /// The levels whose exponential M2L tables were built on a quadrature the operator had already
    /// counted (for Yukawa's cost model under Auto, the form choice on the build, the assigned
    /// `Global` locals' weights, or the builder's raised price) rather than counting its nodes again
    /// (Helmholtz CH4.7b2c), ascending; empty before the tables are built.
    pub fn plane_wave_counted_levels(&self) -> Vec<usize> {
        self.kernel
            .plane_waves
            .as_ref()
            .map_or_else(Vec::new, |m2l| {
                (0..self.nlevels())
                    .filter(|&l| m2l.took_counted_quadrature(l))
                    .collect()
            })
    }

    /// The counts of the exponential M2L's level calls since its tables were last chosen:
    /// level calls, chunks and the waves computed ([`PlaneWaveCounts`]).
    pub fn plane_wave_counts(&self) -> PlaneWaveCounts {
        self.plane_buffer.counts
    }

    /// True if the level call of `kind` on `level` does no work: a pruned level (the
    /// parents' for L2L, module documentation "Pruning"), M2M into and L2L out of a level above
    /// the first far level (Helmholtz CH8.3), or under the level calls (not
    /// `pairs`, the pair bodies) an M2L an override leaves out (Helmholtz CH2.3f1). The
    /// timing wrapper neither times nor counts it (Helmholtz CHA.7c).
    pub(crate) fn skips(&self, kind: OperatorKind, level: usize, pairs: bool) -> bool {
        match kind {
            OperatorKind::P2p => false,
            OperatorKind::M2l => {
                self.kernel.pruned(level) || (!pairs && self.kernel.m2l_off(level))
            }
            // The parents' level; above the first far level too (Helmholtz CH8.3).
            OperatorKind::M2m => !self.kernel.translates(level),
            OperatorKind::L2l => !self.kernel.translates(level - 1),
            OperatorKind::P2m | OperatorKind::P2l | OperatorKind::L2p => self.kernel.pruned(level),
            // The W sources' level, the next (Helmholtz CH2.3g: a pruned level may hold leaves,
            // whose W sources lie at least w_{l+1} away).
            OperatorKind::M2p => self.kernel.pruned(level + 1),
        }
    }

    /// The wall time of the exponential M2L's two passes on each level since the tables were
    /// last chosen (Helmholtz CH6.2d): one entry per level, zero where no level call ran merge
    /// and shift; within the level's M2L time
    /// ([`HelmholtzFmm::kind_timings`](crate::helmholtz::HelmholtzFmm::kind_timings)). This
    /// rank's, on the calling thread's clock.
    pub fn plane_wave_times(&self) -> &[PlaneWaveTimes] {
        &self.plane_wave_times
    }

    /// Numerical wave table bytes allocated on this rank, excluding indices,
    /// scratch, evaluation buffers and any separate store entries (CONVENTIONS §3.15).
    #[doc(hidden)]
    pub fn plane_wave_table_bytes_on_rank(&self) -> usize {
        self.kernel
            .plane_waves
            .as_ref()
            .map_or(0, PlaneWaveM2l::bytes_on_rank)
    }

    /// The bytes the exponential M2L holds: its tables, the level call's buffers (the waves,
    /// a position per box and the chunk's sources) and every scratch set's buffers (0 unless
    /// a level has waves, under [`HelmholtzM2l::PlaneWave`] or [`HelmholtzM2l::Auto`], and a V
    /// pair on some rank: Helmholtz CH8.5).
    pub fn plane_wave_bytes(&self) -> usize {
        let tables = self
            .kernel
            .plane_waves
            .as_ref()
            .map_or(0, PlaneWaveM2l::bytes);
        let scratch: usize = self
            .execution
            .scratch
            .iter()
            .filter_map(|s| s.lock().ok()?.plane.as_ref().map(PlaneScratch::bytes))
            .sum();
        tables + self.plane_buffer.bytes() + scratch
    }

    /// Builds the M2L tables of the setting, the budget and (under Auto) the crossover, and
    /// the scratch sized for them; under [`HelmholtzM2l::PlaneWave`]'s rule and under
    /// [`HelmholtzM2l::Auto`] with a tolerance below 10⁻⁶, the RCR tables at the raised degrees
    /// of the levels with waves (Helmholtz CH6.1g, CH6.1h) and of those the diagonal form's time
    /// rule took from them (Helmholtz CH4.3b2a), or again at the degrees given where an earlier
    /// setting raised them.
    fn select_tables(&mut self) {
        self.select_tables_on(None);
    }

    /// [`select_tables`](Self::select_tables), with the matrix families' tables (Helmholtz CH8.0b),
    /// the diagonal form's (Helmholtz CH8.0c1) and the RCR tables (Helmholtz CH8.0c3) one copy per
    /// node where `node` is given (`node_tables`): collective over the node.
    fn select_tables_on(&mut self, node: Option<&Node>) {
        self.select_tables_on_checked(node, true);
    }

    fn select_tables_on_checked(&mut self, node: Option<&Node>, check_range: bool) {
        if !S::BUILT {
            return;
        }
        // The node's signatures were assigned for the levels chosen before (Helmholtz CH8.0c2a):
        // dropped, a collective over the node, as the shared tables (every rank of the node calls
        // the same setters).
        self.node_signatures = None;
        let parts = PoolParts(self.execution.pool.as_deref());
        let kernel = &mut self.kernel;
        let timings = &mut self.table_timings;
        // The degrees as run and the levels with waves (`level_degrees`; Yukawa's Auto by its own
        // constants since Helmholtz CH2.1d3a).
        let level_degrees = kernel.level_degrees(&parts);
        // The range of the RCR tables (Helmholtz CH2.3b, CH7.7): the builder refused it before any
        // table was built (`check_range`); an operator's own setters rebuilding past it stop here.
        if check_range && let Err(error) = kernel.range(&level_degrees, &parts) {
            panic!("{error}");
        }
        let LevelDegrees {
            forced_rcr,
            mut classes_off,
            precisions,
            from_waves,
            yukawa_choices,
            degrees,
            translation,
            ..
        } = level_degrees;
        let translation = &translation;
        let k_root = kernel.tables.k_hat(0);
        // Every table build below, the families' and the RCR tables', is one build of the store's
        // least-recently-used order, which evicts once, at its end (Helmholtz CH2.2c): a call's new
        // parts never evict parts that a later call of this operator reads.
        let table_store = kernel.table_store.clone();
        let store_build = table_store.as_deref().map(TableStore::begin_build);
        // Each level's M2L first (Helmholtz CH4.0h), so that the RCR tables store their
        // M2L blocks for the levels whose M2L reads them alone.
        let clock = Instant::now();
        let store = kernel.table_store.as_deref();
        // The levels with waves but no V pair on any rank take no tables, and so no buffer or
        // scratch (Helmholtz CH8.5): their level calls have no pair. They keep the choice: the
        // degrees, the RCR tables at them and the other families' levels read `precisions`.
        let (built, left_out) = kernel.split_waves(precisions.as_deref());
        kernel.waves_left_out = left_out;
        // Check the selection before any rank can skip a wave collective.
        // A rank-local Yukawa halving override can require a different layout.
        let wave_node = node.filter(|node| {
            node_tables::same_waves(
                node,
                k_root,
                &degrees,
                built.as_deref(),
                kernel.wave_halving,
            )
        });
        kernel.plane_waves = built.as_ref().map(|precisions| {
            let build = || {
                let counted = kernel.counted_quadratures(k_root, precisions);
                PlaneWaveM2l::build(
                    k_root,
                    &degrees,
                    precisions,
                    RHO_MAX,
                    &counted,
                    kernel.wave_halving,
                    &parts,
                    store,
                )
            };
            match wave_node {
                Some(node) => node_tables::waves_per_node(
                    node,
                    k_root,
                    &degrees,
                    precisions,
                    kernel.wave_halving,
                    build,
                ),
                None => build(),
            }
        });
        kernel.plane_wave_report = kernel.plane_waves.as_ref().map_or_else(
            || TableBuild {
                levels: vec![Default::default(); degrees.len()],
                store_bytes: None,
            },
            |m2l| m2l.build_report().clone(),
        );
        // Even a reader has a local store, which can hold other operators.
        kernel.plane_wave_report.store_bytes = store.map(TableStore::bytes);
        // No level with waves: nothing to hold.
        kernel.plane_waves = kernel
            .plane_waves
            .take()
            .filter(|m2l| (0..m2l.nlevels()).any(|l| m2l.level(l).is_some()));
        timings.plane_waves += clock.elapsed();
        let clock = Instant::now();
        // Each family's levels (`matrix_levels`, shared with `planned_m2l`).
        let MatrixLevels {
            dense: dense_levels,
            classes: class_levels,
            batched: batched_levels,
        } = kernel.matrix_levels(&degrees, &precisions, &from_waves, &forced_rcr);
        // Under `NodeTables::PerNode` the node's leader builds each family and every rank of the
        // node reads it (Helmholtz CH8.0b); the levels are agreed, so every rank makes the same
        // windows in this order.
        kernel.dense = dense_levels.map(|levels| {
            let build = || DenseM2l::build(k_root, &degrees, &levels, &parts, store);
            match node {
                Some(node) => node_tables::per_node(node, k_root, &degrees, &levels, build),
                None => build(),
            }
        });
        kernel.classes = class_levels.map(|levels| {
            let build = || ClassM2l::build(k_root, &degrees, &levels, &parts, store);
            match node {
                Some(node) => node_tables::per_node(node, k_root, &degrees, &levels, build),
                None => build(),
            }
        });
        kernel.batched = batched_levels.map(|levels| {
            let build = || BatchedM2l::build(k_root, &degrees, &levels, &parts, store);
            match node {
                Some(node) => node_tables::per_node(node, k_root, &degrees, &levels, build),
                None => build(),
            }
        });
        timings.matrices += clock.elapsed();
        // One family at most builds matrices under a setting; their sum per level.
        let mut matrix_report = TableBuild {
            levels: vec![Default::default(); degrees.len()],
            store_bytes: store.map(TableStore::bytes),
        };
        let reports = [
            kernel.dense.as_ref().map(DenseM2l::build_report),
            kernel.classes.as_ref().map(ClassM2l::build_report),
            kernel.batched.as_ref().map(BatchedM2l::build_report),
        ];
        for report in reports.into_iter().flatten() {
            for (sum, level) in matrix_report.levels.iter_mut().zip(&report.levels) {
                sum.built += level.built;
                sum.reused += level.reused;
                sum.seconds += level.seconds;
                sum.bytes += level.bytes;
            }
        }
        kernel.matrix_report = matrix_report;
        kernel.from_waves = from_waves;
        kernel.yukawa_choices = yukawa_choices;
        // The levels whose M2L is RCR's under the setting (not those with waves, tables or none).
        let rcr: Vec<bool> = (0..degrees.len())
            .map(|l| {
                l >= 2
                    && kernel.plane_wave_level(l).is_none()
                    && kernel.wave_left_out(l).is_none()
                    && !kernel.dense.as_ref().is_some_and(|d| d.is_dense(l))
                    && !kernel.classes.as_ref().is_some_and(|c| c.is_class(l))
                    && kernel.batched(l).is_none()
            })
            .collect();
        // The diagonal form on the RCR levels where the rule takes some class (Helmholtz
        // CH4.2b1), before the RCR tables (Helmholtz CH2.2b1): it reads only each level's
        // k̂_l, which every build of the tables forms alike from k̂₀.
        let clock = Instant::now();
        let chosen = kernel.choose_diagonal(&degrees, &rcr, &forced_rcr, &mut classes_off);
        // Under `NodeTables::PerNode` the node's ranks each build a share of the chosen levels'
        // tables (Helmholtz CH8.0c2b; the leader alone under `tables_by_leader`, CH8.0c1) and every
        // rank of the node reads them; the choice is agreed, so every rank makes the same buffers
        // and windows. With no level chosen there is none, on every rank alike.
        let settings = &kernel.diagonal_settings;
        let store = kernel.table_store.as_deref();
        kernel.diagonal = match node {
            Some(node) => node_tables::diagonal_per_node(node, &chosen, settings, &parts, store),
            None => diagonal::build_levels(&chosen, settings, &parts, store),
        };
        timings.diagonal += clock.elapsed();
        kernel.diagonal_report = TableBuild {
            levels: kernel
                .diagonal
                .iter()
                .map(|d| d.as_ref().map(|d| d.report.clone()).unwrap_or_default())
                .collect(),
            store_bytes: kernel.table_store.as_ref().map(|store| store.bytes()),
        };
        // The levels with an RCR pair (Helmholtz CH2.2b1): an RCR level that the diagonal form
        // does not take whole. Only they read RCR's M2L tables and blocks (the pair body's
        // dispatch in `Kernel::m2l`, the level call's in `FmmOperator::m2l`, and the diagonal
        // level call's RCR pairs, the offsets outside its classes), so only they get them; with the test hook every level from 2 gets M2L
        // tables, and every RCR level may store blocks.
        let everywhere = kernel.m2l_tables_everywhere;
        let read: Vec<bool> = (0..degrees.len())
            .map(|l| {
                rcr[l]
                    && !kernel.pruned(l)
                    && !kernel.v_free(l)
                    && kernel.diagonal_level(l).is_none_or(|diagonal| {
                        (0..M2L_OFFSET_COUNT).any(|d| !diagonal.m2l.has_offset(d))
                    })
            })
            .collect();
        let m2l_levels: Vec<bool> = if everywhere {
            (0..degrees.len()).map(|l| l >= 2).collect()
        } else {
            read.clone()
        };
        let block_levels = if everywhere { &rcr } else { &read };
        // The level pairs translated: from the first far level, not on a pruned level (Helmholtz
        // CH8.3); every pair under the test hook.
        let nlevels = degrees.len();
        let translated: Vec<bool> = (0..nlevels).map(|l| kernel.translation_built(l)).collect();
        let clock = Instant::now();
        let tables = &mut kernel.tables;
        // Under `NodeTables::PerNode` the node's ranks each build a share of the RCR tables and
        // every rank reads them from one window (Helmholtz CH8.0c3), always a full build; a later
        // private build of tables a window holds builds them again in full, every rank of the node
        // alike (the old tables, and their window, dropped on the assignment).
        if node.is_some()
            || tables.is_held()
            || !tables.has_translations()
            || (0..nlevels).any(|l| {
                tables.m2l_degree(l) != degrees[l]
                    || tables.degree(l) != translation[l]
                    || tables.has_m2l(l) != m2l_levels[l]
                    || tables.has_translation(l) != (translated[l] && l + 1 < nlevels)
            })
        {
            let choice = TableChoice {
                m2l_degrees: Some(&degrees),
                translation_levels: Some(&translated),
                m2l_levels: Some(&m2l_levels),
                block_levels: Some(block_levels),
                ..TableChoice::new(kernel.block_budget)
            };
            let store = kernel.table_store.as_deref();
            *tables = match node {
                Some(node) => {
                    node_tables::rcr_per_node(node, k_root, translation, &choice, &parts, store)
                }
                None => HelmholtzTables::build(k_root, translation, &choice, &parts, store),
            };
        } else {
            tables.set_m2l_blocks(
                block_levels,
                kernel.block_budget,
                &parts,
                kernel.table_store.as_deref(),
            );
        }
        timings.rcr += clock.elapsed();
        drop(store_build);
        kernel.table_store_bytes = table_store.as_deref().map(TableStore::bytes);
        self.diagonal_buffer.size(
            &kernel.diagonal,
            &kernel.diagonal_settings,
            kernel.densities.vectors(),
        );
        self.plane_buffer
            .size(kernel.plane_waves.as_ref(), kernel.multipole_columns().1);
        self.plane_buffer.counts = PlaneWaveCounts::default();
        self.rcr_buffer.counts = RcrCounts::default();
        self.plane_wave_times.fill(PlaneWaveTimes::default());
        // The class scratch, the batched columns and the exponential M2L's buffers are sized
        // by their tables' largest level.
        self.make_scratch_sets();
        self.size_rcr_buffer();
    }

    /// One scratch set per thread of the pool, made on its threads (Helmholtz CH4.0h; no value
    /// depends on which), the old sets dropped first: at p = 135 a set holds about 27 MB.
    fn make_scratch_sets(&mut self) {
        let parts = PoolParts(self.execution.pool.as_deref());
        let clock = Instant::now();
        let kernel = &self.kernel;
        let n = self
            .execution
            .pool
            .as_ref()
            .map_or(1, |pool| pool.current_num_threads().max(1));
        self.execution.scratch.clear();
        self.execution.scratch = parts.map(n, &|_| Mutex::new(Scratch::new(kernel)));
        self.table_timings.scratch += clock.elapsed();
    }

    /// Sizes the Rotation M2L's buffer for the plan's levels that run by pairs on the
    /// pool's threads ([`with_rcr_levels`](Self::with_rcr_levels)); nothing while the
    /// tables are unbuilt.
    fn size_rcr_buffer(&mut self) {
        if !S::BUILT {
            return;
        }
        let threads = match (&self.execution.pool, self.execution.serial) {
            (Some(_), false) => self.execution.scratch.len(),
            _ => 1,
        };
        let m = self.kernel.local_columns().1;
        let rotation: Vec<bool> = (0..self.kernel.tables.nlevels())
            .map(|l| {
                self.m2l_on(l) == HelmholtzM2l::Rotation
                    && self.kernel.diagonal_level(l).is_none()
                    && !self.kernel.pruned(l)
            })
            .collect();
        let tables = &self.kernel.tables;
        self.rcr_buffer.size(
            threads,
            |l| rotation.get(l).copied().unwrap_or(false),
            |l| tables.m2l_degree(l),
            |l| tables.m2l_contribution_len(l, m),
        );
    }

    /// Splits the Rotation (RCR) M2L's level calls over the pool by `split` (default
    /// [`RcrSplit::Auto`]; Helmholtz CH4.0i; module documentation, "Execution"). The output
    /// is the same bit for bit under every setting.
    pub fn with_rcr_split(mut self, split: RcrSplit) -> Self {
        self.rcr_buffer.split = split;
        self.size_rcr_buffer();
        self
    }

    /// How the Rotation M2L's level calls split over the pool
    /// ([`with_rcr_split`](Self::with_rcr_split)).
    pub fn rcr_split(&self) -> RcrSplit {
        self.rcr_buffer.split
    }

    /// Bounds the buffer of the Rotation M2L's contributions by pairs at `bytes` (default
    /// [`DEFAULT_RCR_BUFFER`]; `None`: every pair of a level): a level call by pairs then
    /// runs by chunks of pairs whose contributions fit, at least one pair per thread. The
    /// output is the same at every bound. `HelmholtzFmmBuilder` sets it from its node budget
    /// (`HelmholtzTuning::rcr_budget`) and sizes it from the plan
    /// ([`with_rcr_levels`](Self::with_rcr_levels)); without the plan's levels the first level
    /// call by pairs of a level grows it, up to the bound.
    pub fn with_rcr_buffer(mut self, bytes: Option<usize>) -> Self {
        self.rcr_buffer.budget.bound = bytes;
        self.size_rcr_buffer();
        self
    }

    /// The byte bound of the Rotation M2L's buffer ([`with_rcr_buffer`](Self::with_rcr_buffer)).
    pub fn rcr_buffer(&self) -> Option<usize> {
        self.rcr_buffer.budget.bound
    }

    /// Sizes the Rotation M2L's buffer for levels of `levels[l]` = (V pairs, targets with a
    /// V row) on this rank, so that no level call by pairs grows it. `HelmholtzFmmBuilder`
    /// counts them in the plan.
    pub fn with_rcr_levels(mut self, levels: &[(usize, usize)]) -> Self {
        self.rcr_buffer.levels = levels.to_vec();
        self.size_rcr_buffer();
        self
    }

    /// The bytes of the Rotation M2L's buffer as sized.
    pub fn rcr_buffer_bytes(&self) -> usize {
        self.rcr_buffer.bytes()
    }

    /// The most bytes the Rotation M2L's buffer held since the operator was built.
    pub fn rcr_buffer_peak_bytes(&self) -> usize {
        self.rcr_buffer.budget.peak
    }

    /// The counts of the Rotation M2L's level calls by pairs since its M2L was last chosen
    /// ([`RcrCounts`]).
    pub fn rcr_counts(&self) -> &RcrCounts {
        &self.rcr_buffer.counts
    }

    /// Runs the M2L of the levels whose M2L is RCR's by the diagonal form where its rule takes
    /// an offset class (Helmholtz CH4.2b1; module documentation, "M2L"; default
    /// [`HelmholtzDiagonal::Off`]): each class with E(l, c) ≤ θ ε
    /// ([`diagonal_rule_classes`]) on the diagonal form, RCR on the others. The tables are
    /// chosen again.
    ///
    /// # Panics
    ///
    /// If [`HelmholtzDiagonal::Tolerance`] names ε ≤ 0 or NaN.
    pub fn with_diagonal(mut self, choice: HelmholtzDiagonal) -> Self {
        if let HelmholtzDiagonal::Tolerance(epsilon) = choice {
            assert!(
                epsilon > 0.0,
                "the diagonal form's tolerance {epsilon} is not positive"
            );
        }
        self.kernel.diagonal_settings.choice = choice;
        self.select_tables();
        self
    }

    /// The diagonal M2L's setting ([`with_diagonal`](Self::with_diagonal)).
    pub fn diagonal(&self) -> HelmholtzDiagonal {
        self.kernel.diagonal_settings.choice
    }

    /// Runs the levels the overrides name at their degree or M2L in place of the setting's
    /// (Helmholtz CH4.4b; [`M2lOverride`], a measurement setting; default none), before or
    /// after the other settings: the tables are chosen again. An override of a level beyond
    /// the tree is ignored.
    ///
    /// # Panics
    ///
    /// If [`M2lOverride::check`] refuses the list.
    pub fn with_m2l_overrides(mut self, overrides: Vec<M2lOverride>) -> Self {
        if let Err(error) = M2lOverride::check(&overrides) {
            panic!("{error}");
        }
        if self.kernel.overrides != overrides {
            self.kernel.overrides = overrides;
            self.select_tables();
        }
        self
    }

    /// The overrides ([`with_m2l_overrides`](Self::with_m2l_overrides)).
    pub fn m2l_overrides(&self) -> &[M2lOverride] {
        &self.kernel.overrides
    }

    /// Builds the diagonal form's transfer functions by `build` (Helmholtz CH4.2c2; default
    /// [`DEFAULT_DIAGONAL_BUILD`], interpolated): the rule then reads that build's constants
    /// ([`diagonal_rule_classes`]; C_T = 0.15 direct, 0.23 interpolated, in f64), so the
    /// interpolated build may take fewer classes at a tolerance. The tables are chosen again.
    pub fn with_diagonal_build(mut self, build: TransferBuild) -> Self {
        self.kernel.diagonal_settings.build = build;
        self.select_tables();
        self
    }

    /// The diagonal form's build of the transfer functions
    /// ([`with_diagonal_build`](Self::with_diagonal_build)).
    pub fn diagonal_build(&self) -> TransferBuild {
        self.kernel.diagonal_settings.build
    }

    /// Reads the diagonal form's bound in f64 with the damping factor `damping` (Helmholtz CH5.1c2;
    /// default [`DEFAULT_DIAGONAL_DAMPING`], S6's e^{Im(k)(|t| + 2a)}): the rule's classes are those of
    /// [`diagonal_rule_classes`] with it, so `DampingFactor::RADII` (e^{Im(k) 2a}) may take more classes
    /// on a damped level; f32 reads S6's whatever is named, and real k is the same under every factor.
    /// The tables are chosen again.
    pub fn with_diagonal_damping(mut self, damping: DampingFactor) -> Self {
        self.kernel.diagonal_settings.damping = damping;
        self.select_tables();
        self
    }

    /// The diagonal form's damping factor in f64
    /// ([`with_diagonal_damping`](Self::with_diagonal_damping)).
    pub fn diagonal_damping(&self) -> DampingFactor {
        self.kernel.diagonal_settings.damping
    }

    /// Tests the diagonal form's classes on each level at `tolerance` (Helmholtz CH5.4b1;
    /// [`DiagonalTolerance`]; the operator's default [`DiagonalTolerance::Fmm`], the FMM's ε on every
    /// level; `HelmholtzFmmBuilder`'s [`DiagonalTolerance::Level`], Helmholtz CH5.4b2):
    /// under [`DiagonalTolerance::Level`] at the level's tolerance of the degree rule's term (the
    /// waves' before their floor), on complex k the
    /// complex-k term's ε_l, so a damped level may take fewer classes. Real k is the same under
    /// both. The tables are chosen again.
    pub fn with_diagonal_tolerance(mut self, tolerance: DiagonalTolerance) -> Self {
        self.kernel.diagonal_settings.tolerance = tolerance;
        self.select_tables();
        self
    }

    /// The tolerance the diagonal form's classes are tested at
    /// ([`with_diagonal_tolerance`](Self::with_diagonal_tolerance)).
    pub fn diagonal_tolerance(&self) -> DiagonalTolerance {
        self.kernel.diagonal_settings.tolerance
    }

    /// Bounds the scratch of a diagonal level call on this rank at `bytes` (`None`, the
    /// operator's default: no bound): a level takes the diagonal form only where
    /// `tetraleaf_tables::helmholtz::diagonal::scratch_shape` of its degree, its sources'
    /// signatures (the counts of [`with_diagonal_sources`](Self::with_diagonal_sources) times
    /// the vectors) and a chunk of accumulators fits, else RCR (the whole-level fallback;
    /// without the counts no level falls back). `HelmholtzFmmBuilder` passes
    /// `DEFAULT_SIGNATURE_NODE_BUDGET` over the ranks per node. The tables are chosen again.
    pub fn with_diagonal_budget(mut self, bytes: Option<usize>) -> Self {
        self.kernel.diagonal_settings.budget = bytes;
        self.select_tables();
        self
    }

    /// The diagonal level call's scratch bound
    /// ([`with_diagonal_budget`](Self::with_diagonal_budget)).
    pub fn diagonal_budget(&self) -> Option<usize> {
        self.kernel.diagonal_settings.budget
    }

    /// Counts a diagonal level's conversions once per node, against `bytes` (Helmholtz CH8.0c1;
    /// `None`, the operator's default: in each rank's scratch, against
    /// [`with_diagonal_budget`](Self::with_diagonal_budget)'s bound): a level then takes the form
    /// only where its conversions fit `bytes` and the rest of its scratch (the threads', the
    /// sources' signatures, a chunk of accumulators) fits the rank's bound. `HelmholtzFmmBuilder`
    /// passes the signature budget per node, undivided, under `NodeTables::PerNode`, whose tables
    /// hold the conversions once per node ([`build_tables_on_node`](Self::build_tables_on_node)).
    /// Set it only for tables built per node: with [`build_tables`](Self::build_tables) every rank
    /// holds its own conversions, which the setting would leave uncounted. At one rank per node the
    /// rule is looser than the per-rank check (the conversions and the rest each within a budget,
    /// not their sum; decided at Helmholtz CH8.0c1's plan). The tables are chosen again.
    pub fn with_diagonal_tables_budget(mut self, bytes: Option<usize>) -> Self {
        self.kernel.diagonal_settings.tables_budget = bytes;
        self.select_tables();
        self
    }

    /// The bytes a diagonal level's conversions are counted against once per node
    /// ([`with_diagonal_tables_budget`](Self::with_diagonal_tables_budget)).
    pub fn diagonal_tables_budget(&self) -> Option<usize> {
        self.kernel.diagonal_settings.tables_budget
    }

    /// Gives the diagonal form each level's distinct V sources (own and ghost boxes), the
    /// largest count over the ranks, which the budget's fallback reads and the buffer is sized
    /// for, so that every rank takes the same levels (proposal §2, constraints 2 and 9; a level
    /// of count 0 has no V pairs on any rank and takes no tables: neither the form's nor, since
    /// Helmholtz CH8.5, the exponential M2L's, its buffer or scratch; such a level's M2L level
    /// call then runs nothing, and panics if the plan gives it a V pair). `HelmholtzFmmBuilder`
    /// counts them in its plan and agrees them (all-reduce max). The tables are chosen again.
    pub fn with_diagonal_sources(mut self, sources: Option<Vec<usize>>) -> Self {
        self.kernel.diagonal_settings.sources = sources;
        self.select_tables();
        self
    }

    /// Gives the diagonal form each level's distinct V sources over the node's ranks, the node's
    /// union by key, the largest over the nodes (Helmholtz CH8.0c2a; `None`, the operator's default:
    /// each rank's own sources in its scratch). With
    /// [`with_diagonal_tables_budget`](Self::with_diagonal_tables_budget) a level then takes the form
    /// only where its conversions and the union's signatures fit the node's bytes together and the
    /// threads' scratch and a chunk of accumulators fit the rank's bound. `HelmholtzFmmBuilder`
    /// passes it under `NodeTables::PerNode`, whose level calls form each source's signature once
    /// per node. Set it only where the signatures are formed per node: otherwise every rank holds its
    /// own, which the setting would leave uncounted. The tables are chosen again.
    pub fn with_diagonal_node_sources(mut self, sources: Option<Vec<usize>>) -> Self {
        self.kernel.diagonal_settings.node_sources = sources;
        self.select_tables();
        self
    }

    /// Whether the diagonal level calls will read signatures formed once per node (Helmholtz CH8.0c2a):
    /// then the rank's own store of source signatures is not sized with the tables. Set by
    /// `HelmholtzFmmBuilder` before the tables where it forms them per node; without the node's
    /// signatures attached a level call grows its own store once, as without source counts.
    pub(in crate::helmholtz) fn with_signatures_per_node(mut self, on: bool) -> Self {
        self.kernel.diagonal_settings.signatures_per_node = on;
        self
    }

    /// Under [`build_tables_on_node`](Self::build_tables_on_node), whether the node's leader alone
    /// builds the diagonal form's tables (Helmholtz CH8.0c1's fill), rather than every rank of the node
    /// a share of them (Helmholtz CH8.0c2b, the default): a measurement setting, never a rule, which
    /// changes no table bit and no level. It takes effect at the next build on the node; every rank of
    /// the node sets it alike (`HelmholtzFmmBuilder` agrees it).
    #[doc(hidden)]
    pub fn with_diagonal_tables_by_leader(mut self, by_leader: bool) -> Self {
        self.kernel.diagonal_settings.tables_by_leader = by_leader;
        self
    }

    /// The node's sources per level ([`with_diagonal_node_sources`](Self::with_diagonal_node_sources)).
    pub fn diagonal_node_sources(&self) -> Option<&[usize]> {
        self.kernel.diagonal_settings.node_sources.as_deref()
    }

    /// Names the width of the diagonal level call's chunks of targets (`None`, the default:
    /// [`diagonal_chunk_targets`] of the level's boxes and the pool's threads), for the tests;
    /// no bit depends on it. The scratch is sized again.
    ///
    /// # Panics
    ///
    /// If the width is 0.
    pub fn with_diagonal_chunk(mut self, chunk: Option<usize>) -> Self {
        assert_ne!(chunk, Some(0), "a chunk holds at least one target");
        self.kernel.diagonal_settings.chunk = chunk;
        self.select_tables();
        self
    }

    /// Names the time rule's costs ([`HelmholtzDiagonal::Auto`]; `None`, the default: those
    /// of the column kernel's ISA, [`diagonal_costs`]). `HelmholtzFmmBuilder` agrees them over
    /// the ranks (all-reduce max), so that ranks of different ISAs choose the same levels
    /// (constraints 2 and 9; Helmholtz CH4.3b1). The tables are chosen again.
    pub fn with_diagonal_costs(self, costs: Option<DiagonalCosts>) -> Self {
        self.with_agreed_costs(costs.map(|c| {
            let [a, b] = c.plane_wave;
            (c, [0.0, a, b])
        }))
    }

    pub(super) fn with_agreed_costs(mut self, costs: Option<(DiagonalCosts, [f64; 3])>) -> Self {
        self.kernel.diagonal_settings.costs = costs;
        self.select_tables();
        self
    }

    /// Validation hook for the time rule's wave price, including levels taken from waves.
    #[doc(hidden)]
    pub fn modelled_wave_costs(&self, level: usize, p_w: usize) -> DiagonalCosts {
        let precision = self.plane_wave_precision(level).or_else(|| {
            self.plane_wave_tolerance(level)
                .and_then(precision_for_tolerance)
        });
        self.kernel.wave_costs(p_w, precision)
    }

    /// The time rule's base costs, before the high-precision wave substitution
    /// ([`with_diagonal_costs`](Self::with_diagonal_costs)).
    pub fn diagonal_costs(&self) -> DiagonalCosts {
        self.kernel.diagonal_costs()
    }

    /// Names the cost model of [`HelmholtzM2l::Auto`]'s waves on Yukawa (Helmholtz CH2.1d3b;
    /// `None`, the default: [`yukawa_m2l_costs`] of the column kernel's ISA), for an agreement
    /// over ranks (`HelmholtzFmmBuilder::build` names the largest of each constant) and the
    /// tests. The tables are chosen again under Auto; real and complex k ignore it.
    pub fn with_yukawa_m2l_costs(mut self, costs: Option<YukawaM2lCosts>) -> Self {
        let before = self.kernel.yukawa_m2l_costs();
        self.kernel.yukawa_costs = costs;
        if self.kernel.yukawa()
            && self.kernel.m2l == HelmholtzM2l::Auto
            && self.kernel.yukawa_m2l_costs() != before
        {
            self.select_tables();
        }
        self
    }

    /// The cost model of Auto's waves on Yukawa as the operator reads it
    /// ([`with_yukawa_m2l_costs`](Self::with_yukawa_m2l_costs)).
    pub fn yukawa_m2l_costs(&self) -> YukawaM2lCosts {
        self.kernel.yukawa_m2l_costs()
    }

    /// The choice of [`HelmholtzM2l::Auto`] on Yukawa for `level` where the level was a
    /// candidate for the waves (Helmholtz CH2.1d3b; module documentation, "Yukawa"): the wave
    /// count, the waves' degree, the model's waves and the other M2L with their costs, and
    /// whether the level kept the waves (not where an [`M2lOverride`] puts it on RCR); `None` on
    /// every other level and setting.
    pub fn yukawa_wave_choice(&self, level: usize) -> Option<YukawaWaveChoice> {
        self.kernel.yukawa_choices.get(level).copied().flatten()
    }

    /// Gives the time rule each level's V lists ([`DiagonalShape`]: the boxes with a V row
    /// and the pairs per class, summed over the ranks; `None`, the default: the uniform
    /// level's, [`DiagonalShape::uniform`]). `HelmholtzFmmBuilder` counts them in its plan and
    /// agrees them (all-reduce sum; Helmholtz CH4.3b1). The tables are chosen again.
    pub fn with_diagonal_shapes(mut self, shapes: Option<Vec<DiagonalShape>>) -> Self {
        self.kernel.diagonal_settings.shapes = shapes;
        self.select_tables();
        self
    }

    /// The levels' V lists the time rule reads
    /// ([`with_diagonal_shapes`](Self::with_diagonal_shapes)), if given.
    pub fn diagonal_shapes(&self) -> Option<&[DiagonalShape]> {
        self.kernel.diagonal_settings.shapes.as_deref()
    }

    /// Whether the diagonal form's time rule ([`HelmholtzDiagonal::Auto`]) took `level` from
    /// the exponential M2L that [`HelmholtzM2l::Auto`] would run there (Helmholtz CH4.3b2a): the
    /// level then runs the form or RCR ([`diagonal_classes`](Self::diagonal_classes) says which)
    /// at its resolving degree.
    pub fn taken_from_waves(&self, level: usize) -> bool {
        self.kernel.from_waves.get(level).copied().unwrap_or(false)
    }

    /// The offset classes (indices into `tetraleaf_ref::helmholtz::diagonal::classes()`) that
    /// take the diagonal form on `level`, or `None` where the level has none.
    pub fn diagonal_classes(&self, level: usize) -> Option<Vec<usize>> {
        self.kernel
            .diagonal_level(level)
            .map(|d| d.m2l.stored_classes())
    }

    /// Each level's regime of proposal §3.6 (Helmholtz CH5.1a; [`Regime`]): [`Regime::Decaying`] on
    /// a pruned level ([`with_pruned_levels`](Self::with_pruned_levels)), [`Regime::High`] where
    /// the diagonal form takes some class ([`diagonal_classes`](Self::diagonal_classes)),
    /// [`Regime::Low`] on every other level, levels 0 and 1 (no V list) included. A function of
    /// the pruning and the diagonal form's choice, both the same on every rank (proposal §2,
    /// constraint 9).
    pub fn regimes(&self) -> Vec<Regime> {
        (0..self.nlevels())
            .map(|l| {
                if self.kernel.pruned(l) {
                    Regime::Decaying
                } else if self.kernel.diagonal_level(l).is_some() {
                    Regime::High
                } else {
                    Regime::Low
                }
            })
            .collect()
    }

    /// Runs the diagonal form's φ step by `step` (Helmholtz CH4.6a1, CH4.6b; module
    /// documentation, "M2L"; default [`HelmholtzPhiStep::Product`]): the product, or with the
    /// feature `rustfft` rustfft's FFT per box and ring, or with the feature `fftw` FFTW's per box
    /// (GPL-licensed: the crate documentation's warning), on every diagonal level, the product to
    /// rounding. The
    /// tables are chosen again. The agreement of the ranks is `HelmholtzFmmBuilder::build`'s: an
    /// operator run on several ranks without the builder agrees
    /// [`phi_fingerprints`](Self::phi_fingerprints) over them itself and passes the levels that
    /// differ to [`with_phi_product`](Self::with_phi_product), or a box may get other bits on
    /// another rank.
    pub fn with_phi_step(mut self, step: HelmholtzPhiStep) -> Self {
        self.kernel.diagonal_settings.phi = step;
        self.select_tables();
        self
    }

    /// The φ step's setting ([`with_phi_step`](Self::with_phi_step)).
    pub fn phi_step(&self) -> HelmholtzPhiStep {
        self.kernel.diagonal_settings.phi
    }

    /// The φ step `level` runs: `None` without the diagonal form there, else the setting's, or
    /// the product where [`with_phi_product`](Self::with_phi_product) put the level on it.
    pub fn phi_step_on(&self, level: usize) -> Option<HelmholtzPhiStep> {
        self.kernel
            .diagonal_level(level)
            .map(|d| d.phi_step(self.kernel.diagonal_settings.phi))
    }

    /// Each level's fingerprint of its φ step (Helmholtz CH4.6a1, CH4.6b; the `phi` module docs):
    /// 0 on a level without the diagonal form or with the product, else a hash of the FFT back
    /// end, its version, the architecture, N_φ and the precision, with rustfft the CPU features
    /// it dispatches on, with FFTW the rings and its plans' own fingerprints, xor
    /// `salt` (a test hook: 0 in every real build). Ranks whose fingerprints of a level differ
    /// may give a box other bits there; `HelmholtzFmmBuilder` agrees them and puts such a level
    /// on the product ([`with_phi_product`](Self::with_phi_product)).
    pub fn phi_fingerprints(&self, salt: u64) -> Vec<u64> {
        (0..self.kernel.tables.nlevels())
            .map(|l| match self.kernel.diagonal_level(l) {
                Some(d) => match d.phi.as_deref() {
                    Some(fft) => phi::fingerprint(
                        self.kernel.diagonal_settings.phi,
                        d.conversions.azimuths(),
                        size_of::<T>(),
                        fft.plan_fingerprint(),
                        diagonal::rings_of(&d.conversions),
                        salt,
                    ),
                    None => 0,
                },
                _ => 0,
            })
            .collect()
    }

    /// Runs the levels `product` names (true) on the product's φ step whatever the setting
    /// (Helmholtz CH4.6a1; the agreement of the ranks' fingerprints): their plans are dropped and
    /// the scratch sets made again, the tables kept; a later choice of the tables keeps it.
    pub fn with_phi_product(mut self, product: Vec<bool>) -> Self {
        let mut changed = false;
        for (l, level) in self.kernel.diagonal.iter_mut().enumerate() {
            if let Some(level) = level
                && product.get(l).copied().unwrap_or(false)
                && level.phi.is_some()
            {
                level.phi = None;
                changed = true;
            }
        }
        self.kernel.diagonal_settings.phi_product = product;
        if changed && S::BUILT {
            self.make_scratch_sets();
        }
        self
    }

    /// The bytes of the diagonal form: the transfer functions and conversions of its levels
    /// (conversions that levels share through the table store counted once; Helmholtz
    /// CH2.2b2), the operator's buffer of source signatures as sized, and every thread's
    /// scratch.
    pub fn diagonal_bytes(&self) -> usize {
        let tables = self.diagonal_table_bytes();
        let scratch: usize = self
            .execution
            .scratch
            .iter()
            .map(|s| {
                s.lock()
                    .expect("no level call holds a scratch set")
                    .diagonal
                    .as_ref()
                    .map_or(0, DiagonalScratch::bytes)
            })
            .sum();
        tables + self.diagonal_buffer.bytes() + scratch
    }

    /// The bytes of the diagonal form's tables (the transfer functions and the conversions, as
    /// [`diagonal_bytes`](Self::diagonal_bytes) counts them) that this rank allocated (Helmholtz
    /// CH8.0c1): all of them for tables per rank; for tables per node
    /// ([`build_tables_on_node`](Self::build_tables_on_node)) the node's copy on its leader, and on
    /// the other ranks the offsets' maps and the conversions' layouts alone.
    pub fn diagonal_bytes_on_rank(&self) -> usize {
        let mut tables = 0;
        let mut counted: Vec<*const Conversions<T>> = Vec::new();
        for level in self.kernel.diagonal.iter().flatten() {
            tables += level.m2l.bytes_on_rank();
            let conversions = Arc::as_ptr(&level.conversions);
            if !counted.contains(&conversions) {
                counted.push(conversions);
                tables += level.conversions.bytes_on_rank();
            }
        }
        tables
    }

    /// The bytes of the diagonal form's tables, the transfer functions and the conversions
    /// ([`diagonal_bytes`](Self::diagonal_bytes) without the buffer and the scratch; Helmholtz
    /// CH8.0c1).
    pub fn diagonal_table_bytes(&self) -> usize {
        let mut tables = 0;
        let mut counted: Vec<*const Conversions<T>> = Vec::new();
        for level in self.kernel.diagonal.iter().flatten() {
            tables += level.m2l.bytes();
            let conversions = Arc::as_ptr(&level.conversions);
            if !counted.contains(&conversions) {
                counted.push(conversions);
                tables += level.conversions.bytes();
            }
        }
        tables
    }

    /// The most bytes the diagonal form's buffer of source signatures held since the operator
    /// was built.
    pub fn diagonal_buffer_peak_bytes(&self) -> usize {
        self.diagonal_buffer.budget.peak
    }

    /// The counts of the diagonal level calls since the operator's M2L was last chosen
    /// ([`DiagonalCounts`]).
    pub fn diagonal_counts(&self) -> &DiagonalCounts {
        &self.diagonal_buffer.counts
    }

    /// The diagonal level calls' times per level since the operator's M2L was last chosen
    /// ([`DiagonalTimes`]; Helmholtz CH4.2b2): one entry per level, zero where no diagonal
    /// level call ran; the passes within the level's M2L time
    /// ([`HelmholtzFmm::kind_timings`](crate::helmholtz::HelmholtzFmm::kind_timings)).
    /// This rank's.
    pub fn diagonal_times(&self) -> &[DiagonalTimes] {
        &self.diagonal_buffer.times
    }

    /// The wall time of building `level`'s transfer functions (one part per (class, ring) on the
    /// pool) and its conversions when the tables were last chosen (Helmholtz CH4.2b2), or
    /// `None` where the level has no diagonal form. This rank's.
    pub fn diagonal_build_time(&self, level: usize) -> Option<(Duration, Duration)> {
        self.kernel.diagonal_level(level).map(|d| d.build)
    }

    /// The real multiply-adds of one conversion (S → F or F → R) of a box on `level`, both
    /// steps (`tetraleaf_tables::helmholtz::diagonal::Conversions::multiply_adds`; Helmholtz
    /// CH4.2b2), or `None` where the level has no diagonal form.
    pub fn diagonal_multiply_adds(&self, level: usize) -> Option<u64> {
        self.kernel.diagonal_level(level).map(|d| {
            let (legendre, phi) = d.conversions.multiply_adds();
            legendre + phi
        })
    }

    /// The wall time of building the tables by part since the operator was constructed
    /// (Helmholtz CH4.0h): every build of the RCR tables, of the matrices and of the
    /// exponential M2L's tables, and the scratch sets, summed; this rank's.
    pub fn table_timings(&self) -> TableTimings {
        self.table_timings
    }

    /// The M2L setting ([`with_m2l`](Self::with_m2l)).
    pub fn m2l_choice(&self) -> HelmholtzM2l {
        self.kernel.m2l
    }

    /// The M2L that runs on `level`: [`HelmholtzM2l::Dense`], [`HelmholtzM2l::Classes`] or
    /// [`HelmholtzM2l::Batched`] where the level has dense, class or batched tables (under
    /// [`HelmholtzM2l::Auto`] the levels the rule gives Batched), [`HelmholtzM2l::PlaneWave`]
    /// where it has a quadrature (under [`HelmholtzM2l::Auto`] with
    /// [`with_auto_plane_wave`](Self::with_auto_plane_wave) the levels its rule gives
    /// waves), [`HelmholtzM2l::Rotation`] everywhere else (levels 0 and 1 have no M2L).
    pub fn m2l_on(&self, level: usize) -> HelmholtzM2l {
        let kernel = &self.kernel;
        if kernel.plane_wave_level(level).is_some() || kernel.wave_left_out(level).is_some() {
            return HelmholtzM2l::PlaneWave;
        }
        match (&kernel.dense, &kernel.classes, &kernel.batched) {
            (Some(dense), _, _) if dense.is_dense(level) => HelmholtzM2l::Dense,
            (_, Some(classes), _) if classes.is_class(level) => HelmholtzM2l::Classes,
            (_, _, Some(batched)) if batched.is_batched(level) => HelmholtzM2l::Batched,
            _ => HelmholtzM2l::Rotation,
        }
    }

    /// The M2L each level runs under the settings, as [`m2l_on`](Self::m2l_on) reports it once
    /// the tables are built, without building them (Helmholtz CH2.1d3c2): from the same
    /// choices `select_tables` builds from (the levels with waves, the time rule's, each matrix
    /// family's levels), so on an [`unbuilt`](Self::unbuilt) operator too. The builder prices
    /// the V rule on Yukawa by it ([`YukawaVPrice::Chosen`](super::YukawaVPrice::Chosen)).
    pub fn planned_m2l(&self) -> Vec<HelmholtzM2l> {
        self.planned(&PoolParts(self.execution.pool.as_deref())).1
    }

    /// The degrees and M2L choices of the settings, and the M2L of each level as
    /// [`planned_m2l`](Self::planned_m2l) gives it.
    fn planned(&self, parts: &PoolParts<'_>) -> (LevelDegrees, Vec<HelmholtzM2l>) {
        let kernel = &self.kernel;
        let level_degrees = kernel.level_degrees(parts);
        let LevelDegrees {
            forced_rcr,
            precisions,
            from_waves,
            degrees,
            ..
        } = &level_degrees;
        let MatrixLevels {
            dense,
            classes,
            batched,
        } = kernel.matrix_levels(degrees, precisions, from_waves, forced_rcr);
        let on =
            |levels: &Option<Vec<bool>>, l: usize| levels.as_ref().is_some_and(|levels| levels[l]);
        let m2l = (0..degrees.len())
            .map(|l| {
                if precisions.as_ref().is_some_and(|w| w[l].is_some()) {
                    HelmholtzM2l::PlaneWave
                } else if on(&dense, l) {
                    HelmholtzM2l::Dense
                } else if on(&classes, l) {
                    HelmholtzM2l::Classes
                } else if on(&batched, l) {
                    HelmholtzM2l::Batched
                } else {
                    HelmholtzM2l::Rotation
                }
            })
            .collect();
        (level_degrees, m2l)
    }

    /// Each level as the cost model per level and kind reads it (Helmholtz CHA.7d2;
    /// [`HelmholtzCosts::level_costs`](crate::helmholtz::HelmholtzCosts::level_costs)), from the
    /// built tables: its degree ([`degree`](Self::degree)) and translation degree
    /// ([`translation_degree`](Self::translation_degree)), the M2L that runs there
    /// ([`m2l_on`](Self::m2l_on); a level with the diagonal form weighed by its share of diagonal
    /// pairs from the V lists of [`diagonal_shapes`](Self::diagonal_shapes), or by its classes'
    /// share of a uniform level's without them) and the kinds whose calls do no work (`skips`: a
    /// pruned level, an M2L left out, the latter only by level calls, not under `pairs`, the pair
    /// bodies). [`planned_level_work`](Self::planned_level_work) gives the same before the tables
    /// (Helmholtz CHA.7e2).
    pub fn level_work(&self, pairs: bool) -> Vec<LevelWork> {
        // `priced_waves`: the full count where Yukawa's waves are halved, as the rules price them and as
        // `planned_level_work` counts them (group D's decision 8).
        (0..self.nlevels())
            .map(|l| LevelWork {
                degree: self.degree(l),
                translation: self.translation_degree(l),
                m2l: self.level_m2l(
                    l,
                    self.m2l_on(l),
                    self.priced_waves(l),
                    self.diagonal_classes(l).as_deref(),
                ),
                skipped: self.skipped(l, pairs),
                v_boxes: self.v_boxes(l),
            })
            .collect()
    }

    /// [`level_work`](Self::level_work) from the settings alone, without the tables, on an
    /// [`unbuilt`](Self::unbuilt) operator too (Helmholtz CHA.7e2): the degrees as run, the M2L of
    /// [`planned_m2l`](Self::planned_m2l), the waves per direction of its levels with waves, the
    /// diagonal form's classes of the choice the tables are built from, the same skips. Equal to
    /// `level_work` once the tables are built; the work-weighted cut
    /// (`HelmholtzTuning::work_cut`) weighs
    /// the blocks by it before the points move.
    pub fn planned_level_work(&self, pairs: bool) -> Vec<LevelWork> {
        self.planned_level_work_counting(pairs, &[])
    }

    /// [`planned_level_work`](Self::planned_level_work) with no waves counted on the levels
    /// `uncounted` names (Helmholtz CH4.7b1a): their M2L work counts 0 waves per direction, and no
    /// quadrature is built for them. The assigned `Global` locals' weights name the raised levels
    /// the second plan leaves without V pairs, whose M2L constants no weight reads.
    pub(crate) fn planned_level_work_counting(
        &self,
        pairs: bool,
        uncounted: &[bool],
    ) -> Vec<LevelWork> {
        let kernel = &self.kernel;
        let parts = PoolParts(self.execution.pool.as_deref());
        let (
            LevelDegrees {
                forced_rcr,
                mut classes_off,
                precisions,
                degrees,
                translation,
                ..
            },
            m2l,
        ) = self.planned(&parts);
        let waves = match &precisions {
            Some(levels) => {
                let counted: Vec<Option<Precision>> = (0..levels.len())
                    .map(|l| levels[l].filter(|_| uncounted.get(l) != Some(&true)))
                    .collect();
                kernel.wave_counts(kernel.tables.k_hat(0), &counted, &parts)
            }
            None => vec![0; degrees.len()],
        };
        let rcr: Vec<bool> = (0..degrees.len())
            .map(|l| l >= 2 && m2l[l] == HelmholtzM2l::Rotation)
            .collect();
        let chosen = kernel.choose_diagonal(&degrees, &rcr, &forced_rcr, &mut classes_off);
        (0..degrees.len())
            .map(|l| LevelWork {
                degree: degrees[l],
                translation: translation[l],
                m2l: self.level_m2l(
                    l,
                    m2l[l],
                    waves[l],
                    chosen[l].as_ref().map(|c| &c.classes[..]),
                ),
                skipped: self.skipped(l, pairs),
                v_boxes: self.v_boxes(l),
            })
            .collect()
    }

    /// The level's boxes with a V row summed over the ranks, from the diagonal form's shapes (the
    /// builder's; 0 without them): [`LevelWork::v_boxes`] (Helmholtz CHA.7d5).
    fn v_boxes(&self, level: usize) -> u64 {
        self.diagonal_shapes()
            .and_then(|shapes| shapes.get(level))
            .map_or(0, |shape| shape.targets)
    }

    /// The cost model's M2L of `level` ([`LevelM2l`]), which runs `m2l` with `waves` waves per
    /// direction where it runs waves, and the diagonal form on `classes` where it takes some.
    fn level_m2l(
        &self,
        level: usize,
        m2l: HelmholtzM2l,
        waves: usize,
        classes: Option<&[usize]>,
    ) -> LevelM2l {
        match (m2l, classes) {
            (HelmholtzM2l::PlaneWave, _) => LevelM2l::PlaneWave { waves },
            (HelmholtzM2l::Batched, _) => LevelM2l::Batched,
            (HelmholtzM2l::Dense | HelmholtzM2l::Classes, _) => LevelM2l::Dense,
            (_, Some(classes)) => {
                let shape = self
                    .diagonal_shapes()
                    .and_then(|s| s.get(level))
                    .filter(|s| s.pairs() > 0)
                    .copied()
                    .unwrap_or_else(DiagonalShape::uniform);
                let diagonal: u64 = classes.iter().map(|&c| shape.class_pairs[c]).sum();
                LevelM2l::Diagonal {
                    share: diagonal as f64 / shape.pairs() as f64,
                }
            }
            _ => LevelM2l::Rotation,
        }
    }

    /// Per kind in [`OperatorKind::ALL`] order, whether `level`'s calls of that kind do no work
    /// (`skips`; by the pair bodies under `pairs`). Level 0 has no L2L (no parent): never asked.
    fn skipped(&self, level: usize, pairs: bool) -> [bool; 8] {
        OperatorKind::ALL
            .map(|kind| (kind != OperatorKind::L2l || level > 0) && self.skips(kind, level, pairs))
    }

    /// The waves per direction of each level that runs waves under the settings (0 elsewhere), as
    /// [`planned_m2l`](Self::planned_m2l) counts them for Yukawa's cost model: from the operator's
    /// cache of wave counts, which `planned_m2l` and the build fill (Helmholtz CH2.1d3c2).
    pub(crate) fn planned_wave_counts(&self) -> Vec<usize> {
        let kernel = &self.kernel;
        let parts = PoolParts(self.execution.pool.as_deref());
        let LevelDegrees {
            precisions,
            degrees,
            ..
        } = kernel.level_degrees(&parts);
        match precisions {
            Some(levels) => kernel.wave_counts(kernel.tables.k_hat(0), &levels, &parts),
            None => vec![0; degrees.len()],
        }
    }

    /// The bytes of the dense M2L tables (0 unless [`HelmholtzM2l::Dense`]).
    pub fn dense_bytes(&self) -> usize {
        self.kernel.dense.as_ref().map_or(0, DenseM2l::bytes)
    }

    /// The bytes of the class M2L tables, the transforms included (0 unless
    /// [`HelmholtzM2l::Classes`]).
    pub fn class_bytes(&self) -> usize {
        self.kernel.classes.as_ref().map_or(0, ClassM2l::bytes)
    }

    /// The bytes of the batched M2L tables (0 unless [`HelmholtzM2l::Batched`] or
    /// [`HelmholtzM2l::Auto`]).
    pub fn batched_bytes(&self) -> usize {
        self.kernel.batched.as_ref().map_or(0, BatchedM2l::bytes)
    }

    /// The bytes of the dense, class and batched M2L tables that this rank allocated (Helmholtz
    /// CH8.0b): the sum of [`dense_bytes`](Self::dense_bytes), [`class_bytes`](Self::class_bytes) and
    /// [`batched_bytes`](Self::batched_bytes) for tables per rank; for tables per node
    /// ([`build_tables_on_node`](Self::build_tables_on_node)) the node's copy on its leader, nothing
    /// on the other ranks but the class transforms.
    pub fn matrix_bytes_on_rank(&self) -> usize {
        self.kernel
            .dense
            .as_ref()
            .map_or(0, DenseM2l::bytes_on_rank)
            + self
                .kernel
                .classes
                .as_ref()
                .map_or(0, ClassM2l::bytes_on_rank)
            + self
                .kernel
                .batched
                .as_ref()
                .map_or(0, BatchedM2l::bytes_on_rank)
    }

    /// Runs P2P with the kernel of `choice` (module documentation, "P2P kernel"), and the
    /// batched M2L's column kernel on its ISA (the scalar path for
    /// [`P2pChoice::Reference`]). Under [`HelmholtzM2l::Auto`] without a named crossover
    /// the levels are chosen again if the ISA's crossover differs.
    ///
    /// # Errors
    ///
    /// [`IsaUnavailable`] for `P2pChoice::Isa(isa)` if this machine cannot run `isa`.
    pub fn with_p2p(mut self, choice: P2pChoice) -> Result<Self, IsaUnavailable> {
        let before = self.kernel.auto_max_degree();
        let before_plane_wave = self.kernel.auto_plane_wave_min_degree();
        self.kernel.p2p = match choice {
            P2pChoice::Auto => Some(P2pKernel::detect()),
            P2pChoice::Reference => None,
            P2pChoice::Isa(isa) => Some(P2pKernel::new(isa)?),
        };
        let isa = self.kernel.p2p.as_ref().map_or(Isa::Scalar, P2pKernel::isa);
        self.kernel.matrix = MatrixKernel::new(isa, self.kernel.mul_add_for(isa))?;
        if self.kernel.m2l == HelmholtzM2l::Auto
            && (self.kernel.auto_max_degree() != before
                || (self.kernel.auto_plane_wave
                    && self.kernel.auto_plane_wave_min_degree() != before_plane_wave))
        {
            self.select_tables();
        }
        Ok(self)
    }

    /// Runs the batched M2L's column kernel in the mode `mul_add` (module documentation,
    /// "M2L"; [`MulAdd::Separate`] by default): [`MulAdd::Fused`] forms each step as one
    /// fma, within n u of the separate form per element, so the output is Dense's to
    /// rounding also with real multipoles; deterministic, the same at every thread count,
    /// ISA and rank count. Only [`HelmholtzM2l::Batched`] and [`HelmholtzM2l::Auto`] read
    /// it. A named mode holds for every later [`with_m2l`](Self::with_m2l) and
    /// [`with_p2p`](Self::with_p2p); unnamed, Auto's is [`auto_m2l_mul_add`] of the ISA and
    /// the others' [`MulAdd::Separate`].
    pub fn with_m2l_mul_add(mut self, mul_add: MulAdd) -> Self {
        self.kernel.mul_add = Some(mul_add);
        self.kernel.matrix = MatrixKernel::new(self.kernel.matrix.isa(), mul_add)
            .expect("the kernel's own ISA is available");
        self
    }

    /// The batched M2L's multiply–add mode ([`with_m2l_mul_add`](Self::with_m2l_mul_add)).
    pub fn m2l_mul_add(&self) -> MulAdd {
        self.kernel.matrix.mul_add()
    }

    /// Builds the RCR tables and the diagonal form's (Helmholtz CH2.2a, CH2.2b2) in `store` (the
    /// module documentation, "The table store"): each part the store holds is taken from it,
    /// each part built is put into it, so operators that share the store share the parts of
    /// their levels; the tables, and so every
    /// output, are those built without a store, bit for bit. It takes effect at the tables'
    /// build: set it before [`build_tables`](Self::build_tables) (the builder's
    /// `table_store` does), or the tables built already stay as they are.
    pub fn with_table_store(mut self, store: Arc<TableStore<T>>) -> Self {
        self.kernel.table_store = Some(store);
        self
    }

    /// [`with_table_store`](Self::with_table_store) with `Some` store, or no store with `None`.
    pub fn with_table_store_option(mut self, store: Option<Arc<TableStore<T>>>) -> Self {
        self.kernel.table_store = store;
        self
    }

    /// The store of the RCR tables and the diagonal form's, if any
    /// ([`with_table_store`](Self::with_table_store)).
    pub fn table_store(&self) -> Option<&Arc<TableStore<T>>> {
        self.kernel.table_store.as_ref()
    }

    /// The build of the RCR tables per level (Helmholtz CH2.2a; [`TableBuild`]): the parts each
    /// level's tables hold, built or taken from the store, the built parts' thread-seconds and
    /// the level's bytes, of the last build of the tables (and of the M2L blocks it stored
    /// since); this rank's. Under [`build_tables_on_node`](Self::build_tables_on_node) (Helmholtz
    /// CH8.0c3) the parts are this rank's share of the node's tables and the bytes those it allocated
    /// (`HelmholtzTables::level_bytes_on_rank`: the window's on the leader, none elsewhere). Its
    /// `store_bytes` is the store's after the RCR tables, before the
    /// operator's store build evicts ([`table_store_bytes`](Self::table_store_bytes), Helmholtz
    /// CH2.2c).
    pub fn table_build(&self) -> &TableBuild {
        self.kernel.tables.build_report()
    }

    /// The table store's bytes after the operator's last choice of the tables (Helmholtz CH2.2c;
    /// module documentation, "The table store"): after the store build that spans all its
    /// families' and levels' builds, and so after its eviction to the cap; `None` without a store
    /// or before the tables are built. The reports' `store_bytes` ([`table_build`](Self::table_build)
    /// and the families') are the store's bytes after each family's build, inside that store
    /// build, before its eviction. The store may hold other operators' builds since.
    pub fn table_store_bytes(&self) -> Option<usize> {
        self.kernel.table_store_bytes
    }

    /// The build of the diagonal form's tables per level (Helmholtz CH2.2b2; [`TableBuild`]):
    /// on each level with the form, its parts (one per class's transfer functions, one for the
    /// conversions) built or taken from the store, the built parts' thread-seconds and the
    /// level's tables' bytes; nothing on the other levels; and the store's bytes after the
    /// form's builds (before the RCR tables', inside the operator's store build and so before its
    /// eviction: [`table_store_bytes`](Self::table_store_bytes)). Of the last choice of the
    /// tables; this rank's. Under [`build_tables_on_node`](Self::build_tables_on_node) the parts this
    /// rank built of the node's tables (Helmholtz CH8.0c2b: its share, each distinct conversion on the
    /// first level of its key; under the leader's fill all on the leader, none elsewhere) and its
    /// share's bytes.
    pub fn diagonal_table_build(&self) -> &TableBuild {
        &self.kernel.diagonal_report
    }

    /// The build of the dense, class or batched M2L tables per level (Helmholtz CH2.2b3a;
    /// [`TableBuild`]): on each level with them, its matrices (one part; Classes' transforms one
    /// more on the finest level of their degree) built or taken from the store, the built parts'
    /// thread-seconds (the f64 RCR tables they are made from included) and the level's bytes;
    /// nothing on the other levels; and the store's bytes after these builds (after the
    /// exponential M2L's, before the diagonal form's and the RCR tables'; inside the operator's
    /// store build, before its eviction). Of the last choice of the tables; this rank's.
    pub fn matrix_table_build(&self) -> &TableBuild {
        &self.kernel.matrix_report
    }

    /// The build of the exponential M2L's tables per level (Helmholtz CH2.2b3a; [`TableBuild`]):
    /// on each level with waves and a V pair on some rank, its tables (one part: the quadrature,
    /// the conversions and the shifts) built or taken from the store, the parts' thread-seconds
    /// and the level's bytes; nothing on the other levels (a level with waves but no V pair takes
    /// none, Helmholtz CH8.5); and the store's bytes after this build (the first of the
    /// tables'; inside the operator's store build, before its eviction). Of the last choice of the
    /// tables. With shared waves only the leader reports builds, store hits, and level bytes
    /// (non-leaders report zeros, matching the other per-node table families);
    /// [`plane_wave_bytes`](Self::plane_wave_bytes) reports logical bytes on every rank.
    pub fn plane_wave_table_build(&self) -> &TableBuild {
        &self.kernel.plane_wave_report
    }

    /// The quadratures the operator has counted so far (its wave-count cache; Helmholtz CH2.1d3c3:
    /// a probe operator's, handed to the build's next operators through
    /// [`with_counted_quadratures`](Self::with_counted_quadratures), so that none counts them again).
    pub(crate) fn counted_quadratures_so_far(&self) -> Vec<Arc<Quadrature>> {
        self.kernel
            .wave_counts
            .lock()
            .expect("the wave counts' lock")
            .values()
            .cloned()
            .collect()
    }

    /// Quadratures counted before the operator existed (the builder's count of Yukawa's raised
    /// levels, Helmholtz CH2.1d3c2), kept as the operator's own counts are: the cost model reads
    /// their waves and the exponential M2L's build takes them rather than counting them again
    /// (Helmholtz CH4.7b2c). Each is keyed by its own κ and precision, so one of another level's
    /// κ_l is never read; changes no output.
    pub(crate) fn with_counted_quadratures(self, counted: &[Arc<Quadrature>]) -> Self {
        {
            let mut cache = self
                .kernel
                .wave_counts
                .lock()
                .expect("the wave counts' lock");
            for quadrature in counted {
                let kappa = quadrature.kappa();
                cache
                    .entry((
                        kappa.re.to_bits(),
                        kappa.im.to_bits(),
                        quadrature.precision(),
                    ))
                    .or_insert_with(|| Arc::clone(quadrature));
            }
        }
        self
    }

    /// The form choice on the build (Helmholtz CH4.7b2a; `FormChoice::Build`): on each level from 2
    /// with V pairs in the agreed shapes ([`with_level_shapes`](Self::with_level_shapes)),
    /// not pruned, whose planned M2L is Batched, the waves or the diagonal form, the level runs RCR
    /// at its degree where `load` × RCR's M2L tables' build plus `evaluations` × RCR's evaluation lies
    /// below the same for the planned form. The builds are `build`'s, the evaluations `costs`'
    /// ([`HelmholtzCosts::level_costs`](crate::helmholtz::HelmholtzCosts::level_costs)): α per V pair
    /// times the pairs, plus the per-box constant times the level's boxes and the per-call one. A
    /// function of the settings, the agreed shapes and the constants alone (constraint 9), so the
    /// same on every rank. Without shapes, nothing moves. Records [`form_choices`](Self::form_choices).
    pub(crate) fn with_form_choice(
        mut self,
        costs: &crate::helmholtz::HelmholtzCosts,
        build: &TableBuildCosts,
        load: f64,
        (evaluations, forms): (u64, FormsWeighed),
        pairs: bool,
        gradients: bool,
    ) -> Self {
        let Some(shapes) = self.kernel.shapes.clone() else {
            return self;
        };
        // Under `Matrices` (Helmholtz CH4.7b2b) a tree without a Batched level holding V pairs has
        // nothing to weigh. Skip pricing the planned work, waves and builds.
        if forms == FormsWeighed::Matrices {
            let m2l = self.planned_m2l();
            let weighed = (2..m2l.len()).any(|l| {
                m2l[l] == HelmholtzM2l::Batched
                    && shapes.get(l).is_some_and(|s| s.pairs > 0)
                    && !self.kernel.pruned(l)
            });
            if !weighed {
                self.kernel.form_choices = Vec::new();
                return self;
            }
        }
        // No waves counted on a level without V pairs (Helmholtz CH4.7b1a: no quadrature for a level
        // that runs no pair); no level is weighed there either.
        let uncounted: Vec<bool> = (0..self.nlevels())
            .map(|l| shapes.get(l).is_none_or(|s| s.pairs == 0))
            .collect();
        let work = self.planned_level_work_counting(pairs, &uncounted);
        let builds = self.planned_builds(build);
        let rotation: Vec<LevelWork> = work
            .iter()
            .map(|w| LevelWork {
                m2l: LevelM2l::Rotation,
                ..*w
            })
            .collect();
        let form_costs = costs.level_costs(&work, gradients);
        let rcr_costs = costs.level_costs(&rotation, gradients);
        let n = evaluations.max(1) as f64;
        let mut moved = vec![false; work.len()];
        let mut choices = Vec::new();
        for l in 2..work.len() {
            let Some(shape) = shapes.get(l).copied() else {
                continue;
            };
            // The form's tables, and RCR's M2L tables where the form builds them too (the diagonal
            // form's other classes); not the waves' quadrature, which this choice's pricing has
            // counted and the build takes (Helmholtz CH4.7b2c): a level moved to RCR saves no count.
            let Some(form_build) = builds
                .get(l)
                .filter(|b| b.weighed)
                .filter(|_| forms != FormsWeighed::Matrices || work[l].m2l == LevelM2l::Batched)
                .map(|b| b.form + b.rcr_m2l)
            else {
                continue;
            };
            if shape.pairs == 0 || self.kernel.pruned(l) {
                continue;
            }
            let evaluation = |c: &LevelCosts| {
                c.alpha[OperatorKind::M2l as usize] * shape.pairs as f64
                    + c.m2l_box * shape.targets as f64
                    + c.m2l_call
            };
            let (form_evaluation, rcr_evaluation) =
                (evaluation(&form_costs[l]), evaluation(&rcr_costs[l]));
            let form = load * form_build * 1e9 + n * form_evaluation;
            let rcr = load * build.rcr_m2l(work[l].degree) * 1e9 + n * rcr_evaluation;
            // Under `BuildDecided` (Helmholtz CH4.7b2b) only where the build decides: the
            // evaluation alone keeps the form.
            moved[l] =
                rcr < form && (forms != FormsWeighed::Decided || rcr_evaluation >= form_evaluation);
            choices.push(LevelFormChoice {
                level: l,
                form: work[l].m2l,
                form_cost: form * 1e-9,
                rcr_cost: rcr * 1e-9,
                to_rcr: moved[l],
            });
        }
        self.kernel.form_choices = choices;
        if moved.contains(&true) {
            self.kernel.build_rcr = moved;
            self.select_tables();
        }
        self
    }

    /// The form choice's levels and costs (Helmholtz CH4.7b2a; [`LevelFormChoice`]), empty without it;
    /// the FMM's `HelmholtzReport::form_choices`.
    #[doc(hidden)]
    pub fn form_choices(&self) -> &[LevelFormChoice] {
        &self.kernel.form_choices
    }

    /// The modelled build of each level's M2L tables at one thread from `costs`, from the settings
    /// alone, before the tables: the one planned build model of the form choice (Helmholtz CH4.7b2a)
    /// and the pool's cap by the planned work (Helmholtz CH4.7b2d1). On a level
    /// whose planned M2L ([`planned_m2l`](Self::planned_m2l)) is the waves, their quadrature and
    /// tables at the level's degree and precision; on a matrix level Batched's matrices (Dense and
    /// Classes priced as Batched, and not weighed by the form choice); on a level from 2 that runs RCR
    /// or the diagonal form, the form's tables at its planned classes and degree, and RCR's M2L
    /// tables. Whether a level holds a V pair is the caller's: the tables are built only there
    /// (CH8.5, CH4.7a).
    pub(crate) fn planned_builds(&self, costs: &TableBuildCosts) -> Vec<PlannedBuild> {
        let kernel = &self.kernel;
        let parts = PoolParts(self.execution.pool.as_deref());
        let (
            LevelDegrees {
                forced_rcr,
                mut classes_off,
                precisions,
                degrees,
                ..
            },
            m2l,
        ) = self.planned(&parts);
        let rcr: Vec<bool> = (0..degrees.len())
            .map(|l| l >= 2 && m2l[l] == HelmholtzM2l::Rotation)
            .collect();
        let chosen = kernel.choose_diagonal(&degrees, &rcr, &forced_rcr, &mut classes_off);
        let k_root = kernel.tables.k_hat(0);
        (0..degrees.len())
            .map(|l| {
                let p = degrees[l];
                match m2l[l] {
                    HelmholtzM2l::PlaneWave => precisions
                        .as_ref()
                        .and_then(|levels| levels[l])
                        .map_or_else(PlannedBuild::default, |precision| {
                            let kappa = level_kappa(k_root, l).norm();
                            PlannedBuild {
                                quadrature: costs.quadrature(kappa, precision),
                                form: costs.plane_wave(p, kappa, precision),
                                rcr_m2l: 0.0,
                                weighed: true,
                            }
                        }),
                    form
                    @ (HelmholtzM2l::Batched | HelmholtzM2l::Dense | HelmholtzM2l::Classes) => {
                        PlannedBuild {
                            form: costs.batched(p),
                            weighed: form == HelmholtzM2l::Batched,
                            ..PlannedBuild::default()
                        }
                    }
                    _ if l < 2 => PlannedBuild::default(),
                    _ => {
                        let diagonal = chosen[l]
                            .as_ref()
                            .map(|c| costs.diagonal(c.p, c.classes.len()));
                        PlannedBuild {
                            quadrature: 0.0,
                            form: diagonal.unwrap_or(0.0),
                            rcr_m2l: costs.rcr_m2l(p),
                            weighed: diagonal.is_some(),
                        }
                    }
                }
            })
            .collect()
    }

    /// The modelled build of the tables built per level (Helmholtz CH4.7b1b; [`ModelledTableBuilds`]),
    /// from `costs` at the built degrees, precisions and classes: a measurement getter, beside the
    /// reports of the families' builds ([`plane_wave_table_build`](Self::plane_wave_table_build),
    /// [`matrix_table_build`](Self::matrix_table_build) and
    /// [`diagonal_table_build`](Self::diagonal_table_build)). No value reads it.
    #[doc(hidden)]
    pub fn modelled_table_builds(&self, costs: &TableBuildCosts) -> ModelledTableBuilds {
        let kernel = &self.kernel;
        let k_root = kernel.tables.k_hat(0);
        let nlevels = self.nlevels();
        let mut modelled = ModelledTableBuilds {
            plane_waves: vec![0.0; nlevels],
            quadrature: vec![0.0; nlevels],
            matrices: vec![0.0; nlevels],
            diagonal: vec![0.0; nlevels],
        };
        for l in 0..nlevels {
            if let Some(level) = kernel.plane_wave_level(l) {
                let kappa = level_kappa(k_root, l).norm();
                let precision = level.precision();
                modelled.quadrature[l] = costs.quadrature(kappa, precision);
                modelled.plane_waves[l] =
                    modelled.quadrature[l] + costs.plane_wave(self.degree(l), kappa, precision);
            }
            if kernel.batched(l).is_some() {
                modelled.matrices[l] = costs.batched(self.degree(l));
            }
            if let Some(level) = kernel.diagonal_level(l) {
                let classes = level.m2l.stored_classes().len();
                modelled.diagonal[l] = costs.diagonal(level.m2l.degree(), classes);
            }
        }
        modelled
    }

    /// Builds RCR's M2L tables on every level from 2 if `everywhere`, read or not, and lets
    /// every level whose M2L is RCR's store M2L blocks, where the default builds them only on
    /// the levels with an RCR pair (Helmholtz CH2.2b1; module documentation, "The tables'
    /// build"); and the exponential M2L's tables, with their buffer, on every level with waves,
    /// also those without a V pair (Helmholtz CH8.5).
    /// The tables are chosen again; no output changes. A test hook: the trusted path of the
    /// tests that hold the levels without them to every level's bits.
    #[doc(hidden)]
    pub fn with_m2l_tables_everywhere(mut self, everywhere: bool) -> Self {
        self.kernel.m2l_tables_everywhere = everywhere;
        self.select_tables();
        self
    }

    /// Gives the coarsest level whose expansions a V, W or X pair reads, over every rank (Helmholtz
    /// CH8.3; module documentation, "Pruning"; default 0, every level): the M2L, P2L and M2P on its
    /// level, M2P from its level's leaves' coarser neighbours' W lists. The M2M calls into the levels
    /// above it and the L2L calls out of them then do nothing, as on a pruned level, and the tables
    /// hold no translation between them: no output reads those multipoles, and those locals are
    /// zeros. A V, X or W pair that reads expansions above it panics in the host's level call or
    /// pair body, in every build (a device's level call of M2L, P2L or M2P does not check it: a level
    /// given by hand there is the caller's). `HelmholtzFmmBuilder` counts it on its plan and agrees it (all-reduce min).
    /// The tables are chosen again.
    pub fn with_first_far_level(mut self, level: usize) -> Self {
        self.kernel.first_far_level = level;
        self.select_tables();
        self
    }

    /// The coarsest level whose expansions a V, W or X pair reads
    /// ([`with_first_far_level`](Self::with_first_far_level)).
    pub fn first_far_level(&self) -> usize {
        self.kernel.first_far_level
    }

    /// Gives the levels with no V pair on any rank in the plan the level calls run, where the plan
    /// the operator was sized from has some (Helmholtz CH4.7a; default none): the V rule after the
    /// plan converts every V pair of a raised level in `HelmholtzFmmBuilder`'s second plan. Such a
    /// level keeps the M2L choice, degrees and costs of the first plan's shapes, takes no waves'
    /// tables, buffer or scratch, as a level without a V source count
    /// ([`with_diagonal_sources`](Self::with_diagonal_sources); Helmholtz CH8.5), and no RCR M2L
    /// tables or blocks (on either kind of level), and its waves' or Rotation's M2L level call
    /// returns; a V pair given to it there panics, in every build. The builder gives only levels
    /// with waves; the matrix families and the diagonal form do not read the setting (they choose
    /// no level without V pairs from the first plan's counts). Under
    /// [`with_m2l_tables_everywhere`](Self::with_m2l_tables_everywhere) the tables are built as
    /// before. The tables are chosen again.
    pub fn with_v_free_levels(mut self, levels: Vec<bool>) -> Self {
        self.kernel.v_free_levels = Some(levels);
        self.select_tables();
        self
    }

    /// The degree and the M2L of each level under the settings, without the tables (Helmholtz
    /// CH4.7a): [`degree`](Self::degree) and [`m2l_on`](Self::m2l_on) as they will be once the
    /// tables are built, from the choices `select_tables` builds from (as
    /// [`planned_m2l`](Self::planned_m2l)), so on an [`unbuilt`](Self::unbuilt) operator too.
    /// `HelmholtzFmmBuilder` prices the V rule after the plan by them before the tables.
    pub fn planned_levels(&self) -> (Vec<usize>, Vec<HelmholtzM2l>) {
        let (level_degrees, m2l) = self.planned(&PoolParts(self.execution.pool.as_deref()));
        (level_degrees.degrees, m2l)
    }

    /// Builds every level pair's translations and runs their calls but on the pruned levels,
    /// whatever [`with_first_far_level`](Self::with_first_far_level) gives (Helmholtz CH8.3). The tables are chosen again; no output changes. A test hook: the
    /// trusted path of the tests that hold the translations from the first far level alone to
    /// every pair's bits.
    #[doc(hidden)]
    pub fn with_translations_everywhere(mut self, everywhere: bool) -> Self {
        self.kernel.translations_everywhere = everywhere;
        self.select_tables();
        self
    }

    /// Runs P2M and L2P by the reference's per-point calls ([`Densities::p2m`],
    /// [`Densities::l2p`]) whatever the P2P kernel if `reference` (module documentation, "Leaf
    /// kernels"; default `false`: the batched kernels under every ISA, the reference under
    /// [`P2pChoice::Reference`]). A measurement and test setting: with it `Isa::Scalar` is
    /// [`P2pChoice::Reference`]'s output bit for bit.
    pub fn with_reference_leaves(mut self, reference: bool) -> Self {
        self.kernel.reference_leaves = reference;
        self
    }

    /// Whether P2M and L2P run the reference's per-point calls whatever the P2P kernel
    /// ([`with_reference_leaves`](Self::with_reference_leaves)).
    pub fn reference_leaves(&self) -> bool {
        self.kernel.reference_leaves
    }

    /// Prunes the levels 0..`levels` (module documentation, "Pruning"; Helmholtz CH2.3a; default
    /// 0, none): their M2L, P2L, M2P, P2M and L2P calls, the M2M calls into them and the L2L calls
    /// out of them do nothing. The tables are chosen again (none of the M2L's for a pruned level,
    /// nor its translations, Helmholtz CH8.3).
    /// [`crate::helmholtz::pruning::pruned_levels`] gives the levels the FMM prunes.
    pub fn with_pruned_levels(mut self, levels: usize) -> Self {
        self.kernel.pruned = levels;
        self.select_tables();
        self
    }

    /// The number of pruned levels, levels 0..n
    /// ([`with_pruned_levels`](Self::with_pruned_levels)).
    pub fn pruned_levels(&self) -> usize {
        self.kernel.pruned
    }

    /// Whether P2M and L2P run the batched kernels: a P2P kernel of `tetraleaf-simd` and no
    /// [`with_reference_leaves`](Self::with_reference_leaves), on every kind of k (Yukawa's
    /// Helmholtz CH2.1c and CH2.1e); and the dipoles' P2M and P2L (Helmholtz CH9.0c3).
    pub fn leaves_batched(&self) -> bool {
        self.kernel.leaves_batched()
    }

    /// The P2P kernel as it runs: [`P2pChoice::Reference`] or [`P2pChoice::Isa`] with the
    /// ISA of the kernel, never [`P2pChoice::Auto`].
    pub fn p2p_kernel(&self) -> P2pChoice {
        match &self.kernel.p2p {
            None => P2pChoice::Reference,
            Some(kernel) => P2pChoice::Isa(kernel.isa()),
        }
    }

    /// The degree p_l at which `level` runs, of its stores and its M2L (and of its leaves'
    /// operators but under [`PlaneWaveRaise::M2l`], [`translation_degree`](Self::translation_degree)):
    /// the degree given, or the raised degree of a level with waves under
    /// the precision rule for [`HelmholtzM2l::PlaneWave`] or [`HelmholtzM2l::Auto`] at
    /// 10⁻⁸ ≤ ε < 10⁻⁶ (Helmholtz CH6.1h, module documentation, "M2L"). Yukawa uses the
    /// level's tolerance when the degree rule supplies a Yukawa term (Helmholtz CH2.1d2b).
    pub fn degree(&self, level: usize) -> usize {
        self.kernel.tables.m2l_degree(level)
    }

    /// The degree of `level`'s translations to and from its parent level (the M2M out of
    /// it reads, the L2L into it fills, its expansions' first degrees): [`degree`](Self::degree)
    /// unless [`PlaneWaveRaise::Leaves`] or [`PlaneWaveRaise::M2l`] keeps a raised level's at
    /// the degree given (Helmholtz CH6.1h); under [`PlaneWaveRaise::M2l`] also its leaves'
    /// operators'.
    pub fn translation_degree(&self, level: usize) -> usize {
        self.kernel.tables.degree(level)
    }

    /// The degree of `level` the operator was given ([`new`](Self::new)), before any raise.
    pub fn base_degree(&self, level: usize) -> usize {
        self.kernel.base_degrees[level]
    }

    /// The number of levels.
    pub fn nlevels(&self) -> usize {
        self.kernel.tables.nlevels()
    }

    /// The degree of `level`'s leaf operators (P2M, L2P, P2L into and M2P from its boxes):
    /// [`degree`](Self::degree) unless [`PlaneWaveRaise::M2l`] keeps a raised level's at
    /// [`translation_degree`](Self::translation_degree) (Helmholtz CH6.1h). The device operator's
    /// leaf calls (Helmholtz CH7.3d).
    #[cfg(feature = "gpu")]
    pub(crate) fn leaf_degree(&self, level: usize) -> usize {
        self.kernel.leaf_degree(level)
    }

    /// The half-width r_l of `level`'s boxes, of which P2M and L2P form k̂ = k r_l
    /// (`Densities::leaf_level`). The device operator's leaf calls (Helmholtz CH7.3d).
    #[cfg(feature = "gpu")]
    pub(crate) fn radius(&self, level: usize) -> f64 {
        self.kernel.radii[level]
    }

    /// Whether `level`'s M2L level call is Rotation's ([`FmmOperator::m2l`]'s dispatch: not
    /// pruned, no override leaving it out, no waves, no diagonal form, no Batched, Dense or
    /// Classes tables on it), on a level with M2L (from 2) and RCR M2L tables (`has_m2l`, which
    /// such a level always holds). The device operator's M2L (Helmholtz CH7.1b).
    #[cfg(feature = "gpu")]
    pub(crate) fn rotation_level(&self, level: usize) -> bool {
        let kernel = &self.kernel;
        level >= 2
            && !kernel.pruned(level)
            && !kernel.m2l_off(level)
            && kernel.plane_wave_level(level).is_none()
            && kernel.diagonal_level(level).is_none()
            && kernel.batched(level).is_none()
            && self.m2l_on(level) == HelmholtzM2l::Rotation
            && kernel.tables.has_m2l(level)
    }

    /// The matrix tables of `level` where [`FmmOperator::m2l`]'s dispatch reaches Batched's level
    /// call or Dense's pairs (not pruned, no override leaving it out, no waves, no diagonal form),
    /// else `None` (Classes' levels too). The device operator's matrix M2L (Helmholtz CH7.1c).
    #[cfg(feature = "gpu")]
    pub(in crate::helmholtz) fn matrix_device_level(
        &self,
        level: usize,
    ) -> Option<MatrixTables<'_, T>> {
        let kernel = &self.kernel;
        if level < 2
            || kernel.pruned(level)
            || kernel.m2l_off(level)
            || kernel.plane_wave_level(level).is_some()
            || kernel.diagonal_level(level).is_some()
        {
            return None;
        }
        if let Some(batched) = kernel.batched.as_ref().filter(|b| b.is_batched(level)) {
            return Some(MatrixTables::Batched(batched));
        }
        // Dense's pairs (`driver::m2l` through `Kernel::m2l`, Dense before Classes as there).
        kernel
            .dense
            .as_ref()
            .filter(|dense| dense.is_dense(level))
            .map(MatrixTables::Dense)
    }

    /// The diagonal form's tables of `level` where [`FmmOperator::m2l`]'s dispatch reaches the
    /// diagonal level call (not pruned, no override leaving it out, no waves, the form's tables),
    /// else `None`. The device operator's diagonal M2L (Helmholtz CH7.4b).
    #[cfg(feature = "gpu")]
    pub(in crate::helmholtz) fn diagonal_device_level(
        &self,
        level: usize,
    ) -> Option<&DiagonalLevel<T>> {
        let kernel = &self.kernel;
        if kernel.pruned(level) || kernel.m2l_off(level) || kernel.plane_wave_level(level).is_some()
        {
            return None;
        }
        kernel.diagonal_level(level)
    }

    /// With a device backend (Helmholtz CH7.8; the roadmap's CH7.4b Also): the rank's store of
    /// source signatures sized again for the diagonal levels that `on_host` names alone (the levels
    /// whose M2L the host operator still runs), the store sized at build dropped; the buffer's peak
    /// its bytes from here. A level the device takes never fills it.
    #[cfg(feature = "gpu")]
    pub(in crate::helmholtz) fn size_host_signatures(&mut self, on_host: impl Fn(usize) -> bool) {
        let kernel = &self.kernel;
        self.diagonal_buffer.size_signatures(
            &kernel.diagonal,
            &kernel.diagonal_settings,
            kernel.densities.vectors(),
            on_host,
        );
        self.diagonal_buffer.budget.peak = self.diagonal_buffer.bytes();
    }

    /// The exponential M2L's tables of `level` and the merge's geometry where
    /// [`FmmOperator::m2l`]'s dispatch reaches merge and shift (not pruned, no override leaving it
    /// out, the level's waves), else `None`. The device operator's exponential M2L (Helmholtz
    /// CH7.5d2).
    #[cfg(feature = "gpu")]
    pub(in crate::helmholtz) fn plane_wave_device_level(
        &self,
        level: usize,
    ) -> Option<(&MergeLevel<T>, &MergeGeometry)> {
        let kernel = &self.kernel;
        if kernel.pruned(level) || kernel.m2l_off(level) {
            return None;
        }
        let m2l = kernel.plane_waves.as_ref()?;
        m2l.level(level).map(|merge| (merge, m2l.geometry()))
    }

    /// The planes and vectors of the multipoles as the RCR tables take them (one plane per real
    /// charge column on Yukawa). The device operator's translations (Helmholtz CH7.1b).
    #[cfg(feature = "gpu")]
    pub(crate) fn multipole_columns(&self) -> (usize, usize) {
        self.kernel.multipole_columns()
    }

    /// The planes and vectors of the locals as the RCR tables take them. The device operator's
    /// translations (Helmholtz CH7.1b).
    #[cfg(feature = "gpu")]
    pub(crate) fn local_columns(&self) -> (usize, usize) {
        self.kernel.local_columns()
    }

    /// The path.
    pub fn densities(&self) -> &Densities {
        &self.kernel.densities
    }

    /// The wavenumber.
    pub fn wavenumber(&self) -> Wavenumber {
        self.kernel.k
    }

    /// Whether the target output holds gradients.
    pub fn gradients(&self) -> bool {
        self.kernel.gradients
    }

    /// The RCR tables of the levels: M2M and L2L on every level, the M2L only on the levels with
    /// an RCR pair (`HelmholtzTables::has_m2l`; Helmholtz CH2.2b1, module documentation, "The
    /// tables' build").
    pub fn tables(&self) -> &HelmholtzTables<T> {
        &self.kernel.tables
    }
}

impl<T: SimdScalar> Scratch<T> {
    fn new(kernel: &Kernel<T>) -> Self {
        let p_max = (0..kernel.tables.nlevels())
            .map(|l| kernel.tables.m2l_degree(l))
            .max()
            .unwrap_or(0);
        // The batched M2L's largest n, and m columns per pair of a block (Yukawa: one per real
        // charge column, 2m with complex charges; Helmholtz CH2.1d1).
        let n_batched = kernel.batched.as_ref().map_or(0, |b| {
            (0..b.nlevels())
                .filter(|&l| b.is_batched(l))
                .map(|l| Layout::new(b.degree(l)).len())
                .max()
                .unwrap_or(0)
        });
        let pairs = match n_batched {
            0 => 0,
            _ => kernel.multipole_columns().1 * M2L_BLOCK_TARGETS,
        };
        let dipole_points = if kernel.densities.sources().has_dipoles() {
            kernel.max_leaf_points
        } else {
            0
        };
        Self {
            leaf: LeafScratch::with_vectors(p_max, kernel.densities.vectors()),
            workspace: Workspace::new(p_max),
            // The column buffers of the vectors the tables take (Helmholtz CH9.2a): m, or
            // Yukawa's real columns.
            tables: kernel.tables.scratch_for(kernel.multipole_columns().1),
            classes: kernel
                .classes
                .as_ref()
                .map_or_else(|| ClassScratch::new(0), ClassM2l::scratch),
            first: vec![T::zero(); kernel.densities.local_size(p_max)],
            mapped: vec![[T::zero(); 3]; kernel.max_leaf_points],
            charges: vec![Complex::new(T::zero(), T::zero()); kernel.max_leaf_points],
            strengths: vec![T::zero(); 2 * kernel.max_leaf_points],
            moments: vec![[Complex::new(T::zero(), T::zero()); 3]; dipole_points],
            real_moments: vec![[T::zero(); 3]; dipole_points],
            kernel_moments: vec![T::zero(); 6 * dipole_points],
            widened: vec![T::zero(); 2 * Layout::new(p_max).len()],
            columns: Columns {
                pack: vec![T::zero(); MatrixKernel::<T>::pack_len(n_batched)],
                sources: Vec::with_capacity(pairs),
                targets: Vec::with_capacity(pairs),
            },
            imaginary_columns: Vec::with_capacity(pairs),
            plane: kernel
                .plane_waves
                .as_ref()
                .map(|tables| PlaneScratch::new(tables, kernel.multipole_columns().1)),
            diagonal: DiagonalScratch::new(
                &kernel.diagonal,
                &kernel.diagonal_settings,
                kernel.densities.vectors(),
                kernel.matrix.isa(),
            ),
        }
    }
}

impl<T: SimdScalar> Kernel<T> {
    /// The levels of each matrix family under the setting, at the degrees as run, from
    /// [`level_degrees`](Self::level_degrees)' levels with waves, the levels the time rule took
    /// from them and the override's RCR levels: `select_tables` builds these, and `planned_m2l`
    /// reports them without tables (Helmholtz CH2.1d3c2). An override's RCR takes a level's
    /// tables away (Helmholtz CH4.4b), and so does pruning (Helmholtz CH2.3a): the families
    /// choose from the finest level up, so a pruned level, a coarse one, leaves every finer
    /// level's choice as it was.
    fn matrix_levels(
        &self,
        degrees: &[usize],
        precisions: &Option<Vec<Option<Precision>>>,
        from_waves: &[bool],
        forced_rcr: &[bool],
    ) -> MatrixLevels {
        let kernel = self;
        let choice = kernel.m2l;
        let dense_budget = kernel.dense_budget;
        let pruned = kernel.pruned;
        let unforced = |mut levels: Vec<bool>| {
            for (l, (chosen, &forced)) in levels.iter_mut().zip(forced_rcr).enumerate() {
                *chosen &= !forced && l >= pruned;
            }
            levels
        };
        // Yukawa's matrices have one local plane (Helmholtz CH2.1a, CH2.1d1).
        let local_planes = if kernel.yukawa() { 1 } else { 2 };
        let dense = (choice == HelmholtzM2l::Dense).then(|| {
            unforced(DenseM2l::<T>::select_for(
                degrees,
                dense_budget,
                local_planes,
            ))
        });
        let classes = (choice == HelmholtzM2l::Classes).then(|| {
            unforced(ClassM2l::<T>::select_for(
                degrees,
                dense_budget,
                local_planes,
            ))
        });
        let max_degree = match choice {
            HelmholtzM2l::Batched => Some(usize::MAX),
            HelmholtzM2l::Auto => Some(kernel.auto_max_degree()),
            _ => None,
        };
        let batched = max_degree.map(|max_degree| {
            if choice == HelmholtzM2l::Auto {
                // `select_within`'s choice with the levels that have waves, and those whose
                // tables would be read for too few columns (Helmholtz CH4.0), left out: they
                // take no batched tables and spend none of the budget.
                let mut chosen = vec![false; degrees.len()];
                let mut left = dense_budget;
                for (l, &p) in degrees.iter().enumerate().skip(2).rev() {
                    // A level the diagonal form took from the waves stays the form's.
                    let waves =
                        precisions.as_ref().is_some_and(|w| w[l].is_some()) || from_waves[l];
                    let sparse = kernel
                        .shapes
                        .as_ref()
                        .is_some_and(|shapes| !shapes[l].batched_term(kernel.auto_min_columns(p)));
                    if waves || sparse || p > max_degree {
                        continue;
                    }
                    let bytes = BatchedM2l::<T>::level_bytes_for(p, local_planes);
                    if bytes <= left {
                        left -= bytes;
                        // An override's RCR (Helmholtz CH4.4b) and pruning (Helmholtz CH2.3a)
                        // keep the budget spent, so that every other level's choice stays the
                        // setting's.
                        chosen[l] = !forced_rcr[l] && l >= pruned;
                    }
                }
                chosen
            } else {
                unforced(BatchedM2l::<T>::select_within_for(
                    degrees,
                    dense_budget,
                    max_degree,
                    local_planes,
                ))
            }
        });
        MatrixLevels {
            dense,
            classes,
            batched,
        }
    }

    /// The degrees and M2L choices of the settings, which `select_tables` builds from
    /// (Helmholtz CH2.3b: factored out of it, the same values, so that the range check reads
    /// them before any table is built).
    fn level_degrees(&self, parts: &PoolParts<'_>) -> LevelDegrees {
        let kernel = self;
        // Yukawa's Auto runs Batched or Rotation by its own constants since Helmholtz CH2.1d3a, and
        // the waves by its cost model since CH2.1d3b (below; module documentation, "Yukawa").
        let choice = kernel.m2l;
        // The degrees given, with an override's in their place (Helmholtz CH4.4b): every rule
        // below reads them as it reads the degrees given.
        let mut base = kernel.base_degrees.clone();
        for o in &kernel.overrides {
            if let (Some(p), Some(slot)) = (o.degree, base.get_mut(o.level)) {
                *slot = p;
            }
        }
        // The levels an override puts on RCR, and the diagonal classes it takes off a level.
        let mut forced_rcr = vec![false; base.len()];
        let mut classes_off: Vec<Option<Vec<usize>>> = vec![None; base.len()];
        for o in kernel.overrides.iter().filter(|o| o.level < base.len()) {
            match &o.m2l {
                OverrideM2l::Setting => {}
                OverrideM2l::Rcr | OverrideM2l::Off => forced_rcr[o.level] = true,
                OverrideM2l::RcrClasses(classes) => classes_off[o.level] = Some(classes.clone()),
            }
        }
        // The levels the form choice on the build moves to RCR (Helmholtz CH4.7b2a): an override's
        // RCR at the degree the level would run at.
        for (forced, &moved) in forced_rcr.iter_mut().zip(&kernel.build_rcr) {
            *forced |= moved;
        }
        let k_root = kernel.tables.k_hat(0);
        let tolerance = kernel.tolerances.as_ref().map(LevelTolerances::epsilon);
        // The levels with waves, which the builder's V rule reads too (Helmholtz CHA.11). Under
        // Auto they are the rule's quadratures from the smallest degree on, below the bound on
        // Im κ_l at every tolerance with a quadrature,
        // less those the diagonal form's time rule takes (Helmholtz CH4.3b1).
        let mut precisions = wave_levels::<T>(
            &WaveSettings {
                m2l: choice,
                precision: &kernel.plane_wave_precision,
                auto_plane_wave: kernel.auto_plane_wave,
                min_degree: kernel.auto_plane_wave_min_degree(),
                tolerances: kernel.tolerances.as_ref(),
                floor: kernel.wave_floor,
            },
            k_root,
            &base,
        );
        // No waves on a pruned level, whose M2L never runs (Helmholtz CH2.1d2: Yukawa under
        // PlaneWave; module documentation, "Pruning").
        if let Some(levels) = precisions.as_mut() {
            for precision in levels.iter_mut().take(kernel.pruned) {
                *precision = None;
            }
        }
        // On Yukawa under Auto (Helmholtz CH2.1d3b) a candidate level keeps its waves where the
        // cost model of the machine class puts the waves at their degree p_w below the M2L that
        // Yukawa's Batched rule gives the level at its degree (Helmholtz CH2.1d3a), each on the
        // level's agreed V lists; else that M2L at the degree given (no raise). The diagonal
        // form takes no level of Yukawa.
        let mut yukawa_choices = vec![None; base.len()];
        if let (true, HelmholtzM2l::Auto, Some(levels)) =
            (kernel.yukawa(), choice, precisions.as_mut())
        {
            let costs = kernel.yukawa_m2l_costs();
            let waves = kernel.wave_counts(k_root, levels, parts);
            for (l, precision) in levels.iter_mut().enumerate() {
                if precision.is_none() {
                    continue;
                }
                let p = base[l];
                let p_w = kernel
                    .wave_tolerance(l)
                    .map_or(p, |epsilon| plane_wave_degree(p, epsilon));
                let waves = waves[l];
                let diagonal = kernel.diagonal_settings.shape(l);
                let level = kernel.shapes.as_ref().map_or(
                    LevelShape {
                        pairs: diagonal.pairs(),
                        targets: diagonal.targets,
                    },
                    |shapes| shapes[l],
                );
                let columns = level.batched_columns();
                // The rule's Batched by degree and m̂; the dense budget, which `select_tables`
                // walks from the finest level up, is not modelled (a level it refuses runs
                // Rotation, whose model is the larger: the waves are then judged against Batched).
                let batched = p <= kernel.auto_max_degree()
                    && (kernel.shapes.is_none() || level.batched_term(kernel.auto_min_columns(p)));
                let shape = YukawaLevelShape {
                    targets: diagonal.targets,
                    pairs: diagonal.pairs(),
                    columns,
                };
                let chosen = yukawa_wave_choice(&costs, p, p_w, waves, batched, &shape);
                if !chosen.taken {
                    *precision = None;
                }
                yukawa_choices[l] = Some(chosen);
            }
        }
        // Under the time rule (Helmholtz CH4.3b1, CH4.3b2a) a level with waves in its range
        // keeps the waves unless the form beats them, then runs the cheaper of the form and RCR
        // (`wave_level_choice`), at its resolving degree p_w, which it keeps whatever M2L runs
        // (matched accuracy): the form's classes are the bound's at p_w, and its scratch
        // budget's whole-level fallback comes first (constraint 7).
        let mut from_waves = vec![false; base.len()];
        if let (HelmholtzDiagonal::Auto, HelmholtzM2l::Auto, Some(epsilon), Some(levels)) = (
            kernel.diagonal_settings.choice,
            choice,
            tolerance,
            precisions.as_mut(),
        ) {
            for (l, precision) in levels.iter_mut().enumerate() {
                if precision.is_none() {
                    continue;
                }
                let k_hat = kernel.tables.k_hat(l);
                if !diagonal_auto_in_range(k_hat) {
                    continue;
                }
                // The waves' degree at the level's tolerance (Helmholtz CH2.1d2b; ε here: no level of
                // Yukawa is in the form's range), the form's classes at the FMM's ε or, under
                // `DiagonalTolerance::Level`, at the same level's tolerance (Helmholtz CH5.4b1).
                let p_w = plane_wave_degree(base[l], kernel.wave_tolerance(l).unwrap_or(epsilon));
                let epsilon = kernel
                    .diagonal_settings
                    .level_tolerance(epsilon, kernel.term_tolerance(l));
                let classes =
                    if kernel
                        .diagonal_settings
                        .fits::<T>(l, p_w, kernel.densities.vectors())
                    {
                        diagonal_rule_classes::<T>(
                            p_w,
                            k_hat,
                            epsilon,
                            kernel.diagonal_settings.build,
                            kernel.diagonal_settings.damping,
                        )
                    } else {
                        Vec::new()
                    };
                let shape = kernel.diagonal_settings.shape(l);
                let costs = kernel.wave_costs(p_w, *precision);
                if wave_level_choice(&costs, p_w, &shape, &classes) != WaveLevelChoice::PlaneWave {
                    *precision = None;
                    from_waves[l] = true;
                }
            }
        }
        // The rule's resolving degree on the levels with waves (Helmholtz CH6.1g), under
        // PlaneWave's rule and under Auto, and on those the time rule took from them: the
        // level's stores, its M2L and its leaves at p_w = max(p_l, d), and its translations to
        // and from its parent too unless `PlaneWaveRaise::M2l` keeps them at p_l (Helmholtz
        // CH6.1h).
        let by_rule = choice == HelmholtzM2l::Auto
            || (choice == HelmholtzM2l::PlaneWave
                && kernel.plane_wave_precision == PlaneWavePrecision::Rule);
        // Each level's resolving degree by its waves' tolerance (Helmholtz CH2.1d2b: on Yukawa
        // the term's, `wave_tolerance`; ε elsewhere).
        let mut degrees: Vec<usize> = match (tolerance, &precisions) {
            (Some(_), Some(precisions)) if by_rule => base
                .iter()
                .zip(precisions)
                .zip(&from_waves)
                .enumerate()
                .map(
                    |(l, ((&p, precision), &taken))| match kernel.wave_tolerance(l) {
                        Some(epsilon) if precision.is_some() || taken => {
                            plane_wave_degree(p, epsilon)
                        }
                        _ => p,
                    },
                )
                .collect(),
            _ => base.clone(),
        };
        // An override's RCR (Helmholtz CH4.4b): no waves there, at the degree named, else at
        // the degree the level would run at.
        for (l, _) in forced_rcr.iter().enumerate().filter(|&(_, &f)| f) {
            if let Some(levels) = precisions.as_mut() {
                levels[l] = None;
            }
            from_waves[l] = false;
            // Yukawa's choice reports the override's RCR (Helmholtz CH2.1d3b).
            if let Some(choice) = yukawa_choices[l].as_mut() {
                choice.taken = false;
            }
            if kernel
                .overrides
                .iter()
                .any(|o| o.level == l && o.degree.is_some())
            {
                degrees[l] = base[l];
            }
        }
        // Each level's translations by its raise form at its waves' tolerance (Helmholtz
        // CH2.1d2b).
        let translation = (0..degrees.len())
            .map(
                |l| match kernel.plane_wave_raise.resolved(kernel.wave_tolerance(l)) {
                    PlaneWaveRaise::Rule | PlaneWaveRaise::Level => degrees[l],
                    PlaneWaveRaise::Leaves | PlaneWaveRaise::M2l => base[l],
                },
            )
            .collect();
        LevelDegrees {
            forced_rcr,
            classes_off,
            precisions,
            from_waves,
            yukawa_choices,
            degrees,
            translation,
        }
    }

    /// The wave count per direction of each level's quadrature at its precision (0 where it has
    /// none), from the cache, the missing ones computed on `parts` and kept (Helmholtz CH2.1d3b); the
    /// full count also where Yukawa's waves are halved, so that every rule prices them as the full
    /// waves and chooses as they do (Helmholtz CH2.1d3d, group D's decision 8).
    fn wave_counts(
        &self,
        k_root: Complex<f64>,
        precisions: &[Option<Precision>],
        parts: &PoolParts<'_>,
    ) -> Vec<usize> {
        let key = |l: usize, q: Precision| {
            let kappa = level_kappa(k_root, l);
            (kappa, (kappa.re.to_bits(), kappa.im.to_bits(), q))
        };
        let mut cache = self.wave_counts.lock().expect("the wave counts' lock");
        let missing: Vec<(Complex<f64>, WaveKey)> = precisions
            .iter()
            .enumerate()
            .filter_map(|(l, q)| q.map(|q| key(l, q)))
            .filter(|(_, k)| !cache.contains_key(k))
            .collect();
        let counted = parts.map(missing.len(), &|i| {
            let (kappa, (.., q)) = missing[i];
            // A candidate's κ_l lies in the tables (`select` gives a precision only there).
            Arc::new(Quadrature::new(kappa, q).expect("a candidate level has a quadrature"))
        });
        for ((_, k), quadrature) in missing.into_iter().zip(counted) {
            cache.insert(k, quadrature);
        }
        precisions
            .iter()
            .enumerate()
            .map(|(l, q)| q.map_or(0, |q| cache[&key(l, q).1].wave_count()))
            .collect()
    }

    /// Per level of `precisions` the quadrature [`wave_counts`](Self::wave_counts) has counted
    /// at the level's κ_l and precision, `None` where it counted none (Helmholtz CH4.7b2c): the
    /// counted quadratures the exponential M2L's build takes in place of its own count, at
    /// [`RHO_MAX`], the reach of `Quadrature::new`.
    fn counted_quadratures(
        &self,
        k_root: Complex<f64>,
        precisions: &[Option<Precision>],
    ) -> Vec<Option<Quadrature>> {
        let cache = self.wave_counts.lock().expect("the wave counts' lock");
        precisions
            .iter()
            .enumerate()
            .map(|(l, q)| {
                let kappa = level_kappa(k_root, l);
                q.and_then(|q| cache.get(&(kappa.re.to_bits(), kappa.im.to_bits(), q)))
                    .map(|quadrature| Quadrature::clone(quadrature))
            })
            .collect()
    }

    /// Returns `(translation_levels, m2l_levels)` naming the levels whose translations and coaxial
    /// M2L tables are built by `select_tables` at `level_degrees`.
    fn range_masks(&self, level_degrees: &LevelDegrees) -> (Vec<bool>, Vec<bool>) {
        let degrees = &level_degrees.degrees;
        let precisions = &level_degrees.precisions;
        let nlevels = degrees.len();
        let translation_levels: Vec<bool> =
            (0..nlevels).map(|l| self.translation_built(l)).collect();
        let m2l_levels: Vec<bool> = if self.m2l_tables_everywhere {
            (0..nlevels).map(|l| l >= 2).collect()
        } else {
            let MatrixLevels {
                dense,
                classes,
                batched,
            } = self.matrix_levels(
                degrees,
                precisions,
                &level_degrees.from_waves,
                &level_degrees.forced_rcr,
            );
            let is_matrix: Vec<bool> = (0..nlevels)
                .map(|l| {
                    dense
                        .as_ref()
                        .is_some_and(|d| d.get(l).copied().unwrap_or(false))
                        || classes
                            .as_ref()
                            .is_some_and(|c| c.get(l).copied().unwrap_or(false))
                        || batched
                            .as_ref()
                            .is_some_and(|b| b.get(l).copied().unwrap_or(false))
                })
                .collect();
            let rcr: Vec<bool> = (0..nlevels)
                .map(|l| {
                    l >= 2
                        && precisions
                            .as_ref()
                            .is_none_or(|levels| levels.get(l).is_none_or(Option::is_none))
                        && !is_matrix[l]
                })
                .collect();
            let mut classes_off = level_degrees.classes_off.clone();
            let chosen =
                self.choose_diagonal(degrees, &rcr, &level_degrees.forced_rcr, &mut classes_off);
            let class_count = tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT;
            (0..nlevels)
                .map(|l| {
                    is_matrix[l]
                        || (rcr[l]
                            && !self.pruned(l)
                            && !self.v_free(l)
                            && chosen[l]
                                .as_ref()
                                .is_none_or(|d| d.classes.len() < class_count))
                })
                .collect()
        };
        (translation_levels, m2l_levels)
    }

    /// The range of the RCR tables that `select_tables` would build at `level_degrees` (Helmholtz
    /// CH2.3b, CH7.7; `tetraleaf_tables::helmholtz::range`): refuses degrees whose built
    /// translations or coaxial M2L tables leave `T`'s range, before any table is built.
    ///
    /// Translation pairs are checked only where [`translation_built`](Self::translation_built) is
    /// true. Coaxial M2L tables are checked on every level `l >= 2` under the test hook
    /// `with_m2l_tables_everywhere`; otherwise they are checked on matrix M2L levels
    /// (`Dense`, `Classes`, `Batched`, which build f64 coaxial M2L tables and round the rotated
    /// matrices to `T`) and on unpruned, non-v-free RCR levels that the diagonal form does not
    /// cover in full (all 34 classes). Pruned levels, v-free non-matrix levels, plane-wave levels,
    /// and full 34/34 diagonal levels never build coaxial M2L tables and leave the M2L check.
    fn range(&self, level_degrees: &LevelDegrees, parts: &PoolParts<'_>) -> Result<(), RangeError> {
        let (translation_levels, m2l_levels) = self.range_masks(level_degrees);
        range::check_for_masked(
            range::Width::of::<T>(),
            self.tables.k_hat(0),
            &level_degrees.degrees,
            &translation_levels,
            &m2l_levels,
            parts,
        )
    }

    /// Whether `level` is pruned (module documentation, "Pruning").
    fn pruned(&self, level: usize) -> bool {
        level < self.pruned
    }

    /// Whether the M2M into `level` and the L2L out of it run: not on a pruned level, nor above the
    /// first far level but under the test hook (Helmholtz CH8.3).
    fn translates(&self, level: usize) -> bool {
        !self.pruned(level) && (self.translations_everywhere || level >= self.first_far_level)
    }

    /// Whether the tables hold the translations between `level` and `level` + 1: where they run,
    /// and under the test hook on every pair (Helmholtz CH8.3).
    fn translation_built(&self, level: usize) -> bool {
        self.translations_everywhere || self.translates(level)
    }

    /// Refuses `kind` pairs (V, W or X) that read the expansions of `level` above the first far
    /// level (Helmholtz CH8.3): no translation forms them.
    fn check_far(&self, level: usize, pairs: bool, kind: &str) {
        assert!(
            !pairs || level >= self.first_far_level,
            "{kind} pairs read level {level}'s expansions, above the first far level {} \
             (`with_first_far_level`), which no translation forms",
            self.first_far_level
        );
    }

    /// Whether an override leaves out `level`'s M2L ([`OverrideM2l::Off`], Helmholtz CH2.3f1).
    fn m2l_off(&self, level: usize) -> bool {
        self.overrides
            .iter()
            .any(|o| o.level == level && o.m2l == OverrideM2l::Off)
    }

    /// Whether k is Yukawa's (module documentation, "Yukawa").
    fn yukawa(&self) -> bool {
        self.k.kind() == WavenumberKind::Yukawa
    }

    /// The planes and vectors of the tables' multipoles: one plane per real charge column on
    /// Yukawa, else the densities' planes and m (module documentation, "Yukawa").
    fn multipole_columns(&self) -> (usize, usize) {
        if self.yukawa() {
            (1, self.densities.columns())
        } else {
            (self.densities.multipole_planes(), self.densities.vectors())
        }
    }

    /// The planes and vectors of the tables' locals, as
    /// [`multipole_columns`](Self::multipole_columns).
    fn local_columns(&self) -> (usize, usize) {
        if self.yukawa() {
            (1, self.densities.columns())
        } else {
            (self.densities.local_planes(), self.densities.vectors())
        }
    }

    /// Whether P2M and L2P run the batched kernels (module documentation, "Leaf kernels").
    fn leaves_batched(&self) -> bool {
        self.p2p.is_some() && !self.reference_leaves
    }

    /// The column kernel's mode on `isa`: the named one, else the setting's default (under
    /// [`HelmholtzM2l::Auto`] [`auto_m2l_mul_add`], else [`MulAdd::Separate`]).
    fn mul_add_for(&self, isa: Isa) -> MulAdd {
        self.mul_add.unwrap_or(match self.m2l {
            HelmholtzM2l::Auto => auto_m2l_mul_add(isa),
            _ => MulAdd::Separate,
        })
    }

    /// The crossover of [`HelmholtzM2l::Auto`]: the named one, else the rule's.
    fn auto_max_degree(&self) -> usize {
        self.max_degree.unwrap_or_else(|| {
            if self.yukawa() {
                auto_yukawa_batched_max_degree(self.matrix.isa())
            } else {
                auto_batched_max_degree(self.matrix.isa(), self.densities.multipole_planes())
            }
        })
    }

    /// m* of degree p under [`HelmholtzM2l::Auto`]'s term: the named table's (64 beyond it),
    /// else [`auto_batched_min_columns`] of the column kernel's ISA and the planes
    /// ([`auto_yukawa_batched_min_columns`] of the ISA on Yukawa).
    fn auto_min_columns(&self, p: usize) -> f64 {
        match &self.min_columns {
            Some(table) => table.get(p).copied().unwrap_or(M2L_BLOCK_TARGETS as f64),
            None if self.yukawa() => auto_yukawa_batched_min_columns(self.matrix.isa(), p),
            None => {
                auto_batched_min_columns(self.matrix.isa(), self.densities.multipole_planes(), p)
            }
        }
    }

    /// The diagonal form's time rule's costs: named
    /// ([`with_diagonal_costs`](HelmholtzOperator::with_diagonal_costs)), else those of the
    /// column kernel's ISA (Helmholtz CH4.3b1).
    fn diagonal_costs(&self) -> DiagonalCosts {
        self.diagonal_settings
            .costs
            .map(|(base, _)| base)
            .unwrap_or_else(|| diagonal_costs(self.matrix.isa()))
    }

    fn wave_costs(&self, p_w: usize, precision: Option<Precision>) -> DiagonalCosts {
        let high = self
            .diagonal_settings
            .costs
            .map(|(_, high)| high)
            .unwrap_or_else(|| iprec3_unit(self.matrix.isa().into(), None));
        wave_costs(self.diagonal_costs(), high, p_w, precision)
    }

    /// The levels that take the diagonal form and their classes ([`diagonal::choose`]), from the
    /// degrees as run, the levels whose M2L is RCR's under the setting (`rcr`), the levels an
    /// override puts on RCR (`forced_rcr`, which take every class off their level in
    /// `classes_off`, Helmholtz CH4.4b) and the classes an override takes off: the choice the
    /// tables are built from ([`HelmholtzOperator::build_tables`]) and the one
    /// [`HelmholtzOperator::planned_level_work`] reads (Helmholtz CHA.7e2). No level of Yukawa
    /// takes the form: its high-frequency regime does not occur (proposal §5.5). Nor does a
    /// pruned level, whose M2L never runs (complex k, Helmholtz CH5.1a): no transfer functions,
    /// signatures or buffer for it.
    fn choose_diagonal(
        &self,
        degrees: &[usize],
        rcr: &[bool],
        forced_rcr: &[bool],
        classes_off: &mut [Option<Vec<usize>>],
    ) -> Vec<Option<diagonal::ChosenLevel>> {
        let all: Vec<usize> = (0..tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT).collect();
        for (l, _) in forced_rcr.iter().enumerate().filter(|&(_, &f)| f) {
            classes_off[l] = Some(all.clone());
        }
        let unpruned_rcr: Vec<bool> = rcr
            .iter()
            .enumerate()
            .map(|(l, &r)| r && !self.pruned(l))
            .collect();
        let term_tolerances: Vec<Option<f64>> =
            (0..degrees.len()).map(|l| self.term_tolerance(l)).collect();
        if self.yukawa() {
            vec![None; degrees.len()]
        } else {
            diagonal::choose::<T>(
                &self.diagonal_settings,
                self.tolerances.as_ref().map(LevelTolerances::epsilon),
                &term_tolerances,
                &unpruned_rcr,
                classes_off,
                &self.diagonal_costs(),
                degrees,
                |l| self.tables.k_hat(l),
                self.densities.vectors(),
            )
        }
    }

    /// The smallest degree at which [`HelmholtzM2l::Auto`] takes the exponential M2L: the
    /// named one, else the rule's.
    fn auto_plane_wave_min_degree(&self) -> usize {
        self.plane_wave_min_degree.unwrap_or_else(|| {
            auto_plane_wave_min_degree(self.matrix.isa(), self.densities.multipole_planes())
        })
    }

    /// Whether the setting is [`HelmholtzM2l::Auto`] with the exponential M2L, which runs in
    /// f64 only (CONVENTIONS §3.15, "Precision and range"); on Yukawa by its cost model
    /// (Helmholtz CH2.1d3b).
    fn auto_takes_plane_waves(&self) -> bool {
        auto_takes_plane_waves::<T>(self.m2l, self.auto_plane_wave)
    }

    /// The cost model of Auto's waves on Yukawa: named
    /// ([`with_yukawa_m2l_costs`](HelmholtzOperator::with_yukawa_m2l_costs)), else that of the
    /// column kernel's ISA (Helmholtz CH2.1d3b).
    fn yukawa_m2l_costs(&self) -> YukawaM2lCosts {
        self.yukawa_costs
            .unwrap_or_else(|| yukawa_m2l_costs(self.matrix.isa()))
    }

    /// The tolerance the waves of `level` are chosen for ([`wave_tolerance`]; Helmholtz
    /// CH2.1d2b).
    fn wave_tolerance(&self, level: usize) -> Option<f64> {
        wave_tolerance(self.tolerances.as_ref(), level)
    }

    /// The degree rule's term's tolerance of `level` ([`term_tolerance`]: the waves' before their
    /// floor), which the diagonal form's classes read under `DiagonalTolerance::Level`
    /// (Helmholtz CH5.4b1).
    fn term_tolerance(&self, level: usize) -> Option<f64> {
        term_tolerance(self.tolerances.as_ref(), level)
    }

    /// The degree of `level`'s expansions and M2L.
    fn p(&self, level: usize) -> usize {
        self.tables.m2l_degree(level)
    }

    /// The degree of `level`'s leaf operators (P2M, L2P, P2L into and M2P from its boxes):
    /// its expansions' unless [`PlaneWaveRaise::M2l`] keeps a raised level's at its
    /// translation degree (Helmholtz CH6.1h).
    fn leaf_degree(&self, level: usize) -> usize {
        match self.plane_wave_raise.resolved(self.wave_tolerance(level)) {
            PlaneWaveRaise::M2l => self.tables.degree(level),
            PlaneWaveRaise::Rule | PlaneWaveRaise::Level | PlaneWaveRaise::Leaves => {
                self.tables.m2l_degree(level)
            }
        }
    }

    /// The batched M2L of `level`, if it has tables.
    fn batched(&self, level: usize) -> Option<Batched<'_, T>> {
        let tables = self.batched.as_ref().filter(|b| b.is_batched(level))?;
        // Yukawa: one real plane per charge column in and out (Helmholtz CH2.1d1).
        let (planes, vectors) = self.multipole_columns();
        let local_planes = self.local_columns().0;
        debug_assert_eq!(
            tables.local_planes(),
            local_planes,
            "the tables' local planes"
        );
        Some(Batched {
            tables,
            matrix: &self.matrix,
            planes,
            local_planes,
            vectors,
        })
    }

    /// k̂ of `level` rounded to T.
    fn k_hat(&self, level: usize) -> Complex<T> {
        let k = self.tables.k_hat(level);
        Complex::new(T::from_f64(k.re), T::from_f64(k.im))
    }

    /// log₂ of a frame's radius, a power of two: the difference of two boxes' levels.
    fn levels_apart(frame: &Frame<T>) -> isize {
        frame.radius.to_f64().log2().round() as isize
    }

    /// The level `level` + `j`.
    fn shifted(level: usize, j: isize) -> usize {
        level
            .checked_add_signed(j)
            .expect("a frame's box lies on a level ≥ 0")
    }

    /// The points of a source chunk.
    fn source_points<'a>(&self, sources: &'a [T]) -> &'a [[T; 3]] {
        let n = sources.len() / self.densities.source_point_size();
        &sources.as_chunks::<3>().0[..n]
    }

    /// Vector v's charges of the n sources of `sources` into `out`, as complex values.
    fn charges_of(&self, sources: &[T], n: usize, v: usize, out: &mut [Complex<T>]) {
        assert!(
            n <= out.len(),
            "a leaf has {n} source points, more than max_leaf_points = {}",
            out.len()
        );
        let complex = self.densities.columns() == 2 * self.densities.vectors();
        for (j, q) in out[..n].iter_mut().enumerate() {
            let re = sources[self.densities.charge_index(n, j, v, 0)];
            let im = if complex {
                sources[self.densities.charge_index(n, j, v, 1)]
            } else {
                T::zero()
            };
            *q = Complex::new(re, im);
        }
    }

    /// The moments of the n sources of `sources` times `scale` (a power of two, so exact) into
    /// `out` as complex triples, Im d = 0 for real moments (Helmholtz CH9.0b1).
    fn moments_of(&self, sources: &[T], n: usize, scale: T, out: &mut [[Complex<T>; 3]]) {
        assert!(
            n <= out.len(),
            "a leaf has {n} source points, more than max_leaf_points = {}",
            out.len()
        );
        let d = &self.densities;
        let complex = d.charges() == super::ChargeKind::Complex;
        for (j, m) in out[..n].iter_mut().enumerate() {
            *m = core::array::from_fn(|axis| {
                let re = sources[d.moment_index(n, j, axis, 0)];
                let im = if complex {
                    sources[d.moment_index(n, j, axis, 1)]
                } else {
                    T::zero()
                };
                Complex::new(re * scale, im * scale)
            });
        }
    }

    /// The n source points' offsets y − ĉ from `frame`'s centre into `out`, as the reference's
    /// leaf operators form them (Helmholtz CH9.0c3: the batched dipole P2L's points).
    fn offsets(points: &[[T; 3]], frame: &Frame<T>, out: &mut [[T; 3]]) {
        assert!(
            points.len() <= out.len(),
            "a leaf has {} source points, more than max_leaf_points = {}",
            points.len(),
            out.len()
        );
        for (o, y) in out.iter_mut().zip(points) {
            *o = core::array::from_fn(|i| y[i] - frame.centre[i]);
        }
    }

    /// The n sources' moments of `sources` times `scale` into `out` in the chunk's order, 3 or 6
    /// values per point (Helmholtz CH9.0c3: the batched dipole P2L's moments; each product as
    /// [`moments_of`](Self::moments_of) rounds it).
    fn scaled_moments(&self, sources: &[T], n: usize, scale: T, out: &mut [T]) {
        let d = &self.densities;
        let c = if d.charges() == super::ChargeKind::Complex {
            2
        } else {
            1
        };
        let start = d.moment_index(n, 0, 0, 0);
        assert!(
            3 * c * n <= out.len(),
            "a leaf has {n} source points, more than max_leaf_points = {}",
            out.len() / 6
        );
        for (m, &v) in out[..3 * c * n]
            .iter_mut()
            .zip(&sources[start..start + 3 * c * n])
        {
            *m = v * scale;
        }
    }

    /// Column `part`'s moments (0 Re d, 1 Im d) of the n sources of `sources` times `scale` into
    /// `out`, Yukawa's real triples (Helmholtz CH9.0b1).
    fn moment_column(&self, sources: &[T], n: usize, part: usize, scale: T, out: &mut [[T; 3]]) {
        assert!(
            n <= out.len(),
            "a leaf has {n} source points, more than max_leaf_points = {}",
            out.len()
        );
        let d = &self.densities;
        for (j, m) in out[..n].iter_mut().enumerate() {
            *m = core::array::from_fn(|axis| sources[d.moment_index(n, j, axis, part)] * scale);
        }
    }

    fn p2m(&self, level: usize, sources: &[T], multipole: &mut [T], s: &mut Scratch<T>) {
        let n = self.source_points(sources).len();
        if n == 0 {
            return;
        }
        let (p, q) = (self.leaf_degree(level), self.p(level));
        let p2m = if self.leaves_batched() {
            Densities::p2m_kernel::<T>
        } else {
            Densities::p2m::<T>
        };
        let (k, radius) = (&self.k, self.radii[level]);
        let sources_of = self.densities.sources();
        // The charges' terms, then the dipoles' (Helmholtz CH9.0b1).
        let add = |leaf: &mut LeafScratch<T>, out: &mut [T]| {
            if sources_of.has_charges() {
                p2m(&self.densities, k, radius, p, sources, n, leaf, out);
            }
            if sources_of.has_dipoles() {
                // By the batched kernel (Helmholtz CH9.0c3), or by the reference per point.
                if self.leaves_batched() {
                    self.densities
                        .p2m_dipoles_kernel(k, radius, p, sources, n, leaf, out);
                } else {
                    self.densities
                        .p2m_dipoles(k, radius, p, sources, n, leaf, out);
                }
            }
        };
        if p == q {
            add(&mut s.leaf, multipole);
        } else {
            // At p into zero, then added into the first degrees (PlaneWaveRaise::M2l).
            let first = &mut s.first[..self.densities.multipole_size(p)];
            first.fill(T::zero());
            add(&mut s.leaf, first);
            add_to_first_degrees(first, p, multipole, q);
        }
    }

    fn l2p(&self, level: usize, local: &[T], targets: &[T], output: &mut [T], s: &mut Scratch<T>) {
        if targets.is_empty() {
            return;
        }
        let (p, q) = (self.leaf_degree(level), self.p(level));
        let local = if p == q {
            local
        } else {
            // The first degrees at p (PlaneWaveRaise::M2l).
            let first = &mut s.first[..self.densities.local_size(p)];
            copy_first_degrees(local, q, first, p);
            &*first
        };
        let l2p = if self.leaves_batched() {
            Densities::l2p_kernel::<T>
        } else {
            Densities::l2p::<T>
        };
        l2p(
            &self.densities,
            &self.k,
            self.radii[level],
            p,
            local,
            targets,
            &mut s.leaf,
            output,
            self.gradients,
        );
    }

    fn m2m(&self, level: usize, o: usize, child: &[T], parent: &mut [T], s: &mut Scratch<T>) {
        let (planes, m) = self.multipole_columns();
        self.tables
            .m2m(level, o, child, parent, planes, m, &mut s.tables);
    }

    fn l2l(&self, level: usize, o: usize, parent: &[T], child: &mut [T], s: &mut Scratch<T>) {
        let (planes, m) = self.local_columns();
        self.tables
            .l2l(level, o, parent, child, planes, m, &mut s.tables);
    }

    fn m2l(
        &self,
        (level, d, child): (usize, usize, usize),
        multipole: &[T],
        local: &mut [T],
        s: &mut Scratch<T>,
    ) {
        let (planes, m) = self.multipole_columns();
        if let Some(merge) = self.plane_wave_level(level) {
            return self.plane_wave_pair(merge, (level, d, child), multipole, local, s);
        }
        if self
            .diagonal_level(level)
            .is_some_and(|diagonal| diagonal.m2l.has_offset(d))
        {
            let scratch = s
                .diagonal
                .as_mut()
                .expect("the scratch has the diagonal form's buffers");
            return self.diagonal_pair(level, d, multipole, local, scratch);
        }
        match (&self.dense, &self.classes, self.batched(level)) {
            (Some(dense), _, _) if dense.is_dense(level) => {
                dense.m2l(level, d, multipole, planes, local, m);
            }
            (_, Some(classes), _) if classes.is_class(level) => {
                classes.m2l(level, d, multipole, planes, local, m, &mut s.classes);
            }
            (_, _, Some(batched)) => batched.pair(level, d, multipole, local, &mut s.columns),
            _ => self
                .tables
                .m2l(level, d, multipole, planes, local, m, &mut s.tables),
        }
    }

    /// P2L into a box of `level` from a leaf at `frame` = (ĉ(t|s), r̂(t|s)), in the leaf's
    /// units.
    fn p2l(
        &self,
        level: usize,
        frame: &Frame<T>,
        sources: &[T],
        local: &mut [T],
        s: &mut Scratch<T>,
    ) {
        let points = self.source_points(sources);
        let n = points.len();
        if n == 0 {
            return;
        }
        let (p, q) = (self.leaf_degree(level), self.p(level));
        // r̂(t|s) = r_t / r_s = 2^(l_s − l_t).
        let source_level = Self::shifted(level, Self::levels_apart(frame));
        let units = Level::new(self.k_hat(source_level), frame.radius);
        if self.yukawa() {
            return self.p2l_yukawa((p, q), &units, frame, sources, local, s);
        }
        let size = self.densities.local_size(q) / self.densities.vectors();
        let sources_of = self.densities.sources();
        let batched = self.leaves_batched();
        let Scratch {
            leaf: leaf_scratch,
            workspace,
            charges,
            moments,
            mapped,
            kernel_moments,
            first,
            ..
        } = s;
        // The batched dipole kernel's inputs (Helmholtz CH9.0c3): the points' offsets from ĉ(t|s),
        // as the reference forms them.
        if batched && sources_of.has_dipoles() {
            Self::offsets(points, frame, mapped);
        }
        for (v, local) in local.chunks_exact_mut(size).enumerate() {
            // In the leaf's units the reference forms r_s φ̃; the box holds r_t φ̃: the charges
            // and the moments times r̂(t|s), exactly (a power of two). The charges' terms, then
            // the dipoles' (Helmholtz CH9.0b1).
            if sources_of.has_charges() {
                self.charges_of(sources, n, v, charges);
                for q in &mut charges[..n] {
                    *q = *q * frame.radius;
                }
            }
            let complex = self.densities.charges() == super::ChargeKind::Complex;
            if sources_of.has_dipoles() {
                if batched {
                    self.scaled_moments(sources, n, frame.radius, kernel_moments);
                } else {
                    self.moments_of(sources, n, frame.radius, moments);
                }
            }
            let mut add = |out: &mut [T]| {
                if sources_of.has_charges() {
                    leaf::p2l(p, &units, frame, points, &charges[..n], workspace, out);
                }
                if sources_of.has_dipoles() {
                    if batched {
                        let values = &kernel_moments[..if complex { 6 } else { 3 } * n];
                        let (kernel, scratch) = leaf_scratch.dipole_kernel();
                        let d = LeafMoments { values, complex };
                        kernel.p2l(p, &units, &mapped[..n], d, scratch, out);
                    } else {
                        leaf::p2l_dipoles(p, &units, frame, points, &moments[..n], workspace, out);
                    }
                }
            };
            if p == q {
                add(local);
            } else {
                // At p into zero, then added into the first degrees (PlaneWaveRaise::M2l).
                let first = &mut first[..2 * Layout::new(p).len()];
                first.fill(T::zero());
                add(first);
                add_to_first_degrees(first, p, local, q);
            }
        }
    }

    /// Yukawa's P2L (module documentation, "Yukawa"): per real charge column j its local's
    /// plane j, at degree p into the first degrees of q.
    fn p2l_yukawa(
        &self,
        (p, q): (usize, usize),
        units: &Level<T>,
        frame: &Frame<T>,
        sources: &[T],
        local: &mut [T],
        s: &mut Scratch<T>,
    ) {
        let points = self.source_points(sources);
        let n = points.len();
        let c = self.densities.columns();
        assert!(
            n <= s.strengths.len(),
            "a leaf has {n} source points, more than max_leaf_points = {}",
            s.strengths.len() / 2
        );
        let sources_of = self.densities.sources();
        let batched = self.leaves_batched();
        let Scratch {
            leaf: leaf_scratch,
            workspace,
            strengths,
            real_moments,
            mapped,
            first,
            ..
        } = s;
        if batched && sources_of.has_dipoles() {
            Self::offsets(points, frame, mapped);
        }
        for (j, local) in local.chunks_exact_mut(Layout::new(q).len()).enumerate() {
            // In the leaf's units the reference forms r_s φ̃; the box holds r_t φ̃: the charges
            // and the moments times r̂(t|s), exactly (a power of two). The charges' terms, then
            // the dipoles' of the same column (Helmholtz CH9.0b1).
            let charges = &mut strengths[..n];
            if sources_of.has_charges() {
                for (i, w) in charges.iter_mut().enumerate() {
                    *w = sources[3 * n + i * c + j] * frame.radius;
                }
            }
            if sources_of.has_dipoles() {
                self.moment_column(sources, n, j, frame.radius, real_moments);
            }
            let mut add = |out: &mut [T]| {
                if sources_of.has_charges() {
                    leaf::p2l_yukawa(p, units, frame, points, charges, workspace, out);
                }
                if sources_of.has_dipoles() {
                    let d = &real_moments[..n];
                    if batched {
                        // The column's real moments by the batched kernel (Helmholtz CH9.0c3).
                        let (kernel, scratch) = leaf_scratch.dipole_kernel();
                        let d = LeafMoments {
                            values: d.as_flattened(),
                            complex: false,
                        };
                        kernel.p2l(p, units, &mapped[..n], d, scratch, out);
                    } else {
                        leaf::p2l_dipoles_yukawa(p, units, frame, points, d, workspace, out);
                    }
                }
            };
            if p == q {
                add(local);
            } else {
                // At p into zero, then added into the first degrees (PlaneWaveRaise::M2l).
                let first = &mut first[..Layout::new(p).len()];
                first.fill(T::zero());
                add(first);
                add_to_first_degrees(first, p, local, q);
            }
        }
    }

    /// M2P at the targets of a leaf of `level` from a box at `frame` = (ĉ(s|t), r̂(s|t)), in
    /// the leaf's units.
    fn m2p(
        &self,
        level: usize,
        frame: &Frame<T>,
        multipole: &[T],
        targets: &[T],
        output: &mut [T],
        s: &mut Scratch<T>,
    ) {
        let targets = targets.as_chunks::<3>().0;
        if targets.is_empty() {
            return;
        }
        // r̂(s|t) = r_s / r_t = 2^(l_t − l_s).
        let source_level = Self::shifted(level, -Self::levels_apart(frame));
        let (p, q) = (self.leaf_degree(source_level), self.p(source_level));
        let units = Level::new(self.k_hat(level), frame.radius);
        if self.yukawa() {
            return self.m2p_yukawa((p, q), &units, frame, multipole, targets, output, s);
        }
        let planes = self.densities.multipole_planes();
        let (len, stride) = (Layout::new(p).len(), Layout::new(q).len());
        let Scratch {
            workspace,
            widened,
            first,
            ..
        } = s;
        for (v, multipole) in multipole.chunks_exact(planes * stride).enumerate() {
            // The first degrees at p (PlaneWaveRaise::M2l).
            let multipole = if p == q {
                multipole
            } else {
                let first = &mut first[..planes * len];
                copy_first_degrees(multipole, q, first, p);
                &*first
            };
            let multipole = if planes == 2 {
                multipole
            } else {
                let w = &mut widened[..2 * len];
                w[..len].copy_from_slice(multipole);
                w[len..].fill(T::zero());
                &*w
            };
            self.each_target(v, targets.len(), output, |i, phi, grad| {
                leaf::m2p(
                    p,
                    &units,
                    frame,
                    multipole,
                    &targets[i..=i],
                    workspace,
                    phi,
                    grad,
                );
            });
        }
    }

    /// Yukawa's M2P (module documentation, "Yukawa"): per real charge column j its multipole's
    /// plane j into output column j, whose potentials and gradient triples lie contiguous
    /// (CONVENTIONS §3.13's layout with the output columns as the vectors).
    #[allow(clippy::too_many_arguments)]
    fn m2p_yukawa(
        &self,
        (p, q): (usize, usize),
        units: &Level<T>,
        frame: &Frame<T>,
        multipole: &[T],
        targets: &[[T; 3]],
        output: &mut [T],
        s: &mut Scratch<T>,
    ) {
        let nt = targets.len();
        let d = &self.densities;
        let (potentials, gradients) = output.split_at_mut(d.output_columns() * nt);
        let (len, stride) = (Layout::new(p).len(), Layout::new(q).len());
        let Scratch {
            workspace, first, ..
        } = s;
        for (j, multipole) in multipole.chunks_exact(stride).enumerate() {
            // The first degrees at p (PlaneWaveRaise::M2l).
            let multipole = if p == q {
                multipole
            } else {
                let first = &mut first[..len];
                copy_first_degrees(multipole, q, first, p);
                &*first
            };
            let potential = &mut potentials[j * nt..(j + 1) * nt];
            let gradient = self
                .gradients
                .then(|| &mut gradients.as_chunks_mut::<3>().0[j * nt..(j + 1) * nt]);
            leaf::m2p_yukawa(
                p, units, frame, multipole, targets, workspace, potential, gradient,
            );
        }
    }

    /// P2P at the targets of a leaf of `level` from its own sources (`frame` `None`) or
    /// another leaf's at `frame` = (ĉ(s|t), r̂(s|t)).
    fn p2p(
        &self,
        level: usize,
        frame: Option<&Frame<T>>,
        sources: &[T],
        targets: &[T],
        output: &mut [T],
        s: &mut Scratch<T>,
    ) {
        let points = self.source_points(sources);
        let targets = targets.as_chunks::<3>().0;
        let n = points.len();
        if n == 0 || targets.is_empty() {
            return;
        }
        let k = self.k_hat(level);
        // The moments in the target's units: d̂ r̂(s|t), exactly (a power of two), d̂ for s = t
        // (Helmholtz CH9.0b1).
        let scale = frame.map_or(T::one(), |frame| frame.radius);
        let Scratch {
            mapped,
            charges,
            strengths,
            moments,
            real_moments,
            kernel_moments,
            ..
        } = s;
        let points = match frame {
            None => points,
            Some(frame) => {
                assert!(
                    n <= mapped.len(),
                    "a leaf has {n} source points, more than max_leaf_points = {}",
                    mapped.len()
                );
                let mapped = &mut mapped[..n];
                for (y, u) in mapped.iter_mut().zip(points) {
                    // r̂ u is exact (r̂ is a power of two); the sum rounds once (§3.13).
                    *y = core::array::from_fn(|i| frame.centre[i] + frame.radius * u[i]);
                }
                &*mapped
            }
        };
        if self.yukawa() {
            let buffers = (&mut strengths[..], &mut real_moments[..]);
            return self.p2p_yukawa((k.im, scale), points, sources, targets, output, buffers);
        }
        if self.densities.sources().has_charges() {
            self.p2p_charges(k, points, sources, targets, output, charges);
        }
        if self.densities.sources().has_dipoles() {
            // The dipoles' terms after the charges': by the kernel (Helmholtz CH9.0c2a), or by the
            // reference per target.
            if let Some(kernel) = &self.p2p {
                let frame = (scale, kernel_moments.as_mut_slice());
                self.p2p_dipoles_kernel(kernel, k, points, sources, targets, output, frame);
            } else {
                self.moments_of(sources, n, scale, moments);
                let moments = &moments[..n];
                self.each_target(0, targets.len(), output, |i, phi, grad| {
                    p2p::p2p_dipoles(k, points, moments, &targets[i..=i], phi, grad);
                });
            }
        }
    }

    /// The dipoles' P2P of [`p2p`](Self::p2p) on the complex path by the kernel (Helmholtz
    /// CH9.0c2a): one `evaluate_helmholtz_dipoles` call over every target into the output chunk's
    /// two planes of the one vector, `points` the sources in the target's units. The moments are
    /// the source chunk's (3 or 6 values per point, the kernel's order), or, with `scale` ≠ 1
    /// (r̂(s|t), a power of two), those times `scale` in `buffer`, as [`moments_of`](Self::moments_of)
    /// rounds them.
    #[allow(clippy::too_many_arguments)]
    fn p2p_dipoles_kernel(
        &self,
        kernel: &P2pKernel<T>,
        k: Complex<T>,
        points: &[[T; 3]],
        sources: &[T],
        targets: &[[T; 3]],
        output: &mut [T],
        (scale, buffer): (T, &mut [T]),
    ) {
        let d = &self.densities;
        let n = points.len();
        let c = if d.charges() == super::ChargeKind::Complex {
            2
        } else {
            1
        };
        let start = d.moment_index(n, 0, 0, 0);
        let chunk = &sources[start..start + 3 * c * n];
        let moments = if scale == T::one() {
            chunk
        } else {
            assert!(
                3 * c * n <= buffer.len(),
                "a leaf has {n} source points, more than max_leaf_points = {}",
                buffer.len() / 6
            );
            let scaled = &mut buffer[..3 * c * n];
            for (m, &v) in scaled.iter_mut().zip(chunk) {
                *m = v * scale;
            }
            &*scaled
        };
        let moments = if c == 1 {
            HelmholtzMoments::Real(moments.as_chunks::<3>().0)
        } else {
            HelmholtzMoments::Complex(moments.as_chunks::<6>().0)
        };
        let nt = targets.len();
        let (potentials, gradients) = output.split_at_mut(d.output_columns() * nt);
        let re = d.output_column(0, 0);
        let potential = &mut potentials[re * nt..(re + 2) * nt];
        let gradient = self
            .gradients
            .then(|| &mut gradients.as_chunks_mut::<3>().0[re * nt..(re + 2) * nt]);
        kernel.evaluate_helmholtz_dipoles(k, points, moments, targets, potential, gradient);
    }

    /// The charges' P2P of [`p2p`](Self::p2p) on the complex path: `points` the sources in the
    /// target's units, by the kernel or the reference.
    fn p2p_charges(
        &self,
        k: Complex<T>,
        points: &[[T; 3]],
        sources: &[T],
        targets: &[[T; 3]],
        output: &mut [T],
        charges: &mut [Complex<T>],
    ) {
        let n = points.len();
        let Some(kernel) = &self.p2p else {
            for v in 0..self.densities.vectors() {
                self.charges_of(sources, n, v, charges);
                let charges = &charges[..n];
                self.each_target(v, targets.len(), output, |i, phi, grad| {
                    p2p::p2p(k, points, charges, &targets[i..=i], phi, grad);
                });
            }
            return;
        };
        let d = &self.densities;
        let (m, nt) = (d.vectors(), targets.len());
        // The real columns of a vector's charges: 1 (real) or 2 (complex).
        let c = d.columns() / m;
        // Every vector in one call (Helmholtz CH9.2b): the chunk's charges, point-major, m
        // vectors of c values per source; the outputs' columns c_out v + part, vector after
        // vector, the potentials then the gradients (CONVENTIONS §3.13), each vector's two
        // planes the one-vector call's bits.
        let charges = &sources[3 * n..3 * n + c * m * n];
        let charges = if c == 1 {
            HelmholtzCharges::Real(charges)
        } else {
            HelmholtzCharges::Complex(charges)
        };
        let (potentials, gradients) = output.split_at_mut(d.output_columns() * nt);
        debug_assert_eq!(d.output_column(m - 1, 1) + 1, 2 * m);
        let potential = &mut potentials[..2 * m * nt];
        let gradient = self
            .gradients
            .then(|| &mut gradients.as_chunks_mut::<3>().0[..2 * m * nt]);
        kernel.evaluate_helmholtz_many(k, points, charges, m, targets, potential, gradient);
    }

    /// Yukawa's P2P at κ̂ = `kappa` (module documentation, "Yukawa"): every real charge column j
    /// into output column j, by the kernel in one call over the columns (Helmholtz CH9.2b) or by
    /// the reference column by column; `points` the sources in the target's units. With dipoles
    /// (Helmholtz CH9.0b1) then column j's moments times `scale` (r̂(s|t)), by the kernel
    /// (Helmholtz CH9.0c2a) or the reference: each column takes its charges' terms, then its
    /// dipoles', as the one-column calls did.
    fn p2p_yukawa(
        &self,
        (kappa, scale): (T, T),
        points: &[[T; 3]],
        sources: &[T],
        targets: &[[T; 3]],
        output: &mut [T],
        (strengths, real_moments): (&mut [T], &mut [[T; 3]]),
    ) {
        let d = &self.densities;
        let (n, nt, c) = (points.len(), targets.len(), d.columns());
        let (potentials, gradients) = output.split_at_mut(d.output_columns() * nt);
        if d.sources().has_charges() {
            match &self.p2p {
                // The chunk's charges, point-major (c per source); the output columns one after
                // the other.
                Some(kernel) => kernel.evaluate_yukawa_many(
                    kappa,
                    points,
                    &sources[3 * n..3 * n + c * n],
                    c,
                    targets,
                    &mut potentials[..c * nt],
                    self.gradients
                        .then(|| &mut gradients.as_chunks_mut::<3>().0[..c * nt]),
                ),
                None => {
                    for j in 0..c {
                        let potential = &mut potentials[j * nt..(j + 1) * nt];
                        let gradient = self
                            .gradients
                            .then(|| &mut gradients.as_chunks_mut::<3>().0[j * nt..(j + 1) * nt]);
                        let charges = Self::charge_column(sources, n, c, j, strengths);
                        p2p::p2p_yukawa(kappa, points, charges, targets, potential, gradient);
                    }
                }
            }
        }
        if d.sources().has_dipoles() {
            for j in 0..c {
                self.moment_column(sources, n, j, scale, real_moments);
                let potential = &mut potentials[j * nt..(j + 1) * nt];
                let gradient = self
                    .gradients
                    .then(|| &mut gradients.as_chunks_mut::<3>().0[j * nt..(j + 1) * nt]);
                // By the kernel (Helmholtz CH9.0c2a), or by the reference.
                let moments = &real_moments[..n];
                match &self.p2p {
                    Some(kernel) => kernel.evaluate_yukawa_dipoles(
                        kappa, points, moments, targets, potential, gradient,
                    ),
                    None => p2p::p2p_dipoles_yukawa(
                        kappa, points, moments, targets, potential, gradient,
                    ),
                }
            }
        }
    }

    /// Real charge column j of a Yukawa chunk of n points with c columns: the chunk's own values
    /// for one column, else copied into `strengths`.
    fn charge_column<'a>(
        sources: &'a [T],
        n: usize,
        c: usize,
        j: usize,
        strengths: &'a mut [T],
    ) -> &'a [T] {
        if c == 1 {
            return &sources[3 * n..4 * n];
        }
        assert!(
            n <= strengths.len(),
            "a leaf has {n} source points, more than max_leaf_points = {}",
            strengths.len() / 2
        );
        let w = &mut strengths[..n];
        for (i, q) in w.iter_mut().enumerate() {
            *q = sources[3 * n + i * c + j];
        }
        w
    }

    /// For each of the `nt` targets of vector v: loads its two output columns as complex
    /// values, lets `add` accumulate into them (a potential, and a gradient with
    /// gradients), and stores them back.
    fn each_target(
        &self,
        v: usize,
        nt: usize,
        output: &mut [T],
        mut add: impl FnMut(usize, &mut [Complex<T>], Option<&mut [[Complex<T>; 3]]>),
    ) {
        let d = &self.densities;
        let (re, im) = (d.output_column(v, 0), d.output_column(v, 1));
        for i in 0..nt {
            let (pr, pi) = (d.potential_index(nt, re, i), d.potential_index(nt, im, i));
            let mut phi = [Complex::new(output[pr], output[pi])];
            if self.gradients {
                let mut g = [core::array::from_fn(|axis| {
                    Complex::new(
                        output[d.gradient_index(nt, re, i, axis)],
                        output[d.gradient_index(nt, im, i, axis)],
                    )
                })];
                add(i, &mut phi, Some(&mut g));
                for (axis, c) in g[0].iter().enumerate() {
                    output[d.gradient_index(nt, re, i, axis)] = c.re;
                    output[d.gradient_index(nt, im, i, axis)] = c.im;
                }
            } else {
                add(i, &mut phi, None);
            }
            output[pr] = phi[0].re;
            output[pi] = phi[0].im;
        }
    }
}

/// The bodies above on the shared drivers.
impl<T: SimdScalar> HostKernel<T> for Kernel<T> {
    type Scratch = Scratch<T>;

    #[inline]
    fn vectors(&self) -> usize {
        self.densities.vectors()
    }

    #[inline]
    fn p2m(&self, level: usize, sources: &[T], multipole: &mut [T], s: &mut Scratch<T>) {
        Kernel::p2m(self, level, sources, multipole, s);
    }

    #[inline]
    fn m2m(&self, level: usize, o: usize, child: &[T], parent: &mut [T], s: &mut Scratch<T>) {
        Kernel::m2m(self, level, o, child, parent, s);
    }

    #[inline]
    fn m2l(
        &self,
        level: usize,
        d: usize,
        child: usize,
        multipole: &[T],
        local: &mut [T],
        s: &mut Scratch<T>,
    ) {
        Kernel::m2l(self, (level, d, child), multipole, local, s);
    }

    #[inline]
    fn l2l(&self, level: usize, o: usize, parent: &[T], child: &mut [T], s: &mut Scratch<T>) {
        Kernel::l2l(self, level, o, parent, child, s);
    }

    #[inline]
    fn p2l(
        &self,
        level: usize,
        frame: &Frame<T>,
        sources: &[T],
        local: &mut [T],
        s: &mut Scratch<T>,
    ) {
        Kernel::p2l(self, level, frame, sources, local, s);
    }

    #[inline]
    fn l2p(&self, level: usize, local: &[T], targets: &[T], output: &mut [T], s: &mut Scratch<T>) {
        Kernel::l2p(self, level, local, targets, output, s);
    }

    #[inline]
    fn m2p(
        &self,
        level: usize,
        frame: &Frame<T>,
        multipole: &[T],
        targets: &[T],
        output: &mut [T],
        s: &mut Scratch<T>,
    ) {
        Kernel::m2p(self, level, frame, multipole, targets, output, s);
    }

    #[inline]
    fn p2p(
        &self,
        level: usize,
        frame: Option<&Frame<T>>,
        sources: &[T],
        targets: &[T],
        output: &mut [T],
        s: &mut Scratch<T>,
    ) {
        Kernel::p2p(self, level, frame, sources, targets, output, s);
    }

    #[inline]
    fn batched_m2l(&self, _level: usize) -> Option<(&MatrixSet<T>, &MatrixKernel<T>)> {
        None
    }

    #[inline]
    fn columns(scratch: &mut Scratch<T>) -> &mut Columns<T> {
        &mut scratch.columns
    }
}

impl<T: SimdScalar + Equivalence + Default> FmmSizes for HelmholtzOperator<T> {
    type Value = T;

    /// [`Densities::multipole_size`] at p_l: m (p_l + 1)² or 2 m (p_l + 1)².
    fn multipole_size(&self, level: usize) -> usize {
        self.kernel.densities.multipole_size(self.degree(level))
    }

    /// [`Densities::local_size`] at p_l: 2 m (p_l + 1)².
    fn local_size(&self, level: usize) -> usize {
        self.kernel.densities.local_size(self.degree(level))
    }

    /// [`Densities::source_point_size`]: 3 + c m, or 3 + c (q + 3) with dipoles.
    fn source_point_size(&self) -> usize {
        self.kernel.densities.source_point_size()
    }

    /// 3, the leaf-scaled position.
    fn target_input_point_size(&self) -> usize {
        3
    }

    /// [`Densities::target_output_point_size`]: 2 m, or 8 m with gradients.
    fn target_output_point_size(&self) -> usize {
        self.kernel
            .densities
            .target_output_point_size(self.kernel.gradients)
    }
}

/// Adds the expansions of degree p in `from`, one plane after the other, to the first degrees
/// of as many planes of degree q ≥ p in `to` (`PlaneWaveRaise::M2l`; Helmholtz CH6.1h).
fn add_to_first_degrees<T: SimdScalar>(from: &[T], p: usize, to: &mut [T], q: usize) {
    let (len, stride) = (Layout::new(p).len(), Layout::new(q).len());
    for (from, to) in from.chunks_exact(len).zip(to.chunks_exact_mut(stride)) {
        for (t, &f) in to.iter_mut().zip(from) {
            *t = *t + f;
        }
    }
}

/// Copies the first degrees ≤ p of the planes of degree q in `from` into planes of degree p
/// in `to` (`PlaneWaveRaise::M2l`; Helmholtz CH6.1h).
fn copy_first_degrees<T: SimdScalar>(from: &[T], q: usize, to: &mut [T], p: usize) {
    let (len, stride) = (Layout::new(p).len(), Layout::new(q).len());
    for (from, to) in from.chunks_exact(stride).zip(to.chunks_exact_mut(len)) {
        to.copy_from_slice(&from[..len]);
    }
}

/// Target by target through the shared drivers, but for the M2L of a level with batched
/// tables (module documentation, "Execution" and "M2L").
impl<T: SimdScalar + Equivalence + Default> FmmOperator for HelmholtzOperator<T> {
    fn p2m(&mut self, batch: P2m<'_, T>) {
        if self.kernel.pruned(batch.level) {
            return;
        }
        driver::p2m(&self.kernel, &mut self.execution, batch);
    }

    fn m2m(&mut self, batch: M2m<'_, T>) {
        // The parents' level, pruned or above the first far level (module documentation,
        // "Pruning"; Helmholtz CH8.3).
        if !self.kernel.translates(batch.level) {
            return;
        }
        driver::m2m(&self.kernel, &mut self.execution, batch);
    }

    /// Under [`HelmholtzM2l::Batched`] block by block on the levels with tables, under
    /// [`HelmholtzM2l::PlaneWave`] by merge and shift on the levels with waves (module
    /// documentation, "M2L"), target by target elsewhere.
    fn m2l(&mut self, batch: M2l<'_, T>) {
        let level = batch.level;
        // A pruned level, or one whose M2L an override leaves out (Helmholtz CH2.3f1).
        if self.kernel.pruned(level) || self.kernel.m2l_off(level) {
            return;
        }
        self.kernel.check_far(level, !batch.pairs.is_empty(), "V");
        // A level with waves and no V pair on any rank, which took no tables (Helmholtz CH8.5).
        if self.kernel.wave_left_out(level).is_some() {
            // A count of 0 named for a level the plan gives V pairs would drop its M2L: refused,
            // in every build (one test per level call).
            assert!(
                batch.pairs.is_empty(),
                "level {level}: V pairs on a level whose V-source count was given as 0 \
                 (`with_diagonal_sources`), which took no waves"
            );
            return;
        }
        if self.kernel.plane_wave_level(level).is_some() {
            self.plane_wave_m2l(batch);
        } else if self.kernel.diagonal_level(level).is_some() {
            self.diagonal_m2l(batch);
        } else {
            match self.kernel.batched(level) {
                Some(batched) => {
                    // The block width: named, or by the level's boxes and the threads that
                    // run the call (Helmholtz CH4.0), which changes no bit.
                    let threads = match (&self.execution.pool, self.execution.serial) {
                        (Some(pool), false) => pool.current_num_threads(),
                        _ => 1,
                    };
                    let boxes = batch.locals.len();
                    let width = self
                        .kernel
                        .block_targets
                        .unwrap_or_else(|| batched_block_targets(boxes, threads));
                    let n = batched.n(level);
                    // The row slices (Helmholtz CH4.0f): full blocks cut by rows on a level of
                    // fewer blocks than threads, which changes no bit either.
                    let (slices, width) = match self.kernel.batched_rows {
                        BatchedRows::Off => (1, width),
                        BatchedRows::Slices(slices) => (slices.clamp(1, n.max(1)), width),
                        BatchedRows::Auto if self.kernel.block_targets.is_some() => (1, width),
                        BatchedRows::Auto => match batched_row_slices(boxes, threads, n) {
                            1 => (1, width),
                            slices => (slices, M2L_BLOCK_TARGETS),
                        },
                    };
                    if slices > 1 {
                        let cuts = batched_row_cuts(n, slices);
                        batched.m2l_rows(&mut self.execution, batch, width, &cuts, |s| {
                            (&mut s.columns, &mut s.imaginary_columns)
                        });
                    } else {
                        batched.m2l(&mut self.execution, batch, width, |s| &mut s.columns)
                    }
                }
                None if self.m2l_on(level) == HelmholtzM2l::Rotation => {
                    // A level with no V pair on any rank took no M2L tables (Helmholtz CH4.7a).
                    if !self.kernel.tables.has_m2l(level) && self.kernel.v_free(level) {
                        assert!(
                            batch.pairs.is_empty(),
                            "level {level}: V pairs on a level given as free of them, which took \
                             no M2L tables"
                        );
                        return;
                    }
                    self.rotation_m2l(batch);
                }
                None => driver::m2l(&self.kernel, &mut self.execution, batch),
            }
        }
    }

    fn p2l(&mut self, batch: P2l<'_, T>) {
        if self.kernel.pruned(batch.level) {
            return;
        }
        self.kernel.check_far(batch.level, !batch.x.is_empty(), "X");
        driver::p2l(&self.kernel, &mut self.execution, batch);
    }

    fn l2l(&mut self, batch: L2l<'_, T>) {
        // The children's level; the parents' locals are zero on a pruned level and above the
        // first far level (Helmholtz CH8.3).
        if !self.kernel.translates(batch.level - 1) {
            return;
        }
        driver::l2l(&self.kernel, &mut self.execution, batch);
    }

    fn l2p(&mut self, batch: L2p<'_, T>) {
        if self.kernel.pruned(batch.level) {
            return;
        }
        driver::l2p(&self.kernel, &mut self.execution, batch);
    }

    fn m2p(&mut self, batch: M2p<'_, T>) {
        // The W sources' level (Helmholtz CH2.3g; `skips`).
        if self.kernel.pruned(batch.level + 1) {
            return;
        }
        // The W pairs read the multipoles of the next finer level.
        self.kernel
            .check_far(batch.level + 1, !batch.w.is_empty(), "W");
        driver::m2p(&self.kernel, &mut self.execution, batch);
    }

    fn p2p(&mut self, batch: P2p<'_, T>) {
        driver::p2p(&self.kernel, &mut self.execution, batch);
    }
}

/// The same bodies pair by pair, for `tetraleaf_plan::operator::PerPair` and the tests: the
/// level from the keys, the octant or offset index as given (debug builds check it
/// against the keys), the frames from the keys, the self pair of P2P by
/// `source == target`. Serial, on the first scratch set.
impl<T: SimdScalar + Equivalence + Default> PairOperator for HelmholtzOperator<T> {
    fn p2m(&mut self, leaf: MortonKey, sources: &[T], multipole: &mut [T]) {
        let level = morton::level(leaf) as usize;
        if self.kernel.pruned(level) {
            return;
        }
        self.kernel
            .p2m(level, sources, multipole, self.execution.first());
    }

    fn m2m(
        &mut self,
        child: MortonKey,
        parent: MortonKey,
        octant: usize,
        child_multipole: &[T],
        parent_multipole: &mut [T],
    ) {
        debug_check_octant(child, parent, octant);
        let level = morton::level(parent) as usize;
        if !self.kernel.translates(level) {
            return;
        }
        self.kernel.m2m(
            level,
            octant,
            child_multipole,
            parent_multipole,
            self.execution.first(),
        );
    }

    fn m2l(
        &mut self,
        source: MortonKey,
        target: MortonKey,
        offset: usize,
        source_multipole: &[T],
        target_local: &mut [T],
    ) {
        debug_assert_eq!(
            offset_index(source, target),
            offset,
            "the offset index of a V-list pair disagrees with its keys"
        );
        let level = morton::level(target) as usize;
        if self.kernel.pruned(level) {
            return;
        }
        self.kernel.check_far(level, true, "V");
        let child = morton::child_index(target);
        self.kernel.m2l(
            (level, offset, child),
            source_multipole,
            target_local,
            self.execution.first(),
        );
    }

    fn p2l(&mut self, source: MortonKey, target: MortonKey, sources: &[T], local: &mut [T]) {
        let level = morton::level(target) as usize;
        if self.kernel.pruned(level) {
            return;
        }
        self.kernel.check_far(level, true, "X");
        let frame = relative_frame(target, source);
        self.kernel
            .p2l(level, &frame, sources, local, self.execution.first());
    }

    fn l2l(
        &mut self,
        parent: MortonKey,
        child: MortonKey,
        octant: usize,
        parent_local: &[T],
        child_local: &mut [T],
    ) {
        debug_check_octant(child, parent, octant);
        let level = morton::level(child) as usize;
        if !self.kernel.translates(level - 1) {
            return;
        }
        self.kernel.l2l(
            level,
            octant,
            parent_local,
            child_local,
            self.execution.first(),
        );
    }

    fn l2p(&mut self, leaf: MortonKey, local: &[T], target_input: &[T], output: &mut [T]) {
        let level = morton::level(leaf) as usize;
        if self.kernel.pruned(level) {
            return;
        }
        self.kernel
            .l2p(level, local, target_input, output, self.execution.first());
    }

    fn m2p(
        &mut self,
        source: MortonKey,
        target: MortonKey,
        source_multipole: &[T],
        target_input: &[T],
        target_output: &mut [T],
    ) {
        let level = morton::level(target) as usize;
        // The W source's level (Helmholtz CH2.3g; `skips`).
        if self.kernel.pruned(morton::level(source) as usize) {
            return;
        }
        self.kernel
            .check_far(morton::level(source) as usize, true, "W");
        let frame = relative_frame(source, target);
        self.kernel.m2p(
            level,
            &frame,
            source_multipole,
            target_input,
            target_output,
            self.execution.first(),
        );
    }

    fn p2p(
        &mut self,
        source: MortonKey,
        target: MortonKey,
        sources: &[T],
        target_input: &[T],
        target_output: &mut [T],
    ) {
        let frame = (source != target).then(|| relative_frame(source, target));
        let level = morton::level(target) as usize;
        self.kernel.p2p(
            level,
            frame.as_ref(),
            sources,
            target_input,
            target_output,
            self.execution.first(),
        );
    }
}

#[cfg(test)]
mod tests {
    use tetraleaf_math::Complex;
    use tetraleaf_octree::PhysicalBox;
    use tetraleaf_tables::helmholtz::plane_wave::Precision;

    use super::{
        AUTO_WAVE_FLOOR_FACTOR, AUTO_WAVE_FLOOR_MAX_TOLERANCE, DEFAULT_BLOCK_BUDGET, DiagonalCosts,
        HelmholtzDiagonal, HelmholtzM2l, HelmholtzOperator, PlaneWavePrecision, WaveFloor,
        WaveSettings, YukawaM2lCosts, wave_levels,
    };
    use crate::geometry::{Domain, radius};
    use crate::helmholtz::{ChargeKind, DegreeRule, Densities, LevelTolerances, Wavenumber};
    use crate::operator::SimdScalar;

    #[test]
    fn high_precision_mixed_ranks() {
        use crate::operator::Isa;
        let fallback = super::diagonal_costs(Isa::Avx2);
        let mixed = |isa: Isa, p| {
            let fit = super::iprec3_unit(isa.into(), None);
            let other = super::iprec3_unit(Isa::Avx2.into(), None);
            let agreed = std::array::from_fn(|i| fit[i].max(other[i]));
            super::wave_costs(fallback, agreed, p, Some(Precision::Iprec3)).plane_wave
        };
        assert_eq!(
            mixed(Isa::Avx512, 45),
            [super::super::machine::IPREC3_AVX512, 0.0]
        );
        assert_eq!(mixed(Isa::Avx512, 150), fallback.plane_wave);
        assert_eq!(mixed(Isa::Neon, 45), fallback.plane_wave);
    }

    #[test]
    fn high_precision_price_without_wave_tables() {
        use crate::operator::Isa;
        let k = Wavenumber::new(20.0, 0.0).unwrap();
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        let op = HelmholtzOperator::<f64>::unbuilt(
            k,
            densities,
            &unit_domain(),
            &[0, 0, 45],
            false,
            8,
            DEFAULT_BLOCK_BUDGET,
        )
        .unwrap()
        .with_plane_wave_tolerance(Some(1e-8))
        .with_m2l(HelmholtzM2l::Rotation, 0)
        .with_agreed_costs(Some((
            super::diagonal_costs(Isa::Neon),
            super::iprec3_unit(Isa::Neon.into(), None),
        )));
        assert_eq!(op.plane_wave_precision(2), None);
        assert_eq!(
            op.modelled_wave_costs(2, 45).plane_wave,
            [super::super::machine::IPREC3_NEON, 0.0]
        );
    }

    #[test]
    fn high_precision_wave_prices() {
        use crate::operator::Isa;
        use Precision::{Iprec2, Iprec3};

        for isa in [Isa::Neon, Isa::Avx512, Isa::Avx2, Isa::Scalar] {
            let base = super::diagonal_costs(isa);
            let unit = super::iprec3_unit(isa.into(), None);
            let price = |p, ip| super::wave_costs(base, unit, p, Some(ip));
            assert_eq!(price(40, Iprec3), base);
            assert_eq!(price(41, Iprec2), base);
            let expected = match isa {
                Isa::Neon => [super::super::machine::IPREC3_NEON, 0.0],
                Isa::Avx512 => [super::super::machine::IPREC3_AVX512, 0.0],
                _ => base.plane_wave,
            };
            assert_eq!(
                price(41, Iprec3),
                DiagonalCosts {
                    plane_wave: expected,
                    ..base
                }
            );
            for backend in [crate::fmm::Backend::Cuda, crate::fmm::Backend::Metal] {
                let machine = super::Machine::new(isa, backend);
                let [a, b] = super::diagonal_costs(machine).plane_wave;
                assert_eq!(super::iprec3_unit(machine, None), [0.0, a, b]);
            }
            // Naming even the base table explicitly pins its wave unit.
            let [a, b] = base.plane_wave;
            assert_eq!(super::iprec3_unit(isa.into(), Some(base)), [0.0, a, b]);
        }
    }

    /// Small degrees (the tables dominate the test's time), each with waves under the rule.
    const DEGREES: [usize; 6] = [0, 0, 3, 4, 6, 8];

    /// Every level's quadrature in the operator built with `settings` at k, and in
    /// `wave_levels` of the same settings (Helmholtz CHA.11): the builder's V rule reads the
    /// second, so the two must be one choice.
    fn check<T: SimdScalar>(k: Wavenumber, settings: &WaveSettings<'_>) {
        let domain = unit_domain();
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        // The settings first and the tables once, as `HelmholtzFmmBuilder::build` does.
        let unbuilt = || {
            HelmholtzOperator::<T>::unbuilt(
                k,
                densities,
                &domain,
                &DEGREES,
                false,
                8,
                DEFAULT_BLOCK_BUDGET,
            )
            .unwrap()
            .with_level_tolerances(settings.tolerances.cloned())
            .with_m2l_plane_wave_min_degree(Some(settings.min_degree))
            .with_auto_plane_wave(settings.auto_plane_wave)
            .with_wave_floor(settings.floor)
            .with_plane_wave_precision(settings.precision.clone())
            // On Yukawa under Auto free waves keep every candidate (Helmholtz CH2.1d3b); the
            // machine's costs, below, keep some.
            .with_yukawa_m2l_costs(Some(FREE_YUKAWA))
            .with_m2l(settings.m2l, 0)
        };
        let op = unbuilt().build_tables();
        let machine = (k.re() == 0.0 && settings.m2l == HelmholtzM2l::Auto)
            .then(|| unbuilt().with_yukawa_m2l_costs(None).build_tables());
        // The diagonal form's time rule at free costs takes levels from the waves after the
        // plan (Helmholtz CH4.3b1): the operator's levels with waves then lie within the
        // function's.
        let free = unbuilt()
            .with_diagonal(HelmholtzDiagonal::Auto)
            .with_diagonal_costs(Some(FREE_DIAGONAL))
            .build_tables();
        let r0 = radius(0, &domain);
        let k_root = Complex::new(k.re() * r0, k.im() * r0);
        let levels = wave_levels::<T>(settings, k_root, &DEGREES);
        let operator: Vec<Option<Precision>> = (0..DEGREES.len())
            .map(|l| op.plane_wave_precision(l))
            .collect();
        let chosen: Vec<Option<Precision>> = match &levels {
            Some(levels) => levels.clone(),
            None => vec![None; DEGREES.len()],
        };
        let case = format!("k {k:?}, {settings:?}, {}", std::any::type_name::<T>());
        assert_eq!(chosen, operator, "{case}");
        for (l, chosen) in chosen.iter().enumerate() {
            for waves in [
                Some(free.plane_wave_precision(l)),
                machine.as_ref().map(|m| m.plane_wave_precision(l)),
            ]
            .into_iter()
            .flatten()
            {
                assert!(waves.is_none() || waves == *chosen, "{case}, level {l}");
            }
        }
        // The levels' tolerances the same (Helmholtz CH2.1d2b).
        for l in 0..DEGREES.len() {
            assert_eq!(
                settings.level_tolerance(l),
                op.plane_wave_tolerance(l),
                "{case}, level {l}"
            );
        }
        // `None` exactly where the setting runs no exponential M2L (on Yukawa under Auto since
        // Helmholtz CH2.1d3b, with its candidates).
        let runs = settings.m2l == HelmholtzM2l::PlaneWave
            || (settings.m2l == HelmholtzM2l::Auto
                && settings.auto_plane_wave
                && std::mem::size_of::<T>() == std::mem::size_of::<f64>());
        assert_eq!(levels.is_some(), runs, "{case}");
    }

    /// The unit cube, the domain of every case.
    fn unit_domain() -> Domain {
        Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap()
    }

    /// ε on every level of [`DEGREES`], or none.
    fn uniform(tolerance: Option<f64>) -> Option<LevelTolerances> {
        tolerance.map(|e| LevelTolerances::uniform(e, DEGREES.len()))
    }

    /// The settings of one k and tolerance: PlaneWave's rule and named precisions, Auto with
    /// waves on at two smallest degrees and off, and another M2L.
    fn settings<'a>(
        tolerances: Option<&'a LevelTolerances>,
        precisions: [&'a PlaneWavePrecision; 3],
    ) -> Vec<WaveSettings<'a>> {
        let [rule, ..] = precisions;
        let plane_wave = precisions.map(|precision| WaveSettings {
            m2l: HelmholtzM2l::PlaneWave,
            precision,
            auto_plane_wave: false,
            min_degree: 0,
            tolerances,
            floor: WaveFloor::Kept,
        });
        let auto =
            [(true, 0), (true, 6), (false, 0)].map(|(auto_plane_wave, min_degree)| WaveSettings {
                m2l: HelmholtzM2l::Auto,
                precision: rule,
                auto_plane_wave,
                min_degree,
                tolerances,
                floor: WaveFloor::Kept,
            });
        let rotation = WaveSettings {
            m2l: HelmholtzM2l::Rotation,
            precision: precisions[1],
            auto_plane_wave: true,
            min_degree: 0,
            tolerances,
            floor: WaveFloor::Kept,
        };
        plane_wave
            .into_iter()
            .chain(auto)
            .chain([rotation])
            .collect()
    }

    /// Costs under which Auto on Yukawa keeps every candidate level's waves.
    const FREE_YUKAWA: YukawaM2lCosts = YukawaM2lCosts {
        waves: [0.0; 3],
        rotation: [1.0; 3],
        batched: [1.0; 4],
    };

    /// Costs under which the diagonal form beats every other M2L wherever a class passes.
    const FREE_DIAGONAL: DiagonalCosts = DiagonalCosts {
        s2f: [0.0, 0.0],
        f2r: [0.0, 0.0],
        pair: [0.0, 0.0],
        rotation: [1.0, 1.0],
        plane_wave: [1e12, 1e12],
    };

    /// The levels with waves under every setting that chooses them (Helmholtz CHA.11), at no
    /// tolerance and four, for real k and, under Auto, damped k (Im κ₂ = 25 ≥ 5π), f64 and
    /// (where the gate reads it) f32; and where κ₂ lies outside the tables, by its real part
    /// and by its imaginary part, so that named precisions take no waves there (the builder
    /// assumed they did before CHA.11). The operator calls `wave_levels` itself, so the test
    /// guards the levels its tables build against the function; Auto's and the rule's choice
    /// are checked against their definitions in `tests/helmholtz/plane_wave.rs`. On Yukawa under
    /// Auto (Helmholtz CH2.1d3b) the function's levels are the candidates: the operator's at
    /// free waves, a subset at the machine's costs.
    #[test]
    fn wave_levels_are_the_operators() {
        use Precision::{Iprec1, Iprec2, Iprec3};
        let rule = PlaneWavePrecision::Rule;
        let named = PlaneWavePrecision::PerLevel(vec![Some(Iprec2); 64]);
        let mixed = PlaneWavePrecision::PerLevel(vec![
            Some(Iprec3),
            None,
            Some(Iprec1),
            None,
            Some(Iprec2),
        ]);
        for k in [
            Wavenumber::new(20.0, 0.0).unwrap(),
            Wavenumber::new(20.0, 100.0).unwrap(),
        ] {
            for tolerance in [None, Some(1e-3), Some(1e-6), Some(1e-8), Some(1e-9)] {
                let tolerances = uniform(tolerance);
                for settings in settings(tolerances.as_ref(), [&rule, &named, &mixed]) {
                    // The damping bound is Auto's alone.
                    if k.im() > 0.0 && settings.m2l == HelmholtzM2l::PlaneWave {
                        continue;
                    }
                    check::<f64>(k, &settings);
                    if settings.m2l != HelmholtzM2l::PlaneWave {
                        check::<f32>(k, &settings);
                    }
                }
            }
        }
        // κ_l = 400 · 2⁻ˡ: level 2 outside the tables (Re κ₂ = 100 ≥ 16π), levels 3–5 inside;
        // κ_l = (20 + 200i) 2⁻ˡ: level 2 outside them by its damping (Im κ₂ = 50 ≥ 12π).
        for k in [
            Wavenumber::new(400.0, 0.0).unwrap(),
            Wavenumber::new(20.0, 200.0).unwrap(),
        ] {
            for tolerance in [None, Some(1e-6)] {
                let tolerances = uniform(tolerance);
                for settings in &settings(tolerances.as_ref(), [&rule, &named, &mixed])[..4] {
                    check::<f64>(k, settings);
                }
            }
        }
        // Yukawa with the degree rule's term (Helmholtz CH2.1d2b), whose levels take tighter
        // precisions and degrees than ε's at κ = 30 (c κ a₀ = 13), under Auto the candidates of
        // its cost model (Helmholtz CH2.1d3b); and the term on real k, which ignores it.
        for k in [
            Wavenumber::new(0.0, 30.0).unwrap(),
            Wavenumber::new(20.0, 0.0).unwrap(),
        ] {
            for tolerance in [None, Some(1e-3), Some(1e-6), Some(1e-8)] {
                // The default rule's tolerances: on Yukawa its term's (`CH2_3D2_YUKAWA`), on real k ε.
                let tolerances = tolerance.map(|e| {
                    DegreeRule::CALIBRATED.level_tolerances(&k, &unit_domain(), DEGREES.len(), e)
                });
                for settings in settings(tolerances.as_ref(), [&rule, &named, &mixed]) {
                    check::<f64>(k, &settings);
                }
            }
        }
    }

    /// Auto's waves near their floor (Helmholtz CH2.3j): under [`WaveFloor::Below`] a Yukawa level
    /// whose ε_l times F lies below ε takes no waves at ε < 2·10⁻⁸, each other level keeps
    /// [`WaveFloor::Kept`]'s precision; at ε ≥ 2·10⁻⁸, on complex k and under PlaneWave nothing
    /// changes; the operator agrees with `wave_levels`. ε_l by hand.
    #[test]
    fn levels_near_the_waves_floor_take_no_waves() {
        let rule = PlaneWavePrecision::Rule;
        assert!(!WaveFloor::Kept.below_range(1e-8, 1e-20));
        let floor = WaveFloor::default();
        assert_eq!(floor, WaveFloor::Below(AUTO_WAVE_FLOOR_FACTOR));
        assert_eq!(AUTO_WAVE_FLOOR_MAX_TOLERANCE, 2e-8);
        assert!(floor.below_range(1e-8, 6.6e-12));
        assert!(floor.below_range(1.99e-8, 1.3e-11));
        assert!(!floor.below_range(1e-8, 6.7e-12));
        assert!(!floor.below_range(2e-8, 1e-20));
        for k in [
            Wavenumber::new(0.0, 30.0).unwrap(),
            Wavenumber::new(10.0, 30.0).unwrap(),
        ] {
            let yukawa = k.re() == 0.0;
            for (epsilon, below) in [(1e-8, true), (1.5e-8, true), (2e-8, false), (1e-7, false)] {
                // Levels 3 and 5 below ε / F, level 4 above it.
                let levels = vec![
                    epsilon,
                    epsilon,
                    epsilon,
                    5e-4 * epsilon,
                    1e-3 * epsilon,
                    1e-4 * epsilon,
                ];
                let tolerances = LevelTolerances::new(epsilon, levels.clone());
                for m2l in [HelmholtzM2l::Auto, HelmholtzM2l::PlaneWave] {
                    let settings = |floor| WaveSettings {
                        m2l,
                        precision: &rule,
                        auto_plane_wave: true,
                        min_degree: 0,
                        tolerances: Some(&tolerances),
                        floor,
                    };
                    let r0 = radius(0, &unit_domain());
                    let k_root = Complex::new(k.re() * r0, k.im() * r0);
                    let kept = wave_levels::<f64>(&settings(WaveFloor::Kept), k_root, &DEGREES)
                        .expect("waves");
                    let chosen =
                        wave_levels::<f64>(&settings(floor), k_root, &DEGREES).expect("waves");
                    let case = format!("k {k:?}, ε {epsilon:e}, {m2l:?}");
                    assert!(kept[2..].iter().all(Option::is_some), "{case}: {kept:?}");
                    for (l, (kept, chosen)) in kept.iter().zip(&chosen).enumerate() {
                        let left = below
                            && yukawa
                            && m2l == HelmholtzM2l::Auto
                            && levels[l] * AUTO_WAVE_FLOOR_FACTOR < epsilon;
                        assert_eq!(*chosen, kept.filter(|_| !left), "{case}, level {l}");
                    }
                    check::<f64>(k, &settings(floor));
                }
            }
        }
    }

    /// `Kernel::range_masks` skips coaxial M2L checks on full 34/34 diagonal levels, pruned
    /// levels, and v-free RCR levels, while keeping partial diagonal levels, matrix M2L levels,
    /// and `m2l_tables_everywhere`.
    #[test]
    fn range_masks_match_built_coaxial_tables() {
        let domain = unit_domain();
        let class_count = tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT;
        let masks = |op: &HelmholtzOperator<f32, super::Unbuilt>| {
            let parts = super::PoolParts(None);
            let ld = op.kernel.level_degrees(&parts);
            op.kernel.range_masks(&ld)
        };

        // Full 34/34 diagonal in f32 (kD = 220, k̂₂ = 27.5, q = 55, ε = 1e-4): leaves M2L check.
        let k_hf = Wavenumber::new(220.0, 0.0).unwrap();
        let d_hf = Densities::new(k_hf.kind(), ChargeKind::Complex, 1);
        let rcr_only =
            HelmholtzOperator::<f32>::unbuilt(k_hf, d_hf, &domain, &[0, 0, 55], false, 8, 0)
                .unwrap()
                .with_m2l(HelmholtzM2l::Rotation, 0);
        assert_eq!(masks(&rcr_only).1, vec![false, false, true]);

        let diag_full =
            HelmholtzOperator::<f32>::unbuilt(k_hf, d_hf, &domain, &[0, 0, 55], false, 8, 0)
                .unwrap()
                .with_m2l(HelmholtzM2l::Rotation, 0)
                .with_diagonal(HelmholtzDiagonal::Tolerance(1e-4));
        assert_eq!(masks(&diag_full).1, vec![false, false, false]);
        let diag_full_built = diag_full.build_tables();
        assert_eq!(
            diag_full_built.diagonal_classes(2).map(|c| c.len()),
            Some(class_count)
        );
        assert!(!diag_full_built.tables().has_m2l(2));

        // Partial diagonal (< 34 classes, kD = 40 + 2i, q = 20, ε = 1e-4) keeps M2L check.
        let k_mid = Wavenumber::new(40.0, 2.0).unwrap();
        let d_mid = Densities::new(k_mid.kind(), ChargeKind::Complex, 1);
        let diag_part =
            HelmholtzOperator::<f32>::unbuilt(k_mid, d_mid, &domain, &[0, 0, 20], false, 8, 0)
                .unwrap()
                .with_m2l(HelmholtzM2l::Rotation, 0)
                .with_diagonal(HelmholtzDiagonal::Tolerance(1e-4));
        assert_eq!(masks(&diag_part).1, vec![false, false, true]);
        let built_part = diag_part.build_tables();
        let classes = built_part
            .diagonal_classes(2)
            .expect("level 2 should select partial diagonal classes");
        assert!(!classes.is_empty() && classes.len() < class_count);
        assert!(built_part.tables().has_m2l(2));

        // Dense matrix M2L keeps M2L check even on a v-free level because DenseM2l::build builds
        // f64 coaxial M2L tables for it; v-free RCR skips it; m2l_tables_everywhere checks all l >= 2.
        let k_low = Wavenumber::new(2.4, 0.0).unwrap();
        let d_low = Densities::new(k_low.kind(), ChargeKind::Complex, 1);
        let dense_vfree =
            HelmholtzOperator::<f32>::unbuilt(k_low, d_low, &domain, &[0, 0, 8], false, 8, 0)
                .unwrap()
                .with_m2l(HelmholtzM2l::Dense, usize::MAX)
                .with_v_free_levels(vec![false, false, true]);
        assert_eq!(masks(&dense_vfree).1, vec![false, false, true]);

        let rcr_vfree =
            HelmholtzOperator::<f32>::unbuilt(k_low, d_low, &domain, &[0, 0, 8], false, 8, 0)
                .unwrap()
                .with_m2l(HelmholtzM2l::Rotation, 0)
                .with_v_free_levels(vec![false, false, true]);
        assert_eq!(masks(&rcr_vfree).1, vec![false, false, false]);

        let everywhere = rcr_vfree.with_m2l_tables_everywhere(true);
        assert_eq!(masks(&everywhere).1, vec![false, false, true]);

        // Pruned and above-first-far translation pairs leave the translation mask;
        // `with_translations_everywhere(true)` restores every level pair.
        let trans_op =
            HelmholtzOperator::<f32>::unbuilt(k_low, d_low, &domain, &[0, 0, 6, 6, 6], false, 8, 0)
                .unwrap()
                .with_pruned_levels(2)
                .with_first_far_level(3);
        assert_eq!(masks(&trans_op).0, vec![false, false, false, true, true]);
        let trans_everywhere = trans_op.with_translations_everywhere(true);
        assert_eq!(masks(&trans_everywhere).0, vec![true; 5]);
    }
}
