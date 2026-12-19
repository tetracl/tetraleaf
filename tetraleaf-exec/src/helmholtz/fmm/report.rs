//! The report of a built [`HelmholtzFmm`] (Helmholtz CHA.5g; review 2026-12-16, P22): how the build chose,
//! counted and measured, apart from the facade, which keeps the evaluations and the problem it solves (the
//! octree, the plan, the domain, the degrees, the level count, the densities, the gradients), and what Laplace's
//! `Fmm` gives every user (Helmholtz CHA.5h: `placement`, `device_counters`, `build_timings`, `kind_timings`,
//! `max_points_per_leaf`, back on the facade).
//!
//! [`HelmholtzFmm::report`] borrows the facade; every getter is the facade's getter of before, with the same
//! name, signature and value. Doc-hidden, as the measurement settings of [`HelmholtzTuning`] are: the
//! harness (tetraleaf-validate), `spikes/census` and the tests read it. Every getter's value and
//! signature is the facade's of before; the references it returns borrow the facade (`'a`), not the
//! report, so `fmm.report().operator()` outlives the report.

use super::*;

/// The report of a built [`HelmholtzFmm`], from [`HelmholtzFmm::report`] (Helmholtz CHA.5g; the
/// [module documentation](self)).
///
/// ```no_run
/// # use tetraleaf_exec::helmholtz::{Degrees, HelmholtzFmmBuilder, Wavenumber};
/// # let universe = mpi::initialize().unwrap();
/// # let world = universe.world();
/// # let points: Vec<[f64; 3]> = (0..1000)
/// #     .map(|i| {
/// #         let t = i as f64 / 1000.0;
/// #         [t, (7.0 * t).fract(), (13.0 * t).fract()]
/// #     })
/// #     .collect();
/// # let k = Wavenumber::new(20.0, 0.0).unwrap();
/// let fmm = HelmholtzFmmBuilder::new(k, Degrees::Tolerance(1e-6))
///     .build::<f64, _>(&points, &points, &world)
///     .unwrap();
/// let report = fmm.report();
/// let counts = report.level_counts();
/// println!("{} levels, {} counted", fmm.nlevels(), counts.len());
/// ```
#[doc(hidden)]
pub struct HelmholtzReport<'a, 'o, T, C = SimpleCommunicator>
where
    T: SimdScalar + Equivalence + Default,
    C: CommunicatorCollectives,
{
    fmm: &'a HelmholtzFmm<'o, T, C>,
}

impl<'a, 'o, T, C> HelmholtzReport<'a, 'o, T, C>
where
    T: SimdScalar + Equivalence + Default,
    C: CommunicatorCollectives,
{
    /// The report of `fmm`.
    pub(super) fn new(fmm: &'a HelmholtzFmm<'o, T, C>) -> Self {
        Self { fmm }
    }

    /// The operator.
    pub fn operator(&self) -> &'a HelmholtzOperator<T> {
        self.fmm.evaluator.operator().inner.operator()
    }

    /// The P2P kernel as it runs: [`P2pChoice::Reference`] or [`P2pChoice::Isa`], never
    /// [`P2pChoice::Auto`].
    pub fn p2p_kernel(&self) -> P2pChoice {
        self.operator().p2p_kernel()
    }

    /// The levels' V lists over the whole tree that [`HelmholtzM2l::Auto`]'s term reads
    /// (`HelmholtzTuning::batched_term`; Helmholtz CH4.0), one per level, the same on
    /// every rank; `None` with the term off.
    pub fn level_shapes(&self) -> Option<&'a [LevelShape]> {
        self.operator().level_shapes()
    }

    /// The bytes of the dense, class or batched M2L tables this rank may hold: the builder's
    /// [`dense_budget`](HelmholtzFmmBuilder::dense_budget), at most the
    /// `HelmholtzTuning::dense_node_budget` over the ranks per node
    /// (Helmholtz CH4.0); under [`NodeTables::PerNode`] the bytes of the node's one copy, at most the
    /// node budget, undivided (Helmholtz CH8.0b).
    pub fn dense_budget(&self) -> usize {
        self.operator().dense_budget()
    }

    /// The agreed crossover degree under [`HelmholtzM2l::Auto`]
    /// (`HelmholtzTuning::m2l_max_degree`; on Yukawa its own class's, Helmholtz CH2.1d3a),
    /// `None` under the other settings; the operator's `m2l_on` gives each level's M2L.
    pub fn m2l_max_degree(&self) -> Option<usize> {
        self.operator().max_degree()
    }

    /// The agreed smallest degree at which [`HelmholtzM2l::Auto`] takes the exponential M2L
    /// (`HelmholtzTuning::m2l_plane_wave_min_degree`), `None` unless Auto with
    /// `HelmholtzTuning::auto_plane_wave` in f64.
    pub fn m2l_plane_wave_min_degree(&self) -> Option<usize> {
        self.operator().plane_wave_min_degree()
    }

    /// The largest number of ranks on one node, agreed at build: the divisor of the
    /// exponential M2L's waves budget (`HelmholtzTuning::plane_wave_budget`).
    pub fn ranks_per_node(&self) -> usize {
        self.fmm.ranks_per_node
    }

    /// The levels the form choice on the build weighed (Helmholtz CH4.7b2a;
    /// `HelmholtzTuning::form_choice`, [`LevelFormChoice`](crate::helmholtz::LevelFormChoice)), empty
    /// under the rules alone.
    pub fn form_choices(&self) -> &'a [crate::helmholtz::LevelFormChoice] {
        self.operator().form_choices()
    }

    /// The threads of this rank's pool as built (Helmholtz CH4.7a): the threads asked for
    /// ([`HelmholtzFmmBuilder::threads`]) capped by the points
    /// ([`rules::capped_threads`](crate::helmholtz::rules::capped_threads),
    /// `HelmholtzTuning::points_per_thread`), or under a work cap by the planned work
    /// ([`rules::work_capped_threads`](crate::helmholtz::rules::work_capped_threads),
    /// `HelmholtzTuning::work_per_thread`, [`pool_work`](Self::pool_work); Helmholtz CH4.7b2d1); 1
    /// without a pool.
    pub fn threads(&self) -> usize {
        self.fmm
            .pool
            .as_ref()
            .map_or(1, |pool| pool.current_num_threads())
    }

    /// The planned work the pool's work cap read (Helmholtz CH4.7b2d1;
    /// `HelmholtzTuning::work_per_thread`): the modelled seconds at one thread of the build's pool
    /// work and one evaluation on the largest rank (the cost model per level and kind over the plan's
    /// counts, the waves per box by the time rule's model, the M2L tables' modelled build on the
    /// levels with V pairs), agreed; `None` without a work cap.
    pub fn pool_work(&self) -> Option<f64> {
        self.fmm.pool_work
    }

    /// Where the matrix M2L families' tables live, as built
    /// (`HelmholtzTuning::node_tables`; Helmholtz CH8.0b): [`NodeTables::PerRank`] or
    /// [`NodeTables::PerNode`], with [`NodeTables::Auto`] resolved (Helmholtz CH8.0d).
    pub fn node_tables(&self) -> NodeTables {
        self.fmm.node_tables
    }

    /// How the multipole exchange routes the multipoles, as built
    /// (`HelmholtzTuning::multipole_routing`; Helmholtz CHA.7b).
    pub fn multipole_routing(&self) -> MultipoleRouting {
        self.fmm.evaluator.multipole_exchange().routing()
    }

    /// Where the multipole exchange keeps its buffers, as built
    /// (`HelmholtzTuning::multipole_buffers`; Helmholtz CH8.8).
    pub fn multipole_buffers(&self) -> MultipoleBuffers {
        self.fmm.evaluator.multipole_exchange().buffers()
    }

    /// The values the multipole exchange's buffers hold on this rank (Helmholtz CH8.8), complex
    /// values as two: under [`MultipoleBuffers::PerLevel`] every level's send, forward, staging
    /// and receive buffers, under [`MultipoleBuffers::Shared`] the largest level's scratch and
    /// receive buffer. Measured from the buffers, not counted from the traffic.
    pub fn exchange_held(&self) -> usize {
        self.fmm.evaluator.multipole_exchange().held_values()
    }

    /// The replicated top's cap as built (`HelmholtzTuning::top_bytes`; Helmholtz CH8.1b):
    /// under [`TopBytes::PerNode`] the node's bytes over [`ranks_per_node`](Self::ranks_per_node)
    /// per rank, the same on every rank.
    pub fn top_cap(&self) -> TopCap {
        self.fmm.evaluator.top_exchange().cap()
    }

    /// The readers' threshold of the replicated top as built (Helmholtz CH8.1b): R holds the
    /// top-tree boxes that at least this many other ranks read, the same on every rank.
    pub fn top_threshold(&self) -> usize {
        self.fmm.evaluator.top_exchange().threshold()
    }

    /// Whether the build cut the blocks again by their modelled work
    /// (`HelmholtzTuning::work_cut`, Helmholtz CHA.7e2): on several ranks with the setting on.
    pub fn work_cut(&self) -> bool {
        self.fmm.work_cut
    }

    /// Where the shared ancestors' locals are formed as built (`HelmholtzTuning::global_assignment`,
    /// Helmholtz CH8.6b): [`GlobalAssignment::Assigned`] on several ranks with the setting, else
    /// [`GlobalAssignment::Shared`]; the same on every rank.
    pub fn global_assignment(&self) -> GlobalAssignment {
        if self.fmm.evaluator.plan().assigns_global_locals() {
            GlobalAssignment::Assigned
        } else {
            GlobalAssignment::Shared
        }
    }

    /// The shared ancestors' locals on this rank as built (Helmholtz CH8.6b,
    /// [`GlobalLocalsReport`]): the boxes of level ≥ 2 it computes and leaves to other ranks, and
    /// the locals its local exchange sends and receives per evaluation.
    pub fn global_locals(&self) -> GlobalLocalsReport {
        let plan = self.fmm.evaluator.plan();
        let exchange = self.fmm.evaluator.local_exchange();
        let rank = plan.rank() as u32;
        let mut report = GlobalLocalsReport::default();
        for level in 0..plan.nlevels() {
            for &(_, assignee) in plan.global_assignees(level) {
                if assignee == rank {
                    report.assigned += 1;
                } else {
                    report.left += 1;
                }
            }
        }
        for level in exchange.levels() {
            report.sent += exchange.send_boxes(level).len();
            report.received += exchange.receive_boxes(level).len();
        }
        report
    }

    /// Whether the work-weighted cut ([`work_cut`](Self::work_cut)) moved blocks: its cut differed
    /// from the cut by points by a gain of at least
    /// [`WORK_CUT_MIN_GAIN`] (Helmholtz CHA.7e2).
    pub fn recut(&self) -> bool {
        self.fmm.recut
    }

    /// What the evaluator's exchanges send and receive on this rank per evaluation, in
    /// messages and values ([`ExchangeTraffic`]; Helmholtz CHA.7b, the function of
    /// [`Fmm::exchange_traffic`](crate::fmm::Fmm::exchange_traffic)), from their index lists and
    /// counts.
    pub fn exchange_traffic(&self) -> ExchangeTraffic {
        fmm::exchange_traffic(&self.fmm.evaluator)
    }

    /// The values the exchanges of the expansions move on this rank per evaluation (Helmholtz
    /// CH7.8; [`ExchangeValues`]), from the exchanges' box lists and the evaluator's stores' sizes:
    /// the oracle of the device operator's transfers.
    pub fn exchange_values(&self) -> ExchangeValues {
        let evaluator = &self.fmm.evaluator;
        let (multipoles, locals) = (evaluator.multipoles(), evaluator.locals());
        let reduction = evaluator.reduction_exchange();
        let exchange = evaluator.multipole_exchange();
        let top = evaluator.top_exchange();
        let local = evaluator.local_exchange();
        let values = |boxes: &[u32], size: usize| boxes.len() * size;
        let mut out = ExchangeValues::default();
        for level in reduction.levels() {
            let size = multipoles.size(level);
            let sent = values(reduction.send_boxes(level), size);
            out.sent_reduction += sent;
            out.send_levels[0] += usize::from(sent > 0);
            out.received_reduction += values(reduction.receive_boxes(level), size);
        }
        for level in 0..exchange.nlevels() {
            let size = multipoles.size(level);
            out.sent_multipoles += values(exchange.send_boxes(level), size);
            out.received_multipoles += values(exchange.receive_boxes(level), size);
        }
        out.sent_multipoles += top.sent_keys().map(|r| top.chunk(r).len()).sum::<usize>();
        out.received_top = top
            .received_keys()
            .iter()
            .map(|&r| top.chunk(r).len())
            .sum();
        for level in local.levels() {
            let size = locals.size(level);
            let sent = values(local.send_boxes(level), size);
            out.sent_locals += sent;
            out.send_levels[1] += usize::from(sent > 0);
            out.received_locals += values(local.receive_boxes(level), size);
        }
        out
    }

    /// The node the build handed the multipole exchange's forwarding tree (Helmholtz CHA.7b): the
    /// rank in the communicator of the first rank of this rank's `split_shared` node. For the
    /// tests, which check it against their own split, and the harness, which groups the ranks'
    /// holdings by node with it (Helmholtz CH8.1a).
    #[doc(hidden)]
    pub fn multipole_node(&self) -> usize {
        self.fmm.node_id
    }

    /// The build of the RCR tables per level on this rank (Helmholtz CH2.2a;
    /// `HelmholtzOperator::table_build`): the parts each level's tables hold, built or taken
    /// from the store of [`HelmholtzFmmBuilder::table_store`], the built parts' thread-seconds
    /// and the level's bytes.
    pub fn table_build(&self) -> &'a TableBuild {
        self.operator().table_build()
    }

    /// This rank's table store's bytes after the operator's build of its tables (Helmholtz CH2.2c;
    /// `HelmholtzOperator::table_store_bytes`): after the one store build that spans every family
    /// and level, and so after its eviction to the cap; `None` without a store.
    pub fn table_store_bytes(&self) -> Option<usize> {
        self.operator().table_store_bytes()
    }

    /// The build of the diagonal form's tables per level on this rank (Helmholtz CH2.2b2;
    /// `HelmholtzOperator::diagonal_table_build`): each diagonal level's parts (its classes'
    /// transfer functions, its conversions) built or taken from the store of
    /// [`HelmholtzFmmBuilder::table_store`], the built parts' thread-seconds and the level's
    /// bytes.
    pub fn diagonal_table_build(&self) -> &'a TableBuild {
        self.operator().diagonal_table_build()
    }

    /// The build of the dense, class or batched M2L tables per level on this rank (Helmholtz
    /// CH2.2b3a; `HelmholtzOperator::matrix_table_build`): each such level's matrices (and
    /// Classes' transforms) built or taken from the store of [`HelmholtzFmmBuilder::table_store`],
    /// the built parts' thread-seconds and the level's bytes.
    pub fn matrix_table_build(&self) -> &'a TableBuild {
        self.operator().matrix_table_build()
    }

    /// The build of the exponential M2L's tables per level on this rank (Helmholtz CH2.2b3a;
    /// `HelmholtzOperator::plane_wave_table_build`): each level with waves and a V pair on some
    /// rank (Helmholtz CH8.5) built or taken from the store of
    /// [`HelmholtzFmmBuilder::table_store`], the parts' thread-seconds and the level's bytes.
    pub fn plane_wave_table_build(&self) -> &'a TableBuild {
        self.operator().plane_wave_table_build()
    }

    /// Whether the plan has the empty-box rule (`HelmholtzTuning::empty_boxes`);
    /// what it left out on this rank is [`plan`](HelmholtzFmm::plan)'s `empty_boxes`.
    pub fn empty_boxes(&self) -> bool {
        self.fmm.empty_boxes
    }

    /// The source points the source exchange moves on this rank per evaluation, (sent,
    /// received): every ghost leaf's points (those of the U, X and converted W and V
    /// entries, `HelmholtzTuning::near_v`), a point sent to two ranks counted twice.
    pub fn source_points_exchanged(&self) -> (usize, usize) {
        let exchange = self.fmm.evaluator.source_exchange();
        let sent = exchange.traffic().values_sent / exchange.point_size().max(1);
        (sent, exchange.ghost_counts().iter().sum())
    }

    /// This rank's work per level by operator kind (Helmholtz CHA.7d1;
    /// [`cost::level_counts`], Laplace's units, M2L in V pairs and
    /// in boxes with a V row), from the plan's views and the points of the leaves (the ghost
    /// leaves' from the source exchange), without communication. The plan's work: the calls
    /// that do none, a pruned level's or an M2L left out (`HelmholtzOperator`'s skips), are
    /// counted too. For reports: with [`kind_timings`](Self::kind_timings) it gives a
    /// machine's constants per level and kind (docs/design/scale-out.md §6.1).
    pub fn level_counts(&self) -> Vec<LevelCounts> {
        cost::level_counts(
            self.fmm.evaluator.plan(),
            self.fmm.evaluator.source_exchange().leaf_counts(),
            &self.fmm.points.target_leaves.counts,
        )
    }

    /// This rank's work per own block (`Octree::coarse_tree_leafs`, ascending) and level by
    /// operator kind (Helmholtz CHA.7e2): the rows of [`level_counts`](Self::level_counts) by the
    /// block at or above their box, the `Global` boxes' rows (above every block) left out, so that
    /// per level the blocks' P2M, L2P, M2P and P2P sum to `level_counts`' and the other kinds to at
    /// most theirs. The counts the work-weighted cut (`HelmholtzTuning::work_cut`) weighs, on
    /// the plan of the cut by points; here on the plan the evaluator runs. Without communication.
    pub fn block_level_counts(&self) -> Vec<Vec<LevelCounts>> {
        cost::helmholtz::block_level_counts(
            self.fmm.evaluator.plan(),
            self.fmm.octree.coarse_tree_leafs(),
            self.fmm.evaluator.source_exchange().leaf_counts(),
            &self.fmm.points.target_leaves.counts,
        )
    }

    /// What this rank holds per level of the expansions and of the replicated top (Helmholtz CH8.1a;
    /// [`LevelMemory`]): the held boxes, the stores' values, the top's boxes and the values its
    /// all-gather sends and writes here, and on the diagonal form's levels a signature's values.
    /// The multipole exchange's and the reduction's values per level are
    /// [`exchange_traffic`](Self::exchange_traffic)'s. Local, without communication.
    pub fn level_memory(&self) -> Vec<LevelMemory> {
        let plan = self.fmm.evaluator.plan();
        let (multipoles, locals) = (self.fmm.evaluator.multipoles(), self.fmm.evaluator.locals());
        let top = self.fmm.evaluator.top_exchange();
        let mut levels: Vec<LevelMemory> = (0..plan.nlevels())
            .map(|level| {
                let held = plan.index().len(level);
                LevelMemory {
                    held,
                    computed: (0..held).filter(|&i| plan.computes(level, i)).count(),
                    ghosts: plan
                        .index()
                        .kinds(level)
                        .iter()
                        .filter(|k| k.is_ghost())
                        .count(),
                    multipole_size: multipoles.size(level),
                    local_size: locals.size(level),
                    local_boxes: locals.len(level),
                    window_ghosts: locals
                        .boxes(level)
                        .filter(|&i| plan.index().kind(level, i).is_ghost())
                        .count(),
                    multipoles: multipoles.len(level) * multipoles.size(level),
                    locals: locals.len(level) * locals.size(level),
                    signature_values: self.operator().diagonal_signature_values(level),
                    ..LevelMemory::default()
                }
            })
            .collect();
        let own = top.sent_keys();
        for (r, &key) in top.keys().iter().enumerate() {
            let level = tetraleaf_octree::morton::level(key);
            let entry = &mut levels[level];
            entry.top_boxes += 1;
            if own.contains(&r) {
                entry.top_sent += entry.multipole_size;
            }
        }
        for &r in top.received_keys() {
            let level = tetraleaf_octree::morton::level(top.keys()[r]);
            levels[level].top_written += levels[level].multipole_size;
        }
        levels
    }

    /// The constants of the cost model per level and kind for this FMM (Helmholtz CHA.7d2;
    /// [`HelmholtzCosts::level_costs`], module `cost::helmholtz`), with `costs` the constants of a
    /// machine class ([`helmholtz_costs`]): per level from its degrees ([`HelmholtzOperator::degree`],
    /// [`HelmholtzOperator::translation_degree`]) and the M2L that runs there
    /// ([`HelmholtzOperator::m2l_on`]; a level with the diagonal form weighed by its share of
    /// diagonal pairs from the agreed V lists, [`HelmholtzOperator::diagonal_shapes`], or by its
    /// classes' share of a uniform level's without them), 0 for the calls that do no work. The
    /// same on every rank, without communication; with [`level_counts`](Self::level_counts) a
    /// rank's modelled compute is Σ_l [`LevelCosts::cost`].
    pub fn level_costs(&self, costs: &HelmholtzCosts) -> Vec<LevelCosts> {
        let pairs = matches!(self.fmm.evaluator.operator().inner, Calls::Pairs(_));
        costs.level_costs(&self.operator().level_work(pairs), self.fmm.gradients)
    }

    /// The near interactions of each level's P2P on this rank (Helmholtz CH4.0d2): over the
    /// local leaves of the level, the leaf's target points times the source points of every
    /// leaf of its near row (itself included), Σ_t n_t Σ_s n_s.
    pub fn near_interactions(&self) -> Vec<u64> {
        let plan = self.fmm.evaluator.plan();
        let sources = self.fmm.evaluator.source_exchange().leaf_counts();
        let targets = &self.fmm.points.target_leaves.counts;
        let leaves = plan.index().leaves();
        (0..plan.nlevels())
            .map(|level| {
                let near = plan.level(level).near();
                let first = leaves.local(level).start;
                (0..near.nrows())
                    .map(|r| {
                        let n_s: usize = near.row(r).iter().map(|&j| sources[j as usize]).sum();
                        (targets[first + r] * n_s) as u64
                    })
                    .sum()
            })
            .collect()
    }

    /// The point interactions of each level's P2L and M2P on this rank (Helmholtz CH4.0d3):
    /// `[Σ_X n_s, Σ_W n_t]`, over the boxes of the level the source points of every leaf of
    /// their X rows, and over the local leaves of the level their target points times the
    /// entries of their W rows (the work of P2L and M2P, each per point and expansion).
    pub fn far_interactions(&self) -> Vec<[u64; 2]> {
        let plan = self.fmm.evaluator.plan();
        let sources = self.fmm.evaluator.source_exchange().leaf_counts();
        let targets = &self.fmm.points.target_leaves.counts;
        let leaves = plan.index().leaves();
        (0..plan.nlevels())
            .map(|level| {
                let lists = plan.level(level);
                let x = lists.x();
                let p2l: usize = (0..x.nrows())
                    .map(|t| x.row(t).iter().map(|&j| sources[j as usize]).sum::<usize>())
                    .sum();
                let w = lists.w();
                let first = leaves.local(level).start;
                let m2p: usize = (0..w.nrows())
                    .map(|r| targets[first + r] * w.row(r).len())
                    .sum();
                [p2l as u64, m2p as u64]
            })
            .collect()
    }

    /// The V pairs' near rule as built (`HelmholtzTuning::near_v`); the pairs offered
    /// and converted on this rank are [`plan`](HelmholtzFmm::plan)'s `near_pairs`.
    pub fn near_v(&self) -> VNear {
        self.fmm.near_v
    }

    /// The W and X pairs' near rule as built (`HelmholtzTuning::near_wx`); the pairs
    /// offered and converted on this rank are [`plan`](HelmholtzFmm::plan)'s `near_pairs`.
    pub fn near_wx(&self) -> WxNear {
        self.fmm.near_wx
    }

    /// The V rule after the plan as built (`HelmholtzTuning::v_after_plan`).
    pub fn v_after_plan(&self) -> VAfterPlan {
        self.fmm.v_after_plan
    }

    /// The V rule's price on raised levels as built (`HelmholtzTuning::v_raised_price`).
    pub fn v_raised_price(&self) -> VRaisedPrice {
        self.fmm.v_raised_price
    }

    /// The dipoles' prices the near rules and the cost model applied (Helmholtz CH9.0c2b,
    /// `HelmholtzTuning::dipole_prices`): `None` where every source point was priced as a
    /// charge (charges alone, or [`DipolePricing::Charges`]).
    pub fn dipole_prices(&self) -> Option<DipolePrices> {
        self.fmm.dipole_prices
    }

    /// The leaves and V entries of each level as counted before the plan under
    /// [`VRaisedPrice::PerBox`] (those the per-pair crossover leaves; [`LeafVShape`]), summed
    /// over the ranks: on the levels whose waves run at a raised degree, zero on the others;
    /// `None` where nothing was counted (another price, another [`VNear`], no raised level).
    pub fn raised_v_shapes(&self) -> Option<&'a [LeafVShape]> {
        self.fmm.raised_v_shapes.as_deref()
    }

    /// The V rule's crossover of each level as set before the plan, agreed over the ranks:
    /// n_s n_t (per (parent, source) on a level with predicted waves) below it converts; 0
    /// with the rule off, the named one under [`VNear::Crossover`].
    pub fn v_crossovers(&self) -> &'a [f64] {
        &self.fmm.v_crossovers
    }

    /// The W and X rule's crossovers [N_W, N_X] of each level (by the finer leaf's level), agreed
    /// over the ranks (Helmholtz CH2.1d3c1): a W pair converts below N_W source points of its W
    /// leaf, an X pair below N_X target points of its X leaf; 0 with the rule off, the named ones
    /// under [`WxNear::Crossovers`].
    pub fn wx_crossovers(&self) -> &'a [[f64; 2]] {
        &self.fmm.wx_crossovers
    }

    /// The crossovers after the plan (`HelmholtzTuning::v_after_plan`; `None` with it
    /// off or under a [`VNear`] other than the cost model): each at least
    /// [`v_crossovers`](Self::v_crossovers)'.
    pub fn v_crossovers_after_plan(&self) -> Option<&'a [f64]> {
        self.fmm.v_crossovers_after.as_deref()
    }

    /// Whether a crossover rose after the plan, so that the plan was built again
    /// ([`HelmholtzBuildTimings::replan`]). The operator's choices, and the level and diagonal
    /// shapes it reports, are then those of the first plan, which decided them. The plan built
    /// again for [`GlobalAssignment::Assigned`] alone (Helmholtz CH8.6b) does not count here
    /// ([`global_assignment`](Self::global_assignment) reports it).
    pub fn replanned(&self) -> bool {
        self.fmm.replanned
    }

    /// The V rule's price on Yukawa under Auto as built
    /// (`HelmholtzTuning::yukawa_v_price`).
    pub fn yukawa_v_price(&self) -> YukawaVPrice {
        self.fmm.yukawa_v_price
    }

    /// The operator's M2L per level on the first plan's V lists, by which
    /// [`YukawaVPrice::Chosen`] priced each level (`None` where it did not apply: another
    /// price, k not Yukawa, a named M2L or another [`VNear`]). The operator runs it: it keeps
    /// the first plan's level and diagonal shapes.
    pub fn yukawa_planned_m2l(&self) -> Option<&'a [HelmholtzM2l]> {
        self.fmm.yukawa_planned_m2l.as_deref()
    }

    /// Whether [`YukawaVPrice::Chosen`] built the plan again, before the operator (some level's
    /// price or grouping changed on a level with leaves; [`HelmholtzBuildTimings::replan`]).
    pub fn yukawa_replanned(&self) -> bool {
        self.fmm.yukawa_replanned
    }

    /// Under [`YukawaVPrice::Predicted`] (Helmholtz CH2.1d3c3) the levels whose M2L the plan's own
    /// level and diagonal shapes would choose otherwise than the prediction the plan was priced by
    /// (empty where the two agree); `None` where the prediction did not apply.
    pub fn yukawa_predicted_differs(&self) -> Option<&'a [usize]> {
        self.fmm.yukawa_predicted_differs.as_deref()
    }

    /// The pruning setting as built (`HelmholtzTuning::pruning`; Helmholtz CH2.3a).
    pub fn pruning(&self) -> Pruning {
        self.fmm.pruning
    }

    /// The number n of pruned levels, levels 0..n, the same on every rank
    /// (`HelmholtzTuning::pruning`; [`HelmholtzOperator::pruned_levels`]).
    pub fn pruned_levels(&self) -> usize {
        self.operator().pruned_levels()
    }

    /// Each level's regime of proposal §3.6 (D, L, H), the same on every rank (Helmholtz CH5.1a;
    /// [`HelmholtzOperator::regimes`]).
    pub fn regimes(&self) -> Vec<Regime> {
        self.operator().regimes()
    }

    /// The boxes of `level` whose locals this rank holds, its local window (Helmholtz CH8.1d;
    /// `Plan::local_window`).
    pub fn local_window(&self, level: usize) -> std::ops::Range<usize> {
        self.fmm.evaluator.plan().local_window(level)
    }

    /// The number of local leaves.
    pub fn nleaves(&self) -> usize {
        self.fmm.points.radii.len()
    }

    /// The leaf level of the leaf rule: no leaf holding a point lies above it (unless
    /// the maximum level does).
    pub fn min_leaf_level(&self) -> usize {
        self.fmm.min_leaf_level
    }

    /// The largest number of sources in a leaf, over every rank.
    pub fn max_leaf_points(&self) -> usize {
        self.fmm.max_leaf_points
    }

    /// The tree's counts the degree rule read (Helmholtz CH2.3i, CH2.3k): the mean source points per
    /// occupied leaf and the occupied boxes' growth per level, summed over the ranks
    /// (`DegreeRule::for_leaves`).
    pub fn tree_shape(&self) -> TreeShape {
        self.fmm.tree
    }

    /// The maximum leaf width in wavelengths as built (`HelmholtzTuning::c_leaf`;
    /// Helmholtz CH4.0d3).
    pub fn c_leaf(&self) -> f64 {
        self.fmm.c_leaf
    }

    /// This rank's local leaves per level of the plan (Helmholtz CH4.0d3): `[leaves,
    /// leaves holding a source or a target]`. Summed over the ranks, the same on every rank
    /// count.
    pub fn leaves_by_level(&self) -> Vec<[usize; 2]> {
        let leaves = self.fmm.evaluator.plan().index().leaves();
        let mut counts = vec![[0usize; 2]; self.fmm.nlevels()];
        for j in 0..self.nleaves() {
            let count = &mut counts[leaves.level(j)];
            count[0] += 1;
            let points =
                self.fmm.points.source_leaves.counts[j] + self.fmm.points.target_leaves.counts[j];
            count[1] += usize::from(points > 0);
        }
        counts
    }

    /// This rank's sources and targets, as passed to the build.
    pub fn npoints(&self) -> (usize, usize) {
        (
            self.fmm.points.sources.nsent(),
            self.fmm.points.targets.nsent(),
        )
    }
}
