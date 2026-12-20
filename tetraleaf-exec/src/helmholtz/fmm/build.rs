//! The steps of [`HelmholtzFmmBuilder::build`] (Helmholtz CHA.7a2; review 2026-11-24, L1), in the
//! order `build` runs them, each the statements of the step as `build` held them until CHA.7a2
//! (reordered at CHA.7e1, which counts the points before they move and routes them after the plan):
//!
//! 1. [`agree_settings`](HelmholtzFmmBuilder::agree_settings): steps 1 and 2 of the module
//!    documentation ("Build"), the settings, the points' checks and the supplied domain
//!    agreed, the node split, the points at all, the ranks per node and the points per leaf;
//! 2. [`tree`](HelmholtzFmmBuilder::tree): step 4, the octree with the leaf rule;
//! 3. [`HelmholtzPlan`], through [`pipeline::cut_plan`] (Helmholtz CHA.7e1: the steps Laplace's
//!    build runs, before any point moves): the octree's index, the points per local leaf counted
//!    where they are, then
//!    - [`levels`](HelmholtzFmmBuilder::levels): step 7 before the plan, the largest leaf, the
//!      degrees and the M2L's agreed settings, the levels with waves and their degrees;
//!    - [`box_counts`](HelmholtzFmmBuilder::box_counts) and
//!      [`near_prices`](HelmholtzFmmBuilder::near_prices): the points per box and the near rules'
//!      crossovers before the plan;
//!    - [`first_plan`](HelmholtzFmmBuilder::first_plan): the plan, once, on the index
//!      ([`plan_on`], which the two later plans also use);
//!    - with `HelmholtzTuning::work_cut` on several ranks (Helmholtz CHA.7e2),
//!      [`HelmholtzPlan`]'s block weights by the cost model per level and kind, the blocks cut again
//!      (`Octree::repartition`) and, where they moved, the box counts and the plan again on the new
//!      cut (the levels and the near rules' prices kept: agreed, the same for every cut);
//! 4. [`routes`](HelmholtzFmmBuilder::routes): steps 5 and 6, the points to their owners, on the
//!    plan's local leaves (before the plan until CHA.7e1);
//! 5. [`plan_shapes`](HelmholtzFmmBuilder::plan_shapes): what the operator reads from the plan;
//! 6. [`operator`](HelmholtzFmmBuilder::operator): the operator with its settings, unbuilt;
//! 7. [`yukawa_chosen`](HelmholtzFmmBuilder::yukawa_chosen): [`YukawaVPrice::Chosen`]'s second
//!    plan;
//! 8. [`replan_after`](HelmholtzFmmBuilder::replan_after): the V rule after the plan and its
//!    second plan, and the plan with the assigned `Global` locals (Helmholtz CH8.6b; on the
//!    plan in hand, CH8.7); before the tables since Helmholtz CH4.7a, on the levels' planned
//!    degrees and M2L, so that a raised level it leaves with no V pair takes no M2L tables
//!    ([`HelmholtzOperator::with_v_free_levels`]);
//! 9. [`tables`](HelmholtzFmmBuilder::tables): the f64 range, the tables and the φ step's
//!    agreement.
//!
//! The pool comes between steps 2 and 3 ([`agreed_pool`](HelmholtzFmmBuilder::agreed_pool),
//! Helmholtz CH4.7a): its threads capped by the points step 2 agrees. Under a work cap
//! ([`work_pool`](HelmholtzFmmBuilder::work_pool), Helmholtz CH4.7b2d1, after step 6's operator
//! settings) a pool of the count the plan's modelled work gives replaces it where the two differ by
//! more than [`POOL_KEEP_SHARE`].
//!
//! `build` runs them, reads the clock between them, and builds the evaluator, the coordinates and
//! the [`HelmholtzFmm`](super::HelmholtzFmm). Every collective of a step runs on every rank in
//! the order `build` ran it, whatever the settings (the settings and every value a branch reads
//! are agreed), and a step returns an error where `build` returned it.

use std::collections::HashMap;
use std::marker::PhantomData;
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use mpi::collective::SystemOperation;
use mpi::datatype::Equivalence;
use mpi::traits::{Communicator, CommunicatorCollectives, Group};
use rayon::ThreadPool;
use rayon::prelude::*;
use tetraleaf_math::Complex;
use tetraleaf_node::Node;
use tetraleaf_octree::octree::KeyType;
use tetraleaf_octree::{MortonKey, Octree, OctreeOptions, PhysicalBox, morton};
use tetraleaf_plan::evaluator::EvaluatorError;
use tetraleaf_plan::exchange::SourceExchange;
use tetraleaf_plan::global::{GlobalBox, GlobalLocals};
use tetraleaf_plan::index::BoxIndex;
use tetraleaf_plan::near::{LeafCounts, LeafPair, NearRule, VPair};
use tetraleaf_plan::plan::{Plan, PlanError, PlanRules};
use tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT;
use tetraleaf_tables::helmholtz::plane_wave::merge::plane_wave_degree;
use tetraleaf_tables::helmholtz::plane_wave::quadrature::{Precision, Quadrature};

use super::super::rules::{
    DIAGONAL_COST_CONSTANTS, YUKAWA_M2L_COST_CONSTANTS, auto_batched_max_degree,
    auto_batched_min_columns, auto_plane_wave_min_degree, auto_yukawa_batched_max_degree,
    auto_yukawa_batched_min_columns, capped_threads, diagonal_costs, min_leaf_level, offset_class,
    pruned_levels, pruned_levels_by_spacing, table_build_costs, work_capped_threads,
    yukawa_m2l_costs,
};
use super::super::{
    Degrees, Densities, DiagonalCosts, DiagonalShape, HelmholtzM2l, HelmholtzOperator, LevelM2l,
    LevelShape, LevelTolerances, NodeTables, Pruning, ResolvedDegrees, TreeShape, WavenumberKind,
    YukawaM2lCosts,
};
use super::{
    HelmholtzFmmBuilder, HelmholtzFmmError, LeafVShape, MAX_TERM_DEGREE, OpenedDevice, VAfterPlan,
    VCosts, VNear, VRaisedPrice, WxNear, YukawaVPrice, open_device, raised_crossover,
    v_after_plan_crossover, v_crossover, wx_crossovers, yukawa_raised_crossover,
};
use crate::cost::helmholtz::{LevelCosts, block_level_counts, block_weights, global_weight};
use crate::cost::level_counts;
use crate::fmm::OperatorKind;
use crate::fmm::{Backend, FmmError, PointSet};
use crate::geometry::{Domain, radius};
use crate::helmholtz::machine::Machine;
use crate::helmholtz::near::{
    ParentCache, PlanBuffers, leaf_v_shapes, predicted_v_shapes, v_group, v_rule,
};
use crate::helmholtz::operator::{
    PlannedBuild, TableState, Unbuilt, WaveSettings, level_quadrature, wave_levels,
};
use crate::operator::{Isa, P2pChoice, SimdScalar};
use crate::pipeline::{
    self, CutPlan, LeafPoints, OwnedCoordinates, PointCounts, Points, agree, check_finite,
};

/// The near rule's W and X predicate and its V predicate, each where the plan applies it.
type NearPredicates<'a> = (
    Option<&'a (dyn Fn(LeafPair) -> bool + Sync)>,
    Option<&'a (dyn Fn(VPair) -> bool + Sync)>,
);

/// The share of the work cap's count within which the pool built after step 2 stays (Helmholtz
/// CH4.7b2d1, [`HelmholtzFmmBuilder::work_pool`]): a pool built after the plan starts its threads
/// near the build's memory, so a near count does not pay for a new one.
const POOL_KEEP_SHARE: f64 = 0.125;

/// The values steps 1 and 2 agree over the ranks.
pub(super) struct Agreed {
    /// The pool of the FMM's threads, if it has more than one: none from `agree_settings`, built
    /// by [`agreed_pool`](HelmholtzFmmBuilder::agreed_pool) after it (Helmholtz CH4.7a), replaced
    /// under a work cap by [`work_pool`](HelmholtzFmmBuilder::work_pool) where its count differs
    /// (Helmholtz CH4.7b2d1).
    pub(super) pool: Option<Arc<ThreadPool>>,
    /// The most points (sources plus targets) one rank passes, agreed in step 2 (Helmholtz CH4.7a).
    pub(super) points: usize,
    /// The domain the settings supply, if any.
    pub(super) supplied: Option<Domain>,
    /// The FMM's tolerance, if the degrees come from one.
    pub(super) tolerance: Option<f64>,
    /// The machine every class-chosen constant is read for (Helmholtz CH7.9): this rank's P2P
    /// kernel's ISA ([`Isa::Scalar`] for the reference) and the backend.
    pub(super) machine: Machine,
    /// Where the tables live, resolved (Helmholtz CH8.0d): [`NodeTables::PerRank`] or
    /// [`NodeTables::PerNode`], never [`NodeTables::Auto`].
    pub(super) node_tables: NodeTables,
    /// The largest number of ranks on one node.
    pub(super) ranks_per_node: usize,
    /// This rank's node for the multipole exchange's forwarding tree (Helmholtz CHA.7b): the rank in
    /// the communicator of the node's first rank, from step 1's `split_shared`.
    pub(super) node_id: usize,
    /// The octree's refinement target.
    pub(super) max_points_per_leaf: usize,
    /// The node, where the diagonal form's source signatures are formed once per node (Helmholtz
    /// CH8.0c2a; [`HelmholtzFmmBuilder::signatures_per_node`]).
    pub(super) signature_node: Option<Node>,
    /// Whether the node's union of each level's sources is counted for the signature budget (the
    /// signatures per node and a budget).
    pub(super) count_node_sources: bool,
    /// The device of a device backend, opened in step 1 (Helmholtz CH7.2a).
    pub(super) device: Option<OpenedDevice>,
}

impl Agreed {
    /// The node on which the union of each level's sources is counted for the signature budget
    /// (Helmholtz CH8.0c2a), if it is.
    pub(super) fn node_sources(&self) -> Option<&Node> {
        self.signature_node
            .as_ref()
            .filter(|_| self.count_node_sources)
    }
}

/// Step 4's octree.
pub(super) struct Tree<'o, C: CommunicatorCollectives> {
    /// The coarsest level of a leaf holding a point (the leaf rule).
    pub(super) leaf_level: usize,
    /// The octree.
    pub(super) octree: Octree<'o, C>,
}

/// Step 7's values before the plan: the degrees, the M2L's agreed settings and the levels with
/// waves.
pub(super) struct Levels {
    /// The largest number of sources in a leaf, over every rank (P2P's scratch).
    pub(super) max_leaf_points: usize,
    /// The tree's counts that Yukawa's term reads on sparse trees (Helmholtz CH2.3i, CH2.3k), summed over the
    /// ranks.
    pub(super) tree: TreeShape,
    /// The degrees, with the overrides' (before the exponential M2L's raise).
    pub(super) degrees: Vec<usize>,
    /// The FMM's tolerance and the levels' ε_l, the rule's degrees' (`Degrees::resolve_levels`;
    /// Helmholtz CHA.7f), if it has a tolerance: the waves' and the operator's.
    pub(super) tolerances: Option<LevelTolerances>,
    /// Whether k is Yukawa's.
    pub(super) yukawa: bool,
    /// Whether k is Yukawa's under [`HelmholtzM2l::Auto`].
    pub(super) yukawa_auto: bool,
    /// Auto's crossover to Batched, agreed (the smallest).
    pub(super) max_degree: u64,
    /// The smallest degree of Auto's exponential M2L, agreed (the smallest).
    pub(super) plane_wave_min_degree: u64,
    /// k at the root's radius.
    pub(super) k_root: Complex<f64>,
    /// The diagonal form's time rule's costs, agreed (the largest).
    pub(super) costs: DiagonalCosts,
    /// The high-degree iprec 3 wave fit and fallback, agreed with the base table.
    iprec3: [f64; 3],
    /// The cost model of Auto's waves on Yukawa, agreed (the largest).
    pub(super) yukawa_costs: YukawaM2lCosts,
    /// Each level's quadrature, where the setting may run waves.
    pub(super) wave_precisions: Option<Vec<Option<Precision>>>,
    /// The levels with waves.
    pub(super) waves: Vec<bool>,
    /// The degree of each level's waves where predicted (the degree given elsewhere).
    pub(super) wave_degrees: Vec<usize>,
    /// The quadratures [`wave_counts`](Self::wave_counts) counted, handed to the operator so that
    /// its build counts none of them again (Helmholtz CH4.7b2c).
    pub(super) counted: Mutex<Vec<Arc<Quadrature>>>,
}

/// The near rules' prices before the plan.
pub(super) struct NearPrices {
    /// Every box's subtree counts, where a rule reads them.
    pub(super) counts: Option<LeafCounts>,
    /// The near rules' cost model of the V pairs.
    pub(super) v_cost_model: VCosts,
    /// The W and X crossovers of each level, [W, X] in turn, agreed.
    pub(super) wx: Vec<f64>,
    /// The levels whose waves are raised.
    pub(super) raised_waves: Vec<bool>,
    /// The V crossover of each level, agreed.
    pub(super) crossovers: Vec<f64>,
    /// Under `PerBox`, the raised levels' leaves and V entries, summed over the ranks.
    pub(super) raised_v_shapes: Option<Vec<LeafVShape>>,
    /// The first plan's V rule's parent cache.
    pub(super) parent: ParentCache,
}

/// What the operator reads from the first plan.
#[derive(Clone)]
pub(super) struct PlanShapes {
    /// Auto's term for Batched: each level's V pairs and boxes.
    pub(super) shapes: Option<Vec<LevelShape>>,
    /// m* by degree, agreed.
    pub(super) min_columns: Vec<f64>,
    /// This rank's dense budget.
    pub(super) dense_budget: usize,
    /// The operator's buffers.
    pub(super) buffers: PlanBuffers,
    /// The time rule's V lists.
    pub(super) diagonal_shapes: Vec<DiagonalShape>,
    /// The levels pruned.
    pub(super) pruned: usize,
}

/// The V rule of [`YukawaVPrice::Chosen`]'s plan, or the first plan's where it does not apply.
pub(super) struct Chosen {
    /// The V crossovers the plan was built on.
    pub(super) crossovers: Vec<f64>,
    /// The levels it groups per (parent, source).
    pub(super) grouped: Vec<bool>,
    /// The operator's M2L per level on the first plan, where Chosen applied.
    pub(super) planned_m2l: Option<Vec<HelmholtzM2l>>,
    /// Whether Chosen built the plan again.
    pub(super) replanned: bool,
    /// Chosen's raised levels' shapes, where it counted them.
    pub(super) v_shapes: Option<Vec<LeafVShape>>,
    /// Under [`YukawaVPrice::Predicted`] the levels whose M2L the plan's own shapes would choose
    /// otherwise than the prediction (Helmholtz CH2.1d3c3).
    pub(super) predicted_differs: Option<Vec<usize>>,
}

/// [`YukawaVPrice::Predicted`]'s prediction before the plan (Helmholtz CH2.1d3c3): the V rule the
/// one plan is built on and the shapes the operator keeps.
#[derive(Clone)]
pub(super) struct Prediction {
    /// The V crossovers, agreed, priced by the predicted M2L per level.
    pub(super) crossovers: Vec<f64>,
    /// The levels that run waves, grouped per (parent, source).
    pub(super) runs_waves: Vec<bool>,
    /// The predicted M2L per level.
    pub(super) planned_m2l: Vec<HelmholtzM2l>,
    /// Auto's level shapes counted before the plan (`None` without Batched's term).
    pub(super) shapes: Option<Vec<LevelShape>>,
    /// The time rule's V lists counted before the plan.
    pub(super) diagonal_shapes: Vec<DiagonalShape>,
    /// The raised levels' shapes, where the pricing counted them.
    pub(super) v_shapes: Option<Vec<LeafVShape>>,
}

/// The V rule after the plan.
pub(super) struct After {
    /// The plan the evaluator runs.
    pub(super) plan: Plan,
    /// The crossovers after the plan, agreed, under [`VAfterPlan`] with the cost model.
    pub(super) after: Option<Vec<f64>>,
    /// Whether a crossover rose, so the plan was built again.
    pub(super) replanned: bool,
    /// Where the plan was built again, the raised levels it leaves with no V pair on any rank
    /// (Helmholtz CH4.7a).
    pub(super) v_free: Option<Vec<bool>>,
    /// The degrees and M2L of each level the rule priced, before the tables (empty where it
    /// priced none); `build` holds them to the built operator's in debug builds.
    pub(super) planned: (Vec<usize>, Vec<HelmholtzM2l>),
}

/// The element-wise reduction of `local` over the ranks of `comm` by `op` (one all-reduce).
fn reduced<C, V>(comm: &C, local: &[V], op: SystemOperation) -> Vec<V>
where
    C: CommunicatorCollectives,
    V: Equivalence + Copy + Default,
{
    let mut reduced = vec![V::default(); local.len()];
    comm.all_reduce_into(local, &mut reduced[..], op);
    reduced
}

/// The mean source points per leaf holding a source, over the whole tree (one all-reduce on
/// every rank): the source points of this rank's leaves `sources` and the leaves holding one,
/// summed over the ranks (each leaf counted by the rank that holds it); 0 without a source. The
/// input of the spacing clause (Helmholtz CH2.3g) and of Yukawa's term on sparse trees (CH2.3i).
fn mean_source_points<C: CommunicatorCollectives>(sources: &[usize], comm: &C) -> f64 {
    let local = [
        sources.iter().map(|&n| n as u64).sum::<u64>(),
        sources.iter().filter(|&&n| n > 0).count() as u64,
    ];
    let occupied = reduced(comm, &local, SystemOperation::sum());
    if occupied[1] > 0 {
        occupied[0] as f64 / occupied[1] as f64
    } else {
        0.0
    }
}

/// The tree's counts that Yukawa's term reads (Helmholtz CH2.3k, [`TreeShape`]): the occupied boxes of every
/// level (boxes whose subtree holds a source point) and the source points of the leaves of each level and
/// below, over the whole tree, and the mean source points per occupied leaf. One exclusive scan and one
/// all-reduce of integers on every rank. Each rank counts the distinct ancestors on each level of its leaves
/// holding a source, in key order; the ranks hold consecutive key ranges, so a box shared by several ranks is
/// the first ancestor of each later sharer and the last of an earlier one, and only its first sharer counts it
/// (the scan's largest last ancestor of the earlier ranks). So the counts are the tree's on any number of ranks
/// and any partition (constraints 2, 9). `index` is the box index whose local leaves `sources` counts.
fn tree_shape<C: CommunicatorCollectives>(
    index: &BoxIndex,
    sources: &[usize],
    nlevels: usize,
    mean_points: f64,
    comm: &C,
) -> TreeShape {
    let leaves = index.leaves();
    let mut keys: Vec<(MortonKey, usize)> = (0..sources.len().min(leaves.nlocal()))
        .filter(|&j| sources[j] > 0)
        .map(|j| (leaves.key(j), sources[j]))
        .collect();
    keys.sort_unstable();
    // Per level: the occupied boxes, the points of the leaves at or below it, and the first and last
    // ancestor (+ 1, 0 for none) of this rank's leaves.
    let mut counts = vec![0u64; 2 * nlevels];
    let mut first = vec![0u64; nlevels];
    let mut last = vec![0u64; nlevels];
    for &(key, n) in &keys {
        for l in 0..nlevels.min(morton::level(key) + 1) {
            let ancestor =
                morton::ancestor_at_level(key, l).expect("a level at or above the key's") + 1;
            counts[nlevels + l] += n as u64;
            if last[l] != ancestor {
                counts[l] += 1;
                if first[l] == 0 {
                    first[l] = ancestor;
                }
                last[l] = ancestor;
            }
        }
    }
    let mut earlier = vec![0u64; nlevels];
    comm.exclusive_scan_into(&last[..], &mut earlier[..], SystemOperation::max());
    if comm.rank() > 0 {
        for l in 0..nlevels {
            if first[l] != 0 && first[l] == earlier[l] {
                counts[l] -= 1;
            }
        }
    }
    let counts = reduced(comm, &counts, SystemOperation::sum());
    let (occupied, points) = counts.split_at(nlevels);
    TreeShape::of_counts(mean_points, occupied, points)
}

/// The leaves and V entries of `local`, summed over the ranks (one all-reduce).
fn summed_v_shapes<C: CommunicatorCollectives>(comm: &C, local: &[LeafVShape]) -> Vec<LeafVShape> {
    let local: Vec<u64> = local.iter().flat_map(|s| [s.leaves, s.pairs]).collect();
    reduced(comm, &local, SystemOperation::sum())
        .as_chunks::<2>()
        .0
        .iter()
        .map(|c| LeafVShape {
            leaves: c[0],
            pairs: c[1],
        })
        .collect()
}

/// The plan of `octree` on `index` with the empty-box rule (where `empty_boxes`), the near
/// rule of `leaf_pairs` and `v_pairs` from `counts` (none without counts or W and X predicate)
/// and the assigned `Global` locals of `global` (Helmholtz CH8.6b; given on every rank or on none),
/// its local loops on `pool` (Helmholtz CH4.0k; the same plan without).
pub(super) fn plan_on<C: CommunicatorCollectives>(
    octree: &Octree<'_, C>,
    index: BoxIndex,
    counts: Option<&LeafCounts>,
    empty_boxes: bool,
    predicates: NearPredicates<'_>,
    (global, pool): (Option<&GlobalLocals<'_>>, Option<&ThreadPool>),
) -> Result<Plan, FmmError> {
    with_plan_rules(counts, empty_boxes, predicates, (global, pool), |rules| {
        Plan::with_rules_on(octree, index, rules)
    })
}

/// The assigned `Global` locals of `global` on `plan` (Helmholtz CH8.7;
/// `Plan::with_global_locals_on`): `plan` built by [`plan_on`] on `octree` with the same
/// counts, empty-box rule and near rules and no `global`, the result [`plan_on`]'s with
/// `global`, bit for bit, built once more on `index` only where a box is left to another rank.
fn assign_on<C: CommunicatorCollectives>(
    plan: Plan,
    (octree, index): (&Octree<'_, C>, BoxIndex),
    counts: Option<&LeafCounts>,
    empty_boxes: bool,
    predicates: NearPredicates<'_>,
    (global, pool): (Option<&GlobalLocals<'_>>, Option<&ThreadPool>),
) -> Result<Plan, FmmError> {
    with_plan_rules(counts, empty_boxes, predicates, (global, pool), |rules| {
        plan.with_global_locals_on(octree, index, rules)
    })
}

/// `build` on the plan rules of the counts, the empty-box rule (where `empty_boxes`), the near
/// rule of `leaf_pairs` and `v_pairs` (none without counts or W and X predicate) and `global`,
/// the plan's loops on `pool`.
fn with_plan_rules(
    counts: Option<&LeafCounts>,
    empty_boxes: bool,
    (leaf_pairs, v_pairs): NearPredicates<'_>,
    (global, pool): (Option<&GlobalLocals<'_>>, Option<&ThreadPool>),
    build: impl FnOnce(&PlanRules<'_>) -> Result<Plan, PlanError>,
) -> Result<Plan, FmmError> {
    let near = counts.zip(leaf_pairs).map(|(counts, leaf_pairs)| {
        let near = NearRule::new(counts, leaf_pairs);
        match v_pairs {
            Some(v_pairs) => near.with_v_pairs(v_pairs),
            None => near,
        }
    });
    let rules = PlanRules {
        near: near.as_ref(),
        empty_boxes: counts.filter(|_| empty_boxes),
        global_locals: global,
        pool,
    };
    build(&rules).map_err(FmmError::Plan)
}

/// The plan of the Helmholtz build (Helmholtz CHA.7e1, [`pipeline::cut_plan`]): on the first
/// call the octree's box index, the points per leaf (counted before they move), the degrees
/// and the M2L's agreed settings ([`levels`](HelmholtzFmmBuilder::levels)), the boxes' counts
/// and the near rules' prices ([`near_prices`](HelmholtzFmmBuilder::near_prices)), then the
/// plan once on the index ([`first_plan`](HelmholtzFmmBuilder::first_plan)). The levels and the
/// prices are agreed over the ranks, so a later call (the octree of another cut) keeps them and
/// counts the boxes of the new cut.
pub(super) struct HelmholtzPlan<'b, T> {
    /// The builder.
    pub(super) builder: &'b HelmholtzFmmBuilder,
    /// Steps 1 and 2's agreed values.
    pub(super) agreed: &'b Agreed,
    /// The densities.
    pub(super) densities: &'b Densities,
    /// The domain.
    pub(super) domain: &'b Domain,
    /// The levels and the near rules' prices, once planned.
    pub(super) rules: Option<(Levels, NearPrices)>,
    /// The wall time of the counts, the levels and the prices.
    pub(super) counts_time: Duration,
    /// The wall time of the plans.
    pub(super) plan_time: Duration,
    /// [`YukawaVPrice::Predicted`]'s prediction, made with the first plan (Helmholtz CH2.1d3c3).
    pub(super) prediction: Option<Prediction>,
    /// The operator's precision, which the levels read.
    pub(super) precision: PhantomData<T>,
}

impl<'o, T, C> CutPlan<'o, C> for HelmholtzPlan<'_, T>
where
    T: SimdScalar + Equivalence + Default,
    C: CommunicatorCollectives,
{
    type Error = HelmholtzFmmError;

    fn plan(
        &mut self,
        octree: &Octree<'o, C>,
        counts: &mut PointCounts<'_>,
        comm: &C,
    ) -> Result<Plan, HelmholtzFmmError> {
        let (builder, agreed) = (self.builder, self.agreed);
        let start = Instant::now();
        let index = BoxIndex::of_octree(octree).map_err(FmmError::Plan)?;
        let points = counts.get(octree, &index, comm);
        let (levels, near) = match self.rules.take() {
            None => {
                let nlevels = index.nlevels();
                let levels = builder.levels::<T, C>(
                    (&index, points),
                    self.densities,
                    self.domain,
                    nlevels,
                    agreed,
                    comm,
                )?;
                // A tree of depth at most 1 has no far field (Helmholtz CH4.7b2d2): no box's
                // subtree counted, no near rule priced. Its depth is the agreed octree's, the same
                // on every rank, so every rank skips the same collectives.
                let near = if builder.far_field(&index) {
                    let boxes = builder.box_counts((octree, &index), points)?;
                    let near = builder.near_prices(octree, boxes, &levels, agreed, comm)?;
                    // The operator's choice predicted before the one plan (Helmholtz CH2.1d3c3):
                    // the settings agreed, so every rank predicts or none.
                    self.prediction = builder.yukawa_predicted::<T, C>(
                        (octree, &index, points),
                        (self.densities, self.domain),
                        &levels,
                        &near,
                        agreed,
                        comm,
                    )?;
                    near
                } else {
                    builder.no_near_prices(&levels, agreed)
                };
                (levels, near)
            }
            Some((levels, near)) => {
                let counts = if builder.far_field(&index) {
                    builder.box_counts((octree, &index), points)?
                } else {
                    None
                };
                let near = NearPrices {
                    counts,
                    parent: ParentCache::default(),
                    ..near
                };
                (levels, near)
            }
        };
        self.counts_time += start.elapsed();
        let start = Instant::now();
        let rule = self
            .prediction
            .as_ref()
            .map(|p| (&p.crossovers[..], &p.runs_waves[..]));
        let plan = builder.first_plan(
            octree,
            index,
            (&levels, &near),
            rule,
            agreed.pool.as_deref(),
        )?;
        self.plan_time += start.elapsed();
        self.rules = Some((levels, near));
        Ok(plan)
    }

    /// The work-weighted cut's weights (Helmholtz CHA.7e2, `HelmholtzTuning::work_cut`): on
    /// the plan of the cut by points, what the operator reads from it
    /// ([`plan_shapes`](HelmholtzFmmBuilder::plan_shapes)) and the operator's settings, unbuilt
    /// ([`operator`](HelmholtzFmmBuilder::operator)), as the build makes them after the routes;
    /// the cost model's constants of its levels before the tables
    /// ([`HelmholtzOperator::planned_level_work`], `HelmholtzCosts::level_costs` with the
    /// builder's constants or the machine class's), the largest over the ranks; the ghost leaves'
    /// source counts by a source exchange of one value per point (as Laplace's
    /// `cost::block_weights`); then per own block the counts per level weighed by them
    /// (`cost::helmholtz::block_weights`). Every input of the constants is agreed, so every rank
    /// weighs by the same model; the weights move owners only.
    fn block_weights(
        &mut self,
        octree: &Octree<'o, C>,
        plan: &Plan,
        counts: &LeafPoints,
        comm: &C,
    ) -> Result<Vec<f64>, HelmholtzFmmError> {
        let (builder, agreed) = (self.builder, self.agreed);
        let (levels, _) = self
            .rules
            .as_ref()
            .expect("the plan step plans the levels before the weights");
        let shapes = builder.plan_shapes(plan, counts, self.densities, self.domain, agreed, comm);
        let operator =
            builder.operator::<T>(*self.densities, self.domain, levels, agreed, shapes)?;
        let costs = builder.agreed_level_costs(&operator, agreed.machine, &[], comm);
        drop(operator);
        let exchange = SourceExchange::<u8>::new(plan, comm, &counts.0, 1)
            .map_err(|error| FmmError::Evaluator(EvaluatorError::Exchange(error)))?;
        let blocks = block_level_counts(
            plan,
            octree.coarse_tree_leafs(),
            exchange.leaf_counts(),
            &counts.1,
        );
        Ok(block_weights(&blocks, &costs))
    }
}

impl Levels {
    /// The waves per direction of the levels `mask` names with waves (Yukawa's per-box price of
    /// the waves, Helmholtz CH2.1d3c2), as the operator counts them: each level's quadrature
    /// once, on the pool (0 elsewhere).
    fn wave_counts(&self, mask: &[bool], pool: Option<&ThreadPool>) -> Vec<usize> {
        let count = |l: usize| {
            self.wave_precisions
                .as_ref()
                .and_then(|levels| levels[l])
                .filter(|_| mask[l])
                .map(|q| Arc::new(level_quadrature(self.k_root, l, q)))
        };
        let counted: Vec<Option<Arc<Quadrature>>> = match pool {
            Some(pool) => pool.install(|| (0..mask.len()).into_par_iter().map(count).collect()),
            None => (0..mask.len()).map(count).collect(),
        };
        // The full count also where the operator halves Yukawa's waves (Helmholtz CH2.1d3d), as the
        // operator's rules price them.
        let waves = counted
            .iter()
            .map(|q| q.as_ref().map_or(0, |q| q.wave_count()))
            .collect();
        self.counted
            .lock()
            .expect("the counted quadratures' lock")
            .extend(counted.into_iter().flatten());
        waves
    }

    /// The per-box price of a raised level: on Yukawa (named PlaneWave here; Auto's levels
    /// under `YukawaVPrice::Chosen`) Yukawa's own model of the waves per box (Helmholtz
    /// CH2.1d3c2), else the complex path's time-rule costs.
    fn raised_price(
        &self,
        v_cost_model: &VCosts,
        gradients: bool,
        (l, shape, waves): (usize, LeafVShape, usize),
    ) -> f64 {
        if self.yukawa {
            yukawa_raised_crossover(
                v_cost_model,
                &self.yukawa_costs,
                self.wave_degrees[l],
                waves,
                shape,
                gradients,
            )
        } else {
            raised_crossover(
                v_cost_model,
                &self.costs,
                self.wave_degrees[l],
                shape,
                gradients,
            )
        }
    }
}

impl NearPrices {
    /// The W and X rule's decision for `pair`: its points below the crossover of the finer
    /// leaf's level.
    fn leaf_pair(&self, pair: LeafPair) -> bool {
        match pair {
            LeafPair::W {
                source, sources, ..
            } => (sources as f64) < self.wx[2 * morton::level(source)],
            LeafPair::X {
                target, targets, ..
            } => (targets as f64) < self.wx[2 * morton::level(target) + 1],
        }
    }
}

impl HelmholtzFmmBuilder {
    /// Steps 1 and 2: the settings, MPI threading and the pool, finite points, the supplied
    /// domain (one agreement); the node; whether there are points at all, with the largest
    /// number of ranks per node and the points per leaf.
    pub(super) fn agree_settings<T: 'static, C: CommunicatorCollectives>(
        &self,
        sources: &[[f64; 3]],
        targets: &[[f64; 3]],
        comm: &C,
    ) -> Result<Agreed, HelmholtzFmmError> {
        // Step 1: settings, MPI threading, finite points, the supplied domain; one agreement. The
        // pool comes after step 2, which agrees the points it is capped by (Helmholtz CH4.7a).
        let provided = mpi::environment::threading_support();
        let local = self.check_settings().and_then(|()| {
            self.check_precision::<T>()?;
            self.check_threading(provided)?;
            check_finite(sources, PointSet::Sources)?;
            check_finite(targets, PointSet::Targets)?;
            let supplied = self.domain.map(|c| Domain::new(&PhysicalBox::new(c)));
            let supplied = supplied.transpose().map_err(FmmError::from)?;
            // A device backend is opened here, so that its refusals are input errors of this
            // rank agreed by the same all-reduce (Helmholtz CH7.2a, as Laplace's).
            let device = open_device::<T>(self.backend, self.tuning.pair_calls)?;
            Ok((supplied, device))
        });
        let (supplied, device) = agree(comm, local)?;
        // The node (proposal §2, constraint 7): one split of the communicator by node, on
        // every rank, whose size divides the waves budget of the exponential M2L (step 7).
        let node = comm.split_shared(comm.rank());
        // The node of the multipole exchange's forwarding tree (Helmholtz CHA.7b; Laplace's Phase
        // 5S T8s): the rank of the node's first rank in `comm`, from this split without
        // communication.
        let node_id =
            node.group()
                .translate_rank(0, &comm.group())
                .expect("the node's ranks are ranks of the communicator") as usize;

        // Step 2: are there points at all? The same all-reduce agrees the largest number of
        // ranks per node and the points per leaf (the rule's differ only where the ranks'
        // ISAs do; constraints 2 and 9).
        let tolerance = match self.degrees {
            Degrees::Tolerance(epsilon) => Some(epsilon),
            Degrees::PerLevel(_) => None,
        };
        let isa = match self.p2p.resolve() {
            Ok(P2pChoice::Isa(isa)) => isa,
            _ => Isa::Scalar,
        };
        let max_points_per_leaf = self.max_points_per_leaf.unwrap_or_else(|| {
            super::default_max_points_per_leaf(tolerance, Machine::new(isa, self.machine_backend()))
        });
        // The tables per node as set, and the largest number of ranks on one node, which resolves
        // `NodeTables::Auto` (Helmholtz CH8.0d): one all-reduce on every rank, whatever the setting,
        // before the flags below that the resolved setting decides. A rank whose setting differs
        // fails every rank here.
        let requested = [NodeTables::Auto, NodeTables::PerRank, NodeTables::PerNode]
            .map(|tables| u64::from(self.tuning.node_tables == tables));
        let local = [requested[0], requested[1], requested[2], node.size() as u64];
        let set = reduced(comm, &local, SystemOperation::max());
        if set[..3].iter().sum::<u64>() != 1 {
            return Err(HelmholtzFmmError::NodeTables);
        }
        let node_tables = match self.tuning.node_tables {
            NodeTables::Auto if set[3] > 1 => NodeTables::PerNode,
            NodeTables::Auto => NodeTables::PerRank,
            tables => tables,
        };
        // The same all-reduce agrees the tables per node (Helmholtz CH8.0b) and, under them, the
        // settings that decide the signatures per node (Helmholtz CH8.0c2a): each changes which
        // collectives the build runs, so a rank that differs fails every rank here, before them.
        let per_node = u64::from(node_tables == NodeTables::PerNode);
        let signatures = u64::from(self.signatures_per_node(node_tables));
        let counted = u64::from(
            self.signatures_per_node(node_tables) && self.tuning.diagonal_budget != usize::MAX,
        );
        // The diagonal tables' fill (Helmholtz CH8.0c2b): the leader's runs other collectives.
        let leader = u64::from(per_node == 1 && self.tuning.diagonal_tables_by_leader);
        let assigned = self.tuning.global_assignment == super::GlobalAssignment::Assigned;
        let budget = if signatures == 1 {
            self.tuning.diagonal_budget as u64
        } else {
            0
        };
        let local = [
            (sources.len() + targets.len()) as u64,
            node.size() as u64,
            max_points_per_leaf as u64,
            per_node,
            1 - per_node,
            signatures,
            1 - signatures,
            counted,
            1 - counted,
            // The signature budget itself under the signatures per node: ranks whose levels differ
            // would wait in different level calls' writes.
            budget,
            !budget,
            leader,
            1 - leader,
            // A device backend (Helmholtz CH7.2a) adds collectives to the build and to every
            // evaluation: a rank that differs fails every rank here.
            u64::from(device.is_some()),
            u64::from(device.is_none()),
            // The assigned `Global` locals (Helmholtz CH8.6b) add an all-gather and a plan build to
            // the build and a local exchange per level to every evaluation.
            u64::from(assigned),
            u64::from(!assigned),
        ];
        let agreed = reduced(comm, &local, SystemOperation::max());
        if agreed[13] == 1 && agreed[14] == 1 {
            return Err(HelmholtzFmmError::BackendDiffers);
        }
        if agreed[15] == 1 && agreed[16] == 1 {
            return Err(HelmholtzFmmError::GlobalAssignment);
        }
        if (agreed[3] == 1 && agreed[4] == 1)
            || (agreed[5] == 1 && agreed[6] == 1)
            || (agreed[7] == 1 && agreed[8] == 1)
            || agreed[9] != !agreed[10]
            || (agreed[11] == 1 && agreed[12] == 1)
        {
            return Err(HelmholtzFmmError::NodeTables);
        }
        if agreed[0] == 0 {
            return Err(FmmError::NoPoints.into());
        }
        let ranks_per_node = agreed[1].max(1) as usize;
        let max_points_per_leaf = agreed[2] as usize;
        drop(node);
        // The node of the signatures per node, split on every rank alike (the setting is agreed).
        let signature_node = (signatures == 1).then(|| Node::split(comm));
        Ok(Agreed {
            pool: None,
            points: agreed[0] as usize,
            supplied,
            tolerance,
            machine: Machine::new(isa, self.machine_backend()),
            node_tables,
            ranks_per_node,
            node_id,
            max_points_per_leaf,
            signature_node,
            count_node_sources: counted == 1,
            device,
        })
    }

    /// After step 2 (Helmholtz CH4.7a): the pool of [`capped_threads`] threads, the threads asked
    /// for capped by step 2's agreed points under `HelmholtzTuning::points_per_thread` at this
    /// rank's ISA, and its build agreed (one all-reduce, on every rank whatever the threads).
    /// Under a work cap (Helmholtz CH4.7b2d1) it serves the steps before the operator's settings
    /// and stays where [`work_pool`](Self::work_pool) asks the same count: a pool built after the
    /// plan starts its threads on the node that holds the build's memory (Kathleen, one rank of 40
    /// threads over two sockets: 41 busy threads on 21 cores, the evaluation 1.2–1.3× slower until
    /// the scheduler spreads them; `tetraleaf-validate/results/helmholtz-ch4-7b2d1.md`).
    ///
    /// # Collective operation
    pub(super) fn agreed_pool<C: CommunicatorCollectives>(
        &self,
        agreed: &mut Agreed,
        comm: &C,
    ) -> Result<(), HelmholtzFmmError> {
        let per_thread = self.tuning.points_per_thread.resolve(agreed.machine);
        let threads = capped_threads(self.threads, agreed.points, per_thread);
        agreed.pool = agree(comm, Self::pool(threads))?;
        Ok(())
    }

    /// Under a work cap (`HelmholtzTuning::work_per_thread`; Helmholtz CH4.7b2d1), after the
    /// operator's settings: the planned work W of every rank
    /// ([`planned_pool_work`](Self::planned_pool_work)), its largest over the ranks (one
    /// all-reduce), and where [`work_capped_threads`] differs from the pool's count (the points
    /// cap's, [`agreed_pool`](Self::agreed_pool)), a pool of that count in its place, the operator
    /// on it. Returns the operator and the agreed W, `None` without a work cap.
    ///
    /// The cap is each rank's class's (`WorkPerThread::resolve` at its ISA), agreed as its largest
    /// seconds per thread over the ranks and none where any rank has none (constraint 9), as are
    /// W and the pools' counts, so that every rank builds or keeps a pool alike. The points cap's
    /// pool stays where its count lies within [`POOL_KEEP_SHARE`] of the work cap's on every rank:
    /// a new pool's threads start near the build's memory (on Kathleen one rank's 40 threads
    /// rebuilt at 40 ran 1.2–1.3× slower, and W1 at kD = 50 went from 39 to 40), so a near count
    /// is not worth one.
    ///
    /// # Collective operation
    ///
    /// On every rank alike, whatever the settings: one all-reduce, and the pool's agreement where
    /// the agreed values replace it.
    pub(super) fn work_pool<T, C>(
        &self,
        operator: HelmholtzOperator<T, Unbuilt>,
        (plan, leaf_points, levels): (&Plan, &LeafPoints, &Levels),
        agreed: &mut Agreed,
        comm: &C,
    ) -> Result<(HelmholtzOperator<T, Unbuilt>, Option<f64>), HelmholtzFmmError>
    where
        T: SimdScalar + Equivalence + Default,
        C: CommunicatorCollectives,
    {
        let cap = self.tuning.work_per_thread.resolve(agreed.machine);
        let work = match cap {
            Some(_) => self.planned_pool_work(&operator, plan, leaf_points, levels, agreed.machine),
            None => 0.0,
        };
        let built = agreed
            .pool
            .as_ref()
            .map_or(1, |pool| pool.current_num_threads()) as f64;
        // W (a model that is not finite caps nothing), the seconds per thread (none: ∞) and the
        // pools' counts, largest and smallest, agreed in one all-reduce.
        let local = [
            if work.is_finite() {
                work
            } else {
                f64::INFINITY
            },
            cap.unwrap_or(f64::INFINITY),
            built,
            -built,
        ];
        let [work, per_thread, most, fewest] = reduced(comm, &local, SystemOperation::max())[..]
        else {
            unreachable!("four values reduced")
        };
        if per_thread.is_infinite() {
            return Ok((operator, None));
        }
        let threads = work_capped_threads(self.threads, work, per_thread);
        if most == -fewest && (most - threads as f64).abs() <= POOL_KEEP_SHARE * threads as f64 {
            return Ok((operator, Some(work)));
        }
        // The old pool goes first, so that its threads end before the new ones start.
        agreed.pool = None;
        let operator = operator.replace_pool(None);
        agreed.pool = agree(comm, Self::pool(threads))?;
        Ok((operator.replace_pool(agreed.pool.clone()), Some(work)))
    }

    /// This rank's planned work (Helmholtz CH4.7b2d1), the modelled seconds at one thread of the
    /// pool's work in the build and one evaluation, from the settings, the plan and its points per
    /// leaf before the tables: the cost model per level and kind (`priced_cost_model`, as the cut
    /// prices; `HelmholtzCosts::level_costs`) of [`HelmholtzOperator::planned_level_work`] with no
    /// waves counted (their quadrature is the build's to count), over `cost::level_counts` of the
    /// plan (a ghost leaf's sources taken as this rank's mean per local leaf: their counts come
    /// with the evaluator's exchange); a level with waves priced instead per box with a V row by the
    /// time rule's model ([`DiagonalCosts::plane_wave`], `levels`' agreed costs) at its degree; and
    /// on each level with a V pair on this rank, its M2L tables' modelled build
    /// ([`HelmholtzOperator::planned_builds`]' totals by the class's `TableBuildCosts`), counted once
    /// per rank: an overestimate where a node's ranks share the tables (`NodeTables::PerNode`) or a
    /// table store holds them, and a level whose M2L is left out or pruned prices no waves. Without
    /// communication.
    pub(super) fn planned_pool_work<T, S>(
        &self,
        operator: &HelmholtzOperator<T, S>,
        plan: &Plan,
        (sources, targets): &LeafPoints,
        levels: &Levels,
        isa: Machine,
    ) -> f64
    where
        T: SimdScalar + Equivalence + Default,
        S: TableState,
    {
        let uncounted = vec![true; operator.nlevels()];
        let work = operator.planned_level_work_counting(self.tuning.pair_calls, &uncounted);
        let costs = self
            .priced_cost_model(isa)
            .level_costs(&work, self.gradients);
        let tables: Vec<f64> = operator
            .planned_builds(&table_build_costs(isa))
            .iter()
            .map(PlannedBuild::total)
            .collect();
        let leaves = plan.index().leaves().len();
        let mean = match sources.len() {
            0 => 0,
            n => (sources.iter().sum::<usize>() + n / 2) / n,
        };
        let mut all = sources.clone();
        all.resize(leaves.max(sources.len()), mean);
        let counts = level_counts(plan, &all, targets);
        let waves = levels.costs.plane_wave;
        (0..counts.len().min(work.len()))
            .map(|l| {
                let modelled = costs[l].cost(&counts[l])
                    + match work[l].m2l {
                        LevelM2l::PlaneWave { .. }
                            if !work[l].skipped[OperatorKind::M2l as usize] =>
                        {
                            counts[l].v_boxes as f64 * DiagonalCosts::unit(waves, work[l].degree)
                        }
                        _ => 0.0,
                    };
                let built = if counts[l].kinds.get(OperatorKind::M2l) > 0 {
                    tables[l]
                } else {
                    0.0
                };
                modelled * 1e-9 + built
            })
            .sum()
    }

    /// Step 4: the leaf key of every point (sources, then targets) and the octree with the leaf
    /// rule.
    pub(super) fn tree<'o, C: CommunicatorCollectives>(
        &self,
        coordinates: &[f64],
        domain: &Domain,
        agreed: &Agreed,
        comm: &'o C,
    ) -> (Vec<MortonKey>, Tree<'o, C>) {
        let leaf_level = min_leaf_level(&self.k, domain, self.tuning.c_leaf);
        let options = OctreeOptions::new()
            .with_max_level(self.max_level)
            .with_max_fine_keys(agreed.max_points_per_leaf)
            .with_ghost_children(true)
            .with_min_leaf_level(leaf_level);
        // The pool only sees triples and domain bounds. Construct the
        // communicator-owning tree here, after the indexed collection.
        #[cfg(feature = "gpu")]
        if agreed.device.is_some()
            && comm.size() == 1
            && coordinates.len() >= 3 * pipeline::LOAD_GRAIN
            && let Some(pool) = agreed.pool.as_deref()
        {
            let keys = pooled_keys(coordinates, domain, pool);
            let octree = Octree::new(&keys, options, comm);
            return (keys, Tree { leaf_level, octree });
        }
        let (keys, octree) = pipeline::octree(coordinates, domain, options, comm);
        (keys, Tree { leaf_level, octree })
    }

    /// Steps 5 and 6: the points to their owners, routed on the local leaves of `index`, the
    /// first plan's (every plan of the octree has its local leaves; Helmholtz CHA.7e1: after
    /// the plan, as in Laplace's build). Three coordinates per point move now, and on every
    /// evaluation c m strengths per source and the output values per target. The keys and the
    /// coordinates go once routed. The arrivals' leaves are looked up on `pool` (Helmholtz CH4.0k).
    pub(super) fn routes<C: CommunicatorCollectives>(
        &self,
        densities: &Densities,
        (tree, index, pool): (&Tree<'_, C>, &BoxIndex, Option<&ThreadPool>),
        keys: Vec<MortonKey>,
        nsources: usize,
        coordinates: Vec<f64>,
        domain: &Domain,
    ) -> Result<(Points, OwnedCoordinates), HelmholtzFmmError> {
        let output_values = densities.target_output_point_size(self.gradients);
        let per_item = output_values.max(3).max(densities.strengths());
        let routed = Points::route(
            &tree.octree,
            (index, pool),
            (&keys, nsources),
            &coordinates,
            domain,
            per_item,
        )?;
        drop(keys);
        drop(coordinates);
        Ok(routed)
    }

    /// Step 7's first part, before the plan (Helmholtz CH4.0d2): the degrees and the M2L's
    /// agreed settings, which the V rule reads. The largest number of sources in a leaf, over
    /// every rank, sizes P2P's scratch; `counts` are the points of every local leaf, counted
    /// before they move (Helmholtz CHA.7e1).
    pub(super) fn levels<T: SimdScalar, C: CommunicatorCollectives>(
        &self,
        (index, (sources, _)): (&BoxIndex, &LeafPoints),
        densities: &Densities,
        domain: &Domain,
        nlevels: usize,
        agreed: &Agreed,
        comm: &C,
    ) -> Result<Levels, HelmholtzFmmError> {
        let isa = agreed.machine;
        let local = sources.iter().copied().max().unwrap_or(0);
        let mut max_leaf_points = 0usize;
        comm.all_reduce_into(&local, &mut max_leaf_points, SystemOperation::max());
        // The tree's mean source points per occupied leaf, which Yukawa's term reads on trees
        // sparser than its calibration's (Helmholtz CH2.3i): counted on every rank, whatever the
        // setting.
        let mean_points = mean_source_points(sources, comm);
        // And whether the tree is a volume, read by the occupied boxes' growth (Helmholtz CH2.3k): counted on
        // every rank, whatever the setting.
        let tree = tree_shape(index, sources, nlevels, mean_points, comm);
        // The degrees and the levels' tolerances ε_l they meet, derived once (Helmholtz CHA.7f).
        let ResolvedDegrees {
            mut degrees,
            tolerances,
        } = agree(
            comm,
            self.degrees
                .resolve_levels(
                    // The rule for the outputs asked (Helmholtz CH2.3h): without gradients it may
                    // drop the terms that serve ∇φ.
                    // And on a tree sparser than the term's calibration, its scale raised
                    // unless the tree is a volume (Helmholtz CH2.3i, CH2.3k).
                    &self
                        .tuning
                        .degree_rule
                        .for_outputs(self.gradients)
                        .for_leaves(tree),
                    &self.k,
                    domain,
                    nlevels,
                )
                .map_err(HelmholtzFmmError::from),
        )?;
        // An override's degree in place of the rule's (Helmholtz CH4.4b), before every rule
        // that reads the degrees.
        for o in &self.tuning.m2l_overrides {
            if let (Some(p), Some(slot)) = (o.degree, degrees.get_mut(o.level)) {
                *slot = p;
            }
        }
        // Auto's crossover, agreed over the ranks (constraints 2 and 9): the smallest of
        // every rank's, which differ only where the ranks' ISAs do.
        // Yukawa's constants are a class of their own (Helmholtz CH2.1d3a).
        let yukawa = self.k.kind() == WavenumberKind::Yukawa;
        let local = self.tuning.m2l_max_degree.unwrap_or_else(|| {
            if yukawa {
                auto_yukawa_batched_max_degree(isa)
            } else {
                auto_batched_max_degree(isa, densities.multipole_planes())
            }
        }) as u64;
        let mut max_degree = 0u64;
        comm.all_reduce_into(&local, &mut max_degree, SystemOperation::min());
        // And the smallest degree of Auto's exponential M2L, agreed alike (Helmholtz CH6.2h).
        let local = self
            .tuning
            .m2l_plane_wave_min_degree
            .unwrap_or_else(|| auto_plane_wave_min_degree(isa, densities.multipole_planes()))
            as u64;
        let mut plane_wave_min_degree = 0u64;
        comm.all_reduce_into(&local, &mut plane_wave_min_degree, SystemOperation::min());
        // The levels whose M2L is the exponential one: the operator's choice from the same
        // settings and degrees (`wave_levels`, Helmholtz CHA.11), less, under the diagonal
        // form's time rule, those it takes after the plan (Helmholtz CH4.3b1). There merge and
        // shift serves a parent's sources to its children by geometric masks, so the V rule
        // decides per parent and source (`v_group`), which converts exact pairs under every
        // M2L, so a level the form takes keeps an exact plan.
        let k_root = Complex::new(
            self.k.re() * radius(0, domain),
            self.k.im() * radius(0, domain),
        );
        // The diagonal form's time rule's costs (Helmholtz CH4.3b1), agreed alike (the
        // largest of each constant).
        let local = self
            .tuning
            .diagonal_costs
            .unwrap_or_else(|| diagonal_costs(isa))
            .to_array();
        // Keep the high-precision fit separate from fallback coefficients
        // until the resolving degree is known, using the same collective.
        let mut prices = [0.0; DIAGONAL_COST_CONSTANTS + 3];
        prices[..DIAGONAL_COST_CONSTANTS].copy_from_slice(&local);
        prices[DIAGONAL_COST_CONSTANTS..].copy_from_slice(
            &crate::helmholtz::operator::iprec3_unit(isa, self.tuning.diagonal_costs),
        );
        let mut agreed_costs = [0.0; DIAGONAL_COST_CONSTANTS + 3];
        comm.all_reduce_into(&prices[..], &mut agreed_costs[..], SystemOperation::max());
        let (base, high) = agreed_costs.split_at(DIAGONAL_COST_CONSTANTS);
        let costs = DiagonalCosts::from_array(base.try_into().unwrap());
        let iprec3 = high.try_into().unwrap();
        // The cost model of Auto's waves on Yukawa (Helmholtz CH2.1d3b), agreed alike.
        let local = self
            .tuning
            .yukawa_m2l_costs
            .unwrap_or_else(|| yukawa_m2l_costs(isa))
            .to_array();
        let mut agreed_costs = [0.0f64; YUKAWA_M2L_COST_CONSTANTS];
        comm.all_reduce_into(&local[..], &mut agreed_costs[..], SystemOperation::max());
        let yukawa_costs = YukawaM2lCosts::from_array(agreed_costs);
        // On Yukawa each level's waves read the degree rule's term's ε_l (Helmholtz CH2.1d2b), on
        // complex k its complex-k term's (CH5.1b), as the operator's do (`with_level_tolerances`).
        let wave_settings = WaveSettings {
            m2l: self.m2l,
            precision: &self.tuning.plane_wave_precision,
            auto_plane_wave: self.tuning.auto_plane_wave,
            min_degree: usize::try_from(plane_wave_min_degree).unwrap_or(usize::MAX),
            tolerances: tolerances.as_ref(),
            floor: self.tuning.wave_floor,
        };
        let wave_precisions = wave_levels::<T>(&wave_settings, k_root, &degrees);
        let waves: Vec<bool> = match &wave_precisions {
            Some(levels) => levels.iter().map(Option::is_some).collect(),
            None => vec![false; degrees.len()],
        };
        // The degree of each level's waves where predicted (p_w, CH6.1g, at the level's waves'
        // tolerance, CH2.1d2b; the degree given elsewhere).
        let wave_degrees = (0..degrees.len())
            .map(|l| match wave_settings.level_tolerance(l) {
                Some(epsilon) if waves[l] => plane_wave_degree(degrees[l], epsilon),
                _ => degrees[l],
            })
            .collect();
        // On Yukawa under Auto the levels with waves are candidates, which the operator's cost
        // model may give to Batched or Rotation after the plan (Helmholtz CH2.1d3b).
        let yukawa_auto = yukawa && self.m2l == HelmholtzM2l::Auto;
        Ok(Levels {
            max_leaf_points,
            tree,
            degrees,
            tolerances,
            yukawa,
            yukawa_auto,
            max_degree,
            plane_wave_min_degree,
            k_root,
            costs,
            iprec3,
            yukawa_costs,
            wave_precisions,
            waves,
            wave_degrees,
            counted: Mutex::new(Vec::new()),
        })
    }

    /// Every box's subtree counts, where a rule reads them (the empty-box rule, the near rules):
    /// an exchange of the points per local leaf `counts` of `index`, a box index of `octree`.
    pub(super) fn box_counts<C: CommunicatorCollectives>(
        &self,
        (octree, index): (&Octree<'_, C>, &BoxIndex),
        (sources, targets): &LeafPoints,
    ) -> Result<Option<LeafCounts>, HelmholtzFmmError> {
        // The plan with the empty-box rule and the V pairs' near rule (Helmholtz CH4.0d2) from
        // the points per local leaf, counted before they move (Helmholtz CHA.7e1). Every plan
        // of the octree has the index's local leaves, so the counts, the routes and the leaf
        // ranges hold for it.
        if self.tuning.empty_boxes
            || self.tuning.near_v != VNear::Off
            || self.tuning.near_wx != WxNear::Off
        {
            let counts = LeafCounts::exchange_with_boxes(octree, index, sources, targets)
                .map_err(|error| FmmError::Evaluator(EvaluatorError::Exchange(error)))?;
            Ok(Some(counts))
        } else {
            Ok(None)
        }
    }

    /// Whether the build runs the steps that serve the far field on the tree of `index`: on a tree
    /// of more than two levels, or under the test hook `far_steps_everywhere` (Helmholtz CH4.7b2d2).
    /// A tree of depth at most 1 has no far field: the root's children all touch, so no level holds
    /// a V, W or X pair. A function of the agreed octree's depth and the settings alone, the same on
    /// every rank.
    pub(super) fn far_field(&self, index: &BoxIndex) -> bool {
        index.nlevels() > 2 || self.tuning.far_steps_everywhere
    }

    /// The near rules' prices of a tree without a far field ([`far_field`](Self::far_field)
    /// false; Helmholtz CH4.7b2d2): no counts, so no plan rule (no pair to convert, and an empty box
    /// does no work any output reads); no crossover is read. Without communication.
    pub(super) fn no_near_prices(&self, levels: &Levels, agreed: &Agreed) -> NearPrices {
        let n = levels.degrees.len();
        NearPrices {
            counts: None,
            v_cost_model: self.priced_near_costs(agreed.machine).0,
            wx: vec![0.0; 2 * n],
            raised_waves: vec![false; n],
            crossovers: vec![0.0; n],
            raised_v_shapes: None,
            parent: ParentCache::default(),
        }
    }

    /// The near rules' prices before the plan, from every box's subtree counts `counts`
    /// ([`box_counts`](Self::box_counts)): the W and X crossovers and the V crossovers, each
    /// agreed over the ranks, with the raised levels' per-box price under `PerBox`.
    pub(super) fn near_prices<C: CommunicatorCollectives>(
        &self,
        octree: &Octree<'_, C>,
        counts: Option<LeafCounts>,
        levels: &Levels,
        agreed: &Agreed,
        comm: &C,
    ) -> Result<NearPrices, HelmholtzFmmError> {
        let (isa, degrees, waves) = (agreed.machine, &levels.degrees, &levels.waves);
        // The W and X crossovers of each level (Helmholtz CH4.0d3), by the finer leaf's
        // level: named, or the cost model's at the level's degree; agreed over the ranks.
        // The near rules' cost model: named, or the machine class's for k's kind.
        // Yukawa's own since Helmholtz CH2.1d3c1.
        // Dipole sources scale the P2P and the P2L (Helmholtz CH9.0c2b).
        let (v_cost_model, wx_cost_model) = self.priced_near_costs(isa);
        // The degrees are those given, before the exponential M2L's raise: where a raised
        // level runs M2P and P2L at p_w (`PlaneWaveRaise::Level`, `Leaves`), the crossovers
        // are low, which converts fewer pairs, never a wrong one.
        let local: Vec<f64> = (0..degrees.len())
            .flat_map(|l| match self.tuning.near_wx {
                WxNear::Off => [0.0, 0.0],
                WxNear::Crossovers { w, x } => [w, x],
                WxNear::CostModel => wx_crossovers(&wx_cost_model, &v_cost_model, degrees[l]),
            })
            .collect();
        let wx = reduced(comm, &local, SystemOperation::min());
        // The levels whose waves are raised (p_w above the degree given), and those that
        // `VRaisedPrice::PerBox` prices per box (Helmholtz CH4.3b2d).
        let raised_waves: Vec<bool> = (0..degrees.len())
            .map(|l| waves[l] && levels.wave_degrees[l] > degrees[l])
            .collect();
        // On Yukawa under Auto the levels with waves are candidates, which the operator's cost
        // model may give to Batched or Rotation after the plan (Helmholtz CH2.1d3b): priced as
        // the Batched rule's M2L, as Auto without waves prices them (Yukawa's own V costs are
        // CH2.1d3c's), never as the waves; their V pairs still convert per (parent, source).
        let yukawa_auto = levels.yukawa_auto;
        let raised_levels: Vec<bool> = raised_waves
            .iter()
            .map(|&raised| {
                raised
                    && !yukawa_auto
                    && self.tuning.near_v == VNear::CostModel
                    && self.tuning.v_raised_price == VRaisedPrice::PerBox
            })
            .collect();
        // The crossover of each level: named, or the cost model's for the cheapest M2L the
        // setting may run there (Auto's choice after the plan reads the pairs left, so a
        // dearer one only means that more pairs would have paid).
        let crossovers: Vec<f64> = (0..degrees.len())
            .map(|l| match self.tuning.near_v {
                VNear::Off => 0.0,
                VNear::Crossover(n) => n,
                VNear::CostModel => {
                    let p = degrees[l];
                    let cheapest = match self.m2l {
                        // Yukawa's crossover its own (Helmholtz CH2.1d3a).
                        HelmholtzM2l::Auto if p <= levels.max_degree as usize => {
                            HelmholtzM2l::Batched
                        }
                        HelmholtzM2l::Auto | HelmholtzM2l::PlaneWave => HelmholtzM2l::Rotation,
                        m2l => m2l,
                    };
                    let other = v_crossover(&v_cost_model, cheapest, p, self.gradients);
                    if !waves[l] {
                        other
                    } else {
                        let waves = v_crossover(
                            &v_cost_model,
                            HelmholtzM2l::PlaneWave,
                            levels.wave_degrees[l],
                            self.gradients,
                        );
                        // A Yukawa candidate: the Batched rule's M2L (Helmholtz CH2.1d3b).
                        if yukawa_auto { other } else { waves }
                    }
                }
            })
            .collect();
        // Agreed over the ranks (the smallest), so that ranks of different ISAs decide alike
        // (constraints 2 and 9).
        let crossovers = reduced(comm, &crossovers, SystemOperation::min());
        // Under `PerBox`, each raised level's leaves and V entries that the per-pair crossover
        // leaves (its V rule's decision per (parent, source), as the plan would take it),
        // counted from the keys and counts and summed over the ranks; then the level's
        // crossover the higher of the per-pair one and the waves' cost per box over those
        // entries per leaf, agreed alike. The settings and the waves are every rank's, so
        // every rank takes part (constraints 2 and 9).
        let raised_v_shapes = if raised_levels.contains(&true) {
            let local = leaf_v_shapes(
                octree.all_keys(),
                counts.as_ref(),
                self.tuning.empty_boxes,
                &raised_levels,
                &crossovers,
                agreed.pool.as_deref(),
            );
            Some(summed_v_shapes(comm, &local))
        } else {
            None
        };
        let crossovers = match &raised_v_shapes {
            Some(shapes) => {
                let waves = if levels.yukawa {
                    levels.wave_counts(&raised_levels, agreed.pool.as_deref())
                } else {
                    vec![0; raised_levels.len()]
                };
                let local: Vec<f64> = (0..crossovers.len())
                    .map(|l| {
                        if raised_levels[l] {
                            crossovers[l].max(levels.raised_price(
                                &v_cost_model,
                                self.gradients,
                                (l, shapes[l], waves[l]),
                            ))
                        } else {
                            crossovers[l]
                        }
                    })
                    .collect();
                reduced(comm, &local, SystemOperation::min())
            }
            None => crossovers,
        };
        Ok(NearPrices {
            counts,
            v_cost_model,
            wx,
            raised_waves,
            crossovers,
            raised_v_shapes,
            parent: ParentCache::default(),
        })
    }

    /// The cost model's constants of `operator`'s levels ([`HelmholtzOperator::planned_level_work`],
    /// `HelmholtzCosts::level_costs` with `HelmholtzTuning::cost_model`'s
    /// constants or those of `isa`'s class), the largest of each over the ranks (one all-reduce;
    /// constraint 9: ranks of different classes weigh alike). The weights of the work-weighted cut
    /// (Helmholtz CHA.7e2) and of the assigned `Global` locals (CH8.6b). No waves are counted on
    /// the levels `uncounted` names (Helmholtz CH4.7b1a: levels whose boxes no weight prices by M2L).
    pub(super) fn agreed_level_costs<T, S, C>(
        &self,
        operator: &HelmholtzOperator<T, S>,
        machine: Machine,
        uncounted: &[bool],
        comm: &C,
    ) -> Vec<LevelCosts>
    where
        T: SimdScalar + Equivalence + Default,
        S: TableState,
        C: CommunicatorCollectives,
    {
        let work = operator.planned_level_work_counting(self.tuning.pair_calls, uncounted);
        // Dipole sources scale P2P, P2M and P2L (Helmholtz CH9.0c2b).
        let local = self
            .priced_cost_model(machine)
            .level_costs(&work, self.gradients);
        let flat: Vec<f64> = local
            .iter()
            .flat_map(|c| c.alpha.into_iter().chain([c.m2l_box, c.m2l_call]))
            .collect();
        reduced(comm, &flat, SystemOperation::max())
            .as_chunks::<10>()
            .0
            .iter()
            .map(|c| LevelCosts {
                alpha: core::array::from_fn(|k| c[k]),
                m2l_box: c[8],
                m2l_call: c[9],
            })
            .collect()
    }

    /// The plan, once, on the index, with the empty-box rule, the W and X rule and the V rule
    /// of `near`'s crossovers (the rules the settings turn on), its local loops on `pool` (Helmholtz
    /// CH4.0k).
    pub(super) fn first_plan<C: CommunicatorCollectives>(
        &self,
        octree: &Octree<'_, C>,
        index: BoxIndex,
        (levels, near): (&Levels, &NearPrices),
        rule: Option<(&[f64], &[bool])>,
        pool: Option<&ThreadPool>,
    ) -> Result<Plan, HelmholtzFmmError> {
        let all_keys = octree.all_keys();
        let leaf_pairs = |pair: LeafPair| near.leaf_pair(pair);
        // `Before`'s V rule, or `Predicted`'s (Helmholtz CH2.1d3c3).
        let (crossovers, grouped) = rule.unwrap_or((&near.crossovers, &levels.waves));
        let v_pairs = |pair: VPair| {
            v_rule(
                pair,
                crossovers,
                grouped,
                (all_keys, near.counts.as_ref()),
                &near.parent,
            )
        };
        let near_on = self.tuning.near_v != VNear::Off || self.tuning.near_wx != WxNear::Off;
        let plan = plan_on(
            octree,
            index,
            near.counts.as_ref(),
            self.tuning.empty_boxes,
            (
                near_on.then_some(&leaf_pairs as &(dyn Fn(LeafPair) -> bool + Sync)),
                (self.tuning.near_v != VNear::Off)
                    .then_some(&v_pairs as &(dyn Fn(VPair) -> bool + Sync)),
            ),
            (None, pool),
        )?;
        Ok(plan)
    }

    /// m* by degree, agreed (one all-reduce), and this rank's dense budget: what `plan_shapes` gives
    /// the operator besides the plan's counts (Helmholtz CH2.1d3c3: also before the plan).
    fn columns_and_budget<C: CommunicatorCollectives>(
        &self,
        densities: &Densities,
        agreed: &Agreed,
        comm: &C,
    ) -> (Vec<f64>, usize) {
        let isa = agreed.machine;
        // And m* by degree, agreed alike (the largest), so that ranks of different ISAs
        // choose the same levels (constraints 2 and 9).
        let local: Vec<f64> = (0..=MAX_TERM_DEGREE)
            .map(|p| {
                if self.k.kind() == WavenumberKind::Yukawa {
                    auto_yukawa_batched_min_columns(isa, p)
                } else {
                    auto_batched_min_columns(isa, densities.multipole_planes(), p)
                }
            })
            .collect();
        let min_columns = reduced(comm, &local, SystemOperation::max());
        // The dense budget of this rank: its own, at most the node's over the ranks per node
        // (constraint 7); with the tables per node, the node's one copy, at most the node's budget,
        // undivided (Helmholtz CH8.0b).
        let dense_budget = match agreed.node_tables {
            NodeTables::PerNode => self.dense_budget.min(self.tuning.dense_node_budget),
            _ => self
                .dense_budget
                .min(self.tuning.dense_node_budget / agreed.ranks_per_node),
        };
        (min_columns, dense_budget)
    }

    /// The levels pruned (Helmholtz CH2.3a, CH2.3g) on the box index `index` of `nlevels` levels with
    /// the points per local leaf (two all-reduces, on every rank whatever the setting; Helmholtz
    /// CH2.1d3c3: also before the plan, on the index the plan takes).
    fn pruned_levels_of<C: CommunicatorCollectives>(
        &self,
        index: &BoxIndex,
        nlevels: usize,
        (sources, targets): (&[usize], &[usize]),
        domain: &Domain,
        agreed: &Agreed,
        comm: &C,
    ) -> usize {
        // The coarsest level holding an occupied leaf (a source or a target), agreed over the
        // ranks, and the levels pruned from it (Helmholtz CH2.3a): counted on every rank,
        // whatever the setting.
        let leaves = index.leaves();
        let local = (0..sources.len())
            .filter(|&j| sources[j] + targets[j] > 0)
            .map(|j| leaves.level(j) as u64)
            .min()
            .unwrap_or(u64::MAX);
        let mut occupied_level = 0u64;
        comm.all_reduce_into(&local, &mut occupied_level, SystemOperation::min());
        // The mean of the spacing clause (Helmholtz CH2.3g). Counted on every rank, whatever the
        // setting.
        let mean_points = mean_source_points(sources, comm);
        match (self.tuning.pruning, agreed.tolerance) {
            (Pruning::Threshold(theta), Some(epsilon)) if occupied_level != u64::MAX => {
                let leaf_level = occupied_level as usize;
                if self.tuning.pruning_spacing {
                    pruned_levels_by_spacing(
                        &self.k,
                        domain,
                        epsilon,
                        theta,
                        leaf_level,
                        nlevels,
                        mean_points,
                    )
                } else {
                    pruned_levels(&self.k, domain, epsilon, theta, leaf_level)
                }
            }
            _ => 0,
        }
    }

    /// What the operator reads from the first plan: Auto's level shapes and m* (two
    /// all-reduces), the dense budget, the buffers, the time rule's V lists, and the levels
    /// pruned from the coarsest occupied leaf.
    pub(super) fn plan_shapes<C: CommunicatorCollectives>(
        &self,
        plan: &Plan,
        (sources, targets): &LeafPoints,
        densities: &Densities,
        domain: &Domain,
        agreed: &Agreed,
        comm: &C,
    ) -> PlanShapes {
        // Auto's term for Batched (Helmholtz CH4.0): each level's V pairs and boxes, each
        // box counted by the rank that computes it, summed over the ranks.
        let shapes = if self.tuning.batched_term {
            let nlevels = plan.nlevels();
            let mut local = vec![0u64; 2 * nlevels];
            for (l, counts) in local.as_chunks_mut::<2>().0.iter_mut().enumerate() {
                let v = plan.level(l).v();
                for t in (0..v.nrows()).filter(|&t| plan.computes(l, t)) {
                    counts[0] += v.row(t).0.len() as u64;
                    counts[1] += 1;
                }
            }
            Some(
                reduced(comm, &local, SystemOperation::sum())
                    .as_chunks::<2>()
                    .0
                    .iter()
                    .map(|c| LevelShape {
                        pairs: c[0],
                        targets: c[1],
                    })
                    .collect(),
            )
        } else {
            None
        };
        let (min_columns, dense_budget) = self.columns_and_budget(densities, agreed, comm);
        // The operator's buffers from the plan (`PlanBuffers`), counted on every rank; the node's
        // union of the sources where the signatures are counted per node (Helmholtz CH8.0c2a).
        let buffers = PlanBuffers::of(plan, comm, agreed.node_sources());
        // The time rule's V lists (Helmholtz CH4.3b1): per level the boxes with a V row and the
        // pairs per offset class, each box counted by the rank that computes it, summed over
        // the ranks. Counted on every rank, whatever the setting.
        // And the distinct sources of the rank's V rows, ghosts included (Helmholtz CH4.3f): the
        // boxes whose waves the rank computes.
        let width = 2 + CLASS_COUNT;
        let mut local = vec![0u64; width * plan.nlevels()];
        let mut seen: Vec<bool> = Vec::new();
        for (l, counts) in local.chunks_exact_mut(width).enumerate() {
            let v = plan.level(l).v();
            seen.clear();
            for t in (0..v.nrows()).filter(|&t| plan.computes(l, t)) {
                let (sources, offsets) = v.row(t);
                if sources.is_empty() {
                    continue;
                }
                counts[0] += 1;
                for &d in offsets {
                    counts[2 + offset_class(d as usize)] += 1;
                }
                for &s in sources {
                    let s = s as usize;
                    if s >= seen.len() {
                        seen.resize(s + 1, false);
                    }
                    if !seen[s] {
                        seen[s] = true;
                        counts[1] += 1;
                    }
                }
            }
        }
        let diagonal_shapes: Vec<DiagonalShape> = reduced(comm, &local, SystemOperation::sum())
            .chunks_exact(width)
            .map(|c| DiagonalShape {
                targets: c[0],
                // Under `rank_wave_sources` alone (Helmholtz CH4.3f): the sum depends on the
                // partition, which no default decision may read (constraints 2 and 9).
                sources: if self.tuning.rank_wave_sources {
                    c[1]
                } else {
                    0
                },
                class_pairs: core::array::from_fn(|k| c[2 + k]),
            })
            .collect();
        let pruned = self.pruned_levels_of(
            plan.index(),
            plan.nlevels(),
            (sources, targets),
            domain,
            agreed,
            comm,
        );
        PlanShapes {
            shapes,
            min_columns,
            dense_budget,
            buffers,
            diagonal_shapes,
            pruned,
        }
    }

    /// The operator's settings first, its tables once after them, on the pool (Helmholtz
    /// CH4.0h): here the settings, unbuilt.
    pub(super) fn operator<T: SimdScalar + Equivalence + Default>(
        &self,
        densities: Densities,
        domain: &Domain,
        levels: &Levels,
        agreed: &Agreed,
        shapes: PlanShapes,
    ) -> Result<HelmholtzOperator<T, Unbuilt>, HelmholtzFmmError> {
        let ranks_per_node = agreed.ranks_per_node;
        let buffers = shapes.buffers;
        let mut operator = HelmholtzOperator::unbuilt(
            self.k,
            densities,
            domain,
            &levels.degrees,
            self.gradients,
            levels.max_leaf_points,
            self.tuning.block_budget,
        )?
        .with_p2p(self.p2p)
        .expect("the P2P kernel's ISA is available (checked in step 1)")
        .with_reference_leaves(self.tuning.reference_leaves)
        .with_m2l_tables_everywhere(self.tuning.m2l_tables_everywhere)
        .with_translations_everywhere(self.tuning.translations_everywhere)
        .with_table_store_option(
            self.table_stores
                .as_ref()
                .map(|stores| stores.of::<T>().clone()),
        )
        .with_m2l_max_degree(Some(
            usize::try_from(levels.max_degree).unwrap_or(usize::MAX),
        ))
        .with_m2l_plane_wave_min_degree(Some(
            usize::try_from(levels.plane_wave_min_degree).unwrap_or(usize::MAX),
        ))
        .with_auto_plane_wave(self.tuning.auto_plane_wave)
        .with_wave_floor(self.tuning.wave_floor)
        .with_plane_wave_precision(self.tuning.plane_wave_precision.clone())
        .with_level_tolerances(levels.tolerances.clone())
        .with_counted_quadratures(
            &levels
                .counted
                .lock()
                .expect("the counted quadratures' lock"),
        )
        .with_plane_wave_split(self.tuning.plane_wave_split)
        // Yukawa's waves halved on the host alone: the device kernels read the full waves
        // (Helmholtz CH2.1d3d).
        .with_wave_halving(self.tuning.wave_halving && self.backend == Backend::Host)
        .with_plane_wave_raise(self.tuning.plane_wave_raise)
        .with_m2l_min_columns(Some(shapes.min_columns))
        .with_level_shapes(shapes.shapes)
        .with_m2l_block_targets(self.tuning.m2l_block_targets)
        .with_batched_rows(self.tuning.batched_rows)
        .with_m2l(self.m2l, shapes.dense_budget)
        // The bound first: sized for the boxes without it, the buffer would hold every box of
        // the largest level until the bound came (218 GB on W3 at kD = 500; Helmholtz CH4.0c).
        .with_plane_wave_buffer(
            (self.tuning.plane_wave_budget != usize::MAX)
                .then(|| self.tuning.plane_wave_budget / ranks_per_node),
        )
        .with_plane_wave_boxes(&buffers.level_boxes)
        .with_rcr_split(self.tuning.rcr_split)
        .with_rcr_buffer(
            (self.tuning.rcr_budget != usize::MAX).then(|| self.tuning.rcr_budget / ranks_per_node),
        )
        .with_rcr_levels(&buffers.rcr_levels)
        .with_diagonal_budget(
            (self.tuning.diagonal_budget != usize::MAX)
                .then(|| self.tuning.diagonal_budget / ranks_per_node),
        )
        // One copy of the conversions per node under `NodeTables::PerNode` (Helmholtz CH8.0c1):
        // counted once per node, against the node's budget undivided.
        .with_diagonal_tables_budget(
            (agreed.node_tables == NodeTables::PerNode
                && self.tuning.diagonal_budget != usize::MAX)
                .then_some(self.tuning.diagonal_budget),
        )
        .with_diagonal_sources(Some(buffers.diagonal_sources.clone()))
        .with_diagonal_node_sources(buffers.diagonal_node_sources.clone())
        .with_first_far_level(buffers.first_far_level)
        .with_signatures_per_node(agreed.signature_node.is_some())
        .with_diagonal_tables_by_leader(self.tuning.diagonal_tables_by_leader)
        .with_agreed_costs(Some((levels.costs, levels.iprec3)))
        .with_diagonal_shapes(Some(shapes.diagonal_shapes))
        .with_yukawa_m2l_costs(Some(levels.yukawa_costs))
        .with_diagonal_chunk(self.tuning.diagonal_chunk)
        .with_diagonal_build(self.tuning.diagonal_build)
        .with_diagonal_damping(self.tuning.diagonal_damping)
        .with_diagonal_tolerance(self.tuning.diagonal_tolerance)
        .with_diagonal(self.diagonal)
        .with_phi_step(self.phi_step)
        .with_m2l_overrides(self.tuning.m2l_overrides.clone())
        .with_pruned_levels(shapes.pruned);
        if let Some(mul_add) = self.tuning.m2l_mul_add {
            operator = operator.with_m2l_mul_add(mul_add);
        }
        if let Some(pool) = &agreed.pool {
            operator = operator.with_pool(Arc::clone(pool));
        }
        Ok(operator)
    }

    /// The V rule priced by the M2L `planned` per level (Helmholtz CH2.1d3c2, `yukawa_chosen`; and
    /// `Predicted`'s plan, CH2.1d3c3): each level priced as the setting that runs its M2L prices it,
    /// per pair (the waves at their degree p_w, Batched and Rotation at the degree given), per box on a
    /// raised level of kept waves under `VRaisedPrice::PerBox` (`wave_counts` the kept levels' waves);
    /// the crossovers agreed, the levels that run waves, and the raised levels' shapes where counted.
    fn chosen_prices<C: CommunicatorCollectives>(
        &self,
        planned: &[HelmholtzM2l],
        wave_counts: impl FnOnce() -> Vec<usize>,
        (all_keys, pool): (&HashMap<MortonKey, KeyType>, Option<&ThreadPool>),
        levels: &Levels,
        near: &NearPrices,
        comm: &C,
    ) -> (Vec<f64>, Vec<bool>, Option<Vec<LeafVShape>>) {
        let degrees = &levels.degrees;
        let runs_waves: Vec<bool> = planned
            .iter()
            .map(|&m2l| m2l == HelmholtzM2l::PlaneWave)
            .collect();
        let local: Vec<f64> = (0..degrees.len())
            .map(|l| match planned[l] {
                HelmholtzM2l::PlaneWave => v_crossover(
                    &near.v_cost_model,
                    HelmholtzM2l::PlaneWave,
                    levels.wave_degrees[l],
                    self.gradients,
                ),
                m2l => v_crossover(&near.v_cost_model, m2l, degrees[l], self.gradients),
            })
            .collect();
        let per_pair = reduced(comm, &local, SystemOperation::min());
        // The levels whose kept waves run raised: per box under `PerBox`, as under PlaneWave
        // (Helmholtz CH4.3b2d), from Yukawa's own model of the waves per box.
        let raised: Vec<bool> = (0..degrees.len())
            .map(|l| {
                runs_waves[l]
                    && levels.wave_degrees[l] > degrees[l]
                    && self.tuning.v_raised_price == VRaisedPrice::PerBox
            })
            .collect();
        let mut chosen_v_shapes = None;
        let chosen_crossovers = if raised.contains(&true) {
            // The kept levels' waves per direction, from the operator's cache, which
            // `planned_m2l` filled.
            let waves = wave_counts();
            let local = leaf_v_shapes(
                all_keys,
                near.counts.as_ref(),
                self.tuning.empty_boxes,
                &raised,
                &per_pair,
                pool,
            );
            let shapes = summed_v_shapes(comm, &local);
            let local: Vec<f64> = (0..degrees.len())
                .map(|l| {
                    if raised[l] {
                        per_pair[l].max(levels.raised_price(
                            &near.v_cost_model,
                            self.gradients,
                            (l, shapes[l], waves[l]),
                        ))
                    } else {
                        per_pair[l]
                    }
                })
                .collect();
            chosen_v_shapes = Some(shapes);
            reduced(comm, &local, SystemOperation::min())
        } else {
            per_pair
        };
        (chosen_crossovers, runs_waves, chosen_v_shapes)
    }

    /// Yukawa's V rule by the M2L the operator runs (Helmholtz CH2.1d3c2,
    /// `YukawaVPrice::Chosen`): the operator's choice per level on the first plan's V lists
    /// (its settings, costs and shapes, every one agreed), each level priced as the setting
    /// that runs its M2L prices it (the waves as under PlaneWave, grouped per (parent,
    /// source); Batched's and Rotation's pair per pair), and the plan built again where a level
    /// that holds leaves changed its price or grouping. The operator keeps the first plan's
    /// shapes, so it runs the choice priced; its buffers take the second plan's counts. Every
    /// input is agreed, so every rank builds the second plan or none (constraints 2 and 9).
    /// Elsewhere the first plan with its crossovers and levels with waves.
    pub(super) fn yukawa_chosen<T, C>(
        &self,
        operator: HelmholtzOperator<T, Unbuilt>,
        plan: Plan,
        (tree, (sources, targets), pruned, pool, node): (
            &Tree<'_, C>,
            &LeafPoints,
            usize,
            Option<&ThreadPool>,
            Option<&Node>,
        ),
        (levels, near, predicted): (&Levels, &NearPrices, Option<(Prediction, Vec<usize>)>),
        comm: &C,
    ) -> Result<(HelmholtzOperator<T, Unbuilt>, Plan, Chosen), HelmholtzFmmError>
    where
        T: SimdScalar + Equivalence + Default,
        C: CommunicatorCollectives,
    {
        let mut operator = operator;
        let degrees = &levels.degrees;
        // `Predicted`'s plan is the one plan, priced before it (Helmholtz CH2.1d3c3).
        if let Some((prediction, differs)) = predicted {
            return Ok((
                operator,
                plan,
                Chosen {
                    crossovers: prediction.crossovers,
                    grouped: prediction.runs_waves,
                    planned_m2l: Some(prediction.planned_m2l),
                    replanned: false,
                    v_shapes: prediction.v_shapes,
                    predicted_differs: Some(differs),
                },
            ));
        }
        let chosen_on = levels.yukawa_auto
            && self.tuning.near_v == VNear::CostModel
            && self.tuning.yukawa_v_price == YukawaVPrice::Chosen;
        if !chosen_on {
            return Ok((
                operator,
                plan,
                Chosen {
                    crossovers: near.crossovers.clone(),
                    grouped: levels.waves.clone(),
                    planned_m2l: None,
                    replanned: false,
                    v_shapes: None,
                    predicted_differs: None,
                },
            ));
        }
        let all_keys = tree.octree.all_keys();
        let planned = operator.planned_m2l();
        let (chosen_crossovers, runs_waves, chosen_v_shapes) = self.chosen_prices(
            &planned,
            || operator.planned_wave_counts(),
            (all_keys, pool),
            levels,
            near,
            comm,
        );
        // The levels that hold an occupied leaf on some rank and are not pruned: only a V pair
        // between two leaves with points converts, and a pruned level runs no M2L, so a price
        // changed elsewhere changes no plan.
        let leaves = plan.index().leaves();
        let mut local = vec![0u8; degrees.len()];
        for j in 0..sources.len() {
            let occupied = sources[j] + targets[j] > 0;
            if let Some(slot) = local.get_mut(leaves.level(j)).filter(|_| occupied) {
                *slot = 1;
            }
        }
        let has_leaves = reduced(comm, &local, SystemOperation::max());
        let changed = (pruned..degrees.len()).any(|l| {
            has_leaves[l] != 0
                && (chosen_crossovers[l] != near.crossovers[l] || runs_waves[l] != levels.waves[l])
        });
        let mut replanned = false;
        let plan = if changed {
            // The first plan goes before the second is built (constraint 7); its index has
            // the ghost leaves numbered, so the second takes a fresh index of the octree.
            drop(plan);
            let index = BoxIndex::of_octree(&tree.octree).map_err(FmmError::Plan)?;
            let parent = ParentCache::default();
            let leaf_pairs = |pair: LeafPair| near.leaf_pair(pair);
            let v_pairs = |pair: VPair| {
                v_rule(
                    pair,
                    &chosen_crossovers,
                    &runs_waves,
                    (all_keys, near.counts.as_ref()),
                    &parent,
                )
            };
            let plan = plan_on(
                &tree.octree,
                index,
                near.counts.as_ref(),
                self.tuning.empty_boxes,
                (Some(&leaf_pairs), Some(&v_pairs)),
                (None, pool),
            )?;
            let buffers = PlanBuffers::of(&plan, comm, node);
            operator = operator
                .with_plane_wave_boxes(&buffers.level_boxes)
                .with_rcr_levels(&buffers.rcr_levels)
                .with_diagonal_sources(Some(buffers.diagonal_sources))
                .with_diagonal_node_sources(buffers.diagonal_node_sources)
                .with_first_far_level(buffers.first_far_level);
            replanned = true;
            plan
        } else {
            plan
        };
        Ok((
            operator,
            plan,
            Chosen {
                crossovers: chosen_crossovers,
                grouped: runs_waves,
                planned_m2l: Some(planned),
                replanned,
                v_shapes: chosen_v_shapes,
                predicted_differs: None,
            },
        ))
    }

    /// [`YukawaVPrice::Predicted`]'s prediction before the plan (Helmholtz CH2.1d3c3), on Yukawa under
    /// Auto with `VNear::CostModel` (else `None`, on every rank alike): every computed box's V rows at
    /// `Before`'s rule from the octree's keys and the box counts (`predicted_v_shapes`, one all-reduce:
    /// the first plan's level and diagonal shapes), m*, the dense budget and the levels pruned as
    /// `plan_shapes` gives them (on the index the plan takes), an operator with those shapes and its
    /// choice per level (`planned_m2l`), and the V rule priced by it as `yukawa_chosen` prices its
    /// second plan. Every input is agreed, so every rank predicts alike (constraints 2 and 9).
    pub(super) fn yukawa_predicted<T, C>(
        &self,
        (octree, index, points): (&Octree<'_, C>, &BoxIndex, &LeafPoints),
        (densities, domain): (&Densities, &Domain),
        levels: &Levels,
        near: &NearPrices,
        agreed: &Agreed,
        comm: &C,
    ) -> Result<Option<Prediction>, HelmholtzFmmError>
    where
        T: SimdScalar + Equivalence + Default,
        C: CommunicatorCollectives,
    {
        let on = levels.yukawa_auto
            && self.tuning.near_v == VNear::CostModel
            && self.tuning.yukawa_v_price == YukawaVPrice::Predicted;
        if !on {
            return Ok(None);
        }
        let all_keys = octree.all_keys();
        let pool = agreed.pool.as_deref();
        let nlevels = levels.degrees.len();
        let local = predicted_v_shapes(
            all_keys,
            near.counts.as_ref(),
            self.tuning.empty_boxes,
            (&near.crossovers, &levels.waves),
            comm.rank() == 0,
            pool,
        );
        let width = 3 + CLASS_COUNT;
        let flat: Vec<u64> = local
            .iter()
            .flat_map(|s| {
                [s.boxes, s.pairs, s.v_boxes]
                    .into_iter()
                    .chain(s.class_pairs)
            })
            .collect();
        let summed = reduced(comm, &flat, SystemOperation::sum());
        let shapes = self.tuning.batched_term.then(|| {
            summed
                .chunks_exact(width)
                .map(|c| LevelShape {
                    pairs: c[1],
                    targets: c[0],
                })
                .collect::<Vec<_>>()
        });
        let diagonal_shapes: Vec<DiagonalShape> = summed
            .chunks_exact(width)
            .map(|c| DiagonalShape {
                targets: c[2],
                sources: 0,
                class_pairs: core::array::from_fn(|k| c[3 + k]),
            })
            .collect();
        let (min_columns, dense_budget) = self.columns_and_budget(densities, agreed, comm);
        let pruned =
            self.pruned_levels_of(index, nlevels, (&points.0, &points.1), domain, agreed, comm);
        // The buffers are the plan's and no choice reads them, but a level without V pairs keeps its
        // M2L and builds no waves' tables (Helmholtz CH8.5): its sources counted 0 as the plan would.
        let buffers = PlanBuffers {
            level_boxes: vec![0; nlevels],
            rcr_levels: vec![(0, 0); nlevels],
            diagonal_sources: diagonal_shapes
                .iter()
                .map(|d| usize::from(d.targets > 0))
                .collect(),
            diagonal_node_sources: None,
            first_far_level: 0,
        };
        let probe = self.operator::<T>(
            *densities,
            domain,
            levels,
            agreed,
            PlanShapes {
                shapes: shapes.clone(),
                min_columns,
                dense_budget,
                buffers,
                diagonal_shapes: diagonal_shapes.clone(),
                pruned,
            },
        )?;
        let planned = probe.planned_m2l();
        let (crossovers, runs_waves, v_shapes) = self.chosen_prices(
            &planned,
            || probe.planned_wave_counts(),
            (all_keys, pool),
            levels,
            near,
            comm,
        );
        // The probe's counted quadratures seed the build's later operators (Helmholtz CH4.7b2c).
        levels
            .counted
            .lock()
            .expect("the counted quadratures' lock")
            .extend(probe.counted_quadratures_so_far());
        Ok(Some(Prediction {
            crossovers,
            runs_waves,
            planned_m2l: planned,
            shapes,
            diagonal_shapes,
            v_shapes,
        }))
    }

    /// The f64 range of the RCR tables (Helmholtz CH2.3b; review 2026-11-19, M13), before any
    /// table is built; the tables; the φ step's agreement; and the degrees the operator runs at
    /// (raised on the levels with waves below 10⁻⁶).
    pub(super) fn tables<T, C>(
        &self,
        operator: HelmholtzOperator<T, Unbuilt>,
        nlevels: usize,
        node_tables: NodeTables,
        comm: &C,
    ) -> Result<(HelmholtzOperator<T>, Vec<usize>), HelmholtzFmmError>
    where
        T: SimdScalar + Equivalence + Default,
        C: CommunicatorCollectives,
    {
        // Its inputs (k, the domain, the degrees, the M2L settings and the pruned levels) are
        // agreed, so every rank answers the same; the one all-reduce makes a refusal reach every
        // rank even so.
        let range = operator.check_range();
        let local = u8::from(range.is_err());
        let mut refused = 0u8;
        comm.all_reduce_into(&local, &mut refused, SystemOperation::max());
        match range {
            Err(error) => return Err(error.into()),
            Ok(()) if refused != 0 => return Err(HelmholtzFmmError::OtherRank),
            Ok(()) => {}
        }
        // The matrix families' tables per rank, or one copy per node (Helmholtz CH8.0b): a second
        // split by node, on every rank, collective over the communicator.
        // `node_tables` is step 1's, resolved (never `Auto`).
        let operator = match node_tables {
            NodeTables::PerNode => operator.build_tables_on_node(&Node::split(comm)),
            _ => operator.build_tables(),
        };
        // The φ step's agreement (Helmholtz CH4.6a1; the operator's `phi` module docs): a level
        // whose fingerprints differ over the ranks (or that runs the product on some rank) runs
        // the product on every rank (an all-gather's decision: the levels whose fingerprints are
        // not all equal). Without an FFT feature (`rustfft`, `fftw`; Helmholtz CH4.6b) every level
        // runs the product and there is nothing to agree.
        #[cfg(any(feature = "rustfft", feature = "fftw"))]
        let operator = {
            let local = operator.phi_fingerprints(self.tuning.phi_salt);
            let low = reduced(comm, &local, SystemOperation::min());
            let high = reduced(comm, &local, SystemOperation::max());
            let product: Vec<bool> = low.iter().zip(&high).map(|(a, b)| a != b).collect();
            operator.with_phi_product(product)
        };
        let degrees: Vec<usize> = (0..nlevels).map(|l| operator.degree(l)).collect();
        Ok((operator, degrees))
    }

    /// The V rule after the plan (Helmholtz CH4.3b2b, CH4.3b2d): each raised level that keeps its
    /// waves (`VAfterPlan::RaisedLevels`, the one setting on since CHA.5b) gets the waves' level
    /// cost over its pairs as its crossover where that is higher, from the agreed costs
    /// and V lists alone, so every rank raises the same levels and builds the second plan or
    /// none (constraints 2 and 9). A level whose first plan holds no V pair between two leaves
    /// (over every rank) has nothing more to convert and keeps its crossover, so that no second
    /// plan is built for nothing.
    ///
    /// With [`GlobalAssignment::Assigned`](super::GlobalAssignment::Assigned) on several ranks
    /// (Helmholtz CH8.6b) the plan the evaluator runs gets the assigned `Global` locals (the plan
    /// in hand, rebuilt only where a box is left to another rank, CH8.7; or the second plan is
    /// built so), weighed by the cost model's agreed constants
    /// ([`agreed_level_costs`](Self::agreed_level_costs), `global_weight`), and the same near rules
    /// as the plan it replaces: every choice made from the earlier plans is
    /// [`Shared`](super::GlobalAssignment::Shared)'s, and the rule only empties rows, so every buffer
    /// sized from them holds.
    pub(super) fn replan_after<T, S, C>(
        &self,
        operator: &HelmholtzOperator<T, S>,
        (plan, chosen): (Plan, &Chosen),
        (tree, agreed): (&Tree<'_, C>, &Agreed),
        levels: &Levels,
        near: &NearPrices,
        comm: &C,
    ) -> Result<After, HelmholtzFmmError>
    where
        T: SimdScalar + Equivalence + Default,
        S: TableState,
        C: CommunicatorCollectives,
    {
        let (crossovers, grouped) = (&chosen.crossovers, &chosen.grouped);
        let (counts, all_keys) = (near.counts.as_ref(), tree.octree.all_keys());
        let on =
            self.tuning.near_v == VNear::CostModel && self.tuning.v_after_plan != VAfterPlan::Off;
        let v_leaf_pairs: Vec<u64> = if on {
            let index = plan.index();
            let leaf = |l: usize, i: usize| {
                matches!(index.kind(l, i), KeyType::LocalLeaf | KeyType::GhostLeaf(_))
            };
            let local: Vec<u64> = (0..plan.nlevels())
                .map(|l| {
                    let v = plan.level(l).v();
                    (0..v.nrows())
                        .filter(|&t| plan.computes(l, t) && leaf(l, t))
                        .map(|t| {
                            let sources = v.row(t).0;
                            sources.iter().filter(|&&s| leaf(l, s as usize)).count() as u64
                        })
                        .sum()
                })
                .collect();
            reduced(comm, &local, SystemOperation::sum())
        } else {
            Vec::new()
        };
        // The degrees and M2L each level will run, before the tables (Helmholtz CH4.7a: this step
        // runs before them, so that no table is built for a level whose V pairs it converts).
        let (planned_degrees, planned_m2l) = if on && v_leaf_pairs.iter().any(|&n| n > 0) {
            operator.planned_levels()
        } else {
            (Vec::new(), Vec::new())
        };
        let after: Option<Vec<f64>> = on.then(|| {
            let shapes = operator.diagonal_shapes();
            (0..crossovers.len())
                .map(|l| {
                    if v_leaf_pairs.get(l).is_none_or(|&n| n == 0) {
                        return crossovers[l];
                    }
                    // The raised levels that keep their waves (`VAfterPlan::RaisedLevels`, the
                    // one setting on).
                    let keeps = levels.waves[l]
                        && planned_m2l[l] == HelmholtzM2l::PlaneWave
                        && near.raised_waves[l];
                    let shape = shapes.and_then(|s| s.get(l)).copied();
                    match (keeps, shape) {
                        (true, Some(shape)) => crossovers[l].max(v_after_plan_crossover(
                            &near.v_cost_model,
                            &levels.costs,
                            planned_degrees[l],
                            &shape,
                            self.gradients,
                        )),
                        _ => crossovers[l],
                    }
                })
                .collect()
        });
        // Agreed over the ranks (the smallest), as the planned crossovers: the P2P's constant
        // is the rank's ISA's.
        let after = after.map(|local| reduced(comm, &local, SystemOperation::min()));
        let raised: Vec<bool> = match &after {
            Some(after) => after
                .iter()
                .zip(crossovers)
                .map(|(after, planned)| after > planned)
                .collect(),
            None => vec![false; crossovers.len()],
        };
        let replanned = raised.contains(&true);
        // The V rule the plan was built on (the first plan's, or `YukawaVPrice::Chosen`'s).
        let final_parent = ParentCache::default();
        let v_final =
            |pair: VPair| v_rule(pair, crossovers, grouped, (all_keys, counts), &final_parent);
        let after_levels = after.as_deref().unwrap_or(crossovers);
        let runs_waves: Vec<bool> = (0..crossovers.len())
            .map(|l| planned_m2l.get(l) == Some(&HelmholtzM2l::PlaneWave))
            .collect();
        // A raised level converts the first plan's pairs and those its new crossover adds:
        // per (parent, source) where the level keeps its waves, per pair elsewhere. So the V
        // lists lie within the first plan's (every buffer sized from it holds), and every
        // plan stays exact under the M2L the level runs.
        let v_pairs_after = |pair: VPair| {
            let level = morton::level(pair.target);
            if !raised[level] {
                v_final(pair)
            } else if runs_waves[level] {
                counts.is_some_and(|counts| {
                    v_group(pair, after_levels[level], (all_keys, counts), &near.parent)
                })
            } else {
                v_final(pair) || ((pair.sources * pair.targets) as f64) < after_levels[level]
            }
        };
        // The assigned `Global` locals (Helmholtz CH8.6b): the setting is agreed in step 2, the
        // constants by one all-reduce, so every rank weighs every box alike.
        let assign =
            self.tuning.global_assignment == super::GlobalAssignment::Assigned && comm.size() > 1;
        // The levels the final plan will leave with no V pair on any rank (Helmholtz CH4.7b1a): on
        // a raised level the first plan's V pairs that the second plan's rule keeps, on every other
        // level the first plan's V pairs (its plan's rule is the first's), summed over the ranks
        // (one all-reduce, on every rank under the rule). Their boxes have no V entry, so no weight
        // reads their M2L constants: those count no waves, and no quadrature is built for them.
        // Held to the second plan's own count below on the raised levels.
        let predicted_free: Option<Vec<bool>> = assign.then(|| {
            let index = plan.index();
            let leaf = |l: usize, i: usize| {
                matches!(index.kind(l, i), KeyType::LocalLeaf | KeyType::GhostLeaf(_))
            };
            let kept = |l: usize, t: usize, s: usize| {
                if !matches!(index.kind(l, t), KeyType::LocalLeaf) || !leaf(l, s) {
                    return true;
                }
                let (target, source) = (index.key(l, t), index.key(l, s));
                let pair = counts.and_then(|counts| {
                    Some(VPair {
                        target,
                        source,
                        sources: counts.sources(source)?,
                        targets: counts.targets(target)?,
                    })
                });
                pair.is_none_or(|pair| !v_pairs_after(pair))
            };
            let local: Vec<u64> = (0..plan.nlevels())
                .map(|l| {
                    let raised = replanned && raised.get(l) == Some(&true);
                    let v = plan.level(l).v();
                    (0..v.nrows())
                        .filter(|&t| plan.computes(l, t))
                        .map(|t| {
                            let sources = v.row(t).0;
                            if raised {
                                sources.iter().filter(|&&s| kept(l, t, s as usize)).count() as u64
                            } else {
                                sources.len() as u64
                            }
                        })
                        .sum()
                })
                .collect();
            let pairs = reduced(comm, &local, SystemOperation::sum());
            pairs.iter().map(|&n| n == 0).collect()
        });
        // The test hook `m2l_tables_everywhere` counts every level (the trusted path).
        let costs = assign.then(|| {
            let uncounted = match &predicted_free {
                Some(free) if !self.tuning.m2l_tables_everywhere => &free[..],
                _ => &[],
            };
            self.agreed_level_costs(operator, agreed.machine, uncounted, comm)
        });
        let leaf_points = agreed.max_points_per_leaf;
        let weight = |global: GlobalBox| {
            let costs = costs
                .as_ref()
                .expect("the weights are read only under the rule");
            global_weight(
                &costs[global.level],
                (global.l2l, global.v_entries, global.x_entries),
                leaf_points,
            )
        };
        let rule = GlobalLocals::new(&weight);
        let global = assign.then_some(&rule);
        let plan = if replanned {
            // The first plan goes before the second is built (constraint 7). Its index has the
            // ghost leaves numbered, so the second plan takes a fresh index of the octree.
            drop(plan);
            let index = BoxIndex::of_octree(&tree.octree).map_err(FmmError::Plan)?;
            let leaf_pairs = |pair: LeafPair| near.leaf_pair(pair);
            let rules: NearPredicates<'_> = (Some(&leaf_pairs), Some(&v_pairs_after));
            plan_on(
                &tree.octree,
                index,
                counts,
                self.tuning.empty_boxes,
                rules,
                (global, agreed.pool.as_deref()),
            )?
        } else if assign {
            // Without a raised level the rule goes on the plan in hand (Helmholtz CH8.7), with
            // its near rules: `first_plan`'s (or `YukawaVPrice::Chosen`'s second plan's, which
            // `v_final` is), whose V rule `v_final` gives on every unpruned level holding an
            // occupied leaf, the levels where a V pair between leaves can convert (as
            // `yukawa_chosen`'s `changed` and the second plan above rely on). The plan is built
            // once more only where the assignment leaves a box to another rank; its index has
            // the ghost leaves numbered, so that build takes a fresh index of the octree.
            let index = BoxIndex::of_octree(&tree.octree).map_err(FmmError::Plan)?;
            let leaf_pairs = |pair: LeafPair| near.leaf_pair(pair);
            let near_on = self.tuning.near_v != VNear::Off || self.tuning.near_wx != WxNear::Off;
            let rules: NearPredicates<'_> = (
                near_on.then_some(&leaf_pairs as &(dyn Fn(LeafPair) -> bool + Sync)),
                (self.tuning.near_v != VNear::Off)
                    .then_some(&v_final as &(dyn Fn(VPair) -> bool + Sync)),
            );
            assign_on(
                plan,
                (&tree.octree, index),
                counts,
                self.tuning.empty_boxes,
                rules,
                (global, agreed.pool.as_deref()),
            )?
        } else {
            plan
        };
        // The levels the second plan leaves with no V pair on any rank, where the first had some
        // (Helmholtz CH4.7a): they take no M2L tables. One all-reduce, on every rank where the plan
        // was built again (agreed).
        let v_free = replanned.then(|| {
            let local: Vec<u64> = (0..plan.nlevels())
                .map(|l| {
                    let v = plan.level(l).v();
                    (0..v.nrows())
                        .filter(|&t| plan.computes(l, t))
                        .map(|t| v.row(t).0.len() as u64)
                        .sum()
                })
                .collect();
            let pairs = reduced(comm, &local, SystemOperation::sum());
            (0..pairs.len())
                .map(|l| raised.get(l) == Some(&true) && pairs[l] == 0)
                .collect::<Vec<bool>>()
        });
        // The prediction the weights read, held to the second plan (agreed values, so it fails on
        // every rank or on none): its V lists lie within the first plan's.
        if let (Some(predicted), Some(free)) = (&predicted_free, &v_free) {
            let predicted: Vec<bool> = (0..free.len())
                .map(|l| raised.get(l) == Some(&true) && predicted[l])
                .collect();
            debug_assert_eq!(
                &predicted, free,
                "the raised levels predicted without V pairs against the second plan's"
            );
        }
        Ok(After {
            plan,
            after,
            replanned,
            v_free,
            planned: (planned_degrees, planned_m2l),
        })
    }
}

#[cfg(any(test, feature = "gpu"))]
/// CONVENTIONS §3.12. The scalar conversion of `points_to_morton` on consecutive triples.
/// Indexed collection keeps the source/target boundary and input order.
fn pooled_keys(coordinates: &[f64], domain: &Domain, pool: &ThreadPool) -> Vec<MortonKey> {
    let bounds = domain.physical_box();
    pool.install(|| {
        coordinates
            .as_chunks::<3>()
            .0
            .par_iter()
            .with_min_len(pipeline::LOAD_GRAIN)
            .map(|&point| {
                morton::from_physical_point(
                    point,
                    &bounds,
                    tetraleaf_octree::constants::DEEPEST_LEVEL as usize,
                )
            })
            .collect()
    })
}

#[test]
fn pooled_point_order() {
    use rlst::SliceArray;
    use tetraleaf_octree::{PhysicalBox, points_to_morton};
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(3)
        .build()
        .unwrap();
    let domain = Domain::new(&PhysicalBox::new([-1., -1., -1., 1., 1., 1.])).unwrap();
    for n in [0, 1, 4 * pipeline::LOAD_GRAIN + 1] {
        let coords: Vec<_> = (0..n)
            .flat_map(|i| [i as f64 / n as f64, -0.0, (i % 7) as f64 / 8.])
            .collect();
        let points = SliceArray::from_shape(&coords, [3, n]);
        assert_eq!(
            pooled_keys(&coords, &domain, &pool),
            points_to_morton(
                &points,
                tetraleaf_octree::constants::DEEPEST_LEVEL as usize,
                &domain.physical_box()
            )
        );
    }
}
