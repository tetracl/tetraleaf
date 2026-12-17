//! The final pass (Helmholtz CH0.8b, docs/helmholtz/tasks/CH0.8b.md): the census of the
//! library as built. Each case is built by `HelmholtzFmmBuilder` under its defaults and never
//! evaluated ("No FMM is run": no charges, no evaluation; the build's tables and stores are
//! made, which is what the memory columns count). Every column is read from the built
//! `HelmholtzFmm` and its operator, the library's own record of its choices: the degrees (the
//! calibrated rule, `DegreeRule::CALIBRATED`, and the raised degrees of the levels with waves
//! below 10⁻⁶), the regimes, the M2L per level and the diagonal form's classes (S6's constants),
//! the work counts per level and kind (`level_counts`), the stores (`level_memory`), the
//! signatures, the waves buffer and the tables' bytes, and the cost model's constants of the
//! machine class (`level_costs`). The first pass's counting ([`Census::of_plan`]) runs on the
//! library's plan for what the library does not count: the V pairs by distance and reflection
//! class, the U, W and X entries over occupied boxes.
//!
//! Two work measures, never mixed: §7's complex multiply-adds (the first pass's conventions,
//! [`crate::model`]), with the M2L of every level priced as RCR at the library's degree
//! ([`LevelRecord::m2l_as_rcr`]) and the high-frequency levels also as run (conversions,
//! diagonal pairs, RCR on the other classes; [`LevelRecord::m2l_hybrid`]); and the cost model's
//! modelled nanoseconds per level and kind ([`LevelRecord::modelled_ns`]), a model of the
//! machine class's times, not a measurement.

use std::collections::BTreeSet;

use mpi::traits::{CommunicatorCollectives, Equivalence};
use tetraleaf_exec::cost::LevelCounts;
use tetraleaf_exec::fmm::OperatorKind;
use tetraleaf_exec::helmholtz::rules::helmholtz_costs;
use tetraleaf_exec::helmholtz::{
    Degrees, HelmholtzFmm, HelmholtzFmmBuilder, HelmholtzFmmError, LevelM2l, LevelMemory, Regime,
    VNear, Wavenumber, WxNear,
};
use tetraleaf_exec::operator::{Isa, P2pChoice};
use tetraleaf_octree::{MortonKey, PhysicalBox, morton};
use tetraleaf_plan::interaction_manager::V_LIST_DIRECTIONS;
use tetraleaf_plan::plan::Plan;
use tetraleaf_ref::helmholtz::diagonal::classes as diagonal_classes;

use crate::census::{Census, LevelCensus, reflection_representative};
use crate::model::{TOP_MAX_BOXES, conversion_cost, degree as formula_degree, rcr_cost};
use crate::tree::DEEPEST;

/// Bytes of an f64, the unit of the library's value counts (a complex value is two).
const F64: usize = 8;

/// What a case names beyond the workload's points, kD and ε. [`Default`] is the library's
/// defaults: nothing named.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Settings {
    /// The maximum leaf width c_leaf in wavelengths (default `DEFAULT_C_LEAF`, 4).
    pub c_leaf: Option<f64>,
    /// The points per leaf (default `default_max_points_per_leaf(ε, isa)`).
    pub max_points_per_leaf: Option<usize>,
    /// The ISA of the P2P kernel, and with it the machine class every default that reads `Isa`
    /// takes (default `Isa::detect`).
    pub isa: Option<Isa>,
    /// The domain (default the points' bounding box).
    pub domain: Option<[f64; 6]>,
    /// Both near rules off (the first pass's lists: every V, W and X pair kept).
    pub near_rules_off: bool,
    /// The waves buffer's bytes per node (default `DEFAULT_PLANE_WAVE_NODE_BUDGET`);
    /// `usize::MAX` holds every box of a level.
    pub plane_wave_budget: Option<usize>,
    /// The build's threads (the counts do not depend on them).
    pub threads: usize,
}

impl Settings {
    /// The builder of these settings at `k` and ε.
    pub fn builder(&self, k: f64, epsilon: f64) -> HelmholtzFmmBuilder {
        let k = Wavenumber::new(k, 0.0).expect("a real wavenumber");
        let mut builder =
            HelmholtzFmmBuilder::new(k, Degrees::Tolerance(epsilon)).threads(self.threads.max(1));
        if let Some(c) = self.c_leaf {
            builder = builder.tune(|t| t.c_leaf(c));
        }
        if let Some(n) = self.max_points_per_leaf {
            builder = builder.max_points_per_leaf(n);
        }
        if let Some(isa) = self.isa {
            builder = builder.p2p_kernel(P2pChoice::Isa(isa));
        }
        if let Some(domain) = self.domain {
            builder = builder.domain(PhysicalBox::new(domain));
        }
        if self.near_rules_off {
            builder = builder.tune(|t| t.near_v(VNear::Off).near_wx(WxNear::Off));
        }
        if let Some(bytes) = self.plane_wave_budget {
            builder = builder.tune(|t| t.plane_wave_budget(bytes));
        }
        builder
    }
}

/// One level of a built FMM.
#[derive(Clone, Debug, PartialEq)]
pub struct LevelRecord {
    /// The level.
    pub level: usize,
    /// The box width in wavelengths, w_l k / 2π.
    pub width_lambda: f64,
    /// k a_l, a_l the circumradius √3 w_l / 2.
    pub ka: f64,
    /// The degree of the formula of proposal §3.5 at k a_l and ε (the first pass's p).
    pub formula_degree: usize,
    /// The degree the level runs at (`HelmholtzFmm::degrees`: the calibrated rule, raised on a
    /// level with waves below 10⁻⁶).
    pub degree: usize,
    /// The calibrated rule's degree at k a_l and ε (`DegreeRule::CALIBRATED`), before a raise.
    pub calibrated_degree: usize,
    /// The degree of the translations to and from the parent level.
    pub translation: usize,
    /// The regime (proposal §3.6).
    pub regime: Regime,
    /// The M2L the level runs (`HelmholtzOperator::level_work`).
    pub m2l: LevelM2l,
    /// The reflection classes (indices into `tetraleaf_ref::helmholtz::diagonal::classes()`)
    /// that take the diagonal form, empty elsewhere.
    pub diagonal_classes: Vec<usize>,
    /// The first pass's counts of the library's plan (occupied boxes).
    pub census: LevelCensus,
    /// The library's work counts (`HelmholtzReport::level_counts`; the plan's rows, empty boxes
    /// and converted near pairs as the plan holds them).
    pub counts: LevelCounts,
    /// The stores (`HelmholtzReport::level_memory`), in values of f64.
    pub memory: LevelMemory,
    /// N_φ of a level with the diagonal form (from a signature's values, 2 (2p + 1) N_φ).
    pub n_phi: Option<usize>,
    /// Occupied boxes that are the source of a V pair in a diagonal class (each converted
    /// S → F once).
    pub signature_sources: u64,
    /// Occupied boxes that are the target of a V pair in a diagonal class (each converted
    /// F → R once).
    pub signature_targets: u64,
    /// V pairs between occupied boxes in a diagonal class.
    pub diagonal_pairs: u64,
    /// The RCR tables' bytes of the level (`table_build`).
    pub rcr_table_bytes: usize,
    /// The diagonal form's tables' bytes (transfer functions and conversions).
    pub diagonal_table_bytes: usize,
    /// The M2L family's matrices' bytes (Dense, Classes, Batched).
    pub matrix_table_bytes: usize,
    /// The exponential M2L's tables' bytes.
    pub plane_wave_table_bytes: usize,
    /// The cost model's modelled nanoseconds per kind, in `OperatorKind::ALL` order (M2L with
    /// its per-box and per-call parts).
    pub modelled_ns: [f64; 8],
}

impl LevelRecord {
    /// The bytes of one box's source signature on a level with the form.
    pub fn signature_box_bytes(&self) -> Option<usize> {
        self.memory.signature_values.map(|v| v * F64)
    }

    /// The signature scratch of a level call, sources and targets (each converted box's
    /// signature held once), in bytes; 0 without the form.
    pub fn signature_bytes(&self) -> f64 {
        self.signature_box_bytes().map_or(0.0, |b| {
            b as f64 * (self.signature_sources + self.signature_targets) as f64
        })
    }

    /// The multipole store's bytes.
    pub fn multipole_bytes(&self) -> f64 {
        (self.memory.multipoles * F64) as f64
    }

    /// The local store's bytes.
    pub fn local_bytes(&self) -> f64 {
        (self.memory.locals * F64) as f64
    }

    /// The tables' bytes, every family.
    pub fn table_bytes(&self) -> f64 {
        (self.rcr_table_bytes
            + self.diagonal_table_bytes
            + self.matrix_table_bytes
            + self.plane_wave_table_bytes) as f64
    }

    /// V pairs between occupied boxes.
    pub fn v_pairs(&self) -> u64 {
        self.census.v_pairs()
    }

    /// The M2L priced as RCR on every occupied V pair at the level's degree, 2P³ each (§7's
    /// convention; the first pass's L levels). A count, not the M2L the level runs.
    pub fn m2l_as_rcr(&self) -> f64 {
        self.v_pairs() as f64 * rcr_cost(self.degree, self.degree)
    }

    /// The M2L of a level with the diagonal form as it runs (§7's convention): the conversions
    /// S → F and F → R, (2P − 1) N_φ per diagonal pair and 2P³ per pair of another class;
    /// `None` without the form.
    pub fn m2l_hybrid(&self) -> Option<f64> {
        let n_phi = self.n_phi?;
        let p = self.degree;
        let conversions =
            (self.signature_sources + self.signature_targets) as f64 * conversion_cost(p, n_phi);
        let diagonal = self.diagonal_pairs as f64 * ((2 * p + 1) * n_phi) as f64;
        let rcr = (self.v_pairs() - self.diagonal_pairs) as f64 * rcr_cost(p, p);
        Some(conversions + diagonal + rcr)
    }

    /// The modelled nanoseconds of the level, every kind.
    pub fn modelled_total_ns(&self) -> f64 {
        self.modelled_ns.iter().sum()
    }

    /// The share of the level's occupied V pairs on RCR (a level with the form), in [0, 1].
    pub fn rcr_share(&self) -> Option<f64> {
        self.n_phi?;
        let v = self.v_pairs();
        Some(if v == 0 {
            0.0
        } else {
            (v - self.diagonal_pairs) as f64 / v as f64
        })
    }
}

/// The census of one build.
#[derive(Clone, Debug, PartialEq)]
pub struct LibraryCensus {
    /// k (the domain's side is about 1, so k is about kD; [`Self::kd`] is k times the side).
    pub k: f64,
    /// The tolerance.
    pub epsilon: f64,
    /// The settings named.
    pub settings: Settings,
    /// The points.
    pub npoints: u64,
    /// The domain's side.
    pub side: f64,
    /// The ISA the build's defaults read.
    pub isa: Isa,
    /// c_leaf as built.
    pub c_leaf: f64,
    /// The points per leaf as built.
    pub max_points_per_leaf: usize,
    /// The largest leaf's points.
    pub max_leaf_points: usize,
    /// Per level.
    pub levels: Vec<LevelRecord>,
    /// The waves buffer's bytes as sized (one rank per node: the whole budget).
    pub waves_buffer_bytes: usize,
    /// The table store's bytes, if the build used one.
    pub table_store_bytes: Option<usize>,
}

impl LibraryCensus {
    /// kD, k times the domain's side.
    pub fn kd(&self) -> f64 {
        self.k * self.side
    }

    /// The levels that hold an occupied leaf.
    pub fn leaf_levels(&self) -> Vec<usize> {
        self.levels
            .iter()
            .filter(|l| l.census.occupied_leaves > 0)
            .map(|l| l.level)
            .collect()
    }

    /// The levels in the high-frequency regime.
    pub fn high_levels(&self) -> Vec<usize> {
        self.levels
            .iter()
            .filter(|l| l.regime == Regime::High)
            .map(|l| l.level)
            .collect()
    }

    /// The leaf levels in the high-frequency regime.
    pub fn high_leaf_levels(&self) -> Vec<usize> {
        let high: BTreeSet<usize> = self.high_levels().into_iter().collect();
        self.leaf_levels()
            .into_iter()
            .filter(|l| high.contains(l))
            .collect()
    }

    /// The replicated top per rank by the first pass's rule (Phase 5S's cap of
    /// [`TOP_MAX_BOXES`] boxes): the multipoles of levels 2 to the deepest level whose occupied
    /// boxes from level 2 down stay within the cap, in bytes, with that level.
    pub fn top_per_rank(&self) -> (f64, usize) {
        let (mut boxes, mut bytes, mut deepest) = (0u64, 0.0, 1);
        for l in self.levels.iter().skip(2) {
            boxes += l.census.occupied;
            if boxes > TOP_MAX_BOXES {
                break;
            }
            let per_box = l.memory.multipole_size * F64;
            bytes += (l.census.occupied as usize * per_box) as f64;
            deepest = l.level;
        }
        (bytes, deepest)
    }

    /// Σ over the levels of `f`.
    pub fn sum(&self, f: impl Fn(&LevelRecord) -> f64) -> f64 {
        self.levels.iter().map(f).sum()
    }

    /// The largest signature scratch of one level, in bytes, with its level.
    pub fn max_signature(&self) -> (f64, Option<usize>) {
        self.levels
            .iter()
            .filter(|l| l.n_phi.is_some())
            .map(|l| (l.signature_bytes(), Some(l.level)))
            .fold((0.0, None), |a, b| if b.0 > a.0 { b } else { a })
    }
}

/// The level-16 key of every point in `domain`, as the library's octree computes it.
pub fn domain_keys(points: &[[f64; 3]], domain: &PhysicalBox) -> Vec<MortonKey> {
    points
        .iter()
        .map(|&p| morton::from_physical_point(p, domain, DEEPEST))
        .collect()
}

/// For each level with diagonal classes, the occupied boxes that are a source (target) of a
/// V pair in one of them and those pairs: `(sources, targets, pairs)`.
pub fn signature_boxes(
    plan: &Plan,
    keys: &[MortonKey],
    level: usize,
    diagonal: &[usize],
) -> (u64, u64, u64) {
    if diagonal.is_empty() {
        return (0, 0, 0);
    }
    let index = plan.index();
    // Occupancy of the level's boxes from the points' keys.
    let mut occupied = vec![false; index.len(level)];
    for &key in keys {
        let Some(ancestor) = morton::ancestor_at_level(key, level) else {
            continue;
        };
        if let Some((_, i)) = index.find(ancestor) {
            occupied[i as usize] = true;
        }
    }
    let classes = diagonal_classes();
    let in_form: Vec<bool> = V_LIST_DIRECTIONS
        .iter()
        .map(|&d| {
            let rep = reflection_representative(d);
            let rep = [rep[0] as i32, rep[1] as i32, rep[2] as i32];
            let class = classes
                .iter()
                .position(|c| c.representative == rep)
                .expect("every offset in a class");
            diagonal.contains(&class)
        })
        .collect();
    let v = plan.level(level).v();
    let mut is_source = vec![false; occupied.len()];
    let (mut targets, mut pairs) = (0u64, 0u64);
    for t in 0..v.nrows() {
        if !occupied[t] {
            continue;
        }
        let (sources, groups) = v.row(t);
        let mut any = false;
        for (&s, &g) in sources.iter().zip(groups) {
            if occupied[s as usize] && in_form[g as usize] {
                is_source[s as usize] = true;
                pairs += 1;
                any = true;
            }
        }
        targets += u64::from(any);
    }
    let sources = is_source.iter().filter(|&&b| b).count() as u64;
    (sources, targets, pairs)
}

/// The census of a built FMM.
pub fn census_of<C>(
    fmm: &HelmholtzFmm<'_, f64, C>,
    points: &[[f64; 3]],
    k: f64,
    epsilon: f64,
    settings: Settings,
) -> LibraryCensus
where
    C: CommunicatorCollectives,
{
    let domain = fmm.domain();
    let side = domain.side();
    let keys = domain_keys(points, &domain.physical_box());
    let plan = fmm.plan();
    let census = Census::of_plan(plan, &keys);
    let operator = fmm.report().operator();
    let work = operator.level_work(false);
    let counts = fmm.report().level_counts();
    let memory = fmm.report().level_memory();
    let regimes = fmm.report().regimes();
    let degrees = fmm.degrees();
    let isa = match fmm.report().p2p_kernel() {
        P2pChoice::Isa(isa) => isa,
        _ => Isa::Scalar,
    };
    let costs = helmholtz_costs(isa);
    let level_costs = fmm.report().level_costs(&costs);
    let bytes_of = |build: &tetraleaf_tables::helmholtz::store::TableBuild, l: usize| {
        build.levels.get(l).map_or(0, |b| b.bytes)
    };
    let levels = (0..plan.nlevels())
        .map(|l| {
            let width = side * 0.5f64.powi(l as i32);
            let ka = k * 3f64.sqrt() / 2.0 * width;
            let classes = operator.diagonal_classes(l).unwrap_or_default();
            let (signature_sources, signature_targets, diagonal_pairs) =
                signature_boxes(plan, &keys, l, &classes);
            let n_phi = memory[l]
                .signature_values
                .map(|v| v / (2 * (2 * degrees[l] + 1)));
            let mut modelled_ns = [0.0; 8];
            for kind in OperatorKind::ALL {
                modelled_ns[kind as usize] =
                    level_costs[l].alpha[kind as usize] * counts[l].kinds.get(kind) as f64;
            }
            modelled_ns[OperatorKind::M2l as usize] += level_costs[l].m2l_boxes(counts[l].v_boxes);
            LevelRecord {
                level: l,
                width_lambda: width * k / std::f64::consts::TAU,
                ka,
                formula_degree: if l >= 2 {
                    formula_degree(ka, epsilon)
                } else {
                    0
                },
                degree: degrees[l],
                calibrated_degree: if l >= 2 {
                    tetraleaf_exec::helmholtz::DegreeRule::CALIBRATED.degree(ka, epsilon)
                } else {
                    0
                },
                translation: work[l].translation,
                regime: regimes[l],
                m2l: work[l].m2l,
                diagonal_classes: classes,
                census: census.levels[l].clone(),
                counts: counts[l],
                memory: memory[l],
                n_phi,
                signature_sources,
                signature_targets,
                diagonal_pairs,
                rcr_table_bytes: bytes_of(fmm.report().table_build(), l),
                diagonal_table_bytes: bytes_of(fmm.report().diagonal_table_build(), l),
                matrix_table_bytes: bytes_of(fmm.report().matrix_table_build(), l),
                plane_wave_table_bytes: bytes_of(fmm.report().plane_wave_table_build(), l),
                modelled_ns,
            }
        })
        .collect();
    LibraryCensus {
        k,
        epsilon,
        settings,
        npoints: points.len() as u64,
        side,
        isa,
        c_leaf: fmm.report().c_leaf(),
        max_points_per_leaf: fmm.report().max_points_per_leaf(),
        max_leaf_points: fmm.report().max_leaf_points(),
        levels,
        waves_buffer_bytes: operator.plane_wave_buffer_bytes(),
        table_store_bytes: fmm.report().table_store_bytes(),
    }
}

/// Builds the FMM of `points` at k and ε under `settings` on `comm` (one rank) and takes its
/// census; never evaluates it.
///
/// # Errors
///
/// The build's error (the f64 range of the RCR tables, CH2.3b, is the one expected).
pub fn census<C>(
    points: &[[f64; 3]],
    k: f64,
    epsilon: f64,
    settings: Settings,
    comm: &C,
) -> Result<LibraryCensus, HelmholtzFmmError>
where
    C: CommunicatorCollectives,
    f64: Equivalence,
{
    let fmm = build(points, k, epsilon, settings, comm)?;
    Ok(census_of(&fmm, points, k, epsilon, settings))
}

/// The built FMM of `points` (sources and targets) at k and ε under `settings`.
///
/// # Errors
///
/// The build's error.
pub fn build<'o, C>(
    points: &[[f64; 3]],
    k: f64,
    epsilon: f64,
    settings: Settings,
    comm: &'o C,
) -> Result<HelmholtzFmm<'o, f64, C>, HelmholtzFmmError>
where
    C: CommunicatorCollectives,
{
    settings.builder(k, epsilon).build(points, points, comm)
}
