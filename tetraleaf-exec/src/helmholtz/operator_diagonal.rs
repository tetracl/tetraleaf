//! The diagonal M2L of the high-frequency levels (Helmholtz CH4.2b1; proposal §3.6, §5.4), a
//! private part of the [`operator`](super) module ([module documentation](super#m2l)).
//!
//! # The rule
//!
//! Under [`HelmholtzDiagonal::Rule`] or [`HelmholtzDiagonal::Tolerance`] each level whose M2L
//! is RCR's under the operator's M2L setting (no waves, no Dense, Classes or Batched tables)
//! takes the offset classes c with E(l, c) ≤ θ ε (`tetraleaf_tables::helmholtz::diagonal::
//! class_bounds` at the level's degree and wavenumber, θ = `tetraleaf_ref`'s `THETA` = 1/2) to the
//! diagonal form, by [`diagonal_rule_classes`]: S6's constants of the setting's build of the
//! transfer functions in f64 ([`TransferBuild::Direct`]'s C_T = 0.15, `Interpolated`'s 0.23,
//! the default [`DEFAULT_DIAGONAL_BUILD`]; Helmholtz CH4.2c2), or of f32 at ε ≥ [`DIAGONAL_F32_MIN_TOLERANCE`] only (decision D3) by
//! either build. The bound's damping factor is the setting's in f64 ([`DEFAULT_DIAGONAL_DAMPING`], S6's;
//! `DampingFactor::RADII` the factor of Helmholtz CH5.1c1 and CH5.1c2), S6's in f32. Every other class
//! stays on RCR. A level holds
//! the transfer functions of its classes (`DiagonalM2l::build` of the setting's build, one
//! part per (class, ring) on the pool)
//! and its conversions (`Conversions`) only where some class passes and its scratch fits the
//! budget: the conversions, one thread's scratch, the signatures of the level's distinct V sources
//! for every charge vector and a chunk of accumulators (`scratch_shape`), the sources counted as
//! the largest count over the ranks ([`with_diagonal_sources`]), so that every rank takes the same
//! levels (constraints 2, 7 and 9). A function of k, the level's width, its degree, ε and T,
//! and of the agreed count. With the conversions one copy per node (`NodeTables::PerNode`,
//! Helmholtz CH8.0c1; `with_diagonal_tables_budget`) they count once per node, against the node's
//! budget, and the rest of the scratch against the rank's ([`DiagonalSettings::fits`]); the
//! choice ([`choose`]) is then built on the node's leader alone (`node_tables`). With the source
//! signatures once per node too (Helmholtz CH8.0c2a; `with_diagonal_node_sources`) the node's union of
//! the level's sources counts with the conversions against the node's budget, and the rank's part
//! holds the threads' scratch and the floor of accumulators alone.
//!
//! # The level call
//!
//! On a level with transfer functions:
//!
//! 1. each distinct source of a diagonal pair takes a slot, in ascending box index, and S → F
//!    writes the signature of every (slot, vector) into the level's [`Signatures`] (index
//!    slot · m + v), blocks of `BLOCK_BOXES` signatures split over the pool, each block's
//!    multipoles gathered into the thread's scratch (a real multipole widened to two planes,
//!    its imaginary plane zero);
//! 2. the targets in chunks of consecutive rows split over the pool: in each chunk every
//!    accumulator (target, vector) is zeroed and receives its target's diagonal pairs in row
//!    order (`DiagonalM2l::pair`); F → R adds each accumulator of a target with a diagonal pair
//!    into its local; then each target adds its RCR pairs in row order (`HelmholtzTables::m2l`,
//!    Rotation's body).
//!
//! With the source signatures once per node (Helmholtz CH8.0c2a, module `node_signatures`), step 1
//! forms this rank's share of the node's sources into its segment of the node's buffer, inside the
//! buffer's collective write (every rank of the node, at every level call of the level), and step 2
//! reads each pair's signature at its owner's segment; step 2 is the same code (`targets_pass`) with
//! either store.
//!
//! A signature depends on its multipole alone and a local on its own row alone (its
//! accumulator's chain is its diagonal pairs in row order, F → R gives each box its own bits
//! in any batch, then its RCR pairs in row order), so the output is the same bits at every
//! thread count, every chunk width and on P ranks the one-rank output (proposal §2,
//! constraint 2; §5.4, step 3). The accumulators are each thread's, a chunk of targets × m
//! signatures in the [`Signatures`] layout; one allocation per store holds every level's layout
//! (`Signatures::relayout`). The operator's store is sized from the source counts
//! ([`with_diagonal_sources`]); without them, and for the slots of a level's boxes, the first
//! level call of the largest level grows the buffer once.
//!
//! The levels depend on the budget per rank, the node's over the ranks per node, as the dense
//! tables' did before Helmholtz CH8.0b (under `NodeTables::PerNode` the conversions' part no
//! longer does, CH8.0c1, nor the signatures', CH8.0c2a): where the budget binds, a level may take
//! the diagonal form at one rank per node and not at many, so the output on P ranks is the
//! one-rank FMM's bit for bit where the levels taken agree (always, where no level falls back).
//!
//! The pair body ([`PairOperator`](tetraleaf_plan::operator::PairOperator)) takes a diagonal
//! offset by S → F of the source, the pair and F → R of the pair alone: the level call to
//! rounding (there a target's diagonal pairs are summed as signatures before one F → R).
//!
//! The φ step of S → F and F → R is the product by default; under
//! [`HelmholtzPhiStep`](super::HelmholtzPhiStep)'s FFT (feature `rustfft`, Helmholtz CH4.6a1, or
//! `fftw`, CH4.6b;
//! the `phi` module docs) a level holds the plans of its N_φ, S → F writes the Legendre step's
//! modes into each box's signature and the plan transforms it in place, and F → R transforms each
//! accumulator in place before the transposed Legendre step. A box's bits depend on its own
//! input alone in either path, so the guarantees above hold for both; the two paths agree to
//! rounding. The time rule's costs are the product's.
//!
//! [`with_diagonal_sources`]: super::HelmholtzOperator::with_diagonal_sources

use std::sync::{Arc, LazyLock, PoisonError};
use std::time::{Duration, Instant};

use tetraleaf_math::{Complex, Layout};
use tetraleaf_plan::operator::M2l;
use tetraleaf_plan::store::LevelSlice;
use tetraleaf_ref::helmholtz::Level;
use tetraleaf_ref::helmholtz::diagonal::{DampingFactor, THETA, azimuth_count, class_of, classes};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, m2l_offsets};
use tetraleaf_tables::helmholtz::diagonal::{
    BLOCK_BOXES, CLASS_COUNT, ConversionScratch, Conversions, DiagonalM2l, Signatures,
    TransferBuild, class_bounds_damped, scratch_shape, scratch_shape_without_tables,
};
use tetraleaf_tables::helmholtz::store::{LevelBuild, TableStore};
use tetraleaf_tables::parts::Parts;

use super::buffers::{ChunkBudget, SlotMap};
use super::phi::{self, HelmholtzPhiStep, PhiTransform};
use super::{Execution, HelmholtzOperator, Kernel, Scratch, SimdScalar};
use crate::helmholtz::machine::Machine;

/// The diagonal M2L of the high-frequency levels (Helmholtz CH4.2b1; module documentation of
/// [`operator`](super), "M2L"). [`Auto`](Self::Auto) is the default of the enum and of
/// `HelmholtzFmmBuilder` since Helmholtz CH4.3b2c (`Off` before; for its sign-off); the
/// operator's own default before
/// [`with_diagonal`](super::HelmholtzOperator::with_diagonal) stays [`Off`](Self::Off).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum HelmholtzDiagonal {
    /// No level takes the diagonal form (the operator's default, and the builder's until
    /// Helmholtz CH4.3b2c).
    Off,
    /// The rule at the FMM's tolerance
    /// ([`with_level_tolerances`](super::HelmholtzOperator::with_level_tolerances), which
    /// `HelmholtzFmmBuilder` sets from `Degrees::Tolerance`); with named degrees and no
    /// tolerance no level.
    Rule,
    /// The rule at the named tolerance ε (for the tests and the measurements, with named
    /// degrees too).
    Tolerance(f64),
    /// The rule at the FMM's tolerance, then by time (Helmholtz CH4.3b1; module documentation
    /// of [`operator`](super), "M2L", the time rule), on the levels of k a ≥
    /// [`DIAGONAL_AUTO_MIN_KA`] only: a level takes the bound's classes only
    /// where the model ([`DiagonalCosts`]) puts its diagonal level below the M2L it would run
    /// otherwise by the level's agreed V lists ([`DiagonalShape`]): RCR's
    /// ([`diagonal_beats_rcr`]); on a level with the exponential M2L under
    /// [`HelmholtzM2l::Auto`](super::HelmholtzM2l::Auto) the waves', then the cheaper of the form
    /// and RCR ([`wave_level_choice`]), at the level's resolving degree, which it keeps whatever
    /// M2L runs (Helmholtz CH4.3b2a). The default since Helmholtz CH4.3b2c
    /// (tetraleaf-validate/results/helmholtz-ch4-3b2c.md).
    #[default]
    Auto,
}

impl HelmholtzDiagonal {
    /// The tolerance the rule reads, given the FMM's: `None` under [`Off`](Self::Off) and under
    /// [`Rule`](Self::Rule) without one.
    pub fn tolerance(self, fmm: Option<f64>) -> Option<f64> {
        match self {
            Self::Off => None,
            Self::Rule | Self::Auto => fmm,
            Self::Tolerance(epsilon) => Some(epsilon),
        }
    }
}

/// The tolerance the diagonal form's classes are tested at on each level (Helmholtz CH5.4b1,
/// docs/helmholtz/tasks/CH5.4b1.md): the rule takes the classes with E(l, c) ≤ θ ε_form
/// ([`diagonal_rule_classes`]). Under a named [`HelmholtzDiagonal::Tolerance`] ε_form is the named
/// tolerance on every level whatever this says. `Default` is the builder's default, [`Self::Level`]
/// (Helmholtz CHA.5a); `HelmholtzOperator` before a setter keeps [`Self::Fmm`], its own.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DiagonalTolerance {
    /// ε_form the FMM's tolerance ε on every level (every release before Helmholtz CH5.4b1; the
    /// operator's own default before a setter, and `HelmholtzFmmBuilder`'s until Helmholtz CH5.4b2).
    /// Superseded by [`Self::Level`] as the builder's default; kept for the tests that compare the
    /// two and the runs before and after CH5.4b2 (`--diagonal fmm`; the user, 2026-12-15). On
    /// complex k the degrees and the waves read the complex-k term's tighter ε_l (Helmholtz
    /// CH5.1b), so the form's error stays at the scale of ε where the truncation's falls below it:
    /// on W1's constant density at 500 + 7i and 10⁻³ the form adds 0.54 ε under CH5.4a's candidate
    /// term (CH5.4b1's report).
    Fmm,
    /// ε_form the level's tolerance of the degree rule's term (`HelmholtzFmmBuilder`'s default
    /// since Helmholtz CH5.4b2, with [`CH5_4B_COMPLEX`](crate::helmholtz::rules::CH5_4B_COMPLEX);
    /// `DegreeRule::level_tolerance`, the tolerance the level's degree meets, handed to the
    /// operator by `with_level_tolerances`, Helmholtz CHA.7f): on complex k the complex-k term's
    /// ε_l, without the waves' floor at min(ε, 10⁻⁸) (the bound has no quadrature's range to keep
    /// within, and a smaller ε_form only moves classes to RCR); on real k (and Yukawa, which takes
    /// no form) ε. A function of k, the domain and ε alone (constraint 9). In f32 D3's floor
    /// ([`DIAGONAL_F32_MIN_TOLERANCE`]) applies to ε_form, so a damped level whose ε_l lies below
    /// 10⁻⁴ takes no form in f32 (its pairs on RCR; `the_form_in_f32_at_the_levels_tolerance`).
    #[default]
    Level,
}

/// The diagonal form in f32 runs only at tolerances ε ≥ 10⁻⁴ (decision D3, signed off
/// 2026-11-06: f32 on the high-frequency levels at ε ≥ 10⁻⁴, each class by the bound in
/// u = 2⁻²⁴; f64 below).
pub const DIAGONAL_F32_MIN_TOLERANCE: f64 = 1e-4;

/// The offset classes (indices into `tetraleaf_ref::helmholtz::diagonal::classes()`) that take the
/// diagonal form on a level of degree p and wavenumber k̂ in its units at tolerance ε, in `T`,
/// with transfer functions of `build` and the bound's damping factor `damping`: those with
/// E(l, c) ≤ θ ε (`class_bounds_damped` with [`TransferBuild::bound_constants`]: `BoundConstants::F64`
/// direct, `F64_INTERPOLATED` interpolated (Helmholtz CH4.2c2), or `F32` for a 4-byte `T` by either
/// build, where none below [`DIAGONAL_F32_MIN_TOLERANCE`]). `damping` is f64's (Helmholtz CH5.1c2;
/// [`DEFAULT_DIAGONAL_DAMPING`] S6's): a 4-byte `T` reads S6's factor whatever it names (decision D3:
/// f32 measured for real k and weak damping only). For real k every factor is 1. A function of its
/// arguments alone (proposal §2, constraint 9).
pub fn diagonal_rule_classes<T: SimdScalar>(
    p: usize,
    k_hat: Complex<f64>,
    epsilon: f64,
    build: TransferBuild,
    damping: DampingFactor,
) -> Vec<usize> {
    let single = size_of::<T>() == 4;
    if single && epsilon < DIAGONAL_F32_MIN_TOLERANCE {
        return Vec::new();
    }
    let damping = if single { DampingFactor::S6 } else { damping };
    class_bounds_damped(p, k_hat, build.bound_constants(single), damping)
        .into_iter()
        .enumerate()
        .filter(|&(_, e)| e <= THETA * epsilon)
        .map(|(c, _)| c)
        .collect()
}

/// The width of the diagonal level call's chunks of targets on a level of `rows` boxes run on
/// `threads` threads: `BLOCK_BOXES` on one thread, else ⌈rows / threads⌉ within 1 and
/// `BLOCK_BOXES`. An execution split only (module documentation): no bit depends on it.
pub fn diagonal_chunk_targets(rows: usize, threads: usize) -> usize {
    if threads <= 1 {
        return BLOCK_BOXES;
    }
    rows.div_ceil(threads).clamp(1, BLOCK_BOXES)
}

/// The smallest k a = Re(k̂_l) √3 at which the time rule ([`HelmholtzDiagonal::Auto`]) takes a
/// level: S6's calibrated range (Helmholtz CH4.3b1, CH4.3a's question 3: below it one damped
/// class measured 2.9 E per pair, direct build, η = 0.1, k a 1.69). The bound's rule under
/// [`HelmholtzDiagonal::Rule`] and [`HelmholtzDiagonal::Tolerance`] reaches below it. On W1 and
/// W3 the time rule took no level below it before the bound (tetraleaf-validate/results/
/// helmholtz-ch4-3b1.md): the levels there are small, and RCR is the cheaper.
pub const DIAGONAL_AUTO_MIN_KA: f64 = 2.8;

/// Whether the time rule may take a level of wavenumber `k_hat` in its units: k a ≥
/// [`DIAGONAL_AUTO_MIN_KA`], a = √3 the circumradius of a box of half-width 1.
pub fn diagonal_auto_in_range(k_hat: Complex<f64>) -> bool {
    k_hat.re * 3f64.sqrt() >= DIAGONAL_AUTO_MIN_KA
}

/// The class of each V offset, by the offset's table index (`tetraleaf_tables::geometry::
/// m2l_offsets`), an index into `tetraleaf_ref::helmholtz::diagonal::classes()`.
static OFFSET_CLASSES: LazyLock<[u8; M2L_OFFSET_COUNT]> = LazyLock::new(|| {
    let classes = classes();
    m2l_offsets().map(|d| {
        let (representative, _) = class_of(d.map(|x| x as i32));
        let class = classes
            .iter()
            .position(|c| c.representative == representative)
            .expect("every V offset lies in a class");
        u8::try_from(class).expect("34 classes")
    })
});

/// The class of the V offset of table index `offset` (an index into
/// `tetraleaf_ref::helmholtz::diagonal::classes()`; Helmholtz CH4.3b1).
///
/// # Panics
///
/// If `offset` is not below 316.
pub fn offset_class(offset: usize) -> usize {
    usize::from(OFFSET_CLASSES[offset])
}

/// A level's V lists as the diagonal form's time rule reads them (Helmholtz CH4.3b1): the
/// boxes with a V row and the V pairs of each offset class, each target counted by the rank
/// that computes it and summed over the ranks, so the same on every rank and at every rank
/// count (`HelmholtzFmmBuilder::build`'s one all-reduce); and, under
/// `HelmholtzTuning::rank_wave_sources` alone, the distinct sources of each rank's V rows, ghosts
/// included, summed over the ranks (Helmholtz CH4.3f), which depend on the partition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DiagonalShape {
    /// The level's boxes with a V row.
    pub targets: u64,
    /// The distinct source boxes of each rank's V rows, its ghosts included, summed over the
    /// ranks (Helmholtz CH4.3f): the boxes whose outgoing waves the ranks compute. 0 where not
    /// counted (the builder's default, which keeps every decision independent of the partition),
    /// read as [`targets`](Self::targets) ([`wave_sources`](Self::wave_sources)).
    pub sources: u64,
    /// The V pairs of each class (indices into `tetraleaf_ref::helmholtz::diagonal::classes()`).
    pub class_pairs: [u64; CLASS_COUNT],
}

impl Default for DiagonalShape {
    fn default() -> Self {
        Self {
            targets: 0,
            sources: 0,
            class_pairs: [0; CLASS_COUNT],
        }
    }
}

impl DiagonalShape {
    /// The V pairs.
    pub fn pairs(&self) -> u64 {
        self.class_pairs.iter().sum()
    }

    /// The source boxes whose waves the ranks compute: [`sources`](Self::sources), or the
    /// targets where they were not counted (a shape made before CH4.3f, `uniform`).
    pub fn wave_sources(&self) -> u64 {
        if self.sources == 0 {
            self.targets
        } else {
            self.sources
        }
    }

    /// The V lists of the 8 children of an interior box of a uniform level: each child's 189
    /// offsets, 8 targets and 1,512 pairs, by class. The time rule's shape on an operator
    /// without the builder's counts.
    pub fn uniform() -> Self {
        let mut shape = Self {
            targets: 8,
            ..Self::default()
        };
        for child in 0..8i64 {
            let c = [child & 1, (child >> 1) & 1, (child >> 2) & 1];
            for (offset, d) in m2l_offsets().iter().enumerate() {
                // The source child of the parent's neighbour: target + d must lie in a box
                // whose parent is the target's parent's neighbour (or the parent itself).
                let parent = [0, 1, 2].map(|k| (c[k] + d[k]).div_euclid(2));
                if parent.iter().all(|x| x.abs() <= 1) {
                    shape.class_pairs[offset_class(offset)] += 1;
                }
            }
        }
        shape
    }
}

/// The cost model of the diagonal form's time rule for one machine class (Helmholtz CH4.3b1,
/// [`HelmholtzDiagonal::Auto`]): each unit's cost a (p + 1)² + b (p + 1)³ thread-ns, [a, b],
/// at the level's degree p. Each is a level call's wall time × its threads per unit, idle
/// threads included (one rank, every core a thread), so that the rule compares whole level
/// calls: S → F per source and F → R per target, the diagonal pair, RCR's pair, and the
/// exponential M2L per box at its degree p_w. Fitted by `tools/helmholtz/ch4-3b1-fit.py`
/// (tetraleaf-validate/results/helmholtz-ch4-3b1.md); [`VCosts`](super::super::VCosts) fits thread
/// time on the leaf levels for the V near rule, a different measure.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DiagonalCosts {
    /// S → F per source signature.
    pub s2f: [f64; 2],
    /// F → R per target converted back.
    pub f2r: [f64; 2],
    /// The diagonal pair.
    pub pair: [f64; 2],
    /// RCR's pair (Rotation's M2L).
    pub rotation: [f64; 2],
    /// The exponential M2L per box with a V row, at its degree p_w: the waves of its source
    /// and merge and shift into it, both per box (on W1 and W3 alike, whatever the pairs per
    /// box; tetraleaf-validate/results/helmholtz-ch4-3b1.md).
    pub plane_wave: [f64; 2],
}

/// The number of constants of a [`DiagonalCosts`], for its agreement over the ranks.
pub const DIAGONAL_COST_CONSTANTS: usize = 10;

impl DiagonalCosts {
    /// A unit's cost a (p + 1)² + b (p + 1)³ at degree p.
    pub fn unit(unit: [f64; 2], p: usize) -> f64 {
        let q = (p + 1) as f64;
        unit[0] * q * q + unit[1] * q * q * q
    }

    /// The modelled cost of a level of degree `p` and V lists `shape` with the classes
    /// `classes` diagonal and the others RCR's: S → F and F → R once per box with a V row (the
    /// model's one approximation: the distinct sources are taken as the targets, which the V
    /// relation makes them on a level whose boxes all hold sources and targets), each diagonal
    /// class's pairs at the pair's cost and the rest at RCR's.
    pub fn diagonal_level(&self, p: usize, shape: &DiagonalShape, classes: &[usize]) -> f64 {
        let boxes = shape.targets as f64 * (Self::unit(self.s2f, p) + Self::unit(self.f2r, p));
        let diagonal: u64 = classes.iter().map(|&c| shape.class_pairs[c]).sum();
        let rcr = shape.pairs() - diagonal;
        boxes
            + diagonal as f64 * Self::unit(self.pair, p)
            + rcr as f64 * Self::unit(self.rotation, p)
    }

    /// The modelled cost of the level by RCR alone.
    pub fn rcr_level(&self, p: usize, shape: &DiagonalShape) -> f64 {
        shape.pairs() as f64 * Self::unit(self.rotation, p)
    }

    /// The modelled cost of the level by the exponential M2L at its degree `p_w`: per box with
    /// a V row, its source pass ([`PLANE_WAVE_SOURCE_SHARE`] of a box) per source box whose waves
    /// a rank computes, ghosts included ([`DiagonalShape::wave_sources`]; Helmholtz CH4.3f), and
    /// merge and shift per target. On one rank of a level whose boxes all hold sources and targets
    /// the two counts agree, and the price is the box's.
    pub fn plane_wave_level(&self, p_w: usize, shape: &DiagonalShape) -> f64 {
        let boxes = PLANE_WAVE_SOURCE_SHARE * shape.wave_sources() as f64
            + (1.0 - PLANE_WAVE_SOURCE_SHARE) * shape.targets as f64;
        boxes * Self::unit(self.plane_wave, p_w)
    }

    /// The constants in field order, for their agreement over the ranks.
    pub fn to_array(&self) -> [f64; DIAGONAL_COST_CONSTANTS] {
        let [s2f, f2r, pair, rotation, plane_wave] = [
            self.s2f,
            self.f2r,
            self.pair,
            self.rotation,
            self.plane_wave,
        ];
        [
            s2f[0],
            s2f[1],
            f2r[0],
            f2r[1],
            pair[0],
            pair[1],
            rotation[0],
            rotation[1],
            plane_wave[0],
            plane_wave[1],
        ]
    }

    /// The costs of [`to_array`](Self::to_array)'s constants.
    pub fn from_array(c: [f64; DIAGONAL_COST_CONSTANTS]) -> Self {
        Self {
            s2f: [c[0], c[1]],
            f2r: [c[2], c[3]],
            pair: [c[4], c[5]],
            rotation: [c[6], c[7]],
            plane_wave: [c[8], c[9]],
        }
    }
}

/// The share of the exponential M2L's cost per box with a V row ([`DiagonalCosts::plane_wave`])
/// that its source pass takes, the sources' outgoing waves (Helmholtz CH4.3f): the rest is merge
/// and shift into the targets. Measured on Kathleen at one rank × 40 threads, `helmholtz_accuracy
/// --levels`' "waves s" over "waves s" plus "merge and shift s", 0.34–0.39 over W1 at kD = 500 at
/// 10⁻⁶ and 10⁻⁸ and W3 at kD = 500 at 10⁻⁸, levels 4–6 at p_w 17–45
/// (`tetraleaf-validate/results/helmholtz-group-c.md`). Under `HelmholtzTuning::rank_wave_sources`
/// the time rule prices the source pass per source box a rank computes, ghosts included: on many
/// ranks per node the ranks compute several times the level's boxes (W3's level 4 at 40 × 1: 672
/// sources on the rank of 104 targets).
pub const PLANE_WAVE_SOURCE_SHARE: f64 = 0.36;

/// [`DiagonalCosts`] of x86 (AVX-512 and AVX2; measured on Kathleen, Xeon Gold 6248, one rank
/// × 40 threads).
pub const DIAGONAL_COSTS_X86: DiagonalCosts = DiagonalCosts {
    s2f: [383.0, 2.3],
    f2r: [313.0, 5.85],
    pair: [28.1, 0.548],
    rotation: [0.0, 8.4],
    plane_wave: [3700.0, 129.0],
};

/// [`DiagonalCosts`] of NEON (measured on locust, Neoverse-V2, one rank × 72 threads; the M6
/// takes them unmeasured).
pub const DIAGONAL_COSTS_NEON: DiagonalCosts = DiagonalCosts {
    s2f: [108.0, 1.58],
    f2r: [92.0, 3.26],
    pair: [13.0, 0.224],
    rotation: [0.0, 3.2],
    plane_wave: [1210.0, 39.2],
};

/// The [`DiagonalCosts`] of the machine class of `isa`: NEON's on NEON, x86's on AVX-512, AVX2 and the
/// scalar kernel (`helmholtz/machine.rs`, Helmholtz CHA.13).
pub fn diagonal_costs(machine: impl Into<Machine>) -> DiagonalCosts {
    crate::helmholtz::machine::MachineClass::of(machine)
        .constants()
        .diagonal
}

/// Whether the time rule ([`HelmholtzDiagonal::Auto`]) takes a level of degree `p` and V
/// lists `shape` from RCR with the bound's `classes`: the model's diagonal level below RCR's.
/// A function of its arguments alone (constraint 9).
pub fn diagonal_beats_rcr(
    costs: &DiagonalCosts,
    p: usize,
    shape: &DiagonalShape,
    classes: &[usize],
) -> bool {
    !classes.is_empty() && costs.diagonal_level(p, shape, classes) < costs.rcr_level(p, shape)
}

/// Whether the time rule takes a level of degree `p` and V lists `shape` from the exponential
/// M2L at its degree `p_w`, with the bound's `classes`: the model's diagonal level below the
/// waves'. Decided after the plan, on the agreed shape, since the waves cost per box and the
/// diagonal form per pair, so their order turns on the pairs per box (W1's surface about 45,
/// W3's volume about 165). A function of its arguments alone (constraint 9). The time rule
/// reads it in [`wave_level_choice`], since Helmholtz CH4.3b2a with the form and the waves both
/// at the resolving degree.
pub fn diagonal_beats_plane_waves(
    costs: &DiagonalCosts,
    p: usize,
    p_w: usize,
    shape: &DiagonalShape,
    classes: &[usize],
) -> bool {
    !classes.is_empty()
        && costs.diagonal_level(p, shape, classes) < costs.plane_wave_level(p_w, shape)
}

/// The M2L the time rule ([`HelmholtzDiagonal::Auto`]) gives a level that the exponential M2L
/// would run under [`HelmholtzM2l::Auto`](super::HelmholtzM2l::Auto) (Helmholtz CH4.3b2a;
/// [`wave_level_choice`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WaveLevelChoice {
    /// The exponential M2L, as without the time rule.
    PlaneWave,
    /// The diagonal form with the bound's classes, RCR on the others.
    Diagonal,
    /// RCR on every pair (where the form beats the waves and RCR the form).
    Rotation,
}

/// The time rule's choice on a level that the exponential M2L would run, at the level's
/// resolving degree `p_w` (the degree the waves give it, which it keeps whatever M2L runs, so
/// that the options run at matched accuracy; Helmholtz CH4.3b2a), with its agreed V lists
/// `shape` and the bound's `classes` at `p_w` (empty where none passes or the form's scratch does
/// not fit the budget): the waves unless the form beats them
/// ([`diagonal_beats_plane_waves`] at `p_w`), and then the cheaper of the form and RCR
/// ([`diagonal_beats_rcr`], a tie to RCR). RCR never competes with the waves alone: at the
/// resolving degree on sparse W1 levels RCR's constant (fitted at the degrees given)
/// under-predicts RCR: where a rule of three took RCR it ran 1.07–1.52× the waves on three levels
/// and won on four, 0.47 s lost against 0.11 s gained (tetraleaf-validate/results/helmholtz-ch4-3b2a.md). A function of its arguments alone
/// (constraint 9).
pub fn wave_level_choice(
    costs: &DiagonalCosts,
    p_w: usize,
    shape: &DiagonalShape,
    classes: &[usize],
) -> WaveLevelChoice {
    if !diagonal_beats_plane_waves(costs, p_w, p_w, shape, classes) {
        WaveLevelChoice::PlaneWave
    } else if diagonal_beats_rcr(costs, p_w, shape, classes) {
        WaveLevelChoice::Diagonal
    } else {
        WaveLevelChoice::Rotation
    }
}

/// The counts of the diagonal level calls since the operator's M2L was last chosen
/// ([`HelmholtzOperator::diagonal_counts`]; Helmholtz CH4.2b1), per level.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DiagonalCounts {
    /// Level calls of the diagonal form.
    pub level_calls: Vec<usize>,
    /// V pairs taken by the diagonal form, summed over the calls.
    pub diagonal_pairs: Vec<usize>,
    /// V pairs of those calls left on RCR.
    pub rcr_pairs: Vec<usize>,
    /// Source signatures formed (slots × vectors), summed over the calls.
    pub signatures: Vec<usize>,
    /// Accumulators converted back by F → R (targets with a diagonal pair × vectors), summed
    /// over the calls (Helmholtz CH4.2b2; counted by one serial pass over the level's pairs on
    /// the calling thread, outside both timed passes but inside the level's M2L time).
    pub back: Vec<usize>,
}

impl DiagonalCounts {
    fn reset(&mut self, nlevels: usize) {
        for counts in [
            &mut self.level_calls,
            &mut self.diagonal_pairs,
            &mut self.rcr_pairs,
            &mut self.signatures,
            &mut self.back,
        ] {
            counts.clear();
            counts.resize(nlevels, 0);
        }
    }
}

/// The diagonal level calls' times on one level since the operator's M2L was last chosen
/// ([`HelmholtzOperator::diagonal_times`]; Helmholtz CH4.2b2): the two passes' wall time on the
/// calling thread's clock, and the workers' thread-seconds by part, each worker's own clock
/// (a few clock reads per block of signatures and per chunk of targets; no value changes).
/// This rank's.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DiagonalTimes {
    /// The S → F pass (module documentation, "The level call", step 1), wall; with the node's
    /// signatures (Helmholtz CH8.0c2a) the collective write, its barriers included.
    pub signatures: Duration,
    /// With the node's signatures (Helmholtz CH8.0c2a), the part of `signatures` outside this
    /// rank's S → F: the write's barriers and the waits for the node's other ranks.
    pub barriers: Duration,
    /// The targets' pass (step 2: the diagonal pairs, F → R and the RCR pairs), wall.
    pub targets: Duration,
    /// S → F's thread-seconds, the multipoles' gather included (part of `signatures` × the
    /// threads).
    pub s2f: Duration,
    /// The diagonal pairs' thread-seconds, the accumulators' zeroing included (part of
    /// `targets` × the threads).
    pub pairs: Duration,
    /// F → R's thread-seconds.
    pub f2r: Duration,
    /// The RCR pairs' thread-seconds.
    pub rcr: Duration,
}

impl DiagonalTimes {
    fn add_parts(&mut self, parts: &Self) {
        self.s2f += parts.s2f;
        self.pairs += parts.pairs;
        self.f2r += parts.f2r;
        self.rcr += parts.rcr;
    }
}

/// The default build of the diagonal form's transfer functions: interpolated in ŝ · t̂ from a
/// double-double table (Helmholtz CH4.2c2, its question 1, signed off 2026-11-20 on #241; the
/// rule's C_T = 0.23). On W1 at kD = 500 and 1000 it gave the direct build's errors and classes
/// with tables 4.0–6.4× faster to build (tetraleaf-validate/results/helmholtz-ch4-2c2.md).
/// [`TransferBuild::Direct`] stays a named setting and the tests' trusted path.
pub const DEFAULT_DIAGONAL_BUILD: TransferBuild = TransferBuild::Interpolated;

/// The default damping factor of the diagonal form's bound in f64: S6's, e^{Im(k)(|t| + 2a)}
/// (proposal §3.6, "Complex k"). Helmholtz CH5.1c2 ran CH5.1c1's [`DampingFactor::RADII`],
/// e^{Im(k) 2a}, in the FMM on three machine classes: it takes cases outside ε and the 100 ε
/// box that S6's factor keeps within them, so S6's stays the default
/// (tetraleaf-validate/results/helmholtz-ch5-1c2.md §3).
pub const DEFAULT_DIAGONAL_DAMPING: DampingFactor = DampingFactor::S6;

/// The diagonal settings of the operator (module documentation, "The rule").
#[derive(Clone, Debug)]
pub(in crate::helmholtz) struct DiagonalSettings {
    pub(super) choice: HelmholtzDiagonal,
    /// The transfer functions' build (Helmholtz CH4.2c2), which the rule's constants follow.
    pub(in crate::helmholtz) build: TransferBuild,
    /// The bound's damping factor in f64 (Helmholtz CH5.1c2).
    pub(super) damping: DampingFactor,
    /// The tolerance the classes are tested at per level (Helmholtz CH5.4b1).
    pub(super) tolerance: DiagonalTolerance,
    /// The byte budget of a level's scratch on this rank, or `None` for no bound.
    pub(super) budget: Option<usize>,
    /// Where the conversions are one copy per node (`NodeTables::PerNode`, Helmholtz CH8.0c1), the
    /// node's bytes they are counted against, once per node; the rest of the scratch against
    /// `budget`. `None`: the conversions in each rank's scratch, against `budget` (as before).
    pub(super) tables_budget: Option<usize>,
    /// Each level's distinct V sources, the largest count over the ranks, if known.
    pub(super) sources: Option<Vec<usize>>,
    /// Where the source signatures are one copy per node too (Helmholtz CH8.0c2a), each level's
    /// distinct V sources over the node's ranks (the node's union by key), the largest over the
    /// nodes: with `tables_budget`, the union's signatures are counted with the conversions against
    /// it, and the rank's share holds none. `None`: each rank's sources in its own scratch.
    pub(super) node_sources: Option<Vec<usize>>,
    /// Whether the level calls will read the node's signatures (Helmholtz CH8.0c2a; the builder's
    /// `signatures_per_node`): the rank's own store of signatures is then not sized.
    pub(super) signatures_per_node: bool,
    /// Under tables per node, whether the node's leader alone builds them (Helmholtz CH8.0c1's fill),
    /// rather than every rank of the node a share (Helmholtz CH8.0c2b): a measurement setting.
    pub(in crate::helmholtz) tables_by_leader: bool,
    /// The chunk width if named, else [`diagonal_chunk_targets`]'s.
    pub(super) chunk: Option<usize>,
    /// The time rule's costs if named (the builder's, agreed over the ranks), else those of the
    /// column kernel's ISA (Helmholtz CH4.3b1).
    pub(super) costs: Option<DiagonalCosts>,
    /// Each level's V lists for the time rule, agreed over the ranks, if known; else the
    /// uniform level's.
    pub(super) shapes: Option<Vec<DiagonalShape>>,
    /// The φ step of the conversions (Helmholtz CH4.6a1).
    pub(super) phi: HelmholtzPhiStep,
    /// The levels that run the product whatever `phi` names: where the ranks' fingerprints
    /// differ (the builder's agreement).
    pub(super) phi_product: Vec<bool>,
}

impl Default for DiagonalSettings {
    /// Off (the operator's own default, not the enum's), [`DEFAULT_DIAGONAL_BUILD`],
    /// [`DEFAULT_DIAGONAL_DAMPING`], [`DiagonalTolerance::Fmm`], no
    /// budget, no source counts, the chunk width by rule, the costs of the ISA and no shapes.
    fn default() -> Self {
        Self {
            choice: HelmholtzDiagonal::Off,
            build: DEFAULT_DIAGONAL_BUILD,
            damping: DEFAULT_DIAGONAL_DAMPING,
            tolerance: DiagonalTolerance::Fmm,
            budget: None,
            tables_budget: None,
            sources: None,
            node_sources: None,
            signatures_per_node: false,
            tables_by_leader: false,
            chunk: None,
            costs: None,
            shapes: None,
            phi: HelmholtzPhiStep::Product,
            phi_product: Vec::new(),
        }
    }
}

impl DiagonalSettings {
    /// The tolerance level l's classes are tested at ([`DiagonalTolerance`]), given the rule's
    /// ε (the FMM's, or a named [`HelmholtzDiagonal::Tolerance`]) and the level's term tolerance.
    pub(super) fn level_tolerance(&self, epsilon: f64, term: Option<f64>) -> f64 {
        match (self.choice, self.tolerance) {
            (HelmholtzDiagonal::Tolerance(_), _) | (_, DiagonalTolerance::Fmm) => epsilon,
            (_, DiagonalTolerance::Level) => term.unwrap_or(epsilon),
        }
    }

    /// Level l's V lists for the time rule: the agreed shape where given (a level past the
    /// shapes has none), else the uniform level's.
    pub(super) fn shape(&self, l: usize) -> DiagonalShape {
        self.shapes
            .as_ref()
            .map_or_else(DiagonalShape::uniform, |s| {
                s.get(l).copied().unwrap_or_default()
            })
    }

    /// Whether level l of degree `p` may hold the form's tables for `vectors` vectors: some
    /// V source on some rank (a count of 0 has none), and the scratch at the agreed sources
    /// within the budget (the whole-level fallback; without a budget or the counts, always).
    /// With a tables budget (Helmholtz CH8.0c1) the conversions are counted once per node against
    /// it and the rest of the scratch against the rank's budget; with the node's sources too
    /// (Helmholtz CH8.0c2a) the node's signatures with the conversions, and the rank's share holds
    /// its threads' scratch and the floor of accumulators alone.
    pub(super) fn fits<T: SimdScalar>(&self, l: usize, p: usize, vectors: usize) -> bool {
        let sources = self
            .sources
            .as_ref()
            .map(|s| s.get(l).copied().unwrap_or(0));
        if sources == Some(0) {
            return false;
        }
        match (self.budget, sources) {
            (Some(budget), Some(sources)) => {
                let accumulators = self.max_chunk() * vectors;
                match self.tables_budget {
                    None => {
                        scratch_shape::<T>(p, sources * vectors, accumulators, 1, budget).is_some()
                    }
                    Some(node) => match &self.node_sources {
                        // The conversions and the node's signatures once per node, the rank's
                        // threads and accumulators in its share (Helmholtz CH8.0c2a).
                        Some(union) => {
                            let union = union.get(l).copied().unwrap_or(0);
                            let samples = (2 * p + 1) * azimuth_count(p);
                            Conversions::<T>::bytes_for(p)
                                .checked_add(Signatures::<T>::bytes_for(
                                    samples,
                                    union.saturating_mul(vectors),
                                ))
                                .is_some_and(|bytes| bytes <= node)
                                && scratch_shape_without_tables::<T>(p, 0, accumulators, 1, budget)
                                    .is_some()
                        }
                        None => {
                            Conversions::<T>::bytes_for(p) <= node
                                && scratch_shape_without_tables::<T>(
                                    p,
                                    sources * vectors,
                                    accumulators,
                                    1,
                                    budget,
                                )
                                .is_some()
                        }
                    },
                }
            }
            _ => true,
        }
    }

    /// The widest chunk a level call may take.
    fn max_chunk(&self) -> usize {
        self.chunk.unwrap_or(BLOCK_BOXES).max(1)
    }
}

/// One level's tables of the diagonal form.
pub(in crate::helmholtz) struct DiagonalLevel<T: 'static> {
    pub(in crate::helmholtz) m2l: DiagonalM2l<T>,
    /// Held by `Arc`: shared with the operator's table store and the other levels of its degree
    /// and power scale there (Helmholtz CH2.2b2).
    pub(in crate::helmholtz) conversions: Arc<Conversions<T>>,
    /// The φ step's plans, or `None` for the product (Helmholtz CH4.6a1).
    pub(super) phi: Option<Box<dyn PhiTransform<T>>>,
    /// The wall time of building the transfer functions and the conversions (Helmholtz
    /// CH4.2b2).
    pub(in crate::helmholtz) build: (Duration, Duration),
    /// The level's parts (its classes' transfer functions and its conversions) built and taken
    /// from the store, their thread-seconds and bytes (Helmholtz CH2.2b2).
    pub(in crate::helmholtz) report: LevelBuild,
}

impl<T: SimdScalar> DiagonalLevel<T> {
    /// Level l's tables from transfer functions and conversions built elsewhere (one copy per node,
    /// Helmholtz CH8.0c1), with the φ step's plans of `settings` made here, the build's times and
    /// report.
    pub(in crate::helmholtz) fn from_tables(
        m2l: DiagonalM2l<T>,
        conversions: Arc<Conversions<T>>,
        settings: &DiagonalSettings,
        l: usize,
        build: (Duration, Duration),
        report: LevelBuild,
    ) -> Self {
        let phi = phi_of::<T>(settings, l, &conversions);
        Self {
            m2l,
            conversions,
            phi,
            build,
            report,
        }
    }

    /// The complex samples of a box's signature, (2p + 1) N_φ.
    pub(super) fn samples(&self) -> usize {
        self.conversions.samples()
    }

    /// The φ step the level runs.
    pub(super) fn phi_step(&self, setting: HelmholtzPhiStep) -> HelmholtzPhiStep {
        if self.phi.is_some() {
            setting
        } else {
            HelmholtzPhiStep::Product
        }
    }

    /// S → F of a batch of expansions into a slice of strides (box b at `b * stride`), by the
    /// level's φ step; `phi` is the thread's FFT scratch of this level.
    fn s2f_strides(
        &self,
        expansions: &[T],
        strides: &mut [Complex<T>],
        stride: usize,
        conversion: &mut ConversionScratch<T>,
        phi: &mut [Complex<T>],
    ) {
        s2f_by(
            &self.conversions,
            self.phi.as_deref(),
            expansions,
            strides,
            stride,
            conversion,
            phi,
        );
    }

    /// F → R of boxes `first..` of `signatures` into a batch of locals, adding, by the level's
    /// φ step; the FFT transforms those signatures in place (they are accumulators, zeroed
    /// before their next use).
    fn f2r_from(
        &self,
        signatures: &mut Signatures<T>,
        first: usize,
        locals: &mut [T],
        conversion: &mut ConversionScratch<T>,
        phi: &mut [Complex<T>],
    ) {
        match self.phi.as_deref() {
            None => self
                .conversions
                .f2r_from(signatures, first, locals, conversion),
            Some(fft) => {
                let stride = signatures.stride();
                let strides = &mut signatures.strides_mut()[first * stride..];
                f2r_by(
                    &self.conversions,
                    Some(fft),
                    strides,
                    stride,
                    locals,
                    conversion,
                    phi,
                );
            }
        }
    }
}

/// S → F of a batch of expansions into a slice of strides (box b at `b * stride`): the product
/// (`fft` `None`, `Conversions::s2f_strides`), or the Legendre step's modes written into each
/// box's samples and transformed there by `fft`'s synthesis with the scratch `phi` (Helmholtz
/// CH4.6a1). A box's bits depend on its own expansion alone in both.
fn s2f_by<T: SimdScalar>(
    conversions: &Conversions<T>,
    fft: Option<&dyn PhiTransform<T>>,
    expansions: &[T],
    strides: &mut [Complex<T>],
    stride: usize,
    conversion: &mut ConversionScratch<T>,
    phi: &mut [Complex<T>],
) {
    match fft {
        None => conversions.s2f_strides(expansions, strides, stride, conversion),
        Some(fft) => {
            let (azimuths, samples) = (conversions.azimuths(), conversions.samples());
            conversions.s2f_modes(expansions, strides, azimuths, stride, conversion);
            let boxes = expansions.len() / conversions.expansion_len();
            for b in 0..boxes {
                fft.synthesis(&mut strides[b * stride..b * stride + samples], phi);
            }
        }
    }
}

/// F → R of a batch of signatures in a slice of strides (box b at `b * stride`) into a batch of
/// locals, adding: the product (`fft` `None`), or each box's samples transformed in place by
/// `fft`'s analysis with the scratch `phi`, then `Conversions::f2r_modes` (Helmholtz CH4.6a1).
/// A box's bits depend on its own signature and local alone in both.
fn f2r_by<T: SimdScalar>(
    conversions: &Conversions<T>,
    fft: Option<&dyn PhiTransform<T>>,
    strides: &mut [Complex<T>],
    stride: usize,
    locals: &mut [T],
    conversion: &mut ConversionScratch<T>,
    phi: &mut [Complex<T>],
) {
    let (azimuths, samples, len) = (
        conversions.azimuths(),
        conversions.samples(),
        conversions.expansion_len(),
    );
    let boxes = locals.len() / len;
    match fft {
        None => {
            for b in 0..boxes {
                conversions.f2r(
                    &strides[b * stride..b * stride + samples],
                    &mut locals[b * len..(b + 1) * len],
                    conversion,
                );
            }
        }
        Some(fft) => {
            for b in 0..boxes {
                fft.analysis(&mut strides[b * stride..b * stride + samples], phi);
            }
            conversions.f2r_modes(strides, azimuths, stride, locals, conversion);
        }
    }
}

/// A level that takes the diagonal form ([`choose`]): its degree, its wavenumber k̂_l in its units
/// and the classes it takes, ascending.
#[derive(Clone, Debug, PartialEq)]
pub(in crate::helmholtz) struct ChosenLevel {
    pub(in crate::helmholtz) p: usize,
    pub(in crate::helmholtz) k: Complex<f64>,
    pub(in crate::helmholtz) classes: Vec<usize>,
}

impl ChosenLevel {
    /// The level's power scale, as its conversions are built at (`Level::new(k̂_l, 1)`).
    pub(in crate::helmholtz) fn scale(&self) -> f64 {
        Level::new(self.k, 1.0).scale()
    }
}

/// The levels that take the diagonal form (module documentation, "The rule"): for each level
/// l ≥ 2 with `rcr[l]` (its M2L RCR's), degree `degrees[l]` and wavenumber `k_hat(l)` in its
/// units, the classes of [`diagonal_rule_classes`] at the setting's tolerance (per level by
/// [`DiagonalTolerance`], from `term_tolerances[l]`) and build, where some class passes and the
/// scratch fits the budget, and under [`HelmholtzDiagonal::Auto`] where [`diagonal_beats_rcr`] by
/// `costs` and the level's shape (on a level whose exponential M2L [`wave_level_choice`] gave up as
/// on the others, at its resolving degree in `degrees`, so that it runs the cheaper of the form and
/// RCR there); `None` elsewhere. The classes of `classes_off[l]` are then taken off level l (an
/// [`M2lOverride`](super::M2lOverride), Helmholtz CH4.4b), the level `None` with none left. A
/// function of its arguments alone, so every rank chooses alike from agreed inputs; [`build_level`]
/// builds a chosen level's tables (Helmholtz CH8.0c1 split the two, so that one rank of a node may
/// build them for every rank).
#[allow(clippy::too_many_arguments)]
pub(super) fn choose<T: SimdScalar>(
    settings: &DiagonalSettings,
    fmm_tolerance: Option<f64>,
    term_tolerances: &[Option<f64>],
    rcr: &[bool],
    classes_off: &[Option<Vec<usize>>],
    costs: &DiagonalCosts,
    degrees: &[usize],
    k_hat: impl Fn(usize) -> Complex<f64>,
    vectors: usize,
) -> Vec<Option<ChosenLevel>> {
    let Some(epsilon) = settings.choice.tolerance(fmm_tolerance) else {
        return vec![None; degrees.len()];
    };
    (0..degrees.len())
        .map(|l| {
            let p = degrees[l];
            if l < 2 || !rcr[l] {
                return None;
            }
            if !settings.fits::<T>(l, p, vectors) {
                return None;
            }
            let k = k_hat(l);
            let epsilon =
                settings.level_tolerance(epsilon, term_tolerances.get(l).copied().flatten());
            let classes =
                diagonal_rule_classes::<T>(p, k, epsilon, settings.build, settings.damping);
            if classes.is_empty() {
                return None;
            }
            if settings.choice == HelmholtzDiagonal::Auto && !diagonal_auto_in_range(k) {
                return None;
            }
            if settings.choice == HelmholtzDiagonal::Auto {
                // A level taken from the waves too: the cheaper of the form and RCR.
                let shape = settings.shape(l);
                if !diagonal_beats_rcr(costs, p, &shape, &classes) {
                    return None;
                }
            }
            let classes: Vec<usize> = match classes_off.get(l) {
                Some(Some(off)) => classes.into_iter().filter(|c| !off.contains(c)).collect(),
                _ => classes,
            };
            if classes.is_empty() {
                return None;
            }
            Some(ChosenLevel { p, k, classes })
        })
        .collect()
}

/// The φ step level l runs under `settings` on `conversions`' grid (N_φ azimuths, 2p + 1 rings
/// per box): the product where the ranks' fingerprints differ, else the setting's (Helmholtz
/// CH4.6a1, CH4.6b).
fn phi_of<T: SimdScalar>(
    settings: &DiagonalSettings,
    l: usize,
    conversions: &Conversions<T>,
) -> Option<Box<dyn PhiTransform<T>>> {
    let step = if settings.phi_product.get(l).copied().unwrap_or(false) {
        HelmholtzPhiStep::Product
    } else {
        settings.phi
    };
    phi::transform::<T>(step, conversions.azimuths(), rings_of(conversions))
}

/// The rings of one box's signature on `conversions`' grid, 2p + 1.
pub(super) fn rings_of<T: SimdScalar>(conversions: &Conversions<T>) -> usize {
    conversions.samples() / conversions.azimuths()
}

/// The tables of the chosen level l ([`choose`]): the transfer functions of its classes by the
/// setting's build on `parts`, one part per (class, ring), and its conversions; with a `store`,
/// each class's transfer functions and the conversions are taken from it where it holds them and
/// put into it where built (Helmholtz CH2.2b2; `DiagonalM2l::build`, `Conversions::build`),
/// the same bits.
pub(super) fn build_level<T: SimdScalar>(
    chosen: &ChosenLevel,
    settings: &DiagonalSettings,
    l: usize,
    parts: &impl Parts,
    store: Option<&TableStore<T>>,
) -> DiagonalLevel<T> {
    let ChosenLevel { p, k, classes } = chosen;
    let (p, k) = (*p, *k);
    let clock = Instant::now();
    let m2l = DiagonalM2l::build(p, k, classes, settings.build, parts, store);
    let transfer = clock.elapsed();
    let clock = Instant::now();
    let (conversions, conversions_report) = Conversions::build(p, chosen.scale(), store);
    let transfer_report = m2l.build_report();
    let report = LevelBuild {
        built: transfer_report.built + conversions_report.built,
        reused: transfer_report.reused + conversions_report.reused,
        seconds: transfer_report.seconds + conversions_report.seconds,
        bytes: transfer_report.bytes + conversions_report.bytes,
    };
    let phi = phi_of::<T>(settings, l, &conversions);
    DiagonalLevel {
        m2l,
        conversions,
        phi,
        build: (transfer, clock.elapsed()),
        report,
    }
}

/// The chosen levels' tables ([`choose`], [`build_level`]), each rank its own.
pub(in crate::helmholtz) fn build_levels<T: SimdScalar>(
    chosen: &[Option<ChosenLevel>],
    settings: &DiagonalSettings,
    parts: &impl Parts,
    store: Option<&TableStore<T>>,
) -> Vec<Option<DiagonalLevel<T>>> {
    chosen
        .iter()
        .enumerate()
        .map(|(l, c)| {
            c.as_ref()
                .map(|c| build_level(c, settings, l, parts, store))
        })
        .collect()
}

/// A store of signatures with room for each of `layouts` (samples, boxes): made for the largest
/// in bytes, laid out again per level (`Signatures::relayout`).
fn store_for<T: SimdScalar>(layouts: impl Iterator<Item = (usize, usize)>) -> Signatures<T> {
    let (samples, boxes) = layouts
        .max_by_key(|&(samples, boxes)| Signatures::<T>::bytes_for(samples, boxes))
        .unwrap_or((1, 0));
    Signatures::new(samples, boxes)
}

/// One thread's scratch of the diagonal form: each level's conversion scratch, the
/// accumulators of a chunk of targets × vectors (at least two signatures, for the pair body),
/// and the gather buffer of `BLOCK_BOXES` expansions of two planes.
pub(super) struct DiagonalScratch<T> {
    conversions: Vec<Option<ConversionScratch<T>>>,
    /// Each level's FFT scratch (empty for the product; Helmholtz CH4.6a1).
    phi: Vec<Vec<Complex<T>>>,
    accumulators: Signatures<T>,
    gather: Vec<T>,
    /// This thread's time by part since the level call last drained it (the thread-seconds of
    /// [`DiagonalTimes`]).
    parts: DiagonalTimes,
}

impl<T: SimdScalar> DiagonalScratch<T> {
    /// Scratch for `levels`, `vectors` charge vectors and chunks of at most `settings`' width;
    /// `None` without a diagonal level.
    pub(super) fn new(
        levels: &[Option<DiagonalLevel<T>>],
        settings: &DiagonalSettings,
        vectors: usize,
    ) -> Option<Self> {
        let p_max = levels.iter().flatten().map(|d| d.m2l.degree()).max()?;
        let boxes = (settings.max_chunk() * vectors).max(2);
        Some(Self {
            conversions: levels
                .iter()
                .map(|d| d.as_ref().map(|d| ConversionScratch::new(&d.conversions)))
                .collect(),
            phi: levels
                .iter()
                .map(|d| {
                    let len = d
                        .as_ref()
                        .and_then(|d| d.phi.as_ref())
                        .map_or(0, |f| f.scratch_len());
                    vec![Complex::new(T::zero(), T::zero()); len]
                })
                .collect(),
            accumulators: store_for(levels.iter().flatten().map(|d| (d.samples(), boxes))),
            gather: vec![T::zero(); BLOCK_BOXES * 2 * Layout::new(p_max).len()],
            parts: DiagonalTimes::default(),
        })
    }

    /// Its bytes.
    pub(super) fn bytes(&self) -> usize {
        self.conversions
            .iter()
            .flatten()
            .map(ConversionScratch::bytes)
            .sum::<usize>()
            + self.phi.iter().map(Vec::len).sum::<usize>() * size_of::<Complex<T>>()
            + self.accumulators.bytes()
            + self.gather.len() * size_of::<T>()
    }
}

/// The operator's buffer of the diagonal level call: the source signatures of a level (slots ×
/// vectors) and its sources' slots, ascending by box (a [`SlotMap`], Helmholtz CHA.6c).
pub(super) struct DiagonalBuffer<T> {
    signatures: Option<Signatures<T>>,
    slots: SlotMap,
    pub(super) counts: DiagonalCounts,
    /// The level calls' times per level (Helmholtz CH4.2b2), reset with the counts.
    pub(super) times: Vec<DiagonalTimes>,
    /// No bound (a level's signatures at once) and the most bytes the buffer held.
    pub(super) budget: ChunkBudget,
}

impl<T> Default for DiagonalBuffer<T> {
    fn default() -> Self {
        Self {
            signatures: None,
            slots: SlotMap::default(),
            counts: DiagonalCounts::default(),
            times: Vec::new(),
            budget: ChunkBudget::new(None),
        }
    }
}

impl<T: SimdScalar> DiagonalBuffer<T> {
    /// Sizes the signatures for `levels` with the settings' source counts (none without them:
    /// the first level call grows them), and resets the counts.
    pub(super) fn size(
        &mut self,
        levels: &[Option<DiagonalLevel<T>>],
        settings: &DiagonalSettings,
        vectors: usize,
    ) {
        self.counts.reset(levels.len());
        self.times.clear();
        self.times.resize(levels.len(), DiagonalTimes::default());
        self.signatures = None;
        // The node's signatures are read instead (Helmholtz CH8.0c2a): no store of this rank's own.
        if settings.signatures_per_node {
            self.budget.record(self.bytes());
            return;
        }
        self.size_signatures(levels, settings, vectors, |_| true);
        self.budget.record(self.bytes());
    }

    /// Sizes the store of signatures for the levels `keep` names alone, as [`size`](Self::size)
    /// does for all (Helmholtz CH7.8: with a device backend, the levels whose M2L the host
    /// operator runs); the counts and the budget's peak are left as they are.
    pub(super) fn size_signatures(
        &mut self,
        levels: &[Option<DiagonalLevel<T>>],
        settings: &DiagonalSettings,
        vectors: usize,
        keep: impl Fn(usize) -> bool,
    ) {
        self.signatures = None;
        if settings.signatures_per_node {
            return;
        }
        if let Some(sources) = &settings.sources {
            let layouts = levels.iter().enumerate().filter_map(|(l, d)| {
                d.as_ref()
                    .filter(|_| keep(l))
                    .map(|d| (d.samples(), sources.get(l).copied().unwrap_or(0) * vectors))
            });
            let store = store_for(layouts);
            if store.capacity() > 0 {
                self.signatures = Some(store);
            }
        }
    }

    /// Drops the store of signatures (the level calls read the node's, Helmholtz CH8.0c2a).
    pub(super) fn release_signatures(&mut self) {
        self.signatures = None;
    }

    /// Its bytes.
    pub(super) fn bytes(&self) -> usize {
        self.signatures.as_ref().map_or(0, Signatures::bytes) + self.slots.capacity_bytes()
    }
}

/// `multipole`'s one vector of `planes` planes as two planes in `out` (2 (p + 1)² values): a
/// real multipole's imaginary plane zero.
fn widen<T: SimdScalar>(multipole: &[T], planes: usize, out: &mut [T]) {
    if planes == 2 {
        out.copy_from_slice(multipole);
    } else {
        let len = multipole.len();
        out[..len].copy_from_slice(multipole);
        out[len..].fill(T::zero());
    }
}

impl<T: SimdScalar> Kernel<T> {
    /// The diagonal form's tables of `level`, if it has them.
    pub(super) fn diagonal_level(&self, level: usize) -> Option<&DiagonalLevel<T>> {
        self.diagonal.get(level).and_then(Option::as_ref)
    }

    /// The pair body of a diagonal offset `d` on `level` (module documentation): per vector
    /// S → F of the source, the pair into a zeroed accumulator, F → R added into the local.
    pub(super) fn diagonal_pair(
        &self,
        level: usize,
        d: usize,
        multipole: &[T],
        local: &mut [T],
        scratch: &mut DiagonalScratch<T>,
    ) {
        let diagonal = self
            .diagonal_level(level)
            .expect("a diagonal level has tables");
        let (m2l, conversions) = (&diagonal.m2l, &diagonal.conversions);
        let planes = self.densities.multipole_planes();
        let (len, samples) = (conversions.expansion_len(), conversions.samples());
        let mlen = planes * len / 2;
        let DiagonalScratch {
            conversions: scratches,
            phi,
            accumulators,
            gather,
            ..
        } = scratch;
        let conversion = scratches[level]
            .as_mut()
            .expect("the scratch has the level's conversions");
        let phi = &mut phi[level];
        accumulators.relayout(samples, 2);
        let stride = accumulators.stride();
        for (v, local) in local.chunks_exact_mut(len).enumerate() {
            let expansion = &mut gather[..len];
            widen(&multipole[v * mlen..(v + 1) * mlen], planes, expansion);
            let (signature, accumulator) = accumulators.strides_mut().split_at_mut(stride);
            diagonal.s2f_strides(expansion, signature, stride, conversion, phi);
            let accumulator = &mut accumulator[..samples];
            accumulator.fill(Complex::new(T::zero(), T::zero()));
            m2l.pair(d, &signature[..samples], accumulator);
            diagonal.f2r_from(accumulators, 1, local, conversion, phi);
        }
    }
}

/// A diagonal level call's sizes: the level, the multipoles' planes, the vectors, an expansion's
/// values (two planes), a signature's samples and the targets per chunk.
struct Shape {
    level: usize,
    planes: usize,
    m: usize,
    len: usize,
    samples: usize,
    chunk: usize,
    /// The box index of the locals' chunk 0, the window's start (Helmholtz CH8.1d).
    first: usize,
}

/// Step 1 of the level call (module documentation): S → F of each (slot, vector), slot i the
/// multipole of box `slot_source[i]`, into `strides` (one signature per `stride` values, index
/// slot · m + v), blocks of `BLOCK_BOXES` over the pool, each block's multipoles gathered into the
/// thread's scratch. A signature's bits depend on its multipole alone.
fn s2f_blocks<T: SimdScalar>(
    execution: &mut Execution<Scratch<T>>,
    form: &DiagonalLevel<T>,
    multipoles: &LevelSlice<'_, T>,
    slot_source: &[u32],
    shape: &Shape,
    strides: &mut [Complex<T>],
    stride: usize,
) {
    let &Shape {
        level,
        planes,
        m,
        len,
        ..
    } = shape;
    let mlen = planes * len / 2;
    execution.chunks(strides, stride * BLOCK_BOXES, |j, strides, scratch| {
        let DiagonalScratch {
            conversions: scratches,
            phi,
            gather,
            parts,
            ..
        } = scratch
            .diagonal
            .as_mut()
            .expect("the scratch has the diagonal form's buffers");
        let busy = Instant::now();
        let first = j * BLOCK_BOXES;
        let nb = strides.len() / stride;
        for i in 0..nb {
            let (slot, v) = ((first + i) / m, (first + i) % m);
            let multipole = multipoles.chunk(slot_source[slot] as usize);
            widen(
                &multipole[v * mlen..(v + 1) * mlen],
                planes,
                &mut gather[i * len..(i + 1) * len],
            );
        }
        let conversion = scratches[level]
            .as_mut()
            .expect("the scratch has the level's conversions");
        form.s2f_strides(
            &gather[..nb * len],
            strides,
            stride,
            conversion,
            &mut phi[level],
        );
        parts.s2f += busy.elapsed();
    });
}

/// Step 2 of the level call (module documentation): the targets by chunks of rows over the pool,
/// each chunk's accumulators zeroed and given its targets' diagonal pairs in row order (the source
/// box s's signature of vector v from `signature(s, v)`), F → R into the locals, then each target's
/// RCR pairs in row order.
#[allow(
    clippy::too_many_arguments,
    reason = "the level call's parts, split from it so that both signature stores share them"
)]
fn targets_pass<'s, T: SimdScalar + 's>(
    execution: &mut Execution<Scratch<T>>,
    kernel: &Kernel<T>,
    form: &DiagonalLevel<T>,
    multipoles: &LevelSlice<'_, T>,
    locals: &mut [T],
    (row_offsets, sources, offsets): (&[u32], &[u32], &[u16]),
    shape: &Shape,
    signature: impl Fn(usize, usize) -> &'s [Complex<T>] + Sync,
) {
    let &Shape {
        level,
        planes,
        m,
        len,
        samples,
        chunk,
        first,
    } = shape;
    let m2l = &form.m2l;
    let size = m * len;
    let row = |t: usize| row_offsets[t] as usize..row_offsets[t + 1] as usize;
    let has_diagonal = |t: usize| row(t).any(|g| m2l.has_offset(offsets[g] as usize));
    execution.chunks(locals, size * chunk, |j, block, scratch| {
        let super::Scratch {
            diagonal, tables, ..
        } = scratch;
        let DiagonalScratch {
            conversions: scratches,
            phi,
            accumulators,
            parts,
            ..
        } = diagonal
            .as_mut()
            .expect("the scratch has the diagonal form's buffers");
        let conversion = scratches[level]
            .as_mut()
            .expect("the scratch has the level's conversions");
        let (t0, n) = (first + j * chunk, block.len() / size);
        let busy = Instant::now();
        accumulators.relayout(samples, n * m);
        accumulators.zero();
        let mut diagonal_pairs = false;
        for i in 0..n {
            for g in row(t0 + i) {
                let d = offsets[g] as usize;
                if !m2l.has_offset(d) {
                    continue;
                }
                diagonal_pairs = true;
                let s = sources[g] as usize;
                for v in 0..m {
                    m2l.pair(d, signature(s, v), accumulators.signature_mut(i * m + v));
                }
            }
        }
        // F → R by runs of consecutive targets with a diagonal pair.
        let converted = Instant::now();
        if diagonal_pairs {
            parts.pairs += converted - busy;
        }
        let mut i = 0;
        while i < n {
            if !has_diagonal(t0 + i) {
                i += 1;
                continue;
            }
            let mut end = i + 1;
            while end < n && has_diagonal(t0 + end) {
                end += 1;
            }
            form.f2r_from(
                accumulators,
                i * m,
                &mut block[i * size..end * size],
                conversion,
                &mut phi[level],
            );
            i = end;
        }
        if diagonal_pairs {
            parts.f2r += converted.elapsed();
        }
        // The RCR pairs, each target's in row order.
        let rcr = Instant::now();
        let mut rcr_pairs = false;
        for (i, local) in block.chunks_exact_mut(size).enumerate() {
            for g in row(t0 + i) {
                let d = offsets[g] as usize;
                if m2l.has_offset(d) {
                    continue;
                }
                rcr_pairs = true;
                kernel.tables.m2l(
                    level,
                    d,
                    multipoles.chunk(sources[g] as usize),
                    planes,
                    local,
                    m,
                    tables,
                );
            }
        }
        if rcr_pairs {
            parts.rcr += rcr.elapsed();
        }
    });
}

impl<T: SimdScalar> HelmholtzOperator<T> {
    /// The M2L level call of a level with the diagonal form's tables (module documentation,
    /// "The level call").
    pub(super) fn diagonal_m2l(&mut self, batch: M2l<'_, T>) {
        let threads = match (&self.execution.pool, self.execution.serial) {
            (Some(_), false) => self.execution.scratch.len(),
            _ => 1,
        };
        let M2l {
            level,
            pairs,
            multipoles,
            mut locals,
            ..
        } = batch;
        let kernel = &self.kernel;
        let form = kernel
            .diagonal_level(level)
            .expect("a diagonal level has tables");
        let (m2l, conversions) = (&form.m2l, &form.conversions);
        let (planes, m) = (
            kernel.densities.multipole_planes(),
            kernel.densities.vectors(),
        );
        let (len, samples) = (conversions.expansion_len(), conversions.samples());
        let size = locals.size();
        assert_eq!(size, m * len, "a local is m expansions of two planes");
        let (row_offsets, sources, offsets) =
            (pairs.row_offsets(), pairs.sources(), pairs.groups());
        let buffer = &mut self.diagonal_buffer;

        // 1. The pairs' counts; with the node's signatures (Helmholtz CH8.0c2a) the slots are the
        // node's, else this rank's, in ascending box index.
        let nboxes = multipoles.len();
        let (mut diagonal_pairs, mut rcr_pairs) = (0, 0);
        for &d in offsets {
            if m2l.has_offset(d as usize) {
                diagonal_pairs += 1;
            } else {
                rcr_pairs += 1;
            }
        }
        {
            let counts = &mut buffer.counts;
            counts.level_calls[level] += 1;
            counts.diagonal_pairs[level] += diagonal_pairs;
            counts.rcr_pairs[level] += rcr_pairs;
        }
        let rows = row_offsets.len() - 1;
        let chunk = kernel
            .diagonal_settings
            .chunk
            .unwrap_or_else(|| diagonal_chunk_targets(rows, threads))
            .max(1);
        let row = |t: usize| row_offsets[t] as usize..row_offsets[t + 1] as usize;
        let has_diagonal = |t: usize| row(t).any(|g| m2l.has_offset(offsets[g] as usize));
        buffer.counts.back[level] += (0..rows).filter(|&t| has_diagonal(t)).count() * m;
        let shape = Shape {
            level,
            planes,
            m,
            len,
            samples,
            chunk,
            first: locals.first(),
        };
        let pairs = (row_offsets, sources, offsets);
        let execution = &mut self.execution;
        if let Some(node) = self
            .node_signatures
            .as_mut()
            .filter(|n| n.level(level).is_some())
        {
            // 2. S → F of this rank's share into its segment of the node's buffer, a collective
            // write over the node; then 3. the targets, reading the node's signatures.
            let clock = Instant::now();
            let mut busy = Duration::ZERO;
            let mut share = 0;
            node.write_level(level, &mut |signatures, own| {
                let started = Instant::now();
                share = signatures.share.len();
                let stride = signatures.stride;
                let strides = &mut own[..share * m * stride];
                if !strides.is_empty() {
                    s2f_blocks(
                        execution,
                        form,
                        &multipoles,
                        &signatures.share,
                        &shape,
                        strides,
                        stride,
                    );
                }
                busy = started.elapsed();
            });
            let wall = clock.elapsed();
            buffer.counts.signatures[level] += share * m;
            buffer.times[level].signatures += wall;
            buffer.times[level].barriers += wall.saturating_sub(busy);
            let clock = Instant::now();
            node.read_level(level, &mut |signatures, values| {
                let (at, stride) = (&signatures.at, signatures.stride);
                targets_pass(
                    execution,
                    kernel,
                    form,
                    &multipoles,
                    locals.as_mut_slice(),
                    pairs,
                    &shape,
                    |s, v| &values[at[s] + v * stride..][..samples],
                );
            });
            buffer.times[level].targets += clock.elapsed();
        } else {
            // Grown at the first level call of the largest level (its boxes are the plan's, own
            // and ghost, which the operator is not given), then reused.
            let map = &mut buffer.slots;
            debug_assert_eq!(map.len(), 0, "the last level call forgot its slots");
            map.reserve(nboxes, nboxes);
            for (&s, &d) in sources.iter().zip(offsets) {
                if m2l.has_offset(d as usize) {
                    map.insert(s, nboxes);
                }
            }
            map.sort();
            let slots = map.len();
            buffer.counts.signatures[level] += slots * m;

            // 2. S → F of every (slot, vector), blocks over the pool.
            if !buffer
                .signatures
                .as_ref()
                .is_some_and(|s| s.fits(samples, slots * m))
            {
                // Not sized for this level (no source counts given): grown here, once for the
                // largest level met.
                buffer.signatures = Some(Signatures::new(samples, slots * m));
            }
            buffer.budget.record(buffer.bytes());
            let signatures = buffer
                .signatures
                .as_mut()
                .expect("the signatures are sized");
            signatures.relayout(samples, slots * m);
            let stride = signatures.stride();
            if slots > 0 {
                let clock = Instant::now();
                s2f_blocks(
                    execution,
                    form,
                    &multipoles,
                    buffer.slots.sources(),
                    &shape,
                    signatures.strides_mut(),
                    stride,
                );
                buffer.times[level].signatures += clock.elapsed();
            }

            // 3. The targets by chunks of rows: the diagonal pairs, F → R, the RCR pairs.
            let signatures = &*signatures;
            let slot_of = buffer.slots.slots();
            let clock = Instant::now();
            targets_pass(
                execution,
                kernel,
                form,
                &multipoles,
                locals.as_mut_slice(),
                pairs,
                &shape,
                |s, v| signatures.signature(slot_of[s] as usize * m + v),
            );
            buffer.times[level].targets += clock.elapsed();
            buffer.slots.clear();
        }
        // Every thread's parts, into the level's times.
        let times = &mut buffer.times[level];
        for set in &mut self.execution.scratch {
            let set = set.get_mut().unwrap_or_else(PoisonError::into_inner);
            if let Some(diagonal) = set.diagonal.as_mut() {
                times.add_parts(&core::mem::take(&mut diagonal.parts));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::operator::Isa;

    /// The uniform level: 189 V offsets per child, every class present, and each class's
    /// pairs over the 8 children by position: an offset with |d_k| = 3 along an axis lies in
    /// the V list of one child in two along it, one with |d_k| ≤ 2 in that of both.
    #[test]
    fn the_uniform_level() {
        let shape = DiagonalShape::uniform();
        assert_eq!(shape.targets, 8);
        assert_eq!(shape.pairs(), 8 * 189);
        let mut expected = [0u64; CLASS_COUNT];
        for (offset, d) in m2l_offsets().iter().enumerate() {
            let children: u64 = d
                .iter()
                .map(|&x| if x.abs() == 3 { 1 } else { 2 })
                .product();
            expected[offset_class(offset)] += children;
        }
        assert_eq!(shape.class_pairs, expected);
        assert!(shape.class_pairs.iter().all(|&n| n > 0));
        // Class 0, (0, 0, 2), holds the two offsets (0, 0, ±2), each in every child's list.
        assert_eq!(shape.class_pairs[0], 2 * 8);
    }

    /// The model by hand, and its two decisions.
    #[test]
    fn the_model_by_hand() {
        let costs = DiagonalCosts {
            s2f: [1.0, 0.0],
            f2r: [0.0, 1.0],
            pair: [2.0, 0.0],
            rotation: [0.0, 3.0],
            plane_wave: [5.0, 0.0],
        };
        let mut shape = DiagonalShape {
            targets: 10,
            ..DiagonalShape::default()
        };
        shape.class_pairs[0] = 7;
        shape.class_pairs[5] = 3;
        // p = 1: q = 2, q² = 4, q³ = 8.
        let boxes = 10.0 * (4.0 + 8.0);
        assert_eq!(
            costs.diagonal_level(1, &shape, &[0]),
            boxes + 7.0 * 8.0 + 3.0 * 24.0
        );
        assert_eq!(costs.diagonal_level(1, &shape, &[]), boxes + 10.0 * 24.0);
        assert_eq!(costs.rcr_level(1, &shape), 240.0);
        assert_eq!(costs.plane_wave_level(1, &shape), 200.0);
        // The waves' source pass per source box a rank computes (Helmholtz CH4.3f): sources 0 read
        // as the targets; three times the targets' sources, 200 × (3σ + 1 − σ).
        let ghosts = DiagonalShape {
            sources: 30,
            ..shape
        };
        let expected = 200.0 * (3.0 * PLANE_WAVE_SOURCE_SHARE + 1.0 - PLANE_WAVE_SOURCE_SHARE);
        assert!((costs.plane_wave_level(1, &ghosts) - expected).abs() <= 1e-12 * expected);
        let same = DiagonalShape {
            sources: 10,
            ..shape
        };
        assert_eq!(costs.plane_wave_level(1, &same), 200.0);
        assert_eq!((shape.wave_sources(), ghosts.wave_sources()), (10, 30));
        // 120 + 56 + 72 = 248 against RCR's 240: RCR; with every pair diagonal, 200: diagonal.
        assert!(!diagonal_beats_rcr(&costs, 1, &shape, &[0]));
        assert!(diagonal_beats_rcr(&costs, 1, &shape, &[0, 5]));
        assert!(!diagonal_beats_rcr(&costs, 1, &shape, &[]));
        assert_eq!(
            DiagonalCosts::from_array(costs.to_array()),
            costs,
            "the constants' order"
        );
        // The waves cost per box and the form per pair: the order turns on the pairs per box.
        // 10 boxes at 5 + 1 each and 2 per pair against the waves' 20 per box: 60 + 2n < 200
        // for n < 70 pairs.
        let mut sparse = DiagonalShape {
            targets: 10,
            ..DiagonalShape::default()
        };
        sparse.class_pairs[0] = 60;
        let mut dense = sparse;
        dense.class_pairs[0] = 80;
        let waves = DiagonalCosts {
            s2f: [1.25, 0.0],
            f2r: [0.0, 0.125],
            pair: [0.5, 0.0],
            ..costs
        };
        assert_eq!(waves.plane_wave_level(1, &sparse), 200.0);
        assert!(diagonal_beats_plane_waves(&waves, 1, 1, &sparse, &[0]));
        assert!(!diagonal_beats_plane_waves(&waves, 1, 1, &dense, &[0]));
        assert!(!diagonal_beats_plane_waves(&waves, 1, 1, &sparse, &[]));
    }

    /// The time rule's choice on a level with waves (Helmholtz CH4.3b2a), by hand: the waves
    /// unless the form beats them, then the cheaper of the form and RCR; RCR never against the
    /// waves alone.
    #[test]
    fn the_choice_on_a_level_with_waves_by_hand() {
        use WaveLevelChoice::{Diagonal, PlaneWave, Rotation};
        // p = 1: q² = 4, q³ = 8. 10 boxes at 5 + 1 each and 2 per pair; the waves 20 per box.
        let costs = DiagonalCosts {
            s2f: [1.25, 0.0],
            f2r: [0.0, 0.125],
            pair: [0.5, 0.0],
            rotation: [0.0, 3.0],
            plane_wave: [5.0, 0.0],
        };
        let shape = |pairs: u64| {
            let mut shape = DiagonalShape {
                targets: 10,
                ..DiagonalShape::default()
            };
            shape.class_pairs[0] = pairs;
            shape
        };
        let (sparse, dense) = (shape(60), shape(80));
        // The form 180 against the waves' 200 and RCR's 1,440; 220 against 200 and 1,920.
        assert_eq!(wave_level_choice(&costs, 1, &sparse, &[0]), Diagonal);
        assert_eq!(wave_level_choice(&costs, 1, &dense, &[0]), PlaneWave);
        assert_eq!(wave_level_choice(&costs, 1, &sparse, &[]), PlaneWave);
        // RCR at 0.8 per pair: 48 on the sparse level, below the form's 180, which beats the
        // waves: RCR. Without classes the form does not beat the waves: the waves, although RCR
        // is the cheaper.
        let cheap = DiagonalCosts {
            rotation: [0.0, 0.1],
            ..costs
        };
        assert_eq!(wave_level_choice(&cheap, 1, &sparse, &[0]), Rotation);
        assert_eq!(wave_level_choice(&cheap, 1, &sparse, &[]), PlaneWave);
        assert_eq!(wave_level_choice(&cheap, 1, &dense, &[0]), PlaneWave);
        // The form tied with the waves keeps the waves: 10 × 20 = 200 and 60 + 140 = 200.
        let tie = DiagonalCosts {
            pair: [7.0 / 12.0, 0.0],
            ..costs
        };
        assert_eq!(tie.diagonal_level(1, &sparse, &[0]), 200.0);
        assert_eq!(wave_level_choice(&tie, 1, &sparse, &[0]), PlaneWave);
        // The form and RCR tied below the waves: RCR (as `diagonal_beats_rcr`). The form
        // 60 + 60 n, RCR 8 × 0.5 × 60 = 240 at n = 3: equal.
        let even = DiagonalCosts {
            pair: [0.75, 0.0],
            rotation: [0.0, 0.5],
            plane_wave: [100.0, 0.0],
            ..costs
        };
        assert_eq!(
            even.diagonal_level(1, &sparse, &[0]),
            even.rcr_level(1, &sparse)
        );
        assert_eq!(wave_level_choice(&even, 1, &sparse, &[0]), Rotation);
    }

    /// The per-class crossover (proposal §10 CH4.3): on both machine classes the diagonal pair
    /// costs less than RCR's at every degree of the high-frequency range, so once a level pays
    /// its conversions every class that passes the bound is faster diagonal, and the time
    /// rule decides per level.
    #[test]
    fn the_pair_against_rcrs_at_every_degree() {
        for (isa, costs) in [
            (Isa::Avx512, DIAGONAL_COSTS_X86),
            (Isa::Neon, DIAGONAL_COSTS_NEON),
        ] {
            assert_eq!(diagonal_costs(isa), costs);
            for p in 4..=256 {
                let ratio =
                    DiagonalCosts::unit(costs.pair, p) / DiagonalCosts::unit(costs.rotation, p);
                assert!(ratio < 1.0, "{isa:?} p = {p}: {ratio}");
            }
        }
        assert_eq!(diagonal_costs(Isa::Avx2), DIAGONAL_COSTS_X86);
        assert_eq!(diagonal_costs(Isa::Scalar), DIAGONAL_COSTS_X86);
    }
}

/// The φ step by FFT (rustfft, Helmholtz CH4.6a1; FFTW, CH4.6b) against the product, and a box's
/// bits under it: every test runs each back end the build has.
///
/// Error measure: the largest absolute difference of a signature sample (S → F) or local value
/// (F → R) over the largest absolute value of the product's result, within `PHI_BOUND` u of the
/// precision. A box in a batch, at any position and on any thread, against the box alone: bit
/// for bit (`to_bits`).
#[cfg(all(test, any(feature = "rustfft", feature = "fftw")))]
mod phi_tests {
    use super::*;
    use rayon::prelude::*;

    /// The bound in u; the measured worst is printed.
    const PHI_BOUND: f64 = 256.0;

    /// A box converted alone: its signature's bits, and its local's.
    type Alone = (Vec<(u64, u64)>, Vec<u64>);

    fn values<T: SimdScalar>(count: usize, seed: u64) -> Vec<T> {
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        (0..count)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                T::from_f64((state >> 11) as f64 / (1u64 << 52) as f64 - 1.0)
            })
            .collect()
    }

    fn largest(values: impl Iterator<Item = f64>) -> f64 {
        values.fold(0.0, f64::max)
    }

    /// The FFT back ends of this build.
    #[allow(
        clippy::vec_init_then_push,
        reason = "each push is behind its own feature"
    )]
    fn steps() -> Vec<HelmholtzPhiStep> {
        let mut steps = Vec::new();
        #[cfg(feature = "rustfft")]
        steps.push(HelmholtzPhiStep::RustFft);
        #[cfg(feature = "fftw")]
        steps.push(HelmholtzPhiStep::Fftw);
        steps
    }

    fn plans<T: SimdScalar>(
        step: HelmholtzPhiStep,
        conversions: &Conversions<T>,
    ) -> Box<dyn PhiTransform<T>> {
        phi::transform::<T>(step, conversions.azimuths(), rings_of(conversions))
            .expect("an FFT back end's plans")
    }

    /// S → F and F → R of `boxes` boxes by `step` against the product; returns the worst errors
    /// in u.
    fn against_the_product<T: SimdScalar>(
        step: HelmholtzPhiStep,
        p: usize,
        scale: f64,
        boxes: usize,
    ) -> (f64, f64) {
        let conversions = Conversions::<T>::new(p, scale);
        let fft = plans(step, &conversions);
        let mut conversion = ConversionScratch::new(&conversions);
        let mut scratch = vec![Complex::new(T::zero(), T::zero()); fft.scratch_len()];
        let (len, samples) = (conversions.expansion_len(), conversions.samples());
        let stride = Signatures::<T>::stride_for(samples);
        let zero = Complex::new(T::zero(), T::zero());
        let u = T::epsilon().to_f64();

        let multipoles = values::<T>(boxes * len, p as u64 + 1);
        let (mut product, mut fast) = (vec![zero; boxes * stride], vec![zero; boxes * stride]);
        s2f_by(
            &conversions,
            None,
            &multipoles,
            &mut product,
            stride,
            &mut conversion,
            &mut scratch,
        );
        s2f_by(
            &conversions,
            Some(&*fft),
            &multipoles,
            &mut fast,
            stride,
            &mut conversion,
            &mut scratch,
        );
        let mut s2f_worst = 0.0f64;
        for b in 0..boxes {
            let (e, f) = (
                &product[b * stride..][..samples],
                &fast[b * stride..][..samples],
            );
            let scale = largest(e.iter().map(|z| z.norm().to_f64()));
            let error = largest(e.iter().zip(f).map(|(a, b)| (a - b).norm().to_f64()));
            s2f_worst = s2f_worst.max(error / (u * scale));
        }

        let signatures = values::<T>(2 * boxes * stride, p as u64 + 2);
        let mut strides: Vec<Complex<T>> = signatures
            .as_chunks::<2>()
            .0
            .iter()
            .map(|&[re, im]| Complex::new(re, im))
            .collect();
        let start = values::<T>(boxes * len, p as u64 + 3);
        let (mut expected, mut got) = (start.clone(), start);
        let mut copy = strides.clone();
        f2r_by(
            &conversions,
            None,
            &mut copy,
            stride,
            &mut expected,
            &mut conversion,
            &mut scratch,
        );
        f2r_by(
            &conversions,
            Some(&*fft),
            &mut strides,
            stride,
            &mut got,
            &mut conversion,
            &mut scratch,
        );
        let scale = largest(expected.iter().map(|v| v.abs().to_f64()));
        let f2r_worst = largest(
            expected
                .iter()
                .zip(&got)
                .map(|(a, b)| (*a - *b).abs().to_f64()),
        ) / (u * scale);
        (s2f_worst, f2r_worst)
    }

    fn check<T: SimdScalar>(degrees: &[usize]) {
        for step in steps() {
            for &p in degrees {
                for scale in [1.0, 0.61] {
                    let (s2f, f2r) = against_the_product::<T>(step, p, scale, 5);
                    println!(
                        "{step} against the product, {} p = {p} s = {scale}: S → F {s2f:.1} u, F → R {f2r:.1} u",
                        core::any::type_name::<T>()
                    );
                    assert!(s2f <= PHI_BOUND, "{step} S → F p {p}: {s2f:.1} u");
                    assert!(f2r <= PHI_BOUND, "{step} F → R p {p}: {f2r:.1} u");
                }
            }
        }
    }

    #[test]
    fn the_fft_against_the_product() {
        check::<f64>(&[0, 1, 2, 6, 12, 24]);
        check::<f32>(&[6, 12]);
    }

    #[test]
    #[ignore = "large degrees: run in release"]
    fn the_fft_against_the_product_at_large_degrees() {
        check::<f64>(&[41, 72, 131, 245]);
        check::<f32>(&[41, 72]);
    }

    /// A box's samples at every element offset of a larger buffer (0 to 7: every alignment the
    /// signature buffer can give a box, f64 and f32), with the thread's scratch at the same offset,
    /// transform to the same bits: neither buffer's alignment reaches the plan (FFTW runs on the aligned window of the scratch,
    /// Helmholtz CH4.6b; rustfft has no alignment classes).
    #[test]
    fn a_box_has_the_same_bits_at_every_offset() {
        fn at_offsets<T: SimdScalar>(step: HelmholtzPhiStep) {
            let conversions = Conversions::<T>::new(7, 1.0);
            let fft = plans(step, &conversions);
            let samples = conversions.samples();
            let input: Vec<Complex<T>> = values::<T>(2 * samples, 3)
                .as_chunks::<2>()
                .0
                .iter()
                .map(|&[re, im]| Complex::new(re, im))
                .collect();
            let zero = Complex::new(T::zero(), T::zero());
            // The scratch slides too, so FFTW's search for its aligned window takes every branch.
            let mut scratch = vec![zero; fft.scratch_len() + 8];
            let bits = |z: &[Complex<T>]| -> Vec<(u64, u64)> {
                z.iter()
                    .map(|z| (z.re.to_f64().to_bits(), z.im.to_f64().to_bits()))
                    .collect()
            };
            type Bits = Vec<(u64, u64)>;
            let mut first: Option<(Bits, Bits)> = None;
            for offset in 0..8 {
                let mut buffer = vec![zero; samples + 8];
                buffer[offset..offset + samples].copy_from_slice(&input);
                let scratch = &mut scratch[offset..offset + fft.scratch_len()];
                fft.synthesis(&mut buffer[offset..offset + samples], scratch);
                let synthesis = bits(&buffer[offset..offset + samples]);
                fft.analysis(&mut buffer[offset..offset + samples], scratch);
                let analysis = bits(&buffer[offset..offset + samples]);
                match &first {
                    None => first = Some((synthesis, analysis)),
                    Some((s, a)) => {
                        assert_eq!(&synthesis, s, "{step} synthesis at offset {offset}");
                        assert_eq!(&analysis, a, "{step} analysis at offset {offset}");
                    }
                }
            }
        }
        for step in steps() {
            at_offsets::<f64>(step);
            at_offsets::<f32>(step);
        }
    }

    /// A box's signature and local by each FFT back end in batches of 1, 2, 7 and 33 at every
    /// position and on pools of 1, 2 and 4 threads (a scratch per worker), bit for bit the box
    /// alone.
    #[test]
    fn a_box_has_the_same_bits_in_every_batch_and_thread() {
        for step in steps() {
            same_bits_in_every_batch_and_thread(step);
        }
    }

    fn same_bits_in_every_batch_and_thread(step: HelmholtzPhiStep) {
        let p = 11;
        let conversions = Conversions::<f64>::new(p, 1.0);
        let fft = plans(step, &conversions);
        let (len, samples) = (conversions.expansion_len(), conversions.samples());
        let stride = Signatures::<f64>::stride_for(samples);
        let zero = Complex::new(0.0, 0.0);
        let total = 33;
        let multipoles = values::<f64>(total * len, 7);
        let starts = values::<f64>(total * len, 9);
        let bits = |z: &[Complex<f64>]| -> Vec<(u64, u64)> {
            z.iter().map(|z| (z.re.to_bits(), z.im.to_bits())).collect()
        };
        // Each box alone: its signature, and its local from that signature.
        let mut conversion = ConversionScratch::new(&conversions);
        let mut scratch = vec![zero; fft.scratch_len()];
        let alone: Vec<Alone> = (0..total)
            .map(|b| {
                let mut signature = vec![zero; stride];
                s2f_by(
                    &conversions,
                    Some(&*fft),
                    &multipoles[b * len..(b + 1) * len],
                    &mut signature,
                    stride,
                    &mut conversion,
                    &mut scratch,
                );
                let kept = bits(&signature[..samples]);
                let mut local = starts[b * len..(b + 1) * len].to_vec();
                f2r_by(
                    &conversions,
                    Some(&*fft),
                    &mut signature,
                    stride,
                    &mut local,
                    &mut conversion,
                    &mut scratch,
                );
                (kept, local.iter().map(|v| v.to_bits()).collect())
            })
            .collect();
        for batch in [1, 2, 7, 33] {
            for threads in [1, 2, 4] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .expect("a pool");
                let mut signatures = vec![zero; total * stride];
                let mut locals = starts.clone();
                pool.install(|| {
                    signatures
                        .par_chunks_mut(batch * stride)
                        .zip(multipoles.par_chunks(batch * len))
                        .zip(locals.par_chunks_mut(batch * len))
                        .for_each_init(
                            || {
                                (
                                    ConversionScratch::new(&conversions),
                                    vec![zero; fft.scratch_len()],
                                )
                            },
                            |(conversion, scratch), ((strides, expansions), locals)| {
                                s2f_by(
                                    &conversions,
                                    Some(&*fft),
                                    expansions,
                                    strides,
                                    stride,
                                    conversion,
                                    scratch,
                                );
                                f2r_by(
                                    &conversions,
                                    Some(&*fft),
                                    strides,
                                    stride,
                                    locals,
                                    conversion,
                                    scratch,
                                );
                            },
                        );
                });
                // The signatures were transformed in place by F → R; the locals are checked.
                for (b, (_, local)) in alone.iter().enumerate() {
                    assert!(
                        locals[b * len..(b + 1) * len]
                            .iter()
                            .map(|v| v.to_bits())
                            .eq(local.iter().copied()),
                        "{step} F → R box {b}, batch {batch}, {threads} threads"
                    );
                }
            }
        }
        // S → F in batches against the box alone (before F → R transforms the samples).
        for batch in [1, 2, 7, 33] {
            for threads in [1, 2, 4] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .expect("a pool");
                let mut signatures = vec![zero; total * stride];
                pool.install(|| {
                    signatures
                        .par_chunks_mut(batch * stride)
                        .zip(multipoles.par_chunks(batch * len))
                        .for_each_init(
                            || {
                                (
                                    ConversionScratch::new(&conversions),
                                    vec![zero; fft.scratch_len()],
                                )
                            },
                            |(conversion, scratch), (strides, expansions)| {
                                s2f_by(
                                    &conversions,
                                    Some(&*fft),
                                    expansions,
                                    strides,
                                    stride,
                                    conversion,
                                    scratch,
                                );
                            },
                        );
                });
                for (b, (kept, _)) in alone.iter().enumerate() {
                    assert_eq!(
                        &bits(&signatures[b * stride..][..samples]),
                        kept,
                        "{step} S → F box {b}, batch {batch}, {threads} threads"
                    );
                }
            }
        }
    }

    /// The FFT's distance from the product is the diagonal form's own rounding: on a pair of
    /// boxes (P2M of 40 charges, the pair at a V offset, L2P at 40 points of the target box, all
    /// `tetraleaf_ref`'s), each FFT back end's potentials lie within `SENSITIVITY_FACTOR` times the larger
    /// distance of the product's when its signature F or its accumulator G is perturbed by 1 u
    /// of its largest sample (random signs), from k a = 10 down to 0.3, where the form's
    /// low-frequency conditioning turns 1 u into up to 10⁻¹ (pairs the rule never takes; the
    /// product's distance from the direct sum is printed beside).
    #[test]
    fn the_fft_within_the_forms_own_rounding() {
        for step in steps() {
            within_the_forms_own_rounding(step);
        }
    }

    fn within_the_forms_own_rounding(step: HelmholtzPhiStep) {
        use tetraleaf_ref::Frame;
        use tetraleaf_ref::helmholtz::{Workspace, leaf};
        use tetraleaf_tables::geometry::m2l_offsets;
        use tetraleaf_tables::parts::Serial;
        const SENSITIVITY_FACTOR: f64 = 8.0;
        let zero = Complex::new(0.0, 0.0);
        let n = 40;
        let points = |seed: u64, centre: [f64; 3]| -> Vec<[f64; 3]> {
            let u = values::<f64>(3 * n, seed);
            (0..n)
                .map(|i| {
                    [
                        centre[0] + u[3 * i],
                        centre[1] + u[3 * i + 1],
                        centre[2] + u[3 * i + 2],
                    ]
                })
                .collect()
        };
        let sources = points(5, [0.0; 3]);
        let q = values::<f64>(2 * n, 7);
        let charges: Vec<Complex<f64>> = (0..n)
            .map(|i| Complex::new(q[2 * i], q[2 * i + 1]))
            .collect();
        let norm = |a: &[Complex<f64>]| a.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        let distance = |a: &[Complex<f64>], b: &[Complex<f64>]| {
            a.iter()
                .zip(b)
                .map(|(x, y)| (x - y).norm_sqr())
                .sum::<f64>()
                .sqrt()
                / norm(b)
        };
        let perturb = |values_: &mut [Complex<f64>], seed: u64| {
            let big = largest(values_.iter().map(|z| z.norm()));
            let noise = values::<f64>(2 * values_.len(), seed);
            for (i, z) in values_.iter_mut().enumerate() {
                *z += Complex::new(noise[2 * i], noise[2 * i + 1]) * (f64::EPSILON * big);
            }
        };
        let cases = if cfg!(debug_assertions) {
            vec![(12usize, 2.5f64, 0.05), (9, 0.6, 0.0)]
        } else {
            vec![
                (20, 10.0, 0.0),
                (12, 2.5, 0.05),
                (10, 1.25, 0.05),
                (9, 0.6, 0.0),
                (8, 0.3, 0.0),
            ]
        };
        for (p, ka, eta) in cases {
            let k = Complex::new(ka, eta * ka);
            let level = Level::new(k, 1.0);
            let conversions = Conversions::<f64>::new(p, level.scale());
            let all: Vec<usize> = (0..CLASS_COUNT).collect();
            let m2l = DiagonalM2l::<f64>::build(p, k, &all, TransferBuild::Direct, &Serial, None);
            let fft = plans(step, &conversions);
            let mut conversion = ConversionScratch::new(&conversions);
            let mut scratch = vec![zero; fft.scratch_len()];
            let (len, samples) = (conversions.expansion_len(), conversions.samples());
            let stride = Signatures::<f64>::stride_for(samples);
            let mut ws = Workspace::<f64>::new(p);
            let mut multipole = vec![0.0; len];
            let origin = Frame::new([0.0; 3], 1.0);
            leaf::p2m(
                p,
                &level,
                &origin,
                &sources,
                &charges,
                &mut ws,
                &mut multipole,
            );
            for offset in [0usize, 157, 315] {
                let d = m2l_offsets()[offset];
                let centre = d.map(|x| 2.0 * x as f64);
                let targets = points(11, centre);
                let direct: Vec<Complex<f64>> = targets
                    .iter()
                    .map(|x| {
                        sources
                            .iter()
                            .zip(&charges)
                            .map(|(y, q)| {
                                let r = (0..3).map(|a| (x[a] - y[a]).powi(2)).sum::<f64>().sqrt();
                                *q * (Complex::new(0.0, 1.0) * k * r).exp() / r
                            })
                            .sum()
                    })
                    .collect();
                // 0 the product, 1 the FFT, 2 the product with G perturbed, 3 with F perturbed.
                let potentials: Vec<Vec<Complex<f64>>> = (0..4)
                    .map(|variant| {
                        let by = (variant == 1).then_some(&*fft);
                        let mut f = vec![zero; stride];
                        s2f_by(
                            &conversions,
                            by,
                            &multipole,
                            &mut f,
                            stride,
                            &mut conversion,
                            &mut scratch,
                        );
                        if variant == 3 {
                            perturb(&mut f[..samples], 99);
                        }
                        let mut g = vec![zero; stride];
                        m2l.pair(offset, &f[..samples], &mut g[..samples]);
                        if variant == 2 {
                            perturb(&mut g[..samples], 98);
                        }
                        let mut local = vec![0.0; len];
                        f2r_by(
                            &conversions,
                            by,
                            &mut g,
                            stride,
                            &mut local,
                            &mut conversion,
                            &mut scratch,
                        );
                        let mut phi = vec![zero; n];
                        let frame = Frame::new(centre, 1.0);
                        leaf::l2p(p, &level, &frame, &local, &targets, &mut ws, &mut phi, None);
                        phi
                    })
                    .collect();
                let fft_distance = distance(&potentials[1], &potentials[0]);
                let sensitivity = distance(&potentials[2], &potentials[0])
                    .max(distance(&potentials[3], &potentials[0]));
                println!(
                    "p {p}, k a {ka} (η {eta}), offset {d:?}: {step} {fft_distance:.2e} from the \
                     product, the product's 1 u sensitivity {sensitivity:.2e}, the product {:.2e} \
                     from the direct sum",
                    distance(&potentials[0], &direct)
                );
                assert!(
                    fft_distance <= SENSITIVITY_FACTOR * sensitivity,
                    "p {p}, k a {ka}, offset {d:?}: {step} {fft_distance:.2e}, the product's \
                     sensitivity {sensitivity:.2e}"
                );
            }
        }
    }
}
