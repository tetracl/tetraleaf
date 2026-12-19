//! The Helmholtz harness's one settings parser (Helmholtz CHA.5d): the flags that the examples
//! `helmholtz_accuracy`, `helmholtz_boxes` and `helmholtz_fmm3d` share, parsed once, and the
//! [`Case`] they describe.
//!
//! [`HarnessFlags::parse`] reads a command line in one pass. A flag the example names as its own
//! (with its arity, [`Arity`]) is left to it, in order ([`OwnFlag`]); every other flag is one of
//! the shared set below, parsed by its type's `FromStr` (the Helmholtz setting enums', Helmholtz
//! CHA.5d) or by this module's words, or an error that names it ([`FlagError`]). A flag named
//! twice keeps its last value, as before.
//!
//! [`HarnessFlags::case`] is the base case ([`Case::new`], or [`Case::defaults`] under
//! `--settings defaults`) with every named setting applied; a setting not named keeps the base
//! case's value, so the examples hold no default of their own for a [`Case`] field. A flag that
//! takes a list (marked "list" below) runs each value in `helmholtz_accuracy` (its sweeps, through
//! [`sweep`]); the examples that run one setting per launch refuse a list there
//! ([`HarnessFlags::single`]) but where they sweep it themselves (`--eps`, `helmholtz_boxes`'
//! `--pruning`). [`HarnessFlags::case`] applies a list's first value.
//!
//! The shared flags and their words (each the example's before CHA.5d; "MB" and "MiB" are
//! 2²⁰ bytes):
//!
//! | Flag | Words | `Case` field |
//! | --- | --- | --- |
//! | `--workload` | `w1`, `w2`, `w3` (ten points per wavelength), `w1:<n>`, `w2:<n>[x<r>]`, `w3:<n>`, `w4-<distribution>:<n>` ([`Workload::from_name`]) | `workload` (by the example, at each kD) |
//! | `--kd`, `--kim` | Re kD, Im kD (list) | `k` (by the example) |
//! | `--eps` | tolerances in (0, 1), kept as given (list) | `degrees` (by the example) |
//! | `--degree` | one degree p on every level | `degrees` (by the example) |
//! | `--charges` | `real`, `complex` | `charges` |
//! | `--density` | `random`, `planewave`, `constant` | `density` |
//! | `--vectors` | m ≥ 1 | `vectors` |
//! | `--sources` | `charges`, `dipoles`, `both` | `sources` |
//! | `--moments` | `random`, `normal` | `moments` |
//! | `--samples` | n ≥ 1 | `samples` |
//! | `--no-gradients` | (a switch) | `gradients` |
//! | `--threads` | t ≥ 1 (list) | (the example's runs) |
//! | `--oracle-threads` | t ≥ 1 | (the example's oracle) |
//! | `--evaluations` | n ≥ 1 | `evaluations` |
//! | `--table-store` | MB | `table_store` (by the example: one store per launch) |
//! | `--node-memory` | ms ≥ 1 | `node_memory` |
//! | `--settings` | `harness` (the base [`Case::new`]), `defaults` ([`Case::defaults`]) | every field not named |
//! | `--rule` | [`RuleFlag`] | `degree_rule` |
//! | `--yukawa` | `c,c₂`: the rule's Yukawa term ([`YukawaTerm`]) | `degree_rule` |
//! | `--sparse-leaves` | `n,β[,g]` or `off`: the rule's factor on sparse trees ([`SparseLeaves`]; g its volume growth, Helmholtz CH2.3k) | `degree_rule` |
//! | `--complex` | `real`, `larger`, `tightened`, `scaled:c,c₂,F`, `norm:c,c₂,F,s,n` ([`ComplexDegrees`]) | `degree_rule` |
//! | `--p2p` | `auto`, `reference`, an ISA this machine runs (list) | `p2p` |
//! | `--leaves` | `kernel`, `reference` | `reference_leaves` |
//! | `--dense-budget` | MB | `dense_budget` |
//! | `--dense-node-budget`, `--diagonal-budget` | MB, `max` | `dense_node_budget`, `diagonal_budget` |
//! | `--plane-wave-budget` | MB, `whole` | `plane_wave_budget` |
//! | `--block-budget` | MB | `block_budget` |
//! | `--node-tables` | `auto`, `rank`, `node` | `node_tables` |
//! | `--signatures` | `rank`, `node` | `signatures_per_rank` |
//! | `--diagonal-fill` | `leader`, `node` | `diagonal_tables_by_leader` |
//! | `--work-cut` | `on`, `off` | `work_cut` |
//! | `--device-kind-sync` | `on`, `off` | `device_kind_sync` |
//! | `--wave-sources` | `targets`, `ranks` | `rank_wave_sources` |
//! | `--pruning-spacing` | `on`, `off` | `pruning_spacing` |
//! | `--wave-halving` | `on`, `off` | `wave_halving` |
//! | `--exchange-zeros` | `on`, `off` | `exchange_zeros` |
//! | `--top-bytes` | `off` (unbounded), `default` (the library's), `node:<MiB>` | `top_bytes` |
//! | `--routing` | `direct`, `tree`, `tree<F>` (F ≥ 2) | `routing` |
//! | `--global-assignment` | `shared`, `assigned`, `default` | `global_assignment` |
//! | `--multipole-buffers` | `per-level`, `shared`, `default` | `multipole_buffers` |
//! | `--batched-rows` | `auto`, `off`, a count of slices, `default` (the library's) | `batched_rows` |
//! | `--dipole-prices` | `measured`, `charges`, `default` | `dipole_prices` |
//! | `--precision` | `f64`, `f32` | `precision` |
//! | `--points-per-thread` | `off`, `default` (the library's), a count | `points_per_thread` |
//! | `--form-choice` | `machine`, `rules`, `build`, `build:<n>`, `decided`, `decided:<n>`, `matrices`, `matrices:<n>`, `default` (the library's) | `form_choice` |
//! | `--work-per-thread` | `off`, `machine`, seconds, `default` (the library's) | `work_per_thread` |
//! | `--wave-floor` | `kept`, a factor ≥ 1, `default` (the library's) | `wave_floor` |
//! | `--split` | `auto` (the library's), `parents`, `children` (list) | `plane_wave_split` |
//! | `--rcr-split` | `auto` (the library's), `boxes`, `pairs` (list) | `rcr_split` |
//! | `--diagonal` | `off`, `rule`, `auto`, a tolerance (list) | `diagonal` |
//! | `--diagonal-build` | `direct`, `interpolated` (list) | `diagonal_build` |
//! | `--phi-step` | `product`, `rustfft` (with the feature; list) | `phi_step` |
//! | `--diagonal-costs` | `machine` (the library's), `form`, `rcr` (list) | `diagonal_costs` |
//! | `--near-costs` | `machine`, `complex` (the complex path's constants of the P2P kernel's class; list) | `v_costs`, `wx_costs` |
//! | `--yukawa-v` | `before`, `chosen`, `predicted` (list) | `yukawa_v_price` |
//! | `--raise` | `rule` (the library's), `level`, `leaves`, `m2l` (list) | `plane_wave_raise` |
//! | `--term` | `on`, `off` (list) | `batched_term` |
//! | `--block` | `auto`, w ≥ 1 (list) | `m2l_block_targets` |
//! | `--empty-boxes` | `on`, `off` (list) | `empty_boxes` |
//! | `--near-v` | `off`, `cost`, n ≥ 0, `inf` (list) | `near_v` |
//! | `--near-wx` | `off`, `cost`, n ≥ 0, `inf` (list) | `near_wx` |
//! | `--v-after-plan` | `off`, `raised` (list) | `v_after_plan` |
//! | `--v-raised` | `pair`, `box` (list) | `v_raised_price` |
//! | `--pruning` | `off`, `default` (the library's), θ_D (list) | `pruning` |
//! | `--leaf-size` | `auto` (the library's), n ≥ 1 (list) | `max_points_per_leaf` |
//! | `--c-leaf` | `auto` (the library's), c > 0 (list) | `c_leaf` |
//!
//! Refused in the parse, as before: an ISA this machine lacks, `rustfft` without the feature, a
//! plane wave's density with real charges, dipoles with more than one vector. MPI-free.

use std::str::FromStr;
use std::time::Duration;

use tetraleaf_exec::fmm::MultipoleRouting;
use tetraleaf_exec::helmholtz::rules::{v_costs, wx_costs};
use tetraleaf_exec::helmholtz::{
    BatchedRows, ChargeKind, ComplexDegrees, ComplexTerm, DegreeRule, Degrees, DiagonalCosts,
    DipolePricing, FieldNorm, FormChoice, GlobalAssignment, HelmholtzDiagonal, HelmholtzPhiStep,
    MultipoleBuffers, NodeTables, PlaneWaveRaise, PlaneWaveSplit, PointsPerThread,
    PotentialDegrees, Pruning, RcrSplit, SourceType, SparseLeaves, TopBytes, TransferBuild,
    VAfterPlan, VNear, VRaisedPrice, WaveFloor, WorkPerThread, WxNear, YukawaTerm, YukawaVPrice,
};
use tetraleaf_exec::operator::{Isa, P2pChoice};

use crate::calibration::Precision;
use crate::helmholtz_accuracy::{Case, Density, FORM_COSTS, Moments, RCR_COSTS};
use crate::helmholtz_workloads::Workload;

/// Whether an example's own flag takes a value.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arity {
    /// A switch: the flag alone.
    Switch,
    /// The flag and the next word.
    Value,
}

/// A flag the example keeps, as given: its name and its value (`None` for a switch).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OwnFlag {
    /// The flag, with its dashes.
    pub name: String,
    /// The next word, for an [`Arity::Value`] flag.
    pub value: Option<String>,
}

impl OwnFlag {
    /// The value of an [`Arity::Value`] flag (empty for a switch).
    pub fn value(&self) -> &str {
        self.value.as_deref().unwrap_or("")
    }
}

/// Why a command line was refused.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FlagError {
    /// A flag that neither the shared set nor the example takes.
    Unknown(String),
    /// A word where a flag was expected.
    NotAFlag(String),
    /// A flag without its value at the end of the line.
    MissingValue(String),
    /// A value the flag does not take.
    Value {
        /// The flag.
        flag: String,
        /// The value given.
        value: String,
    },
    /// A list where the example runs one value.
    List(String),
    /// A flag the example does not take.
    Refused(String),
    /// Two settings that do not go together.
    Combination(&'static str),
}

impl std::fmt::Display for FlagError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Unknown(flag) => write!(f, "unknown flag `{flag}`"),
            Self::NotAFlag(word) => write!(f, "`{word}` is not a flag"),
            Self::MissingValue(flag) => write!(f, "`{flag}` needs a value"),
            Self::Value { flag, value } => write!(f, "`{flag} {value}`: not a value of the flag"),
            Self::List(flag) => write!(f, "`{flag}` takes one value here"),
            Self::Refused(flag) => write!(f, "`{flag}` is not an option of this example"),
            Self::Combination(why) => f.write_str(why),
        }
    }
}

impl std::error::Error for FlagError {}

/// The base of every setting not named (`--settings`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Base {
    /// [`Case::new`]: the harness's named settings, so that the earlier reports' runs repeat.
    #[default]
    Harness,
    /// [`Case::defaults`]: every setting the library's.
    Defaults,
}

/// `--rule`: the degree rule under a tolerance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RuleFlag {
    /// `calibrated`: the library's ([`DegreeRule::CALIBRATED`], with the builder's terms).
    Calibrated,
    /// `s7`: spike S7's per-level degree (`helmholtz_accuracy` alone).
    S7,
    /// A superseded rule by name (`ch3-3`, `ch4-3c2`, `ch4-3c3`, `ch4-8b`, `ch2-3d1`, `ch5-1b`,
    /// `ch5-4b`, `ch2-3h`: the default before Helmholtz CH2.3i, `ch2-3i`: the default before Helmholtz
    /// CH2.3k), a candidate of Helmholtz CH2.3h
    /// (`ch2-3h-plateau`, `ch2-3h-fieldnorm`, `ch2-3h-norm`),
    /// `potentials:<name>` (the named rule as a build without gradients reads it,
    /// `DegreeRule::for_outputs(false)`, for the box measure, which always builds with gradients;
    /// Helmholtz CH2.3h), or the constants `γ,α,β,C,a,b,d[,cap[,margin]]` (without a Yukawa or complex
    /// term).
    Rule(DegreeRule),
}

/// Parses the words of [`RuleFlag`].
impl FromStr for RuleFlag {
    type Err = ();

    fn from_str(s: &str) -> Result<Self, ()> {
        let named = |rule| Ok(Self::Rule(rule));
        match s {
            "calibrated" => Ok(Self::Calibrated),
            "s7" => Ok(Self::S7),
            "ch3-3" => named(DegreeRule::CH3_3),
            "ch4-3c2" => named(DegreeRule::CH4_3C2),
            "ch4-3c3" => named(DegreeRule::CH4_3C3),
            "ch4-8b" => named(DegreeRule::CH4_8B),
            "ch2-3d1" => named(DegreeRule::CH2_3D1),
            "ch5-1b" => named(DegreeRule::CH5_1B),
            "ch5-4b" => named(DegreeRule::CH5_4B),
            "ch2-3h" => named(DegreeRule::CH2_3H),
            "ch2-3i" => named(DegreeRule::CH2_3I),
            "ch2-3h-plateau" => named(DegreeRule::CH2_3H_PLATEAU),
            "ch2-3h-fieldnorm" => named(DegreeRule::CH2_3H_FIELD_NORM),
            "ch2-3h-norm" => named(DegreeRule::CH2_3H_NORM),
            potentials if potentials.starts_with("potentials:") => {
                let rule = match &potentials["potentials:".len()..] {
                    "calibrated" => DegreeRule::CALIBRATED,
                    name => match name.parse::<Self>()? {
                        Self::Rule(rule) => rule,
                        _ => return Err(()),
                    },
                };
                named(rule.for_outputs(false))
            }
            constants => {
                let values = constants
                    .split(',')
                    .map(|v| v.parse::<f64>().ok())
                    .collect::<Option<Vec<f64>>>()
                    .ok_or(())?;
                let rule = |v: &[f64], cap, margin| DegreeRule {
                    gamma: v[0],
                    alpha: v[1],
                    beta: v[2],
                    c: v[3],
                    a: v[4],
                    b: v[5],
                    d: v[6],
                    cap,
                    margin,
                    yukawa: None,
                    complex: ComplexDegrees::RealPart,
                    potentials: PotentialDegrees::Terms,
                    sparse: None,
                };
                match values.as_slice() {
                    v @ [_, _, _, _, _, _, _] => named(rule(v, None, 0)),
                    v @ [_, _, _, _, _, _, _, cap] => named(rule(v, Some(*cap), 0)),
                    v @ [_, _, _, _, _, _, _, cap, margin]
                        if *margin >= 0.0 && margin.fract() == 0.0 =>
                    {
                        named(rule(v, Some(*cap), *margin as usize))
                    }
                    _ => Err(()),
                }
            }
        }
    }
}

/// The flags the three examples share, as named on the command line (`None`: not named, the base
/// case's or the example's resource default). The module documentation lists each flag's words.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HarnessFlags {
    /// `--workload`, as given (checked by [`Workload::from_name`]).
    pub workload: Option<String>,
    /// `--kd`.
    pub kd: Option<Vec<f64>>,
    /// `--kim`.
    pub kim: Option<Vec<f64>>,
    /// `--eps`, each tolerance as given (`helmholtz_fmm3d`'s tokens of FMM3D's files).
    pub eps: Option<Vec<String>>,
    /// `--degree`.
    pub degree: Option<usize>,
    /// `--charges`.
    pub charges: Option<ChargeKind>,
    /// `--density`.
    pub density: Option<Density>,
    /// `--vectors`.
    pub vectors: Option<usize>,
    /// `--sources`.
    pub sources: Option<SourceType>,
    /// `--moments`.
    pub moments: Option<Moments>,
    /// `--samples`.
    pub samples: Option<usize>,
    /// `--no-gradients` (`Some(false)`).
    pub gradients: Option<bool>,
    /// `--threads`.
    pub threads: Option<Vec<usize>>,
    /// `--oracle-threads`.
    pub oracle_threads: Option<usize>,
    /// `--evaluations`.
    pub evaluations: Option<usize>,
    /// `--table-store`, in bytes.
    pub table_store: Option<usize>,
    /// `--node-memory`.
    pub node_memory: Option<Duration>,
    /// `--settings`.
    pub base: Base,
    /// `--rule`.
    pub rule: Option<RuleFlag>,
    /// `--yukawa`.
    pub yukawa: Option<YukawaTerm>,
    /// `--sparse-leaves` (`Some(None)`: `off`).
    pub sparse_leaves: Option<Option<SparseLeaves>>,
    /// `--complex`.
    pub complex: Option<ComplexDegrees>,
    /// `--p2p`.
    pub p2p: Option<Vec<P2pChoice>>,
    /// `--leaves` (`true`: `reference`).
    pub reference_leaves: Option<bool>,
    /// `--dense-budget`, in bytes.
    pub dense_budget: Option<usize>,
    /// `--dense-node-budget`, in bytes (`usize::MAX`: `max`).
    pub dense_node_budget: Option<usize>,
    /// `--diagonal-budget`, in bytes (`usize::MAX`: `max`).
    pub diagonal_budget: Option<usize>,
    /// `--plane-wave-budget`, in bytes (`usize::MAX`: `whole`).
    pub plane_wave_budget: Option<usize>,
    /// `--block-budget`, in bytes.
    pub block_budget: Option<usize>,
    /// `--node-tables`.
    pub node_tables: Option<NodeTables>,
    /// `--signatures` (`true`: `rank`).
    pub signatures_per_rank: Option<bool>,
    /// `--diagonal-fill` (`true`: `leader`).
    pub diagonal_tables_by_leader: Option<bool>,
    /// `--work-cut`.
    pub work_cut: Option<bool>,
    /// `--device-kind-sync` (Helmholtz CH7.8).
    pub device_kind_sync: Option<bool>,
    /// `--wave-sources` (`true`: `ranks`; Helmholtz CH4.3f).
    pub rank_wave_sources: Option<bool>,
    /// `--pruning-spacing` (Helmholtz CH2.3g).
    pub pruning_spacing: Option<bool>,
    /// `--exchange-zeros` (Helmholtz CH2.3e).
    pub exchange_zeros: Option<bool>,
    /// `--wave-halving` (Helmholtz CH2.1d3d).
    pub wave_halving: Option<bool>,
    /// `--top-bytes` (`Some(None)`: `default`).
    pub top_bytes: Option<Option<TopBytes>>,
    /// `--points-per-thread` (`Some(None)`: `default`; Helmholtz CH4.7a).
    pub points_per_thread: Option<Option<PointsPerThread>>,
    /// `--form-choice` (`Some(None)`: `default`; Helmholtz CH4.7b2a).
    pub form_choice: Option<Option<FormChoice>>,
    /// `--work-per-thread` (`Some(None)`: `default`; Helmholtz CH4.7b2d1).
    pub work_per_thread: Option<Option<WorkPerThread>>,
    /// `--wave-floor` (Helmholtz CH2.3j; `Some(None)`: `default`).
    pub wave_floor: Option<Option<WaveFloor>>,
    /// `--routing`.
    pub routing: Option<MultipoleRouting>,
    /// `--global-assignment` (`Some(None)`: `default`).
    pub global_assignment: Option<Option<GlobalAssignment>>,
    /// `--multipole-buffers` (`Some(None)`: `default`).
    pub multipole_buffers: Option<Option<MultipoleBuffers>>,
    /// `--batched-rows` (`Some(None)`: `default`; Helmholtz CH4.0f).
    pub batched_rows: Option<Option<BatchedRows>>,
    /// `--dipole-prices` (`Some(None)`: `default`).
    pub dipole_prices: Option<Option<DipolePricing>>,
    /// `--precision` (Helmholtz CH7.7).
    pub precision: Option<Precision>,
    /// `--split`.
    pub split: Option<Vec<Option<PlaneWaveSplit>>>,
    /// `--rcr-split`.
    pub rcr_split: Option<Vec<Option<RcrSplit>>>,
    /// `--diagonal`.
    pub diagonal: Option<Vec<HelmholtzDiagonal>>,
    /// `--diagonal-build`.
    pub diagonal_build: Option<Vec<TransferBuild>>,
    /// `--phi-step`.
    pub phi_step: Option<Vec<HelmholtzPhiStep>>,
    /// `--diagonal-costs`.
    pub diagonal_costs: Option<Vec<Option<DiagonalCosts>>>,
    /// `--near-costs` (`true`: `complex`).
    pub near_costs: Option<Vec<bool>>,
    /// `--yukawa-v`.
    pub yukawa_v: Option<Vec<Option<YukawaVPrice>>>,
    /// `--raise`.
    pub raise: Option<Vec<Option<PlaneWaveRaise>>>,
    /// `--term`.
    pub term: Option<Vec<bool>>,
    /// `--block`.
    pub block: Option<Vec<Option<usize>>>,
    /// `--empty-boxes`.
    pub empty_boxes: Option<Vec<bool>>,
    /// `--near-v`.
    pub near_v: Option<Vec<VNear>>,
    /// `--near-wx`.
    pub near_wx: Option<Vec<WxNear>>,
    /// `--v-after-plan`.
    pub v_after_plan: Option<Vec<VAfterPlan>>,
    /// `--v-raised`.
    pub v_raised: Option<Vec<Option<VRaisedPrice>>>,
    /// `--pruning`.
    pub pruning: Option<Vec<Option<Pruning>>>,
    /// `--leaf-size`.
    pub leaf_size: Option<Vec<Option<usize>>>,
    /// `--c-leaf`.
    pub c_leaf: Option<Vec<Option<f64>>>,
    /// The shared flags as given, in order, with the number of values each list held.
    named: Vec<(String, String, usize)>,
}

/// A list flag's values, or the base case's value alone where the flag was not named.
pub fn sweep<T: Clone>(named: &Option<Vec<T>>, base: T) -> Vec<T> {
    named.clone().unwrap_or_else(|| vec![base])
}

/// The complex path's near-rule constants of `p2p`'s class (`--near-costs complex`): the
/// resolved kernel's ISA, scalar for the reference, so that `complex` and `machine` name one
/// class.
pub fn complex_near_costs(
    p2p: P2pChoice,
) -> (
    Option<tetraleaf_exec::helmholtz::VCosts>,
    Option<tetraleaf_exec::helmholtz::WxCosts>,
) {
    let isa = match p2p.resolve() {
        Ok(P2pChoice::Isa(isa)) => isa,
        _ => Isa::Scalar,
    };
    (Some(v_costs(isa)), Some(wx_costs(isa)))
}

/// A comma-separated list, each entry by `parse`.
fn list<T>(value: &str, parse: impl Fn(&str) -> Option<T>) -> Option<Vec<T>> {
    value.split(',').map(parse).collect()
}

/// `parsed`, its length into `count`.
fn counted<T>(count: &mut usize, parsed: Option<Vec<T>>) -> Option<Vec<T>> {
    if let Some(v) = &parsed {
        *count = v.len();
    }
    parsed
}

/// A count ≥ 1.
fn positive(value: &str) -> Option<usize> {
    value.parse().ok().filter(|&n| n > 0)
}

/// MB as bytes.
fn megabytes(value: &str) -> Option<usize> {
    value.parse::<usize>().ok()?.checked_mul(1 << 20)
}

/// MB as bytes, or `usize::MAX` for `word`.
fn megabytes_or(value: &str, word: &str) -> Option<usize> {
    match value {
        v if v == word => Some(usize::MAX),
        v => megabytes(v),
    }
}

/// `on` or `off`.
fn on_off(value: &str) -> Option<bool> {
    match value {
        "on" => Some(true),
        "off" => Some(false),
        _ => None,
    }
}

/// One of two words: `yes` true, `no` false.
fn either(value: &str, yes: &str, no: &str) -> Option<bool> {
    match value {
        v if v == yes => Some(true),
        v if v == no => Some(false),
        _ => None,
    }
}

/// `auto` (the library's, `None`) or `parse`'s value.
fn auto<T>(value: &str, word: &str, parse: impl Fn(&str) -> Option<T>) -> Option<Option<T>> {
    match value {
        v if v == word => Some(None),
        v => parse(v).map(Some),
    }
}

/// `--complex`'s words: `real`, `larger`, `tightened`, `scaled:c,c₂,F` (Helmholtz CH5.1b) or
/// `norm:c,c₂,F,s,n` (CH5.4a, with the field norm).
fn complex_degrees(value: &str) -> Option<ComplexDegrees> {
    match value {
        "real" => Some(ComplexDegrees::RealPart),
        "larger" => Some(ComplexDegrees::Larger),
        "tightened" => Some(ComplexDegrees::Tightened),
        term => {
            let (constants, with_norm) = match term.strip_prefix("scaled:") {
                Some(c) => (c, false),
                None => (term.strip_prefix("norm:")?, true),
            };
            let values = list(constants, |v| v.parse::<f64>().ok())?;
            let positive = |v: f64| v.is_finite() && v > 0.0;
            let (scale, damping, cap, norm) = match (values.as_slice(), with_norm) {
                (&[scale, damping, cap], false) => (scale, damping, cap, None),
                (&[scale, damping, cap, rate, size], true) if positive(rate) && positive(size) => {
                    (scale, damping, cap, Some(FieldNorm { rate, size }))
                }
                _ => return None,
            };
            (positive(scale) && damping >= 0.0 && cap >= 1.0).then_some(ComplexDegrees::Scaled(
                ComplexTerm {
                    scale,
                    damping,
                    cap,
                    norm,
                },
            ))
        }
    }
}

/// A tolerance in (0, 1).
fn tolerance(value: &str) -> Option<String> {
    value
        .parse::<f64>()
        .ok()
        .filter(|&e| e > 0.0 && e < 1.0)
        .map(|_| value.to_owned())
}

impl HarnessFlags {
    /// Parses `args` (without the program's name, nor a leading word the example reads itself):
    /// the shared flags into `Self`, and the example's own (`own`, with their arities) into the
    /// list returned, in order. The module documentation lists the shared flags' words.
    pub fn parse(
        args: &[String],
        own: &[(&str, Arity)],
    ) -> Result<(Self, Vec<OwnFlag>), FlagError> {
        let mut flags = Self::default();
        let mut kept = Vec::new();
        let mut rest = args;
        while let [flag, tail @ ..] = rest {
            if !flag.starts_with("--") {
                return Err(FlagError::NotAFlag(flag.clone()));
            }
            let arity = own
                .iter()
                .find(|(name, _)| name == flag)
                .map(|&(_, arity)| arity);
            let switch = matches!(arity, Some(Arity::Switch))
                || (arity.is_none() && flag == "--no-gradients");
            if switch {
                match arity {
                    Some(_) => kept.push(OwnFlag {
                        name: flag.clone(),
                        value: None,
                    }),
                    None => {
                        flags.gradients = Some(false);
                        flags.record(flag, "", 1);
                    }
                }
                rest = tail;
                continue;
            }
            let [value, tail @ ..] = tail else {
                return match arity {
                    Some(_) => Err(FlagError::MissingValue(flag.clone())),
                    None if Self::takes(flag) => Err(FlagError::MissingValue(flag.clone())),
                    None => Err(FlagError::Unknown(flag.clone())),
                };
            };
            if arity.is_some() {
                kept.push(OwnFlag {
                    name: flag.clone(),
                    value: Some(value.clone()),
                });
            } else if !Self::takes(flag) {
                return Err(FlagError::Unknown(flag.clone()));
            } else if !flags.set(flag, value) {
                return Err(FlagError::Value {
                    flag: flag.clone(),
                    value: value.clone(),
                });
            }
            rest = tail;
        }
        if flags.density == Some(Density::PlaneWave) && flags.charges == Some(ChargeKind::Real) {
            return Err(FlagError::Combination(
                "a plane wave's trace needs complex charges",
            ));
        }
        if flags.sources.is_some_and(|s| s.has_dipoles()) && flags.vectors.is_some_and(|m| m > 1) {
            return Err(FlagError::Combination(
                "dipoles take one vector (--vectors 1)",
            ));
        }
        Ok((flags, kept))
    }

    /// The shared flags that take a value.
    const VALUE_FLAGS: &'static [&'static str] = &[
        "--workload",
        "--kd",
        "--kim",
        "--eps",
        "--degree",
        "--charges",
        "--density",
        "--vectors",
        "--sources",
        "--moments",
        "--samples",
        "--threads",
        "--oracle-threads",
        "--evaluations",
        "--table-store",
        "--node-memory",
        "--settings",
        "--rule",
        "--yukawa",
        "--sparse-leaves",
        "--complex",
        "--p2p",
        "--leaves",
        "--dense-budget",
        "--dense-node-budget",
        "--diagonal-budget",
        "--plane-wave-budget",
        "--block-budget",
        "--node-tables",
        "--signatures",
        "--diagonal-fill",
        "--work-cut",
        "--device-kind-sync",
        "--wave-sources",
        "--pruning-spacing",
        "--exchange-zeros",
        "--wave-halving",
        "--top-bytes",
        "--points-per-thread",
        "--form-choice",
        "--work-per-thread",
        "--wave-floor",
        "--routing",
        "--global-assignment",
        "--multipole-buffers",
        "--batched-rows",
        "--dipole-prices",
        "--precision",
        "--split",
        "--rcr-split",
        "--diagonal",
        "--diagonal-build",
        "--phi-step",
        "--diagonal-costs",
        "--near-costs",
        "--yukawa-v",
        "--raise",
        "--term",
        "--block",
        "--empty-boxes",
        "--near-v",
        "--near-wx",
        "--v-after-plan",
        "--v-raised",
        "--pruning",
        "--leaf-size",
        "--c-leaf",
    ];

    /// Whether `flag` is a shared flag that takes a value.
    fn takes(flag: &str) -> bool {
        Self::VALUE_FLAGS.contains(&flag)
    }

    /// Records a shared flag as given.
    fn record(&mut self, flag: &str, value: &str, count: usize) {
        self.named.retain(|(name, ..)| name != flag);
        self.named.push((flag.to_owned(), value.to_owned(), count));
    }

    /// Sets the shared flag `flag` from `value`; false where the value is not one of its words.
    fn set(&mut self, flag: &str, value: &str) -> bool {
        // A list's entries, its length recorded.
        let mut count = 1;
        let ok = match flag {
            "--workload" => Workload::from_name(value, 1.0)
                .map(|_| self.workload = Some(value.to_owned()))
                .is_some(),
            "--kd" => counted(&mut count, list(value, |v| v.parse().ok()))
                .map(|v| self.kd = Some(v))
                .is_some(),
            "--kim" => counted(&mut count, list(value, |v| v.parse().ok()))
                .map(|v| self.kim = Some(v))
                .is_some(),
            "--eps" => counted(&mut count, list(value, tolerance))
                .map(|v| self.eps = Some(v))
                .is_some(),
            "--degree" => value.parse().map(|p| self.degree = Some(p)).is_ok(),
            "--charges" => match value {
                "real" => Some(ChargeKind::Real),
                "complex" => Some(ChargeKind::Complex),
                _ => None,
            }
            .map(|c| self.charges = Some(c))
            .is_some(),
            "--density" => Density::from_name(value)
                .map(|d| self.density = Some(d))
                .is_some(),
            "--vectors" => positive(value).map(|m| self.vectors = Some(m)).is_some(),
            "--sources" => match value {
                "charges" => Some(SourceType::Charges),
                "dipoles" => Some(SourceType::Dipoles),
                "both" => Some(SourceType::ChargesAndDipoles),
                _ => None,
            }
            .map(|s| self.sources = Some(s))
            .is_some(),
            "--moments" => Moments::from_name(value)
                .map(|m| self.moments = Some(m))
                .is_some(),
            "--samples" => positive(value).map(|n| self.samples = Some(n)).is_some(),
            "--threads" => counted(&mut count, list(value, positive))
                .map(|t| self.threads = Some(t))
                .is_some(),
            "--oracle-threads" => positive(value)
                .map(|t| self.oracle_threads = Some(t))
                .is_some(),
            "--evaluations" => positive(value)
                .map(|n| self.evaluations = Some(n))
                .is_some(),
            "--table-store" => megabytes(value)
                .map(|b| self.table_store = Some(b))
                .is_some(),
            "--node-memory" => value
                .parse::<u64>()
                .ok()
                .filter(|&ms| ms > 0)
                .map(|ms| self.node_memory = Some(Duration::from_millis(ms)))
                .is_some(),
            "--settings" => match value {
                "harness" => Some(Base::Harness),
                "defaults" => Some(Base::Defaults),
                _ => None,
            }
            .map(|b| self.base = b)
            .is_some(),
            "--rule" => value.parse().map(|r| self.rule = Some(r)).is_ok(),
            "--yukawa" => match list(value, |v| v.parse::<f64>().ok()).as_deref() {
                Some(&[scale, damping]) if scale > 0.0 && damping >= 0.0 => {
                    self.yukawa = Some(YukawaTerm { scale, damping });
                    true
                }
                _ => false,
            },
            "--sparse-leaves" => match value {
                "off" => Some(None),
                _ => match list(value, |v| v.parse::<f64>().ok()).as_deref() {
                    Some(&[reference, exponent]) if reference > 0.0 && exponent >= 0.0 => {
                        Some(Some(SparseLeaves {
                            reference,
                            exponent,
                            volume_growth: None,
                        }))
                    }
                    Some(&[reference, exponent, growth])
                        if reference > 0.0 && exponent >= 0.0 && growth > 0.0 =>
                    {
                        Some(Some(SparseLeaves {
                            reference,
                            exponent,
                            volume_growth: Some(growth),
                        }))
                    }
                    _ => None,
                },
            }
            .map(|s| self.sparse_leaves = Some(s))
            .is_some(),
            "--complex" => complex_degrees(value)
                .map(|c| self.complex = Some(c))
                .is_some(),
            // The ISA must be this machine's: refused before MPI starts.
            "--p2p" => counted(
                &mut count,
                list(value, |v| {
                    v.parse::<P2pChoice>().ok().filter(|c| c.resolve().is_ok())
                }),
            )
            .map(|c| self.p2p = Some(c))
            .is_some(),
            "--leaves" => either(value, "reference", "kernel")
                .map(|r| self.reference_leaves = Some(r))
                .is_some(),
            "--dense-budget" => megabytes(value)
                .map(|b| self.dense_budget = Some(b))
                .is_some(),
            "--dense-node-budget" => megabytes_or(value, "max")
                .map(|b| self.dense_node_budget = Some(b))
                .is_some(),
            "--diagonal-budget" => megabytes_or(value, "max")
                .map(|b| self.diagonal_budget = Some(b))
                .is_some(),
            "--plane-wave-budget" => megabytes_or(value, "whole")
                .map(|b| self.plane_wave_budget = Some(b))
                .is_some(),
            "--block-budget" => megabytes(value)
                .map(|b| self.block_budget = Some(b))
                .is_some(),
            "--node-tables" => value.parse().map(|t| self.node_tables = Some(t)).is_ok(),
            "--signatures" => either(value, "rank", "node")
                .map(|r| self.signatures_per_rank = Some(r))
                .is_some(),
            "--diagonal-fill" => either(value, "leader", "node")
                .map(|l| self.diagonal_tables_by_leader = Some(l))
                .is_some(),
            "--work-cut" => on_off(value).map(|w| self.work_cut = Some(w)).is_some(),
            "--exchange-zeros" => on_off(value)
                .map(|z| self.exchange_zeros = Some(z))
                .is_some(),
            "--pruning-spacing" => on_off(value)
                .map(|w| self.pruning_spacing = Some(w))
                .is_some(),
            "--wave-halving" => on_off(value).map(|w| self.wave_halving = Some(w)).is_some(),
            "--device-kind-sync" => on_off(value)
                .map(|s| self.device_kind_sync = Some(s))
                .is_some(),
            "--wave-sources" => match value {
                "targets" => Some(false),
                "ranks" => Some(true),
                _ => None,
            }
            .map(|r| self.rank_wave_sources = Some(r))
            .is_some(),
            "--points-per-thread" => match value {
                "off" => Some(Some(PointsPerThread::Off)),
                "default" => Some(None),
                count => count
                    .parse::<usize>()
                    .ok()
                    .filter(|&n| n > 0)
                    .map(|n| Some(PointsPerThread::Points(n))),
            }
            .map(|c| self.points_per_thread = Some(c))
            .is_some(),
            "--form-choice" => match value {
                "default" => Some(None),
                choice => choice.parse::<FormChoice>().ok().map(Some),
            }
            .map(|c| self.form_choice = Some(c))
            .is_some(),
            "--wave-floor" => match value {
                "default" => Some(None),
                floor => floor.parse::<WaveFloor>().ok().map(Some),
            }
            .map(|f| self.wave_floor = Some(f))
            .is_some(),
            "--work-per-thread" => match value {
                "default" => Some(None),
                cap => cap.parse::<WorkPerThread>().ok().map(Some),
            }
            .map(|c| self.work_per_thread = Some(c))
            .is_some(),
            "--top-bytes" => match value {
                "off" => Some(Some(TopBytes::Unbounded)),
                "default" => Some(None),
                node => megabytes(node.strip_prefix("node:").unwrap_or(""))
                    .map(|bytes| Some(TopBytes::PerNode(bytes))),
            }
            .map(|b| self.top_bytes = Some(b))
            .is_some(),
            "--routing" => match value {
                "direct" => Some(MultipoleRouting::Direct),
                "tree" => Some(MultipoleRouting::default()),
                tree => tree
                    .strip_prefix("tree")
                    .and_then(|f| f.parse::<usize>().ok())
                    .filter(|&fan_out| fan_out >= 2)
                    .map(|fan_out| MultipoleRouting::Tree { fan_out }),
            }
            .map(|r| self.routing = Some(r))
            .is_some(),
            "--global-assignment" => auto(value, "default", |v| v.parse().ok())
                .map(|a| self.global_assignment = Some(a))
                .is_some(),
            "--multipole-buffers" => auto(value, "default", |v| match v {
                "per-level" => Some(MultipoleBuffers::PerLevel),
                "shared" => Some(MultipoleBuffers::Shared),
                _ => None,
            })
            .map(|b| self.multipole_buffers = Some(b))
            .is_some(),
            "--batched-rows" => auto(value, "default", |v| v.parse().ok())
                .map(|r| self.batched_rows = Some(r))
                .is_some(),
            "--dipole-prices" => auto(value, "default", |v| v.parse().ok())
                .map(|p| self.dipole_prices = Some(p))
                .is_some(),
            "--precision" => match value {
                "f64" => Some(Precision::F64),
                "f32" => Some(Precision::F32),
                _ => None,
            }
            .map(|p| self.precision = Some(p))
            .is_some(),
            "--split" => counted(
                &mut count,
                list(value, |v| {
                    auto(v, "auto", |v| match v {
                        "parents" => Some(PlaneWaveSplit::Parents),
                        "children" => Some(PlaneWaveSplit::Children),
                        _ => None,
                    })
                }),
            )
            .map(|s| self.split = Some(s))
            .is_some(),
            "--rcr-split" => counted(
                &mut count,
                list(value, |v| {
                    auto(v, "auto", |v| {
                        v.parse().ok().filter(|s| *s != RcrSplit::Auto)
                    })
                }),
            )
            .map(|s| self.rcr_split = Some(s))
            .is_some(),
            "--diagonal" => counted(&mut count, list(value, |v| v.parse().ok()))
                .map(|d| self.diagonal = Some(d))
                .is_some(),
            "--diagonal-build" => counted(
                &mut count,
                list(value, |v| match v {
                    "direct" => Some(TransferBuild::Direct),
                    "interpolated" => Some(TransferBuild::Interpolated),
                    _ => None,
                }),
            )
            .map(|b| self.diagonal_build = Some(b))
            .is_some(),
            // `rustfft` only in a build with the feature: refused before MPI starts.
            "--phi-step" => counted(&mut count, list(value, |v| v.parse().ok()))
                .map(|p| self.phi_step = Some(p))
                .is_some(),
            "--diagonal-costs" => counted(
                &mut count,
                list(value, |v| match v {
                    "machine" => Some(None),
                    "form" => Some(Some(FORM_COSTS)),
                    "rcr" => Some(Some(RCR_COSTS)),
                    _ => None,
                }),
            )
            .map(|c| self.diagonal_costs = Some(c))
            .is_some(),
            "--near-costs" => counted(&mut count, list(value, |v| either(v, "complex", "machine")))
                .map(|c| self.near_costs = Some(c))
                .is_some(),
            "--yukawa-v" => counted(&mut count, list(value, |v| v.parse().ok().map(Some)))
                .map(|v| self.yukawa_v = Some(v))
                .is_some(),
            "--raise" => counted(
                &mut count,
                list(value, |v| {
                    auto(v, "rule", |v| {
                        v.parse().ok().filter(|r| *r != PlaneWaveRaise::Rule)
                    })
                }),
            )
            .map(|r| self.raise = Some(r))
            .is_some(),
            "--term" => counted(&mut count, list(value, on_off))
                .map(|t| self.term = Some(t))
                .is_some(),
            "--block" => counted(&mut count, list(value, |v| auto(v, "auto", positive)))
                .map(|b| self.block = Some(b))
                .is_some(),
            "--empty-boxes" => counted(&mut count, list(value, on_off))
                .map(|e| self.empty_boxes = Some(e))
                .is_some(),
            "--near-v" => counted(&mut count, list(value, |v| v.parse().ok()))
                .map(|n| self.near_v = Some(n))
                .is_some(),
            "--near-wx" => counted(
                &mut count,
                list(value, |v| {
                    // The harness's words: no `w<w>x<x>` pair (that is the `Display` form).
                    v.parse().ok().filter(|_| !v.starts_with('w'))
                }),
            )
            .map(|n| self.near_wx = Some(n))
            .is_some(),
            "--v-after-plan" => counted(&mut count, list(value, |v| v.parse().ok()))
                .map(|v| self.v_after_plan = Some(v))
                .is_some(),
            "--v-raised" => counted(&mut count, list(value, |v| v.parse().ok().map(Some)))
                .map(|v| self.v_raised = Some(v))
                .is_some(),
            "--pruning" => counted(
                &mut count,
                list(value, |v| auto(v, "default", |v| v.parse().ok())),
            )
            .map(|p| self.pruning = Some(p))
            .is_some(),
            "--leaf-size" => counted(&mut count, list(value, |v| auto(v, "auto", positive)))
                .map(|n| self.leaf_size = Some(n))
                .is_some(),
            "--c-leaf" => counted(
                &mut count,
                list(value, |v| {
                    auto(v, "auto", |c| {
                        c.parse::<f64>().ok().filter(|c| *c > 0.0 && c.is_finite())
                    })
                }),
            )
            .map(|c| self.c_leaf = Some(c))
            .is_some(),
            _ => false,
        };
        if ok {
            self.record(flag, value, count);
        }
        ok
    }

    /// The shared flags named, in order, each with its value as given.
    pub fn named(&self) -> impl Iterator<Item = (&str, &str)> {
        self.named.iter().map(|(f, v, _)| (f.as_str(), v.as_str()))
    }

    /// Whether the shared flag `flag` was named.
    pub fn is_named(&self, flag: &str) -> bool {
        self.named.iter().any(|(f, ..)| f == flag)
    }

    /// Refuses every list of more than one value but the flags in `keep`: for an example that runs
    /// one setting per launch.
    pub fn single(&self, keep: &[&str]) -> Result<(), FlagError> {
        match self
            .named
            .iter()
            .find(|(f, _, count)| *count > 1 && !keep.contains(&f.as_str()))
        {
            Some((f, ..)) => Err(FlagError::List(f.clone())),
            None => Ok(()),
        }
    }

    /// Refuses the shared flags in `flags` where named: for an example that does not take them.
    pub fn refuse(&self, flags: &[&str]) -> Result<(), FlagError> {
        match self
            .named
            .iter()
            .find(|(f, ..)| flags.contains(&f.as_str()))
        {
            Some((f, ..)) => Err(FlagError::Refused(f.clone())),
            None => Ok(()),
        }
    }

    /// Whether `--rule s7` was named.
    pub fn s7(&self) -> bool {
        self.rule == Some(RuleFlag::S7)
    }

    /// The degree rule of `--rule`, `--yukawa`, `--sparse-leaves` and `--complex`: `None` (the
    /// library's) when none names a rule, a term or a factor; the terms and the factor on the named
    /// rule, or on [`DegreeRule::CALIBRATED`].
    pub fn degree_rule(&self) -> Option<DegreeRule> {
        let mut rule = match self.rule {
            Some(RuleFlag::Rule(rule)) => Some(rule),
            _ => None,
        };
        if let Some(term) = self.yukawa {
            rule = Some(DegreeRule {
                yukawa: Some(term),
                ..rule.unwrap_or(DegreeRule::CALIBRATED)
            });
        }
        if let Some(sparse) = self.sparse_leaves {
            rule = Some(DegreeRule {
                sparse,
                ..rule.unwrap_or(DegreeRule::CALIBRATED)
            });
        }
        if let Some(complex) = self.complex {
            rule = Some(DegreeRule {
                complex,
                ..rule.unwrap_or(DegreeRule::CALIBRATED)
            });
        }
        rule
    }

    /// The base case of `--settings`: [`Case::new`] or [`Case::defaults`].
    pub fn base_case(&self, workload: Workload, k: (f64, f64), degrees: Degrees) -> Case {
        match self.base {
            Base::Harness => Case::new(workload, k, degrees),
            Base::Defaults => Case::defaults(workload, k, degrees),
        }
    }

    /// The case of the flags: [`base_case`](Self::base_case) with every named setting applied
    /// ([`apply`](Self::apply)).
    pub fn case(&self, workload: Workload, k: (f64, f64), degrees: Degrees) -> Case {
        let mut case = self.base_case(workload, k, degrees);
        self.apply(&mut case);
        case
    }

    /// Applies every named setting to `case` (a list's first value), and leaves every other field.
    pub fn apply(&self, case: &mut Case) {
        /// `case.field = value` where the flag was named.
        fn set<T: Clone>(field: &mut T, named: &Option<T>) {
            if let Some(value) = named {
                *field = value.clone();
            }
        }
        /// `case.field = value` from a list's first value where the flag was named.
        fn first<T: Clone>(field: &mut T, named: &Option<Vec<T>>) {
            if let Some(value) = named.as_ref().and_then(|v| v.first()) {
                *field = value.clone();
            }
        }
        set(&mut case.charges, &self.charges);
        set(&mut case.density, &self.density);
        set(&mut case.vectors, &self.vectors);
        set(&mut case.sources, &self.sources);
        set(&mut case.moments, &self.moments);
        set(&mut case.samples, &self.samples);
        set(&mut case.gradients, &self.gradients);
        set(&mut case.evaluations, &self.evaluations);
        if let Some(ms) = self.node_memory {
            case.node_memory = Some(ms);
        }
        if self.rule.is_some()
            || self.yukawa.is_some()
            || self.sparse_leaves.is_some()
            || self.complex.is_some()
        {
            case.degree_rule = self.degree_rule();
        }
        first(&mut case.p2p, &self.p2p);
        set(&mut case.reference_leaves, &self.reference_leaves);
        set(&mut case.dense_budget, &self.dense_budget);
        if let Some(bytes) = self.dense_node_budget {
            case.dense_node_budget = Some(bytes);
        }
        if let Some(bytes) = self.diagonal_budget {
            case.diagonal_budget = Some(bytes);
        }
        if let Some(bytes) = self.plane_wave_budget {
            case.plane_wave_budget = Some(bytes);
        }
        if let Some(bytes) = self.block_budget {
            case.block_budget = Some(bytes);
        }
        set(&mut case.node_tables, &self.node_tables);
        set(&mut case.signatures_per_rank, &self.signatures_per_rank);
        set(
            &mut case.diagonal_tables_by_leader,
            &self.diagonal_tables_by_leader,
        );
        set(&mut case.work_cut, &self.work_cut);
        set(&mut case.device_kind_sync, &self.device_kind_sync);
        set(&mut case.rank_wave_sources, &self.rank_wave_sources);
        if let Some(on) = self.exchange_zeros {
            case.exchange_zeros = on;
        }
        if let Some(on) = self.pruning_spacing {
            case.pruning_spacing = Some(on);
        }
        if let Some(on) = self.wave_halving {
            case.wave_halving = Some(on);
        }
        set(&mut case.top_bytes, &self.top_bytes);
        set(&mut case.points_per_thread, &self.points_per_thread);
        set(&mut case.form_choice, &self.form_choice);
        set(&mut case.work_per_thread, &self.work_per_thread);
        set(&mut case.wave_floor, &self.wave_floor);
        if let Some(routing) = self.routing {
            case.routing = Some(routing);
        }
        set(&mut case.global_assignment, &self.global_assignment);
        set(&mut case.multipole_buffers, &self.multipole_buffers);
        set(&mut case.batched_rows, &self.batched_rows);
        set(&mut case.dipole_prices, &self.dipole_prices);
        set(&mut case.precision, &self.precision);
        first(&mut case.plane_wave_split, &self.split);
        first(&mut case.rcr_split, &self.rcr_split);
        first(&mut case.diagonal, &self.diagonal);
        first(&mut case.diagonal_build, &self.diagonal_build);
        first(&mut case.phi_step, &self.phi_step);
        first(&mut case.diagonal_costs, &self.diagonal_costs);
        if let Some(&complex) = self.near_costs.as_ref().and_then(|v| v.first()) {
            (case.v_costs, case.wx_costs) = match complex {
                true => complex_near_costs(case.p2p),
                false => (None, None),
            };
        }
        first(&mut case.yukawa_v_price, &self.yukawa_v);
        first(&mut case.plane_wave_raise, &self.raise);
        first(&mut case.batched_term, &self.term);
        first(&mut case.m2l_block_targets, &self.block);
        first(&mut case.empty_boxes, &self.empty_boxes);
        first(&mut case.near_v, &self.near_v);
        first(&mut case.near_wx, &self.near_wx);
        first(&mut case.v_after_plan, &self.v_after_plan);
        first(&mut case.v_raised_price, &self.v_raised);
        first(&mut case.pruning, &self.pruning);
        first(&mut case.max_points_per_leaf, &self.leaf_size);
        first(&mut case.c_leaf, &self.c_leaf);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use tetraleaf_exec::helmholtz::rules::DEFAULT_DIAGONAL_BUILD;

    fn args(line: &str) -> Vec<String> {
        line.split_whitespace().map(str::to_owned).collect()
    }

    fn parse(line: &str) -> Result<(HarnessFlags, Vec<OwnFlag>), FlagError> {
        HarnessFlags::parse(
            &args(line),
            &[("--m2l", Arity::Value), ("--levels", Arity::Switch)],
        )
    }

    fn flags(line: &str) -> HarnessFlags {
        parse(line).unwrap_or_else(|e| panic!("`{line}`: {e}")).0
    }

    fn case_of(line: &str) -> Case {
        flags(line).case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3))
    }

    fn harness() -> Case {
        Case::new(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3))
    }

    #[test]
    fn no_flags_give_the_harness_case_and_defaults_the_librarys() {
        assert_eq!(case_of(""), harness());
        assert_eq!(case_of("--settings harness"), harness());
        assert_eq!(
            case_of("--settings defaults"),
            Case::defaults(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3))
        );
    }

    /// Each flag and word sets the one field it names; every other field is the base case's.
    #[test]
    fn each_flag_sets_its_field() {
        let mib = 1usize << 20;
        type Edit = Box<dyn Fn(&mut Case)>;
        let checks: Vec<(&str, Edit)> = vec![
            ("--charges real", Box::new(|c| c.charges = ChargeKind::Real)),
            ("--charges complex", Box::new(|_| {})),
            (
                "--density constant",
                Box::new(|c| c.density = Density::Constant),
            ),
            (
                "--density planewave",
                Box::new(|c| c.density = Density::PlaneWave),
            ),
            ("--vectors 3", Box::new(|c| c.vectors = 3)),
            (
                "--sources dipoles",
                Box::new(|c| c.sources = SourceType::Dipoles),
            ),
            (
                "--sources both",
                Box::new(|c| c.sources = SourceType::ChargesAndDipoles),
            ),
            (
                "--moments normal",
                Box::new(|c| c.moments = Moments::Normal),
            ),
            ("--samples 300", Box::new(|c| c.samples = 300)),
            ("--no-gradients", Box::new(|c| c.gradients = false)),
            ("--evaluations 3", Box::new(|c| c.evaluations = 3)),
            (
                "--node-memory 50",
                Box::new(|c| c.node_memory = Some(Duration::from_millis(50))),
            ),
            (
                "--rule ch3-3",
                Box::new(|c| c.degree_rule = Some(DegreeRule::CH3_3)),
            ),
            (
                "--rule ch5-1b",
                Box::new(|c| c.degree_rule = Some(DegreeRule::CH5_1B)),
            ),
            ("--rule calibrated", Box::new(|_| {})),
            ("--rule s7", Box::new(|_| {})),
            (
                "--p2p reference",
                Box::new(|c| c.p2p = P2pChoice::Reference),
            ),
            (
                "--p2p reference,auto",
                Box::new(|c| c.p2p = P2pChoice::Reference),
            ),
            (
                "--leaves reference",
                Box::new(|c| c.reference_leaves = true),
            ),
            ("--leaves kernel", Box::new(|_| {})),
            (
                "--dense-budget 64",
                Box::new(move |c| c.dense_budget = 64 * mib),
            ),
            (
                "--dense-node-budget max",
                Box::new(|c| c.dense_node_budget = Some(usize::MAX)),
            ),
            (
                "--dense-node-budget 8",
                Box::new(move |c| c.dense_node_budget = Some(8 * mib)),
            ),
            (
                "--diagonal-budget 16",
                Box::new(move |c| c.diagonal_budget = Some(16 * mib)),
            ),
            (
                "--plane-wave-budget whole",
                Box::new(|c| c.plane_wave_budget = Some(usize::MAX)),
            ),
            (
                "--block-budget 2",
                Box::new(move |c| c.block_budget = Some(2 * mib)),
            ),
            (
                "--node-tables node",
                Box::new(|c| c.node_tables = NodeTables::PerNode),
            ),
            (
                "--node-tables auto",
                Box::new(|c| c.node_tables = NodeTables::Auto),
            ),
            (
                "--signatures rank",
                Box::new(|c| c.signatures_per_rank = true),
            ),
            ("--signatures node", Box::new(|_| {})),
            (
                "--diagonal-fill leader",
                Box::new(|c| c.diagonal_tables_by_leader = true),
            ),
            ("--work-cut on", Box::new(|c| c.work_cut = true)),
            (
                "--device-kind-sync on",
                Box::new(|c| c.device_kind_sync = true),
            ),
            (
                "--wave-sources ranks",
                Box::new(|c| c.rank_wave_sources = true),
            ),
            ("--wave-sources targets", Box::new(|_| {})),
            ("--exchange-zeros on", Box::new(|c| c.exchange_zeros = true)),
            (
                "--pruning-spacing on",
                Box::new(|c| c.pruning_spacing = Some(true)),
            ),
            (
                "--wave-halving on",
                Box::new(|c| c.wave_halving = Some(true)),
            ),
            ("--top-bytes default", Box::new(|c| c.top_bytes = None)),
            (
                "--points-per-thread default",
                Box::new(|c| c.points_per_thread = None),
            ),
            ("--points-per-thread off", Box::new(|_| {})),
            ("--form-choice default", Box::new(|c| c.form_choice = None)),
            (
                "--form-choice build",
                Box::new(|c| c.form_choice = Some(FormChoice::Build { evaluations: 1 })),
            ),
            (
                "--form-choice build:3",
                Box::new(|c| c.form_choice = Some(FormChoice::Build { evaluations: 3 })),
            ),
            (
                "--form-choice decided",
                Box::new(|c| {
                    c.form_choice = Some(FormChoice::BuildDecided { evaluations: 1 });
                }),
            ),
            (
                "--form-choice matrices",
                Box::new(|c| c.form_choice = Some(FormChoice::Matrices { evaluations: 1 })),
            ),
            ("--form-choice rules", Box::new(|_| {})),
            (
                "--form-choice machine",
                Box::new(|c| c.form_choice = Some(FormChoice::Machine)),
            ),
            (
                "--work-per-thread default",
                Box::new(|c| c.work_per_thread = None),
            ),
            ("--wave-floor default", Box::new(|c| c.wave_floor = None)),
            ("--wave-floor kept", Box::new(|_| {})),
            (
                "--wave-floor 30",
                Box::new(|c| c.wave_floor = Some(WaveFloor::Below(30.0))),
            ),
            ("--work-per-thread off", Box::new(|_| {})),
            (
                "--work-per-thread machine",
                Box::new(|c| c.work_per_thread = Some(WorkPerThread::Machine)),
            ),
            (
                "--work-per-thread 0.004",
                Box::new(|c| c.work_per_thread = Some(WorkPerThread::Seconds(0.004))),
            ),
            (
                "--points-per-thread 512",
                Box::new(|c| c.points_per_thread = Some(PointsPerThread::Points(512))),
            ),
            ("--top-bytes off", Box::new(|_| {})),
            (
                "--top-bytes node:512",
                Box::new(move |c| c.top_bytes = Some(TopBytes::PerNode(512 * mib))),
            ),
            (
                "--routing direct",
                Box::new(|c| c.routing = Some(MultipoleRouting::Direct)),
            ),
            (
                "--routing tree",
                Box::new(|c| c.routing = Some(MultipoleRouting::default())),
            ),
            (
                "--routing tree4",
                Box::new(|c| c.routing = Some(MultipoleRouting::Tree { fan_out: 4 })),
            ),
            (
                "--global-assignment assigned",
                Box::new(|c| c.global_assignment = Some(GlobalAssignment::Assigned)),
            ),
            (
                "--global-assignment default",
                Box::new(|c| c.global_assignment = None),
            ),
            (
                "--multipole-buffers shared",
                Box::new(|c| c.multipole_buffers = Some(MultipoleBuffers::Shared)),
            ),
            (
                "--multipole-buffers default",
                Box::new(|c| c.multipole_buffers = None),
            ),
            (
                "--batched-rows auto",
                Box::new(|c| c.batched_rows = Some(BatchedRows::Auto)),
            ),
            (
                "--batched-rows 3",
                Box::new(|c| c.batched_rows = Some(BatchedRows::Slices(3))),
            ),
            (
                "--batched-rows default",
                Box::new(|c| c.batched_rows = None),
            ),
            (
                "--dipole-prices measured",
                Box::new(|c| c.dipole_prices = Some(DipolePricing::Measured)),
            ),
            (
                "--dipole-prices default",
                Box::new(|c| c.dipole_prices = None),
            ),
            (
                "--precision f32",
                Box::new(|c| c.precision = Precision::F32),
            ),
            ("--precision f64", Box::new(|_| {})),
            (
                "--split children",
                Box::new(|c| c.plane_wave_split = Some(PlaneWaveSplit::Children)),
            ),
            ("--split auto", Box::new(|_| {})),
            (
                "--rcr-split pairs",
                Box::new(|c| c.rcr_split = Some(RcrSplit::Pairs)),
            ),
            ("--rcr-split auto", Box::new(|_| {})),
            (
                "--diagonal rule",
                Box::new(|c| c.diagonal = HelmholtzDiagonal::Rule),
            ),
            (
                "--diagonal 1e-4",
                Box::new(|c| c.diagonal = HelmholtzDiagonal::Tolerance(1e-4)),
            ),
            (
                "--diagonal-build interpolated",
                Box::new(|c| c.diagonal_build = TransferBuild::Interpolated),
            ),
            ("--phi-step product", Box::new(|_| {})),
            (
                "--diagonal-costs form",
                Box::new(|c| c.diagonal_costs = Some(FORM_COSTS)),
            ),
            (
                "--diagonal-costs rcr",
                Box::new(|c| c.diagonal_costs = Some(RCR_COSTS)),
            ),
            ("--diagonal-costs machine", Box::new(|_| {})),
            (
                "--near-costs complex",
                Box::new(|c| (c.v_costs, c.wx_costs) = complex_near_costs(P2pChoice::Auto)),
            ),
            ("--near-costs machine", Box::new(|_| {})),
            (
                "--yukawa-v chosen",
                Box::new(|c| c.yukawa_v_price = Some(YukawaVPrice::Chosen)),
            ),
            (
                "--yukawa-v predicted",
                Box::new(|c| c.yukawa_v_price = Some(YukawaVPrice::Predicted)),
            ),
            (
                "--raise leaves",
                Box::new(|c| c.plane_wave_raise = Some(PlaneWaveRaise::Leaves)),
            ),
            ("--raise rule", Box::new(|_| {})),
            ("--term off", Box::new(|c| c.batched_term = false)),
            ("--block 4", Box::new(|c| c.m2l_block_targets = Some(4))),
            ("--block auto", Box::new(|_| {})),
            ("--empty-boxes off", Box::new(|c| c.empty_boxes = false)),
            ("--near-v cost", Box::new(|c| c.near_v = VNear::CostModel)),
            ("--near-v 4", Box::new(|c| c.near_v = VNear::Crossover(4.0))),
            (
                "--near-v inf",
                Box::new(|c| c.near_v = VNear::Crossover(f64::INFINITY)),
            ),
            (
                "--near-wx 8",
                Box::new(|c| c.near_wx = WxNear::Crossovers { w: 8.0, x: 8.0 }),
            ),
            (
                "--near-wx cost",
                Box::new(|c| c.near_wx = WxNear::CostModel),
            ),
            (
                "--v-after-plan raised",
                Box::new(|c| c.v_after_plan = VAfterPlan::RaisedLevels),
            ),
            (
                "--v-raised pair",
                Box::new(|c| c.v_raised_price = Some(VRaisedPrice::PerPair)),
            ),
            ("--pruning default", Box::new(|c| c.pruning = None)),
            (
                "--pruning 1e-3,off",
                Box::new(|c| c.pruning = Some(Pruning::Threshold(1e-3))),
            ),
            (
                "--leaf-size 32",
                Box::new(|c| c.max_points_per_leaf = Some(32)),
            ),
            ("--leaf-size auto", Box::new(|_| {})),
            ("--c-leaf 2", Box::new(|c| c.c_leaf = Some(2.0))),
            ("--c-leaf auto", Box::new(|_| {})),
        ];
        for (line, expected) in checks {
            let mut want = harness();
            expected(&mut want);
            assert_eq!(case_of(line), want, "`{line}`");
        }
    }

    #[test]
    fn the_problem_and_resource_flags_are_read() {
        let f = flags(
            "--workload w3:3000 --kd 10,20 --kim 0,1 --eps 1e-3,1e-6 --degree 6 --threads 1,2 \
             --oracle-threads 4 --table-store 256",
        );
        assert_eq!(f.workload.as_deref(), Some("w3:3000"));
        assert_eq!(f.kd, Some(vec![10.0, 20.0]));
        assert_eq!(f.kim, Some(vec![0.0, 1.0]));
        assert_eq!(f.eps, Some(vec!["1e-3".to_owned(), "1e-6".to_owned()]));
        assert_eq!(f.degree, Some(6));
        assert_eq!(f.threads, Some(vec![1, 2]));
        assert_eq!(f.oracle_threads, Some(4));
        assert_eq!(f.table_store, Some(256 << 20));
        assert_eq!(f.single(&["--kd", "--kim", "--eps", "--threads"]), Ok(()));
        assert_eq!(
            f.single(&["--kd", "--eps"]),
            Err(FlagError::List("--kim".into()))
        );
        assert_eq!(
            f.refuse(&["--degree"]),
            Err(FlagError::Refused("--degree".into()))
        );
        assert_eq!(f.refuse(&["--vectors"]), Ok(()));
        assert!(f.is_named("--table-store") && !f.is_named("--samples"));
        // A list sweeps its values; an unnamed flag is the base case's value alone.
        assert_eq!(sweep(&f.kd, 1.0), vec![10.0, 20.0]);
        assert_eq!(sweep(&f.near_v, VNear::Off), vec![VNear::Off]);
        // The sweeps' bases: `Case::defaults`' under `--settings defaults`.
        let d =
            flags("--settings defaults").case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
        assert_eq!(d.diagonal_build, DEFAULT_DIAGONAL_BUILD);
        assert_eq!(d.near_v, VNear::CostModel);
    }

    #[test]
    fn the_rule_parses_once() {
        let rule = |line: &str| flags(line).degree_rule();
        assert_eq!(rule(""), None);
        assert_eq!(rule("--rule calibrated"), None);
        assert_eq!(rule("--rule s7"), None);
        assert!(flags("--rule s7").s7() && !flags("--rule ch3-3").s7());
        for (name, want) in [
            ("ch3-3", DegreeRule::CH3_3),
            ("ch4-3c2", DegreeRule::CH4_3C2),
            ("ch4-3c3", DegreeRule::CH4_3C3),
            ("ch4-8b", DegreeRule::CH4_8B),
            ("ch2-3d1", DegreeRule::CH2_3D1),
            ("ch5-1b", DegreeRule::CH5_1B),
            ("ch5-4b", DegreeRule::CH5_4B),
            ("ch2-3h", DegreeRule::CH2_3H),
            ("ch2-3i", DegreeRule::CH2_3I),
            ("ch2-3h-plateau", DegreeRule::CH2_3H_PLATEAU),
            ("ch2-3h-fieldnorm", DegreeRule::CH2_3H_FIELD_NORM),
            ("ch2-3h-norm", DegreeRule::CH2_3H_NORM),
            (
                "potentials:ch2-3h-plateau",
                DegreeRule::CH2_3H_PLATEAU.for_outputs(false),
            ),
            (
                "potentials:calibrated",
                DegreeRule::CALIBRATED.for_outputs(false),
            ),
        ] {
            assert_eq!(rule(&format!("--rule {name}")), Some(want), "{name}");
        }
        assert_eq!(
            DegreeRule::CH2_3H_PLATEAU.for_outputs(false),
            DegreeRule::CH4_8B,
            "the plateau without gradients is CH4.8b's rule"
        );
        assert!(parse("--rule potentials:s7").is_err());
        let constants = DegreeRule {
            gamma: 1.0,
            alpha: 2.0,
            beta: 3.0,
            c: 4.0,
            a: 5.0,
            b: 6.0,
            d: 7.0,
            cap: None,
            margin: 0,
            yukawa: None,
            complex: ComplexDegrees::RealPart,
            potentials: PotentialDegrees::Terms,
            sparse: None,
        };
        assert_eq!(rule("--rule 1,2,3,4,5,6,7"), Some(constants));
        assert_eq!(
            rule("--rule 1,2,3,4,5,6,7,40"),
            Some(DegreeRule {
                cap: Some(40.0),
                ..constants
            })
        );
        assert_eq!(
            rule("--rule 1,2,3,4,5,6,7,40,2"),
            Some(DegreeRule {
                cap: Some(40.0),
                margin: 2,
                ..constants
            })
        );
        let term = YukawaTerm {
            scale: 1.5,
            damping: 0.25,
        };
        assert_eq!(
            rule("--yukawa 1.5,0.25"),
            Some(DegreeRule {
                yukawa: Some(term),
                ..DegreeRule::CALIBRATED
            })
        );
        assert_eq!(
            rule("--rule ch4-3c3 --yukawa 1.5,0.25 --complex larger"),
            Some(DegreeRule {
                yukawa: Some(term),
                complex: ComplexDegrees::Larger,
                ..DegreeRule::CH4_3C3
            })
        );
        assert_eq!(
            rule("--rule ch2-3h --yukawa 1.5,0.25"),
            Some(DegreeRule {
                yukawa: Some(term),
                ..DegreeRule::CH2_3H
            })
        );
        let sparse = SparseLeaves {
            reference: 3.0,
            exponent: 2.5,
            volume_growth: None,
        };
        assert_eq!(
            rule("--sparse-leaves 3,2.5,7"),
            Some(DegreeRule {
                sparse: Some(SparseLeaves {
                    volume_growth: Some(7.0),
                    ..sparse
                }),
                ..DegreeRule::CALIBRATED
            })
        );
        assert_eq!(
            rule("--sparse-leaves 3,2.5"),
            Some(DegreeRule {
                sparse: Some(sparse),
                ..DegreeRule::CALIBRATED
            })
        );
        assert_eq!(
            rule("--sparse-leaves off"),
            Some(DegreeRule::CH2_3H),
            "off is the rule before CH2.3i"
        );
        assert_eq!(
            rule("--complex norm:2,0.5,3,0.1,4"),
            Some(DegreeRule {
                complex: ComplexDegrees::Scaled(ComplexTerm {
                    scale: 2.0,
                    damping: 0.5,
                    cap: 3.0,
                    norm: Some(FieldNorm {
                        rate: 0.1,
                        size: 4.0,
                    }),
                }),
                ..DegreeRule::CALIBRATED
            })
        );
        assert_eq!(
            rule("--complex scaled:2,0.5,3"),
            Some(DegreeRule {
                complex: ComplexDegrees::Scaled(ComplexTerm {
                    scale: 2.0,
                    damping: 0.5,
                    cap: 3.0,
                    norm: None,
                }),
                ..DegreeRule::CALIBRATED
            })
        );
        for bad in [
            "--rule ch9",
            "--rule 1,2,3",
            "--rule 1,2,3,4,5,6,7,40,1.5",
            "--yukawa 0,1",
            "--sparse-leaves 0,1",
            "--sparse-leaves 3",
            "--sparse-leaves 3,2.5,0",
            "--complex scaled:2,0.5",
            "--complex norm:2,0.5,0.5,1,1",
        ] {
            assert!(matches!(parse(bad), Err(FlagError::Value { .. })), "{bad}");
        }
    }

    #[test]
    fn the_own_flags_pass_in_order_and_the_rest_is_refused() {
        let (f, own) = parse("--m2l rotation,auto --kd 30 --levels --m2l dense").expect("parses");
        assert_eq!(f.kd, Some(vec![30.0]));
        assert_eq!(
            own,
            vec![
                OwnFlag {
                    name: "--m2l".into(),
                    value: Some("rotation,auto".into())
                },
                OwnFlag {
                    name: "--levels".into(),
                    value: None
                },
                OwnFlag {
                    name: "--m2l".into(),
                    value: Some("dense".into())
                },
            ]
        );
        // A later value replaces an earlier one.
        assert_eq!(flags("--kd 10 --kd 20").kd, Some(vec![20.0]));
        assert_eq!(
            parse("--study m2l"),
            Err(FlagError::Unknown("--study".into()))
        );
        assert_eq!(parse("--kd"), Err(FlagError::MissingValue("--kd".into())));
        assert_eq!(parse("--m2l"), Err(FlagError::MissingValue("--m2l".into())));
        assert_eq!(parse("compare"), Err(FlagError::NotAFlag("compare".into())));
        for bad in [
            "--kd x",
            "--eps 0",
            "--eps 1.5",
            "--eps -1e-3",
            "--vectors 0",
            "--threads 1,0",
            "--samples 0",
            "--charges imaginary",
            "--node-memory 0",
            "--settings library",
            "--routing tree1",
            "--top-bytes node:x",
            "--near-wx w1x2",
            "--near-v -1",
            "--pruning 0",
            "--raise none",
            "--rcr-split box",
            "--block 0",
            "--leaf-size 0",
            "--c-leaf 0",
            "--workload w5",
        ] {
            assert!(
                matches!(parse(bad), Err(FlagError::Value { .. })),
                "{bad}: {:?}",
                parse(bad)
            );
        }
        assert!(matches!(
            parse("--density planewave --charges real"),
            Err(FlagError::Combination(_))
        ));
        assert!(matches!(
            parse("--sources dipoles --vectors 2"),
            Err(FlagError::Combination(_))
        ));
        #[cfg(not(feature = "rustfft"))]
        assert!(matches!(
            parse("--phi-step rustfft"),
            Err(FlagError::Value { .. })
        ));
    }
}
