//! The plans of the device's grouped translations (Helmholtz CHA.8, moved from `device.rs` unchanged):
//! the plan of a level call, its GEMM choice and settings for m charge vectors, the scratch's columns, the
//! reports, and the rotation tables as the device takes them ([`RotationHostArrays`], re-exported at its
//! path in [`device`](super)).

use super::*;

/// The plan of one grouped level call on the device (T8, T9), built through `link` as
/// index data: `GroupedPlan::new` for the `view` (octant or offset groups, m columns per
/// box) with `sources_bound` input columns.
fn build_plan<G: Copy + Into<usize> + Into<u32>, T: DeviceFloat>(
    link: &mut Link,
    view: &Columns<G>,
    sources_bound: usize,
    settings: &PlanSettings,
    tables: &Tables<T>,
    scratch: &mut TranslationScratch<T>,
) -> Result<GroupedPlan, FmmError> {
    link.build(DataKind::Indices, |d| {
        GroupedPlan::new(d, &view.arrays(), sources_bound, settings, tables, scratch)
    })
}

/// `choice` with the gather the builder names (Phase 6 T7): `gather` unless it is
/// [`DeviceGather::Auto`], which keeps the choice's (the static rule's or the tuner's). A
/// library choice keeps its own: the library always gathers.
pub(super) fn named_gather(choice: GemmChoice, gather: DeviceGather) -> GemmChoice {
    let gather = match gather {
        _ if choice.is_library() => return choice,
        DeviceGather::Auto => return choice,
        DeviceGather::Separate => Gather::Separate,
        DeviceGather::Fused => Gather::Fused,
    };
    GemmChoice { gather, ..choice }
}

/// The columns of X (gathered inputs) and Y (products) a translation scratch holds or its
/// plans need (Phase 6 T7: a plan with the fused gather needs no X).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct ScratchColumns {
    pub(super) gathered: usize,
    pub(super) products: usize,
}

impl ScratchColumns {
    /// The columns `scratch` holds of tables of order n.
    pub(super) fn of<T: DeviceFloat>(scratch: &TranslationScratch<T>, n: usize) -> Self {
        Self {
            gathered: scratch.gathered_len() / n,
            products: scratch.len() / n,
        }
    }

    /// Widens to the columns of a plan of `size`.
    pub(super) fn cover(&mut self, size: PlanSize) {
        self.gathered = self.gathered.max(size.gathered);
        self.products = self.products.max(size.columns);
    }

    /// Whether these columns hold a plan of `size`.
    pub(super) fn covers(&self, size: PlanSize) -> bool {
        self.gathered >= size.gathered && self.products >= size.columns
    }

    /// The bytes of a scratch of these columns of order n.
    pub(super) fn bytes<T: DeviceFloat>(&self, n: usize) -> u64 {
        TranslationScratch::<T>::split_bytes(self.gathered * n, self.products * n)
    }

    /// Allocates a scratch of these columns of order n.
    pub(super) fn alloc<T: DeviceFloat>(
        &self,
        device: &mut Device,
        n: usize,
    ) -> Result<TranslationScratch<T>, KernelError> {
        TranslationScratch::split(device, self.gathered * n, self.products * n)
    }
}

/// The most charge vectors whose chunk budgets the device adds up on Metal when the builder
/// names no budget (Phase 6 T7; the module docs, "Several charge vectors"): 8, 1 GB at the
/// default 128 MB. With the reduction by chunk the evaluation per vector no longer grows as m
/// with the chunks (the M3 Max, f32 p = 8, the N = 10⁶ cube, `tools/scaling/run.sh
/// t7-device`): at m = 32 it took 65.3 ms under one vector's 128 MB, 56.0 under 1 GB and
/// 54.0 under T5's 4 GB (449 ms under 128 MB with Phase 4's walking reduction), and at
/// m = 8 the cap is T5's budget.
pub const METAL_BUDGET_VECTORS: usize = 8;

/// The plan settings of `choice` for the level calls of `vectors` charge vectors (Phase 6
/// T5): unless the builder names a budget (`named`), a choice's chunk budget is per
/// vector, so the calls of m vectors chunk with m times its bytes (on Metal at most
/// [`METAL_BUDGET_VECTORS`] times, and on CUDA once: one vector's 2 GB, Phase 6 T7), at
/// most an eighth of the device's memory (never below the choice's own budget). On the H100
/// (f32 p = 8, the N = 10⁶ cube, `tools/scaling/run.sh t7-device`) the evaluation per vector
/// at m = 32 took 22.0 ms under 2 GB against 21.4 ms under T5's 12 GB. Phase 4's reduction of `Accumulate::Rows` walked
/// every entry of a target's row once per chunk, and a call of m vectors has m times the
/// entries; under the one-vector budget it also had m times the chunks, and its cost grew
/// as m² (on Metal, f32 p = 8, the evaluation per vector was 3.1× the one vector's at m = 8
/// and 10× at m = 32). The reduction by chunk (Phase 6 T7, the default) visits every
/// entry once per level call, so a smaller budget costs only the chunks' own launches and
/// loads. The chunks do not change a bit (`tests/device_common` compares m vectors with
/// one-vector evaluations), the tuned and cached choices keep their per-vector budgets, and
/// with one vector this is `choice.settings`. The reduction is the builder's (Phase 6 T7).
pub(super) fn vector_settings(
    choice: &GemmChoice,
    info: &DeviceInfo,
    (n, vectors): (usize, usize),
    named: Option<u64>,
    reduction: DeviceReduction,
) -> PlanSettings {
    let mut settings = choice.settings(info, n);
    settings.reduction = match reduction {
        DeviceReduction::ByChunk => Reduction::ByChunk,
        DeviceReduction::Walk => Reduction::Walk,
    };
    if named.is_none() && vectors > 1 {
        let cap = info
            .max_memory
            .map_or(u64::MAX, |bytes| bytes / 8)
            .max(choice.budget);
        // On CUDA one vector's budget (2 GB) for any m; the CPU runtime, the correctness
        // backend, keeps T5's rule.
        let budgets = match info.backend {
            BackendKind::Metal => vectors.min(METAL_BUDGET_VECTORS),
            BackendKind::Cuda => 1,
            BackendKind::Cpu => vectors,
        };
        settings.budget = choice.budget.saturating_mul(budgets as u64).min(cap);
    }
    settings
}

/// The plan of the grouped level call (`kind`, `pass`, `level`) of the plan's `columns`
/// (its views with m columns per box, Phase 6 T5) with `settings`, over the device tables
/// of its family (T8, T9; T12 builds candidates and tuned choices the same way).
pub(super) fn plan_level_call<T: DeviceFloat>(
    link: &mut Link,
    columns: &ColumnViews,
    (kind, pass, level): (OperatorKind, Option<UpwardPass>, usize),
    settings: &PlanSettings,
    tables: &DeviceTables<T>,
    scratch: &mut TranslationScratch<T>,
) -> Result<GroupedPlan, FmmError> {
    match (kind, pass) {
        (OperatorKind::M2m, _) => build_plan(
            link,
            columns.octants(kind, pass, level),
            columns.bound(Some(level + 1)),
            settings,
            &tables.m2m,
            scratch,
        ),
        (OperatorKind::L2l, _) => build_plan(
            link,
            columns.octants(kind, pass, level),
            columns.bound(level.checked_sub(1)),
            settings,
            &tables.l2l,
            scratch,
        ),
        _ => build_plan(
            link,
            &columns.levels[level].v,
            columns.bound(Some(level)),
            settings,
            tables
                .m2l
                .as_ref()
                .expect("M2L on the device has its tables"),
            scratch,
        ),
    }
}

/// The report of every grouped level call with a pair, in the order local M2M, global
/// M2M, L2L, M2L and by level.
pub(super) fn translation_reports<T: DeviceFloat>(
    translations: &Translations<T>,
) -> Vec<TranslationReport> {
    GROUPED
        .iter()
        .flat_map(|&(kind, pass)| {
            translations
                .calls(kind, pass)
                .iter()
                .enumerate()
                .filter(|(_, call)| !call.plan.is_empty())
                .map(move |(level, call)| TranslationReport {
                    kind,
                    pass,
                    level,
                    pairs: call.plan.len(),
                    gemm: call.plan.gemm(),
                    orientation: call.plan.orientation(),
                    budget: call.choice.budget,
                    gather: call.plan.gather(),
                    reduction: call.plan.reduction(),
                    chunks: call.plan.nchunks(),
                    gemm_columns: call.plan.gemm_columns(),
                    library_rejection: call.plan.library_rejection().map(str::to_owned),
                })
        })
        .collect()
}

/// A key's index on its level as `u32`.
pub(super) fn key_index(key: morton::MortonKey) -> (u32, [u32; 3]) {
    let (level, index) = morton::decode(key);
    (level as u32, index.map(|c| c as u32))
}

/// The M2L family of the rotation tables as the device takes them (T10): the slices of
/// `ShiftTables`' accessors concatenated in index order, its storage unchanged, and the
/// geometry of each offset with `u32` indices. [`arrays`](Self::arrays) borrows them as
/// the `tetraleaf_kernels::rotation::RotationArrays` that `RotationTables::upload` takes;
/// public for tests and reports that launch the kernel themselves.
#[derive(Clone, Debug)]
pub struct RotationHostArrays<T> {
    p: usize,
    forward: Vec<T>,
    backward: Vec<T>,
    azimuth: Vec<T>,
    coaxial: Vec<T>,
    pub(super) shifts: Vec<DeviceShift>,
}

impl<T: DeviceScalar> RotationHostArrays<T> {
    /// Copies the arrays of `tables` (the M2L family, `RotationTables::tables(Operator::M2l)`;
    /// any family converts the same way).
    ///
    /// # Panics
    ///
    /// If a table index does not fit in `u32`.
    pub fn new(tables: &ShiftTables<T>) -> Self {
        fn concat<T: Copy>(count: usize, piece: impl Fn(usize) -> Vec<T>) -> Vec<T> {
            (0..count).flat_map(piece).collect()
        }
        let index = |i: usize| u32::try_from(i).expect("a table index fits in u32");
        Self {
            p: tables.p(),
            forward: concat(tables.polar_count(), |i| tables.forward_blocks(i).to_vec()),
            backward: concat(tables.polar_count(), |i| tables.backward_blocks(i).to_vec()),
            azimuth: concat(tables.azimuth_count(), |i| {
                tables.azimuth_factors(i).to_vec()
            }),
            coaxial: concat(tables.distance_count(), |i| {
                tables.coaxial_factors(i).to_vec()
            }),
            shifts: (0..tables.count())
                .map(|d| {
                    let shift = tables.shift(d);
                    DeviceShift {
                        alignment: match shift.alignment {
                            Alignment::Up => DeviceAlignment::Up,
                            Alignment::Down => DeviceAlignment::Down,
                            Alignment::Rotated { polar, azimuth } => DeviceAlignment::Rotated {
                                polar: index(polar),
                                azimuth: index(azimuth),
                            },
                        },
                        distance: index(shift.distance),
                    }
                })
                .collect(),
        }
    }

    /// The arrays, borrowed.
    pub fn arrays(&self) -> RotationArrays<'_, T> {
        RotationArrays {
            p: self.p,
            forward: &self.forward,
            backward: &self.backward,
            azimuth: &self.azimuth,
            coaxial: &self.coaxial,
            shifts: &self.shifts,
        }
    }
}
