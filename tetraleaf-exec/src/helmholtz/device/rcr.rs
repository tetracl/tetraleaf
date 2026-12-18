//! The RCR translations on the device (Helmholtz CH7.1b; the parent module's "The translations on
//! the device"): M2M, L2L and Rotation's M2L on `tetraleaf_kernels::helmholtz_rcr`.

use tetraleaf_kernels::helmholtz_rcr::{
    HelmholtzRcrArrays, HelmholtzRcrInputs, HelmholtzRcrKind, HelmholtzRcrPlan, HelmholtzRcrTables,
    RcrLayout, RcrSelector, helmholtz_rcr, rcr_max_degree,
};
use tetraleaf_kernels::view::GroupedView;
use tetraleaf_math::orthonormal::rotation::{
    Scratch as BlockScratch, compact_blocks_len, y_blocks,
};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, OCTANT_COUNT};
use tetraleaf_tables::helmholtz::HelmholtzTables;
use tetraleaf_tables::helmholtz::device::{RcrStep, ShiftGeometry};

use crate::device::{DataKind, DeviceScalar};
use crate::fmm::{FmmError, OperatorKind, Placement};

use super::{ATTACHED, GroupedHost, HelmholtzDevice, HelmholtzDriver, Stores};

/// A translation of the RCR tables (Helmholtz CH7.1b).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Translation {
    /// M2M into the level from its children.
    M2m,
    /// L2L into the level from its parents.
    L2l,
    /// M2L on the level.
    M2l,
}

/// The device kernel's arrays of `translation` into (or on) `level` of `tables`
/// (`tetraleaf_tables::helmholtz::device`): its coaxial steps, its block sets (the M2L's formed
/// by `y_blocks` where the level holds none, as the application forms them) and a selector per
/// group (octant or offset index).
pub(super) struct RcrHostArrays<T: DeviceScalar> {
    pub(super) p_in: usize,
    pub(super) p_out: usize,
    pub(super) re: Vec<T>,
    pub(super) im: Vec<T>,
    pub(super) blocks: Vec<T>,
    pub(super) block_len: usize,
    pub(super) selectors: Vec<RcrSelector<T>>,
}

impl<T: DeviceScalar> RcrHostArrays<T> {
    pub(super) fn of(tables: &HelmholtzTables<T>, translation: Translation, level: usize) -> Self {
        let (geometry, steps, sets): (Vec<ShiftGeometry<T>>, Vec<RcrStep>, Vec<Vec<T>>) =
            match translation {
                Translation::M2m => (
                    (0..OCTANT_COUNT)
                        .map(|o| tables.octant_geometry(o, false))
                        .collect(),
                    vec![RcrStep::M2m(level)],
                    (0..2)
                        .map(|key| tables.pair_blocks(level, key).to_vec())
                        .collect(),
                ),
                Translation::L2l => (
                    (0..OCTANT_COUNT)
                        .map(|o| tables.octant_geometry(o, true))
                        .collect(),
                    vec![RcrStep::L2l(level)],
                    (0..2)
                        .map(|key| tables.pair_blocks(level - 1, key).to_vec())
                        .collect(),
                ),
                Translation::M2l => {
                    let q = tables.m2l_degree(level);
                    let mut scratch = BlockScratch::new(q);
                    let sets = (0..tables.m2l_polar_angles())
                        .map(|angle| match tables.m2l_blocks(level, angle) {
                            Some(blocks) => blocks.to_vec(),
                            None => {
                                let (c, s) = tables.m2l_angle(angle);
                                let mut out = vec![T::zero(); compact_blocks_len(q)];
                                y_blocks(q, c, s, &mut out, &mut scratch);
                                out
                            }
                        })
                        .collect();
                    (
                        (0..M2L_OFFSET_COUNT)
                            .map(|d| tables.m2l_geometry(d))
                            .collect(),
                        (0..tables.m2l_distances())
                            .map(|distance| RcrStep::M2l(level, distance))
                            .collect(),
                        sets,
                    )
                }
            };
        let (mut re, mut im) = (Vec::new(), Vec::new());
        let (mut p_in, mut p_out) = (0, 0);
        for step in steps {
            let arrays = tables.coaxial(step);
            (p_in, p_out) = (arrays.p_in, arrays.p_out);
            re.extend_from_slice(arrays.re);
            im.extend_from_slice(arrays.im);
        }
        let block_len = sets.iter().map(Vec::len).max().unwrap_or(0);
        // The octant sets of a level pair share their degree; the M2L's are all at q_l.
        assert!(
            sets.iter().all(|set| set.len() == block_len),
            "the block sets of one level call share their length"
        );
        let selectors = geometry
            .iter()
            .map(|g| RcrSelector {
                step: g.step as u32,
                blocks: g.blocks as u32,
                cos_phi: g.cos_phi,
                sin_phi: g.sin_phi,
            })
            .collect();
        Self {
            p_in,
            p_out,
            re,
            im,
            blocks: sets.concat(),
            block_len,
            selectors,
        }
    }

    pub(super) fn arrays(&self) -> HelmholtzRcrArrays<'_, T> {
        HelmholtzRcrArrays {
            p_in: self.p_in,
            p_out: self.p_out,
            coaxial_re: &self.re,
            coaxial_im: &self.im,
            blocks: &self.blocks,
            block_len: self.block_len,
            selectors: &self.selectors,
        }
    }

    /// The kernel's path for `planes` input planes: real for real steps (real k's M2M and L2L,
    /// every step of Yukawa), complex else.
    pub(super) fn kind(&self, planes: usize) -> HelmholtzRcrKind {
        if self.im.is_empty() {
            HelmholtzRcrKind::Real { planes }
        } else {
            HelmholtzRcrKind::Complex { in_planes: planes }
        }
    }
}

/// Whether the device's RCR kernels take a call of degree `p` on the path `kind` (module
/// documentation, "The translations on the device"): the working vectors in the device's shared
/// memory (`rcr_max_degree`); a level above runs the host operator.
pub(super) fn within_rcr_degrees(
    info: &tetraleaf_kernels::DeviceInfo,
    p: usize,
    kind: HelmholtzRcrKind,
) -> bool {
    rcr_max_degree(info, kind).is_some_and(|max| p <= max)
}

/// A grouped view on the device and its schedule (Helmholtz CH7.1b).
pub(super) struct RcrView {
    pub(super) view: GroupedView,
    pub(super) plan: HelmholtzRcrPlan,
}

/// One level's translation on the device (Helmholtz CH7.1b): its tables, path, columns and
/// stride degrees, and its views (M2M's two passes; one for L2L and M2L).
pub(super) struct RcrCall<T: DeviceScalar> {
    pub(super) tables: HelmholtzRcrTables<T>,
    pub(super) kind: HelmholtzRcrKind,
    pub(super) vectors: usize,
    /// The stride degrees of the input and the output expansions.
    pub(super) degrees: (usize, usize),
    /// The box of the input region's first box: 0 for the multipoles, the parent window's start
    /// for L2L.
    pub(super) first_input: usize,
    pub(super) layout: RcrLayout,
    pub(super) views: Vec<RcrView>,
}

impl<T: DeviceScalar> HelmholtzDevice<T> {
    /// One level's translation on the device, or `None` where it runs on the host: its kind on
    /// the host, a level the host skips (pruned; the override `Off` is `rotation_level`'s), no
    /// entry in its views, or a degree above the kernels'. `bound` is the boxes the views' inputs
    /// address and `first_input` the input region's first box.
    pub(super) fn rcr_call(
        &mut self,
        translation: Translation,
        level: usize,
        grouped: &[&GroupedHost],
        bound: usize,
        first_input: usize,
    ) -> Result<Option<RcrCall<T>>, FmmError> {
        let kind = match translation {
            Translation::M2m => OperatorKind::M2m,
            Translation::L2l => OperatorKind::L2l,
            Translation::M2l => OperatorKind::M2l,
        };
        if self.placement(kind) != Placement::Device
            || self.host.skips(kind, level, false)
            || grouped.iter().all(|g| g.is_empty())
        {
            return Ok(None);
        }
        let tables = self.host.tables();
        let arrays = RcrHostArrays::of(tables, translation, level);
        let (planes, vectors) = match translation {
            Translation::L2l => self.host.local_columns(),
            Translation::M2m | Translation::M2l => self.host.multipole_columns(),
        };
        let path = arrays.kind(planes);
        let p = arrays.p_in.max(arrays.p_out);
        let info = self.link.device.info().clone();
        if !within_rcr_degrees(&info, p, path) {
            return Ok(None);
        }
        let degrees = match translation {
            Translation::M2m => (tables.m2l_degree(level + 1), tables.m2l_degree(level)),
            Translation::L2l => (tables.m2l_degree(level - 1), tables.m2l_degree(level)),
            Translation::M2l => (tables.m2l_degree(level), tables.m2l_degree(level)),
        };
        let device_tables = self.link.build(DataKind::Tables, |d| {
            HelmholtzRcrTables::upload(d, &arrays.arrays())
        })?;
        let mut device_views = Vec::with_capacity(grouped.len());
        for g in grouped {
            let host = g.arrays();
            device_views.push(RcrView {
                view: self
                    .link
                    .build(DataKind::Indices, |d| GroupedView::upload(d, &host, bound))?,
                plan: self.link.build(DataKind::Indices, |d| {
                    HelmholtzRcrPlan::new(d, &host, bound)
                })?,
            });
        }
        Ok(Some(RcrCall {
            tables: device_tables,
            kind: path,
            vectors,
            degrees,
            first_input,
            layout: RcrLayout::default_for(&info, p),
            views: device_views,
        }))
    }

    /// The device's `translation` into (or on) `level` through view `view` (M2M's pass; 0 else),
    /// on the device's stores (module documentation, "The translations on the device"): one
    /// launch, from level + 1's multipoles into the level's (M2M), from level − 1's window's locals
    /// into the level's (L2L), from the level's multipoles into its window's locals (M2L). False,
    /// and nothing done, where the level's translation runs on the host.
    pub(super) fn translate_on_device(
        &mut self,
        translation: Translation,
        level: usize,
        view: usize,
    ) -> bool {
        let Stores {
            multipoles,
            locals,
            translations,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let calls = match translation {
            Translation::M2m => &translations.m2m,
            Translation::L2l => &translations.l2l,
            Translation::M2l => &translations.m2l,
        };
        let Some(call) = calls[level].as_ref() else {
            return false;
        };
        let RcrView { view, plan } = &call.views[view];
        if plan.is_empty() {
            return true;
        }
        let (input, output) = match translation {
            Translation::M2m => multipoles.pair(level + 1, level),
            Translation::L2l => locals.pair(level - 1, level),
            Translation::M2l => (multipoles.slice(level), locals.slice_mut(level)),
        };
        let rcr = HelmholtzRcrInputs {
            plan,
            view,
            tables: &call.tables,
            kind: call.kind,
            vectors: call.vectors,
            input_degree: call.degrees.0,
            output_degree: call.degrees.1,
            first_input: call.first_input,
            input,
        };
        let layout = call.layout;
        self.link
            .run(DataKind::Output, |d| helmholtz_rcr(d, layout, &rcr, output));
        true
    }
}

#[cfg(test)]
mod tests {
    use tetraleaf_kernels::BackendKind;

    use super::*;

    /// The translations' degrees: to `rcr_max_degree` of the device and the path, above it the
    /// host operator (module documentation, "The translations on the device").
    #[test]
    fn the_largest_rcr_degree_on_the_device() {
        let mut info = tetraleaf_kernels::DeviceInfo {
            backend: BackendKind::Cuda,
            name: "test".into(),
            compiler: "test".into(),
            cubecl_version: "test",
            f32: true,
            f64: true,
            plane_size: (1, 1),
            max_shared_memory: 32 * 1024,
            max_units_per_cube: 4,
            max_cube_count: (65_535, 65_535, 65_535),
            max_memory: None,
        };
        let complex = HelmholtzRcrKind::Complex { in_planes: 2 };
        let real = HelmholtzRcrKind::Real { planes: 1 };
        assert!(within_rcr_degrees(&info, 31, complex));
        assert!(!within_rcr_degrees(&info, 32, complex));
        assert!(within_rcr_degrees(&info, 31, real));
        info.max_shared_memory = 232_448;
        assert!(within_rcr_degrees(&info, 84, complex));
        assert!(!within_rcr_degrees(&info, 85, complex));
        assert!(within_rcr_degrees(&info, 119, real));
        info.max_shared_memory = 0;
        assert!(!within_rcr_degrees(&info, 0, real));
    }
}
