//! P2P and the leaf operators on the device (Helmholtz CH7.2c, CH7.3d; the parent module's "P2P on the
//! device" and "The leaf operators on the device").

use std::ops::Range;

use tetraleaf_kernels::helmholtz_leaf::{
    HELMHOLTZ_LEAF_MAX_DEGREE, HelmholtzL2pInputs, HelmholtzLeafKind, HelmholtzLeafLevel,
    HelmholtzM2pInputs, HelmholtzP2lInputs, HelmholtzP2mInputs, default_layout_for, helmholtz_l2p,
    helmholtz_m2p, helmholtz_p2l, helmholtz_p2m,
};
use tetraleaf_kernels::helmholtz_p2p::{HelmholtzP2pInputs, HelmholtzP2pKind, helmholtz_p2p};
use tetraleaf_kernels::leaf::LeafLayout;
use tetraleaf_kernels::p2p::P2pLayout;
use tetraleaf_kernels::{BackendKind, Device};
use tetraleaf_math::Complex;
use tetraleaf_plan::operator::FmmSizes;
use tetraleaf_ref::helmholtz::Level;

use crate::fmm::{OperatorKind, Placement};
use crate::helmholtz::WavenumberKind;

use super::{ATTACHED, HelmholtzDevice, HelmholtzDriver, Stores, values_of};
use crate::device_shared::source_kind;

/// Whether the device's leaf kernels take degree `p` (module documentation, "The leaf
/// operators on the device"): a call above runs the host operator.
pub(super) fn within_leaf_degrees(p: usize) -> bool {
    p <= HELMHOLTZ_LEAF_MAX_DEGREE
}

/// The stored form's s and β of `Level::new(k̂, radius)` (`tetraleaf_ref::helmholtz::Level`), as
/// the host's leaf calls form them.
pub(super) fn leaf_level(k: Complex<f64>, radius: f64) -> HelmholtzLeafLevel {
    let level = Level::new(k, radius);
    HelmholtzLeafLevel {
        scale: level.scale(),
        damping: level.damping(),
    }
}

/// The P2P layout on `device` (module documentation, "P2P on the device"): a cube of one unit
/// on the CPU runtime, the default of `tetraleaf-kernels` elsewhere.
pub(super) fn p2p_layout(device: &Device) -> P2pLayout {
    match device.info().backend {
        BackendKind::Cpu => P2pLayout::Cube { units: 1 },
        _ => P2pLayout::default_for(device.info()),
    }
}

impl HelmholtzDevice {
    /// The device P2P of `level` on `leaves` (module documentation, "P2P on the device"): one
    /// launch, none where the level's near view has no entry or the leaves hold no target.
    pub(super) fn p2p_on_device(&mut self, level: usize, leaves: Range<usize>) {
        let stores = self.stores.as_mut().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        let near = &stores.views.near[level];
        if values.is_empty() || near.is_empty() {
            return;
        }
        assert_eq!(
            near.nrows(),
            leaves.len(),
            "the level's near view, a row per leaf"
        );
        let densities = self.host.densities();
        let [re, im] = stores.views.k_hat[level];
        let kind = if self.host.wavenumber().kind() == WavenumberKind::Yukawa {
            HelmholtzP2pKind::Yukawa {
                kappa: im,
                columns: densities.columns(),
            }
        } else {
            HelmholtzP2pKind::Complex {
                k: [re, im],
                charges: densities.columns() / densities.vectors(),
                vectors: densities.vectors(),
            }
        };
        let inputs = HelmholtzP2pInputs {
            near,
            first_leaf: leaves.start,
            leaves: &stores.views.leaves,
            source_offsets: &stores.views.source_offsets,
            sources: stores.sources.as_slice(),
            target_offsets: &stores.views.target_offsets,
            target_input: stores.target_input.as_slice(),
            kind,
            source_kind: source_kind(densities.sources()),
        };
        let (layout, gradients) = (self.layout, self.host.gradients());
        let output = stores.target_output.as_slice_mut();
        self.link
            .run(|d| helmholtz_p2p(d, layout, gradients, &inputs, output));
    }
}

impl HelmholtzDevice {
    /// Whether a call of `kind` at leaf degree `p` runs on the device: placed there, and p within
    /// the kernels' degrees (module documentation, "The leaf operators on the device").
    pub(super) fn leaf_on_device(&self, kind: OperatorKind, p: usize) -> bool {
        self.placement(kind) == Placement::Device && within_leaf_degrees(p)
    }

    /// The path of a leaf call at k̂ = `k` (the densities' columns and planes; on Yukawa the real
    /// path at κ̂ = Im k̂).
    pub(super) fn leaf_kind(&self, k: Complex<f64>) -> HelmholtzLeafKind {
        let densities = self.host.densities();
        if self.host.wavenumber().kind() == WavenumberKind::Yukawa {
            HelmholtzLeafKind::Yukawa {
                kappa: k.im,
                columns: densities.columns(),
            }
        } else {
            HelmholtzLeafKind::Complex {
                k: [k.re, k.im],
                charges: densities.columns() / densities.vectors(),
                vectors: densities.vectors(),
                multipole_planes: densities.multipole_planes(),
            }
        }
    }

    /// k̂ = k r_l of `level`'s boxes, P2M's and L2P's (`Densities::leaf_level`'s product).
    pub(super) fn box_k(&self, level: usize) -> Complex<f64> {
        let (k, r) = (self.host.wavenumber(), self.host.radius(level));
        Complex::new(k.re() * r, k.im() * r)
    }

    /// The layout of a leaf call at degree p: `default_layout_for` of the densities' sources.
    pub(super) fn leaf_layout(&self, p: usize) -> LeafLayout {
        let sources = source_kind(self.host.densities().sources());
        default_layout_for(self.link.device.info(), p, sources)
    }

    /// The device P2M of `level` into `multipoles`, the level's host store (module documentation,
    /// "The leaf operators on the device"): the level's multipoles up, one launch, the level's
    /// multipoles down. False, and nothing done, where the degree asks for the host operator.
    pub(super) fn p2m_on_device(&mut self, level: usize, multipoles: &mut [f64]) -> bool {
        let p = self.host.leaf_degree(level);
        if !self.leaf_on_device(OperatorKind::P2m, p) {
            return false;
        }
        let stores = self.stores.as_ref().expect(ATTACHED);
        if self.host.skips(OperatorKind::P2m, level, false) || stores.views.p2m[level].is_empty() {
            return true;
        }
        let k = self.box_k(level);
        let (kind, layout) = (self.leaf_kind(k), self.leaf_layout(p));
        let sources = source_kind(self.host.densities().sources());
        let q = self.host.degree(level);
        let Stores {
            sources: store,
            expansions,
            views,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let n = multipoles.len();
        let inputs = HelmholtzP2mInputs {
            view: &views.p2m[level],
            source_offsets: &views.source_offsets,
            sources: store.as_slice(),
            source_kind: sources,
            kind,
            level: leaf_level(k, 1.0),
            degree: p,
            stride_degree: q,
        };
        self.link
            .run(|d| d.write(expansions.slice_mut(..n), multipoles));
        self.link
            .run(|d| helmholtz_p2m(d, layout, &inputs, expansions.slice_mut(..n)));
        self.link
            .run(|d| d.download(expansions.slice(..n), multipoles));
        true
    }

    /// The device P2L of `level` into `locals`, the level's local window from box `first_box`
    /// (module documentation, "The leaf operators on the device"): the window's locals up, one
    /// launch, the window's locals down. False, and nothing done, where the degree asks for the
    /// host operator.
    pub(super) fn p2l_on_device(
        &mut self,
        level: usize,
        first_box: usize,
        locals: &mut [f64],
    ) -> bool {
        let p = self.host.leaf_degree(level);
        if !self.leaf_on_device(OperatorKind::P2l, p) {
            return false;
        }
        let stores = self.stores.as_ref().expect(ATTACHED);
        let view = &stores.views.x[level];
        if self.host.skips(OperatorKind::P2l, level, false) || view.is_empty() {
            return true;
        }
        assert_eq!(
            locals.len(),
            view.nrows() * self.host.local_size(level),
            "the P2L view, a row per box of the local window"
        );
        // The X leaves lie one level up: k̂ of their level, their units (r̂(t|s) = 1/2).
        let k = self.host.tables().k_hat(level - 1);
        let (kind, layout) = (self.leaf_kind(k), self.leaf_layout(p));
        let sources = source_kind(self.host.densities().sources());
        let q = self.host.degree(level);
        let Stores {
            sources: store,
            expansions,
            views,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let n = locals.len();
        let inputs = HelmholtzP2lInputs {
            view: &views.x[level],
            box_level: level,
            first_box,
            boxes: &views.boxes,
            leaves: &views.leaves,
            source_offsets: &views.source_offsets,
            sources: store.as_slice(),
            source_kind: sources,
            kind,
            level: leaf_level(k, 0.5),
            degree: p,
            stride_degree: q,
        };
        self.link
            .run(|d| d.write(expansions.slice_mut(..n), locals));
        self.link
            .run(|d| helmholtz_p2l(d, layout, &inputs, expansions.slice_mut(..n)));
        self.link.run(|d| d.download(expansions.slice(..n), locals));
        true
    }

    /// The device L2P of `level` on `leaves` from `locals`, the level's local window from box
    /// `first_box` (module documentation, "The leaf operators on the device"): the window's
    /// locals up, one launch into the device target output. False, and nothing done, where the
    /// degree asks for the host operator.
    pub(super) fn l2p_on_device(
        &mut self,
        level: usize,
        leaves: Range<usize>,
        first_box: usize,
        locals: &[f64],
    ) -> bool {
        let p = self.host.leaf_degree(level);
        if !self.leaf_on_device(OperatorKind::L2p, p) {
            return false;
        }
        let stores = self.stores.as_ref().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        let view = &stores.views.l2p[level];
        if self.host.skips(OperatorKind::L2p, level, false) || values.is_empty() || view.is_empty()
        {
            return true;
        }
        assert_eq!(view.nrows(), leaves.len(), "the L2P view, a row per leaf");
        let k = self.box_k(level);
        let (kind, layout) = (self.leaf_kind(k), self.leaf_layout(p));
        let (q, gradients) = (self.host.degree(level), self.host.gradients());
        let Stores {
            target_input,
            target_output,
            expansions,
            views,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let n = locals.len();
        let inputs = HelmholtzL2pInputs {
            view: &views.l2p[level],
            first_leaf: leaves.start,
            first_box,
            target_offsets: &views.target_offsets,
            target_input: target_input.as_slice(),
            kind,
            level: leaf_level(k, 1.0),
            degree: p,
            stride_degree: q,
        };
        self.link
            .run(|d| d.write(expansions.slice_mut(..n), locals));
        let output = target_output.as_slice_mut();
        self.link
            .run(|d| helmholtz_l2p(d, layout, gradients, &inputs, expansions.slice(..n), output));
        true
    }

    /// The device M2P of `level` on `leaves` from `multipoles`, level + 1's host store (module
    /// documentation, "The leaf operators on the device"): those multipoles up, one launch into
    /// the device target output. False, and nothing done, where the degree asks for the host
    /// operator.
    pub(super) fn m2p_on_device(
        &mut self,
        level: usize,
        leaves: Range<usize>,
        multipoles: &[f64],
    ) -> bool {
        if self.placement(OperatorKind::M2p) == Placement::Host {
            return false;
        }
        let stores = self.stores.as_ref().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        let view = &stores.views.w[level];
        if self.host.skips(OperatorKind::M2p, level, false) || values.is_empty() || view.is_empty()
        {
            return true;
        }
        // A non-empty W list names boxes of level + 1, which then exists.
        let p = self.host.leaf_degree(level + 1);
        if !within_leaf_degrees(p) {
            return false;
        }
        assert_eq!(view.nrows(), leaves.len(), "the M2P view, a row per leaf");
        // The target leaves' k̂ and units (r̂(s|t) = 1/2); the degree the W boxes' level's.
        let k = self.host.tables().k_hat(level);
        let (kind, layout) = (self.leaf_kind(k), self.leaf_layout(p));
        let (q, gradients) = (self.host.degree(level + 1), self.host.gradients());
        let Stores {
            target_input,
            target_output,
            expansions,
            views,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let n = multipoles.len();
        let inputs = HelmholtzM2pInputs {
            view: &views.w[level],
            box_level: level + 1,
            first_leaf: leaves.start,
            boxes: &views.boxes,
            leaves: &views.leaves,
            target_offsets: &views.target_offsets,
            target_input: target_input.as_slice(),
            kind,
            level: leaf_level(k, 0.5),
            degree: p,
            stride_degree: q,
        };
        self.link
            .run(|d| d.write(expansions.slice_mut(..n), multipoles));
        let output = target_output.as_slice_mut();
        self.link
            .run(|d| helmholtz_m2p(d, layout, gradients, &inputs, expansions.slice(..n), output));
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The leaf kernels' degrees: to `HELMHOLTZ_LEAF_MAX_DEGREE` on the device, above it the host
    /// operator (module documentation, "The leaf operators on the device").
    #[test]
    fn the_largest_leaf_degree_on_the_device() {
        assert!(within_leaf_degrees(0));
        assert!(within_leaf_degrees(HELMHOLTZ_LEAF_MAX_DEGREE));
        assert!(!within_leaf_degrees(HELMHOLTZ_LEAF_MAX_DEGREE + 1));
    }
}
