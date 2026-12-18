//! The diagonal form's M2L on the device (Helmholtz CH7.4b; the parent module's "The diagonal form
//! on the device").

use std::ops::Range;

use tetraleaf_kernels::helmholtz_diagonal::{
    DiagonalColumns, DiagonalConversionArrays, DiagonalConversions, DiagonalLayout, DiagonalOffset,
    DiagonalPairs, DiagonalScratch, DiagonalTransferArrays, DiagonalTransfers, SampleColumns,
    diagonal_f2r, diagonal_pairs, diagonal_s2f,
};
use tetraleaf_kernels::helmholtz_rcr::{HelmholtzRcrInputs, helmholtz_rcr};
use tetraleaf_kernels::{DeviceBuffer, IndexBuffer, movement};
use tetraleaf_plan::operator::FmmSizes;
use tetraleaf_tables::geometry::M2L_OFFSET_COUNT;
use tetraleaf_tables::helmholtz::HelmholtzScratch;
use tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT;

use crate::device::DataKind;
use crate::fmm::{FmmError, OperatorKind, Placement};

use super::{
    ATTACHED, Expansion, GroupedHost, HelmholtzDevice, HelmholtzDriver, RcrCall, RcrView, Stores,
    Translation,
};

/// The bytes of each of a diagonal level's working buffers on the device (Helmholtz CH7.4b): the
/// scratch of a batch of S → F or F → R columns, and the accumulators of a chunk of targets. A
/// batch or chunk holds at least one box's vectors.
pub(super) const DIAGONAL_DEVICE_BUDGET: usize = 256 << 20;

/// One diagonal level's M2L on the device (Helmholtz CH7.4b; module documentation, "The diagonal
/// form on the device").
pub(super) struct DiagonalCall {
    pub(super) conversions: DiagonalConversions<f64>,
    pub(super) transfers: DiagonalTransfers<f64>,
    /// The slots: the level's sources with a diagonal pair, ascending box index.
    pub(super) slots: IndexBuffer,
    pub(super) nslots: usize,
    /// The targets with a diagonal pair, as box indices of the level, ascending.
    pub(super) targets: IndexBuffer,
    pub(super) ntargets: usize,
    /// Per target with a diagonal pair its diagonal entries (slot, offset) in row order.
    pub(super) pairs: DiagonalPairs,
    /// The level's other pairs on `helmholtz_rcr`, where its degree is within the kernels'.
    pub(super) rcr: Option<RcrCall>,
    /// The level's other pairs on the host after the download, per window row (source, offset)
    /// in row order, where `rcr` is `None` and there are some.
    pub(super) host_rcr: Option<GroupedHost>,
    /// The host's RCR scratch for `host_rcr`.
    pub(super) host_scratch: Option<HelmholtzScratch<f64>>,
    /// Every slot's signatures, slot · m + v at a stride of the level's samples.
    pub(super) signatures: DeviceBuffer<f64>,
    /// The accumulators of a chunk of targets.
    pub(super) accumulators: DeviceBuffer<f64>,
    pub(super) scratch: DiagonalScratch<f64>,
    pub(super) layout: DiagonalLayout,
    /// The slots per S → F batch and the targets per chunk.
    pub(super) batch: usize,
    pub(super) chunk: usize,
    pub(super) planes: usize,
    pub(super) vectors: usize,
    pub(super) p: usize,
    pub(super) samples: usize,
    /// The first box of the level's local window (the locals' region).
    pub(super) window_start: usize,
}

impl HelmholtzDevice {
    /// One diagonal level's M2L on the device, or `None` where it runs on the host (module
    /// documentation, "The diagonal form on the device"): M2L on the host, a level whose M2L
    /// level call is not the diagonal form's, one without a V pair, or one whose slots' signatures
    /// exceed the kernels' 32-bit index range. `v` is the level's V view
    /// re-based to its local `window`; the sources address `nboxes` boxes from box 0.
    pub(super) fn diagonal_call(
        &mut self,
        level: usize,
        v: &GroupedHost,
        window: &Range<usize>,
        nboxes: usize,
    ) -> Result<Option<DiagonalCall>, FmmError> {
        if self.placement(OperatorKind::M2l) != Placement::Device || v.is_empty() {
            return Ok(None);
        }
        let Some(form) = self.host.diagonal_device_level(level) else {
            return Ok(None);
        };
        let m2l = &form.m2l;
        let diagonal = |d: usize| m2l.has_offset(d);
        // The slots, ascending box index, as the host's level call numbers them.
        let mut slot_of = vec![u32::MAX; nboxes];
        for (&s, &d) in v.sources.iter().zip(&v.groups) {
            if diagonal(d as usize) {
                slot_of[s as usize] = 0;
            }
        }
        let mut slots = Vec::new();
        for (s, slot) in slot_of.iter_mut().enumerate() {
            if *slot == 0 {
                *slot = u32::try_from(slots.len()).expect("a slot fits in u32");
                slots.push(u32::try_from(s).expect("a box index fits in u32"));
            }
        }
        // The targets with a diagonal pair, their diagonal entries in row order.
        let (mut targets, mut row_offsets) = (Vec::new(), vec![0u32]);
        let (mut pair_slots, mut pair_offsets) = (Vec::new(), Vec::new());
        for (r, row) in v.row_offsets.windows(2).enumerate() {
            let before = pair_slots.len();
            for e in row[0] as usize..row[1] as usize {
                let d = v.groups[e];
                if diagonal(d as usize) {
                    pair_slots.push(slot_of[v.sources[e] as usize]);
                    pair_offsets.push(d);
                }
            }
            if pair_slots.len() > before {
                targets.push(u32::try_from(window.start + r).expect("a box index fits in u32"));
                row_offsets.push(u32::try_from(pair_slots.len()).expect("the entries fit in u32"));
            }
        }
        let rest = v.keep_groups(|d| !diagonal(d));
        let conversions = &*form.conversions;
        let (p, samples) = (conversions.degree(), conversions.samples());
        let densities = self.host.densities();
        let (planes, vectors) = (densities.multipole_planes(), densities.vectors());
        assert_eq!(
            self.host.multipole_size(level),
            vectors * planes * (p + 1) * (p + 1),
            "a diagonal level's multipoles are of its degree"
        );
        assert_eq!(
            self.host.local_size(level),
            vectors * 2 * (p + 1) * (p + 1),
            "a diagonal level's locals are of its degree"
        );
        // The slots' signatures beyond the kernels' 32-bit index range: the level on the host.
        if u32::try_from(2 * slots.len() * vectors * samples).is_err() {
            return Ok(None);
        }
        // The tables' arrays.
        let map: Vec<_> = conversions.azimuth_map().collect();
        let conversion_arrays = DiagonalConversionArrays {
            p,
            azimuths: conversions.azimuths(),
            bases: conversions.bases(),
            legendre: conversions.legendre_values(),
            legendre_at: conversions.legendre_offsets(),
            phi: conversions.phi_values(),
            phi_at: conversions.phi_offsets(),
            map: &map,
        };
        let mut values = Vec::new();
        let mut class_start = [None; CLASS_COUNT];
        for (c, start) in class_start.iter_mut().enumerate() {
            if let Some(w) = m2l.class_samples(c) {
                *start = Some(values.len() / 2);
                values.extend(w.iter().flat_map(|z| [z.re, z.im]));
            }
        }
        let offsets: Vec<DiagonalOffset> = (0..M2L_OFFSET_COUNT)
            .map(|d| {
                let map = m2l.offset_map(d);
                DiagonalOffset {
                    class_start: class_start[map.class],
                    flip_rings: map.flip_rings,
                    start: map.start,
                    reverse: map.reverse,
                }
            })
            .collect();
        let transfer_arrays = DiagonalTransferArrays {
            p,
            azimuths: conversions.azimuths(),
            values: &values,
            offsets: &offsets,
        };
        let link = &mut self.link;
        let device_conversions = link.build(DataKind::Tables, |d| {
            DiagonalConversions::upload(d, &conversion_arrays)
        })?;
        let transfers = link.build(DataKind::Tables, |d| {
            DiagonalTransfers::upload(d, &transfer_arrays)
        })?;
        let (nslots, ntargets) = (slots.len(), targets.len());
        let pairs = link.build(DataKind::Indices, |d| {
            DiagonalPairs::upload(
                d,
                &row_offsets,
                &pair_slots,
                &pair_offsets,
                nslots,
                &transfers,
            )
        })?;
        // The batches and chunks under the budget, at least one box's vectors each.
        let per_column = DiagonalScratch::<f64>::bytes(p, conversions.azimuths(), 1) as usize;
        let per_target = 2 * vectors * samples * size_of::<f64>();
        let batch = (DIAGONAL_DEVICE_BUDGET / (per_column * vectors)).clamp(1, nslots.max(1));
        let chunk = (DIAGONAL_DEVICE_BUDGET / (per_column * vectors))
            .min(DIAGONAL_DEVICE_BUDGET / per_target)
            .clamp(1, ntargets.max(1));
        let scratch = link.build(DataKind::Output, |d| {
            DiagonalScratch::new(d, &device_conversions, batch.max(chunk) * vectors)
        })?;
        let signatures = link.build(DataKind::Output, |d| {
            d.alloc::<f64>((2 * nslots * vectors * samples).max(1))
        })?;
        let accumulators = link.build(DataKind::Output, |d| {
            d.alloc::<f64>((2 * chunk * vectors * samples).max(1))
        })?;
        let slots_buffer = link.build(DataKind::Indices, |d| d.upload_indices(&slots))?;
        let targets_buffer = link.build(DataKind::Indices, |d| d.upload_indices(&targets))?;
        let layout = DiagonalLayout::default_for(link.device.info());
        // The level's other pairs: on `helmholtz_rcr` within its degrees, else on the host.
        let rcr = if rest.is_empty() || self.diagonal_rcr_on_host {
            None
        } else {
            self.rcr_call(Translation::M2l, level, &[&rest], nboxes, 0)?
        };
        let (host_rcr, host_scratch) = if rcr.is_none() && !rest.is_empty() {
            (Some(rest), Some(self.host.tables().scratch()))
        } else {
            (None, None)
        };
        Ok(Some(DiagonalCall {
            conversions: device_conversions,
            transfers,
            slots: slots_buffer,
            nslots,
            targets: targets_buffer,
            ntargets,
            pairs,
            rcr,
            host_rcr,
            host_scratch,
            signatures,
            accumulators,
            scratch,
            layout,
            batch,
            chunk,
            planes,
            vectors,
            p,
            samples,
            window_start: window.start,
        }))
    }

    /// The device's M2L on a diagonal level (module documentation, "The diagonal form on the
    /// device") from the level's multipoles into its window's locals, on the device's stores: S → F
    /// of the slots in batches, per chunk of targets the pairs and F → R, the RCR pairs on
    /// `helmholtz_rcr`, then the RCR pairs the device does not take, on the host. Under the
    /// measurement setting `kind_sync` the S → F launches are timed between two syncs (Helmholtz
    /// CH7.8; review 2026-12-16, A33: the φ step's share of the call). False, and nothing done,
    /// where the level's M2L runs on the host.
    pub(super) fn diagonal_on_device(&mut self, level: usize) -> bool {
        let Stores {
            multipoles,
            locals,
            translations,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let Some(call) = translations.diagonal[level].as_mut() else {
            return false;
        };
        let before = self.link.device.counters().launches;
        let (m, samples) = (call.vectors, call.samples);
        let stride = SampleColumns { stride: samples };
        let layout = call.layout;
        let s2f = self.kind_sync.then(|| {
            self.link.run(DataKind::Output, |d| d.sync());
            std::time::Instant::now()
        });
        // S → F of the slots, a batch at a time.
        for b0 in (0..call.nslots).step_by(call.batch) {
            let b1 = (b0 + call.batch).min(call.nslots);
            let columns = DiagonalColumns {
                boxes: call.slots.slice(b0..b1),
                vectors: m,
                planes: call.planes,
                stride_degree: call.p,
                first_box: 0,
            };
            let out = call
                .signatures
                .slice_mut(2 * b0 * m * samples..2 * b1 * m * samples);
            let (conversions, scratch) = (&call.conversions, &mut call.scratch);
            self.link.run(DataKind::Output, |d| {
                diagonal_s2f(
                    d,
                    layout,
                    conversions,
                    &columns,
                    multipoles.slice(level),
                    scratch,
                    out,
                    stride,
                )
            });
        }
        if let Some(start) = s2f {
            self.link.run(DataKind::Output, |d| d.sync());
            self.diagonal_s2f += start.elapsed();
        }
        // The targets a chunk at a time: the accumulators zeroed, the pairs, F → R.
        for r0 in (0..call.ntargets).step_by(call.chunk) {
            let r1 = (r0 + call.chunk).min(call.ntargets);
            let len = 2 * (r1 - r0) * m * samples;
            self.link.run(DataKind::Output, |d| {
                movement::zero(d, call.accumulators.slice_mut(..len))
            });
            let (transfers, pairs) = (&call.transfers, &call.pairs);
            let (signatures, accumulators) = (&call.signatures, &mut call.accumulators);
            self.link.run(DataKind::Output, |d| {
                diagonal_pairs(
                    d,
                    transfers,
                    pairs,
                    r0..r1,
                    m,
                    signatures.as_slice(),
                    stride,
                    accumulators.slice_mut(..len),
                    stride,
                )
            });
            let columns = DiagonalColumns {
                boxes: call.targets.slice(r0..r1),
                vectors: m,
                planes: 2,
                stride_degree: call.p,
                first_box: call.window_start,
            };
            let (conversions, scratch) = (&call.conversions, &mut call.scratch);
            let accumulators = &call.accumulators;
            self.link.run(DataKind::Output, |d| {
                diagonal_f2r(
                    d,
                    layout,
                    conversions,
                    accumulators.slice(..len),
                    stride,
                    scratch,
                    &columns,
                    locals.slice_mut(level),
                )
            });
        }
        // The RCR pairs on the device, after F → R, each target's in row order.
        if let Some(rcr) = &call.rcr {
            let RcrView { view, plan } = &rcr.views[0];
            if !plan.is_empty() {
                let inputs = HelmholtzRcrInputs {
                    plan,
                    view,
                    tables: &rcr.tables,
                    kind: rcr.kind,
                    vectors: rcr.vectors,
                    input_degree: rcr.degrees.0,
                    output_degree: rcr.degrees.1,
                    first_input: rcr.first_input,
                    input: multipoles.slice(level),
                };
                let rcr_layout = rcr.layout;
                self.link.run(DataKind::Output, |d| {
                    helmholtz_rcr(d, rcr_layout, &inputs, locals.slice_mut(level))
                });
            }
        }
        self.diagonal_launches += self.link.device.counters().launches - before;
        // The RCR pairs the device does not take, on the host on the expansions' mirror, each
        // target's in row order.
        if call.host_rcr.is_some() {
            self.diagonal_host_rcr(level);
        }
        true
    }

    /// The other pairs of diagonal `level` that the device does not take (its degree above the RCR
    /// kernels'), on the host after the device's: the level's multipoles and window's locals
    /// downloaded into the expansions' mirror, `HelmholtzTables::m2l` per pair in row order
    /// (serial), the locals uploaded; counted as a host M2L call (`host_calls`).
    fn diagonal_host_rcr(&mut self, level: usize) {
        // A host M2L level call with work (review 2026-12-16, B44: `host_calls`).
        self.host_calls[OperatorKind::M2l as usize] += 1;
        self.fetch(Expansion::Multipoles, level);
        self.fetch(Expansion::Locals, level);
        let Stores {
            translations,
            expansions,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let call = translations.diagonal[level]
            .as_mut()
            .expect("a diagonal level");
        let mirror = expansions.as_mut().expect(ATTACHED);
        let (Some(rest), Some(scratch)) = (&call.host_rcr, call.host_scratch.as_mut()) else {
            return;
        };
        let tables = self.host.tables();
        let multipole_size = self.host.multipole_size(level);
        let local_size = self.host.local_size(level);
        let multipoles = mirror.multipoles.level(level);
        let multipoles = multipoles.as_slice();
        let mut locals = mirror.locals.level_mut(level);
        let locals = locals.as_mut_slice();
        self.diagonal_host_pairs += rest.sources.len() as u64;
        for (r, row) in rest.row_offsets.windows(2).enumerate() {
            let local = &mut locals[r * local_size..(r + 1) * local_size];
            for e in row[0] as usize..row[1] as usize {
                let s = rest.sources[e] as usize;
                tables.m2l(
                    level,
                    rest.groups[e] as usize,
                    &multipoles[s * multipole_size..(s + 1) * multipole_size],
                    call.planes,
                    local,
                    call.vectors,
                    scratch,
                );
            }
        }
        self.finish_on_host(Expansion::Locals, level);
    }
}
