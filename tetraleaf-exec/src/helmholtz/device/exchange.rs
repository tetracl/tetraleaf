//! The exchanges of the expansions on the device (Helmholtz CH7.8; the parent module's "Several
//! ranks"): at each `HostData` event the boxes an exchange sends are gathered on the device into a
//! packed buffer, downloaded and written into their slots of the host store the exchange reads, and
//! the boxes it received are uploaded from its receive buffer and scattered into their slots on the
//! device, as Laplace's device operator mirrors its exchanges (`crate::device`, "Several ranks"),
//! with the column size of each level (its values per box) and the assigned `Global` locals'
//! exchange (CH8.6b) besides.

use std::ops::Range;

use tetraleaf_kernels::movement::{gather_columns, scatter_columns};
use tetraleaf_kernels::{DeviceBuffer, IndexBuffer};
use tetraleaf_plan::exchange::{LocalExchange, MultipoleExchange, ReductionExchange, TopExchange};
use tetraleaf_plan::store::LevelBuffers;

use super::{Levels, Shape};
use crate::device::{DataKind, DeviceScalar, ExchangeLists};
use crate::device_shared::Link;
use crate::fmm::FmmError;

/// The index lists of the evaluator's exchanges the device mirrors (Helmholtz CH7.8), copied at
/// build: Laplace's [`ExchangeLists`] (the upward reduction, the multipole exchange, the replicated
/// top) and the assigned `Global` locals' (empty without the rule).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct ExchangeIndices {
    lists: ExchangeLists,
    /// Per level, the boxes the local exchange sends, in send order.
    locals_send: Vec<Vec<u32>>,
    /// Per level, the boxes it writes, in the order of its receive buffer.
    locals_receive: Vec<Vec<u32>>,
}

impl ExchangeIndices {
    /// The lists of an evaluator's exchanges.
    pub(crate) fn new<T: mpi::traits::Equivalence + Copy + Default>(
        reduction: &ReductionExchange<T>,
        multipoles: &MultipoleExchange<T>,
        top: &TopExchange<T>,
        locals: &LocalExchange<T>,
    ) -> Self {
        let nlevels = multipoles.nlevels();
        let per_level = |boxes: &dyn Fn(usize) -> Vec<u32>| -> Vec<Vec<u32>> {
            (0..nlevels)
                .map(|l| {
                    if locals.levels().contains(&l) {
                        boxes(l)
                    } else {
                        Vec::new()
                    }
                })
                .collect()
        };
        Self {
            lists: ExchangeLists::new(reduction, multipoles, top),
            locals_send: per_level(&|l| locals.send_boxes(l).to_vec()),
            locals_receive: per_level(&|l| locals.receive_boxes(l).to_vec()),
        }
    }
}

/// The packed columns of one exchange on the device, per level: the columns (a box less its
/// level's first box), on the host the boxes in packed order, and the packed values, each level's
/// part either from value 0 (one level per event) or stacked (every level in one event).
pub(super) struct Packed<T: DeviceScalar> {
    columns: Vec<Option<IndexBuffer>>,
    boxes: Vec<Vec<u32>>,
    /// Per level the value range of its part of `values`.
    ranges: Vec<Range<usize>>,
    values: Option<DeviceBuffer<T>>,
}

impl<T: DeviceScalar> Packed<T> {
    /// The packed columns of `boxes` (per level) in a store of `shape`, each level's part from
    /// value 0 or, `stacked`, after the levels before it.
    fn new(
        link: &mut Link,
        boxes: Vec<Vec<u32>>,
        shape: &Shape,
        stacked: bool,
    ) -> Result<Self, FmmError> {
        let mut columns = Vec::with_capacity(boxes.len());
        let mut ranges = Vec::with_capacity(boxes.len());
        let mut end = 0;
        for (level, level_boxes) in boxes.iter().enumerate() {
            let len = level_boxes.len() * shape.sizes[level];
            let start = if stacked { end } else { 0 };
            ranges.push(start..start + len);
            end = if stacked { start + len } else { end.max(len) };
            if level_boxes.is_empty() {
                columns.push(None);
                continue;
            }
            let first = shape.windows[level].start;
            let window = &shape.windows[level];
            let level_columns: Vec<u32> = level_boxes
                .iter()
                .map(|&b| {
                    assert!(
                        window.contains(&(b as usize)),
                        "an exchanged box of level {level} in the store's window"
                    );
                    b - first as u32
                })
                .collect();
            columns.push(Some(
                link.build(DataKind::Indices, |d| d.upload_indices(&level_columns))?,
            ));
        }
        let values = if end > 0 {
            Some(link.build(DataKind::Output, |d| d.alloc::<T>(end))?)
        } else {
            None
        };
        Ok(Self {
            columns,
            boxes,
            ranges,
            values,
        })
    }

    /// Gathers the columns of `level` of `store` into their part of the packed values.
    fn gather(&mut self, link: &mut Link, store: &Levels<T>, level: usize, data: DataKind) {
        let (Some(columns), Some(values)) = (&self.columns[level], self.values.as_mut()) else {
            return;
        };
        let n = store.shape.sizes[level];
        let range = self.ranges[level].clone();
        link.run(data, |d| {
            gather_columns(
                d,
                n,
                store.slice(level),
                columns.as_slice(),
                values.slice_mut(range),
            )
        });
    }

    /// Writes the packed values `values` (the level's columns of the range `range` of the
    /// downloaded `packed`) into their slots of the host store `host`.
    fn write_host(&self, level: usize, packed: &[T], host: &mut LevelBuffers<T>) {
        let n = host.size(level);
        let range = &self.ranges[level];
        for (column, &b) in packed[range.clone()]
            .chunks_exact(n)
            .zip(&self.boxes[level])
        {
            host.chunk_mut(level, b as usize).copy_from_slice(column);
        }
    }

    /// An event that sends `level`: its columns gathered, downloaded (one sync) and written into
    /// their slots of `host`, where the exchange reads them; nothing where the level sends none.
    pub(super) fn send(
        &mut self,
        link: &mut Link,
        store: &Levels<T>,
        level: usize,
        host: &mut LevelBuffers<T>,
        data: DataKind,
    ) {
        if self.columns[level].is_none() {
            return;
        }
        self.gather(link, store, level, data);
        let values = self.values.as_ref().expect("packed values with columns");
        let range = self.ranges[level].clone();
        let downloaded = link.run(data, |d| d.download_view(values.slice(range.clone())));
        if let Some(downloaded) = downloaded {
            let n = host.size(level);
            for (column, &b) in downloaded.chunks_exact(n).zip(&self.boxes[level]) {
                host.chunk_mut(level, b as usize).copy_from_slice(column);
            }
        }
    }

    /// An event that received `level`: the exchange's receive buffer `received` (the level's
    /// boxes in its order, packed) uploaded and scattered into their slots of `store`; nothing
    /// where the level receives none.
    pub(super) fn receive(
        &mut self,
        link: &mut Link,
        store: &mut Levels<T>,
        level: usize,
        received: &[T],
        data: DataKind,
    ) {
        let (Some(columns), Some(values)) = (&self.columns[level], self.values.as_mut()) else {
            return;
        };
        let range = self.ranges[level].clone();
        assert_eq!(
            received.len(),
            range.len(),
            "the receive buffer of level {level}"
        );
        let n = store.shape.sizes[level];
        link.run(data, |d| d.write(values.slice_mut(range.clone()), received));
        link.run(data, |d| {
            scatter_columns(
                d,
                n,
                values.slice(range),
                columns.as_slice(),
                store.slice_mut(level),
            )
        });
    }
}

/// The exchanges on the device (Helmholtz CH7.8): every list empty, and nothing allocated, on one
/// rank.
pub(super) struct Exchanges<T: DeviceScalar> {
    /// The upward reduction's sent boxes of each level (own blocks and owned `Global` boxes).
    pub(super) reduction_send: Packed<T>,
    /// The children it receives.
    pub(super) reduction_receive: Packed<T>,
    /// The multipoles the evaluation sends once the reduction is done: per level this rank's
    /// boxes of the replicated top, then the multipole exchange's sent boxes; stacked, one
    /// download.
    sent: Packed<T>,
    /// The other ranks' boxes of the replicated top this rank holds, per level, stacked.
    top: Packed<T>,
    /// The values of each column of `top`, in packed order, in the gathered buffer.
    top_values: Vec<Range<usize>>,
    /// The host copy of `top`'s values, packed, for their one upload.
    top_staging: Vec<T>,
    /// The ghost multipoles the multipole exchange receives.
    pub(super) received: Packed<T>,
    /// The assigned `Global` locals the local exchange sends.
    pub(super) locals_send: Packed<T>,
    /// The ones it receives.
    pub(super) locals_receive: Packed<T>,
}

impl<T: DeviceScalar> Exchanges<T> {
    /// The packed buffers of `indices` for stores of `multipoles` and `locals`.
    pub(super) fn new(
        link: &mut Link,
        indices: &ExchangeIndices,
        multipoles: &Shape,
        locals: &Shape,
    ) -> Result<Self, FmmError> {
        let lists = &indices.lists;
        let nlevels = multipoles.sizes.len();
        let by_level = |pairs: &[(usize, u32)]| -> Vec<Vec<u32>> {
            let mut boxes = vec![Vec::new(); nlevels];
            for &(level, b) in pairs {
                boxes[level].push(b);
            }
            boxes
        };
        // The sent multipoles: per level the top's boxes, then the exchange's.
        let mut sent = by_level(&lists.sent_top);
        for (level, boxes) in lists.send_boxes.iter().enumerate() {
            sent[level].extend_from_slice(boxes);
        }
        // The top's received boxes per level, and their values in packed order.
        let top = by_level(&lists.received_top);
        let mut top_values = Vec::with_capacity(lists.received_top.len());
        for level in 0..nlevels {
            for (&(l, _), values) in lists.received_top.iter().zip(&lists.received_values) {
                if l == level {
                    top_values.push(values.clone());
                }
            }
        }
        let top_staging = vec![T::zero(); top_values.iter().map(Range::len).sum()];
        Ok(Self {
            reduction_send: Packed::new(link, lists.reduction_send.clone(), multipoles, false)?,
            reduction_receive: Packed::new(
                link,
                lists.reduction_receive.clone(),
                multipoles,
                false,
            )?,
            sent: Packed::new(link, sent, multipoles, true)?,
            top: Packed::new(link, top, multipoles, true)?,
            top_values,
            top_staging,
            received: Packed::new(link, lists.receive_boxes.clone(), multipoles, false)?,
            locals_send: Packed::new(link, indices.locals_send.clone(), locals, false)?,
            locals_receive: Packed::new(link, indices.locals_receive.clone(), locals, false)?,
        })
    }

    /// `HostData::SendMultipoles`: every level's sent multipoles gathered, one download (one
    /// sync), each column written into its slot of `host`; nothing where the rank sends none.
    pub(super) fn send_multipoles(
        &mut self,
        link: &mut Link,
        store: &Levels<T>,
        host: &mut LevelBuffers<T>,
    ) {
        let data = DataKind::SentMultipoles;
        let Some(total) = self.sent.ranges.last().map(|range| range.end) else {
            return;
        };
        if total == 0 {
            return;
        }
        for level in 0..self.sent.columns.len() {
            self.sent.gather(link, store, level, data);
        }
        let values = self.sent.values.as_ref().expect("packed values to send");
        let downloaded = link.run(data, |d| d.download_view(values.slice(..total)));
        if let Some(downloaded) = downloaded {
            for level in 0..self.sent.columns.len() {
                self.sent.write_host(level, &downloaded, host);
            }
        }
    }

    /// `HostData::ReceivedTop`: the other ranks' boxes of the replicated top this rank holds,
    /// packed from the gathered buffer `gathered`, one upload, a scatter per level; nothing where
    /// the rank holds none.
    pub(super) fn receive_top(&mut self, link: &mut Link, store: &mut Levels<T>, gathered: &[T]) {
        if self.top_staging.is_empty() {
            return;
        }
        let data = DataKind::TopMultipoles;
        let mut at = 0;
        for values in &self.top_values {
            self.top_staging[at..at + values.len()].copy_from_slice(&gathered[values.clone()]);
            at += values.len();
        }
        let packed = self.top.values.as_mut().expect("packed values of the top");
        let staging = &self.top_staging;
        link.run(data, |d| {
            d.write(packed.slice_mut(..staging.len()), staging)
        });
        for level in 0..self.top.columns.len() {
            let Some(columns) = &self.top.columns[level] else {
                continue;
            };
            let n = store.shape.sizes[level];
            let range = self.top.ranges[level].clone();
            link.run(data, |d| {
                scatter_columns(
                    d,
                    n,
                    packed.slice(range),
                    columns.as_slice(),
                    store.slice_mut(level),
                )
            });
        }
    }
}
