//! The replicated top, [`TopExchange`], and its cap.

use std::ops::Range;

use mpi::{
    collective::SystemOperation,
    datatype::PartitionMut,
    topology::SimpleCommunicator,
    traits::{Communicator, CommunicatorCollectives, Equivalence},
};
use rlst::distributed_tools::{ChunkSizes, GhostCommunicatorBuilder};
use tetraleaf_octree::{MortonKey, morton};

use super::{
    ExchangeError, agree, displacements, level_sizes, multipole_ghosts,
    reduction::ReductionExchange,
};
use crate::{plan::Plan, store::LevelBuffers};

/// The readers' fraction K of the replicated top: a top-tree box read by at least
/// max(2, ⌈P/K⌉) other ranks is replicated (`docs/design/scale-out.md` §4.3, signed off).
pub const TOP_READER_FRACTION: usize = 16;

/// The most boxes the replicated top holds, R_max (`docs/design/scale-out.md` §4.3,
/// signed off): beyond it the threshold rises, the most read boxes first.
pub const TOP_MAX_BOXES: usize = 4096;

/// The cap of the replicated top R ([`TopExchange::with_cap`]): at most `boxes` boxes and,
/// if `bytes` is set, a gathered buffer ([`TopExchange::gathered`]) of at most `bytes`
/// bytes, the values of R's multipoles times `size_of::<T>()` (Helmholtz CH8.1b). The
/// gathered buffer is the same on every rank, so the byte cap is per rank; the send buffer
/// (this rank's own boxes of R) is not counted, and over all ranks the send buffers hold
/// one gathered buffer. The [`Default`] is R_max boxes and no byte cap, the cap of
/// [`TopExchange::new`] (Laplace's).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct TopCap {
    /// The most boxes R holds.
    pub boxes: usize,
    /// The most bytes of R's gathered buffer on each rank, if capped.
    pub bytes: Option<usize>,
}

impl Default for TopCap {
    fn default() -> Self {
        Self {
            boxes: TOP_MAX_BOXES,
            bytes: None,
        }
    }
}

/// The replicated top R (`docs/design/scale-out.md` §4.3): the top-tree boxes whose
/// multipoles many ranks read, all-gathered to every rank in each evaluation in place of
/// sending each to its readers.
///
/// A top-tree box (a coarse block or an ancestor of one) is read by the ranks whose V- or
/// W-rows name it; its *readers* here are the other ranks that need it from its owner,
/// the ranks the multipole exchange would send it to (a reader that receives it through
/// the [`ReductionExchange`] is not counted). R holds the boxes with at least
/// max(2, ⌈P/[`TOP_READER_FRACTION`]⌉) readers, at most [`TOP_MAX_BOXES`] of them: if
/// more qualify, the threshold rises to the next power of two until at most that many
/// do. So no box below R is sent to more ranks than the threshold less one, and R's size
/// does not depend on P beyond the cap. On one or two ranks R is empty.
///
/// With a byte cap ([`TopCap::bytes`], [`with_cap`](Self::with_cap); Helmholtz CH8.1b) the
/// threshold is instead the first integer from max(2, ⌈P/K⌉) at which R holds at most
/// [`TopCap::boxes`] boxes and its gathered buffer at most the cap's bytes: the most-read
/// boxes first, the boxes with as many readers as the threshold less one left out
/// together, so R does not depend on the order of ties. At P no box qualifies, so every cap
/// fits. A box left out of R reaches its readers through the [`MultipoleExchange`](super::MultipoleExchange).
///
/// - **Chosen at build** by [`new`](Self::new): one rlst build over the top-tree boxes
///   every rank reads but does not compute gives every owner the readers of each of its
///   boxes; one all-reduce of the number of boxes at or above each candidate threshold
///   fixes the threshold; an all-gather of P counts and an all-gather-v of the keys give
///   R to every rank, in rank order, each rank's keys by (level, key).
/// - **Replicated** by [`gather`](Self::gather): one all-gather-v of R's multipoles per
///   evaluation, each from its owner, whose per-rank counts every rank computes from R
///   and the sizes. It writes the slots of the boxes of R this rank holds but neither
///   computes nor receives through the reduction
///   ([`received_keys`](Self::received_keys)); a box of R that no row of this rank names
///   has no slot here and stays in the gathered buffer only.
pub struct TopExchange<T> {
    comm: SimpleCommunicator,
    rank: usize,
    threshold: usize,
    cap: TopCap,
    /// R, in rank order; each rank's keys by (level, key).
    keys: Vec<MortonKey>,
    /// R, ascending, for lookups.
    sorted: Vec<MortonKey>,
    /// Level and box index on this rank of every key of R, if held.
    slots: Vec<Option<(usize, u32)>>,
    /// `keys.len() + 1` value offsets into the gathered buffer.
    key_offsets: Vec<usize>,
    /// `size + 1` key offsets: the keys of rank r are `rank_keys[r]..rank_keys[r + 1]`.
    rank_keys: Vec<usize>,
    /// The keys whose slots the gather writes, ascending.
    received: Vec<usize>,
    value_counts: Vec<i32>,
    value_displacements: Vec<i32>,
    sizes: Vec<usize>,
    lens: Vec<usize>,
    send_buffer: Vec<T>,
    gathered: Vec<T>,
}

impl<T: Equivalence + Copy + Default> TopExchange<T> {
    /// Choose the replicated top of `plan` and build its gather, with `sizes[l]` values
    /// per multipole of level l. The readers of a box exclude the ranks that receive it
    /// through `reduction`, and the gather does not write what `reduction` delivers.
    ///
    /// # Collective operation
    /// On `comm`, the communicator of the octree of `plan`; see the
    /// [module documentation](super) for the collectives. The exchange keeps a duplicate
    /// of `comm`.
    ///
    /// # Errors
    /// Returned on every rank if, on any rank, `sizes` does not have one positive entry
    /// per level, the sizes differ between ranks, a rank is asked for a key whose
    /// multipole it does not compute, or the values overflow MPI's `i32` counts.
    pub fn new<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        sizes: &[usize],
        reduction: &ReductionExchange<T>,
    ) -> Result<Self, ExchangeError> {
        Self::with_cap(plan, comm, sizes, reduction, TopCap::default())
    }

    /// [`new`](Self::new) under `cap` (Helmholtz CH8.1b): at most `cap.boxes` boxes and, if
    /// `cap.bytes` is set, a gathered buffer of at most that many bytes on each rank, the
    /// threshold then chosen among every integer (the type's documentation). Under
    /// [`TopCap::default`] this is [`new`](Self::new).
    ///
    /// # Collective operation
    /// As [`new`](Self::new); the cap is agreed with the sizes, and with a byte cap the
    /// all-reduce of the boxes per threshold also carries their values.
    ///
    /// # Errors
    /// As [`new`](Self::new), and [`ExchangeError::SizesDisagree`] on every rank if the
    /// ranks pass different caps.
    pub fn with_cap<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        sizes: &[usize],
        reduction: &ReductionExchange<T>,
        cap: TopCap,
    ) -> Result<Self, ExchangeError> {
        let index = plan.index();
        let nlevels = index.nlevels();
        let (local, sizes) = level_sizes(sizes, nlevels);
        // The cap agreed with the sizes: whether it has a byte cap, and its boxes and bytes,
        // each taken at most `i64::MAX` (as `agree` reads it), so that caps agreed are caps
        // that act alike.
        let cap = TopCap {
            boxes: cap.boxes.min(i64::MAX as usize),
            bytes: cap.bytes.map(|bytes| bytes.min(i64::MAX as usize)),
        };
        let mut agreed = sizes.clone();
        agreed.extend([
            cap.boxes,
            usize::from(cap.bytes.is_some()),
            cap.bytes.unwrap_or(0),
        ]);
        agree(comm, local, &agreed)?;
        let comm = comm.duplicate();
        let nranks = comm.size() as usize;
        let rank = comm.rank() as usize;

        // The readers: every rank names the top-tree boxes it reads but neither computes
        // nor receives through the reduction; each owner counts the requests per box.
        // No box of a zero level of the reduction is a need (Helmholtz CH2.3e).
        let mut needs = Vec::new();
        for level in reduction.zero_levels().min(nlevels)..nlevels {
            for (i, owner) in multipole_ghosts(plan, level) {
                if plan.is_top(level, i as usize) && !reduction.receives(level, i) {
                    needs.push((index.key(level, i as usize), owner));
                }
            }
        }
        let readers = GhostCommunicatorBuilder::<MortonKey>::new()
            .add_ghosts(needs)
            .chunk_sizes(ChunkSizes::Uniform(1))
            .build(&comm);
        let mut requested = readers.send_indices().to_vec();
        drop(readers);
        requested.sort_unstable();
        let mut counted: Vec<(MortonKey, usize)> = Vec::new();
        for key in requested {
            match counted.last_mut() {
                Some((last, count)) if *last == key => *count += 1,
                _ => counted.push((key, 1)),
            }
        }
        let mut layout = Ok(());
        for &(key, _) in &counted {
            let computed = index
                .find(key)
                .is_some_and(|(l, i)| plan.computes(l, i as usize) && plan.is_top(l, i as usize));
            if !computed && layout.is_ok() {
                layout = Err(ExchangeError::UnheldKey { key });
            }
        }

        // The threshold: max(2, ⌈P/K⌉), raised to the next power of two while more than
        // R_max boxes reach it; under a byte cap every integer up to P, while R's boxes or
        // its gathered values exceed the cap. One all-reduce carries the error and the
        // counts (under a byte cap the boxes, then the values, per candidate).
        let minimum = nranks.div_ceil(TOP_READER_FRACTION).max(2);
        let mut thresholds = vec![minimum];
        while *thresholds.last().unwrap() < nranks {
            let last = *thresholds.last().unwrap();
            let next = match cap.bytes {
                None => (last + 1).next_power_of_two(),
                Some(_) => last + 1,
            };
            thresholds.push(next);
        }
        let mut mine = vec![u64::from(layout.is_err())];
        mine.extend(thresholds.iter().map(|&threshold| {
            counted
                .iter()
                .filter(|&&(_, readers)| readers >= threshold)
                .count() as u64
        }));
        if cap.bytes.is_some() {
            mine.extend(thresholds.iter().map(|&threshold| {
                counted
                    .iter()
                    .filter(|&&(_, readers)| readers >= threshold)
                    .map(|&(key, _)| sizes[morton::level(key)] as u64)
                    .sum::<u64>()
            }));
        }
        let mut all = vec![0u64; mine.len()];
        comm.all_reduce_into(&mine[..], &mut all[..], SystemOperation::sum());
        layout?;
        if all[0] != 0 {
            return Err(ExchangeError::OtherRank);
        }
        let ncandidates = thresholds.len();
        let boxes = &all[1..=ncandidates];
        let fits = |candidate: usize| {
            let values = all.get(1 + ncandidates + candidate).copied().unwrap_or(0);
            let bytes = values.saturating_mul(std::mem::size_of::<T>() as u64);
            boxes[candidate] as usize <= cap.boxes
                && cap.bytes.is_none_or(|most| bytes <= most as u64)
        };
        // The last candidate is at least P, which no box reaches, so one always fits.
        let threshold = (0..ncandidates)
            .find(|&candidate| fits(candidate))
            .map_or(nranks, |candidate| thresholds[candidate]);

        // R: every rank's boxes at or above the threshold, by (level, key), in rank order.
        let mut own: Vec<MortonKey> = counted
            .iter()
            .filter(|&&(_, readers)| readers >= threshold)
            .map(|&(key, _)| key)
            .collect();
        own.sort_unstable_by_key(|&key| (morton::level(key), key));
        let mut key_counts = vec![0i32; nranks];
        comm.all_gather_into(&(own.len() as i32), &mut key_counts[..]);
        let key_displacements = displacements(&key_counts).ok_or(ExchangeError::Overflow)?;
        let nkeys = key_counts.iter().map(|&count| count as usize).sum();
        let mut keys = vec![MortonKey::default(); nkeys];
        comm.all_gather_varcount_into(
            &own[..],
            &mut PartitionMut::new(&mut keys[..], &key_counts[..], &key_displacements[..]),
        );

        // Every rank maps the same keys with the same sizes, so the offsets and counts
        // agree everywhere, and so does an overflow; only the slots are rank-specific.
        let mut rank_keys = vec![0usize];
        for &count in &key_counts {
            rank_keys.push(rank_keys.last().unwrap() + count as usize);
        }
        let mut key_offsets = vec![0usize];
        for &key in &keys {
            let size = sizes[morton::level(key)];
            let end = key_offsets
                .last()
                .unwrap()
                .checked_add(size)
                .ok_or(ExchangeError::Overflow)?;
            key_offsets.push(end);
        }
        let value_counts: Option<Vec<i32>> = rank_keys
            .windows(2)
            .map(|r| i32::try_from(key_offsets[r[1]] - key_offsets[r[0]]).ok())
            .collect();
        let value_counts = value_counts.ok_or(ExchangeError::Overflow)?;
        let value_displacements = displacements(&value_counts).ok_or(ExchangeError::Overflow)?;

        let slots: Vec<Option<(usize, u32)>> = keys.iter().map(|&key| index.find(key)).collect();
        let own_keys = rank_keys[rank]..rank_keys[rank + 1];
        let received = (0..nkeys)
            .filter(|r| !own_keys.contains(r))
            .filter(|&r| {
                slots[r].is_some_and(|(l, i)| {
                    !plan.computes(l, i as usize) && !reduction.receives(l, i)
                })
            })
            .collect();
        let mut sorted = keys.clone();
        sorted.sort_unstable();
        Ok(Self {
            send_buffer: vec![
                T::default();
                key_offsets[own_keys.end] - key_offsets[own_keys.start]
            ],
            gathered: vec![T::default(); *key_offsets.last().unwrap()],
            comm,
            rank,
            threshold,
            cap,
            keys,
            sorted,
            slots,
            key_offsets,
            rank_keys,
            received,
            value_counts,
            value_displacements,
            sizes,
            lens: (0..nlevels).map(|level| index.len(level)).collect(),
        })
    }

    /// Return the keys of R: every rank's, in rank order, each rank's by (level, key).
    pub fn keys(&self) -> &[MortonKey] {
        &self.keys
    }

    /// Whether `key` is a box of R.
    pub fn replicates(&self, key: MortonKey) -> bool {
        self.sorted.binary_search(&key).is_ok()
    }

    /// Return the readers' threshold the build chose: R holds the top-tree boxes with at
    /// least this many readers.
    pub fn threshold(&self) -> usize {
        self.threshold
    }

    /// Return the cap the build was given ([`TopCap::default`] under [`new`](Self::new)), its
    /// boxes and bytes taken at most `i64::MAX`.
    pub fn cap(&self) -> TopCap {
        self.cap
    }

    /// Return the keys of R that `rank` owns and sends, as a range of indices into
    /// [`keys`](Self::keys).
    pub fn rank_keys(&self, rank: usize) -> Range<usize> {
        self.rank_keys[rank]..self.rank_keys[rank + 1]
    }

    /// Return the keys whose multipoles [`gather`](Self::gather) reads from this rank's
    /// store and sends: this rank's, as indices into [`keys`](Self::keys).
    pub fn sent_keys(&self) -> Range<usize> {
        self.rank_keys(self.rank)
    }

    /// Return the keys whose multipoles [`gather`](Self::gather) writes into this rank's
    /// store, as indices into [`keys`](Self::keys), ascending: the boxes of R this rank
    /// holds but neither computes nor receives through the reduction.
    pub fn received_keys(&self) -> &[usize] {
        &self.received
    }

    /// Return the level and the box index on this rank of key `r` of R (an index into
    /// [`keys`](Self::keys)), if this rank holds it.
    pub fn slot(&self, r: usize) -> Option<(usize, u32)> {
        self.slots[r]
    }

    /// Return the multipole of key `r` in the gathered buffer, as of the last
    /// [`gather`](Self::gather).
    pub fn chunk(&self, r: usize) -> &[T] {
        &self.gathered[self.key_offsets[r]..self.key_offsets[r + 1]]
    }

    /// Return the gathered multipoles of every key of R, key after key, as of the last
    /// [`gather`](Self::gather).
    pub fn gathered(&self) -> &[T] {
        &self.gathered
    }

    /// Gather the multipoles of R from their owners and write those of
    /// [`received_keys`](Self::received_keys) into their slots of `multipoles`. The
    /// multipoles of this rank's keys must be final.
    ///
    /// This is a collective operation: every rank must call it.
    ///
    /// # Panics
    ///
    /// Panics, after taking part in the gather, if `multipoles` does not have the plan's
    /// number of levels and boxes and this exchange's sizes.
    pub fn gather(&mut self, multipoles: &mut LevelBuffers<T>) {
        let layout = multipoles.nlevels() == self.sizes.len()
            && (0..self.sizes.len())
                .all(|l| multipoles.len(l) == self.lens[l] && multipoles.size(l) == self.sizes[l]);
        let own = self.sent_keys();
        if layout {
            let base = self.key_offsets[own.start];
            for r in own {
                let (level, i) = self.slots[r].expect("an owner holds its keys of R");
                self.send_buffer[self.key_offsets[r] - base..self.key_offsets[r + 1] - base]
                    .copy_from_slice(multipoles.chunk(level, i as usize));
            }
        }
        self.comm.all_gather_varcount_into(
            &self.send_buffer[..],
            &mut PartitionMut::new(
                &mut self.gathered[..],
                &self.value_counts[..],
                &self.value_displacements[..],
            ),
        );
        assert!(
            layout,
            "the multipole buffers do not have the exchange layout"
        );
        for &r in &self.received {
            let (level, i) = self.slots[r].expect("a received key has a slot");
            multipoles
                .chunk_mut(level, i as usize)
                .copy_from_slice(&self.gathered[self.key_offsets[r]..self.key_offsets[r + 1]]);
        }
    }
}
