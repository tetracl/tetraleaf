//! The diagonal form's source signatures once per node (Helmholtz CH8.0c2a;
//! `docs/design/node-tables.md` §7), private to the `helmholtz` module: the operator's diagonal level
//! call (`operator_diagonal.rs`) reads it.
//!
//! Under `NodeTables::PerNode` (and not `HelmholtzFmmBuilder::signatures_per_rank`) each diagonal
//! level's signatures are formed once per node rather than once per rank that reads them:
//!
//! 1. At build, on the final plan ([`signatures_on_node`]): each rank's sources with a diagonal pair
//!    on the level, by key, are gathered to the node's leader, which takes their union in key order
//!    and gives each key an *owner*, the rank of the node holding it (so holding its multipole) that
//!    owns the fewest so far, ties to the lower rank, and its index among the owner's; every rank
//!    gets its keys' (owner, index) back. One [`NodeBuffer`] holds every rank's share, its segment
//!    sized for the rank's largest share over the levels (share × vectors × the level's stride).
//! 2. At every diagonal level call: the buffer's collective write, in which each rank forms its
//!    share's signatures by S → F into its own segment (blocks over the pool, as per rank), then the
//!    targets' pass reads each pair's source signature at its owner's segment through the buffer's
//!    guard.
//!
//! A signature depends on its multipole alone, and every rank that holds a source holds its
//! multipole's bits (the plan's exchange), so the owner's signature is the one any rank would form:
//! the output is the per-rank signatures' bit for bit (proposal §2, constraint 2). The assignment
//! depends on the node's ranks' V lists alone, never on a time.
//!
//! # Collectives
//!
//! The assignment's gathers and the buffer at build, and the write at every level call of a
//! diagonal level, on every rank of the node in one order: the levels with the form are agreed, and
//! the evaluator calls every level's M2L on every rank. The buffer is freed when the operator drops,
//! a collective over the node, as the tables' windows.
//!
//! The buffer's checks are agreed over the node (`tetraleaf_node::WindowError`): an MPI that cannot
//! share it as one slice panics on every rank of the node alike, at build. The signature budget
//! is a check per level (`DiagonalSettings::fits`); the buffer holds each rank's largest share over
//! the levels, which over the node may exceed the largest level's union.

use std::any::{Any, TypeId};

use mpi::datatype::{Partition, PartitionMut};
use mpi::traits::{Communicator, Root};
use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_node::{Node, NodeBuffer, Plain};
use tetraleaf_plan::plan::Plan;
use tetraleaf_simd::SimdScalar;
use tetraleaf_tables::helmholtz::diagonal::{DiagonalM2l, Signatures};

/// The node's buffer of signatures at `T`'s concrete type (`NodeBuffer` holds a `Plain` type).
trait SignatureBuffer<T>: Send + Sync {
    /// The collective write of this rank's segment ([`NodeBuffer::write`]).
    fn write(&mut self, f: &mut dyn FnMut(&mut [Complex<T>]));
    /// Every segment, through one guard for the call of `f`.
    fn read(&self, f: &mut dyn FnMut(&[Complex<T>]));
    /// The first value of rank r's segment.
    fn start(&self, rank: usize) -> usize;
    /// The buffer's bytes on the node.
    fn bytes(&self) -> usize;
    /// The bytes this rank allocated (its segment).
    fn bytes_on_rank(&self) -> usize;
}

impl<P: RealScalar> SignatureBuffer<P> for NodeBuffer<Complex<P>>
where
    Complex<P>: Plain,
{
    fn write(&mut self, f: &mut dyn FnMut(&mut [Complex<P>])) {
        NodeBuffer::write(self, f);
    }

    fn read(&self, f: &mut dyn FnMut(&[Complex<P>])) {
        f(&NodeBuffer::read(self));
    }

    fn start(&self, rank: usize) -> usize {
        self.segment(rank).start
    }

    fn bytes(&self) -> usize {
        NodeBuffer::bytes(self)
    }

    fn bytes_on_rank(&self) -> usize {
        NodeBuffer::bytes_on_rank(self)
    }
}

/// One level's signatures in the node's buffer, as this rank sees them.
pub(super) struct LevelSignatures {
    /// Per box of this rank's level, the position in the buffer of its signature of vector 0
    /// (vector v at + v × stride), or `usize::MAX` where this rank reads none.
    pub(super) at: Vec<usize>,
    /// This rank's share: the boxes whose signatures it forms, in its segment's order.
    pub(super) share: Vec<u32>,
    /// The level's stride between two signatures (`Signatures::stride_for` of its samples).
    pub(super) stride: usize,
    /// The node's union of the level's sources with a diagonal pair.
    pub(super) union: usize,
}

/// The diagonal form's source signatures once per node (module documentation).
pub(super) struct NodeSignatures<T> {
    buffer: Box<dyn SignatureBuffer<T>>,
    levels: Vec<Option<LevelSignatures>>,
}

impl<T: SimdScalar> NodeSignatures<T> {
    /// Level l's signatures, if it has the form.
    pub(super) fn level(&self, l: usize) -> Option<&LevelSignatures> {
        self.levels.get(l).and_then(Option::as_ref)
    }

    /// The collective write of this rank's segment at a level call of level l: `f` gets the level's
    /// signatures and the segment.
    ///
    /// # Panics
    ///
    /// If level l has no signatures here (before any MPI call).
    pub(super) fn write_level(
        &mut self,
        l: usize,
        f: &mut dyn FnMut(&LevelSignatures, &mut [Complex<T>]),
    ) {
        let Self { buffer, levels } = self;
        let level = levels[l]
            .as_ref()
            .expect("the level has the node's signatures");
        buffer.write(&mut |own| f(level, own));
    }

    /// Every segment, read for the call of `f` with level l's signatures.
    ///
    /// # Panics
    ///
    /// If level l has no signatures here.
    pub(super) fn read_level(&self, l: usize, f: &mut dyn FnMut(&LevelSignatures, &[Complex<T>])) {
        let level = self.levels[l]
            .as_ref()
            .expect("the level has the node's signatures");
        self.buffer.read(&mut |values| f(level, values));
    }

    /// The buffer's bytes on the node (every rank's segment).
    pub(super) fn bytes(&self) -> usize {
        self.buffer.bytes()
    }

    /// The buffer's bytes this rank allocated (its own segment).
    pub(super) fn bytes_on_rank(&self) -> usize {
        self.buffer.bytes_on_rank()
    }
}

/// A level of the form as the assignment reads it: its signature's samples and its transfer
/// functions, which say whether a V offset is one of its diagonal classes.
pub(super) struct FormLevel<'a, T: 'static> {
    pub(super) samples: usize,
    pub(super) m2l: &'a DiagonalM2l<T>,
}

/// The assignment and the buffer of the node's signatures on `plan` (module documentation, step 1):
/// `levels[l]` for each level with the form (agreed over the ranks), `vectors` charge vectors.
/// Collective over the node.
pub(super) fn signatures_on_node<T: SimdScalar>(
    node: &Node,
    plan: &Plan,
    levels: &[Option<FormLevel<'_, T>>],
    vectors: usize,
) -> NodeSignatures<T> {
    let rank = node.rank();
    let mut shares: Vec<Option<Assigned>> = Vec::new();
    for (l, form) in levels.iter().enumerate() {
        let Some(form) = form else {
            shares.push(None);
            continue;
        };
        // This rank's sources with a diagonal pair, by key.
        let v = plan.level(l).v();
        let mut mine: Vec<(u64, u32)> = v
            .sources()
            .iter()
            .zip(v.groups())
            .filter(|&(_, &d)| form.m2l.has_offset(d as usize))
            .map(|(&s, _)| (plan.index().key(l, s as usize), s))
            .collect();
        mine.sort_unstable();
        mine.dedup();
        let keys: Vec<u64> = mine.iter().map(|&(key, _)| key).collect();
        let (codes, union) = assign(node, &keys);
        // The share: this rank's keys it owns, by index.
        let mut share: Vec<(u64, u32)> = mine
            .iter()
            .zip(&codes)
            .filter(|&(_, &code)| (code >> 32) as usize == rank)
            .map(|(&(_, s), &code)| (code & 0xffff_ffff, s))
            .collect();
        share.sort_unstable();
        debug_assert!(share.iter().enumerate().all(|(i, &(at, _))| at == i as u64));
        let reads: Vec<(u32, u64)> = mine
            .iter()
            .zip(&codes)
            .map(|(&(_, s), &c)| (s, c))
            .collect();
        let stride = Signatures::<T>::stride_for(form.samples);
        shares.push(Some(Assigned {
            share: share.into_iter().map(|(_, s)| s).collect(),
            reads,
            stride,
            union,
        }));
    }
    let segment = shares
        .iter()
        .flatten()
        .map(|a| a.share.len() * vectors * a.stride)
        .max()
        .unwrap_or(0);
    let buffer = complex_buffer::<T>(node, segment);
    let levels = shares
        .into_iter()
        .enumerate()
        .map(|(l, level)| {
            let Assigned {
                share,
                reads,
                stride,
                union,
            } = level?;
            let mut at = vec![usize::MAX; plan.index().len(l)];
            for (s, code) in reads {
                let (owner, index) = ((code >> 32) as usize, (code & 0xffff_ffff) as usize);
                at[s as usize] = buffer.start(owner) + index * vectors * stride;
            }
            Some(LevelSignatures {
                at,
                share,
                stride,
                union,
            })
        })
        .collect();
    NodeSignatures { buffer, levels }
}

/// One level's assignment on this rank, before the buffer: its share, each source it reads with its
/// code (`owner << 32 | index`), the stride and the node's union.
struct Assigned {
    share: Vec<u32>,
    reads: Vec<(u32, u64)>,
    stride: usize,
    union: usize,
}

/// The node's buffer of `Complex<T>` at its concrete type, this rank's segment `len` values.
fn complex_buffer<T: SimdScalar>(node: &Node, len: usize) -> Box<dyn SignatureBuffer<T>> {
    fn made<P: RealScalar>(node: &Node, len: usize) -> Box<dyn Any>
    where
        Complex<P>: Plain,
    {
        let buffer: NodeBuffer<Complex<P>> = node
            .buffer(len)
            .unwrap_or_else(|error| panic!("the node's buffer of signatures: {error}"));
        let boxed: Box<dyn SignatureBuffer<P>> = Box::new(buffer);
        Box::new(boxed)
    }
    let any = if TypeId::of::<T>() == TypeId::of::<f64>() {
        made::<f64>(node, len)
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        made::<f32>(node, len)
    } else {
        unreachable!("SimdScalar is f32 or f64")
    };
    *any.downcast::<Box<dyn SignatureBuffer<T>>>()
        .expect("the buffer of T's complex type")
}

/// Every rank's `keys` (sorted, distinct) to the node's leader, which assigns each key of their
/// union an owner and an index (module documentation, step 1); each rank's codes back, one per key,
/// `owner << 32 | index`, and the union's size. Collective over the node.
fn assign(node: &Node, keys: &[u64]) -> (Vec<u64>, usize) {
    let comm = node.communicator();
    let root = comm.process_at_rank(0);
    let size = node.size();
    let count = keys.len() as i32;
    let mut codes = vec![0u64; keys.len()];
    let mut union = 0u64;
    if node.is_leader() {
        let mut counts = vec![0i32; size];
        root.gather_into_root(&count, &mut counts[..]);
        let displs: Vec<i32> = counts
            .iter()
            .scan(0i32, |at, &c| {
                let start = *at;
                *at += c;
                Some(start)
            })
            .collect();
        let total: usize = counts.iter().map(|&c| c as usize).sum();
        let mut all = vec![0u64; total];
        {
            let mut partition = PartitionMut::new(&mut all[..], &counts[..], &displs[..]);
            root.gather_varcount_into_root(keys, &mut partition);
        }
        // Every (key, rank, position), in key then rank order.
        let mut entries: Vec<(u64, u32, u32)> = Vec::with_capacity(total);
        for (r, (&c, &d)) in counts.iter().zip(&displs).enumerate() {
            for i in 0..c as usize {
                entries.push((all[d as usize + i], r as u32, i as u32));
            }
        }
        entries.sort_unstable();
        let mut owned = vec![0u64; size];
        let mut out = vec![0u64; total];
        let mut i = 0;
        while i < entries.len() {
            let key = entries[i].0;
            let mut end = i + 1;
            while end < entries.len() && entries[end].0 == key {
                end += 1;
            }
            // The holder owning the fewest so far, ties to the lower rank (the entries' order).
            let owner = entries[i..end]
                .iter()
                .map(|&(_, r, _)| r as usize)
                .min_by_key(|&r| owned[r])
                .expect("a key has a holder");
            let code = ((owner as u64) << 32) | owned[owner];
            owned[owner] += 1;
            for &(_, r, p) in &entries[i..end] {
                out[displs[r as usize] as usize + p as usize] = code;
            }
            union += 1;
            i = end;
        }
        let partition = Partition::new(&out[..], &counts[..], &displs[..]);
        root.scatter_varcount_into_root(&partition, &mut codes[..]);
    } else {
        root.gather_into(&count);
        root.gather_varcount_into(keys);
        root.scatter_varcount_into(&mut codes[..]);
    }
    root.broadcast_into(&mut union);
    (codes, union as usize)
}

/// Each level's distinct V sources over the node's ranks (the node's union by key), the largest
/// over the nodes (Helmholtz CH8.0c2a): every rank's sources' keys per level gathered to its node's
/// leader, which counts their union, then one all-reduce of the maximum over `comm` (the leaders'
/// counts, 0 elsewhere). Collective over the node and over `comm`.
pub(super) fn node_sources<C: mpi::traits::CommunicatorCollectives>(
    node: &Node,
    plan: &Plan,
    comm: &C,
) -> Vec<usize> {
    let local: Vec<u64> = (0..plan.nlevels())
        .map(|l| {
            let v = plan.level(l).v();
            let mut keys: Vec<u64> = v
                .sources()
                .iter()
                .map(|&s| plan.index().key(l, s as usize))
                .collect();
            keys.sort_unstable();
            keys.dedup();
            union_on_leader(node, &keys)
        })
        .collect();
    let mut max = vec![0u64; local.len()];
    comm.all_reduce_into(
        &local[..],
        &mut max[..],
        mpi::collective::SystemOperation::max(),
    );
    max.iter()
        .map(|&c| usize::try_from(c).unwrap_or(usize::MAX))
        .collect()
}

/// The size of the union of the node's ranks' `keys` (sorted, distinct) on the leader, 0 elsewhere.
/// Collective over the node.
fn union_on_leader(node: &Node, keys: &[u64]) -> u64 {
    let comm = node.communicator();
    let root = comm.process_at_rank(0);
    let count = keys.len() as i32;
    if !node.is_leader() {
        root.gather_into(&count);
        root.gather_varcount_into(keys);
        return 0;
    }
    let mut counts = vec![0i32; node.size()];
    root.gather_into_root(&count, &mut counts[..]);
    let displs: Vec<i32> = counts
        .iter()
        .scan(0i32, |at, &c| {
            let start = *at;
            *at += c;
            Some(start)
        })
        .collect();
    let mut all = vec![0u64; counts.iter().map(|&c| c as usize).sum()];
    {
        let mut partition = PartitionMut::new(&mut all[..], &counts[..], &displs[..]);
        root.gather_varcount_into_root(keys, &mut partition);
    }
    all.sort_unstable();
    all.dedup();
    all.len() as u64
}
