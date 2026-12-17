//! A store of the Helmholtz tables' parts, keyed by what each part depends on, shared by the
//! builds of one process (Helmholtz CH2.2a: the RCR tables; CH2.2b2: the diagonal form's; CH2.2b3a:
//! Dense's, Batched's, Classes' and the exponential M2L's; docs/design/helmholtz-fmm-proposal.md
//! §6.3, "Table cache"; §8 R10).
//!
//! # Keys
//!
//! [`HelmholtzTables`](super::HelmholtzTables) is built in parts (its module documentation,
//! "Parts"), and so are the diagonal form's tables ([`DiagonalM2l`](super::diagonal::DiagonalM2l)
//! per class, [`Conversions`] whole) and the M2L families' ([`DenseM2l`](super::dense::DenseM2l),
//! [`BatchedM2l`](super::batched::BatchedM2l) and [`ClassM2l`](super::classes::ClassM2l) per
//! level, the class transforms whole, [`PlaneWaveM2l`](super::plane_wave::merge::PlaneWaveM2l) per
//! level), each a function of a few inputs alone. A [`TableStore`] keeps the parts under a key of
//! exactly those inputs:
//!
//! | Part | Key |
//! | --- | --- |
//! | M2M from a child level into its parent | k̂ of the child (the bits of its real and imaginary parts), the child's degree p_{l+1}, the parent's q_l |
//! | L2L from a parent level into a child | k̂ of the child, the parent's q_l, the child's p_{l+1} |
//! | M2L coaxial table of a level | k̂_l, q_l, the distance class \|d\|² (an integer) |
//! | y-blocks, the octants' and M2L's alike | the degree, the polar angle's integer key (sgn d_z, d_z²/\|d\|² reduced) |
//! | the diagonal form's transfer functions of one class, every ring (Helmholtz CH2.2b2) | k̂_l, the degree p, the class, the [`TransferBuild`](super::diagonal::TransferBuild) |
//! | the diagonal form's conversions S → F and F → R (Helmholtz CH2.2b2) | the degree p, the bits of the level's power scale s |
//! | one level's 316 dense matrices, 316 batched pairs of planes or 16 class matrices (Helmholtz CH2.2b3a) | the family, k̂_l, the degree p_l |
//! | the class transforms Oⁿ(P), n ≤ p (Helmholtz CH2.2b3a) | the degree p |
//! | one level's exponential M2L, its quadrature, conversions and shifts (Helmholtz CH2.2b3a) | k̂_l, the degree, the precision, the bits of the lateral reach |
//!
//! and the store's value type T. Whether a step is real (real k, Yukawa) follows from k̂ (Re or
//! Im zero), so the key holds it. A part taken from the store is the part a build computes from
//! the same inputs, so tables built with a store are those built without one, bit for bit,
//! whatever the store holds. (The interpolated transfer functions call libm, the same in one
//! process; the store never leaves it.)
//!
//! Level l's tables depend on its level only through k̂_l = k̂₀ / 2^l, exact in floating point.
//! On one domain k̂₀(2k) = 2 k̂₀(k) exactly, so level l + 1 at 2k has level l's k̂ at k: across a
//! sweep of k in octaves every level's parts are reused but those of the new coarse levels
//! (proposal §6.3), where the degrees are a function of k̂_l and the tolerance (the rule of
//! `tetraleaf-exec`'s `Degrees`), and so are the diagonal form's classes. The y-blocks depend on
//! no k̂ at all: every level and every k of one degree shares them; nor do the conversions beyond
//! the power scale, 1 on every high-frequency level, so the levels of one degree share them, nor
//! the class transforms beyond their degree. A level's dense, batched and class matrices are its
//! own RCR M2L applied to unit multipoles in f64 (a function of k̂_l and p_l alone, whatever other
//! levels the build chooses), and an exponential M2L level is a function of κ_l = 2k̂_l, its degree,
//! its precision and the reach alone.
//!
//! # Memory and eviction
//!
//! A part is held by an [`Arc`]: the tables of every build that took it share its memory with
//! the store. The store holds at most its cap in bytes (the parts' values, as
//! [`HelmholtzTables::bytes`](super::HelmholtzTables::bytes),
//! [`DiagonalM2l::bytes`](super::diagonal::DiagonalM2l::bytes) without its offsets' maps,
//! [`Conversions::bytes`](super::diagonal::Conversions::bytes), the families' `bytes`,
//! [`CubeTransforms::bytes_for`](super::classes::CubeTransforms::bytes_for) and
//! [`MergeLevel::bytes`](super::plane_wave::merge::MergeLevel::bytes) count them): after each build it
//! drops the parts used least recently (by build, ties in key order, so the same parts on every
//! run), until it fits. Each build call with this store is a build, unless a store build is open
//! ([`TableStore::begin_build`], Helmholtz CH2.2c): then every call takes the open build's number
//! and puts its parts without evicting, and the store evicts once, when the last open
//! [`StoreBuild`] ends. An operator that builds its tables in several calls (the M2L families, the
//! diagonal form level by level, coarse first, then the RCR tables) makes them one build that way,
//! so that one call's new parts never evict parts that a later call of the same operator reads
//! (`tetraleaf-validate/results/helmholtz-ch2-2b3b.md` §5: at a cap below one operator's tables an
//! octave lost every reuse). Within an open build the store may hold more than its cap, by the
//! build's new parts, which the build's tables hold anyway; what the store alone keeps alive stays
//! within the cap. Dropping a part drops only the store's reference; tables that hold it keep it.
//! With a cap of 0 the store keeps nothing after a build, and every build computes each of its
//! distinct parts once.
//!
//! A caller may ask which parts a store holds without taking them (Helmholtz CH8.4:
//! [`HelmholtzTables::parts_held`](super::HelmholtzTables::parts_held),
//! [`DiagonalM2l::classes_held`](super::diagonal::DiagonalM2l::classes_held),
//! [`Conversions::held`]): a query marks no part used, so it changes no eviction. tetraleaf-exec's
//! tables per node give each held part to a rank whose store holds it.
//!
//! # Threads and processes
//!
//! The store is behind a [`Mutex`], held only to look parts up and to put them in, never while
//! a part is computed, so builds on several threads may share one; two builds that compute the
//! same part keep the first one stored (the same bits). A store build is the store's, not a
//! thread's: a build call with the store on any thread while one is open joins it. The store lives
//! in memory, in one process: each rank of an MPI run has its own.

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, MutexGuard};
use std::time::Duration;

use tetraleaf_math::{Complex, RealScalar};

use super::Shift;
use super::classes::CubeTransforms;
use super::diagonal::Conversions;
use super::plane_wave::merge::MergeLevel;
use super::plane_wave::quadrature::Precision;

/// The key of a polar-angle class: sgn d_z and the reduced fraction d_z² / |d|² (the module
/// documentation of [`helmholtz`](super), "Shifts and their classes").
pub(super) type PolarKey = (i64, i64, i64);

/// What a part depends on (module documentation, "Keys").
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) enum PartKey {
    /// M2M from a child level: k̂ of the child as bits, degrees in and out.
    Up {
        k_hat: [u64; 2],
        p_in: usize,
        p_out: usize,
    },
    /// L2L into a child level: k̂ of the child as bits, degrees in and out.
    Down {
        k_hat: [u64; 2],
        p_in: usize,
        p_out: usize,
    },
    /// An M2L coaxial table: k̂ of the level as bits, its degree, |d|².
    M2l {
        k_hat: [u64; 2],
        degree: usize,
        distance: i64,
    },
    /// The y-blocks of one polar angle at one degree.
    Blocks { degree: usize, polar: PolarKey },
    /// The diagonal form's transfer functions of one class: k̂ of the level as bits, the degree,
    /// the class, the build's tag ([`TransferBuild`](super::diagonal::TransferBuild)).
    Transfer {
        k_hat: [u64; 2],
        degree: usize,
        class: usize,
        build: u8,
    },
    /// The diagonal form's conversions: the degree and the power scale's bits.
    Conversions { degree: usize, scale: u64 },
    /// One level's matrices of an M2L family: the family, k̂ of the level as bits, its degree.
    Matrices {
        family: MatrixFamily,
        k_hat: [u64; 2],
        degree: usize,
    },
    /// The class transforms of degree ≤ `degree`.
    Transforms { degree: usize },
    /// One level's exponential M2L: k̂ of the level as bits, its degree, the precision of its
    /// quadrature, the reach's bits.
    Waves {
        k_hat: [u64; 2],
        degree: usize,
        precision: Precision,
        reach: u64,
    },
}

/// The M2L family of a [`PartKey::Matrices`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) enum MatrixFamily {
    /// [`DenseM2l`](super::dense::DenseM2l)'s 316 matrices.
    Dense,
    /// [`BatchedM2l`](super::batched::BatchedM2l)'s 316 pairs of planes.
    Batched,
    /// [`ClassM2l`](super::classes::ClassM2l)'s 16 class matrices.
    Classes,
}

/// A stored part.
#[derive(Clone, Debug)]
pub(super) enum Stored<T: RealScalar> {
    Shift(Arc<Shift<T>>),
    Blocks(Arc<Vec<T>>),
    /// One class's transfer functions, every ring.
    Samples(Arc<Vec<Complex<T>>>),
    Conversions(Arc<Conversions<T>>),
    /// One level's matrices of an M2L family.
    Matrices(Arc<Vec<T>>),
    /// The class transforms of one degree.
    Transforms(Arc<CubeTransforms<T>>),
    /// One level's exponential M2L.
    Waves(Arc<MergeLevel<T>>),
}

impl<T: RealScalar> Stored<T> {
    /// The y-blocks of a blocks' part.
    pub(super) fn blocks(self) -> Arc<Vec<T>> {
        match self {
            Stored::Blocks(blocks) => blocks,
            _ => unreachable!("a blocks' part"),
        }
    }

    /// The samples of a transfer functions' part.
    pub(super) fn samples(self) -> Arc<Vec<Complex<T>>> {
        match self {
            Stored::Samples(samples) => samples,
            _ => unreachable!("a transfer functions' part"),
        }
    }

    /// The tables of a conversions' part.
    pub(super) fn conversions(self) -> Arc<Conversions<T>> {
        match self {
            Stored::Conversions(conversions) => conversions,
            _ => unreachable!("a conversions' part"),
        }
    }

    /// The values of a matrices' part.
    pub(super) fn matrices(self) -> Arc<Vec<T>> {
        match self {
            Stored::Matrices(matrices) => matrices,
            _ => unreachable!("a matrices' part"),
        }
    }

    /// The transforms of a transforms' part.
    pub(super) fn transforms(self) -> Arc<CubeTransforms<T>> {
        match self {
            Stored::Transforms(transforms) => transforms,
            _ => unreachable!("a transforms' part"),
        }
    }

    /// The level of a waves' part.
    pub(super) fn waves(self) -> Arc<MergeLevel<T>> {
        match self {
            Stored::Waves(level) => level,
            _ => unreachable!("a waves' part"),
        }
    }
}

impl<T: RealScalar> Stored<T> {
    /// The bytes the part holds, as the tables' `bytes` count them (module documentation,
    /// "Memory and eviction").
    pub(super) fn bytes(&self) -> usize {
        match self {
            Stored::Shift(shift) => shift.values.len() * size_of::<T>(),
            Stored::Blocks(blocks) => blocks.len() * size_of::<T>(),
            Stored::Samples(samples) => samples.len() * size_of::<Complex<T>>(),
            Stored::Conversions(conversions) => conversions.bytes(),
            Stored::Matrices(matrices) => matrices.len() * size_of::<T>(),
            Stored::Transforms(transforms) => CubeTransforms::<T>::bytes_for(transforms.p()),
            Stored::Waves(level) => level.bytes(),
        }
    }
}

/// A part in the store, with the build that used it last.
#[derive(Debug)]
struct Entry<T: RealScalar> {
    part: Stored<T>,
    bytes: usize,
    used: u64,
}

#[derive(Debug)]
struct Inner<T: RealScalar> {
    entries: BTreeMap<PartKey, Entry<T>>,
    bytes: usize,
    /// The builds begun so far, the clock of the least-recently-used order.
    builds: u64,
    /// The open store builds ([`StoreBuild`]); while any is, every build is build `builds` and
    /// nothing is evicted.
    open: usize,
}

/// The parts of the Helmholtz tables (the RCR tables', the diagonal form's, the M2L families') of
/// the builds of one process (module documentation), within a byte cap after each build.
#[derive(Debug)]
pub struct TableStore<T: RealScalar> {
    cap: usize,
    inner: Mutex<Inner<T>>,
}

impl<T: RealScalar> TableStore<T> {
    /// An empty store that holds at most `cap` bytes of parts after each build (module
    /// documentation, "Memory and eviction").
    pub fn new(cap: usize) -> Self {
        Self {
            cap,
            inner: Mutex::new(Inner {
                entries: BTreeMap::new(),
                bytes: 0,
                builds: 0,
                open: 0,
            }),
        }
    }

    /// An empty store without a cap: it keeps every part until [`clear`](Self::clear).
    pub fn unbounded() -> Self {
        Self::new(usize::MAX)
    }

    /// The cap in bytes.
    pub fn cap(&self) -> usize {
        self.cap
    }

    /// The bytes of the parts the store holds, each counted once.
    pub fn bytes(&self) -> usize {
        self.lock().bytes
    }

    /// The number of parts the store holds.
    pub fn entries(&self) -> usize {
        self.lock().entries.len()
    }

    /// Drops every part (tables that hold one keep it).
    pub fn clear(&self) {
        let mut inner = self.lock();
        inner.entries.clear();
        inner.bytes = 0;
    }

    fn lock(&self) -> MutexGuard<'_, Inner<T>> {
        // A build that panicked held the lock only between whole updates of the map.
        self.inner
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    /// Begins a store build (Helmholtz CH2.2c; module documentation, "Memory and eviction"): until
    /// the returned guard is dropped, every build call with this store is one build of the
    /// least-recently-used order and evicts nothing; when the last open guard drops, the store drops
    /// the parts used least recently until it fits its cap. Guards nest: only the outermost ends the
    /// build.
    pub fn begin_build(&self) -> StoreBuild<'_, T> {
        let mut inner = self.lock();
        if inner.open == 0 {
            inner.builds += 1;
        }
        inner.open += 1;
        StoreBuild { store: self }
    }

    /// Begins a build: its number in the least-recently-used order (the open store build's, if
    /// one is open).
    pub(super) fn begin(&self) -> u64 {
        let mut inner = self.lock();
        if inner.open == 0 {
            inner.builds += 1;
        }
        inner.builds
    }

    /// The parts of `keys` the store holds, each marked as used by build `build`.
    pub(super) fn get(&self, keys: &[PartKey], build: u64) -> Vec<Option<Stored<T>>> {
        let mut inner = self.lock();
        keys.iter()
            .map(|key| {
                inner.entries.get_mut(key).map(|entry| {
                    entry.used = build;
                    entry.part.clone()
                })
            })
            .collect()
    }

    /// Whether the store holds each of `keys` (Helmholtz CH8.4), without marking any used: a query
    /// leaves the least-recently-used order, and so the eviction, as it was.
    pub(super) fn holds(&self, keys: &[PartKey]) -> Vec<bool> {
        let inner = self.lock();
        keys.iter()
            .map(|key| inner.entries.contains_key(key))
            .collect()
    }

    /// Puts the parts that build `build` computed in the store (a key already there keeps its
    /// part, the same bits), then, unless a store build is open, drops the least recently used
    /// until the store fits its cap.
    pub(super) fn insert(&self, parts: impl IntoIterator<Item = (PartKey, Stored<T>)>, build: u64) {
        let mut inner = self.lock();
        for (key, part) in parts {
            if let Some(entry) = inner.entries.get_mut(&key) {
                entry.used = entry.used.max(build);
                continue;
            }
            let bytes = part.bytes();
            inner.bytes += bytes;
            inner.entries.insert(
                key,
                Entry {
                    part,
                    bytes,
                    used: build,
                },
            );
        }
        if inner.open == 0 {
            self.evict(&mut inner);
        }
    }

    /// Drops the parts used least recently (by build, ties in key order) until the store fits
    /// its cap.
    fn evict(&self, inner: &mut Inner<T>) {
        if inner.bytes > self.cap {
            let mut order: Vec<(u64, PartKey)> =
                inner.entries.iter().map(|(k, e)| (e.used, *k)).collect();
            order.sort_unstable();
            for (_, key) in order {
                if inner.bytes <= self.cap {
                    break;
                }
                let entry = inner.entries.remove(&key).expect("a stored key");
                inner.bytes -= entry.bytes;
            }
        }
    }

    /// Ends one open store build: the outermost evicts.
    fn end(&self) {
        let mut inner = self.lock();
        inner.open -= 1;
        if inner.open == 0 {
            self.evict(&mut inner);
        }
    }
}

/// An open store build ([`TableStore::begin_build`]; Helmholtz CH2.2c): while it lives, every
/// build call with its store is one build of the least-recently-used order and evicts nothing; its
/// drop ends the build, and the last open one's drop evicts down to the cap.
#[derive(Debug)]
#[must_use = "the store build ends when the guard is dropped"]
pub struct StoreBuild<'a, T: RealScalar> {
    store: &'a TableStore<T>,
}

impl<T: RealScalar> Drop for StoreBuild<'_, T> {
    fn drop(&mut self) {
        self.store.end();
    }
}

/// One level's share of a build of [`HelmholtzTables`](super::HelmholtzTables): the parts its
/// tables hold (the M2M, L2L and octant blocks of the pair of levels below it, its M2L tables
/// and stored M2L blocks), how many the build computed and how many it took from a store or
/// from an earlier part of the same build, the computed parts' time, and the level's bytes.
/// Also the build of a level's diagonal form (Helmholtz CH2.2b2): its classes' transfer
/// functions ([`DiagonalM2l::build_report`](super::diagonal::DiagonalM2l::build_report)) and its
/// conversions ([`Conversions::build`](super::diagonal::Conversions::build)), one part
/// each; and of a level's M2L family (Helmholtz CH2.2b3a): its matrices, one part, with the class
/// transforms one more on the level of their degree, or its exponential M2L, one part.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LevelBuild {
    /// The parts computed.
    pub built: usize,
    /// The parts taken from the store, or from a part of the same key computed for another
    /// level of the build.
    pub reused: usize,
    /// The computed parts' time, each part's own clock summed (thread-seconds where the parts
    /// ran on several threads).
    pub seconds: Duration,
    /// The level's bytes, its shared parts counted (for the RCR tables those this process
    /// allocated, [`HelmholtzTables::level_bytes_on_rank`](
    /// super::HelmholtzTables::level_bytes_on_rank), which is
    /// [`HelmholtzTables::level_bytes`](super::HelmholtzTables::level_bytes) where they own their
    /// values; for a diagonal level its transfer functions'
    /// [`DiagonalM2l::bytes`](super::diagonal::DiagonalM2l::bytes), the offsets' maps
    /// included, and its conversions' [`Conversions::bytes`]; for an M2L family's level its
    /// matrices' values, with Classes' transforms ([`CubeTransforms::bytes_for`]) on the level
    /// that reports them, or its [`MergeLevel::bytes`]).
    pub bytes: usize,
}

/// A build of [`HelmholtzTables`](super::HelmholtzTables) per level, and the store's size after
/// it ([`HelmholtzTables::build_report`](super::HelmholtzTables::build_report)); also of the
/// M2L families' tables (Helmholtz CH2.2b3a: [`DenseM2l`](super::dense::DenseM2l),
/// [`BatchedM2l`](super::batched::BatchedM2l), [`ClassM2l`](super::classes::ClassM2l) and
/// [`PlaneWaveM2l`](super::plane_wave::merge::PlaneWaveM2l), each its `build_report`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TableBuild {
    /// Per level, as [`LevelBuild`] says.
    pub levels: Vec<LevelBuild>,
    /// The store's bytes after the build, or `None` for a build without one. Inside an open store
    /// build ([`TableStore::begin_build`], Helmholtz CH2.2c) that is before the store build's
    /// eviction, so it may exceed the cap.
    pub store_bytes: Option<usize>,
}

impl TableBuild {
    /// The parts computed over every level.
    pub fn built(&self) -> usize {
        self.levels.iter().map(|l| l.built).sum()
    }

    /// The parts reused over every level.
    pub fn reused(&self) -> usize {
        self.levels.iter().map(|l| l.reused).sum()
    }

    /// The computed parts' time over every level.
    pub fn seconds(&self) -> Duration {
        self.levels.iter().map(|l| l.seconds).sum()
    }
}
