//! One copy per node of the matrix M2L families' tables (Helmholtz CH8.0b), of the diagonal form's
//! (Helmholtz CH8.0c1) and of the RCR tables (Helmholtz CH8.0c3; `docs/design/node-tables.md`).
//!
//! Under [`NodeTables::PerNode`] each family with chosen levels (Dense, Batched, Classes) is built once
//! per node: the node's leader (its rank 0, `tetraleaf_node::Node`) builds the family as under
//! [`NodeTables::PerRank`] (on its pool, with its table store), one window of MPI's shared memory per
//! family holds every chosen level's values at offsets, the leader copies its levels in, and every
//! rank of the node makes its table from the window's ranges (`from_shared`, held through
//! `tetraleaf_tables::helmholtz::shared::ValuesHolder`). The other ranks build no matrix. The values
//! are the leader's build, which is every rank's build bit for bit (the same function of agreed
//! inputs), so the outputs are those of private tables bit for bit (`docs/design/node-tables.md` §6).
//!
//! The diagonal form's tables (Helmholtz CH8.0c1, [`diagonal_per_node`]) the same way: every rank
//! chooses the levels and their classes alike (`diagonal::choose`, from agreed inputs), the node's
//! ranks build the chosen levels (each a share since CH8.0c2b, "The parallel fill"), one window of
//! complex values holds every level's classes' transfer functions and one of real values the distinct
//! conversions (by degree and power scale), and every rank makes its levels from them
//! (`DiagonalM2l::from_shared`, `Conversions::from_shared`), with the φ step's plans its own.
//!
//! # The parallel fill
//!
//! Since Helmholtz CH8.0c2b the diagonal form's tables are built by every rank of the node, each a
//! share, not by the leader alone (which stays a measurement setting, `DiagonalSettings`'
//! `tables_by_leader`: CH8.0c1's fill, unchanged). A unit is one chosen level's class (its transfer
//! functions: the class built alone by `DiagonalM2l::build`, with or without the rank's table
//! store, is the full build's class bit for bit, since each part of the build is a function of its key
//! alone) or one distinct conversion. [`assign_units`] gives each unit an owner (longest first, to the
//! least loaded rank, by values), a function of the agreed choice and the node's size, so every rank
//! assigns alike. Each rank builds its units on its pool, checks them (agreed over the node, before any
//! buffer or window), and writes them in unit order into its segment of one `tetraleaf_node::NodeBuffer`
//! of complex values (the classes) and one of real values (the conversions); then the two windows of
//! CH8.0c1's layout are made, the leader copying every unit from its owner's segment, and the buffers
//! are dropped. So the tables live, and are read, exactly as under the leader's fill, and the outputs
//! are its bits. The node holds the tables twice while the windows are filled (the buffers and the
//! windows); the ranks' own copies are dropped before. With a store, each rank's store holds its share,
//! and since Helmholtz CH8.4 a unit some rank's store holds goes to that rank (the lowest such, agreed
//! by one all-reduce over the node, [`holders`]), at no load, the others longest first as before: so a
//! sweep of k in octaves takes from the node's stores every unit a store holds, as one rank's store
//! does per rank, where the units' owners would otherwise move with the units' list. Without a store
//! no unit is held and the owners are those of the units alone. The owners change no bit (each unit is
//! a function of its key alone), only which rank builds it and so the reports' counts per rank.
//! The level reports count this rank's units (a conversion on its key's first level), so their sum
//! over the node is every class once and every distinct conversion once; their bytes are the share's,
//! and each rank's include the offsets' maps, so the node's sum counts the maps once per rank.
//!
//! # The RCR tables
//!
//! Since Helmholtz CH8.0c3 the RCR tables (`HelmholtzTables`: M2M, L2L, the octant y-blocks, the M2L
//! coaxial tables and the stored M2L y-blocks) are one copy per node too ([`rcr_per_node`]), filled as
//! the diagonal tables are: a unit is one part of the tables' build (`HelmholtzTables::part_lens`, a
//! function of the agreed k̂₀, degrees and choice, each part a function of its key alone), each rank
//! builds the parts [`assign_units`] gives it (the parts its store holds first, Helmholtz CH8.4, as
//! above; `HelmholtzTables::build_share`, with its store), writes
//! them into its segment of one `NodeBuffer`, the leader copies every part from its owner's segment
//! into one window in the build's order of its parts, and every rank makes the tables from the window
//! (`HelmholtzTables::from_shared`), the per-rank build's bit for bit. There is no leader's fill. The
//! tables' report counts this rank's share; its bytes are those this rank allocated (the window's on
//! the leader, none elsewhere), so the largest over the node is the node's copy.
//!
//! # Collectives
//!
//! Making a family's window is collective over the node, and so is its drop (`MPI_Win_free`), which
//! happens when the last table holding it drops, that is when the operator, and the `HelmholtzFmm`
//! holding it, drops: every rank of the node drops them at the same point of the program, and on the
//! thread that calls MPI (the rayon workers only borrow the tables). The chosen levels are agreed
//! inputs, so every rank makes the same windows in the same order; the node checks the levels' lengths
//! once more before the window and panics on every rank alike if they differ. A table holds its
//! window's values through an owned read guard (`tetraleaf_node::SharedRead`) for its whole life, so a
//! `MPI_Finalize` with such an operator alive aborts the process: drop the FMM before the universe.
//! The parallel fill's two buffers (above) are made, written once and dropped inside
//! [`diagonal_per_node`], in the same order on every rank of the node, and each rank's build of its
//! share runs before them and must not panic (its inputs are agreed; its lengths are checked and
//! agreed before the first buffer).
//!
//! # Element types
//!
//! `T` is f32 or f64 (`SimdScalar` is sealed to them). A window holds a `tetraleaf_node::Plain` type,
//! so each is made at its concrete type, the values copied in exactly (`to_f64`, and back to f32 for
//! f32), and the holder handed back as `SharedValues<T>` through `Any` (the same type), in safe code.

use std::any::{Any, TypeId};
use std::sync::Arc;
use std::time::{Duration, Instant};

use mpi::collective::SystemOperation;
use mpi::traits::CommunicatorCollectives;
use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_node::{Node, Plain, SharedRead};
use tetraleaf_simd::SimdScalar;
use tetraleaf_tables::helmholtz::batched::BatchedM2l;
use tetraleaf_tables::helmholtz::classes::ClassM2l;
use tetraleaf_tables::helmholtz::dense::DenseM2l;
use tetraleaf_tables::helmholtz::diagonal::{Conversions, DiagonalM2l};
use tetraleaf_tables::helmholtz::shared::{SharedValues, ValuesHolder};
use tetraleaf_tables::helmholtz::store::{LevelBuild, TableBuild, TableStore};
use tetraleaf_tables::helmholtz::{HelmholtzTables, TableChoice};
use tetraleaf_tables::parts::Parts;

use super::operator::diagonal::{self, ChosenLevel, DiagonalLevel, DiagonalSettings};

/// Where the matrix M2L families' tables (Dense, Batched, Classes; Helmholtz CH8.0b), the diagonal
/// form's (Helmholtz CH8.0c1) and the RCR tables (Helmholtz CH8.0c3) live
/// (`HelmholtzTuning::node_tables`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum NodeTables {
    /// The default (Helmholtz CH8.0d): resolved at `HelmholtzFmmBuilder::build` to
    /// [`PerNode`](Self::PerNode) where a node holds more than one rank (the largest number of ranks
    /// on one node, agreed over the ranks, above 1), to [`PerRank`](Self::PerRank) otherwise
    /// (`tetraleaf-validate/results/helmholtz-ch8-0d.md` §4; the user, 2026-12-10, at CH8.0d's
    /// sign-off). `HelmholtzFmm::node_tables` reports the resolved setting, never this.
    #[default]
    Auto,
    /// Every rank builds and holds its own copy (the behaviour before CH8.0b; the default's at one
    /// rank per node).
    PerRank,
    /// One copy per node, in a window of MPI's shared memory that the node's first rank builds
    /// (the diagonal form's tables and the RCR tables by every rank of the node, each a share,
    /// Helmholtz CH8.0c2b and CH8.0c3) and every rank of the node reads (module documentation of `helmholtz::fmm`, "Tables per node").
    PerNode,
}

/// A level's values in a family's window: a range of the values that one owned guard reads.
struct WindowPart<P: Plain> {
    read: Arc<SharedRead<P>>,
    start: usize,
    len: usize,
}

impl<P: Plain> ValuesHolder<P> for WindowPart<P> {
    fn values(&self) -> &[P] {
        &self.read[self.start..self.start + self.len]
    }

    fn bytes_on_rank(&self) -> usize {
        if self.read.window().bytes_on_rank() > 0 {
            self.len * size_of::<P>()
        } else {
            0
        }
    }
}

/// A matrix M2L family as this module builds it per node.
pub(super) trait Family<T: SimdScalar>: Sized {
    /// The family's name in messages.
    const NAME: &'static str;
    /// The values of one level at degree p into locals of `planes` planes.
    fn len_for(p: usize, planes: usize) -> usize;
    /// The values of a chosen level.
    fn level_values(&self, level: usize) -> Option<&[T]>;
    /// The build's report.
    fn report(&self) -> &TableBuild;
    /// The family from held values.
    fn from_shared(
        k_root: Complex<f64>,
        degrees: &[usize],
        values: Vec<Option<SharedValues<T>>>,
        report: TableBuild,
    ) -> Self;
}

macro_rules! family {
    ($t:ident, $name:literal, $len:expr) => {
        impl<T: SimdScalar> Family<T> for $t<T> {
            const NAME: &'static str = $name;
            fn len_for(p: usize, planes: usize) -> usize {
                $len(p, planes)
            }
            fn level_values(&self, level: usize) -> Option<&[T]> {
                $t::level_values(self, level)
            }
            fn report(&self) -> &TableBuild {
                self.build_report()
            }
            fn from_shared(
                k_root: Complex<f64>,
                degrees: &[usize],
                values: Vec<Option<SharedValues<T>>>,
                report: TableBuild,
            ) -> Self {
                $t::from_shared(k_root, degrees, values, report)
            }
        }
    };
}

family!(DenseM2l, "dense", DenseM2l::<T>::level_len_for);
family!(BatchedM2l, "batched", DenseM2l::<T>::level_len_for);
family!(ClassM2l, "class", ClassM2l::<T>::level_len_for);

/// The family of `levels` with one copy per node (module documentation): `build` runs on the
/// node's leader alone, as the private build of the same levels. Collective over the node.
pub(super) fn per_node<T: SimdScalar, F: Family<T>>(
    node: &Node,
    k_root: Complex<f64>,
    degrees: &[usize],
    levels: &[bool],
    build: impl FnOnce() -> F,
) -> F {
    // As the tables' builds: Re k̂₀ = 0 is Yukawa's real path, one local plane.
    let planes = if k_root.re == 0.0 { 1 } else { 2 };
    let lens: Vec<usize> = levels
        .iter()
        .zip(degrees)
        .map(|(&on, &p)| if on { F::len_for(p, planes) } else { 0 })
        .collect();
    agree_lens(node, F::NAME, &lens);
    let built = node.is_leader().then(build);
    // The leader's levels against the lengths, agreed over the node before the window: a defect
    // panics on every rank alike here, never inside the window's `fill`, which must not panic
    // (the node's other ranks would wait for the leader in its barrier).
    let matches = built.as_ref().is_none_or(|table| {
        lens.iter()
            .enumerate()
            .all(|(l, &len)| table.level_values(l).map_or(0, <[T]>::len) == len)
    });
    let mut all = false;
    node.communicator()
        .all_reduce_into(&matches, &mut all, SystemOperation::logical_and());
    assert!(
        all,
        "the leader's {} tables differ from their levels' lengths {lens:?}",
        F::NAME
    );
    let leader = built
        .as_ref()
        .map(|table| move |l: usize| table.level_values(l).unwrap_or(&[]));
    let values = if lens.iter().all(|&len| len == 0) {
        vec![None; lens.len()]
    } else {
        real_shared(node, &lens, leader)
    };
    let report = built.map_or_else(
        || TableBuild {
            levels: vec![Default::default(); degrees.len()],
            store_bytes: None,
        },
        |table| table.report().clone(),
    );
    F::from_shared(k_root, degrees, values, report)
}

/// Checks that every rank of the node has the same lengths per level: one all-reduce of the
/// smallest and largest, and a panic on every rank alike if they differ (the levels are agreed
/// inputs, so this is a defect, not an input error).
fn agree_lens(node: &Node, family: &str, lens: &[usize]) {
    let local: Vec<u64> = lens.iter().map(|&len| len as u64).collect();
    let mut low = vec![0u64; local.len()];
    let mut high = vec![0u64; local.len()];
    let comm = node.communicator();
    comm.all_reduce_into(&local[..], &mut low[..], SystemOperation::min());
    comm.all_reduce_into(&local[..], &mut high[..], SystemOperation::max());
    assert!(
        low == high,
        "the {family} tables' levels differ over the node's ranks: {low:?} to {high:?}"
    );
}

/// A filler of a window's part i from the leader's values through `to` (exact: `P` is `E`).
fn converted<'a, E: Copy + 'a, P>(
    leader: Option<impl Fn(usize) -> &'a [E]>,
    to: fn(E) -> P,
) -> Option<impl Fn(usize, &mut [P])> {
    leader.map(move |leader| {
        move |i: usize, out: &mut [P]| {
            for (out, &v) in out.iter_mut().zip(leader(i)) {
                *out = to(v);
            }
        }
    })
}

/// [`shared_as`] at the window type of the real `T`.
fn real_shared<'a, T: SimdScalar>(
    node: &Node,
    lens: &[usize],
    leader: Option<impl Fn(usize) -> &'a [T]>,
) -> Vec<Option<SharedValues<T>>> {
    if TypeId::of::<T>() == TypeId::of::<f64>() {
        shared_as::<T, f64>(node, lens, converted(leader, |v| RealScalar::to_f64(v)))
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        shared_as::<T, f32>(
            node,
            lens,
            converted(leader, |v| RealScalar::to_f64(v) as f32),
        )
    } else {
        unreachable!("SimdScalar is f32 or f64")
    }
}

/// [`shared_as`] at the window type of `Complex<T>` (Helmholtz CH8.0c1).
fn complex_shared<'a, T: SimdScalar>(
    node: &Node,
    lens: &[usize],
    leader: Option<impl Fn(usize) -> &'a [Complex<T>]>,
) -> Vec<Option<SharedValues<Complex<T>>>> {
    if TypeId::of::<T>() == TypeId::of::<f64>() {
        shared_as::<Complex<T>, Complex<f64>>(
            node,
            lens,
            converted(leader, |v| {
                Complex::new(RealScalar::to_f64(v.re), RealScalar::to_f64(v.im))
            }),
        )
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        shared_as::<Complex<T>, Complex<f32>>(
            node,
            lens,
            converted(leader, |v| {
                Complex::new(
                    RealScalar::to_f64(v.re) as f32,
                    RealScalar::to_f64(v.im) as f32,
                )
            }),
        )
    } else {
        unreachable!("SimdScalar is f32 or f64")
    }
}

/// One window of `P` for every part's values (`lens[i]` values of part i, none for 0), each part
/// filled on the leader by `fill(i, its range)` (values of `P`, which is `E`), and each part's range
/// handed back as `SharedValues<E>`.
fn shared_as<E: Copy + 'static, P: Plain>(
    node: &Node,
    lens: &[usize],
    fill: Option<impl Fn(usize, &mut [P])>,
) -> Vec<Option<SharedValues<E>>> {
    let total: usize = lens.iter().sum();
    let window = node
        .window::<P>(total, |values| {
            // Only the leader fills, and its lengths are the agreed ones (`per_node`,
            // `diagonal_per_node`): nothing here panics.
            if let Some(fill) = fill {
                let mut at = 0;
                for (i, &len) in lens.iter().enumerate().filter(|&(_, &len)| len > 0) {
                    fill(i, &mut values[at..at + len]);
                    at += len;
                }
            }
        })
        .unwrap_or_else(|error| panic!("a window of the node's tables: {error}"));
    let read = Arc::new(Arc::new(window).read_arc());
    let mut start = 0;
    lens.iter()
        .map(|&len| {
            if len == 0 {
                return None;
            }
            let part = WindowPart {
                read: Arc::clone(&read),
                start,
                len,
            };
            start += len;
            let values: Box<dyn Any> = Box::new(SharedValues::<P>::held(Arc::new(part)));
            Some(*values.downcast::<SharedValues<E>>().expect("P is E"))
        })
        .collect()
}

/// The windows' parts of the diagonal form's tables for the `chosen` levels (Helmholtz CH8.0c1): the
/// transfer functions one part per (level, class), in level and class order, in one window of complex
/// values; the conversions once per distinct (degree, power scale), in the order of their first
/// level, each its Legendre then its φ values, in one window of real values.
struct DiagonalLayout {
    /// The (level, class) of each transfer part.
    classes: Vec<(usize, usize)>,
    /// The values of each transfer part.
    class_lens: Vec<usize>,
    /// The distinct (degree, power scale bits).
    keys: Vec<(usize, u64)>,
    /// Each level's key, where chosen.
    key_of: Vec<Option<usize>>,
    /// Each key's first level.
    first: Vec<usize>,
    /// Each key's (Legendre, φ) values.
    conversion_lens: Vec<(usize, usize)>,
}

impl DiagonalLayout {
    fn new<T: SimdScalar>(chosen: &[Option<ChosenLevel>]) -> Self {
        let classes: Vec<(usize, usize)> = chosen
            .iter()
            .enumerate()
            .filter_map(|(l, c)| c.as_ref().map(|c| (l, c)))
            .flat_map(|(l, c)| c.classes.iter().map(move |&k| (l, k)))
            .collect();
        let class_lens = classes
            .iter()
            .map(|&(l, _)| DiagonalM2l::<T>::class_len_for(chosen[l].as_ref().map_or(0, |c| c.p)))
            .collect();
        let mut keys: Vec<(usize, u64)> = Vec::new();
        let key_of: Vec<Option<usize>> = chosen
            .iter()
            .map(|c| {
                c.as_ref().map(|c| {
                    let key = (c.p, c.scale().to_bits());
                    keys.iter().position(|&k| k == key).unwrap_or_else(|| {
                        keys.push(key);
                        keys.len() - 1
                    })
                })
            })
            .collect();
        let first = (0..keys.len())
            .map(|i| {
                key_of
                    .iter()
                    .position(|&k| k == Some(i))
                    .expect("every key has a level")
            })
            .collect();
        let conversion_lens = keys
            .iter()
            .map(|&(p, _)| Conversions::<T>::values_len_for(p))
            .collect();
        Self {
            classes,
            class_lens,
            keys,
            key_of,
            first,
            conversion_lens,
        }
    }

    /// The conversions' window parts' lengths: each key's Legendre, then its φ values.
    fn conversion_part_lens(&self) -> Vec<usize> {
        self.conversion_lens
            .iter()
            .flat_map(|&(legendre, phi)| [legendre, phi])
            .collect()
    }

    /// The values of each unit of the parallel fill (Helmholtz CH8.0c2b): the transfer parts, then the
    /// conversions (a key's Legendre and φ values together), in the windows' order.
    fn unit_values(&self) -> Vec<usize> {
        self.class_lens
            .iter()
            .copied()
            .chain(self.conversion_lens.iter().map(|&(l, f)| l + f))
            .collect()
    }
}

/// The owner on a node of `ranks` ranks of each unit of `values` values (Helmholtz CH8.0c2b; the
/// module documentation, "The parallel fill"), given each unit's holder (Helmholtz CH8.4, [`holders`]:
/// the lowest rank whose table store holds the unit, `ranks` where none does): a held unit goes to
/// its holder, at no load (it is taken from the store, not built); the others longest processing time
/// first, by decreasing values (ties in unit order), each to the rank with the fewest values so far
/// (ties to the lower rank). A function of its arguments alone, so every rank of the node assigns
/// alike from agreed holders; with no unit held, each rank's load is at most the mean plus the largest
/// unit, and with units of positive values no rank is left empty unless the units are fewer than the
/// ranks.
fn assign_units(values: &[usize], holders: &[usize], ranks: usize) -> Vec<usize> {
    let ranks = ranks.max(1);
    let mut order: Vec<usize> = (0..values.len()).filter(|&i| holders[i] >= ranks).collect();
    order.sort_by_key(|&i| (std::cmp::Reverse(values[i]), i));
    let mut load = vec![0usize; ranks];
    let mut owner: Vec<usize> = holders.iter().map(|&h| h.min(ranks - 1)).collect();
    for i in order {
        let rank = (0..load.len())
            .min_by_key(|&r| (load[r], r))
            .expect("a rank");
        owner[i] = rank;
        load[rank] += values[i];
    }
    owner
}

/// Each unit's holder on the node (Helmholtz CH8.4; [`assign_units`]): the lowest node rank whose
/// table store holds it (`held`, this rank's, from the store's keys without marking them used), the
/// node's size where none does. One all-reduce over the node, on every rank alike, store or not (a
/// rank without one holds nothing), so the holders are agreed.
fn holders(node: &Node, held: &[bool]) -> Vec<usize> {
    let (rank, size) = (node.rank() as i32, node.size() as i32);
    let local: Vec<i32> = held.iter().map(|&h| if h { rank } else { size }).collect();
    let mut lowest = vec![0i32; local.len()];
    node.communicator()
        .all_reduce_into(&local[..], &mut lowest[..], SystemOperation::min());
    lowest.into_iter().map(|r| r as usize).collect()
}

/// The diagonal form's tables of the `chosen` levels with one copy per node (Helmholtz CH8.0c1; module
/// documentation): one window of complex values holds every chosen level's classes' transfer
/// functions, one of real values the distinct conversions (by degree and power scale) once each;
/// every rank's levels read them, with the φ step's plans its own. Built by the node's ranks, each a
/// share (Helmholtz CH8.0c2b, "The parallel fill"), or under `settings.tables_by_leader` by the
/// leader alone as the private build of the same levels ([`diagonal::build_levels`] on `parts` with
/// `store`). Collective over the node; no window where no level is chosen.
///
/// [`diagonal::build_levels`]: super::operator::diagonal::build_levels
pub(super) fn diagonal_per_node<T: SimdScalar>(
    node: &Node,
    chosen: &[Option<ChosenLevel>],
    settings: &DiagonalSettings,
    parts: &impl Parts,
    store: Option<&TableStore<T>>,
) -> Vec<Option<DiagonalLevel<T>>> {
    if chosen.iter().all(Option::is_none) {
        return chosen.iter().map(|_| None).collect();
    }
    // Every rank's expectation per level, agreed over the node: the transfer functions' and the
    // conversions' values, and the classes as a mask.
    let expected: Vec<usize> = chosen
        .iter()
        .flat_map(|c| match c {
            Some(c) => {
                let (legendre, phi) = Conversions::<T>::values_len_for(c.p);
                [
                    c.classes.len() * DiagonalM2l::<T>::class_len_for(c.p),
                    legendre + phi,
                    c.classes.iter().map(|&k| 1usize << k).sum(),
                ]
            }
            None => [0, 0, 0],
        })
        .collect();
    agree_lens(node, "diagonal", &expected);
    // The fill is agreed with the node's settings (`HelmholtzFmmBuilder`'s step 1); the check here
    // keeps a direct caller of the operator from waiting in different collectives.
    agree_lens(
        node,
        "diagonal fill",
        &[usize::from(settings.tables_by_leader)],
    );
    let layout = DiagonalLayout::new::<T>(chosen);
    if settings.tables_by_leader {
        by_leader(node, chosen, settings, &layout, || {
            diagonal::build_levels(chosen, settings, parts, store)
        })
    } else if TypeId::of::<T>() == TypeId::of::<f64>() {
        by_ranks::<T, f64>(node, chosen, settings, &layout, parts, store)
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        by_ranks::<T, f32>(node, chosen, settings, &layout, parts, store)
    } else {
        unreachable!("SimdScalar is f32 or f64")
    }
}

/// The leader's fill (Helmholtz CH8.0c1): `build` on the leader alone, its levels checked against the
/// choice (agreed over the node), copied into the windows.
fn by_leader<T: SimdScalar>(
    node: &Node,
    chosen: &[Option<ChosenLevel>],
    settings: &DiagonalSettings,
    layout: &DiagonalLayout,
    build: impl FnOnce() -> Vec<Option<DiagonalLevel<T>>>,
) -> Vec<Option<DiagonalLevel<T>>> {
    let built = node.is_leader().then(build);
    // The leader's levels against the choice, agreed before any window (whose `fill` must not panic).
    let matches = built.as_ref().is_none_or(|levels| {
        levels.len() == chosen.len()
            && levels
                .iter()
                .zip(chosen)
                .all(|(level, c)| match (level, c) {
                    (Some(level), Some(c)) => {
                        let (legendre, phi) = Conversions::<T>::values_len_for(c.p);
                        level.m2l.degree() == c.p
                            && level.m2l.stored_classes() == c.classes
                            && c.classes.iter().all(|&k| {
                                level.m2l.class_samples(k).map(<[Complex<T>]>::len)
                                    == Some(DiagonalM2l::<T>::class_len_for(c.p))
                            })
                            && level.conversions.degree() == c.p
                            && level.conversions.legendre_values().len() == legendre
                            && level.conversions.phi_values().len() == phi
                    }
                    (None, None) => true,
                    _ => false,
                })
    });
    let mut all = false;
    node.communicator()
        .all_reduce_into(&matches, &mut all, SystemOperation::logical_and());
    assert!(
        all,
        "the leader's diagonal tables differ from the chosen levels {chosen:?}"
    );
    let leader = built.as_ref().map(|levels| {
        move |i: usize| {
            let (l, k) = layout.classes[i];
            levels[l]
                .as_ref()
                .and_then(|level| level.m2l.class_samples(k))
                .unwrap_or(&[])
        }
    });
    let transfer = complex_shared(node, &layout.class_lens, leader);
    let leader = built.as_ref().map(|levels| {
        move |i: usize| {
            levels[layout.first[i / 2]]
                .as_ref()
                .map_or(&[][..], |level| {
                    if i.is_multiple_of(2) {
                        level.conversions.legendre_values()
                    } else {
                        level.conversions.phi_values()
                    }
                })
        }
    });
    let values = real_shared(node, &layout.conversion_part_lens(), leader);
    let own: Vec<Option<(LevelBuild, (Duration, Duration))>> = match &built {
        Some(levels) => levels
            .iter()
            .map(|level| {
                level
                    .as_ref()
                    .map(|level| (level.report.clone(), level.build))
            })
            .collect(),
        None => vec![None; chosen.len()],
    };
    let reports: Vec<LevelBuild> = built.as_ref().map_or_else(
        || vec![LevelBuild::default(); chosen.len()],
        |levels| {
            levels
                .iter()
                .map(|level| {
                    level
                        .as_ref()
                        .map(|level| level.m2l.build_report().clone())
                        .unwrap_or_default()
                })
                .collect()
        },
    );
    from_windows(chosen, settings, layout, transfer, values, &reports, &own)
}

/// The levels from the windows' parts: each level's classes' transfer functions and its key's
/// conversions, with the transfer functions' build `reports` and each level's `own` (level report,
/// build times) on this rank.
fn from_windows<T: SimdScalar>(
    chosen: &[Option<ChosenLevel>],
    settings: &DiagonalSettings,
    layout: &DiagonalLayout,
    transfer: Vec<Option<SharedValues<Complex<T>>>>,
    values: Vec<Option<SharedValues<T>>>,
    reports: &[LevelBuild],
    own: &[Option<(LevelBuild, (Duration, Duration))>],
) -> Vec<Option<DiagonalLevel<T>>> {
    let mut transfer = transfer.into_iter();
    let mut values = values.into_iter();
    let conversions: Vec<Arc<Conversions<T>>> = layout
        .keys
        .iter()
        .map(|&(p, _)| {
            let legendre = values.next().flatten().expect("the Legendre values");
            let phi = values.next().flatten().expect("the φ values");
            Arc::new(Conversions::from_shared(p, legendre, phi))
        })
        .collect();
    chosen
        .iter()
        .enumerate()
        .map(|(l, c)| {
            let c = c.as_ref()?;
            let values = (0..c.classes.len())
                .map(|_| transfer.next().flatten().expect("a class's values"))
                .collect();
            let m2l = DiagonalM2l::from_shared(c.p, c.k, &c.classes, values, reports[l].clone());
            let conversions =
                Arc::clone(&conversions[layout.key_of[l].expect("a chosen level's key")]);
            let (report, build) = own[l].clone().unwrap_or_default();
            Some(DiagonalLevel::from_tables(
                m2l,
                conversions,
                settings,
                l,
                build,
                report,
            ))
        })
        .collect()
}

/// The parallel fill (Helmholtz CH8.0c2b; module documentation, "The parallel fill") at the window
/// types `Complex<P>` and `P` of `T` (the same type): each rank builds the units [`assign_units`]
/// gives it on `parts` (with its `store`), checks them (agreed), writes them into its segments of one
/// `NodeBuffer` of complex values and one of real values, and the leader copies every unit from its
/// owner's segment into the windows of [`by_leader`]'s layout.
fn by_ranks<T: SimdScalar, P: Plain + RealScalar>(
    node: &Node,
    chosen: &[Option<ChosenLevel>],
    settings: &DiagonalSettings,
    layout: &DiagonalLayout,
    parts: &impl Parts,
    store: Option<&TableStore<T>>,
) -> Vec<Option<DiagonalLevel<T>>>
where
    Complex<P>: Plain,
{
    let unit_values = layout.unit_values();
    // The units this rank's store holds (Helmholtz CH8.4): each level's classes, then the conversions.
    let held: Vec<bool> = match store {
        None => vec![false; unit_values.len()],
        Some(store) => {
            let mut held = Vec::with_capacity(unit_values.len());
            for (l, c) in chosen.iter().enumerate() {
                let Some(c) = c else { continue };
                let level: Vec<usize> = layout
                    .classes
                    .iter()
                    .filter(|&&(at, _)| at == l)
                    .map(|&(_, class)| class)
                    .collect();
                held.extend(DiagonalM2l::classes_held(
                    c.p,
                    c.k,
                    &level,
                    settings.build,
                    store,
                ));
            }
            held.extend(
                layout
                    .keys
                    .iter()
                    .map(|&(p, scale)| Conversions::held(p, f64::from_bits(scale), store)),
            );
            held
        }
    };
    let owner = assign_units(&unit_values, &holders(node, &held), node.size());
    let classes = layout.classes.len();
    let rank = node.rank();
    // Each unit's offset in its owner's segment (complex for the classes, real for the conversions),
    // in unit order.
    let mut offset = vec![0; unit_values.len()];
    let mut ends = vec![[0usize; 2]; node.size()];
    for (u, &r) in owner.iter().enumerate() {
        let kind = usize::from(u >= classes);
        offset[u] = ends[r][kind];
        ends[r][kind] += unit_values[u];
    }
    // This rank's units: per level its classes in one build, and its conversions; each timed and
    // reported on the level (a conversion on its key's first level).
    let mine = |u: usize| owner[u] == rank;
    let mut own: Vec<Option<(LevelBuild, (Duration, Duration))>> = chosen
        .iter()
        .map(|c| c.as_ref().map(|_| Default::default()))
        .collect();
    let mut tables: Vec<Option<DiagonalM2l<T>>> = vec![None; chosen.len()];
    for (l, c) in chosen.iter().enumerate() {
        let Some(c) = c else { continue };
        let share: Vec<usize> = (0..classes)
            .filter(|&u| mine(u) && layout.classes[u].0 == l)
            .map(|u| layout.classes[u].1)
            .collect();
        if share.is_empty() {
            continue;
        }
        let clock = Instant::now();
        let m2l = DiagonalM2l::build(c.p, c.k, &share, settings.build, parts, store);
        let seconds = clock.elapsed();
        if let Some((report, (transfer, _))) = own[l].as_mut() {
            add(report, m2l.build_report());
            *transfer += seconds;
        }
        tables[l] = Some(m2l);
    }
    let mut conversions: Vec<Option<Arc<Conversions<T>>>> = vec![None; layout.keys.len()];
    for (j, &(p, scale)) in layout.keys.iter().enumerate() {
        if !mine(classes + j) {
            continue;
        }
        let clock = Instant::now();
        let (built, report) = Conversions::build(p, f64::from_bits(scale), store);
        let seconds = clock.elapsed();
        if let Some((level, (_, time))) = own[layout.first[j]].as_mut() {
            add(level, &report);
            *time += seconds;
        }
        conversions[j] = Some(built);
    }
    // This rank's units against the layout, agreed before any buffer or window (whose `fill` must not
    // panic): a defect fails every rank of the node here alike.
    let class_values = |u: usize| {
        let (l, k) = layout.classes[u];
        tables[l].as_ref().and_then(|m2l| m2l.class_samples(k))
    };
    let matches = (0..classes)
        .filter(|&u| mine(u))
        .all(|u| class_values(u).map(<[Complex<T>]>::len) == Some(layout.class_lens[u]))
        && conversions.iter().enumerate().all(|(j, c)| {
            c.as_ref().is_none_or(|c| {
                (c.legendre_values().len(), c.phi_values().len()) == layout.conversion_lens[j]
            })
        });
    let mut all = false;
    node.communicator()
        .all_reduce_into(&matches, &mut all, SystemOperation::logical_and());
    assert!(
        all,
        "a rank's share of the diagonal tables differs from the chosen levels {chosen:?}"
    );
    let to = |v: T| P::from_f64(RealScalar::to_f64(v));
    let mut complex = node
        .buffer::<Complex<P>>(ends[rank][0])
        .unwrap_or_else(|error| panic!("a buffer of the node's diagonal tables: {error}"));
    complex.write(|segment| {
        for u in (0..classes).filter(|&u| mine(u)) {
            let values = class_values(u).unwrap_or(&[]);
            for (out, v) in segment[offset[u]..offset[u] + values.len()]
                .iter_mut()
                .zip(values)
            {
                *out = Complex::new(to(v.re), to(v.im));
            }
        }
    });
    let mut real = node
        .buffer::<P>(ends[rank][1])
        .unwrap_or_else(|error| panic!("a buffer of the node's diagonal conversions: {error}"));
    real.write(|segment| {
        for (j, c) in conversions.iter().enumerate() {
            let Some(c) = c else { continue };
            let at = offset[classes + j];
            let (legendre, phi) = (c.legendre_values(), c.phi_values());
            for (out, &v) in segment[at..at + legendre.len() + phi.len()]
                .iter_mut()
                .zip(legendre.iter().chain(phi))
            {
                *out = to(v);
            }
        }
    });
    // The rank's own copies are in the buffers: dropped before the windows (but for the transfer
    // functions' build reports, which the levels keep).
    let reports: Vec<LevelBuild> = tables
        .iter()
        .map(|m2l| {
            m2l.as_ref()
                .map(|m| m.build_report().clone())
                .unwrap_or_default()
        })
        .collect();
    drop(tables);
    drop(conversions);
    let transfer = {
        let read = complex.read();
        let buffer = &complex;
        let fill = node.is_leader().then(|| {
            let read = &read;
            let (offset, owner) = (&offset, &owner);
            move |i: usize, out: &mut [Complex<P>]| {
                let at = buffer.segment(owner[i]).start + offset[i];
                out.copy_from_slice(&read[at..at + out.len()]);
            }
        });
        shared_as::<Complex<T>, Complex<P>>(node, &layout.class_lens, fill)
    };
    let values = {
        let read = real.read();
        let buffer = &real;
        let fill = node.is_leader().then(|| {
            let read = &read;
            let (offset, owner) = (&offset, &owner);
            move |i: usize, out: &mut [P]| {
                // Part i is key i / 2's Legendre (even) or φ (odd) values.
                let u = classes + i / 2;
                let mut at = buffer.segment(owner[u]).start + offset[u];
                if !i.is_multiple_of(2) {
                    at += layout.conversion_lens[i / 2].0;
                }
                out.copy_from_slice(&read[at..at + out.len()]);
            }
        });
        shared_as::<T, P>(node, &layout.conversion_part_lens(), fill)
    };
    // The buffers' drops, collective over the node, in the same order on every rank.
    drop(complex);
    drop(real);
    from_windows(chosen, settings, layout, transfer, values, &reports, &own)
}

/// The RCR tables of `choice` with one copy per node (Helmholtz CH8.0c3; module documentation, "The
/// RCR tables"): the parts of the build ([`HelmholtzTables::part_lens`]) are given owners by
/// [`assign_units`], each rank builds its share on `parts` (with its `store`,
/// [`HelmholtzTables::build_share`]), writes it into its segment of one `NodeBuffer`, the leader copies
/// every part from its owner's segment into one window in the parts' order, and every rank makes the
/// tables from the window's ranges ([`HelmholtzTables::from_shared`]), the per-rank build's bit for
/// bit. Collective over the node, every rank with the same inputs; no buffer or window where the build
/// has no part. The tables' report counts this rank's share (its bytes those it allocated: the window
/// on the leader).
pub(super) fn rcr_per_node<T: SimdScalar>(
    node: &Node,
    k_root: Complex<f64>,
    degrees: &[usize],
    choice: &TableChoice<'_>,
    parts: &impl Parts,
    store: Option<&TableStore<T>>,
) -> HelmholtzTables<T> {
    if TypeId::of::<T>() == TypeId::of::<f64>() {
        rcr_by_ranks::<T, f64>(node, k_root, degrees, choice, parts, store)
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        rcr_by_ranks::<T, f32>(node, k_root, degrees, choice, parts, store)
    } else {
        unreachable!("SimdScalar is f32 or f64")
    }
}

/// [`rcr_per_node`] at the window type `P` of `T` (the same type).
fn rcr_by_ranks<T: SimdScalar, P: Plain + RealScalar>(
    node: &Node,
    k_root: Complex<f64>,
    degrees: &[usize],
    choice: &TableChoice<'_>,
    parts: &impl Parts,
    store: Option<&TableStore<T>>,
) -> HelmholtzTables<T> {
    let lens = HelmholtzTables::<T>::part_lens(k_root, degrees, choice);
    agree_lens(node, "RCR", &lens);
    // The parts this rank's store holds (Helmholtz CH8.4).
    let held = store.map_or_else(
        || vec![false; lens.len()],
        |store| HelmholtzTables::parts_held(k_root, degrees, choice, store),
    );
    let owner = assign_units(&lens, &holders(node, &held), node.size());
    let rank = node.rank();
    let share: Vec<usize> = (0..lens.len()).filter(|&i| owner[i] == rank).collect();
    // Each part's offset in its owner's segment, in part order.
    let mut offset = vec![0; lens.len()];
    let mut ends = vec![0usize; node.size()];
    for (i, &r) in owner.iter().enumerate() {
        offset[i] = ends[r];
        ends[r] += lens[i];
    }
    let (values, report) =
        HelmholtzTables::<T>::build_share(k_root, degrees, choice, &share, parts, store);
    if lens.is_empty() {
        // No part on any rank (the lengths are agreed): no buffer, no window.
        return HelmholtzTables::from_shared(k_root, degrees, choice, Vec::new(), report);
    }
    // This rank's share against the lengths, agreed before the buffer and the window (whose
    // `fill` must not panic): a defect fails every rank of the node here alike.
    let matches =
        values.len() == share.len() && share.iter().zip(&values).all(|(&i, v)| v.len() == lens[i]);
    let mut all = false;
    node.communicator()
        .all_reduce_into(&matches, &mut all, SystemOperation::logical_and());
    assert!(
        all,
        "a rank's share of the RCR tables differs from their parts' lengths"
    );
    let to = |v: T| P::from_f64(RealScalar::to_f64(v));
    let mut buffer = node
        .buffer::<P>(ends[rank])
        .unwrap_or_else(|error| panic!("a buffer of the node's RCR tables: {error}"));
    buffer.write(|segment| {
        for (&i, values) in share.iter().zip(&values) {
            for (out, &v) in segment[offset[i]..offset[i] + values.len()]
                .iter_mut()
                .zip(values.iter())
            {
                *out = to(v);
            }
        }
    });
    // The rank's own copies are in the buffer (but what its store holds): dropped before the
    // window.
    drop(values);
    let shared = {
        let read = buffer.read();
        let buffer = &buffer;
        let fill = node.is_leader().then(|| {
            let read = &read;
            let (offset, owner) = (&offset, &owner);
            move |i: usize, out: &mut [P]| {
                let at = buffer.segment(owner[i]).start + offset[i];
                out.copy_from_slice(&read[at..at + out.len()]);
            }
        });
        shared_as::<T, P>(node, &lens, fill)
    };
    // The buffer's drop, collective over the node, in the same order on every rank.
    drop(buffer);
    let values = shared
        .into_iter()
        .map(|v| v.unwrap_or_else(|| SharedValues::owned(Arc::default())))
        .collect();
    HelmholtzTables::from_shared(k_root, degrees, choice, values, report)
}

/// Adds a build's counts to `total`.
fn add(total: &mut LevelBuild, build: &LevelBuild) {
    total.built += build.built;
    total.reused += build.reused;
    total.seconds += build.seconds;
    total.bytes += build.bytes;
}

#[cfg(test)]
mod tests {
    use super::assign_units;

    /// Every unit once, the same for the same input, each rank's load within the mean plus the
    /// largest unit, ranks empty only when the units are fewer, and one rank given everything.
    #[test]
    fn the_units_are_assigned_once_and_balanced() {
        let cases: [&[usize]; 5] = [
            &[],
            &[5],
            &[9, 9, 9, 9, 3, 3, 3, 1, 1, 7],
            &[100, 1, 1, 1, 1, 1, 1, 1],
            &[4; 34],
        ];
        for values in cases {
            for ranks in [1, 2, 3, 4, 6, 40] {
                let none = vec![ranks; values.len()];
                let owner = assign_units(values, &none, ranks);
                assert_eq!(owner, assign_units(values, &none, ranks), "deterministic");
                assert_eq!(owner.len(), values.len(), "every unit once");
                assert!(owner.iter().all(|&r| r < ranks));
                let mut load = vec![0usize; ranks];
                for (u, &r) in owner.iter().enumerate() {
                    load[r] += values[u];
                }
                let sum: usize = values.iter().sum();
                let largest = values.iter().copied().max().unwrap_or(0);
                assert!(
                    load.iter().all(|&l| l * ranks <= sum + largest * ranks),
                    "{values:?} on {ranks}: {load:?}"
                );
                let busy = (0..ranks).filter(|r| owner.contains(r)).count();
                assert_eq!(busy, ranks.min(values.len()), "{values:?} on {ranks}");
                if ranks == 1 {
                    assert!(owner.iter().all(|&r| r == 0));
                }
            }
        }
    }

    /// Held units (Helmholtz CH8.4) go to their holders; the others are assigned as the units alone
    /// would be on ranks whose loads start at zero, so they are the same as without the held units
    /// (`assign_units` of the others alone); with every unit held, every unit to its holder.
    #[test]
    fn held_units_stay_with_their_holders() {
        let values = [9, 9, 9, 9, 3, 3, 3, 1, 1, 7, 12, 5];
        for ranks in [1, 2, 3, 4, 40] {
            // Every third unit held, by rank u mod ranks.
            let holders: Vec<usize> = (0..values.len())
                .map(|u| if u % 3 == 0 { u % ranks } else { ranks })
                .collect();
            let owner = assign_units(&values, &holders, ranks);
            assert_eq!(
                owner,
                assign_units(&values, &holders, ranks),
                "deterministic"
            );
            let free: Vec<usize> = (0..values.len()).filter(|u| u % 3 != 0).collect();
            let alone = assign_units(
                &free.iter().map(|&u| values[u]).collect::<Vec<_>>(),
                &vec![ranks; free.len()],
                ranks,
            );
            for (u, &r) in owner.iter().enumerate() {
                if u % 3 == 0 {
                    assert_eq!(r, holders[u], "unit {u} on {ranks}");
                } else {
                    let i = free.iter().position(|&f| f == u).expect("a free unit");
                    assert_eq!(r, alone[i], "unit {u} on {ranks}");
                }
            }
            let every: Vec<usize> = (0..values.len()).map(|u| (u * 7) % ranks).collect();
            assert_eq!(assign_units(&values, &every, ranks), every, "{ranks}");
        }
    }
}
