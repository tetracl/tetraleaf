//! One copy per node of the matrix M2L families' tables (Helmholtz CH8.0b;
//! `docs/design/node-tables.md`).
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
//!
//! # Element types
//!
//! `T` is f32 or f64 (`SimdScalar` is sealed to them). A window holds a `tetraleaf_node::Plain` type,
//! so each is made at its concrete type, the values copied in exactly (`to_f64`, and back to f32 for
//! f32), and the holder handed back as `SharedValues<T>` through `Any` (the same type), in safe code.

use std::any::{Any, TypeId};
use std::sync::Arc;

use mpi::collective::SystemOperation;
use mpi::traits::CommunicatorCollectives;
use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_node::{Node, Plain, SharedRead};
use tetraleaf_simd::SimdScalar;
use tetraleaf_tables::helmholtz::batched::BatchedM2l;
use tetraleaf_tables::helmholtz::classes::ClassM2l;
use tetraleaf_tables::helmholtz::dense::DenseM2l;
use tetraleaf_tables::helmholtz::shared::{SharedValues, ValuesHolder};
use tetraleaf_tables::helmholtz::store::TableBuild;

/// Where the matrix M2L families' tables (Dense, Batched, Classes) live (Helmholtz CH8.0b;
/// `HelmholtzFmmBuilder::node_tables`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum NodeTables {
    /// Every rank builds and holds its own copy (the default; the behaviour before CH8.0b).
    #[default]
    PerRank,
    /// One copy per node, in a window of MPI's shared memory that the node's first rank builds and
    /// every rank of the node reads (module documentation of `helmholtz::fmm`, "Tables per node").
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
    } else if TypeId::of::<T>() == TypeId::of::<f64>() {
        shared_as::<T, f64>(node, &lens, leader, |v| RealScalar::to_f64(v))
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        shared_as::<T, f32>(node, &lens, leader, |v| RealScalar::to_f64(v) as f32)
    } else {
        unreachable!("SimdScalar is f32 or f64")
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

/// One window of `P` for every level's values, filled on the leader from `leader` through `to`
/// (exact: `P` is `T`), and each level's range handed back as `SharedValues<T>`.
fn shared_as<'a, T: SimdScalar, P: Plain>(
    node: &Node,
    lens: &[usize],
    leader: Option<impl Fn(usize) -> &'a [T]>,
    to: fn(T) -> P,
) -> Vec<Option<SharedValues<T>>> {
    let total: usize = lens.iter().sum();
    let window = node
        .window::<P>(total, |values| {
            // Only the leader fills, and its lengths are the agreed ones (`per_node`): nothing
            // here panics.
            if let Some(leader) = leader {
                let mut at = 0;
                for (l, &len) in lens.iter().enumerate().filter(|&(_, &len)| len > 0) {
                    for (out, &v) in values[at..at + len].iter_mut().zip(leader(l)) {
                        *out = to(v);
                    }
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
            Some(*values.downcast::<SharedValues<T>>().expect("P is T"))
        })
        .collect()
}
