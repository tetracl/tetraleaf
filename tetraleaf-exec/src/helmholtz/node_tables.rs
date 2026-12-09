//! One copy per node of the matrix M2L families' tables (Helmholtz CH8.0b) and of the diagonal form's
//! (Helmholtz CH8.0c1; `docs/design/node-tables.md`).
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
//! chooses the levels and their classes alike (`diagonal::choose`, from agreed inputs), the leader
//! builds the chosen levels, one window of complex values holds every level's classes' transfer
//! functions and one of real values the distinct conversions (by degree and power scale), and every
//! rank makes its levels from them (`DiagonalM2l::from_shared`, `Conversions::from_shared`), with the
//! φ step's plans its own.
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
use tetraleaf_tables::helmholtz::diagonal::{Conversions, DiagonalM2l};
use tetraleaf_tables::helmholtz::shared::{SharedValues, ValuesHolder};
use tetraleaf_tables::helmholtz::store::TableBuild;

use super::operator::diagonal::{ChosenLevel, DiagonalLevel, DiagonalSettings};

/// Where the matrix M2L families' tables (Dense, Batched, Classes; Helmholtz CH8.0b) and the diagonal
/// form's (Helmholtz CH8.0c1) live (`HelmholtzFmmBuilder::node_tables`).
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

/// [`shared_as`] at the window type of the real `T`.
fn real_shared<'a, T: SimdScalar>(
    node: &Node,
    lens: &[usize],
    leader: Option<impl Fn(usize) -> &'a [T]>,
) -> Vec<Option<SharedValues<T>>> {
    if TypeId::of::<T>() == TypeId::of::<f64>() {
        shared_as::<T, f64>(node, lens, leader, |v| RealScalar::to_f64(v))
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        shared_as::<T, f32>(node, lens, leader, |v| RealScalar::to_f64(v) as f32)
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
        shared_as::<Complex<T>, Complex<f64>>(node, lens, leader, |v| {
            Complex::new(RealScalar::to_f64(v.re), RealScalar::to_f64(v.im))
        })
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        shared_as::<Complex<T>, Complex<f32>>(node, lens, leader, |v| {
            Complex::new(
                RealScalar::to_f64(v.re) as f32,
                RealScalar::to_f64(v.im) as f32,
            )
        })
    } else {
        unreachable!("SimdScalar is f32 or f64")
    }
}

/// One window of `P` for every part's values (`lens[i]` values of part i, none for 0), filled on
/// the leader from `leader` through `to` (exact: `P` is `E`), and each part's range handed back as
/// `SharedValues<E>`.
fn shared_as<'a, E: Copy + 'static, P: Plain>(
    node: &Node,
    lens: &[usize],
    leader: Option<impl Fn(usize) -> &'a [E]>,
    to: fn(E) -> P,
) -> Vec<Option<SharedValues<E>>> {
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
            Some(*values.downcast::<SharedValues<E>>().expect("P is E"))
        })
        .collect()
}

/// The diagonal form's tables of the `chosen` levels with one copy per node (Helmholtz CH8.0c1; module
/// documentation): `build` runs on the node's leader alone, as the private build of the same levels
/// (`diagonal::build_levels`); one window of complex values
/// holds every chosen level's classes' transfer functions, one of real values the distinct
/// conversions (by degree and power scale) once each; every rank's levels read them, with the φ step's
/// plans its own. Collective over the node; no window where no level is chosen.
pub(super) fn diagonal_per_node<T: SimdScalar>(
    node: &Node,
    chosen: &[Option<ChosenLevel>],
    settings: &DiagonalSettings,
    build: impl FnOnce() -> Vec<Option<DiagonalLevel<T>>>,
) -> Vec<Option<DiagonalLevel<T>>> {
    if chosen.iter().all(Option::is_none) {
        return build();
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
    // The transfer functions: one part per (level, class), in level and class order.
    let classes: Vec<(usize, usize)> = chosen
        .iter()
        .enumerate()
        .filter_map(|(l, c)| c.as_ref().map(|c| (l, c)))
        .flat_map(|(l, c)| c.classes.iter().map(move |&k| (l, k)))
        .collect();
    let lens: Vec<usize> = classes
        .iter()
        .map(|&(l, _)| DiagonalM2l::<T>::class_len_for(chosen[l].as_ref().map_or(0, |c| c.p)))
        .collect();
    let leader = built.as_ref().map(|levels| {
        let classes = &classes;
        move |i: usize| {
            let (l, k) = classes[i];
            levels[l]
                .as_ref()
                .and_then(|level| level.m2l.class_samples(k))
                .unwrap_or(&[])
        }
    });
    let mut transfer = complex_shared(node, &lens, leader).into_iter();
    // The conversions: the distinct (degree, power scale) once each, the Legendre then the φ values.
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
    let first: Vec<usize> = (0..keys.len())
        .map(|i| {
            key_of
                .iter()
                .position(|&k| k == Some(i))
                .expect("every key has a level")
        })
        .collect();
    let lens: Vec<usize> = keys
        .iter()
        .flat_map(|&(p, _)| {
            let (legendre, phi) = Conversions::<T>::values_len_for(p);
            [legendre, phi]
        })
        .collect();
    let leader = built.as_ref().map(|levels| {
        let first = &first;
        move |i: usize| {
            levels[first[i / 2]].as_ref().map_or(&[][..], |level| {
                if i.is_multiple_of(2) {
                    level.conversions.legendre_values()
                } else {
                    level.conversions.phi_values()
                }
            })
        }
    });
    let mut values = real_shared(node, &lens, leader).into_iter();
    let conversions: Vec<Arc<Conversions<T>>> = keys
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
            let own = built.as_ref().and_then(|levels| levels[l].as_ref());
            let m2l_report =
                own.map_or_else(Default::default, |level| level.m2l.build_report().clone());
            let m2l = DiagonalM2l::from_shared(c.p, c.k, &c.classes, values, m2l_report);
            let conversions = Arc::clone(&conversions[key_of[l].expect("a chosen level's key")]);
            Some(DiagonalLevel::from_tables(
                m2l,
                conversions,
                settings,
                l,
                own.map_or_else(Default::default, |level| level.build),
                own.map_or_else(Default::default, |level| level.report.clone()),
            ))
        })
        .collect()
}
