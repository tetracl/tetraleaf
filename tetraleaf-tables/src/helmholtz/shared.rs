//! The values a matrix M2L family's level holds, owned or held for the table by its caller
//! (Helmholtz CH8.0b; `docs/design/node-tables.md` §5), and since Helmholtz CH8.0c1 the diagonal
//! form's tables' too, since Helmholtz CH8.0c3 each part of the RCR tables
//! ([`HelmholtzTables`](super::HelmholtzTables), "Held values").
//!
//! [`DenseM2l`](super::dense::DenseM2l), [`BatchedM2l`](super::batched::BatchedM2l) and
//! [`ClassM2l`](super::classes::ClassM2l) hold each level's matrices, the diagonal form's
//! [`DiagonalM2l`](super::diagonal::DiagonalM2l) each class's transfer functions and its
//! [`Conversions`](super::diagonal::Conversions) their Legendre and φ tables, as [`SharedValues`]: an
//! `Arc<Vec<T>>` (what their builds make, shared with the [`TableStore`](super::store::TableStore)), or
//! a caller's [`ValuesHolder`], which hands out the same values from memory this crate does not own: in
//! tetraleaf-exec a range of a window of MPI's shared memory that one rank of a node filled and every
//! rank of the node reads (`tetraleaf-node`). This crate stays free of MPI: it sees the holder only
//! through the trait.
//!
//! A table made by a family's `from_shared` reads its values through `Deref` exactly as a built table
//! reads its `Vec`s, so its `matrix`, `planes` and `m2l` are the built table's bit for bit when the
//! holder holds the built table's values. A holder hands out the same slice for its whole life and is
//! read by the rayon workers of a level call (`Send + Sync`).

use core::fmt;
use core::ops::Deref;
use std::sync::Arc;

use tetraleaf_math::Complex;

/// A caller's owner of a level's values (module documentation): the same slice for as long as it
/// lives, read from any thread.
pub trait ValuesHolder<T>: Send + Sync {
    /// The values, the same slice on every call.
    fn values(&self) -> &[T];

    /// The bytes of the values that this process allocated for them (0 where another process of the
    /// node did).
    fn bytes_on_rank(&self) -> usize;
}

/// The values of one level of a matrix M2L family (or one class of the diagonal form, one part of the
/// RCR tables): owned, or held by a caller's [`ValuesHolder`]
/// (module documentation). Its `Debug` text is the slice's, as a `Vec`'s.
pub struct SharedValues<T: 'static>(Repr<T>);

enum Repr<T: 'static> {
    /// Values this process owns.
    Owned(Arc<Vec<T>>),
    /// Values a caller holds.
    Held(Arc<dyn ValuesHolder<T>>),
}

impl<T: 'static> SharedValues<T> {
    /// Values this process owns, shared by `Arc` (with the store, or another table).
    pub fn owned(values: Arc<Vec<T>>) -> Self {
        Self(Repr::Owned(values))
    }

    /// Values a caller holds.
    pub fn held(holder: Arc<dyn ValuesHolder<T>>) -> Self {
        Self(Repr::Held(holder))
    }

    /// Whether a caller's holder holds the values.
    pub fn is_held(&self) -> bool {
        matches!(self.0, Repr::Held(_))
    }

    /// The bytes this process allocated for the values: all of them where owned, the holder's
    /// [`ValuesHolder::bytes_on_rank`] where held.
    pub fn bytes_on_rank(&self) -> usize {
        match &self.0 {
            Repr::Owned(values) => values.len() * size_of::<T>(),
            Repr::Held(holder) => holder.bytes_on_rank(),
        }
    }
}

impl<T: 'static> Clone for SharedValues<T> {
    fn clone(&self) -> Self {
        Self(match &self.0 {
            Repr::Owned(values) => Repr::Owned(Arc::clone(values)),
            Repr::Held(holder) => Repr::Held(Arc::clone(holder)),
        })
    }
}

impl<T: 'static> Deref for SharedValues<T> {
    type Target = [T];

    fn deref(&self) -> &[T] {
        match &self.0 {
            Repr::Owned(values) => values,
            Repr::Held(holder) => holder.values(),
        }
    }
}

impl<T: fmt::Debug + 'static> fmt::Debug for SharedValues<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(&**self, f)
    }
}

/// Checks the values that a family's `from_shared` receives: one entry per degree, none on levels 0
/// and 1, each chosen level `len(p_l, local_planes)` values, k̂₀ as the builds take it; returns the
/// local planes (2, or 1 for Yukawa's Re k̂₀ = 0).
///
/// # Panics
///
/// On any of these.
pub(super) fn checked_planes<T: 'static>(
    family: &str,
    k_root: Complex<f64>,
    degrees: &[usize],
    values: &[Option<SharedValues<T>>],
    len: impl Fn(usize, usize) -> usize,
) -> usize {
    assert!(
        k_root.re.is_finite()
            && k_root.im.is_finite()
            && ((k_root.re > 0.0 && k_root.im >= 0.0) || (k_root.re == 0.0 && k_root.im > 0.0)),
        "k̂₀ must be finite and nonzero with Re ≥ 0 and Im ≥ 0, got {k_root:?}"
    );
    assert_eq!(
        values.len(),
        degrees.len(),
        "one entry per level: {} entries, {} degrees",
        values.len(),
        degrees.len()
    );
    assert!(
        values.iter().take(2).all(Option::is_none),
        "no {family} M2L on levels 0 and 1: they have no V list"
    );
    let local_planes = if k_root.re == 0.0 { 1 } else { 2 };
    for (l, (&p, level)) in degrees.iter().zip(values).enumerate() {
        if let Some(level) = level {
            let want = len(p, local_planes);
            assert_eq!(
                level.len(),
                want,
                "the {family} values of level {l} (degree {p}): {} values, {want} expected",
                level.len()
            );
        }
    }
    local_planes
}
