//! The batched M2L's tables of the Helmholtz family (Helmholtz CH3.2c;
//! docs/design/helmholtz-fmm-proposal.md §5.3, Batched, and §6.5, the split planes): Dense's
//! matrices in split planes, for a column kernel that takes square matrices.
//!
//! # Layout
//!
//! The M2L of offset d on level l, of degree p = p_l and n = (p + 1)² coefficients, is the
//! complex n × n matrix A = A_r + i A_i of [`DenseM2l`]. [`BatchedM2l`] stores it as two
//! real n × n matrices, A_r then A_i, each column-major: column j of A_r is rows 0..n of
//! Dense's column j, column j of A_i its rows n..2n, bit for bit. The 316 pairs of a level
//! lie one after the other in offset order, Dense's bytes: 316 · 2n² values a level.
//!
//! For Yukawa (k̂₀ = iκ̂₀, Helmholtz CH2.1d1) Dense's matrix is one real n × n matrix A per
//! offset, column-major (`DenseM2l`'s one local plane, Helmholtz CH2.1a), and it is stored as it
//! lies: 316 · n² values a level, [`BatchedM2l::local_planes`] 1, read by
//! [`BatchedM2l::matrix`] ([`BatchedM2l::planes`] needs two local planes).
//!
//! # Build and levels
//!
//! [`BatchedM2l::build`] builds Dense's matrices of each chosen level (`dense::matrices`,
//! Rotation's M2L of the unit multipoles in f64, rounded to T) and re-lays them offset by
//! offset. [`BatchedM2l::build_in`] (Helmholtz CH2.2b3a) takes each chosen level's tables from a
//! [`TableStore`] where it holds them, keyed by (k̂_l, p_l) apart from Dense's, as
//! [`DenseM2l::build_in`] does: [`BatchedM2l::build_on`]'s tables bit for bit, held by [`Arc`](std::sync::Arc);
//! [`BatchedM2l::build_report`] is the build per level. [`BatchedM2l::select`] and
//! [`BatchedM2l::level_bytes`] are Dense's: the levels
//! within a byte budget from the finest up, a function of the degrees and the budget only
//! (proposal §2, constraint 9). [`BatchedM2l::select_within`] (Helmholtz CH3.2d) chooses
//! the same way among the levels of degree at most a crossover only, for the per-level rule
//! of `tetraleaf-exec`'s Helmholtz operator.
//!
//! # Application
//!
//! The tables are applied by the batched M2L of `tetraleaf-exec` (its Helmholtz operator's
//! module docs, "M2L"), which gives each column the chain of `MatrixSet::apply` with one
//! square matrix at a time: two products per pair for a real multipole (A_r into the local's
//! real plane, A_i into its imaginary one, bit for bit Dense's chain), four for a complex
//! one (Dense's to rounding: the real plane's products of a column come before the
//! imaginary plane's, where Dense's chain alternates them per k), and one for Yukawa (A into
//! its one real plane, bit for bit Dense's chain).

use std::time::{Duration, Instant};

use tetraleaf_math::{Complex, Layout, RealScalar};

use super::HelmholtzTables;
use super::dense::{DenseM2l, level_parts, matrices_on};
use super::shared::{SharedValues, checked_planes};
use super::store::{MatrixFamily, TableBuild, TableStore};
use crate::geometry::M2L_OFFSET_COUNT;
use crate::parts::{Parts, Serial};

/// The batched M2L's tables of the chosen levels of an octree (the
/// [module documentation](self)).
#[derive(Clone, Debug)]
pub struct BatchedM2l<T: RealScalar> {
    /// Per level its degree and, if chosen, its 316 matrices (pairs of planes, or Yukawa's one).
    levels: Vec<(usize, Option<SharedValues<T>>)>,
    /// The planes of a local: 2, or 1 for Yukawa (Helmholtz CH2.1d1).
    local_planes: usize,
    /// Per level the build's share (Helmholtz CH2.2b3a).
    report: TableBuild,
}

impl<T: RealScalar> BatchedM2l<T> {
    /// The bytes of one level's tables at degree p, Dense's: 316 · 2 (p + 1)⁴ values of T.
    pub fn level_bytes(p: usize) -> usize {
        DenseM2l::<T>::level_bytes(p)
    }

    /// The bytes of one level's tables at degree p into locals of `local_planes` planes (2, or
    /// 1 for Yukawa; Helmholtz CH2.1d1): Dense's, [`DenseM2l::level_bytes_for`].
    pub fn level_bytes_for(p: usize, local_planes: usize) -> usize {
        DenseM2l::<T>::level_bytes_for(p, local_planes)
    }

    /// The levels whose tables fit in `budget` bytes, from the finest level up; never levels
    /// 0 and 1 ([`DenseM2l::select`]).
    pub fn select(degrees: &[usize], budget: usize) -> Vec<bool> {
        DenseM2l::<T>::select(degrees, budget)
    }

    /// As [`select`](Self::select) among the levels of degree p_l ≤ `max_degree` only: from
    /// the finest level up, each such level whose tables fit what is left of `budget`
    /// bytes; never levels 0 and 1, never a level of a larger degree. With `max_degree` at
    /// least every p_l it is [`select`](Self::select).
    pub fn select_within(degrees: &[usize], budget: usize, max_degree: usize) -> Vec<bool> {
        Self::select_within_for(degrees, budget, max_degree, 2)
    }

    /// As [`select_within`](Self::select_within), each level weighed by
    /// [`level_bytes_for`](Self::level_bytes_for) with `local_planes` (2, or 1 for Yukawa;
    /// Helmholtz CH2.1d1); with 2 it is `select_within`.
    pub fn select_within_for(
        degrees: &[usize],
        budget: usize,
        max_degree: usize,
        local_planes: usize,
    ) -> Vec<bool> {
        let mut chosen = vec![false; degrees.len()];
        let mut left = budget;
        for (l, &p) in degrees.iter().enumerate().skip(2).rev() {
            let bytes = Self::level_bytes_for(p, local_planes);
            if p <= max_degree && bytes <= left {
                left -= bytes;
                chosen[l] = true;
            }
        }
        chosen
    }

    /// Builds the tables of the levels with `levels[l]` set, for the root's k̂₀ = k r₀ and
    /// the degrees p_l (module documentation, "Build and levels"); with no level set, builds
    /// nothing.
    ///
    /// # Panics
    ///
    /// If `levels` and `degrees` differ in length, level 0 or 1 is chosen, or as
    /// [`HelmholtzTables::build`] panics.
    pub fn build(k_root: Complex<f64>, degrees: &[usize], levels: &[bool]) -> Self {
        Self::build_on(k_root, degrees, levels, &Serial)
    }

    /// As [`build`](Self::build), its parts computed by `parts` (Dense's, `DenseM2l::build_on`):
    /// the same tables bit for bit (Helmholtz CH4.0h).
    ///
    /// # Panics
    ///
    /// As [`build`](Self::build).
    pub fn build_on(
        k_root: Complex<f64>,
        degrees: &[usize],
        levels: &[bool],
        parts: &impl Parts,
    ) -> Self {
        Self::build_with(k_root, degrees, levels, parts, None)
    }

    /// As [`build_on`](Self::build_on), each chosen level's tables taken from `store` where it
    /// holds them and put into it where built (Helmholtz CH2.2b3a; module documentation, "Build
    /// and levels"): `build_on`'s tables bit for bit, held by [`Arc`](std::sync::Arc) with the store. One call is
    /// one build of the store's least-recently-used order.
    /// An open store build ([`TableStore::begin_build`](crate::helmholtz::store::TableStore::begin_build))
    /// makes it part of that build instead (Helmholtz CH2.2c).
    ///
    /// # Panics
    ///
    /// As [`build`](Self::build).
    pub fn build_in(
        k_root: Complex<f64>,
        degrees: &[usize],
        levels: &[bool],
        parts: &impl Parts,
        store: &TableStore<T>,
    ) -> Self {
        Self::build_with(k_root, degrees, levels, parts, Some(store))
    }

    /// `build_on` with or without a store.
    fn build_with(
        k_root: Complex<f64>,
        degrees: &[usize],
        levels: &[bool],
        parts: &impl Parts,
        store: Option<&TableStore<T>>,
    ) -> Self {
        assert_eq!(
            levels.len(),
            degrees.len(),
            "one choice per level: {} choices, {} degrees",
            levels.len(),
            degrees.len()
        );
        assert!(
            levels.iter().take(2).all(|&on| !on),
            "no batched M2L on levels 0 and 1: they have no V list"
        );
        // As `HelmholtzTables`: Re k = 0 is Yukawa's real path, one local plane.
        let local_planes = if k_root.re == 0.0 { 1 } else { 2 };
        let (planes, report) = level_parts(
            MatrixFamily::Batched,
            k_root,
            degrees,
            levels,
            parts,
            store.map(|store| (store, store.begin())),
            split,
        );
        Self {
            levels: degrees
                .iter()
                .copied()
                .zip(planes.into_iter().map(|m| m.map(SharedValues::owned)))
                .collect(),
            local_planes,
            report,
        }
    }

    /// The tables of the levels with `values[l]` set, from values a caller holds (Helmholtz
    /// CH8.0b), as [`DenseM2l::from_shared`]: each level's values in the layout of
    /// [`level_values`](Self::level_values), Dense's length
    /// ([`DenseM2l::level_len_for`]). Builds nothing.
    ///
    /// # Panics
    ///
    /// As [`DenseM2l::from_shared`].
    pub fn from_shared(
        k_root: Complex<f64>,
        degrees: &[usize],
        values: Vec<Option<SharedValues<T>>>,
        report: TableBuild,
    ) -> Self {
        let local_planes = checked_planes(
            "batched",
            k_root,
            degrees,
            &values,
            DenseM2l::<T>::level_len_for,
        );
        Self {
            levels: degrees.iter().copied().zip(values).collect(),
            local_planes,
            report,
        }
    }

    /// The values of `level`'s 316 offsets, one after the other in offset order (each as
    /// [`matrix`](Self::matrix) gives it), or `None` if it has no batched tables (Helmholtz CH8.0b).
    pub fn level_values(&self, level: usize) -> Option<&[T]> {
        self.levels[level].1.as_deref()
    }

    /// The bytes of the tables that this process allocated, as [`DenseM2l::bytes_on_rank`].
    pub fn bytes_on_rank(&self) -> usize {
        self.levels
            .iter()
            .filter_map(|(_, m)| m.as_ref())
            .map(SharedValues::bytes_on_rank)
            .sum()
    }

    /// The build per level (Helmholtz CH2.2b3a), as [`DenseM2l::build_report`]'s.
    pub fn build_report(&self) -> &TableBuild {
        &self.report
    }

    /// The number of levels.
    pub fn nlevels(&self) -> usize {
        self.levels.len()
    }

    /// The degree p_l of `level`.
    pub fn degree(&self, level: usize) -> usize {
        self.levels[level].0
    }

    /// The planes of a local: 1 for Yukawa (a real n × n matrix per offset), else 2 (module
    /// documentation, "Layout").
    pub fn local_planes(&self) -> usize {
        self.local_planes
    }

    /// Whether `level` has batched tables.
    pub fn is_batched(&self, level: usize) -> bool {
        self.levels[level].1.is_some()
    }

    /// The bytes of every level's tables.
    pub fn bytes(&self) -> usize {
        self.levels
            .iter()
            .filter_map(|(_, m)| m.as_ref())
            .map(|m| m.len() * size_of::<T>())
            .sum()
    }

    /// The planes (A_r, A_i) of offset index `d` on `level`, each n × n column-major
    /// (module documentation, "Layout").
    ///
    /// # Panics
    ///
    /// If the tables have one local plane (Yukawa: [`matrix`](Self::matrix)), `level` has no
    /// batched tables or d ≥ 316.
    pub fn planes(&self, level: usize, d: usize) -> (&[T], &[T]) {
        assert_eq!(
            self.local_planes, 2,
            "split planes need two local planes; Yukawa's one-plane matrix is `matrix`"
        );
        let matrix = self.matrix(level, d);
        matrix.split_at(matrix.len() / 2)
    }

    /// The values of offset index `d` on `level`: A_r then A_i, each n × n column-major, or
    /// Yukawa's one n × n matrix A (module documentation, "Layout").
    ///
    /// # Panics
    ///
    /// If `level` has no batched tables or d ≥ 316.
    pub fn matrix(&self, level: usize, d: usize) -> &[T] {
        assert!(d < M2L_OFFSET_COUNT, "offset index {d}");
        let (p, matrices) = &self.levels[level];
        let matrices = matrices
            .as_deref()
            .unwrap_or_else(|| panic!("no batched M2L on level {level}"));
        let size = self.local_planes * Layout::new(*p).len().pow(2);
        &matrices[d * size..(d + 1) * size]
    }
}

/// Dense's 316 matrices of `level`, each re-laid from [A_r; A_i] (2n × n) to A_r then A_i
/// (n × n each), column-major, or Yukawa's n × n as they lie; and the thread-seconds of the
/// matrices' parts and the re-layout.
fn split<T: RealScalar>(
    tables: &HelmholtzTables<f64>,
    level: usize,
    parts: &impl Parts,
) -> (Vec<T>, Duration) {
    let n = Layout::new(tables.degree(level)).len();
    let all: Vec<usize> = (0..M2L_OFFSET_COUNT).collect();
    let (mut values, seconds): (Vec<T>, _) = matrices_on(tables, level, &all, parts);
    if tables.local_planes() == 1 {
        return (values, seconds);
    }
    let clock = Instant::now();
    let mut column = vec![T::zero(); 2 * n * n];
    for matrix in values.chunks_exact_mut(2 * n * n) {
        column.copy_from_slice(matrix);
        let (a_r, a_i) = matrix.split_at_mut(n * n);
        for (j, dense) in column.chunks_exact(2 * n).enumerate() {
            a_r[j * n..(j + 1) * n].copy_from_slice(&dense[..n]);
            a_i[j * n..(j + 1) * n].copy_from_slice(&dense[n..]);
        }
    }
    (values, seconds + clock.elapsed())
}
