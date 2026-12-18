//! The matrix M2L levels on the device (Helmholtz CH7.1c; the parent module's "The matrix levels on
//! the device"): the tables of a Batched or Dense level in the groups of Laplace's grouped GEMM, and
//! the level's V view over the split planes as columns of n values.
//!
//! A level of degree p has n = (p + 1)² coefficients per plane. The multipoles of the level hold, per
//! box s and vector v, P planes (1 or 2) of n values, and the window's locals per box t and vector v
//! two planes (Yukawa one); each plane is one column of n values of the level's buffer: the
//! multipole column (s m + v) P + j and the local column ((t − w) m + v) L + i, w the window's
//! first box. The GEMM adds A_g times the source column into the row's column for each entry (source
//! column, group g) of a row, in row order, each product an `fma` chain from zero. Per V offset d the
//! groups are ([`Form`]):
//!
//! | Form | Groups of offset d | The real row (i = 0) | The imaginary row (i = 1) |
//! | --- | --- | --- | --- |
//! | [`Form::Complex`] (P = 2) | A_i, A_r, −A_i at 3d, 3d + 1, 3d + 2 | (M_r, 3d + 1), (M_i, 3d + 2) | (M_r, 3d), (M_i, 3d + 1) |
//! | [`Form::Real`] (P = 1) | A_r, A_i at 2d, 2d + 1 | (M, 2d) | (M, 2d + 1) |
//! | [`Form::Yukawa`] (P = L = 1) | A at d | (M, d) | – |
//!
//! So per offset each local plane takes the host's products in the host's order (Batched's level
//! call: L_r += A_r M_r, L_r −= A_i M_i, L_i += A_i M_r, L_i += A_r M_i), the offsets in row order,
//! and each row's groups ascend strictly (a V row's offsets do), as the grouped view requires.

use std::ops::Range;

use tetraleaf_kernels::Precision;
use tetraleaf_kernels::translate::{
    Accumulate, GemmPolicy, GroupedPlan, Operands, PlanSettings, Tables, TranslationScratch,
    default_scratch_bytes, grouped,
};
use tetraleaf_kernels::view::GroupedView;
use tetraleaf_plan::operator::FmmSizes;
use tetraleaf_tables::geometry::M2L_OFFSET_COUNT;

use super::{ATTACHED, GroupedHost, HelmholtzDevice, HelmholtzDriver, Stores, Translations};
use crate::fmm::{FmmError, OperatorKind, Placement};
use crate::helmholtz::operator::MatrixTables;
use crate::tune::{static_gather, static_layout};

/// The largest order n of the grouped GEMM (`tetraleaf_kernels::translate`: 1 to 441, p ≤ 20): a
/// matrix level of a larger order runs its M2L on the host.
pub(super) const MAX_ORDER: usize = 441;

/// Whether the grouped GEMM takes a matrix level of degree `p`.
pub(super) fn within_order(p: usize) -> bool {
    (p + 1) * (p + 1) <= MAX_ORDER
}

/// The form of a matrix level's products (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Form {
    /// Two multipole planes into two local planes: A_i, A_r, −A_i per offset.
    Complex,
    /// One multipole plane into two local planes: A_r, A_i per offset.
    Real,
    /// One real plane in and out per column (Yukawa): A per offset.
    Yukawa,
}

impl Form {
    /// The form of `planes` multipole planes into `local_planes` local planes.
    ///
    /// # Panics
    ///
    /// For another combination.
    pub(super) fn of(planes: usize, local_planes: usize) -> Self {
        match (planes, local_planes) {
            (2, 2) => Self::Complex,
            (1, 2) => Self::Real,
            (1, 1) => Self::Yukawa,
            _ => panic!("{planes} multipole planes into {local_planes} local planes"),
        }
    }

    /// The multipole planes P.
    pub(super) fn planes(self) -> usize {
        match self {
            Self::Complex => 2,
            Self::Real | Self::Yukawa => 1,
        }
    }

    /// The local planes L.
    pub(super) fn local_planes(self) -> usize {
        match self {
            Self::Complex | Self::Real => 2,
            Self::Yukawa => 1,
        }
    }

    /// The groups (tables) per offset.
    pub(super) fn groups_per_offset(self) -> usize {
        match self {
            Self::Complex => 3,
            Self::Real => 2,
            Self::Yukawa => 1,
        }
    }

    /// The entries (multipole plane j, group within the offset) of local plane `i`, in order.
    fn entries(self, i: usize) -> &'static [(usize, usize)] {
        match (self, i) {
            (Self::Complex, 0) => &[(0, 1), (1, 2)],
            (Self::Complex, _) => &[(0, 0), (1, 1)],
            (Self::Real, 0) => &[(0, 0)],
            (Self::Real, _) => &[(0, 1)],
            (Self::Yukawa, _) => &[(0, 0)],
        }
    }
}

/// The real planes (A_r, A_i) of offset `d` on `level`, each n × n column-major, from Batched's
/// split planes or Dense's [A_r; A_i].
fn planes_of(
    tables: MatrixTables<'_, f64>,
    level: usize,
    d: usize,
    n: usize,
) -> (Vec<f64>, Vec<f64>) {
    match tables {
        MatrixTables::Batched(batched) => {
            let (a_r, a_i) = batched.planes(level, d);
            (a_r.to_vec(), a_i.to_vec())
        }
        MatrixTables::Dense(dense) => {
            let matrix = dense.matrix(level, d);
            let (mut a_r, mut a_i) = (Vec::with_capacity(n * n), Vec::with_capacity(n * n));
            for column in matrix.chunks_exact(2 * n) {
                a_r.extend_from_slice(&column[..n]);
                a_i.extend_from_slice(&column[n..]);
            }
            (a_r, a_i)
        }
    }
}

/// The one real n × n matrix of offset `d` on a Yukawa `level` (Batched's and Dense's alike).
fn matrix_of(tables: MatrixTables<'_, f64>, level: usize, d: usize) -> &[f64] {
    match tables {
        MatrixTables::Batched(batched) => batched.matrix(level, d),
        MatrixTables::Dense(dense) => dense.matrix(level, d),
    }
}

/// The tables of `level` in the groups of `form` (module documentation): group g at g n², the
/// 316 offsets' groups one after the other.
pub(super) fn tables(
    tables: MatrixTables<'_, f64>,
    level: usize,
    n: usize,
    form: Form,
) -> Vec<f64> {
    let mut values = Vec::with_capacity(M2L_OFFSET_COUNT * form.groups_per_offset() * n * n);
    for d in 0..M2L_OFFSET_COUNT {
        match form {
            Form::Yukawa => values.extend_from_slice(matrix_of(tables, level, d)),
            Form::Real => {
                let (a_r, a_i) = planes_of(tables, level, d, n);
                values.extend(a_r);
                values.extend(a_i);
            }
            Form::Complex => {
                let (a_r, a_i) = planes_of(tables, level, d, n);
                values.extend_from_slice(&a_i);
                values.extend(a_r);
                values.extend(a_i.iter().map(|&a| -a));
            }
        }
    }
    values
}

/// The view of `v`'s pairs (the level's V view, its rows the window's boxes, its sources the level's
/// boxes from 0, its groups the offsets) over the planes' columns of `form` with `vectors` vectors
/// (module documentation): rows the window's local columns, sources the multipole columns, groups
/// per offset as the form's; the batches by group, each a group's entries in row order.
pub(super) fn view(v: &GroupedHost, form: Form, vectors: usize) -> GroupedHost {
    let (planes, local_planes) = (form.planes(), form.local_planes());
    let per = form.groups_per_offset();
    let ngroups = M2L_OFFSET_COUNT * per;
    let nrows = (v.row_offsets.len() - 1) * vectors * local_planes;
    let index = |x: usize| u32::try_from(x).expect("a column or entry fits in u32");
    let mut row_offsets = Vec::with_capacity(nrows + 1);
    let (mut sources, mut groups) = (Vec::new(), Vec::new());
    let mut batches: Vec<Vec<(u32, u32)>> = vec![Vec::new(); ngroups];
    row_offsets.push(0);
    for (t, row) in v.row_offsets.windows(2).enumerate() {
        let entries: Range<usize> = row[0] as usize..row[1] as usize;
        for c in 0..vectors {
            for i in 0..local_planes {
                let target = index((t * vectors + c) * local_planes + i);
                for e in entries.clone() {
                    let (s, d) = (v.sources[e] as usize, v.groups[e] as usize);
                    for &(j, g) in form.entries(i) {
                        let source = index((s * vectors + c) * planes + j);
                        let group = d * per + g;
                        sources.push(source);
                        groups.push(index(group));
                        batches[group].push((target, source));
                    }
                }
                row_offsets.push(index(sources.len()));
            }
        }
    }
    let mut batch_offsets = Vec::with_capacity(ngroups + 1);
    let (mut batch_targets, mut batch_sources) = (Vec::new(), Vec::new());
    batch_offsets.push(0);
    for batch in batches {
        for (t, s) in batch {
            batch_targets.push(t);
            batch_sources.push(s);
        }
        batch_offsets.push(index(batch_targets.len()));
    }
    GroupedHost {
        row_offsets,
        sources,
        groups,
        batch_offsets,
        batch_targets,
        batch_sources,
    }
}

/// One matrix level's M2L on the device (Helmholtz CH7.1c; module documentation, "The matrix
/// levels on the device"): Laplace's grouped GEMM over the level's planes as columns of n values.
pub(super) struct MatrixCall {
    pub(super) tables: Tables<f64>,
    pub(super) view: GroupedView,
    pub(super) plan: GroupedPlan,
    /// The order n = (p + 1)² of the tables and the planes' columns.
    pub(super) n: usize,
}

impl HelmholtzDevice {
    /// One matrix level's M2L on the device, or `None` where it runs on the host (module
    /// documentation, "The matrix levels on the device"): M2L on the host, a level whose M2L is
    /// not Batched's or Dense's (`HelmholtzOperator::matrix_device_level`), one of an order above
    /// the grouped GEMM's ([`matrix::within_order`]) or without a V pair. `v` is the level's V
    /// view re-based to its local window; the sources address `nboxes` boxes from box 0. The
    /// tables in the groups of the level's form, the view over its planes' columns and its plan
    /// under Laplace's static rule for f64 (`tune::static_layout`, `static_gather`, the
    /// hand-written GEMM, `default_scratch_bytes`).
    pub(super) fn matrix_call(
        &mut self,
        level: usize,
        v: &GroupedHost,
        nboxes: usize,
    ) -> Result<Option<MatrixCall>, FmmError> {
        if self.placement(OperatorKind::M2l) != Placement::Device || v.is_empty() {
            return Ok(None);
        }
        let Some(tables) = self.host.matrix_device_level(level) else {
            return Ok(None);
        };
        let p = match tables {
            MatrixTables::Batched(batched) => batched.degree(level),
            MatrixTables::Dense(dense) => dense.degree(level),
        };
        if !within_order(p) {
            return Ok(None);
        }
        let n = (p + 1) * (p + 1);
        let (planes, vectors) = self.host.multipole_columns();
        let form = Form::of(planes, self.host.local_columns().0);
        assert_eq!(
            self.host.multipole_size(level),
            vectors * planes * n,
            "a matrix level's multipoles are of its tables' degree"
        );
        assert_eq!(
            self.host.local_size(level),
            vectors * form.local_planes() * n,
            "a matrix level's locals are of its tables' degree"
        );
        let values = self::tables(tables, level, n, form);
        let host_view = view(v, form, vectors);
        let arrays = host_view.arrays();
        let bound = nboxes * vectors * planes;
        let info = self.link.device.info().clone();
        let settings = PlanSettings {
            gather: static_gather(info.backend, Precision::F64, n),
            ..PlanSettings::new(
                n,
                static_layout(&info, Precision::F64, n),
                GemmPolicy::HandWritten,
                default_scratch_bytes(&info),
            )
        };
        let link = &mut self.link;
        let device_tables = link.build(|d| Tables::upload(d, &values, n, false))?;
        let view = link.build(|d| GroupedView::upload(d, &arrays, bound))?;
        // The hand-written GEMM probes nothing: an empty scratch for the plan's build.
        let mut probe = link.build(|d| TranslationScratch::new(d, 0))?;
        let plan = link.build(|d| {
            GroupedPlan::new(d, &arrays, bound, &settings, &device_tables, &mut probe)
        })?;
        Ok(Some(MatrixCall {
            tables: device_tables,
            view,
            plan,
            n,
        }))
    }

    /// The device's M2L on a matrix level (module documentation, "The matrix levels on the
    /// device") from `multipoles` (the level's, from box 0) into `locals` (the window's): both up,
    /// Laplace's grouped GEMM (three launches per chunk, two with the fused gather), the locals
    /// down. False, and nothing done, where the level's M2L runs on the host.
    pub(super) fn matrix_on_device(
        &mut self,
        level: usize,
        multipoles: &[f64],
        locals: &mut [f64],
    ) -> bool {
        let Stores {
            expansions,
            inputs,
            translations,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let Translations {
            matrix,
            matrix_scratch,
            ..
        } = translations;
        let Some(call) = matrix[level].as_ref() else {
            return false;
        };
        if call.plan.is_empty() {
            return true;
        }
        let scratch = matrix_scratch
            .as_mut()
            .expect("a chunk scratch with a matrix level");
        let before = self.link.device.counters().launches;
        let (nin, nout) = (multipoles.len(), locals.len());
        self.link
            .run(|d| d.write(inputs.slice_mut(..nin), multipoles));
        self.link
            .run(|d| d.write(expansions.slice_mut(..nout), locals));
        self.link.run(|d| {
            grouped(
                d,
                &call.plan,
                &call.view,
                Accumulate::Rows,
                &call.tables,
                Operands::Separate {
                    input: inputs.slice(..nin),
                    output: expansions.slice_mut(..nout),
                },
                scratch,
            )
        });
        self.link
            .run(|d| d.download(expansions.slice(..nout), locals));
        self.matrix_launches += self.link.device.counters().launches - before;
        true
    }
}

#[cfg(test)]
mod tests {
    use tetraleaf_kernels::view::row_to_batch;
    use tetraleaf_math::Complex;
    use tetraleaf_tables::helmholtz::batched::BatchedM2l;
    use tetraleaf_tables::helmholtz::dense::DenseM2l;
    use tetraleaf_tables::parts::Serial;

    use super::*;

    /// A V view of two window rows: row 0 the sources 4 (offset 7) and 1 (offset 200), row 1 empty,
    /// the batches by offset.
    fn two_rows() -> GroupedHost {
        let mut batch_offsets = vec![0u32; M2L_OFFSET_COUNT + 1];
        for (d, o) in batch_offsets.iter_mut().enumerate() {
            *o = u32::from(d > 7) + u32::from(d > 200);
        }
        GroupedHost {
            row_offsets: vec![0, 2, 2],
            sources: vec![4, 1],
            groups: vec![7, 200],
            batch_offsets,
            batch_targets: vec![0, 0],
            batch_sources: vec![4, 1],
        }
    }

    #[test]
    fn the_rows_take_the_hosts_products_in_order() {
        let v = two_rows();
        // Two vectors, two multipole planes: per row (t, c, i) the source columns and groups.
        let complex = view(&v, Form::Complex, 2);
        assert_eq!(complex.row_offsets, [0, 4, 8, 12, 16, 16, 16, 16, 16]);
        // Row (0, 0, real): M_r and M_i of box 4 vector 0 by A_r and −A_i at 7, then box 1's at 200.
        assert_eq!(complex.sources[..4], [16, 17, 4, 5]);
        assert_eq!(complex.groups[..4], [22, 23, 601, 602]);
        // Row (0, 0, imaginary): A_i M_r then A_r M_i.
        assert_eq!(complex.sources[4..8], [16, 17, 4, 5]);
        assert_eq!(complex.groups[4..8], [21, 22, 600, 601]);
        // Row (0, 1, real): vector 1's columns.
        assert_eq!(complex.sources[8..12], [18, 19, 6, 7]);
        let real = view(&v, Form::Real, 1);
        assert_eq!(real.row_offsets, [0, 2, 4, 4, 4]);
        assert_eq!(real.sources, [4, 1, 4, 1]);
        assert_eq!(real.groups, [14, 400, 15, 401]);
        let yukawa = view(&v, Form::Yukawa, 3);
        assert_eq!(yukawa.row_offsets, [0, 2, 4, 6, 6, 6, 6]);
        assert_eq!(yukawa.sources, [12, 3, 13, 4, 14, 5]);
        assert_eq!(yukawa.groups, [7, 200, 7, 200, 7, 200]);
        // Each is a valid grouped view (rows ascending in group, the batches its entries).
        for (form, host, vectors) in [
            (Form::Complex, &complex, 2),
            (Form::Real, &real, 1),
            (Form::Yukawa, &yukawa, 3),
        ] {
            let bound = 5 * vectors * form.planes();
            let map = row_to_batch(&host.arrays(), bound);
            assert_eq!(map.len(), host.sources.len(), "{form:?}");
        }
    }

    #[test]
    fn the_groups_are_the_hosts_planes() {
        let (degrees, levels) = ([2, 2, 3], [false, false, true]);
        let n = 16;
        let k = Complex::new(4.0, 0.5);
        let batched = BatchedM2l::<f64>::build(k, &degrees, &levels, &Serial, None);
        let dense = DenseM2l::<f64>::build(k, &degrees, &levels, &Serial, None);
        let complex = tables(MatrixTables::Batched(&batched), 2, n, Form::Complex);
        // Dense's split planes are Batched's, bit for bit.
        assert_eq!(
            tables(MatrixTables::Dense(&dense), 2, n, Form::Complex),
            complex
        );
        let real = tables(MatrixTables::Dense(&dense), 2, n, Form::Real);
        assert_eq!(
            real,
            tables(MatrixTables::Batched(&batched), 2, n, Form::Real)
        );
        let nn = n * n;
        assert_eq!(complex.len(), 3 * M2L_OFFSET_COUNT * nn);
        for d in [0, 7, 315] {
            let (a_r, a_i) = batched.planes(2, d);
            let group = |g: usize| &complex[g * nn..(g + 1) * nn];
            assert_eq!(group(3 * d), a_i);
            assert_eq!(group(3 * d + 1), a_r);
            let negated: Vec<f64> = a_i.iter().map(|&a| -a).collect();
            assert_eq!(group(3 * d + 2), negated);
            assert_eq!(&real[2 * d * nn..(2 * d + 1) * nn], a_r);
            assert_eq!(&real[(2 * d + 1) * nn..(2 * d + 2) * nn], a_i);
        }
        // Yukawa's one matrix per offset, as both lay it.
        let kappa = Complex::new(0.0, 3.0);
        let batched = BatchedM2l::<f64>::build(kappa, &degrees, &levels, &Serial, None);
        let dense = DenseM2l::<f64>::build(kappa, &degrees, &levels, &Serial, None);
        let yukawa = tables(MatrixTables::Batched(&batched), 2, n, Form::Yukawa);
        assert_eq!(
            tables(MatrixTables::Dense(&dense), 2, n, Form::Yukawa),
            yukawa
        );
        assert_eq!(&yukawa[7 * nn..8 * nn], batched.matrix(2, 7));
        assert_eq!(Form::of(2, 2), Form::Complex);
        assert_eq!(Form::of(1, 2), Form::Real);
        assert_eq!(Form::of(1, 1), Form::Yukawa);
        assert!(within_order(20) && !within_order(21));
    }
}
