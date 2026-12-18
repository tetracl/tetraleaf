//! The device RCR translations of the Helmholtz family (Helmholtz CH7.1a,
//! `tetraleaf_kernels::helmholtz_rcr`; docs/helmholtz/tasks/CH7.1a.md), in f64, against
//! `tetraleaf_tables::helmholtz::HelmholtzTables`' M2M, L2L and M2L applied entry by entry in
//! each row's order:
//!
//! - **The contract** (stated in the plan before the runs): every output value i within
//!   C (p + 1) u A_i, C = 10, u = 2⁻⁵³, p = max(p_in, p_out), A the application's steps on
//!   absolute values (`magnitude`) summed over the row's entries plus |the initial output|. The
//!   cases: real k (kD = 20: real M2M and L2L, one and two planes), complex k (kD = 20 + 2i),
//!   Yukawa (κD = 1 and 30), low frequency (kD = 0.1); M2M and L2L into levels 2–4 of a full
//!   and an adaptive tree with p_in ≠ p_out, and a level whose M2L degree is raised above its
//!   translations', and M2M and L2L at q = 16 and 31 (on CUDA 48 and 84) with the child two
//!   degrees below the parent; M2L over the 316 offsets at q = 3, 8, 16 and 31 (on CUDA also
//!   48 and 84), stored and per-call blocks, one and two multipole planes; one and three
//!   vectors. The worst ratio per case is printed (the record's table).
//! - **The range**: M2M and L2L at the translations' limit of f64's range at k̂₂ = 10⁻⁸
//!   (`range::translation_limit`), and M2L on level 2 at the largest degree the device takes
//!   below the M2L tables' limit (`range::m2l_limit`), real k, complex k, Yukawa.
//! - **Identities**, bit for bit (on the AArch64 CPU runtime within `SPLIT_ULPS`, cubecl #1833,
//!   until Helmholtz CHA.19 removed it):
//!   two launches; a view split into two launches by rows; vector v of three against the
//!   one-vector launch; other units per cube (7, or the device's most); on complex k, real k
//!   (one and two planes) and Yukawa.
//! - **Refusals and panics**: a degree above every capacity, a degree above the device's
//!   shared memory, mismatched lengths, a selector past the tables, an input past its start, no
//!   vector, a stride below the step's degree, more groups in the view than in the tables.
//!
//! Values are uniform in [−1, 1]; the tables are built in the test from k̂₀ = k r₀ = kD/2.

use tetraleaf_kernels::helmholtz_rcr::{
    CAPACITIES, HelmholtzRcrArrays, HelmholtzRcrInputs, HelmholtzRcrKind, HelmholtzRcrPlan,
    HelmholtzRcrTables, RcrLayout, RcrSelector, coaxial_len, compact_blocks_len, helmholtz_rcr,
    rcr_max_degree,
};
use tetraleaf_kernels::view::{GroupedArrays, GroupedView};
use tetraleaf_kernels::{BackendKind, Device, KernelError};
use tetraleaf_math::orthonormal::rotation::{Scratch, compact_offset, y_blocks};
use tetraleaf_math::{Complex, Layout};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, OCTANT_COUNT};
use tetraleaf_tables::helmholtz::TableChoice;
use tetraleaf_tables::helmholtz::device::{RcrStep, ShiftGeometry};
use tetraleaf_tables::helmholtz::range::{m2l_limit, translation_limit};
use tetraleaf_tables::helmholtz::{DEFAULT_BLOCK_BUDGET, HelmholtzScratch, HelmholtzTables};
use tetraleaf_tables::parts::Serial;

use crate::common::{Draws, SplitMix64, assert_same, tests_on};

/// The contract's constant (the plan).
const C: f64 = 10.0;

/// u = 2⁻⁵³.
const U: f64 = 1.0 / 9_007_199_254_740_992.0;

// --- The operator of a level call -----------------------------------------------------------

/// Which translation a level call runs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Op {
    /// M2M into the level (the parents'), from its children on level + 1.
    M2m,
    /// L2L into the level (the children's), from the parents on level − 1.
    L2l,
    /// M2L on the level.
    M2l,
}

/// A level call's tables as host arrays, and the degrees and planes of its expansions.
struct Call {
    op: Op,
    level: usize,
    p_in: usize,
    p_out: usize,
    q_in: usize,
    q_out: usize,
    re: Vec<f64>,
    im: Vec<f64>,
    blocks: Vec<f64>,
    block_len: usize,
    selectors: Vec<RcrSelector<f64>>,
    geometry: Vec<ShiftGeometry<f64>>,
}

impl Call {
    /// The arrays of `op` on `level` of `tables` (the M2L's per-call blocks formed by
    /// `y_blocks`, as the application forms them).
    fn new(tables: &HelmholtzTables<f64>, op: Op, level: usize) -> Self {
        let (geometry, steps, sets, q_in, q_out): (Vec<_>, Vec<RcrStep>, Vec<Vec<f64>>, _, _) =
            match op {
                Op::M2m => (
                    (0..OCTANT_COUNT)
                        .map(|o| tables.octant_geometry(o, false))
                        .collect(),
                    vec![RcrStep::M2m(level)],
                    (0..2)
                        .map(|key| tables.pair_blocks(level, key).to_vec())
                        .collect(),
                    tables.m2l_degree(level + 1),
                    tables.m2l_degree(level),
                ),
                Op::L2l => (
                    (0..OCTANT_COUNT)
                        .map(|o| tables.octant_geometry(o, true))
                        .collect(),
                    vec![RcrStep::L2l(level)],
                    (0..2)
                        .map(|key| tables.pair_blocks(level - 1, key).to_vec())
                        .collect(),
                    tables.m2l_degree(level - 1),
                    tables.m2l_degree(level),
                ),
                Op::M2l => {
                    let q = tables.m2l_degree(level);
                    let mut scratch = Scratch::new(q);
                    let sets = (0..tables.m2l_polar_angles())
                        .map(|angle| match tables.m2l_blocks(level, angle) {
                            Some(blocks) => blocks.to_vec(),
                            None => {
                                let (c, s) = tables.m2l_angle(angle);
                                let mut out = vec![0.0; compact_offset(q + 1)];
                                y_blocks(q, c, s, &mut out, &mut scratch);
                                out
                            }
                        })
                        .collect();
                    (
                        (0..M2L_OFFSET_COUNT)
                            .map(|d| tables.m2l_geometry(d))
                            .collect(),
                        (0..tables.m2l_distances())
                            .map(|distance| RcrStep::M2l(level, distance))
                            .collect(),
                        sets,
                        q,
                        q,
                    )
                }
            };
        let (mut re, mut im) = (Vec::new(), Vec::new());
        let (mut p_in, mut p_out) = (0, 0);
        for step in steps {
            let arrays = tables.coaxial(step);
            (p_in, p_out) = (arrays.p_in, arrays.p_out);
            re.extend_from_slice(arrays.re);
            im.extend_from_slice(arrays.im);
        }
        let block_len = sets[0].len();
        assert!(sets.iter().all(|s| s.len() == block_len));
        let selectors = geometry
            .iter()
            .map(|g| RcrSelector {
                step: g.step as u32,
                blocks: g.blocks as u32,
                cos_phi: g.cos_phi,
                sin_phi: g.sin_phi,
            })
            .collect();
        Self {
            op,
            level,
            p_in,
            p_out,
            q_in,
            q_out,
            re,
            im,
            blocks: sets.concat(),
            block_len,
            selectors,
            geometry,
        }
    }

    fn arrays(&self) -> HelmholtzRcrArrays<'_, f64> {
        HelmholtzRcrArrays {
            p_in: self.p_in,
            p_out: self.p_out,
            coaxial_re: &self.re,
            coaxial_im: &self.im,
            blocks: &self.blocks,
            block_len: self.block_len,
            selectors: &self.selectors,
        }
    }

    /// The kernel's path for `in_planes` input planes.
    fn kind(&self, in_planes: usize) -> HelmholtzRcrKind {
        if self.im.is_empty() {
            HelmholtzRcrKind::Real { planes: in_planes }
        } else {
            HelmholtzRcrKind::Complex { in_planes }
        }
    }

    /// The host's application of one entry (group g) to `vectors` expansions, added to `out`.
    #[allow(clippy::too_many_arguments)]
    fn host(
        &self,
        tables: &HelmholtzTables<f64>,
        g: usize,
        input: &[f64],
        kind: HelmholtzRcrKind,
        vectors: usize,
        out: &mut [f64],
        scratch: &mut HelmholtzScratch<f64>,
    ) {
        let planes = kind.in_planes();
        match self.op {
            Op::M2m => tables.m2m(self.level, g, input, out, planes, vectors, scratch),
            Op::L2l => tables.l2l(self.level, g, input, out, planes, vectors, scratch),
            Op::M2l => tables.m2l(self.level, g, input, planes, out, vectors, scratch),
        }
    }

    /// The magnitude chain of one entry (group g): the application's steps on absolute values,
    /// added to `out`.
    fn magnitude(
        &self,
        g: usize,
        input: &[f64],
        kind: HelmholtzRcrKind,
        vectors: usize,
        out: &mut [f64],
    ) {
        let geometry = self.geometry[g];
        let step = geometry.step * coaxial_len(self.p_in, self.p_out);
        let blocks =
            &self.blocks[geometry.blocks * self.block_len..(geometry.blocks + 1) * self.block_len];
        let (p_in, p_out) = (self.p_in, self.p_out);
        let (in_planes, out_planes) = (kind.in_planes(), kind.out_planes());
        let (len_in, len_out) = (Layout::new(p_in).len(), Layout::new(p_out).len());
        let (stride_in, stride_out) = (Layout::new(self.q_in).len(), Layout::new(self.q_out).len());
        let real = self.im.is_empty();
        let phases_in = phases(p_in, geometry);
        let phases_out = phases(p_out, geometry);
        let starts = starts(p_in, p_out);
        for v in 0..vectors {
            let x = &input[v * in_planes * stride_in..];
            let mut rotated = vec![vec![0.0; len_in]; in_planes];
            for (plane, r) in rotated.iter_mut().enumerate() {
                let mut z: Vec<f64> = x[plane * stride_in..plane * stride_in + len_in]
                    .iter()
                    .map(|a| a.abs())
                    .collect();
                rotate_abs(p_in, &phases_in, &mut z);
                apply_y_abs(p_in, blocks, true, &z, r);
            }
            let mut shifted = vec![vec![0.0; len_out]; out_planes];
            for n_out in 0..=p_out {
                for (m, &start) in starts.iter().enumerate().take(n_out.min(p_in) + 1) {
                    let width = p_in + 1 - m;
                    let row = step + start + (n_out - m) * width;
                    let slots: &[isize] = if m == 0 {
                        &[0]
                    } else {
                        &[m as isize, -(m as isize)]
                    };
                    for &slot in slots {
                        let i_out = index(n_out, slot);
                        for (j, n_in) in (m..=p_in).enumerate() {
                            let i_in = index(n_in, slot);
                            let re = self.re[row + j].abs();
                            if real {
                                for plane in 0..in_planes {
                                    shifted[plane][i_out] += re * rotated[plane][i_in];
                                }
                            } else {
                                let im = self.im[row + j].abs();
                                let (xr, xi) = (
                                    rotated[0][i_in],
                                    if in_planes == 2 {
                                        rotated[1][i_in]
                                    } else {
                                        0.0
                                    },
                                );
                                shifted[0][i_out] += re * xr + im * xi;
                                shifted[1][i_out] += re * xi + im * xr;
                            }
                        }
                    }
                }
            }
            for (plane, s) in shifted.iter().enumerate() {
                let mut y = vec![0.0; len_out];
                apply_y_abs(p_out, blocks, false, s, &mut y);
                rotate_abs(p_out, &phases_out, &mut y);
                let o = &mut out[v * out_planes * stride_out + plane * stride_out..];
                for (a, b) in o.iter_mut().zip(&y) {
                    *a += b;
                }
            }
        }
    }
}

/// idx(n, m) of §3.6.
fn index(n: usize, m: isize) -> usize {
    (n * n + n).wrapping_add_signed(m)
}

/// The start of each order's block of a coaxial step.
fn starts(p_in: usize, p_out: usize) -> Vec<usize> {
    let mut at = 0;
    (0..=p_in.min(p_out))
        .map(|m| {
            let s = at;
            at += (p_out + 1 - m) * (p_in + 1 - m);
            s
        })
        .collect()
}

/// |cos mφ| and |sin mφ| for m = 1..=p, by the application's recursion.
fn phases(p: usize, g: ShiftGeometry<f64>) -> Vec<(f64, f64)> {
    let mut phase = (1.0f64, 0.0f64);
    (1..=p)
        .map(|_| {
            phase = (
                phase.0 * g.cos_phi - phase.1 * g.sin_phi,
                phase.1 * g.cos_phi + phase.0 * g.sin_phi,
            );
            (phase.0.abs(), phase.1.abs())
        })
        .collect()
}

/// The z-rotation on absolute values: both slots of order m become |c| a + |s| b.
fn rotate_abs(p: usize, phases: &[(f64, f64)], x: &mut [f64]) {
    for m in 1..=p {
        let (c, s) = phases[m - 1];
        for n in m..=p {
            let (plus, minus) = (index(n, m as isize), index(n, -(m as isize)));
            let (a, b) = (x[plus], x[minus]);
            x[plus] = c * a + s * b;
            x[minus] = s * a + c * b;
        }
    }
}

/// The y-blocks on absolute values.
fn apply_y_abs(p: usize, blocks: &[f64], transpose: bool, x: &[f64], out: &mut [f64]) {
    for n in 0..=p {
        let block = &blocks[compact_offset(n)..compact_offset(n + 1)];
        let (cos, sin) = block.split_at((n + 1) * (n + 1));
        for a in 0..=n {
            out[index(n, a as isize)] = (0..=n)
                .map(|b| {
                    let e = if transpose {
                        cos[b * (n + 1) + a]
                    } else {
                        cos[a * (n + 1) + b]
                    };
                    e.abs() * x[index(n, b as isize)]
                })
                .sum();
        }
        for a in 1..=n {
            out[index(n, -(a as isize))] = (1..=n)
                .map(|b| {
                    let e = if transpose {
                        sin[(b - 1) * n + (a - 1)]
                    } else {
                        sin[(a - 1) * n + (b - 1)]
                    };
                    e.abs() * x[index(n, -(b as isize))]
                })
                .sum();
        }
    }
}

// --- Views ------------------------------------------------------------------------------------

/// A grouped view's rows: per row its (source, group) entries, groups ascending.
type Rows = Vec<Vec<(u32, u16)>>;

/// The host arrays of a grouped view: row offsets, sources, groups, batch offsets, batch
/// targets, batch sources.
type Grouped = (Vec<u32>, Vec<u32>, Vec<u16>, Vec<u32>, Vec<u32>, Vec<u32>);

/// The host arrays of a grouped view of `rows`, its batches by group.
fn grouped(rows: &Rows, ngroups: usize) -> Grouped {
    let mut row_offsets = vec![0u32];
    let (mut sources, mut groups) = (Vec::new(), Vec::new());
    for row in rows {
        for &(s, g) in row {
            sources.push(s);
            groups.push(g);
        }
        row_offsets.push(sources.len() as u32);
    }
    let mut batch_offsets = vec![0u32];
    let (mut batch_targets, mut batch_sources) = (Vec::new(), Vec::new());
    for g in 0..ngroups {
        for (t, row) in rows.iter().enumerate() {
            if let Some(&(s, _)) = row.iter().find(|e| e.1 as usize == g) {
                batch_targets.push(t as u32);
                batch_sources.push(s);
            }
        }
        batch_offsets.push(batch_targets.len() as u32);
    }
    (
        row_offsets,
        sources,
        groups,
        batch_offsets,
        batch_targets,
        batch_sources,
    )
}

/// The view and plan of `rows` on the device.
fn upload_view(
    device: &mut Device,
    rows: &Rows,
    ngroups: usize,
    bound: usize,
) -> Result<(GroupedView, HelmholtzRcrPlan), KernelError> {
    let (ro, s, g, bo, bt, bs) = grouped(rows, ngroups);
    let arrays = GroupedArrays {
        row_offsets: &ro,
        sources: &s,
        groups: &g,
        batch_offsets: &bo,
        batch_targets: &bt,
        batch_sources: &bs,
    };
    Ok((
        GroupedView::upload(device, &arrays, bound)?,
        HelmholtzRcrPlan::new(device, &arrays, bound)?,
    ))
}

/// The rows of a level call: M2M's parents with their children (box 8t + o, octant o), L2L's
/// children with their parent (box c / 8, octant c mod 8), M2L's targets with random offsets
/// (the first row all 316) at sources from `first`. Adaptive: some entries and rows dropped.
fn rows_of(
    op: Op,
    level: usize,
    adaptive: bool,
    rng: &mut SplitMix64,
    first: u32,
) -> (Rows, usize) {
    let boxes = 1usize << (3 * level);
    match op {
        Op::M2m => {
            let rows = (0..boxes)
                .map(|t| {
                    if adaptive && t % 5 == 3 {
                        return Vec::new();
                    }
                    (0..8)
                        .filter(|_| !adaptive || rng.below(3) > 0)
                        .map(|o| ((8 * t + o) as u32, o as u16))
                        .collect()
                })
                .collect();
            (rows, 8 * boxes)
        }
        Op::L2l => {
            let rows = (0..boxes)
                .map(|c| {
                    if adaptive && rng.below(4) == 0 {
                        Vec::new()
                    } else {
                        vec![((c / 8) as u32, (c % 8) as u16)]
                    }
                })
                .collect();
            (rows, boxes / 8)
        }
        Op::M2l => {
            let (targets, pool) = (24usize, 40u32);
            let mut rows: Rows = Vec::with_capacity(targets);
            for t in 0..targets {
                let mut row = Vec::new();
                for d in 0..M2L_OFFSET_COUNT {
                    let take = t == 0 || (!adaptive || t % 4 != 1) && rng.below(20) == 0;
                    if take {
                        row.push((first + rng.below(pool as usize) as u32, d as u16));
                    }
                }
                rows.push(row);
            }
            (rows, (first + pool) as usize)
        }
    }
}

fn values(rng: &mut SplitMix64, n: usize) -> Vec<f64> {
    (0..n)
        .map(|_| (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0)
        .collect()
}

// --- A case --------------------------------------------------------------------------------

/// One level call on the device: its output after one launch from `initial`.
#[allow(clippy::too_many_arguments)]
fn launch(
    device: &mut Device,
    layout: RcrLayout,
    call: &Call,
    rows: &Rows,
    bound: usize,
    first: usize,
    kind: HelmholtzRcrKind,
    vectors: usize,
    input: &[f64],
    initial: &[f64],
) -> Result<Vec<f64>, KernelError> {
    let tables = HelmholtzRcrTables::upload(device, &call.arrays())?;
    let (view, plan) = upload_view(device, rows, call.selectors.len(), bound)?;
    let input_buffer = device.upload(input)?;
    let mut out = device.upload(initial)?;
    let inputs = HelmholtzRcrInputs {
        plan: &plan,
        view: &view,
        tables: &tables,
        kind,
        vectors,
        input_degree: call.q_in,
        output_degree: call.q_out,
        first_input: first,
        input: input_buffer.as_slice(),
    };
    helmholtz_rcr(device, layout, &inputs, out.as_slice_mut())?;
    let mut host = vec![0.0; initial.len()];
    device.download(out.as_slice(), &mut host)?;
    Ok(host)
}

/// The host's output and the magnitude bound of a level call from `initial`.
#[allow(clippy::too_many_arguments)]
fn host_rows(
    tables: &HelmholtzTables<f64>,
    call: &Call,
    rows: &Rows,
    first: usize,
    kind: HelmholtzRcrKind,
    vectors: usize,
    input: &[f64],
    initial: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let in_box = vectors * kind.in_planes() * Layout::new(call.q_in).len();
    let out_box = vectors * kind.out_planes() * Layout::new(call.q_out).len();
    let mut scratch = tables.scratch();
    let mut out = initial.to_vec();
    let mut bound: Vec<f64> = initial.iter().map(|x| x.abs()).collect();
    for (t, row) in rows.iter().enumerate() {
        for &(s, g) in row {
            let x = &input[(s as usize - first) * in_box..(s as usize - first + 1) * in_box];
            call.host(
                tables,
                g as usize,
                x,
                kind,
                vectors,
                &mut out[t * out_box..(t + 1) * out_box],
                &mut scratch,
            );
            call.magnitude(
                g as usize,
                x,
                kind,
                vectors,
                &mut bound[t * out_box..(t + 1) * out_box],
            );
        }
    }
    (out, bound)
}

/// The worst |d − h| / ((p + 1) u A) of a call; asserts it within C.
fn check_contract(what: &str, p: usize, got: &[f64], host: &[f64], bound: &[f64]) -> f64 {
    let mut worst = 0.0f64;
    for (i, ((&d, &h), &a)) in got.iter().zip(host).zip(bound).enumerate() {
        assert!(
            d.is_finite() && h.is_finite(),
            "{what}: value {i} not finite: {d:e} against {h:e}"
        );
        let err = (d - h).abs();
        if err == 0.0 {
            continue;
        }
        let ratio = err / ((p + 1) as f64 * U * a);
        assert!(
            ratio <= C,
            "{what}: value {i} is {d:e}, the tables give {h:e} (|A| = {a:e}): {ratio:.3} of the contract's \
             (p + 1) u A, C = {C}"
        );
        worst = worst.max(ratio);
    }
    worst
}

/// The wavenumbers k̂₀ = kD/2 of the cases.
fn wavenumbers() -> Vec<(&'static str, Complex<f64>)> {
    vec![
        ("real k, kD = 20", Complex::new(10.0, 0.0)),
        ("complex k, kD = 20 + 2i", Complex::new(10.0, 1.0)),
        ("Yukawa, κD = 1", Complex::new(0.0, 0.5)),
        ("Yukawa, κD = 30", Complex::new(0.0, 15.0)),
        ("low frequency, kD = 0.1", Complex::new(0.05, 0.0)),
    ]
}

/// The multipole planes a kind takes: one for Yukawa, one or two for real k's real steps and
/// real k's M2L, two for complex k.
fn input_planes(tables: &HelmholtzTables<f64>) -> &'static [usize] {
    if tables.is_yukawa() {
        &[1]
    } else if tables.real_shifts() {
        &[1, 2]
    } else {
        &[2]
    }
}

/// Runs every case of `op` on `levels` of `tables` with `layout_of(p)`; returns the worst ratio.
#[allow(clippy::too_many_arguments)]
fn run_cases(
    device: &mut Device,
    name: &str,
    tables: &HelmholtzTables<f64>,
    op: Op,
    levels: &[usize],
    vectors_list: &[usize],
    adaptive_list: &[bool],
    seed: u64,
) -> Result<f64, KernelError> {
    let mut worst = 0.0f64;
    let mut rng = SplitMix64::new(seed);
    for &level in levels {
        let call = Call::new(tables, op, level);
        let p = call.p_in.max(call.p_out);
        let layout = RcrLayout::default_for(device.info(), p);
        for &planes in input_planes(tables) {
            let kind = call.kind(planes);
            for &vectors in vectors_list {
                for &adaptive in adaptive_list {
                    let first = if op == Op::M2l { 5 } else { 0 };
                    let (rows, bound) = rows_of(op, level, adaptive, &mut rng, first as u32);
                    let in_box = vectors * kind.in_planes() * Layout::new(call.q_in).len();
                    let out_box = vectors * kind.out_planes() * Layout::new(call.q_out).len();
                    let input = values(&mut rng, (bound - first) * in_box);
                    let initial = values(&mut rng, rows.len() * out_box);
                    let got = launch(
                        device, layout, &call, &rows, bound, first, kind, vectors, &input, &initial,
                    )?;
                    let (host, magnitudes) =
                        host_rows(tables, &call, &rows, first, kind, vectors, &input, &initial);
                    let what = format!(
                        "{name}: {op:?} on level {level} (p {} → {}, q {} → {}), {kind}, {vectors} vectors{}",
                        call.p_in,
                        call.p_out,
                        call.q_in,
                        call.q_out,
                        if adaptive { ", adaptive" } else { "" }
                    );
                    let ratio = check_contract(&what, p, &got, &host, &magnitudes);
                    println!("  {what}: worst {ratio:.4} of C = {C}");
                    worst = worst.max(ratio);
                }
            }
        }
    }
    Ok(worst)
}

// --- The tests -----------------------------------------------------------------------------------

/// M2M and L2L into levels 2–4 of a full and an adaptive tree, every wavenumber, one and three
/// vectors, p_in ≠ p_out, and a level whose M2L degree is raised.
fn translations_within_the_contract(device: &mut Device) {
    let mut worst = 0.0f64;
    for (name, k) in wavenumbers() {
        let degrees = [3, 4, 5, 7, 8, 6];
        let tables = HelmholtzTables::build(
            k,
            &degrees,
            &TableChoice::new(DEFAULT_BLOCK_BUDGET),
            &Serial,
            None,
        );
        for op in [Op::M2m, Op::L2l] {
            worst = worst.max(
                run_cases(
                    device,
                    name,
                    &tables,
                    op,
                    &[2, 3],
                    &[1, 3],
                    &[false, true],
                    7,
                )
                .unwrap(),
            );
            worst =
                worst.max(run_cases(device, name, &tables, op, &[4], &[1], &[true], 8).unwrap());
        }
        // Level 3 raised: its M2L degree 11 above its translations' 7.
        let raised = HelmholtzTables::build(
            k,
            &degrees,
            &TableChoice::new(DEFAULT_BLOCK_BUDGET).with_m2l_degrees(&[3, 4, 5, 11, 8, 6]),
            &Serial,
            None,
        );
        for (op, level) in [(Op::M2m, 2), (Op::M2m, 3), (Op::L2l, 3), (Op::L2l, 4)] {
            let what = format!("{name}, raised");
            worst = worst
                .max(run_cases(device, &what, &raised, op, &[level], &[1], &[true], 11).unwrap());
        }
    }
    println!("translations: worst {worst:.4} of C = {C}");
}

/// M2M into level 1 and L2L into level 2 at the M2L test's degrees (16 and 31; on CUDA 48 and
/// 84), the child's degree two below the parent's (M2M from q − 2 to q, L2L from q to q − 2),
/// on real k (one and two planes), complex k and Yukawa, where the device's shared memory
/// takes the degree.
fn translations_at_high_degrees(device: &mut Device) {
    let mut worst = 0.0f64;
    for (name, k) in wavenumbers().into_iter().take(4) {
        for q in m2l_degrees(device).into_iter().filter(|&q| q >= 16) {
            let tables = HelmholtzTables::build(
                k * 2.0,
                &[3, q, q - 2],
                &TableChoice::new(DEFAULT_BLOCK_BUDGET),
                &Serial,
                None,
            );
            let call = Call::new(&tables, Op::M2m, 1);
            if q > rcr_max_degree(device.info(), call.kind(2)).unwrap_or(0) {
                println!("  {name}: q = {q} above the device's shared memory, not run");
                continue;
            }
            let what = format!("{name}, q = {q}");
            for (op, level) in [(Op::M2m, 1), (Op::L2l, 2)] {
                worst = worst.max(
                    run_cases(
                        device,
                        &what,
                        &tables,
                        op,
                        &[level],
                        &[1],
                        &[true],
                        q as u64,
                    )
                    .unwrap(),
                );
            }
        }
    }
    println!("translations at high degrees: worst {worst:.4} of C = {C}");
}

/// The M2L degrees of the backend: 3, 8, 16 and 31, and on CUDA also 48 and 84.
fn m2l_degrees(device: &Device) -> Vec<usize> {
    let mut degrees = vec![3, 8, 16, 31];
    if device.backend() == BackendKind::Cuda {
        degrees.extend([48, 84]);
    }
    degrees
}

/// M2L over the 316 offsets on level 2, every wavenumber, stored and per-call blocks.
fn m2l_within_the_contract(device: &mut Device) {
    let mut worst = 0.0f64;
    for (name, k) in wavenumbers() {
        for q in m2l_degrees(device) {
            if q > rcr_max_degree(device.info(), HelmholtzRcrKind::Complex { in_planes: 2 })
                .unwrap_or(0)
            {
                println!("  {name}: q = {q} above the device's shared memory, not run");
                continue;
            }
            for budget in [DEFAULT_BLOCK_BUDGET, 0] {
                let tables =
                    HelmholtzTables::build(k, &[3, 3, q], &TableChoice::new(budget), &Serial, None);
                let what = format!(
                    "{name}, q = {q}, {}",
                    if budget == 0 {
                        "per-call blocks"
                    } else {
                        "stored blocks"
                    }
                );
                let vectors: &[usize] = if q <= 16 { &[1, 3] } else { &[1] };
                worst = worst.max(
                    run_cases(
                        device,
                        &what,
                        &tables,
                        Op::M2l,
                        &[2],
                        vectors,
                        &[false],
                        q as u64,
                    )
                    .unwrap(),
                );
            }
        }
    }
    println!("M2L: worst {worst:.4} of C = {C}");
}

/// The translations and the M2L at the top of f64's range (`tetraleaf_tables::helmholtz::range`;
/// the plan's worst case of the record): M2M into level 1 and L2L into level 2 at the largest
/// parent degree whose translation factor s_P^{−q} stays finite (`translation_limit`, 41 at
/// k̂₂ = 10⁻⁸), and M2L on level 2 at the largest degree the device takes below the M2L tables'
/// limit (`m2l_limit`, 86–87 for k̂₂ ≤ 10⁻²: the capacity binds first, 84 on the H100), on real
/// k, complex k and Yukawa.
fn at_the_range(device: &mut Device) {
    let mut worst = 0.0f64;
    let largest = rcr_max_degree(device.info(), HelmholtzRcrKind::Complex { in_planes: 2 })
        .expect("a capacity fits");
    for (name, k2) in [
        ("real k", Complex::new(1e-8, 0.0)),
        ("complex k", Complex::new(1e-8, 2e-9)),
        ("Yukawa", Complex::new(0.0, 1e-8)),
    ] {
        let q = translation_limit(k2, largest + 1).expect("a degree in range");
        let tables = HelmholtzTables::build(
            k2 * 4.0,
            &[3, q, q],
            &TableChoice::new(DEFAULT_BLOCK_BUDGET),
            &Serial,
            None,
        );
        let what = format!(
            "{name} at k̂₂ = {k2}, translations at q = {q} (their limit below {})",
            largest + 1
        );
        worst =
            worst.max(run_cases(device, &what, &tables, Op::M2m, &[1], &[1], &[false], 3).unwrap());
        worst =
            worst.max(run_cases(device, &what, &tables, Op::L2l, &[2], &[1], &[false], 4).unwrap());
    }
    for (name, k2) in [
        ("real k", Complex::new(0.01, 0.0)),
        ("complex k", Complex::new(0.01, 0.002)),
        ("Yukawa", Complex::new(0.0, 0.01)),
    ] {
        let limit = m2l_limit(k2, largest + 1).expect("a degree in range");
        let tables = HelmholtzTables::build(
            k2 * 4.0,
            &[3, 3, limit],
            &TableChoice::new(DEFAULT_BLOCK_BUDGET),
            &Serial,
            None,
        );
        let what = format!(
            "{name} at k̂₂ = {k2}, M2L at q = {limit} (in range below {})",
            largest + 1
        );
        worst =
            worst.max(run_cases(device, &what, &tables, Op::M2l, &[2], &[1], &[false], 3).unwrap());
    }
    println!("at the range: worst {worst:.4} of C = {C}");
}

/// The identities: two launches, a split by rows, vector v against one vector, other units.
fn identities(device: &mut Device) {
    let mut rng = SplitMix64::new(99);
    for (name, k, planes) in [
        ("complex k", Complex::new(10.0, 1.0), 2),
        ("real k", Complex::new(10.0, 0.0), 2),
        ("real k, one plane", Complex::new(10.0, 0.0), 1),
        ("Yukawa", Complex::new(0.0, 15.0), 1),
    ] {
        let tables = HelmholtzTables::build(
            k,
            &[3, 4, 8, 6],
            &TableChoice::new(DEFAULT_BLOCK_BUDGET),
            &Serial,
            None,
        );
        for (op, level) in [(Op::M2m, 2), (Op::L2l, 3), (Op::M2l, 2)] {
            let call = Call::new(&tables, op, level);
            let p = call.p_in.max(call.p_out);
            let layout = RcrLayout::default_for(device.info(), p);
            let kind = call.kind(planes);
            let first = if op == Op::M2l { 5 } else { 0 };
            let (rows, bound) = rows_of(op, level, true, &mut rng, first as u32);
            let vectors = 3;
            let one_stride_in = kind.in_planes() * Layout::new(call.q_in).len();
            let one_stride_out = kind.out_planes() * Layout::new(call.q_out).len();
            let (in_box, out_box) = (vectors * one_stride_in, vectors * one_stride_out);
            let input = values(&mut rng, (bound - first) * in_box);
            let initial = values(&mut rng, rows.len() * out_box);
            let what = format!("{name}: {op:?} on level {level}");
            let run = |device: &mut Device,
                       layout,
                       rows: &Rows,
                       input: &[f64],
                       initial: &[f64],
                       vectors| {
                launch(
                    device, layout, &call, rows, bound, first, kind, vectors, input, initial,
                )
                .unwrap()
            };
            let once = run(device, layout, &rows, &input, &initial, vectors);
            let again = run(device, layout, &rows, &input, &initial, vectors);
            assert_same(&format!("{what}: two launches"), &again, &once);

            // The rows split into two views, each launched into its rows' outputs.
            let h = rows.len() / 2;
            let (top, bottom) = (rows[..h].to_vec(), rows[h..].to_vec());
            let mut halves = run(
                device,
                layout,
                &top,
                &input,
                &initial[..h * out_box],
                vectors,
            );
            halves.extend(run(
                device,
                layout,
                &bottom,
                &input,
                &initial[h * out_box..],
                vectors,
            ));
            assert_same(&format!("{what}: split by rows"), &halves, &once);

            // Vector v against the one-vector launch on vector v's expansions.
            for v in 0..vectors {
                let pick = |x: &[f64], stride: usize| -> Vec<f64> {
                    x.chunks_exact(vectors * stride)
                        .flat_map(|b| b[v * stride..(v + 1) * stride].to_vec())
                        .collect()
                };
                let alone = run(
                    device,
                    layout,
                    &rows,
                    &pick(&input, one_stride_in),
                    &pick(&initial, one_stride_out),
                    1,
                );
                assert_same(
                    &format!("{what}: vector {v}"),
                    &alone,
                    &pick(&once, one_stride_out),
                );
            }

            // Other units per cube: 7, or as many as the device allows.
            let units = device.info().max_units_per_cube.min(7);
            let other = RcrLayout::Cube { units };
            if units > 1 && other != layout {
                let got = run(device, other, &rows, &input, &initial, vectors);
                assert_same(&format!("{what}: {units} units"), &got, &once);
            }
        }
    }
}

/// The refusals and panics.
fn refusals(device: &mut Device) {
    let tables = HelmholtzTables::build(
        Complex::new(10.0, 1.0),
        &[3, 4, 8, 6],
        &TableChoice::new(DEFAULT_BLOCK_BUDGET),
        &Serial,
        None,
    );
    let call = Call::new(&tables, Op::M2m, 2);
    let kind = call.kind(2);
    let mut rng = SplitMix64::new(5);
    let (rows, bound) = rows_of(Op::M2m, 2, false, &mut rng, 0);
    let in_box = kind.in_planes() * Layout::new(call.q_in).len();
    let out_box = kind.out_planes() * Layout::new(call.q_out).len();
    let input = values(&mut rng, bound * in_box);
    let initial = values(&mut rng, rows.len() * out_box);
    let layout = RcrLayout::default_for(device.info(), 8);

    // f32 (Helmholtz CH7.7, refused before it): M2M with the tables rounded to f32 runs and agrees
    // with f64's within C (p + 1) u of f32 relative to the largest output (C = 10).
    let re32: Vec<f32> = call.re.iter().map(|&x| x as f32).collect();
    let im32: Vec<f32> = call.im.iter().map(|&x| x as f32).collect();
    let blocks32: Vec<f32> = call.blocks.iter().map(|&x| x as f32).collect();
    let selectors32: Vec<RcrSelector<f32>> = call
        .selectors
        .iter()
        .map(|s| RcrSelector {
            step: s.step,
            blocks: s.blocks,
            cos_phi: s.cos_phi as f32,
            sin_phi: s.sin_phi as f32,
        })
        .collect();
    let arrays32 = HelmholtzRcrArrays {
        p_in: call.p_in,
        p_out: call.p_out,
        coaxial_re: &re32,
        coaxial_im: &im32,
        blocks: &blocks32,
        block_len: call.block_len,
        selectors: &selectors32,
    };
    let tables32 = HelmholtzRcrTables::upload(device, &arrays32).unwrap();
    let (view, plan) = upload_view(device, &rows, 8, bound).unwrap();
    let input32 = device
        .upload(&input.iter().map(|&x| x as f32).collect::<Vec<_>>())
        .unwrap();
    let mut out32 = device
        .upload(&initial.iter().map(|&x| x as f32).collect::<Vec<_>>())
        .unwrap();
    let inputs32 = HelmholtzRcrInputs {
        plan: &plan,
        view: &view,
        tables: &tables32,
        kind,
        vectors: 1,
        input_degree: call.q_in,
        output_degree: call.q_out,
        first_input: 0,
        input: input32.as_slice(),
    };
    helmholtz_rcr(device, layout, &inputs32, out32.as_slice_mut()).unwrap();
    let mut got32 = vec![0.0f32; initial.len()];
    device.download(out32.as_slice(), &mut got32).unwrap();
    let tables64 = HelmholtzRcrTables::upload(device, &call.arrays()).unwrap();
    let input64 = device.upload(&input).unwrap();
    let mut out64 = device.upload(&initial).unwrap();
    let inputs64 = HelmholtzRcrInputs {
        plan: &plan,
        view: &view,
        tables: &tables64,
        kind,
        vectors: 1,
        input_degree: call.q_in,
        output_degree: call.q_out,
        first_input: 0,
        input: input64.as_slice(),
    };
    helmholtz_rcr(device, layout, &inputs64, out64.as_slice_mut()).unwrap();
    let mut got64 = vec![0.0f64; initial.len()];
    device.download(out64.as_slice(), &mut got64).unwrap();
    let scale = got64.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let worst = got32
        .iter()
        .zip(&got64)
        .fold(0.0f64, |m, (a, b)| m.max((f64::from(*a) - b).abs()));
    let limit = 10.0 * (call.q_in.max(call.q_out) + 1) as f64 * f64::from(f32::EPSILON);
    assert!(
        scale > 0.0 && worst <= limit * scale,
        "M2M in f32: {worst:e} from f64 of {scale:e}"
    );
    println!(
        "  M2M in f32: {:.2e} of the largest output from f64's (bound {limit:.1e})",
        worst / scale
    );

    // A degree above every capacity, and one above the device's shared memory.
    let largest = CAPACITIES[CAPACITIES.len() - 1];
    assert!(
        layout
            .check(
                device.info(),
                largest + 1,
                kind,
                tetraleaf_kernels::Precision::F64
            )
            .is_err()
    );
    let fits = rcr_max_degree(device.info(), kind);
    if let Some(next) = CAPACITIES
        .iter()
        .copied()
        .find(|&cap| fits.is_none_or(|f| cap > f))
    {
        assert!(matches!(
            layout.check(device.info(), next, kind, tetraleaf_kernels::Precision::F64),
            Err(KernelError::UnsupportedLayout { .. })
        ));
    }
    assert!(matches!(
        RcrLayout::Cube { units: 0 }.check(
            device.info(),
            8,
            kind,
            tetraleaf_kernels::Precision::F64
        ),
        Err(KernelError::UnsupportedLayout { .. })
    ));

    // Panics: an input of the wrong length, an output of the wrong length, a selector past the
    // tables, the input's start past the first source, a block set too short.
    let tables64 = HelmholtzRcrTables::upload(device, &call.arrays()).unwrap();
    let input64 = device.upload(&input).unwrap();
    let short = device.upload(&input[..input.len() - 1]).unwrap();
    let mut out64 = device.upload(&initial).unwrap();
    let inputs = HelmholtzRcrInputs {
        plan: &plan,
        view: &view,
        tables: &tables64,
        kind,
        vectors: 1,
        input_degree: call.q_in,
        output_degree: call.q_out,
        first_input: 0,
        input: input64.as_slice(),
    };
    let panics =
        |f: &mut dyn FnMut()| std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).is_err();
    assert!(panics(&mut || {
        let bad = HelmholtzRcrInputs {
            input: short.as_slice(),
            ..inputs
        };
        let _ = helmholtz_rcr(device, layout, &bad, out64.as_slice_mut());
    }));
    assert!(panics(&mut || {
        let _ = helmholtz_rcr(device, layout, &inputs, out64.slice_mut(1..));
    }));
    assert!(panics(&mut || {
        let bad = HelmholtzRcrInputs {
            first_input: 1,
            ..inputs
        };
        let _ = helmholtz_rcr(device, layout, &bad, out64.as_slice_mut());
    }));
    assert!(panics(&mut || {
        let bad = HelmholtzRcrInputs {
            kind: HelmholtzRcrKind::Real { planes: 2 },
            ..inputs
        };
        let _ = helmholtz_rcr(device, layout, &bad, out64.as_slice_mut());
    }));
    let mut selectors = call.selectors.clone();
    selectors[3].step = 1;
    assert!(panics(&mut || {
        let arrays = HelmholtzRcrArrays {
            selectors: &selectors,
            ..call.arrays()
        };
        let _ = HelmholtzRcrTables::upload(device, &arrays);
    }));
    assert!(panics(&mut || {
        let arrays = HelmholtzRcrArrays {
            block_len: compact_blocks_len(3),
            ..call.arrays()
        };
        let _ = HelmholtzRcrTables::upload(device, &arrays);
    }));
    // No vector; a stride degree below the step's; the input's start past the first source
    // with an input of the right length for it; more groups in the view than in the tables.
    assert!(panics(&mut || {
        let bad = HelmholtzRcrInputs {
            vectors: 0,
            ..inputs
        };
        let _ = helmholtz_rcr(device, layout, &bad, out64.as_slice_mut());
    }));
    assert!(panics(&mut || {
        let bad = HelmholtzRcrInputs {
            input_degree: call.p_in - 1,
            ..inputs
        };
        let _ = helmholtz_rcr(device, layout, &bad, out64.as_slice_mut());
    }));
    let after_first = device.upload(&input[in_box..]).unwrap();
    assert!(panics(&mut || {
        let bad = HelmholtzRcrInputs {
            first_input: 1,
            input: after_first.as_slice(),
            ..inputs
        };
        let _ = helmholtz_rcr(device, layout, &bad, out64.as_slice_mut());
    }));
    let ninth: Rows = vec![vec![(0, 8)]];
    let (view9, plan9) = upload_view(device, &ninth, 9, bound).unwrap();
    let mut out9 = device.upload(&initial[..out_box]).unwrap();
    assert!(panics(&mut || {
        let bad = HelmholtzRcrInputs {
            plan: &plan9,
            view: &view9,
            ..inputs
        };
        let _ = helmholtz_rcr(device, layout, &bad, out9.as_slice_mut());
    }));
    // A view with fewer groups than the tables runs; with an empty view nothing launches.
    let empty: Rows = vec![Vec::new(); rows.len()];
    let before = device.counters().launches;
    let got = launch(
        device, layout, &call, &empty, bound, 0, kind, 1, &input, &initial,
    )
    .unwrap();
    assert_eq!(
        device.counters().launches,
        before,
        "an empty view launches nothing"
    );
    assert_same("empty view", &got, &initial);
}

tests_on!(
    cuda: translations_within_the_contract,
    translations_at_high_degrees,
    m2l_within_the_contract,
    at_the_range,
    identities,
    refusals,
);
