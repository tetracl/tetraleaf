//! The Helmholtz exponential M2L on the device (Helmholtz CH7.5d1,
//! `tetraleaf_kernels::helmholtz_plane_wave`; docs/helmholtz/tasks/CH7.5d1.md): level calls of
//! merge and shift over V lists of a region of boxes, on one level's tables of
//! `tetraleaf_tables::helmholtz::plane_wave` (`MergeLevel`), in f64, real and complex k and
//! Yukawa, one and two multipole planes.
//!
//! The region and its lists are CH7.5a's (`plane_wave.rs`: a side of 4 or 6, full or adaptive,
//! the lists in the order of `tetraleaf-exec`'s host level call), the source shifts by
//! `MergeLevel::source_shift_index`; with m vectors, vector v of box b is column b m + v and
//! vector v's lists follow vector v − 1's. Multipoles: P2M (`tetraleaf_ref::helmholtz::leaf`) of
//! eight random sources in the box, scaled per box.
//!
//! - **Contract 1, each step against the host's** (the tables' `rotate_multipole`,
//!   `outgoing_modes`, `waves_from_modes`; `shift_add`; `add` and `shift`; `sums_from_waves`,
//!   `add_local_from_sums`, `add_local_from_frame`), each on the device's own input of the step:
//!   every value |d − h| ≤ 4 L u A, A the step's chain over its terms' magnitudes (the replica
//!   below on absolute values), L the step's chain length (6p + 6; 2 E; E + 2 with E the most
//!   entries of an accumulator or block; max Nₖ + 4 nodes + 2p + 2).
//! - **Bit for bit** a host `mul_add` replica of each step in the kernels' order (on the
//!   AArch64 CPU runtime within `SPLIT_ULPS` until Helmholtz CHA.19 removed it).
//! - **Contract 2**: each local column against the host's merge and shift (the tables' steps,
//!   `tetraleaf-exec`'s order) from zero locals, relative ℓ2 ≤ 10⁻¹².
//! - **Contract 3**: each local column against RCR (`HelmholtzTables::m2l` per V pair, in row
//!   order), relative ℓ2 within 1.01 × the host's + 10⁻¹².
//! - **Identities**: two launches; the local items in two launches against one; the layouts' unit
//!   counts against each other; vector v of three against the one-vector call.
//!
//! u = 2⁻⁵³.

use std::panic::{AssertUnwindSafe, catch_unwind};
use tetraleaf_tables::helmholtz::TableChoice;
use tetraleaf_tables::parts::Serial;

use tetraleaf_kernels::helmholtz_plane_wave::{
    HelmholtzPlaneWaveArrays, HelmholtzPlaneWaveLayout, HelmholtzPlaneWaveNode,
    HelmholtzPlaneWavePlan, HelmholtzPlaneWaveScratch, HelmholtzPlaneWaveTables, gather, local,
    m2l, merge, outgoing,
};
use tetraleaf_kernels::plane_wave::{NO_BLOCK, PlaneWaveLists};
use tetraleaf_kernels::{Device, DeviceFloat, KernelError, Precision};
use tetraleaf_math::{Complex, Layout};
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::{Level, Workspace, leaf};
use tetraleaf_tables::geometry::m2l_offset_index;
use tetraleaf_tables::helmholtz::plane_wave::merge::{MergeLevel, add, shift};
use tetraleaf_tables::helmholtz::plane_wave::pair::shift_add;
use tetraleaf_tables::helmholtz::plane_wave::{PlaneWaveLevel, Precision as Iprec};
use tetraleaf_tables::helmholtz::{DEFAULT_BLOCK_BUDGET, HelmholtzTables};
use tetraleaf_tables::plane_wave::geometry::{child_bits, slot_of};
use tetraleaf_tables::plane_wave::{CHILDREN, Direction, MergeGeometry, SLOTS};

use crate::common::{SplitMix64, assert_same, tests_on};

type C = Complex<f64>;

/// u = 2⁻⁵³.
const U: f64 = f64::EPSILON / 2.0;

/// Contract 1's constant.
const STEP_C: f64 = 4.0;

/// Contract 2: relative ℓ2 of a local column against the host's merge and shift.
const LEVEL_BOUND: f64 = 1e-12;

/// Contract 3: the device's error against RCR within this times the host's, plus
/// [`LEVEL_BOUND`].
const RCR_RATIO: f64 = 1.01;

/// One level: its RCR tables and its exponential M2L.
struct Case {
    name: &'static str,
    rcr: HelmholtzTables<f64>,
    level: usize,
    merge: MergeLevel<f64>,
    planes: usize,
}

impl Case {
    /// The level `level` of k̂₀ = `k_root` at degree p with `precision`, its multipoles of
    /// `planes` planes.
    fn new(
        name: &'static str,
        k_root: C,
        level: usize,
        p: usize,
        precision: Iprec,
        planes: usize,
    ) -> Self {
        let degrees: Vec<usize> = (0..=level)
            .map(|l| if l == level { p } else { 0 })
            .collect();
        let rcr = HelmholtzTables::<f64>::build(
            k_root,
            &degrees,
            &TableChoice::new(DEFAULT_BLOCK_BUDGET),
            &Serial,
            None,
        );
        let merge = MergeLevel::new(rcr.k_hat(level), p, precision, &MergeGeometry::new())
            .expect("κ lies in the tables");
        Self {
            name,
            rcr,
            level,
            merge,
            planes,
        }
    }

    fn tables(&self) -> &PlaneWaveLevel<f64> {
        self.merge.tables()
    }

    fn p(&self) -> usize {
        self.tables().p()
    }

    fn nc(&self) -> usize {
        Layout::new(self.p()).len()
    }

    /// The values of a wave block, 2W.
    fn wlen(&self) -> usize {
        self.tables().wave_len()
    }

    fn local_len(&self) -> usize {
        self.tables().local_planes() * self.nc()
    }

    fn nodes(&self) -> Vec<HelmholtzPlaneWaveNode> {
        self.tables()
            .blocks()
            .iter()
            .map(|b| HelmholtzPlaneWaveNode {
                start: b.start,
                len: b.len,
                orders: b.orders,
                mode_start: b.mode_start,
                trig: b.trig,
                factor: b.factor,
            })
            .collect()
    }

    /// The distinct source shifts and the 48 child shifts, concatenated.
    fn shifts(&self) -> (Vec<f64>, Vec<f64>) {
        let source = (0..self.merge.source_shift_count())
            .flat_map(|i| self.merge.source_shift_at(i).to_vec())
            .collect();
        let child = Direction::ALL
            .into_iter()
            .flat_map(|d| (0..CHILDREN).flat_map(move |o| self.merge.child_shift(d, o).to_vec()))
            .collect();
        (source, child)
    }

    fn upload(&self, device: &mut Device) -> Result<HelmholtzPlaneWaveTables<f64>, KernelError> {
        let t = self.tables();
        let nodes = self.nodes();
        let (source, child) = self.shifts();
        let (ore, oim) = t.outgoing_factors();
        let (ire, iim) = t.incoming_factors();
        let arrays = HelmholtzPlaneWaveArrays {
            p: t.p(),
            yukawa: t.is_yukawa(),
            nodes: &nodes,
            cos: t.cos_table(),
            sin: t.sin_table(),
            outgoing: [ore, oim],
            incoming: [ire, iim],
            frames: [t.frame_blocks(1), t.frame_blocks(2)],
            source_shifts: &source,
            child_shifts: &child,
        };
        let tables = HelmholtzPlaneWaveTables::upload(device, &arrays)?;
        assert_eq!(
            tables.bytes(),
            HelmholtzPlaneWaveTables::bytes_of(&arrays),
            "the tables' bytes before the upload"
        );
        Ok(tables)
    }
}

/// A region of `side`³ boxes (`side` even), box (x, y, z) at (x side + y) side + z: CH7.5a's.
struct Region {
    side: i64,
    present: Vec<bool>,
    computed: Vec<bool>,
}

impl Region {
    fn new(side: i64, adaptive: bool) -> Self {
        let n = (side * side * side) as usize;
        Self {
            side,
            present: (0..n).map(|b| !adaptive || b % 7 != 3).collect(),
            computed: (0..n).map(|b| !adaptive || b % 5 != 1).collect(),
        }
    }

    fn boxes(&self) -> usize {
        self.present.len()
    }

    fn coordinates(&self, b: usize) -> [i64; 3] {
        let s = self.side as usize;
        [b / (s * s), (b / s) % s, b % s].map(|x| x as i64)
    }

    fn index(&self, c: [i64; 3]) -> Option<usize> {
        c.iter()
            .all(|&x| (0..self.side).contains(&x))
            .then(|| ((c[0] * self.side + c[1]) * self.side + c[2]) as usize)
    }

    /// The V row of target `t`: (source, offset t − s), sources ascending.
    fn row(&self, t: usize) -> Vec<(usize, [i64; 3])> {
        if !self.present[t] || !self.computed[t] {
            return Vec::new();
        }
        let ct = self.coordinates(t);
        (0..self.boxes())
            .filter(|&s| self.present[s])
            .filter_map(|s| {
                let cs = self.coordinates(s);
                let d: [i64; 3] = core::array::from_fn(|i| ct[i] - cs[i]);
                let colleague =
                    (0..3).all(|i| (ct[i].div_euclid(2) - cs[i].div_euclid(2)).abs() <= 1);
                let separated = d.iter().any(|x| x.abs() >= 2);
                (colleague && separated).then_some((s, d))
            })
            .collect()
    }
}

/// The lists of one level call, owned.
#[derive(Default, Clone)]
struct Lists {
    sources: Vec<u32>,
    merge_offsets: Vec<u32>,
    merge_entries: Vec<u32>,
    gather_shifts: Vec<u32>,
    gather_offsets: Vec<u32>,
    gather_entries: Vec<u32>,
    locals: Vec<u32>,
    incoming: Vec<u32>,
}

impl Lists {
    /// The lists of `region` with `merge`, `vectors` columns per box (CH7.5a's `Lists::new`
    /// per vector in turn).
    fn new(region: &Region, merge: &MergeLevel<f64>, vectors: usize) -> Self {
        let mut lists = Self {
            merge_offsets: vec![0],
            gather_offsets: vec![0],
            ..Self::default()
        };
        let geometry = MergeGeometry::new();
        let parents = region.side / 2;
        for v in 0..vectors {
            let column = |b: usize| (b * vectors + v) as u32;
            let mut position = vec![u32::MAX; region.boxes()];
            for (b, at) in position.iter_mut().enumerate() {
                if region.present[b] {
                    *at = lists.sources.len() as u32;
                    lists.sources.push(column(b));
                }
            }
            for parent in 0..parents * parents * parents {
                let pc = [
                    parent / (parents * parents),
                    (parent / parents) % parents,
                    parent % parents,
                ];
                let children: [Option<usize>; CHILDREN] = core::array::from_fn(|o| {
                    let b = child_bits(o);
                    region.index(core::array::from_fn(|i| 2 * pc[i] + b[i]))
                });
                let mut computed = 0u8;
                let mut slots = [u32::MAX; SLOTS];
                for (o, child) in children.iter().enumerate() {
                    let Some(t) = *child else { continue };
                    let row = region.row(t);
                    if row.is_empty() {
                        continue;
                    }
                    computed |= 1 << o;
                    for (s, d) in row {
                        let slot = slot_of(o, d).expect("a V pair lies in the parent's slots");
                        slots[slot] = position[s];
                    }
                }
                if computed == 0 {
                    continue;
                }
                let mut incoming = [[NO_BLOCK; 6]; CHILDREN];
                for (d, direction) in Direction::ALL.into_iter().enumerate() {
                    let accumulators = geometry.accumulators(direction);
                    let mut index = vec![None; accumulators.len()];
                    for (a, accumulator) in accumulators.iter().enumerate() {
                        if accumulator.mask & computed == 0 {
                            continue;
                        }
                        let start = lists.merge_entries.len();
                        for &slot in &accumulator.slots {
                            let i = slots[slot as usize];
                            if i == u32::MAX {
                                continue;
                            }
                            let shift = merge
                                .source_shift_index(direction, slot as usize)
                                .expect("a slot of an accumulator has a shift");
                            lists.merge_entries.extend([6 * i + d as u32, shift as u32]);
                        }
                        if lists.merge_entries.len() > start {
                            index[a] = Some(lists.merge_offsets.len() as u32 - 1);
                            lists
                                .merge_offsets
                                .push(lists.merge_entries.len() as u32 / 2);
                        }
                    }
                    for (o, block) in incoming.iter_mut().enumerate() {
                        if computed & (1 << o) == 0 {
                            continue;
                        }
                        let start = lists.gather_entries.len();
                        for (a, accumulator) in accumulators.iter().enumerate() {
                            if let (Some(i), true) = (index[a], accumulator.mask & (1 << o) != 0) {
                                lists.gather_entries.push(i);
                            }
                        }
                        if lists.gather_entries.len() > start {
                            block[d] = lists.gather_shifts.len() as u32;
                            lists.gather_shifts.push((8 * d + o) as u32);
                            lists.gather_offsets.push(lists.gather_entries.len() as u32);
                        }
                    }
                }
                for (o, child) in children.iter().enumerate() {
                    if computed & (1 << o) != 0 && incoming[o].iter().any(|&g| g != NO_BLOCK) {
                        lists.locals.push(column(child.unwrap()));
                        lists.incoming.extend(incoming[o]);
                    }
                }
            }
        }
        lists
    }

    fn view(&self) -> PlaneWaveLists<'_> {
        PlaneWaveLists {
            sources: &self.sources,
            merge_offsets: &self.merge_offsets,
            merge_entries: &self.merge_entries,
            gather_shifts: &self.gather_shifts,
            gather_offsets: &self.gather_offsets,
            gather_entries: &self.gather_entries,
            locals: &self.locals,
            incoming: &self.incoming,
        }
    }

    /// The lists with the local items `range` alone.
    fn locals_part(&self, range: core::ops::Range<usize>) -> Self {
        Self {
            locals: self.locals[range.clone()].to_vec(),
            incoming: self.incoming[6 * range.start..6 * range.end].to_vec(),
            ..self.clone()
        }
    }

    /// The most entries of an accumulator, and of an incoming block.
    fn most_entries(&self) -> (usize, usize) {
        let most = |o: &[u32]| {
            o.windows(2)
                .map(|w| (w[1] - w[0]) as usize)
                .max()
                .unwrap_or(0)
        };
        (most(&self.merge_offsets), most(&self.gather_offsets))
    }
}

/// The multipoles of every box and vector: P2M of eight random sources in the box (real
/// charges on one plane), scaled per column.
fn multipoles(case: &Case, boxes: usize, vectors: usize, seed: u64) -> Vec<f64> {
    let (p, nc, planes) = (case.p(), case.nc(), case.planes);
    let k_hat = case.rcr.k_hat(case.level);
    let level = Level::new(k_hat, 1.0);
    let frame = Frame::new([0.0; 3], 1.0);
    let mut ws = Workspace::new(p);
    let mut rng = SplitMix64::new(seed);
    let mut unit = move || (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0;
    let mut out = vec![0.0; boxes * vectors * planes * nc];
    for column in out.chunks_exact_mut(planes * nc) {
        let points: Vec<[f64; 3]> = (0..8).map(|_| [unit(), unit(), unit()]).collect();
        if case.tables().is_yukawa() {
            let charges: Vec<f64> = (0..8).map(|_| unit()).collect();
            leaf::p2m_yukawa(p, &level, &frame, &points, &charges, &mut ws, column);
        } else {
            let charges: Vec<C> = (0..8)
                .map(|_| {
                    let im = if planes == 2 { unit() } else { 0.0 };
                    C::new(unit(), im)
                })
                .collect();
            let mut full = vec![0.0; 2 * nc];
            leaf::p2m(p, &level, &frame, &points, &charges, &mut ws, &mut full);
            column.copy_from_slice(&full[..planes * nc]);
        }
        let scale = 1.0 + 0.5 * unit();
        column.iter_mut().for_each(|x| *x *= scale);
    }
    out
}

// --- The host's steps (the tables' functions, `tetraleaf-exec`'s order) ---------------------

/// The waves of every source and frame: wave blocks 6 i + 2 f (up) and + 1 (down).
fn host_waves(case: &Case, lists: &Lists, multipoles: &[f64]) -> Vec<f64> {
    let t = case.tables();
    let (nc, wlen, planes) = (case.nc(), case.wlen(), case.planes);
    let mut waves = vec![0.0; 6 * lists.sources.len() * wlen];
    let mut rotated = vec![0.0; planes * nc];
    let mut modes = vec![0.0; t.mode_len()];
    for (i, &s) in lists.sources.iter().enumerate() {
        let x = &multipoles[s as usize * planes * nc..(s as usize + 1) * planes * nc];
        for frame in 0..3 {
            t.rotate_multipole(frame, x, planes, &mut rotated);
            t.outgoing_modes(&rotated, planes, &mut modes);
            let at = (6 * i + 2 * frame) * wlen;
            let (up, down) = waves[at..at + 2 * wlen].split_at_mut(wlen);
            t.waves_from_modes(&modes, up, down);
        }
    }
    waves
}

fn host_merge(lists: &Lists, waves: &[f64], shifts: &[f64], wlen: usize) -> Vec<f64> {
    let count = lists.merge_offsets.len() - 1;
    let mut out = vec![0.0; count * wlen];
    for a in 0..count {
        let acc = &mut out[a * wlen..(a + 1) * wlen];
        for e in lists.merge_offsets[a] as usize..lists.merge_offsets[a + 1] as usize {
            let (b, s) = (
                lists.merge_entries[2 * e] as usize,
                lists.merge_entries[2 * e + 1] as usize,
            );
            shift_add(
                acc,
                &waves[b * wlen..(b + 1) * wlen],
                &shifts[s * wlen..(s + 1) * wlen],
            );
        }
    }
    out
}

fn host_gather(lists: &Lists, accumulators: &[f64], shifts: &[f64], wlen: usize) -> Vec<f64> {
    let count = lists.gather_shifts.len();
    let mut out = vec![0.0; count * wlen];
    for g in 0..count {
        let v = &mut out[g * wlen..(g + 1) * wlen];
        for &a in &lists.gather_entries
            [lists.gather_offsets[g] as usize..lists.gather_offsets[g + 1] as usize]
        {
            add(v, &accumulators[a as usize * wlen..(a as usize + 1) * wlen]);
        }
        let c = lists.gather_shifts[g] as usize;
        shift(v, &shifts[c * wlen..(c + 1) * wlen]);
    }
    out
}

/// The local step from `incoming` into a copy of `locals`: per item and frame with a block,
/// the frame's local from zero of the up block's sums then the down block's, rotated back.
fn host_local(case: &Case, lists: &Lists, incoming: &[f64], locals: &[f64]) -> Vec<f64> {
    let t = case.tables();
    let (wlen, len) = (case.wlen(), case.local_len());
    let mut out = locals.to_vec();
    let mut sums = vec![0.0; t.sum_len()];
    let mut frame_local = vec![0.0; len];
    for (l, &column) in lists.locals.iter().enumerate() {
        let local = &mut out[column as usize * len..(column as usize + 1) * len];
        for frame in 0..3 {
            let blocks = [
                lists.incoming[6 * l + 2 * frame],
                lists.incoming[6 * l + 2 * frame + 1],
            ];
            if blocks == [NO_BLOCK; 2] {
                continue;
            }
            frame_local.fill(0.0);
            for (half, &g) in blocks.iter().enumerate() {
                if g != NO_BLOCK {
                    let g = g as usize;
                    t.sums_from_waves(&incoming[g * wlen..(g + 1) * wlen], &mut sums);
                    t.add_local_from_sums(&sums, half == 0, &mut frame_local);
                }
            }
            t.add_local_from_frame(frame, &frame_local, local);
        }
    }
    out
}

// --- The kernels' order with `mul_add` (bit for bit), or on magnitudes (A) ---------------------

/// `a · b + c` in the kernels' order: `mul_add`, or on magnitudes |a| |b| + c.
fn fma(a: f64, b: f64, c: f64, abs: bool) -> f64 {
    if abs {
        a.abs().mul_add(b.abs(), c)
    } else {
        a.mul_add(b, c)
    }
}

/// `a − b` (`a + b` on magnitudes).
fn minus(a: f64, b: f64, abs: bool) -> f64 {
    if abs { a + b } else { a - b }
}

/// The outgoing step in the kernels' order.
fn replica_waves(case: &Case, lists: &Lists, multipoles: &[f64], abs: bool) -> Vec<f64> {
    let t = case.tables();
    let (p, nc, wlen, planes) = (case.p(), case.nc(), case.wlen(), case.planes);
    let w = wlen / 2;
    let (cos, sin) = (t.cos_table(), t.sin_table());
    let (fre, fim) = t.outgoing_factors();
    let mut waves = vec![0.0; 6 * lists.sources.len() * wlen];
    let mut rotated = vec![0.0; planes * nc];
    for (i, &s) in lists.sources.iter().enumerate() {
        let x = &multipoles[s as usize * planes * nc..(s as usize + 1) * planes * nc];
        for frame in 0..3 {
            for k in 0..planes * nc {
                let (plane, s) = (k / nc, k % nc);
                rotated[k] = if frame == 0 {
                    if abs { x[k].abs() } else { x[k] }
                } else {
                    let blocks = t.frame_blocks(frame);
                    let n = (0..=p).find(|&n| (n + 1) * (n + 1) > s).unwrap();
                    let (r, width) = (s - n * n, 2 * n + 1);
                    let start = (4 * n * n * n - n) / 3;
                    let mut acc = 0.0;
                    for j in 0..width {
                        acc = fma(
                            blocks[start + r * width + j],
                            x[plane * nc + n * n + j],
                            acc,
                            abs,
                        );
                    }
                    acc
                };
            }
            let up = (6 * i + 2 * frame) * wlen;
            let down = up + wlen;
            for b in t.blocks() {
                let mut modes = vec![0.0; 8 * b.orders];
                for m in 0..b.orders {
                    let mut e = [0.0; 8];
                    for n in m..=p {
                        let f = b.factor + m * (2 * p + 3 - m) / 2 + (n - m);
                        let (fr, fi) = (fre[f], fim[f]);
                        let a = n * n + n + m;
                        let bb = n * n + n - m;
                        let ar = rotated[a];
                        let ai = if planes == 2 { rotated[nc + a] } else { 0.0 };
                        let br = rotated[bb];
                        let bi = if planes == 2 { rotated[nc + bb] } else { 0.0 };
                        let q = if (n - m) % 2 == 1 { 2 } else { 0 };
                        e[q] = fma(-fi, ai, fma(fr, ar, e[q], abs), abs);
                        e[q + 1] = fma(fi, ar, fma(fr, ai, e[q + 1], abs), abs);
                        if m > 0 {
                            e[q + 4] = fma(-fi, bi, fma(fr, br, e[q + 4], abs), abs);
                            e[q + 5] = fma(fi, br, fma(fr, bi, e[q + 5], abs), abs);
                        }
                    }
                    let o = &mut modes[8 * m..8 * m + 8];
                    o[0] = e[0] + e[2];
                    o[1] = e[1] + e[3];
                    o[2] = e[4] + e[6];
                    o[3] = e[5] + e[7];
                    o[4] = minus(e[0], e[2], abs);
                    o[5] = minus(e[1], e[3], abs);
                    o[6] = minus(e[4], e[6], abs);
                    o[7] = minus(e[5], e[7], abs);
                }
                for j in 0..b.len {
                    let mut x = [0.0; 4];
                    for m in 0..b.orders {
                        let (c, s) = (cos[b.trig + m * b.len + j], sin[b.trig + m * b.len + j]);
                        let o = &modes[8 * m..8 * m + 8];
                        for (h, x) in x.iter_mut().enumerate() {
                            let (a, bb) = if h < 2 {
                                (o[h], o[h + 2])
                            } else {
                                (o[h + 2], o[h + 4])
                            };
                            *x = fma(bb, s, fma(a, c, *x, abs), abs);
                        }
                    }
                    let v = b.start + j;
                    waves[up + v] = x[0];
                    waves[up + w + v] = x[1];
                    waves[down + v] = x[2];
                    waves[down + w + v] = x[3];
                }
            }
        }
    }
    waves
}

/// The merge step in the kernels' order.
fn replica_merge(lists: &Lists, waves: &[f64], shifts: &[f64], wlen: usize, abs: bool) -> Vec<f64> {
    let w = wlen / 2;
    let count = lists.merge_offsets.len() - 1;
    let mut out = vec![0.0; count * wlen];
    for a in 0..count {
        for j in 0..w {
            let (mut re, mut im) = (0.0, 0.0);
            for e in lists.merge_offsets[a] as usize..lists.merge_offsets[a + 1] as usize {
                let x = lists.merge_entries[2 * e] as usize * wlen + j;
                let t = lists.merge_entries[2 * e + 1] as usize * wlen + j;
                let (xr, xi, tr, ti) = (waves[x], waves[x + w], shifts[t], shifts[t + w]);
                re = fma(-xi, ti, fma(xr, tr, re, abs), abs);
                im = fma(xi, tr, fma(xr, ti, im, abs), abs);
            }
            out[a * wlen + j] = re;
            out[a * wlen + w + j] = im;
        }
    }
    out
}

/// The gather step in the kernels' order.
fn replica_gather(
    lists: &Lists,
    accumulators: &[f64],
    shifts: &[f64],
    wlen: usize,
    abs: bool,
) -> Vec<f64> {
    let w = wlen / 2;
    let count = lists.gather_shifts.len();
    let mut out = vec![0.0; count * wlen];
    let v = |x: f64| if abs { x.abs() } else { x };
    for g in 0..count {
        let t0 = lists.gather_shifts[g] as usize * wlen;
        for j in 0..w {
            let (mut xr, mut xi) = (0.0, 0.0);
            for &a in &lists.gather_entries
                [lists.gather_offsets[g] as usize..lists.gather_offsets[g + 1] as usize]
            {
                xr += v(accumulators[a as usize * wlen + j]);
                xi += v(accumulators[a as usize * wlen + w + j]);
            }
            let (tr, ti) = (shifts[t0 + j], shifts[t0 + w + j]);
            out[g * wlen + j] = fma(-xi, ti, v(xr) * v(tr), abs);
            out[g * wlen + w + j] = fma(xr, ti, v(xi) * v(tr), abs);
        }
    }
    out
}

/// The local step in the kernels' order, into a copy of `locals`.
fn replica_local(
    case: &Case,
    lists: &Lists,
    incoming: &[f64],
    locals: &[f64],
    abs: bool,
) -> Vec<f64> {
    let t = case.tables();
    let (p, nc, wlen, len) = (case.p(), case.nc(), case.wlen(), case.local_len());
    let planes = t.local_planes();
    let w = wlen / 2;
    let (cos, sin) = (t.cos_table(), t.sin_table());
    let (qre, qim) = t.incoming_factors();
    let mut out: Vec<f64> = if abs {
        locals.iter().map(|x| x.abs()).collect()
    } else {
        locals.to_vec()
    };
    let mut frame_local = vec![0.0; len];
    for (l, &column) in lists.locals.iter().enumerate() {
        let local = &mut out[column as usize * len..(column as usize + 1) * len];
        for frame in 0..3 {
            let blocks = [
                lists.incoming[6 * l + 2 * frame],
                lists.incoming[6 * l + 2 * frame + 1],
            ];
            if blocks == [NO_BLOCK; 2] {
                continue;
            }
            frame_local.fill(0.0);
            for (half, &g) in blocks.iter().enumerate() {
                if g == NO_BLOCK {
                    continue;
                }
                let src = g as usize * wlen;
                for b in t.blocks() {
                    let mut sums = vec![0.0; 4 * b.orders];
                    for m in 0..b.orders {
                        let mut s = [0.0; 4];
                        for j in 0..b.len {
                            let (c, sn) =
                                (cos[b.trig + m * b.len + j], sin[b.trig + m * b.len + j]);
                            let (vr, vi) =
                                (incoming[src + b.start + j], incoming[src + w + b.start + j]);
                            s[0] = fma(vr, c, s[0], abs);
                            s[1] = fma(vi, c, s[1], abs);
                            s[2] = fma(vr, sn, s[2], abs);
                            s[3] = fma(vi, sn, s[3], abs);
                        }
                        sums[4 * m..4 * m + 4].copy_from_slice(&s);
                    }
                    for n in 0..=p {
                        for mm in -(n as isize)..=n as isize {
                            let m = mm.unsigned_abs();
                            if m >= b.orders {
                                continue;
                            }
                            let s = (n * n + n).wrapping_add_signed(mm);
                            let f = b.factor + m * (2 * p + 3 - m) / 2 + (n - m);
                            let (mut qr, mut qi) = (qre[f], qim[f]);
                            if half == 1 && (n - m) % 2 == 1 {
                                (qr, qi) = (-qr, -qi);
                            }
                            let (gc, gs) = if mm >= 0 {
                                (sums[4 * m], sums[4 * m + 1])
                            } else {
                                (sums[4 * m + 2], sums[4 * m + 3])
                            };
                            frame_local[s] = fma(-qi, gs, fma(qr, gc, frame_local[s], abs), abs);
                            if planes == 2 {
                                frame_local[nc + s] =
                                    fma(qi, gc, fma(qr, gs, frame_local[nc + s], abs), abs);
                            }
                        }
                    }
                }
            }
            for k in 0..len {
                let (plane, s) = (k / nc, k % nc);
                let sum = if frame == 0 {
                    frame_local[k]
                } else {
                    let blocks = t.frame_blocks(frame);
                    let n = (0..=p).find(|&n| (n + 1) * (n + 1) > s).unwrap();
                    let (r, width) = (s - n * n, 2 * n + 1);
                    let start = (4 * n * n * n - n) / 3;
                    let mut acc = 0.0;
                    for i in 0..width {
                        acc = fma(
                            blocks[start + i * width + r],
                            frame_local[plane * nc + n * n + i],
                            acc,
                            abs,
                        );
                    }
                    acc
                };
                local[k] += sum;
            }
        }
    }
    out
}

// --- The device ----------------------------------------------------------------------------

/// The results of a level call: its waves, accumulators, incoming blocks and locals.
struct Outcome {
    waves: Vec<f64>,
    accumulators: Vec<f64>,
    incoming: Vec<f64>,
    locals: Vec<f64>,
}

fn get(device: &mut Device, slice: tetraleaf_kernels::DeviceSlice<'_, f64>) -> Vec<f64> {
    let mut out = vec![0.0; slice.len()];
    device.download(slice, &mut out).unwrap();
    out
}

/// A level call on the device from `locals`, `repeats` times (each bit for bit the last).
fn device_call(
    device: &mut Device,
    layout: HelmholtzPlaneWaveLayout,
    case: &Case,
    lists: &Lists,
    multipoles: &[f64],
    locals: &[f64],
    repeats: usize,
) -> Outcome {
    let tables = case.upload(device).unwrap();
    let columns = multipoles.len() / (case.planes * case.nc());
    let plan = HelmholtzPlaneWavePlan::new(
        device,
        &lists.view(),
        &tables,
        case.planes,
        columns,
        locals.len() / case.local_len(),
    )
    .unwrap();
    assert_eq!(plan.bytes(), lists.view().bytes(), "the lists' bytes");
    let mut scratch = HelmholtzPlaneWaveScratch::new(device, &plan, &tables).unwrap();
    let input = device.upload(multipoles).unwrap();
    let mut output = device.upload(locals).unwrap();
    let mut results: Vec<Outcome> = Vec::new();
    for _ in 0..repeats {
        device.write(output.as_slice_mut(), locals).unwrap();
        let before = device.counters().launches;
        m2l(
            device,
            layout,
            &plan,
            &tables,
            input.as_slice(),
            output.as_slice_mut(),
            &mut scratch,
        )
        .unwrap();
        assert_eq!(device.counters().launches - before, 4, "four launches");
        results.push(Outcome {
            waves: get(device, scratch.waves()),
            accumulators: get(device, scratch.accumulators()),
            incoming: get(device, scratch.incoming()),
            locals: get(device, output.as_slice()),
        });
    }
    let last = results.pop().unwrap();
    for earlier in &results {
        for (what, a, b) in [
            ("waves", &earlier.waves, &last.waves),
            ("accumulators", &earlier.accumulators, &last.accumulators),
            ("incoming blocks", &earlier.incoming, &last.incoming),
            ("locals", &earlier.locals, &last.locals),
        ] {
            assert_same(&format!("a repeated call's {what}"), a, b);
        }
    }
    last
}

/// Contract 1: every value of `got` within 4 L u A of `want`; returns the largest
/// |got − want| / (L u A).
fn within_chain(what: &str, got: &[f64], want: &[f64], magnitude: &[f64], chain: usize) -> f64 {
    assert_eq!(got.len(), want.len(), "{what}: lengths");
    let mut worst = 0.0f64;
    for (i, ((&d, &h), &a)) in got.iter().zip(want).zip(magnitude).enumerate() {
        let bound = chain as f64 * U * a;
        let e = (d - h).abs();
        assert!(
            e <= STEP_C * bound,
            "{what}, value {i}: |{d:e} − {h:e}| = {e:e} above {STEP_C} L u A = {:e}",
            STEP_C * bound
        );
        if bound > 0.0 {
            worst = worst.max(e / bound);
        }
    }
    worst
}

/// The relative ℓ2 of `a` against `b`, column by column of `len`, the largest.
fn relative(a: &[f64], b: &[f64], columns: &[u32], len: usize) -> Vec<f64> {
    columns
        .iter()
        .map(|&c| {
            let (x, y) = (&a[c as usize * len..][..len], &b[c as usize * len..][..len]);
            let num: f64 = x.iter().zip(y).map(|(x, y)| (x - y) * (x - y)).sum();
            let den: f64 = y.iter().map(|y| y * y).sum();
            (num / den.max(f64::MIN_POSITIVE)).sqrt()
        })
        .collect()
}

/// The relative ℓ2 of the potentials of the locals `a` against those of `b` at eight points of
/// each target box (L2P, `tetraleaf_ref::helmholtz::leaf`), column by column.
fn potential_errors(case: &Case, a: &[f64], b: &[f64], columns: &[u32]) -> Vec<f64> {
    let (p, len) = (case.p(), case.local_len());
    let level = Level::new(case.rcr.k_hat(case.level), 1.0);
    let frame = Frame::new([0.0; 3], 1.0);
    let mut ws = Workspace::new(p);
    let points: Vec<[f64; 3]> = (0..8)
        .map(|i| child_bits(i).map(|x| if x == 0 { -0.7 } else { 0.6 }))
        .collect();
    let mut values = |local: &[f64]| -> Vec<C> {
        if case.tables().is_yukawa() {
            let mut out = vec![0.0; points.len()];
            leaf::l2p_yukawa(p, &level, &frame, local, &points, &mut ws, &mut out, None);
            out.into_iter().map(|x| C::new(x, 0.0)).collect()
        } else {
            let mut out = vec![C::new(0.0, 0.0); points.len()];
            leaf::l2p(p, &level, &frame, local, &points, &mut ws, &mut out, None);
            out
        }
    };
    columns
        .iter()
        .map(|&c| {
            let range = c as usize * len..(c as usize + 1) * len;
            let (x, y) = (values(&a[range.clone()]), values(&b[range]));
            let num: f64 = x.iter().zip(&y).map(|(x, y)| (x - y).norm_sqr()).sum();
            let den: f64 = y.iter().map(C::norm_sqr).sum();
            (num / den.max(f64::MIN_POSITIVE)).sqrt()
        })
        .collect()
}

/// RCR's locals: per target column, `HelmholtzTables::m2l` of each V pair in row order.
fn rcr_locals(case: &Case, region: &Region, multipoles: &[f64], vectors: usize) -> Vec<f64> {
    let (nc, planes, len) = (case.nc(), case.planes, case.local_len());
    let mut out = vec![0.0; region.boxes() * vectors * len];
    let mut scratch = case.rcr.scratch();
    for t in 0..region.boxes() {
        for (s, d) in region.row(t) {
            let index = m2l_offset_index(d).expect("a V offset");
            for v in 0..vectors {
                let (cs, ct) = (s * vectors + v, t * vectors + v);
                case.rcr.m2l(
                    case.level,
                    index,
                    &multipoles[cs * planes * nc..(cs + 1) * planes * nc],
                    planes,
                    &mut out[ct * len..(ct + 1) * len],
                    1,
                    &mut scratch,
                );
            }
        }
    }
    out
}

/// The layouts a backend runs: 32, 128 and 256 units.
fn layouts(device: &Device) -> Vec<HelmholtzPlaneWaveLayout> {
    let units: &[u32] = &[32, 128, 256];
    units
        .iter()
        .map(|&units| HelmholtzPlaneWaveLayout::Cube { units })
        .filter(|l| l.check(device.info(), 0, Precision::F64).is_ok())
        .collect()
}

/// Every check of one case on one region.
fn check_region(device: &mut Device, case: &Case, side: i64, adaptive: bool, vectors: usize) {
    let region = Region::new(side, adaptive);
    let lists = Lists::new(&region, &case.merge, vectors);
    let (wlen, len) = (case.wlen(), case.local_len());
    let columns = region.boxes() * vectors;
    let multipoles = multipoles(case, region.boxes(), vectors, side as u64 + 7);
    let zeros = vec![0.0; columns * len];
    let mut initial = zeros.clone();
    let mut rng = SplitMix64::new(11);
    initial
        .iter_mut()
        .for_each(|x| *x = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64 - 0.5);
    let layouts = layouts(device);
    let default = HelmholtzPlaneWaveLayout::default_for(device.info());
    let d = device_call(device, default, case, &lists, &multipoles, &initial, 2);
    let (source, child) = case.shifts();
    // Contract 1 and the replica, step by step on the device's own inputs.
    let p = case.p();
    let (most_merge, most_gather) = lists.most_entries();
    let most_len = case.tables().blocks().iter().map(|b| b.len).max().unwrap();
    let nodes = case.tables().blocks().len();
    let steps = [
        (
            "waves",
            &d.waves,
            host_waves(case, &lists, &multipoles),
            replica_waves(case, &lists, &multipoles, false),
            replica_waves(case, &lists, &multipoles, true),
            6 * p + 6,
        ),
        (
            "accumulators",
            &d.accumulators,
            host_merge(&lists, &d.waves, &source, wlen),
            replica_merge(&lists, &d.waves, &source, wlen, false),
            replica_merge(&lists, &d.waves, &source, wlen, true),
            2 * most_merge,
        ),
        (
            "incoming blocks",
            &d.incoming,
            host_gather(&lists, &d.accumulators, &child, wlen),
            replica_gather(&lists, &d.accumulators, &child, wlen, false),
            replica_gather(&lists, &d.accumulators, &child, wlen, true),
            most_gather + 2,
        ),
        (
            "locals",
            &d.locals,
            host_local(case, &lists, &d.incoming, &initial),
            replica_local(case, &lists, &d.incoming, &initial, false),
            replica_local(case, &lists, &d.incoming, &initial, true),
            most_len + 4 * nodes + 2 * p + 2,
        ),
    ];
    let mut report = Vec::new();
    for (what, got, host, replica, magnitude, chain) in &steps {
        assert_same(&format!("{} {what}: the replica", case.name), got, replica);
        let worst = within_chain(
            &format!("{} {what}", case.name),
            got,
            host,
            magnitude,
            *chain,
        );
        report.push(format!("{what} {worst:.2} L u A"));
    }
    // Contract 2 and 3, from zero locals.
    let d0 = device_call(device, default, case, &lists, &multipoles, &zeros, 1);
    let host_waves = host_waves(case, &lists, &multipoles);
    let host_accs = host_merge(&lists, &host_waves, &source, wlen);
    let host_in = host_gather(&lists, &host_accs, &child, wlen);
    let host = host_local(case, &lists, &host_in, &zeros);
    let to_host = relative(&d0.locals, &host, &lists.locals, len);
    let worst_host = to_host.iter().copied().fold(0.0, f64::max);
    assert!(
        worst_host <= LEVEL_BOUND,
        "{}: {worst_host:e} from the host",
        case.name
    );
    let rcr = rcr_locals(case, &region, &multipoles, vectors);
    let (device_rcr, host_rcr) = (
        relative(&d0.locals, &rcr, &lists.locals, len),
        relative(&host, &rcr, &lists.locals, len),
    );
    let mut worst_ratio = 0.0f64;
    for (i, (&e, &h)) in device_rcr.iter().zip(&host_rcr).enumerate() {
        assert!(
            e <= RCR_RATIO * h + LEVEL_BOUND,
            "{}: column {}: {e:e} against RCR, the host's {h:e}",
            case.name,
            lists.locals[i]
        );
        worst_ratio = worst_ratio.max(e / h);
    }
    let worst_rcr = host_rcr.iter().copied().fold(0.0, f64::max);
    // The same at points of each target box, the physical measure beside the coefficients'.
    let (device_phi, host_phi) = (
        potential_errors(case, &d0.locals, &rcr, &lists.locals),
        potential_errors(case, &host, &rcr, &lists.locals),
    );
    let mut phi_ratio = 0.0f64;
    for (i, (&e, &h)) in device_phi.iter().zip(&host_phi).enumerate() {
        assert!(
            e <= RCR_RATIO * h + LEVEL_BOUND,
            "{}: column {}: potentials {e:e} against RCR's, the host's {h:e}",
            case.name,
            lists.locals[i]
        );
        phi_ratio = phi_ratio.max(e / h);
    }
    let worst_phi = host_phi.iter().copied().fold(0.0, f64::max);
    // Identities: the layouts, and the local items in two launches.
    for &layout in &layouts {
        let other = device_call(device, layout, case, &lists, &multipoles, &initial, 1);
        assert_same(
            &format!("{} under {layout}: locals", case.name),
            &other.locals,
            &d.locals,
        );
    }
    let half = lists.locals.len() / 2;
    let two = locals_in_two(device, default, case, &lists, half, &multipoles, &initial);
    assert_same(
        &format!("{}: the local items in two launches", case.name),
        &two,
        &d.locals,
    );
    println!(
        "  {} (p = {p}, {} plane(s), side {side}{}, {vectors} vector(s), W = {}): {}; host \
         {worst_host:.1e}; against RCR the host {worst_rcr:.2e}, device/host ≤ {worst_ratio:.6}; \
         potentials the host {worst_phi:.2e}, device/host ≤ {phi_ratio:.6}",
        case.name,
        case.planes,
        if adaptive { " adaptive" } else { "" },
        wlen / 2,
        report.join(", ")
    );
}

/// The level call with its local step in two launches, items `..half` then `half..`.
#[allow(clippy::too_many_arguments)]
fn locals_in_two(
    device: &mut Device,
    layout: HelmholtzPlaneWaveLayout,
    case: &Case,
    lists: &Lists,
    half: usize,
    multipoles: &[f64],
    locals: &[f64],
) -> Vec<f64> {
    let tables = case.upload(device).unwrap();
    let columns = multipoles.len() / (case.planes * case.nc());
    let bound = locals.len() / case.local_len();
    let plan = |device: &mut Device, l: &Lists| {
        HelmholtzPlaneWavePlan::new(device, &l.view(), &tables, case.planes, columns, bound)
            .unwrap()
    };
    let whole = plan(device, lists);
    let first = plan(device, &lists.locals_part(0..half));
    let second = plan(device, &lists.locals_part(half..lists.locals.len()));
    let mut scratch =
        HelmholtzPlaneWaveScratch::covering(device, [&whole, &first, &second], tables.block_len())
            .unwrap();
    let input = device.upload(multipoles).unwrap();
    let mut output = device.upload(locals).unwrap();
    outgoing(
        device,
        layout,
        &whole,
        &tables,
        input.as_slice(),
        &mut scratch,
    )
    .unwrap();
    merge(device, layout, &whole, &tables, &mut scratch).unwrap();
    gather(device, layout, &whole, &tables, &mut scratch).unwrap();
    local(
        device,
        layout,
        &first,
        &tables,
        &scratch,
        output.as_slice_mut(),
    )
    .unwrap();
    local(
        device,
        layout,
        &second,
        &tables,
        &scratch,
        output.as_slice_mut(),
    )
    .unwrap();
    get(device, output.as_slice())
}

/// Vector v of three vectors' call against the one-vector call on vector v's multipoles.
fn check_vectors(device: &mut Device, case: &Case) {
    let region = Region::new(4, true);
    let (nc, planes, len) = (case.nc(), case.planes, case.local_len());
    let vectors = 3;
    let three = Lists::new(&region, &case.merge, vectors);
    let one = Lists::new(&region, &case.merge, 1);
    let multipoles = multipoles(case, region.boxes(), vectors, 5);
    let layout = HelmholtzPlaneWaveLayout::default_for(device.info());
    let all = device_call(
        device,
        layout,
        case,
        &three,
        &multipoles,
        &vec![0.0; region.boxes() * vectors * len],
        1,
    );
    for v in 0..vectors {
        let mine: Vec<f64> = (0..region.boxes())
            .flat_map(|b| multipoles[(b * vectors + v) * planes * nc..][..planes * nc].to_vec())
            .collect();
        let alone = device_call(
            device,
            layout,
            case,
            &one,
            &mine,
            &vec![0.0; region.boxes() * len],
            1,
        );
        let got: Vec<f64> = (0..region.boxes())
            .flat_map(|b| all.locals[(b * vectors + v) * len..][..len].to_vec())
            .collect();
        assert_same(
            &format!("{}: vector {v} of three", case.name),
            &got,
            &alone.locals,
        );
    }
    println!("  {}: vector v of three the one-vector call's", case.name);
}

/// The cases: real k (one and two planes), complex k, Yukawa at small degrees; complex k at
/// p = 15 and real k at the raised degree 28 (iprec 3).
fn small_cases() -> Vec<Case> {
    vec![
        Case::new("real k, 1 plane", C::new(12.0, 0.0), 3, 3, Iprec::Iprec2, 1),
        Case::new("real k", C::new(12.0, 0.0), 3, 8, Iprec::Iprec2, 2),
        Case::new("complex k", C::new(12.0, 2.0), 3, 8, Iprec::Iprec2, 2),
        Case::new("Yukawa", C::new(0.0, 12.0), 3, 8, Iprec::Iprec2, 1),
    ]
}

fn helmholtz_plane_wave_level_calls(device: &mut Device) {
    for case in small_cases() {
        check_region(device, &case, 4, false, 1);
        check_region(device, &case, 6, true, 1);
        check_vectors(device, &case);
    }
}

fn helmholtz_plane_wave_large_degrees(device: &mut Device) {
    let cases = [
        Case::new("complex k", C::new(12.0, 2.0), 3, 15, Iprec::Iprec2, 2),
        Case::new("real k, raised", C::new(6.0, 0.0), 3, 28, Iprec::Iprec3, 2),
    ];
    for case in &cases {
        check_region(device, case, 4, false, 1);
    }
}

/// The M2L of `case` on `region` in `T` (Helmholtz CH7.7), its tables rounded to `T`, from inputs of
/// ones: the locals widened to f64, and their largest magnitude.
fn plane_wave_m2l_in<T: DeviceFloat>(
    device: &mut Device,
    case: &Case,
    lists: &Lists,
    region: &Region,
) -> (Vec<f64>, f64) {
    let t = case.tables();
    let nodes = case.nodes();
    let narrow = |x: &[f64]| x.iter().map(|&v| T::round_from(v)).collect::<Vec<T>>();
    let (source, child) = case.shifts();
    let (ore, oim) = t.outgoing_factors();
    let (ire, iim) = t.incoming_factors();
    let owned = [
        narrow(t.cos_table()),
        narrow(t.sin_table()),
        narrow(ore),
        narrow(oim),
        narrow(ire),
        narrow(iim),
        narrow(t.frame_blocks(1)),
        narrow(t.frame_blocks(2)),
        narrow(&source),
        narrow(&child),
    ];
    let arrays = HelmholtzPlaneWaveArrays {
        p: t.p(),
        yukawa: false,
        nodes: &nodes,
        cos: &owned[0],
        sin: &owned[1],
        outgoing: [&owned[2], &owned[3]],
        incoming: [&owned[4], &owned[5]],
        frames: [&owned[6], &owned[7]],
        source_shifts: &owned[8],
        child_shifts: &owned[9],
    };
    let tables = HelmholtzPlaneWaveTables::upload(device, &arrays).unwrap();
    let plan = HelmholtzPlaneWavePlan::new(
        device,
        &lists.view(),
        &tables,
        1,
        region.boxes(),
        region.boxes(),
    )
    .unwrap();
    let mut scratch = HelmholtzPlaneWaveScratch::new(device, &plan, &tables).unwrap();
    let input = device
        .upload(&vec![T::round_from(1.0); region.boxes() * case.nc()])
        .unwrap();
    let len = region.boxes() * case.local_len();
    let mut output = device.upload(&vec![T::round_from(0.0); len]).unwrap();
    m2l(
        device,
        HelmholtzPlaneWaveLayout::default_for(device.info()),
        &plan,
        &tables,
        input.as_slice(),
        output.as_slice_mut(),
        &mut scratch,
    )
    .unwrap();
    let mut locals = vec![T::round_from(0.0); len];
    device.download(output.as_slice(), &mut locals).unwrap();
    let locals: Vec<f64> = locals.into_iter().map(DeviceFloat::widen).collect();
    let scale = locals.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    (locals, scale)
}

fn helmholtz_plane_wave_refused(device: &mut Device) {
    let case = &small_cases()[0];
    let region = Region::new(4, false);
    let lists = Lists::new(&region, &case.merge, 1);
    let tables = case.upload(device).unwrap();
    let plan = HelmholtzPlaneWavePlan::new(
        device,
        &lists.view(),
        &tables,
        1,
        region.boxes(),
        region.boxes(),
    )
    .unwrap();
    let mut scratch = HelmholtzPlaneWaveScratch::new(device, &plan, &tables).unwrap();
    let input = device
        .upload(&vec![1.0f64; region.boxes() * case.nc()])
        .unwrap();
    let mut output = device
        .upload(&vec![0.0f64; region.boxes() * case.local_len()])
        .unwrap();
    let refused = m2l(
        device,
        HelmholtzPlaneWaveLayout::Cube { units: 0 },
        &plan,
        &tables,
        input.as_slice(),
        output.as_slice_mut(),
        &mut scratch,
    );
    assert!(
        matches!(refused, Err(KernelError::UnsupportedLayout { .. })),
        "a cube of no unit"
    );
    // f32 (Helmholtz CH7.7, refused before it): the same M2L with the tables rounded to f32 runs and
    // agrees with f64's within 10 (p + 1)² u of f32, relative to the largest local value.
    let (narrow, narrow_scale) = plane_wave_m2l_in::<f32>(device, case, &lists, &region);
    let (wide, wide_scale) = plane_wave_m2l_in::<f64>(device, case, &lists, &region);
    let worst = narrow
        .iter()
        .zip(&wide)
        .fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    let p = case.tables().p();
    let bound = 10.0 * ((p + 1) * (p + 1)) as f64 * f64::from(f32::EPSILON);
    assert!(
        wide_scale > 0.0 && narrow_scale > 0.0 && worst <= bound * wide_scale,
        "f32: {worst:e} from f64 of {wide_scale:e}"
    );
    println!(
        "  M2L in f32: {:.2e} of the largest local value from f64's (bound {bound:.1e})",
        worst / wide_scale
    );
    // A plan of other tables (another degree): refused before any launch.
    let before = device.counters().launches;
    let other = Case::new("other", C::new(12.0, 0.0), 3, 4, Iprec::Iprec2, 1);
    let other_tables = other.upload(device).unwrap();
    let mismatch = catch_unwind(AssertUnwindSafe(|| {
        merge(
            device,
            HelmholtzPlaneWaveLayout::default_for(device.info()),
            &plan,
            &other_tables,
            &mut scratch,
        )
    }));
    assert!(mismatch.is_err(), "a plan of other tables");
    assert_eq!(device.counters().launches, before, "nothing launched");
    println!(
        "  refused: {}; a plan of other tables; f32 runs",
        refused.unwrap_err()
    );
}

mod gpu {
    use super::*;

    tests_on!(cuda: helmholtz_plane_wave_level_calls, helmholtz_plane_wave_large_degrees,
        helmholtz_plane_wave_refused);
}
