//! The exponential M2L's read-only accessors for a device (Helmholtz CH7.5d1,
//! `PlaneWaveLevel::{cos_table, sin_table, outgoing_factors, incoming_factors, frame_blocks}`,
//! `MergeLevel::{source_shift_index, source_shift_at}`): each step restated in plain loops from
//! the accessors reproduces the level's own step bit for bit, so the arrays a device uploads
//! are the steps' own.
//!
//! Error measure: none; every comparison is bit for bit.

use tetraleaf_math::{Complex, Layout};
use tetraleaf_tables::helmholtz::plane_wave::merge::MergeLevel;
use tetraleaf_tables::helmholtz::plane_wave::{PlaneWaveLevel, Precision};
use tetraleaf_tables::plane_wave::{Direction, MergeGeometry, SLOTS};

type C = Complex<f64>;

/// A deterministic value in (−1, 1) from an index.
fn value(i: usize, salt: u64) -> f64 {
    let mut x = (i as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ salt;
    x ^= x >> 31;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 29;
    (x >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
}

/// The levels: real, complex and Yukawa's k̂, a precision each, at two degrees.
fn levels() -> Vec<MergeLevel<f64>> {
    let geometry = MergeGeometry::new();
    let mut out = Vec::new();
    for (k_hat, precision) in [
        (C::new(0.6, 0.0), Precision::Iprec2),
        (C::new(1.2, 0.3), Precision::Iprec2),
        (C::new(0.0, 0.8), Precision::Iprec2),
        (C::new(0.6, 0.0), Precision::Iprec3),
    ] {
        for p in [3, 9] {
            out.push(
                MergeLevel::new(k_hat, p, precision, &geometry).expect("κ lies in the tables"),
            );
        }
    }
    out
}

/// `rotate_multipole` from `frame_blocks`.
fn rotate(t: &PlaneWaveLevel<f64>, frame: usize, x: &[f64], planes: usize, y: &mut [f64]) {
    let len = Layout::new(t.p()).len();
    if frame == 0 {
        y[..planes * len].copy_from_slice(&x[..planes * len]);
        return;
    }
    let blocks = t.frame_blocks(frame);
    for plane in 0..planes {
        let mut at = 0;
        for n in 0..=t.p() {
            let width = 2 * n + 1;
            for i in 0..width {
                let mut sum = 0.0;
                for j in 0..width {
                    sum += blocks[at + i * width + j] * x[plane * len + n * n + j];
                }
                y[plane * len + n * n + i] = sum;
            }
            at += width * width;
        }
    }
}

/// `outgoing_modes` from `outgoing_factors`.
fn modes(t: &PlaneWaveLevel<f64>, x: &[f64], planes: usize, out: &mut [f64]) {
    let layout = Layout::new(t.p());
    let len = layout.len();
    let (fre, fim) = t.outgoing_factors();
    for b in t.blocks() {
        let mut f = b.factor;
        for m in 0..b.orders {
            let mut acc = [0.0; 8];
            for n in m..=t.p() {
                let (fr, fi) = (fre[f], fim[f]);
                f += 1;
                let parity = 2 * ((n - m) % 2);
                let part = |i: usize| (x[i], if planes == 2 { x[len + i] } else { 0.0 });
                let (ar, ai) = part(layout.idx(n, m as isize));
                acc[parity] += fr * ar - fi * ai;
                acc[parity + 1] += fr * ai + fi * ar;
                if m > 0 {
                    let (br, bi) = part(layout.idx(n, -(m as isize)));
                    acc[parity + 4] += fr * br - fi * bi;
                    acc[parity + 5] += fr * bi + fi * br;
                }
            }
            let o = &mut out[8 * (b.mode_start + m)..8 * (b.mode_start + m + 1)];
            for (q, base) in [(0, 0), (1, 4)] {
                for c in 0..2 {
                    o[2 * q + c] = acc[base + c] + acc[base + 2 + c];
                    o[4 + 2 * q + c] = acc[base + c] - acc[base + 2 + c];
                }
            }
        }
    }
}

/// `waves_from_modes` from `cos_table` and `sin_table`.
fn waves(t: &PlaneWaveLevel<f64>, md: &[f64], up: &mut [f64], down: &mut [f64]) {
    let w = t.wave_len() / 2;
    let (cos, sin) = (t.cos_table(), t.sin_table());
    for b in t.blocks() {
        for j in 0..b.len {
            let mut x = [[0.0; 2]; 2];
            for m in 0..b.orders {
                let (c, s) = (cos[b.trig + m * b.len + j], sin[b.trig + m * b.len + j]);
                let q = &md[8 * (b.mode_start + m)..];
                for h in 0..2 {
                    x[h][0] += q[4 * h] * c;
                    x[h][0] += q[4 * h + 2] * s;
                    x[h][1] += q[4 * h + 1] * c;
                    x[h][1] += q[4 * h + 3] * s;
                }
            }
            let v = b.start + j;
            [up[v], up[w + v]] = x[0];
            [down[v], down[w + v]] = x[1];
        }
    }
}

/// `sums_from_waves` then `add_local_from_sums` from the accessors.
fn local(t: &PlaneWaveLevel<f64>, waves: &[f64], up: bool, local: &mut [f64]) {
    let w = t.wave_len() / 2;
    let layout = Layout::new(t.p());
    let len = layout.len();
    let (cos, sin) = (t.cos_table(), t.sin_table());
    let (qre, qim) = t.incoming_factors();
    for b in t.blocks() {
        let mut f = b.factor;
        for m in 0..b.orders {
            let mut g = [0.0; 4];
            for j in 0..b.len {
                let (c, s) = (cos[b.trig + m * b.len + j], sin[b.trig + m * b.len + j]);
                let (vr, vi) = (waves[b.start + j], waves[w + b.start + j]);
                g[0] += vr * c;
                g[1] += vi * c;
                g[2] += vr * s;
                g[3] += vi * s;
            }
            for n in m..=t.p() {
                let (mut qr, mut qi) = (qre[f], qim[f]);
                f += 1;
                if !up && (n - m) % 2 == 1 {
                    (qr, qi) = (-qr, -qi);
                }
                for (slot, (gc, gs)) in [(m as isize, (g[0], g[1])), (-(m as isize), (g[2], g[3]))]
                {
                    if slot < 0 && m == 0 {
                        continue;
                    }
                    let i = layout.idx(n, slot);
                    local[i] += qr * gc - qi * gs;
                    if !t.is_yukawa() {
                        local[len + i] += qr * gs + qi * gc;
                    }
                }
            }
        }
    }
}

/// `add_local_from_frame` from `frame_blocks`.
fn back(t: &PlaneWaveLevel<f64>, frame: usize, x: &[f64], y: &mut [f64]) {
    let len = Layout::new(t.p()).len();
    if frame == 0 {
        for (o, &v) in y.iter_mut().zip(x) {
            *o += v;
        }
        return;
    }
    let blocks = t.frame_blocks(frame);
    for plane in 0..t.local_planes() {
        let mut at = 0;
        for n in 0..=t.p() {
            let width = 2 * n + 1;
            for j in 0..width {
                let mut sum = 0.0;
                for i in 0..width {
                    sum += blocks[at + i * width + j] * x[plane * len + n * n + i];
                }
                y[plane * len + n * n + j] += sum;
            }
            at += width * width;
        }
    }
}

fn same(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

#[test]
fn the_accessors_restate_the_steps() {
    for (case, level) in levels().iter().enumerate() {
        let t = level.tables();
        let len = Layout::new(t.p()).len();
        let w = t.wave_len();
        let plane_counts: &[usize] = if t.is_yukawa() { &[1] } else { &[1, 2] };
        for &planes in plane_counts {
            let x: Vec<f64> = (0..planes * len).map(|i| value(i, case as u64)).collect();
            for frame in 0..3 {
                let (mut a, mut b) = (vec![0.0; planes * len], vec![0.0; planes * len]);
                t.rotate_multipole(frame, &x, planes, &mut a);
                rotate(t, frame, &x, planes, &mut b);
                assert!(same(&a, &b), "case {case}, frame {frame}: rotation");
                let (mut ma, mut mb) = (vec![0.0; t.mode_len()], vec![0.0; t.mode_len()]);
                t.outgoing_modes(&a, planes, &mut ma);
                modes(t, &b, planes, &mut mb);
                assert!(same(&ma, &mb), "case {case}, frame {frame}: modes");
                let mut wa = [vec![0.0; w], vec![0.0; w]];
                let mut wb = [vec![0.0; w], vec![0.0; w]];
                {
                    let [up, down] = &mut wa;
                    t.waves_from_modes(&ma, up, down);
                }
                {
                    let [up, down] = &mut wb;
                    waves(t, &mb, up, down);
                }
                assert!(same(&wa[0], &wb[0]) && same(&wa[1], &wb[1]), "waves");
                // The local of both halves in the frame, then rotated back.
                let lp = t.local_planes() * len;
                let (mut la, mut lb) = (vec![0.0; lp], vec![0.0; lp]);
                let mut sums = vec![0.0; t.sum_len()];
                for (half, up) in [(0, true), (1, false)] {
                    t.sums_from_waves(&wa[half], &mut sums);
                    t.add_local_from_sums(&sums, up, &mut la);
                    local(t, &wb[half], up, &mut lb);
                }
                assert!(same(&la, &lb), "case {case}, frame {frame}: local");
                let init: Vec<f64> = (0..lp).map(|i| value(i, 7)).collect();
                let (mut oa, mut ob) = (init.clone(), init);
                t.add_local_from_frame(frame, &la, &mut oa);
                back(t, frame, &lb, &mut ob);
                assert!(same(&oa, &ob), "case {case}, frame {frame}: back");
            }
        }
    }
}

#[test]
fn the_shift_accessors_are_the_shifts() {
    for level in levels() {
        let mut seen = vec![false; level.source_shift_count()];
        for direction in Direction::ALL {
            for slot in 0..SLOTS {
                let shift = level.source_shift(direction, slot);
                let index = level.source_shift_index(direction, slot);
                assert_eq!(shift.is_some(), index.is_some());
                if let (Some(shift), Some(index)) = (shift, index) {
                    assert!(same(shift, level.source_shift_at(index)));
                    seen[index] = true;
                }
            }
        }
        assert!(
            seen.iter().all(|&s| s),
            "every distinct shift is some slot's"
        );
    }
}
