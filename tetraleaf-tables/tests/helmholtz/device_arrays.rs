//! The device's arrays of the RCR translations (Helmholtz CH7.1a,
//! `tetraleaf_tables::helmholtz::device`): the three steps restated from the arrays alone, in
//! the application's order of operations (products and sums rounded apart), give
//! `HelmholtzTables::{m2m, l2l, m2l}` bit for bit (`to_bits`), on real k, complex k and
//! Yukawa, one and two planes, one and two vectors, stored and per-call M2L blocks, and a
//! level whose M2L degree is raised above its translations'. So the arrays a device uploads
//! are the application's, value for value.

use tetraleaf_math::orthonormal::rotation::{
    Scratch, compact_blocks_len, compact_offset, y_blocks,
};
use tetraleaf_math::{Complex, Layout};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, OCTANT_COUNT};
use tetraleaf_tables::helmholtz::TableChoice;
use tetraleaf_tables::helmholtz::device::{CoaxialArrays, RcrStep, ShiftGeometry};
use tetraleaf_tables::helmholtz::{DEFAULT_BLOCK_BUDGET, HelmholtzTables};
use tetraleaf_tables::parts::Serial;

use super::input;

/// idx(n, m) of CONVENTIONS §3.6.
fn index(n: usize, m: isize) -> usize {
    (n * n + n).wrapping_add_signed(m)
}

/// x ← Oⁿ(R_z(σφ)) x, n ≤ p (the application's `rotate_z`).
fn rotate_z(p: usize, cos: f64, sin: f64, sigma: f64, x: &mut [f64]) {
    let step = (cos, sigma * sin);
    let mut phase = (1.0, 0.0);
    for m in 1..=p {
        phase = (
            phase.0 * step.0 - phase.1 * step.1,
            phase.1 * step.0 + phase.0 * step.1,
        );
        let (c, s) = phase;
        for n in m..=p {
            let (plus, minus) = (index(n, m as isize), index(n, -(m as isize)));
            let (a, b) = (x[plus], x[minus]);
            x[plus] = c * a - s * b;
            x[minus] = s * a + c * b;
        }
    }
}

/// out = the y-blocks applied to x per degree n ≤ p, or their transposes (the application's
/// `apply_y`).
fn apply_y(p: usize, blocks: &[f64], transpose: bool, x: &[f64], out: &mut [f64]) {
    for n in 0..=p {
        let block = &blocks[compact_offset(n)..compact_offset(n + 1)];
        let (cos, sin) = block.split_at((n + 1) * (n + 1));
        for a in 0..=n {
            let mut sum = 0.0;
            for b in 0..=n {
                let e = if transpose {
                    cos[b * (n + 1) + a]
                } else {
                    cos[a * (n + 1) + b]
                };
                sum += e * x[index(n, b as isize)];
            }
            out[index(n, a as isize)] = sum;
        }
        for a in 1..=n {
            let mut sum = 0.0;
            for b in 1..=n {
                let e = if transpose {
                    sin[(b - 1) * n + (a - 1)]
                } else {
                    sin[(a - 1) * n + (b - 1)]
                };
                sum += e * x[index(n, -(b as isize))];
            }
            out[index(n, -(a as isize))] = sum;
        }
    }
}

/// The three steps from the arrays, adding into `output`: `vectors` expansions of
/// `in_planes` planes at stride degree `in_degree` into `out_planes` planes at `out_degree`.
#[allow(clippy::too_many_arguments)]
fn apply(
    step: &CoaxialArrays<'_, f64>,
    blocks: &[f64],
    geometry: ShiftGeometry<f64>,
    (input, in_planes, in_degree): (&[f64], usize, usize),
    (output, out_planes, out_degree): (&mut [f64], usize, usize),
    vectors: usize,
) {
    let (p_in, p_out) = (step.p_in, step.p_out);
    let real = step.im.is_empty();
    let (len_in, len_out) = (Layout::new(p_in).len(), Layout::new(p_out).len());
    let (stride_in, stride_out) = (Layout::new(in_degree).len(), Layout::new(out_degree).len());
    let (cos, sin) = (geometry.cos_phi, geometry.sin_phi);
    let mut rotated = vec![0.0; 2 * len_in.max(len_out)];
    let mut work = vec![0.0; 2 * len_in.max(len_out)];
    for v in 0..vectors {
        let input = &input[v * in_planes * stride_in..(v + 1) * in_planes * stride_in];
        let output = &mut output[v * out_planes * stride_out..(v + 1) * out_planes * stride_out];
        for plane in 0..in_planes {
            let x = &mut work[..len_in];
            x.copy_from_slice(&input[plane * stride_in..plane * stride_in + len_in]);
            rotate_z(p_in, cos, sin, -1.0, x);
            apply_y(
                p_in,
                blocks,
                true,
                x,
                &mut rotated[plane * len_in..(plane + 1) * len_in],
            );
        }
        let shifted = &mut work[..out_planes * len_out];
        shifted.fill(0.0);
        for n_out in 0..=p_out {
            for m in 0..=n_out.min(p_in) {
                let width = p_in + 1 - m;
                let start = step.starts[m] + (n_out - m) * width;
                let slots: &[isize] = if m == 0 {
                    &[0]
                } else {
                    &[m as isize, -(m as isize)]
                };
                for &slot in slots {
                    let i_out = index(n_out, slot);
                    if real {
                        for plane in 0..in_planes {
                            let x = &rotated[plane * len_in..(plane + 1) * len_in];
                            let mut sum = 0.0;
                            for (j, n_in) in (m..=p_in).enumerate() {
                                sum += step.re[start + j] * x[index(n_in, slot)];
                            }
                            shifted[plane * len_out + i_out] = sum;
                        }
                    } else {
                        let mut sum = Complex::new(0.0, 0.0);
                        for (j, n_in) in (m..=p_in).enumerate() {
                            let i_in = index(n_in, slot);
                            let c = if in_planes == 2 {
                                Complex::new(rotated[i_in], rotated[len_in + i_in])
                            } else {
                                Complex::new(rotated[i_in], 0.0)
                            };
                            sum += Complex::new(step.re[start + j], step.im[start + j]) * c;
                        }
                        shifted[i_out] = sum.re;
                        shifted[len_out + i_out] = sum.im;
                    }
                }
            }
        }
        for plane in 0..out_planes {
            let y = &mut rotated[..len_out];
            apply_y(
                p_out,
                blocks,
                false,
                &shifted[plane * len_out..(plane + 1) * len_out],
                y,
            );
            rotate_z(p_out, cos, sin, 1.0, y);
            let output = &mut output[plane * stride_out..plane * stride_out + len_out];
            for (o, &value) in output.iter_mut().zip(y.iter()) {
                *o += value;
            }
        }
    }
}

fn assert_bits(got: &[f64], expected: &[f64], what: &str) {
    assert_eq!(got.len(), expected.len(), "{what}: lengths");
    for (i, (a, b)) in got.iter().zip(expected).enumerate() {
        assert!(
            a.to_bits() == b.to_bits(),
            "{what}: value {i} is {a:e}, the tables give {b:e}"
        );
    }
}

/// The tables of the test: real and complex k and Yukawa, blocks stored and per call, and
/// level 3's M2L degree raised above its translations'.
fn tables() -> Vec<(String, HelmholtzTables<f64>)> {
    let mut out = Vec::new();
    for (re, im) in [(5.0, 0.0), (6.0, 0.5), (0.0, 4.0)] {
        let k = Complex::new(re, im);
        for budget in [DEFAULT_BLOCK_BUDGET, 0] {
            out.push((
                format!("k̂₀ = {re} + {im}i, budget {budget}"),
                HelmholtzTables::build(k, &[3, 5, 7, 6], &TableChoice::new(budget), &Serial, None),
            ));
        }
        out.push((
            format!("k̂₀ = {re} + {im}i, raised"),
            HelmholtzTables::build(
                k,
                &[3, 5, 7, 6],
                &TableChoice::new(DEFAULT_BLOCK_BUDGET).with_m2l_degrees(&[3, 5, 7, 9]),
                &Serial,
                None,
            ),
        ));
    }
    out
}

/// The planes of the multipoles each table takes: one for Yukawa, one or two with real
/// shifts' M2M and L2L and real k's M2L, two for complex k.
fn multipole_planes(tables: &HelmholtzTables<f64>) -> &'static [usize] {
    if tables.is_yukawa() {
        &[1]
    } else if tables.real_shifts() {
        &[1, 2]
    } else {
        &[2]
    }
}

#[test]
fn the_arrays_restate_m2m_and_l2l() {
    for (name, tables) in tables() {
        let mut scratch = tables.scratch();
        for level in 0..tables.nlevels() - 1 {
            let (q_parent, q_child) = (tables.m2l_degree(level), tables.m2l_degree(level + 1));
            for &planes in multipole_planes(&tables) {
                for vectors in [1, 2] {
                    let child_len = vectors * planes * Layout::new(q_child).len();
                    let parent_len = vectors * planes * Layout::new(q_parent).len();
                    for o in 0..OCTANT_COUNT {
                        let seed = (level * 8 + o) as u64;
                        // M2M from child o into the parent, onto a non-zero parent.
                        let child = input(q_child, planes * vectors, seed);
                        let start = input(q_parent, planes * vectors, seed + 100);
                        let mut expected = start.clone();
                        tables.m2m(
                            level,
                            o,
                            &child,
                            &mut expected,
                            planes,
                            vectors,
                            &mut scratch,
                        );
                        let geometry = tables.octant_geometry(o, false);
                        let mut got = start;
                        apply(
                            &tables.coaxial(RcrStep::M2m(level)),
                            tables.pair_blocks(level, geometry.blocks),
                            geometry,
                            (&child, planes, q_child),
                            (&mut got, planes, q_parent),
                            vectors,
                        );
                        assert_eq!(got.len(), parent_len);
                        assert_bits(
                            &got,
                            &expected,
                            &format!(
                                "{name}: M2M into level {level} from octant {o}, {planes} planes, {vectors} vectors"
                            ),
                        );

                        // L2L from the parent into child o.
                        let parent = input(q_parent, planes * vectors, seed + 200);
                        let start = input(q_child, planes * vectors, seed + 300);
                        let mut expected = start.clone();
                        tables.l2l(
                            level + 1,
                            o,
                            &parent,
                            &mut expected,
                            planes,
                            vectors,
                            &mut scratch,
                        );
                        let geometry = tables.octant_geometry(o, true);
                        let mut got = start;
                        apply(
                            &tables.coaxial(RcrStep::L2l(level + 1)),
                            tables.pair_blocks(level, geometry.blocks),
                            geometry,
                            (&parent, planes, q_parent),
                            (&mut got, planes, q_child),
                            vectors,
                        );
                        assert_eq!(got.len(), child_len);
                        assert_bits(
                            &got,
                            &expected,
                            &format!(
                                "{name}: L2L into level {} octant {o}, {planes} planes, {vectors} vectors",
                                level + 1
                            ),
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn the_arrays_restate_m2l() {
    for (name, tables) in tables() {
        let mut scratch = tables.scratch();
        let local_planes = tables.local_planes();
        for level in 2..tables.nlevels() {
            let q = tables.m2l_degree(level);
            let mut formed = vec![0.0; compact_blocks_len(q)];
            let mut block_scratch = Scratch::new(q);
            for &planes in multipole_planes(&tables) {
                for vectors in [1, 2] {
                    for d in 0..M2L_OFFSET_COUNT {
                        let multipole = input(q, planes * vectors, d as u64);
                        let start = input(q, local_planes * vectors, d as u64 + 1000);
                        let mut expected = start.clone();
                        tables.m2l(
                            level,
                            d,
                            &multipole,
                            planes,
                            &mut expected,
                            vectors,
                            &mut scratch,
                        );
                        let geometry = tables.m2l_geometry(d);
                        let step = tables.coaxial(RcrStep::M2l(level, geometry.step));
                        assert_eq!((step.p_in, step.p_out), (q, q));
                        let blocks = match tables.m2l_blocks(level, geometry.blocks) {
                            Some(blocks) => blocks,
                            None => {
                                let (c, s) = tables.m2l_angle(geometry.blocks);
                                y_blocks(q, c, s, &mut formed, &mut block_scratch);
                                &formed[..]
                            }
                        };
                        let mut got = start;
                        apply(
                            &step,
                            blocks,
                            geometry,
                            (&multipole, planes, q),
                            (&mut got, local_planes, q),
                            vectors,
                        );
                        assert_bits(
                            &got,
                            &expected,
                            &format!(
                                "{name}: M2L on level {level} at offset {d}, {planes} planes, {vectors} vectors"
                            ),
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn the_geometry_has_the_tables_keys() {
    let tables = HelmholtzTables::<f64>::build(
        Complex::new(5.0, 0.0),
        &[3, 5, 7],
        &TableChoice::new(0),
        &Serial,
        None,
    );
    assert_eq!(
        tables.m2l_blocks(2, 0),
        None,
        "no blocks stored at budget 0"
    );
    for d in 0..M2L_OFFSET_COUNT {
        let g = tables.m2l_geometry(d);
        assert!(g.step < tables.m2l_distances() && g.blocks < tables.m2l_polar_angles());
        assert!((g.cos_phi.hypot(g.sin_phi) - 1.0).abs() < 1e-15);
    }
    for o in 0..OCTANT_COUNT {
        let (up, down) = (
            tables.octant_geometry(o, false),
            tables.octant_geometry(o, true),
        );
        assert_eq!((up.blocks + down.blocks, up.step, down.step), (1, 0, 0));
        assert_eq!((-up.cos_phi, -up.sin_phi), (down.cos_phi, down.sin_phi));
    }
}
