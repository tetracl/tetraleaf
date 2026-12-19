//! Several vectors by columns (Helmholtz CH9.2a, `HelmholtzTables::scratch_for`): with a scratch
//! sized for m vectors the translations of m vectors run each step once over the m · planes
//! columns, and every vector's output is the one-vector call's with `scratch()` bit for bit
//! (`to_bits`, so a −0 differs from a +0): M2L, its contribution, M2M and L2L, on real, complex
//! and imaginary k (Yukawa), one and two multipole planes, stored and per-call blocks, raised M2L
//! degrees, m from 2 to 11 (a group of 8 with a remainder), in f64 and f32.

use tetraleaf_math::{Complex, Layout, RealScalar};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, OCTANT_COUNT};
use tetraleaf_tables::helmholtz::TableChoice;
use tetraleaf_tables::helmholtz::{DEFAULT_BLOCK_BUDGET, HelmholtzScratch, HelmholtzTables};
use tetraleaf_tables::parts::Serial;

use super::input;

const VECTORS: [usize; 5] = [2, 3, 8, 9, 11];

fn assert_bits<T: RealScalar>(got: &[T], expected: &[T], what: &str) {
    assert_eq!(got.len(), expected.len(), "{what}: lengths");
    for (i, (a, b)) in got.iter().zip(expected).enumerate() {
        assert!(
            RealScalar::to_f64(*a).to_bits() == RealScalar::to_f64(*b).to_bits(),
            "{what}: value {i} is {:e}, one vector's call gives {:e}",
            RealScalar::to_f64(*a),
            RealScalar::to_f64(*b)
        );
    }
}

/// The tables: real k, complex k and Yukawa, blocks stored and per call, M2L degrees raised on
/// level 3.
fn tables<T: RealScalar>() -> Vec<(String, HelmholtzTables<T>)> {
    let mut out = Vec::new();
    for (re, im) in [(5.0, 0.0), (6.0, 0.5), (0.0, 2.0)] {
        let k = Complex::new(re, im);
        for budget in [DEFAULT_BLOCK_BUDGET, 0] {
            out.push((
                format!("k̂₀ = {re} + {im}i, budget {budget}"),
                HelmholtzTables::build(k, &[0, 0, 7, 6], &TableChoice::new(budget), &Serial, None),
            ));
        }
        out.push((
            format!("k̂₀ = {re} + {im}i, raised"),
            HelmholtzTables::build(
                k,
                &[0, 0, 7, 6],
                &TableChoice::new(DEFAULT_BLOCK_BUDGET).with_m2l_degrees(&[0, 0, 7, 9]),
                &Serial,
                None,
            ),
        ));
    }
    out
}

/// `count` expansions of degree p in T, a −0 in the first.
fn values<T: RealScalar>(p: usize, count: usize, seed: u64) -> Vec<T> {
    let mut x: Vec<T> = input(p, count, seed).into_iter().map(T::from_f64).collect();
    x[0] = T::from_f64(-0.0);
    x
}

/// The planes of the multipoles a table's M2L and M2M take: 1 and 2 with real shifts (Yukawa 1).
fn multipole_planes<T: RealScalar>(tables: &HelmholtzTables<T>) -> &'static [usize] {
    if tables.is_yukawa() {
        &[1]
    } else if tables.real_shifts() {
        &[1, 2]
    } else {
        &[2]
    }
}

/// Each vector's slice of `m` vectors of `size` values through `one` with a fresh one-vector
/// scratch: the expected output.
fn per_vector<T: RealScalar>(
    tables: &HelmholtzTables<T>,
    m: usize,
    (input, size_in): (&[T], usize),
    (output, size_out): (&mut [T], usize),
    mut one: impl FnMut(&[T], &mut [T], &mut HelmholtzScratch<T>),
) {
    let mut scratch = tables.scratch();
    for v in 0..m {
        one(
            &input[v * size_in..(v + 1) * size_in],
            &mut output[v * size_out..(v + 1) * size_out],
            &mut scratch,
        );
    }
}

fn m2l_by_columns<T: RealScalar>() {
    for (name, tables) in tables::<T>() {
        let local_planes = tables.local_planes();
        for m in VECTORS {
            let mut columns = tables.scratch_for(m);
            for level in 2..4 {
                let q = tables.m2l_degree(level);
                let len = Layout::new(q).len();
                for &planes in multipole_planes(&tables) {
                    for d in (0..M2L_OFFSET_COUNT).step_by(13) {
                        let what =
                            format!("{name}: M2L level {level}, d = {d}, {planes} planes, m = {m}");
                        let x: Vec<T> = values(q, planes * m, (d + 1000 * level) as u64);
                        let initial: Vec<T> = values(q, local_planes * m, 7);
                        let mut expected = initial.clone();
                        per_vector(
                            &tables,
                            m,
                            (&x, planes * len),
                            (&mut expected, local_planes * len),
                            |x, y, s| tables.m2l(level, d, x, planes, y, 1, s),
                        );
                        let mut got = initial.clone();
                        tables.m2l(level, d, &x, planes, &mut got, m, &mut columns);
                        assert_bits(&got, &expected, &what);
                        // The contribution overwrites its slot.
                        let mut expected = vec![T::from_f64(f64::NAN); local_planes * len * m];
                        per_vector(
                            &tables,
                            m,
                            (&x, planes * len),
                            (&mut expected, local_planes * len),
                            |x, y, s| tables.m2l_contribution(level, d, x, planes, y, 1, s),
                        );
                        let mut got = vec![T::from_f64(f64::NAN); local_planes * len * m];
                        tables.m2l_contribution(level, d, &x, planes, &mut got, m, &mut columns);
                        assert_bits(&got, &expected, &format!("{what}, the contribution"));
                    }
                }
            }
        }
    }
}

fn translations_by_columns<T: RealScalar>() {
    for (name, tables) in tables::<T>() {
        for m in VECTORS {
            let mut columns = tables.scratch_for(m);
            for level in 2..3 {
                let (q_parent, q_child) = (tables.m2l_degree(level), tables.m2l_degree(level + 1));
                let (len_parent, len_child) =
                    (Layout::new(q_parent).len(), Layout::new(q_child).len());
                let planes_of: &[usize] = if tables.is_yukawa() {
                    &[1]
                } else if tables.real_shifts() {
                    &[1, 2]
                } else {
                    &[2]
                };
                for &planes in planes_of {
                    for o in 0..OCTANT_COUNT {
                        let what =
                            format!("{name}: level {level}, o = {o}, {planes} planes, m = {m}");
                        let child: Vec<T> = values(q_child, planes * m, o as u64);
                        let parent0: Vec<T> = values(q_parent, planes * m, 100 + o as u64);
                        let mut expected = parent0.clone();
                        per_vector(
                            &tables,
                            m,
                            (&child, planes * len_child),
                            (&mut expected, planes * len_parent),
                            |x, y, s| tables.m2m(level, o, x, y, planes, 1, s),
                        );
                        let mut got = parent0.clone();
                        tables.m2m(level, o, &child, &mut got, planes, m, &mut columns);
                        assert_bits(&got, &expected, &format!("{what}, M2M"));
                        // L2L from `level` into `level` + 1: the locals' planes.
                        let planes = if tables.is_yukawa() { 1 } else { planes };
                        let parent: Vec<T> = values(q_parent, planes * m, 200 + o as u64);
                        let child0: Vec<T> = values(q_child, planes * m, 300 + o as u64);
                        let mut expected = child0.clone();
                        per_vector(
                            &tables,
                            m,
                            (&parent, planes * len_parent),
                            (&mut expected, planes * len_child),
                            |x, y, s| tables.l2l(level + 1, o, x, y, planes, 1, s),
                        );
                        let mut got = child0.clone();
                        tables.l2l(level + 1, o, &parent, &mut got, planes, m, &mut columns);
                        assert_bits(&got, &expected, &format!("{what}, L2L"));
                    }
                }
            }
        }
    }
}

#[test]
fn m2l_by_columns_is_each_vectors_call() {
    m2l_by_columns::<f64>();
}

#[test]
fn m2l_by_columns_is_each_vectors_call_in_f32() {
    m2l_by_columns::<f32>();
}

#[test]
fn translations_by_columns_are_each_vectors_call() {
    translations_by_columns::<f64>();
    translations_by_columns::<f32>();
}

/// A scratch sized for fewer vectors than a call (or `scratch()`'s, for one) gives the same bits:
/// the call runs its vectors by the groups the scratch holds, or one after the other.
#[test]
fn any_scratch_gives_the_same_bits() {
    let tables = HelmholtzTables::<f64>::build(
        Complex::new(6.0, 0.5),
        &[0, 0, 7, 6],
        &TableChoice::new(0),
        &Serial,
        None,
    );
    let (level, m) = (3, 11);
    let q = tables.m2l_degree(level);
    let x: Vec<f64> = values(q, 2 * m, 5);
    let run = |scratch: &mut HelmholtzScratch<f64>| {
        let mut y: Vec<f64> = values(q, 2 * m, 9);
        for d in [0, 100, 315] {
            tables.m2l(level, d, &x, 2, &mut y, m, scratch);
        }
        y
    };
    let want = run(&mut tables.scratch());
    for sized in [1, 2, 3, 8, 11, 16] {
        assert_bits(
            &run(&mut tables.scratch_for(sized)),
            &want,
            &format!("a scratch for {sized} vectors"),
        );
    }
}
