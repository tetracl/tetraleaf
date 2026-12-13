//! The host side: the DFT as a sum in f64 (the product) and in double-double, the GEMM's
//! matrices, the inputs and the error measures.
//!
//! Rings are stored as split planes, ring after ring: value j of ring i at i · len + j.

use rayon::prelude::*;
use tetraleaf_spike_truncation::real::{Dd, Real};

/// Direction of the φ step.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    /// S → F: modes to samples, e^{+iμφ}.
    Synthesis,
    /// F → R: samples to modes, e^{−iμφ}.
    Analysis,
}

impl Direction {
    /// The direction's name in the tables.
    pub fn name(self) -> &'static str {
        match self {
            Direction::Synthesis => "synthesis",
            Direction::Analysis => "analysis",
        }
    }
    /// Values per input ring and per output ring, for degree p on grid n.
    pub fn lengths(self, p: usize, n: usize) -> (usize, usize) {
        match self {
            Direction::Synthesis => (2 * p + 1, n),
            Direction::Analysis => (n, 2 * p + 1),
        }
    }
}

/// The slot of mode k (μ = k − p) on a grid of n: μ mod n.
pub fn slot(p: usize, n: usize, k: usize) -> usize {
    (k + n - p) % n
}

/// cos and sin of 2π t / n for t < n in double-double.
pub fn twiddles_dd(n: usize) -> Vec<(Dd, Dd)> {
    (0..n)
        .into_par_iter()
        .map(|t| {
            let theta = (Dd::PI * Dd::from_f64(2.0) * Dd::from_usize(t)).div_f64(n as f64);
            let (s, c) = theta.sin_cos();
            (c, s)
        })
        .collect()
}

/// cos and sin of 2π t / n for t < n, rounded once from double-double.
pub fn twiddles_f64(n: usize) -> (Vec<f64>, Vec<f64>) {
    twiddles_dd(n)
        .into_iter()
        .map(|(c, s)| (c.to_f64(), s.to_f64()))
        .unzip()
}

/// The exponent index of term (mode k, sample j): ±μ j mod n.
fn index(direction: Direction, p: usize, n: usize, k: usize, j: usize) -> usize {
    let t = (slot(p, n, k) * j) % n;
    match direction {
        Direction::Synthesis => t,
        Direction::Analysis => (n - t) % n,
    }
}

/// One ring's transform as a sum in f64, input and output as (re, im) planes.
pub fn dft_f64(
    direction: Direction,
    p: usize,
    n: usize,
    (wc, ws): (&[f64], &[f64]),
    (in_re, in_im): (&[f64], &[f64]),
    (out_re, out_im): (&mut [f64], &mut [f64]),
) {
    let k_count = 2 * p + 1;
    match direction {
        Direction::Synthesis => {
            for j in 0..n {
                let (mut re, mut im) = (0.0, 0.0);
                for k in 0..k_count {
                    let t = index(direction, p, n, k, j);
                    re += in_re[k] * wc[t] - in_im[k] * ws[t];
                    im += in_re[k] * ws[t] + in_im[k] * wc[t];
                }
                out_re[j] = re;
                out_im[j] = im;
            }
        }
        Direction::Analysis => {
            for k in 0..k_count {
                let (mut re, mut im) = (0.0, 0.0);
                for j in 0..n {
                    let t = index(direction, p, n, k, j);
                    re += in_re[j] * wc[t] - in_im[j] * ws[t];
                    im += in_re[j] * ws[t] + in_im[j] * wc[t];
                }
                out_re[k] = re;
                out_im[k] = im;
            }
        }
    }
}

/// One ring's transform as a sum in double-double, from f64 inputs.
pub fn dft_dd(
    direction: Direction,
    p: usize,
    n: usize,
    w: &[(Dd, Dd)],
    (in_re, in_im): (&[f64], &[f64]),
) -> (Vec<Dd>, Vec<Dd>) {
    let k_count = 2 * p + 1;
    let (_, out_len) = direction.lengths(p, n);
    let mut out_re = vec![Dd::ZERO; out_len];
    let mut out_im = vec![Dd::ZERO; out_len];
    let mut term = |o: usize, i: usize, t: usize| {
        let (c, s) = w[t];
        let (xr, xi) = (Dd::from_f64(in_re[i]), Dd::from_f64(in_im[i]));
        out_re[o] += xr * c - xi * s;
        out_im[o] += xr * s + xi * c;
    };
    for k in 0..k_count {
        for j in 0..n {
            let t = index(direction, p, n, k, j);
            match direction {
                Direction::Synthesis => term(j, k, t),
                Direction::Analysis => term(k, j, t),
            }
        }
    }
    (out_re, out_im)
}

/// The GEMM's right-hand matrix, row-major, for one direction on grid n. A ring's row holds
/// its real parts, then its imaginary parts: synthesis [2K × 2N], analysis [2N × 2K].
pub fn gemm_matrix(direction: Direction, p: usize, n: usize) -> (Vec<f64>, usize, usize) {
    let k_count = 2 * p + 1;
    let (wc, ws) = twiddles_f64(n);
    let (rows, cols) = match direction {
        Direction::Synthesis => (2 * k_count, 2 * n),
        Direction::Analysis => (2 * n, 2 * k_count),
    };
    let mut w = vec![0.0; rows * cols];
    for k in 0..k_count {
        for j in 0..n {
            let t = index(direction, p, n, k, j);
            let (c, s) = (wc[t], ws[t]);
            // out_re += in_re c − in_im s; out_im += in_re s + in_im c.
            let (i_re, i_im, o_re, o_im) = match direction {
                Direction::Synthesis => (k, k_count + k, j, n + j),
                Direction::Analysis => (j, n + j, k, k_count + k),
            };
            w[i_re * cols + o_re] = c;
            w[i_re * cols + o_im] = s;
            w[i_im * cols + o_re] = -s;
            w[i_im * cols + o_im] = c;
        }
    }
    (w, rows, cols)
}

/// A small deterministic generator (xorshift64*).
pub struct Rng(u64);

impl Rng {
    /// A generator from a seed.
    pub fn new(seed: u64) -> Rng {
        Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }
    /// The next 64 random bits.
    pub fn next_u64(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    /// Uniform in [−1, 1).
    pub fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
}

/// The base rings of one input: `count` rings for `direction` at degree p on grid n, split
/// planes. Synthesis: modes uniform in the unit square. Analysis: the double-double synthesis
/// of such modes on the grid, rounded to f64 (band-limited, as F → R's input is).
pub fn base_input(
    direction: Direction,
    p: usize,
    n: usize,
    count: usize,
    seed: u64,
) -> (Vec<f64>, Vec<f64>) {
    let k_count = 2 * p + 1;
    let mut rng = Rng::new(seed);
    let modes: Vec<(Vec<f64>, Vec<f64>)> = (0..count)
        .map(|_| {
            let re = (0..k_count).map(|_| rng.uniform()).collect();
            let im = (0..k_count).map(|_| rng.uniform()).collect();
            (re, im)
        })
        .collect();
    let rings: Vec<(Vec<f64>, Vec<f64>)> = match direction {
        Direction::Synthesis => modes,
        Direction::Analysis => {
            let w = twiddles_dd(n);
            modes
                .par_iter()
                .map(|(re, im)| {
                    let (r, i) = dft_dd(Direction::Synthesis, p, n, &w, (re, im));
                    (
                        r.iter().map(|x| x.to_f64()).collect(),
                        i.iter().map(|x| x.to_f64()).collect(),
                    )
                })
                .collect()
        }
    };
    let mut re = Vec::new();
    let mut im = Vec::new();
    for (r, i) in rings {
        re.extend(r);
        im.extend(i);
    }
    (re, im)
}

/// Errors of one ring against a double-double reference.
#[derive(Clone, Copy, Debug, Default)]
pub struct RingError {
    /// ‖x − ref‖₂ / ‖ref‖₂.
    pub rel_l2: f64,
    /// max |x − ref| / max |ref|.
    pub rel_inf: f64,
}

impl RingError {
    /// The larger of each measure.
    pub fn max(self, other: RingError) -> RingError {
        RingError {
            rel_l2: self.rel_l2.max(other.rel_l2),
            rel_inf: self.rel_inf.max(other.rel_inf),
        }
    }
}

/// The error of (re, im) against (ref_re, ref_im), the difference taken in double-double.
pub fn ring_error_dd(re: &[f64], im: &[f64], ref_re: &[Dd], ref_im: &[Dd]) -> RingError {
    let mut num2 = 0.0;
    let mut den2 = 0.0;
    let mut num_inf: f64 = 0.0;
    let mut den_inf: f64 = 0.0;
    for j in 0..re.len() {
        let dr = (Dd::from_f64(re[j]) - ref_re[j]).to_f64();
        let di = (Dd::from_f64(im[j]) - ref_im[j]).to_f64();
        let (rr, ri) = (ref_re[j].to_f64(), ref_im[j].to_f64());
        num2 += dr * dr + di * di;
        den2 += rr * rr + ri * ri;
        num_inf = num_inf.max(dr.hypot(di));
        den_inf = den_inf.max(rr.hypot(ri));
    }
    RingError {
        rel_l2: (num2 / den2).sqrt(),
        rel_inf: num_inf / den_inf,
    }
}

/// The error of (re, im) against an f64 reference.
pub fn ring_error_f64(re: &[f64], im: &[f64], ref_re: &[f64], ref_im: &[f64]) -> RingError {
    let to_dd = |v: &[f64]| v.iter().map(|&x| Dd::from_f64(x)).collect::<Vec<_>>();
    ring_error_dd(re, im, &to_dd(ref_re), &to_dd(ref_im))
}
