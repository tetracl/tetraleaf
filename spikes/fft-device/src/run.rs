//! The measurements: accuracy per (p, grid, direction, path) and time per (case, direction,
//! path), each as Markdown rows.

use rayon::prelude::*;
use tetraleaf_spike_truncation::real::Dd;

use crate::cases::Case;
use crate::device::{Path, Prepared, Rings, Settings, applies, sync, time};
use crate::host::{
    Direction, RingError, Rng, base_input, dft_dd, dft_f64, ring_error_dd, ring_error_f64,
    twiddles_dd, twiddles_f64,
};
use cubecl::prelude::*;

/// The directions, in report order.
pub const DIRECTIONS: [Direction; 2] = [Direction::Synthesis, Direction::Analysis];

/// One accuracy row.
#[derive(Clone, Debug)]
pub struct AccuracyRow {
    /// Degree, grid and direction of the row.
    pub p: usize,
    /// See `p`.
    pub n: usize,
    /// See `p`.
    pub direction: Direction,
    /// The path, or "product" for the host's f64 sum.
    pub path: String,
    /// Against the double-double DFT.
    pub vs_dd: Option<RingError>,
    /// Against the f64 product on the same grid.
    pub vs_product: Option<RingError>,
    /// Why a path did not run, or that its output was not finite; else empty.
    pub note: String,
}

/// The header of the accuracy table.
pub const ACCURACY_HEADER: &str = "| p | N | direction | path | rel ℓ2 vs dd | rel ∞ vs dd | rel ℓ2 vs product | rel ∞ vs product | note |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- |";

fn e(x: f64) -> String {
    format!("{x:.2e}")
}

impl AccuracyRow {
    /// The row as a Markdown table row under [`ACCURACY_HEADER`].
    pub fn markdown(&self) -> String {
        let pair = |r: Option<RingError>| match r {
            Some(r) => (e(r.rel_l2), e(r.rel_inf)),
            None => ("–".into(), "–".into()),
        };
        let (a, b) = pair(self.vs_dd);
        let (c, d) = pair(self.vs_product);
        format!(
            "| {} | {} | {} | {} | {a} | {b} | {c} | {d} | {} |",
            self.p,
            self.n,
            self.direction.name(),
            self.path,
            self.note
        )
    }
}

/// The accuracy of every path on (p, n, direction) over `base` rings: the host product
/// against the double-double DFT, then each device path against both.
pub fn accuracy(
    client: &Client,
    paths: &[Path],
    (p, n): (usize, usize),
    direction: Direction,
    base: usize,
    seed: u64,
) -> Vec<AccuracyRow> {
    let (in_len, out_len) = direction.lengths(p, n);
    let (in_re, in_im) = base_input(direction, p, n, base, seed);
    let w = twiddles_dd(n);
    let (wc, ws) = twiddles_f64(n);
    let refs: Vec<(Vec<Dd>, Vec<Dd>)> = (0..base)
        .into_par_iter()
        .map(|r| {
            let s = r * in_len..(r + 1) * in_len;
            dft_dd(direction, p, n, &w, (&in_re[s.clone()], &in_im[s]))
        })
        .collect();
    let product: Rings = (0..base)
        .into_par_iter()
        .map(|r| {
            let s = r * in_len..(r + 1) * in_len;
            let mut o = (vec![0.0; out_len], vec![0.0; out_len]);
            dft_f64(
                direction,
                p,
                n,
                (&wc, &ws),
                (&in_re[s.clone()], &in_im[s]),
                (&mut o.0, &mut o.1),
            );
            o
        })
        .collect();
    let against = |outs: &Rings| {
        let mut dd = RingError::default();
        let mut prod = RingError::default();
        for (r, (re, im)) in outs.iter().enumerate() {
            dd = dd.max(ring_error_dd(re, im, &refs[r].0, &refs[r].1));
            prod = prod.max(ring_error_f64(re, im, &product[r].0, &product[r].1));
        }
        (dd, prod)
    };
    let mut rows = vec![AccuracyRow {
        p,
        n,
        direction,
        path: "product (host f64 sum)".into(),
        vs_dd: Some(against(&product).0),
        vs_product: None,
        note: format!("{base} rings"),
    }];
    for &path in paths {
        if !applies(client, path, n) {
            continue;
        }
        let outcome = Prepared::new(client, path, direction, (p, n, base), (&in_re, &in_im))
            .and_then(|prep| {
                prep.launch(client)?;
                sync(client)?;
                let idx: Vec<usize> = (0..base).collect();
                prep.read_rings(client, &idx)
            });
        rows.push(match outcome {
            Ok(outs) => {
                let finite = outs
                    .iter()
                    .all(|(re, im)| re.iter().chain(im).all(|x| x.is_finite()));
                let (dd, prod) = against(&outs);
                AccuracyRow {
                    p,
                    n,
                    direction,
                    path: path.name().into(),
                    vs_dd: Some(dd),
                    vs_product: Some(prod),
                    note: if finite {
                        String::new()
                    } else {
                        "non-finite".into()
                    },
                }
            }
            Err(err) => AccuracyRow {
                p,
                n,
                direction,
                path: path.name().into(),
                vs_dd: None,
                vs_product: None,
                note: format!("not run: {}", err.lines().next().unwrap_or("")),
            },
        });
    }
    rows
}

/// The header of the times table.
pub const TIMES_HEADER: &str = "| p | N host | N pow2 | batch | share | direction | rings | path | grid | median µs | ns per ring | launches × samples | first launch s | device MB | note |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |";

/// Random inputs for timing: `count` base rings of the direction's input length.
pub fn timing_input(
    direction: Direction,
    p: usize,
    n: usize,
    count: usize,
) -> (Vec<f64>, Vec<f64>) {
    let (in_len, _) = direction.lengths(p, n);
    let mut rng = Rng::new(17 + p as u64 * 1009 + n as u64);
    let re = (0..count * in_len).map(|_| rng.uniform()).collect();
    let im = (0..count * in_len).map(|_| rng.uniform()).collect();
    (re, im)
}

/// Times one path on one case and direction at grid `n` (rings capped at `cap`), as a row.
pub fn time_row(
    client: &Client,
    case: &Case,
    direction: Direction,
    path: Path,
    n: usize,
    cap: usize,
    settings: Settings,
) -> String {
    let full = match direction {
        Direction::Synthesis => case.synthesis_rings,
        Direction::Analysis => case.analysis_rings,
    };
    let rings = full.min(cap);
    let grid = if n == case.n_host { "host" } else { "pow2" };
    let lead = format!(
        "| {} | {} | {} | {} | {:.4} | {} | {} | {} | {} {} |",
        case.p,
        case.n_host,
        case.n_pow2(),
        case.batch,
        case.share,
        direction.name(),
        rings,
        path.name(),
        grid,
        n
    );
    let capped = if rings < full {
        format!("capped from {full} rings")
    } else {
        String::new()
    };
    let base = 64.min(rings);
    let (re, im) = timing_input(direction, case.p, n, base);
    let outcome = Prepared::new(client, path, direction, (case.p, n, rings), (&re, &im))
        .and_then(|prep| time(client, &prep, settings).map(|t| (t, prep.bytes())));
    match outcome {
        Ok((t, bytes)) => format!(
            "{lead} {:.1} | {:.2} | {} × {} | {:.3} | {:.1} | {capped} |",
            t.median.as_secs_f64() * 1e6,
            t.median.as_secs_f64() * 1e9 / rings as f64,
            t.launches,
            t.samples,
            t.first.as_secs_f64(),
            bytes as f64 / 1e6
        ),
        Err(err) => format!(
            "{lead} – | – | – | – | – | not run: {} {capped} |",
            err.lines().next().unwrap_or("").replace('|', "/")
        ),
    }
}
