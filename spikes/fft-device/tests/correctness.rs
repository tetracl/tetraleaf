//! The spike's correctness checks (plan `docs/helmholtz/tasks/CH0.5.md`, "Tests that prove
//! it"): the host references, then every device path on the CPU runtime (and on CUDA, by hand
//! on locust, in the ignored test).

use cubecl::prelude::*;
use tetraleaf_spike_fft_device::cases::{cases, census_dir, census_rows};
use tetraleaf_spike_fft_device::device::{Path, Prepared, applies, sync};
use tetraleaf_spike_fft_device::host::{
    Direction, base_input, dft_dd, dft_f64, ring_error_dd, slot, twiddles_dd, twiddles_f64,
};
use tetraleaf_spike_fft_device::run::{DIRECTIONS, accuracy};
use tetraleaf_spike_truncation::real::{Dd, Real};

#[test]
fn census_cases_cover_64_to_1024() {
    let rows = census_rows(&census_dir());
    assert!(rows.len() > 500, "{} census rows", rows.len());
    let cases = cases(&rows);
    let pow2: std::collections::BTreeSet<usize> = cases.iter().map(|c| c.n_pow2()).collect();
    assert_eq!(
        pow2.into_iter().collect::<Vec<_>>(),
        vec![64, 128, 256, 512, 1024]
    );
    let share: f64 = cases
        .iter()
        .filter(|c| c.batch == "largest")
        .map(|c| c.share)
        .sum();
    assert!((share - 1.0).abs() < 1e-12, "shares sum to {share}");
    for c in &cases {
        assert!(c.n_host >= 4 * (c.p + 1) - 3, "{c:?}");
    }
}

#[test]
fn double_double_twiddles() {
    for n in [64, 72, 1024] {
        let w = twiddles_dd(n);
        for (c, s) in &w {
            let one = *c * *c + *s * *s - Dd::ONE;
            assert!(one.to_f64().abs() < 1e-30, "n = {n}: |w|² − 1 = {one:?}");
        }
        assert_eq!(w[0].0.to_f64(), 1.0);
        assert_eq!(w[0].1.to_f64(), 0.0);
        if n % 4 == 0 {
            assert!(w[n / 4].0.to_f64().abs() < 1e-31);
            assert_eq!(w[n / 4].1.to_f64(), 1.0);
        }
    }
}

#[test]
fn f64_sum_against_double_double() {
    for (p, n) in [(15, 64), (17, 72), (31, 128), (249, 1024)] {
        let (wc, ws) = twiddles_f64(n);
        let w = twiddles_dd(n);
        for direction in DIRECTIONS {
            let (in_len, out_len) = direction.lengths(p, n);
            let (re, im) = base_input(direction, p, n, 2, 5);
            for r in 0..2 {
                let s = r * in_len..(r + 1) * in_len;
                let (dr, di) = dft_dd(direction, p, n, &w, (&re[s.clone()], &im[s.clone()]));
                let mut o = (vec![0.0; out_len], vec![0.0; out_len]);
                dft_f64(
                    direction,
                    p,
                    n,
                    (&wc, &ws),
                    (&re[s.clone()], &im[s]),
                    (&mut o.0, &mut o.1),
                );
                let err = ring_error_dd(&o.0, &o.1, &dr, &di);
                assert!(err.rel_l2 < 1e-13, "{direction:?} p {p} n {n}: {err:?}");
            }
        }
    }
}

/// The per-path bounds of the device tests: every path within 10⁻¹³ of the double-double DFT
/// but cubek-fft as shipped, whose f64 error is the spike's finding (asserted below 10⁻⁵ and
/// finite only).
fn bound(path: Path) -> f64 {
    if path == Path::FftShipped {
        1e-5
    } else {
        1e-13
    }
}

fn device_paths(client: &Client, label: &str, cases: &[(usize, usize)], rings: usize) {
    let mut ran = Vec::new();
    for &(p, n_host) in cases {
        let mut grids = vec![n_host, n_host.next_power_of_two()];
        grids.dedup();
        for n in grids {
            for direction in DIRECTIONS {
                for row in accuracy(client, &Path::ALL, (p, n), direction, rings, 11) {
                    println!("[{label}] {}", row.markdown());
                    if row.path.starts_with("product") {
                        assert!(row.vs_dd.unwrap().rel_l2 < 1e-13);
                        continue;
                    }
                    let path = Path::from_name(&row.path).unwrap();
                    let err = row.vs_dd.unwrap_or_else(|| {
                        panic!("[{label}] {} did not run: {}", row.path, row.note)
                    });
                    assert!(row.note.is_empty(), "[{label}] {}", row.markdown());
                    assert!(err.rel_l2 < bound(path), "[{label}] {}", row.markdown());
                    ran.push(path);
                }
            }
        }
    }
    for path in Path::ALL {
        assert!(ran.contains(&path), "[{label}] {} never ran", path.name());
    }
}

/// Scatter and gather against host loops, bit for bit, and a round trip.
fn scatter_gather_round_trip(client: &Client, p: usize, n: usize) {
    let rings = 5;
    let k = 2 * p + 1;
    let (re, im) = base_input(Direction::Synthesis, p, n, rings, 3);
    let syn = Prepared::new(
        client,
        Path::FftTable,
        Direction::Synthesis,
        (p, n, rings),
        (&re, &im),
    )
    .unwrap();
    syn.launch(client).unwrap();
    sync(client).unwrap();
    let (mid_re, mid_im) = syn.read_middle(client).unwrap();
    let mut want_re = vec![0.0; rings * n];
    let mut want_im = vec![0.0; rings * n];
    for r in 0..rings {
        for kk in 0..k {
            want_re[r * n + slot(p, n, kk)] = re[r * k + kk];
            want_im[r * n + slot(p, n, kk)] = im[r * k + kk];
        }
    }
    assert_eq!(mid_re, want_re);
    assert_eq!(mid_im, want_im);

    // Analysis of the synthesis's samples, divided by n, returns the modes.
    let samples = syn
        .read_rings(client, &(0..rings).collect::<Vec<_>>())
        .unwrap();
    let (s_re, s_im): (Vec<f64>, Vec<f64>) = (
        samples.iter().flat_map(|s| s.0.clone()).collect(),
        samples.iter().flat_map(|s| s.1.clone()).collect(),
    );
    let ana = Prepared::new(
        client,
        Path::FftTable,
        Direction::Analysis,
        (p, n, rings),
        (&s_re, &s_im),
    )
    .unwrap();
    ana.launch(client).unwrap();
    sync(client).unwrap();
    let (spec_re, spec_im) = ana.read_middle(client).unwrap();
    let modes = ana
        .read_rings(client, &(0..rings).collect::<Vec<_>>())
        .unwrap();
    for (r, (mr, mi)) in modes.iter().enumerate() {
        for kk in 0..k {
            let s = r * n + slot(p, n, kk);
            assert_eq!(mr[kk].to_bits(), spec_re[s].to_bits());
            assert_eq!(mi[kk].to_bits(), spec_im[s].to_bits());
            let (a, b) = (mr[kk] / n as f64, mi[kk] / n as f64);
            assert!((a - re[r * k + kk]).abs() < 1e-13 && (b - im[r * k + kk]).abs() < 1e-13);
        }
    }
}

#[cfg(feature = "cpu")]
#[test]
fn device_paths_on_the_cpu_runtime() {
    use cubecl::{Device, device::CpuDevice};
    let client = Device::Cpu(CpuDevice).client();
    let hw = &client.properties().hardware;
    println!(
        "CPU runtime: shared memory {} B, units {}",
        hw.max_shared_memory_size, hw.max_units_per_cube
    );
    assert!(applies(&client, Path::FftTable, 64));
    device_paths(&client, "cpu", &[(7, 36), (17, 72)], 8);
    scatter_gather_round_trip(&client, 7, 64);
}

#[cfg(feature = "cuda")]
#[test]
#[ignore = "CUDA: run by hand on locust"]
fn device_paths_on_cuda() {
    use cubecl::{Device, device::CudaDevice};
    let client = Device::Cuda(CudaDevice::default()).client();
    device_paths(
        &client,
        "cuda",
        &[
            (7, 36),
            (17, 72),
            (31, 128),
            (65, 264),
            (129, 520),
            (249, 1000),
        ],
        16,
    );
    scatter_gather_round_trip(&client, 7, 64);
    scatter_gather_round_trip(&client, 249, 1024);
}
