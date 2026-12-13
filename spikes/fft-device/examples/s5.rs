//! The spike's runs (Helmholtz CH0.5): Markdown tables on stdout.
//!
//! ```text
//! s5 cases                                   the cases from the census
//! s5 memory                                  the padding's bytes per census row
//! s5 accuracy --backend cpu|cuda [--base 64] [--paths a,b]
//! s5 times --backend cpu|cuda [--batches largest,smallest] [--cap-rings N] [--paths a,b]
//!          [--gemm-pow2] [--directions synthesis,analysis] [--n-max N]
//! ```

use cubecl::prelude::*;
use tetraleaf_spike_fft_device::cases::{cases, census_dir, census_rows};
use tetraleaf_spike_fft_device::device::{Path, Settings, applies};
use tetraleaf_spike_fft_device::host::Direction;
use tetraleaf_spike_fft_device::run::{
    ACCURACY_HEADER, DIRECTIONS, TIMES_HEADER, accuracy, time_row,
};

struct Options {
    backend: String,
    base: usize,
    paths: Vec<Path>,
    batches: Vec<String>,
    cap_rings: usize,
    gemm_pow2: bool,
    directions: Vec<Direction>,
    n_max: usize,
}

fn options(args: &[String]) -> Options {
    let mut o = Options {
        backend: "cpu".into(),
        base: 64,
        paths: Path::ALL.to_vec(),
        batches: vec!["largest".into(), "smallest".into()],
        cap_rings: usize::MAX,
        gemm_pow2: false,
        directions: DIRECTIONS.to_vec(),
        n_max: usize::MAX,
    };
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut value = || {
            it.next()
                .unwrap_or_else(|| panic!("{a} needs a value"))
                .clone()
        };
        match a.as_str() {
            "--backend" => o.backend = value(),
            "--base" => o.base = value().parse().unwrap(),
            "--paths" => {
                o.paths = value()
                    .split(',')
                    .map(|p| Path::from_name(p).unwrap_or_else(|| panic!("unknown path {p}")))
                    .collect()
            }
            "--batches" => o.batches = value().split(',').map(String::from).collect(),
            "--cap-rings" => o.cap_rings = value().parse().unwrap(),
            "--gemm-pow2" => o.gemm_pow2 = true,
            "--n-max" => o.n_max = value().parse().unwrap(),
            "--directions" => {
                o.directions = value()
                    .split(',')
                    .map(|d| match d {
                        "synthesis" => Direction::Synthesis,
                        "analysis" => Direction::Analysis,
                        _ => panic!("unknown direction {d}"),
                    })
                    .collect()
            }
            other => panic!("unknown option {other}"),
        }
    }
    o
}

fn client(backend: &str) -> Client {
    match backend {
        #[cfg(feature = "cpu")]
        "cpu" => {
            use cubecl::{Device, device::CpuDevice};
            Device::Cpu(CpuDevice).client()
        }
        #[cfg(feature = "cuda")]
        "cuda" => {
            use cubecl::{Device, device::CudaDevice};
            Device::Cuda(CudaDevice::default()).client()
        }
        other => panic!("backend {other} is not compiled in"),
    }
}

fn device_line(client: &Client, backend: &str) {
    let props = client.properties();
    println!(
        "Backend `{backend}`: shared memory {} B per cube, {} units per cube; the FFT variants up \
         to N = {}. cubek-fft 0.3.1, cubecl 0.11.4.\n",
        props.hardware.max_shared_memory_size,
        props.hardware.max_units_per_cube,
        tetraleaf_spike_fft_device::device::max_shared_n(client)
    );
}

fn main() {
    // The CPU runtime's default worker stack (as spikes/cubecl-gemm).
    if std::env::var_os("CUBECL_CPU_STACK_MB").is_none() {
        // SAFETY: no other thread exists yet, so nothing reads the environment concurrently.
        unsafe { std::env::set_var("CUBECL_CPU_STACK_MB", "1024") };
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let command = args.first().map(String::as_str).unwrap_or("cases");
    let o = options(&args[args.len().min(1)..]);
    let rows = census_rows(&census_dir());
    let all = cases(&rows);
    match command {
        "cases" => {
            println!(
                "| p | N host | N pow2 | batch | synthesis rings | analysis rings | share | census row |"
            );
            println!("| --- | --- | --- | --- | --- | --- | --- | --- |");
            for c in &all {
                println!(
                    "| {} | {} | {} | {} | {} | {} | {:.4} | {} |",
                    c.p,
                    c.n_host,
                    c.n_pow2(),
                    c.batch,
                    c.synthesis_rings,
                    c.analysis_rings,
                    c.share,
                    c.source
                );
            }
        }
        "memory" => {
            println!(
                "| class | workload | kD | ε | level | p | rings | N host | N pow2 | ratio | signatures host MB | signatures pow2 MB |"
            );
            println!("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |");
            for r in &rows {
                let n2 = r.n_host.next_power_of_two();
                let bytes = |n: usize| (r.sources + r.targets) * r.rings() * n * 16;
                println!(
                    "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {:.3} | {:.1} | {:.1} |",
                    r.class,
                    r.workload,
                    r.kd,
                    r.eps,
                    r.level,
                    r.p,
                    r.rings(),
                    r.n_host,
                    n2,
                    n2 as f64 / r.n_host as f64,
                    bytes(r.n_host) as f64 / 1e6,
                    bytes(n2) as f64 / 1e6
                );
            }
        }
        "accuracy" => {
            let client = client(&o.backend);
            device_line(&client, &o.backend);
            println!("{ACCURACY_HEADER}");
            let mut pairs: Vec<(usize, usize)> = all
                .iter()
                .filter(|c| c.n_host <= o.n_max)
                .map(|c| (c.p, c.n_host))
                .collect();
            pairs.dedup();
            for (p, n_host) in pairs {
                let mut grids = vec![n_host, n_host.next_power_of_two()];
                grids.dedup();
                for n in grids {
                    for &d in &o.directions {
                        for row in accuracy(&client, &o.paths, (p, n), d, o.base, 1 + p as u64) {
                            println!("{}", row.markdown());
                        }
                    }
                }
            }
        }
        "times" => {
            let client = client(&o.backend);
            device_line(&client, &o.backend);
            println!("{TIMES_HEADER}");
            let settings = Settings::default();
            for c in all
                .iter()
                .filter(|c| o.batches.iter().any(|b| b == c.batch) && c.n_host <= o.n_max)
            {
                for &d in &o.directions {
                    for &path in &o.paths {
                        let mut grids = Vec::new();
                        if path.is_gemm() {
                            grids.push(c.n_host);
                            if o.gemm_pow2 && c.batch == "largest" && c.n_pow2() != c.n_host {
                                grids.push(c.n_pow2());
                            }
                        } else {
                            grids.push(c.n_pow2());
                        }
                        for n in grids {
                            if !applies(&client, path, n) {
                                continue;
                            }
                            println!(
                                "{}",
                                time_row(&client, c, d, path, n, o.cap_rings, settings)
                            );
                        }
                    }
                }
            }
        }
        other => panic!("unknown command {other}"),
    }
}
