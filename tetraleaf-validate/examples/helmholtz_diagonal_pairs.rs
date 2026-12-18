//! The diagonal form's rounding per pair under damping, in the input-relative measure (Helmholtz
//! CH5.1c1; `tetraleaf_validate::helmholtz_diagonal_pairs`, docs/helmholtz/tasks/CH5.1c1.md): per
//! unit (k a, η, p) of the sets, per build of the transfer functions and placement, the 34 classes'
//! errors and the parts of their bound, for `tools/helmholtz/tasks/ch5-1c1-tables.py` to fit the damping
//! factor. Prints Markdown: the units with their origins, then one row per (unit, build, placement,
//! class):
//!
//! ```text
//! | unit | build | placement | class | t | term | floor | x_t | x_a | per pair | input | extended |
//! ```
//!
//! t = |t| in half-widths, term = E′ − C₀ u (the Hankel term without the damping factor), floor = C₀ u,
//! x_t = Im(k̂)|t|, x_a = Im(k̂) 2a, per pair and input the module's measures, extended `yes` where the
//! input-relative error was read against the chain in double-double. A row whose term or errors are
//! not finite is printed as it is and counted in a line `non-finite: n` at the end.
//!
//! MPI-free. Options: `--sets s6,w1` (default both), `--builds direct,interpolated` (default both),
//! `--placements uniform,far` (default both), `--max-degree p` (only the units of degree ≤ p; default
//! all), `--threads t` (units run in parallel, the largest degree first; default the machine's):
//!
//! ```text
//! cargo run --release -p tetraleaf-validate --example helmholtz_diagonal_pairs -- --threads 40
//! ```

use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use tetraleaf_exec::helmholtz::TransferBuild;
use tetraleaf_validate::bench::{cores, cpu_model};
use tetraleaf_validate::helmholtz_diagonal_pairs::{PairRow, Placement, Set, Unit, measure, units};

/// One unit's measured rows, by build, placement and class.
type UnitRows = Vec<(TransferBuild, Placement, PairRow)>;

/// Parses a comma-separated list by `f`.
fn list<T>(value: &str, f: impl Fn(&str) -> Option<T>) -> Option<Vec<T>> {
    value.split(',').map(f).collect()
}

/// A unit's seed, from its identity alone (not its place in the list).
fn seed(unit: &Unit) -> u64 {
    (unit.p as u64) * 1_000_003 + (unit.ka * 1e6).round() as u64 * 7 + (unit.eta * 1e6) as u64
}

fn build_name(build: TransferBuild) -> &'static str {
    match build {
        TransferBuild::Direct => "direct",
        TransferBuild::Interpolated => "interpolated",
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = || -> ! {
        eprintln!(
            "usage: helmholtz_diagonal_pairs [--sets s6,w1] [--builds direct,interpolated] \
             [--placements uniform,far] [--max-degree p] [--threads t]; got {args:?}"
        );
        std::process::exit(2);
    };
    let mut sets = vec![Set::S6, Set::W1];
    let mut builds = vec![TransferBuild::Direct, TransferBuild::Interpolated];
    let mut placements = vec![Placement::Uniform, Placement::Far];
    let mut max_degree = usize::MAX;
    let mut threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let mut i = 0;
    while i < args.len() {
        let value = args
            .get(i + 1)
            .map(String::as_str)
            .unwrap_or_else(|| usage());
        match args[i].as_str() {
            "--sets" => {
                sets = list(value, |s| match s {
                    "s6" => Some(Set::S6),
                    "w1" => Some(Set::W1),
                    _ => None,
                })
                .unwrap_or_else(|| usage())
            }
            "--builds" => {
                builds = list(value, |s| match s {
                    "direct" => Some(TransferBuild::Direct),
                    "interpolated" => Some(TransferBuild::Interpolated),
                    _ => None,
                })
                .unwrap_or_else(|| usage())
            }
            "--placements" => {
                placements = list(value, |s| match s {
                    "uniform" => Some(Placement::Uniform),
                    "far" => Some(Placement::Far),
                    _ => None,
                })
                .unwrap_or_else(|| usage())
            }
            "--max-degree" => max_degree = value.parse().unwrap_or_else(|_| usage()),
            "--threads" => {
                threads = value
                    .parse()
                    .ok()
                    .filter(|&t| t > 0)
                    .unwrap_or_else(|| usage())
            }
            _ => usage(),
        }
        i += 2;
    }

    let all: Vec<_> = units(&sets)
        .into_iter()
        .filter(|(u, _)| u.p <= max_degree)
        .collect();
    // The largest degree first, so that the long units start early.
    let mut order: Vec<usize> = (0..all.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(all[i].0.p));
    let start = Instant::now();
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<UnitRows>>> = Mutex::new(vec![None; all.len()]);
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                loop {
                    let n = next.fetch_add(1, Ordering::Relaxed);
                    let Some(&i) = order.get(n) else { break };
                    let unit = all[i].0;
                    let rows = measure(unit, &builds, &placements, seed(&unit));
                    results.lock().unwrap()[i] = Some(rows);
                    let d = done.fetch_add(1, Ordering::Relaxed) + 1;
                    eprintln!(
                        "helmholtz_diagonal_pairs: {d}/{} units (k a {:.2}, η {}, p {}), {:.0} s",
                        all.len(),
                        unit.ka,
                        unit.eta,
                        unit.p,
                        start.elapsed().as_secs_f64()
                    );
                }
            });
        }
    });
    let results = results.into_inner().unwrap();

    println!("# The diagonal form's rounding per pair under damping (Helmholtz CH5.1c1)");
    println!();
    println!(
        "Machine: {} ({} cores), {threads} threads, {:.0} s. Sets: {}. Builds: {}. Placements: {}. \
         Units: {}.",
        cpu_model(),
        cores(),
        start.elapsed().as_secs_f64(),
        sets.iter().map(|s| s.name()).collect::<Vec<_>>().join(", "),
        builds
            .iter()
            .map(|&b| build_name(b))
            .collect::<Vec<_>>()
            .join(", "),
        placements
            .iter()
            .map(|p| p.name())
            .collect::<Vec<_>>()
            .join(", "),
        all.len()
    );
    println!();
    println!("## Units");
    println!();
    println!("| unit | k a | η | p | origins |");
    println!("| ---: | ---: | ---: | ---: | --- |");
    for (i, (unit, origins)) in all.iter().enumerate() {
        println!(
            "| {i} | {:.6} | {} | {} | {} |",
            unit.ka,
            unit.eta,
            unit.p,
            origins
                .iter()
                .map(|o| o.label())
                .collect::<Vec<_>>()
                .join(" ")
        );
    }
    println!();
    println!("## Rows");
    println!();
    println!(
        "| unit | build | placement | class | t | term | floor | x_t | x_a | per pair | input | extended |"
    );
    println!("| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |");
    let mut non_finite = 0;
    for (i, rows) in results.iter().enumerate() {
        for (build, placement, r) in rows.as_deref().unwrap_or_default() {
            if ![r.term, r.per_pair, r.input].iter().all(|v| v.is_finite()) {
                non_finite += 1;
            }
            println!(
                "| {i} | {} | {} | {} | {:.6} | {:.6e} | {:.6e} | {:.6} | {:.6} | {:.4e} | {:.4e} | {} |",
                build_name(*build),
                placement.name(),
                r.class,
                r.distance,
                r.term,
                r.floor,
                r.x_distance,
                r.x_radii,
                r.per_pair,
                r.input,
                if r.extended { "yes" } else { "no" }
            );
        }
    }
    println!();
    println!("non-finite: {non_finite}");
}
