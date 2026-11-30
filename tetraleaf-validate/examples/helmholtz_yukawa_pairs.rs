//! Yukawa's truncation per pair in the near field's scale (Helmholtz CH2.3d1;
//! `tetraleaf_validate::helmholtz_yukawa_pairs`, docs/helmholtz/tasks/CH2.3d1.md): per chain and
//! κ a, the largest errors over the V classes, placements and draws at consecutive degrees, until
//! the near errors meet half the smallest ε at three degrees in a row; then per ε the smallest
//! degree meeting ε/2 in the module's three scales (near, kernel and the pair's own field, S7's
//! norm; – where the curve did not meet it), beside the default rule's plateau. Prints Markdown,
//! and a line per (chain, κ a, ε) for the fit:
//!
//! ```text
//! pair: <chain> <κ a> <ε> <p near> <p kernel> <p own> <plateau>
//! ```
//!
//! MPI-free. Options: `--ka x,…` (default 10⁻³, 0.01, 0.1, 0.3, 1, 2, 3, 4, 6, 8, 12, 16, 24,
//! 32), `--eps e,…` (default 10⁻³ … 10⁻⁸ by decades), `--chain c1,c2`, `--max-degree p` (default
//! 60), `--threads t` (the κ a run in parallel; default 1):
//!
//! ```text
//! cargo run --release -p tetraleaf-validate --example helmholtz_yukawa_pairs -- --threads 6
//! ```

use tetraleaf_exec::helmholtz::DegreeRule;
use tetraleaf_validate::helmholtz_calibration::Curve;
use tetraleaf_validate::helmholtz_yukawa_pairs::{Chain, curves, pairs};

/// Parses a comma-separated list.
fn list<T: std::str::FromStr>(value: &str) -> Option<Vec<T>> {
    value.split(',').map(|v| v.parse().ok()).collect()
}

/// A degree, `–` where the curve never met the target.
fn shown(degree: Option<usize>) -> String {
    degree.map_or("–".into(), |p| p.to_string())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = || -> ! {
        eprintln!(
            "usage: helmholtz_yukawa_pairs [--ka x,…] [--eps e,…] [--chain c1,c2] \
             [--max-degree p] [--threads t]; got {args:?}"
        );
        std::process::exit(2);
    };
    let mut kas: Vec<f64> = vec![
        1e-3, 0.01, 0.1, 0.3, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0,
    ];
    let mut epsilons: Vec<f64> = (3..=8).map(|d| 10f64.powi(-d)).collect();
    let mut chains = vec![Chain::C1, Chain::C2];
    let mut max_degree = 60;
    let mut threads = 1usize;
    for pair in args.chunks(2) {
        let [flag, value] = pair else { usage() };
        let ok = match flag.as_str() {
            "--ka" => list(value).map(|v| kas = v).is_some(),
            "--eps" => list(value).map(|v| epsilons = v).is_some(),
            "--chain" => value
                .split(',')
                .map(Chain::from_name)
                .collect::<Option<Vec<_>>>()
                .map(|v| chains = v)
                .is_some(),
            "--max-degree" => value.parse().map(|v| max_degree = v).is_ok(),
            "--threads" => value.parse().map(|v| threads = v).is_ok(),
            _ => false,
        };
        if !ok {
            usage();
        }
    }
    if kas.is_empty()
        || !kas.iter().all(|&x| x.is_finite() && x > 0.0)
        || epsilons.is_empty()
        || !epsilons.iter().all(|&e| e > 0.0 && e < 1.0)
        || chains.is_empty()
        || threads == 0
    {
        usage();
    }
    let goal = epsilons.iter().copied().fold(f64::INFINITY, f64::min) / 2.0;
    let rule = DegreeRule::CALIBRATED;
    println!("# Yukawa's truncation per pair (Helmholtz CH2.3d1)");
    println!();
    println!(
        "The largest errors over the 16 V classes, two placements and two draws, in three \
         scales (the module documentation): near (the same sources' field at the targets moved \
         into the face-adjacent box), kernel (√n_t ‖q‖₂ times the kernel at a box width) and own \
         (the pair's own field, S7's norm); the smallest degree meeting ε/2 at three degrees in a \
         row (– if not met by degree {max_degree}); the plateau of the default rule beside it."
    );
    for &chain in &chains {
        let mut results: Vec<(f64, [Curve; 3])> = Vec::new();
        for batch in kas.chunks(threads) {
            let done: Vec<(f64, [Curve; 3])> = std::thread::scope(|scope| {
                let handles: Vec<_> = batch
                    .iter()
                    .map(|&ka| {
                        scope.spawn(move || (ka, curves(&pairs(ka, chain), goal, max_degree)))
                    })
                    .collect();
                handles
                    .into_iter()
                    .map(|h| h.join().expect("a κ a's curves"))
                    .collect()
            });
            results.extend(done);
        }
        println!();
        println!("## Chain {}", chain.name());
        println!();
        println!("| κ a | ε | plateau | p near | p kernel | p own | near φ, ∇φ at p near |");
        println!("| ---: | --- | ---: | ---: | ---: | ---: | --- |");
        for (ka, [near, kernel, own]) in &results {
            for &epsilon in &epsilons {
                let p = near.smallest_degree(epsilon / 2.0);
                let errors = p.map_or("–".into(), |p| {
                    let e = near.errors[p - near.first];
                    format!("{:.2e}, {:.2e}", e[0], e[1])
                });
                println!(
                    "| {ka} | {epsilon:e} | {} | {} | {} | {} | {errors} |",
                    rule.plateau(epsilon),
                    shown(p),
                    shown(kernel.smallest_degree(epsilon / 2.0)),
                    shown(own.smallest_degree(epsilon / 2.0)),
                );
            }
        }
        println!();
        for (ka, [near, kernel, own]) in &results {
            for &epsilon in &epsilons {
                if let Some(p) = near.smallest_degree(epsilon / 2.0) {
                    println!(
                        "pair: {} {ka} {epsilon:e} {p} {} {} {}",
                        chain.name(),
                        shown(kernel.smallest_degree(epsilon / 2.0)),
                        shown(own.smallest_degree(epsilon / 2.0)),
                        rule.plateau(epsilon)
                    );
                }
            }
        }
        // The curves themselves, for the report: the near errors against p.
        println!();
        println!("### Curves (near φ, ∇φ by degree)");
        for (ka, [near, _, _]) in &results {
            let row: Vec<String> = near
                .errors
                .iter()
                .enumerate()
                .map(|(i, e)| format!("{}:{:.1e}/{:.1e}", near.first + i, e[0], e[1]))
                .collect();
            println!();
            println!("- κ a = {ka}: {}", row.join(" "));
        }
    }
}
