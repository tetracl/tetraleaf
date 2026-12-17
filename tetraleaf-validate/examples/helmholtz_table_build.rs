//! The build of one level's M2L tables per family, at one thread (Helmholtz CH4.7b1b;
//! `docs/helmholtz/tasks/CH4.7b1b.md`): the points that `tetraleaf_exec::helmholtz::TableBuildCosts`
//! is fitted on and checked against. MPI-free; prints one Markdown row on stdout per launch (and
//! the header first with `--header`), one point per launch.
//!
//! A three-level operator on the unit cube, real k = k̂ / r₂ (r₂ = 1/8, level 2's half-width), so
//! that level 2, the one level with M2L, has box wavenumber k̂ in its units and κ = 2 k̂; its degree
//! the default rule's at x = k̂ √3 and `--eps` (`tetraleaf_exec::helmholtz::rules::degree`), or
//! `--degree`'s; levels 0 and 1 at the same degree (with `--max-degree` no build above it: the row
//! says "none"). The family of `--family`:
//!
//! - `rcr`: RCR's M2L tables and stored y-blocks of level 2 alone
//!   (`tetraleaf_tables::helmholtz::HelmholtzTables::build` with no translations, the default
//!   block budget);
//! - `batched`: the operator under `HelmholtzM2l::Batched` (its matrices, their own f64 RCR M2L
//!   tables included);
//! - `waves`: the operator under `HelmholtzM2l::PlaneWave` at the tolerance ε (the precision rule's
//!   iprec), the tables' build with their quadrature; then `Quadrature::new` at the level's κ and
//!   precision, timed apart (its α and Fourier counts, node by node);
//! - `diagonal`: the operator under Rotation with `HelmholtzDiagonal::Tolerance(ε)` and the default
//!   (interpolated) build, the transfer functions of the bound's classes and the conversions.
//!
//! The operator builds on one thread (no pool: `Serial` parts), so `LevelBuild::seconds` is the
//! wall time of the family's parts; the row also gives the wall time of the whole build call. Columns:
//! family, k̂, κ, p (the family's degree as built: the waves' p_w), iprec, waves per direction,
//! classes, seconds, wall seconds, quadrature seconds (waves only), MB. A family that builds no table
//! on level 2 (the waves outside the quadratures' tables, no class passing the diagonal bound)
//! prints its row with 0 seconds and "none".
//!
//! ```text
//! OPENBLAS_NUM_THREADS=1 cargo run --release -p tetraleaf-validate --example helmholtz_table_build \
//!     -- --family waves --k-hat 4 --eps 1e-6 --header
//! ```
//!
//! Timings are wall times on this machine, reported and never asserted.

use std::process::ExitCode;
use std::time::Instant;

use tetraleaf_exec::geometry::Domain;
use tetraleaf_exec::helmholtz::rules::{DEFAULT_DENSE_BUDGET, DEFAULT_DIAGONAL_BUILD, degree};
use tetraleaf_exec::helmholtz::{
    ChargeKind, Densities, HelmholtzDiagonal, HelmholtzM2l, HelmholtzOperator, Unbuilt, Wavenumber,
};
use tetraleaf_math::Complex;
use tetraleaf_octree::PhysicalBox;
use tetraleaf_tables::helmholtz::plane_wave::Quadrature;
use tetraleaf_tables::helmholtz::{DEFAULT_BLOCK_BUDGET, HelmholtzTables, TableChoice};
use tetraleaf_tables::parts::Serial;

/// Level 2's half-width in the unit cube.
const R2: f64 = 0.125;

struct Args {
    family: String,
    k_hat: f64,
    eps: f64,
    degree: Option<usize>,
    max_degree: Option<usize>,
    header: bool,
}

fn parse() -> Result<Args, String> {
    let mut args = Args {
        family: String::new(),
        k_hat: 0.0,
        eps: 0.0,
        degree: None,
        max_degree: None,
        header: false,
    };
    let mut it = std::env::args().skip(1);
    while let Some(flag) = it.next() {
        let mut value = || it.next().ok_or(format!("{flag} takes a value"));
        match flag.as_str() {
            "--family" => args.family = value()?,
            "--k-hat" => args.k_hat = value()?.parse().map_err(|e| format!("--k-hat: {e}"))?,
            "--eps" => args.eps = value()?.parse().map_err(|e| format!("--eps: {e}"))?,
            "--degree" => {
                args.degree = Some(value()?.parse().map_err(|e| format!("--degree: {e}"))?)
            }
            "--max-degree" => {
                args.max_degree = Some(value()?.parse().map_err(|e| format!("--max-degree: {e}"))?)
            }
            "--header" => args.header = true,
            _ => return Err(format!("unknown option {flag}")),
        }
    }
    if !["rcr", "batched", "waves", "diagonal"].contains(&args.family.as_str()) {
        return Err("--family rcr|batched|waves|diagonal".into());
    }
    if !(args.k_hat > 0.0 && args.eps > 0.0 && args.eps < 1.0) {
        return Err("--k-hat > 0 and 0 < --eps < 1 are required".into());
    }
    Ok(args)
}

/// One point's measurement.
#[derive(Default)]
struct Point {
    p: usize,
    iprec: Option<usize>,
    waves: usize,
    classes: usize,
    seconds: f64,
    wall: f64,
    quadrature: Option<f64>,
    bytes: usize,
}

fn measure(args: &Args) -> Point {
    let k = Wavenumber::new(args.k_hat / R2, 0.0).expect("a real wavenumber");
    let p = args
        .degree
        .unwrap_or_else(|| degree(&k, 3f64.sqrt() * R2, args.eps));
    let degrees = [p, p, p];
    if args.max_degree.is_some_and(|max| p > max) {
        // Above the sweep's ceiling (Batched's matrices grow as p⁴): no build.
        return Point {
            p,
            ..Point::default()
        };
    }
    if args.family == "rcr" {
        let k_root = Complex::new(args.k_hat * 4.0, 0.0);
        let level = [false, false, true];
        let choice = TableChoice {
            translations: false,
            m2l_levels: Some(&level),
            block_levels: Some(&level),
            ..TableChoice::new(DEFAULT_BLOCK_BUDGET)
        };
        let clock = Instant::now();
        let tables = HelmholtzTables::<f64>::build(k_root, &degrees, &choice, &Serial, None);
        let wall = clock.elapsed().as_secs_f64();
        let built = &tables.build_report().levels[2];
        return Point {
            p,
            seconds: built.seconds.as_secs_f64(),
            wall,
            bytes: built.bytes,
            ..Point::default()
        };
    }
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
        .expect("the unit cube is a domain");
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let unbuilt: HelmholtzOperator<f64, Unbuilt> = HelmholtzOperator::unbuilt(
        k,
        densities,
        &domain,
        &degrees,
        false,
        8,
        DEFAULT_BLOCK_BUDGET,
    )
    .expect("an operator of three levels");
    let unbuilt = match args.family.as_str() {
        "batched" => unbuilt.with_m2l(HelmholtzM2l::Batched, DEFAULT_DENSE_BUDGET),
        "waves" => unbuilt
            .with_m2l(HelmholtzM2l::PlaneWave, DEFAULT_DENSE_BUDGET)
            .with_plane_wave_tolerance(Some(args.eps)),
        _ => unbuilt
            .with_diagonal_build(DEFAULT_DIAGONAL_BUILD)
            .with_diagonal(HelmholtzDiagonal::Tolerance(args.eps)),
    };
    let clock = Instant::now();
    let op = unbuilt.build_tables();
    let wall = clock.elapsed().as_secs_f64();
    let report = match args.family.as_str() {
        "batched" => op.matrix_table_build(),
        "waves" => op.plane_wave_table_build(),
        _ => op.diagonal_table_build(),
    };
    let built = report.levels.get(2).cloned().unwrap_or_default();
    let mut point = Point {
        p: op.degree(2),
        seconds: built.seconds.as_secs_f64(),
        wall,
        bytes: built.bytes,
        ..Point::default()
    };
    match args.family.as_str() {
        "waves" => {
            if let Some(precision) = op.plane_wave_precision(2) {
                point.iprec = Some(precision.iprec());
                point.waves = op.plane_wave_waves(2);
                let kappa = Complex::new(2.0 * args.k_hat, 0.0);
                let clock = Instant::now();
                let quadrature = Quadrature::new(kappa, precision).expect("the level's quadrature");
                point.quadrature = Some(clock.elapsed().as_secs_f64());
                assert_eq!(quadrature.wave_count(), point.waves, "the level's waves");
            }
        }
        "diagonal" => point.classes = op.diagonal_classes(2).map_or(0, |c| c.len()),
        _ => {}
    }
    point
}

fn main() -> ExitCode {
    let args = match parse() {
        Ok(args) => args,
        Err(error) => {
            eprintln!("helmholtz_table_build: {error}");
            return ExitCode::FAILURE;
        }
    };
    let point = measure(&args);
    if args.header {
        println!(
            "| family | k̂ | κ | ε | p | iprec | waves | classes | seconds | wall s | quadrature s | MB |"
        );
        println!(
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
        );
    }
    let none = point.seconds == 0.0 && point.bytes == 0;
    let cell = |v: Option<String>| v.unwrap_or_else(|| "–".into());
    println!(
        "| {} | {} | {} | {:e} | {} | {} | {} | {} | {} | {:.6e} | {} | {:.3} |",
        args.family,
        args.k_hat,
        2.0 * args.k_hat,
        args.eps,
        point.p,
        cell(point.iprec.map(|i| i.to_string())),
        point.waves,
        point.classes,
        if none {
            "none".into()
        } else {
            format!("{:.6e}", point.seconds)
        },
        point.wall,
        cell(point.quadrature.map(|q| format!("{q:.6e}"))),
        point.bytes as f64 / 1e6,
    );
    ExitCode::SUCCESS
}
