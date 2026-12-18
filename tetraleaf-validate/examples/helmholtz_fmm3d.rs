//! The Helmholtz FMM beside FMM3D's `hfmm3d` on the reference workloads (Helmholtz CH3.6;
//! docs/design/helmholtz-fmm-proposal.md §9.2, the H3 row). Prints Markdown on stdout.
//!
//! Three steps around `tools/fmm3d/driver.f90`'s `helmholtz` mode (`tools/fmm3d/run.sh
//! helmholtz` runs the first two and the driver; `tools/helmholtz/ch6-2d-runs.sh` the
//! first and the third):
//!
//! ```text
//! helmholtz_fmm3d problem CASE --out FILE
//! fmm3d_driver helmholtz FILE PREFIX K 0 1e-3,1e-6,1e-12 1 1      # FMM3D, FULL = 1
//! helmholtz_fmm3d compare CASE --eps 1e-3,1e-6 --fmm3d default=PREFIX \
//!     --reference 1e-12 [--problem FILE] [--threads t]
//! helmholtz_fmm3d errors CASE --eps 1e-3,1e-6 --fmm3d ps=PREFIX1,pw3=PREFIX2,… \
//!     [--problem FILE] [--threads t]
//! ```
//!
//! `problem` writes the case's points, its one charge vector and its sampled targets as
//! the driver's problem file. `compare` runs our FMM on the same case at each ε
//! (`Degrees::Tolerance`, the default rule) and measures it and FMM3D's output at the same
//! ε (`PREFIX-<ε>.out`, its seconds from the driver's log `PREFIX.log`) against the same
//! direct sum at the same sampled targets (`helmholtz_accuracy::Oracle`); with
//! `--reference e`, FMM3D at a tight eps from the first `--fmm3d` (`PREFIX-<e>.full.out`,
//! its errors at the samples from `PREFIX-<e>.out` printed), it also compares our output
//! and FMM3D's full outputs (`PREFIX-<ε>.full.out`) with it at every point: the relative
//! ℓ2 errors over all targets and the worst box of the FMM's deepest level, over ε and
//! over the ℓ2 error (how far one box stands out)
//! (`tetraleaf_validate::helmholtz_fmm3d`). `errors` (Helmholtz CH6.2d) measures FMM3D's
//! outputs alone, without our FMM: per token of `--eps` and run of `--fmm3d`, its errors at
//! the samples against the same direct sum, its seconds, and its errors over the first
//! run's at the same token (CH6.2d's scan: the first run FMM3D with every level on its
//! point-and-shoot M2L, the others one level each on plane waves). A full output's values
//! at the sampled targets must equal the sampled output's bit for bit, and with
//! `--problem` the file must be the case's byte for byte; anything else stops the run on
//! every rank before MPI's first collective.
//!
//! CASE is:
//!
//! - `--workload w`: `w1` (default), `w2`, `w3` (ten points per wavelength: 5·10⁸ points at
//!   kD = 500; §9.1's W3 of 10⁶ points is `w3:1000000`), `w3:<n>`,
//!   `w4-<cube|sphere|plummer|clusters>:<n>`;
//! - `--kd x`: Re kD (default 10); `--kim y`: Im kD (default 0);
//! - `--charges real|complex` (default complex), `--samples n` (default 1000);
//! - `--density random|planewave|constant` (Helmholtz CH4.4a; default `random`, §9.1's
//!   charges; `helmholtz_accuracy::Density`: a plane wave's trace, complex charges only, or a
//!   constant), in the problem file's charges, so `problem` and `compare` take the same.
//!
//! `compare` also takes `--eps e,…` (default 1e-3; each value is also the token of
//! FMM3D's files, as given), `--fmm3d label=PREFIX,…` (FMM3D's runs, for example one per
//! build variant; none to run ours alone), `--threads t` (default 1),
//! `--oracle-threads t` (default `--threads`), `--p2p` (default `auto`) and `--settings
//! harness|defaults` (Helmholtz CH4.4a): `harness` (the default, so that CH3.6's runs
//! repeat) is `Case::new`'s named settings (M2L by Rotation, the diagonal form off),
//! `defaults` the library's, every one (`Case::defaults`).
//!
//! Helmholtz CH4.4a also added to `compare`: a last column "memory GB", ours the FMM's
//! resident growth over its build and evaluation summed over the ranks, with the largest
//! rank's (`helmholtz_accuracy::Memory`; Linux only, else a dash), FMM3D's the driver's peak
//! resident size at the token (`helmholtz_fmm3d::maxrss`, from the log's `maxrss:` line that
//! `tools/fmm3d/run.sh` writes; the driver's own input and output arrays included); a table
//! "Build" after the main one, a row per ε: our build, its parts (`BUILD_PARTS`, the slowest
//! rank's each) and the evaluation; and in the log, per ε, each level's k a, degree, V pairs
//! and the M2L that ran. An FMM3D run at ε without its output file (the driver failed, for
//! example killed for memory) prints a row "failed (no output)" with its peak memory where
//! the log has it; the reference's output is still required.
//!
//! Helmholtz CH4.5 added to `compare` `--evaluations n` (default 1, so that the earlier
//! reports' runs repeat: n evaluations of each build, `Case::evaluations`, the row's time the
//! last one's, the first's in the log beside the leaf size and c_leaf as built) and `--c-leaf c`
//! (`Case::c_leaf`; the library's rule when absent), our build and evaluation to the
//! millisecond in the main table (to the microsecond below 0.1 s since Helmholtz CH9.1c2, review
//! 2026-12-16, B40: [`seconds_cell`]) and to 0.1 ms in "Build", which gains a last column "first
//! evaluation"; and to `errors` a failed run (no output
//! file) as a row, FMM3D's setup timed apart by the driver (a column "tree s",
//! `helmholtz_fmm3d::tree_seconds`, from the `tree_s=` field of the driver's line) and the
//! launch's peak resident size (a column "memory GB", from the log's `maxrss:` line).
//!
//! Helmholtz CH4.8b added to `compare` `--rule calibrated|ch4-3c3` (default `calibrated`, the
//! library's rule; `ch4-3c3` CH4.3c3's, `DegreeRule::CH4_3C3`, the default before CH4.8b's margin,
//! through `Case::degree_rule`, the tolerance and every other setting unchanged), named in the
//! header's settings.
//!
//! Helmholtz CH9.0b2 added to every step `--sources charges|dipoles|both` (default `charges`,
//! `helmholtz_accuracy::Case::sources`; dipoles take the one vector) and `--moments random|normal`
//! (default `random`, `Case::moments`): the problem file of dipoles is the driver's `NDFMMHD1`
//! (FMM3D's `hfmm3d_s_d_g` or `hfmm3d_s_cd_g`, its `dipvec` our moments, CONVENTIONS §3.15's
//! sign checked by the driver), the oracle `direct_sum_dipoles` beside the charges' sum, and the
//! header's line names the sources.
//!
//! Helmholtz CH2.5 added to `compare` `--leaf-size n` (`Case::max_points_per_leaf`; the library's
//! when absent), named in a line "Leaf size:" under the header; Yukawa runs as `--kd 0 --kim κD`
//! (with `--charges real`, its real path), as it did before.
//!
//! Helmholtz CH9.1a1 added to `compare` and `errors` `--oracle-cache DIR`: the sampled direct sum
//! kept in DIR for reuse (`helmholtz_accuracy::Oracle::cached`, a file named by the problem's
//! fingerprint, k and the gradients; the same values bit for bit), a log line `oracle: computed in
//! <s> s, written to <file>` or `oracle: read from <file>`, a cache file that disagrees with its name
//! stopping every rank; and to `compare` `--phi-step product|rustfft|fftw` (`Case::phi_step`;
//! `rustfft` and `fftw` only in a build with the feature of that name, refused before MPI
//! otherwise; `fftw` Helmholtz CH4.6b), the header's settings
//! line ending in `the φ step: <step>` and the log naming each ε's φ step as built
//! (`tools/helmholtz/ch9-1-runs.sh`).
//!
//! Helmholtz CH9.1c1 added to `compare` a table "Levels" after "Build", a row per ε and level of
//! ours: abs(k) w (|k| times the level's box side in the FMM's domain, the modulus of FMM3D's `zk` of the
//! same box, `zkre` and `zkim`: so real, complex and imaginary k, Yukawa's, match alike),
//! the degree, the V pairs and the M2L that ran (as the log's "by level" line), and the seconds of
//! the last evaluation's level calls of P2M, M2M, M2L, L2L, L2P, P2P, P2L and M2P, each the
//! slowest rank's (`Row::m2l_seconds`, `Row::p2p_seconds`, `Row::kind_seconds`): what the run
//! measured anyway, printed for CH9.1c's trace by stage and level against FMM3D's timed builds
//! (`tools/helmholtz/ch9-1c-tables.py`).
//!
//! Helmholtz CHA.5d: every option but the step's files (`--out`, `--problem`, `--fmm3d`,
//! `--reference`, `--oracle-cache`) is parsed by `tetraleaf_validate::helmholtz_flags`, the three
//! Helmholtz harness examples' one parser, and so are its other settings (`--rule` with every
//! rule's name or constants, `--yukawa`, `--complex`, the near rules, the M2L's and the H8
//! settings: one value each, but `--eps`), named in a line "Settings named:" under the header when
//! given; `--degree` and `--table-store` are refused (and were `--vectors` and `--no-gradients`
//! until Helmholtz CH9.1a2a, below).
//!
//! Helmholtz CH7.6 added to `compare` its own flag `--backend host|cuda` (default `host`; `Case::backend`,
//! `HelmholtzFmmBuilder::backend`; until Helmholtz CHA.19 also `cpu`, the CubeCL CPU runtime): `cuda` runs
//! the Helmholtz device path (f64), only in a build with this crate's feature `cuda` (refused before MPI
//! starts otherwise); the code column then reads `ours <backend> (<P2P kernel>)` and a line "Backend:"
//! follows the header.
//! After "Levels", every run prints a table "Work": per ε and level ours' work counts by kind, summed
//! over the ranks (`Row::rank_work`'s, `HelmholtzReport::level_counts`: P2M and L2P in points, M2M and
//! L2L in boxes, M2L in V pairs, P2P in interactions, P2L and M2P in their entries), so that a level
//! call's seconds in "Levels" over its count is its cost per unit at one rank; and with a device
//! backend a table "Device": per ε the placement of each kind, the build's and the last evaluation's
//! transfers, launches and syncs summed over the ranks, the M2L launches by family, and (Helmholtz
//! CH7.8) the level calls with work that ran on the host operator by kind (`Row::device`,
//! `HelmholtzDeviceCounters`).
//!
//! Helmholtz CH9.1a2a: `--vectors m` and `--no-gradients` for `problem`, `errors` and `compare`
//! (`Case::vectors`, `Case::gradients`): `problem` writes m vectors as the driver's `NDFMMHV1`
//! (`helmholtz_fmm3d::write_vectors_problem`), FMM3D's runs are read one entry per vector from
//! `NDFMMHO2` (`read_sampled_vectors`; the driver's PG = 1 for potentials only), both codes'
//! errors are over all vectors together (`sample_errors_all`, `Row::errors`' last entry), ∇φ's
//! cells read `–` without gradients, and the header names the vectors and "potentials only";
//! a run whose vectors or gradients differ from the case's stops every rank, and `--reference`
//! takes one vector with gradients (refused before MPI otherwise). `compare --node-memory ms`
//! (`Case::node_memory`, Linux) adds a table "Node memory" after the others, a row per ε:
//! `NodeMemory::cells`, the columns of `helmholtz_accuracy`'s table of that name.
//!
//! Run in release mode, on any number of ranks for `compare` (each rank passes a
//! contiguous block of the points, rank 0 prints), with one BLAS thread. One charge
//! vector, gradients on, unless `--vectors` or `--no-gradients` says otherwise. Timings are
//! wall times on this machine: ours the build and the evaluation (slowest rank), FMM3D's the
//! whole call (its setup included; it keeps nothing between calls). Reported, never asserted.

use std::path::{Path, PathBuf};

use mpi::Threading;
use mpi::traits::*;
use tetraleaf_exec::fmm::{Backend, OperatorKind, Placement};
use tetraleaf_exec::geometry::{Domain, radius};
use tetraleaf_exec::helmholtz::{ChargeKind, DegreeRule, Degrees, HelmholtzM2l, HelmholtzPhiStep};
use tetraleaf_validate::bench::{cores, cpu_model, target};
use tetraleaf_validate::helmholtz_accuracy::{
    BUILD_PARTS, BUILD_PARTS_BEFORE_EVALUATE, Case, DeviceSummary, Oracle, OracleSource, Problem,
    Row, complex_k, run_output,
};
use tetraleaf_validate::helmholtz_flags::{Arity, Base, HarnessFlags};
use tetraleaf_validate::helmholtz_fmm3d::{
    Crosscheck, Grid, Values, crosscheck, crosscheck_values, maxrss, problem_bytes,
    read_full_vectors, read_sampled_vectors, sample_errors_all, seconds, tree_seconds,
    vectors_problem_bytes,
};
use tetraleaf_validate::helmholtz_workloads::{SEED, Workload};
use tetraleaf_validate::node_memory::{NODE_MEMORY_ALIGNMENT, NODE_MEMORY_COLUMNS};

/// `eprintln!` in one write (Helmholtz CH5.3): `eprintln!` writes a line in several pieces, and
/// Open MPI 5's output forwarding put some of those pieces into the launch's stdout, the table
/// (in 3 of 6 launches on the M6, in every launch of the `worst` stage on locust); a line written
/// whole stays on stderr.
macro_rules! log_line {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        let line = format!("{}\n", format_args!($($arg)*));
        let _ = std::io::stderr().lock().write_all(line.as_bytes());
    }};
}

/// The command line.
struct Arguments {
    step: String,
    workload: String,
    kd: f64,
    kim: f64,
    /// The shared flags (`helmholtz_flags`, Helmholtz CHA.5d): the problem and every setting.
    flags: HarnessFlags,
    out: Option<PathBuf>,
    problem: Option<PathBuf>,
    eps: Vec<String>,
    fmm3d: Vec<(String, PathBuf)>,
    reference: Option<String>,
    threads: usize,
    oracle_threads: Option<usize>,
    oracle_cache: Option<PathBuf>,
    /// `--backend` (Helmholtz CH7.6): the host, or the Helmholtz device path.
    backend: Backend,
}

/// This example's own flags; every other is a shared one (`helmholtz_flags`).
const OWN: [(&str, Arity); 6] = [
    ("--out", Arity::Value),
    ("--problem", Arity::Value),
    ("--fmm3d", Arity::Value),
    ("--reference", Arity::Value),
    ("--oracle-cache", Arity::Value),
    ("--backend", Arity::Value),
];

/// The shared flags this example took before Helmholtz CHA.5d: any other named is listed under the
/// header ("Settings named:").
const NAMED_BEFORE: [&str; 18] = [
    "--workload",
    "--kd",
    "--kim",
    "--charges",
    "--density",
    "--sources",
    "--moments",
    "--settings",
    "--samples",
    "--eps",
    "--threads",
    "--oracle-threads",
    "--p2p",
    "--evaluations",
    "--c-leaf",
    "--leaf-size",
    "--rule",
    "--phi-step",
];

/// Parses the options of the module documentation; exits with a message on anything else.
fn arguments() -> Arguments {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = |why: &str| -> ! {
        eprintln!(
            "helmholtz_fmm3d: {why}\n\
             usage: helmholtz_fmm3d problem|compare|errors [--workload w1|w2|w3|w3:<n>|w4-<distribution>:<n>] \
             [--kd x] [--kim y] [--charges real|complex] [--density random|planewave|constant] \
             [--sources charges|dipoles|both] [--moments random|normal] \
             [--settings harness|defaults] [--samples n] [--vectors m] [--no-gradients] \
             [--node-memory ms] [--out FILE] \
             [--eps e,…] [--fmm3d label=PREFIX,…] [--reference e] [--problem FILE] \
             [--threads t] [--oracle-threads t] [--p2p auto|reference|<isa>] \
             [--evaluations n] [--c-leaf c] [--leaf-size n] [--rule calibrated|ch4-3c3|…] \
             [--oracle-cache DIR] [--phi-step product|rustfft|fftw] [--backend host|cuda] \
             [the other settings of helmholtz_flags]; \
             got {args:?}"
        );
        std::process::exit(2);
    };
    let Some((step, rest)) = args.split_first() else {
        usage("no step")
    };
    let (flags, own) = HarnessFlags::parse(rest, &OWN).unwrap_or_else(|e| usage(&e.to_string()));
    // One setting per launch, the degrees by `--eps`; several vectors and potentials only since
    // Helmholtz CH9.1a2a.
    flags
        .single(&["--eps"])
        .and_then(|()| flags.refuse(&["--degree", "--table-store"]))
        .unwrap_or_else(|e| usage(&e.to_string()));
    if flags.s7() {
        usage("`--rule s7` is helmholtz_accuracy's");
    }
    let mut parsed = Arguments {
        step: step.clone(),
        workload: flags.workload.clone().unwrap_or_else(|| "w1".into()),
        kd: flags.kd.as_ref().map_or(10.0, |v| v[0]),
        kim: flags.kim.as_ref().map_or(0.0, |v| v[0]),
        out: None,
        problem: None,
        eps: flags.eps.clone().unwrap_or_else(|| vec!["1e-3".into()]),
        fmm3d: Vec::new(),
        reference: None,
        threads: flags.threads.as_ref().map_or(1, |t| t[0]),
        oracle_threads: flags.oracle_threads,
        oracle_cache: None,
        backend: Backend::Host,
        flags,
    };
    for flag in &own {
        let value = flag.value();
        let ok = match flag.name.as_str() {
            "--out" => {
                parsed.out = Some(value.into());
                true
            }
            "--problem" => {
                parsed.problem = Some(value.into());
                true
            }
            "--fmm3d" => value
                .split(',')
                .map(|pair| pair.split_once('=').map(|(l, p)| (l.to_owned(), p.into())))
                .collect::<Option<Vec<_>>>()
                .map(|v| parsed.fmm3d = v)
                .is_some(),
            "--reference" => {
                parsed.reference = Some(value.to_owned());
                value.parse::<f64>().is_ok_and(|e| e > 0.0)
            }
            // The Helmholtz device path (Helmholtz CH7.6): f64 on CUDA (Metal has no f64), in a
            // build with the backend's feature; anything else refused before MPI starts.
            "--backend" => value
                .parse::<Backend>()
                .ok()
                .filter(|b| *b != Backend::Metal && b.is_compiled())
                .map(|b| parsed.backend = b)
                .is_some(),
            _ => {
                parsed.oracle_cache = Some(value.into());
                true
            }
        };
        if !ok {
            usage(&format!("`{} {value}`: not a value of the flag", flag.name));
        }
    }
    let valid = match parsed.step.as_str() {
        "problem" => parsed.out.is_some(),
        "compare" => parsed.reference.is_none() || !parsed.fmm3d.is_empty(),
        "errors" => parsed.reference.is_none() && !parsed.fmm3d.is_empty(),
        _ => false,
    };
    if !valid {
        usage("the step and its files do not go together");
    }
    // The crosscheck measures one vector with gradients (Helmholtz CH9.1a2a).
    if parsed.reference.is_some()
        && (parsed.flags.vectors.is_some_and(|m| m > 1) || parsed.flags.gradients == Some(false))
    {
        usage("`--reference` takes one vector with gradients");
    }
    parsed
}

/// The φ step in one word, for the header and the log (Helmholtz CH9.1a1).
fn phi_name(step: HelmholtzPhiStep) -> String {
    step.to_string()
}

/// The header's degree rule: empty for the library's, CH4.3c3's in its words before Helmholtz
/// CHA.5d, any other by its flags.
fn rule_name(flags: &HarnessFlags) -> String {
    match flags.degree_rule() {
        None => String::new(),
        Some(rule) if rule == DegreeRule::CH4_3C3 => {
            ", the degree rule CH4.3c3's (DegreeRule::CH4_3C3)".into()
        }
        Some(_) => format!(
            ", the degree rule of {}",
            flags
                .named()
                .filter(|(f, _)| matches!(*f, "--rule" | "--yukawa" | "--complex"))
                .map(|(f, v)| format!("`{f} {v}`"))
                .collect::<Vec<_>>()
                .join(" ")
        ),
    }
}

/// The oracle of `case`: [`Oracle::sharded`], or with `--oracle-cache` [`Oracle::cached`] (Helmholtz
/// CH9.1a1), its source in the log on rank 0; a refused cache file stops every rank.
fn case_oracle(
    arguments: &Arguments,
    case: &Case,
    problem: &Problem,
    world: &mpi::topology::SimpleCommunicator,
) -> Oracle {
    let threads = arguments.oracle_threads.unwrap_or(arguments.threads);
    let Some(dir) = &arguments.oracle_cache else {
        return Oracle::sharded(complex_k(case), problem, case.gradients, threads, world);
    };
    let (oracle, source) = Oracle::cached(
        dir,
        complex_k(case),
        problem,
        case.gradients,
        threads,
        world,
    )
    .unwrap_or_else(|e| fail(e.to_string()));
    if world.rank() == 0 {
        match source {
            OracleSource::Read(path) => log_line!("oracle: read from {}", path.display()),
            OracleSource::Computed { seconds, written } => match written {
                Ok(path) => log_line!(
                    "oracle: computed in {seconds:.3} s, written to {}",
                    path.display()
                ),
                Err(e) => log_line!("oracle: computed in {seconds:.3} s, not written: {e}"),
            },
        }
    }
    oracle
}

/// The degrees as a short string: runs of equal degrees as `p×count`.
fn degrees_string(degrees: &[usize]) -> String {
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for &p in degrees {
        match runs.last_mut() {
            Some((q, count)) if *q == p => *count += 1,
            _ => runs.push((p, 1)),
        }
    }
    runs.iter()
        .map(|&(p, count)| {
            if count == 1 {
                p.to_string()
            } else {
                format!("{p}×{count}")
            }
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// The sources of `case` for the header: `charges`, or with dipoles (Helmholtz CH9.0b2) the
/// source type with the moments and their kind.
fn sources_name(case: &Case) -> String {
    if case.sources.has_dipoles() {
        format!(
            "{} ({} {} moments)",
            case.sources,
            case.moments.name(),
            match case.charges {
                ChargeKind::Real => "real",
                ChargeKind::Complex => "complex",
            }
        )
    } else {
        case.sources.to_string()
    }
}

/// Exits with status 1 after `message`.
fn fail(message: String) -> ! {
    eprintln!("helmholtz_fmm3d: {message}");
    std::process::exit(1);
}

/// An error in `digits` significant places after the first, or `–` where it is not measured
/// (NaN: ∇φ of potentials only, Helmholtz CH9.1a2a).
fn error_cell(error: f64, digits: usize) -> String {
    if error.is_nan() {
        "–".into()
    } else {
        format!("{error:.digits$e}")
    }
}

/// One FMM3D output: its sampled values and its full values if written, one entry per
/// charge vector (Helmholtz CH9.1a2a), its seconds and threads, and its launch's peak resident
/// bytes if the log has them.
struct Fmm3dRun {
    sampled: Vec<Values>,
    full: Option<Vec<Values>>,
    seconds: Option<(f64, usize)>,
    memory: Option<u64>,
}

/// Reads `PREFIX-<token>.out`, `PREFIX-<token>.full.out` (if present) and the seconds of
/// `token` in `PREFIX.log` (if present); checks that they hold the case's vectors, gradients
/// where it has them, and the full output at the samples against the sampled output, bit for
/// bit.
fn read_run(prefix: &Path, token: &str, problem: &Problem, case: &Case) -> Fmm3dRun {
    let name = |suffix: &str| PathBuf::from(format!("{}{suffix}", prefix.display()));
    let fits = |path: &Path, vectors: &[Values], count: usize| {
        let gradients = vectors.iter().all(|v| !v.gradient.is_empty());
        if vectors.len() != case.vectors || gradients != case.gradients {
            let with = |g: bool| {
                if g {
                    "with gradients"
                } else {
                    "potentials only"
                }
            };
            fail(format!(
                "{}: vectors {}, {}; the case: vectors {}, {}",
                path.display(),
                vectors.len(),
                with(gradients),
                case.vectors,
                with(case.gradients),
            ));
        }
        if let Some(v) = vectors.iter().find(|v| v.len() != count) {
            fail(format!(
                "{}: {} targets, the case has {count}",
                path.display(),
                v.len()
            ));
        }
    };
    let sampled_path = name(&format!("-{token}.out"));
    let sampled = read_sampled_vectors(&sampled_path).unwrap_or_else(|e| fail(e.to_string()));
    fits(&sampled_path, &sampled, problem.sample.len());
    let full_path = name(&format!("-{token}.full.out"));
    let full = full_path.exists().then(|| {
        let full = read_full_vectors(&full_path).unwrap_or_else(|e| fail(e.to_string()));
        fits(&full_path, &full, problem.len());
        let same = |a: &[tetraleaf_math::Complex<f64>], b: &[tetraleaf_math::Complex<f64>]| {
            a.iter()
                .zip(b)
                .all(|(x, y)| x.re.to_bits() == y.re.to_bits() && x.im.to_bits() == y.im.to_bits())
        };
        for (whole, sampled) in full.iter().zip(&sampled) {
            let at = whole.at(&problem.sample);
            let gradients_same = at
                .gradient
                .iter()
                .zip(&sampled.gradient)
                .all(|(a, b)| same(a, b));
            if !same(&at.potential, &sampled.potential) || !gradients_same {
                fail(format!(
                    "{}: the full output differs from the sampled one",
                    full_path.display()
                ));
            }
        }
        full
    });
    let log = std::fs::read_to_string(name(".log")).ok();
    Fmm3dRun {
        sampled,
        full,
        seconds: log.as_deref().and_then(|log| seconds(log, token)),
        memory: log.as_deref().and_then(|log| maxrss(log, token)),
    }
}

/// [`read_run`] for a run that may have failed (Helmholtz CH4.4a: FMM3D's `default` build
/// ran out of a Kathleen node's memory at kD = 1000): `Err` with the launch's peak resident
/// bytes from the log, if any, when `PREFIX-<token>.out` does not exist.
fn read_run_or_failed(
    prefix: &Path,
    token: &str,
    problem: &Problem,
    case: &Case,
) -> Result<Fmm3dRun, Option<u64>> {
    if Path::new(&format!("{}-{token}.out", prefix.display())).exists() {
        Ok(read_run(prefix, token, problem, case))
    } else {
        Err(std::fs::read_to_string(format!("{}.log", prefix.display()))
            .ok()
            .and_then(|log| maxrss(&log, token)))
    }
}

/// A crosscheck's cells: the ℓ2 errors over all targets, the worst box (φ, ∇φ) over ε,
/// and over the ℓ2 errors with the number of boxes; dashes without one.
fn crosscheck_cells(check: Option<&Crosscheck>, eps: f64) -> String {
    match check {
        Some(c) => {
            let worst = c.worst();
            let over = |j: usize| {
                if c.errors[j] > 0.0 {
                    format!("{:.1}", worst[j] / c.errors[j])
                } else {
                    "–".into()
                }
            };
            format!(
                "{:.2e} | {:.2e} | {:.2} / {:.2} | {} / {} of {}",
                c.errors[0],
                c.errors[1],
                worst[0] / eps,
                worst[1] / eps,
                over(0),
                over(1),
                c.boxes.len()
            )
        }
        None => "– | – | – | –".into(),
    }
}

/// The `count` worst boxes of `check` in field `j` (0 φ, 1 ∇φ) as `(i,j,k) e/ℓ2`, and how
/// many boxes exceed 10× the ℓ2 error, for the log.
fn worst_boxes(check: &Crosscheck, j: usize, count: usize) -> String {
    let mut boxes = check.boxes.clone();
    boxes.sort_by(|a, b| b.1[j].total_cmp(&a.1[j]));
    let l2 = check.errors[j];
    let cell = |key: u64, a: usize| (key >> (21 * a)) & ((1 << 21) - 1);
    let worst: Vec<String> = boxes
        .iter()
        .take(count)
        .map(|&(k, e)| {
            format!(
                "({},{},{}) {:.1}",
                cell(k, 0),
                cell(k, 1),
                cell(k, 2),
                e[j] / l2
            )
        })
        .collect();
    let above = boxes.iter().filter(|(_, e)| e[j] > 10.0 * l2).count();
    format!(
        "{}; {above} of {} boxes above 10× the ℓ2 error",
        worst.join(", "),
        boxes.len()
    )
}

/// Seconds for the main table: to the microsecond below 0.1 s, to the millisecond from there
/// (Helmholtz CH9.1c2, review 2026-12-16, B40: the flags on runs of a few milliseconds were read at
/// the millisecond).
fn seconds_cell(seconds: f64) -> String {
    if seconds < 0.1 {
        format!("{seconds:.6}")
    } else {
        format!("{seconds:.3}")
    }
}

/// Bytes as GB with two decimals.
fn gigabytes(bytes: u64) -> String {
    format!("{:.2}", bytes as f64 / 1e9)
}

/// Our memory cell: the growth summed over the ranks and the largest rank's, in GB.
fn our_memory(row: &Row) -> String {
    row.memory.map_or("–".into(), |m| {
        format!(
            "{} (rank ≤ {})",
            gigabytes(m.growth_sum),
            gigabytes(m.growth_max)
        )
    })
}

/// What ran on level `l` of `row`: the diagonal form with its classes, the exponential M2L,
/// the tables of Dense, Classes or Batched (Auto's tables are Batched's), RCR, or nothing (no
/// V pairs).
fn level_m2l(row: &Row, l: usize) -> String {
    let classes = row.diagonal_classes.get(l).copied().unwrap_or(0);
    if row.v_pairs.get(l).copied().unwrap_or(0) == 0 {
        "–".into()
    } else if classes > 0 {
        format!("diagonal {classes}/34")
    } else if row.plane_wave.get(l).is_some_and(Option::is_some) {
        "waves".into()
    } else if row.dense_levels.get(l).copied().unwrap_or(false) {
        match row.m2l {
            HelmholtzM2l::Auto => "Batched".into(),
            m2l => format!("{m2l:?}"),
        }
    } else {
        "RCR".into()
    }
}

/// The log's lines of a run's levels: k a (Re k √3 r_l in the FMM's `domain`), degree, V
/// pairs and the M2L that ran.
fn levels_log(row: &Row, re_k: f64, domain: &Domain) -> String {
    (0..row.levels)
        .map(|l| {
            format!(
                "{l}: k a {:.2}, p {}, {} V pairs, {}",
                re_k * 3f64.sqrt() * radius(l, domain),
                row.degrees.get(l).copied().unwrap_or(0),
                row.v_pairs.get(l).copied().unwrap_or(0),
                level_m2l(row, l)
            )
        })
        .collect::<Vec<_>>()
        .join("; ")
}

/// The rows of the table "Levels" of a run at `token` (Helmholtz CH9.1c1): per level abs(k) w (`k_abs`
/// = |k| times the box side `2 r_l` in the FMM's `domain`), the degree, the V pairs, the M2L that ran,
/// and the last evaluation's level-call seconds of P2M, M2M, M2L, L2L, L2P, P2P, P2L and M2P, each
/// the slowest rank's.
fn level_rows(row: &Row, token: &str, k_abs: f64, domain: &Domain) -> Vec<String> {
    (0..row.levels)
        .map(|l| {
            // `Row::kind_seconds` holds P2M, M2M, L2L, L2P, P2L, M2P, in this order.
            let k = row.kind_seconds.get(l).copied().unwrap_or([0.0; 6]);
            let m2l = row.m2l_seconds.get(l).copied().unwrap_or(0.0);
            let p2p = row.p2p_seconds.get(l).copied().unwrap_or(0.0);
            let seconds = [k[0], k[1], m2l, k[2], k[3], p2p, k[4], k[5]]
                .map(|s| format!("{s:.4}"))
                .join(" | ");
            format!(
                "| {token} | {l} | {:.2} | {} | {} | {} | {seconds} |",
                k_abs * 2.0 * radius(l, domain),
                row.degrees.get(l).copied().unwrap_or(0),
                row.v_pairs.get(l).copied().unwrap_or(0),
                level_m2l(row, l),
            )
        })
        .collect()
}

/// The step `errors`: FMM3D's runs at the samples against the case's oracle, one row per
/// token and run, with each run's errors over the first run's at the token.
fn errors(arguments: &Arguments, case: &Case, problem: &Problem, workload: Workload) {
    let runs: Vec<Vec<Result<Fmm3dRun, Option<u64>>>> = arguments
        .fmm3d
        .iter()
        .map(|(_, prefix)| {
            arguments
                .eps
                .iter()
                .map(|e| read_run_or_failed(prefix, e, problem, case))
                .collect()
        })
        .collect();
    let (universe, _) =
        mpi::initialize_with_threading(Threading::Funneled).expect("MPI initialises");
    let world = universe.world();
    let oracle = case_oracle(arguments, case, problem, &world);
    if world.rank() != 0 {
        return;
    }
    println!(
        "# FMM3D's errors: {} at kD = {} + {}i",
        workload.name(),
        arguments.kd,
        arguments.kim
    );
    println!();
    println!(
        "N = {}, {} sampled targets; the ratios are each run's errors over the first run's \
         ({}) at the same eps; \"tree s\" FMM3D's setup (its subdivision rule, tree and sort) \
         timed once apart from the calls, which include it (Helmholtz CH4.5), \"memory GB\" \
         the launch's peak resident size{}",
        problem.len(),
        problem.sample.len(),
        arguments.fmm3d[0].0,
        interface_note(case)
    );
    println!();
    println!(
        "| Workload | N | kD | eps | run | threads | s | φ | ∇φ | φ ÷ first | ∇φ ÷ first | tree s \
         | memory GB |"
    );
    println!(
        "| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
    );
    let dash = || "–".to_owned();
    for (j, token) in arguments.eps.iter().enumerate() {
        let first = runs[0][j]
            .as_ref()
            .ok()
            .map(|run| sample_errors_all(&run.sampled, &oracle));
        for ((label, prefix), run) in arguments.fmm3d.iter().zip(&runs) {
            let run = match &run[j] {
                Ok(run) => run,
                Err(memory) => {
                    println!(
                        "| {} | {} | {} | {token} | {label} | – | failed (no output) | – | – | – | – \
                         | – | {} |",
                        workload.name(),
                        problem.len(),
                        arguments.kd,
                        memory.map_or_else(dash, gigabytes),
                    );
                    continue;
                }
            };
            let e = sample_errors_all(&run.sampled, &oracle);
            let (time, threads) = run.seconds.map_or((dash(), dash()), |(s, t)| {
                (format!("{s:.3}"), t.to_string())
            });
            let tree = std::fs::read_to_string(format!("{}.log", prefix.display()))
                .ok()
                .and_then(|log| tree_seconds(&log, token))
                .map_or_else(dash, |s| format!("{s:.3}"));
            let over = |i: usize| {
                first
                    .filter(|_| !e[i].is_nan())
                    .map_or_else(dash, |f| format!("{:.3}", e[i] / f[i]))
            };
            println!(
                "| {} | {} | {} | {token} | {label} | {threads} | {time} | {} | {} | {} | {} \
                 | {tree} | {} |",
                workload.name(),
                problem.len(),
                arguments.kd,
                error_cell(e[0], 3),
                error_cell(e[1], 3),
                over(0),
                over(1),
                run.memory.map_or_else(dash, gigabytes),
            );
        }
    }
}

fn main() {
    let arguments = arguments();
    let workload = Workload::from_name(&arguments.workload, arguments.kd).expect("checked");
    let mut case = arguments.flags.case(
        workload,
        (arguments.kd, arguments.kim),
        Degrees::Tolerance(1e-3),
    );
    case.backend = arguments.backend;
    let problem = Problem::new(&case);
    // Several vectors (Helmholtz CH9.1a2a) in FMM3D's vectorised problem file.
    let bytes = if case.vectors > 1 {
        vectors_problem_bytes(&problem, SEED)
    } else {
        problem_bytes(&problem, 0, SEED)
    };
    if arguments.step == "problem" {
        let out = arguments.out.as_ref().expect("checked");
        std::fs::write(out, &bytes).unwrap_or_else(|e| fail(format!("{}: {e}", out.display())));
        println!(
            "helmholtz_fmm3d: {} at kD = {} + {}i, {} charges, {}: {} points, {} samples{} -> {}",
            workload.name(),
            arguments.kd,
            arguments.kim,
            case.density.name(),
            sources_name(&case),
            problem.len(),
            problem.sample.len(),
            if case.vectors > 1 {
                format!(", {} vectors", case.vectors)
            } else {
                String::new()
            },
            out.display()
        );
        return;
    }

    // Every file is read on every rank before MPI starts, so that a missing or
    // mismatched one stops every rank alike.
    if let Some(path) = &arguments.problem {
        let file = std::fs::read(path).unwrap_or_else(|e| fail(format!("{}: {e}", path.display())));
        if file != bytes {
            fail(format!(
                "{} is not this case's problem file",
                path.display()
            ));
        }
    }
    if arguments.step == "errors" {
        errors(&arguments, &case, &problem, workload);
        return;
    }
    let reference = arguments.reference.as_ref().map(|token| {
        let prefix = &arguments.fmm3d[0].1;
        let run = read_run(prefix, token, &problem, &case);
        if run.full.is_none() {
            fail(format!("{}-{token}.full.out is missing", prefix.display()));
        }
        (token.clone(), run)
    });
    let fmm3d: Vec<Vec<Result<Fmm3dRun, Option<u64>>>> = arguments
        .fmm3d
        .iter()
        .map(|(_, prefix)| {
            arguments
                .eps
                .iter()
                .map(|e| read_run_or_failed(prefix, e, &problem, &case))
                .collect()
        })
        .collect();

    let (universe, _) =
        mpi::initialize_with_threading(Threading::Funneled).expect("MPI initialises");
    let world = universe.world();
    let root = world.rank() == 0;
    let oracle = case_oracle(&arguments, &case, &problem, &world);
    let kd = if arguments.kim == 0.0 {
        format!("{}", arguments.kd)
    } else {
        format!("{} + {}i", arguments.kd, arguments.kim)
    };
    if root {
        println!(
            "# Helmholtz FMM beside FMM3D: {} at kD = {kd}",
            workload.name()
        );
        println!();
        println!(
            "Machine: {}, {}, {}; ours on {} ranks × {} threads; BLAS threads: \
             OPENBLAS_NUM_THREADS={}; N = {}, {} sampled targets, {} {} charge {} \
             ({}), {}{}; our settings: {}{}; the φ step: {}",
            cpu_model(),
            cores(),
            target(),
            world.size(),
            arguments.threads,
            std::env::var("OPENBLAS_NUM_THREADS").unwrap_or_else(|_| "unset".into()),
            problem.len(),
            problem.sample.len(),
            if case.vectors == 1 {
                "one".to_string()
            } else {
                case.vectors.to_string()
            },
            match case.charges {
                ChargeKind::Real => "real",
                ChargeKind::Complex => "complex",
            },
            if case.vectors == 1 {
                "vector"
            } else {
                "vectors"
            },
            case.density.name(),
            sources_name(&case),
            if case.gradients {
                ""
            } else {
                ", potentials only"
            },
            if arguments.flags.base == Base::Defaults {
                "the library's defaults (Case::defaults)"
            } else {
                "the harness's (Case::new: M2L by Rotation, the diagonal form off)"
            },
            rule_name(&arguments.flags),
            phi_name(case.phi_step),
        );
        if let Some(n) = case
            .max_points_per_leaf
            .filter(|_| arguments.flags.is_named("--leaf-size"))
        {
            println!("Leaf size: {n} points per leaf (`--leaf-size`)");
        }
        if case.backend != Backend::Host {
            println!(
                "Backend: {} (the Helmholtz device path, f64; `--backend`); its time per kind \
                 includes the kind's transfers",
                case.backend
            );
        }
        let others: Vec<String> = arguments
            .flags
            .named()
            .filter(|(flag, _)| !NAMED_BEFORE.contains(flag))
            .map(|(flag, value)| format!("{flag} {value}").trim_end().to_owned())
            .collect();
        if !others.is_empty() {
            println!("Settings named: {}", others.join(" "));
        }
        if let Some((token, run)) = &reference {
            let e = sample_errors_all(&run.sampled, &oracle);
            let time = run
                .seconds
                .map_or("–".into(), |(s, t)| format!("{s:.2} s on {t} threads"));
            println!(
                "Reference: FMM3D {} at eps = {token}, against the direct sum at the samples: \
                 φ {:.2e}, ∇φ {:.2e}; {time}",
                arguments.fmm3d[0].0, e[0], e[1]
            );
        }
        println!();
        println!(
            "| Workload | N | kD | ε | code | threads | p by level | build s | run s | φ | ∇φ \
             | all φ | all ∇φ | worst box φ / ε, ∇φ / ε | worst box / all (φ / ∇φ) of boxes | checksum \
             | memory GB |"
        );
        println!(
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: \
             | ---: | --- | --- | --- | ---: |"
        );
    }
    let mut build_rows: Vec<String> = Vec::new();
    let mut level_table: Vec<String> = Vec::new();
    let mut work_table: Vec<String> = Vec::new();
    let mut device_table: Vec<String> = Vec::new();
    let mut memory_table: Vec<String> = Vec::new();
    for (j, token) in arguments.eps.iter().enumerate() {
        let eps: f64 = token.parse().expect("checked");
        case.degrees = Degrees::Tolerance(eps);
        let ours = run_output(&case, &problem, &oracle, arguments.threads, &world)
            .unwrap_or_else(|e| fail(format!("our FMM at ε = {token}: {e}")));
        let row = &ours.row;
        let grid = Grid {
            domain: ours.domain,
            level: row.levels - 1,
        };
        let block = problem.block(world.rank() as usize, world.size() as usize);
        let check = reference.as_ref().map(|(_, r)| {
            crosscheck(
                &ours.output,
                0,
                &problem,
                &block,
                &r.full.as_ref().expect("checked")[0],
                &grid,
                &world,
            )
        });
        if !root {
            continue;
        }
        log_line!(
            "{} kD = {kd} ε = {token}: ours, the φ step as built: {}",
            workload.name(),
            phi_name(row.phi_step)
        );
        if let Some(c) = &check {
            for (j, field) in ["φ", "∇φ"].into_iter().enumerate() {
                log_line!(
                    "{} kD = {kd} ε = {token}: ours, worst boxes of {field} (box, error over the ℓ2 error): {}",
                    workload.name(),
                    worst_boxes(c, j, 5)
                );
            }
        }
        let errors = row.errors.last().expect("an entry over all vectors");
        println!(
            "| {} | {} | {kd} | {token} | ours {}({}) | {} × {} | {} | {} | {} | {} | {} | {} | {:016x} | {} |",
            workload.name(),
            problem.len(),
            match row.backend {
                Backend::Host => String::new(),
                backend => format!("{backend} "),
            },
            row.p2p,
            row.ranks,
            row.threads,
            degrees_string(&row.degrees),
            seconds_cell(row.build),
            seconds_cell(row.evaluate),
            error_cell(errors[0], 2),
            error_cell(if case.gradients { errors[1] } else { f64::NAN }, 2),
            crosscheck_cells(check.as_ref(), eps),
            row.checksum,
            our_memory(row),
        );
        // The parts added since Helmholtz CHA.7e2 (the cut) after the evaluations.
        let parts: Vec<String> = row.build_parts.iter().map(|s| format!("{s:.4}")).collect();
        let (parts, late) = parts.split_at(BUILD_PARTS_BEFORE_EVALUATE);
        build_rows.push(format!(
            "| {token} | {:.4} | {} | {:.4} | {:.4} | {} |",
            row.build,
            parts.join(" | "),
            row.evaluate,
            row.first_evaluate,
            late.join(" | "),
        ));
        level_table.extend(level_rows(
            row,
            token,
            arguments.kd.hypot(arguments.kim),
            &ours.domain,
        ));
        work_table.extend(work_rows(row, token));
        if let Some(device) = &row.device {
            device_table.push(device_row(device, token));
        }
        if let Some(memory) = &row.node_memory {
            memory_table.push(format!("| {token} | {} |", memory.cells()));
        }
        for ((label, _), runs) in arguments.fmm3d.iter().zip(&fmm3d) {
            let run = match &runs[j] {
                Ok(run) => run,
                Err(memory) => {
                    println!(
                        "| {} | {} | {kd} | {token} | FMM3D {label} | – | eps = {token} | – | failed \
                         (no output) | – | – | {} | – | {} |",
                        workload.name(),
                        problem.len(),
                        crosscheck_cells(None, eps),
                        memory.map_or("–".into(), gigabytes),
                    );
                    continue;
                }
            };
            let e = sample_errors_all(&run.sampled, &oracle);
            let check = match (&reference, &run.full) {
                (Some((_, r)), Some(full)) => Some(crosscheck_values(
                    &full[0],
                    &r.full.as_ref().expect("checked")[0],
                    &problem.points,
                    &grid,
                )),
                _ => None,
            };
            if let Some(c) = &check {
                for (j, field) in ["φ", "∇φ"].into_iter().enumerate() {
                    log_line!(
                        "{} kD = {kd} ε = {token}: FMM3D {label}, worst boxes of {field}: {}",
                        workload.name(),
                        worst_boxes(c, j, 5)
                    );
                }
            }
            let (time, threads) = run.seconds.map_or(("–".into(), "–".into()), |(s, t)| {
                (format!("{s:.2}"), t.to_string())
            });
            println!(
                "| {} | {} | {kd} | {token} | FMM3D {label} | {threads} | eps = {token} | – | {time} | {} | {} | {} | – | {} |",
                workload.name(),
                problem.len(),
                error_cell(e[0], 2),
                error_cell(e[1], 2),
                crosscheck_cells(check.as_ref(), eps),
                run.memory.map_or("–".into(), gigabytes),
            );
        }
        log_line!(
            "{} kD = {kd} ε = {token}: levels {}, leaf level {}, {} leaves, boxes of level {} for the crosscheck",
            workload.name(),
            row.levels,
            row.min_leaf_level,
            row.leaves,
            grid.level
        );
        log_line!(
            "{} kD = {kd} ε = {token}: leaf size {}, c_leaf {}; {} evaluations, the first {:.3} s, the \
             row's the last",
            workload.name(),
            row.max_points_per_leaf,
            row.c_leaf,
            case.evaluations,
            row.first_evaluate,
        );
        log_line!(
            "{} kD = {kd} ε = {token}: by level, {}",
            workload.name(),
            levels_log(row, arguments.kd, &ours.domain)
        );
    }
    if root {
        println!();
        println!("## Build");
        println!();
        println!(
            "Ours, seconds, each part the slowest rank's (`helmholtz_accuracy::BUILD_PARTS`); \
             the parts from \"RCR tables\" to \"scratch\" lie within \"operator\"."
        );
        println!();
        println!(
            "| ε | build | {} | evaluation | first evaluation | {} |",
            BUILD_PARTS[..BUILD_PARTS_BEFORE_EVALUATE].join(" | "),
            BUILD_PARTS[BUILD_PARTS_BEFORE_EVALUATE..].join(" | ")
        );
        println!("| --- |{}", " ---: |".repeat(BUILD_PARTS.len() + 3));
        for line in &build_rows {
            println!("{line}");
        }
        println!();
        println!("## Levels");
        println!();
        println!(
            "Ours per level, the last evaluation's level calls in seconds, each the slowest rank's \
             (`Row::kind_seconds`, `Row::m2l_seconds`, `Row::p2p_seconds`); abs(k) w is |k| times the \
             level's box side (the modulus of FMM3D's `zk`)."
        );
        println!();
        println!(
            "| ε | level | abs(k) w | p | V pairs | M2L | P2M | M2M | M2L s | L2L | L2P | P2P | P2L | M2P |"
        );
        println!(
            "| --- | ---: | ---: | ---: | ---: | --- |{}",
            " ---: |".repeat(8)
        );
        for line in &level_table {
            println!("{line}");
        }
        println!();
        println!("## Work");
        println!();
        println!(
            "Ours per level, the last evaluation's work counts by kind summed over the ranks \
             (`Row::rank_work`, `HelmholtzReport::level_counts`): P2M and L2P points, M2M and L2L boxes, \
             M2L V pairs, P2P interactions, P2L and M2P entries."
        );
        println!();
        // The counts' own order, `OperatorKind::ALL` (P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P); CH7.6's
        // campaign binary headed them in "Levels"' order (ch9-1c-tables.py reads them by position).
        let kinds: Vec<&str> = OperatorKind::ALL.iter().map(|k| k.name()).collect();
        println!("| ε | level | {} |", kinds.join(" | "));
        println!("| --- | ---: |{}", " ---: |".repeat(kinds.len()));
        for line in &work_table {
            println!("{line}");
        }
        if !device_table.is_empty() {
            println!();
            println!("## Device");
            println!();
            println!(
                "The Helmholtz device path (`Row::device`, `HelmholtzDeviceCounters`): the kinds on \
                 the device (M2L on the levels whose M2L it takes), the build's and the last \
                 evaluation's counts summed over the ranks (bytes in MB), the last evaluation's \
                 M2L launches by family, its level calls on the host operator by kind, and \
                 (with --device-kind-sync on) the diagonal levels' S → F seconds."
            );
            println!();
            println!(
                "| ε | on the device | build {} | evaluation {} | {} | host calls | S → F s |",
                DeviceSummary::COUNTS.join(" | build "),
                DeviceSummary::COUNTS.join(" | evaluation "),
                DeviceSummary::M2L.join(" | ")
            );
            println!(
                "| --- | --- |{} --- | ---: |",
                " ---: |".repeat(2 * DeviceSummary::COUNTS.len() + DeviceSummary::M2L.len())
            );
            for line in &device_table {
                println!("{line}");
            }
        }
        if !memory_table.is_empty() {
            println!();
            println!("## Node memory");
            println!();
            println!(
                "Ours per node under `--node-memory` (Helmholtz CH9.1a2a; `Row::node_memory`, as \
                 `helmholtz_accuracy`'s table): the node's proportional set sizes summed over its \
                 ranks (shared pages once) before the build, at their peak and at the end, in GB; \
                 the sampler slows the ranks, so this launch's times are not read."
            );
            println!();
            println!("| ε | {NODE_MEMORY_COLUMNS} |");
            println!("| --- | {NODE_MEMORY_ALIGNMENT} |");
            for line in &memory_table {
                println!("{line}");
            }
        }
    }
}

/// The errors' sentence for several vectors or potentials only (Helmholtz CH9.1a2a), empty for
/// one vector with gradients.
fn interface_note(case: &Case) -> String {
    let mut note = String::new();
    if case.vectors > 1 {
        note += &format!(
            "; {} charge vectors, the errors over all of them together",
            case.vectors
        );
    }
    if !case.gradients {
        note += "; potentials only, ∇φ not computed (–)";
    }
    note
}

/// The rows of the table "Work" of a run at `token` (Helmholtz CH7.6): per level the counts by kind
/// in `OperatorKind::ALL` order, summed over the ranks.
fn work_rows(row: &Row, token: &str) -> Vec<String> {
    (0..row.levels)
        .map(|l| {
            let mut counts = [0u64; 8];
            for rank in &row.rank_work {
                if let Some(c) = rank.counts.get(l) {
                    for (sum, n) in counts.iter_mut().zip(c) {
                        *sum += n;
                    }
                }
            }
            let counts = counts.map(|n| n.to_string()).join(" | ");
            format!("| {token} | {l} | {counts} |")
        })
        .collect()
}

/// The row of the table "Device" of a run at `token` (Helmholtz CH7.6).
fn device_row(device: &DeviceSummary, token: &str) -> String {
    let on: Vec<&str> = OperatorKind::ALL
        .iter()
        .zip(&device.placement)
        .filter(|(_, p)| **p == Placement::Device)
        .map(|(k, _)| k.name())
        .collect();
    // Bytes (the second and fourth counts) in MB.
    let counts = |c: &[u64; 7]| {
        c.iter()
            .enumerate()
            .map(|(i, &n)| {
                if i == 1 || i == 3 {
                    format!("{:.1}", n as f64 / 1e6)
                } else {
                    n.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join(" | ")
    };
    format!(
        "| {token} | {} | {} | {} | {} | {} | {:.6} |",
        if on.is_empty() {
            "none".to_string()
        } else {
            on.join(", ")
        },
        counts(&device.build),
        counts(&device.evaluation),
        device.m2l.map(|n| n.to_string()).join(" | "),
        host_calls(device),
        device.diagonal_s2f_ns as f64 * 1e-9
    )
}

/// The level calls on the host operator by kind (`DeviceSummary::host_calls`), `none` without one.
fn host_calls(device: &DeviceSummary) -> String {
    let calls: Vec<String> = OperatorKind::ALL
        .iter()
        .zip(&device.host_calls)
        .filter(|(_, n)| **n > 0)
        .map(|(k, n)| format!("{} {n}", k.name()))
        .collect();
    if calls.is_empty() {
        "none".to_string()
    } else {
        calls.join(", ")
    }
}
