//! The census's final pass (Helmholtz CH0.8b, docs/helmholtz/tasks/CH0.8b.md): each case built
//! by the library's `HelmholtzFmmBuilder` under its defaults, never evaluated, and counted
//! ([`tetraleaf_spike_census::library`]).
//!
//! ```sh
//! # The sweep of one machine class, its rows to <out>/final-<class>.tsv:
//! cargo run -p tetraleaf-spike-census --release --example final_pass -- \
//!     sweep <out> [--isa avx2] [--max-points N] [--min-points N --defaults-only] [--threads T]
//! # (with --min-points, to <out>/final-<class>-large.tsv, which the report merges)
//! # The unbounded waves buffer on the headline cases, to <out>/final-waves-<class>.tsv:
//! cargo run -p tetraleaf-spike-census --release --example final_pass -- waves <out>
//! # The Markdown of every class's rows in <out>, into spikes/census/results/:
//! cargo run -p tetraleaf-spike-census --release --example final_pass -- report <out> <results>
//! # One case, printed:
//! cargo run -p tetraleaf-spike-census --release --example final_pass -- \
//!     probe W1 500 1e-6 [--c-leaf 1 --leaf 128] [--isa avx2]
//! ```
//!
//! One rank (MPI at `Funneled`); the build's threads change no count. No clock is read: the
//! census reports no time, only the cost model's modelled nanoseconds, labelled as such.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;

use mpi::traits::{Communicator, CommunicatorCollectives};
use tetraleaf_exec::fmm::OperatorKind;
use tetraleaf_exec::helmholtz::{LevelM2l, Regime};
use tetraleaf_exec::operator::Isa;
use tetraleaf_spike_census::library::{self, LibraryCensus, Settings};
use tetraleaf_spike_census::model::{n_phi_pow2, rcr_cost};
use tetraleaf_spike_census::workloads::Workload;
use tetraleaf_validate::fmm_accuracy::Distribution;

const GIB: f64 = 1024.0 * 1024.0 * 1024.0;
const MIB: f64 = 1024.0 * 1024.0;

/// D1's tolerances: its ends and the first pass's three.
const EPS: [f64; 4] = [1e-3, 1e-4, 1e-6, 1e-8];

/// Ranks per node for the replicated top: Kathleen and locust.
const RANKS_PER_NODE: [f64; 2] = [40.0, 72.0];

/// The tree of a case: the library's defaults, or the first pass's (c_leaf = 1, 128 points).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Tree {
    Defaults,
    FirstPass,
}

impl Tree {
    fn tag(self) -> &'static str {
        match self {
            Tree::Defaults => "defaults",
            Tree::FirstPass => "c1-n128",
        }
    }
}

/// The cases of the sweep: (workload, kD, tree).
fn cases() -> Vec<(Workload, f64, Tree)> {
    let mut out = Vec::new();
    for kd in [10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0] {
        out.push((Workload::W1, kd, Tree::Defaults));
        out.push((Workload::W1, kd, Tree::FirstPass));
    }
    for kd in [10.0, 20.0, 50.0, 100.0, 200.0, 500.0] {
        out.push((Workload::W2, kd, Tree::Defaults));
    }
    for kd in [10.0, 20.0, 50.0, 100.0] {
        out.push((Workload::w3_resolved(kd), kd, Tree::Defaults));
        out.push((Workload::w3_resolved(kd), kd, Tree::FirstPass));
    }
    for kd in [200.0, 500.0] {
        out.push((Workload::W3 { n: 1_000_000 }, kd, Tree::Defaults));
        out.push((Workload::W3 { n: 1_000_000 }, kd, Tree::FirstPass));
    }
    for distribution in Distribution::ALL {
        for n in [100_000, 1_000_000] {
            for kd in [1.0, 10.0, 100.0] {
                out.push((Workload::W4 { distribution, n }, kd, Tree::Defaults));
            }
        }
    }
    out
}

/// The workload's points count without building them.
fn npoints(w: &Workload, kd: f64) -> usize {
    match w {
        Workload::W1 => tetraleaf_spike_census::workloads::w1_count(kd),
        Workload::W2 => (1.6 * tetraleaf_spike_census::workloads::w1_count(kd) as f64) as usize,
        Workload::W3 { n } | Workload::W4 { n, .. } => *n,
    }
}

fn settings(tree: Tree, isa: Option<Isa>, threads: usize) -> Settings {
    let mut s = Settings {
        isa,
        threads,
        ..Settings::default()
    };
    if tree == Tree::FirstPass {
        s.c_leaf = Some(1.0);
        s.max_points_per_leaf = Some(128);
    }
    s
}

fn isa_name(isa: Isa) -> String {
    format!("{isa:?}").to_lowercase()
}

fn parse_isa(name: &str) -> Isa {
    match name {
        "avx2" => Isa::Avx2,
        "avx512" => Isa::Avx512,
        "neon" => Isa::Neon,
        other => panic!("isa {other}"),
    }
}

fn m2l_name(m: LevelM2l) -> String {
    match m {
        LevelM2l::Rotation => "Rotation".into(),
        LevelM2l::Diagonal { share } => format!("Diagonal({share:.4})"),
        LevelM2l::PlaneWave { waves } => format!("PlaneWave({waves})"),
        LevelM2l::Batched => "Batched".into(),
        LevelM2l::Dense => "Dense".into(),
    }
}

fn regime_name(r: Regime) -> &'static str {
    match r {
        Regime::Decaying => "D",
        Regime::Low => "L",
        Regime::High => "H",
    }
}

/// The TSV header: one row per level, the case's columns repeated.
const HEADER: &str = "workload\tkd\teps\ttree\tisa\tnpoints\tside\tc_leaf\tmax_ppl\tmax_leaf_points\twaves_buffer\tstore_bytes\ttop_rank_bytes\ttop_level\t\
level\twidth_lambda\tka\tformula_p\tcalibrated_p\tdegree\ttranslation\tregime\tm2l\tclasses\t\
boxes\toccupied\tleaves\toccupied_leaves\tleaf_points\tu_occ\tv_entries\tv_pairs\tw_occ\tw_points\tx_occ\tx_points\tp2p_pairs\t\
v_by_distance\theld\tmultipole_size\tmultipoles\tlocals\tsignature_values\tn_phi\tsig_sources\tsig_targets\tdiagonal_pairs\t\
rcr_tables\tdiagonal_tables\tmatrix_tables\tplane_wave_tables\tns_P2M\tns_M2M\tns_M2L\tns_P2L\tns_L2L\tns_L2P\tns_M2P\tns_P2P\t\
lc_v_pairs\tlc_v_boxes";

/// The rows of one census.
fn rows(name: &str, kd: f64, tree: Tree, c: &LibraryCensus) -> String {
    let mut out = String::new();
    let (top, top_level) = c.top_per_rank();
    for l in &c.levels {
        let n = &l.census;
        let classes: Vec<String> = l.diagonal_classes.iter().map(|x| x.to_string()).collect();
        let dist: Vec<String> = n.v_by_distance.iter().map(|x| x.to_string()).collect();
        let ns: Vec<String> = l.modelled_ns.iter().map(|x| format!("{x:.6e}")).collect();
        writeln!(
            out,
            "{name}\t{kd}\t{:e}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{top}\t{top_level}\t\
             {}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t\
             {}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t\
             {}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t\
             {}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.epsilon,
            tree.tag(),
            isa_name(c.isa),
            c.npoints,
            c.side,
            c.c_leaf,
            c.max_points_per_leaf,
            c.max_leaf_points,
            c.waves_buffer_bytes,
            c.table_store_bytes.unwrap_or(0),
            l.level,
            l.width_lambda,
            l.ka,
            l.formula_degree,
            l.calibrated_degree,
            l.degree,
            l.translation,
            regime_name(l.regime),
            m2l_name(l.m2l),
            if classes.is_empty() {
                "-".into()
            } else {
                classes.join(",")
            },
            n.boxes,
            n.occupied,
            n.leaves,
            n.occupied_leaves,
            n.leaf_points,
            n.u_entries_occupied,
            n.v_entries,
            n.v_pairs(),
            n.w_entries_occupied,
            n.w_points,
            n.x_entries_occupied,
            n.x_points,
            n.p2p_pairs,
            dist.join(","),
            l.memory.held,
            l.memory.multipole_size,
            l.memory.multipoles,
            l.memory.locals,
            l.memory.signature_values.unwrap_or(0),
            l.n_phi.unwrap_or(0),
            l.signature_sources,
            l.signature_targets,
            l.diagonal_pairs,
            l.rcr_table_bytes,
            l.diagonal_table_bytes,
            l.matrix_table_bytes,
            l.plane_wave_table_bytes,
            ns.join("\t"),
            l.counts.m2l(tetraleaf_exec::cost::M2lUnit::Pairs),
            l.counts.v_boxes,
        )
        .unwrap();
    }
    out
}

/// Options: `--isa`, `--max-points`, `--threads`, `--c-leaf`, `--leaf`, `--unbounded`.
struct Options {
    isa: Option<Isa>,
    max_points: usize,
    min_points: usize,
    defaults_only: bool,
    threads: usize,
    c_leaf: Option<f64>,
    leaf: Option<usize>,
    unbounded: bool,
}

fn options(args: &[String]) -> Options {
    let mut o = Options {
        isa: None,
        max_points: usize::MAX,
        min_points: 0,
        defaults_only: false,
        threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
        c_leaf: None,
        leaf: None,
        unbounded: false,
    };
    let mut i = 0;
    while i < args.len() {
        let value = || args[i + 1].as_str();
        match args[i].as_str() {
            "--isa" => o.isa = Some(parse_isa(value())),
            "--max-points" => o.max_points = value().parse().unwrap(),
            "--threads" => o.threads = value().parse().unwrap(),
            "--c-leaf" => o.c_leaf = Some(value().parse().unwrap()),
            "--leaf" => o.leaf = Some(value().parse().unwrap()),
            "--min-points" => o.min_points = value().parse().unwrap(),
            "--defaults-only" => {
                o.defaults_only = true;
                i += 1;
                continue;
            }
            "--unbounded" => {
                o.unbounded = true;
                i += 1;
                continue;
            }
            other => panic!("option {other}"),
        }
        i += 2;
    }
    o
}

fn sweep<C: CommunicatorCollectives>(comm: &C, out: &Path, args: &[String]) {
    let o = options(args);
    std::fs::create_dir_all(out).unwrap();
    let class = o.isa.map_or_else(|| isa_name(Isa::detect()), isa_name);
    let suffix = if o.min_points > 0 { "-large" } else { "" };
    let path = out.join(format!("final-{class}{suffix}.tsv"));
    let mut text = format!("{HEADER}\n");
    let mut skipped = Vec::new();
    for (workload, kd, tree) in cases() {
        let n = npoints(&workload, kd);
        if n > o.max_points || n < o.min_points || (o.defaults_only && tree != Tree::Defaults) {
            skipped.push(format!("{} at kD = {kd} ({})", workload.name(), tree.tag()));
            continue;
        }
        let points = workload.points(kd);
        for eps in EPS {
            let s = settings(tree, o.isa, o.threads);
            match library::census(&points, kd, eps, s, comm) {
                Ok(c) => text.push_str(&rows(&workload.name(), kd, tree, &c)),
                Err(e) => {
                    let line = format!(
                        "# refused\t{}\t{kd}\t{eps:e}\t{}\t{e}\n",
                        workload.name(),
                        tree.tag()
                    );
                    eprint!("{line}");
                    text.push_str(&line);
                }
            }
            eprintln!("done {} kD {kd} {eps:e} {}", workload.name(), tree.tag());
            std::fs::write(&path, &text).unwrap();
        }
    }
    for s in &skipped {
        text.push_str(&format!(
            "# skipped (points outside [{}, {}]{})\t{s}\n",
            o.min_points,
            o.max_points,
            if o.defaults_only {
                ", defaults only"
            } else {
                ""
            }
        ));
    }
    std::fs::write(&path, &text).unwrap();
    println!("wrote {}", path.display());
}

/// The unbounded waves buffer on the headline cases.
fn waves<C: CommunicatorCollectives>(comm: &C, out: &Path, args: &[String]) {
    let o = options(args);
    std::fs::create_dir_all(out).unwrap();
    let class = o.isa.map_or_else(|| isa_name(Isa::detect()), isa_name);
    let path = out.join(format!("final-waves-{class}.tsv"));
    let mut text = format!("{HEADER}\n");
    for (workload, kd) in [
        (Workload::W1, 500.0),
        (Workload::W1, 1000.0),
        (Workload::w3_resolved(100.0), 100.0),
    ] {
        let points = workload.points(kd);
        for eps in [1e-6, 1e-8] {
            let mut s = settings(Tree::Defaults, o.isa, o.threads);
            s.plane_wave_budget = Some(usize::MAX);
            match library::census(&points, kd, eps, s, comm) {
                Ok(c) => text.push_str(&rows(&workload.name(), kd, Tree::Defaults, &c)),
                Err(e) => text.push_str(&format!(
                    "# refused\t{}\t{kd}\t{eps:e}\t{e}\n",
                    workload.name()
                )),
            }
            eprintln!("done waves {} kD {kd} {eps:e}", workload.name());
            std::fs::write(&path, &text).unwrap();
        }
    }
    println!("wrote {}", path.display());
}

fn probe<C: CommunicatorCollectives>(comm: &C, args: &[String]) {
    let kd: f64 = args[1].parse().unwrap();
    let eps: f64 = args[2].parse().unwrap();
    let workload = match args[0].as_str() {
        "W1" => Workload::W1,
        "W2" => Workload::W2,
        "W3" => Workload::w3_resolved(kd),
        "W3u" => Workload::W3 { n: 1_000_000 },
        other => panic!("workload {other}"),
    };
    let o = options(&args[3..]);
    let mut s = settings(Tree::Defaults, o.isa, o.threads);
    s.c_leaf = o.c_leaf;
    s.max_points_per_leaf = o.leaf;
    if o.unbounded {
        s.plane_wave_budget = Some(usize::MAX);
    }
    let c = library::census(&workload.points(kd), kd, eps, s, comm).expect("the build");
    let table = parse(&format!(
        "{HEADER}\n{}",
        rows(&workload.name(), kd, Tree::Defaults, &c)
    ));
    let mut out = String::new();
    level_table(&mut out, &table.cases.values().next().unwrap().1);
    println!(
        "{} at kD = {kd}, ε = {eps:e}, {}: N = {}, side {}, c_leaf {}, {} points per leaf, waves buffer {:.3} GiB",
        workload.name(),
        isa_name(c.isa),
        c.npoints,
        c.side,
        c.c_leaf,
        c.max_points_per_leaf,
        c.waves_buffer_bytes as f64 / GIB
    );
    println!("{out}");
}

// ---------------------------------------------------------------------------------------------
// The report: the TSV rows read back.

/// One level row, by column name.
#[derive(Clone, Debug)]
struct Row(BTreeMap<String, String>);

impl Row {
    fn s(&self, k: &str) -> &str {
        self.0.get(k).unwrap_or_else(|| panic!("column {k}"))
    }
    fn f(&self, k: &str) -> f64 {
        self.s(k)
            .parse()
            .unwrap_or_else(|_| panic!("{k} = {}", self.s(k)))
    }
    fn u(&self, k: &str) -> u64 {
        self.s(k).parse().unwrap()
    }
    fn ns(&self, kind: OperatorKind) -> f64 {
        self.f(&format!("ns_{}", kind.name()))
    }
    fn m2l_as_rcr(&self) -> f64 {
        self.u("v_pairs") as f64 * rcr_cost(self.u("degree") as usize, self.u("degree") as usize)
    }
    fn m2l_formula_rcr(&self) -> f64 {
        let p = self.u("formula_p") as usize;
        self.u("v_pairs") as f64 * rcr_cost(p, p)
    }
    fn m2l_hybrid(&self) -> Option<f64> {
        let n_phi = self.u("n_phi") as usize;
        if n_phi == 0 {
            return None;
        }
        let p = self.u("degree") as usize;
        let pp = (p + 1) as f64;
        let conv = 2.0 * pp.powi(3) + (2.0 * pp - 1.0).powi(2) * n_phi as f64;
        let d = self.u("diagonal_pairs");
        Some(
            (self.u("sig_sources") + self.u("sig_targets")) as f64 * conv
                + d as f64 * ((2 * p + 1) * n_phi) as f64
                + (self.u("v_pairs") - d) as f64 * rcr_cost(p, p),
        )
    }
    fn sig_bytes(&self) -> f64 {
        (self.u("signature_values") * 8) as f64
            * (self.u("sig_sources") + self.u("sig_targets")) as f64
    }
    fn tables(&self) -> f64 {
        (self.u("rcr_tables")
            + self.u("diagonal_tables")
            + self.u("matrix_tables")
            + self.u("plane_wave_tables")) as f64
    }
}

/// A case's key: (workload, kD, ε, tree, class).
type Key = (String, String, String, String, String);

struct Table {
    /// Per case: its order of appearance and its level rows.
    cases: BTreeMap<Key, (usize, Vec<Row>)>,
    refused: Vec<String>,
    skipped: Vec<String>,
}

fn parse(text: &str) -> Table {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let mut t = Table {
        cases: BTreeMap::new(),
        refused: Vec::new(),
        skipped: Vec::new(),
    };
    for line in lines {
        if line.starts_with("# refused") {
            t.refused.push(line.replace('\t', " "));
            continue;
        }
        if line.starts_with("# skipped") {
            t.skipped.push(line.replace('\t', " "));
            continue;
        }
        let row = Row(header
            .iter()
            .zip(line.split('\t'))
            .map(|(h, v)| (h.to_string(), v.to_string()))
            .collect());
        let key = (
            row.s("workload").to_string(),
            row.s("kd").to_string(),
            row.s("eps").to_string(),
            row.s("tree").to_string(),
            row.s("isa").to_string(),
        );
        let n = t.cases.len();
        t.cases.entry(key).or_insert((n, Vec::new())).1.push(row);
    }
    t
}

fn g(x: f64) -> String {
    if x == 0.0 {
        "0".into()
    } else if x >= 100.0 {
        format!("{x:.0}")
    } else if x >= 10.0 {
        format!("{x:.1}")
    } else if x >= 0.1 {
        format!("{x:.2}")
    } else {
        format!("{x:.1e}")
    }
}

fn eps_label(e: &str) -> String {
    let x: f64 = e.parse().unwrap();
    format!("10⁻{}", superscript((-x.log10()).round() as u32))
}

fn superscript(n: u32) -> String {
    n.to_string()
        .chars()
        .map(|c| {
            ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'][c.to_digit(10).unwrap() as usize]
        })
        .collect()
}

fn levels_with(rows: &[Row], pred: impl Fn(&Row) -> bool) -> String {
    let v: Vec<u64> = rows
        .iter()
        .filter(|r| pred(r))
        .map(|r| r.u("level"))
        .collect();
    match (v.first(), v.last()) {
        (None, _) => "–".into(),
        (Some(a), Some(b)) if a == b => a.to_string(),
        (Some(a), Some(b)) if (*b - *a) as usize + 1 == v.len() => format!("{a}–{b}"),
        _ => v
            .iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(", "),
    }
}

/// The per-level table of one case.
fn level_table(out: &mut String, rows: &[Row]) {
    writeln!(
        out,
        "| Level | Box | k a | p formula | p calibrated | p run | Occupied | Mean V | M2L | Regime | V on RCR | Multipoles MiB | Locals MiB | Signatures MiB | Tables MiB | M2L as RCR 10⁹ | M2L as run (H) 10⁹ | Modelled M2L s |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"
    )
    .unwrap();
    for r in rows.iter().filter(|r| r.u("level") >= 2) {
        let occ = r.u("occupied");
        let v = r.u("v_pairs");
        let mean_v = if occ > 0 { v as f64 / occ as f64 } else { 0.0 };
        let rcr = match r.m2l_hybrid() {
            Some(_) => format!(
                "{:.0} %",
                100.0 * (v - r.u("diagonal_pairs")) as f64 / v.max(1) as f64
            ),
            None => "–".into(),
        };
        writeln!(
            out,
            "| {} | {:.2} λ | {:.1} | {} | {} | {} | {} | {:.1} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            r.u("level"),
            r.f("width_lambda"),
            r.f("ka"),
            r.s("formula_p"),
            r.s("calibrated_p"),
            r.s("degree"),
            occ,
            mean_v,
            r.s("m2l"),
            r.s("regime"),
            rcr,
            g(r.u("multipoles") as f64 * 8.0 / MIB),
            g(r.u("locals") as f64 * 8.0 / MIB),
            if r.u("n_phi") > 0 { g(r.sig_bytes() / MIB) } else { "–".into() },
            g(r.tables() / MIB),
            g(r.m2l_as_rcr() / 1e9),
            r.m2l_hybrid().map_or("–".into(), |x| g(x / 1e9)),
            g(r.ns(OperatorKind::M2l) * 1e-9),
        )
        .unwrap();
    }
}

fn report(out: &Path, results: &Path) {
    let mut files: Vec<_> = std::fs::read_dir(out)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| {
            p.file_name()
                .unwrap()
                .to_string_lossy()
                .starts_with("final-")
        })
        .filter(|p| p.extension().is_some_and(|e| e == "tsv"))
        .collect();
    // A class's `-large` file after its own (its cases follow the small ones').
    files.sort_by_key(|p| {
        let name = p.file_stem().unwrap().to_string_lossy().to_string();
        (
            name.trim_end_matches("-large").to_string(),
            name.ends_with("-large"),
        )
    });
    let mut sweeps = BTreeMap::new();
    let mut waves = BTreeMap::new();
    for f in &files {
        let name = f.file_stem().unwrap().to_string_lossy().to_string();
        let table = parse(&std::fs::read_to_string(f).unwrap());
        if let Some(class) = name.strip_prefix("final-waves-") {
            waves.insert(class.to_string(), table);
        } else {
            let class = name.trim_start_matches("final-");
            let (class, large) = match class.strip_suffix("-large") {
                Some(c) => (c, true),
                None => (class, false),
            };
            let entry = sweeps.entry(class.to_string()).or_insert_with(|| Table {
                cases: BTreeMap::new(),
                refused: Vec::new(),
                skipped: Vec::new(),
            });
            merge(entry, table, large);
        }
    }
    // A skip that another file of the class ran is no skip.
    for t in sweeps.values_mut() {
        let ran: BTreeSet<String> = t
            .cases
            .keys()
            .map(|k| format!("{} at kD = {} ({})", k.0, k.1, k.3))
            .collect();
        t.skipped
            .retain(|line| !ran.iter().any(|r| line.ends_with(r.as_str())));
        // One line per case skipped by every file.
        let mut seen = BTreeSet::new();
        t.skipped.retain(|line| {
            let case = line.rsplit_once(") ").map_or(line.as_str(), |(_, c)| c);
            seen.insert(case.to_string())
        });
    }
    std::fs::create_dir_all(results).unwrap();
    for (class, table) in &sweeps {
        std::fs::write(
            results.join(format!("final-summary-{class}.md")),
            summary(class, table),
        )
        .unwrap();
        std::fs::write(
            results.join(format!("final-levels-{class}.md")),
            levels(class, table),
        )
        .unwrap();
        std::fs::write(
            results.join(format!("final-batches-{class}.md")),
            batches(class, table),
        )
        .unwrap();
        std::fs::write(
            results.join(format!("final-leaves-{class}.md")),
            leaves(class, table),
        )
        .unwrap();
    }
    std::fs::write(results.join("final-classes.md"), classes(&sweeps)).unwrap();
    if !waves.is_empty() {
        std::fs::write(results.join("final-waves.md"), waves_md(&waves)).unwrap();
    }
    println!("wrote the final pass's Markdown to {}", results.display());
}

/// Adds `other`'s cases after `into`'s (a `-large` file's cases after the small ones').
fn merge(into: &mut Table, other: Table, _large: bool) {
    let offset = into.cases.len();
    for (key, (i, rows)) in other.cases {
        into.cases.insert(key, (offset + i, rows));
    }
    into.refused.extend(other.refused);
    into.skipped.extend(other.skipped);
}

fn ordered(table: &Table) -> Vec<(&Key, &Vec<Row>)> {
    let mut v: Vec<_> = table.cases.iter().map(|(k, (i, r))| (k, i, r)).collect();
    v.sort_by_key(|(_, i, _)| **i);
    v.into_iter().map(|(k, _, r)| (k, r)).collect()
}

fn summary(class: &str, table: &Table) -> String {
    let mut out = format!(
        "# Census, final pass: every case ({class})\n\nGenerated by `examples/final_pass.rs report` (Helmholtz CH0.8b). One rank, the library's defaults unless the tree says `c1-n128` (c_leaf = 1, 128 points per leaf, the first pass's tree), built and never evaluated. Work: P2P in 10⁹ point pairs; M2L in 10⁹ complex multiply-adds by §7's convention (\"as RCR\": every V pair at 2P³, the library's degrees; \"H as run\": the levels with the diagonal form, conversions included); \"modelled s\": the cost model's constants of this class (`HelmholtzCosts`) times the library's counts, a model, not a measurement, given at 10⁻⁶ only, where its constants were fitted (CHA.7d2, CHA.7d3; extrapolated to 10⁻⁴ its Batched constant prices a pair at p = 9 at 9.2 µs). Memory in GiB of f64 values: the stores as built (the raised degrees included), the largest one level's signature scratch (sources and targets), the waves buffer as sized under the default budget at one rank per node, the tables (RCR, diagonal, M2L families' matrices, exponential M2L). Top: the first pass's rule (multipoles of levels 2 to the deepest within Phase 5S's 4,096 boxes), per rank and per node at 40 and 72 ranks.\n\n| Workload | kD | ε | tree | N | leaf levels | H levels | wave levels | P2P | M2L as RCR | M2L H as run | modelled P2P s | modelled leaf s | modelled M2M+L2L s | modelled M2L s | multipoles + locals | max signatures (level) | waves buffer | tables | top per rank MiB (level) | top per node GiB (40; 72) |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |\n"
    );
    for (key, rows) in ordered(table) {
        let r0 = &rows[0];
        // The cost model's constants were fitted at 10⁻⁶ (CHA.7d2, CHA.7d3): elsewhere "–".
        let fitted = key.2 == "1e-6";
        let modelled = |ns: f64| if fitted { g(ns * 1e-9) } else { "–".into() };
        let sum = |f: &dyn Fn(&Row) -> f64| rows.iter().map(f).sum::<f64>();
        let hyb = sum(&|r| r.m2l_hybrid().unwrap_or(0.0));
        let leaf = sum(&|r| {
            r.ns(OperatorKind::P2m)
                + r.ns(OperatorKind::L2p)
                + r.ns(OperatorKind::M2p)
                + r.ns(OperatorKind::P2l)
        });
        let (sig, sig_level) = rows
            .iter()
            .map(|r| (r.sig_bytes(), r.u("level")))
            .fold((0.0, 0), |a, b| if b.0 > a.0 { b } else { a });
        let top = r0.f("top_rank_bytes");
        writeln!(
            out,
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} ({}) | {}; {} |",
            key.0,
            key.1,
            eps_label(&key.2),
            key.3,
            r0.s("npoints"),
            levels_with(rows, |r| r.u("occupied_leaves") > 0),
            levels_with(rows, |r| r.s("regime") == "H"),
            levels_with(rows, |r| r.s("m2l").starts_with("PlaneWave")),
            g(sum(&|r| r.u("p2p_pairs") as f64) / 1e9),
            g(sum(&|r| r.m2l_as_rcr()) / 1e9),
            if hyb > 0.0 { g(hyb / 1e9) } else { "–".into() },
            modelled(sum(&|r| r.ns(OperatorKind::P2p))),
            modelled(leaf),
            modelled(sum(&|r| r.ns(OperatorKind::M2m) + r.ns(OperatorKind::L2l))),
            modelled(sum(&|r| r.ns(OperatorKind::M2l))),
            g(sum(&|r| (r.u("multipoles") + r.u("locals")) as f64 * 8.0) / GIB),
            if sig > 0.0 { format!("{} ({sig_level})", g(sig / GIB)) } else { "–".into() },
            g(r0.f("waves_buffer") / GIB),
            g(sum(&|r| r.tables()) / GIB),
            g(top / MIB),
            r0.s("top_level"),
            g(top * RANKS_PER_NODE[0] / GIB),
            g(top * RANKS_PER_NODE[1] / GIB),
        )
        .unwrap();
    }
    for line in table.refused.iter().chain(&table.skipped) {
        writeln!(out, "\n{line}").unwrap();
    }
    out
}

fn levels(class: &str, table: &Table) -> String {
    let mut out = format!(
        "# Census, final pass: per level ({class})\n\nGenerated by `examples/final_pass.rs report` (Helmholtz CH0.8b). Every case at 10⁻⁶ under the defaults, and W1 at kD = 500 and 1000 at every ε. \"Mean V\": V pairs between occupied boxes per occupied box; \"V on RCR\": the share of a diagonal level's V pairs in classes off the form; \"M2L as RCR\": §7's 2P³ per pair at the degree run; \"M2L as run (H)\": conversions, diagonal pairs and RCR pairs on the form's levels; \"Modelled M2L s\": the cost model's.\n"
    );
    for (key, rows) in ordered(table) {
        let main = key.2 == "1e-6" && key.3 == "defaults";
        let w1 = key.0 == "W1" && (key.1 == "500" || key.1 == "1000");
        if !(main || (w1 && key.3 == "defaults")) {
            continue;
        }
        writeln!(
            out,
            "\n## {} at kD = {}, ε = {} (N = {}, c_leaf {}, {} points per leaf)\n",
            key.0,
            key.1,
            eps_label(&key.2),
            rows[0].s("npoints"),
            rows[0].s("c_leaf"),
            rows[0].s("max_ppl")
        )
        .unwrap();
        level_table(&mut out, rows);
    }
    // The first pass's tree: the formula p against the calibrated, at 10⁻⁶.
    writeln!(
        out,
        "\n## The first pass's trees (c_leaf = 1, 128 points per leaf) at 10⁻⁶: M2L as RCR at the formula's p and at the degree run\n\n| Workload | kD | level | occupied | V pairs | p formula | p run | M2L as RCR, formula p, 10⁹ | M2L as RCR, p run, 10⁹ | M2L run | modelled M2L s |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"
    )
    .unwrap();
    for (key, rows) in ordered(table) {
        if key.3 != "c1-n128" || key.2 != "1e-6" {
            continue;
        }
        for r in rows
            .iter()
            .filter(|r| r.u("level") >= 2 && r.u("v_pairs") > 0)
        {
            writeln!(
                out,
                "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
                key.0,
                key.1,
                r.s("level"),
                r.s("occupied"),
                r.s("v_pairs"),
                r.s("formula_p"),
                r.s("degree"),
                g(r.m2l_formula_rcr() / 1e9),
                g(r.m2l_as_rcr() / 1e9),
                r.s("m2l"),
                g(r.ns(OperatorKind::M2l) * 1e-9)
            )
            .unwrap();
        }
    }
    out
}

fn batches(class: &str, table: &Table) -> String {
    let mut out = format!(
        "# Census, final pass: batch sizes of the diagonal form ({class})\n\nGenerated by `examples/final_pass.rs report` (Helmholtz CH0.8b). Every level with the diagonal form under the defaults: its degree, rings 2P − 1, N_φ as built (the host grid) and as a power of two, the occupied boxes converted S → F (sources) and F → R (targets), and the transforms of one level call, (2P − 1) per converted box each way.\n\n| Workload | kD | ε | level | p | rings | N_φ host | N_φ pow2 | sources | targets | transforms (S → F + F → R) |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |\n"
    );
    let mut n_phi = BTreeSet::new();
    for (key, rows) in ordered(table) {
        if key.3 != "defaults" {
            continue;
        }
        for r in rows.iter().filter(|r| r.u("n_phi") > 0) {
            let p = r.u("degree") as usize;
            let rings = 2 * p + 1;
            n_phi.insert(r.u("n_phi"));
            writeln!(
                out,
                "| {} | {} | {} | {} | {p} | {rings} | {} | {} | {} | {} | {} |",
                key.0,
                key.1,
                eps_label(&key.2),
                r.s("level"),
                r.s("n_phi"),
                n_phi_pow2(p),
                r.s("sig_sources"),
                r.s("sig_targets"),
                rings as u64 * (r.u("sig_sources") + r.u("sig_targets")),
            )
            .unwrap();
        }
    }
    if let (Some(a), Some(b)) = (n_phi.first(), n_phi.last()) {
        writeln!(out, "\nN_φ as built ranges from {a} to {b}.").unwrap();
    }
    out
}

fn leaves(class: &str, table: &Table) -> String {
    let mut out = format!(
        "# Census, final pass: leaf levels and their regimes ({class})\n\nGenerated by `examples/final_pass.rs report` (Helmholtz CH0.8b). Per case the occupied leaf levels, the widest occupied leaf in λ and k a, the levels in the high-frequency regime and the leaf levels among them (D11 as amended at CH4.3e accepts leaves at k a ≥ 2.8: a statement, not a test).\n\n| Workload | kD | ε | tree | leaf levels | widest leaf | its k a | H levels | H leaf levels |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- |\n"
    );
    let mut count: BTreeMap<(String, String), (usize, usize)> = BTreeMap::new();
    for (key, rows) in ordered(table) {
        let leaf: Vec<&Row> = rows.iter().filter(|r| r.u("occupied_leaves") > 0).collect();
        let widest = leaf.first().unwrap();
        let h_leaf = levels_with(rows, |r| r.u("occupied_leaves") > 0 && r.s("regime") == "H");
        let e = count.entry((key.3.clone(), key.2.clone())).or_default();
        e.0 += 1;
        if h_leaf != "–" {
            e.1 += 1;
        }
        writeln!(
            out,
            "| {} | {} | {} | {} | {} | {:.2} λ | {:.1} | {} | {} |",
            key.0,
            key.1,
            eps_label(&key.2),
            key.3,
            levels_with(rows, |r| r.u("occupied_leaves") > 0),
            widest.f("width_lambda"),
            widest.f("ka"),
            levels_with(rows, |r| r.s("regime") == "H"),
            h_leaf
        )
        .unwrap();
    }
    writeln!(
        out,
        "\n| tree | ε | trees | with an H leaf level |\n| --- | --- | --- | --- |"
    )
    .unwrap();
    for ((tree, eps), (n, h)) in &count {
        writeln!(out, "| {tree} | {} | {n} | {h} |", eps_label(eps)).unwrap();
    }
    out
}

/// The differences between the classes' choices on the cases every class ran.
fn classes(sweeps: &BTreeMap<String, Table>) -> String {
    let mut out = String::from(
        "# Census, final pass: the machine classes compared\n\nGenerated by `examples/final_pass.rs report` (Helmholtz CH0.8b). The defaults that read `Isa` (Batched's crossover, the waves' smallest degree, the diagonal form's costs and time rule, the near rules, the points per leaf) may choose differently per class. Per case run by more than one class: whether the trees, the degrees, the M2L per level and the V pairs agree, and where not, the levels that differ.\n\n",
    );
    let names: Vec<&String> = sweeps.keys().collect();
    writeln!(
        out,
        "Classes: {}.\n",
        names
            .iter()
            .map(|s| s.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    )
    .unwrap();
    writeln!(out, "| Workload | kD | ε | tree | classes | points per leaf | same leaves | M2L per level | differing levels |\n| --- | --- | --- | --- | --- | --- | --- | --- | --- |").unwrap();
    let mut keys: BTreeSet<(String, String, String, String)> = BTreeSet::new();
    for t in sweeps.values() {
        for k in t.cases.keys() {
            keys.insert((k.0.clone(), k.1.clone(), k.2.clone(), k.3.clone()));
        }
    }
    let mut same = 0;
    let mut total = 0;
    for k in keys {
        let runs: Vec<(&String, &Vec<Row>)> = sweeps
            .iter()
            .filter_map(|(c, t)| {
                t.cases
                    .iter()
                    .find(|(kk, _)| {
                        (kk.0.as_str(), kk.1.as_str(), kk.2.as_str(), kk.3.as_str())
                            == (k.0.as_str(), k.1.as_str(), k.2.as_str(), k.3.as_str())
                    })
                    .map(|(_, (_, r))| (c, r))
            })
            .collect();
        if runs.len() < 2 {
            continue;
        }
        total += 1;
        let sig = |r: &Vec<Row>| -> Vec<String> {
            r.iter()
                .map(|x| {
                    format!(
                        "{}:{}:{}:{}",
                        x.s("level"),
                        x.s("m2l"),
                        x.s("degree"),
                        x.s("v_pairs")
                    )
                })
                .collect()
        };
        let leaves =
            |r: &Vec<Row>| -> Vec<u64> { r.iter().map(|x| x.u("occupied_leaves")).collect() };
        let base = sig(runs[0].1);
        let all_same = runs.iter().all(|(_, r)| sig(r) == base);
        let same_leaves = runs.iter().all(|(_, r)| leaves(r) == leaves(runs[0].1));
        let mut differing = BTreeSet::new();
        for (_, r) in &runs[1..] {
            for (a, b) in r.iter().zip(runs[0].1.iter()) {
                if a.s("m2l") != b.s("m2l") || a.s("degree") != b.s("degree") {
                    differing.insert(format!(
                        "{}: {}",
                        a.s("level"),
                        runs.iter()
                            .map(|(c, rr)| format!(
                                "{c} {}",
                                rr.iter()
                                    .find(|x| x.s("level") == a.s("level"))
                                    .map_or("–", |x| x.s("m2l"))
                            ))
                            .collect::<Vec<_>>()
                            .join(" / ")
                    ));
                }
            }
        }
        if all_same {
            same += 1;
        }
        writeln!(
            out,
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            k.0,
            k.1,
            eps_label(&k.2),
            k.3,
            runs.iter()
                .map(|(c, _)| c.as_str())
                .collect::<Vec<_>>()
                .join(", "),
            runs.iter()
                .map(|(_, r)| r[0].s("max_ppl").to_string())
                .collect::<Vec<_>>()
                .join(" / "),
            if same_leaves { "yes" } else { "no" },
            if all_same { "same" } else { "differ" },
            if differing.is_empty() {
                "–".into()
            } else {
                differing.into_iter().collect::<Vec<_>>().join("; ")
            }
        )
        .unwrap();
    }
    writeln!(out, "\n{same} of {total} cases run by more than one class choose the same M2L, degrees and V pairs on every level.").unwrap();
    out
}

fn waves_md(waves: &BTreeMap<String, Table>) -> String {
    let mut out = String::from(
        "# Census, final pass: the waves buffer unbounded\n\nGenerated by `examples/final_pass.rs report` (Helmholtz CH0.8b). The headline cases with `plane_wave_budget(usize::MAX)` (every box of a level in the buffer), against the default budget's buffer in the sweep. GiB of f64 values.\n\n| class | Workload | kD | ε | wave levels | waves buffer unbounded GiB | multipoles + locals GiB |\n| --- | --- | --- | --- | --- | --- | --- |\n",
    );
    for (class, t) in waves {
        for (key, rows) in ordered(t) {
            writeln!(
                out,
                "| {class} | {} | {} | {} | {} | {} | {} |",
                key.0,
                key.1,
                eps_label(&key.2),
                levels_with(rows, |r| r.s("m2l").starts_with("PlaneWave")),
                g(rows[0].f("waves_buffer") / GIB),
                g(rows
                    .iter()
                    .map(|r| (r.u("multipoles") + r.u("locals")) as f64 * 8.0)
                    .sum::<f64>()
                    / GIB),
            )
            .unwrap();
        }
        for line in &t.refused {
            writeln!(out, "\n{line}").unwrap();
        }
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(String::as_str) == Some("report") {
        report(Path::new(&args[1]), Path::new(&args[2]));
        return;
    }
    // The library's builder asks for `Funneled` (its pool's threads).
    let (universe, _) =
        mpi::initialize_with_threading(mpi::Threading::Funneled).expect("MPI initialises once");
    let world = universe.world();
    assert_eq!(world.size(), 1, "the census runs on one rank");
    match args.first().map(String::as_str) {
        Some("sweep") => sweep(&world, Path::new(&args[1]), &args[2..]),
        Some("waves") => waves(&world, Path::new(&args[1]), &args[2..]),
        Some("probe") => probe(&world, &args[1..]),
        _ => eprintln!(
            "usage: final_pass sweep <out> [options] | waves <out> [options] | report <out> <results> | probe <W1|W2|W3|W3u> <kD> <eps> [options]"
        ),
    }
}
