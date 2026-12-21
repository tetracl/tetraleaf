//! M1 acceptance. The harness writes one whitespace table per criterion in M1_RESULTS.
//! A line is the complete case key followed by the columns destructured at its use.
//! MPI scenarios export observations separately. Only child processes initialise MPI.

use std::{collections::BTreeMap, fs, path::PathBuf};

#[test]
fn summary_controls() {
    let check = |text: &str| {
        let mut rows = Rows::parse(text);
        let _: [f64; 2] = rows.take("case");
        rows.finish();
    };
    check("case 1 2");
    let corrupt = "|case 1 2\ncase 1 2|case -1 2|case abc 2|case NaN 2|case 1 inf|other 1 2|case 1\
                   |case 1 2 3|case 1 2\nextra 1 2";
    for bad in corrupt.split('|') {
        assert!(std::panic::catch_unwind(|| check(bad)).is_err(), "{bad}");
    }
}

#[test]
fn comparison_controls() {
    assert!(!same(&[1; 4], &[1; 4]));
    assert!(floor(1., [3., 0., 1., 1., 0., 0.]));
    assert!(!floor(1., [4., 1., 2., 2., 1., 1.]));
    assert!(same(&[1; 8], &[1; 8]));
    assert!(!same(&[0; 8], &[1; 8]) && !same(&[], &[]));
    assert!(floor(1., [4., 0., 1., 1., 0., 0.]));
    assert!(floor(1., [3., 1., 2., 3., 1., 2.]));
    assert!(!floor(1., [3., 1., 2., 3., 1., 1.]));
    assert!(!floor(1., [4., 0., 1., 2., 0., 0.]));
    assert!(!floor(1., [4., 1., 1., 2., 0., 1.]));
    assert!(!floor(1., [4., 1., 2., 1., 1., 0.]));
    assert!(!floor(1., [3., 1., 2., 3., 0., 2.]));
    let mut row = [
        3., 41., 41., 1., 1., 100., 0., 1., 1., 2., 1., 0.000441, 0.000271,
    ];
    assert!(priced(40, [10_000., 0.], row));
    for i in [8, 9, 11, 12] {
        let mut bad = row;
        bad[i] = 0.;
        assert!(!priced(40, [10_000., 0.], bad));
    }
    row[10] = 0.;
    assert!(!priced(40, [10_000., 0.], row));
    row[2] = 40.;
    row[10] = 1.;
    assert!(!priced(40, [10_000., 0.], row));
    let residual = [
        3., 41., 41., 1., 1., 0., 1., 1., 1., 2., 2., 0.004410, 0.000061,
    ];
    assert!(priced(40, [100_000., 0.], residual));
    assert!(ownership(4, [1., 2., 1., 1., 4., 2.]));
    assert!(!ownership(4, [1., 2., 1., 1., 4., 1.]));
    assert!(!ownership(4, [1., 2., 4., 0., 1., 2.]));
    assert!(historical("//! 2026-01-12") && historical("//! took 1.2 ms"));
    assert!(!historical(
        "//! 3 s ρ² and §3.15's rank 0's layout and 1/s and 24, s = 1"
    ));
    assert!(!historical("/// tuning_budget: 10 s") && !historical("//! phase-4s-t9"));
    assert!(historical("/// took 12ms") && historical("//! 8 μs"));
    assert!(historical("// took 1.2 ms (at least twice as fast)"));
    assert!(historical("/*! (took 1.2 s) */") && historical("//! took 14 s + setup"));
    assert!(historical("/// tuning_budget: 10 s, took 1e3 ms"));
    assert!(!historical(
        r#"let url = "https://example.com/2026-01-12";"#
    ));
    assert!(!historical(r#"let s = "/* took 1.2 ms */";"#));
    assert!(!historical(r##"let s = r#"// 2026-01-12"#;"##));
    assert!(historical("let x = 1; // took 1.2 ms"));
    assert!(historical("let x = 1; // 2026-01-12"));
    assert!(historical("let x = /*foo*/ 1; //1.2 ms"));
    assert!(!historical("let x = /* 10 */ f(); // s is the scale"));
    assert!(!historical("/* x */ // Calibration: 1.2 ms"));
    assert!(!historical("/* outer /* inner */"));
    assert!(historical("/* outer /* 1.2 ms */"));
    assert!(!historical_lines("/* header\n * took 1.2 ms\n */").is_empty());
    assert!(historical_lines("let s = \"/*\n2026-01-12\n*/\";").is_empty());
    // G16: --release on Cascade Lake shifts complex_floor excesses by ~3.8e-18 against opt-level 1.
    let release_a3 = "\
w1-100000-leaf2-30+1000i-1e-8 3 1 3.1364865004017036e-8 2.7528548412522494e-8 2.1364865004017037e-8 1.7528548412522495e-8
w1-100000-leaf2-30+1000i-3e-8 3 1 3.1318876170546365e-8 2.9125537788635742e-8 1.3188761705463652e-9 0.0
";
    check_complex_floor(Rows::parse(release_a3));
    let drifted_a3 = "\
w1-100000-leaf2-30+1000i-1e-8 3 1 3.136486700025269e-8 2.7528548411681464e-8 2.136486700025269e-8 1.7528548411681464e-8
w1-100000-leaf2-30+1000i-3e-8 3 1 3.1318876170546365e-8 2.9125537788635742e-8 1.3188761705463652e-9 0.0
";
    assert!(std::panic::catch_unwind(|| check_complex_floor(Rows::parse(drifted_a3))).is_err());
    assert!(within_rcr(1., 1.1) && !within_rcr(1., 1.11));
    assert!(wins(128., 1., 2., 2., 1.));
    assert!(wins(256., 4., 1., 1., 2.));
    assert!(!wins(128., 4., 1., 1., 2.));
    assert!(!wins(64., 1., 1., 1., 1.));
    assert!(!floor(1., [2., 0., 1., 1., 0., 0.]));
    assert!(!ownership(4, [1., 2., 1., 1., 1., 2.]));
    assert!(!ownership(4, [1., 2., 1., 2., 1., 2.]));
    let slow = "1 2 2 1 1 2 2 1 1 2";
    let first = || d9(&mut Rows::parse(&format!("case {slow}")), "case");
    assert!(std::panic::catch_unwind(first).is_err());
    let mut rows = Rows::parse(&format!("case {slow}\ncase-repeat {slow}"));
    assert!(!d9(&mut rows, "case"));
    assert!(throughput([9., 10.]) && !throughput([8., 10.]));
    assert!(spread([10., 13., 13., 9., 10., 13., 13., 11., 12., 13.]));
    assert!(!spread([10., 14., 14., 9., 10., 14., 14., 11., 12., 1.]));
}

#[test]
fn cuda_controls() {
    assert!(decision(false, [0., 0.]) && !decision(false, [0., 1.]));
    assert!(!decision(true, [0., 0.]));
    let mut table = String::new();
    cuda_cases(|key, small, _| {
        table.push_str(&format!("{key} 100 90 90 99 101 90 1 1 128 256 0\n"));
        if small {
            table.push_str(&format!("{key}-full 0\n"));
        }
    });
    let check = |data: &str| {
        let mut rows = Rows::parse(data);
        let pass = cuda(&mut rows);
        rows.finish();
        pass
    };
    assert!(check(&table));
    let unchanged: Vec<_> = table.lines().filter(|l| !l.contains("-full")).collect();
    let unchanged = unchanged.join("\n");
    let noop = unchanged.replace("128 256", "128 128");
    assert!(std::panic::catch_unwind(|| decision(check(&noop), [0., 0.])).is_err());
    assert!(!check(&table.replace("99 101", "99 120")));
    assert!(!check(&table.replacen("90 90", "104 104", 1)));
    assert!(!check(&table.replacen("256 0", "256 1", 1)));
    let key = "w2-500-99999-1e-6-full";
    assert!(!check(
        &table.replace(&format!("{key} 0"), &format!("{key} 2e-6"))
    ));

    let mut sweep = String::new();
    for case in ["w1-500", "w2-500", "w3u-200", "cube-10", "clus-10"] {
        let small = if case == "w2-500" { 99_999 } else { 100_000 };
        for n in [small, 1_000_000, 10_000_000] {
            for leaf in [64, 128, 256, 512, 1024] {
                let time = if leaf == 256 { 1 } else { 2 };
                sweep.push_str(&format!("{case}-{n}-{leaf} 1 {time} 0\n"));
            }
        }
    }
    table.push_str("decision 1 0\n");
    let replay = |s: &str, t: &str| check_device_leaves(Rows::parse(s), Rows::parse(t));
    replay(&sweep, &table);
    for bad in [
        sweep.replace("-256 1 1", "-256 1 3"),
        sweep.replacen("-64 1 2", "-64 0 2", 1),
        sweep.replacen("-64 1 2", "-64 1 0", 1),
        sweep.lines().skip(1).collect::<Vec<_>>().join("\n"),
        format!("{sweep}extra 1 2 0"),
    ] {
        assert!(std::panic::catch_unwind(|| replay(&bad, &table)).is_err());
    }
    for bad in [
        table.replacen("128 256", "64 256", 1),
        table.replace("decision 1 0", "decision 1 1"),
    ] {
        assert!(std::panic::catch_unwind(|| replay(&sweep, &bad)).is_err());
    }
}

struct Rows(BTreeMap<String, Vec<f64>>);

fn results(name: &str) -> PathBuf {
    PathBuf::from(std::env::var_os("M1_RESULTS").expect("missing M1_RESULTS")).join(name)
}

impl Rows {
    fn read(id: &str) -> Self {
        Self::parse(&fs::read_to_string(results(id)).unwrap())
    }

    fn parse(text: &str) -> Self {
        let mut rows = BTreeMap::new();
        for line in text.lines() {
            let mut fields = line.split_whitespace();
            let key = fields.next().unwrap();
            let values: Vec<f64> = fields.map(|s| s.parse().unwrap()).collect();
            assert!(values.iter().all(|x| x.is_finite() && *x >= 0.), "{line}");
            let prior = rows.insert(key.to_owned(), values);
            assert!(prior.is_none(), "duplicate {key}");
        }
        Self(rows)
    }

    fn take<const N: usize>(&mut self, key: &str) -> [f64; N] {
        let row = self
            .0
            .remove(key)
            .unwrap_or_else(|| panic!("missing {key}"));
        row.try_into()
            .unwrap_or_else(|v| panic!("{key} needs {N} fields, got {v:?}"))
    }

    fn finish(self) {
        assert!(self.0.is_empty(), "unexpected rows {:?}", self.0.keys());
    }
}

// Raw u64 words in original point order (CONVENTIONS §3.13, §3.15), never
// rounded fields or aggregate checksums. Compare one vector at a time.
fn identical(case: &str, reference: &str, candidate: &str) {
    let read = |side| {
        fs::read(results(&format!("{case}.{side}")))
            .unwrap_or_else(|e| panic!("{case}.{side}: {e}"))
    };
    assert!(same(&read(reference), &read(candidate)), "{case}");
}

fn same(a: &[u8], b: &[u8]) -> bool {
    !a.is_empty() && a.len().is_multiple_of(8) && a == b
}

const HOSTS: [usize; 2] = [40, 72]; // AVX-512, NEON
const EPS: [&str; 2] = ["1e-6", "1e-8"];
const GROUP_B: &str = "w1-100 w1-500 w2-100 w2-500 w3-100 w3u-200 cube-10 clus-10 dp-w1-100";

// CHA.7d3 §§1, 2.1 and group D §8. Exercise the fitted steps and
// translation hinges outside the range of the two small trees.
fn fitted_thresholds() {
    use tetraleaf_exec::fmm::OperatorKind::{L2l, M2l, M2m};
    use tetraleaf_exec::helmholtz::rules::{
        HELMHOLTZ_COSTS_AVX2, HELMHOLTZ_COSTS_NEON as neon, HELMHOLTZ_COSTS_X86 as x86,
        YUKAWA_COSTS_AVX2, YUKAWA_COSTS_NEON as y_neon, YUKAWA_COSTS_X86 as y_x86,
    };
    use tetraleaf_exec::helmholtz::{
        HelmholtzCosts,
        LevelM2l::{Batched, Dense, Diagonal, Rotation},
        LevelWork,
    };

    assert_eq!(
        HELMHOLTZ_COSTS_AVX2,
        HelmholtzCosts {
            p2p: 9.37744,
            ..x86
        }
    );
    assert_eq!(
        YUKAWA_COSTS_AVX2,
        HelmholtzCosts {
            p2p: 7.382,
            ..y_x86
        }
    );
    let level = |q: usize, m2l| LevelWork {
        degree: q - 1,
        translation: q - 1,
        m2l,
        skipped: [false; 8],
        v_boxes: 1,
    };
    let pair = |model: HelmholtzCosts, q, form| {
        model.level_costs(&[level(q, form)], true)[0].alpha[M2l as usize]
    };
    for (model, form, k, base, step) in [
        (x86, Dense, 18, 6.0531, 0.588415),
        (neon, Dense, 18, 2.01483, 0.508521),
        (neon, Batched, 18, 0.923332, 0.392894),
        (y_x86, Dense, 21, 2.84565, 0.293427),
        (y_x86, Batched, 21, 0.494578, 0.317465),
        (y_neon, Dense, 21, 0.499458, 0.63036),
        (y_neon, Batched, 25, 0.339835, 0.190833),
    ] {
        assert_eq!(pair(model, k - 1, form), base * ((k - 1) as f64).powi(4));
        assert_eq!(pair(model, k, form), (base + step) * (k as f64).powi(4));
    }
    // Group C §7 superseded only NEON's q step. One V box is below K.
    for (q, step) in [(89, 0.), (90, 33.4202)] {
        let diagonal = Diagonal { share: 1. };
        let x = q as f64;
        assert_eq!(
            pair(x86, q, diagonal),
            x * x * (9.84833 + 0.535735 * x) + step * x * x
        );
        assert_eq!(pair(neon, q, diagonal), x * x * (3.56835 + 0.228665 * x));
        assert_eq!(pair(neon, q, Rotation), 2.53958 * x * x * x);
    }
    // Q crosses each knee. The smaller translation uses q=2, or p=0
    // for the top M2M. M2M is priced at the parent, L2L at the child.
    for big in [118, 119, 130, 131] {
        let cube = (big as f64).powi(3);
        let h118 = (cube - 118_f64.powi(3)).max(0.);
        let h130 = (cube - 130_f64.powi(3)).max(0.);
        let levels = [level(1, Rotation), level(big, Rotation), level(2, Rotation)];
        let a = x86.level_costs(&levels, true);
        let b = neon.level_costs(&levels, true);
        assert_eq!(a[0].alpha[M2m as usize], 2.29667 * cube + 3.52019 * h130);
        assert_eq!(
            a[1].alpha[M2m as usize],
            2980.3 + 2.46224 * cube + 5.86414 * 8. + 1.10521 * h118
        );
        assert_eq!(
            a[2].alpha[L2l as usize],
            6504.48 + 3.8649 * cube + 3.99546 * h130
        );
        assert_eq!(
            b[1].alpha[M2m as usize],
            2115.14 + 1.01331 * cube + 1.5658 * 8. + 0.253669 * h118
        );
        assert_eq!(
            b[2].alpha[L2l as usize],
            796.321 + 1.27418 * cube + 1.69502 * 8. + 1.3051 * h118
        );
    }
}

struct Observations {
    dir: PathBuf,
    temporary: bool,
}

impl Drop for Observations {
    fn drop(&mut self) {
        if self.temporary {
            let _ = fs::remove_dir_all(&self.dir);
        }
    }
}

// A1 and A2 run the selected scenarios live unless replaying an explicit
// export. Cargo selects the current executable. A2 preserves rank order
// across launches and needs MPI loopback sockets and an external timeout.
fn observations(id: &str, ranks: &[usize]) -> Observations {
    if let Some(dir) = std::env::var_os("M1_RESULTS") {
        return Observations {
            dir: dir.into(),
            temporary: false,
        };
    }
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap();
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "{id}-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir(&dir).unwrap();
    let files = Observations {
        dir,
        temporary: true,
    };
    for &n in ranks {
        let mut cargo = std::process::Command::new(env!("CARGO"));
        cargo
            .current_dir(root)
            .args([
                "test",
                "--locked",
                "-p",
                "tetraleaf-exec",
                "--test",
                "helmholtz_fmm",
            ])
            .env_remove("TETRALEAF_A1_ONLY")
            .env_remove("TETRALEAF_A2_ONLY")
            .env("M1_RESULTS", &files.dir)
            .env(format!("TETRALEAF_{id}_ONLY"), &files.dir);
        if n > 1 {
            let flags = std::env::var("MPIRUN_FLAGS").unwrap_or_else(|_| {
                if cfg!(target_os = "macos") {
                    "--mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0".into()
                } else {
                    String::new()
                }
            });
            let mut runner = vec!["timeout", "-k", "30", "900", "mpirun"];
            runner.extend(flags.split_whitespace());
            if cfg!(target_os = "macos") {
                assert!(n <= 6);
                for (key, value) in [
                    ("--host", "localhost:6"),
                    ("--map-by", "slot"),
                    ("--bind-to", "none"),
                ] {
                    if !runner.iter().any(|arg| arg.split('=').next() == Some(key)) {
                        runner.extend([key, value]);
                    }
                }
            } else {
                // Open MPI 4 and 5 respectively, as in the MPI CI jobs.
                cargo
                    .env("OMPI_MCA_rmaps_base_oversubscribe", "1")
                    .env("PRTE_MCA_rmaps_default_mapping_policy", ":oversubscribe");
            }
            let count = n.to_string();
            runner.extend(["-n", &count]);
            cargo
                .arg("--config")
                .arg(format!("target.'cfg(unix)'.runner={runner:?}"));
        }
        if !cfg!(debug_assertions) {
            cargo.arg("--release");
        }
        if std::env::var_os("RUST_MIN_STACK").is_none() {
            cargo.env("RUST_MIN_STACK", "8388608");
        }
        if cfg!(target_os = "macos") && std::env::var_os("HWLOC_COMPONENTS").is_none() {
            cargo.env("HWLOC_COMPONENTS", "-darwin");
        }
        let status = cargo
            .stdin(std::process::Stdio::null())
            .args(["--", "--test-threads=1", "--nocapture"])
            .status()
            .unwrap();
        assert!(status.success(), "helmholtz_fmm failed: {status}");
    }
    files
}

#[test]
fn m1_cost_model() {
    use tetraleaf_exec::fmm::OperatorKind::{L2p, M2l, P2m, P2p};
    use tetraleaf_exec::helmholtz::rules::{
        HELMHOLTZ_COSTS_AVX2, HELMHOLTZ_COSTS_NEON, HELMHOLTZ_COSTS_X86, YUKAWA_COSTS_AVX2,
        YUKAWA_COSTS_NEON, YUKAWA_COSTS_X86, helmholtz_costs, helmholtz_costs_for,
    };
    use tetraleaf_exec::helmholtz::{
        LevelM2l, LevelWork,
        WavenumberKind::{Complex, Real, Yukawa},
    };
    use tetraleaf_exec::operator::Isa::{Avx2, Avx512, Neon};

    // CHA.7d2-d5. Prices in ns, q=10. Group D §8 and group C §7.
    let level = |v_boxes| LevelWork {
        degree: 9,
        translation: 9,
        m2l: LevelM2l::Diagonal { share: 1. },
        skipped: [false; 8],
        v_boxes,
    };
    let cost = helmholtz_costs(Avx512).level_costs(&[level(1)], true)[0];
    assert_eq!(cost.alpha[P2m as usize], 247.852 + 1.92976 * 10. * 10.);
    // CHA.7d3 §1. A rank pays the Batched call once if it has any V rows.
    let batched = LevelWork {
        m2l: LevelM2l::Batched,
        ..level(2)
    };
    let cost = helmholtz_costs(Avx512).level_costs(&[batched], true)[0];
    assert_eq!(cost.alpha[M2l as usize], 1.15969 * 10000.);
    assert_eq!(cost.m2l_boxes(0), 0.);
    assert_eq!(cost.m2l_boxes(2), 567.077 * 10000.);

    // d3: dispatch the complete tables, including for complex k.
    for (isa, host, screened) in [
        (Avx512, HELMHOLTZ_COSTS_X86, YUKAWA_COSTS_X86),
        (Avx2, HELMHOLTZ_COSTS_AVX2, YUKAWA_COSTS_AVX2),
        (Neon, HELMHOLTZ_COSTS_NEON, YUKAWA_COSTS_NEON),
    ] {
        assert_eq!(helmholtz_costs(isa), host);
        assert_eq!(helmholtz_costs_for(isa, Real), host);
        assert_eq!(helmholtz_costs_for(isa, Complex), host);
        assert_eq!(helmholtz_costs_for(isa, Yukawa), screened);
    }
    // d4: independently price the fitted Yukawa RCR and P2P terms.
    for (isa, real, yukawa, rotation) in [
        (Avx512, 4.58016, 3.33375, 3.87719),
        (Avx2, 9.37744, 7.382, 3.87719),
        (Neon, 11.2386, 7.72498, 1.46556),
    ] {
        assert_eq!(helmholtz_costs(isa).p2p, real);
        let model = helmholtz_costs_for(isa, Yukawa);
        assert_eq!(model.p2p, yukawa);
        let rcr = LevelWork {
            m2l: LevelM2l::Rotation,
            ..level(1)
        };
        let price = model.level_costs(&[rcr], true)[0];
        assert_eq!(price.alpha[M2l as usize], rotation * 10. * 10. * 10.);
        assert_eq!(price.alpha[P2p as usize], yukawa);
    }
    // d5: q=10 brackets K, q=26 hits K exactly (2,610 boxes).
    assert_eq!(HELMHOLTZ_COSTS_NEON.diagonal_cache, [10.4363, 1764360.]);
    let boundary = LevelWork {
        degree: 25,
        ..level(2610)
    };
    let neon = helmholtz_costs(Neon).level_costs(&[boundary], true)[0];
    assert_eq!(
        neon.alpha[M2l as usize],
        676. * (3.56835 + 0.228665 * 26.) + 10.4363 * 26. * 26.
    );
    assert_eq!(neon.m2l_box, 676. * (14.8668 * 26.));
    let mixed = LevelWork {
        m2l: LevelM2l::Diagonal { share: 0.5 },
        ..level(17644)
    };
    let price = helmholtz_costs(Neon).level_costs(&[mixed], true)[0];
    let diagonal = 100. * (3.56835 + 0.228665 * 10.) + 10.4363 * 10. * 10.;
    assert_eq!(
        price.alpha[M2l as usize],
        0.5 * diagonal + 0.5 * (2.53958 * 10. * 10. * 10.)
    );
    for (boxes, extra) in [(17643, 0.), (17644, 10.4363)] {
        let cost = helmholtz_costs(Neon).level_costs(&[level(boxes)], true)[0];
        assert_eq!(
            cost.alpha[M2l as usize],
            100. * (3.56835 + 0.228665 * 10.) + extra * 10. * 10.
        );
    }
    fitted_thresholds();
    let files = observations("A1", &[1]);
    for (case, points) in [("cube", 1500), ("sphere", 1000)] {
        for settings in ["default_builder", "defaults"] {
            let key = format!("check_level_counts-{case}-{settings}");
            let read = |side| {
                fs::read(files.dir.join(format!("{key}.{side}")))
                    .unwrap_or_else(|e| panic!("{key}.{side}: {e}"))
            };
            let plan = read("plan");
            let hand = read("hand-prices");
            assert!(same(&plan, &read("report")), "{key} counts");
            assert!(same(&hand, &read("level-costs")), "{key} prices");
            // Nine counts and ten prices per level. The leaves account for
            // every input point exactly once, even on an adaptive tree.
            assert!(plan.len().is_multiple_of(9 * 8));
            assert_eq!(hand.len(), plan.len() / 9 * 10);
            let word = |bytes: &[u8; 8]| u64::from_le_bytes(*bytes);
            for kind in [P2m, L2p] {
                let total: u64 = plan
                    .as_chunks::<8>()
                    .0
                    .iter()
                    .skip(kind as usize)
                    .step_by(9)
                    .map(word)
                    .sum();
                assert_eq!(total, points, "{key} {kind}");
            }
            assert!(hand.as_chunks::<8>().0.iter().all(|bytes| {
                let price = f64::from_bits(word(bytes));
                price.is_finite() && price >= 0.
            }));
        }
    }
}

fn output_words(path: PathBuf, count: usize) -> Vec<u8> {
    let bytes = fs::read(&path).unwrap_or_else(|e| panic!("{path:?}: {e}"));
    assert!(valid_words(&bytes, count), "{path:?}");
    bytes
}

fn valid_words(bytes: &[u8], count: usize) -> bool {
    bytes.len() == count * size_of::<f64>()
        && bytes
            .as_chunks::<8>()
            .0
            .iter()
            .all(|&x| f64::from_le_bytes(x).is_finite())
}

#[test]
fn m1_distributed_build() {
    let files = observations("A2", &[1, 2, 4]);
    let route = |scenario: &str, path: &str, n: usize| {
        // Real and imaginary parts of the potential and gradient triple.
        let read = |side: &str| output_words(files.dir.join(format!("{scenario}.{side}")), n * 8);
        let reference = read("direct-1");
        for ranks in [1, 2, 4] {
            assert!(
                same(&reference, &read(&format!("{path}-{ranks}"))),
                "{scenario} at {ranks}"
            );
        }
    };
    route("check_routing-cube", "tree", 1500);
    route("check_routing-sphere", "tree", 1000);
    route("check_work_cut-blob", "routed-cut", 3000);
    route("check_work_cut-blob-defaults", "routed-cut", 3000);
}

fn floor(eps: f64, [iprec, limited, sample, full, sample_excess, full_excess]: [f64; 6]) -> bool {
    let missed = sample > eps || full > eps;
    iprec >= 3.
        && iprec.fract() == 0.
        && limited == if missed { 1. } else { 0. }
        && (iprec == 3. || !missed) // A limitation reports the retained iprec 3 result.
        && sample_excess == (sample - eps).max(0.)
        && full_excess == (full - eps).max(0.)
}

// CONVENTIONS §3.15. At z = 1 the angular average is exact.
// Isolate the retained radial error on the stress case's levels 6 and 7.
#[test]
fn complex_floor_axial_gradient() {
    use tetraleaf_math::Complex;
    use tetraleaf_ref::helmholtz::p2p::direct_sum;
    use tetraleaf_tables::helmholtz::plane_wave::{Precision, Quadrature};

    let kappa = Complex::new(0.46875339592216536, 15.625113197405512);
    for (k, domain, interval) in [
        (kappa, 259, 3.895e-5..3.905e-5),
        (kappa * 0.5, 212, 5.575e-10..5.585e-10),
    ] {
        let q = Quadrature::new(k, Precision::Iprec3).unwrap();
        assert_eq!(q.domain(), domain);
        let axial: Complex<f64> = q
            .lambda()
            .iter()
            .zip(q.weights())
            .map(|(&l, &w)| -l * w * (-l).exp())
            .sum();
        let zero = Complex::default();
        let mut gradient = [[zero; 3]];
        direct_sum(
            k,
            &[[0.; 3]],
            &[Complex::new(1., 0.)],
            &[[0., 0., 1.]],
            &mut [zero],
            Some(&mut gradient),
        );
        let exact = gradient[0][2];
        let relative = (axial - exact).norm() / exact.norm();
        // Rounding intervals of the reported three significant digits.
        assert!(interval.contains(&relative), "{domain}: {relative:e}");
    }
}

// The large-λ tail of the rejected domain 212 refinement increases the
// corner error even as the axial derivative improves (CONVENTIONS §3.15).
#[test]
fn complex_floor_corner() {
    use tetraleaf_math::{Complex, Layout};
    use tetraleaf_ref::{
        Frame,
        helmholtz::{Level, Workspace, leaf, p2p::direct_sum},
    };
    use tetraleaf_tables::{
        geometry::m2l_offsets,
        helmholtz::plane_wave::{Precision, Quadrature, pair::PlaneWaveLevel},
    };

    let k = Complex::new(0.15, 1.25 * std::f64::consts::PI);
    let level = Level::new(k, 1.);
    let q = Quadrature::new(k * 2., Precision::Iprec3).unwrap();
    assert_eq!(q.domain(), 212);
    let offset = m2l_offsets().iter().position(|&d| d == [0, 0, 2]).unwrap();
    let source = [[1.; 3]];
    let target = [[1., 1., 3.]];
    let charge = [Complex::new(1., 0.)];
    let mut exact = [Complex::default()];
    direct_sum(k, &source, &charge, &target, &mut exact, None);
    // Bound the retained errors with room for platform rounding. At p=32
    // the rejected rule exceeds the bound by more than a factor of 14.
    for (p, limit) in [(28, 9.795e-4), (32, 4e-5), (35, 1.585e-6)] {
        let mut ws = Workspace::new(p);
        let mut m = vec![0.; 2 * Layout::new(p).len()];
        let mut l = vec![0.; m.len()];
        leaf::p2m(
            p,
            &level,
            &Frame::new([0.; 3], 1.),
            &source,
            &charge,
            &mut ws,
            &mut m,
        );
        let waves = PlaneWaveLevel::new(k, p, &q);
        waves.m2l_of_offset(offset, &m, 2, &mut l, &mut waves.scratch());
        let mut value = [Complex::default()];
        leaf::l2p(
            p,
            &level,
            &Frame::new([0., 0., 4.], 1.),
            &l,
            &target,
            &mut ws,
            &mut value,
            None,
        );
        let error = (value[0] - exact[0]).norm() / exact[0].norm();
        assert!(error < limit, "p={p}: {error:e}");
    }
}

fn check_complex_floor(mut rows: Rows) {
    // The positive excesses published in helmholtz-ch6-1j.md, independent
    // of the input file. floor also recomputes both from the measured norms.
    // Compare against the reported values within 1e-15 so --release and
    // opt-level 1 rounding (~3.8e-18 on Cascade Lake) both pass while real
    // regressions fail.
    for (eps, reported) in [
        (1e-8, [2.136486500025269e-8, 1.7528548411681464e-8]),
        (3e-8, [1.3188761705463652e-9, 0.]),
    ] {
        let key = format!("w1-100000-leaf2-30+1000i-{eps:e}");
        let row = rows.take(&key);
        assert!(floor(eps, row), "{key} {row:?}");
        assert_eq!(row[..2], [3., 1.], "{key} retained limit");
        assert!(row[2] > eps, "{key} sample");
        assert_eq!(row[3] > eps, eps == 1e-8, "{key} full");
        for (actual, expected) in row[4..].iter().zip(reported) {
            assert!(
                (actual - expected).abs() <= 1e-15,
                "{key} reported excess: got {actual:e}, expected {expected:e}"
            );
        }
    }
    rows.finish();
}

#[test]
fn m1_complex_floor() {
    use tetraleaf_math::Complex;
    use tetraleaf_tables::helmholtz::plane_wave::{Precision, Quadrature};

    // Check the active level-7 quadrature against the measured wave count.
    let kappa = Complex::new(0.23437669796108268, 7.812556598702756);
    let q = Quadrature::new(kappa, Precision::Iprec3).unwrap();
    assert_eq!((q.domain(), q.nodes(), q.wave_count()), (212, 26, 2327));

    // Require the AVX-512 observations at runtime even in ordinary CI.
    // External measurements are an additional independent comparison.
    let file = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("results/m1/A3");
    check_complex_floor(Rows::parse(&fs::read_to_string(file).unwrap()));
    if std::env::var_os("M1_RESULTS").is_some() {
        check_complex_floor(Rows::read("A3"));
    }
}

#[test]
#[ignore = "AVX-512 gate requires fresh M1_RESULTS from the complex_floor example"]
fn complex_floor_live() {
    // The explicit verification command must fail even if the variable is omitted.
    check_complex_floor(Rows::read("A3"));
}

// CH4.3b2a: price at the resolving degree, including the residual RCR
// pairs. The two wave coefficients come from the independent fit.
fn priced(cores: usize, [a, b]: [f64; 2], row: [f64; 13]) -> bool {
    use tetraleaf_exec::helmholtz::rules::{
        DIAGONAL_COSTS_NEON, DIAGONAL_COSTS_X86, PLANE_WAVE_SOURCE_SHARE,
    };
    // Require both forced trials. The prediction alone determines the choice.
    // s/t count sources/targets, d/r count diagonal/residual pairs.
    let [
        ip,
        pw,
        p,
        s,
        t,
        d,
        r,
        classes,
        wt,
        ft,
        choice,
        predicted_wave,
        predicted_form,
    ] = row;
    let costs = match cores {
        40 => DIAGONAL_COSTS_X86,
        72 => DIAGONAL_COSTS_NEON,
        _ => return false,
    };
    let q = pw + 1.;
    let unit = |[a, b]: [f64; 2]| a * q * q + b * q * q * q;
    let share = PLANE_WAVE_SOURCE_SHARE;
    let wave = (share * s + (1. - share) * t) * unit([a, b]);
    let form =
        t * (unit(costs.s2f) + unit(costs.f2r)) + d * unit(costs.pair) + r * unit(costs.rotation);
    let rcr = (d + r) * unit(costs.rotation);
    // 0 waves, 1 form, 2 rotation. Eligible classes may contain no pairs.
    let expected = match () {
        _ if classes == 0. || form >= wave => 0.,
        _ if form < rcr => 1.,
        _ => 2.,
    };
    let counts = [pw, s, t, d, r, classes].iter().all(|x| x.fract() == 0.);
    let valid = [wave, form, rcr, wt, ft, s, t]
        .iter()
        .all(|&x| x > 0. && x.is_finite());
    let degrees = ip == 3. && pw >= 41. && p == pw;
    // The harness prints the model in seconds to six decimal places.
    let agrees = |ns: f64, reported: f64| (ns / (cores as f64 * 1e9) - reported).abs() <= 0.5e-6;
    counts
        && valid
        && degrees
        && (classes > 0. || d == 0.)
        && choice == expected
        && agrees(wave, predicted_wave)
        && agrees(form, predicted_form)
}

// Exercise the live selector without MPI. At level 2, k = 125 on the
// unit cube gives the same box wavenumber as level 4 at kD = 500.
fn wave_operator(cores: usize, fit: [f64; 2]) {
    use tetraleaf_exec::geometry::Domain;
    use tetraleaf_exec::helmholtz::{
        ChargeKind, Densities, DiagonalShape, HelmholtzDiagonal, HelmholtzM2l, HelmholtzOperator,
        Wavenumber, rules::offset_class,
    };
    use tetraleaf_exec::operator::Isa;
    use tetraleaf_octree::PhysicalBox;
    use tetraleaf_tables::geometry::m2l_offsets;

    if !matches!((Isa::detect(), cores), (Isa::Neon, 72) | (Isa::Avx512, 40)) {
        return;
    }
    // Count every ordered pair at each V offset in the full 16³ grid.
    // The boxes are nonadjacent, their parents adjacent or identical.
    let mut shape = DiagonalShape {
        targets: 4096,
        ..Default::default()
    };
    for (i, delta) in m2l_offsets().into_iter().enumerate() {
        let count = delta.map(|d| {
            (0..16)
                .filter(|&x| {
                    let y = x + d;
                    (0..16).contains(&y) && (x / 2 - y / 2).abs() <= 1
                })
                .count() as u64
        });
        shape.class_pairs[offset_class(i)] += count.into_iter().product::<u64>();
    }
    assert_eq!(shape.pairs(), 584136);
    let k = Wavenumber::new(125., 0.).unwrap();
    let domain = Domain::new(&PhysicalBox::new([0., 0., 0., 1., 1., 1.])).unwrap();
    for (eps, p, n) in [(1e-7, 43, 34), (1e-8, 45, 32)] {
        let op = HelmholtzOperator::<f64>::unbuilt(
            k,
            Densities::new(k.kind(), ChargeKind::Complex, 1),
            &domain,
            &[0, 0, p],
            true,
            128,
            0,
        )
        .unwrap()
        .with_plane_wave_tolerance(Some(eps))
        .with_diagonal_shapes(Some(vec![shape; 3]))
        .with_diagonal(HelmholtzDiagonal::Auto)
        .with_m2l(HelmholtzM2l::Auto, 0)
        .build_tables();
        assert_eq!(op.degree(2), p);
        assert_eq!(op.modelled_wave_costs(2, p).plane_wave, fit);
        assert!(op.taken_from_waves(2));
        assert_eq!(op.diagonal_classes(2).unwrap().len(), n);
    }
}

fn check_wave_choice(mut rows: Rows, calibration: &str) {
    let mut reference = Rows::parse(calibration);
    for c in HOSTS {
        let name = format!("fit-{c}");
        let fit = rows.take(&name);
        assert_eq!(fit, reference.take(&name));
        let mut numerator = 0.;
        let mut denominator = 0.;
        let mut slope = 0.;
        for ranks in [1, c] {
            for (eps, pw, d, r, classes) in [
                ("1e-7", 43., 584136., 0., 34.),
                ("1e-8", 45., 562632., 21504., 32.),
            ] {
                let key = format!("w3-1000000-500-L4-{eps}-{ranks}x{}", c / ranks);
                let row = rows.take(&key);
                assert!(priced(c, fit, row), "{key}");
                assert_eq!(row[..8], [3., pw, pw, 4096., 4096., d, r, classes], "{key}");
                // Reproduce the constrained optimum on the original forced
                // trials. A replay after changing ownership keeps this fit.
                let original: [f64; 13] = reference.take(&key);
                let q = pw + 1.;
                let x = q * q * row[4] / (c as f64 * 1e9);
                numerator += x;
                denominator += x * x / original[8];
                slope += q * x * (fit[0] * x / original[8] - 1.);
            }
        }
        // CH4.3b1 minimises sum (prediction - time)^2 / time.
        // At b = 0 its derivative in the cubic direction must be nonnegative.
        assert_eq!(fit[1], 0.);
        assert!((fit[0] - numerator / denominator).abs() <= 0.5e-6 && slope >= 0.);
    }
    reference.finish();
    rows.finish();
}

#[test]
fn m1_wave_choice() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("results/m1");
    let calibration = fs::read_to_string(dir.join("A4")).unwrap();
    check_wave_choice(Rows::parse(&calibration), &calibration);
    let post_t5 = fs::read_to_string(dir.join("A4-post-t5")).unwrap();
    assert_ne!(post_t5, calibration);
    check_wave_choice(Rows::parse(&post_t5), &calibration);
    for c in HOSTS {
        wave_operator(c, Rows::parse(&calibration).take(&format!("fit-{c}")));
    }
    if std::env::var_os("M1_RESULTS").is_some() {
        check_wave_choice(Rows::read("A4"), &calibration);
    }
}

// Compare both trials even when the chosen policy keeps private copies.
fn ownership(ranks: usize, row: [f64; 6]) -> bool {
    let [private, shared, copies, fallback, chosen_copies, ratio] = row;
    private > 0.
        && shared > 0.
        && ratio.to_bits().abs_diff((shared / private).to_bits()) <= 1
        && (shared / private).is_finite()
        && copies == 1.
        && matches!(fallback, 0. | 1.)
        && chosen_copies == if fallback == 1. { ranks as f64 } else { 1. }
}

const A5: &str = include_str!("../results/m1/A5");
const A5_BITS: &str = include_str!("../results/m1/A5-bits");

#[test]
fn node_waves_controls() {
    let rejects = |rows: &str, bits: &str| {
        assert!(std::panic::catch_unwind(|| check_node_waves(rows, bits, false)).is_err());
    };
    check_node_waves(A5, A5_BITS, false);
    let (first, rest) = A5_BITS.split_once('\n').unwrap();
    let fields: Vec<_> = first.split_whitespace().collect();
    let (key, count, digest) = (fields[0], fields[1], fields[2]);
    rejects(A5, rest);
    rejects(A5, &format!("{A5_BITS}{first}\n"));
    rejects(A5, &format!("{A5_BITS}{}\n", first.replace(key, "extra")));
    rejects(A5, &format!("{key} {count} {digest}\n{rest}"));
    rejects(A5, &A5_BITS.replacen(count, "8", 1));
    rejects(A5, &A5_BITS.replacen(count, "8", 2));
    rejects(A5, &A5_BITS.replacen(digest, &"0".repeat(64), 1));
    // Equal sides with an invalid digest, or one inconsistent with the other layouts.
    for bad in ["a".repeat(63), "z".repeat(64), "0".repeat(64)] {
        rejects(A5, &A5_BITS.replacen(digest, &bad, 2));
    }
    rejects(&A5.replace("fallback-40 0", "fallback-40 1"), A5_BITS);
    for bad in [" 2 0 1 ", " 1 0 2 ", " 1 1 1 ", " 1 0 nan "] {
        rejects(&A5.replacen(" 1 0 1 ", bad, 1), A5_BITS);
    }
}

#[test]
fn m1_node_waves() {
    check_node_waves(A5, A5_BITS, false);
    if std::env::var_os("M1_RESULTS").is_some() {
        let read = |file: &str| fs::read_to_string(results(file)).unwrap();
        check_node_waves(&read("A5"), &read("A5-bits"), true);
    }
}

fn check_node_waves(costs: &str, records: &str, live: bool) {
    // As for A13, CI checks saved lengths and independent digests. A live
    // replay must also supply every word in original point order.
    let mut bits = BTreeMap::new();
    for line in records.lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [key, n, a, m, b] = fields[..] else {
            panic!("{line}")
        };
        assert_eq!((n, a), (m, b), "{key}");
        assert!(
            a.len() == 64 && a.bytes().all(|x| x.is_ascii_hexdigit()),
            "{key}"
        );
        assert!(
            bits.insert(key, (n.parse::<usize>().unwrap(), a)).is_none(),
            "{key}"
        );
    }
    let mut rows = Rows::parse(costs);
    for c in HOSTS {
        let [policy] = rows.take(&format!("fallback-{c}"));
        assert_eq!(policy, 0., "share eligible levels");
        let mut one_rank = BTreeMap::new();
        for ranks in [1, 2, 4, c] {
            for case in ["w3-1000000-1e-8", "w1-1e-6", "w1-1e-8"] {
                let key = format!("{case}-500-{ranks}x{}", c / ranks);
                let words = 8 * if case.starts_with("w3") {
                    1_000_000
                } else {
                    1_989_437
                };
                let (count, digest) = bits.remove(key.as_str()).expect(&key);
                assert_eq!(count, words, "{key}");
                assert_eq!(*one_rank.entry(case).or_insert(digest), digest, "{key}");
                if live {
                    let output = |side| fs::read(results(&format!("{key}.{side}"))).unwrap();
                    let private = output("private");
                    assert!(
                        valid_words(&private, words) && same(&private, &output("shared")),
                        "{key}"
                    );
                    if ranks != 1 {
                        let reference = results(&format!("{case}-500-1x{c}.private"));
                        assert!(same(&private, &fs::read(reference).unwrap()), "{key}");
                    }
                }
                let row = rows.take(&key);
                assert!(row[3] == policy && ownership(ranks, row), "{key}");
            }
        }
    }
    rows.finish();
    assert!(bits.is_empty());
}

#[test]
#[ignore = "live A5 requires both machines' raw outputs"]
fn node_waves_live() {
    assert!(std::env::var_os("M1_RESULTS").is_some());
    m1_node_waves();
}

const A6: &str = include_str!("../results/m1/A6");
const A6_BITS: &str = include_str!("../results/m1/A6-bits");

#[test]
fn m1_first_touch() {
    check_drift(A6, A6_BITS, false);
    if std::env::var_os("M1_RESULTS").is_some() {
        let read = |name| fs::read_to_string(results(name)).unwrap();
        check_drift(&read("A6"), &read("A6-bits"), true);
        // Tie every live digest and timing to this run's raw observations.
        let script =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("results/m1/drift/summarize.py");
        let check = std::process::Command::new("python3")
            .arg("-B")
            .arg(script)
            .arg(results(""))
            .arg("--check")
            .status()
            .unwrap();
        assert!(check.success());
    }
}

// Group C §2. Each timing row gives the median node 0 share followed by
// the median evaluation seconds for each build. The eval4 control has
// only one build. A6 compares the complete complex field (CONVENTIONS §3.15).
fn check_drift(data: &str, bits: &str, live: bool) {
    let mut rows = Rows::parse(data);
    let mut saved = BTreeMap::new();
    for line in bits.lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [key, "8000000", digest] = fields[..] else {
            panic!("bad A6 record {line}");
        };
        assert!(digest.len() == 64 && digest.bytes().all(|x| x.is_ascii_hexdigit()));
        assert!(saved.insert(key, digest).is_none(), "duplicate {key}");
    }

    let mut previous = None;
    for eps in EPS {
        let mut reference = None;
        let mut first: Option<Vec<u8>> = None;
        let mut production = None;
        for side in ["control", "pool"] {
            if live && side == "pool" && results("control-only").is_file() {
                break;
            }
            let key = |mode| format!("{side}-{eps}-{mode}");
            let [share, eval] = rows.take(&key("1x40-eval4"));
            assert!(share > 0. && share < 1. && eval > 0.);
            let mut drift = |mode| {
                let [share, a, b, c, d] = rows.take(&key(mode));
                assert!(share > 0. && share < 1. && [a, b, c, d].iter().all(|&x| x > 0.));
                assert!((d / a).is_finite());
                (d, d / a)
            };
            let single = drift("1x40-off4");
            let sockets = drift("2x20-off4");
            drift("1x40-interleave-off4");
            if side == "control" {
                production = Some(sockets);
            }
            // Socket binding with production initialization beats both
            // single-rank variants on fourth evaluation and drift ratio.
            let bound = production.unwrap();
            assert!(bound.0 < single.0 && bound.1 < single.1, "{side} {eps}");

            for ranks in [1, 2] {
                for build in 1..=4 {
                    let case = format!("w3-1000000-200-{eps}-{ranks}x{}.{build}", 40 / ranks);
                    let id = format!("{side}-{case}");
                    let digest = saved.remove(id.as_str()).expect(&id);
                    assert_eq!(*reference.get_or_insert(digest), digest, "{id}");
                    if live {
                        // The harness shards consecutive points. Check the
                        // extent of each shard before comparing in rank order.
                        let mut bytes = Vec::with_capacity(64_000_000);
                        for rank in 0..ranks {
                            let path = results(&format!("{side}/{case}.bits-{rank}"));
                            bytes.extend(output_words(path, 8_000_000 / ranks));
                        }
                        if let Some(base) = &first {
                            assert!(same(base, &bytes), "{id}");
                        } else {
                            first = Some(bytes);
                        }
                    }
                }
            }
        }
        assert_ne!(previous, reference, "same output for distinct tolerances");
        previous = reference;
    }
    rows.finish();
    assert!(saved.is_empty());
}

#[test]
fn drift_controls() {
    let reject = |data: &str, bits: &str| {
        assert!(std::panic::catch_unwind(|| check_drift(data, bits, false)).is_err());
    };
    let (row, rest) = A6_BITS.split_once('\n').unwrap();
    let digest = row.split_whitespace().last().unwrap();
    reject(A6, rest);
    reject(A6, &format!("{row}\n{A6_BITS}"));
    reject(A6, &A6_BITS.replacen("8000000", "7999999", 1));
    reject(A6, &A6_BITS.replacen(digest, &"0".repeat(64), 1));
    reject(A6, &A6_BITS.replace(digest, &"z".repeat(64)));
    reject(A6, &A6_BITS.replacen("1x40", "4x10", 1));
    let (row, rest) = A6.split_once('\n').unwrap();
    reject(rest, A6_BITS);
    reject(&format!("{row}\n{A6}"), A6_BITS);
    let socket = A6
        .lines()
        .find(|r| r.starts_with("control-1e-6-2x20-off4 "))
        .unwrap();
    reject(
        &A6.replace(socket, "control-1e-6-2x20-off4 0.5 1 1 1 100"),
        A6_BITS,
    );
    let pool = A6
        .lines()
        .find(|r| r.starts_with("pool-1e-6-1x40-off4 "))
        .unwrap();
    for faster in ["1 1 1 1", "3 2 2 2"] {
        reject(
            &A6.replace(pool, &format!("pool-1e-6-1x40-off4 0.5 {faster}")),
            A6_BITS,
        );
    }
    let cols: Vec<_> = row.split_whitespace().collect();
    for bad in ["0", "1.1", "NaN"] {
        reject(&A6.replacen(cols[1], bad, 1), A6_BITS);
    }
    reject(
        &A6.replacen(row, &format!("{} 0.5 1 2 0 4", cols[0]), 1),
        A6_BITS,
    );
}

const A7: &str = include_str!("../results/m1/A7");

#[test]
fn m1_point_order() {
    check_point_order(A7, false);
    if std::env::var_os("M1_RESULTS").is_some() {
        check_point_order(&fs::read_to_string(results("A7")).unwrap(), true);
    }
}

// For each source then each target in received order, the leaf key and
// original position (CONVENTIONS §3.12, §3.13). No coordinate rounding.
fn check_point_order(data: &str, live: bool) {
    let mut rows = BTreeMap::new();
    for row in data.lines() {
        let fields: Vec<_> = row.split_whitespace().collect();
        let [key, n, a, m, b] = fields[..] else {
            panic!("invalid A7 row {row}");
        };
        assert_eq!((n, a), (m, b), "{key}");
        assert!(a.len() == 64 && a.bytes().all(|x| x.is_ascii_hexdigit()));
        assert!(
            rows.insert(key, (n.parse::<usize>().unwrap(), a)).is_none(),
            "{key}"
        );
    }
    for case in GROUP_B.split_whitespace() {
        let points = match case {
            "w1-100" | "dp-w1-100" => 79_578,
            "w1-500" => 1_989_437,
            "w2-100" => 127_554,
            "w2-500" => 3_188_840,
            "w3-100" => 4_031_442,
            "w3u-200" => 1_000_000,
            "cube-10" | "clus-10" => 100_000,
            _ => unreachable!(),
        };
        for eps in ["1e-3", "1e-6", "1e-8"] {
            let key = format!("{case}-{eps}");
            let (bytes, digest) = rows.remove(key.as_str()).expect(&key);
            assert_eq!(bytes, points * 32, "{key}");
            if live {
                let dir = results(&format!("{key}-point-order"));
                let serial = fs::read(dir.join("serial")).unwrap();
                assert_eq!(serial.len(), bytes, "{key}");
                assert!(
                    same(&serial, &fs::read(dir.join("cuda-1x72")).unwrap()),
                    "{key}"
                );
                // All group B workloads use the same points on both sides.
                let (sources, targets) = serial.split_at(bytes / 2);
                assert!(sources == targets && ordered(sources), "{key}");
                let hash = std::process::Command::new("python3")
                    .args(["-c", "import hashlib,sys; print(hashlib.sha256(sys.stdin.buffer.read()).hexdigest())"])
                    .stdin(fs::File::open(dir.join("serial")).unwrap())
                    .output().unwrap();
                assert!(hash.status.success());
                assert_eq!(
                    String::from_utf8(hash.stdout).unwrap().trim(),
                    digest,
                    "{key}"
                );
            }
        }
    }
    assert!(rows.is_empty());
}

fn ordered(bytes: &[u8]) -> bool {
    let mut seen = vec![false; bytes.len() / 16];
    let mut previous = None;
    !bytes.is_empty()
        && bytes.len().is_multiple_of(16)
        && bytes.as_chunks::<16>().0.iter().all(|record| {
            let leaf = u64::from_le_bytes(record[..8].try_into().unwrap());
            let i = u64::from_le_bytes(record[8..].try_into().unwrap());
            // BoxIndex numbers local leaves by (level, key), then ties by input order.
            let current = (tetraleaf_octree::morton::level(leaf), leaf, i);
            let sorted = previous.is_none_or(|last| last < current);
            previous = Some(current);
            sorted && i < seen.len() as u64 && !std::mem::replace(&mut seen[i as usize], true)
        })
}

#[test]
fn point_order_controls() {
    let rejects =
        |text: &str| assert!(std::panic::catch_unwind(|| check_point_order(text, false)).is_err());
    let (row, rest) = A7.split_once('\n').unwrap();
    let fields: Vec<_> = row.split_whitespace().collect();
    rejects(rest);
    rejects(&format!("{row}\n{A7}"));
    rejects(&A7.replacen(fields[1], "32", 2));
    rejects(&A7.replacen(fields[2], &"0".repeat(64), 1));
    rejects(&A7.replacen(fields[2], "NaN", 2));
    rejects(&A7.replacen(fields[2], &"z".repeat(64), 2));
    rejects(&A7.replacen(fields[1], "32", 1));
    rejects(&format!("{A7}{}", row.replace(fields[0], "extra")));
    let valid = |words: &[u64]| {
        ordered(
            &words
                .iter()
                .copied()
                .flat_map(u64::to_le_bytes)
                .collect::<Vec<_>>(),
        )
    };
    assert!(valid(&[1, 0, 1, 1]));
    assert!(!valid(&[1, 1, 2, 2, 1, 0]));
    assert!(!valid(&[2, 0, 1, 1]));
    assert!(!valid(&[1, 1, 1, 0]));
    assert!(!valid(&[1, 0, 2, 0]));
    assert!(!valid(&[1, 0, 2, 2]));
}

fn wins(winner: f64, build128: f64, eval128: f64, build256: f64, eval256: f64) -> bool {
    let (a, b) = (build128 + eval128, build256 + eval256);
    [build128, eval128, build256, eval256]
        .iter()
        .all(|&x| x > 0.)
        && a.is_finite()
        && b.is_finite()
        && ((winner == 128. && a <= b) || (winner == 256. && b <= a))
}

#[test]
fn m1_host_leaves() {
    let file = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("results/m1/A8");
    check_host_leaves(Rows::parse(&fs::read_to_string(file).unwrap()));
    if std::env::var_os("M1_RESULTS").is_some() {
        check_host_leaves(Rows::read("A8"));
    }
}

fn check_host_leaves(mut rows: Rows) {
    let mut check = |key: String| {
        let [winner, a, b, c, d] = rows.take(&key);
        assert!(wins(winner, a, b, c, d), "{key}");
    };
    for case in "w1-250 w1-500 w1-1000 w2-250 w2-500 w2-1000".split_whitespace() {
        for layout in ["1x72", "4x18"] {
            check(format!("{case}-1e-6-{layout}"));
        }
    }
    let matrix = "w1-10 w1-30 w1-100 w3-10 w3-30 cube-1 cube-10 cube-100
        sphere-1 sphere-10 sphere-100 plum-1 plum-10 plum-100 clus-1 clus-10 clus-100";
    for case in matrix.split_whitespace() {
        for eps in ["1e-3", "1e-6", "1e-8"] {
            check(format!("ch4.0d3-{case}-{eps}-1x72"));
        }
    }
    rows.finish();
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let m = values.len() / 2;
    values[(values.len() - 1) / 2].midpoint(values[m])
}

// Launch order A B B A A B, with separate build medians. Errors are
// maxima over potential and gradient. Full-target errors only for small N.
fn cuda_cases(mut visit: impl FnMut(String, bool, f64)) {
    for case in GROUP_B.split_whitespace() {
        let small = if case.starts_with("w2") {
            99_999
        } else {
            100_000
        };
        for n in [small, 1_000_000, 10_000_000] {
            for eps in [1e-3, 1e-6] {
                let key = format!("{case}-{n}-{eps:e}");
                visit(key, n <= 100_000, eps);
            }
        }
    }
}

fn cuda(rows: &mut Rows) -> bool {
    let mut gains = Vec::new();
    let mut noise = Vec::new();
    let mut allowed = true;
    let mut changed = false;
    cuda_cases(|key, small, eps| {
        let [a, b, c, d, e, f, build_a, build_b, old, new, sample] = rows.take(&key);
        let positive = [a, b, c, d, e, f, build_a, build_b, old, new];
        assert!(positive.iter().all(|&x| x > 0.), "{key}");
        let mut base = [a, d, e];
        let t = median(&mut base);
        let ratio = median(&mut [b, c, f]) / t;
        let spread = (base[2] - base[0]) / t;
        assert!(ratio.is_finite() && spread.is_finite());
        gains.push(1. - ratio);
        noise.push(spread);
        allowed &= ratio <= 1.03;
        assert!(old.fract() == 0. && new.fract() == 0.);
        if old != new {
            changed = true;
            allowed &= sample <= eps;
            if small {
                let [full] = rows.take(&format!("{key}-full"));
                allowed &= full <= eps;
            }
        }
    });
    assert_eq!(gains.len(), 54);
    assert!(changed, "confirmation must exercise a distinct candidate");
    allowed && median(&mut gains) > median(&mut noise)
}

fn decision(pass: bool, [qualified, adopt]: [f64; 2]) -> bool {
    qualified == f64::from(pass) && (adopt == 0. || (adopt == 1. && pass))
}

#[test]
fn m1_device_leaves() {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("results/m1");
    let saved = |name: &str| Rows::parse(&fs::read_to_string(dir.join(name)).unwrap());
    check_device_leaves(saved("A9-sweep"), saved("A9"));
    if std::env::var_os("M1_RESULTS").is_some() {
        check_device_leaves(Rows::read("A9-sweep"), Rows::read("A9"));
    }
}

fn check_device_leaves(mut sweep: Rows, mut rows: Rows) {
    use tetraleaf_exec::fmm::Backend;
    use tetraleaf_exec::helmholtz::{Machine, rules::default_max_points_per_leaf};

    // Select by the median of the five workload ratios at each size.
    // Use exactly the same choice for every holdout and both tolerances.
    for size in [100_000, 1_000_000, 10_000_000] {
        let key = |case: &str| {
            let n = if size == 100_000 && case.starts_with("w2") {
                99_999
            } else {
                size
            };
            format!("{case}-{n}")
        };
        let leaves = [64, 128, 256, 512, 1024];
        let mut ratios = [[0.; 5]; 5];
        for (i, case) in ["w1-500", "w2-500", "w3u-200", "cube-10", "clus-10"]
            .iter()
            .enumerate()
        {
            let times = leaves.map(|leaf| {
                let [build, eval, _spread] = sweep.take(&format!("{}-{leaf}", key(case)));
                assert!(build > 0. && eval > 0.);
                eval
            });
            for (column, t) in ratios.iter_mut().zip(times) {
                column[i] = t / times[1];
                assert!(column[i].is_finite());
            }
        }
        let costs = ratios.map(|mut column| median(&mut column));
        let best = (0..5)
            .min_by(|&a, &b| costs[a].total_cmp(&costs[b]))
            .unwrap();
        for case in GROUP_B.split_whitespace() {
            for eps in [1e-3, 1e-6] {
                let k = format!("{}-{eps:e}", key(case));
                assert_eq!(rows.0[&k][8..10], [128., f64::from(leaves[best])], "{k}");
            }
        }
    }
    sweep.finish();
    let pass = cuda(&mut rows);
    let outcome = rows.take("decision");
    assert!(decision(pass, outcome));
    // This PR keeps the default. Verify the decision against the actual
    // machine table on both architectures, even without a local GPU.
    assert_eq!(outcome[1], 0.);
    for isa in tetraleaf_simd::Isa::all() {
        let machine = Machine::new(isa, Backend::Cuda);
        for eps in [1e-3, 1e-6] {
            assert_eq!(default_max_points_per_leaf(Some(eps), machine), 128);
        }
    }
    rows.finish();
}

fn within_rcr(base: f64, new: f64) -> bool {
    (1.1 * base).is_finite() && new <= 1.1 * base
}

fn rcr_archive() -> (String, String) {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("results/m1");
    let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();
    (read("A10"), read("A10-bits"))
}

#[test]
fn m1_rcr_pairs() {
    let (errors, bits) = rcr_archive();
    check_rcr(Rows::parse(&errors), &bits, false);
    if std::env::var_os("M1_RESULTS").is_some() {
        let bits = fs::read_to_string(results("A10-bits")).unwrap();
        check_rcr(Rows::read("A10"), &bits, true);
    }
}

// As for A7, archive independent sizes and SHA-256 digests. Live runs
// must supply both complete complex fields in original target order.
fn check_rcr(mut rows: Rows, bits: &str, live: bool) {
    let mut records = BTreeMap::new();
    for line in bits.lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [key, n, a, m, b] = fields[..] else {
            panic!("{line}");
        };
        assert_eq!((n, a), (m, b), "{key}");
        assert_eq!(n.parse::<usize>().unwrap(), 8 * 1_989_437, "{key}");
        assert!(
            a.len() == 64
                && a.bytes()
                    .all(|v| v.is_ascii_digit() || matches!(v, b'a'..=b'f'))
                && a.bytes().any(|v| v != b'0')
        );
        assert!(records.insert(key, a).is_none(), "{key}");
    }
    for c in HOSTS {
        let key = format!("w1-500-L2-p131-{c}");
        let digest = records.remove(key.as_str()).expect(&key);
        if live {
            let path = results(&format!("{key}.scalar"));
            let scalar = output_words(path.clone(), 8 * 1_989_437);
            let batch = fs::read(results(&format!("{key}.batched"))).unwrap();
            assert!(same(&scalar, &batch), "{key}");
            let hash = std::process::Command::new("python3")
                .args(["-c", "import hashlib,sys; print(hashlib.sha256(sys.stdin.buffer.read()).hexdigest())"])
                .stdin(fs::File::open(path).unwrap())
                .output().unwrap();
            assert!(hash.status.success());
            assert_eq!(
                String::from_utf8(hash.stdout).unwrap().trim(),
                digest,
                "{key}"
            );
        }
        for field in ["potential", "gradient"] {
            let [base, new] = rows.take(&format!("{key}-{field}"));
            assert!(
                base > 0. && new > 0. && within_rcr(base, new),
                "{key}-{field}"
            );
        }
    }
    rows.finish();
    assert!(records.is_empty());
}

#[test]
fn rcr_controls() {
    let rejects = |errors: &str, bits: &str| {
        assert!(std::panic::catch_unwind(|| check_rcr(Rows::parse(errors), bits, false)).is_err());
    };
    let (errors, bits) = rcr_archive();
    let (errors, bits) = (errors.as_str(), bits.as_str());
    let (row, rest) = bits.split_once('\n').unwrap();
    let fields: Vec<_> = row.split_whitespace().collect();
    rejects(errors, rest);
    rejects(errors, &format!("{row}\n{bits}"));
    rejects(
        errors,
        &format!("{bits}{}", row.replace(fields[0], "extra")),
    );
    rejects(errors, &format!("{}\n{rest}", fields[..4].join(" ")));
    rejects(errors, &bits.replacen(fields[1], "8", 1));
    rejects(errors, &bits.replace(fields[1], "8"));
    rejects(errors, &bits.replacen(fields[2], &"a".repeat(64), 1));
    for bad in [
        "a".repeat(63),
        "0".repeat(64),
        "z".repeat(64),
        "A".repeat(64),
    ] {
        rejects(errors, &bits.replace(fields[2], &bad));
    }
    for row in errors.lines() {
        let key = row.split_whitespace().next().unwrap();
        rejects(&errors.replace(row, &format!("{key} 1 1.11")), bits);
        rejects(&errors.replace(row, &format!("{key} 0 0")), bits);
    }
}

const A11: &str = include_str!("../results/m1/A11");

#[test]
fn m1_vector_translations() {
    check_vectors(A11, &HOSTS, false);
    if std::env::var_os("M1_RESULTS").is_some() {
        check_vectors(&fs::read_to_string(results("A11")).unwrap(), &HOSTS, true);
    }
}

// Verify each machine's raw half of the matrix before combining the two
// summaries. The full replay above still requires both sets of raw files.
#[test]
#[ignore = "requires local A11 raw exports on a timing host"]
fn vector_translations_host() {
    use tetraleaf_simd::Isa;
    let c = match Isa::detect() {
        Isa::Avx512 => 40,
        Isa::Neon => 72,
        _ => panic!("expected an A11 timing host"),
    };
    check_vectors(&fs::read_to_string(results("A11")).unwrap(), &[c], true);
}

fn check_vectors(data: &str, hosts: &[usize], live: bool) {
    let mut rows = BTreeMap::new();
    for line in data.lines() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [key, n, a, m, b] = fields[..] else {
            panic!("{line}")
        };
        assert_eq!((n, a), (m, b), "{key}");
        assert!(
            a.len() == 64
                && a.bytes()
                    .all(|x| x.is_ascii_digit() || matches!(x, b'a'..=b'f'))
                && a.bytes().any(|x| x != b'0'),
            "{key}"
        );
        assert!(
            rows.insert(key, (n.parse::<usize>().unwrap(), a)).is_none(),
            "{key}"
        );
    }
    for c in hosts {
        for (case, points) in [("v8-w1-500", 1_989_437), ("v8-w3-100", 4_031_442)] {
            for eps in EPS {
                let mut seen = std::collections::BTreeSet::new();
                for v in 0..8 {
                    let key = format!("{case}-{eps}-{c}-{v}");
                    let (words, digest) = rows.remove(key.as_str()).expect(&key);
                    assert_eq!(words, points * 8, "{key}");
                    assert!(seen.insert(digest), "repeated vector {key}");
                    if live {
                        identical(&key, "single", "batch");
                        let path = results(&format!("{key}.single"));
                        output_words(path.clone(), words);
                        let hash = std::process::Command::new("python3")
                            .args(["-c", "import hashlib,sys; print(hashlib.sha256(sys.stdin.buffer.read()).hexdigest())"])
                            .stdin(fs::File::open(path).unwrap()).output().unwrap();
                        assert!(hash.status.success());
                        assert_eq!(
                            String::from_utf8(hash.stdout).unwrap().trim(),
                            digest,
                            "{key}"
                        );
                    }
                }
            }
        }
    }
    assert!(rows.is_empty());
}

#[test]
fn vector_controls() {
    let (row, rest) = A11.split_once('\n').unwrap();
    let f: Vec<_> = row.split_whitespace().collect();
    for bad in [
        rest.to_owned(),
        format!("{row}\n{A11}"),
        format!("{A11}{}", row.replace(f[0], "extra")),
        A11.replacen(row, &f[..4].join(" "), 1),
        A11.replacen(f[1], "1", 1),
        A11.replacen(f[2], "0", 1),
        A11.replace(f[2], &"a".repeat(63)),
        A11.replace(f[2], &"z".repeat(64)),
        A11.replace(f[2], &"A".repeat(64)),
        A11.replace(f[2], &"0".repeat(64)),
        A11.replace(f[1], "1"),
        A11.replace(f[2], rest.split_whitespace().nth(2).unwrap()),
    ] {
        assert!(std::panic::catch_unwind(|| check_vectors(&bad, &HOSTS, false)).is_err());
    }
}

fn historical_comment(comment: &str) -> bool {
    let digits = comment.replace(|c: char| c.is_ascii_digit(), "0");
    let date = digits.contains("0000-00-00");
    // Keep punctuation significant ("3.15's", "1/s") and skip algebraic s.
    let limits = "at least ~BUDGET`] (~MIN_BATCH`] (~budget ~default ~phase-";
    let timing = |(i, _): (usize, &str)| {
        let after = comment[i + 1..].trim_start();
        let unit = after.split(|c: char| !c.is_alphanumeric()).next().unwrap();
        let prior = comment[..=i].trim_end_matches(|c: char| c.is_ascii_digit() || c == '.');
        let suffix = |list: &str| list.split('~').any(|s| prior.ends_with(s));
        let label = prior.ends_with(char::is_alphabetic) && !prior.ends_with(['e', 'E']);
        if label || suffix(limits) || suffix("tuning_budget: ~tuning_budget`]: ~tuning_budget) | ")
        {
            return false;
        }
        if prior.starts_with(" Calibration:")
            || after.starts_with("ms per ") && comment.ends_with("after the calibration.")
        {
            return false;
        }
        let scalar = after.starts_with("s)")
            && (prior.ends_with("/(") || after.starts_with("s) ρ") || after.starts_with("s) /"));
        let algebra = scalar
            || ["s ρ", "s rows", "s columns", "s + s²"]
                .iter()
                .any(|s| after.starts_with(s));
        !algebra && matches!(unit, "ns" | "µs" | "μs" | "us" | "ms" | "s" | "seconds")
    };
    date || comment
        .match_indices(|c: char| c.is_ascii_digit())
        .any(timing)
}

/// Extract comment fragments per 1-based line from Rust source text, ignoring string and char
/// literals while tracking both trailing `//` comments and nested multi-line `/* ... */` blocks.
fn historical_lines(text: &str) -> Vec<(usize, String)> {
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum State {
        Code,
        String,
        RawString(usize),
        BlockComment(usize),
    }

    let mut state = State::Code;
    let mut bad = Vec::new();
    for (index, line) in text.lines().enumerate() {
        let bytes = line.as_bytes();
        let mut i = 0;
        let mut fragments: Vec<&str> = Vec::new();
        while i < bytes.len() {
            match state {
                State::Code => {
                    if bytes[i] == b'/' && i + 1 < bytes.len() && bytes[i + 1] == b'/' {
                        fragments.push(&line[i + 2..]);
                        break;
                    }
                    if bytes[i] == b'/' && i + 1 < bytes.len() && bytes[i + 1] == b'*' {
                        state = State::BlockComment(1);
                        i += 2;
                        continue;
                    }
                    if bytes[i] == b'"' {
                        state = State::String;
                        i += 1;
                        continue;
                    }
                    // Raw string literal: r"...", r#"..."#, br#"..."#, cr#"..."#
                    if bytes[i] == b'r'
                        && (i == 0
                            || !bytes[i - 1].is_ascii_alphanumeric() && bytes[i - 1] != b'_'
                            || ((bytes[i - 1] == b'b' || bytes[i - 1] == b'c')
                                && (i == 1
                                    || !bytes[i - 2].is_ascii_alphanumeric()
                                        && bytes[i - 2] != b'_')))
                    {
                        let mut j = i + 1;
                        while j < bytes.len() && bytes[j] == b'#' {
                            j += 1;
                        }
                        if j < bytes.len() && bytes[j] == b'"' {
                            state = State::RawString(j - (i + 1));
                            i = j + 1;
                            continue;
                        }
                    }
                    // Character or byte literal (not a lifetime like `'a`): `'x'` or `'\...'`
                    if bytes[i] == b'\'' {
                        if i + 2 < bytes.len() && bytes[i + 1] == b'\\' {
                            let mut j = i + 2;
                            if j < bytes.len() {
                                j += 1;
                            }
                            while j < bytes.len() && bytes[j] != b'\'' {
                                j += 1;
                            }
                            if j < bytes.len() {
                                i = j + 1;
                                continue;
                            }
                        } else if let Some(ch) = line[i + 1..].chars().next() {
                            let end = i + 1 + ch.len_utf8();
                            if end < bytes.len() && bytes[end] == b'\'' && ch != '\'' {
                                i = end + 1;
                                continue;
                            }
                        }
                    }
                    i += 1;
                }
                State::String => {
                    if bytes[i] == b'\\' {
                        i = (i + 2).min(bytes.len());
                    } else if bytes[i] == b'"' {
                        state = State::Code;
                        i += 1;
                    } else {
                        i += 1;
                    }
                }
                State::RawString(hashes) => {
                    if bytes[i] == b'"'
                        && i + 1 + hashes <= bytes.len()
                        && bytes[i + 1..i + 1 + hashes].iter().all(|&b| b == b'#')
                    {
                        state = State::Code;
                        i += 1 + hashes;
                    } else {
                        i += 1;
                    }
                }
                State::BlockComment(depth) => {
                    let start = i;
                    let mut matched = false;
                    while i < bytes.len() {
                        if bytes[i] == b'/' && i + 1 < bytes.len() && bytes[i + 1] == b'*' {
                            fragments.push(&line[start..i]);
                            state = State::BlockComment(depth + 1);
                            i += 2;
                            matched = true;
                            break;
                        }
                        if bytes[i] == b'*' && i + 1 < bytes.len() && bytes[i + 1] == b'/' {
                            fragments.push(&line[start..i]);
                            state = if depth == 1 {
                                State::Code
                            } else {
                                State::BlockComment(depth - 1)
                            };
                            i += 2;
                            matched = true;
                            break;
                        }
                        i += 1;
                    }
                    if !matched {
                        fragments.push(&line[start..]);
                    }
                }
            }
        }
        if fragments
            .iter()
            .any(|f| !f.is_empty() && historical_comment(f))
        {
            bad.push((index + 1, line.to_owned()));
        }
    }
    bad
}

fn historical(line: &str) -> bool {
    !historical_lines(line).is_empty()
}

#[test]
fn m1_module_docs() {
    let mut bad = Vec::new();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..");
    let entries = fs::read_dir(root).unwrap().map(Result::unwrap);
    let sources = entries.filter(|e| e.file_name().to_string_lossy().starts_with("tetraleaf-"));
    let src = sources.map(|e| e.path().join("src"));
    let mut dirs: Vec<_> = src.filter(|p| p.is_dir()).collect();
    assert!(!dirs.is_empty());
    while let Some(dir) = dirs.pop() {
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else if path.extension().is_some_and(|x| x == "rs") {
                let text = fs::read_to_string(&path).unwrap();
                for (line_no, line) in historical_lines(&text) {
                    bad.push((path.clone(), line_no, line));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}

// cha-7c-d9 and group-a-anchor. Kinds off only has a summary.
fn laplace(mut check: impl FnMut(&str)) {
    for c in HOSTS {
        for precision in ["f32", "f64"] {
            let host = "3-auto 6-auto 8-auto 6-dense 6-classes 6-rotation";
            let gpu = "3-cuda-auto 6-cuda-auto 8-cuda-auto 3-cuda-dense 6-cuda-dense 8-cuda-dense";
            let device = if c == 72 { gpu } else { "" };
            for part in host.split_whitespace().chain(device.split_whitespace()) {
                for table in ["summary", "kinds"] {
                    check(&format!("{c}-{precision}-{part}-{table}"));
                }
            }
        }
        check(&format!("{c}-f64-6-off-summary"));
    }
}

// Ordinary CI replays the saved comparisons from the two machines and
// the Mac. An explicit replay (including the gate) always requires raw
// outputs on both sides. Never fall back on a missing file within a run.
// A13 preserves the word count and SHA-256 of each side independently.
#[test]
fn m1_laplace_bits() {
    check_laplace_bits(A13, std::env::var_os("M1_RESULTS").is_some());
}

const A13: &str = include_str!("../results/m1/A13");

// Each additional ISA contributes eleven evaluate_every_kernel calls, with
// one length tag per rank and call. Rank zero has no targets in one case.
// The archive used scalar + NEON. Accept one, two or three ISAs for live
// data, regardless of which machine happens to run the comparison.
fn exec_words(ranks: usize, archived: usize, actual: usize) -> bool {
    let gradients = 3 * 8000 + 800 + 4 * (300 - 300usize.div_ceil(ranks));
    let dense = 2 * (400 + 1600);
    let adaptive = 828 + 1708;
    actual == archived || actual.abs_diff(archived) == gradients + dense + adaptive + 11 * ranks
}

// Each rank writes a length followed by that many finite values per
// evaluation. Empty slices still have a header. Check framing even when
// both exports contain exactly the same bytes.
fn valid_records(mut bytes: &[u8], records: usize) -> bool {
    for _ in 0..records {
        let Some((header, rest)) = bytes.split_first_chunk::<8>() else {
            return false;
        };
        let count = u64::from_le_bytes(*header);
        if count > (rest.len() / 8) as u64 {
            return false;
        }
        let (values, tail) = rest.split_at(count as usize * 8);
        if !valid_words(values, count as usize) {
            return false;
        }
        bytes = tail;
    }
    bytes.is_empty()
}

fn check_laplace_bits(data: &str, live: bool) {
    let mut saved = BTreeMap::new();
    for row in data.lines() {
        let fields: Vec<_> = row.split_whitespace().collect();
        let [key, a, main, b, branch] = fields[..] else {
            panic!("invalid A13 row {row}");
        };
        assert!(main.len() == 64 && main.bytes().all(|x| x.is_ascii_hexdigit()));
        assert_eq!(main, branch, "{key}");
        assert_eq!(a, b, "{key}");
        assert!(saved.insert(key, a.parse::<usize>().unwrap()).is_none());
    }
    let mut compare = |key: &str, expected: usize, ranks: usize, per_rank: usize| {
        assert_eq!(saved.remove(key), Some(expected), "{key}");
        if live {
            let read = |side| {
                fs::read(results(&format!("{key}.{side}")))
                    .unwrap_or_else(|e| panic!("{key}.{side}: {e}"))
            };
            let main = read("main");
            assert!(same(&main, &read("branch")), "{key}");
            if ranks == 0 {
                assert!(valid_words(&main, expected), "{key}");
                return;
            }
            let words = main.len() / 8;
            let records = if key.starts_with("mpi_exec-") {
                assert!(exec_words(ranks, expected, words), "{key}");
                match words.cmp(&expected) {
                    std::cmp::Ordering::Less => per_rank - 11,
                    std::cmp::Ordering::Equal => per_rank,
                    std::cmp::Ordering::Greater => per_rank + 11,
                }
            } else {
                assert_eq!(words, expected, "{key}");
                per_rank
            };
            assert!(valid_records(&main, ranks * records), "{key}");
        }
    };
    // One potential and three gradient components for every target.
    laplace(|key| compare(key, 4_000_000, 0, 0));
    // MPI exports include one length word per evaluation and rank. Counts
    // for the full opt-level 1 suite, including all empty slices. The
    // threading check exports 200 potentials per rank. Invariance exports
    // 14 full fields of 10,000 points, each with its gradient.
    for (ranks, exec) in [(1, 221626), (2, 308754), (4, 310176), (8, 311212)] {
        compare(
            &format!("mpi_exec-{ranks}"),
            exec,
            ranks,
            if ranks == 1 { 94 } else { 111 },
        );
        compare(&format!("mpi_threading-{ranks}"), 201 * ranks, ranks, 1);
        compare(
            &format!("invariance-{ranks}"),
            560_000 + 14 * ranks,
            ranks,
            14,
        );
    }
    assert!(saved.is_empty());
}

fn spread([a, b, c, d, e, f, g, h, i, j]: [f64; 10]) -> bool {
    let mut base = [a, d, e, h, i];
    let delta = median(&mut [b, c, f, g, j]) - median(&mut base);
    assert!(base[0] > 0. && [b, c, f, g, j].iter().all(|&x| x > 0.));
    delta <= base[4] - base[0]
}

fn d9(rows: &mut Rows, key: &str) -> bool {
    spread(rows.take(key)) || spread(rows.take(&format!("{key}-repeat")))
}

fn throughput([actual, spike]: [f64; 2]) -> bool {
    spike > 0. && actual >= 0.9 * spike
}

#[test]
fn m1_laplace_spread() {
    check_spread(Rows::parse(include_str!("../results/m1/A14")));
    if std::env::var_os("M1_RESULTS").is_some() {
        check_spread(Rows::read("A14"));
    }
}

fn check_spread(mut rows: Rows) {
    laplace(|key| assert!(d9(&mut rows, key), "{key}"));
    for c in HOSTS {
        for kind in ["f32-pot", "f32-grad", "f64-pot", "f64-grad"] {
            assert!(throughput(rows.take(&format!("{c}-C3S.4-{kind}"))));
        }
    }
    rows.finish();
}

#[test]
fn laplace_controls() {
    let one = 1u64.to_le_bytes();
    let record = [one, 1f64.to_le_bytes()].concat();
    assert!(valid_records(&record, 1) && valid_records(&[0; 8], 1));
    assert!(!valid_records(&one, 1) && !valid_records(&record, 2));
    assert!(!valid_records(&[0; 16], 1) && !valid_records(&[255; 8], 1));
    assert!(!valid_records(&[one, f64::NAN.to_le_bytes()].concat(), 1));
    assert!(!valid_words(&[0; 7], 1));
    assert!(!valid_words(&[0; 16], 1));
    assert!(!valid_words(&f64::NAN.to_le_bytes(), 1));
    assert!(!valid_words(&f64::INFINITY.to_le_bytes(), 1));
    let data = A13;
    let (row, rest) = data.split_once('\n').unwrap();
    let fields: Vec<_> = row.split_whitespace().collect();
    for bad in [
        rest.to_owned(),
        format!("{row}\n{data}"),
        format!("{data}{}", row.replace(fields[0], "extra")),
        format!("invalid\n{rest}"),
        data.replace(fields[2], "z"),
        data.replace(fields[2], &"z".repeat(64)),
        data.replacen(fields[2], &"0".repeat(64), 1),
        data.replacen(fields[1], "1", 1),
        data.replace(fields[1], "1"),
    ] {
        assert!(std::panic::catch_unwind(|| check_laplace_bits(&bad, false)).is_err());
    }
    // At four ranks, only three of four shares of 300 targets are kept.
    for n in [310176 - 32280, 310176, 310176 + 32280] {
        assert!(exec_words(4, 310176, n));
    }
    assert!(!exec_words(4, 310176, 310175));
}

// Explicit gate replay. A missing variable must fail before reading any archive.
#[test]
#[ignore = "requires fresh M1_RESULTS on both timing systems and MPI exports"]
fn laplace_live() {
    let rows = Rows::read("A14");
    check_laplace_bits(A13, true);
    check_spread(rows);
}
