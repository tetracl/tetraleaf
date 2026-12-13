//! The cases: the batches of S8's final pass (`spikes/census/results/final-batches-*.md`,
//! Helmholtz CH0.8b, report §2.7).

use std::collections::BTreeMap;
use std::path::Path;

/// One level of one census row: degree, the host grid, the boxes each way.
#[derive(Clone, Debug, PartialEq)]
pub struct CensusRow {
    /// Machine class of the census table (avx512, avx2, neon).
    pub class: String,
    /// Workload, kD and ε as the table writes them.
    pub workload: String,
    /// See `workload`.
    pub kd: String,
    /// See `workload`.
    pub eps: String,
    /// The tree level.
    pub level: usize,
    /// The degree.
    pub p: usize,
    /// N_φ as built (the product's `azimuth_count`).
    pub n_host: usize,
    /// Boxes converted S → F and F → R.
    pub sources: usize,
    /// See `sources`.
    pub targets: usize,
}

impl CensusRow {
    /// Rings per box, 2P − 1 = 2p + 1.
    pub fn rings(&self) -> usize {
        2 * self.p + 1
    }
    /// Transforms of one level call, both directions.
    pub fn transforms(&self) -> usize {
        self.rings() * (self.sources + self.targets)
    }
}

/// One case of the spike: a (p, N_host) pair at one batch.
#[derive(Clone, Debug, PartialEq)]
pub struct Case {
    /// The degree.
    pub p: usize,
    /// N_φ as built (the host grid).
    pub n_host: usize,
    /// Synthesis rings (sources × rings) and analysis rings (targets × rings).
    pub synthesis_rings: usize,
    /// See `synthesis_rings`.
    pub analysis_rings: usize,
    /// "largest" or "smallest" batch the census lists for the pair.
    pub batch: &'static str,
    /// The pair's share of every census transform (all three tables).
    pub share: f64,
    /// The census row the batch comes from.
    pub source: String,
}

impl Case {
    /// Modes per ring, K = 2p + 1.
    pub fn modes(&self) -> usize {
        2 * self.p + 1
    }
    /// The power-of-two grid N₂ ≥ N_host.
    pub fn n_pow2(&self) -> usize {
        self.n_host.next_power_of_two()
    }
}

/// The census tables' directory (beside this spike).
pub fn census_dir() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../census/results")
}

fn number(cell: &str) -> Option<usize> {
    cell.replace(',', "").trim().parse().ok()
}

/// Every row of the three final-batch tables.
pub fn census_rows(dir: &Path) -> Vec<CensusRow> {
    let mut rows = Vec::new();
    for class in ["avx512", "avx2", "neon"] {
        let path = dir.join(format!("final-batches-{class}.md"));
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("reading {}: {e}", path.display()));
        for line in text.lines() {
            let cells: Vec<&str> = line
                .trim()
                .trim_matches('|')
                .split('|')
                .map(str::trim)
                .collect();
            if cells.len() != 11 || !cells[0].starts_with('W') {
                continue;
            }
            let (Some(level), Some(p), Some(n_host), Some(sources), Some(targets)) = (
                number(cells[3]),
                number(cells[4]),
                number(cells[6]),
                number(cells[8]),
                number(cells[9]),
            ) else {
                continue;
            };
            assert_eq!(number(cells[5]), Some(2 * p + 1), "rings of {line}");
            rows.push(CensusRow {
                class: class.into(),
                workload: cells[0].into(),
                kd: cells[1].into(),
                eps: cells[2].into(),
                level,
                p,
                n_host,
                sources,
                targets,
            });
        }
    }
    rows
}

/// The spike's cases: every distinct (p, N_host) of the census at its largest and its
/// smallest batch (by transforms; one case where they coincide), ordered by N_host and p.
pub fn cases(rows: &[CensusRow]) -> Vec<Case> {
    let total: usize = rows.iter().map(CensusRow::transforms).sum();
    let mut pairs: BTreeMap<(usize, usize), Vec<&CensusRow>> = BTreeMap::new();
    for r in rows {
        pairs.entry((r.n_host, r.p)).or_default().push(r);
    }
    let mut out = Vec::new();
    for ((n_host, p), group) in pairs {
        let share = group.iter().map(|r| r.transforms()).sum::<usize>() as f64 / total as f64;
        let largest = group.iter().max_by_key(|r| r.transforms()).unwrap();
        let smallest = group.iter().min_by_key(|r| r.transforms()).unwrap();
        let mut push = |r: &CensusRow, batch: &'static str| {
            out.push(Case {
                p,
                n_host,
                synthesis_rings: r.sources * r.rings(),
                analysis_rings: r.targets * r.rings(),
                batch,
                share,
                source: format!(
                    "{} {} kD {} ε {} level {}",
                    r.class, r.workload, r.kd, r.eps, r.level
                ),
            });
        };
        push(largest, "largest");
        if smallest.transforms() != largest.transforms() {
            push(smallest, "smallest");
        }
    }
    out
}
