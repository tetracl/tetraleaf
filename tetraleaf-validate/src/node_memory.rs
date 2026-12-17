//! The resident memory of a node's ranks over a stretch of a run (Helmholtz CH8.0d).
//!
//! The resident size of a process (`VmRSS`, `VmHWM`) counts every page it touched, shared or
//! not, so its sum over a node's ranks counts a page of MPI's shared memory (a `tetraleaf-node`
//! window, a buffer, MPI's own segments) once for every rank that read it. The measure here is
//! the **proportional set size** (`Pss` of `/proc/self/smaps_rollup`, Linux ≥ 4.14): a page
//! shared by n processes counts 1/n in each, so the sum over a node's ranks counts every page
//! once. It is process-scoped, so other users of a shared machine do not enter it.
//!
//! `Pss` has no peak counter. So each rank runs a [`NodeMemorySampler`], a thread that reads its
//! `Pss` every interval with a wall-clock stamp (one clock for every process of a node); the
//! node's first rank also reads `/proc/meminfo`'s MemTotal − MemAvailable, the node's used
//! memory, a second, node-wide measure (exact on an exclusive node, noisy on a shared one).
//! [`NodeMemory::reduce`] gathers the series to the node's first rank, which merges them by
//! time ([`merge`]: each rank's latest sample holds until its next) into the node's first,
//! largest and last sum, and reports the node whose sum grew the most. A peak shorter than the
//! interval can be missed; [`NodeMemory::samples`] says how many samples the node's sum had.
//!
//! Reading `smaps_rollup` walks the process's page tables under its memory-map lock, so the
//! sampler slows the process it measures a little: runs that time something leave it off.
//! Everything here reads `/proc` and returns `None` where it cannot (macOS).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread::JoinHandle;
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use mpi::collective::SystemOperation;
use mpi::datatype::PartitionMut;
use mpi::traits::{CommunicatorCollectives, Root};

/// One sample of a rank: the wall-clock time in microseconds since the Unix epoch, the
/// process's `Pss` in bytes, and on the node's first rank the node's used memory in bytes (0
/// elsewhere or where `/proc/meminfo` cannot be read).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Sample {
    /// Microseconds since the Unix epoch.
    pub micros: u64,
    /// The process's proportional set size, bytes.
    pub pss: u64,
    /// The node's MemTotal − MemAvailable, bytes, or 0.
    pub used: u64,
}

/// The value of a `<field>: <n> kB` line of a `/proc` file's text, in bytes.
pub fn kib_field(text: &str, field: &str) -> Option<u64> {
    let kib: u64 = text
        .lines()
        .find_map(|l| l.strip_prefix(field)?.strip_prefix(':'))?
        .split_whitespace()
        .next()?
        .parse()
        .ok()?;
    Some(kib * 1024)
}

/// The `Pss` of `/proc/self/smaps_rollup`'s text, bytes.
pub fn pss_of(smaps_rollup: &str) -> Option<u64> {
    kib_field(smaps_rollup, "Pss")
}

/// MemTotal − MemAvailable of `/proc/meminfo`'s text, bytes.
pub fn used_of(meminfo: &str) -> Option<u64> {
    let total = kib_field(meminfo, "MemTotal")?;
    let available = kib_field(meminfo, "MemAvailable")?;
    Some(total.saturating_sub(available))
}

/// This process's `Pss` now, bytes; `None` where `/proc/self/smaps_rollup` cannot be read.
pub fn pss_now() -> Option<u64> {
    pss_of(&std::fs::read_to_string("/proc/self/smaps_rollup").ok()?)
}

/// The node's used memory now (MemTotal − MemAvailable), bytes; `None` where `/proc/meminfo`
/// cannot be read.
pub fn used_now() -> Option<u64> {
    used_of(&std::fs::read_to_string("/proc/meminfo").ok()?)
}

fn micros_now() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_micros() as u64)
}

fn sample(leader: bool) -> Option<Sample> {
    Some(Sample {
        micros: micros_now(),
        pss: pss_now()?,
        used: if leader { used_now().unwrap_or(0) } else { 0 },
    })
}

/// A thread sampling this process's `Pss` (and on the node's first rank the node's used
/// memory) every interval, from [`start`](Self::start) to [`stop`](Self::stop).
///
/// Dropped without [`stop`](Self::stop) (a build or evaluation that returned an error), it
/// stops the thread too and discards its samples.
#[derive(Debug)]
pub struct NodeMemorySampler {
    stop: Arc<AtomicBool>,
    handle: Option<JoinHandle<Vec<Sample>>>,
}

impl NodeMemorySampler {
    /// Takes the first sample on the calling thread, then starts the sampling thread; `None`
    /// where `Pss` cannot be read. `leader`: this rank is its node's first, and reads
    /// `/proc/meminfo` too. Not collective.
    pub fn start(interval: Duration, leader: bool) -> Option<Self> {
        let first = sample(leader)?;
        let stop = Arc::new(AtomicBool::new(false));
        let flag = Arc::clone(&stop);
        let handle = std::thread::Builder::new()
            .name("node-memory".into())
            .spawn(move || {
                let mut samples = vec![first];
                loop {
                    std::thread::park_timeout(interval);
                    let done = flag.load(Ordering::Acquire);
                    if let Some(s) = sample(leader) {
                        samples.push(s);
                    }
                    if done {
                        return samples;
                    }
                }
            })
            .ok()?;
        Some(Self {
            stop,
            handle: Some(handle),
        })
    }

    /// Stops the thread after one last sample, taken after this call began, and returns the
    /// samples in time order (at least two where `Pss` stayed readable).
    pub fn stop(mut self) -> Vec<Sample> {
        self.finish()
    }

    fn finish(&mut self) -> Vec<Sample> {
        self.stop.store(true, Ordering::Release);
        let Some(handle) = self.handle.take() else {
            return Vec::new();
        };
        handle.thread().unpark();
        handle.join().unwrap_or_default()
    }
}

impl Drop for NodeMemorySampler {
    fn drop(&mut self) {
        self.finish();
    }
}

/// The node's sum over its ranks' series of (time, value): its first value (every rank's first
/// sample), its largest at any sample of any rank (each rank's latest sample holding until its
/// next; before its first, its first) and its last (every rank's last sample), and the number
/// of instants at which the sum was formed. `None` if any series is empty.
pub fn merge(series: &[Vec<(u64, u64)>]) -> Option<([u64; 3], usize)> {
    if series.is_empty() || series.iter().any(Vec::is_empty) {
        return None;
    }
    let mut current: Vec<u64> = series.iter().map(|s| s[0].1).collect();
    let mut sum: u64 = current.iter().sum();
    let first = sum;
    let mut peak = sum;
    let mut events: Vec<(u64, usize, u64)> = series
        .iter()
        .enumerate()
        .flat_map(|(r, s)| s.iter().map(move |&(t, v)| (t, r, v)))
        .collect();
    events.sort_unstable();
    for &(_, r, v) in &events {
        sum = sum - current[r] + v;
        current[r] = v;
        peak = peak.max(sum);
    }
    let last = series.iter().map(|s| s.last().expect("not empty").1).sum();
    Some(([first, peak, last], events.len()))
}

/// The first, largest and last values of one series of samples, `None` if it is empty or
/// all 0.
fn first_peak_last(values: &[u64]) -> Option<[u64; 3]> {
    if values.is_empty() || values.iter().all(|&v| v == 0) {
        return None;
    }
    Some([
        values[0],
        *values.iter().max().expect("not empty"),
        *values.last().expect("not empty"),
    ])
}

/// The shared file mappings of a process: of the directory with the most bytes mapped, its
/// name, the distinct files and the bytes; and the bytes of every shared file mapping.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SharedMappings {
    /// The directory holding the most bytes of shared file mappings.
    pub directory: String,
    /// The distinct files of that directory mapped.
    pub files: usize,
    /// The bytes mapped from that directory.
    pub bytes: u64,
    /// The bytes of every shared file mapping of the process.
    pub total: u64,
}

/// The shared file mappings of `/proc/<pid>/maps`' text: the lines whose permissions have `s`
/// and whose path is a file (absolute; " (deleted)" stripped). `None` without any.
pub fn shared_mappings_of(maps: &str) -> Option<SharedMappings> {
    let mut by_directory: BTreeMap<String, (BTreeSet<String>, u64)> = BTreeMap::new();
    let mut total = 0u64;
    for line in maps.lines() {
        let mut fields = line.split_whitespace();
        let (Some(range), Some(perms)) = (fields.next(), fields.next()) else {
            continue;
        };
        if perms.as_bytes().get(3) != Some(&b's') {
            continue;
        }
        // offset, device, inode, then the path (which may hold spaces).
        let path: Vec<&str> = fields.skip(3).collect();
        let path = path.join(" ");
        let path = path.strip_suffix(" (deleted)").unwrap_or(&path);
        if !path.starts_with('/') {
            continue;
        }
        let Some((start, end)) = range.split_once('-') else {
            continue;
        };
        let (Ok(start), Ok(end)) = (u64::from_str_radix(start, 16), u64::from_str_radix(end, 16))
        else {
            continue;
        };
        let bytes = end.saturating_sub(start);
        let directory = path.rsplit_once('/').map_or("/", |(d, _)| d);
        let directory = if directory.is_empty() { "/" } else { directory };
        let entry = by_directory.entry(directory.to_string()).or_default();
        entry.0.insert(path.to_string());
        entry.1 += bytes;
        total += bytes;
    }
    let (directory, (files, bytes)) = by_directory
        .into_iter()
        .max_by(|a, b| a.1.1.cmp(&b.1.1).then_with(|| b.0.cmp(&a.0)))?;
    Some(SharedMappings {
        directory,
        files: files.len(),
        bytes,
        total,
    })
}

/// This process's shared file mappings now (`/proc/self/maps`); `None` where it cannot be
/// read or has none.
pub fn shared_mappings_now() -> Option<SharedMappings> {
    shared_mappings_of(&std::fs::read_to_string("/proc/self/maps").ok()?)
}

/// The resident memory of one node over a sampled stretch of a run, bytes (Helmholtz CH8.0d):
/// of the node whose `Pss` sum grew the most (peak over first) where the run spans several.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NodeMemory {
    /// The nodes of the run (`split_shared`'s).
    pub nodes: usize,
    /// The ranks of the node reported.
    pub ranks: usize,
    /// The instants at which the node's sum was formed: every rank's samples together, about the
    /// ranks times each rank's samples (not the resolution in time).
    pub samples: usize,
    /// The sum of the node's ranks' `Pss`: at the first samples, its largest, at the last.
    pub pss: [u64; 3],
    /// The sum of the node's ranks' peak resident sizes (`VmHWM`) as the caller read them: the
    /// measure that counts a shared page once per rank that touched it. 0 where not read. The
    /// kernel keeps `VmHWM` from per-thread counters that lag the pages, so it is approximate:
    /// a node's sum can fall below its `Pss` (Helmholtz CH8.0d, Kathleen job 690393).
    pub hwm_sum: u64,
    /// The node's used memory (MemTotal − MemAvailable) on its first rank: first, largest, last;
    /// `None` where `/proc/meminfo` could not be read.
    pub used: Option<[u64; 3]>,
    /// The shared file mappings of the run's rank 0 at the last sample (the backing store of
    /// its node's windows, design note `docs/design/node-tables.md` §9; on several nodes not
    /// necessarily the node reported); `None` without.
    pub shared: Option<SharedMappings>,
}

/// The columns of [`NodeMemory::cells`] in a Markdown table's header, without the outer pipes
/// (Helmholtz CH9.1a2a: the table "Node memory" of `helmholtz_accuracy` and `helmholtz_fmm3d`).
pub const NODE_MEMORY_COLUMNS: &str = "nodes | ranks | samples | Pss before GB | Pss peak GB \
    | Pss end GB | peak growth GB | end growth GB | Σ VmHWM GB | used peak growth GB \
    | used end growth GB | shared";

/// The alignments of [`NODE_MEMORY_COLUMNS`], without the outer pipes.
pub const NODE_MEMORY_ALIGNMENT: &str =
    "---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---";

impl NodeMemory {
    /// The cells of [`NODE_MEMORY_COLUMNS`] for this record, without the outer pipes: the counts,
    /// the `Pss` sums and growths, `VmHWM`'s sum and the used memory's growths in GB to three
    /// places (`–` where not read), and the shared mappings' directory, files and MB.
    pub fn cells(&self) -> String {
        let gb = |b: u64| format!("{:.3}", b as f64 / 1e9);
        let used = self.used.map_or(["–".to_string(), "–".to_string()], |u| {
            [gb(u[1].saturating_sub(u[0])), gb(u[2].saturating_sub(u[0]))]
        });
        let shared = self.shared.as_ref().map_or("–".to_string(), |s| {
            format!(
                "{}: {} files, {:.1} MB (all shared {:.1} MB)",
                s.directory,
                s.files,
                s.bytes as f64 / 1e6,
                s.total as f64 / 1e6
            )
        });
        format!(
            "{} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {shared}",
            self.nodes,
            self.ranks,
            self.samples,
            gb(self.pss[0]),
            gb(self.pss[1]),
            gb(self.pss[2]),
            gb(self.pss_peak_growth()),
            gb(self.pss_end_growth()),
            gb(self.hwm_sum),
            used[0],
            used[1],
        )
    }

    /// The largest growth of the node's `Pss` sum over its first value.
    pub fn pss_peak_growth(&self) -> u64 {
        self.pss[1].saturating_sub(self.pss[0])
    }

    /// The growth of the node's `Pss` sum at its last sample over its first.
    pub fn pss_end_growth(&self) -> u64 {
        self.pss[2].saturating_sub(self.pss[0])
    }

    /// The reduction of every rank's samples (`None` where its sampler could not start) and
    /// peak resident size (`hwm`, bytes; 0 where not read): `Some` on every rank, the same
    /// value, if every rank sampled; else `None` on every rank. `shared` is read on rank 0
    /// alone. `node` is `comm`'s ranks of this node (`split_shared`), its first rank the
    /// sampler's `leader`.
    ///
    /// # Collective operation
    ///
    /// On `comm` and on `node`, every rank.
    pub fn reduce<C: CommunicatorCollectives, N: CommunicatorCollectives>(
        samples: Option<Vec<Sample>>,
        hwm: u64,
        shared: Option<SharedMappings>,
        node: &N,
        comm: &C,
    ) -> Option<Self> {
        let ok = u64::from(samples.as_ref().is_some_and(|s| !s.is_empty()));
        let mut all = 0u64;
        comm.all_reduce_into(&ok, &mut all, SystemOperation::min());
        if all == 0 {
            return None;
        }
        let samples = samples.expect("every rank sampled");
        // The node's first rank gathers the series: (micros, pss) pairs, flattened.
        let pairs: Vec<u64> = samples.iter().flat_map(|s| [s.micros, s.pss]).collect();
        let count = pairs.len() as i32;
        let root = node.process_at_rank(0);
        let mut hwm_sum = 0u64;
        // [pss first, peak, last, samples, hwm sum, used first, peak, last, ranks]: nonzero on
        // a node's first rank alone.
        let mut mine = [0u64; 9];
        if node.rank() == 0 {
            let ranks = node.size() as usize;
            let mut counts = vec![0i32; ranks];
            root.gather_into_root(&count, &mut counts[..]);
            let offsets: Vec<i32> = counts
                .iter()
                .scan(0, |acc, &c| {
                    let o = *acc;
                    *acc += c;
                    Some(o)
                })
                .collect();
            let mut every = vec![0u64; counts.iter().sum::<i32>() as usize];
            root.gather_varcount_into_root(
                &pairs[..],
                &mut PartitionMut::new(&mut every[..], &counts[..], &offsets[..]),
            );
            root.reduce_into_root(&hwm, &mut hwm_sum, SystemOperation::sum());
            let series: Vec<Vec<(u64, u64)>> = (0..ranks)
                .map(|r| {
                    let o = offsets[r] as usize;
                    every[o..o + counts[r] as usize]
                        .as_chunks::<2>()
                        .0
                        .iter()
                        .map(|&[t, v]| (t, v))
                        .collect()
                })
                .collect();
            let ([first, peak, last], instants) = merge(&series).expect("every rank sampled");
            let used: Vec<u64> = samples.iter().map(|s| s.used).collect();
            let used = first_peak_last(&used).unwrap_or([0; 3]);
            mine = [
                first,
                peak,
                last,
                instants as u64,
                hwm_sum,
                used[0],
                used[1],
                used[2],
                ranks as u64,
            ];
        } else {
            root.gather_into(&count);
            root.gather_varcount_into(&pairs[..]);
            root.reduce_into(&hwm, SystemOperation::sum());
        }
        let size = comm.size() as usize;
        let mut every = vec![0u64; 9 * size];
        comm.all_gather_into(&mine[..], &mut every[..]);
        let leaders: Vec<&[u64; 9]> = every
            .as_chunks::<9>()
            .0
            .iter()
            .filter(|m| m[8] > 0)
            .collect();
        let chosen = leaders
            .iter()
            .max_by_key(|m| m[1].saturating_sub(m[0]))
            .expect("every node has a first rank");
        Some(Self {
            nodes: leaders.len(),
            ranks: chosen[8] as usize,
            samples: chosen[3] as usize,
            pss: [chosen[0], chosen[1], chosen[2]],
            hwm_sum: chosen[4],
            used: (chosen[6] > 0).then_some([chosen[5], chosen[6], chosen[7]]),
            shared: if comm.rank() == 0 { shared } else { None },
        })
    }
}

#[cfg(test)]
mod tests {

    use super::*;

    #[test]
    fn cells_match_the_table() {
        // The row text of `helmholtz_accuracy`'s table before Helmholtz CH9.1a2a moved it here.
        let memory = NodeMemory {
            nodes: 2,
            ranks: 40,
            samples: 812,
            pss: [1_234_567_890, 9_876_543_210, 5_000_000_000],
            hwm_sum: 12_000_000_000,
            used: Some([10_000_000_000, 19_500_000_000, 14_000_000_000]),
            shared: Some(SharedMappings {
                directory: "/dev/shm".into(),
                files: 3,
                bytes: 512_000_000,
                total: 600_100_000,
            }),
        };
        assert_eq!(
            memory.cells(),
            "2 | 40 | 812 | 1.235 | 9.877 | 5.000 | 8.642 | 3.765 | 12.000 | 9.500 | 4.000 \
             | /dev/shm: 3 files, 512.0 MB (all shared 600.1 MB)"
        );
        let bare = NodeMemory {
            used: None,
            shared: None,
            ..memory
        };
        assert!(bare.cells().ends_with("| 12.000 | – | – | –"));
        assert_eq!(
            NODE_MEMORY_COLUMNS.split(" | ").count(),
            NODE_MEMORY_ALIGNMENT.split(" | ").count()
        );
        assert_eq!(
            bare.cells().split(" | ").count(),
            NODE_MEMORY_COLUMNS.split(" | ").count()
        );
    }

    #[test]
    fn the_merge_sums_each_ranks_latest_sample() {
        // Three ranks, interleaved: the sum of the ranks' own peaks (12 + 25 + 9 = 46) is never
        // reached, since rank 2 has fallen to 7 by the time ranks 0 and 1 peak.
        let series = vec![
            vec![(0, 5), (20, 10), (40, 12), (60, 4)],
            vec![(5, 6), (30, 25), (50, 3)],
            vec![(10, 2), (25, 9), (28, 7)],
        ];
        let ([first, peak, last], instants) = merge(&series).unwrap();
        assert_eq!(first, 5 + 6 + 2);
        assert_eq!(last, 4 + 3 + 7);
        assert_eq!(instants, 10);
        // By hand: t0 5+6+2 = 13, t5 13, t10 13, t20 10+6+2 = 18, t25 10+6+9 = 25, t28 23,
        // t30 10+25+7 = 42, t40 12+25+7 = 44, t50 12+3+7 = 22, t60 4+3+7 = 14.
        assert_eq!(peak, 44);
    }

    #[test]
    fn the_merge_of_one_sample_per_rank() {
        let series = vec![vec![(7, 3)], vec![(1, 4)]];
        assert_eq!(merge(&series), Some(([7, 7, 7], 2)));
        assert_eq!(merge(&[vec![(1, 1)], vec![]]), None);
        assert_eq!(merge(&[]), None);
    }

    #[test]
    fn the_parsers_read_proc_text() {
        let rollup = "55d0-7ffd ---p 00000000 00:00 0  [rollup]\nRss:  2048 kB\nPss:  1024 kB\n\
                      Pss_Anon:  512 kB\n";
        assert_eq!(pss_of(rollup), Some(1024 * 1024));
        assert_eq!(pss_of("Rss: 1 kB\n"), None);
        let meminfo = "MemTotal:  1000 kB\nMemFree:  100 kB\nMemAvailable:  300 kB\n";
        assert_eq!(used_of(meminfo), Some(700 * 1024));
        assert_eq!(used_of("MemTotal: 1 kB\n"), None);
    }

    #[test]
    fn the_shared_mappings_count_shared_files_only() {
        let maps = "\
7f0000000000-7f0000100000 rw-s 00000000 00:1a 12 /dev/shm/osc_rdma.a (deleted)
7f0000100000-7f0000300000 rw-s 00000000 00:1a 13 /dev/shm/osc_rdma.b
7f0000300000-7f0000301000 rw-s 00001000 00:1a 13 /dev/shm/osc_rdma.b
7f0000400000-7f0000500000 rw-p 00000000 00:00 0
7f0000500000-7f0000600000 rw-s 00000000 00:01 9 /SYSV00000000 (deleted)
7f0000600000-7f0000680000 rw-s 00000000 08:01 14 /tmp/ompi.host/vader segment
7f0000680000-7f0000690000 r--p 00000000 08:01 15 /usr/lib/libc.so
7f0000690000-7f00006a0000 rw-s 00000000 00:00 0 [anon_shmem]
";
        let shared = shared_mappings_of(maps).unwrap();
        assert_eq!(shared.directory, "/dev/shm");
        assert_eq!(shared.files, 2);
        assert_eq!(shared.bytes, 0x100000 + 0x200000 + 0x1000);
        assert_eq!(
            shared.total,
            0x100000 + 0x200000 + 0x1000 + 0x100000 + 0x80000
        );
        assert_eq!(shared_mappings_of("7f-80 rw-p 0 00:00 0\n"), None);
    }

    #[test]
    fn the_sampler_samples_where_proc_exists() {
        match NodeMemorySampler::start(Duration::from_millis(1), true) {
            Some(sampler) => {
                std::thread::sleep(Duration::from_millis(5));
                let samples = sampler.stop();
                assert!(samples.len() >= 2, "{samples:?}");
                assert!(samples.windows(2).all(|w| w[0].micros <= w[1].micros));
                assert!(samples.iter().all(|s| s.pss > 0));
            }
            None => assert!(pss_now().is_none()),
        }
    }
}
