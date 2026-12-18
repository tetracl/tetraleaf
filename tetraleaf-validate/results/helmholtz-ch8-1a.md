# Helmholtz CH8.1a: the replicated top and the held stores measured

Task record `docs/helmholtz/tasks/CH8.1a.md`; proposal §6.6 ("The replicated top needs a byte cap, not a box cap"; the
open question of the high-frequency levels' exchange); `docs/design/scale-out.md` §4.3 (the replicated top R: the
top-tree boxes with at least max(2, ⌈P/16⌉) readers, at most `TOP_MAX_BOXES` = 4,096 of them). Runs by
`tools/helmholtz/tasks/ch8-1a-runs.sh`, tables by `tools/helmholtz/tasks/ch8-1a-tables.py` (on `tools/helmholtz/common.py`); raw
outputs in `~/projects/fmm-archive/kathleen/ch8-1a/` and `~/projects/fmm-archive/locust/ch8-1a/`. Reproduce (`<R>` an
out-dir, `<B>` `target/release/examples/helmholtz_accuracy`):

```sh
tools/helmholtz/tasks/ch8-1a-runs.sh <B> <R>/kathleen-1n 40 off-500 on-500 w3off-500 w3on-500 off-1000 on-1000   # 1 node
tools/helmholtz/tasks/ch8-1a-runs.sh <B> <R>/kathleen-2n 80 …                                                    # 2 nodes, test
tools/helmholtz/tasks/ch8-1a-runs.sh <B> <R>/kathleen-4n 160 …                                                   # 4 nodes, small
tools/helmholtz/tasks/ch8-1a-runs.sh <B> <R>/locust 72 off-500 w3off-500 off-1000                                # locust
tools/helmholtz/tasks/ch8-1a-tables.py <R>/kathleen-1n <R>/kathleen-2n <R>/kathleen-4n <R>/locust
```

Machines: Kathleen, Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores, 192 GB per node, Open MPI 4.1.6 over Omni-Path, one rank
per core (`--map-by ppr:20:socket:PE=1 --bind-to core`), BLAS threads 1: job 690823 (1 node, node-c11b-032), 690825 (2
nodes, `test`, node-c11a-[097,105]), 690824 (4 nodes, `small`, node-c11a-[025-026,031,037]); the build 690822. locust,
NVIDIA Grace (Neoverse-V2, NEON), 72 cores, 470 GB, Open MPI 5.0.10, `--map-by ppr:72:socket:PE=1 --bind-to core`, load
averages 0.82, 1.98, 2.05 at the start (`env.txt`; nothing here is timed). The first passes (Kathleen 690818, locust; before `LevelMemory::ghosts` and its column) gave the
same numbers in every column they share and are kept in `runs/ch8-1a-first/` (Kathleen) and `logs/ch8-1a-first/` (locust)
on the machines. The M6 ran the script's smoke stage (W1 at kD = 100, 6 ranks) to check the script and the tables, no
number of it reported.

Every case at ε = 10⁻⁶ under the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
--diagonal-build interpolated --pruning default --node-tables auto`: the tables per node at 40 and 72 ranks per node), one
evaluation, `--levels --top --node-memory 20`; W1 at kD = 500 (N = 1,989,437) and 1000 (7,957,748), W3 at 10⁶ points and
kD = 500 (D12); the work-weighted cut off (the default) and on (`--work-cut on`). Memory and counts only: no time decides
anything here, and the node-memory sampler runs in every launch.

## 1. The measure

`HelmholtzFmm::level_memory` (new) reports per level and rank, in values of f64: the boxes the rank holds (its own, the
`Global` boxes it holds, the ghosts) and computes, a multipole's and a local's values, the multipole and local stores
(every held box has both), R's boxes on the level (the same on every rank), the values of the rank's own boxes of R and
those the all-gather writes into its store, and on a level with the diagonal form a source signature's values. The harness
(`--top`, `Row::rank_memory`) all-gathers them with the node of each rank and the exchanges' values received per level, and
prints, in MiB:

- **the top's buffer per rank**: the all-gather's receive buffer, Σ over the levels of R's boxes times a multipole's
  values. Every rank holds all of R there, whether or not it reads a box, and again in its store's slot where a row reads
  it;
- **the top per rank and node**: the buffer plus the slots the gather writes, the largest rank's and the largest node's
  sum over its ranks;
- **the stores per rank and node**: multipoles and locals of the held boxes, summed over the levels;
- **the node's peak Pss** (`--node-memory`, CH8.0d: the ranks' proportional set sizes summed, shared pages once).

The plan's reading (stated before the runs): R binds where the top on a node exceeds 10 % of the node's peak Pss, or the
node's stores.

## 2. Per rank and node

Per launch: the replicated top's boxes, its buffer per rank, the top (buffer and slots) per rank and per node, the stores
per rank and per node, all in MiB (the largest rank's, the largest node's sum), and the node's peak Pss in GB.

| machine | case | ranks × threads | cut | R boxes | buffer per rank | top per rank | top per node | stores per rank | stores per node | top / stores, node | Pss peak GB | top / Pss |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Kathleen | W1 kD = 500 | 40 × 1 | off | 1,178 | 58.8 | 83.8 | 3,237 | 153.6 | 4,882 | 0.66 | 16.5 | 0.21 |
| Kathleen | W1 kD = 500 | 40 × 1 | on | 1,153 | 58.2 | 83.1 | 3,202 | 156.7 | 4,815 | 0.67 | 16.4 | 0.21 |
| Kathleen | W1 kD = 500 | 80 × 1 | off | 1,392 | 63.9 | 89.1 | 3,433 | 134.7 | 3,978 | 0.86 | 15.6 | 0.23 |
| Kathleen | W1 kD = 500 | 80 × 1 | on | 1,444 | 65.5 | 90.7 | 3,499 | 134.7 | 3,994 | 0.88 | 15.7 | 0.23 |
| Kathleen | W1 kD = 500 | 160 × 1 | off | 1,185 | 59.0 | 84.0 | 3,215 | 130.5 | 3,530 | 0.91 | 14.5 | 0.23 |
| Kathleen | W1 kD = 500 | 160 × 1 | on | 1,303 | 62.0 | 87.3 | 3,342 | 130.5 | 3,484 | 0.96 | 14.5 | 0.24 |
| Kathleen | W1 kD = 1000 | 40 × 1 | off | 1,178 | 187.4 | 270.6 | 10,460 | 564.7 | 18,308 | 0.57 | 54.6 | 0.20 |
| Kathleen | W1 kD = 1000 | 40 × 1 | on | 1,191 | 188.4 | 272.6 | 10,484 | 574.7 | 18,076 | 0.58 | 54.0 | 0.20 |
| Kathleen | W1 kD = 1000 | 80 × 1 | off | 1,392 | 202.2 | 285.4 | 11,023 | 476.4 | 14,408 | 0.77 | 48.2 | 0.24 |
| Kathleen | W1 kD = 1000 | 80 × 1 | on | 1,466 | 207.6 | 291.7 | 11,266 | 475.7 | 14,559 | 0.77 | 48.4 | 0.24 |
| Kathleen | W1 kD = 1000 | 160 × 1 | off | 1,185 | 188.0 | 270.8 | 10,395 | 452.7 | 12,453 | 0.83 | 43.8 | 0.25 |
| Kathleen | W1 kD = 1000 | 160 × 1 | on | 1,236 | 191.7 | 274.8 | 10,536 | 452.7 | 12,361 | 0.85 | 43.8 | 0.25 |
| Kathleen | W3 kD = 500 | 40 × 1 | off | 576 | 57.0 | 89.3 | 3,390 | 161.7 | 5,486 | 0.62 | 15.9 | 0.22 |
| Kathleen | W3 kD = 500 | 40 × 1 | on | 576 | 57.0 | 89.5 | 3,394 | 157.5 | 5,478 | 0.62 | 15.8 | 0.23 |
| Kathleen | W3 kD = 500 | 80 × 1 | off | 3,595 | 138.3 | 184.1 | 6,973 | 137.2 | 4,478 | 1.56 | 17.2 | 0.43 |
| Kathleen | W3 kD = 500 | 80 × 1 | on | 3,704 | 141.2 | 187.8 | 7,132 | 138.6 | 4,570 | 1.56 | 17.4 | 0.43 |
| Kathleen | W3 kD = 500 | 160 × 1 | off | 2,733 | 115.1 | 159.8 | 5,927 | 119.9 | 3,822 | 1.55 | 15.3 | 0.41 |
| Kathleen | W3 kD = 500 | 160 × 1 | on | 2,751 | 115.5 | 160.3 | 5,959 | 121.1 | 3,859 | 1.54 | 15.3 | 0.41 |
| locust | W1 kD = 500 | 72 × 1 | off | 1,278 | 61.5 | 86.5 | 6,014 | 172.3 | 9,444 | 0.64 | 30.0 | 0.21 |
| locust | W1 kD = 1000 | 72 × 1 | off | 1,278 | 195.3 | 278.0 | 19,378 | 603.0 | 33,384 | 0.58 | 97.0 | 0.21 |
| locust | W3 kD = 500 | 72 × 1 | off | 3,612 | 138.7 | 185.2 | 12,651 | 143.8 | 8,423 | 1.50 | 43.7 | 0.30 |

- **R does not shrink with the ranks.** Its boxes are those many ranks read (the threshold rises only as ⌈P/16⌉: 3, 5
  and 10 readers at 40, 80 and 160 ranks), so the buffer per rank stays 58–65 MiB at kD = 500 and 187–208 MiB at
  kD = 1000 from one node to four, and a node of 40 ranks holds 40 copies: 2.3–8.1 GiB of buffers per node on W1. §6.6
  estimated 93 MiB (W1, kD = 500) and 268 MiB (kD = 1000) for levels 2–4 replicated whole; R takes the boxes of levels
  2–4 (and 42 of level 5 at 80 ranks) that enough ranks read, 63–78 % of those estimates, but the all-gather's buffer
  and the slots count it twice where a rank reads a box.
- **The buffer holds far more than a rank reads.** On W3 at 80 ranks R's level 4 holds 3,019 boxes (81.3 MiB) in every
  rank's buffer, of which the gather writes at most 13.2 MiB into a rank's store (the slots its rows read; 14.1 MiB
  with the exchange's and the reduction's, §3). The all-gather sends every box of R to every rank; below R
  the multipole exchange sends a box to its readers only.
- **The work-weighted cut** (CHA.7e2's Also) moves the top by −2 to +10 % in boxes and −1 to +5 % in bytes, the
  stores by −3 to +2 % (the largest rank's): the memory bound is the cut off's within that, at 1–4 nodes.

## 3. Per level

Selected launches (all in the script's table "Per level"): per level a multipole's values, the most boxes a rank holds,
R's boxes and MiB, the largest rank's stores and received multipoles (the exchange, the reduction and the top's slots),
the largest node's stores, a signature over a multipole on the diagonal form's levels with the received boxes as
signatures, and the largest rank's locals of its ghost boxes, in MiB.

| case | ranks | level | values per box | held | R boxes | R MiB | stores rank | stores node | received rank | signature / multipole | as signatures | ghost locals |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 kD = 1000 | 80 | 2 | 117,128 | 64 | 56 | 50.0 | 114.4 | 4,575 | 50.0 | 7.98 | 399.5 | 56.3 |
| W1 kD = 1000 | 80 | 3 | 33,800 | 248 | 272 | 70.1 | 127.9 | 3,012 | 30.4 | 7.97 | 242.5 | 60.1 |
| W1 kD = 1000 | 80 | 4 | 10,368 | 640 | 1,022 | 80.8 | 101.2 | 2,362 | 13.7 | 7.94 | 108.7 | 43.3 |
| W1 kD = 1000 | 80 | 5 | 3,528 | 1,424 | 42 | 1.1 | 76.7 | 1,996 | 5.8 | 7.90 | 45.5 | 27.6 |
| W1 kD = 1000 | 80 | 6 | 1,458 | 2,448 | 0 | 0.0 | 54.5 | 1,679 | 4.7 | 7.85 | 37.1 | 16.6 |
| W1 kD = 1000 | 80 | 7 | 648 | 2,488 | 0 | 0.0 | 24.6 | 810 | 3.0 | 7.78 | 23.5 | 5.7 |
| W1 kD = 500 | 80 | 2 | 33,800 | 64 | 56 | 14.4 | 33.0 | 1,320 | 14.4 | 7.97 | 115.1 | 16.2 |
| W1 kD = 500 | 80 | 3 | 10,368 | 248 | 272 | 21.5 | 39.2 | 924 | 9.3 | 7.94 | 74.2 | 18.4 |
| W1 kD = 500 | 80 | 4 | 3,528 | 640 | 1,022 | 27.5 | 34.5 | 804 | 4.7 | 7.90 | 36.8 | 14.7 |
| W3 kD = 500 | 80 | 3 | 10,368 | 248 | 512 | 40.5 | 39.2 | 973 | 19.1 | 7.94 | 151.4 | 19.0 |
| W3 kD = 500 | 80 | 4 | 3,528 | 584 | 3,019 | 81.3 | 31.4 | 893 | 14.1 | 7.90 | 111.3 | 14.3 |
| W3 kD = 500 | 160 | 4 | 3,528 | 472 | 2,157 | 58.1 | 25.4 | 713 | 11.7 | 7.90 | 92.3 | 12.0 |
| W3 kD = 500 (locust) | 72 | 4 | 3,528 | 600 | 3,036 | 81.7 | 32.3 | 1,712 | 14.6 | – | – | 14.6 |

Each MiB column is the largest rank's of that column alone (the stores per rank: the largest multipoles plus the largest
locals, possibly of two ranks). (A multipole of degree p holds 2 (p + 1)² values: 117,128 at p = 241, the default's degree of level 2 at kD = 1000; on
locust W3's level 4 runs RCR, no signature.)

## 4. The reading

1. **R binds on every launch** (21 of 21): its bytes on a node (buffers and slots) are 20–25 % of the node's peak Pss on
   W1 and 22–43 % on W3, above the plan's 10 %; the buffers alone are 14–34 % (W1 at 40 ranks per node: 2.3 GiB of
   16.5 GB, 7.3 GiB of 54.6 GB); on W3 at 72–160 ranks they also exceed the node's stores (1.50–1.56×). The plan's rule for
   the cap's value ("the largest buffer per rank where R does not bind") therefore gives none: no measured configuration
   is below the line. This is a deviation from the plan's reading, stated here; question 1 proposes the value instead.
2. **The held stores bind as well, and about 40–50 % of them hold nothing.** Per node the stores are 1.04–1.75× the top
   on W1 (1.61× on W3 at one node, 0.64–0.67× above it); the top's written slots count in both. The plan's reading
   compared the stores with R per level on the high-frequency levels; the comparison above is over the levels, a
   deviation: per level the answer changes sign (W1 at kD = 1000, level 2: stores 114.4 MiB against R's 50.0; W3 at 80
   ranks, level 4: 31.4 against 81.3), and the totals are what a rank and a node hold. The local store holds a local for every held box, ghosts included (`Evaluator`'s
   `LevelBuffers::from_index` for both stores); a ghost's rows are empty in every view (`tetraleaf-plan/src/plan.rs`,
   "Guarantees"), so no level call writes or reads its local (the evaluator's reset zeroes the whole store each
   evaluation). Summed over the levels of each level's largest rank: 206–239 MiB per rank at kD = 1000 and 60–74 MiB at
   kD = 500, 39.7–49.8 % of the largest rank's stores (the two maxima may be different ranks; 40 times the largest
   rank's is 8–9 GiB per node at kD = 1000).
   Question 2.
3. **The high-frequency levels exchange multipoles.** A source signature holds 7.75–7.98× a multipole's values on every
   level with the diagonal form (2 (2p + 1) N_φ against 2 (p + 1)², N_φ ≈ 4p), on both classes, so every rank's received
   boxes as signatures would be 7.8–8× its received multipoles (399.5 against 50.0 MiB on level 2 at kD = 1000). Since
   CH8.0c2a the signatures of a node's union of sources are formed once per node from the received multipoles, so the
   conversion is not repeated per rank either; and the product φ step makes a signature bit for bit the same on every
   rank (CH4.6a2), so either choice keeps rank invariance. Question 3 closes §6.6's open question.

## 5. Checksums

Every Kathleen output of a case has one checksum: W1 kD = 500 `43c84381e23db8ea`, kD = 1000 `674f1ef4da0032c2`, W3
`90a8b29d243bb93b`, at 40, 80 and 160 ranks and with the cut off and on; the first two equal those of CH8.0b's and
CH8.0c2b's reports on `main` for the same settings (`helmholtz-ch8-0b.md`, `helmholtz-ch8-0c2b.md`): the accessor and the
harness's gathering changed no bit. W3's and locust's (NEON, its own leaf size: `d595fb7bd8b0db2a`, `7e73acbf9c7166c2`,
`2e81e8fcf2f88335`) have no report on `main` with the same settings; there the evidence is the code (the accessor and the
gathering read the plan, the stores and the exchanges, and write nothing) and `check_level_memory`'s second evaluation, the
first's bits, with the Helmholtz executables' one-rank comparisons at 1–6 ranks.

## 6. Questions for sign-off

Signed off 2026-12-12 on #333, the user: "Q1-3 as recommended" (the roadmap's CH8.1b and CH8.1d; proposal §6.6
amended at CH8.1a).

1. **The byte cap (CH8.1b).** Recommended: cap R's all-gather buffers per node at 1 GiB, counted per node as the node
   budgets are (each rank's buffer at most 1 GiB over the ranks per node: 25.6 MiB at 40, 14.2 MiB at 72), the most-read
   boxes first as under the box cap, the boxes above it sent to their readers by the multipole exchange (the forwarding
   tree); 1 GiB is 7 % of the smallest node Pss measured (14.5 GB), under the 10 % line. The cap counts the buffers
   only: the slots the gather writes are store slots a rank holds for the boxes its rows read, whether R or the
   exchange fills them. Laplace's evaluator keeps the box
   cap alone (4,096 boxes, at most 2.65 MB per rank at p = 8), bit for bit. CH8.1b measures the evaluation and the
   exchange's traffic under the cap against the uncapped top (W1 kD = 500, 1000, W3; 2 × 40 and 4 × 40). Alternatives:
   a cap per rank (16 MiB) whatever the ranks per node; R held once per node in a `tetraleaf-node` window (one buffer
   per node, the all-gather among the nodes' leaders: a larger change of `tetraleaf-plan` and its own task).
2. **The ghosts' locals.** Recommended: a task CH8.1d, after CH8.1c and before CH8.2 on the priority list: the local
   store holds locals for the boxes with rows only (no ghost), in `tetraleaf-plan` (constraint 1: Laplace's outputs bit
   for bit, D9's benchmarks, the device path's layouts and the host-data events), measured on the same runs. Alternatives:
   the same task off the list; folded into CH8.1b.
3. **The exchange of the high-frequency levels.** Recommended: multipoles, as today (§4.3); proposal §6.6's open question
   closed with this report, the proposal amended in this PR once signed off.
