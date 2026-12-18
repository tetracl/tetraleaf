# CH8.2 Kathleen scaling at kD of a few hundred

Started 2026-12-13 on `tbetcke/h-ch8-2`. Roadmap: H8, "CH8.2 Kathleen scaling at kD of a few hundred" (with its Alsos:
CHA.7b's traffic and `--routing`, CHA.7e2's `work_cut` decision, CH8.1c's *Done when*, CH8.1b's question 1, the gate
cases under changed defaults). Proposal: §10 CH8.2; §2 (constraints 1, 2, 7, 9); §6.6 (the replicated top, the
exchanged multipoles); §7 (memory). The plan to H9.G, decision 11: H8's one timing campaign.

## Goal
Measure the Helmholtz FMM's strong and weak scaling and its memory per rank and per node on 1, 2 and 4 Kathleen nodes at
kD = 250–1000, as Phase 5S T9 reported Laplace's, and take the three decisions left to this campaign (the work-weighted
cut's default, the replicated top's byte cap, the cut's weights).

## Acceptance (proposal §10, verbatim)
"efficiency and memory reported as Phase 5S" (*Done when*: efficiency and memory reported as in Phase 5S, at most 4 nodes
per job). The roadmap's Alsos:
1. CHA.7b: the exchanges' traffic reported (`HelmholtzFmm::exchange_traffic`), with a harness `--routing` to set the
   multipole routing.
2. CHA.7e2's question 2: `work_cut` off and on at 2–4 nodes on W1 and a nonuniform workload (W3), its default decided again
   by CHA.7e2's reading (the busiest rank's measured compute at least 2 % lower on every class).
3. CH8.1c's *Done when*: the work-weighted cut's weights hold the `Global` boxes' rows and M2L's per-call term, or the
   report gives the reason they are left out; the replans after the cut reweighed or the reason; every output bit for bit.
4. The evaluation's times under CH8.1b's cap and CH8.1d's stores; every case an earlier gate ran under a default changed
   since is rerun here, not at the gate.
5. CH8.1b's question 1: the multipole exchange's buffers per node (receive, send, the forwarding tree's staging) under the
   byte cap and `TopBytes::Unbounded`, and the default cap kept or raised on the times and the memory together.

## Read first
- `tetraleaf-validate/results/phase5s-kathleen.md` §2 (strong), §3 (weak), §5 (memory, counted), §6 (the cut), §8
  (correctness), §12 (jobs): the format.
- `tetraleaf-validate/results/helmholtz-ch8-1a.md`, `-ch8-1b.md` (§3, §4: the exchange 5.4× at kD = 1000), `-ch8-1d.md`,
  `-cha-7e2.md` (§1, §3: the reading), `-ch8-0d.md` (node memory, `--node-memory`).
- `tetraleaf-exec/src/cost/helmholtz.rs` (`block_level_counts`, `block_weights`), `helmholtz/fmm/build.rs`
  (`block_weights`), `helmholtz/fmm.rs` (`level_counts`, `block_level_counts`, `exchange_traffic`, `multipole_routing`);
  `tetraleaf-plan/src/exchange_tree.rs` (the tree's four buffers per level).
- `tools/helmholtz/tasks/ch8-1b-runs.sh`, `cha-7e2-runs.sh` (launch, binding, the defaults' flags), `common.py`.

## Changes
`tetraleaf-validate` only (the harness and its tests), `tools/helmholtz/`, docs. No library crate: no Laplace path, no
`tetraleaf-plan` interface, no dependency, no convention.

1. **`--routing direct|tree<F>`** (`Case::routing: Option<MultipoleRouting>`, `None` the library's, in both
   constructors): `HelmholtzFmmBuilder::multipole_routing` when set. The summary and table name the routing
   (`scaling::routing_name`). `Row` gains `routing` (appended).
2. **The exchange's buffers.** `RankMemory::sent` (appended): per level the multipole exchange's values sent
   (`Traffic::values_sent`). Under the forwarding tree a level holds four buffers, the stage-0 send buffer and the forward
   buffer (together exactly `values_sent`) and the staging and receive buffers (each `values_received`;
   `exchange_tree.rs`, `TreeLevel`), so the exchange's buffers per rank are Σ_l (sent + 2 × received) values, and per node
   their sum over the node's ranks (`RankMemory::node`). Under `Direct` the same sum is reported as the values moved, not
   the buffers (rlst's ghost communicator lays out its own). A per-level and a per-node column: "exchange buffers MiB"
   (rank max, node max), next to the top's buffer.
3. **The `Global` rows (CH8.1c).** Per rank the counts of the rows the cut cannot move: `level_counts` minus Σ over the own
   blocks of `block_level_counts` (both already public; per level and kind, M2L's V boxes included), and M2L's per-call
   term (`LevelCosts::m2l_call` on each level with a V box). `Row::rank_rest` (appended) and the work model per rank's
   columns "global modelled s" and "per-call s" (appended): each rank's modelled seconds of the `Global` rows and of the
   per-call terms, by the same constants as the cut (the class's, the largest over the ranks).
4. **Scripts**: `tools/helmholtz/tasks/ch8-2-runs.sh` (stages below, one setting per launch, `TAG` for A B B A numbering as
   cha-7e2-runs.sh), `ch8-2-tables.py` on `common.py` (and `ch8-1a-tables.py`'s readers where they fit).
5. Report `tetraleaf-validate/results/helmholtz-ch8-2.md` in Phase 5S T9's format; `tetraleaf-validate/CLAUDE.md`'s
   harness line gains CH8.2's columns; the roadmap's decisions as signed off.

## Tests that prove it
In `tests/helmholtz_accuracy.rs`'s `check_top` (small W1 case, about 3,000 points; on 1 rank in CI, 2, 4 and 6 ranks by
hand on the M6 at opt-level 1):
- `--routing`: `Case::routing = Some(Direct)` and `Some(Tree { fan_out: 2 })` give the default's checksum bit for bit
  (every routing the same bits, `Direct` the oracle); `Row::routing` the routing built; `None` is the library's
  (`check_defaults` holds `Case::defaults` to `HelmholtzFmmBuilder::new`, unchanged).
- The buffers: per level Σ_r sent = Σ_r received over the ranks (every value sent is received once), sent = 0 and
  received = 0 on one rank.
- The `Global` rows: per level and kind, rest ≥ 0 and Σ_blocks + rest = `level_counts` (P2M, L2P, M2P and P2P: rest 0); the
  rest's modelled seconds plus the blocks' plus the per-call terms equal "Work model per rank"'s modelled seconds (to
  rounding, 1e-12 relative).
- The bits of every timed launch: each case's checksum the same at every node count, split, cut, cap and routing (the
  report's invariance table), and equal to CH8.1d's where the case is the same (W1 kD = 500 `43c84381e23db8ea`, kD = 1000
  `674f1ef4da0032c2`, W3 `90a8b29d243bb93b`).

## Checks
`/verify` (the Kathleen lane: the workspace checks as `check.sbatch root strict` and `mpi.sbatch 1 2 4 8` on Kathleen;
on the M6 fmt, `cargo clippy -p tetraleaf-validate --all-targets -- -D warnings` (and `--features rustfft`, `cpu`
check), docs, `tests/helmholtz_accuracy.rs` at opt-level 1 at 1, 2, 4 ranks); `common.py selftest`, `ch8-2-tables.py
selftest`, `shellcheck`.

## Machine runs
Kathleen only (Xeon Gold 6248, AVX-512; 40 cores per node). Release `helmholtz_accuracy` built once (`build.sbatch`), BLAS
threads 1, one rank per core bound (`--map-by ppr:20:socket:PE=1 --bind-to core`; 4 × 10 by `ppr:2:socket:PE=10`), the
slow nodes excluded (`--exclude=node-c11b-004,node-c11b-013`), `PSM2_TID=0`. Every launch under the library's defaults
(`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost --diagonal-build interpolated --pruning default --node-tables
auto --top-bytes default`; the harness's own `--top-bytes` default is `off`, so it is named), ε = 10⁻⁶, `--work --levels
--top`, `--evaluations 3` (the row's time is the slowest rank's last evaluation, the first touching the buffers; a setting's time the median over its launches), one setting per launch,
no sampler in a timed launch. Cases: W1 at kD = 250 (N ≈ 0.50 M), 500 (1.99 M), 1000 (7.96 M); W3 at 10⁶ points (D12) and
kD = 500.

| stage | nodes (QoS) | what | launches |
| --- | --- | --- | --- |
| strong | 1 (`singlenode`), 2 (`test`), 4 (`small`) | W1 kD 500, W1 kD 1000, W3 kD 500 at 40 × 1 and 4 × 10, the cut off; two launches each (A B, then B A over the splits) | 24 per node count |
| weak | 1, 2, 4 | W1 at about 12,400 points per rank: kD = 250 (1 node), 354 (2), 500 (4); W3 at kD = 500, 0.5 M, 1 M, 2 M points; 40 × 1; two launches each | 4 per node count |
| cut | 2, 4 | `--work-cut off` / `on`, A B B A, W1 kD 500 and W3 kD 500, AVX-512 and AVX2 (`--p2p avx2`) | 16 per node count |
| cap | 2, 4 | `--top-bytes default` / `node:4096` / `off`, A B C C B A, W1 kD 1000 and W3 kD 500 | 12 per node count |
| memory | 1, 2, 4 | the strong cases at 40 × 1 with `--node-memory 20` (node peak Pss), the cap's three settings at 2 and 4 nodes | 3 + 9 + 9 |
| routing | 4 | `--routing direct` against the default tree, W1 kD 1000, one launch each (traffic and time, no decision) | 2 |
| counted | 4 | oversubscribed, never timed: 320 and 640 ranks (80, 160 per node, `--bind-to none`), W1 kD 500 and W3 kD 500, `--evaluations 1 --node-memory 20`: held boxes, R, exchange buffers, node Pss, checksum | 4 |
| gates | 1 (`singlenode`) | the earlier gates' cases at several ranks per node, rerun as they ran (below) | 3 jobs |
| neon | locust, 72 × 1 | `--work-cut off` / `on`, A B B A, W3 kD 500 (question 1): detached, timed only when the locust lane has no timing running and the load gate passes (`GATE=1`; the user's other projects' processes checked) | 4 |

**The gate cases under a changed default.** Since the last gates, three defaults changed on runs with more than one rank:
`NodeTables::Auto` (CH8.0d: per node above one rank per node), `TopBytes::PerNode(1 GiB)` (CH8.1b) and the local windows
(CH8.1d, no setting). Each changes routes or memory only, never a bit (their tasks' bits at 1–160 ranks), but the rule
asks for the rerun. Runs at one rank per process tree (one rank × 40 threads) see none of them: the H4 gate's
`helmholtz_boxes` runs (job 672173, 672715) and the H6 gate's (`h6-gate-runs.sh`, 1 × 40) are not rerun, with that reason.
Rerun as they ran, at 4 × 10, comparing our errors and checksums with the archived outputs
(`~/projects/fmm-archive/kathleen/ch2-5/`, `runs/h5-gate2/avx512/`):
- the H2 gate's Yukawa gated cases (CH2.5, jobs 687283, 687284, 687286): `ch2-5-runs.sh gate-w1`, `gate-w3`, `controls`;
- the H5 gate's second run on AVX-512 (job 689590): `h5-gate2-runs.sh fmm3d-x86`.
FMM3D's side reruns with them (the scripts run both); only ours is compared.

**Readings, fixed before the runs.**
- *Efficiency* (reported, no decision): strong, the median evaluation (slowest rank) at 1 node over 4 × that at 4 nodes,
  and 2 nodes likewise; weak, the 1-node time over the 4-node time. The build reported beside it, by part.
- *The cut's default* (CHA.7e2's reading): on where, on every class run (AVX-512 and AVX2 at 2 and 4 nodes; NEON on W1 from CHA.7e2 and on W3 by the `neon` stage), every
  workload (W1, W3) and node count run, the busiest rank's measured compute net of the diagonal form's barriers ("Work
  model"'s `net max s`, the median of a setting's two launches) is at least 2 % lower with the cut, and its evaluation no
  slower beyond the two settings' launch spread; else off.
- *The byte cap* (CH8.1b's question 1): 1 GiB per node is kept unless `off` or `node:4096` gives an evaluation lower than
  the default's by more than max(2 %, the larger launch spread) on a case at 2 or 4 nodes; then the smallest of the two
  that does is proposed, provided its node peak Pss stays at most half a node's memory (96 GB) on every memory run; the
  exchange's buffers per node (item 2) are reported under each setting and name what the cap moves.
- *The `Global` rows and the per-call term* (CH8.1c): left out with the reason "they stay with the rank: `Octree::repartition`
  moves blocks only" if, on every cut launch, the spread over the ranks of their modelled seconds (max − min) is below 2 %
  (the cut's least gain) of the busiest rank's modelled compute; else a follow-up task (per-rank fixed loads in the
  repartition, a Laplace path) off the list. The replans after the cut (`VAfterPlan`, Yukawa's `YukawaVPrice::Chosen`)
  are measurement or opt-in settings, not defaults: not reweighed, with that reason.
- *Bits*: every checksum of a case the same over node counts, splits, cut, cap and routing.

Budget: about 12 node-hours (strong 3, weak 1, cut 3, cap 2.5, memory and counted 1.5, gates 1).

## Constraints and risks
- Constraint 1: no Laplace file changes (only `tetraleaf-validate` and `tools/`); no D9.
- Constraint 2: every output bit for bit; the cut, cap and routing move partitions or routes only (checked by checksums).
- Constraint 9: unchanged (no rule changed here unless a default is adopted; then the class-dependent part is agreed).
- Calibrations made under defaults this task may change: the cut's default changes no output and no calibration reads
  the partition; CHA.7d's cost model is the cut's input, not changed. The byte cap changes no compute.
- Kathleen's second-time slowdown in a launch (1.09–1.20×, CH4.3b2c): one setting per launch, A B B A.
- Risk: the 640-rank counted runs may exceed a node's memory at 160 ranks per node (W1 kD 500 at 40 per node: ~14 GB);
  expected ~50 GB, within 192 GB; the job stops at the first failure and the report says so.

## Pending runs
None. Ran 2026-12-13 (binary built by job 691357 at 07318f4e; outputs in `~/projects/fmm-archive/kathleen/ch8-2/` and
`~/projects/fmm-archive/locust/ch8-2/neon/`):
- Kathleen 691360 (1 node, node-c11a-098, 446 s), 691358 (2 nodes, node-c11a-[012,015], 776 s), 691359 (4 nodes,
  node-c11a-[067,078,083,116], 853 s): `ch8-2-campaign.sh <B> <root> <n>`, 123 launches, all exit 0.
- locust 15:29–15:40 UTC (the locust lane's go): the `neon` stage, four launches, each at load < 2 with no build running.
- Kathleen 691362 (node-c11a-098, 2029 s): the gate cases, 72 of our rows identical to the gates'; FMM3D `default` out of
  memory on W2 at 10⁻³ as at the gate.
- Kathleen 691361 (node-c11a-066, at 1cafb5ca): `check.sbatch root strict` (`/verify`'s workspace checks): every step
  passed, the root `cargo test` at opt-level 0 in 9,163 s; `cargo test --workspace` passed up to `helmholtz_yukawa` when
  the four hours ran out (as at CH8.1b, 690855; corrected at the HR, H0 and H8 gate, review 2026-12-14, G5).
- Kathleen 691477 (node-c11a-012, at 7be201f2, the 4 GiB cap): `mpi.sbatch 1 2 4 8`, every launch passed.

## Deviations
- The plan said a row's time is "the median of the slowest rank's evaluations"; the harness reports the last of three
  (the first touches the buffers). Corrected before the runs; a setting's time is the median over its launches.
- Names and counts against the plan's "Changes" and table: `Row::rank_rest` became `RankWork::rest` (with the counts it
  splits); the exchange's buffers are a per-run column pair (rank max, node max) of "Top and stores per rank and node",
  not a per-level column; weak ran 4, 2 and 2 launches and memory 3, 7 and 7 at 1, 2 and 4 nodes (strong's cases reused).
- `check_top` runs two more FMMs (`Direct`, the tree with fan-out 2) on its W1 case of 3,000 points:
  `tests/helmholtz_accuracy.rs` at opt-level 1 on the M6 took 40.7 s at one rank (CH9.0b2's record: 67 s on a loaded M6).
- The NEON launches were gated by a wrapper (load < 2, no build process of any user) before `ch8-2-runs.sh` had `GATE=1`,
  which the self-review asked for and which the script now has.
- The tables split the bits by machine class (each class has its own leaf sizes and kernels): NEON's and AVX2's
  checksums are compared within their class, AVX-512's against CH8.1d's.

## Open questions
None open. Signed off at the plan, 2026-12-13 (the user, each "(Recommended)"):
1. NEON for the cut's reading: "One W3 run on locust (Recommended)": W3 at kD = 500, 72 × 1, cut off and on A B B A,
   timed only when the locust lane times nothing and the load gate passes; NEON's W1 from CHA.7e2 stands.
2. The byte cap: "As proposed (Recommended)": default, `node:4096`, `off`, the reading above.
3. The `Global` rows: "Measure, give reason (Recommended)".
4. The gate reruns: "Rerun both as they ran (Recommended)"; the H4 and H6 gate runs (one rank × 40 threads) not rerun,
   with the reason.

The PR's questions, signed off 2026-12-13 (the user, in the session):
1. The byte cap: "Adopt 4 GiB (Recommended)": `TOP_NODE_BYTES` = 4 GiB per node, proposal §6.6 amended (Appendix A).
2. The cut: "Keep off (Recommended)".
3. CH8.6: "Before H8.G": on the Kathleen lane's list, in H8.G's *Needs*.
