# Helmholtz CH8.4: the table store under the tables per node

Task plan and record: `docs/helmholtz/tasks/CH8.4.md`. Roadmap: CH8.4 (H8, off the priority list; added at CH8.0d, whose
tests found that at k doubled under `NodeTables::PerNode` rank 1 of 2 rebuilt level 4's parts its store did not hold).

## 0. Summary

- **The loss, measured.** Under the tables per node each rank's table store holds its share of the diagonal form's and
  the RCR tables' units (`assign_units`, longest first by the units' lengths), and at 2k the units' list changes, so the
  shares fall to other ranks. On W1's sphere at 7,957,747 points (W1's at kD = 1000), kD = 250, 500, 1000 in one sweep at
  40 × 1 on Kathleen, the node took 1 of 197 diagonal units from its stores at kD = 500 and 6 of 210 at kD = 1000, and
  none of the RCR parts (84 and 20). Per rank each rank's store gives every finer level: a rank builds 35 diagonal units
  and 4 RCR parts at kD = 500 and 1000.
- **An assignment that keeps a part's owner, tried.** A unit some rank's store holds goes to the lowest such rank at no
  load (one all-reduce over the node), the rest longest first as before. It made the node build exactly per rank's 35
  and 4 at the warm kDs (taking 162 and 175 diagonal units, 80 and 16 RCR parts), saved 29–31 % of the node's
  thread-seconds of the diagonal tables (6.74 against 9.77 s at kD = 500, 23.35 against 32.89 s at kD = 1000), and
  changed no bit (every checksum equal over the five settings and three launches).
- **The wall time, read by the plan's rule.** The build's "diagonal tables" + "RCR tables" (the slowest rank's), median
  of three launches: 0.595 against 0.653 s at kD = 500, 2.736 against 3.052 s at kD = 1000 (−9 % and −10 %), each
  within the larger spread of the two settings (0.184 s and 0.641 s, the current assignment's). By the reading fixed
  before the runs the assignment is **not worth one**, and it is left out of the branch (question 1 of the PR offers it).
- **Why the wall time barely follows.** The new coarse level (p = 241 at kD = 1000) is 70 % of the diagonal work
  (23.35 of 33.16 thread-s, 35 units of about 0.67 s) and is built under both assignments: the slowest rank builds one of
  its units (0.70 s) either way, and the rest of its 1.80 s is the fill's buffers, windows and the leader's copy, which
  no owner changes. The RCR parts are fewer than the ranks (20 at kD = 1000) and the fill's time is its largest part's
  (CH8.0c3 §4): 0.87–0.94 s under every per-node setting.
- **Per node against per rank.** Without any reuse the fill per node (2.89 s at kD = 1000, cold) is 8.8× faster than
  per rank with a full store (25.41 s; cold per rank 35.72 s): the per-rank store saves 29 %, the per-node fill 92 %.
- **Kept.** The harness's level tables now sum the parts and thread-seconds over the ranks (`built Σ`, `reused Σ`,
  `thread-s Σ`); `helmholtz_m2l` runs both octaves (RCR under Rotation, the diagonal form) per node, bit for bit with the
  storeless FMM, and prints the node's reuse.

## 1. Setup

- **Machine.** Kathleen job 693341 on node-c11a-010, 2026-12-17 07:36–08:01 (`singlenode`, c11b-004 and c11b-013
  excluded), Xeon Gold 6248, AVX-512. 40 ranks × 1 thread, `--map-by slot:PE=1 --bind-to core`, BLAS threads 1, release.
- **Binaries.** Two builds of `helmholtz_accuracy` from the branch: A (`f1fa410b` with `node_tables.rs` as on `main`:
  the units' own owners, the library as merged; job 693340) and B (`103fcb66`: with the held-unit assignment). Both carry
  the harness's sums over the ranks.
- **Workload.** W1's sphere at a fixed N, `w1:7957747` (W1's count at kD = 1000), the same points and domain at every kD,
  so level l + 1 at 2k is level l at k. One launch is the sweep kD = 250, 500, 1000 in order; ε = 10⁻⁶; `--settings
  defaults` (every library setting: Auto with waves, the diagonal form's time rule, the near rules, pruning) with the
  tables named, `--levels`. Levels 2–7 take the diagonal form at kD = 1000 (34 classes each), degrees 241, 129, 71, 41,
  26, 17 from level 2.
- **Settings** (one per launch, three launches each, the passes in the order A B B A over the five):
  - `rank-store`, `rank-cold`: `--node-tables rank --diagonal-budget max` (per rank at per node's levels: the per-rank
    signature budget would send kD = 1000's levels 2–3 to RCR, CH8.0c3 §4), with a store of 65,536 MiB per rank (no
    eviction) and without; binary A.
  - `node-store-a`, `node-store-b`: `--node-tables node` with the same store, binaries A and B.
  - `node-cold`: `--node-tables node`, no store, binary B (without a store B assigns as A).
- **Measures.** Counts: the tables "M2L tables by level" (family `diagonal`) and "RCR tables by level", columns "built Σ"
  and "reused Σ", summed over the ranks and levels (under per node the node's whole build, under per rank 40 times a
  rank's); thread-seconds "thread-s Σ" the same. Times: table "Build", "diagonal tables s" and "RCR tables s", the slowest
  rank's (the fill's waits in its buffers' and windows' barriers included). Counts are deterministic; the first pass's
  are shown.
- **The reading** (the plan, fixed before the runs): the assignment is adopted if B's median of the two parts' sum is
  below A's at kD = 500 or 1000 by more than the larger of the two settings' spreads (max − min over the three launches)
  there, with every checksum equal to `node-cold`'s; else it is not worth one.

## 2. Parts (`ch8-4-tables.py`, the first pass; summed over the ranks and levels)

| setting | kD | diagonal built Σ | diagonal reused Σ | diagonal thread-s Σ | RCR built Σ | RCR reused Σ | RCR thread-s Σ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| rank-store | 250 | 6480 | 0 | 128.929 | 3280 | 80 | 1.400 |
| rank-store | 500 | 1400 | 6480 | 262.448 | 160 | 3200 | 6.641 |
| rank-store | 1000 | 1400 | 7000 | 921.292 | 160 | 640 | 51.014 |
| rank-cold | 250 | 6480 | 0 | 130.755 | 3360 | 0 | 1.410 |
| rank-cold | 500 | 7880 | 0 | 394.201 | 3360 | 0 | 8.029 |
| rank-cold | 1000 | 8400 | 0 | 1315.817 | 800 | 0 | 58.910 |
| node-store-a | 250 | 162 | 0 | 3.225 | 84 | 0 | 0.039 |
| node-store-a | 500 | 196 | 1 | 9.774 | 84 | 0 | 0.194 |
| node-store-a | 1000 | 204 | 6 | 32.886 | 20 | 0 | 1.396 |
| node-store-b | 250 | 162 | 0 | 3.300 | 84 | 0 | 0.043 |
| node-store-b | 500 | 35 | 162 | 6.738 | 4 | 80 | 0.174 |
| node-store-b | 1000 | 35 | 175 | 23.351 | 4 | 16 | 1.319 |
| node-cold | 250 | 162 | 0 | 3.292 | 84 | 0 | 0.045 |
| node-cold | 500 | 197 | 0 | 10.004 | 84 | 0 | 0.215 |
| node-cold | 1000 | 210 | 0 | 33.158 | 20 | 0 | 1.524 |

- Per rank every rank builds 35 diagonal units and 4 RCR parts at kD = 500 and 1000 with its store (1400 and 160 over
  40 ranks), all of 197 and 210 (84 and 20) without. Under per node with the units' own owners (A) the node builds
  196 + 1 and 204 + 6: its stores give almost nothing, the loss CH8.0d found. With the held-unit assignment (B) the node
  builds per rank's 35 and 4 once.
- The diagonal thread-seconds at kD = 1000 by level (node-cold, the first pass): level 2 (p = 241) 23.36, level 3
  (p = 129) 6.67, level 4 2.00, levels 5–7 1.13: the new coarse level is 70 % of the work and is new at every kD.
- The node's sums under per node are about 1/40 of per rank's (3.3 against 130.8 diagonal thread-s at kD = 250): one copy
  per node, CH8.0c2b's fill.

## 3. Times (median of three launches, spread max − min; the slowest rank's)

| setting | kD | diagonal tables s | RCR tables s | both s (spread) | build s | evaluate s (spread) | passes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| rank-store | 250 | 3.373 | 0.037 | 3.410 (0.283) | 4.10 | 5.73 (0.08) | 3 |
| rank-store | 500 | 6.905 | 0.173 | 7.077 (0.361) | 7.71 | 7.26 (0.15) | 3 |
| rank-store | 1000 | 24.084 | 1.326 | 25.407 (0.180) | 26.13 | 16.22 (0.20) | 3 |
| rank-cold | 250 | 3.352 | 0.037 | 3.389 (0.420) | 4.08 | 5.75 (0.05) | 3 |
| rank-cold | 500 | 10.220 | 0.208 | 10.429 (0.113) | 11.11 | 7.28 (0.22) | 3 |
| rank-cold | 1000 | 34.196 | 1.519 | 35.715 (0.255) | 36.36 | 16.35 (0.14) | 3 |
| node-store-a | 250 | 0.171 | 0.023 | 0.194 (0.061) | 1.02 | 5.46 (0.20) | 3 |
| node-store-a | 500 | 0.527 | 0.126 | 0.653 (0.184) | 1.66 | 6.17 (0.24) | 3 |
| node-store-a | 1000 | 2.187 | 0.865 | 3.052 (0.641) | 4.17 | 11.34 (0.05) | 3 |
| node-store-b | 250 | 0.169 | 0.025 | 0.194 (0.001) | 1.01 | 5.61 (0.00) | 3 |
| node-store-b | 500 | 0.459 | 0.136 | 0.595 (0.006) | 1.58 | 6.34 (0.47) | 3 |
| node-store-b | 1000 | 1.799 | 0.937 | 2.736 (0.024) | 3.81 | 11.24 (0.11) | 3 |
| node-cold | 250 | 0.169 | 0.025 | 0.194 (0.001) | 1.01 | 5.60 (0.03) | 3 |
| node-cold | 500 | 0.524 | 0.140 | 0.664 (0.010) | 1.67 | 6.10 (0.05) | 3 |
| node-cold | 1000 | 1.971 | 0.921 | 2.890 (0.165) | 4.00 | 11.21 (0.02) | 3 |

The passes of the per-node settings' diagonal tables (s): at kD = 500 A 0.527, 0.516, 0.699; B 0.461, 0.455, 0.459;
cold 0.522, 0.532, 0.524. At kD = 1000 A 2.187, 1.940, 2.572; B 1.786, 1.799, 1.800; cold 1.955, 2.118, 1.971.

- **The reading.** kD = 500: B 0.595 s against A 0.653 s (B − A −0.058 s; larger spread 0.184 s). kD = 1000: B 2.736 s
  against A 3.052 s (B − A −0.316 s; larger spread 0.641 s). Neither below by more than the spread: **not worth one**.
  A's spread comes from its third pass at both kDs (0.699 and 2.572 s of diagonal tables); without it B would still be
  below A by 0.06–0.39 s of diagonal tables, but the rule was the spread of all three. Against `node-cold` (no store at
  all) B − cold is −0.069 and −0.154 s, A − cold −0.011 and +0.162 s.
- **Where B's time goes.** Its slowest rank's diagonal step at kD = 1000 is 1.80 s, of which its one level-2 unit is
  0.70 s ("thread-s" of the table "M2L tables by level", the largest rank's) and no other unit is built (levels 3–7 build
  nothing on any rank); the remaining 1.1 s is the fill's two `NodeBuffer`s, the windows and the leader's copy of every
  unit into them (499 MB of diagonal tables a node), the same under every assignment. Under A the largest rank's share
  of level 3 was four units (0.75 s) beside level 2's one (0.99 s), each the largest over the ranks, so on up to two
  ranks. A wall-time gain needs the new coarse level's units, which no store holds.
- **RCR.** 20 parts for 40 ranks at kD = 1000: the step is its largest part's (CH8.0c3 §4), 0.87–0.94 s under every
  per-node setting; B's 4 built parts do not shorten it.
- **Evaluation.** Unchanged by the owners (the same tables, the same window): 6.10–6.34 s at kD = 500 and 11.21–11.34 s
  at kD = 1000 per node; per rank 7.26–7.28 and 16.22–16.35 s (CH8.0c2a's signatures per node). Reported, not read.
- **Checksums.** Every launch of every setting gives one checksum per kD: 23844d324f9ec09c (250), 49e4a3f53c13186c (500),
  b27ad5012e712fe1 (1000); errors φ 7.31e-8, ∇φ 1.04e-7 at kD = 1000 (§9.1's samples against the direct sum).

## 4. The decision and what stays

- By the plan's rule the held-unit assignment is not adopted: its code (the store's query `TableStore::holds`,
  `HelmholtzTables::parts_held`, `DiagonalM2l::classes_held`, `Conversions::held`, and `node_tables.rs`' `holders`) is
  reverted on the branch (`e54c713b`; the assignment's commits `166a552d` and `6918a7a0` hold it). The PR's question 1
  asks whether to keep it instead.
- The reason it is not worth one: a sweep's warm build per node is bound by the new coarse level's units (70 % of the
  diagonal work, built under any owners) and by the fill's fixed copy, so keeping the finer levels' owners saves
  29–31 % of the node's thread-seconds but 0.06–0.32 s (9–10 %) of the step's wall time, within the launches' spread; and
  the per-node fill without any reuse is already 8.8× faster than per rank with a full store at kD = 1000.
- Stays: the harness's sums over the ranks (`TableLevel::built_total`, `reused_total`, `seconds_total`; the columns
  "built Σ", "reused Σ", "thread-s Σ" of both level tables), and `helmholtz_m2l`'s `check_octave_per_node` (the RCR octave
  under Rotation and the diagonal octave per node, bit for bit with the storeless FMM at k and at 2k; on a node of one
  rank every finer level taken from the store; the node's counts printed).

## Reproduction

```sh
# Kathleen, from the branch's tree: binary A with node_tables.rs as on main, binary B with the assignment (`103fcb66`, the library of 6918a7a0)
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy    # each, copied to runs/ch8-4/bin/
BIN_A=…/helmholtz_accuracy-a BIN_B=…/helmholtz_accuracy-b tools/helmholtz/tasks/ch8-4-runs.sh runs/ch8-4/timed timed
python3 tools/helmholtz/tasks/ch8-4-tables.py runs/ch8-4/timed
```

Raw outputs: `~/projects/fmm-archive/kathleen/ch8-4/` (`timed/`, `smoke/`, `bin/*.revision`).
