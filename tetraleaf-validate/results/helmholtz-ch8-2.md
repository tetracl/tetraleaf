# Helmholtz CH8.2: Kathleen scaling at kD of a few hundred

Record `docs/helmholtz/tasks/CH8.2.md`; proposal §10 CH8.2 ("efficiency and memory reported as Phase 5S"), §6.6; the plan
to H9.G, decision 11 (H8's one timing campaign). The plan's questions 1–4, signed off 2026-12-13, each "(Recommended)":
NEON by one W3 run on locust, the byte cap's reading as proposed, the `Global` rows measured with the reason, the gate
cases at several ranks per node rerun as they ran. Runs by `tools/helmholtz/tasks/ch8-2-campaign.sh` (on
`ch8-2-runs.sh`), tables by `tools/helmholtz/tasks/ch8-2-tables.py`; raw outputs in
`~/projects/fmm-archive/kathleen/ch8-2/` and `~/projects/fmm-archive/locust/ch8-2/neon/` (outside the repository).
Reproduce (`<B>` `target/release/examples/helmholtz_accuracy`, `<R>` an out-root):

```sh
tools/helmholtz/tasks/ch8-2-campaign.sh <B> <R> 1     # singlenode
tools/helmholtz/tasks/ch8-2-campaign.sh <B> <R> 2     # small, 2 nodes
tools/helmholtz/tasks/ch8-2-campaign.sh <B> <R> 4     # small, 4 nodes
GATE=1 tools/helmholtz/tasks/ch8-2-runs.sh <B> <N> 72 base-w3k500 cuton-w3k500 cuton-w3k500 base-w3k500   # locust
tools/helmholtz/tasks/ch8-2-tables.py <R> <N>
tools/helmholtz/tasks/ch8-2-tables.py gates <R>/gates/ch2-5/gate-w1 <archive>/ch2-5/gate-w1 …   # §9, the pairs listed there
```

**Machines.** Kathleen: Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores and 192 GB per node, Open MPI 4.1.6 over Omni-Path
(PSM2, `PSM2_TID=0`, `PSM2_ERRCHK_TIMEOUT=10:40:2`), BLAS threads 1, bound one rank per core (`--map-by
ppr:20:socket:PE=1 --bind-to core`; 4 × 10 by `ppr:2:socket:PE=10`), the slow nodes (c11b-004, c11b-013, about 3× slow at N ≥ 10⁶) and node-c11a-011 (busy HFI contexts, Phase 5S) excluded: job
691360 (1 node, node-c11a-098), 691358 (2 nodes, node-c11a-[012,015]), 691359 (4 nodes, node-c11a-[067,078,083,116]);
the build 691357; all 2026-12-13, 15:39–16:07 UTC. locust (Neoverse V2, NEON), 72 × 1, Open MPI 5, in the locust lane's
window (15:29–15:40 UTC): a wrapper started each launch only when the 1-minute load was below 2 and no `cargo`, `rustc`,
`cc1plus`, linker or `fmm3d_driver` process of any user ran (`pgrep -x`; tetraloma's builds run under the same account),
before `ch8-2-runs.sh` had its `GATE=1` (added after these runs, at the self-review). **Timed across nodes** (Kathleen, 1–4 nodes), **timed on one node** (locust), **counted, never timed**
(Kathleen oversubscribed at 320 and 640 ranks; the node-memory sampler's launches).

**Settings.** Every launch ε = 10⁻⁶ under the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx
cost --diagonal-build interpolated --pruning default --node-tables auto --top-bytes default`; the harness's own
`--top-bytes` is `off` and is named), the cut off unless named, `--work --levels --top`, `--evaluations 3` in a timed
launch (a row's time is the slowest rank's last evaluation; the first touches the buffers), `--evaluations 1
--node-memory 20` in a sampled one. One setting per launch; a setting's time is the median of its launches, its spread the
largest over the smallest. Cases: W1 at kD = 250, 354, 500, 1000 (N = 0.50, 1.00, 1.99, 7.96 M); W3 at kD = 500 with
0.5, 1 and 2 × 10⁶ points. The Helmholtz FMM has no overlapped path, so Phase 5S's overlap and Phase 5-against-5S
columns have no counterpart here.

## Summary

- **Strong scaling** (§1): from one node to four the evaluation scales at **0.56–0.59 on W1** (kD = 500 and 1000) and
  **0.65–0.68 on W3**, 0.77–0.87 from one to two; 4 × 10 per node is 3–13 % faster than 40 × 1, but for W3 on 2 nodes (2 % slower).
  Phase 5S's Laplace reached 0.93–1.11 at N = 10⁷.
- **What limits it** (§2): the rows of the `Global` boxes (the shared ancestors above every block, which each sharing
  rank computes and the cut cannot move) take **25–52 % of the ranks' modelled compute on W1** at kD = 500 and 1000
  (11–39 % on W3), and do not
  shrink with the ranks: the busiest rank's fall only 0.75 → 0.57 → 0.51 s (W1 kD = 500) while the mean modelled
  compute halves 1.92 → 1.02 → 0.58 s, so at four nodes they are 44–64 % of the busiest rank's. The busiest rank's
  measured compute over the mean grows 1.13–1.19 → 1.27–1.51; the exchanges and waits grow from 6–8 % of the evaluation to
  18–22 %.
- **Memory** (§4): a node's peak Pss at 40 ranks per node falls with the nodes, 13.5 → 11.8 GB (W1 kD = 500), 46.8 → 36.1
  GB (kD = 1000), 13.2 → 11.2 GB (W3); the stores per node shrink, the top's buffers stay at the cap, and the multipole
  exchange's buffers are **the second largest holding at kD = 1000 and on W3** (5.7–8.1 GiB per node at kD = 1000, 1.8–2.2
  GiB on W3; on W1 at kD = 500 0.7–1.0 GiB, below the top's 1.6–1.7), and grow with the ranks per node (6.7–10.8 GiB per
  node at 160 per node, counted).
- **The cut** (§5), by CHA.7e2's reading: **off** (unchanged). It passes at 2 nodes on AVX-512 and AVX2, W1 and W3 (the
  busiest compute 2.8–5.1 % lower), and fails at 4 nodes on both classes and workloads (0.2–4.9 % higher) and on NEON
  (no move). The evaluation is nevertheless 4.6–5.5 % faster with the cut at 4 nodes; kept off
  (signed off 2026-12-13: "Keep off (Recommended)").
- **The `Global` rows and the per-call term** (CH8.1c's *Done when*; §5, §2): left out of the weights, the reason
  measured: the per-call term is 0 at these settings, the `Global` rows' spread over the ranks is 17–42 % of the busiest
  rank's modelled compute (5.6 % on NEON), far above the plan's 2 %, so the reading gives a follow-up task: CH8.6,
  before H8.G (signed off 2026-12-13: "Before H8.G").
  The replans after the cut (`VAfterPlan`, Yukawa's `Chosen`) are not defaults: not reweighed.
- **The byte cap** (§6), by the plan's reading: **raised to 4 GiB per node** (`TOP_NODE_BYTES`; signed off 2026-12-13,
  "Adopt 4 GiB (Recommended)"; every launch here ran under the 1 GiB default of the time, named `base`): on W1 at kD = 1000 on 2
  nodes `node:4096` is 3.6 % faster than 1 GiB beyond the 2 % bound, and the node's peak Pss is lower (38.8 against 39.7
  GB, although the top's buffers grow by 4.4 GiB and the exchange's fall by 3.8: not explained by these two counts); on the three other cases within ±1.6 % (W3 on 2 nodes −7.5 %
  with a 12 % spread). The same job's strong part ran 1 GiB on that case at 7.885 s, the speed of `node:4096`.
- **Routing** (§7): the direct exchange and the forwarding tree time the same at 160 ranks (5.739 against 5.708 s); the
  tree receives 40 % fewer messages (10,448 against 17,292).
- **Bits** (§8): every case's checksum the same over every launch of its class (node counts, splits, cut, cap, routing,
  oversubscription), AVX-512's equal to CH8.1d's.
- **The gate cases** (§9): the H2 gate's Yukawa cases and the H5 gate's AVX-512 run, rerun at 4 × 10 under the changed
  defaults: 72 of 72 of our rows with the gate's errors and checksums.

## 1. Strong scaling (timed across nodes)

The evaluation (s), the efficiency 1→2 and 1→4 (the speed-up over the node ratio), the build (s, slowest rank) and the
spread of the evaluation's two launches at 1, 2 and 4 nodes:

| case | split per node | 1 node s | 2 nodes s | 4 nodes s | eff. 1→2 | eff. 1→4 | build 1 s | build 2 s | build 4 s | spread at 1, 2, 4 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| W1 kD = 500 | 40 × 1 | 2.412 | 1.573 | 1.026 | 0.767 | 0.587 | 0.970 | 0.951 | 0.901 | 0.1 %, 11.8 %, 0.1 % |
| W1 kD = 500 | 4 × 10 | 2.218 | 1.365 | 0.933 | 0.812 | 0.594 | 1.521 | 1.144 | 0.968 | 0.5 %, 0.1 %, 1.1 % |
| W1 kD = 1000 | 40 × 1 | 12.711 | 7.885 | 5.710 | 0.806 | 0.557 | 4.123 | 3.837 | 3.514 | 1.4 %, 0.1 %, 0.0 % |
| W1 kD = 1000 | 4 × 10 | 11.790 | 7.224 | 5.021 | 0.816 | 0.587 | 6.655 | 4.915 | 4.046 | 2.3 %, 0.5 %, 1.2 % |
| W3 kD = 500, N = 1 M | 40 × 1 | 4.495 | 2.591 | 1.649 | 0.867 | 0.681 | 1.012 | 0.929 | 0.885 | 0.4 %, 0.2 %, 0.2 % |
| W3 kD = 500, N = 1 M | 4 × 10 | 4.172 | 2.644 | 1.601 | 0.789 | 0.652 | 1.619 | 1.220 | 1.027 | 0.8 %, 2.3 %, 2.2 % |

- The build barely shrinks (0.97 → 0.90 s at kD = 500; 4.1 → 3.5 s at kD = 1000): its tables (one copy per node since
  CH8.0, filled by the node's ranks) and the levels' setup are per node, not per point.
- One of W1 kD = 500's two 2-node launches at 40 × 1 ran 11.8 % slower than the other; the cut part's two cut-off launches
  of the same case and nodes ran 1.488 s (median), so the strong table's 1.573 is the median of a pair with one outlier.

## 2. The evaluation by stage, and the `Global` rows (timed across nodes)

At 40 × 1, the median of the two launches: the evaluation, the busiest rank's level
calls net of the diagonal form's barriers ("Work model"'s `net max s`), its max over mean, the rest of the evaluation (the
exchanges, the waits on the busiest rank), the build's parts that depend on the points:

| case | nodes | ranks | evaluate s | busiest net compute s | net max / mean | rest s | rest share | octree s | routes s | plan s | evaluator s | build s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 kD = 500 | 1 | 40 | 2.412 | 2.229 | 1.158 | 0.183 | 7.6 % | 0.025 | 0.022 | 0.026 | 0.018 | 0.970 |
| W1 kD = 500 | 2 | 80 | 1.573 | 1.280 | 1.222 | 0.293 | 18.6 % | 0.023 | 0.013 | 0.015 | 0.052 | 0.951 |
| W1 kD = 500 | 4 | 160 | 1.026 | 0.805 | 1.400 | 0.221 | 21.5 % | 0.026 | 0.009 | 0.009 | 0.068 | 0.901 |
| W1 kD = 1000 | 1 | 40 | 12.711 | 11.823 | 1.194 | 0.888 | 7.0 % | 0.080 | 0.124 | 0.110 | 0.021 | 4.123 |
| W1 kD = 1000 | 2 | 80 | 7.885 | 6.931 | 1.294 | 0.954 | 12.1 % | 0.053 | 0.061 | 0.062 | 0.158 | 3.837 |
| W1 kD = 1000 | 4 | 160 | 5.710 | 4.584 | 1.514 | 1.126 | 19.7 % | 0.040 | 0.034 | 0.036 | 0.159 | 3.514 |
| W3 kD = 500, N = 1 M | 1 | 40 | 4.495 | 4.245 | 1.134 | 0.250 | 5.6 % | 0.016 | 0.013 | 0.059 | 0.010 | 1.012 |
| W3 kD = 500, N = 1 M | 2 | 80 | 2.591 | 2.297 | 1.147 | 0.295 | 11.4 % | 0.014 | 0.010 | 0.032 | 0.027 | 0.929 |
| W3 kD = 500, N = 1 M | 4 | 160 | 1.649 | 1.355 | 1.268 | 0.295 | 17.9 % | 0.019 | 0.009 | 0.017 | 0.061 | 0.885 |

The modelled compute per rank (CHA.7d's cost model, AVX-512's constants; the first 40 × 1 launch, `ch8-2-tables.py`'s
"The `Global` rows"), split by the harness's new columns into the
rows of the own blocks and the rows no block holds (`RankWork::rest`, the `Global` boxes'; M2L's per-call term is 0 on
every rank here): the mean over the ranks, the busiest rank's (by the model), the `Global` rows' mean, least and largest,
their share of the busiest rank's modelled compute and of the sum over the ranks (seconds):

| case | nodes | ranks | modelled mean | modelled max | Global mean | Global min | Global max | Global / busiest | Global / all |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 kD = 500 | 1 | 40 | 1.923 | 2.312 | 0.483 | 0.412 | 0.749 | 32.4 % | 25.1 % |
| W1 kD = 500 | 2 | 80 | 1.023 | 1.320 | 0.343 | 0.204 | 0.568 | 43.0 % | 33.6 % |
| W1 kD = 500 | 4 | 160 | 0.581 | 0.906 | 0.266 | 0.186 | 0.514 | 56.8 % | 45.8 % |
| W1 kD = 1000 | 1 | 40 | 10.008 | 12.334 | 3.134 | 2.624 | 4.906 | 39.8 % | 31.3 % |
| W1 kD = 1000 | 2 | 80 | 5.349 | 6.892 | 2.207 | 1.323 | 3.523 | 51.1 % | 41.3 % |
| W1 kD = 1000 | 4 | 160 | 3.072 | 4.806 | 1.610 | 1.088 | 3.084 | 64.2 % | 52.4 % |
| W3 kD = 500, N = 1 M | 1 | 40 | 3.485 | 3.997 | 0.393 | 0.273 | 0.510 | 9.5 % | 11.3 % |
| W3 kD = 500, N = 1 M | 2 | 80 | 1.837 | 2.200 | 0.617 | 0.379 | 0.824 | 37.5 % | 33.6 % |
| W3 kD = 500, N = 1 M | 4 | 160 | 0.994 | 1.255 | 0.384 | 0.265 | 0.566 | 44.1 % | 38.6 % |

- **The `Global` rows are the strong-scaling limit.** Their sum over the ranks grows with the ranks (W1 kD = 500: 19.3,
  27.4, 42.6 rank-seconds at 40, 80, 160 ranks), because a shared ancestor's level calls run on every rank that shares
  it, and the coarse levels at kD = 500–1000 run the diagonal form at p = 71–241 (the most expensive boxes of the tree).
  On W1 the model's busiest rank is the one with the most `Global` work (on W3 at 1 and 4 nodes not: ranks 35 against 16,
  9 against 139), and the measured busiest rank carries 43–64 % `Global` work by the model at 2 and 4 nodes (corrected at the HR, H0 and H8 gate, review 2026-12-14, B37); the cut, which moves blocks
  only, cannot reach it.
- The rest of the evaluation (exchanges, waits) grows from 6–8 % to 18–22 %: partly the multipole exchange (§4, §7),
  partly the wait on the busiest rank that the measured max over mean shows.

## 3. Weak scaling (timed across nodes)

| series | 1 node s | 2 nodes s | 4 nodes s | 1 → 4 (1 is perfect) |
| --- | ---: | ---: | ---: | ---: |
| W1, ~12,400 points per rank (kD = 250, 354, 500) | 0.497 | 0.699 | 1.026 | 0.484 |
| W3 kD = 500, 1.25 × 10⁴ points per rank (0.5, 1, 2 M) | 3.865 | 2.591 | 2.619 | 1.476 |

Neither series is weak in the work: W1 keeps its points per wavelength, so its points per rank stay fixed while kD grows,
and the far field's degrees (p ∝ kD a on the coarse levels) grow with it; W3 at fixed kD = 500 keeps the high-frequency
far field fixed (its coarse levels the same at every N) and adds near-field points, so its time falls from 0.5 M points on one node to 1 M
on two and holds at 2 M on four (why the 0.5 M tree costs more per rank was not measured; the leaf rule's trees differ with
N at the same kD). Phase 5S's weak series of
Laplace (fixed work per point) has no Helmholtz counterpart at fixed kD; these are reported as measured.

## 4. Memory per rank and per node (sampled and counted, never timed)

The node's peak Pss (`--node-memory 20`: the ranks' Pss summed by time, the largest node), the stores, the replicated top
(its all-gather buffer and the slots it writes) and the multipole exchange's buffers (`RankMemory::exchange_buffers`:
under the forwarding tree the send and forward buffers, together the values sent, and the staging and receive buffers,
each the values received), per rank (the largest) and per node (the largest sum), MiB; R's readers' threshold and boxes:

| part | case | setting | nodes | ranks | per node | Pss peak GB | stores MiB rank | stores MiB node | top MiB rank | top MiB node | exchange buffers MiB rank | exchange buffers MiB node | threshold | R boxes |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| memory | W1 kD = 500 | 1 GiB | 1 | 40 | 40 | 13.486 | 92.8 | 2912.1 | 43.3 | 1659.2 | 34.2 | 1061.8 | 10 | 179 |
| memory | W1 kD = 500 | 1 GiB | 2 | 80 | 40 | 12.628 | 76.3 | 2230.4 | 42.9 | 1650.2 | 27.0 | 884.4 | 17 | 178 |
| memory | W1 kD = 500 | 1 GiB | 4 | 160 | 40 | 11.793 | 71.8 | 1894.0 | 44.2 | 1703.0 | 27.7 | 763.8 | 30 | 190 |
| memory | W1 kD = 1000 | 1 GiB | 1 | 40 | 40 | 46.836 | 356.8 | 11475.5 | 26.8 | 1050.9 | 279.3 | 8341.5 | 35 | 15 |
| memory | W1 kD = 1000 | 1 GiB | 2 | 80 | 40 | 39.693 | 278.1 | 8385.1 | 50.0 | 1980.2 | 300.9 | 6274.8 | 66 | 28 |
| memory | W1 kD = 1000 | 1 GiB | 4 | 160 | 40 | 36.105 | 254.9 | 6845.2 | 50.0 | 1992.8 | 344.7 | 5882.1 | 131 | 28 |
| memory | W1 kD = 1000 | 4 GiB | 2 | 80 | 40 | 38.822 | 278.1 | 8385.1 | 168.6 | 6480.8 | 75.9 | 2421.1 | 15 | 248 |
| memory | W1 kD = 1000 | 4 GiB | 4 | 160 | 40 | 35.347 | 254.9 | 6845.2 | 172.4 | 6621.9 | 73.7 | 2033.3 | 28 | 259 |
| memory | W1 kD = 1000 | off | 2 | 80 | 40 | 41.858 | 278.1 | 8385.1 | 285.4 | 11023.0 | 43.6 | 1168.7 | 5 | 1392 |
| memory | W1 kD = 1000 | off | 4 | 160 | 40 | 37.947 | 254.9 | 6845.2 | 270.8 | 10395.0 | 43.9 | 1100.6 | 10 | 1185 |
| memory | W3 kD = 500, N = 1 M | 1 GiB | 1 | 40 | 40 | 13.199 | 94.7 | 3282.8 | 48.2 | 1831.8 | 72.0 | 2270.5 | 16 | 176 |
| memory | W3 kD = 500, N = 1 M | 1 GiB | 2 | 80 | 40 | 12.333 | 75.7 | 2517.1 | 47.9 | 1801.3 | 77.7 | 2043.1 | 28 | 171 |
| memory | W3 kD = 500, N = 1 M | 1 GiB | 4 | 160 | 40 | 11.242 | 63.8 | 2056.6 | 49.4 | 1831.9 | 82.5 | 1792.0 | 49 | 177 |
| memory | W3 kD = 500, N = 1 M | 4 GiB | 2 | 80 | 40 | 13.870 | 75.7 | 2517.1 | 144.7 | 5307.2 | 19.1 | 490.3 | 9 | 2170 |
| memory | W3 kD = 500, N = 1 M | 4 GiB | 4 | 160 | 40 | 12.871 | 63.8 | 2056.6 | 141.4 | 5154.1 | 16.5 | 450.6 | 16 | 2072 |
| memory | W3 kD = 500, N = 1 M | off | 2 | 80 | 40 | 15.145 | 75.7 | 2517.1 | 184.1 | 6972.9 | 7.3 | 135.7 | 5 | 3595 |
| memory | W3 kD = 500, N = 1 M | off | 4 | 160 | 40 | 13.437 | 63.8 | 2056.6 | 159.8 | 5926.5 | 12.4 | 287.9 | 10 | 2733 |
| counted | W1 kD = 500 | 1 GiB | 4 | 320 | 80 | 22.908 | 64.9 | 3292.9 | 23.7 | 1893.8 | 63.0 | 2373.4 | 238 | 46 |
| counted | W1 kD = 500 | 1 GiB | 4 | 640 | 160 | 45.567 | 64.0 | 6015.8 | 10.3 | 1648.6 | 122.8 | 6838.7 | 522 | 20 |
| counted | W3 kD = 500, N = 1 M | 1 GiB | 4 | 320 | 80 | 21.759 | 57.8 | 3510.5 | 24.8 | 1975.0 | 184.4 | 4588.3 | 234 | 48 |
| counted | W3 kD = 500, N = 1 M | 1 GiB | 4 | 640 | 160 | 42.726 | 52.9 | 6271.6 | 9.8 | 1565.8 | 262.5 | 11051.8 | 522 | 19 |

("top MiB node" counts each rank's all-gather buffer, within the cap, and the slots it writes into its own store; the
counted launches oversubscribe (`--oversubscribe --map-by ppr:<k>:node --bind-to none`, PSM2 shared contexts).)

- **At fixed N the node's memory falls with the nodes**, 13–23 % from one node to four: the stores per node shrink with
  the points per node (−35 % at kD = 500, −40 % at kD = 1000), the top's buffers stay at the cap, and the exchange's
  buffers per node fall less (−21 to −29 %; they grow per rank).
- **The exchange's buffers are the cost of the cap at kD = 1000**: 5.7–8.1 GiB per node under 1 GiB, 2.0–2.4 GiB under
  4 GiB, 1.1 GiB uncapped; the top's move the other way (1.9 → 6.3–6.5 → 10.2–10.8 GiB). The node's peak is lowest
  under 4 GiB at kD = 1000 (35.3–38.8 GB) and under 1 GiB on W3 (11.2–12.3 GB, 1.5–1.6 GB below 4 GiB).
- **More ranks per node, the same work** (counted, 4 nodes): from 40 to 160 ranks per node the node's Pss grows 3.8–3.9×
  (11.2–11.8 → 42.7–45.6 GB): the stores per node grow 3.0–3.2× (each rank holds its own boxes' ancestors and V-list
  neighbours, so more ranks hold more boxes twice; inferred, not measured by box kind), the exchange's buffers 6.2–9.0× (more ranks, each receiving its own copies), the top stays
  within its cap (R shrinks to 19–20 boxes at 522 readers). The exchange's buffers, not the top, bound the memory at many
  ranks per node: a byte cap does not cover them (CH8.1b's question 1).

## 5. The work-weighted cut (timed across nodes; NEON on one node)

CHA.7e2's reading, fixed in the plan before the runs: on where, on every class run, every workload and every node count,
the busiest rank's measured compute net of the barriers (the median of the setting's two launches) is at least 2 % lower
with the cut and its evaluation no slower beyond the two settings' launch spread. A B B A, 40 × 1 (NEON 72 × 1); the
`Global` rows and per-call terms' spread over the ranks against the busiest rank's modelled compute (CH8.1c's reading):

| case | nodes | P2P | busiest net s off | on | gain | evaluate s off | on | on / off | spread | cut | net max/mean off | on | Global + per-call spread / busiest modelled | reading |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- |
| W1 kD = 500 | 2 | avx512 | 1.2798 | 1.2369 | 3.4 % | 1.488 | 1.445 | 0.9711 | 1.7 % | recut | 1.226 | 1.176 | 29.4 % | pass |
| W1 kD = 500 | 2 | avx2 | 1.5752 | 1.5234 | 3.3 % | 1.849 | 1.736 | 0.9389 | 1.9 % | recut | 1.189 | 1.143 | 23.3 % | pass |
| W1 kD = 500 | 4 | avx512 | 0.8052 | 0.8443 | −4.9 % | 1.034 | 0.979 | 0.9473 | 0.6 % | recut | 1.396 | 1.453 | 41.7 % | fail |
| W1 kD = 500 | 4 | avx2 | 0.9645 | 0.9663 | −0.2 % | 1.216 | 1.148 | 0.9445 | 0.5 % | recut | 1.348 | 1.337 | 36.0 % | fail |
| W3 kD = 500, N = 1 M | 2 | avx512 | 2.2987 | 2.1826 | 5.1 % | 2.583 | 2.423 | 0.9381 | 0.5 % | recut | 1.147 | 1.081 | 20.2 % | pass |
| W3 kD = 500, N = 1 M | 2 | avx2 | 2.7036 | 2.6269 | 2.8 % | 3.005 | 2.978 | 0.9910 | 4.1 % | recut | 1.142 | 1.100 | 17.2 % | pass |
| W3 kD = 500, N = 1 M | 4 | avx512 | 1.3582 | 1.4060 | −3.5 % | 1.653 | 1.578 | 0.9540 | 0.4 % | recut | 1.271 | 1.313 | 27.5 % | fail |
| W3 kD = 500, N = 1 M | 4 | avx2 | 1.5366 | 1.5971 | −3.9 % | 1.875 | 1.772 | 0.9451 | 0.5 % | recut | 1.226 | 1.273 | 24.2 % | fail |
| W3 kD = 500, N = 1 M | 1 (locust) | neon | 7.0758 | 7.0719 | 0.1 % | 7.301 | 7.538 | 1.0325 | 11.1 % | on | 1.382 | 1.382 | 5.6 % | fail |

- **By the reading: off**, the library's default unchanged. NEON's cut keeps the cut by points (the modelled gain below
  2 %) while the measured compute's max over mean is 1.38: on W3 at 72 × 1 the model does not see the imbalance (per
  rank 3.0–7.2 s measured over the four launches, 4.5–4.8 s modelled), so the cut has nothing to act on. W1 on NEON (CHA.7e2): 1.8 %.
- **At four nodes the cut makes the evaluation 4.6–5.5 % faster on both classes and workloads** (spreads 0.4–0.6 %)
  while the busiest rank's level calls run 0.2–4.9 % longer: the evaluation's gain is in its rest (the exchanges and
  waits), which the reading does not measure. The default stays off (signed off 2026-12-13: "Keep off (Recommended)").
- **CH8.1c's reading**: the `Global` rows and the per-call terms vary over the ranks by 17–42 % of the busiest rank's
  modelled compute on Kathleen (5.6 % on NEON), against the plan's 2 %: the reason "they stay with the rank" is measured
  and does not hold as harmless. The per-call term is 0 on every rank at these settings (no level runs Batched with a
  per-call constant), so the whole spread is the `Global` rows (§2). By the reading, a follow-up task: CH8.6, before H8.G.
- The replans after the cut: `VAfterPlan` is a measurement setting and Yukawa's `YukawaVPrice::Chosen` an opt-in; neither
  runs under the defaults, so the cut's weights (of the plan the defaults run) are not reweighed after them.

## 6. The byte cap (timed across nodes)

The plan's reading: 1 GiB per node is kept unless `off` or `node:4096` gives an evaluation lower than the default's by
more than max(2 %, the larger launch spread) on a case at 2 or 4 nodes; then the smallest of the two that does is
proposed, provided its node peak Pss stays at most 96 GB. A B C C B A, 40 × 1; memory from §4's sampled launches:

| case | nodes | setting | evaluate s | spread | faster than 1 GiB by | Pss peak GB | top MiB node | exchange buffers MiB node | exchange MiB received (all ranks) | threshold | reading |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| W1 kD = 1000 | 2 | 1 GiB | 8.163 | 0.8 % | – | 39.693 | 1980.2 | 6274.8 | 4173.0 | 66 | – |
| W1 kD = 1000 | 2 | 4 GiB | 7.868 | 0.3 % | 3.6 % | 38.822 | 6480.8 | 2421.1 | 1601.0 | 15 | raise |
| W1 kD = 1000 | 2 | off | 7.877 | 0.6 % | 3.5 % | 41.858 | 11023.0 | 1168.7 | 778.5 | 5 | raise |
| W1 kD = 1000 | 4 | 1 GiB | 5.726 | 0.6 % | – | 36.105 | 1992.8 | 5882.1 | 7650.9 | 131 | – |
| W1 kD = 1000 | 4 | 4 GiB | 5.668 | 0.5 % | 1.0 % | 35.347 | 6621.9 | 2033.3 | 2674.2 | 28 | keep |
| W1 kD = 1000 | 4 | off | 5.697 | 0.7 % | 0.5 % | 37.947 | 10395.0 | 1100.6 | 1403.9 | 10 | keep |
| W3 kD = 500, N = 1 M | 2 | 1 GiB | 2.577 | 0.1 % | – | 12.333 | 1801.3 | 2043.1 | 1354.7 | 28 | – |
| W3 kD = 500, N = 1 M | 2 | 4 GiB | 2.769 | 12.3 % | −7.5 % | 13.870 | 5307.2 | 490.3 | 326.7 | 9 | keep |
| W3 kD = 500, N = 1 M | 2 | off | 2.618 | 0.0 % | −1.6 % | 15.145 | 6972.9 | 135.7 | 90.0 | 5 | keep |
| W3 kD = 500, N = 1 M | 4 | 1 GiB | 1.655 | 0.1 % | – | 11.242 | 1831.9 | 1792.0 | 2325.0 | 49 | – |
| W3 kD = 500, N = 1 M | 4 | 4 GiB | 1.671 | 0.5 % | −1.0 % | 12.871 | 5154.1 | 450.6 | 584.9 | 16 | keep |
| W3 kD = 500, N = 1 M | 4 | off | 1.674 | 0.4 % | −1.2 % | 13.437 | 5926.5 | 287.9 | 371.1 | 10 | keep |

- **By the reading: raise to 4 GiB per node** (the smaller of the two settings that pass on W1 kD = 1000 at 2 nodes; its
  node Pss 38.8 GB, within 96). It is one case of four; the other three are within ±1.6 % or slower (W3 at 2 nodes
  −7.5 % with a 12.3 % spread from one slow launch).
- **A caution on that case**: the same job's strong part, 4–10 minutes earlier on the same nodes, ran 1 GiB on it at 7.885 s
  (two launches, 0.1 % apart), the speed of 4 GiB here. The cap part's two 1 GiB launches (first and last of six) both
  ran 8.1–8.2 s: the reading's spread, within a part, does not see the drift between parts. The raise was adopted
  (signed off 2026-12-13: "Adopt 4 GiB (Recommended)") with this caution in the record.
- Memory under 4 GiB: the node's peak Pss −0.8 GB at kD = 1000 (the exchange's buffers −3.8 GiB, the top's
  +4.4 to +4.5 GiB, summed over the node), +1.5–1.6 GB on W3.

## 7. Routing (timed across nodes)

W1 at kD = 1000, 4 nodes, 160 × 1, one launch each (traffic and time, no decision; the tree the library's, fan-out 8):

| case | ranks | routing | evaluate s | exchange MiB received (all ranks) | messages received | values moved MiB rank max | checksum |
| --- | ---: | --- | ---: | ---: | ---: | ---: | --- |
| W1 kD = 1000 | 160 | tree8 | 5.708 | 7650.9 | 10448 | 344.7 | 674f1ef4da0032c2 |
| W1 kD = 1000 | 160 | direct | 5.739 | 7650.9 | 17292 | 273.4 | 674f1ef4da0032c2 |

The same values arrive either way; the tree receives 40 % fewer messages (10,448 against 17,292) at the cost of the forwarding
copies (the largest rank moves 345 MiB against 273), and the two time the same. "Values moved" under `direct` counts the
values sent plus twice the received, not rlst's own buffers.

## 8. Bits

Every launch's checksum by case and class (P2P kernel; AVX-512 is Kathleen's default class, AVX2 named with `--p2p avx2`,
NEON locust's):

| case | P2P | launches | checksums | CH8.1d's | bits |
| --- | --- | ---: | --- | --- | --- |
| W1 kD = 250 | avx512 | 2 | a32f9fa1244bde52 | – | same |
| W1 kD = 354 | avx512 | 2 | 813dc0d409ac5e5d | – | same |
| W1 kD = 500 | avx512 | 25 | 43c84381e23db8ea | 43c84381e23db8ea | same |
| W1 kD = 500 | avx2 | 8 | 202baabdcc3f0ab2 | – | same |
| W1 kD = 1000 | avx512 | 33 | 674f1ef4da0032c2 | 674f1ef4da0032c2 | same |
| W3 kD = 500, N = 0.5 M | avx512 | 2 | 6620e6ea4ab09691 | – | same |
| W3 kD = 500, N = 1 M | avx512 | 41 | 90a8b29d243bb93b | 90a8b29d243bb93b | same |
| W3 kD = 500, N = 1 M | avx2 | 8 | 952f2e5fa027e2f4 | – | same |
| W3 kD = 500, N = 1 M | neon | 4 | 2e81e8fcf2f88335 | – | same |
| W3 kD = 500, N = 2 M | avx512 | 2 | 4bb7d96a0321a419 | – | same |

Each case's checksum is the same at 40, 80, 160, 320 and 640 ranks, at 40 × 1 and 4 × 10 per node, with the cut off and on,
under the three caps and both routings; AVX2's W1 checksum is CHA.7e2's (`202baabdcc3f0ab2`). The one-rank FMM's bits on
P ranks are the MPI tests' (CH8.1b, CH8.1d), which the checksums here extend to 640 ranks.

## 9. The earlier gates' cases under the changed defaults

Since the last gates three defaults changed on runs with more than one rank: `NodeTables::Auto` (CH8.0d, per node above one
rank per node), `TopBytes::PerNode(1 GiB)` (CH8.1b) and the local windows (CH8.1d, no setting). Rerun as they ran, at
4 × 10 on one Kathleen node (job 691362, node-c11a-098, 2026-12-13 15:47–16:21 UTC), FMM3D's side with them; our rows
against the archived outputs (`fmm-archive/kathleen/ch2-5/`, `fmm-archive/kathleen/runs/h5-gate2/avx512/`):

| gate | script and stage | cases | our rows (ε × case) | errors and checksum as at the gate |
| --- | --- | --- | ---: | --- |
| H2 (CH2.5's Yukawa, jobs 687283, 687284, 687286) | `ch2-5-runs.sh gate-w1`, `gate-w3`, `controls` | W1, W3 at 10⁶ points, κD = 0.1–1000; W1 complex charges at κD = 10, 100 | 54 | 54 of 54 identical (φ, ∇φ, checksum) |
| H5, second run on AVX-512 (job 689590) | `h5-gate2-runs.sh fmm3d-x86` | W2 500 + 0.1i, W1 500 + 7i, W1 30 + 1000i, six ε | 18 | 18 of 18 identical |

Every one of our 72 rows prints the gate's errors and checksum, so the gates' readings stand under the new defaults. Our
node memory on W2 is 4.67 GB against 4.71 at the gate. FMM3D's `default` failed on W2 at 10⁻³ (out of memory at
192.8 GB: Slurm's oom_kill line in the job) as it did at the gate; its other calls ran. Not rerun, with the reason: the H4
gate's `helmholtz_boxes` runs (jobs 672173, 672715) and the H6 gate's (`h6-gate-runs.sh`) ran one rank × 40 threads, and
the H5 gate's NEON part (`fmm3d-neon`, locust) one rank × 72, where none of the three defaults acts; the H3 gate's CH3.6
runs (Kathleen jobs 617649–617651, 4 × 10) ran the harness's own settings (`NodeTables::PerRank`, no byte cap), where only
the local windows act, which change memory, never a bit (CH8.1d's checks at 1–160 ranks).

## 10. Jobs, node-hours and checks

| job | nodes | QoS | what | seconds | node-hours |
| --- | ---: | --- | --- | ---: | ---: |
| 691357 | 1 | singlenode | the release build | 76 | 0.02 |
| 691360 | 1 | singlenode | strong, weak, memory (19 launches) | 446 | 0.12 |
| 691358 | 2 | small | strong, weak, cut, cap, memory (49) | 776 | 0.43 |
| 691359 | 4 | small | every part (55) | 853 | 0.95 |
| 691362 | 1 | singlenode | the gate cases (four steps) | 2029 | 0.56 |
| 691361 | 1 | singlenode | `check.sbatch root strict` (at 1cafb5ca) | 14402 | 4.00 |
| 691477 | 1 | singlenode | `mpi.sbatch 1 2 4 8` (at 7be201f2, the 4 GiB cap) | 2510 | 0.70 |

The campaign and the gate cases took 2.1 node-hours of the plan's 12 (the runs are short at these sizes).

The checks (node-c11a-066 for 691361): `check.sbatch root strict` passed fmt, Clippy (default members, examples,
workspace with every target), the docs and the root `cargo test` (opt-level 0, 9,163 s, every executable, the five
Helmholtz FMM ones at one rank included); its `cargo test --workspace` passed every executable it reached, up to
`helmholtz_yukawa`, when the job's four hours ran out (as at CH8.1b, job 690855; corrected at the HR, H0 and H8 gate, review 2026-12-14, G5). The workspace adds only
tetraleaf-kernels without a backend to the root's members, which CI's run-tests-kernels ran on this head.
`mpi.sbatch 1 2 4 8` 691477 (node-c11a-012), on the head with the 4 GiB cap and `origin/main` merged: the MPI list at
opt-level 1, every executable at 1, 2, 4 and 8 ranks passed (the Helmholtz five 16–250 s each). locust: four launches, 11 minutes.
