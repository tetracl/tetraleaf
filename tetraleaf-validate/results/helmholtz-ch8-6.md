# Helmholtz CH8.6: the `Global` boxes' work at many ranks

Record `docs/helmholtz/tasks/CH8.6.md` (CH8.6b's plan and the reading, signed off at CH8.6's plan on 2026-12-13: "As in
the plan (Recommended)"); CH8.6a's report `helmholtz-ch8-6a.md` (the rule in `tetraleaf-plan`, D9). Runs by
`tools/helmholtz/tasks/ch8-6-campaign.sh` (on `ch8-6-runs.sh`), tables by `tools/helmholtz/tasks/ch8-6-tables.py`; raw outputs in
`~/projects/fmm-archive/kathleen/ch8-6b/` (outside the repository). Reproduce (`<B>`
`target/release/examples/helmholtz_accuracy`, `<R>` an out-root):

```sh
tools/helmholtz/tasks/ch8-6-campaign.sh <B> <R> 1     # singlenode
tools/helmholtz/tasks/ch8-6-campaign.sh <B> <R> 2     # small, 2 nodes
tools/helmholtz/tasks/ch8-6-campaign.sh <B> <R> 4     # small, 4 nodes
tools/helmholtz/tasks/ch8-6-tables.py <R>
```

**Machine.** Kathleen: Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores and 192 GB per node, Open MPI 4.1.6 over Omni-Path
(PSM2, `PSM2_TID=0`, `PSM2_ERRCHK_TIMEOUT=10:40:2`), BLAS threads 1, bound one rank per core (`--map-by
ppr:20:socket:PE=1 --bind-to core`; 4 × 10 by `ppr:2:socket:PE=10`); every job submitted with
`--exclude=node-c11b-004,node-c11b-013,node-c11a-011` (the slow nodes and the busy HFI contexts). Jobs 692073 (1 node,
node-c11a-072, 359 s), 692072 (2 nodes, node-c11b-[009,014], 222 s), 692071 (4 nodes, node-c11b-[009,014,035-036], 366
s), all 2026-12-14 08:35–08:54 UTC; the binary built by job 692070 at b548e56f (the library as merged: every later commit
changes tests, docs and scripts only). **Timed across nodes**, 56 launches, every one exit 0.

**Settings.** Every launch ε = 10⁻⁶ under the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx
cost --diagonal-build interpolated --pruning default --node-tables auto --top-bytes default`, the byte cap 4 GiB per node
since CH8.2), the cut off, `--work --levels --top --evaluations 3`; the setting `--global-assignment shared|assigned`,
`--p2p avx2` for the AVX2 class. One setting per launch, per case A B B A (`shared`, `assigned`, `assigned`, `shared`). A
launch's time is the slowest rank's last evaluation of three; a setting's time the median of its two launches, its
spread the larger over the smaller. Cases: W1 at kD = 500 and 1000 (N = 1.99 and 7.96 M), W3 at kD = 500 with 10⁶ points.
CH8.2's `base` ran the byte cap of its time (1 GiB per node), so the comparison of record is `shared` here (its
`cap4096`, the same bits).

## Summary

- **The reading** (§1, fixed before the runs): `Assigned` becomes the Helmholtz default. At 4 × 40 it is faster than
  `Shared` beyond max(2 %, the larger spread) on every case and class: **−13.5 % (W1 kD 1000), −19.8 % (W1 kD 500), −9.4 %
  (W3)** on AVX-512, −10.7 % and −9.3 % on AVX2; at 1 and 2 nodes it is faster too (−2.2 to −12.5 %). The default is
  `GlobalAssignment::Assigned` in this PR.
- **The `Global` rows** (§4): the busiest rank's modelled `Global` seconds at 4 nodes fall **0.514 → 0.306 s** (W1 kD
  500), **3.084 → 2.260 s** (W1 kD 1000), **0.566 → 0.411 s** (W3); their mean over the ranks falls by 46–49 % on W1 and 38 % on W3 (0.266 → 0.135 s,
  1.610 → 0.866 s, 0.384 → 0.238 s) (corrected at the HR, H0 and H8 gate, review 2026-12-14, B37). 291–407 shared ancestors are left to another rank at 160 ranks and 285–367 locals
  copied per evaluation.
- **Strong efficiency 1 → 4** (§2): **0.564 → 0.668** (W1 kD 500), **0.579 → 0.631** (W1 kD 1000), **0.683 → 0.737** (W3);
  CH8.2 measured 0.587, 0.557 and 0.681 for the first setting (at 1 GiB).
- **Bits** (§5): every case's checksum is the same over both settings, node counts and splits, AVX-512's CH8.1d's and
  CH8.2's, AVX2's CH8.2's.
- **What remains** (§3, §4): the `Global` rows are still 36–57 % of the busiest rank's modelled compute at 4 nodes; the
  busiest rank's net compute over the mean grows (1.40 → 1.66 on W1 kD 500, 1.49 → 1.84 at kD 1000): level 2's 64 boxes,
  each 0.1 s or more of M2L in the diagonal form, cannot be split between 160 ranks, so the rank given the heaviest box
  and its own blocks sets the pace. The build pays 0.04–0.29 s for the rule's plan (the plan built twice and an
  all-gather; `replan s`), 1–7 % of the build.

## 1. The reading

The plan's reading (CH8.6.md, "Machine runs", question 3 signed off at the plan): `Assigned` becomes the Helmholtz
default if at 4 × 40 its evaluation is lower than `Shared`'s by more than max(2 %, the larger launch spread) on every case
and class run, and at 1 and 2 nodes no slower beyond that margin. 4 × 10 is reported, not read (the plan names 4 × 40 and
1 and 2 nodes; recorded as a deviation of the script before the results, CH8.6.md). Every launch the reading needs is
present (`missing launches: none`).

| case | nodes | split per node | P2P | Shared s | Assigned s | change | margin | verdict | condition |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| W1 kD = 500 | 1 | 40 × 1 | avx512 | 2.450 | 2.325 | −5.1 % | 2.0 % | pass | no slower |
| W1 kD = 500 | 2 | 40 × 1 | avx512 | 1.502 | 1.316 | −12.4 % | 2.0 % | pass | no slower |
| W1 kD = 500 | 4 | 40 × 1 | avx512 | 1.085 | 0.870 | −19.8 % | 10.7 % | pass | faster |
| W1 kD = 500 | 4 | 40 × 1 | avx2 | 1.223 | 1.092 | −10.7 % | 6.0 % | pass | faster |
| W1 kD = 500 | 4 | 4 × 10 | avx512 | 0.927 | 0.946 | +2.0 % | 2.0 % | – | reported |
| W1 kD = 1000 | 1 | 40 × 1 | avx512 | 12.932 | 12.203 | −5.6 % | 2.0 % | pass | no slower |
| W1 kD = 1000 | 2 | 40 × 1 | avx512 | 7.985 | 6.988 | −12.5 % | 3.0 % | pass | no slower |
| W1 kD = 1000 | 4 | 40 × 1 | avx512 | 5.585 | 4.832 | −13.5 % | 2.0 % | pass | faster |
| W1 kD = 1000 | 4 | 4 × 10 | avx512 | 5.111 | 5.062 | −0.9 % | 3.9 % | – | reported |
| W3 kD = 500, N = 1 M | 1 | 40 × 1 | avx512 | 4.544 | 4.443 | −2.2 % | 2.0 % | pass | no slower |
| W3 kD = 500, N = 1 M | 2 | 40 × 1 | avx512 | 2.601 | 2.470 | −5.1 % | 2.0 % | pass | no slower |
| W3 kD = 500, N = 1 M | 4 | 40 × 1 | avx512 | 1.663 | 1.507 | −9.4 % | 2.0 % | pass | faster |
| W3 kD = 500, N = 1 M | 4 | 40 × 1 | avx2 | 1.893 | 1.716 | −9.3 % | 2.4 % | pass | faster |
| W3 kD = 500, N = 1 M | 4 | 4 × 10 | avx512 | 1.606 | 1.599 | −0.4 % | 2.0 % | – | reported |

- W1 kD = 500 at 4 × 40's margin is one `Shared` launch 10.7 % slower than the other; both `Assigned` launches (0.866,
  0.874 s) are below both `Shared` ones (1.034, 1.144 s).
- At 4 × 10 (16 ranks) the setting changes little: few ranks share each ancestor (7 boxes left on W1, none on W3; §4),
  and 10 threads already share a rank's rows. W1 kD = 500 at +2.0 % is within its margin.

## 2. Strong scaling (40 × 1)

| case | setting | 1 node s | 2 nodes s | 4 nodes s | eff. 1→2 | eff. 1→4 | CH8.2 eff. 1→2, 1→4 (1 GiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| W1 kD = 500 | Shared | 2.450 | 1.502 | 1.085 | 0.815 | 0.564 | 0.767, 0.587 |
| W1 kD = 500 | Assigned | 2.325 | 1.316 | 0.870 | 0.884 | 0.668 | |
| W1 kD = 1000 | Shared | 12.932 | 7.985 | 5.585 | 0.810 | 0.579 | 0.806, 0.557 |
| W1 kD = 1000 | Assigned | 12.203 | 6.988 | 4.832 | 0.873 | 0.631 | |
| W3 kD = 500, N = 1 M | Shared | 4.544 | 2.601 | 1.663 | 0.873 | 0.683 | 0.867, 0.681 |
| W3 kD = 500, N = 1 M | Assigned | 4.443 | 2.470 | 1.507 | 0.899 | 0.737 | |

`Shared` reproduces CH8.2's efficiencies within its spreads (W1 kD = 500 at 2 nodes had an 11.8 % spread there); the
gain of `Assigned` grows with the ranks, as the duplicated rows do.

## 3. The evaluation by stage

Medians of each setting's two launches; "busiest net compute" the slowest rank's level calls net of the diagonal form's
barriers, "rest" the evaluation less it (the exchanges, the local copies, the waits), "Global modelled s max" the busiest
rank's modelled rows of the boxes no block holds, "replan s" the build's part that holds the rule's plan.

| case | nodes | split | setting | evaluate s | busiest net compute s | net max / mean | rest s | Global modelled s max | modelled max s | build s | replan s |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 kD = 500 | 1 | 40 × 1 | Shared | 2.450 | 2.280 | 1.172 | 0.169 | 0.749 | 2.312 | 0.982 | 0.000 |
| W1 kD = 500 | 1 | 40 × 1 | Assigned | 2.325 | 2.137 | 1.160 | 0.189 | 0.540 | 2.132 | 1.018 | 0.062 |
| W1 kD = 500 | 2 | 40 × 1 | Shared | 1.502 | 1.287 | 1.235 | 0.215 | 0.568 | 1.320 | 0.894 | 0.000 |
| W1 kD = 500 | 2 | 40 × 1 | Assigned | 1.316 | 1.133 | 1.241 | 0.183 | 0.348 | 1.118 | 0.923 | 0.043 |
| W1 kD = 500 | 4 | 40 × 1 | Shared | 1.085 | 0.809 | 1.396 | 0.276 | 0.514 | 0.906 | 0.900 | 0.000 |
| W1 kD = 500 | 4 | 40 × 1 | Assigned | 0.870 | 0.706 | 1.662 | 0.164 | 0.306 | 0.691 | 0.899 | 0.052 |
| W1 kD = 500 | 4 | 4 × 10 | Shared | 0.927 | 0.824 | 1.157 | 0.103 | 0.666 | 4.870 | 0.978 | 0.000 |
| W1 kD = 500 | 4 | 4 × 10 | Assigned | 0.946 | 0.827 | 1.169 | 0.118 | 0.553 | 4.758 | 1.079 | 0.133 |
| W1 kD = 1000 | 1 | 40 × 1 | Shared | 12.932 | 12.115 | 1.211 | 0.817 | 4.906 | 12.334 | 3.995 | 0.000 |
| W1 kD = 1000 | 1 | 40 × 1 | Assigned | 12.203 | 11.355 | 1.202 | 0.848 | 3.832 | 11.429 | 4.232 | 0.286 |
| W1 kD = 1000 | 2 | 40 × 1 | Shared | 7.985 | 7.026 | 1.305 | 0.959 | 3.523 | 6.892 | 3.624 | 0.000 |
| W1 kD = 1000 | 2 | 40 × 1 | Assigned | 6.988 | 6.289 | 1.341 | 0.699 | 2.631 | 6.096 | 3.779 | 0.181 |
| W1 kD = 1000 | 4 | 40 × 1 | Shared | 5.585 | 4.505 | 1.486 | 1.081 | 3.084 | 4.806 | 3.439 | 0.000 |
| W1 kD = 1000 | 4 | 40 × 1 | Assigned | 4.832 | 3.990 | 1.840 | 0.842 | 2.260 | 3.981 | 3.574 | 0.191 |
| W1 kD = 1000 | 4 | 4 × 10 | Shared | 5.111 | 4.480 | 1.186 | 0.630 | 4.210 | 25.423 | 4.029 | 0.000 |
| W1 kD = 1000 | 4 | 4 × 10 | Assigned | 5.062 | 4.473 | 1.184 | 0.589 | 3.632 | 24.846 | 4.493 | 0.564 |
| W3 kD = 500, N = 1 M | 1 | 40 × 1 | Shared | 4.544 | 4.295 | 1.135 | 0.249 | 0.510 | 3.997 | 1.032 | 0.000 |
| W3 kD = 500, N = 1 M | 1 | 40 × 1 | Assigned | 4.443 | 4.255 | 1.150 | 0.188 | 0.427 | 3.997 | 1.139 | 0.135 |
| W3 kD = 500, N = 1 M | 2 | 40 × 1 | Shared | 2.601 | 2.318 | 1.157 | 0.284 | 0.824 | 2.200 | 0.926 | 0.000 |
| W3 kD = 500, N = 1 M | 2 | 40 × 1 | Assigned | 2.470 | 2.164 | 1.169 | 0.306 | 0.610 | 2.008 | 1.022 | 0.083 |
| W3 kD = 500, N = 1 M | 4 | 40 × 1 | Shared | 1.663 | 1.367 | 1.275 | 0.297 | 0.566 | 1.255 | 0.995 | 0.000 |
| W3 kD = 500, N = 1 M | 4 | 40 × 1 | Assigned | 1.507 | 1.175 | 1.311 | 0.332 | 0.411 | 1.108 | 0.930 | 0.076 |
| W3 kD = 500, N = 1 M | 4 | 4 × 10 | Shared | 1.606 | 1.395 | 1.162 | 0.210 | 0.794 | 8.969 | 1.032 | 0.000 |
| W3 kD = 500, N = 1 M | 4 | 4 × 10 | Assigned | 1.599 | 1.380 | 1.153 | 0.220 | 0.794 | 8.969 | 1.143 | 0.154 |

(At 4 × 10 the modelled seconds are thread-seconds of ten threads, as in CH8.2.)

- The gain is in the compute: the busiest rank's net compute falls 0.04–0.75 s, more than the evaluation's rest changes;
  the copies add no visible wait (the rest falls on W1 at 2 and 4 nodes, rises by ≤ 0.035 s on W3 and by up to 0.031 s on
  W1 at one node) (corrected at the HR, H0 and H8 gate, review 2026-12-14, B37).
- The busiest rank's measured compute over the mean grows under `Assigned` at 4 nodes: the duplicated rows that every
  sharer ran were also a common floor; what is left is the granularity of level 2 (one heavy box per rank at most).

**The cost model under the rule** (CHA.7d3's constants, the plan's "Calibrations under the old default"): the modelled
over the measured compute summed over the ranks is 0.92–1.07 under `Assigned` and 0.93–1.01 under `Shared`; the largest
per-rank deviation at 40 × 1 is 0.04–0.16 at 1 and 2 nodes under both, and at 4 nodes 0.21–0.31 under `Assigned` against
0.18–0.29 under `Shared` (AVX2: 0.18–0.20 against 0.13–0.18). The constants still price the rows; the assignment balances
by them, so a rank's deviation is the balance it misses (question 1 of the PR, signed off 2026-12-14: "Keep constants
(Recommended)").

## 4. The `Global` rows

From each setting's first launch's "Work model per rank": the ranks' modelled compute, the modelled seconds of the rows
no block holds (the shared ancestors' L2L, M2L and P2L), and the boxes left and locals copied per evaluation, summed over
the ranks.

| case | part | nodes | ranks | setting | modelled mean s | modelled max s | Global mean s | Global min s | Global max s | Global / busiest | boxes left | locals copied |
| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 kD = 500 | strong | 1 | 40 | Shared | 1.923 | 2.312 | 0.483 | 0.412 | 0.749 | 32.4 % | 0 | 0 |
| W1 kD = 500 | strong | 1 | 40 | Assigned | 1.802 | 2.132 | 0.362 | 0.278 | 0.540 | 24.1 % | 72 | 65 |
| W1 kD = 500 | strong | 2 | 80 | Shared | 1.023 | 1.320 | 0.343 | 0.204 | 0.568 | 43.0 % | 0 | 0 |
| W1 kD = 500 | strong | 2 | 80 | Assigned | 0.901 | 1.118 | 0.221 | 0.071 | 0.348 | 30.8 % | 145 | 132 |
| W1 kD = 500 | strong | 4 | 160 | Shared | 0.581 | 0.906 | 0.266 | 0.186 | 0.514 | 56.8 % | 0 | 0 |
| W1 kD = 500 | strong | 4 | 160 | Assigned | 0.450 | 0.691 | 0.135 | 0.053 | 0.306 | 44.3 % | 407 | 367 |
| W1 kD = 500 | avx2 | 4 | 160 | Shared | 0.719 | 1.086 | 0.266 | 0.186 | 0.514 | 47.4 % | 0 | 0 |
| W1 kD = 500 | avx2 | 4 | 160 | Assigned | 0.588 | 0.872 | 0.135 | 0.053 | 0.306 | 35.1 % | 407 | 367 |
| W1 kD = 500 | split | 4 | 16 | Shared | 4.552 | 4.870 | 0.526 | 0.404 | 0.666 | 13.7 % | 0 | 0 |
| W1 kD = 500 | split | 4 | 16 | Assigned | 4.504 | 4.758 | 0.478 | 0.404 | 0.553 | 11.6 % | 7 | 0 |
| W1 kD = 1000 | strong | 1 | 40 | Shared | 10.008 | 12.334 | 3.134 | 2.624 | 4.906 | 39.8 % | 0 | 0 |
| W1 kD = 1000 | strong | 1 | 40 | Assigned | 9.315 | 11.429 | 2.440 | 1.832 | 3.832 | 31.6 % | 72 | 65 |
| W1 kD = 1000 | strong | 2 | 80 | Shared | 5.349 | 6.892 | 2.207 | 1.323 | 3.523 | 51.1 % | 0 | 0 |
| W1 kD = 1000 | strong | 2 | 80 | Assigned | 4.657 | 6.096 | 1.516 | 0.553 | 2.631 | 43.0 % | 145 | 132 |
| W1 kD = 1000 | strong | 4 | 160 | Shared | 3.072 | 4.806 | 1.610 | 1.088 | 3.084 | 64.2 % | 0 | 0 |
| W1 kD = 1000 | strong | 4 | 160 | Assigned | 2.329 | 3.981 | 0.866 | 0.354 | 2.260 | 56.8 % | 406 | 366 |
| W1 kD = 1000 | split | 4 | 16 | Shared | 23.532 | 25.423 | 3.195 | 2.268 | 4.210 | 16.6 % | 0 | 0 |
| W1 kD = 1000 | split | 4 | 16 | Assigned | 23.287 | 24.846 | 2.950 | 2.268 | 3.632 | 14.6 % | 7 | 0 |
| W3 kD = 500, N = 1 M | strong | 1 | 40 | Shared | 3.485 | 3.997 | 0.393 | 0.273 | 0.510 | 9.5 % | 0 | 0 |
| W3 kD = 500, N = 1 M | strong | 1 | 40 | Assigned | 3.392 | 3.997 | 0.300 | 0.161 | 0.427 | 9.5 % | 32 | 32 |
| W3 kD = 500, N = 1 M | strong | 2 | 80 | Shared | 1.837 | 2.200 | 0.617 | 0.379 | 0.824 | 37.5 % | 0 | 0 |
| W3 kD = 500, N = 1 M | strong | 2 | 80 | Assigned | 1.696 | 2.008 | 0.476 | 0.248 | 0.610 | 30.1 % | 140 | 137 |
| W3 kD = 500, N = 1 M | strong | 4 | 160 | Shared | 0.994 | 1.255 | 0.384 | 0.265 | 0.566 | 44.1 % | 0 | 0 |
| W3 kD = 500, N = 1 M | strong | 4 | 160 | Assigned | 0.848 | 1.108 | 0.238 | 0.101 | 0.411 | 36.6 % | 291 | 285 |
| W3 kD = 500, N = 1 M | avx2 | 4 | 160 | Shared | 1.168 | 1.452 | 0.384 | 0.265 | 0.566 | 38.1 % | 0 | 0 |
| W3 kD = 500, N = 1 M | avx2 | 4 | 160 | Assigned | 1.022 | 1.305 | 0.238 | 0.101 | 0.411 | 31.1 % | 291 | 285 |
| W3 kD = 500, N = 1 M | split | 4 | 16 | Shared | 8.480 | 8.969 | 0.750 | 0.706 | 0.794 | 8.3 % | 0 | 0 |
| W3 kD = 500, N = 1 M | split | 4 | 16 | Assigned | 8.480 | 8.969 | 0.750 | 0.706 | 0.794 | 8.3 % | 0 | 0 |

- The `Global` rows' sum over the ranks falls by the duplicates (the mean halves at 160 ranks); the largest rank's falls
  less, bounded below by the heaviest box of level 2 and the per-level balance by the model.
- The `Global` rows are the AVX2 class's the same (the counts do not depend on the class; the constants do, and the
  assignment is AVX2's own: the same boxes left).
- At 4 × 10 the 7 boxes left on W1 send no copy: no other sharer's L2L row reads them (not examined further; a box
  whose other sharers' children hold no target has no such row under the empty-box rule), and boxes with no rows count
  as "left" too (`GlobalLocalsReport`'s docs). The checksums are the same.

## 5. Bits

| case | P2P | launches | checksums | CH8.1d's (AVX-512) / CH8.2's (AVX2) | bits |
| --- | --- | ---: | --- | --- | --- |
| W1 kD = 500 | avx512 | 16 | 43c84381e23db8ea | 43c84381e23db8ea | same |
| W1 kD = 500 | avx2 | 4 | 202baabdcc3f0ab2 | 202baabdcc3f0ab2 | same |
| W1 kD = 1000 | avx512 | 16 | 674f1ef4da0032c2 | 674f1ef4da0032c2 | same |
| W3 kD = 500, N = 1 M | avx512 | 16 | 90a8b29d243bb93b | 90a8b29d243bb93b | same |
| W3 kD = 500, N = 1 M | avx2 | 4 | 952f2e5fa027e2f4 | 952f2e5fa027e2f4 | same |

Every output of both settings is the same at every node count and split; the tests prove it bit for bit against the
one-rank FMM at 1–8 ranks on real k, complex k and Yukawa, with the near rules, `VAfterPlan`'s and `YukawaVPrice::Chosen`'s
second plans, the work-weighted cut and the diagonal form's signatures per node (CH8.6.md, "CH8.6b: what was built").
