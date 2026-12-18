# Helmholtz CH8.9: the top's byte cap under the shared exchange buffers

Record `docs/helmholtz/tasks/CH8.9.md` (the plan; the reading signed off at the plan on 2026-12-15: "As proposed
(Recommended)"). Runs by `tools/helmholtz/tasks/ch8-9-campaign.sh` (on `ch8-9-runs.sh`), tables by
`tools/helmholtz/tasks/ch8-9-tables.py`; raw outputs in `~/projects/fmm-archive/kathleen/ch8-9/` (outside the repository).
Reproduce (`<B>` `target/release/examples/helmholtz_accuracy`, `<R>` an out-root):

```sh
tools/helmholtz/tasks/ch8-9-campaign.sh <B> <R> 4     # small, 4 nodes: timed, memory, counted
tools/helmholtz/tasks/ch8-9-campaign.sh <B> <R> 2     # small, 2 nodes: memory
tools/helmholtz/tasks/ch8-9-campaign.sh <B> <R> 1     # singlenode: memory
tools/helmholtz/tasks/ch8-9-tables.py <R>
```

**Machine.** Kathleen: Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores and 192 GB per node (188 GB visible), Open MPI 4.1.6
over Omni-Path (PSM2, `PSM2_TID=0`), BLAS threads 1, one rank per core (`--map-by ppr:20:socket:PE=1 --bind-to core`);
the counted launches 160 ranks per node oversubscribed (`--oversubscribe --map-by ppr:160:node --bind-to none`, PSM2
shared contexts), as CH8.2's and CH8.8's. Every job with `--exclude=node-c11b-004,node-c11b-013,node-c11a-011`: job 693059
(4 nodes, node-c11a-[121,124-125,129], 652 s), job 693060 (2 nodes, node-c11a-[001,004], 73 s), job 693061 (1 node,
node-c11b-048, 90 s), 2026-12-15 20:14–21:38 UTC, on the binary built by job 693058 at `9796d755` (`main`'s library at
`b23fc3d6`, CH8.8's merge; every later commit before the default's changes docs and records only). 28 launches, every
one exit 0. The campaign's smoke ran first in job 693058 (`SMOKE=1`, W1 kD = 100, 20 launches, untimed).

**Settings.** Every launch under the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
--diagonal-build interpolated --pruning default --node-tables auto --global-assignment default --multipole-buffers
default`, so `Assigned` and `Shared`), `--work --levels --top`, ε = 10⁻⁶; the setting `--top-bytes node:1024` or
`node:4096` (the cap named, so the rows keep their meaning across the default's change). Memory launches `--evaluations 1
--node-memory 20` (the node's peak `Pss`, the ranks' `Pss` summed by time; **sampled, never timed**), one per setting;
timed launches `--evaluations 3`, one setting per launch, per case in the order 4 1 1 4 1 4 (A B B A B A). A launch's time
is the slowest rank's last evaluation of three; a setting's time the median of its three launches, its spread the
largest over the smallest minus one. "Held" is what the multipole exchange's buffers hold (`RankMemory::held`, measured);
"top MiB node" counts each rank's all-gather buffer, within the cap, and the slots it writes into its own store (CH8.2
§4), so it can exceed the cap. Cases: W1 at kD = 1000 (N = 7.96 M) and W3 at kD = 500 with 10⁶ points at 1, 2, 4 nodes ×
40; W1 and W3 at kD = 500 at 4 nodes × 160 ranks (the record's worst case for a small cap: CH8.2 §4).

## Summary

- **The reading** (signed off at the plan): 1 GiB per node becomes the Helmholtz default if (a) every checksum is CH8.1d's,
  (b) the node's peak Pss under 1 GiB is lower than under 4 GiB in every memory case (40 and 160 ranks per node), and (c)
  on both timed cases 1 GiB's median is at most 4 GiB's × (1 + max(2 %, the larger spread)). **All three pass**: the
  default `TOP_NODE_BYTES` is **1 GiB per node** again (it was 1 GiB from CH8.1b, 4 GiB from CH8.2).
- **Memory** (§1): 1 GiB lowers the node's peak in all eight cases: W1 at kD = 1000 by 1.15–1.81 GB (−2.7 to −5.3 %) at
  1, 2, 4 nodes, W3 at kD = 500 by 1.39–2.70 GB (−10.2 to −20.8 %), at 160 ranks per node by 2.72 GB (W1 kD = 500,
  −6.4 %) and 2.79 GB (W3, −7.4 %). The top's buffers fall 1.5–5.9 GiB a node and the exchange's held buffers rise
  0–2.5 GiB: under `Shared` the exchange holds the largest level's values, not every level's, so the levels the top no
  longer replicates cost less than they save. CH8.8 §3's single pair reproduces (32.113 against 32.119 GB under 1 GiB,
  33.924 against 33.918 GB under 4 GiB).
- **Time** (§2): at 4 × 40, W1 kD = 1000 4.602 against 4.655 s and W3 kD = 500 1.413 against 1.429 s, both −1.1 %,
  within the 2 % margin (spreads ≤ 0.8 %): no cost, a gain within the margin.
- **Bits** (§3): every checksum CH8.1d's under both caps (28 launches).
- Against CH8.2's §4 and §6: its choice of 4 GiB rested on W1 at kD = 1000, where under `PerLevel` the smaller top's exchange
  held 5.7–8.1 GiB a node (counted); under `Shared` it holds 2.5–3.3 GiB, and the larger top's 5.8–6.4 GiB no longer
  pays for it.

## 1. Memory (`Shared`; one launch per setting, untimed)

| case | nodes | ranks per node | Pss peak GB 4 GiB | Pss peak GB 1 GiB | change GB | change | top MiB node 4 GiB | top MiB node 1 GiB | exchange held MiB node 4 GiB | exchange held MiB node 1 GiB | exchange held MiB rank 4 GiB | exchange held MiB rank 1 GiB | (b) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 kD = 1000 | 1 | 40 | 42.635 | 41.483 | -1.152 | -2.7 % | 5931.8 | 1958.8 | 1076.9 | 2539.4 | 32.5 | 103.7 | lower |
| W1 kD = 1000 | 2 | 40 | 37.463 | 36.088 | -1.375 | -3.7 % | 6570.3 | 565.7 | 881.6 | 3411.2 | 28.2 | 235.9 | lower |
| W1 kD = 1000 | 4 | 40 | 33.924 | 32.113 | -1.811 | -5.3 % | 6203.4 | 569.2 | 764.3 | 2515.8 | 31.5 | 251.1 | lower |
| W3 kD = 500, N = 1 M | 1 | 40 | 13.694 | 12.304 | -1.390 | -10.2 % | 3389.6 | 1831.8 | 1394.1 | 1394.1 | 46.1 | 46.1 | lower |
| W3 kD = 500, N = 1 M | 2 | 40 | 13.907 | 11.392 | -2.515 | -18.1 % | 5295.6 | 1684.8 | 487.9 | 1185.1 | 19.1 | 45.4 | lower |
| W3 kD = 500, N = 1 M | 4 | 40 | 12.930 | 10.235 | -2.695 | -20.8 % | 5154.1 | 1270.0 | 450.6 | 1012.6 | 16.5 | 46.3 | lower |
| W1 kD = 500 | 4 | 160 | 42.668 | 39.947 | -2.721 | -6.4 % | 6677.2 | 1061.4 | 729.8 | 1240.3 | 12.2 | 85.6 | lower |
| W3 kD = 500, N = 1 M | 4 | 160 | 37.635 | 34.841 | -2.794 | -7.4 % | 5023.2 | 1167.1 | 2887.1 | 3260.6 | 101.1 | 101.1 | lower |

(The "top" and "held" MiB per node are each the largest node's; per rank the largest rank's. On W3 at one node the
exchange holds the same under both caps: its largest exchanged level is the same.)

## 2. The time (three launches per setting)

| case | nodes | launches 4/1 GiB | 4 GiB s | 1 GiB s | 4 GiB median s | 1 GiB median s | change | margin | (c) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 kD = 1000 | 4 | 3/3 | 4.627 4.665 4.655 | 4.620 4.602 4.588 | 4.655 | 4.602 | -1.1 % | 2.0 % | pass |
| W3 kD = 500, N = 1 M | 4 | 3/3 | 1.429 1.429 1.429 | 1.412 1.413 1.416 | 1.429 | 1.413 | -1.1 % | 2.0 % | pass |

(CH8.7 §2 timed 1 against 4 GiB on W1 kD = 1000 under `PerLevel` at +0.3 % (4 × 40) and −0.3 % (2 × 40).)

## 3. Bits

| case | launches | checksums | CH8.1d's | (a) |
| --- | --- | --- | --- | --- |
| W1 kD = 1000 | 12 | 674f1ef4da0032c2 | 674f1ef4da0032c2 | same |
| W1 kD = 500 | 2 | 43c84381e23db8ea | 43c84381e23db8ea | same |
| W3 kD = 500, N = 1 M | 14 | 90a8b29d243bb93b | 90a8b29d243bb93b | same |

verdict (the tables script): (a) True, (b) True, (c) True: 1 GiB becomes the default.

## 4. The calibrations made under 4 GiB

The cap moves no output (§3; CH8.2 §8, CH8.7 §6, the H8 gate's 72 rows), so no error, degree or accuracy record is
re-opened. Times:
- **CH8.7's cut (off) and split (40 × 1 over 4 × 10)**, timed under 4 GiB: still binding. The cap moves W1 kD = 1000 at
  4 × 40 by −1.1 % here (CH8.7: +0.3 % under `PerLevel`), against the cut's +8.0 % / +0.4 % / −6.7 % and the split's
  4.8–8.2 %; a 1 % shift on the split that won changes neither reading.
- **CH8.6b's assigned `Global` locals** (−9 to −20 % at 4 × 40 under 4 GiB) and **CH8.8's `Shared`**: still binding. Under
  1 GiB more levels are exchanged, so `Shared` saves more, not less.
- **CH9.1b's Kathleen campaign** (four splits under 4 GiB) and the H8 gate's rows: outputs the same; the times of
  CH9.1b's multi-node rows were measured under 4 GiB, which CH9.1c2 names beside them (the roadmap's "Also" on CH9.1c2).
- **The cost model** (CHA.7d) fits no constant to the cap, and the work cut that reads it is off.
- **locust and the M6** take the same default; nothing is timed there here. CH7.6 (the locust lane's campaign, one node)
  runs under whichever default is on `main`; its record names the cap (the roadmap's "Also" on CH7.6).

## 5. Checks

The default's change is `TOP_NODE_BYTES` (`tetraleaf-exec/src/helmholtz/fmm.rs`) and the docs that name it; the tests
read the constant (`helmholtz_fmm`'s `check_top_cap`, `tetraleaf-validate`'s `check_top` and `check_defaults`). Kathleen
on the 1 GiB tree (`41d2906b`, node-c11a-004): `check.sbatch root strict` 693067 (every step passed, 39.7 min), then
`mpi.sbatch 1 2 4 8` 693080 (the MPI list, `helmholtz_fmm` and `helmholtz_node` among it, at 1, 2, 4, 8 ranks, passed,
44 min).
