# Helmholtz CH8.8: the multipole exchange's buffers per node

Record `docs/helmholtz/tasks/CH8.8.md` (the plan; the approach, the reading and the overlapped refusal signed off at the
plan on 2026-12-15: "A: one level at a time (Recommended)", "As proposed (Recommended)", "Panic is fine (Recommended)").
Runs by `tools/helmholtz/tasks/ch8-8-campaign.sh` (on `ch8-8-runs.sh`), tables by `tools/helmholtz/tasks/ch8-8-tables.py`; raw
outputs in `~/projects/fmm-archive/kathleen/ch8-8/` (outside the repository). Reproduce (`<B>`
`target/release/examples/helmholtz_accuracy`, `<R>` an out-root):

```sh
tools/helmholtz/tasks/ch8-8-campaign.sh <B> <R> 4     # small, 4 nodes: timed, memory, counted
tools/helmholtz/tasks/ch8-8-campaign.sh <B> <R> 2     # small, 2 nodes: memory
tools/helmholtz/tasks/ch8-8-campaign.sh <B> <R> 1     # singlenode: memory
tools/helmholtz/tasks/ch8-8-tables.py <R>
```

**Machine.** Kathleen: Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores and 192 GB per node (188 GB visible), Open MPI 4.1.6
over Omni-Path (PSM2, `PSM2_TID=0`), BLAS threads 1, one rank per core (`--map-by ppr:20:socket:PE=1 --bind-to core`);
the counted launches 160 ranks per node oversubscribed (`--oversubscribe --map-by ppr:160:node --bind-to none`, PSM2
shared contexts), as CH8.2's. Every job with `--exclude=node-c11b-004,node-c11b-013,node-c11a-011`: job 693038 (4 nodes,
node-c11a-[003,005,049,059], 409 s), job 693036 (2 nodes, node-c11a-[049,059], 53 s), job 693037 (1 node,
node-c11a-043, 73 s), 2026-12-15 18:26–18:35 UTC, on the binary built by job 693027 at `f2ae49dd` (this branch's library;
every later commit changes docs, records and scripts only). 17 launches, every one exit 0.

**Settings.** Every launch under the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
--diagonal-build interpolated --pruning default --node-tables auto --global-assignment default`, so `Assigned`, and
`--top-bytes default`, 4 GiB per node, unless named), `--work --levels --top`, ε = 10⁻⁶; the setting
`--multipole-buffers per-level|shared`. Memory launches `--evaluations 1 --node-memory 20` (the node's peak `Pss`, the
ranks' `Pss` summed by time; **sampled, never timed**), one per setting; timed launches `--evaluations 3`, one setting
per launch in the order A B B A B A (per-level, shared, shared, per-level, shared, per-level). A launch's time is the
slowest rank's last evaluation of three; a setting's time the median of its three launches, its spread the largest
over the smallest minus one. "Held" is what the exchange's buffers hold, measured from the buffers
(`HelmholtzFmm::exchange_held`, `RankMemory::held`); "counted" is CH8.2's count from the traffic (sent + 2 × received,
`RankMemory::exchange_buffers`), which equals the held values under `per-level` and the tree (`check_top`). Cases: W1 at
kD = 1000 (N = 7.96 M) at 1, 2, 4 nodes × 40; W3 at kD = 500 with 10⁶ points at 4 × 40; W1 at kD = 500 (1.99 M) at 4
nodes × 160 ranks (the many-ranks case; the plan named kD = 1000, run at kD = 500 by a deviation recorded before the
runs: CH8.2's own counted case, and kD = 1000 at 160 ranks per node would need about 140 GB of a node).

## Summary

- **The bound.** Under `MultipoleBuffers::Shared` the multipole exchange holds one scratch buffer (the send, forward and
  staging values end to end) and one receive buffer, each sized at build to the largest level, instead of every level's
  four buffers: the values held per rank fall from Σ_l (sent + forwarded + 2 received) to max_l (sent + forwarded +
  received) + max_l received. On W1 at kD = 1000 that is **0.33–0.37× per node** (3.2 → 1.1 GiB at one node, 2.1 →
  0.75 GiB at four), at 160 ranks per node 0.44×.
- **The node's peak Pss** (§1) falls **1.4–2.2 GB per node (−4.0 to −5.0 %)** on W1 at kD = 1000 at 1, 2 and 4 nodes,
  by what the held values fall (2.1, 1.4, 1.3 GiB, that is 2.25, 1.54, 1.44 GB); the plan's estimate from CH8.2 was 1.4–1.6 GiB. At 160 ranks per
  node −0.9 GB (−2.1 %). On W3 at kD = 500 nothing changes: under the 4 GiB cap its exchange's values sit on one level
  (the rest are in the replicated top), so `Shared` holds exactly what `per-level` held (450.6 MiB per node both) and the
  peak differs by +4 MB, the sampler's noise.
- **Time** (§2): W1 at kD = 1000 at 4 × 40, 4.577 s against 4.583 s (−0.1 %, spreads 0.3 % and 0.6 %): no cost.
- **Bits** (§4): every checksum the same under both settings and CH8.1d's (W1 kD = 1000 `674f1ef4da0032c2`, kD = 500
  `43c84381e23db8ea`, W3 `90a8b29d243bb93b`).
- **The reading** (the plan's question 2): (a) and (c) pass; (b), "the node's peak Pss lower in every memory case",
  misses on W3 only formally (the setting cannot change it there). As the plan says for a miss, the default went to the
  user: "Adopt Shared (Recommended)", 2026-12-15. **`Shared` is the Helmholtz default**; Laplace keeps `PerLevel`.
- **The cap under `Shared`** (§3): at 4 × 40 on W1 kD = 1000 the 1 GiB cap now gives the lower peak (32.1 GB against
  33.9 GB under 4 GiB, one launch each): with the exchange's buffers one level's, the larger top no longer pays for
  itself in memory. The plan asked to revisit the cap if so: "Follow-up task (Recommended)", 2026-12-15, CH8.9 (off the
  list); 4 GiB stays until it runs.

## 1. Memory (4 GiB per node; one launch per setting, untimed)

| case | nodes | ranks per node | Pss peak GB per-level | Pss peak GB shared | change GB | change | buffers counted MiB node | held MiB node per-level | held MiB node shared | held MiB rank per-level | held MiB rank shared | (b) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 kD = 1000 | 1 | 40 | 44.861 | 42.624 | -2.237 | -5.0 % | 3218.3 | 3218.3 | 1076.9 | 110.8 | 32.5 | lower |
| W1 kD = 1000 | 2 | 40 | 38.970 | 37.443 | -1.527 | -3.9 % | 2352.5 | 2352.5 | 881.6 | 75.8 | 28.2 | lower |
| W1 kD = 1000 | 4 | 40 | 35.318 | 33.918 | -1.400 | -4.0 % | 2139.2 | 2139.2 | 764.3 | 80.2 | 31.5 | lower |
| W1 kD = 500 | 4 | 160 | 43.569 | 42.671 | -0.898 | -2.1 % | 1659.0 | 1659.0 | 729.8 | 24.1 | 12.2 | lower |
| W3 kD = 500, N = 1 M | 4 | 40 | 12.934 | 12.938 | 0.004 | 0.0 % | 450.6 | 450.6 | 450.6 | 16.5 | 16.5 | not lower |

(The "held" and "counted" MiB per node are each the largest node's; per rank the largest rank's. Against CH8.2 §4: its
1-node W1 kD = 1000 row ran under the 1 GiB cap, 8.3 GiB counted per node; under the 4 GiB default at 2 and 4 nodes it
counted 2.4 and 2.0 GiB, here 2.4 and 2.1. Its counted 160-per-node W1 row, 6.8 GiB, was under 1 GiB; under 4 GiB it is
1.7 GiB.)

## 2. The time (three launches per setting)

| case | nodes | launches | per-level s | shared s | per-level median s | shared median s | change | margin | (c) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 kD = 1000 | 4 | 3/3 | 4.569 4.583 4.596 | 4.581 4.577 4.569 | 4.583 | 4.577 | -0.1 % | 0.6 % | pass |

## 3. The cap under `shared`

| case | nodes | cap per node | Pss peak GB | top MiB node | exchange held MiB node | exchange counted MiB node |
| --- | --- | --- | --- | --- | --- | --- |
| W1 kD = 1000 | 4 | 1 GiB | 32.119 | 569.2 | 2515.8 | 4847.2 |
| W1 kD = 1000 | 4 | 4 GiB | 33.918 | 6203.4 | 764.3 | 2139.2 |

Under 1 GiB the top holds 5.6 GiB less per node and the exchange's held buffers 1.7 GiB more (the levels the top no
longer replicates are exchanged); the peak is 1.8 GB lower. CH8.2 chose 4 GiB when the exchange held every level's
buffers (5.7–8.1 GiB per node under 1 GiB, counted); CH8.7 timed 1 against 4 GiB within ±0.3 % under `per-level`. One
launch each, one case: CH8.9 reads it again.

## 4. Bits

| case | launches | checksums | CH8.1d's | (a) |
| --- | --- | --- | --- | --- |
| W1 kD = 1000 | 13 | 674f1ef4da0032c2 | 674f1ef4da0032c2 | same |
| W1 kD = 500 | 2 | 43c84381e23db8ea | 43c84381e23db8ea | same |
| W3 kD = 500, N = 1 M | 2 | 90a8b29d243bb93b | 90a8b29d243bb93b | same |

verdict (the tables script): (a) True, (b) False (W3, which the setting cannot change), (c) True: a question for the
user, answered "Adopt Shared (Recommended)".

## 5. The tests (correctness, the M6 and Kathleen)

- `tetraleaf-plan`'s `mpi_regressions` (1, 2, 4, 8 ranks on the M6, opt-level 1): under `Shared`, `Direct`, the tree and
  the narrow tree, each level's receive buffer that of `Direct` right after its forward and every other level's empty,
  the stores bit for bit, `held_values` the largest level's scratch and receive buffer and below `PerLevel`'s wherever two
  levels exchange; the overlapped exchange and the overlapped evaluation refused on every rank; the `Mixer` stores
  repeated (and on the cube and the Plummer sphere with the assigned `Global` locals); the recorder's calls and events.
  A mutation (every level's receive buffer returned) failed at 2 ranks.
- `tetraleaf-exec`'s `helmholtz_fmm` (`check_multipole_buffers`, 1, 2, 4, 8 ranks): `Shared` against `PerLevel` bit for
  bit under the default tree and the narrow tree, `Shared` the one-rank FMM's, its values held at most `PerLevel`'s and
  fewer where two levels exchange (on the CI trees 0.42–0.99×), the library's default `Shared`, ranks that differ refused.
- `tetraleaf-validate`'s `check_top`: the held values equal the counted ones under `per-level`, `Shared` at most them, the
  checksum the same.

## 6. Jobs and checks

Kathleen: the release binary by job 693027 (`f2ae49dd`, 65 s); the campaign jobs 693038, 693036, 693037 (above).
`check.sbatch root strict` 693028 (every step passed, 39 min), then `mpi.sbatch 1 2 4 8` 693050 (passed, 43 min), on
node-c11a-048 in the same tree.
