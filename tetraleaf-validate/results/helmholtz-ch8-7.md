# Helmholtz CH8.7: the cut and the assigned locals beyond uniform workloads

Record `docs/helmholtz/tasks/CH8.7.md` (the plan, the readings fixed before the runs and signed off at the plan on
2026-12-15: "Add it (Recommended)", "As proposed (Recommended)", "As proposed (Recommended)"). Runs by
`tools/helmholtz/tasks/ch8-7-campaign.sh` (on `ch8-7-runs.sh`), tables by `tools/helmholtz/tasks/ch8-7-tables.py`; raw outputs in
`~/projects/fmm-archive/kathleen/ch8-7/` (outside the repository). Reproduce (`<B>`
`target/release/examples/helmholtz_accuracy`, `<R>` an out-root):

```sh
tools/helmholtz/tasks/ch8-7-campaign.sh <B> <R> 4     # small, 4 nodes: cut, avx2, cap, split, untimed
tools/helmholtz/tasks/ch8-7-campaign.sh <B> <R> 2     # small, 2 nodes: cut, cap
tools/helmholtz/tasks/ch8-7-tables.py <R>
```

**Machine.** Kathleen: Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores and 192 GB per node, Open MPI 4.1.6 over Omni-Path
(PSM2, `PSM2_TID=0`, `PSM2_ERRCHK_TIMEOUT=10:40:2`), BLAS threads 1, bound one rank per core (`--map-by
ppr:20:socket:PE=1 --bind-to core`; 4 × 10 by `ppr:2:socket:PE=10`; 40 ranks on 4 nodes by `ppr:5:socket:PE=1`); both
jobs submitted with `--exclude=node-c11b-004,node-c11b-013,node-c11a-011`. Job 692963 (4 nodes,
node-c11a-[098-099,101,103], 798 s), job 692964 (2 nodes, node-c11b-[022,024], 554 s), both 2026-12-15 15:25–15:38 UTC,
each on its own copy of the binary built by job 692962 at `ebc451ea` (this branch's library: every later commit changes
scripts, docs and tests only). **Timed across nodes**, 82 launches, every one exit 0.

**Settings.** Every launch under the library's defaults (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
--diagonal-build interpolated --pruning default --node-tables auto --global-assignment default`, so `Assigned`, and
`--top-bytes default`, 4 GiB per node, unless the setting names the cap), `--work --levels --top`; timed launches
`--evaluations 3`, ε = 10⁻⁶; the setting `--work-cut off|on`, `--top-bytes node:1024`, `--p2p avx2` for the AVX2 class.
One setting per launch, per case A B B A A B. §1–§3 and §6 are the tables script's output; §4's φ and ∇φ columns are
the runs' rows, and §5's merged rows (a setting run in two parts) and the comparison with CH8.6 were formed by hand from
the same outputs (`statistics.median` over the launches). A launch's time is the slowest rank's last evaluation of three; a
setting's time the median of its three launches, its spread the largest over the smallest minus one; a pair's margin
max(2 %, the larger spread). Cases: W1 at kD = 500 and 1000 (N = 1.99 and 7.96 M), W2 at kD = 500 (§9.1's N, 3.2 M),
W3 at kD = 500 with 10⁶ points, W4's Plummer sphere at 10⁷ points and kD = 100.

## Summary

- **The cut** (§1, the plan's question 2): **it stays off.** Under `Assigned` it is slower at 4 × 40 on W1 kD = 500
  (+8.0 % AVX-512, +7.4 % AVX2) and not faster on W2 (+0.4 %, within the 2 % margin); it is faster only on the Plummer sphere with AVX-512
  (−6.7 %), where AVX2 is slower (+4.3 %) and 2 × 40 is slower (+7.5 %). A24's gain was read under `Shared` (CH8.2: 4.6–5.5 %
  at four nodes) and does not survive `Assigned`. The one faster case was put to the user: "Keep off (Recommended)",
  2026-12-15.
- **The cap** (§2, question 3): **4 GiB stays.** On W1 kD = 1000 it is −0.3 % at 2 × 40 and +0.3 % at 4 × 40 against
  1 GiB, both within the 2 % margin: A26's 3.6 % at 2 nodes does not reproduce, and the cap is neither a gain nor a loss in
  time; it holds 224–256 boxes in R against 8.
- **The split** (§3): at 4 nodes under `Assigned` **40 × 1 is faster than 4 × 10 by 4.8–8.2 %** on all three of A27's
  cases, each beyond its margin: CH8.2's "4 × 10 is 3–13 % faster" (under `Shared`) is reversed, as A27 saw in single pairs.
- **10⁻⁸ and complex k at 4 × 40** (§4): the checksums at 160 and 40 ranks are equal (W1 kD = 500 at 10⁻⁸; W1 at
  kD = 500 + 10i), the sampled errors 0.059 ε and 5.4 · 10⁻⁵ ε, the node's peak Pss 14.8 and 15.2 GB at 40 ranks per
  node.
- **The plan in hand** (§5, A27, L15): the default multi-rank build no longer builds the plan it already holds again:
  `Plan::with_global_locals_on` applies the rule to it and rebuilds only where a box is left to another rank. The build's
  `replan` part at 4 × 10 falls from CH8.6's 0.154, 0.133, 0.564 s to 0.037, 0.080, 0.315 s (W3, W1 kD = 500, 1000;
  across jobs); W3 at 4 × 10 leaves no box and builds no second plan. At 40 × 1 one plan build is about 0.01–0.04 s and
  the part is within the drift between jobs.
- **Bits** (§6): every case's checksum is the same over every launch of its class (cut, cap, split, rank counts), and
  W1's and W3's are CH8.1d's (and so CH8.2's and CH8.6's).

## 1. The cut

The plan's reading (CH8.7.md, "The readings", question 2): the cut becomes the default if at 4 × 40 it is faster beyond
the margin on each of W1 kD = 500, W2 kD = 500 and the Plummer sphere and on the AVX2 runs, and at 2 × 40 no case is
slower beyond it; otherwise it stays off, and a case faster with it goes to the user. All launches present.

| case | nodes | P2P | launches off/on | off s | on s | change | margin | verdict | condition | build off s | build on s | recut |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | --- |
| W1 kD = 500 | 2 | avx512 | 3/3 | 1.277 | 1.254 | −1.8 % | 13.6 % | pass | no slower | 0.905 | 0.947 | 3/3 |
| W1 kD = 500 | 4 | avx2 | 3/3 | 1.024 | 1.100 | +7.4 % | 3.6 % | fail | faster | 0.910 | 0.973 | 3/3 |
| W1 kD = 500 | 4 | avx512 | 3/3 | 0.841 | 0.908 | +8.0 % | 2.0 % | fail | faster | 0.904 | 0.925 | 3/3 |
| W2 kD = 500 | 2 | avx512 | 3/3 | 2.305 | 2.256 | −2.1 % | 2.0 % | pass | no slower | 1.066 | 1.162 | 3/3 |
| W2 kD = 500 | 4 | avx512 | 3/3 | 1.374 | 1.380 | +0.4 % | 2.0 % | fail | faster | 0.990 | 1.077 | 3/3 |
| Plummer, 10⁷, kD = 100 | 2 | avx512 | 3/3 | 7.356 | 7.907 | +7.5 % | 2.0 % | fail | no slower | 1.006 | 1.372 | 3/3 |
| Plummer, 10⁷, kD = 100 | 4 | avx2 | 3/3 | 5.212 | 5.435 | +4.3 % | 2.0 % | fail | faster | 0.833 | 1.117 | 3/3 |
| Plummer, 10⁷, kD = 100 | 4 | avx512 | 3/3 | 4.658 | 4.347 | −6.7 % | 2.0 % | pass | faster | 0.827 | 1.110 | 3/3 |

- The cut moved blocks in every launch with it on ("recut"); the build pays 0.02–0.37 s for it (the second octree and
  plan; up to 0.37 s on the Plummer sphere).
- Under `Assigned` the busiest rank's net compute grows with the cut on W1 kD = 500 at 4 × 40 (0.674 → 0.711 s, max over
  mean 1.64 → 1.72) and on W2 (0.918 → 0.998 s): the cut's weights count each rank's blocks (`block_weights`), while the
  shared ancestors' rows go to their assignees after the cut, so the cut no longer sees the imbalance it would correct.
  On the Plummer sphere the net compute falls with it in every class and node count (3.612 → 3.437 s, 4.847 → 4.530 s,
  6.460 → 6.145 s), but at 2 × 40 and on AVX2 the evaluation's rest (the exchanges) grows by more. Not examined further:
  the cut stays opt-in (`HelmholtzFmmBuilder::work_cut`).
- NEON was not run (locust is one node and carries the locust lane's campaign); the reading holds for AVX-512 and AVX2.

## 2. The cap

The reading (question 3): 4 GiB stays if at 2 × 40 and 4 × 40 on W1 kD = 1000 it is no slower than 1 GiB beyond the
margin. All launches present.

| case | nodes | launches 1/4 GiB | 1 GiB s | 4 GiB s | change | margin | verdict | R boxes 1 GiB | R boxes 4 GiB | top MiB/node 1 GiB | top MiB/node 4 GiB |
| --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| W1 kD = 1000 | 2 | 3/3 | 6.770 | 6.752 | −0.3 % | 2.0 % | pass | 8 | 256 | 566 | 6570 |
| W1 kD = 1000 | 4 | 3/3 | 4.734 | 4.750 | +0.3 % | 2.0 % | pass | 8 | 224 | 569 | 6203 |

("top MiB/node" counts each rank's all-gather buffer, within the cap, and the slots it writes into its own store, as
in CH8.2 §4.) The 4 GiB cap neither gains nor loses time on its case under `Assigned`; CH8.2's 3.6 % at 2 nodes was the
drift between launches (A26). It stays the default; its memory (the replicated top's 6.2–6.6 GiB per node against
0.6) is what it costs.

## 3. The split (4 nodes, `Assigned`, the cut off)

| case | launches | 40 × 1 s | 4 × 10 s | 4 × 10 against 40 × 1 | margin |
| --- | --- | ---: | ---: | ---: | ---: |
| W1 kD = 500 | 3/3 | 0.842 | 0.911 | +8.2 % | 4.4 % |
| W1 kD = 1000 | 3/3 | 4.758 | 4.987 | +4.8 % | 3.9 % |
| W3 kD = 500, N = 1 M | 3/3 | 1.444 | 1.526 | +5.7 % | 2.0 % |

At four nodes 40 × 1 is now the faster split under the defaults, on every case beyond the margin. With 160 ranks
`Assigned` spreads 291–407 shared ancestors over the ranks (§5's table), which 16 ranks of 10 threads cannot use
(7 boxes left on W1, none on W3). No library default reads the split. CH9.1b's split (4 × 10 at **one** node, against
FMM3D) is a one-node reading and is not changed by this; its report read it under `Assigned` already.

## 4. 10⁻⁸ and complex k at 4 × 40 (untimed)

`--evaluations 1 --node-memory 20`, the cut off, 160 ranks (40 per node) and 40 ranks (10 per node) on the same four
nodes. Errors: §9.1's relative ℓ2 at the 1,000 sampled targets against the direct sum in f64, the larger of φ and ∇φ,
over ε.

| case | ranks | checksum | worst error / ε | φ | ∇φ | Pss peak GB (node) | top MiB/node | exchange buffers MiB/node | boxes left | locals copied |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 kD = 500, ε 10⁻⁸ | 160 | f482dfd94a41e2ad | 0.0589 | 5.30e-10 | 5.89e-10 | 14.79 | 3505 | 358 | 407 | 367 |
| W1 kD = 500, ε 10⁻⁸ | 40 | f482dfd94a41e2ad | 0.0589 | 5.30e-10 | 5.89e-10 | 4.81 | 927 | 125 | 72 | 65 |
| W1 kD = 500 + 10i, ε 10⁻⁶ | 160 | 0c8f19c865acbc49 | 5.43e-05 | 3.02e-11 | 5.43e-11 | 15.16 | 3600 | 363 | 407 | 367 |
| W1 kD = 500 + 10i, ε 10⁻⁶ | 40 | 0c8f19c865acbc49 | 5.43e-05 | 3.02e-11 | 5.43e-11 | 5.04 | 953 | 126 | 72 | 65 |

Both pass (equal checksums across the rank counts, errors within ε). Under complex k the pruning default runs (Im kD =
10), so the multi-rank path with `Assigned` and the 4 GiB cap runs on damped levels too; its errors are far below ε
(the complex-k degree term, CH5.4b2). The node's Pss at 40 ranks per node is about 3× that at 10 (the replicated top's
buffers grow with the ranks per node, within the cap: 3.5–3.6 GiB per node against 0.9).

## 5. The evaluation by stage

Medians over a setting's launches; "replan s" the build's part that holds the rule's assignment (the weights' all-reduce,
the offers' all-gather, the index, and the second plan where a box is left), "plan s" the first plan's.

| case | nodes | split per node | P2P | setting | launches | evaluate s | busiest net compute s | net max / mean | build s | plan s | replan s | boxes left | locals copied |
| --- | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 kD = 500 | 2 | 40 × 1 | avx512 | off | 3 | 1.277 | 1.101 | 1.261 | 0.905 | 0.015 | 0.060 | 145 | 132 |
| W1 kD = 500 | 2 | 40 × 1 | avx512 | on | 3 | 1.254 | 1.059 | 1.207 | 0.947 | 0.030 | 0.042 | 158 | 146 |
| W1 kD = 500 | 4 | 40 × 1 | avx512 | off | 6 | 0.841 | 0.674 | 1.643 | 0.903 | 0.010 | 0.070 | 407 | 367 |
| W1 kD = 500 | 4 | 40 × 1 | avx512 | on | 3 | 0.908 | 0.711 | 1.721 | 0.925 | 0.019 | 0.037 | 411 | 374 |
| W1 kD = 500 | 4 | 40 × 1 | avx2 | off | 3 | 1.024 | 0.855 | 1.551 | 0.910 | 0.010 | 0.069 | 407 | 367 |
| W1 kD = 500 | 4 | 40 × 1 | avx2 | on | 3 | 1.100 | 0.880 | 1.587 | 0.973 | 0.021 | 0.074 | 414 | 378 |
| W1 kD = 500 | 4 | 4 × 10 | avx512 | off | 3 | 0.911 | 0.782 | 1.128 | 1.015 | 0.046 | 0.080 | 7 | 0 |
| W1 kD = 1000 | 2 | 40 × 1 | avx512 | cap 1 GiB | 3 | 6.770 | 6.013 | 1.335 | 3.774 | 0.065 | 0.253 | 145 | 132 |
| W1 kD = 1000 | 2 | 40 × 1 | avx512 | cap 4 GiB | 3 | 6.752 | 5.989 | 1.335 | 3.703 | 0.064 | 0.236 | 145 | 132 |
| W1 kD = 1000 | 4 | 40 × 1 | avx512 | cap 1 GiB | 3 | 4.734 | 3.846 | 1.841 | 3.528 | 0.037 | 0.149 | 406 | 366 |
| W1 kD = 1000 | 4 | 40 × 1 | avx512 | cap 4 GiB | 6 | 4.755 | 3.855 | 1.838 | 3.473 | 0.037 | 0.139 | 406 | 366 |
| W1 kD = 1000 | 4 | 4 × 10 | avx512 | off | 3 | 4.987 | 4.273 | 1.155 | 4.213 | 0.205 | 0.315 | 7 | 0 |
| W2 kD = 500 | 2 | 40 × 1 | avx512 | off | 3 | 2.305 | 1.589 | 1.342 | 1.066 | 0.032 | 0.109 | 204 | 172 |
| W2 kD = 500 | 2 | 40 × 1 | avx512 | on | 3 | 2.256 | 1.489 | 1.256 | 1.162 | 0.060 | 0.105 | 196 | 163 |
| W2 kD = 500 | 4 | 40 × 1 | avx512 | off | 3 | 1.374 | 0.918 | 1.650 | 0.990 | 0.017 | 0.075 | 482 | 380 |
| W2 kD = 500 | 4 | 40 × 1 | avx512 | on | 3 | 1.380 | 0.998 | 1.814 | 1.077 | 0.033 | 0.067 | 472 | 365 |
| W3 kD = 500, N = 1 M | 4 | 40 × 1 | avx512 | off | 3 | 1.444 | 1.111 | 1.308 | 0.938 | 0.019 | 0.103 | 291 | 285 |
| W3 kD = 500, N = 1 M | 4 | 4 × 10 | avx512 | off | 3 | 1.526 | 1.289 | 1.120 | 1.042 | 0.105 | 0.037 | 0 | 0 |
| Plummer, 10⁷, kD = 100 | 2 | 40 × 1 | avx512 | off | 3 | 7.356 | 6.460 | 1.151 | 1.006 | 0.104 | 0.294 | 292 | 194 |
| Plummer, 10⁷, kD = 100 | 2 | 40 × 1 | avx512 | on | 3 | 7.907 | 6.145 | 1.093 | 1.372 | 0.212 | 0.302 | 289 | 195 |
| Plummer, 10⁷, kD = 100 | 4 | 40 × 1 | avx512 | off | 3 | 4.658 | 3.612 | 1.164 | 0.827 | 0.060 | 0.245 | 623 | 365 |
| Plummer, 10⁷, kD = 100 | 4 | 40 × 1 | avx512 | on | 3 | 4.347 | 3.437 | 1.102 | 1.110 | 0.116 | 0.252 | 616 | 373 |
| Plummer, 10⁷, kD = 100 | 4 | 40 × 1 | avx2 | off | 3 | 5.212 | 4.847 | 1.183 | 0.833 | 0.059 | 0.251 | 623 | 365 |
| Plummer, 10⁷, kD = 100 | 4 | 40 × 1 | avx2 | on | 3 | 5.435 | 4.530 | 1.104 | 1.117 | 0.124 | 0.241 | 624 | 386 |

(W1 kD = 1000's "cap 4 GiB" at 4 nodes is the cap's three launches and the split's three 40 × 1 launches, the same
setting; W1 kD = 500's "off" at 4 × 40 the cut's three and the split's three.)

**The plan in hand against CH8.6** (`helmholtz-ch8-6.md` §3, `Assigned`, 4 nodes; other jobs and nodes, so the drift
between jobs applies; the build's "replan" part):

| case | split | CH8.6 replan s | CH8.7 replan s | CH8.6 replan / build | CH8.7 replan / build |
| --- | --- | ---: | ---: | ---: | ---: |
| W1 kD = 500 | 4 × 10 | 0.133 | 0.080 | 12.3 % | 7.9 % |
| W1 kD = 1000 | 4 × 10 | 0.564 | 0.315 | 12.6 % | 7.5 % |
| W3 kD = 500, N = 1 M | 4 × 10 | 0.154 | 0.037 | 13.5 % | 3.6 % |
| W1 kD = 500 | 40 × 1 | 0.052 | 0.070 | 5.8 % | 7.8 % |
| W1 kD = 1000 | 40 × 1 | 0.191 | 0.139 | 5.3 % | 4.0 % |
| W3 kD = 500, N = 1 M | 40 × 1 | 0.076 | 0.103 | 8.2 % | 11.0 % |

At 4 × 10 one plan build is 0.05–0.2 s, and the change removes one (W1, which leaves 7 boxes) or both (W3, none left);
what remains is the weights, the offers' all-gather and the index. At 40 × 1 a plan build is 0.01–0.04 s, and the
part's 0.05–0.19 s is the collectives at 160 ranks, which vary between jobs by more than the build removed; the change
is not visible there. Removing the index (`BoxIndex::of_octree`, collective) where no rank leaves a box would need a
further all-reduce first; not worth it at these sizes.

## 6. Bits

| case | P2P | launches | checksums | CH8.1d's | bits |
| --- | --- | ---: | --- | --- | --- |
| W1 kD = 500 | avx512 | 18 | 43c84381e23db8ea | 43c84381e23db8ea | same |
| W1 kD = 500 | avx2 | 6 | 202baabdcc3f0ab2 | – | same |
| W1 kD = 1000 | avx512 | 18 | 674f1ef4da0032c2 | 674f1ef4da0032c2 | same |
| W2 kD = 500 | avx512 | 12 | 6e43543237188b9e | – | same |
| W3 kD = 500, N = 1 M | avx512 | 6 | 90a8b29d243bb93b | 90a8b29d243bb93b | same |
| Plummer, 10⁷, kD = 100 | avx512 | 12 | fb623381cc53a88f | – | same |
| Plummer, 10⁷, kD = 100 | avx2 | 6 | a23700c650631815 | – | same |
| W1 kD = 500, ε 10⁻⁸ | avx512 | 2 | f482dfd94a41e2ad | – | same |
| W1 kD = 500 + 10i | avx512 | 2 | 0c8f19c865acbc49 | – | same |

Every checksum is the same over the cut, the cap, the splits and 40, 80, 160 ranks; W1's at kD = 500 and 1000 and W3's
are CH8.1d's, so this branch's plan in hand changes no bit (CH8.6's and CH8.2's are the same).

## 7. What the record left out, and the calibrations

- **Left out and why:** NEON (one locust node, the locust lane's campaign); Yukawa on several nodes (the H8 gate's 4 ×
  10 cases and the MPI tests hold it; the roadmap line names complex k and 10⁻⁸); the cut on W3 (uniform; A25 asked for
  non-uniform workloads).
- **Calibrations under a changed default:** no default changes (the cut stays off, the cap stays 4 GiB), so none is
  re-opened. The plan in hand changes only the number of plan builds, never a row (§6).
