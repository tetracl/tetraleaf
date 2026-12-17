# Helmholtz CH9.1a2a: the interface rows (several vectors, potentials only, the memory per node)

Helmholtz task CH9.1a2a ([docs/helmholtz/tasks/CH9.1a2a.md](../../docs/helmholtz/tasks/CH9.1a2a.md)): the first part of
CH9.1a2, the harness for the final comparison's rows that CH9.1a1 could not run; CH9.1a2b holds the volume grid and
Laplace's rows. Nothing here compares a time of ours with FMM3D's: the dry run's seconds budget the matrix only.

Measured on 2026-12-17 from branch `tbetcke/h-ch9-1a2a`:

| machine | where, how | launches |
| --- | --- | ---: |
| the M6 (macOS, 2 ranks × 2 or 3 threads; correctness only) | the driver's checks, `problem`, `compare` and `errors` by hand on W1 at kD = 30, `ch9-1-runs.sh tier dry` on four small rows (W1 at N = 20,000) | 58 in the runs script, none failed |
| Kathleen, job 693424, node-c11b-011 (2 × 20 Cascade Lake, `singlenode`), 13:09–13:36 | the driver's relink and byte check, then `dry` over the ten rows: ours at 2 × 20 (`ppr:1:socket:PE=20`), FMM3D on 40 OpenMP threads | 44, 5 failed (FMM3D, §3) |
| locust (72 Grace cores, shared; idle, the other sessions' locust runs paused for it), 12:29–12:48 locust time, `GATE=1` | the same at 2 × 36, FMM3D on 72 threads | 44, 2 failed (FMM3D, §3) |

Every machine launch is `tools/helmholtz/ch9-1-runs.sh <out> dry` with `TIER="1 2" ROWS='^(v8|pot|mem)-'`, release builds,
rustc 1.99.0, BLAS threads 1, `helmholtz_fmm3d compare --settings defaults` (`Case::defaults`, every builder setting the
library's; the φ step the product), FMM3D v2.1.0 (`default` and `fastker`; the driver relinked by `build.sh driver`,
`build-info.txt` unchanged). Tables: `tools/helmholtz/ch9-1-tables.py dry <dir>` and `matrix K=<CH9.1a1's two
dirs>,<this dir> L=<CH9.1a1's dir>,<this dir> --grid-elsewhere L` (and `--budget 2 --eps T3 --splits 1 --repeat 1`, the
campaign's protocol). Raw outputs: `fmm-archive/{kathleen,locust}/runs/ch9-1a2a/` beside the repository (never in it).
`check.sbatch root strict` passed on Kathleen (job 693401, 2,359 s).

## Summary

1. **The driver runs several vectors and potentials only** (`tools/fmm3d/driver.f90`): a problem of m charge vectors
   (`NDFMMHV1`, FMM3D's `charge(nd, n)`), a ninth argument PG (1 potentials only), the calls `hfmm3d_s_c_g_vec`,
   `hfmm3d_s_c_p`, `hfmm3d_s_c_p_vec` (`h3ddirectcg`, `h3ddirectcp` with nd = m for `direct`), and the outputs `NDFMMHO2`,
   `NDFMMHF2` (pot(m, s), grad(m, 3, s) where pg = 2). Its check `helmholtz-vec-check` (§1) holds the three calls to
   `hfmm3d_s_c_g`'s values within 3.5·10⁻¹⁶ of the largest value on the M6 and exactly (0) on Kathleen and locust, for both
   builds. One vector with gradients writes the same bytes as before on all three machines.
2. **`helmholtz_fmm3d` takes `--vectors m`, `--no-gradients` and `--node-memory`** for `problem`, `errors` and `compare`:
   both codes' errors over all vectors together, ∇φ's cells `–` without gradients, the header naming the vectors and
   "potentials only", and a table "Node memory" (the accuracy harness's columns, `NodeMemory::cells`). On the M6 its
   3-vector rows equal `helmholtz_accuracy --vectors 3` digit for digit and checksum for checksum, and FMM3D's φ errors under
   PG = 1 equal its φ errors under PG = 2 (§2).
3. **The dry run passes on both machines** (§3): every launch of ours exited 0 and every output parses (20 on each machine:
   ours' row, `Case::defaults` and the φ step, the oracle's line, the header's "8 complex charge vectors" or "potentials
   only", and on the memory launches the table "Node memory"). The 7 failed launches are FMM3D's, a property of 8 vectors at
   N ≥ 2·10⁶: `default` cannot allocate its plane-wave workspace (ier 8, 1.3–5.7·10¹⁰ entries) at 3·10⁻³ on both machines
   and at 10⁻⁹ on Kathleen, and `fastker` at 3·10⁻³ on W1 at kD = 500 is killed at Kathleen's 188 GB. Those two rows take
   `fastker` alone in the matrix.
4. **Ours' memory per node** (§4, the dry run's measure at 2 × 20 and 2 × 36): the node's `Pss` peak 3.0–8.3 GB on
   Kathleen and 4.0–11.7 GB on locust over W1, W2 at kD = 500, W3 at kD = 100 and W3 at N = 10⁶, kD = 500, ε 10⁻³ and 10⁻⁸.
5. **The cut** (§5): the ten rows take 5.09 h on Kathleen and 2.00 h on locust under the matrix's own protocol, 3.96 h and
   1.16 h under the campaign's. At 12 hours per machine the four memory rows are in (tier 1) and the six vec8 and pot rows
   are not run (tier 2 is full before them); under the campaign's two hours only the small memory rows would fall within
   the budget. All ten stay CH9.1d's.

## 1. The driver

`helmholtz-vec-check`: 200 sources, 3 random complex charge vectors, k = 2.5 + 0.5i, eps 10⁻¹²; the largest difference
over the largest value compared (φ and ∇φ for the vectorised gradients' call, φ alone for the potentials'):

| machine | build | `hfmm3d_s_c_g_vec` vs 3 × `hfmm3d_s_c_g` | `hfmm3d_s_c_p` vs φ | `hfmm3d_s_c_p_vec` vs φ |
| --- | --- | ---: | ---: | ---: |
| the M6 | default | 2.2·10⁻¹⁶ | 0 | 2.7·10⁻¹⁶ |
| the M6 | fastker | 0 | 1.9·10⁻¹⁶ | 3.5·10⁻¹⁶ |
| Kathleen | default, fastker | 0 | 0 | 0 |
| locust | default, fastker | 0 | 0 | 0 |

The one-vector, gradients path: the driver before this task and after it, one thread, on W1 at kD = 30 at 10⁻³ and 10⁻⁶
(the store's `w1-kd30.bin`), give `cmp`-equal outputs on Kathleen and locust (`check/old-*.out`, `check/new-*.out`); on
the M6 the first and the final versions of the new driver give equal bytes for the 3-vector, the potentials-only and the
one-vector runs. `build.sh driver` leaves every variant's `build-info.txt` (the store's key) unchanged, so the stored
outputs stay valid.

## 2. The harness on the M6 (correctness)

W1 at kD = 30 (7,162 points, 1,000 samples), ours under the harness's settings at 2 × 2, FMM3D `default` on 4 threads:

| run | ε | ours φ | ours ∇φ | ours checksum | FMM3D φ | FMM3D ∇φ |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| 3 vectors (`--vectors 3`) | 10⁻³ | 2.68e-5 | 7.17e-5 | 90faeb4e5f7b00e6 | 7.47e-5 | 7.66e-5 |
| 3 vectors | 10⁻⁶ | 6.46e-8 | 1.94e-7 | a6c78c0d7aecc292 | 1.05e-8 | 1.20e-8 |
| potentials only (`--no-gradients`) | 10⁻³ | 2.65e-5 | – | b3e0280bc968c587 | 7.50e-5 | – |
| potentials only | 10⁻⁶ | 5.77e-8 | – | 09dd8ff55ff06566 | 1.05e-8 | – |
| one vector with gradients | 10⁻³ | 2.65e-5 | 7.09e-5 | 7d965ed3a8b909db | 7.50e-5 | 7.42e-5 |
| one vector with gradients | 10⁻⁶ | 5.77e-8 | 1.81e-7 | 1e0f9bd248ebd4e0 | 1.05e-8 | 1.19e-8 |

(The errors at the samples against the sampled direct sum, over all vectors together.) `helmholtz_accuracy --vectors 3` at
the same settings gives 2.68e-5, 7.17e-5, 90faeb4e5f7b00e6 and 6.46e-8, 1.94e-7, a6c78c0d7aecc292. FMM3D's φ under PG = 1
equals its φ under PG = 2 (`errors`: 7.501e-5 and 1.051e-8 both). `errors` with a gradients run given to a potentials-only
case stops every rank; `compare --vectors 3 --reference …` is refused before MPI (exit 2). `--node-memory` prints no table
on macOS (`Row::node_memory` is Linux's); Kathleen's and locust's are in §4. The runs script's `tier` and `dry` over four
small rows (8 vectors, potentials only, one vector, memory) ran its 58 launches without a failure; the potentials-only and
the plain rows matched the same eps (10⁻³, 10⁻⁴).

## 3. The dry run's seconds

Per launch, the wall seconds of `runs.log` (the oracle's computation off the launch that computed it); locust's in steps
of 5 s (the gate's polling):

| row | launch | eps | Kathleen s | locust s |
| --- | --- | --- | ---: | ---: |
| mem-w1-500 | ours with the sampler | 1e-3, 1e-8 | 7, 11 | 5, 10 |
| mem-w2-500 | ours with the sampler | 1e-3, 1e-8 | 8, 18 | 10, 10 |
| mem-w3-100 | ours with the sampler | 1e-3, 1e-8 | 8, 17 | 10, 10 |
| mem-w3u | ours with the sampler | 1e-3, 1e-8 | 9, 15 | 5, 10 |
| v8-w1-100 | ours | 1e-3, 1e-8 | 2, 3 | 5, 5 |
| v8-w1-100 | FMM3D default | 3e-3, 1e-9 | 3, 5 | 5, 5 |
| v8-w1-100 | FMM3D fastker | 3e-3, 1e-9 | 1, 2 | 5, 5 |
| v8-w1-500 | ours | 1e-3, 1e-8 | 29, 71 | 21, 36 |
| v8-w1-500 | FMM3D default | 3e-3, 1e-9 | failed, failed | failed, 207 |
| v8-w1-500 | FMM3D fastker | 3e-3, 1e-9 | failed (killed), 268 | 80, 131 |
| v8-w3-100 | ours | 1e-3, 1e-8 | 41, 109 | 43, 56 |
| v8-w3-100 | FMM3D default | 3e-3, 1e-9 | failed, failed | failed, 50 |
| v8-w3-100 | FMM3D fastker | 3e-3, 1e-9 | 20, 71 | 21, 85 |
| pot-w1-100 | ours | 1e-3, 1e-8 | 1, 1 | 5, 6 |
| pot-w1-100 | FMM3D default | 3e-3, 1e-9 | 1, 1 | 5, 5 |
| pot-w1-100 | FMM3D fastker | 3e-3, 1e-9 | 0, 1 | 5, 5 |
| pot-w1-500 | ours | 1e-3, 1e-8 | 5, 11 | 4, 10 |
| pot-w1-500 | FMM3D default | 3e-3, 1e-9 | 46, 75 | 20, 30 |
| pot-w1-500 | FMM3D fastker | 3e-3, 1e-9 | 32, 52 | 16, 25 |
| pot-w3-100 | ours | 1e-3, 1e-8 | 8, 16 | 8, 10 |
| pot-w3-100 | FMM3D default | 3e-3, 1e-9 | 21, 36 | 10, 16 |
| pot-w3-100 | FMM3D fastker | 3e-3, 1e-9 | 7, 24 | 10, 35 |

The failures, from the launches' logs (`<store>/<problem MD5>-k<kD>+0i/<build>/grid.log`): FMM3D's `default` stops in
`hfmm3d` with "Cannot allocate pw expansion workspace" and ier = 8 (`bigint` 5.0·10¹⁰ on W1 at kD = 500 at 3·10⁻³,
1.9·10¹⁰ at 10⁻⁹; 5.7·10¹⁰ and 1.3·10¹⁰ on W3 at kD = 100), where 8 vectors multiply its plane-wave workspace; on locust
(480 GB) it runs at 10⁻⁹ (W1 at kD = 500: 349 GB peak). `fastker` at 3·10⁻³ on W1 at kD = 500 was killed at Kathleen's
188 GB (exit 137, Slurm's OUT_OF_MEMORY for the job; locust: 80 s), and ran at 10⁻⁹ in 94.5 GB. One charge vector at the
same N runs with both builds on both machines (CH9.1a1). The matrix's `v8-w1-500` and `v8-w3-100` now take `fastker`
alone (`K:fastker,L:fastker`, with a comment), as CH9.1a1 marked W2 at kD = 500; on Kathleen `v8-w1-500`'s grid still
loses its coarsest eps, which CH9.1d's report names.

## 4. Ours' memory per node

The table "Node memory" of the memory launches, one node: the node's `Pss` summed over its ranks (shared pages once) in
GB, ours under the defaults with the sampler at 100 ms (the launches' times are not read):

| row | ε | Kathleen 2 × 20: before, peak, end | Σ VmHWM | windows | locust 2 × 36: before, peak, end | Σ VmHWM | windows |
| --- | --- | --- | ---: | --- | --- | ---: | --- |
| mem-w1-500 (N 1,989,437) | 10⁻³ | 0.37, 3.06, 3.06 | 3.41 | 451 MB | 0.37, 4.31, 4.22 | 4.57 | 599 MB |
| mem-w1-500 | 10⁻⁸ | 0.37, 5.19, 5.10 | 5.59 | 896 MB | 0.37, 7.38, 7.31 | 7.77 | 524 MB |
| mem-w2-500 | 10⁻³ | 0.59, 4.30, 4.14 | 4.60 | 511 MB | 0.58, 5.44, 5.36 | 5.79 | 635 MB |
| mem-w2-500 | 10⁻⁸ | 0.59, 8.30, 8.15 | 8.70 | 897 MB | 0.59, 9.87, 9.72 | 10.24 | 525 MB |
| mem-w3-100 (N 4,031,442) | 10⁻³ | 0.73, 3.28, 3.09 | 3.43 | 175 MB | 0.73, 3.98, 3.79 | 4.05 | 65 MB |
| mem-w3-100 | 10⁻⁸ | 0.73, 8.33, 8.14 | 8.36 | 57 MB | 0.73, 8.48, 8.29 | 8.51 | 44 MB |
| mem-w3u (N 10⁶, kD 500) | 10⁻³ | 0.23, 2.97, 2.97 | 3.34 | 733 MB | 0.20, 8.05, 8.05 | 8.33 | 365 MB |
| mem-w3u | 10⁻⁸ | 0.20, 6.28, 6.28 | 6.71 | 569 MB | 0.20, 11.65, 11.65 | 12.08 | 556 MB |

(windows: the shared file mappings of rank 0 at the end, `/dev/shm`.) These are the dry run's: one split per machine, the
row's first and last ε; the matrix's `memory` rows run every split of SPLITS at T3 (CH9.1d), beside FMM3D's peak, which
every FMM3D launch records (`maxrss`). Not the same measure, as CH9.1c states: ours the node's `Pss` over the build and
evaluations, FMM3D's the launch's peak resident size.

## 5. The cut redone

The launch model of CH9.1a1 (`ch9-1-tables.py matrix`), the ten rows priced from this dry run, the other 89 from CH9.1a1's,
times 1.25:

| row | runs | Kathleen h (matrix; campaign) | locust h (matrix; campaign) | at 12 h per machine | at the campaign's 2 h |
| --- | --- | ---: | ---: | --- | --- |
| mem-w1-500 | memory | 0.04; 0.01 | 0.03; 0.01 | in, in | in, in |
| mem-w2-500 | memory | 0.06; 0.01 | 0.04; 0.01 | in, in | in, not run |
| mem-w3-100 | memory | 0.05; 0.01 | 0.04; 0.01 | in, in | in, not run |
| mem-w3u | memory | 0.05; 0.01 | 0.03; 0.01 | in, in | not run, not run |
| v8-w1-100 | node,vec8 | 0.08; 0.05 | 0.11; 0.04 | not run, not run | not run, not run |
| v8-w1-500 | node,vec8 | 2.49; 2.17 | 0.61; 0.43 | not run, not run | not run, not run |
| v8-w3-100 | node,vec8 | 1.01; 0.53 | 0.60; 0.29 | not run, not run | not run, not run |
| pot-w1-100 | node,pot | 0.02; 0.01 | 0.12; 0.05 | not run, not run | not run, not run |
| pot-w1-500 | node,pot | 0.85; 0.80 | 0.22; 0.17 | not run, not run | not run, not run |
| pot-w3-100 | node,pot | 0.44; 0.36 | 0.20; 0.14 | not run, not run | not run, not run |
| the ten | | 5.09; 3.96 | 2.00; 1.16 | | |

(The status columns: Kathleen, locust. The matrix's protocol: D1's or T3's ε as the row says, four splits, REPEAT 2 below
10⁶ points; the campaign's: T3, one split, REPEAT 1. At the campaign's two hours the earlier tiers fill the budget, as in
CH9.1a1's §6, so the cut's "in" there marks only where a row would fall, not a run.) With every earlier row priced as
before, the ten rows add 5.1 h to Kathleen's matrix and 2.0 h to locust's; Kathleen's `v8-w1-500` is the largest
(`fastker`'s grid priced from its one measured end, 268 s at 10⁻⁹). They are CH9.1d's, with CH9.1a2b's rows.

## Deviations

- The first Kathleen submission passed its sbatch options as one argument, which `submit.sh` refused; the dry job ran
  from a second tree (`src/tbetcke_h-ch9-1a2a-dry`, synced at 705b4b78) while `check.sbatch` ran in the branch's tree
  (synced at cc3bee3c, before the self-review's fixes: the driver's allocation, docs, a test moved in its module, Python).
  `ch9-1-runs.sh`'s header example of the same submission is corrected.
- locust's dry run ran with the driver of cc3bee3c; the self-review's driver fix (705b4b78: the vector arrays allocated
  only where used, the potentials' check over φ's scale) was relinked there after it and checked byte for byte against
  the first driver's outputs; Kathleen's dry run ran with 705b4b78's.
- The matrix's large vec8 rows take `fastker` alone after the dry run (§3), as CH9.1a1's rule for a row whose build fails.

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d
VARIANTS="default fastker timed fastker-timed" tools/fmm3d/build.sh driver
for v in default fastker; do $FMM3D_ROOT/$v/bin/fmm3d_driver helmholtz-vec-check; done
TIER="1 2" ROWS='^(v8|pot|mem)-' tools/helmholtz/ch9-1-runs.sh <out> dry        # GATE=1 on locust
python3 tools/helmholtz/ch9-1-tables.py dry <out>
python3 tools/helmholtz/ch9-1-tables.py matrix K=<t1>,<t2>,<out K> L=<dry2>,<out L> --grid-elsewhere L
python3 tools/helmholtz/ch9-1-tables.py matrix … --budget 2 --eps T3 --splits 1 --repeat 1
```
