# Helmholtz CH9.1a2b1: the volume grid

Helmholtz task CH9.1a2b1 ([docs/helmholtz/tasks/CH9.1a2b1.md](../../docs/helmholtz/tasks/CH9.1a2b1.md)): CH9.1a2b's
first part, the regular volume grid the review findings M26 (2026-12-03, H2) and M33 (2026-12-08, H5) asked CH9.1 for;
CH9.1a2b2 holds Laplace's rows. Nothing here measures M26 or M33 themselves (CH9.1d's `cross` rows do) or compares a time
of ours with FMM3D's: the dry run's seconds budget the matrix.

Measured on 2026-12-17 from branch `tbetcke/h-ch9-1a2b1` (a0e53ea4):

| machine | where, how | launches |
| --- | --- | ---: |
| the M6 (macOS; correctness only) | `check_grid` (one rank); `helmholtz_fmm3d problem` and `compare --reference 1e-12` on `grid:32768` at 2 × 2 beside FMM3D `default` on 4 threads | – |
| Kathleen, job 693489, node-c11a-016 (`singlenode`), 14:54–14:59 | `dry` over the six rows: ours at 2 × 20 (`ppr:1:socket:PE=20`), FMM3D on 40 threads, the reference at 10⁻¹² | 48, none failed |
| locust (72 Grace cores; after CHA.6a's D9 ended, with fmm-lane-locust's OK), 15:41–15:46 locust time, `GATE=1` | the same at 2 × 36, FMM3D on 72 threads | 48, none failed |

Every machine launch is `tools/helmholtz/ch9-1-runs.sh <out> dry` with `TIER="4 5" ROWS='^m(26|33)-'`: release builds,
rustc 1.99.0, BLAS threads 1, `helmholtz_fmm3d compare --settings defaults` (`Case::defaults`; the φ step the product),
FMM3D v2.1.0 (`default`, `fastker`). Tables: `ch9-1-tables.py dry <dir>` and `matrix` over CH9.1a1's, CH9.1a2a's and this
task's dry directories (`--grid-elsewhere L`; and the campaign's `--budget 2 --eps T3 --splits 1 --repeat 1`). Raw
outputs: `fmm-archive/{kathleen,locust,m6}/runs/ch9-1a2b1/` (the M6's: the smoke's `compare` tables and logs, and its
script `smoke-grid.sh`).

## Summary

1. **The workload.** `helmholtz_workloads::Workload::Grid { m }` (`--workload grid:<n>`, n = m³): the m³ cell centres
   ((i + ½)/m, (j + ½)/m, (k + ½)/m) of the root cube, x fastest, independent of kD; a count that is no cube is refused.
   W1–W4 are unchanged bit for bit (the census spike's `ported_workloads_equal_the_spike_bit_for_bit`).
2. **The FMM on a grid** (`check_grid`, 16³ points, every point sampled, `Case::defaults` at 10⁻⁶, the constant density):
   the relative ℓ2 errors over every point within ε at real k (kD = 10), Yukawa (κD = 10) and complex k (kD = 10 + 5i);
   where a class's near rules convert every V pair (x86 at kD = 10 + 5i), the case again with them off, with V pairs.
3. **Beside FMM3D on the M6** (§2): on 32³ points at kD = 30, κD = 10 and kD = 30 + 5i, ours' sampled and all-target ℓ2
   errors within ε at 10⁻³ and 10⁻⁶; ours' worst box (§9.1's measure) at most 7.3 ε for ∇φ (kD = 30, 10⁻⁶) and 6.9 ε
   (κD = 10), within §9.1's 100 ε; FMM3D's at most 2.9 ε. Whether the lattice is a worse case than W1–W4 (whose defaults'
   worst boxes reach 76–86 ε, §9.1) is CH9.1d's to measure at 10⁶ points (M26's rows); nothing here shows it.
4. **The dry run passes on both machines** (§3): 48 launches each, none failed; ours' 12 outputs per machine parse, with
   finite errors within ε at the samples (§4).
5. **The cut** (§5): the six rows take 0.10 h on Kathleen and 0.12 h on locust (CH9.1a1's estimate was 1.45 h and
   1.31 h, half of W3's at kD = 100, whose 4·10⁶ random points are four times the grid's; the dry run does not separate
   the lattice from N). At 12 hours they fall after the budget is spent by the earlier tiers (on Kathleen tiers 1 and 2
   alone take 18.2 h); they are CH9.1d's.

## 1. The workload

`Workload::Grid { m }`, named "grid (N = m³)". The points never lie on the cube's faces ((i + ½)/m ∈ (0, 1)); some lie on
faces of the octree's boxes (at m = 100, 12.5/100 = 1/8, a face of level 3), which the half-open boxes take, so the dry run's
m = 100 runs the FMM with such points. Laplace's grid and the census spike have no such workload: the variant is the
harness's own (`helmholtz_workloads`' table).

## 2. On the M6 beside FMM3D

`grid:32768` (32³), the constant density, ours `Case::defaults` at 2 × 2, FMM3D `default` on 4 threads, its 10⁻¹² run the
reference for the all-target columns. Errors at the samples (1,000, against the sampled direct sum) and over every point
(against FMM3D at 10⁻¹²); the worst box over ε (§9.1: the largest error at a target of a box of the deepest level over
the reference's RMS):

| k | ε | code | p by level | φ | ∇φ | all φ | all ∇φ | worst box φ / ε, ∇φ / ε |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| kD = 30 | 10⁻³ | ours | 12, 8 | 1.72e-5 | 6.32e-5 | 1.78e-5 | 6.11e-5 | 0.12 / 0.40 |
| | | FMM3D | | 1.68e-4 | 2.99e-4 | 1.82e-4 | 3.11e-4 | 1.39 / 1.58 |
| | 10⁻⁶ | ours | 16, 15 | 6.66e-8 | 2.88e-7 | 7.25e-8 | 2.82e-7 | 1.40 / 7.30 |
| | | FMM3D | | 2.88e-8 | 4.07e-8 | 2.93e-8 | 4.13e-8 | 0.08 / 0.11 |
| κD = 10 (real charges) | 10⁻³ | ours | 8×2 | 1.38e-6 | 2.56e-5 | 1.35e-6 | 2.52e-5 | 0.01 / 0.13 |
| | | FMM3D | | 3.88e-5 | 6.72e-4 | 4.02e-5 | 6.61e-4 | 0.31 / 2.91 |
| | 10⁻⁶ | ours | 18×2 | 2.05e-9 | 1.49e-7 | 2.49e-9 | 1.54e-7 | 0.12 / 6.86 |
| | | FMM3D | | 1.00e-8 | 1.02e-7 | 9.84e-9 | 1.05e-7 | 0.06 / 1.21 |
| kD = 30 + 5i | 10⁻³ | ours | 14, 11 | 1.06e-6 | 8.36e-6 | 1.07e-6 | 8.31e-6 | 0.01 / 0.05 |
| | | FMM3D | | 3.60e-5 | 1.69e-4 | 3.79e-5 | 1.76e-4 | 0.24 / 0.99 |
| | 10⁻⁶ | ours | 32×2 | 6.67e-12 | 5.08e-11 | 7.29e-12 | 7.88e-11 | 0.00 / 0.00 |
| | | FMM3D | | 5.33e-9 | 1.77e-8 | 5.48e-9 | 1.81e-8 | 0.03 / 0.12 |

The worst boxes of ours' ∇φ at 10⁻⁶ (7.3 ε, 6.9 ε) are the largest of the table and above FMM3D's (0.11 ε, 1.21 ε), part
of the gap being FMM3D's ℓ2 errors 7–25× below ε; over ours' own ℓ2 errors the worst box is 25.9× (kD = 30) and 44.5×
(κD = 10) at 10⁻⁶, FMM3D's 2.7× and 11.6× (`compare`'s "worst box / all" column). Both stay within §9.1's bound of 100 ε
(stated for D1's range of real kD; Yukawa read by analogy). Under complex k at Im kD = 5 the
defaults' degrees reach 32 (S's e^{Im kD} factor, CH5.4b2) and ours' errors fall 10⁵ below ε. These are one machine
class's (NEON, the M6), at 32³: M26's and M33's rows at 10⁶ points on both classes are CH9.1d's.

## 3. The dry run's seconds

Per launch, the wall seconds of `runs.log` (the oracle's computation off its launch; locust's in steps of about 5 s, the
gate's polling):

| row | launch | eps | Kathleen s | locust s |
| --- | --- | --- | ---: | ---: |
| m26-re-30 | ours, FMM3D default, fastker | 1e-3, 1e-8; 3e-3, 1e-9 | 3, 4; 3, 12; 2, 4 | 4, 5; 5, 10; 5, 5 |
| m26-re-30 | reference 1e-12, full at 1e-3 | | 14, 3 | 10, 5 |
| m26-re-100 | ours, default, fastker | | 3, 5; 4, 13; 3, 5 | 4, 5; 6, 10; 5, 5 |
| m26-re-100 | reference, full | | 15, 5 | 10, 5 |
| m26-yk-10 | ours, default, fastker | | 2, 4; 2, 8; 2, 3 | 4, 5; 5, 5; 5, 5 |
| m26-yk-10 | reference, full | | 11, 2 | 5, 6 |
| m26-yk-100 | ours, default, fastker | | 3, 3; 1, 8; 2, 2 | 4, 5; 5, 5; 5, 5 |
| m26-yk-100 | reference, full | | 9, 2 | 5, 5 |
| m33-5 | ours, default, fastker | | 3, 5; 4, 14; 3, 4 | 4, 5; 5, 11; 5, 5 |
| m33-5 | reference, full | | 17, 4 | 10, 5 |
| m33-10 | ours, default, fastker | | 3, 6; 4, 13; 3, 4 | 4, 5; 5, 10; 5, 5 |
| m33-10 | reference, full | | 16, 5 | 10, 5 |

## 4. Ours' errors in the dry run (finite, not M26's measure)

At the samples, `Case::defaults`, the dry split; Kathleen (AVX-512) | locust (NEON):

| row | ε | p by level (Kathleen) | φ | ∇φ |
| --- | --- | --- | --- | --- |
| m26-re-30 | 10⁻³ | 12, 8, 7×2 | 1.23e-5 \| 1.23e-5 | 6.92e-5 \| 7.00e-5 |
| m26-re-30 | 10⁻⁸ | 32×4 | 3.89e-11 \| 3.89e-11 | 4.26e-11 \| 4.26e-11 |
| m26-re-100 | 10⁻³ | 28, 16, 11, 7 | 8.54e-5 \| 8.82e-5 | 1.58e-4 \| 1.90e-4 |
| m26-re-100 | 10⁻⁸ | 39, 32×3 | 2.29e-10 \| 2.29e-10 | 3.95e-10 \| 3.95e-10 |
| m26-yk-10 | 10⁻³ | 8×4 | 7.46e-7 \| 7.47e-7 | 2.02e-5 \| 2.07e-5 |
| m26-yk-10 | 10⁻⁸ | 32×3, 28 | 1.08e-13 \| 8.37e-13 | 4.46e-12 \| 3.89e-10 |
| m26-yk-100 | 10⁻³ | 8, 9, 10×2 | 9.84e-7 \| 1.10e-6 | 2.82e-5 \| 3.84e-5 |
| m26-yk-100 | 10⁻⁸ | 32×3, 33 | 2.87e-12 \| 2.87e-12 | 1.71e-10 \| 1.71e-10 |
| m33-5 | 10⁻³ | 32, 20, 13, 11 | 1.02e-6 \| 1.11e-6 | 7.02e-6 \| 8.50e-6 |
| m33-5 | 10⁻⁸ | 41, 34×3 | 2.53e-11 \| 2.59e-11 | 8.43e-11 \| 8.58e-11 |
| m33-10 | 10⁻³ | 32, 20, 14, 12 | 3.58e-7 \| 4.01e-7 | 5.33e-6 \| 6.41e-6 |
| m33-10 | 10⁻⁸ | 41, 35×2, 36 | 1.09e-11 \| 1.37e-11 | 5.00e-11 \| 5.88e-11 |

## 5. The cut redone

| row | Kathleen h | locust h | at 12 h (K, L) | at the campaign's 2 h (K, L) | CH9.1a1's estimate (K, L) |
| --- | ---: | ---: | --- | --- | --- |
| m26-re-30 | 0.02 | 0.02 | not run, not run | not run, not run | 0.01, 0.12 |
| m26-re-100 | 0.02 | 0.02 | not run, not run | not run, not run | 0.33, 0.27 |
| m26-yk-10 | 0.01 | 0.02 | not run, not run | not run, not run | 0.12, 0.11 |
| m26-yk-100 | 0.01 | 0.02 | not run, not run | not run, not run | 0.33, 0.27 |
| m33-5 | 0.02 | 0.02 | not run, not run | not run, not run | 0.33, 0.27 |
| m33-10 | 0.02 | 0.02 | not run, not run | not run, not run | 0.33, 0.27 |
| the six | 0.10 | 0.12 | | | 1.45, 1.31 |

(The margin 1.25 in; `cross` rows run the same launches under both protocols at T3, so their hours agree.) The rows are
"not run" only because the earlier tiers spend each budget first (`cut` takes rows in tier order); at about six minutes per
machine they fit any CH9.1d campaign.

## Deviations

- Kathleen's first `check.sbatch` (job 693490) failed writing cargo's fingerprints: the lustre quota was full (251 of
  250 GiB). With the user's yes the 92 trees of merged branches under `src/` were deleted (68 GiB after); job 693508 reran
  it.
- The six rows' errors are read here only for finiteness (the plan's reading); their crosscheck is CH9.1d's.

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d
TIER="4 5" ROWS='^m(26|33)-' tools/helmholtz/ch9-1-runs.sh <out> dry        # GATE=1 on locust
python3 tools/helmholtz/ch9-1-tables.py dry <out>
python3 tools/helmholtz/ch9-1-tables.py matrix K=<CH9.1a1's two dirs>,<CH9.1a2a's>,<out K> \
    L=<CH9.1a1's dir>,<CH9.1a2a's>,<out L> --grid-elsewhere L
(cd spikes && cargo test -p tetraleaf-spike-census --test ported_workloads)
bash smoke-grid.sh        # the M6's §2 (fmm-archive/m6/runs/ch9-1a2b1/), correctness only
```
