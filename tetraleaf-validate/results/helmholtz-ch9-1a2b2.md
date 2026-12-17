# Helmholtz CH9.1a2b2: Laplace's rows

Helmholtz task CH9.1a2b2 ([docs/helmholtz/tasks/CH9.1a2b2.md](../../docs/helmholtz/tasks/CH9.1a2b2.md)): CH9.1a2b's second
part and CH9.1a2's last, the three Laplace rows of the final comparison's matrix (`b14-cube`, `b14-sphere`, `b15-const`;
the H4 gate's B14 and B15, review 2026-11-24). Phase 6 T9's FMM3D comparison runs again under Laplace's defaults (T9 ran
`--strategy batched`; the library's default at f64 p ≥ 7 is PlaneWave since Phase 6 T11), on a sphere's surface and, for
B15, with a constant density. Nothing here compares a time of ours with FMM3D's or reads B14's and B15's findings: the
dry run's seconds budget the matrix, and the comparisons are CH9.1d's.

Measured on 2026-12-17 from branch `tbetcke/h-ch9-1a2b2`:

| machine | where, how | launches |
| --- | --- | ---: |
| the M6 (macOS; correctness only) | `ch9-1-runs.sh dry` on a temporary matrix row `laplace:sphere:20000/constant` (p 8; ours 1 × 1 and 1 × 6), FMM3D `default` and `fastker` | 2, none failed |
| Kathleen, job 693528, node-c11a-025 (`singlenode`), 19:09–20:04, b3678d66 | `dry` over the three rows | 6, none failed |
| locust (72 Grace cores; announced to the other two sessions, both idle), 20:09–20:55 locust time, `GATE=1`, a3ce7078 | the same | 6, none failed |

Every machine launch is `TIER=3 ROWS='^b1[45]-' tools/helmholtz/ch9-1-runs.sh <out> dry`: release builds (`scaling`,
`tetraleaf-bench`), rustc 1.99.0, BLAS threads 1. Its stage `laplace` runs per row one launch of ours, `tools/scaling/run.sh
t9-fmm3d` with `T9_STRATEGY=auto` (the library's choice, one multiply-add variant), the row's distribution, N = 10⁶, p 8
and 12 and the row's density, and one launch of FMM3D's, `tools/fmm3d/run.sh problems sweep match time` (v2.1.0,
`default` and `fastker`; the problem file written by `tetraleaf-bench --write-problem … --density`, its f64 direct sum at
1,000 samples the reference of both codes). Between b3678d66 and a3ce7078 only the locust gate changed (§Deviations).
Tables: `ch9-1-tables.py dry <dir>` and `matrix` over CH9.1a1's, CH9.1a2a's, CH9.1a2b1's and this task's dry directories
(`--grid-elsewhere L`; and the campaign's `--budget 2 --eps T3 --splits 1 --repeat 1`). Raw outputs:
`fmm-archive/{kathleen,locust,m6}/runs/ch9-1a2b2/` (the M6's: the smoke, both machines' scripts and the two cuts).

## Summary

1. **The constant density** (B15): `scaling::ChargeDensity { Random, Constant }` and `Workload::density` (`Random` in
   `Workload::new`, so every existing workload's charges are unchanged bit for bit; a unit test holds `Random` to
   `Workload::new`). The `scaling` example takes `--density`, prints `density=` at its summary's end, and `tests/scaling.rs`'
   `constant_density` runs the FMM on a constant-density sphere of 4,000 points at f64 p = 8 under the defaults within
   the random charges' bounds (at 1 and 2 ranks). `tetraleaf-bench --write-problem --density constant` writes charges of
   1 and the distribution code + 16 (17 for the sphere), which `read_header` decodes; a file written before reads as
   random. The driver only prints the code.
2. **T9 under Laplace's defaults** (B14): `tools/scaling/run.sh t9-fmm3d` takes `T9_DISTS`, `T9_STRATEGY` and `T9_DENSITY`
   and `tools/fmm3d/run.sh` takes `DENSITY`; `match` reads ours' lines of the strategy run (`mul_add=separate` for
   `batched`, `requested=Auto` for `auto`). With every variable at its default both scripts print the same launches as
   before (`DRY_RUN=1` before and after, identical).
3. **The dry run passes on both machines** (§2): 6 launches each, none failed. Ours ran PlaneWave (`requested=Auto`) at
   both degrees on AVX-512 (Kathleen) and NEON (locust), with finite errors that equal T9's under Batched on the cube
   for φ, ∇φ within 2 % (§3); FMM3D's sweep, match and timed launches left their files on every row.
4. **The cut redone over all 19 rows of CH9.1a2** (§4): the three rows take 0.28, 0.42 and 0.44 h on Kathleen and 0.31,
   0.32 and 0.33 h on locust (CH9.1a1's estimate 0.62 h each). The 19 rows sum to 6.33 h on Kathleen and 3.08 h on locust
   at the 12-hour budget; the rows in or out of either cut are unchanged.

## 1. The M6 smoke (correctness only)

A temporary matrix row `3 lp laplace:sphere:20000/constant real charges p8 laplace L - smoke` through `ch9-1-runs.sh dry`
with `EPS_GRID="1e-3 1e-5 1e-7 1e-9"`: both launches exited 0 (2 s, 4 s); ours' φ 4.62e-7, ∇φ 2.35e-6 at the samples, FMM3D
at eps 1e-3 3.70e-6 and 3.28e-6 (`default`), 3.62e-6 and 2.62e-6 (`fastker`); the problem file named
`sphere-n20000-constant.bin`.

## 2. The dry run's seconds

Per launch, the wall seconds of `runs.log` (the launch of ours holds T9's three runs per p: one rank × one thread, the
node's split with one vector and with 8; FMM3D's holds the problem file and its direct sum, the sweep over 28 eps of both
builds, the match and the timed runs):

| row | launch | Kathleen s | locust s |
| --- | --- | ---: | ---: |
| b14-cube | ours | 113 | 70 |
| b14-cube | FMM3D | 688 | 814 |
| b14-sphere | ours | 140 | 85 |
| b14-sphere | FMM3D | 1,075 | 828 |
| b15-const | ours | 140 | 85 |
| b15-const | FMM3D | 1,120 | 869 |

FMM3D's launch takes 86–92 % of each row's seconds, its sweep and its one-thread timed runs about equal parts (Kathleen's
b14-sphere: 500 s and 490 s of 1,075).

## 3. Ours' errors in the dry run (finite, not B14's or B15's measure)

Relative ℓ2 errors at the 1,000 samples against the problem file's f64 direct sum, the node's split with one vector
(Kathleen 4 × 10, locust 8 × 9); both machines agree to the printed digits, so one column:

| row | p | strategy | φ | ∇φ | T9 (Batched, cube 10⁶): φ / ∇φ |
| --- | ---: | --- | --- | --- | --- |
| b14-cube | 8 | PlaneWave | 1.906e-5 | 5.967e-5 | 1.9e-5 / 5.9e-5 |
| b14-cube | 12 | PlaneWave | 6.875e-7 | 3.056e-6 | 6.9e-7 / 3.0e-6 |
| b14-sphere | 8 | PlaneWave | 9.769e-6 | 3.425e-7 | – |
| b14-sphere | 12 | PlaneWave | 3.430e-7 | 1.054e-8 | – |
| b15-const | 8 | PlaneWave | 4.465e-7 | 1.348e-6 | – |
| b15-const | 12 | PlaneWave | 1.189e-8 | 3.958e-8 | – |

On the cube PlaneWave's φ equals T9's Batched one to the printed digits at both degrees and its ∇φ is within 2 %
(`results/phase6-fmm3d.md` §3), so the matched eps stay T9's (2e-3 at p = 8, 2e-4 at p = 12). On the constant density's
sphere both codes' errors are smaller and the matched eps move at p = 12 (2e-5). At p = 8 they do not match: FMM3D's φ
stays at 3.84e-6 from eps 1e-2 to 5e-4 and falls to 7.2e-9 at 2e-4 (Kathleen's `fastker` sweep; `default` alike), and
ours' 4.47e-7 lies between the steps, so the matched FMM3D (2e-3 `default`, 5e-3 `fastker`, a tie on that plateau) is
8.6× less accurate than ours. B15's p = 8 comparison in CH9.1d is therefore not at matched accuracy, as T9's p = 8 and
12 were not (1.8–2.2× and 7.8–10×). Whether PlaneWave's
constant-density errors hold B15's concern over every point and box is CH9.1d's to measure.

## 4. The cut redone

The 19 rows of CH9.1a2 in `ch9-1-tables.py matrix` over every dry directory, the margin 1.25 in:

| rows | Kathleen h | locust h | at 12 h (K, L) | at the campaign's 2 h (K, L) |
| --- | ---: | ---: | --- | --- |
| mem-w1-500, mem-w2-500, mem-w3-100, mem-w3u (CH9.1a2a) | 0.04, 0.06, 0.05, 0.05 | 0.03, 0.04, 0.04, 0.03 | in, in | K: three in, mem-w3u not run; L: mem-w1-500 in |
| v8-w1-100, v8-w1-500, v8-w3-100 (CH9.1a2a) | 0.08, 2.49, 1.01 | 0.11, 0.61, 0.60 | not run | not run |
| pot-w1-100, pot-w1-500, pot-w3-100 (CH9.1a2a) | 0.02, 0.85, 0.44 | 0.12, 0.22, 0.20 | not run | not run |
| m26-re-30, m26-re-100, m26-yk-10, m26-yk-100, m33-5, m33-10 (CH9.1a2b1) | 0.02, 0.02, 0.01, 0.01, 0.02, 0.02 | 0.02 each | not run | not run |
| b14-cube, b14-sphere, b15-const (this task) | 0.28, 0.42, 0.44 | 0.31, 0.32, 0.33 | not run | not run |
| the 19 | 6.33 | 3.08 | | |

The three Laplace rows run whole and once under either protocol (`--eps`, `--splits` and `--repeat` do not apply to
them), so their hours are the same at 2 h. Against CH9.1a2b1's cut only these three rows changed (0.62 h each, the
estimate, before): tier 3 now 5.81 h on Kathleen and 4.34 h on locust (6.55 and 5.26 before) at 12 h; 56 rows in on
Kathleen and 55 on locust at 12 h, 32 and 21 at 2 h, as before. The rows are "not run" because the earlier tiers spend
each budget first; at under half an hour per row on either machine they fit any CH9.1d campaign.

## Deviations

- The plan's reading expected ours' summary lines to name the errors of 8 vectors. T9's launch with 8 vectors prints
  none (`scaling` refuses errors with several vectors); the errors come from the launch with one vector at the same split
  (§3), as in T9.
- locust's first start (20:05) repeated ours' first launch twice as contended: the gate counted the `scaling` ranks, which
  Open MPI 5 starts in process groups of their own, as another user's load (6,309 % peak). It was stopped after that
  launch, the gate taught to leave out this user's `scaling` (a3ce7078; as it leaves out `helmholtz_*`), the directory
  removed and the run started again from the beginning; the times above are the second start's.

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example scaling && cargo build --release -p tetraleaf-bench
TIER=3 ROWS='^b1[45]-' tools/helmholtz/ch9-1-runs.sh <out> dry        # GATE=1 on locust
python3 tools/helmholtz/ch9-1-tables.py dry <out>
python3 tools/helmholtz/ch9-1-tables.py matrix K=<CH9.1a1's two dirs>,<CH9.1a2a's>,<CH9.1a2b1's>,<out K> \
    L=<CH9.1a1's dir>,<CH9.1a2a's>,<CH9.1a2b1's>,<out L> --grid-elsewhere L [--budget 2 --eps T3 --splits 1 --repeat 1]
DRY_RUN=1 tools/scaling/run.sh t9-fmm3d; DRY_RUN=1 tools/fmm3d/run.sh problems sweep match time   # unchanged launches
```
