# Helmholtz CH4.7b1b: the tables' build cost per form and level

Record `docs/helmholtz/tasks/CH4.7b1b.md`. Branch `tbetcke/h-ch4-7b1b`, 2026-12-17. Machines: Kathleen (Xeon Gold 6248;
jobs 693443, 693472, 693474), locust (Neoverse-V2, under the quiet gate with the load average, 14:12–14:44 GMT).

## Summary

- **The model.** `TableBuildCosts` gives each family's build per level in thread-seconds at q = p + 1, one constant set
  per machine class in `helmholtz/machine.rs` (x86 for AVX-512, AVX2 and the scalar kernel; NEON its own). No default reads
  it. It covers:
  - RCR's M2L tables and blocks: c₀ + c₃ q³;
  - Batched's matrices: c₀ + c₄ q⁴ + c₅ q⁵;
  - the diagonal tables: c₀ + c₂ m q², m the classes;
  - the waves' tables without their quadrature, per precision: c₀ + c₂ q² + c_κ |κ| q²;
  - the waves' quadrature, per precision: a + b |κ|.
- **Out of sample, one thread** (the plan's reading: median |modelled ÷ measured − 1| ≤ 0.25, every ratio in
  [0.5, 2], points above 0.1 ms):
  - Batched, the diagonal tables, the waves' tables and their quadrature **fit** on both classes (medians 0.010–0.14).
  - RCR's M2L tables **miss** on the full grid. Their build per entry rises above k̂ = 22 (k̂ = 32: 2.8× the q³ trend on
    x86, 2.7× on NEON). Fitted on k̂ ≤ 22, the same form fits (medians 0.026 and 0.045). The constants are that fit's
    (question 1).
- **Out of sample, the FMM's own builds** at their splits (one build's thread-seconds against the model):
  - **NEON fits** every family: diagonal median 0.043, Batched 0.14, waves 0.20.
  - **On x86** Batched fits (AVX-512 0.08, AVX2 0.09). The diagonal tables (ratios 0.58–0.78) and the waves' tables
    (0.59–0.81) **miss**: at 10–40 busy cores a part's thread-seconds run 1.3–1.7× its one-thread time (question 2).
- **No table build reads the ISA:** the builders take no `Isa`, and AVX2's Batched levels equal AVX-512's within 1–4 % on
  the same node (the diagonal form and the waves were not run under AVX2).
- **The Also (CH4.7b1a): the quadrature is built twice** on a waves level with V pairs under the assigned `Global`
  locals on several ranks: once for the weights' count, once in the tables' build.
  - On W3 at kD = 100, 10⁻⁶, 4 × 10 (Kathleen) the first is most of "replan"'s 36 ms in a 1.41 s build; the second sits
    inside the waves' 10.8 ms.
  - The model prices each: 15–145 ms per level on x86 at one thread, 8–76 ms on NEON (real k, |κ| < 16π).
  - Recommendation: hand the counted quadrature to the build. That needs `PlaneWaveM2l::build` to take it (a
    `tetraleaf-tables` change), so it goes to CH4.7b2 as an Also.

## 1. Method

- **The harness.** `helmholtz_table_build` builds one level's tables (level 2 of a three-level operator on the unit
  cube, real k = k̂ / r₂) at one thread and prints the family's `LevelBuild::seconds`.
  - The waves also time `Quadrature::new` at the level's κ and precision, after the tables in the same launch.
  - RCR goes through `HelmholtzTables::build` with only level 2's M2L tables and blocks.
  - Batched, the waves and the diagonal form go through the operator (`Batched`; `PlaneWave` at ε; `Tolerance(ε)`, the
    default interpolated build).
- **The grid** (the plan's): 244 points × 3 rounds (forward, reversed, forward), one point per launch, pinned to one core
  (`taskset -c 2`). `tools/helmholtz/ch4-7b1b-runs.sh sweep`:
  - Kathleen: job 693443, node c11a-122;
  - locust: one launch contended at the start and repeated by the gate.
- **The measure:** the median of the three rounds per point; 2–4 points of 193 spread above 10 %.
- **Points left out:**
  - points that build no table: Batched above its dense budget (p ≥ 21), the waves outside the quadratures' tables
    (κ > 16π), the diagonal form where no class passes;
  - points below 0.1 ms (RCR at p ≤ 8 on locust).
- **The fit** (`ch4-7b1b-fit.py fit`): CHA.7d2's non-negative least squares, weights 1 / seconds, on the plan's `fit`
  points. The `check` is on the `held` points: k̂ ∈ {0.7, 1.4, 2.8, 5.6, 11, 22}, ε ∈ {10⁻⁴, 10⁻⁷}, Batched's odd p.
  NNLS left some terms at 0 (below).
- **The FMM** (`ch4-7b1b-runs.sh fmm`, three launches): CH4.7a's flagged cases at their splits, plus CH4.7a's `large`
  stage (W1, W3 at kD = 100, 10⁻⁶, at the best split and 1 × N, cap on and off).
  - "M2L tables by level" gives each family's thread-seconds per level and the model ("modelled s").
  - One build's thread-seconds: the sum over the node's ranks for the matrices and the diagonal form (one build per node);
    the largest rank's for the waves (every rank builds them).
  - Levels above 0.5 ms are read.

## 2. The constants (thread-ns)

| family | x86 (Kathleen) | NEON (locust) |
| --- | --- | --- |
| RCR M2L, [c₀, c₂, c₃] (fit on k̂ ≤ 22) | 93,709, 0, 415.5 | 62,877, 0, 278.1 |
| Batched, [c₀, c₄, c₅] | 1.115·10⁶, 6,572, 949.0 | 1.399·10⁶, 4,957, 410.5 |
| diagonal, [c₀, c₂, c₃, d₃] | 4.959·10⁶, 8,440, 0, 0 | 2.345·10⁶, 3,539, 0, 0 |
| waves iprec 2, [c₀, c₂, c₃, c_κ] | 8.837·10⁶, 7,042, 0, 1,051 | 5.595·10⁶, 4,031, 0, 598.2 |
| waves iprec 3 | 1.742·10⁷, 0, 0, 1,130 | 1.103·10⁷, 0, 0, 636.2 |
| quadrature iprec 2, [a, b] | 1.490·10⁷, 2.131·10⁶ | 8.417·10⁶, 1.114·10⁶ |
| quadrature iprec 3 | 2.597·10⁷, 2.369·10⁶ | 1.446·10⁷, 1.218·10⁶ |

- No point took iprec 1: ε = 10⁻³ takes iprec 2 under the precision rule, so iprec 1 holds iprec 2's constants.
- **What the forms say:**
  - Batched's matrices are p⁵ (316 offsets, each n = q² columns of Rotation's M2L at q³), 1.4 s at p = 15 on x86 and
    5.2 s at p = 20, independent of k̂.
  - The diagonal tables grow with the classes and q² (the interpolated build).
  - The quadrature grows with |κ| (the α counts per node grow with |t_k| ρ), and its constant term is 15–26 ms.

## 3. Held out, one thread

| group | x86 points | x86 median, min, max | NEON points | NEON median, min, max | reading |
| --- | ---: | --- | ---: | --- | --- |
| Batched | 23 | 0.010, 0.98, 1.03 | 23 | 0.010, 0.93, 1.04 | fits |
| diagonal | 26 | 0.011, 0.98, 1.53 | 26 | 0.016, 0.97, 1.51 | fits |
| quadrature iprec 2 | 18 | 0.053, 0.78, 1.14 | 18 | 0.052, 0.81, 1.13 | fits |
| quadrature iprec 3 | 12 | 0.046, 0.83, 1.13 | 12 | 0.041, 0.84, 1.12 | fits |
| waves iprec 2 | 18 | 0.112, 0.72, 1.38 | 18 | 0.138, 0.69, 1.38 | fits |
| waves iprec 3 | 12 | 0.045, 0.80, 1.24 | 12 | 0.054, 0.80, 1.22 | fits |
| RCR, the full grid | 32 | 0.940, 0.70, 2.05 | 32 | 0.913, 0.72, 2.09 | **misses** |
| RCR, k̂ ≤ 22 (the variant) | 30 | 0.026, 0.87, 1.05 | 30 | 0.045, 0.84, 1.09 | fits |

The diagonal's worst held-out point is k̂ = 2.8, 10⁻⁸ with one class (1.53, 6.7 ms): its constant term dominates there.

**RCR.** Its M2L tables' build follows q³ smoothly in p and does not depend on k̂ up to k̂ = 22: at p = 24, k̂ from 0.5 to
5.6 all build in 6.3–6.6 ms on x86. At k̂ = 32 (κ = 64, past the waves' tables) the build at p = 63 takes 0.31 s, where the
q³ trend from p = 58 (0.087 s at k̂ = 22) gives 0.11 s: 2.8× (NEON 2.7×). The bytes follow the degree (70 → 90 MB).

The plan's NNLS on the full grid (x86 [c₀, c₂, c₃] = [0, 0, 824.2], NEON [0, 0, 537.9]) follows the k̂ = 32 points (three
fit, two held out) with q³ alone: it over-prices every point below by about 2×.
The same form on k̂ ≤ 22 fits. That is a variant reported beside the plan's fit (environment `KHAT_MAX=22` of the
script), set after the held-out data: question 1.

At k̂ ≥ 25 no level runs the waves, and the time rule gives the diagonal form or RCR there. CH4.7b2 then prices RCR's M2L
tables outside the fitted range. They cost 0.2–0.6 s per level at one thread, against seconds of the form's evaluation at
those levels.

## 4. The FMM's own builds

| class | family | levels | median, min, max | reading |
| --- | --- | ---: | --- | --- |
| x86 (AVX-512) | Batched | 4 | 0.082, 0.72, 0.99 | fits |
| x86 (AVX2, `P2P=avx2`) | Batched | 4 | 0.091, 0.69, 0.98 | fits |
| x86 (AVX-512) | diagonal | 10 | 0.337, 0.58, 0.78 | **misses** |
| x86 (AVX-512) | waves | 4 | 0.299, 0.59, 0.81 | **misses** |
| NEON | Batched | 4 | 0.138, 0.83, 1.14 | fits |
| NEON | diagonal | 8 | 0.043, 0.91, 0.96 | fits |
| NEON | waves | 11 | 0.202, 0.66, 1.00 | fits |

**The flagged small trees** exercise Batched only:
- Kathleen's W3 at kD = 10, 10⁻³ (1 × 40, 8 threads under CH4.7a's cap) and W4's sphere at 4 × 10;
- locust's W3 at 10⁻³ and W4's cube; one level of waves on W2 and W3 at 10⁻⁶ on locust.

CH4.5's large cases add the diagonal form (levels 2–4) and the waves (W3's levels 3–6).

**On x86 the in-FMM parts cost more thread-seconds than at one thread:**
- 1 × 40: diagonal 0.58–0.60, waves 0.59–0.62;
- 4 × 10: diagonal 0.73–0.78, waves 0.78–0.81;
- Batched at 8 threads 0.72; Batched at 4 × 10 (built by the node's leader) 0.86–0.99.

The cause is what a parallel part pays and a lone one does not: Cascade Lake's all-core frequency below its one-core
turbo, and shared memory bandwidth. locust's Grace keeps its clock and its parts within 0.91–0.96 for the diagonal form;
its waves at 1 × 72 read 0.66–0.71, at 4 × 18 0.76–0.83.

The time rule's `DiagonalCosts` were fitted as wall × threads under full load. CH4.7b2 adds build to evaluation, so it
needs the build at the threads the build runs on: question 2.

**AVX2 against AVX-512** (same node, same binary, `--p2p avx2`): Batched's levels 0.0853 against 0.0825 s and 0.0697 against
0.0690 s. No table build reads the ISA (the table builders take no `Isa`), so AVX2 takes x86's constants.

## 5. The quadrature built twice (CH4.7b1a's Also)

- **Where.** Under `GlobalAssignment::Assigned` on several ranks, `agreed_level_costs` counts the waves of every level
  with waves that keeps V pairs (`Quadrature::new`, node by node). The tables' build (`PlaneWaveM2l::build`) then counts
  the nodes again in its first step. Yukawa's Auto choice also counts every candidate level before the tables.
- **What it costs.** On W3 at kD = 100, 10⁻⁶, 4 × 10 (Kathleen), "replan" takes 36.1 ms (0.0 ms at 1 × 40, which has no
  assignment) and the waves' tables 10.8 ms (wall, on the pool). At one thread the model prices the quadrature at levels 4
  and 5 (κ = 6.25 and 3.1, iprec 2) at 28 and 21 ms.
- **Recommendation for CH4.7b2:** keep the counted quadrature and hand it to the build, which would save the second count
  (`PlaneWaveM2l::build` taking the levels' quadratures: a `tetraleaf-tables` change). On the flagged small trees no
  waves level runs V pairs on several ranks, so none of them changes; it is 2–3 % of a mid-size build.

## 6. What CH4.7b2 can read

- **At one thread,** each family's model out of sample with medians 0.010–0.14 of its measured build: Batched, the
  diagonal tables, the waves with their quadrature, and RCR on k̂ ≤ 22.
- **In the FMM,** on NEON the same holds. On x86 a load factor of 1.3–1.7 for the diagonal form and the waves, 1.0–1.4 for
  Batched (question 2).
- **The verified range:**
  - real k;
  - k̂ ≤ 32 (RCR: ≤ 22), ε 10⁻³ to 10⁻⁸ (iprec 2, 3);
  - Batched at p ≤ 20, the diagonal form at 1–34 classes, the default interpolated build.
- **Not measured:** complex k and Yukawa (Yukawa's Auto has its own cost model); Dense and Classes (no default takes
  them).

## 7. Deviations

- The quadrature was timed after the tables' build in each launch, not first.
- Batched builds no matrices above its dense budget (p ≥ 21), so the degree sweep's p = 22, 24 and the rule's points
  above p = 20 print "none".
- No point of the grid took iprec 1.
- RCR's constants are a variant set after the held-out data (question 1).
- The FMM check read the waves on one rank's build (every rank builds them), not the sum over the ranks: the plan named the
  sum for every family.
- CH4.5's large cases were added to the FMM check (CH4.7a's `large` stage, one launch per setting, two settings): the
  flagged small trees hold no diagonal level and few waves levels.
- The sweep's gate added the load average (`LOAD_MAX`, Linux) after another session's note: `ps`'s %CPU is a lifetime
  average.
- The plan's validate test of the example's row per family is not a test: the example ran once per family on the M6
  (correctness, not timed) and then at every point of the sweep on both machines; the fit script's `selftest` parses its
  rows.

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_table_build --example helmholtz_accuracy
tools/helmholtz/ch4-7b1b-runs.sh <out>/kathleen sweep target/release/examples/helmholtz_table_build   # GATE=1 on locust
tools/helmholtz/ch4-7b1b-runs.sh <out>/kathleen fmm target/release/examples/helmholtz_accuracy        # P2P=avx2 too
tools/helmholtz/ch4-7a-runs.sh <out>/kathleen-large large target/release/examples/helmholtz_accuracy
python3 tools/helmholtz/ch4-7b1b-fit.py fit|check|points <out>/kathleen/sweep       # KHAT_MAX=22: RCR's variant
python3 tools/helmholtz/ch4-7b1b-fit.py fmm <out>/kathleen <out>/kathleen-avx2 <out>/kathleen-large
```

Raw outputs: `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-7b1b/`.
