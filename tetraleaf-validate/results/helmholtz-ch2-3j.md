# Helmholtz CH2.3j: Yukawa's waves below their quadrature range

Task plan: `docs/helmholtz/tasks/CH2.3j.md`. Branch `tbetcke/h-ch2-3j`. Runs: the M6 (accuracy only, by hand: the censuses and
the misses, 1 × 6, NEON) and Kathleen jobs 694095 (F = 100) and 694100 (F = 1500), each one node (1 rank × 40 threads, AVX-512;
`tools/helmholtz/tasks/ch2-3j-runs.sh verify [edge] dense avx2`). Tables by `tools/helmholtz/tasks/ch2-3j-tables.py compare <dir>
<stage>`. Raw outputs: `~/projects/fmm-archive/m6/ch2-3j/` and `~/projects/fmm-archive/kathleen/ch2-3j/k1/`, `k2/`.

Every error below is `helmholtz_boxes`' (the reference at every point, N = 10⁵ ≤ `--full-max`), with every setting the library's
(`--m2l defaults --pruning default`, real charges): ∇φ's relative ℓ2 at §9.1's 1,000 samples over ε ("samples"), over every point
over ε ("every point"), and the worst box of ∇φ (the largest error at one of a deepest-level box's targets over the reference's
RMS) over ε. The census's errors (§2) are `helmholtz_accuracy`'s, at the samples. Each case runs once under `--wave-floor default`
and once under `--wave-floor kept` (the rule before CH2.3j), one setting per launch.

## 0. Summary

- **The mechanism.** The waves take their precision at min(ε, 10⁻⁸) or above, so at their floor they deliver about 10⁻⁸ of the
  field whatever the degree. Yukawa's term asks a level for ε_l = t_l ε with t_l = min(1, e^{0.1 κ a}/(c κ a₀)) (times CH2.3i's
  factor on sparse surfaces). Where the level carries most of the far field, the floor reaches the output once ε is near 10⁻⁸.
  On W1 at 10⁵ with 2 points per leaf at κD = 1000 that is level 7, at t = 4.5·10⁻⁴: ∇φ is 1.26·10⁻⁸ at the samples at every ε
  from 10⁻⁷ down.
- **The rule (the default since CH2.3j).** On Yukawa at ε < 2·10⁻⁸, Auto takes no waves on a level whose ε_l < ε / F, with
  F = 1500 (`WaveFloor::Below`, `AUTO_WAVE_FLOOR_FACTOR`, `AUTO_WAVE_FLOOR_MAX_TOLERANCE`). Batched or Rotation runs there at the
  level's own degree. Real k (ε_l = ε) and complex k never change; `WaveFloor::Kept` is the rule before.
- **The tree within ε** at 10⁻⁸ and 1.5·10⁻⁸ on AVX-512, AVX2 and NEON (§4): 0.31 ε and 0.20 ε at the samples, from 1.26 ε and
  0.84 ε. The worst box stays within the bound (24.4 and 37.3 ε, from 20.5 and 13.7 ε; κD = 1000 lies outside the gated range).
- **Everything else unchanged.** CH2.3i's set, the trees between F's fit points (κD 500, 700) and the default leaves: K2-SAME.
- **F = 100 refuted** (§3, Kathleen 694095). Read from the first census, it changed every sparse W1 tree (28 of 32 cases, both
  densities). The samples improved, but every point and the worst box got worse (W1@4 at κD = 1000: box 4.4 → 91.8 ε) at 1.2–2.7×
  the evaluation. The second census (§2) puts the only level that needs it 2× below every other wave level, so F = 1500.
- **Complex k: a limit of the defaults** (§5). On W1@2 at kD = 30 + 1000i and 10⁻⁸, RCR at the levels' degrees meets the samples
  (0.037 ε, from 3.14 ε) but is worse over every point (4.13 ε against the waves' 2.75 ε) and in the worst box (444 ε against
  53 ε). Neither M2L meets ε on every point there, so complex k keeps its waves. A tighter quadrature is the follow-up (CH6.1j).

## 1. Setup

- The trees: `helmholtz_boxes --workload w1:100000 --leaf-size n` (W1's sphere at a fixed N), `w3:100000`, and W4's Plummer and
  clusters at 10⁵, at 2 and 4 points per leaf (CH2.3i's set) and the default leaves. Yukawa runs as `--kd 0 --kim κD`.
- The band: ε = 2·10⁻⁸ (its edge, where the default is Kept's by construction), 1.5·10⁻⁸ and 10⁻⁸. At ε ≥ 2·10⁻⁸ every output
  is the rule before's bit for bit (`below_range` reads no level there; the unit test `levels_near_the_waves_floor_take_no_waves`,
  `check_wave_floor` at 10⁻⁷).
- Reading of the pass (fixed in the plan before the Kathleen runs): ∇φ (and φ) at most ε at the samples and the worst box at most
  100 ε, the box gated at κD ≤ 500 and reported above. "None" for a tree: the same degrees and every printed error under both
  settings.

## 2. The censuses (the M6, accuracy only)

`helmholtz_accuracy --settings defaults --levels` with the new last column of "M2L per level", the degree rule's ε_l before the
waves' floor (`Row::term_tolerances`), at 10⁻⁸ (and 10⁻⁷), under Kept. t = ε_l / ε does not depend on ε.

**First census** (the default and 16 points per leaf, the misses):

| tree | κD | wave levels | smallest t | ∇φ / ε at the samples (10⁻⁸) |
| --- | ---: | --- | ---: | ---: |
| W1@2 (miss) | 1000 | 5, 6, 7 | 4.5·10⁻⁴ (level 7; 6: 8.9·10⁻⁴, 5: 3.45·10⁻³) | 1.26 |
| W1@2, complex 30 + 1000i (miss) | – | 6, 7 | 3.9·10⁻³ | 3.14 |
| W1, W3 default leaves; W1@16 | 30–1000 | 2–5 | 0.017 (W1@16 at 300, level 5) | ≤ 0.010 |
| W1 default leaves, complex 100 + {10, 100, 1000}i | – | 2–4 | 0.021 | ≤ 0.022 |

The first reading took F = 100 (1 / t between 58 and 129).

**Second census** (after §3; CH2.3i's sparse W1 trees and W4 at κD = 1000):

| tree | κD | smallest t (level) | ∇φ / ε at the samples |
| --- | ---: | --- | ---: |
| W1@2 | 30 | 7.8·10⁻³ (7) | 0.014 |
| W1@2 | 100 | 2.5·10⁻³ (7) | 0.012 |
| W1@2 | 300 | 9.4·10⁻⁴ (7) | 0.188 |
| W1@2 | 1000 | **4.5·10⁻⁴ (7)** | **1.260** |
| W1@4 | 30 | 1.9·10⁻² (6) | 0.003 |
| W1@4 | 100 | 6.4·10⁻³ (6) | 0.010 |
| W1@4 | 300 | 2.8·10⁻³ (6) | 0.103 |
| W1@4 | 1000 | 2.2·10⁻³ (6) | 0.305 |
| W4 Plummer | 1000 | 8.9·10⁻³ (6) | 0.000 |
| W4 clusters | 1000 | 5.6·10⁻³ (7) | 0.001 |

Only the miss's level 7 lies below 9.4·10⁻⁴; CH2.3i's level study put 96 % of its error there (CH2.3i §2). F = 1500
(1 / F = 6.7·10⁻⁴, near the geometric mean of 4.5 and 9.4·10⁻⁴) leaves out that level alone among the measured trees.

## 3. The first rule, F = 100 (Kathleen 694095, node-c11a-001)

`ch2-3j-tables.py compare <k1> verify` (and `dense`, `avx2`). The miss is fixed: at 10⁻⁸ it reads 0.0018 ε at the samples (kept
1.26 ε) on AVX-512 and AVX2. But 30 of CH2.3i's 96 runs changed, every sparse W1 tree at every κD, and 4 of the 48 default-leaf
runs (W4's Plummer and clusters at κD = 1000):

| case (constant density) | ε | samples, default / kept | every point | worst box | evaluate, default / kept |
| --- | --- | ---: | ---: | ---: | ---: |
| W1@2, κD 30 | 10⁻⁸ | 0.0011 / 0.0143 | 0.045 / 0.014 | 5.2 / 0.2 | 1.35 |
| W1@2, κD 300 | 10⁻⁸ | 0.0005 / 0.1880 | 0.062 / 0.186 | 8.2 / 2.5 | 1.62 |
| W1@4, κD 300 | 10⁻⁸ | 0.0017 / 0.1030 | 0.151 / 0.107 | 26.3 / 1.4 | 1.95 |
| W1@4, κD 1000 | 10⁻⁸ | 0.0038 / 0.3050 | 0.617 / 0.274 | 91.8 / 4.4 | 2.52 |
| W1@2, κD 1000 (the miss) | 10⁻⁸ | 0.0018 / 1.2600 | 0.379 / 1.070 | 44.7 / 20.5 | 1.84 |

Every changed run stayed within ε at the samples and the bound in the box, but on trees that met ε before the rule bought a wider
box (up to 26×) for 1.2–2.7× the evaluation (one launch each, reported). The cause of the wider box was not isolated: at κD = 1000
it matches §5's precision loss of RCR under damping, but at κD = 30 the levels' κ a lies below 1 and the box still rose (0.2 →
5.2 ε); the V rule also converts more pairs to P2P once a level runs RCR (level 7's V pairs 1,156,889 → 606,270 on the miss).
Either way F = 100 is refuted on the measures, and the second census (§2) sets F = 1500.

## 4. The rule, F = 1500 (Kathleen 694100)

K2-TABLES

## 5. Complex k: the waves kept (the M6)

W1@2 at kD = 30 + 1000i, the constant density, under a build that left complex k's levels 6–7 off the waves (the first form of the
rule, before it was restricted to Yukawa; `~/projects/fmm-archive/m6/ch2-3j/miss/c-*`, `c8-*`, `c8n-*`):

| ε | setting | samples | every point | worst box | boxes > ε (φ, ∇φ) |
| --- | --- | ---: | ---: | ---: | --- |
| 10⁻⁸ | waves on 6–7 (kept) | 3.14 | 2.75 | 52.9 | 0, 26120 |
| 10⁻⁸ | RCR on 6–7 | 0.037 | 4.13 | 444.2 | 4, 199 |
| 10⁻⁸, near rules off | waves on 6–7 | 3.94 | 3.80 | 174.9 | 0, 36406 |
| 10⁻⁸, near rules off | RCR on 6–7 | 0.088 | 9.99 | 2094.5 | 6, 244 |
| 3·10⁻⁸ | waves (both) | 1.04 | 0.93 | 33.8 | 0, 7940 |

RCR's error concentrates in a few boxes on the deep faces (its RMS ∇φ there 10–15 ε against the waves' about 5 ε): at Im k a
≈ 6.8 its series cancels and loses precision where the damped field is small, which the waves' exponential form does not. So
neither M2L meets ε over every point at 10⁻⁸ there, and a rule that trades the samples for every point is not taken: complex k
keeps its waves at their floor. The miss (3.14 ε at 10⁻⁸, 1.04 ε at 3·10⁻⁸; |k|D = 1000, outside the box's gated range but
inside the samples') is a limit of the defaults. Its remedy is a tighter quadrature below 10⁻⁸ (iprec 4, beyond FMM3D's tables):
CH6.1j, off the list.

## 6. Not covered

- **The f64 range.** A level the rule takes off the waves enters the RCR tables' range check (`Kernel::range` skips wave levels
  only). On the levels it reads (κ a ≤ 4, below pruning's reach) the check passed in every run here; a more strongly damped
  sparse tree that builds under Kept could in principle be refused under the default (`RangeError`, before any table), never
  return a wrong value.
- **Complex k** (§5), and real k (unchanged by construction).
- **Several ranks.** The rule reads agreed inputs (ε_l from the degree rule's all-reduced tree shape); `check_wave_floor` holds 2
  and 4 ranks to the one-rank FMM bit for bit. No Kathleen run used several ranks.

## 7. Checks

- The M6: `cargo fmt --check`; `cargo clippy` (default, `--examples`, `--workspace --all-targets`) with `-D warnings`; `cargo doc`
  with `-D warnings`; `cargo test` and `cargo test --workspace` at opt-level 1 (`target/opt1`); the Helmholtz MPI executables at 2
  and 4 ranks (`run-mpi-tests.sh`): all passed. `helmholtz_yukawa` after F = 1500's test change at 1, 2 and 4 ranks (opt-level
  1): 130, 121, 109 s, passed. `repo-checks.py`; `bash -n` of the runs script; the tables script's `selftest`.
- Laplace: not touched (the Helmholtz operator, builder and harness).
