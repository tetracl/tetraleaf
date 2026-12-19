# Helmholtz CH2.3k: CH2.3i's factor on volume trees, and complex k on sparse trees

Task plan: `docs/helmholtz/tasks/CH2.3k.md`. Branch `tbetcke/h-ch2-3k`. Runs:
- the M6: accuracy and tree counts only, nothing timed (the census, one cause run);
- Kathleen job 694024 (node-c11a-008, 1 rank × 40 threads, AVX-512; `tools/helmholtz/tasks/ch2-3k-runs.sh complex`, on
  `main`'s code);
- Kathleen job 694028 (node-c11a-001, the same; `ch2-3k-runs.sh verify`, the branch's default).

Tables by `tools/helmholtz/tasks/ch2-3k-tables.py`. Raw outputs: `~/projects/fmm-archive/m6/ch2-3k/` and
`~/projects/fmm-archive/kathleen/ch2-3k/k1`, `k2`.

Every error below is `helmholtz_boxes`' (the reference at every point, N = 10⁵ ≤ `--full-max`): ∇φ's relative ℓ2 at §9.1's
1,000 samples over ε, and the worst box of ∇φ (the largest error at one of a deepest-level box's targets over the
reference's RMS) over ε. Every launch ran `--m2l defaults --pruning default` with real charges (every setting the library's).

## 0. Summary

- **The volume test (the default since CH2.3k).** CH2.3i's factor on Yukawa's term, max(1, 3.3/n̄)^{2.5}, now applies only to
  trees read as surfaces.
  - The count: the occupied boxes per level M_l, counted exactly over the ranks (an exclusive scan and an all-reduce of
    integers in the build), and their growth g = M_l / M_{l−1} at the deepest level l ≥ 3 whose occupied boxes hold at least
    4 points on average (`TreeShape`, `HelmholtzReport::tree_shape`).
  - The rule: a tree with g ≥ g_c = 6 is read as a volume and keeps the term as fitted (`CH2_3K_SPARSE`, in
    `DegreeRule::CALIBRATED`). A tree with g < 6, or with no level that full, keeps CH2.3i's factor.
  - What does not change: every tree with n̄ ≥ 3.3 (the defaults' leaves, every calibration tree) keeps its degrees and bits;
    CH2.3i's rule stays as `DegreeRule::CH2_3I`.
- **The census** (§2) placed g_c before any accuracy run: sparse surfaces grow 3.70–4.73 per level (W1, W2, W4's clusters),
  sparse volumes 7.98–8.00 (W3, the grid).
- **The verification** (§3) is CH2.3i's 64 launches under the new default: W1 and W3 at 10⁵ with 2 and 4 points per leaf,
  κD 30–1000, both densities, D1's six ε.
  - Every W3 run has the degrees and every printed error of CH2.3i's `before` (96 of 96), so W3's sparse trees again cost what
    they cost before CH2.3i (CH2.3i measured that cost as 1.33–1.64×, at most 6.1×).
  - Every W1 run has CH2.3i's `verify` (96 of 96).
  - So CH2.3i's results stand: within ε and the bound but for its stated 10⁻⁸ limit.
- **Complex k on sparse W1 trees** (§4): W1 at 10⁵ with 2 and 4 points per leaf, the constant density, CH5.4b2's ends and
  CH5.1b's grid (35 pairs of Re kD and Im kD), six ε, 420 runs.
  - Within the gated range (|k|D ≤ 500): ∇φ at most 0.78 ε at the samples, every worst box at most 30.0 ε.
  - Above it: one run above ε, W1@2 at kD = 30 + 1000i and 10⁻⁸ (3.14 ε), and boxes up to 105.9 ε (W1@2, Im kD = 1000,
    10⁻³; reported).
  - The 10⁻⁸ miss is the exponential M2L's floor, CH2.3j's mechanism: ∇φ stays at 3.2·10⁻⁸ for every ε from 10⁻⁵ to 10⁻⁸,
    levels 6 and 7 run the waves, and Rotation at the same degrees gives 0.088 ε. It is stated as a limit of the defaults and
    added to CH2.3j.
  - Complex k needs no factor: no gated case misses.

## 1. The volume test

n̄, the mean source points per occupied leaf, does not tell a surface from a volume: W1@2 has 1.31, W3@2 1.22 (CH2.3i §1). The
scale that does lies above the leaves, where the boxes are well filled. There the occupied boxes multiply by about 2^d per
level: d = 2 on a surface, 3 in a volume.

- **The count** (`fmm/build.rs`, `tree_shape`):
  - Each rank sorts its leaves holding a source by key and counts, per level, the distinct ancestors and the points of the
    leaves at or below that level.
  - The ranks hold consecutive key ranges, so a box shared by several ranks is the first ancestor of each later sharer. An
    exclusive max-scan of each level's last ancestor lets only the first sharer count it.
  - One all-reduce sums the counts.
  - So the counts are the tree's on any number of ranks and any partition (constraints 2, 9). `check_sparse_leaves` holds them
    equal to the one-rank FMM's at 1, 2 and 4 ranks.
- **The growth** (`TreeShape::of_counts`) is read at the deepest level l ≥ 3 with S_l ≥ 4 M_l (`WELL_FILLED`): at an
  average of 4 points per box, an empty box in a uniform volume is a 2 % accident.
  - Above level 3 a body that spans the cube fills nearly every box (a sphere fills 56 of level 2's 64), so a small surface
    would grow there as a volume does. This was the self-review's finding.
  - A tree that does not fill level 3 has no growth and keeps the factor: W1 and W3 at 300 and 10³ points (§2).
- **The rule** (`SparseLeaves::volume_growth`, `factor_on`): the factor is 1 at g ≥ g_c. Otherwise it is CH2.3i's
  max(1, n_c/n̄)^β.

## 2. The census (the M6, `ch2-3k-runs.sh census`)

`helmholtz_accuracy` (its "Leaves" table's last column, `Row::tree_growth`), Yukawa at κD = 300, ε = 10⁻³. The trees below 10⁴
points were run again after the level-3 guard; the trees at 10⁴ and 10⁵ read level 3 or deeper either way.

| tree | N per occupied leaf | growth |
| --- | ---: | ---: |
| W1 at 10⁵, 2 / 4 / 16 per leaf | 1.3 / 1.9 / 6.4 | 3.70 / 3.70 / 3.12 |
| W1 at 10⁴ / 3·10³, 2 per leaf | 1.2 / 1.1 | 4.06 / 4.73 |
| W1 at 10³ / 300, 2 per leaf | 1.3 / 1.3 | – / – |
| W2 at n = 10⁵, 2 / 4 / 16 per leaf | 1.3 / 1.8 / 5.5 | 3.71 / 3.71 / 2.51 |
| W4 clusters at 10⁵, 2 / 4 / 16 per leaf | 1.2 / 1.7 / 5.1 | 4.77 / 3.40 / 2.39 |
| W4 Plummer at 10⁵, 2 / 4 / 16 per leaf | 1.2 / 1.7 / 4.9 | 2.02 / 1.99 / 1.15 |
| W3 at 10⁵, 2 / 4 / 16 per leaf | 1.2 / 1.9 / 3.3 | 8.00 / 8.00 / 8.00 |
| W3 at 10⁴ / 3·10³, 2 per leaf | 1.2 / 1.2 | 8.00 / 7.98 |
| W3 at 10³ / 300, 2 per leaf | 1.3 / 1.3 | – / – |
| grid 46³, 2 per leaf / default | 1.2 / 24.1 | 8.00 / 7.88 |
| default leaves (128): W1, W2, W4 clusters, W4 Plummer, W3 | 30.1, 38.3, 33.8, 31.5, 24.4 | 2.22, 0.34, 0.10, 1.10, 8.00 |

- g_c = 6 lies between the largest surface (4.77) and the smallest volume (7.98), as the plan fixed it before the runs.
- Trees with the default leaves read growths below 2 where their deepest well-filled level is the leaves': deeper levels
  hold only the refined boxes. That is harmless, since at n̄ ≥ 3.3 the factor is 1 whatever the growth.
- Plummer reads 2 (a concentrated distribution) and keeps the factor.
- W3 with the default leaves was run twice: the first launch's table was split by Open MPI 5's stderr splice.

## 3. The verification (Kathleen 694028)

`python3 tools/helmholtz/tasks/ch2-3k-tables.py same <k2's W3 launches> verify <CH2.3i's k1> before` (and W1 against
`verify`):

| launches | against | runs | degrees the same | degrees and every printed error the same |
| --- | --- | ---: | ---: | ---: |
| W3 at 2, 4 per leaf, κD 30–1000, both densities | CH2.3i's `before` (the rule before CH2.3i) | 96 | 96 | 96 |
| W1 at 2, 4 per leaf, κD 30–1000, both densities | CH2.3i's `verify` (CH2.3i's default) | 96 | 96 | 96 |

- CH2.3i's errors stand for every launch (its §4): W3 at most 0.006 ε at the samples and 0.3 ε in the box; W1 within ε and the
  bound (≤ 59.7 ε) but W1@2 at κD = 1000 and 10⁻⁸ (1.26 ε), the limit CH2.3j owns.
- The launch was built before the level-3 guard. The guard does not move these trees, whose growth is read at levels 4 to 7.
- The cost (one launch each, different nodes; reported, not a decision):
  - W3's evaluation 0.66× (2 per leaf) and 0.74× (4 per leaf) of CH2.3i's (geometric means; down to 0.21× where CH2.3i passed
    Batched's ceiling);
  - 1.09× and 0.98× of the rule before CH2.3i, at the same degrees (between nodes and launches).

## 4. Complex k on sparse trees (Kathleen 694024)

`python3 tools/helmholtz/tasks/ch2-3k-tables.py errors <k1> complex`. W1 at 10⁵ with 2 and 4 points per leaf, the constant
density, at each (Re kD, Im kD) of CH5.4b2's ends and CH5.1b's grid. Group D §4 ran these at 16 points per leaf and the default
leaves, at most 0.751 ε and 62 ε. ∇φ at the samples over ε / the worst box over ε, the damped rows (the rest are lower):

| launch | 10⁻³ | 10⁻⁴ | 10⁻⁵ | 10⁻⁶ | 10⁻⁷ | 10⁻⁸ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| W1@2, 30 + 500i | 0.386 / 28.6 | 0.361 / 33.1 | 0.000 / 0.1 | 0.004 / 0.6 | 0.043 / 6.4 | 0.397 / 7.5 |
| W1@2, 30 + 1000i | 0.639 / 99.6 | 0.553 / 44.0 | 0.003 / 0.2 | 0.032 / 6.8 | 0.321 / 24.9 | **3.140** / 52.9 |
| W1@2, 100 + 1000i | 0.633 / 92.8 | 0.552 / 43.9 | 0.001 / 0.3 | 0.011 / 6.8 | 0.105 / 26.5 | 0.959 / 45.6 |
| W1@2, 500 + 1000i | 0.757 / 105.9 | 0.591 / 46.1 | 0.000 / 0.2 | 0.004 / 2.5 | 0.035 / 24.9 | 0.109 / 62.0 |
| W1@4, 30 + 1000i | 0.014 / 2.6 | 0.039 / 33.1 | 0.000 / 0.0 | 0.002 / 0.1 | 0.021 / 21.6 | 0.206 / 45.0 |
| W1@4, 500 + 1000i | 0.007 / 0.9 | 0.034 / 25.9 | 0.000 / 0.0 | 0.001 / 0.1 | 0.015 / 17.4 | 0.108 / 62.0 |

- **In the gated range** (|k|D ≤ 500, §9.1's box bound): the worst sample 0.776 ε (W1@2 at 300 + 1i, 10⁻⁵), the worst box 30.0 ε
  (W1@4 at 400 + 1i, 10⁻⁶).
- **Above it** (Im kD 500 and 1000, |k|D ≥ 500.9; reported):
  - The box reaches 105.9 ε (W1@2 at 500 + 1000i, 10⁻³), as Yukawa's W1@2 at κD = 1000 did before CH2.3i's factor (106 ε,
    CH2.3i §4).
  - One run is above ε at the samples: W1@2 at 30 + 1000i and 10⁻⁸, 3.14 ε.
- **That miss is the waves' floor.**
  - Under the defaults ∇φ at the samples is 3.21·10⁻⁸ at ε = 10⁻⁵, 10⁻⁶ and 10⁻⁷ and 3.14·10⁻⁸ at 10⁻⁸, with levels 6 and 7
    (k a 0.41 and 0.20) on the waves. The complex term's ε_l = ε / min(e^{Im kD}, |k|D/2) lies below the waves' tolerance
    floor (`RESOLVING_MIN_TOLERANCE`, 10⁻⁸) there.
  - `--m2l rotation` at the same degrees gives 8.8·10⁻¹⁰ (0.088 ε) at 10⁻⁸ (the M6, `cause/w1-n2-30-1000.md`; the harness's
    Rotation with its near rules off, so only its samples are read).
  - So this is CH2.3j's mechanism (Yukawa's W1@2 at κD = 1000, 1.26 ε). It is stated as a limit of the defaults, and CH2.3j's
    line gains complex k.
- **No factor for complex k.** No gated case misses. The boxes above 100 ε lie at |k|D ≥ 1000, where §9.1 reports the bound
  without gating it. A factor on complex k's term would re-open group D's A23 reading for a range §9.1 does not gate.

## 5. Not covered

- The volume test's verification ran on AVX-512 only. The test reads no machine input, and the degrees of every tree are
  those of a rule verified before (W3 at CH2.3i's `before`, W1 at CH2.3i's `verify`), so the other classes are as their earlier
  runs left them.
- Complex k with random charges on sparse trees was not run: its term serves the constant density's field norm, and random
  charges never needed a term (group D §4).
- Several ranks: no Kathleen run used several. The counts are held rank-invariant by `check_sparse_leaves` at 2 and 4 ranks
  (and CI's 2 and 4 ranks).

## 6. Checks

- The M6, all passed:
  - `cargo fmt --check`; `cargo clippy --workspace --all-targets -D warnings`; `cargo doc` with `-D warnings`;
  - `cargo test --workspace` at opt-level 1 (`target/opt1`; 93 suites);
  - after the level-3 guard: Clippy, the docs, tetraleaf-exec's `helmholtz` tests (201) and tetraleaf-validate's library tests
    (85) again;
  - `helmholtz_yukawa` at 1, 2 and 4 ranks (`run-mpi-tests.sh`, opt-level 1): 127, 126 and 111 s after the guard (191, 137 and
    157 s before it, beside other work).
  - `check_sparse_leaves`:
    - the sphere at κD = 300: n̄ 1.27, growth 3.41, degrees [0, 0, 17, 23, 27, 29, 30, 30] (CH2.3h's [0, 0, 15, 18, 21, 23, 24,
      24]);
    - the cube of 3,000 points: n̄ 1.25, growth 7.98, CH2.3h's degrees [0, 0, 15, 18, 21, 23, 24] and output bit for bit (CH2.3i's
      [0, 0, 17, 23, 27, 29, 30]).
- `repo-checks.py`; `bash -n` of the runs script; the tables script's `selftest`.
- Laplace: not touched (the Helmholtz degree rule, build and report, and the harness).
