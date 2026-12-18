# Helmholtz CH2.3c: θ_D calibrated, and pruning by default

Task: docs/helmholtz/tasks/CH2.3c.md (roadmap CH2.3c, item 15 of the priority list; proposal §10
CH2.3, §5.5 "Pruning", §9.1). The rule is CH2.3a's (`tetraleaf_exec::helmholtz::pruning`): level l
is pruned when e^{−κ(w_l − w_leaf)} · w_leaf / w_l ≤ θ_D ε, w_leaf the width of the coarsest
occupied leaf level agreed over the ranks; levels 0..n go, and since levels 0 and 1 have no V pairs
the output changes only from n ≥ 3. Raw outputs are in `~/projects/fmm-archive/kathleen/runs/ch2-3c/`
(`theta`, `large`, `deep`, `boxes`, `time`, `ranks`, `transition-small`, `transition-large`); the launches come from
`tools/helmholtz/tasks/ch2-3c-runs.sh`, the tables from `tools/helmholtz/tasks/ch2-3c-tables.py`.

## 0. Summary

- **θ_D = 0.01, the default (§2.2).** The largest θ_D that passes every case is 0.1, but on the
  transition at 10⁶ it spends up to 0.083 ε of its 0.1 ε budget (§2.1). 0.01 passes the same 1,128
  cases and 96 box runs, adds at most 0.0043 ε to an error, and prunes the same levels as 0.1 in
  1,004 of the cases. The user on #285, 2026-11-30: "Switch to 0.01 as recommended".
- **0.1 is the largest passing θ_D.** It is the largest θ_D of the grid (10⁻⁴ … 10) under which every case passes: within
  ε wherever the run with pruning off is, and each error (φ and ∇φ) at most the larger of 1.1× the
  off run's and the off run's + 0.1 ε, error by error (an error above ε with pruning off may grow by
  at most 1.1×). On 840 cases (W1, W3 and W4's sphere, Plummer sphere and
  clusters at 10⁵, W3 at 10⁶, and three deeper trees; κD = 10⁻² … 10³; the six ε of D1; the constant
  density and random charges) the worst ratio at θ_D = 0.1 is 1.010× (§2). θ_D = 1 fails three
  constant-density cases (22× the off run's error at worst), θ_D = 10 ten (three of them random
  charges), all at κD = 30.
  "Passing" is the rule's: the constant density's 11 cases above ε with pruning off stay above it
  (CH2.3d's), and there pruning may add at most 1.1×.
- **The transition at θ_D = 0.1 (the self-review's finding; §2.1): passes.** Every
  failure at θ_D = 1 prunes level 2 (n = 3) at κD = 30, 10⁻³, where κ w_leaf is of order one (1.9 on
  W3 at 10⁶) and the constant density's far field adds coherently: the regime the plan's estimate
  named (the far field beyond w about e^{−κw}(1 + κw) of the whole, up to ~100× the rule's ratio). At
  θ_D = 0.1 no case at κD ≤ 30 prunes a level with V pairs, and the grid's next κD is 100, where the
  rule is conservative. The rule prunes level 2 at θ_D = 0.1, 10⁻³ from κD ≈ 33 on the trees with
  leaves on level 5, where the far field it drops (independent of the tree) is about what failed at
  θ_D = 1 and κD = 30. So whether 0.1 holds there, or the rule's form must change (§5.5, a question
  for sign-off), is decided by the stage `transition`: κD = 35, 40, 50, 60, 70, 80 on W3 at 10⁶ with
  32 and 8 points per leaf and W1 and W3 at 10⁵ with 16, both densities, six ε, θ_D = 10⁻³ … 1
  (Kathleen jobs 677675 and 677676). On the 10⁵ trees (677676) θ_D = 0.1 passes all 144 cases, 26 of
  them pruning level 2 at κD 35–80 (worst ratio 1.40×, on φ at 0.013 ε); θ_D = 1 fails two. On W3
  at 10⁶ (677675) θ_D = 0.1 passes all 144 cases too, 37 of them pruning level 2 or more; θ_D = 1
  fails 13 (11 constant, 2 random). Here pruning at 0.1 does add error: on the constant density up to
  6.6× the off run's φ (W3 at 10⁶, 8 points per leaf, κD = 50, 10⁻⁵: φ 0.011 ε → 0.071 ε), at most
  0.083 ε added to an error and no error above 0.11 ε, inside the rule's 0.1 ε allowance but with
  less margin than the 840 cases' 1.010× suggested. The coherent far field near κ w_leaf ≈ 1–2 is
  where §5.5's form is least conservative, as the plan's estimate said.
- **The box measure unchanged.** 384 runs of `helmholtz_boxes` (W1 and W3 at 10⁵, κD = 30 … 1000,
  both densities, six ε, θ_D = 10⁻³ … 1): the worst box is the off run's in every row (1.000×), §9.1's
  sampled errors at most 1.008× (§3). Weak evidence for the transition: these default trees prune at
  most level 1 (no V pairs) at κD = 30 under every θ_D of the run.
- **What pruning gains: little on these cases, at no cost.** On W1 and W3 at 10⁶ at θ_D = 0.01 (1 × 40,
  one setting per launch) the build is 0.99–1.01× the off run's, the evaluation 0.83–1.02× (gains of
  4–17 % on W1 and 4–7 % on W3 at κD = 300–1000 and ε ≤ 10⁻⁶, but 1.02× on W3 at κD = 300, 10⁻⁶; the
  rest within Kathleen's run-order drift), the peak memory within 2 %, φ and ∇φ 1.000× (§4). At 0.1
  the same stage gave 0.91–1.11×. The pruned levels are the tree's coarse ones and hold few boxes.
- **The pruned levels' M2M and L2L tables cost nothing worth removing:** 0.006–0.93 MB, and a share of
  the tables' thread-seconds of at most 0.19 (of a table build that is a few hundredths of the
  build's second). They stay built; `select_tables` is unchanged.
- **The exchanges' zeros.** At 40 ranks × 1 thread on W3 at 10⁶, 10⁻⁶, 8 % (κD = 100) and 33 %
  (κD = 300, 1000) of the multipoles the V and W rows read from other ranks lie on pruned levels and
  are zeros (§5). Removing them is `tetraleaf-plan`'s interface: a later task (question 3). 4 × 10
  checksums equal the 1 × 40 ones, off and pruned.
- **Pruning is the default on Yukawa with a tolerance** (`Pruning::default()` =
  `Threshold(DEFAULT_PRUNING_THRESHOLD)`, 0.01). Real and complex k and named degrees prune nothing.
- **G3.** RCR's loss under strong damping (κD = 100, the far chain at |t| = 3w) is below 10⁻³ ε of
  the near chain's output at ε = 10⁻⁶ and 10⁻¹⁰, and wherever the rule prunes the far chain's level
  its relative loss is within θ_D ε (`yukawa_strong_damping_loss_is_pruned`, §6).
- **Found beside pruning (not caused by it).** With pruning off, W1's constant density misses ε on
  ∇φ on the deeper tree (16 points per leaf): 1.83 ε at κD = 30, 2.84 ε at κD = 100, 1.68 ε at 300; on
  the default tree 1.01 ε at κD = 30. It is CH2.1c's ∇φ miss (2.6 ε on W1 at 10⁶) at 10⁵, and goes to
  CH2.3d (the degrees on the worst cases) as an Also (§2).

## 1. Setup

- **Machine.** Kathleen, exclusive nodes (2 × 20 Cascade Lake cores, Xeon Gold 6248), `singlenode`,
  slow nodes c11b-004 and c11b-013 excluded. One rank × 40 threads unless named, BLAS threads 1,
  release builds.
  - Jobs 677625 (`theta`), 677623 (`large`, `boxes`), 677626 (`deep`): built
    from 46631582, where pruning is named on every launch (`--pruning off,θ,…`), so the library's
    default then (none) does not enter.
  - Jobs 677657 (`time`) and 677658 (`ranks`): built from 78da8944, THETA = 0.1; repeated at
    THETA = 0.01 as 677681 (`time`) and 677682 (`ranks`), built from 1395a049.
  - Jobs 677676 and 677675 (`transition`, added after the self-review): built from 735c3343, pruning
    named on every launch.
  - Nodes: 677625 node-c11b-037, 677623 node-c11b-015, 677626 node-c11a-079, 677657 node-c11a-094,
    677658 node-c11b-048, 677676 node-c11a-097, 677675 node-c11b-046.
- **Settings.** Yukawa as `--kd 0 --kim κ` (D = 1, so κD = κ), real charges, gradients, §9.1's
  1,000 samples, the library's defaults named as CH2.1b named them (`--m2l auto-pw --diagonal auto
  --diagonal-build interpolated`, the V and W/X rules of the cost model; on Yukawa Auto runs
  Rotation). Accuracy runs share a launch per workload, κD and density (every ε and θ_D in it); times
  run one setting per launch, in the order off, on, on, off (CH4.3b2c's drift), the two of a setting
  averaged.
- **Trees.** `theta`: W1's sphere (`w1:100000`), W3 (`w3:100000`, W4's cube) and W4's sphere, Plummer
  sphere and clusters at 10⁵, the default leaf size. `large`: W3 at 10⁶ (D12's
  case). `deep`: W1 and W3 at 10⁵ with 16 points per leaf and W3 at 10⁶ with 32 (`--leaf-size`),
  where more levels lie above the coarsest leaves and the rule's coherent worst case is
  reached. The constant density with complex charges is not run: Yukawa's complex charges are two
  real vectors on its real path (CH2.1b).

## 2. The calibration

The pass rule (`ch2-3c-tables.py`, `judge`): a case is a tree, κD, density and ε; it passes at θ_D
if it is within ε wherever the off run is, and φ and ∇φ are each at most max(1.1 × off, off +
0.1 ε), error by error; an error above ε with pruning off (the degrees', CH2.3d) passes where
pruning raises it by at most 1.1× (`passes`). A first form judged such a case's two errors together
by the ratio alone, and failed W1's constant density with 16 points per leaf at κD = 35, 10⁻³, where
pruning moved φ from 0.009 ε to 0.0126 ε (1.40×) with ∇φ at 1.24 ε, the off run's, unchanged. The additive term keeps a case far below ε from failing on a ratio no
tolerance sees: it is what lets W3 at 10⁶ with 32 points per leaf pass θ_D = 10 at κD = 100 on the
constant density at 5.26× the off run's error. "pruned (n ≥ 3)" counts the cases where the rule prunes a level with V pairs; "above ε"
counts cases above ε at that θ_D (with pruning off as well, they are not failures of the rule);
"adds more" counts the cases pruning pushes above ε.

| density | θ_D | cases | pruned (n ≥ 3) | above ε | adds more | failing | worst ratio | at |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| constant | 0.0001 | 420 | 108 | 11 | 0 | 0 | 1.010 | w3-1000000-n32, κD 300, 1e-8 (n = 4) |
| constant | 0.001 | 420 | 113 | 11 | 0 | 0 | 1.010 | w3-1000000-n32, κD 300, 1e-8 (n = 4) |
| constant | 0.01 | 420 | 121 | 11 | 0 | 0 | 1.010 | w3-1000000-n32, κD 300, 1e-8 (n = 4) |
| constant | 0.1 | 420 | 127 | 11 | 0 | 0 | 1.010 | w3-1000000-n32, κD 300, 1e-8 (n = 4) |
| constant | 1 | 420 | 137 | 11 | 3 | **3** | 22.121 | w3-1000000, κD 30, 1e-3 (n = 3) |
| constant | 10 | 420 | 146 | 14 | 3 | **7** | 106.522 | w3-1000000, κD 30, 1e-4 (n = 3) |
| random | 0.0001 | 420 | 108 | 0 | 0 | 0 | 1.005 | w3-1000000-n32, κD 1000, 1e-7 (n = 5) |
| random | 0.001 | 420 | 113 | 0 | 0 | 0 | 1.005 | w3-1000000-n32, κD 1000, 1e-7 (n = 5) |
| random | 0.01 | 420 | 121 | 0 | 0 | 0 | 1.008 | w3-100000, κD 100, 1e-3 (n = 3) |
| random | 0.1 | 420 | 127 | 0 | 0 | 0 | 1.008 | w3-100000, κD 100, 1e-3 (n = 3) |
| random | 1 | 420 | 137 | 0 | 0 | 0 | 1.186 | w3-100000-n16, κD 30, 1e-3 (n = 3) |
| random | 10 | 420 | 146 | 0 | 3 | **3** | 3.349 | w3-100000-n16, κD 30, 1e-4 (n = 3) |

The constant density's 11 cases above ε at every θ_D are the off run's (below and §0's last item).
Per case (the largest θ_D of the grid that passes, the levels pruned at 10⁻³ and 10⁻⁸ under
θ_D = 0.1, the worst ratio there, and the off run's largest error over the six ε, φ or ∇φ, in ε):

| tree | density | κD | largest θ_D passing | pruned at 1e-3, 1e-8 | worst ratio there | off: max error / ε |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| w1-100000 | constant | 0.01 | 10 | 0, 0 | 1.000 | 0.142 |
| w1-100000 | constant | 0.1 | 10 | 0, 0 | 1.000 | 0.143 |
| w1-100000 | constant | 1 | 10 | 0, 0 | 1.000 | 0.159 |
| w1-100000 | constant | 3 | 10 | 1, 0 | 1.000 | 0.241 |
| w1-100000 | constant | 10 | 10 | 2, 0 | 1.000 | 0.611 |
| w1-100000 | constant | 30 | 10 | 2, 1 | 1.000 | 1.010 |
| w1-100000 | constant | 100 | 10 | 3, 2 | 1.000 | 0.551 |
| w1-100000 | constant | 300 | 10 | 3, 3 | 1.000 | 0.134 |
| w1-100000 | constant | 1000 | 10 | 3, 3 | 1.000 | 0.000 |
| w1-100000 | random | 0.01 | 10 | 0, 0 | 1.000 | 0.080 |
| w1-100000 | random | 0.1 | 10 | 0, 0 | 1.000 | 0.080 |
| w1-100000 | random | 1 | 10 | 0, 0 | 1.000 | 0.080 |
| w1-100000 | random | 3 | 10 | 1, 0 | 1.000 | 0.080 |
| w1-100000 | random | 10 | 10 | 2, 0 | 1.000 | 0.076 |
| w1-100000 | random | 30 | 10 | 2, 1 | 1.000 | 0.058 |
| w1-100000 | random | 100 | 10 | 3, 2 | 1.000 | 0.023 |
| w1-100000 | random | 300 | 10 | 3, 3 | 1.000 | 0.003 |
| w1-100000 | random | 1000 | 10 | 3, 3 | 1.000 | 0.000 |
| w1-100000-n16 | constant | 1 | 10 | 0, 0 | 1.000 | 0.201 |
| w1-100000-n16 | constant | 3 | 10 | 1, 0 | 1.000 | 0.306 |
| w1-100000-n16 | constant | 10 | 10 | 2, 0 | 1.000 | 0.823 |
| w1-100000-n16 | constant | 30 | 1 | 3, 1 | 3.715 | 1.830 |
| w1-100000-n16 | constant | 100 | 10 | 4, 3 | 1.738 | 2.840 |
| w1-100000-n16 | constant | 300 | 10 | 5, 4 | 1.005 | 1.680 |
| w1-100000-n16 | constant | 1000 | 10 | 5, 5 | 1.000 | 0.029 |
| w1-100000-n16 | random | 1 | 10 | 0, 0 | 1.000 | 0.171 |
| w1-100000-n16 | random | 3 | 10 | 1, 0 | 1.000 | 0.171 |
| w1-100000-n16 | random | 10 | 10 | 2, 0 | 1.000 | 0.169 |
| w1-100000-n16 | random | 30 | 10 | 3, 2 | 2.261 | 0.160 |
| w1-100000-n16 | random | 100 | 10 | 4, 3 | 1.008 | 0.127 |
| w1-100000-n16 | random | 300 | 10 | 5, 4 | 1.000 | 0.033 |
| w1-100000-n16 | random | 1000 | 10 | 5, 5 | 1.000 | 0.000 |
| w3-100000 | constant | 0.01 | 10 | 0, 0 | 1.000 | 0.031 |
| w3-100000 | constant | 0.1 | 10 | 0, 0 | 1.000 | 0.031 |
| w3-100000 | constant | 1 | 10 | 0, 0 | 1.000 | 0.034 |
| w3-100000 | constant | 3 | 10 | 1, 0 | 1.000 | 0.053 |
| w3-100000 | constant | 10 | 10 | 2, 0 | 1.000 | 0.127 |
| w3-100000 | constant | 30 | 10 | 2, 1 | 1.000 | 0.107 |
| w3-100000 | constant | 100 | 10 | 3, 2 | 1.000 | 0.020 |
| w3-100000 | constant | 300 | 10 | 3, 3 | 1.000 | 0.000 |
| w3-100000 | constant | 1000 | 10 | 3, 3 | 1.000 | 0.000 |
| w3-100000 | random | 0.01 | 10 | 0, 0 | 1.000 | 0.139 |
| w3-100000 | random | 0.1 | 10 | 0, 0 | 1.000 | 0.139 |
| w3-100000 | random | 1 | 10 | 0, 0 | 1.000 | 0.139 |
| w3-100000 | random | 3 | 10 | 1, 0 | 1.000 | 0.139 |
| w3-100000 | random | 10 | 10 | 2, 0 | 1.000 | 0.131 |
| w3-100000 | random | 30 | 10 | 2, 1 | 1.000 | 0.129 |
| w3-100000 | random | 100 | 10 | 3, 2 | 1.008 | 0.018 |
| w3-100000 | random | 300 | 10 | 3, 3 | 1.000 | 0.000 |
| w3-100000 | random | 1000 | 10 | 3, 3 | 1.000 | 0.000 |
| w3-100000-n16 | constant | 1 | 10 | 0, 0 | 1.000 | 0.052 |
| w3-100000-n16 | constant | 3 | 10 | 1, 0 | 1.000 | 0.080 |
| w3-100000-n16 | constant | 10 | 10 | 2, 0 | 1.000 | 0.201 |
| w3-100000-n16 | constant | 30 | 0.1 | 2, 1 | 1.000 | 0.223 |
| w3-100000-n16 | constant | 100 | 10 | 4, 3 | 1.053 | 0.169 |
| w3-100000-n16 | constant | 300 | 10 | 4, 4 | 1.000 | 0.026 |
| w3-100000-n16 | constant | 1000 | 10 | 4, 4 | 1.000 | 0.000 |
| w3-100000-n16 | random | 1 | 10 | 0, 0 | 1.000 | 0.270 |
| w3-100000-n16 | random | 3 | 10 | 1, 0 | 1.000 | 0.269 |
| w3-100000-n16 | random | 10 | 10 | 2, 0 | 1.000 | 0.264 |
| w3-100000-n16 | random | 30 | 1 | 3, 1 | 1.186 | 0.230 |
| w3-100000-n16 | random | 100 | 10 | 4, 3 | 1.007 | 0.110 |
| w3-100000-n16 | random | 300 | 10 | 4, 4 | 1.000 | 0.019 |
| w3-100000-n16 | random | 1000 | 10 | 4, 4 | 1.000 | 0.000 |
| w3-1000000 | constant | 30 | 0.1 | 2, 1 | 1.000 | 0.112 |
| w3-1000000 | constant | 100 | 10 | 4, 3 | 1.096 | 0.041 |
| w3-1000000 | constant | 300 | 10 | 4, 4 | 1.009 | 0.009 |
| w3-1000000 | constant | 1000 | 10 | 4, 4 | 1.000 | 0.000 |
| w3-1000000 | random | 30 | 1 | 3, 1 | 1.175 | 0.182 |
| w3-1000000 | random | 100 | 10 | 4, 3 | 1.008 | 0.128 |
| w3-1000000 | random | 300 | 10 | 4, 4 | 1.001 | 0.012 |
| w3-1000000 | random | 1000 | 10 | 4, 4 | 1.000 | 0.000 |
| w3-1000000-n32 | constant | 1 | 10 | 0, 0 | 1.000 | 0.033 |
| w3-1000000-n32 | constant | 3 | 10 | 1, 0 | 1.000 | 0.050 |
| w3-1000000-n32 | constant | 10 | 10 | 2, 0 | 1.000 | 0.124 |
| w3-1000000-n32 | constant | 30 | 0.1 | 2, 1 | 1.000 | 0.125 |
| w3-1000000-n32 | constant | 100 | 10 | 4, 3 | 5.263 | 0.056 |
| w3-1000000-n32 | constant | 300 | 10 | 5, 4 | 1.010 | 0.015 |
| w3-1000000-n32 | constant | 1000 | 10 | 5, 5 | 1.000 | 0.000 |
| w3-1000000-n32 | random | 1 | 10 | 0, 0 | 1.000 | 0.156 |
| w3-1000000-n32 | random | 3 | 10 | 1, 0 | 1.000 | 0.156 |
| w3-1000000-n32 | random | 10 | 10 | 2, 0 | 1.000 | 0.175 |
| w3-1000000-n32 | random | 30 | 1 | 3, 1 | 1.131 | 0.193 |
| w3-1000000-n32 | random | 100 | 10 | 4, 3 | 1.044 | 0.132 |
| w3-1000000-n32 | random | 300 | 10 | 5, 4 | 1.000 | 0.026 |
| w3-1000000-n32 | random | 1000 | 10 | 5, 5 | 1.005 | 0.000 |
| w4-clusters-100000 | constant | 0.01 | 10 | 0, 0 | 1.000 | 0.046 |
| w4-clusters-100000 | constant | 0.1 | 10 | 0, 0 | 1.000 | 0.046 |
| w4-clusters-100000 | constant | 1 | 10 | 0, 0 | 1.000 | 0.046 |
| w4-clusters-100000 | constant | 3 | 10 | 1, 0 | 1.000 | 0.046 |
| w4-clusters-100000 | constant | 10 | 10 | 2, 0 | 1.000 | 0.046 |
| w4-clusters-100000 | constant | 30 | 10 | 3, 1 | 1.000 | 0.050 |
| w4-clusters-100000 | constant | 100 | 10 | 4, 2 | 1.000 | 0.075 |
| w4-clusters-100000 | constant | 300 | 10 | 5, 4 | 1.000 | 0.124 |
| w4-clusters-100000 | constant | 1000 | 10 | 5, 5 | 1.000 | 0.069 |
| w4-clusters-100000 | random | 0.01 | 10 | 0, 0 | 1.000 | 0.199 |
| w4-clusters-100000 | random | 0.1 | 10 | 0, 0 | 1.000 | 0.199 |
| w4-clusters-100000 | random | 1 | 10 | 0, 0 | 1.000 | 0.199 |
| w4-clusters-100000 | random | 3 | 10 | 1, 0 | 1.000 | 0.199 |
| w4-clusters-100000 | random | 10 | 10 | 2, 0 | 1.000 | 0.199 |
| w4-clusters-100000 | random | 30 | 10 | 3, 1 | 1.000 | 0.198 |
| w4-clusters-100000 | random | 100 | 10 | 4, 2 | 1.000 | 0.196 |
| w4-clusters-100000 | random | 300 | 10 | 5, 4 | 1.000 | 0.178 |
| w4-clusters-100000 | random | 1000 | 10 | 5, 5 | 1.000 | 0.090 |
| w4-plummer-100000 | constant | 0.01 | 10 | 0, 0 | 1.000 | 0.050 |
| w4-plummer-100000 | constant | 0.1 | 10 | 0, 0 | 1.000 | 0.050 |
| w4-plummer-100000 | constant | 1 | 10 | 0, 0 | 1.000 | 0.050 |
| w4-plummer-100000 | constant | 3 | 10 | 0, 0 | 1.000 | 0.051 |
| w4-plummer-100000 | constant | 10 | 10 | 1, 0 | 1.000 | 0.056 |
| w4-plummer-100000 | constant | 30 | 10 | 2, 1 | 1.000 | 0.082 |
| w4-plummer-100000 | constant | 100 | 10 | 2, 2 | 1.000 | 0.189 |
| w4-plummer-100000 | constant | 300 | 10 | 2, 2 | 1.000 | 0.199 |
| w4-plummer-100000 | constant | 1000 | 10 | 2, 2 | 1.000 | 0.044 |
| w4-plummer-100000 | random | 0.01 | 10 | 0, 0 | 1.000 | 0.267 |
| w4-plummer-100000 | random | 0.1 | 10 | 0, 0 | 1.000 | 0.267 |
| w4-plummer-100000 | random | 1 | 10 | 0, 0 | 1.000 | 0.267 |
| w4-plummer-100000 | random | 3 | 10 | 0, 0 | 1.000 | 0.267 |
| w4-plummer-100000 | random | 10 | 10 | 1, 0 | 1.000 | 0.267 |
| w4-plummer-100000 | random | 30 | 10 | 2, 1 | 1.000 | 0.267 |
| w4-plummer-100000 | random | 100 | 10 | 2, 2 | 1.000 | 0.261 |
| w4-plummer-100000 | random | 300 | 10 | 2, 2 | 1.000 | 0.217 |
| w4-plummer-100000 | random | 1000 | 10 | 2, 2 | 1.000 | 0.064 |
| w4-sphere-100000 | constant | 0.01 | 10 | 0, 0 | 1.000 | 0.005 |
| w4-sphere-100000 | constant | 0.1 | 10 | 0, 0 | 1.000 | 0.005 |
| w4-sphere-100000 | constant | 1 | 10 | 0, 0 | 1.000 | 0.005 |
| w4-sphere-100000 | constant | 3 | 10 | 1, 0 | 1.000 | 0.005 |
| w4-sphere-100000 | constant | 10 | 10 | 2, 0 | 1.000 | 0.011 |
| w4-sphere-100000 | constant | 30 | 10 | 2, 1 | 1.000 | 0.012 |
| w4-sphere-100000 | constant | 100 | 10 | 3, 2 | 1.000 | 0.003 |
| w4-sphere-100000 | constant | 300 | 10 | 3, 3 | 1.000 | 0.000 |
| w4-sphere-100000 | constant | 1000 | 10 | 3, 3 | 1.000 | 0.000 |
| w4-sphere-100000 | random | 0.01 | 10 | 0, 0 | 1.000 | 0.041 |
| w4-sphere-100000 | random | 0.1 | 10 | 0, 0 | 1.000 | 0.041 |
| w4-sphere-100000 | random | 1 | 10 | 0, 0 | 1.000 | 0.042 |
| w4-sphere-100000 | random | 3 | 10 | 1, 0 | 1.000 | 0.043 |
| w4-sphere-100000 | random | 10 | 10 | 2, 0 | 1.000 | 0.038 |
| w4-sphere-100000 | random | 30 | 10 | 2, 1 | 1.000 | 0.021 |
| w4-sphere-100000 | random | 100 | 10 | 3, 2 | 1.000 | 0.006 |
| w4-sphere-100000 | random | 300 | 10 | 3, 3 | 1.000 | 0.000 |
| w4-sphere-100000 | random | 1000 | 10 | 3, 3 | 1.000 | 0.000 |

Every case where the largest passing θ_D is below 10 has κD = 30: κ w_leaf of order one
(1.9 on W3 at 10⁶ at κD = 30), the transition the plan's estimate names. The off run's misses (W1, constant density, κD = 30 … 300; ∇φ, φ within ε) are the same
under every θ_D and are CH2.3d's.

### 2.1 The transition: κD between 30 and 100

The stage `transition` (added after the self-review): κD = 35, 40, 50, 60, 70, 80, where θ_D = 0.1
first prunes level 2 on the deeper trees, both densities, six ε, θ_D = 10⁻³, 10⁻², 0.1, 1.

W1 and W3 at 10⁵ with 16 points per leaf (job 677676, node-c11a-097, built from 735c3343):

| density | θ_D | cases | pruned (n ≥ 3) | above ε | adds more | failing | worst ratio | at |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| constant | 0.001 | 72 | 9 | 24 | 0 | 0 | 1.000 | w1-100000-n16, κD 35, 1e-3 (n = 2) |
| constant | 0.01 | 72 | 16 | 24 | 0 | 0 | 1.001 | w1-100000-n16, κD 50, 1e-3 (n = 3) |
| constant | 0.1 | 72 | 26 | 24 | 0 | 0 | 1.400 | w1-100000-n16, κD 35, 1e-3 (n = 3) |
| constant | 1 | 72 | 38 | 24 | 0 | **2** | 5.898 | w1-100000-n16, κD 35, 1e-4 (n = 3) |
| random | 0.001 | 72 | 9 | 0 | 0 | 0 | 1.000 | w1-100000-n16, κD 35, 1e-3 (n = 2) |
| random | 0.01 | 72 | 16 | 0 | 0 | 0 | 1.000 | w1-100000-n16, κD 35, 1e-3 (n = 2) |
| random | 0.1 | 72 | 26 | 0 | 0 | 0 | 1.005 | w1-100000-n16, κD 35, 1e-3 (n = 3) |
| random | 1 | 72 | 38 | 0 | 0 | 0 | 1.137 | w1-100000-n16, κD 60, 1e-3 (n = 4) |

| tree | density | κD | largest θ_D passing | pruned at 1e-3, 1e-8 | worst ratio there | off: max error / ε |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| w1-100000-n16 | constant | 35 | 0.1 | 3, 1 | 1.400 | 2.010 |
| w1-100000-n16 | constant | 40 | 1 | 3, 2 | 1.781 | 2.160 |
| w1-100000-n16 | constant | 50 | 1 | 3, 2 | 1.532 | 2.390 |
| w1-100000-n16 | constant | 60 | 0.1 | 3, 2 | 1.002 | 2.550 |
| w1-100000-n16 | constant | 70 | 1 | 4, 2 | 2.143 | 2.640 |
| w1-100000-n16 | constant | 80 | 1 | 4, 3 | 1.656 | 2.690 |
| w1-100000-n16 | random | 35 | 1 | 3, 2 | 1.104 | 0.157 |
| w1-100000-n16 | random | 40 | 1 | 3, 2 | 1.002 | 0.155 |
| w1-100000-n16 | random | 50 | 1 | 3, 2 | 1.007 | 0.151 |
| w1-100000-n16 | random | 60 | 1 | 4, 2 | 1.137 | 0.147 |
| w1-100000-n16 | random | 70 | 1 | 4, 2 | 1.013 | 0.142 |
| w1-100000-n16 | random | 80 | 1 | 4, 3 | 1.000 | 0.137 |
| w3-100000-n16 | constant | 35 | 1 | 3, 1 | 3.630 | 0.222 |
| w3-100000-n16 | constant | 40 | 1 | 3, 2 | 1.280 | 0.220 |
| w3-100000-n16 | constant | 50 | 1 | 3, 2 | 1.025 | 0.214 |
| w3-100000-n16 | constant | 60 | 1 | 3, 2 | 1.003 | 0.206 |
| w3-100000-n16 | constant | 70 | 1 | 3, 2 | 1.002 | 0.198 |
| w3-100000-n16 | constant | 80 | 1 | 3, 2 | 1.009 | 0.189 |
| w3-100000-n16 | random | 35 | 1 | 3, 1 | 1.010 | 0.220 |
| w3-100000-n16 | random | 40 | 1 | 3, 2 | 1.000 | 0.210 |
| w3-100000-n16 | random | 50 | 1 | 3, 2 | 1.000 | 0.189 |
| w3-100000-n16 | random | 60 | 1 | 3, 2 | 1.000 | 0.168 |
| w3-100000-n16 | random | 70 | 1 | 3, 2 | 1.000 | 0.149 |
| w3-100000-n16 | random | 80 | 1 | 3, 2 | 1.002 | 0.130 |

W3 at 10⁶ with 32 and 8 points per leaf (job 677675, node-c11b-046, built from 735c3343; 2 h 48 min):

| density | θ_D | cases | pruned (n ≥ 3) | above ε | adds more | failing | worst ratio | at |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| constant | 0.001 | 72 | 16 | 0 | 0 | 0 | 1.000 | w3-1000000-n32, κD 35, 1e-3 (n = 2) |
| constant | 0.01 | 72 | 25 | 0 | 0 | 0 | 1.565 | w3-1000000-n8, κD 40, 1e-3 (n = 3) |
| constant | 0.1 | 72 | 37 | 0 | 0 | 0 | 6.583 | w3-1000000-n8, κD 50, 1e-5 (n = 3) |
| constant | 1 | 72 | 48 | 0 | 11 | **11** | 113.959 | w3-1000000-n8, κD 40, 1e-5 (n = 3) |
| random | 0.001 | 72 | 16 | 0 | 0 | 0 | 1.000 | w3-1000000-n32, κD 35, 1e-3 (n = 2) |
| random | 0.01 | 72 | 25 | 0 | 0 | 0 | 1.002 | w3-1000000-n8, κD 80, 1e-7 (n = 3) |
| random | 0.1 | 72 | 37 | 0 | 0 | 0 | 1.031 | w3-1000000-n8, κD 70, 1e-3 (n = 4) |
| random | 1 | 72 | 48 | 0 | 2 | **2** | 2.877 | w3-1000000-n8, κD 50, 1e-3 (n = 4) |

| tree | density | κD | largest θ_D passing | pruned at 1e-3, 1e-8 | worst ratio there | off: max error / ε |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| w3-1000000-n32 | constant | 35 | 0.1 | 3, 1 | 5.170 | 0.117 |
| w3-1000000-n32 | constant | 40 | 1 | 3, 2 | 6.285 | 0.109 |
| w3-1000000-n32 | constant | 50 | 1 | 3, 2 | 6.817 | 0.096 |
| w3-1000000-n32 | constant | 60 | 0.1 | 3, 2 | 1.058 | 0.085 |
| w3-1000000-n32 | constant | 70 | 1 | 4, 2 | 5.384 | 0.076 |
| w3-1000000-n32 | constant | 80 | 1 | 4, 3 | 1.770 | 0.068 |
| w3-1000000-n32 | random | 35 | 1 | 3, 2 | 1.226 | 0.190 |
| w3-1000000-n32 | random | 40 | 1 | 3, 2 | 1.021 | 0.186 |
| w3-1000000-n32 | random | 50 | 1 | 3, 2 | 1.008 | 0.178 |
| w3-1000000-n32 | random | 60 | 1 | 4, 2 | 1.267 | 0.175 |
| w3-1000000-n32 | random | 70 | 1 | 4, 2 | 1.032 | 0.168 |
| w3-1000000-n32 | random | 80 | 1 | 4, 3 | 1.007 | 0.158 |
| w3-1000000-n8 | constant | 35 | 0.1 | 3, 1 | 5.149 | 0.119 |
| w3-1000000-n8 | constant | 40 | 0.1 | 3, 2 | 6.136 | 0.112 |
| w3-1000000-n8 | constant | 50 | 0.1 | 3, 2 | 6.583 | 0.099 |
| w3-1000000-n8 | constant | 60 | 0.1 | 3, 2 | 2.122 | 0.089 |
| w3-1000000-n8 | constant | 70 | 0.1 | 4, 2 | 5.246 | 0.081 |
| w3-1000000-n8 | constant | 80 | 0.1 | 4, 3 | 1.779 | 0.074 |
| w3-1000000-n8 | random | 35 | 1 | 3, 2 | 1.197 | 0.192 |
| w3-1000000-n8 | random | 40 | 0.1 | 3, 2 | 1.013 | 0.189 |
| w3-1000000-n8 | random | 50 | 0.1 | 3, 2 | 1.015 | 0.181 |
| w3-1000000-n8 | random | 60 | 1 | 4, 2 | 1.681 | 0.175 |
| w3-1000000-n8 | random | 70 | 1 | 4, 3 | 1.394 | 0.169 |
| w3-1000000-n8 | random | 80 | 1 | 4, 3 | 1.033 | 0.158 |

The runs at θ_D = 0.1 whose error grew by more than 1.1× (all constant density, all on W3 at 10⁶),
each error over ε, off → pruned:

| ratio | tree | κD | ε | levels pruned | φ / ε | ∇φ / ε |
| ---: | --- | ---: | ---: | ---: | --- | --- |
| 6.58 | n8 | 50 | 1e-5 | 3 | 0.0108 → 0.0711 | 0.0615 → 0.0764 |
| 6.14 | n8 | 40 | 1e-4 | 3 | 0.0162 → 0.0994 | 0.0820 → 0.1100 |
| 5.25 | n8 | 70 | 1e-3 | 4 | 0.0098 → 0.0512 | 0.0272 → 0.0330 |
| 5.17 | n32 | 35 | 1e-3 | 3 | 0.0073 → 0.0380 | 0.0405 → 0.0490 |
| 5.15 | n8 | 35 | 1e-3 | 3 | 0.0074 → 0.0380 | 0.0420 → 0.0501 |
| 4.40 | n8 | 70 | 1e-7 | 3 | 0.0090 → 0.0398 | 0.0373 → 0.0420 |
| 2.12 | n8 | 60 | 1e-6 | 3 | 0.0263 → 0.0558 | 0.0889 → 0.0923 |
| 1.78 | n8 | 80 | 1e-8 | 3 | 0.0195 → 0.0347 | 0.0539 → 0.0553 |
| 1.57 | n32 | 40 | 1e-3 | 3 | 0.0076 → 0.0120 | 0.0374 → 0.0375 |
| 1.56 | n8 | 40 | 1e-3 | 3 | 0.0077 → 0.0120 | 0.0391 → 0.0391 |
| 1.55 | n8 | 80 | 1e-3 | 4 | 0.0104 → 0.0161 | 0.0243 → 0.0244 |

So θ_D = 0.1 holds through the transition on both tree depths: the most it adds to an error is
0.083 ε (φ at κD = 40, 10⁻⁴), below the 0.1 ε that θ_D = 0.1 budgets, and the largest error with
pruning is 0.11 ε. The loss lands on φ, the constant density's coherent far field, and is the
rule's budget being spent rather than noise: θ_D = 1 on the same cases adds up to 114× (11 fails).
On these cases θ_D = 0.01 keeps every ratio within 1.57× (§2.2).

### 2.2 The choice: θ_D = 0.01

0.1 passes, but the rule's one-source estimate understates the constant density's coherent far
field near κ w_leaf ≈ 1–2, and §2.1 shows 0.1 spending most of its budget there (0.083 ε of 0.1 ε)
on the two tree depths run. A tree outside the grid (another N, leaf size or distribution) could
spend more than the budget, and the pruning loss adds to the degrees' own error, which W1's
constant density already has above ε with pruning off (CH2.3d). θ_D = 0.01 keeps a factor 10 of
margin to the estimate at almost no cost: a factor 10 in θ_D moves the rule's cut-off distance by
only ln 10/κ, so at high κ the same levels are pruned.

Every accuracy case of §2 and §2.1 (`theta`, `large`, `deep`, `transition`; 564 per density):

| density | θ_D | cases | pruned (n ≥ 3) | above ε | adds more | failing | worst ratio | at |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| constant | 0.01 | 564 | 162 | 35 | 0 | 0 | 1.565 | w3-1000000-n8, κD 40, 1e-3 (n = 3) |
| constant | 0.1 | 564 | 190 | 35 | 0 | 0 | 6.583 | w3-1000000-n8, κD 50, 1e-5 (n = 3) |
| random | 0.01 | 564 | 162 | 0 | 0 | 0 | 1.008 | w3-100000, κD 100, 1e-3 (n = 3) |
| random | 0.1 | 564 | 190 | 0 | 0 | 0 | 1.031 | w3-1000000-n8, κD 70, 1e-3 (n = 4) |

The levels 0.01 prunes against 0.1's, by κD (both densities):

| κD | cases | same levels | fewer levels with V pairs (n ≥ 3 at 0.1) | most added at 0.01 |
| --- | ---: | ---: | ---: | ---: |
| ≤ 30 | 516 | 484 | 0 | 0.0000 ε |
| 35–80 | 288 | 224 | 48 | 0.0043 ε |
| ≥ 100 | 324 | 296 | 28 | 0.0001 ε |

At κD ≤ 30 the cases that differ differ below level 2 (no V pairs), so the output is the same. At
κD ≥ 100 each case that differs prunes one level fewer at one ε (W3 at 10⁶ on the default tree:
10⁻⁷, not one of §4's timed ε). The box measure at 0.01: 96 runs, the worst box 1.000× and §9.1's
errors at most 1.008× the off run's (§3).

## 3. The box measure

`helmholtz_boxes --m2l defaults` on W1 and W3 at 10⁵ (the full reference), κD = 30, 100, 300, 1000,
both densities, the six ε, θ_D = 10⁻³, 10⁻², 0.1, 1 against off: 384 pruned runs. The worst box and
§9.1's sampled errors, each as a ratio to the off run's:

| θ_D | runs | worst box ÷ off, at most | §9.1 ÷ off, at most | above 100 ε |
| ---: | ---: | ---: | ---: | --- |
| 10⁻³ | 96 | 1.000 | 1.000 | 1 (also off) |
| 10⁻² | 96 | 1.000 | 1.008 | 1 (also off) |
| 0.1 | 96 | 1.000 | 1.008 | 1 (also off) |
| 1 | 96 | 1.000 | 1.008 | 1 (also off) |

The one row above §9.1's 100 ε bound is W1's constant density at κD = 100, 10⁻⁸: the worst box's ∇φ
134 ε, the same with pruning off (CH2.3d's, with §2's misses). The full table is
`ch2-3c-tables.py boxes` on `boxes/`.

## 4. Time and memory

W1 and W3 at 10⁶, 1 × 40, two evaluations per run, `--levels`; off and θ_D = 0.01 (job 677681,
node-c11b-046), each the mean of its two launches. "pruned tables" are the M2M and L2L tables of the
pruned levels (bytes, and their thread-seconds over all tables' thread-seconds). The same stage at
θ_D = 0.1 (job 677657, node-c11a-094) gave build 0.99–1.01×, evaluation 0.91–1.11×, peak memory
within 1.2 % and the same pruned tables at most (0.006–0.93 MB); the evaluation ratios of the two
jobs differ by more than their pruning does (one level fewer at 0.01 on six of the 24 rows), which is
Kathleen's run-order drift and the node.

| workload | κD | ε | pruned | build s off, on | ÷ | evaluate s off, on | ÷ | peak MB off, on | pruned tables MB | pruned tables thread-s / all | φ, ∇φ on ÷ off |
| --- | ---: | ---: | ---: | --- | ---: | --- | ---: | --- | ---: | ---: | --- |
| w1:1000000 | 30 | 1e-3 | 2 | 1.071, 1.071 | 1.001 | 0.347, 0.343 | 0.988 | 475, 476 | 0.006 | 0.021 | 1.000, 1.000 |
| w1:1000000 | 30 | 1e-6 | 1 | 1.077, 1.074 | 0.998 | 0.586, 0.572 | 0.976 | 593, 596 | 0.000 | 0.000 | 1.000, 1.000 |
| w1:1000000 | 30 | 1e-8 | 1 | 1.086, 1.083 | 0.998 | 0.944, 0.964 | 1.021 | 826, 826 | 0.000 | 0.001 | 1.000, 1.000 |
| w1:1000000 | 100 | 1e-3 | 3 | 1.073, 1.072 | 0.999 | 0.342, 0.346 | 1.012 | 473, 475 | 0.014 | 0.026 | 1.000, 1.000 |
| w1:1000000 | 100 | 1e-6 | 3 | 1.075, 1.091 | 1.014 | 0.579, 0.576 | 0.995 | 596, 595 | 0.112 | 0.023 | 1.000, 1.000 |
| w1:1000000 | 100 | 1e-8 | 3 | 1.083, 1.076 | 0.993 | 0.964, 0.960 | 0.995 | 825, 820 | 0.422 | 0.032 | 1.000, 1.000 |
| w1:1000000 | 300 | 1e-3 | 4 | 1.071, 1.074 | 1.003 | 0.353, 0.339 | 0.959 | 472, 474 | 0.023 | 0.111 | 1.000, 1.000 |
| w1:1000000 | 300 | 1e-6 | 4 | 1.063, 1.073 | 1.009 | 0.577, 0.553 | 0.959 | 593, 591 | 0.179 | 0.064 | 1.000, 1.000 |
| w1:1000000 | 300 | 1e-8 | 4 | 1.085, 1.079 | 0.994 | 0.956, 0.921 | 0.964 | 826, 820 | 0.678 | 0.075 | 1.000, 1.000 |
| w1:1000000 | 1000 | 1e-3 | 5 | 1.061, 1.073 | 1.011 | 0.354, 0.338 | 0.953 | 474, 472 | 0.032 | 0.115 | 1.000, 1.000 |
| w1:1000000 | 1000 | 1e-6 | 5 | 1.082, 1.071 | 0.990 | 0.564, 0.524 | 0.930 | 593, 592 | 0.247 | 0.145 | 1.000, 1.000 |
| w1:1000000 | 1000 | 1e-8 | 5 | 1.083, 1.075 | 0.994 | 0.982, 0.818 | 0.833 | 826, 812 | 0.933 | 0.101 | 1.000, 1.000 |
| w3:1000000 | 30 | 1e-3 | 2 | 0.717, 0.723 | 1.008 | 0.627, 0.631 | 1.006 | 426, 430 | 0.006 | 0.029 | 1.000, 1.000 |
| w3:1000000 | 30 | 1e-6 | 1 | 0.726, 0.729 | 1.004 | 0.923, 0.921 | 0.998 | 476, 472 | 0.000 | 0.000 | 1.000, 1.000 |
| w3:1000000 | 30 | 1e-8 | 1 | 0.733, 0.731 | 0.997 | 1.804, 1.695 | 0.940 | 568, 568 | 0.000 | 0.000 | 1.000, 1.000 |
| w3:1000000 | 100 | 1e-3 | 3 | 0.722, 0.724 | 1.003 | 0.671, 0.650 | 0.969 | 426, 428 | 0.014 | 0.023 | 1.000, 1.000 |
| w3:1000000 | 100 | 1e-6 | 3 | 0.731, 0.726 | 0.993 | 0.966, 0.914 | 0.946 | 476, 473 | 0.112 | 0.044 | 1.000, 1.000 |
| w3:1000000 | 100 | 1e-8 | 2 | 0.729, 0.732 | 1.005 | 1.690, 1.695 | 1.003 | 570, 570 | 0.167 | 0.007 | 1.000, 1.000 |
| w3:1000000 | 300 | 1e-3 | 4 | 0.728, 0.724 | 0.995 | 0.651, 0.657 | 1.009 | 428, 430 | 0.023 | 0.154 | 1.000, 1.000 |
| w3:1000000 | 300 | 1e-6 | 4 | 0.728, 0.727 | 0.999 | 0.900, 0.917 | 1.018 | 474, 476 | 0.179 | 0.098 | 1.000, 1.000 |
| w3:1000000 | 300 | 1e-8 | 3 | 0.734, 0.724 | 0.986 | 1.685, 1.623 | 0.963 | 567, 563 | 0.422 | 0.036 | 1.000, 1.000 |
| w3:1000000 | 1000 | 1e-3 | 4 | 0.724, 0.727 | 1.005 | 0.674, 0.642 | 0.953 | 427, 428 | 0.023 | 0.154 | 1.000, 1.000 |
| w3:1000000 | 1000 | 1e-6 | 4 | 0.728, 0.728 | 1.001 | 0.950, 0.886 | 0.933 | 477, 473 | 0.179 | 0.107 | 1.000, 1.000 |
| w3:1000000 | 1000 | 1e-8 | 4 | 0.734, 0.728 | 0.992 | 1.627, 1.525 | 0.938 | 569, 558 | 0.678 | 0.093 | 1.000, 1.000 |

## 5. The exchanges

W3 at 10⁶, κD = 100, 300, 1000, 10⁻⁶; 40 ranks × 1 thread, one setting per launch (job 677682,
node-c11b-017, θ_D = 0.01; 677658 at 0.1 pruned the same levels with the same counts). "remote
multipoles" are the multipoles every rank's V and W rows read from other ranks, summed over ranks;
"on pruned levels" those of the pruned levels, which the plan still exchanges and which are zeros.
Times are the evaluation's and the build's at 40 ranks (a single launch each). The checksums of
4 ranks × 10 threads equal those of the one-rank launches of §4, off and pruned (and, pruned, those
at 0.1: the same levels at these ε).

| κD | θ_D | pruned | remote multipoles | on pruned levels | share | evaluate s | build s |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 1e-2 | 3 | 25576 | 2136 | 0.084 | 0.921 | 0.071 |
| 100 | off | 0 | 25576 | 0 | 0.000 | 0.925 | 0.107 |
| 1000 | 1e-2 | 4 | 25576 | 8312 | 0.325 | 0.909 | 0.068 |
| 1000 | off | 0 | 25576 | 0 | 0.000 | 0.952 | 0.075 |
| 300 | 1e-2 | 4 | 25576 | 8312 | 0.325 | 0.903 | 0.068 |
| 300 | off | 0 | 25576 | 0 | 0.000 | 0.933 | 0.075 |

| κD | θ_D | 4 × 10 checksum | 1 × 40 checksum (time) | equal |
| ---: | ---: | --- | --- | --- |
| 100 | off | 36b7ba3faa699b07 | 36b7ba3faa699b07 | True |
| 100 | 1e-2 | 5b333803cca5b5f6 | 5b333803cca5b5f6 | True |
| 1000 | off | f67eb4afa78de32f | f67eb4afa78de32f | True |
| 1000 | 1e-2 | cd92a9ce714471b1 | cd92a9ce714471b1 | True |
| 300 | off | d668cca2a44f1264 | d668cca2a44f1264 | True |
| 300 | 1e-2 | 6e5c3e8487a55da6 | 6e5c3e8487a55da6 | True |

The exchanges move the pruned levels' zeros: up to a third of the remote multipoles here. Not
moving them changes the plan's exchange lists (`tetraleaf-plan`'s interface, outside this task):
question 3 proposes a task for it, off the priority list, since the evaluation at 40 ranks with
pruning is already 0.95–1.00× the off run's (one launch each).

## 6. G3: RCR's strong-damping loss is pruned

`tetraleaf-exec/tests/helmholtz/operator.rs`, `yukawa_strong_damping_loss_is_pruned`: the operator
test's chains at κD = 100 (leaf level 4), ε = 10⁻⁶ and 10⁻¹⁰. The far chain's error against the
direct sum is above 10⁻⁹ (the loss is real), but relative to the near chain's output (the leaf
width's scale, the rule's reference) it is below 10⁻³ ε. For each θ_D of 10⁻⁴ … 10 where
`pruned_levels` prunes the far chain's level, the far chain's output over the near chain's is within
θ_D ε; at θ_D = 10 level 2 is pruned unless ε < 10⁻⁹. So the loss either lies below the tolerance
relative to the leaf scale, or the level that carries it is pruned.

## 7. Questions for sign-off

Signed off by the user on #285, 2026-11-30: "Q1-3 as recommended" (question 1 subject to the
transition on W3 at 10⁶, §2.1, which passed: job 677675, all 144 cases at θ_D = 0.1). Then, after
the transition's margin (§2.1, §2.2), question 1 amended by the user on #285, 2026-11-30: "Switch
to 0.01 as recommended": θ_D = 0.01.


1. θ_D = 0.1 (§2): the largest of the grid with every case passing, the constant density included.
   Amended: θ_D = 0.01 (§2.2).
2. Pruning the default on Yukawa with a tolerance (`Pruning::default()`), with θ_D = 0.01.
3. The exchanges' zeros (§5): a task off the priority list (CH2.3e, `tetraleaf-plan`'s exchange
   lists without the pruned levels), or no task. The M2M and L2L tables stay built (§4).
