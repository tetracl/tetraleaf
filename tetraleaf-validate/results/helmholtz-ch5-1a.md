# Helmholtz CH5.1a: the pruning and the regimes for Im k > 0

Task plan: `docs/helmholtz/tasks/CH5.1a.md`. Branch `tbetcke/h-ch5-1a`. Proposal §3.6 ("Complex k",
"Regimes"), §5.5 ("Pruning"), §5.6, §9.1; §10 CH5.1 (split into CH5.1a–c on 2026-12-04).

Runs: `tools/helmholtz/tasks/ch5-1a-runs.sh`, stages `smoke`, `grid` and `w2`. Tables:
`tools/helmholtz/tasks/ch5-1a-tables.py`, modes `grid`, `misses` and `pruning`. Raw outputs:
`~/projects/fmm-archive/kathleen/runs/ch5-1a/avx512/`.

## 0. Summary

- **Pruning on complex k.** Proposal §5.5's test with κ = Im k now prunes complex k's coarse levels by
  default (θ_D = 0.01, Yukawa's), and the diagonal form takes no pruned level. Over 330 runs (55 cases,
  D1's six ε) pruning leaves every printed error unchanged: the ℓ2 errors of φ and ∇φ at the samples and
  the worst boxes, ratio 1.0000. This includes the 69 runs in which a level with V pairs (level 2 or
  finer) is pruned, up to four levels at Im kD = 300.
- **The regimes.** The FMM reports each level's regime of §3.6 (`HelmholtzFmm::regimes`: D pruned, H where
  the diagonal form takes a class, L elsewhere). In every run D lies exactly on the pruned levels, and no
  run with pruning off has a D (§2). Damping moves the levels from H to L as §3.6 says: the bound's factor
  e^{Im(k)(|t| + 2a)} sends a level's classes to RCR as Im kD grows (W1 at Re kD = 500, 10⁻⁶:
  LLHHHHH at Im kD = 1, DDDLLHH at 100, DDDDLLH at 300). No level the rule pruned was H with pruning
  off in any of the 330 runs: the damped bound had already sent those coarse levels to RCR (§3.6), so
  the diagonal form's exclusion of pruned levels never acted under the defaults here; the operator
  test of §5 shows it.
- **The grid's errors.** The random charges (§9.1's) are within ε and the 100 ε worst box in all 25
  (Re kD, Im kD) cases at every ε: worst ℓ2 0.31 ε, worst box 12.0 ε. **The constant density misses**
  in 49 runs: 47 on W1 and 2 on W2 (§3). All of them are ∇φ (φ is within ε and the bound in every run)
  at Re kD ≥ 100 and Im kD ≥ 10, at up to 25.1 ε in ℓ2 (W1 at 500 + 10i, 10⁻⁶) and 2,880 ε in the
  worst box (W1 at 300 + 30i, 10⁻⁷). Every miss is the same with pruning off: not the pruning, and most
  likely the degrees, which complex k takes at Re(k) a (`degree` module: "provisionally"), never
  calibrated under damping; which level binds is CH5.1b's scan (misses also occur where no level is H,
  e.g. 100 + 100i at 10⁻⁶, DDLLL). At
  Im kD = 1 the constant density is within ε everywhere (≤ 0.92 ε, box ≤ 51.7 ε). The misses go to
  CH5.1b, as its *Done when* foresees.
- **The acceptance**, proposal §10 CH5.1: the regimes and the pruning are met (§1, §2). The error over
  the grid is met for the random charges and not for the constant density, which is CH5.1b's to mend
  (the record's worst density for the degrees, CH4.3c3 and CH4.8; CH2.3d1's on Yukawa).

## 1. Setup

- Kathleen, AVX-512 (Xeon Gold 6248), one rank × 40 threads, `helmholtz_boxes` in release. Jobs
  687934 (node-c11b-005: `smoke`, `grid` at Re kD 10, 30, 100, `w2`), 687935 (node-c11b-005: Re kD
  300), 687933 (node-c11b-002: Re kD 500, random) and 687936 (node-c11a-143: Re kD 500, constant), on
  2026-12-04 and 05. All 56 launches exited 0. Accuracy only: nothing here is timed for a decision.
- Every launch ran under the library's defaults (`--m2l defaults`: Auto with D8's waves, the diagonal
  form's time rule, the near rules, the calibrated degree rule, c_leaf 4). Each ran D1's six ε, every ε
  first with the library's pruning and then with pruning off (`--pruning default,off`). Complex charges,
  gradients.
- Trees: W1 (§9.1's sphere, N from Re kD at ten points per wavelength: 796 at Re kD = 10 to 1,989,437
  at 500) at Re kD ∈ {10, 30, 100, 300, 500} × Im kD ∈ {1, 10, 30, 100, 300}; W2 (the cap at 10×) at Re kD =
  100 and Im kD ∈ {10, 30, 60, 100, 300} (pruning's transition, where its one-source estimate is least
  conservative), with the constant density only.
- Densities: §9.1's random charges and the constant density. The constant density is CH2.3c's binding
  case for θ_D and the record's worst for the degrees.
- Measures (§9.1): the relative ℓ2 errors of φ and ∇φ at the 1,000 samples, over ε; the worst box of
  the deepest level over ε. The reference is the direct sum at every point for N ≤ 200,000, else at
  the samples plus two targets per box. Within target: ℓ2 ≤ ε and the worst box ≤ 100 ε (D1's range).
- Machine classes: the pruning rule reads none (proposal §2, constraint 9: k, the domain, ε, θ_D and
  the coarsest occupied leaf level). The defaults' other choices do, and the grid on AVX2 and NEON is
  CH5.1b's acceptance. Here AVX-512 alone.

## 2. Pruning on against off

`ch5-1a-tables.py pruning`:

- runs (case × ε): 330. The four printed errors (ℓ2 φ, ∇φ; worst box φ, ∇φ) are the same with pruning
  on and off in all 330.
- runs with a level holding V pairs pruned (n ≥ 3): 69. Their largest ℓ2 / ε or worst box / (100 ε),
  21.1 (W1, constant, 300 + 100i at 10⁻⁷), is a miss of the degrees: the same with pruning off.
- the largest ratio on / off: ℓ2 1.0000, worst box 1.0000.
- every pruned run's regimes have D on exactly its pruned levels, and no run with pruning off has a D.

The pruned levels follow the rule: none at Im kD = 1; level 0, or levels 0–1, at Im kD 10–30 (no V
lists there); level 2 from Im kD = 100 and level 3 at Im kD = 300 on the trees of Re kD ≥ 300. θ_D = 0.01 leaves out a level only
when its largest kernel ratio is below 0.01 ε, and on these trees that part stays below the printed
digits. CH2.3c's binding case (the constant density at κ w_leaf ≈ 1–2) is W2's stage at Im kD 30–100:
unchanged as well.

## 3. The grid

`ch5-1a-tables.py grid` (the errors with the library's pruning; **bold** outside ε or the 100 ε box;
"at ε" the ε of the case's largest miss or, within target, of its largest error):

| tree | density | Re kD | Im kD | pruned levels (10⁻³ … 10⁻⁸) | regimes at 10⁻³, 10⁻⁶, 10⁻⁸ | worst ℓ2 / ε φ, ∇φ | worst box / ε φ, ∇φ | at ε |
| --- | --- | ---: | ---: | --- | --- | --- | --- | --- |
| W1 | constant | 10 | 1 | 0, 0, 0, 0, 0, 0 | LL, LL, LL | 8.77e-08, 2.49e-07 | 0, 0 | 1e-8 |
| W1 | constant | 10 | 10 | 0, 0, 0, 0, 0, 0 | LL, LL, LL | 1.09e-07, 8.32e-07 | 0, 0 | 1e-8 |
| W1 | constant | 10 | 30 | 1, 1, 0, 0, 0, 0 | DL, LL, LL | 1.19e-07, 1.76e-06 | 0, 0 | 1e-8 |
| W1 | constant | 10 | 100 | 1, 1, 1, 1, 1, 1 | DL, DL, DL | 2.32e-07, 3.84e-06 | 0, 0 | 1e-8 |
| W1 | constant | 10 | 300 | 1, 1, 1, 1, 1, 1 | DL, DL, DL | 8.94e-07, 5.53e-06 | 0, 0 | 1e-8 |
| W1 | constant | 30 | 1 | 0, 0, 0, 0, 0, 0 | LLH, LLH, LLL | 0.0291, 0.181 | 0.66, 5.33 | 1e-6 |
| W1 | constant | 30 | 10 | 0, 0, 0, 0, 0, 0 | LLH, LLH, LLL | 0.0278, 0.924 | 0.53, 23.8 | 1e-6 |
| W1 | constant | 30 | 30 | 1, 1, 1, 1, 1, 1 | DLH, DLL, DLL | 0.0109, 0.367 | 0.12, 4.63 | 1e-7 |
| W1 | constant | 30 | 100 | 2, 2, 2, 2, 2, 2 | DDL, DDL, DDL | 8.33e-05, 0.00369 | 0.01, 0.27 | 1e-8 |
| W1 | constant | 30 | 300 | 2, 2, 2, 2, 2, 2 | DDL, DDL, DDL | 4.19e-07, 1.74e-05 | 0, 0 | 1e-8 |
| W1 | constant | 100 | 1 | 0, 0, 0, 0, 0, 0 | LLHHH, LLHHH, LLHLL | 0.103, 0.924 | 2.62, 20.8 | 1e-6 |
| W1 | constant | 100 | 10 | 0, 0, 0, 0, 0, 0 | LLHHH, LLHHH, LLHLL | **0.0855, 17.1** | **2.23, 378** | 1e-6 |
| W1 | constant | 100 | 30 | 2, 1, 1, 1, 1, 1 | DDHHH, DLLHH, DLLLL | **0.0782, 14.9** | **2.05, 314** | 1e-6 |
| W1 | constant | 100 | 100 | 3, 2, 2, 2, 2, 2 | DDDLH, DDLLL, DDLLL | **0.0279, 4.95** | **1.27, 181** | 1e-6 |
| W1 | constant | 100 | 300 | 3, 3, 3, 3, 3, 3 | DDDLL, DDDLL, DDDLL | 0.000891, 0.509 | 0.42, 70.3 | 1e-7 |
| W1 | constant | 300 | 1 | 0, 0, 0, 0, 0, 0 | LLHHHHL, LLHHHHL, LLHHHLL | 0.0387, 0.294 | 5.38, 51.7 | 1e-7 |
| W1 | constant | 300 | 10 | 1, 0, 0, 0, 0, 0 | DLHHHHL, LLHHHHL, LLHHHLL | **0.0295, 13.8** | **6.57, 2.87e+03** | 1e-7 |
| W1 | constant | 300 | 30 | 2, 2, 2, 1, 1, 1 | DDHHHHL, DLHHHHL, DLLLHLL | **0.0284, 13.1** | **6.54, 2.88e+03** | 1e-7 |
| W1 | constant | 300 | 100 | 3, 3, 3, 3, 3, 3 | DDDLHHL, DDDLLHL, DDDLLLL | **0.0223, 9.66** | **4.85, 2.11e+03** | 1e-7 |
| W1 | constant | 300 | 300 | 4, 4, 4, 4, 4, 4 | DDDDLHL, DDDDLLL, DDDDLLL | **0.00635, 2.58** | **1.3, 422** | 1e-7 |
| W1 | constant | 500 | 1 | 0, 0, 0, 0, 0, 0 | LLHHHHH, LLHHHHH, LLHHHHL | 0.0692, 0.366 | 2.14, 23.6 | 1e-3 |
| W1 | constant | 500 | 10 | 1, 0, 0, 0, 0, 0 | DLHHHHH, LLHHHHH, LLHHHHL | **0.028, 25.1** | **2.8, 2.06e+03** | 1e-6 |
| W1 | constant | 500 | 30 | 2, 2, 2, 1, 1, 1 | DDHHHHH, DLHHHHH, DLLHHLL | **0.0277, 24.5** | **2.88, 2.12e+03** | 1e-6 |
| W1 | constant | 500 | 100 | 3, 3, 3, 3, 3, 3 | DDDLHHH, DDDLLHH, DDDLLLL | **0.0243, 20.7** | **2.76, 2.04e+03** | 1e-6 |
| W1 | constant | 500 | 300 | 4, 4, 4, 4, 4, 4 | DDDDLHH, DDDDLLH, DDDDLLL | **0.0118, 12** | **1.41, 1.07e+03** | 1e-6 |
| W1 | random | 10 | 1 | 0, 0, 0, 0, 0, 0 | LL, LL, LL | 1.37e-07, 1.8e-07 | 0, 0 | 1e-8 |
| W1 | random | 10 | 10 | 0, 0, 0, 0, 0, 0 | LL, LL, LL | 1.77e-07, 2.25e-07 | 0, 0 | 1e-8 |
| W1 | random | 10 | 30 | 1, 1, 0, 0, 0, 0 | DL, LL, LL | 2.78e-07, 3.12e-07 | 0, 0 | 1e-8 |
| W1 | random | 10 | 100 | 1, 1, 1, 1, 1, 1 | DL, DL, DL | 6.24e-07, 6.55e-07 | 0, 0 | 1e-8 |
| W1 | random | 10 | 300 | 1, 1, 1, 1, 1, 1 | DL, DL, DL | 1.66e-06, 1.72e-06 | 0, 0 | 1e-8 |
| W1 | random | 30 | 1 | 0, 0, 0, 0, 0, 0 | LLH, LLH, LLL | 0.0584, 0.119 | 1.41, 6 | 1e-6 |
| W1 | random | 30 | 10 | 0, 0, 0, 0, 0, 0 | LLH, LLH, LLL | 0.0737, 0.113 | 1.82, 5.23 | 1e-6 |
| W1 | random | 30 | 30 | 1, 1, 1, 1, 1, 1 | DLH, DLL, DLL | 0.0302, 0.0392 | 0.66, 1.31 | 1e-7 |
| W1 | random | 30 | 100 | 2, 2, 2, 2, 2, 2 | DDL, DDL, DDL | 0.000195, 0.000251 | 0.02, 0.02 | 1e-8 |
| W1 | random | 30 | 300 | 2, 2, 2, 2, 2, 2 | DDL, DDL, DDL | 1.18e-06, 1.27e-06 | 0, 0 | 1e-8 |
| W1 | random | 100 | 1 | 0, 0, 0, 0, 0, 0 | LLHHH, LLHHH, LLHLL | 0.0872, 0.253 | 3.51, 10.2 | 1e-6 |
| W1 | random | 100 | 10 | 0, 0, 0, 0, 0, 0 | LLHHH, LLHHH, LLHLL | 0.125, 0.307 | 5.12, 12 | 1e-6 |
| W1 | random | 100 | 30 | 2, 1, 1, 1, 1, 1 | DDHHH, DLLHH, DLLLL | 0.15, 0.31 | 5.64, 11.4 | 1e-6 |
| W1 | random | 100 | 100 | 3, 2, 2, 2, 2, 2 | DDDLH, DDLLL, DDLLL | 0.0776, 0.133 | 3.56, 5.34 | 1e-6 |
| W1 | random | 100 | 300 | 3, 3, 3, 3, 3, 3 | DDDLL, DDDLL, DDDLL | 0.00221, 0.0103 | 0.74, 1.26 | 1e-7 |
| W1 | random | 300 | 1 | 0, 0, 0, 0, 0, 0 | LLHHHHL, LLHHHHL, LLHHHLL | 0.0601, 0.155 | 4.41, 9.48 | 1e-7 |
| W1 | random | 300 | 10 | 1, 0, 0, 0, 0, 0 | DLHHHHL, LLHHHHL, LLHHHLL | 0.0789, 0.188 | 5.72, 10.9 | 1e-7 |
| W1 | random | 300 | 30 | 2, 2, 2, 1, 1, 1 | DDHHHHL, DLHHHHL, DLLLHLL | 0.092, 0.203 | 6.62, 11.4 | 1e-7 |
| W1 | random | 300 | 100 | 3, 3, 3, 3, 3, 3 | DDDLHHL, DDDLLHL, DDDLLLL | 0.0834, 0.163 | 6.03, 8.57 | 1e-7 |
| W1 | random | 300 | 300 | 4, 4, 4, 4, 4, 4 | DDDDLHL, DDDDLLL, DDDDLLL | 0.0177, 0.0283 | 1.87, 2.24 | 1e-7 |
| W1 | random | 500 | 1 | 0, 0, 0, 0, 0, 0 | LLHHHHH, LLHHHHH, LLHHHHL | 0.0505, 0.122 | 3.92, 4.42 | 1e-6 |
| W1 | random | 500 | 10 | 1, 0, 0, 0, 0, 0 | DLHHHHH, LLHHHHH, LLHHHHL | 0.0489, 0.135 | 2.35, 5.22 | 1e-6 |
| W1 | random | 500 | 30 | 2, 2, 2, 1, 1, 1 | DDHHHHH, DLHHHHH, DLLHHLL | 0.0557, 0.145 | 2.7, 5.71 | 1e-6 |
| W1 | random | 500 | 100 | 3, 3, 3, 3, 3, 3 | DDDLHHH, DDDLLHH, DDDLLLL | 0.0582, 0.132 | 3.4, 5.89 | 1e-6 |
| W1 | random | 500 | 300 | 4, 4, 4, 4, 4, 4 | DDDDLHH, DDDDLLH, DDDDLLL | 0.0356, 0.0653 | 3.26, 4.11 | 1e-6 |
| W2 | constant | 100 | 10 | 0, 0, 0, 0, 0, 0 | LLHHHLL, LLHHHLL, LLHLLLL | **0.0634, 1.36** | 2.63, 51.6 | 1e-6 |
| W2 | constant | 100 | 30 | 2, 1, 1, 1, 1, 1 | DDHHHLL, DLLHHLL, DLLLLLL | **0.0547, 1.3** | 2.48, 54.3 | 1e-6 |
| W2 | constant | 100 | 60 | 2, 2, 2, 2, 2, 2 | DDLHHLL, DDLLHLL, DDLLLLL | 0.0366, 0.943 | 2.32, 52.1 | 1e-6 |
| W2 | constant | 100 | 100 | 3, 2, 2, 2, 2, 2 | DDDLHLL, DDLLLLL, DDLLLLL | 0.0141, 0.599 | 2.02, 45.9 | 1e-4 |
| W2 | constant | 100 | 300 | 3, 3, 3, 3, 3, 3 | DDDLLLL, DDDLLLL, DDDLLLL | 0.00377, 0.191 | 0.93, 22.8 | 1e-7 |

### 3.1 The misses

`ch5-1a-tables.py misses`, every run outside ε or the 100 ε box, with pruning (the library's) and off:

| tree | density | Re kD | Im kD | ε | degrees | regimes | ℓ2 / ε φ, ∇φ (pruned) | off | box / ε φ, ∇φ (pruned) | off |
| --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- |
| W1 | constant | 100 | 10 | 1e-3 | 0×2, 28, 16, 11 | LLHHH | 0.00785, 1.02 | 0.00785, 1.02 | 0.13, 15.5 | 0.13, 15.5 |
| W1 | constant | 100 | 10 | 1e-4 | 0×2, 31, 19, 12 | LLHHH | 0.0244, 3.95 | 0.0244, 3.95 | 0.57, 65.8 | 0.57, 65.8 |
| W1 | constant | 100 | 10 | 1e-5 | 0×2, 33, 20, 14 | LLHHH | 0.0196, 4.49 | 0.0196, 4.49 | 0.35, 90 | 0.35, 90 |
| W1 | constant | 100 | 10 | 1e-6 | 0×2, 35, 22, 15 | LLHHH | 0.0855, 17.1 | 0.0855, 17.1 | 2.23, 378 | 2.23, 378 |
| W1 | constant | 100 | 30 | 1e-4 | 0×2, 31, 19, 12 | DLHHH | 0.0157, 2.42 | 0.0157, 2.42 | 0.35, 39.5 | 0.35, 39.5 |
| W1 | constant | 100 | 30 | 1e-5 | 0×2, 33, 20, 14 | DLLHH | 0.0169, 3.49 | 0.0169, 3.49 | 0.38, 67.5 | 0.38, 67.5 |
| W1 | constant | 100 | 30 | 1e-6 | 0×2, 35, 22, 15 | DLLHH | 0.0782, 14.9 | 0.0782, 14.9 | 2.05, 314 | 2.05, 314 |
| W1 | constant | 100 | 100 | 1e-6 | 0×2, 35, 22, 15 | DDLLL | 0.0279, 4.95 | 0.0279, 4.95 | 1.27, 181 | 1.27, 181 |
| W1 | constant | 300 | 10 | 1e-3 | 0×2, 72, 39, 22, 14, 9 | DLHHHHL | 0.0101, 3.17 | 0.0101, 3.17 | 0.6, 149 | 0.6, 149 |
| W1 | constant | 300 | 10 | 1e-4 | 0×2, 76, 42, 25, 15, 11 | LLHHHHH | 0.0176, 6.77 | 0.0176, 6.77 | 1.26, 376 | 1.26, 376 |
| W1 | constant | 300 | 10 | 1e-5 | 0×2, 80, 45, 27, 17, 12 | LLHHHHH | 0.015, 7.88 | 0.015, 7.88 | 1.72, 962 | 1.72, 962 |
| W1 | constant | 300 | 10 | 1e-6 | 0×2, 83, 47, 29, 19, 15 | LLHHHHL | 0.0152, 7.77 | 0.0152, 7.77 | 1.11, 485 | 1.11, 485 |
| W1 | constant | 300 | 10 | 1e-7 | 0×2, 86, 50, 31, 28×2 | LLHHHLL | 0.0295, 13.8 | 0.0295, 13.8 | 6.57, 2.87e+03 | 6.57, 2.87e+03 |
| W1 | constant | 300 | 10 | 1e-8 | 0×2, 88, 52, 32×3 | LLHHHLL | 0.00498, 1.29 | 0.00498, 1.29 | 0.7, 205 | 0.7, 205 |
| W1 | constant | 300 | 30 | 1e-3 | 0×2, 72, 39, 22, 14, 9 | DDHHHHL | 0.00469, 2.05 | 0.00469, 2.05 | 0.38, 114 | 0.38, 114 |
| W1 | constant | 300 | 30 | 1e-4 | 0×2, 76, 42, 25, 15, 11 | DDHHHHH | 0.0106, 4.33 | 0.0106, 4.33 | 0.96, 274 | 0.96, 274 |
| W1 | constant | 300 | 30 | 1e-5 | 0×2, 80, 45, 27, 17, 12 | DDHHHHH | 0.0112, 6.39 | 0.0112, 6.39 | 1.72, 967 | 1.72, 967 |
| W1 | constant | 300 | 30 | 1e-6 | 0×2, 83, 47, 29, 19, 15 | DLHHHHL | 0.0131, 6.63 | 0.0131, 6.63 | 1.14, 509 | 1.14, 509 |
| W1 | constant | 300 | 30 | 1e-7 | 0×2, 86, 50, 31, 28×2 | DLLHHLL | 0.0284, 13.1 | 0.0284, 13.1 | 6.54, 2.88e+03 | 6.54, 2.88e+03 |
| W1 | constant | 300 | 30 | 1e-8 | 0×2, 88, 52, 32×3 | DLLLHLL | 0.00318, 0.742 | 0.00318, 0.742 | 0.43, 139 | 0.43, 139 |
| W1 | constant | 300 | 100 | 1e-4 | 0×2, 76, 42, 25, 15, 11 | DDDLHHH | 0.00316, 1.4 | 0.00316, 1.4 | 0.35, 94.9 | 0.35, 94.9 |
| W1 | constant | 300 | 100 | 1e-5 | 0×2, 80, 45, 27, 17, 12 | DDDLHHH | 0.00659, 3.77 | 0.00659, 3.77 | 1.55, 875 | 1.55, 875 |
| W1 | constant | 300 | 100 | 1e-6 | 0×2, 83, 47, 29, 19, 15 | DDDLLHL | 0.00808, 3.7 | 0.00808, 3.7 | 1.03, 486 | 1.03, 486 |
| W1 | constant | 300 | 100 | 1e-7 | 0×2, 86, 50, 31, 28×2 | DDDLLLL | 0.0223, 9.66 | 0.0223, 9.66 | 4.85, 2.11e+03 | 4.85, 2.11e+03 |
| W1 | constant | 300 | 300 | 1e-5 | 0×2, 80, 45, 27, 17, 12 | DDDDLLH | 0.0026, 1.31 | 0.0026, 1.31 | 0.73, 398 | 0.73, 398 |
| W1 | constant | 300 | 300 | 1e-6 | 0×2, 83, 47, 29, 19, 15 | DDDDLLL | 0.00219, 1.13 | 0.00219, 1.13 | 0.45, 319 | 0.45, 319 |
| W1 | constant | 300 | 300 | 1e-7 | 0×2, 86, 50, 31, 28×2 | DDDDLLL | 0.00635, 2.58 | 0.00635, 2.58 | 1.3, 422 | 1.3, 422 |
| W1 | constant | 500 | 10 | 1e-3 | 0×2, 116, 61, 33, 19, 12 | DLHHHHH | 0.0238, 10.9 | 0.0238, 10.9 | 1.02, 438 | 1.02, 438 |
| W1 | constant | 500 | 10 | 1e-4 | 0×2, 121, 65, 36, 22, 14 | LLHHHHH | 0.0123, 8.3 | 0.0123, 8.3 | 0.84, 509 | 0.84, 509 |
| W1 | constant | 500 | 10 | 1e-5 | 0×2, 125, 68, 39, 24, 16 | LLHHHHH | 0.00982, 7.55 | 0.00982, 7.55 | 0.96, 718 | 0.96, 718 |
| W1 | constant | 500 | 10 | 1e-6 | 0×2, 129, 71, 41, 26, 17 | LLHHHHH | 0.028, 25.1 | 0.028, 25.1 | 2.8, 2.06e+03 | 2.8, 2.06e+03 |
| W1 | constant | 500 | 10 | 1e-7 | 0×2, 132, 74, 43, 28×2 | LLHHHHL | 0.0121, 9.99 | 0.0121, 9.99 | 1.61, 936 | 1.61, 936 |
| W1 | constant | 500 | 10 | 1e-8 | 0×2, 135, 76, 45, 32×2 | LLHHHHL | 0.00525, 2.37 | 0.00525, 2.37 | 0.22, 147 | 0.22, 147 |
| W1 | constant | 500 | 30 | 1e-3 | 0×2, 116, 61, 33, 19, 12 | DDHHHHH | 0.013, 7.13 | 0.013, 7.13 | 0.81, 348 | 0.81, 348 |
| W1 | constant | 500 | 30 | 1e-4 | 0×2, 121, 65, 36, 22, 14 | DDHHHHH | 0.00877, 6.63 | 0.00877, 6.63 | 0.72, 437 | 0.72, 437 |
| W1 | constant | 500 | 30 | 1e-5 | 0×2, 125, 68, 39, 24, 16 | DDHHHHH | 0.00733, 6.31 | 0.00733, 6.31 | 0.98, 692 | 0.98, 692 |
| W1 | constant | 500 | 30 | 1e-6 | 0×2, 129, 71, 41, 26, 17 | DLHHHHH | 0.0277, 24.5 | 0.0277, 24.5 | 2.88, 2.12e+03 | 2.88, 2.12e+03 |
| W1 | constant | 500 | 30 | 1e-7 | 0×2, 132, 74, 43, 28×2 | DLLHHHL | 0.00866, 7.41 | 0.00866, 7.41 | 1.33, 769 | 1.33, 769 |
| W1 | constant | 500 | 30 | 1e-8 | 0×2, 135, 76, 45, 32×2 | DLLHHLL | 0.00153, 1.15 | 0.00153, 1.15 | 0.14, 84.5 | 0.14, 84.5 |
| W1 | constant | 500 | 100 | 1e-3 | 0×2, 116, 61, 33, 19, 12 | DDDLHHH | 0.00466, 2.81 | 0.00466, 2.81 | 0.41, 172 | 0.41, 172 |
| W1 | constant | 500 | 100 | 1e-4 | 0×2, 121, 65, 36, 22, 14 | DDDLHHH | 0.0051, 3.81 | 0.0051, 3.81 | 0.45, 269 | 0.45, 269 |
| W1 | constant | 500 | 100 | 1e-5 | 0×2, 125, 68, 39, 24, 16 | DDDLHHH | 0.00529, 4.49 | 0.00529, 4.49 | 0.91, 566 | 0.91, 566 |
| W1 | constant | 500 | 100 | 1e-6 | 0×2, 129, 71, 41, 26, 17 | DDDLLHH | 0.0243, 20.7 | 0.0243, 20.7 | 2.76, 2.04e+03 | 2.76, 2.04e+03 |
| W1 | constant | 500 | 100 | 1e-7 | 0×2, 132, 74, 43, 28×2 | DDDLLLL | 0.00408, 3.11 | 0.00408, 3.11 | 0.77, 664 | 0.77, 664 |
| W1 | constant | 500 | 300 | 1e-5 | 0×2, 125, 68, 39, 24, 16 | DDDDLLH | 0.00302, 2.16 | 0.00302, 2.16 | 0.44, 246 | 0.44, 246 |
| W1 | constant | 500 | 300 | 1e-6 | 0×2, 129, 71, 41, 26, 17 | DDDDLLH | 0.0118, 12 | 0.0118, 12 | 1.41, 1.07e+03 | 1.41, 1.07e+03 |
| W1 | constant | 500 | 300 | 1e-7 | 0×2, 132, 74, 43, 28×2 | DDDDLLL | 0.000928, 0.811 | 0.000928, 0.811 | 0.54, 418 | 0.54, 418 |
| W2 | constant | 100 | 10 | 1e-6 | 0×2, 35, 22, 15×3 | LLHHHLL | 0.0634, 1.36 | 0.0634, 1.36 | 2.63, 51.6 | 2.63, 51.6 |
| W2 | constant | 100 | 30 | 1e-6 | 0×2, 35, 22, 15×3 | DLLHHLL | 0.0547, 1.3 | 0.0547, 1.3 | 2.48, 54.3 | 2.48, 54.3 |

- All 49 are ∇φ on the constant density. Over all 330 runs φ is within ε (at most 0.15 ε) and its worst
  box within 6.62 ε.
- They start between Im kD = 1 and Im kD = 10: at Re kD = 500 the constant density's ∇φ is within ε at
  Im kD = 1 (its worst over the six ε 0.37 ε ℓ2, 23.6 ε box) and misses at Im kD = 10 (25.1 ε ℓ2, 2,060 ε
  box, at 10⁻⁶). With Re kD fixed they then fall slowly as Im kD grows (Re kD = 500, 10⁻⁶: 25.1,
  24.5, 20.7, 12.0 ε at Im kD 10, 30, 100, 300). At Re kD ≤ 30 the constant density is within target at
  every Im kD.
- At 10⁻⁷ and 10⁻⁸ the deep levels' degrees rise to the plateau or the waves' resolving degree (28, 32),
  and the misses shrink there (Re kD = 500 + 10i: 9.99 and 2.37 ε) but do not vanish.
- W2 misses at Re kD = 100, Im kD 10 and 30, at 10⁻⁶ only (1.36 and 1.30 ε), with its worst boxes below
  100 ε (51.6 and 54.3 ε). W1 at the same k misses by more (17.1 and 14.9 ε).
- The pattern is Yukawa's before CH2.3d1's term (proposal §3.5, §5.5): under damping the constant
  density's field is a sum over a ball of radius about 1/Im k, not over the whole domain, so a level's
  contributions weigh more against it, and the degrees, set at Re(k) a, are too low for ∇φ. CH2.3f1
  found Yukawa's term compensating mostly the truncated (S|R) M2L under damping. Here the levels run the
  diagonal form, the waves and RCR (the regimes above), so which applies on which level is CH5.1b's
  level scan. The scale differs from Yukawa's: on the plateau, before its term, Yukawa's W1 missed by up
  to 2.94 ε in ℓ2 (CH2.3d1's report: 2.84 ε at N = 10⁵ with 16 points per leaf, 2.94 ε at N = 10⁶), complex
  k here by up to 25.1 ε (N = 2·10⁶).

## 4. The calibrations made without pruning on complex k

- CH4.3a's damped FMM cases (500 + 50i and 100 + 100i, the bound's margin s; report §2, §3). Pruning
  removes coarse levels whole, and the bound's constants are per pair, so the constants stand. At
  100 + 100i the rule prunes level 2 at 10⁻³ (DDDLH; LLLLH with pruning off): a level the diagonal form
  did not take. CH4.3a's conclusion, that the damped bound is conservative in the FMM, is CH5.1c's to
  refit.
- D8's limit Im κ_l < 5π on the waves: a pruned level with V pairs here is level 2 at Im kD ≥ 100
  (Im κ_2 = Im(k) D/4 ≥ 25) or level 3 at Im kD = 300 (Im κ_3 = 37.5), beyond 5π ≈ 15.7. D8 gave
  those levels no waves before CH5.1a either, so pruning changes nothing D8 calibrated.
- The degree rule for complex k was never calibrated under damping (§3.1).

## 5. Tests

- `tests/helmholtz/pruning.rs`: `every_decaying_k_prunes_by_its_imaginary_part` (complex k's levels are
  Yukawa's at κ = Im k for every Re k; real k none). `the_diagonal_form_and_the_regimes_on_pruned_levels`
  (kD = 200 + 20i under the bound's rule: the form takes levels 3 and 4 unpruned and only level 4 with
  levels 0–3 pruned; the regimes D, L, H; Yukawa's D and L only). It fails with the fix reverted ("level
  3: the form on a pruned level").
- `check_pruning` (moved to `tests/helmholtz_common/checks.rs`) on the cube at kD = 30 + 300i, 10⁻⁶ in the
  core executable `helmholtz_fmm.rs`: levels 0–2 pruned at θ_D = 1, within the bound of the direct sum,
  2 threads, the pair calls and the one-rank FMM bit for bit, the regimes D exactly there.
  `check_complex_pruning_default`: the library's defaults (32 points per leaf named) prune levels 0–2 at
  θ_D = 0.01 (the rule's), regimes DDDL the same on every rank, errors within 1.1× pruning off's.
  Both pass at 1, 2 and 4 ranks.
- tetraleaf-validate's `check_pruning`: kD = 30 + 300i prunes levels 0–2 through the harness, with the
  regimes there.

## 6. Questions for sign-off

None blocks the merge: pruning's default on complex k follows proposal §5.6 ("the pruning test of
Section 5.5 applies with Im k for κ") and changes no printed error here. One question goes into CH5.1b's
plan: whether CH5.1b, before its own runs, should also scan the levels of the worst misses (W1 at
300 + 10i and 500 + 10i) under each M2L, as CH2.3f1 did for Yukawa. That is CH5.1b's *Done when*
already ("pair evidence (per level, CH2.3d1's scans)").
