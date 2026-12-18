# Helmholtz CH5.4a: the need over the window, and the term's form

Task plan: `docs/helmholtz/tasks/CH5.4a.md`. Branch `tbetcke/h-ch5-4a`. Roadmap CH5.4 ("Complex k's degree term
by the field's norm", added at the H5 gate, split into CH5.4a and CH5.4b on 2026-12-07). Proposal §3.5
("Complex k"), §5.6, §9.1; §10 CH5.1. Gate `docs/helmholtz/gates/H5.md` §1.8; review
`docs/reviews/2026-12-06-H5.md` M28 (the model), M29, A19, B26.

Runs: `tools/helmholtz/tasks/ch5-4-runs.sh`, stages `smoke`, `need`, `scans`, `window`. Tables:
`tools/helmholtz/tasks/ch5-4-tables.py`, modes `need`, `summary`, `window`, `misses`, `degrees`, `scans`, `cost`. Raw
outputs: `~/projects/fmm-archive/kathleen/runs/ch5-4a/avx512/` and `~/projects/fmm-archive/locust/runs/ch5-4a/neon/`
(also `rotation-w1-500-7-default-native.*`, §4's check). The window ran with
`CANDIDATE=norm:12,0.1,100,1.7320508,0.8660254 tools/helmholtz/tasks/ch5-4-runs.sh <out> window` (the script's
default `CANDIDATE` is the model). §4's Rotation check is one launch outside the stages: `helmholtz_boxes
--workload w1 --kd 500 --kim 7 --eps 1e-3,1e-5 --density constant --charges complex --pruning default --m2l
rotation` on locust (one rank, 72 threads).

## 0. Summary

- **The need (§2).** With every level and the waves at ε/f, the least f within target over D1's six ε is
  10–30 at Re kD = 100, 10–100 at 300 and 10–300 at 500, on W1 at §9.1's N and W1@16, the constant density,
  AVX-512 and NEON (504 launches, 3,024 runs). It grows with Re kD and, at fixed Re kD, with Im kD until
  about Im kD = 7, then stays flat. That is the shape of the model N = min(e^{Im kD}, |k|D/2) (review M28).
  `CH5_1B_COMPLEX`'s ramp (S = min(100, 10.4 Im kD)) lies below the largest least f at 300 + 7i, 300 + 8i and
  500 + 4i to + 8i. The model lies below it at 500 + 4i (AVX-512 W1@16: the 10⁻⁸ box) and 500 + 7i (both
  classes).
- **What binds (§3, §4).** The pair scans (NEON, W1@16, 500 + 6i, 500 + 7i, 300 + 7i, Rotation) find the
  default's per-level degrees short at ε on none of 90 (level, ε) points. Level 6 (k a 6.8) sits at exactly
  the needed degree, and the default is short at ε/2 on 2 points. The FMM's miss is the fine levels'
  errors added up. Under Rotation at the default's degrees, W1 500 + 7i at 10⁻⁵ on NEON reads ∇φ 0.79 ε at
  §9.1's samples but 1.78 ε over all targets. The cure is the fine levels' degree. ε_l below 10⁻⁷ moves the
  waves' degree there from 28 to 32 (iprec 3). That takes this case from 1.29 ε (default) and 1.15 ε (f = 100)
  to 0.21 ε (f = 300).
- **The term (§5).** `ComplexTerm` gains an opt-in field-norm part, `FieldNorm { rate: s, size: n }`. The scale is

      S = max(min(F, max(1, c Im(k) a₀)), min(e^{s Im(k) a₀}, n |k| a₀)),   ε_l = ε min(1, e^{c₂ Im(k) a} / S),

  with `norm: None` exactly today's rule. The model's constants (s = 2/√3, n = 1/√3, i.e. min(e^{Im kD},
  |k|D/2)) miss the measured need at 500 + 4i (100 > 54.6) and 500 + 7i (300 > 250). By the plan's rule
  both rise by the least multiple in {1.5, 2, 3} that covers every case, 1.5. The candidate is
  `norm:12,0.1,100,1.7320508,0.8660254`, s = √3, n = √3/2, i.e. S_norm = min(e^{1.5 Im kD}, 0.75 |k|D).
- **The window (§6).** The candidate is within target on all 960 runs of the window (W1 and W1@16, Re kD
  100–500 by 100, Im kD 3–10, six ε, AVX-512 and NEON). Its worst is ℓ2 0.674 ε (NEON W1 500 + 7i, 10⁻³)
  and box 27.1 ε (AVX-512 W1@16 500 + 6i, 10⁻⁷). The default misses 4 of the same 960: ∇φ 1.10 ε (AVX-512),
  1.09 and 1.29 ε (NEON), and a box of 113 ε (AVX-512 W1@16 500 + 4i, 10⁻⁸).
- **Cost (§7, indicative).** At 10⁻⁵ the candidate raises the coarse levels by 1–3 and the fine levels from
  28 to 32 where S > 100. Build plus evaluation from the accuracy launches is 1.05× (NEON) and 1.07× (AVX-512),
  geometric means, at most 2.21× on a small case. That is not a timing; CH5.4b times it A B B A (B26).
- **The default is unchanged.** CH5.4b verifies the candidate further (AVX2, the ramp's ends, random
  charges, A19, CH5.1b's runs, the cost, Im kD to 1,000) and switches it. §8 lists what that should look at
  first: the margin at 10⁻³ on NEON's W1, and f = 1000's misses there.

## 1. Setup

- `helmholtz_boxes`, one rank with every core: Kathleen `singlenode` 1 × 40 (AVX-512 native; slow nodes
  c11b-004 and c11b-013 excluded) and locust 1 × 72 (NEON). Complex charges, gradients, the constant density
  (the record's worst for the degrees: CH4.3c3, CH4.8, CH5.1b), `--m2l defaults --pruning default`, D1's six
  ε (10⁻³ … 10⁻⁸). The deepest level's box measure is taken against the direct sum, with references cached
  per case. Within target: §9.1's ℓ2 of φ and ∇φ at the samples ≤ ε and the worst box ≤ 100 ε.
- Trees: W1 at §9.1's N from Re kD (1.99·10⁶ points at Re kD = 500, the library's leaf size), and W1@16
  (10⁵ points, 16 per leaf). The trees' depths differ by class (the leaf rule reads the class).
- Rules: `default` (`CH5_1B_COMPLEX`); `f<f>` (`--complex scaled:1e9,0,f`: the ramp at its cap F = f on every
  level, no loosening, so every level and the waves at ε/f); `norm:c,c₂,F,s,n` (the term with the field-norm
  part). The waves read the term's ε_l, clamped at min(ε, 10⁻⁸).
- Jobs: Kathleen 688898 (need, W1; node-c11a-132), 688899 (need, W1@16; node-c11a-133), 688916 (window, W1;
  node-c11a-132), 688917 (window, W1@16; node-c11a-032). locust: the smoke, need and scans stages in one detached
  run (load average 1.6 at the window's start), then the window. 746 launches (376 NEON, 370 AVX-512) and §4's
  Rotation check, every one exit 0.
- Smoke (NEON, W1@16 500 + 7i, 10⁻⁵): default ∇φ 0.83 ε; f = 100 0.80 ε; the model (S = 250) 0.14 ε (degrees
  133, 75, 44, 32×2 against the default's 131, 73, 43, 28×2).

## 2. The need (stage `need`)

Every launch's least f is in Appendix A: per class, tree and case, the worst of the six ε under each rule,
then the least f within target and within ε/2. Below, per case, is the largest least f over the two classes
and the two trees, against three scales: the default's S, the model's min(e^{Im kD}, |k|D/2) alone, and the
candidate's S (§5). "Covers" reads the candidate's S ≥ the least f. The grid of f is coarse: a
least f of 100 means f = 30 missed and f = 100 passed, so the true need lies in (30, 100].

| Re kD | Im kD | largest least f (over classes and trees) | the same within ε/2 | default S | model | candidate S | covers least f | covers ε/2's |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| 100 | 3 | 10 | 30 | 31.2 | 20.1 | 75 | yes | yes |
| 100 | 4 | 30 | 30 | 41.6 | 50 | 75.1 | yes | yes |
| 100 | 5 | 30 | 30 | 52 | 50.1 | 75.1 | yes | yes |
| 100 | 6 | 30 | 30 | 62.4 | 50.1 | 75.1 | yes | yes |
| 100 | 7 | 30 | 100 | 72.7 | 50.1 | 75.2 | yes | **no** |
| 100 | 8 | 30 | 100 | 83.1 | 50.2 | 83.1 | yes | **no** |
| 100 | 10 | 30 | 100 | 100 | 50.2 | 100 | yes | yes |
| 300 | 3 | 10 | 10 | 31.2 | 20.1 | 90 | yes | yes |
| 300 | 4 | 10 | 30 | 41.6 | 54.6 | 225 | yes | yes |
| 300 | 5 | 30 | 100 | 52 | 148 | 225 | yes | yes |
| 300 | 6 | 30 | 300 | 62.4 | 150 | 225 | yes | **no** |
| 300 | 7 | 100 | 300 | 72.7 | 150 | 225 | yes | **no** |
| 300 | 8 | 100 | 300 | 83.1 | 150 | 225 | yes | **no** |
| 300 | 10 | 100 | 100 | 100 | 150 | 225 | yes | yes |
| 500 | 3 | 10 | 100 | 31.2 | 20.1 | 90 | yes | **no** |
| 500 | 4 | 100 | 100 | 41.6 | 54.6 | 375 | yes | yes |
| 500 | 5 | 100 | 300 | 52 | 148 | 375 | yes | yes |
| 500 | 6 | 100 | 300 | 62.4 | 250 | 375 | yes | yes |
| 500 | 7 | 300 | > 1000 | 72.7 | 250 | 375 | yes | **no** |
| 500 | 8 | 100 | 300 | 83.1 | 250 | 375 | yes | yes |
| 500 | 10 | 100 | 300 | 100 | 250 | 375 | yes | yes |

Readings:
- The need grows with Re kD (largest 30, 100, 300 at Re kD = 100, 300, 500). At fixed Re kD it rises with
  Im kD to Im kD ≈ 7 and then stays flat or falls (500 + 8i and + 10i need 100). That is the model's shape:
  e^{Im kD} binds at small Im kD and |k|D/2 at large Im kD. At Re kD = 100 the measured need (≤ 30) stays
  below the model (50), and the default's ramp covers it everywhere.
- The two cases above the model are 500 + 4i (AVX-512 W1@16: the worst box at 10⁻⁸, 113 ε under the default,
  179 and 176 ε at f = 10 and 30, 2.09 ε at f = 100) and 500 + 7i (NEON W1: ∇φ 1.15 ε at f = 100 and
  0.52 ε at f = 300, both at 10⁻⁵ and 10⁻³; AVX-512 W1 1.12 ε at f = 100). Every other case lies at or below
  the model.
- Classes differ: W1@16's need at Re kD = 500 is 100 on AVX-512 and 10 on NEON (the trees differ in depth),
  and W1's need at 300 + 7i to + 10i is 100 on NEON and 30 on AVX-512.
- Within ε/2 the needs are about one step of the grid higher (300 at Re kD 300–500), and > 1000 once: NEON
  W1 500 + 7i, where f = 1000 misses at 10⁻³ (1.26 ε) while f = 300 passes (0.52 ε). f = 1000 misses at 10⁻³
  on NEON W1 at Re kD = 500 for Im kD 6, 7 and 8 (1.02–1.43 ε). There the deepest level (7, k a 3.4) runs
  the diagonal form on 29 of 34 classes at degree 15, against 34 of 34 at 13 under f = 300. A tighter ε_l is
  then not more accurate. This is the risk the plan named from CH5.1b §5. §8 passes it to CH5.4b's diagonal
  form item (A19).
- The default misses 4 runs of the need stage (and of the window, §6): ∇φ 1.10 ε (AVX-512 W1 500 + 7i,
  10⁻⁵), 1.09 and 1.29 ε (NEON W1 500 + 6i and + 7i, 10⁻⁵), the gate's M28 cases. The fourth is a box of
  113 ε (AVX-512 W1@16 500 + 4i, 10⁻⁸), which the gate did not run.

## 3. Pair evidence: the per-level scans (stage `scans`)

`helmholtz_calibrate --scan levels` (Rotation, pruning off) on NEON's W1@16 at 500 + 6i, 500 + 7i and
300 + 7i, D1's six ε. Each level's least degree within ε, with every other level at a high degree, minus the
rule's degree on that level, as the worst over the six ε (needed − p > 0: the rule is short):

| Re kD | Im kD | level | k a | default: needed − p | norm_12_0.1_100_1.7320508_0.8660254: needed − p |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 500 | 6 | 2 | 108 | -5 | -7 |
| 500 | 6 | 3 | 54.1 | -3 | -4 |
| 500 | 6 | 4 | 27.1 | -2 | -3 |
| 500 | 6 | 5 | 13.5 | -2 | -4 |
| 500 | 6 | 6 | 6.77 | +0 | -1 |
| 500 | 7 | 2 | 108 | -6 | -8 |
| 500 | 7 | 3 | 54.1 | -3 | -4 |
| 500 | 7 | 4 | 27.1 | -2 | -3 |
| 500 | 7 | 5 | 13.5 | -2 | -4 |
| 500 | 7 | 6 | 6.77 | +0 | -1 |
| 300 | 7 | 2 | 65 | -5 | -6 |
| 300 | 7 | 3 | 32.5 | -4 | -5 |
| 300 | 7 | 4 | 16.2 | -2 | -3 |
| 300 | 7 | 5 | 8.12 | -2 | -3 |
| 300 | 7 | 6 | 4.06 | +0 | -1 |

- default: short at ε on 0 of 90 (level, ε) points, at ε/2 on 2
- norm_12_0.1_100_1.7320508_0.8660254: short at ε on 0 of 90 (level, ε) points, at ε/2 on 0

The rule's degree on a level is the level's degree as run, on the waves' levels their resolving degree
(28 or 32). The candidate is short nowhere, at ε or at ε/2; its margin is 1–2 larger than the default's on
every level.

No level is short at ε under the default. The deepest level (6: k a 6.8 at Re kD 500, 4.1 at 300) has no
margin (+0) in all three cases, and the default is short on 2 points at ε/2. So a single level is not
under-resolved, as it was in CH5.1b (by up to 6). The fine levels sit at the edge, and their errors add up in the FMM.

## 4. What binds in the FMM

W1 500 + 7i on NEON at 10⁻⁵ (the gate's worst, 1.29 ε), ∇φ at §9.1's samples / over all targets, box:

| run | degrees by level | ∇φ / ε, samples | ∇φ / ε, all targets | worst box / ε |
| --- | --- | ---: | ---: | ---: |
| default (`--m2l defaults`) | 131, 73, 43, 28×3 | **1.29** | **1.93** | 52.8 |
| default, `--m2l rotation` | 131, 73, 43, 27, 19×2 | 0.79 | **1.78** | 51.7 |
| f = 100 | 132, 74, 43, 28×3 | **1.15** | **1.30** | 24.1 |
| f = 300 | 134, 75, 44, 32×3 | 0.21 | 0.22 | 1.00 |
| candidate (S = 375) | 134, 75, 44, 32×3 | 0.21 | 0.22 | 1.00 |

Under Rotation (the levels' own degrees, without the waves' raise to 28 on levels 5–7) the case still misses
over all targets, so the waves are not the cause on their own. Raising the degree of the three coarse levels
by 1 (f = 100) does not help. The fine levels' 28 → 32 does. On those levels the degree
is the waves' resolving degree (28 at iprec 3 for 10⁻⁷ ≤ ε_l < 10⁻⁶, 32 below 10⁻⁷, CH6.1g), so the need there is a step: ε_l < 10⁻⁷ at ε = 10⁻⁵, f > 100. The 10⁻⁸ box at AVX-512 W1@16 500 + 4i also
falls with the fine levels' degree: f = 100 raises them from 33 to 36 and the box from 113 to 2.09 ε. At 10⁻⁸
the waves sit at their 10⁻⁸ floor, so there it is the degree, not the waves' 28 → 32.

## 5. The term's form and its constants

`tetraleaf-exec` `helmholtz::degree` (opt-in; the default `CH5_1B_COMPLEX` keeps `norm: None`, bit for bit):

    S = max(min(F, max(1, c Im(k) a₀)), min(e^{s Im(k) a₀}, n |k| a₀)),   floored at 1,
    ε_l = ε min(1, e^{c₂ Im(k) a} / S),

with a₀ = D √3/2 the domain's circumradius, a the level's. The waves read the same ε_l
(`operator::wave_tolerance` passes |k̂₀| √3). In kD units, e^{s Im(k) a₀} = e^{(s √3/2) Im kD} and
n |k| a₀ = (n √3/2) |k|D. The model min(e^{Im kD}, |k|D/2) is s = 2/√3, n = 1/√3 (`FieldNorm::MODEL`). The
ramp stays the floor, so the term is never looser than the default.

The plan's rule: the model first; where a measured least f exceeds its S, raise n (then s) by the least
multiple in {1.5, 2, 3} that covers every case on both classes.
- 500 + 7i (least f 300; model 250, where |k|D/2 binds): n × 1.5 gives 375.
- 500 + 4i (least f 100; model 54.6, where e^{Im kD} binds, so n does not reach it): s × 1.5 gives
  min(e⁶, 375) = 375.

The candidate is `FieldNorm { rate: √3, size: √3/2 }`, i.e. S_norm = min(e^{1.5 Im kD}, 0.75 |k|D), with
CH5.1b's ramp (c = 12, c₂ = 0.10, F = 100): `--complex norm:12,0.1,100,1.7320508,0.8660254`. It covers
every case's least f within ε (§2's table). It does not cover the ε/2 margin at 100 + 7i and + 8i, 300 + 6i
to + 8i, 500 + 3i and 500 + 7i.

## 6. The window (stage `window`)

The candidate beside the default on W1 and W1@16, Re kD ∈ {100, …, 500} × Im kD ∈ {3, …, 10}, six ε, AVX-512
and NEON: 80 cases per class and rule, 480 runs each. Per class, tree and rule:

| class | tree | rule | launches | runs | runs outside | worst ℓ2 / ε | worst box / ε |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | default | 40 | 240 | 1 | **1.1** | 52.1 |
| AVX-512 | W1 | norm_12_0.1_100_1.7320508_0.8660254 | 40 | 240 | 0 | 0.313 | 7.18 |
| AVX-512 | W1@16 | default | 40 | 240 | 1 | 0.83 | **113** |
| AVX-512 | W1@16 | norm_12_0.1_100_1.7320508_0.8660254 | 40 | 240 | 0 | 0.201 | 27.1 |
| NEON | W1 | default | 40 | 240 | 2 | **1.29** | 61.6 |
| NEON | W1 | norm_12_0.1_100_1.7320508_0.8660254 | 40 | 240 | 0 | 0.674 | 13.3 |
| NEON | W1@16 | default | 40 | 240 | 0 | 0.829 | 28.3 |
| NEON | W1@16 | norm_12_0.1_100_1.7320508_0.8660254 | 40 | 240 | 0 | 0.21 | 7.01 |

Every run outside target over both stages (default only; no `f` rule is counted here, and the candidate has
none):

| class | tree | Re kD | Im kD | rule | ε | degrees | ℓ2 / ε φ, ∇φ | box / ε φ, ∇φ |
| --- | --- | ---: | ---: | --- | --- | --- | --- | --- |
| AVX-512 | W1 | 500 | 7 | default | 1e-5 | 0×2, 131, 73, 43, 28×2 | 0.00416, 1.1 | 0.03, 14.4 |
| AVX-512 | W1@16 | 500 | 4 | default | 1e-8 | 0×2, 139, 80, 48, 33×2 | 0.000947, 0.0843 | 0.64, 113 |
| NEON | W1 | 500 | 6 | default | 1e-5 | 0×2, 131, 73, 43, 28×3 | 0.00489, 1.09 | 0.06, 43.6 |
| NEON | W1 | 500 | 7 | default | 1e-5 | 0×2, 131, 73, 43, 28×3 | 0.00434, 1.29 | 0.07, 52.8 |

The candidate's worst cases, by ℓ2 then by box (Appendix B has every case):

| class | tree | case | default: worst ℓ2, box / ε (at ε) | candidate | default S | candidate S |
| --- | --- | --- | --- | --- | ---: | ---: |
| NEON | W1 | 500 + 7i | **1.29**, 52.8 (10⁻⁵) | 0.674, 12.2 (10⁻³) | 72.7 | 375 |
| NEON | W1 | 500 + 9i | 0.723, 57 (10⁻⁵) | 0.621, 13.2 (10⁻³) | 93.5 | 375 |
| NEON | W1 | 500 + 10i | 0.559, 32.6 (10⁻⁴) | 0.613, 13.3 (10⁻³) | 100 | 375 |
| AVX-512 | W1 | 500 + 7i | **1.1**, 20.3 (10⁻⁵) | 0.313, 6.65 (10⁻⁸) | 72.7 | 375 |
| AVX-512 | W1@16 | 500 + 6i | 0.734, 43 (10⁻⁵) | 0.139, 27.1 (10⁻⁷) | 62.4 | 375 |

The candidate's worst ℓ2 sits at 10⁻³ on NEON's W1 at Re kD = 500 (0.61–0.67 ε for Im kD 6–10). That is
where f = 300 gives 0.52 ε and f = 1000 misses (§2). The candidate's S = 375 there lies between the two, and
its margin at 10⁻³ is the smallest in the window. A larger S would move it towards f = 1000's misses
(§8).

## 7. Degrees and cost (indicative)

Degrees at 10⁻⁵ by level from 0, NEON's W1 (window launches; AVX-512's trees are one level shallower in
places, with the same degrees level for level):

| Re kD | Im kD | default | candidate |
| ---: | --- | --- | --- |
| 100 | 3–10 | 0, 0, 36–37, 28×3 | 0, 0, 37, 28×3 |
| 200 | 3 | 0, 0, 60, 36, 28×3 | 0, 0, 62, 37, 28×3 |
| 200 | 4–10 | 0, 0, 61–62, 36–37, 28×3 | 0, 0, 62, 37, 32×3 |
| 300 | 3 | 0, 0, 84, 48, 30, 28×2 | 0, 0, 85, 49, 30, 28×2 |
| 300 | 4–10 | 0, 0, 84–85, 49, 30, 28×2 | 0, 0, 86, 50, 32×3 |
| 400 | 3 | 0, 0, 107, 60, 36, 28×3 | 0, 0, 109, 62, 37, 28×3 |
| 400 | 4–10 | 0, 0, 108–109, 61–62, 36–37, 28×3 | 0, 0, 110, 63, 38, 32×3 |
| 500 | 3 | 0, 0, 130, 72, 42, 28×3 | 0, 0, 132, 74, 43, 28×3 |
| 500 | 4–10 | 0, 0, 131–132, 73–74, 43, 28×3 | 0, 0, 134, 75, 44, 32×3 |

The coarse levels rise by 1–3. The fine levels move from 28 to 32 wherever S > 100 (ε_l < 10⁻⁷ at
10⁻⁵): Re kD ≥ 200 from Im kD = 4. At Im kD = 3 the candidate keeps 28 (S = 90). At Re kD = 100 its S
(75–100) is the default's ramp or just above it, and it changes little.

Build plus evaluation, candidate over default, from the accuracy launches (one launch per rule and case, the
same job, not interleaved, so not a timing; B26's A B B A is CH5.4b's):

| class | tree | runs | norm_12_0.1_100_1.7320508_0.8660254 / default: geometric mean | largest |
| --- | --- | ---: | ---: | ---: |
| AVX-512 | W1 | 240 | 1.07 | 1.37 |
| AVX-512 | W1@16 | 240 | 1.07 | 1.77 |
| NEON | W1 | 240 | 1.05 | 2.21 |
| NEON | W1@16 | 240 | 1.05 | 1.25 |

Every ratio above 1.3 is at Re kD = 200, in launches of 0.5–2.2 s, where the fine levels' 28 → 32 is most of
the work. At Re kD = 500 the geometric means are 1.06–1.09 and the largest is 1.29 (AVX-512 W1).

## 8. For CH5.4b

- **The margin at 10⁻³ on NEON's W1, Re kD = 500.** f = 1000 misses there (1.02–1.43 ε, Im kD 6–8) while
  f = 300 passes. In those runs the deepest level's diagonal form keeps 29 of 34 classes at degree 15 against
  34 of 34 at 13. The candidate (S = 375) reads 0.61–0.67 ε. CH5.4b's item on the diagonal form's added
  error (A19) should start here: a bound or a cap of S at large ε, and the reason a tighter ε_l gives a larger
  error.
- **Strong damping.** n |k| a₀ grows with |k|: at 30 + 1000i the candidate's S is 0.75 · 1000 = 750, where
  CH5.1b measured needs of 10–100 (Im kD 100–300). The scan to Im kD = 1,000 (M29) and the cost there are
  CH5.4b's, and its sign-off may cap S.
- **AVX2** has not run (CH5.4b's first item). The trees' depth reads the class, and W1@16's need at Re kD = 500
  is 100 on AVX-512 and 10 on NEON.
- **The ε/2 margin** is not covered at 7 of 21 cases (§2). The plan's rule reads the least f within ε.
  Margins are thin in places: NEON W1 500 + 6i passes at f = 100 with 0.999 ε. The factor on s rests on one
  case, AVX-512 W1@16's 10⁻⁸ box at 500 + 4i, and no pair scan covers 500 + 4i (the scans ran 500 + 6i,
  500 + 7i and 300 + 7i on NEON). A covering S is not itself evidence (f = 1000 misses at 10⁻³); the window
  runs are.
- **The calibrations a changed default re-opens** (the five rules' fourth, for CH5.4b when it switches the
  default): CH5.1b §9's list. That is complex k's degrees under `CH5_1B_COMPLEX`, and the waves' and the
  form's choices measured under it (CH5.1c1–c2's radii and `DIAGONAL_RATIO`, CH5.2's weak damping, CH5.3's
  FMM3D comparison). No default changes here.

## 9. What does not change

The default (`ComplexDegrees::Scaled(CH5_1B_COMPLEX)`, `norm: None`): every output bit for bit
(`tests/helmholtz/degree.rs`'s by-hand cases with `norm: None` at |k| a₀ ∈ {0.1, 10³, 10⁶}, and the
plane-wave test). Real k and Yukawa are untouched (the degrees are equal at Im k = 0 and on Yukawa in
`complex_degrees_with_the_field_norm`). No Laplace path is touched.

## 10. Questions for sign-off

Signed off 2026-12-07, the user: "Q1–3 as recommended".

1. **The form and its constants as CH5.4b's candidate.** `FieldNorm { rate: √3, size: √3/2 }` with
   CH5.1b's ramp (c = 12, c₂ = 0.10, F = 100), i.e. S = max(ramp, min(e^{1.5 Im kD}, 0.75 |k|D)). These are
   the model's constants × 1.5, set by 500 + 4i (AVX-512 W1@16) and 500 + 7i (both classes). Recommended:
   yes. Alternatives: the model's constants (they miss 2 of 21 cases' needs); × 2 (it would cover the ε/2
   margin at more cases, but it moves the 10⁻³ runs towards f = 1000's misses).
2. **The 10⁻³ margin and f = 1000's misses go to CH5.4b's A19 item** (§8), as a line in CH5.4b's *Done
   when*. Recommended: yes.
3. **The default stays unchanged in CH5.4a** (as planned). CH5.4b switches it after its verification.
   Recommended: yes.

## Appendix A. The need: every launch

Per class, tree and case: under each rule the worst ℓ2 and box over ε over D1's six ε (at the ε where the
worse one falls), the least f within target and within ε/2, and the scales.

| class | tree | Re kD | Im kD | default: ℓ2, box / ε (at ε) | f10: ℓ2, box / ε (at ε) | f30: ℓ2, box / ε (at ε) | f100: ℓ2, box / ε (at ε) | f300: ℓ2, box / ε (at ε) | f1000: ℓ2, box / ε (at ε) | least f | least f, ε/2 | default S | model | candidate S |
| --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| AVX-512 | W1 | 100 | 3 | 0.147, 3.1 (1e-4) | 0.542, 12.1 (1e-5) | 0.147, 3.1 (1e-4) | 0.0542, 1.21 (1e-4) | 0.0222, 0.7 (1e-8) | 0.019, 0.19 (1e-8) | 10 | 30 | 31.2 | 20.1 | 75 |
| AVX-512 | W1 | 100 | 4 | 0.101, 3.58 (1e-4) | **1.01**, 22.4 (1e-5) | 0.27, 5.66 (1e-4) | 0.101, 2.24 (1e-4) | 0.027, 1 (1e-3) | 0.0158, 0.26 (1e-4) | 30 | 30 | 41.6 | 50 | 75.1 |
| AVX-512 | W1 | 100 | 5 | 0.14, 3.59 (1e-4) | **1.4**, 31.1 (1e-5) | 0.373, 7.78 (1e-4) | 0.14, 3.11 (1e-4) | 0.0373, 1.07 (1e-3) | 0.014, 0.31 (1e-3) | 30 | 30 | 52 | 50.1 | 75.1 |
| AVX-512 | W1 | 100 | 6 | 0.16, 3.55 (1e-4) | **1.6**, 35.5 (1e-5) | 0.423, 8.78 (1e-4) | 0.16, 3.55 (1e-4) | 0.0423, 0.96 (1e-3) | 0.016, 0.35 (1e-3) | 30 | 30 | 62.4 | 50.1 | 75.1 |
| AVX-512 | W1 | 100 | 7 | 0.167, 3.72 (1e-4) | **1.67**, 37.2 (1e-5) | 0.441, 9.11 (1e-4) | 0.167, 3.72 (1e-4) | 0.0441, 0.91 (1e-3) | 0.0167, 0.37 (1e-3) | 30 | 30 | 72.7 | 50.1 | 75.2 |
| AVX-512 | W1 | 100 | 8 | 0.17, 3.77 (1e-4) | **1.7**, 37.7 (1e-5) | 0.445, 9.16 (1e-4) | 0.17, 3.77 (1e-4) | 0.0445, 0.92 (1e-3) | 0.017, 0.38 (1e-3) | 30 | 30 | 83.1 | 50.2 | 83.1 |
| AVX-512 | W1 | 100 | 10 | 0.171, 3.77 (1e-4) | **1.71**, 37.8 (1e-5) | 0.441, 9.02 (1e-4) | 0.171, 3.77 (1e-4) | 0.0441, 0.9 (1e-3) | 0.0171, 0.38 (1e-3) | 30 | 30 | 100 | 50.2 | 100 |
| AVX-512 | W1 | 300 | 3 | 0.0839, 5.03 (1e-5) | 0.173, 34.5 (1e-6) | 0.0839, 5.03 (1e-5) | 0.0335, 3.5 (1e-5) | 0.0238, 0.51 (1e-8) | 0.0238, 0.35 (1e-8) | 10 | 10 | 31.2 | 20.1 | 90 |
| AVX-512 | W1 | 300 | 4 | 0.0823, 8.38 (1e-8) | 0.387, 78 (1e-6) | 0.182, 11.3 (1e-5) | 0.0649, 7.79 (1e-5) | 0.0528, 1.15 (1e-6) | 0.0518, 0.8 (1e-6) | 10 | 30 | 41.6 | 54.6 | 225 |
| AVX-512 | W1 | 300 | 5 | 0.138, 15.8 (1e-8) | 0.715, **145** (1e-6) | 0.335, 21 (1e-5) | 0.116, 14.5 (1e-5) | 0.0941, 2.1 (1e-6) | 0.0949, 1.47 (1e-6) | 30 | 30 | 52 | 148 | 225 |
| AVX-512 | W1 | 300 | 6 | 0.197, 23.1 (1e-8) | **1.04**, **211** (1e-6) | 0.484, 30.8 (1e-5) | 0.185, 21.1 (1e-5) | 0.143, 3.07 (1e-6) | 0.144, 2.14 (1e-6) | 30 | 30 | 62.4 | 150 | 225 |
| AVX-512 | W1 | 300 | 7 | 0.196, 25.4 (1e-5) | **1.24**, **254** (1e-6) | 0.576, 37.2 (1e-5) | 0.215, 25.4 (1e-5) | 0.187, 3.71 (1e-8) | 0.185, 2.56 (1e-8) | 30 | 100 | 72.7 | 150 | 225 |
| AVX-512 | W1 | 300 | 8 | 0.215, 27.5 (1e-5) | **1.33**, **275** (1e-6) | 0.615, 40.4 (1e-5) | 0.223, 27.4 (1e-5) | 0.189, 4.04 (1e-8) | 0.187, 2.75 (1e-8) | 30 | 100 | 83.1 | 150 | 225 |
| AVX-512 | W1 | 300 | 10 | 0.183, 28.6 (1e-5) | **1.38**, **287** (1e-6) | 0.629, 42.6 (1e-5) | 0.227, 28.6 (1e-5) | 0.172, 4.26 (1e-8) | 0.171, 2.87 (1e-8) | 30 | 100 | 100 | 150 | 225 |
| AVX-512 | W1 | 500 | 3 | 0.119, 7.22 (1e-5) | 0.205, 16.4 (1e-5) | 0.119, 7.22 (1e-5) | 0.115, 1.64 (1e-5) | 0.041, 0.74 (1e-7) | 0.0405, 0.17 (1e-7) | 10 | 10 | 31.2 | 20.1 | 90 |
| AVX-512 | W1 | 500 | 4 | 0.307, 15 (1e-5) | 0.523, 42 (1e-5) | 0.312, 18.5 (1e-5) | 0.298, 4.2 (1e-5) | 0.0484, 1.85 (1e-8) | 0.0689, 0.42 (1e-8) | 10 | 30 | 41.6 | 54.6 | 375 |
| AVX-512 | W1 | 500 | 5 | 0.591, 15.4 (1e-5) | **1.17**, 94.5 (1e-5) | 0.612, 41.6 (1e-5) | 0.561, 9.45 (1e-5) | 0.105, 4.16 (1e-5) | 0.105, 0.94 (1e-5) | 30 | 300 | 52 | 148 | 375 |
| AVX-512 | W1 | 500 | 6 | 0.956, 16.9 (1e-5) | **1.93**, **156** (1e-5) | 0.985, 68.5 (1e-5) | 0.964, 15.6 (1e-5) | 0.171, 6.86 (1e-5) | 0.171, 1.56 (1e-5) | 30 | 300 | 62.4 | 250 | 375 |
| AVX-512 | W1 | 500 | 7 | **1.1**, 20.3 (1e-5) | **2.32**, **189** (1e-5) | **1.13**, 83 (1e-5) | **1.12**, 18.9 (1e-5) | 0.313, 8.3 (1e-8) | 0.305, 1.89 (1e-8) | 300 | 300 | 72.7 | 250 | 375 |
| AVX-512 | W1 | 500 | 8 | 0.322, 21.4 (1e-8) | **2.46**, **201** (1e-5) | 0.952, 87.8 (1e-8) | 0.312, 20.1 (1e-8) | 0.31, 8.78 (1e-8) | 0.303, 2.01 (1e-8) | 30 | 100 | 83.1 | 250 | 375 |
| AVX-512 | W1 | 500 | 10 | 0.319, 20.6 (1e-4) | **2.51**, **206** (1e-5) | 0.975, 89.8 (1e-8) | 0.284, 20.6 (1e-8) | 0.285, 8.98 (1e-8) | 0.275, 2.06 (1e-8) | 30 | 100 | 100 | 250 | 375 |
| AVX-512 | W1@16 | 100 | 3 | 0.117, 4.31 (1e-4) | 0.433, 17 (1e-5) | 0.129, 4.45 (1e-4) | 0.0433, 1.7 (1e-4) | 0.0286, 0.77 (1e-8) | 0.0272, 0.2 (1e-8) | 10 | 10 | 31.2 | 20.1 | 75 |
| AVX-512 | W1@16 | 100 | 4 | 0.0954, 4.4 (1e-3) | 0.804, 31.7 (1e-5) | 0.239, 8.26 (1e-4) | 0.0804, 3.17 (1e-4) | 0.0708, 1.1 (1e-8) | 0.0693, 0.32 (1e-8) | 10 | 30 | 41.6 | 50 | 75.1 |
| AVX-512 | W1@16 | 100 | 5 | 0.132, 6.12 (1e-3) | **1.11**, 44.1 (1e-5) | 0.331, 11.5 (1e-4) | 0.111, 4.41 (1e-4) | 0.0906, 1.18 (1e-8) | 0.0891, 0.44 (1e-8) | 30 | 30 | 52 | 50.1 | 75.1 |
| AVX-512 | W1@16 | 100 | 6 | 0.149, 5.81 (1e-3) | **1.27**, 50.4 (1e-5) | 0.376, 13.1 (1e-4) | 0.127, 5.04 (1e-4) | 0.0958, 1.31 (1e-8) | 0.0945, 0.5 (1e-8) | 30 | 30 | 62.4 | 50.1 | 75.1 |
| AVX-512 | W1@16 | 100 | 7 | 0.132, 5.71 (1e-4) | **1.32**, 53.1 (1e-5) | 0.393, 13.7 (1e-4) | 0.132, 5.31 (1e-4) | 0.0965, 1.37 (1e-8) | 0.0958, 0.53 (1e-8) | 30 | 30 | 72.7 | 50.1 | 75.2 |
| AVX-512 | W1@16 | 100 | 8 | 0.134, 5.41 (1e-4) | **1.34**, 54.1 (1e-5) | 0.398, 13.9 (1e-4) | 0.134, 5.41 (1e-4) | 0.0892, 1.39 (1e-8) | 0.0887, 0.54 (1e-8) | 30 | 30 | 83.1 | 50.2 | 83.1 |
| AVX-512 | W1@16 | 100 | 10 | 0.135, 5.49 (1e-4) | **1.35**, 54.9 (1e-5) | 0.397, 14.1 (1e-4) | 0.135, 5.49 (1e-4) | 0.0799, 1.41 (1e-8) | 0.0797, 0.55 (1e-8) | 30 | 30 | 100 | 50.2 | 100 |
| AVX-512 | W1@16 | 300 | 3 | 0.0626, 6.78 (1e-8) | 0.232, 40.2 (1e-6) | 0.0626, 6.78 (1e-8) | 0.0341, 4.03 (1e-5) | 0.0249, 0.68 (1e-8) | 0.0251, 0.4 (1e-8) | 10 | 10 | 31.2 | 20.1 | 90 |
| AVX-512 | W1@16 | 300 | 4 | 0.0728, 15.1 (1e-8) | 0.517, 89.6 (1e-6) | 0.138, 15.1 (1e-8) | 0.0763, 8.96 (1e-5) | 0.0518, 1.51 (1e-6) | 0.0522, 0.9 (1e-8) | 10 | 30 | 41.6 | 54.6 | 225 |
| AVX-512 | W1@16 | 300 | 5 | 0.127, 27.1 (1e-8) | 0.931, **161** (1e-6) | 0.248, 27.2 (1e-8) | 0.14, 16.1 (1e-5) | 0.0894, 2.73 (1e-6) | 0.0878, 1.61 (1e-6) | 30 | 30 | 52 | 148 | 225 |
| AVX-512 | W1@16 | 300 | 6 | 0.172, 37.7 (1e-8) | **1.3**, **223** (1e-6) | 0.344, 37.8 (1e-8) | 0.196, 22.3 (1e-5) | 0.129, 3.78 (1e-6) | 0.129, 2.23 (1e-6) | 30 | 30 | 62.4 | 150 | 225 |
| AVX-512 | W1@16 | 300 | 7 | 0.185, 26.6 (1e-8) | **1.5**, **260** (1e-6) | 0.398, 43.8 (1e-8) | 0.222, 25.9 (1e-5) | 0.172, 4.39 (1e-8) | 0.171, 2.59 (1e-8) | 30 | 30 | 72.7 | 150 | 225 |
| AVX-512 | W1@16 | 300 | 8 | 0.185, 28.2 (1e-8) | **1.6**, **275** (1e-6) | 0.421, 46.4 (1e-8) | 0.224, 27.5 (1e-5) | 0.171, 4.64 (1e-8) | 0.17, 2.75 (1e-8) | 30 | 30 | 83.1 | 150 | 225 |
| AVX-512 | W1@16 | 300 | 10 | 0.171, 29.1 (1e-8) | **1.64**, **283** (1e-6) | 0.432, 47.9 (1e-8) | 0.235, 28.3 (1e-5) | 0.156, 4.79 (1e-8) | 0.155, 2.83 (1e-8) | 30 | 30 | 100 | 150 | 225 |
| AVX-512 | W1@16 | 500 | 3 | 0.111, 65.5 (1e-8) | 0.113, 66.9 (1e-8) | 0.111, 65.5 (1e-8) | 0.108, 6.69 (1e-5) | 0.0441, 6.54 (1e-7) | 0.0433, 0.67 (1e-7) | 10 | 100 | 31.2 | 20.1 | 90 |
| AVX-512 | W1@16 | 500 | 4 | 0.278, **113** (1e-8) | 0.274, **179** (1e-8) | 0.284, **176** (1e-8) | 0.274, 17.9 (1e-5) | 0.0546, 17.6 (1e-7) | 0.0801, 1.8 (1e-8) | 100 | 100 | 41.6 | 54.6 | 375 |
| AVX-512 | W1@16 | 500 | 5 | 0.678, 36.9 (1e-5) | 0.534, **362** (1e-8) | 0.685, **357** (1e-8) | 0.662, 36.2 (1e-5) | 0.116, 35.7 (1e-7) | 0.12, 3.62 (1e-5) | 100 | 300 | 52 | 148 | 375 |
| AVX-512 | W1@16 | 500 | 6 | 0.734, 43 (1e-5) | 0.61, **427** (1e-8) | 0.744, **421** (1e-8) | 0.737, 42.7 (1e-5) | 0.139, 42.1 (1e-7) | 0.142, 4.27 (1e-5) | 100 | 300 | 62.4 | 250 | 375 |
| AVX-512 | W1@16 | 500 | 7 | 0.83, 42.6 (1e-5) | 0.581, **424** (1e-8) | 0.81, **419** (1e-8) | 0.8, 42.4 (1e-5) | 0.201, 41.9 (1e-7) | 0.197, 4.24 (1e-8) | 100 | 300 | 72.7 | 250 | 375 |
| AVX-512 | W1@16 | 500 | 8 | 0.192, 42.1 (1e-7) | 0.56, **420** (1e-8) | 0.509, **415** (1e-8) | 0.19, 41.9 (1e-7) | 0.188, 41.5 (1e-7) | 0.182, 4.19 (1e-8) | 100 | 100 | 83.1 | 250 | 375 |
| AVX-512 | W1@16 | 500 | 10 | 0.167, 41.9 (1e-7) | 0.537, **419** (1e-8) | 0.506, **414** (1e-8) | 0.167, 41.9 (1e-7) | 0.166, 41.5 (1e-7) | 0.161, 4.19 (1e-8) | 100 | 100 | 100 | 250 | 375 |
| NEON | W1 | 100 | 3 | 0.167, 3.84 (1e-4) | 0.616, 12.2 (1e-5) | 0.167, 3.84 (1e-4) | 0.0616, 1.22 (1e-4) | 0.024, 0.71 (1e-8) | 0.021, 0.19 (1e-8) | 10 | 30 | 31.2 | 20.1 | 75 |
| NEON | W1 | 100 | 4 | 0.114, 3.58 (1e-4) | **1.14**, 22.8 (1e-5) | 0.307, 7.13 (1e-4) | 0.114, 2.28 (1e-4) | 0.0307, 0.99 (1e-3) | 0.016, 0.26 (1e-4) | 30 | 30 | 41.6 | 50 | 75.1 |
| NEON | W1 | 100 | 5 | 0.159, 4.76 (1e-4) | **1.59**, 32 (1e-5) | 0.424, 9.94 (1e-4) | 0.159, 3.2 (1e-4) | 0.0424, 1.07 (1e-3) | 0.0159, 0.32 (1e-3) | 30 | 30 | 52 | 50.1 | 75.1 |
| NEON | W1 | 100 | 6 | 0.181, 3.68 (1e-4) | **1.81**, 36.8 (1e-5) | 0.481, 11.4 (1e-4) | 0.181, 3.68 (1e-4) | 0.0481, 1.14 (1e-3) | 0.0181, 0.37 (1e-3) | 30 | 30 | 62.4 | 50.1 | 75.1 |
| NEON | W1 | 100 | 7 | 0.19, 3.88 (1e-4) | **1.9**, 38.8 (1e-5) | 0.501, 11.9 (1e-4) | 0.19, 3.88 (1e-4) | 0.0501, 1.19 (1e-3) | 0.019, 0.39 (1e-3) | 30 | 100 | 72.7 | 50.1 | 75.2 |
| NEON | W1 | 100 | 8 | 0.193, 3.97 (1e-4) | **1.93**, 39.7 (1e-5) | 0.506, 12.1 (1e-4) | 0.193, 3.97 (1e-4) | 0.0506, 1.21 (1e-3) | 0.0193, 0.4 (1e-3) | 30 | 100 | 83.1 | 50.2 | 83.1 |
| NEON | W1 | 100 | 10 | 0.193, 4.05 (1e-4) | **1.93**, 40.5 (1e-5) | 0.501, 12.2 (1e-4) | 0.193, 4.05 (1e-4) | 0.0501, 1.22 (1e-3) | 0.0193, 0.4 (1e-3) | 30 | 100 | 100 | 50.2 | 100 |
| NEON | W1 | 300 | 3 | 0.116, 6.13 (1e-3) | 0.349, 38 (1e-6) | 0.158, 8.46 (1e-4) | 0.112, 3.79 (1e-4) | 0.0245, 0.85 (1e-8) | 0.0247, 0.38 (1e-8) | 10 | 10 | 31.2 | 20.1 | 90 |
| NEON | W1 | 300 | 4 | 0.254, 8.58 (1e-3) | 0.786, 85.8 (1e-6) | 0.355, 19.1 (1e-4) | 0.304, 8.56 (1e-4) | 0.0522, 1.91 (1e-6) | 0.0523, 0.86 (1e-8) | 10 | 30 | 41.6 | 54.6 | 225 |
| NEON | W1 | 300 | 5 | 0.438, 15.9 (1e-4) | **1.46**, **159** (1e-6) | 0.658, 35.4 (1e-4) | 0.492, 15.9 (1e-4) | 0.0945, 3.54 (1e-6) | 0.0949, 1.59 (1e-6) | 30 | 100 | 52 | 148 | 225 |
| NEON | W1 | 300 | 6 | 0.762, 23.2 (1e-4) | **2.12**, **232** (1e-6) | 0.958, 51.6 (1e-4) | 0.747, 23.2 (1e-4) | 0.143, 5.16 (1e-6) | 0.144, 2.32 (1e-6) | 30 | 300 | 62.4 | 150 | 225 |
| NEON | W1 | 300 | 7 | 0.907, 27.9 (1e-4) | **2.54**, **279** (1e-6) | **1.15**, 62 (1e-4) | 0.907, 27.8 (1e-4) | 0.194, 6.19 (1e-8) | 0.208, 2.78 (1e-8) | 100 | 300 | 72.7 | 150 | 225 |
| NEON | W1 | 300 | 8 | 0.919, 30.1 (1e-4) | **2.73**, **301** (1e-6) | **1.24**, 66.9 (1e-4) | 0.919, 30.1 (1e-4) | 0.196, 6.69 (1e-8) | 0.258, 3.01 (1e-8) | 100 | 300 | 83.1 | 150 | 225 |
| NEON | W1 | 300 | 10 | 0.283, 31.4 (1e-5) | **2.83**, **314** (1e-6) | **1.29**, 69.8 (1e-4) | 0.283, 31.4 (1e-5) | 0.226, 6.98 (1e-8) | 0.226, 3.14 (1e-8) | 100 | 100 | 100 | 150 | 225 |
| NEON | W1 | 500 | 3 | 0.158, 10.7 (1e-5) | 0.402, 26.1 (1e-5) | 0.296, 10.7 (1e-4) | 0.118, 2.61 (1e-5) | 0.0409, 1.07 (1e-7) | 0.107, 0.44 (1e-3) | 10 | 10 | 31.2 | 20.1 | 90 |
| NEON | W1 | 500 | 4 | 0.412, 27.4 (1e-5) | **1.02**, 66.7 (1e-5) | 0.412, 27.4 (1e-5) | 0.31, 6.67 (1e-5) | 0.0817, 2.77 (1e-3) | 0.289, 1.24 (1e-3) | 30 | 30 | 41.6 | 54.6 | 375 |
| NEON | W1 | 500 | 5 | 0.842, 61.6 (1e-5) | **2.3**, **150** (1e-5) | 0.88, 61.5 (1e-4) | 0.593, 15 (1e-5) | 0.222, 6.15 (1e-3) | 0.672, 2.95 (1e-3) | 30 | 300 | 52 | 148 | 375 |
| NEON | W1 | 500 | 6 | **1.09**, 43.6 (1e-5) | **3.82**, **247** (1e-5) | **1.45**, **101** (1e-4) | 0.999, 24.7 (1e-5) | 0.268, 10.1 (1e-3) | **1.02**, 6.02 (1e-3) | 100 | 300 | 62.4 | 250 | 375 |
| NEON | W1 | 500 | 7 | **1.29**, 52.8 (1e-5) | **4.59**, **299** (1e-5) | **1.75**, **123** (1e-4) | **1.15**, 29.9 (1e-5) | 0.523, 12.7 (1e-3) | **1.26**, 5.01 (1e-3) | 300 | > 1000 | 72.7 | 250 | 375 |
| NEON | W1 | 500 | 8 | 0.71, 56 (1e-5) | **4.86**, **317** (1e-5) | **1.86**, **130** (1e-4) | 0.51, 31.7 (1e-4) | 0.368, 13.2 (1e-3) | **1.43**, 5.12 (1e-3) | 100 | 300 | 83.1 | 250 | 375 |
| NEON | W1 | 500 | 10 | 0.559, 32.6 (1e-4) | **4.99**, **326** (1e-5) | **1.91**, **133** (1e-4) | 0.52, 32.6 (1e-4) | 0.346, 13.3 (1e-3) | 0.282, 3.26 (1e-8) | 100 | 300 | 100 | 250 | 375 |
| NEON | W1@16 | 100 | 3 | 0.117, 4.31 (1e-4) | 0.433, 17 (1e-5) | 0.131, 4.45 (1e-4) | 0.0433, 1.7 (1e-4) | 0.0299, 0.77 (1e-8) | 0.0285, 0.2 (1e-8) | 10 | 10 | 31.2 | 20.1 | 75 |
| NEON | W1@16 | 100 | 4 | 0.108, 4.4 (1e-3) | 0.804, 31.7 (1e-5) | 0.242, 8.26 (1e-4) | 0.0804, 3.17 (1e-4) | 0.0717, 1.1 (1e-8) | 0.0702, 0.32 (1e-8) | 10 | 30 | 41.6 | 50 | 75.1 |
| NEON | W1@16 | 100 | 5 | 0.149, 6.12 (1e-3) | **1.11**, 44.1 (1e-5) | 0.335, 11.5 (1e-4) | 0.111, 4.41 (1e-4) | 0.0911, 1.18 (1e-8) | 0.0896, 0.44 (1e-8) | 30 | 30 | 52 | 50.1 | 75.1 |
| NEON | W1@16 | 100 | 6 | 0.168, 5.7 (1e-3) | **1.27**, 50.4 (1e-5) | 0.381, 13.1 (1e-4) | 0.127, 5.04 (1e-4) | 0.096, 1.31 (1e-8) | 0.0947, 0.5 (1e-8) | 30 | 30 | 62.4 | 50.1 | 75.1 |
| NEON | W1@16 | 100 | 7 | 0.132, 5.85 (1e-3) | **1.32**, 53.1 (1e-5) | 0.398, 13.7 (1e-4) | 0.132, 5.31 (1e-4) | 0.0968, 1.37 (1e-8) | 0.0962, 0.53 (1e-8) | 30 | 30 | 72.7 | 50.1 | 75.2 |
| NEON | W1@16 | 100 | 8 | 0.134, 5.41 (1e-4) | **1.34**, 54.1 (1e-5) | 0.403, 13.9 (1e-4) | 0.134, 5.41 (1e-4) | 0.0894, 1.39 (1e-8) | 0.089, 0.54 (1e-8) | 30 | 30 | 83.1 | 50.2 | 83.1 |
| NEON | W1@16 | 100 | 10 | 0.135, 5.49 (1e-4) | **1.35**, 54.9 (1e-5) | 0.402, 14.1 (1e-4) | 0.135, 5.49 (1e-4) | 0.0799, 1.41 (1e-8) | 0.0797, 0.55 (1e-8) | 30 | 30 | 100 | 50.2 | 100 |
| NEON | W1@16 | 300 | 3 | 0.0759, 5.75 (1e-3) | 0.276, 40.2 (1e-6) | 0.0759, 5.75 (1e-3) | 0.0342, 4.03 (1e-5) | 0.0249, 0.68 (1e-8) | 0.0251, 0.4 (1e-8) | 10 | 10 | 31.2 | 20.1 | 90 |
| NEON | W1@16 | 300 | 4 | 0.161, 8.96 (1e-3) | 0.616, 89.6 (1e-6) | 0.168, 12.8 (1e-3) | 0.0764, 8.97 (1e-5) | 0.0518, 1.51 (1e-8) | 0.0522, 0.9 (1e-8) | 10 | 30 | 41.6 | 54.6 | 225 |
| NEON | W1@16 | 300 | 5 | 0.132, 16.1 (1e-5) | **1.11**, **161** (1e-6) | 0.302, 23 (1e-3) | 0.139, 16.1 (1e-5) | 0.0894, 2.73 (1e-6) | 0.0879, 1.61 (1e-6) | 30 | 30 | 52 | 148 | 225 |
| NEON | W1@16 | 300 | 6 | 0.177, 22.3 (1e-5) | **1.54**, **223** (1e-6) | 0.42, 31.9 (1e-3) | 0.195, 22.3 (1e-5) | 0.129, 3.78 (1e-6) | 0.128, 2.23 (1e-6) | 30 | 30 | 62.4 | 150 | 225 |
| NEON | W1@16 | 300 | 7 | 0.183, 25.9 (1e-5) | **1.79**, **260** (1e-6) | 0.487, 37.2 (1e-3) | 0.222, 25.9 (1e-5) | 0.172, 4.39 (1e-8) | 0.183, 2.59 (1e-8) | 30 | 30 | 72.7 | 150 | 225 |
| NEON | W1@16 | 300 | 8 | 0.19, 27.5 (1e-5) | **1.9**, **275** (1e-6) | 0.516, 39.7 (1e-3) | 0.224, 27.5 (1e-5) | 0.171, 3.97 (1e-8) | 0.225, 2.75 (1e-8) | 30 | 100 | 83.1 | 150 | 225 |
| NEON | W1@16 | 300 | 10 | 0.196, 28.3 (1e-5) | **1.96**, **283** (1e-6) | 0.53, 41.4 (1e-3) | 0.235, 28.3 (1e-5) | 0.195, 4.14 (1e-8) | 0.195, 2.83 (1e-8) | 30 | 100 | 100 | 150 | 225 |
| NEON | W1@16 | 500 | 3 | 0.111, 12.5 (1e-8) | 0.109, 14.4 (1e-8) | 0.111, 12.5 (1e-8) | 0.108, 1.44 (1e-5) | 0.0443, 1.24 (1e-7) | 0.0432, 0.19 (1e-7) | 10 | 10 | 31.2 | 20.1 | 90 |
| NEON | W1@16 | 500 | 4 | 0.277, 14.4 (1e-5) | 0.259, 38.8 (1e-8) | 0.283, 34.8 (1e-8) | 0.275, 3.87 (1e-5) | 0.0548, 3.48 (1e-5) | 0.08, 0.44 (1e-8) | 10 | 10 | 41.6 | 54.6 | 375 |
| NEON | W1@16 | 500 | 5 | 0.678, 16 (1e-5) | 0.498, 77.7 (1e-8) | 0.685, 70.6 (1e-8) | 0.663, 7.73 (1e-5) | 0.116, 7.06 (1e-5) | 0.129, 0.79 (1e-8) | 10 | 300 | 52 | 148 | 375 |
| NEON | W1@16 | 500 | 6 | 0.734, 19 (1e-5) | 0.562, 91.5 (1e-8) | 0.745, 84 (1e-8) | 0.737, 9.13 (1e-5) | 0.139, 8.4 (1e-5) | 0.144, 0.93 (1e-8) | 10 | 300 | 62.4 | 250 | 375 |
| NEON | W1@16 | 500 | 7 | 0.829, 7.44 (1e-5) | 0.553, 71.8 (1e-8) | 0.811, 64.6 (1e-5) | 0.8, 7.17 (1e-5) | 0.201, 6.46 (1e-8) | 0.201, 0.72 (1e-8) | 10 | 300 | 72.7 | 250 | 375 |
| NEON | W1@16 | 500 | 8 | 0.192, 7.27 (1e-8) | 0.525, 71.2 (1e-8) | 0.474, 64.6 (1e-8) | 0.19, 7.09 (1e-8) | 0.188, 6.46 (1e-8) | 0.186, 0.71 (1e-8) | 10 | 100 | 83.1 | 250 | 375 |
| NEON | W1@16 | 500 | 10 | 0.167, 7.14 (1e-8) | 0.496, 71.7 (1e-8) | 0.463, 65.7 (1e-8) | 0.167, 7.14 (1e-8) | 0.166, 6.57 (1e-8) | 0.163, 0.71 (1e-8) | 10 | 100 | 100 | 250 | 375 |

## Appendix B. The window: every case

Per class, tree and case: the worst ℓ2 and box over ε over D1's six ε under the default and the candidate.

| class | tree | Re kD | Im kD | default: ℓ2, box / ε (at ε) | norm_12_0.1_100_1.7320508_0.8660254: ℓ2, box / ε (at ε) | default S | candidate S |
| --- | --- | ---: | ---: | --- | --- | ---: | ---: |
| AVX-512 | W1 | 100 | 3 | 0.147, 3.1 (1e-4) | 0.0542, 2.73 (1e-4) | 31.2 | 75 |
| AVX-512 | W1 | 100 | 4 | 0.101, 3.58 (1e-4) | 0.101, 3.54 (1e-4) | 41.6 | 75.1 |
| AVX-512 | W1 | 100 | 5 | 0.14, 3.59 (1e-4) | 0.14, 3.52 (1e-4) | 52 | 75.1 |
| AVX-512 | W1 | 100 | 6 | 0.16, 3.55 (1e-4) | 0.16, 3.55 (1e-4) | 62.4 | 75.1 |
| AVX-512 | W1 | 100 | 7 | 0.167, 3.72 (1e-4) | 0.167, 3.72 (1e-4) | 72.7 | 75.2 |
| AVX-512 | W1 | 100 | 8 | 0.17, 3.77 (1e-4) | 0.17, 3.77 (1e-4) | 83.1 | 83.1 |
| AVX-512 | W1 | 100 | 9 | 0.171, 3.78 (1e-4) | 0.171, 3.78 (1e-4) | 93.5 | 93.5 |
| AVX-512 | W1 | 100 | 10 | 0.171, 3.77 (1e-4) | 0.171, 3.77 (1e-4) | 100 | 100 |
| AVX-512 | W1 | 200 | 3 | 0.105, 5.44 (1e-4) | 0.04, 1.77 (1e-4) | 31.2 | 90 |
| AVX-512 | W1 | 200 | 4 | 0.0856, 3.75 (1e-4) | 0.0399, 1.15 (1e-8) | 41.6 | 150 |
| AVX-512 | W1 | 200 | 5 | 0.143, 6.32 (1e-4) | 0.057, 1.93 (1e-8) | 52 | 150 |
| AVX-512 | W1 | 200 | 6 | 0.189, 8.42 (1e-4) | 0.0662, 2.56 (1e-8) | 62.4 | 150 |
| AVX-512 | W1 | 200 | 7 | 0.214, 9.58 (1e-4) | 0.0554, 2.9 (1e-3) | 72.7 | 150 |
| AVX-512 | W1 | 200 | 8 | 0.225, 10.1 (1e-4) | 0.0578, 3.05 (1e-3) | 83.1 | 150 |
| AVX-512 | W1 | 200 | 9 | 0.23, 10.3 (1e-4) | 0.0585, 3.1 (1e-3) | 93.5 | 150 |
| AVX-512 | W1 | 200 | 10 | 0.231, 10.4 (1e-4) | 0.0585, 3.11 (1e-3) | 100 | 150 |
| AVX-512 | W1 | 300 | 3 | 0.0839, 5.03 (1e-5) | 0.0249, 3.5 (1e-5) | 31.2 | 90 |
| AVX-512 | W1 | 300 | 4 | 0.0823, 8.38 (1e-8) | 0.0519, 1.15 (1e-6) | 41.6 | 225 |
| AVX-512 | W1 | 300 | 5 | 0.138, 15.8 (1e-8) | 0.0957, 2.09 (1e-6) | 52 | 225 |
| AVX-512 | W1 | 300 | 6 | 0.197, 23.1 (1e-8) | 0.143, 3.07 (1e-6) | 62.4 | 225 |
| AVX-512 | W1 | 300 | 7 | 0.196, 25.4 (1e-5) | 0.187, 3.71 (1e-8) | 72.7 | 225 |
| AVX-512 | W1 | 300 | 8 | 0.215, 27.5 (1e-5) | 0.189, 4.04 (1e-8) | 83.1 | 225 |
| AVX-512 | W1 | 300 | 9 | 0.197, 28.3 (1e-5) | 0.182, 4.19 (1e-8) | 93.5 | 225 |
| AVX-512 | W1 | 300 | 10 | 0.183, 28.6 (1e-5) | 0.172, 4.25 (1e-8) | 100 | 225 |
| AVX-512 | W1 | 400 | 3 | 0.134, 6.58 (1e-4) | 0.0411, 4.99 (1e-4) | 31.2 | 90 |
| AVX-512 | W1 | 400 | 4 | 0.172, 12 (1e-6) | 0.0731, 1.58 (1e-8) | 41.6 | 300 |
| AVX-512 | W1 | 400 | 5 | 0.205, 24.2 (1e-4) | 0.138, 3.19 (1e-8) | 52 | 300 |
| AVX-512 | W1 | 400 | 6 | 0.306, 37.5 (1e-4) | 0.199, 4.92 (1e-8) | 62.4 | 300 |
| AVX-512 | W1 | 400 | 7 | 0.375, 46 (1e-4) | 0.182, 6.03 (1e-8) | 72.7 | 300 |
| AVX-512 | W1 | 400 | 8 | 0.405, 50 (1e-4) | 0.186, 6.52 (1e-8) | 83.1 | 300 |
| AVX-512 | W1 | 400 | 9 | 0.418, 51.5 (1e-4) | 0.18, 6.7 (1e-8) | 93.5 | 300 |
| AVX-512 | W1 | 400 | 10 | 0.422, 52.1 (1e-4) | 0.172, 6.76 (1e-8) | 100 | 300 |
| AVX-512 | W1 | 500 | 3 | 0.119, 7.22 (1e-5) | 0.117, 1.78 (1e-5) | 31.2 | 90 |
| AVX-512 | W1 | 500 | 4 | 0.307, 15 (1e-5) | 0.0492, 1.5 (1e-8) | 41.6 | 375 |
| AVX-512 | W1 | 500 | 5 | 0.591, 15.4 (1e-5) | 0.105, 3.35 (1e-5) | 52 | 375 |
| AVX-512 | W1 | 500 | 6 | 0.956, 16.9 (1e-5) | 0.171, 5.51 (1e-5) | 62.4 | 375 |
| AVX-512 | W1 | 500 | 7 | **1.1**, 20.3 (1e-5) | 0.313, 6.65 (1e-8) | 72.7 | 375 |
| AVX-512 | W1 | 500 | 8 | 0.322, 21.4 (1e-8) | 0.31, 7.03 (1e-8) | 83.1 | 375 |
| AVX-512 | W1 | 500 | 9 | 0.32, 21.7 (1e-4) | 0.298, 7.15 (1e-8) | 93.5 | 375 |
| AVX-512 | W1 | 500 | 10 | 0.319, 20.6 (1e-4) | 0.285, 7.18 (1e-8) | 100 | 375 |
| AVX-512 | W1@16 | 100 | 3 | 0.117, 4.31 (1e-4) | 0.0433, 2.97 (1e-4) | 31.2 | 75 |
| AVX-512 | W1@16 | 100 | 4 | 0.0954, 4.4 (1e-3) | 0.0804, 3.83 (1e-4) | 41.6 | 75.1 |
| AVX-512 | W1@16 | 100 | 5 | 0.132, 6.12 (1e-3) | 0.111, 4.75 (1e-4) | 52 | 75.1 |
| AVX-512 | W1@16 | 100 | 6 | 0.149, 5.81 (1e-3) | 0.127, 5.43 (1e-4) | 62.4 | 75.1 |
| AVX-512 | W1@16 | 100 | 7 | 0.132, 5.71 (1e-4) | 0.132, 5.71 (1e-4) | 72.7 | 75.2 |
| AVX-512 | W1@16 | 100 | 8 | 0.134, 5.41 (1e-4) | 0.134, 5.41 (1e-4) | 83.1 | 83.1 |
| AVX-512 | W1@16 | 100 | 9 | 0.135, 5.46 (1e-4) | 0.135, 5.46 (1e-4) | 93.5 | 93.5 |
| AVX-512 | W1@16 | 100 | 10 | 0.135, 5.49 (1e-4) | 0.135, 5.49 (1e-4) | 100 | 100 |
| AVX-512 | W1@16 | 200 | 3 | 0.109, 7.96 (1e-4) | 0.0453, 4.85 (1e-4) | 31.2 | 90 |
| AVX-512 | W1@16 | 200 | 4 | 0.0948, 10.2 (1e-4) | 0.04, 2.56 (1e-8) | 41.6 | 150 |
| AVX-512 | W1@16 | 200 | 5 | 0.157, 16.9 (1e-4) | 0.0592, 4.29 (1e-8) | 52 | 150 |
| AVX-512 | W1@16 | 200 | 6 | 0.207, 22.3 (1e-4) | 0.073, 5.68 (1e-4) | 62.4 | 150 |
| AVX-512 | W1@16 | 200 | 7 | 0.235, 25.3 (1e-4) | 0.0836, 6.46 (1e-4) | 72.7 | 150 |
| AVX-512 | W1@16 | 200 | 8 | 0.247, 26.6 (1e-4) | 0.088, 6.78 (1e-4) | 83.1 | 150 |
| AVX-512 | W1@16 | 200 | 9 | 0.251, 27.2 (1e-4) | 0.0749, 6.93 (1e-4) | 93.5 | 150 |
| AVX-512 | W1@16 | 200 | 10 | 0.253, 27.4 (1e-4) | 0.0755, 7.01 (1e-4) | 100 | 150 |
| AVX-512 | W1@16 | 300 | 3 | 0.0626, 6.78 (1e-8) | 0.0237, 4.11 (1e-8) | 31.2 | 90 |
| AVX-512 | W1@16 | 300 | 4 | 0.0728, 15.1 (1e-8) | 0.0519, 1.51 (1e-8) | 41.6 | 225 |
| AVX-512 | W1@16 | 300 | 5 | 0.127, 27.1 (1e-8) | 0.0893, 2.73 (1e-6) | 52 | 225 |
| AVX-512 | W1@16 | 300 | 6 | 0.172, 37.7 (1e-8) | 0.128, 3.78 (1e-6) | 62.4 | 225 |
| AVX-512 | W1@16 | 300 | 7 | 0.185, 26.6 (1e-8) | 0.172, 4.39 (1e-8) | 72.7 | 225 |
| AVX-512 | W1@16 | 300 | 8 | 0.185, 28.2 (1e-8) | 0.171, 4.64 (1e-8) | 83.1 | 225 |
| AVX-512 | W1@16 | 300 | 9 | 0.179, 28.8 (1e-8) | 0.164, 4.75 (1e-8) | 93.5 | 225 |
| AVX-512 | W1@16 | 300 | 10 | 0.171, 29.1 (1e-8) | 0.156, 4.79 (1e-8) | 100 | 225 |
| AVX-512 | W1@16 | 400 | 3 | 0.0823, 4.16 (1e-6) | 0.0366, 1.02 (1e-8) | 31.2 | 90 |
| AVX-512 | W1@16 | 400 | 4 | 0.199, 6.22 (1e-6) | 0.0741, 1.96 (1e-8) | 41.6 | 300 |
| AVX-512 | W1@16 | 400 | 5 | 0.156, 11.9 (1e-7) | 0.134, 3.67 (1e-8) | 52 | 300 |
| AVX-512 | W1@16 | 400 | 6 | 0.191, 16 (1e-8) | 0.172, 4.9 (1e-8) | 62.4 | 300 |
| AVX-512 | W1@16 | 400 | 7 | 0.165, 8.33 (1e-8) | 0.137, 5.38 (1e-8) | 72.7 | 300 |
| AVX-512 | W1@16 | 400 | 8 | 0.134, 6.33 (1e-8) | 0.133, 5.49 (1e-8) | 83.1 | 300 |
| AVX-512 | W1@16 | 400 | 9 | 0.127, 5.99 (1e-8) | 0.126, 5.49 (1e-8) | 93.5 | 300 |
| AVX-512 | W1@16 | 400 | 10 | 0.12, 5.72 (1e-8) | 0.12, 5.47 (1e-8) | 100 | 300 |
| AVX-512 | W1@16 | 500 | 3 | 0.111, 65.5 (1e-8) | 0.11, 6.69 (1e-5) | 31.2 | 90 |
| AVX-512 | W1@16 | 500 | 4 | 0.278, **113** (1e-8) | 0.0545, 11.3 (1e-7) | 41.6 | 375 |
| AVX-512 | W1@16 | 500 | 5 | 0.678, 36.9 (1e-5) | 0.116, 22.9 (1e-7) | 52 | 375 |
| AVX-512 | W1@16 | 500 | 6 | 0.734, 43 (1e-5) | 0.139, 27.1 (1e-7) | 62.4 | 375 |
| AVX-512 | W1@16 | 500 | 7 | 0.83, 42.6 (1e-5) | 0.201, 26.9 (1e-7) | 72.7 | 375 |
| AVX-512 | W1@16 | 500 | 8 | 0.192, 42.1 (1e-7) | 0.188, 26.7 (1e-7) | 83.1 | 375 |
| AVX-512 | W1@16 | 500 | 9 | 0.18, 41.9 (1e-7) | 0.176, 26.6 (1e-7) | 93.5 | 375 |
| AVX-512 | W1@16 | 500 | 10 | 0.167, 41.9 (1e-7) | 0.166, 26.7 (1e-7) | 100 | 375 |
| NEON | W1 | 100 | 3 | 0.167, 3.84 (1e-4) | 0.0616, 2.73 (1e-4) | 31.2 | 75 |
| NEON | W1 | 100 | 4 | 0.114, 3.58 (1e-4) | 0.114, 3.54 (1e-4) | 41.6 | 75.1 |
| NEON | W1 | 100 | 5 | 0.159, 4.76 (1e-4) | 0.159, 3.54 (1e-4) | 52 | 75.1 |
| NEON | W1 | 100 | 6 | 0.181, 3.68 (1e-4) | 0.181, 3.68 (1e-4) | 62.4 | 75.1 |
| NEON | W1 | 100 | 7 | 0.19, 3.88 (1e-4) | 0.19, 3.88 (1e-4) | 72.7 | 75.2 |
| NEON | W1 | 100 | 8 | 0.193, 3.97 (1e-4) | 0.193, 3.97 (1e-4) | 83.1 | 83.1 |
| NEON | W1 | 100 | 9 | 0.194, 4.02 (1e-4) | 0.194, 4.02 (1e-4) | 93.5 | 93.5 |
| NEON | W1 | 100 | 10 | 0.193, 4.05 (1e-4) | 0.193, 4.05 (1e-4) | 100 | 100 |
| NEON | W1 | 200 | 3 | 0.163, 8.17 (1e-4) | 0.0506, 4.43 (1e-4) | 31.2 | 90 |
| NEON | W1 | 200 | 4 | 0.108, 9.4 (1e-4) | 0.0487, 2.18 (1e-4) | 41.6 | 150 |
| NEON | W1 | 200 | 5 | 0.181, 15.8 (1e-4) | 0.0819, 3.69 (1e-4) | 52 | 150 |
| NEON | W1 | 200 | 6 | 0.239, 21.1 (1e-4) | 0.108, 4.9 (1e-4) | 62.4 | 150 |
| NEON | W1 | 200 | 7 | 0.272, 23.9 (1e-4) | 0.123, 5.59 (1e-4) | 72.7 | 150 |
| NEON | W1 | 200 | 8 | 0.286, 25.2 (1e-4) | 0.13, 5.88 (1e-4) | 83.1 | 150 |
| NEON | W1 | 200 | 9 | 0.291, 25.7 (1e-4) | 0.123, 6 (1e-4) | 93.5 | 150 |
| NEON | W1 | 200 | 10 | 0.293, 25.9 (1e-4) | 0.123, 6.06 (1e-4) | 100 | 150 |
| NEON | W1 | 300 | 3 | 0.116, 6.13 (1e-3) | 0.112, 3.8 (1e-4) | 31.2 | 90 |
| NEON | W1 | 300 | 4 | 0.254, 8.58 (1e-3) | 0.052, 1.91 (1e-6) | 41.6 | 225 |
| NEON | W1 | 300 | 5 | 0.438, 15.9 (1e-4) | 0.095, 3.54 (1e-6) | 52 | 225 |
| NEON | W1 | 300 | 6 | 0.762, 23.2 (1e-4) | 0.145, 5.16 (1e-6) | 62.4 | 225 |
| NEON | W1 | 300 | 7 | 0.907, 27.9 (1e-4) | 0.194, 6.19 (1e-8) | 72.7 | 225 |
| NEON | W1 | 300 | 8 | 0.919, 30.1 (1e-4) | 0.196, 6.69 (1e-8) | 83.1 | 225 |
| NEON | W1 | 300 | 9 | 0.905, 31 (1e-4) | 0.243, 6.9 (1e-8) | 93.5 | 225 |
| NEON | W1 | 300 | 10 | 0.283, 31.4 (1e-5) | 0.226, 6.98 (1e-8) | 100 | 225 |
| NEON | W1 | 400 | 3 | 0.201, 9.86 (1e-4) | 0.0662, 5.55 (1e-4) | 31.2 | 90 |
| NEON | W1 | 400 | 4 | 0.174, 13.3 (1e-6) | 0.0866, 2.36 (1e-8) | 41.6 | 300 |
| NEON | W1 | 400 | 5 | 0.326, 26.9 (1e-4) | 0.163, 4.78 (1e-8) | 52 | 300 |
| NEON | W1 | 400 | 6 | 0.495, 41.7 (1e-4) | 0.234, 7.42 (1e-8) | 62.4 | 300 |
| NEON | W1 | 400 | 7 | 0.606, 51.2 (1e-4) | 0.224, 9.13 (1e-8) | 72.7 | 300 |
| NEON | W1 | 400 | 8 | 0.656, 55.6 (1e-4) | 0.228, 9.93 (1e-8) | 83.1 | 300 |
| NEON | W1 | 400 | 9 | 0.676, 57.3 (1e-4) | 0.221, 10.3 (1e-8) | 93.5 | 300 |
| NEON | W1 | 400 | 10 | 0.683, 58 (1e-4) | 0.211, 10.4 (1e-8) | 100 | 300 |
| NEON | W1 | 500 | 3 | 0.158, 10.7 (1e-5) | 0.127, 4.59 (1e-5) | 31.2 | 90 |
| NEON | W1 | 500 | 4 | 0.412, 27.4 (1e-5) | 0.131, 2.73 (1e-3) | 41.6 | 375 |
| NEON | W1 | 500 | 5 | 0.842, 61.6 (1e-5) | 0.272, 6.16 (1e-3) | 52 | 375 |
| NEON | W1 | 500 | 6 | **1.09**, 43.6 (1e-5) | 0.611, 10.1 (1e-3) | 62.4 | 375 |
| NEON | W1 | 500 | 7 | **1.29**, 52.8 (1e-5) | 0.674, 12.2 (1e-3) | 72.7 | 375 |
| NEON | W1 | 500 | 8 | 0.71, 56 (1e-5) | 0.61, 13 (1e-3) | 83.1 | 375 |
| NEON | W1 | 500 | 9 | 0.723, 57 (1e-5) | 0.621, 13.2 (1e-3) | 93.5 | 375 |
| NEON | W1 | 500 | 10 | 0.559, 32.6 (1e-4) | 0.613, 13.3 (1e-3) | 100 | 375 |
| NEON | W1@16 | 100 | 3 | 0.117, 4.31 (1e-4) | 0.0433, 2.98 (1e-4) | 31.2 | 75 |
| NEON | W1@16 | 100 | 4 | 0.108, 4.4 (1e-3) | 0.0809, 3.84 (1e-8) | 41.6 | 75.1 |
| NEON | W1@16 | 100 | 5 | 0.149, 6.12 (1e-3) | 0.111, 4.87 (1e-4) | 52 | 75.1 |
| NEON | W1@16 | 100 | 6 | 0.168, 5.7 (1e-3) | 0.127, 5.57 (1e-4) | 62.4 | 75.1 |
| NEON | W1@16 | 100 | 7 | 0.132, 5.85 (1e-3) | 0.132, 5.85 (1e-3) | 72.7 | 75.2 |
| NEON | W1@16 | 100 | 8 | 0.134, 5.41 (1e-4) | 0.134, 5.41 (1e-4) | 83.1 | 83.1 |
| NEON | W1@16 | 100 | 9 | 0.135, 5.46 (1e-4) | 0.135, 5.46 (1e-4) | 93.5 | 93.5 |
| NEON | W1@16 | 100 | 10 | 0.135, 5.49 (1e-4) | 0.135, 5.49 (1e-4) | 100 | 100 |
| NEON | W1@16 | 200 | 3 | 0.11, 7.96 (1e-4) | 0.0454, 4.85 (1e-4) | 31.2 | 90 |
| NEON | W1@16 | 200 | 4 | 0.103, 10.2 (1e-3) | 0.0436, 2.56 (1e-8) | 41.6 | 150 |
| NEON | W1@16 | 200 | 5 | 0.17, 16.9 (1e-3) | 0.064, 4.29 (1e-3) | 52 | 150 |
| NEON | W1@16 | 200 | 6 | 0.208, 22.3 (1e-4) | 0.0845, 5.68 (1e-3) | 62.4 | 150 |
| NEON | W1@16 | 200 | 7 | 0.235, 25.3 (1e-4) | 0.0957, 6.45 (1e-3) | 72.7 | 150 |
| NEON | W1@16 | 200 | 8 | 0.247, 26.6 (1e-4) | 0.101, 6.78 (1e-3) | 83.1 | 150 |
| NEON | W1@16 | 200 | 9 | 0.251, 27.2 (1e-4) | 0.103, 6.93 (1e-3) | 93.5 | 150 |
| NEON | W1@16 | 200 | 10 | 0.253, 27.4 (1e-4) | 0.103, 7.01 (1e-3) | 100 | 150 |
| NEON | W1@16 | 300 | 3 | 0.0759, 5.75 (1e-3) | 0.0278, 4.02 (1e-5) | 31.2 | 90 |
| NEON | W1@16 | 300 | 4 | 0.161, 8.96 (1e-3) | 0.0519, 1.51 (1e-8) | 41.6 | 225 |
| NEON | W1@16 | 300 | 5 | 0.132, 16.1 (1e-5) | 0.0899, 2.73 (1e-6) | 52 | 225 |
| NEON | W1@16 | 300 | 6 | 0.177, 22.3 (1e-5) | 0.128, 3.78 (1e-6) | 62.4 | 225 |
| NEON | W1@16 | 300 | 7 | 0.183, 25.9 (1e-5) | 0.172, 4.39 (1e-8) | 72.7 | 225 |
| NEON | W1@16 | 300 | 8 | 0.19, 27.5 (1e-5) | 0.171, 3.97 (1e-8) | 83.1 | 225 |
| NEON | W1@16 | 300 | 9 | 0.195, 28.1 (1e-5) | 0.21, 4.08 (1e-8) | 93.5 | 225 |
| NEON | W1@16 | 300 | 10 | 0.196, 28.3 (1e-5) | 0.195, 4.14 (1e-8) | 100 | 225 |
| NEON | W1@16 | 400 | 3 | 0.0823, 4.16 (1e-6) | 0.0399, 0.91 (1e-8) | 31.2 | 90 |
| NEON | W1@16 | 400 | 4 | 0.199, 6.34 (1e-6) | 0.0815, 1.08 (1e-8) | 41.6 | 300 |
| NEON | W1@16 | 400 | 5 | 0.155, 12.1 (1e-7) | 0.146, 2 (1e-8) | 52 | 300 |
| NEON | W1@16 | 400 | 6 | 0.191, 16.3 (1e-8) | 0.186, 2.63 (1e-8) | 62.4 | 300 |
| NEON | W1@16 | 400 | 7 | 0.164, 8.33 (1e-8) | 0.155, 2.89 (1e-8) | 72.7 | 300 |
| NEON | W1@16 | 400 | 8 | 0.151, 5.18 (1e-8) | 0.149, 2.89 (1e-8) | 83.1 | 300 |
| NEON | W1@16 | 400 | 9 | 0.142, 5.14 (1e-8) | 0.141, 2.83 (1e-8) | 93.5 | 300 |
| NEON | W1@16 | 400 | 10 | 0.134, 5.19 (1e-8) | 0.133, 2.76 (1e-8) | 100 | 300 |
| NEON | W1@16 | 500 | 3 | 0.111, 12.5 (1e-8) | 0.11, 1.44 (1e-5) | 31.2 | 90 |
| NEON | W1@16 | 500 | 4 | 0.277, 14.4 (1e-5) | 0.0547, 1.44 (1e-5) | 41.6 | 375 |
| NEON | W1@16 | 500 | 5 | 0.678, 16 (1e-5) | 0.116, 2.95 (1e-5) | 52 | 375 |
| NEON | W1@16 | 500 | 6 | 0.734, 19 (1e-5) | 0.139, 3.52 (1e-5) | 62.4 | 375 |
| NEON | W1@16 | 500 | 7 | 0.829, 7.44 (1e-5) | 0.201, 2.67 (1e-8) | 72.7 | 375 |
| NEON | W1@16 | 500 | 8 | 0.192, 7.27 (1e-8) | 0.188, 2.67 (1e-8) | 83.1 | 375 |
| NEON | W1@16 | 500 | 9 | 0.18, 7.12 (1e-8) | 0.176, 2.69 (1e-8) | 93.5 | 375 |
| NEON | W1@16 | 500 | 10 | 0.167, 7.14 (1e-8) | 0.166, 2.72 (1e-8) | 100 | 375 |
