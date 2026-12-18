# Helmholtz CH2.3f1: what Yukawa's degree term compensates, and the levels under Auto per class

Task plan: `docs/helmholtz/tasks/CH2.3f1.md`. Branch `tbetcke/h-ch2-3f1`. Review 2026-12-03, M24, A14, A16
and A17 (`docs/reviews/2026-12-03-H2.md`).

Runs: `tools/helmholtz/tasks/ch2-3f1-runs.sh`, stages `smoke`, `m24`, `classes`, `rescan` and `rescan2`, one
directory per machine class. Tables: `tools/helmholtz/tasks/ch2-3f1-tables.py`, modes `m24`, `study`, `classes`
and `rescans`.

Raw outputs:
- `~/projects/fmm-archive/locust/ch2-3f1/neon/`;
- `~/projects/fmm-archive/kathleen/runs/ch2-3f1/avx512/` and `…/avx2/`.

## 0. Summary

- **What the term compensates (M24): mostly the truncated (S|R) M2L's error under damping.** This is
  RCR's error, and Batched's and Dense's, which apply the same truncated translation.
  - Relative to the part of the field a level translates, that error grows with κ a, far beyond the
    plateau's calibration for its ε.
  - At κD = 1000, RCR on the plateau errs by 2–14× the whole part of level 6, the level it translates
    (10⁻³ to 10⁻⁶; §2.2). Leaving that level's M2L out entirely is 13× more accurate than running it.
  - The exponential M2L at the same multipole degree has no such growth. Named PlaneWave on the plateau
    (no term) meets ε and §9.1's bound at κD = 1000 at every ε, and at κD = 500 at every ε but 10⁻⁷
    (180 ε, ℓ2 1.12 ε). Rotation on the plateau misses there by up to 29,591 ε and 274 ε (ℓ2; §2.1).
- **A residual at κD 100–300 that the waves share.** There the waves at the plateau's degree still
  miss, e.g. 396 ε and ℓ2 3.7 ε at κD = 300, 10⁻⁶. Raising the binding wave levels mends it: +3 on
  level 5 at κD = 300, +3 on levels 4 and 5 together at κD = 100.
  - These runs do not separate the two candidate causes there: the truncation of the degree-p
    expansions under damping, or the field-norm explanation of proposal §3.5.
  - At κD ≥ 500 the field-norm explanation is not the binding cause: the waves at the same degrees meet
    ε where RCR misses.
- **CH2.5's 86.5 → 0.22 ε is the waves'.** At 10⁻⁸ they run at their resolving degree p_w = 32.
  Rotation with the binding level at 32 still leaves 2,624 ε at κD = 500 (§2.2).
- **The levels under Auto (A14).** On the plateau, Auto leaves the (S|R) family on damped levels:
  Batched or RCR at the low degrees, and RCR wherever its cost model prefers it at the plateau's degree.
  - The defaults on the plateau then miss ε or the bound on CH2.3d2's worst trees on every class: up to
    1,015 ε (NEON) and 2,648 ε (AVX-512, AVX2) worst box, and 6.2 and 13.9 ε ℓ2 (§4).
  - Of the 18 (NEON) and 19 (x86) misses rescanned, the binding level runs the (S|R) family in 15 and
    18 (§3). One level raised by +1 to +6 mends 13 and 15; in the rest the error spreads over levels.
  - Under the term, those levels take the waves (the raised degree tips Auto's cost model), or RCR at a
    degree that suffices.
- **Per class (A16): under the default every case lies within ε and the bound** on all three classes:
  - NEON: worst box at most 24.0 ε (W1@16, κD = 100), ℓ2 at most 0.47 ε;
  - AVX-512: at most 37.5 ε (W1@16, κD = 400), ℓ2 at most 0.46 ε;
  - AVX2 (`--p2p avx2` on Kathleen): AVX-512's to the digit. The two x86 classes make the same choices
    on these trees.
- **Potentials only (A17).** On the plateau φ stays within ε (ℓ2 at most 0.05 ε) and within the bound
  (worst box at most 10.6 ε) on every worst tree, κD and class; the term serves ∇φ alone (§5). These φ
  figures come from runs that also computed ∇φ; the degrees and M2Ls do not depend on gradients, but the
  near rules' costs do (a check for the task that would use it).
- **Recommended (§6, §7):**
  - keep the term as it is;
  - amend proposal §3.5 and §5.5 to the measured cause;
  - add a task off the list for the plateau under potentials only;
  - CH2.3f2 then closes with the proposal's statement.

## 1. Setup

Every launch runs `helmholtz_boxes` on one rank with every core, f64:
- locust: Neoverse-V2, 1 × 72, NEON's class; a quiet node, 2026-12-04 20:13–21:17;
- Kathleen: Cascade Lake, `singlenode`, 1 × 40, AVX-512's class, and AVX2's through `--p2p avx2` (the P2P
  kernel and every constant the library's rules read for the class).

The problem:
- Yukawa (`--kd 0 --kim κ`, D = 1, so κD is κ), real charges, gradients, the constant density
  (CH2.3d2's worst);
- the box measure of the deepest level against the direct sum at every point (N ≤ 200,000), and the
  relative ℓ2 of φ and of ∇φ over every target;
- pruning at the library's default (θ_D = 0.01). Accuracy only: no time here decides anything.

The rules:
- the plateau, `ch4-8b` (`DegreeRule::CH4_8B`, the default before CH2.3d2);
- the default, `calibrated` (Yukawa's term, ε_l = ε min(1, e^{0.10 κ a_l} / max(1, 0.5 κ a₀))).

The settings:
- `rot`: Rotation on every level (`Case::new`: the near rules off);
- `pw`: named PlaneWave (`Case::defaults` under `HelmholtzM2l::PlaneWave`);
- `auto`: the library's defaults (`Case::defaults`).

The trees:
- W1@16: W1's sphere at 10⁵ points, 16 per leaf; seven levels, the deepest 6;
- W2 at n = 10⁵ with the cap at 10× and at 100× the density.

κ a_l = κ (√3/2) 2^{−l} on the points' bounding cube (D ≈ 1). For κD = 300, 500 and 1000: level 5 at
8.1, 13.5 and 27.1; level 6 at 4.1, 6.8 and 13.5.

| machine | job | stages |
| --- | --- | --- |
| locust (NEON) | by hand, 2026-12-04 | every stage; level 6 left out at 20:46 |
| Kathleen node-c11a-093 (AVX-512) | 687908, then 687920 | every stage, then `rescan2` |
| Kathleen node-c11a-095 (AVX2) | 687909, then 687920 | every stage, then `rescan2` |
| Kathleen (both x86 classes) | 687921 | `rescan2`'s x86-only cases |

## 2. M24: what the term compensates

### 2.1 The three M2Ls on the plateau and under the term

W1@16, constant density, NEON. Each cell is the worst ∇φ box over ε | the ℓ2 of ∇φ over every target
over ε. Bold marks a value above ε or the bound. `-plateau` and `-default` name the rule; `-off<l>` is the
plateau under Rotation with level l's M2L left out (§2.2).

κD = 300: worst ∇φ box / ε | ℓ2 ∇φ / ε (every target)

| ε | rot-plateau | rot-default | pw-plateau | pw-default | auto-plateau | auto-default | rot-plateau-off4 | rot-plateau-off5 | rot-plateau-off6 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1e-3 | **135 \| 4.36** | 9.20 \| 0.17 | 21.8 \| 0.25 | 1.79 \| 0.03 | **108 \| 3.56** | 1.85 \| 0.03 | **135 \| 4.36** | **135 \| 4.41** | **826 \| 172** |
| 1e-4 | **400 \| 11.4** | 32.6 \| 0.38 | 42.3 \| 0.77 | 5.96 \| 0.06 | **258 \| 4.72** | 5.96 \| 0.06 | **400 \| 11.4** | **379 \| 14.2** | **8254 \| 1720** |
| 1e-5 | **869 \| 16.5** | 56.0 \| 0.62 | **131 \| 1.56** | 4.67 \| 0.04 | **131 \| 1.56** | 14.5 \| 0.09 | **869 \| 16.5** | **742 \| 86.4** | **82596 \| 17200** |
| 1e-6 | **3264 \| 37.7** | 84.3 \| 0.75 | **396 \| 3.69** | 0.32 \| 0.00 | **396 \| 3.69** | 0.32 \| 0.00 | **3264 \| 37.7** | **4869 \| 849** | **825995 \| 172000** |
| 1e-7 | **4020 \| 39.9** | **126 \| 1.00** | **389 \| 2.56** | 3.25 \| 0.02 | **1015 \| 6.19** | 3.25 \| 0.02 | **4021 \| 39.9** | **45525 \| 8480** | **8259925 \| 1720000** |
| 1e-8 | **7403 \| 72.8** | **124 \| 0.91** | 32.4 \| 0.23 | 6.20 \| 0.05 | 32.4 \| 0.23 | 6.20 \| 0.05 | **7394 \| 72.8** | **455094 \| 84800** | **82599109 \| 17200000** |

κD = 500: worst ∇φ box / ε | ℓ2 ∇φ / ε (every target)

| ε | rot-plateau | rot-default | pw-plateau | pw-default | auto-plateau | auto-default | rot-plateau-off4 | rot-plateau-off5 | rot-plateau-off6 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1e-3 | **79.1 \| 2.03** | 11.9 \| 0.16 | 9.07 \| 0.07 | 0.18 \| 0.00 | **64.2 \| 1.63** | 0.18 \| 0.00 | **79.1 \| 2.03** | **79.1 \| 2.03** | **89.6 \| 12.1** |
| 1e-4 | **467 \| 7.35** | 32.8 \| 0.34 | 6.87 \| 0.07 | 0.19 \| 0.01 | **297 \| 3.11** | 0.19 \| 0.01 | **467 \| 7.35** | **467 \| 7.34** | **894 \| 121** |
| 1e-5 | **1174 \| 16.4** | 73.8 \| 0.70 | 9.54 \| 0.11 | 4.21 \| 0.03 | 9.54 \| 0.11 | 15.2 \| 0.09 | **1174 \| 16.4** | **1174 \| 16.3** | **8960 \| 1210** |
| 1e-6 | **5058 \| 51.5** | **111 \| 0.95** | 13.2 \| 0.61 | 0.00 \| 0.00 | 13.2 \| 0.61 | 0.00 \| 0.00 | **5058 \| 51.5** | **5054 \| 51.3** | **89607 \| 12100** |
| 1e-7 | **7376 \| 68.7** | **157 \| 1.34** | **180 \| 1.12** | 0.03 \| 0.00 | **180 \| 1.12** | 0.03 \| 0.00 | **7377 \| 68.7** | **7354 \| 71.7** | **896041 \| 121000** |
| 1e-8 | **13996 \| 136** | **164 \| 1.25** | 0.34 \| 0.02 | 0.22 \| 0.02 | 0.34 \| 0.02 | 0.22 \| 0.02 | **13996 \| 136** | **13936 \| 269** | **8960266 \| 1210000** |

κD = 1000: worst ∇φ box / ε | ℓ2 ∇φ / ε (every target)

| ε | rot-plateau | rot-default | pw-plateau | pw-default | auto-plateau | auto-default | rot-plateau-off4 | rot-plateau-off5 | rot-plateau-off6 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1e-3 | 28.1 \| 0.33 | 11.7 \| 0.11 | 0.66 \| 0.00 | 0.01 \| 0.00 | 25.9 \| 0.25 | 0.01 \| 0.00 | 28.1 \| 0.33 | 28.1 \| 0.33 | 2.07 \| 0.03 |
| 1e-4 | **259 \| 2.55** | 40.5 \| 0.38 | 0.30 \| 0.00 | 0.02 \| 0.00 | **186 \| 1.15** | 0.02 \| 0.00 | **259 \| 2.55** | **259 \| 2.55** | 9.68 \| 0.25 |
| 1e-5 | **1169 \| 11.4** | **124 \| 1.09** | 0.74 \| 0.01 | 0.00 \| 0.00 | 0.74 \| 0.01 | 0.00 \| 0.00 | **1169 \| 11.4** | **1169 \| 11.4** | **30.5 \| 2.36** |
| 1e-6 | **5576 \| 52.2** | **232 \| 1.97** | 0.92 \| 0.01 | 0.00 \| 0.00 | 0.92 \| 0.01 | 0.00 \| 0.00 | **5576 \| 52.2** | **5576 \| 52.2** | **276 \| 23.4** |
| 1e-7 | **12360 \| 109** | **388 \| 3.26** | 0.01 \| 0.00 | 0.00 \| 0.00 | 0.01 \| 0.00 | 0.00 \| 0.00 | **12360 \| 109** | **12360 \| 109** | **2763 \| 234** |
| 1e-8 | **29591 \| 274** | **444 \| 3.52** | 0.00 \| 0.00 | 0.00 \| 0.00 | 0.00 \| 0.00 | 0.00 \| 0.00 | **29591 \| 274** | **29591 \| 274** | **27629 \| 2340** |

On x86 (AVX-512 and AVX2 alike) the named M2Ls (`rot`, `pw`) give the same digits, but for `pw` at
10⁻³, where the near rules' class costs change the V pairs. The defaults (`auto`) differ where Auto's
choices do:

| κD | ε | auto-plateau | auto-default |
| ---: | --- | --- | --- |
| 300 | 1e-3 | 6.88 \| 0.18 | 1.85 \| 0.03 |
| 300 | 1e-4 | 42.5 \| 0.77 | 7.65 \| 0.07 |
| 300 | 1e-5 | **140 \| 1.61** | 15.2 \| 0.09 |
| 300 | 1e-6 | **396 \| 3.69** | 36.0 \| 0.20 |
| 300 | 1e-7 | **1015 \| 6.19** | 3.25 \| 0.02 |
| 300 | 1e-8 | **2489 \| 13.4** | 6.20 \| 0.05 |
| 500 | 1e-3 | 1.76 \| 0.02 | 0.18 \| 0.00 |
| 500 | 1e-4 | 6.87 \| 0.07 | 0.19 \| 0.01 |
| 500 | 1e-5 | 9.54 \| 0.11 | 15.2 \| 0.09 |
| 500 | 1e-6 | 13.2 \| 0.61 | 0.00 \| 0.00 |
| 500 | 1e-7 | **833 \| 4.60** | 0.03 \| 0.00 |
| 500 | 1e-8 | 0.34 \| 0.02 | 0.22 \| 0.02 |
| 1000 | 1e-3 | 0.01 \| 0.00 | 0.01 \| 0.00 |
| 1000 | 1e-4 | 0.30 \| 0.00 | 0.02 \| 0.00 |
| 1000 | 1e-5 | 0.74 \| 0.01 | 0.00 \| 0.00 |
| 1000 | 1e-6 | 0.92 \| 0.01 | 0.00 \| 0.00 |
| 1000 | 1e-7 | 0.01 \| 0.00 | 0.00 \| 0.00 |
| 1000 | 1e-8 | 0.00 \| 0.00 | 0.00 \| 0.00 |

- **Rotation on the plateau** misses at every ε but 10⁻³ at κD = 1000, by up to 29,591 ε (worst box) and
  274 ε (ℓ2).
- **Named PlaneWave on the plateau** meets ε and the bound at κD = 1000 at every ε, and at κD = 500 at
  every ε but 10⁻⁷ (180 ε, ℓ2 1.12 ε). At κD = 300 it misses at 10⁻⁵, 10⁻⁶ and 10⁻⁷ (131, 396 and 389
  ε; ℓ2 1.6, 3.7 and 2.6 ε).
- **The defaults on the plateau** equal PlaneWave's wherever Auto takes the waves on the binding level,
  misses included (κD = 300 at 10⁻⁵ and 10⁻⁶; NEON's κD = 500 at 10⁻⁷). They miss in addition where
  Auto keeps the (S|R) family on the damped levels:
  - NEON: κD = 300 at 10⁻³, 10⁻⁴ and 10⁻⁷; κD = 500 at 10⁻³ and 10⁻⁴; κD = 1000 at 10⁻⁴ (Batched or
    RCR);
  - x86: κD = 300 at 10⁻⁷ and 10⁻⁸; κD = 500 at 10⁻⁷ (level 5 on RCR; §3).
- **Under the term** PlaneWave and the defaults meet ε and the bound everywhere, on every class.
- **Rotation under the term** with the near rules off (`Case::new`) still misses: at κD = 300 at 10⁻⁷
  and 10⁻⁸, at κD = 500 at 10⁻⁶–10⁻⁸, and at κD = 1000 at 10⁻⁵–10⁻⁸, by up to 444 ε (ℓ2 3.5 ε). This is
  no default: the term was fitted under Auto, then Rotation, with `Case::defaults`' near rules, which
  make the deepest level's V pairs near pairs (CH2.3d2: 86.5 ε). A caller who names Rotation and turns
  the near rules off is outside what the term covers (§6, question 4).

### 2.2 Each level's part, and RCR's error against it

A level's M2L left out (`--m2l-off l`, `OverrideM2l::Off`) removes the level's part of the field. The
run's error, less the plateau's own (the `rot-plateau` column), is that part. The override was needed
because the pruning rule cannot prune the coarsest occupied leaf level at any θ (A15; θ up to 10⁷ pruned
levels 0–4 only).

The parts of ∇φ (relative ℓ2 over every target) against Rotation's error on the plateau:

| κD | level 5's part | level 6's part | Rotation on the plateau, ℓ2 at 10⁻³ … 10⁻⁸ | shares at 10⁻⁸ |
| ---: | ---: | ---: | --- | --- |
| 300 | 8.5·10⁻⁴ | 1.7·10⁻¹ | 4.4·10⁻³, 1.1·10⁻³, 1.6·10⁻⁴, 3.8·10⁻⁵, 4.0·10⁻⁶, 7.3·10⁻⁷ | level 6 0.92, level 5 0.03 |
| 500 | about 1.3·10⁻⁶ (269 ε less 136 ε at 10⁻⁸) | 1.2·10⁻² | 2.0·10⁻³, 7.4·10⁻⁴, 1.6·10⁻⁴, 5.2·10⁻⁵, 6.9·10⁻⁶, 1.4·10⁻⁶ | level 6 0.97, level 5 0.01 |
| 1000 | below rounding (no digit changes) | 2.3·10⁻⁵ | 3.3·10⁻⁴, 2.6·10⁻⁴, 1.1·10⁻⁴, 5.2·10⁻⁵, 1.1·10⁻⁵, 2.7·10⁻⁶ | level 6 |

- **κD = 1000.** Level 6 (κ a = 13.5) carries 2.3·10⁻⁵ of ∇φ, and RCR's error on the plateau is 14×,
  11×, 4.9× and 2.2× that whole part at 10⁻³ to 10⁻⁶. With level 6's M2L left out, the ℓ2 at 10⁻³ is
  0.03 ε against RCR's 0.33 ε. M24's suspicion holds here: the truncated (S|R) translation errs by more
  than the field it translates.
- **κD = 500 and 300.** At 10⁻⁸ RCR's error is 1.1·10⁻⁴ and 4·10⁻⁶ of level 6's part (κ a = 6.8 and
  4.1). The plateau's degree at 10⁻⁸, 24, is calibrated for 10⁻⁸ without damping (CH3.3). The error
  relative to the level's own part grows with κ a.
- **Raising the binding level under Rotation** (the deepest, by `--raise-by`): +8 on level 6 takes
  κD = 300's worst box from 7,403 to 2,541 ε and κD = 500's from 13,996 to 2,624 ε. Level 5 alone
  raised (+8) leaves κD = 300 at 7,364 ε. Every level at the rule's degree at ε/1000 (42) gives 6.6 and
  12.7 ε. RCR needs far more than the waves' p_w = 32.

## 3. The levels under Auto: the rescan

Every case where the defaults on the plateau miss ε or the bound (§4), on each class, at the ε of its
largest miss, but x86's W2 at 100× at κD = 30 (ℓ2 1.05 ε at 10⁻⁴, worst box 49 ε), not rescanned. Also included: W1@16 at κD 100–1000 at 10⁻⁶ and 10⁻⁸ (the stage `rescan`), and levels 4
and 5 raised together at κD = 100, 10⁻⁶. `--study levels` gives each level's share of ∇φ's Σ|e|²; the
level of the largest share is raised by 1–8 under Auto's M2L (`OverrideM2l::Setting`: Auto chooses
again at the raised degree).

Per case and class, under the defaults on the plateau: the worst ∇φ box / ε, ℓ2 / ε; the binding level and its M2L; the smallest raise within ε and the bound (`within`: none needed; `–`: none of +1…+8).

| tree | κD | ε | raised | neon | avx512 | avx2 |
| --- | ---: | --- | --- | --- | --- | --- |
| w1-100000-n16 | 30 | 1e-4 | binding | 60.6, 2.44; 5 RCR; – | 60.6, 2.30; 5 Batched; – | 60.6, 2.30; 5 Batched; – |
| w1-100000-n16 | 30 | 1e-8 | binding | 261, 1.48; 5 RCR; +1 | 290, 1.65; 5 RCR; +4 | 290, 1.65; 5 RCR; +4 |
| w1-100000-n16 | 100 | 1e-6 | binding | 394, 5.37; 5 waves; – | 397, 5.49; 5 RCR; – | 397, 5.49; 5 RCR; – |
| w1-100000-n16 | 100 | 1e-6 | levels 4,5 | 394, 5.37; 5 waves; +3 | 397, 5.49; 5 RCR; +3 | 397, 5.49; 5 RCR; +3 |
| w1-100000-n16 | 100 | 1e-8 | binding | 934, 5.25; 5 RCR; +1 | 1022, 5.66; 5 RCR; – | 1022, 5.66; 5 RCR; – |
| w1-100000-n16 | 300 | 1e-6 | binding | 396, 3.69; 5 waves; +3 | 396, 3.69; 5 waves; +3 | 396, 3.69; 5 waves; +3 |
| w1-100000-n16 | 300 | 1e-7 | binding | 1015, 6.19; 5 RCR; +4 | 1015, 6.19; 5 RCR; +6 | 1015, 6.19; 5 RCR; +6 |
| w1-100000-n16 | 300 | 1e-8 | binding | 32.4, 0.23; 5 waves; within | 2489, 13.4; 5 RCR; +2 | 2489, 13.4; 5 RCR; +2 |
| w1-100000-n16 | 400 | 1e-7 | binding | 999, 5.76; 5 RCR; +3 | 999, 5.76; 5 RCR; +4 | 999, 5.76; 5 RCR; +4 |
| w1-100000-n16 | 400 | 1e-8 | binding |  | 2648, 13.9; 5 RCR; +1 | 2648, 13.9; 5 RCR; +1 |
| w1-100000-n16 | 500 | 1e-4 | binding | 297, 3.11; 6 RCR; +1 | 6.87, 0.07; 5 waves; within | 6.87, 0.07; 5 waves; within |
| w1-100000-n16 | 500 | 1e-6 | binding | 13.2, 0.61; 5 waves; within | 13.2, 0.61; 5 waves; within | 13.2, 0.61; 5 waves; within |
| w1-100000-n16 | 500 | 1e-7 | binding | 180, 1.12; 5 waves; +1 | 833, 4.60; 5 RCR; +2 | 833, 4.60; 5 RCR; +2 |
| w1-100000-n16 | 500 | 1e-8 | binding | 0.34, 0.02; ; within | 0.34, 0.02; ; within | 0.34, 0.02; ; within |
| w1-100000-n16 | 1000 | 1e-4 | binding | 186, 1.15; 6 RCR; +1 | 0.30, 0.00; ; within | 0.30, 0.00; ; within |
| w1-100000-n16 | 1000 | 1e-6 | binding | 0.92, 0.01; ; within | 0.92, 0.01; ; within | 0.92, 0.01; ; within |
| w1-100000-n16 | 1000 | 1e-8 | binding | 0.00, 0.00; ; within | 0.00, 0.00; ; within | 0.00, 0.00; ; within |
| w2-100000 | 100 | 1e-8 | binding | 138, 0.81; 6 RCR; +2 | 81.3, 0.54; 5 RCR; within | 81.3, 0.54; 5 RCR; within |
| w2-100000 | 300 | 1e-8 | binding | 181, 1.15; 6 RCR; +2 | 92.8, 0.54; 5 RCR; within | 92.8, 0.54; 5 RCR; within |
| w2-100000 | 400 | 1e-8 | binding | 181, 1.18; 6 RCR; +2 | 76.0, 0.41; 5 RCR; within | 76.0, 0.41; 5 RCR; within |
| w2-100000 | 500 | 1e-8 | binding | 189, 1.05; 6 RCR; +2 | 54.5, 0.28; 5 RCR; within | 54.5, 0.28; 5 RCR; within |
| w2-100000x100 | 100 | 1e-4 | binding | 26.6, 1.43; 7 RCR; – | 40.7, 1.67; 7 Batched; – | 40.7, 1.67; 7 Batched; – |
| w2-100000x100 | 300 | 1e-4 | binding | 39.1, 1.73; 8 Batched; – | 52.9, 1.77; 7 Batched; +1 | 52.9, 1.77; 7 Batched; +1 |
| w2-100000x100 | 300 | 1e-6 | binding |  | 89.9, 2.07; 7 RCR; +3 | 89.9, 2.07; 7 RCR; +3 |
| w2-100000x100 | 300 | 1e-8 | binding |  | 145, 0.94; 6 RCR; +2 | 145, 0.94; 6 RCR; +2 |
| w2-100000x100 | 400 | 1e-4 | binding | 43.1, 1.73; 8 Batched; +3 | 48.4, 1.54; 7 Batched; +1 | 48.4, 1.54; 7 Batched; +1 |
| w2-100000x100 | 400 | 1e-6 | binding |  | 93.0, 2.03; 7 RCR; +2 | 93.0, 2.03; 7 RCR; +2 |
| w2-100000x100 | 400 | 1e-8 | binding |  | 157, 1.00; 6 RCR; +2 | 157, 1.00; 6 RCR; +2 |
| w2-100000x100 | 500 | 1e-6 | binding | 72.7, 1.70; 8 RCR; – | 90.3, 1.92; 7 RCR; +1 | 90.3, 1.92; 7 RCR; +1 |
| w2-100000x100 | 500 | 1e-8 | binding |  | 162, 1.03; 6 RCR; +2 | 162, 1.03; 6 RCR; +2 |

- **The binding level runs the (S|R) family** in 15 of NEON's 18 misses and 18 of the x86 classes' 19.
  RCR there, or Batched at the low degrees.
- **The exceptions are wave levels:** W1@16 at κD = 300, 10⁻⁶ on every class, and on NEON also κD = 100
  at 10⁻⁶ and κD = 500 at 10⁻⁷. They need +1 to +3 on the waves' level (+3 on levels 4 and 5 together at
  κD = 100).
- **One level raised mends most misses:** 13 of NEON's and 15 of x86's, by +1 to +6. Often the raise
  works because Auto then takes the waves (`32×n` in the degrees).
- **Where no single raise does, the error spreads over levels:**
  - W1@16 at κD = 30, 10⁻⁴: levels 3–6;
  - W1@16 at κD = 100, 10⁻⁶ (levels 4 and 5) and, on x86, at 10⁻⁸ (levels 4 and 5 on RCR);
  - W2 at 100× at κD = 100, 10⁻⁴ (levels 6–8), and on NEON at κD 300 and 500.
- **So the term binds on levels that run waves too**, at the residual's cases. Relaxing it on the wave
  levels reopens those misses. Making Auto prefer the waves does not mend the wave levels' own misses,
  and on the other cases needs the cost model overruled.

## 4. Per class: the plateau and the default under the defaults

CH2.3d2's worst trees, constant density, κD 3, 30, 100, 300, 400, 500 and 1000, the six ε,
`--m2l defaults`. The full table per κD is `ch2-3f1-tables.py classes`'.

Per tree and rule, the largest over κD ≤ 500 (κD = 1000 apart) and the six ε: ∇φ's worst box / ε, ∇φ's ℓ2 / ε, φ's worst box / ε, φ's ℓ2 / ε.

| tree | rule | κD | neon | avx512 | avx2 |
| --- | --- | --- | --- | --- | --- |
| w1-100000-n16 | default | ≤ 500 | 24.0 \| 0.38 \| 0.09 \| 0.00 | 37.5 \| 0.37 \| 0.16 \| 0.00 | 37.5 \| 0.37 \| 0.16 \| 0.00 |
| w1-100000-n16 | default | 1000 | 0.02 \| 0.00 \| 0.00 \| 0.00 | 0.02 \| 0.00 \| 0.00 \| 0.00 | 0.02 \| 0.00 \| 0.00 \| 0.00 |
| w2-100000 | default | ≤ 500 | 15.6 \| 0.28 \| 0.08 \| 0.00 | 11.1 \| 0.27 \| 0.08 \| 0.00 | 11.1 \| 0.27 \| 0.08 \| 0.00 |
| w2-100000 | default | 1000 | 1.47 \| 0.00 \| 0.03 \| 0.00 | 0.15 \| 0.00 \| 0.00 \| 0.00 | 0.15 \| 0.00 \| 0.00 \| 0.00 |
| w2-100000x100 | default | ≤ 500 | 9.12 \| 0.47 \| 0.10 \| 0.01 | 10.6 \| 0.46 \| 0.16 \| 0.01 | 10.6 \| 0.46 \| 0.16 \| 0.01 |
| w2-100000x100 | default | 1000 | 0.48 \| 0.00 \| 0.00 \| 0.00 | 0.45 \| 0.00 \| 0.01 \| 0.00 | 0.45 \| 0.00 \| 0.01 \| 0.00 |
| w1-100000-n16 | plateau | ≤ 500 | 1015 \| 6.19 \| 4.64 \| 0.04 | 2648 \| 13.9 \| 10.6 \| 0.05 | 2648 \| 13.9 \| 10.6 \| 0.05 |
| w1-100000-n16 | plateau | 1000 | 186 \| 1.15 \| 2.04 \| 0.01 | 0.92 \| 0.01 \| 0.01 \| 0.00 | 0.92 \| 0.01 \| 0.01 \| 0.00 |
| w2-100000 | plateau | ≤ 500 | 189 \| 1.18 \| 3.19 \| 0.02 | 92.8 \| 0.61 \| 2.14 \| 0.01 | 92.8 \| 0.61 \| 2.14 \| 0.01 |
| w2-100000 | plateau | 1000 | 119 \| 0.63 \| 2.82 \| 0.01 | 19.5 \| 0.09 \| 0.69 \| 0.00 | 19.5 \| 0.09 \| 0.69 \| 0.00 |
| w2-100000x100 | plateau | ≤ 500 | 72.7 \| 1.73 \| 1.03 \| 0.02 | 162 \| 2.07 \| 2.39 \| 0.03 | 162 \| 2.07 \| 2.39 \| 0.03 |
| w2-100000x100 | plateau | 1000 | 105 \| 1.56 \| 1.69 \| 0.02 | 101 \| 0.97 \| 1.34 \| 0.02 | 101 \| 0.97 \| 1.34 \| 0.02 |

- **The default** lies within ε and the bound on every tree, κD and class. Its worst box is 24.0 ε on
  NEON and 37.5 ε on AVX-512 and AVX2; the gate measured 36.05 ε (AVX-512) and 24.0 ε (NEON).
- **The plateau** misses on every class:
  - NEON: W1@16 at κD 30–1000, W2 at 10× at κD 100–500, W2 at 100× at κD 100–500;
  - x86: W1@16 at κD 30–500, W2 at 100× at κD 30–500 (W2 at 10× within).
- **The levels as run** (W1@16, κD = 300, plateau, 10⁻³, NEON): level 4 waves, levels 5 and 6 Batched
  (p 7). Under the default the degrees rise, level 5 runs RCR, and the near rule makes level 6's V
  pairs near pairs.

## 5. Potentials only (A17)

φ on the plateau, over the same runs (§4's last two figures per cell):
- ℓ2 at most 0.05 ε and worst box at most 10.6 ε on every tree, κD and class: within ε and the bound;
- ∇φ on the same runs misses by up to 13.9 ε (ℓ2).

The term serves ∇φ alone, as CH2.5 found (φ's worst box 0.13 ε where ∇φ's was 36.05 ε).
- A potential-only evaluation could keep the plateau. A rule reading whether gradients are asked reads a
  setting, not data (constraint 9).
- It would save the term's cost there: 1.16× by geometric mean on random charges, CH2.3d2 §8.
- These runs computed ∇φ as well. A run without gradients has the same degrees and M2Ls, except where
  the near rules' costs, which count the gradients, move V pairs. The task that adopts it runs them
  without gradients.

## 6. What follows

- **Keep the term as it is.**
  - It meets ε and the bound on every worst tree on all three classes (§4).
  - Relaxing it on the wave levels reopens misses at κD 100–500 (§3).
  - Auto preferring the waves leaves the wave levels' own misses.
  - Auto preferring pruning cannot reach the binding levels: they are the coarsest occupied leaf level
    or near it, which the rule never prunes (A15; CH2.3g, off the list, has the clause).
- **Restate the cause** in proposal §3.5 and §5.5:
  - at κ a ≳ 5, the error of the truncated (S|R) M2L (RCR, Batched, Dense) under damping, beyond the
    level's own part at κ a ≈ 13;
  - at κD 100–300, a residual that the waves share (the expansions' truncation or the field norm, not
    separated here).
- **H5 (CH5.1)** reuses the rule for Im k. The same cause predicts that the term binds wherever the (S|R)
  family runs on strongly damped levels: an Also on CH5.1.
- **Named Rotation with the near rules off misses under the term** at κD ≥ 300 (§2.1): a limit for
  proposal §5.5.
- **Potentials only:** a new task off the list (§5).
- **CH2.3f2** has nothing to change in the rule. It closes with the proposal's statement and this report,
  unless the sign-off asks otherwise.

## 7. Questions for sign-off

Signed off on #302 (the user, 2026-12-04: "Q1-4 as recommended"): all four as recommended below.

1. **Keep Yukawa's term as it is** (`DegreeRule::CALIBRATED`, c = 0.5, c₂ = 0.10) under the M2L Auto
   runs?
   - It meets ε and §9.1's bound on CH2.3d2's worst trees under all three classes, at most 37.5 ε (§4).
   - Relaxing it on wave levels reopens misses at 10⁻⁶ and 10⁻⁷ (§3).
   - Alternative: relax it where the waves run at κD ≥ 1000 only, where the waves on the plateau meet
     the bound at every ε on W1@16 (§2.1). That ties the degree to Auto's choice, which reads the
     degree, for a gain at κD ≥ 1000 alone.
2. **Amend proposal §3.5 and §5.5** to the measured cause, and add an Also on CH5.1 for Im k?
   - At κ a ≳ 5 the term compensates the truncated (S|R) M2L's error under damping.
   - At κD 100–300 it also covers a residual that the waves share.
   - The field-norm explanation is not the binding cause at κD ≥ 500.
3. **Add a task off the priority list, CH2.3h:** Yukawa's plateau when no gradients are asked?
   - A17: φ is within ε and the bound on the plateau on every worst tree and class.
   - It would run without gradients on CH2.3d2's and CH2.1b's cases on every class, timed against the
     term.
   - Alternative: leave it; the gain is on potential-only Yukawa calls only.
4. **CH2.3f2 closes with the amendment** of question 2 and no change to the rule, with named Rotation
   with the near rules off stated in §5.5 as outside the term's cover (§2.1: up to 444 ε at κD = 1000)?
   - Alternative: CH2.3f2 extends the term to that setting.
