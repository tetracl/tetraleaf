# Helmholtz CH5.3: complex k against FMM3D

Helmholtz task CH5.3 ([docs/helmholtz/tasks/CH5.3.md](../../docs/helmholtz/tasks/CH5.3.md)); proposal
[docs/design/helmholtz-fmm-proposal.md](../../docs/design/helmholtz-fmm-proposal.md) §10 CH5.3, §5.6, §9.1, §9.2
(the H5 row) and §8 R12. Measured on 2026-12-06 from branch `tbetcke/h-ch5-3`: Kathleen from commit 69f650cb
(`worst-w2` from de60f99b), locust from 889284b6 (`worst-w2` from de60f99b) (the same library; the example writes its log lines whole, §6). Each Kathleen job had one
exclusive node (2 × 20 Cascade Lake cores, Xeon Gold 6248, `singlenode`; the slow nodes c11b-004 and c11b-013
excluded):

| job | node | stage | cases | seconds |
| --- | --- | --- | --- | ---: |
| 688595 | node-c11a-141 | `grid-low` | W1 at Re kD 10, 30, 100 × Im kD 1, 10, 30, 100, 300, both densities | 198 |
| 688596 | node-c11b-036 | `grid-300` | W1 at Re kD 300 (716,198 points), the same Im kD and densities | 845 |
| 688597 | node-c11a-141 | `grid-500` | W1 at Re kD 500 (1,989,437 points), the same | 3,003 |
| 688598 | node-c11b-036 | `worst`, AVX-512 | CH5.2's worst cases (§4) | 1,442 |
| 688599 | node-c11a-071 | `worst`, AVX2 (`H_P2P=avx2`) | the same | 1,525 |
| 688655 | node-c11a-067 | `worst-w2`, AVX-512 | W2 at 300 + 0.1i, §9.1's N (1,147,984 points), added after the self-review (§4) | 297 |
| 688656 | node-c11a-067 | `worst-w2`, AVX2 | the same | 215 |

and locust (NEON, Neoverse-V2, 72 cores) ran `worst` from 19:35 to 19:45 and `worst-w2` at 19:56, at a load of 15–33 from other users'
work (the accuracy does not depend on it; no time here decides anything).

Every launch ran `tools/helmholtz/tasks/ch5-3-runs.sh`, that is `tools/fmm3d/run.sh helmholtz` with complex k
(`<workload>@<Re kD>+<Im kD>i`, added here), a release build, rustc 1.99.0 and BLAS threads 1. FMM3D v2.1.0
(commit `70455e0`, T9's pin) in its two builds, `default` (FAST_KER=OFF) and `fastker` (FAST_KER=ON), with the
driver of CH4.5 and CH2.5 (gcc 12.3.0 on Kathleen, the system's gcc 11.4.1 on locust). Ours ran on 4 ranks × 10
threads on Kathleen (CH3.6's split) and 1 × 72 on locust, under the library's defaults (`--settings defaults`:
`DegreeRule::CALIBRATED` with CH5.1b's complex term, pruning by Im k, Auto's M2L, the diagonal form's time rule with
S6's damping factor, the V, W and X rules of the cost model); FMM3D on 40 or 72 OpenMP threads. §9.1's random complex
charges and the constant density (q = 1), one vector, potentials and gradients. Raw outputs:
`fmm-archive/kathleen/runs/ch5-3/` and `fmm-archive/locust/runs/ch5-3/` beside the repository (never in it); the M6's
smoke runs in `fmm-archive/m6/runs/ch5-3/`.

## Summary

1. **Ours within ε everywhere.** Over CH5.1a's grid on W1 (Re kD 10, 30, 100, 300, 500 × Im kD 1, 10, 30, 100,
   300, §9.1's N), both densities, ε = 10⁻³, 10⁻⁶, 10⁻⁸: 150 of 150 within ε at the samples, φ and ∇φ each, the
   largest 0.284 ε (∇φ, constant density, 500 + 10i at 10⁻⁸). On CH5.2's five worst cases at D1's six ε: 90 of 90 over
   the three machine classes, the largest 0.733 ε (NEON, W1 500 + 30i at 10⁻⁵, CH5.2's own NEON worst) (§2, §4).
2. **FMM3D in R12's region, read by Im k:** on the random charges 130 of 130 within 2× its eps, the largest 1.13×
   (100 + 1i at 10⁻³, its known iprec-1 miss near kD = 100, CH6.2d). Outside the region (Im kD ≥ 100 at 10⁻⁸) it
   misses on the random charges by up to 4.32×, as R12 predicts (§2).
3. **On W1's constant density FMM3D's ∇φ misses inside the region**, in 56 of its 130 in-region runs and by up to
   62.6× (300 + 10i at 10⁻³): at Re kD ≥ 100 at every Im kD, the largest from Im kD = 10 (at Im kD = 1 up to 4.86×, and
   2.02× at 10⁻⁶), and once below (10 + 30i at 10⁻³, 1.18×). Its φ stays within 2.03× (100 + 1i at 10⁻³, the iprec-1
   case). Outside the region, up to 336×. CH2.5 found the same under Yukawa (33×); at real k on the same density FMM3D
   is within its eps but for its iprec-1 miss at kD = 100 and 10⁻³ (CH4.4a). This is FMM3D's finding, not ours;
   question 1 asks to record it in the proposal (§2).
4. **The full-target crosscheck** (against FMM3D `default` at 10⁻¹²): in 139 of the grid's 150 case × ε the reference
   does not limit, and there our all-target ℓ2 is at most 0.308 ε and our worst box at most 37.8 ε. The 11 limited
   ones all lie at Im kD ≥ 100 and ε ≤ 10⁻⁶ (R12's region of FMM3D's misses at 10⁻¹²). On the worst cases, where the
   reference limits nowhere, the all-target ℓ2 is at most 0.687 ε and the worst box over every point 86.3 ε (W2
   500 + 0.1i at 10⁻⁷, every class), within §9.1's 100 ε; CH5.2's box measure on the same run, over its own targets
   against our direct sum, gave 61.6 ε (§3, §4). The roadmap's Also (CH5.2's question 3: the all-target ℓ2 reported beside the samples) is these
   columns.
5. **Times** at the same requested ε, not matched accuracy: ours (build plus one evaluation) 0.17× FMM3D default and
   0.35× fastker (geometric means) at Re kD = 500, 0.24× and 0.44× at 300 (§5).
6. **A tooling defect found and fixed:** under Open MPI 5 (the M6, locust) `helmholtz_fmm3d compare`'s stderr lines
   reached its stdout in pieces, cutting the table short; the example now writes each line whole, and the tables'
   `check` catches it (§6). Kathleen's Open MPI 4 was not affected; locust's `worst` stage ran again after the fix.

## 1. Method

As CH2.5 ([helmholtz-ch2-5.md](helmholtz-ch2-5.md) §1), at complex k:

- **The problems.** `helmholtz_fmm3d problem --kd <Re kD> --kim <Im kD>` writes each case's points (W1 and W2 take N
  from Re kD, §9.1), its charge vector and its 1,000 sampled targets.
- **FMM3D.** The driver's `helmholtz` mode with `ZK_RE ZK_IM` = `Re kD Im kD`, once per eps under
  `tools/fmm3d/maxrss.py`, and, for `default`, at 10⁻¹² (the crosscheck's reference, with its full output). The driver
  checks FMM3D's conventions on two points first (CH1.4).
- **Ours and the measures.** `helmholtz_fmm3d compare` runs our FMM at each ε and measures both codes against the same
  f64 direct sum at the samples (`tetraleaf_ref::helmholtz::p2p::direct_sum` at complex k, × 1/(4π)) with §9.1's
  relative ℓ2 norms of φ and ∇φ, each read (§9.2's H5 row). Each output is then compared with FMM3D's 10⁻¹² output at
  every point: the relative ℓ2 errors over all N targets and the worst box of our FMM's deepest level.
- **Gated:** ours within ε at the samples, φ and ∇φ. **Compared:** FMM3D on the random charges in R12's region (CH1.4
  report §5, question 2, signed off 2026-10-28; CH2.5's reading), within 2× its eps, the region read by Im kD
  (Im kD ≤ 30 at every eps, eps ≥ 10⁻⁶ beyond; CH1.4's diagnostic found the misses follow Im k, not Re k).
  **Reported:** FMM3D on the constant density and outside the region; both codes' times.
- **The reference's limit.** A case × ε is "ref-limited" where the reference's own error at the samples exceeds ε/100
  (CH2.5's rule): the crosscheck there shows the reference, not the run.
- **Classes.** The grid ran on AVX-512 only: CH5.1b ran CH5.1a's W1 grid under today's term on AVX-512, AVX2 and NEON
  against our own direct sum (0 of 1,980 runs outside target), and FMM3D and the crosscheck do not depend on our class.
  The worst cases ran on all three (§4).

Of the grid's 150 runs, 62 have levels on the diagonal form and 66 levels on the waves (our logs' level lines); at
Im kD ≥ 100 with small Re kD the far field is pruned or absent.

## 2. Within ε: the gate

`ch5-3-tables.py gate grid-low grid-300 grid-500`, condensed: per (Re kD, Im kD) the largest error over φ and ∇φ and
over the three ε, over ε (ours) or eps (FMM3D, both builds).

Ours, random charges:

| Re kD | Im 1 | Im 10 | Im 30 | Im 100 | Im 300 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 | 1.8e-7 | 2.2e-7 | 3.1e-7 | 6.5e-7 | 1.7e-6 |
| 30 | 0.0018 | 0.00058 | 0.00013 | 1.3e-5 | 1.3e-6 |
| 100 | 0.0061 | 0.00077 | 0.00071 | 0.0004 | 0.00072 |
| 300 | 0.0084 | 0.00077 | 0.00062 | 0.0006 | 0.00016 |
| 500 | 0.0065 | 0.00069 | 0.00047 | 0.00058 | 0.00068 |

Ours, constant density (∇φ in every cell above 10⁻³):

| Re kD | Im 1 | Im 10 | Im 30 | Im 100 | Im 300 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 | 2.5e-7 | 8.3e-7 | 1.8e-6 | 3.8e-6 | 5.5e-6 |
| 30 | 0.0051 | 0.0053 | 0.0011 | 0.00021 | 1.7e-5 |
| 100 | 0.057 | 0.045 | 0.035 | 0.018 | 0.035 |
| 300 | 0.036 | 0.18 | 0.064 | 0.045 | 0.013 |
| 500 | 0.025 | **0.28** | 0.14 | 0.12 | 0.084 |

At Re kD = 10 the whole sum is near field at every Im kD (796 points), so both codes are near round-off there.

FMM3D, random charges (in R12's region; outside it, Im kD ≥ 100 at 10⁻⁸, in brackets):

| Re kD | Im 1 | Im 10 | Im 30 | Im 100 | Im 300 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 | 0.07 | 0.049 | 0.16 | 2.2e-8 (3.6e-7) | 9.2e-9 (9.2e-7) |
| 30 | 0.059 | 0.032 | 0.1 | 0.00049 (4.4e-5) | 1.3e-8 (1.3e-6) |
| 100 | 1.13 | 0.65 | 0.19 | 0.36 (**3.3**) | 0.032 (**4.3**) |
| 300 | 0.39 | 0.31 | 0.14 | 0.09 (**1.8**) | 0.043 (0.41) |
| 500 | 0.21 | 0.14 | 0.16 | 0.18 (**1.5**) | 0.034 (0.24) |

FMM3D, constant density (reported; outside the region in brackets):

| Re kD | Im 1 | Im 10 | Im 30 | Im 100 | Im 300 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 | 0.27 | 0.3 | **1.2** | 1.4e-7 (2.1e-6) | 2.8e-8 (2.8e-6) |
| 30 | 0.34 | 0.81 | 0.97 | 0.011 (0.0013) | 1.8e-7 (1.8e-5) |
| 100 | **4.9** | **43** | **14** | **27** (**140**) | **2.4** (**296**) |
| 300 | **1.8** | **63** | **29** | **17** (**231**) | **5.7** (**90**) |
| 500 | 0.81 | **44** | **58** | **50** (**336**) | **14** (**78**) |

The tables' line: "Ours within ε (φ and ∇φ): 150 of 150 (largest 0.284 ε). FMM3D on the random charges in R12's
region within 2× eps: 130 of 130 (largest 1.13× eps). On the constant density in the region the largest 62.6× eps,
above eps: 56. Outside the region the largest 336× eps, above eps: 18."

**The constant density.** FMM3D's misses there are ∇φ: its φ over the whole grid in the region is at most 2.03× eps
(100 + 1i at 10⁻³, the iprec-1 miss also seen on the random charges), its ∇φ up to 62.6×. The pattern is CH2.5's under
Yukawa (W1's constant density, ∇φ up to 33× at κD = 100, φ within): with damping the constant density's ∇φ is small at
the targets against φ, so an error of FMM3D's usual absolute size is large relative to ‖∇φ‖. At real k on the same
density FMM3D is within its eps but at kD = 100 and 10⁻³ (CH4.4a: 2.6×, iprec 1). Our ∇φ there is at most 0.28 ε: the degrees read the damping
(CH5.1b), and the rule is calibrated on ∇φ. Proposal §9.1 already says that which of φ and ∇φ is the safer measure
depends on the field, and §9.2's "Limits" give CH2.5's Yukawa case; question 1 adds the complex-k one.

## 3. The full-target crosscheck

`ch5-3-tables.py cross grid-low grid-300 grid-500`. The reference is FMM3D `default` at 10⁻¹² (its own errors at the
samples in the case files' "Reference:" lines: 1.3·10⁻¹⁵ to 1.4·10⁻¹¹ at Im kD ≤ 30, the largest the constant density's
∇φ at Re kD 300 and 500 with Im kD = 10; up to 1.2·10⁻⁷ in ∇φ on the constant density at Im kD = 300).

- **Read (139 of 150 case × ε):** our all-target ℓ2 at most 0.308 ε (∇φ, constant, 300 + 10i at 10⁻⁸, against 0.183 ε
  at the samples), our worst box at most 37.8 ε (the same run). FMM3D `default`'s worst box at most 1.23·10⁴ eps (the
  constant density's ∇φ, §2).
- **Ref-limited (11):** every one at Im kD ≥ 100: the constant density at 30, 100, 300 and 500 + 100i and at 300 and
  500 + 300i at 10⁻⁸, the last two also at 10⁻⁶ (10 + 100i, 10 + 300i, 30 + 300i and 100 + 300i are not limited), and
  three random cases at 10⁻⁸ (30 + 100i, 300 + 300i, 500 + 300i). There the crosscheck reads the reference's error:

| k D | density | ε | reference φ, ∇φ | ours all φ, ∇φ / ε | ours worst box φ, ∇φ / ε | ours at the samples, ∇φ / ε |
| --- | --- | --- | --- | --- | --- | ---: |
| 300 + 300i | constant | 1e-8 | 2.96e-10, 7.52e-8 | 0.0639, 14.3 | 11.1, 2,064 | 0.0129 |
| 500 + 300i | constant | 1e-8 | 4.17e-10, 1.20e-7 | 0.0386, 12.5 | 5.76, 1,421 | 0.0837 |
| 500 + 100i | constant | 1e-8 | 1.67e-11, 4.29e-9 | 0.00183, 0.473 | 0.25, 55.0 | 0.0757 |
| 300 + 300i | random | 1e-8 | 6.69e-10, 4.79e-10 | 0.0968, 0.0739 | 15.2, 8.9 | 0.0006 |

  In the first row the reference's ∇φ error at the samples (7.5·10⁻⁸, 7.5 ε) is what the all-target 14.3 ε shows;
  ours at the same samples is 0.0129 ε.

## 4. The worst cases on three classes

CH5.2 named its worst runs (its report §2): by ℓ2 W2 300 + 0.1i at 10⁻⁵ (x86, 0.565 ε) and W1 500 + 30i at 10⁻⁵ (NEON,
0.733 ε), by box W1@16 500 + 3i at 10⁻⁸ (x86, 65.5 ε) and W2 500 + 0.1i at 10⁻⁷ (61.6 ε, every class); W2 at 10⁵ points
at 300 + 0.1i was its other ℓ2 worst (0.547 ε x86, 0.612 ε NEON). The `worst` stage ran W1@16 500 + 3i, W1 500 + 30i,
W2 500 + 0.1i and W2 at 10⁵ points at 300 + 0.1i; the self-review found that it had left out W2 300 + 0.1i at §9.1's N,
which `worst-w2` then ran. Each with the constant density at D1's six ε, FMM3D `default`, on AVX-512, AVX2 and NEON.
`ch5-3-tables.py gate|cross worst-avx512 worst-avx2 neon worst-w2-avx512 worst-w2-avx2 neon-w2`:

| class | runs within ε | largest at the samples / ε | largest all-target ℓ2 / ε | worst box / ε (every point) |
| --- | ---: | --- | --- | --- |
| AVX-512 | 30 of 30 | 0.565 (W2 300 + 0.1i, 10⁻⁵, ∇φ) | 0.624 (the same) | 86.3 (W2 500 + 0.1i, 10⁻⁷, ∇φ) |
| AVX2 | 30 of 30 | 0.565 (the same) | 0.624 (the same) | 86.3 (the same) |
| NEON | 30 of 30 | 0.733 (W1 500 + 30i, 10⁻⁵, ∇φ) | 0.687 (W2 300 + 0.1i, 10⁻⁵) | 86.3 (W2 500 + 0.1i, 10⁻⁷, ∇φ) |

The two x86 classes agree in every error, as in CH5.2, and the samples reproduce CH5.2's worst ℓ2 to the digits shown
(0.565 ε on x86, 0.733 ε on NEON; W2 300 + 0.1i on NEON 0.605 ε). The reference limits none of the 90 runs (its errors
10⁻¹⁴ to 10⁻¹¹). The worst box, 86.3 ε, is §9.1's measure as defined: per box of the deepest level the largest error
at one of its targets over the reference's RMS over all targets, here every one of the 3,188,840 points against FMM3D
at 10⁻¹². CH5.2's 61.6 ε on the same run (its sampled ℓ2 errors are the same, 0.0287 ε and 0.108 ε) is the box measure
of `helmholtz_boxes`: the 1,000 samples and two targets per box against our own direct sum, over the RMS of those
targets. The two differ in both the targets and the denominator, not only in coverage (the φ box reads 21 ε there,
13.6 ε here). 86.3 ε is within §9.1's 100 ε; the H4 gate's real-k record of 76.3 ε (W2 500 at 10⁻⁷) is of
`helmholtz_boxes`' kind. Question 2 asks to record this one in §9.1, with its measure named.

FMM3D on these cases: W1 500 + 30i misses in ∇φ at 10⁻³ to 10⁻⁶ (55.7×, 24.7×, 16.7×, 9.15×), within at 10⁻⁷ and
10⁻⁸; the others within but at 10⁻³ (W1@16 5.22×, W2 at 10⁵ 1.39×, W2 300 + 0.1i 1.53×, W2 500 + 0.1i 1.08× on
locust) and W1@16 at 10⁻⁶ (1.84×).
FMM3D `default` at 10⁻³ on W2 500 + 0.1i (3,188,840 points) was killed for memory on both Kathleen nodes (peak
188 GB of the node's 192 GB; 199 GB on locust, which has 470 GB); its other eps took 61–86 GB. The row is "failed" in
both x86 files; ours and the reference ran. On W2 300 + 0.1i FMM3D at 10⁻³ took 73 GB, its other eps 24–47 GB.

## 5. Times

`ch5-3-tables.py time grid-low grid-300 grid-500`, at the same requested ε (not matched accuracy, which §9.2 asks only
after CH4.5 and CH7.6), Kathleen, ours 4 × 10, FMM3D on 40 threads. Geometric means over the case × ε of each Re kD
(both densities, three ε, five Im kD), ours build plus one evaluation over FMM3D's call:

| Re kD | N | over FMM3D default | over FMM3D fastker | ours evaluation alone over fastker |
| ---: | ---: | --- | --- | ---: |
| 100 | 79,578 | 0.40 (0.21–1.01) | 0.93 (0.47–1.89) | 0.60 |
| 300 | 716,198 | 0.24 (0.12–0.66) | 0.44 (0.21–1.76) | 0.31 |
| 500 | 1,989,437 | 0.17 (0.07–0.32) | 0.35 (0.11–1.13) | 0.26 |

At Re kD ≤ 30 (796 and 7,162 points) both take milliseconds and the ratios scatter (0.15–20.9).

## 6. The output splice under Open MPI 5

The M6's smoke run (Open MPI 5.0.11) wrote pieces of `compare`'s stderr lines into its stdout, the table, in 3 of 6
launches through the runs script, none of 14 launched by hand (e.g. `W1 kD = 30 + 10i ε = 1e-3: levels 4, leaf level 1| W1 | 7162 | …`), and so did
all four `worst` launches on locust (Open MPI 5.0.10). The table ends at the spliced line, so the later ε are lost to
the parser. `eprintln!` writes a line in several `write` calls, and Open MPI 5's output forwarding passed some of the
pieces to stdout; a line written in one call was not split (locust, 6 of 6 launches clean after the change, 2 of 3
spliced before). The fix: `helmholtz_fmm3d`'s log lines go through `log_line!`, one `write_all` per line. Kathleen's
Open MPI 4.1.6 wrote all 58 of its files clean before the fix. `ch5-3-tables.py check` now takes each case's ε and
codes from the launch's command line in its `.log` and flags any spliced line; of this report's 65 case files it
flags only FMM3D's failed row in the two x86 files of W2 500 + 0.1i (§4). The spliced first locust run is kept
as `fmm-archive/locust/runs/ch5-3/neon-spliced/`; the M6's as
`fmm-archive/m6/runs/ch5-3/smoke-spliced*`.

The M6 smoke run (W1 at 30 + 10i, 7,162 points, both densities, 10⁻³ and 10⁻⁶, FMM3D `default`) after a clean launch:
ours at most 0.0215 ε, FMM3D within eps (its constant-density ∇φ at 0.805 eps), the crosscheck not limited.

## 7. Questions for sign-off

1. **R12 and §9.2 under complex k.** FMM3D in R12's region, read by Im k, meets 2× its eps on the random charges (130
   of 130), and misses outside it as R12 says (up to 4.32× at 10⁻⁸). On W1's constant density its ∇φ misses inside
   the region by up to 62.6× (φ within 2.03×), as CH2.5 found under Yukawa. Recommendation: amend the proposal's R12
   row and §9.2's "Limits" with the complex-k case ("for complex k R12's region is read by Im k; on W1's constant
   density FMM3D's ∇φ misses inside it, by up to 62.6×, mostly at Re kD ≥ 100 and at every Im kD, its φ within
   2.03×; CH5.3"),
   and the H5 row of §9.2's table with what CH5.3 compared. Ours is gated on the direct sum alone, so no rule
   changes. Alternative: leave the proposal and keep the finding in this report.
2. **The box measure over every point under complex k.** Recommendation: add to §9.1's record of the worst box within
   D1 "under complex k at most 86.3 ε, W2 500 + 0.1i with the constant density at 10⁻⁷, on all three classes, in the
   full-target crosscheck (every point, against FMM3D at 10⁻¹², the RMS over all targets; `helmholtz_boxes`' measure
   on the same run, over the samples and two targets per box against our direct sum, 61.6 ε; CH5.3 §4, CH5.2 §2)"
   beside the H4 gate's 76.3 ε; the 100 ε bound stands. Alternative: leave §9.1 as it is.
3. **The acceptance as read** (CH2.5's reading carried to complex k): the grid of CH5.1a on W1 at three ε, both codes
   at the same requested ε, ours gated within ε at the samples (150 of 150, and 90 of 90 on CH5.2's five worst cases over
   three classes), FMM3D compared on the random charges in R12's region read by Im k and reported elsewhere, the crosscheck
   read where the reference is below ε/100 (the all-target ℓ2 reported, the roadmap's Also), the grid on AVX-512 alone
   with CH5.1b's three-class grid behind it, times at the same requested ε. Recommendation: accept; CH5.3 is done and
   H5.G follows.

Signed off 2026-12-06 by the user, "Q1-3 as recommended": the proposal's R12 row, §9.1 (the worst box under complex k,
its measure named) and §9.2 ("Limits" and the H5 row) amended at CH5.3, with Appendix A's line; the acceptance as
read.

## 8. Reproduce

```sh
tools/kathleen/sync.sh
R=/scratch/scratch/ucahtbe/fmm/runs/ch5-3
for s in grid-low grid-300 grid-500; do
    tools/kathleen/submit.sh --time=06:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
        "tools/helmholtz/tasks/ch5-3-runs.sh $R/$s $s"
done
tools/kathleen/submit.sh --time=06:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
    "tools/helmholtz/tasks/ch5-3-runs.sh $R/worst-avx512 worst"
tools/kathleen/submit.sh --time=06:00:00 --exclude=node-c11b-004,node-c11b-013 -- run.sbatch \
    "H_P2P=avx2 PROBLEMS=$R/problems-avx2 tools/helmholtz/tasks/ch5-3-runs.sh $R/worst-avx2 worst"
tools/gh200/sync.sh
tools/gh200/remote.sh 'tools/helmholtz/tasks/ch5-3-runs.sh /data/ucahtbe/fmm/runs/ch5-3/neon worst'
tools/gh200/remote.sh 'tools/helmholtz/tasks/ch5-3-runs.sh /data/ucahtbe/fmm/runs/ch5-3/neon-w2 worst-w2'
# and worst-w2 on Kathleen as worst above, into $R/worst-w2-avx512 and $R/worst-w2-avx2
# the tables, from the fetched directories
tools/helmholtz/tasks/ch5-3-tables.py check grid-low grid-300 grid-500 worst-avx512 worst-avx2 neon worst-w2-* neon-w2
tools/helmholtz/tasks/ch5-3-tables.py gate  grid-low grid-300 grid-500     # §2; the worst directories for §4
tools/helmholtz/tasks/ch5-3-tables.py cross grid-low grid-300 grid-500     # §3; the same for §4
tools/helmholtz/tasks/ch5-3-tables.py time  grid-low grid-300 grid-500     # §5
```
