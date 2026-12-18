# Helmholtz CH9.0c2a: the FMM's dipole P2P on the SIMD kernels

Record: `docs/helmholtz/tasks/CH9.0c2a.md`. Runs, 2026-12-14:
- the M6 (NEON, 1 × 4, accuracy only, loaded by the other lanes);
- Kathleen job 692455 (node-c11a-002, 4 × 10: the matrix on AVX-512 and AVX2's eight cases);
- Kathleen job 692456 (node-c11a-005, 4 × 10: the timed per pair and FMM runs);
- locust (Neoverse V2, 8 × 9, the quiet gate on; load 2.4 before the timed launches).

The reference is `main`'s binary at the merge base 54868f68, built in a tree and target directory of its own and run
under the same defaults: CH9.0b2's path, with the reference dipole P2P on the same machine class, tree, leaves and
degrees. Raw outputs: `fmm-archive/{m6,kathleen,locust}/ch9-0c2a/`.

## 1. Summary

- **The errors are the reference's.** Of 489 rows (cases × ε of CH9.0b2's stages), none is outside the plan's pass
  e_kernel ≤ 1.01 e_reference + 10⁻¹⁵, φ and ∇φ:
  - NEON: 210 rows;
  - AVX-512: 255 rows;
  - AVX2: 24 rows.
  Where the errors are above 10⁻¹⁴, the ratios lie in 0.989–1.0084. AVX2's 24 rows have ratio 1.000 to the printed
  digits.
- **The floor.** The 10⁻¹⁵ floor decided 15 rows: W1 at kD 10 and 10 + i with real moments, whose errors are
  1.3–3.2·10⁻¹⁵ (the FMM there is all near field, and the errors print to three digits).
- **The FMM's P2P** (W1 at kD 100, ε 10⁻⁶, dipoles, medians of three launches each in A B B A A B):
  - 10.2× (complex moments) and 10.8× (real) faster on Kathleen, the evaluation 3.5× and 3.9× faster;
  - 2.7× and 3.1× faster on locust, the evaluation 1.9× and 2.1× faster.
- **Per pair** (W1 cells, one thread, geometric means), against the reference:
  - AVX-512 6.2–20.8× faster, AVX2 2.3–10.5×;
  - NEON 1.1–4.8×; NEON's least gain is Yukawa in f64, 1.1–1.3×, whose reference is already one real call over the
    targets.
- **A dipole against a charge.** A dipole pair costs 1.1–1.6× a charge pair of the same kind on the same kernel: the
  ratio CH9.0c2b's prices start from.

## 2. Accuracy: the kernels against the reference P2P

`tools/helmholtz/tasks/ch9-0c2a-tables.py ratios <out>`. The measure is the samples' relative ℓ2 errors of φ and ∇φ against
`direct_sum_dipoles` (§9.1), at ε 10⁻³, 10⁻⁶ and 10⁻⁸.

| class (machine) | cases | rows | outside | largest ratio, errors > 10⁻¹⁴ | largest ratio, all | rows decided by the floor |
| --- | ---: | ---: | ---: | --- | --- | ---: |
| NEON (M6) | 70: `w1`, `w1-normal` to kD 100, `w3` | 210 | 0 | 1.0073 (W3 at κD 1, 10⁻⁸) | 1.0333 (W1 at kD 10 + i, real moments, φ 1.86 against 1.80·10⁻¹⁵) | 9 |
| AVX-512 (Kathleen) | 85: `w1`, `w1-normal`, `w3` to kD 500 | 255 | 0 | 1.0084 (W3 at kD 10, real moments, 10⁻⁸) | 1.0221 (W1 at kD 10 + i, real moments, φ at 1.8·10⁻¹⁵) | 6 |
| AVX2 (Kathleen, `--p2p avx2`) | CH9.0b2's 8 | 24 | 0 | 1.000 | 1.000 | 0 |

The smallest ratio is 0.989: the kernels sometimes land closer. No row of CH9.0b2's matrix changed from within ε to
outside it; the errors are the same to 1 %.

## 3. Per pair

`helmholtz_dipole_p2p` (W1 n_t = 8–128, per pair and gathered, one thread, k = 1, damped 1 + 0.1i, Yukawa κ = 1).
"speed-up": the kernel's pairs per second over the reference's per-target `p2p_dipoles` (Yukawa: `p2p_dipoles_yukawa`).
"d / q": the dipole kernel's time per pair over the charges' kernel's of the same kind. Geometric means over the 12
cells. Before timing, every code was checked against the direct sums (1e-5 in f32, 1e-13 in f64).

Kathleen (Xeon Gold 6248, job 692456):

| precision | output | code | speed-up complex d | speed-up damped d | speed-up Yukawa d | real d / q | complex d / q | damped d / q | Yukawa d / q |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| f32 | φ | tetraleaf-simd avx512 (default) | 18.75 | 15.38 | 12.32 | 1.28 | 1.31 | 1.20 | 1.22 |
| f32 | φ | tetraleaf-simd scalar | 0.95 | 0.95 | 1.00 | 1.11 | 1.15 | 1.14 | 1.33 |
| f32 | φ | tetraleaf-simd avx2 | 10.50 | 8.48 | 6.46 | 1.11 | 1.15 | 1.18 | 1.24 |
| f32 | φ, ∇φ | tetraleaf-simd avx512 (default) | 20.84 | 14.75 | 14.60 | 1.25 | 1.32 | 1.48 | 1.33 |
| f32 | φ, ∇φ | tetraleaf-simd scalar | 1.04 | 1.04 | 1.10 | 1.44 | 1.47 | 1.46 | 1.32 |
| f32 | φ, ∇φ | tetraleaf-simd avx2 | 9.90 | 8.33 | 7.45 | 1.35 | 1.45 | 1.44 | 1.20 |
| f64 | φ | tetraleaf-simd avx512 (default) | 13.50 | 11.84 | 6.15 | 1.26 | 1.18 | 1.10 | 1.26 |
| f64 | φ | tetraleaf-simd scalar | 0.99 | 1.00 | 0.97 | 1.07 | 1.07 | 1.07 | 1.18 |
| f64 | φ | tetraleaf-simd avx2 | 6.09 | 4.27 | 2.31 | 1.06 | 1.07 | 1.28 | 1.22 |
| f64 | φ, ∇φ | tetraleaf-simd avx512 (default) | 13.14 | 9.70 | 6.79 | 1.18 | 1.31 | 1.48 | 1.37 |
| f64 | φ, ∇φ | tetraleaf-simd scalar | 0.95 | 0.96 | 1.13 | 1.25 | 1.26 | 1.20 | 1.17 |
| f64 | φ, ∇φ | tetraleaf-simd avx2 | 4.68 | 4.38 | 2.96 | 1.47 | 1.58 | 1.12 | 1.16 |

locust (Neoverse V2):

| precision | output | code | speed-up complex d | speed-up damped d | speed-up Yukawa d | real d / q | complex d / q | damped d / q | Yukawa d / q |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| f32 | φ | tetraleaf-simd neon (default) | 4.09 | 3.23 | 3.21 | 1.25 | 1.23 | 1.08 | 1.19 |
| f32 | φ | tetraleaf-simd scalar | 0.98 | 0.98 | 1.14 | 1.20 | 1.20 | 1.20 | 1.30 |
| f32 | φ, ∇φ | tetraleaf-simd neon (default) | 4.84 | 4.28 | 3.01 | 1.25 | 1.33 | 1.17 | 1.37 |
| f32 | φ, ∇φ | tetraleaf-simd scalar | 1.11 | 1.11 | 1.10 | 1.35 | 1.36 | 1.36 | 1.24 |
| f64 | φ | tetraleaf-simd neon (default) | 2.65 | 2.12 | 1.11 | 1.14 | 1.11 | 1.10 | 1.15 |
| f64 | φ | tetraleaf-simd scalar | 0.97 | 0.97 | 1.00 | 1.07 | 1.07 | 1.08 | 1.32 |
| f64 | φ, ∇φ | tetraleaf-simd neon (default) | 2.66 | 2.39 | 1.27 | 1.20 | 1.35 | 1.17 | 1.30 |
| f64 | φ, ∇φ | tetraleaf-simd scalar | 1.01 | 1.01 | 1.02 | 1.37 | 1.38 | 1.36 | 1.33 |

The scalar kernels are the reference's loops (speed-up about 1). Their "d / q" (1.07–1.47) is the arithmetic's ratio.
The vector kernels' ratio is 1.1–1.6: the dipole term's extra operations (s, the three-component H and its rotation)
against the charge's.

## 4. The FMM

`tools/helmholtz/tasks/ch9-0c2a-tables.py fmm <out>`. W1 at kD 100 (N = 79,578), ε 10⁻⁶, `--sources dipoles --settings
defaults --evaluations 3`, the last evaluation's seconds and the P2P level calls' (each the slowest rank's). A is this
branch, B is `main`'s binary; three launches each, A B B A A B, one setting per launch.

| machine | moments | evaluation s, kernels | reference | reference / kernels | P2P s, kernels | reference | reference / kernels |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Kathleen 4 × 10 | complex | 0.097 | 0.337 | 3.47 | 0.027 | 0.271 | 10.16 |
| Kathleen 4 × 10 | real | 0.088 | 0.343 | 3.90 | 0.027 | 0.287 | 10.77 |
| locust 8 × 9 | complex | 0.046 | 0.085 | 1.85 | 0.025 | 0.068 | 2.67 |
| locust 8 × 9 | real | 0.041 | 0.084 | 2.05 | 0.022 | 0.068 | 3.13 |

The spread of each setting's three launches (max − min over the median) is at most 12 % (locust, real moments, kernels: 0.040–0.045 s), 2–7 % elsewhere; every ratio is far outside it. The P2P took 80–84 %
of the reference's evaluation on Kathleen; with the kernels it takes 28–31 % there. The near rules and the cost model
still price these P2P pairs as charges (CH9.0c2b).

## 5. Reproduction

```sh
# A tree of main at the merge base, with its own target directory:
git worktree add --detach ../fmm-main-54868f68 54868f68
(cd ../fmm-main-54868f68 && cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d)
cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d --example helmholtz_dipole_p2p
REFERENCE=../fmm-main-54868f68/target/release/examples/helmholtz_fmm3d SPLIT=1x4 MAX_W1_KD=100 \
    tools/helmholtz/tasks/ch9-0c2a-runs.sh <out> accuracy                              # the M6
tools/kathleen/submit.sh --time=06:00:00 -- run.sbatch '<both builds>' \
    'REFERENCE=… tools/helmholtz/tasks/ch9-0c2a-runs.sh <out> accuracy avx2'           # job 692455
tools/kathleen/submit.sh --time=03:00:00 -- run.sbatch '<both builds>' \
    'REFERENCE=… tools/helmholtz/tasks/ch9-0c2a-runs.sh <out> pairs fmm'               # job 692456
GATE=1 SPLIT=8x9 REFERENCE=… tools/helmholtz/tasks/ch9-0c2a-runs.sh <out> pairs fmm   # locust
tools/helmholtz/tasks/ch9-0c2a-tables.py ratios <out>…; tools/helmholtz/tasks/ch9-0c2a-tables.py fmm <out>…
```
