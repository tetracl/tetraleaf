# Helmholtz CHA.24: intrinsics out of line on x86

Record `docs/helmholtz/tasks/CHA.24.md`. A = `main` 397aedc0 (the branch point; `p2p_blocks` copied into its tree, public API
only), B = the branch. Release builds, rustc 1.99.0, every BLAS thread variable at 1, one setting per launch, `p2p_blocks` and
`laplace_leaf` on one thread pinned to core 0, three launches a side (A B B A A B); D9 five a side (A B B A A B B A A B).
- **Kathleen** job 694019 (node-c11a-008, `singlenode`, Xeon Gold 6248, AVX-512 and AVX2), 2026-12-19, B = 97a774c2 (the loop
  form on every ISA and kernel; its AVX-512 `p2p_many` and Laplace entry points are the final branch's instruction for
  instruction): `build tests blocks leaf d9`. Job 694020 (node-c11a-008, 9 min): B = 07c7ceef (the final code), `ISA=avx512 build tests
  blocks`.
- **locust** (GH200, Neoverse-V2, NEON; shared, its load logged per launch, no other user's process in `ps`; the script has no
  quiet gate), 2026-12-19: B = 97a774c2 (the loop form), then B = 4bf52767 (NEON's set-ups `main`'s),
  `ISA=neon build blocks d9` with D9 at `--rhs 4`.

Raw outputs `~/projects/fmm-archive/kathleen/runs/cha-24-k1/`, `…/cha-24-k2/`, `~/projects/fmm-archive/locust/runs/cha-24-loops/`,
`…/cha-24-final/`. Reproduce: `tools/helmholtz/tasks/cha-24-runs.sh <A> <B> <out> build tests blocks leaf d9` (`ISA`,
`D9_CASES`), tables `tools/helmholtz/tasks/cha-24-tables.py blocks|costs|sizes|d9 <out>` and
`tools/helmholtz/tasks/ch4-9d-tables.py leaf <out>`. No timed run on the M6.

## Summary

- **The list on `main`**: `entry_points.py calls` on the x86_64 release test binaries: 26 functions, `core`'s
  `try_from_fn`/`try_map` monomorphised for one closure over the layer, each called once per block of target vectors: the
  set-ups of `p2p_many` (Laplace's several vectors) and of the Helmholtz family's P2P with gradients (charges and dipoles,
  real and complex), on AVX2 and AVX-512, and AVX-512's `load3` in L2P with gradients. NEON has none.
- **Measured per call** (§1): the loop form of the set-ups removes the calls, and B − A is their cost per call where the
  source loop's code is unchanged. At 8 sources the out-of-line set-up costs `p2p_many` 0.28–1.34× of B's call and the
  Helmholtz gradients up to 0.38× (−0.030 to +0.383); at 64 sources `p2p_many` 0.10–0.27× on AVX-512. But the loop form changes LLVM's register
  allocation in the source loop: the Helmholtz family with gradients ran up to 16 % slower at 64 and 1,728 sources on both x86 ISAs (most rows slower,
  a few up to 1.5 % faster at 64)
  (AVX-512 f64 complex dipoles −0.159), AVX2's `p2p_many` 2.0–4.5 % at 1,728, and on NEON, where nothing was out of line,
  `p2p_many` with gradients 14–18 % at every size (its source loops 310 → 360 instructions; D9 failed at `--rhs 4`).
- **Removed where it costs** (the plan's reading: kept `main`'s form where B is slower than A's spread at 1,728 sources):
  `p2p_many` on AVX-512 (faster at every size, +0.015–0.041 at 1,728) and AVX-512's `load3` (L2P with gradients 0.91–1.00× `main`).
  Kept, each named with its cost (§2): `p2p_many` on AVX2, the Helmholtz family's P2P with gradients on AVX2 and AVX-512.
  `entry_points.py calls` lists 14 functions, all theirs.
- **Constraint 1**: NEON's and AVX2's entry points are `main`'s instruction for instruction (default settings and one codegen
  unit); AVX-512's Laplace `p2p_many_*` (the loop form) and `p2p_f64*`, `p2p_dipoles_f64*`, `leaf_l2p_*_gradient` (through
  `load3`) differ. D9 on Kathleen passes, the branch faster (`--rhs 4` f32 0.929×, f64 0.972×; `--rhs 1` f64 0.984×); locust
  passes on the final NEON code (0.997×, 0.999×; its code `main`'s). Bits: `p2p_blocks`' hashes equal on every row of every
  run (A and B, every ISA), `laplace_leaf`'s L2P bit check at every ISA and degree, tetraleaf-simd's 256 tests (`--include-ignored`)
  on Kathleen (scalar, AVX2, AVX-512).

## 1. The cost per call (Kathleen job 694019, the loop form on every kernel)

(A − B) ÷ B of the ns per call (medians of three launches), per ISA, precision, kind and outputs at 8, 64 and 1,728 sources and
64 targets; positive: the loop form faster, so the out-of-line set-up's cost where the source loop is unchanged; "*": |A − B|
beyond A's spread. Kinds: `laplace` (`evaluate`, unchanged on AVX2; the control), `many 4`/`many 8` (`evaluate_many`, 4 and 8
vectors), `helmholtz q`/`cq` (real and complex charges, k = 2), `helmholtz d`/`cd` (real and complex dipoles), `yukawa d`
(κ = 2). Every row's bits equal between A and B (`cha-24-tables.py blocks`: "equal" on all 288 rows, 0 "DIFFER"; locust
96 rows, both runs).

| ISA | precision | kind | outputs | 8 sources | 64 sources | 1728 sources |
| --- | --- | --- | --- | ---: | ---: | ---: |
| avx2 | f32 | helmholtz cd | φ | -0.025* | -0.005 | -0.007 |
| avx2 | f32 | helmholtz cd | φ, ∇φ | +0.080* | -0.032* | -0.042* |
| avx2 | f32 | helmholtz cq | φ | +0.010 | +0.019 | +0.027* |
| avx2 | f32 | helmholtz cq | φ, ∇φ | +0.156* | +0.008* | -0.007 |
| avx2 | f32 | helmholtz d | φ | -0.000 | -0.004 | -0.005* |
| avx2 | f32 | helmholtz d | φ, ∇φ | +0.080 | -0.051* | -0.054* |
| avx2 | f32 | helmholtz q | φ | +0.014 | -0.022* | +0.005 |
| avx2 | f32 | helmholtz q | φ, ∇φ | +0.163* | +0.006* | -0.001 |
| avx2 | f32 | laplace | φ | +0.013 | +0.002* | -0.000 |
| avx2 | f32 | laplace | φ, ∇φ | +0.033 | -0.016 | -0.001 |
| avx2 | f32 | many 4 | φ | +0.415* | +0.049* | +0.000 |
| avx2 | f32 | many 4 | φ, ∇φ | +0.437* | +0.027* | -0.020* |
| avx2 | f32 | many 8 | φ | +0.364* | +0.062* | +0.003 |
| avx2 | f32 | many 8 | φ, ∇φ | +0.439* | +0.029* | -0.020* |
| avx2 | f32 | yukawa d | φ | -0.004 | -0.009 | -0.004 |
| avx2 | f32 | yukawa d | φ, ∇φ | +0.008 | -0.001 | -0.001 |
| avx2 | f64 | helmholtz cd | φ | +0.005 | +0.005 | +0.007 |
| avx2 | f64 | helmholtz cd | φ, ∇φ | +0.083* | +0.004 | -0.004 |
| avx2 | f64 | helmholtz cq | φ | +0.006 | -0.002 | +0.000 |
| avx2 | f64 | helmholtz cq | φ, ∇φ | +0.131* | +0.005* | -0.012* |
| avx2 | f64 | helmholtz d | φ | -0.001 | -0.001 | -0.000 |
| avx2 | f64 | helmholtz d | φ, ∇φ | +0.092* | +0.005 | -0.007* |
| avx2 | f64 | helmholtz q | φ | +0.013* | +0.006 | +0.007 |
| avx2 | f64 | helmholtz q | φ, ∇φ | +0.075* | -0.014* | -0.030* |
| avx2 | f64 | laplace | φ | +0.003 | -0.000* | -0.006* |
| avx2 | f64 | laplace | φ, ∇φ | -0.001 | -0.008* | -0.002* |
| avx2 | f64 | many 4 | φ | +0.281* | +0.043* | -0.006 |
| avx2 | f64 | many 4 | φ, ∇φ | +0.357* | -0.010 | -0.045* |
| avx2 | f64 | many 8 | φ | +0.283* | +0.034* | -0.002 |
| avx2 | f64 | many 8 | φ, ∇φ | +0.369* | +0.005 | -0.039 |
| avx2 | f64 | yukawa d | φ | +0.047* | +0.039* | +0.036* |
| avx2 | f64 | yukawa d | φ, ∇φ | +0.002 | -0.000 | -0.029* |
| avx512 | f32 | helmholtz cd | φ | +0.000 | -0.004* | -0.000* |
| avx512 | f32 | helmholtz cd | φ, ∇φ | +0.200* | -0.072* | -0.109* |
| avx512 | f32 | helmholtz cq | φ | -0.000 | +0.002 | -0.000 |
| avx512 | f32 | helmholtz cq | φ, ∇φ | +0.383* | +0.015* | -0.026* |
| avx512 | f32 | helmholtz d | φ | +0.004 | +0.001 | -0.000 |
| avx512 | f32 | helmholtz d | φ, ∇φ | +0.276* | -0.013* | -0.041* |
| avx512 | f32 | helmholtz q | φ | -0.001 | -0.000 | -0.001 |
| avx512 | f32 | helmholtz q | φ, ∇φ | +0.369* | -0.011* | -0.071* |
| avx512 | f32 | laplace | φ | -0.025 | -0.007* | -0.007* |
| avx512 | f32 | laplace | φ, ∇φ | -0.001 | -0.003* | -0.003* |
| avx512 | f32 | many 4 | φ | +0.652* | +0.132* | +0.007* |
| avx512 | f32 | many 4 | φ, ∇φ | +1.333* | +0.262* | +0.041* |
| avx512 | f32 | many 8 | φ | +0.600* | +0.106* | +0.007* |
| avx512 | f32 | many 8 | φ, ∇φ | +1.344* | +0.269* | +0.019 |
| avx512 | f32 | yukawa d | φ | +0.009 | +0.000* | +0.002 |
| avx512 | f32 | yukawa d | φ, ∇φ | +0.002 | +0.008* | +0.001* |
| avx512 | f64 | helmholtz cd | φ | -0.005* | +0.004 | +0.003 |
| avx512 | f64 | helmholtz cd | φ, ∇φ | -0.030* | -0.142* | -0.159* |
| avx512 | f64 | helmholtz cq | φ | -0.006 | +0.000 | +0.015 |
| avx512 | f64 | helmholtz cq | φ, ∇φ | +0.117* | -0.057* | -0.081* |
| avx512 | f64 | helmholtz d | φ | -0.025* | -0.002* | +0.002 |
| avx512 | f64 | helmholtz d | φ, ∇φ | +0.123* | -0.034* | -0.049* |
| avx512 | f64 | helmholtz q | φ | -0.003 | +0.000 | -0.000 |
| avx512 | f64 | helmholtz q | φ, ∇φ | +0.172* | -0.018* | -0.047* |
| avx512 | f64 | laplace | φ | +0.000 | +0.001 | -0.005* |
| avx512 | f64 | laplace | φ, ∇φ | +0.002 | -0.003* | -0.002 |
| avx512 | f64 | many 4 | φ | +0.645* | +0.099* | +0.006* |
| avx512 | f64 | many 4 | φ, ∇φ | +0.769* | +0.138* | +0.015* |
| avx512 | f64 | many 8 | φ | +0.539* | +0.112* | +0.007 |
| avx512 | f64 | many 8 | φ, ∇φ | +0.774* | +0.149* | +0.014* |
| avx512 | f64 | yukawa d | φ | -0.003 | +0.003* | -0.000 |
| avx512 | f64 | yukawa d | φ, ∇φ | -0.006* | +0.009 | +0.008 |

NEON (locust, B = the loop form, 97a774c2): nothing is out of line on `main`, and the loop form cost `p2p_many` with gradients
at every size (its source loops grew; f64 4 vectors: 159, 181, 247, 310 → 202, 230, 297, 360 instructions):

| ISA | precision | kind | outputs | 8 sources | 64 sources | 1728 sources |
| --- | --- | --- | --- | ---: | ---: | ---: |
| neon | f32 | laplace | φ | -0.005* | -0.001* | +0.000 |
| neon | f32 | laplace | φ, ∇φ | +0.001* | +0.001* | -0.001* |
| neon | f32 | many 4 | φ | +0.003* | +0.002* | +0.000* |
| neon | f32 | many 4 | φ, ∇φ | -0.169* | -0.169* | -0.167* |
| neon | f32 | many 8 | φ | +0.014* | +0.001* | +0.000* |
| neon | f32 | many 8 | φ, ∇φ | -0.170* | -0.170* | -0.167* |
| neon | f64 | laplace | φ | +0.003 | +0.000 | -0.000 |
| neon | f64 | laplace | φ, ∇φ | +0.002 | -0.002* | -0.002* |
| neon | f64 | many 4 | φ | +0.011* | +0.001* | -0.000* |
| neon | f64 | many 4 | φ, ∇φ | -0.179* | -0.145* | -0.142* |
| neon | f64 | many 8 | φ | +0.002* | -0.000 | -0.000 |
| neon | f64 | many 8 | φ, ∇φ | -0.181* | -0.145* | -0.143* |

## 2. What stays out of line, with its cost

`entry_points.py calls` on the branch's x86_64 binaries: 14 functions, reached by these entry points only. The cost is the
out-of-line set-up's at 8 sources (§1, the loop form's gain there) against what the loop form cost the source loop at 64 and
1,728 sources, the FMM's sizes:

| entry points | set-up out of line at 8 sources | the loop form at 64 / 1,728 sources | kept |
| --- | --- | --- | --- |
| AVX2 `p2p_many_*` (4 entry points) | 0.28–0.44× of a call | −0.010 to +0.062 / −0.045 to +0.003 (gradients −0.020 to −0.045, three of four beyond A's spread) | `main`'s closures |
| AVX2 `p2p_helmholtz_*`, `p2p_helmholtz_dipoles_*` with gradients (16) | 0.075–0.163× | −0.051 to +0.008 / −0.054 to −0.001 | `main`'s closures |
| AVX-512 the same (16) | −0.030 to +0.383× | −0.142 to +0.015 / −0.159 to −0.026 | `main`'s closures |

The out-of-line function is `try_from_fn` for the gradients' `[[V; 3]; OP]` (Helmholtz, KB = 1) and `p2p_many`'s potentials'
rows and gradients; each is called once per block of target vectors, so its cost per call is a fixed 0.1–0.5 µs (Helmholtz) and
0.3–1.8 µs (AVX2 `p2p_many`), against 4–7 µs (Helmholtz f32/f64 at 64 sources) to 0.1–1.2 ms per call at 1,728. A form that
removes the call without moving the source loop's registers was not found (two tried: the gradients alone in loops, and an
opaque barrier after the set-up; the record's "Members").

## 3. The final AVX-512 code (Kathleen job 694020)

(A − B) ÷ B as in §1, AVX-512 only, B = 07c7ceef (the final code); every row's bits equal between A and B; 256 tetraleaf-simd
tests pass; `cha-24-tables.py blocks` prints "equal" on all 96 rows. `p2p_many` (the loop set-up, `block_many_avx512`): +0.55 to +1.34 at 8 sources, +0.09 to +0.27 at 64, +0.006 to
+0.042 at 1,728. The Helmholtz family's f64 entry points differ from `main`'s through `load3` alone (their set-ups `main`'s):
−0.041 to −0.005 at 8 sources, −0.034 to +0.006 at 64, −0.018 to +0.002 at 1,728. That is within this run's noise: AVX-512's
f32 Helmholtz entry points and every `laplace` row's f32 entry points are `main`'s instruction for instruction and read
−0.071 to +0.012 at 8 sources and −0.016 to +0.001 at 64 (code placement, the binaries' other functions having moved).

| ISA | precision | kind | outputs | 8 sources | 64 sources | 1728 sources |
| --- | --- | --- | --- | ---: | ---: | ---: |
| avx512 | f32 | helmholtz cd | φ | +0.003 | +0.000 | +0.000 |
| avx512 | f32 | helmholtz cd | φ, ∇φ | -0.059* | -0.009* | -0.001* |
| avx512 | f32 | helmholtz cq | φ | -0.001 | +0.000 | -0.000 |
| avx512 | f32 | helmholtz cq | φ, ∇φ | -0.068* | -0.012* | -0.001 |
| avx512 | f32 | helmholtz d | φ | +0.001 | -0.003* | -0.000 |
| avx512 | f32 | helmholtz d | φ, ∇φ | -0.062* | -0.012* | -0.001* |
| avx512 | f32 | helmholtz q | φ | -0.001 | -0.004 | -0.002* |
| avx512 | f32 | helmholtz q | φ, ∇φ | -0.071* | -0.016* | +0.002* |
| avx512 | f32 | laplace | φ | +0.012 | +0.001 | -0.001 |
| avx512 | f32 | laplace | φ, ∇φ | -0.025* | -0.005* | -0.000* |
| avx512 | f32 | many 4 | φ | +0.633* | +0.126* | +0.026* |
| avx512 | f32 | many 4 | φ, ∇φ | +1.266* | +0.267* | +0.042* |
| avx512 | f32 | many 8 | φ | +0.622* | +0.113* | +0.033* |
| avx512 | f32 | many 8 | φ, ∇φ | +1.337* | +0.261* | +0.042* |
| avx512 | f32 | yukawa d | φ | -0.001 | +0.001 | +0.000 |
| avx512 | f32 | yukawa d | φ, ∇φ | +0.008* | +0.011* | -0.010* |
| avx512 | f64 | helmholtz cd | φ | -0.024* | -0.028 | +0.002 |
| avx512 | f64 | helmholtz cd | φ, ∇φ | -0.018* | -0.003* | -0.000* |
| avx512 | f64 | helmholtz cq | φ | -0.016 | -0.018 | -0.009 |
| avx512 | f64 | helmholtz cq | φ, ∇φ | -0.019* | -0.003* | -0.000 |
| avx512 | f64 | helmholtz d | φ | -0.041* | -0.034* | -0.015 |
| avx512 | f64 | helmholtz d | φ, ∇φ | -0.020* | -0.004 | -0.000 |
| avx512 | f64 | helmholtz q | φ | -0.005 | -0.017 | -0.018 |
| avx512 | f64 | helmholtz q | φ, ∇φ | -0.027* | +0.006* | -0.000 |
| avx512 | f64 | laplace | φ | -0.016* | +0.000* | +0.001* |
| avx512 | f64 | laplace | φ, ∇φ | +0.000 | -0.004* | -0.000 |
| avx512 | f64 | many 4 | φ | +0.682* | +0.108* | +0.019* |
| avx512 | f64 | many 4 | φ, ∇φ | +0.774* | +0.142* | +0.016* |
| avx512 | f64 | many 8 | φ | +0.548* | +0.089* | +0.012* |
| avx512 | f64 | many 8 | φ, ∇φ | +0.802* | +0.143* | +0.006 |
| avx512 | f64 | yukawa d | φ | -0.000 | +0.001* | +0.000 |
| avx512 | f64 | yukawa d | φ, ∇φ | -0.017 | -0.021 | -0.021 |

## 4. L2P with gradients (AVX-512's `load3`; Kathleen job 694019)

`laplace_leaf --ps 3,8,12,18`, 64 points, one thread: the kernel's ns per point, medians of three launches; "bits" the check
against `tetraleaf_ref::leaf::l2p_many` before timing (P2M within its contract). AVX-512 L2P with gradients 0.907×, 0.952×, 0.975×
and 1.002× `main`'s at p = 3, 8, 12, 18; every other row within 0.96–1.04×.

| p | kind | ISA | ref ns A | kernel ns A | A ÷ ref | ref ns B | kernel ns B | B ÷ ref | B ÷ A | bits |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 3 | L2P φ | avx512 | 54.8 | 13.7 | 0.250 | 54.2 | 13.6 | 0.251 | 0.993 | equal |
| 3 | L2P φ, ∇φ | avx512 | 175.5 | 44.2 | 0.252 | 175.1 | 40.1 | 0.229 | 0.907 | equal |
| 3 | P2M | avx512 | 69.9 | 19.7 | 0.282 | 68.9 | 19.6 | 0.284 | 0.995 | within contract |
| 8 | L2P φ | avx512 | 245.4 | 58.5 | 0.238 | 255.1 | 58.4 | 0.229 | 0.998 | equal |
| 8 | L2P φ, ∇φ | avx512 | 798.4 | 191.5 | 0.240 | 782.5 | 182.4 | 0.233 | 0.952 | equal |
| 8 | P2M | avx512 | 357.1 | 90.0 | 0.252 | 357.0 | 88.1 | 0.247 | 0.979 | within contract |
| 12 | L2P φ | avx512 | 516.4 | 119.3 | 0.231 | 536.2 | 118.8 | 0.222 | 0.996 | equal |
| 12 | L2P φ, ∇φ | avx512 | 1636.1 | 395.1 | 0.241 | 1603.4 | 385.3 | 0.240 | 0.975 | equal |
| 12 | P2M | avx512 | 758.6 | 190.4 | 0.251 | 758.0 | 187.0 | 0.247 | 0.982 | within contract |
| 18 | L2P φ | avx512 | 1139.3 | 258.8 | 0.227 | 1159.5 | 259.9 | 0.224 | 1.004 | equal |
| 18 | L2P φ, ∇φ | avx512 | 3501.2 | 850.6 | 0.243 | 3423.9 | 852.1 | 0.249 | 1.002 | equal |
| 18 | P2M | avx512 | 2111.8 | 415.9 | 0.197 | 2122.5 | 414.0 | 0.195 | 0.995 | within contract |

## 5. D9 (constraint 1)

`scaling --dist cube --n 1000000 --p 6 --kinds --evals 3`, one rank × every core, the evaluation wall time (ms, the median of
five launches a side) and the P2P kind's (slowest rank, synchronous kind timing); one-sided: B − A within A's spread passes.

Kathleen (1 × 40, job 694019; B's AVX-512 Laplace entry points the final code's):

| precision | rhs | A ms | A spread | B ms | B − A | B ÷ A | D9 | P2P A ms | P2P B ms | launches |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| f32 | 4 | 196.08 | 2.00 | 182.13 | -13.94 | 0.929 | pass | 39.04 | 29.85 | 5/5 |
| f64 | 1 | 107.04 | 4.80 | 105.30 | -1.74 | 0.984 | pass | 25.13 | 25.07 | 5/5 |
| f64 | 4 | 302.81 | 8.16 | 294.46 | -8.35 | 0.972 | pass | 64.11 | 51.96 | 5/5 |

locust (1 × 72), the loop form (B = 97a774c2), then the final code (B = 4bf52767; NEON's entry points `main`'s but
`p2p_many_f32`/`_f64` without gradients, one block-control instruction, then 07c7ceef: every NEON entry point `main`'s):

The loop form (B = 97a774c2):

| precision | rhs | A ms | A spread | B ms | B − A | B ÷ A | D9 | P2P A ms | P2P B ms | launches |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| f32 | 4 | 93.27 | 1.87 | 97.66 | 4.39 | 1.047 | FAIL | 26.38 | 31.35 | 5/5 |
| f64 | 4 | 182.64 | 0.89 | 193.53 | 10.88 | 1.060 | FAIL | 62.44 | 72.96 | 5/5 |

The final NEON code (B = 4bf52767):

| precision | rhs | A ms | A spread | B ms | B − A | B ÷ A | D9 | P2P A ms | P2P B ms | launches |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| f32 | 4 | 92.79 | 1.18 | 92.50 | -0.30 | 0.997 | pass | 26.39 | 26.37 | 5/5 |
| f64 | 4 | 182.50 | 1.47 | 182.24 | -0.26 | 0.999 | pass | 62.44 | 62.59 | 5/5 |

## 6. The disassembly

`entry_points.py dump`/`diff`, `main` (397aedc0) against the branch (07c7ceef), the release test binaries of tetraleaf-simd, the M6
(aarch64) and `--target x86_64-apple-darwin`:

Default settings (`main` 397aedc0 against the final 07c7ceef):
- aarch64 (NEON, scalar): 90 functions identical, none differing.
- x86_64: 154 identical, 30 differing, all AVX-512: `p2p_many_f32`, `_f64` and their `_gradient` (the loop set-up; 2142 → 1970,
  2217 → 2444, 1905 → 1781, 2016 → 2002 instructions), and through `load3` alone `leaf_l2p_f32_gradient`, `_f64_gradient`,
  `p2p_f64`, `p2p_f64_gradient`, `p2p_dipoles_f64`, `_gradient`, `p2p_yukawa_f64`, `_gradient`, `p2p_yukawa_dipoles_f64_*` and the
  16 f64 `p2p_helmholtz_*` (the same instruction counts but two). Every AVX2 entry point and every AVX-512 f32 entry point but
  `p2p_many_f32*` and `leaf_l2p_f32_gradient` is `main`'s.
- `entry_points.py calls`: 26 functions on `main`, 14 on the branch (AVX2 `p2p_many_*`; the Helmholtz family's charges and dipoles
  with gradients, and their potential-only `p2p_helmholtz_f32`, `_f64`, `p2p_helmholtz_dipoles_f32`, `_f64` dispatch entries, on
  AVX2 and AVX-512).

The measured binaries against the final code: Kathleen job 694019's B (97a774c2; its tetraleaf-simd that of fa605878) and
07c7ceef have identical AVX-512 `p2p_many_*`, `p2p_f64*`, `p2p_dipoles_f64*` and `leaf_l2p_*_gradient` (`diff` of the two dumps),
so its D9 rows and its AVX-512 `p2p_many` and L2P rows measure the final code. locust's final run (4bf52767) differs from
07c7ceef in NEON's `p2p_many_f32` and `p2p_many_f64` without gradients only (one block-control instruction; the D9 runs take
gradients), and 07c7ceef's NEON code is `main`'s.

One codegen unit (`CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1`, both sides): aarch64 86 functions identical; x86_64 174 identical, 10
differing, all AVX-512 (`p2p_many_*`, and through `load3` `leaf_l2p_*_gradient`, `p2p_f32`, `p2p_f64`, `p2p_dipoles_f32`, `_f64`).
There `entry_points.py calls` lists 39 functions on `main` (LLVM outlines more, Laplace's own `p2p_*` set-ups on AVX2 and AVX-512
among them) and 25 on the branch: AVX-512's `p2p_many` and L2P entries gone, every other one `main`'s. The release builds take the
default settings.
