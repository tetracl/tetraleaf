# Helmholtz CH4.9d: L2P's lanes on AVX-512

Record `docs/helmholtz/tasks/CH4.9d.md`. **Kathleen** job 694009 (node-c11a-122, `singlenode`, Xeon Gold 6248, AVX-512 and
AVX2), 2026-12-19, 26 min. A = `main` 3efc2bb2 (the branch point; `laplace_leaf` copied into its tree, public API only), B = the
branch at 4ac3e6f7 (the fix; later commits change tools and documents only). Release builds, rustc 1.99.0, every BLAS thread
variable at 1, one setting per launch, three launches a side (`leaf`: A B B A A B on core 0 by `taskset`; `kinds`: A B R R B A
A B R per degree, R = B with `--p2p reference`). Raw outputs `~/projects/fmm-archive/kathleen/runs/ch4-9d/`. Reproduce:
`tools/helmholtz/tasks/ch4-9d-runs.sh <A> <B> <out> build tests leaf kinds`, tables `tools/helmholtz/tasks/ch4-9d-tables.py
<stage> <out>`. No timed run on the M6.

## Summary

- **The cause** is none of the three the roadmap suspected (the lane-major buffers, the recurrence's divisions, the
  contraction's broadcasts). In `l2p_body` the gradient's three contractions ran in a closure passed to
  `core::array::from_fn`; the bodies are `#[inline(always)]` functions without target features, so the closure inherited
  none, LLVM inlined it into `core`'s generic function, compiled without AVX2 or AVX-512, and there every intrinsic of the
  contraction (`_mm512_mul_pd`, `_add_pd`, `_set1_pd`, `_loadu_pd`, …) was an out-of-line call with its vectors through
  memory. The contractions with gradients are 3/4 of L2P's sums. NEON's intrinsics are aarch64's baseline and inline
  anywhere, hence locust's gain (0.82–0.87×) and none on Kathleen. Found in the x86_64 disassembly (§1) and measured (§2):
  on `main` the potential-only L2P, which shares the buffers, the divisions and the broadcasts, already ran at 0.23–0.25×
  the reference on AVX-512, while L2P with gradients ran at 0.91–0.98× (AVX2 1.55–1.65×).
- **The fix**: the three components as arrays of direct calls in `arch::leaf` (`scaled`, the gradient's contractions and
  read-modify-write, the dipoles' moments). The operations and their order are unchanged: L2P is the reference's bits
  (`tests/leaf.rs` on scalar, AVX2 and AVX-512 on Kathleen, scalar and NEON on the M6; `laplace_leaf`'s check, every ISA,
  every degree), P2M the 16 partials' bits.
- **Below the reference on AVX-512**: one thread, L2P with gradients 0.24–0.25× the reference (`main` 0.91–0.98×; 3.7–3.9×
  faster); AVX2 0.43–0.44× (`main` 1.55–1.65×). In the FMM (cube, N = 10⁷, 1 × 40) the L2P kind is 0.28–0.31× `main`'s and
  0.31–0.33× the reference's at p = 3–18, and Laplace's evaluation 0.80–0.94× `main`'s.
- **Constraint 1**: only the leaf entry points changed, every other entry point of tetraleaf-simd's ISA modules
  (`arch::{neon,avx2,avx512}`) identical to `main`'s instruction for instruction (aarch64 and x86_64, default settings and
  one codegen unit; the x86_64 side on the M6's `x86_64-apple-darwin` cross-build, not the Linux binary timed; §1);
  Laplace's evaluation faster at every degree with the P2P, P2M and M2L kinds unchanged (§3). NEON's gradient L2P entry
  points changed (the contractions inlined) and were not timed: D9 on NEON (the M6, locust) is unmeasured (decision 3 of
  the record). P2M's bits against `main` rest on its unchanged operations (`scaled` and the moments only rewritten) and the
  tests' every-ISA identity and contract; no A-against-B P2M bit comparison ran.
- **The check**: `tetraleaf-simd/tools/entry_points.py calls` lists every function that calls an intrinsic out of line and
  the entry points reaching it. After the fix it still lists AVX-512's `load3` (L2P with gradients) and the block set-ups of
  `p2p_many` and of the Helmholtz family's P2P on AVX2 and AVX-512: follow-up CHA.24.

## 1. The disassembly

x86_64 release test binaries of tetraleaf-simd (`cargo test -p tetraleaf-simd --release --no-run --target
x86_64-apple-darwin` on the M6, `objdump -d -C`). On `main`, `avx512::leaf_l2p_f64_gradient` calls
`core::array::try_from_fn::<…l2p_body<f64, Avx512, true>::{closure#0}…>` (SSE `movaps` only, 26 calls: `_mm512_set1_pd` ×6,
`_mm512_mul_pd` ×4, `_mm512_add_pd` ×3, `_mm512_loadu_pd` ×3, `_mm512_sub_pd`, `_mm512_div_pd`, the rest bounds checks);
the same for f32 and for AVX2. `tools/inner_loops.awk` showed the entry point's own loops free of calls (the calls sit in the
other function). A first fix that kept a closure and called it three times was outlined the same way (a closure in an
`#[inline(always)]` body inherits no feature), so the fix writes the three calls out.

`entry_points.py calls` over every test binary: `main` 34 functions, reaching the leaf L2P gradient entry points of both ISAs
and both precisions, `p2p_many` and the Helmholtz family's P2P; the branch 26, the leaf entry points reached only through
AVX-512's `load3` (`[[T; W]; 3]::map`, a layer method shared with the P2P: CHA.24).

`entry_points.py dump`/`diff`, `main` against the branch:

| target | settings | identical | differing |
| --- | --- | ---: | --- |
| aarch64 | default | 84 | NEON `leaf_l2p_f32_gradient`, `leaf_l2p_f64_gradient` (1018 → 1424, 1024 → 1446 instructions: the contractions inlined three times where `main` called one outlined closure, NEON intrinsics inline in both); `leaf_l2p_f64`, `leaf_p2m_f32`, `leaf_p2m_f64`, `leaf_p2m_dipoles_f64` (the same instruction counts) |
| x86_64 | default | 180 | AVX2 and AVX-512 `leaf_l2p_{f32,f64}_gradient` (1230–1408 → 1733–1846) |
| aarch64 | one codegen unit | 78 | NEON's eight leaf entry points (gradients as above, the rest ±1 instruction) |
| x86_64 | one codegen unit | 179 | the four gradient entry points and AVX2 `leaf_l2p_f64` (687 → 684) |

## 2. One thread: `laplace_leaf` (the cause)

`laplace_leaf --ps 3,8,12,18 --points 64`: one leaf of 64 uniform points in [−1, 1)³ at the unit frame, f64, one vector, one
thread on core 0; ns per point, each the median of 15 batches of at least 20 ms, then the median over three launches a side.
"ref" is `tetraleaf_ref::leaf::{l2p_many, p2m_many}`; "bits" is the example's check before timing (L2P bit for bit, P2M within
2 (n + 4) u Σ|terms|).

| p | kind | ISA | ref ns A | kernel ns A | A ÷ ref | ref ns B | kernel ns B | B ÷ ref | B ÷ A | bits |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 3 | L2P φ | avx2 | 54.8 | 21.3 | 0.389 | 54.8 | 24.2 | 0.442 | 1.136 | equal |
| 3 | L2P φ | avx512 | 54.8 | 13.4 | 0.245 | 54.8 | 13.9 | 0.254 | 1.037 | equal |
| 3 | L2P φ | scalar | 54.8 | 67.1 | 1.224 | 54.8 | 66.9 | 1.221 | 0.997 | equal |
| 3 | L2P φ, ∇φ | avx2 | 175.1 | 289.1 | 1.651 | 175.1 | 76.1 | 0.435 | 0.263 | equal |
| 3 | L2P φ, ∇φ | avx512 | 175.1 | 170.9 | 0.976 | 175.1 | 44.0 | 0.251 | 0.257 | equal |
| 3 | L2P φ, ∇φ | scalar | 175.1 | 233.0 | 1.331 | 175.1 | 239.6 | 1.368 | 1.028 | equal |
| 3 | P2M | avx2 | 70.1 | 24.5 | 0.350 | 70.1 | 26.0 | 0.371 | 1.061 | within contract |
| 3 | P2M | avx512 | 70.1 | 19.5 | 0.278 | 70.1 | 19.8 | 0.282 | 1.015 | within contract |
| 3 | P2M | scalar | 70.1 | 90.0 | 1.284 | 70.1 | 89.0 | 1.270 | 0.989 | within contract |
| 8 | L2P φ | avx2 | 245.9 | 97.1 | 0.395 | 245.6 | 107.3 | 0.437 | 1.105 | equal |
| 8 | L2P φ | avx512 | 245.9 | 57.5 | 0.234 | 245.6 | 57.7 | 0.235 | 1.003 | equal |
| 8 | L2P φ | scalar | 245.9 | 364.6 | 1.483 | 245.6 | 361.9 | 1.474 | 0.993 | equal |
| 8 | L2P φ, ∇φ | avx2 | 798.2 | 1269.3 | 1.590 | 798.0 | 343.3 | 0.430 | 0.270 | equal |
| 8 | L2P φ, ∇φ | avx512 | 798.2 | 735.1 | 0.921 | 798.0 | 189.2 | 0.237 | 0.257 | equal |
| 8 | L2P φ, ∇φ | scalar | 798.2 | 1179.2 | 1.477 | 798.0 | 1215.1 | 1.523 | 1.030 | equal |
| 8 | P2M | avx2 | 356.9 | 121.5 | 0.340 | 357.0 | 126.4 | 0.354 | 1.040 | within contract |
| 8 | P2M | avx512 | 356.9 | 87.7 | 0.246 | 357.0 | 89.6 | 0.251 | 1.022 | within contract |
| 8 | P2M | scalar | 356.9 | 461.5 | 1.293 | 357.0 | 458.8 | 1.285 | 0.994 | within contract |
| 12 | L2P φ | avx2 | 516.9 | 206.3 | 0.399 | 516.8 | 224.7 | 0.435 | 1.089 | equal |
| 12 | L2P φ | avx512 | 516.9 | 118.7 | 0.230 | 516.8 | 119.9 | 0.232 | 1.010 | equal |
| 12 | L2P φ | scalar | 516.9 | 788.0 | 1.524 | 516.8 | 783.6 | 1.516 | 0.994 | equal |
| 12 | L2P φ, ∇φ | avx2 | 1636.3 | 2665.2 | 1.629 | 1636.1 | 721.5 | 0.441 | 0.271 | equal |
| 12 | L2P φ, ∇φ | avx512 | 1636.3 | 1509.7 | 0.923 | 1636.1 | 399.1 | 0.244 | 0.264 | equal |
| 12 | L2P φ, ∇φ | scalar | 1636.3 | 2491.7 | 1.523 | 1636.1 | 2576.1 | 1.575 | 1.034 | equal |
| 12 | P2M | avx2 | 757.7 | 267.8 | 0.353 | 773.1 | 277.0 | 0.358 | 1.034 | within contract |
| 12 | P2M | avx512 | 757.7 | 187.5 | 0.247 | 773.1 | 190.8 | 0.247 | 1.018 | within contract |
| 12 | P2M | scalar | 757.7 | 978.8 | 1.292 | 773.1 | 981.0 | 1.269 | 1.002 | within contract |
| 18 | L2P φ | avx2 | 1130.1 | 443.5 | 0.392 | 1130.2 | 476.7 | 0.422 | 1.075 | equal |
| 18 | L2P φ | avx512 | 1130.1 | 264.8 | 0.234 | 1130.2 | 264.4 | 0.234 | 0.998 | equal |
| 18 | L2P φ | scalar | 1130.1 | 1778.5 | 1.574 | 1130.2 | 1724.6 | 1.526 | 0.970 | equal |
| 18 | L2P φ, ∇φ | avx2 | 3519.4 | 5440.8 | 1.546 | 3536.2 | 1530.1 | 0.433 | 0.281 | equal |
| 18 | L2P φ, ∇φ | avx512 | 3519.4 | 3206.2 | 0.911 | 3536.2 | 860.0 | 0.243 | 0.268 | equal |
| 18 | L2P φ, ∇φ | scalar | 3519.4 | 5378.6 | 1.528 | 3536.2 | 5566.1 | 1.574 | 1.035 | equal |
| 18 | P2M | avx2 | 2127.9 | 582.0 | 0.274 | 2128.2 | 603.4 | 0.284 | 1.037 | within contract |
| 18 | P2M | avx512 | 2127.9 | 420.0 | 0.197 | 2128.2 | 422.5 | 0.199 | 1.006 | within contract |
| 18 | P2M | scalar | 2127.9 | 2132.9 | 1.002 | 2128.2 | 2122.5 | 0.997 | 0.995 | within contract |

Reading (fixed in the plan before the runs): the cause is measured. On A, L2P with gradients is no faster than the reference
on AVX-512 (0.91–0.98×) and slower on AVX2 (1.55–1.65×) while the potential-only L2P is 0.23–0.25× and 0.39–0.40×; B's L2P with
gradients gains 3.6–3.9× (B ÷ A 0.257–0.281) and lands where the potential-only path is (0.24–0.25× on AVX-512).

The residual, against 8 lanes on AVX-512: L2P runs 3.9–4.3× the reference's speed with and without gradients, P2M 3.5–5.0×.
The kernel's own scalar path (`Isa::Scalar`, one lane through the same lane-major buffers, PARTIALS = 16 values per
coefficient) is 1.22–1.57× the reference: the layout's and the per-lane loop's cost at one lane, the part of the gap that
is not the lanes; the divisions and broadcasts are the same operations as the reference's (its bits), so they are not
separable from it without a change of bits. None is fixed here (the acceptance is met).

The rows whose entry points are identical on A and B (default settings: every potential-only and P2M entry point on x86_64)
read 1.00–1.04× on AVX-512 and 1.03–1.14× on AVX2: code placement in the example's binary (the reference and the scalar rows
move 0.97–1.04× the same way), not a change of the kernels; the FMM's P2M kind (§3) is 0.92–1.05× A.

## 3. The FMM: `scaling --kinds` (the acceptance, and D9 for these kernels)

The cube, N = 10⁷, f64, gradients, the library's defaults (`p2p=avx512`, leaf 64 at p ≤ 8, 128 at p ≥ 12), one rank × 40 threads, `--evals 3`; the
kinds' slowest-rank ms (`KindTiming::Synchronous`) and the evaluation wall time, medians of three launches. R runs B with
`--p2p reference`: L2P (and P2M, P2P and the batched M2L's kernel) by the scalar reference, so R's L2P is the reference's time.

| p | L2P A | L2P B | L2P R | P2M A | P2M B | P2M R | P2P A | P2P B | P2P R | M2L A | M2L B | M2L R | L2P B ÷ A | L2P B ÷ R | evaluation A ms | evaluation B ms | evaluation R ms | B ÷ A |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 65.669 | 20.089 | 60.602 | 12.422 | 11.490 | 27.814 | 294.684 | 294.769 | 1705.276 | 104.162 | 99.386 | 146.559 | 0.306 | 0.331 | 863.8 | 813.5 | 2332.9 | 0.942 |
| 8 | 281.292 | 82.117 | 269.403 | 41.659 | 42.119 | 150.709 | 297.918 | 295.477 | 1791.749 | 425.271 | 424.928 | 2956.811 | 0.292 | 0.305 | 1474.1 | 1270.6 | 5627.1 | 0.862 |
| 12 | 614.188 | 172.479 | 561.621 | 93.380 | 97.715 | 328.982 | 309.336 | 309.032 | 1777.474 | 789.625 | 776.905 | 5482.318 | 0.281 | 0.307 | 2322.7 | 1853.6 | 8675.8 | 0.798 |
| 18 | 1285.071 | 380.020 | 1216.981 | 203.145 | 204.567 | 841.349 | 313.268 | 314.272 | 1822.755 | 2397.748 | 2378.696 | 18921.486 | 0.296 | 0.312 | 4906.4 | 3970.2 | 23519.3 | 0.809 |

The acceptance: B's L2P kind is below R's at every degree (0.305–0.331×). A's L2P matches group F's (65.8–1279 ms there,
65.7–1285 ms here). Laplace's evaluation is 0.80–0.94× `main`'s, the P2P, P2M and M2L kinds within 0.92–1.05× of A's: D9's
reading for the changed kernels (no row slower). The D9 anchor set is not rerun: no other entry point changed (§1).

## 4. Correctness

- Kathleen (job 694009, the `tests` stage, B): `cargo test -p tetraleaf-simd --release -- --include-ignored --show-output`,
  256 passed, 0 failed; `tests/leaf.rs` ran scalar, AVX2 and AVX-512 ("not available here: neon").
- The M6 (scalar, NEON): `cargo test -p tetraleaf-simd` and the ignored tests in release, and the checks of the PR.
- `kinds` does not check errors (`scaling --kinds` prints "not checked"); the bits rest on `tests/leaf.rs` and
  `laplace_leaf`'s check on every ISA and degree above (a departure from the plan's reading, which named the kinds' errors).
