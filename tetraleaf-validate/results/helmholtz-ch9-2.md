# Helmholtz CH9.2: several charge vectors per call

Task plan and record: `docs/helmholtz/tasks/CH9.2.md` (split into CH9.2a, the RCR translations by columns, §1, and
CH9.2b, the P2P of several vectors and the reruns, §2–§5). Raw outputs: `~/projects/fmm-archive/kathleen/runs/ch9-2/`
(`levels`, `groups`, `v8-k`, `one-k`) and `~/projects/fmm-archive/locust/runs/ch9-2/` (`groups`, `v8-l`, `one-l`). The evidence it answers: CH9.1d1's trace of `v8-w3-100` at 10⁻³
(`helmholtz-ch9-1d.md` §2): with 8 vectors our evaluation cost 7.7× one vector's, FMM3D's vectorised call 2.5×.

## 1. CH9.2a: the RCR translations by columns

Branch `tbetcke/h-ch9-2a`. Kathleen job 694093 (node-c11a-001, one node, the slow nodes excluded):
`tools/helmholtz/tasks/ch9-2-runs.sh <out> levels`, `main` (010c5151) and the branch built in the same job, three rounds,
the binaries' order reversed in the second, one setting per launch, 4 ranks × 10 threads (AVX-512), `helmholtz_fmm3d
compare --settings defaults` (every setting the library's) on `v8-w3-100`'s case (W3 at kD = 100, N = 4,031,442, complex
charges, T3) at ε = 10⁻³ with 8 vectors and with one, two evaluations, the second read. Raw outputs:
`~/projects/fmm-archive/kathleen/runs/ch9-2/levels`.

**What changed.** For a call of m > 1 vectors, `HelmholtzTables`' `translate` (under M2L, the pair contributions of RCR by
pairs, M2M and L2L) runs each of its three steps once per pair over the m · planes columns, the columns innermost
(`HelmholtzTables::scratch_for`, groups of up to `COLUMN_VECTORS` = 8 vectors): each rotation, y-block entry and coaxial
entry is read once and applied to every column, and the columns are independent chains. Each value takes exactly the
operations of the one-vector form in the same order, so every vector's output is the one-vector call's bit for bit.

**Bits.** Every launch of a binary and vector count gave the same checksum, and `main`'s and the branch's are equal (the
table's last column); the errors at the samples are equal (φ 1.01·10⁻⁴, ∇φ 1.08·10⁻⁴
relative, against FMM3D's 10⁻¹² oracle).

**Times** (seconds, the medians of three launches; each level call the slowest rank's, `compare`'s "Levels"; `python3
tools/helmholtz/tasks/ch9-2-tables.py levels <out>`):

| binary | vectors | evaluation | RCR level 4 | RCR level 5 | M2M + L2L | P2P | launches | checksum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| main | 8 | 21.94 | 1.776 | 7.309 | 0.256 | 11.310 | 21.91, 22.16, 21.94 | b04c87912e0bae19 |
| branch | 8 | 16.98 | 0.770 | 3.374 | 0.091 | 11.339 | 16.92, 17.00, 16.98 | b04c87912e0bae19 |
| main | 1 | 2.82 | 0.251 | 0.922 | 0.033 | 1.391 | 2.82, 2.91, 2.81 | b976981a3798ee76 |
| branch | 1 | 2.62 | 0.177 | 0.787 | 0.024 | 1.392 | 2.61, 2.62, 2.67 | b976981a3798ee76 |

Level 4 runs at p = 11, level 5 at p = 8; levels 2 and 3 run the diagonal form (unchanged, 0.04 and 0.12 s).

- With 8 vectors the RCR levels take 2.31× (level 4) and 2.17× (level 5) less time, M2M and L2L 2.8× less; the evaluation
  1.29× less (21.94 → 16.98 s). Per vector RCR's level 5 now costs 0.42 s against one vector's 0.79 s on the branch (0.92 s
  on `main`): the columns' sharing is 1.9× per vector at p = 8.
- The one-vector rows run the unchanged per-vector form (one vector takes no column buffers), and their bits are `main`'s;
  their RCR levels ran 0.07–0.14 s (15–30 %) faster on the branch all the same. Not diagnosed: the one-vector form's source
  is `main`'s, so the likely cause is how LLVM placed or inlined it beside the new code (the record's code-placement shifts
  are ±5–13 %); it changes no bit.
- P2P is unchanged (11.3 s with 8 vectors, 8.1× one vector's): CH9.2b (§2).
- Our evaluation with 8 vectors costs 6.5× one vector's (16.98 ÷ 2.62), from 7.8× (21.94 ÷ 2.82); FMM3D's call 2.5×.

## 2. CH9.2b: the P2P of several vectors

Branch `tbetcke/h-ch9-2b`. **What changed.** The Helmholtz and Yukawa pair kernels of `tetraleaf-simd` are split
(`SharedPair`) into the values of a pair that do not depend on the charge (Helmholtz: ρ, r, θ, sin θ, cos θ, E where damped,
with gradients f and ρ²; Yukawa: ρ, r, e, with gradients f and ρ²) and the per-charge steps, their `pair` the two in turn
(every existing entry point `main`'s instruction for instruction, below). The body `p2p_shared_many` forms the shared
values once per source and target vector for a group of vectors and runs each vector's steps from them:
`P2pKernel::evaluate_helmholtz_many` and `evaluate_yukawa_many` (design §4.14), in the leaf chunks' layout. The operator's
P2P calls them with every vector (Yukawa: every real column) in one call and no copies. Each vector's output is the
one-vector kernel's bit for bit on every ISA, every K and group size.

**Group sizes** (`tools/helmholtz/tasks/ch9-2-runs.sh groups`, `ch9-2-tables.py groups`): `p2p_blocks` on one core
(Kathleen job 694098, node-c11a-057, AVX2 and AVX-512; locust, NEON; 64 targets, one launch per setting, each its own
build), ns per pair (per call over targets × sources × vectors) at 1,728 sources, 8 vectors under groups (vg, vg with
gradients) against the one-vector kernel; the bold the fastest; "bits" the 8 vectors' outputs over the settings:

| ISA | precision | kernel | outputs | sources | one vector | 8 vectors, groups 4,2 | 8 vectors, groups 8,4 | 8 vectors, groups 8,8 | one ÷ best | bits |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| avx2 | f32 | helmholtz cq | φ | 1728 | 1.717 | 0.624 | 0.494 | **0.492** | 3.49 | same |
| avx2 | f32 | yukawa | φ | 1728 | 1.145 | 0.372 | 0.273 | **0.242** | 4.73 | same |
| avx2 | f32 | helmholtz cq | φ, ∇φ | 1728 | 2.361 | 1.742 | 1.183 | **0.794** | 2.97 | same |
| avx2 | f32 | yukawa | φ, ∇φ | 1728 | 1.699 | 0.978 | 0.701 | **0.563** | 3.02 | same |
| avx2 | f64 | helmholtz cq | φ | 1728 | 5.450 | 1.791 | **1.327** | 1.345 | 4.11 | same |
| avx2 | f64 | yukawa | φ | 1728 | 4.085 | 1.251 | 0.796 | **0.763** | 5.35 | same |
| avx2 | f64 | helmholtz cq | φ, ∇φ | 1728 | 6.526 | 4.968 | 3.167 | **1.941** | 3.36 | same |
| avx2 | f64 | yukawa | φ, ∇φ | 1728 | 5.341 | 3.216 | 1.975 | **1.525** | 3.50 | same |
| avx512 | f32 | helmholtz cq | φ | 1728 | 0.727 | 0.287 | **0.236** | 0.237 | 3.08 | same |
| avx512 | f32 | yukawa | φ | 1728 | 0.531 | 0.152 | **0.102** | **0.102** | 5.21 | same |
| avx512 | f32 | helmholtz cq | φ, ∇φ | 1728 | 1.009 | 0.710 | 0.537 | **0.485** | 2.08 | same |
| avx512 | f32 | yukawa | φ, ∇φ | 1728 | 0.655 | 0.425 | 0.302 | **0.277** | 2.36 | same |
| avx512 | f64 | helmholtz cq | φ | 1728 | 2.234 | 0.731 | **0.592** | **0.592** | 3.77 | same |
| avx512 | f64 | yukawa | φ | 1728 | 1.485 | 0.456 | **0.284** | 0.287 | 5.23 | same |
| avx512 | f64 | helmholtz cq | φ, ∇φ | 1728 | 2.733 | 1.760 | 1.333 | **1.099** | 2.49 | same |
| avx512 | f64 | yukawa | φ, ∇φ | 1728 | 1.990 | 1.167 | 0.774 | **0.682** | 2.92 | same |
| neon | f32 | helmholtz cq | φ | 1728 | 2.949 | 1.053 | **0.924** | **0.924** | 3.19 | same |
| neon | f32 | yukawa | φ | 1728 | 1.764 | 0.589 | **0.428** | **0.428** | 4.12 | same |
| neon | f32 | helmholtz cq | φ, ∇φ | 1728 | 4.193 | 3.805 | 2.197 | **1.663** | 2.52 | same |
| neon | f32 | yukawa | φ, ∇φ | 1728 | 2.613 | 1.805 | 1.902 | **1.109** | 2.36 | same |
| neon | f64 | helmholtz cq | φ | 1728 | 8.935 | 3.084 | **2.399** | 2.400 | 3.72 | same |
| neon | f64 | yukawa | φ | 1728 | 5.678 | 1.743 | **1.251** | **1.251** | 4.54 | same |
| neon | f64 | helmholtz cq | φ, ∇φ | 1728 | 10.848 | 8.765 | 5.630 | **3.823** | 2.84 | same |
| neon | f64 | yukawa | φ, ∇φ | 1728 | 7.638 | 4.971 | 3.908 | **2.841** | 2.69 | same |

Groups of 8 vectors were fastest, or tied where only the gradients' setting differed (8,4 and 8,8 without gradients, the same
code), at 64 sources too (raw outputs). With gradients a group of 8 spills its accumulators (8 sets of 8 registers), and
still runs 1.46–2.56× faster per pair than groups of 2 (at 1,728 sources), because the sine, cosine and exponential are formed once for 8 vectors
instead of 4 times: these differences are far above code placement's ±5–13 %, so one launch per setting reads them. Shipped:
`HELMHOLTZ_VG`, `HELMHOLTZ_VG_GRADIENT`, `YUKAWA_VG`, `YUKAWA_VG_GRADIENT` = 8 on every vector ISA (decision taken on the
measurement). Per pair the 8-vector kernel runs 2.08–5.35× faster than the one-vector kernel at 1,728 sources (with
gradients 2.08–3.50×).

**Bits and code.**
- `tests/p2p/helmholtz_many.rs` (every ISA through the public API: real and complex charges, real and damped k, f32 and f64,
  φ and ∇φ, m 1–9 over every tail; Yukawa's columns; the panics) and `src/arch/tests.rs`'
  `p2p_shared_many_is_the_single_skeleton_vector_by_vector` (K 1, 2, 4 and groups 1, 2, 4, 8 against the one-vector
  skeleton, every charge kind and damping, Yukawa) pass on the M6 (scalar, NEON) and on Kathleen (job 694096, scalar, AVX2,
  AVX-512; every `tetraleaf-simd` test, the ignored ones in release, passed).
- `tetraleaf-simd/tools/entry_points.py` against `main` (010c5151), release test binaries: every existing entry point
  identical instruction for instruction on aarch64 (90 functions) and x86_64 (184, cross-built), at the default settings and
  with one codegen unit; the 22 new entry points per ISA alone differ (only on the branch). `entry_points.py calls` lists
  the same functions as `main`'s: no new out-of-line intrinsic.
- No innermost loop holding the inverse square root contains a call (x86_64 by `inner_loops.awk`, NEON by the review's
  inspection); the block set-ups call `memcpy` (the padded tail) and, on AVX2, `bzero` (the gradient accumulators zeroed
  before their load), once per block of targets.

## 3. The `v8-*` rows rerun (CH9.2's *Done when*)

`tools/helmholtz/tasks/ch9-2-runs.sh <out> v8` (`ch9-1-runs.sh problems ours` on `v8-w1-100`, `v8-w1-500`,
`v8-w3-100` at T3, launches a and b, CH9.1d1's FMM3D times copied beside them), at the branch (1726a2ba; CH9.2a merged in):
Kathleen job 694099 (node-c11a-001, 4 × 10 and 1 × 40, AVX-512; 36 launches, every one exit 0) and locust (4 × 18, NEON,
`GATE=1`; 18 launches, every one exit 0). FMM3D is CH9.1d1's (unchanged). `ch9-1c-tables.py compare` (CH9.1c's reading:
build + one evaluation at the best split, the faster of a and b; the matches on Kathleen's grid) and `versus`.

**Kathleen**, ours beside FMM3D (`compare`, columns cut):

| row | ε | split | evaluate s | ours s | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D (closest) | ours ÷ FMM3D (within 5 %) | flag |
| --- | --- | --- | ---: | ---: | --- | ---: | ---: | --- |
| v8-w1-100 | 1e-3 | 4x10 | 0.243 | 0.350 | fastker, 3e-3 (22.2), 1.133, 0.007233 | 0.31 | 0.34 |  |
| v8-w1-100 | 1e-6 | 4x10 | 0.369 | 0.516 | fastker, 3e-4 (3.9), 1.035, 0.006119 | 0.50 | 0.50 |  |
| v8-w1-100 | 1e-8 | 1x40 | 0.863 | 1.018 | fastker, 3e-7 (1.2), 1.580, 0.005654 | 0.64 | 0.64 |  |
| v8-w1-500 | 1e-3 | 4x10 | 7.998 | 9.523 | fastker, 3e-4 (2056.7), 154.641, 0.236 | 0.06 | 0.06 |  |
| v8-w1-500 | 1e-6 | 4x10 | 12.107 | 14.384 | fastker, 3e-4 (1.6), 154.641, 0.236 | 0.09 | 0.09 |  |
| v8-w1-500 | 1e-8 | 4x10 | 18.155 | 20.803 | fastker, 3e-8 (10.2), 232.942, 0.226 | 0.09 | 0.09 |  |
| v8-w3-100 | 1e-3 | 4x10 | 10.171 | 10.983 | fastker, 3e-3 (20.3), 17.910, 1.023 | 0.61 | 0.61 |  |
| v8-w3-100 | 1e-6 | 4x10 | 16.734 | 17.640 | fastker, 1e-4 (5.0), 40.896, 0.894 | 0.43 | 0.44 |  |
| v8-w3-100 | 1e-8 | 1x40 | 41.223 | 43.600 | fastker, 3e-7 (1.8), 55.588, 0.878 | 0.78 | 0.78 |  |
- node, ours (avx512): 9 runs; closest gmean 0.28 over 9 (0.06–0.78); within gmean 0.29 over 9 (0.06–0.78); flagged 0

**locust**:

| row | ε | split | evaluate s | ours s | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D (closest) | ours ÷ FMM3D (within 5 %) | flag |
| --- | --- | --- | ---: | ---: | --- | ---: | ---: | --- |
| v8-w1-100 | 1e-3 | 4x18 | 0.114 | 0.183 | fastker, 3e-3 (22.1), 0.889, 0.005135 | 0.21 | 0.16 |  |
| v8-w1-100 | 1e-6 | 4x18 | 0.173 | 0.265 | fastker, 3e-4 (3.5), 1.170, 0.005199 | 0.23 | 0.23 |  |
| v8-w1-100 | 1e-8 | 4x18 | 0.445 | 0.550 | fastker, 3e-7 (1.2), 1.497, 0.005054 | 0.37 | 0.37 |  |
| v8-w1-500 | 1e-3 | 4x18 | 4.391 | 5.397 | fastker, 3e-4 (2283.7), 82.313, 0.103 | 0.07 | 0.07 |  |
| v8-w1-500 | 1e-6 | 4x18 | 8.193 | 9.627 | fastker, 3e-4 (2.8), 82.313, 0.103 | 0.12 | 0.12 |  |
| v8-w1-500 | 1e-8 | 4x18 | 10.793 | 11.744 | fastker, 3e-8 (10.2), 117.173, 0.108 | 0.10 | 0.11 |  |
| v8-w3-100 | 1e-3 | 4x18 | 7.374 | 7.969 | fastker, 3e-3 (20.3), 18.491, 0.582 | 0.43 | 0.43 |  |
| v8-w3-100 | 1e-6 | 4x18 | 11.190 | 11.795 | fastker, 1e-4 (5.0), 69.262, 0.513 | 0.17 | 0.17 |  |
| v8-w3-100 | 1e-8 | 4x18 | 14.316 | 14.866 | fastker, 3e-7 (1.8), 76.564, 0.515 | 0.19 | 0.19 |  |
- node, ours (neon): 9 runs; closest gmean 0.18 over 9 (0.07–0.43); within gmean 0.18 over 9 (0.07–0.43); flagged 0

Ours ÷ FMM3D over the 9 runs: Kathleen 0.28 (CH9.1d1: 0.41), locust 0.18 (CH9.1d1: 0.28), none flagged; `v8-w3-100` at
10⁻³, CH9.1d1's one flagged case, 0.61 (1.34) on Kathleen and 0.43 (1.02) on locust.

**Against CH9.1d1's campaign** (`versus`; every checksum the same):

Kathleen:

| row | code | kind | ε | old split | old s | new split | new s | new ÷ old | old evaluate s | new evaluate s | new ÷ old evaluate | checksums |
| --- | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| v8-w1-100 | ours (avx512) | node | 1e-3 | 4x10 | 0.466 | 4x10 | 0.350 | 0.75 | 0.354 | 0.243 | 0.69 | same |
| v8-w1-100 | ours (avx512) | node | 1e-6 | 4x10 | 0.657 | 4x10 | 0.516 | 0.79 | 0.508 | 0.369 | 0.73 | same |
| v8-w1-100 | ours (avx512) | node | 1e-8 | 4x10 | 1.429 | 1x40 | 1.018 | 0.71 | 1.239 | 0.863 | 0.70 | same |
| v8-w1-500 | ours (avx512) | node | 1e-3 | 4x10 | 14.176 | 4x10 | 9.523 | 0.67 | 12.372 | 7.998 | 0.65 | same |
| v8-w1-500 | ours (avx512) | node | 1e-6 | 4x10 | 20.040 | 4x10 | 14.384 | 0.72 | 17.460 | 12.107 | 0.69 | same |
| v8-w1-500 | ours (avx512) | node | 1e-8 | 4x10 | 34.604 | 4x10 | 20.803 | 0.60 | 31.603 | 18.155 | 0.57 | same |
| v8-w3-100 | ours (avx512) | node | 1e-3 | 4x10 | 23.971 | 4x10 | 10.983 | 0.46 | 22.573 | 10.171 | 0.45 | same |
| v8-w3-100 | ours (avx512) | node | 1e-6 | 4x10 | 25.415 | 4x10 | 17.640 | 0.69 | 23.941 | 16.734 | 0.70 | same |
| v8-w3-100 | ours (avx512) | node | 1e-8 | 4x10 | 53.592 | 1x40 | 43.600 | 0.81 | 52.094 | 41.223 | 0.79 | same |

locust:

| row | code | kind | ε | old split | old s | new split | new s | new ÷ old | old evaluate s | new evaluate s | new ÷ old evaluate | checksums |
| --- | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| v8-w1-100 | ours (neon) | node | 1e-3 | 4x18 | 0.273 | 4x18 | 0.183 | 0.67 | 0.204 | 0.114 | 0.56 | same |
| v8-w1-100 | ours (neon) | node | 1e-6 | 4x18 | 0.361 | 4x18 | 0.265 | 0.73 | 0.268 | 0.173 | 0.65 | same |
| v8-w1-100 | ours (neon) | node | 1e-8 | 4x18 | 0.812 | 4x18 | 0.550 | 0.68 | 0.710 | 0.445 | 0.63 | same |
| v8-w1-500 | ours (neon) | node | 1e-3 | 4x18 | 7.673 | 4x18 | 5.397 | 0.70 | 6.195 | 4.391 | 0.71 | same |
| v8-w1-500 | ours (neon) | node | 1e-6 | 4x18 | 12.202 | 4x18 | 9.627 | 0.79 | 10.262 | 8.193 | 0.80 | same |
| v8-w1-500 | ours (neon) | node | 1e-8 | 4x18 | 16.767 | 4x18 | 11.744 | 0.70 | 15.603 | 10.793 | 0.69 | same |
| v8-w3-100 | ours (neon) | node | 1e-3 | 4x18 | 18.878 | 4x18 | 7.969 | 0.42 | 17.601 | 7.374 | 0.42 | same |
| v8-w3-100 | ours (neon) | node | 1e-6 | 4x18 | 21.662 | 4x18 | 11.795 | 0.54 | 20.376 | 11.190 | 0.55 | same |
| v8-w3-100 | ours (neon) | node | 1e-8 | 4x18 | 25.515 | 4x18 | 14.866 | 0.58 | 24.475 | 14.316 | 0.58 | same |

**By kind** (`ch9-2-tables.py kinds`: the evaluation, P2P and the RCR levels' M2L at the node's split, the campaign's and
the rerun's; and the one-vector rows `w1-100`, `w1-500`, `w3-100` rerun at T3 on the same build, `ch9-2-runs.sh one`,
Kathleen job 694100, node-c11a-057, and locust, so that "new ÷ one" compares one build):

Kathleen (4 × 10):

| row | ε | old evaluation | new evaluation | old P2P | new P2P | old RCR | new RCR | one vector | new ÷ one |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| v8-w1-100 | 1e-3 | 0.354 | 0.243 | 0.152 | 0.070 | 0.000 | 0.000 | 0.047 | 5.20 |
| v8-w1-100 | 1e-6 | 0.508 | 0.369 | 0.157 | 0.071 | 0.000 | 0.000 | 0.067 | 5.50 |
| v8-w1-100 | 1e-8 | 1.239 | 0.866 | 0.318 | 0.134 | 0.000 | 0.000 | 0.159 | 5.45 |
| v8-w1-500 | 1e-3 | 12.354 | 7.998 | 4.097 | 1.728 | 0.000 | 0.000 | 1.461 | 5.47 |
| v8-w1-500 | 1e-6 | 17.460 | 12.107 | 4.110 | 1.750 | 0.000 | 0.000 | 2.051 | 5.90 |
| v8-w1-500 | 1e-8 | 31.603 | 18.155 | 11.525 | 4.875 | 0.000 | 0.000 | 3.944 | 4.60 |
| v8-w3-100 | 1e-3 | 22.573 | 10.171 | 11.217 | 4.692 | 9.622 | 3.967 | 2.876 | 3.54 |
| v8-w3-100 | 1e-6 | 23.941 | 16.734 | 11.199 | 4.735 | 0.000 | 0.000 | 3.003 | 5.57 |
| v8-w3-100 | 1e-8 | 52.094 | 43.379 | 11.254 | 4.709 | 0.000 | 0.000 | 6.765 | 6.41 |

locust (4 × 18):

| row | ε | old evaluation | new evaluation | old P2P | new P2P | old RCR | new RCR | one vector | new ÷ one |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| v8-w1-100 | 1e-3 | 0.204 | 0.113 | 0.136 | 0.049 | 0.000 | 0.000 | 0.027 | 4.21 |
| v8-w1-100 | 1e-6 | 0.268 | 0.173 | 0.139 | 0.050 | 0.000 | 0.000 | 0.033 | 5.27 |
| v8-w1-100 | 1e-8 | 0.710 | 0.445 | 0.376 | 0.133 | 0.000 | 0.000 | 0.090 | 4.93 |
| v8-w1-500 | 1e-3 | 6.195 | 4.391 | 2.167 | 0.769 | 0.000 | 0.000 | 0.606 | 7.25 |
| v8-w1-500 | 1e-6 | 10.262 | 8.193 | 2.360 | 0.843 | 0.000 | 0.000 | 0.988 | 8.29 |
| v8-w1-500 | 1e-8 | 15.603 | 10.793 | 6.363 | 2.262 | 0.000 | 0.000 | 1.763 | 6.12 |
| v8-w3-100 | 1e-3 | 17.601 | 7.372 | 14.076 | 5.023 | 2.450 | 1.346 | 2.173 | 3.39 |
| v8-w3-100 | 1e-6 | 20.376 | 11.190 | 14.107 | 5.100 | 0.000 | 0.000 | 2.534 | 4.42 |
| v8-w3-100 | 1e-8 | 24.475 | 14.316 | 15.278 | 5.522 | 0.000 | 0.000 | 3.067 | 4.67 |

- P2P with 8 vectors takes 2.3–2.4× less on Kathleen and 2.8× less on locust; the RCR levels (only `v8-w3-100` at 10⁻³ runs
  RCR) 2.4× and 1.8× less (CH9.2a).
- 8 vectors now cost 3.5–6.4× one vector's on Kathleen and 3.4–8.3× on locust (FMM3D's vectorised call 2.5× on
  `v8-w3-100`). On `v8-w3-100` at 10⁻³ 3.5× (from CH9.1d1's 7.7×).

## 4. What remains: the exponential M2L and the diagonal form take one vector at a time

Where the waves or the diagonal form run, they still take the vectors one by one. Kathleen's `v8-w3-100` at 10⁻⁸ (4 × 10):
level 5's waves take 27.06 s with 8 vectors against 3.54 s with one (CH9.1d1's `w3-100`, 7.6×), of an evaluation of 43.4 s;
W1 at kD = 500, whose levels run the waves and the diagonal form, keeps 4.6–8.3×. CH9.2's line asked for the P2P and RCR
alone; the rest is **CH9.3** (the roadmap; off the list).

## 5. Deviations

- The `groups` screen ran one launch per setting, each its own build, without A B B A (the review's finding): read only for
  differences of 1.3× and more, which code placement does not reach.
- locust's rerun ran 4 × 18 alone, as CH9.1d1's (the user's cut of 2026-12-18); Kathleen's at 4 × 10 and 1 × 40.
- The m = 1 rows of §3 ran ours only (FMM3D's matching for them is CH9.1d1's); they serve the ratio "new ÷ one".
