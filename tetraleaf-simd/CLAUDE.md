# tetraleaf-simd

Purpose: hand-written SIMD kernels for the host path: `core::arch` intrinsics for aarch64 NEON,
x86_64 AVX2 + FMA and AVX-512F, a scalar fallback, run-time ISA dispatch (docs/design/simd-p2p.md);
the P2P kernels of both families, the batched M2L's column kernel `MatrixKernel`
(docs/design/optimisation.md §2.3, §2.11), the plane-wave kernels, and e^x and sincos slices. Each
kernel's contract is a section of docs/design/simd-p2p.md §4; why it was added, its task record. The
full file before this cut (Helmholtz group I): `git show 311ebdae:tetraleaf-simd/CLAUDE.md`.

Map (kernel: task, contract, tests):
- `P2pKernel::evaluate`, `evaluate_many`, `evaluate_dipoles`: Phase 3S T3–T5, Phase 6 T5, T8
  (§4.8, `tests/p2p/dipoles.rs`); AVX-512 Phase 6 T6 (`tetraleaf-validate/results/phase6-avx512.md`).
- `MatrixKernel`: Phase 6 T2; `accumulate_rows` (the row slices, CH4.0f; `tests/matrix.rs`). `WaveKernel`,
  `WaveTables` (`arch::waves`): Phase 6 T13, `tests/waves.rs`.
- `LeafKernel`, `LeafScratch` (`arch::leaf`): CH4.9c, Laplace's P2M (charges, dipoles) and L2P over a leaf's
  points as lanes: the harmonics and L2P `tetraleaf_ref::leaf`'s operations per lane (L2P its bits), P2M into
  16 fixed partials (`PARTIALS`; every ISA the same bits, the reference's to the order of the sums),
  `tests/leaf.rs`. The layer's `div` is theirs. No closure over the layer in its bodies (CH4.9d, below).
- `DiagonalKernel` (`arch::diagonal`, `ComplexSimd` per vector ISA): CH4.2d, the diagonal form's product
  (`gemm_acc`'s chain) and pair (num-complex's `g + w * f`), bit for bit the scalar loops, `tests/diagonal.rs`.
- `exp::exp_slice` (`arch::exp`): CH2.4a, §4.9, `tests/exp`. `sincos::sincos_slice`: CH3.4a, §4.11.
- `evaluate_yukawa` (CH2.4b, §4.10), `evaluate_helmholtz` with `HelmholtzCharges` (CH3.4b, §4.12),
  `evaluate_helmholtz_dipoles`/`evaluate_yukawa_dipoles` with `HelmholtzMoments` (CH9.0c1, §4.13), on
  the skeleton `arch::p2p::p2p_skeleton` with its pair kernels; scalar paths in `arch::scalar`.
- `evaluate_helmholtz_many`, `evaluate_yukawa_many` (CH9.2b, §4.14; `arch::many`'s entry points, the body
  `arch::p2p::p2p_shared_many` over `SharedPair`), `tests/p2p/helmholtz_many.rs`.

## Rules
- Read docs/CONVENTIONS.md before changing any formula; never change a convention here.
  P2P implements §3.1 and excludes a pair by r² = 0 (§3.13, "Fast kernels"); its
  accuracy contract holds on the kernel domain of §3.13.
- `P2pKernel::evaluate` keeps the signature and semantics of `tetraleaf_ref::p2p::p2p`:
  it adds (+=) into its outputs, applies no 1/(4π), and each target adds its sources in
  input order. Chunk and target-position invariance hold bit for bit on every ISA.
- `P2pKernel::evaluate_many` (Phase 6 T5; `arch::p2p::p2p_many_body`, the scalar path
  `arch::scalar::p2p_many`) gives every (target, vector) exactly the instruction sequence
  `evaluate` gives that vector's charges: the distance and ρ are formed once per source
  and target vector and shared by a group of vectors held in registers (the `MANY_*`
  constants per ISA), and nothing per vector may contract or reorder. So vector v equals
  `evaluate` of vector v bit for bit on every ISA, for every group and block size (tested:
  `tests/p2p/many.rs` against `evaluate`, `src/arch/tests.rs` every K and group against
  `p2p_body`); m = 1 runs `evaluate`. The charges are point-major (m per source), the
  outputs vector after vector.
- `P2pKernel::evaluate_helmholtz_many` and `evaluate_yukawa_many` (Helmholtz CH9.2b; design §4.14) give every
  (target, vector) exactly the instruction sequence `evaluate_helmholtz` (`evaluate_yukawa`) gives that vector: the pair
  kernels' `SharedPair::shared` values (nothing that depends on the charge) are formed once per source and target vector
  and shared by a group of vectors (`HELMHOLTZ_VG*`, `YUKAWA_VG*` per ISA), `add` is the rest of `pair`, and `pair` stays
  `shared` then `add`; nothing per vector may contract or reorder. Vector v equals the one-vector call bit for bit on every
  ISA, every K and group (tested); m = 1 runs the one-vector kernel. Keep a change to `Helmholtz` or `Yukawa` in `shared`
  or `add`, never in `pair`.
- `P2pKernel::evaluate_dipoles` (Phase 6 T8) keeps the semantics of
  `tetraleaf_ref::p2p::p2p_dipoles` as `evaluate` keeps `p2p`'s (+=, no 1/(4π), sources in
  input order, chunk and target-position invariance, r² = 0 skipped; the scalar path bit for
  bit the reference). Its gradient is formed as ρ³ (dₖ − (3 s ρ²) wₖ), never with ρ⁵, so f32
  stays in range (CONVENTIONS §3.13, "Range of the terms in f32"). Contract: 32 u_T (φ,
  relative to |d| / r²) and 176 u_T (∇φ per component, relative to |d| / r³), derived in
  docs/design/simd-p2p.md §4.8; measured at most 10.5 u and 33.8 u on NEON over 10⁶ pairs.
- The P2P skeleton (Helmholtz CH2.4b; proposal §6.2): `arch::p2p::p2p_skeleton` holds the
  blocks, tails, loads, broadcast, d, r² and stores; a `PairKernel` (a `Copy` type whose
  `#[inline(always)]` method does everything after r²) is a type parameter. Laplace's is the
  zero-sized `Laplace`, whose method is `evaluate`'s source loop operation for operation, and
  `p2p_body` is the skeleton with it. Constraint 1 of the Helmholtz proposal binds every
  change to the skeleton or to `Laplace`: Laplace's entry points must stay the same
  instruction for instruction (CH2.4b: every function of the crate identical to `main`'s,
  aarch64 and x86_64, default and one codegen unit), its bits unchanged and its benchmarks
  within noise (D9). Nothing per kernel may become a run-time value in the loop.
  Since Helmholtz CH3.4b the skeleton has QP charge planes per source (point-major) and OP
  output planes per target (stride n), const generics of `PairKernel<T, S, QP, OP>`;
  Laplace and Yukawa are QP = OP = 1. For one plane the padded tail and `sub_block`'s
  range keep CH2.4b's expressions (`if OP == 1`), because LLVM did not fold the general
  ones to the same code; keep them so. With them NEON's and AVX2's Laplace entry points equal
  `main`'s instruction for instruction (default settings; NEON's Yukawa f32 gradient on
  macOS exchanges two registers in its source loop); AVX-512's Laplace gradient entry points kept their source
  loops (registers renamed) but not the block loop's control, and passed D9 on Kathleen
  (tetraleaf-validate/results/helmholtz-ch3-4b.md §2–§3).
- `P2pKernel::evaluate_yukawa` (Helmholtz CH2.4b) keeps the semantics of
  `tetraleaf_ref::helmholtz::p2p::p2p_yukawa` as `evaluate` keeps `p2p`'s (+=, no 1/(4π),
  sources in input order, chunk and target-position invariance, r² = 0 skipped; the scalar
  path bit for bit the reference) and panics unless κ is finite and κ ≥ 0. Its pair kernel
  forms ρ, r = r² ρ, e = exp((−κ) r) (`arch::exp::exp`), (q e) ρ and, with gradients,
  ((q e) ρ · fma(κ, r, 1)) (ρ ρ) dₖ; at κ = 0 every step is Laplace's, so the vector kernels
  then equal `evaluate` bit for bit (tested; keep it so). Contract: (20 + 12 κr) u_T (φ,
  relative to |q| e^{−κr}/r) and (52 + 12 κr) u_T (∇φ per component, relative to
  |q| (1 + κr) e^{−κr}/r²) for κr ≤ 64 (f32) or 512 (f64), derived in
  docs/design/simd-p2p.md §4.10; measured at most 10.2 u at small κr and 3 u per unit of κr
  beyond, over 10⁶ pairs on NEON (M3 Max), AVX2 and AVX-512 (Kathleen). One target vector
  per block on every ISA (`YUKAWA_K`; measured against two on NEON and AVX-512, AVX2 by its
  16 registers).
- `P2pKernel::evaluate_helmholtz` (Helmholtz CH3.4b) keeps the semantics of
  `tetraleaf_ref::helmholtz::p2p::p2p` as `evaluate` keeps `p2p`'s (+=, no 1/(4π), sources in
  input order, chunk and target-position invariance, r² = 0 skipped; the scalar path bit for
  bit the reference, real charges as complex ones with Im q = 0), with the outputs in split
  planes (the real part of every target, then the imaginary part), and panics unless Re k
  and Im k are finite and non-negative. Its pair kernel forms ρ, r and θ = Re(k) r, e^{iθ} by
  `arch::sincos`, e^{−Im(k) r} by `arch::exp` only in the damped entry points (Im k > 0),
  the complex product with the charge and the gradient factor h = t (f − iθ), f = 1 + Im(k) r;
  with real charges the real plane at k = 0 is `evaluate`'s and at k = iκ `evaluate_yukawa`'s
  bit for bit on every vector ISA (tested; keep it so). Entry points per ISA, precision,
  charge kind, damping and output (16 per ISA), one selector per precision chosen once per
  call. Contract: (32 + 12 |k| r) u_T (each part of φ, relative to |q| e^{−Im(k) r}/r) and
  (66 + 12 |k| r) u_T (each part of each ∇φ component, relative to
  |q| (1 + |k| r) e^{−Im(k) r}/r²) for Re(k) r ≤ 2¹⁰ and Im(k) r ≤ 64 (f32) or 512 (f64), the
  f32 gradient for (1 + |k| r)/r³ ≤ 2¹²⁶, derived in docs/design/simd-p2p.md §4.12; measured
  at most 10.3u at small |k| r and 9.0u per unit of |k| r over 10⁶ pairs on NEON (M6), AVX2
  and AVX-512 (Kathleen). One target vector per
  block on every ISA (`HELMHOLTZ_K`).
- `P2pKernel::evaluate_helmholtz_dipoles` and `evaluate_yukawa_dipoles` (Helmholtz CH9.0c1)
  keep the semantics of `tetraleaf_ref::helmholtz::p2p::{p2p_dipoles, p2p_dipoles_yukawa}` as
  `evaluate` keeps `p2p`'s (the scalar paths bit for bit the references; real moments as complex
  ones with Im d = 0), the outputs in `evaluate_helmholtz`'s split planes (Yukawa one plane), and
  panic as `evaluate_helmholtz` and `evaluate_yukawa` do. The skeleton takes QP ∈ {1, 2, 3, 6};
  complex moments are Re d_x, Im d_x, Re d_y, Im d_y, Re d_z, Im d_z per source (the leaf chunk's
  order). Gradients as ρ³ (…), never ρ⁵. Kept identities, bit for bit on every vector ISA: with
  real moments the real plane at k = 0 is `evaluate_dipoles`'s and at k = iκ
  `evaluate_yukawa_dipoles`'s, Yukawa's at κ = 0 `evaluate_dipoles`'s; complex moments with
  Im d = 0 give the real moments' values. Contract (derived, design §4.13): (76 + 12 |k| r) u_T
  (each part of φ, relative to |d| (1 + |k| r) e^{−Im(k) r}/r²) and (400 + 48 |k| r) u_T (each
  part of each ∇φ component, relative to |d| (1 + |k| r)² e^{−Im(k) r}/r³) for Re(k) r ≤ 2¹⁰ and
  Im(k) r ≤ 64 (f32) or 512 (f64), in f32 for r² ≥ 2⁻⁸⁰ and, with gradients,
  4 (1 + |k| r)²/r³ ≤ 2¹²⁶, where the terms' products stay normal (binding in f32 only; design
  §4.13, "Range"); measured in the record. K = 1 on every ISA (`HELMHOLTZ_K`).
- `MatrixKernel::accumulate_columns` gives every element of C the chain of
  `MatrixSet::apply` (k ascending, multiply and add rounded apart; `MulAdd::Separate`)
  or one fma per step (`MulAdd::Fused`), from its own row of A and column of B only: the
  bits do not depend on the ISA, the row block, the column group or the other columns of
  a call, and every ISA equals the scalar layer exactly. Keep it so; never let a step
  contract or reassociate.
- `WaveKernel` (Phase 6 T13; `arch::waves`): `merge`, `gather`, `waves` and `sums` give
  every value the chain of `tetraleaf_tables::plane_wave`'s `shift_add`, `add` + `shift`,
  `waves_from_modes` and `sums_from_waves` (one fma per product and sum, the order of each
  output fixed), from its own inputs only: every ISA equals the scalar layer bit for bit,
  whatever W, the register block (`waves`: 2 on AVX2's 16 registers, 4 elsewhere) or the
  padding. `WaveKernel::tables` builds the Fourier passes' tables in the kernel's layout
  (rows padded to its lanes with zeros); tables of one kernel are refused by another lane
  count. Slice the rows and offsets once per block and iterate them: bounds checks inside
  the loops cost NEON's `waves` half its time (Phase 6 T13). `tests/waves.rs` restates the
  reference loops and checks every ISA bit for bit.
- `arch::exp::exp` (Helmholtz CH2.4a): e^x within 4 u_T relative on [x_min, 0], x_min =
  (e_min + 1) ln 2 (every result normal), exactly 1 at ±0, the value at x_min below it
  (design §4.9; measured 1.324 u₃₂ exhaustively and 1.228 u₆₄ on 10⁷ samples, on every ISA). It
  is written once over `Simd` from IEEE-rounded operations only (`fma`, `fnma`, `sub`, `max`,
  and `scale_pow2`'s integer add on the bits), so every ISA equals the scalar layer bit for
  bit (`tests/exp/invariance.rs`); keep it so: no estimate instruction, no ISA-specific
  step. Its constants are `SimdScalar`'s (`sealed::Sealed::EXP`).
- `arch::sincos::sincos` (Helmholtz CH3.4a): sin θ and cos θ from one reduction by π
  (n = round(θ/π) by the shifter, t = θ − n π₁ exact, then − n π₂ rounded once), Taylor
  polynomials in t² (f64 to t²¹ and t²⁰, f32 to t¹³ and t¹²) and the sign (−1)ⁿ = 1 − 2b²,
  b = n − 2 round(n/2), formed exactly. Each within 4 u_T absolute for |θ| ≤ 2¹⁰ (design
  §4.11, derived 2.7 u and 3.4 u by `tools/sincos_bound.py`; measured 1.886 u and 2.566 u₃₂
  over every f32 of [0, 2¹⁰], 1.890 u and 2.396 u₆₄ on 10⁷ samples). Odd and even bit for
  bit for θ ≠ 0; sin(±0) is +0 and cos(±0) exactly 1. Like the exponential it uses only
  IEEE-rounded layer operations (`fma`, `fnma`, `sub`, `mul`), so every ISA equals the
  scalar layer bit for bit (`tests/sincos/invariance.rs`); keep it so, and add no layer
  method for it without measuring the gain in the kernel. Its constants are `SimdScalar`'s
  (`sealed::Sealed::SINCOS`).
- Adding items to the crate can change rustc's partition into codegen units and with it the
  inlining in untouched functions (Helmholtz CH2.4a: NEON's `sums_f32` called `sums_body`'s
  first closure out of line in the default release build; with `-C codegen-units=1` every
  existing function was identical to `main`'s). Compare a change's existing entry points with
  `main`'s at the default settings and with one codegen unit, and report both:
  `tools/entry_points.py dump` on the release test binaries of each side (aarch64, and x86_64 by
  `--target`), then `diff` (Helmholtz CHA.12: every entry point identical).
- Entry points are written once, in `arch/entries.rs` (`isa_entries!`, Helmholtz CHA.12): a new kernel
  adds its macro there and its line to `isa_entries!`, never to one ISA's file; an ISA's file holds its
  layer, its inverse square root and its block constants.
- Generic over `T: SimdScalar` (f32 and f64, sealed); no allocation, threads or MPI in
  a kernel (`WaveKernel::tables` allocates, once). Write only into the caller's slices.
- Hand-written `core::arch` intrinsics only: no portable SIMD crate (`pulp`, `wide`,
  `std::simd`), no C or assembly, no SVE. Stable Rust.
- Dispatch: `Isa::detect` once at construction (NEON on aarch64; on x86_64 AVX-512F
  with AVX2 + FMA, else AVX2 + FMA, by `is_x86_feature_detected!`; else scalar). Every
  `Isa` variant exists on every target; the code of an ISA compiles only for its
  architecture (`cfg`). Never read an environment variable to choose an ISA.
  `Isa::Avx512` is available where the CPU has AVX-512F, AVX2 and FMA, and since Phase 6
  T11 (decision 7 of docs/phase6/README.md, from T11's in-FMM measurements on Kathleen;
  optimisation.md §5.3) `Isa::detect` returns it there; `Isa::Avx2` stays selectable. The
  rule is a function of the feature set (`isa::Features`), unit-tested with forced sets;
  keep it so.
- Unsafe (design §5.4): only in `src/arch/` and in the dispatch of `src/kernel.rs` that
  calls `#[target_feature]` entry points. The uses are calling an entry point after
  `P2pKernel::new` (or the dispatch in `src/arch/mod.rs`) checked the ISA, intrinsics
  inside the vector layer, and vector loads and stores from slices whose bounds the
  code checked; and (CH4.2d) viewing `&[Complex<T>]` as interleaved `&[T]` in `arch/mod.rs`'s dispatch
  (num-complex's `Complex` is `#[repr(C)]`). The layer trait `arch::Simd` is safe to call: its methods take the
  ISA's zero-sized token (`Neon`, `Avx2`, `Avx512`), which exists only on a CPU with
  the ISA; the entry points make it with `new_unchecked`, the tests with `try_new`. Every block
  has a `// SAFETY:` comment; the crate denies `unsafe_op_in_unsafe_fn` and
  `clippy::undocumented_unsafe_blocks`. Every public function is safe. Prefer safe
  `#[target_feature]` functions and safe intrinsics (crate docs, "Toolchain") wherever
  they remove an `unsafe` block.
- ISA coverage: every test that runs a kernel prints the ISAs it ran and those this
  machine cannot run (`common::kernels` in tests/p2p, `common::isas` in tests/rsqrt and tests/exp,
  `kernels` in tests/matrix.rs and `on_every_isa!` in src/arch/tests.rs do it); on an
  x86_64 CPU without AVX-512F its tests skip with "not available here: … avx512", never
  fail (GitHub's x86_64 runners have it about half the time; Kathleen always). A task
  report lists which ISAs ran on which machine, from the test output, and never reports
  a path that did not run as passing. Accuracy contracts count only from real hardware,
  not from Rosetta 2.
- Inlining check: a missing `#[inline(always)]` on a vector-layer method turns every
  intrinsic into a call; the kernel still passes every test but runs many times
  slower. From T4 on, inspect the release disassembly of each entry point's inner loop
  and report its instruction count and that it contains no call. The entry points
  are `#[inline(never)]`, so they keep their names (`tetraleaf_simd::arch::neon::
  rsqrt_slice_f32`, `…::avx2::rsqrt_slice_f64`, `…::neon::p2p_f32`,
  `…::avx2::p2p_f64_gradient`, `…::neon::accumulate_f64`, `…::avx2::accumulate_f32_fused`,
  …). A P2P entry point has one source loop per block size it runs (K, K/2, …, 1, and the
  padded tail); the source loops are the innermost loops that contain the inverse square
  root. A matrix entry point's k loops are the innermost loops with R × 4 multiplies and
  adds, or fmas (Phase 6 T2: NEON 43 instructions at R = 4, AVX2 27 separate and 19
  fused at R = 2; Phase 6 T6: AVX-512 45 separate and 29 fused at R = 4). The AVX-512
  P2P source loops (Phase 6 T6, K = 2): 36, 50, 42 and 56 instructions for f32 φ, f32 φ
  and ∇φ, f64 φ, f64 φ and ∇φ (18, 25, 21 and 28 per target vector, against AVX2's 24,
  35, 29 and 42). The exponential's loops (Helmholtz CH2.4a, `…::exp_slice_f32` and `_f64`):
  NEON 27 and 39 (14 and 20 operations, the rest moves), AVX2 23 and 33, AVX-512 23 and
  29. The Yukawa P2P source loops (Helmholtz CH2.4b, K = 1; whole blocks, then the tail),
  f32 φ, f32 φ and ∇φ, f64 φ, f64 φ and ∇φ: NEON 40/40, 61/50, 52/52, 78/65; AVX2 49/49,
  78/64, 71/68, 87/84; AVX-512 37/37, 48/46, 46/46, 58/56. The sine and cosine's loops
  (Helmholtz CH3.4a, `…::sincos_slice_f32` and `_f64`): NEON 45 and 61 (25 and 33
  operations), AVX2 42 and 58, AVX-512 37 and 45. The Helmholtz P2P source loops (Helmholtz
  CH3.4b, K = 1; whole blocks, then the tail; real charges, real k), f32 φ, f32 φ and ∇φ,
  f64 φ, f64 φ and ∇φ: NEON 59/59, 88/81, 108/81, 109/100; AVX2 76/70, 106/106, 102/94,
  129/133; AVX-512 55/53, 73/70, 72/65, 84/81 (complex charges and damping:
  tetraleaf-validate/results/helmholtz-ch3-4b.md §5.3). The Helmholtz family's dipole source loops
  (Helmholtz CH9.0c1, K = 1; whole blocks, then the tail; every entry point in the record): real
  moments at real k, f32 φ, f32 φ and ∇φ, f64 φ, f64 φ and ∇φ: NEON 71/71, 125/127, 96/91,
  143/138; AVX2 86/82, 155/153, 108/106, 177/178; AVX-512 79/61, 105/104, 97/72, 116/115.
  The entry points are crate-private, so in a release rlib their symbols carry ` (.llvm.N)`; inspect the linked test binary.
  A body (`#[inline(always)]`, no target features) holds no closure that calls the layer, through `core::array::from_fn`
  or `map` or called directly: the closure inherits no feature, and where LLVM does not inline it (a generic of `core`, a
  closure called several times), it is a function without the ISA's features whose every intrinsic is a call. The loop check misses it (the calls sit in that
  function, not in the entry point); `tools/entry_points.py calls <binary>...` lists every function that calls an
  intrinsic out of line and the entry points reaching it. On x86_64 L2P's gradient contractions ran so until Helmholtz
  CH4.9d (1.01–1.07× the scalar reference on AVX-512); NEON's intrinsics are the baseline and inline anywhere. Since
  Helmholtz CHA.24 it lists 14 functions, the set-ups of AVX2's `p2p_many` and of the Helmholtz family's P2P with gradients
  (AVX2, AVX-512), each called once per block: the set-up in loops removed the call but moved the source loops' registers,
  up to 16 % slower at 64–1,728 sources (on NEON, where nothing is out of line, 14–18 %), so they keep it, its cost named in
  tetraleaf-validate/results/helmholtz-cha-24.md §2. AVX-512's `p2p_many` loads in loops (`block_many_avx512`, 0.09–0.27× of a
  call faster at 64 sources), AVX-512's `load3` by three loads. A change adds nothing to the list without measuring both forms
  (`tetraleaf-validate`'s `p2p_blocks`). The commands, from the repository root:

  ```sh
  # Build the release test binaries; cargo prints their paths ("Executable ...").
  cargo test -p tetraleaf-simd --release --no-run
  cargo test -p tetraleaf-simd --release --no-run --target x86_64-apple-darwin  # on Apple silicon
  # Every loop of one entry point, with its instruction count and calls.
  objdump -d -C --no-show-raw-insn target/release/deps/rsqrt-<hash> \
    | awk -v f='tetraleaf_simd::arch::neon::rsqrt_slice_f32' -f tetraleaf-simd/tools/inner_loops.awk
  objdump -d -C --no-show-raw-insn target/x86_64-apple-darwin/release/deps/rsqrt-<hash> \
    | awk -v f='tetraleaf_simd::arch::avx2::rsqrt_slice_f32' -f tetraleaf-simd/tools/inner_loops.awk
  ```

  On x86_64 Linux, build the native binary and cross-build `--target
  aarch64-unknown-linux-gnu` (needs a linker for it, or inspect the `.rlib` objects
  instead). Identical functions may be merged and share one symbol.
- Timings are reported, never asserted, and never taken in CI.
- Debug-mode `cargo test -p tetraleaf-simd` stays under 30 seconds. Exhaustive and large
  sampled checks are `#[ignore]` tests run in release; the debug run checks a strided
  subset.
- Before finishing:
  - `cargo clippy -p tetraleaf-simd --all-targets -- -D warnings`;
  - the cross-target clippy `cargo clippy -p tetraleaf-simd --all-targets --target <other>
    -- -D warnings`, with `<other>` `x86_64-apple-darwin` on Apple silicon or
    `aarch64-unknown-linux-gnu` on x86_64 Linux;
  - `cargo test -p tetraleaf-simd -- --show-output` (no MPI needed);
  - `cargo test -p tetraleaf-simd --release -- --ignored --show-output`, once a task adds
    ignored tests.

## Allowed dependencies
tetraleaf-math, thiserror; dev-dependencies: tetraleaf-ref, proptest, tetraleaf-test-support (the
tests' generator, Helmholtz CHA.4).
No MPI, no octree, no rlst, no CubeCL, no external SIMD crate, and no dependency on
tetraleaf-validate (not even as a dev-dependency). Anything else needs asking first.

## Test oracle
`tetraleaf_ref::p2p::p2p` for terms and semantics (the scalar path equals it bit for bit
wherever r² ≠ 0) and `tetraleaf_ref::p2p::direct_sum` for sums (for Yukawa
`tetraleaf_ref::helmholtz::p2p::{p2p_yukawa, direct_sum_yukawa}`, and `evaluate` itself at
κ = 0; for Helmholtz `tetraleaf_ref::helmholtz::p2p::{p2p, direct_sum}`, and `evaluate` and
`evaluate_yukawa` at k = 0 and k = iκ; for the Helmholtz family's dipoles
`tetraleaf_ref::helmholtz::p2p::{p2p_dipoles, direct_sum_dipoles, p2p_dipoles_yukawa,
direct_sum_dipoles_yukawa}`, and `evaluate_dipoles` and `evaluate_yukawa_dipoles` at k = 0 and
k = iκ); `1/√x` in f64 (f32 inputs)
or double-double (f64 inputs) for the inverse square root; the kernel's own results for
chunk and target-position invariance and determinism. For `MatrixKernel` the matrix–vector
loop of `MatrixSet::apply`, restated in `tests/matrix.rs` (this crate cannot depend on
tetraleaf-tables), bit for bit in both modes, and the separate mode for the fused mode's
bound.
