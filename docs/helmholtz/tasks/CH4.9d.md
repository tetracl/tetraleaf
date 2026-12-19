# CH4.9d L2P's lanes on AVX-512

Started 2026-12-19 on `tbetcke/h-ch4-9d` (a solo session, `fmm-solo-ch4-9d`, Kathleen only). Roadmap: "CH4.9d L2P's lanes on
AVX-512. Added at group F (its report §3): `LeafKernel::l2p` runs 1.01–1.07× the scalar reference on Kathleen (0.82–0.87× on
locust), while P2M gains 3–4×. *Done when:* the cause measured (the lane-major buffers' traffic, the divisions of the recurrence,
the contraction's broadcasts) and L2P below the reference's time on AVX-512, its bits the reference's. *Needs:* none. *Machines:*
Kathleen. Off the list." Proposal: no §10 row of its own (a follow-up of CH4.9c, group F; the H4 row's leaf kernels); §2
constraint 1 (Laplace's L2P is the changed path).

## Goal
Find why Laplace's L2P kernel gains nothing on AVX-512 and make it faster than the scalar reference there, bit for bit.

## Acceptance (the roadmap's *Done when*, verbatim)
"the cause measured (the lane-major buffers' traffic, the divisions of the recurrence, the contraction's broadcasts) and L2P below
the reference's time on AVX-512, its bits the reference's."

## The cause (found before any run, from the disassembly)
The x86_64 release build of `tests/leaf.rs` on `main` (3efc2bb2, `--target x86_64-apple-darwin`, `objdump -d -C`):
`tetraleaf_simd::arch::avx512::leaf_l2p_f64_gradient` calls out to
`core::array::try_from_fn::<…l2p_body<f64, Avx512, true>::{closure#0}…>`, a function compiled **without** AVX-512 (it is
`core`'s generic, not a `#[target_feature]` function), into which LLVM inlined the closure
`|k| s.div(contract(s, p, expansion, grad[k]), r2)`. The layer's intrinsics cannot inline into a function without the
features, so every one of them is a call there: `_mm512_mul_pd` ×4, `_mm512_add_pd` ×3, `_mm512_sub_pd`, `_mm512_div_pd`,
`_mm512_set1_pd` ×6, `_mm512_loadu_pd` ×3 per contraction step, with the vectors passed through memory (128 SSE `movaps`
in the function). The three gradient contractions are 3/4 of L2P's contraction work. The same holds for AVX2 (f32 and f64)
and for the gradient's read-modify-write (`closure#2`) and the AVX-512 layer's `load3` (`[[T; W]; 3]::map`). NEON is
unaffected: its intrinsics are aarch64's baseline and inline anywhere, which is why locust gains (0.82–0.87×). The potential
contraction, written directly in the body, is inline (no call). The roadmap's three suspects (the buffers, the divisions,
the broadcasts) are left as the measured residual (below).

Other `from_fn`/`map` closures over the layer in tetraleaf-simd's x86 code (`unittests` binary, `main`): the P2P skeleton's
block set-up (`arch/p2p.rs`: the targets', potentials' and gradients' loads per target block), `arch/matrix.rs` and
`arch/diagonal.rs`'s register blocks, `arch/waves.rs`, AVX-512's `load3`. Those outside the leaf module are Laplace's P2P
and the M2L kernels (constraint 1: their entry points must stay instruction for instruction or pass D9); they are not this
task's: follow-up CHA.24 (below).

## Read first
`tetraleaf-simd/src/arch/leaf.rs` (`l2p_body`, `scaled`, `p2m_dipoles_body`), `src/arch/entries.rs` (`leaf_entries!`),
`src/arch/avx512.rs` (`load3`), `tests/leaf.rs`; `tetraleaf-exec/src/operator.rs` (`Kernels::l2p`);
`tetraleaf-validate/results/helmholtz-group-f.md` §3; `tools/helmholtz/tasks/group-f-runs.sh` (`kinds`).

## Changes
- `tetraleaf-simd/src/arch/leaf.rs`: no closure over the layer passed to `core::array::from_fn` in the module's bodies:
  `scaled`, `l2p_body`'s gradient contraction and read-modify-write, `p2m_dipoles_body`'s moments become explicit
  three-element arrays of the same operations (closures called directly inherit the entry point's features and inline).
  The operations and their order are unchanged, so every bit is (L2P the reference's, P2M the 16 partials').
- `tetraleaf-simd/tools/entry_points.py`: a subcommand `calls <binary>...` listing every function that calls a
  `core::core_arch` intrinsic out of line, with its callers in `tetraleaf_simd` (the check that would have caught this);
  `tetraleaf-simd/CLAUDE.md`: the rule (no closure over the layer through `from_fn`/`map` in a body) and the check.
- `tetraleaf-validate/examples/laplace_leaf.rs` (new, MPI-free): Laplace's L2P (with and without gradients) and P2M per point
  on one thread, f64, at `--ps` (default 3, 8, 12, 18) and `--points` targets per leaf (default 64), for the reference
  (`tetraleaf_ref::leaf::{l2p_many, p2m_many}`) and `LeafKernel` on every ISA the machine runs; L2P checked bit for bit
  against the reference before timing, P2M within its contract. Registered as an example not run by `run-examples` (it times).
- No public API, convention, dependency or `tetraleaf-plan` change. Data movement: none changed (the same buffers).

## Tests that prove it
- `tetraleaf-simd/tests/leaf.rs` as it is: L2P bit for bit `tetraleaf_ref::leaf::l2p_many` on every ISA the machine runs
  (the M6: Scalar, NEON; Kathleen: Scalar, AVX2, AVX-512), P2M's 16 partials the same bits on every ISA and within the
  contract; plus `tetraleaf-exec/tests/operator/leaf_kernel.rs`.
- The disassembly: `entry_points.py calls` on the branch's x86_64 binaries lists no function of `arch::leaf` (on `main` it
  lists the leaf closures); `entry_points.py dump`/`diff` of `main` and the branch, aarch64 and x86_64, default settings and
  one codegen unit: every entry point but the leaf ones identical (constraint 1's instruction-for-instruction check for the
  P2P, matrix, wave, diagonal entry points).
- The example's own bit check before timing.

## Checks
`/verify` (tetraleaf-simd changed: CI's simd checks, the cross-target Clippy; tetraleaf-validate: its Clippy and tests); on
Kathleen `cargo test -p tetraleaf-simd --release -- --ignored` (the AVX-512 and AVX2 kernels run there, not on the M6).

## Machine runs
Kathleen, one `singlenode` job (Xeon Gold 6248, AVX-512), `tools/helmholtz/tasks/ch4-9d-runs.sh <A> <B> <out> build leaf
kinds tests`, A = `main` 3efc2bb2 (the branch point; the example copied into its tree, public API only), B = the branch;
release builds, BLAS threads 1:
- `leaf` (the cause, one thread): `laplace_leaf --ps 3,8,12,18 --points 64`, A and B, three launches a side, A B B A A B:
  per ISA (scalar, avx2, avx512) the kernel's ns per point against the reference's, with and without gradients, and P2M.
- `kinds` (the acceptance in the FMM): group F's `scaling --kinds` (cube, N = 10⁷, f64, p = 3, 8, 12, 18, gradients,
  `--evals 3`, 1 × 40), A, B and R = B with `--p2p reference` (L2P by `l2p_many`: the reference's time), three launches each,
  A B R R B A A B R.
- `tests`: `cargo test -p tetraleaf-simd --release -- --include-ignored` and `--test leaf` on B (AVX-512, AVX2 run).

Reading, fixed before the runs:
- **The cause** is measured when, on A, the one-thread kernel's L2P with gradients is no faster than the reference's on AVX-512
  and AVX2 while its potential-only L2P (the same buffers, divisions and broadcasts, the contraction inline) is faster, and B's
  gradient L2P gains what the fix removes. The residual (the buffers, the divisions, the broadcasts) is stated from B's ns per
  point against the operation counts, not separately fixed.
- **Below the reference** on AVX-512: B's L2P kind (median of three launches, slowest-rank ms) below R's at every p of
  `kinds`, and the one-thread kernel below the reference at every p of `leaf`.
- **Bits**: `tests/leaf.rs` on Kathleen (AVX-512, AVX2) passes; `kinds`' errors of A and B equal to every printed digit.

## Constraints and risks
Constraint 1: Laplace's L2P and P2M are the changed path; their bits do not change (the same operations), and only the leaf
entry points' code may differ (checked by `entry_points.py diff`). D9 is the `kinds` stage for these kernels (Laplace's
evaluation at four degrees, A against B); the D9 anchor set is not rerun: no other entry point changes (shown by the diff).
Risk: a closure written inline might still be outlined by LLVM; the `calls` check shows it.

## Members and checkpoints
- 836f96bb plan; 4ac3e6f7 the leaf bodies without closures over the layer (the x86_64 cross-build's `entry_points.py calls`
  lists no leaf closure; AVX-512's `load3` `map` remains, CHA.24), `entry_points.py calls`, `laplace_leaf`, the runs script.
  A first fix that kept closures (called directly) left them outlined: a closure defined in an `#[inline(always)]` body
  inherits no target feature.

## Pending runs
None. Done: Kathleen job 694009 (node-c11a-122, 26 min; build, tests, leaf, kinds; A 3efc2bb2, B 4ac3e6f7). Raw outputs
`~/projects/fmm-archive/kathleen/runs/ch4-9d/`. Report `tetraleaf-validate/results/helmholtz-ch4-9d.md`.

## Results
- The cause measured (report §1–§2): on `main` L2P with gradients 0.91–0.98× the reference on AVX-512 (AVX2 1.55–1.65×) while
  the potential-only path, sharing buffers, divisions and broadcasts, ran 0.23–0.25× (0.39–0.40×); the branch's 0.24–0.25×
  (0.43–0.44×), bits equal at every ISA and degree.
- The acceptance (report §3): the FMM's L2P kind 0.305–0.331× the reference's (R) and 0.28–0.31× `main`'s at p = 3–18, 1 × 40;
  Laplace's evaluation 0.80–0.94× `main`'s; the other kinds within 0.92–1.05×.
- Bits: `tests/leaf.rs` on Kathleen (scalar, AVX2, AVX-512; 256 tetraleaf-simd tests with the ignored ones) and the M6
  (scalar, NEON); `laplace_leaf`'s bit check on every ISA and degree.

## Open questions
None (standing rule, 2026-12-17).

## Decisions taken as recommended (standing rule, 2026-12-17)
1. The fix's scope: the leaf module only (the task's kernel); the same pattern elsewhere in the crate (P2P skeleton, matrix,
   diagonal, waves, AVX-512's `load3`/`broadcast`) is follow-up CHA.24 (measure, then fix under constraint 1's checks), not
   this PR (recommended; standing rule, 2026-12-17).
2. D9: the `kinds` stage stands for it (the changed entry points' only callers are P2M and L2P), with the entry-point diff
   showing every other entry point unchanged (recommended; standing rule, 2026-12-17).
3. NEON: no locust run. NEON's leaf entry points changed only by inlining the gradient's contractions that `main` called
   through one outlined closure (its intrinsics inline in both; bits equal, the M6's tests), so no slowdown is expected
   and the task's machine is Kathleen; D9 on NEON is therefore unmeasured, said in the report (recommended; standing rule,
   2026-12-17).
4. The bits in the FMM: `scaling --kinds` checks no errors, so the plan's "kinds' errors of A and B equal" is replaced by
   `tests/leaf.rs` and `laplace_leaf`'s check on every ISA (a departure from the plan's reading, recorded; recommended;
   standing rule, 2026-12-17).
