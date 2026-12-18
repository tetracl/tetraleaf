# Group F: CHA.12, CH4.0f, CH4.2d, CH4.9c

Started 2026-12-18 on `tbetcke/h-group-f` (Mac lane; `/next-task group-f`). Roadmap: "The merged groups (2026-12-17)",
group F ("All in tetraleaf-simd, with CI's x86_64 and arm64 jobs and D9 under constraint 1; CHA.12 reshapes the entry points
the other three add. CH4.9c's new Laplace bits are taken as recommended, with constraint 1's checks."). Its code on the Mac,
its D9 and timings in the locust and Kathleen lanes' free slots. Proposal: §2 (constraint 1 binds every member: tetraleaf-simd
is Laplace's crate), §10 CH4 (CH4.0f, CH4.2d, CH4.9c are H4 follow-ups; H4 is closed, so the PR has a `Part of` for H4's issue
only if `sync_issues.py --issue-of` names one); CHA.12 is an HA task (review 2026-11-19, L5).

## Members

| Item | Member | State | Commits |
| --- | --- | --- | --- |
| F1 | CHA.12: one entry-point macro set | done: `arch/entries.rs` (`isa_entries!`), the ISA files 3,091 → 1,191 lines (+825); every entry point identical to `main`'s (`tools/entry_points.py`: 74 NEON, 152 x86_64; one codegen unit 70, 152); simd's tests, clippy both targets; D9 in F5 | b1581027 |
| F2 | CH4.0f: Batched's split across the matrix's rows | code done: `MatrixKernel::accumulate_rows` (existing entry points still `main`'s), `Execution::row_blocks`, `Batched::m2l_rows`, `BatchedRows` (Auto default), `--batched-rows`; `check_batched_term` bit for bit (forced 2, 3, 7 slices, Auto at 8 threads); timings in F5 | 2c08f647 |
| F3 | CH4.2d: dispatched kernels for the diagonal pair and the conversions | code done: `DiagonalKernel` (product, pair; `ComplexSimd` per ISA) bit for bit the scalar loops; tables → simd, `ConversionScratch::with_isa`, `DiagonalM2l::pair_with`; exec passes the operator's ISA; `diagonal_isa.rs`, exec `tests/helmholtz`, `helmholtz_fmm`, `helmholtz_m2l` pass (opt-level 1, one rank); timings in F5 | 255e30e7 |
| F4 | CH4.9c: Laplace's P2M and L2P by SIMD kernels | code done (exec integration 7c10973e; `tests/operator/leaf_kernel.rs`; exec's CI set at one rank, the C3.2/C3.3/dipole gates in release pass): `LeafKernel` (L2P bit for bit the reference; P2M by 16 fixed partials, every ISA the same bits, within 2 (n + 4) u Σ\|terms\|), `tests/leaf.rs`; next the exec integration under `P2pChoice` | 1b565bbb |
| F5 | The campaign: D9 and the members' timings on Kathleen and locust; `/verify` | | |

## Goal
tetraleaf-simd's entry points written once for the three vector ISAs, and three host paths moved onto it: Batched's level call
split by rows where a level has few blocks, the diagonal form's conversions and pairs on dispatched kernels, Laplace's P2M and
L2P vectorised over a leaf's points.

## Acceptance (the roadmap's *Done when*, verbatim in substance; the full lines in `roadmap.md`)
- **CHA.12:** "every kernel bit for bit on both architectures (CI's x86_64 and arm64 jobs); D9's protocol on the three
  machines (code placement)". The M6 runs no timing (decision 3 of 2026-12-12): D9 on locust and Kathleen.
- **CH4.0f:** "the level call the pair chain bit for bit at every split and thread count; on CH6.2h's matrix at 1 × 40 and
  1 × 72 the levels of 64–5,000 boxes within 1.10 of Rotation's level time or Rotation's, the evaluation within 1.10 of the
  per-level best. It needs a row-slice entry point of `tetraleaf_simd::MatrixKernel` (Laplace's crate: constraint 1, bit for
  bit and D9 on the three machines)."
- **CH4.2d:** "the pair and the conversions' column kernel on `tetraleaf-simd`'s ISAs, bit for bit or within rounding of the
  scalar path as the crate's rules say (constraint 1); the diagonal levels' call timed against CH4.2b2's (pairs 50–80 %,
  conversions 24–49 % of its thread time)."
- **CH4.9c:** "P2M (charges and dipoles) and L2P (with gradients) kernels in `tetraleaf-simd` on the P2P's ISAs, vectorised
  over a leaf's points and sharing CH4.9a–b's design where it fits, run under `P2pChoice` (`Reference` the per-point calls,
  the trusted path); within a contract per leaf against `tetraleaf_ref::leaf` in f64 and f32; the FMM's errors within the
  C3.2 and C3.3 gates; every bit-identity check of `mpi_exec`, `invariance` and `multi_rank` (threads, overlap, ranks,
  several vectors) holding for the new kernel; Laplace's outputs on `Reference` unchanged bit for bit; on the default kernel
  new bits only with the user's sign-off (constraint 1), and the Laplace fixtures kept; the device path unchanged; D9's
  benchmarks before and after on the M6 (with the user's go-ahead), locust and Kathleen." The sign-off is taken as
  recommended (standing rule; the group's row names it); the M6 runs no timing.

## Read first
- Review 2026-11-19 L5 (checked against the tree 2026-12-18: the eleven macros `rsqrt_entry` … `waves_entries` in each of
  `arch/{neon,avx2,avx512}.rs`; normalised, they differ only in comments, the `target_feature` string, the per-ISA constants
  and AVX2's waves block 2; `arch/dipoles.rs` (CH9.0c1) already generates its entry points once from `("neon", Neon)`).
- `tetraleaf-simd/CLAUDE.md` (constraint 1's instruction-for-instruction rule, the inlining check, the codegen-unit note).
- `results/helmholtz-ch4-0.md` §4, §8 (CH4.0f); `results/helmholtz-ch6-2h.md` (the matrix); `results/helmholtz-ch4-2b2.md`
  §4 (CH4.2d's baseline thread-seconds by part); `results/helmholtz-ch4-9b2.md`, `CH4.9a2b`'s and `CH4.9b2`'s records
  (CH4.9c's shared design: batched over points, lanes, contract C = 10).
- Code: `tetraleaf-simd/src/{matrix.rs, arch/matrix.rs, arch/mod.rs}`, `tetraleaf-exec/src/helmholtz/batched.rs`,
  `driver.rs` (`Execution::blocks`), `tetraleaf-tables/src/helmholtz/diagonal/{mod.rs (gemm_acc), transfer.rs (pair)}`,
  `tetraleaf-ref/src/leaf.rs`, Laplace's `operator.rs` (`P2pChoice`, `p2m`, `l2p`).

## Changes
- **F1 CHA.12.** The eleven macros once, in a sibling module `arch/entries.rs` (as `arch/dipoles.rs`), each taking the
  `target_feature` literal, the token and the ISA's name for the docs; the per-ISA constants (`K_F32`, `DIPOLE_K`,
  `MANY_*`, `MATRIX_ROWS_*`, a new `WAVES_BLOCK`) stay in each ISA's file, read by name at the invocation as
  `HELMHOLTZ_K` is. Entry points keep their module paths and names (`tetraleaf_simd::arch::neon::p2p_f32`), so the dispatch
  and the inlining check are unchanged. No public API change.
- **F2 CH4.0f.** `MatrixKernel::accumulate_rows(n, rows, a, b, b_offsets, c, c_columns, pack)`: the rows `rows` of
  C[:, j] += A B[:, b_j], with C given as the caller's row slices (`c[c_columns[j]]` holds rows `rows` of column j), each
  element the chain of `accumulate_columns` (the body's `group` already takes NB column slices: the new entry point gives
  it row slices and a row offset into A). Per ISA two entry points (separate, fused) from F1's macro. In tetraleaf-exec,
  `helmholtz::batched`'s level call splits each block into row slices when the level has fewer blocks than threads
  (`Execution::row_blocks`: the block's columns cut at the slice boundaries in safe Rust, `split_at_mut`), each task the
  chain of every offset in order for its rows; the negation of the two-plane case per slice. The split rule (before the
  runs): S = min(⌈threads / blocks⌉, ⌊n / 32⌋) slices of whole 32-row groups (32 = the widest R W, AVX-512 f64 4 × 8; the
  last slice takes the rest), S = 1 (the old call) when blocks ≥ threads or n < 64. A tuning switch
  `HelmholtzTuning::batched_rows` (`Auto` the default, `Off` the old call), the harness's `Case::batched_rows` and
  `--batched-rows auto|off`, so the campaign compares both in one build. Laplace's `driver::m2l_block` unchanged.
  Modelled transfer: none new (host only); A is read once per slice instead of once per block: S × n² values per offset
  and block, against 2 n² × columns flops.
- **F3 CH4.2d.** Two kernels in tetraleaf-simd, bit for bit with tetraleaf-tables' scalar chains (so the diagonal form's
  outputs stay bit for bit `main`'s): `ProductKernel` (C[m × n] += A[m × k] X[k × n], row-major with leading dimensions,
  each element the chain over l ascending, product and sum rounded apart: `gemm_acc`'s, vectorised over the columns of X
  and C with A broadcast, register tiles of R rows × V vectors) and the diagonal pair (g += w · f over interleaved complex
  runs, w forward or reversed: the complex product as num-complex forms it, re = wr fr − wi fi, im = wr fi + wi fr, then the
  sums, every op IEEE-rounded apart). tetraleaf-tables gains the dependency tetraleaf-simd (acyclic: simd depends on math
  alone), and the diagonal module (`Conversions`, `DiagonalM2l::pair`) takes the ISA (`Isa::detect()` by default, the
  operator's ISA through its kernel setting); `gemm_acc` stays as the test oracle. Where `RealScalar` generics meet
  `SimdScalar`, the diagonal module's `T` takes `SimdScalar` (f32 and f64 are the only `RealScalar`s used).
- **F4 CH4.9c.** `LeafKernel` (or methods of `P2pKernel`) in tetraleaf-simd: Laplace P2M of charges and of dipoles and L2P
  with and without gradients, m vectors, lanes over a leaf's points (W points at a time, the regular solid harmonics by
  the recurrence of `tetraleaf_ref::leaf` restated per lane; P2M's lanes summed in a fixed order per coefficient, so a
  leaf's multipole depends on its points in their order alone; L2P's lanes independent). Contract per leaf against
  `tetraleaf_ref::leaf` (C = 10 u_T relative to the operator's sum of absolute terms, as CH4.9a2b's), f64 to p = 30 and f32
  to p = 8. Laplace's operator runs them under `P2pChoice`'s kernel (not `Reference`, which keeps the per-point calls).
  New bits on the default kernel (P2M's lane sums; L2P to rounding) are taken as recommended; the fixtures' tests and the
  C3.2/C3.3 gates hold; the bit-identity checks of `mpi_exec`, `invariance`, `multi_rank` hold within the new kernel.
- Conventions: none changed. Dependencies: tetraleaf-tables → tetraleaf-simd (F3). `tetraleaf-plan`: untouched.

## Tests that prove it
- **F1.** Every existing kernel test on NEON (the M6), AVX2 and AVX-512 (CI's x86_64 job: AVX-512 about half the time;
  Kathleen's `check.sbatch` simd step always), the scalar layer; and the disassembly of every entry point compared with
  `main`'s: aarch64 natively and x86_64 cross-built (`--target x86_64-apple-darwin`), at the default settings and with
  `-C codegen-units=1`, instruction for instruction (the crate's rule); every difference listed.
- **F2.** `tests/matrix.rs`: `accumulate_rows` over every row range (empty, one row, one vector, R W ± 1, the whole) and
  column subset against `accumulate_columns`, bit for bit, both modes, every ISA. tetraleaf-exec: the level call with the
  split forced at S = 1, 2, 3, 7 and at threads 1, 2, 3, 8 against the unsplit call and the pair-by-pair operator, bit for
  bit, one and two planes and Yukawa, one and several vectors (`tests/helmholtz/…` beside Batched's existing checks).
- **F3.** tetraleaf-simd: `ProductKernel` against the restated `gemm_acc` triple loop, bit for bit over m, n, k and leading
  dimensions covering the tiles and tails, every ISA; the pair against the scalar loop, both directions, every start and
  run length, f32 and f64, bit for bit. tetraleaf-tables: `diagonal.rs`, `diagonal_level.rs`, `diagonal_transfer.rs`
  unchanged and passing, and a test that the conversions and the pair on every available ISA equal the scalar ISA's bit for
  bit; `print_the_hashes` before and after (tables untouched). tetraleaf-exec's diagonal tests unchanged.
- **F4.** tetraleaf-simd: per-leaf contract tests against `tetraleaf_ref::leaf::{p2m_many, p2m_dipoles, l2p_many}` (f64 p ≤
  30, f32 p ≤ 8, leaves of 1–200 points, several vectors; vector v the one-vector call's bits; chunk invariance where it
  holds); every ISA equal to the scalar layer bit for bit (the operations are IEEE-rounded, no estimate). tetraleaf-exec:
  `mpi_exec`, `invariance`, `multi_rank` and the Laplace gates (C3.2, C3.3) on the default kernel; `Reference` outputs bit
  for bit `main`'s (a checksum test); the fixtures' tests.

## Checks
`/verify` (the Mac: fmm, clippy of the touched crates, simd's both targets, the workspace tests per the lane rule); CI's
x86_64 and arm64 simd jobs; Kathleen `check.sbatch` (AVX-512) once at the end; the CUDA suite untouched (no device change).

## Machine runs
One campaign per machine for the group (the lanes' rule), each A = `main` at the branch point, B = the branch:
- **Kathleen** (1 × 40, one `singlenode` job beside the other lanes'): D9 (`group-a-anchor.sh`'s `chr2` part, host);
  CH4.0f on CH6.2h's matrix (`--batched-rows off` and `auto`, three launches a setting, one setting a launch); CH4.2d's
  diagonal levels (W1 kD = 500 and 1000 at 10⁻⁶, `--levels`, A against B: the call by part as CH4.2b2 §4); CH4.9c's
  `scaling --kinds` at N = 10⁷, p = 3, 8, 12, 18, 1 × 40 (`Reference` against the default kernel).
- **locust** (1 × 72, after the queue in the slot ledger): the same at 1 × 72; D9 host and CUDA (`chr2`, `dense`).
Each decision's reading, fixed now: D9 per its decision-table line; CH4.0f's acceptance by the median of three launches
per setting on the levels of 64–5,000 boxes; CH4.2d reports times (no threshold); CH4.9c reports P2M + L2P's share and
the evaluation (no threshold beyond D9).

## Constraints and risks
- Constraint 1 on every member: tetraleaf-simd's existing entry points stay instruction for instruction where the crate's
  rule says, D9 within the spread; F4 adds Laplace bits by the standing rule.
- F1 is a pure move: any instruction difference is placement, checked by D9 (code placement moves host times ±5–13 %).
- F2: the split must keep every element's chain (by construction: rows are independent); the risk is the scratch's
  packing per slice (S × the packing work) on levels of small n.
- F3: the pair is bandwidth bound (CH4.2b2 §4); the kernel may gain little. Its timing is reported either way.
- F4 is the largest: a new kernel family with contracts; a Laplace default's bits change.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. CHA.12's macros in `arch/entries.rs`, a sibling of `arch/dipoles.rs`, rather than in `arch/mod.rs` (the review's place):
   the dispatch stays apart from the entry points (recommended; standing rule, 2026-12-17).
2. CH4.0f's row split by a tuning switch `Auto` (default) / `Off`, the rule above (recommended; standing rule, 2026-12-17).
3. CH4.2d: tetraleaf-tables depends on tetraleaf-simd; the diagonal form's kernels bit for bit the scalar chains, so no
   output bit moves (recommended; standing rule, 2026-12-17).
4. CH4.9c: new bits on Laplace's default kernel (P2M's lane sums, L2P's harmonics per lane), within the contract; the user's
   sign-off of constraint 1 taken as recommended (the group's row; standing rule, 2026-12-17).
5. No timed run on the M6: D9 and every timing on Kathleen and locust (the limit of 2026-12-12; not a question).
6. CH4.0f's level call by rows allocates its task list per split call (each task's row slices of the block's columns,
   `Execution::row_blocks`): the borrows of a call cannot live in the operator's scratch, and the alternative (copying
   each slice's rows into scratch and back) moves the locals twice. A few KB, on the levels with fewer blocks than
   threads only; a recorded exception to tetraleaf-exec's "no allocation in level calls", as the diagonal signature
   buffer's (recommended; standing rule, 2026-12-17).
7. CH4.0f's split applies under `BatchedRows::Auto` only where no block width is named (`m2l_block_targets` keeps its
   measurements' meaning); `Case::new` names `Off` so the earlier reports' runs repeat (recommended; standing rule,
   2026-12-17).
8. CH4.2d: the diagonal module's `Conversions` and `pair_with` take `SimdScalar` (f32 and f64, the only `RealScalar`s
   used); `Conversions::bytes` and `DiagonalM2l` stay on `RealScalar` (recommended; standing rule, 2026-12-17).
9. CH4.9c: L2P restates the reference per lane (its bits on every ISA, no new L2P bit); P2M sums into 16 fixed partials
   per coefficient so its bits are the same on every ISA, a fixed function of the points in order (recommended over
   per-ISA lane sums, which would make the bits depend on the ISA; standing rule, 2026-12-17). The contract C = 2 on
   (n + 4) u Σ|terms| (the order of n additions plus the tree's 4 levels).

## Pending runs
A = `main` 087d8095 (the branch's merge base after CHA.19), B = the branch (86837889), `tools/helmholtz/tasks/group-f-runs.sh
<A> <B> <out> build rows diagonal kinds d9`; tables `tools/helmholtz/tasks/group-f-tables.py`.
- **Kathleen** job 693809 (`singlenode`, 1 × 40, slow nodes excluded), out `/scratch/scratch/ucahtbe/fmm/runs/group-f` (job 693808 cancelled
  at its build: its rows stage named `--settings defaults`, whose diagonal form takes Batched's levels; fixed in 86837889). Decides CH4.0f's
  1 × 40 acceptance, CH4.2d's and CH4.9c's 1 × 40 times, D9 on AVX-512.
- **locust** detached PID 3029447 (launched 2026-12-18 ~15:20, `GATE=1 BACKENDS=host,cuda`), out `/data/ucahtbe/fmm/runs/group-f` (log
  `/data/ucahtbe/fmm/runs/group-f.log`); trees `/data/ucahtbe/fmm/group-f-main` and `/data/ucahtbe/fmm/tbetcke/h-group-f`. Decides the
  1 × 72 rows, D9 host and CUDA. At its end: message `fmm-solo-ch9-1d` (its 15 h CH9.1d run waits) and remove the ledger hold.
- CI on #421 (x86_64 and arm64 simd jobs: AVX2 and AVX-512 bit-identity of the new kernels).

## Open questions
None (standing rule).
