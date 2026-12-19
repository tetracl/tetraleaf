# CHA.24 Intrinsics out of line on x86

Started 2026-12-19 on `tbetcke/h-cha-24` (a solo session, `fmm-solo-cha-24`). Roadmap: "CHA.24 Intrinsics out of line on
x86. Added at CH4.9d (its record, "The cause"): a closure over the vector layer in an `#[inline(always)]` body (through
`core::array::from_fn` or `map`) inherits no target feature, and where LLVM does not inline it every intrinsic is a call; that
was L2P's cause on AVX2 and AVX-512. `tetraleaf-simd/tools/entry_points.py calls` still lists, after CH4.9d, the block set-ups
of `p2p_many` and of the Helmholtz family's P2P (charges, dipoles) on AVX2 and AVX-512 and AVX-512's `load3` (L2P with
gradients). *Done when:* each measured (per call against the kernel's work) and removed where it costs, the list empty or each
remaining entry named with its cost; Laplace's `p2p_many` under constraint 1 (its bits unchanged, D9). *Needs:* none.
*Machines:* Kathleen. Off the list." Proposal: no §10 row (a task of section HA); §2 constraint 1 (`tetraleaf-simd` is
Laplace's path).

## Goal
Remove every intrinsic call out of line from tetraleaf-simd's x86_64 entry points, measuring what each cost per call, with
Laplace's bits unchanged.

## Acceptance (the roadmap's *Done when*, verbatim)
"each measured (per call against the kernel's work) and removed where it costs, the list empty or each remaining entry named
with its cost; Laplace's `p2p_many` under constraint 1 (its bits unchanged, D9)."

## Read first
`docs/helmholtz/tasks/CH4.9d.md` ("The cause"), `tetraleaf-validate/results/helmholtz-ch4-9d.md`; `tetraleaf-simd/src/arch/p2p.rs`
(`block`, `block_many`), `src/arch/avx512.rs` (`load3`), `tetraleaf-simd/tools/entry_points.py calls`; tetraleaf-simd `CLAUDE.md`
("Inlining check", the skeleton's constraint 1 rule).

## The list on `main` (397aedc0)
`entry_points.py calls` on the x86_64 release test binaries (`--target x86_64-apple-darwin`): 26 functions, all `core`'s
`try_from_fn` or `try_map` monomorphised for one closure of the layer, each called once per block of target vectors (never in
a source loop):
- `block_many` (`p2p_many`'s block, Laplace): the targets' `load3`, the potentials' and gradients' loads, KB = 1, 2, 4 and
  VG = 4, 8; entry points `p2p_many_f32`, `_f64` and their `_gradient`, AVX2 and AVX-512.
- `block` (the skeleton's block) for several planes: the targets' `load3` at OP = 2 (KB = 1); entry points every
  `p2p_helmholtz_*` and `p2p_helmholtz_dipoles_*`, AVX2 and AVX-512.
- AVX-512's `load3` (`lanes.map`) in `leaf_l2p_f32_gradient` and `leaf_l2p_f64_gradient`.
NEON has none (its intrinsics are aarch64's baseline).

## Changes
As planned at the start, superseded by the runs (the final change is under "Members and checkpoints", 07c7ceef: only AVX-512's
`p2p_many` set-up, as `block_many_avx512`, and AVX-512's `load3`):
- `tetraleaf-simd/src/arch/p2p.rs`: `block_many`'s set-up in loops over zero-initialised arrays (the same loads, so the same
  bits); `block` for several planes (QP > 1 or OP > 1, the Helmholtz family) the same, its source loop and stores moved into
  `sources_and_store` (`#[inline(always)]`), which the one-plane path calls after CH2.4b's set-up, kept as it was. Measured
  before the plan was written (the disassembly, below): the loop form for one plane changed NEON's and AVX2's Laplace `p2p_*`
  entry points (register allocation, NEON `p2p_f32` 233 → 262 instructions), the kept set-up leaves them `main`'s.
- `tetraleaf-simd/src/arch/avx512.rs`: `load3` (f32, f64) by three loads, not `lanes.map`.
- `tetraleaf-simd/CLAUDE.md`: the rule's last sentence (the list after CHA.24), the one-plane exception.
- `tetraleaf-validate/examples/p2p_blocks.rs` (new, MPI-free): the P2P kinds whose entry points change, one thread, per ISA,
  f32 and f64, φ and φ with ∇φ, `--targets` (default 64) against `--sources` (default 8, 64, 1728: the set-up's share from
  largest to an FMM leaf's 27 × 64), ns per call and per pair, and a hash of every output bit (FNV-1a over the bits), so two
  builds' bits compare row by row. Not run by `run-examples` (it times).
- `tools/helmholtz/tasks/cha-24-runs.sh`, `cha-24-tables.py` (imports `common.py`): the runs and their tables.
- No public API, convention, dependency or `tetraleaf-plan` change. Data movement: none (the same loads and stores).

## Tests that prove it
- Bits: `tests/p2p/` as it is (`many.rs`: `evaluate_many` against `evaluate` bit for bit per vector, every ISA; the Helmholtz
  family's identities at k = 0 and k = iκ; `src/arch/tests.rs` every K and group against `p2p_body`) on the M6 (scalar, NEON)
  and on Kathleen (AVX2, AVX-512, `--include-ignored`); `p2p_blocks`' hashes A against B on Kathleen for every row and ISA
  (equal), and `laplace_leaf`'s L2P bit check (AVX-512 `load3`).
- The disassembly: `entry_points.py calls` on the branch's x86_64 binaries lists nothing; `dump`/`diff` of `main` and the branch,
  aarch64 and x86_64, default settings and one codegen unit: which entry points differ (expected: `p2p_many_*`,
  `p2p_helmholtz*`, `p2p_yukawa_dipoles_*`, AVX-512's `leaf_l2p_*_gradient`, and AVX-512's Laplace f64 `p2p_f64*` and
  `p2p_dipoles_f64*` by register renaming through `load3`; every other Laplace entry point identical).

## Checks
`/verify` (tetraleaf-simd: CI's simd checks, the cross-target Clippy; tetraleaf-validate: Clippy and tests); on Kathleen
`cargo test -p tetraleaf-simd --release -- --include-ignored` (AVX2, AVX-512).

## Machine runs
Kathleen, one `singlenode` job (Xeon Gold 6248, AVX-512), `tools/helmholtz/tasks/cha-24-runs.sh <A> <B> <out> build blocks
leaf d9 tests`, A = `main` 397aedc0 (the example copied in; public API only), B = the branch; release, BLAS threads 1:
- `blocks` (the cost per call): `p2p_blocks`, one thread pinned, A and B, three launches a side (A B B A A B).
- `leaf`: CH4.9d's `laplace_leaf --ps 3,8,12,18`, A and B, three launches a side (AVX-512's `load3` in L2P).
- `d9` (constraint 1, Laplace's FMM): `scaling --dist cube --n 1000000 --precision f64 --p 6 --threads 40 --kinds --evals 3`
  at `--rhs 1` (AVX-512's `p2p_f64_gradient` renamed) and `--rhs 4` (`p2p_many_f64_gradient`), and `--precision f32 --rhs 4`,
  five launches a side A B B A A B B A A B.
- `tests`: `cargo test -p tetraleaf-simd --release -- --include-ignored` on B.

locust (NEON: Laplace's `p2p_*` identical; `p2p_many` changed by the set-up's loop form): `d9` at `--rhs 4`, f64 and f32, five
launches a side, and `blocks` at `--isa neon` (A and B, three a side), detached, after the ledger.

Reading, fixed before the runs:
- **Measured per call against the kernel's work**: per ISA and row, (A − B) ns per call is the out-of-line set-up's cost, and
  ÷ B's ns per call at 1728 sources (an FMM leaf's near field) its share of the kernel's work; the medians of three launches.
- **Removed where it costs**: every entry removed (the list empty) unless B is slower than A beyond the launches' spread on a
  row at 1728 sources, which would keep that entry's `main` form and name its cost.
- **D9**: one-sided, B's evaluation (median of the slowest rank's ms per launch, then the median of five launches) not slower
  than A's by more than A's spread (max − min of five medians); a failing row repeated once (D9's amendment). Bits: the hashes
  equal on every row (`blocks`), `laplace_leaf`'s check, `scaling`'s errors where printed equal.

## Constraints and risks
Constraint 1: `p2p_many` (Laplace's several vectors) changes code, not bits (the same loads); `evaluate`'s NEON and AVX2 entry
points stay `main`'s; AVX-512's f64 `p2p_f64*` and `p2p_dipoles_f64*` rename registers through `load3` (D9's `--rhs 1` row on
Kathleen); L2P's gradient on AVX-512 changes code, not bits. Risk: LLVM's register allocation in a changed set-up spills in
a source loop; the timings show it (the loop counts in the record).

## Members and checkpoints
- 3d4b0198 plan; fa605878 the set-ups and `load3` in loops for every ISA (x86_64 `calls`: 0); 97a774c2 `p2p_blocks`, the runs
  script; then the tables script and the crate rule.
- locust (B = 97a774c2): the loop form cost NEON's `p2p_many` with gradients 14–18 % per call at every size (source loops
  310 → 360 instructions) and failed D9 at `--rhs 4` (+4.7 %, +6.0 %). 4bf52767: the loop form on AVX2 and AVX-512 only; locust
  rerun: D9 passes (0.997×, 0.999×).
- Kathleen job 694019 (B = 97a774c2): the loop form slowed the Helmholtz family's gradients up to 16 % at 64 and 1,728 sources
  on AVX2 and AVX-512 and AVX2's `p2p_many` 2.0–4.5 % at 1,728 (beyond A's spread), and sped AVX-512's `p2p_many` at every
  size; D9 passes (0.929–0.984×); L2P with gradients on AVX-512 0.91–1.00×; 256 simd tests pass. Two forms tried on the
  disassembly (the gradients alone in loops; `black_box` after the set-up) kept the source loops' changes.
- 07c7ceef: `block` `main`'s again; `block_many` `main`'s with an early return into `block_many_avx512` (the loop set-up);
  NEON and AVX2 entry points `main`'s instruction for instruction; `calls` lists 14 functions (AVX2 `p2p_many`, the Helmholtz
  family's P2P with gradients on AVX2 and AVX-512).

## Pending runs
None. Done: Kathleen jobs 694019 (node-c11a-008, 26 min: build, tests, blocks, leaf, d9; B = 97a774c2) and 694020
(node-c11a-008, 9 min: `ISA=avx512` build, tests, blocks; B = 07c7ceef); locust two runs (B = 97a774c2, then 4bf52767: blocks
`--isa neon`, d9 `--rhs 4`). Raw outputs `~/projects/fmm-archive/kathleen/runs/cha-24-k1/`, `…/cha-24-k2/`,
`~/projects/fmm-archive/locust/runs/cha-24-loops/`, `…/cha-24-final/`. Report `tetraleaf-validate/results/helmholtz-cha-24.md`.

## Results
- Kathleen 694020 (the final code): AVX-512's `p2p_many` 0.55–1.34× faster per call at 8 sources, 0.09–0.27× at 64,
  0.006–0.042× at 1,728; the Helmholtz f64 entry points changed through `load3` alone within the noise that `main`'s identical
  f32 entry points show (−0.071 to +0.012 at 8 sources); 256 tests; every row's bits equal.
- D9: Kathleen passes (f32 `--rhs 4` 0.929×, f64 `--rhs 4` 0.972×, f64 `--rhs 1` 0.984×); locust passes on the final NEON code.

## Open questions
None (standing rule, 2026-12-17).

## Decisions taken as recommended (standing rule, 2026-12-17)
0. By the plan's reading (fixed before the runs) the loop form stays only where it costs nothing at 1,728 sources: `p2p_many`
   on AVX-512 and AVX-512's `load3`; `p2p_many` on AVX2 and the Helmholtz family's set-ups on AVX2 and AVX-512 keep `main`'s
   closures, each named with its cost in the report §2; NEON keeps `main`'s code (nothing out of line there; the loop form cost
   it 14–18 %). The list is not empty: 14 functions remain, named (recommended; standing rule, 2026-12-17; the measured option,
   replacing the plan's expectation of an empty list).
1. Laplace's one-plane `block` keeps its set-up (`main`'s code on NEON and AVX2) rather than the loop form for every plane
   count: the list did not name it (LLVM inlines it) and the loop form changed Laplace's `evaluate` entry points
   (recommended; standing rule, 2026-12-17).
2. AVX-512's `load3` by three loads although it renames registers in Laplace's AVX-512 f64 `p2p_f64*` and `p2p_dipoles_f64*`
   (not a source-loop change; D9's `--rhs 1` row on Kathleen), to empty the list (recommended; standing rule, 2026-12-17).
3. The other closures over the layer that LLVM inlines (the skeleton's per-source charges, `broadcast`'s `map`, the matrix,
   diagonal and wave kernels' register blocks) are left: not on the list, and changing them changes Laplace's code for no
   measured gain (recommended; standing rule, 2026-12-17).
