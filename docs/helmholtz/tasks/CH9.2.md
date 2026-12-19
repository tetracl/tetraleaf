# CH9.2 Several charge vectors per call

Started 2026-12-19 on `tbetcke/h-ch9-2a` (`/next-task CH9.2`, a solo session `fmm-solo-ch9-2` off the lanes, started by
`fmm-8a` at the user's request). Roadmap: CH9.2's line (added at CH9.1d1, off the list). Proposal: none (no §10 row: a
§10 row for several vectors, beside CH9.1's interface rows, is a question for the next gate, as the line says); §2
(constraints 1, 2, 9).

## Goal
One evaluation of m charge vectors costs well under m evaluations of one: the P2P and the Rotation (RCR) levels take the
vectors of a call together, with every vector's output the one-vector call's bits.

## Acceptance (the roadmap's *Done when*, verbatim)
The P2P and the RCR levels take the vectors of a call together (one pass over the sources and the pairs per call, the
vectors innermost), or the report says why not; the `v8-*` rows of `ch9-1-matrix.txt` rerun on Kathleen and locust;
outputs bit for bit per vector against one vector's call (constraint 2).

## The evidence (CH9.1d1, `tetraleaf-validate/results/helmholtz-ch9-1d.md` §2)
`v8-w3-100` at 10⁻³ (Kathleen 4 × 10): our evaluation with 8 vectors 7.7× one vector's (FMM3D's vectorised call 2.5×);
P2P 11.3 s against FMM3D's 5.5 s, RCR's levels 4 and 5 (p 11, 8) 1.9 and 9.3 s against FMM3D's waves 0.2 and 0.9 s.

What the code does now:
- **P2P** (`tetraleaf-exec/src/helmholtz/operator.rs`, `p2p_charges`, `p2p_yukawa`): one `evaluate_helmholtz` per vector
  (complex path), one `evaluate_yukawa` per real column (Yukawa): e^{ikr}, e^{−Im(k) r}, ρ and r are formed m times per
  pair, and for m > 1 the charges are copied out of the chunk per vector.
- **RCR** (`tetraleaf-tables/src/helmholtz.rs`, `translate`, under M2L, M2M, L2L and the pair contributions): one call per
  pair already takes every vector, but runs the three steps vector after vector and plane after plane; each output value
  is a serial chain of dependent adds (`sum = sum + e x`), so a vector's step waits on the add's latency term after term,
  and the blocks and the coaxial rows are read m times.

## The split (decision 1, taken as recommended; standing rule, 2026-12-17)
- **CH9.2a The RCR translations by columns** (`tbetcke/h-ch9-2a`, tetraleaf-tables and the operator's scratch): for
  m > 1, `translate` runs each step once per pair over the m · planes columns, the columns innermost (a column-major
  scratch `[index][column]`): every matrix entry read once, each column's chain the one-vector chain, the column loop
  independent chains that LLVM may vectorise. Small, no `tetraleaf-simd`, no Laplace path.
- **CH9.2b The P2P of several vectors** (`tbetcke/h-ch9-2b`, after CH9.2a merges: tetraleaf-simd and the operator): new
  kernels `P2pKernel::evaluate_helmholtz_many` and `evaluate_yukawa_many` on the pattern of Laplace's `evaluate_many`
  (Phase 6 T5): per source and target vector the pair's charge-free values (ρ, r, θ, sin, cos, E, f, ρ²) formed once and
  shared by a group of vectors held in registers, each vector then the one-vector pair kernel's remaining steps, operation
  for operation. Then the `v8-*` reruns on Kathleen and locust (one campaign per machine) and the report.
- Recommended over one PR: the RCR change is small and self-contained and its bits checkable alone; the P2P kernels touch
  `tetraleaf-simd` (entry points per ISA, the inlining and entry-point checks of its `CLAUDE.md`); the reruns measure
  both. Alternative: one PR (larger review, the RCR change waits on the kernels).

## CH9.2a: Changes
- `tetraleaf-tables/src/helmholtz.rs`:
  - `HelmholtzScratch` gains three column buffers (empty from `scratch()`); `HelmholtzTables::scratch_for(vectors)` (new,
    public) sizes them for groups of up to `COLUMN_VECTORS` = 8 vectors at p_max: 3 · (p_max + 1)² · 2 · min(m, 8) values.
  - `translate` for `vectors` > 1 with column buffers: per group of up to 8 vectors, (1) gather each vector's planes into
    `[index][column]` and rotate by z (the phase recurrence formed once per order, the same values), (2) the transposed
    y-blocks, (3) the coaxial step, (4) the y-blocks back and z by φ, (5) add or store into each vector's output. Each
    value of each column takes exactly the operations of the per-vector form in the same order (sums start at zero and add
    term by term; the complex product as num-complex's `Mul`, re·c_r − im·c_i and re·c_i + im·c_r, with c_i = 0 for one
    input plane as now). Without column buffers, or for m = 1, the per-vector form, unchanged: the trusted path.
  - No convention, layout or table changes; `m2l`, `m2l_contribution`, `m2m`, `l2l` unchanged in signature.
- `tetraleaf-exec/src/helmholtz/operator.rs`: the operator's per-thread scratch from `scratch_for(m)`.
- Modelled work per pair at p = 8, m = 8, two planes: the same flops as now (the steps are linear in the columns); the
  blocks and coaxial rows read once per pair instead of 16 times, the 16 chains independent. Memory per thread: at
  p_max = 11, 3 · 144 · 16 · 8 B = 55 KB; at p_max = 131 (W1 at kD = 500), 6.7 MB, only when m > 1.

## CH9.2a: Tests that prove it
- `tetraleaf-tables/tests/helmholtz/` (new `columns.rs`, in the existing test target): for real k, complex k and Yukawa
  tables, one and two input planes, m ∈ {2, 3, 8, 11} (a group, a group with a remainder): `m2l`, `m2l_contribution`,
  `m2m` and `l2l` with `scratch_for(m)` against each vector's call with `scratch()`, bit for bit, on random expansions
  (including the degrees q_l > p_l of `with_m2l_degrees`).
- tetraleaf-exec: the existing `check_vectors` (each vector of an m-vector FMM the one-vector FMM's bits) and
  `check_one_rank` at 2 and 4 ranks; `check_rcr_split` (by boxes and by pairs the same bits) with vectors.
- `print_the_hashes` (tables' bits) unchanged: no table changes.

## CH9.2a: Checks
`/verify` (the M6: fmt, Clippy workspace, docs, `cargo test --workspace` at opt-level 1, the Helmholtz MPI executables at 2
and 4 ranks, `repo-checks.py`). Laplace: not touched (tetraleaf-tables' Laplace modules and `rotation` unchanged; the
Helmholtz `translate` alone).

## CH9.2a: Machine runs
Kathleen, `singlenode`, 4 × 10 as CH9.1d1: `v8-w3-100` at 10⁻³ with `--vectors 8` and with one vector, `main` and the
branch, three launches each, one setting per launch, "Levels" (the RCR levels 4 and 5). Decides nothing (no default): it
reports the gain. **Reading, fixed before the runs**: the RCR levels' time per vector at m = 8 against m = 1's, medians.

## CH9.2b: Changes (planned in detail when CH9.2a merges)
- `tetraleaf-simd`: `evaluate_helmholtz_many(k, sources, charges, m, targets, potential, gradient)` (charges point-major,
  m · c per source, the leaf chunk's order; outputs vector after vector, each two planes: the chunk's layout) and
  `evaluate_yukawa_many(kappa, …, columns, …)` (one plane per column); a `many` body over the skeleton's blocks with the
  Helmholtz and Yukawa pair kernels split into their shared part and their per-charge part (the existing `pair` the two in
  turn, so the one-vector entry points keep their code); groups per ISA by registers (`HELMHOLTZ_VG*`, measured);
  m = 1 runs the one-vector kernel; scalar: per vector. Entry points in `arch/entries.rs`.
- Tests: every vector of `*_many` the one-vector call's bits on every ISA, every group size and remainder (`tests/p2p/`),
  the source-loop inspection and `entry_points.py` diffs of the existing entry points (instruction for instruction).
- `tetraleaf-exec`: `p2p_charges` and `p2p_yukawa` call the many kernels (no copies); `check_vectors` bit for bit.
- Laplace: `p2p_skeleton`, `Laplace`, `p2p_many_body` untouched; the entry-point diff shows Laplace's unchanged.

## CH9.2b: Machine runs
The `v8-*` rows (`v8-w1-100`, `v8-w1-500`, `v8-w3-100`) of `ch9-1-matrix.txt` by `ch9-1-runs.sh` stage `ours` (and the
trace of `v8-w3-100`) on Kathleen (4 × 10, 1 × 40, the rows' splits) and locust (4 × 18), against CH9.1d1's FMM3D times
(FMM3D unchanged; its stored times reused, `time-eps.txt`). Reading: ours ÷ FMM3D per row as CH9.1d1's tables, and our
m = 8 evaluation ÷ m = 1's.

## Constraints and risks
- Constraint 2 (determinism): every vector the one-vector call's bits, by construction and by the tests above; the column
  form at every group size.
- Constraint 1 (Laplace): CH9.2a touches no Laplace code. CH9.2b adds entry points to `tetraleaf-simd`; Laplace's entry
  points must stay instruction for instruction (`entry_points.py`), or D9.
- Constraint 9: nothing reads the machine but the group sizes (register counts per ISA), which change no bit.
- Risk: the column form slower at small m or small p (gather and scatter): measured in the Kathleen run; m = 1 keeps the
  per-vector form.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. The split a/b (above).
2. CH9.2a's column form for every m > 1 (not only m ≥ 4): one rule; the run reports m = 8.
3. Groups of at most 8 vectors in the column scratch: bounds the scratch (6.7 MB at p_max = 131) and covers the matrix's
   m = 8 in one group.
4. No §10 row now: the question goes to the next gate, as the roadmap line says.

## Members
- CH9.2a: done, merged as #436 (965bf7ad); report §1.
- CH9.2b: done on `tbetcke/h-ch9-2b` (from CH9.2a's branch, `main` merged in after #436): the kernels (9f754950), docs
  (d38760c9), the runs script's stages `groups`, `v8`, `one` (5a4e73d9, a6520395, 1726a2ba), groups of 8 (56a5b2f6), the review's
  fixes (27f3295a); report §2–§5.

## CH9.2b as done (beside its plan above)
- Groups: the plan's 4 and 2 were a guess; `p2p_blocks` measured (4, 2), (8, 4), (8, 8) on AVX2, AVX-512 (Kathleen 694098)
  and NEON (locust) and 8 with and without gradients won everywhere (report §2), taken on the measurement.
- The review (one subagent pass, the branch at 1726a2ba): nothing blocking in the code; fixed real charges at damped k in
  the every-K/VG test, panic tests of the new API, `p2p_blocks`' random stream (the earlier kinds' bits as before), the
  `groups` stage's restore on exit and its table, the stale docs, a dead `allow`; the m = 1 rows rerun on the same build
  (`one`) so that "8 ÷ 1" compares one build; left: the AVX2 block set-up's `bzero` (once per block, named in the report).
- The reruns found the waves (and the diagonal form) still one vector at a time: CH9.3.

## Pending runs
None: Kathleen 694093 (levels), 694096 (tetraleaf-simd tests), 694098 (groups), 694099 (v8), 694100 (one); locust's
groups, v8 and one stages; all fetched to `~/projects/fmm-archive/{kathleen,locust}/runs/ch9-2/`.

## Open questions
None.
