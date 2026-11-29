# CH2.3a The pruning rule and its level calls

Started 2026-11-29 on `tbetcke/h-ch2-3a`. Roadmap: "CH2.3a The pruning rule and its level calls"
(CH2.3 split into CH2.3a–d on 2026-11-29 by `/next-task`'s size rule). Proposal: §10 CH2.3 (its
pruning items); §5.5 "Pruning", §6.3 (a pruned level's calls), §2 constraints 2 and 9, §9 item 7.

## Goal

Yukawa's FMM can prune the coarse levels whose far field the kernel's decay makes negligible: an
opt-in setting with θ_D named, the levels from κ, the widths and ε, and on those levels no M2L, P2L
or M2P work, no M2M or L2L into or out of them, and zero buffers.

## Acceptance (proposal §10, verbatim)

CH2.3: "relative error within target for κ D from 10⁻² to 10³; on pruned levels V, W and X lists
empty and buffers zeroed; the same levels pruned on every rank of a two-rank run; θ_D set".

CH2.3a takes the second and third items (the roadmap's *Done when*): on pruned levels the V, W
and X calls do nothing and the multipoles and locals are zero after an evaluation; the same levels
pruned on every rank at 2 and 4 ranks, the one-rank FMM bit for bit; within ε of the direct sum;
off, and on with nothing pruned, bit for bit the setting off; real and complex k unchanged. The
first item and θ_D are CH2.3c's and CH2.3d's.

## Read first

- Proposal §5.5 ("Pruning"), §5.6 (complex k: CH5.1), §6.3 (a pruned level's calls; "the plan is
  unchanged").
- `tetraleaf-plan/src/operator.rs`: the batch levels (M2M at the parents' level, L2L at the
  children's, P2L and M2P at the targets' level) and the call order.
- `tetraleaf-exec/src/helmholtz/operator.rs`: `FmmOperator` and `PairOperator` for
  `HelmholtzOperator`, `select_tables` (the RCR M2L tables only where read, CH2.2b1).
- `tetraleaf-exec/src/helmholtz/fmm.rs`: the builder's steps, `leaves_by_level`.
- `tetraleaf-exec/tests/helmholtz_fmm.rs`: `yukawa_scenarios`, `check_yukawa`, `check_one_rank`.

## Changes

`tetraleaf-exec` only (the Helmholtz modules; no `driver.rs`, `pipeline.rs`, Laplace operator,
`tetraleaf-plan` or `tetraleaf-octree` change).

- `helmholtz::pruning` (new, MPI-free): `Pruning` (`Off`, the default; `Threshold(θ_D)`, finite and
  positive) and `pruned_levels(k, domain, ε, θ_D, leaf_level) -> usize`, the number n of levels
  0..n pruned: level l < `leaf_level` with e^{−κ (w_l − w_leaf)} w_leaf / w_l ≤ θ_D ε, w_l = 2 r_l
  the box width in k's units and w_leaf the width of `leaf_level`, the coarsest level holding an
  occupied leaf. The test is monotone in w_l, so the pruned levels are 0..n. Nonzero only for
  Yukawa (κ = Im k). A pruned level then holds no occupied leaf, so P2M, L2P and the leaves' own
  lists of a pruned level hold no point.

  w_leaf: proposal §5.5 says "the kernel at a leaf width". The coarsest occupied leaf is the
  conservative reading: a target in a leaf of width w has near sources as far as about w, and its
  far field on level l ≥ that leaf's is at least w_l away, so the ratio is the kernel's at w_l over
  its at w. A deeper leaf's width would prune levels that hold occupied leaves, whose targets' near
  field may be as small as their far field (a sparse region). CH2.3c calibrates θ_D on this reading.
- `HelmholtzFmmBuilder::pruning(Pruning)`; `HelmholtzFmmError::Pruning` for θ_D not finite and
  positive (agreed in step 1's settings check). The build agrees the coarsest occupied leaf level
  over the ranks (one all-reduce min, after the routes: every local leaf's sources and targets) and
  passes n to the operator. `HelmholtzFmm::{pruning, pruned_levels}` report it. Without a tolerance
  (named degrees) nothing is pruned.
- `HelmholtzOperator::{with_pruned_levels, pruned_levels}`: levels 0..n pruned (an `unbuilt`
  setting, before `build_tables`). `FmmOperator`: on a pruned level `m2l`, `p2l` and `m2p` return
  before any work or clock; `m2m` of a pruned parent level returns; `l2l` from a pruned parent level
  returns (the parent's locals are zero). `PairOperator` the same per pair, from the keys' levels
  (`pair_calls` stays bit for bit the level calls). `select_tables`: no RCR M2L tables or blocks on
  a pruned level (CH2.2b1's `read`), and Dense's levels chosen without the pruned ones where the
  budget is spent from the finest up.
- No convention change; no dependency; no report (no machine run).

## Tests that prove it

Unit (`tetraleaf-exec/tests/helmholtz/pruning.rs`, no MPI):
- `pruned_levels` against the closed form by hand at two κ, ε and θ_D; monotone in κ and in θ_D ε;
  0 for real and complex k, for θ_D small enough, and at `leaf_level` ≤ the first candidate; never
  `leaf_level` or beyond.
- `Pruning` refuses 0, negative, NaN and ∞.
- The pair bodies on a Yukawa operator with levels 0–2 pruned: M2L, M2M and L2L, and (after the
  self-review) P2M, L2P, P2L and M2P, add nothing on a pruned level and give the unpruned
  operator's bits elsewhere; no M2L table on a pruned level under Rotation and Dense. Both tests
  fail with the skips disabled (checked by hand).

FMM (`tetraleaf-exec/tests/helmholtz_fmm.rs`, `check_pruning`, at 1, 2 and 4 ranks in CI's MPI list):
- Three Yukawa scenarios whose coarse levels prune at θ_D = 1: the uniform cube with its leaves on
  level 3 at κD = 300, 10⁻⁶ (levels 0–2 pruned, their far field e^{−37.5} below the kernel at the
  leaf width) and at κD = 100, 10⁻³ with separate targets (pruned at 1.9·10⁻⁶, so level 2's V pairs
  are a measurable part of the output); and the cube with a dense blob in the first level-3 box
  (8,000 points), whose rank holding the blob has only deeper leaves, so that the ranks' own
  coarsest occupied levels differ from the agreed one (asserted over the scenarios on several
  ranks). The plan's first version named Yukawa's clusters for leaves on several levels; the blob
  replaced them after the self-review, since on the clusters every rank's coarsest leaf could agree
  and the all-reduce would go untested.
  - `pruned_levels` as `pruned_levels` predicts from the agreed leaf level, the same on every rank
    (agreed before any rank asserts), more than 2 (so a level with V pairs is pruned);
  - on pruned levels: every multipole and local of the evaluator's stores zero (some nonzero without
    pruning), and the M2L, P2L, M2P, P2M, M2M, L2L and L2P level calls not timed (`m2l_times`,
    `kind_times` exactly zero there), nor the L2L out of the last pruned level, while some unpruned
    level's M2L is timed;
  - against the direct sum within the scenario's bound; the distance to the unpruned output printed;
  - 2 threads and `pair_calls` bit for bit; on P ranks the one-rank FMM of the same setting bit for
    bit.
- `Pruning::Off` named, and θ_D small enough that nothing prunes, bit for bit the default's output;
  a real-k and a complex-k scenario with θ_D named: nothing pruned, bit for bit the setting off.
- `check_errors`: θ_D refused on every rank.

## Checks

`/verify` (fmt, Clippy default and workspace, also on stable; tests at opt-level 1; docs; the MPI
list at 2 and 4 ranks; the debug run of `helmholtz_fmm` timed against `main`'s).

## Machine runs

None. CH2.3c measures θ_D and the time on Kathleen.

## Constraints and risks

- Constraint 1: no Laplace path changes (only `helmholtz::*` of `tetraleaf-exec`).
- Constraints 2 and 9: n from k, the domain, ε, θ_D and the global tree (the coarsest occupied leaf
  level, agreed); every rank prunes the same levels, and the skipped calls are whole level calls, so
  thread and rank invariance hold.
- Buffers: the evaluator zeroes the stores at `reset`; no call writes a pruned level, so they stay
  zero. The exchanges still move them (the plan is unchanged; CH2.3c's Also).
- Risk: an L2L or M2M skipped where the other side is unpruned (the boundary level) must still be a
  zero contribution: the parent of an unpruned level's L2L is pruned, so its locals are zero; an
  M2M into a pruned level is never read. The FMM test's zero buffers and the one-rank bits cover it.

## Pending runs

None.

## Open questions

None.
