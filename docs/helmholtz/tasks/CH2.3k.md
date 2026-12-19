# CH2.3k CH2.3i's factor on volume trees, and complex k on sparse trees

Started 2026-12-19 on `tbetcke/h-ch2-3k` (a solo session, `fmm-solo-ch2-3k`, the M6 and Kathleen). Roadmap: "CH2.3k
CH2.3i's factor on volume trees, and complex k on sparse trees" (H2, off the list; CH2.3i's follow-up). Proposal: no §10 row
of its own (a follow-up of §10 CH2.3, "Pruning rule and calibration of p_l", as CH2.3i); §2 constraints 1, 2, 9; §3.5 (the
degree rule, its terms, amended at CH2.3i), §5.5 (Yukawa), §9.1 (ε and the box bound).

## Goal
Keep CH2.3i's factor on sparse surface trees but not on sparse volume trees, which pay 1.33–1.64× for nothing, and show
complex k's term on sparse W1 trees within target or mend it.

## Acceptance (roadmap *Done when*, verbatim; no §10 row)
A global count that separates them (the occupied boxes' growth by level) read by the factor, or the cost stated as kept;
complex k's sparse W1 trees run, within target or mended.

## Read first
- `docs/helmholtz/tasks/CH2.3i.md`, `tetraleaf-validate/results/helmholtz-ch2-3i.md` (§4 the verification, §6 the cost, §7 not
  covered); Kathleen 694016's outputs `~/projects/fmm-archive/kathleen/ch2-3i/k1/` (`verify-*`, `before-*`).
- `tetraleaf-exec/src/helmholtz/degree.rs` (`SparseLeaves`, `DegreeRule::for_leaves`, `ComplexTerm`, `CH2_3H_COMPLEX`);
  `fmm/build.rs` (`mean_source_points`, `levels`); `tetraleaf-plan/src/index.rs` (`LeafNumbering`: local leaves grouped by level,
  each level's keys ascending).
- `tetraleaf-validate/results/helmholtz-group-d.md` §4 (complex k's term without the ramp, A23: ∇φ ≤ 0.75 ε, box ≤ 62 ε on
  CH5.4b2's ends and CH5.1b's grid at 16 points per leaf and the default leaves).

## The volume test
n̄ does not tell a surface from a volume: W1@2 has n̄ = 1.31, W3@2 1.22. The scale that does is above the leaves, where the
boxes are well filled: there the occupied boxes multiply by about 2^d per level, d = 2 on a surface, 3 in a volume.
- **The count.** M_l, the occupied boxes of level l (boxes whose subtree holds a source point), for every level; S_l, the source
  points in the leaves of level ≥ l. Each rank sorts its occupied local leaves by key and counts the distinct ancestors on each
  level; a box that spans ranks is counted by the first (the ranks hold consecutive key ranges, so a rank's first ancestor
  on a level equals the last of an earlier rank only for that box: an exclusive max-scan of each level's last ancestor + 1).
  One scan and one all-reduce of integers, on every rank, whatever the settings: the counts are the tree's, the same on any
  number of ranks (constraints 2, 9; the test asserts them at 1, 2, 4 ranks).
- **The growth.** g = M_l / M_{l−1} at l, the deepest level whose occupied boxes hold at least n_g = 4 source points on
  average (S_l / M_l ≥ 4: an empty box there is a sampling accident, e^{−4} ≈ 2 %), l ≥ 3; none if no such level. Above level 3
  a body that spans the cube fills nearly every box (a sphere 56 of level 2's 64), so a small surface would read as a volume
  there (the self-review's finding 1): a tree too small to fill level 3 has no growth and keeps the factor.
- **The rule.** The factor applies unless g ≥ g_c: a tree read as a volume keeps CH2.3i's rule before (`CH2_3H`), a surface or
  a tree without a growth keeps CH2.3i's factor. g_c = 6 (d ≈ 2.58), read from the census below before any accuracy run: it must
  lie between every surface tree's g and every volume tree's.

## Options (taken as recommended under the standing rule, 2026-12-17)
1. **(recommended)** The volume test above, read by `SparseLeaves` (a field `volume_growth: Option<f64>`, g_c), so W3's sparse
   trees keep their degrees before CH2.3i and W1's keep CH2.3i's; one exact count, no new constant beyond g_c.
2. The cost stated as kept (no code). Not recommended: 1.33–1.64× on sparse volume trees for nothing.
3. The leaves' occupied volume Σ 8^{−l} alone (no scan): its reading depends on the depth and the body's size (a small sphere
  reads as a volume). Rejected.

## Changes
- `tetraleaf-exec/src/helmholtz/degree.rs`: `SparseLeaves::volume_growth`; `TreeShape { mean_points, growth }` (the build's
  counts); `DegreeRule::for_leaves(TreeShape)`; `CH2_3K_SPARSE` (n_c 3.3, β 2.5, g_c 6) in `CALIBRATED`; `CH2_3I_SPARSE` keeps
  `None` and `DegreeRule::CH2_3I` names CH2.3i's default for the records' runs. `rules.rs` re-exports.
- `fmm/build.rs`: `tree_shape` (the count above), read in `levels`; the report gets the counts (`HelmholtzReport::tree_shape`,
  doc-hidden) so the harness prints it.
- `tetraleaf-validate`: `--rule ch2-3i`; `--sparse-leaves n,β[,g]|off`; `helmholtz_accuracy`'s "Leaves" table a last column
  "growth"; `Case::defaults` unchanged (the library's).
- Complex k: none unless the runs below miss; then the factor on the complex term too (its scale × the same factor), with the
  volume test, and its verification on the same set.
- Proposal §3.5 amended inline and Appendix A; roadmap ticked; progress entry. No CONVENTIONS change; Laplace untouched; no
  dependency; no `tetraleaf-plan` change (the leaf numbering's public getters only).
- Data movement: one exclusive scan and one all-reduce of 2 × nlevels u64 per build; nothing per evaluation.

## Tests that prove it
- Unit (`tests/helmholtz/degree.rs`): the factor applies at g < g_c and without a growth, not at g ≥ g_c; `for_leaves` of a volume
  tree is `CH2_3H`, of a surface CH2.3i's; the named rules' fields.
- FMM (`helmholtz_yukawa`, `check_sparse_leaves` extended): a sparse sphere's growth below g_c and its degrees CH2.3i's; a sparse
  cube's growth ≥ g_c and its output bit for bit the rule `CH2_3H`'s; the counts and the growth the same at 1, 2 and 4 ranks; 2
  ranks bit for bit the one-rank FMM (the existing `check_one_rank`).

## Checks
`/verify`: fmt, Clippy (default, workspace), docs, `cargo test --workspace` at opt-level 1 on the M6, the Helmholtz MPI
executables at 2 and 4 ranks, `repo-checks.py`, the tables script's `selftest`.

## Machine runs
- Kathleen (accuracy, one campaign, 1 × 40): `ch2-3k-runs.sh complex` on `main`'s build first (complex k has no factor, so the
  branch changes nothing there): W1 at 10⁵ with 2 and 4 points per leaf, the constant density, 35 (Re kD, Im kD) points, six ε.
  Then `verify` (CH2.3i's 64 launches under the new default) and `census`.
- The M6 (accuracy only, not timed): `census` while the code is written, to fix g_c before the verification.

## Reading of the pass (fixed before the runs)
Within: §9.1's sampled ℓ2 of φ and ∇φ at most ε and the worst box at most 100 ε (`helmholtz_boxes`, every point the reference),
the box bound read on κD (Yukawa) or |k|D (complex) ≤ 500 as §9.1 gates it and reported above. Complex k's target is group D's
A23 reading (the same measures). The volume test passes if every W3 launch of `verify` has the degrees and errors of CH2.3i's
`before` and every W1 launch those of CH2.3i's `verify` (Kathleen 694016, the same node class), or, where `main` moved since
(#430, #432 changed code, not bits), the degrees equal and the errors within rounding.

## Calibrations under the old default
The change only removes CH2.3i's factor on trees read as volumes with n̄ < 3.3: every tree at n̄ ≥ 3.3 (the defaults' leaves,
n̄ ≈ 24–38 in the census, and every calibration tree of the degree rule, the near rules, the cost models and Auto's crossovers)
keeps its degrees and bits, so no calibration re-opens; the sparse volumes return to the degrees before CH2.3i, which CH2.3i's
`before` runs verified.

## Constraints and risks
- Constraint 9: the counts are the tree's, all-reduced; never the charges or the partition.
- Constraint 2: one scan and one all-reduce in step 7 on every rank; the counts asserted rank-invariant.
- Constraint 1: untouched (Helmholtz degree rule and build).
- Risk: a shallow surface tree reads g near 8 at coarse levels (a body fills the cube there); the rule reads the deepest
  well-filled level, and a tree without one keeps the factor. The census names the smallest trees.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. The volume test: option 1, the growth of the occupied boxes at the deepest well-filled level (n_g = 4), g_c from the census.
2. Complex k: run first on `main`'s build; mend only on a miss.
3. Complex k's runs on the constant density alone (the density its field-norm term serves; random charges never needed a term,
   group D §4), at 2 and 4 points per leaf.
4. The self-review's finding 1 (a small surface reads as a volume at level 2): the growth read from level 3 down
   (`TreeShape::FIRST_LEVEL`), a smaller tree keeping the factor (CH2.3i's rule), over stating it as a limit. The census adds
   W1 and W3 at 300 and 10³ points with 2 per leaf. The queued `verify` (built before the guard) reads trees whose growth level is
   4 or deeper at 10⁵ points, so its degrees are the final code's.
5. Complex k's one miss (W1@2, 30 + 1000i, 10⁻⁸, 3.14 ε): the waves' range, stated as a limit of the defaults and added to
   CH2.3j's line (Auto's choice below the waves' range, which moves dense trees too), over a mend here; the box results above
   100 ε lie outside the gated range (|k|D ≥ 1000), and the factor is not extended to complex k (no gated miss asks for it).

## Members of the work (checkpoint)
- Done: the volume test (`TreeShape`, `CH2_3K_SPARSE`, `tree_shape` in the build, `HelmholtzReport::tree_shape`), its unit tests
  and `check_sparse_leaves` on the sphere and the cube (the M6, `helmholtz_yukawa` at 1, 2 and 4 ranks, opt-level 1: passed, 191,
  137, 157 s); the harness (`--rule ch2-3i`, `--sparse-leaves n,β,g`, `Row::tree_growth`); the census (the M6,
  `~/projects/fmm-archive/m6/ch2-3k/census/`): sparse surfaces 3.70–4.73 (W1@2 at 3·10³ the largest; W4 clusters@2 4.77), sparse
  volumes 7.98–8.00 (W3, the grid), so g_c = 6 stands as planned.

- Complex k (Kathleen 694024, node-c11a-008, 70 launches, `~/projects/fmm-archive/kathleen/ch2-3k/k1/`): within target but one run:
  W1@2 at kD = 30 + 1000i, 10⁻⁸, ∇φ 3.14 ε at the samples. In the gated range (|k|D ≤ 500) every worst box ≤ 30.0 ε and ∇φ ≤ 0.78 ε at
  the samples; above it the box at most 105.9 ε (W1@2 at 500 + 1000i, 10⁻³; reported). The miss: the waves' floor (∇φ 3.2·10⁻⁸ from 10⁻⁵ to 10⁻⁸, levels 6–7
  on the waves); Rotation at the same degrees 0.088 ε at the samples (the M6, `~/projects/fmm-archive/m6/ch2-3k/cause/`). So
  CH2.3j's mechanism: stated as a limit, CH2.3j's line gains complex k (decision 5).

## Pending runs
- Kathleen `ch2-3k-verify` (queued behind the `singlenode` cap; `CARGO_TARGET_DIR=target/ch2-3k`, `<runs>/ch2-3k/k2 verify`): the
  branch's default on CH2.3i's 64 launches; decides the volume test's pass (W3 = CH2.3i's `before`, W1 = CH2.3i's `verify`).

## Open questions
None (the standing rule).
