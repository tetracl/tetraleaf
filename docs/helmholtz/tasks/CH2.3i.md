# CH2.3i Yukawa's degrees on trees sparser than the calibration's

Started 2026-12-19 on `tbetcke/h-ch2-3i` (a solo session, `fmm-solo-ch2-3i`, the M6 and Kathleen). Roadmap: "CH2.3i Yukawa's
degrees on trees sparser than the calibration's" (H2, off the list; added at group D, its decision 9). Proposal: no §10 row
of its own (a follow-up of §10 CH2.3, "Pruning rule and calibration of p_l"); §2 constraints 1, 2, 9; §3.5 (the degree rule,
Yukawa's term), §5.5 (Yukawa), §9.1 (ε and the box bound).

## Goal
Find why W1 at 10⁵ with 2 points per leaf misses under Yukawa's defaults (κD = 1000, the constant density: ∇φ 1.26 ε at
10⁻⁸, worst box 597 ε at 10⁻⁶; group D §5) and mend it, or state it as a limit of the defaults.

## Acceptance (roadmap *Done when*, verbatim; no §10 row)
The cause found (the term's c κ a₀ calibrated at 16 points per leaf, CH2.3d2, or the near rules on two-point leaves) and
mended or stated as a limit of the defaults, within ε and the bound on W1 and W3 at 2 and 4 points per leaf over κD 30–1000.

## Read first
- `tetraleaf-validate/results/helmholtz-group-d.md` §5 and `docs/helmholtz/tasks/group-d.md` (decision 9); group D's raw
  outputs `~/projects/fmm-archive/kathleen/group-d/k{3,4}/auto/prune{,b}-*` (the sparse trees at every κD and ε).
- `tetraleaf-validate/results/helmholtz-ch2-3d1.md`, `helmholtz-ch2-3d2.md` (the term, its fit on W1@16 and W3@16, §4's level
  study, §5's depth reading); `tetraleaf-exec/src/helmholtz/degree.rs` (`YukawaTerm`, `DegreeRule::for_outputs`,
  `level_tolerance`); `fmm/build.rs` (`levels`, `pruned_levels_of`: the agreed mean points per occupied leaf of CH2.3g).

## The diagnosis (the M6, `helmholtz_boxes --m2l defaults`, 1 × 8, every point the reference; accuracy only)
Raw outputs `~/projects/fmm-archive/m6/ch2-3i/`.
- **Not the near rules.** `--study levels --all-levels` on W1@2, κD = 1000, the constant density: at 10⁻⁶ level 7 carries
  100 % of ∇φ's error (κ a = 6.8, p = 26, RCR; the deepest level whose V pairs run an M2L: level 8's are P2P by the V rule);
  raising it alone takes the worst box 597 → 0.23 ε and ∇φ over every point 3.38·10⁻⁶ → 3.13·10⁻⁹. Level 8 (the leaves'
  translations and P2M/L2P), levels 2–6 and the rest: 0. At 10⁻⁸ level 7 again (its waves at p = 38): 96 %, level 6 7 %.
  `--raise-by` on level 7 at 10⁻⁶: +2 → 266 ε, +4 (waves at 32) 14.3 ε, +8 2.9 ε, +10 0.41 ε.
- **κD = 300** (worst box 109 ε at 10⁻⁶): the two deepest M2L levels, 6 and 7 (κ a 4.1, 2.0, p 24), 55 % and 46 %.
- **The cause.** The term's ε_l = ε min(1, e^{c₂ κ a} / max(1, c κ a₀)) was fitted (CH2.3d1, CH2.3d2) on trees whose mean points
  per occupied leaf n̄ was 6.36 (W1@16) and 3.33 (W3@16); at 2 points per leaf (n̄ 1.31) the deepest M2L level of W1 lies two
  levels deeper, at κ a 2–7 where e^{c₂ κ a} relieves nothing, and there the constant density's ∇φ (small on the sphere,
  §9.1) needs a tolerance the scale c κ a₀ does not give: about 25× tighter at κD = 1000, about 2× at 300, none at 30–100.
  W3 (a volume) at 2 and 4 points per leaf meets ε and the bound everywhere (group D: worst box ≤ 1 ε).

## Options (taken as recommended under the standing rule, 2026-12-17)
1. **(recommended)** A factor on the term's scale for trees sparser than the calibration's: c κ a₀ · max(1, n_c / n̄)^β, n̄ the
   mean source points per occupied leaf, all-reduced in the build as CH2.3g's spacing clause does (constraint 9: global tree
   geometry), n_c the calibration trees' least n̄; trees with n̄ ≥ n_c keep every bit (the defaults' 128–256 points per leaf
   among them, n̄ ≈ 90 on W1), so no default calibration re-opens. Its form (β, and a κ dependence if the grid needs one) read
   from the grid below; its cost falls on sparse trees alone.
2. State it as a limit of the defaults (leaves of at most 4 points on a surface, κD ≥ 300): no code; the user's remedy a
   smaller ε. Not recommended: the miss is a factor of 6 in the box and outside ε in ℓ2, and a mend costs nothing elsewhere.
3. Raise c for every tree (c ≈ 12 would cover κD = 1000): about +5 degrees on every Yukawa level of the defaults. Rejected
   (CH2.3d2: the term already costs 1.16×).

## Changes (option 1)
- `tetraleaf-exec/src/helmholtz/degree.rs`: `SparseLeaves { reference, exponent }` (the factor), a field `sparse` of
  `DegreeRule` (`CALIBRATED`: the fitted constant; the superseded rules none, so their runs repeat), `DegreeRule::for_leaves(n̄)`
  (the rule with Yukawa's scale multiplied, as `for_outputs` drops the terms); `rules.rs` re-exports the constant.
- `fmm/build.rs`: the mean points per occupied leaf counted once (one helper for the degrees and the spacing clause), the
  rule read through `for_leaves` before `resolve_levels` (one more all-reduce in step 7, on every rank).
- `tetraleaf-validate`: the harness's rule flag reaches the factor (`--sparse-leaves n,β|off`, `helmholtz_flags`).
- Tests: the factor's unit tests (1 at n̄ ≥ n_c, monotone), `for_leaves` leaves a dense tree's rule unchanged; an FMM check
  that a sparse Yukawa tree's degrees rise and a dense tree's stay bit for bit.
- Proposal §3.5 amended inline ("(amended at CH2.3i)") and Appendix A; roadmap line ticked; progress entry.
- No CONVENTIONS change; Laplace untouched (the Helmholtz degree rule and build only); no dependency; no `tetraleaf-plan` change.
- Data movement: none.

## Tests that prove it
- Unit: `SparseLeaves::factor`, `DegreeRule::for_leaves` (tests/helmholtz/degree.rs).
- FMM (`helmholtz_yukawa`): a sparse tree's Yukawa degrees above the rule without the factor, a tree at n̄ ≥ n_c bit for bit the
  rule without it; on 2 and 4 ranks the one-rank FMM bit for bit (the existing `check_one_rank`).

## Checks
`/verify`: fmt, Clippy (default, workspace), docs, `cargo test --workspace` at opt-level 1 on the M6, the MPI list at 2 and 4
ranks (the Helmholtz executables), `repo-checks.py`.

## Machine runs
- The M6 (accuracy only): the grid of the scale on W1@2 and W1@4 (`--yukawa c,0.10`, c = 0.5 f) to read the factor.
- Kathleen (accuracy, one campaign): under the new default, the box measure on W1 and W3 at 10⁵ with 2 and 4 points per leaf,
  κD 30, 100, 300, 1000, both densities, D1's six ε (the *Done when*), AVX-512; the classes' worst trees as group D ran them are
  unaffected (n̄ ≥ n_c, bit for bit). No timed decision: the defaults' degrees do not move.

## Reading of the pass (fixed before the verification runs)
Within: §9.1's sampled ℓ2 of φ and ∇φ at most ε and the worst box at most 100 ε (`helmholtz_boxes`, every point the reference at
N = 10⁵ ≤ `--full-max`), on every case of the verification set; the box bound read on κD ≤ 500 as §9.1 gates it, and reported at
1000.

## Constraints and risks
- Constraint 9: n̄ is the tree's (all-reduced counts), not the charges'; every rank derives the same degrees.
- Constraint 2: one more all-reduce in step 7, on every rank.
- Constraint 1: untouched.
- Risk: n̄ also tightens volume trees that do not need it (W3@2); its cost is the sparse trees' only, reported.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. The mend: option 1 (the factor on sparse trees) over option 2 (a limit alone) and option 3 (a larger c on every tree).
2. Its constants: n_c = 3.3 (the calibration trees' least n̄, W3@16's 3.33 rounded down so that it keeps its bits), β = 2.5 (the
   M6 grid: W1@2 at κD = 1000 needs a factor between 4 and 8; 2.5 gives 10.1). A κ dependence not taken (no rule separated it).
3. The 10⁻⁸ miss of W1@2 at κD = 1000 (1.26 ε): the exponential M2L's range (`RESOLVING_MIN_TOLERANCE`), not the degrees; stated
   as a limit of the defaults, follow-up CH2.3j (Auto's choice there moves dense trees too).
4. The cost on volume trees (W3 at 2 and 4 points per leaf, within before): recorded, follow-up CH2.3k, with complex k on
   sparse trees (not run).
5. A deviation in the grid's runs: the release harness was rebuilt with the factor on in the middle of the first grid, so
   `--yukawa c,0.10` alone would have carried it; every W1@2 point was rerun under `--rule ch2-3h --yukawa c,0.10` (`h-*`) and
   the first grid's W1@2 outputs discarded. Its W1@4 launches (`g-w1n4-*`, the term as fitted) had ended before the rebuild.

## Runs (done)
- The M6 (accuracy, by hand; `~/projects/fmm-archive/m6/ch2-3i/`): the level studies (`a-*`, `c-*`, `d-*`), level 7's raises
  (`b-*`), W1@4 under the term as fitted (`g-w1n4-*`), the grid (`h-*`).
- Kathleen 694016 (node-c11a-019, 1 × 40; `ch2-3i-runs.sh verify before`; `~/projects/fmm-archive/kathleen/ch2-3i/k1/`).

## Pending runs
None.

## Open questions
None (the standing rule).
