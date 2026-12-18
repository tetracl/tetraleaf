# Group D: CH2.3h, CH2.3g, CH2.1d3d, CH2.1d3c3, CHA.7d4

Started 2026-12-18 on `tbetcke/h-group-d` (Kathleen lane; `/next-task group-d`). Roadmap: "The merged groups
(2026-12-17)", group D ("Yukawa on the host. CH2.3h's degrees reopen the calibrations; Yukawa's constants (CHA.7d4,
CH2.1d3c3's Rotation refit) are fitted once, at the end."). Proposal: §10 CH2.3 (CH2.3g, CH2.3h) and CH2.1 (CH2.1d3c3,
CH2.1d3d), off the priority list since their sign-offs; CHA.7d4 is an HA task (no §10 row; acceptance the roadmap's
*Done when* with constraint 1). §2 (constraints 1, 2, 7, 9), §3.5 (the degree rule), §5.5 (Yukawa, pruning), §5.6
(complex k), §6.3 (the builder), §9.1 (ε and the box bound). The PR is `Part of #142` (H2's issue) for the CH2 members.

## Members

The checkpoint of the group (the lane rules, #405/#407): each member's state and commits; a session after a summary or
a restart resumes from this table, "Decisions taken as recommended" and "Pending runs".

| # | Member | State | Commits |
| --- | --- | --- | --- |
| 1 | CH2.3h Yukawa's plateau (and complex k's) when no gradients are asked | code done (default waits for D-1, D-2) | 43c1e30f |
| 2 | CH2.3g Pruning by the points' spacing | code done (opt-in until D-3) | bf1934af |
| 3 | CH2.1d3d The waves' halving on Yukawa | code done (opt-in until D-4) | feac66e4 |
| 4 | CH2.1d3c3 The V rule on Yukawa priced by the M2L run, in one plan (and Yukawa's Rotation refit) | code done (opt-in until D-5; the Rotation refit with 5) | 70d5b883 |
| 5 | CHA.7d4 Yukawa's cost model constants | – | – |

The code of 1–4 first (each its own commits, tests first), then one accuracy campaign and one timing campaign per
machine for 1–4, then the fits of 4 (Rotation) and 5 on the final code, then their held-out verification.

### Results so far
- **The M6's checks of 1–3** (one rank, opt-level 1): `helmholtz_yukawa`'s `check_potentials_degrees` (Yukawa's sphere and
  clusters at κD = 30: degrees 15 against 19–20 with gradients, φ 1.6·10⁻⁸ and 1.4·10⁻⁷ at ε = 10⁻⁶; complex k at
  20 + 2i: 9 (plateau) or 11 (field norm) against 11), `check_pruning_spacing` (the dense cube at κD = 300: 4 of 4 levels
  pruned against 3, φ 3.6·10⁻¹⁶; the cube and blob: 4 of 8 against 3, its level-3 leaves pruned, φ 7.7·10⁻⁸),
  `check_wave_halving` (four Yukawa trees, errors equal to the full waves' to three digits).
- **The MPI executables on the M6** (opt-level 1): `helmholtz_m2l`, `helmholtz_near`, `helmholtz_yukawa` at 2 and 4 ranks
  passed (131.1/92.1, 12.8/11.3, 101.1/97.3 s); `helmholtz_fmm` failed at first (its pruned levels' M2P constant, the CH2.3g
  skip by the sources' level), fixed in the check: passed at 1, 2 and 4 ranks (34.9, 44.5, 31.6 s).
- **print_the_hashes** (CH2.1d3d): the plane waves' four hashes main's (bc43acd5…, 2b62dea0…, 38d11660…, b9419e1b…) once
  the new `Debug` fields (`NodeBlock::full`, `halved`) are stripped from the text: the full waves' values unchanged.

## Goal
One PR that settles Yukawa's host path: degrees that serve the outputs asked (1), the far field dropped where the
points' own spacing makes it nothing (2), the exponential M2L's waves halved by their conjugate symmetry (3), the V
rule priced by the M2L the operator will run without a second plan (4), and Yukawa's own cost-model constants (5),
fitted once on the result.

## Acceptance (the roadmap's *Done when*, verbatim)
- **CH2.3h:** Yukawa's degree rule takes the plateau where the build asks for no gradients, the same on every rank
  (constraint 9); within ε and the bound in φ on CH2.3d2's worst trees and CH2.1b's cases on AVX-512, AVX2 and NEON;
  its time against the term on random charges (W1 and W3 at 10⁶, Kathleen, A B B A); the calibrations made under the
  term's degrees (CH2.1d3a, CH2.1d3b, CH2.1d3c1) stated still binding or re-opened. Also (A18): complex k too, whose
  term over-solves densities whose field does not cancel by 10²–10³× in ε (random charges at Re kD ≥ 100, CH5.3 §2);
  the plateau, or the term by the field's norm of CH5.4, where no gradients are asked. Also (A23): the field-norm part
  alone (CH5.1b's ramp not as a floor) on CH5.4b2's `ends` and CH5.1b's grid, where the ramp tightens 10.4× at
  Im kD ≈ 1 against a need of 1–2.7×.
- **CH2.3g:** a second clause prunes a level, the leaf level included, where e^{−κ w_l} lies below θ_D ε of the kernel
  at an agreed spacing (from the mean points per occupied leaf, all-reduced; constraint 9), the same levels on every
  rank; within ε on CH2.3c's 1,128 cases and trees of sparse leaves; the evaluation against today's.
- **CH2.1d3d:** the exponential M2L on Yukawa's real path uses the waves' conjugate symmetry (half the outgoing waves,
  merge and shift and conversions), bit-identity of the level call kept across threads and ranks, the FMM's errors
  within 1.01× and times against CH2.1d3b's where Auto keeps waves.
- **CH2.1d3c3:** the operator's choice per level on Yukawa under Auto predicted before the plan (its level and
  diagonal shapes counted from the octree's keys and the point counts, as CH4.3b2d's `leaf_v_shapes` counts a raised
  level's V lists, at `Before`'s rule), the plan built once priced by it; the choice after the plan against the
  prediction (levels that differ, named), the FMM's errors within ε and `NEAR_ERROR_BOUND` at a fixed M2L per level,
  the evaluation against `YukawaVPrice::Chosen` and the build against `Before` on CH2.1b's cases and CH2.1d3b's sweep.
  Also (B23): Yukawa's Rotation per pair refitted with its intercept bounded by the complex path's (x86: 1700 + 4.2 q³
  ns against 800 + 6.0 q³; at p = 7 the intercept is 44 % of the price).
- **CHA.7d4:** Yukawa's constants fitted per class on W1 at fixed N (`w1:<n>`, `--kd 0 --kim κ`) and verified held out
  as CHA.7d2, or the complex path's kept with the deviation stated.

## Read first
- Records: `docs/helmholtz/tasks/CH2.3f1.md` (A17's measurement), `CH2.3d2.md`, `CH2.3c.md`, `CH2.1d3b.md` §6,
  `CH2.1d3c2.md`, `CH4.3b2d.md` (`leaf_v_shapes`), `CHA.7d2.md`, `CHA.7d3.md`, `CH5.1b.md`, `CH5.4b2.md`; reports
  `helmholtz-ch2-3f1.md` §5 (φ on the plateau), `helmholtz-ch2-3c.md`, `helmholtz-ch2-1d3b.md` §6, `helmholtz-ch2-1d3c2.md`,
  `helmholtz-cha-7d3.md`.
- Code: `tetraleaf-exec/src/helmholtz/degree.rs` (`DegreeRule`, `YukawaTerm`, `ComplexTerm`, `FieldNorm`,
  `level_tolerance`, `degree_for`); `helmholtz/pruning.rs` (`pruned_levels`); `helmholtz/fmm/build.rs` (the degrees,
  the pruning, `yukawa_chosen`, the plans); `helmholtz/operator.rs` and `operator_yukawa.rs` (`YukawaM2lCosts`, the
  choice per level); `helmholtz/operator_plane_wave.rs`; `tetraleaf-tables/src/helmholtz/plane_wave/pair.rs`
  (`LevelLayout`, `NodeBlock`, `sums_from_waves`) and `merge.rs`; `cost/helmholtz.rs`; `helmholtz/machine.rs`.

## Changes

**1. CH2.3h** (tetraleaf-exec; Helmholtz only):
- `DegreeRule` gains `potentials: PotentialDegrees`, how a build without gradients reads the terms: `Terms` (the terms
  as with gradients; every rule before CH2.3h), `Plateau` (Yukawa on the plateau, complex k at ε: no term),
  `FieldNorm` (Yukawa on the plateau, complex k at its term's field-norm part alone). `DegreeRule::for_outputs(gradients)`
  gives the rule a build uses; the builder applies it before `Degrees::resolve_levels`, so the degrees, ε_l, the waves'
  precision and the form's classes all read it (CHA.7f's one derivation). `gradients` is the same on every rank (a
  build setting, agreed), so constraint 9 holds: the degrees are a function of k, the domain, ε and the outputs asked.
- `DegreeRule::CH5_4B` (`--rule ch5-4b`): the rule before CH2.3h, kept for the runs before and after.
- A23's candidate: `ComplexTerm` with the ramp off (`cap` = 1: the scale is the field-norm part alone), named
  `CH2_3H_COMPLEX`, a measurement rule `DegreeRule::CH2_3H_NORM` (`--rule ch2-3h-norm`) until the runs decide.
- Data movement: none.

**2. CH2.3g** (tetraleaf-exec):
- `pruned_levels` takes the spacing s: level l (any level, the leaves' included) is pruned also where
  e^{−κ (w_l − s)} s / w_l ≤ θ_D ε. s = w_c / n̄^{1/3}, w_c the coarsest occupied leaf's width and n̄ the mean source
  points per occupied leaf (summed and counted over the ranks: one all-reduce of two integers, in the build's step that
  already agrees the coarsest occupied leaf level), at most w_c. As s ≤ w_c and x e^{κx} grows with x, the clause prunes
  every level the first one does, and more.
- A pruned level that holds leaves: its P2M and L2P skipped too (their expansions are read by nothing), its M2L, P2L,
  M2P empty as now; the plan unchanged. The W and X pairs' separation is at least the finer box's width, checked against
  the level the plan files them on before the clause may empty them.
- `Pruning::Threshold` keeps its θ_D; the first clause alone stays reachable as `HelmholtzTuning::pruning_spacing(false)`
  (the trusted path, the FMM before CH2.3g).

**3. CH2.1d3d** (tetraleaf-tables, tetraleaf-exec; Helmholtz only):
- `LevelLayout` on Yukawa with halving: a node with Nₖ even keeps αⱼ for j < Nₖ/2 only (its block's `len` Nₖ/2, a new
  `NodeBlock::full` Nₖ for the angles and the weight 2π wₖ/Nₖ), so the waves, shifts, merge and the child shifts all
  run on half the values; `sums_from_waves` forms each half sum S'ₘ and then Sₘ = S'ₘ + (−1)ᵐ S̄'ₘ (exact in exact
  arithmetic, since X(α + π) = X̄(α) for a real multipole and every shift factor at α + π is the conjugate of α's).
  An odd Nₖ keeps its full block.
- `PlaneWaveM2l::build` takes `halved: bool` (the operator's setting `with_wave_halving`); the builder sets it on for the
  host and off for a device backend (the device kernels read full waves); `HelmholtzTuning::full_waves` keeps the full
  waves on the host, the trusted path.
- The time rule's and Yukawa's M2L models count W per direction: the halved W is what they read (the refit is 5's).
- Data movement: none (host tables); the waves' tables and buffers halve on Yukawa.

**4. CH2.1d3c3** (tetraleaf-exec):
- `YukawaVPrice::Predicted`: before the plan, the level and diagonal shapes of every candidate level counted from the
  octree's keys and the point counts at `Before`'s rule (as `leaf_v_shapes`), the operator's choice per level predicted
  from them (`Kernel::level_degrees`' and `select_tables`' functions), the plan built once priced by that choice (as
  `Chosen`'s second plan prices it); the operator's choice after the plan compared with the prediction
  (`HelmholtzReport::yukawa_predicted`, the levels that differ).
- Yukawa's Rotation per pair (`YukawaM2lCosts`' Rotation term) refitted with the intercept at most the complex path's,
  in 5's fit.

**5. CHA.7d4** (tetraleaf-exec `cost/helmholtz.rs`, `helmholtz/machine.rs`): Yukawa's `HelmholtzCosts` per class
(AVX-512, AVX2, NEON) fitted on W1 at fixed N (`w1:<n>`, `--kd 0 --kim κ`) with CHA.7d3's fit (`cha-7d3-fit.py`),
verified held out; `MachineClass` gains `yukawa_costs`.

## Tests that prove it
- 1: `DegreeRule::for_outputs`: with gradients the rule itself; without, Yukawa's degrees the plateau's at ε and complex
  k's at ε (`Plateau`) or at the field-norm part (`FieldNorm`); real k unchanged; ε_l = ε without gradients under
  `Plateau`. An FMM without gradients on Yukawa: its degrees and `level_tolerances` the plateau's (report), its φ
  within ε of the direct sum on W1 at ~3,000 points; the one-rank FMM bit for bit at 2 and 4 ranks
  (`helmholtz_yukawa`).
- 2: `pruned_levels` by hand (κD = 1000 on a dense tree: the leaf level pruned; n̄ = 1: the first clause's levels); an
  FMM on W3-like dense leaves at large κD with the leaf level pruned within ε of the direct sum, the one-rank FMM bit for
  bit at 2 and 4 ranks; `pruning_spacing(false)` the FMM before.
- 3: tables: a halved Yukawa level's `m2l` against the full level's within 4 u relative (pair by pair, every V offset),
  the merge's level call against the full one within rounding; `print_the_hashes` (only Yukawa's waves change);
  exec: the halved FMM against the full (`full_waves`) within 1.01× of its errors against the direct sum, at 2 threads
  and 2, 4 ranks bit for bit its own one-rank run (`check_yukawa_auto_waves`, `check_yukawa_term_waves`).
- 4: `Predicted` on Yukawa: the plan built once (report), its choice after the plan equal to the prediction on the test
  trees (or the levels named), the output bit for bit `Chosen`'s where the two plans agree, errors within
  `NEAR_ERROR_BOUND` at a fixed M2L; the one-rank FMM bit for bit at 2 and 4 ranks.
- 5: `the_cost_models_by_class` style unit tests on the new constants; the machine tests' partitions.

## Checks
`/verify`: on the M6 `cargo fmt`, Clippy and the tests of the crates touched (tables, exec, validate), the Helmholtz MPI
executables at 2 and 4 ranks, `print_the_hashes` before and after 3; on Kathleen `check.sbatch root strict` and
`mpi.sbatch 1 2 4 8` for the workspace checks (the Kathleen lane's rule). Laplace is not touched (no D9).

## Machine runs
Script `tools/helmholtz/group-d-runs.sh` (stages below) and `group-d-tables.py` on `common.py`. Kathleen `singlenode`,
1 × 40 unless named, c11b-004 and c11b-013 excluded, AVX2 as `--p2p avx2` on AVX-512 nodes (CH2.3f1's precedent);
locust 1 × 72 (NEON), through the slot ledger.
- `deg` (1): `helmholtz_accuracy` and `helmholtz_boxes` without gradients (`--no-gradients`) under `--rule ch5-4b`
  (the term), `plateau` and `fieldnorm` candidates (the new default's two readings named), on CH2.3d2's worst trees
  (W1@16, W2 at 10⁵ with the cap at 10× and 100×, W3 at 10⁵; κD 3–1000; both densities; the six ε) and CH2.1b's cases
  (W1, W3, W4's four at 10⁵, κD 0.01–1000, 10⁻³, 10⁻⁶, 10⁻⁸); complex k: CH5.4b2's `ends` trees and CH5.1b's grid
  (W1@16, W2, W2×100 at Re kD 30–500 × Im kD 1–300) without gradients. On AVX-512, AVX2 and NEON.
- `norm` (1, A23): with gradients, `ch2-3h-norm` against the default on CH5.4b2's `ends` and CH5.1b's grid, the three
  classes.
- `prune` (2): CH2.3c's stages `theta`, `large`, `deep`, `transition` at the default θ_D with the clause on (accuracy:
  the 1,128 cases), plus sparse trees (W3 and W4's clusters at 10⁵ with 2 and 4 points per leaf, W1 with 2; κD 1–1000;
  both densities; six ε), on AVX-512 (the rule is class-free: pruning reads no machine input).
- `halve` (3): the errors of the halved waves against `full_waves` on CH2.1d3b's sweep and CH2.1b's cases where Auto
  keeps waves, on AVX-512, AVX2, NEON.
- `time` (1–4; A B B A, three launches per setting, one setting per launch): (1) W1 and W3 at 10⁶ random charges, κD 10,
  100, 1000, 10⁻³/10⁻⁶/10⁻⁸, without gradients, the term against the default; (2) W3 and W1 at 10⁶, κD 300, 1000, the
  clause on against off; (3) CH2.1d3b's sweep cases where Auto keeps waves, halved against full; (4) CH2.1b's cases and
  CH2.1d3b's sweep, `Predicted` against `Chosen` (evaluation) and `Before` (build). Kathleen, and locust for 3 and 4.
- `fit` and `ver` (4's Rotation, 5): CHA.7d3's stages on Yukawa (`w1:<n>` with `--kd 0 --kim κ`, the fit set and the
  held-out set), the three classes, on the final code.

Decision rules, fixed now, before the runs:
- **D-1 (CH2.3h, without gradients).** Per kind (Yukawa, complex k) the default without gradients is the first of
  `Plateau`, `FieldNorm` whose φ is within ε (relative ℓ2 at §9.1's samples against the sampled direct sum) and whose
  worst box is within §9.1's 100 ε (the box measure, `helmholtz_boxes`' "all targets" above `--full-max`) on every
  case of `deg` on all three classes; Yukawa has one candidate (both are its plateau); if neither passes, the kind keeps
  the terms. Its time (W1, W3 at 10⁶) is reported, not a condition.
- **D-2 (A23, with gradients).** `ch2-3h-norm` replaces the ramp in complex k's default only if every run of `norm` is
  within target (φ and ∇φ within ε in ℓ2, worst box within 100 ε) on all three classes; else the default's term stays
  and the misses are named.
- **D-3 (CH2.3g).** The clause is the default if every case of `prune` is within ε (φ and ∇φ, ℓ2 at the samples) and
  the boxes of `prune`'s box runs within 100 ε; a miss on sparse trees only moves the spacing to w_c / min(n̄, n_min)^{1/3}
  with n_min the fewest points of an occupied leaf (all-reduced) and the stage reruns; otherwise the clause stays an
  opt-in.
- **D-4 (CH2.1d3d).** The halving is the host default on Yukawa if every `halve` case's errors are within 1.01× of the
  full waves' (φ and ∇φ) and no time is slower (median of three launches, at most 1.02×).
- **D-5 (CH2.1d3c3).** `Predicted` becomes Yukawa's default V price if, over CH2.1b's cases and CH2.1d3b's sweep, the
  geometric mean of build plus one evaluation is at most 0.98 of `Before`'s, no case is above 1.05×, and every case's
  errors are within ε and `NEAR_ERROR_BOUND` at a fixed M2L; else `Before` stays and `Predicted` is an opt-in.
- **D-6 (CHA.7d4, Rotation).** Per class the fitted constants replace the complex path's if their held-out geometric
  error (modelled against measured per level and kind, CHA.7d2's measure) is below the complex path's on the same runs;
  Rotation's intercept is bounded by the complex path's (B23) in the fit.

## Constraints and risks
Constraint 1: no Laplace path is touched (exec's `helmholtz`, `cost/helmholtz.rs`; tables' `helmholtz::plane_wave`), so
no D9. Constraint 2: every change is per rank count bit for bit the one-rank FMM (the spacing and the gradients are
agreed). Constraint 9: the degrees read the outputs asked, a build setting; the spacing is all-reduced, so the pruned
levels are the same on every rank. "A default that changes re-opens the calibrations made under it": 1 changes Yukawa's
and complex k's degrees without gradients, under which CH2.1d3a (Batched's crossover on Yukawa), CH2.1d3b (Yukawa's
waves rule), CH2.1d3c1 (the near rules' constants) were measured with gradients; they are priced per pair at a degree,
so a lower degree is priced by the same constants; the report says whether each binds. 3 changes the waves' work, which
5 refits. "A rule that reads the machine class runs its worst cases on every class": 1 and 3 on AVX-512, AVX2, NEON.
Risks: the group is large; each member is its own commits and its own checkpoint here; locust is shared (ledger).

## Decisions taken as recommended
(standing rule, 2026-12-17; each also in the roadmap's decision table and the PR)
1. CH2.3h's shape: a `potentials` field of the rule read through `for_outputs(gradients)` (recommended) rather than a
   second rule constant per output, so that every caller of `resolve_levels` sees one rule and ε_l stays derived once.
2. CH2.3h's complex k: both A18 candidates measured, the first that passes taken (D-1); A23 measured on its own reading
   (D-2).
3. CH2.3g's spacing: w_c / n̄^{1/3} from the source points (recommended), the conservative reading of "the mean points per
   occupied leaf" (the coarsest leaf's width, so a deeper leaf never widens the clause).
4. CH2.1d3d: a halved layout in the tables, the full waves kept as the trusted path and on the device (recommended),
   rather than halving inside exec's loops.
5. CH2.1d3c3: `Predicted` a new `YukawaVPrice` (recommended), `Chosen` kept as its oracle.
6. (Superseded by the rerun: the time stages fit one stream.) The Kathleen time stages split over two more jobs (the user, 2026-12-18, relayed by fmm-8a: "splitting group D's timing
   stages over extra Kathleen jobs so the Kathleen runs finish by about midday today"; about 10 nodes at peak, each job ≤ 4
   nodes, the decision rules and case lists unchanged): `small` jobs, since `singlenode` runs two jobs per user.
7. NEON's time stages at ε 10⁻⁶ only (the user, 2026-12-18, relayed by fmm-8a: "approves cutting group D's NEON timing runs
   on locust to ε 10⁻⁶ only", to finish this afternoon): not taken, since the split jobs showed a launch takes about a second
   and the full stages finish this afternoon too; NEON runs every ε, the plan as written (fmm-8a told).

8. CH2.1d3d's pricing: the halved waves priced at their full count, so that every choice is the full waves' (the measured
   option over the plan's halved count, which 693680 refuted: Auto then moved W3 at κD = 3, 10⁻⁸ and W4's clusters at
   κD = 1, 10⁻⁶ to one more waves level, 1.037× and 1.031× build plus one evaluation). D-4's reading, fixed at 07:50 before
   693689's runs (a deviation from the plan's wording, set after 693680's first time-halve, which showed the spread): the
   medians of three launches on the cases where some level runs the waves, at 10⁵ (`time-halve`) and 10⁶
   (`time-halve-large`); the cases without waves, where the setting changes nothing, give each stage's spread (693680: up to
   1.089× an evaluation at 10⁵, 0.05–0.15 s); a case with waves above 1.02× counts as within only if within that spread, and
   the geometric mean over the cases with waves must be below 1.
9. CH2.3g's D-3 read on the clause's own misses (a reading after the data, recorded as such): the one tree that misses (W1 at
   10⁵ with 2 points per leaf, κD = 1000, the constant density: ∇φ 1.26 ε at 10⁻⁸, worst box 597 ε at 10⁻⁶) gives the same bits
   with the clause off and with pruning off (the M6, correctness only), so the miss is the defaults' on a tree sparser than the
   calibration's, not the clause's; D-3's fallback (the spacing by the fewest points of a leaf) was written for a miss the
   clause makes. The clause is the default; the tree becomes CH2.3i (recommended: a follow-up line off the list).
10. The decisions D-1 to D-5 as the runs read them: D-1 the plateau (both kinds); D-2 the field-norm part alone; D-3 the clause
   on (decision 9); D-4 the halving on (host); D-5 `Before` stays, `Predicted` an opt-in.

## Pending runs
- **Discarded, 07:15** (outputs kept aside as `runs/group-d/k1-bad`, `k2-bad` on Kathleen, `neon-bad` on locust): job 693670
  (cancelled), the finished split jobs 693673 and 693674, and the first NEON stream. `helmholtz_accuracy` built each run's
  case from `base_case` plus the fields its loop copies, so `--pruning-spacing` and `--wave-halving` were parsed and dropped:
  its launches ran neither candidate (`prune`, `halve`, `time-prune` and `time-halve` measured nothing; the others ran
  without the candidates). `helmholtz_boxes` applies every flag, so its runs were right; all are rerun anyway, on one
  binary. Fixed in 4d27b913 (each case from `HarnessFlags::case`); checked on the M6 (W1 at κD = 30: level 2's waves 2555 →
  1864 halved; W3 at κD = 1000: 3 → 4 levels pruned with the clause). The same drop hit `--wave-sources ranks`; group C's
  quoted gain was measured while the price was its branch's default (its decision 11).
- **Kathleen job 693680** (4 nodes, `small`, 12 h limit, c11b-004/013 excluded; tree `src/tbetcke_h-group-d` at 4d27b913,
  built in the job): `group-d-campaign.sh /scratch/scratch/ucahtbe/fmm/runs/group-d/k3` with streams
  `auto:deg-y,prune,prune-boxes`, `auto:deg-c,norm,halve`, `avx2:deg-y,deg-c,norm,halve`,
  `auto:time-deg,time-prune,time-halve,time-pred` (`DEG_C_RULES=ch2-3h-plateau`: the field-norm candidate only if the plateau
  fails D-1). A launch at 10⁵ takes seconds, so the time stages fit one stream (decision 6's split jobs not needed again).
- **Kathleen job 693689** (4 nodes, `small`, `afterany:693680`; built in the job at e9d0b073, decision 8's pricing):
  `group-d-campaign.sh .../runs/group-d/k4` with streams `auto:time-halve,time-halve-large,halve`, `auto:time-pred`,
  `auto:time-deg,time-prune`, `avx2:halve`: the time stages and the halving's errors on the final code (693680's time
  stages and `halve` ran the halved pricing; its accuracy stages stand, the pricing moving only Auto's choice of the waves).
- **locust** (detached, `setsid`; tree `/data/ucahtbe/fmm/tbetcke/h-group-d` at 4d27b913, rebuilt at e9d0b073 at 07:45 under
  the running stream: its later launches and the time stages run decision 8's pricing): NEON accuracy `group-d-runs.sh
  /data/ucahtbe/runs/group-d/neon deg-y deg-c norm halve`, then in the same chain `time-halve` and `time-pred` at every ε with
  GATE=1 into `neon-time/` (decision 7 not taken).
- After both: the defaults per D-1 to D-5, then the fits (5, and 4's Rotation) on the final code, Kathleen and locust.

## Open questions
None (the lane rules: each question takes the recommended option, recorded above).
