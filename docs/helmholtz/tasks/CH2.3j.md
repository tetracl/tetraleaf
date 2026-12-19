# CH2.3j Yukawa's waves below their quadrature range

Started 2026-12-19 on `tbetcke/h-ch2-3j` (a solo session, `fmm-solo-ch2-3j`, the M6 and Kathleen). Roadmap: "CH2.3j Yukawa's
waves below their quadrature range" (H2, off the list; CH2.3i's follow-up, with CH2.3k's Also). Proposal: no §10 row of its own
(a follow-up of §10 CH2.3, "Pruning rule and calibration of p_l", as CH2.3i and CH2.3k); §2 constraints 1, 2, 9; §3.5 (the degree
rule's terms), §5.5 (Yukawa), §6 (the exponential M2L's precision rule), §9.1 (ε and the box bound).

## Goal
Auto stops running a Yukawa level's waves at their 10⁻⁸ floor where that floor reaches the output, so W1 at 10⁵ with 2 points per
leaf, κD = 1000, ε = 10⁻⁸ meets ε, without changing the dense trees; and settle complex k's miss of the same kind.

## Acceptance (roadmap *Done when*, verbatim; no §10 row)
Auto takes RCR (or a tighter quadrature) on a level whose ε_l lies below the waves' range by more than a measured factor, that
tree within ε, the dense trees' changes measured (errors and time, Kathleen) or none. Also (CH2.3k §4): complex k, W1@2 at kD =
30 + 1000i, 10⁻⁸, ∇φ 3.14 ε at the samples (levels 6–7 on the waves, ∇φ 3.2·10⁻⁸ at every ε from 10⁻⁵; Rotation at the same
degrees 0.088 ε): the same floor under the complex term's ε_l.

## Read first
- `tetraleaf-validate/results/helmholtz-ch2-3i.md` §5 (the limit), `helmholtz-ch2-3k.md` §4 (complex k); their records.
- `tetraleaf-exec/src/helmholtz/operator.rs`: `wave_tolerance` (ε_l kept at min(ε, `RESOLVING_MIN_TOLERANCE`) or above),
  `wave_levels` (Auto's levels with waves, read by the operator and the builder's V rule alike, CHA.11), `WaveSettings`.
- `tetraleaf-tables/src/helmholtz/plane_wave/merge.rs`: the precision rule's bands (iprec 3 at 10⁻⁸ ≤ ε < 10⁻⁶, none below).

## The census (the M6, accuracy only; before the rule)
`helmholtz_accuracy --settings defaults --levels` with a new last column of "M2L per level", the degree rule's ε_l before the
waves' floor (`Row::term_tolerances`), at ε = 10⁻⁷ and 10⁻⁸ (`~/projects/fmm-archive/m6/ch2-3j/census/`):
- The misses: Yukawa W1@2 at κD = 1000 runs waves on levels 5–7 with ε_l / ε = 3.45·10⁻³, 8.9·10⁻⁴, 4.5·10⁻⁴ (∇φ 1.26·10⁻⁸ at
  both ε); complex W1@2 at 30 + 1000i on levels 6–7 with 7.7·10⁻³, 3.9·10⁻³ (∇φ 3.2·10⁻⁸ at both).
- The dense trees (W1, W3 at the default leaves and W1 at 16 per leaf, κD 30–1000; complex W1 at 100 + {10, 100, 1000}i): every
  wave level's ε_l / ε at least 0.017 (Yukawa) and 0.021 (complex), ∇φ at most 0.022 ε at 10⁻⁸.
- So the term's tightening t_l = ε_l / ε separates them: F = 100 (t_c = 0.01) lies between 58 and 129 (1 / t).
- **Refuted on Kathleen 694095:** F = 100 changed every sparse W1 tree of CH2.3i's set (their wave levels lie at t 9.4·10⁻⁴ to
  0.02), widening the worst box (W1@4 at κD = 1000: 4.4 → 91.8 ε) at 1.2–2.7× the evaluation. The second census (the M6, CH2.3i's
  sparse W1 trees and W4 at κD = 1000, `~/projects/fmm-archive/m6/ch2-3j/census2/`): every wave level at t ≥ 9.4·10⁻⁴ (W1@2 at
  κD = 300, level 7, 0.188 ε) but the miss's level 7 (4.5·10⁻⁴, 96 % of its error by CH2.3i's level study). F = 1500
  (1 / F = 6.7·10⁻⁴) taken as measured; its verification adds the trees between the fit points (W1@2 and @4 at κD 500, 700).

## Options (taken as recommended under the standing rule, 2026-12-17)
1. **(recommended, taken)** On Yukawa at ε < 2·10⁻⁸, Auto takes no waves on a level whose ε_l < ε / F, F = 1500 (100 at first,
   refuted)
   (`WaveFloor::Below`, `AUTO_WAVE_FLOOR_FACTOR`, `AUTO_WAVE_FLOOR_MAX_TOLERANCE`); Batched or Rotation there at the level's own
   degree. Real k (ε_l = ε) and complex k never change.
2. The same on complex k too. Rejected on the M6's runs: on W1@2 at 30 + 1000i and 10⁻⁸ RCR at the levels' degrees meets the
   samples (∇φ 3.7·10⁻¹⁰) but over every point gives 4.13·10⁻⁸ (the waves 2.75·10⁻⁸) and a worst box of 444 ε (53 ε); with the
   near rules off 2094 ε against 175 ε. RCR's series loses precision in some boxes at Im k a ≈ 6.8, the waves do not.
3. A tighter quadrature (iprec 4): FMM3D's tables stop at iprec 3; deriving one is a task of its own (the follow-up below).
4. The band ε < 10⁻⁷ (the waves' last precision band). Rejected on the M6's runs: at 3·10⁻⁸ Yukawa's floor is already within ε
   (0.42 ε) and dropping the waves there widens the worst box (6.8 → 43.8 ε) for twice the evaluation.
5. The level's ε_l against the floor 10⁻⁸ (ε_l · F < 10⁻⁸) rather than against ε: the same at 10⁻⁸; within the band at most
   2× apart. The tightening against ε is the tree's property the census measured, so it is taken.

## Changes
- `tetraleaf-exec/src/helmholtz/operator.rs`: `WaveFloor { Kept, Below(F) }` (default `Below(100)`), `AUTO_WAVE_FLOOR_FACTOR`,
  `AUTO_WAVE_FLOOR_MAX_TOLERANCE`; `WaveSettings::floor`; `wave_levels`' Auto arm leaves out a Yukawa level `below_range`;
  `HelmholtzOperator::with_wave_floor`, `wave_floor`. `rules.rs` re-exports the constants, `helmholtz` the type, `names.rs` its
  `Display`/`FromStr` (`kept` or F).
- `fmm.rs`, `fmm/build.rs`: `HelmholtzTuning::wave_floor`, passed to the builder's V rule (`WaveSettings`) and the operator.
- Tests: `tests/helmholtz_common/mod.rs`' `default_builder` names `WaveFloor::Kept` (the checks keep their references);
  `check_wave_floor` in `helmholtz_yukawa`; the operator's unit test `levels_near_the_waves_floor_take_no_waves`;
  `tests/helmholtz/names.rs`.
- `tetraleaf-validate`: `Case::wave_floor` (`Kept` in `Case::new`, the library's in `Case::defaults`), `--wave-floor kept|F|default`
  (`helmholtz_flags`), `Row::term_tolerances` and "M2L per level"'s last column "ε_l".
- `tools/helmholtz/tasks/ch2-3j-runs.sh`, `ch2-3j-tables.py`; the report `tetraleaf-validate/results/helmholtz-ch2-3j.md`.
- No CONVENTIONS change; Laplace untouched (Helmholtz operator and builder only); no dependency; no `tetraleaf-plan` change.
- Data movement: none (a choice of M2L per level from agreed inputs; no exchange or transfer changes).

## Tests that prove it
- Unit: `WaveFloor::below_range` at the band's edge and F's; `wave_levels` with ε_l by hand on Yukawa and complex k at 10⁻⁸,
  1.5·10⁻⁸, 2·10⁻⁸, 10⁻⁷, under Auto and PlaneWave, against Kept's levels; the operator built with the setting agrees (`check`).
- FMM (`helmholtz_yukawa`, `check_wave_floor`): the sparse sphere at κD = 1000, 10⁻⁸, 2 points per leaf leaves some levels' waves
  out, every level's precision Kept's but those `below_range` reads, within the bound against the direct sum; at 10⁻⁷ and the dense
  sphere at 10⁻⁸ none, Kept's output bit for bit; 2 threads and the one-rank FMM bit for bit (1, 2, 4 ranks).
- Names: the round trip of `WaveFloor`.

## Checks
`/verify`: fmt, Clippy (default, workspace), docs, `cargo test --workspace` at opt-level 1, the Helmholtz MPI executables at 2 and 4
ranks, `repo-checks.py`, `bash -n` of the runs script, the tables script's `selftest`.

## Machine runs
Kathleen (accuracy, 1 × 40, AVX-512): `ch2-3j-runs.sh verify [edge] dense avx2` at ε = 2·10⁻⁸, 1.5·10⁻⁸, 10⁻⁸, each case under
`--wave-floor default` and `--wave-floor kept`, one setting per launch:
- `verify`: CH2.3i's set (W1, W3 at 10⁵ with 2 and 4 points per leaf, κD 30–1000, both densities), which holds the trees nearest
  F (W1@4 at κD 1000, W1@2 at 300);
- `dense`: W1, W3, W4's Plummer and clusters at the default leaves, κD 30–1000, the constant density;
- `edge` (F = 1500's run): W1@2 and @4 at κD 500 and 700, both densities;
- `avx2`: the miss with AVX2's class (`--p2p avx2`).
The M6 (accuracy only, done): the census and the two misses under both settings (`~/projects/fmm-archive/m6/ch2-3j/`).

## Reading of the pass (fixed before the Kathleen runs)
Within: §9.1's sampled ℓ2 of ∇φ (and φ) at most ε and the worst box at most 100 ε (`helmholtz_boxes`, every point the reference),
the box bound gated at κD ≤ 500 and reported above. The miss passes if W1@2 at κD = 1000, 10⁻⁸ is within ε at the samples under the
default on AVX-512 and AVX2 (and NEON, the M6). The dense trees pass "none" if every `dense` launch and every `verify` launch whose
levels are not `below_range` prints the same degrees and errors under both settings; a launch that changes is read on the same
measures (within, and against Kept's), its evaluation seconds reported against Kept's (one launch each, not a decision).

## Calibrations under the old default
The rule changes Auto's M2L on Yukawa levels with ε_l < ε / 100 at ε < 2·10⁻⁸ only. The degree rule's term (CH2.3d1, CH2.3d2,
CH2.3i, CH2.3k), Yukawa's cost model (CH2.1d3b) and the near rules were calibrated on trees whose levels' tightening is at least
0.017 (the census: the default and 16 points per leaf), so they keep their M2L and bits; the sparse trees that change were never a
calibration's. The degrees do not move (a level's degree is the rule's either way; Kept raises a waves level to 32 only where its
degree is lower, and these levels' are higher).

## Constraints and risks
- Constraint 9: a function of k, the level's ε_l (the degree rule's, from agreed inputs) and ε; the builder and the operator read
  one `wave_levels`.
- Constraint 2: no new collective; the plan and the exchanges unchanged.
- Constraint 1: Laplace untouched.
- Risk: RCR's precision loss at strong damping (option 2's finding) applies to Yukawa too: the miss's worst box rises 20.5 → 44.7 ε
  (within the bound; κD = 1000 is outside the gated range).

## Decisions taken as recommended (standing rule, 2026-12-17)
1. The rule: option 1 (Yukawa, ε < 2·10⁻⁸, ε_l < ε / F), over options 2–5; F = 100 refuted by Kathleen 694095, F = 1500 from the
   second census, taken as measured (the standing rule: where a run refutes a recommended option, take the measured one).
2. Complex k's miss (W1@2, 30 + 1000i, 10⁻⁸, and at 3·10⁻⁸, 1.04 ε at the samples): a limit of the defaults, the waves kept (RCR
   worse over every point), and a follow-up roadmap line for a tighter quadrature below 10⁻⁸ (CH6.1j, off the list).
4. `check_wave_floor` exercises the mechanics under a named F = 1000 on the sparse sphere (its tightest wave level t = 8.2·10⁻⁴;
   F = 1500 leaves nothing out on a tree that small, and at κD = 2000 the tightest levels are pruned or past the damping bound);
   the default's value is the unit test's and the campaign's.
3. The census measure `Row::term_tolerances` kept in the harness (a column after the existing ones).

## Members of the work (checkpoint)
- Done: the censuses and the misses on the M6; the rule (F = 1500), its setting and plumbing, the harness's setting and column;
  the unit test; `check_wave_floor` (1, 2, 4 ranks); `/verify` on the M6; Kathleen 694095 (F = 100, refuted); the draft PR #437;
  the report draft, the roadmap's CH6.1j and decision row, the proposal's amendment.
- Next: Kathleen 694100's tables into the report (§4), the roadmap tick, progress, the PR ready and merged.

## Pending runs
- Kathleen 694100 (singlenode, node-c11a-057, `run.sbatch`: the build, then `REFS=…/runs/ch2-3k/refs
  tools/helmholtz/tasks/ch2-3j-runs.sh /scratch/scratch/ucahtbe/fmm/runs/ch2-3j/k2 verify edge dense avx2`, submitted 2026-12-19
  19:25): F = 1500's verification. Done: 694095 (F = 100, `~/projects/fmm-archive/kathleen/ch2-3j/k1/`).

## Open questions
None (the standing rule).
