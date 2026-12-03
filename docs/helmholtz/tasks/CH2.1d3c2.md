# CH2.1d3c2 The V rule on Yukawa priced by the M2L the operator runs

Started 2026-12-03 on `tbetcke/h-ch2-1d3c2`. Roadmap: "CH2.1d3c2 The V rule on Yukawa priced by the M2L
the operator runs" (H2, priority list item 15; CH2.1d3c split on 2026-12-03 into c1, the constants, and
c2, this). Proposal: no §10 row (CH2.1d was added at CH2.1b); §2 (constraints 1, 2, 7, 9); §5.5 (Yukawa);
§6.3 (the builder). Sources: CH2.1d3a's report §7.2, CH2.1d3b's §4.3, CH2.1d3c1's §4.2 and its
self-review (the roadmap's four Alsos); CH4.3b2b's and CH4.3b2d's records (`VAfterPlan`, `VRaisedPrice`).

## Goal

On Yukawa under Auto, the V rule prices each level by the M2L the operator then runs on it (waves,
Batched or Rotation), and groups per (parent, source) only where the waves run, instead of pricing every
candidate as the Batched rule's M2L before the operator's choice.

## Acceptance (the roadmap's *Done when*; no proposal §10 row)

"The two Alsos above (CH2.1d3a's §7.2: a level priced at Batched's cost where Auto then runs Rotation;
CH2.1d3b's §4.3: wave candidates priced as the Batched rule's M2L and grouped per (parent, source) where
the model then drops them) priced by the M2L the operator runs (a second plan, as `VAfterPlan`'s, or a
rule the plan can read) or accepted with their measured cost; the FMM's times against CH2.1d3c1's on
CH2.1b's cases and CH2.1d3b's sweep (the 1.22× case, NEON's 0.60× PlaneWave cases), the errors within
`NEAR_ERROR_BOUND`, the one-rank FMM bit for bit. Also (from CH2.1d3c1, its §4.2): ten cases on x86 and
eleven on NEON of CH2.1b's 114 err above 1.1× the rules off, within ε (at most 0.22 ε), each where Auto's
choice after the plan takes another M2L on some level (waves dropped for Rotation at p_l) once the V rule
removed pairs: compare at the same M2L per level, or price so that the choice holds. Also (from
CH2.1d3c1's self-review): `raised_crossover` on Yukawa under named PlaneWave divides the complex path's
`DiagonalCosts::plane_wave` by Yukawa's P2P. *Sign-off:* the pricing." With constraint 1: no Laplace
path changes.

## What the record shows

- The builder decides the V rule before the plan (`fmm.rs`, the crossovers): on Yukawa under Auto a
  level within the Batched crossover degree is priced at Batched's per-pair cost (`v_crossover`), a wave
  candidate (`wave_levels`) as the Batched rule's M2L too, grouped per (parent, source) (`v_group`).
  The operator decides each level's M2L after the plan, from the plan's V lists (`LevelShape`'s m̂ for
  Batched against Rotation, CH2.1d3a; `YukawaM2lCosts` on (t, P, m̂) for the waves, CH2.1d3b).
- So the plan and the choice disagree in three ways: (1) priced at Batched, run on Rotation (m̂ below m*
  after the plan): too few pairs convert (CH2.1d3a §7.2, up to 1.048× Rotation's evaluation); (2) priced
  at Batched, run on the waves: too many convert (NEON's W3 and cube at κD = 1, 10⁻⁶: 467,038 pairs where
  PlaneWave's plan converts none, PlaneWave 0.60× the rule); (3) grouped per (parent, source), run on
  Batched or Rotation: other pairs than the per-pair rule (up to 1.219×, AVX2, W1 at κD = 30, 10⁻⁶).
- The direction of each correction reinforces the choice that caused it: (1) more conversions lower m̂,
  so Rotation stays the cheaper; (2) fewer conversions add V pairs, which the waves (per box) carry
  cheaper than Batched (per pair); (3) on a level without waves the per-pair rule converts the pairs
  whose M2L costs more than their P2P. A second plan priced by the first plan's choice, with that choice
  held, is therefore a consistent plan; re-choosing on the second plan's shapes is not needed and could
  in principle cycle.
- `VAfterPlan` (CH4.3b2b) builds a second plan after the operator, raising crossovers only, so that its V
  lists lie within the first plan's (the operator's buffers were sized from it). Case (2) lowers a
  crossover and case (3) changes the grouping, so a second plan here must come before the operator's
  build, which then sizes its buffers from it.
- `HelmholtzOperator::unbuilt` builds no table; its choice per level is `Kernel::level_degrees` (the
  waves' choice) and `select_tables`' Batched selection (`BatchedM2l::select_within`, the dense budget
  from the finest level up), both functions of the settings and the shapes (`with_level_shapes`,
  `with_diagonal_shapes`). The shapes feed only the choices; the buffers come from the plan's own
  counts (`with_plane_wave_boxes`, `with_rcr_levels`, `with_diagonal_sources`).
- The waves' price per pair after a choice: `v_after_plan_crossover`'s `Waves` takes the complex path's
  `DiagonalCosts::plane_wave` per box over the level's pairs, and `raised_crossover` the same (the fourth
  Also). On Yukawa the operator's own model is `YukawaM2lCosts::waves_level` (t (a q³ + b W q) + c P W at
  p_w): its mean per pair is the price that matches the choice.
- CH2.1d3c1 §4.2's cases above 1.1× the rules off: each changes some level's M2L between the rules off and
  on (the waves kept with the rules off, dropped with them on). The proposal's comparison (CH4.0d2's)
  holds a rule against the setting it changes; under Auto on Yukawa the setting is no longer one M2L.

## Changes

### `tetraleaf-exec` (the Helmholtz builder and operator only)

- `YukawaVPrice` (`HelmholtzFmmBuilder::yukawa_v_price`, `HelmholtzFmm::yukawa_v_price`): `Before`
  (CH2.1d3b's and CH2.1d3c1's: the Batched rule's M2L on every level within its crossover and on the
  candidates, grouped per (parent, source) on the candidates; the default until the sign-off) and
  `Chosen` (this task's): on Yukawa under Auto with `VNear::CostModel`,
  1. the first plan as `Before`;
  2. its shapes (`LevelShape`, `DiagonalShape`, summed over the ranks as now) give the operator's choice
     per level: an unbuilt operator with every setting, asked for its M2L per level without tables
     (`HelmholtzOperator::planned_m2l`, new, doc-hidden or public: `Kernel::level_degrees` plus the
     Batched selection `select_tables` makes, factored so that both read one function);
  3. each level's crossover from that choice, as the setting that runs its M2L prices it: a level that
     keeps its waves as under named PlaneWave (the waves' per-pair constant at p_w, `v_crossover`, and on
     a raised level under `VRaisedPrice::PerBox` at least the per-box price of the counted leaves from
     Yukawa's own model, `yukawa_raised_crossover`; grouped per (parent, source)), Batched's and
     Rotation's pair at the degree given from Yukawa's `VCosts` (per pair); agreed over the ranks (min).
     (As built; the plan first named the waves' mean per pair of `YukawaM2lCosts::waves_level`, which
     prices unraised levels' per-box part too. Named PlaneWave's pricing was kept so that a level with
     waves is priced alike under either setting; the report says what it leaves out.)
  4. where any level's price or grouping differs from the first plan's on a level that holds an occupied
     leaf on some rank and is not pruned (self-review: empty and pruned levels made needless second
     plans), a second plan on a fresh
     `BoxIndex::of_octree`, and the plan-dependent counts (level boxes, RCR levels, diagonal sources,
     the leaf-pair counts of `VAfterPlan`) from it; every rank builds it or none;
  5. the operator built with the first plan's shapes (so its choice is the one priced) and the second
     plan's buffer sizes; `HelmholtzFmm::level_shapes`, `diagonal_shapes` report the shapes the choice
     read; `HelmholtzBuildTimings::replan` gains the second plan's time (`yukawa_replan` or in `plan`).
  Real and complex k, named M2L settings and `VNear` other than `CostModel` ignore the setting (bit for
  bit). `VAfterPlan` still applies on top (opt-in).
- The fourth Also: on Yukawa `raised_crossover`'s per-box waves cost is `YukawaM2lCosts`' per-box part
  at p_w (a q³ + b W q, W the level's wave count) in place of the complex path's
  `DiagonalCosts::plane_wave`. (`v_after_plan_crossover`'s `Waves`, of the opt-in `VAfterPlan`, keeps
  the complex path's per-box cost on Yukawa: a measurement tool, left as it is.) Changes the
  plan of Yukawa under named PlaneWave below 10⁻⁶ (`VRaisedPrice::PerBox`), nothing else; the report
  measures it.
- Docs: the `fmm` module's V-rule paragraphs, crate `CLAUDE.md`.

### `tetraleaf-validate`

- `Case::yukawa_v_price`, `Row::{yukawa_v_price, replanned}`, the example's `--yukawa-v before|chosen`
  (name suffix `/vchosen`), the M2L per level column already there.

### `tools/helmholtz/`

- `ch2-1d3c2-runs.sh` (stages `accuracy`, `time`, `large`, `sweep`, `sweep-large`, `fixed`, `worst`) and
  `ch2-1d3c2-tables.py` on `common.py`.

Conventions: none. Dependencies: none. `tetraleaf-plan`: used, not changed.

## Tests that prove it

- `tests/helmholtz/v_crossover.rs`: the Yukawa waves' price per pair against `YukawaM2lCosts` by hand;
  `raised_crossover` on Yukawa from Yukawa's per-box cost by hand; real and complex k unchanged.
- Operator: `planned_m2l` equals `m2l_on` after `build_tables` on every level, for Yukawa under Auto
  (free waves, dear waves, a split by named costs, a sparse level that falls to Rotation, a budget that
  refuses Batched) and for real k (unit or `tests/helmholtz/plane_wave.rs`).
- `tests/helmholtz_fmm.rs` `check_yukawa_v_chosen` (Yukawa's term scenarios and the cube at κD = 150,
  the cost model's V rule):
  - `Before` named: the default's output bit for bit (until the sign-off flips the default; then the
    reverse);
  - `Chosen`: the operator's M2L per level is the one the crossovers were priced on; each level's
    crossover by hand from it; grouping only on the levels that keep the waves (the per-pair rule's V
    pair count elsewhere); a second plan exactly where some price changed (`replanned`), none where every
    choice matches its price (dear waves with every level within Batched's m*: none);
  - the errors within `NEAR_ERROR_BOUND` of the rules off where the M2L per level is fixed (free waves,
    dear waves, named costs that split: the rules off's choice the same, asserted) and within ε
    everywhere;
  - 2 threads and the one-rank FMM bit for bit;
  - real and complex k (`check_complex_near_costs`'s cube) the setting's output unchanged, bit for bit.
- `tetraleaf-validate`'s `check_near_costs` extended: `--yukawa-v chosen` on Yukawa's clusters, its M2L
  per level reported, `Before`'s checksum without a second plan, within ε (the rules off may run another
  M2L per level, so the 1.1× bound is the FMM test's, where the M2L per level is the same).

## Checks

`/verify` (fmt; Clippy default, examples, workspace, `+stable`; docs; `cargo test` and `--workspace` at
opt-level 1; the MPI list at 2 and 4 ranks; `helmholtz_fmm` one rank at opt-level 0 timed); real and
complex k: `main`'s checksums on the harness (`helmholtz_accuracy`, 12 runs).

## Machine runs

Kathleen (1 × 40, AVX-512 and `--p2p avx2`; singlenode, slow nodes excluded) and locust (1 × 72, NEON),
every time from a launch of one setting, ABBA; Yukawa as `--kd 0 --kim κ`, real charges, the library's
degrees and pruning:

1. `accuracy`: CH2.1b's 114 cases under `auto-pw` with the near rules off and on, `Before` and `Chosen`;
   the M2L per level of each; the cases above 1.1× named with their M2L per level.
2. `fixed`: the same 114 under named Rotation and named PlaneWave, rules off and on: the bound at a fixed
   M2L per level (the third Also's comparison).
3. `time`: the 114 cases, `Chosen` against `Before` (CH2.1d3c1's default), and `large` the 36 at 10⁶.
4. `sweep` and `sweep-large`: CH2.1d3b's sweep (10⁵ and 10⁶; W1, W3, W4's cube and clusters, κD 1–300,
   10⁻⁶ and 10⁻⁸) under `Chosen`, `Before`, Auto without waves and PlaneWave: the 1.22× case (AVX2, W1 at
   κD = 30, 10⁻⁶) and NEON's 0.60× cases (W3 and W4's cube at κD = 1, 10⁻⁶) named.
5. `worst`: the constant density's worst cases (CH2.1d3b's 90; worst box 36.05 ε) under `Chosen`: within
   ε and the box bound (the bound's worst case the record names).
6. The second plan's build time (`replan`) on the 114 and the 36, against the build.

What they decide: whether `Chosen` replaces `Before` as the default (question 1); how the bound is read
under Auto on Yukawa (question 2).

## Constraints and risks

- Constraint 1: no Laplace path (the Helmholtz builder and operator only; `tetraleaf-plan`,
  `driver.rs`, `pipeline.rs` untouched). Constraint 2: every decision from agreed shapes and costs, every
  rank builds the second plan or none. Constraint 7: the first plan is dropped before the second is
  built. Constraint 9: the choice and prices from k, the degrees, the tree and the machine class.
- Risk: the second plan's cost (a plan build, about a tenth to a third of the build at 10⁶): reported;
  built only where a price changed.
- Risk: the choice held from the first plan may differ from the operator's choice on the second plan's
  shapes (argued not to by direction; measured: the report counts the levels where it would).
- Risk: the waves' mean per-pair price over-prices pairs on levels whose boxes keep V rows after the
  conversions (the per-box part is not saved); the sweep shows it.

## Pending runs

None. locust round 2 (c5ae09d6, after the wave counts' fix: `GATE=1 tools/helmholtz/ch2-1d3c2-runs.sh
/data/ucahtbe/logs/ch2-1d3c2/neon-r2 time sweep sweep-large`, 2026-12-03 16:50–18:30, 1,176 launches, none
failed) gave NEON's build figures (report §2.3).

Done: Kathleen 687210 (`accuracy`, `fixed`, `time`, `sweep-large`, `worst`, `sweep`), 687209 (AVX2 sweeps),
687224 (`raised`, `main` 78368d28 against the branch), 687225 and 687226 (the timings again after c5ae09d6);
locust rounds 1 (`accuracy`, `time`, `sweep`, `sweep-large`, `fixed`) and 2. Raw outputs:
`~/projects/fmm-archive/{kathleen,locust}/runs/ch2-1d3c2/`.

## Results

The report, `tetraleaf-validate/results/helmholtz-ch2-1d3c2.md`:
- `Chosen` evaluates 0.97–0.98× `Before` on every class (NEON's named cases 0.68–0.70×, AVX2's 0.81×) and is
  far less often above 1.10× the best setting; its second plan costs one plan build (build 1.20–1.32× on
  x86 and 1.36–1.42× on NEON, build plus one evaluation 1.08–1.15× and 1.23–1.28×; repaid after a median
  3.5–7 evaluations on x86, 19–36 on NEON).
- Within ε everywhere; the near rules within 1.060× (x86) and 1.034× (NEON) the rules off at a fixed M2L per
  level; tighter than `Before` at the rules off's M2L under Auto; the cases above 1.1× change some level's M2L.
- Yukawa's own per-box price under named PlaneWave: evaluation 0.968× `main`'s, errors at most 1.006×.
- The first round built raised levels' quadratures serially for their wave counts (named PlaneWave's
  "counts" 0.136 s against 0.010 s on `main`; inside `Chosen`'s "replan"): c5ae09d6 counts them on the pool
  or reads the operator's cache, and the timings were run again.

## Open questions

The report's §6: (1) the pricing: `Chosen` opt-in with CH2.1d3c3 off the list (recommended), or the default;
(2) `NEAR_ERROR_BOUND` read at a fixed M2L per level (recommended); (3) Yukawa's per-box price under named
PlaneWave adopted (recommended). Signed off 2026-12-03 by the user, "Q1–3 as recommended".
