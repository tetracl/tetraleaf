# CH2.1d3c1 Yukawa's near-rule constants

Started 2026-12-03 on `tbetcke/h-ch2-1d3c1`. Roadmap: "CH2.1d3c1 Yukawa's near-rule constants" (H2,
priority list item 15; CH2.1d3c split on 2026-12-03 into c1, the constants, and c2, the V rule priced by
the M2L the operator runs). Proposal: no §10 row (CH2.1d was added at CH2.1b); §2 (constraints 1, 2, 9);
§5.5 (Yukawa); §6.3 (the builder). Sources: CH4.0d2's and CH4.0d3's reports and records (the complex
path's `VCosts` and `WxCosts`), CH2.1d3a's and CH2.1d3b's (Yukawa's Auto, `YukawaM2lCosts`), CH2.4b's
(Yukawa's P2P per pair against Laplace's).

## Goal

The V, W and X near rules on Yukawa read constants measured on Yukawa's own path (real arithmetic, one
plane, the exponential P2P), per machine class, in place of the complex path's.

## Acceptance (the roadmap's *Done when*; no proposal §10 row)

"`VCosts` and `WxCosts` for Yukawa per machine class (x86 on Kathleen, NEON on locust; the P2P per
interaction, M2P and P2L per point, the M2L per pair of Rotation, Batched and the waves on Yukawa's
one-plane path), fitted as CH4.0d2 and CH4.0d3 fitted the complex path's; the V, W and X rules on Yukawa
read them (real and complex k unchanged, bit for bit); the FMM's times under the defaults against the
complex path's constants on CH2.1b's cases (one setting per launch, ABBA), the errors within
`NEAR_ERROR_BOUND` of the rules off, and the constant density's worst cases within ε and the box bound.
*Sign-off:* the constants." With constraint 1: no Laplace path changes.

## What the record shows

- Since CH2.1b Yukawa's near rules read `v_costs(isa)` and `wx_costs(isa)`, the complex path's: its P2P
  per interaction is complex charges with gradients (6.5 ns x86, 14.0 NEON), its M2L per pair two planes
  (Rotation 800 + 6.0 (p+1)³, Batched 0.25 (p+1)⁴ on x86). Yukawa's path is real: one plane in and out,
  one real column per real charge vector; its P2P (`evaluate_yukawa`, CH2.4b) carries an exponential.
  Both sides of each crossover change, so the ratio may move either way; only a measurement says which.
- CH2.1d3b's builder prices Yukawa's wave candidates under Auto as the Batched rule's M2L
  (`v_crossover(&v_cost_model, cheapest, …)` with x86's or NEON's complex `VCosts`), grouped per
  (parent, source). That structure stays here (CH2.1d3c2 changes it); only the constants change.
- `YukawaM2lCosts` (CH2.1d3b) already models Yukawa's level calls: Rotation t a q² + P (b + c q³),
  Batched q⁴ (P (a + b/max(m̂, ½)) + c t + 316 d): its per-pair parts are an independent check of the
  fitted M2L constants.
- CH4.0d2 fitted the M2L constant per pair from the time a converted pair saved (rule off against rule
  on, per level, medians over levels with ≥ 100 pairs removed) and the P2P from the time per interaction
  added; CH4.0d3 fitted P2L and M2P per point from the table "Leaf operators" (W and X rule off), a + b
  (p + 1)². The harness has every table (`--levels`: "M2L per level", "Near pairs", "Leaf operators").
- Kathleen runs a setting 1.09–1.20× slower the second time in a launch (CH4.3b2c §6): every time a
  constant rests on comes from a launch of one setting.

## Changes

### `tetraleaf-exec` (the Helmholtz builder only)

- `YUKAWA_V_COSTS_X86`, `YUKAWA_V_COSTS_NEON` (`VCosts`) and `YUKAWA_WX_COSTS_X86`,
  `YUKAWA_WX_COSTS_NEON` (`WxCosts`), documented with their runs; `v_costs_for(kind, isa)` and
  `wx_costs_for(kind, isa)` (Yukawa's on `WavenumberKind::Yukawa`, else `v_costs(isa)`,
  `wx_costs(isa)`). `v_costs(isa)` and `wx_costs(isa)` stay the complex path's (unchanged API).
- The builder reads `v_costs_for(k.kind(), isa)` and `wx_costs_for(…)` unless named:
  `HelmholtzFmmBuilder::wx_costs(Option<WxCosts>)` beside `v_costs` (for the tests and the harness's
  comparison), `HelmholtzFmm::wx_crossovers()` (the agreed [W, X] per level, as `v_crossovers`).
- Without gradients the P2P is charged `V_P2P_POTENTIAL_SHARE` of its time; on Yukawa its own share if
  the calibration measures it (`--no-gradients` runs), else the complex share, said so in the docs.
- Docs: the `fmm` module's near-rule paragraphs, crate `CLAUDE.md`.

### `tetraleaf-validate`

- `Case::wx_costs` (`HelmholtzFmmBuilder::wx_costs`, `None` in `Case::new` and `Case::defaults`) and the
  example's `--near-costs machine|complex,…` (each run with the near rules' constants of the machine
  class for k's kind, the library's, or the complex path's named on Yukawa; the column "M2L" ending
  `/nearcx` with the complex path's). `tests/helmholtz_accuracy.rs`: `complex` on Yukawa runs and names
  the complex constants; `machine` the default's checksum.

### `tools/helmholtz/`

- `ch2-1d3c1-runs.sh` (stages below) and `ch2-1d3c1-tables.py` on `common.py` (`fit`: the V constants
  from rule-off/rule-on pairs per level, CH4.0d2's method, and the W/X constants from "Leaf operators",
  CH4.0d3's, with `YukawaM2lCosts`' per-pair parts beside; `time`; `accuracy`; `worst`). What it needs
  beyond `common.py` and another script also needs goes into `common.py` with a `selftest` case.

No convention, no dependency, no `tetraleaf-plan` change; Laplace untouched.

## Tests that prove it

- `tests/helmholtz/v_crossover.rs`: Yukawa's constants' crossovers by hand per class (V for Rotation,
  Batched and the waves, W and X at p = 7, 15, 32); `v_costs_for`/`wx_costs_for` Yukawa's on Yukawa and
  `v_costs`/`wx_costs` bit for bit on real and complex k; the constants positive and ordered as fitted.
- `tests/helmholtz_fmm.rs` `check_yukawa_near_costs` (Yukawa's cube at κD = 1 and clusters at κD = 30,
  rules of the cost model): the agreed V and W/X crossovers the Yukawa constants' by hand
  (`v_crossovers`, `wx_crossovers`), the complex constants named giving the complex crossovers, the
  errors within `NEAR_ERROR_BOUND` of the rules off, 2 threads and the one-rank FMM bit for bit; real
  and complex k's crossovers unchanged (`check_defaults`' sphere: the complex constants').
- Real and complex k bit for bit: every existing check (their builders read the same constants), and
  the harness's checksums on CH2.1b's real-k smoke cases against `main`.

## Checks

`/verify` (fmt; Clippy default, examples, workspace and `+stable`; docs; the default and workspace
tests at opt-level 1; the MPI list at 2 and 4 ranks; `helmholtz_fmm` at one rank, opt-level 0, its time
recorded). No manifest change (`cargo deny` not needed).

## Machine runs

`tools/helmholtz/tasks/ch2-1d3c1-runs.sh <out> <stage…>`, one rank, release, BLAS threads 1, Yukawa as
`--kd 0 --kim κ`, real charges, gradients, the library's degrees and pruning; one setting per launch for
every time read, ABBA; on Kathleen `singlenode` ≤ 6 h, slow nodes c11b-004 and c11b-013 excluded, out-dir
at the root's `runs/ch2-1d3c1/` (outside the synced tree); on locust behind the quiet gate (`GATE=1`).

- `calibrate` (Kathleen 1 × 40, locust 1 × 72), round 1, before the constants: W1, W3 and W4's cube,
  sphere, Plummer sphere and clusters at 10⁵, κD = 1, 10, 100, ε = 10⁻³, 10⁻⁶, 10⁻⁸, the library's leaf
  size and 64, `--near-wx off`, `--near-v off` and `inf` each in its own launch, under `rotation` and
  `batched-fused` (and `planewave` at 10⁻⁶ and 10⁻⁸), `--levels --evaluations 2`; a subset with
  `--no-gradients` (the P2P's potential share). Fits: P2P ns per interaction, M2L µs saved per V pair
  removed per (method, p), P2L and M2P ns per point a + b (p + 1)².
- `accuracy` (Kathleen, and locust after the self-review; errors, may share launches): CH2.1b's 114 cases under the defaults with
  `--near-v off,cost --near-wx off,cost` (rules off against Yukawa's): within ε, within 1.1× the rules
  off's or each miss named.
- `time` (Kathleen and locust, after the constants): the 114 cases under the defaults, `--near-costs
  machine` against `complex`, one setting and ε per launch, A B B A, `--evaluations 2`; and `large` (W1,
  W3, the cube and the clusters at 10⁶, κD = 1, 10, 100, ε = 10⁻³, 10⁻⁶, 10⁻⁸) the same (run on both).
- `worst` (Kathleen; accuracy): `helmholtz_boxes --m2l defaults` on CH2.3d2's trees (W1 at 10⁵ with 16
  points per leaf, W2 at n = 10⁵ with the cap at 10× and 100×), κD = 3, 30, 100, 300, 1000, the constant
  density, D1's six ε: within ε and the box bound (36.05 ε at CH2.1d3b).
- The M6: none unless the user gives the go-ahead for a timing run.

What they decide: the constants per class, and whether Yukawa's constants are adopted (their times
against the complex path's on the 114 cases and at 10⁶, within the errors' bound).

## Constraints and risks

- Constraint 1: no Laplace code (the Helmholtz builder, the harness, `tools/helmholtz/`, docs).
- Constraints 2 and 9: the constants are per machine class and agreed over the ranks (minimum crossover,
  as now); the plan and the output stay deterministic and the one-rank FMM's on P ranks.
- Real and complex k: their constants and their plans unchanged, bit for bit.
- The wider scope (a rule's range moves for Yukawa): the verification set is the 114 cases (CH2.1b),
  the 10⁶ trees (CH2.1d3a's and CH2.1d3b's `sweep-large`) and the constant density's worst cases
  (CH2.3d2's trees, CH2.1d3b's worst box 36.05 ε), each run here.
- Risk: on Yukawa the pairs converted move with damping (pruned levels have no V lists); the fits'
  levels must cover p from the plateau's lowest (10⁻³) to 10⁻⁸'s. The marginal per pair under
  Batched depends on the columns (m̂), as on the complex path: the median over levels, as CH4.0d2.
- Risk: the gain may be small (the crossover ratio may move little); the sign-off then decides whether
  Yukawa's constants are adopted for consistency or the complex path's kept.

## Pending runs

None. Done (report §1): Kathleen 687127 (`calibrate`, `potential`), 687188 (`accuracy`, `time`, `large`,
`worst` at the constants as built; 687159 ran them with the first W and X fit, set aside); locust
`calibrate`, `potential` (d5c0f619), `time`, `large` and `accuracy` (abd9917f; a first `time` round at
db7b055a stopped and set aside). Raw outputs: `~/projects/fmm-archive/{kathleen,locust}/runs/ch2-1d3c1/`.

## Results

- Constants (thread-ns, q = p + 1): x86 P2P 4.4 (share without gradients 0.79), Rotation 1700 + 4.2 q³,
  Batched 0.16 q⁴, waves 50 q_w², M2P 580 + 27.3 q², P2L 330 + 8.2 q²; NEON P2P 9.0 (0.76), Rotation 270 +
  1.46 q³, Batched 0.059 q⁴, waves 15 q_w², M2P 15.0 q², P2L 75 + 4.7 q².
- Time against the complex path's constants (147 cases, ABBA): 0.992× Kathleen, 0.990× locust.
- Accuracy: within ε everywhere; errors within 1.034× the complex constants' on x86, NEON up to 3.2× at
  4·10⁻⁵ ε; against the rules off 1.063× (x86) and 1.020× (NEON) at the same M2L per level, ten and eleven
  cases above 1.1 where Auto's choice after the plan changes the M2L (above 1.1 under the complex constants
  too); the worst box 36.05 ε, unchanged.
- Real and complex k: `main`'s checksums on 12 runs.

## Open questions

The report's §6, signed off 2026-12-03, the user on #293: "Q1-2 as recommended":
1. Adopt Yukawa's constants (recommended), or keep the complex path's on Yukawa.
2. Accept the cases above 1.1× the rules off as named, with their comparison an Also of CH2.1d3c2
   (recommended).
