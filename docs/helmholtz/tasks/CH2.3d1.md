# CH2.3d1 Yukawa's degrees measured, and a rule in κ a

Started 2026-11-30 on `tbetcke/h-ch2-3d1`. Roadmap: CH2.3d "The calibration of p_l on Yukawa, on
the worst cases", split here by `/next-task`'s size rule into CH2.3d1 (this: the pair and FMM
evidence on Yukawa, a rule fitted to both, opt-in) and CH2.3d2 (the rule on the worst cases the
record names, and the default; the sign-off on the degrees). Proposal: §10 CH2.3; §3.5 (the
calibration "as a function of (k a_l, ε) and the operator … CH2.3 … confirm[s] them in the full
FMM"); §5.5 (Yukawa, pruning); §9.1 (norms, workloads, the box measure); §2 constraints 1, 2, 9;
S7's report `spikes/truncation/SPIKE_REPORT.md` §6 and question 2 (Yukawa's per-pair relative norm
asks 2–2.5× the formula; "let CH2.3 calibrate Yukawa's p in the full FMM with the global norm";
the alternative "an error relative to the undamped scale (for example the kernel at the near-field
distance)").

## Goal

Measure the degrees Yukawa's levels need as a function of (κ a_l, ε), per pair in the near
field's scale and in the full FMM, and fit to both a Yukawa term of `DegreeRule`, opt-in, so that
CH2.3d2 can verify it on the worst cases and make it the default.

## Acceptance (proposal §10, verbatim)

CH2.3: "relative error within target for κ D from 10⁻² to 10³; on pruned levels V, W and X lists
empty and buffers zeroed; the same levels pruned on every rank of a two-rank run; θ_D set".

CH2.3a–c met all but the first clause under the plateau. CH2.3d's *Done when* (the roadmap): "the
relative error within target for κD from 10⁻² to 10³ under the degrees as calibrated (a Yukawa
rule in κ a, or the plateau kept, for sign-off), on the pair evidence and the FMM's", with its Alsos
(the constant density beside the random charges, W2 beside W1, W3, W4, all six ε of D1, the box
measure beside ℓ2, a tree with more plateau levels, W1's constant-density ∇φ misses of CH2.1c and
CH2.3c, a fixed-N W2).

CH2.3d1's part (*Done when*): the pair evidence and the FMM's level scans on Yukawa over κD
10⁻²–10³ and the six ε, both densities; a Yukawa term fitted to cover both (or the finding that the
plateau suffices, with the data); the rule opt-in, and the FMM under it within ε on CH2.1b's 114
cases and on the misses the record names (W1's constant density at 10⁵, default and 16-point
leaves, κD 30–300; at 10⁶, κD = 100, 10⁻⁶). CH2.3d2 takes the rest of the Alsos and the default.

## Read first

- `tetraleaf-exec/src/helmholtz/degree.rs` (`DegreeRule`, `Degrees::resolve_with`: x = Re(k) a, so
  Yukawa sits on the plateau on every level), `pruning.rs`.
- `tetraleaf-ref/src/helmholtz/{leaf,rcr,p2p}.rs`: the `_yukawa` chains (P2M, M2M, M2L, L2L, L2P,
  the direct sum), in f64.
- `tetraleaf-exec/tests/helmholtz/operator.rs` (`yukawa_strong_damping_loss_is_pruned`, G3: the far
  chain's loss over the near chain's output, the measure below).
- `tetraleaf-validate/examples/helmholtz_calibrate.rs`, `src/helmholtz_calibration.rs` (the scans,
  `point:` lines, `fit_branch`).
- Reports: `helmholtz-ch2-1b.md` (the 114 cases), `helmholtz-ch2-1c.md` §3 (W1 at 10⁶),
  `helmholtz-ch2-3c.md` §2–§3 (the misses), `helmholtz-ch3-3.md` (the plateau's calibration),
  `helmholtz-ch4-3c3.md` (a refit on the worst density), `helmholtz-ch4-8a.md` (stacking levels).

## Why the plateau can miss on Yukawa

The plateau was calibrated where the expansions converge geometrically in the ratio of radii
(CH3.3: x ≤ 4 on real k). For k = iκ the addition theorem's terms i_n(κr) k_n(κR) behave as
e^{−κ(R−r)} times a factor that decays like e^{−n²(1/r − 1/R)/(2κ)} only once n² exceeds κ r: the
degree a pair needs, relative to its own field, grows with κ a (S7 §6: 2–2.5× the formula at κ a =
16–32). In the full FMM a far pair's field is damped against the near field, so the global norm asks
less, and pruning drops the levels where the damping wins outright. Between the two, at κ w ≈ 1–3,
neither the plateau nor the damping covers it: that is where the misses lie (CH2.3c §2: κD 30–300 on
W1's constant density, leaves of κ w_leaf of order one).

## Changes

**The pair evidence** (`tetraleaf-validate`, new, MPI-free):

- `tetraleaf_validate::helmholtz_yukawa_pairs`: S7's chains restated on `tetraleaf_ref`'s Yukawa
  operators in f64, in a box of width 1 at κ̂ = κ a (a the circumradius of the M2L level's box):
  - C1: P2M in S at p → M2L to T → L2P in T; C2: P2M in S's children → M2M → M2L → L2L → L2P in T's
    children (the two-level chain, p on both levels);
  - every V offset of the 316 (or the 189 up to the cube's symmetries if the chain is symmetric,
    checked first), placements uniform and corners (S7's worst at low frequency), real charges in
    [−1, 1], potentials and gradients at the targets;
  - the error in **the near scale**: the ℓ2 error at T's targets over the ℓ2 of the same sources'
    direct field at the targets moved into the box face-adjacent to S (offset (1, 0, 0)), for φ and
    ∇φ (G3's measure; on the leaf level it is the near field the FMM's norm divides by, on a coarser
    level it is pruning's reference shape, e^{−κ w} / w, conservative). The per-pair relative norm
    (S7's) printed beside it.
  - `smallest_degree` as `helmholtz_calibration::Curve`'s (three degrees in a row), at ε/2.
- Example `helmholtz_yukawa_pairs` (not registered): `--ka` list (default 10⁻³, 0.01, 0.1, 0.3, 1,
  2, 3, 4, 6, 8, 12, 16, 24, 32), `--eps`, `--chain c1,c2`, `--placements`, `--threads`; Markdown
  with a `pair:` line per (chain, κ a, ε) for the fit.

**The FMM's level scans** (`helmholtz_calibrate`):

- On Yukawa (`--kd 0 --kim κ`) a level's x is κ a_l (the `point:` kind `yukawa`, so `fit` and
  `refit` of the real-k rule never read them); `--min-x` on κ a; `--workload w1:<n>`
  (`Workload::W1n`, CH2.1b's); `--leaf-size n` (`Case::max_points_per_leaf`); pruning off (the
  scans measure the degrees; `Case::new` names it off).
- `fit-yukawa <files…>`: the Yukawa term fitted to the `point: yukawa` and `pair:` lines (below).

**The rule** (`tetraleaf-exec`, `helmholtz::degree` only; Helmholtz code, no Laplace path):

- `DegreeRule::yukawa: Option<YukawaTerm>` (`None` in every existing rule, so the default and every
  rule before keep their degrees bit for bit): with a term, a Yukawa level's degree is
  max(plateau(ε), ⌈plateau(ε) + Δ(κ a, ε)⌉) with Δ ≥ 0 of a form the data decide (the candidates: a
  bump in κ a scaled with L, as Δ = (c₀ + c₁ L) · f(κ a) with f rising from 0 at κ a ≈ 0.5 and
  falling once e^{−κ a} damps the V pairs; or a short table in (κ a, ε) if no closed form covers the
  points within a degree, said in the report). `Degrees::resolve_with` passes κ a on Yukawa.
- `DegreeRule::CH2_3D1` (the plateau with the fitted term), named in `helmholtz_accuracy --rule
  ch2-3d1` and `helmholtz_boxes --rule ch2-3d1`; `DegreeRule::CALIBRATED` unchanged (CH2.3d2 makes
  the term the default, on its sign-off).
- Conventions: none. `tetraleaf-plan`: none. Laplace: none.

**Docs:** `tetraleaf-exec/CLAUDE.md`, `tetraleaf-validate/CLAUDE.md`; the module docs of `degree`; the
report `tetraleaf-validate/results/helmholtz-ch2-3d1.md`; `tools/helmholtz/tasks/ch2-3d1-runs.sh` and
`tools/helmholtz/tasks/ch2-3d1-tables.py` (on `tools/helmholtz/common.py`).

## Tests that prove it

- `helmholtz_yukawa_pairs` unit tests (MPI-free): the chains at a high degree against
  `tetraleaf_ref::helmholtz::p2p::direct_sum` (Yukawa) within 10⁻¹² in the near scale at κ a = 0.1,
  3, 16; the near scale by hand on two charges; the error falls with p; the C1 chain at κ a → 10⁻³
  within S7's real-k curve at k a = 10⁻³ (the Laplace limit) to a degree.
- `tests/helmholtz/degree.rs`: `None` gives every existing rule's degrees (a grid of x and ε, real
  and Yukawa k); `CH2_3D1` never below the plateau, equal to it at κ a ≤ the term's start, covering
  every measured point (`MEASURED_YUKAWA`, the scans' and pairs' degrees as data), monotone in ε;
  real and complex k unaffected by the term.
- The FMM (`tetraleaf-validate`, the harness against the sampled direct sum, §9.1's norms, f64):
  under `--rule ch2-3d1` CH2.1b's 114 cases within ε, and W1's constant density at 10⁵ (default and
  16-point leaves, κD 30, 100, 300, six ε) and at 10⁶ (κD = 100, 10⁻⁶) within ε where the plateau
  missed (Kathleen, below).
- `tests/helmholtz_accuracy.rs`: a smoke run of a Yukawa level scan (W1 at 3,000 points, κD = 30,
  p ≤ 8) checking the `point: yukawa` line's κ a against `Row::circumradii`.

## Checks

`/verify` (fmt; Clippy default, examples, workspace, `+stable`; `cargo test` and `--workspace` at
opt-level 1; docs; the MPI list at 2 and 4 ranks, since `tetraleaf-exec` changes);
`cargo clippy -p tetraleaf-validate --all-targets -- -D warnings`;
`RUST_MIN_STACK=8388608 cargo test -p tetraleaf-validate`; `cargo test -p tetraleaf-exec --test
helmholtz degree`.

## Machine runs

- The M6 (no timing, sandboxed is fine): the pair sweep (`helmholtz_yukawa_pairs`, f64, every κ a
  and ε, C1 and C2). Minutes.
- Kathleen, `singlenode`, 1 × 40, slow nodes excluded (no timing decided here):
  - `scans`: level scans on Yukawa, pruning off: W1 (`w1:100000`), W3 (`w3:100000`), W4's sphere
    and clusters at 10⁵, and W1 and W3 at 10⁵ with 16 points per leaf; κD 0.01, 0.1, 1, 3, 10, 30,
    50, 100, 300, 1000; both densities; ε 10⁻³…10⁻⁸ (one scan covers the six: the curve to ε/2 of
    the smallest).
  - `verify`: `helmholtz_accuracy --rule ch2-3d1` and the default on CH2.1b's 114 cases and W1's
    constant density at 10⁵ (both trees) and 10⁶ (κD = 100), the six ε, pruning at the default.

## Constraints and risks

- Constraint 9: the term reads κ, the level's width and ε only. Constraint 2: degrees agree on every
  rank (the same function). Constraint 1: no Laplace code or default changes, so no D9.
- **A wider scope widens the verification set** (H6 gate): the term raises degrees on Yukawa only,
  where CH2.1b, CH2.1c and CH2.3c measured the plateau; their misses are in `verify`. The cases left
  out by the scope here (W2, a refined tree, the box measure at every ε) are CH2.3d2's, named there.
- **Pair and FMM evidence, both** (H6 gate): the term is fitted to cover both; where they disagree
  (the pair asks more than the FMM, as S7's norm did), the report says which binds and why.
- **The worst case the record names** (H4 gate): W1's constant density with 16-point leaves is the
  worst named (2.84 ε at κD = 100); it is in `scans` and `verify`. W2 and the refined cap go to
  CH2.3d2 with the default.
- Risk: the near scale is a choice of norm; CH2.3d1's FMM scans decide where it disagrees, and the
  report gives both.
- Risk: the term raises degrees where pruning already removes the levels (κ w ≫ 1): the term's fall
  in κ a is fitted on the scans, where a pruned level is no point at all.

## As built (2026-12-01)

Where the work departed from the plan, and why:

- **The term's form.** The scans (Kathleen jobs 677775–677776 and 677975–677978; 1,763 points, six
  trees, both densities, κD 10⁻²–10³) put every excess above +1 on the constant density, every one
  above +2 on W1 with 16-point leaves, levels 5 and 6; at matched κ a the excess differs by κD (κ a ≈
  0.65: −2 on level 2 at κD = 3, +5 on level 6 at κD = 50), and level 6 needs +0, +2, +3, +5, +5, +8
  over the plateau at 10⁻⁶ at κD 3, 10, 30, 50, 100, 300 (κ a from 0.04 to 4.1), +3 already at
  κ a = 0.4, where damping does nothing. A table in (κ a, ε), the plan's candidate, zigzags (+8 in
  (4, 6], −1 in (6, 8]) since one tree's deep levels fall into bands. Our reading, not measured
  directly (one tree's deep levels: "deepest level" and κ a₀ are not separated; CH2.3d2's refined
  tree tests it): ε is relative to the field's norm, and the constant density's field shrinks from the domain's coherent sum to a sum
  over a ball of radius about 1/κ, by about κ a₀ (a₀ the domain's circumradius); random charges, whose
  far field cancels with or without damping, show at most +1. The term is therefore two constants: the
  plateau at ε_l = ε min(1, exp(c₂ κ a) / max(1, c κ a₀)), c = 0.5, c₂ = 0.15, on a coarse grid the
  least c without a miss of its own and at it the largest c₂ (`ch2-3d1-tables.py fit`, not the plan's
  `helmholtz_calibrate fit-yukawa`). It covers every point but the
  plateau's own two (+1 at 10⁻⁶, random charges, κ a₀ = 0.009 and 0.87, where c κ a₀ ≤ 1 and the term
  is the plateau). `degree_for` takes the domain's circumradius; constraint 9 holds (k, the domain, ε).
- **The pair evidence** measures a pair against its own near scale, which has no domain in it, so it
  cannot show the norm's effect, and its rise with κ a runs against the term's κ a side (which loosens
  ε_l as κ a grows); in absolute terms its degrees are about twice the rule's at every κ a (S7's gap).
  So it does not enter the rule, and `MEASURED_YUKAWA` holds the scans' degrees only (the plan: "the
  scans' and pairs'"). Where the two disagree (the pairs ask up to +5 at κ a = 16–32 and 10⁻⁸; the
  FMM's level scans 9–18 below the rule there), the FMM's measure binds: it is ε's. A sign-off
  question.
- **W3 with 16-point leaves** was scanned again (jobs 677975–677978) with the other levels held at the
  plateau at 10⁻¹⁰ (36) instead of S7's 10⁻⁸ degree (46), levels with κ a < 0.25 skipped and every
  scan from degree 3 (`SCAN_ARGS`), after the first jobs ran out of time on it (an hour a launch). The
  cheaper hold reproduced W1@16's κD = 30 constant scan point for point (29 of 29; the 30th, degree 3 at
  10⁻³, lies below the new first degree). κD = 0.1 was not scanned on any tree (`verify` runs it).
- **Tests not built as planned:** the C1 chain at κ a = 10⁻³ against S7's real-k curve (the chains
  are checked against the direct sum instead, at offset (2, 0, 0) to 10⁻¹⁰, the corners converging a
  decade per seven degrees); the harness's smoke run of a Yukawa level scan checking the `point:
  yukawa` line's κ a against `Row::circumradii` (`check_yukawa_rule` checks the rule's degrees per
  level instead; the scans' κ a₀ = κ a_l 2^l matches `resolve_with`'s √3 r_0, which
  `ch2_3d1_reads_the_domains_circumradius` checks by hand). Added beyond the plan:
  `ch2_3d1_reads_the_domains_circumradius` (the self-review).

## Pending runs

None: the scans (677775–677776, 677975–677978) and the verification (678098–678101) ran (report §1).

## Open questions

For sign-off (the report's §6): 1. the rule's form and constants (c = 0.5, c₂ = 0.15), opt-in until
CH2.3d2; 2. the FMM's level scans binding where the pair evidence asks more (κ a = 16–32); 3. random
charges paying 1.09–1.22× (geometric means) at κD ≥ 10; 4. proposal §3.5's "(k a_l, ε) … not per kD band" amended for
κ a₀ on Yukawa.

Signed off 2026-12-01 by the user (#286): "Q1-4 as recommended". Proposal §3.5 and §5.5 amended,
with a line in Appendix A.
