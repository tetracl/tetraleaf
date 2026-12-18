# CH5.2 Damping-dependent truncation and bound

Started 2026-12-05 on `tbetcke/h-ch5-2`. Roadmap: "CH5.2 Damping-dependent truncation and bound. *Done when:*
the error within target for weakly damped cases. Also (A12): checked with the constant density beside the
random charges, on W2, at all six ε of D1, with the box measure beside ℓ2. Also (B19): the constant density's
all-target ℓ2 beside the samples. *Needs:* CH5.1, CH0.6." Proposal: §10 CH5.2; §3.5 ("Complex k", the term
`CH5_1B_COMPLEX`), §3.6 ("Complex k", S6's factor), §5.6, §9.1 (the norms, the box measure, the 1.1 ratio as
amended at CH5.1c2); §2.

## Goal
Show, under today's defaults, that the FMM is within target on weakly damped complex k, where the
high-frequency levels run the diagonal form, or find the case and the level that is not.

## Acceptance (proposal §10, verbatim)
"error within target for weakly damped cases"

Read with the roadmap's two Alsos (A12: the constant density beside the random charges, on W2, at all six ε
of D1, with the box measure beside ℓ2; B19: the constant density's all-target ℓ2 beside the samples) and
§9.1: within target is the relative ℓ2 of φ and ∇φ at the samples ≤ ε and the worst box of the deepest
level ≤ 100 ε; the diagonal form's ratio against the form off read as signed off at CH5.1c2 (1.1×, with the
error it adds at most 0.1 ε).

"Weakly damped": η = Im k / Re k ≤ 0.1, S6's weak case (`spikes/diagonal/SPIKE_REPORT.md`, η = 0.1: most
classes pass; η = 1: none below the pruning cut, proposal §3.6 and §5.6: "only weakly damped ones use
them"). The report shows per case that a level runs in regime H (the classes taken), so that the cases do
test the high-frequency levels.

## Where the record stands
The truncation and the bound are already damping-dependent:
- the degrees: CH5.1b's term `CH5_1B_COMPLEX` (ε_l = ε min(1, e^{0.10 Im(k) a} / min(100, max(1, 12 Im(k)
  a₀))), the waves at ε_l), the default since 2026-12-05;
- the bound: S6's factor e^{Im(k)(|t| + 2a)} (CH5.1c2 kept it; the radii's factor refuted in the FMM);
- the diagonal form's grid (2P − 1)(4P − 3) and bandwidth 2P − 2 follow P_l, so they read the damping
  through the degrees.

CH5.1b and CH5.1c2 ran the defaults on W1 (§9.1's N, Im kD ∈ {1, 3, 10, 30, 100, 300}), W1@16 and W2 at
10⁵ points (Im kD ∈ {1, 10, 30, 100, 300}), both densities, D1's six ε, on AVX-512, AVX2 and NEON: no run
outside target under S6's factor (CH5.1c2 §2). What none of them ran, and this task does:
1. **The weak end of the term's ramp, Im kD < 1.** The term tightens by max(1, 12 Im(k) a₀): 1.04× at
   Im kD = 0.1 (W1's a₀ = √3/2 for D = 1), 3.1× at 0.3, 10.4× at 1. Without it (CH5.1b's default) the
   constant density missed marginally at Im kD = 1 (up to 1.23 ε, 3 runs per x86 class and 8 on NEON), and
   the ramp was kept on that evidence (CH5.1b's question 3). Between real k (within target, CH5.1c2 §7) and
   Im kD = 1 nothing has run.
2. **W2 at §9.1's N** (A12): CH5.1b and CH5.1c2 ran W2's sphere at 10⁵ points, under-resolved from Re kD ≈
   100 (§9.1's N(W2) is 3.2·10⁶ at kD = 500).
3. **The all-target ℓ2** (B19): `helmholtz_boxes` prints it ("all φ, ∇φ") where the reference covers every
   point (N ≤ `--full-max`, 200,000 by default); no report has stated it for complex k.
4. **W3 under complex k**: no task has run the volume workload with Im k > 0.

## Read first
- `tetraleaf-validate/results/helmholtz-ch5-1b.md` (§1, §3, §6, §10 question 3), `helmholtz-ch5-1c2.md` (§1,
  §2, §4, §7); `docs/helmholtz/tasks/CH5.1b.md`, `CH5.1c2.md`.
- `tetraleaf-validate/examples/helmholtz_boxes.rs` (options, the reference, the columns, `--diagonal`).
- `tools/helmholtz/tasks/ch5-1c2-runs.sh`, `ch5-1c2-tables.py`; `tools/helmholtz/common.py` (`boxes_runs`,
  `boxes_regimes`, `boxes_classes`).
- `tetraleaf-exec/src/helmholtz/degree.rs` (`ComplexTerm`, `CH5_1B_COMPLEX`).

## Changes
- `tools/helmholtz/tasks/ch5-2-runs.sh`: stages `smoke`, `weak` (the weak grid on every tree), `all` (the
  all-target references on the larger W1 and W2 cases), on CH5.1c2's script's pattern.
- `tools/helmholtz/tasks/ch5-2-tables.py` on `tools/helmholtz/common.py`: summary per class and tree, the runs
  outside target, the worst by Im kD (the ramp), the all-target ℓ2 against the samples, the classes and
  regimes per case, the 1.1 ratio with the added error. Anything a second script needs goes into
  `common.py` with a `selftest` case.
- Report `tetraleaf-validate/results/helmholtz-ch5-2.md`.
- No library code, public API, table, convention or dependency change planned. If a case misses, the remedy
  (a term's constant, the ramp, the factor) is a rule change: it needs pair and FMM evidence (below) and goes
  to the user before it is adopted.

## Tests that prove it
No Rust change is planned, so no new Rust test. The evidence is the machine runs against the direct sum in
f64 (`tetraleaf_ref::helmholtz::p2p::direct_sum` through `helmholtz_boxes`' reference): at every point for
N ≤ 200,000 (W1@16, W2 at 10⁵, W1 at Re kD ≤ 100) and for the `all` stage's cases, else §9.1's 1,000
samples plus two targets per box of the deepest level. `ch5-2-tables.py` has a `check` mode that reads the
outputs back (every launch's run count, the reference line, no unparsed row), and `common.py selftest` runs
if `common.py` changes.

## Checks
`/verify` (a docs and scripts change: fmt, the docs and what `/verify` picks for the files changed);
`python3 tools/helmholtz/common.py selftest`; `bash -n` and a `DRY_RUN=1` listing of the runs script; a smoke
run of the script on the M6 (accuracy, seconds; not a timing run).

## Machine runs
All `helmholtz_boxes` on one rank with every core, complex charges, `--m2l defaults` (every setting the
library's: `CH5_1B_COMPLEX`, pruning on, Auto with the waves and the time rule, S6's factor), `--diagonal
off,default` (the ratio's reference and the default), D1's six ε, both densities, references cached per
case. Accuracy only; nothing in them is a time a decision rests on.

- `smoke`: W1@16 at 100 + 0.3i, 10⁻⁶ (a check of the script).
- `weak`: Re kD ∈ {30, 100, 300, 500} × Im kD ∈ {0.1, 0.3, 1, 3, 10, 30, 50} with η ≤ 0.1 (22 values of k:
  30 + {0.1, 0.3, 1, 3}i, 100 + {…, 10}i, 300 + {…, 30}i, 500 + {…, 30, 50}i), on five trees: W1 and W2 at
  §9.1's N, W1@16 and W2 at 10⁵ points (the all-target trees, CH5.1c2's), and W3 at 10⁶ points (§9.1's
  under-resolved W3). 2 densities × 22 × 5 = 220 launches per class.
- `all` (B19, the constant density): W1 at 300 + {0.3, 3, 30}i and 500 + 10i (CH5.1a's worst W1 case),
  and W2 at 300 + 3i, with `--full-max` above N (every point; the reference about 20 s per 10¹¹ pairs on
  40 Kathleen cores, so 500 + 10i about 2.2 h). AVX-512 and NEON; the all-target ℓ2 is a property of the
  measure, and the samples' errors per class come from `weak`.
- Machines (constraint 9; the time rule, Batched's crossover and the waves' costs read `Isa`, so the errors
  are run on each class): Kathleen `singlenode` 1 × 40 AVX-512 (native) and AVX2 (`--p2p avx2`), the slow
  c11b-004 and -013 excluded, each class's `weak` in two jobs (the full-N trees; the 10⁵ trees and W3);
  locust 1 × 72 NEON. Outputs outside the trees (`runs/ch5-2/<class>` at the root on Kathleen, beside the
  synced copy on locust), archived to `~/projects/fmm-archive/<machine>/runs/ch5-2/`.
- It decides: within ε and the 100 ε box on every weakly damped case and class; the ramp's weak end; the 1.1
  ratio (with the added error); the all-target ℓ2 against the samples.

The plan's rules (next-task §3):
- **A wider scope widens the verification set.** This task widens no bound; it runs the cases the record left
  out for the scope signed off: Im kD < 1 (CH5.1b ran from 1), W2 at §9.1's N (CH5.1b and CH5.1c2 at 10⁵),
  W3 (never run on complex k), the all-target ℓ2 (never stated for complex k).
- **Pair evidence and FMM evidence, both.** No rule changes unless a case misses. If one does, a remedy needs
  the per-level scans (`helmholtz_calibrate --scan levels` on the case, CH5.1b's `scans` stage) beside the
  FMM's runs before the PR asks to adopt it.
- **A bound is checked on the worst case the record names.** The constant density (CH4.3c3, CH5.1b: the
  degrees' worst), W2 with the constant density at kD = 500 (the H4 gate's worst box, 76.3 ε at 10⁻⁷), W1@16
  (B19's case), over D1's whole range (Re kD up to 500, the six ε).
- **A default that changes re-opens the calibrations made under it.** None planned. If the PR proposes one,
  it lists the calibrations measured under the old one (CH5.1b's term was fitted under S6's factor and the
  waves at ε_l).
- **A rule that reads the machine class runs its worst cases on every class.** Every `weak` launch runs on
  AVX-512, AVX2 and NEON.

## Constraints and risks
- Constraint 1: Laplace is not touched (scripts, a report, records). Constraint 9: nothing new reads the
  charges. Constraint 2: no new code path.
- Risks: a miss at Im kD 0.3–1 where the ramp tightens by 3–10× only (then the ramp's slope or its start is
  the question, with CH5.1b's scans on the case); W2 at full N may bind where 10⁵ did not (more levels, the
  cap's leaves); W3's leaves on levels of k a ≥ 2.8 under damping; the full-N W2 launches at kD = 500 take
  about 5 min each, so the full-N job is the longest (estimated 4–5 h per class).

## Pending runs
None: every run below finished (2026-12-06 12:15, 688216 last); outputs archived under
`~/projects/fmm-archive/kathleen/runs/ch5-2/` and `~/projects/fmm-archive/locust/runs/ch5-2/`.

- Kathleen 688205 (build, smoke; node-c11b-017): done, both steps passed.
- Kathleen `weak` (submitted 2026-12-05, `run.sbatch`, 6 h, slow nodes excluded; outputs
  `runs/ch5-2/<class>` at the root): 688212 AVX-512 W1 and W2 at §9.1's N; 688213 AVX2 the same
  (`P2P=avx2`); 688214 AVX-512 W1@16, W2 at 10⁵, W3 at 10⁶; 688215 AVX2 the same. Kathleen `all`: 688216
  (AVX-512). Decides: within target on every weak case per x86 class; the all-target ℓ2.
- 688212 and 688213 reached the 6 h limit with 33 of W2's 44 launches done (all exit 0): W2's reference at
  Re kD = 500 (526,251 of 3,188,840 targets) takes 3,377 s on 40 Cascade Lake cores, about 3,530 s a launch
  (NEON: 1,056 s a launch). The 11 left per class (500 + 0.3i constant, 500 + {1, 3, 10, 30, 50}i) rerun
  in 688323 (AVX-512) and 688325 (AVX2), `--time=02:00:00`, `TIMEOUT=5400`, reading NEON's references:
  the cache's header names the case, not the machine class, and the copy matches it. NEON's and
  AVX-512's references of 500 + 0.1i (random) differ by 1.2·10⁻¹⁵ (φ) and 4.6·10⁻¹⁵ (∇φ) in relative ℓ2,
  far below 10⁻⁸.
- locust (NEON, 1 × 72): `smoke weak all` detached from 2026-12-05 22:20 (PID 2174926), outputs
  `/data/ucahtbe/fmm/runs/ch5-2/neon`, log `neon.log` beside it.

- Done 2026-12-06: 688214 (node-c11a-061), 688215 (-077), 688323, 688325 (-077) passed; locust's run passed (226
  launches, every one exit 0). `all` on AVX-512: 688216 (node-c11a-061); W1 at 300 read NEON's references, W1
  500 + 10i and W2 300 + 3i computed their own (the x86 trees are one level shallower there, so the header's
  level differs).

## Results
Report `tetraleaf-validate/results/helmholtz-ch5-2.md`: within ε and the 100 ε box in all 3,960 runs of the defaults
(and the form off), worst ℓ2 0.733 ε, box 65.5 ε; the ramp's weak end at the level of real k; A12 and B19 done; the
1.1 ratio as read at CH5.1c2 holds. No rule changed. The tables script gained a `worst` mode (the worst runs per
class with their cases), which the report needed.

## Open questions
Signed off 2026-12-06, "Q1-3 as recommended" (proposal §5.6 amended, CH5.3's Also added).
The report's §9, for sign-off: (1) close CH5.2 with no rule changed, proposal §5.6's last sentence amended;
(2) the references shared across classes accepted; (3) the all-target ℓ2 reported beside the samples, not gated.
