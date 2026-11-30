# CH2.3c θ_D calibrated, and pruning by default

Started 2026-11-29 on `tbetcke/h-ch2-3c`. Roadmap: "CH2.3c θ_D calibrated, and pruning by default"
(item 15 of the priority list; CH2.3 split into CH2.3a–d on 2026-11-29). Proposal: §10 CH2.3 (its
first and last items: within target for κD from 10⁻² to 10³, θ_D set); §5.5 "Pruning", §2
constraints 1, 2 and 9, §9 items 5 and 7, §9.1 (the box measure).

## Goal

Set θ_D of proposal §5.5's pruning rule from the FMM's errors on Yukawa's workloads, measure what
pruning gains and what the pruned levels still cost (their translation tables, the exchanges'
zeros), and make pruning the default on Yukawa with a tolerance.

## Acceptance (proposal §10, verbatim)

CH2.3: "relative error within target for κ D from 10⁻² to 10³; on pruned levels V, W and X lists
empty and buffers zeroed; the same levels pruned on every rank of a two-rank run; θ_D set".

CH2.3c takes θ_D and the first item under pruning (the roadmap's *Done when*): θ_D set from the
FMM's errors on W1, W3 and W4 for κD from 10⁻² to 10³ at all six ε of D1 (10⁻³ to 10⁻⁸), the
constant density beside the random charges, the box measure beside ℓ2; the time and memory gained;
pruning the default on Yukawa with a tolerance. Its Alsos: G3 (RCR's loss under strong damping is
pruned by θ_D, shown on the operator test's far chain), and the pruned levels' M2M and L2L tables
and exchanged zeros measured, the tables left out here if they cost, the exchanges by a later task
(`tetraleaf-plan`'s interface). The degrees on Yukawa's worst cases are CH2.3d's.

## Read first

- Proposal §5.5, §9.1; `docs/helmholtz/tasks/CH2.3a.md` (the rule's reading of w_leaf, the coarsest
  occupied leaf level); `tetraleaf-validate/results/helmholtz-ch2-1b.md` §2 (Yukawa within ε,
  0.27 ε at most, the plateau's degrees) and `helmholtz-ch2-1c.md` §3 (the constant density on W1
  at 10⁶, κD = 100, 10⁻⁶: ∇φ 2.6 ε, CH2.3d's).
- `tetraleaf-exec/src/helmholtz/pruning.rs`, the builder's pruning step (`fmm.rs`, step after the
  routes) and `HelmholtzOperator::with_pruned_levels`.
- `tetraleaf-validate/src/helmholtz_accuracy.rs` (`Case`, `Row`, `remote_multipoles`,
  `table_levels`, `memory`), the examples `helmholtz_accuracy` and `helmholtz_boxes`.
- `tetraleaf-exec/tests/helmholtz/operator.rs`, `yukawa_chains_against_the_direct_sum` (the far
  chain at κD = 100 held to `STRONG_DAMPING`).

A first estimate (by hand, for the grid; the runs decide): the rule bounds the kernel at the pruned
level's width against the kernel at the leaf width. With random charges the far field adds
incoherently and the rule's ratio is about the far field's share. With the constant density in a
volume it adds coherently: the far field beyond w is about e^{−κw}(1 + κw) of the whole, which at
κ w_leaf ≈ 1 is up to about 100× the rule's ratio, and at κ w_leaf ≫ 1 far below it. So θ_D may
have to be well below 1 on W3's constant density near κ w_leaf ≈ 1, where the rule's form matters
most; the grid reaches down to 10⁻⁴ for that, and the report says whether one θ_D serves the whole
range or the rule's form should change (a question for sign-off, not a silent edit of §5.5).

## Changes

`tetraleaf-exec` (the Helmholtz modules), `tetraleaf-validate` (the harness), `tools/helmholtz/`.
No `driver.rs`, `pipeline.rs`, Laplace operator, `tetraleaf-plan` or `tetraleaf-octree` change; no
convention; no dependency.

- `tetraleaf_validate::helmholtz_accuracy`: `Case::pruning` (`Option<Pruning>`: `None` the library's
  default; `Some(Pruning::Off)` in `Case::new`, so that the earlier reports' Yukawa runs repeat;
  `None` in `Case::defaults`), `Row::{pruning, pruned_levels}` (as built), and
  `Row::remote_multipoles_by_level` (the multipoles each rank's V and W rows read from other ranks,
  by level, summed: the zeros the exchanges move on pruned levels against all).
- `helmholtz_accuracy` example: `--pruning off|default|θ,…` (each run at each, the outermost loop
  inside the tree's: pruning does not change the tree), the column "M2L" ending `/prune θ:n`
  (θ and the levels pruned) where pruning is named or prunes; with `--levels` a table "Pruning"
  (per run: θ_D, the levels pruned, the agreed leaf level, the remote multipoles by level and the
  pruned levels' share, the pruned levels' translation tables' bytes and thread-seconds from
  `table_levels`).
- `helmholtz_boxes` example: `--pruning off|default|θ,…` (each ε and M2L run at each), for the box
  measure.
- `tetraleaf_exec::helmholtz`: `DEFAULT_PRUNING_THRESHOLD` (θ_D, from the runs); `Pruning`'s
  `Default` and `HelmholtzFmmBuilder::new` take `Threshold(DEFAULT_PRUNING_THRESHOLD)` (Yukawa with a
  tolerance prunes; real and complex k and named degrees prune nothing, as before). If the runs show
  the pruned levels' M2M and L2L tables cost (more than about 1 % of a build), `select_tables`
  leaves them out (`HelmholtzTables` built from the first unpruned level); otherwise recorded.
- `tests/helmholtz_fmm.rs`: `default_builder` names `Pruning::Off` (the settings before, as it names
  the tree and the rules), `check_defaults` asserts the default θ_D, and a Yukawa default check
  (pruning as built from the default, the output the same setting named bit for bit, within ε).
- `tests/helmholtz/operator.rs` (G3): the far chain's loss at κD = 100 measured against the leaf
  width's scale (the near chain's output), below ε at every ε of the test, and `pruned_levels` with
  the chain's geometry pruning level 2 at the default θ_D wherever that loss would exceed θ_D ε.
- Docs: the `pruning` module, the builder, the crate `CLAUDE.md` paragraph, `tetraleaf-validate`'s
  `CLAUDE.md` paragraph.
- `tools/helmholtz/ch2-3c-runs.sh` (stages below) and `ch2-3c-tables.py` (on
  `tools/helmholtz/common.py`: `cells`, `number`, `tables`, the parsers of `helmholtz_accuracy` and
  `helmholtz_boxes`). Report `tetraleaf-validate/results/helmholtz-ch2-3c.md`.

## Tests that prove it

- `tests/helmholtz_accuracy.rs` (`check_pruning`, new): Yukawa on W3 at 3,000 points, κD = 300,
  10⁻⁶, real charges: `--pruning` off and θ_D = 1 (levels pruned, per the rule from the agreed leaf
  level), the remote multipoles by level summing to `remote_multipoles`, errors within ε, and
  `Case::defaults` pruning as the library's default; real k with θ_D named prunes nothing, the
  setting off's checksum.
- `tests/helmholtz_fmm.rs`: the Yukawa default check above (direct sum within the scenario's
  bound; 2 threads and the one-rank FMM bit for bit); every existing check unchanged (they name
  their settings through `default_builder`).
- `tests/helmholtz/pruning.rs`: `Pruning::default()` the default threshold; the doc example.
- `tests/helmholtz/operator.rs`: G3 above.
- If the tables are left out: `tests/helmholtz/pruning.rs` holds the pair bodies on unpruned
  levels to the tables-kept operator bit for bit and no translation table on a pruned level.

## Checks

`/verify` (fmt, Clippy default and workspace, also `cargo +stable`; tests at opt-level 1; docs; the
MPI list at 2 and 4 ranks; the debug run of `helmholtz_fmm` timed against CH2.3b's).

## Machine runs

Kathleen, one node per job (`singlenode`, slow nodes excluded), release builds, BLAS threads 1,
1 × 40 unless named; `tools/helmholtz/ch2-3c-runs.sh`, sync and a dry run before every submit.
Yukawa is `--kd 0 --kim κ`, real charges, gradients, §9.1's 1,000 samples, the library's defaults
named as in CH2.1b (`--m2l auto-pw --diagonal auto --diagonal-build interpolated`, the V and W/X
rules of the cost model).

1. `theta` (accuracy; one launch per workload, κD and density, all ε and θ_D in it): W1's sphere
   (`w1:100000`), W3 (`w3:100000`, which is W4's cube) and W4's sphere, Plummer sphere and clusters
   at 10⁵; κD = 0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000 (3, 30 and 300 added for the transition
   κ w_leaf ≈ 1); ε = 10⁻³ … 10⁻⁸ (six); `--density random,constant`; `--pruning
   off,1e-4,1e-3,1e-2,0.1,1,10`. Decides θ_D: the largest of the grid with every case within ε and
   at most 1.1× the setting off's error (φ and ∇φ), the constant density included.
2. `large` (accuracy): W3 at 10⁶ (D12's case) at κD = 30, 100, 300, 1000, both densities, six ε,
   the same `--pruning` list. Confirms 1 on a deeper tree.
3. `boxes` (the box measure, one rank × 40 threads, `helmholtz_boxes --m2l defaults`, the full
   reference at 10⁵): W1 and W3 at 10⁵ at κD = 30, 100, 300, 1000, both densities, six ε, off and
   the candidate θ_D (and the next grid point up): the worst box at most 1.1× the setting off's,
   and within 100 ε (§9.1's bound).
4. `time` (one setting per launch, off and the candidate in the order off, on, on, off): W3 and W1
   (`w1:1000000`) at 10⁶ at κD = 30, 100, 300, 1000, ε = 10⁻³, 10⁻⁶, 10⁻⁸, two evaluations, with
   `--levels`: the build, the evaluation, the memory (`Row::memory`), the pruned levels' tables.
5. `ranks` (the exchanges): W3 at 10⁶ at κD = 100, 300, 1000, 10⁻⁶, 40 ranks × 1 thread, off and
   the candidate, one per launch: the remote multipoles by level (the zeros on pruned levels and
   their share), the evaluation, and checksums equal at 1 × 40 (accuracy only, so 4 ranks × 10
   threads may share a launch).

The constant density with complex charges is not run: Yukawa's complex charges are its real path's
two real vectors (CH2.1b), so real charges cover them.

## Constraints and risks

- Constraint 1: no Laplace path (only `tetraleaf-exec`'s Helmholtz modules and the harness).
- Constraints 2 and 9: unchanged from CH2.3a (the levels from k, the domain, ε, θ_D and the agreed
  leaf level); the default only names θ_D.
- Wider scope, wider verification set (H6 gate §7): pruning by default widens Yukawa's FMM from no
  level pruned to every level the rule takes. The earlier Yukawa evidence (CH2.1b's 114 cases,
  CH2.1c's and CH2.1e's) ran unpruned; stage 1 covers CH2.1b's workloads, κD and ε at both
  densities, and stage 2 the 10⁶ case. CH2.1c's ∇φ miss (constant density, W1 at 10⁶, κD = 100,
  10⁻⁶) is CH2.3d's; stage 1 reports its 10⁵ form with and without pruning.
- Pair evidence and FMM evidence: θ_D is a numerical rule. The FMM evidence is stages 1–3; the
  pair evidence is the rule's own bound (the kernel at the pruned level's width over the leaf
  width's) checked against the coherent worst case by hand in the report (the estimate above), and
  G3's far chain.
- A bound on the worst case the record names: the constant density is the worst for a cut by the
  kernel's size (the roadmap); it runs at every κD and ε, with the box measure.
- Risk: no single θ_D may serve both κ w_leaf ≈ 1 and ≫ 1 (the estimate above). Then the report
  proposes the rule's form for sign-off, and the default waits for it.
- Kathleen: one setting per launch for times (CH4.3b2c's drift); accuracy may share launches.

## Pending runs

- Kathleen 677681: the stage `time` at THETA = 0.01,
  W1 and W3 at 10⁶, κD 30–1000, ε 10⁻³, 10⁻⁶, 10⁻⁸, one setting per launch, to `runs/ch2-3c/time-001`.
  Measures the build, evaluation and memory at the default θ_D (677657 measured them at 0.1).
  677682 (`ranks` at 0.01, node-c11b-017) has run; its 4 × 10 checksums are compared with 677681's.

The stage `transition` (added after the self-review: θ_D = 0.1 prunes no level with V pairs
at κD ≤ 30, and the grid's next κD was 100) ran as Kathleen 677676 (W1 and W3 at 10⁵ with 16 points
per leaf) and 677675 (W3 at 10⁶ with 32 and 8): κD = 35, 40, 50, 60, 70, 80, both densities, six ε,
θ_D = 10⁻³ … 1. θ_D = 0.1 passes all 288 cases; on W3 at 10⁶'s constant density it adds up to
0.083 ε (6.6× a φ at 0.011 ε), inside the 0.1 ε allowance (report §2.1).

Run on Kathleen (`singlenode`, c11b-004 and c11b-013 excluded; outputs at the root's
`runs/ch2-3c/<stage>` since the first two jobs, 677621 and 677622, lost theirs to `sync.sh`'s
`--delete` inside the tree; archived in `~/projects/fmm-archive/kathleen/runs/ch2-3c/`):

| job | stages | node | build |
| --- | --- | --- | --- |
| 677625 | theta | node-c11b-037 | 46631582 |
| 677623 | large, boxes | node-c11b-015 | 46631582 |
| 677626 | deep (added: W1 and W3 at 10⁵ with 16 points per leaf, W3 at 10⁶ with 32, κD 1–1000) | node-c11a-079 | 46631582 |
| 677657 | time (THETA = 0.1) | node-c11a-094 | 78da8944 |
| 677658 | ranks (THETA = 0.1) | node-c11b-048 | 78da8944 |
| 677676 | transition (10⁵ trees) | node-c11a-097 | 735c3343 |
| 677675 | transition (W3 at 10⁶) | node-c11b-046 | 735c3343 |
| 677681 | time (THETA = 0.01) | pending | 1395a049 |
| 677682 | ranks (THETA = 0.01) | node-c11b-017 | 1395a049 |

The pass rule as applied (`ch2-3c-tables.py`): within ε wherever the off run is, and φ and ∇φ each
at most max(1.1 × off, off + 0.1 ε) (the additive term keeps cases far below ε from failing on
noise-level ratios). The tables were measured not to cost (≤ 0.93 MB, report §4), so `select_tables`
is unchanged and the planned bit-identity test for left-out tables is not needed.

## Open questions

Signed off (the user on #285, 2026-11-30: "Q1-3 as recommended"): 1. θ_D = 0.1, subject to the transition on W3 at 10⁶
(job 677675, which passed), then amended by the user on #285, 2026-11-30, "Switch to 0.01 as
recommended": θ_D = 0.01 (0.1 spent up to 0.083 ε of its 0.1 ε on the transition; report §2.2); 2. pruning the default on Yukawa with a tolerance; 3. CH2.3e (the exchanges' zeros,
`tetraleaf-plan`'s interface) added off the priority list. Proposal §5.5 amended, Appendix A line.
