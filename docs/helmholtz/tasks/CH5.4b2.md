# CH5.4b2 The term's verification and the default

Drafted on 2026-12-07 as CH5.4b's plan, on `tbetcke/h-ch5-4b` (renamed `tbetcke/h-ch5-4b1`). CH5.4b was split
the same day into CH5.4b1 and CH5.4b2 (the user: "Split: b1 form, b2 verify (Recommended)") after its first
stage found the diagonal form's classes tested at ε adding about ε under damping (`docs/helmholtz/tasks/CH5.4b1.md`,
"How this task came about"). CH5.4b2 takes this plan up from `main` once CH5.4b1 is merged, on its own branch
`tbetcke/h-ch5-4b2`, under CH5.4b1's signed-off candidate (the term's constants and the form at ε_l); every stage
below then runs with `--diagonal level` (or the library's default, once switched), and "the candidate" reads
as that. The code of the default switch drafted here (`CH5_4B_COMPLEX`, `DegreeRule::CH5_1B`, `--rule ch5-1b`
in `helmholtz_accuracy` and `helmholtz_boxes`, and their tests) is kept on the local branch
`tbetcke/h-ch5-4b2-wip` until then; its constants follow CH5.4b1's sign-off.

Roadmap: "CH5.4b2 The term's verification and the default". Proposal: §10 CH5.1; §3.5 ("Complex k"), §5.6,
§9.1, §2. Gate `docs/helmholtz/gates/H5.md` §1.8, §2; review `docs/reviews/2026-12-06-H5.md` M28, M29, A18, A19,
B26.

Runs started under this plan before the split (CH5.4b's binary at d1bc8f50, the form at ε), kept as CH5.4b1's
evidence or cancelled: Kathleen 689048 (AVX-512 `form`, `weak`; cancelled by mistake after 5 `form` launches, the
stage run again under CH5.4b1), 689049 (AVX-512 `ends`, `random`; cancelled after `ends` and part of `random`),
689050–689055 (cancelled before or just after starting); locust NEON `f1000`, `form` and one `ends` launch (the chain
stopped after `form`). Outputs at `runs/ch5-4b/<class>` on each machine.

CH5.4b1's report (`tetraleaf-validate/results/helmholtz-ch5-4b1.md` §11) proposed the model's constants
(`FieldNorm::MODEL`, s = 2/√3, n = 1/√3) with `DiagonalTolerance::Level` as the candidate, in place of CH5.4a's
× 1.5 below; signed off 2026-12-07 (the user: "Q1-3 as recommended"), so the stages take the model wherever
the text below names × 1.5 (√3, √3/2), and report the all-target ℓ2 beside the samples' (its §9). A unit
test of Auto's wave-level choice under `Level`, and f32 under `Level` (D3's floor then reads ε_l), are CH5.4b2's
before the default switches (CH5.4b1's self-review).

## Taken up (2026-12-07)
Taken up from `main` at c7aa99d8 on `tbetcke/h-ch5-4b2`, after CH5.4b1 (#311). The candidate is CH5.4b1's
signed-off one: the model's constants (`FieldNorm::MODEL`, s = 2/√3, n = 1/√3, on CH5.1b's ramp:
S = max(min(100, 10.4 Im kD), min(e^{Im kD}, |k|D/2))) with the form's classes at ε_l
(`DiagonalTolerance::Level`). In the runs: CAND = `--complex norm:12,0.1,100,1.1547005,0.57735027
--diagonal level`; OLD = `--complex scaled:12,0.1,100 --diagonal fmm` (`CH5_1B_COMPLEX` with the form at ε,
the default before this task, named so that no launch reads the binary's default). The sections below
replace the draft's where they differ; the draft's text above is kept as written.

What CH5.4b1 already settled, so that this plan drops it:
- The draft's stage 4 (`form`, A19) on AVX-512 and NEON: CH5.4b1's window ran the model with `--diagonal
  off,level` on both classes (the form at ε_l adds ≤ 0.004 ε, ratio ≤ 1.08; its §6). AVX2's comes from
  stage 1 below, which runs the same way.
- The draft's stage 5 (`f1000`): CH5.4b1 §3 found f = 1000's 10⁻³ misses to be the form at ε (1.0–1.4 ε
  added), gone with the form at ε_l. Not run again.
- The wip branch's `DiagonalTolerance` code: on `main` since CH5.4b1. Only its default switch, `--rule
  ch5-1b` and their tests are taken, with the model's constants.

Where the model departs from CH5.1b's ramp: e^{Im kD} > 10.4 Im kD from Im kD ≈ 3.65 (not the × 1.5's
2.05), and |k|D/2 passes the ramp's cap from |k|D = 200 (S = 500 at 30 + 1000i). Below Im kD ≈ 3.65 the
degrees and waves are the old default's and the change is the form at ε_l alone, which tests every damped
level's classes at a tighter tolerance; so the low end of "the ramp's ends" is Im kD 1 and 2.5 (W1 trees)
and CH5.2's weak cases from Im kD 0.1 (W2, W3).

### Changes (as taken up)
- tetraleaf-exec `helmholtz::degree`: `CH5_4B_COMPLEX` (`CH5_1B_COMPLEX` with `norm: Some(FieldNorm::MODEL)`)
  and `DegreeRule::CH5_1B` (today's `CALIBRATED`). After the runs, for sign-off: `CALIBRATED` takes
  `Scaled(CH5_4B_COMPLEX)` and `HelmholtzFmmBuilder`'s `diagonal_tolerance` defaults to `Level`;
  `Case::defaults` follows (`None`), `Case::new` keeps `Fmm`; `default_builder` in `tests/helmholtz_common/`
  names the old settings where a check's reference needs them.
- Tests (CH5.4b1's self-review): Auto's wave-level choice under `Level` (a unit test against the choice
  at ε where a damped level's ε_l moves it); f32 under `Level` (D3's floor read on ε_l: a damped level with
  ε_l < 10⁻⁴ takes no form in f32; as built the test checks the classes per level, not an f32 FMM's error).
- tetraleaf-validate: `--diagonal fmm` (`DiagonalTolerance::Fmm` named) in `helmholtz_boxes`; `--rule ch5-1b`
  in `helmholtz_boxes` and `helmholtz_accuracy`.
- `tools/helmholtz/tasks/ch5-4-runs.sh`: CAND_FORM and OLD_FORM; `ends`, `random`, `time` name each rule's form;
  `weak` the candidate with `--diagonal off,level` on CH5.2's 22 cases; new stage `ch51b` (CH5.1b's `grid` and
  `w1` under the candidate). `ch5-4-tables.py` modes as the report needs.
- Report `tetraleaf-validate/results/helmholtz-ch5-4b2.md`.

### Machine runs (as taken up)
`CANDIDATE=norm:12,0.1,100,1.1547005383792515,0.5773502691896258` (MODEL's digits, so the default after the
switch is these runs' rule bit for bit), CAND_FORM `level`, OLD `scaled:12,0.1,100` with OLD_FORM `fmm`.
Outputs at the root's `runs/ch5-4b2/<class>` (Kathleen `/scratch/scratch/ucahtbe/fmm/runs/…`, locust outside
the synced tree), archived to `~/projects/fmm-archive/<machine>/runs/ch5-4b2/`. Launches per class:

| stage | what | AVX-512 | AVX2 | NEON | decides |
| --- | --- | ---: | ---: | ---: | --- |
| `window` (`FORM=off,level`, rules OLD and CAND) | W1, W1@16, Re kD 100–500 × Im kD 3–10 | (CH5.4b1) | 160 | (CH5.4b1) | the window and A19 on the third class |
| `ends` | W1, W1@16 at Re kD 100–500 × Im kD 1, 2.5 and Re kD 30–500 × Im kD 500, 1,000; OLD, CAND | 72 | 72 | 72 | the ends, M29's scan, the verified range |
| `random` | W1 random charges, the window's and the ends' cases; OLD, CAND | 116 | 116 | 116 | random charges (A18) |
| `ch51b` | CH5.1b's grid (W1@16, W2, W2x100) and W1 grid (both densities); CAND | 110 | 110 | 110 | CH5.1b's acceptance under the candidate |
| `weak` | W2 at §9.1's N, W3 at 10⁶, CH5.2's 22 weak k, both densities; CAND form off and at ε_l | 88 | – | 88 | CH5.2 under the candidate, the 1.1 ratio |
| `time` | W1 random charges, 7 k × 3 ε, OLD vs CAND, A B B A, one setting per launch | 84 | 84 | 84 (GATE=1) | the cost (B26) |

Kathleen: `singlenode` 1 × 40, c11b-004 and c11b-013 excluded, AVX2 as `P2P=avx2 CLASS=avx2`, one job per
stage and class (each within 6 h; two run at a time). locust: one detached chain per class, `uptime` first,
`time` last with the quiet gate. AVX2 has no `weak` (the plan's stage 7, named in the report).

## Goal
*(Draft of 2026-12-07 for CH5.4a's × 1.5 candidate, kept as written; superseded where "Taken up" above differs: the model's constants, the crossover at Im kD ≈ 3.65, no `form`/`f1000` stages, no `helmholtz_fmm3d` option, report `helmholtz-ch5-4b2.md`, proposal §3.5, §3.6 and §5.6.)*

Verify CH5.4a's signed-off candidate (`FieldNorm { rate: √3, size: √3/2 }` on CH5.1b's ramp, i.e.
S = max(min(100, 10.4 Im kD), min(e^{1.5 Im kD}, 0.75 |k|D))) on everything CH5.4's *Done when* names beyond
CH5.4a, time it against `CH5_1B_COMPLEX`, and make it complex k's default.

## Acceptance (roadmap *Done when*)
"the rest of CH5.4's *Done when* under CH5.4a's signed-off candidate: AVX2 added on the window; the ramp's
ends; the random charges; the error the diagonal form adds (review A19), from CH5.4a §8's margin at 10⁻³
(NEON W1, Re kD 500: f = 1000 misses where f = 300 passes); CH5.1b's runs repeated; the cost against
`CH5_1B_COMPLEX` A B B A on random charges (B26); the scan to Im kD = 1,000 (M29) and the verified range
stated; the candidate the default, proposal §3.5 and §5.6 amended."

CH5.4's *Done when* for the parts named: "a rescan of the window Im kD 3–10 at Re kD 100–500 and of the
ramp's ends (W1 at §9.1's N, the constant density and random charges, D1's six ε, AVX-512, AVX2 and NEON)
within ε in ℓ2 and within §9.1's box bound, with the error the diagonal form adds reported (review A19)".

Within target (§9.1, D1's range): relative ℓ2 of φ and ∇φ at the samples ≤ ε and the worst box ≤ 100 ε
(`helmholtz_boxes`' measure). The diagonal form's added error is read against CH5.1c2's signed-off reading of
`DIAGONAL_RATIO` (1.1× the form off, or the added error at most 0.1 ε).

## Reading of "the ramp's ends"
*(Draft of 2026-12-07 for CH5.4a's × 1.5 candidate, kept as written; superseded where "Taken up" above differs: the model's constants, the crossover at Im kD ≈ 3.65, no `form`/`f1000` stages, no `helmholtz_fmm3d` option, report `helmholtz-ch5-4b2.md`, proposal §3.5, §3.6 and §5.6.)*

The candidate equals the default wherever the ramp is the larger: e^{1.5 Im kD} < 10.4 Im kD up to
Im kD ≈ 2.05, so below that every output is the default's bit for bit (CH5.2 covered Im kD 0.1–1 under it,
CH5.4a the window from 3). The ends are therefore where the candidate departs from the ramp, Im kD ≈ 2–3
(run at 2.5), and where its size term passes the ramp's cap and keeps growing, Im kD ≥ 10 (CH5.1b's grid at
10, 30, 100, 300, repeated here, and M29's 500 and 1,000).

## Read first
- `tetraleaf-validate/results/helmholtz-ch5-4a.md` §2, §5–§8; `docs/helmholtz/tasks/CH5.4a.md`.
- `tetraleaf-validate/results/helmholtz-ch5-1b.md` §1, §6, §9; `tools/helmholtz/tasks/ch5-1b-runs.sh` (`grid`, `w1`).
- `tetraleaf-validate/results/helmholtz-ch5-1c2.md` (the 1.1 ratio's reading), `helmholtz-ch5-2.md` §2 (the
  weak cases), `tools/helmholtz/tasks/ch5-2-runs.sh` (`weak`).
- `tetraleaf-exec/src/helmholtz/degree.rs` (`ComplexTerm`, `FieldNorm`, `CH5_1B_COMPLEX`, `DegreeRule`),
  `tests/helmholtz/degree.rs`, `tests/helmholtz_fmm.rs` (`check_complex_pruning_default`).
- `tools/helmholtz/tasks/ch5-4-runs.sh`, `ch5-4-tables.py`; `tools/helmholtz/ch2-1d3c2-runs.sh` (the A B B A order,
  the quiet gate).

## Changes
*(Draft of 2026-12-07 for CH5.4a's × 1.5 candidate, kept as written; superseded where "Taken up" above differs: the model's constants, the crossover at Im kD ≈ 3.65, no `form`/`f1000` stages, no `helmholtz_fmm3d` option, report `helmholtz-ch5-4b2.md`, proposal §3.5, §3.6 and §5.6.)*

- tetraleaf-exec `helmholtz::degree`: `CH5_4B_COMPLEX` (`CH5_1B_COMPLEX` with `norm: Some(FieldNorm
  { rate: √3, size: √3/2 })`) and `FieldNorm::CH5_4B`; `DegreeRule::CH5_1B` (today's `CALIBRATED`, kept for
  the runs before and after); `DegreeRule::CALIBRATED` takes `Scaled(CH5_4B_COMPLEX)`. Real k and Yukawa
  unchanged bit for bit; complex k's outputs change only where Im kD > about 2.05. Module and item docs.
  Public API: two constants and one rule constant added.
- tetraleaf-exec `tests/helmholtz_fmm.rs` `check_complex_pruning_default`: the waves' term is
  `CH5_4B_COMPLEX`, and the default's degrees at least `CH5_1B`'s.
- tetraleaf-validate `helmholtz_accuracy`, `helmholtz_boxes`, `helmholtz_fmm3d`: `--rule ch5-1b`
  (`DegreeRule::CH5_1B`, the default before CH5.4b), as the earlier rules are named. `Case::new` and
  `Case::defaults` unchanged (the degree rule is `None` in both: the library's).
- tetraleaf-exec `CLAUDE.md`: the builder's defaults line and the degree rule's feature line name
  `CH5_4B_COMPLEX`.
- `tools/helmholtz/tasks/ch5-4-runs.sh`: an `OLD` rule (`scaled:12,0.1,100`, `CH5_1B_COMPLEX` named, so that no
  launch depends on the binary's default) and stages `ends`, `random`, `form`, `f1000`, `weak`, `time` (below);
  `window` already takes `WINDOW_RULES`. `tools/helmholtz/tasks/ch5-4-tables.py` gains the modes the report needs
  (the form's added error, the cost A B B A), on `common.py`.
- Report `tetraleaf-validate/results/helmholtz-ch5-4b.md`.
- After the sign-off: proposal §3.5 ("Complex k") and §5.6 amended inline "(amended at CH5.4b)", with an
  Appendix A line.
- No tetraleaf-plan change, no convention, no dependency.

## Tests that prove it
*(Draft of 2026-12-07 for CH5.4a's × 1.5 candidate, kept as written; superseded where "Taken up" above differs: the model's constants, the crossover at Im kD ≈ 3.65, no `form`/`f1000` stages, no `helmholtz_fmm3d` option, report `helmholtz-ch5-4b2.md`, proposal §3.5, §3.6 and §5.6.)*

- `tests/helmholtz/degree.rs`: `CALIBRATED.complex` is `Scaled(CH5_4B_COMPLEX)`; `CH5_1B` is the old
  `CALIBRATED` field for field; `CH5_4B_COMPLEX`'s S at points either side of its crossings, by hand
  (Im kD 2 and 2.1, the size term at Re kD 30 + 300i); the default's degrees ≥ `CH5_1B`'s on the existing
  grid of (Re kD, Im kD, ε, level), equal where Im kD ≤ 2, at Im k = 0 and on Yukawa.
- `tests/helmholtz_fmm.rs` `check_complex_pruning_default` (2 and 4 ranks): the default's degrees and the
  waves' term are the new term's, within the scenario's bound of the direct sum, the same on every rank.
- tetraleaf-validate `tests/helmholtz_accuracy.rs` `check_defaults` unchanged (Case::defaults is the builder's).
- The four Helmholtz MPI executables at 2 and 4 ranks; the rest of the suite unchanged.
- FMM evidence (the trusted path the f64 direct sum, `helmholtz_boxes`): the machine runs below.
- Pair evidence: CH5.4a's scans showed the candidate short of no level at ε or ε/2 on the window's worst
  cases; `f1000` adds the deepest level's form at 10⁻³. The candidate only tightens ε_l, so its per-level
  degrees are at least the default's everywhere (the degree test above).

## Checks
`/verify` (fmt; Clippy default, workspace all targets, `cargo +stable clippy`, `--features rustfft`; docs
`-D warnings`; `cargo test` and `--workspace` at opt-level 1; the four Helmholtz MPI executables at 2 and 4
ranks). Laplace protection: no Laplace path touched. `ch5-4-tables.py selftest`, `common.py selftest` if it
changes, `shellcheck` and a `DRY_RUN` of every stage.

## Machine runs
*(Draft of 2026-12-07 for CH5.4a's × 1.5 candidate, kept as written; superseded where "Taken up" above differs: the model's constants, the crossover at Im kD ≈ 3.65, no `form`/`f1000` stages, no `helmholtz_fmm3d` option, report `helmholtz-ch5-4b2.md`, proposal §3.5, §3.6 and §5.6.)*

Every launch `helmholtz_boxes`, one rank with every core, complex charges, gradients, `--m2l defaults
--pruning default`, D1's six ε unless named, references cached per case (seeded from Kathleen's
`runs/ch5-1b`, `ch5-2`, `ch5-4a` caches: the references read no class). Rules always named: OLD
(`scaled:12,0.1,100`) and CAND (`norm:12,0.1,100,1.7320508,0.8660254`). Classes: AVX-512 (Kathleen
`singlenode` 1 × 40, native; c11b-004, c11b-013 excluded), AVX2 (the same nodes, `P2P=avx2 CLASS=avx2`),
NEON (locust 1 × 72, `uptime` first). Outputs at the root's `runs/ch5-4b/<class>`, archived to
`~/projects/fmm-archive/<machine>/runs/ch5-4b/`.
1. `window` (AVX2 only; AVX-512 and NEON ran in CH5.4a): W1 and W1@16, Re kD 100–500 × Im kD 3–10, OLD
   and CAND. Decides: the window on the third class.
2. `ends` (three classes): W1 and W1@16, the constant density, at Re kD 100–500 × Im kD 2.5 and Re kD 30,
   100, 300, 500 × Im kD 500, 1,000 (M29), OLD and CAND. Decides: the ends and the verified range.
3. `random` (three classes): W1, random charges, the window's and the ends' cases, OLD and CAND (A18's
   over-solve under both). Decides: the random charges within target.
4. `form` (three classes): W1 and W1@16 at the window's cases, CAND with `--diagonal off` (the form's
   levels on RCR), beside the window's CAND runs (CH5.4a's for AVX-512 and NEON, stage 1's for AVX2).
   Decides: the error the form adds, per class, against the 1.1 ratio's reading (A19).
5. `f1000` (NEON): W1 at 500 + 6i, 7i, 8i, 10⁻³, under f = 1000, f = 300 and CAND, each with the form off
   and on; and `--study m2l` at 500 + 7i under f = 1000. Decides: why a tighter ε_l gave a larger error
   (CH5.4a §8), and whether the candidate needs a cap of S at large ε.
6. CH5.1b's runs repeated (three classes): `RULES=CAND W1_RULES=CAND tools/helmholtz/tasks/ch5-1b-runs.sh <out>
   grid w1` (W1@16, W2 and W2x100 at 10⁵ at Re kD 30–500 × Im kD 1–300; CH5.1a's W1 grid Re kD 10–500, both
   densities): 110 launches per class. Decides: CH5.1b's acceptance under the new term.
7. `weak` (AVX-512 and NEON): CH5.2's trees it alone ran under complex k, W2 at §9.1's N and W3 at 10⁶, at
   its weakly damped k where the candidate departs from the default (Im kD ≥ 3: 30 + 3i, 100 + 3i, 100 + 10i,
   300 + {3, 10, 30}i, 500 + {3, 10, 30, 50}i), both densities, CAND, `--diagonal off,default`. Decides:
   CH5.2's verification (and the 1.1 ratio) under the new default on its own trees. AVX2 not run there; the
   report says so.
8. `time` (three classes; Kathleen one setting per launch, A B B A; locust with the quiet gate): W1 at §9.1's
   N, random charges, at 100 + 5i, 300 + 5i, 500 + 5i, 500 + 10i, 500 + 30i, 500 + 100i, 30 + 300i ×
   ε ∈ {10⁻³, 10⁻⁵, 10⁻⁸}, OLD against CAND, build plus one evaluation. Decides: the cost (B26).

If stage 5 shows the form's error grows with the degree at small k a and the candidate's margin at 10⁻³
rests on it, the report proposes a remedy for sign-off (a cap of S, or the form's own rule), and the
default switch waits for it.

## Constraints and risks
- Constraint 1 (Laplace): no Laplace path. Constraint 2 (determinism) and 9 (a function of k, the domain
  and ε, agreed over ranks): the term reads k and the radii only; checked at 2 and 4 ranks.
- The five rules:
  - Wider scope: the term tightens wherever S grows, beyond CH5.1b's cap from Im kD ≈ 10 (0.75 |k|D, 750 at
    30 + 1000i). The cases earlier reports left out: the window on AVX2, the ends' Im kD 500–1,000 (M29),
    W2 at §9.1's N and W3 under the new term (CH5.2's own trees). All in the runs.
  - Pair and FMM evidence: CH5.4a's scans and stage 5 (pair side), stages 1–7 (FMM side).
  - The worst case the record names: the constant density on W1's sphere (CH5.4a); W2 500 + 0.1i at 10⁻⁷
    for the box (CH5.3; Im kD 0.1, below the crossover, unchanged bit for bit).
  - A changed default re-opens calibrations (CH5.1b §9's list, CH5.4a §8): D8's waves and the raise (read
    p_l and ε_l, unchanged in form; errors in stages 1–7); the diagonal form's time rule and the waves' cost
    model (take p_l as input, not refitted; their errors in stage 4); CH5.1c2's damping factor and the 1.1
    ratio (stages 4 and 7); CH5.2's weak-damping verification (stage 7); CH5.3's FMM3D comparison (ours
    re-measured on CH5.1a's W1 grid in stage 6; FMM3D's side unchanged; the time ratio scaled by stage 8).
    The report says for each whether it still binds.
  - The machine class: the term reads no `Isa`, the tree depth and the form's time rule do; stages 1–4 and 6
    on all three classes, stage 7 on two (named).
- Risk: f = 1000's misses at 10⁻³ (CH5.4a §8) mean a tighter ε_l is not always more accurate; stage 5.
- Risk: the size term's cost at strong damping (S up to 750); stage 8 times 30 + 300i and 500 + 100i.

## Checks run (2026-12-07, M6, load 10–34 from other work)
- `cargo fmt --all -- --check`; `cargo clippy -- -D warnings`; `--examples`; `--workspace --all-targets`;
  `cargo +stable clippy --workspace --all-targets` (exit 0; new cargo's "unused workspace dependency" warnings,
  not this change's); `cargo clippy -p tetraleaf-exec -p tetraleaf-validate --all-targets --features rustfft`;
  `RUSTDOCFLAGS=-Dwarnings cargo doc --no-deps` (after fixing one link): all pass.
- At opt-level 1 (`target/opt1`): `cargo test` 1,587 passed, `cargo test --workspace` 1,631 passed, none failed
  (CH5.4b1: 1,584 and 1,628; three new tests).
- `.github/scripts/run-mpi-tests.sh` at 2 and 4 ranks, opt-level 1: every executable and example passed
  (`helmholtz_fmm` 21.9 / 43.5 s, `helmholtz_m2l` 156.8 / 114.5, `helmholtz_near` 17.4 / 12.2, `helmholtz_yukawa`
  88.5 / 63.8, `mpi_exec`, `mpi_threading`, `invariance`, `mpi_regressions`, the octree examples).
- Debug time: tetraleaf-exec's `helmholtz` executable at opt-level 0 204 s at load 11–15 (CH5.4b1: 165 s at about
  5); the new and changed degree and diagonal tests about 18 s together.
- `ch5-4b2-tables.py selftest`; `shellcheck tools/helmholtz/tasks/ch5-4-runs.sh`; `DRY_RUN` of every stage (M6 and
  Kathleen's login node; counts as the table above).
- Laplace protection: no Laplace path touched (`tetraleaf-exec`'s `helmholtz` module and tests, `tetraleaf-validate`,
  scripts); `mpi_exec`, `mpi_threading` and `invariance` pass at 2 and 4 ranks.

## Runs (done 2026-12-08)
All with the binary and script frozen at 61b2bccd in `runs/ch5-4b2/bin/`; every launch exit 0. Report
`tetraleaf-validate/results/helmholtz-ch5-4b2.md` §1; outputs archived to
`~/projects/fmm-archive/{kathleen,locust}/runs/ch5-4b2/`.
- Kathleen 689337 (AVX-512 `ends`, `random`, `ch51b`, `weak`; node-c11b-030, 4 h 33 min); 689411 (AVX-512 `time`;
  node-c11a-025, 15 min).
- Kathleen 689336 (AVX2 `window`, `ends`, `random`, 107 of 110 `ch51b`; node-c11a-115; cut at 6 h inside one launch,
  its partial output removed); 689431 (AVX2, the last 3 `ch51b` with `SKIP_DONE`, then `time`; node-c11a-115, 24 min).
- locust: `neon.sh` (`ends`, `random`, `ch51b`, `weak`, `time` with `GATE=1`; 470 launches, 2026-12-07 21:34 to
  2026-12-08 01:02), then the old rule on CH5.1a's W1 grid (`CANDIDATE=scaled:12,0.1,100 CH51B_TREES=" "`, 50
  launches) for the report's §7 comparison over all targets.
- After the self-review: `time` with `TIME_CASES="100/2.5 500/2.5"` on all three classes (Kathleen 689445,
  AVX-512 then AVX2, node-c11a-115; locust with `GATE=1`), the form's tolerance alone (the report's §8).

## Open questions
- **Signed off 2026-12-08** (the user: "Q1-3 as recommended"); proposal §3.5, §3.6 and §5.6 amended with
  Appendix A's line. The questions were (the report's §12): (1) the default: `CH5_4B_COMPLEX` with `DiagonalTolerance::Level`
  (recommended), or the old default kept; (2) the proposal's amendments of §3.5, §3.6 and §5.6 (recommended);
  (3) the verified range of the report's §9, W1 at 30 + 1000i (NaN, silently, under both defaults) left to CH5.5
  (recommended).
- **Self-review (2026-12-08):** nothing blocking; the minor findings fixed in the report and docs (the S range at
  Im kD 1,000, the weak stage's run count, the crossover's wording, "nowhere worse" to rounding, the cost estimate
  for CH5.3, the reach of the old default by name in the harnesses, the f = 1000 item of A19, the stale module docs
  and CLAUDE.md line, a `switched` assertion in `the_time_rule_at_the_levels_tolerance`), and the form's tolerance
  alone timed below the crossover (100 + 2.5i, 500 + 2.5i; the report's §8).
- **Finding (2026-12-07, the first NEON `ends` launches): CH5.5's NaN is reachable under the defaults.** W1 at
  §9.1's N (7,162 points) at 30 + 1000i returns NaN at every ε under OLD and CAND alike: levels 0–1 pruned, the
  leaves on level 3 (level 2 on AVX-512 and AVX2 at some ε), level 2 (k a = 6.49) on the diagonal form. With `--diagonal off` it is 2·10⁻¹³ (M6, the
  same binary). The H5 gate (G1) found it on W1@16 with pruning off and called it unreachable under the defaults;
  the leaf level stops the pruning here. Not this task's change (OLD has it); CH5.5's roadmap line takes the case,
  and the verified range this report states leaves it out.
