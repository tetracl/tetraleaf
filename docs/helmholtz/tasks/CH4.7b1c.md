# CH4.7b1c The time rule's choices scored per level

Started 2026-12-17 on `tbetcke/h-ch4-7b1c` (`/next-task CH4.7b1c`, item 2 of the priority list after H9). Roadmap:
"CH4.7b1c The time rule's choices scored per level" (CH4.7b1 split at CH4.7b1a's plan). Proposal: §10 CH4.7 (the form
chosen per level; this sub-task measures the time rule CH4.7b2 builds on); §2 constraints 1, 9.

## Goal

Measure, on cases outside the time rule's fit, how often its choice per level (the waves, the diagonal form or RCR) is
the fastest of the options it weighs, and what its misses cost, on each machine class. CH4.7b2 then knows which
evaluation costs to trust when it adds the build.

## Acceptance

The roadmap's *Done when*:
- on cases outside its fit (A10: W2; the levels of CH4.6a2 §5–§6), each level in the time rule's range run under each
  form it weighs (the waves, the diagonal form, RCR), three launches per setting;
- the rule's choice scored against the fastest measured, on AVX-512, AVX2 (Kathleen) and NEON (locust);
- the misses and their cost named for CH4.7b2; no default changes.

Review 2026-11-24, A10: "the time rule's choices scored per level on cases outside its fit (W2; the M6 with the user's
go-ahead)". The M6 runs no timing since 2026-12-12; its class is NEON's, which locust measures.

## What the record shows

- The time rule (`HelmholtzDiagonal::Auto`, CH4.3b1; at the resolving degree since CH4.3b2a) was fitted on W1 and W3 at
  one rank, every core (`DiagonalCosts`, x86 on Kathleen, NEON on locust). CH4.3b2a scored it on W1 and W3 at kD = 100–1000
  (`ch4-3b2a-tables.py choices`: within 1.05× of the fastest option).
- CH4.6a2 §5–§6 named levels the rule keeps on the waves where the form ran faster:
  - Kathleen's W3 at kD = 500, 10⁻⁸, level 4 (0.87×);
  - locust's W1 at kD = 200, 10⁻⁷, level 4 (0.61×);
  - locust's W1 at kD = 500, 10⁻⁸, level 5 (0.91×);
  - locust's W3 at kD = 200, 10⁻⁸, level 3 (0.88×).

  Those were single launches with several settings per launch, before B12's one-setting rule.
- W2 (the sphere with a dense polar cap) never entered the fit: its levels' V lists mix W1's sparse surface with a dense
  patch.

## Changes

No library code changes. Tools and the record only:
- `tools/helmholtz/tasks/ch4-7b1c-runs.sh`:
  - every launch is `helmholtz_accuracy --settings defaults --levels --evaluations 2` at one rank with every core
    (Kathleen 1 × 40, locust 1 × 72), one setting per launch, three launches per setting in A B C D, D C B A, A B C D
    order;
  - the settings, CH4.3b2a's four:
    - `defaults-off` (`--diagonal off`: the waves where Auto puts them, RCR elsewhere);
    - `machine` (the library's defaults: the time rule at the class's costs);
    - `form` (`--diagonal-costs form`: the form wherever a class passes, else RCR);
    - `rcr` (`--diagonal-costs rcr`: RCR on every level the rule reaches);
  - `P2P=avx2` names the AVX2 class on Kathleen; `GATE=1` (and the load average) on locust.
- `tools/helmholtz/tasks/ch4-7b1c-tables.py` (imports `common.py`, and `ch4-3b2a-tables.py`'s level logic by import):
  - per (case, setting) each level's M2L seconds, the median of its launches;
  - per level in the rule's range (k a ≥ 2.8) with V pairs, the options and the rule's choice, scored by the option it
    took over the fastest;
  - `choices`, `summary` per class, `named` (CH4.6a2's four levels), `errors` (each forced setting's errors and evaluation
    over the defaults', a check that they ran at matched accuracy), `selftest`.

Bytes moved: none. Conventions, dependencies, `tetraleaf-plan`: none.

## The cases (every class)

- **W2** at kD = 100, 250, 500 and ε = 10⁻³, 10⁻⁶, 10⁻⁸ (nine cases).
- **CH4.6a2's** W1 at kD = 200, 10⁻⁷ and kD = 500, 10⁻⁸, and W3 at N = 10⁶, kD = 200 and 500, 10⁻⁸ (four cases).

That is 13 cases × 4 settings × 3 launches = 156 launches per class.

## Reading (stated before the runs)

- **The measure:** a level's M2L seconds from "M2L per level", the second evaluation's, the median of three launches per
  setting.
- **A hit:** the rule's option's seconds within 1.05× of the fastest option's (CH4.3b2a's `WITHIN`) on that level.
- **Summary per class:** the levels, the hits, the seconds lost over the fastest options and the seconds at them. Levels
  whose fastest option takes below 5 ms are listed but left out of the hits (their launches' spread exceeds 5 %,
  CH4.3b1 §4.3).
- **The four named levels:** each read individually.
- **The errors:** every forced setting within `DIAGONAL_RATIO`/`PLANE_WAVE_RATIO` (1.1) of the rule off's (samples, φ and
  ∇φ), else the level's option is reported as not matched.
- **Output:** no constant changes. The misses (rule's option > 1.05× the best) and their seconds go to CH4.7b2, as an Also
  on its line where they cost more than 5 % of a case's M2L.

## Tests that prove it

The scripts' selftests (`ch4-7b1c-tables.py selftest` on a synthetic output; the runs script's `DRY_RUN`). No library
test: nothing in the library changes.

## Checks

`/verify`'s applicable part: the PR changes tools and docs only, so fmt and Clippy are unaffected but run all the same,
with the scripts' selftests and `shellcheck` where available.

## Machine runs

- **Kathleen** (one node, `singlenode`, the slow nodes excluded): AVX-512 and `P2P=avx2`, one job each.
- **locust:** `GATE=1`, announced to the other sessions first.

## Constraints and risks

- Constraint 9: the scoring reads each class's own rule.
- Constraint 1: Laplace untouched.
- **Risk:** the large cases (W2 at kD = 500, 10⁻⁸) take minutes per launch. The jobs' time limits are set from a first
  launch's time.

## Pending runs

None. Kathleen jobs 693513 (AVX-512) and 693514 (AVX2); locust 17:17–17:40 GMT. Report
`tetraleaf-validate/results/helmholtz-ch4-7b1c.md`.

## Outcome

- Hits (within 1.05× of the fastest option): AVX-512 52 of 53 levels, AVX2 53 of 54, NEON 46 of 51; seconds lost 0.33,
  0.75 and 0.11 against 10.5, 10.0 and 4.7 s at the best.
- Every miss is the waves kept against a faster form at ε ≤ 10⁻⁷, k a 10.8–27.1; five cost more than 5 % of their case's
  M2L (x86's W3 at kD = 500, 10⁻⁸, level 4 on both classes; NEON's W1 at kD = 200, 10⁻⁷, level 4, W3 at kD = 200, 10⁻⁸,
  level 3, W2 at kD = 250, 10⁻⁸, level 4): an Also on CH4.7b2.
- CH4.6a2's four levels confirmed on three launches per setting, each on the class that named it.
- Every forced setting within 1.1× of the rule off's errors. No default changes.

## Deviations

- The self-review's notes: the hit counts also given on levels with more than one option (`summary`'s column); each
  miss's share of its case's M2L printed by the script (`misses`); the errors check stated as one-sided.
- locust's gate read the busy cores over 2 s (`/proc/stat`) rather than the load average, which lags the script's own
  72-thread launches.

## Open questions

None yet.
