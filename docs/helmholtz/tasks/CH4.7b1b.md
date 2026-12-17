# CH4.7b1b The tables' build cost per form and level

Started 2026-12-17 on `tbetcke/h-ch4-7b1b` (`/next-task CH4.7b1b`, item 2 of the priority list after H9). Roadmap: "CH4.7b1b
The tables' build cost per form and level" (CH4.7b1 split at CH4.7b1a's plan). Proposal: §10 CH4.7 ("each level's M2L form
chosen on its tables' build plus n evaluations …, the build's constants per machine class"); §2 constraints 1, 9.

## Goal

A model of each M2L family's table build per level, in thread-seconds, with constants per machine class, fitted on
measured builds and checked out of sample, which CH4.7b2 adds to the evaluation's cost when it chooses a level's form.
No default reads it here.

## Acceptance

The roadmap's *Done when*:
- each family's build per level measured against p, k w, the classes and the precision, by a harness that builds the
  tables at one thread outside an FMM, on Kathleen (x86; AVX2 checked to build alike, else its own) and locust. The
  families: Batched's matrices, the plane-wave tables with their quadrature as a term of its own, the diagonal tables,
  RCR's M2L tables and blocks;
- fitted as thread-seconds per level (`TableBuildCosts`, one per machine class in `helmholtz/machine.rs`, read by no
  default);
- checked out of sample on held-out ε and k and on the FMM's own per-level builds of CH4.7a's flagged runs at their
  splits;
- no default changes.

Also, from CH4.7b1a: a level that builds its waves' tables builds its quadrature twice where its count was asked first;
price the second, and say whether the count's quadrature should be handed to the build.

Proposal §10 CH4.7, the part of this sub-task: "the build's constants per machine class".

## What the record shows

- CH4.5 §3.4, CH9.1c §3, CH4.7a §3a: on the flagged small trees, Batched's matrices take 15–106 ms of the build (Kathleen's
  W3 at kD = 10, 10⁻³: 23 ms of 28; W4's sphere: 106 ms of 142). The waves' tables (with their quadrature) are 0.1 ms
  to 41 ms; CH4.7b1a took the 41 ms out where no pair runs. The diagonal tables are small on these cases.
- The operator reports each family's build per level (`TableBuild`, `LevelBuild::seconds`: each part's own clock summed,
  thread-seconds), and the harness prints it ("M2L tables by level", "RCR tables by level"). The RCR tables' per-level
  report holds the translations too, so their M2L part needs its own build to be measured.
- The time rule's costs (`DiagonalCosts`) are wall × threads per level call, idle threads included; the build's
  `LevelBuild::seconds` exclude idle time. CH4.7b2 compares the two: the report states both units, and this task fits
  thread-seconds at one thread, where the two agree.

## Read first

- `tetraleaf-tables/src/helmholtz/{dense.rs (level_parts, matrices), batched.rs, plane_wave/merge.rs (build: node counts,
  then parts), plane_wave/quadrature.rs, diagonal/transfer.rs, diagonal/mod.rs (Conversions::build), mod.rs
  (HelmholtzTables::build, TableChoice)}`.
- `tetraleaf-exec/src/helmholtz/operator.rs`: `select_tables_on`, the per-level reports and getters (`degree`,
  `plane_wave_precision`, `plane_wave_waves`, `diagonal_classes`); `operator_diagonal.rs`: `DiagonalCosts` (the form of a
  per-class constant table); `helmholtz/machine.rs`; `cost/helmholtz.rs` (`HelmholtzCosts`, re-exported from
  `helmholtz::fmm`).
- `tetraleaf-validate/src/helmholtz_accuracy.rs`: `family_tables`, `reduce_table_build` (`seconds_total`, summed over the
  ranks); `tools/helmholtz/cha-7d2-fit.py` (`fit`, its non-negative least squares) and `cha-7d3-fit.py` (its import).

## Changes

1. **`tetraleaf-exec`** (Helmholtz paths only):
   - `TableBuildCosts` in `cost/helmholtz.rs`, re-exported with `HelmholtzCosts`. It holds one constant set per family, in
     thread-ns at q = p + 1:
     - RCR's M2L tables and blocks on a level: c₀ + c₂ q² + c₃ q³;
     - Batched's matrices (their own f64 RCR M2L tables included): c₀ + c₄ q⁴ + c₅ q⁵;
     - the diagonal form's transfer functions and conversions, under the default interpolated build:
       c₀ + c₂ m q² + c₃ m q³ + d₃ q³, m the level's classes;
     - the waves' tables without their quadrature, per precision (iprec 1, 2, 3): c₀ + c₂ q² + c₃ q³ + c_κ |κ| q², κ the
       level's box-width wavenumber (2 k̂_l) and q the waves' degree;
     - the quadrature, per precision: a + b |κ|.

     Every input is known before the tables are built: the planned degrees, precisions and classes, which CH4.7b2 reads.
     Methods give each family's modelled seconds; NNLS may zero a term.
   - `MachineConstants::table_build`, one set per class: x86 measured on Kathleen for AVX-512, AVX2 and the scalar kernel
     (one machine, and no table build reads the ISA; checked below); NEON measured on locust. Public
     `rules::table_build_costs(isa)`, pinned in `tests/helmholtz/machine.rs`.
   - `HelmholtzOperator::modelled_table_builds(&TableBuildCosts) -> ModelledTableBuilds` (doc-hidden, a measurement
     getter): per level the model of the tables built (waves, quadrature, matrices, diagonal; 0 where none), from the
     built operator's degrees, precisions, classes and κ.
2. **`tetraleaf-validate`**:
   - A new MPI-free example `helmholtz_table_build`, one point per launch. It builds a three-level operator (`HelmholtzOperator::unbuilt`,
     unit cube, real k, k = k̂ / r₂), whose level 2 alone has M2L. The family is named: RCR's M2L tables through
     `tetraleaf_tables::helmholtz::HelmholtzTables::build` with only level 2's M2L tables and blocks (no translations);
     Batched, the waves or the diagonal form (`Tolerance(ε)`, the default build) through the operator at one thread.
     It prints one row: family, k̂, κ, p, precision, waves, classes, the family's `LevelBuild::seconds`, wall, bytes; for
     the waves also `Quadrature::new`'s time at the level's κ and precision, timed first in the same launch. Arguments:
     `--family`, `--k-hat`, `--eps`, `--degree` (else the default rule's at x = k̂ √3).
   - `helmholtz_accuracy`: `Row`'s per-family table levels gain the model's seconds (`TableLevel::modelled`); the table
     "M2L tables by level" gains a last column "modelled s" (the class's constants, the largest rank's).
3. **Tools:**
   - `tools/helmholtz/ch4-7b1b-runs.sh`, stages `sweep` (the example's grid below, three launches per point, rounds
     forward, reversed, forward) and `fmm` (`helmholtz_accuracy --settings defaults --levels` on CH4.7a's cases at their
     splits, three launches each, with `P2P=avx2` on Kathleen too);
   - `ch4-7b1b-fit.py`: `fit` (constants per class, CHA.7d2's NNLS by import, weights 1 / seconds), `check` (held-out
     points), `fmm` (the flagged runs' levels against the model), `selftest`; on `common.py`.

Conventions: none. Dependencies: none. `tetraleaf-plan` untouched. Defaults: none read the model. Bytes moved: none.
The degree rule, the time rule and the cost model keep their constants.

## The grid (the example)

Points are (family, k̂, ε), p the default rule's at x = k̂ √3, unless named.
- **Fit set:**
  - k̂ ∈ {0.5, 1, 2, 4, 8, 16, 32};
  - ε ∈ {10⁻³, 10⁻⁶, 10⁻⁸}.
- **Held out:**
  - k̂ ∈ {0.7, 1.4, 2.8, 5.6, 11, 22} at the fit ε;
  - ε ∈ {10⁻⁴, 10⁻⁷} at the fit k̂.
- **Per family:**
  - Batched only where p ≤ 24, plus a degree sweep p ∈ {4, 6, …, 24} at k̂ = 1 and 4 (fit: even p; held out: p = 5, 9,
    13, 17, 21);
  - the waves only where κ lies in the tables;
  - the diagonal form only where the bound gives a class (k a ≥ 2.8);
  - RCR everywhere.

## Reading (stated before the runs)

The measure is `LevelBuild::seconds` at one thread (the waves' with their quadrature; the quadrature apart from its own
timing), the median of three launches.

- **A family's model fits** a class when, over the held-out points above 0.1 ms, the median of |modelled ÷ measured − 1| ≤ 0.25 and the worst ratio lies within [0.5, 2].
- **On the FMM's builds** (the flagged runs' levels above 0.5 ms of the family's `seconds_total`, at their splits), the
  same median and bounds are reported per class.
- A family that misses either is reported with its errors. The PR then asks whether CH4.7b2 should read that family by
  its measured build (a table per class) rather than the model. No constant is tuned after the held-out data.

## Tests that prove it

- `tests/helmholtz/machine.rs`: `table_build_costs` by class (x86's for AVX-512, AVX2 and the scalar kernel; NEON's own),
  the constants non-negative and finite.
- A unit test of `TableBuildCosts`' formulas (`tests/helmholtz/` or the module): each family's value at given (q, m, κ,
  iprec) against the formula written out.
- `modelled_table_builds` on a small built operator per family (the core family's `tests/helmholtz/operator.rs`): nonzero
  exactly on the levels with that family's tables, equal to the formula at the operator's degrees, precisions and classes.
- `tetraleaf-validate`: the example's row on one small point per family (`tests/helmholtz_accuracy.rs` is MPI; the
  example is MPI-free, so a test in `tests/` without MPI, or the example's smoke by hand); `check_levels` (or its
  successor) reads the new column.
- The fit script's `selftest`.

## Checks

`/verify`:
- fmt, Clippy (default, examples, workspace all targets, `--features cpu`), docs;
- `cargo test --workspace` and `--doc` at opt-level 1;
- the MPI list at 2 and 4 ranks;
- `cargo clippy -p tetraleaf-validate --features rustfft --all-targets -- -D warnings`.

Laplace's protection: no Laplace path changes.

## Machine runs

- **Kathleen** (one node, `singlenode`, the slow nodes excluded): `sweep` at x86, then `fmm` at AVX-512 and with
  `P2P=avx2`. No table build reads the ISA (`grep` of `Isa` in `select_tables_on`'s callees; the report says so), so AVX2's
  check is its FMM run against x86's constants.
- **locust**: `sweep` and `fmm` under `GATE=1`, after the other sessions' locust windows (fmm-lane-kathleen, fmm-lane-mac:
  asked before starting).
- Order: the sweep, the fit, the constants into `machine.rs`, then `fmm` with them (the second round).

## Constraints and risks

- Constraint 9: the constants are per class, functions of their arguments alone.
- Constraint 1: Laplace untouched.
- **Risk:** small builds sit near the clock's resolution (µs), so points below 0.1 ms are reported but not read.
- **Risk:** the FMM's builds run on several threads (`seconds` are each part's own clock), and memory bandwidth may slow
  a part beside others; the FMM check reports it.
- **Not covered:** Yukawa's tables (real; its Auto has its own cost model) and complex k's (the same code with Im k):
  the report states the fit's range, real k, iprec 1–3, p ≤ the grid's largest.

## Pending runs

None. Kathleen jobs 693443 (the sweep), 693472 (the FMM check, AVX-512 and AVX2), 693474 (CH4.5's large cases); locust
under the quiet gate with the load average, 14:12–14:44 GMT. Report `tetraleaf-validate/results/helmholtz-ch4-7b1b.md`.

## Outcome

- One thread, held out: Batched, the diagonal tables, the waves' tables and their quadrature fit on x86 and NEON (medians
  0.010–0.14); RCR's M2L tables miss on the full grid (k̂ = 32) and fit on k̂ ≤ 22 (question 1).
- The FMM's own builds: NEON fits every family; x86 fits Batched (AVX-512 and AVX2) and misses the diagonal form and the
  waves by a load factor of 1.3–1.7 (question 2).
- No table build reads the ISA: AVX2 takes x86's constants.
- The Also: the quadrature built twice on a waves level with V pairs under the assigned locals on several ranks; handing
  the count's quadrature to the build goes to CH4.7b2 (an Also there).

## Deviations

- The quadrature is timed after the tables' build in each launch, not first: its precision is the build's choice.
- Batched builds no matrices above its dense budget (`DEFAULT_DENSE_BUDGET`): the degree sweep's p = 22 and 24 and the
  rule's points above p = 20 print "none". Its range is p ≤ 20.
- No point of the grid took iprec 1 (ε = 10⁻³ takes iprec 2 under the precision rule); iprec 1 takes iprec 2's constants.
- The FMM check read the waves on one rank's build (every rank builds them), not the sum over the ranks.
- CH4.5's large cases were added to the FMM check (CH4.7a's `large` stage): the flagged small trees hold no diagonal level.
- The sweep's gate added the load average (`LOAD_MAX`) after another session's note.
- RCR's M2L tables miss the reading on the full grid: above k̂ = 22 their build per entry rises (k̂ = 32: 2.8× the q³
  trend). The report gives the plan's fit (its constants and reading) and, as a reported variant, the same form on k̂ ≤ 22 (env `KHAT_MAX=22` of the
  fit script), which fits; the constants in `machine.rs` are that variant's, with question 1.

## Open questions

Both signed off on #400 (the user, 2026-12-17: "Q1 and Q2 as recommended"): RCR's model fitted on k̂ ≤ 22, its range
stated; CH4.7b2 fits a load factor per class on its campaign's builds (an Also on its line).

1. RCR's M2L tables: the model fitted on k̂ ≤ 22, its range stated (recommended), or CH4.7b2 reading RCR's build from a
   table of measured builds.
2. x86's in-FMM builds of the diagonal form and the waves at 1.3–1.7× the one-thread model: CH4.7b2 fits a load factor
   per class on its campaign's builds (recommended), or reads the families' builds from measured tables per class.
