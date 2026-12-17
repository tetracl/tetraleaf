# CH9.1a2b2 Laplace's rows

Started 2026-12-17 on `tbetcke/h-ch9-1a2b2`. Roadmap: "CH9.1a2b2 Laplace's rows" (the priority list after H9, item 6, the
last part of CH9.1a2). Proposal: §10 CH9.1 (its other rows the roadmap's CH9.1d, whose harness this is); §2 constraints 1
and 9; the H4 gate's findings B14 ("Laplace has no FMM3D comparison under its current defaults": T9 ran Batched, the
default at f64 p ≥ 7 is PlaneWave since Phase 6 T11) and B15 ("Laplace's PlaneWave default was validated on random
charges only": a sphere's surface with a constant density), review 2026-11-24.

## Goal

The matrix's three Laplace rows (`b14-cube`, `b14-sphere`, `b15-const`) run through T9's FMM3D comparison under Laplace's
defaults, with the constant density where asked, with their dry-run seconds on both machines and the matrix's cut redone
over all 19 rows of CH9.1a2.

## Acceptance (the roadmap's *Done when*, verbatim)

"the constant density in Laplace's T9 problems (B15) and the T9 sweep under Laplace's defaults (PlaneWave, B14; T9's is
`--strategy batched`) as the matrix's `laplace` runs; the 3 rows (b14, b15) with their dry-run seconds on Kathleen and
locust and the matrix's cut redone over all 19 rows of CH9.1a2."

## How the pass is read (before the runs)

- The dry run passes as CH9.1a1's: every launch exits 0 on both machines; ours' summary lines name the strategy as run
  (`auto`, the library's: PlaneWave at f64 p = 8 and 12 on these trees), the density and the errors of 8 vectors; FMM3D's
  sweep, match and timed launches leave their files; a failure of FMM3D's is the row's, recorded.
- Ours' errors are read only for finiteness and against T9's p-to-error relation (no new bound). B14's and B15's comparisons
  themselves are CH9.1d's.
- The cut: CH9.1a1's launch model, the three rows priced as the sum of their dry launches (they run whole, once), times 1.25.

## Read first

- `tools/scaling/run.sh` (`t9-fmm3d`, `t9_problems`, `t9_host`), `tools/fmm3d/run.sh` (`problems`, `sweep`, `match`, `time`),
  `tools/fmm3d/README.md`; Phase 6 T9's report `tetraleaf-validate/results/phase6-fmm3d.md`.
- `tetraleaf-validate/src/scaling.rs` (`Workload`, `charge`), `examples/scaling.rs` (its options, the summary line),
  `tetraleaf-bench/src/problem.rs` (the problem file's header, `distribution_code`), `src/options.rs` (`--write-problem`).
- The H4 gate's review `docs/reviews/2026-11-24-H4.md` B14, B15; the matrix rows `b14-*`, `b15-const`.

## Changes

`tetraleaf-validate` (the Laplace harness `scaling`), `tetraleaf-bench` (the problem file) and `tools/`; no library crate,
no Laplace path or default (constraint 1: the harness and the benchmark tool only).

- `scaling::ChargeDensity { Random, Constant }` (its `name`, `from_name`) and `Workload::density` (`Random` in
  `Workload::new`, so every existing workload and its charges are unchanged bit for bit); `Workload::charge` returns 1 for
  `Constant`. The struct literals of `Workload` gain the field.
- The `scaling` example: `--density random|constant` (default random), named in its header and as `density=` in the
  summary line (a field after the existing ones).
- `tetraleaf-bench`: `--write-problem … --density random|constant`; the problem file's distribution code carries the
  density (code + 16 for constant), so an existing file reads as random and the driver, which only prints the code, reads
  both; `read_header` decodes it.
- `tools/scaling/run.sh` `t9-fmm3d`: `T9_DISTS` (default "cube plummer"), `T9_STRATEGY` (default `batched`, T9's, with both
  multiply-add variants; `auto`, the library's default, one variant, no `--mul-add`), `T9_DENSITY` (default random; the
  problem names `-constant`). Every default leaves T9's launches as they are.
- `tools/fmm3d/run.sh`: `DENSITY` (default random) for `problems` (`--density`, the problem file `<dist>-n<N>-constant.bin`)
  and the steps that read it; `match` takes ours' summary lines of the strategy run (`batched`'s `mul_add=separate`, or
  `auto`'s).
- `tools/helmholtz/ch9-1-runs.sh`: a stage `laplace` (in `tier`; `dry` runs it whole): per row `laplace:<dist>:<n>[/<density>]`
  with eps `p8,p12`, ours by `tools/scaling/run.sh t9-fmm3d` (`T9_STRATEGY=auto`, the row's dist, N, p and density) into
  `<out>/laplace-<id>`, then `tools/fmm3d/run.sh problems sweep match time` with `OURS` that directory into
  `<out>/laplace-<id>-fmm3d`, each one launch in `runs.log` (`laplace-<id>-ours`, `laplace-<id>-fmm3d`; `dry-…` in `dry`).
  The three rows lose `a2`.
- `tools/helmholtz/ch9-1-tables.py`: `row_seconds` prices `laplace` as the sum of the row's dry `laplace` launches; the
  `estimate` of 1,800 s stays the fallback.
- Docs: the example's and modules' docs, `tools/fmm3d/README.md`, `tetraleaf-validate/CLAUDE.md`, `tetraleaf-bench/CLAUDE.md`
  where it lists the problem file; the report `tetraleaf-validate/results/helmholtz-ch9-1a2b2.md`.
- Modelled transfer: none (no data path).

## Tests that prove it

- `scaling`'s unit tests (no MPI): `ChargeDensity` names; a `Constant` workload's charges are 1 for every vector and point;
  a `Random` workload's charges and points equal `Workload::new`'s (bit for bit; the field's default).
- `tests/scaling.rs` (the MPI test, one rank): the FMM on a constant-density `Sphere` workload of a few thousand points at
  f64 p = 8 under the defaults within the error the same check accepts for random charges (`Oracle` of the workload).
- `tetraleaf-bench`: `write_problem` with a constant density writes charges of 1 and the code 17 for the sphere; `read_header`
  reads it back as `Sphere` and `Constant`; an old file (code 0–3) reads as `Random`; `--density` parsed and refused for a
  wrong name.
- On the M6 (correctness only): `tools/scaling/run.sh t9-fmm3d` and `tools/fmm3d/run.sh problems sweep match time` on a small
  sphere (N = 20,000, p = 8, constant density, `T9_STRATEGY=auto`), through `ch9-1-runs.sh laplace` on a temporary matrix;
  T9's default launches unchanged (`DRY_RUN=1` before and after); `ch9-1-tables.py selftest` with a laplace row.

## Checks

`/verify`: fmt; Clippy of `tetraleaf-validate` and `tetraleaf-bench`; their tests at opt-level 1 on the M6 (`scaling` at 2
ranks by hand, as the crate's CLAUDE.md asks); rustdoc; `check.sbatch root strict` on Kathleen; the tables' selftest,
`shellcheck` of the three scripts.

## Machine runs

- Kathleen, one node: `run.sbatch` with the release builds (`helmholtz_fmm3d`, `scaling`, `tetraleaf-bench`) and
  `TIER=3 ROWS='^b1[45]-' tools/helmholtz/ch9-1-runs.sh /scratch/scratch/ucahtbe/fmm/runs/ch9-1a2b2-dry dry`.
- locust: the same detached with `GATE=1`, after asking the other sessions.
- Decides the three rows' seconds; not timed in CH9.1's sense.

## Constraints and risks

- Constraint 1: the Laplace harness and the benchmark tool change, not Laplace's library; every existing problem file,
  workload, charge and T9 launch is unchanged (the defaults), checked by the tests and `DRY_RUN`. Constraint 9: FMM3D
  outside the workspace.
- T9 at N = 10⁶ runs one-thread launches of ours at p = 12 (minutes each) and FMM3D's sweep over 28 eps: the dry run gives
  the rows' real cost; CH9.1a1 estimated 1,800 s each.

## What was done

- The plan's changes as listed, and one more: `ch9-1-runs.sh`'s locust gate leaves out this user's `scaling` (Open MPI 5
  starts the ranks in process groups of their own; the first locust start counted them as another user's load and
  repeated the first launch), a3ce7078.
- Tests: `scaling`'s `charge_densities`; `tests/scaling.rs`' `constant_density` (1 and 2 ranks); `tetraleaf-bench`'s
  `the_constant_density_is_written_and_read` and the parse of `--density`; the M6 smoke through `ch9-1-runs.sh dry` (its stage `laplace`) on
  `laplace:sphere:20000/constant`; `DRY_RUN=1` of `t9-fmm3d` and of `tools/fmm3d/run.sh` identical before and after; the
  tables' selftest with a laplace row.
- Runs: the dry run on Kathleen (job 693528, 6 launches, none failed) and locust (6, none failed); the cut over all 19
  rows (6.33 h on Kathleen, 3.08 h on locust at 12 h). Report `tetraleaf-validate/results/helmholtz-ch9-1a2b2.md`.
- Deviation from the reading: the errors come from T9's launch with one vector (its launch with 8 prints none).

## Pending runs

None.

## Open questions

None.
