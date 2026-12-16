# CHA.5d The harness's one settings parser

Started 2026-12-16 on `tbetcke/h-cha-5d` (the Mac lane, off the priority list; the user named it, "/next-task CHA.5d").
Roadmap: CHA.5d (split from CHA.5 on 2026-12-15). Proposal: none (section HA: the *Done when* with constraint 1).

## Goal
The three Helmholtz harness examples read every flag they share through one parser in `tetraleaf-validate/src` that
turns flags into a `Case`, the setting enums parse by `FromStr`, `helmholtz_boxes` gains `--settings defaults`, a failed
build exits non-zero, and W3's default N is stated against §9.1; every row the current scripts print stays the same.

## Acceptance (the roadmap's CHA.5d)
`FromStr` on the setting enums; one flags-to-`Case` parser in `tetraleaf-validate/src` for `helmholtz_accuracy`,
`helmholtz_boxes` and `helmholtz_fmm3d`, the `--rule` parse once; `helmholtz_boxes --settings defaults` (the library's
every setting, as `helmholtz_fmm3d`'s); a launch whose build fails exits non-zero; W3's default N stated against §9.1's
10⁶; the reports' current scripts run with the same rows.

## Read first
- Review 2026-11-24 (H4), P10, K6; 2026-12-03 (H2), P15, K6; 2026-12-06 (H5), G2; 2026-12-08 (H5), B32; 2026-12-14
  (H8), K6. Checked against `main` (0386f461) on 2026-12-16: `helmholtz_accuracy.rs` (example) 3,533 lines, its
  `arguments()` about 600 lines and 56 flags; `helmholtz_boxes.rs` 1,809 lines, 33 flags, 380 lines of parser;
  `helmholtz_fmm3d.rs` 1,079 lines, 22 flags; 14 flag names parsed in two or three of them, each by hand. The exec setting
  enums have `Display` (7 of them) and no `FromStr` but `P2pChoice`'s. P10 (the enum `Default`s against the builder's)
  was resolved at CHA.5b.
- `tetraleaf-validate/src/helmholtz_accuracy.rs` (`Case`, `Case::new`, `Case::defaults`, `run`), the three examples'
  `arguments()` and the code that copies `Arguments` into `Case`; `helmholtz_workloads::Workload::from_name`.
- B32's source: `results/helmholtz-ch2-2b1.md` §3 (W3 at 5·10⁸ points failed in the redistribution and exited 0): the
  accuracy example prints a failed run's error and goes on; boxes and fmm3d already exit 1.

## Changes
- **`FromStr` in tetraleaf-exec** (Helmholtz modules only; a new private `helmholtz/names.rs` holds every new impl, the
  existing `Display`s stay beside their types): `FromStr` for `HelmholtzM2l`, `VNear`, `WxNear`, `VAfterPlan`,
  `VRaisedPrice`, `YukawaVPrice`, `GlobalAssignment`, `DipolePricing` (its named form not parsed), `NodeTables`,
  `RcrSplit`, `HelmholtzDiagonal`, `HelmholtzPhiStep` (`rustfft` only with the feature), `PlaneWaveRaise`, `Pruning`,
  each parsing its `Display` form and the harness's words (`WxNear`: `n` for w = x = n, and `w<w>x<x>`); `Display` added
  where missing (`HelmholtzM2l`, `NodeTables`, `RcrSplit`, `HelmholtzDiagonal`, `HelmholtzPhiStep`, `PlaneWaveRaise`,
  `Pruning`); one error type `UnknownSetting` (the setting, the text, the words expected), re-exported from
  `helmholtz`. Not in exec: the types of other crates or of Laplace's paths (`MultipoleBuffers`, `MultipoleRouting` of
  `tetraleaf-plan`; `PlaneWaveSplit`, `SourceType` of `operator.rs`; `TransferBuild` of `tetraleaf-tables`; `MulAdd` of
  `tetraleaf-simd`; Laplace's `M2lStrategy`, which P15 also names: its parsers are Laplace's harness, `scaling` and
  tetraleaf-bench, under constraint 1, so it stays out) and `TopBytes` (the harness's unit, MiB): their words are parsed
  in the new validate module.
- **`tetraleaf-validate/src/helmholtz_flags.rs`** (new, MPI-free): `HarnessFlags::parse(args, own)`: one pass over the
  arguments; a flag in `own` (with its arity) is left, in order, for the example; every other flag is one of the shared
  set, parsed by `FromStr` or the module's word parsers, or an error naming it. The shared set is every flag that names
  the problem, the resources or a builder setting (the union of the three examples' today, with their present words):
  `--workload`, `--kd`, `--kim`, `--eps`, `--degree`, `--charges`, `--density`, `--vectors`, `--sources`, `--moments`,
  `--samples`, `--no-gradients`, `--threads`, `--oracle-threads`, `--evaluations`, `--table-store`, `--node-memory`,
  `--settings harness|defaults`, `--rule` (with `--yukawa c,c₂` and `--complex …`, today boxes' alone: the rule parse,
  once), `--p2p`, `--leaves`, the budgets, the H8 settings, `--node-tables`, `--signatures`, `--diagonal-fill`,
  `--work-cut`, `--top-bytes`, `--routing`, `--global-assignment`, `--multipole-buffers`, `--dipole-prices`,
  `--split`, `--rcr-split`, `--diagonal`, `--diagonal-build`, `--phi-step`, `--diagonal-costs`, `--near-costs`,
  `--yukawa-v`, `--raise`, `--term`, `--block`, `--empty-boxes`, `--near-v`, `--near-wx`, `--v-after-plan`,
  `--v-raised`, `--pruning`, `--leaf-size`, `--c-leaf`. A setting flag keeps its list (`None` when not named);
  `HarnessFlags::case(workload, k, degrees)` is `Case::new`, or `Case::defaults` under `--settings defaults`, with every
  named single-valued setting applied, and `sweep(field, base)` gives a list flag's values or the base case's one value,
  so an unnamed flag is the base case's and the examples keep no default of their own for a `Case` field.
- **The examples.** Each keeps its own flags (`own`) and the words that differ: `helmholtz_accuracy`'s `--m2l`, the
  levels' switches; `helmholtz_boxes`' `--m2l`, `--diagonal` (its forms), `--leaf-size` (`uniform`), `--study` and the
  study's flags; `helmholtz_fmm3d`'s step, `--out`, `--problem`, `--fmm3d`, `--reference`, `--oracle-cache`. A list where
  the example runs one value (boxes and fmm3d but `--eps`, boxes' `--pruning`) is refused. The flags boxes and fmm3d
  take beyond today's are named in one line under their header ("Settings named: …"), printed only when one is given,
  so the current scripts' outputs keep their lines. `helmholtz_accuracy` reads its sweep lists through `sweep` (today's
  literal defaults are `Case::new`'s values, field for field) and so also takes `--settings defaults` (the unnamed
  `--m2l` then `auto-pw`, the library's Auto with its waves). Usage messages stay per example.
- **`helmholtz_boxes --settings defaults`:** the unnamed `--m2l` is `defaults` and the unnamed `--pruning` `default`
  (the library's; G2), every other unnamed setting the base case's as above.
- **Exit status:** `helmholtz_accuracy` keeps printing a failed run's error and the other rows, and exits 1 on every
  rank after its tables when any run failed (a run's error is agreed over the ranks, `HelmholtzFmmError::OtherRank`).
- **W3's N:** `Workload::from_name`'s docs, the module table and the examples' `--workload` docs state that `w3` is
  resolved at ten points per wavelength, N = ⌈1000 (kD/2π)³⌉ (4.0·10⁶ at kD = 100, 5.0·10⁸ at kD = 500), and that
  §9.1's W3 at 10⁶ points is `w3:1000000`. No default changes (the earlier reports' rows name `w3`).
- `tetraleaf-validate/CLAUDE.md` (the rule: a new builder setting's flag goes into `helmholtz_flags`, not into an
  example), `lib.rs`' contents, the examples' docs; `tetraleaf-exec/CLAUDE.md` (the `FromStr` rule: a new setting enum
  gets `Display` and `FromStr` in `names.rs`).
- Conventions: none. Dependencies: none. `tetraleaf-plan`: not touched. Laplace: not touched.

## Tests that prove it
- **exec, `tests/helmholtz/names.rs`** (no MPI): every variant of each enum parses back from its `Display` form; the
  harness's words parse to today's values; unknown words, negative crossovers, an invalid pruning θ and `rustfft`
  without the feature are refused with `UnknownSetting`.
- **validate, unit tests in `helmholtz_flags`** (no MPI): no flags give `Case::new`'s case, `--settings defaults`
  `Case::defaults`' (by `PartialEq`); each shared flag with each of its words sets the one field it names and leaves
  the rest (a table against the parsers' words of today); `--rule` with every name, `s7`, constants with and without
  cap and margin, with `--yukawa` and `--complex`; refusals (unknown flag, missing value, bad value, a list where one is
  run, an own flag passed through in order).
- **The rows (the acceptance's "same rows"):** `tools/helmholtz/cha-5d-ab.py` over `cha-5d-lines.txt`: the three examples built from
  `main` (0386f461, release, kept in the scratchpad) and from the branch run the same command lines, and their stdout and
  exit codes are compared, every fixed-point decimal (the times, rates and ratios) and every cell of a timed column (by
  its header: `s`, `thread-s`, `ns per`, `GF/s`, …; widened after the first pass showed the integer ns per pair)
  masked, and every other figure (errors in scientific notation, checksums, counts, degrees, levels) compared exactly. The command lines cover every
  flag of each example and each word of every flag at least once, small cases (W1 at kD ≤ 30, W1/W3 at 3,000 points,
  Yukawa at κD = 10, ε 10⁻³ and 10⁻⁶), at one rank and the H8 settings at two; plus the usage errors (exit 2 both). Pass:
  every line identical after the mask, every exit code equal.
- **New behaviour:** `helmholtz_boxes --settings defaults` against `--m2l defaults --pruning default` (the same rows
  but the line "Settings named"), `helmholtz_accuracy --settings defaults` against `main`'s `helmholtz_fmm3d compare
  --settings defaults` (`Case::defaults` in both; checksums and errors equal; changed at the implementation: the plan
  named every setting by flags, but `diagonal_tolerance` and `diagonal_damping` have none, so `Case::defaults` is not
  reachable that way), a forced build failure in `helmholtz_accuracy` exiting 1 (at one and two ranks).
- The existing `tests/helmholtz_accuracy.rs` (`check_defaults` and the rest) unchanged and passing.

## Checks
`/verify` (on the M6: the Mac lane's own): `cargo fmt --all`; Clippy for the workspace, all targets (and validate with
`--features rustfft` and `cpu`); `cargo doc` with `-D warnings`; CI's test line and `cargo test --workspace` at
opt-level 1; exec's Helmholtz executables at 2 and 4 ranks only if `/verify`'s rules ask for them (the exec change adds
impls and a test file, no path). `cargo deny` not needed (no manifest change).

## Machine runs
None: no timing, no decision rests on a time. The A/B runs are correctness runs on the M6 (the times masked).

## Constraints and risks
- Constraint 1: no Laplace path or default is touched (`operator.rs`, `fmm.rs`, `tables.rs`, `scaling.rs`, `bench`
  untouched; `M2lStrategy` left out on purpose).
- Risk: an example's literal default that is not `Case::new`'s value would change rows when it becomes the base case's;
  checked field for field before the change and held by the A/B.
- Risk: the 56 flags' words are many; the A/B's coverage list is checked against the old usage strings.
- Size: about 1,000 lines out of the examples, about 1,300 in (the module with its tests, `names.rs` with its tests);
  two crates (exec's Helmholtz module, validate).

## Results (2026-12-16, the M6)
- **The rows:** `tools/helmholtz/cha-5d-ab.py` over the 93 lines of `cha-5d-lines.txt` (`main` at 0386f461 against the
  branch, release, one and two ranks): 93 the same, every exit code equal (the refusals exit 2 on both). A first pass
  masked only fixed-point decimals and showed the integer "ns per pair" columns differ (clock figures): the mask was
  widened to the timed columns by header and every row agreed. One pass showed line 32's rows apart: `main`'s run had a
  `--levels` row split into stderr (Open MPI 5's splice, CH5.3); three reruns of the line agreed.
- **`helmholtz_boxes --settings defaults`** at W1, kD = 20 + 3i, ε 10⁻³: the rows of `--m2l defaults --pruning default`
  but the line "Settings named: --settings defaults" (the seconds masked).
- **`helmholtz_accuracy --settings defaults`** against `main`'s `helmholtz_fmm3d compare --settings defaults` (both
  `Case::defaults`): W1 at kD = 20 + 3i, kD = 60 and Yukawa (W1 at 3,000 points, κD = 10): φ, ∇φ and the checksum
  equal (43f187c30c69ff4d, 548f04db400e3c11, 02427c8f93b3c25e).
- **A failed run:** `helmholtz_accuracy --kd 0 --kim 0.08,1 --degree 120 --leaf-size 8 --workload w1:2000 --charges
  real` (both runs refused by the RCR tables' range check, CH2.3b): the branch prints both errors and exits 1 at one and
  two ranks; `main` exits 0.
- **The self-review** (a subagent, 2026-12-16): no old flag or word lost; fixed: `helmholtz_boxes` refuses `--sources`,
  `--moments` and `--samples` (its box reference is the charges' sum and its cache header names neither); the accuracy
  example names `--settings`, `--yukawa` and `--complex` in a line "Settings named:" and labels a rule with terms alone
  "rule with terms ε" (not CH4.3c2's "CH3.3 ε"); three corpus lines added (`--rule ch4-3c3`, an accepted `--p2p neon`,
  `w2:<n>`). Left: the A/B's timed-column mask is broad by header (`share`, `net`, `memory`, `GB` too); stdout only.

## Pending runs
None.

## Open questions
None.
