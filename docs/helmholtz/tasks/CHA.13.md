# CHA.13 The machine-class constants in one place

Started 2026-12-15 on `tbetcke/h-cha-13` (the Mac lane, off the priority list; the user asked for a task outside it
and named it, "/next-task CH.13"). Roadmap: "CHA.13 The machine-class constants in one place. … in one crate-private
`machine` module of `helmholtz/` with one `MachineClass::of(isa)`, moved, not changed; Laplace's `CALIBRATIONS`
(`cost.rs`) named beside it. *Done when:* every output bit for bit on both architectures (CI's x86_64 and arm64 jobs
and the MPI list); Laplace untouched. Also (review 2026-12-03, C8, L10): Yukawa's three-class partition … in the one
`MachineClass`; the constants shaped per kind so that a later work cut (H8) can read them; `wx_crossovers` on
`near_crossovers`' ratio. Also (review 2026-12-14, L13): one `MachineClass` per class holding every Helmholtz cost
table (`DiagonalCosts`, `HelmholtzCosts`, `YukawaM2lCosts`, `VCosts`, `WxCosts`), bit for bit, and a test relating the
two models' RCR-pair and diagonal-pair prices per class." Proposal: none (section HA: the *Done when* with
constraint 1).

## Goal
Every Helmholtz constant chosen by the machine class read from one table per class, through one
`MachineClass::of(isa)`, every output bit for bit, and the two cost models' relative prices of the same pair held by a
test.

## Acceptance (roadmap *Done when*, verbatim)
Every output bit for bit on both architectures (CI's x86_64 and arm64 jobs and the MPI list); Laplace untouched. With
the Alsos: Yukawa's three-class partition in the one `MachineClass`; one `MachineClass` per class holding every
Helmholtz cost table, bit for bit; a test relating the two models' RCR-pair and diagonal-pair prices per class.

## Read first
- Reviews: 2026-11-24 C8, 2026-12-03 C8 and L10, 2026-12-14 C8 and L13 (checked against the tree on 2026-12-15).
- The tree on 2026-12-15 has 45 `Isa::` sites in `helmholtz/` and `cost/helmholtz.rs`. The functions keyed on the
  ISA, each with its own partition:

  | Function (file) | Partition | `Isa::Scalar` takes |
  |---|---|---|
  | `v_costs`, `wx_costs` (`cost/helmholtz.rs`) | NEON / x86 | x86's |
  | `v_costs_for`, `wx_costs_for` (Yukawa's own) | NEON / x86 | x86's |
  | `diagonal_costs` (`operator_diagonal.rs`) | NEON / x86 | x86's |
  | `helmholtz_costs` (`cost/helmholtz.rs`) | NEON / AVX2 / x86 | x86's |
  | `dipole_prices_for` (with Yukawa's) | NEON / AVX2 / x86 | x86's |
  | `yukawa_m2l_costs` (`operator_yukawa.rs`) | AVX-512 / AVX2 / NEON | NEON's |
  | `auto_batched_max_degree` (`operator.rs`) | AVX-512; AVX2 two planes; scalar; NEON | its own (6, 8) |
  | `auto_plane_wave_min_degree` | AVX-512 two planes 12, else the crossover + 1 | the crossover + 1 |
  | `auto_yukawa_batched_max_degree` | x86 14 / scalar 10 / NEON 12 | its own |
  | `auto_batched_min_columns`, `auto_yukawa_batched_min_columns` | AVX-512 / AVX2 / NEON | NEON's |
  | `default_max_points_per_leaf` (`fmm.rs`) | NEON by ε / x86 | x86's |

  AVX2 with one plane takes NEON's crossover (12). `auto_m2l_mul_add` reads `Isa::Scalar` together with the
  target's hardware FMA: a property of the kernel, not a calibrated constant, so it stays.
- The two models of the same pairs: `DiagonalCosts` (`operator_diagonal.rs`, the time rule: thread-ns of whole level
  calls, a (p+1)² + b (p+1)³ per unit) and `HelmholtzCosts` (`cost/helmholtz.rs`, CHA.7d2–d3, the cut and the
  `Global` assignment: b q³ per RCR pair, a q² + b q³ per diagonal pair plus a step s q² from q ≥ 90). Their units
  differ, so they are related by the unit-free price of a diagonal pair over an RCR pair at one degree. Computed
  from the constants on 2026-12-15, at p = 20–130:
  - time rule: 0.09–0.23 (x86), 0.10–0.26 (NEON);
  - cut model: 0.28–0.43 (x86), 0.16–0.39 (NEON) (corrected after the self-review's recomputation);
  - cut model over time rule: 1.9–4.2 (x86), 1.4–2.4 (NEON), largest above the step's q ≥ 90.

## Changes
`tetraleaf-exec` only, Helmholtz files (`cost/helmholtz.rs` is Helmholtz's, `tetraleaf-exec/CLAUDE.md`):
- New crate-private `helmholtz/machine.rs`:
  - `MachineClass` (`Avx512`, `Avx2`, `Neon`, `Scalar`) and `MachineClass::of(isa)`, one class per ISA;
  - `MachineConstants`, one `const` per class, holding every class-chosen constant: `VCosts`, `WxCosts`, Yukawa's
    `VCosts` and `WxCosts`, `DiagonalCosts`, `HelmholtzCosts`, `YukawaM2lCosts`, `DipolePrices` and Yukawa's, the
    Batched crossovers (one and two planes), the waves' smallest-degree overrides, Yukawa's crossover, the four m*
    tables and Yukawa's, and the points per leaf;
  - `MachineClass::constants()`.
  Each class's table names the existing constants (`V_COSTS_X86`, …), so the partitions above, the scalar kernel's
  above all, read in one place. Its module docs name Laplace's `CALIBRATIONS` (`cost.rs`) as the Laplace counterpart,
  untouched.
- Every function in the table above keeps its public signature and docs and becomes a read of
  `MachineClass::of(isa).constants()`. No `match isa` remains in them.
- The m* tables move from inside their functions into `machine.rs`, as named private constants of the same values.
- The public constants (`V_COSTS_*`, `DIAGONAL_COSTS_*`, `HELMHOLTZ_COSTS_*`, …) stay where they are, beside their
  types and with their calibration docs. The class tables reference them. Moving some 30 documented public constants
  would change no value and every public path would stay, but it is a large diff for no reader. The one place the
  review asks for is the class → constants mapping, which is where the partitions diverged. (A deviation from the
  roadmap's "moved", recorded.)
- Not done:
  - `wx_crossovers` on `near_crossovers`' ratio: sharing the ratio means a helper in `cost.rs`, a Laplace path. It
    stays a four-line ratio, recorded.
  - L10's "constants shaped per kind": `HelmholtzCosts` is per (level, kind) since CHA.7d2.
  - The 2026-12-03 review's C8 "agreed once" (one agreement of every class constant in the build): the roadmap line
    did not carry it, and the build's agreements are unchanged here.
- Conventions: none. Public API: unchanged (signatures, constants, values).

## Tests that prove it
- **The partitions pinned** (new `tests/helmholtz/machine.rs`, written first and passing on `main`'s functions):
  for each of the four `Isa`s, every public function above, against the constant or number `main` gives:
  - `v_costs(Isa::Scalar) == V_COSTS_X86`, `yukawa_m2l_costs(Isa::Scalar) == YUKAWA_M2L_COSTS_NEON`;
  - `auto_batched_max_degree(Isa::Avx2, 1) == 12`;
  - the m* tables at every p from 0 to 20, and Yukawa's to 18;
  - `default_max_points_per_leaf` at ε 10⁻⁶, 10⁻⁸ and none.
  Bit for bit (`==` on the structs and the f64s). It runs on every machine for every class, x86's included, since
  the functions take the ISA as an argument.
- **The relation** (the same file, L13): per class, the price of a diagonal pair over an RCR pair in `DiagonalCosts`
  and in `HelmholtzCosts`, at p = 10, 20, …, 130 (and 89, 90 around the step).
  - Reading, set here before the test: each model's relative price lies in (0, 1), a diagonal pair always cheaper
    than an RCR pair. The cut model's price over the time rule's lies in [1, 5] on every class, from the computed
    1.4–4.2 with margin.
  - The test prints the table. A recalibration of one model that moves the relation outside the band fails it and
    names the other model.
  - The disagreement itself (up to 4.2× on x86) is a finding for the PR, not a change here.
- **Every output bit for bit:**
  - By construction: the same constants read. Checked by the pinning test, `cargo test -p tetraleaf-exec` (the
    tests that name the costs and crossovers), the Helmholtz MPI list at 2 and 4 ranks on the M6, and CI's x86_64
    (`run-tests`, `run-tests-mpi`) and arm64 jobs.
  - `helmholtz_accuracy`'s checksums against `main`'s binary on the M6 (NEON's class: `tools/helmholtz/tasks/cha-7a2-runs.sh`
    stages `real`, `yukawa`, `complex` and `trees` at 1 rank; `cha-7a2-compare.py`). Every compared cell equal.

## Checks
`/verify` on the M6:
- fmt; Clippy (default, examples, workspace all targets); docs `-D warnings`;
- `cargo test` and `--workspace` at opt-level 1;
- the MPI list at 2 and 4 ranks;
- `cargo clippy -p tetraleaf-exec --features rustfft --all-targets`, `cargo check -p tetraleaf-exec --features cuda`
  (the device operator reads the crossovers);
- Clippy of `tetraleaf-validate` (it names the cost constants).

## Machine runs
None off the M6. x86's classes are pinned by the unit test on the M6 and run by CI's x86_64 jobs; no Kathleen run is
needed for a mapping whose values the test fixes.

## Constraints and risks
- Constraint 1: no Laplace path; `cost.rs` and `CALIBRATIONS` untouched, only named. No D9.
- Constraint 9: unchanged (the same class → constant map, now in one place).
- Risk: a class mapped differently in the move. The pinning test, written against `main` first, guards it.

## Results (2026-12-15)
- **The table:** `helmholtz/machine.rs` (`MachineClass`, `of`, `constants`, four `MachineConstants`, the nine m* tables).
  Every function in "Read first"'s table reads it, with no `match isa` left. Outside tests, three `Isa` sites remain
  in `helmholtz/` and `cost/helmholtz.rs`, none a class constant: the reference's ISA in two places, and the scalar
  kernel's hardware FMA in `auto_m2l_mul_add`. There were 45 sites before, tests included.
- **Pinned:**
  - `tests/helmholtz/machine.rs`: five tests written on `main`'s functions first; they pass on `main` and on the
    branch.
  - `machine.rs`' `the_dipole_prices_by_name`: the dipole constants are crate-private, so this is a unit test.
- **The relation** (`the_two_models_price_the_pairs_alike`, every class): the cut model's price of a diagonal pair over
  an RCR pair against the time rule's. 1.66–4.24 on x86 (AVX2 takes x86's in both models), 1.38–2.43 on NEON, all
  inside the band [1, 5] set in the plan. The models disagree by up to 4.2×, largest from the cut model's step at
  q ≥ 90, which the time rule has no counterpart for. This is the PR's finding, not a change.
- **Checksums against `main`** (0b3984a8 built in its own worktree; `cha-7a2-runs.sh` stages real, yukawa, complex and
  trees at 1 rank × 1 thread on the M6, not timed): every cell equal. 6 files, 4,380 cells, 53 checksums; Yukawa's
  second plan fired. Raw outputs: `~/projects/fmm-archive/m6/cha-13/`.

## Deviations
- The public constants stay where they are defined; the class tables reference them ("Changes" gives the reason).
- An ISA added later takes NEON's class. Before, each function had its own fallback: NEON's for the crossovers, the
  m* tables and Yukawa's M2L costs; x86's for the rest. No one class repeats that. `Isa` has four variants, so no
  output changes; recorded in `machine.rs` and in the four functions' docs, reworded.
- `wx_crossovers` stays its own ratio (constraint 1, "Changes").

## Pending runs
None.

## Open questions
None.
