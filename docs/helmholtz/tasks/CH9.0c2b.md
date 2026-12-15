# CH9.0c2b The dipoles' prices

Started 2026-12-15 on `tbetcke/h-ch9-0c2b`. Roadmap: "CH9.0c2b The dipoles' prices" (off the priority list; the user on
2026-12-15: "yes to continue"). Proposal: no §10 row. Constraints of §2: 9 (the machine classes: constants per class,
agreed over the ranks) and 2 (the prices move work and pairs, never a bit of a converted pair's exactness).

## Goal

Dipole sources get their own prices in the near rules (V, W/X) and in the cost model per machine class and kind of k,
so that the rules and the work-weighted cut stop pricing a dipole as a charge.

## Acceptance (the roadmap's *Done when*)

"the near rules' (V, W/X) and the cost model's P2P (and P2M, P2L) prices for dipole sources per machine class, from
CH9.0c2a's measured ratios; the converted pairs within `NEAR_ERROR_BOUND`; the choices and the time effect on W1 and W3
with dipoles on locust and Kathleen."

## What a dipole costs today (the starting point)

- **P2P:** the kernels since CH9.0c2a. A dipole pair costs 1.1–1.6× a charge pair on the same kernel (CH9.0c2a's report
  §3, per pair, one thread).
- **P2M:** the charges' part runs the batched kernel; the dipole terms run `tetraleaf_ref::helmholtz::leaf::p2m_dipoles`
  per source point (Yukawa's `p2m_dipoles_yukawa` per column).
- **P2L:** both parts run the reference per source point (`leaf::p2l`, `leaf::p2l_dipoles`).
- M2M, L2L, M2L, L2P and M2P do not read the sources (§3.15: the expansions are the charges').
- The rules read `VCosts::p2p`, `WxCosts::p2l` and `HelmholtzCosts::{p2p, p2m, p2l}`, all measured with charges.

## The prices

A `DipolePrices` per machine class (x86's AVX-512, AVX2, NEON) and kind of k (the complex path, Yukawa) holds four
ratios, the dipole part's cost per unit over the charge's:
- P2P per interaction, with gradients and without;
- P2M per source point;
- P2L per source point.

The builder prices a unit of P2P, P2M and P2L by the source type:
- charges: × 1 (unchanged);
- dipoles: × r;
- charges and dipoles: × (1 + r).

The scaled operators are `VCosts::p2p` (and through it the W/X and raised crossovers), `WxCosts::p2l` (the X rule) and
`HelmholtzCosts::{p2p, p2m, p2l}` (the cut's and the assigned locals' weights). M2P, the W rule's other side, is the
target's and keeps its price.

A builder setting `dipole_prices(DipolePricing)` chooses:
- `Measured`: the new default, this task's constants;
- `Charges`: a dipole priced as a charge, the behaviour before this task, kept for the A/B runs and named in the
  checks that need it.

## How the ratios are measured (read before the runs)

- **Runs.** `helmholtz_accuracy`, the same case twice: `--sources charges` and `--sources dipoles`.
  - The settings are the library's defaults (`DEFAULTS` of `ch8-6-runs.sh`), `--work --levels --evaluations 3`, ε 10⁻⁶,
    one rank per core.
  - Today the source type changes no price, so both runs have the same tree, the same near pairs and the same counts,
    and only the seconds differ.
  - Cases: W1 at kD 100 and 500 (degrees 7–32 across the levels) and W3 (`w3:1000000`) at kD 100 and 500 (W3's adaptive
    tree holds X pairs), complex moments; Yukawa on `w1:1000000` at κD 10 and 100, real moments.
  - Machines: Kathleen (AVX-512; AVX2 by `--p2p avx2`; 40 × 1) and locust (NEON, 72 × 1); three launches per setting
    in A B B A A B.
- **The ratio per kind and level** is the median dipoles' seconds over the median charges' seconds, from the table
  "Work per level and kind" (each the slowest rank's). Only levels with at least 10⁴ units of the kind count.
- **The constant.** A class's ratio for a kind of operator is the median over the counted levels and cases of its kind
  of k.
  - If the counted levels' ratios spread by more than 25 % (max over min), the constant is still the median. The PR then
    asks, as a question for sign-off, whether a degree-dependent form is wanted (a later task).
  - A ratio with no counted level (P2L where no X pair is left) takes the reference operators' ratio in f64 from the
    other class of the same kind of k, named in the report.
- **f64 only.** The FMM's dipole runs are f64; f32 takes the f64 constants (named).

## How the adoption is read (before the runs)

- **A/B.** `Measured` (A) against `Charges` (B), the same cases as above with dipoles (complex moments; Yukawa real), on
  Kathleen (AVX-512 and AVX2) and locust. Three launches each in A B B A A B; build + one evaluation and the evaluation
  alone, the medians.
- **Adopt for a class** if both hold over its cases:
  - the geometric mean of A's evaluation over B's is at most 1.00;
  - no case's A median is slower than B's by more than the larger of the two settings' spreads (max − min over the
    median).

  A class that fails keeps `Charges`' prices (its ratios set to 1), and the report says so.
- **Where A and B choose the same pairs** (no level's crossover moves a pair), the case reads as "no change": its times
  are reported, and it does not count against the class.
- **Errors.** Every A run's errors (§9.1, the samples) within ε; a converted pair is exact (CH4.0d1), so they stay within
  `NEAR_ERROR_BOUND` (1.1) of the rules off. The tests check that.

## Read first

- `tetraleaf-exec/src/cost/helmholtz.rs` (`VCosts`, `WxCosts`, `wx_crossovers`, `v_crossover`, `HelmholtzCosts`,
  `level_costs`, `helmholtz_costs`, `v_costs_for`, `wx_costs_for`).
- `tetraleaf-exec/src/helmholtz/fmm/build.rs` (the near prices, `agreed_level_costs`); `helmholtz/fmm.rs` (the
  builder's settings, `v_costs`, `wx_costs`, `cost_model`, the getters of the crossovers).
- CH4.0d2, CH4.0d3, CHA.7d2 and CHA.7d3's records (how the constants were measured); CH9.0c2a's report §3.
- `tetraleaf-validate/src/helmholtz_accuracy.rs` (`Case`, `--work`, "Work per level and kind");
  `tools/helmholtz/ch8-6-runs.sh` (the defaults' flags, the binding); `tools/helmholtz/cha-7d3-fit.py` (the work table's
  reader).

## Changes

- **`tetraleaf-exec`**, the Helmholtz paths only:
  - in `cost/helmholtz.rs` (outside Laplace's paths: `tetraleaf-exec/CLAUDE.md`), `DipolePrices`, the constants per
    class and kind, `dipole_prices_for(kind, isa)`, and `scaled` helpers on `VCosts`, `WxCosts` and `HelmholtzCosts`;
  - in `helmholtz/fmm.rs`, `HelmholtzFmmBuilder::dipole_prices`, `DipolePricing`, agreed in step 1 with the settings;
  - in `fmm/build.rs`, the scaled prices in the near rules and `agreed_level_costs`;
  - `default_builder` in the tests names `Charges` where a check's reference must not move.
- **`tetraleaf-validate`**: `Case::dipole_prices` (`None` the library's), `--dipole-prices measured|charges`.
- **`tools/helmholtz/`**: `ch9-0c2b-runs.sh` (stages `ratios`, `ab`) and `ch9-0c2b-tables.py` (the ratios, their
  spread, the constants, the A/B and its reading) on `common.py`.
- The report is `tetraleaf-validate/results/helmholtz-ch9-0c2b.md`.

No convention, dependency or Laplace path changes.

## Tests that prove it

1. **Unit** (`cost/helmholtz.rs`): the scaled prices for each source type (× 1, × r, × (1 + r)), the crossovers'
   factor (V: 1/r_P2P; X: r_P2L/r_P2P; W: 1/r_P2P), `Charges` the old values exactly.
2. **The builder** (`tests/helmholtz/`): with dipole sources, `Measured` against `Charges`:
   - the V and W/X crossovers per level in the formula's ratio;
   - `level_costs`' P2P, P2M and P2L in the ratio;
   - with charges, the default gives the old crossovers bit for bit.
3. **The FMM** (`helmholtz_near.rs`, a new `check_dipole_prices` on its small trees, 1, 2 and 4 ranks):
   - dipoles under `Measured` and under `Charges`, both within `NEAR_ERROR_BOUND` of the rules off against the direct
     sum;
   - P ranks the one-rank FMM's bits;
   - the choices (converted pairs per level) reported.
4. **The harness** (`check_defaults`): `Case::defaults` with dipoles is `HelmholtzFmmBuilder::new`'s bit for bit.

## Checks

- On the M6:
  - `cargo fmt --all -- --check`, Clippy (workspace all targets), `cargo doc --no-deps`;
  - the MPI list at 1, 2 and 4 ranks (opt-level 1);
  - `cargo test -p tetraleaf-exec` (the Helmholtz test modules) and `cargo test -p tetraleaf-validate` (opt-level 1);
  - `shellcheck`, the tables selftest.
- CI: as usual.

## Machine runs

- Kathleen, one node: `ratios` then, with the constants in, `ab`.
- locust, the quiet gate: the same.
- Never timed on the M6.

## Constraints and risks

- **Constraint 9:** the ratios are per class; the builder agrees the class as for every price.
- **Calibrations under the old default** (`next-task` rule 4):
  - CH4.0d2's, CH4.0d3's and CHA.7d3's constants were measured with charges and stay as they are; this task scales
    them for dipoles only;
  - CH9.0b2's matrix ran under charge prices; the A/B's error check covers W1 and W3 under the new ones;
  - the Yukawa and complex-k degree terms do not read the near rules.
- **A form that does not fit** (the spread above 25 %): a question, not a silent choice.
- **Effect on Laplace:** none (Helmholtz files; `cost/helmholtz.rs` is outside Laplace's paths).

## Pending runs

None.

## Open questions

For sign-off, in the PR:
1. **x86's P2M spread.** x86's complex-path P2M ratio spreads by 1.27, above the plan's 25 %: 12.1–12.3 at p = 22–26 and
   9.6–11.1 at p = 15.
   - Recommended: no degree-dependent form now. It is moot while x86 keeps the charges' prices, and CH9.0c3 would change
     P2M's cost anyway.
   - Alternative: fit a + b q² for the dipole term's P2M on x86 in a later task.
2. **CH9.0c3**, a batched host dipole P2M and P2L, off the list. The dipoles' P2M runs the reference per source point
   and costs 8–11× a charge's. Recommended: add it off the list. Alternative: no task.
3. **Adoption.** Recommended: as the plan's reading gives it, NEON takes the measured prices and x86 the charges'.
   Alternative: the charges' prices on every class, since NEON's gain is 0.3 % on the geometric mean.

## Done (2026-12-15)

Report `tetraleaf-validate/results/helmholtz-ch9-0c2b.md`.

- **Code.**
  - `DipolePrices` (the ratios, their scaling of `VCosts`, `WxCosts` and `HelmholtzCosts` by the source type), the
    constants per class and kind of k, `dipole_prices_for` (the ratios) and `adopted_dipole_prices` (NEON's; `None` on
    x86).
  - `HelmholtzFmmBuilder::dipole_prices(DipolePricing)`: `Measured` (the default), `Charges` (the old behaviour) and
    `Named`; `HelmholtzFmm::dipole_prices`.
  - The harness's `Case::dipole_prices` (`Charges` in `Case::new`, the library's in `Case::defaults`) and
    `--dipole-prices`.
- **Tests.**
  - `the_dipoles_prices`: the scaling, the crossovers' factors, `SAME`.
  - `the_adopted_dipole_prices`: NEON's ratios; none on x86 or the scalar ISA.
  - `check_dipole_prices` (`helmholtz_near`, 1, 2 and 4 ranks):
    - with charges alone the default's crossovers are `Charges`' bit for bit;
    - named ratios move the V, W and X crossovers by the factors, to 10⁻¹²;
    - both prices' outputs are within `NEAR_ERROR_BOUND` of the rules off; the one-rank FMM's bits;
    - the choices move: the sphere converts 5,810 and 4,978 V pairs against 6,094.
- **The ratios** (the in-FMM medians, f64, gradients):

  | class | P2P complex | P2P Yukawa | P2M complex | P2M Yukawa |
  | --- | ---: | ---: | ---: | ---: |
  | AVX-512 | 1.309 | 1.450 | 11.04 | 8.79 |
  | AVX2 | 1.592 | 1.284 | 11.01 | 8.75 |
  | NEON | 1.349 | 1.321 | 11.29 | 8.19 |

  The potential's P2P is CH9.0c2a's per-pair φ ratio; P2L is 1.
- **The A/B**, geometric mean of A / B over the cases whose pairs differ:

  | class | geometric mean | slower beyond the spread | reading |
  | --- | ---: | --- | --- |
  | NEON | 0.997 | none | adopt |
  | AVX-512 | 1.010 | W3 at kD 100 and 500 | keep `Charges` |
  | AVX2 | 0.994 | W3 at kD 500 | keep `Charges` |

  Every A run is within ε.

### Checks run

| command | where | result |
| --- | --- | --- |
| `cargo fmt --all -- --check`; `cargo clippy --workspace --all-targets -- -D warnings` | M6 | passed |
| `cargo test -p tetraleaf-exec --lib` (the two unit tests) | M6 | passed |
| `run-mpi-tests.sh` (opt-level 1): the whole list at 1, 2 and 4 ranks | M6 | passed |
| `cargo test -p tetraleaf-exec --lib --test helmholtz --test operator`; `cargo test -p tetraleaf-validate` (opt-level 1) | M6 | passed |
| `shellcheck`; `ch9-0c2b-tables.py selftest` | M6 | passed |
| the ratios | Kathleen 692634; locust | done |
| the A/B | Kathleen 692642; locust (rerun) | done |

### Deviations

- **P2L** has no counted level on any class: the W/X rule converts nearly every X pair. Only NEON's W1 at kD 100 ran
  4,219 units (ratio 2.43). The plan's fallback (the other class's) had nothing to take, so P2L stays at the charges'
  price (ratio 1) everywhere.
- **A failing class resolves to no scaling** (`adopted_dipole_prices` returns `None`), not to "ratios set to 1" as the
  plan worded it. Ratios of 1 price a point with a charge and a dipole as two charges, not as the one charge of the
  prices before this task.
- **The potential's P2P ratio** is CH9.0c2a's per-pair f64 φ ratio, because the runs had gradients. On AVX-512 the
  in-FMM gradient ratio (1.31) matches the per-pair one (1.31).
- **locust's first A/B pass** (07:10–07:18) overlapped the locust lane's builds and is set aside unread. The rerun ran
  with the lane off locust, at load 2.15 before its first launch.
- **The A/B reader** was written against the harness's "Leaves" and "Near pairs" tables after a first draft read a line
  that does not exist, before any A/B output was read.
