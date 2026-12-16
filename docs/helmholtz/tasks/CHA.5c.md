# CHA.5c The builder's tuning struct

Started 2026-12-16 on `tbetcke/h-cha-5c` (the Mac lane, off the priority list; the user named it, "/next-task CHA.5c").
Roadmap: CHA.5c (split from CHA.5 on 2026-12-15). Proposal: none (section HA: the *Done when* with constraint 1).

## Goal
`HelmholtzFmmBuilder` shows the user's settings alone; every measurement, oracle, H8 and rule-switch setting moves, with
its setter and docs unchanged, onto one `#[doc(hidden)]` `HelmholtzTuning` reached by `tune(|t| …)` and `tuning(t)`,
every output bit for bit.

## Acceptance (the roadmap's CHA.5c)
`HelmholtzFmmBuilder` shows the user's settings; the measurement, oracle and H8 settings of CHA.5's lists (as CHA.5b
leaves them) and the on/off switches of signed-off rules on one `#[doc(hidden)]` `HelmholtzTuning`, reached by
`tune(|t| …)` and `tuning(t)`; the harness, the tests, `spikes/census` and the current reports' scripts run; every output
bit for bit.

## Sign-offs
- The user, 2026-12-15 (at CHA.5's split): "Closure over setters (Recommended)": `HelmholtzTuning` holds the moved
  chained setters; `builder.tune(|t| t.near_v(x).c_leaf(c))` and `builder.tuning(t)`.
- The user, 2026-12-16 (in this session, before the plan): "Problem, resources, method (Recommended)": the builder keeps
  what describes the problem, the resources and the M2L method a user picks; everything else goes behind `tune`.

## The split
- **The builder (16 setters, with `new` and `build`):** `charges`, `sources`, `vectors`, `gradients`, `domain`,
  `max_points_per_leaf`, `max_level`, `threads`, `backend`, `host_fallback`, `table_store`, `dense_budget`, `phi_step`,
  `m2l`, `diagonal`, `p2p_kernel`; and the getters `priced_near_costs`, `priced_cost_model` (they read the tuning's
  dipole pricing).
- **`HelmholtzTuning` (48 setters):** `degree_rule`, `c_leaf`, `block_budget`, `dense_node_budget`, `node_tables`,
  `multipole_routing`, `top_bytes`, `multipole_buffers`, `global_assignment`, `work_cut`, `cost_model`, `m2l_mul_add`,
  `m2l_max_degree`, `batched_term`, `m2l_block_targets`, `auto_plane_wave`, `m2l_plane_wave_min_degree`,
  `plane_wave_precision`, `plane_wave_budget`, `plane_wave_split`, `plane_wave_raise`, `rcr_split`, `rcr_budget`,
  `diagonal_build`, `diagonal_damping`, `diagonal_tolerance`, `diagonal_costs`, `yukawa_m2l_costs`, `v_costs`,
  `wx_costs`, `diagonal_budget`, `diagonal_chunk`, `signatures_per_rank`, `diagonal_tables_by_leader`,
  `phi_fingerprint_salt`, `reference_leaves`, `m2l_tables_everywhere`, `m2l_overrides`, `empty_boxes`, `near_v`,
  `near_wx`, `v_after_plan`, `v_raised_price`, `yukawa_v_price`, `dipole_prices`, `pruning`, `pair_calls`,
  `diagonal_rcr_on_host`. Its `Default` is the builder's defaults of these fields (`new`'s values today).

## Read first
- Review 2026-11-12, P2, P5; 2026-11-19, P2, P6, P7; 2026-11-24, P2; 2026-12-14, P2 (checked 2026-12-16: the builder
  has 64 public methods on `main`, 6 of them `#[doc(hidden)]`).
- `helmholtz/fmm.rs` (the builder, its fields, `new`, the setters), `helmholtz/fmm/build.rs` (`impl
  HelmholtzFmmBuilder`: the build steps read the fields as `self.<field>`).
- The callers: exec's Helmholtz tests (`helmholtz_common/`, the five MPI executables, `tests/helmholtz/`),
  validate's `src/helmholtz_accuracy.rs`, `examples/helmholtz_{accuracy,boxes}.rs`, `tests/helmholtz_accuracy.rs`,
  and `spikes/census` (its own workspace).

## Changes
- `tetraleaf-exec/src/helmholtz/fmm.rs`: `#[doc(hidden)] pub struct HelmholtzTuning` (`Clone`, `Debug`, `Default`) with
  the 48 fields and their setters, moved verbatim (each `self.x = v; self`, the docs the same but for links to the
  builder's methods); the builder holds `tuning: HelmholtzTuning` and gains `tune(f: impl FnOnce(HelmholtzTuning) ->
  HelmholtzTuning)` and `tuning(t)`; its docs and `new`'s list the user's settings and point to `HelmholtzTuning`.
  `fmm/build.rs` and `fmm.rs` read the moved fields as `self.tuning.<field>`. `helmholtz/mod.rs` re-exports
  `HelmholtzTuning`.
- Callers: a tuning setter on a builder chain becomes `.tune(|t| t.<setter>(…))`, consecutive ones in one closure.
  Laplace's `FmmBuilder` has setters of the same names (`work_cut`, `cost_model`, `plane_wave_split`, `m2l_mul_add`,
  `multipole_routing`) and `tetraleaf-plan` an `empty_boxes`: Laplace's files (`tests/mpi_exec.rs`,
  `tetraleaf-validate/src/scaling.rs`, exec's `src/fmm.rs`) and `tetraleaf-plan` are not touched.
- Intra-doc links to the moved setters (`HelmholtzFmmBuilder::near_v` and the like) point to `HelmholtzTuning`.
- `tetraleaf-exec/CLAUDE.md` and `tetraleaf-validate/CLAUDE.md`: the rule (a new measurement or test setting goes on
  `HelmholtzTuning`) and the names the files use.
- `HelmholtzOperator`'s `with_*` setters and `HelmholtzFmm`'s getters stay as they are (the operator is CHA.5e's).
- Conventions: none. Public API: 48 builder setters move to `HelmholtzTuning` (a hidden type); `tune`, `tuning` added.

## Tests that prove it
- **The closure is the struct** (new, `tests/helmholtz/tuning.rs`, no MPI; written first, failing to compile on `main`):
  `HelmholtzFmmBuilder::new(k, d)` and `new(k, d).tuning(HelmholtzTuning::default())` have the same `Debug` output;
  `new(k, d).tune(|t| t.c_leaf(3.0)).tune(|t| t.near_v(VNear::Off))` equals `new(k, d).tuning(HelmholtzTuning::default()
  .c_leaf(3.0).near_v(VNear::Off))` (`Debug`, which prints every field and f64 in its shortest round-trip form); a
  `tuning(t)` replaces what an earlier `tune` set.
- **Every output bit for bit:** by construction (the same fields, values and reads; only their path changes). Checked by
  validate's `check_defaults` (`Case::defaults` against `HelmholtzFmmBuilder::new` with nothing set, bit for bit), the
  Helmholtz MPI executables at 2 and 4 ranks (their one-rank FMM and cross-setting bit checks), `cargo test
  --workspace` at opt-level 1, and CI.
- **The callers run:** every exec and validate target builds (Clippy all targets, `--features cpu`, `--features
  rustfft`); `spikes/census` builds and its tests pass from `spikes/` (`tetraleaf-spike-census`); the reports' current scripts call the examples,
  whose flags do not change (the harness maps them to `tune`).

## Checks
`/verify` on the M6 (correctness only): fmt; Clippy (default, examples, workspace all targets; exec and validate with
`cpu`; validate with `rustfft`); docs `-D warnings`; `cargo test` (CI's form) and `--workspace` at opt-level 1; the MPI
list at 2 and 4 ranks; `spikes/census`: `cargo clippy -p tetraleaf-spike-census --all-targets -- -D warnings` and `cargo test -p tetraleaf-spike-census`
from `spikes/`.

## Machine runs
None: nothing is timed and no output can change.

## Constraints and risks
Constraint 1: no Laplace path; Laplace's builder and files are left alone (the name clashes above). Risk: a mechanical
rewrite catching a Laplace call of the same name; the compiler rejects `.tune` on `FmmBuilder`, and the plan excludes
Laplace's files.

## Results (2026-12-16)
- `HelmholtzFmmBuilder` has 16 user setters, `new`, `build`, the getters `priced_near_costs` and `priced_cost_model`, and
  the hidden `tune` and `tuning`. `HelmholtzTuning` (`#[doc(hidden)]`, `Clone`, `Debug`, `Default`) has the 48 setters,
  moved by a script with their bodies and docs (links to the builder's methods renamed). Its `Default` is `main`'s
  `new()` values field for field (the self-review compared all 66 fields).
- The build steps read `self.tuning.<field>`; no builder method writes a tuning field, so `tuning(t)` is not
  order-dependent.
- The callers were rewritten by a script that wraps a tuning setter with arguments in `.tune(|t| …)` and merges
  consecutive ones. It skips the operator's `plane_wave_precision(l)` and `DipolePrices::{v_costs, wx_costs}(costs,
  sources)`, whose names clash. The rewrite covers exec's Helmholtz tests (about 300 calls), validate's `run`
  (40) and `spikes/census` (4). Laplace's files and tetraleaf-plan are untouched. The harness's flags are unchanged.
- Public rustdoc names the hidden type in code text, never as a link: rustdoc renders a link to a hidden item as a
  dangling href, without a warning.
- `tests/helmholtz/tuning.rs` (two tests) failed to compile on `main`, then passed.

## Checks run (the M6, on `df50c9b2`)
All passed:
- fmt; Clippy (default, examples, workspace all targets, exec and validate `--features cpu`, validate `--features rustfft`);
  `cargo doc --no-deps` `-D warnings`.
- At opt-level 1: CI's `cargo test`, the doc tests and `cargo test --workspace`.
- The MPI list at 2 and 4 ranks (36 launches).
- `spikes/census` from `spikes/`: Clippy `-D warnings` and `cargo test -p tetraleaf-spike-census` (8 tests).

After the self-review's comment fixes (the next commit): fmt, exec's Clippy, exec's docs and `cargo check --features cpu`.

## Deviations
- The test is in a new `tests/helmholtz/tuning.rs` rather than `build.rs` (which tests the operator's build).

## Pending runs
None planned.

## Open questions
None (both shapes signed off).
