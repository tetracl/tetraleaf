# tetraleaf-validate

Purpose: error metrics, point distributions, accuracy sweeps, calibrations and timing reports for the
tetraleaf-* crates, Laplace and the Helmholtz family; development tooling, never a dependency of a
library crate. This file holds the crate's rules and checks. What each module and example measures and
every option it takes are in its docs (`lib.rs`, "Contents"; each example's `//!` header); why it was
added, in the task record that added it and in its report under `results/` (Laplace: the phase briefs,
`docs/phase1/` to `docs/phase6/`; Helmholtz: `docs/helmholtz/tasks/<ID>.md` and
`docs/helmholtz/progress.md`). The full file before it was cut to its rules (Helmholtz CHA.9a2):
`git show 340c8665:tetraleaf-validate/CLAUDE.md`.

## Map
- Shared: `points`, `metrics`, `SplitMix64` (no `rand`; it and `points::{cube, plummer}` are
  tetraleaf-test-support's, re-exported, Helmholtz CHA.4), `bench` (timing helpers, the machine line),
  `node_memory` (the resident memory per node, Helmholtz CH8.0d).
- Laplace: `accuracy` (single translations), `fmm_accuracy` (the complete FMM), `calibration` (p and
  the leaf size), `p2p_kernels`, `p2p_device` and `device_fmm` (both feature `gpu`), `peaks`
  (per-device peaks), `scaling` (the distributed FMM at scale).
- Helmholtz: `helmholtz_workloads` (W1–W4 of proposal §9.1), `helmholtz_flags` (the harness examples'
  one settings parser, Helmholtz CHA.5d), `helmholtz_accuracy` (the FMM against the
  sampled direct sum), `helmholtz_boxes` (the box measure and the level study), `helmholtz_calibration`
  (the degree rule's fits), `helmholtz_fmm3d` (FMM3D's files and the crosscheck),
  `helmholtz_yukawa_pairs` (Yukawa's truncation per pair), `helmholtz_diagonal_pairs` (the diagonal form's
  rounding per pair under damping).
- Examples on MPI, any number of ranks unless their docs say one: `fmm_accuracy`, `calibrate`,
  `p2p_fmm`, `p2p_kernels`, `scaling`, `node_tables`, `collectives`, `dipole_cost`,
  `helmholtz_accuracy`, `helmholtz_boxes` (one rank), `helmholtz_calibrate`, `helmholtz_fmm3d`, and the
  device examples (feature `gpu`, one rank): `device_fallback`, `leaf_kernels`, `translation_kernels`,
  `m2l_kernels`, `rotation_kernels`, `autotune`, `device_fmm`, `gemm_variants`, `layout_sweep`; their
  shared helpers (`time`, `warm_up`, `relative_l2`, the GEMM spike's figures) in the module
  `device_examples` (feature `gpu`, Helmholtz CHA.4).
- MPI-free examples: `accuracy`, `timing`, `tables`, `plane_wave_parts`, `helmholtz_m2l`, `helmholtz_table_build`,
  `helmholtz_rcr_pair`, `helmholtz_conversions`, `helmholtz_leaf`, `helmholtz_yukawa_pairs`,
  `helmholtz_diagonal_pairs`, `helmholtz_dipole_p2p`, `laplace_leaf`, `p2p_blocks`.

## Rules
- `publish = false`. No library crate depends on this crate, not even as a dev-dependency (it depends
  on tetraleaf-exec: a cycle); crates keep their own small test helpers. The one workspace crate that
  does is the tool tetraleaf-bench (a default member: `fmm_accuracy`'s `Oracle` and `Distribution`,
  `calibration::Precision`, `metrics`, `points`, `SplitMix64`, `scaling::Workload`, and the device
  features passed through): a change to those keeps it building.
- Examples measure and report; nothing asserts a timing. Tests cover the metrics, the distributions and
  the harness's columns, and run small smoke cases only.
- Seeded and deterministic apart from timings: every point, charge and sample from a named seed (in
  `scaling` every point and charge by its index, `Workload`).
- Every accuracy figure names its measure (`metrics`; docs/phase1/README.md, "Error measures";
  proposal §9.1 for Helmholtz: relative ℓ2 of φ and of ∇φ at the samples, and the box measure).
- Conventions: docs/CONVENTIONS.md, cited as `CONVENTIONS §3.x`; never change one here.
- `unsafe_code = "forbid"` (`Cargo.toml`).

### MPI and ranks
- The root rules apply ("MPI"). Every harness that runs an FMM on several ranks (the Map says which run on
  one) works on any number of them: each rank passes its share of the points, the oracle is computed once and sharded over the ranks
  (`Oracle::sharded`, `calibration::Reference::sharded`, `helmholtz_accuracy`'s `Oracle`), errors,
  trees and timings are reduced over the ranks, and rank 0 prints.
- A setting the run cannot honour is refused before MPI starts (an ISA the machine lacks, `--phi-step
  rustfft` without the feature) or, once it has, on every rank before any collective (`HarnessError`:
  `--reference` above `REFERENCE_MAX_POINTS`, a factor that does not divide the ranks, several vectors
  with errors or invariance). Input files (`helmholtz_fmm3d compare`) are read on every rank before the
  first collective. A failed check exits 1 on every rank (`scaling --invariance`).
- What a row reports across ranks: a time is the slowest rank's; a count is summed over the ranks. A
  work count (`v_pairs`, interactions, Batched's visits) is counted once by its owner, so it is the
  same on every rank count; traffic counts (`remote_multipoles`, `source_points`) and `left_out` (a
  `Global` box on each rank) vary with the ranks. A size or memory is the largest rank's unless named
  a sum.

### The Helmholtz harness
- `helmholtz_accuracy::Case::new` names each setting it has always named (Rotation, the diagonal form
  off, `TransferBuild::Direct`, `VNear::Off`, `WxNear::Off`, `Pruning::Off`, the empty-box rule,
  Batched's term and Auto's waves on, the product φ step) so that the earlier reports' runs repeat whatever the library's
  default; `Case::defaults` is every setting the library's, and `check_defaults` holds it bit for bit to
  `HelmholtzFmmBuilder::new` with nothing else set, at real and complex k and on Yukawa, each case
  shown to reach the settings it holds (Helmholtz CHA.15). A changed library default updates `Case::defaults`
  and leaves `Case::new`; the examples' own defaults stay as they are for the same reason (their docs
  name them).
- A new builder setting (most go on `HelmholtzTuning`, set in `run` through `tune`, Helmholtz CHA.5c)
  gets a `Case` field (`None` the library's, or the old value named in `Case::new`) and, where a run
  varies it, an option in `helmholtz_flags` (a field of `HarnessFlags`, its words, `apply`, a row of
  its tests and of its module table), never one example's own parse; a measurement setting of the
  library (`M2lOverride`, `VAfterPlan`, `reference_leaves`, …) is empty or off in both constructors.
- `helmholtz_flags` is the one parser of `helmholtz_accuracy`, `helmholtz_boxes` and `helmholtz_fmm3d`
  (Helmholtz CHA.5d): each shared flag's words once, a setting not named the base case's
  (`--settings harness|defaults`: `Case::new` or `Case::defaults`), so an example keeps no literal default
  of a `Case` field. An example keeps its own flags (`OWN`) only where its words differ; boxes and fmm3d
  name the shared settings beyond their older ones in a line "Settings named:". A launch whose run fails
  exits non-zero on every rank. `tools/helmholtz/cha-5d-ab.py` with `cha-5d-lines.txt` compares two builds'
  rows line for line (times masked): rerun it when a parse changes.
- New `Row` fields, table columns and summary keys go after the existing ones, which keep their order and
  meaning, so that the earlier reports' scripts read old and new outputs alike. `helmholtz_calibrate`'s
  `point:` lines stay readable by `fit` and `refit` in every earlier form.
- The oracle is `tetraleaf_ref::helmholtz::p2p::direct_sum` in f64 (with `direct_sum_dipoles` where the
  sources have dipoles, Helmholtz CH9.0b2), which leaves out 1/(4π): `Oracle` applies it. Yukawa runs as `--kd 0 --kim κ` (k = iκ) on any workload; W1 and W2,
  whose N comes from the wavelength, take a fixed N there (`w1:<n>`, `w2:<n>[x<r>]`). Workload names are parsed in one place,
  `Workload::from_name`.
- `Row::memory` (Linux only; `None` on macOS) is the resident growth over the build and evaluations after
  a peak reset: a lower bound, since an FMM after other work in one process may reuse pages (even 0).
  Tests hold its columns to consistency and the peak itself to a probe (`check_peak_probe`), never
  `growth > 0`.
- `Row::memory` sums the ranks' `VmRSS`/`VmHWM`, which count a shared window's pages once per rank that
  read them. The memory per node is `Row::node_memory` (`Case::node_memory`, `--node-memory ms`; Linux):
  each rank's `Pss` sampled by a thread and summed over the node by time (`node_memory`, Helmholtz
  CH8.0d). The sampler slows the ranks: timed launches run without it.
- `helmholtz_workloads` is ported point for point from the census spike; `spikes/census`'s
  `tests/ported_workloads.rs` checks it, so a change here is checked by hand from `spikes/`.

### Reports and scripts
- Historical measurements live in Markdown reports such as `results/helmholtz-<id>.md`, or the phase reports
  (`results/phase4-m3max.md`, `phase5-*.md`, `phase5n-kathleen.md`, `phase5s-<task>.md`, `phase6-*.md`).
  Never CSV or raw output in the repo (`.gitignore` does not cover `*.csv`); archive raw output outside the repository.
- An example that times or runs for minutes is not registered for `run-examples`; its `Cargo.toml`
  entry says why.
- Each measuring task's runs are a script: `tools/helmholtz/tasks/<id>-runs.sh` (stages; the quiet gate
  on macOS, `GATE=1` elsewhere) and `<id>-tables.py` on `tools/helmholtz/common.py` (`parents[1]` on
  `sys.path`); the living tools a rule reruns stay in `tools/helmholtz/` (its `README.md`). Laplace's
  sweeps are cases of `tools/scaling/run.sh` (`ONLY`, the per-machine constants such as `BUDGET`, the
  quiet gate `QUIET_*`; a task's own sweep in `tools/scaling/records.sh`), under Slurm through
  `tools/kathleen/jobs/sweep.sbatch`; FMM3D's side is `tools/fmm3d/`. A report's reproduction line names
  the script and stage, and `.github/scripts/repo-checks.py` holds every named path to an existing file.
- Timed launches: release builds, the BLAS thread variables at 1, ranks × threads named, one setting per
  launch where a decision rests on a time, in A B B A order. A quiet gate leaves out this user's own
  launches (`prterun`, `prted`, the example's processes: Open MPI 5 starts the ranks outside the
  launch's process group); copy it from `tools/helmholtz/ch2-1d3c2-runs.sh`, not from an older script. Every `scaling` report names where its ranks ran
  (`Placement`, `SlurmJob`); Kathleen jobs run with `PSM2_TID=0` (`tools/kathleen/env.sh`).
- `scaling` takes the library's defaults where a setting is `None` (Phase 6 T11, decision 7), measures
  one configuration per launch, and moves outputs back by index for invariance, never gathered.

### Spikes that depend on this crate
`spikes/p2p-simd` (the inputs of its green-kernels comparison; green-kernels never enters here),
`spikes/census` (W4's distributions, the workloads' check), `spikes/device-arith` and
`spikes/download-path` (`spikes/README.md`'s table). All build in the spikes' workspace, not
the root's: a change they cite is checked by hand from `spikes/` (`spikes/README.md`).

## Features
One line each: the module or example docs, the record or report, the checks.
Laplace (records in `docs/phaseN/`, reports in `results/`):
- Operator accuracy (Phase 1 T7, Phase 2): `accuracy`, `metrics`; examples `accuracy`, `timing`,
  `tables`; `tests/accuracy.rs`.
- FMM accuracy, uniform and adaptive (C3.2, C3.3; ranks Phase 5 T6): `fmm_accuracy`; example
  `fmm_accuracy` (the one example registered for the weekly `run-examples`, 3 ranks);
  `tests/fmm_accuracy.rs`.
- Calibration of p and the leaf size (C3.4; leaf rule Phase 3S T7): `calibration`; `calibrate`,
  `p2p_fmm`.
- P2P kernels (Phase 3S C3S.6; device rows Phase 4 T6; `--isa` Phase 6 T6): `p2p_kernels`,
  `p2p_device`; `tests/p2p_kernels.rs`. The leaf kernels against the reference per point, one thread, L2P bit-checked first
  (Helmholtz CH4.9d): `laplace_leaf`; `tools/helmholtz/tasks/ch4-9d-runs.sh`, `ch4-9d-tables.py`. The P2P kernels per call, one thread, every
  ISA, with a hash of every output bit (Helmholtz CHA.24): `p2p_blocks`; `tools/helmholtz/tasks/cha-24-runs.sh`, `cha-24-tables.py`;
  its kinds `helmholtz cq 8`, `yukawa`, `yukawa 8` (Helmholtz CH9.2b, their charges from a stream of their own so the earlier
  kinds' bits stay): `tools/helmholtz/tasks/ch9-2-runs.sh groups`, `ch9-2-tables.py groups`.
- Device kernels and the device FMM (Phase 4 T5–T13, Phase 4S T7, Phase 6 T7; `results/phase4-m3max.md`,
  docs/design/device-path.md §18): `device_fmm`, `peaks`; the device examples; `tests/device_fmm.rs`
  (feature `cuda`; `cpu` until Helmholtz CHA.19). Helmholtz CH7.5c: `layout_sweep`'s part `planewave`; CH7.5e: its part `auto` (the device
  `Auto` against `PlaneWave` with `Auto`'s near pairs; `tools/helmholtz/tasks/ch7-5e-runs.sh`, `ch7-5e-tables.py`).
- Scaling and the distributed FMM (Phase 5 T10; 5N T2–T4; 5S T0–T9; Phase 6 T2, T5, T6, T7, T11–T13;
  Helmholtz CH6.2i): `scaling` (the workload, inputs, errors, the one-rank reference, invariance);
  examples `scaling`, `node_tables`, `collectives`, `plane_wave_parts`; `tools/scaling/run.sh`,
  `tools/kathleen/jobs/correctness.sbatch`; `tests/scaling.rs`.
- Dipoles (Phase 6 T8, T8d): `accuracy::sweep_sources`; `dipole_cost`; `results/phase6-dipoles.md`.
- FMM3D, Laplace (Phase 6 T9): `fmm_accuracy::Oracle::of_targets`; `tools/fmm3d/`;
  `results/phase6-fmm3d.md`.

Helmholtz (records `docs/helmholtz/tasks/<ID>.md`, reports `results/helmholtz-<id>.md`; checks in
`tests/helmholtz_accuracy.rs` unless named):
- Workloads and the leaf rule's trees (CH3.0b; `W1n` CH2.1b, `W2n` CH2.3d2): `helmholtz_workloads`;
  `tests/helmholtz_leaves.rs`, the ignored `tests/helmholtz_leaves_sweep.rs`.
- The accuracy harness (CH3.1c, then every task that measured the FMM; each `Case` field and option names
  its task): `helmholtz_accuracy`; example `helmholtz_accuracy` (`--levels` and its tables, with the parts and
  thread-seconds summed over the ranks, CH8.4);
  `check_harness`, `check_fmm`, `check_levels`, `check_defaults` and one check per feature. The work per
  level and kind of every rank and its per-run fit (CHA.7d1; `Row::rank_work`, `Row::work_fit`, `--work`), the
  cost model with fixed constants (CHA.7d2; `Row::work_costs`, `Row::work_model`, net of the diagonal form's
  barriers; "Work model per rank"): `check_work`. The work-weighted cut (CHA.7e2; `Case::work_cut`,
  `--work-cut`, `Row::cut`, the build part "cut"): `tools/helmholtz/tasks/cha-7e2-runs.sh`. The replicated top and the
  stores per level (CH8.1a; `Row::rank_memory`, `--top`) and the top's byte cap (CH8.1b; `Case::top_bytes`,
  `--top-bytes`, `Row::top`, `RankMemory::messages`) and the local windows (CH8.1d; the per-level columns "locals saved
  MiB max", "window ghosts max"): `check_top`. The routing (CH8.2; `Case::routing`, `--routing`, `Row::routing`), the
  exchange's buffers (`RankMemory::sent`, `exchange_buffers`) and the rows no block holds (`RankWork::rest`,
  `modelled_rest`, `per_call`; "Work model"'s Global columns): `check_top`, `check_work`; `tools/helmholtz/tasks/ch8-2-runs.sh`,
  `ch8-2-campaign.sh`. The assigned `Global` locals (CH8.6b; `Case::global_assignment`, `Shared` in `Case::new`,
  `--global-assignment`, `Row::global`, "Work model"'s last three columns): `check_top`; `tools/helmholtz/tasks/ch8-6-runs.sh`,
  `ch8-6-campaign.sh`, `ch8-6-tables.py`. The multipole exchange's buffers (CH8.8; `Case::multipole_buffers`, `PerLevel` in
  `Case::new`, `--multipole-buffers`, `RankMemory::held`, `Row::multipole_buffers`, "Top and stores per rank and node"'s last
  three columns): `check_top`; `tools/helmholtz/tasks/ch8-8-runs.sh`, `ch8-8-campaign.sh`, `ch8-8-tables.py`.
- Degree calibration (CH3.3, CH4.3c2, CH4.3c3, CH2.3d1, CH2.3d2): `helmholtz_calibration`;
  `helmholtz_calibrate` (`fit`, `refit`); `check_calibration_scan`, `check_yukawa_rule`.
- FMM3D comparison (CH3.6, CH6.2d, CH4.4a, CH4.5, CH2.5, CH5.3): `helmholtz_fmm3d`; `helmholtz_fmm3d`
  (`problem`, `compare`, `errors`), `tools/fmm3d/run.sh helmholtz`; `check_fmm3d_measures`. The example
  writes each log line in one write (`log_line!`): Open MPI 5 split `eprintln!`'s pieces into the table.
- Box measure and level study (CH4.0b, CH4.4b, CH4.8a; the regimes' lines CH5.1a; `--diagonal` and the
  classes' lines CH5.1c2; `--diagonal level`, `Case::diagonal_tolerance` CH5.4b1; `--diagonal fmm`,
  `--rule ch5-1b` CH5.4b2): `helmholtz_boxes`;
  `helmholtz_boxes`; `check_box_study` (against `helmholtz_fmm3d`'s crosscheck, bit for bit).
- Yukawa pairs (CH2.3d1): `helmholtz_yukawa_pairs`; its example.
- The diagonal form's damping factor per pair (CH5.1c1): `helmholtz_diagonal_pairs`; its example
  (`tools/helmholtz/tasks/ch5-1c1-runs.sh`); `tests/helmholtz_diagonal_pairs.rs` (no MPI).
- Per-pair and per-point timings, MPI-free: `helmholtz_m2l` (CH3.2a–c, CH2.1d3a), `helmholtz_rcr_pair`
  (CH4.0i), `helmholtz_conversions` (CH4.1a), `helmholtz_leaf` (CH4.9a1, a2a, a2b, b1, b2, CH2.1e),
  `helmholtz_dipole_p2p` (CH9.0c2a: the dipole kernels against the reference and the charges' kernels); all
  but `helmholtz_rcr_pair` check their fast paths against the reference before timing.
- The φ step's rustfft (CH4.6a2): feature `rustfft`, passed to tetraleaf-exec; `check_rustfft` (with the
  feature), `check_phi_steps`.
- Dipoles (CH9.0b2; `results/helmholtz-ch9-0b2.md`): `Case::sources`, `Case::moments`, the oracle's
  `direct_sum_dipoles`; `--sources`, `--moments` in `helmholtz_accuracy` and `helmholtz_fmm3d` (the driver's
  `NDFMMHD1`, `tools/fmm3d/run.sh`'s `H_SOURCES`); `check_dipoles`. The dipoles' prices (CH9.0c2b;
  `results/helmholtz-ch9-0c2b.md`): `Case::dipole_prices` (`Charges` in `Case::new`, the library's in `Case::defaults`),
  `--dipole-prices`; `check_defaults_dipoles`; `tools/helmholtz/tasks/ch9-0c2b-runs.sh`, `ch9-0c2b-tables.py`.
- The final comparison's harness (CH9.1a1; `results/helmholtz-ch9-1a.md`): the oracle's cache
  (`Oracle::cached`, `Problem::fingerprint`, `oracle_path`; `helmholtz_fmm3d --oracle-cache`), `compare
  --phi-step` and the φ step in its header; `tools/helmholtz/ch9-1-runs.sh`, `ch9-1-matrix.txt`,
  `ch9-1-tables.py`; `check_oracle_cache`.
- The final comparison's report tools (CH9.1c1; `docs/helmholtz/tasks/CH9.1c1.md`): `compare`'s table "Levels"
  (ours per level and kind, `Row::kind_seconds`, `m2l_seconds`, `p2p_seconds`); `ch9-1-runs.sh`'s stage `trace`;
  `tools/helmholtz/ch9-1c-tables.py` (the comparison, the flags above 1.1×, the trace by stage and level).
- The Kathleen runs (CH9.1b; `results/helmholtz-ch9-1b.md`): `ch9-1-runs.sh`'s `NODES` (ours over several nodes, the
  split's ranks the total); `ch9-1c-tables.py splits` (the node's split) and `nodes` (the multi-node rows' efficiency).
- The device path beside the host's (CH7.6; `results/helmholtz-ch7-6.md`): `Case::backend` (`Host` in both constructors),
  `Row::device` (`DeviceSummary`: transfers, launches, placement; feature `gpu`), `helmholtz_fmm3d compare --backend
  host|cuda` and its tables "Work" (counts per level and kind) and "Device"; `ch9-1-runs.sh`'s `DEVICE_SPLITS`,
  `F_DEVICE`; `ch9-1c-tables.py device`, `kinds`; `tests/device_fmm.rs`' Helmholtz check (feature `cuda`, any rank count).
- The device's resident expansions and constants (Helmholtz group B: CH7.8, CH7.9, CH7.5g; `docs/helmholtz/tasks/group-b.md`):
  `Case::device_kind_sync` (off in both constructors), `--device-kind-sync`, `DeviceSummary::host_calls` and
  `diagonal_s2f_ns` (the "Device" table's last two columns); `ch9-1-runs.sh`'s `DEVICE_ARGS`, `DEVICE_MEMORY_MS`;
  `tools/helmholtz/tasks/group-b-runs.sh`, `group-b-tables.py`. `Case::machine_class_backend` (`None` in both constructors;
  #417's oracle setting): a host case that is the reference of a CUDA case names `Some(Backend::Cuda)` (Helmholtz CHA.19;
  `tests/device_fmm.rs`).
- Yukawa on the host (group D: CH2.3h, CH2.3g, CH2.1d3d, CH2.1d3c3, CHA.7d4; `results/helmholtz-group-d.md`): the rule names
  `ch5-4b`, `ch2-3h-plateau`, `ch2-3h-fieldnorm`, `ch2-3h-norm` and `potentials:<rule>` (the box measure at a potentials-only
  build's degrees); `Case::pruning_spacing`, `Case::wave_halving` (`Some(false)` in `Case::new`, the library's in
  `Case::defaults`), `--pruning-spacing`, `--wave-halving`; `--yukawa-v predicted`, `Row::yukawa_predicted_differs` (`/vpred`); `--rule ch2-3h` and `--sparse-leaves n,β|off` (Helmholtz CH2.3i: Yukawa's term on sparse trees;
  `tools/helmholtz/tasks/ch2-3i-runs.sh`, `ch2-3i-tables.py`); `--rule ch2-3i`, `--sparse-leaves n,β,g` and the "Leaves" table's
  last column `Row::tree_growth` (Helmholtz CH2.3k: the factor on surface trees alone; `ch2-3k-runs.sh`, `ch2-3k-tables.py`);
  `Case::wave_floor` (`Kept` in `Case::new`, the library's in `Case::defaults`), `--wave-floor kept|F|default` and "M2L per
  level"'s last column `Row::term_tolerances` (Helmholtz CH2.3j: Auto's Yukawa waves near their floor; `ch2-3j-runs.sh`,
  `ch2-3j-tables.py`);
  `helmholtz_accuracy` starts each run's case from `HarnessFlags::case` (a shared flag its loop does not copy reached no run
  before group D); `tools/helmholtz/tasks/group-d-runs.sh`, `group-d-campaign.sh`, `group-d-tables.py`, `group-d-fit.py`.
- The build's fixed steps (CH4.7a; `docs/helmholtz/tasks/CH4.7a.md`): `Case::points_per_thread` (`Off` in `Case::new`,
  the library's in `Case::defaults`), `--points-per-thread`, the build part "pool" and `Row::pool_threads`;
  `helmholtz_accuracy`'s table "Build" to the microsecond below 0.1 s; `tools/helmholtz/ch4-7a-runs.sh`, `tools/helmholtz/tasks/ch4-7a-tables.py`.
- The pool capped by the planned work (CH4.7b2d1; `docs/helmholtz/tasks/CH4.7b2d1.md`): `Case::work_per_thread` (`Off` in
  `Case::new`, the library's in `Case::defaults`), `--work-per-thread`, `Row::pool_work` and the "Build" table's last
  column "pool work s"; `tools/helmholtz/tasks/ch4-7b2d1-runs.sh`, `ch4-7b2d1-tables.py`.
- The tables' build per family and level (CH4.7b1b; `docs/helmholtz/tasks/CH4.7b1b.md`): the MPI-free example
  `helmholtz_table_build` (one level's tables at one thread, one point per launch), `TableLevel::modelled` and "M2L tables
  by level"'s last column "modelled s"; `tools/helmholtz/ch4-7b1b-runs.sh`, `ch4-7b1b-fit.py`.
- The final comparison's interface rows (CH9.1a2a; `results/helmholtz-ch9-1a2a.md`): `helmholtz_fmm3d`'s files of several
  vectors and of potentials only (`write_vectors_problem`, `read_sampled_vectors`, `read_full_vectors`, `sample_errors_all`),
  `--vectors`, `--no-gradients` and `--node-memory` in `helmholtz_fmm3d` (`NodeMemory::cells`, one table "Node memory" for
  both examples); the matrix's `vec8` and `pot` modifiers and `memory` runs; `check_fmm3d_measures`' `fmm3d_vectors`.
- The regular volume grid (CH9.1a2b1; `results/helmholtz-ch9-1a2b1.md`; review M26, M33): `helmholtz_workloads::Workload::Grid`
  (`grid:<n>`, n = m³ cell centres; the harness's own, not the census's); `check_grid`; the matrix's `m26`, `m33` rows.
- The form choice on the build (CH4.7b2a; `docs/helmholtz/tasks/CH4.7b2a.md`): `Case::form_choice` (`Rules` in `Case::new`
  since CH4.7b2b's default `Machine`, `None` in `Case::defaults`), `--form-choice` (`machine`, `rules`, `build`, `decided`,
  `matrices`), `Row::form_choices` and the table "Form choice"; `tools/helmholtz/ch4-7a-runs.sh`'s stage `form`,
  `ch4-7b2a-tables.py`; group C's campaign (`tools/helmholtz/tasks/group-c-runs.sh campaign`, `group-c-tables.py campaign`,
  `results/helmholtz-group-c.md`).
- Laplace's rows of the final comparison (CH9.1a2b2; `results/helmholtz-ch9-1a2b2.md`; the H4 gate's B14, B15): `scaling::ChargeDensity`
  and `Workload::density` (`Random` in `Workload::new`), `scaling --density`, `density=` at the summary's end; `tests/scaling.rs`'
  `constant_density`; `tools/scaling/run.sh`'s `T9_DISTS`, `T9_STRATEGY`, `T9_DENSITY`; `ch9-1-runs.sh`'s stage `laplace`.
- The final comparison's report (CH9.1c2; `results/helmholtz-ch9-1c.md`): `compare` prints ours' seconds to the microsecond
  below 0.1 s; `ch9-1c-tables.py` reads FMM3D's seconds from the launch logs, counts one run at several ε once, and
  `versus` sets a rerun beside its campaign.
- Several vectors per call (CH9.2; `results/helmholtz-ch9-2.md`): `tools/helmholtz/tasks/ch9-2-runs.sh` (`levels`, `groups`,
  `v8`, `one`), `ch9-2-tables.py` (`levels`, `groups`, `kinds`).
- The matrix beyond the two-hour budget (CH9.1d1; `results/helmholtz-ch9-1d.md`): `tools/helmholtz/tasks/ch9-1d-runs.sh`'s
  steps (SKIP, the M6's `m6`); `ch9-1-runs.sh`'s BOXES_STUDY and the stage `eps` taking EPS; `ch9-1c-tables.py`'s `levels`
  (G9), `memory`, `laplace`, `fft`, `boxes` and the potentials-only rows in `compare`.

## Tests
- Building this crate, and so `cargo test -p tetraleaf-validate`, needs MPI. One MPI-initialising test
  per executable: `tests/fmm_accuracy.rs`, `helmholtz_accuracy.rs` and `scaling.rs` (at `Funneled`;
  `scaling.rs`'s other tests need no MPI), `helmholtz_leaves.rs`, the ignored `helmholtz_leaves_sweep.rs`,
  and `device_fmm.rs` (feature `cuda`, by hand on dps31 or locust; its Laplace smoke on one rank, its Helmholtz
  check on any, CH7.6; on the CPU runtime until Helmholtz CHA.19).
  `tests/accuracy.rs`, `p2p_kernels.rs` and `helmholtz_diagonal_pairs.rs` need no MPI.
- CI's `run-tests` runs the default ones at one rank; `run-tests-fft` runs Clippy with `--features
  rustfft,fftw` (Helmholtz CH4.6b; `fftw` links the GPL-licensed FFTW); `run-tests-kernels` type-checks every target with `--features cuda` (`cargo check`, with
  tetraleaf-bench; Helmholtz CHA.15); no CI job runs `tests/device_fmm.rs`, the ignored sweep or `check_rustfft`, and
  `run-tests-mpi` runs no executable of this crate. `fmm_accuracy` and `scaling` pass at 1 and 2 ranks,
  by hand under an external timeout.
- `tests/helmholtz_accuracy.rs` is the largest (one `#[test]`; about 16 s at opt-level 1 at CH4.4a,
  385 s at opt-level 0 on the M6 at CH2.2b3b, 757 s at CHA.7d1, `main`'s the same; 807 s at CH9.0b2 with `check_dipoles`, 67 s at opt-level 1): a new check takes a small case (W1 at about 3,000
  points), and the pull request notes the cost.
- A test that asserts a plan or the levels names the near-rule costs (`Case::v_costs`, `wx_costs`): the
  machine class's differ between x86 and NEON.

## Before finishing
- `cargo clippy -p tetraleaf-validate --all-targets -- -D warnings` and
  `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-validate`.
- With `--features rustfft,fftw` where the φ step's option is touched (CI's `run-tests-fft` runs Clippy
  with it); with `--features cuda` and `--features metal` for a `gpu` module or example (`cargo clippy -p
  tetraleaf-validate --all-targets --features cuda -- -D warnings`, the same with `metal`), and on dps31 or
  locust `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-validate --features cuda --release --test device_fmm`.
- A change to `fmm_accuracy` or `scaling`: their tests at 2 ranks by hand. A change to
  `helmholtz_workloads`: the census spike's check from `spikes/`.

## Allowed dependencies
tetraleaf-math, tetraleaf-ref, tetraleaf-tables, tetraleaf-exec (and so `mpi`), tetraleaf-simd,
tetraleaf-octree (the leaf rule's trees), tetraleaf-kernels (optional, feature `gpu`), all through
[workspace.dependencies]; the features `gpu`, `metal`, `cuda` and `rustfft` pass through to
tetraleaf-exec and tetraleaf-kernels, so the default graph holds no rustfft. Not tetraleaf-plan: `Row::left_out`
follows `EmptyBoxes`' field order without naming the type. Anything else (a crate a later task
validates; criterion, rand, plotting) needs a note in the PR.

## Test oracle
- `tetraleaf_ref::p2p::direct_sum` (with `direct_sum_dipoles`) for every Laplace accuracy figure;
  `tetraleaf_ref::helmholtz::p2p::direct_sum` (with `direct_sum_dipoles`) in f64 for every Helmholtz one.
- Hand-made examples for the metrics.
- For determinism, the rank-invariant checksum (`helmholtz_accuracy::checksum`) across thread and rank
  counts, and the one-rank reference (`scaling`); for `helmholtz_boxes`, `helmholtz_fmm3d`'s crosscheck.
- In the per-pair and per-point examples, `tetraleaf_ref`'s operators (or Rotation, in
  `helmholtz_m2l`), checked before any timing.
