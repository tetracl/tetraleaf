# tetraleaf-exec

Purpose: the FMMs on top of `tetraleaf-plan`. For Laplace, `LaplaceOperator` (the plan's level-batched
operator from the tables of `tetraleaf-tables`, the leaf operators of `tetraleaf-ref`, P2P by the
kernels of `tetraleaf-simd`) and the user-facing `FmmBuilder` and `Fmm`, on any number of ranks, with
the device path behind the feature `gpu`. For the Helmholtz family (real and complex k, Yukawa), the
module `helmholtz`: `HelmholtzOperator`, `HelmholtzFmmBuilder` and `HelmholtzFmm` on the same plan,
drivers and point pipeline. This file holds the crate's rules and checks. The design of each feature is
in its module docs, its history in its task record and in `docs/helmholtz/progress.md` (Laplace: the
phase briefs, `docs/phase3/` to `docs/phase6/`). The full file before it was cut to its rules: Helmholtz
CHA.9a1, `git show 31163a28:tetraleaf-exec/CLAUDE.md`; Helmholtz group I, `git show
311ebdae:tetraleaf-exec/CLAUDE.md`.

## Map
- `operator`: `LaplaceOperator`, `Kernels`, the P2P choice; private `operator_plane_wave.rs` (`PlanePass`).
- Private: `driver.rs` (the shared host drivers, `HostKernel<T>`; `driver/plane.rs`, the plane-wave
  traversal of both operators, CHA.6a), `pipeline.rs` (the point pipeline of both builders, `CutPlan`),
  `kinds.rs` (the one per-(level, kind) timer `Timed`, and `operator_enum!`, CHA.7c).
- `fmm` (`FmmBuilder`, `Fmm`, `ExecOperator`; `fmm/options.rs`, `fmm/report.rs`), `cost` (with the
  crate-private `cost/helmholtz.rs`, `HelmholtzCosts`), `tables` (`M2lStrategy`), `geometry`, `threading`.
- `device` and `tune` (feature `gpu`): `DeviceOperator`, the autotuner and its cache; private `device/`
  modules (CHA.8) re-exported at their `device::` paths.
- `helmholtz`: `Wavenumber`, `rules` (every constant and rule function, CHA.5e), `degree`, `densities`,
  `operator` (private `operator_*.rs`, `batched.rs`), `machine` (crate-private `MachineClass`, CHA.13),
  `node_tables`, `node_signatures` (private), `device` (feature `gpu`), `fmm` (private `near.rs`,
  `fmm/build.rs`, `fmm/report.rs`), `pruning`.

## Rules for every path
- Read docs/CONVENTIONS.md before changing any formula; never change a convention here. Box geometry
  and table order follow §3.12; leaf data, relative frames and output scaling §3.13; Helmholtz §3.15.
- Operator formulas are reached only through tetraleaf-tables and tetraleaf-ref, and for P2P and the
  leaf kernels also through tetraleaf-simd and `tetraleaf_tables::helmholtz::leaf`. Do not re-derive
  one here.
- The host FMM's leaf operators are tetraleaf-ref's, called per leaf (a decision, review 2026-11-19, C4):
  Laplace's P2L and M2P (`leaf::*_many`, `leaf::p2l_dipoles` in `operator.rs`) and Helmholtz's charge P2L and
  M2P (`helmholtz/operator.rs`). There is no second trusted path below them, and a change to the oracle's leaf
  arithmetic moves the FMM's times. Batched leaf kernels only where a profile showed it: the Helmholtz P2M
  and L2P and the dipoles' P2M and P2L, in `tetraleaf_tables::helmholtz::leaf` (CH4.9a2b, CH4.9b2, CH9.0c3);
  Laplace's P2M (charges, dipoles) and L2P by `tetraleaf_simd::LeafKernel` on the P2P choice's ISA (CH4.9c;
  L2P the reference's bits, P2M within its contract), `P2pChoice::Reference` the per-point reference.
- Geometry comes from integer keys: tables by `morton::child_index` and V-list offset, frames between
  boxes from `geometry::relative_frame`. Never form a shift as a difference of floating-point centres
  in library code.
- Every operator accumulates (+=). 1/(4π) and the leaf radius are applied once, when the FMM produces
  output (§3.1, §3.13), never inside an operator.
- Generic over `T: SimdScalar + Equivalence` (`SimdScalar` of tetraleaf-simd, re-exported from
  `operator`; f32 and f64). No allocation in operators or level calls: scratch is owned by the
  operator and sized at construction or from the plan (the waves, RCR and diagonal buffers; the one
  exception, the diagonal signature buffer, grows once in a level call only where nothing sized it).
- The precision dispatch (f32/f64 by `TypeId`) lives in one crate-private module, `src/precision.rs`; no
  other `TypeId` chain or downcast on the scalar (review 2026-12-14, C17; f32 device work, CH7.7, may
  replace it by a sealed trait).
- No `unsafe` (`forbid` in `Cargo.toml`), no atomics, no global pool, no direct `cubecl` dependency.
- Determinism, the crate's central guarantee: every output is the same bits at every thread count,
  overlap setting, chunk width, buffer bound and split setting, from run to run, and on P ranks the
  one-rank FMM's of the same settings over the union of the points in rank order (proposal §2,
  constraint 2). Each level call sums every accumulator in a fixed order that depends on neither the
  thread nor the rank (target by target in row order, or slots ascending over geometric masks). A new
  path keeps this, and its tests check 2 threads and the one-rank FMM bit for bit.
- Every trusted path stays built and selectable, and the fast path is tested against it (the oracle
  list at the end).
- Never assert a timing in a test. Timing is clock reads around level calls only and changes no value.

## Laplace's paths (constraint 1)
- `driver.rs` (with `driver/plane.rs`), `pipeline.rs`, `operator`, `operator_plane_wave.rs`, `tables`, `cost` (but
  `cost/helmholtz.rs`) and `fmm` are Laplace's paths: a change there keeps `Fmm`'s outputs bit for bit and its benchmarks within D9's
  spread on the M6, locust and Kathleen (docs/helmholtz/roadmap.md, D9), with `/verify`'s Laplace
  protection run.
- In `driver.rs` add no runtime dispatch below the level call and keep Laplace's strides and sizes as
  they are (runtime p): never turn a compile-time constant into a runtime value. A box block's layout is
  the kernel's; only `driver::m2l_block` assumes Laplace's layout, and every other kernel returns
  `None` from `batched_m2l`.
- Keep `pipeline.rs`'s build steps operator-independent: what names Laplace's operator, strategy, cost
  model or device stays in `fmm.rs`.
- The host path runs each level target by target in the documented order. The exceptions:
  `M2lStrategy::Batched` (blocks of `M2L_BLOCK_TARGETS`; bit for bit `Dense` in its separate mode,
  `Dense` the trusted path) and `PlaneWave` (approximates M2L, CONVENTIONS §3.14; deterministic as
  above; formulas in `tetraleaf-tables`, loops in `tetraleaf-simd`'s `WaveKernel`; the split by child
  under `PlaneWaveSplit` the same bits as by parents; `PLANE_CHILD_SHARE` a quarter, the Helmholtz
  exponential M2L's own a half, each its operator's constant (CHA.6a)).
- Several charge vectors: vector v of every output is the one-vector `Fmm`'s on vector v, bit for
  bit (on the device's CPU runtime on AArch64 within 100 u_T relative L2, where LLVM may split an
  explicit `fma`: `device_common::fma_may_split`, Helmholtz CH7.5f); `tetraleaf-plan` carries m
  through sizes alone.
- Dipoles: with `SourceType::Charges` (the default) `evaluate_sources(Sources::charges(c))` is
  `evaluate(c)` bit for bit.
- The near rule: a converted pair is exact, so the output is not the rule off's; the tests bound the
  error at `NEAR_ERROR_BOUND` (1.1) times the rule off's.
- The work-weighted cut: its constants are fixed inputs, never timed in a build; only the partition
  depends on them, never a bit of the output. `tetraleaf-octree` receives weights only.
- The host-data hook: when the evaluator, the exchanges or `Fmm`'s stages change, keep the shadow
  operator's check (`tests/shadow/`) passing on every rank count.
- Overlap runs the same level calls and events as the blocking stages, bit for bit. Every
  `MultipoleRouting` gives the same bits and the same events; `Direct` is the oracle.
- The output pass: never change the scales' arithmetic, the division or the rounding;
  `Fmm::reference_output` (doc-hidden) is its oracle. Never add a sync, a download or a host call to a
  default device evaluation.
- The defaults (Phase 6 T11, decision 7 of docs/phase6/README.md): `Auto` by p and the precision alone
  on the host (`Batched` below `M2lStrategy::auto_plane_wave_min_p`, `PlaneWave` from it),
  `default_m2l_mul_add(p)`, `NearRuleChoice::CostModel`, `Isa::detect`,
  `default_max_points_per_leaf(p, backend)`, `CostModel::calibrated`. With the near rule on each
  strategy's cost model gives its own crossovers, so a test comparing two strategies, or the device with
  the host, names the near pairs (`near_as`, `device_common::same_near_pairs`) or turns the rule off,
  and a host reference names the device's resolved strategy. The guarantee is per resolved strategy: a
  one-rank reference names `Fmm::strategy()` of the multi-rank run.
- Per-kind timings: the one place that times a level call, of either FMM, is `kinds.rs`'s
  `Timed` (its `delegate!`; `ExecOperator` is `Timed<Engine<T>>`, the device's windows and syncs
  in `Engine`'s `TimedCalls`). Never time a level call inside an operator, `tetraleaf-plan` or
  `tetraleaf-kernels` (the overlapped stages' `OverlapTimes` are the one exception; a pass inside
  one call, as the Helmholtz `plane_wave_times` and `diagonal_times`, is the operator's). On
  Metal `KindTiming::Device`'s windows overlap and are not a breakdown; use `Synchronous` there.
- `examples/basic_evaluation.rs` is the user-facing example: it runs on any number of ranks, each
  passing its own points, and keeps to `fmm`'s public API (registered with `templated-examples`).

## Helmholtz's paths
- `HelmholtzFmmBuilder` is the Helmholtz builder; `FmmBuilder` stays Laplace's and does not read
  `helmholtz`. The Helmholtz FMM has no overlap or table cache, and its device path is its own
  (`helmholtz::device`, "The device path" below); its near rules, empty-box rule and table store are its
  own. Its work-weighted cut (`work_cut`) runs `pipeline::cut_plan` as Laplace's with Laplace's least
  gain and its own weights (`HelmholtzOperator::planned_level_work`, `cost::helmholtz::block_weights`):
  fixed constants (`cost_model`, else the class's, agreed), never timed in a build; only the partition
  depends on them, never a bit of the output.
- The cost model per level and kind (`HelmholtzCosts`) and the tables' build costs (`TableBuildCosts`)
  are fixed constants per machine class, never timed in a build. A change of a default the cost model
  reads (the M2L rule, the degree rule, the tables per node) re-opens its constants
  (`tools/helmholtz/cha-7d3-runs.sh`, `cha-7d3-fit.py`).
- The builder's defaults differ from the operator's own: the builder takes `HelmholtzM2l::Auto` with
  D8's waves, `HelmholtzDiagonal::Auto` with its classes at the complex-k term's ε_l
  (`DiagonalTolerance::Level`), `DegreeRule::CALIBRATED` with Yukawa's term and complex k's
  (`CH5_4B_COMPLEX`; the waves at its ε_l), pruning on Yukawa and complex k, the empty-box rule,
  `VNear::CostModel`, `WxNear::CostModel`, `VRaisedPrice::PerBox`, `DEFAULT_C_LEAF` (4),
  `default_max_points_per_leaf(tolerance, isa)`, `FormChoice::Machine` (`default_form_choice`),
  `GlobalAssignment::Assigned`, `NodeTables::Auto` (per node where a node holds more than one rank,
  resolved in step 1), `MultipoleBuffers::Shared`, `TopBytes` 1 GiB per node, and `DipolePricing::Charges`
  (`Measured` opt-in); the operator's own defaults before a setter are `Rotation`, the form `Off` and
  `DiagonalTolerance::Fmm`, on purpose (CHA.5a; the enum's `Default` is the builder's `Level`).
- `tests/helmholtz_common/`'s `default_builder` names the settings before most default changes, so that
  every check keeps its reference; other checks name the old setting where they need it. `check_defaults`
  (and the feature's own check) tests the default; `check_shipped` runs `check`'s guarantees under
  `HelmholtzFmmBuilder::new`. A new default names its old value in `default_builder` or in the checks it
  would change.
- Defaults that read the machine class (`Isa`; constraint 9) live in one table per class in
  `helmholtz/machine.rs`, read through `MachineClass::of` (CHA.13), never in a `match isa` of their own;
  `tests/helmholtz/machine.rs` pins the partitions. The rule functions take `impl Into<Machine>` (ISA and backend;
  the builder passes `Agreed::machine`); CUDA is a class of its own, NEON's table until measured (CH7.9).
  The backend's class only where a kind runs on the device (`machine_backend`): a full host fallback takes
  the host's and its bits; a device-against-host test names the device's class on its host reference
  (`HelmholtzTuning::machine_class_backend`; CHA.6e).
  The builder agrees each over the ranks. A test whose
  plan or levels must not depend on the machine names what reads it (`v_costs`, `wx_costs`,
  `diagonal_costs`, `yukawa_m2l_costs`, `m2l_max_degree`, `m2l_min_columns` or `batched_term(false)`,
  `m2l_plane_wave_min_degree`).
- No default decision reads the partition (proposal §2, constraints 2 and 9): so the waves priced per
  source a rank computes (`HelmholtzTuning::rank_wave_sources`, CH4.3f) stay opt-in.
- Per-node budgets (dense, waves, RCR, signatures) are divided by the ranks per node, so the levels may
  depend on it; under `NodeTables::PerNode` not the dense budget (one copy per node), the diagonal form's
  conversions in its scratch check or its source signatures (the others bound each rank's own buffers).
- Tables per node (`node_tables.rs`; `docs/design/node-tables.md`): under `NodeTables::PerNode` the
  tables are read from `tetraleaf-node` windows, the per-rank build's bits; every window is made on every
  rank of the node in one order (the levels agreed), held through an owned read guard for the tables'
  life, and freed when the FMM drops (a collective over the node). Never clone a table into a rayon
  worker (its drop could free a window off the MPI thread); keep the shared parts out of the table store.
- Source signatures per node (`node_signatures.rs`): under `PerNode` (not `signatures_per_rank`,
  `pair_calls` or a device) each diagonal level call is a collective over the node (`NodeBuffer::write`,
  two barriers): reached on every rank alike (every level's M2L called everywhere; pruning and overrides
  agreed), its S → F never panicking; its settings agreed in step 1 (`HelmholtzFmmError::NodeTables`).
- Settings that only move data, rows or threads (the top's byte cap, `MultipoleBuffers`, the assigned
  `Global` locals, the pool caps) change no bit of the output; their checks assert it.
- The assigned `Global` locals go on the plan the evaluator runs only, after every choice the build makes
  from a plan (so those stay `Shared`'s); their weights agreed in step 2.
- Code that walks a level's locals by position takes the slice's `first()` (`Plan::local_window`).
- Never build the rayon pool after the plan where its thread count stays the points cap's: a late pool
  starts its threads on the build's NUMA node (1.2–1.3× slower on Kathleen, CH4.7b2d1).
- ε_l is derived once (`DegreeRule::level_tolerance(s)`) and handed to the operator by
  `with_level_tolerances`, its one setter; never derived again in the operator.
- Every Helmholtz level call keeps the crate's determinism: Rotation by boxes or by pairs, Batched,
  Dense, Classes, the waves at every buffer bound and split, the diagonal form at every chunk width. The
  table builds on the pool are the serial build's bits; the table store's output is the storeless one's;
  tables, buffers and translations built only where read give the bits of their `*_everywhere` settings.
- Keep every reader of RCR's M2L tables behind the M2L dispatch (the pair body's in `Kernel::m2l`, the
  level call's in `FmmOperator::m2l`, the diagonal level call's RCR pairs): a read on a level without
  them panics.
- The kind of k (real, complex, Yukawa) is read per level call or leaf body, never in an inner loop
  (D4).
- Dipoles: P2M, P2L and P2P add the charges' terms first and then the dipoles', and the charges' part of
  a chunk is a one-vector charge chunk's; with `SourceType::Charges` (the default)
  `evaluate_sources(HelmholtzSources::charges(c))` is `evaluate(&[c])` bit for bit, and a charge path's
  output keeps its bits.
- The approximate M2Ls (the exponential M2L, the diagonal form) are f64 only (f32 for the form at
  ε ≥ 10⁻⁴, D3), and their FMM errors stay within `PLANE_WAVE_RATIO` and `DIAGONAL_RATIO` (1.1) of
  Rotation's. A converted near pair (V, W, X) is exact: within `NEAR_ERROR_BOUND` of the rules off.
- `HelmholtzFmmBuilder` holds the user's settings alone (the problem, the resources, the M2L); every
  other setting is a setter of the hidden `HelmholtzTuning` (`builder.tune(|t| …)`, CHA.5c), read in the
  build as `self.tuning.<field>`; `doc(hidden)` is the convention, not a feature (CHA.5g).
- `HelmholtzFmm` keeps the evaluations, the problem, its test hooks and Laplace's `Fmm`'s getters
  (CHA.5h); a getter of how the build chose, counted or measured goes on the hidden `HelmholtzReport`
  (`fmm.report()`, CHA.5g). A public type whose one source is the report is doc-hidden with it, and the
  docs of public items name no report getter.
- `helmholtz`'s flat re-exports are types; its constants and rule functions are re-exported from
  `helmholtz::rules` alone (CHA.5e), with the leaf rule (`D11_C_LEAF`, `min_leaf_level`) defined there: a new
  public constant or rule function goes into `rules.rs`'s list. `HelmholtzOperator<T, S>`'s state is a type
  (CHA.5e): `unbuilt` gives `Unbuilt`, whose setters record only; `build_tables` consumes it; only `Built`
  is an `FmmOperator`. A setter that rebuilds tables reads `S::BUILT`. Each tetraleaf-tables Helmholtz
  family is built by its one `build(…, parts, store)`: pass the operator's store through, never match on it.
- A setting enum the harness names on a command line has `Display` and `FromStr` (CHA.5d; the new ones in
  `helmholtz/names.rs`, error `UnknownSetting`), the one parsing the other's form; `tests/helmholtz/names.rs`
  holds the round trip. A type of `tetraleaf-plan` or of Laplace's paths gets no impl here (the harness parses it).
- Measurement and test settings are never rules, are off or empty by default and change no other
  output: `M2lOverride`, `PlaneWavePrecision::PerLevel`, `VAfterPlan`, `reference_leaves`, `pair_calls`,
  `machine_class_backend`, `m2l_tables_everywhere`, `translations_everywhere`, `far_steps_everywhere`,
  `phi_fingerprint_salt`.
  `TransferBuild::Direct` is the interpolated build's oracle, `PlaneWaveRaise::Level` that of `Leaves` and
  `M2l`, `VAfterPlan::RaisedLevels` under `VRaisedPrice::PerPair` that of `PerBox`; `DampingFactor::RADII`
  is `check_diagonal_range`'s setting, `ComplexDegrees::{Larger, Tightened}` and `YukawaVPrice::Chosen`
  measurement settings (CHA.5b). A removed setting's guard keeps its check where the
  guard lives (CHA.5b: the reach on `tetraleaf-tables`' `Quadrature::with_reach`).
- The degree rule: a change of its constants is a recalibration (rerun `tetraleaf-validate`'s
  `helmholtz_calibrate` and the report's verification, update `tests/helmholtz/degree.rs`'s `MEASURED`
  tables). Tests of single pairs or chains take `s7_degree`, tests of the whole FMM the default. The
  superseded `DegreeRule` constants stay for the runs before and after. The free `degree` has no domain: the plateau on Yukawa, Re(k) a at ε on complex k.
- The f64 range of the RCR tables is checked before any table is built (`check_range`, agreed over the
  ranks in `build`); `select_tables` panics on it.
- Leaf kernels: the batched P2M and L2P (and the dipoles' P2M and P2L) run under every ISA;
  `P2pChoice::Reference` and `reference_leaves` keep the per-point reference, the trusted path
  (`Isa::Scalar` is `Reference`'s output bit for bit only with `reference_leaves`).
- The φ step: `HelmholtzPhiStep::Product` is the default and the reference, always built; rustfft only
  with the optional feature `rustfft`, FFTW only with `fftw` (`rlst/fftw_system`, GPL-licensed: its warning
  stays wherever the feature is named; CH4.6b); a level
  whose fingerprints differ over the ranks runs the product on every rank. An FFTW plan runs only on the
  aligned window of the thread's scratch, one box at a time (never on a signature buffer of another
  alignment class). The time rule's costs are the product's.
- Pruning is Yukawa's and complex k's (κ = Im k), never real k's; the diagonal form takes no pruned
  level; the plan and the exchanges are unchanged (they move the zeros).
- The level calls' times are `HelmholtzFmm::kind_timings` (Laplace's `KindTimings`, through
  `Timed`, always on, per evaluation; a call that does no work, by `HelmholtzOperator::skips`,
  untimed); the operator keeps only its passes' (`plane_wave_times`, `diagonal_times`). All are
  clock reads only.

## Features
One line each: the record, the module docs, the main checks (in the Helmholtz FMM's MPI executables
unless named, or `helmholtz_common/`). Laplace: records `docs/phaseN/`, reports `tetraleaf-validate/results/`.
- Threads (Phase 3 T10): `operator`, "Threads"; `threading`.
- Several ranks, owned top and forwarding tree (Phase 5 T6, 5S T6, T8s): `fmm`, "Several ranks"; `tests/mpi_exec/`.
- Host-data hook (Phase 5 T7): `tetraleaf_plan::operator::HostData`; `tests/shadow/`.
- Overlap (Phase 5 T9): `fmm`, "Overlap"; `examples/overlap_timing.rs` (by hand).
- The node (Phase 5N T4; node-m2l.md §5, §11): `tables`; `tests/operator/strategy.rs`.
- Rank-count invariance (Phase 5S T2): `tests/invariance.rs`. Work-weighted cut (5S T7): `cost`, `fmm`.
- Batched M2L, several vectors (Phase 6 T2, T5): `operator`; `check_batched`, `check_vectors`.
- Dipoles (Phase 6 T8, T8d): "Dipoles"; `tests/operator/dipoles.rs`, the ignored `tests/dipoles.rs`.
- Near rule, plane-wave M2L (Phase 6 T12, T13): `fmm`, `operator`; `check_near_rule`, `check_plane_wave`.
- Shared drivers (CH2.0), point pipeline (CH3.1b): `operator`, "The shared drivers".

Helmholtz (records `docs/helmholtz/tasks/<ID>.md`; module docs `helmholtz::operator` unless named):
- Wavenumber, leaf rule (CH3.0b, CH4.0d3, CH4.3e): `helmholtz::rules`; `tests/helmholtz/leaf_rule.rs`.
- Densities (CH3.0c): `helmholtz::densities`. Levels and units (CH3.1a): `tests/helmholtz/operator.rs`.
- The FMM, build steps, timings (CH3.1b, CH4.0h): `helmholtz::fmm`; `check_build_timings`.
- Cost model per level and kind (CHA.7d1–d3), cut (CHA.7e2): `check_level_counts`, `check_work_cut`.
- Routing (CHA.7b), top cap (CH8.1b), buffers (CH8.8): `check_routing`, `check_top_cap`, `check_multipole_buffers`.
- Assigned `Global` locals (CH8.6b, CH8.7), local windows (CH8.1d): `check_global_locals`, `check_level_memory`.
- Dense, Classes, Batched, Auto (CH3.2a–d, CH4.0): "M2L"; `check_tables`, `check_auto`.
- Batched's row slices (CH4.0f): "M2L"; `check_batched_term`, `tests/helmholtz/batched_rows.rs`.
- Exponential M2L (CH6.1d–h, CH6.2a–i): "M2L"; `tests/helmholtz/plane_wave.rs`, `check_plane_wave`.
- Waves only where V pairs (CH8.5, CH4.7b1a, CH4.7b2c): `check_wave_tables`, `check_v_free_after_plan`.
- Pool caps (CH4.7a, CH4.7b2d1): `check_thread_cap`, `check_work_cap`, `check_early_pool`.
- No far field (CH4.7b2d2): `check_one_leaf`. Waves per rank's sources (CH4.3f, opt-in): `the_model_by_hand`.
- Build costs, form choice (CH4.7b1b, CH4.7b2a–b): `TableBuildCosts`; `check_form_choice`.
- First far level (CH8.3): `check_translations`. ε_l once (CHA.7f): `the_level_tolerance_is_the_degrees`.
- Degree rule (CH3.3, CH4.3c3, CH4.8b, CH2.3d, CH5.1b, CH5.4b2): `helmholtz::degree`; `tests/helmholtz/degree.rs`.
- P2P kernel (CH3.4c): "P2P kernel"; `check_kernels`. Leaf kernels (CH4.9a2b, b2, CH2.1c, e): `check_leaf_kernel`.
- Empty boxes, near rules (CH4.0d1–d3): `helmholtz::fmm`; `check_empty_boxes`, `check_near_v`, `check_near_wx`.
- RCR by pairs (CH4.0i): "Execution"; `check_rcr_split`. Overrides (CH4.4b, CH2.3f1): `check_m2l_override`.
- Diagonal form (CH4.2b–c, CH4.3b, CH5.1c2, CH5.4b1–b2): "M2L"; `tests/helmholtz/diagonal.rs`, `check_diagonal`.
- V rule after the plan (CH4.3b2b, b2d): `check_v_after_plan`. φ step (CH4.6a1–a2; FFTW CH4.6b):
  `check_phi_step` per back end (CI's `run-tests-fft`).
- Yukawa (CH2.1b–d3c2): "Yukawa"; `check_yukawa`. Pruning (CH2.3a, c, CH5.1a): "Pruning"; `check_pruning`.
- Table store (CH2.2a–c, CH8.4): "The table store"; `check_table_store`. Per node (CH8.0b–c3): `helmholtz_node`.
- Dipoles (CH9.0b1, c2a, c2b, c3): "Dipoles"; `helmholtz_common/dipoles.rs`, `check_dipole_prices`.
- Device path (CH7.2a–c, CH7.3d, CH7.1b–c, CH7.4b, CH7.5d2, CH7.8, CH7.9): `helmholtz::device`; `tests/helmholtz_device.rs`.
- f64 range, strong damping (CH2.3b, CH5.5): `tests/helmholtz/range.rs`, `check_diagonal_range`.

## Threads and BLAS
- rayon over the targets of a level call, in a pool owned by the FMM, opt-in (`threads`, default 1);
  per-thread scratch made at construction. Worker threads never call MPI, which must provide at least
  `Threading::Funneled` when threads > 1.
- No BLAS or LAPACK call inside a rayon worker; any other runs single-threaded. Ranks × rayon threads ×
  BLAS threads stay within the physical cores. The launcher sets the BLAS threads
  (`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `BLIS_NUM_THREADS`,
  `VECLIB_MAXIMUM_THREADS`); this crate reads and reports them and never sets an environment variable.

## Tests and MPI
The root rules apply ("MPI").
- One MPI-initialising test per executable. At `Threading::Funneled`: `tests/mpi_exec/`, `accuracy.rs`,
  `adaptive.rs`, `device_metal.rs`, `device_cuda.rs`, `multi_rank.rs`, `device_ranks.rs`,
  `invariance.rs`, the Helmholtz FMM's four, `helmholtz_node.rs`, `helmholtz_device.rs`, `dipoles.rs`; at
  `Single`: `mpi_threading.rs`; at the default level: `device_fmm.rs`, `device_tune.rs`. Shared helpers
  (`tests/*_common/`, `shadow/`; `helmholtz_common/` declared with a scoped `allow(dead_code)`, each
  executable using a part). `tests/operator/`, `tests/geometry/`, `tests/helmholtz/` do not initialise MPI.
- Laplace scenarios go into `tests/mpi_exec/main.rs`'s `cases` (the scenario in the module of its
  family), not new `#[test]`s; their counts for the closing lines are fields of its one `Tally`
  (passed as `&Tally`), not statics. They evaluate through `evaluate_threaded` (2, 4 and 8
  threads bit for bit) or, for small ones only, `evaluate_every_kernel`
  (every ISA against `Reference`).
- Large ignored tests get their own executable. A new Helmholtz check that runs more than a few seconds
  goes into the test executable of its family, or a new executable of the family, not the largest one.
  The Helmholtz FMM's families (CHA.8a): the core (`helmholtz_fmm.rs`: the direct sum, kernels, leaf
  operators, empty boxes, leaf sizes, defaults, vectors, errors), the M2L families (`helmholtz_m2l.rs`),
  the near rules (`helmholtz_near.rs`), Yukawa (`helmholtz_yukawa.rs`); a check two of them run goes
  into `helmholtz_common/`. A new MPI executable is registered in `.github/scripts/run-mpi-tests.sh`'s
  list, CI's MPI jobs (and `run-tests-fft`'s `MPI_TESTS_ONLY`, now `helmholtz_m2l` alone, when it
  holds a check under the features `rustfft` or `fftw`) and the root `CLAUDE.md`.
- Every scenario runs on every rank count, each rank passing its share (`share`, `distribute`). A test
  that needs a rank count says so on every rank and returns before any collective. Every error that
  depends on one rank's input is agreed by all ranks before the next collective. Write a multi-rank check
  to fail on every rank or on none. Doctests that initialise MPI are `no_run`.
- On several ranks every one-thread evaluation is checked bit for bit against the one-rank FMM of the
  same settings over the union of the points (`check_one_rank`). Two input distributions agree within
  100 u_T relative L2, not bit for bit.
- `tests/invariance.rs` (P ranks against P/k bit for bit) stays passing in every structural task: it is
  the oracle where no one-rank run fits; its at-scale form is `tetraleaf_validate::scaling::invariance`.
- CI runs `mpi_exec`, `mpi_threading`, `invariance`, the four Helmholtz FMM executables,
  `helmholtz_node` and `helmholtz_device` at 2 and 4 ranks (`run-tests-mpi`). 8 ranks and the ignored
  tests run by hand, under an external timeout (`multi_rank` at 1, 2, 4 and 8 ranks in release; its
  module docs give the command).
- Tests name their error measure (docs/phase1/README.md, "Error measures"; docs/phase3/README.md).
  Operators are compared with tetraleaf-ref in a dyadic domain for tight tolerances.
- Test time: the tests are sized for CI's opt-level 1 (`CARGO_PROFILE_DEV_OPT_LEVEL=1`). A case too
  slow at opt-level 0 goes under `cfg(tetraleaf_unoptimized)` (below), or into an `#[ignore]` test or a
  tetraleaf-validate example. The five Helmholtz FMM executables (`helmholtz_fmm`, `helmholtz_m2l`,
  `helmholtz_near`, `helmholtz_yukawa`, `helmholtz_node`) are the recorded exception: CI's test step
  skips their one-rank runs, and the task record of any change to them gives their opt-level-1 times.
- `cfg(tetraleaf_unoptimized)` (set by `build.rs` at opt-level 0, Helmholtz CHA.16) lets a test leave
  its slowest cases to the opt-level-1 runs (CI, Kathleen, `/verify`'s tests), each named in its output
  (`helmholtz_node.rs`' `runs_here`; `mpi_exec`'s `DEBUG_PLANE_BUDGET`, `DEBUG_VECTORS_BUDGET`, 0.5 s,
  agreed); never in library code, and never `cfg!(debug_assertions)` for this, which CI's opt-level 1
  also sets. Every case selection of the tests reads it (CHA.21); `debug_assertions` stays only where a
  test needs a `debug_assert!` itself (`tests/operator/panics.rs`).

## The device path
Features `gpu` (`tetraleaf-kernels`) and `cpu`, `metal`, `cuda`, each enabling `gpu` and its backend;
none on by default. `Backend::Host` stays the default, and without the features the host path builds
and runs unchanged. Requirements 3–9 of docs/phase4/README.md; design docs/design/device-path.md; the
`device` and `tune` module docs.
- Residency (Laplace's device path): plan views, geometry and tables uploaded once per `Fmm`, points once
  per build, charges and output once per evaluation, one sync per evaluation (at the download); every other
  launch is queued; the Helmholtz device path the same (its expansions resident, CH7.8), a host-fallback level call
  its one exception (below). A new launch belongs in `tests/device_common`'s transfer formula (Helmholtz:
  `tests/helmholtz_device.rs`' `check_transfers`). On several ranks each
  exchange event moves exactly what the exchange sends and receives (the `device` module docs,
  "Several ranks"; 1 + [anything sent] + r_s syncs per evaluation, at most 2 + r_s).
- Accumulation, no atomics, determinism: tetraleaf-kernels/CLAUDE.md; every launch and transfer from the
  calling thread; nothing chosen per call.
- Precision: f64 refused where the device has no f64 (`PrecisionUnsupported`), agreed in step 1, never
  a panic or a cast.
- Host fallback: every kind can run on the host through the wrapped `LaplaceOperator` (`host_fallback`);
  with every kind there, bit for bit the host path. With a kind on the device, within the FMM bounds of
  docs/phase4/README.md, not bit for bit.
- Device errors (decision 12): agreed in one all-reduce after the download (`Device` on the rank,
  `OtherRank` elsewhere); `Fmm::inject_device_error` (doc-hidden) is the hook. Ranks sharing one GPU
  are correctness only, never timed as scaling.
- Tuning: settings the builder names are never tuned; every choice fixed at build and reported in
  `DeviceReport::tuning`; never tune inside `evaluate`, never call CubeCL's autotune; on several ranks
  rank 0 tunes and broadcasts. A change to any candidate set bumps `tune::CANDIDATE_SET_VERSION`; the
  cache file is rejected and re-tuned when stale or corrupt.
- Threads: with `Backend::Cpu` no rayon pool (`threads(n)` caps the CPU runtime's units per cube);
  with Metal and CUDA the pool serves host-fallback kinds, the charge load and the host output pass.
- Every device test prints the backends it ran, and on several ranks the ranks. Metal tests are ignored
  and run by hand outside the sandbox (`tests/device_metal.rs`); CUDA tests are ignored, type-checked in
  CI and run by hand on locust (or on dps31 for correctness only, never timings).

### The Helmholtz device path (`helmholtz::device`; CH7.2a–c, CH7.3d, CH7.1b, CH7.1c, CH7.4b, CH7.5d2)
- f64 only, on the CPU runtime and CUDA: f32 with a device backend and Metal are refused in step 1
  (`HelmholtzFmmError::DevicePrecision`), `pair_calls` with a device (`DevicePairCalls`), and a device on
  some ranks only in step 2 (`BackendDiffers`); the f32 contracts are CH7.7's.
- A kind runs on the device only where its kernel exists; every other kind is the wrapped
  `HelmholtzOperator`'s on the same data, so with every kind on the host (`host_fallback`) the output is
  the host FMM's bit for bit (`tests/helmholtz_device.rs` at 1, 2 and 4 ranks).
- On the device by default: P2P, the leaf operators, the translations and the M2L of Rotation's,
  the diagonal, the matrix (not Classes) and the waves levels; a level beyond a kernel's degree or one
  the host skips stays on the host operator. Checks: against the host FMM of the same settings, errors
  against the direct sum within 0.1 % of the host's, P ranks bit for bit the one-rank device FMM.
- The multipoles and locals are resident on the device (CH7.8): a buffer per level in the evaluator's
  stores' layout, zeroed at `Reset`; a device level call moves nothing. A level call with work on the host
  operator runs on the expansions' mirror, its
  regions down before and its output up after, counted in `HelmholtzDeviceCounters::host_calls` (a
  host-fallback L2P, M2P or P2P also moves its leaves' region of the target output). Every `HostData`
  event of the exchanges is mirrored (the private module `exchange`), the assigned `Global` locals' too; a
  new exchange or event is mirrored there, `check_transfers` holding each to `HelmholtzReport::exchange_values`. `HelmholtzTuning::device_kind_sync` (a measurement) syncs after each device level call,
  so `kind_timings` are a breakdown on CUDA.
- Never return early from a host-placed level call before it reaches the host operator. An M2L level
  the device does not take reaches the host operator on every rank. With a device backend the diagonal
  form's source signatures are per rank, so no diagonal level call is a collective over the node.
- Device errors agreed after the output's download (`inject_device_error` the hook), as Laplace's.

## Before finishing
- `cargo clippy -p tetraleaf-exec --all-targets -- -D warnings` and
  `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec`. Tasks that add ignored tests also
  `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --release -- --ignored`.
- A change to `Fmm`, the moves or the evaluator: `tests/mpi_exec/` at 2, 4 and 8 ranks and the
  ignored `tests/multi_rank.rs` at 2, 4 and 8 in release, by hand under an external timeout.
- A change to the Helmholtz FMM: its four MPI executables at 2 and 4 ranks (`run-mpi-tests.sh`), and
  with `--features rustfft,fftw` where the φ step is touched (CI's `run-tests-fft`), and Clippy with
  `fftw` alone.
- A change to the device path also:
  - `cargo clippy -p tetraleaf-exec --all-targets --features cpu,metal -- -D warnings`;
  - `cargo check -p tetraleaf-exec --features cuda`;
  - `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cpu --release` (every
    `tests/mpi_exec/` scenario on the CPU runtime), and by hand at 2 and 4 ranks under an external
    timeout, with the ignored `tests/device_ranks.rs` at 2 and 4 ranks (its module docs give the
    commands; Metal at 2 ranks outside the sandbox, CUDA at 2 and 4 on locust);
  - `cargo doc -p tetraleaf-exec --no-deps --features cpu`;
  - the ignored gates on the CPU runtime: `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec
    --features cpu --release -- --ignored` (`accuracy.rs`, `adaptive.rs` and `device_fmm.rs` with every
    kind on the device, `device_tune.rs`'s scenarios, the whole output on the C3.2 tree);
  - by hand on the development Mac, outside the sandbox (build the tests sandboxed first):
    `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features metal --release -- --ignored`;
  - on locust (after `tools/gh200/sync.sh`, each as `tools/gh200/remote.sh '<command>'`), or on dps31
    for correctness only (never timings; `tools/dps31/sync.sh`, `tools/dps31/remote.sh`):
    `cargo clippy -p tetraleaf-exec --all-targets --features cpu,cuda -- -D warnings`,
    `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release`, and the same with
    `-- --ignored`.

## CUDA
Measured on locust's H100 in Phase 4S (docs/design/device-path.md §18; `tetraleaf-bench/results/phase4s-*.md`;
`tetraleaf-validate/results/phase5s-t1s.md` for CubeCL 0.11.0).
- CUDA tests are `#[ignore = "CUDA: run by hand on locust"]`: `tests/device_cuda.rs` (its own MPI test,
  at `Funneled`), the CUDA blocks of `device_fmm.rs`, `accuracy.rs` and `adaptive.rs` (behind
  `Backend::Cuda.is_compiled()`), and `tests/operator/device_*.rs` (`…_on_cuda`). Both precisions run,
  each with its own bounds.
- The library GEMM never runs on CUDA (the input-precision guard rejects it): the calls report a
  `library_rejection`, the tests assert it, and the tuner never registers a library candidate.
- The static M2L rule on CUDA (CH7.5e; `tune::CUDA_PLANE_WAVE_F64`, `CUDA_PLANE_WAVE_F32`) is never tuned
  or read from a cache; `tests/device_cuda.rs` asserts it at f64 p = 12, `Auto` within 1.1× `Dense`'s.
- On CUDA the stage and call windows do not overlap (one stream): they are a breakdown there.
- A tuning candidate wider than the operator's scratch: the strategy decision times it on its own
  scratch, a GEMM decision skips it, and a budget the builder names holds for every level call.

## Allowed dependencies
tetraleaf-math, tetraleaf-ref, tetraleaf-tables, tetraleaf-plan, tetraleaf-simd, tetraleaf-octree,
tetraleaf-node (the tables per node, CH8.0b: the user at its plan, 2026-12-09), mpi, rlst, thiserror,
rayon (no other crate gets it), tetraleaf-kernels (optional, feature `gpu`), and rustfft
(optional, feature `rustfft`, pinned `=6.4.1`), all through [workspace.dependencies]; rlst's
`fftw_system` only through the optional feature `fftw` (GPL-licensed FFTW, CH4.6b; never in a default
set or enabled by a workspace crate's default); dev-dependencies:
proptest, tetraleaf-test-support (the tests' generator, point sets and relative L2 difference, Helmholtz
CHA.4). Not allowed:
- CubeCL directly (only through tetraleaf-kernels);
- tetraleaf-validate, not even as a dev-dependency (it depends on this crate).

Anything else needs a note in the PR.

## Test oracle
- `tetraleaf_ref::{direct, rotation, leaf, p2p}` at the absolute frames of §3.12, for every Laplace
  operator; `tetraleaf_ref::helmholtz` for the Helmholtz chains and leaf operators; for P2P with every
  `P2pChoice` the machine offers.
- On several ranks, the one-rank FMM of the same settings over the union of every rank's points in rank
  order, bit for bit (Phase 5 T6, decision 7).
- The `P2pChoice::Reference` run of the same settings, for every ISA's output; for Helmholtz's leaf
  kernels, `reference_leaves`.
- `tetraleaf_ref::p2p::direct_sum` (and its Helmholtz form) in f64 over the original coordinates, for
  every complete FMM.
- Within a family: `Dense` for `Batched`; Rotation for the other Helmholtz M2Ls (bit for bit, to
  rounding or within the 1.1 ratios); the pair bodies (`pair_calls`) for the level calls (bit for bit,
  but to rounding under the exponential M2L and the diagonal form);
  `TransferBuild::Direct`, `HelmholtzPhiStep::Product`, `m2l_tables_everywhere`, `translations_everywhere`,
  `far_steps_everywhere` and the storeless operator for their fast forms; `PlaneWaveRaise::Level` for
  `Leaves` and `M2l`; `VAfterPlan::RaisedLevels` under `VRaisedPrice::PerPair` for `PerBox`;
  `Fmm::reference_output` for the output pass.
- `tetraleaf-octree` and `tetraleaf-plan` for the octant and offset order of the tables.
- The single-translation prediction of Phase 1 (design §7) for the C3.2 gate.
