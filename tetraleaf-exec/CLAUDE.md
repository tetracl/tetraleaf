# tetraleaf-exec

Purpose: the FMMs on top of `tetraleaf-plan`. For Laplace, `LaplaceOperator` (the plan's level-batched
operator from the tables of `tetraleaf-tables`, the leaf operators of `tetraleaf-ref`, P2P by the
kernels of `tetraleaf-simd`) and the user-facing `FmmBuilder` and `Fmm`, on any number of ranks, with
the device path behind the feature `gpu`. For the Helmholtz family (real and complex k, Yukawa), the
module `helmholtz`: `HelmholtzOperator`, `HelmholtzFmmBuilder` and `HelmholtzFmm` on the same plan,
drivers and point pipeline. This file holds the crate's rules and checks. The design of each feature is
in its module docs, its history in its task record and in `docs/helmholtz/progress.md` (Laplace: the
phase briefs, `docs/phase3/` to `docs/phase6/`). The full file before it was cut to its rules (Helmholtz
CHA.9a1): `git show 31163a28:tetraleaf-exec/CLAUDE.md`.

## Map
- `operator`: `LaplaceOperator`, `Kernels` (Laplace's `HostKernel`), the P2P choice. Private
  `operator_plane_wave.rs`: Laplace's plane-wave M2L arithmetic (`PlanePass`).
- `driver.rs` (private): the shared host drivers, generic over `driver::HostKernel<T>`; `driver/plane.rs` the
  plane-wave M2L's one traversal of both operators (slots, parent runs, the parent call's order, the split by
  child), generic over `driver::plane::PlaneKernel<T>` (Helmholtz CHA.6a).
- `pipeline.rs` (private): the point pipeline of both builders (domain, octree, the counts before the
  points move, the plan and the work-weighted cut behind the `CutPlan` trait (Helmholtz CHA.7e1), routes,
  coordinates, the charge load, the output pass's moves, `agree` for both errors).
- `kinds.rs` (private): the one per-(level, kind) timer of both FMMs' level calls (`Timed`, the
  `TimedCalls` hooks, `KindRecorder`, `EventClock`) and `operator_enum!` (Laplace's `Engine`, the
  Helmholtz `Calls`; Helmholtz CHA.7c).
- `fmm`: `FmmBuilder`, `Fmm`, `ExecOperator` (`Timed<Engine<T>>`), the settings, errors and
  reports (with the private `fmm/options.rs`, the builder's setting enums, and `fmm/report.rs`, the report
  types, each re-exported at its `fmm::` path; CHA.8). `cost`: the cost model, the work counts by block and by level (`level_counts`, Helmholtz
  CHA.7d1) and the work-weighted cut; its crate-private `cost/helmholtz.rs` the Helmholtz near rules' costs and
  crossovers (CHA.7d1) and the Helmholtz cost model per level and kind (`HelmholtzCosts`, `LevelCosts`, CHA.7d2, CHA.7d3),
  all re-exported from `helmholtz::fmm`. `tables`: `M2lStrategy` and
  Laplace's table families. `geometry`: box geometry from Morton keys. `threading`: the
  threading rules and `ThreadingReport`.
- `device` and `tune` (feature `gpu`): `DeviceOperator`, its reports and transfer accounting; the
  autotuner and its cache. `device.rs` keeps the operator, the transfer accounting, `Link`, the driver and the tests;
  its private `device/` modules (CHA.8), each public item re-exported at its `device::` path: `settings`, `report`,
  `output`, `views`, `state`, `translations`, `plane_wave`, `build` (`DeviceOperator::new`: `host_phase`, then
  `device_phase`), `tuning`, `evaluation`, `calls`.
- `helmholtz`: `Wavenumber` (`mod.rs`), `rules` (the leaf rule, and every constant and rule function re-exported,
  CHA.5e), `degree`, `densities`, `operator` (with the
  private `operator_plane_wave.rs`, `operator_rcr.rs`, `operator_diagonal.rs`, `operator_phi.rs`,
  `operator_yukawa.rs`, `batched.rs`), `machine` (crate-private: `MachineClass` and every constant the machine
  class chooses, one table per class, CHA.13), `node_tables` (private: the tables per node, CH8.0b),
  `node_signatures` (private: the diagonal form's source signatures per node, CH8.0c2a), `device` (feature `gpu`: the
  Helmholtz device operator, CH7.2a; P2P on the device, CH7.2c; the leaf operators, CH7.3d; the translations, CH7.1b; the diagonal form, CH7.4b; the matrix levels, CH7.1c; the waves, CH7.5d2), `fmm` (with the private `near.rs`,
  the V rule's counting, CHA.7a1; and `fmm/build.rs`, the steps
  of `HelmholtzFmmBuilder::build`, CHA.7a2; `fmm/report.rs`, the hidden `HelmholtzReport`, CHA.5g), `pruning`.

## Rules for every path
- Read docs/CONVENTIONS.md before changing any formula; never change a convention here. Box geometry
  and table order follow §3.12; leaf data, relative frames and output scaling §3.13; Helmholtz §3.15.
- Operator formulas are reached only through tetraleaf-tables and tetraleaf-ref, and for P2P and the
  leaf kernels also through tetraleaf-simd and `tetraleaf_tables::helmholtz::leaf`. Do not re-derive
  one here.
- Geometry comes from integer keys: tables by `morton::child_index` and V-list offset, frames between
  boxes from `geometry::relative_frame`. Never form a shift as a difference of floating-point centres
  in library code.
- Every operator accumulates (+=). 1/(4π) and the leaf radius are applied once, when the FMM produces
  output (§3.1, §3.13), never inside an operator.
- Generic over `T: SimdScalar + Equivalence` (`SimdScalar` of tetraleaf-simd, re-exported from
  `operator`; f32 and f64). No allocation in operators or level calls: scratch is owned by the
  operator and sized at construction or from the plan (the waves, RCR and diagonal buffers; the one
  exception, the diagonal signature buffer, grows once in a level call only where nothing sized it).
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
  (`helmholtz::device`, below); its near rules,
  empty-box rule and table store are its own. Its work-weighted cut (`work_cut`, CHA.7e2) runs
  `pipeline::cut_plan` as Laplace's with Laplace's least gain and its own weights (the cost model per
  level and kind of `HelmholtzOperator::planned_level_work`, `cost::helmholtz::block_weights`): fixed
  constants (`cost_model`, else the class's, agreed), never timed in a build; only the partition depends
  on them, never a bit of the output.
- The builder's defaults differ from the operator's own: the builder takes `HelmholtzM2l::Auto` with
  D8's waves, `HelmholtzDiagonal::Auto` with its classes at the complex-k term's ε_l
  (`DiagonalTolerance::Level`, CH5.4b2), `DegreeRule::CALIBRATED` with Yukawa's term and complex k's
  (CH5.1b; `CH5_4B_COMPLEX` from CH5.4b2, `CH2_3H_COMPLEX` since group D; the waves at its ε_l) with gradients and no term
  without (`PotentialDegrees::Plateau`, group D), pruning on Yukawa and complex k with the spacing clause (`pruning_spacing`,
  group D), Yukawa's waves halved on the host (`wave_halving`, group D), the empty-box rule, `VNear::CostModel`, `WxNear::CostModel`, `VRaisedPrice::PerBox`,
  `DEFAULT_C_LEAF` (4), `default_max_points_per_leaf(tolerance, isa)`, `FormChoice::Machine` (CH4.7b2b: the class's,
  `default_form_choice`; `default_builder` names `Rules`), `GlobalAssignment::Assigned` (CH8.6b; the output
  `Shared`'s bit for bit, so `default_builder` keeps it) and `NodeTables::Auto` (CH8.0d: per node where a
  node holds more than one rank, resolved in step 1; `default_builder` takes it too since group H) and `DipolePricing::Charges`
  (CH9.0c2b: dipoles priced as charges; `Measured` opt-in); the operator's own defaults
  before a setter are `Rotation`, the form `Off` and `DiagonalTolerance::Fmm`, on purpose (CHA.5a; the enum's
  `Default` is the builder's `Level`). `tests/helmholtz_common/`'s `default_builder` names
  the settings before most default changes (the tree, the near rules, the form, pruning (with its first clause alone),
  the degree rule, Yukawa's waves (Auto's on Yukawa, the full waves)), so that every check keeps its reference; other checks name the old setting where they
  need it (`check_plane_wave` the empty-box rule off, `check_v_after_plan` `PerPair`). `check_defaults`
  (and the feature's own check) tests the default; `check_shipped` runs `check`'s guarantees under
  `HelmholtzFmmBuilder::new` with only the tree named (complex k, Yukawa; group H). A new default names its old value in
  `default_builder` or in the checks it would change.
- Defaults that read the machine class (`Isa`; constraint 9; one table per class in `helmholtz/machine.rs`, read through
  `MachineClass::of`, CHA.13: a new class-chosen constant goes there, never in a `match isa` of its own; its partitions
  pinned by `tests/helmholtz/machine.rs`; since CH7.9 the rule functions take `impl Into<Machine>`, the ISA and the
  backend, the builder passing `Agreed::machine`, and CUDA has a class of its own, NEON's table until measured; the
  backend's class only where a kind runs on the device, `HelmholtzFmmBuilder::machine_backend`, so a full host fallback
  takes the host's and gives the host FMM's bits; a device-against-host test names the device's class on its host
  reference, `HelmholtzTuning::machine_class_backend`, the group B fix): Batched's crossover and m*, the cost model per level and kind (the cut, the
  assigned `Global` locals), the waves'
  smallest degree, the diagonal form's, V and W/X costs, Yukawa's M2L costs, the points per leaf, and under
  `DipolePricing::Measured` the dipoles' prices (`dipole_prices_for`, CH9.0c2b). The
  builder agrees each over the ranks. A test whose plan or levels must not depend on the machine names
  what reads it: the costs (`v_costs`, `wx_costs`, `diagonal_costs`, `yukawa_m2l_costs`), Batched's
  crossover and term (`m2l_max_degree`, `m2l_min_columns`, or `batched_term(false)` for CH3.2d's rule)
  and the waves' smallest degree (`m2l_plane_wave_min_degree`). Per-node budgets (dense,
  waves, RCR, signatures) are divided by the ranks per node, so the levels may depend on it;
  under `NodeTables::PerNode` the dense budget is not (one copy per node), nor the diagonal form's
  conversions in its scratch check (once per node against the signature budget undivided, CH8.0c1),
  nor its source signatures (the node's union with the conversions against it, CH8.0c2a); the others
  still are (they bound each rank's own buffers; CH8.0b).
- Tables per node (CH8.0b, `node_tables.rs`; `docs/design/node-tables.md`): under
  `NodeTables::PerNode` the matrix families' tables (and since CH8.0c1 the diagonal form's transfer
  functions and conversions, its levels chosen on every rank by `diagonal::choose`; since CH8.0c3
  the RCR tables) are built by
  the node's leader alone (the diagonal form's, since CH8.0c2b, by every rank of the node a share,
  through two `NodeBuffer`s, the leader's fill a measurement setting; the RCR tables' by every rank
  a share of their parts, through one, with no leader's fill) and read
  from `tetraleaf-node` windows, the per-rank build's bits; every window is made on every rank of
  the node in one order (the levels agreed), held through an owned read guard for the tables' life,
  and freed when the FMM drops (a collective over the node). Never clone a table into a rayon worker
  (its drop could free a window off the MPI thread), and keep the shared parts out of the table store.
  With a table store each rank's store holds its share, so an octave sweep per node rebuilds most of the
  finer levels' parts on other ranks: measured and left at CH8.4 (`results/helmholtz-ch8-4.md`).
- Source signatures per node (CH8.0c2a, `node_signatures.rs`): under `PerNode` (not
  `signatures_per_rank`, not `pair_calls`, not a device backend, CH7.4b) each diagonal level's signatures are formed once per node
  into a `tetraleaf_node::NodeBuffer`, its owners assigned at build on the final plan; every level
  call of a level with the form is then a collective over the node (`NodeBuffer::write`, two barriers),
  so it must stay reached on every rank alike (the evaluator calls every level's M2L on every rank;
  pruning and overrides agreed), and its S → F never panics. The settings that decide it are agreed in
  step 1 (`HelmholtzFmmError::NodeTables`).
- Every Helmholtz level call keeps the crate's determinism: Rotation by boxes or by pairs, Batched,
  Dense, Classes, the waves at every buffer bound and split, the diagonal form at every chunk width. The
  table builds on the pool are the serial build's bits; the table store's output is the storeless one's;
  the RCR M2L tables built only where read give the bits of `m2l_tables_everywhere`.
- Keep every reader of RCR's M2L tables behind the M2L dispatch (the pair body's in `Kernel::m2l`, the
  level call's in `FmmOperator::m2l`, the diagonal level call's RCR pairs): a read on a level without
  them panics.
- The kind of k (real, complex, Yukawa) is read per level call or leaf body, never in an inner loop
  (D4).
- Dipoles (CH9.0b1): P2M, P2L and P2P add the charges' terms first and then the dipoles', and the
  charges' part of a chunk is a one-vector charge chunk's; with `SourceType::Charges` (the default)
  `evaluate_sources(HelmholtzSources::charges(c))` is `evaluate(&[c])` bit for bit, and a charge
  path's output keeps its bits.
- The approximate M2Ls (the exponential M2L, the diagonal form) are f64 only (f32 for the form at
  ε ≥ 10⁻⁴, D3), and their FMM errors stay within `PLANE_WAVE_RATIO` and `DIAGONAL_RATIO` (1.1) of
  Rotation's. A converted near pair (V, W, X) is exact: within `NEAR_ERROR_BOUND` of the rules off.
- `HelmholtzFmmBuilder` holds the user's settings alone (the problem, the resources, the M2L the user picks); every
  other setting (measurement, oracle, test, H8, a signed-off rule's switch) is a setter of the hidden `HelmholtzTuning`,
  reached by `builder.tune(|t| …)` (CHA.5c): a new one goes there, its field read in the build as `self.tuning.<field>`.
  Its consumers outside the crate are tetraleaf-validate's harness and `spikes/census`; `doc(hidden)` is the convention,
  not a feature (CHA.5g: both are this workspace's measurement tools, and a feature would only move the convention
  into their manifests). Likewise `HelmholtzFmm` keeps the evaluations and the problem (`octree`, `plan`, `domain`,
  `degrees`, `nlevels`, `densities`, `gradients`) and its test hooks; a getter of how the build chose, counted or measured
  goes on the hidden `HelmholtzReport` (`fmm.report()`, CHA.5g). The facade also keeps what Laplace's `Fmm` gives every
  user (CHA.5h): `placement`, `device_counters`, `build_timings`, `kind_timings`, `max_points_per_leaf`. A public type
  whose one source is the report is doc-hidden with it (`LevelMemory`, `GlobalLocalsReport`, `LeafVShape`), and the docs
  of public items name no report getter.
- `helmholtz`'s flat re-exports are types; its constants and rule functions are re-exported from
  `helmholtz::rules` alone (CHA.5e), with the leaf rule (`C_LEAF`, `min_leaf_level`) defined there: a new
  public constant or rule function goes into `rules.rs`'s list. `HelmholtzOperator<T, S>`'s state is a type
  (CHA.5e): `unbuilt` gives `Unbuilt`, whose setters record only; `build_tables` consumes it; only `Built`
  is an `FmmOperator`. A setter that rebuilds tables reads `S::BUILT`. Each tetraleaf-tables Helmholtz
  family is built by its one `build(…, parts, store)`: pass the operator's store through, never match on it.
- A setting enum the harness names on a command line has `Display` and `FromStr` (CHA.5d; the new ones in
  `helmholtz/names.rs`, error `UnknownSetting`), the one parsing the other's form; `tests/helmholtz/names.rs`
  holds the round trip. A type of `tetraleaf-plan` or of Laplace's paths gets no impl here (the harness parses it).
- Measurement and test settings are never rules, are off or empty by default and change no other
  output: `M2lOverride`, `PlaneWavePrecision::PerLevel`, `VAfterPlan`, `reference_leaves`, `pair_calls`,
  `machine_class_backend`,
  `m2l_tables_everywhere`, `translations_everywhere`, `phi_fingerprint_salt`. `TransferBuild::Direct` is the interpolated build's oracle,
  `PlaneWaveRaise::Level` that of `Leaves` and `M2l`, `VAfterPlan::RaisedLevels` under `VRaisedPrice::PerPair`
  that of `PerBox`; `DampingFactor::RADII` is `check_diagonal_range`'s setting, `ComplexDegrees::{Larger,
  Tightened}` and `YukawaVPrice::Chosen` measurement settings (CHA.5b). A setting removed (CHA.5b: the
  plane-wave reach, `VAfterPlan::{TakenLevels, AllLevels}`) leaves its guard's check where the guard keeps it
  without the setting (the reach on `tetraleaf-tables`' `Quadrature::with_reach`).
- The degree rule: a change of its constants is a recalibration (rerun `tetraleaf-validate`'s
  `helmholtz_calibrate` and the report's verification, update `tests/helmholtz/degree.rs`'s `MEASURED`
  tables). Tests of single pairs or chains take `s7_degree`, tests of the whole FMM the default. The
  superseded rules (`CH3_3`, `CH4_3C2`, `CH4_3C3`, `CH4_8B`, `CH2_3D1`, `CH2_3D2`, `CH5_1B`) stay for the runs
  before and after. The free `degree` has no domain: the plateau on Yukawa, Re(k) a at ε on complex k.
- The f64 range of the RCR tables is checked before any table is built (`check_range`, agreed over the
  ranks in `build`); `select_tables` panics on it.
- Leaf kernels: the batched P2M and L2P (and the dipoles' P2M and P2L, CH9.0c3) run under every ISA;
  `P2pChoice::Reference` and `reference_leaves` keep the per-point reference, the trusted path (`Isa::Scalar` is `Reference`'s
  output bit for bit only with `reference_leaves`).
- The φ step: `HelmholtzPhiStep::Product` is the default and the reference, always built; rustfft only
  with the optional feature `rustfft`, FFTW only with `fftw` (`rlst/fftw_system`, GPL-licensed: its warning
  stays in the crate docs, the variant, the builder option, `Cargo.toml` and the README; CH4.6b); a level
  whose fingerprints differ over the ranks runs the product on every rank. An FFTW plan runs only on the
  aligned window of the thread's scratch, one box at a time (never on a signature buffer of another
  alignment class). The time rule's costs are the product's.
- Pruning is Yukawa's and complex k's (κ = Im k, CH5.1a), never real k's; the diagonal form takes no
  pruned level; the plan and the exchanges are unchanged (they move the zeros).
- The level calls' times are `HelmholtzFmm::kind_timings` (Laplace's `KindTimings`, through
  `Timed`, always on, per evaluation; a call that does no work, by `HelmholtzOperator::skips`,
  untimed); the operator keeps only its passes' (`plane_wave_times`, `diagonal_times`). All are
  clock reads only.

## Features
One line each: the module docs, the record, the main checks (in the Helmholtz FMM's MPI executables
unless named: `tests/helmholtz_fmm.rs`, `helmholtz_m2l.rs`, `helmholtz_near.rs`, `helmholtz_yukawa.rs`,
or `helmholtz_common/` where two run it).
Laplace (records in `docs/phaseN/`, reports in `tetraleaf-validate/results/`):
- Threads (Phase 3 T10, C3.5): `operator`, "Threads"; `threading`.
- Several ranks (Phase 5 T6, C5.1): `fmm`, "Several ranks"; `tests/mpi_exec/`, `tests/multi_rank.rs`.
- Host-data hook (Phase 5 T7): `tetraleaf_plan::operator::HostData`; `tests/shadow/`, **host-data hook**.
- Overlap (Phase 5 T9, C5.2): `fmm`, "Overlap"; `examples/overlap_timing.rs` (by hand).
- The node (Phase 5N T4, C5N.3; docs/design/node-m2l.md §5, §11): `tables`; **the strategy rule on the
  node**, `tests/operator/strategy.rs`.
- Rank-count invariance (Phase 5S T2; docs/design/scale-out.md §5.1): `tests/invariance.rs`.
- Owned top tree (Phase 5S T6), forwarding tree (T8s, `MultipoleRouting`): `fmm`, "Several ranks";
  **multipole routing**.
- Work-weighted cut (Phase 5S T7, C5S.4; scale-out.md §6): `cost`, `fmm`; **work-weighted cut**.
- Batched M2L (Phase 6 T2, C6.6): `operator`, "The batched M2L"; `check_batched` in `tests/mpi_exec/batched.rs`.
- Several vectors (Phase 6 T5, C6.3): `operator`, `fmm`, "Several charge vectors"; `check_vectors`.
- Dipoles (Phase 6 T8, T8d, C6.4): `operator`, `fmm`, `device`, "Dipoles"; **dipole sources**,
  `tests/operator/dipoles.rs`, the ignored `tests/dipoles.rs`.
- Near rule (Phase 6 T12, C6.9): `fmm`, "The near rule"; `check_near_rule`.
- Plane-wave M2L (Phase 6 T13, C6.5; Helmholtz CH6.2i for its split): `operator`, "The plane-wave
  M2L"; `check_plane_wave` in `tests/mpi_exec/plane_wave.rs`.
- Shared drivers (Helmholtz CH2.0), point pipeline (CH3.1b): `operator`, "The shared drivers";
  `driver.rs`, `pipeline.rs`.

Helmholtz (records `docs/helmholtz/tasks/<ID>.md`, reports `tetraleaf-validate/results/helmholtz-<id>.md`;
module docs `helmholtz::operator` unless named):
- Wavenumber and leaf rule (CH3.0b, CH4.0d3, CH4.3e): `helmholtz`, `helmholtz::rules`; `tests/helmholtz/leaf_rule.rs`.
- Densities and leaf chunks (CH3.0c): `helmholtz::densities`; `tests/helmholtz/densities.rs`.
- Operator, levels and units (CH3.1a): "Levels and units", "Operators"; `tests/helmholtz/operator.rs`.
- The FMM, its build steps and timings (CH3.1b, CH4.0h): `helmholtz::fmm`; "The tables' build";
  `check_build_timings`, `tests/helmholtz/build.rs`.
- Work counts per level and kind (CHA.7d1; `HelmholtzReport::level_counts`, `cost::level_counts`; the near rules'
  costs in `cost/helmholtz.rs`): `cost`; `check_level_counts`. The cost model per level and kind (CHA.7d2;
  `HelmholtzCosts` per machine class, `HelmholtzReport::level_costs`; fixed constants, never timed in a build, no
  output reads them; the forms refitted and AVX2 a class of its own at CHA.7d3): `HelmholtzCosts`' docs;
  `check_level_counts`, `check_complex_pruning_default`. A change of a default it reads (the M2L rule, the degree
  rule, the tables per node) re-opens its constants (`tools/helmholtz/cha-7d3-runs.sh`, `cha-7d3-fit.py`).
- The work-weighted cut (CHA.7e2; `HelmholtzTuning::work_cut`, `cost_model`, `HelmholtzReport::recut`; the
  model's levels before the tables `HelmholtzOperator::planned_level_work`, equal to `level_work` once built):
  `helmholtz::fmm`, "Build"; `check_work_cut`, `tests/helmholtz/m2l_override.rs`'s
  `the_planned_level_work_is_the_level_work_run`.
- The multipole exchange routed by node (CHA.7b; `HelmholtzTuning::multipole_routing`, Laplace's tree and
  node, `exchange_traffic` one function with `Fmm`'s): `helmholtz::fmm`, "Build"; `check_routing`.
- The replicated top's byte cap (CH8.1b; `HelmholtzTuning::top_bytes`, `TopBytes`, default 1 GiB per node over
  `ranks_per_node` (4 GiB from CH8.2 to CH8.9); `HelmholtzReport::top_cap`, `top_threshold`; only routes change, never a bit): `check_top_cap`.
- The multipole exchange's buffers (CH8.8; `HelmholtzTuning::multipole_buffers`, `MultipoleBuffers`, default `Shared`, one
  level's at a time; `HelmholtzReport::multipole_buffers`, `exchange_held`; only where the buffers sit changes, never a bit):
  `check_multipole_buffers`.
- The assigned `Global` locals (CH8.6b; `HelmholtzTuning::global_assignment`, `GlobalAssignment`, default `Assigned`;
  `HelmholtzReport::global_locals`): the rule (`tetraleaf_plan::global`) goes on the plan the evaluator runs only, rebuilt in
  `replan_after` with the near rules of the plan it replaces (on the plan in hand where no level is raised, CH8.7:
  `Plan::with_global_locals_on`), after every choice the build makes from a plan, so those stay `Shared`'s; weights `cost::helmholtz::global_weight` of the agreed constants; agreed in step 2; only rows move, never a bit:
  `check_global_locals`, `helmholtz_node`'s `check_assigned`.
- The local store's windows (CH8.1d; `tetraleaf-plan`'s `Plan::local_window`: no ghost holds a local): code that walks a
  level's locals by position takes the slice's `first()` (`driver::Execution::boxes`, `blocks`, `parents` do);
  `LevelMemory::local_boxes`, `window_ghosts`, `HelmholtzReport::local_window`; `Fmm::expansions` keeps every box: `check_level_memory`.
- Dense, Classes, Batched (CH3.2a–c): "M2L"; `tests/helmholtz/dense.rs`, `check_tables`.
- Auto, its crossover and sparse-level term (CH3.2d, CH4.0): "M2L"; `check_auto`, `check_batched_term`.
- Exponential M2L, chunks, timings, the counts' reach (the quadratures' guard; the setting removed at
  CHA.5b), split, Auto's waves, raised degrees (CH6.1d, CH6.1e,
  CH6.2a–i, CH6.1g, CH6.1h): "M2L"; `tests/helmholtz/plane_wave.rs`, `plane_wave_reach.rs`,
  `check_plane_wave`, `check_auto_plane_wave`, `check_resolving_degree`, `check_m2l_raise`.
- The waves' tables, buffer and scratch only on the levels with V pairs (CH8.5; the agreed counts of
  `with_diagonal_sources`, 0: none on any rank; such a level keeps its M2L choice, degrees and cost, its level call
  returns; `m2l_tables_everywhere` the trusted path): `the_waves_only_where_v_pairs`, `check_wave_tables`. No quadrature
  for such a level in the build (CH4.7b1a: its waves counted when a report asks; the assigned `Global` locals' weights count
  none on a level predicted V-free from the first plan, a debug assertion holding it to the second on the raised ones;
  `counted_wave_levels`): `helmholtz_near`'s `check_v_free_after_plan`.
- The pool capped by the points (CH4.7a; `HelmholtzTuning::points_per_thread`, `PointsPerThread`, `rules::capped_threads`,
  `default_points_per_thread` per machine class; the pool built after step 2 on its agreed points; `report().threads()`;
  only the thread count changes, never a bit): `check_thread_cap`. The V rule after the plan before the tables (on
  `HelmholtzOperator::planned_levels`, held to the built degrees and M2L by a debug assertion), and no waves' tables on a
  level the second plan leaves with no V pair (`with_v_free_levels`, CH8.5's leave-out widened), no RCR M2L tables or
  blocks on any level without V pairs (`m2l_tables_everywhere` the trusted path): `helmholtz_near`'s
  `check_v_free_after_plan`, `helmholtz_node`'s RCR case.
- The counted quadrature handed to the waves' build (CH4.7b2c; the operator's wave-count cache keeps the quadratures,
  `PlaneWaveM2l::build`'s `counted`, the builder's count seeding it, `plane_wave_counted_levels`; the tables bit for bit):
  `helmholtz_m2l`'s `check_form_choice`, `tests/helmholtz/plane_wave.rs`' Yukawa case.
- The build without a far field (CH4.7b2d2; a tree of depth ≤ 1 counts no box's subtree and prices no near rule,
  `HelmholtzFmmBuilder::far_field`; no merge geometry where no level has waves; `far_steps_everywhere` the trusted path):
  `helmholtz_fmm`'s `check_one_leaf`.
- The waves priced per source a rank computes (CH4.3f; opt-in `HelmholtzTuning::rank_wave_sources`: `DiagonalShape::sources`,
  the ranks' distinct V sources with ghosts, priced at `PLANE_WAVE_SOURCE_SHARE`; off by default because the count depends
  on the partition, which no default decision may read, proposal §2 constraints 2 and 9): `the_model_by_hand`,
  `helmholtz_m2l`'s shapes check.
- The pool capped by the planned work (CH4.7b2d1; `HelmholtzTuning::work_per_thread`, `WorkPerThread`,
  `rules::work_capped_threads`, `default_work_per_thread` per machine class, `None` on a class whose reading failed; the
  points cap's pool built after step 2 as before, replaced after the operator's settings where the count by the agreed W
  of `planned_pool_work` differs (`HelmholtzCosts` over the plan's counts, the waves per box by the time rule's model,
  `planned_builds`, the one planned build model with the form choice since CH4.7b2b); never build the pool after the plan where its count stays: a late pool starts its threads on
  the build's NUMA node (Kathleen 1 × 40: 1.2–1.3× slower evaluations); `report().pool_work()`; only the thread count
  changes, never a bit): `check_work_cap` (`helmholtz_fmm`), `check_early_pool` (`helmholtz_near`).
- The tables' build cost per family and level (CH4.7b1b; `TableBuildCosts` in `cost/helmholtz.rs`, `table_build_costs`
  per machine class, `HelmholtzOperator::modelled_table_builds`; fixed constants, read by no default, refitted by
  `tools/helmholtz/ch4-7b1b-runs.sh` and `ch4-7b1b-fit.py`): `the_table_build_costs_by_class`, `the_table_build_formulas`,
  `the_modelled_table_builds`.
- The form choice on the build (CH4.7b2a; `HelmholtzTuning::form_choice`, `FormChoice`; under `Build { n }`
  a level with V pairs in the agreed shapes moves to RCR where λ × the build plus n × the evaluation is the lower, builds by
  `TableBuildCosts` (`HelmholtzOperator::planned_builds`, the one planned build model with the pool's work cap since
  CH4.7b2b: a waves level priced without the quadrature its pricing counted, CH4.7b2c), evaluations by `HelmholtzCosts`,
  λ `rules::build_load_factor`; `BuildDecided` moves only where the evaluation alone keeps the form, `Matrices` weighs
  Batched's levels alone; the default `Machine` is the class's (`default_form_choice`, `machine.rs`: `Matrices { 1 }` on
  AVX-512, AVX2 and NEON, CH4.7b2b's campaign; `Rules` on the scalar kernel); the moved levels join the override's `forced_rcr`, so the override's RCR there,
  bit for bit with the near rules off; no waves counted on a level without V pairs; `HelmholtzReport::form_choices`):
  `helmholtz_m2l`'s `check_form_choice`, `check_wave_tables`.
- The translations from the first far level alone (CH8.3; `with_first_far_level`, the coarsest level whose expansions a
  V, W or X pair reads, counted by `PlanBuffers::of` and agreed; no M2M into or L2L out of a level above it or a pruned
  one, no table between them; `translations_everywhere` the trusted path): `the_translations_from_the_first_far_level`,
  `check_translations`.
- The level tolerance ε_l derived once (CHA.7f; `DegreeRule::level_tolerance(s)`, `Degrees::resolve_levels`,
  `LevelTolerances`, handed to the operator by `with_level_tolerances`, its one setter; never derived again in
  the operator): `helmholtz::degree`; `the_level_tolerance_is_the_degrees`,
  `the_level_tolerance_against_the_removed_derivation`, `check_complex_pruning_default`, `check_yukawa_term_waves`.
- Degree rule (CH3.3, CH4.3c3, CH4.8b, CH2.3d1–d2; complex k's `ComplexDegrees`, the default's
  `CH5_1B_COMPLEX` and the waves' complex-k term CH5.1b; `CH5_4B_COMPLEX`, the model's field norm, the default's
  from CH5.4b2, `DegreeRule::CH5_1B` the rule before; `CH2_3H_COMPLEX`, the field-norm part alone, and
  `PotentialDegrees` read through `DegreeRule::for_outputs`, the default's since group D's CH2.3h, `DegreeRule::CH5_4B` the
  rule before, the superseded rules derived from it): `helmholtz::degree`; `tests/helmholtz/degree.rs` (with
  `the_degrees_without_gradients`), `check_complex_pruning_default`, `helmholtz_yukawa`'s `check_potentials_degrees`.
- P2P kernel (CH3.4c): "P2P kernel"; `tests/helmholtz/p2p.rs`, `check_kernels`.
- Empty boxes, V and W/X near rules, defaults (CH4.0d1, d1b, d2, d3): `helmholtz::fmm`;
  `check_empty_boxes`, `check_near_v`, `check_near_wx`, `check_leaf_sizes`, `check_defaults`.
- RCR by pairs (CH4.0i): "Execution"; `tests/helmholtz/rcr_split.rs`, `check_rcr_split`.
- Diagonal form, its build, time rule and timings (CH4.2b1, b2, CH4.2c2, CH4.3b1, b2a, b2c):
  "M2L"; `tests/helmholtz/diagonal.rs`, `check_diagonal` (with `check_interpolated`,
  `check_diagonal_auto`, `check_time_rule_raised`), `check_form_leaves`.
- The rule's damping factor (CH5.1c2; `DampingFactor`, `DEFAULT_DIAGONAL_DAMPING` S6's, f32 always S6's):
  `operator_diagonal.rs`; `the_damping_factor_of_the_rule`, `check_diagonal_damping` (`helmholtz_m2l`).
- The form's classes at the level's tolerance (CH5.4b1; `DiagonalTolerance`, the operator's default `Fmm`,
  the builder's `Level` since CH5.4b2, the degree term's ε_l without the waves' floor,
  `operator::term_tolerance`, ε_l handed in, CHA.7f): `operator_diagonal.rs`; `the_form_at_the_levels_tolerance`,
  `the_time_rule_at_the_levels_tolerance`, `the_form_in_f32_at_the_levels_tolerance`.
- V rule after the plan (raised levels only since CHA.5b), raised price (CH4.3b2b, b2d): `tests/helmholtz/v_crossover.rs`,
  `check_v_after_plan`, `check_v_raised`.
- M2L overrides (CH4.4b; `OverrideM2l::Off`, a level's M2L left out, CH2.3f1): `tests/helmholtz/m2l_override.rs`,
  `check_m2l_override`, `check_m2l_off`.
- φ step (CH4.6a1, CH4.6a2; FFTW CH4.6b): `operator_phi.rs`; `operator_diagonal.rs`'s `phi_tests` (each back end
  the build has), `check_phi_step` per back end (CI's `run-tests-fft`).
- Leaf kernels (CH4.9a2b, CH4.9b2, CH2.1c, CH2.1e): "Leaf kernels"; `check_leaf_kernel`.
- Yukawa, its M2L families, waves and costs (CH2.1b, d1, d2, d2b, d3a, d3b, d3c1, d3c2): "Yukawa";
  `operator_yukawa.rs`; `check_yukawa`, `check_yukawa_auto_levels`, `check_yukawa_term_waves`,
  `check_yukawa_auto_waves`, `check_yukawa_near_costs`, `check_yukawa_v_chosen`.
- Yukawa's waves halved by their conjugate symmetry (group D's CH2.1d3d; `HelmholtzTuning::wave_halving`, on by default on the
  host, off under a device backend; the tables' halved layout, `PlaneWaveM2l::build`'s `halved`; every rule prices the full
  count, so the choices are the full waves'; the full waves the trusted path): `check_wave_halving`, `check_wave_halving_real`,
  tetraleaf-tables' `halved_yukawa_waves_are_the_full_ones`.
- The V rule on Yukawa predicted before one plan (group D's CH2.1d3c3; `YukawaVPrice::Predicted`, an opt-in, `Chosen` its oracle:
  `near::predicted_v_shapes` counts every computed box's V rows from the keys, a probe operator chooses, the operator keeps the
  predicted shapes; `HelmholtzReport::yukawa_predicted_differs`): `check_yukawa_v_predicted`.
- Yukawa's cost model per class (group D's CHA.7d4; `YUKAWA_COSTS_X86`, `_AVX2`, `_NEON`, read by k's kind through
  `helmholtz_costs_for`, `MachineConstants::yukawa_model`; refitted by `tools/helmholtz/group-d-fit.py`):
  `tests/helmholtz/machine.rs`' `the_cost_tables_by_class`.
- Table store (CH2.2a, b1, b2, b3a, CH2.2c; per node measured at CH8.4): "The table store"; `tests/helmholtz/build.rs`,
  `check_table_store`, `check_m2l_tables`, `check_diagonal_store`, `check_m2l_store`, `check_octave_per_node`.
- Tables per node (CH8.0b; the diagonal form's CH8.0c1, filled in parallel CH8.0c2b; its source signatures CH8.0c2a; the RCR tables CH8.0c3): `helmholtz::fmm`,
  "Tables per node"; `node_tables.rs`, `node_signatures.rs`; `tests/helmholtz_node.rs` (its own MPI
  executable, `check_signatures`), `tests/helmholtz/diagonal.rs`' `the_conversions_once_per_node` and
  `the_signatures_once_per_node`.
- Pruning and the regimes D, L, H (CH2.3a, CH2.3c; complex k CH5.1a; the second clause by the points' spacing, group D's
  CH2.3g: `pruned_levels_by_spacing`, `HelmholtzTuning::pruning_spacing` on by default, a pruned level may hold leaves, M2P
  skipped by its W sources' level): "Pruning"; `helmholtz::pruning`; `tests/helmholtz/pruning.rs` (with
  `the_spacing_clause_by_hand`), `check_pruning` (`helmholtz_common/checks.rs`: Yukawa's and complex k's),
  `check_complex_pruning_default`, `helmholtz_yukawa`'s `check_pruning_spacing`.
- Dipoles (CH9.0b1; `HelmholtzFmmBuilder::sources`, `HelmholtzFmm::evaluate_sources`, the reference's dipole
  operators in P2M, P2L and P2P after the charges'; P2P on `tetraleaf-simd`'s dipole kernels under every `P2pChoice`
  but `Reference` since CH9.0c2a): `helmholtz::fmm`, `densities`, `operator`, "Dipoles";
  `tests/helmholtz/densities.rs`' `dipole_*`, `helmholtz_common/dipoles.rs` (run by `helmholtz_fmm.rs`;
  `check_dipole_kernels`). P2M and P2L on `tetraleaf_tables`' `LeafDipoles` under batched leaves (CH9.0c3; the errors
  within 1.01× `reference_leaves`'): `check_dipole_leaves`. The dipoles' prices (CH9.0c2b; `DipolePrices` in `cost/helmholtz.rs`,
  `HelmholtzTuning::dipole_prices`, `priced_near_costs`, `priced_cost_model`; only choices move, never a converted
  pair's exactness): `tests/helmholtz/dipole_prices.rs`, `helmholtz_near`'s `check_dipole_prices`.
- The device path's skeleton (CH7.2a; `HelmholtzFmmBuilder::backend`, `helmholtz::device`, `HelmholtzFmm::device_counters`,
  `placement`): `helmholtz::device`; `tests/helmholtz_device.rs` (its own MPI executable). P2P on the device (CH7.2c;
  `HelmholtzFmmBuilder::host_fallback`): `check_device`, `check_device_dipoles` (the leaf kinds named). The leaf
  operators on the device (CH7.3d): the same with no fallback, `check_each_kind`, `check_raised`.
  M2M, L2L and Rotation's M2L on the device (CH7.1b): the same, `check_translations_launch`. The diagonal form's
  M2L on the device (CH7.4b): the same, `check_diagonal_launch`. The matrix levels' M2L on the device (CH7.1c): the
  same, `check_matrix_launch`, `check_matrix_locals`. The exponential M2L on the device (CH7.5d2): the same,
  `check_plane_wave_launch`, `check_plane_wave_locals`, `check_plane_wave_device`.
- f64 range (CH2.3b): `tests/helmholtz/range.rs`, `check_errors`. The diagonal form under strong damping
  (CH5.5; the bound and transfer series in `tetraleaf_ref::helmholtz::diagonal`): `the_rule_at_strong_damping`,
  `check_diagonal_range` (`helmholtz_m2l`).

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
- One MPI-initialising test per executable. At `Threading::Funneled`: `tests/mpi_exec/` (the
  scenario list in `main.rs`, one module per scenario family, CHA.8; it declares `device_common`,
  `kind_common` and `shadow` by `#[path]`), `accuracy.rs` (ignored C3.2 gate), `adaptive.rs`
  (ignored C3.3), `device_metal.rs`, `device_cuda.rs` (ignored), `multi_rank.rs` (ignored C5.1 host gate), `device_ranks.rs` (ignored C5.1
  device gate), `invariance.rs`, the Helmholtz FMM's four (`helmholtz_fmm.rs`, the core;
  `helmholtz_m2l.rs`, `helmholtz_near.rs`, `helmholtz_yukawa.rs`), `helmholtz_node.rs` (the tables per
  node, CH8.0b), `helmholtz_device.rs` (the Helmholtz device path, CH7.2a), `dipoles.rs` (ignored); at `Single`:
  `mpi_threading.rs` (the error path of `threads`); at the default level: `device_fmm.rs` (ignored C4.8
  gate), `device_tune.rs`. Shared helpers: `tests/device_common/`, `tune_common/`, `shadow/`,
  `kind_common/` (with `windows.rs`), `output_common/`, `helmholtz_common/` (the Helmholtz FMM's
  scenarios, builders, comparisons, and in `checks.rs` and `m2l.rs` the checks two of its
  executables run; declared with a scoped `allow(dead_code)`, each executable using a part). Operator
  and geometry tests (`tests/operator/`, `tests/geometry/`, `tests/helmholtz/`) do not initialise MPI.
- Laplace scenarios go into `tests/mpi_exec/main.rs`'s `cases` (the scenario in the module of its
  family), not new `#[test]`s; their counts for the closing lines are fields of its one `Tally`
  (passed as `&Tally`), not statics. They evaluate through `evaluate_threaded` (2, 4 and 8
  threads bit for bit) or, for small ones only, `evaluate_every_kernel`
  (every ISA against `Reference`). Opt-level-0 runs (`cfg(tetraleaf_unoptimized)`, since CHA.21) skip what
  exceeds `DEBUG_PLANE_BUDGET` and `DEBUG_VECTORS_BUDGET` (0.5 s, agreed) and name it; the optimised runs (CI's
  opt-level 1, release) check it.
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
- CI runs `mpi_exec`, `mpi_threading`, `invariance`, the four Helmholtz FMM executables and
  `helmholtz_node` at 2 and 4 ranks (`run-tests-mpi`). 8 ranks and the ignored tests run by hand, under an external timeout
  (`multi_rank` at 1, 2, 4 and 8 ranks in release; its module docs give the command).
- Tests name their error measure (docs/phase1/README.md, "Error measures"; docs/phase3/README.md).
  Operators are compared with tetraleaf-ref in a dyadic domain for tight tolerances.
- Keep the debug-mode test run under a minute; large-N checks go into `#[ignore]` tests or
  tetraleaf-validate examples. The Helmholtz FMM's executables exceed it (together about 2,100 s at
  one rank, opt-level 0, on the M6 before CHA.8a; at opt-level 1 at CHA.8a, on a loaded M6: the core
  9 s, `helmholtz_m2l` 66 s, `helmholtz_near` 13 s, `helmholtz_yukawa` 64 s): record their times at each
  change in the task record.
- `cfg(tetraleaf_unoptimized)` (set by `build.rs` at opt-level 0, Helmholtz CHA.16) lets a test leave its slowest
  cases to the opt-level-1 runs (CI, Kathleen, `/verify`'s tests), each named in its output (`helmholtz_node.rs`'
  `runs_here`); never in library code, and never `cfg!(debug_assertions)` for this, which CI's opt-level 1 also sets.
  Every case selection of the tests reads it since CHA.21; `debug_assertions` stays only where a test needs a
  `debug_assert!` itself (`tests/operator/panics.rs`).

## The device path
Features `gpu` (`tetraleaf-kernels`) and `cpu`, `metal`, `cuda`, each enabling `gpu` and its backend;
none on by default. `Backend::Host` stays the default, and without the features the host path builds
and runs unchanged. Requirements 3–9 of docs/phase4/README.md; design docs/design/device-path.md; the
`device` and `tune` module docs.
- Residency (Laplace's device path): plan views, geometry and tables uploaded once per `Fmm`, points once
  per build, charges and output once per evaluation, one sync per evaluation (at the download); every other
  launch is queued; the Helmholtz device path the same since its expansions are resident (CH7.8), a host-fallback
  level call its one exception (below, "The Helmholtz device path"). A new launch belongs in `tests/device_common`'s
  transfer formula (Helmholtz: `tests/helmholtz_device.rs`' `check_transfers`). On several ranks each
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
  CI and run by hand on locust (or on dps31 for correctness only, via `tools/dps31/remote.sh`, never timings; Helmholtz CHA.17).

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

### The Helmholtz device path (CH7.2a; `helmholtz::device`)
- f64 only, on the CPU runtime and CUDA: f32 with a device backend and Metal are refused in step 1
  (`HelmholtzFmmError::DevicePrecision`), `pair_calls` with a device (`DevicePairCalls`), and a device on some ranks only
  in step 2 (`BackendDiffers`); the f32 contracts are
  CH7.7's.
- A kind runs on the device only where its kernel exists; every other kind is the wrapped `HelmholtzOperator`'s on
  the same data, so with every kind on the host (`host_fallback`) the output is the host FMM's bit for bit
  (`tests/helmholtz_device.rs` at 1, 2 and 4 ranks, one and three vectors, real and complex k, Yukawa).
- P2P runs on the device by default (CH7.2c): one `helmholtz_p2p` launch per level with targets and near entries, the
  plan's near views, leaf coordinates and point offsets uploaded at attach, k̂ per level from the tables; a cube of
  one unit on the CPU runtime (correctness only; no CPU layout, and a multi-unit cube spins), Laplace's default
  layout on CUDA. Its checks: against the host FMM of the same settings within 10⁻¹² relative L2 (φ, ∇φ, every
  target), errors against the direct sum within 0.1 % of the host's (every target, per vector), P ranks bit for bit
  the one-rank device FMM, charges and dipoles.
- P2M, L2P, M2P and P2L run on the device by default (CH7.3d): one `helmholtz_leaf` launch per level call with work,
  the host's k̂, s, β, leaf degree p and stride q (`Level::new(k̂, 1)` at k r_l for P2M and L2P, `Level::new(k̂, 1/2)` at
  the leaves' `k_hat` for P2L and M2P), none on a pruned level (`skips`), the host operator above the kernels' degree
  510; the views `p2m`, `x` (re-based to the local window), `w`, `l2p` and `BoxCoordinates` uploaded at attach. Their
  checks: within a hundredth of the host's error against the direct sum of the host FMM (φ, ∇φ, every target), the
  errors within 0.1 % of the host's, P ranks bit for bit the one-rank device FMM (docs/helmholtz/tasks/CH7.3d.md).
- M2M (each pass), L2L and M2L run on the device by default (CH7.1b): one `helmholtz_rcr` launch per level call with
  entries, the tables' own arrays (`tetraleaf_tables::helmholtz::device`) and the plan's grouped views (`m2m_local`,
  `m2m_global`; `l2l` and `v` re-based to the local window) uploaded at attach; M2L only where
  `HelmholtzOperator::rotation_level` holds (the waves, the diagonal form, Batched, Dense and Classes levels on the
  host until CH7.4b, CH7.1c and CH7.5d2 took the form's, the matrix levels' and the waves'), a level above `rcr_max_degree` and a level the host skips on the host operator. Their checks: CH7.3d's
  reading, also under `HelmholtzM2l::Rotation` (docs/helmholtz/tasks/CH7.1b.md).
- The multipoles and locals are resident on the device (CH7.8; the per-call regions of CH7.3 to CH7.1c removed): a
  buffer per level in the evaluator's stores' layout, zeroed at `Reset`; a device level call moves nothing. A level
  call with work on the host operator runs on the expansions' mirror (allocated at attach only where such a call has
  work, `host_level_calls`), its regions down before and its output up after (Laplace's "Host fallback" table),
  counted in `HelmholtzDeviceCounters::host_calls`; a host-fallback call of L2P, M2P or P2P also moves its leaves'
  region of the target output. Every `HostData` event of the exchanges is mirrored (the private module `exchange`:
  gathers, one download, the host store's slots; uploads of the receive buffers, scatters), the assigned `Global`
  locals' too; `check_transfers` holds every data kind to `HelmholtzReport::exchange_values`. A new exchange or event
  is mirrored there. `HelmholtzFmm::expansions` downloads them (tests). `HelmholtzTuning::device_kind_sync` (a
  measurement) syncs after each device level call, so `kind_timings` are a breakdown on CUDA.
- Never return early from a host-placed level call before it reaches the host operator. A kind on the device
  replaces its host call (P2P, the leaf operators and the translations on their levels, which hold no
  collective); an M2L level the device does not take reaches the host operator on every rank (CH7.1b). With a
  device backend the diagonal form's source signatures are per rank (`signatures_per_node` false, CH7.4b), so no
  diagonal level call is a collective over the node.
- The diagonal levels' M2L runs on the device by default (CH7.4b; `HelmholtzOperator::diagonal_device_level`):
  CH7.4a's kernels at attach and per call as the module docs' "The diagonal form on the device" says, the level's
  other pairs on `helmholtz_rcr` within `rcr_max_degree`, else on the host after the download, each target's
  order the host's; `HelmholtzDeviceCounters::diagonal_launches`; checks `check_diagonal_launch` and the
  diagonal cases of `tests/helmholtz_device.rs` (docs/helmholtz/tasks/CH7.4b.md).
- The matrix levels' M2L (Batched's, Dense's; not Classes') runs on the device by default (CH7.1c; `HelmholtzOperator`'s
  `matrix_device_level`, the private `helmholtz/device/matrix.rs`): Laplace's grouped GEMM unchanged over the planes'
  columns of n values, the tables per offset as groups (A_i, A_r, −A_i; A_r, A_i; Yukawa's A), n ≤ 441 else the host;
  `HelmholtzDeviceCounters::matrix_launches`; checks `check_matrix_launch`, `check_matrix_locals` and the matrix cases of
  `tests/helmholtz_device.rs` (docs/helmholtz/tasks/CH7.1c.md).
- The waves' levels' M2L runs on the device by default (CH7.5d2; `HelmholtzOperator::plane_wave_device_level`, the
  private `helmholtz/device/plane_wave.rs`): CH7.5d1's kernels on chunks of whole parents within the host's waves bound
  (`plane_wave_buffer`), CH7.5d1's lists per vector in the host's order, a degree above `helmholtz_plane_wave_max_degree`
  on the host; `HelmholtzDeviceCounters::plane_wave_launches`; checks `check_plane_wave_launch`,
  `check_plane_wave_locals`, `check_plane_wave_device` (Rotation's 1.1, the budget's floor bit for bit;
  docs/helmholtz/tasks/CH7.5d2.md).
- Device errors agreed after the output's download (`inject_device_error` the hook), as Laplace's.

## CUDA
Measured on locust's H100 in Phase 4S (docs/design/device-path.md §18; `tetraleaf-bench/results/phase4s-*.md`;
`tetraleaf-validate/results/phase5s-t1s.md` for CubeCL 0.11.0).
- CUDA tests are `#[ignore = "CUDA: run by hand on locust"]`: `tests/device_cuda.rs` (its own MPI test,
  at `Funneled`; it also runs the tuner scenarios and the strategy at f64 p = 12), the CUDA blocks of
  `device_fmm.rs`, `accuracy.rs` and `adaptive.rs` (behind `Backend::Cuda.is_compiled()`), and
  `tests/operator/device_*.rs` (`…_on_cuda`). The whole ignored run takes about 16 min.
- Both precisions run on CUDA, each with its own bounds.
- The library GEMM never runs on CUDA (F28; since CubeCL 0.11.0 the input-precision guard rejects it):
  every call the static rule gives it reports a `library_rejection` and runs the hand-written kernel; the
  tests assert it, and the tuner never registers a library candidate.
- The static M2L rule on CUDA (Helmholtz CH7.5e; `tune::CUDA_PLANE_WAVE_F64`, `CUDA_PLANE_WAVE_F32`): `PlaneWave` on merge
  and shift at f64 p = 6–20 and f32 p = 6–10, `Dense` elsewhere (`Dense` at every p under decision 9, 2026-10-07, before
  it); there the strategy decision is static, never tuned or read from a cache. `tests/device_cuda.rs` asserts it at f64
  p = 12, with and without a table cache, and `Auto`'s errors within 1.1× the named `Dense`'s.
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
  `TransferBuild::Direct`, `HelmholtzPhiStep::Product`, `m2l_tables_everywhere`, `translations_everywhere` and the storeless
  operator for their fast forms; `PlaneWaveRaise::Level` for `Leaves` and `M2l`; `VAfterPlan::RaisedLevels`
  under `VRaisedPrice::PerPair` for `PerBox`; `Fmm::reference_output` for the output pass.
- `tetraleaf-octree` and `tetraleaf-plan` for the octant and offset order of the tables.
- The single-translation prediction of Phase 1 (design §7) for the C3.2 gate.
