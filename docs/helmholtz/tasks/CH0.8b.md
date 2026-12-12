# CH0.8b S8: workload census, final pass

Started 2026-12-12 on `tbetcke/h-ch0-8b` (the Mac lane, item 23 of the priority list). Roadmap: "CH0.8b
S8: workload census, final pass. *Done when:* the first pass repeated with the calibrated p of CH3.3
(`DegreeRule::CALIBRATED`, not S7's p, on the low-frequency levels; amended at H3.G, proposal §7) and S6's
constants, counting the exponential M2L's waves buffer and the raised stores of its levels below 10⁻⁶
(amended at H6.G, proposal §7); its numbers replace §7's. *Needs:* CH0.8a, CH0.6, CH0.7, D1." Proposal:
§10 CH0.8; §3.5 (degrees), §3.6 (the form's rule, S6's constants), §3.7 (leaves), §5.3 (the exponential
M2L), §5.4 (signatures), §6.6 (the replicated top), §6.7 (grids), §7 (the model this replaces), §9.1
(W1–W4), D1, D11, D12.

## Goal

Count, per level of W1–W4 over D1's kD and ε, what the Helmholtz FMM as built today does under its
defaults (degrees, M2L per level and class, stores, scratch, tables, work), and give the numbers that
replace §7's first-pass model.

## Acceptance (proposal §10, verbatim)

> trees of W1–W4 over the kD sweep from `tetraleaf-octree` with a prototype maximum leaf width (c_leaf
> from 0.25 to 2) and the points-per-leaf rule. Per level: occupied boxes; U, V (by distance class), W
> and X list sizes; p_l (formula and S7); regime and per-class choice (S6's bound); the memory model of
> Section 7 (multipoles, locals, signatures, tables, replicated top per rank and per node) and an
> operation count per operator. Outputs: c_leaf (D11); confirmation that no leaf is high frequency; the
> numbers that replace Section 7's; batch sizes for S5 and S9. No FMM is run

Dependency column: "CH0.6 and CH0.7 for the final pass". The roadmap's *Done when* (above) replaces S7's
p by `DegreeRule::CALIBRATED` (H3.G) and adds the waves buffer and the raised stores (H6.G).

## How the final pass differs from the first, and why

The first pass (CH0.8a, `spikes/census/SPIKE_REPORT.md`) modelled a library that did not exist yet: the
formula p, the bound with C_T = 2 and θ = 1, a prototype leaf width, Rotation on every L level. Since
then the library has built every piece the model stood in for, with decisions that the model would have
to copy: the calibrated degree rule (`DegreeRule::CALIBRATED`, CH3.3 to CH5.4b2), the leaf rule
(`DEFAULT_C_LEAF` = 4 and leaves at k a ≥ 2.8, D11 as amended at CH4.3e), `HelmholtzM2l::Auto` with D8's
waves and the raised degrees p_w below 10⁻⁶ (CH6.1g, CH6.1h, CH6.2h), the diagonal form's classes by S6's
constants (C_T = 0.23 interpolated, θ = 1/2, `DiagonalTolerance::Level`) and its time rule, the node
budgets, the empty-box rule. A model re-deriving all of that would be a second implementation of the
builder, and wrong wherever it drifted.

So the final pass **drives the library's builder**: each (workload, kD, ε) is built by
`HelmholtzFmmBuilder` under its defaults and **never evaluated** ("No FMM is run": no charges, no
evaluation; the build's tables and stores are made, which is what the memory columns count). Everything
below is read from the built `HelmholtzFmm` and its operator, which are the library's own records of its
choices: `degrees`, `regimes`, `leaves_by_level`, `level_counts` (CHA.7d1), `level_memory` (CH8.1a),
`level_costs` (CHA.7d2/7d3), the operator's `level_work`, `diagonal_signature_values`,
`plane_wave_buffer_bytes`, `table_store_bytes` and the table builds' sizes. The first pass's own
counting (`Census::of_plan`) runs on the library's plan for what the library does not count (V pairs by
distance and reflection class, U, W and X entries with and without empty boxes, the masks).

The p_l "formula and S7" columns of the acceptance become "formula and calibrated" (H3.G's amendment):
the formula of §3.5 from the first pass's `model::degree` beside the library's degree per level.

## Read first

- `spikes/census/` (the first pass: `src/census.rs`, `src/model.rs`, `examples/census.rs`, the report).
- `tetraleaf-exec/src/helmholtz/fmm.rs` (`HelmholtzFmm`'s accessors, `LevelMemory`), `fmm/build.rs`,
  `cost/helmholtz.rs` (`LevelWork`, `LevelM2l`, `HelmholtzCosts`), `operator.rs` (`level_work`,
  `diagonal_signature_values`, the waves buffer), `degree.rs` (`DegreeRule::CALIBRATED`).
- Reports to cross-check against: `tetraleaf-validate/results/helmholtz-ch8-1a.md` (stores and top per
  level, W1 and W3, Kathleen), CH6.2a's waves buffer (8.9 GB on W1 at kD = 500 unbounded, 10⁻⁶), CH4.1b's
  signature scratch, CH4.3e's leaf levels.

## Changes

All in the spikes workspace (excluded from the root's and CI), no library code:
- `spikes/census/Cargo.toml`: `tetraleaf-exec` as a dependency (a workspace path crate already in the
  spike's graph through `tetraleaf-validate`; no new external crate, no pin).
- `spikes/census/src/library.rs` (new): `LibraryCensus` of one build: per level the tree (leaves,
  occupied leaves, width in λ, k a), the formula's p and the library's degree and translation degree,
  the regime, the M2L (`LevelM2l`: Rotation, Batched, Dense, PlaneWave with its waves, Diagonal with its
  share and classes), `Census::of_plan`'s lists, `LevelCounts`, `LevelMemory`, the signature scratch
  (values × converted boxes, sources and targets), the waves buffer as sized (and unbounded where asked),
  the tables' bytes, the modelled time per kind by `HelmholtzCosts` of the machine class, and §7's
  complex multiply-adds on RCR and diagonal levels (the first pass's conventions, to compare with it and
  with §7). The replicated top by the first pass's rule (Phase 5S's 4,096-box cap) per rank and per node
  at 40 (Kathleen) and 72 (locust) ranks.
- `spikes/census/examples/final_pass.rs` (new; the first pass's `census.rs` unchanged): `sweep` (one machine
  class's rows to a TSV outside the tree), `waves` (the unbounded waves buffer), `probe` (one case) and
  `report` (the Markdown, `spikes/census/results/final-*.md`).
- `spikes/census/tests/final_pass.rs` (new, its own MPI initialisation): the tests below.
- `spikes/census/SPIKE_REPORT.md`: a "Final pass" part; `spikes/README.md` if it lists the spike's commands.
- Proposal §7: only after the sign-off (question 1), with "(amended at CH0.8b)" and an Appendix A line.

Public API, tables, conventions: none changed. Laplace: not touched.

## The sweep

- Workloads (D12 as signed off): W1 at kD 10, 20, 50, 100, 200, 500, 1000; W2 at 10–500; W3 resolved at
  10, 20, 50, 100 and at 10⁶ points at 200 and 500 (the under-resolved node-budget case); W4's four
  distributions at N = 10⁵ and 10⁶, kD 1, 10, 100. Real k only, as §7 and the first pass (complex k and
  Yukawa are outside §7; the report says so).
- ε: 10⁻³, 10⁻⁴, 10⁻⁶, 10⁻⁸ (D1's range and its ends; the first pass ran 10⁻⁴, 10⁻⁶, 10⁻⁸).
- The tree: the defaults (c_leaf = 4, `default_max_points_per_leaf(ε, isa)`); W1 and W3 also at c_leaf = 1
  with 128 points per leaf, the first pass's tree, to tie the two passes together.
- One rank, the machine's threads (the counts do not depend on them); the replicated top from the counts.
- Machine classes: the defaults read `Isa` (Batched's crossover, the waves' smallest degree, the form's
  costs and time rule, the near rules, the points per leaf), so the choices per level may differ per
  class. AVX-512 and AVX2 (named by `p2p_kernel`) on Kathleen for the whole sweep; NEON on the M6 for the
  cases that fit beside the other lanes (N ≤ 10⁶: W1 to kD = 200, W2 to 100, W3 resolved to 50, W4 at 10⁵
  and 10⁶). The report states each table's class and lists the differences between classes.

## Tests that prove it

In `spikes/census/tests/final_pass.rs`, one MPI test, one rank, on the M6 (small trees, seconds):
1. **The two passes on one tree.** With the library at c_leaf = 1 and 128 points per leaf, W1 at
   kD = 50 and 100 and W3 at kD = 20: the occupied boxes, leaves and V pairs per level by `Census::of_plan`
   on the library's plan equal the first pass's census of its own tree (`octree_with_width`), exactly.
   (If the library's leaf rule or 2:1 balance differs from the prototype by design, the test states the
   difference and checks it, not a weaker equality.)
2. **The census agrees with the library's own counts.** On the same builds and on one default build:
   Σ over the classes of V pairs (occupied boxes) equals the V pairs of `level_counts` under the
   empty-box rule, P2P pairs equal, per level; the multipole and local values of `level_memory` equal
   held boxes × (p_l + 1)² × the planes of `expansions`; the degree per level equals
   `DegreeRule::CALIBRATED`'s at the level's k a and ε (a direct call), and above it only where a level
   with waves is raised below 10⁻⁶.
3. **The signature scratch.** On a build with the diagonal form (W1 at kD = 200, 10⁻⁶): each diagonal
   level's signature values equal 2 (2p + 1) N_φ (CH8.1a's identity) and its converted boxes the boxes
   with a V row of a diagonal class.
4. **§7's multiply-add counts** on an RCR level equal the first pass's `model::rcr_cost` × pairs, and on a
   diagonal level the first pass's conversion and pair counts at the library's p and N_φ (unit identities
   of the shared functions, so the two passes' columns compare like for like).
5. The first pass's tests stay passing (`tests/census.rs`, `tests/ported_workloads.rs`).

Cross-checks recorded in the report, not tests: the stores per level against CH8.1a's report on W1 at
kD = 500 (the same settings), the waves buffer unbounded against CH6.2a's 8.9 GB (its settings then), the
signature scratch against CH4.1b. A difference is explained (a default changed since) or is a finding.

## Checks

- On the M6, the spikes workspace from `spikes/`: `cargo fmt --all -- --check`, `cargo clippy -p
  tetraleaf-spike-census --all-targets -- -D warnings`, `RUST_MIN_STACK=8388608 cargo test -p
  tetraleaf-spike-census --release` (with `HWLOC_COMPONENTS=-darwin`), into `target/spikes`.
- Root: `cargo fmt --all -- --check` only (no root crate changes); `/verify` for what the branch changed
  (spikes and docs: the root's cargo checks have nothing to build; it says so).

## Machine runs

None timed (the census reads no clock; "No timed run on the M6" is kept, and no time is reported).
- Kathleen, `tools/kathleen/sync.sh`, then a `singlenode` job (`run.sbatch`, 40 threads, one rank): the
  spikes build, the `final` sweep at AVX-512 and at AVX2; the unbounded waves buffer on the headline cases
  (W1 at kD = 500 and 1000, W3 at kD = 100, 10⁻⁶ and 10⁻⁸). Memory: W1 at kD = 1000 at 10⁻⁸ is the largest
  build (CH4.4a: 21–29 GB with an evaluation), well inside a node's 192 GB. Outputs to the root's `runs/ch0-8b/`
  (never the tree, which `sync.sh` deletes), the Markdown committed to `spikes/census/results/`.
- The M6: the NEON sweep on the cases above, one case per process, nothing else of this lane running.
- What they decide: nothing by a threshold. The census measures; the numbers go to §7 on sign-off.

## How the report reads its results (stated before the runs)

- "The defaults" means the builder's every default (`HelmholtzFmmBuilder::new` with nothing set but the
  workload's points, kD and ε, and the AVX2 runs' `p2p_kernel`); the c_leaf = 1 trees name their two
  settings.
- Memory: the values of the built stores and buffers × 16 bytes (complex f64), GiB = 2³⁰ bytes; no Pss is
  measured. The waves buffer as sized under `DEFAULT_PLANE_WAVE_NODE_BUDGET` at one rank per node, and
  unbounded only where named.
- Work: two measures, never mixed in one column: §7's complex multiply-adds (RCR and diagonal levels, P2P
  in point pairs, leaf operators (p + 1)² per point) to compare with §7 and the first pass; and the cost
  model's modelled seconds per level and kind (`level_costs` × `level_counts`, the class's fitted
  constants, held-out within 4–8 % on AVX-512 and AVX2 and 13–17 % on NEON at CHA.7d3), labelled as
  modelled, not measured.
- "No leaf is high frequency" is read under D11 as amended at CH4.3e: the report lists every leaf level
  whose regime is H at each ε and class; leaves at k a ≥ 2.8 are accepted, so this is a statement, not a
  pass/fail.
- Batch sizes for S5 (CH0.5, the locust lane, which runs on the first pass's) and S9 (done): per diagonal
  level the converted boxes, 2P − 1 and N_φ; the report says whether CH0.5's range (N_φ 256–2048) still
  covers them.

## Constraints and risks

- Constraint 1: no file on Laplace's paths, `tetraleaf-plan` or any root crate changes.
- Constraint 9 (choices from global counts, never charges or a rank's share): the census reads the
  choices; the one-rank build makes them as every rank count would (the plan's lists are global).
- Risk: the library's tree differs from the prototype's at c_leaf = 1 (its leaf rule since CH3.0b and
  CH4.3e); test 1 then records the difference.
- Risk: memory on the M6 beside two other lanes; only the cases listed run there, one at a time.
- Risk: the build at kD = 1000, 10⁻⁸ (p at the top about 270): the RCR tables' f64 range check
  (`check_range`, CH2.3b) may refuse it; a refusal is recorded as the library's answer.

## Deviations

- The cost model's modelled seconds are reported at 10⁻⁶ only, decided after the M6's NEON rows: its constants
  were fitted at 10⁻⁶ (CHA.7d2, CHA.7d3; `LevelWork`'s docs say so), and extrapolated to 10⁻⁴ its Batched
  constant b q⁴ prices a V pair at p = 9 at 9.2 µs (W4 cube, 10⁶ points: 50 s of M2L on one level). The plan
  read "per level and kind" at every ε; the §7 multiply-add counts stay at every ε.
- The M6's NEON sweep ran in two bands (`--max-points 999999`, then the 10⁶-point cases under the defaults
  only, `--min-points 1000000 --defaults-only`); the first pass's tree of W3 at 10⁶ points (c_leaf = 1 at
  kD = 200 and 500, about 20 GB of stores) not on the M6.

- Test 2 first allowed a raise on levels with waves only. The sweep found seven diagonal levels at 10⁻⁸ at p = 32
  against a calibrated 29: levels the time rule took from the waves (`from_waves`), which run `plane_wave_degree` too.
  After the self-review the test holds that rule on every level, with a fifth case (W4 clusters, 10⁵ points,
  kD = 100, 10⁻⁸) that holds such a level. Every raised degree of the three sweeps follows it (532 levels).
- Test 3 is weaker than planned: N_φ is derived from the signature size, and the converted boxes are checked only as
  positive. The waves buffer, the top, the table bytes and the H-leaf lists rest on the recorded runs alone. The
  report's §2.1 says so.

## Results

The report is `spikes/census/SPIKE_REPORT.md`, Part 2. The tables are in `spikes/census/results/final-*.md`, and the
raw TSVs and the job log are in `fmm-archive/kathleen/runs/ch0-8b/` and `fmm-archive/m6/runs/ch0-8b/`. The runs:

- Kathleen job 690859 (node-c11a-018, 1 rank × 40 threads, 27 min 40 s, every step passed): AVX-512, the unbounded
  waves, then AVX2.
- The M6: NEON, in two bands.

What the census shows, in summary:

- Under the defaults, W1's far field runs the diagonal form on every level with V pairs at kD ≥ 50 and 10⁻³–10⁻⁶,
  and §7's low-frequency M2L is now P2P.
- The signatures peak at 4.89 GiB.
- The waves buffer is sized for levels whose V pairs the near rule moved to P2P: 3.1–8 GiB.
- The diagonal form's N_φ runs from 36 to 1,000, below CH0.5's 256–2048.
- The H leaf levels all sit at k a ≥ 3.38.
- The degrees and held boxes equal CH8.1a's per level.

## Pending runs

None.

## Open questions

Signed off 2026-12-12 by the user: "Q1-3 as recommended". §7 is amended (with Appendix A), CH0.5's range is now 64–1024
(roadmap, proposal §6.7 and §10), and CH8.5 stays off the list.

For the PR, recommendations first (the report's §2.11):

1. Replace proposal §7's tables with the report's §2.2: the defaults, AVX-512, one rank. The H3, H4 and H6
   paragraphs stay as measurements, with a sentence on CH6.2a's forced setting, "(amended at CH0.8b)", and an
   Appendix A line. Alternative: keep §7 with a pointer.
2. Amend CH0.5's roadmap line from N_φ = 256–2048 to 64–1024. Alternative: keep the range.
3. Add CH8.5 off the list: the waves buffer and tables only for levels with V pairs after the near rules, with Pss
   measured before and after. Alternative: on the list in the Kathleen lane before CH8.2.
