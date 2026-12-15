//! The Helmholtz FMM against the sampled direct sum on the reference workloads
//! (Helmholtz CH3.1c; docs/design/helmholtz-fmm-proposal.md §9.1 and §10, CH3.1). Prints
//! Markdown on stdout.
//!
//! One case per kD and ε: the workload's points as sources and targets, the degrees of
//! S7's closed form at ε (or named, the same on every level), real or complex charges,
//! m vectors, gradients, against `tetraleaf_ref::helmholtz::p2p::direct_sum` in f64 at the
//! sampled targets (1,000 by default). Each case runs at every thread count of
//! `--threads`, and each row prints the tree, the degrees, the build and evaluation times
//! (slowest rank), the relative ℓ2 errors of φ and ∇φ over all vectors, and the
//! rank-invariant checksum of the whole output: equal checksums across thread counts and
//! rank counts show the run deterministic (`tetraleaf_validate::helmholtz_accuracy`).
//!
//! Options (each value may be a comma-separated list where marked):
//!
//! - `--workload w`: `w1` (default), `w1:<n>` (W1's sphere at n points, for Yukawa: Helmholtz
//!   CH2.1b), `w2`, `w2:<n>` and `w2:<n>x<r>` (W2's sphere at n points, the cap at 10 or r times
//!   the density, for Yukawa: Helmholtz CH2.3d2), `w3` (ten points per wavelength), `w3:<n>`,
//!   `w4-<cube|sphere|plummer|clusters>:<n>` (`Workload::from_name`);
//! - `--kd x,…`: Re kD (default 10); `--kim y,…`: Im kD (default 0; a list since Helmholtz
//!   CH2.2a, each kD with each Im kD in turn, for a Yukawa sweep `--kd 0 --kim κ,…`);
//! - `--eps e,…`: the tolerances (default 1e-3); `--degree p` names p on every level
//!   in place of a tolerance (levels 0 and 1 hold expansions nothing reads);
//! - `--charges real|complex` (default complex), `--vectors m` (default 1),
//!   `--samples n` (default 1000), `--no-gradients`;
//! - `--density random|planewave|constant` (Helmholtz CH4.3a, `Case::density`): §9.1's random
//!   charges (the default), the trace of a plane wave (complex charges only) or a constant;
//!   named in a line under the machine's;
//! - `--sources charges|dipoles|both` (Helmholtz CH9.0b2, `Case::sources`; default `charges`):
//!   point charges, point dipoles, or a charge and a dipole at every point (one vector), the
//!   moments' kind `--charges`'; `--moments random|normal` (`Case::moments`; default `random`):
//!   random moments, or μ r̂ with μ the density's charges (the double layer of `--density`);
//!   named in a line "Sources:" under the density's where not charges;
//! - `--threads t,…` (default 1), `--oracle-threads t` (default the largest of
//!   `--threads`);
//! - `--rule calibrated|ch3-3|ch4-3c2|ch4-3c3|ch4-8b|ch2-3d1|ch5-1b|s7` (default `calibrated`, Helmholtz CH3.3): with `s7`, a
//!   tolerance gives S7's closed form (`s7_degree`) per level in place of the default rule,
//!   through one run at degree 1 for the levels' circumradii (the times before CH3.3's rule);
//!   with `ch3-3` (Helmholtz CH4.3c2) the tolerance stays one, under CH3.3's rule
//!   (`DegreeRule::CH3_3` through `HelmholtzFmmBuilder::degree_rule`, `Case::degree_rule`), so
//!   every rule that reads ε (the exponential M2L's precision and raise, the diagonal form's
//!   classes) runs as under the default, at CH3.3's degrees (the errors and times before the
//!   refit); `ch4-3c2` (Helmholtz CH4.3c3) the same under CH4.3c2's rule (`DegreeRule::CH4_3C2`,
//!   the default before CH4.3c3's refit); `ch4-3c3` (Helmholtz CH4.8b) under CH4.3c3's rule
//!   (`DegreeRule::CH4_3C3`, the default before CH4.8b's margin); `ch2-3d1` (Helmholtz CH2.3d1)
//!   under CH2.3d1's rule (`DegreeRule::CH2_3D1`: its Yukawa term, c₂ = 0.15; real and complex k
//!   as the default; the default's term since Helmholtz CH2.3d2 has c₂ = 0.10); `ch4-8b` (Helmholtz CH2.3d2) under
//!   CH4.8b's rule (`DegreeRule::CH4_8B`, the default before CH2.3d2: Yukawa on the plateau, real
//!   and complex k as the default); `ch5-1b` (Helmholtz CH5.4b2) under CH5.1b's rule
//!   (`DegreeRule::CH5_1B`, the default before CH5.4b2: complex k at `CH5_1B_COMPLEX`'s tolerance;
//!   superseded, kept for the earlier reports: Helmholtz CHA.5a);
//! - `--p2p auto|reference|<isa>,…` (default `auto`): the P2P kernels (Helmholtz CH3.4c),
//!   each case run with each in turn; an ISA this machine lacks is refused before MPI
//!   starts. The kernel also chooses P2M and L2P (Helmholtz CH4.9a2b, CH4.9b2): the batched
//!   kernels under every ISA, the reference's per-point calls under `reference`.
//! - `--leaves kernel|reference` (Helmholtz CH4.9a2b, `HelmholtzFmmBuilder::reference_leaves`;
//!   default `kernel`, the library's): with `reference` P2M and L2P by the reference's per-point
//!   calls whatever the P2P kernel (since CH4.9b2 both; P2M alone before); the column "P2P" ends
//!   with `/ref-leaves` where an ISA's P2P ran with the reference's leaves (`/ref-p2m` before
//!   CH4.9b2).
//! - `--m2l rotation|dense|classes|batched|batched-fused,…` (default `rotation`, Helmholtz
//!   CH3.2a, CH3.2b, CH3.2c; `batched-fused` the batched M2L in the fused mode): the M2L,
//!   each case run with each in turn (and each P2P kernel);
//!   `--dense-budget MB` the dense, class or batched tables' bytes per rank (default
//!   1024 MiB); `--dense-node-budget MB|max` their bytes per node (default the library's 8 GiB,
//!   `max` none; Helmholtz CH8.0b) and `--node-tables rank|node|auto` where they live (default `rank`,
//!   the harness's own so that the earlier reports' runs repeat; `auto` the library's default since
//!   Helmholtz CH8.0d, `node` where a node holds more than one rank, else `rank`; `node` one copy
//!   per node of these tables and, since Helmholtz CH8.0c1, of the diagonal form's, the column
//!   "M2L" then ending `/node <MB>` with the largest rank's bytes of them). The column "M2L" names the levels with tables and their MB, then
//!   `; diagonal tables <MB> MB` (and `/node <MB>`) where the diagonal form holds tables.
//!   `--diagonal-budget MB|max` (Helmholtz CH8.0c1): the diagonal form's scratch per node (default the
//!   library's 8 GiB; `max` none), each rank's share over the ranks per node, the conversions counted
//!   once per node under `--node-tables node`. `--signatures rank|node` (Helmholtz CH8.0c2a): under
//!   `--node-tables node` the diagonal form's source signatures once per node (`node`, the library's)
//!   or per rank (`rank`, a measurement setting); the column "M2L" then ends `; signatures/node <MB>
//!   MB/rank <MB>`, the node's buffer and the largest rank's segment, and the table "Diagonal M2L"
//!   (`--levels`) a column "barriers s". `--diagonal-fill leader|node` (Helmholtz CH8.0c2b): under
//!   `--node-tables node` the diagonal form's tables built by every rank of the node a share (`node`,
//!   the library's) or by the node's leader alone (`leader`, a measurement setting); the table "Build"'s
//!   column "diagonal tables" is the slowest rank's wall time either way, and the table "Diagonal M2L"'s
//!   "transfer build s" and "conversions build s" the largest rank's build on the level: its share
//!   under `node`, the whole level's under `leader`. Also (Helmholtz
//!   CH3.2d) `auto`, the rule per level at the rule's crossover, `auto:<d>` at the crossover
//!   d, and `sweep`: Auto at every crossover that chooses differently, from Batched on every
//!   level that fits (crossover ∞) down to Rotation on every level (one below the smallest
//!   p_l), the crossovers after the first from its degrees; the column names the crossover
//!   (`auto ≤ d`). Also (Helmholtz CH6.2h) `auto-pw`, Auto with the exponential M2L from the
//!   rule's smallest degree (`HelmholtzFmmBuilder::auto_plane_wave`), and `auto-pw:<e>` from
//!   degree e, each at each split of `--split`; the column `auto ≤ d, pw ≥ e: …`; `auto`
//!   names the setting off whatever the library's default. On Yukawa `auto` is so Helmholtz
//!   CH2.1d3a's rule (Batched or Rotation), and `auto-pw` Auto with its waves by the cost model of
//!   Helmholtz CH2.1d3b, the library's default since, which reads no smallest degree. Also (Helmholtz CH6.1e) `planewave`, the exponential M2L with each level's
//!   quadrature by the rule, `planewave:<1|2|3>`, that iprec on every level whose κ_l = k w_l
//!   lies in the quadrature's tables, and `planewave-scan`: Rotation, then each such level
//!   ≥ 2 at iprec 1, 2 and 3 alone, the other levels Rotation; the column names the levels
//!   with waves and their precisions (`planewave 3:i2`). Also (Helmholtz CH6.2e)
//!   `planewave-scan:<1|2|3>`, the scan at that precision alone.
//! - `--reach r,…` (Helmholtz CH6.2e): the lateral reach of the quadratures' α counts in box
//!   widths (`corner`, the default, the library's 4√2), each exponential-M2L run (the scan's
//!   included) at each reach in turn; the column "M2L" of a row at another reach ends with
//!   `ρ r`.
//! - `--split auto|parents|children,…` (Helmholtz CH6.2f): how merge and shift splits over
//!   the threads (`auto`, the default, the library's), each exponential-M2L run (the scan's
//!   at the first) at each split in turn; the column "M2L" of a row at another split ends
//!   with `/parents` or `/children`. No bit depends on it.
//! - `--raise rule|level|leaves|m2l,…` (Helmholtz CH6.1h, `PlaneWaveRaise`): which operators
//!   of a level the rule raises below 10⁻⁶ run at the raised degree (`rule`, the default, the
//!   library's: `m2l` at 10⁻⁷ ≤ ε < 10⁻⁶, `leaves` below; `level`: every one; `leaves`: all
//!   but the level's translations to and from its parent; `m2l`: the M2L alone), each
//!   exponential-M2L run (the scan's at the first; Auto's with waves too) at each in turn,
//!   inside `--split`'s loop; the column "M2L" of a row ends with `/level`, `/leaves` or
//!   `/m2l` where named.
//! - `--empty-boxes on|off,…` (Helmholtz CH4.0d1, `HelmholtzFmmBuilder::empty_boxes`): whether
//!   the plan leaves out the work of the boxes whose subtree holds no target or no source
//!   point (`on`, the default, the library's), every run at each in turn (the outermost of
//!   the run loops); the column "M2L" of a row with the rule off ends with `/full`. A last
//!   table has a row per run with what the rule left out (`Row::left_out`, summed over the
//!   ranks) and the multipoles the ranks read from other ranks (`Row::remote_multipoles`).
//! - `--near-v off|cost|n|inf,…` (Helmholtz CH4.0d2, `HelmholtzFmmBuilder::near_v`): the V
//!   pairs between leaves with n_s n_t below n become near pairs (`off`, the default, the
//!   library's; `cost` the cost model's crossover per level; `inf` every V pair between
//!   leaves), every run at each in turn, inside
//!   `--empty-boxes`' loop; the column "M2L" of a row with the rule on ends with `/v<n>`. A
//!   last table "Near pairs" has a row per run with the V pairs offered and converted
//!   (`Row::v_near`), the V pairs that ran, the multipoles read from other ranks, the source
//!   points sent and received (`Row::source_points`), the P2P's seconds and near
//!   interactions with its thread-nanoseconds per interaction, the M2L's seconds and the
//!   evaluation; with `--levels` also a row per level with P2P. Its last two columns
//!   (Helmholtz CH4.3b2b) give per level the V rule's crossover before the plan and after it
//!   (`Row::v_crossovers`), and on the run's row whether the plan was built again.
//! - `--v-after-plan off|taken|all,…` (Helmholtz CH4.3b2b, `HelmholtzFmmBuilder::v_after_plan`):
//!   whether the cost model's V crossovers are decided again after the plan (`off`, the
//!   default, the library's; `taken` on the levels the time rule took from the waves; `all`
//!   also on those that keep them), each run with `--near-v cost` at each in turn (`taken` only
//!   with `--diagonal auto`, where a level can be taken), inside `--near-v`'s loop; the column
//!   "M2L" ends with `/vafter` or `/vafterall`. The build's part "replan" is the second plan.
//!   `raised` (Helmholtz CH4.3b2d) on the levels that keep their waves at a raised degree
//!   alone, the column ending `/vafterraised`.
//! - `--v-raised pair|box,…` (Helmholtz CH4.3b2d, `HelmholtzFmmBuilder::v_raised_price`): how
//!   the cost model's V rule prices a pair before the plan on a level whose waves are raised
//!   (`pair` the waves' per-pair constant, `box` their cost per box over the pairs per leaf
//!   counted before the plan), each run with `--near-v cost` at each in turn, outside
//!   `--v-after-plan`'s loop (unnamed, the library's); the column "M2L" of a row with the cost
//!   model's V rule priced per box ends with `/vbox`. The last column of "Near pairs" gives per
//!   level the leaves and V entries counted before the plan (`Row::raised_v_shapes`).
//! - `--near-costs machine|complex,…` (Helmholtz CH2.1d3c1, `HelmholtzFmmBuilder::{v_costs,
//!   wx_costs}`): the near rules' constants, `machine` the machine class's for k's kind (the
//!   default, the library's: Yukawa's own on Yukawa), `complex` the complex path's of the machine
//!   class the builder reads (`v_costs`, `wx_costs` of the resolved P2P kernel's ISA, the scalar one
//!   for the reference) named, for Yukawa's comparison; each run at each in turn, innermost beside
//!   `--pruning`; the column "M2L" of a row with named constants ends with
//!   `/nearcx`.
//! - `--yukawa-v before|chosen,…` (Helmholtz CH2.1d3c2, `HelmholtzFmmBuilder::yukawa_v_price`): how the
//!   cost model's V rule prices Yukawa's levels under Auto, `before` by the cheapest M2L Auto may run
//!   (the library's default until the sign-off), `chosen` by the M2L the operator runs on the first
//!   plan's V lists with a second plan where that changes a price; each `--near-v cost` run at each in
//!   turn, innermost; the column "M2L" of a `chosen` row ends with `/vchosen` (`/vchosen2` where it
//!   built the second plan).
//! - `--leaf-size auto|n,…` and `--c-leaf auto|c,…` (Helmholtz CH4.0d3,
//!   `HelmholtzFmmBuilder::{max_points_per_leaf, c_leaf}`): the octree's points per leaf and
//!   the maximum leaf width in wavelengths (`auto`, the default, the library's), every run at
//!   each pair in turn (outside `--empty-boxes`' loop: each a new tree); where one is named
//!   the column "M2L" of a row ends with `/n<size>` or `/c<c>`. A last table "Leaves" has a
//!   row per run with the leaf size and c_leaf as built, the leaves and those holding a
//!   point (also per level, `occupied/leaves`), the points per occupied leaf, the largest
//!   degree, the P2P's seconds and share of the evaluation, the M2L's seconds, the P2L's,
//!   the M2P's and the other kinds' seconds (`Row::kind_seconds`), the X and W entries
//!   (`Row::far_leaf_entries`), the bound
//!   on the P2P's phase Re(k) r (`Row::phase_bound`, CH3.4b's contract range 22 c_leaf
//!   without V pairs made near) and over c_leaf, the build, the evaluation and the errors.
//! - `--near-wx off|cost|n|inf,…` (Helmholtz CH4.0d3, `HelmholtzFmmBuilder::near_wx`): the W
//!   pairs whose finer leaf holds fewer than n source points and the X pairs whose finer leaf
//!   holds fewer than n target points become near pairs (`off`, the default, the library's;
//!   `cost` the cost model's crossovers per level; `inf` every one), every run at each in
//!   turn, inside `--near-v`'s loop; the column "M2L" of a row with the rule on ends with
//!   `/wx<n>`. A last table "Leaf operators" has a row per run with the P2P's, P2L's and
//!   M2P's seconds, point interactions (`Row::far_interactions`) and thread-nanoseconds per
//!   interaction, the W and X pairs offered and converted (`Row::wx_near`) and the
//!   evaluation; with `--levels` also a row per level with that work and its degree.
//! - `--term on|off,…` (Helmholtz CH4.0, `HelmholtzFmmBuilder::batched_term`): whether Auto
//!   reads the levels' V lists (`on`, the default, the library's), each Auto run (`auto`,
//!   `auto:<d>`, `sweep`, `auto-pw`) at each in turn; the column "M2L" of a row with the term
//!   off ends with `/no-term`.
//! - `--block auto|w,…` (Helmholtz CH4.0, `HelmholtzFmmBuilder::m2l_block_targets`): the
//!   width of Batched's blocks (`auto`, the default, the library's split by the threads),
//!   each Batched and Auto run at each in turn, inside `--term`'s loop; the column "M2L" of a
//!   row at a named width ends with `/wN`. No bit depends on it.
//! - `--plane-wave-budget MB|whole` (Helmholtz CH6.2a): the exponential M2L's waves buffer
//!   per node (default the library's, `DEFAULT_PLANE_WAVE_NODE_BUDGET`; `whole` a whole
//!   level). The column "M2L" of an exponential-M2L row gives rank 0's waves buffer, its
//!   chunks and level calls and the waves computed (box × frame × vector), and the run ends
//!   with rank 0's peak resident size (Linux).
//!
//! - `--levels` (Helmholtz CH6.2b): after the table, a second one with a row per run and
//!   level with V pairs: the level's degree, the M2L that ran there (`rotation`, `dense`,
//!   `classes`, `batched`, `batched-fused` or `planewave iq`), its V pairs summed over the
//!   ranks, the M2L level calls' seconds (the slowest rank's, `Row::m2l_seconds`) and
//!   nanoseconds per pair, and (Helmholtz CH6.2d) where merge and shift ran its two passes'
//!   seconds, the waves and merge and shift (each the slowest rank's,
//!   `Row::plane_wave_seconds`), and (Helmholtz CH6.2e) the level's waves per direction
//!   Σₖ Nₖ (`Row::plane_wave_waves`; `–` without waves), and (Helmholtz CH6.2f) merge and
//!   shift's thread-seconds, busy, shifts, children and conversions (`Row::plane_wave_parts`),
//!   with the threads it kept busy (busy over merge and shift's seconds), and (Helmholtz
//!   CH4.0) the level's boxes (`Row::v_targets`), m̂, the estimate of Batched's columns per
//!   table read that Auto's term reads (`Row::batched_columns`), Batched's (block, offset)
//!   visits at blocks of 64 summed over the ranks (`Row::block_visits`) and the V pairs over
//!   them, the exact columns per read on one rank, and (Helmholtz CH4.0e) whether the
//!   level's rotation blocks are stored or formed per V pair (`Row::m2l_blocks_stored`),
//!   and (Helmholtz CH2.1d2b) on a level with waves the tolerance its precision and resolving
//!   degree read (`Row::plane_wave_tolerances`: on Yukawa the degree rule's term's, else ε;
//!   `–` without waves); then a row `Σ` with the levels' seconds summed and the evaluation's (with several
//!   evaluations also the first's).
//!   Then (Helmholtz CH4.1b) a table "Diagonal-form scratch", a row per run and level with V
//!   pairs: the diagonal form's scratch as if every V pair of the level ran it
//!   (`Row::signature_scratch`, `tetraleaf_tables::helmholtz::diagonal::scratch_shape` at the
//!   level's degree and the run's threads under 8 GiB per node over the ranks per node): the
//!   most targets with a V row and V sources on one rank, the budget, the most MiB of a
//!   rank's source signatures and whole scratch, the fewest targets per chunk, the most
//!   chunks, and the ranks over the budget.
//!   Then (Helmholtz CH4.9a1) a table "Translations and leaf expansions", a row per run and
//!   level with work of P2M, M2M, L2L or L2P: each kind's seconds (`Row::kind_seconds`, the
//!   slowest rank's; M2M and L2L each into the level's boxes, M2M from their children and L2L
//!   from their parents), the level's degree, boxes, M2L and its seconds.
//! - `--block-budget MB` (Helmholtz CH4.0e): the bytes of the M2L's stored rotation blocks
//!   per rank (default the library's, 512 MiB); the levels that do not fit, coarsest first,
//!   form their blocks per V pair. No bit depends on it.
//! - `--rcr-split auto|boxes|pairs,…` (Helmholtz CH4.0i, `HelmholtzFmmBuilder::rcr_split`):
//!   how the Rotation M2L's level calls split over the threads (`auto`, the default, the
//!   library's), the outermost loop of the runs; the column "M2L" of a row with a named split
//!   ends with `/rcr-boxes` or `/rcr-pairs`, and `--levels`' column "ran" says `rotation by
//!   pairs` where a level call ran by pairs. No bit depends on it.
//! - `--diagonal off|rule|auto|<ε>,…` (Helmholtz CH4.2b2, `HelmholtzFmmBuilder::diagonal`): the
//!   diagonal M2L on the levels whose M2L is RCR's (`off`, the default here, the library's
//!   until Helmholtz CH4.3b2c, whose default is `auto`; `rule` at the FMM's tolerance; `auto` the time rule, Helmholtz CH4.3b1, which may
//!   also take Auto's levels with waves; `<ε>` at a named tolerance), outside
//!   `--rcr-split`'s loop; the column "M2L" of a row with it lists its levels and classes
//!   (`; diagonal 2:34,3:20`) and ends with `/diag` or `/diag<ε>`, and `--levels`' column
//!   "ran" says `diagonal c/34` on a level that took c classes. With `--levels` a table
//!   "Diagonal M2L" has a row per run and level with the diagonal form: the classes, the V
//!   pairs on each form, the level's M2L seconds and ns per pair, the S → F pass's and the
//!   targets' pass's seconds (the slowest rank's), the thread-seconds of S → F, the pairs,
//!   F → R and the RCR pairs (`Row::diagonal_seconds`), the conversions of each kind, the
//!   conversions' rate per thread (2 × the multiply-adds of every conversion over their
//!   thread-seconds, GF/s; on one rank only, `–` on several), and the build of the level's transfer functions and conversions.
//!   A Rotation row with the diagonal form has a "÷ Rotation" against the Rotation row
//!   without it. A table "Time rule" (Helmholtz CH4.3b1, `Row::diagonal_model`) before it has a
//!   row per run with the form and level with V pairs: k a, the bound's classes, the classes
//!   taken, the M2L that ran and its seconds, and the time rule's model of the level by the
//!   form, by RCR and by the waves (seconds over ranks × threads) with its choice. A table
//!   "Yukawa's waves" (Helmholtz CH2.1d3b, `Row::yukawa_waves`) has a row per run and candidate
//!   level of Auto on Yukawa: the degrees, the wave count, the V pairs, the cost model's waves and
//!   other M2L (seconds over ranks × threads), its choice, the M2L that ran and its seconds.
//! - `--diagonal-build direct|interpolated,…` (Helmholtz CH4.2c2,
//!   `HelmholtzFmmBuilder::diagonal_build`): the diagonal M2L's transfer functions per sample
//!   (`direct`, the harness's default, so that CH4.2b2's runs repeat) or interpolated in ŝ · t̂
//!   (`interpolated`, the rule at C_T = 0.23; the library's default since CH4.2c2's sign-off),
//!   each `--diagonal` run other than `off` with each build in turn; the column "M2L" ends
//!   with `/interp` for the interpolated build.
//! - `--phi-step product|rustfft,…` (Helmholtz CH4.6a2, `HelmholtzFmmBuilder::phi_step`): the φ
//!   step of the diagonal form's conversions, the product (the default, the library's) or
//!   rustfft (only in a build with this crate's feature `rustfft`; refused before MPI starts
//!   otherwise), each `--diagonal` run other than `off` with each in turn, inside
//!   `--diagonal-build`'s loop; the column "M2L" ends with `/rustfft` for it, a line "φ step:"
//!   under the machine's names rustfft's version and the CPU features it dispatches on (rank
//!   0's; the build agrees them over the ranks), and `--levels`' table "Diagonal M2L" has a
//!   column "φ" with the step each level ran (`Row::phi_steps`: the product where the ranks'
//!   rustfft builds differ).
//! - `--diagonal-costs machine|form|rcr,…` (Helmholtz CH4.3b2a,
//!   `HelmholtzFmmBuilder::diagonal_costs`): the time rule's costs, the machine class's
//!   (`machine`, the default), or costs that force one option on every level the rule reaches
//!   where a class passes (`form`: the diagonal form, `helmholtz_accuracy::FORM_COSTS`; `rcr`:
//!   RCR, `RCR_COSTS`), each `--diagonal auto` run with each in turn; the column "M2L" ends
//!   `/diagauto:form` or `/diagauto:rcr` for them. With `auto` under the defaults the levels the
//!   rule takes from the waves keep their resolving degree, so the three time the options at
//!   matched accuracy.
//! - `--evaluations n` (default 1; Helmholtz CH6.2b): n evaluations of each build; the
//!   row's evaluation time, errors, checksum and M2L times are the last one's (the first
//!   touches the buffers, which on a large exponential M2L's waves costs seconds).
//! - `--pruning off|default|θ,…` (Helmholtz CH2.3c, `HelmholtzFmmBuilder::pruning`): the pruning
//!   of the coarse levels of Yukawa and complex k (`off`, the default here, as before CH2.3c;
//!   `default` the library's; θ a threshold θ_D, finite and positive), each run at each in turn,
//!   the innermost of the setting loops; the column "M2L" of a row with a threshold ends with
//!   `/prune θ:n`, θ_D and the levels pruned (0 for real k; complex k pruned since Helmholtz
//!   CH5.1a). With `--pruning` named, a table
//!   "Pruning" has a row per run: θ_D, the coarsest occupied leaf level (from `Row::leaves_by_level`),
//!   the levels pruned, the multipoles read from other ranks and those on pruned levels
//!   (`Row::remote_multipoles_by_level`: the zeros the exchanges still move) with their share,
//!   the pruned levels' RCR tables (their translations: no M2L table there) in MB and
//!   thread-seconds against every level's, the build, the evaluation, the errors and the
//!   checksum.
//!
//! The last column, "÷ Rotation", is the row's error of φ and of ∇φ over the case's
//! Rotation row at the same P2P kernel and threads, where one ran before it.
//!
//! A last table "Build" (Helmholtz CH4.0h) has a row per run with the build's seconds and
//! its parts (`Row::build_parts`, in the order of `BUILD_PARTS`, each the slowest rank's;
//! the operator's tables by part within "operator"), the evaluation and the checksum, then the parts
//! added since (the work-weighted cut's "cut", Helmholtz CHA.7e2).
//!
//! `--node-memory ms` (Helmholtz CH8.0d; Linux, `Case::node_memory`): every rank samples its
//! proportional set size (`Pss`) every ms milliseconds from before the build to after the last
//! evaluation, and the node's first rank also the node's used memory (`/proc/meminfo`); a table
//! "Node memory" then has a row per run: the nodes, the ranks of the node reported (the one whose
//! sum grew the most), the samples of its sum, the node's `Pss` summed over its ranks (shared
//! pages counted once) before, at its peak and at the end, the growths over before, the ranks'
//! `VmHWM` summed (a shared page once per rank that read it), the node's used memory's growths
//! (peak and end), and rank 0's shared file mappings at the end (the directory with the most
//! bytes: the windows' backing store). The sampler slows the ranks a little: time without it.
//!
//! `--work` (Helmholtz CHA.7d1; docs/design/scale-out.md §6.1, `Row::rank_work`, `Row::work_fit`):
//! a table "Work per level and kind", a row per run, level and kind with work or a level-call
//! time: the level's degree and M2L, the count summed over the ranks (`HelmholtzFmm::level_counts`,
//! M2L in V pairs, its boxes with a V row beside), the last evaluation's level-call seconds summed
//! over the ranks (`HelmholtzFmm::kind_timings`), the per-run constant (the seconds over the count,
//! ns per unit) and, for M2L, the diagonal form's barriers summed over the ranks (within the
//! seconds); then a table "Work model", a row per run: the ranks' measured compute (their
//! level-call seconds summed) max, min and mean, its max over mean, and with M2L per V pair and per
//! box with a V row the per-run fit's largest deviation from a rank's compute and its modelled max
//! over mean. Time it at one thread per rank (scale-out.md §6.1). Since Helmholtz CHA.7d2 also the
//! cost model with the machine class's fixed constants (`Row::work_costs`, `Row::work_model`):
//! "Work per level and kind" gains each (level, kind)'s constant of the model and its seconds
//! summed over the ranks, "Work model" the largest rank's compute net of the diagonal form's
//! barriers, its max over mean, the model's largest deviation from a rank's net compute, the model
//! over the measured summed over the ranks and the model's max over mean; a table "Work model per
//! rank" has per rank the net compute, the model's, the barriers and per kind the model's seconds
//! over the measured. Since Helmholtz CHA.7e2 "Work model" ends with the cut: `off`, `on` (the
//! work-weighted cut ran and kept the cut by points) or `recut` (it moved blocks). Since Helmholtz
//! CH8.2 "Work model" then has the largest rank's modelled seconds of the rows no block holds (the
//! `Global` boxes', `RankWork::modelled_rest`), the spread over the ranks of those and M2L's per-call
//! terms together (`RankWork::per_call`), the largest per-call seconds, the largest modelled compute
//! and the routing; "Work model per rank" ends with the rank's `Global` and per-call seconds.
//!
//! `--work-cut off|on` (Helmholtz CHA.7e2, `Case::work_cut`, `HelmholtzFmmBuilder::work_cut`): the
//! work-weighted cut, off by default (the library's); the build's part "cut" (last of the build
//! table's parts) is its time.
//!
//! `--top-bytes off|default|node:MiB` (Helmholtz CH8.1b, `Case::top_bytes`,
//! `HelmholtzFmmBuilder::top_bytes`): the replicated top's byte cap, `off` (no byte cap, the top
//! before CH8.1b) by default, `default` the library's (1 GiB per node; 4 GiB from Helmholtz CH8.2 to CH8.9), `node:MiB` that many MiB of
//! all-gather buffers per node.
//!
//! `--routing direct|tree|tree<F>` (Helmholtz CH8.2, `Case::routing`,
//! `HelmholtzFmmBuilder::multipole_routing`): the multipole exchange's routing, the library's (the
//! forwarding tree with its default fan-out) unless named; `tree<F>` the tree with fan-out F. The
//! tables "Work model" and "Top and stores per rank and node" end with it.
//!
//! `--multipole-buffers per-level|shared|default` (Helmholtz CH8.8, `Case::multipole_buffers`,
//! `HelmholtzFmmBuilder::multipole_buffers`): where the multipole exchange keeps its buffers,
//! `per-level` (every level's, `Case::new`'s) unless named, `shared` one level's at a time, `default`
//! the library's (`shared` since CH8.8). "Top and stores per rank and node" ends with the values its
//! buffers hold (MiB, `RankMemory::held`, measured) of the largest rank and the largest node, and the
//! setting.
//!
//! `--global-assignment shared|assigned|default` (Helmholtz CH8.6b, `Case::global_assignment`,
//! `HelmholtzFmmBuilder::global_assignment`): where the shared ancestors' locals are formed, `shared`
//! (every sharer, `Case::new`'s) unless named, `default` the library's. The table "Work model" ends
//! with the assignment as built, the boxes left to another rank and the locals copied per evaluation,
//! summed over the ranks (`Row::global`); "Work model per rank"'s `global modelled s` counts the rows
//! the rank keeps, so under `assigned` the assigned ones.
//!
//! `--dipole-prices measured|charges|default` (Helmholtz CH9.0c2b, `Case::dipole_prices`,
//! `HelmholtzFmmBuilder::dipole_prices`): how the near rules and the cost model price dipole sources,
//! `charges` (every source point as one charge, `Case::new`'s and the library's) unless named,
//! `measured` the machine class's ratios, `default` the library's. Nothing changes with charges alone.
//!
//! `--top` (Helmholtz CH8.1a; `Row::rank_memory`, `HelmholtzFmm::level_memory`; proposal §6.6): a
//! table "Top and stores per level", a row per run and level, in MiB of f64: a multipole's values,
//! the most boxes a rank holds, the replicated top's boxes and its all-gather buffer (the same on
//! every rank), the largest rank's slots the gather writes, multipole and local stores and
//! multipoles received per evaluation (the multipole exchange's, the reduction's and the top's
//! slots), the largest node's stores (summed over its ranks), and on a level with the diagonal form
//! a source signature's values over a multipole's and the largest rank's received boxes as
//! signatures, and the largest rank's locals of its ghost boxes (held, no level call writes them);
//! then a table "Top and stores per rank and node", a row per run: the nodes, the most ranks on
//! one, the top's boxes, the top (buffer and slots) and the stores per rank and per node (each the
//! largest), the top over the stores per node (the written slots counted in both), and with
//! `--node-memory` the node's peak `Pss` and the top over it; since Helmholtz CH8.1b, after the
//! checksum, the top's cap per rank and its gathered buffer per rank, in bytes (`Row::top`; "–"
//! without a byte cap), its readers' threshold,
//! and the multipole exchange's values (MiB) and messages received per evaluation, summed over the
//! ranks and levels; since Helmholtz CH8.2 the exchange's buffers (`RankMemory::exchange_buffers`,
//! MiB) of the largest rank and the largest node, and the routing. Each MiB column per level is the
//! largest rank's of that column alone.
//!
//! `--table-store MB` (Helmholtz CH2.2a) builds every run's RCR tables (since CH2.2b2 also the
//! diagonal form's, and since CH2.2b3a the exponential M2L's and the matrices of Dense, Classes
//! and Batched) in one store of MB megabytes per rank and precision (`Case::table_store`,
//! `HelmholtzFmmBuilder::table_store`). Every family counts against the cap, which evicts the
//! least recently used parts after each operator's build of its tables: the waves', the
//! matrices', the diagonal form's (two per level, coarse first) and the RCR tables', in that
//! order, are one build of the store since Helmholtz CH2.2c, so a cap below one operator's tables
//! no longer evicts parts a later build of the same operator reads (CH2.2b3b's report §5). The
//! store is shared by every run of the launch in its order (every kD, ε, M2L and thread count),
//! so a sweep of kD in octaves takes the levels it shares with the runs before, and a run after
//! the first at one kD (another thread count or M2L) builds warm: its build time is not the cold
//! one's. With it, or with `--levels`, a table "RCR tables by level" has a row per run and level (`Row::table_levels`): k̂_l, p_l and q_l, the parts built and reused, the
//! built parts' thread-seconds and the level's MB, and per run the store's MB after the
//! operator's build, with its eviction (`Row::table_store_bytes`); each the largest rank's, so under
//! `--node-tables node` (Helmholtz CH8.0c3) the parts built and reused are the largest rank's share
//! and the MB the node's one copy (its leader's window). A table "M2L
//! tables by level" (Helmholtz CH2.2b3b) has the same columns and a "family" (`waves`,
//! `matrices`, `diagonal`; `Row::family_tables`) for each family's levels with a part, built or
//! reused; its k̂_l, p and q are the level's (the RCR tables'), its "store MB" the store's after
//! that family's build, inside the operator's build and so before its eviction (it may exceed the
//! cap).
//!
//! Run in release mode, on any number of ranks (each rank passes a contiguous block of
//! the points, the oracle is sharded over the ranks, rank 0 prints), with one BLAS
//! thread:
//!
//! ```text
//! OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
//!     cargo run --release -p tetraleaf-validate --example helmholtz_accuracy -- \
//!     --workload w1 --kd 30,100 --eps 1e-3,1e-6 --threads 1,6
//! mpirun -n 3 target/release/examples/helmholtz_accuracy --workload w1 --kd 100 --threads 2
//! ```
//!
//! MPI is initialised with `Threading::Funneled`. Timings are wall times on this machine,
//! reported and never asserted.

use std::time::{Duration, Instant};

use mpi::Threading;
use mpi::traits::*;
use tetraleaf_exec::cost::M2lUnit;
use tetraleaf_exec::fmm::{MultipoleRouting, OperatorKind};
use tetraleaf_exec::helmholtz::{
    ChargeKind, DEFAULT_DENSE_BUDGET, DIAGONAL_AUTO_MIN_KA, DegreeRule, Degrees, DiagonalCosts,
    DipolePricing, GlobalAssignment, HelmholtzDiagonal, HelmholtzM2l, HelmholtzPhiStep,
    LevelMemory, MultipoleBuffers, NodeTables, PlaneWavePrecision, PlaneWaveRaise, PlaneWaveSplit,
    Pruning, RUSTFFT_VERSION, RcrSplit, SourceType, TableStores, TopBytes, TransferBuild,
    VAfterPlan, VNear, VRaisedPrice, Wavenumber, WxNear, YukawaVPrice, rustfft_cpu_features,
    s7_degree, v_costs, wx_costs,
};
use tetraleaf_exec::operator::{Isa, MulAdd, P2pChoice};
use tetraleaf_math::Complex;
use tetraleaf_tables::helmholtz::plane_wave::Precision;
use tetraleaf_tables::helmholtz::plane_wave::quadrature::{RHO_MAX, domain_of};
use tetraleaf_validate::bench::{cores, cpu_model, target};
use tetraleaf_validate::helmholtz_accuracy::{
    BUILD_PARTS, BUILD_PARTS_BEFORE_EVALUATE, Case, Density, FORM_COSTS, Moments, Oracle, Problem,
    RCR_COSTS, RankMemory, Row, complex_k, run, sweep_crossovers,
};
use tetraleaf_validate::helmholtz_workloads::Workload;
use tetraleaf_validate::scaling::{resident_memory, routing_name};

/// The command line.
struct Arguments {
    workload: String,
    kds: Vec<f64>,
    kims: Vec<f64>,
    /// `--table-store MB` (Helmholtz CH2.2a), in bytes.
    table_store: Option<usize>,
    degrees: Vec<Degrees>,
    charges: ChargeKind,
    density: Density,
    vectors: usize,
    sources: SourceType,
    moments: Moments,
    samples: usize,
    gradients: bool,
    threads: Vec<usize>,
    oracle_threads: Option<usize>,
    p2p: Vec<P2pChoice>,
    /// `--leaves` (Helmholtz CH4.9a2b).
    reference_leaves: bool,
    m2l: Vec<M2lRun>,
    dense_budget: usize,
    /// `--dense-node-budget`, `--node-tables` (Helmholtz CH8.0b).
    dense_node_budget: Option<usize>,
    node_tables: NodeTables,
    /// `--signatures rank|node` (Helmholtz CH8.0c2a): under `--node-tables node` the diagonal form's
    /// source signatures per rank, or once per node (the default).
    signatures_per_rank: bool,
    /// `--diagonal-fill leader|node` (Helmholtz CH8.0c2b): under `--node-tables node` the diagonal
    /// form's tables built by the node's leader alone, or by every rank of the node a share (the
    /// default).
    diagonal_tables_by_leader: bool,
    /// `--diagonal-budget` (Helmholtz CH8.0c1).
    diagonal_budget: Option<usize>,
    /// `--node-memory ms` (Helmholtz CH8.0d): the resident memory per node sampled at this
    /// interval; `None` no sampler.
    node_memory: Option<Duration>,
    plane_wave_budget: Option<usize>,
    block_budget: Option<usize>,
    reaches: Vec<Option<f64>>,
    splits: Vec<Option<PlaneWaveSplit>>,
    rcr_splits: Vec<Option<RcrSplit>>,
    diagonals: Vec<HelmholtzDiagonal>,
    diagonal_builds: Vec<TransferBuild>,
    /// `--phi-step` (Helmholtz CH4.6a2).
    phi_steps: Vec<HelmholtzPhiStep>,
    diagonal_costs: Vec<Option<DiagonalCosts>>,
    /// `--near-costs`: whether each run names the complex path's near-rule constants.
    near_costs: Vec<bool>,
    /// `--yukawa-v` (Helmholtz CH2.1d3c2): `None` the library's.
    yukawa_v: Vec<Option<YukawaVPrice>>,
    raises: Vec<Option<PlaneWaveRaise>>,
    terms: Vec<bool>,
    blocks: Vec<Option<usize>>,
    empty_boxes: Vec<bool>,
    near_v: Vec<VNear>,
    near_wx: Vec<WxNear>,
    v_after_plan: Vec<VAfterPlan>,
    v_raised: Vec<Option<VRaisedPrice>>,
    /// `--pruning` (Helmholtz CH2.3c): `None` the library's default.
    prunings: Vec<Option<Pruning>>,
    /// Whether `--pruning` was named (the table "Pruning").
    pruning_named: bool,
    leaf_sizes: Vec<Option<usize>>,
    c_leaves: Vec<Option<f64>>,
    s7: bool,
    /// The degree rule under a tolerance (`--rule ch3-3`, Helmholtz CH4.3c2; `None` the
    /// library's).
    degree_rule: Option<DegreeRule>,
    levels: bool,
    /// `--work` (Helmholtz CHA.7d1): the tables "Work per level and kind" and "Work model".
    work: bool,
    /// `--work-cut off|on` (Helmholtz CHA.7e2): the work-weighted cut, off by default.
    work_cut: bool,
    /// `--top-bytes off|default|node:MiB` (Helmholtz CH8.1b): the replicated top's byte cap, off
    /// (`TopBytes::Unbounded`) by default; `None` the library's.
    top_bytes: Option<TopBytes>,
    /// `--routing direct|tree|tree<F>` (Helmholtz CH8.2): the multipole exchange's routing, `None`
    /// the library's.
    routing: Option<MultipoleRouting>,
    /// `--global-assignment shared|assigned` (Helmholtz CH8.6b): where the shared ancestors'
    /// locals are formed: unnamed, `Case::new`'s `Shared`; `Some(None)` (`default`) the library's.
    global_assignment: Option<Option<GlobalAssignment>>,
    /// `--multipole-buffers per-level|shared|default` (Helmholtz CH8.8): where the multipole
    /// exchange keeps its buffers: unnamed, `Case::new`'s `PerLevel`; `Some(None)` (`default`) the
    /// library's.
    multipole_buffers: Option<Option<MultipoleBuffers>>,
    dipole_prices: Option<Option<DipolePricing>>,
    evaluations: usize,
    /// `--top` (Helmholtz CH8.1a): the tables "Top and stores per level" and "Top and stores per
    /// rank and node".
    top: bool,
}

/// One entry of `--m2l`.
#[derive(Clone, Copy, Debug)]
enum M2lRun {
    /// A setting, its multiply–add mode and crossover (`None`: the library's).
    Fixed(HelmholtzM2l, Option<MulAdd>, Option<usize>),
    /// Auto at every crossover that chooses differently (module documentation).
    Sweep,
    /// The exponential M2L, by the rule (`None`) or one precision on every level.
    PlaneWave(Option<Precision>),
    /// Auto with the exponential M2L from the rule's smallest degree (`None`) or a named one
    /// (Helmholtz CH6.2h).
    AutoPlaneWave(Option<usize>),
    /// Rotation, then each level with a quadrature at each precision alone (`None`) or at
    /// one.
    PlaneWaveScan(Option<Precision>),
}

/// The levels ≥ 2 of a row whose κ_l = k w_l lies in the quadrature's tables.
fn plane_wave_levels(row: &Row, k: Complex<f64>) -> Vec<usize> {
    (2..row.levels)
        .filter(|&l| {
            // The width w_l = 2 r_l, from the circumradius √3 r_l.
            let width = 2.0 * row.circumradii[l] / 3f64.sqrt();
            domain_of(k * width).is_some()
        })
        .collect()
}

/// Parses a comma-separated list.
fn list<T: std::str::FromStr>(value: &str) -> Option<Vec<T>> {
    value.split(',').map(|v| v.parse().ok()).collect()
}

/// A `--phi-step` entry: `product`, or `rustfft` in a build with the feature `rustfft` (`None`
/// otherwise, so that the option is refused before MPI starts).
fn phi_step(name: &str) -> Option<HelmholtzPhiStep> {
    match name {
        "product" => Some(HelmholtzPhiStep::Product),
        #[cfg(feature = "rustfft")]
        "rustfft" => Some(HelmholtzPhiStep::RustFft),
        _ => None,
    }
}

/// The φ step in one word, for the tables (Helmholtz CH4.6a2).
fn phi_name(step: HelmholtzPhiStep) -> &'static str {
    match step {
        HelmholtzPhiStep::Product => "product",
        #[cfg(feature = "rustfft")]
        HelmholtzPhiStep::RustFft => "rustfft",
        // `HelmholtzPhiStep` is non-exhaustive: a back end of a later task.
        _ => "other",
    }
}

/// Parses the options of the module documentation; exits with a message on anything else.
fn arguments() -> Arguments {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let usage = || -> ! {
        eprintln!(
            "usage: helmholtz_accuracy [--workload w1|w1:<n>|w2|w2:<n>[x<r>]|w3|w3:<n>|w4-<distribution>:<n>] \
             [--kd x,…] [--kim y,…] [--eps e,…|--degree p] [--charges real|complex] \
             [--density random|planewave|constant] [--vectors m] [--sources charges|dipoles|both] \
             [--moments random|normal] [--samples n] [--no-gradients] [--threads t,…] \
             [--oracle-threads t] [--rule calibrated|ch3-3|ch4-3c2|ch4-3c3|ch4-8b|ch2-3d1|ch5-1b|s7] [--p2p auto|reference|<isa>,…] [--leaves kernel|reference] \
             [--m2l rotation|dense|classes|batched|batched-fused|auto|auto:<d>|auto-pw|\
             auto-pw:<d>|sweep|\
             planewave|planewave:<1|2|3>|planewave-scan|planewave-scan:<1|2|3>,…] \
             [--dense-budget MB] [--dense-node-budget MB|max] [--node-tables rank|node|auto] [--signatures rank|node] [--diagonal-fill leader|node] \
             [--diagonal-budget MB|max] \
             [--plane-wave-budget MB|whole] [--block-budget MB] \
             [--reach corner|r,…] \
             [--split auto|parents|children,…] [--raise rule|level|leaves|m2l,…] \
             [--rcr-split auto|boxes|pairs,…] [--diagonal off|rule|auto|<ε>,…] \
             [--diagonal-build direct|interpolated,…] [--phi-step product|rustfft,…] \
             [--term on|off,…] [--block auto|w,…] [--empty-boxes on|off,…] [--near-v off|cost|n|inf,…] [--near-wx off|cost|n|inf,…] \
             [--v-after-plan off|taken|all,…] [--leaf-size auto|n,…] [--c-leaf auto|c,…] [--levels] [--work] \
             [--work-cut off|on] [--top-bytes off|default|node:MiB] [--routing direct|tree|treeF] [--global-assignment shared|assigned|default] [--multipole-buffers per-level|shared|default] [--evaluations n] [--table-store MB] [--pruning off|default|θ,…] [--node-memory ms]; \
             got {args:?}"
        );
        std::process::exit(2);
    };
    let mut parsed = Arguments {
        workload: "w1".into(),
        kds: vec![10.0],
        kims: vec![0.0],
        table_store: None,
        degrees: vec![Degrees::Tolerance(1e-3)],
        charges: ChargeKind::Complex,
        density: Density::Random,
        vectors: 1,
        sources: SourceType::Charges,
        moments: Moments::Random,
        samples: 1000,
        gradients: true,
        threads: vec![1],
        oracle_threads: None,
        p2p: vec![P2pChoice::Auto],
        reference_leaves: false,
        m2l: vec![M2lRun::Fixed(HelmholtzM2l::Rotation, None, None)],
        dense_budget: DEFAULT_DENSE_BUDGET,
        dense_node_budget: None,
        diagonal_budget: None,
        signatures_per_rank: false,
        diagonal_tables_by_leader: false,
        node_memory: None,
        node_tables: NodeTables::PerRank,
        work_cut: false,
        top_bytes: Some(TopBytes::Unbounded),
        routing: None,
        global_assignment: None,
        multipole_buffers: None,
        dipole_prices: None,
        plane_wave_budget: None,
        block_budget: None,
        reaches: vec![None],
        splits: vec![None],
        rcr_splits: vec![None],
        diagonals: vec![HelmholtzDiagonal::Off],
        diagonal_builds: vec![TransferBuild::Direct],
        phi_steps: vec![HelmholtzPhiStep::Product],
        diagonal_costs: vec![None],
        near_costs: vec![false],
        yukawa_v: vec![None],
        raises: vec![None],
        terms: vec![true],
        blocks: vec![None],
        empty_boxes: vec![true],
        near_v: vec![VNear::Off],
        near_wx: vec![WxNear::Off],
        v_after_plan: vec![VAfterPlan::Off],
        v_raised: vec![None],
        prunings: vec![Some(Pruning::Off)],
        pruning_named: false,
        leaf_sizes: vec![None],
        c_leaves: vec![None],
        s7: false,
        degree_rule: None,
        levels: false,
        work: false,
        top: false,
        evaluations: 1,
    };
    let mut rest = args.as_slice();
    loop {
        rest = match rest {
            [] => break,
            [flag, tail @ ..] if flag == "--no-gradients" => {
                parsed.gradients = false;
                tail
            }
            [flag, tail @ ..] if flag == "--levels" => {
                parsed.levels = true;
                tail
            }
            [flag, tail @ ..] if flag == "--work" => {
                parsed.work = true;
                tail
            }
            [flag, tail @ ..] if flag == "--top" => {
                parsed.top = true;
                tail
            }
            [flag, value, tail @ ..] => {
                let ok = match flag.as_str() {
                    "--workload" => {
                        parsed.workload = value.clone();
                        Workload::from_name(value, 1.0).is_some()
                    }
                    "--kd" => list(value).map(|v| parsed.kds = v).is_some(),
                    "--kim" => list(value).map(|v| parsed.kims = v).is_some(),
                    "--table-store" => value
                        .parse::<usize>()
                        .ok()
                        .and_then(|mb| mb.checked_mul(1 << 20))
                        .map(|bytes| parsed.table_store = Some(bytes))
                        .is_some(),
                    "--eps" => list::<f64>(value)
                        .map(|v| parsed.degrees = v.into_iter().map(Degrees::Tolerance).collect())
                        .is_some(),
                    "--degree" => value
                        .parse::<usize>()
                        .map(|p| parsed.degrees = vec![Degrees::PerLevel(vec![p; 64])])
                        .is_ok(),
                    "--charges" => match value.as_str() {
                        "real" => Some(ChargeKind::Real),
                        "complex" => Some(ChargeKind::Complex),
                        _ => None,
                    }
                    .map(|c| parsed.charges = c)
                    .is_some(),
                    "--density" => Density::from_name(value)
                        .map(|d| parsed.density = d)
                        .is_some(),
                    "--vectors" => value.parse().map(|v| parsed.vectors = v).is_ok(),
                    "--sources" => source_type(value).map(|t| parsed.sources = t).is_some(),
                    "--moments" => Moments::from_name(value)
                        .map(|m| parsed.moments = m)
                        .is_some(),
                    "--samples" => value.parse().map(|v| parsed.samples = v).is_ok(),
                    "--threads" => list(value).map(|v| parsed.threads = v).is_some(),
                    "--p2p" => list::<P2pChoice>(value)
                        .filter(|c| c.iter().all(|c| c.resolve().is_ok()))
                        .map(|c| parsed.p2p = c)
                        .is_some(),
                    "--leaves" => match value.as_str() {
                        "kernel" => {
                            parsed.reference_leaves = false;
                            true
                        }
                        "reference" => {
                            parsed.reference_leaves = true;
                            true
                        }
                        _ => false,
                    },
                    "--m2l" => value
                        .split(',')
                        .map(|v| {
                            let fixed = |m2l, mul_add| Some(M2lRun::Fixed(m2l, mul_add, None));
                            match v {
                                "rotation" => fixed(HelmholtzM2l::Rotation, None),
                                "dense" => fixed(HelmholtzM2l::Dense, None),
                                "classes" => fixed(HelmholtzM2l::Classes, None),
                                "batched" => fixed(HelmholtzM2l::Batched, Some(MulAdd::Separate)),
                                "batched-fused" => {
                                    fixed(HelmholtzM2l::Batched, Some(MulAdd::Fused))
                                }
                                "auto" => fixed(HelmholtzM2l::Auto, None),
                                "auto-pw" => Some(M2lRun::AutoPlaneWave(None)),
                                "sweep" => Some(M2lRun::Sweep),
                                "planewave" => Some(M2lRun::PlaneWave(None)),
                                "planewave-scan" => Some(M2lRun::PlaneWaveScan(None)),
                                "planewave-scan:1" => {
                                    Some(M2lRun::PlaneWaveScan(Some(Precision::Iprec1)))
                                }
                                "planewave-scan:2" => {
                                    Some(M2lRun::PlaneWaveScan(Some(Precision::Iprec2)))
                                }
                                "planewave-scan:3" => {
                                    Some(M2lRun::PlaneWaveScan(Some(Precision::Iprec3)))
                                }
                                "planewave:1" => Some(M2lRun::PlaneWave(Some(Precision::Iprec1))),
                                "planewave:2" => Some(M2lRun::PlaneWave(Some(Precision::Iprec2))),
                                "planewave:3" => Some(M2lRun::PlaneWave(Some(Precision::Iprec3))),
                                _ => {
                                    match v.strip_prefix("auto-pw:") {
                                        Some(d) => {
                                            d.parse().ok().map(|d| M2lRun::AutoPlaneWave(Some(d)))
                                        }
                                        None => v.strip_prefix("auto:")?.parse().ok().map(|d| {
                                            M2lRun::Fixed(HelmholtzM2l::Auto, None, Some(d))
                                        }),
                                    }
                                }
                            }
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|m| parsed.m2l = m)
                        .is_some(),
                    "--dense-budget" => value
                        .parse::<usize>()
                        .ok()
                        .and_then(|mb| mb.checked_mul(1 << 20))
                        .map(|bytes| parsed.dense_budget = bytes)
                        .is_some(),
                    "--dense-node-budget" => match value.as_str() {
                        "max" => Some(usize::MAX),
                        mb => mb
                            .parse::<usize>()
                            .ok()
                            .and_then(|mb| mb.checked_mul(1 << 20)),
                    }
                    .map(|bytes| parsed.dense_node_budget = Some(bytes))
                    .is_some(),
                    "--diagonal-budget" => match value.as_str() {
                        "max" => Some(usize::MAX),
                        mb => mb
                            .parse::<usize>()
                            .ok()
                            .and_then(|mb| mb.checked_mul(1 << 20)),
                    }
                    .map(|bytes| parsed.diagonal_budget = Some(bytes))
                    .is_some(),
                    "--signatures" => match value.as_str() {
                        "rank" => Some(true),
                        "node" => Some(false),
                        _ => None,
                    }
                    .map(|per_rank| parsed.signatures_per_rank = per_rank)
                    .is_some(),
                    "--node-memory" => value
                        .parse::<u64>()
                        .ok()
                        .filter(|&ms| ms > 0)
                        .map(|ms| parsed.node_memory = Some(Duration::from_millis(ms)))
                        .is_some(),
                    "--diagonal-fill" => match value.as_str() {
                        "leader" => Some(true),
                        "node" => Some(false),
                        _ => None,
                    }
                    .map(|by_leader| parsed.diagonal_tables_by_leader = by_leader)
                    .is_some(),
                    "--work-cut" => match value.as_str() {
                        "on" => Some(true),
                        "off" => Some(false),
                        _ => None,
                    }
                    .map(|on| parsed.work_cut = on)
                    .is_some(),
                    "--top-bytes" => match value.as_str() {
                        "off" => Some(Some(TopBytes::Unbounded)),
                        "default" => Some(None),
                        node => node
                            .strip_prefix("node:")
                            .and_then(|mib| mib.parse::<usize>().ok())
                            .and_then(|mib| mib.checked_mul(1 << 20))
                            .map(|bytes| Some(TopBytes::PerNode(bytes))),
                    }
                    .map(|bytes| parsed.top_bytes = bytes)
                    .is_some(),
                    "--routing" => match value.as_str() {
                        "direct" => Some(MultipoleRouting::Direct),
                        "tree" => Some(MultipoleRouting::default()),
                        tree => tree
                            .strip_prefix("tree")
                            .and_then(|f| f.parse::<usize>().ok())
                            .filter(|&fan_out| fan_out >= 2)
                            .map(|fan_out| MultipoleRouting::Tree { fan_out }),
                    }
                    .map(|routing| parsed.routing = Some(routing))
                    .is_some(),
                    "--global-assignment" => match value.as_str() {
                        "shared" => Some(Some(GlobalAssignment::Shared)),
                        "assigned" => Some(Some(GlobalAssignment::Assigned)),
                        "default" => Some(None),
                        _ => None,
                    }
                    .map(|assignment| parsed.global_assignment = Some(assignment))
                    .is_some(),
                    "--multipole-buffers" => match value.as_str() {
                        "per-level" => Some(Some(MultipoleBuffers::PerLevel)),
                        "shared" => Some(Some(MultipoleBuffers::Shared)),
                        "default" => Some(None),
                        _ => None,
                    }
                    .map(|buffers| parsed.multipole_buffers = Some(buffers))
                    .is_some(),
                    "--dipole-prices" => match value.as_str() {
                        "measured" => Some(Some(DipolePricing::Measured)),
                        "charges" => Some(Some(DipolePricing::Charges)),
                        "default" => Some(None),
                        _ => None,
                    }
                    .map(|pricing| parsed.dipole_prices = Some(pricing))
                    .is_some(),
                    "--node-tables" => match value.as_str() {
                        "auto" => Some(NodeTables::Auto),
                        "rank" => Some(NodeTables::PerRank),
                        "node" => Some(NodeTables::PerNode),
                        _ => None,
                    }
                    .map(|tables| parsed.node_tables = tables)
                    .is_some(),
                    "--plane-wave-budget" => match value.as_str() {
                        "whole" => Some(usize::MAX),
                        mb => mb
                            .parse::<usize>()
                            .ok()
                            .and_then(|mb| mb.checked_mul(1 << 20)),
                    }
                    .map(|bytes| parsed.plane_wave_budget = Some(bytes))
                    .is_some(),
                    "--block-budget" => value
                        .parse::<usize>()
                        .ok()
                        .and_then(|mb| mb.checked_mul(1 << 20))
                        .map(|bytes| parsed.block_budget = Some(bytes))
                        .is_some(),
                    "--reach" => value
                        .split(',')
                        .map(|v| match v {
                            "corner" => Some(None),
                            r => r
                                .parse::<f64>()
                                .ok()
                                .filter(|&r| r.is_finite() && r > 0.75)
                                .map(Some),
                        })
                        .collect::<Option<Vec<_>>>()
                        .filter(|r| !r.is_empty())
                        .map(|r| parsed.reaches = r)
                        .is_some(),
                    "--split" => value
                        .split(',')
                        .map(|v| match v {
                            "auto" => Some(None),
                            "parents" => Some(Some(PlaneWaveSplit::Parents)),
                            "children" => Some(Some(PlaneWaveSplit::Children)),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|s| parsed.splits = s)
                        .is_some(),
                    "--rcr-split" => value
                        .split(',')
                        .map(|v| match v {
                            "auto" => Some(None),
                            "boxes" => Some(Some(RcrSplit::Boxes)),
                            "pairs" => Some(Some(RcrSplit::Pairs)),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|s| parsed.rcr_splits = s)
                        .is_some(),
                    "--diagonal" => value
                        .split(',')
                        .map(|v| match v {
                            "off" => Some(HelmholtzDiagonal::Off),
                            "rule" => Some(HelmholtzDiagonal::Rule),
                            "auto" => Some(HelmholtzDiagonal::Auto),
                            e => e
                                .parse::<f64>()
                                .ok()
                                .filter(|e| *e > 0.0 && e.is_finite())
                                .map(HelmholtzDiagonal::Tolerance),
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|d| parsed.diagonals = d)
                        .is_some(),
                    "--v-after-plan" => value
                        .split(',')
                        .map(|v| match v {
                            "off" => Some(VAfterPlan::Off),
                            "taken" => Some(VAfterPlan::TakenLevels),
                            "all" => Some(VAfterPlan::AllLevels),
                            "raised" => Some(VAfterPlan::RaisedLevels),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|v| parsed.v_after_plan = v)
                        .is_some(),
                    "--pruning" => value
                        .split(',')
                        .map(|v| match v {
                            "off" => Some(Some(Pruning::Off)),
                            "default" => Some(None),
                            t => t
                                .parse::<f64>()
                                .ok()
                                .map(Pruning::Threshold)
                                .filter(|p| p.check().is_ok())
                                .map(Some),
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|v| {
                            parsed.prunings = v;
                            parsed.pruning_named = true;
                        })
                        .is_some(),
                    "--v-raised" => value
                        .split(',')
                        .map(|v| match v {
                            "pair" => Some(Some(VRaisedPrice::PerPair)),
                            "box" => Some(Some(VRaisedPrice::PerBox)),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|v| parsed.v_raised = v)
                        .is_some(),
                    "--near-costs" => value
                        .split(',')
                        .map(|v| match v {
                            "machine" => Some(false),
                            "complex" => Some(true),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|c| parsed.near_costs = c)
                        .is_some(),
                    "--yukawa-v" => value
                        .split(',')
                        .map(|v| match v {
                            "before" => Some(Some(YukawaVPrice::Before)),
                            "chosen" => Some(Some(YukawaVPrice::Chosen)),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|v| parsed.yukawa_v = v)
                        .is_some(),
                    "--diagonal-costs" => value
                        .split(',')
                        .map(|v| match v {
                            "machine" => Some(None),
                            "form" => Some(Some(FORM_COSTS)),
                            "rcr" => Some(Some(RCR_COSTS)),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|c| parsed.diagonal_costs = c)
                        .is_some(),
                    "--diagonal-build" => value
                        .split(',')
                        .map(|v| match v {
                            "direct" => Some(TransferBuild::Direct),
                            "interpolated" => Some(TransferBuild::Interpolated),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|b| parsed.diagonal_builds = b)
                        .is_some(),
                    "--phi-step" => value
                        .split(',')
                        .map(phi_step)
                        .collect::<Option<Vec<_>>>()
                        .map(|p| parsed.phi_steps = p)
                        .is_some(),
                    "--raise" => value
                        .split(',')
                        .map(|v| match v {
                            "rule" => Some(None),
                            "level" => Some(Some(PlaneWaveRaise::Level)),
                            "leaves" => Some(Some(PlaneWaveRaise::Leaves)),
                            "m2l" => Some(Some(PlaneWaveRaise::M2l)),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|r| parsed.raises = r)
                        .is_some(),
                    "--term" => value
                        .split(',')
                        .map(|v| match v {
                            "on" => Some(true),
                            "off" => Some(false),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|t| parsed.terms = t)
                        .is_some(),
                    "--empty-boxes" => value
                        .split(',')
                        .map(|v| match v {
                            "on" => Some(true),
                            "off" => Some(false),
                            _ => None,
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|e| parsed.empty_boxes = e)
                        .is_some(),
                    "--leaf-size" => value
                        .split(',')
                        .map(|v| match v {
                            "auto" => Some(None),
                            n => n.parse::<usize>().ok().filter(|&n| n > 0).map(Some),
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|n| parsed.leaf_sizes = n)
                        .is_some(),
                    "--c-leaf" => value
                        .split(',')
                        .map(|v| match v {
                            "auto" => Some(None),
                            c => c
                                .parse::<f64>()
                                .ok()
                                .filter(|c| *c > 0.0 && c.is_finite())
                                .map(Some),
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|c| parsed.c_leaves = c)
                        .is_some(),
                    "--near-wx" => value
                        .split(',')
                        .map(|v| match v {
                            "off" => Some(WxNear::Off),
                            "cost" => Some(WxNear::CostModel),
                            "inf" => Some(WxNear::Crossovers {
                                w: f64::INFINITY,
                                x: f64::INFINITY,
                            }),
                            n => n
                                .parse::<f64>()
                                .ok()
                                .filter(|n| *n >= 0.0)
                                .map(|n| WxNear::Crossovers { w: n, x: n }),
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|n| parsed.near_wx = n)
                        .is_some(),
                    "--near-v" => value
                        .split(',')
                        .map(|v| match v {
                            "off" => Some(VNear::Off),
                            "cost" => Some(VNear::CostModel),
                            "inf" => Some(VNear::Crossover(f64::INFINITY)),
                            n => n
                                .parse::<f64>()
                                .ok()
                                .filter(|n| *n >= 0.0)
                                .map(VNear::Crossover),
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|n| parsed.near_v = n)
                        .is_some(),
                    "--block" => value
                        .split(',')
                        .map(|v| match v {
                            "auto" => Some(None),
                            w => w.parse::<usize>().ok().filter(|&w| w > 0).map(Some),
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(|b| parsed.blocks = b)
                        .is_some(),
                    "--rule" => match value.as_str() {
                        "calibrated" => Some((false, None)),
                        "ch3-3" => Some((false, Some(DegreeRule::CH3_3))),
                        "ch4-3c2" => Some((false, Some(DegreeRule::CH4_3C2))),
                        "ch4-3c3" => Some((false, Some(DegreeRule::CH4_3C3))),
                        "ch4-8b" => Some((false, Some(DegreeRule::CH4_8B))),
                        "ch2-3d1" => Some((false, Some(DegreeRule::CH2_3D1))),
                        "ch5-1b" => Some((false, Some(DegreeRule::CH5_1B))),
                        "s7" => Some((true, None)),
                        _ => None,
                    }
                    .map(|(s7, rule)| (parsed.s7, parsed.degree_rule) = (s7, rule))
                    .is_some(),
                    "--evaluations" => value
                        .parse()
                        .ok()
                        .filter(|&n| n > 0)
                        .map(|n| parsed.evaluations = n)
                        .is_some(),
                    "--oracle-threads" => value
                        .parse()
                        .map(|v| parsed.oracle_threads = Some(v))
                        .is_ok(),
                    _ => false,
                };
                if !ok {
                    usage();
                }
                tail
            }
            _ => usage(),
        };
    }
    if parsed.vectors == 0
        || parsed.threads.contains(&0)
        || parsed.kds.is_empty()
        || parsed.kims.is_empty()
        || parsed.p2p.is_empty()
        || parsed.m2l.is_empty()
    {
        usage();
    }
    if parsed.density == Density::PlaneWave && parsed.charges == ChargeKind::Real {
        eprintln!("helmholtz_accuracy: a plane wave's trace needs complex charges");
        std::process::exit(2);
    }
    if parsed.sources.has_dipoles() && parsed.vectors > 1 {
        eprintln!("helmholtz_accuracy: dipoles take one vector (--vectors 1)");
        std::process::exit(2);
    }
    parsed
}

/// The sources of `--sources` (Helmholtz CH9.0b2): `charges`, `dipoles` or `both`.
fn source_type(value: &str) -> Option<SourceType> {
    match value {
        "charges" => Some(SourceType::Charges),
        "dipoles" => Some(SourceType::Dipoles),
        "both" => Some(SourceType::ChargesAndDipoles),
        _ => None,
    }
}

/// The M2L of a row: `rotation`, or `dense l…`, `classes l…`, `batched l…` or
/// `batched-fused l…` with the levels that ran the setting's tables and their MB; under
/// Auto prefixed with `auto ≤ d: ` (`∞` for no bound; `auto ≤ d, pw ≥ e: ` with waves,
/// whose levels follow as `; planewave l:iq…` with the waves buffer's MB, chunks, level calls
/// and waves computed); `planewave l:iq…` with each level's precision, its MB, and the same. A
/// row with the diagonal form's tables carries `; diagonal tables <MB> MB` (Helmholtz CH8.0c1), and
/// under `--node-tables node` with `/node <MB>`, the largest rank's bytes of them.
fn m2l_string(row: &Row) -> String {
    let tables = m2l_tables_string(row);
    if row.diagonal_table_bytes == 0 {
        return tables;
    }
    // The resolved setting (never `Auto`).
    let node = match row.node_tables {
        NodeTables::PerNode => format!("/node {:.0}", row.diagonal_bytes_on_rank as f64 / 1e6),
        _ => String::new(),
    };
    // The node's source signatures (Helmholtz CH8.0c2a): the node's buffer and the largest segment.
    let signatures = match row.node_signature_bytes {
        [0, _] => String::new(),
        [node, rank] => format!(
            "; signatures/node {:.0} MB/rank {:.0}",
            node as f64 / 1e6,
            rank as f64 / 1e6
        ),
    };
    format!(
        "{tables}; diagonal tables {:.0} MB{node}{signatures}",
        row.diagonal_table_bytes as f64 / 1e6
    )
}

/// [`m2l_string`] without the diagonal form's tables.
fn m2l_tables_string(row: &Row) -> String {
    if row.m2l == HelmholtzM2l::PlaneWave {
        let levels: Vec<String> = (0..row.plane_wave.len())
            .filter_map(|l| Some(format!("{l}:i{}", row.plane_wave[l]?.iprec())))
            .collect();
        return match levels.is_empty() {
            true => "rotation".into(),
            false => format!(
                "planewave {} ({:.0} MB; waves {:.0} MB, {} chunks in {} calls, {} waves){}",
                levels.join(","),
                row.dense_bytes as f64 / 1e6,
                row.plane_wave_buffer as f64 / 1e6,
                row.plane_wave_counts.chunks,
                row.plane_wave_counts.level_calls,
                row.plane_wave_counts.waves,
                reach_suffix(row),
            ),
        };
    }
    let (m2l, mul_add, dense, bytes) = (
        row.m2l,
        row.m2l_mul_add,
        row.dense_levels.as_slice(),
        row.dense_bytes,
    );
    // Under Auto with the exponential M2L its levels are listed apart.
    let levels: Vec<String> = (0..dense.len())
        .filter(|&l| dense[l] && row.plane_wave[l].is_none())
        .map(|l| l.to_string())
        .collect();
    let name = match m2l {
        HelmholtzM2l::Classes => "classes",
        HelmholtzM2l::Batched | HelmholtzM2l::Auto if mul_add == MulAdd::Fused => "batched-fused",
        HelmholtzM2l::Batched | HelmholtzM2l::Auto => "batched",
        _ => "dense",
    };
    let waves: Vec<String> = (0..row.plane_wave.len())
        .filter_map(|l| Some(format!("{l}:i{}", row.plane_wave[l]?.iprec())))
        .collect();
    // With waves the bytes are both methods' and go after them.
    let mut ran = match (levels.is_empty(), waves.is_empty()) {
        (true, _) => "rotation".into(),
        (false, true) => format!("{name} {} ({:.0} MB)", levels.join(","), bytes as f64 / 1e6),
        (false, false) => format!("{name} {}", levels.join(",")),
    };
    if !waves.is_empty() {
        ran = format!(
            "{ran}; planewave {} ({:.0} MB in all; waves {:.0} MB, {} chunks in {} calls, {} \
             waves){}",
            waves.join(","),
            bytes as f64 / 1e6,
            row.plane_wave_buffer as f64 / 1e6,
            row.plane_wave_counts.chunks,
            row.plane_wave_counts.level_calls,
            row.plane_wave_counts.waves,
            reach_suffix(row),
        );
    }
    // The tables per node (Helmholtz CH8.0b): the largest rank's bytes of them.
    let node = match row.node_tables {
        NodeTables::PerNode => format!("/node {:.0}", row.matrix_bytes_on_rank as f64 / 1e6),
        _ => String::new(),
    };
    match auto_name(row) {
        Some(name) => format!("{name}{}: {ran}{node}", batched_suffix(row)),
        None => format!("{ran}{}{node}", batched_suffix(row)),
    }
}

/// For a row with the empty-box rule off `/full` (Helmholtz CH4.0d1), with V pairs as
/// near pairs `/v<n>` (Helmholtz CH4.0d2), with W and X pairs as near pairs `/wx<n>`
/// (Helmholtz CH4.0d3), with the V rule after the plan `/vafter` or `/vafterall`
/// (Helmholtz CH4.3b2b) and with the near rules' constants named `/nearcx` (Helmholtz CH2.1d3c1:
/// the example names only the complex path's); else empty.
fn empty_suffix(row: &Row) -> String {
    let full = if row.empty_boxes { "" } else { "/full" };
    let v = match row.near_v {
        VNear::Off => String::new(),
        near => format!("/v{near}"),
    };
    let wx = match row.near_wx {
        WxNear::Off => String::new(),
        WxNear::Crossovers { w, .. } => format!("/wx{w}"),
        WxNear::CostModel => "/wxcost".to_string(),
    };
    let after = match row.v_after_plan {
        VAfterPlan::Off => "",
        VAfterPlan::TakenLevels => "/vafter",
        VAfterPlan::AllLevels => "/vafterall",
        VAfterPlan::RaisedLevels => "/vafterraised",
    };
    let raised = match (row.near_v, row.v_raised_price) {
        (VNear::CostModel, VRaisedPrice::PerBox) => "/vbox",
        _ => "",
    };
    let costs = if row.near_costs_named { "/nearcx" } else { "" };
    let yukawa = match (row.yukawa_v_price, row.yukawa_replanned) {
        (YukawaVPrice::Chosen, false) => "/vchosen",
        (YukawaVPrice::Chosen, true) => "/vchosen2",
        (YukawaVPrice::Before, _) => "",
    };
    format!(
        "{full}{v}{wx}{raised}{after}{costs}{yukawa}{}",
        prune_suffix(row)
    )
}

/// For a row whose Yukawa levels may be pruned `/prune θ:n`, θ_D and the levels pruned
/// (Helmholtz CH2.3c); else empty (pruning off).
fn prune_suffix(row: &Row) -> String {
    match row.pruning {
        Pruning::Off => String::new(),
        Pruning::Threshold(theta) => format!("/prune {theta:e}:{}", row.pruned_levels),
    }
}

/// For a row of a named leaf size `/n<size>` and of a named c_leaf `/c<c>` (Helmholtz
/// CH4.0d3; `named` says which the command line named); else empty.
fn leaf_suffix(row: &Row, named: (bool, bool)) -> String {
    let size = match named.0 {
        true => format!("/n{}", row.max_points_per_leaf),
        false => String::new(),
    };
    let width = match named.1 {
        true => format!("/c{}", row.c_leaf),
        false => String::new(),
    };
    format!("{size}{width}")
}

/// For an Auto row without the term `/no-term`, and for a Batched or Auto row at a named
/// block width `/wN` (Helmholtz CH4.0); else empty.
fn batched_suffix(row: &Row) -> String {
    let term = match (row.m2l, row.batched_term) {
        (HelmholtzM2l::Auto, false) => "/no-term",
        _ => "",
    };
    let width = match (row.m2l, row.m2l_block_targets) {
        (HelmholtzM2l::Auto | HelmholtzM2l::Batched, Some(w)) => format!("/w{w}"),
        _ => String::new(),
    };
    format!("{term}{width}")
}

/// Auto's name, `auto ≤ d` (`∞` for no bound), with `, pw ≥ e` where it takes the
/// exponential M2L from degree e (Helmholtz CH6.2h); `None` under the other settings.
fn auto_name(row: &Row) -> Option<String> {
    let batched = match row.m2l_max_degree? {
        usize::MAX => "auto ≤ ∞".to_string(),
        d => format!("auto ≤ {d}"),
    };
    Some(match row.m2l_plane_wave_min_degree {
        Some(e) => format!("{batched}, pw ≥ {e}"),
        None => batched,
    })
}

/// For an exponential-M2L row (or Auto's with waves), ` ρ r` where its counts' reach is not
/// the corner's, `/parents` or `/children` where its split is named and `/level`, `/leaves`
/// or `/m2l` where the raised levels' form is; else empty.
fn reach_suffix(row: &Row) -> String {
    if row.m2l != HelmholtzM2l::PlaneWave && row.m2l_plane_wave_min_degree.is_none() {
        return String::new();
    }
    let reach = match row.plane_wave_reach != RHO_MAX {
        true => format!(" ρ {}", row.plane_wave_reach),
        false => String::new(),
    };
    let split = match row.plane_wave_split {
        PlaneWaveSplit::Auto => "",
        PlaneWaveSplit::Parents => "/parents",
        PlaneWaveSplit::Children => "/children",
    };
    let raise = match row.plane_wave_raise {
        PlaneWaveRaise::Rule => "",
        PlaneWaveRaise::Level => "/level",
        PlaneWaveRaise::Leaves => "/leaves",
        PlaneWaveRaise::M2l => "/m2l",
    };
    format!("{reach}{split}{raise}")
}

/// The column "P2P": the kernel that ran, with `/ref-leaves` where an ISA's P2P ran with the
/// reference's P2M and L2P (Helmholtz CH4.9a2b, CH4.9b2, `--leaves reference`).
fn p2p_name(row: &Row) -> String {
    match (row.p2p, row.leaves_batched) {
        (P2pChoice::Isa(_), false) => format!("{}/ref-leaves", row.p2p),
        _ => row.p2p.to_string(),
    }
}

/// The setting of a row in one word: `rotation`, `dense`, `classes`, `batched`,
/// `batched-fused`, `auto ≤ d` (`auto ≤ d, pw ≥ e` with waves) or `planewave` (with ` ρ r`
/// at another reach), ending with `/rcr-boxes` or `/rcr-pairs` where the Rotation M2L's
/// split is named (Helmholtz CH4.0i).
fn setting_name(row: &Row) -> String {
    let split = match row.rcr_split {
        RcrSplit::Auto => "",
        RcrSplit::Boxes => "/rcr-boxes",
        RcrSplit::Pairs => "/rcr-pairs",
    };
    format!("{}{split}{}", m2l_setting_name(row), diagonal_suffix(row))
}

/// For a row with the diagonal M2L `/diag` (at the FMM's tolerance), `/diag<ε>` (Helmholtz
/// CH4.2b2) or `/diagauto` (the time rule, Helmholtz CH4.3b1; `/diagauto:form` and
/// `/diagauto:rcr` at `FORM_COSTS` and `RCR_COSTS`, Helmholtz CH4.3b2a), followed by `/interp`
/// for the interpolated build (Helmholtz CH4.2c2) and `/rustfft` for rustfft's φ step (Helmholtz
/// CH4.6a2); else empty.
fn diagonal_suffix(row: &Row) -> String {
    let interpolated = match row.diagonal_build_kind {
        TransferBuild::Direct => "",
        TransferBuild::Interpolated => "/interp",
    };
    let build = match row.phi_step {
        HelmholtzPhiStep::Product => interpolated.to_string(),
        step => format!("{interpolated}/{}", phi_name(step)),
    };
    match row.diagonal {
        HelmholtzDiagonal::Off => String::new(),
        HelmholtzDiagonal::Rule => format!("/diag{build}"),
        HelmholtzDiagonal::Tolerance(e) => format!("/diag{e:e}{build}"),
        HelmholtzDiagonal::Auto => {
            let costs = if row.diagonal_costs == FORM_COSTS {
                ":form"
            } else if row.diagonal_costs == RCR_COSTS {
                ":rcr"
            } else {
                ""
            };
            format!("/diagauto{costs}{build}")
        }
    }
}

/// The diagonal M2L's levels of a row and their classes, `; diagonal 2:34,3:20` (none:
/// `; diagonal none`), and its suffix (Helmholtz CH4.2b2); empty with it off.
fn diagonal_string(row: &Row) -> String {
    if row.diagonal == HelmholtzDiagonal::Off {
        return String::new();
    }
    let levels: Vec<String> = (0..row.levels)
        .filter(|&l| row.diagonal_classes[l] > 0)
        .map(|l| format!("{l}:{}", row.diagonal_classes[l]))
        .collect();
    let levels = match levels.is_empty() {
        true => "none".to_string(),
        false => levels.join(","),
    };
    format!("; diagonal {levels}{}", diagonal_suffix(row))
}

/// [`setting_name`] without the Rotation M2L's split.
fn m2l_setting_name(row: &Row) -> String {
    match row.m2l {
        HelmholtzM2l::Rotation => "rotation".into(),
        HelmholtzM2l::Dense => "dense".into(),
        HelmholtzM2l::Classes => "classes".into(),
        HelmholtzM2l::Batched if row.m2l_mul_add == MulAdd::Fused => {
            format!("batched-fused{}", batched_suffix(row))
        }
        HelmholtzM2l::Batched => format!("batched{}", batched_suffix(row)),
        HelmholtzM2l::Auto => match auto_name(row) {
            Some(name) => format!("{name}{}{}", reach_suffix(row), batched_suffix(row)),
            None => "auto ≤ ∞".into(),
        },
        HelmholtzM2l::PlaneWave => format!("planewave{}", reach_suffix(row)),
    }
}

/// The M2L that ran on `level` of a row: `planewave iq`, the setting's tables (`dense`,
/// `classes`, `batched`, `batched-fused`; Auto's are batched), `rotation`, or `rotation by
/// pairs` where a level call ran by pairs (Helmholtz CH4.0i).
fn level_m2l(row: &Row, level: usize) -> String {
    if row.diagonal_classes[level] > 0 {
        return format!("diagonal {}/34", row.diagonal_classes[level]);
    }
    if let Some(q) = row.plane_wave[level] {
        return format!("planewave i{}", q.iprec());
    }
    if !row.dense_levels[level] {
        return match row.rcr_by_pairs[level] {
            true => "rotation by pairs".into(),
            false => "rotation".into(),
        };
    }
    match row.m2l {
        HelmholtzM2l::Classes => "classes".into(),
        HelmholtzM2l::Batched | HelmholtzM2l::Auto if row.m2l_mul_add == MulAdd::Fused => {
            "batched-fused".into()
        }
        HelmholtzM2l::Batched | HelmholtzM2l::Auto => "batched".into(),
        _ => "dense".into(),
    }
}

/// The degrees as a short string: runs of equal degrees as `p×count`.
fn degrees_string(degrees: &[usize]) -> String {
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for &p in degrees {
        match runs.last_mut() {
            Some((q, count)) if *q == p => *count += 1,
            _ => runs.push((p, 1)),
        }
    }
    runs.iter()
        .map(|&(p, count)| {
            if count == 1 {
                p.to_string()
            } else {
                format!("{p}×{count}")
            }
        })
        .collect::<Vec<_>>()
        .join(", ")
}

fn main() {
    let arguments = arguments();
    let (universe, _) =
        mpi::initialize_with_threading(Threading::Funneled).expect("MPI initialises");
    let world = universe.world();
    let root = world.rank() == 0;
    let oracle_threads = arguments
        .oracle_threads
        .unwrap_or_else(|| *arguments.threads.iter().max().unwrap_or(&1));
    if root {
        println!("# Helmholtz FMM against the sampled direct sum");
        println!();
        println!(
            "Machine: {}, {}, {}; {} ranks; BLAS threads: OPENBLAS_NUM_THREADS={}",
            cpu_model(),
            cores(),
            target(),
            world.size(),
            std::env::var("OPENBLAS_NUM_THREADS").unwrap_or_else(|_| "unset".into()),
        );
        println!();
        println!("Density: {}", arguments.density.name());
        if arguments.sources != SourceType::Charges {
            println!();
            println!(
                "Sources: {} ({} moments, {})",
                arguments.sources,
                arguments.moments.name(),
                match arguments.charges {
                    ChargeKind::Real => "real",
                    ChargeKind::Complex => "complex",
                }
            );
        }
        println!();
        // The φ step's back ends (Helmholtz CH4.6a2; proposal §6.7: results record the back
        // end): rustfft's version and the CPU features it dispatches on, this rank's.
        let features = rustfft_cpu_features();
        println!(
            "φ step: {}{}",
            arguments
                .phi_steps
                .iter()
                .map(|&s| phi_name(s))
                .collect::<Vec<_>>()
                .join(", "),
            match arguments
                .phi_steps
                .iter()
                .any(|&s| s != HelmholtzPhiStep::Product)
            {
                true => format!(
                    "; rustfft {RUSTFFT_VERSION}, {} features {}",
                    std::env::consts::ARCH,
                    match features.is_empty() {
                        true => "none".to_string(),
                        false => features.join(", "),
                    }
                ),
                false => String::new(),
            }
        );
        println!();
        println!(
            "| Workload | N | kD | degrees | charges | m | P2P | M2L | ranks × threads | levels \
             | leaf level | p by level | leaves | max leaf | build s | evaluate s | φ | ∇φ \
             | checksum | ÷ Rotation |"
        );
        println!(
            "| --- | ---: | --- | --- | --- | ---: | --- | --- | --- | ---: | ---: | --- | ---: | ---: \
             | ---: | ---: | ---: | ---: | --- | --- |"
        );
    }
    let mut levels: Vec<String> = Vec::new();
    let mut scratch_rows: Vec<String> = Vec::new();
    let mut left_out: Vec<String> = Vec::new();
    let mut near: Vec<String> = Vec::new();
    let mut leaf_rows: Vec<String> = Vec::new();
    let mut build_rows: Vec<String> = Vec::new();
    let mut node_memory_rows: Vec<String> = Vec::new();
    let mut work_rows: Vec<String> = Vec::new();
    let mut work_model_rows: Vec<String> = Vec::new();
    let mut work_rank_rows: Vec<String> = Vec::new();
    let mut top_level_rows: Vec<String> = Vec::new();
    let mut top_rows: Vec<String> = Vec::new();
    let mut table_rows: Vec<String> = Vec::new();
    let mut prune_rows: Vec<String> = Vec::new();
    // Whether `--pruning` was named (Helmholtz CH2.3c): the table "Pruning".
    let prunings_named = arguments.pruning_named;
    let mut family_rows: Vec<String> = Vec::new();
    let mut diagonal_rows: Vec<String> = Vec::new();
    let mut time_rows: Vec<String> = Vec::new();
    let mut yukawa_rows: Vec<String> = Vec::new();
    let mut leaf_operators: Vec<String> = Vec::new();
    let mut kind_rows: Vec<String> = Vec::new();
    // Whether `--leaf-size` and `--c-leaf` named a value (Helmholtz CH4.0d3): the column
    // "M2L" then ends with it.
    let named = (
        arguments.leaf_sizes.iter().any(Option::is_some),
        arguments.c_leaves.iter().any(Option::is_some),
    );
    // One store for the launch (Helmholtz CH2.2a), shared by every run in order.
    let stores = arguments.table_store.map(TableStores::new);
    let pairs: Vec<(f64, f64)> = arguments
        .kds
        .iter()
        .flat_map(|&kd| arguments.kims.iter().map(move |&kim| (kd, kim)))
        .collect();
    for (kd, kim) in pairs {
        let workload = Workload::from_name(&arguments.workload, kd).expect("checked");
        for degrees in &arguments.degrees {
            let mut case = Case::new(workload, (kd, kim), degrees.clone());
            case.table_store = stores.clone();
            case.charges = arguments.charges;
            case.degree_rule = arguments.degree_rule;
            case.density = arguments.density;
            case.vectors = arguments.vectors;
            case.sources = arguments.sources;
            case.moments = arguments.moments;
            case.samples = arguments.samples;
            case.gradients = arguments.gradients;
            case.dense_budget = arguments.dense_budget;
            case.dense_node_budget = arguments.dense_node_budget;
            case.node_tables = arguments.node_tables;
            case.work_cut = arguments.work_cut;
            case.top_bytes = arguments.top_bytes;
            case.routing = arguments.routing;
            if let Some(assignment) = arguments.global_assignment {
                case.global_assignment = assignment;
            }
            if let Some(buffers) = arguments.multipole_buffers {
                case.multipole_buffers = buffers;
            }
            if let Some(pricing) = arguments.dipole_prices {
                case.dipole_prices = pricing;
            }
            case.diagonal_budget = arguments.diagonal_budget;
            case.signatures_per_rank = arguments.signatures_per_rank;
            case.diagonal_tables_by_leader = arguments.diagonal_tables_by_leader;
            case.node_memory = arguments.node_memory;
            case.plane_wave_budget = arguments.plane_wave_budget;
            case.block_budget = arguments.block_budget;
            case.evaluations = arguments.evaluations;
            let problem = Problem::new(&case);
            let start = Instant::now();
            let oracle = Oracle::sharded(
                complex_k(&case),
                &problem,
                case.gradients,
                oracle_threads,
                &world,
            );
            let oracle_seconds = start.elapsed().as_secs_f64();
            let kd_string = if kim == 0.0 {
                format!("{kd}")
            } else {
                format!("{kd} + {kim}i")
            };
            let degrees_name = match degrees {
                Degrees::Tolerance(eps) if arguments.s7 => format!("S7 ε = {eps:e}"),
                Degrees::Tolerance(eps) if arguments.degree_rule.is_some() => {
                    format!("CH3.3 ε = {eps:e}")
                }
                Degrees::Tolerance(eps) => format!("ε = {eps:e}"),
                Degrees::PerLevel(p) => format!("p = {}", p[0]),
            };
            if let (true, &Degrees::Tolerance(eps)) = (arguments.s7, degrees) {
                case.degrees = Degrees::PerLevel(vec![1; 64]);
                let probe = run(&case, &problem, &oracle, oracle_threads, &world)
                    .expect("the FMM at degree 1 runs");
                let k = Wavenumber::new(kd, kim).expect("a valid wavenumber");
                case.degrees = Degrees::PerLevel(
                    (0..64)
                        .map(|l| match l {
                            2.. if l < probe.levels => s7_degree(&k, probe.circumradii[l], eps),
                            _ => 0,
                        })
                        .collect(),
                );
            }
            let charges = match case.charges {
                ChargeKind::Real => "real",
                ChargeKind::Complex => "complex",
            };
            let print = |row: &Row, rotation: Option<[f64; 2]>| {
                let all = row.errors.last().expect("an entry over all vectors");
                let ratio = match rotation {
                    Some(r) if case.gradients => {
                        format!("{:.3}/{:.3}", all[0] / r[0], all[1] / r[1])
                    }
                    Some(r) => format!("{:.3}", all[0] / r[0]),
                    None => "–".into(),
                };
                let gradient = if case.gradients {
                    format!("{:.2e}", all[1])
                } else {
                    "–".into()
                };
                let m2l = format!(
                    "{}{}{}{}",
                    m2l_string(row),
                    diagonal_string(row),
                    empty_suffix(row),
                    leaf_suffix(row, named)
                );
                println!(
                    "| {} | {} | {kd_string} | {degrees_name} | {charges} | {} | {} | {} | {} × {} \
                     | {} | {} | {} | {} | {} | {:.2} | {:.2} | {:.2e} | {gradient} \
                     | {:016x} | {ratio} |",
                    workload.name(),
                    problem.len(),
                    case.vectors,
                    p2p_name(row),
                    m2l,
                    row.ranks,
                    row.threads,
                    row.levels,
                    row.min_leaf_level,
                    degrees_string(&row.degrees),
                    row.leaves,
                    row.max_leaf_points,
                    row.build,
                    row.evaluate,
                    all[0],
                    row.checksum,
                );
                if case.vectors > 1 {
                    let per: Vec<String> = row.errors[..case.vectors]
                        .iter()
                        .map(|e| format!("{:.2e}/{:.2e}", e[0], e[1]))
                        .collect();
                    println!("|  | per vector φ/∇φ: {} |", per.join(", "));
                }
            };
            // `--levels`: the rows of the second table, a row per level with V pairs and Σ.
            let per_level = |row: &Row| -> Vec<String> {
                let setting = format!(
                    "{}{}{}",
                    setting_name(row),
                    empty_suffix(row),
                    leaf_suffix(row, named)
                );
                let head = format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {}",
                    workload.name(),
                    problem.len(),
                    setting,
                    row.ranks,
                    row.threads,
                );
                let mut lines: Vec<String> = (0..row.levels)
                    .filter(|&l| row.v_pairs[l] > 0)
                    .map(|l| {
                        let [waves, parents] = row.plane_wave_seconds[l];
                        let passes = if waves + parents > 0.0 {
                            format!("{waves:.6} | {parents:.6}")
                        } else {
                            "– | –".into()
                        };
                        let waves = match row.plane_wave_waves[l] {
                            0 => "–".to_string(),
                            w => w.to_string(),
                        };
                        let [busy, shifts, children, conversions] = row.plane_wave_parts[l];
                        let parts = if busy > 0.0 {
                            format!(
                                "{busy:.6} | {shifts:.6} | {children:.6} | {conversions:.6} \
                                 | {:.1}",
                                busy / parents
                            )
                        } else {
                            "– | – | – | – | –".into()
                        };
                        let tolerance = match (row.plane_wave[l], row.plane_wave_tolerances[l]) {
                            (Some(_), Some(epsilon)) => format!("{epsilon:.2e}"),
                            _ => "–".into(),
                        };
                        format!(
                            "{head} | {l} | {} | {} | {} | {:.6} | {:.0} | {passes} | {waves} \
                             | {parts} | {} | {:.2} | {} | {:.2} | {} | {tolerance} |",
                            row.degrees[l],
                            level_m2l(row, l),
                            row.v_pairs[l],
                            row.m2l_seconds[l],
                            1e9 * row.m2l_seconds[l] / row.v_pairs[l] as f64,
                            row.v_targets[l],
                            row.batched_columns[l],
                            row.block_visits[l],
                            row.v_pairs[l] as f64 / row.block_visits[l].max(1) as f64,
                            if row.m2l_blocks_stored[l] {
                                "stored"
                            } else {
                                "per pair"
                            },
                        )
                    })
                    .collect();
                let sum = |j: usize| row.plane_wave_parts.iter().map(|p| p[j]).sum::<f64>();
                let evaluate = match arguments.evaluations {
                    1 => format!("evaluate {:.4} s", row.evaluate),
                    n => format!(
                        "evaluate {:.4} s (of {n}; first {:.4} s)",
                        row.evaluate, row.first_evaluate
                    ),
                };
                lines.push(format!(
                    "{head} | Σ | – | {evaluate} | {} | {:.6} | – | {:.6} | {:.6} | {} | {:.6} \
                     | {:.6} | {:.6} | {:.6} | – | – | – | – | – | – | – |",
                    row.v_pairs.iter().sum::<usize>(),
                    row.m2l_seconds.iter().sum::<f64>(),
                    row.plane_wave_seconds.iter().map(|p| p[0]).sum::<f64>(),
                    row.plane_wave_seconds.iter().map(|p| p[1]).sum::<f64>(),
                    row.plane_wave_waves.iter().sum::<usize>(),
                    sum(0),
                    sum(1),
                    sum(2),
                    sum(3),
                ));
                lines
            };
            // `--levels`: the rows of the table "Diagonal-form scratch" (Helmholtz CH4.1b), a
            // row per level with V pairs.
            let scratch_lines = |row: &Row| -> Vec<String> {
                let mb = |bytes: usize| bytes as f64 / (1u64 << 20) as f64;
                (0..row.levels)
                    .filter(|&l| row.v_pairs[l] > 0)
                    .map(|l| {
                        let s = row.signature_scratch[l];
                        format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {} | {l} | {} \
                             | {} | {} | {:.0} | {:.0} | {:.0} | {} | {} | {} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            row.ranks,
                            row.threads,
                            row.degrees[l],
                            s.targets,
                            s.sources,
                            mb(s.budget),
                            mb(s.source_bytes),
                            mb(s.bytes),
                            s.chunk,
                            s.chunks,
                            s.over_budget,
                        )
                    })
                    .collect()
            };
            // `--levels`: the rows of the table "Diagonal M2L" (Helmholtz CH4.2b2), a row per
            // level with the diagonal form.
            let diagonal_lines = |row: &Row| -> Vec<String> {
                (0..row.levels)
                    .filter(|&l| row.diagonal_classes[l] > 0)
                    .map(|l| {
                        let [diagonal, rcr] = row.diagonal_pairs[l];
                        let [signatures, targets, s2f, pairs, f2r, rcr_s] = row.diagonal_seconds[l];
                        let [forward, back] = row.diagonal_conversions[l];
                        let [transfer, conversions] = row.diagonal_build[l];
                        let flops = 2.0 * row.diagonal_multiply_adds[l] as f64;
                        // The counts are summed over the ranks and the seconds are the slowest
                        // rank's, so the rate is printed on one rank only.
                        let rate =
                            |count: usize, seconds: f64| match seconds > 0.0 && row.ranks == 1 {
                                true => format!("{:.2}", flops * count as f64 / seconds / 1e9),
                                false => "–".into(),
                            };
                        format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {} | {l} | {} \
                             | {} | {diagonal} | {rcr} | {:.6} | {:.0} | {signatures:.6} \
                             | {targets:.6} | {s2f:.6} | {pairs:.6} | {f2r:.6} | {rcr_s:.6} \
                             | {forward} | {back} | {} | {} | {transfer:.3} | {conversions:.3} \
                             | {} | {:.6} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            row.ranks,
                            row.threads,
                            row.degrees[l],
                            row.diagonal_classes[l],
                            row.m2l_seconds[l],
                            1e9 * row.m2l_seconds[l] / (diagonal + rcr).max(1) as f64,
                            rate(forward, s2f),
                            rate(back, f2r),
                            row.phi_steps[l].map_or("–", phi_name),
                            row.diagonal_barriers[l],
                        )
                    })
                    .collect()
            };
            // `--levels`: the rows of the table "Time rule" (Helmholtz CH4.3b1), a row per level
            // with V pairs of a run with the diagonal form.
            let time_lines =
                |row: &Row| -> Vec<String> {
                    if row.diagonal == HelmholtzDiagonal::Off {
                        return Vec::new();
                    }
                    (2..row.levels)
                    .filter(|&l| row.v_pairs[l] > 0)
                    .map(|l| {
                        let [ka, bound, diagonal, rcr, waves] = row.diagonal_model[l];
                        let ran = level_m2l(row, l);
                        // The operator's choice from the model, without the scratch budget:
                        // nothing below k a = 2.8; on a level with Auto's waves, or one the rule
                        // took from them (Helmholtz CH4.3b2a), the waves unless the form beats
                        // them (a tie to the waves); then, and elsewhere, the form against RCR
                        // (a tie to RCR); all at the level's degree as run.
                        let waves_level = row.m2l == HelmholtzM2l::Auto
                            && (row.plane_wave[l].is_some() || row.taken_from_waves[l]);
                        let form = bound > 0.0 && diagonal < rcr;
                        let choice = if ka < DIAGONAL_AUTO_MIN_KA {
                            if row.plane_wave[l].is_some() { "waves" } else { "other" }
                        } else if waves_level && !(bound > 0.0 && diagonal < waves) {
                            "waves"
                        } else if form {
                            "diagonal"
                        } else if waves_level {
                            "rcr"
                        } else {
                            "other"
                        };
                        format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {} | {l} | {} \
                             | {ka:.2} | {bound:.0} | {} | {ran} | {:.6} | {diagonal:.6} \
                             | {rcr:.6} | {waves:.6} | {:.3} | {choice} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            row.ranks,
                            row.threads,
                            row.degrees[l],
                            row.diagonal_classes[l],
                            row.m2l_seconds[l],
                            diagonal / row.m2l_seconds[l].max(f64::MIN_POSITIVE),
                        )
                    })
                    .collect()
                };
            // `--levels`: the rows of the table "Yukawa's waves" (Helmholtz CH2.1d3b), a row per
            // candidate level of Auto on Yukawa.
            let yukawa_lines = |row: &Row| -> Vec<String> {
                let scale = 1e9 * (row.ranks * row.threads) as f64;
                (0..row.levels)
                    .filter_map(|l| row.yukawa_waves[l].map(|c| (l, c)))
                    .map(|(l, c)| {
                        let other = match c.other {
                            HelmholtzM2l::Batched => "batched",
                            _ => "rotation",
                        };
                        format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {} | {l} | {} \
                             | {} | {} | {} | {other} | {:.6} | {:.6} | {} | {} | {:.6} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            row.ranks,
                            row.threads,
                            if c.taken { c.degree } else { row.degrees[l] },
                            c.degree,
                            c.waves,
                            row.v_pairs[l],
                            c.waves_cost / scale,
                            c.other_cost / scale,
                            if c.taken { "waves" } else { other },
                            level_m2l(row, l),
                            row.m2l_seconds[l],
                        )
                    })
                    .collect()
            };
            // The row of the table "Empty boxes" (Helmholtz CH4.0d1).
            let left_out_line = |row: &Row| -> String {
                let [boxes, v, x, w, l2l, v_sources, w_sources, m2m] = row.left_out;
                format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {} | {} | {boxes} | {v} \
                     | {x} | {w} | {l2l} | {v_sources} | {w_sources} | {m2m} | {} | {} |",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    row.ranks,
                    row.threads,
                    if row.empty_boxes { "on" } else { "off" },
                    row.v_pairs.iter().sum::<usize>(),
                    row.remote_multipoles,
                )
            };
            // The rows of the table "Near pairs" (Helmholtz CH4.0d2): the run's, and with
            // `--levels` one per level with P2P.
            let near_lines = |row: &Row| -> Vec<String> {
                let head = format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {}",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    leaf_suffix(row, named),
                    row.ranks,
                    row.threads,
                );
                // Thread-nanoseconds per interaction: the slowest rank's seconds times its
                // threads over the interactions of every rank (exact on one rank).
                let per = |seconds: f64, interactions: u64| match interactions {
                    0 => "–".to_string(),
                    n => format!("{:.3}", seconds * row.threads as f64 * 1e9 / n as f64),
                };
                let p2p: f64 = row.p2p_seconds.iter().sum();
                let interactions: u64 = row.near_interactions.iter().sum();
                let replanned = if row.replanned { "replanned" } else { "–" };
                let mut lines = vec![format!(
                    "{head} | Σ | {} | {} | {} | {} | {} | {} | {p2p:.4} | {interactions} | {} \
                     | {:.4} | {:.4} | – | {replanned} | – |",
                    row.v_near[0],
                    row.v_near[1],
                    row.v_pairs.iter().sum::<usize>(),
                    row.remote_multipoles,
                    row.source_points[0],
                    row.source_points[1],
                    per(p2p, interactions),
                    row.m2l_seconds.iter().sum::<f64>(),
                    row.evaluate,
                )];
                if arguments.levels {
                    for l in (0..row.levels).filter(|&l| row.near_interactions[l] > 0) {
                        let [before, after] = row.v_crossovers.get(l).copied().unwrap_or_default();
                        lines.push(format!(
                            "{head} | {l} | – | – | {} | – | – | – | {:.4} | {} | {} | {:.4} | – \
                             | {before:.0} | {after:.0} | {} |",
                            row.v_pairs[l],
                            row.p2p_seconds[l],
                            row.near_interactions[l],
                            per(row.p2p_seconds[l], row.near_interactions[l]),
                            row.m2l_seconds[l],
                            match row.raised_v_shapes.get(l) {
                                Some([leaves, pairs]) if *pairs > 0 => format!("{leaves}, {pairs}"),
                                _ => "–".to_string(),
                            },
                        ));
                    }
                }
                lines
            };
            // `--levels`: the rows of the table "Translations and leaf expansions", a row per
            // level with work of P2M, M2M, L2L or L2P (`Row::kind_seconds`, each the slowest
            // rank's), with the level's degree, boxes, M2L and its seconds.
            let kind_lines = |row: &Row| -> Vec<String> {
                (0..row.levels)
                    .filter(|&l| row.kind_seconds[l][..4].iter().any(|&t| t > 0.0))
                    .map(|l| {
                        let [p2m, m2m, l2l, l2p, _, _] = row.kind_seconds[l];
                        format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {} | {l} | {} \
                             | {} | {} | {p2m:.4} | {m2m:.4} | {l2l:.4} | {l2p:.4} | {:.4} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            row.ranks,
                            row.threads,
                            row.degrees[l],
                            row.v_targets[l],
                            level_m2l(row, l),
                            row.m2l_seconds[l],
                        )
                    })
                    .collect()
            };
            // The row of the table "Leaves" (Helmholtz CH4.0d3).
            let re_k = complex_k(&case).re;
            let leaves_line = |row: &Row| -> String {
                let all = row.errors.last().expect("an entry over all vectors");
                let occupied: usize = row.leaves_by_level.iter().map(|c| c[1]).sum();
                let by_level: Vec<String> = row
                    .leaves_by_level
                    .iter()
                    .enumerate()
                    .filter(|(_, c)| c[0] > 0)
                    .map(|(l, c)| format!("{l}:{}/{}", c[1], c[0]))
                    .collect();
                let p2p: f64 = row.p2p_seconds.iter().sum();
                let m2l: f64 = row.m2l_seconds.iter().sum();
                let kind = |j: usize| row.kind_seconds.iter().map(|k| k[j]).sum::<f64>();
                let entries = |j: usize| row.far_leaf_entries.iter().map(|e| e[j]).sum::<usize>();
                let phase = row.phase_bound(re_k);
                format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{} | {} × {} | {} | {} | {} | {} \
                     | {} | {} | {} | {:.1} | {} | {:.4} | {:.2} | {:.4} | {:.4} | {:.4} | {:.4} \
                     | {} | {} | {:.1} | {:.1} | {:.3} | {:.3} | {:.2e} | {:.2e} |",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    row.ranks,
                    row.threads,
                    row.max_points_per_leaf,
                    row.c_leaf,
                    row.levels,
                    row.min_leaf_level,
                    row.leaves,
                    occupied,
                    by_level.join(" "),
                    problem.len() as f64 / occupied.max(1) as f64,
                    row.degrees.iter().max().copied().unwrap_or(0),
                    p2p,
                    p2p / row.evaluate,
                    m2l,
                    kind(4),
                    kind(5),
                    kind(0) + kind(1) + kind(2) + kind(3),
                    entries(0),
                    entries(1),
                    phase,
                    phase / row.c_leaf,
                    row.build,
                    row.evaluate,
                    all[0],
                    all[1],
                )
            };
            // The row of the table "Build" (Helmholtz CH4.0h): the build by part.
            let build_line = |row: &Row| -> String {
                // The parts after "load" (the cut, Helmholtz CHA.7e2) come after the checksum, so
                // that the earlier columns keep their places.
                let parts: Vec<String> =
                    row.build_parts.iter().map(|s| format!("{s:.3}")).collect();
                let (parts, late) = parts.split_at(BUILD_PARTS_BEFORE_EVALUATE);
                format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {} | {:.3} | {} \
                     | {:.3} | {:016x} | {} |",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    leaf_suffix(row, named),
                    row.ranks,
                    row.threads,
                    row.build,
                    parts.join(" | "),
                    row.evaluate,
                    row.checksum,
                    late.join(" | "),
                )
            };
            // `--top` (Helmholtz CH8.1a): the rows of the table "Top and stores per level", one per
            // level, in MiB of f64 values: the replicated top's boxes and its all-gather buffer (the
            // same on every rank), the largest rank's written slots, stores and multipoles received
            // (the exchange, the reduction and the top), the largest node's stores, and on a level
            // with the diagonal form a signature's values over a multipole's and the largest rank's
            // received boxes as signatures.
            let mib = |values: usize| format!("{:.2}", (values * 8) as f64 / (1u64 << 20) as f64);
            let cut_name = |row: &Row| match row.cut {
                (false, _) => "off",
                (true, false) => "on",
                (true, true) => "recut",
            };
            let top_level_lines = |row: &Row| -> Vec<String> {
                let nlevels = row.rank_memory.first().map_or(0, |r| r.levels.len());
                (0..nlevels)
                    .map(|l| {
                        let first = row.rank_memory[0].levels[l];
                        let level = |f: fn(&LevelMemory) -> usize| {
                            row.largest_rank(|r| r.levels.get(l).map_or(0, f))
                        };
                        let (ratio, signatures) = match first.signature_values {
                            Some(values) => (
                                format!("{:.2}", values as f64 / first.multipole_size.max(1) as f64),
                                mib(row.largest_rank(|r| r.signatures_received(l).unwrap_or(0))),
                            ),
                            None => ("–".to_string(), "–".to_string()),
                        };
                        format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {} | {} | {l} \
                             | {} | {} | {} | {} | {} | {} | {} | {} | {} | {ratio} | {signatures} \
                             | {} | {:016x} | {} | {} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            empty_suffix(row),
                            leaf_suffix(row, named),
                            row.ranks,
                            row.threads,
                            cut_name(row),
                            first.multipole_size,
                            level(|m| m.held),
                            first.top_boxes,
                            mib(first.top_boxes * first.multipole_size),
                            mib(level(|m| m.top_written)),
                            mib(level(|m| m.multipoles)),
                            mib(level(|m| m.locals)),
                            mib(row.largest_node(|r| {
                                r.levels.get(l).map_or(0, |m| m.multipoles + m.locals)
                            })),
                            mib(row.largest_rank(|r| r.multipoles_received(l))),
                            mib(level(|m| m.ghosts * m.local_size)),
                            row.checksum,
                            mib(level(|m| (m.held - m.local_boxes) * m.local_size)),
                            level(|m| m.window_ghosts),
                        )
                    })
                    .collect()
            };
            // `--top`: the row of the table "Top and stores per rank and node": the replicated top
            // (all-gather buffer plus written slots) and the stores, per rank and per node, against
            // the resident memory per node where sampled (`--node-memory`).
            let top_line = |row: &Row| -> String {
                let mut nodes: Vec<usize> = row.rank_memory.iter().map(|r| r.node).collect();
                nodes.sort_unstable();
                nodes.dedup();
                let per_node = nodes
                    .iter()
                    .map(|&n| row.rank_memory.iter().filter(|r| r.node == n).count())
                    .max()
                    .unwrap_or(0);
                let top_boxes: usize = row
                    .rank_memory
                    .first()
                    .map_or(0, |r| r.levels.iter().map(|m| m.top_boxes).sum());
                let node_top = row.largest_node(RankMemory::top);
                let node_stores = row.largest_node(RankMemory::stores);
                let pss = row.node_memory.as_ref().map(|m| m.pss[1]);
                let share = format!("{:.3}", node_top as f64 / node_stores.max(1) as f64);
                let pss_gb = pss.map_or("–".to_string(), |b| format!("{:.3}", b as f64 / 1e9));
                let of_pss = pss.map_or("–".to_string(), |b| {
                    format!("{:.4}", (node_top * 8) as f64 / b.max(1) as f64)
                });
                format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {} | {} | {} | {per_node} \
                     | {top_boxes} | {} | {} | {} | {} | {} | {} | {} | {:.3} | {:016x} |",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    leaf_suffix(row, named),
                    row.ranks,
                    row.threads,
                    cut_name(row),
                    nodes.len(),
                    mib(row.largest_rank(RankMemory::top)),
                    mib(node_top),
                    mib(row.largest_rank(RankMemory::stores)),
                    mib(node_stores),
                    share,
                    pss_gb,
                    of_pss,
                    row.evaluate,
                    row.checksum,
                ) + &format!(
                    " {} | {} | {} | {} | {} |",
                    row.top.0.bytes.map_or("–".to_string(), |b| b.to_string()),
                    row.rank_memory.first().map_or(0, |r| r
                        .levels
                        .iter()
                        .map(|m| m.top_boxes * m.multipole_size * 8)
                        .sum::<usize>()),
                    row.top.1,
                    mib(row
                        .rank_memory
                        .iter()
                        .flat_map(|r| r.received.iter().map(|v| v[0]))
                        .sum()),
                    row.rank_memory
                        .iter()
                        .flat_map(|r| r.messages.iter().map(|m| m[1]))
                        .sum::<usize>(),
                ) + &format!(
                    " {} | {} | {} | {} | {} | {} |",
                    mib(row.largest_rank(RankMemory::exchange_buffers)),
                    mib(row.largest_node(RankMemory::exchange_buffers)),
                    routing_name(row.routing),
                    mib(row.largest_rank(|r| r.held)),
                    mib(row.largest_node(|r| r.held)),
                    buffers_name(row.multipole_buffers),
                )
            };
            // The row of the table "Node memory" (Helmholtz CH8.0d): the node's summed
            // proportional set sizes over the build and evaluations, shared pages once.
            let node_memory_line = |row: &Row| -> Option<String> {
                let m = row.node_memory.as_ref()?;
                let gb = |b: u64| format!("{:.3}", b as f64 / 1e9);
                let used = m.used.map_or(["–".to_string(), "–".to_string()], |u| {
                    [gb(u[1].saturating_sub(u[0])), gb(u[2].saturating_sub(u[0]))]
                });
                let shared = m.shared.as_ref().map_or("–".to_string(), |s| {
                    format!(
                        "{}: {} files, {:.1} MB (all shared {:.1} MB)",
                        s.directory,
                        s.files,
                        s.bytes as f64 / 1e6,
                        s.total as f64 / 1e6
                    )
                });
                Some(format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {} | {} | {} | {} \
                     | {} | {} | {} | {} | {} | {} | {} | {} | {} | {shared} | {:.3} | {:016x} |",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    leaf_suffix(row, named),
                    row.ranks,
                    row.threads,
                    match row.node_tables {
                        NodeTables::PerNode => "node",
                        _ => "rank",
                    },
                    m.nodes,
                    m.ranks,
                    m.samples,
                    gb(m.pss[0]),
                    gb(m.pss[1]),
                    gb(m.pss[2]),
                    gb(m.pss_peak_growth()),
                    gb(m.pss_end_growth()),
                    gb(m.hwm_sum),
                    used[0],
                    used[1],
                    row.evaluate,
                    row.checksum,
                ))
            };
            // `--work` (Helmholtz CHA.7d1): the rows of the table "Work per level and kind", a row
            // per level and kind with work or time, summed over the ranks, and the per-run fit's
            // constant (M2L per V pair; its boxes with a V row beside).
            let work_lines = |row: &Row| -> Vec<String> {
                let head = format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {}",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    leaf_suffix(row, named),
                    row.ranks,
                    row.threads,
                );
                let fit = row.work_fit(M2lUnit::Pairs);
                let mut lines = Vec::new();
                for (l, alpha) in fit.alpha.iter().enumerate() {
                    for kind in OperatorKind::ALL {
                        let count: u64 = row
                            .rank_work
                            .iter()
                            .map(|r| r.count(l, kind, M2lUnit::Pairs))
                            .sum();
                        let seconds: f64 = row
                            .rank_work
                            .iter()
                            .map(|r| r.seconds.get(l).map_or(0.0, |s| s[kind as usize]))
                            .sum();
                        if count == 0 && seconds == 0.0 {
                            continue;
                        }
                        let (boxes, barriers) = if kind == OperatorKind::M2l {
                            let boxes: u64 = row
                                .rank_work
                                .iter()
                                .map(|r| r.count(l, kind, M2lUnit::Boxes))
                                .sum();
                            let barriers: f64 = row
                                .rank_work
                                .iter()
                                .map(|r| r.barriers.get(l).copied().unwrap_or(0.0))
                                .sum();
                            (boxes.to_string(), format!("{barriers:.6}"))
                        } else {
                            ("–".to_string(), "–".to_string())
                        };
                        // The cost model's constant (CHA.7d2; M2L per V pair, its per-box
                        // constant beside) and its seconds summed over the ranks.
                        let costs = row.work_costs.get(l).copied().unwrap_or_default();
                        let modelled: f64 = row
                            .rank_work
                            .iter()
                            .map(|r| {
                                let n = r.counts.get(l).copied().unwrap_or([0; 9]);
                                let box_part = if kind == OperatorKind::M2l {
                                    costs.m2l_boxes(n[8])
                                } else {
                                    0.0
                                };
                                1e-9 * (costs.alpha[kind as usize] * n[kind as usize] as f64
                                    + box_part)
                            })
                            .sum();
                        let model = if kind == OperatorKind::M2l && costs.m2l_call > 0.0 {
                            // Batched's per-call term (CHA.7d3), only where it is nonzero.
                            format!(
                                "{:.2} + {:.2} per box + {:.0} per call",
                                costs.alpha[kind as usize], costs.m2l_box, costs.m2l_call
                            )
                        } else if kind == OperatorKind::M2l {
                            format!(
                                "{:.2} + {:.2} per box",
                                costs.alpha[kind as usize], costs.m2l_box
                            )
                        } else {
                            format!("{:.2}", costs.alpha[kind as usize])
                        };
                        lines.push(format!(
                            "{head} | {l} | {} | {} | {kind} | {count} | {boxes} | {seconds:.6} \
                             | {:.2} | {barriers} | {model} | {modelled:.6} |",
                            row.degrees.get(l).copied().unwrap_or(0),
                            level_m2l(row, l),
                            alpha[kind as usize],
                        ));
                    }
                }
                lines
            };
            // `--work`: the row of the table "Work model", the per-run fit's deviation from the
            // ranks' measured compute and both max over mean, M2L per V pair and per box.
            let work_model_line = |row: &Row| -> String {
                let pairs = row.work_fit(M2lUnit::Pairs);
                let boxes = row.work_fit(M2lUnit::Boxes);
                let model = row.work_model();
                // The rows no block holds and M2L's per-call terms (Helmholtz CH8.2): per rank
                // their modelled seconds, and the spread over the ranks of the two together.
                let rest: Vec<f64> = row
                    .rank_work
                    .iter()
                    .map(|w| w.modelled_rest(&row.work_costs))
                    .collect();
                let per_call: Vec<f64> = row
                    .rank_work
                    .iter()
                    .map(|w| w.per_call(&row.work_costs))
                    .collect();
                let fixed: Vec<f64> = rest.iter().zip(&per_call).map(|(r, c)| r + c).collect();
                let rest_spread = fixed.iter().copied().fold(f64::NEG_INFINITY, f64::max)
                    - fixed.iter().copied().fold(f64::INFINITY, f64::min);
                let [max, min, mean] = {
                    let m = &pairs.measured;
                    let mean = m.iter().sum::<f64>() / m.len() as f64;
                    [
                        m.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                        m.iter().copied().fold(f64::INFINITY, f64::min),
                        mean,
                    ]
                };
                format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {} | {max:.6} | {min:.6} \
                     | {mean:.6} | {:.4} | {:.4} | {:.4} | {:.4} | {:.4} | {:.3} | {:016x} \
                     | {:.6} | {:.4} | {:.4} | {:.4} | {:.4} | {} | {:.6} | {:.6} | {:.6} | {:.6} | {} | {} | {} | {} |",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    leaf_suffix(row, named),
                    row.ranks,
                    row.threads,
                    pairs.measured_imbalance(),
                    pairs.error_max(),
                    pairs.fitted_imbalance(),
                    boxes.error_max(),
                    boxes.fitted_imbalance(),
                    row.evaluate,
                    row.checksum,
                    model.measured.iter().copied().fold(0.0, f64::max),
                    model.measured_imbalance(),
                    model.error_max(),
                    model.ratio(),
                    model.modelled_imbalance(),
                    match row.cut {
                        (false, _) => "off",
                        (true, false) => "on",
                        (true, true) => "recut",
                    },
                    rest.iter().copied().fold(0.0, f64::max),
                    rest_spread,
                    per_call.iter().copied().fold(0.0, f64::max),
                    model.modelled.iter().copied().fold(0.0, f64::max),
                    routing_name(row.routing),
                    row.global.0,
                    row.global.1.left,
                    row.global.1.sent,
                )
            };
            // `--work`: the rows of the table "Work model per rank" (Helmholtz CHA.7d2): per rank
            // its compute net of the barriers, the model's, their ratio, the barriers, and per kind
            // the model's seconds over the measured (`–` where neither has any).
            let work_rank_lines = |row: &Row| -> Vec<String> {
                let model = row.work_model();
                row.rank_work
                    .iter()
                    .enumerate()
                    .map(|(r, work)| {
                        let kinds: Vec<String> = OperatorKind::ALL
                            .iter()
                            .map(|&kind| {
                                let mut measured: f64 =
                                    work.seconds.iter().map(|s| s[kind as usize]).sum();
                                if kind == OperatorKind::M2l {
                                    measured -= work.barriers.iter().sum::<f64>();
                                }
                                let modelled: f64 = row
                                    .work_costs
                                    .iter()
                                    .zip(&work.counts)
                                    .map(|(c, n)| {
                                        let box_part = if kind == OperatorKind::M2l {
                                            c.m2l_boxes(n[8])
                                        } else {
                                            0.0
                                        };
                                        1e-9 * (c.alpha[kind as usize] * n[kind as usize] as f64
                                            + box_part)
                                    })
                                    .sum();
                                if measured > 0.0 {
                                    format!("{:.3}", modelled / measured)
                                } else if modelled > 0.0 {
                                    "∞".to_string()
                                } else {
                                    "–".to_string()
                                }
                            })
                            .collect();
                        format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {} | {r} | {:.6} \
                             | {:.6} | {:.4} | {:.6} | {} | {:.6} | {:.6} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            empty_suffix(row),
                            leaf_suffix(row, named),
                            row.ranks,
                            row.threads,
                            model.measured[r],
                            model.modelled[r],
                            model.modelled[r] / model.measured[r],
                            work.barriers.iter().sum::<f64>(),
                            kinds.join(" | "),
                            work.modelled_rest(&row.work_costs),
                            work.per_call(&row.work_costs),
                        )
                    })
                    .collect()
            };
            // The row of the table "Pruning" (Helmholtz CH2.3c): the levels pruned, the
            // multipoles read from other ranks on them, their translation tables.
            let prune_line = |row: &Row| -> String {
                let n = row.pruned_levels;
                let leaf = row
                    .leaves_by_level
                    .iter()
                    .position(|&[_, occupied]| occupied > 0)
                    .map_or("–".to_string(), |l| l.to_string());
                let remote: usize = row.remote_multipoles_by_level.iter().sum();
                let remote_pruned: usize = row.remote_multipoles_by_level.iter().take(n).sum();
                let tables =
                    |f: &dyn Fn(&tetraleaf_validate::helmholtz_accuracy::TableLevel) -> f64,
                     levels: usize| {
                        row.table_levels.iter().take(levels).map(f).sum::<f64>() + 0.0
                    };
                let all = row.errors.last().copied().unwrap_or([f64::NAN; 2]);
                format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{} | {} × {} | {} | {leaf} | {n} \
                     | {remote} | {remote_pruned} | {:.3} | {:.3} | {:.4} | {:.4} | {:.3} | {:.3} \
                     | {:.2e} | {:.2e} | {:016x} |",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    row.ranks,
                    row.threads,
                    match row.pruning {
                        Pruning::Off => "off".to_string(),
                        Pruning::Threshold(theta) => format!("{theta:e}"),
                    },
                    remote_pruned as f64 / remote.max(1) as f64,
                    tables(&|t| t.bytes as f64, n) / 1e6,
                    tables(&|t| t.seconds, n),
                    tables(&|t| t.seconds, row.table_levels.len()),
                    row.build,
                    row.evaluate,
                    all[0],
                    all[1],
                    row.checksum,
                )
            };
            // The rows of the table "RCR tables by level" (Helmholtz CH2.2a): a row per level.
            let table_lines = |row: &Row| -> Vec<String> {
                row.table_levels
                    .iter()
                    .enumerate()
                    .map(|(l, t)| {
                        format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {} | {l} \
                             | {:.6} + {:.6}i | {} | {} | {} | {} | {:.4} | {:.2} | {} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            row.ranks,
                            row.threads,
                            t.k_hat.0,
                            t.k_hat.1,
                            t.degree,
                            t.m2l_degree,
                            t.built,
                            t.reused,
                            t.seconds,
                            t.bytes as f64 / 1e6,
                            match row.table_store_bytes {
                                Some(b) => format!("{:.2}", b as f64 / 1e6),
                                None => "–".into(),
                            },
                        )
                    })
                    .collect()
            };
            // The rows of the table "M2L tables by level" (Helmholtz CH2.2b3b): a row per
            // family and level with a part, built or reused.
            let family_lines = |row: &Row| -> Vec<String> {
                let mut lines = Vec::new();
                for family in &row.family_tables {
                    for (l, t) in family.levels.iter().enumerate() {
                        if t.built + t.reused == 0 {
                            continue;
                        }
                        lines.push(format!(
                            "| {} | {} | {kd_string} | {degrees_name} | {} | {} × {} | {} | {l} \
                             | {:.6} + {:.6}i | {} | {} | {} | {} | {:.4} | {:.2} | {} |",
                            workload.name(),
                            problem.len(),
                            setting_name(row),
                            row.ranks,
                            row.threads,
                            family.family.name(),
                            t.k_hat.0,
                            t.k_hat.1,
                            t.degree,
                            t.m2l_degree,
                            t.built,
                            t.reused,
                            t.seconds,
                            t.bytes as f64 / 1e6,
                            match family.store_bytes {
                                Some(b) => format!("{:.2}", b as f64 / 1e6),
                                None => "–".into(),
                            },
                        ));
                    }
                }
                lines
            };
            // The rows of the table "Leaf operators" (Helmholtz CH4.0d3): the run's, and with
            // `--levels` one per level with P2P, P2L or M2P work.
            let operator_lines = |row: &Row| -> Vec<String> {
                let head = format!(
                    "| {} | {} | {kd_string} | {degrees_name} | {}{}{} | {} × {}",
                    workload.name(),
                    problem.len(),
                    setting_name(row),
                    empty_suffix(row),
                    leaf_suffix(row, named),
                    row.ranks,
                    row.threads,
                );
                // Thread-nanoseconds per interaction, as in "Near pairs".
                let per = |seconds: f64, interactions: u64| match interactions {
                    0 => "–".to_string(),
                    n => format!("{:.3}", seconds * row.threads as f64 * 1e9 / n as f64),
                };
                let line =
                    |level: String, p: String, [p2p, p2l, m2p]: [f64; 3], [n, x, w]: [u64; 3]| {
                        format!(
                            "{head} | {level} | {p} | {p2p:.4} | {n} | {} | {p2l:.4} | {x} | {} \
                         | {m2p:.4} | {w} | {} | {} | {} | {} | {} | {:.4} |",
                            per(p2p, n),
                            per(p2l, x),
                            per(m2p, w),
                            row.wx_near[0],
                            row.wx_near[1],
                            row.wx_near[2],
                            row.wx_near[3],
                            row.evaluate,
                        )
                    };
                let sum = |f: &dyn Fn(usize) -> f64| (0..row.levels).map(f).sum::<f64>();
                let total = |f: &dyn Fn(usize) -> u64| (0..row.levels).map(f).sum::<u64>();
                let mut lines = vec![line(
                    "Σ".into(),
                    "–".into(),
                    [
                        sum(&|l| row.p2p_seconds[l]),
                        sum(&|l| row.kind_seconds[l][4]),
                        sum(&|l| row.kind_seconds[l][5]),
                    ],
                    [
                        total(&|l| row.near_interactions[l]),
                        total(&|l| row.far_interactions[l][0]),
                        total(&|l| row.far_interactions[l][1]),
                    ],
                )];
                if arguments.levels {
                    for l in 0..row.levels {
                        let [x, w] = row.far_interactions[l];
                        if row.near_interactions[l] + x + w == 0 {
                            continue;
                        }
                        lines.push(line(
                            l.to_string(),
                            row.degrees[l].to_string(),
                            [
                                row.p2p_seconds[l],
                                row.kind_seconds[l][4],
                                row.kind_seconds[l][5],
                            ],
                            [row.near_interactions[l], x, w],
                        ));
                    }
                }
                lines
            };
            // The errors of the case's Rotation rows by P2P kernel and threads.
            let mut rotation: Vec<((P2pChoice, usize), [f64; 2])> = Vec::new();
            let k = complex_k(&case);
            // `--empty-boxes`, the outermost of the run loops, then `--near-v`, then
            // `--near-wx`.
            let near_wx = &arguments.near_wx;
            let rules: Vec<(bool, VNear, WxNear)> = arguments
                .empty_boxes
                .iter()
                .flat_map(|&empty_boxes| {
                    arguments.near_v.iter().flat_map(move |&near_v| {
                        near_wx
                            .iter()
                            .map(move |&near_wx| (empty_boxes, near_v, near_wx))
                    })
                })
                .collect();
            // `--leaf-size` and `--c-leaf` outside them (Helmholtz CH4.0d3): each a new tree.
            let trees: Vec<(Option<usize>, Option<f64>)> = arguments
                .leaf_sizes
                .iter()
                .flat_map(|&n| arguments.c_leaves.iter().map(move |&c| (n, c)))
                .collect();
            // `--rcr-split` outermost (Helmholtz CH4.0i): no bit depends on it.
            // `--diagonal` outside it (Helmholtz CH4.2b2), each with each `--diagonal-build`
            // (Helmholtz CH4.2c2; `off` once, with the first build), and `auto` with each
            // `--diagonal-costs` (Helmholtz CH4.3b2a).
            let mut diagonals = Vec::new();
            for &diagonal in &arguments.diagonals {
                if diagonal == HelmholtzDiagonal::Off {
                    diagonals.push((
                        diagonal,
                        arguments.diagonal_builds[0],
                        HelmholtzPhiStep::Product,
                        None,
                    ));
                } else {
                    // `--phi-step` inside `--diagonal-build`'s loop (Helmholtz CH4.6a2).
                    for &build in &arguments.diagonal_builds {
                        for &phi in &arguments.phi_steps {
                            if diagonal == HelmholtzDiagonal::Auto {
                                diagonals.extend(
                                    arguments
                                        .diagonal_costs
                                        .iter()
                                        .map(|&c| (diagonal, build, phi, c)),
                                );
                            } else {
                                diagonals.push((diagonal, build, phi, None));
                            }
                        }
                    }
                }
            }
            // `--v-raised` (Helmholtz CH4.3b2d) and inside it `--v-after-plan` (Helmholtz
            // CH4.3b2b), inside `--near-v`'s loop: with the cost model's V rule only, `taken`
            // only with the time rule.
            let mut runs_by_rule = Vec::new();
            for &(diagonal, build, phi, costs) in &diagonals {
                for &rcr in &arguments.rcr_splits {
                    for &tree in &trees {
                        for &rule in &rules {
                            let afters: Vec<VAfterPlan> = if rule.1 == VNear::CostModel {
                                arguments
                                    .v_after_plan
                                    .iter()
                                    .copied()
                                    .filter(|&a| {
                                        a != VAfterPlan::TakenLevels
                                            || diagonal == HelmholtzDiagonal::Auto
                                    })
                                    .collect()
                            } else {
                                vec![VAfterPlan::Off]
                            };
                            let prices = if rule.1 == VNear::CostModel {
                                arguments.v_raised.clone()
                            } else {
                                vec![None]
                            };
                            for &price in &prices {
                                for &after in &afters {
                                    // `--pruning` innermost (Helmholtz CH2.3c), with
                                    // `--near-costs` inside it (Helmholtz CH2.1d3c1).
                                    for &pruning in &arguments.prunings {
                                        for &complex in &arguments.near_costs {
                                            // `--yukawa-v` innermost (Helmholtz CH2.1d3c2).
                                            let yukawa_prices = if rule.1 == VNear::CostModel {
                                                arguments.yukawa_v.clone()
                                            } else {
                                                vec![None]
                                            };
                                            for &yukawa in &yukawa_prices {
                                                runs_by_rule.push((
                                                    diagonal,
                                                    (build, phi),
                                                    costs,
                                                    rcr,
                                                    tree,
                                                    rule,
                                                    (price, after, pruning, (complex, yukawa)),
                                                ));
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let rules = runs_by_rule;
            for (
                diagonal,
                (diagonal_build, phi_step),
                diagonal_costs,
                rcr_split,
                (leaf_size, c_leaf),
                (empty_boxes, near_v, near_wx),
                (v_raised_price, v_after_plan, pruning, (complex_costs, yukawa_v_price)),
            ) in rules
            {
                case.pruning = pruning;
                case.v_raised_price = v_raised_price;
                case.yukawa_v_price = yukawa_v_price;
                case.v_after_plan = v_after_plan;
                case.diagonal = diagonal;
                case.diagonal_build = diagonal_build;
                case.phi_step = phi_step;
                case.diagonal_costs = diagonal_costs;
                case.rcr_split = rcr_split;
                case.max_points_per_leaf = leaf_size;
                case.c_leaf = c_leaf;
                case.empty_boxes = empty_boxes;
                case.near_v = near_v;
                case.near_wx = near_wx;
                for &m2l_run in &arguments.m2l {
                    // `--term` for the Auto entries, `--block` for those and Batched's.
                    let (auto, batched) = match m2l_run {
                        M2lRun::Fixed(HelmholtzM2l::Auto, ..)
                        | M2lRun::Sweep
                        | M2lRun::AutoPlaneWave(_) => (true, true),
                        M2lRun::Fixed(HelmholtzM2l::Batched, ..) => (false, true),
                        _ => (false, false),
                    };
                    let terms = if auto {
                        &arguments.terms[..]
                    } else {
                        &arguments.terms[..1]
                    };
                    let blocks = if batched {
                        &arguments.blocks[..]
                    } else {
                        &arguments.blocks[..1]
                    };
                    let variants = terms
                        .iter()
                        .flat_map(|&term| blocks.iter().map(move |&block| (term, block)));
                    for (term, block) in variants {
                        case.batched_term = term;
                        case.m2l_block_targets = block;
                        for &p2p in &arguments.p2p {
                            for &threads in &arguments.threads {
                                case.p2p = p2p;
                                // `--near-costs complex`: the complex path's constants of the
                                // class the builder reads, the resolved P2P kernel's ISA (scalar
                                // for the reference), so that `complex` and `machine` name one
                                // class.
                                let isa = match p2p.resolve() {
                                    Ok(P2pChoice::Isa(isa)) => isa,
                                    _ => Isa::Scalar,
                                };
                                case.v_costs = complex_costs.then(|| v_costs(isa));
                                case.wx_costs = complex_costs.then(|| wx_costs(isa));
                                case.reference_leaves = arguments.reference_leaves;
                                // The runs of the entry: (setting, mode, crossover, precisions,
                                // reach), one (the exponential M2L's at each reach), or the sweep's
                                // (the first ∞, the others from its degrees), or the scan's
                                // (Rotation first, the levels from its row, each at each reach).
                                let fixed = |m2l, mul_add, max_degree| {
                                    (
                                        m2l,
                                        mul_add,
                                        max_degree,
                                        PlaneWavePrecision::Rule,
                                        None,
                                        None,
                                        None,
                                        None,
                                    )
                                };
                                let raises = &arguments.raises;
                                let mut runs = match m2l_run {
                                    M2lRun::Fixed(m2l, mul_add, max_degree) => {
                                        vec![fixed(m2l, mul_add, max_degree)]
                                    }
                                    M2lRun::Sweep => {
                                        vec![fixed(HelmholtzM2l::Auto, None, Some(usize::MAX))]
                                    }
                                    M2lRun::PlaneWave(precision) => arguments
                                        .reaches
                                        .iter()
                                        .flat_map(|&reach| {
                                            arguments.splits.iter().flat_map(move |&split| {
                                                raises
                                                    .iter()
                                                    .map(move |&raise| (reach, split, raise))
                                            })
                                        })
                                        .map(|(reach, split, raise)| {
                                            (
                                                HelmholtzM2l::PlaneWave,
                                                None,
                                                None,
                                                match precision {
                                                    None => PlaneWavePrecision::Rule,
                                                    Some(q) => PlaneWavePrecision::PerLevel(vec![
                                                            Some(q);
                                                            64
                                                        ]),
                                                },
                                                reach,
                                                split,
                                                None,
                                                raise,
                                            )
                                        })
                                        .collect(),
                                    M2lRun::AutoPlaneWave(min_degree) => arguments
                                        .splits
                                        .iter()
                                        .flat_map(|&split| {
                                            raises.iter().map(move |&raise| (split, raise))
                                        })
                                        .map(|(split, raise)| {
                                            (
                                                HelmholtzM2l::Auto,
                                                None,
                                                None,
                                                PlaneWavePrecision::Rule,
                                                None,
                                                split,
                                                Some(min_degree),
                                                raise,
                                            )
                                        })
                                        .collect(),
                                    M2lRun::PlaneWaveScan(_) => {
                                        vec![fixed(HelmholtzM2l::Rotation, None, None)]
                                    }
                                };
                                let mut next = 0;
                                while next < runs.len() {
                                    let auto_plane_wave;
                                    (
                                        case.m2l,
                                        case.m2l_mul_add,
                                        case.m2l_max_degree,
                                        case.plane_wave,
                                        case.plane_wave_reach,
                                        case.plane_wave_split,
                                        auto_plane_wave,
                                        case.plane_wave_raise,
                                    ) = runs[next].clone();
                                    case.auto_plane_wave = auto_plane_wave.is_some();
                                    case.m2l_plane_wave_min_degree = auto_plane_wave.flatten();
                                    next += 1;
                                    match run(&case, &problem, &oracle, threads, &world) {
                                        Ok(row) => {
                                            let all = *row
                                                .errors
                                                .last()
                                                .expect("an entry over all vectors");
                                            let reference = rotation
                                                .iter()
                                                .find(|(key, _)| *key == (p2p, threads))
                                                .map(|&(_, errors)| errors);
                                            let is_rotation = case.m2l == HelmholtzM2l::Rotation
                                                && case.diagonal == HelmholtzDiagonal::Off;
                                            if root {
                                                print(&row, reference.filter(|_| !is_rotation));
                                                if arguments.levels {
                                                    levels.extend(per_level(&row));
                                                    scratch_rows.extend(scratch_lines(&row));
                                                    diagonal_rows.extend(diagonal_lines(&row));
                                                    time_rows.extend(time_lines(&row));
                                                    yukawa_rows.extend(yukawa_lines(&row));
                                                    kind_rows.extend(kind_lines(&row));
                                                }
                                                left_out.push(left_out_line(&row));
                                                near.extend(near_lines(&row));
                                                leaf_rows.push(leaves_line(&row));
                                                build_rows.push(build_line(&row));
                                                node_memory_rows.extend(node_memory_line(&row));
                                                if arguments.top {
                                                    top_level_rows.extend(top_level_lines(&row));
                                                    top_rows.push(top_line(&row));
                                                }
                                                if arguments.work {
                                                    work_rows.extend(work_lines(&row));
                                                    work_model_rows.push(work_model_line(&row));
                                                    work_rank_rows.extend(work_rank_lines(&row));
                                                }
                                                if prunings_named {
                                                    prune_rows.push(prune_line(&row));
                                                }
                                                if arguments.levels
                                                    || arguments.table_store.is_some()
                                                {
                                                    table_rows.extend(table_lines(&row));
                                                    family_rows.extend(family_lines(&row));
                                                }
                                                leaf_operators.extend(operator_lines(&row));
                                            }
                                            if is_rotation && reference.is_none() {
                                                rotation.push(((p2p, threads), all));
                                            }
                                            if next == 1 {
                                                match m2l_run {
                                                    M2lRun::Sweep => runs.extend(
                                                        sweep_crossovers(&row.degrees)[1..]
                                                            .iter()
                                                            .map(|&d| {
                                                                fixed(
                                                                    HelmholtzM2l::Auto,
                                                                    None,
                                                                    Some(d),
                                                                )
                                                            }),
                                                    ),
                                                    M2lRun::PlaneWaveScan(precision) => {
                                                        let precisions = match precision {
                                                            Some(q) => vec![q],
                                                            None => Precision::ALL.to_vec(),
                                                        };
                                                        for l in plane_wave_levels(&row, k) {
                                                            for &q in &precisions {
                                                                for &reach in &arguments.reaches {
                                                                    let mut named =
                                                                        vec![None; row.levels];
                                                                    named[l] = Some(q);
                                                                    runs.push((
                                                                        HelmholtzM2l::PlaneWave,
                                                                        None,
                                                                        None,
                                                                        PlaneWavePrecision::PerLevel(
                                                                            named,
                                                                        ),
                                                                        reach,
                                                                        arguments.splits[0],
                                                                        None,
                                                                        arguments.raises[0],
                                                                    ));
                                                                }
                                                            }
                                                        }
                                                    }
                                                    _ => {}
                                                }
                                            }
                                        }
                                        Err(error) => {
                                            if root {
                                                eprintln!(
                                                    "{} at kD = {kd_string}: {error}",
                                                    workload.name()
                                                );
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if root {
                eprintln!(
                    "{} kD = {kd_string} {degrees_name}: oracle {oracle_seconds:.1} s",
                    workload.name()
                );
            }
        }
    }
    if root && arguments.levels {
        println!();
        println!("## M2L per level");
        println!();
        println!(
            "| Workload | N | kD | degrees | M2L | ranks × threads | level | p | ran | V pairs \
             | M2L s | ns per pair | waves s | merge and shift s | waves | busy s | shifts s \
             | children s | conversions s | threads busy | boxes | m̂ | visits | columns per read \
             | blocks | waves ε |"
        );
        println!(
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: \
             | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- \
             | ---: |"
        );
        for line in &levels {
            println!("{line}");
        }
        println!();
        println!("## Diagonal-form scratch");
        println!();
        println!(
            "Per level with V pairs, as if every V pair ran the diagonal form (Helmholtz CH4.1b; \
             `scratch_shape` in f64 at the level's degree and the run's threads): the most \
             targets with a V row and distinct V sources on one rank, the rank's budget (8 GiB \
             per node over the ranks per node by default, `--diagonal-budget`), the most MiB of a \
             rank's source signatures and of its whole scratch (among the ranks that fit; under \
             `--node-tables node` without the conversions, which count once per node, Helmholtz \
             CH8.0c1), the fewest targets per chunk, the most chunks, and the ranks whose scratch \
             does not fit (RCR there)."
        );
        println!();
        println!(
            "| Workload | N | kD | degrees | M2L | ranks × threads | level | p | targets | sources \
             | budget MiB | sources MiB | scratch MiB | chunk | chunks | over budget |"
        );
        println!(
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: \
             | ---: | ---: | ---: |"
        );
        for line in &scratch_rows {
            println!("{line}");
        }
    }
    if root {
        println!();
        println!("## Empty boxes");
        println!();
        println!(
            "| Workload | N | kD | degrees | M2L | ranks × threads | rule | boxes without targets \
             | their V | X | W | L2L | V without sources | W | M2M | V pairs | remote multipoles |"
        );
        println!(
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: \
             | ---: | ---: | ---: | ---: |"
        );
        for line in &left_out {
            println!("{line}");
        }
        println!();
        if !time_rows.is_empty() {
            println!("## Time rule");
            println!();
            println!(
                "Per level with V pairs of a run with the diagonal form (Helmholtz CH4.3b1): the \
                 degree run, k a = Re(k) √3 r_l, the bound's classes at the FMM's tolerance (at \
                 the degree run: a level the waves raise keeps its resolving degree under the \
                 time rule, Helmholtz CH4.3b2a) and those taken, the M2L that ran and its \
                 seconds, the time rule's model of the level (seconds: thread-ns over ranks × \
                 threads, on the agreed shape) with the bound's classes diagonal and by RCR at \
                 the degree run, and by the waves at their degree, the model's diagonal level \
                 over the measured M2L, and the model's choice without the scratch budget \
                 (nothing from below k a = 2.8; on a level with Auto's waves, or one the rule \
                 took from them, the waves unless the form beats them, then the cheaper of the \
                 form and RCR; elsewhere the form or \"other\", the level's own M2L)."
            );
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | level | p | k a \
                 | bound classes | classes | ran | M2L s | model diagonal s | model RCR s \
                 | model waves s | model diagonal ÷ M2L s | model's choice (no budget) |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- \
                 | ---: | ---: | ---: | ---: | ---: | --- |"
            );
            for line in &time_rows {
                println!("{line}");
            }
            println!();
        }
        if !yukawa_rows.is_empty() {
            println!("## Yukawa's waves");
            println!();
            println!(
                "Per candidate level of Auto on Yukawa (Helmholtz CH2.1d3b, \
                 `HelmholtzOperator::yukawa_wave_choice`): the degree run, the waves' degree p_w, \
                 their count per direction W, the V pairs, the M2L the level runs without them \
                 (Yukawa's Batched rule at the degree given), the cost model's waves and that \
                 M2L (seconds: thread-ns over ranks × threads, on the agreed shape), the model's \
                 choice, the M2L that ran and its seconds."
            );
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | level | p | p_w | W \
                 | V pairs | other | model waves s | model other s | choice | ran | M2L s |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- \
                 | ---: | ---: | --- | --- | ---: |"
            );
            for line in &yukawa_rows {
                println!("{line}");
            }
            println!();
        }
        if !diagonal_rows.is_empty() {
            println!("## Diagonal M2L");
            println!();
            println!(
                "Per level with the diagonal form (Helmholtz CH4.2b2): its classes of 34, the V \
                 pairs on the diagonal form and on RCR (summed over the ranks), the level's M2L \
                 seconds and ns per pair, the S → F pass's and the targets' pass's wall seconds, \
                 the thread-seconds of S → F, the pairs, F → R and the RCR pairs (each the \
                 slowest rank's), the conversions S → F and F → R (summed), their rate per \
                 thread in GF/s (2 × multiply-adds per conversion; one rank only), and the build of the \
                 level's transfer functions and conversions (seconds), and the φ step the level \
                 ran (Helmholtz CH4.6a2; under rustfft the GF/s are the product's multiply-adds \
                 over rustfft's time, a product-equivalent rate), and under the signatures per \
                 node (Helmholtz CH8.0c2a) the S → F pass's seconds outside a rank's own S → F \
                 (the node's barriers and waits; the slowest rank's)."
            );
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | level | p | classes \
                 | diagonal pairs | RCR pairs | M2L s | ns per pair | S → F pass s \
                 | targets pass s | S → F thread-s | pairs thread-s | F → R thread-s \
                 | RCR thread-s | S → F | F → R | S → F GF/s | F → R GF/s | transfer build s \
                 | conversions build s | φ | barriers s |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: \
                 | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: \
                 | ---: | ---: | --- | ---: |"
            );
            for line in &diagonal_rows {
                println!("{line}");
            }
            println!();
        }
        println!("## Near pairs");
        println!();
        println!(
            "| Workload | N | kD | degrees | M2L | ranks × threads | level | V pairs offered \
             | converted | V pairs | remote multipoles | source points sent | received | P2P s \
             | near interactions | ns per interaction | M2L s | evaluate s | crossover \
             | after the plan | leaves, V entries counted |"
        );
        println!(
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: \
             | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
        );
        for line in &near {
            println!("{line}");
        }
        println!();
        println!("## Leaves");
        println!();
        println!(
            "| Workload | N | kD | degrees | M2L | ranks × threads | leaf size | c_leaf | levels \
             | leaf level | leaves | occupied | occupied/leaves by level | N per occupied \
             | largest p | P2P s | P2P share | M2L s | P2L s | M2P s | P2M, M2M, L2L, L2P s \
             | X entries | W entries | Re(k) r bound | ÷ c_leaf | build s | evaluate s | φ | ∇φ |"
        );
        println!(
            "| --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- \
             | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: \
             | ---: | ---: | ---: | ---: | ---: |"
        );
        for line in &leaf_rows {
            println!("{line}");
        }
        println!();
        if !kind_rows.is_empty() {
            println!("## Translations and leaf expansions");
            println!();
            println!(
                "Per level with work of P2M, M2M, L2L or L2P: the seconds of each kind's level \
                 calls (the slowest rank's; M2M and L2L each into the level's boxes, M2M from \
                 their children, L2L from their parents), with the level's boxes, its M2L and \
                 that M2L's seconds."
            );
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | level | p | boxes | ran \
                 | P2M s | M2M s | L2L s | L2P s | M2L s |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: | --- | ---: | ---: \
                 | ---: | ---: | ---: |"
            );
            for line in &kind_rows {
                println!("{line}");
            }
            println!();
        }
        println!("## Leaf operators");
        println!();
        println!(
            "| Workload | N | kD | degrees | M2L | ranks × threads | level | p | P2P s \
             | near interactions | ns per interaction | P2L s | X interactions | ns per X \
             | M2P s | W interactions | ns per W | W pairs offered | converted \
             | X pairs offered | converted | evaluate s |"
        );
        println!(
            "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: \
             | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
        );
        for line in &leaf_operators {
            println!("{line}");
        }
        println!();
        println!("## Build");
        println!();
        println!(
            "| Workload | N | kD | degrees | M2L | ranks × threads | build s | {} s | evaluate s \
             | checksum | {} s |",
            BUILD_PARTS[..BUILD_PARTS_BEFORE_EVALUATE].join(" s | "),
            BUILD_PARTS[BUILD_PARTS_BEFORE_EVALUATE..].join(" s | ")
        );
        println!(
            "| --- | ---: | --- | --- | --- | --- | ---: | {}---: | --- | {}",
            "---: | ".repeat(BUILD_PARTS_BEFORE_EVALUATE),
            vec!["---: |"; BUILD_PARTS.len() - BUILD_PARTS_BEFORE_EVALUATE].join(" ")
        );
        for line in &build_rows {
            println!("{line}");
        }
        if !node_memory_rows.is_empty() {
            println!();
            println!("## Node memory");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | tables | nodes | ranks \
                 | samples | Pss before GB | Pss peak GB | Pss end GB | peak growth GB \
                 | end growth GB | Σ VmHWM GB | used peak growth GB | used end growth GB | shared \
                 | evaluate s | checksum |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: \
                 | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- |"
            );
            for line in &node_memory_rows {
                println!("{line}");
            }
        }
        if !top_rows.is_empty() {
            println!();
            println!("## Top and stores per level");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | cut | level | values per box \
                 | held max | top boxes | top MiB | top written MiB max | multipoles MiB max \
                 | locals MiB max | stores MiB node max | received MiB max | signature / multipole \
                 | as signatures MiB max | ghost locals MiB max | checksum | locals saved MiB max \
                 | window ghosts max |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: \
                 | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |"
            );
            for line in &top_level_rows {
                println!("{line}");
            }
            println!();
            println!("## Top and stores per rank and node");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | cut | nodes | ranks per node \
                 | top boxes | top MiB rank max | top MiB node max | stores MiB rank max \
                 | stores MiB node max | top / stores, node | Pss peak GB | top / Pss peak \
                 | evaluate s | checksum | top cap bytes rank | top buffer bytes rank | top threshold \
                 | exchange MiB received | exchange messages received | exchange buffers MiB rank max \
                 | exchange buffers MiB node max | routing | exchange held MiB rank max \
                 | exchange held MiB node max | buffers |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: \
                 | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: \
                 | ---: | --- | ---: | ---: | --- |"
            );
            for line in &top_rows {
                println!("{line}");
            }
        }
        if !work_rows.is_empty() {
            println!();
            println!("## Work per level and kind");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | level | p | ran | kind \
                 | count | V boxes | seconds | ns per unit | barriers s | model ns per unit \
                 | modelled s |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | ---: | ---: | --- | --- | ---: | ---: | ---: \
                 | ---: | ---: | --- | ---: |"
            );
            for line in &work_rows {
                println!("{line}");
            }
            println!();
            println!("## Work model");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | compute max s | compute min s \
                 | compute mean s | measured max / mean | deviation, pairs | modelled max / mean, pairs \
                 | deviation, boxes | modelled max / mean, boxes | evaluate s | checksum \
                 | net max s | net max / mean | deviation, model | modelled / measured, model \
                 | modelled max / mean, model | cut | global modelled s max | global + per-call spread s \
                 | per-call s max | modelled max s | routing | global locals | boxes left | locals copied |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: \
                 | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- \
                 | --- | ---: | ---: |"
            );
            for line in &work_model_rows {
                println!("{line}");
            }
            println!();
            println!("## Work model per rank");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | rank | net s | modelled s \
                 | modelled / net | barriers s | P2M | M2M | M2L | P2L | L2L | L2P | M2P | P2P \
                 | global modelled s | per-call s |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: \
                 | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
            );
            for line in &work_rank_rows {
                println!("{line}");
            }
        }
        if !prune_rows.is_empty() {
            println!();
            println!("## Pruning");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | θ_D | leaf level | pruned \
                 | remote multipoles | on pruned levels | share | pruned tables MB \
                 | pruned tables thread-s | tables thread-s | build s | evaluate s | φ | ∇φ \
                 | checksum |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: \
                 | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |"
            );
            for line in &prune_rows {
                println!("{line}");
            }
        }
        if !table_rows.is_empty() {
            println!();
            println!("## RCR tables by level");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | level | k̂_l | p | q \
                 | built | reused | thread-s | MB | store MB |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: \
                 | ---: | ---: | ---: |"
            );
            for line in &table_rows {
                println!("{line}");
            }
        }
        if !family_rows.is_empty() {
            println!();
            println!("## M2L tables by level");
            println!();
            println!(
                "| Workload | N | kD | degrees | M2L | ranks × threads | family | level | k̂_l | p \
                 | q | built | reused | thread-s | MB | store MB |"
            );
            println!(
                "| --- | ---: | --- | --- | --- | --- | --- | ---: | --- | ---: | ---: | ---: \
                 | ---: | ---: | ---: | ---: |"
            );
            for line in &family_rows {
                println!("{line}");
            }
        }
    }
    if root && let Some((bytes, how)) = resident_memory() {
        println!();
        // Since Helmholtz CH4.4a every run resets the peak before its build
        // (`helmholtz_accuracy::reset_peak_resident`), so on Linux this is the last run's.
        println!(
            "Rank 0: {:.0} MB {how}{}.",
            bytes / 1e6,
            if cfg!(target_os = "linux") {
                ", since the last run's build (the peak is reset before each build)"
            } else {
                ""
            }
        );
    }
}

/// The name of a [`MultipoleBuffers`] in the tables (Helmholtz CH8.8): `--multipole-buffers`'s.
fn buffers_name(buffers: MultipoleBuffers) -> &'static str {
    match buffers {
        MultipoleBuffers::PerLevel => "per-level",
        MultipoleBuffers::Shared => "shared",
    }
}
