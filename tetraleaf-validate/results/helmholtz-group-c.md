# Helmholtz group C: the build's costs, the time rule at many ranks per node, the form choice

Group C of the roadmap's merged groups (`docs/helmholtz/roadmap.md`, "The merged groups"): CH4.7b2c, CH4.7b2d2, CHA.13a,
CHA.7d5, CH4.3f, CH4.7b2b, CH4.7c. Record `docs/helmholtz/tasks/group-c.md` (plan, decisions taken as recommended,
checkpoints). Branch `tbetcke/h-group-c`.

## 0. Summary

- **CH4.3f.** Kathleen's drift within a launch is NUMA placement: a later build's pages land 85–94 % on node 0 at 1 × 40,
  its evaluation up to 1.23× slower; a rank per socket has none (§2). At many ranks per node each rank converts its
  ghosts' waves (W3 at kD = 500's level 4 at 40 × 1: 672 sources for 104 targets), and at p_w ≥ 41 each source costs
  1.4–2.9× more: the time rule's price per source a rank computes is an opt-in (`rank_wave_sources`; 40 × 1: 23.76 →
  6.59 s), since the default may not read the partition (constraints 2 and 9) (§3). On NEON the waves' own unit is far low
  at iprec 3 (CH4.7d).
- **CHA.13a.** Measured apart the diagonal pair has no step at q ≥ 90; RCR grows past q³ from p ≈ 50 (x86 and NEON). The
  cut's model carries that growth in its diagonal step: two measures, kept (§4, §9).
- **CH4.7b2c.** The waves' build takes the quadratures the operator counted: the tables bit for bit, their part about
  halved on CH4.5's large cases at 4 × 10 and 4 × 18 (§5, §9).
- **CH4.7b2d2.** A tree of depth ≤ 1 builds without the box counts and the near rules' prices, bit for bit; the flagged
  depth-1 trees build in 0.914–0.927 of `main`'s (§6, §9).
- **CHA.7d5.** NEON's small diagonal levels priced by a cache term in place of the q step (held out 0.158 against 0.246)
  (§7).
- **CH4.7b2b.** `FormChoice::Matrices { 1 }` (the build weighed on Batched's levels at one evaluation) is the default on
  AVX-512, AVX2 and NEON; `Build` and `BuildDecided` fail the adoption rule. Six of the nine flagged runs now beat FMM3D's
  call (§8).
- **CH4.7c.** A9 considered; A11: 128 points per leaf on NEON evaluates 5–18 % faster and builds 1.3–1.8× slower, so 256
  wins one solve on W1 and W2 at kD = 250–1000 against CH4.0d3's other set: recorded, CH4.7e (§10).
- Laplace untouched.

## 1. Setup

- **Kathleen** (x86: AVX-512, and AVX2 by `--p2p avx2`): one node of 2 × 20 Xeon Gold 6248 cores in `singlenode`, nodes
  c11b-004 and c11b-013 excluded; jobs 693614 (drift, node-c11a-037), 693616 (CH4.7b2c A/B, node-c11a-079), 693617
  (`ranks`, node-c11a-037), 693618 (`isolate`, node-c11a-079), 693628 (CH4.7b2d2 A/B, depth 0), 693631 (CH4.3f
  verification), 693632 (CH4.7b2d2 A/B, depth ≤ 1), 693633, 693641, 693643 (CH4.7b2b's campaigns on the branch with the
  source price on), 693648 (the final campaign, `rules` against `matrices`, 0f8e9ee0), and the checks (§11).
- **locust** (NEON: GH200, 72 Grace cores): the quiet gate of `group-c-runs.sh` (`GATE=1`), `group-c-locust.sh`.
- Release builds, BLAS at one thread, `helmholtz_accuracy --levels`; `--settings defaults` (every library default)
  unless a stage names CH4.3b2c's settings; times are the slowest rank's; errors the relative ℓ2 of φ and ∇φ against the
  sampled direct sum (1,000 samples). Binaries: `main` (a9364c46's code), and the branch at each member's commit
  (`b2c` 1430ef93, `d2` 9f2f7168, `c3f` 08cec142, `d2b` c1227692, `camp` 5b461979).
- Scripts: `tools/helmholtz/tasks/group-c-runs.sh` (stages `drift`, `ranks`, `isolate`, `ab`, `campaign`, `leaves`, `cache`),
  `group-c-tables.py` (`drift`, `ab`, `cache`), `group-c-locust.sh`; CH4.3b1's `ch4-3b1-fit.py` for the isolated units,
  CHA.7d3's `cha-7d3-fit.py` for the cost model. Raw outputs: `~/projects/fmm-archive/kathleen/group-c/`,
  `~/projects/fmm-archive/locust/group-c/`.

## 2. CH4.3f: Kathleen's drift within a launch

`group-c-runs.sh drift` (job 693614; `main`'s binary): W3 at N = 10⁶, kD = 200, CH4.3b2c's settings, `--diagonal
off,off,off,off` (the same setting four times, a build each), three rounds; the sampler beside each launch records
`numastat -p` of the example's processes. Evaluation seconds, medians over the rounds, and node 0's share of the pages:

| ε | layout | evaluate s, the four builds in launch order | last ÷ first | node 0 share |
| --- | --- | --- | ---: | ---: |
| 10⁻⁶ | 1 × 40 | 1.790, 2.200, 2.370, 2.140 | 1.196 | 0.91 |
| 10⁻⁶ | 2 × 20 | 1.760, 1.760, 1.750, 1.770 | 1.006 | 0.50 |
| 10⁻⁶ | 1 × 40, `numactl --interleave=all` | 1.900, 1.920, 1.990, 1.940 | 1.021 | 0.51 |
| 10⁻⁶ | 1 × 40, one build, 4 evaluations | 1.780 | – | 0.70 |
| 10⁻⁸ | 1 × 40 | 2.240, 2.680, 2.740, 2.765 | 1.234 | 0.85 |
| 10⁻⁸ | 2 × 20 | 2.260, 2.285, 2.265, 2.270 | 1.004 | 0.50 |
| 10⁻⁸ | 1 × 40, `numactl --interleave=all` | 2.335, 2.375, 2.345, 2.410 | 1.032 | 0.49 |
| 10⁻⁸ | 1 × 40, one build, 4 evaluations | 2.210 | – | 0.73 |

The drift is the placement of a later build's memory. A launch of one build keeps 70–73 % of its pages on node 0 and
evaluates as fast as a rank per socket; each further build in the process lands 85–94 % on node 0 (the pages the
process freed and reuses, first touched by the build's thread there) and evaluates up to 1.23× slower; with a rank per
socket nothing drifts and interleaving removes the drift at 4–6 % of every build. Within one build the evaluations do
not drift. The plan's reading holds (≥ 1.05× at 1 × 40, ≤ 1.03× at 2 × 20 and interleaved, the pages on one node).
Consequence for the record: Kathleen's rule of one setting per launch (the skill's, CH4.3b2c §6) now has its cause;
CH4.3b2c's §6 and CH4.3b2b's "later runs slower" are this effect. No library change (decision 5 of the record); a first
touch of the build's stores on the pool's threads is a roadmap line.

## 3. CH4.3f: the waves at many ranks per node

`group-c-runs.sh ranks` (job 693617, `main`): W3 at N = 10⁶ and W1, kD = 500, at 1 × 40, 2 × 20, 4 × 10 and 40 × 1, one
setting per launch (§2): the defaults, `--diagonal off` and `--diagonal-costs form`. Per waves level, the source pass
("waves s": the sources' outgoing waves) per distinct source box of the busiest rank ("Diagonal-form scratch"'s sources,
ghosts included) and merge and shift per target box, thread-ms (`--diagonal off`):

| case | level, p_w | layout | targets / sources (busiest rank) | source pass per source | merge and shift per target |
| --- | --- | --- | --- | ---: | ---: |
| W3 kD = 500, 10⁻⁸ | 4, 45 | 1 × 40 | 4096 / 4096 | 8.67 | 16.12 |
| | | 2 × 20 | 2048 / 2560 | 9.02 | 16.04 |
| | | 4 × 10 | 1024 / 1600 | 15.57 | 15.99 |
| | | 40 × 1 | 104 / 672 | 25.17 | 13.44 |
| W1 kD = 500, 10⁻⁸ | 4, 45 | 1 × 40 | 1160 / 1160 | 9.64 | 17.48 |
| | | 40 × 1 | 32 / 181 | 18.74 | 12.92 |
| | 5, 32 | 1 × 40 | 4760 / 4760 | 2.96 | 4.96 |
| | | 40 × 1 | 128 / 410 | 3.48 | 4.71 |
| W1 kD = 500, 10⁻⁶ | 4, 41 | 1 × 40 | 1160 / 1160 | 6.24 | 11.96 |
| | | 40 × 1 | 32 / 181 | 10.58 | 9.27 |
| | 5, 26 | 1 × 40 / 40 × 1 | 4760 / 4760; 128 / 416 | 1.63; 1.65 | 2.83; 2.71 |
| | 6, 17 | 1 × 40 / 40 × 1 | 16333 / 14825; 433 / 795 | 0.68; 0.59 | 1.05; 1.01 |

**The explanation** (CH4.3b2c §8's 20.5 s against 2.5 s): each rank computes the outgoing waves of every distinct source
of its V rows, its ghosts included, so at 40 × 1 the ranks together convert several times the level's boxes (the busiest
rank of W3's level 4: 672 sources for its 104 targets); and at p_w ≥ 41 each source box costs 1.7–2.9× more at 40 × 1
(1.4–1.8× at 4 × 10) than at 1 × 40, where one copy of the level's waves tables serves every thread while 40 ranks read
40 copies. Merge and shift per target does not change with the layout, nor does the source pass at p_w ≤ 32. The time
rule priced the waves per target box, so at 40 × 1 it kept them on W3's level 4 (the defaults 22.27 s against the
form's 5.18 s).

**The model** (08cec142, made opt-in at a6fb0a25): `DiagonalShape::sources`, each rank's distinct V sources summed over the
ranks, and the waves priced at `unit(p_w) × (σ · sources + (1 − σ) · targets)`, σ = `PLANE_WAVE_SOURCE_SHARE` = 0.36, the
source pass's share measured at 1 × 40 (0.34–0.39 over the eight levels above). At one rank on a level whose boxes hold
sources and targets the price is the old one. The per-source slowdown at large p_w and many ranks per node is not
modelled (stated). **An opt-in** (`HelmholtzTuning::rank_wave_sources`, the harness's `--wave-sources ranks`; decision
11): the summed sources depend on the partition, and a per-level M2L decision may not read a rank's share of the boxes
(proposal §2, constraint 9), which keeps P ranks bit for bit the one-rank FMM (constraint 2). The self-review found it;
the default prices per target as before, so CH4.3f's "read from the rank's share" holds for the opt-in, not the
defaults. The advice for many ranks per node stands: a few ranks per node with threads, or the opt-in.

**The verification** (job 693631, the branch at 08cec142, where the price was on by default, against `main`'s `ranks`: the
opt-in's verification; build plus one evaluation, s, one
launch each; the best of the forced settings either side):

| case | layout | `main`: defaults / off / form | branch: defaults / off / form | branch defaults ÷ best | level 4 under the defaults |
| --- | --- | --- | --- | ---: | --- |
| W3 kD = 500, 10⁻⁸ | 1 × 40 | 9.62 / 14.86 / 9.52 | 9.81 / 15.68 / 9.70 | 1.03 | waves → waves |
| | 2 × 20 | 8.37 / 14.42 / 7.36 | 7.51 / 14.67 / 7.52 | 1.02 | waves → form |
| | 4 × 10 | 8.45 / 14.49 / 6.66 | 6.87 / 15.07 / 6.78 | 1.03 | waves → form |
| | 40 × 1 | 23.76 / 31.38 / 6.46 | 6.59 / 31.17 / 6.63 | 1.02 | waves → form |
| W1 kD = 500, 10⁻⁶ | 1 × 40 … 40 × 1 | 5.56, 4.40, 3.64, 3.16 (defaults) | 5.82, 4.54, 3.70, 3.24 | 1.02–1.03 | form → form |
| W1 kD = 500, 10⁻⁸ | 1 × 40 … 40 × 1 | 7.55, 6.31, 5.46, 5.07 | 7.61, 6.51, 5.68, 5.26 | 0.99–1.04 | form → form |

Under the price every setting's default lies within 1.04× of the best; W3's 40 × 1 3.6× faster. CH4.3b2c §5's dense-level misses at one rank
per node (3.5 % and 2.2 % of the levels' time) are superseded by CH4.7b1c's scoring of today's rule (52/53 AVX-512 levels
within 1.05×, the misses the waves at ε ≤ 10⁻⁷, CH4.7b2b's Also): closed. locust's 1 × 72 … 72 × 1: §9.

## 4. CHA.13a: the two cost models' diagonal pair

`group-c-runs.sh isolate` (job 693618, `main`): W1 at kD = 100, 200, 500, 1000 (10⁻⁶) and 200, 500 (10⁻⁸), W3 at
N = 10⁶, kD = 200 and 500 (10⁻⁶, 10⁻⁸), 1 × 40, the form forced where a class passes (`--diagonal-costs form`) and RCR
forced (`--diagonal-costs rcr`), three rounds; `ch4-3b1-fit.py fit` on the outputs (the "Diagonal M2L" table's S → F,
F → R and pair thread-seconds; RCR's level seconds × threads over its pairs).

The units refitted on this set against today's `DIAGONAL_COSTS_X86` (ns, a q² + b q³): S → F [351.3, 2.875] (today
[383, 2.3]), F → R [278.4, 6.511] ([313, 5.85]), the pair [21.51, 0.6695] ([28.1, 0.548]), RCR [0, 7.156] ([0, 8.4]).
Measured ns per q³, by degree (each launch's level):

| p | 15–45 | 59–76 | 129–135 | 241 |
| --- | --- | --- | --- | --- |
| the diagonal pair | 0.72–1.95 | 0.58–1.15 | 0.71–1.22 | 0.48–0.59 |
| RCR's pair | 5.8–8.8 | 7.0–8.7 | 9.5–12.0 | 12.8–13.5 |

**The cause.** The isolated diagonal pair has no step at q ≥ 90; RCR's pair grows past q³ from p ≈ 50 (its tables per
level outgrow the caches). The cut's model (`HelmholtzCosts`, CHA.7d3) is fitted per rank at 40 and 72 ranks per node on
whole levels: a level with the form runs RCR on its other classes too, and its diagonal step at q ≥ 90 (the fit set's
coarse W1 levels at kD ≥ 450) carries what those levels cost beyond the model's q³ RCR and per-box terms, not the pair.
The time rule (`DiagonalCosts`) prices whole level calls at one rank per node from the parts measured apart. So the two
models measure different things, and their diagonal-over-RCR prices differ by 1.4–4.2×.

**Decision** (taken as recommended, decision 8 of the record): the difference kept and stated as two measures; no refit.
Pricing RCR's growth in the time rule changes no choice: on every level of this set where a class passes, the form beat
RCR 1.15–11× (form ÷ RCR 0.09–0.87, W3 at kD = 500's level 5 at p = 26 the one exception at 0.008 s against 0.001 s), and
the rule already gives those levels the form. `the_two_models_price_the_pairs_alike` keeps its band [1, 5] with this
record named in its docs. NEON's isolate: §9.

## 5. CH4.7b2c: the counted quadrature handed to the build

`PlaneWaveM2l::build` takes a `counted` slice; the operator's wave-count cache keeps the quadratures and hands them on;
the builder's count of Yukawa's raised levels seeds that cache. Tables' `print_the_hashes` identical to `main`'s.
`group-c-runs.sh ab` (job 693616, `main` against the branch at 1430ef93, A B B A A B, three launches each): every checksum
`main`'s.

| case | split | the waves' tables part, ms `main` → branch | build, branch ÷ `main` |
| --- | --- | --- | ---: |
| W1 kD = 100, 10⁻⁸ | 4 × 10 | 15.1 → 7.6 | 0.961 |
| W3 kD = 100, 10⁻⁶ | 4 × 10 | 10.8 → 3.9 | 0.995 |
| W3 kD = 100, 10⁻⁸ | 4 × 10 | 34.3 → 13.5 | 0.987 |
| W1 kD = 100, 10⁻⁶ | 4 × 10 | 0.29 → 0.28 | 0.992 |
| flagged runs | their splits | unchanged | 0.98–1.02 (spread) |
| flagged runs, `--form-choice build` | their splits | unchanged | 0.98–1.00 |

Under the defaults the assigned `Global` locals' weights counted these quadratures first (the "replan" part, unchanged);
the build now takes them. locust's 4 × 18: §9.

## 6. CH4.7b2d2: the build without a far field

A tree of depth at most 1 (one leaf, or the root's children: every box touches every other, no V, W or X pair) builds
without the box counts' exchange and the near rules' prices (`HelmholtzFmmBuilder::far_field`), and no level without
waves builds the merge's geometry (every tree); the evaluator's P2P is the direct sum and stays. The trusted path is
`HelmholtzTuning::far_steps_everywhere`; `helmholtz_fmm`'s `check_one_leaf` holds the output to it bit for bit at 1, 2
and 4 ranks (complex k with rank 0 empty, real k, separate targets, Yukawa; depth 0 and depth 1). CH4.7a's "one-leaf"
flagged runs are depth 1 (8 leaves on level 1).

`ab` (job 693632, `main` against c1227692, three launches each; every checksum `main`'s), ms:

| case | split | build `main` → branch | counts | evaluator | build ÷ |
| --- | --- | --- | --- | --- | ---: |
| W1 kD = 10, 10⁻³ | 2 × 20 | 3.14 → 2.87 | 0.81 → 0.16 | 0.41 → 0.88 | 0.914 |
| W2 kD = 10, 10⁻³ | 4 × 10 | 4.66 → 4.32 | 1.13 → 0.31 | 0.68 → 1.22 | 0.927 |

The skipped exchange was the ranks' first point-to-point contact: Open MPI connects lazily, so the evaluator's first
exchange now pays it (0.47 and 0.54 ms). What remains (settings 0.27, octree 0.41, routes 0.22, operator 0.52 with the
leaf tables, the evaluator) a direct sum on several ranks needs too; a second evaluation path for at most the ~0.5 ms of
the operator was not taken (decision 6). W1 at kD = 10 stays 1.8× FMM3D's 2.67 ms call (ours 2.87 + 1.94 ms): its
evaluation runs at one thread under the points cap (796 points).

## 7. CHA.7d5: NEON's small diagonal levels

CHA.7d3's NEON fit files (`~/projects/fmm-archive/locust/cha-7d{2,3}/`) refitted by `cha-7d3-fit.py`'s M2L group under
each candidate of the diagonal family, held out against CHA.7d3's `ver-w1-300`, `ver-w1-700` and this group's W1 at
kD = 250, 350, 400 (`group-c-runs.sh cache`, locust 72 × 1, two rounds; `main`'s binary: the measured times are the input).
`group-c-tables.py cache`: the M2L diagonal part's measure Σ |modelled − measured| / Σ measured.

| weights | candidate | K | fit set | held out | held out per file, M2L modelled ÷ measured (250, 300, 350, 400, 700) |
| --- | --- | ---: | ---: | ---: | --- |
| time (CHA.7d3's) | step at q ≥ 90 (today's) | 90 | 0.072 | 0.246 | 1.33, 1.22, 1.54, 1.46, 1.05 |
| time | cache | 1.76 × 10⁶ | 0.095 | **0.158** | 1.11, 1.15, 1.30, 1.26, 1.02 |
| cases | step | 90 | 0.127 | 0.246 | 1.11, 1.00, 1.23, 1.12, 0.88 |
| cases | cache | 1.76 × 10⁶ | 0.096 | 0.222 | 1.14, 1.16, 1.29, 1.18, 1.00 |

The reading fixed before the runs (time weights, the lower held-out measure over the W1 files) takes the cache term:
`HelmholtzCosts::diagonal_cache` [10.4363, 1764360] per diagonal pair where the level's boxes with a V row
(`LevelWork::v_boxes`, the summed shapes) × q² reach K, NEON's RCR and diagonal constants refitted with it (rotation 2.53958,
box [0, 14.8668], pair [3.56835, 0.228665], step off), the Batched, Dense and waves constants kept. Over the whole M2L group
held out: 0.170 against 0.257. The cost: the fit set's RCR rows move 0.029 → 0.099 (2 % of its M2L seconds). Both
candidates still over-model kD = 250–400 by 1.1–1.5×. The term reads the summed boxes, not a node's share (the fit set's
one node, where they agree), so no decision reads the partition; on several nodes it overstates the signatures per node
(stated). The two models' relation on NEON narrows to 1.31 (1.38–2.43 before; §4's test).

## 8. CH4.7b2b: the rule as the default

**The model.** One planned build model (`HelmholtzOperator::planned_builds`: quadrature, the form's tables, RCR's M2L
tables per level) serves the form choice and the pool's work cap; the form choice prices a waves level without the
quadrature its own pricing counted (CH4.7b2c hands it to the build) and the diagonal form with the RCR tables it builds
too, at its planned degree. The pool's caps (x86's 8 ms per thread, AVX2's and NEON's points cap) read the same totals as
before (`PlannedBuild::total`), so they stand.

**The candidates** (decision 9, its reading fixed before the `matrices` runs): `Build` (CH4.7b2a's rule), `BuildDecided`
(a level moves only where the evaluation alone keeps the form: the Also's restriction to build-decided levels) and
`Matrices` (Batched's levels alone, added after `Build`'s first AVX-512 rounds showed its losses all moves of the diagonal
form). `group-c-runs.sh campaign`, `--settings defaults --levels`, one setting per launch, three rounds (in turn, reversed,
rotated); `group-c-tables.py campaign`: build plus one evaluation over `rules`' (today's default), the medians.

| class | candidate | geometric mean, flagged runs and the six rows | largest large case | moved cases within ε | adoption |
| --- | --- | ---: | ---: | --- | --- |
| AVX-512 | `Build` | 0.633 | 1.040 (W1 kD = 100, 4 × 10: its diagonal moves) | yes | fails |
| AVX-512 | `BuildDecided` | 1.011 | 1.020 | yes | fails |
| AVX-512 | `Matrices` (final binary, 0f8e9ee0) | **0.636** | 1.025 | yes | **passes** |
| AVX2 | `Build` | 0.555 | 1.057 | yes | fails |
| AVX2 | `BuildDecided` | 1.017 | 1.010 | yes | fails |
| AVX2 | `Matrices` (final binary) | **0.574** | 1.002 | yes | **passes** |
| NEON | `Build` | 0.726 | 1.104 (W3 kD = 100: its waves level 6 to RCR) | yes | fails |
| NEON | `BuildDecided` | 1.060 | 1.014 | yes | fails |
| NEON | `Matrices` (final binary) | **0.699** | 1.014 | yes | **passes** |

The moves `Matrices` makes (each case's levels from Batched to RCR, every launch): W2 at kD = 30's level 4, W3 at
kD = 10's level 2 (0.35–0.54 on x86, 0.22–0.43 on NEON), the sphere's and the cube's levels 2–4 (0.44, 0.58); errors
equal to `rules`' to the printed digits (worst 0.26 ε). The record of the reading's history: the first `matrices` rounds
ran on a binary where every setting but `rules` paid the pricing on trees it could not move (1–4 ms on Kathleen's W1 at
kD = 30 and 100, about 10 ms on locust's W2 and W3 at kD = 10, 10⁻⁶: the large-case guard tripped at 1.077 on a case with
no level moved); `Matrices` now returns before any pricing on a tree without a Batched level (0f8e9ee0), and the final
rounds read on it. AVX2's first rounds also tripped the guard on an unmoved case (1.056); five further rounds read 1.018.
Both reruns are deviations of the reading's data, not of the rule.

**The default** (79fe7948, NEON at the end): `FormChoice::Machine`, the class's `default_form_choice`: `Matrices { 1 }` on
AVX-512, AVX2 and NEON, `Rules` on the scalar kernel (no campaign). `Case::new` and the tests' `default_builder` name
`Rules`.

**The calibrations made under the old default**, each said to bind or not: Batched's crossover (`auto_batched_max_degree`,
CH3.2d, fitted on the evaluation alone): binds; `Matrices` overrides it only where the build of one evaluation decides.
`TableBuildCosts` and λ (CH4.7b1b, CH4.7b2a): bind (fitted on the builds, which the default reads). `HelmholtzCosts`
(CHA.7d3): binds (fitted on large trees, where `Matrices` moves nothing). The pool's caps (CH4.7a, CH4.7b2d1): bind
(the planned work reads the moved levels' RCR tables). The near rules' V crossovers: bind (a moved level keeps the plan its
rules built, CH4.7b2a). The degree rule: not read.

**Each flagged run against FMM3D's call** (CH9.1c §3's calls; ours the final campaign's `matrices` medians, build plus
one evaluation):

| machine | case | split | ours s | FMM3D's call s | ours ÷ FMM3D (CH9.1c → now) | what stays |
| --- | --- | --- | ---: | ---: | --- | --- |
| Kathleen | W1, kD = 10, 10⁻³ | 2 × 20 | 0.00484 | 0.002668 | 2.41 → 1.81 | depth 1: settings, octree, routes, the leaf tables and the evaluator's first exchange (2.9 ms), the evaluation at one thread (1.9 ms; 796 points) |
| | W2, kD = 10, 10⁻³ | 4 × 10 | 0.00669 | 0.005037 | 1.50 → 1.33 | the same (4.3 ms build) |
| | W3, kD = 10, 10⁻³ | 1 × 40 | 0.01745 | 0.011495 | 2.82 → 1.52 | level 2 on RCR at 4 threads (the points cap): the evaluation 10.8 ms |
| | W3, kD = 10, 10⁻⁸ | 4 × 10 | 0.01558 | 0.020912 | 2.59 → **0.75** | – |
| | W4 sphere, 10⁻³ | 4 × 10 | 0.0780 | 0.151 / 0.140 | 1.17 / 1.26 → **0.52 / 0.56** | – |
| locust | W2, kD = 10, 10⁻⁶ | 1 × 72 | 0.01455 | 0.017301 / 0.014812 | 1.23 / 1.44 → **0.84 / 0.98** | – |
| | W3, kD = 10, 10⁻³ | 1 × 72 | 0.00646 | 0.009505 | 1.72 → **0.68** | – |
| | W3, kD = 10, 10⁻⁶ | 1 × 72 | 0.01361 | 0.014604 | 1.19 → **0.93** | – |
| | W4 cube, 10⁻³ | 4 × 18 | 0.0749 | 0.086931 | 1.42 → **0.86** | – |

Six of the nine flagged runs now beat FMM3D's call; three stay, each a small tree's fixed costs or its evaluation's
threads under the points cap.

## 9. locust (NEON)

`group-c-locust.sh` with the quiet gate, `main` (3e4cce46's code) against the branch.

- **CH4.7b2c at 4 × 18** (`ab`, three launches, every checksum `main`'s): the waves' tables part 9.1 → 6.1 ms (W1 at
  kD = 100, 10⁻⁸), 7.4 → 3.8 and 10.1 → 6.0 ms (W3 at kD = 100, 10⁻⁶ and 10⁻⁸); builds 0.971–0.995×.
- **CH4.7b2d2** (the same launches): W2 at kD = 10, 10⁻⁸, 1 × 72 (depth 1, 8 leaves) builds in 1.11 against 1.21 ms
  (0.914; counts 0.21 → 0.13 ms); the other flagged runs within spread.
- **CH4.3f at 1 × 72 … 72 × 1** (`ranks`, one launch each, the branch with `--wave-sources ranks` too): NEON's time rule
  keeps the waves on W3 at kD = 500, 10⁻⁸'s level 4 at every layout, with the opt-in too, while the forced form runs
  1.2× faster at 1 × 72 and 3.9× at 72 × 1 (11.8 against 3.0 s). Its model prices that level's waves at 0.36 s against
  a measured 7.67 s at 72 × 1: NEON's waves unit at p_w = 45, iprec 3 is far low, which no source count fixes. This is
  CH4.7b1c's NEON miss (the waves kept against a faster form at ε ≤ 10⁻⁷, an Also on CH4.7b2 this group did not take):
  roadmap CH4.7d. W1's cases run within 0.96–1.04× of the best everywhere.
- **CHA.13a on NEON** (`isolate`): the same picture as x86's: the diagonal pair per q³ 0.17–1.41 ns with no step at
  q ≥ 90 (0.37–0.57 at p = 129–135), RCR's 2.7–3.7 ns up to p = 76, 6.5–6.9 at 129–135, 9.2 at 241.

## 10. CH4.7c: the leaf rules

- **A9** (a density-aware leaf rule: the width cap only on boxes above a point count, the P2P contract the hard cap):
  considered, not built (decision 10). CH4.3e's c_leaf 4 gain is the under-resolved W3's alone (0.995 and 1.000 without
  it), the P2P phase contract already caps a leaf's work, and the near rules and the time rule already price the trees a
  width cap would change.
- **A11** (`leaves`, locust, three rounds A B B A A B; the default at 10⁻⁶ on NEON is 128):

| case | 256: build, evaluate s | 128: build, evaluate s | 128 ÷ 256: build, evaluate, both |
| --- | --- | --- | --- |
| W1 kD = 250, 1 × 72 | 0.404, 0.284 | 0.688, 0.256 | 1.703, 0.901, 1.372 |
| W1 kD = 250, 4 × 18 | 0.211, 0.274 | 0.304, 0.240 | 1.441, 0.876, 1.122 |
| W1 kD = 500, 1 × 72 | 1.764, 1.258 | 3.129, 1.147 | 1.774, 0.912, 1.415 |
| W1 kD = 500, 4 × 18 | 0.815, 1.194 | 1.257, 1.040 | 1.542, 0.871, 1.143 |
| W1 kD = 1000, 1 × 72 | 8.077, 5.689 | 14.550, 5.387 | 1.801, 0.947, 1.448 |
| W1 kD = 1000, 4 × 18 | 3.602, 5.555 | 5.528, 5.135 | 1.535, 0.924, 1.164 |
| W2 kD = 250, 1 × 72 | 0.652, 0.433 | 0.937, 0.372 | 1.437, 0.859, 1.206 |
| W2 kD = 250, 4 × 18 | 0.300, 0.414 | 0.399, 0.338 | 1.330, 0.816, 1.032 |
| W2 kD = 500, 1 × 72 | 2.940, 1.763 | 4.365, 1.567 | 1.485, 0.889, 1.261 |
| W2 kD = 500, 4 × 18 | 1.177, 1.676 | 1.628, 1.441 | 1.383, 0.860, 1.076 |
| W2 kD = 1000, 1 × 72 | 13.419, 7.798 | 20.045, 7.120 | 1.494, 0.913, 1.280 |
| W2 kD = 1000, 4 × 18 | 5.246, 7.538 | 7.207, 6.730 | 1.374, 0.893, 1.090 |

  128 evaluates 5–18 % faster and builds 1.33–1.80× slower: for one solve 256 wins every case (1.03–1.45×), the errors
  within 1–9 % of each other (φ 4.9–6.5 × 10⁻⁸). CH4.0d3 chose 128 from build plus one evaluation on another set (CH3.6's
  matrix and the large cases), so the two sets disagree by kD. Recorded as considered, no default change (decision 12): a
  leaf size by kD weighed on build plus n evaluations over both sets is roadmap CH4.7e.

## Reproduction

`tools/helmholtz/tasks/group-c-runs.sh <out> <stage> <binaries>` inside `tools/kathleen/jobs/run.sbatch`
(`--exclude=node-c11b-004,node-c11b-013`); on locust `tools/helmholtz/tasks/group-c-locust.sh <main> <branch> <out>`;
tables `tools/helmholtz/tasks/group-c-tables.py drift|ab|cache`, `ch4-3b1-fit.py fit kathleen=<isolate dir>`.
