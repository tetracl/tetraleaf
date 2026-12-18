# Helmholtz group C: the build's costs, the time rule at many ranks per node, the form choice

Group C of the roadmap's merged groups (`docs/helmholtz/roadmap.md`, "The merged groups"): CH4.7b2c, CH4.7b2d2, CHA.13a,
CHA.7d5, CH4.3f, CH4.7b2b, CH4.7c. Record `docs/helmholtz/tasks/group-c.md` (plan, decisions taken as recommended,
checkpoints). Branch `tbetcke/h-group-c`.

## 0. Summary

(Filled at the end of the group.)

## 1. Setup

- **Kathleen** (x86: AVX-512, and AVX2 by `--p2p avx2`): one node of 2 × 20 Xeon Gold 6248 cores in `singlenode`, nodes
  c11b-004 and c11b-013 excluded; jobs 693614 (drift, node-c11a-037), 693616 (CH4.7b2c A/B, node-c11a-079), 693617
  (`ranks`, node-c11a-037), 693618 (`isolate`, node-c11a-079), 693628 (CH4.7b2d2 A/B, depth 0), 693631 (CH4.3f
  verification), 693632 (CH4.7b2d2 A/B, depth ≤ 1), 693633 (CH4.7b2b's campaign).
- **locust** (NEON: GH200, 72 Grace cores): the quiet gate of `group-c-runs.sh` (`GATE=1`), `group-c-locust.sh`.
- Release builds, BLAS at one thread, `helmholtz_accuracy --levels`; `--settings defaults` (every library default)
  unless a stage names CH4.3b2c's settings; times are the slowest rank's; errors the relative ℓ2 of φ and ∇φ against the
  sampled direct sum (1,000 samples). Binaries: `main` (a9364c46's code), and the branch at each member's commit
  (`b2c` 1430ef93, `d2` 9f2f7168, `c3f` 08cec142, `d2b` c1227692, `camp` 5b461979).
- Scripts: `tools/helmholtz/group-c-runs.sh` (stages `drift`, `ranks`, `isolate`, `ab`, `campaign`, `leaves`, `cache`),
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

**The model** (decision 4's change, 08cec142): `DiagonalShape::sources`, each rank's distinct V sources summed over the
ranks, and the waves priced at `unit(p_w) × (σ · sources + (1 − σ) · targets)`, σ = `PLANE_WAVE_SOURCE_SHARE` = 0.36, the
source pass's share measured at 1 × 40 (0.34–0.39 over the eight levels above). At one rank on a level whose boxes hold
sources and targets the price is the old one. The per-source slowdown at large p_w and many ranks per node is not
modelled (stated): the sources' term alone moves W3's level 4 to the form wherever it matters.

**The verification** (job 693631, the branch at 08cec142 against `main`'s `ranks`; build plus one evaluation, s, one
launch each; the best of the forced settings either side):

| case | layout | `main`: defaults / off / form | branch: defaults / off / form | branch defaults ÷ best | level 4 under the defaults |
| --- | --- | --- | --- | ---: | --- |
| W3 kD = 500, 10⁻⁸ | 1 × 40 | 9.62 / 14.86 / 9.52 | 9.81 / 15.68 / 9.70 | 1.03 | waves → waves |
| | 2 × 20 | 8.37 / 14.42 / 7.36 | 7.51 / 14.67 / 7.52 | 1.02 | waves → form |
| | 4 × 10 | 8.45 / 14.49 / 6.66 | 6.87 / 15.07 / 6.78 | 1.03 | waves → form |
| | 40 × 1 | 23.76 / 31.38 / 6.46 | 6.59 / 31.17 / 6.63 | 1.02 | waves → form |
| W1 kD = 500, 10⁻⁶ | 1 × 40 … 40 × 1 | 5.56, 4.40, 3.64, 3.16 (defaults) | 5.82, 4.54, 3.70, 3.24 | 1.02–1.03 | form → form |
| W1 kD = 500, 10⁻⁸ | 1 × 40 … 40 × 1 | 7.55, 6.31, 5.46, 5.07 | 7.61, 6.51, 5.68, 5.26 | 0.99–1.04 | form → form |

Every default within 1.04× of the best setting; W3's 40 × 1 3.6× faster. CH4.3b2c §5's dense-level misses at one rank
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

(Pending: locust's held-out runs.)

## 8. CH4.7b2b: the rule as the default

(Pending: the campaign.)

## 9. locust

(Pending.)

## 10. CH4.7c: the leaf rules

(Pending.)

## Reproduction

`tools/helmholtz/group-c-runs.sh <out> <stage> <binaries>` inside `tools/kathleen/jobs/run.sbatch`
(`--exclude=node-c11b-004,node-c11b-013`); on locust `tools/helmholtz/group-c-locust.sh <main> <branch> <out>`;
tables `tools/helmholtz/group-c-tables.py drift|ab|cache`, `ch4-3b1-fit.py fit kathleen=<isolate dir>`.
