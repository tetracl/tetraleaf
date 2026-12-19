# Group G: CHA.14, CH4.0g, CH4.0k

Started 2026-12-18 on `tbetcke/h-group-g` (the locust lane, restarted on G by fmm-8a at 21:10: the user moved G off the
Kathleen lane so that G and E run in parallel; `/next-task group-g`). Roadmap: "The merged groups (2026-12-17)", group G
("Laplace's octree and plan build: measured first on Kathleen, the outputs bit for bit, one D9 (on locust and Kathleen,
not the M6)"). Proposal: §2 (constraint 1 binds every member: tetraleaf-octree, tetraleaf-plan and `pipeline.rs` are
Laplace's paths), §10 CH4 (CH4.0g and CH4.0k are H4 follow-ups, issue #145); CHA.14 is an HA task (review 2026-11-25, C10).

## Members

| Item | Member | State | Commits |
| --- | --- | --- | --- |
| G1 | CHA.14: the octree's neighbour map built on first use | done: Kathleen 693833, the map 0.57–0.94 of `Octree::new`'s time and 11–19 MB at N = 10⁶ on one rank, 0.13–0.42 and 10–32 MB per rank (0.8–1.9 GB in all) at 10⁸ on 80 ranks; decision 1 met, the lazy map kept; the FMM's octree step 0.339 → 0.289 s (W1 kD = 500) | 211d9bb0 |
| G2 | CH4.0g: empty boxes in Laplace's trees, counted; the rule for Laplace if it pays | counts done (the M6, N = 10⁶: the sphere's surface 79–83 % of V and 52–55 % of M2M left out, the clusters 4–8 % of V, 15–18 % of W, the cube 0, Plummer ≤ 0.4 %); `FmmBuilder::empty_boxes` (off until timed) with `check_empty_boxes` in `mpi_exec` (one rank: 21 checks, 9 with entries left out, the rule off's values); `scaling --empty-boxes`; the timing pending | e97cebc3, 643b890d |
| G3 | CH4.0k: the shared build steps (octree, plan, routes) on the node's threads | the plan on the FMM's pool (`PlanRules::pool`), bit for bit (unit tests on 2 and 5 threads, `mpi_regressions` on 3); the routes and the octree after the measurement | efaed336, 2b82b802 |
| G4 | The campaign: the members' timings and one D9 on locust and Kathleen; `/verify` | next | |

## Goal
Laplace's and Helmholtz's build steps that every rank runs serially (the octree, its neighbour map, the plan with its
rules, the routes) made cheaper or threaded where a measurement shows it pays, every output bit for bit, and the empty
boxes of Laplace's trees counted to decide whether Laplace takes Helmholtz's empty-box rule.

## Acceptance (the roadmap's *Done when*, verbatim in substance; the full lines in `roadmap.md`)
- **CHA.14:** "the measurement reported; if changed, Laplace's and Helmholtz's outputs bit for bit on host and P ranks
  (constraint 1) and the octree's examples and tests unchanged in what they check." Measure "its time and memory at
  N = 10⁶ and 10⁸ (Kathleen, the octree's build by part)".
- **CH4.0g:** "the counts reported [per tree and level the leaves and boxes without source or target points and the V, W
  and M2M pairs CH4.0d1's rule leaves out, on the cube, the Plummer sphere, the clusters and a sphere's surface at Phase 6
  T11's default leaf sizes]; and either the rule proposed as Laplace's default with its gain per case (the output bit for
  bit, −0 and +0 equal, on host, device and P ranks; D9's benchmarks within noise or better on […] locust and Kathleen;
  the work cut's counts, the device tuner's pair buckets and Batched's columns per read checked), or the report shows it
  does not pay."
- **CH4.0k:** "W1 at kD = 500's build at 1 × 40 and 1 × 72 at most half its one-core time, the output bit for bit;
  Laplace's builds no slower (D9)." First "time them by part, then thread what pays".

## Read first
- `tetraleaf-octree/src/octree.rs` (`Octree::new`, `repartition`, `neighbour_map`), `octree/implementation/neighbours.rs`;
  review `docs/reviews/2026-11-25-*.md` C10.
- `tetraleaf-plan/src/plan.rs` (`with_rules_on`, `build`, `first_pass`), `empty.rs`, `index.rs` (`of_octree`),
  `redistribute.rs` (`Redistribution::with_index`).
- `tetraleaf-exec/src/pipeline.rs` (`octree`, `cut_plan`, `Points::route`), `fmm.rs` (`FmmBuilder::build`, `LaplacePlan`),
  `helmholtz/fmm/build.rs`, `helmholtz/fmm.rs` (`HelmholtzBuildTimings`).
- Reports `helmholtz-ch4-0d1.md`, `helmholtz-ch4-0d1b.md` (the rule and its build cost), `helmholtz-ch4-0h.md` (§2 the
  build by part, §6), `helmholtz-ch4-0j.md` (§4); `tools/helmholtz/tasks/ch4-0h-runs.sh` (the stage `build`).

## Changes
- **G1 (tetraleaf-octree):** the map's measurement first: an example `neighbour_map_cost` (not registered for
  `run-examples`, as tetraleaf-plan's `plan_build_cost`): random points (cube, Plummer) per rank, the FMM's leaf size,
  `Octree::new` timed, then the map built and timed, its heap bytes counted (keys, values, the table's capacity), each the
  slowest rank's and the sum. Then, by decision 1, `neighbours: OnceLock<HashMap<…>>` filled by `neighbour_map()` on first
  use; `new` and `repartition` no longer build it. The public API is unchanged (`neighbour_map(&self) -> &HashMap<…>`).
- **G2 (tetraleaf-validate):** an example `laplace_empty_boxes` (counts, no timing; runs anywhere): Laplace's tree as
  `FmmBuilder` builds it (`OctreeOptions` with `default_max_points_per_leaf(p, Host)` and the max level), the plan without
  the rule and with `PlanRules::empty_boxes` on the same index, and per level the leaves and boxes without points and the
  V, W, X and M2M entries the rule leaves out; on the cube, Plummer, clusters and a sphere's surface (the `scaling`
  workloads) at N = 10⁶, p = 3, 6, 8 (the leaf sizes of Phase 6 T11's default). Then by decision 2: Laplace's builder
  with the rule (`LaplacePlan::plan` on `BoxIndex::of_octree` and the counts it already exchanges for the near rule), or
  nothing.
- **G3 (tetraleaf-octree, tetraleaf-plan, tetraleaf-exec):** after the measurement (G4's first runs), threading of the parts
  that pay, by decision 3; every output, list and index bit for bit the serial build's.
- **Tools:** `tools/helmholtz/tasks/group-g-runs.sh` (the stages: the build by part on `main` and the branch; the map's
  cost; D9 with the build column), `group-g-tables.py` (imports `tools/helmholtz/common.py`).
- Conventions: none. Data movement: none changes (no exchange, residency or transfer is added; the plan's collectives
  stay those of `main`).

## Decisions taken as recommended (standing rule, 2026-12-17), each with its rule before the runs
1. CHA.14's form: built on first use (`OnceLock`) (recommended; the review's first option) / behind an option the FMM leaves
   off / unchanged. Rule: take it if the map costs ≥ 1 % of `Octree::new`'s time or ≥ 10 MB per rank at either N; else keep
   the code and report the measurement.
2. CH4.0g, "the pairs drop noticeably": the rule leaves out ≥ 5 % of the V entries or of the M2M entries summed over the
   levels on any of the four trees at any p (recommended) / any drop. Where they do, the rule under Laplace's `FmmBuilder`
   timed against the rule off (host, locust and Kathleen, three launches per setting); proposed as Laplace's default only if
   the evaluation is faster than off by more than D9's spread on a tree where it drops and within the spread on the cube, and
   the build within D9. Else the report shows it does not pay and CH4.0g closes there.
   Taken (fe36686a): on, by Kathleen's 1 × 40 (the sphere 0.69–0.83×, the clusters within the spread, the cube's plan the
   rule off's) and 2 × 20 (the cube within the spread, 1.012×); the cube's 1 × 40 p = 6 row (1.08–1.14×, the same plan) is a
   deviation of reading, placement of one rank over two sockets, recorded with its margin. locust's one-socket rows and D9
   confirm or refute it.
3. CH4.0k's means of threading: rayon in tetraleaf-plan (and tetraleaf-octree if its step pays), the FMM's pool passed
   explicitly (`PlanRules::pool`) and used only around local loops, so that every collective stays on the calling thread
   (recommended) / the steps run inside `pool.install` (refused: the plan's collectives would run on a pool thread, against
   MPI's `Funneled` and tetraleaf-exec's rule) / `std::thread::scope` with a thread count in the rules / none. Amended at the
   code (2026-12-18): the plan first read "inside the caller's pool (`current_thread_index`)", which the collectives rule
   out. This adds rayon to tetraleaf-plan's dependencies (root `CLAUDE.md`'s list for tetraleaf-exec says "no other crate
   gets it": amended with it), makes `NearRule`'s predicates `Sync` (an interface change of tetraleaf-plan) and adds
   `PlanRules::pool`. Each threaded step joins its pieces in the serial order, so every output is the serial one bit for
   bit.
4. What "pays" in CH4.0k: a step is threaded if it takes ≥ 5 % of W1 at kD = 500's one-core build on either machine; the
   acceptance reads the slowest rank's `build` of `helmholtz_accuracy` (the harness's "Build" table) at 1 × 40 (Kathleen) and
   1 × 72 (locust) against the same build at 1 × 1, three launches each, at ε = 10⁻³, 10⁻⁶, 10⁻⁸; medians.
5. D9 for the group: CHA.7c's protocol (five runs a side, A `main`, B the branch, A B B A A B B A A B), its parts `auto`,
   `dense`, `rotation`, `off`, plus the build column of every row (the same rule: B's median slower than A's by more than A's
   spread fails; one repeat counts; a row still moving rerun with `-align-loops=64`). On locust (host) and Kathleen (one
   job, `small` or `test` by fmm-lane-kathleen's word; c11b-004 and c11b-013 excluded). CUDA's D9 is not run: no device code
   changes; Laplace's device path reads the same plan, bit for bit by the tests.

## Tests that prove it
- G1: the octree's unit tests and its seven MPI examples at 1–4 ranks (they read `neighbour_map()` and check it against
  brute force), unchanged; a unit test that the lazily built map equals `compute_neighbours(all_keys)` on the lib test's MPI
  test, and that a `repartition` copy's map equals the original's. Outputs: nothing in the product crates reads it (checked by
  `git grep`), so Laplace's and Helmholtz's outputs are unchanged by construction; the MPI list at 2 and 4 ranks.
- G2: the counting example's totals checked against the plan's own `EmptyBoxes` counts; if the rule is adopted for Laplace,
  the rule-on FMM's output equal to the rule-off's as values (−0 and +0 equal) on host, P ranks and the device (CUDA on dps31,
  Metal on the M6), in `tests/mpi_exec/`.
- G3: every threaded step against its serial path bit for bit: the plan's lists, index and near pairs (`plan_tests.rs`,
  `mpi_regressions` at 2 and 4 ranks, a check of the threaded build inside a pool against the serial build), the octree's
  keys and leaves, the routes; the FMMs' outputs at 1 and 72/40 threads bit for bit (`mpi_exec`, `helmholtz_fmm`'s
  `check_build_timings`, invariance).

## Checks
`/verify` (fmt, Clippy, the root and strict tests, docs, the octree's crate checks and examples, the MPI list at 2 and 4,
constraint 1's Laplace protection); `cargo deny --locked check licenses` (rayon enters two manifests); `repo-checks.py`.

## Machine runs
- locust (after fmm-solo-ch9-1d's hold, ~23:00; the ledger's queue): `main`'s build by part, W1 at kD = 500 at 1 × 1 and 1 × 72
  (`ch4-0h-runs.sh build`, three launches); the map's cost at N = 10⁶; after G3 the branch's; then D9 (host).
- Kathleen (with fmm-lane-kathleen's word, `test`/`small`): the map's cost at N = 10⁶ (1 and 40 ranks) and 10⁸ (80 ranks,
  2 nodes); the build by part at 1 × 1 and 1 × 40 on `main` and the branch; D9.
- The M6: G2's counts (no timing).

## Constraints and risks
- Constraint 1: every member is on Laplace's paths; outputs bit for bit (G2's rule only as values, by decision 2), D9.
- Constraint 2: threads change no bit (decision 3's ordered gathers).
- Overlap with group E (tetraleaf-plan's `exchange.rs` split): G touches `plan.rs`, not `exchange.rs`; whichever merges second
  merges `main`.
- Risk: a rayon call outside a pool starting the global pool: decision 3's guard, and a test that the octree and plan built
  outside a pool start no thread pool is not possible to observe portably; the guard is the check.

## Checks so far (correctness; no timing)
- The M6: workspace Clippy (all targets), docs of plan/octree/exec, `repo-checks.py`; tetraleaf-octree's lib tests (73, the lazy
  map's check), tetraleaf-plan's lib tests (74, `a_plan_on_a_pool_is_the_serial_plan`); the MPI list at opt-level 1: before the
  threading (643b890d) 36 of 36 at 2 and 4 ranks; at a697c7df 54 of 54 at 1, 2 and 4 ranks (`mpi_exec`'s `check_empty_boxes`:
  21/24 checks, 9/12 with entries left out, the rule off's values; `mpi_regressions` with the pooled plan and routes).
- Metal (the M6, outside the sandbox): `device_metal` with the sphere's-surface scenario (134,926 V entries left out; the rule
  off's values; 3.3e-7 of the host): passed.
- dps31 (CUDA, correctness only): `mpi_exec --features cuda` at 1 and 2 ranks, 21 and 24 device comparisons of the rule: passed.
- With the rule Laplace's default (fe36686a, bb8d5f58 the smoke): the M6's `cargo test --workspace --no-fail-fast` at opt-level 1:
  93 test binaries and the doctests passed; Clippy with `cuda` and with `metal` clean. Six scenarios that exist for W and X
  lists name the rule off (`mpi_exec`'s distributed, strongly graded, one-sided and face scenarios, `adaptive.rs`, the device
  tests' adaptive trees), and `fmm_accuracy`'s smoke: their remaining W entries name empty boxes only.

## Results so far
- Kathleen job 693833 (node-c11b-042/048, 21:34–22:01; `main` dfaeba7b against the branch at a697c7df: the plan and routes on
  the pool, not yet the counts), W1 at kD = 500, medians of three launches, s (`group-g-tables.py build`):
  `main` 1 × 1 7.91/9.67/10.56 (10⁻³/10⁻⁶/10⁻⁸), 1 × 40 2.57/2.77/2.95 (0.32/0.29/0.28 of one core: CH4.0k's bound already
  met on AVX-512, the operator's tables now on the pool); the branch at 1 × 40 1.68/1.91/2.03 (0.21/0.20/0.19): the plan 0.69 →
  0.16 s, the routes 0.49 → 0.19 s, the octree 0.34 → 0.29 s (CHA.14); left serial: counts 0.39–0.48 s (5.0 % of the one-core
  build at 10⁻³: threaded by decision 4, ed7d70fb), the octree 0.29 s (3.7 %: not). Every checksum equal between `main` and
  the branch, at every ε and split.
- Kathleen job 693838 (node-c11b-042/048, 22:04–22:33; branch ed7d70fb): CH4.0k at 1 × 40 0.19/0.18/0.18 of one core
  (`main` 0.33/0.29/0.28), counts 0.39 → 0.21 s; checksums equal. CH4.0g, Laplace f64 at 1 × 40, N = 10⁶, medians of three
  (`group-g-tables.py empty`): the sphere's surface evaluation 0.83/0.69/0.75× the rule off's at p = 3/6/8 (beyond the
  spread), build 0.51–0.55×; the clusters 0.997–1.006× (within the spread), build 0.75–0.78×; the cube 0.973/1.083/1.002×,
  build 0.81–0.85× (one plan instead of two). The cube's p = 6 row fails decision 2's reading: repeated (job 693839, 22:34):
  144.9 against 126.8 ms (on's spread 29.8). The rule's plan is the rule off's on the cube (asserted since b5bef315 in
  `check_empty_boxes` where nothing is left out), so the same work runs: a placement effect of the rank over two sockets is
  the suspicion (CH4.3f); job 4 runs the cube and the sphere at 2 × 20.
- Kathleen job 693840 (22:37–22:50), p = 6 at 2 × 20 (one rank per socket): the cube 119.6 against 118.2 ms (off's spread
  4.5: within), build 0.85×; the sphere 0.624×, build 0.60×. The 1 × 40 cube row is placement of one rank over two sockets.
- locust (22:50–23:36, GATE=1, quiet: others ≤ 5 % in every gate line; `main` 9390844a against the branch 90fffafb; outputs
  `~/projects/fmm-archive/locust/group-g/`): CH4.0k W1 kD = 500 at 1 × 72: the branch 0.20/0.19/0.17 of one core (`main`
  0.55/0.49/0.32: `main` misses ≤ 0.5 at 10⁻³), the plan 1.48 → 0.23 s, routes 0.36 → 0.11, counts 0.34 → 0.17, octree
  0.34 → 0.19 (CHA.14); checksums equal. CH4.0g at 1 × 72: the sphere's evaluation 0.82/0.62/0.77× (p = 3/6/8), build 0.57×;
  the clusters 0.96–1.00×; the cube 0.991/1.000/0.991× (within the spread: decision 2 confirmed on one socket), build
  0.89–0.90×. D9 host: the build column 1.50–1.61 s → 0.43–0.50 s on every row (passes); the evaluation's f64 rows
  1.4–2.1 % slower (Batched auto/off, Dense, Rotation, PlaneWave; several apart), f32 rows within or faster (Classes,
  Rotation −0.7/−1.7 %); every error equal. The plans are `main`'s (the cube: nothing left out; the threaded plan bit for
  bit), so D9's protocol: the failing rows repeated, then both sides at `-align-loops=64`.
- D9, first set (B fe36686a/90fffafb): Kathleen job 693844 (node-c11b-029/030, 23:15–23:50): the build column 2.49–2.65 →
  0.71–0.86 s (passes every row); the evaluation 2.4–8.5 % slower on f32 Classes and Rotation and f64 Batched, Classes, Dense,
  Rotation (apart); locust (above) 1.4–2.1 % on the f64 rows. The plans are `main`'s; the cause read as where the threaded
  build left the plan's arrays (the first range's buffers, a pool thread's arena): 0debc290 joins every range into buffers of
  the calling thread and finishes the levels there (bit for bit; the MPI subset at 1, 2, 4 ranks passed).
- D9, second set (B 0debc290): locust (23:55–00:16, gate others ≤ 4 %): every row within the spread but Rotation, f32 +0.7 %
  and f64 +2.1 % (apart); the build column passes. Kathleen job 693849 (00:03–00:37): Batched and PlaneWave rows within, f32
  Classes +6.8 %, f64 Classes +4.6 %, Dense +3.7 %, Rotation +2.0 % (apart); the build passes. D9's protocol: those rows at
  `-align-loops=64` on both sides.

## Pending runs
- locust (held; detached from 00:41, log `/data/ucahtbe/logs/group-g-l3.log`): D9 aligned, `RUSTFLAGS="$CARGO_TARGET_…_RUSTFLAGS
  -C llvm-args=-align-loops=64" TARGET_A=…/main-g/target-aligned TARGET_B=$PWD/target-aligned GATE=1 PARTS=rotation
  cha-7c-d9.sh /data/ucahtbe/fmm/main-g . /data/ucahtbe/runs/group-g/l-d9-aligned`.
- Kathleen (`small`, 2 nodes; submitted 00:40): D9 aligned, `PARTS="classes dense rotation"`, the same flags, out
  `/scratch/scratch/ucahtbe/fmm/runs/group-g/k-d9-aligned`.

## Follow-ups (for the roadmap at the record step)
- CH9.1d's B14/B15 Laplace sphere rows (fmm-solo-ch9-1d, 2026-12-18: the build at p = 8 2.75× p = 12's on Kathleen 4 × 10, the
  plan 1,449 ms per rank; the leaf size 64 against 128 and the empty boxes' entries): a rerun after group G merges shows the
  rule and the threaded plan there. An "Also" on CH9.1d (its PR points to group G; the rerun is not in CH9.1d1).

## Open questions
None (the standing rule).
