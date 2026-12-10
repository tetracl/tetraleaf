# CHA.7b The Helmholtz FMM routes by node

Started 2026-12-10 on `tbetcke/h-cha-7b`. Roadmap: "CHA.7b The Helmholtz FMM routes by node" (split from
CHA.7 on 2026-12-10, the user: "b–f as proposed (Recommended)"). Proposal: no §10 entry (a CHA task); §2
constraints 1, 2 and 9; §6.6 (the distributed path). Reviews: 2026-11-12-H6 L1 ("[the Helmholtz build] computes
`split_shared` and then calls `Evaluator::new`, which takes every rank as its own node; Laplace passes the node to
`Evaluator::with_routing`"), repeated at every gate since.

## Goal
The Helmholtz FMM's multipole exchange routes along the forwarding tree with the node of the build's
`split_shared`, as Laplace's does, and the routing is a setting with `Direct` as its oracle.

## Acceptance (roadmap, *Done when*)
Every routing bit for bit the default's and the one-rank FMM's, the narrow tree forwarding (CI at 2 and 4 ranks, the
M6 at 6, Kathleen at 2 × 40, where the node split binds; forwarding asserted at 4–8 ranks, reported at 80); `mpi_exec`'s **multipole routing** unchanged. With
constraint 1 (an HA task): Laplace's outputs bit for bit, `/verify`'s Laplace protection run.

Checked against the tree as it is now (main at the branch point): `helmholtz/fmm.rs:1487` builds the evaluator with
`Evaluator::new` (node = this rank, `MultipoleRouting::default()`); `build.rs`'s `agree_settings` splits the node
(`comm.split_shared`) and drops it after step 2. The finding holds.

## Read first
- `tetraleaf-plan/src/evaluator.rs` (`new`, `with_routing`), `exchange.rs` (`MultipoleRouting`, `TREE_FAN_OUT`, the
  `FanOut` error), `exchange_tree.rs` (the node's part in the first hops).
- `tetraleaf-exec/src/fmm.rs`: `FmmBuilder::multipole_routing`, the `node_id` of `build`, `Fmm::exchange_traffic`,
  `Fmm::multipole_routing`; `tests/mpi_exec.rs`'s `multipole_routing` (the Laplace check this one follows).
- `tetraleaf-exec/src/helmholtz/fmm.rs` ("Build", the builder's fields, `build`) and `helmholtz/fmm/build.rs`
  (`agree_settings`).

## Changes
- `tetraleaf-exec/src/helmholtz/fmm.rs`: a field and setter `HelmholtzFmmBuilder::multipole_routing` (default
  `MultipoleRouting::default()`, the tree with `TREE_FAN_OUT`, Laplace's default), the evaluator by
  `Evaluator::with_routing(…, self.multipole_routing, agreed.node_id)`; `HelmholtzFmm::multipole_routing` and
  `HelmholtzFmm::exchange_traffic`; the doc-hidden `HelmholtzFmm::multipole_node` (the node the evaluator was given,
  for the test; the self-review's finding 1); the module docs ("Build", step 7).
- `tetraleaf-exec/src/helmholtz/fmm/build.rs`: `Agreed::node_id`, the world rank of the node's first rank, from the
  step's one `split_shared` (no new collective: `Group::translate_rank` is local).
- `tetraleaf-exec/src/fmm.rs` (Laplace's path; the user, 2026-12-10, "Share Fmm's body (Recommended)"): the body of
  `Fmm::exchange_traffic` moved into a crate-private generic `exchange_traffic(&Evaluator<…>)`, which both FMMs call.
  A report function, no evaluation code; `Fmm::exchange_traffic` returns the same value.
- Not done (a deviation from the plan as first written): a harness flag `--routing` in `helmholtz_accuracy`. The MPI
  test at 2 × 40 compares the three routings bit for bit and against the one-rank FMM, which a harness run's checksums
  would only repeat; CH8.2's scaling runs can add it where they report the traffic.
- `tetraleaf-exec/CLAUDE.md`: a line in the Helmholtz features.
- Not changed: the setting is not agreed over the ranks (as Laplace's: "Every rank must pass the same routing"; a
  fan-out below 2 is the exchange's `FanOut` error, agreed by the evaluator's build). No public item removed. No
  convention, no dependency, no `tetraleaf-plan` interface change.

## Tests that prove it
- `tests/helmholtz_fmm.rs`, a new `check_routing` (the core family): on the cube kD = 1, ε = 10⁻³ (1,500 points,
  `scenarios()[1]`) and the sphere (the leaf rule), `default_builder`'s settings with 8 points per leaf
  (`ROUTING_LEAF_POINTS`; at its 32 the cube leaves no box with three readers on 4 ranks, so the narrow tree forwarded
  nothing, found on the first run at 4 and 6 ranks): `Tree { fan_out: 2 }`,
  the default and `Direct`; each `multipole_routing()` as set; `exchange_traffic().multipole_fan_out ≤ F` under a tree,
  `multipole_forwarded == 0` under `Direct`; the three outputs bit for bit; the narrow tree's one-rank FMM bit for bit
  (`check_one_rank`); at 4–8 ranks the narrow tree forwards something (summed over the ranks; printed at every rank
  count); `Tree { fan_out: 1 }` fails on every rank with the exchange's `FanOut` error. Two threads bit for bit one is
  `check`'s, unchanged.
- The existing checks of the four Helmholtz FMM executables and `helmholtz_node` now run the default tree with the node:
  their one-rank comparisons are the guard that the node changes no bit.
- Laplace: `mpi_exec`'s **multipole routing** (it asserts on `Fmm::exchange_traffic`'s values) at 2 and 4 ranks, and
  the whole MPI list.

## Checks
`/verify` (fmt, Clippy default and workspace all targets, tests at opt-level 1 and `--workspace`, docs `-D warnings`,
`run-mpi-tests.sh` at 2 and 4 ranks, the Laplace protection). `helmholtz_fmm` by hand at 6 ranks on the M6.

## Machine runs
Kathleen, 2 × 40 (`test` QoS): the MPI list with `helmholtz_fmm` at 80 ranks (`--qos=test --nodes=2 -- mpi.sbatch
80`, the list restricted to `helmholtz_fmm` and `mpi_exec`), where ranks of two nodes read the same box and the node
split decides the first hops. Decides acceptance at 2 × 40. Correctness only, no timing.

## Constraints and risks
- Constraint 1: `fmm.rs` changes by the move of a report function only; `Fmm`'s outputs cannot change; D9's runs not
  needed (no host or device evaluation code moves; the user, 2026-12-10).
- Constraint 2 (rank invariance): the routing changes messages only, never the values (`tetraleaf-plan`'s guarantee,
  `Direct` the oracle); every check compares bits.
- The default routing of the Helmholtz FMM was already the tree, with every rank a node of its own; now the node is the
  real one. The output is the same bits; the first hops' messages change on several nodes.

## Pending runs
None. Kathleen job 690236 was cancelled while queued (the node assertion added after the self-review), and replaced by
690253.

## Results
- The M6 (opt-level 1, load 2–17 from other work): `helmholtz_fmm` at 1, 2, 4 and 6 ranks passed; the narrow tree
  forwarded 121 and 386 chunks on the cube, 24 and 36 on the sphere at 4 and 6 ranks (0 at 1 and 2: no box with three
  readers). Mutation: the node id set to the own rank (the code before CHA.7b), `check_routing` failed on both ranks
  at 2 ranks ("reported … on node 1, the split's 0").
- Kathleen job 690253, 2 × 40 (`test`, node-c11a-[061,078]): `helmholtz_fmm` at 80 ranks passed in 490 s (debug build,
  as CI): the three routings bit for bit and the narrow tree's the one-rank FMM's, the node of each rank its split's
  (0 and 40); the narrow tree forwarded 2 chunks on the sphere, 0 on the cube (about 19 points a rank).
- `/verify` on the M6: fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; at opt-level 1
  `cargo test` (1,611 passed) and `--workspace` (1,655); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 executables passed
  (`mpi_exec`'s **multipole routing** among them: Laplace's `exchange_traffic` asserted as before). After the
  self-review's change: Clippy and docs of tetraleaf-exec, `helmholtz_fmm` at 1, 2, 4, 6 ranks again.
- Debug time of `helmholtz_fmm` at one rank, opt-level 0 (load 2–8): 281.6 s, against 259.7 s with the two
  `check_routing` calls left out (+22 s, +8 %). Over the crate's minute as before (CLAUDE.md records the family's
  times at CHA.8a at opt-level 1 only).
- Self-review (a subagent): nothing blocking; six nits, all taken: the node now checked (finding 1, the doc-hidden
  `HelmholtzFmm::multipole_node`), "forwarding reported at 80" in the *Done when*, the runs recorded here, the
  CLAUDE.md line named, the plan's "Several ranks" dropped, the test's doc rewrapped.

## Open questions
(none)
