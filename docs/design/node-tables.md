# One copy of the tables per node: design for Helmholtz CH8.0

Helmholtz CH8.0a, 2026-12-09. The roadmap's CH8.0 (`docs/helmholtz/roadmap.md`, H8), split into CH8.0a (the
window, this note), CH8.0b (the M2L families' tables), CH8.0c (RCR, the diagonal form, the coarse levels'
signatures) and CH8.0d (the measurements and the default). Decisions signed off at CH8.0a's plan
(`docs/helmholtz/tasks/CH8.0a.md`): the FFI in the crate `tetraleaf-node`; a window lives as long as the FMM build
that made it; Laplace's tables left out (§8).

## 1. The problem

Every rank of a Helmholtz FMM builds and holds its own copy of tables that are the same on every rank: the dense,
class and Batched M2L tables per level, the exponential M2L's per level, the RCR tables, and the diagonal form's
transfer functions and conversions. Four node budgets are divided by the ranks per node (`fmm/build.rs`;
`tetraleaf-exec`'s `helmholtz::fmm`): `DEFAULT_DENSE_NODE_BUDGET` (8 GiB) bounds the dense, class and batched
tables; `DEFAULT_PLANE_WAVE_NODE_BUDGET` (8 GiB), `DEFAULT_RCR_NODE_BUDGET` (1 GiB) and
`DEFAULT_SIGNATURE_NODE_BUDGET` bound each rank's own evaluation buffers (the waves of its boxes, the RCR
contributions by pairs, the signatures), which differ from rank to rank and stay per rank (corrected at
CH8.0b's plan, 2026-12-09, the user: "Per rank, correct (Recommended)"; this paragraph listed all four as
table budgets before). At 40 ranks per node on
Kathleen a rank gets 205 MiB of the dense budget, and the levels beyond it run Rotation (CH4.0); the diagonal form's
signature budget keeps it off W1 at kD = 1000's levels 2–3 at 40 × 1 and off W3 at kD = 500's level 5
(`tetraleaf-validate/results/helmholtz-ch4-3b2c.md` §7, §8), and its transfer functions take about 10 s per rank to
build at 40 × 1. Threads per rank are today's remedy (node-m2l.md §7). As built: the matrix families' tables per node at
CH8.0b, the diagonal form's transfer functions and conversions at CH8.0c1, the coarse signatures at CH8.0c2a (filled in
parallel at CH8.0c2b), the RCR tables at CH8.0c3, and eligible plane-wave tables at M1.T5 (CH8.10: `NodeTables::Auto`
shares plane-wave tables across multi-rank nodes via three shared windows — complex quadrature nodes, real angles, and
scalar table/shift values — guarded by `same_waves` compatibility checks, falling back to private tables on incompatible
layouts; ADR-0001). The RCR tables measured first at CH8.0c3 (W1, ε = 10⁻⁶, the defaults,
40 × 1 on Kathleen): 57 MB per rank at kD = 500 and 363 MB at kD = 1000, so 2.3 and 14.5 GB of private copies per node,
not small enough to leave per rank.

## 2. The window (CH8.0a)

`tetraleaf_node::Node` is the communicator of `split_shared`; `Node::window::<T>(len, fill)` makes a
`NodeWindow<T>`: `len` values in one `MPI_Win_allocate_shared` window, allocated and zeroed by the node's leader
(its rank 0), filled by the leader's `fill`, read by every rank of the node as `&[T]` after a barrier, and never
written again. The steps, the synchronisation (a passive epoch, `MPI_Win_sync`, the barrier) and the checks (size,
alignment, the unified memory model, each agreed over the node) are `tetraleaf-node/src/window.rs`'s module
documentation. The FFI is rsmpi's `mpi::ffi` (mpi-sys 0.2.4): no new dependency.

## 3. Lifetime

`MPI_Win_free` is collective over the node, and it is the window's `Drop`. So a window lives exactly as long as
something every rank drops at the same point: the FMM build that made it. The tables of one build hold their
windows by `Arc`, the operator holds the tables, the `HelmholtzFmm` holds the operator; dropping the FMM, which
every rank does at the same point of an SPMD program, frees its windows in the same order on every rank.

Shared parts never enter the process table store (`tetraleaf_tables::helmholtz::store`): its eviction is per
process, after each build, and a window evicted on one rank and kept on another would block the first. The store
keeps its private parts across builds as now; the leader may take a part from its store to fill a window (the same
bits, §6). A sweep over k with the window on therefore rebuilds the shared parts of every build on the leader; the
store's reuse across octaves (CH2.2c) stays for the private parts and for the leader's fill. A node-level store with
collective eviction was considered and not taken (CH8.0a's plan).

With the window on, dropping a `HelmholtzFmm` becomes a collective; its documentation says so. The option was off by
default until CH8.0d; since its sign-off (the user, 2026-12-10, "Q1-3 as recommended") the default `NodeTables::Auto`
turns it on wherever a node holds more than one rank (the largest number of ranks on one node, agreed in the build's
step 1), and off at one rank per node, where the window held 1–2 % more than private tables (report §4). Only `&` references to a window (or to the tables) cross into the
rayon workers, never an `Arc` clone: a worker holding the last clone would run the drop on a thread that may not
call MPI under `Threading::Funneled`, which panics there and leaves the node's other ranks in `MPI_Win_free`. And
every window is dropped before the MPI universe: `MPI_Finalize` frees the windows left. rsmpi's `Universe` bounds no
lifetime, so the types cannot keep a read from outliving that; a run-time guard does (the user, 2026-12-09, on #319:
"Yes, add the runtime guard to #319"). Every read goes through `NodeWindow::read`, a guard counted process-wide,
whose slice borrows it; a delete callback on `MPI_COMM_SELF`, which `MPI_Finalize` calls first, marks the process
finalising and aborts it if any guard is alive, and a read begun after the mark panics (`tetraleaf-node/src/window.rs`,
"Finalisation"). A `NodeWindow` borrowing the universe was the alternative, not taken: it puts a lifetime on every
type that holds one, and a program whose MPI was initialised outside rsmpi has no `Universe` to borrow.

## 4. Protocol

Every rank knows every shared part's key and length before any is built: the keys follow from the agreed settings
and levels (the build's steps agree them over the ranks), and each length from the key (a level's 316 dense
matrices of (p_l + 1)² × (p_l + 1)² complex values, …). So the protocol is one call of `Node::window` per window, on
every rank, with the leader's `fill` computing (or taking from its store) each part into its range. The other ranks
compute nothing for a shared part.

A parallel fill (each rank of the node computing a disjoint share of the parts, as the build's rayon pool does
within a rank) was a later option. As built for the diagonal form's tables at CH8.0c2b (`node_tables.rs`, "The
parallel fill"): the unit is one chosen level's class (its transfer functions, the class built alone being the full
build's bit for bit) or one distinct conversion, not a (class, ring) part, since under the interpolated build each
class's rings read one angle table; the units go to the node's ranks longest first, each to the least loaded rank by
values (a function of the agreed choice and the node's size); each rank builds its units on its pool (and its store),
the lengths are agreed, each rank writes them into its segments of two `NodeBuffer`s (§7's type: complex values for the
classes, real for the conversions), the leader copies every unit from its owner's segment into the two windows of §5,
and the buffers are dropped. So the tables live in the same windows, read through the same owned guard, as under the
leader's fill, which stays a doc-hidden measurement setting (`diagonal_tables_by_leader`). The node holds the tables
twice while the windows are filled. An owned guard on a `NodeBuffer` frozen after one write would save that copy and
the transient second copy (a fraction of a second at 0.5 GB); it would change `NodeBuffer`'s rule of no owned guard,
and was not taken. The matrix families' tables (CH8.0b) keep the leader's fill. Measured in
`tetraleaf-validate/results/helmholtz-ch8-0c2b.md`.

The RCR tables (CH8.0c3) are filled the same way, with no leader's fill: a unit is one part of their build (per level
pair the M2M and L2L steps and the two octant block sets, per level its 15 M2L coaxial tables and its stored M2L block
sets), whose lengths `HelmholtzTables::part_lens` gives from the agreed inputs alone; each rank builds its share
(`HelmholtzTables::build_share`, with its store), one `NodeBuffer` carries the shares, the leader copies every part into
one window in the build's order of its parts, and every rank makes the tables from it (`HelmholtzTables::from_shared`).
At kD = 1000 on W1 the defaults' tables have 28 parts (no M2L tables: the diagonal form takes every offset of its
levels), so the fill's time is about its largest part's. Measured in `tetraleaf-validate/results/helmholtz-ch8-0c3.md`.

## 5. Packing

One window per family and build (all levels' dense matrices in one window, at offsets), not one per part: each
window is a shared segment with a backing file (Open MPI's `osc` component), and a build has hundreds of parts. A
table then holds `(Arc<NodeWindow<T>>, offset, len)` for each level it reads.

How the tables hold a part without depending on MPI: `tetraleaf-tables` stays free of MPI (root `CLAUDE.md`,
"MPI"), so it gets an owner type of its own, a slice of shared values that is either an `Arc<Vec<T>>` (as now) or
an `Arc` of a `Send + Sync` owner of `tetraleaf-exec`'s that holds a `NodeWindow` range. As built at CH8.0b (the user at its plan,
2026-12-09: "Owned guard + dependency (Recommended)"): `tetraleaf_tables::helmholtz::shared::SharedValues<T>`
is either an `Arc<Vec<T>>` or an `Arc<dyn ValuesHolder<T>>` (`Send + Sync`, `values() -> &[T]`), and
tetraleaf-exec's holder is a range of a window read through the owned guard `tetraleaf_node::SharedRead`
(`NodeWindow::read_arc`), which a family's window keeps for as long as its tables live. So a table reads `&[T]`
through `Deref` as before, with no guard per call and no inner loop changed; the guard counts as live for the
tables' whole life, so a finalisation with them alive aborts the process. The per-call guard or closure that this
paragraph weighed before was not taken: it would have restructured every reader of the three families.

The diagonal form (CH8.0c1): `DiagonalM2l` holds each class's transfer functions and `Conversions` its Legendre and φ
tables as `SharedValues`, and each has a `from_shared` (the offsets' maps and the conversions' layout are made on every
rank from the degree, cheaply). Every rank chooses the levels and classes alike (`diagonal::choose`, agreed inputs); the
leader builds them; one window of `Complex<T>` holds every chosen level's classes at offsets and one of `T` the distinct
conversions (keyed by degree and power scale) once each, so two windows per build at most. Complex values enter a window
through `tetraleaf-node`'s `Plain` for `num_complex::Complex<f32>` and `Complex<f64>` (`#[repr(C)]`; the user at
CH8.0c1's plan: "node depends on num-complex (Recommended)"). The φ step's plans stay per rank.

The RCR tables (CH8.0c3): `HelmholtzTables` holds each part's values as `SharedValues` (a coaxial step's real then
imaginary parts in one run, each block set in one), one window of `T` holds every part at offsets, and the
applications take a part's slice once per call. `level_bytes` counts a level's values wherever they live,
`level_bytes_on_rank` (the report's bytes) those the rank allocated, so the largest over the node is the node's copy.

## 6. Bit identity

A shared part is the part the private build computes from the same key: the same function on the leader, written
into the window, read by every rank. The outputs are therefore the private tables' bit for bit at every rank count;
CH8.0b and CH8.0c test it at 1, 2 and 4 ranks (CI) and at 40 ranks per node on Kathleen, against the option off.

## 7. Memory accounting, and the signatures

With the window on, the dense budget counts a window's bytes once per node: a level fits if the node's copy fits
`min(dense_budget, dense_node_budget)`, undivided (the user at CH8.0b's plan, 2026-12-09: "min(per-rank, node),
undivided (Recommended)"), not if a rank's copy fits the node budget over the ranks per node. The buffer budgets
of §1 stay divided. The block budget of the stored M2L y-blocks (`block_budget`, 512 MiB by default) was never divided by
the ranks per node: under `PerNode` it bounds the node's one copy (CH8.0c3), so the same levels store blocks as per rank
and the node holds one copy instead of one per rank. The levels the budgets admit then no
longer depend on the ranks per node. The diagonal form's conversions likewise (CH8.0c1; the user at its plan: "Once per
node (Recommended)"): under `PerNode` a level takes the form where its conversions fit the signature budget per node,
undivided, and the rest of its scratch (the threads', the sources' signatures, the floor of accumulators) fits the rank's
share (`HelmholtzOperator::with_diagonal_tables_budget`, `scratch_shape_without_tables`); the signatures, until CH8.0c2a
(below), still depended on the ranks per node. At one rank per node this rule is looser than the per-rank check (the conversions
and the rest each within a budget, not their sum), so the node may hold up to the conversions plus a whole budget.
`NodeWindow::bytes_on_rank` reports the leader's bytes and 0 elsewhere, for the
resident memory per rank. The resident memory per node (the shared segment counted once) as measured at CH8.0d
(`tetraleaf-validate/results/helmholtz-ch8-0d.md` §2; the ranks' proportional set sizes summed over the node by time,
`tetraleaf_validate::node_memory`): with one rank per core the node's growth over a run is 0.51–0.52× per rank's at the
same levels (W1 at kD = 100 and 500, W3; Kathleen) and 0.33–0.35× where per rank sends levels to RCR (kD = 1000); at one
rank per node 1–2 % above per rank's, the fill's buffers beside the windows.

The diagonal form's source signatures (CH4.1b's question 1) are not tables: they change at every evaluation. CH8.0c2a
shares them per node (the user at its plan, 2026-12-09, all as recommended) with a second window type in `tetraleaf-node`,
`NodeBuffer<T>` (its `unsafe` under CH8.0a's exception: "NodeBuffer as proposed (Recommended)"): each rank of the node
allocates a segment of its own in one `MPI_Win_allocate_shared` window, the segments checked to lie one after another;
`NodeBuffer::write` is collective over the node (an epoch, `MPI_Win_sync`, the barrier, `MPI_Win_sync`, the rank writes
its own segment, the same three again), and reads go through a borrowed counted guard (no owned guard), so that no rank
reads while any rank writes: a write takes the buffer mutably and waits in its first barrier for every rank to enter.

Under `NodeTables::PerNode` (unless the doc-hidden `signatures_per_rank`, a measurement setting, or `pair_calls`) every
diagonal level's signatures are the node's ("Every diag level, balanced (Recommended)"): at build, on the final plan,
each rank's sources with a diagonal pair are gathered by key to the node's leader, which gives each key of their union
an owner, the holding rank (so one with the multipole) that owns the fewest so far, ties to the lower rank, and an index
among the owner's; one buffer holds every rank's largest share over the levels; at every level call each rank forms its
share by S → F into its segment inside the collective write, and the targets read each pair's signature at its owner's
segment (`tetraleaf-exec`'s `helmholtz/node_signatures.rs`). A signature depends on its multipole alone, so the output is
the per-rank signatures' bit for bit. The budget ("Conversions + sigs per node (Recommended)"): a level takes the form
where its conversions plus the node's union of its V sources' signatures (the largest union over the nodes, counted at
build by a gather of keys to each leader) fit the signature budget per node undivided, and the threads' scratch and the
floor of accumulators fit the rank's share; the rank holds no source signature of its own. The levels then no longer
depend on the ranks per node through a per-rank share of the signatures, only through which ranks share a node (the
union is larger at 1 × 40 than at 40 × 1, and always at most the ranks' sum). The budget is a check per level: the buffer
holds each rank's largest share over the levels, which over the node may exceed the largest level's union (bounded by
the sum over the levels' unions), and the union counts every V source, not only those with a diagonal pair. Under
`PerNode` the settings that decide the signatures (`signatures_per_rank`, `pair_calls`, the signature budget) are agreed
in the build's first step. A buffer that MPI cannot share as one slice (`WindowError::Unshared`, agreed over the node)
panics on every rank of the node. Measured in `tetraleaf-validate/results/helmholtz-ch8-0c2a.md`.

## 8. Laplace

Left out (the user, 2026-12-09: "Leave out, with reason (Recommended)"). Laplace's tables do not depend on the level
(scale invariance): one set for every level, about 17 MB per rank at f64 p = 8 (316 matrices of 81 × 81), 0.7 GB
per node at 40 ranks, against Helmholtz's tables per level. Phase 5N's spike measured what a window gives Laplace's
Dense (node-m2l.md §2.6): 2.4–5.8× below private copies at one rank per core, but Rotation stayed faster at f64
p = 8, and ranks × threads gave the same per-pair cost; Laplace's default since Phase 6 T11 is Batched or the
plane-wave M2L, not Dense. Sharing them would touch Laplace's paths (constraint 1, D9's runs) for no measured gain.

## 9. Placement and failure modes

- First touch: the leader zeroes and fills the window, so its pages sit on the leader's socket. Phase 5N's spike found
  a window per socket no better than one per node (node-m2l.md §2.6, within 12 % on Kathleen). Measured at CH8.0d
  (report §3): at 40 × 1 under the defaults per node evaluates faster than per rank (2.52 against 3.60 s at kD = 500, the
  same levels), the signatures per node outweighing any remote reads; under `--m2l batched`, where the window holds a
  Batched level that per rank sends to Rotation and the form, 1.14–1.2× slower.
- The backing store: on Linux Open MPI backs the segment by a file (`/dev/shm` or its session directory). As recorded at
  CH8.0d (report §5): on Kathleen `/dev/shm/tetraleaf-<user>-<job>` (`TMPDIR` in jobs), tmpfs of 95 GB, RAM counted with
  the rest (3.4 GB of windows at kD = 1000, 40 × 1); on locust `TMPDIR` on `/data` (XFS, 96 % full), where
  `tools/gh200/env.sh` sent Open MPI's backing files, which cost the per-node build 1.5–1.6× against `/dev/shm` and
  left the evaluation unchanged. Since CH8.0d's sign-off `env.sh` backs the one-sided windows (`osc_sm`, `osc_rdma`) in
  `/dev/shm` and the rest in `TMPDIR`.
- A panic in `fill` leaves the node's other ranks in the barrier, as any one-rank panic in a collective; the fills
  are table builds that do not panic on agreed settings (the f64 range is checked before any table is built,
  CH2.3b).
- A window dropped on a thread that may not call MPI panics before calling MPI; one dropped after `MPI_Finalize`
  frees nothing.
