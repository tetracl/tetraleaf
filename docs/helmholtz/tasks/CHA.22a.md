# CHA.22a The redistribution's pack and unpack out of place on ranks that exchange

Started 2026-12-19 on `tbetcke/h-cha-22a`, a solo session off the lanes (fmm-8a's message, 2026-12-19: the lane rules
apply, every question takes the recommended option, merge on green under the standing yes; usage tight, so no campaign
beyond the *Done when* and at most one review pass). Roadmap: CHA.22a (added at CHA.22, its report §5). Section HA: no
proposal §10 row, no issue; acceptance is the roadmap's *Done when* with constraint 1.

## Goal
On ranks that exchange, move the values into the send buffer and out of a receive scratch by gathers (one pass each)
instead of a copy and two reorders in place by cycles, where the measurement says it is faster, every output bit for bit.

## Acceptance (roadmap *Done when*, verbatim)
A gather into the send buffer and out of a receive scratch (CHA.22's array moves) measured against the cycles by part at
2 and 40 ranks on the inputs that move items, the memory per call stated, adopted where faster with every output bit for
bit (`with_full_paths` the oracle), Laplace within D9 on locust and Kathleen.

## Read first
- `tetraleaf-plan/src/redistribute.rs` (`forward_into_timed`, `backward_into_timed`, `Sender`, `Receiver`, `Cycles`,
  `gather_chunks`); `docs/helmholtz/tasks/CHA.22.md`; `tetraleaf-validate/results/helmholtz-cha-22.md` §2, §5.
- rlst 0.12.0's `SparseRoutes::exchange_into` and `exchange_back_into` (the caller's slices; the own block copied).

## What a call does on a rank that exchanges (CHA.22's path)
forward: (1) copy `payload` into a send buffer; (2) the sender's cycles in place (caller order → by destination);
(3) the exchange into `received` (arrival order); (4) the receiver's cycles in place (arrival → received order).
backward: (1) copy `results`; (2) the receiver's inverse cycles; (3) the reversed exchange into `returned`; (4) the
sender's inverse cycles. Kathleen job 693690 at N = 10⁶: 2 ranks of a random share backward 31 ms, of which 13.4 pack and
11.3 unpack; rank 0 holding all at 40 ranks backward 33.6 ms, 24.5 of them unpack.

## Changes (tetraleaf-plan only)
1. **The orders as gathers.** `Sender` and `Receiver` keep each permutation as two index arrays (`Gathers`): the slot
   of every element in the target order (`slots`, from `bucket`) and the source of every target slot (`sources`, its
   inverse); none where the permutation is the identity. The cycles (`Cycles`) are built only by `with_full_paths`.
2. **forward** (not full): send buffer = the caller's `payload` where the sender is the identity (CHA.22's borrow), else
   a gather `send[s] = payload[sender.sources[s]]` (copy and pack in one pass); then on a local rank the arrivals are the
   send buffer itself (no exchange, CHA.22's local path), else the exchange into `received` where the receiver is the
   identity, else into a receive scratch; then `received[r] = arrived[receiver.sources[r]]` (unpack in one pass).
3. **backward** (not full): send buffer = `results` where the receiver is the identity, else
   `send[a] = results[receiver.slots[a]]`; the reversed exchange into `returned` where the sender is the identity, else
   into a scratch (a local rank: none, its arrivals are its sends); then `returned[i] = arrived[sender.slots[i]]`.
   The local path of CHA.22 is this path without the exchange: the same reads and writes as today (its `forward_local`
   and `backward_local` read `origins`' positions, which are the receiver's `sources` on a local rank).
4. Every chunk moved by `gather_chunks` (widths 1–4 as arrays, CHA.22 decision 5). `with_full_paths` unchanged in
   behaviour: every part as before CHA.22, the cycles in place: the oracle and the baseline. `RedistributionTimes`:
   `copy` the full path's copy, on the gathers' path the allocation of the send buffer and the scratch; `pack` the
   gather into the send buffer; `exchange`; `unpack` the gather out of the scratch.
5. `new`'s own exchange of keys and positions gathers into its send vector instead of reordering a copy in place.
6. Module docs ("Paths", "Memory and traffic"), the crate's `CLAUDE.md` line, `examples/redistribution_cost.rs`' docs
   (`short` now the gathers).
- **Modelled transfer and memory** (the SKILL's data-movement rule). Per call with w values of 8 bytes per item, n items
  moved: the cycles read and write each value three times on each side (copy, swaps: each swap two reads and two writes
  of a chunk) plus the exchange; the gathers once per side plus the exchange. Memory per call: as before one send buffer
  (8wn bytes, none where in order), plus one receive scratch (8w per received item forward, per returned item
  backward; none on a local rank or where the target order is the arrival order). Kept per item: 8 bytes on each side
  where the order is not the identity (slots and sources) instead of the cycles' at most 6; N = 10⁶ items moved both
  ways: +4 MB per rank at most. No change to the bytes on the wire.
- No change to `tetraleaf-exec` (its `run` calls `forward_into`, `forward`, `backward_into` as they are).

## Tests that prove it
- Unit (`src/redistribute_tests.rs`, no MPI): `gathers_between_slices_move_chunks_as_the_cycles_in_place` (random and
  identity permutations, chunk widths 0–7: the gathers into a slice and into a new vector against the cycles in place, bit
  for bit; it replaces CHA.22's local receiver test, the local path being the same gathers); `check_simulated` (1–5
  simulated ranks, random and hand-made routing, width 3) runs both representations on every pack and unpack.
- `tests/mpi_regressions/redistribution.rs`' `check_paths` (CI at 2 and 4 ranks, by hand 1, 2, 4, 8): every scenario and
  input distribution, the library's `forward`, `forward_into`, `backward`, `backward_into` and the timed variants bit for
  bit `with_full_paths`', per_item 1, 3, 4 and now 7 (the generic slice width); the dense all-to-all-v oracle and the
  round trips unchanged; the wrong-length panics on the rank alone.
- tetraleaf-exec unchanged: its tests (`mpi_exec`, `invariance`, the Helmholtz executables) run the new path bit for bit.

## Checks
`/verify` (fmt, Clippy, `cargo test`, docs; the MPI list at 2 and 4 ranks; Laplace's protection: bits by the tests,
times by D9). `mpi_regressions` at 1, 2, 4 and 8 ranks on the M6 (correctness). Heavy workspace checks on the M6 (no
other session runs).

## Machine runs (through the slot ledger)
1. **Kathleen** (`singlenode`, one job): `cha-22-parts.sh <out> 2 40` (N = 10⁶; inputs all on rank 0, random share,
   owners; W = 1, O = 4; full = the cycles, short = the gathers, alternated, 7 repeats, the slowest rank's part times),
   then D9 (`STAGES='anchor aligned' group-a-kathleen.sh`, A = `main`, B = the branch). The *Done when*'s "by part at 2
   and 40 ranks" and Kathleen's D9.
2. **locust**: D9 (`GATE=1 group-a-anchor.sh <main> <branch>`, host and CUDA, parts `chr2 dense`), then
   `cha-22-parts.sh <out> 2 40` in the same hold.
- Reading (stated before the runs): the gathers are adopted for a call where its median over the repeats is below the
  cycles' at 2 and 40 ranks on the inputs that move items (all on rank 0, random share) on both machines; a call where it
  is not keeps the cycles (a per-direction choice), recorded with its numbers. D9 passes where every row of the same
  strategy overlaps `main`'s range with equal errors (the anchor's reading of group A); the one-rank FMM takes the local
  path, whose reads and writes are CHA.22's, so the expected outcome is "overlap"; a row apart is a placement question
  (the aligned build decides on Kathleen).

## Constraints and risks
- Constraint 1: `redistribute.rs` is Laplace's path. Bits: a permutation moves values, never computes one; the tests hold
  it bit for bit. Times: D9 on locust and Kathleen.
- Constraint 2 (determinism): the received order is the same function of the keys.
- MPI discipline: the same point-to-point messages in the same order; no collective added or removed; a wrong-length
  slice still takes part in the exchange with default buffers before panicking.
- `tetraleaf-plan`'s interface: none changed (the doc-hidden `RedistributionTimes` fields' meaning on the gathers'
  path documented).
- Risk: the scratch's allocation (zeroed pages touched first by MPI) may cost what the gathers save; the parts show it
  (`copy` holds the allocations).

## Decisions taken as recommended (standing rule, 2026-12-17)
1. Both sides' permutations as two index arrays (gathers both ways, the *Done when*'s "gather … out of a receive
   scratch") rather than one array with a scatter on one side: recommended; standing rule, 2026-12-17.
2. The scratch allocated per call (as the send buffer is) rather than kept in the `Redistribution` (a buffer of a
   generic `T` kept across calls needs `unsafe` or a type-erased cache): recommended; standing rule, 2026-12-17.
3. The cycles kept only for `with_full_paths` (built there), the default holding the gathers: recommended; standing
   rule, 2026-12-17.

## Members (checkpoints)
- Plan: 9500e47b.
- Code: the gathers and the full path's cycles, unit tests, `check_paths` width 7, docs (1c345cc9). `mpi_regressions` at 1,
  2, 4, 8 ranks on the M6 passed at 1c345cc9.
- Kathleen job 693981 (node-c11a-038, at 1c345cc9; A = `main` 8b600320): the parts at 2 and 40 (7 repeats) and D9 normal
  and aligned; locust 12:01–12:24: D9 host and CUDA, the parts at 2 and 40. Every call faster but Kathleen's backward of a
  random share at 40 ranks (1.62 → 1.84 ms); D9 every row overlapping or faster, errors equal, on both machines.
- Self-review (one subagent pass): no code defect; `check_paths`' doc, the plan's test wording and `new`'s peak (the keys
  held twice) noted. fa350d48: the send buffers collected by the gather (no fill with default values), `new` skips its copy
  where in send order, the docs.
- Kathleen job 694001 (node-c11a-037) and locust (12:24), the parts at 2 and 40 at fa350d48, 21 repeats: the same picture,
  Kathleen's 40-rank random-share backward 1.73 → 1.92 ms, locust's 1.23 → 1.02. Report
  `tetraleaf-validate/results/helmholtz-cha-22a.md`.
- Mac at 1c345cc9: fmt, Clippy (default and workspace), docs, `cargo test --workspace` at opt-level 1 (93 executables), doc
  tests, the MPI list at 2 and 4 ranks (36 launches), `repo-checks.py`; at fa350d48 the same, and `mpi_regressions` at 1,
  2, 4, 8 (see the progress entry).

## Decisions taken as recommended (standing rule, 2026-12-17), added at the runs
4. The gathers adopted in both directions, against the plan's reading (a call slower anywhere keeps the cycles): Kathleen's
   backward of a random share at 40 ranks reads +0.19 ms (+11 %, 25k items per rank, both runs), while backward saves
   11.3–22.6 ms in Kathleen's other cases and is faster in every locust case; a change of reading after the data with that
   margin, the measured option (standing rule, 2026-12-17). No per-size choice: no data places a crossover.
5. The send buffers collected by the gather (`Vec<[T; N]>::into_flattened`, no `unsafe`) rather than filled with default
   values first; the receive scratch stays zero-filled (MPI writes into an initialised slice; a scratch kept across calls
   needs `unsafe` or a type-erased cache, decision 2): recommended; standing rule, 2026-12-17.

## Pending runs
None.

## Open questions
None.
