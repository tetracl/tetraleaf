# CHA.22 The redistribution on one rank and the evaluation's "other"

Started 2026-12-18 on `tbetcke/h-cha-22`, a solo session off the lanes (fmm-8a's message, 2026-12-18: the lane rules
apply, every question takes the recommended option, merge on green under the standing yes). Roadmap: CHA.22 (added at
group A, CHA.6d, B42). Section HA: no proposal §10 row, no issue; acceptance is the roadmap's *Done when* with
constraint 1.

## Goal
Measure `Redistribution::forward_into` and `backward_into` by part, and give the parts a rank does not need (one rank,
items already in place) a path without them, every output bit for bit.

## Acceptance (roadmap *Done when*, verbatim)
The forward and backward measured by part (copy, pack, exchange, unpack) at 1, 2 and 40 ranks; where a part is not
needed (one rank, items already in place) a path without it, every output bit for bit; Laplace within D9 on locust and
Kathleen (constraint 1: `tetraleaf-plan`'s `redistribute.rs` and `tetraleaf-exec`'s `fmm`).

## Read first
- `tetraleaf-plan/src/redistribute.rs` (the module docs, `forward_into`, `backward_into`, `Sender`, `Receiver`,
  `Cycles`); rlst 0.12.0's `SparseRoutes::route` (the own block a `copy_from_slice`, no MPI).
- `tetraleaf-validate/results/helmholtz-group-a.md` §4 (B42: "other" 0.03 → 34.7 ms at #83, CUDA f64 p = 8, N = 10⁶).
- `tetraleaf-exec/src/fmm.rs`' `run` (`forward_into` on the host, `forward` on a device, `backward_into` then `unpack`);
  `helmholtz/fmm.rs`' three calls.

## What one call does today
`forward_into(payload, w, received)`: (1) **copy** `payload.to_vec()` into a send buffer; (2) **pack** the sender's
cycles in place (caller order → by destination rank; the identity on one rank: no cycle); (3) **exchange** rlst's routes
into `received` (one rank: the own block `copy_from_slice`d, no MPI); (4) **unpack** the receiver's cycles in place
(arrival order → leaf order: a random permutation by swaps of w-value chunks). `backward_into` the mirror: copy
`results`, the receiver's inverse cycles, the reversed routes, the sender's inverse cycles. On one rank (2), and in the
exchange the MPI part, do nothing, but (1) and (3) each copy every value and (4) swaps every chunk out of place.

## Changes (tetraleaf-plan only)
1. **A local rank** (`Redistribution::stays_local`, doc-hidden): every item it sends stays on it and every item it
   receives comes from it (its sender's and receiver's counts on other ranks all zero; on one rank always, on several
   ranks under the "owners" input). No other rank has a route to or from it, so its path needs no agreement. Its receiver
   keeps the slots (arrival a → received slot, 4 bytes per item) instead of the cycles (at most 6): forward is one
   scatter `received[slot[a]] = payload[a]`, backward one gather `returned[a] = results[slot[a]]`, straight between the
   caller's slices: no copy, no pack, no exchange. Where the slots are the identity (items already in leaf order) a
   `copy_from_slice`.
2. **Items already in place** on any rank: where the sender's cycles are empty (items already grouped by destination),
   forward sends the caller's `payload` as it is, without the copy; where the receiver's are empty (received order =
   arrival order), backward sends `results` as it is.
3. **The full path kept** as the trusted path and for the measurement: `Redistribution::with_full_paths` (doc-hidden;
   local, no communication: the receiver's cycles rebuilt from the slots) runs every part on every rank as before.
4. **Parts timed**: doc-hidden `forward_into_timed` and `backward_into_timed` return `RedistributionTimes { copy, pack,
   exchange, unpack }` (clock reads between the parts only; a part a path skips reads zero; the local path's scatter is
   its unpack). `forward_into` and `backward_into` call the same code and drop the times.
5. Module docs ("What moves", "Memory and traffic"), the crate's `CLAUDE.md` row, `examples/redistribution_cost.rs`
   (parts, both paths, three inputs, per_item 1 and 4).
- No change to `tetraleaf-exec`: its `run` calls `forward_into`, `forward` and `backward_into` as they are; the Laplace
  and Helmholtz FMMs take the new paths through them.
- Modelled transfer (the SKILL's rule for data movement): one rank, N items, w values of 8 bytes: today forward reads
  and writes 8Nw bytes three times (copy, rlst's copy, the swaps, each swap two reads and two writes of a chunk); the
  local path once (a scatter). N = 10⁶, w = 1 forward and o = 4 backward: 8 MB and 32 MB per pass. Several ranks: the
  same bytes on the wire; a rank not local saves the copy only where its data is already in place.

## Tests that prove it
- Unit (`src/redistribute_tests.rs`, no MPI): the local receiver's scatter and gather equal the cycles' `apply` and
  `apply_inverse` on random permutations, chunk sizes 1, 3, 4, bit for bit; identity slots; the conversion to cycles.
- `tests/mpi_regressions/redistribution.rs` (1, 2, 4 ranks; CI 2 and 4): on every scenario and input distribution, the
  shortest paths' `forward`, `forward_into`, `backward`, `backward_into` and the timed variants equal `with_full_paths`'
  bit for bit (f64 × 3, u32 × 1, f64 × 4); the existing oracle (the dense all-to-all-v) and round trips unchanged;
  `stays_local` true on every rank at one rank and under `Owners`, false on some rank under `Share` on several ranks
  (agreed and asserted on every rank alike); the wrong-length panics of the local path (no communication) on that rank
  alone, the others completing.
- tetraleaf-exec unchanged: its tests (`mpi_exec`, `invariance`, the Helmholtz executables, `shadow`) run the new paths
  and must pass bit for bit as they are.

## Checks
`/verify` (fmt, Clippy, `cargo test`, docs; the MPI list at 2 and 4 ranks; Laplace's protection: outputs by the tests,
times by D9). `mpi_regressions` at 1, 2, 4 and 8 ranks on the M6 (correctness). Heavy checks on Kathleen if the Mac is
loaded (`check.sbatch`).

## Machine runs (through the slot ledger; locust's owner fmm-lane-locust, Kathleen's fmm-lane-kathleen)
1. **Kathleen** (`test`, 2 nodes, or `singlenode` when a slot is free): `redistribution_cost` at N = 10⁶ at 1, 2 and 40
   ranks on one node (and 80 on two where `test` runs it), inputs "all on rank 0", "random share", "owners", per_item 1
   (charges) and 4 (the output with gradients), both paths alternated, five repeats, the slowest rank's part times. This
   is the *Done when*'s "by part at 1, 2 and 40 ranks".
2. **Kathleen D9** (`singlenode`, `group-a-kathleen.sh` stages `anchor aligned` with A = `main`'s tree, B = the branch):
   Laplace's benchmark host, five runs a side, normal and aligned; "other" before and after.
3. **locust D9** (`GATE=1 group-a-anchor.sh <main> <branch>`, host and CUDA, parts `chr2 dense`): five runs a side; CUDA
   f64 p = 8's "other" before (≈ 34.7 ms) and after.
4. **locust parts** (`redistribution_cost` at 1 and 2 ranks, as 1.): optional, after 3. in the same hold.
- Reading (stated before the runs): D9 passes where every row of the same strategy overlaps `main`'s range with equal
  errors (the anchor's reading of group A); a row outside it is a placement question (CH8.1d's and group A's reading:
  the aligned build decides on Kathleen). The trim is "done" where the local path's parts read below the full path's at
  one rank; no timing threshold is a pass or fail of the code, whose bits are the tests'.

## Constraints and risks
- Constraint 1: `redistribute.rs` is Laplace's path. Bits: a permutation moves values, never computes one, so every
  output is bit for bit by construction and by the tests. Times: D9 on locust and Kathleen.
- Constraint 2 (determinism): unchanged; the received order is the same function of the keys.
- MPI discipline: the local path skips only point-to-point messages that no route names (no other rank has this rank
  as a source or destination), so no rank waits; no collective added or removed.
- `tetraleaf-plan`'s interface: additions only, all doc-hidden (a measurement and oracle surface).
- Memory: the local receiver 4 bytes per item instead of at most 6; the full path's conversion allocates the cycles
  (measurement only).

## Decisions taken as recommended (standing rule, 2026-12-17)
1. The trim's scope: the local rank's direct path and the in-place borrows (the *Done when*'s "one rank, items already in
   place"); the multi-rank unpack stays in-place cycles (an out-of-place unpack needs a second receive buffer per call;
   its time at 40 ranks is measured and left to a follow-up if it matters): recommended; standing rule, 2026-12-17.
2. The oracle: the full path kept selectable (`with_full_paths`), doc-hidden: recommended; standing rule, 2026-12-17.
3. The part times through doc-hidden `_timed` variants of the plan's API rather than a copy of the parts in the example:
   recommended; standing rule, 2026-12-17.
4. `tetraleaf-exec` unchanged (the FMMs reach the paths through the same calls): recommended; standing rule, 2026-12-17.

## Members (checkpoints)
- Plan: bb9b1c81.
- Code: the local path, the borrows, the full path and the timed parts (42b32209); the example's parts, the module docs
  and the crate's `CLAUDE.md`; the run script (3021bc8d); the self-review's notes (4ed12855: sorted ranges reach both
  borrows, instrumented once at 4 ranks: 1,201 forward and 949 backward borrows with data); the local forward a gather by
  origin (cbed1e42, below).
- Kathleen job 693677 (node-c11a-007, at 3021bc8d): the parts at 1, 2, 40 ranks. One rank: backward 35.1 → 13.6 ms (the
  gather by slot against copy 5.4 + inverse cycles 24.0 + rlst's copy 5.7), forward 9.0 → 8.4 ms only: the scatter by
  slot (random writes) 8.4 ms against the cycles' 6.1. Hence cbed1e42: the local forward gathers by each received item's
  origin position (random reads, writes in order; no extra memory: `origins` is kept anyway). D9 at 3021bc8d: every host
  row 6.5–15.5 % faster, ranges apart, errors equal; "other" 52 → 33 ms (f64), 36 → 25 ms (f32). Superseded by 693688.
- Mac checks at 4ed12855: fmt, Clippy (workspace), docs, `cargo test --workspace` at opt-level 1 (91 executables), the
  MPI list at 2 and 4 ranks (every launch passed); `mpi_regressions` at 1, 2, 4 at cbed1e42.
- Kathleen job 693688 (cbed1e42): the gather by origin forward 8.7–9.0 ms, no better: each chunk a slice copy of runtime
  length (a `memcpy` call per item). 5328e3ee moves chunks of 1–4 values as arrays.
- Kathleen job 693690 (node-c11a-002, at 5328e3ee, the final code): one rank forward 9.0 → 6.3 ms, backward 33.8–35.2 →
  10.5–15.4 ms; 2 ranks on the owners 4.8 → 3.2, 17.5 → 7.7 ms; ranks that exchange unchanged. D9 normal and aligned:
  every host row 10.7–19.7 % faster, ranges apart, errors equal; "other" f64 52–54 → 27–33 ms, f32 35–36 → 19 ms. Report
  `tetraleaf-validate/results/helmholtz-cha-22.md` (§2, §3); follow-up CHA.22a on the roadmap (§5).
- Mac: `mpi_exec` at 8 ranks and the ignored `multi_rank` (release) at 1, 2, 4, 8 ranks passed (built at 4ed12855); at
  5328e3ee workspace Clippy, `cargo test --workspace` at opt-level 1 (91 executables) and the MPI list at 2 and 4 ranks
  (36 launches) passed. Draft PR #418, CI green.
- Merged `origin/main` (group I: task scripts in `tools/helmholtz/tasks/`, `run-repo-checks`; `tetraleaf-plan/CLAUDE.md`
  condensed, CHA.22's lines re-added in its form); `mpi_regressions` at 1, 2, 4 after it.
- locust 13:43–14:08 (at 03a49dc8): D9 host and CUDA every row faster, errors equal (CUDA f64 p = 8 `Dense` 54.5–59.3 →
  30.4–30.5 ms, "other" 32.1 → 7.1 ms); the parts at 1, 2, 40 (one rank forward 8.2–9.2 → 3.1–3.3, backward 16.5–21.0 →
  4.5–5.1 ms). Report §4. Roadmap ticked, progress entry written; PR #418 ready.

## Decisions taken as recommended (standing rule, 2026-12-17), added at the runs
5. The local forward a gather by origin rather than the planned scatter by slot, and every local chunk of 1–4 values moved
   as an array: the measured option (Kathleen 693677: the scatter 8.4 ms against the in-place cycles' 6.1 at N = 10⁶,
   w = 1; 693688: the gather by slices 8.7–9.0; 693690: by arrays 6.3); standing rule, 2026-12-17.
6. The multi-rank pack and unpack left in place (decision 1) with a roadmap line, CHA.22a, as the measurement asks for one
   (2 ranks of a random share: 25 of backward's 31 ms in the two reorders); recommended; standing rule, 2026-12-17.

## Pending runs
None.

## Open questions
None.
