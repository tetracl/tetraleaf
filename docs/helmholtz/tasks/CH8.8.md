# CH8.8 The multipole exchange's buffers per node

Started 2026-12-15 on `tbetcke/h-ch8-8`. Roadmap: H8, "CH8.8 The multipole exchange's buffers per node" (added at the HR,
H0 and H8 gate, review 2026-12-14, A28; the user, 2026-12-14: "Accept all (Recommended)"; off the priority list, taken by
name on the Kathleen lane, whose list is done). Proposal: no §10 row (a gate's follow-up); §2 (constraints 1, 2, 7, 9);
§6.6 (the distributed path, correction C4: "The multipole exchange's buffers are not under the cap").

## Goal
Bound what the multipole exchange holds per rank, and so per node, to one level's buffers instead of every level's, or
record why a bound is not worth it.

## Acceptance (the roadmap's *Done when*, verbatim)
"the buffers bounded per node (a cap, or the exchange in rounds), the outputs bit for bit, the node's Pss on W1 at
kD = 1000 measured before and after; or the reason a bound is not worth it."

## What the finding says, checked against the tree (2026-12-15)
- **A28** (`docs/reviews/2026-12-14-H8.md`): "The multipole exchange's buffers (6.7–10.8 GiB per node at 160 ranks per
  node, counted) have no cap and no owner; CH8.1's 'memory per rank and per node bounded' holds for the top's buffers
  only."
- **Where they live.** `tetraleaf-plan/src/exchange_tree.rs`, `TreeLevel`: per level a `send_buffer` (the stage-0 sends),
  a `forward_buffer` (the forwards), a `staging` buffer (every receive, by stage and peer) and a `receive_buffer` (the
  same values by box), all allocated and zeroed in `TreeExchange::new` and held for the exchange's life. So a rank holds
  Σ_l (sent + forwarded + 2 × received) at once, though the blocking `forward(level)` uses one level's at a time.
  `MultipoleRouting::Direct`'s `LevelExchange` holds a send and a receive buffer per level the same way.
- **Who reads them after a level's forward.** The evaluator's `ReceivedMultipoles` event (right after the level's
  `forward`), `MultipoleExchange::receive_buffer(level)` (tests; `tetraleaf-exec`'s device operator reads the event's
  slice, not the accessor), and the overlapped path, which posts every level at once and so needs every level's buffers
  together. The Helmholtz FMM has no overlapped path (CH8.6c); Laplace's `Fmm` has one.
- **What CH8.2's outputs give per level** (archive `kathleen/ch8-2/`, "Top and stores per level", the received MiB less
  the top's written slots, the largest rank; the exchange's and the reduction's together):

  | case | cap | ranks | levels 2–7, MiB | Σ | largest |
  | --- | --- | ---: | --- | ---: | ---: |
  | W1 kD = 1000 | 1 GiB | 1 × 40 | 34.9, 27.9, 11.9, 8.1, 7.1, 4.4 | 94 | 37 % |
  | W1 kD = 1000 | 4 GiB | 2 × 40 | 0, 7.5, 10.4, 5.8, 4.7, 3.0 | 31 | 33 % |
  | W1 kD = 1000 | 4 GiB | 4 × 40 | 0, 6.7, 10.4, 6.1, 4.2, 2.2 | 30 | 35 % |

  Under the default (4 GiB, CH8.2) the buffers are 73.7–75.9 MiB a rank, 2.0–2.4 GiB a node, beside a node's peak Pss of
  35.3–38.8 GB (5.8–6.2 %), on Kathleen's 188 GB nodes. Held one level at a time they would be about a third of that:
  about 1.4–1.6 GiB a node less at 40 ranks per node (an estimate from the largest rank per level, to be measured). At
  160 ranks per node (oversubscribed, the 1 GiB cap) they were 6.8–11.1 GiB a node, 15–26 % of the peak.

## Options (question 1)
- **A. One level's buffers at a time (recommended).** An opt-in setting of the multipole exchange in `tetraleaf-plan`,
  `ExchangeOptions::buffers: MultipoleBuffers` with `PerLevel` (every level's buffers held, as now; the default, Laplace's)
  and `Shared` (one scratch for the send, forward and staging buffers and one receive buffer, each sized to the largest
  level, reused level after level; `receive_buffer(level)` holds the level's values until the next level's forward). The
  held values fall from Σ_l (sent + forwarded + 2 received) to max_l (sent + forwarded + received) + max_l received.
  Allocated once at build, so no allocation per evaluation and no dependence on the allocator returning pages. The
  overlapped path refuses `Shared` (a panic on every rank before any communication, as CH8.6a's rule). The Helmholtz FMM
  takes `Shared` as its default after the runs below; `HelmholtzFmmBuilder::multipole_buffers` names it. A bound by the
  largest level, not a configured cap: it still grows with the ranks per node, as the stores do.
- **B. Rounds under a byte cap.** Each level's boxes in rounds of at most a cap's bytes, so the buffers per rank are at
  most the cap. A real cap, but the forwarding tree's routes, tags (`32 stage + level`, with the round) and stages per
  round make it several times A's change in `tetraleaf-plan`, for a saving beyond A's that at 40 ranks per node is the
  largest level's ~25 MiB a rank (~1 GiB a node).
- **C. No bound.** Close it with the numbers above: under the default the buffers are ~6 % of the node's peak on a node
  at a fifth of its memory, and grow past the top only far above 40 ranks per node.

## Changes (under A)
1. **`tetraleaf-plan`** (question 1: an interface change of an exchange Laplace uses; Laplace's setting unchanged):
   `MultipoleBuffers { PerLevel, Shared }` (`Default`: `PerLevel`) in `exchange.rs`; `MultipoleExchange::new` takes it
   (agreed over the ranks with the routing); `ExchangeOptions` gains the field (`default_for` `PerLevel`), so its
   struct literals in `evaluator.rs` and `tetraleaf-exec` name it. Under `Shared` the tree's `TreeLevel` keeps its
   lengths and routes but no buffer; `TreeExchange` holds the scratch and the receive buffer, the blocking `forward(level)`
   packs into the scratch, posts, copies into the receive buffer and scatters, as now. `Direct` the same with its send and
   receive buffers. `MultipoleExchange::held_values()`: the values its buffers hold (for the harness: measured, not
   counted). `forward_all_overlapped` under `Shared` panics on every rank before posting. Module docs and the crate
   `CLAUDE.md` row.
2. **`tetraleaf-exec`**: `HelmholtzFmmBuilder::multipole_buffers(MultipoleBuffers)` and the field in the build's
   `ExchangeOptions`; the default the decision rule's (set to `Shared` in the code before the runs, so that the Kathleen
   checks run the code to be merged; reverted to `PerLevel`, with its docs, if (a)–(c) fail);
   `HelmholtzFmm::exchange_held()` the values held. Laplace's `Fmm` keeps `PerLevel`: it builds its evaluator with
   `Evaluator::with_routing`, which sets it.
3. **`tetraleaf-validate`**: `Case::multipole_buffers` (`PerLevel` in `Case::new`, the library's in `Case::defaults`),
   `--multipole-buffers per-level|shared`, a new column "exchange held MiB rank max" and "… node max" after the existing
   ones (`RankMemory::held`), the counted `exchange_buffers` unchanged in meaning. `check_defaults` follows the default.
4. **Scripts**: `tools/helmholtz/tasks/ch8-8-runs.sh` (stages `memory`, `timed`; from `ch8-7-runs.sh`), `ch8-8-tables.py` on
   `common.py`. Report `tetraleaf-validate/results/helmholtz-ch8-8.md`.

No convention changes; no dependency changes.

## Tests that prove it
- `tetraleaf-plan`, `tests/mpi_regressions.rs` (in the existing test, every scenario, the cube and the Plummer sphere):
  under `Shared`, tree at the default and the narrow tree and `Direct`, blocking: every level's receive buffer right after
  its forward, the slots written, and the `Mixer` stores bit for bit those of `PerLevel`; repeated evaluation bit for
  bit; the recorder's events and their lists unchanged (`check_batches` under `Shared`); `held_values` equal to
  max-level sums computed from the routes' lengths, and below `PerLevel`'s wherever two levels exchange;
  `evaluate_overlapped` under `Shared` refused on every rank. At 1, 2, 4, 8 ranks on the M6, 2 and 4 in CI.
- `tetraleaf-exec`, `helmholtz_fmm` (an existing check, small W1): `Shared` against `PerLevel` bit for bit (checksum and
  every output), at 1–8 ranks; the shadow check (`tests/shadow/`) unchanged under Laplace's `PerLevel`.
- `tetraleaf-validate`, `check_top` (a small case): the new columns present, `Shared`'s held values at most `PerLevel`'s,
  `check_defaults` bit for bit with the builder's default.

## Checks
`/verify` on the Kathleen lane: on the M6 `cargo fmt --all`, Clippy and tests of `tetraleaf-plan`, `tetraleaf-exec` and
`tetraleaf-validate` (exec also `cpu,metal`; `cargo check -p tetraleaf-exec --features cuda`), docs, `mpi_regressions`
at 1, 2, 4, 8 ranks, `helmholtz_fmm` at 1, 2, 4, 8 (opt-level 1); on Kathleen `check.sbatch root strict` and
`mpi.sbatch 1 2 4 8`. Constraint 1: Laplace's `PerLevel` is today's code path, `mpi_exec`, `invariance` and the shadow
check pass; no D9 unless the tree's `PerLevel` path changes beyond the buffers' ownership (then D9 on Kathleen).

## Machine runs
Kathleen, W1 at kD = 1000 (ε = 10⁻⁶, the defaults, `Assigned`, the 4 GiB cap, 40 ranks per node), the same build:
- **memory** (untimed, `--node-memory 20`): `PerLevel` and `Shared` at 1, 2 and 4 nodes, one launch each; also W3 at
  kD = 500, N = 1 M at 4 nodes, and W1 kD = 1000 at 4 nodes × 160 ranks oversubscribed (as CH8.2's counted rows) for the
  many-ranks case. *Deviation, before the runs:* the many-ranks case runs W1 at kD = 500, CH8.2's own counted case
  (`ch8-2-campaign.sh`'s `counted`: W1 and W3 at kD = 500), under the default 4 GiB cap (CH8.2's counted rows were under
  1 GiB, the default then): W1 at kD = 1000 at 160 ranks per node would need about 140 GB of a node's 188 GB (CH8.2 §4's
  3.8–3.9× from 40 to 160 ranks per node on 36–39 GB). Read: the node's peak Pss, the held and counted buffers, checksums.
- **timed**: W1 kD = 1000 at 4 × 40, `PerLevel` and `Shared`, three launches each, one setting per launch, A B B A B A.

**The reading, stated before the runs (question 2).** `Shared` becomes the Helmholtz default if (a) every checksum is
`PerLevel`'s, (b) the node's peak Pss is lower under `Shared` in every memory case, and (c) the median evaluation time of
the three timed launches is within the larger of the two settings' spreads of `PerLevel`'s: `Shared`'s median over
`PerLevel`'s, less one, at most the larger relative spread (a setting's largest launch over its smallest, less one;
`ch8-8-tables.py`, as `ch8-2-tables.py`'s `spread`). `Shared` adds no copy and no allocation, so (c) is expected to hold; a miss goes to the user as a question.
The Pss saving is reported against the estimate above (~1.4–1.6 GiB a node at 40 ranks per node).

## Constraints and risks
- Constraint 1 (Laplace): `tetraleaf-plan`'s exchange is Laplace's; Laplace keeps `PerLevel`, whose code is today's but
  for where the buffers sit (in `TreeLevel` as now). `mpi_regressions`, `mpi_exec`, `invariance` and the shadow check
  hold it.
- The calibrations made under the old default: none reads the exchange's buffers (the cost model counts values moved,
  not held; CHA.7d2); the 4 GiB cap was chosen at CH8.2 with the exchange's buffers in the node's Pss, so the report
  states whether 4 GiB still has the lowest peak with `Shared` (from the memory stage at 2 and 4 nodes, the 1 GiB cap
  as one more launch at 4 nodes), and asks to revisit the cap if not.
- Kathleen jobs at most 4 nodes (`small`); the timed and memory stages in separate launches.

## Pending runs
None. Kathleen, on the tree at `f2ae49dd` (every later commit changes docs, records and scripts, and the merge of
`origin/main` brings CHA.13; CI runs the merged tree): `check.sbatch root strict` 693028 (node-c11a-048, every step
passed, 39 min), then `mpi.sbatch 1 2 4 8` 693050 (the MPI list at 1, 2, 4 and 8 ranks, passed, 43 min).

## Results (2026-12-15; report `tetraleaf-validate/results/helmholtz-ch8-8.md`)
- Kathleen: the release binary by job 693027 (`f2ae49dd`); the campaign jobs 693038 (4 nodes,
  node-c11a-[003,005,049,059], 409 s), 693036 (2 nodes, node-c11a-[049,059], 53 s), 693037 (1 node, node-c11a-043,
  73 s); 17 launches, every one exit 0.
- Memory (one launch per setting, 4 GiB cap): W1 kD = 1000 the node's peak −2.24, −1.53, −1.40 GB (−5.0, −3.9, −4.0 %) at
  1, 2, 4 nodes × 40, the held values 0.33–0.37× per node (their fall, 2.1, 1.4, 1.3 GiB, is the peak's); W1 kD = 500 at
  160 ranks per node −0.90 GB (−2.1 %, held 0.44×); W3 kD = 500 unchanged (+4 MB): under the 4 GiB cap its exchange's
  values sit on one level, so `Shared` holds what `PerLevel` held (450.6 MiB per node both).
- Time: W1 kD = 1000 at 4 × 40, 4.577 against 4.583 s (−0.1 %, margin 0.6 %).
- Bits: every checksum the same under both settings and CH8.1d's.
- The reading: (a) and (c) pass; (b) misses on W3 only, which the setting cannot change. A miss goes to the user (the
  plan): question 4 below.
- The cap under `Shared`: 1 GiB gave the lower peak at 4 × 40 on W1 kD = 1000 (32.1 against 33.9 GB): question 5.
- The M6 (opt-level 1): `mpi_regressions` at 1, 2, 4, 8; `helmholtz_fmm` at 1, 2, 4, 8 (and 2, 4 after the merge of
  `origin/main`); `helmholtz_node`, `invariance`, `mpi_exec` at 1, 2, 4; `tetraleaf-validate`'s `helmholtz_accuracy`
  at 1 (50 s); workspace Clippy, `cpu,metal`, `cuda`, the `cpu` check, docs, fmt. The campaign's smoke (W1 kD = 100,
  `SMOKE=1`, untimed).
- Deviations from the plan: the many-ranks case at kD = 500 (recorded before the runs, "Machine runs"); the default set
  to `Shared` in the code before the runs (recorded under "Changes").

## Open questions
At the plan (the user, 2026-12-15):
1. The approach: "A: one level at a time (Recommended)".
2. The reading for the default, as stated under "Machine runs": "As proposed (Recommended)".
3. Under `Shared`, `forward_all_overlapped` panics on every rank before any communication: "Panic is fine
   (Recommended)".

On the runs (the user, 2026-12-15):
4. The default, with (b)'s miss on W3: "Adopt Shared (Recommended)".
5. The cap under `Shared`: "Follow-up task (Recommended)": CH8.9, off the list; 4 GiB stays until it runs.
6. Constraint 1 without D9 (the `PerLevel` path's messages, copies and order unchanged; the tree's blocking body moved
   into `TreeLevel::exchange`, two more values in the build's all-reduce): "Accept as placement (Recommended)".
