# Group A: CHA.6c, CHA.6d

Started 2026-12-18 on `tbetcke/h-group-a` (Mac lane; `/next-task group-a`). Roadmap: "The merged groups (2026-12-17)",
group A ("Both on CHA.6a's `driver::plane`; CHA.6d's anchor is the D9 set CHA.6b and CHA.6c owe anyway"). Both members
are HA tasks: no proposal §10 row, no issue, no `Part of`; acceptance is each line's *Done when* with constraint 1.

## Members

| Member | State | Commits |
| --- | --- | --- |
| CHA.6c One slot map and one chunk budget for the Helmholtz M2L buffers | code done (031e2ead); the M6's A/B 15/15 lines the same as `main`'s (e6ab258e); `/verify` and Kathleen's A/B next | 031e2ead |
| CHA.6d B42's anchor | the records search done (below); the scripts; runs pending on locust and Kathleen | d84c805c, f09228d0 |

### The records search (CHA.6d; a subagent, 2026-12-18; verified where marked)
- CUDA f64 p = 8 at N = 10⁶: 25.72 ms median at Phase 4S T9 (#72), 23.21 ms at T11 (#74, `phase4s-t11-download-path.md`);
  no CUDA row at N = 10⁶ from #74 to Phase 5S T1s (#99, 2026-10-11: f64 p = 6 45.75 ms, `phase5s-t1s.md` §2.2); Phase 6
  T5 (#113, `phase6-rhs.md` §3.5) f64 p = 8 63.5 ms with the forward 14.0 and backward 28.6 ms; Phase 6 T7 (#115,
  `phase6-device.md` §4.2) "other" 30.8–34.2 ms f64, "there in the Phase 4S build of this binary too ... reported for T11"
  (T11 ran no CUDA).
- The suspect: Phase 5 T6 (#83, 8a225ef0) made `evaluate` forward the charges and move the output back through
  `Redistribution` (no one-rank shortcut then: `to_vec`, pack, `all_to_all_v`, unpack), which the bench counts in
  "other" (verified in the code at 8a225ef0 and f4a2c71; that it accounts for the time inferred from T5's split).
- The bench's settings did not change in the window (leaf size 64 on CUDA, the problem, gradients, one vector, the kind
  timing, the output pass; the near rule and leaf defaults came after f4a2c71).
- So the bisect is two points (decision 6): CUDA f64 p = 8 Dense at 04850724 (#83's parent) and 8a225ef0 (`PARTS=point`),
  widened to #86–#88 only if the two do not show the step.

## Goal
CHA.6c: the three chunked Helmholtz M2L buffers on one `SlotMap` and one `ChunkBudget`, every output bit for bit.
CHA.6d: one fixed anchor for Laplace's benchmarks (D9 against CHR.2's baseline `f4a2c71` on locust, host and CUDA, and
Kathleen) and the cause of CUDA f64 p = 8's "other" in `device-path.md` §18.

## Acceptance (the roadmap's *Done when*, verbatim)
- **CHA.6c:** `PlaneBuffer`, `RcrBuffer` and `DiagonalBuffer` on one `SlotMap` (a level's distinct sources to slots) and
  one `ChunkBudget` (bound, peak); every output bit for bit at every bound; Helmholtz only. Also (the H4 gate's triage,
  review 2026-11-24, L2).
- **CHA.6d:** one D9 set on locust (host and CUDA) and Kathleen against CHR.2's baseline commit, and one line in
  `device-path.md` §18 giving today's numbers and the cause of "other" (CUDA f64 p = 8 at N = 10⁶ 25.79 ms in §18,
  54.6–58 ms in every Helmholtz-era D9), bisected between Phase 4S's commit and CHR.2's baseline where no record
  explains it. Also (review 2026-12-14, B33; review 2026-12-16, B42). Also (CHA.6a §4): D9's quiet gate on locust by the
  load average and a check at each run's end. Also (CHA.6b §4): CUDA f64 p = 8 at N = 10⁶ read 44.5–48.8 ms on locust
  on 2026-12-17.

## Read first
- `docs/reviews/2026-11-24-H4.md` L2 (checked against the tree on 2026-12-18: the "distinct sources → slot" step is in
  `operator_diagonal.rs`'s level call (`slot_of`, `slot_source`) and `operator_plane_wave.rs`'s `PlaneBuffer::chunk`
  (`position`, `sources`); Laplace's `operator_plane_wave.rs` and `device.rs` slot steps are Laplace's, and the
  per-parent slot table is `driver::plane`'s `Slots` since CHA.6a).
- `tetraleaf-exec/src/helmholtz/operator_plane_wave.rs` (`PlaneBuffer`), `operator_rcr.rs` (`RcrBuffer`),
  `operator_diagonal.rs` (`DiagonalBuffer`, the level call), `operator.rs` (their setters and reports).
- `docs/reviews/2026-12-16-H7.md` B42, `docs/reviews/2026-12-14-H8.md` B33; `docs/design/device-path.md` §18 (Phase 4S
  T9's table: CUDA f64 p = 8 at N = 10⁶ 25.79 ms, Dense, the cube with gradients, means of 10); CHR.2's report
  `tetraleaf-validate/results/helmholtz-chr-2.md` §6 (A = `f4a2c71`, `tools/bench/run.sh --backend host,cuda --precision
  f32,f64 --degree 3,6,8`, CUDA f64 p = 8 Dense 54.63–58.06 ms on `main`).

## Changes
**CHA.6c** (tetraleaf-exec, Helmholtz only; no public API, no table, no convention):
- A private module `helmholtz/operator_buffers.rs` (`buffers`):
  - `SlotMap`: per box of a level its slot or none, per slot its box; `insert` (first-reading order, refusing past a
    capacity), `truncate`/`clear` (forget the listed sources only), `sort` (slots in ascending box order), `slot`,
    `sources`, `slots` (the per-box slice the waves' pass reads), sized from the plan or grown once where nothing
    sized it; `bytes`.
  - `ChunkBudget { bound: Option<usize>, peak: usize }`: `capacity(items, item_bytes, floor)` = every item without a
    bound, else `bound / item_bytes` at least `floor`, at most `items` (the formula both `PlaneBuffer::capacity` and
    `RcrBuffer::capacity` have); `record(bytes)` for the peak.
- `PlaneBuffer`: `position` + `sources` → `SlotMap`; `bound` + `peak` → `ChunkBudget` (floor `MIN_BUFFER_BOXES`).
- `RcrBuffer`: `bound` + `peak` → `ChunkBudget` (floor the threads). Its `order`/`slot_of` are a chunk's pairs ordered
  by class, not distinct sources: they stay (decision 1).
- `DiagonalBuffer`: `slot_of` + `slot_source` → `SlotMap` (filled in pair order, then `sort`, giving today's ascending
  slots); `peak` → `ChunkBudget` with no bound (decision 2).
- Every report keeps its value: `plane_wave_buffer`, `plane_wave_buffer_bytes`, `…_peak_bytes`, `rcr_buffer`,
  `rcr_buffer_bytes`, `…_peak_bytes`, `diagonal_buffer_peak_bytes`, the operators' `*_bytes` (the byte counts as today:
  lengths for the waves' map, capacities for the diagonal's).
- Data movement (the H7 gate's rule): none changes; the buffers are host scratch, no transfer.

**CHA.6d** (no library code):
- `tools/helmholtz/group-a-anchor.sh`: D9 between two checkouts in the order A B B A A B B A A B (A the anchor `f4a2c71`,
  B this branch), parts `chr2` (CHR.2's command as it was, the defaults of each side) and on CUDA `dense` (`--strategy
  dense`, the one strategy both sides share on CUDA: today's CUDA default is PlaneWave at f64 p = 6–20 and f32 6–10,
  CH7.5e); `GATE=1` waits on the runnable threads of `/proc/loadavg` (decision 7) and on the busy cores of
  `ch2-1d3c2-runs.sh`'s measure, and records them with the load averages at each run's start and end, repeating a
  contended run once (CHA.6a §4's Also); `RUSTUP_TOOLCHAIN` the
  pin's 1.99.0 on both sides (the anchor predates the pin: CHR.2 ran 1.99.0 too). Tables by `tools/helmholtz/cha-7c-d9.py`
  where its parser reads both sides' reports, else a `group-a-tables.py` on `common.py`.
- If no record explains "other": `tools/helmholtz/group-a-bisect.sh`, `git bisect run` over the first-parent merges
  `372678ad..f4a2c71` (86) on CUDA f64 p = 8, N = 10⁶, Dense, with the timing columns of Phase 4S T9.
- `docs/design/device-path.md` §18: one line (today's numbers, the cause).

## Tests that prove it
- CHA.6c, bit for bit against `main`:
  - Unit tests of `SlotMap` (insert order, capacity refusal, forget, sort, sizes) and `ChunkBudget` (the capacity
    formula against both old ones over a grid of bounds, sizes, floors, items).
  - The existing checks at every bound and split: `tests/helmholtz/plane_wave.rs` (bounds incl. `MIN_BUFFER_BOXES`, the
    bytes asserts), `rcr_split.rs`, `diagonal.rs`; `helmholtz_m2l`'s `check_plane_wave`, `check_rcr_split`, `check_diagonal`
    (the diagonal peak unchanged across chunk widths), `helmholtz_yukawa`'s buffer report; 1 and 2 threads, 1, 2, 4 ranks
    (one-rank FMM bit for bit).
  - An A/B of `main`'s and the branch's harness: `tools/helmholtz/cha-5d-ab.py` on `cha-6a-lines.txt` (the waves,
    diagonal, RCR by pairs at small and large bounds; checksums and byte reports equal), on the M6 (untimed) and, for
    x86's classes, in the Kathleen job.
  - The device's waves (it reads `plane_wave_buffer()`): `helmholtz_device` on the CPU runtime.
- CHA.6d: none (a measurement); the scripts' `--dry-run`/selftest.

## Checks
`/verify` on the M6 (fmt, Clippy default/workspace/`cpu,metal`/`rustfft`, the CUDA check, docs, the tests at opt-level 1,
the MPI list at 2 and 4 ranks, `helmholtz_m2l` with `rustfft`, `helmholtz_device` on the CPU runtime). Laplace untouched
by CHA.6c (constraint 1: no Laplace path), so its D9 is CHA.6d's anchor, not a D9 against `main`.

## Machine runs
- locust (slot ledger; queued behind the holds and queue there): the anchor, parts `chr2` (host and CUDA) and `dense`,
  five runs a side, `GATE=1`; then, if needed, the bisect (CUDA f64 p = 8 only).
- Kathleen (one `singlenode` job, c11b-004 and c11b-013 excluded): the anchor's `chr2` part with `--backend host`, normal
  builds, then both sides aligned (`-C llvm-args=-align-loops=64`, B33); the CHA.6c harness A/B in the same job (bits
  on AVX-512).
- Decision rule, before the runs (the H5 gate's rule on reading): the anchor is a record, not a pass/fail on two months of
  change; each row states both sides' five medians, the spread of A's, the move, and whether the ranges overlap (B31).
  A row of B slower than A beyond A's spread is named with its cause from the records (a default or strategy change
  between the two, by commit), or listed as unexplained with a roadmap line. "Other" is explained when a run with the
  cause undone (a setting named, or the bisect's first bad commit and its parent) reproduces §18's 25.79 ms within 15 %.

## Constraints and risks
- Constraint 1: CHA.6c touches no Laplace path (`helmholtz/` only; `driver::plane` untouched). CHA.6d changes no code.
- Constraint 2: slot order changes no bit (each source's waves or signatures are computed alone), and the orders are
  kept anyway: the waves' first-reading order, the diagonal's ascending order.
- Risk: the anchor's build on locust today (CubeCL `=0.11.0-pre.4` era lock, rlst 0.12) with rustc 1.99.0; if it fails,
  the anchor moves to the first commit after `f4a2c71` that builds, named.
- Risk: locust's queue (other lanes' NEON runs) delays the anchor; CHA.6c needs no machine and goes first.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. RcrBuffer's slots: its `order`/`slot_of` map a chunk's pairs to slots by angle class, not distinct sources, so it takes
   `ChunkBudget` alone and keeps its permutation (recommended; standing rule, 2026-12-17). Alternative: a generic slot
   type over pairs and sources (no shared semantics, more code).
2. DiagonalBuffer's budget: no byte bound (a level's signatures at once, sized from the build's source counts; its
   scratch budget is the build's `choose`), so its `ChunkBudget` has `bound: None` and records the peak (recommended;
   standing rule, 2026-12-17). Alternative: bound the signatures (a behaviour change outside CHA.6c).
3. Laplace's slot steps (`operator_plane_wave.rs`, `device.rs`) stay out: CHA.6c is "Helmholtz only" (recommended;
   standing rule, 2026-12-17).
4. The anchor's parts: CHR.2's command on both sides plus CUDA `--strategy dense` (recommended; standing rule, 2026-12-17).
   Alternative: CHR.2's command alone (its CUDA rows then compare Dense against today's PlaneWave at p = 6, 8).
5. The anchor's Kathleen set in normal and aligned builds (B33's "or read on aligned builds") (recommended; standing rule,
   2026-12-17).
6. The bisect only where the records search finds no cause, at most ~8 steps on CUDA f64 p = 8 (recommended; standing
   rule, 2026-12-17). The search names a suspect but no run proves it: the bisect becomes the two-point check of #83
   against its parent, five launches a side (recommended; standing rule, 2026-12-17).

7. The quiet gate on locust (CHA.6a §4's Also: "by the load average"): the instantaneous runnable threads of
   `/proc/loadavg` (≤ 4 on three samples) with the others' CPU, the load averages recorded at each run's start and end,
   since the averages decay over minutes and this script's own runs raise them (recommended; standing rule, 2026-12-17).
8. The self-review's finding on the anchor script's environment guard (it tested the pre-rename `FMM_GH200_ENV`, so the
   first locust chain ran side A's `run.sh` under its own `env.sh`: the same toolchain 1.99.0 and spack environment, the
   osc directory apart, which a one-rank bench never opens): the chain's numbers kept, the guard fixed for later runs
   (recommended; standing rule, 2026-12-17).
9. CHA.6c's byte reports: equal by the code (the same vectors grown by the same calls) and by the tests' own relations
   (`plane_wave.rs`' exact whole-level bytes, the diagonal peak across chunk widths), not by a harness column (the
   harness prints the waves' buffer only, to the MB); no new test (recommended; standing rule, 2026-12-17).
10. The Helmholtz device's own slot step (`helmholtz/device.rs`' diagonal call, ascending slots allocated per call) is
    outside CHA.6c's three buffers: a roadmap line, CHA.6e (recommended; standing rule, 2026-12-17).

## Pending runs
- Kathleen job 693610 (`singlenode`, node-c11a-037, from 2026-12-18 00:40): `tools/helmholtz/group-a-kathleen.sh` (stages ab,
  anchor, aligned), outputs `/scratch/scratch/ucahtbe/fmm/runs/group-a/{ab,anchor,anchor-aligned}`, the log
  `logs/tetraleaf-run-693610.out`. Decides: CHA.6c's bits on AVX-512; CHA.6d's Kathleen anchor.
- locust (held in the slot ledger from 00:42): one detached chain from the branch's tree, `GATE=1 group-a-anchor.sh
  detached-f4a2c71b tbetcke/h-group-a` into `/data/ucahtbe/runs/group-a/anchor` (log `anchor.out`), then `GATE=1
  BACKENDS=cuda PARTS=point group-a-anchor.sh detached-04850724 detached-8a225ef0` into `…/point` (log `point.out`);
  each `runs.log` holds the gate's lines. Decides: CHA.6d's locust anchor (host, CUDA) and the #83 check.
- The M6: `/verify` (scratchpad script; fmt, Clippy, docs, tests at opt-level 1, the MPI list at 2 and 4, `rustfft`'s
  `helmholtz_m2l` at 1 and 2, `helmholtz_device` on the CPU runtime).

## Open questions
None (the lanes take the recommended option).
