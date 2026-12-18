# Group B: the Helmholtz device's structure, residency and constants

Started 2026-12-18 on `tbetcke/h-group-b` (`/next-task group-b`, the locust lane; the roadmap's "The merged groups",
row B). Members, in order: CHA.8's device part (review 2026-12-16, C19), CH7.8, CH7.9, CH7.5g. Proposal: §10 CH7 (the
device path; CH7.2's row "cost per pair against the host and Laplace's device P2P"); §2 constraints 1, 2, 9; §6.5.
Machines: locust (the campaign), dps31 (x86 correctness), the M6 (correctness only; no timed run).

This file is the group's checkpoint (`.claude/skills/next-task/SKILL.md`, "Lanes"): a session after a summary or a
restart resumes from it and the branch alone.

## Members

| Member | State | Commits |
| --- | --- | --- |
| B1 CHA.8's device part: `device_shared.rs`, `helmholtz/device/{leaf,rcr,diagonal,views}.rs` | done (code); bits and D9 with B4 | 76d38344, 99199571, 949b5206 |
| B2 CH7.8 the expansions resident on the device, with its Alsos | code done: residency (5045f74e, 2f494cf9), the signature store's Also, docs, the harness's `--device-kind-sync` and host calls (2980aff8), S → F time and the campaign's tooling (c32ffef1); B39 (the one-rank build) from CH7.6's build table: routes 2.0 s, plan 1.5 s, octree 0.4 s of 5.5 s, the tables 0.03 s, to confirm in the campaign | see `git log` |
| B3 CH7.9 `MachineClass::of(isa, backend)`, a CUDA table equal to NEON's | done (474dc9a8); `the_device_class` pins it | 474dc9a8 |
| B4 the locust campaign | done (03:41–05:20; D9 last) | report `tetraleaf-validate/results/helmholtz-group-b.md` |
| B5 the measured device constants | done: three candidates measured, none adopted (the rule below) | see "Outcome" |

## Goal

The Helmholtz device operator split into modules that share Laplace's device plumbing (B1); its multipoles and locals
resident on the device, every exchange mirrored as Laplace's device mirrors it (B2); every choice the device path makes
read from a device machine class, first equal to the host's, then with the constants measured on the H100 (B3–B5);
Laplace's device near rule priced by device constants (CH7.5g).

## Acceptance (the roadmap's *Done when*, verbatim)

- **CHA.8 (its device part; review 2026-12-16, C19):** "`point_offsets`, `source_kind`, `same_type` and `Link` in a private
  `device_shared.rs` for both device operators, `helmholtz/device.rs` (2,644 lines) split into
  `helmholtz/device/{leaf,rcr,diagonal,views}.rs`, before CH7.8"; the line's *Done when*: "bit for bit; within D9 with the
  placement checked (`-align-loops=64` where a time moves)"; C18: "Laplace's device outputs bit for bit and D9 on locust".
- **CH7.8:** "the multipoles and locals resident on the device, every `HostData` event moving exactly what its exchange
  sends and receives (Laplace's Phase 5 T8; the assigned `Global` locals of CH8.6b), the host-fallback kinds through a
  mirror, P ranks bit for bit; the transfers per evaluation against CH7.6's." Alsos: (CH7.4b) the per-rank signature store
  not sized where the device takes the level; (A33) the φ GEMM's share of a diagonal level call on the device; (B39) the
  one-rank device build, the tables' build threaded or filled by the node's ranks; (G7) the device's peak memory per case,
  before and after residency; (B44) host-fallback level calls per kind in the device summary.
- **CH7.9:** "`MachineClass::of(isa, backend)` with a device table first equal to the host's (bit for bit); then the
  device's constants measured on locust (P2P's cost per pair against the host and Laplace's device P2P, as proposal §10's
  CH7.2 row asked; the near-pair crossovers with CH7.5g; the leaf size), a change of default on sign-off; D9."
- **CH7.5g:** "the report gives the device crossovers on CUDA and whether they move `Auto`'s near pairs by more than the
  noise of the evaluation; a change of default on sign-off; D9."

## Read first

- `tetraleaf-exec/src/helmholtz/device.rs` (module docs "Residency", "Per evaluation"), `device/{matrix,plane_wave}.rs`.
- `tetraleaf-exec/src/device.rs`: "Residency", "Host fallback", "Several ranks" (the exchanges' table), `ExchangeLists`,
  `Link`, `send_multipoles`, `receive_*`, `send_reduction`.
- `tetraleaf-plan/src/operator.rs` `HostData`; `exchange.rs` (`LocalExchange`'s receive: assign or add).
- `docs/reviews/2026-12-16-H7.md` A30, A33, B39, B44, C19, C20, G6, G7, L18; `tetraleaf-validate/results/helmholtz-ch7-6.md`.
- `tetraleaf-exec/src/helmholtz/machine.rs` and its 18 `MachineClass::of` sites; `tests/helmholtz/machine.rs`.
- Laplace's near rule: `fmm.rs` "The near rule", `cost.rs` `CostModel::calibrated`, `CALIBRATIONS`; Phase 6 T12's report
  `tetraleaf-validate/results/phase6-near.md`.

## Changes

### B1 CHA.8's device part (moves)

- `tetraleaf-exec/src/device_shared.rs` (private, feature `gpu`): `Link` (Laplace's, with its traffic by `DataKind`),
  `point_offsets`, `source_kind`, `same_type`, moved from `device.rs`; Laplace's `device.rs` imports them. Moves only on
  Laplace's side.
- `helmholtz/device.rs` → `helmholtz/device/mod.rs` (the operator, the `FmmOperator` impl, attach, the driver) with
  `leaf.rs` (P2P and the leaf calls), `rcr.rs` (`RcrHostArrays`, `RcrCall`, the translations), `diagonal.rs` (the
  diagonal form's call), `views.rs` (`PlanArrays`, `Views`, `GroupedHost`, `csr_arrays`, `window_rows`, `upload_views`),
  beside `matrix.rs` and `plane_wave.rs`. The Helmholtz copies of `point_offsets`, `source_kind`, `same_type` removed for
  the shared ones; its `Link` becomes the shared one (a second commit, not a move: each Helmholtz transfer names a
  `DataKind`, which B2's accounting reads).
- Each move its own commit; `git diff -M` shows the moves.

### B2 CH7.8 the expansions resident on the device

- Two device stores in the evaluator's `LevelBuffers` layout (the multipoles of every held box of every level; the locals
  of every level's local window, CH8.1d), allocated at attach from the evaluator's stores' level offsets, zeroed at
  `HostData::Reset`. The two region buffers (`expansions`, `inputs`) removed.
- Every device level call reads and adds into the device stores: no transfer in a level call on the device (P2M, P2L,
  L2P, M2P, M2M, L2L, every M2L family on the device).
- A level call on the host (a kind under `host_fallback`; a level above the kernels' degree; an M2L family the device does
  not take, Classes; a diagonal level's host pairs) runs through the mirror, which is the evaluator's host store the batch
  hands in: its input regions downloaded into the batch's slices (one sync), the host operator on the batch, its output
  region uploaded; Laplace's "Host fallback" table, per kind.
- The exchanges at each `HostData` event, as Laplace's table: `SendReduction(l)`, `SendMultipoles` a `gather_columns` of
  the sent boxes into a packed device buffer, one download, the host writing each column into its slot of the host store;
  `ReceivedReduction(l)`, `ReceivedTop`, `ReceivedMultipoles(l)` one upload of the packed receive buffer and one
  `scatter_columns`; `SendGlobalLocals(l)` and `ReceivedGlobalLocals(l)` the same on the locals (CH8.6b's default). The
  column size is the level's per-box size (multipoles q, locals q, times planes and vectors): a comptime `n`, one compile
  per distinct size. Packed buffers sized at attach from the exchanges' lists (an `ExchangeLists` of the Helmholtz FMM's,
  with the local exchange's).
- Accounting: `HelmholtzDeviceCounters` gains the traffic by `DataKind` (the shared `Link`) and the host-fallback level
  calls per kind (`host_calls`, B44); the harness's "Device" table prints both.
- Also (CH7.4b): the host operator's per-rank signature store not sized for a level the device takes.
- Also: a measurement setting `HelmholtzTuning::device_kind_sync` (off; a sync after each device level call, so the kind
  timings are a breakdown on CUDA), for B4. Changes no bit.
- **Modelled transfer per evaluation** (the H7 gate's rule): before, per level with work, up the level's multipoles or
  window's locals per leaf call and two regions per translation, down one region per P2M, P2L and translation (CH7.6: up
  to 14.5 GB up and 7.7 GB down per evaluation, 7–56 ms per level call); after, on one rank: up the source store's local
  values, down the target output, nothing per level call (Laplace's minimum); on P ranks plus the exchanges' packed values
  (Laplace's formula with the per-level column sizes and the global locals' S^loc_l, R^loc_l). The kernels' work is
  unchanged.
- The trusted path: the per-call regions are removed, not kept (the module docs call them the transitional path); the
  oracles are the host-fallback run (every kind on the host, bit for bit the host FMM), the device output of `main`
  (bit for bit, by the A/B script on the CPU runtime, dps31 and locust), and the one-rank device FMM on P ranks.

### B3 CH7.9 the device's machine class

- `MachineClass::of(isa, backend)` (`Backend`, the FMM's); `MachineClass::Cuda` whose table is NEON's (locust's host, the
  class of record of the H100), so every choice on locust is today's bit for bit; the CPU runtime keeps the host's class
  (correctness only); Metal is refused before (f64). The 18 sites take the backend through the builder's agreed settings;
  `tests/helmholtz/machine.rs` pins the device's partition.

### B5 the measured constants

- `CUDA`'s table gets the fields B4 measures (W/X and V crossovers as per-pair costs, points per leaf); the rest stay
  NEON's, named in `machine.rs`. Laplace's device near rule (CH7.5g): `CostModel::calibrated` keeps Kathleen's constants
  on the host; a device build's crossovers from device constants measured per backend, precision and p (a `CALIBRATIONS`
  table of the device, or the crossovers directly), if B4 shows they move `Auto`'s near pairs by more than the noise.

## Tests that prove it

- B1: `cargo test -p tetraleaf-exec` (all features the M6 has: default, `cpu`), `helmholtz_device` at 1, 2, 4 ranks on the
  CPU runtime; Laplace's device tests on the CPU runtime (`--features cpu --release`, ignored too); A/B bits against `main`'s
  binary: Laplace device (`tools/helmholtz/cha-6a-bits.sh` style, CPU runtime, dps31, locust), Helmholtz device
  (`cha-6b-lines.txt`). Bit for bit.
- B2: `tests/helmholtz_device.rs` unchanged and passing (host-fallback bit for bit the host FMM; each kind alone on the
  host within the bounds; P ranks bit for bit the one-rank device FMM at 2 and 4 ranks); new: a transfer check per
  evaluation (one rank: the local sources up, the target output down, no other transfer and one sync with every kind on the
  device; P ranks: the exchanges' packed values exactly, by data kind, against the exchanges' sizes), the global locals
  under `Assigned` and `Shared` on 2 and 4 ranks, the host-fallback per-kind counter; A/B bits against `main`'s device
  binary on the CPU runtime, dps31 and locust (every kind on the device: bit for bit, since the kernels, their inputs and
  orders are the same; transfers are copies).
- B3: `tests/helmholtz/machine.rs` (CUDA's table equal to NEON's field by field); the CUDA A/B bits on locust unchanged.
- B5: the device's errors against the direct sum on CH7.6's cases with the new constants within ε (§9.1), on CUDA.

## Checks

`/verify` (the device path: Clippy `cpu,metal`, the CUDA check, `cargo test -p tetraleaf-exec --features cpu --release`
and ignored, docs with `cpu`; the MPI list at 2 and 4 ranks); on locust Clippy `cpu,cuda`, the CUDA tests and ignored;
dps31 `helmholtz_device` and the Laplace device tests on CUDA (x86). The M6's heavy workspace checks run on locust (the
lane's machine).

## Machine runs (B4, locust; one campaign for the group)

1. A/B bits (B1, B2, B3): `main`'s binary against the branch's, Laplace device (18 files) and Helmholtz device lines.
2. CH7.8: CH7.6's device rows (1 × 72, CUDA f64) before (`main`) and after: build, evaluation, kind times (with
   `device_kind_sync` for the breakdown, without for the evaluation), the transfers by kind, the peak device memory (G7:
   `nvidia-smi --query-gpu=memory.used` sampled at 100 ms, and the device's own pool report), the host-fallback calls (B44).
   Three launches per setting (the median).
3. A33: the φ GEMM's share of a diagonal level call (S → F launches against the call, by `nsys` if present, else the kind
   sync around the S → F batch under the measurement setting).
4. B39: the one-rank device build's breakdown (`build_timings`) at 1 × 72 on CH7.6's large rows; where the tables' build
   is serial, threaded in this group (a follow-up commit) or recorded with its share.
5. CH7.9: the device's cost per pair: P2P (Helmholtz device, host 1 × 72, Laplace's device P2P), M2P, P2L per level, by
   `helmholtz_boxes`/`helmholtz_accuracy` sweeps over leaf sizes with `device_kind_sync`; the crossovers N_W, N_X (and V's)
   from them; the leaf size by a sweep of `max_points_per_leaf` on W1–W4 at 10⁶–10⁷.
6. CH7.5g: Laplace's device near crossovers on CUDA f64 and f32, p = 3–12 (Phase 6 T12's method), `Auto`'s near pairs
   with the device constants against Kathleen's, the evaluation's noise from three launches.
7. D9: Laplace's host and CUDA rows (`tools/bench/run.sh`, the D9 set) on the branch against `main`, after B1 and B5.

## Decision rules, stated before the runs

- B2's adoption: no question (CH7.8's *Done when* is residency); the transfers must match the model exactly; the
  evaluation time is reported, not gated.
- B5 (CH7.9, CH7.5g): a device constant replaces the host class's where the measured crossover differs by more than 1.5×
  and the evaluation with it is faster than with today's by more than the noise (the spread of three launches) on the
  median of the cases, with no case slower by more than 3 %; else today's stays and the report says so. The errors stay
  within ε on every case whose choice changes (§9.1; the samples and every point where N ≤ 10⁵).

## Decisions taken as recommended (standing rule, 2026-12-17)

1. The shared `Link` is Laplace's with its traffic accounting; the Helmholtz operator names a `DataKind` per transfer
   (recommended; standing rule, 2026-12-17), over a `Link` without accounting for both (loses Laplace's report) or two
   `Link`s (C19's copy stays).
2. The per-call regions removed, the trusted paths the host fallback, `main`'s device output and the one-rank device FMM
   (recommended; standing rule, 2026-12-17), over keeping them selectable (a second residency path to maintain).
3. The host fallback's mirror is the evaluator's host store the batch hands in (recommended; standing rule, 2026-12-17),
   over a separate mirror (Laplace's; doubles the host memory of the expansions). **Deviation (found in the build,
   recorded at the self-review):** the batches hand their inputs as read-only slices (`M2l::multipoles`, `L2p::locals`,
   …), so a host call cannot download its inputs into them; the code takes the separate mirror (Laplace's), allocated at
   attach only where some level call with work runs on the host (`host_level_calls`). With every level on the device
   (the CUDA defaults on CH7.6's rows), no mirror; with a Classes level or one above a kernel's degree, a second host
   copy of the expansions.
4. The exchanges' columns by `gather_columns`/`scatter_columns` with n the level's per-box size, one compile per distinct
   size (recommended; standing rule, 2026-12-17), over a unit column with per-value indices (8× the index bytes) or host
   copies per box (one sync per box).
5. `MachineClass::Cuda` a table of its own, first NEON's (recommended; standing rule, 2026-12-17), over "the host's class
   with overrides" (a device class that depends on the host CPU; dps31's AVX2 would price the H100's work). Its scope
   (the self-review): bit for bit `main`'s choices on a NEON host (locust); on dps31 (AVX2) and under
   `P2pChoice::Reference` (`Isa::Scalar`) a CUDA build now takes NEON's table instead of AVX2's or the scalar
   kernel's, so those choices may change (correctness only there; dps31's A/B lines are not bit for bit claims).
6. The campaign's decision rule above (recommended; standing rule, 2026-12-17).
7. CH7.9's W/X candidate: CUDA's W/X costs NEON's × 5 (the median of the measured crossover ratios, the V rule's P2P price
   kept) (recommended; standing rule, 2026-12-17); refused by the rule (median 0.989×, within the noise).
8. CH7.5g's candidate: the device's crossovers per precision and p (recommended; standing rule, 2026-12-17); refused by the
   rule (0.945–1.060×, within the noise, three cases 5–6 % slower).
9. CH7.9's leaf candidate: 256 points per leaf at ε ≥ 10⁻⁷ on CUDA, from the sweep (recommended; standing rule,
   2026-12-17); refused by the confirming A/B (median 1.456×: the small trees 1.4–1.8× slower), the follow-up CH7.9a.
10. B39: the one-rank build is the point pipeline, not the tables; threading it touches Laplace's `pipeline.rs`, so a
   follow-up task (CH7.10) rather than this group's change (recommended; standing rule, 2026-12-17).
11. D9 for constraint 1: Laplace's CUDA benchmark (`ch7-5f-runs.sh` `bench`) only; Laplace's host path is untouched (no
   host D9) (recommended; standing rule, 2026-12-17).

## Constraints and risks

- Constraint 1: B1 moves Laplace's `Link` and three functions (bits and D9 on locust); B5 may change Laplace's device near
  rule (a Laplace default on the device: bits change where pairs convert; errors and D9).
- Constraint 2: determinism; residency changes no order of any sum, and transfers are copies, so bits hold.
- Constraint 9: the device's constants are per backend; dps31's CUDA runs correctness only, and takes CUDA's table.
- Risk: a host-fallback level (Classes, a degree above the kernels') between device levels costs syncs; the report gives
  them (B44).

## Pending runs

- locust, correctness chain (`/data/ucahtbe/fmm/runs-group-b-locust.sh`, out `/data/ucahtbe/fmm/runs/group-b-correct/`,
  started 01:17 on the residency commit b759c120): the Laplace device A/B on CUDA 18 files bit for bit; the Helmholtz
  device A/B (8 lines, 1 and 2 ranks) the same fingerprints and errors, only the device table's transfer counts differ;
  Clippy `cpu,cuda` clean; `cargo test -p tetraleaf-exec --features cuda --release` pass; `helmholtz_device` on CUDA at
  2 and 4 ranks pass; the ignored CUDA tests pass (02:38).
- **Campaign results so far** (tables by `group-b-tables.py` from `/data/ucahtbe/runs/group-b/`):
  - residency (03:41–03:54): evaluation 0.560× main (geomean over 27 cases, 0.326–0.916), transfers from GBs to MBs (1
    upload, 1 download on most), checksums the same everywhere, GPU memory up to +2.4 GB (W2 kD = 500, 10⁻⁸); the large
    W1/W2 rows' M2M and L2L at level 2 (p 129–135 > 84) on the host (`host calls` M2M 1, L2L 1). Build: the tables
    0.03–0.28 s; routes up to 2.0 s, plan up to 1.9 s, octree up to 0.5 s (B39: the pipeline, not the tables).
  - kinds (03:54–04:07): device P2P 2.8–3.1 thread-ns per interaction (host 11–12, NEON's table 14.0); M2P and P2L per
    point about the host's; the W/X crossovers on the device 2–20× the host's (about 5× at the median); the host's own
    refit reproduces NEON's table (M2P at p = 10: 188 against 175). The diagonal levels' S → F share 0.10–0.36 (A33).
  - lalpha (04:07–04:08): Laplace's device crossovers N_W 14–85, N_X 12–31 (below the host model's: 107/35 at f64 p = 3
    Dense, 421/184 at p = 8 Rotation).
  - leaf (04:08–04:16): at 1e-6, 256 points per leaf against today's 128 (NEON's): W1 kD = 500 evaluation 0.913×, build
    0.61×; W2 kD = 500 1.020×, 0.70×; W3u kD = 200 0.893×, 0.63×; the errors fall with the leaf size, within ε.
  - wx (04:17–04:42, A B B A, CUDA's W/X costs NEON's × 5): B ÷ A median 0.989, geomean 0.983 over 27 cases, spreads
    2–10 %, one case at 1.030: **not beyond the noise; refused**, CUDA keeps NEON's W/X costs (the rule above).
  - lnear (04:42–04:59, Laplace's crossovers, 5 launches each): device ÷ host model 0.945–1.060, spreads 0.2–15 %, three
    cases 1.05–1.06: **not beyond the noise; refused**, Laplace's device keeps the host model's crossovers.
- **Running on locust (from 05:01):** the leaf candidate's A/B: `CAND=/data/ucahtbe/fmm/group-b-cand2` (CUDA's points
  per leaf [256, 256]), `AB_NAME=leaf EPS=1e-3,1e-6 group-b-runs.sh … cand-build ab` into `ab-leaf-*`; status line
  "leaf-ab done" in `/data/ucahtbe/fmm/runs/group-b-correct2/status`. Then D9.
- **Done (locust, 03:27–03:41, af5dc47b against main 3e4cce46):** Laplace's device A/B on CUDA 18 files bit for bit;
  the Helmholtz device lines (8, at 1 and 2 ranks) `main`'s fingerprints and errors (only the transfer counts differ);
  Clippy `cpu,cuda` clean; `cargo test -p tetraleaf-exec --features cuda --release` pass (25 executables);
  `helmholtz_device` on CUDA at 2 and 4 ranks pass. The M6 on af5dc47b: the MPI list at 2 and 4 ranks pass,
  `helmholtz_device` on the CPU runtime at 1 rank pass (2 and 4 on 31663a18).
- **Running (locust, from 03:27):** `/data/ucahtbe/fmm/runs-group-b-chain.sh` in the branch's tree (af5dc47b, main merged),
  base tree `/data/ucahtbe/fmm/group-b-base` now at main 3e4cce46: the CUDA correctness rerun (Laplace's device A/B,
  the Helmholtz lines, Clippy `cpu,cuda`, `cargo test --features cuda --release`, `helmholtz_device` at 2 and 4 ranks;
  status in `/data/ucahtbe/fmm/runs/group-b-correct2/status`), then `group-b-runs.sh` build, residency, kinds,
  lalpha, leaf into `/data/ucahtbe/runs/group-b/` (log `/data/ucahtbe/fmm/logs/group-b-campaign.log`). Then lnear and
  D9. locust held in the ledger to 09:30.
- The campaign's builds done on locust (02:42; out-dir `/data/ucahtbe/runs/group-b/`, base tree
  `/data/ucahtbe/fmm/group-b-base` at a9364c46). locust handed to group C at 02:43 (first in the queue); group B's
  campaign queued after it in the ledger. When it is our turn: `tools/gh200/sync.sh`, then on locust from the tree
  `nohup bash -c ". tools/gh200/env.sh && tools/helmholtz/group-b-runs.sh /data/ucahtbe/runs/group-b
  /data/ucahtbe/fmm/group-b-base residency kinds lalpha leaf"`, then `group-b-tables.py lalpha <out> <out>/lnear.txt`
  and `LNEAR=<out>/lnear.txt … lnear`, then D9.
- The M6: the MPI list at 2 and 4 ranks (opt-level 1) pass; `cargo test -p tetraleaf-exec --lib --test helmholtz --test
  operator --test geometry` (opt-level 1) pass; `cargo test -p tetraleaf-validate` and `--features cpu --test device_fmm`
  pass; `helmholtz_device` on the CPU runtime at 1, 2 and 4 ranks pass.

## Notes for a resumed session

- The residency's design as built: per-level device buffers (`Levels`), the host mirror `Mirror` only where
  `host_level_calls` finds a host level call with work, `exchange.rs`'s `Packed` per exchange and level,
  `HelmholtzReport::exchange_values` the oracle; `tests/helmholtz_device.rs`' `check_transfers` checks every data
  kind. `HelmholtzFmm::expansions` now takes `&mut self` and downloads on a device.
- Two `DataKind`s added to Laplace's enum (`SentLocals`, `ReceivedLocals`, at the end; Laplace never moves them).

## Outcome

- CHA.8b (the device part): `device_shared.rs`, `helmholtz/device/` in eight modules; Laplace's device outputs bit for bit on
  CUDA (18 files, against main a9364c46 and 3e4cce46).
- CH7.8: residency; the evaluation 0.560× `main`'s on CUDA, every output bit for bit, transfers GBs → MBs; the Alsos done
  or measured (the signature store, A33, B44, G7; B39 → CH7.10).
- CH7.9: `Machine`, CUDA's class (NEON's table); the device's costs measured; no constant adopted (decisions 7, 9).
- CH7.5g: Laplace's device crossovers measured; no change (decision 8).

## Deviations

- Decision 3 (above): a separate host mirror, the batches' inputs read-only.
- B5 adopted nothing: the plan expected device constants; the measurements refuted each candidate.
- The `--device-kind-sync` per-kind times on CUDA (not the per-call medians) were refitted with a per-call term (`kinds`'
  "Refit"); the per-call medians of small level calls carry the launch cost.

## Open questions

None (every question takes the recommended option; the lanes' rule).
