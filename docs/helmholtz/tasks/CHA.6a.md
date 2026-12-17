# CHA.6a One host plane-wave traversal

Started 2026-12-17 on `tbetcke/h-cha-6a`. Roadmap: "CHA.6 One plane-wave M2L traversal. Review L2. The slot table, the
parent runs and the split by child of `operator_plane_wave.rs` and `helmholtz/operator_plane_wave.rs` in `driver.rs`,
generic over a small kernel trait (outgoing, merge for the parent, convert for the child), as `HostKernel` is. *Done
when:* both operators bit for bit; Laplace within D9 on the three machines; the two split thresholds (a quarter, a half)
kept as each operator's own constant, or unified by a measurement." Its Alsos (the slot map and chunk budget of the three
Helmholtz buffers; the device's traversals; B31, B33, B42's D9 anchor) go to CHA.6b–d (the split below). Proposal: none
(HA); §2 constraint 1.

## The split (signed off 2026-12-17: "a–d, all on (Recommended)")
CHA.6 holds four traversals (not three: CH7.5d2 added the Helmholtz device's `helmholtz/device/plane_wave.rs`
`chunk_lists` after the H5 review counted), three buffers and a measurement campaign on two machines, more than one
reviewable PR. Proposed:
- **CHA.6a One host plane-wave traversal** (this plan): the host level calls of both operators on one `driver::plane`.
- **CHA.6b The device lists on the same traversal**: Laplace's `device.rs` `plane_wave_parents` and the Helmholtz
  device's `chunk_lists` built from `driver::plane`'s parent runs and slot table; both lists the same as `main`'s
  (a test over the levels of the device tests), the device outputs bit for bit; CUDA D9 on locust for Laplace's device
  path (the lists are built at attach). *Needs:* CHA.6a. *Machines:* locust (dps31 for the x86 CUDA correctness run).
- **CHA.6c One slot map and one chunk budget for the Helmholtz M2L buffers** (the H4 gate's Also, L2): `PlaneBuffer`,
  `RcrBuffer`, `DiagonalBuffer` on one `SlotMap` (a level's distinct sources to slots) and one `ChunkBudget` (bound,
  peak); every output bit for bit at every bound; Helmholtz only. *Needs:* CHA.6a.
- **CHA.6d B42's anchor**: one D9 set on locust (host and CUDA) and Kathleen against CHR.2's baseline commit, and one line
  in `device-path.md` §18 with today's numbers and the cause of "other" (CUDA f64 p = 8 at N = 10⁶: 25.79 ms in §18,
  54.6–58 ms in every Helmholtz-era D9; bisected between Phase 4S's commit and CHR.2's baseline if no record explains it).
  *Needs:* none (measurement; after CHA.6a so its D9 does not share locust with this one's). *Machines:* locust, Kathleen.

## Goal
One host traversal of the plane-wave M2L (the slot table, the parent runs, the sources by slot, the parent's merge,
gather and conversion order, the split by parents or by child) in `driver::plane`, generic over a small kernel trait,
with Laplace's and the Helmholtz exponential M2L's level calls on it, both bit for bit.

## Acceptance (the roadmap's *Done when*, with constraint 1)
1. Both operators' plane-wave level calls run on one traversal in `driver.rs` (its module `driver::plane`): `SLOT_OF`,
   `NO_SLOT`, `NO_BOX`, the parent runs, `sources_by_slot`, the child's siblings and the parent call's order exist once.
2. Laplace's outputs bit for bit `main`'s (every split; f32 and f64).
3. The Helmholtz outputs bit for bit `main`'s (every split, buffer bound, thread count).
4. Laplace within D9 on locust and Kathleen (D9 as amended 2026-12-12: no timed run on the M6), with B31's statement
   where the two sides' ranges do not overlap.
5. The split thresholds kept as each operator's own constant (Laplace's `PLANE_CHILD_SHARE` 4, Helmholtz's 2, now
   named), not unified (no measurement here; question 3).

## Read first
- Review 2026-11-12 L2 (`docs/reviews/2026-11-12-H6.md`), 2026-11-24 L2, 2026-12-06 L2: checked against the tree on
  2026-12-17. Still true: `operator_plane_wave.rs` (361 lines) and `helmholtz/operator_plane_wave.rs` (771) each define
  `SLOT_OF`, `NO_SLOT`, `NO_BOX`, a `sources_by_slot`, the parent-run loop (`plane_parents` / `parents`), the child's
  sibling search (`plane_child` / `child`) and the parent call (`plane_parent` / `parent_call`) with the same order; the
  split by child is decided in `operator.rs`'s `m2l` (`PLANE_CHILD_SHARE * pieces <= threads`) and in
  `plane_wave_m2l` (`2 * pieces <= threads`, inline).
- `driver.rs`: `HostKernel`, `Execution::{chunks, parents}`, `parent_pieces`, `BoxCall`.
- `tetraleaf-exec/CLAUDE.md`, "Laplace's paths (constraint 1)": no runtime dispatch below the level call, Laplace's
  strides and sizes unchanged, the split by child the same bits as by parents.

## Changes
`tetraleaf-exec` only:
- `src/driver/plane.rs` (new, private to the crate, `mod plane` in `driver.rs`): `SLOT_OF`, `NO_SLOT`, `NO_BOX`; `Slots`
  (a thread's slot table and the accumulators' presence); the trait `PlaneKernel` (its scratch from the
  thread's scratch; `merge` of accumulator a from its present (slot, source) entries in ascending slot order, from zero;
  `gather` of child o's present accumulators in ascending order with its child shift; `convert` of child o's up and
  down waves into its local, rotated back); the generic `parent_end`, `sources_by_slot`, `parent_call` (the order of
  both operators' `parent_call` today, the `present` and `has` bookkeeping), `parents` (the runs) and `child` (the
  siblings); `merge_and_shift` (by parents through `Execution::parents`, or by child through `Execution::chunks`);
  `by_child(split, threads, share, pieces)`. Monomorphised per kernel: no runtime dispatch below the level call.
- `src/operator_plane_wave.rs`: Laplace's `PlaneWaveKernel` implements the trait (`WaveKernel::merge`, `gather`, `sums`,
  `local_from_sums`, `add_local_from_frame` as today); its copies of the slot table and traversal removed.
- `src/operator.rs`: `m2l`'s plane-wave branch calls `driver::plane::by_child` and `merge_and_shift`;
  `PLANE_CHILD_SHARE` stays (4).
- `src/helmholtz/operator_plane_wave.rs`: the exponential M2L's kernel implements the trait (`shift_add`, `add`, `shift`,
  `sums_from_waves`, `add_local_from_sums`, `add_local_from_frame`, its parts' clocks as today); its copies removed;
  its threshold named (`PLANE_CHILD_SHARE`, 2, with CH6.2f's reason). `PlaneBuffer` and its chunking untouched (CHA.6c).
- `tetraleaf-exec/CLAUDE.md`: the map's `driver.rs` line names `driver::plane`; "Laplace's paths" names `driver/plane.rs`.
- No public item, convention, dependency, table or layout changes. No data moves differently (no transfer to state).

## Tests that prove it
- New unit tests in `driver/plane.rs` (no MPI): `sources_by_slot` against a brute force over every (child, offset) of
  `m2l_offsets` (each slot named once, the computed mask); `parents` and `child` on a level with partial parents and a
  window that starts mid-parent: every computed child served once, by `child` with its parent's slots; `by_child`'s rule
  at the two shares.
- Laplace, bit for bit within the branch: `tests/mpi_exec.rs`' `check_plane_wave` (2, 4, 8 threads, the split by child
  against by parents, every ISA against `Reference`) at 1, 2 and 4 ranks; `tests/operator`'s plane-wave tests (against
  `tetraleaf-ref` within their bounds); `invariance`.
- Laplace, bit for bit against `main` (acceptance 2): `tools/helmholtz/cha-6a-bits.rs`, an example copied into
  `tetraleaf-validate/examples/` of both checkouts (uncommitted there), writes `Fmm::evaluate`'s output bytes for
  PlaneWave at f32 and f64, p = 6 and 8, every split, 1 and 4 threads, on 2·10⁴ points (cube and sphere); `cmp` per
  pair, on the M6 and on locust (NEON, both) and Kathleen (AVX-512, in the D9 job). Plus D9's "errors equal" on every row.
- Helmholtz, bit for bit within the branch: `helmholtz_m2l`'s `check_plane_wave` and `check_auto_plane_wave` (every
  split, buffer bound and thread count; the pair bodies), `tests/helmholtz/plane_wave.rs`, `helmholtz_device`'s
  `check_plane_wave_locals` (the host's lists' order is the device's oracle).
- Helmholtz, bit for bit against `main` (acceptance 3): `tools/helmholtz/cha-5d-ab.py` on the lines of
  `cha-5d-lines.txt` with waves (`--m2l planewave…`, `auto-pw`, `--split auto,parents,children`, `--plane-wave-budget`)
  plus `helmholtz_fmm3d --settings defaults` on W3 at kD = 100 (waves by default): every checksum the same.

## Checks
`/verify` on the M6: fmt; Clippy (default, `--workspace --all-targets`, `-p tetraleaf-exec --features cpu,metal`,
`--features rustfft`); `cargo check -p tetraleaf-exec --features cuda`; docs with `-D warnings`; `cargo test` and
`cargo test --workspace` at opt-level 1; doc tests; the MPI list at 2 and 4 ranks (`run-mpi-tests.sh`: `mpi_exec`,
`mpi_threading`, `invariance`, the Helmholtz five, `helmholtz_device`); `cargo test -p tetraleaf-exec --features cpu
--release --test helmholtz_device` (the device's waves read the host's order). x86: the bits A/B and the default checks
in Kathleen's D9 job.

## Machine runs
D9 (acceptance 4), as at CHA.5f: `tools/helmholtz/cha-7c-d9.sh` unchanged, A `main` at the branch's base (a detached
checkout, its own target directory), B the branch, A B B A A B B A A B, tetraleaf-bench at N = 10⁶ on the cube, host
only, every core, its 13 rows (the auto rows at p = 8 run PlaneWave on both machines; the others are the control).
- locust: `tools/gh200/remote.sh`, `GATE=1`, after the CH4.7b1 session's locust timings (one timing campaign at a time).
- Kathleen: one `singlenode` job, with the bits A/B.
The D9 report (`tetraleaf-validate/results/helmholtz-cha-6a.md`) states per row whether the two sides' ranges overlap
(B31). Decision rule, fixed before the runs: D9 as signed off (one-sided, `main`'s five-run spread, one repeat of a
failing row counting); a PlaneWave row beyond it after the repeat goes to the PR as a question, with the per-kind M2L
times of both sides.

## Constraints and risks
- Constraint 1 binds: `driver.rs`, `operator.rs` and `operator_plane_wave.rs` are Laplace's paths. Risks: an extra pass
  over a parent's slots in the generic merge (none: the traversal hands the kernel each present (slot, source) in
  turn, and Laplace builds the same offset lists from them as before, with its tables resolved once per pass), and code
  placement (CHA.7c, CH8.1d,
  CH8.6a: ±5–13 % host moves from placement alone; memory "Code placement in timings").
- Constraint 2 (determinism): the order of every sum is unchanged; the split by child keeps its parent's arithmetic.
- The device path is not touched (CHA.6b), nor `PlaneBuffer`'s chunking (CHA.6c).

## Pending runs
None. Kathleen jobs 693423 (the bits A/B, D9) and 693444 (D9's repeat, the aligned set), node-c11a-122; locust's two D9
launches (12:53–13:20, 13:33–14:09 GMT) and its bits A/B; job 693402 (before the self-review's fixes) cancelled. Results:
the report, §2 and §4.

## Decisions (the user, 2026-12-17, at this plan)
1. The split into CHA.6a–d, all four on the priority list (item 3): "a–d, all on (Recommended)".
2. CHA.6a changes Laplace's paths (constraint 1) as planned: "Go (Recommended)".
3. The thresholds kept as each operator's own constant: "Keep both (Recommended)".

## Open questions
1. D9 on Kathleen: accept the four control rows beyond the spread in normal builds (f32 Classes +6.3 % and +6.2 %
   repeated, f64 Rotation +5.2 % and +4.5 %; f32 Rotation and f64 Classes faster beyond) as code placement, since
   Classes and Rotation never run the changed code and with both sides' loops aligned all 25 rows are within noise
   (recommended); or investigate them before merging.
2. D9 on locust: accept the reading on the first launch's clean runs 1–8, four a side (every row within noise, never
   slower beyond), both five-run launches being disturbed by another project's tests (recommended); or a third locust
   launch of five a side in a quiet window, after CHA.6d's load-average gate.
