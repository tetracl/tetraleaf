# CH7.5f CubeCL 0.11.4 and cubek 0.3.1

Started 2026-12-12 on `tbetcke/h-ch7-5f`. Roadmap: "CH7.5f CubeCL 0.11.3 and cubek 0.3.1" (added
2026-11-06, the user: "Please schedule right before CH7.5e"; off the priority list; the locust lane's
first task in the plan to H9.G, item 22). Proposal: no §10 row (off the list); §2 constraint 1 (Laplace's
device path builds on the pinned CubeCL); §12 D9 (Laplace within noise), D10 (the cubecl pin's
mention). Issue #147 (H7).

## Goal
Move the workspace's exact CubeCL pins from `cubecl =0.11.0`, `cubek-matmul`/`cubek-std` `=0.3.0` to
`=0.11.4` and `=0.3.1`, with every device test, gate and bit identity checked and Laplace's device times
within noise of `main`, so that CH7.5e's baselines are taken on the new releases.

## The version (asked before the plan, 2026-12-12)
The roadmap names 0.11.3; crates.io has 0.11.4 (2026-11-09), whose one change against 0.11.3 is
tracel-ai/cubecl#2072, "Prevent write overwrites": a silent corruption of writes on the wgpu backend,
the fix (stream write synchronisation) enabled on integrated GPUs only. Metal here is wgpu-msl on the
M6, an integrated GPU, so it applies. cubek-matmul, cubek-std and cubek-tile 0.3.1 require
`cubecl ^0.11.1` and accept either. Asked: "=0.11.4 (Recommended)" or "=0.11.3 as written"; the
user, 2026-12-12: **"=0.11.4 (Recommended)"**. The roadmap line is renamed with that answer.

## Acceptance (the roadmap's *Done when*; no proposal §10 row)
The pins and `Cargo.lock` moved, with the `tetraleaf-kernels` checks of root `CLAUDE.md` passing on the
CPU runtime and Metal (the M6) and CUDA (locust); every device test and gate passing, any changed bit
identity explained; Laplace's device benchmarks and CH7.5c's merge and shift times within noise of
`main` (D9) on locust's H100 (on the M6's Metal the correctness tests only: no timed run on the M6, the
plan to H9.G, decision 3, so Laplace's Metal times under the new pin stay unmeasured); `cargo deny`
clean; `cubecl-upstream.md`'s "0.11.0: still present" entries re-checked against the new version, and
the pin's sentences in root `CLAUDE.md` updated.

## Read first
- `tetraleaf-validate/results/phase5s-t1s.md` §2 (the last pin move: lock diff, the port, the bits
  probe on the C4.8 problems, compile times, the device evaluation), `docs/design/cubecl-upstream.md`.
- The release notes: cubecl v0.11.1–v0.11.3 (GitHub releases) and the v0.11.3...v0.11.4 compare;
  cubek v0.3.1. Upstream changes that may move our bits: #1833 (LLVM for the native CPU on the CPU
  runtime; `tracel-llvm-bundler` 23.1.0-3 → 23.1.0-4), #1788 (loop conditions in their own scope),
  #1691 (CUDA PTX placeholders), #1806 (a parked idle device server), #2072 (wgpu writes on iGPUs),
  cubek #784 (planes per cube floored at one), #816 (`mma_block`).
- `tetraleaf-kernels/CLAUDE.md` ("CUDA", the guard of `registers_cmma`), `tetraleaf-exec/CLAUDE.md`
  (the device path's "Before finishing").

## Changes
- Root `Cargo.toml` (`[workspace.dependencies]`: the three pins and their comment), `Cargo.lock`;
  `spikes/Cargo.toml` and `spikes/Cargo.lock` (the same pins, moved together, root `CLAUDE.md`).
- A port only if the new releases break the build (none expected: patch releases).
- Root `CLAUDE.md` (the pin's sentences), `docs/design/cubecl-upstream.md` (a **0.11.4** line per entry),
  `tools/gh200/machine.md` if the device line it quotes changes.
- The report `tetraleaf-validate/results/helmholtz-ch7-5f.md`.
- No change to any algorithm, default, tolerance, test bound, convention or `tetraleaf-plan`'s interface.
  The probe of the bits (`tetraleaf-validate/examples/ch7_5f_bits.rs`) is not committed, as T1s's was
  not; the report gives its method.

## Tests that prove it
No new test: the move is checked by the existing ones.
- Every device test and gate: `tetraleaf-kernels` on the CPU runtime (M6, CI), Metal (M6, the ignored
  tests outside the sandbox), CUDA (locust, `--include-ignored`); `tetraleaf-exec` device tests on the
  CPU runtime (M6), `tests/device_metal.rs` and the gate of `tests/device_fmm.rs` on Metal (M6),
  `tests/device_cuda.rs` and the ignored gates on CUDA (locust); `tetraleaf-validate`'s
  `tests/device_fmm.rs` with `cpu`.
- **Bits against `main`** (T1s's method): the device FMM with every kind on the device on the C3.3
  problems (cube, Plummer, clusters; N = 10⁵, gradients on, charge vectors 0 and 1) under `Auto` (the
  device's static rule), `Rotation` and `PlaneWave` (merge and shift), output written as bits by the
  probe built on `main` (557a5713) and on the branch, compared value by value: CPU runtime f64 p = 8,
  12, 18 (M6), Metal f32 p = 3, 8 (M6), CUDA f32 p = 3, 8 and f64 p = 8, 12, 18 (locust), and the CPU
  runtime f64 p = 8 on locust (Grace: #1833's native CPU differs by machine). **Reading:** identical is
  the expectation; any differing value is explained from the release notes and the code it runs, with
  its count and largest |a − b| / max |a|, and the tests' bounds (which hold the accuracy) must pass.
  A change on CUDA or Metal with no cause in the notes is a finding for `cubecl-upstream.md` and a
  question in the PR.

## Checks
`/verify` with this plan. A manifest and lock change runs every CI job. On the M6 (lane rules): `cargo
fmt`, `cargo deny --locked check licenses`, Clippy and tests of `tetraleaf-kernels` (`cpu,metal`;
`cuda` checked), the device tests above, the Metal tests outside the sandbox, the cubecl spikes'
`cargo check` from `spikes/`. On locust (`tools/gh200/remote.sh`): the workspace checks
(`cargo clippy --workspace --all-targets -- -D warnings`, `cargo test --workspace`), the CUDA checks of
root `CLAUDE.md` ("On locust"), the MPI list at 2 and 4 (`run-mpi-tests.sh`).

## Machine runs
- **locust, correctness:** the CUDA checks of root `CLAUDE.md`, the probe (above), the compile times
  (`CUBECL_DEBUG_LOG`, `compile_times.awk`) of the kernels' CUDA run, on both trees.
- **locust, D9** (the H100 idle and `uptime` quiet before each launch, the other project's processes
  checked; BLAS thread variables at 1), A = `main` 557a5713 in `/data/ucahtbe/fmm/ch7-5f-main`, B = the
  branch, both release builds:
  1. `tetraleaf-bench --backend cuda --precision f32,f64 --degree 8 --n 1000000` (`Auto`, CH7.5c's D9
     row), order A B B A A B B A A B.
  2. CH7.5c's merge and shift: `layout_sweep --device cuda --part planewave --dist cube --n 1e6` at
     f64 `--degrees 8,12,18` and f32 `--degrees 8`, order A B B A per precision; the M2L kind time and
     the evaluation of Dense and of the default PlaneWave read.
  **Reading** (stated before the runs): per row, the difference of the medians of the runs' medians;
  within noise when |B − A| is at most `main`'s spread (max − min of its runs' medians) or at most 3 %,
  whichever is larger. A row outside it is rerun once in a fresh A B B A; still outside, it is reported
  with its pairs and goes to the PR as a question (adopt anyway, or stay at 0.11.0).
- **The M6, Metal:** correctness only (decision 3): the kernels' ignored Metal tests, the device tests
  and the gate on Metal, and the bits probe. No timing.

## Constraints and risks
- Constraint 1: Laplace's device path runs on the new CubeCL. Protected by the bits probe (Laplace's
  device FMM under three strategies, every backend), the gates, and D9 on CUDA. The host path does not
  use CubeCL: its bits cannot move (checked by the workspace tests and the MPI list).
- #1833 (native CPU for LLVM) may change the CPU runtime's results in the last bits; the CPU runtime is
  the correctness backend, its tests bound errors, not bits against another version, except the
  run-to-run and rank identities, which compare within one build.
- `/data` on locust is 98 % full (40 GB free): two release trees of about 10 GB fit; the baseline tree
  is deleted after the runs (its outputs fetched first).
- Metal's times under the new pin stay unmeasured (decision 3); recorded in the report.

## As built
As planned, plus what the runs found (report `tetraleaf-validate/results/helmholtz-ch7-5f.md`):
- The move needed no port; `CUBECL_VERSION` 0.11.4; the spikes' lock also gained `tetraleaf-node`
  (stale since CH8.0a; `main` fixed it too at CH0.8b). GPU outputs bit for bit 0.11.0's (Metal 0 of 14.4 M values, CUDA 0 of 36 M).
- The CPU runtime on AArch64 (cubecl #1833: the host's target machine) splits an explicit `fma`
  where LLVM vectorizes its loop as an in-order reduction: four kernel tests and `mpi_exec`'s three
  vectors failed on the M6 and Grace, x86 (CI) passed. Asked: the user chose "Move; relax CPU-runtime
  bits" over staying on 0.11.0 or patching `cubecl-llvm`: `fma_may_split` in both crates' tests
  (64 u_T of the largest value; 100 u_T relative L2), elsewhere bit for bit; CONVENTIONS §3.13
  amended (the user: "apply the wording in this PR").
- `ExpandCpuKernel` compiled about 100× slower on AArch64. Asked again with the measured cost; the
  user chose option 2 ("go with option 2, fix ExpandCpuKernel") after a per-kernel check (the user:
  "run the narrow check 1 first", then "rely on the early result"): a run-time loop on the CPU runtime
  alone (a comptime flag; the GPUs keep the unrolled code, after a first version broke a dipole
  identity on Metal under its fast math). Compile 21 → 2,158 → 20 s for the kernel.
- Roadmap notes (the user: "yes, add both roadmap notes to the PR"): H7's Helmholtz device kernels
  get GPU layouts only (CH7.2's line); CHA.19 removes the CubeCL CPU runtime ("The goal of the
  cleanup task should be to completely remove the CubeCL CPU code paths"). dps31 as a CUDA test
  machine went to CHA.17, its own task (the user, 2026-12-12), started in its own worktree.
- `cubecl-upstream.md`: a 0.11.4 line per entry, entry 6 new.
- The bits probe (`tetraleaf-validate/examples/ch7_5f_bits.rs`) not committed, as T1s's.
- D9 (report §7): no device kernel slower (M2L within 1.2 %, the others 0–48 % faster); one evaluation row
  outside after its rerun, 0.11.4 faster in the host's part, adopted. CHA.18 became `main`'s
  (`helmholtz_m2l` above four ranks, CH8.1b) at the merge: the CPU runtime's removal is CHA.19.

## Pending runs
None. locust ran the after-chain on the fixed tree (2026-12-12/13, all exit 0): the CPU runtime's
`mpi_exec` and `device_ranks` at 2 and 4 ranks and its gates, `/verify`'s workspace Clippy and
tests, then D9 and its rerun of the f64 planewave launches (report §7).

## Open questions
None open. Answered: the version ("=0.11.4 (Recommended)"); the AArch64 bits ("Move; relax
CPU-runtime bits"); the compile time (option 2); the CONVENTIONS wording ("apply the wording in
this PR"); D9's one row outside after its rerun, f64 p = 8 `Dense`'s evaluation in `layout_sweep`
with 0.11.4 4.1 % faster in the host's part (the user, 2026-12-13: "Adopt 0.11.4 (Recommended)").
