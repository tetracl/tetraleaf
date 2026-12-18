# CHA.19 The CubeCL CPU runtime removed

Started 2026-12-18 on `tbetcke/h-cha-19` (the locust lane, after group B; a lone task under the merged groups' rules).
Roadmap: "CHA.19 The CubeCL CPU runtime removed" (added at CH7.5f; Alsos from review 2026-12-14 T13 and review
2026-12-16 L16, T13). Proposal: none (a task of "Architecture and cleanup (HA)": its acceptance is the roadmap's *Done
when* with constraint 1; no issue, no `Part of`).

## Goal
The CubeCL CPU runtime and every code path, layout, feature, test mode and bound that exists for it leave the workspace;
the device code is tested on CUDA (locust, dps31) and Metal (the M6), and a per-PR device check on dps31 through `/verify`
replaces what CI executed on the CPU runtime.

## Acceptance (the roadmap's *Done when*, verbatim)
"the feature `cpu` (of `tetraleaf-kernels`, `-exec`, `-validate`, `-bench` and the spikes), `BackendKind::Cpu` and
`Backend::Cpu`, every `Cpu` layout (P2P's vector kernels, the leaf operators', the GEMM's, rotation's, the plane waves')
with its tests, CH7.5f's `fma_may_split` bounds and the CPU-runtime modes of the harnesses removed, and the `tracel-llvm`
bundle out of the build; the device tests and gates run on CUDA (locust, dps31 by CHA.17) and Metal (the M6), each with
the coverage they had on the CPU runtime named before and after; CI's `run-tests-kernels` keeps its type-checks (`cuda`,
`metal` where the runner builds it) and states what runs no device code any more, and the PR asks the user to sign off
that loss; constraint 1: Laplace's device outputs on CUDA and Metal bit for bit, D9 on locust; root `CLAUDE.md`, the
crates' `CLAUDE.md` and CONVENTIONS §3.13's CPU-runtime column updated (the last a proposal for sign-off). Also (review
2026-12-14, T13): the per-PR device check that replaces the CPU runtime's (for example dps31 through
`tools/dps31/remote.sh`, its result in `/verify`) decided before the runtime goes." Also (review 2026-12-16, L16, T13):
"with the CPU layouts gone, the plane-wave modules' merge, gather and plan validator shared (`plane_wave.rs`,
`helmholtz_plane_wave.rs`, ~400 lines); the per-PR device check now also replaces `helmholtz_device` and ~9,000 lines of
Helmholtz kernel tests that CI runs only on the CPU runtime."

## Read first
- `tetraleaf-kernels/CLAUDE.md` (the layouts, the CPU units cap, `fma_may_split`, the test budget, the CUDA section),
  `tetraleaf-kernels/src/{device,p2p,leaf,rotation,plane_wave,translate/options,translate/call,helmholtz_*}.rs`.
- `tetraleaf-kernels/tests/kernels/common.rs` (`tests_on!`, `fma_may_split`, `assert_same_or_split`).
- `tetraleaf-exec/src/{device,device/*,fmm/options,tune,helmholtz/device/*}.rs`, `tests/device_common`, the device test
  executables, `tetraleaf-exec/CLAUDE.md`'s device sections.
- `tetraleaf-validate` (`--backend cpu`, `tests/device_fmm.rs`), `tetraleaf-bench` (`--backend cpu`), the spikes'
  manifests (`device-arith`, `download-path`, `cubecl-gemm`, `fft-device`).
- `.github/workflows/run-tests.yml` (`run-tests-kernels`), `.github/scripts/changed-areas.py`, `tools/{gh200,dps31,
  kathleen}/env.sh` (the tracel variables), `tools/kathleen/jobs/check.sbatch` (its `kernels` part).
- CONVENTIONS §3.13 ("Device kernels"; the CPU-runtime column), `docs/design/cubecl-upstream.md` entry 6 (the fma split).

## Coverage before (counted from the tree at `d0cf1ae0`)
- `tetraleaf-kernels` integration tests: `tests_on!` registers 121 tests on the CPU runtime, 123 on CUDA, 66 on Metal.
  Every CPU-runtime test function also has a CUDA registration (`gemm_equals_the_host_loop` as CUDA's and Metal's
  `gemm_on_the_gpu`); none is CPU-only. Three ignored CPU-runtime sweeps (`degree_20_sweep_on_the_cpu_runtime`,
  `gemm_of_1000_columns_on_the_cpu_runtime`, `plane_wave_every_degree_on_the_cpu_runtime`) and three unit tests in `src/`
  (`launch_errors_surface_at_the_view_cpu`, `the_gemm_is_the_host_loop`, the layouts' defaults on a CPU `DeviceInfo`).
- `tetraleaf-exec`: the `operator` executable's `device_*_on_the_cpu_runtime` tests (5 plain, 3 ignored to p = 20), the
  CPU blocks of `device_fmm`, `device_ranks`, `device_tune`, `accuracy`, `adaptive`, `dipoles`, `mpi_exec`'s `device` and
  `scenarios`, `helmholtz_device` (CPU and CUDA loops), `helmholtz/machine.rs`.
- `tetraleaf-validate/tests/device_fmm.rs` (CPU only).
- CI: `run-tests-kernels` runs the kernels' tests, `operator device_` and `helmholtz_device` on the CPU runtime.
The after counts go into the report (`tetraleaf-validate/results/helmholtz-cha-19.md`), each CPU block named with the
CUDA or Metal block that holds its coverage.

## Changes
- `tetraleaf-kernels`: the feature `cpu`; `BackendKind::Cpu`; `P2pLayout::Cpu` (the vector kernels `p2p_vector_kernel`,
  `p2p_dipole_vector_kernel`, `default_vector_bits`), `LeafLayout::Cpu`, `GemmLayout::Cpu`, `RotationLayout::Cpu`,
  `PlaneWaveLayout::Cpu` with their kernels' CPU branches; `cpu_units`, the CPU units cap where only the CPU runtime reads
  it (`Device::limit_units`, `CPU_MAX_UNITS`; `units_cap` kept where a GPU layout reads it); the `BackendKind::Cpu` arms of
  the Helmholtz kernels (`Cube { units: 1 }`, the diagonal side 1, the leaf's CPU staging); the tests' CPU registrations,
  `fma_may_split`/`assert_same_or_split` (the identities exact again), two CPU sweeps moved to CUDA (ignored; the third,
  the GEMM of 1000 columns, already in CUDA's `gemm_on_the_gpu`).
- `tetraleaf-exec`: the feature `cpu`, `Backend::Cpu`, every `BackendKind::Cpu` arm, the threads → units cap, the CPU
  test blocks (each moved to CUDA where CUDA had no block, else removed), `tests/device_common`'s `fma_may_split`.
- `tetraleaf-validate`, `tetraleaf-bench`: the feature `cpu`, `--backend cpu`, `tests/device_fmm.rs` (to CUDA,
  ignored, or removed where a CUDA gate holds it), `tools/helmholtz/tasks/cha-6a-bits.rs`' `cpu` (and `metal` added, f32).
- Spikes: the feature `cpu` and its paths in `device-arith`, `download-path`, `cubecl-gemm`, `fft-device` (default
  features without `cpu`); their reports kept as records.
- CI: `run-tests-kernels` without the CPU runtime (no tracel cache, no `CUBECL_DEBUG_LOG`, no compile-time step): Clippy
  of kernels, exec, validate, bench with `cuda` (all targets), the `metal` check where the runner builds it, the kernels'
  host tests without features; `changed-areas.py` unchanged in its areas. `tools/{gh200,dps31,kathleen}` without the
  tracel variables and Kathleen's `check.sbatch kernels` without the CPU runtime.
- Plane-wave sharing (L16): `plane_wave.rs` and `helmholtz_plane_wave.rs`' merge, gather, `check_csr` and plan validator
  shared, a commit of its own after the removal, bit for bit by the kernels' tests on CUDA and Metal.
- Docs: root `CLAUDE.md`, the crates' `CLAUDE.md` (kernels, exec, validate, bench), `.claude/skills/verify/SKILL.md` (the
  per-PR device check), CONVENTIONS §3.13's CPU-runtime column (no `CONVENTION_VERSION` bump: §3.13 is outside it),
  `docs/design/cubecl-upstream.md` entry 6 (closed by removal).
- Transfers (rule 9): no data moves differently; the CPU runtime's paths go, the GPU paths are unchanged.
- No dependency added; `cubecl`'s pin unchanged; the `cpu` feature of `cubecl` no longer enabled anywhere, so the
  `tracel-llvm` crates leave `Cargo.lock` where nothing else pulls them (checked by `cargo tree -i`).

## Tests that prove it
- T1 (removal): `grep` for `feature = "cpu"`, `BackendKind::Cpu`, `Backend::Cpu`, `fma_may_split`, `tracel` over the
  workspace and the spikes finds only records (docs, results); `cargo tree --workspace -e features --features
  cuda,metal -i cubecl-cpu` empty; `Cargo.lock` without `tracel-llvm`.
- T2 (kernels on CUDA): `cargo test -p tetraleaf-kernels --release --features cuda -- --include-ignored` on dps31 (x86,
  RTX A4000, correctness) and locust (GH200) when its slot frees: every test the CPU runtime ran passes on CUDA, the
  identities bit for bit (no split allowance); the moved sweeps pass.
- T3 (kernels on Metal): `cargo test -p tetraleaf-kernels --release --features metal -- --ignored` on the M6, outside the
  sandbox: the 66 Metal registrations.
- T4 (exec on CUDA): `cargo test -p tetraleaf-exec --features cuda --release` and `-- --ignored` on dps31 (and locust);
  `helmholtz_device` at 1, 2 and 4 ranks; `tetraleaf-validate --features cuda` device tests.
- T5 (exec on Metal): the exec device tests with `--features metal` on the M6 (f32), outside the sandbox.
- T6 (constraint 1, bits): Laplace's device outputs `main` against the branch by `tools/helmholtz/tasks/cha-6a-bits.sh`
  (`BACKEND=cuda` on dps31 and locust, `BACKEND=metal` f32 on the M6), every file byte for byte; Helmholtz device
  fingerprints in `helmholtz_device`'s output equal `main`'s on CUDA.
- T7: CI-equivalent checks on the M6: `cargo fmt`, Clippy (default, workspace, `metal`, `cuda`), docs, `cargo test`,
  `--workspace`, the MPI list at 2 and 4 ranks (opt-level 1).

## Checks
`/verify` (tetraleaf-kernels, tetraleaf-exec, manifests, spikes, Laplace protection); `cargo deny --locked check
licenses`; the spikes' `cargo check` with `metal` (M6) and `cuda` (dps31); `cargo clippy -p tetraleaf-kernels
--all-targets --features metal`; the CUDA Clippy of kernels and exec on dps31.

## Machine runs
- dps31 (correctness only): T2, T4, T6 (CUDA), and whether `--features metal` builds on Linux (for CI's metal check).
- The M6 (correctness, not timed): T3, T5, T6 (Metal).
- locust: T2 and T4 on the GH200, then D9 (`tools/bench/run.sh --backend host,cuda --precision f32,f64`, the D9 set,
  `main` against the branch) once the slot ledger frees locust (held by group D until about 17:00, two lanes queued).
  Pending until then.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. The per-PR device check (T13): `/verify` runs the device suite on dps31 through `tools/dps31/remote.sh` (kernels
   `--include-ignored` with `cuda`, exec `--features cuda --release` and `-- --ignored`, `helmholtz_device` at 1, 2, 4
   ranks) for every branch that changes `tetraleaf-kernels`, the device code of `tetraleaf-exec` (`src/device*`,
   `src/helmholtz/device/`, `tests/device*`, `tests/operator/device_*`, `tests/helmholtz_device.rs`) or a CubeCL pin, and
   on locust when dps31 is down; its result in the PR. Alternatives: a self-hosted GitHub runner on dps31 (rejected: a
   shared university machine running pull-request code, an outward-facing change); keeping the CPU runtime in CI only
   (rejected: the task removes it). (recommended; standing rule, 2026-12-17)
2. CI without device execution (the line's sign-off): taken; `run-tests-kernels` keeps the type-checks, the PR names
   every check that no longer runs device code. (recommended; standing rule, 2026-12-17)
3. CONVENTIONS §3.13's CPU-runtime column and text removed, no `CONVENTION_VERSION` bump (§3.13 is outside it).
   (recommended; standing rule, 2026-12-17)
4. The CPU-runtime ignored sweeps move to CUDA (ignored, by hand) rather than going: they cover p = 20 in f64 and 1000
   columns, which CUDA runs in seconds. (recommended; standing rule, 2026-12-17)
5. `fma_may_split` goes with the runtime; every identity it relaxed is asserted bit for bit on every backend again (CUDA
   and Metal held them already). (recommended; standing rule, 2026-12-17)
6. The CPU units cap (`limit_units`, `CPU_MAX_UNITS`, exec's threads → units) goes where only the CPU runtime read it;
   `units_cap` stays where a GPU layout reads it. (recommended; standing rule, 2026-12-17)
7. The spikes lose the feature and its code paths; their reports stay as dated records. (recommended; standing rule,
   2026-12-17)
8. The plane-wave sharing (L16) goes to a roadmap line of its own, CHA.19a, off the lanes: this PR is already wide (some
   150 files), the sharing is a kernel refactor of Laplace's `plane_wave.rs` (constraint 1, its own D9), and a group B
   regression interleaved (below). The CPU layouts' `cube` branch it waited for is gone here, so CHA.19a needs nothing else.
   (recommended; standing rule, 2026-12-17)
9. D9 on locust is the one timing (constraint 1); Laplace's device bits by the A/B tool on CUDA (dps31, locust) and Metal
   (the M6). (recommended; standing rule, 2026-12-17)
10. The GPU kernels' source stays as it compiles today where the CPU runtime only added a branch: the elementwise grid's
    `chunk` (1 on every GPU) and the movement kernels' block loop stay; the plane-wave kernels lose their comptime `cube`
    flag (always true on a GPU, so the same IR). (recommended; standing rule, 2026-12-17)
11. `tests/mpi_exec`'s device repeats, its device errors and tuning on several ranks, `reusable_outputs`' device passes and
    the variants block (chunks of one column, the hand-written GEMM, the host fallback kinds, synchronous stages, a leaf
    cube layout) move to CUDA (`--features cuda`, by hand on dps31 and locust) rather than going; the CPU runtime's own
    rules (no pool, the units cap) go with it. (recommended; standing rule, 2026-12-17)
12. `tune::CANDIDATE_SET_VERSION` is not bumped: only the CPU runtime's candidate sets go, Metal's and CUDA's are unchanged,
    so no cache entry a build can read becomes stale. (recommended; standing rule, 2026-12-17)
13. The `tracel-llvm` bundle leaves every build but CUDA's: CubeCL's CUDA compiler is LLVM's NVPTX back end
    (`cubecl-cuda` → `cubecl-llvm` → `tracel-llvm-bundler`), so the line's "the bundle out of the build" holds for the
    default, host and Metal builds; the machines' env scripts keep the bundle's directories. `Cargo.lock` keeps the
    `cubecl-cpu` entry (cargo locks every optional dependency of `cubecl`); `cargo tree -i cubecl-cpu` finds nothing.
    (a deviation, recorded; recommended; standing rule, 2026-12-17)
14. Every kernel test's identity is bit for bit again (`assert_same`); a "CPU layout refused" check becomes "a cube of no
    units refused"; a GPU test that listed the CPU layout as a second layout takes a second cube layout instead (leaf cube
    8 × 4, GEMM cube 4 × 2 × 2, rotation cube 8). (recommended; standing rule, 2026-12-17)

## Constraints and risks
- Constraint 1: Laplace's device kernels lose their CPU arms only; the GPU layouts' launches are untouched, so outputs
  stay bit for bit (T6) and times within D9. The host path is not touched.
- CHA.6e (`fmm-solo-cha-6e`) checks its device slot step on the CPU runtime and aims to merge first; this branch merges
  `main` after it (never a rebase) and removes any CPU block it adds.
- CI loses device execution until the per-PR check runs by hand: the PR asks the user to sign off (decision 2).
- dps31 may be shared: check `uptime` and `nvidia-smi` before its builds.

## Members and progress
- Plan cbbd3f1d; the removal 363af5b3 (crates), 0b054b55 (spikes), cce44ef7 (CI, machines, docs); the fixes from dps31's
  CUDA runs e6342947, 15a7bcf1, b6108c8b; the self-review's dd42386d; `main` merged (with #417, #415) e28cd39b, 853a915c;
  roadmap, progress and report 45a03110. PR #419 (draft).
- Interleaved, done: the group B regression on x86 CUDA, #417 merged 838ca7f8 (record `group-b.md`, "Fix after the merge").

## Pending runs
None. dps31 done (the CUDA suite, gates, ranks, A/B; again after merging group I); the M6 done (Metal tests and A/B); D9 on
locust done 14:11–14:34 (`/data/ucahtbe/fmm/runs/cha-19-d9/`): every row within `main`'s spread, errors equal (report §5);
locust released in the ledger at 14:35.

## Open questions
- None (every question takes the recommended option; decisions above).

## Fix after the merge (2026-12-18, `tbetcke/h-cha-19-fix`)

`mpi_exec` with `--features cuda` at opt-level 1 (debug assertions on) failed on `main` at every rank count, found by CH7.7's
device check on dps31. Bisected on dps31: passes at #418 (91c1ca36) and its parent, fails at #419's merge (087d8095).
CHA.19 moved `mpi_exec`'s device repeats from the CPU runtime to CUDA, and the first debug build that ran them on a device
reached three debug assertions of Laplace's device operator that could not hold:

- `device/calls.rs`, M2M, L2L and M2L: the batch's pairs against the device view's, whose `Columns` hold one pair per charge
  vector (pairs × m): wrong for m > 1. Now pairs × `vectors()`.
- `device/build.rs`: the host mirrors' offsets (nlevels + 1 of them) against `level_offsets[..nlevels]`: never equal where
  the mirrors exist. Now the whole `level_offsets`.

Release code is unchanged (debug assertions only), so outputs are bit for bit and D9 is not needed. Checks: Clippy with
`cuda`; on dps31 `mpi_exec` with `cuda` at opt-level 1 at 1, 2 and 4 ranks passed (119, 221, 194 s).
