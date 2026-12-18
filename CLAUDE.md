# tetraleaf (tetracl/tetraleaf)

Fast multipole methods in Rust. Workspace crates: tetraleaf-octree (distributed octree),
tetraleaf-plan, the tetraleaf-* transfer-operator crates, tetraleaf-node (buffers shared by
a node's ranks; Helmholtz CH8.0a), tetraleaf-bench (the one-command benchmark of the Laplace FMM;
Phase 4S T6; the Helmholtz campaigns run through tetraleaf-validate and tools/), and tetraleaf-test-support (the generator, point sets and error norm the tests share;
no dependencies, a dev-dependency of any crate; Helmholtz CHA.4). Each crate has its own
CLAUDE.md for crate-specific rules; everything here applies to all of them. The project
was nd-project/fmm with crates nd-fmm-* and nd-octree in directories fmm-* and octree/
until 2026-11-21; the records (progress log, task plans, reports, reviews, phase briefs)
keep those names (docs/design/workspace-structure.md, "The tetraleaf rename").

## Source of truth
- docs/CONVENTIONS.md defines every basis function, phase, storage layout and scaling.
  Never change a convention in code; propose changes in the PR description instead. Under
  the merged groups (2026-12-17) the recommended proposal is made in the same PR, the file,
  CONVENTION_VERSION and the code together, and recorded as taken as recommended.
- Cite conventions in doc comments as `CONVENTIONS §3.x`.
- CONVENTION_VERSION in tetraleaf-math must match the file.
- Current work: the Helmholtz-family FMM. Design docs/design/helmholtz-fmm-proposal.md
  (draft 0.8); its tasks, decisions and their order docs/helmholtz/roadmap.md; the log
  docs/helmholtz/progress.md; each task's plan docs/helmholtz/tasks/<ID>.md. Run it with
  `/next-task` ("Skills" below).
- The Laplace phases, all complete. Phase 6 briefs: docs/phase6/README.md (optimisation
  and extensions; design docs/design/optimisation.md). Phase 5S briefs:
  docs/phase5s/README.md (Phase 5S, the scale-out on
  Kathleen; Kathleen jobs at most 4 nodes, the user, 2026-10-11; T0 first, a 4-node
  baseline); its design docs/design/scale-out.md (from T1: the locally essential and
  owned top tree, the replicated top, the cut by modelled cost, the S4/S5 triggers).
  Phase 5N briefs: docs/phase5n/README.md (one node: Kathleen, and the M2L
  tables per node; it ran under a 2-node cap). Phase 5 briefs:
  docs/phase5/README.md (the distributed FMM; design docs/design/distributed-fmm.md,
  from T1). Phase 4S briefs:
  docs/phase4s/README.md (CUDA on NVIDIA Grace Hopper; the device path of Phase 4 on
  locust's H100, design docs/design/device-path.md). Phase 4 briefs:
  docs/phase4/README.md (CubeCL kernels). Phase 3S briefs:
  docs/phase3s/README.md (SIMD P2P on the host; design docs/design/simd-p2p.md).
  Phase 3 briefs: docs/phase3/README.md.
- Background: docs/design/laplace-fmm-plan.md (operators, plan) and
  docs/design/workspace-structure.md (crate layout). CONVENTIONS.md wins on any conflict.

## Working agreement
- Approval for one action is not approval for the next one of its kind. A request to
  commit, push, delete, publish or open a PR covers the message it appears in and
  nothing after it; ask again, even when the next action looks like an obvious
  continuation.
- Default flow: make the change, run the checks, report exactly which ones ran and what
  they said, and leave the result uncommitted unless the current message asks for a
  commit. Never report an unrun check as passing; say plainly when something could not
  run (missing MPI, missing native libraries).
- Exception for `/next-task` and `/milestone-gate` (`.claude/skills/`): invoking one is a
  request to create its branch (`tbetcke/h-<id>`), commit to it, push it, and open or
  update its PR (a draft while machine runs, sign-offs or open questions are pending).
  Merging, pushing to `main`, force-pushing, rewriting history, deleting branches and
  closing PRs still need a yes in the current message. One standing yes (the user, 2026-12-12; renewed at the H9 gate, 2026-12-17, and
  for the merged groups, 2026-12-17, until they are done): a task or group PR that ends with no question and no
  pending run is merged by its session once every CI job is green or skipped. Every question,
  read broadly (sign-offs, defaults, Laplace's bits with constraint 1's checks, CONVENTIONS),
  takes the recommended option without asking, recorded in the PR, so the lanes run
  autonomously (the user, 2026-12-17); only a pending run holds a merge
  (`.claude/skills/next-task/SKILL.md`, "Lanes").
- One task, or one of the roadmap's merged groups ("The merged groups", the user, 2026-12-17), per
  branch and PR; stay inside the crates its tasks name.
- Keep changes targeted: no drive-by reformatting or refactors.

## Skills
Slash commands in `.claude/skills/`, for the Helmholtz work:
- `/next-task`: the default loop. Use it whenever the user says "continue" or "next", or
  names a roadmap ID: it syncs the open task PRs, picks the next runnable task from
  docs/helmholtz/roadmap.md, plans, implements, verifies, logs and opens the PR. From 2026-12-12 to H9.G
  (2026-12-17) the milestones ran in three lanes (the roadmap's "The plan to H9.G"); every milestone
  is closed, and from 2026-12-18 the open tasks run as merged groups in three lanes (the roadmap's
  "The merged groups", the skill's "Lanes").
- `/verify`: the checks below for what a branch changed, with the Laplace protection of the
  proposal's constraint 1. Run before calling anything done.
- `/milestone-gate`: a milestone's gate report and close. Every gate repeats the two
  read-only project review passes (the record: mathematics, algorithms, benchmarks; the
  architecture), each by one subagent on Fable at medium effort; the driving session checks
  and triages their findings into the roadmap (`docs/reviews/`). One run may
  close several milestones on one pair of passes, and H9.G carries H7.G's (2026-12-12).

## Working rules
- Run `cargo fmt --all` after every Rust edit, before the other checks or committing.
  CI rejects unformatted code, and mechanical edits (renames, `sed`) easily break
  import ordering.
- Tests first: write the acceptance tests from the task brief, then the implementation.
- Every fast path is tested against a slower trusted path (fixtures, identities, tetraleaf-ref).
- Numeric code is generic over `T: RealScalar`; no allocation in hot loops. This does
  not apply to tetraleaf-plan, whose `FmmOperator::Value` is deliberately generic, not
  bound to `RealScalar` (its test operators use `u32`).
- Every crate's dependencies through [workspace.dependencies] (tetraleaf-octree's too since
  Helmholtz CHA.10). CubeCL only
  in tetraleaf-kernels and spikes/; it is pinned to `=0.11.4` (matmul: `cubek-matmul`
  `=0.3.1`, with `cubek-std` `=0.3.1`) in [workspace.dependencies] (repeated in
  spikes/Cargo.toml's; move both together), the patch release (Helmholtz CH7.5f,
  tetraleaf-validate/results/helmholtz-ch7-5f.md) after `=0.11.0` (Phase 5S T1s), itself the
  release after the pre-release `=0.11.0-pre.4` chosen on 2026-10-03 for f64 on CUDA; see
  spikes/cubecl-gemm/SPIKE_REPORT.md.
- `unsafe` only in tetraleaf-simd's `arch` modules and its ISA dispatch, in
  tetraleaf-kernels, in tetraleaf-node's `window` module (the FFI of MPI's shared windows
  through rsmpi's `mpi::ffi`; Helmholtz CH8.0a, under the user's permission of 2026-10-10,
  docs/design/node-m2l.md §6), and in spikes/. Every block carries a `// SAFETY:` comment and
  every public function stays safe; all other crates, tetraleaf-exec included, are free
  of `unsafe` but for the one exception below (docs/design/simd-p2p.md §5.4). The
  compiler enforces it (Helmholtz CHA.2): `[lints.rust] unsafe_code = "forbid"` in the
  `Cargo.toml` of tetraleaf-octree, tetraleaf-math, -ref, -tables, -exec, -validate, -bench and
  -test-support, `"deny"` in tetraleaf-plan's and tetraleaf-node's, every target of the package. The exceptions, each
  `#[allow(unsafe_code)]` in its file with its reason: the counting allocator of
  `tetraleaf-plan/examples/plan_build_cost.rs`, and `tetraleaf-node/src/window.rs`. A new crate free of `unsafe`
  gets the `forbid` table; an exception in a `forbid` crate means moving it to `deny`.
- No timed run on the development Mac (the user, 2026-12-12: "All timed runs should be outside
  the M6"): D9 and every timing run on locust and Kathleen. Correctness tests stay, Metal's
  included.
- Document every public item; follow the crate's existing rustdoc style.

## Layout
- New crates: directories tetraleaf-<name>, packages tetraleaf-<name>, library names
  tetraleaf_<name>.
- Fixtures live in <crate>/fixtures/ and are regenerated only by tools/fixtures/.
- spikes/ is a workspace of its own (`spikes/Cargo.toml`, Helmholtz CHA.1), excluded from
  the root workspace: no check of the root builds it, and CI never does. Build a spike by
  hand from `spikes/` (`spikes/README.md`), and rebuild the ones a task reruns or cites.
- `Cargo.lock` lives at the root and is committed, and so does `spikes/Cargo.lock`, the
  spikes workspace's, and `spikes/fft-plans/Cargo.lock`, S9's (a workspace of its own, outside
  the spikes', so that FFTW and rustfft enter no other lock file; Helmholtz CH0.9); there are
  no other crate-level lock files. Commit lock-file changes with
  the manifest change that causes them.
- The target directory is shared at the root; run every command from there (the spikes
  workspace's commands from `spikes/`, into `target/spikes`; S9's from `spikes/fft-plans/`, into
  `target/spikes-fft-plans`).
- `.gitignore` covers `target/` but not VTK output or `*.csv`; keep those out by hand. The one
  exception: `spikes/truncation/results/*.csv`, tracked inputs (`spikes/README.md`).
- `tools/helmholtz/` holds the living measurement tools, `tools/helmholtz/tasks/` each task's scripts
  (its `README.md`); `tools/scaling/run.sh` the living sweeps, `tools/scaling/records.sh` the
  finished tasks' (run by `run.sh` by name).

## Build environment
Rust 1.99.0 (Rust 2024), plus `rustfmt` and `clippy`, pinned in the root `rust-toolchain.toml`
(Helmholtz CHA.15): rustup reads it on the development Mac, every CI job installs its channel (a
"Toolchain pin" step), and `tools/kathleen/env.sh`, `tools/gh200/env.sh` and `tools/dps31/env.sh` take their
`RUSTUP_TOOLCHAIN` from it. Bump it deliberately, in a PR of its own: edit the file, fix what the
new Clippy finds, run `setup.sh` on Kathleen, locust and dps31, and name both versions in any timing
compared across the bump (code placement moves host times). Native prerequisites, as
installed in Linux CI: `libclang-dev libfftw3-dev libopenblas-dev openmpi-bin
libopenmpi-dev`. No crate needs `cmake` since Helmholtz CHR.2 (rlst 0.10.2 declared it
but never ran it; a build with a failing `cmake` first on `PATH`, Kathleen job 608744).
`mpi` and `rlst` build against a real MPI installation and BLAS/LAPACK, so a dependency
build failure is far more often a missing native library than a defect in a crate.

locust (`ssh locust`, an NVIDIA GH200: 72 Grace cores, one H100) builds and runs in an
environment made by `tools/gh200/` (README.md there): a pinned spack environment
(`spack.yaml`, `spack.lock`) with Open MPI, OpenBLAS, FFTW, cmake, pkgconf and CUDA
12.6, plus rustup with the toolchain of `rust-toolchain.toml`. Everything on locust lives
under `/data/ucahtbe`, never in the home directory; `env.sh` moves `HOME` and every
cache there, and `check-home.sh` verifies it. It also links with rust-lld: GNU ld
cannot link CubeCL's LLVM on aarch64 Linux (README.md there). A session on the
development Mac (the M6 since 2026-10-31, `tools/m6/machine.md`; the M3 Max before)
drives locust with `tools/gh200/sync.sh` (copies the working tree, uncommitted work included) and
`tools/gh200/remote.sh <command>` (runs it in that copy inside the environment). Both
use `ssh`, which the sandbox denies, so they run outside it. locust never commits or
pushes; it is a shared node, so check `nvidia-smi` and `uptime` before timing anything.

dps31 (`ssh dps31`, `dps31.math.ucl.ac.uk`, reached through `dps1`: AMD Threadripper 3970X,
32 Zen 2 cores / 64 threads with AVX2, one NVIDIA RTX A4000, sm_86, 16 GB; Helmholtz CHA.17)
builds and runs in an environment made by `tools/dps31/` (README.md there): a pinned spack
environment (`spack.yaml`, `spack.lock`) with Open MPI 5, OpenBLAS, FFTW, cmake, pkgconf and
CUDA 12.6 (`CUDARC_CUDA_VERSION=12060`, matching locust), plus rustup with the toolchain of
`rust-toolchain.toml`. Everything on dps31 lives under `/local/betcke` (local NVMe), never in
the nearly full NFS home directory; `env.sh` moves `HOME` and every cache there, and
`check-root.sh` verifies it. On x86_64 Linux, `rustc` already links with its bundled `rust-lld`
by default, so `env.sh` needs no linker override. A session on the development Mac drives dps31
with `tools/dps31/sync.sh` and `tools/dps31/remote.sh <command>` (outside the sandbox). dps31
never commits or pushes, may be shared with other users (check `uptime` and `nvidia-smi` before
heavy builds), and is for **correctness only** (f64 CUDA tests and x86 CubeCL CPU-runtime
checks; never take timings on it, as the RTX A4000 runs f64 at ~1/64 of f32).

Kathleen (`ssh kathleen`, UCL's Slurm cluster: diskless nodes of 2 × 20 Cascade Lake
cores, Omni-Path; Phase 5N) builds and runs in an environment made by `tools/kathleen/`
(README.md there): the pinned modules of `env.sh` (gcc 12.3.0, Open MPI 4.1.6, llvm
17.0.6 for libclang, …) plus rustup with the toolchain of `rust-toolchain.toml`. Everything lives
under `/scratch/scratch/ucahtbe/fmm` (`check-root.sh` verifies it), inside the 250 GB
quota that home and Scratch share (`lquota`). The login node takes only short, light
commands (syncing, `sbatch`, `squeue`, `sacct`, reading output, `cargo fmt`); every
build, test and run is a Slurm job (`tools/kathleen/jobs/`), and no job is larger than
4 nodes (Phase 5S; Phase 5N's cap was 2): 1 node in `singlenode`, 2 in `test`, 4 in
`small`. A session on the development Mac drives it with `tools/kathleen/sync.sh`, then
`tools/kathleen/submit.sh <job>` (submits and waits) or `tools/kathleen/remote.sh
<command>` (login node only). All use `ssh`, so they run outside the sandbox. Kathleen
never commits or pushes; its nodes are exclusive, so a report names the job and nodes.

## Checks
CI (GitHub Actions, `.github/workflows/run-tests.yml`, on pull requests to `main` and on
pushes to `main`, so that `main` holds the caches every pull request restores; Phase 4S
T10) runs exactly this for the default members:

```sh
cargo fmt -- --check
cargo clippy --all-targets -- -D warnings
RUST_MIN_STACK=8388608 cargo test --tests -- --exact --skip helmholtz_fmm --skip helmholtz_m2l \
    --skip helmholtz_near --skip helmholtz_yukawa --skip helmholtz_node
RUST_MIN_STACK=8388608 cargo test --doc
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps
```

The test step builds no examples (Clippy's `--all-targets` type-checks them) and skips the five
Helmholtz FMM executables' one-rank runs: `run-tests-mpi` runs them at 2 and 4 ranks, `/verify`'s
`cargo test --workspace` at one rank (2026-12-12, to halve CI's time). A first job, `changes`
(`.github/scripts/changed-areas.py`), lists what a pull request changed: one of documentation
alone (`docs/` but `CONVENTIONS.md`, `.claude/`, Markdown) runs no other job, the kernel tests on
the CPU runtime run only when tetraleaf-kernels or a crate it depends on changed, and
`run-tests-simd` only when tetraleaf-simd or one of its crates did; a change to the manifests, the
lock file, the toolchain pin or `.github/` runs everything, and so do pushes to `main` and runs by
hand (`gh workflow run run-tests.yml --ref <branch>`). A skipped job passes the required check.

Clippy covers every target, the tests included, and rustdoc's warnings fail the docs, since
the H1 gate (review 2026-11-19, U4 and U5).

Since 2026-10-31 the test step builds at `CARGO_PROFILE_DEV_OPT_LEVEL=1`, and so does
`run-tests-mpi` (below), both with `CARGO_PROFILE_DEV_DEBUG=line-tables-only` since 2026-12-12: the dev profile's debug assertions and overflow checks stay on and
no float result changes, but the numeric tests run 2–20 times faster than unoptimised.
A local `cargo test` keeps opt-level 0 and its time budgets: tetraleaf-exec's case selections and budgets by
`cfg(tetraleaf_unoptimized)` (Helmholtz CHA.16, CHA.21), which CI's opt-level 1 does not set, so CI runs every case;
the other crates' by `cfg!(debug_assertions)`. Set the variable (with its own `CARGO_TARGET_DIR`, to keep both builds)
to run what CI runs.
A newer push to a pull request cancels the older run of the workflow (`concurrency`);
pushes to `main` always finish.

A second job, `run-tests-simd`, runs tetraleaf-simd alone, without MPI, on an x86_64
(`ubuntu-latest`) and an arm64 (`ubuntu-24.04-arm`) runner: it prints the CPU, then

```sh
cargo clippy -p tetraleaf-simd --all-targets -- -D warnings
cargo test -p tetraleaf-simd -- --show-output
cargo test -p tetraleaf-simd --release -- --ignored --show-output
```

A third job, `run-tests-kernels` (Phase 4 T4, kept at its sign-off on 2026-10-03), runs
tetraleaf-kernels alone on the CubeCL CPU runtime on `ubuntu-latest`, with the cargo
registry, the target directory and the `tracel-llvm` bundle cached. Since Phase 4S T2
(decision 6) it also type-checks CUDA, never runs it; for the tetraleaf-exec check it
installs MPI and libclang, and its tests still run without MPI:

```sh
cargo clippy -p tetraleaf-kernels --all-targets --features cpu -- -D warnings
cargo check -p tetraleaf-kernels --features cuda
cargo check -p tetraleaf-exec --features cuda
cargo check -p tetraleaf-exec -p tetraleaf-validate -p tetraleaf-bench --all-targets --features cpu
cargo test -p tetraleaf-kernels --features cpu --release -- --show-output   # kernels' area only
RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cpu --release --test operator device_
RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cpu --release --test helmholtz_device
```

The lines on tetraleaf-exec's tests were added at the H1 gate (review 2026-11-19, T4). They
type-check tetraleaf-exec's device-path tests on every pull request (built in release until
2026-12-12) and run the device operator tests, which need no MPI initialisation. The last line (Helmholtz CH7.2a)
runs the Helmholtz device FMM against its host path at one rank, MPI as a singleton. The other device tests stay
checks by hand (`tetraleaf-exec/CLAUDE.md`).

Its one test run (since Phase 4S T10) sets `CUBECL_DEBUG_LOG`, and the next step prints
the kernel compile times from that log with `tetraleaf-kernels/tools/compile_times.awk`.
A fourth job, `run-tests-mpi` (Phase 5 T3; README decision 4), runs the MPI test
executables and the tetraleaf-octree MPI examples at 2 and at 4 ranks on `ubuntu-latest`, one
job per rank count in parallel since 2026-10-31 (`run-tests-mpi (2 ranks)`,
`run-tests-mpi (4 ranks)`), for correctness only, never timings, never ignored or release
tests and never more than 4 ranks. `.github/scripts/run-mpi-tests.sh` builds them in the
dev profile (at opt-level 1, above) without running them
(`cargo test -p … --test … --no-run`, `cargo build -p tetraleaf-octree --example …`), takes
their paths from cargo's `--message-format=json` output, and launches each under
`timeout` (900 s since Phase 6 T11, 600 s since Phase 6 T2; 300 s before, which a slow
runner exceeded with `mpi_exec` at 4 ranks), the tests with `--test-threads=1 --nocapture`, with
`RUST_MIN_STACK=8388608` and the BLAS thread variables at 1; the run steps have their own
`timeout-minutes` (the run step's 35 since Helmholtz CHA.21). It covers `tetraleaf-plan`'s `mpi_regressions`, `tetraleaf-exec`'s
`mpi_exec`, `mpi_threading`, `invariance` (rank-count invariance, Phase 5S T2) and
the Helmholtz FMM's four (Helmholtz CHA.8a: `helmholtz_fmm`, the core of Helmholtz CH3.1b;
`helmholtz_m2l`, the M2L families; `helmholtz_near`, the near rules; `helmholtz_yukawa`, Yukawa;
over `tetraleaf-exec/tests/helmholtz_common/`), `helmholtz_node` (the M2L families' tables per
node, Helmholtz CH8.0b), `helmholtz_device` (the Helmholtz device path, Helmholtz CH7.2a: its
refusals here; its device runs on the CPU runtime in `run-tests-kernels`), `tetraleaf-node`'s
`node_window` (Helmholtz CH8.0a), and the seven registered tetraleaf-octree examples (`test_mpi_locally_essential` since Phase 5S T3). The runner's 4 vCPUs are 2 cores, so the ranks
oversubscribe (`OMPI_MCA_rmaps_base_oversubscribe=1` for Open MPI 4,
`PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe` for Open MPI 5, which
ubuntu-latest has had since it moved to 26.04); it needs no interface flags. By hand, the same script runs a list at any rank count
(`run-mpi-tests.sh build <list>`, then `run-mpi-tests.sh run <list> 2 4`, on macOS with
`MPIRUN_FLAGS` set to the loopback flags below).

`run-tests`, `run-tests-kernels` and `run-tests-mpi` cache cargo (keyed on the job, the
rustc version and `Cargo.lock`, with a prefix fallback); every job that installs packages
(`run-examples` too) caches their `.deb` files through one
composite action, `.github/actions/apt-packages` (keyed on the runner image and the package list;
`.github/scripts/apt-install.sh` installs them offline on a hit; Helmholtz CHA.10). Every job has a `timeout-minutes`, and so has each package install; a failed
install is a mirror problem, and its error says to re-run.

A fifth job, `run-licence-check` (Helmholtz CHR.2), runs `cargo deny --locked check
licenses` against the root `deny.toml`: the default members' graph with default features
may hold permissive licences only, so a GPL crate (fftw-sys through rlst's `fftw`
features) entering it fails. It installs no packages and caches the cargo-deny binary.
Run it locally after any manifest change. The device graph (tetraleaf-kernels, CubeCL) is not
checked; `deny.toml`'s header lists its non-permissive licences as measured (no GPL) and the
command that measures them.

A job `run-repo-checks` (Helmholtz CHA.10; behind no `changes` filter, so documentation runs it
too) runs `.github/scripts/repo-checks.py`, no build: every MPI test executable listed in
`run-mpi-tests.sh` or named one-rank with its reason in the script, the spikes' CubeCL pins equal
the root's, each crate's `CLAUDE.md` at most 40,000 bytes with no line over 400 characters, and
every `tools/helmholtz/` and `tools/scaling/` path a tracked file names present. A new MPI test
executable goes into one of the two lists. Run it before pushing a change to any of these.

A sixth job, `run-tests-fft` (`run-tests-rustfft` from Helmholtz CH4.6a1 to CH4.6b), builds
tetraleaf-exec with its optional features `rustfft` (the diagonal form's φ step by rustfft,
pinned `=6.4.1`) and `fftw` (the same by FFTW through `rlst/fftw_system`, GPL-licensed; CH4.6b),
with `pkg-config` and the runner's FFTW version printed: Clippy with each feature and both (also
of tetraleaf-validate, whose features pass them through for the harness's `--phi-step`, Helmholtz
CH4.6a2), the φ step's unit tests, and `helmholtz_m2l`, the one Helmholtz FMM executable with a
check under the features (`check_phi_step`, per back end), built by `run-mpi-tests.sh` with
`MPI_TESTS_ONLY=helmholtz_m2l MPI_TESTS_FEATURES=rustfft,fftw` and run at 1 and 2 ranks (the
fingerprints' agreement; Helmholtz CHA.8a's question 1). `run-licence-check` also fails if `cargo
tree --workspace -e normal -i` finds rustfft or fftw-sys in the default graph, and unless `cargo
deny` with `--features tetraleaf-exec/fftw` rejects fftw-sys (GPL-2.0-or-later, `deny.toml`'s
clarification) and nothing else.

A separate workflow, `fftw-probe` (Helmholtz CHR.4), runs `tools/fftw/probe.sh` (the
runner's FFTW and RLST's own tests with `fftw_system`) on pull requests that change
`tools/fftw/` and by hand; the same probe records each machine's FFTW in its
`tools/*/machine.md` (tools/fftw/README.md).

A workflow `roadmap-issues` mirrors the milestones of `docs/helmholtz/roadmap.md` as
GitHub issues, one per milestone, on every push to `main` that changes the roadmap
(`tools/roadmap/sync_issues.py --apply`, tools/roadmap/README.md). The roadmap is the
source of truth; edits made in the issues are overwritten.

tetraleaf-kernels is a workspace member, not a default member: the default and
`--workspace` checks build it without a backend. For a change to it, also run

```sh
cargo clippy -p tetraleaf-kernels --all-targets --features cpu,metal -- -D warnings
cargo check -p tetraleaf-kernels --features cuda   # CUDA: type-checked here, run on locust (or dps31 for correctness)
cargo test -p tetraleaf-kernels --features cpu --release -- --show-output
# By hand on the development Mac, outside the sandbox (Metal has no adapter inside it):
cargo test -p tetraleaf-kernels --release --features metal -- --ignored --show-output
```

Before finishing any task, also run the stricter

```sh
cargo clippy --workspace --all-targets -- -D warnings
RUST_MIN_STACK=8388608 cargo test --workspace
```

For a change to tetraleaf-simd, also clippy the other architecture's code, after
`rustup target add <other>` (`x86_64-apple-darwin` on Apple silicon,
`aarch64-unknown-linux-gnu` on x86_64 Linux):

```sh
cargo clippy -p tetraleaf-simd --all-targets --target <other> -- -D warnings
```

On locust (by hand, Phase 4S) or dps31 (for correctness only, never timings; Helmholtz CHA.17):
after `tools/gh200/sync.sh` or `tools/dps31/sync.sh`, the checks above that are
not Metal run there too, each as `tools/gh200/remote.sh '<command>'` or `tools/dps31/remote.sh '<command>'`; Linux needs no
loopback flags for `mpirun`. The CUDA tests are `#[ignore]`d and run there by hand;
for tetraleaf-kernels (Phase 4S T2) and tetraleaf-exec (Phase 4S T4; `tests/device_cuda.rs`,
the CUDA blocks of the ignored gates and the operator tests):

```sh
cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored --show-output
cargo clippy -p tetraleaf-kernels --all-targets --features cpu,cuda -- -D warnings
cargo clippy -p tetraleaf-exec --all-targets --features cpu,cuda -- -D warnings
RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release
RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release -- --ignored
```

On Kathleen (by hand, in jobs, Phase 5N): after `tools/kathleen/sync.sh`, the CPU-side
checks above run as Slurm jobs, never on the login node (tools/kathleen/README.md):

```sh
tools/kathleen/submit.sh build.sbatch                       # build, tetraleaf-math tests
tools/kathleen/submit.sh check.sbatch                       # root, strict, simd, kernels (tests at opt-level 1)
tools/kathleen/submit.sh mpi.sbatch 1 2 4 8                 # MPI test list on one node
tools/kathleen/submit.sh --qos=test --nodes=2 --time=00:30:00 -- mpi.sbatch 80   # 2 nodes x 40 ranks
tools/kathleen/submit.sh correctness.sbatch                 # 2 nodes: Phase 5S T2's job
```

`check.sbatch` builds its two test steps (`root`'s `cargo test`, `strict`'s `cargo test --workspace`) and `mpi.sbatch`
the MPI list in CI's dev profile (opt-level 1, line tables only) into `target/opt1` (Helmholtz CHA.20, CHA.18): at
opt-level 0 `check.sbatch root strict` ran out of its four hours.

`correctness.sbatch` (Phase 5S T2) is the correctness job of every structural task: at 2
nodes in `test`, the MPI test list at 2, 4, 8 and 80 ranks, rank-count invariance at 80
against 40, 20 and 10 ranks (`scaling --invariance`), and the `scaling` smoke run; at 4
nodes in `small` also invariance at 160 against 80, 40 and 20, 640 against 80
oversubscribed and the harness at N = 10⁸ (tools/kathleen/README.md, "The correctness
job").

`cargo test --workspace` needs a working MPI runtime, because tetraleaf-octree and
tetraleaf-plan tests initialise MPI; crates without MPI (e.g. `cargo test -p tetraleaf-math`)
test without one. Keep `RUST_MIN_STACK=8388608` on every test invocation of an MPI
crate; some tests need it. Crate CLAUDE.md files add crate-specific checks. Keep clippy
clean without blanket `#[allow]`s.

Weekly jobs: `run-examples` runs `.github/scripts/run-examples.sh 3` (the examples
registered with templated-examples metadata, found through `cargo metadata`, at 3 ranks
only; locally on macOS export `OMPI_MCA_btl_tcp_if_include=lo0` and
`OMPI_MCA_oob_tcp_if_include=lo0` first); `run-dependency-checks`
runs `cargo upgrades` (not `cargo audit`) through `.github/scripts/dependency-check.sh`,
which fails on a lookup error and lists the exact (`=`) pins' upgrades without failing.

## MPI
- MPI is a required dependency of tetraleaf-octree and tetraleaf-plan, also for one-rank runs.
  tetraleaf-math, tetraleaf-ref and tetraleaf-tables stay free of MPI and the octree.
  tetraleaf-node (MPI's shared windows) depends on `mpi` alone.
- Every rank must reach every collective in the same order, including ranks with empty
  input. Never put communication inside a branch only some ranks take.
- Keep MPI initialisation to a single test per test executable: MPI cannot be
  re-initialised after finalisation in one process. Add scenarios to the existing
  MPI-owning test, or move them to `tests/` or `examples/`.
- Doctests that initialise MPI are marked `no_run`.
- CI runs the MPI test executables and the tetraleaf-octree MPI examples at 2 and 4 ranks on
  every pull request (`run-tests-mpi`, correctness only), and the registered examples
  weekly at 3; everything else in CI runs on one rank. For changes to distributed code,
  still run multi-rank by hand (8 ranks and the ignored tests run only by hand, on the
  development Mac and on locust), and always under an external timeout: an assertion on
  one rank leaves the others blocked in a collective. Write a multi-rank test to fail on every
  rank or on none.
- On macOS, plain `mpiexec`/`mpirun -n 2 …` hangs or aborts because Open MPI picks a
  non-loopback interface. Add `--mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0`.
  This is environmental, not a bug to chase.
- On the M6 (since 2026-10-31), Homebrew's hwloc 2.15.0 hangs in its `darwin` backend
  (three core levels: Super, Performance, Efficiency), and with it every `MPI_Init` and
  `lstopo`. Export `HWLOC_COMPONENTS=-darwin` for every MPI run and every `cargo test`
  of an MPI crate; `tools/scaling/run.sh`, `tools/bench/run.sh`, `tools/fmm3d/run.sh` and
  `.github/scripts/run-mpi-tests.sh` set it themselves on macOS when it is unset. hwloc
  then finds no cores, so Open MPI finds no slots: launch with `--host localhost:6
  --map-by slot --bind-to none` (`tools/scaling/run.sh` does), or with
  `PRTE_MCA_rmaps_default_mapping_policy=slot:OVERSUBSCRIBE` (`run-mpi-tests.sh` sets it
  on macOS when unset; the `:oversubscribe` of CI fails here). Oversubscribed and six-slot runs time the same
  (2026-10-31: wall time within the run-order drift, the exchanges +0.5 ms at 6 ranks).
- Register every example that CI should run in the crate's `Cargo.toml` with both an
  `[[example]]` section and `[package.metadata.example.<name>.templated-examples]`
  with `command = "mpirun -n {{NPROCESSES}}"`, as in `tetraleaf-octree/Cargo.toml`.

## Navigating the code
Prefer LSP tools (go-to-definition, find-references, symbols) over `grep`/`find` when
chasing a symbol; they resolve through the real dependency graph. `rlst` 0.12.0 comes
from crates.io, so its sources are in `~/.cargo/registry/src/*/rlst-0.12.0/` (the spikes'
green-kernels alone builds 0.10.2 through the `[patch]` of `spikes/Cargo.toml`); a `../rlst`
checkout on the machine, if any, is an unrelated development tree and may differ. Use
`grep` for what LSP does not index: comments, CI YAML, `Cargo.toml`. Read the
implementation and tests rather than trusting prose when checking how an API behaves.

## Commands
- Test one crate: cargo test -p tetraleaf-<name>
- Regenerate fixtures: see tools/fixtures/README.md
- Benchmark (a Markdown report in bench-results/, ignored by git; tetraleaf-bench/CLAUDE.md):
  `tools/bench/run.sh --backend host,metal --precision f32 --degree 6`; on locust
  `tools/gh200/remote.sh 'tools/bench/run.sh --backend host,cuda --precision f32,f64'`
