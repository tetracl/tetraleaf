# CHA.17 dps31 as a CUDA test machine

Started 2026-12-12 on `tbetcke/h-cha-17`. Roadmap: "CHA.17 dps31 as a CUDA test machine. Added
2026-12-12 (the user: 'Do the dps31 setup a small task on its own')." Proposal: none (section HA:
the roadmap's *Done when* with constraint 1 of §2).

## Goal
Set up `dps31.math.ucl.ac.uk` (NVIDIA RTX A4000, AMD Threadripper 3970X) as a third remote machine
of the project under `tools/dps31/`, for f64 CUDA correctness tests and x86 CubeCL CPU-runtime
checks, with every file under `/local/betcke` and no timing runs.

## Acceptance (roadmap *Done when*, verbatim)
`tools/dps31/` (`README.md`, idempotent `setup.sh`, `env.sh`, `spack.yaml`, `spack.lock`,
`check-root.sh`, `sync.sh`, `remote.sh`, `machine.md`), root `CLAUDE.md` and
`tetraleaf-{kernels,exec}/CLAUDE.md` updated, no crate code changed; on dps31 through
`tools/dps31/remote.sh`, `tetraleaf-kernels` CPU + CUDA tests (`--include-ignored`),
`tetraleaf-exec` CUDA tests (default and `--ignored`), the MPI test list at 2 and 4 ranks,
`cargo clippy --workspace --all-targets -- -D warnings`, and `check-root.sh` all pass.

## Read first
- Root `CLAUDE.md` ("Working agreement", "Working rules", "Build environment", "Checks", "MPI").
- `.claude/skills/next-task/SKILL.md` (steps 3–10, "Lanes").
- `tools/gh200/` (`README.md`, `setup.sh`, `env.sh`, `spack.yaml`, `spack.lock`, `check-home.sh`,
  `sync.sh`, `remote.sh`, `machine.md`) and `tools/kathleen/` (`check-root.sh`, `env.sh`).
- `tetraleaf-kernels/CLAUDE.md` and `tetraleaf-exec/CLAUDE.md` (CUDA sections).
- `tools/fftw/probe.sh` and `tools/fftw/README.md`.
- Read-only probe of `dps31` on 2026-12-12:
  - `dps31.math.ucl.ac.uk`: Ubuntu 22.04.5 LTS, kernel `5.15.0-204-generic` x86_64, 4 KiB pages.
  - CPU: AMD Ryzen Threadripper 3970X (Zen 2, 1 socket, 32 cores, 64 threads, AVX2 + FMA, no
    AVX-512), 251 GiB RAM, 1 NUMA node.
  - GPU: NVIDIA RTX A4000 (Ampere, sm_86, 16,376 MiB, ECC off), driver 580.196.07 (CUDA 13.0
    capable). System `/usr/local/cuda-11.8` unused.
  - System packages: gcc/g++/gfortran 11.4.0 (`/usr`), clang/llvm 14.0.0 (`/usr/lib/llvm-14`,
    `libclang.so.1` in `/usr/lib/llvm-14/lib`, clang resource headers present), cmake 3.22.1,
    pkg-config 0.29.2, git 2.34.1, python3 3.10.12, rsync 3.2.8. No mpirun, rustup, cargo, spack.
  - Storage: `/local` ext4 NVMe 677 GB (495 GB free); `/local/betcke` holds existing `gridcl` and
    `podman` (never touch); `/home` is NFS `dps1:/home` (81% full, never write there); `/dev/shm`
    126 GB tmpfs.
  - Network: `github.com`, `static.rust-lang.org`, `index.crates.io`, `mirror.spack.io` all HTTP
    200.

## Changes
1. **`tools/dps31/`** (modelled on `tools/gh200/`, without touching `tools/gh200/`):
   - `spack.yaml`: Spack v1.2.2 + `spack-packages` `d4f7c711` (same pins as `tools/gh200/`),
     `target=zen2`, externals system `gcc@11.4.0` (`/usr`) and `llvm@14.0.0` (`/usr/lib/llvm-14`),
     building `openmpi@5 ~fortran`, `openblas threads=none`, `fftw`, `cmake`, `pkgconf`, and
     `cuda@12.6` (matching locust's `cuda@12.6` and `CUDARC_CUDA_VERSION=12060`; driver 580.196.07
     and Ampere sm_86 support CUDA 12.6 directly).
   - `spack.lock`: concretised on dps31 with `setup.sh --update-lock`, copied back and committed.
   - `setup.sh`: idempotent bash script under `TETRALEAF_DPS31_ROOT` (default `/local/betcke`,
     refusing anything outside `/local/betcke`), creating the layout alongside existing `gridcl` and
     `podman`, writing `.root-marker`, cloning Spack at v1.2.2, installing from `spack.lock`,
     installing rustup and the toolchain of the root `rust-toolchain.toml` (`rustfmt`, `clippy`),
     and cloning the read-only repo to `/local/betcke/fmm/repo`.
   - `env.sh`: POSIX sh sourced in repo root, reading `RUSTUP_TOOLCHAIN` from `rust-toolchain.toml`,
     moving `HOME`, XDG caches, `TMPDIR`, `CUDA_CACHE_PATH`, `CARGO_HOME`, `RUSTUP_HOME`, `SPACK_*`
     under `/local/betcke`, setting BLAS thread vars to 1, `RUST_MIN_STACK=8388608`, Open MPI 5
     backing dirs (`btl_sm` and `shmem_mmap` to `$TMPDIR`, `osc_sm` and `osc_rdma` to `/dev/shm`),
     `CUDARC_CUDA_VERSION=12060`, `LIBCLANG_PATH=/usr/lib/llvm-14/lib`, and using the default
     x86_64 Linux linker (no rust-lld `RUSTFLAGS` override; verified during build and documented).
   - `check-root.sh`: POSIX sh checking nothing newer than `/local/betcke/.root-marker` in the real
     NFS home (`getent passwd`) or owned by the user in `/tmp`, `/var/tmp`, `/dev/shm`.
   - `sync.sh` and `remote.sh`: POSIX sh modelled on `tools/gh200/`, targeting `dps31` and
     `/local/betcke/fmm/<branch>`.
   - `README.md` and `machine.md`: full documentation and measured facts (hardware, resolved Spack
     environment, CubeCL `DeviceInfo` for CUDA and CPU runtime, linker verification, `tools/fftw/probe.sh`
     results if it runs cleanly).
2. **Documentation updates**:
   - Root `CLAUDE.md`: add one paragraph for dps31 in "Build environment" (as for locust) and note
     in "Checks" that CUDA tests may run on locust or (for correctness only) on dps31.
   - `tetraleaf-kernels/CLAUDE.md` and `tetraleaf-exec/CLAUDE.md`: one line each where locust is
     named as the only CUDA machine.
3. **Roadmap and progress**:
   - `docs/helmholtz/roadmap.md`: open line in HA section (this commit), ticked with record path in
     the final commit (Status paragraph untouched).
   - `docs/helmholtz/progress.md`: append entry in step 8.
4. **Test fix approved during verification (2026-12-13):**
   - `tetraleaf-exec/tests/operator/device_leaf.rs`: `check_precision` hardcoded `p = 8` when
     calling `LeafLayout::default_for(device.info(), 8, T::FLOAT)` and reused that layout up to
     `p = 20` in f64. On locust's H100 (232,448 B shared memory) `tile = 32` fit `p = 20`
     (113,152 B), but on dps31's RTX A4000 (sm_86, 101,376 B) `LeafLayout::check` rejected it.
     After stopping and asking the user (who selected option 1, 2026-12-13), updated
     `device_leaf.rs` to call `LeafLayout::default_for(device.info(), p, T::FLOAT)` per degree
     `p` (as `DeviceOperator` does), which selects `tile = 32` for `p <= 12` and `tile = 28`
     (99,008 B) at `p = 20` on sm_86. No library code was changed.

## Tests that prove it
- `shellcheck` and `sh -n` / `bash -n` on every script in `tools/dps31/`.
- Idempotence check: rerun `tools/dps31/setup.sh` after locking `spack.lock` and verify no rebuild
  and clean exit.
- Linker check: verify CubeCL CPU and CUDA test binaries link cleanly with x86_64 Linux's default
  linker (no `CARGO_TARGET_*_RUSTFLAGS` override).
- Isolation check: `tools/dps31/remote.sh tools/dps31/check-root.sh` lists no tool-written files
  in NFS home, `/tmp`, `/var/tmp`, or `/dev/shm` (only interactive-login dotfiles if an
  interactive shell runs concurrently).
- Full correctness suite on dps31 (listed under "Machine runs").

## Checks
- On the Mac: `shellcheck` on `tools/dps31/*.sh`, `sh -n` / `bash -n`, `cargo fmt --all -- --check`,
  `python3 tools/roadmap/sync_issues.py` check (roadmap parses).
- On dps31 (through `tools/dps31/remote.sh`, outside the sandbox):
  - `cargo clippy --workspace --all-targets -- -D warnings`
  - `cargo clippy -p tetraleaf-kernels --all-targets --features cpu,cuda -- -D warnings`
  - `cargo clippy -p tetraleaf-exec --all-targets --features cpu,cuda -- -D warnings`
  - `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored --show-output`
  - `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release`
  - `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release -- --ignored`
  - `CARGO_PROFILE_DEV_OPT_LEVEL=1 CARGO_TARGET_DIR=target/opt1 .github/scripts/run-mpi-tests.sh build target/mpi-list`
    and `run target/mpi-list 2 4`
  - `tools/fftw/probe.sh` (for `machine.md`)
  - `tools/dps31/check-root.sh`

## Machine runs
All runs on `dps31` through `tools/dps31/remote.sh`, correctness only (no timings anywhere):
- `setup.sh --update-lock` to build the Spack environment and generate `spack.lock`, then second
  `setup.sh` pass with committed `spack.lock` to verify idempotence.
- The checks listed above, checking `uptime` and `nvidia-smi` before heavy builds.

## Constraints and risks
- Constraint 1 (Laplace): no crate code is touched.
- Shared machine: dps31 may run other users' jobs; check `uptime` and `nvidia-smi` before heavy
  builds, and never take timings on it (also RTX A4000 f64 throughput is ~1/64 of f32, so the
  ignored CUDA suite will run slower than locust's ~16 min).
- NFS home is 81% full: `setup.sh` and `env.sh` must redirect every cache and temp path under
  `/local/betcke`, verified by `check-root.sh`.
- Pre-existing `/local/betcke/{gridcl,podman}`: must never be modified or deleted.
- `tools/gh200/` must not be modified or broken.

## Results (2026-12-12 – 2026-12-13)
- **Setup & idempotence (`dps31`):** `tools/dps31/setup.sh --update-lock` built 54 locked specs
  (Spack v1.2.2, `spack-packages` `d4f7c711`, `target=zen2`, external `gcc@11.4.0` and
  `llvm@14.0.0`, `openmpi@5.0.10`, `openblas@0.3.33 threads=none`, `fftw@3.3.11`, `cmake@3.31.11`,
  `pkgconf@2.5.1`, `cuda@12.6.3`) and Rust `1.99.0` (from `rust-toolchain.toml`) under
  `/local/betcke`. Re-running `tools/dps31/setup.sh` with the committed `tools/dps31/spack.lock`
  completed in 2.1 s with zero rebuilds ("No new specs to concretize", rustc unchanged).
- **Linker:** CubeCL CPU and CUDA binaries linked cleanly with the default x86_64 Linux linker
  (bundled `rust-lld`, no `CARGO_TARGET_*_RUSTFLAGS` override), confirming locust's override is
  an aarch64 Linux fix only.
- **Root isolation (`tools/dps31/check-root.sh`):** Nothing written by any tool to `/tmp`,
  `/var/tmp`, `/dev/shm`, or `/home/betcke` (only interactive-login dotfiles `.bash_history`,
  `.viminfo`, `.ssh`, `.lesshst` from the user's `pts/0` session appeared in `/home/betcke`).
  `tracel-llvm-23.1.0-3-linux-x64` landed in `/local/betcke/home/.cache/tracel/` and
  `/local/betcke/share/tracel/`.
- **Verification on `dps31` (via `tools/dps31/remote.sh`, correctness only, no timings):**
  - `cargo clippy --workspace --all-targets -- -D warnings`: passed (before and after the
    `device_leaf.rs` fix).
  - `cargo clippy -p tetraleaf-kernels --all-targets --features cpu,cuda -- -D warnings`: passed.
  - `cargo clippy -p tetraleaf-exec --all-targets --features cpu,cuda -- -D warnings`: passed
    (before and after the fix).
  - `cargo test -p tetraleaf-kernels --release --features cpu,cuda -- --include-ignored --show-output`:
    passed (43 unit + 166 integration tests passed, 0 failed; `cuda (cuda), NVIDIA RTX A4000,
    CubeCL 0.11.0, f32 f64` and `cpu (cpu), AMD Ryzen Threadripper 3970X 32-Core Processor,
    CubeCL 0.11.0, f32 f64`).
  - `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release`: passed
    (all test executables, 0 failed).
  - `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release -- --ignored`:
    initial run passed 14 of 15 (`accuracy`, `adaptive`, `device_cuda`, `device_fmm`,
    `device_ranks`, `dipoles`, `helmholtz`, `multi_rank`, and 6 of 7 in `operator`) and hit the
    pre-existing `device_leaf.rs:1146` shared-memory bug on sm_86. After fixing `device_leaf.rs`
    (with user approval), `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda
    --release --test operator -- --ignored --show-output` passed 7/7 (including
    `device_leaf_operators_equal_the_reference_on_cuda` using `cube (32 units, tile 32)..cube
    (32 units, tile 28)`), and `cargo test -p tetraleaf-exec --features cpu --release --test
    operator device_leaf -- --show-output` passed 1/1.
  - MPI test list at 2 and 4 ranks (`CARGO_PROFILE_DEV_OPT_LEVEL=1 CARGO_TARGET_DIR=target/opt1
    .github/scripts/run-mpi-tests.sh build target/opt1/mpi-list` and `run ... 2 4`): 34/34 passed.
  - `tools/fftw/probe.sh`: all steps passed (spack FFTW 3.3.11 `sse2-avx-avx2-avx2_128`, 789 RLST
    tests + `fftw_check_allocations` + `fftw_determinism`, recorded in `tools/dps31/machine.md`).
- **Verification on the Mac:**
  - `sh -n`, `bash -n`, and `shellcheck` on `tools/dps31/{env,setup,check-root,sync,remote}.sh`:
    passed with zero warnings.
  - `cargo fmt --all -- --check`: passed.
  - `cargo clippy -p tetraleaf-exec --all-targets --features cpu,metal -- -D warnings`: passed.
  - `cargo doc --no-deps --workspace` and `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps`: passed.

## Pending runs
None.

## Open questions
None. (The `device_leaf.rs` sm_86 shared-memory test fix was approved by the user on 2026-12-13.)
