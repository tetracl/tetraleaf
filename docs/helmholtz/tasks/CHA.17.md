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
4. **No crate code changes.** If anything fails to build without a code change, stop and ask.

## Tests that prove it
- `shellcheck` and `sh -n` / `bash -n` on every script in `tools/dps31/`.
- Idempotence check: rerun `tools/dps31/setup.sh` after locking `spack.lock` and verify no rebuild
  and clean exit.
- Linker check: verify CubeCL CPU and CUDA test binaries link cleanly with x86_64 Linux's default
  linker (no `CARGO_TARGET_*_RUSTFLAGS` override).
- Isolation check: `tools/dps31/remote.sh tools/dps31/check-root.sh` exits 0 (nothing written to
  NFS home, `/tmp`, `/var/tmp`, or `/dev/shm`).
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

## Pending runs
(filled in step 6)

## Open questions
(none)
