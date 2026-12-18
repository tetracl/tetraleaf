# tools/dps31: the build and test environment on dps31

dps31 (`ssh dps31`, `dps31.math.ucl.ac.uk`, reached through `dps1`) is a UCL Mathematics
workstation: AMD Ryzen Threadripper 3970X (32 Zen 2 cores, 64 threads, AVX2, no AVX-512),
251 GiB RAM, one NVIDIA RTX A4000 (Ampere, sm_86, 16 GB), Ubuntu 22.04.5 LTS. It has no
scheduler and may be shared with other users. `machine.md` has the measured facts.

**Correctness only — never take timings on dps31.** The RTX A4000 runs f64 at about 1/64
of f32, and the machine may be shared (another user's job ran there at load 53). Use it
for f64/f32 CUDA correctness tests (x86 CubeCL CPU-runtime checks until Helmholtz CHA.19
removed the runtime); every timing run stays on locust and Kathleen. It is the per-PR device
check of `/verify` since CHA.19: a branch that changes device code runs the device suite
here (`.claude/skills/verify/SKILL.md`, "Device check").

**Everything lives under `/local/betcke`** (local NVMe, ext4). Nothing goes into
`/home/betcke`, which is an NFS home directory that is nearly full. `env.sh` points
`HOME`, every cache and `TMPDIR` under `/local/betcke`, and `check-root.sh` shows
whether anything escaped. Pre-existing directories under `/local/betcke` (`gridcl`,
`podman`) are never touched.

## Files

| File | Runs on | Does |
| --- | --- | --- |
| `spack.yaml` | dps31 | the spack environment: `openmpi@5 ~fortran`, `openblas threads=none`, `fftw`, `cmake`, `pkgconf`, `cuda@12.6`, and the system gcc 11.4.0 and llvm/libclang 14.0.0 as externals; each spec commented with the crate that needs it |
| `spack.lock` | dps31 | the concretised environment: every hash. Written by `setup.sh --update-lock`, committed |
| `setup.sh` | dps31 | from nothing to a working environment (bash): layout, root marker, spack at the pinned tag, the environment from the lock, rustup and the pinned toolchain, a clone of the repository. Idempotent |
| `env.sh` | dps31 | sourced: moves `HOME` and the caches, activates the environment, sets the Rust, CUDA, libclang, BLAS-thread and stack variables, prints a summary line |
| `sync.sh` | Mac | copies the working tree (uncommitted work included) to `dps31:/local/betcke/fmm/<branch>` |
| `remote.sh` | Mac | runs a command in that copy on dps31, inside `env.sh` |
| `check-root.sh` | dps31 | lists what was written into the NFS home directory (depth 3) or `/tmp`, `/var/tmp`, `/dev/shm` since the setup |
| `machine.md` | | the machine's facts, measured, and the versions the environment resolved to |

The scripts are POSIX `sh`, apart from `setup.sh` (bash).

## Pins

| What | Pin | Where |
| --- | --- | --- |
| spack | v1.2.2 (`3e19345b`) | `setup.sh` |
| package repository | spack/spack-packages `d4f7c711` (`releases/v2026.06`, tag v2026.06.0) | `setup.sh`, `spack.yaml` (`repos:`), checked to agree |
| every package | hashes | `spack.lock` |
| Rust | toolchain of root `rust-toolchain.toml` (1.99.0) with rustfmt and clippy, through rustup | root `rust-toolchain.toml` (Helmholtz CHA.15), read by `env.sh` (`TETRALEAF_DPS31_RUST`, exported as `RUSTUP_TOOLCHAIN`) |
| target | `zen2` (gcc 11.4.0 has `-march=znver2`) | `spack.yaml` |
| CUDA | 12.6 (`CUDARC_CUDA_VERSION=12060`), matching locust | `spack.yaml`, `env.sh` |

`env.sh` refuses to load without the root `rust-toolchain.toml`, so source it in the
repository root (scripts that source it from elsewhere pass `TETRALEAF_REPO_ROOT`). To
bump the Rust toolchain, edit `rust-toolchain.toml` (root `CLAUDE.md`, "Build
environment") and rerun `setup.sh`.

## The linker

Unlike locust (`tools/gh200/env.sh`), `env.sh` sets no `CARGO_TARGET_*_RUSTFLAGS` linker
override. On x86_64 Linux, `rustc` already links with its bundled `rust-lld` by default
(since 1.90), which resolves CubeCL's LLVM archives (`tracel-llvm-bundler` and
`pliron-llvm`) regardless of command-line order. Locust's explicit `rust-lld` override is
an aarch64 Linux fix only.

## Layout under /local/betcke

| Path | Holds |
| --- | --- |
| `spack/` | spack at v1.2.2 (`SPACK_ROOT`) |
| `spack-config/` | spack's user scope (`SPACK_USER_CONFIG_PATH`): `config.yaml` (install tree, stage, source cache, 32 build jobs) and `repos.yaml` (the package repository pin), written by `setup.sh` |
| `spack-cache/` | `SPACK_USER_CACHE_PATH`: the package repository clone, clingo's bootstrap, misc caches |
| `spack-install/` | `config:install_tree` |
| `spack-stage/` | `config:build_stage` |
| `spack-sources/` | `config:source_cache`: every downloaded tarball |
| `envs/fmm-dps31/` | the environment (`spack.yaml`, `spack.lock`), its view in `.spack-env/view` |
| `rust/cargo/`, `rust/rustup/` | `CARGO_HOME`, `RUSTUP_HOME` |
| `home/` | the stand-in `HOME` |
| `cache/`, `share/`, `config/`, `state/` | `XDG_CACHE_HOME`, `XDG_DATA_HOME`, `XDG_CONFIG_HOME`, `XDG_STATE_HOME` |
| `tmp/` | `TMPDIR` (cargo, rustc, nvcc, spack, Open MPI's session directories) |
| `nv/` | `CUDA_CACHE_PATH` (the driver's PTX JIT cache) |
| `fmm/repo/` | a clone of https://github.com/tetracl/tetraleaf (read-only; dps31 never pushes) |
| `fmm/<branch>/` | the trees `sync.sh` copies, each with its own `target/` |
| `logs/` | setup and long-run logs |
| `.root-marker` | the time of the first setup, for `check-root.sh` |

## One-time setup

From the development Mac, outside the sandbox (`ssh` reads `~/.ssh`):

```sh
tools/dps31/sync.sh                     # the tree, with tools/dps31, to dps31
ssh dps31 'cd /local/betcke/fmm/<branch> && mkdir -p /local/betcke/logs && { setsid nohup
    timeout 5h tools/dps31/setup.sh > /local/betcke/logs/setup.log 2>&1 < /dev/null & }'
ssh dps31 'tail -n 20 /local/betcke/logs/setup.log'   # until "=== …: done"
```

## Daily loop

On the development Mac, outside the sandbox:

```sh
tools/dps31/sync.sh
tools/dps31/remote.sh 'uptime; nvidia-smi'
tools/dps31/remote.sh cargo clippy --workspace --all-targets -- -D warnings
tools/dps31/remote.sh 'cargo test -p tetraleaf-kernels --release --features cuda -- --include-ignored --show-output'
tools/dps31/remote.sh 'RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release'
tools/dps31/remote.sh 'RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release -- --ignored'
```

`remote.sh` runs `cd /local/betcke/fmm/<branch> && . tools/dps31/env.sh && <command>`
over `ssh`. Work is synced, never committed on dps31; commits and pushes happen on the
development Mac.

Long runs: check `uptime` and `nvidia-smi` first, then launch under `timeout`, detached
(`setsid nohup … &`), with output in `/local/betcke/logs/`.

## MPI at n ranks

Open MPI 5 comes from the spack environment; on Linux `mpirun` needs no macOS loopback
flags. The CI MPI test list at 2 and 4 ranks:

```sh
tools/dps31/remote.sh 'CARGO_PROFILE_DEV_OPT_LEVEL=1 CARGO_TARGET_DIR=target/opt1 .github/scripts/run-mpi-tests.sh build target/mpi-list'
tools/dps31/remote.sh 'CARGO_PROFILE_DEV_OPT_LEVEL=1 CARGO_TARGET_DIR=target/opt1 .github/scripts/run-mpi-tests.sh run target/mpi-list 2 4'
```

Every MPI-initialising test executable leaves a 16 MiB `sm_segment.*` file in `$TMPDIR`;
delete `/local/betcke/tmp/sm_segment.*` occasionally.

## Etiquette

dps31 may be shared with other users:
- check `uptime` and `nvidia-smi` before heavy builds or CUDA test runs;
- never take timings on dps31 (neither host nor GPU);
- run long jobs under `timeout`, and leave no stray processes behind (`nvidia-smi`,
  `ps -u $USER`).

## Recreating or changing the environment

From the lock into a fresh prefix:

```sh
TETRALEAF_DPS31_ROOT=/local/betcke/<other> TETRALEAF_DPS31_SOURCE_CACHE=/local/betcke/spack-sources \
    tools/dps31/setup.sh
```

To change `spack.yaml`: edit it, run `tools/dps31/setup.sh --update-lock` on dps31, copy
`/local/betcke/envs/fmm-dps31/spack.lock` back to `tools/dps31/spack.lock`, and commit
both together.

## Checking the root

```sh
tools/dps31/remote.sh tools/dps31/check-root.sh
```

lists every path under the real NFS home (from `getent passwd`, to depth 3 so it does
not crawl large existing NFS trees) newer than `/local/betcke/.root-marker`, and what
the user owns in `/tmp`, `/var/tmp` and `/dev/shm` newer than it. Expected: nothing, or
what an interactive login writes itself (`.bash_history`, `.ssh`).

## Removing everything

Stop any running job first (`ps -u $USER`), then remove only the tetraleaf directories
(leaving pre-existing `/local/betcke/gridcl` and `/local/betcke/podman` intact):

```sh
rm -rf /local/betcke/{spack,spack-config,spack-cache,spack-install,spack-stage,spack-sources} \
       /local/betcke/{envs,rust,home,cache,share,config,state,tmp,nv,fmm,logs} \
       /local/betcke/.root-marker
```

Nothing else on the machine was changed: no system packages, no files in the NFS home
directory, no `sudo`.
