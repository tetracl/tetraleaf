# dps31: machine facts

Measured on 2026-12-12 (Helmholtz CHA.17), with the commands in the last column.

**Correctness only:** the RTX A4000 runs f64 at about 1/64 of f32, and the machine may
be shared with other users. Never take timings on dps31.

## Hardware and system

| Item | Value | Command |
| --- | --- | --- |
| Host | `dps31.math.ucl.ac.uk`, interactive workstation (reached via `dps1`), no scheduler | `hostname -f` |
| OS | Ubuntu 22.04.5 LTS (Jammy Jellyfish), kernel `5.15.0-204-generic` x86_64 | `cat /etc/os-release`, `uname -r` |
| Page size | 4096 bytes (4 KiB) | `getconf PAGESIZE` |
| CPU | AMD Ryzen Threadripper 3970X 32-Core Processor (Zen 2), 1 socket, 32 cores, 64 threads (2 threads/core), 2200–3700 MHz; flags include `sse2 avx avx2 fma` (no AVX-512) | `lscpu` |
| Caches | L1d 1 MiB (32 × 32 KiB), L1i 1 MiB (32 × 32 KiB), L2 16 MiB (32 × 512 KiB), L3 128 MiB (8 × 16 MiB) | `lscpu` |
| NUMA | 1 node (CPUs 0–63) | `lscpu` |
| Host memory | 251 GiB RAM, 31 GiB swap; `/dev/shm` 126 GiB tmpfs | `free -g`, `df -Th /dev/shm` |
| GPU | NVIDIA RTX A4000, Ampere, compute capability 8.6, 16376 MiB (16 GB), max SM clock 2100 MHz, max memory clock 7001 MHz, power limit 140 W, ECC disabled | `nvidia-smi -q`, `nvidia-smi --query-gpu=name,compute_cap,memory.total,clocks.max.sm,clocks.max.mem,power.limit,ecc.mode.current,driver_version --format=csv` |
| Driver | 580.196.07 (CUDA 13.0 capable) | `nvidia-smi` |
| CUDA toolkit (system, unused) | `/usr/local/cuda-11.8` (`nvcc` not on `PATH`) | `ls -ld /usr/local/cuda*` |
| System packages (apt) | gcc, g++ and gfortran 11.4.0, clang-14 / llvm-14 14.0.0 (`/usr/lib/llvm-14`, `libclang.so.1`), libopenblas-dev 0.3.20, libfftw3-dev 3.3.8, cmake 3.22.1, pkg-config 0.29.2, git 2.34.1, python3 3.10.12, rsync 3.2.8 | `dpkg -l …` |
| Tools | no mpirun, no Rust, no spack before CHA.17 | `command -v …` |
| Storage | `/local` ext4 NVMe 677 GB (482 GB free after setup; 495 GB before); `/home` NFS `dps1:/home` 1.8 TB, 81% used, not to be used | `df -Th /local /home` |
| Network | github.com, static.rust-lang.org, index.crates.io, mirror.spack.io reachable (HTTP 200) | `curl -sI` |

## What the environment resolved to

From `spack.lock` (54 specs) and `rustup`, all under `/local/betcke`:

| Component | Version | Note |
| --- | --- | --- |
| spack | 1.2.2 (`3e19345b`) | packages at spack-packages `d4f7c711` (matches `tools/gh200/`) |
| target | `linux-ubuntu22.04-zen2` | |
| compiler | gcc 11.4.0 (external, `/usr`) | C, C++, Fortran |
| libclang | llvm 14.0.0 (external, `/usr/lib/llvm-14`, `+clang`) | `LIBCLANG_PATH=/usr/lib/llvm-14/lib` |
| MPI | openmpi 5.0.10 `~fortran`, with pmix 6.1.0, prrte 4.1.0, hwloc 2.13.0, libevent 2.1.12 | openssh 10.3p1 built for the default `+rsh` |
| BLAS/LAPACK | openblas 0.3.33 `threads=none` | |
| FFTW | fftw 3.3.11 | |
| build tools | cmake 3.31.11, pkgconf 2.5.1 | |
| CUDA | cuda 12.6.3 (`nvcc` 12.6, V12.6.85) | `CUDARC_CUDA_VERSION=12060`, matching locust |
| Rust | toolchain of root `rust-toolchain.toml` (1.99.0, `b940084d7 2026-09-28`), rustfmt, clippy; rustup 1.29.3 | default x86_64 Linux linker (`rust-lld`) |

Disk use after the first setup: `spack-install` 7.7 GB, `spack-sources` 4.5 GB (CUDA's
runfile most of it), `rust` 637 MB, `spack-cache` 199 MB, `fmm` 108 MB (before builds).

First setup wall times on 2026-12-12 (node idle, load 0.04; setup timings only, not benchmarks):

| Step | Wall time |
| --- | --- |
| `spack concretize --fresh` (clingo bootstrap included) | 25 s |
| `spack install`, 54 specs (51 built; gcc, glibc and llvm external) | 16 min 25 s (CUDA 12.6.3: 4 min 20 s; gettext: 4 min 56 s; fftw: 3 min 15 s; openblas: 3 min 07 s; openmpi: 2 min 21 s) |
| rustup and the 1.99.0 toolchain | 9 s |
| `setup.sh` again, with the lock (nothing to do) | 2.1 s |

## Observed while building and testing (CHA.17)

- Default x86_64 Linux linker: CubeCL's CPU runtime and CUDA test binaries linked cleanly
  without any `CARGO_TARGET_*_RUSTFLAGS` override, confirming locust's `rust-lld` flag is
  an aarch64 Linux fix only.
- The `tracel-llvm` bundle (`tracel-llvm-23.1.0-3-linux-x64.tar.xz`, 45 MB) downloaded
  into `/local/betcke/home/.cache/tracel/` and installed into
  `/local/betcke/share/tracel/tracel-llvm-23.1.0-3/`, leaving `/home/betcke` untouched.
- `cudarc` resolved CUDA 12.6 (`feature="cuda-12060"`, `CUDA_MAJOR_VERSION=12`,
  `CUDA_MINOR_VERSION=6` in its build-script output), with `nvcc` 12.6 on `PATH` and
  `CUDARC_CUDA_VERSION=12060`.
- CubeCL `DeviceInfo`:
  - CUDA: `cuda (cuda), NVIDIA RTX A4000, CubeCL 0.11.0, f32 f64`; shared memory
    101,376 bytes per cube (Ampere sm_86 limit; H100 has 232,448 bytes), which caps
    `LeafLayout::default_for` to tile 28 at p = 20 in f64 (99,008 B ≤ 101,376 B;
    tile 32 needs 113,152 B).
  - CPU runtime: `cpu (cpu), AMD Ryzen Threadripper 3970X 32-Core Processor, CubeCL 0.11.0, f32 f64`

## FFTW (probe)

Measured on 2026-12-12 with `tools/dps31/remote.sh 'tools/fftw/probe.sh'` inside `env.sh`.

| Item | Value |
| --- | --- |
| FFTW | spack's fftw 3.3.11 (`/local/betcke/spack-install/linux-zen2/fftw-3.3.11-afz7pyk…/lib`) |
| `pkg-config --modversion fftw3 fftw3f` | 3.3.11, 3.3.11 (through the view's `PKG_CONFIG_PATH`) |
| version strings (`fftw_version`, `fftwf_version`) | `fftw-3.3.11-sse2-avx-avx2-avx2_128`, `fftw-3.3.11-sse2-avx-avx2-avx2_128`: both precisions with AVX2 |
| `rlst::fftw::version()` | `fftw-3.3.11-sse2-avx-avx2-avx2_128` |
| loaded at run time | `libfftw3.so.3` and `libfftw3f.so.3` from the spack view (`LD_LIBRARY_PATH` of `env.sh`), not Ubuntu's 3.3.8 (`ldd`) |
| RLST 0.12.0's `cargo test --locked --features fftw_system` | passed: 789 tests, 0 failed in 7 harness runs; `fftw_check_allocations` 10 checks ok; `fftw_determinism` 10 scenarios, 0 failed |

A build outside `env.sh` would find Ubuntu's `libfftw3-dev` 3.3.8 through the system
pkg-config: always build with the environment active.
