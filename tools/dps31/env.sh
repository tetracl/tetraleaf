# tools/dps31/env.sh: the build and run environment on dps31 (Helmholtz CHA.17).
#
# Source it, from bash or a POSIX sh, in the repository root on dps31:
#
#     . tools/dps31/env.sh
#
# It points every tool that would write into the NFS home directory at /local/betcke,
# HOME included, activates the spack environment (tools/dps31/spack.yaml), puts the
# pinned Rust toolchain, the view and the CUDA toolkit on the paths, sets every BLAS
# thread variable to 1 and RUST_MIN_STACK, and prints a one-line summary on stderr.
# Sourcing it twice is harmless.
#
# TETRALEAF_DPS31_ROOT moves everything to another directory under /local/betcke
# (setup.sh uses that to rebuild into a second prefix). setup.sh sources this file with
# TETRALEAF_DPS31_SETUP=1, which sets the variables only: no activation, no summary.

# --- Pins -----------------------------------------------------------------------
# The Rust toolchain, through rustup: the channel of the repository's rust-toolchain.toml,
# the one pin of CI, Kathleen, locust, dps31 and the development Mac (Helmholtz CHA.15).
# It is read from the repository root, where this file is sourced (setup.sh passes
# TETRALEAF_REPO_ROOT); a missing file or channel is an error, with no fallback version.
_tetraleaf_toolchain="${TETRALEAF_REPO_ROOT:-.}/rust-toolchain.toml"
TETRALEAF_DPS31_RUST=$(sed -n 's/^channel *= *"\([^"]*\)".*/\1/p' "$_tetraleaf_toolchain" 2>/dev/null)
if [ -z "$TETRALEAF_DPS31_RUST" ]; then
    printf 'tetraleaf-dps31: no channel in %s; source this file in the repository root\n' \
        "$_tetraleaf_toolchain" >&2
    unset _tetraleaf_toolchain
    return 1
fi
unset _tetraleaf_toolchain

# --- Layout ---------------------------------------------------------------------
TETRALEAF_DPS31_ROOT=${TETRALEAF_DPS31_ROOT:-/local/betcke}
TETRALEAF_DPS31_ENV=$TETRALEAF_DPS31_ROOT/envs/fmm-dps31
TETRALEAF_DPS31_VIEW=$TETRALEAF_DPS31_ENV/.spack-env/view
export TETRALEAF_DPS31_ROOT TETRALEAF_DPS31_ENV TETRALEAF_DPS31_VIEW TETRALEAF_DPS31_RUST

# A stand-in HOME on local NVMe, so that what resolves its paths from HOME alone (the
# tracel-llvm bundle's download cache, $HOME/.cache/tracel; git; pip; the shells) stays
# off the NFS home directory.
export HOME="$TETRALEAF_DPS31_ROOT/home"
export XDG_CACHE_HOME="$TETRALEAF_DPS31_ROOT/cache"
# The tracel-llvm bundle installs into $XDG_DATA_HOME/tracel (dirs::data_local_dir).
export XDG_DATA_HOME="$TETRALEAF_DPS31_ROOT/share"
export XDG_CONFIG_HOME="$TETRALEAF_DPS31_ROOT/config"
export XDG_STATE_HOME="$TETRALEAF_DPS31_ROOT/state"
# Temporary files: cargo, rustc, nvcc, spack, Open MPI's session directories.
export TMPDIR="$TETRALEAF_DPS31_ROOT/tmp"
# The CUDA driver's PTX JIT cache (default ~/.nv/ComputeCache).
export CUDA_CACHE_PATH="$TETRALEAF_DPS31_ROOT/nv"
export CARGO_HOME="$TETRALEAF_DPS31_ROOT/rust/cargo"
export RUSTUP_HOME="$TETRALEAF_DPS31_ROOT/rust/rustup"
export RUSTUP_TOOLCHAIN="$TETRALEAF_DPS31_RUST"
export SPACK_ROOT="$TETRALEAF_DPS31_ROOT/spack"
export SPACK_USER_CONFIG_PATH="$TETRALEAF_DPS31_ROOT/spack-config"
export SPACK_USER_CACHE_PATH="$TETRALEAF_DPS31_ROOT/spack-cache"
export PIP_CACHE_DIR="$XDG_CACHE_HOME/pip"

# Every BLAS (and OpenMP) thread variable to 1.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export GOTO_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
# Some tests of the MPI crates need it (root CLAUDE.md, "Checks").
export RUST_MIN_STACK=8388608

# Open MPI 5's shared-memory backing files, /dev/shm by default. The transport's and
# shmem's go to TMPDIR (local NVMe): every MPI-initialising test executable runs as a
# singleton and leaves a 16 MiB `sm_segment.*` file behind. The one-sided windows'
# (osc sm and rdma: tetraleaf-node's shared windows) stay in /dev/shm (Helmholtz CH8.0d);
# MPI_Win_free removes them, and check-root.sh lists anything left behind in /dev/shm.
export OMPI_MCA_btl_sm_backing_directory="$TMPDIR"
export OMPI_MCA_osc_sm_backing_directory=/dev/shm
export OMPI_MCA_osc_rdma_backing_directory=/dev/shm
export OMPI_MCA_shmem_mmap_backing_file_base_dir="$TMPDIR"

# Linker: no RUSTFLAGS override here. On x86_64 Linux rustc already links with its
# bundled rust-lld by default (since 1.90), so CubeCL's LLVM archives link without
# order sensitivity; locust's CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_RUSTFLAGS is an
# aarch64 Linux fix only (tools/gh200/README.md, "The linker").

# Prepends a directory to a colon-separated variable, once.
_tetraleaf_dps31_prepend() {
    _tetraleaf_old=
    eval "_tetraleaf_old=\${$1:-}"
    case ":$_tetraleaf_old:" in
    *":$2:"*) ;;
    *) eval "export $1=\"$2\${_tetraleaf_old:+:\$_tetraleaf_old}\"" ;;
    esac
    unset _tetraleaf_old
}

_tetraleaf_dps31_prepend PATH "$SPACK_ROOT/bin"
_tetraleaf_dps31_prepend PATH "$CARGO_HOME/bin"

if [ "${TETRALEAF_DPS31_SETUP:-0}" != 1 ]; then
    if [ -f "$TETRALEAF_DPS31_ENV/spack.lock" ] && [ -x "$SPACK_ROOT/bin/spack" ]; then
        # The activation puts the view's bin on PATH and sets CUDA_HOME (the cuda
        # package's run environment).
        eval "$("$SPACK_ROOT/bin/spack" env activate --sh -d "$TETRALEAF_DPS31_ENV")"
        # Spack's activation does not add library and pkg-config directories; do it here.
        _tetraleaf_dps31_prepend PATH "$TETRALEAF_DPS31_VIEW/bin"
        _tetraleaf_dps31_prepend LD_LIBRARY_PATH "$TETRALEAF_DPS31_VIEW/lib64"
        _tetraleaf_dps31_prepend LD_LIBRARY_PATH "$TETRALEAF_DPS31_VIEW/lib"
        _tetraleaf_dps31_prepend PKG_CONFIG_PATH "$TETRALEAF_DPS31_VIEW/share/pkgconfig"
        _tetraleaf_dps31_prepend PKG_CONFIG_PATH "$TETRALEAF_DPS31_VIEW/lib64/pkgconfig"
        _tetraleaf_dps31_prepend PKG_CONFIG_PATH "$TETRALEAF_DPS31_VIEW/lib/pkgconfig"
        _tetraleaf_dps31_prepend CMAKE_PREFIX_PATH "$TETRALEAF_DPS31_VIEW"
        # cudarc's build script reads the toolkit version from `nvcc --version` and,
        # without nvcc, silently assumes CUDA 13.4. nvcc is on PATH through the view;
        # CUDARC_CUDA_VERSION states the version as well (it takes precedence).
        export CUDA_HOME="${CUDA_HOME:-$TETRALEAF_DPS31_VIEW}"
        export CUDA_PATH="$CUDA_HOME"
        export CUDARC_CUDA_VERSION=12060
        # bindgen's libclang: the system clang/llvm 14.0.0, the `llvm` external of spack.yaml.
        export LIBCLANG_PATH=/usr/lib/llvm-14/lib

        printf 'tetraleaf-dps31: root %s; HOME %s; env %s; %s (default linker); %s; nvcc %s (CUDARC_CUDA_VERSION %s); LIBCLANG_PATH %s\n' \
            "$TETRALEAF_DPS31_ROOT" "$HOME" "$TETRALEAF_DPS31_ENV" \
            "$(rustc --version 2>/dev/null || echo 'rustc missing')" \
            "$(mpirun --version 2>/dev/null | head -n 1 || echo 'mpirun missing')" \
            "$(nvcc --version 2>/dev/null | sed -n 's/.*release \([0-9.]*\).*/\1/p' || true)" \
            "$CUDARC_CUDA_VERSION" "$LIBCLANG_PATH" >&2
    else
        printf 'tetraleaf-dps31: no environment at %s; run tools/dps31/setup.sh first\n' \
            "$TETRALEAF_DPS31_ENV" >&2
    fi
fi
