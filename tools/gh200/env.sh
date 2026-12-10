# tools/gh200/env.sh: the build and run environment on locust (Phase 4S T1).
#
# Source it, from bash or a POSIX sh, in the repository root on locust:
#
#     . tools/gh200/env.sh
#
# It points every tool that would write into the home directory at
# /data/ucahtbe (Phase 4S decision 2), HOME included, activates the spack environment
# (tools/gh200/spack.yaml), puts the pinned Rust toolchain, the view and the CUDA
# toolkit on the paths, sets every BLAS thread variable to 1 and RUST_MIN_STACK, and
# prints a one-line summary on stderr. Sourcing it twice is harmless.
#
# TETRALEAF_GH200_ROOT moves everything to another directory under /data/ucahtbe (setup.sh
# uses that to rebuild into a second prefix). setup.sh sources this file with
# TETRALEAF_GH200_SETUP=1, which sets the variables only: no activation, no summary.

# --- Pins -----------------------------------------------------------------------
# The Rust toolchain (decision 1: rustup, because spack's newest `rust` was older than
# the current stable): the channel of the repository's rust-toolchain.toml, the one pin
# of CI, Kathleen, locust and the development Mac (Helmholtz CHA.15). It is read from the
# repository root, where this file is sourced (setup.sh passes TETRALEAF_REPO_ROOT); a missing
# file or channel is an error, with no fallback version.
_tetraleaf_toolchain="${TETRALEAF_REPO_ROOT:-.}/rust-toolchain.toml"
TETRALEAF_GH200_RUST=$(sed -n 's/^channel *= *"\([^"]*\)".*/\1/p' "$_tetraleaf_toolchain" 2>/dev/null)
if [ -z "$TETRALEAF_GH200_RUST" ]; then
    printf 'tetraleaf-gh200: no channel in %s; source this file in the repository root\n' \
        "$_tetraleaf_toolchain" >&2
    unset _tetraleaf_toolchain
    return 1
fi
unset _tetraleaf_toolchain

# --- Layout ---------------------------------------------------------------------
TETRALEAF_GH200_ROOT=${TETRALEAF_GH200_ROOT:-/data/ucahtbe}
TETRALEAF_GH200_ENV=$TETRALEAF_GH200_ROOT/envs/fmm-gh200
TETRALEAF_GH200_VIEW=$TETRALEAF_GH200_ENV/.spack-env/view
export TETRALEAF_GH200_ROOT TETRALEAF_GH200_ENV TETRALEAF_GH200_VIEW TETRALEAF_GH200_RUST

# A stand-in HOME, so that what resolves its paths from HOME alone (the tracel-llvm
# bundle's download cache, $HOME/.cache/tracel; git; pip; the shells) stays here too.
export HOME="$TETRALEAF_GH200_ROOT/home"
export XDG_CACHE_HOME="$TETRALEAF_GH200_ROOT/cache"
# The tracel-llvm bundle installs into $XDG_DATA_HOME/tracel (dirs::data_local_dir).
export XDG_DATA_HOME="$TETRALEAF_GH200_ROOT/share"
export XDG_CONFIG_HOME="$TETRALEAF_GH200_ROOT/config"
export XDG_STATE_HOME="$TETRALEAF_GH200_ROOT/state"
# Temporary files: cargo, rustc, nvcc, spack, Open MPI's session directories.
export TMPDIR="$TETRALEAF_GH200_ROOT/tmp"
# The CUDA driver's PTX JIT cache (default ~/.nv/ComputeCache).
export CUDA_CACHE_PATH="$TETRALEAF_GH200_ROOT/nv"
export CARGO_HOME="$TETRALEAF_GH200_ROOT/rust/cargo"
export RUSTUP_HOME="$TETRALEAF_GH200_ROOT/rust/rustup"
export RUSTUP_TOOLCHAIN="$TETRALEAF_GH200_RUST"
export SPACK_ROOT="$TETRALEAF_GH200_ROOT/spack"
export SPACK_USER_CONFIG_PATH="$TETRALEAF_GH200_ROOT/spack-config"
export SPACK_USER_CACHE_PATH="$TETRALEAF_GH200_ROOT/spack-cache"
export PIP_CACHE_DIR="$XDG_CACHE_HOME/pip"

# Every BLAS (and OpenMP) thread variable to 1 (Phase 4S, "Timing").
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export GOTO_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
# Some tests of the MPI crates need it (root CLAUDE.md, "Checks").
export RUST_MIN_STACK=8388608

# Open MPI 5's shared-memory backing files, /dev/shm by default. The transport's and
# shmem's go to TMPDIR (a local disk): every MPI-initialising test executable runs as a
# singleton and leaves its 16 MiB `sm_segment.*` file behind (measured on 2026-10-05: 18
# files after two test runs). The one-sided windows' (osc sm and rdma: tetraleaf-node's
# shared windows, the Helmholtz tables per node) stay in /dev/shm, since Helmholtz CH8.0d
# (the user, 2026-12-10): backed on TMPDIR's XFS the per-node build was 1.5-1.6x slower
# and the node's memory was counted as page cache (tetraleaf-validate/results/
# helmholtz-ch8-0d.md, section 5). MPI_Win_free removes them; a run killed with its
# windows alive can leave one behind in /dev/shm (check-home.sh lists it).
export OMPI_MCA_btl_sm_backing_directory="$TMPDIR"
export OMPI_MCA_osc_sm_backing_directory=/dev/shm
export OMPI_MCA_osc_rdma_backing_directory=/dev/shm
export OMPI_MCA_shmem_mmap_backing_file_base_dir="$TMPDIR"

# Link with the toolchain's own rust-lld, as rustc does by default on x86_64 Linux
# (since 1.90), instead of the system's GNU ld. GNU ld resolves static archives in
# command-line order, and CubeCL's LLVM link line (tracel-llvm-bundler) puts the LLVM
# archives before pliron-llvm, which needs them: every binary that links CubeCL's CPU
# runtime or CUDA fails with undefined LLVMOrc* and LLVM_InitializeNative* symbols.
# lld does not depend on the order. The gcc-ld directory holds rustup's `ld.lld`
# wrapper around rust-lld. Measured on 2026-10-05 (Phase 4S T1).
_tetraleaf_gh200_triple=$(uname -m)-unknown-linux-gnu
CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_RUSTFLAGS="-Clink-arg=-fuse-ld=lld -Clink-arg=-B$RUSTUP_HOME/toolchains/$TETRALEAF_GH200_RUST-$_tetraleaf_gh200_triple/lib/rustlib/$_tetraleaf_gh200_triple/bin/gcc-ld"
export CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_RUSTFLAGS
unset _tetraleaf_gh200_triple

# Prepends a directory to a colon-separated variable, once.
_tetraleaf_gh200_prepend() {
    eval "_tetraleaf_old=\${$1:-}"
    case ":$_tetraleaf_old:" in
    *":$2:"*) ;;
    *) eval "export $1=\"$2\${_tetraleaf_old:+:\$_tetraleaf_old}\"" ;;
    esac
    unset _tetraleaf_old
}

_tetraleaf_gh200_prepend PATH "$SPACK_ROOT/bin"
_tetraleaf_gh200_prepend PATH "$CARGO_HOME/bin"

if [ "${TETRALEAF_GH200_SETUP:-0}" != 1 ]; then
    if [ -f "$TETRALEAF_GH200_ENV/spack.lock" ] && [ -x "$SPACK_ROOT/bin/spack" ]; then
        # The activation puts the view's bin on PATH and sets CUDA_HOME (the cuda
        # package's run environment).
        eval "$("$SPACK_ROOT/bin/spack" env activate --sh -d "$TETRALEAF_GH200_ENV")"
        # Spack's activation does not add library and pkg-config directories; do it here.
        _tetraleaf_gh200_prepend PATH "$TETRALEAF_GH200_VIEW/bin"
        _tetraleaf_gh200_prepend LD_LIBRARY_PATH "$TETRALEAF_GH200_VIEW/lib64"
        _tetraleaf_gh200_prepend LD_LIBRARY_PATH "$TETRALEAF_GH200_VIEW/lib"
        _tetraleaf_gh200_prepend PKG_CONFIG_PATH "$TETRALEAF_GH200_VIEW/share/pkgconfig"
        _tetraleaf_gh200_prepend PKG_CONFIG_PATH "$TETRALEAF_GH200_VIEW/lib64/pkgconfig"
        _tetraleaf_gh200_prepend PKG_CONFIG_PATH "$TETRALEAF_GH200_VIEW/lib/pkgconfig"
        _tetraleaf_gh200_prepend CMAKE_PREFIX_PATH "$TETRALEAF_GH200_VIEW"
        # cudarc's build script reads the toolkit version from `nvcc --version` and,
        # without nvcc, silently assumes CUDA 13.4. nvcc is on PATH through the view;
        # CUDARC_CUDA_VERSION states the version as well (it takes precedence).
        export CUDA_HOME="${CUDA_HOME:-$TETRALEAF_GH200_VIEW}"
        export CUDA_PATH="$CUDA_HOME"
        export CUDARC_CUDA_VERSION=12060
        # bindgen's libclang: the system clang 17.0.6, the `llvm` external of spack.yaml.
        export LIBCLANG_PATH=/usr/lib64

        printf 'tetraleaf-gh200: root %s; HOME %s; env %s; %s, linked by rust-lld; %s; nvcc %s (CUDARC_CUDA_VERSION %s); LIBCLANG_PATH %s\n' \
            "$TETRALEAF_GH200_ROOT" "$HOME" "$TETRALEAF_GH200_ENV" \
            "$(rustc --version 2>/dev/null || echo 'rustc missing')" \
            "$(mpirun --version 2>/dev/null | head -n 1 || echo 'mpirun missing')" \
            "$(nvcc --version 2>/dev/null | sed -n 's/.*release \([0-9.]*\).*/\1/p' || true)" \
            "$CUDARC_CUDA_VERSION" "$LIBCLANG_PATH" >&2
    else
        printf 'tetraleaf-gh200: no environment at %s; run tools/gh200/setup.sh first\n' \
            "$TETRALEAF_GH200_ENV" >&2
    fi
fi
