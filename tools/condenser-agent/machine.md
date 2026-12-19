# Private AVX-512 VPS

Use the SSH alias `condenser-agent` for single-process x86 correctness work
that needs AVX-512. Check the workload against the available resources
before moving it from Kathleen.

| Work | Where to run it |
| --- | --- |
| SIMD detection, host kernel correctness, scalar comparisons, targeted x86 builds and FFT unit tests | Private VPS |
| MPI launches, shared windows, two-socket placement, large-memory or many-core jobs, hardware-specific acceptance runs | Kathleen |
| Performance, calibration, D9 and the C3S.4 throughput check | Designated timing systems under [Measurement](../../AGENTS.md#measurement) |

Keep the prescribed CI, device and milestone checks. The SIMD release
accuracy sweeps can also run here. A successful VPS run cannot establish
performance on the cluster or replace a required Slurm correctness job.

## Resources

The VM reports seven x86-64 Ice Lake virtual CPUs, one NUMA node, 30 GiB
of RAM and no swap. Its CPU flags include AVX2, FMA and AVX-512F, DQ, BW
and VL. Check the ISA test's detected value after any VM change.

Ubuntu 26.04 provides Clang and libclang 21, BLAS and LAPACK 3.12.1, and
Open MPI 5.0.10 for linking crates that depend on MPI. The local FFTW
3.3.10 installation supplies both precisions for the optional feature.
The workspace Rust version comes from [the pin](../../rust-toolchain.toml).

## Run a check

Use only the separate ext4 partition mounted at `/data`. Keep source,
targets, toolchains, logs, temporary files and caches under
`/data/tetraleaf`. Leave other projects alone. Source the installed
environment for each job. It sets a private home, Rust
and Cargo directories, temporary and cache paths, the FFTW library paths,
one BLAS thread, the MPI test stack and the opt-level 1 test profile.
Each source tree uses Cargo's own local target directory.

Run these examples in Bash or Zsh at the local workspace root. Skip
the transfer only for an already completed copy of the same revision.
The temporary directory keeps incomplete copies out of the final path.
The rename refuses to replace another checkout.

```sh
(
    set -euo pipefail
    rev=$(git rev-parse --verify HEAD)
    git archive "$rev" | ssh condenser-agent "
        set -eu
        cd /data/tetraleaf
        . ./env.sh </dev/null
        test ! -e src-$rev
        stage=\$(mktemp -d .incoming.XXXXXXXX)
        trap 'rm -rf -- \"\$stage\"' EXIT
        tar -xf - -C \"\$stage\"
        mv -nT \"\$stage\" src-$rev
        test ! -d \"\$stage\"
    "
)
```

Run builds and tests inside **remote Rex** so an SSH disconnect leaves
the job running. Use the local Rex CLI with its configured host label.
Check that `rex hosts check --json` reports the host reachable. For a
missing macOS agent socket see [Lessons](../../AGENTS.md#lessons).
The example uses a non-interactive shell and checks the ISA first.
Expect `detected: avx512`. Select only the commands the task needs.

```sh
rev=$(git rev-parse --verify HEAD) &&
rex -S condenser-agent new "m1-isa-$rev" -c /data/tetraleaf --keep-open --shell=none --json -- /bin/bash --noprofile --norc -c '
    set -eu
    cd /data/tetraleaf
    . ./env.sh
    cd "src-$1"
    cargo test --locked -p tetraleaf-simd --test isa -- --show-output
    cargo test --locked -p tetraleaf-simd
    cargo test --locked -p tetraleaf-validate --lib
    cargo test --locked -p tetraleaf-exec --features rustfft,fftw --lib phi
' bash "$rev"
```

Save the full `session_id` and `initial_windows[0].block_ids[0]` from the
JSON as `session` and `block`. After reconnecting, inspect that same job.
A wait timeout leaves the job running. Read `last_exit.exit_code` and
collect the report before closing only the session you created.

```sh
rex -S condenser-agent wait "$block" --for 30s --json
rex -S condenser-agent block call -b "$block" process
rex -S condenser-agent capture -b "$block" --trim --unwrap
```

After collecting the result, use `rex -S condenser-agent kill "$session"`
and verify closure with `rex -S condenser-agent ls --json`. Use the same
workflow with `-S dps31` and [that machine's own directory and environment](../dps31/README.md)
for secondary CUDA jobs.

For a toolchain bump, rerun the Rust setup on the VPS. Source
`. /data/tetraleaf/env.sh` before entering the new copy. At its root,
unset any `RUSTUP_TOOLCHAIN` override, run
`rustup toolchain install --profile minimal --component rustfmt,clippy`
to read the local pin, then check `rustup show active-toolchain` and
`cargo --version` against the pin. Stop before building if the versions
differ or the data mount or environment is missing.
