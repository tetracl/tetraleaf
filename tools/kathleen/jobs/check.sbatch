#!/bin/bash -l
# tools/kathleen/jobs/check.sbatch: every CPU-side check of root CLAUDE.md, "Checks"
# (Phase 5N T1). One node, `singlenode`.
#
#     tools/kathleen/submit.sh check.sbatch                 # every group
#     tools/kathleen/submit.sh check.sbatch root simd       # some groups
#
# Groups, in this order (arguments select a subset):
#   root      the run-tests job: fmt, clippy, clippy --examples, cargo test, cargo doc
#   strict    clippy --workspace --all-targets, cargo test --workspace (with
#             --no-fail-fast, so that one failing executable does not hide the others)
#   simd      the run-tests-simd job: clippy, the tests, the ignored release tests (the
#             4 u_T contract, exhaustive in f32), with the CPU and the ISAs printed
#   kernels   the run-tests-kernels job: clippy without a backend and with cuda, the
#             kernels' host-side tests, check with cuda of exec, validate and bench
#             (type-checked only, Kathleen has no GPU; the CPU runtime went at Helmholtz CHA.19)
# Every test that initialises MPI runs as a singleton here; the multi-rank tests are
# mpi.sbatch. Each command is a step: a failure is reported and the job carries on.
#
# The test steps of `root` and `strict` build in the dev profile at CI's opt-level 1 with
# line tables only (CARGO_PROFILE_DEV_OPT_LEVEL=1, CARGO_PROFILE_DEV_DEBUG=line-tables-only
# unless the submission exports others), into target/opt1 (unless TEST_TARGET_DIR is exported;
# mpi.sbatch's directory, at the same profile), as CI's run-tests does: at
# opt-level 0 `root strict` ran out of four hours inside `cargo test --workspace` (Helmholtz
# CHA.20; jobs 690855, 691361, 691567, 692075), at opt-level 1 it passed in 36 and 38.5
# minutes (jobs 691283, 692652). The workspace's features differ from mpi.sbatch's
# per-package builds, so this job's test steps re-link the octree examples that mpi.sbatch
# launches (job 692668): run the two one after the other in a tree, or export
# TEST_TARGET_DIR. The
# other steps keep target/ at the default profile: Clippy and the docs as in CI,
# simd-test as run-tests-simd, the release builds (the dev profile's variables do not
# reach them).
#SBATCH --job-name=tetraleaf-check
#SBATCH --partition=kathleen
#SBATCH --qos=singlenode
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=04:00:00

cd "$SLURM_SUBMIT_DIR" && . tools/kathleen/jobs/lib.sh

groups=${*:-root strict simd kernels}
test_env="CARGO_PROFILE_DEV_OPT_LEVEL=${CARGO_PROFILE_DEV_OPT_LEVEL:-1}"
test_env+=" CARGO_PROFILE_DEV_DEBUG=${CARGO_PROFILE_DEV_DEBUG:-line-tables-only}"
test_env+=" CARGO_TARGET_DIR=${TEST_TARGET_DIR:-target/opt1}"
echo "=== test steps' dev profile: $test_env; the other steps: opt-level ${CARGO_PROFILE_DEV_OPT_LEVEL:-0 (default)}, into ${CARGO_TARGET_DIR:-target}"
for group in $groups; do
    case "$group" in
    root)
        step fmt 'cargo fmt -- --check'
        step clippy 'cargo clippy -- -D warnings'
        step clippy-examples 'cargo clippy --examples -- -D warnings'
        step test "$test_env cargo test"
        step doc 'cargo doc --no-deps'
        ;;
    strict)
        step clippy-workspace 'cargo clippy --workspace --all-targets -- -D warnings'
        step test-workspace "$test_env cargo test --workspace --no-fail-fast"
        ;;
    simd)
        step cpu 'lscpu | grep -E "Model name|Flags" | sed "s/Flags:.*\(avx2\).*\(avx512f\).*\(fma\).*/Flags: ... \1 ... \2 ... \3 .../"'
        step simd-clippy 'cargo clippy -p tetraleaf-simd --all-targets -- -D warnings'
        step simd-test 'cargo test -p tetraleaf-simd -- --show-output'
        step simd-ignored 'cargo test -p tetraleaf-simd --release -- --ignored --show-output'
        ;;
    kernels)
        step kernels-clippy 'cargo clippy -p tetraleaf-kernels --all-targets -- -D warnings'
        step kernels-clippy-cuda 'cargo clippy -p tetraleaf-kernels --all-targets --features cuda -- -D warnings'
        step kernels-test 'cargo test -p tetraleaf-kernels --release'
        step device-check-cuda 'cargo check -p tetraleaf-exec -p tetraleaf-validate -p tetraleaf-bench --all-targets --features cuda'
        step bundle 'du -sh "$HOME/.cache/tracel" "$XDG_DATA_HOME/tracel" 2>&1; ls "$XDG_DATA_HOME/tracel" "$HOME/.cache/tracel" 2>&1'
        ;;
    *) step "unknown-group-$group" false ;;
    esac
done
