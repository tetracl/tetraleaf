#!/bin/bash -l
# tools/kathleen/jobs/mpi.sbatch: the MPI test list of .github/scripts/run-mpi-tests.sh
# at the given rank counts (Phase 5N T1). One node, `singlenode`, unless the submission
# says otherwise; at most 4 nodes, in `small` (Phase 5S T0; `test` takes exactly 2):
#
#     tools/kathleen/submit.sh mpi.sbatch 1 2 4 8                           # one node
#     tools/kathleen/submit.sh --qos=test --nodes=2 --time=00:30:00 -- mpi.sbatch 80   # 2 x 40
#     tools/kathleen/submit.sh --qos=small --nodes=4 --time=00:45:00 -- mpi.sbatch 160   # 4 x 40
#
# Builds the list in the dev profile at CI's opt-level 1 with line tables only
# (CARGO_PROFILE_DEV_OPT_LEVEL=1, CARGO_PROFILE_DEV_DEBUG=line-tables-only unless the
# submission exports others; Helmholtz CHA.18: at opt-level 0 three Helmholtz
# executables exceeded 900 s, CH8.1b's job 690875), in a target directory of its own
# (CARGO_TARGET_DIR, target/opt1 unless exported; check.sbatch's test steps build there too,
# at the same profile but with the workspace's features, and re-link the octree examples
# this job launches from target/opt1/debug/examples: run the two one after the other in a
# tree, or give one its own directory; Helmholtz CHA.20, job 692668), into a list file of its
# own (target/mpi-executables-<job id>.txt: two jobs in one tree raced on one file,
# CH8.1b), then runs every executable at each rank count under
# `timeout` (RUN_TIMEOUT, here 900 s unless the submission exports another; CI's 300 s
# was too short for mpi_exec at 80 ranks at opt-level 0: 242 s and over 300 s in jobs
# 238841 and 238835) with `mpirun` inside the allocation, one rank per core
# (`--bind-to core`; Open MPI takes the slots, 40 per node, from Slurm). The launcher is
# mpirun because run-mpi-tests.sh launches with it; decision 4 (launcher.sbatch) compares
# srun.
#SBATCH --job-name=tetraleaf-mpi
#SBATCH --partition=kathleen
#SBATCH --qos=singlenode
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=40
# 1, 2, 4 and 8 ranks: 2,381 s of launches at opt-level 1 plus the build (Helmholtz CHA.18,
# job 691338), 71 % of an hour; `test` takes at most an hour, so name --time there.
#SBATCH --time=01:30:00

cd "$SLURM_SUBMIT_DIR" && . tools/kathleen/jobs/lib.sh

ranks=${*:-1 2 4 8}
export RUN_TIMEOUT=${RUN_TIMEOUT:-900}
export CARGO_PROFILE_DEV_OPT_LEVEL=${CARGO_PROFILE_DEV_OPT_LEVEL:-1}
export CARGO_PROFILE_DEV_DEBUG=${CARGO_PROFILE_DEV_DEBUG:-line-tables-only}
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-target/opt1}
echo "=== dev profile: opt-level $CARGO_PROFILE_DEV_OPT_LEVEL, debug $CARGO_PROFILE_DEV_DEBUG, into $CARGO_TARGET_DIR; RUN_TIMEOUT $RUN_TIMEOUT s"
list=target/mpi-executables-$SLURM_JOB_ID.txt
step build ".github/scripts/run-mpi-tests.sh build $list"
step "run-$(echo "$ranks" | tr ' ' '-')" "MPIRUN_FLAGS='--bind-to core' .github/scripts/run-mpi-tests.sh run $list $ranks"
