#!/usr/bin/env bash
# tools/scaling/records.sh: the sweeps of finished tasks, kept so that every record's
# `tools/scaling/run.sh <sweep>` line still runs (Helmholtz CHA.10; review 2026-11-12, K2). Not a
# command: tools/scaling/run.sh sources it and hands it every sweep it does not know
# (`record_sweep`), with run.sh's constants, `launch` and helpers in scope. A new task's sweep goes
# here; a sweep that later work reruns as a tool stays in run.sh.
#
# Sweeps of the batched host M2L (Phase 6 T2, docs/phase6/T2-host-batched-m2l.md;
# docs/design/optimisation.md §2), every launch with --kinds, overlap off, against Dense,
# Classes and Rotation; `batched-fused` is Batched with `--mul-add fused`:
#   t2-host         one rank at 1 thread and at every core of the machine (CORES): the
#                   cube and the Plummer sphere at N = 10^6, f64 p = 3, 6, 8, 12, 18 and
#                   f32 p = 3, 6, 8, the five variants; three timed evaluations (two at
#                   p = 12, one at p = 18)
#   t2-node         many ranks per node: every ranks x threads of T2_SPLITS, the N = 10^6
#                   cube and Plummer at f64 p = 8 and the cube at f64 p = 12, the five
#                   variants; three timed evaluations
#
# Sweeps of the plane-wave M2L (Phase 6 T13, docs/phase6/T13-plane-wave-m2l.md;
# docs/design/optimisation.md §8.2), every launch with --kinds, overlap off and the errors
# of one charge vector, against Batched (separate and fused) and Rotation, each with the
# P2P (and so the M2L kernels') ISA of every T13_ISAS (default "auto"; "avx2 avx512" on
# Kathleen):
#   t13-host        one rank at 1 thread and at every core of the machine (CORES): the
#                   cube and the Plummer sphere at N = 10^6, f64 p = 3, 6, 8, 12, 18 and
#                   f32 p = 3, 6, 8; three timed evaluations (two at p = 12, one at
#                   p = 18); at the larger N of T13_NS (default none; "10000000" on locust
#                   and Kathleen) at every core only, f64 only, one timed evaluation
#   t13-node        many ranks per node: every ranks x threads of T2_SPLITS, the N = 10^6
#                   cube and Plummer at f64 p = 8 and the cube at f64 p = 12; three timed
#                   evaluations; the memory per rank in the summary
#   t13-calibrate   PlaneWave's constants of the cost model, as `calibrate`: one rank per
#                   core, the cube, the Plummer sphere and the clusters at N = CAL_N
#                   (default 10^7), f64 p = 8 and 18 and f32 p = 8 under PlaneWave (M2L per
#                   box), the first cut, overlap off, three timed evaluations
#   t13-cut         the same launches with the second cut (`--cut work`): how the
#                   constants balance the ranks' work under PlaneWave
#
# The plane-wave M2L's coarse levels (Helmholtz CH6.2i, docs/helmholtz/tasks/CH6.2i.md):
#   ch6-2i          one rank under PlaneWave with --kinds (the M2L per level, with the
#                   boxes and the pieces of merge and shift's split by parents), overlap
#                   off, the P2P choice's ISA (auto): the cube and the Plummer sphere at
#                   N = 10^6 at 1 thread and every core (CORES), and at T13_NS at every
#                   core, f64 p = 8, 12, 18 and f32 p = 8 (where the host's Auto takes
#                   PlaneWave); three timed evaluations (two at p = 12, one at p = 18);
#                   each split of CH6_2I_SPLITS (default "default", the library's; or
#                   "parents", "children", "auto", which the harness's --split names)
#
# Sweeps of several charge vectors (Phase 6 T5, docs/phase6/T5-multiple-rhs.md;
# docs/design/optimisation.md §4), every host launch with --kinds, overlap off, three timed
# evaluations, at `--rhs m` for every m of T5_RHS (default "1 2 4 8 16 32"); the time per
# vector is the summary's wall_ms over rhs:
#   t5-host         one rank per core (CORES ranks x 1 thread; under Slurm CORES_PER_NODE
#                   per node on the job's nodes): the N = 10^6 cube, f64 p = 3 and 8 and
#                   f32 p = 3 and 8, with `auto` (the rule's strategy) and `batched`
#   t5-threads      one rank at every core (1 x CORES), the same problems and strategies
#   t5-device       one rank on the device of DEVICE (metal or cuda; the example built with
#                   that feature, FEATURES=DEVICE by default), every core for the host's
#                   parts: the N = 10^6 cube, f32 p = 3 and 8, on CUDA also f64 p = 3 and
#                   8, the device path's own strategy rule (`auto`), without --kinds
#   t5-nodes        the exchanges at every rank of the job (under Slurm, CORES_PER_NODE per
#                   node; else LARGEST ranks): the cube at N = 10^6 and 10^7, f64 p = 8
#                   with `auto`: the messages and bytes per exchange, and the replicated
#                   top's all-gather, against m
#
# The sweep of the device reduction against several charge vectors (Phase 6 T7,
# docs/phase6/T7-fused-gather.md, the revision after T5), as t5-device (one rank on DEVICE,
# every core for the host's parts, the N = 10^6 cube, f32 p = 3 and 8, on CUDA also f64
# p = 3 and 8, `auto`, without --kinds, three timed evaluations at every m of T5_RHS),
# each problem under four device settings: the reduction by chunk (the default) or
# walking every row (Phase 4's, `--device-reduction walk`), each with the chunk budget per
# vector (the default since T5) and with one vector's (`--device-scratch`, the device's
# default: 128 MB on Metal, 2048 MB on CUDA); the summary's device_scratch_bytes is the
# scratch each needs:
#   t7-device
# Sweeps of AVX-512 (Phase 6 T6, docs/phase6/T6-avx512-p2p.md; docs/design/optimisation.md
# §5), x86_64 with AVX-512F only (Kathleen), every launch with --kinds, overlap off, the
# library's defaults otherwise, the P2P kernel (and so the batched M2L's kernel) named by
# `--p2p` for each ISA of T6_ISAS (default "avx2 avx512"), the ISAs of one configuration
# launched one after the other:
#   t6-fmm          the cube and the Plummer sphere, f64 and f32 at p = 3 and 8 with `auto`
#                   (the rule's strategy): N = 10^6 at one rank (1x1), and N = 10^6 and 10^7
#                   at one rank per core (CORES_PER_NODE per node under Slurm, else CORES),
#                   where every core runs the kernel at once (the frequency licence)
#   t6-m2l          the batched M2L's kernel: the N = 10^6 cube with `batched`, f64 and f32
#                   at p = 6 and 8, at one rank and at one rank per core
#
# Sweeps of the near rule (Phase 6 T12, docs/phase6/T12-near-w-x.md; docs/design/
# optimisation.md §8a), the rule off (`--near off`) against the cost model's crossovers
# (`--near cost`), every launch with --kinds, overlap off, `auto`, three timed evaluations
# (T12_EVALS) and the errors of one charge vector at 1,000 targets:
#   t12-near        the Plummer sphere and the Gaussian clusters at N = 10^6 and the cube
#                   at 2 x 10^6 (the tree half refined to a seventh level), f64 and f32 at
#                   p = 3 and 8, at one rank (1x1) and at the node's ranks (12x1 on macOS,
#                   72x1 on Linux, 40x1 per node under Slurm)
#   t12-weak        Slurm only (2 nodes): the cube at 2.5 x 10^4 points per rank, N = 10^6
#                   on 40 ranks and 2 x 10^6 on 80 (Phase 5S T9's weak points, the 80-rank
#                   tree half refined), f64 p = 8 and f32 p = 3, the rule off and on, and
#                   rank-count invariance with the rule at 80 ranks against 40, 20 and 10
#                   (`--invariance 2,4,8`, Rotation named)
#
# Sweeps of the final benchmarks (Phase 6 T11, docs/phase6/T11-benchmarks.md): every
# launch with --kinds, overlap off, the library's defaults otherwise (the second cut on),
# the errors of one charge vector at 1,000 targets where N <= T11_ERRORS_MAX_N (default
# 10^6) or the launch has 8 ranks or more; `batched-fused` is Batched with
# `--mul-add fused`; every variant with the near rule T11_NEAR (default `cost`) and the
# first P2P ISA of T11_ISAS (default "auto"; "avx512 avx2" under Slurm), the variants of
# T11_ISA_VARIANTS (default "batched-fused planewave") with each of them; beside them
# `default`, the library's defaults before T11, named (the strategy of Phase 5N T4's rule
# with BUDGET, `auto_resolves`; separate; the near rule off; AVX2 under Slurm, Kathleen's
# ISA before T11, else the machine's; 64 points per leaf):
#   t11-host        one node: the cube and the Plummer sphere at every N of T11_NS
#                   (default "1000000 10000000") and every precision:p of T11_DEGREES
#                   (default f64 p = 3, 6, 8, 12, 18 and f32 p = 3, 6, 8), at every ranks x
#                   threads of T11_SPLITS (Phase 5N's rule and its extremes: default
#                   "1x6 6x1" on macOS, "1x72 8x9 72x1" on Linux, "1x40 4x10 40x1" under
#                   Slurm), the variants of T11_VARIANTS (default "batched batched-fused
#                   rotation planewave") and `default`; at N = 10^6 and p <= 12 also Dense
#                   and Classes (T11_EXTRA); three timed evaluations at N = 10^6 (two at
#                   p = 12, one at p = 18), two at 10^7 (one at p >= 12)
#   t11-leaf        the leaf size per p (the rule of Phase 3S T7, laplace-fmm-plan §7):
#                   the same problems at T11_LEAF_SPLIT (default Phase 5N's split: 1x6 on
#                   macOS, 8x9 on Linux, 4x10 under Slurm) and every refinement target of
#                   T11_LEAVES (default "16 32 64 128 256 512"; 512 only at p >= 8), the
#                   variants of T11_LEAF_VARIANTS (default "batched-fused planewave";
#                   planewave not at p = 3) on the ISA T11_LEAF_ISA (default auto; avx512
#                   under Slurm), the evaluations of t11-host
#   t11-calibrate   the cost model's constants with the new operators (as `calibrate`):
#                   one rank per core (LARGEST ranks), the cube, the Plummer sphere and the
#                   clusters at N = CAL_N (default 10^7), the near rule off, the first cut,
#                   three timed evaluations, each ISA of T11_ISAS: Batched fused at f64
#                   p = 3, 6, 8 and f32 p = 3, 8, Rotation at f64 p = 8 and 18, PlaneWave at
#                   f64 p = 8 and 18 and f32 p = 8
#   t11-device      one rank on DEVICE (the example built with it), every core for the
#                   host's parts, the device path's defaults otherwise: the cube and the
#                   Plummer sphere at every N of T11_NS, f32 p = 3, 6, 8 (on CUDA also f64
#                   p = 3, 6, 8, 12, 18), `auto` at every refinement target of
#                   T11_DEVICE_LEAVES (default "16 32 64 128 256") and Rotation at 64; three
#                   timed evaluations (two at 10^7), the errors as t11-host; T11_DEVICE_DEGREES
#                   names other precision:p pairs
#
# Sweeps of the scaling report (Phase 5S T9, docs/phase5s/T9-scaling-at-scale.md), every
# launch under `auto` (the rule's strategy), the library's defaults otherwise, and the
# errors of one charge vector at 1,000 targets (the distributed direct sum) unless counted:
#   t9-strong       Slurm only: the cube and the Plummer sphere at every N of T9_NS (default
#                   "10000000 100000000"), f64 p = 3 and 8 and f32 p = 8, every split of
#                   SPLITS (2x20 first), overlap both; EVALS timed evaluations at N <= 10^7,
#                   T9_LARGE_EVALS (default 2) above; at N <= 10^7 also f64 p = 8 with the
#                   first cut only (`--cut points`, the launch name ends in -cutpoints)
#   t9-weak         Slurm only: 2.5 x 10^4 points per rank at 40x1 and 10^6 per socket at
#                   2x20 (`--n-per-rank`), the cube, the Plummer sphere and the clusters,
#                   f64 p = 3 and 8, f32 p = 8 and 3, overlap both
#   t9-model        the model's inputs (scale-out.md §10.2): one rank per core of the
#                   machine (or of the job's nodes) at 10^4 and 10^6 points per rank, the
#                   three workloads, f64 p = 3 and 8, f32 p = 8 and 3, overlap off, five
#                   timed evaluations, no errors
#   t9-counts       counted, never timed: the three workloads at N = 10^6, 10^7 and at
#                   2.5 x 10^4 points per rank, f64 p = 8 Rotation, overlap off, the warm-up
#                   evaluation only; at COUNT_RANKS (default "128 256 512" on Linux, "80 160"
#                   ranks per node under Slurm, PSM2 with shared contexts, put it last)
# The Phase 5 tree (docs/phase5s/T9, "Phase 5 against Phase 5S") runs the same launches
# with this script copied into it; its harness has no `--cut`, so leave out -cutpoints
# there (ONLY or by name).

# t2_launch <name prefix> <ranks> <threads> <variant> <scaling arguments...>: one launch of
# T2's sweeps with the strategy of <variant> (dense, classes, rotation, batched, or
# batched-fused: Batched with --mul-add fused), --kinds and overlap off.
t2_launch() {
    prefix=$1 r=$2 t=$3 variant=$4
    shift 4
    strategy=${variant%-fused} mul_add=separate
    if [ "$variant" = batched-fused ]; then mul_add=fused; fi
    launch "$prefix-$variant-r${r}x$t" "$r" "$t" --strategy "$strategy" --mul-add "$mul_add" \
        --kinds --overlap off "$@"
}

# t13_launch <name prefix> <ranks> <threads> <variant> <scaling arguments...>: one launch
# per ISA of T13_ISAS (Rotation, whose M2L does not depend on it, the first only), the
# variant's strategy and mode, --kinds, overlap off and the errors of one charge vector.
t13_launch() {
    prefix=$1 r=$2 t=$3 variant=$4
    shift 4
    strategy=${variant%-fused} mul_add=separate
    if [ "$variant" = batched-fused ]; then mul_add=fused; fi
    isas=$T13_ISAS
    if [ "$variant" = rotation ]; then isas=${T13_ISAS%% *}; fi
    for isa in $isas; do
        launch "$prefix-$variant-$isa-r${r}x$t" "$r" "$t" --strategy "$strategy" \
            --mul-add "$mul_add" --p2p "$isa" --kinds --overlap off --errors 1 "$@"
    done
}

# t6_launch <name prefix> <ranks> <scaling arguments...>: one launch per ISA of T6_ISAS,
# one thread per rank, --kinds and overlap off.
t6_launch() {
    prefix=$1 r=$2
    shift 2
    for isa in $T6_ISAS; do
        launch "$prefix-$isa-r${r}x1" "$r" 1 --p2p "$isa" --kinds --overlap off "$@"
    done
}

t5_launch() {
    prefix=$1 r=$2 t=$3
    shift 3
    for m in $T5_RHS; do
        launch "$prefix-rhs$m-r${r}x$t" "$r" "$t" --rhs "$m" $t5_kinds --overlap off --evals 3 "$@"
    done
}

# t9_device <name> <scaling arguments...>: the launches of t9-device for one problem.
t9_device() {
    t9_name=$1
    shift
    launch "t9-device-$DEVICE-$t9_name" 1 "$CORES" "$@" --backend "$DEVICE" --overlap off \
        --errors 8
    launch "t9-device-$DEVICE-$t9_name-rhs8" 1 "$CORES" "$@" --backend "$DEVICE" \
        --overlap off --rhs 8 --evals 3
}

# t12_launch <name prefix> <ranks> <scaling arguments...>: the rule off and from the cost
# model, one thread per rank, --kinds, overlap off, the errors of one charge vector.
t12_launch() {
    prefix=$1 r=$2
    shift 2
    for near in off cost; do
        launch "$prefix-$near-r${r}x1" "$r" 1 --near "$near" --kinds --overlap off \
            --errors 1 --evals "$T12_EVALS" "$@"
    done
}

# t11_evals <n> <p>: the timed evaluations of the t11 sweeps.
t11_evals() {
    if [ "$1" -le 1000000 ]; then
        if [ "$2" -ge 18 ]; then echo 1; elif [ "$2" -ge 12 ]; then echo 2; else echo 3; fi
    elif [ "$2" -ge 12 ]; then echo 1; else echo 2; fi
}

# t11_errors <n> <ranks>: the errors argument of a t11 launch (T11_ERRORS_MAX_N).
t11_errors() {
    if [ "$1" -le "$T11_ERRORS_MAX_N" ] || [ "$2" -ge 8 ]; then echo "--errors 1"; fi
}

# t11_launch <name prefix> <ranks> <threads> <variant> <isa> <scaling arguments...>: one
# launch of the t11 sweeps; `default` is the library's defaults before T11, named, with
# T11_PRECISION and T11_P (set by the caller) for the old rule.
t11_launch() {
    prefix=$1 r=$2 t=$3 variant=$4 isa=$5
    shift 5
    if [ "$variant" = default ]; then
        old_isa=auto
        if [ "$os" = slurm ]; then old_isa=avx2; fi
        launch "$prefix-default-r${r}x$t" "$r" "$t" \
            --strategy "$(auto_resolves "$T11_PRECISION" "$T11_P" $((r / NODES)))" \
            --mul-add separate --near off --p2p "$old_isa" --leaf-size 64 --kinds \
            --overlap off "$@"
        return
    fi
    strategy=${variant%-fused} mul_add=separate
    if [ "$variant" = batched-fused ]; then mul_add=fused; fi
    launch "$prefix-$variant-$isa-r${r}x$t" "$r" "$t" --strategy "$strategy" \
        --mul-add "$mul_add" --near "$T11_NEAR" --p2p "$isa" --kinds --overlap off "$@"
}

# The sweeps of this file, for run.sh's dispatch.
RECORD_SWEEPS="t11-host t11-leaf t11-calibrate t11-device t12-near t12-weak t6-fmm t6-m2l t9-device t5-host t5-threads t5-device t7-device t5-nodes t2-host t13-host ch6-2i t13-calibrate t13-cut t13-node t2-node t9-strong t9-weak t9-model t9-counts"

# Whether `$1` is one of RECORD_SWEEPS.
is_record_sweep() {
    case " $RECORD_SWEEPS " in
    *" $1 "*) return 0 ;;
    *) return 1 ;;
    esac
}

# Runs one of the sweeps above (run.sh calls it only for a name of RECORD_SWEEPS).
record_sweep() {
    case "$1" in
    t11-host)
        for dist in cube plummer; do
            for n in $T11_NS; do
                for dp in $T11_DEGREES; do
                    prec=${dp%%:*} p=${dp##*:}
                    T11_PRECISION=$prec T11_P=$p
                    evals=$(t11_evals "$n" "$p")
                    for split in $T11_SPLITS; do
                        r=${split%x*} t=${split#*x}
                        r=$((r * NODES))
                        errors=$(t11_errors "$n" "$r")
                        prefix="t11-host-$dist-n$n-$prec-p$p"
                        # shellcheck disable=SC2086
                        t11_launch "$prefix" "$r" "$t" default - --dist $dist --n "$n" \
                            --precision "$prec" --p "$p" --evals "$evals" $errors
                        variants=$T11_VARIANTS
                        if [ "$n" -le 1000000 ] && [ "$p" -le 12 ]; then
                            variants="$variants $T11_EXTRA"
                        fi
                        for variant in $variants; do
                            isas=${T11_ISAS%% *}
                            case " $T11_ISA_VARIANTS " in *" $variant "*) isas=$T11_ISAS ;; esac
                            for isa in $isas; do
                                # shellcheck disable=SC2086
                                t11_launch "$prefix" "$r" "$t" "$variant" "$isa" --dist $dist \
                                    --n "$n" --precision "$prec" --p "$p" --evals "$evals" \
                                    $errors
                            done
                        done
                    done
                done
            done
        done
        ;;
    t11-leaf)
        r=${T11_LEAF_SPLIT%x*} t=${T11_LEAF_SPLIT#*x}
        r=$((r * NODES))
        for dist in cube plummer; do
            for n in $T11_NS; do
                for dp in $T11_DEGREES; do
                    prec=${dp%%:*} p=${dp##*:}
                    evals=$(t11_evals "$n" "$p")
                    errors=$(t11_errors "$n" "$r")
                    for leaf in $T11_LEAVES; do
                        if [ "$leaf" -gt 256 ] && [ "$p" -lt 8 ]; then continue; fi
                        for variant in $T11_LEAF_VARIANTS; do
                            if [ "$variant" = planewave ] && [ "$p" -le 3 ]; then continue; fi
                            # shellcheck disable=SC2086
                            t11_launch "t11-leaf-$dist-n$n-$prec-p$p-leaf$leaf" "$r" "$t" \
                                "$variant" "$T11_LEAF_ISA" --dist $dist --n "$n" \
                                --precision "$prec" --p "$p" --evals "$evals" \
                                --leaf-size "$leaf" $errors
                        done
                    done
                done
            done
        done
        ;;
    t11-calibrate)
        n=${CAL_N:-10000000}
        for dist in cube plummer clusters; do
            for run in batched-fused:f64:3 batched-fused:f64:6 batched-fused:f64:8 \
                batched-fused:f32:3 batched-fused:f32:8 rotation:f64:8 rotation:f64:18 \
                planewave:f64:8 planewave:f64:18 planewave:f32:8; do
                variant=${run%%:*} rest=${run#*:}
                prec=${rest%%:*} p=${rest#*:}
                strategy=${variant%-fused} mul_add=separate
                if [ "$variant" = batched-fused ]; then mul_add=fused; fi
                for isa in $T11_ISAS; do
                    launch "t11-calibrate-$dist-n$n-$prec-p$p-$variant-$isa-r${LARGEST}x1" \
                        "$LARGEST" 1 --dist $dist --n "$n" --precision "$prec" --p "$p" \
                        --strategy "$strategy" --mul-add "$mul_add" --p2p "$isa" --near off \
                        --overlap off --kinds --cut points --evals 3
                done
            done
        done
        ;;
    t11-device)
        degrees="f32:3 f32:6 f32:8"
        if [ "$DEVICE" = cuda ]; then degrees="$degrees f64:3 f64:6 f64:8 f64:12 f64:18"; fi
        degrees=${T11_DEVICE_DEGREES:-$degrees}
        for dist in cube plummer; do
            for n in $T11_NS; do
                evals=3
                if [ "$n" -gt 1000000 ]; then evals=2; fi
                # shellcheck disable=SC2086
                errors=$(t11_errors "$n" 1)
                for dp in $degrees; do
                    prec=${dp%%:*} p=${dp##*:}
                    prefix="t11-device-$DEVICE-$dist-n$n-$prec-p$p"
                    for leaf in $T11_DEVICE_LEAVES; do
                        # shellcheck disable=SC2086
                        launch "$prefix-auto-leaf$leaf" 1 "$CORES" --backend "$DEVICE" \
                            --dist $dist --n "$n" --precision "$prec" --p "$p" --strategy auto \
                            --overlap off --evals "$evals" --leaf-size "$leaf" $errors
                    done
                    # shellcheck disable=SC2086
                    launch "$prefix-rotation-leaf64" 1 "$CORES" --backend "$DEVICE" --dist $dist \
                        --n "$n" --precision "$prec" --p "$p" --strategy rotation --overlap off \
                        --evals "$evals" $errors
                done
            done
        done
        ;;
    t12-near)
        if [ "$os" = slurm ]; then full=$((CORES_PER_NODE * NODES)); else full=$CORES; fi
        for problem in plummer:1000000 clusters:1000000 cube:2000000; do
            dist=${problem%%:*} n=${problem##*:}
            for dp in f64:3 f64:8 f32:3 f32:8; do
                prec=${dp%%:*} p=${dp##*:}
                for r in 1 "$full"; do
                    t12_launch "t12-near-$dist-n$n-$prec-p$p" "$r" --dist "$dist" --n "$n" \
                        --precision "$prec" --p "$p"
                done
            done
        done
        ;;
    t12-weak)
        if [ "$os" != slurm ]; then
            echo "t12-weak: Slurm only (2 Kathleen nodes)" >&2
            exit 2
        fi
        for dp in f64:8 f32:3; do
            prec=${dp%%:*} p=${dp##*:}
            for run in 40:1000000 80:2000000; do
                r=${run%%:*} n=${run##*:}
                t12_launch "t12-weak-cube-n$n-$prec-p$p" "$r" --dist cube --n "$n" \
                    --precision "$prec" --p "$p"
            done
            # Rank-count invariance with the rule at 80 ranks against 40, 20 and 10.
            launch "t12-weak-invariance-cube-n2000000-$prec-p$p-cost-r80x1" 80 1 --near cost \
                --invariance 2,4,8 --overlap both --dist cube --n 2000000 --precision "$prec" \
                --p "$p" --strategy rotation
        done
        ;;
    t6-fmm)
        if [ "$os" = slurm ]; then full=$((CORES_PER_NODE * NODES)); else full=$CORES; fi
        for dist in cube plummer; do
            for dp in f64:3 f64:8 f32:3 f32:8; do
                prec=${dp%%:*} p=${dp##*:}
                for run in 1:1000000 "$full:1000000" "$full:10000000"; do
                    r=${run%%:*} n=${run##*:}
                    t6_launch "t6-fmm-$dist-n$n-$prec-p$p" "$r" --dist "$dist" --n "$n" \
                        --precision "$prec" --p "$p"
                done
            done
        done
        ;;
    t6-m2l)
        if [ "$os" = slurm ]; then full=$((CORES_PER_NODE * NODES)); else full=$CORES; fi
        for dp in f64:6 f64:8 f32:6 f32:8; do
            prec=${dp%%:*} p=${dp##*:}
            for r in 1 "$full"; do
                t6_launch "t6-m2l-cube-$prec-p$p-batched" "$r" --dist cube --n 1000000 \
                    --precision "$prec" --p "$p" --strategy batched
            done
        done
        ;;
    t9-device)
        if [ "$DEVICE" != cuda ]; then
            echo "t9-device: f64 on the device needs CUDA, not $DEVICE" >&2
            exit 2
        fi
        t9_problems t9_device
        ;;
    t5-host | t5-threads)
        if [ "$sweep" = t5-host ]; then
            r=$((CORES * NODES)) t=1
        else
            r=$NODES t=$CORES
        fi
        for dp in f64:3 f64:8 f32:3 f32:8; do
            prec=${dp%%:*} p=${dp##*:}
            for strategy in auto batched; do
                t5_launch "$sweep-cube-$prec-p$p-$strategy" "$r" "$t" --dist cube \
                    --n 1000000 --precision "$prec" --p "$p" --strategy "$strategy"
            done
        done
        ;;
    t5-device)
        t5_kinds=""
        degrees="f32:3 f32:8"
        if [ "$DEVICE" = cuda ]; then degrees="f32:3 f32:8 f64:3 f64:8"; fi
        for dp in $degrees; do
            prec=${dp%%:*} p=${dp##*:}
            t5_launch "t5-device-$DEVICE-cube-$prec-p$p" 1 "$CORES" --dist cube --n 1000000 \
                --precision "$prec" --p "$p" --backend "$DEVICE"
        done
        ;;
    t7-device)
        t5_kinds=""
        one_vector=128
        degrees="f32:3 f32:8"
        if [ "$DEVICE" = cuda ]; then
            one_vector=2048
            degrees="f32:3 f32:8 f64:3 f64:8"
        fi
        for dp in $degrees; do
            prec=${dp%%:*} p=${dp##*:}
            for reduction in by-chunk walk; do
                t5_launch "t7-device-$DEVICE-cube-$prec-p$p-$reduction-per-vector" 1 "$CORES" \
                    --dist cube --n 1000000 --precision "$prec" --p "$p" --backend "$DEVICE" \
                    --device-reduction "$reduction"
                t5_launch "t7-device-$DEVICE-cube-$prec-p$p-$reduction-one-vector" 1 "$CORES" \
                    --dist cube --n 1000000 --precision "$prec" --p "$p" --backend "$DEVICE" \
                    --device-reduction "$reduction" --device-scratch "$one_vector"
            done
        done
        ;;
    t5-nodes)
        if [ "$os" = slurm ]; then r=$((CORES_PER_NODE * NODES)); else r=$LARGEST; fi
        for n in 1000000 10000000; do
            t5_launch "t5-nodes-cube-n$n-f64-p8" "$r" 1 --dist cube --n "$n" --precision f64 \
                --p 8
        done
        ;;
    t2-host)
        for dist in cube plummer; do
            for dp in f64:3 f64:6 f64:8 f64:12 f64:18 f32:3 f32:6 f32:8; do
                prec=${dp%%:*} p=${dp##*:} evals=3
                if [ "$p" -ge 12 ]; then evals=2; fi
                if [ "$p" -ge 18 ]; then evals=1; fi
                for t in 1 "$CORES"; do
                    for variant in $t2_variants; do
                        t2_launch "t2-host-$dist-$prec-p$p" 1 "$t" "$variant" --dist $dist \
                            --n 1000000 --precision "$prec" --p "$p" --evals "$evals"
                    done
                done
            done
        done
        ;;
    t13-host)
        for dist in cube plummer; do
            for dp in f64:3 f64:6 f64:8 f64:12 f64:18 f32:3 f32:6 f32:8; do
                prec=${dp%%:*} p=${dp##*:} evals=3
                if [ "$p" -ge 12 ]; then evals=2; fi
                if [ "$p" -ge 18 ]; then evals=1; fi
                for t in 1 "$CORES"; do
                    for variant in $t13_variants; do
                        t13_launch "t13-host-$dist-n1000000-$prec-p$p" 1 "$t" "$variant" \
                            --dist $dist --n 1000000 --precision "$prec" --p "$p" \
                            --evals "$evals"
                    done
                done
            done
            for n in $T13_NS; do
                for p in 3 6 8 12 18; do
                    for variant in $t13_variants; do
                        t13_launch "t13-host-$dist-n$n-f64-p$p" 1 "$CORES" "$variant" \
                            --dist $dist --n "$n" --precision f64 --p "$p" --evals 1
                    done
                done
            done
        done
        ;;
    ch6-2i)
        for dist in cube plummer; do
            for dp in f64:8 f64:12 f64:18 f32:8; do
                prec=${dp%%:*} p=${dp##*:} evals=3
                if [ "$p" -ge 12 ]; then evals=2; fi
                if [ "$p" -ge 18 ]; then evals=1; fi
                for n in 1000000 $T13_NS; do
                    threads="1 $CORES"
                    if [ "$n" != 1000000 ]; then threads=$CORES; fi
                    for t in $threads; do
                        for split in $CH6_2I_SPLITS; do
                            args=""
                            if [ "$split" != default ]; then args="--split $split"; fi
                            # shellcheck disable=SC2086
                            launch "$sweep-$dist-n$n-$prec-p$p-planewave-$split-r1x$t" 1 "$t" \
                                --dist $dist --n "$n" --precision "$prec" --p "$p" \
                                --strategy planewave --kinds --overlap off --evals "$evals" $args
                        done
                    done
                done
            done
        done
        ;;
    t13-calibrate)
        n=${CAL_N:-10000000}
        for dist in cube plummer clusters; do
            for run in f64:8 f64:18 f32:8; do
                prec=${run%%:*} p=${run#*:}
                launch "t13-calibrate-$dist-n$n-$prec-p$p-planewave-r${LARGEST}x1" "$LARGEST" 1 \
                    --dist $dist --n "$n" --precision "$prec" --p "$p" --strategy planewave \
                    --overlap off --kinds --cut points --evals 3
            done
        done
        ;;
    t13-cut)
        n=${CAL_N:-10000000}
        for dist in cube plummer clusters; do
            for run in f64:8 f64:18 f32:8; do
                prec=${run%%:*} p=${run#*:}
                launch "t13-cut-$dist-n$n-$prec-p$p-planewave-r${LARGEST}x1" "$LARGEST" 1 \
                    --dist $dist --n "$n" --precision "$prec" --p "$p" --strategy planewave \
                    --overlap off --kinds --cut work --evals 3
            done
        done
        ;;
    t13-node)
        for run in cube:8 plummer:8 cube:12; do
            dist=${run%%:*} p=${run##*:}
            for split in $T2_SPLITS; do
                r=${split%x*} t=${split#*x}
                for variant in $t13_variants; do
                    t13_launch "t13-node-$dist-f64-p$p" "$r" "$t" "$variant" --dist "$dist" \
                        --n 1000000 --precision f64 --p "$p" --evals 3
                done
            done
        done
        ;;
    t2-node)
        for run in cube:8 plummer:8 cube:12; do
            dist=${run%%:*} p=${run##*:}
            for split in $T2_SPLITS; do
                r=${split%x*} t=${split#*x}
                for variant in $t2_variants; do
                    t2_launch "t2-node-$dist-f64-p$p" "$r" "$t" "$variant" --dist "$dist" \
                        --n 1000000 --precision f64 --p "$p" --evals 3
                done
            done
        done
        ;;
    t9-strong)
        if [ "$os" != slurm ]; then
            echo "$sweep: under Slurm only" >&2
            return 0
        fi
        for n in ${T9_NS:-10000000 100000000}; do
            evals=$EVALS
            if [ "$n" -gt 10000000 ]; then evals=${T9_LARGE_EVALS:-2}; fi
            for split in $(printf '%s\n' $SPLITS | sort -t x -k 1,1n); do
                per=${split%x*} t=${split#*x}
                for dist in cube plummer; do
                    for dp in $degrees; do
                        prec=${dp%%:*} p=${dp##*:}
                        launch "t9-strong-$dist-n$n-$prec-p$p-auto-N$NODES-${per}x$t" \
                            $((per * NODES)) "$t" --dist $dist --n "$n" --precision "$prec" \
                            --p "$p" --strategy auto --overlap both --evals "$evals" --errors 1
                        if [ "$n" -le 10000000 ] && [ "$dp" = f64:8 ]; then
                            launch "t9-strong-$dist-n$n-$prec-p$p-auto-N$NODES-${per}x$t-cutpoints" \
                                $((per * NODES)) "$t" --dist $dist --n "$n" --precision "$prec" \
                                --p "$p" --strategy auto --overlap both --evals "$evals" \
                                --errors 1 --cut points
                        fi
                    done
                done
            done
        done
        ;;
    t9-weak)
        if [ "$os" != slurm ]; then
            echo "$sweep: under Slurm only" >&2
            return 0
        fi
        for split in $SPLITS; do
            per=${split%x*} t=${split#*x}
            # 2.5 x 10^4 points per rank at one thread, 10^6 per socket at 2 x 20.
            if [ "$t" -eq 1 ]; then nper=25000; else nper=$((1000000 * SOCKETS / per)); fi
            for dist in cube plummer clusters; do
                for dp in $degrees f32:3; do
                    prec=${dp%%:*} p=${dp##*:}
                    launch "t9-weak-$dist-$prec-p$p-auto-N$NODES-${per}x$t" \
                        $((per * NODES)) "$t" --dist $dist --n-per-rank "$nper" \
                        --precision "$prec" --p "$p" --strategy auto --overlap both --errors 1
                done
            done
        done
        ;;
    t9-model)
        for nper in 10000 1000000; do
            for dist in cube plummer clusters; do
                for dp in $degrees f32:3; do
                    prec=${dp%%:*} p=${dp##*:}
                    launch "t9-model-$dist-per$nper-$prec-p$p-auto-r${LARGEST}x1" "$LARGEST" 1 \
                        --dist $dist --n-per-rank "$nper" --precision "$prec" --p "$p" \
                        --strategy auto --overlap off --evals 5
                done
            done
        done
        ;;
    t9-counts)
        if [ "$os" = macos ]; then
            echo "$sweep: locust and Kathleen only" >&2
            return 0
        fi
        if [ "$os" = slurm ]; then
            counts=${COUNT_RANKS:-"$((80 * NODES)) $((160 * NODES))"}
            OVERSUBSCRIBED=1
        else
            counts=${COUNT_RANKS:-"128 256 512"}
        fi
        for r in $counts; do
            for size in n1000000 n10000000 per25000; do
                case $size in
                n*) arg="--n ${size#n}" ;;
                *) arg="--n-per-rank ${size#per}" ;;
                esac
                for dist in cube plummer clusters; do
                    # shellcheck disable=SC2086
                    launch "t9-counts-$dist-$size-f64-p8-rotation-r${r}x1" "$r" 1 \
                        --dist $dist $arg --precision f64 --p 8 --strategy rotation \
                        --overlap off --evals 0
                done
            done
        done
        OVERSUBSCRIBED=
        ;;
    *)
        return 2
        ;;
    esac
}
