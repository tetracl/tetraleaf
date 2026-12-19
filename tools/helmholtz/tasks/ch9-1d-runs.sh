#!/bin/bash
# tools/helmholtz/tasks/ch9-1d-runs.sh: the campaign of Helmholtz CH9.1d1 (docs/helmholtz/tasks/CH9.1d.md), the rows of
# tools/helmholtz/ch9-1-matrix.txt that the two-hour campaigns left out, at real k and Laplace's, as steps of
# tools/helmholtz/ch9-1-runs.sh. From the repository root, after ch9-1-runs.sh's builds:
#
#     tools/helmholtz/tasks/ch9-1d-runs.sh <root> <step…>
#
# Each step is one launch of ch9-1-runs.sh into <root>/<step> with its rows (ROWS), ε (EPS) and stages; `grid` writes
# FMM3D's grid tables that every other step reads (GRID_DIR, default <root>/grid; on locust Kathleen's, copied).
# Steps (the plan's "Machine runs"; hours from `ch9-1-tables.py matrix`, Kathleen's dry runs, two splits):
#   grid   problems and grid of every `node` row (resumable: the store skips what it holds); Kathleen only
#   t1a    tier 1 at D1: W1 at kD = 100, 500, W2 at 500, W3 at 100, W3 at 10⁶ and kD = 500, and the `levels` rows (G9;
#          their problems' ours in the same directory)
#   t1b    tier 1 at D1: the other `node` rows
#   t1-cross    tier 1's crosscheck at T3 (t1a and t1b ran no `cross`)
#   t1a-levels  the `lv-*` rows' matches and timed builds again at D1 (Kathleen's first t1a matched them at T3)
#   a      T3: the `t1` rows (B6), `memory`, real charges, the dipoles, the rustfft φ step (A20)
#   b      T3: potentials only, B11, the accuracy rows M16, M22, M26 (real k), M18
#   c      T3: 8 vectors, M21 (with B24)
#   d      Laplace (B14, B15, and B15's sphere under Batched, T9's strategy), B16, W1 at kD = 1000
#   e      the plane wave at kD = 1000
#   m6     the M6's NEON accuracy (ours only, untimed) on the real-k accuracy rows closed on locust
#   m6-t1  the same on tier 1's rows new in CH9.1d
#   d2-grid (Kathleen, 4 nodes `small`), d2-ck, d2-yk, d2-cross, d2-laplace, m6-d2   CH9.1d2: FMM3D's grid of the Yukawa and
#          complex-k rows in four streams, their rows, the accuracy rows (M26 Yukawa, M33), B14/B15's sphere rows after
#          group G, and the M6's NEON accuracy on the accuracy rows
#   nodes2, nodes4   CH9.1b's multi-node rows at the closing defaults, ours only (Kathleen, a 4-node `small` job)
# Ours at two splits, the node's (CH9.1c2: 4 × 10 on Kathleen, 4 × 18 on locust) and one rank of every core; the
# crosscheck at the node's split. FMM3D's timed launches at REPEAT 1 (A and B). Other settings pass through (GATE=1 on
# locust).
set -u
root=$1
shift
here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
runs=$here/../ch9-1-runs.sh
if [ -n "${SLURM_JOB_ID:-}" ]; then
    node=4x10 whole=1x40
else
    node=4x18 whole=1x72
fi
GRID_DIR=${GRID_DIR:-$root/grid}
ALL='1 2 3 4 5 6'
T1A='w1-100|w1-500|w2-500|w3-100|w3u-500|lv-w1-100|lv-w1-500|lv-w3-100'
T1B='w1-(10|30|250)|w2-(10|30|100|250)|w3-(10|30)|w3u-200|(cube|sphere|plum|clus)-(1|10|100)'
A='t1-w1-100|t1-w3-30|t1-cube-10|t1-w2-100|mem-w1-500|mem-w2-500|mem-w3-100|mem-w3u|re-w1-100|re-w1-500|re-w3-100'
A=$A'|dp-w1-100|dp-w3-100|cd-w1-100|fft-w1-500|fft-w3-100'
B='pot-w1-100|pot-w1-500|pot-w3-100|b11-w1-10|b11-w1-30|b11-w1-100|b11-w2-10|b11-w2-30|b11-w2-100|b11-w3-10|b11-w3-30'
B=$B'|b11-pw-500|m16-350|m16-700|m22-100|m22-500|m26-re-30|m26-re-100|m18-30|m18-40|m18-250'
C='v8-w1-100|v8-w1-500|v8-w3-100|m21-750|m21-1000'
D='b14-cube|b14-sphere|b15-const|b16-w1-500|b16-w2-500|w1-1000'
E='pw-1000'
# The rows with `node` (their grid); v8-w1-500 apart (decision 7: no 3e-3 on Kathleen, killed at 188 GB in CH9.1a2a).
NODE_ROWS="$T1A|$T1B|re-w1-100|re-w1-500|re-w3-100|dp-w1-100|dp-w3-100|cd-w1-100|pot-w1-100|pot-w1-500|pot-w3-100"
NODE_ROWS=$NODE_ROWS'|b11-w1-10|b11-w1-30|b11-w1-100|b11-w2-10|b11-w2-30|b11-w2-100|b11-w3-10|b11-w3-30|b11-pw-500'
NODE_ROWS=$NODE_ROWS'|v8-w1-100|v8-w3-100|w1-1000|pw-1000'
MULTI='w1-500|w2-500|w3-100|w3u-200'
# CH9.1d2 (Yukawa and complex k, group D's defaults): the grid's four streams, the rows' steps.
D2_S1='ck-w1-500|ckc-w1-1|ckc-w1-10'
D2_S2='ckc-w1-500|ck-w1-1|ck-w1-10'
D2_S3='ck-w3-10|yk-w3-1|yk-w3-10|yk-w3-100'
D2_S4='yk-w1-1|yk-w1-10|yk-w1-100'
D2_NODE="$D2_S1|$D2_S2|$D2_S3|$D2_S4"
D2_CK='ck-w1-1|ck-w1-10|ck-w1-500|ck-w3-10|ckc-w1-1|ckc-w1-10|ckc-w1-500'
D2_YK='yk-w1-1|yk-w1-10|yk-w1-100|yk-w3-1|yk-w3-10|yk-w3-100'
D2_CROSS='m26-yk-10|m26-yk-100|m33-5|m33-10'

# `step <name> <eps> <rows> <stages…>`. SKIP (a regular expression on the ids) leaves rows out of a step whose rows are
# plain ids (a, b, c, d, e): locust's cut of 2026-12-18 (the user, through fmm-8a), SKIP='^(t1|m16|m18|m21|m22|m26)-' with
# SPLITS=4x18.
step() {
    local name=$1 eps=$2 rows=$3 kept
    shift 3
    if [ -n "${SKIP:-}" ] && [[ "$rows" != *"("* ]]; then
        kept=$(echo "$rows" | tr '|' '\n' | grep -Ev "$SKIP" | paste -sd'|' -)
        [ "$kept" = "$rows" ] || echo "== ch9-1d step $name: SKIP=$SKIP leaves out $(echo "$rows" | tr '|' '\n' | grep -E "$SKIP" | paste -sd' ' -)"
        [ -n "$kept" ] || { echo "== ch9-1d step $name: every row skipped"; return 0; }
        rows=$kept
    fi
    echo "== $(date '+%Y-%m-%d %H:%M:%S') ch9-1d step $name: EPS=$eps rows ^($rows)\$, stages $*"
    EPS=$eps TIER=$ALL ROWS="^($rows)\$" REPEAT=1 SPLITS=${SPLITS:-"$node $whole"} CROSS_SPLIT=${CROSS_SPLIT:-$node} \
        GRID_DIR=$GRID_DIR "$runs" "$root/$name" "$@"
}

for s in "$@"; do
    case "$s" in
    grid)
        EPS=D1 TIER=$ALL ROWS="^($NODE_ROWS)\$" IMPORT=${IMPORT:-} "$runs" "$root/grid" problems grid
        EPS=T3 TIER=$ALL ROWS='^(v8-w1-500)$' GRID=1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6,3e-7,1e-7,3e-8,1e-8,3e-9,1e-9 \
            "$runs" "$root/grid" problems grid
        ;;
    t1a) step t1a D1 "$T1A" problems ours eps time levels ;;
    t1b) step t1b D1 "$T1B" problems ours eps time ;;
    t1-cross)
        # Tier 1's crosscheck (`cross`), which t1a and t1b left out: every tier-1 `node` row at T3 (the core rows' CH9.1b
        # ran theirs under earlier defaults), its own directory.
        step t1-cross T3 "$(echo "$T1A|$T1B" | sed 's/|lv-w1-100|lv-w1-500|lv-w3-100//')" problems cross
        ;;
    t1a-levels)
        # Kathleen's first `t1a` ran before the stage `eps` honoured EPS (the `lv-*` rows matched at the matrix's T3,
        # 10⁻⁷'s match missing): their matches and timed builds again at D1, the node rows' lines of time-eps.txt kept.
        keep=$root/t1a/time-eps.txt
        cp "$keep" "$keep.t1a"
        step t1a D1 'lv-w1-100|lv-w1-500|lv-w3-100' eps levels
        { grep -v '^lv-' "$keep.t1a"; cat "$keep"; } > "$keep.new" && mv "$keep.new" "$keep"
        ;;
    a) step a T3 "$A" problems ours eps time t1 ;;
    b) step b T3 "$B" problems ours eps time cross ;;
    c) step c T3 "$C" problems ours eps time cross ;;
    d)
        step d T3 "$D" problems ours eps time boxes laplace
        # B15's comparison under Laplace's previous default (Batched, T9's): ours alone, its errors beside PlaneWave's.
        mkdir -p "$root/d"
        T9_DISTS=sphere T9_NS=1000000 T9_PS="8 12" T9_DENSITY=constant T9_STRATEGY=batched \
            OUT="$root/d/laplace-b15-const-batched" bash "$here/../../scaling/run.sh" t9-fmm3d \
            > "$root/d/laplace-b15-const-batched.log" 2>&1
        ;;
    e) step e T3 "$E" problems ours eps time ;;
    m6)
        # The M6 (NEON, ours only; the user, 2026-12-18, relayed by fmm-8a): the real-k accuracy rows closed on locust, the
        # defaults' box measure and §9.1's samples (`helmholtz_boxes --study single`), one launch at a time. A copy of the
        # matrix gives them the run `boxes`; m21-1000 (12.8 million points, 17-32 GB on Kathleen) does not fit the M6's
        # 24 GB, m16-700 and m21-750 run 10⁻³ and 10⁻⁶ only (10⁻⁸ 17.8 and 19.2 GB on Kathleen). The stage `boxes` takes
        # the rows whose problem file the store holds (`problems` writes them); FMM3D_ROOT names a directory for the store.
        m6_matrix=$root/m6-matrix.txt
        mkdir -p "$root"
        awk '$2 ~ /^(m16|m18|m21|m22|m26-re)-/ { $7 = "boxes"; sub(/:fastker/, "", $8) } { print }' \
            "$here/../ch9-1-matrix.txt" > "$m6_matrix"
        MATRIX=$m6_matrix BOXES_STUDY=single step m6 T3 'm22-100|m26-re-30|m26-re-100|m18-30|m18-40|m16-350|m22-500|m18-250' \
            problems boxes
        MATRIX=$m6_matrix BOXES_STUDY=single step m6 1e-3,1e-6 'm16-700|m21-750' problems boxes
        ;;
    m6-t1)
        # The M6's NEON accuracy on tier 1's rows new in CH9.1d (their crosscheck ran on Kathleen alone; locust's run was
        # cut, CH9.1d decision 8), as the step m6: the defaults' box measure and §9.1's samples, T3.
        m6_matrix=$root/m6-t1-matrix.txt
        mkdir -p "$root"
        awk '$1 == 1 && $7 == "node,cross" { $7 = "boxes" } { print }' "$here/../ch9-1-matrix.txt" > "$m6_matrix"
        MATRIX=$m6_matrix BOXES_STUDY=single step m6 T3 \
            'w1-30|w1-250|w2-30|w2-250|w3-30|w3u-500|cube-1|cube-100|sphere-1|sphere-100|plum-1|plum-100|clus-1|clus-100' \
            problems boxes
        ;;
    d2-grid)
        # CH9.1d2's FMM3D grid on a 4-node `small` job (the user, 2026-12-19: four streams by row): the problems on the
        # batch node, then one `srun` stream per node of the stage `grid` (FMM3D's driver, OpenMP: no MPI in a step),
        # then the stage `grid` once more on the batch node, every eps then held, for the tables grid-<id>.md.
        mapfile -t hosts < <(scontrol show hostnames "${SLURM_JOB_NODELIST:?a Slurm allocation}")
        EPS=T3 TIER=$ALL ROWS="^($D2_NODE)\$" "$runs" "$root/grid" problems
        i=0
        for rows in "$D2_S1" "$D2_S2" "$D2_S3" "$D2_S4"; do
            srun -N1 -n1 -c "${SLURM_CPUS_ON_NODE:-40}" --exclusive -w "${hosts[$((i % ${#hosts[@]}))]}" \
                env EPS=T3 TIER="$ALL" ROWS="^($rows)\$" "$runs" "$root/grid-d2-$i" grid > "$root/grid-d2-$i.log" 2>&1 &
            i=$((i + 1))
        done
        wait
        EPS=T3 TIER=$ALL ROWS="^($D2_NODE)\$" "$runs" "$root/grid" grid
        ;;
    d2-ck) step d2-ck T3 "$D2_CK" problems ours eps time ;;
    d2-yk) step d2-yk T3 "$D2_YK" problems ours eps time ;;
    d2-cross) step d2-cross T3 "$D2_CROSS" problems cross ;;
    d2-laplace)
        # Group G's Also (#426): B14's and B15's sphere rows rerun after its empty-box rule, and B15 under Batched again.
        step d2-laplace T3 'b14-sphere|b15-const' laplace
        T9_DISTS=sphere T9_NS=1000000 T9_PS="8 12" T9_DENSITY=constant T9_STRATEGY=batched \
            OUT="$root/d2-laplace/laplace-b15-const-batched" bash "$here/../../scaling/run.sh" t9-fmm3d \
            > "$root/d2-laplace/laplace-b15-const-batched.log" 2>&1
        ;;
    m6-d2)
        # The M6's NEON accuracy (ours only, untimed) on d2's grid rows, as the step m6.
        m6_matrix=$root/m6-d2-matrix.txt
        mkdir -p "$root"
        awk '$2 ~ /^(m26-yk|m33)-/ { $7 = "boxes" } { print }' "$here/../ch9-1-matrix.txt" > "$m6_matrix"
        MATRIX=$m6_matrix BOXES_STUDY=single step m6 T3 "$D2_CROSS" problems boxes
        ;;
    nodes2) NODES=2 SPLITS='80x1 8x10' step nodes2 T3 "$MULTI" problems ours ;;
    nodes4) NODES=4 SPLITS='160x1 16x10' step nodes4 T3 "$MULTI" problems ours ;;
    *)
        echo "ch9-1d-runs.sh: unknown step $s (grid t1a t1a-levels t1b t1-cross a b c d e m6 m6-t1 d2-grid d2-ck d2-yk d2-cross d2-laplace m6-d2 nodes2
            nodes4)" >&2
        exit 2
        ;;
    esac
done
