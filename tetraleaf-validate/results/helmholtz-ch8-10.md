# Per-node versus private plane-wave tables (CH8.10)

## Recommendation

Extend `NodeTables::Auto` to plane-wave tables (`PlaneWaveM2l`). Multi-rank
nodes share one copy per active wave level across node ranks; single-rank
jobs retain private storage, and explicit `NodeTables::PerRank` remains
available. Before entering any wave collective, the node compares the root
wavenumber, level degrees, selected precisions, and effective Yukawa halving
across all ranks on the node (`same_waves`). Incompatible layouts fall back
to private wave tables across that node. Every measured layout was
compatible, and no selection or rank-dependent price change is needed.

The node leader builds each selected wave level once and publishes its
lengths, counts, and numerical tables through three shared MPI windows
(complex quadrature nodes, real angles, and scalar table/shift values). Each
rank reconstructs its local block indices from the published counts without
repeating the Bessel search. `PlaneWaveM2l::build_report` records logical
bytes and build/reuse counts on the node leader and zero on non-leaders,
matching the other per-node table families. Scratch, index data, and
evaluation buffers stay process-local.

For wave-heavy jobs, start with two or four ranks per node and threads across
the remaining cores: even with shared wave tables, 1 rank per core still
duplicates halo waves and work (`40 × 1` W3 forced waves took 23.69 s vs
13.50 s at `2 × 20`; `72 × 1` took 10.58 s vs 5.37 s at `4 × 18`, build plus
one evaluation). For W1 at defaults, `40 × 1` and `72 × 1` are competitive,
so measure the target workload before fixing a layout.

## Experiment

Group C §3 `ranks` matrix at `kD = 500`, random complex charges, one vector,
`f64`, with gradients, on an exclusive 40-core Xeon Gold 6248 node and a
quiet 72-core GH200 Neoverse-V2 node (pinned release environment, core
binding, one BLAS/OpenMP thread). W3 has 1,000,000 points and W1 has
1,989,437 points. Both sides ran `--settings defaults --levels --node-tables node`
to hold all other table families fixed across private vs shared waves, across
defaults, forced waves (`--diagonal off`), and forced form (`--diagonal-costs form`).

All 72 matched launch pairs agreed on checksums and per-level M2L choices and
met ε in both φ and ∇φ. For forced waves, full output exports verified all
318,647,936 `f64` words per side bit for bit in input order across all 24
private-vs-shared pairs and across all four layouts within each host class
([A5-bits](m1/A5-bits)). Per-rank construction records confirmed one build
per active wave level per node under sharing versus one per rank under
private tables, zero reuse on fresh builds, and zero builds on inactive
levels (for example, W3 level 4 held 41,717,040 logical bytes per copy).

## Results

Level 4 outgoing wave thread-ms per distinct source (maximum waves seconds ×
threads × 1,000 / maximum rank-local sources including ghosts), comparing
private → shared (`1f8d1c59`), the final replay after review fixes
(`0f81dd45`), and the discarded first prototype that resolved shared window
slices inside inner coefficient loops:

| Ranks × threads | W3 10⁻⁸ (`1f8d1c59`) | W1 10⁻⁶ (`1f8d1c59`) | W1 10⁻⁸ (`1f8d1c59`) | Final ratios (`0f81dd45`) | Discarded prototype |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 × 40 | 7.950 → 7.850 (0.987×) | 5.608 → 5.773 (1.029×) | 8.514 → 8.727 (1.025×) | 0.958, 0.934, 0.926 | 2.609, 2.555, 2.728 |
| 2 × 20 | 8.670 → 8.318 (0.959×) | 5.609 → 5.849 (1.043×) | 8.121 → 8.417 (1.036×) | 1.001, 0.967, 1.017 | 2.522, 2.601, 2.620 |
| 4 × 10 | 12.208 → 8.700 (0.713×) | 6.543 → 6.018 (0.920×) | 12.030 → 11.204 (0.931×) | 0.737, 0.821, 0.965 | 1.998, 2.302, 1.939 |
| 40 × 1 | 24.831 → 13.621 (0.549×) | 10.385 → 5.954 (0.573×) | 18.508 → 9.436 (0.510×) | 0.534, 0.533, 0.513 | 1.325, 1.351, 1.183 |
| 1 × 72 | 3.178 → 2.833 (0.891×) | 2.415 → 2.070 (0.857×) | 3.123 → 3.071 (0.983×) | 0.890, 0.876, 1.035 | 2.720, 2.588, 2.939 |
| 2 × 36 | 3.115 → 2.850 (0.915×) | 2.157 → 2.016 (0.935×) | 2.956 → 2.979 (1.008×) | 0.912, 0.968, 0.946 | 2.849, 2.829, 2.987 |
| 4 × 18 | 3.194 → 2.831 (0.886×) | 2.113 → 2.004 (0.948×) | 3.013 → 3.098 (1.028×) | 0.887, 0.981, 0.992 | 2.813, 2.805, 2.986 |
| 72 × 1 | 11.283 → 6.515 (0.577×) | 4.241 → 1.967 (0.464×) | 7.382 → 2.830 (0.383×) | 0.522, 0.471, 0.385 | 1.642, 1.433, 1.191 |

Hoisting shared window slice resolution outside inner coefficient loops
eliminated the 1.2–3.0× prototype penalty without changing operation order.
Final median per-source ratios were 0.930 on AVX-512 and 0.901 on NEON
(0.51–0.53× at `40 × 1` and 0.39–0.52× at `72 × 1`; worst single-launch
increase +3.5% on W1 `10⁻⁸` at `1 × 72`). Median build-plus-one-evaluation
ratios (defaults / waves / form) were 0.992 / 1.008 / 0.989 on AVX-512 and
0.994 / 0.995 / 0.995 on NEON.

The M1 gate live replay at `b5d976dc` (Slurm job 694703 on Xeon Gold 6248 and
quiet GH200 Neoverse-V2) reproduced all 24 shared layouts bit for bit against
[A5-bits](m1/A5-bits) with one wave-table copy per node at level 4. Post-T5
A4 selection replays at both `0f81dd45` and `b5d976dc` are recorded in
[helmholtz-ch4-7d.md](helmholtz-ch4-7d.md).

## Reproduction

Compare private waves (`953d437f`, with only the validation harness export
change overlaid) against shared waves on separate trees and target
directories (Slurm jobs 694348, 694350, 694357, 694381; quiet GH200):

```sh
export CARGO_TARGET_DIR=target/$SIDE CARGO_BUILD_JOBS=4
cargo build --locked --release -p tetraleaf-validate --example helmholtz_accuracy
M1_WAVES=1 tools/helmholtz/tasks/group-c-runs.sh "$OUT/$SIDE" ranks \
    "$CARGO_TARGET_DIR/release/examples/helmholtz_accuracy"
python3 tools/helmholtz/tasks/ch8-10.py "$OUT"
M1_RESULTS="$OUT" cargo test -p tetraleaf-validate --test m1 -- m1_node_waves
M1_RESULTS="$OUT" cargo test -p tetraleaf-validate --test m1 -- --ignored --exact node_waves_live
```
