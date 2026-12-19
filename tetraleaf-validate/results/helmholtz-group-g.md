# Helmholtz group G: CHA.14, CH4.0g, CH4.0k — Laplace's octree and plan build

Record `docs/helmholtz/tasks/group-g.md` (the plan, its decisions taken as recommended under the standing rule of 2026-12-17,
and the runs). Branch `tbetcke/h-group-g`. Machines: Kathleen (2 × 20 Cascade Lake, AVX-512; jobs 693833, 693838, 693839,
693840, 693844, 693849, 693852, c11b-004/013 excluded), locust (GH200, 72 Neoverse V2, NEON; GATE=1, other load ≤ 5 % of a
core in every gate line), the M6 (counts only, no timing), dps31 (CUDA, correctness). Release builds, BLAS threads 1, rustc
1.99.0. Raw outputs: `~/projects/fmm-archive/kathleen/logs/group-g/`, `~/projects/fmm-archive/locust/group-g/`,
`~/projects/fmm-archive/m6/logs/group-g/`. Tables: `tools/helmholtz/tasks/group-g-tables.py` (`map`, `build`, `empty`,
`d9build`) and `tools/helmholtz/tasks/cha-7c-d9.py` on the launches of `tools/helmholtz/tasks/group-g-runs.sh` and
`tools/helmholtz/tasks/cha-7c-d9.sh`.

## 0. Summary

- **CHA.14.** `Octree::new` and `repartition` no longer build the neighbour map, which no product crate reads; `neighbour_map()`
  builds it on first use (`OnceLock`). Measured first (decision 1): the map cost 0.57–0.94 of `Octree::new`'s time and 11–19 MB
  at N = 10⁶ on one rank, 0.13–0.42 and 10–32 MB per rank (0.8–1.9 GB in all) at 10⁸ on 80 ranks. The FMMs' octree step: W1 at
  kD = 500 0.34 → 0.29 s (Kathleen), 0.34 → 0.19 s (locust). Outputs unchanged (nothing reads it); the octree's tests and
  examples read the map as before.
- **CH4.0g.** Laplace's trees counted (§2): the sphere's surface leaves 52–55 % of its boxes empty and 79–83 % of its V entries
  naming one; the clusters 4–8 % of V, 15–18 % of W; the cube nothing; the Plummer sphere ≤ 0.4 %. The rule under Laplace's
  `FmmBuilder` (`empty_boxes`, the plan built once on the octree's box index) leaves out exact zeros only: the rule off's output
  as values (−0 = +0) on host, P ranks, CUDA and Metal. Timed (§3): the sphere's evaluation 0.62–0.83× and build 0.51–0.60×, the
  clusters' evaluation within the spread, the cube's plan the rule off's. **Laplace's default** since this group (decision 2).
- **CH4.0k.** The plan's local loops (the held keys' checks, each level's rows), the routes' leaf lookups and the points per
  leaf run on the FMM's pool (`PlanRules::pool`, `Redistribution::with_index_and_pool`), every collective on the calling thread,
  the outputs bit for bit (checksums equal to `main`'s at every ε and split). W1 at kD = 500's build at 1 × 40 0.18–0.19 of its
  one-core build on Kathleen (`main` 0.28–0.33), at 1 × 72 0.17–0.20 on locust (`main` 0.32–0.55: above the bound at 10⁻³).
- **D9** (§5): Laplace's build 0.28–0.33× `main`'s on every row of both machines; the evaluation within the spread after the
  plan's arrays were moved to the calling thread (0debc290) and, for the rows that still moved, at `-align-loops=64` on both
  sides (code placement, the reading of CH8.1d and CHA.5f).

## 1. CHA.14: the neighbour map (Kathleen job 693833, `neighbour_map_cost`, leaf size 64, three builds a launch)

| launch | N | distribution | ranks | run | held keys (max) | new (s) | map (s) | map / new | map MB (max) | map MB (sum) |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| map-cube-1e6-1 | 1000000 | cube | 1 | 0 | 37449 | 0.061 | 0.035 | 0.568 | 11.4 | 11.4 |
| map-cube-1e6-1 | 1000000 | cube | 1 | 1 | 37449 | 0.059 | 0.034 | 0.573 | 11.4 | 11.4 |
| map-cube-1e6-1 | 1000000 | cube | 1 | 2 | 37449 | 0.060 | 0.034 | 0.575 | 11.4 | 11.4 |
| map-cube-1e6-40 | 1000000 | cube | 40 | 0 | 3585 | 0.045 | 0.001 | 0.024 | 0.3 | 11.6 |
| map-cube-1e6-40 | 1000000 | cube | 40 | 1 | 3585 | 0.007 | 0.001 | 0.124 | 0.3 | 11.6 |
| map-cube-1e6-40 | 1000000 | cube | 40 | 2 | 3585 | 0.008 | 0.001 | 0.120 | 0.3 | 11.6 |
| map-cube-1e8-80 | 100000000 | cube | 80 | 0 | 56777 | 0.341 | 0.048 | 0.141 | 10.0 | 786.2 |
| map-cube-1e8-80 | 100000000 | cube | 80 | 1 | 56777 | 0.346 | 0.046 | 0.134 | 10.0 | 786.2 |
| map-cube-1e8-80 | 100000000 | cube | 80 | 2 | 56777 | 0.344 | 0.046 | 0.135 | 10.0 | 786.2 |
| map-plummer-1e6-1 | 1000000 | plummer | 1 | 0 | 60969 | 0.077 | 0.065 | 0.853 | 19.1 | 19.1 |
| map-plummer-1e6-1 | 1000000 | plummer | 1 | 1 | 60969 | 0.073 | 0.069 | 0.942 | 19.1 | 19.1 |
| map-plummer-1e6-1 | 1000000 | plummer | 1 | 2 | 60969 | 0.073 | 0.069 | 0.938 | 19.1 | 19.1 |
| map-plummer-1e6-40 | 1000000 | plummer | 40 | 0 | 6081 | 0.018 | 0.002 | 0.104 | 0.5 | 17.8 |
| map-plummer-1e6-40 | 1000000 | plummer | 40 | 1 | 6081 | 0.013 | 0.002 | 0.137 | 0.5 | 17.8 |
| map-plummer-1e6-40 | 1000000 | plummer | 40 | 2 | 6081 | 0.014 | 0.002 | 0.129 | 0.5 | 17.8 |
| map-plummer-1e8-80 | 100000000 | plummer | 80 | 0 | 155449 | 0.621 | 0.259 | 0.418 | 31.9 | 1871.8 |
| map-plummer-1e8-80 | 100000000 | plummer | 80 | 1 | 155449 | 0.671 | 0.224 | 0.333 | 31.9 | 1871.8 |
| map-plummer-1e8-80 | 100000000 | plummer | 80 | 2 | 155449 | 0.576 | 0.223 | 0.386 | 31.9 | 1871.8 |

"new" is `Octree::new` without the map (this branch); "map" the first `neighbour_map()` call, which `Octree::new` included before.
Decision 1's rule (≥ 1 % of the time or ≥ 10 MB per rank at either N) holds everywhere: the map stays lazy.

## 2. CH4.0g: the empty boxes of Laplace's trees (the M6, `empty_box_counts`, N = 10⁶, sources = targets, one rank)

All levels summed; left out = the entries the empty-box rule removes; every row's sums equal the plan's own `EmptyBoxes`.

| tree | leaf size | boxes | empty boxes | leaves | empty leaves | V | V left out | W | W left out | X | X left out | M2M | M2M left out |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cube | 64 | 37449 | 0 (0.0 %) | 32768 | 0 (0.0 %) | 6039504 | 0 (0.0 %) | 0 | 0 (0.0 %) | 0 | 0 (0.0 %) | 37448 | 0 (0.0 %) |
| cube | 128 | 37449 | 0 (0.0 %) | 32768 | 0 (0.0 %) | 6039504 | 0 (0.0 %) | 0 | 0 (0.0 %) | 0 | 0 (0.0 %) | 37448 | 0 (0.0 %) |
| sphere | 64 | 155593 | 84908 (54.6 %) | 136144 | 80235 (58.9 %) | 14863716 | 12397198 (83.4 %) | 1294488 | 1070115 (82.7 %) | 1294488 | 570060 (44.0 %) | 155592 | 84908 (54.6 %) |
| sphere | 128 | 45985 | 23821 (51.8 %) | 40237 | 22814 (56.7 %) | 4411122 | 3476374 (78.8 %) | 345208 | 298656 (86.5 %) | 345208 | 147835 (42.8 %) | 45984 | 23821 (51.8 %) |
| plummer | 64 | 60481 | 116 (0.2 %) | 52921 | 116 (0.2 %) | 9401754 | 14720 (0.2 %) | 200298 | 681 (0.3 %) | 200298 | 14 (0.0 %) | 60480 | 116 (0.2 %) |
| plummer | 128 | 29745 | 113 (0.4 %) | 26027 | 113 (0.4 %) | 4540296 | 14084 (0.3 %) | 104948 | 217 (0.2 %) | 104948 | 0 (0.0 %) | 29744 | 113 (0.4 %) |
| clusters | 64 | 71897 | 3863 (5.4 %) | 62910 | 3589 (5.7 %) | 10369002 | 460120 (4.4 %) | 310429 | 45866 (14.8 %) | 310429 | 26308 (8.5 %) | 71896 | 3863 (5.4 %) |
| clusters | 128 | 34569 | 2964 (8.6 %) | 30248 | 2773 (9.2 %) | 4493160 | 338132 (7.5 %) | 191603 | 35295 (18.4 %) | 191603 | 19790 (10.3 %) | 34568 | 2964 (8.6 %) |

## 3. CH4.0g: the rule timed (`scaling --empty-boxes off|on`, Laplace f64, N = 10⁶, ten evaluations, three launches each)

Kathleen 1 × 40 (job 693838):

| distribution | p | eval off ms (spread) | eval on ms (spread) | on ÷ off | build off ms | build on ms | build on ÷ off | left out V, W, X, M2M |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| clusters | 3 | 119.1 (7.8) | 119.6 (9.7) | 1.004 | 1356.6 | 1016.3 | 0.749 | 497426,47215,27337,4132 |
| clusters | 6 | 197.0 (8.1) | 196.4 (12.1) | 0.997 | 1487.9 | 1156.5 | 0.777 | 497426,47215,27337,4132 |
| clusters | 8 | 271.6 (14.4) | 273.3 (9.9) | 1.006 | 1329.6 | 1014.4 | 0.763 | 497426,47215,27337,4132 |
| cube | 3 | 84.9 (4.5) | 82.7 (3.6) | 0.973 | 880.1 | 723.7 | 0.822 | 0,0,0,0 |
| cube | 6 | 124.2 (6.9) | 134.5 (6.4) | 1.083 | 1009.1 | 859.6 | 0.852 | 0,0,0,0 |
| cube | 8 | 166.4 (23.4) | 166.8 (8.8) | 1.002 | 899.1 | 730.4 | 0.812 | 0,0,0,0 |
| sphere | 3 | 114.6 (8.6) | 95.2 (8.3) | 0.830 | 1737.9 | 916.6 | 0.527 | 12405896,1070779,569213,84904 |
| sphere | 6 | 208.3 (22.0) | 143.2 (10.1) | 0.687 | 1927.6 | 1054.2 | 0.547 | 12405896,1070779,569213,84904 |
| sphere | 8 | 325.0 (15.6) | 244.1 (22.6) | 0.751 | 1769.6 | 899.1 | 0.508 | 12405896,1070779,569213,84904 |

Kathleen, the cube's p = 6 row repeated (job 693839) and at 2 × 20, one rank per socket (job 693840):

| distribution | p | eval off ms (spread) | eval on ms (spread) | on ÷ off | build off ms | build on ms | build on ÷ off | left out V, W, X, M2M |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| cube | 6 | 126.8 (5.7) | 144.9 (29.8) | 1.143 | 1013.7 | 861.7 | 0.850 | 0,0,0,0 |

| distribution | p | eval off ms (spread) | eval on ms (spread) | on ÷ off | build off ms | build on ms | build on ÷ off | left out V, W, X, M2M |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| cube | 6 | 118.2 (4.5) | 119.6 (1.1) | 1.012 | 706.0 | 599.7 | 0.849 | 0,0,0,0 |
| sphere | 6 | 188.2 (2.0) | 117.5 (2.1) | 0.624 | 1181.3 | 704.5 | 0.596 | 12405896,1070779,569213,84904 |

locust 1 × 72:

| distribution | p | eval off ms (spread) | eval on ms (spread) | on ÷ off | build off ms | build on ms | build on ÷ off | left out V, W, X, M2M |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| clusters | 3 | 63.4 (0.2) | 63.1 (0.6) | 0.994 | 785.1 | 637.8 | 0.812 | 497426,47215,27337,4132 |
| clusters | 6 | 93.3 (1.6) | 89.7 (0.3) | 0.961 | 834.7 | 689.3 | 0.826 | 497426,47215,27337,4132 |
| clusters | 8 | 104.0 (0.8) | 103.6 (0.9) | 0.996 | 786.4 | 638.0 | 0.811 | 497426,47215,27337,4132 |
| cube | 3 | 47.9 (0.8) | 47.6 (0.7) | 0.994 | 503.2 | 446.1 | 0.887 | 0,0,0,0 |
| cube | 6 | 64.5 (0.6) | 64.5 (0.2) | 1.000 | 554.3 | 501.3 | 0.904 | 0,0,0,0 |
| cube | 8 | 71.5 (0.8) | 70.8 (0.9) | 0.991 | 510.7 | 455.2 | 0.891 | 0,0,0,0 |
| sphere | 3 | 53.8 (0.4) | 44.3 (0.1) | 0.824 | 1007.4 | 568.9 | 0.565 | 12405896,1070779,569213,84904 |
| sphere | 6 | 91.4 (0.0) | 56.5 (0.5) | 0.618 | 1056.4 | 613.6 | 0.581 | 12405896,1070779,569213,84904 |
| sphere | 8 | 125.7 (1.5) | 97.1 (0.6) | 0.772 | 1019.9 | 582.1 | 0.571 | 12405896,1070779,569213,84904 |

Reading (decision 2, set before the runs): the sphere's evaluation faster beyond the spread on both machines; the cube within
the spread on locust and at 2 × 20 on Kathleen. The cube's 1 × 40 p = 6 row on Kathleen (1.08–1.14×) runs the rule off's plan
(asserted by `check_empty_boxes` where nothing is left out): placement of one rank over two sockets (CH4.3f), a deviation of
reading recorded with its margin. The rule is Laplace's default.

## 4. CH4.0k: W1 at kD = 500's build by part (`helmholtz_accuracy --settings defaults`, median of three launches, s)

Kathleen (job 693838; `main` dfaeba7b, the branch ed7d70fb):

| tree | ε | split | launches | build s (median) | ÷ one core | domain s | octree s | routes s | counts s | plan s | shapes s | operator s | replan s | evaluator s | cut s | pool s | checksum |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| main | 1e-3 | 1x1 | 3 | 7.909 | 1.00 | 0.064 | 0.341 | 0.493 | 0.390 | 0.693 | 0.005 | 5.842 | 0.000 | 0.023 | 0.000 | 0.007 | same |
| main | 1e-3 | 1x40 | 3 | 2.576 | 0.33 | 0.067 | 0.338 | 0.499 | 0.389 | 0.692 | 0.005 | 0.502 | 0.000 | 0.023 | 0.000 | 0.012 | same |
| main | 1e-6 | 1x1 | 3 | 9.695 | 1.00 | 0.064 | 0.338 | 0.493 | 0.391 | 0.696 | 0.005 | 7.627 | 0.000 | 0.022 | 0.000 | 0.007 | same |
| main | 1e-6 | 1x40 | 3 | 2.774 | 0.29 | 0.065 | 0.337 | 0.497 | 0.386 | 0.690 | 0.005 | 0.700 | 0.000 | 0.022 | 0.000 | 0.012 | same |
| main | 1e-8 | 1x1 | 3 | 10.568 | 1.00 | 0.064 | 0.339 | 0.490 | 0.463 | 0.748 | 0.002 | 8.388 | 0.000 | 0.007 | 0.000 | 0.007 | same |
| main | 1e-8 | 1x40 | 3 | 2.952 | 0.28 | 0.067 | 0.338 | 0.495 | 0.395 | 0.753 | 0.002 | 0.820 | 0.000 | 0.007 | 0.000 | 0.010 | same |
| branch | 1e-3 | 1x1 | 3 | 7.757 | 1.00 | 0.072 | 0.287 | 0.489 | 0.376 | 0.708 | 0.004 | 5.743 | 0.000 | 0.022 | 0.000 | 0.007 | same |
| branch | 1e-3 | 1x40 | 3 | 1.507 | 0.19 | 0.074 | 0.288 | 0.182 | 0.206 | 0.170 | 0.004 | 0.498 | 0.000 | 0.023 | 0.000 | 0.011 | same |
| branch | 1e-6 | 1x1 | 3 | 9.499 | 1.00 | 0.072 | 0.292 | 0.489 | 0.376 | 0.716 | 0.004 | 7.474 | 0.000 | 0.021 | 0.000 | 0.007 | same |
| branch | 1e-6 | 1x40 | 3 | 1.682 | 0.18 | 0.074 | 0.288 | 0.182 | 0.205 | 0.159 | 0.004 | 0.663 | 0.000 | 0.023 | 0.000 | 0.011 | same |
| branch | 1e-8 | 1x1 | 3 | 10.397 | 1.00 | 0.073 | 0.287 | 0.489 | 0.457 | 0.766 | 0.002 | 8.266 | 0.000 | 0.007 | 0.000 | 0.006 | same |
| branch | 1e-8 | 1x40 | 3 | 1.859 | 0.18 | 0.074 | 0.287 | 0.182 | 0.214 | 0.187 | 0.002 | 0.841 | 0.000 | 0.007 | 0.000 | 0.011 | same |

locust (`main` 9390844a, the branch 90fffafb):

| tree | ε | split | launches | build s (median) | ÷ one core | domain s | octree s | routes s | counts s | plan s | shapes s | operator s | replan s | evaluator s | cut s | pool s | checksum |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| main | 1e-3 | 1x1 | 3 | 5.112 | 1.00 | 0.023 | 0.338 | 0.363 | 0.337 | 1.465 | 0.009 | 2.481 | 0.000 | 0.066 | 0.000 | 0.000 | same |
| main | 1e-3 | 1x72 | 3 | 2.827 | 0.55 | 0.024 | 0.336 | 0.364 | 0.338 | 1.480 | 0.009 | 0.182 | 0.000 | 0.063 | 0.000 | 0.002 | same |
| main | 1e-6 | 1x1 | 3 | 5.889 | 1.00 | 0.023 | 0.338 | 0.364 | 0.338 | 1.480 | 0.009 | 3.247 | 0.000 | 0.064 | 0.000 | 0.000 | same |
| main | 1e-6 | 1x72 | 3 | 2.915 | 0.49 | 0.024 | 0.334 | 0.365 | 0.338 | 1.492 | 0.009 | 0.266 | 0.000 | 0.061 | 0.000 | 0.002 | same |
| main | 1e-8 | 1x1 | 3 | 4.847 | 1.00 | 0.023 | 0.204 | 0.312 | 0.333 | 0.417 | 0.003 | 3.514 | 0.000 | 0.017 | 0.000 | 0.000 | same |
| main | 1e-8 | 1x72 | 3 | 1.552 | 0.32 | 0.024 | 0.205 | 0.314 | 0.295 | 0.418 | 0.003 | 0.252 | 0.000 | 0.016 | 0.000 | 0.002 | same |
| branch | 1e-3 | 1x1 | 3 | 4.959 | 1.00 | 0.023 | 0.191 | 0.360 | 0.327 | 1.462 | 0.009 | 2.491 | 0.000 | 0.067 | 0.000 | 0.000 | same |
| branch | 1e-3 | 1x72 | 3 | 0.994 | 0.20 | 0.024 | 0.190 | 0.109 | 0.166 | 0.227 | 0.009 | 0.184 | 0.000 | 0.063 | 0.000 | 0.002 | same |
| branch | 1e-6 | 1x1 | 3 | 5.754 | 1.00 | 0.023 | 0.191 | 0.363 | 0.327 | 1.493 | 0.009 | 3.260 | 0.000 | 0.065 | 0.000 | 0.000 | same |
| branch | 1e-6 | 1x72 | 3 | 1.076 | 0.19 | 0.023 | 0.188 | 0.108 | 0.166 | 0.226 | 0.009 | 0.267 | 0.000 | 0.061 | 0.000 | 0.002 | same |
| branch | 1e-8 | 1x1 | 3 | 4.827 | 1.00 | 0.023 | 0.170 | 0.310 | 0.336 | 0.425 | 0.003 | 3.516 | 0.000 | 0.017 | 0.000 | 0.000 | same |
| branch | 1e-8 | 1x72 | 3 | 0.813 | 0.17 | 0.024 | 0.166 | 0.101 | 0.144 | 0.083 | 0.003 | 0.249 | 0.000 | 0.016 | 0.000 | 0.002 | same |

The acceptance (≤ 0.5 of the one-core build at 1 × 40 and 1 × 72): met on both (0.18–0.20, 0.17–0.20). Left serial: the octree
(3.7 % of the one-core build on Kathleen: below decision 4's 5 %).

## 5. D9 (tetraleaf-bench, cube N = 10⁶, every core, A `main` 9390844a, five runs a side, A B B A A B B A A B)

First set (B fe36686a, the plan's arrays from the first range's buffers), the untimed evaluation:

Kathleen (job 693844):

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 56.22, 56.07, 56.06, 54.63, 55.66 | 55.69, 53.92, 57.00, 53.60, 55.92 | 1.60 | -0.37 (-0.7%) | yes | overlap | yes |
| f32 | 6 | Batched (auto) | 85.69, 82.47, 81.55, 82.96, 81.37 | 81.87, 82.37, 80.25, 81.61, 80.50 | 4.31 | -0.86 (-1.0%) | yes | overlap | yes |
| f32 | 6 | Classes (classes) | 240.37, 244.78, 239.35, 239.12, 241.29 | 261.62, 261.61, 257.59, 258.03, 257.09 | 5.66 | +17.66 (+7.3%) | **no** | apart, branch slower | yes |
| f32 | 6 | Dense (dense) | 165.01, 165.06, 164.14, 165.24, 163.95 | 165.43, 165.83, 168.27, 165.20, 163.48 | 1.29 | +0.42 (+0.3%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 269.49, 277.86, 269.14, 271.96, 268.26 | 281.44, 291.29, 279.98, 281.76, 281.77 | 9.60 | +12.27 (+4.6%) | **no** | apart, branch slower | yes |
| f32 | 8 | PlaneWave (auto) | 107.08, 108.03, 106.70, 107.84, 107.39 | 108.28, 106.37, 110.20, 108.47, 110.65 | 1.33 | +1.08 (+1.0%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 88.18, 90.16, 86.90, 86.22, 89.71 | 90.19, 90.38, 93.42, 89.77, 88.26 | 3.93 | +2.01 (+2.3%) | yes | overlap | yes |
| f64 | 6 | Batched (auto) | 126.20, 120.34, 124.66, 121.35, 129.38 | 136.59, 130.45, 132.65, 136.67, 135.24 | 9.04 | +10.58 (+8.5%) | **no** | apart, branch slower | yes |
| f64 | 6 | Batched (off) | 130.28, 128.81, 128.56, 134.17, 133.73 | 135.28, 134.57, 134.64, 131.08, 132.95 | 5.60 | +4.28 (+3.3%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 362.50, 363.18, 366.73, 360.16, 362.95 | 371.60, 374.68, 377.97, 371.67, 370.93 | 6.57 | +8.72 (+2.4%) | **no** | apart, branch slower | yes |
| f64 | 6 | Dense (dense) | 293.22, 292.40, 290.96, 297.54, 291.06 | 311.82, 303.92, 307.03, 299.80, 299.19 | 6.58 | +11.52 (+3.9%) | **no** | apart, branch slower | yes |
| f64 | 6 | Rotation (rotation) | 326.34, 332.57, 328.67, 328.95, 330.77 | 336.32, 336.46, 341.71, 344.08, 339.34 | 6.22 | +10.38 (+3.2%) | **no** | apart, branch slower | yes |
| f64 | 8 | PlaneWave (auto) | 168.29, 168.95, 169.18, 162.94, 160.68 | 168.59, 170.85, 164.23, 165.02, 178.63 | 8.50 | +0.30 (+0.2%) | yes | overlap | yes |

locust:

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 24.91, 25.21, 25.18, 24.84, 25.16 | 25.76, 25.51, 25.94, 25.54, 25.86 | 0.37 | +0.60 (+2.4%) | **no** | apart, branch slower | yes |
| f32 | 6 | Batched (auto) | 34.06, 34.94, 34.20, 34.65, 34.65 | 34.84, 34.38, 34.64, 35.11, 34.79 | 0.88 | +0.14 (+0.4%) | yes | overlap | yes |
| f32 | 6 | Classes (classes) | 72.73, 72.80, 72.66, 72.83, 73.14 | 71.96, 72.28, 72.50, 72.11, 72.93 | 0.48 | -0.52 (-0.7%) | faster beyond | overlap | yes |
| f32 | 6 | Dense (dense) | 54.75, 54.84, 54.52, 54.17, 54.88 | 55.30, 55.10, 54.76, 54.87, 54.77 | 0.71 | +0.12 (+0.2%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 71.60, 72.39, 72.76, 72.24, 71.96 | 70.84, 71.58, 70.51, 71.84, 71.02 | 1.16 | -1.22 (-1.7%) | faster beyond | overlap | yes |
| f32 | 8 | PlaneWave (auto) | 38.12, 38.37, 38.36, 37.89, 38.37 | 38.59, 38.33, 38.94, 38.43, 38.49 | 0.48 | +0.13 (+0.3%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 48.27, 47.67, 47.61, 48.03, 47.59 | 48.09, 48.19, 49.31, 48.95, 48.44 | 0.67 | +0.77 (+1.6%) | **no** | overlap | yes |
| f64 | 6 | Batched (auto) | 65.11, 64.87, 65.40, 65.54, 65.25 | 66.60, 66.42, 66.43, 66.41, 66.27 | 0.67 | +1.17 (+1.8%) | **no** | apart, branch slower | yes |
| f64 | 6 | Batched (off) | 64.72, 65.51, 64.72, 65.10, 65.75 | 66.38, 66.73, 66.40, 66.48, 66.50 | 1.03 | +1.37 (+2.1%) | **no** | apart, branch slower | yes |
| f64 | 6 | Classes (classes) | 113.68, 115.04, 113.33, 113.48, 115.40 | 116.00, 114.83, 115.49, 115.36, 115.30 | 2.07 | +1.68 (+1.5%) | yes | overlap | yes |
| f64 | 6 | Dense (dense) | 101.36, 101.31, 101.48, 101.14, 102.11 | 103.39, 101.89, 102.77, 101.96, 103.09 | 0.97 | +1.41 (+1.4%) | **no** | overlap | yes |
| f64 | 6 | Rotation (rotation) | 94.39, 94.27, 94.46, 94.33, 94.49 | 96.27, 96.63, 97.18, 95.28, 96.14 | 0.22 | +1.87 (+2.0%) | **no** | apart, branch slower | yes |
| f64 | 8 | PlaneWave (auto) | 71.36, 72.21, 71.33, 71.75, 71.71 | 73.12, 73.11, 72.91, 72.93, 73.57 | 0.88 | +1.39 (+1.9%) | **no** | apart, branch slower | yes |

Second set (B 0debc290: every array of the plan allocated on the calling thread):

Kathleen (job 693849):

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 55.16, 55.30, 56.02, 54.92, 53.21 | 55.37, 55.41, 54.94, 55.54, 55.39 | 2.81 | +0.22 (+0.4%) | yes | overlap | yes |
| f32 | 6 | Batched (auto) | 80.44, 79.07, 78.28, 79.70, 81.21 | 79.38, 81.12, 78.91, 80.28, 80.75 | 2.93 | +0.58 (+0.7%) | yes | overlap | yes |
| f32 | 6 | Classes (classes) | 239.84, 240.21, 239.11, 239.08, 237.64 | 255.79, 254.82, 255.46, 255.29, 255.61 | 2.56 | +16.36 (+6.8%) | **no** | apart, branch slower | yes |
| f32 | 6 | Dense (dense) | 162.57, 161.11, 159.74, 159.86, 162.68 | 160.46, 160.34, 157.74, 160.44, 161.50 | 2.93 | -0.67 (-0.4%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 270.59, 269.31, 274.35, 272.07, 272.77 | 272.88, 275.67, 272.78, 271.72, 272.80 | 5.05 | +0.73 (+0.3%) | yes | overlap | yes |
| f32 | 8 | PlaneWave (auto) | 108.29, 105.51, 108.91, 105.73, 106.31 | 107.85, 111.53, 107.78, 107.73, 109.69 | 3.40 | +1.54 (+1.4%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 88.37, 89.14, 90.53, 88.87, 88.64 | 86.61, 90.55, 86.03, 89.71, 87.31 | 2.16 | -1.56 (-1.8%) | yes | overlap | yes |
| f64 | 6 | Batched (auto) | 127.79, 126.52, 126.51, 123.35, 128.49 | 122.82, 133.17, 130.37, 133.82, 121.38 | 5.14 | +3.84 (+3.0%) | yes | overlap | yes |
| f64 | 6 | Batched (off) | 124.92, 126.27, 130.66, 127.61, 128.76 | 134.00, 131.99, 134.19, 129.80, 130.21 | 5.74 | +4.38 (+3.4%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 351.54, 357.21, 355.11, 354.35, 352.68 | 365.31, 367.31, 373.88, 370.52, 375.97 | 5.68 | +16.17 (+4.6%) | **no** | apart, branch slower | yes |
| f64 | 6 | Dense (dense) | 283.96, 284.00, 288.48, 288.78, 284.97 | 295.50, 300.70, 295.16, 294.55, 297.73 | 4.82 | +10.53 (+3.7%) | **no** | apart, branch slower | yes |
| f64 | 6 | Rotation (rotation) | 329.21, 326.71, 332.64, 329.66, 332.49 | 332.92, 332.65, 337.12, 336.14, 336.71 | 5.93 | +6.48 (+2.0%) | **no** | apart, branch slower | yes |
| f64 | 8 | PlaneWave (auto) | 164.73, 161.49, 170.03, 161.77, 161.52 | 171.30, 175.70, 163.03, 163.45, 170.09 | 8.54 | +8.32 (+5.1%) | yes | overlap | yes |

locust:

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 3 | Batched (auto) | 25.46, 25.07, 25.57, 25.31, 24.98 | 25.48, 25.01, 25.35, 25.17, 25.32 | 0.59 | +0.01 (+0.0%) | yes | overlap | yes |
| f32 | 6 | Batched (auto) | 34.62, 34.03, 34.62, 34.22, 34.44 | 34.74, 34.10, 34.15, 34.38, 34.05 | 0.59 | -0.29 (-0.8%) | yes | overlap | yes |
| f32 | 6 | Classes (classes) | 72.78, 73.36, 72.88, 75.33, 72.91 | 72.70, 72.54, 72.94, 72.64, 73.11 | 2.55 | -0.21 (-0.3%) | yes | overlap | yes |
| f32 | 6 | Dense (dense) | 54.10, 54.50, 54.65, 54.24, 54.21 | 54.16, 54.15, 54.72, 54.60, 54.37 | 0.54 | +0.14 (+0.3%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 72.19, 72.06, 72.23, 71.80, 72.10 | 72.70, 72.82, 72.44, 72.40, 72.59 | 0.43 | +0.49 (+0.7%) | **no** | apart, branch slower | yes |
| f32 | 8 | PlaneWave (auto) | 38.37, 38.45, 39.00, 38.53, 38.44 | 38.63, 38.71, 38.09, 38.08, 38.45 | 0.63 | +0.00 (+0.0%) | yes | overlap | yes |
| f64 | 3 | Batched (auto) | 47.94, 47.43, 47.99, 48.03, 47.45 | 47.91, 47.70, 47.64, 48.18, 48.33 | 0.60 | -0.03 (-0.1%) | yes | overlap | yes |
| f64 | 6 | Batched (auto) | 65.38, 65.00, 64.76, 65.60, 65.08 | 65.24, 65.06, 65.12, 65.61, 65.24 | 0.84 | +0.16 (+0.2%) | yes | overlap | yes |
| f64 | 6 | Batched (off) | 65.23, 64.79, 65.37, 65.35, 65.49 | 65.09, 65.05, 65.11, 65.19, 65.46 | 0.70 | -0.23 (-0.4%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 115.10, 115.40, 115.55, 117.96, 116.15 | 115.59, 113.47, 114.19, 118.06, 114.48 | 2.86 | -1.07 (-0.9%) | yes | overlap | yes |
| f64 | 6 | Dense (dense) | 101.47, 101.51, 100.66, 102.47, 102.39 | 100.50, 100.34, 102.11, 100.73, 101.57 | 1.81 | -0.78 (-0.8%) | yes | overlap | yes |
| f64 | 6 | Rotation (rotation) | 93.59, 94.34, 94.00, 93.45, 93.91 | 96.28, 95.18, 95.56, 95.87, 96.91 | 0.88 | +1.95 (+2.1%) | **no** | apart, branch slower | yes |
| f64 | 8 | PlaneWave (auto) | 71.98, 72.41, 72.28, 71.72, 72.12 | 71.56, 71.42, 71.13, 72.47, 72.65 | 0.69 | -0.56 (-0.8%) | yes | overlap | yes |

The rows still moving, both sides at `-C llvm-args=-align-loops=64` (Kathleen job 693852; locust):

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 6 | Classes (classes) | 252.37, 244.79, 243.97, 249.38, 245.24 | 244.41, 245.92, 244.18, 243.40, 244.56 | 8.40 | -0.83 (-0.3%) | yes | overlap | yes |
| f32 | 6 | Dense (dense) | 161.61, 161.67, 160.90, 165.63, 163.92 | 160.36, 163.60, 161.72, 162.29, 162.86 | 4.73 | +0.62 (+0.4%) | yes | overlap | yes |
| f32 | 6 | Rotation (rotation) | 296.19, 296.85, 297.15, 294.25, 297.20 | 292.64, 293.98, 294.96, 294.25, 291.74 | 2.96 | -2.87 (-1.0%) | yes | overlap | yes |
| f64 | 6 | Classes (classes) | 371.57, 376.62, 376.31, 375.45, 378.60 | 372.47, 373.27, 368.79, 372.84, 373.45 | 7.03 | -3.47 (-0.9%) | yes | overlap | yes |
| f64 | 6 | Dense (dense) | 299.78, 306.80, 301.26, 301.71, 302.25 | 300.61, 299.91, 295.20, 299.41, 301.67 | 7.02 | -1.80 (-0.6%) | yes | overlap | yes |
| f64 | 6 | Rotation (rotation) | 335.39, 337.23, 342.01, 338.09, 340.14 | 336.04, 334.33, 333.20, 338.05, 337.52 | 6.63 | -2.05 (-0.6%) | yes | overlap | yes |

| precision | p | strategy (part) | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | ranges | errors equal |
| --- | ---: | --- | --- | --- | ---: | ---: | --- | --- | --- |
| f32 | 6 | Rotation (rotation) | 72.67, 72.57, 73.10, 73.03, 72.69 | 71.89, 71.88, 72.28, 71.65, 72.34 | 0.53 | -0.80 (-1.1%) | faster beyond | apart, branch faster | yes |
| f64 | 6 | Rotation (rotation) | 96.11, 95.76, 96.29, 97.22, 96.73 | 98.07, 97.69, 97.16, 97.17, 96.96 | 1.46 | +0.88 (+0.9%) | yes | overlap | yes |

The build column (`group-g-tables.py d9build`), second set, Kathleen then locust:

| part | precision | p | strategy | A median s | A spread s | B median s | B − A s | D9 |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | --- |
| auto | f32 | 3 | Batched | 2.528 | 0.116 | 0.726 | -1.802 | passes |
| auto | f32 | 6 | Batched | 2.598 | 0.028 | 0.838 | -1.760 | passes |
| auto | f32 | 8 | PlaneWave | 2.495 | 0.056 | 0.704 | -1.791 | passes |
| auto | f64 | 3 | Batched | 2.500 | 0.048 | 0.719 | -1.781 | passes |
| auto | f64 | 6 | Batched | 2.613 | 0.088 | 0.827 | -1.786 | passes |
| auto | f64 | 8 | PlaneWave | 2.482 | 0.063 | 0.712 | -1.770 | passes |
| classes | f32 | 6 | Classes | 2.515 | 0.053 | 0.729 | -1.786 | passes |
| classes | f64 | 6 | Classes | 2.507 | 0.032 | 0.722 | -1.785 | passes |
| dense | f32 | 6 | Dense | 2.629 | 0.023 | 0.859 | -1.770 | passes |
| dense | f64 | 6 | Dense | 2.629 | 0.041 | 0.826 | -1.803 | passes |
| off | f64 | 6 | Batched | 2.645 | 0.019 | 0.861 | -1.784 | passes |
| rotation | f32 | 6 | Rotation | 2.516 | 0.040 | 0.717 | -1.799 | passes |
| rotation | f64 | 6 | Rotation | 2.513 | 0.048 | 0.714 | -1.799 | passes |

| part | precision | p | strategy | A median s | A spread s | B median s | B − A s | D9 |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | --- |
| auto | f32 | 3 | Batched | 1.520 | 0.022 | 0.449 | -1.071 | passes |
| auto | f32 | 6 | Batched | 1.569 | 0.050 | 0.482 | -1.087 | passes |
| auto | f32 | 8 | PlaneWave | 1.518 | 0.085 | 0.430 | -1.088 | passes |
| auto | f64 | 3 | Batched | 1.533 | 0.040 | 0.434 | -1.099 | passes |
| auto | f64 | 6 | Batched | 1.565 | 0.058 | 0.480 | -1.085 | passes |
| auto | f64 | 8 | PlaneWave | 1.519 | 0.029 | 0.430 | -1.089 | passes |
| classes | f32 | 6 | Classes | 1.539 | 0.047 | 0.454 | -1.085 | passes |
| classes | f64 | 6 | Classes | 1.533 | 0.037 | 0.433 | -1.100 | passes |
| dense | f32 | 6 | Dense | 1.587 | 0.017 | 0.496 | -1.091 | passes |
| dense | f64 | 6 | Dense | 1.580 | 0.040 | 0.483 | -1.097 | passes |
| off | f64 | 6 | Batched | 1.595 | 0.012 | 0.494 | -1.101 | passes |
| rotation | f32 | 6 | Rotation | 1.537 | 0.056 | 0.448 | -1.089 | passes |
| rotation | f64 | 6 | Rotation | 1.532 | 0.060 | 0.435 | -1.097 | passes |

Every error equal between the sides in every set. D9 passes: the evaluation within the spread or faster once code placement
is separated, the build 0.28–0.33× `main`'s.

## 5a. CH4.0g's other checks, the device and the ranks

- **The output under the rule.** `mpi_exec`'s `check_empty_boxes` (every scenario and precision): the rule's output the rule
  off's as values (−0 = +0), two evaluations, 8 threads overlapped and the one-rank FMM bit for bit, the plan the rule off's
  where nothing is left out; at 1, 2 and 4 ranks on the M6 and at 8 on Kathleen (opt-level 1), at 1 and 2 ranks with CUDA on dps31 (21 and 24
  device comparisons, the rule off's values, with the rule as the default). Metal: `device_metal`'s sphere scenario (134,926
  V entries left out on one rank: the rule off's values; within 3.3·10⁻⁷ of the host).
- **The work cut's counts.** `cost::block_weights` prices the plan it is given, so on a tree with empty boxes the rows the rule
  leaves out are no longer priced and the second cut may move blocks; only the partition depends on it, and the output on P ranks
  stays the one-rank FMM's bit for bit (`check_one_rank` under the rule, `mpi_exec`'s work-weighted-cut scenario, `invariance`).
- **The device tuner's pair buckets.** The device picks a GEMM per level call by its shape (`DeviceGemm::Auto`) or, with a
  tuning cache, by a pair-count bucket (`tune::bucket`): the rule lowers a level's pairs, so a device FMM may resolve another
  GEMM than with the rule off, and its output is then within the device path's bounds rather than the rule off's values. The
  guarantee is stated per resolved choice (`FmmBuilder::empty_boxes`, tetraleaf-exec `CLAUDE.md`); `device_tune` and
  `device_cuda` pass on dps31 with the rule on.
- **Batched's columns per read.** `check_batched` runs under the rule in every scenario (Batched bit for bit Dense in its
  separate mode); on the cube (D9's Batched rows) nothing is left out, so Batched's blocks are `main`'s; on the sphere its rows
  are shorter and its evaluation 0.62–0.83× (Batched is the `auto` strategy at p = 3 and 6, §3).
- **The ranks.** `mpi_exec` at 8 ranks (Kathleen job 693872: passed, 34 s) and the ignored `multi_rank` in release at 2, 4 and 8
  (Kathleen jobs 693901, 693872: passed in 3,757, 3,410 and 3,291 s; `main` at 2 ranks 3,832 s, job 693902): the test's length is
  `main`'s, longer than its documented 30 min (CHA.23). On the M6 the three launches ran oversubscribed past 30 min.
- **D9 on the M6** is not run: no timed run on the M6 (the user, 2026-12-12; D9 amended the same day): locust and Kathleen only.

## 6. What it leaves

- CH9.1d's B14/B15 Laplace sphere rows (fmm-solo-ch9-1d: the build at p = 8 2.75× p = 12's): rerun after this group; an "Also"
  on CH9.1d.
- The octree's construction stays serial (below decision 4's threshold); the counts' all-to-all-v and the box counts' exchange
  are communication.
