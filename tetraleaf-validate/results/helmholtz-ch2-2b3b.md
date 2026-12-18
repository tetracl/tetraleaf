# Helmholtz CH2.2b3b: every table family's build per level, cold and warm

Task: docs/helmholtz/tasks/CH2.2b3b.md (roadmap CH2.2b3b, the second half of CH2.2b3 and the last of
CH2.2, item 15 of the priority list; proposal §10 CH2.2, §6.3 "Table cache", §7 "Build cost").
The harness reports every family's build per level: the table "RCR tables by level" (CH2.2a) and the
new "M2L tables by level" of `helmholtz_accuracy` (`Row::family_tables`). Raw outputs are in
`~/projects/fmm-archive/kathleen/runs/ch2-2b3b/` (the launches, `cap256/`, `cap512/`, the jobs' logs).
The tables come from `tools/helmholtz/tasks/ch2-2b3b-tables.py`, the launches from
`tools/helmholtz/tasks/ch2-2b3b-runs.sh`.

## 0. Summary

- **Every family reported, bit for bit.** The harness now reports, per run, family and level, the
  parts built and reused, their thread-seconds, the level's MB and the store's MB after that
  family's build. The families are the waves, the matrices (Dense, Classes, Batched), the diagonal
  form and the RCR tables. With the store, all 40 runs' checksums equal the storeless launches'. All
  runs are within ε = 10⁻⁶: φ 3.6·10⁻⁸–6.9·10⁻⁸, ∇φ 5.6·10⁻⁸–1.7·10⁻⁷ (the largest in `smoke`).
- **The octave sweep under the defaults (§2).** W1's sphere has 10⁶ points; kD runs 62.5–1000.
  - From kD = 125 on, each warm run takes every part of levels 3–6 from the store: the diagonal
    form's 35 parts per level and the RCR translations. It builds only the new level 2: 35
    diagonal parts and 8 RCR parts.
  - The tables take 0.67–0.81× the cold launch's wall time at kD 125–1000. The build takes
    0.90–0.95× at kD 250–1000.
  - Level 2's diagonal parts are 70 % of a cold build's table thread-seconds at kD = 1000 (36.4 of
    52.2), so a sweep in octaves saves at most about a third of the tables.
  - Under these defaults the waves build two levels at kD = 62.5, and one of them is reused at 125.
    Batched takes no level, so the matrices are never built.
- **The same k again (§3).** A second build of kD = 1000 takes all 199 parts from the store, with
  zero thread-seconds. The tables take 0.29 s against 2.66 s cold (0.11×), and the build 2.24 s
  against 4.65 s (0.48×). The 0.29 s is the diagonal step outside its parts, not timed apart (the
  rule's class bounds at p = 241, or each level's assembly).
- **Every family's octave (§4).** Under Dense, Classes, Batched and PlaneWave named, at kD 62.5–500,
  each family's levels from 3 come from the store, as the RCR tables' do.
  - Batched's tables take 0.003 s against 0.611 s at kD = 125, and Classes' 0.058 s against 5.786 s
    at kD = 250.
  - A level that the dense budget newly admits (spent from the finest level up) is built cold.
    Examples: one of Dense's two levels at kD = 250, and Classes' new level 2 at kD = 125 (p = 41, 822 MB, 5.0 s).
- **A finding: a store capped below one operator's tables loses the octave (§5, question 1).**
  - With caps of 1,024 MiB and 512 MiB, the reuse is the uncapped store's. The store holds at most
    722 MB (10⁶ bytes; the cap is in MiB), and at 512 MiB eviction comes after the build has read
    its parts.
  - At 256 MiB the store supplies no part to kD = 1000. The 2 parts counted as reused are RCR level
    2's, shared within the build. Its tables take 2.73 s, against 2.63 s cold and 2.13 s uncapped.
  - The cause is in the operator, not in a single build. Each `build_in` call is one build of the
    store's LRU order: it reads its hits, then puts its misses, then evicts.
    - `operator_diagonal::select` calls `DiagonalM2l::build_in` and `Conversions::build_in` once
      per level, coarse first.
    - So level 2's insert (369 MB of new diagonal parts) evicts levels 3–6's parts before their own
      `build_in` calls run.
    - The same insert evicts the RCR tables' kD = 500 parts, which the RCR build, made later in one
      call over every level, would have read.
  - The remedy is one LRU build across the operator's families and levels, with eviction at its end:
    a store build spanning several `build_in` calls, and `select_tables` making one. An evicted part
    stays valid while a table holds its `Arc`. It touches `tetraleaf-tables`' store API and
    `tetraleaf-exec`. The store is opt-in, with no default cap (`HelmholtzFmmBuilder::table_store`),
    so only a store capped below one operator's tables meets this.

## 1. Setup

- **Machine.** Kathleen, one exclusive node per job (2 × 20 Cascade Lake cores, Xeon Gold 6248),
  `singlenode`, node-c11b-004 and node-c11b-013 excluded. One rank × 40 threads, BLAS threads 1,
  `--map-by slot:PE=40 --bind-to core`. Each job ran the release build of `helmholtz_accuracy` (at
  4f793de; the later commits change tests, docs, doc comments and scripts only), then the stages. Every launch exited 0:

  | Job | Node | Time (2026-11-29) | Stages |
  | --- | --- | --- | --- |
  | 677476 | node-c11b-048 | 10:49–10:52 | `smoke`, `real`, `repeat`, `capped` (1,024 MiB) |
  | 677477 | node-c11a-095 | 10:50–10:57 | `families` (Dense, Classes, Batched, PlaneWave) |
  | 677481 | node-c11b-032 | 11:00–11:01 | `capped` at 256 MiB and 512 MiB |

- **Workload.** W1's sphere at 10⁶ points (`w1:1000000`), the same points at every kD. The FMM's
  domain is therefore the same, and doubling kD doubles k̂₀ exactly: level l + 1 at 2k is level l
  at k for levels 3–6, and level 2 is new. ε = 10⁻⁶, gradients, §9.1's samples, complex charges.
  The tree has 7 levels at every kD.
- **Settings.**
  - `real`, `repeat`, `capped`: the library's defaults named (`--m2l auto-pw --diagonal auto
    --diagonal-build interpolated`, the V and W/X rules of the cost model).
  - `families`: `--m2l dense|classes|batched|planewave`, the other settings `Case::new`'s, as CH2.2a's
    `rotation` stage.
- **Launches.** Each sweep ran twice. The first launch used `--table-store 65536`: one store,
  warm from the second kD. The second launch had no store, so every kD was cold. Cold and warm are
  compared across launches, never within one (review 2026-11-24, B12). `capped` ran with the store
  alone; its cold launch is `real`'s.
- **Measures.**
  - "Tables s" sums the build's four table parts: the RCR tables, the matrices, the plane-wave tables
    and the diagonal tables (`TableTimings`, wall time, the slowest rank's).
  - "Thread-s" sums each built part's own clock over every family and level: an inflated measure on
    40 threads, as in CH2.2a.
  - "Built/reused" counts parts per family: RCR, waves, matrices, diagonal.
  - MB (10⁶ bytes) is a level's bytes summed over families. "Store MB" is the store after the run,
    which builds the RCR tables last. `--table-store` and `CAP_MB` are in MiB (2²⁰ bytes): 256 MiB is
    268.4 MB.

## 2. The octave sweep under the defaults (job 677476)

| kD | build s (store) | build s (cold) | tables s (store) | tables s (cold) | ÷ | RCR built/reused | waves | matrices | diagonal | thread-s (store) | thread-s (cold) | tables MB | store MB | checksums |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 1.140 | 1.143 | 0.037 | 0.035 | 1.06 | 82/6 | 2/0 | 0/0 | 92/0 | 0.754 | 0.774 | 15.7 | 15.38 | same |
| 125 | 1.163 | 1.167 | 0.044 | 0.060 | 0.73 | 8/80 | 0/1 | 0/0 | 35/92 | 1.206 | 1.536 | 21.5 | 24.60 | same |
| 250 | 1.287 | 1.353 | 0.131 | 0.196 | 0.67 | 8/80 | 0/0 | 0/0 | 35/127 | 3.458 | 5.570 | 50.8 | 54.95 | same |
| 500 | 1.670 | 1.861 | 0.484 | 0.652 | 0.74 | 8/16 | 0/0 | 0/0 | 35/140 | 11.117 | 16.304 | 187.2 | 174.11 | same |
| 1000 | 4.137 | 4.606 | 2.130 | 2.631 | 0.81 | 8/16 | 0/0 | 0/0 | 35/140 | 37.134 | 52.169 | 860.7 | 721.56 | same |

Per family and level at kD = 1000 (the warm run's parts, both launches' thread-seconds):

| family | level | k̂_l | p | q | built | reused | thread-s (store) | thread-s (cold) | MB |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| RCR | 0 | 500.007263 + 0.000000i | 0 | 0 | 2 | 2 | 0.0001 | 0.0002 | 0.00 |
| RCR | 1 | 250.003632 + 0.000000i | 0 | 0 | 4 | 0 | 0.1332 | 0.1660 | 151.18 |
| RCR | 2 | 125.001816 + 0.000000i | 241 | 241 | 2 | 2 | 0.8266 | 0.9743 | 178.29 |
| RCR | 3 | 62.500908 + 0.000000i | 129 | 129 | 0 | 4 | 0.0000 | 0.1762 | 27.91 |
| RCR | 4 | 31.250454 + 0.000000i | 71 | 71 | 0 | 4 | 0.0000 | 0.0340 | 4.82 |
| RCR | 5 | 15.625227 + 0.000000i | 41 | 41 | 0 | 4 | 0.0000 | 0.0027 | 0.99 |
| RCR | 6 | 7.812613 + 0.000000i | 26 | 26 | 0 | 0 | 0.0000 | 0.0000 | 0.00 |
| diagonal | 2 | 125.001816 + 0.000000i | 241 | 241 | 35 | 0 | 36.1741 | 36.4276 | 369.16 |
| diagonal | 3 | 62.500908 + 0.000000i | 129 | 129 | 0 | 35 | 0.0000 | 9.9290 | 91.27 |
| diagonal | 4 | 31.250454 + 0.000000i | 71 | 71 | 0 | 35 | 0.0000 | 2.9883 | 25.53 |
| diagonal | 5 | 15.625227 + 0.000000i | 41 | 41 | 0 | 35 | 0.0000 | 1.0342 | 8.23 |
| diagonal | 6 | 7.812613 + 0.000000i | 26 | 26 | 0 | 35 | 0.0000 | 0.4363 | 3.30 |

- **Which parts are built.** At each warm kD the diagonal form builds level 2's 35 parts (34
  classes and the conversions) and takes the 35 parts of each of levels 3–6 from the store. The RCR
  tables build level 2's 2 new parts, levels 0 and 1, and take levels 3–5's translations. Since
  CH2.2b1, no level builds RCR M2L tables here: every level from 2 takes all 34 classes.
- **Time.** At kD = 1000 the cold build's table thread-seconds are 52.2, of which level 2's
  diagonal parts are 36.4 (70 %) and levels 3–6's 14.4. The warm run saves those 14.4, plus the RCR
  levels' 0.21: 37.1 against 52.2 thread-seconds (0.71×). Its wall time is 2.13 against 2.63 s
  (0.81×). At kD 125–500 the warm tables take 0.67–0.74×.
- **Memory.** The tables of kD = 1000 hold 861 MB, against 1,842 MB of RCR tables alone in CH2.2a
  (before CH2.2b1 stopped building unread RCR M2L tables). The store after the sweep holds 722 MB:
  parts shared within a build are counted once.
- **Waves and matrices.** The waves take levels 5 and 6 at kD = 62.5 (2 parts), and their level 6
  at kD = 125 is level 5 of 62.5, reused. No level takes Batched under these defaults on W1, so the
  matrices family is empty in every run. §4 shows both families' reuse with their M2L named.

## 3. The same k again (job 677476, `repeat`)

| kD | build s (store) | build s (cold) | tables s (store) | tables s (cold) | ÷ | RCR built/reused | waves | matrices | diagonal | thread-s (store) | thread-s (cold) | tables MB | store MB | checksums |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1000 | 4.325 | 4.324 | 2.334 | 2.332 | 1.00 | 22/2 | 0/0 | 0/0 | 175/0 | 41.027 | 39.691 | 860.7 | 709.46 | same |
| 1000 (2) | 2.241 | 4.650 | 0.290 | 2.657 | 0.11 | 0/24 | 0/0 | 0/0 | 0/175 | 0.000 | 52.942 | 860.7 | 709.46 | same |

The second run takes all 199 parts from the store, with no thread-seconds. Its tables take 0.290 s,
all of them in the step "diagonal tables". That time is outside the parts: `diagonal::select` also
evaluates the rule's class bounds at each level's degree and assembles each level. The report does
not time these apart. The build is 0.48× the cold one; the rest of it is the plan, the routes and
the octree (1.6 s).

## 4. Every family's octave (job 677477)

`families-batched`:

| kD | build s (store) | build s (cold) | tables s (store) | tables s (cold) | ÷ | RCR built/reused | waves | matrices | diagonal | thread-s (store) | thread-s (cold) | tables MB | store MB | checksums |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 1.908 | 1.936 | 0.874 | 0.896 | 0.98 | 144/8 | 0/0 | 3/0 | 0/0 | 8.995 | 8.909 | 1003.6 | 1003.07 | same |
| 125 | 1.036 | 1.634 | 0.003 | 0.611 | 0.00 | 70/146 | 0/0 | 0/2 | 0/0 | 0.072 | 8.520 | 699.3 | 1028.78 | same |
| 250 | 1.583 | 1.881 | 0.560 | 0.856 | 0.65 | 70/146 | 0/0 | 1/1 | 0/0 | 8.358 | 12.368 | 1032.6 | 1688.42 | same |
| 500 | 1.300 | 1.824 | 0.236 | 0.765 | 0.31 | 23/208 | 0/0 | 0/1 | 0/0 | 3.331 | 12.147 | 926.3 | 1894.12 | same |

`families-classes`:

| kD | build s (store) | build s (cold) | tables s (store) | tables s (cold) | ÷ | RCR built/reused | waves | matrices | diagonal | thread-s (store) | thread-s (cold) | tables MB | store MB | checksums |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 1.868 | 1.867 | 0.825 | 0.819 | 1.01 | 20/4 | 0/0 | 6/0 | 0/0 | 1.530 | 1.522 | 220.8 | 220.56 | same |
| 125 | 6.088 | 6.772 | 5.035 | 5.739 | 0.88 | 8/16 | 0/0 | 2/4 | 0/0 | 9.486 | 10.804 | 1020.9 | 1043.77 | same |
| 250 | 1.085 | 6.799 | 0.058 | 5.786 | 0.01 | 70/18 | 0/0 | 0/5 | 0/0 | 1.085 | 11.703 | 1140.1 | 1172.65 | same |
| 500 | 1.263 | 7.009 | 0.239 | 5.964 | 0.04 | 23/80 | 0/0 | 0/4 | 0/0 | 3.323 | 15.709 | 1348.4 | 1378.35 | same |

`families-dense`:

| kD | build s (store) | build s (cold) | tables s (store) | tables s (cold) | ÷ | RCR built/reused | waves | matrices | diagonal | thread-s (store) | thread-s (cold) | tables MB | store MB | checksums |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 1.743 | 1.738 | 0.693 | 0.694 | 1.00 | 144/8 | 0/0 | 3/0 | 0/0 | 8.966 | 8.228 | 1003.6 | 1003.07 | same |
| 125 | 1.021 | 1.494 | 0.004 | 0.482 | 0.01 | 70/146 | 0/0 | 0/2 | 0/0 | 0.068 | 8.478 | 699.3 | 1028.78 | same |
| 250 | 1.487 | 1.738 | 0.443 | 0.696 | 0.64 | 70/146 | 0/0 | 1/1 | 0/0 | 8.281 | 12.484 | 1032.6 | 1688.42 | same |
| 500 | 1.279 | 1.691 | 0.236 | 0.666 | 0.35 | 23/208 | 0/0 | 0/1 | 0/0 | 3.179 | 12.355 | 926.3 | 1894.12 | same |

`families-planewave`:

| kD | build s (store) | build s (cold) | tables s (store) | tables s (cold) | ÷ | RCR built/reused | waves | matrices | diagonal | thread-s (store) | thread-s (cold) | tables MB | store MB | checksums |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 1.057 | 1.068 | 0.017 | 0.018 | 0.94 | 20/4 | 5/0 | 0/0 | 0/0 | 0.341 | 0.386 | 32.6 | 32.34 | same |
| 125 | 1.048 | 1.064 | 0.015 | 0.028 | 0.54 | 8/16 | 1/4 | 0/0 | 0/0 | 0.308 | 0.755 | 61.4 | 64.59 | same |
| 250 | 1.084 | 1.091 | 0.048 | 0.073 | 0.66 | 70/18 | 0/4 | 0/0 | 0/0 | 0.788 | 1.443 | 193.2 | 193.47 | same |
| 500 | 1.299 | 1.320 | 0.241 | 0.278 | 0.87 | 23/80 | 0/3 | 0/0 | 0/0 | 3.400 | 5.068 | 413.1 | 399.18 | same |

- **Dense and Batched** (the same matrices, levels 4–6 within the 1 GiB budget at kD = 62.5).
  - At kD = 125 both levels come from the store: 0.004 and 0.003 s against 0.482 and 0.611 s cold.
  - At kD = 250 the budget, spent from the finest level up, admits one level that no earlier run
    built: 1 part built, 1 reused, 0.64–0.65×.
  - At kD = 500, 0.31–0.35×.
- **Classes.** At kD = 125 the budget admits a new level 2 (k̂ = 15.6, p = 41, 822 MB; its matrices and
  the transforms of degree 41), which no earlier run had: 5.0 s of the 5.7. At kD = 250 and 500 every class level comes from the store: 0.01× and 0.04× the cold
  launch's tables.
- **PlaneWave.** The waves' levels from 3 are reused at every kD after the first: 1/4, 0/4 and 0/3
  built/reused. The tables take 0.54–0.87×, the new coarse RCR levels dominating at kD = 500.
- In every family stage the checksums equal the storeless launch's, and the errors are within ε.

## 5. A store capped below one operator's tables (jobs 677476, 677481)

`capped.md`:

| kD | built (capped) | reused (capped) | built (uncapped) | reused (uncapped) | tables s (capped) | tables s (uncapped) | tables s (cold) | store MB (capped) | store MB (uncapped) | checksums (cold) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 176 | 6 | 176 | 6 | 0.035 | 0.037 | 0.035 | 15.38 | 15.38 | same |
| 125 | 43 | 173 | 43 | 173 | 0.043 | 0.044 | 0.060 | 24.60 | 24.60 | same |
| 250 | 43 | 207 | 43 | 207 | 0.132 | 0.131 | 0.196 | 54.95 | 54.95 | same |
| 500 | 43 | 156 | 43 | 156 | 0.516 | 0.484 | 0.652 | 174.11 | 174.11 | same |
| 1000 | 43 | 156 | 43 | 156 | 2.112 | 2.130 | 2.631 | 721.56 | 721.56 | same |

`cap512/capped.md`:

| kD | built (capped) | reused (capped) | built (uncapped) | reused (uncapped) | tables s (capped) | tables s (uncapped) | tables s (cold) | store MB (capped) | store MB (uncapped) | checksums (cold) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 176 | 6 | 176 | 6 | 0.036 | 0.037 | 0.035 | 15.38 | 15.38 | same |
| 125 | 43 | 173 | 43 | 173 | 0.043 | 0.044 | 0.060 | 24.60 | 24.60 | same |
| 250 | 43 | 207 | 43 | 207 | 0.137 | 0.131 | 0.196 | 54.95 | 54.95 | same |
| 500 | 43 | 156 | 43 | 156 | 0.511 | 0.484 | 0.652 | 174.11 | 174.11 | same |
| 1000 | 43 | 156 | 43 | 156 | 2.134 | 2.130 | 2.631 | 529.93 | 721.56 | same |

`cap256/capped.md`:

| kD | built (capped) | reused (capped) | built (uncapped) | reused (uncapped) | tables s (capped) | tables s (uncapped) | tables s (cold) | store MB (capped) | store MB (uncapped) | checksums (cold) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 176 | 6 | 176 | 6 | 0.036 | 0.037 | 0.035 | 15.38 | 15.38 | same |
| 125 | 43 | 173 | 43 | 173 | 0.033 | 0.044 | 0.060 | 24.60 | 24.60 | same |
| 250 | 43 | 207 | 43 | 207 | 0.133 | 0.131 | 0.196 | 54.95 | 54.95 | same |
| 500 | 43 | 156 | 43 | 156 | 0.493 | 0.484 | 0.652 | 174.11 | 174.11 | same |
| 1000 | 197 | 2 | 43 | 156 | 2.725 | 2.130 | 2.631 | 267.04 | 721.56 | same |

- **1,024 MiB and 512 MiB.** The parts built and reused are the uncapped store's at every kD.
  - At 1,024 MiB nothing is evicted: the store's peak is 722 MB.
  - At 512 MiB (536.9 MB) the store ends at 530 MB. The eviction during kD = 1000 removed only parts
    already read.
- **256 MiB.** kD = 125–500 are unchanged, since their builds fit. At kD = 1000:
  - 197 parts are built and 2 reused, against 43 and 156 uncapped. The 2 are RCR level 2's parts
    shared within the build: the store supplies none. Every diagonal level and the RCR levels 3–5
    are built again (`cap256/capped.md`, "M2L tables by level").
  - The tables take 2.73 s: above the cold launch's 2.63 s, and 1.28× the uncapped store's 2.13 s.
- **Why.** `TableStore::insert` evicts at the end of each `build_in` call, after that call's own
  lookups. So a single build never loses its own hits; the loss is between the operator's builds.
  - `operator_diagonal::select` maps the levels in order and calls `DiagonalM2l::build_in` and then
    `Conversions::build_in` for each, every call its own build. Level 2's 35 new diagonal parts
    (369 MB) do not fit beside kD = 500's parts. Putting them evicts the least recently used parts,
    which are levels 3–6's, before those levels' calls look them up.
  - That insert also evicts the RCR tables' parts of kD = 500. The RCR build comes last, one call
    over every level, and finds its levels 3–5 gone.
  - A cap smaller than one operator's tables thus loses every reuse of the octave and adds the
    lookups' and evictions' cost.
- **A remedy (question 1).** One LRU build across the operator's families and levels: the store
  defers eviction until that build ends (a build spanning several `build_in` calls), and
  `select_tables` makes one.
  - An evicted part stays valid while a table holds its `Arc`. The reuse would then be the uncapped
    store's whatever the cap, and the cap would bound only what stays between operators.
  - It changes `tetraleaf-tables`' store API and `tetraleaf-exec`'s `select_tables`.
  - The store is opt-in, with no default cap (`HelmholtzFmmBuilder::table_store`), so only a store
    capped below one operator's tables meets this.

## 6. Questions

1. **The capped store's lost octave.** The recommendation is a follow-up task, CH2.2c: one LRU build
   across the operator's families and levels, with eviction at its end. The test would be the
   256 MiB sweep's kD = 1000 reusing what the uncapped store reuses, bit for bit. It changes
   `tetraleaf-tables`' store API and `tetraleaf-exec`'s `select_tables`. It belongs on the priority
   list in item 15, after CH2.2b3b and before CH2.3. The alternatives:
   - add it off the list;
   - document the cap's limit only (`TableStore`'s docs: a cap below one operator's tables reuses
     nothing across operators).

   Signed off 2026-11-29: "Q1 as recommended" (the user on #281): CH2.2c on the priority list in
   item 15, before CH2.3.

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
CAP_MB=1024 tools/helmholtz/tasks/ch2-2b3b-runs.sh <out> smoke real repeat capped families
CAP_MB=512 tools/helmholtz/tasks/ch2-2b3b-runs.sh <out>/cap512 capped
tools/helmholtz/tasks/ch2-2b3b-runs.sh <out>/cap256 capped              # CAP_MB 256, the default
python3 tools/helmholtz/tasks/ch2-2b3b-tables.py sweep <out> real
python3 tools/helmholtz/tasks/ch2-2b3b-tables.py sweep <out> repeat
python3 tools/helmholtz/tasks/ch2-2b3b-tables.py levels <out> real 1000
python3 tools/helmholtz/tasks/ch2-2b3b-tables.py families <out>
python3 tools/helmholtz/tasks/ch2-2b3b-tables.py capped <out> [cap512/capped.md | cap256/capped.md]
```
