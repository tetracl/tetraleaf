# Helmholtz CH2.2c: one store build per operator

Task plan: `docs/helmholtz/tasks/CH2.2c.md`. Roadmap: CH2.2c (H2, priority item 15, before CH2.3).
The defect: `tetraleaf-validate/results/helmholtz-ch2-2b3b.md` §5. A store capped below one
operator's tables (256 MiB) supplied no part to kD = 1000, because each `build_in` call was one
build of the store's least-recently-used order. The diagonal form makes two such calls per level,
coarse first, so level 2's new parts evicted levels 3–6's and the RCR tables' parts before those
levels' calls read them.

## 0. Summary

- **The change.** `TableStore::begin_build` (`tetraleaf-tables`) opens a store build. While it is
  open, every `build_in` takes one number of the LRU order and evicts nothing. The store evicts
  once, when the outermost guard drops. `select_tables` (`tetraleaf-exec`) holds one store build over
  the waves', the matrices', the diagonal form's and the RCR tables' builds.
  `HelmholtzFmm::table_store_bytes` gives the store after it, and the harness's "store MB" of the
  RCR table reads it.
- **The acceptance.** The capped sweep reuses at every kD what the uncapped store reuses (§2). At
  kD = 1000 it builds 43 parts and reuses 156, against CH2.2b3b's 197 and 2. Its checksums equal the
  cold launch's at every kD. After each kD the store is within its cap: 263.9 MB of 268.4 MB at
  kD = 1000.
- **Memory.** Inside the operator's build the store held up to 543 MB at kD = 1000: kD = 500's parts
  plus kD = 1000's new ones. The new parts are held by the operator's tables anyway, so what the store
  alone keeps alive stays within the cap. Rank 0's peak resident was 8,008 MB capped against 8,006 MB
  uncapped.
- **Times.** Reported only. The capped tables take 2.22 s at kD = 1000, the same as the uncapped
  store's 2.22 s (CH2.2b3b: 2.73 s capped, 2.13 s uncapped). The cold launch takes 2.62 s.

## 1. Setup

- **Machine.** Kathleen job 677498 on node-c11a-023, 2026-11-29 13:07–13:11, `singlenode`, nodes
  c11b-004 and c11b-013 excluded. One rank × 40 threads, BLAS threads 1, `--map-by slot:PE=40
  --bind-to core`. The job built `helmholtz_accuracy` in release at cec8199, then ran
  `tools/helmholtz/tasks/ch2-2b3b-runs.sh <out> real capped`. All three launches exited 0. The later
  commits change docs and records, and `ClassM2l::build_in`'s own store build. No run here reaches
  that build: the defaults build no matrices on W1 (CH2.2b3b §2).
- **Workload.** CH2.2b3b's: W1's sphere at 10⁶ points (`w1:1000000`), the same points at every kD,
  so level l + 1 at 2k is level l at k. kD 62.5, 125, 250, 500, 1000; ε = 10⁻⁶; gradients; §9.1's
  samples; complex charges. The library's defaults are named (`--m2l auto-pw --diagonal auto
  --diagonal-build interpolated`, the V and W/X rules of the cost model).
- **Launches.**
  - `real-store`: one store of 65,536 MiB, which never evicts on a node.
  - `real-cold`: no store.
  - `capped`: one store of 256 MiB (268.4 MB).

  Each kD after the first builds warm from the kD before it. Counts and checksums decide. Times are
  compared across launches only (review 2026-11-24, B12).
- **Measures.** As in CH2.2b3b §1:
  - "built/reused" counts parts over every family;
  - "store MB" is the store after the run (since this task, after the operator's store build and
    its eviction);
  - "tables s" is the four table parts' wall time;
  - MB is 10⁶ bytes.

## 2. The capped sweep (`ch2-2b3b-tables.py capped`)

| kD | built (capped) | reused (capped) | built (uncapped) | reused (uncapped) | tables s (capped) | tables s (uncapped) | tables s (cold) | store MB (capped) | store MB (uncapped) | checksums (cold) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 176 | 6 | 176 | 6 | 0.036 | 0.033 | 0.034 | 15.38 | 15.38 | same |
| 125 | 43 | 173 | 43 | 173 | 0.046 | 0.043 | 0.079 | 24.60 | 24.60 | same |
| 250 | 43 | 207 | 43 | 207 | 0.139 | 0.131 | 0.213 | 54.95 | 54.95 | same |
| 500 | 43 | 156 | 43 | 156 | 0.491 | 0.492 | 0.659 | 174.11 | 174.11 | same |
| 1000 | 43 | 156 | 43 | 156 | 2.218 | 2.217 | 2.615 | 263.91 | 721.56 | same |

- **kD = 125–500.** As in CH2.2b3b, these builds fit the cap: nothing is evicted.
- **kD = 1000.** Inside the operator's build, level 2's 35 new diagonal parts no longer evict
  kD = 500's parts.
  - Every diagonal level from 3 and the RCR translations of levels 3–6 come from the store, as in
    the uncapped store (per level: `capped.md`, "M2L tables by level" and "RCR tables by level").
  - The family rows' "store MB" is the store after each family's build, inside the operator's build.
    After the diagonal form it reads 543.27 MB, above the cap. The eviction at the build's end
    brings the store to 263.91 MB.
- **CH2.2b3b at the same cap**, for comparison: 197 built and 2 reused at kD = 1000, tables 2.73 s.

## 3. The uncapped sweep (`ch2-2b3b-tables.py sweep … real`)

Reported only, as a check that the uncapped store is CH2.2b3b's.

| kD | build s (store) | build s (cold) | tables s (store) | tables s (cold) | ÷ | RCR built/reused | waves | matrices | diagonal | thread-s (store) | thread-s (cold) | tables MB | store MB | checksums |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 62.5 | 1.143 | 1.130 | 0.033 | 0.034 | 0.97 | 82/6 | 2/0 | 0/0 | 92/0 | 0.677 | 0.693 | 15.7 | 15.38 | same |
| 125 | 1.162 | 1.204 | 0.043 | 0.079 | 0.54 | 8/80 | 0/1 | 0/0 | 35/92 | 1.195 | 2.162 | 21.5 | 24.60 | same |
| 250 | 1.280 | 1.352 | 0.131 | 0.213 | 0.62 | 8/80 | 0/0 | 0/0 | 35/127 | 3.459 | 6.043 | 50.8 | 54.95 | same |
| 500 | 1.701 | 1.846 | 0.492 | 0.659 | 0.75 | 8/16 | 0/0 | 0/0 | 35/140 | 11.107 | 16.081 | 187.2 | 174.11 | same |
| 1000 | 4.178 | 4.581 | 2.217 | 2.615 | 0.85 | 8/16 | 0/0 | 0/0 | 35/140 | 37.694 | 48.390 | 860.7 | 721.56 | same |

The parts built and reused, the bytes and the store's sizes are CH2.2b3b's (job 677476) at every kD.
Within one operator the parts now share one LRU number, so a capped store keeps a different subset
after the build. An unbounded store keeps every part either way.

## Reproduction

```sh
cargo build --release -p tetraleaf-validate --example helmholtz_accuracy
tools/helmholtz/tasks/ch2-2b3b-runs.sh <out> real capped          # CAP_MB 256, the default
python3 tools/helmholtz/tasks/ch2-2b3b-tables.py capped <out>
python3 tools/helmholtz/tasks/ch2-2b3b-tables.py sweep <out> real
```

The outputs are in `~/projects/fmm-archive/kathleen/runs/ch2-2c/`, with the job's log.
