# Helmholtz CH8.3: the translations above level 2

Record `docs/helmholtz/tasks/CH8.3.md` (the plan, with the reading fixed before the runs). Runs by
`tools/helmholtz/tasks/ch8-3-runs.sh`, tables by `tools/helmholtz/tasks/ch8-3-tables.py`; raw outputs in
`~/projects/fmm-archive/kathleen/ch8-3/` (outside the repository). Reproduce (`<B>` a `helmholtz_accuracy` built at the
branch's base, `<A>` one built on the branch, both `cargo build --release -p tetraleaf-validate --example
helmholtz_accuracy`; `<R>` an out-dir):

```sh
tools/helmholtz/tasks/ch8-3-runs.sh <B> <A> <R> 40 before-w1k500 after-w1k500 after-w1k1000 before-w1k1000
tools/helmholtz/tasks/ch8-3-tables.py <R>
```

**Machine.** Kathleen: Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores and 192 GB per node, Open MPI 4.1.6, BLAS threads
1, one rank per core (`--map-by ppr:20:socket:PE=1 --bind-to core`).
- The runs: job 693257, one node (node-c11a-020, with `--exclude=node-c11b-004,node-c11b-013`), 2026-12-16
  17:32–17:34 UTC, 87 s; four launches, every one exit 0.
- The builds: `<B>` by job 693255 at `225bcd35` (`origin/main`, CH7.6's merge) and `<A>` by job 693256 at `570d7ae0`.

**Settings.**
- Every launch under the library's every default (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost
  --diagonal-build interpolated --pruning default --node-tables auto --global-assignment default --multipole-buffers
  default --top-bytes default`).
- The harness's flags: `--work --levels --top --evaluations 1 --node-memory 20` (the node's peak `Pss`, sampled).
- The cases: W1 at ε = 10⁻⁶, kD = 500 and 1000 (N = 1.99 M and 7.96 M; CH8.0c3's cases, as the *Done when* names
  them). One launch per binary and case.
- "RCR MB by level" is `--levels`' table "RCR tables by level", the largest rank's: under the default tables per node
  (`NodeTables::Auto`, per node at 40 ranks) the node's one copy.
- The seconds are the table "Translations and leaf expansions", the slowest rank's level calls, with M2M and L2L each
  *into* the row's level.

## Summary

- **Left out.**
  - Levels 0 and 1 have no V list, and in any octree no W source or X target, so no output reads a multipole formed by
    the M2M into them, and every local there is zero.
  - The translations into and out of them are now left out, tables and calls. The first far level is counted on the
    plan and agreed over the ranks; it is 2 on both cases.
  - W1 at kD = 1000: level 1's 151.2 MB go, the two octant y-block sets of degree max(q₁, p₂) = 241. The RCR tables drop
    from 363.5 to 212.3 MB per node.
  - kD = 500: 23.4 MB go, 57.4 → 34.0 MB.
  - Every other level's tables are the same bytes.
- **Bits.** The checksums are the same before and after: kD = 1000 `674f1ef4da0032c2`, kD = 500 `43c84381e23db8ea`, both
  CH8.0c3's and CH8.1d's. The errors are within ε at the samples (kD = 1000: φ 5.92·10⁻⁸, ∇φ 9.93·10⁻⁸ relative ℓ2).
- **The level calls.**
  - The M2M into level 1 took 0.818 s at kD = 1000 and 0.060 s at kD = 500, the slowest rank's. That is a rotation of
    64 children at degree 241 into an expansion of degree 0.
  - The L2L into level 2 took 0.094 and 0.013 s.
  - Both are 0 after (they ran on the ranks that own the coarse boxes' global M2M and L2L rows).
  - The tables' build ("RCR tables s") fell from 1.100 to 0.913 s and from 0.153 to 0.126 s. Level 1's block sets were
    the build's largest parts (CH8.0c3's report §4).
- **Memory.** The node's peak `Pss` fell by 0.143 GB (41.481 → 41.338) at kD = 1000 and 0.019 GB at kD = 500, about the
  tables' one copy per node removed. Per rank (`NodeTables::PerRank`) it would be 40 × 151 MB = 6.0 GB per node, but per
  node is the default.
- **Times, reported only.**
  - One launch each, so no decision rests on them. Evaluation 14.50 → 12.89 s at kD = 1000 and 2.47 → 2.34 s at
    kD = 500; build 4.22 → 3.99 s and 1.07 → 0.98 s.
  - The deeper levels' translations moved by 10–25 % between the launches although their calls are the same. That is
    launch-to-launch spread on Kathleen (one launch per setting), not this change.

## The table

| case | nodes × ranks | RCR MB by level before | RCR MB by level after | levels 0–1 MB before | levels 0–1 MB after | MB before | MB after | RCR tables s before | RCR tables s after | Pss peak GB before | Pss peak GB after | checksum | bits | left out |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 kD = 1000, 10⁻⁶ | 1 × 40 | 1: 151.2, 2: 178.3, 3: 27.9, 4: 4.8, 5: 1.0, 6: 0.3 | 2: 178.3, 3: 27.9, 4: 4.8, 5: 1.0, 6: 0.3 | 151.2 | 0.0 | 363.5 | 212.3 | 1.100 | 0.913 | 41.481 | 41.338 | 674f1ef4da0032c2 | same | yes |
| W1 kD = 500, 10⁻⁶ | 1 × 40 | 1: 23.4, 2: 27.9, 3: 4.8, 4: 1.0, 5: 0.3 | 2: 27.9, 3: 4.8, 4: 1.0, 5: 0.3 | 23.4 | 0.0 | 57.4 | 34.0 | 0.153 | 0.126 | 12.808 | 12.789 | 43c84381e23db8ea | same | yes |

The translations' level calls (s, the slowest rank's; M2M and L2L into the row's level):

| case | level | M2M s before | M2M s after | L2L s before | L2L s after |
| --- | --- | --- | --- | --- | --- |
| W1 kD = 1000, 10⁻⁶ | 0 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| W1 kD = 1000, 10⁻⁶ | 1 | 0.8183 | 0.0000 | 0.0001 | 0.0000 |
| W1 kD = 1000, 10⁻⁶ | 2 | 0.9499 | 0.8210 | 0.0940 | 0.0000 |
| W1 kD = 1000, 10⁻⁶ | 3 | 0.3866 | 0.3206 | 1.4670 | 1.2710 |
| W1 kD = 1000, 10⁻⁶ | 4 | 0.2455 | 0.2027 | 0.4430 | 0.3566 |
| W1 kD = 1000, 10⁻⁶ | 5 | 0.2182 | 0.1792 | 0.2832 | 0.2157 |
| W1 kD = 1000, 10⁻⁶ | 6 | 0.2005 | 0.1696 | 0.2482 | 0.1855 |
| W1 kD = 1000, 10⁻⁶ | 7 | 0.0000 | 0.0000 | 0.2314 | 0.1736 |
| W1 kD = 500, 10⁻⁶ | 0 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| W1 kD = 500, 10⁻⁶ | 1 | 0.0603 | 0.0000 | 0.0000 | 0.0000 |
| W1 kD = 500, 10⁻⁶ | 2 | 0.1275 | 0.1083 | 0.0134 | 0.0000 |
| W1 kD = 500, 10⁻⁶ | 3 | 0.0572 | 0.0483 | 0.1051 | 0.0940 |
| W1 kD = 500, 10⁻⁶ | 4 | 0.0466 | 0.0438 | 0.0628 | 0.0481 |
| W1 kD = 500, 10⁻⁶ | 5 | 0.0455 | 0.0366 | 0.0531 | 0.0404 |
| W1 kD = 500, 10⁻⁶ | 6 | 0.0000 | 0.0000 | 0.0509 | 0.0395 |

The reading fixed at the plan holds on both cases:
- the after run's RCR tables on levels 0–1 are 0 MB, and every other level's are the before run's;
- every checksum is the same.

## What the tests show

- **`tetraleaf-tables`.**
  - `the_translations_of_some_level_pairs_alone` (`tests/helmholtz/parts.rs`): a build with
    `TableChoice::translation_levels` holds the kept pairs bit for bit as the full build's (on threads too), no table on
    the others, and the full build's M2L tables.
  - The refusal tests: `m2m_on_a_pair_left_out_is_refused` and `l2l_on_a_pair_left_out_is_refused`.
  - The held build: `rcr_shared.rs`'s fourth choice (`part_lens`, `build_share`, `from_shared` bit for bit).
  - The full build's hashes (the ignored `print_the_hashes`) are unchanged.
- **`tetraleaf-exec`, the operator** (`tests/helmholtz/build.rs`).
  - `the_translations_from_the_first_far_level`, with first far levels 2, 3 and 4 and with 3 levels pruned: no pair's
    tables above max(f, pruned), and the pair bodies there leave the output untouched.
  - `level_work` and `planned_level_work` agree and skip just those M2M and L2L calls. Every level's degrees, M2L and M2L
    tables are unchanged.
  - The kept pairs are the operator's without it, bit for bit; the hook `with_translations_everywhere` brings every
    pair back.
  - `a_v_pair_above_the_first_far_level_is_refused`.
- **`tetraleaf-exec`, the FMM** (`helmholtz_fmm`'s `check_translations`, at 1, 2 and 4 ranks; Kathleen to 8).
  - The cases: the cube under `default_builder`, in its unit domain and in a corner of it (scaled by 0.2); the sphere,
    the clusters and complex k at 30 + 300i under the library's defaults (near rules, pruning, tables per node).
  - The first far level is the plan's (4 in the corner, 2 elsewhere); the tables hold exactly the pairs from
    max(f, pruned) (from level 3 under complex k's pruning).
  - The output is the hook's bit for bit, at 2 threads, and the one-rank FMM's.

## Notes

- **Pruned levels.** A pruned level's translations already returned; they now also take no table (the complex-k case
  above: 2,782 against 3,009 kB on rank 0).
- **The range check.** `range::check` still checks every pair's translations, so a tree is refused as before. It stays
  sound and is not narrowed to the pairs built: at high kD a level-1 pair of high degree could refuse a tree that never
  builds it.
- **The assigned `Global` locals.** Their weights read the cost model, which now prices the skipped L2L at 0, so on
  several ranks a shared box's assignee may differ from `main`'s; only rows and owners move, never a bit.
- **The device.** Its own M2L, P2L and M2P level calls do not run the guard against pairs above the first far level;
  the builder's level is counted on the plan, so it matters only for a level given by hand.
- **The cost model.** With M2M and L2L above the first far level skipped, the cost model per level and kind gives them
  no cost (`skips`). Only the work-weighted cut (off by default) and the assigned `Global` locals' weights read it, and
  they move owners and rows, never a bit.
