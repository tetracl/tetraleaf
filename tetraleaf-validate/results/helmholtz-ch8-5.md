# Helmholtz CH8.5: the waves buffer for the levels with V pairs

Record `docs/helmholtz/tasks/CH8.5.md` (the plan, with the reading fixed before the runs). Runs by
`tools/helmholtz/tasks/ch8-5-runs.sh`, tables by `tools/helmholtz/tasks/ch8-5-tables.py`; raw outputs in
`~/projects/fmm-archive/kathleen/ch8-5/` (outside the repository). Reproduce (`<B>` a `helmholtz_accuracy` built at the
branch's base, `<A>` one built on the branch, both `cargo build --release -p tetraleaf-validate --example
helmholtz_accuracy`; `<R>` an out-dir):

```sh
tools/helmholtz/tasks/ch8-5-runs.sh <B> <A> <R> 40 before-w1k1000e8 after-w1k1000e8 before-w1k500e8 after-w1k500e8 \
    before-w3k500 after-w3k500
tools/helmholtz/tasks/ch8-5-tables.py <R>
```

**Machine.** Kathleen: Intel Xeon Gold 6248 (AVX-512), 2 × 20 cores and 192 GB per node, Open MPI 4.1.6, BLAS threads
1, one rank per core (`--map-by ppr:20:socket:PE=1 --bind-to core`). Job 693181 (1 node, node-c11a-118, with
`--exclude=node-c11b-004,node-c11b-013,node-c11a-011`), 2026-12-16 11:27–11:30 UTC, 182 s: step 1 built `<A>` at
`6935cf7b`; `<B>` was built by job 693175 at `63762782` (`origin/main` at `dd7dc6e9`, CH7.5e's merge, plus the plan). Six
launches, every one exit 0.

**Settings.** Every launch under the library's every default (`--m2l auto-pw --diagonal auto --near-v cost --near-wx
cost --diagonal-build interpolated --pruning default --node-tables auto --global-assignment default --multipole-buffers
default --top-bytes default`), `--work --levels --top --evaluations 1 --node-memory 20`: the node's peak `Pss` (the ranks'
`Pss` summed by time; **sampled, never timed**). One launch per binary and case, before then after. Cases: W1 at
kD = 1000 and 500 at ε = 10⁻⁸ (N = 7.96 M, 1.99 M; the census's §2.5 cases, the first the *Done when*'s) and W3 with 10⁶
points at kD = 500, 10⁻⁶. "M2L MB rank" is the first table's "MB in all" (the M2L families' tables with the waves' tables,
buffer and scratch), "buffer MB rank" its "waves MB", each the largest rank's; per node they are these × 40 (a bound).

## Summary

- **Sized and built only where V pairs.** On W1 at 10⁻⁸ the waves' level (7 at kD = 1000, 6 at kD = 500; p_w = 32, iprec
  3) has no V pair after `VNear::CostModel`, and now takes no tables, buffer or scratch: the waves' bytes per rank fall
  from 230 and 172 MB to 0, of them the buffer 215 and 157 MB (8.6 and 6.3 GB per node at 40 ranks, the per-node budget
  of 8 GiB). The level keeps its choice: the reports name `7:i3` and `6:i3` before and after, the degrees and the cost
  model unchanged.
- **Bits.** Every checksum is the same before and after (W1 kD = 1000 `74a0bc4c62a8cd02`, kD = 500 `f482dfd94a41e2ad`, W3
  `90a8b29d243bb93b`, CH8.1d's W3 one).
- **Pss.** The node's peak falls by 0.586 GB (48.519 → 47.933) on W1 kD = 1000 and 0.585 GB (15.439 → 14.854) on
  kD = 500, against T = 0.600 GB of waves' tables and scratch removed per node: within T + 0.25 GiB, so by the plan's
  reading **the buffer's pages were never resident**. The buffer is a zeroed allocation (`vec![T::zero(); n]`, calloc's
  untouched pages on Linux) and the level call with no pair returns before writing it (`plane_wave_m2l`'s
  `pairs.is_empty()`); the 8.6 GB were address space, not memory. What the change saves is the tables and scratch:
  15 MB a rank, 0.6 GB a node.
- **W3 (10⁶) at kD = 500, 10⁻⁶** runs no level with waves under today's defaults, before or after: the diagonal form's
  time rule takes level 5 from the waves and runs RCR on its 32 V pairs (levels 2–4 the form, all 34 classes). The
  census's 3.85 GiB (CH0.8b, a waves level 5 at one rank) does not arise there now; the case shows nothing to leave out
  ("no waves"), its Pss the same within 0.003 GB.

## 1. Before and after (one launch each, untimed)

| case | nodes × ranks | waves before | waves after | M2L MB rank before | M2L MB rank after | buffer MB rank before | buffer MB rank after | tables removed GB node (T) | buffer removed GB node (B) | Pss peak GB before | Pss peak GB after | drop GB | the buffer's pages | checksum | bits | sized |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| W1 kD = 1000, 10⁻⁸ | 1 × 40 | 7:i3 | 7:i3 | 230.0 | 0.0 | 215.0 | 0.0 | 0.600 | 8.600 | 48.519 | 47.933 | 0.586 | never resident | 74a0bc4c62a8cd02 | same | yes |
| W1 kD = 500, 10⁻⁸ | 1 × 40 | 6:i3 | 6:i3 | 172.0 | 0.0 | 157.0 | 0.0 | 0.600 | 6.280 | 15.439 | 14.854 | 0.585 | never resident | f482dfd94a41e2ad | same | yes |
| W3 (10⁶) kD = 500, 10⁻⁶ | 1 × 40 | – | – | – | – | – | – | – | – | 12.304 | 12.301 | 0.003 | – | 90a8b29d243bb93b | same | no waves |

The reading (the plan's, applied by `ch8-5-tables.py`): sized only where V pairs, yes; bits, same; the buffer's pages,
never resident on both W1 cases (the drop within T + 0.25 GiB; "resident" would have needed T + B / 2, 4.9 and 3.7 GB).

## 2. The tests

- `tests/helmholtz/plane_wave.rs`' `the_waves_only_where_v_pairs` (no MPI): under PlaneWave and under Auto at 10⁻⁸'s
  raised degrees, a level with waves of V-source count 0 takes no tables, buffer or scratch; its M2L, precision, waves,
  degrees, RCR tables, classes and the work per level before and after the tables are the operator's without counts;
  every count 0 holds nothing of the waves; the test hook builds them back to the same bytes. It failed on the old
  behaviour ("tables on the finest level").
- `tests/helmholtz_m2l.rs`' `check_wave_tables` (MPI; 1, 2 and 4 ranks on the M6, CI's 2 and 4): on the 10⁻⁸ scenarios
  of the resolving degree, under PlaneWave and the library's Auto with every V pair between leaves converted
  (`VNear::Crossover(∞)`, so the check runs alike on every machine class), the levels with tables are exactly the
  levels with waves where some rank has a V pair; with `m2l_tables_everywhere` (the tables before CH8.5) every level with
  waves has them and the output is the same bits; 2 threads and the one-rank FMM bit for bit. One level left out on each
  scenario at every rank count (the clusters' level 4: 37.7–44.0 against 46.6–52.8 MB of waves; the cube's level 2: 0
  against 21.3 MB).

## 3. Machine classes

No rule or default changes: a level is left out only where its V lists are empty on every rank, and its output is none
either way. Which levels the near rule empties depends on the machine class's costs (the census: AVX2 as AVX-512, NEON on
fewer cases; on the M6 W1 at kD = 100, 10⁻⁸ keeps its V pairs on both waves' levels, the scripts' smoke), so the memory
saved does too; the bits do not, on any class.
