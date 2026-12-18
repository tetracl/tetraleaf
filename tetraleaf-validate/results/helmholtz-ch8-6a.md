# Helmholtz CH8.6a: the assigned `Global` locals in `tetraleaf-plan`

Record `docs/helmholtz/tasks/CH8.6.md`; roadmap CH8.6a. The change is an opt-in plan rule,
`PlanRules::global_locals` (the `global` module of `tetraleaf-plan`). Under it, each shared ancestor of level ≥ 2
keeps its L2L, V and X rows on one sharer, and the evaluator copies the finished local to the ranks that read it
(`LocalExchange`). This report holds the Laplace protection (constraint 1): the bits by the tests (§1) and D9 (§2).
The Helmholtz FMM on the rule, and its Kathleen times, are CH8.6b's.

Reproduce D9 (A `main` 2e03dc1d, in a detached worktree with its own target directory; B the branch with `main`
merged):

```sh
TARGET_A=<A>/target/d9 TARGET_B=$PWD/target/d9 tools/helmholtz/tasks/cha-7c-d9.sh <A> . <R>/d9-<machine>    # Kathleen
TARGET_A=<A>/target/d9 TARGET_B=$PWD/target/d9 GATE=1 QUIET=250 tools/helmholtz/tasks/cha-7c-d9.sh <A> . <R>/d9-locust
tools/helmholtz/tasks/cha-7c-d9.py <R>/d9-<machine>
```

Raw outputs are in `~/projects/fmm-archive/kathleen/ch8-6a/` and `~/projects/fmm-archive/locust/ch8-6a/`, outside the
repository.

## 1. Bits

- **`tetraleaf-plan`'s `mpi_regressions`** (debug, the M6) at 1, 2, 4 and 8 ranks: every scenario, the cube and the
  Plummer sphere, under the rule alone and with the empty-box rule (`check_global_locals`).
  - **Rows.** Every row by key is that of the plan without the rule, except the V, X and L2L rows of the shared
    ancestors left to another rank, which are empty.
  - **Assignment.** One assignee per shared ancestor of level ≥ 2, a sharer, the same on every rank.
  - **Pairs.** The recorder's downward pairs over the ranks are those without the rule, with no duplicate from
    level 2.
  - **Calls and events.** Both in order, with the local exchange's lists.
  - **Values.** The `Mixer` stores are bit for bit the one-rank plan's: every local the rank forms or receives, every
    other local zero. The same holds for a repeated evaluation and under `Direct`.
  - **Overlap.** `evaluate_overlapped` is refused on every rank.

  What the rule moved, over the run (alone; with the empty-box rule):

  | ranks | left to another rank | locals copied | of them on level ≥ 3 | assigned boxes reading a copied parent |
  | ---: | ---: | ---: | ---: | ---: |
  | 2 | 2; 1 | 2; 0 | 0; 0 | 3; 0 |
  | 4 | 10; 9 | 10; 6 | 6; 3 | 10; 3 |
  | 8 | 26; 12 | 19; 7 | 8; 2 | 9; 3 |

- **Laplace.** Without the rule, `Plan::new` and every collective, row and event are unchanged. This is checked by
  `check_plan` and `check_batches` on every scenario (the 5 + nlevels + 2D events) and by `LocalExchange` having no
  level. `tetraleaf-exec`'s `mpi_exec`, `invariance` and the shadow check run at 2 and 4 ranks in CI. Kathleen runs the
  MPI list at 1–8 ranks (`mpi.sbatch`, passed), and the M6 the ignored `multi_rank` (Laplace's C5.1 host gate) at
  2, 4 and 8 in release (passed; §3).

## 2. D9 (constraint 1.4)

As at CHA.7c and CH8.1d: `tools/helmholtz/tasks/cha-7c-d9.sh` (tetraleaf-bench at N = 10⁶ on the cube, host only, every core,
10 timed evaluations after 2 warm-ups), its thirteen rows untimed and twelve with the kinds timed, five runs per side in
the order A B B A A B B A A B.

The reading was written into the record before any result was read (2026-12-13, 23:30):
- Per row, the spread is max − min of `main`'s five run medians.
- The branch fails a row if its median of the five medians is slower than `main`'s by more than that spread, and
  passes if faster, the errors being equal.
- A failing row may be repeated once.
- A row that fails the repeat is rerun with both sides' loops aligned (`-C llvm-args=-align-loops=64`).
- A row within the spread once aligned is code placement, put to the user as a question.

### locust (Neoverse V2, 72 cores, one rank)

Launch of 23:14–23:39 under `GATE=1 QUIET=250`. Another user's two-core job ran at the start, and the locust lane's
`tetraleaf-kernels` tests ran during runs 1–3: other processes took 144–196 % of a core then, against 7 % in runs 4–10.

- **The first launch:** 25 of 26 rows within the spread. The one that fails is f64 p = 3 Batched (auto), +2.20 ms
  (+2.8 %) against a spread of 2.08 ms; its first two branch runs, runs 2 and 3, read 87.2 and 87.1 ms against
  78.7–81.4 ms in the later ones.
- **The repeat** of the part (`PARTS=auto PRECISION=f64`, 23:45–23:49, other processes at 7–11 %): f64 p = 3 Batched
  +2.1 % against a spread of 3.90 ms, within noise, and so are the part's other five rows.
- **By the reading: passes.**

### Kathleen (Xeon Gold 6248, AVX-512, 2 × 20 cores, one rank)

Job 691566 (node-c11a-049, `singlenode`, exclusive, 23:07–23:47; both sides built in the job).

| row | Δ median | spread | reading |
| --- | ---: | ---: | --- |
| f64 p = 6 Classes, untimed | +10.3 % | 11.74 ms | fails |
| f64 p = 6 Dense, untimed | +5.0 % | 3.33 ms | fails |
| f32 p = 6 Rotation, untimed | +3.6 % | 8.72 ms | fails |
| f64 p = 6 auto, kinds timed | +3.5 % | 2.84 ms | fails |
| f64 p = 6 Classes, kinds timed | +10.0 % | 5.72 ms | fails |
| f64 p = 6 Dense, kinds timed | +4.0 % | 3.84 ms | fails |
| f64 p = 6 Rotation, kinds timed | −4.4 % | 8.76 ms | faster beyond the spread |

Every other row is within the spread, and every error is equal. CH8.1d's first Kathleen launch (job 691277) showed the same
rows: f64 p = 6 Classes +8.6 %, f64 Batched +6.0 %, f32 Rotation +4.4 %, f64 Dense with the kinds timed +4.8 %, and f64
Rotation 8.7 % faster. There they were code
placement, equal once the loops were aligned (signed off on #343). The change on Laplace's path here is one range
check per level in `Evaluator::downward`, against an M2L of tens to hundreds of milliseconds per level.

**The repeat** of the failing parts (`PARTS='auto classes dense rotation'`, both precisions, the same binaries): job
691599 (node-c11a-049, 00:38–01:14). Again beyond the spread:

| row | Δ median | spread |
| --- | ---: | ---: |
| f64 p = 6 Classes, untimed | +7.2 % | 8.34 ms |
| f64 p = 6 Classes, kinds timed | +8.1 % | 10.41 ms |
| f64 p = 6 Dense, untimed | +7.0 % | 13.67 ms |
| f32 p = 6 Rotation, untimed | +3.1 % | 9.40 ms |
| f32 p = 6 Rotation, kinds timed | +3.9 % | 8.86 ms |
| f32 p = 6 Classes, untimed | +1.3 % | 2.09 ms |

- f64 Rotation is 3.3–3.7 % faster: beyond the spread with the kinds timed, within it untimed.
- f64 Dense with the kinds timed (+4.3 %) and f64 p = 6 auto (+2.8 %, +2.9 %) are within the spread this time.
- Only rows whose time is M2L's move, in both directions, as in CH8.1d.

By the reading, the aligned launch of the same parts decides.

**The aligned launch**: job 691600 (node-c11a-022, 01:14–01:52), both sides rebuilt with
`RUSTFLAGS='-C llvm-args=-align-loops=64'` into their own target directories, the parts `auto classes dense rotation`,
both precisions.
- Every row is within the spread, untimed (f64 p = 6 Classes +0.5 %, Dense −0.2 %, f32 p = 6 Rotation +0.3 %) and with
  the kinds timed. The one row beyond the spread, f64 p = 8 auto with the kinds timed (−1.2 %), is faster.
- The aligned `main` runs f64 Classes in 399–409 ms, at the branch's unaligned time (410–420 ms), against `main`'s
  unaligned 379–388 ms. `main`'s unaligned binary places the Classes and Dense M2L well, and the branch's does not.
- **So: code placement, not work, as at CH8.1d** (#343, question 1, "Accept as placement (Recommended)"). By the
  reading, this is a question for the user (the PR's question 1).

**D9's verdict**: locust passes; Kathleen passes with its loops aligned, and its unaligned rows are code placement.
Signed off 2026-12-14: "Accept as placement (Recommended)".

## 3. Jobs and checks

- **Kathleen** (every job `singlenode` and exclusive):
  - 691566: D9 (node-c11a-049, 23:07–23:47).
  - 691599: D9's repeat (node-c11a-049, 00:38–01:14).
  - 691600: D9 aligned (node-c11a-022, 01:14–01:52).
  - 691569: the ignored `multi_rank` at 2 ranks, cut by its own 3,000 s `timeout` on Kathleen's cores while it was
    still running. Rerun on the M6 (below).
  - 691567, `check.sbatch root strict` on the tree at 487725ce (node-c11a-050): fmt, Clippy, the examples' Clippy,
    the root `cargo test` (opt-level 0, 9,167 s), docs and the workspace's Clippy passed. `cargo test --workspace`
    passed every executable up to `helmholtz_yukawa` when the four hours ran out (as at CH8.1b and CH8.2; corrected at the HR, H0 and H8 gate, review 2026-12-14, G5); no
    failure.
  - 692052, `mpi.sbatch 1 2 4 8` on the final tree (18efb8f6, a tree of its own, `src/tbetcke_h-ch8-6-final`, so that
    it does not race the check), opt-level 1: every launch passed (2,332 s).
- **locust**: D9 23:14–23:39 under `GATE=1 QUIET=250`, and its repeat 23:45–23:49 under `GATE=1`.
- **The M6**, correctness only: `mpi_regressions` (debug) at 1, 2, 4 and 8 ranks, alone and with the empty-box rule
  (5.0, 7.9, 11.2 and 21.9 s on the final code). The ignored `multi_rank` (Laplace's C5.1 host gate, release) passed at
  2, 4 and 8 ranks (1,846, 1,622 and 1,612 s), every row equal to one rank.
