# Helmholtz CH4.7b1a: no wave count on a level without V pairs

Record `docs/helmholtz/tasks/CH4.7b1a.md`. Branch `tbetcke/h-ch4-7b1a` (35ff8b5c) against `main` 40e0de5a (CH4.7a merged),
2026-12-17.

## Summary

- The build now builds no quadrature for a level with waves that runs no V pair on any rank:
  - CH8.5's left-out levels count their waves only when a report asks.
  - The assigned `Global` locals' weights count none on a level that the final plan leaves without V pairs (predicted
    from the first plan's pairs). No weight reads such a level's M2L constants.
- Every checksum is `main`'s on both machines. The tests hold the outputs, plans and assignments to the
  `m2l_tables_everywhere` build, which counts every level.
- **Kathleen** (AVX-512, 4 × 10), W3 at kD = 10, 10⁻⁸:
  - Build: 47.5 → 6.7 ms ("replan" 41.2 → 0.2 ms).
  - Build plus one evaluation: 0.0594 → 0.0206 s (0.35), now 0.99 of FMM3D's call (0.0209 s; CH4.7a §4: 2.85).
  - The other four flagged runs are within their launches' spread (0.98–1.02); none has a V-free level with waves.
- **locust**: 1.008 over the six cases (0.99–1.04, within the spread); none has such a level.
- **The case's level 2 is V-free already in the first plan** (crossover 132,227, not raised), not after the V rule after
  the plan as CH4.7a §6 read it. So the weights' 40 ms came from a level the first plan had already emptied. The first
  draft predicted only raised levels and saved nothing there; the self-review's finding widened the prediction to every
  level (§3).

## 1. Method

- `tools/helmholtz/ch4-7a-runs.sh ab <main> <branch>`, CH4.7a's stage, unchanged:
  - `helmholtz_accuracy --settings defaults --levels`, release, BLAS threads at 1;
  - A B B A A B, three launches per binary, one setting per launch;
  - CH4.7a's cases at their splits.
- Tables by `tools/helmholtz/tasks/ch4-7a-tables.py ab` and `parts`; medians of three.
- **Kathleen:** job 693399 (node-c11b-045, exclusive, the slow nodes excluded; binding `ppr:<r/2>:socket:PE=<t>`).
- **locust:** under the quiet gate (`GATE=1`; others at most 3–4 % of a core), 12:26–12:28 GMT.
- Raw outputs: `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-7b1a/ab2/`.
- The reading was stated in the plan before the runs: the change only removes work and is adopted on correctness alone;
  the runs report it.

## 2. Against `main`

Build plus one evaluation, seconds, median of three:

| machine | case | ε | split | base build | after build | base sum | after sum | after ÷ base | spread base, after | checksums |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| Kathleen | W1, kD = 10 | 1e-3 | 2x20 | 0.0030 | 0.0031 | 0.0050 | 0.0051 | 1.02 | 3 %, 1 % | same |
| | W2, kD = 10 | 1e-3 | 4x10 | 0.0046 | 0.0046 | 0.0069 | 0.0070 | 1.01 | 3 %, 2 % | same |
| | W3, kD = 10 | 1e-3 | 1x40 | 0.0288 | 0.0283 | 0.0338 | 0.0332 | 0.98 | 2 %, 3 % | same |
| | W3, kD = 10 | 1e-8 | 4x10 | 0.0475 | 0.0067 | 0.0594 | 0.0206 | **0.35** | 3 %, 8 % | same |
| | W4 sphere | 1e-3 | 4x10 | 0.1410 | 0.1420 | 0.1796 | 0.1802 | 1.00 | 2 %, 0 % | same |
| locust | W2, kD = 10 | 1e-3 | 1x72 | 0.0023 | 0.0024 | 0.0050 | 0.0052 | 1.04 | 5 %, 7 % | same |
| | W2, kD = 10 | 1e-6 | 1x72 | 0.0090 | 0.0091 | 0.0146 | 0.0146 | 1.00 | 2 %, 4 % | same |
| | W2, kD = 10 | 1e-8 | 1x72 | 0.0012 | 0.0013 | 0.0047 | 0.0048 | 1.01 | 2 %, 4 % | same |
| | W3, kD = 10 | 1e-3 | 1x72 | 0.0116 | 0.0118 | 0.0151 | 0.0151 | 1.00 | 7 %, 5 % | same |
| | W3, kD = 10 | 1e-6 | 1x72 | 0.0098 | 0.0094 | 0.0142 | 0.0140 | 0.99 | 2 %, 6 % | same |
| | W4 cube | 1e-3 | 4x18 | 0.0982 | 0.0976 | 0.1307 | 0.1307 | 1.00 | 2 %, 2 % | same |

Geometric means after ÷ base: Kathleen 0.812 (five cases), locust 1.008 (six).

Kathleen's W3 at 10⁻⁸, the build by part (ms, median of three): replan 41.2 → 0.2, every other part within 0.1 ms. The
level holds 3,096 V pairs offered, all converted ("Near pairs": crossover and "after the plan" both 132,227, so the level
is not raised), 0 left.

Beside FMM3D's call (CH9.1c §3, as CH4.7a §4 reads it: the same problem, ε and split, not a matched-accuracy rerun): W3
at kD = 10, 10⁻⁸ on Kathleen, 0.0206 s against 0.020912 s, **0.99** (CH4.7a: 2.85). The other flags of CH4.7a §4 are
unchanged: Batched's matrices for one evaluation (CH4.7b1b, CH4.7b2) and the one-leaf trees' fixed steps (CH4.7b2).

## 3. The first evaluation after a shorter build

On that case the branch's one evaluation measured 0.0139 s against `main`'s 0.0116 s, its P2P (the evaluation's only
work: every V pair converted) 8.0–9.6 ms against 6.7–7.1 ms, with the same plan, assignment and interactions. One more
job (693400, the same node), the same case, A B B A A B, each binary at one and at three evaluations per launch (the row's
times are the last evaluation's):

| binary | P2P ms, 1 evaluation | P2P ms, the 3rd | evaluate s, 1 | evaluate s, the 3rd |
| --- | --- | --- | --- | --- |
| `main` | 6.8, 6.7, 7.1 | 6.7, 6.7, 7.1 | 0.0118, 0.0115, 0.0122 | 0.0110, 0.0110, 0.0116 |
| branch | 9.1, 10.0, 9.9 | 7.1, 7.0, 7.1 | 0.0152, 0.0160, 0.0159 | 0.0115, 0.0112, 0.0115 |

By the third evaluation the two match within 0.1–0.4 ms. The first evaluation runs slower once 40 ms of compute no longer
precede it (cores and caches not yet warm), not because of a change in the evaluation. The table in §2 keeps the first
evaluation, so its 0.35 includes this cost.

## 4. The prediction, and CH4.7a §6 read again

- CH4.7a §6 read Kathleen's W3 at 10⁻⁸ as a level emptied by the V rule after the plan. Its "Near pairs" table shows the
  first plan's rule already converting all 3,096 pairs: the crossover is not raised. The 40 ms at 4 ranks were the
  `Global` weights' count of a level V-free in the first plan.
- The plan's first draft (commit 2b41f159) predicted only the raised levels. Its run (job 693398, `ab/` beside `ab2/`)
  measured 0.0474 → 0.0476 s on the case, no change.
- The self-review found the gap (a waves level V-free in the first plan still counted). The prediction now takes every
  level under the rule: on a raised level the first plan's pairs that the second rule keeps, on every other level the
  first plan's pairs. The final plan's rule there is the first's.
- At 1 rank `main` already spent no time there (CH4.7a's 15 µs at 1 × 10). The left-out count is lazy now all the same,
  which `check_v_free_after_plan` and `check_wave_tables` hold.

## 5. Correctness (the M6)

- **`helmholtz_near`'s `check_v_free_after_plan`** (the raised level the rule empties, `DEAR_WAVES_BOX`), at 1, 2 and 4
  ranks:
  - no count for the emptied level after the build (`counted_wave_levels`);
  - the `Global` assignees equal the hook's, which counts every level;
  - the counts asked for later and `level_work` equal the hook's;
  - outputs bit for bit the hook's and the one-rank FMM's.
- **`helmholtz_m2l`'s `check_wave_tables`** (CH8.5's levels V-free in the first plan): the same on its scenarios at 10⁻⁸,
  but Yukawa's (its Auto choice counts every candidate level).
- A planted regression (the weights counting every level) fails `check_v_free_after_plan` at 2 ranks with the counted
  level named.
- The debug assertion (the prediction against the second plan's count on the raised levels) runs in every debug build.

## 6. Deviations

- The first A/B ran on the plan's first draft (2b41f159), which predicted raised levels only. It is kept beside the final
  run (`ab/`) and read in §4; the final run is `ab2/` (35ff8b5c).
- The plan's wording was corrected after the self-review:
  - the prediction takes every level;
  - the observer `counted_wave_levels` is a public doc-hidden test hook;
  - the assertion compares levels' emptiness, not the lists;
  - only `Assigned` runs at several ranks in the tests (the `default_builder`).
- §3's job was added after the data, to read the first evaluation's P2P. It changes no reading: the change was adopted on
  correctness.
- The work-weighted cut (`work_cut`, off by default) still counts every level's waves before any plan; not measured.

## Reproduction

```sh
# Kathleen, from the branch's tree; `main` 40e0de5a synced from a detached worktree (src/detached-40e0de5a):
tools/helmholtz/ch4-7a-runs.sh $K/runs/ch4-7b1a/ab2 ab $K/src/detached-40e0de5a/target/release/examples/helmholtz_accuracy \
    target/release/examples/helmholtz_accuracy
# locust: the same with GATE=1 and /data/ucahtbe/fmm/runs/ch4-7b1a/ab2.
python3 tools/helmholtz/tasks/ch4-7a-tables.py ab|parts <ab2-dir>/ab
```
