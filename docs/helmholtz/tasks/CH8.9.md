# CH8.9 The top's byte cap under the shared exchange buffers

Started 2026-12-15 on `tbetcke/h-ch8-9`. Roadmap: H8, "CH8.9 The top's byte cap under the shared exchange buffers" (added
at CH8.8, its report §3; the user, 2026-12-15: "Follow-up task (Recommended)"; off the priority list and not in a gate's
*Needs*, taken by name on the Kathleen lane, whose list is done). Proposal: no §10 row (a task's follow-up); §2
(constraints 1, 2, 7, 9); §6.6 (the distributed path: the replicated top and its cap, C4 and CH8.8's amendment).

## Goal
Read the replicated top's byte cap per node again now that the multipole exchange holds one level's buffers
(`MultipoleBuffers::Shared`, CH8.8), and keep 4 GiB or change the Helmholtz default to 1 GiB by a reading fixed here.

## Acceptance (the roadmap's *Done when*, verbatim)
"the cap at 1 and 4 GiB per node under `Shared` on W1 at kD = 1000 and W3 at kD = 500 at 1, 2 and 4 nodes × 40: the
node's peak Pss (one launch each) and three timed launches per setting at 4 × 40, with the reading stated before the
runs; the default kept or changed by it."

## Read first
- `tetraleaf-validate/results/helmholtz-ch8-8.md` §3 (1 GiB 32.1 GB against 4 GiB 33.9 GB, W1 kD = 1000 at 4 × 40, one
  launch each), §1 (the memory under 4 GiB and `Shared`).
- `tetraleaf-validate/results/helmholtz-ch8-2.md` §4 (memory under 1 and 4 GiB, `PerLevel`), §6 (the cap's raise to
  4 GiB: 3.6 % on W1 kD = 1000 at 2 nodes, the drift caution; the node's peak lowest under 4 GiB on W1 kD = 1000 and
  under 1 GiB on W3, by 1.5–1.6 GB).
- `tetraleaf-validate/results/helmholtz-ch8-7.md` §2 (1 against 4 GiB under `Assigned`: −0.3 % at 2 × 40, +0.3 % at
  4 × 40, within 2 %: CH8.2's 3.6 % was drift).
- `tetraleaf-exec/src/helmholtz/fmm.rs`: `TOP_NODE_BYTES` (4 << 30), `TopBytes::default`,
  `HelmholtzFmmBuilder::top_bytes` and the module docs. Helmholtz's only: Laplace has no replicated top's cap.
- `tools/helmholtz/tasks/ch8-8-runs.sh`, `ch8-8-campaign.sh`, `ch8-8-tables.py` (the models of this task's scripts).

## What the record gives (2026-12-15)

| case | nodes × ranks | buffers | cap | Pss peak GB | top MiB node | exchange MiB node | source |
| --- | --- | --- | --- | ---: | ---: | ---: | --- |
| W1 kD = 1000 | 4 × 40 | `PerLevel` | 1 GiB | 36.105 | 1992.8 | 5882.1 counted | CH8.2 §4 |
| W1 kD = 1000 | 4 × 40 | `PerLevel` | 4 GiB | 35.347 | 6621.9 | 2033.3 counted | CH8.2 §4 |
| W1 kD = 1000 | 4 × 40 | `Shared` | 1 GiB | 32.119 | 569.2 | 2515.8 held | CH8.8 §3 |
| W1 kD = 1000 | 4 × 40 | `Shared` | 4 GiB | 33.918 | 6203.4 | 764.3 held | CH8.8 §3 |
| W3 kD = 500 | 4 × 40 | `PerLevel` | 1 GiB | 11.242 | 1831.9 | 1792.0 counted | CH8.2 §4 |
| W3 kD = 500 | 4 × 40 | `PerLevel` | 4 GiB | 12.871 | 5154.1 | 450.6 counted | CH8.2 §4 |

Under `Shared` the exchange's cost of a smaller cap falls to about a third, so 1 GiB is expected to give the lower peak
everywhere at 40 ranks per node. The cap moves no output (every checksum the same over the caps: CH8.2 §8, CH8.7 §6,
the H8 gate's 72 rows) and, under `Assigned`, no time beyond ±0.3 % (CH8.7 §2).

## Changes
1. **Scripts**: `tools/helmholtz/tasks/ch8-9-runs.sh` (from `ch8-8-runs.sh`: this task's settings), `ch8-9-campaign.sh` (the
   launches per node count, in the order below), `ch8-9-tables.py` (on `common.py` and ch8-8's / ch8-2's launch reader;
   a `selftest` of the verdicts).
2. **The default, only if the reading adopts 1 GiB**: `tetraleaf-exec`'s `TOP_NODE_BYTES` to `1 << 30`, its docs and
   the module docs ("1 GiB until CH8.2, 4 GiB from CH8.2 to CH8.9"), the harness's `--top-bytes default` docs, the crate
   `CLAUDE.md` rows that name 4 GiB, and `tools/kathleen/README.md` / proposal §6.6 where they name the default
   (§6.6 by an "(amended at CH8.9)" and an Appendix A line). No test asserts the constant's value but
   `check_defaults` (builder against harness, both follow it).
3. **Report** `tetraleaf-validate/results/helmholtz-ch8-9.md`.

No code change otherwise; no convention, dependency or interface change; Laplace untouched.

## Tests that prove it
The task measures; its code change, if any, is one constant. Bits: every launch's checksum against CH8.1d's per case
(W1 kD = 1000 `674f1ef4da0032c2`, W1 kD = 500 `43c84381e23db8ea`, W3 kD = 500 `90a8b29d243bb93b`), which are the
outputs bit for bit across the caps. If the default changes: `tetraleaf-exec`'s `helmholtz_fmm` (its top checks run the
library's cap and named caps) and `tetraleaf-validate`'s `check_top` / `check_defaults` at 1, 2, 4 ranks on the M6
(opt-level 1), and `ch8-9-tables.py selftest`.

## Checks
`/verify` on the Kathleen lane. Scripts only: `bash -n` and shellcheck of the two shell scripts, `ch8-9-tables.py
selftest`, the campaign's smoke on the M6 (`SMOKE=1`, W1 kD = 100 at 4 ranks, untimed) and its dry run on Kathleen. If the
constant changes: on the M6 `cargo fmt --all`, Clippy and tests of `tetraleaf-exec` and `tetraleaf-validate`, docs,
`helmholtz_fmm` and `helmholtz_node` at 1, 2, 4 ranks; on Kathleen `check.sbatch root strict`, then `mpi.sbatch 1 2 4 8`
in the same tree.

## Machine runs
Kathleen, `helmholtz_accuracy` in release (built by a job at this branch's head), ε = 10⁻⁶, every setting the library's
default (`--m2l auto-pw --diagonal auto --near-v cost --near-wx cost --diagonal-build interpolated --pruning default
--node-tables auto --global-assignment default --multipole-buffers default`, so `Assigned` and `Shared`), `--work
--levels --top`; the setting `--top-bytes node:1024` or `node:4096` (4 GiB named, so that the rows keep their meaning if
the default changes). One rank per core (`ppr:20:socket:PE=1 --bind-to core`), BLAS threads 1, every job with
`--exclude=node-c11b-004,node-c11b-013,node-c11a-011`. Raw outputs to `/scratch/scratch/ucahtbe/fmm/runs/ch8-9/`, then
`~/projects/fmm-archive/kathleen/ch8-9/`.
- **memory** (untimed, `--evaluations 1 --node-memory 20`, one launch per setting): W1 at kD = 1000 (N = 7.96 M) and W3
  at kD = 500 (N = 10⁶) at 1, 2 and 4 nodes × 40, 1 GiB and 4 GiB: 12 launches.
- **counted** (untimed, 4 nodes × 160 ranks oversubscribed, PSM2 shared contexts, as CH8.2's and CH8.8's): W1 at
  kD = 500 and W3 at kD = 500, 1 and 4 GiB: 4 launches. *Why:* a smaller cap moves values from the top to the exchange,
  and the exchange grows with the ranks per node (CH8.2 §4: 6.8–11.1 GiB a node at 160 under 1 GiB, `PerLevel`); the
  record's worst case for a small cap (rule "a wider scope widens the verification set").
- **timed** (`--evaluations 3`, 4 × 40, one setting per launch): W1 kD = 1000 and W3 kD = 500, each in the order
  4 1 1 4 1 4 (A B B A B A, A the current default): 12 launches.
- Jobs: 4 nodes (`small`): timed, memory, counted; 2 nodes (`small`) and 1 node (`singlenode`): memory.

**The reading, stated before the runs (question 1; the user, 2026-12-15: "As proposed (Recommended)").** A launch's time is the slowest rank's last evaluation of three; a
setting's time the median of its three launches; its spread the largest launch over the smallest, less one. 1 GiB per
node becomes the Helmholtz default if
- (a) every case's checksum is the same over every launch and CH8.1d's;
- (b) the node's peak Pss under 1 GiB is lower than under 4 GiB in every memory case: the six at 40 ranks per node
  and the two at 160;
- (c) on each of the two timed cases, 1 GiB's median is at most 4 GiB's × (1 + margin), the margin the larger of 2 % and
  the two settings' larger spread (CH8.7 §2's margin for the cap).

All three pass: `TOP_NODE_BYTES` becomes 1 GiB in this PR. (c) fails: 4 GiB stays (time decides at equal outputs).
(b) misses on any case with (a) and (c) passing: the default goes to the user with the rows, recommending by the
40-ranks-per-node rows. (a) fails: a defect, stop and report. The report states the saving per node against CH8.8 §3's
1.8 GB.

## Calibrations made under the 4 GiB default (rule "a default that changes re-opens …")
If 1 GiB is adopted, the report says for each whether it still binds:
- CH8.7's cut (off) and split (40 × 1 over 4 × 10) readings, timed under 4 GiB; CH8.7 §2 timed 1 GiB on the split that
  won within ±0.3 %, and (c) here times it again.
- CH8.6b's `Assigned` `Global` locals (timed under 4 GiB); CH8.8's `Shared` (read under 4 GiB; under 1 GiB the exchange
  holds more levels, so `Shared` saves more).
- CH9.1b's Kathleen campaign (four splits under 4 GiB) and the H8 gate's 72 rows: outputs bit for bit across caps, so
  their errors stand; their times are CH9.1c2's to read beside this report.
- The cost model (CHA.7d) prices the values moved, and the work cut that reads it is off: no constant is fitted to the cap.
- locust (one node, 72 ranks) and the M6 take the same default; no timing there (CH7.6, the locust lane's campaign, runs
  under whichever default is on `main`; its record names it).

## Constraints and risks
- Constraint 1 (Laplace): untouched; `TOP_NODE_BYTES` is the Helmholtz FMM's only.
- Constraints 2, 7, 9: outputs bit for bit (checksums); memory per node bounded either way.
- Kathleen drift between launches (CH8.2 §6's caution, review B36): three launches per setting, A B B A B A, the medians.
- The 160-per-node launches put the largest last (PSM2 contexts; the memory file `kathleen-cluster`).
- Out of scope: a cap between 1 and 4 GiB (the *Done when* names two); `PerLevel` under the caps (CH8.2 measured it).

## Pending runs
None. Kathleen, on the tree with the 1 GiB default (`41d2906b`, node-c11a-004): `check.sbatch root strict` 693067 (every
step passed, 39.7 min), then `mpi.sbatch 1 2 4 8` 693080 in the same tree (the MPI list at 1, 2, 4 and 8 ranks, passed,
44 min). CI on the merge with `origin/main` (`b3006ba3`): every job green, `run-tests-simd` skipped.

## Results (2026-12-15; report `tetraleaf-validate/results/helmholtz-ch8-9.md`)
- Kathleen: the release binary and the campaign's smoke by job 693058 (`9796d755`, node-c11b-048); the campaign jobs
  693059 (4 nodes, node-c11a-[121,124-125,129], 652 s), 693060 (2 nodes, node-c11a-[001,004], 73 s), 693061 (1 node,
  node-c11b-048, 90 s); 28 launches, every one exit 0.
- Memory: 1 GiB lowers the node's peak Pss in all eight cases: W1 kD = 1000 −1.15, −1.38, −1.81 GB at 1, 2, 4 × 40; W3
  kD = 500 −1.39, −2.52, −2.70 GB; at 4 × 160 W1 kD = 500 −2.72 GB, W3 −2.79 GB. CH8.8 §3's pair reproduces within 6 MB.
- Time at 4 × 40: W1 kD = 1000 4.602 against 4.655 s, W3 kD = 500 1.413 against 1.429 s, both −1.1 % (margin 2 %).
- Bits: every checksum CH8.1d's under both caps.
- The reading: (a), (b), (c) pass; by the signed-off rule `TOP_NODE_BYTES` is 1 GiB (commit `41d2906b`), proposal §6.6
  amended (Appendix A). The calibrations under 4 GiB: none re-opened (report §4); "Also" lines on CH9.1c2 and CH7.6.
- The M6: `cargo fmt --all -- --check`, Clippy of `tetraleaf-exec` and `tetraleaf-validate` (`--all-targets`, `-D
  warnings`), their docs (`-D warnings`); the tables' `selftest`, shellcheck of both scripts, the reader on CH8.8's outputs.

## Open questions
At the plan (the user, 2026-12-15):
1. The reading under "Machine runs": "As proposed (Recommended)".
