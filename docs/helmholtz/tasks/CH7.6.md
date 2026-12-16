# CH7.6 Device performance against FMM3D at matched accuracy

Started 2026-12-16 on `tbetcke/h-ch7-6` (the locust lane; `/next-task CH7.6`). Roadmap: "CH7.6 Device performance
against FMM3D at matched accuracy. As CH4.5, the device path beside the host's. From 2026-12-12 (the plan to H9.G,
decisions 9 and 11) the locust runs of CH9.1's matrix on CH9.1a's harness, H7's one timing campaign: the device path
beside the host's and FMM3D on locust's node, with the device kernels' times and the cost per pair that CH7.1–CH7.4
leave to it; its tables are this gate's component and CH9.1c cites them." With its Alsos: the FMM3D driver relinked
first, the matches from Kathleen's grid (`GRID_DIR`), the campaign announced to the other lanes; the 16 rows of
`helmholtz-ch9-1a.md` §6 at `EPS=T3 REPEAT=1`; ours at four splits (`72x1 4x18 2x36 1x72`, `CROSS_SPLIT=2x36`, read at
each case's best, CH9.1b's question); the record names the top's byte cap (1 GiB per node, CH8.9). *Needs:* CH7.2,
CH7.3, CH7.4, CH4.5, CH9.1a, all ticked on `main`. Proposal: §10 CH7.6 (amended at the plan of 2026-12-12); §9.2; §2.

## Decisions taken for this task

The user, 2026-12-16, at the plan (before any run): the device's split "1 × 72 only (Recommended)" (not 4 × 18 sharing
the GPU); its rows "All 16 rows (Recommended)"; the dipole rows "Add the two rows (Recommended)": `dp-w1-100` and
`cd-w1-100` on locust too (host, device and FMM3D, after the relink; Kathleen's CH9.1b ran them), so 18 rows; the
reading below "As proposed (Recommended)".

## Goal

Run CH9.1's locust campaign (FMM3D and our host path on locust's 72 Grace cores, as CH9.1b on Kathleen) with the
Helmholtz device path (CUDA on the H100, f64) beside it at the same cases, and give the device's time at matched
accuracy, its time per level and kind, and its cost per unit of work (per V pair, per near interaction), for H7.G and
CH9.1c2.

## Acceptance (proposal §10, verbatim)

"as CH4.5, the device path labelled beside the host's, as T9 reported Laplace's; run as the locust part of the final
comparison's campaign (the roadmap's CH9.1; amended at the plan of 2026-12-12)". CH4.5's: "as C6.8: for each of our
tolerances the `eps` of FMM3D with the closest error; time and memory, setup apart, one node, on the sweep of CH4.4".

Done when:
1. The 18 locust rows (#344's 16 and the two dipole rows) ran (FMM3D at the matches from Kathleen's grid, both builds where they fit; ours at four
   splits), and their outputs and `ch9-1c-tables.py compare`'s table are in the report, the jobs, the machine's load
   and the failures named (CH9.1b's form, locust's half of CH9.1c2's inputs).
2. The device path ran the same rows at each ε (the 17 with ours: `lv-w1-100` is FMM3D's timed builds alone, no run of
   ours on the host or the device), labelled apart: its build and evaluation, its errors, the ratio to
   FMM3D at the host's matches and to the host's best split.
3. The device's time per level and kind and its cost per unit of work, beside the host's at 1 × 72 (one rank, every
   core: the like-for-like single process), with the placement (which kinds and levels ran on the device), the
   transfers and launches per evaluation, and the first evaluation (the kernels' compiles) apart.

## Read first

- `tetraleaf-validate/results/helmholtz-ch9-1a.md` §5–§7; `docs/helmholtz/tasks/CH9.1b.md` (the Kathleen campaign,
  this task's model); `CH9.1c1.md` (the comparison's reading).
- `tools/helmholtz/ch9-1-runs.sh`, `ch9-1-matrix.txt`, `ch9-1c-tables.py`, `common.py`.
- `tetraleaf-exec/src/helmholtz/device.rs` (module docs: what runs where; the per-call regions until CH7.8),
  `HelmholtzFmm::placement`, `device_counters`, `kind_timings`.
- `tetraleaf-validate/src/helmholtz_accuracy.rs` (`Case`, `run`, `Row::rank_work`).
- `tools/gh200/README.md`; the memories on locust (shared with the user's other projects, sync deletes outputs).

## Changes

No library code; Laplace untouched.

- `tetraleaf-validate`:
  - `helmholtz_accuracy::Case::backend` (`Backend::Host` in `Case::new` and `Case::defaults`, the library's default),
    passed to `HelmholtzFmmBuilder::backend`. New `Row` fields after the existing ones: `backend`, and `device` (an
    `Option<DeviceSummary>`: the build's and the last evaluation's uploads, upload bytes, downloads, download bytes,
    launches, syncs and windows, the counts of M2L launches by family, summed over the ranks, filled under the feature
    `gpu`; and the placement per kind, host or device: as built, inside `DeviceSummary`, not a `Row` field of its own).
  - `examples/helmholtz_fmm3d.rs` `compare --backend host|cpu|cuda` (default `host`; a backend not compiled in refused
    before MPI starts), named in the header's settings line; a table "Work" after "Levels": per ε and level the counts
    by kind (`Row::rank_work`'s, summed over the ranks: P2M points, M2M children, M2L V pairs, L2L, L2P points, P2P
    interactions, P2L, M2P) beside the seconds by kind (the slowest rank's, as "Levels"), so that a cost per unit is
    the seconds over the counts at one rank; where a device ran, a line "Backend:" under the header and a table "Device"
    (the placement and the counts; its byte columns, named "… bytes", hold MB, as its text says) after "Work" (as
    built; the plan said a line "Device:").
  - `tests/device_fmm.rs` (feature `cpu`, its one MPI test): a check that `Case::defaults` with `Backend::Cpu` on a
    small W1 (20,000 points, as built: W1 at kD = 10 alone is one leaf of 796 points, its errors round-off, so the
    first version's 1.01× failed on round-off; at 6,000 points x86's leaf rule left k = 10 + 1i without M2L (dps31);
    20,000 give four levels and M2L on NEON and x86, the check asserting V pairs; kD = 10, ε = 10⁻⁶, real and complex
    k) builds and evaluates, its errors within
    1.01× the host `Case::defaults`' (the device's contracts give 0.1 %), its `Row::rank_work` counts equal to the
    host's, `Row::device` non-zero, every kind's placement `Device`.
- `tools/helmholtz/ch9-1-runs.sh`: `DEVICE_SPLITS` (default empty: no device launch) and `F_DEVICE` (default
  `target/cuda/release/examples/helmholtz_fmm3d`, built with `--features cuda`): in stage `ours`, after the host
  splits of a row and ε, the device at each split of `DEVICE_SPLITS`, launch a in order and b reversed, as
  `dev-<id>-<ε>-<split>-<a|b>.md` with `--backend cuda`; the host binary stays the build without the feature, so the
  host rows are CH9.1b's binary (code placement). `dry` runs the device at the row's first and last ε where set.
- `tools/helmholtz/ch9-1c-tables.py`: `device <out-dir>`: per row and ε the device (`dev-*`), the host's best split
  and 1 × 72, FMM3D at the host's matches; and `kinds <out-dir> <row> <ε>…`: per level and kind the device's and
  1 × 72's seconds, counts and ns per unit. Both on `common.py`, with cases in the `selftest`. `compare` unchanged
  (it reads `ours-*` only, so the device stays apart).
- The report `tetraleaf-validate/results/helmholtz-ch7-6.md`.

## How the runs are read (fixed before the runs)

- **Ours on the host per case** (row, ε, split): CH9.1b's and CH9.1c1's reading unchanged: the smaller `build s` +
  `run s` (the second evaluation) of launches a and b, each case at its best split; 1 × 72 reported apart (B6).
- **The device per case**: at 1 × 72 (one rank, the H100, 72 threads for the host-fallback calls, the charge load and
  the output pass): the smaller build + second evaluation of launches a and b; the first evaluation (the kernels'
  compiles) reported apart and never in a ratio.
- **The device against FMM3D**: at the host's matches (`time-eps.txt`, CH9.1c1's rules; FMM3D's timed launches are
  shared). Valid where the device's φ and ∇φ errors at the samples are within 1.01× the host's of the same ε (the
  device's contracts: 0.1 %; the waves' device 1.0015× Rotation's); a case outside it is named and its match
  recomputed from the grid on the device's errors (`ch9-1-tables.py eps`'s rule), not timed again. Ratios as
  `compare`'s: device build + evaluation over FMM3D's call, and the evaluation over FMM3D's call less its tree; the
  geometric means over the cases.
- **The device against the host**: per case the device's build + evaluation and evaluation each over the host's best
  split's and over 1 × 72's; geometric means over the cases; the cases where the device is faster counted. No
  library default is read on these times (the backend is the caller's choice), so B36's three launches do not bind.
- **Per level and kind** (the device kernels' times and the cost per unit): from the "Levels" and "Work" tables of the
  device's and 1 × 72's launch with the smaller build + evaluation, on w1-500, w2-500, w3-100 and w3u-200 at the three
  ε, and summed per kind over every case. Each device kind's seconds include its transfers (the per-call regions
  until CH7.8, the module docs' "Residency"): stated as such, not as kernel times alone.
- A device launch that fails (device memory, a panic) is a row "failed", its message in the report; the campaign goes
  on. No case is dropped after the data.

## Tests that prove it

- `tests/device_fmm.rs` (feature `cpu`, the CPU runtime): the check above, at 1 and 2 ranks (two ranks: one-rank bits
  of the device FMM by checksum).
- `tests/helmholtz_accuracy.rs`' `check_defaults` unchanged (the new field is `Host` in both constructors).
- `ch9-1c-tables.py selftest` (`device`: a hand case with the matches, a failed device launch, a device error outside
  1.01×; `kinds`: the ns per unit of a hand case), `common.py selftest`.
- `ch9-1-runs.sh` with `DRY_RUN=1`: `DEVICE_SPLITS=1x72` adds `dev-…-1x72-a` and `-b` with `--backend cuda` and
  `F_DEVICE`; without it nothing changes (the launch list diffed against `main`'s). `shellcheck`.
- On locust before the campaign: `compare --backend cuda` on w1-10 at 10⁻⁶ (errors within 1.01× the host's;
  the Work table's counts equal the host's).

## Checks

`/verify` for `tetraleaf-validate` and the tools: fmt; Clippy of the crate (default, `cpu`, `cpu,metal`, `rustfft`) and
the workspace; the `cuda` check of validate; docs; `cargo test -p tetraleaf-validate` (the M6; the large test at
opt-level 1); `tests/device_fmm.rs` with `cpu` at 1 and 2 ranks; the selftests; shellcheck. On locust: Clippy of
`tetraleaf-validate` with `cpu,cuda`, `tests/device_fmm.rs` with `cpu,cuda`. No library change, so no D9, no MPI list
beyond CI's.

## Machine runs

All on locust from this branch's tree (`/data/ucahtbe/fmm/tbetcke/h-ch7-6`), out-dir outside it
(`/data/ucahtbe/runs/ch7-6/`), detached (`nohup`), `GATE=1` (locust is shared: the gate's load and the user's other
projects), release builds, the BLAS threads at 1:

1. `tools/fmm3d/build.sh driver` (the relink, CH9.0b2's dipole file); the grid tables of Kathleen's CH9.1b
   (`fmm-archive/kathleen/runs/ch9-1b/node/grid-*.md`) copied to `/data/ucahtbe/runs/ch7-6/grid-k/`.
2. Builds: `cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d --example helmholtz_boxes`;
   `CARGO_TARGET_DIR=target/cuda cargo build --release -p tetraleaf-validate --features cuda --example
   helmholtz_fmm3d`.
3. The device smoke (above) and a device dry run: `DEVICE_SPLITS=1x72 … dry` on w1-500, w2-500, w3-100, w3u-200 (the
   largest), to know the device's seconds and memory before the campaign.
4. The campaign, announced to the other lanes first:
   ```sh
   EPS=T3 SPLITS="72x1 4x18 2x36 1x72" CROSS_SPLIT=2x36 DEVICE_SPLITS=1x72 REPEAT=1 GATE=1 TIER=1,2 \
       GRID_DIR=/data/ucahtbe/runs/ch7-6/grid-k \
       ROWS='^(w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|lv-w1-100|ck-w1-10|yk-w1-10|dp-w1-100|cd-w1-100)$' \
       tools/helmholtz/ch9-1-runs.sh /data/ucahtbe/runs/ch7-6/node tier
   ```
   About 2.2 h for the host and FMM3D (CH9.1b's estimate at four splits) plus the device's (from the dry run;
   expected under 1 h: 108 launches on the 18 rows).

Outputs to `~/projects/fmm-archive/locust/runs/ch7-6/`; the report carries the tables only.

## Constraints and risks

- §2 constraint 1: Laplace untouched (the harness and tools only; `Case::backend` defaults to the host).
- Constraint 2 (determinism): the device's outputs are the host's within its contracts, not bit for bit; the
  checksums of the device rows are compared over its launches a and b (bit for bit run to run), not with the host's.
- The device runs the library's defaults, which are the host's choices (the leaf size, the M2L per level, the near
  rules priced by the host's cost model): no device-tuned default exists for Helmholtz (CH7.5g for the near rule's
  device costs, off the list). The report says so; it reads no new default.
- The device's per-call regions (each translation and leaf call moves its level's multipoles or window's locals,
  CH7.8): the device times include them; the transfers per evaluation are reported so CH7.8 has its baseline.
- One rank on the device: a host-fallback call (a level above the kernels' degrees, Classes' M2L, the diagonal form's
  other pairs above `rcr_max_degree`) runs on that rank's 72 threads, and the host's table build at one rank.
- Device memory (96 GB): the largest cases may not fit (the RCR and diagonal tables uploaded at attach); a failure is
  a named row (above).
- locust is shared with the user's other projects (the memory `locust-shared-with-other-projects`): the gate checks
  the load; `/data` at 91 % (164 GB free) holds a new tree, two target directories and the outputs.

## Pending runs

None. The campaign ran on locust on 2026-12-16, 12:10:01–13:47:10 (838 launches, every one exit 0, the other users at
3–5 % CPU throughout), after the smoke and the device dry run (every launch exit 0); the report
`tetraleaf-validate/results/helmholtz-ch7-6.md`, the raw outputs in `fmm-archive/locust/runs/ch7-6/`.

## Results

- Done when 1: the 18 rows ran (FMM3D at Kathleen's matches; ours at four splits): the node's best split 4 × 18 (gmean
  1.078 of each case's best), ours ÷ FMM3D 0.33 (closest) and 0.34 (within 5 %) over 51 cases, 4 flagged (W2 and W3 at
  kD = 10, the cube at 10⁻³); report §1–§2, §5–§6.
- Done when 2: the device ran the 17 rows with ours at each ε (102 launches, none failed), labelled apart: ÷ FMM3D 1.87 /
  1.95 (0.45 on the large rows), ÷ the host's best split 5.71 (evaluation 1.29), ÷ 1 × 72 3.83 (evaluation 1.18, faster on
  14 of 51); valid on 48 of 51 (W1 at kD = 10 at round-off); report §3.
- Done when 3: per level and kind against 1 × 72 with ns per unit (M2L 0.82× summed, the leaf step with the rest 0.40×,
  P2M, P2L, L2L, M2M 4–10×: the per-call regions), the placement (every kind on the device), the transfers and launches
  per evaluation, the first evaluation apart; report §3–§4.
- Accuracy: every launch within ε at the samples (at most 0.36 ε, host and device); determinism: one checksum per case
  over splits and launches.

## Deviations

- `tests/device_fmm.rs`' Helmholtz check on 20,000 points, not "a small W1" at kD = 10 alone (one leaf, round-off), and
  the Laplace smoke there gated to one rank (its harness's); both recorded under "Changes".
- The "Device" table's byte columns hold MB under names "… bytes" (as built, its text says MB).
- Found in the tables after the runs: `compare`'s "Work" was headed in "Levels"' order over counts in
  `OperatorKind::ALL` order; `ch9-1c-tables.py` reads the counts by position and the example now heads them in their
  order (no number changed, no rerun).
- The per-kind reading: the device's P2P is asynchronous (its time lands in the next synchronising call or the final
  download), so `kinds` compares the leaf step (L2P + M2P + P2P) with the evaluation's rest as one sum; the device's L2P
  and M2P on trees with several leaf levels hold the previous level's P2P. Stated in the report §4.
- FMM3D `default` on W2 at kD = 500 not timed on locust (Kathleen's grid holds `fastker` alone for it); run in the
  crosscheck.
- `main` (CHA.5c, CHA.5d, CH8.5) merged after the runs (98684490): `--backend` re-applied as one of the example's own
  flags under CHA.5d's parser; the smoke (`compare --backend cuda`, the host, `--backend metal` refused), Clippy with
  `cpu,cuda` and `tests/device_fmm.rs` ran again; the campaign not rerun.

## Open questions

None.
