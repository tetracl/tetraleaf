# CH9.1a2a The interface rows: several vectors, potentials only, the memory per node

Started 2026-12-17 on `tbetcke/h-ch9-1a2a`. Roadmap: "CH9.1a2 The harness's remaining rows" (the priority list after
H9, item 6; taken ahead of items 4–5 by the user on 2026-12-17, CH4.7b1 and CHA.6 being in other sessions and CHA.8's
device part colliding with CHA.6), split here into CH9.1a2a (this task) and CH9.1a2b (the volume grid and Laplace's
rows), each with its own *Done when*. Proposal: §10 CH9.1 ("at most two hours per machine …, the other rows the roadmap's CH9.1d", whose harness this
is; added at H9.G); §2 constraints 1 and 9, §9.1 (the measures), §9.2 (FMM3D: the eps chosen by
its error, setup apart).

## Goal

The matrix's ten `vec8`, `pot` and `memory` rows run in the harness on both machines, with their dry-run seconds and
the matrix's cut redone, so that CH9.1d only launches them.

## Acceptance (the roadmap's *Done when*, verbatim)

"the driver runs several vectors in one call (`hfmm3d_s_c_g_vec`, a problem file of m charge vectors) and potentials
only (`hfmm3d_s_c_p`, `_p_vec`), each checked against its one-vector, gradients call; `helmholtz_fmm3d`'s `problem`,
`errors` and `compare` take `--vectors m` and `--no-gradients` (the errors over all vectors, ∇φ's columns a dash without
gradients) and `compare` prints ours' memory per node under `--node-memory`; `ch9-1-runs.sh` runs the matrix's `vec8`,
`pot` and `memory` rows (10) and `ch9-1-tables.py` models their launches; their dry-run seconds on Kathleen and locust
and the matrix's cut redone with them."

The split (this task's own): CH9.1a2's line also asked "ours per level … in `compare` (`--levels`)": CH9.1c1's table
"Levels" (ours per level and kind) is printed by every `compare` since #353, so no flag is added; recorded on the
roadmap's line.

## How the pass is read (before the runs)

- The dry run passes as CH9.1a1's did: every launch of `dry` over the ten rows exits 0 on both machines, each output
  parses (`ch9-1-tables.py dry`), and the header names the vectors and the gradients.
- A row's time is CH9.1a1's launch model (its §"How the pass is read") with the dry run's seconds of the row's own
  launches in place of `estimate`'s factors (memory 0.25, vec8 1.5, pot 0.5 of a like row), times 1.25.
- The matrix's cut: `ch9-1-tables.py matrix` over CH9.1a1's dry directories plus this task's, both machines, at the
  12-hour budget (decision 9's) and at the campaign's two hours (#344's question 3), each row in or not run. Nothing
  here is compared with FMM3D or decides a default.

## Read first

- `docs/helmholtz/tasks/CH9.1a1.md` (the matrix, the store, the launch model), CH9.1c1's (the "Levels" table), CH8.0d's
  (`--node-memory`, `node_memory.rs`).
- `tools/fmm3d/driver.f90` (the `helmholtz` mode, the two-point checks), FMM3D v2.1.0's `src/Helmholtz/hfmm3dwrap.f`
  (`hfmm3d_s_c_p`) and `hfmm3dwrap_vec.f` (`hfmm3d_s_c_g_vec`, `hfmm3d_s_c_p_vec`: charge(nd, n), pot(nd, n),
  grad(nd, 3, n)).
- `tetraleaf-validate/src/helmholtz_fmm3d.rs` (the files), `examples/helmholtz_fmm3d.rs` (`problem`, `errors`,
  `compare`), `src/helmholtz_accuracy.rs` (`Case::vectors`, `Case::gradients`, `Oracle`, `Row::errors`, `Row::node_memory`),
  `examples/helmholtz_accuracy.rs` (its table "Node memory"), `src/helmholtz_flags.rs`.
- `tools/helmholtz/ch9-1-runs.sh`, `ch9-1-tables.py`, `ch9-1-matrix.txt`, `common.py`.

## Changes

`tetraleaf-validate` (the harness) and `tools/` only; no library crate, nothing of Laplace's.

- **The driver** (`tools/fmm3d/driver.f90`, `helmholtz` mode):
  - a problem file of m charge vectors, `NDFMMHV1`: int64 n, s, t = 0, seed, m; real(8) sources(3, n); complex(16)
    charges(m, n) (FMM3D's `charge(nd, n)`); int64 sampled(s). One vector stays `NDFMMHP1`.
  - a ninth argument PG (2 gradients, the default; 1 potentials only): `… TOKEN[,…] [REPEAT [FULL [PG]]]`. The calls:
    m = 1 `hfmm3d_s_c_g` / `hfmm3d_s_c_p`; m > 1 `hfmm3d_s_c_g_vec` / `hfmm3d_s_c_p_vec`; `direct` `h3ddirectcg` /
    `h3ddirectcp` with nd = m. Dipoles and targets keep one vector and PG = 2 (refused otherwise).
  - the output for m > 1 or PG = 1, `NDFMMHO2`: int64 s, t = 0, m, pg; complex(16) pot(m, s), and grad(m, 3, s) where
    pg = 2; the full output `NDFMMHF2`: int64 n, m, pg; pot(m, n), grad(m, 3, n) where pg = 2. One vector with gradients
    keeps `NDFMMHO1` and `NDFMMHF1` byte for byte.
  - `helmholtz-vec-check`, run by the mode before a problem of m > 1 or PG = 1 (as the dipoles' check is): 200 random
    sources, nd = 3 random complex charges, k = 2.5 + 0.5i, eps 10⁻¹²; `hfmm3d_s_c_g_vec` against three `hfmm3d_s_c_g`,
    `hfmm3d_s_c_p` against `hfmm3d_s_c_g`'s φ, `hfmm3d_s_c_p_vec` against the three; stops (status 1) unless each
    differs by at most 10⁻¹² of the largest |value|; prints one line per comparison with the largest difference.
- **The files** (`src/helmholtz_fmm3d.rs`): `Values` keeps one vector; `Values::gradient` empty means potentials only.
  `vectors_problem_bytes(problem, seed)` (`NDFMMHV1`, every vector of the problem); `parse_sampled_vectors` and
  `parse_full_vectors` (each reads O1/F1 as one vector with gradients and O2/F2 as m vectors, with or without
  gradients) returning `Vec<Values>`, the readers `read_sampled_vectors`, `read_full_vectors`; the one-vector functions
  unchanged in their results. `sample_errors_all(values: &[Values], oracle) -> [f64; 2]`: the relative ℓ2 errors over
  all vectors together (the sums of squares added, as `Row::errors`' last entry), ∇φ's NaN without gradients.
  `crosscheck_values` and `crosscheck` without gradients already give ∇φ none; several vectors there are refused (the
  `cross` rows keep one vector).
- **The example** (`examples/helmholtz_fmm3d.rs`): `--vectors m` and `--no-gradients` no longer refused for `problem`,
  `errors` and `compare` (`--degree` and `--table-store` still are; `--reference` refuses m > 1, a `HarnessError` before
  any collective); `problem` writes `NDFMMHV1` where m > 1; the oracle takes the case's gradients flag; FMM3D's runs are
  read as vectors and measured by `sample_errors_all`; ours' errors are `Row::errors`' last entry as now; ∇φ's error
  cells read `–` without gradients; the header's sources line names "m vectors" and "potentials only" where set.
  `compare --node-memory ms`: a table "Node memory" after the existing tables, a row per ε (the accuracy example's
  columns; its row formatting moved into `node_memory` as `NodeMemory::cells` and `NODE_MEMORY_COLUMNS`, the accuracy
  example's output unchanged byte for byte).
- **The matrix** (`ch9-1-matrix.txt`): `vec8` and `pot` become modifiers: a row's other runs with 8 vectors or
  potentials only. The six rows read `node,vec8` and `node,pot`; `memory` rows run ours alone at each ε with
  `--node-memory 100`, one untimed launch per split of SPLITS (the campaign's one split); the ten rows' `needs` become `-`.
- **The runs** (`ch9-1-runs.sh`): `parse` adds `--vectors 8` or `--no-gradients` to `case_args` (problem, ours,
  errors) and the problem's name a `-v8` suffix (its own file and store directory); the driver gets PG = 1 and its
  store prefixes a `pot-` (`pot-grid`, apart from the gradients' outputs of the same problem); stage `ours` runs
  `memory` (`mem-<id>-<ε>-<split>.md`); `dry` runs the memory launch at the first and last ε.
- **The tables** (`ch9-1-tables.py`, on `common.py`): `parse_matrix` accepts the modifiers; `closest` and
  `fastest_within` match on φ alone where ∇φ is a dash; `row_seconds` models `memory` (one ours launch per ε) and the
  modifiers (the `node` model with the row's own dry seconds); `estimate` stays for rows without a dry run.
- **Modelled transfer** (the H7 gate's rule): no data path changes; the driver reads m vectors where it read one
  (16 m n bytes of charges, 16 m s (1 + 3·[pg = 2]) bytes out).
- Docs: the example's `//!` header, `tools/fmm3d/README.md` (the new files and PG), `tetraleaf-validate/CLAUDE.md` (one
  Feature line), the report `tetraleaf-validate/results/helmholtz-ch9-1a2a.md`.

## Tests that prove it

- `check_fmm3d_measures` in `tests/helmholtz_accuracy.rs` (one rank; W1 at about 3,000 points, as now) gains:
  `vectors_problem_bytes` of a 3-vector problem holds every vector's charges in FMM3D's (m, n) order (read back by
  hand); `parse_sampled_vectors` of `sampled_bytes` (O1) equals the one-vector reader; an O2 written by a test helper
  with m = 3, pg = 1 and pg = 2 reads back bit for bit, a short or wrong-magic file is refused; `sample_errors_all` of
  three vectors equals the square root of the summed squares of the three `sample_errors`' parts (computed in the
  test), its ∇φ NaN without gradients; values perturbed by 10⁻⁶ relative give errors within 2× of 10⁻⁶.
- `check_node_memory_cells` (no MPI, or in the same test): `NodeMemory::cells` of a hand-made record against the
  accuracy example's old row text, character for character.
- The driver: `helmholtz-vec-check` on the M6 (FMM3D v2.1.0, `default` and `fastker`), each comparison within 10⁻¹².
- The example by a smoke on the M6, two ranks (correctness only, no time read; decision 3): `problem` and `compare` on
  W1 at kD = 30, ε = 10⁻³ and 10⁻⁶ with `--vectors 3` and with `--no-gradients`, each beside FMM3D's call of the same
  kind (`tools/fmm3d/run.sh`'s binary through `ch9-1-runs.sh`); the rows' errors over all vectors equal `helmholtz_accuracy
  --vectors 3` (`--no-gradients`) at the same settings to the digits shown; FMM3D's φ errors under PG = 1 equal its φ
  errors under PG = 2 at each eps to the digits shown; `--vectors 3 --reference …` refused on every rank.
- `ch9-1-tables.py selftest` gains the modifiers' rows, a φ-only match and the memory model; `common.py selftest`;
  `ch9-1-runs.sh` with `DRY_RUN=1` over the ten rows (`ROWS='^(v8|pot|mem)-'`, every stage), `shellcheck`; a `dry` smoke
  on the M6 over `v8-w1-100` and `pot-w1-100` at a reduced N (`w1:20000@30` through a temporary matrix; no time read).

## Checks

`/verify`: `cargo fmt`; Clippy of `tetraleaf-validate` all targets (with `--features rustfft` too: the example is
built under it); its tests at opt-level 1 on the M6 (the crate's own); docs; the workspace checks on Kathleen
(`check.sbatch root strict`); `python3 tools/helmholtz/ch9-1-tables.py selftest`, `common.py selftest`; `shellcheck`;
`tools/fmm3d/build.sh driver` on the M6, Kathleen (in a job) and locust (every variant). No library crate
changes, so no MPI list beyond the crate's test.

## Machine runs

- Kathleen, one node (`singlenode`, slow nodes excluded), after `tools/fmm3d/build.sh` in a job:
  `run.sbatch 'TIER=1,2 ROWS="^(v8|pot|mem)-" tools/helmholtz/ch9-1-runs.sh <root>/runs/ch9-1a2a-dry dry'`, the release
  build; decides the ten rows' seconds. About an hour by the estimates (`ch9-1-tables.py matrix`'s `a2` rows).
- locust, the same through `tools/gh200/remote.sh`, detached, `GATE=1`, started only when no other session times on
  locust (CH4.7b1 and CHA.6 time there: the gate cannot see this user's own launches, so the processes are checked by
  hand before the start and the run waits for them).
- Not timed in the sense of CH9.1: the seconds budget the matrix only. Nothing runs on the M6 but the smokes.

## Constraints and risks

- Constraint 1: no file of Laplace's paths; `tetraleaf-validate` and `tools/` only. Constraint 9: FMM3D and its outputs
  outside the workspace; the driver stays in `tools/fmm3d/`, built against FMM3D's static library.
- The store's key holds: `tools/fmm3d/build.sh driver` relinks the driver against each variant's existing library and
  leaves `build-info.txt` (the store's key, written by `build` alone) as it is, so FMM3D's stored outputs stay valid;
  the new driver's one-vector, gradients path is the old one's, checked by rerunning one stored grid point per machine
  and comparing its output file byte for byte.
- Risk: FMM3D's vectorised interface may not match its one-vector call bit for bit (other loop orders); the check's
  bound is 10⁻¹² of the largest value, far below every ε of the matrix.
- Risk: locust shared with two other sessions' timings; the dry run waits.

## What was done

- The driver, the files, `helmholtz_fmm3d`'s options, `NodeMemory::cells`, the runs script's modifiers and memory runs and
  the tables' φ-only matches and memory model, as "Changes" says; the tests as "Tests that prove it" (`fmm3d_vectors` in
  `check_fmm3d_measures`, `cells_match_the_table`, the selftest's cases), the M6 smokes recorded in the report §2.
- The dry runs: Kathleen job 693424 (node-c11b-011, 44 launches, 5 failed) and locust (12:29–12:48, `GATE=1`, 44, 2
  failed), every output of ours parsed; the failures FMM3D's memory with 8 vectors at N ≥ 2·10⁶ (report §3), so the matrix's
  `v8-w1-500` and `v8-w3-100` take `fastker` alone. The cut: the ten rows 5.09 h (Kathleen) and 2.00 h (locust) of the
  matrix, the memory rows in at 12 hours, the vec8 and pot rows not run (report §5).
- Report `tetraleaf-validate/results/helmholtz-ch9-1a2a.md`.

## Deviations

- The memory rows run one untimed launch per split of SPLITS (the campaign's one split), not one launch at "the split"
  as first written; corrected in "Changes" at the self-review.
- The Kathleen dry job ran from a second tree (`src/tbetcke_h-ch9-1a2a-dry`) after its first submission failed on the
  options' quoting, while `check.sbatch` ran in the branch's tree at cc3bee3c; locust's dry run used cc3bee3c's driver, and
  the self-review's driver fix was relinked there afterwards and checked byte for byte (report, "Deviations").

## Pending runs

None.

## Open questions

None.
