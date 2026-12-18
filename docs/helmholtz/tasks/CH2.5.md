# CH2.5 Gate: Yukawa against FMM3D

Started 2026-12-03 on `tbetcke/h-ch2-5`. Roadmap: "CH2.5 Gate: Yukawa against FMM3D" (H2; item 15 of
the priority list). Proposal: §10 CH2.5; §2 (constraints 2, 6, 9), §9.1, §9.2 (the H2 row), §8 R12.

## Goal

Run our Yukawa FMM (k = iκ under the library's defaults) and FMM3D's `hfmm3d` at the same purely
imaginary zk on W1 and W3 over κD against the same sampled direct sum, and compare their outputs at
every target, the comparison limited to where CH1.4 found FMM3D reliable.

## Acceptance (proposal §10, verbatim)

"both codes against the same sampled direct sum over κ D on W1 and W3, and the full-target
crosscheck, on Kathleen or the M3 Max; skipped, with the reason recorded, if CH1.4 found FMM3D
unreliable for purely imaginary zk". Roadmap: the same, limited by CH1.4's sign-off (report §5,
question 2, 2026-10-28) to where FMM3D met its eps: κD ≤ 30 at every eps, eps ≥ 10⁻⁶ (up to 2×)
beyond; the sampled direct sum the measure; CH2.5 not skipped. *Machines:* Kathleen.

Read as (CH3.6's reading, which the user accepted on 2026-11-02, carried over to k = iκ):
- every case at ε ∈ {10⁻³, 10⁻⁶, 10⁻⁸} (D1's range, CH3.6's three), both codes at the same requested
  ε, measured with §9.1's relative ℓ2 norms of φ and ∇φ over the same 1,000 sampled targets against
  the same f64 direct sum (`tetraleaf_ref::helmholtz::p2p::direct_sum` at k = iκ, × 1/(4π));
- **gated:** ours within ε at every case and ε (under the library's defaults, `--settings
  defaults`: Yukawa's degree rule with the CH2.3d2 term, pruning at θ_D = 0.01, Auto's Yukawa M2L);
- **compared:** FMM3D's errors in R12's region (κD ≤ 30, every ε; κD > 30, ε ≥ 10⁻⁶), FMM3D within
  2× its eps there as CH1.4 found; outside it (κD > 30 at 10⁻⁸) FMM3D's errors are reported and
  marked outside R12, neither gated nor compared;
- the full-target crosscheck (§9.2): our output at every point against FMM3D at eps = 10⁻¹²
  (`--reference 1e-12`), the relative ℓ2 of φ and ∇φ over all targets and the worst box of the
  FMM's deepest level; the reference's own error at the samples printed beside it. At κD 50–300
  FMM3D's 10⁻¹² misses (R12: up to 1.2·10⁴×, about 10⁻⁸): there the crosscheck is read only to the
  reference's sampled error, and the box measure against our own direct sum is CH2.3d2's record
  (`helmholtz-ch2-3d2.md` §3, at most 86.5 ε), cited, not rerun;
- times reported at the same requested ε (ours build and evaluation, FMM3D's call), not matched
  accuracy: §9.2 times at matched accuracy only after CH4.5 and CH7.6, and none is asked of H2.

## Read first

- Proposal §9.1, §9.2, R12; `tetraleaf-validate/results/helmholtz-ch1-4.md` §4–§5 (R12's cells),
  `helmholtz-ch3-6.md` (the method), `helmholtz-ch2-3d2.md` (Yukawa's worst cases and box measure),
  `helmholtz-ch2-1b.md` (Yukawa's trees: W1 at a fixed N, `w1:<n>`).
- `tetraleaf-validate/examples/helmholtz_fmm3d.rs` (`--kim` exists; `compare`, `problem`),
  `src/helmholtz_fmm3d.rs`, `tests/helmholtz_accuracy.rs` (`check_fmm3d_measures`).
- `tools/fmm3d/run.sh` (`helmholtz_case`: the driver gets `$kd 0`, real k only),
  `tools/fmm3d/README.md`, `tools/kathleen/jobs/fmm3d.sbatch`, `tools/helmholtz/common.py`
  (`compare_rows`).

## Changes

`tetraleaf-validate` and `tools/` only (development tooling; no library crate):

1. `tools/fmm3d/run.sh`, step `helmholtz`: a case's kD `i<κD>` is purely imaginary (the driver's k
   `0 κD`, `problem` and `compare` `--kd 0 --kim κD`, the names `kdi<κD>`); `H_CHARGES` (`complex`,
   CH3.6's and the default, or `real`, Yukawa's path: §9.1's real charges), passed to `problem` and
   `compare`, the problem's and the case's names ending `-real`; `H_LEAF_SIZE` (empty, the library's,
   or n, `compare --leaf-size`, names ending `-n<n>`). Every earlier case keeps its problem file, names and
   results (its commands gain `--kim 0 --charges complex`, the example's defaults).
   `tools/fmm3d/README.md` documents them.
2. `helmholtz_fmm3d compare --leaf-size n` (`Case::max_points_per_leaf`), named in the header.
3. `tests/helmholtz_accuracy.rs` `check_fmm3d_measures`: a Yukawa case (W1 at 2,000 points, κD = 30,
   real charges, `Case::defaults`, 10⁻⁶) through the same path with the direct sum at every point
   standing in for FMM3D: the crosscheck equals our errors at all targets, the problem file's
   charges real.
4. `tools/helmholtz/tasks/ch2-5-runs.sh` (stages `smoke` on the M6; `gate`, `worst`, `controls` on
   Kathleen through `fmm3d.sbatch helmholtz` with the stage's environment) and
   `tools/helmholtz/tasks/ch2-5-tables.py` on `common.py` (`gate`: ours against ε, FMM3D in and outside
   R12's region; `cross`: the crosscheck; `time`).
5. The report `tetraleaf-validate/results/helmholtz-ch2-5.md`; `tetraleaf-validate/CLAUDE.md`.

No public API outside `tetraleaf-validate`, no table, layout, convention, dependency or manifest
change.

## Tests that prove it

- The acceptance is the runs (below), each against the sampled f64 direct sum.
- `check_fmm3d_measures` (debug, one rank in `cargo test`, at 2 ranks by hand): the Yukawa stand-in
  above, our crosscheck equal to our error over all targets to 10⁻¹² relative, FMM3D's stand-in
  sampled errors zero.
- `run.sh` with `DRY_RUN=1` for each stage: the commands, the driver's k and the names.
- The M6 smoke run: W1 at 10⁴ points at κD = 1, 30, 100 against FMM3D, both variants (the driver's
  imaginary k end to end: FMM3D's errors at κD ≤ 30 within its eps as in R12).

## Checks

`/verify` (format, Clippy default, examples and workspace all-targets, the default and workspace
tests, `cargo doc`, the MPI list at 2 and 4 ranks); `cargo clippy -p tetraleaf-validate
--all-targets -- -D warnings`, `cargo test -p tetraleaf-validate`; `bash -n` and shellcheck of the
scripts; `python3 tools/helmholtz/common.py selftest`. No Laplace file changes, so no D9.

## Machine runs

Kathleen, `singlenode`, one node, release, BLAS threads 1, the slow nodes c11b-004 and c11b-013
excluded; ours at 4 × 10 ranks × threads (CH3.6's split), FMM3D `default` and `fastker` on 40 OpenMP
threads; ε 10⁻³, 10⁻⁶, 10⁻⁸; reference eps 10⁻¹²; `--settings defaults`; real charges.

| stage | workload | κD | decides |
| --- | --- | --- | --- |
| `gate` | W1 at 10⁶ (`w1:1000000`), W3 at 10⁶ (`w3:1000000`) | 0.1, 1, 3, 10, 30, 100, 300, 1000 | the acceptance |
| `worst` | W1 at 10⁵, 16-point leaves, constant density (CH2.3d2's worst box) | 30, 100, 300, 500, 1000 | the crosscheck on the record's worst case |
| `controls` | W1 at 10⁶, complex charges (§9.1's) | 10, 100 | Yukawa's complex-charge path |

The R12 cells at N = 10⁶ (κD 1–300) lie on this grid, so FMM3D's errors are compared on its own
earlier record too. Each stage is its own job; accuracy and checksums may share a launch, times are
reported but no decision rests on them.

## Constraints and risks

- Constraint 2: unchanged library code; the checksum printed as in CH3.6. Constraint 6: every
  number against the f64 direct sum; FMM3D's tight output only as the crosscheck's reference.
- Laplace: not touched (`run.sh`'s Laplace steps unchanged; the `helmholtz` step's earlier cases
  give the same commands).
- Rule "a bound is checked on the worst case the record names": the `worst` stage runs CH2.3d2's
  worst-box case (W1@16, constant density) over κD 30–1000; its box measure against our own direct
  sum stays CH2.3d2's record.
- Risks: FMM3D's reference at κD 50–300 is not 10⁻¹² (R12); the crosscheck there is reported with
  the reference's own sampled error. FMM3D's `fastker` may not apply to imaginary k (reported as it
  runs).

## Pending runs

None. Kathleen, from 7778e3d9 (`tools/kathleen/sync.sh`), 2026-12-03, all finished, no launch failed:
- 687283 `run.sbatch` `ch2-5-runs.sh … gate-w1`, node-c11a-041, 456 s;
- 687284 `run.sbatch` `ch2-5-runs.sh … gate-w3`, node-c11a-042, 413 s;
- 687286 `run.sbatch` `worst` and `controls`, node-c11a-042, 45 + 104 s.
Outputs fetched to `fmm-archive/kathleen/ch2-5/`. The M6: the `smoke` stage, and `helmholtz_boxes` on
W1@16's constant density at κD = 300 and 500 (our own direct sum at every point, §4 of the report).

## Results

`tetraleaf-validate/results/helmholtz-ch2-5.md`. Ours within ε at all 48 gate points (W1 and W3 at 10⁶, κD
0.1–1000, three ε), the largest 0.123 ε, and at all 69 with the worst-case and control stages (0.191 ε).
FMM3D in R12's region within 2× eps on all 84 gate points (1.17× at most); outside it up to 15.6× at 10⁻⁸.
New: on W1's constant density FMM3D's ∇φ misses inside R12's region (up to 33× at κD = 100, 10⁻⁶; φ within
eps). The crosscheck reproduces our own box measure (36.05 ε at κD = 300, 10⁻⁶, CH2.1d3c2's job 687210) where
the reference is accurate; at 10⁻⁸ and κD ≥ 100 the reference limits it. CH2.3d2's 86.5 ε (κD = 500, 10⁻⁸) is
0.22 ε under today's defaults, on both machines. Times at the same requested ε: ours 0.11–0.72× FMM3D default
and 0.27–0.78× fastker at 10⁶.

## Checks run

On the M6 (`/verify`): `cargo fmt --all -- --check`; `cargo clippy -- -D warnings`, `--examples`,
`--workspace --all-targets` (also `cargo +stable`); `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps`: passed.
At opt-level 1: `cargo test` (1,564) and `cargo test --workspace` (1,608) passed; `helmholtz_accuracy` at 2
ranks passed (28.1 s). Opt-level 0, one rank: `helmholtz_accuracy` 676 s at load 11–15 (the crate's record
385 s at load about 2; not comparable, the added Yukawa case not separated). shellcheck: `ch2-5-runs.sh`
clean, `run.sh` the findings of `main`'s copy; `DRY_RUN` of every stage. The MPI list (`run-mpi-tests.sh`)
not run: no file of tetraleaf-octree, -plan or -exec changed. A self-review by a subagent: nothing blocking;
its six findings fixed (d350dc0a, the records).

## Open questions

The report's §7: 1. R12's row and §9.2 amended for cancelling fields (a proposal correction, for sign-off);
2. the acceptance as read. Signed off 2026-12-03 by the user, "Q1 and 2 as recommended": the proposal's R12
row, §9.1, §9.2 ("Limits" and the H5 row) amended inline "(amended at CH2.5)", with Appendix A's line.
