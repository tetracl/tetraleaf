# CH5.3 Gate: complex k against FMM3D

Started 2026-12-06 on `tbetcke/h-ch5-3`. Roadmap: "CH5.3 Gate: complex k against FMM3D" (H5; item 18 of the
priority list). Proposal: §10 CH5.3; §2 (constraints 2, 6, 9), §5.6, §8 R12, §9.1, §9.2 (the H5 row).

## Goal

Run our Helmholtz FMM at complex k under the library's defaults and FMM3D's `hfmm3d` at the same zk over the
(Re kD, Im kD) grid on W1 against the same sampled direct sum, and compare their outputs at every target, the
comparison of FMM3D limited to where CH1.4 found it reliable.

## Acceptance (proposal §10, verbatim)

"both codes against the same sampled direct sum over the (Re kD, Im kD) grid, and the full-target crosscheck".
Roadmap: "The comparison with FMM3D is limited for Im kD ≳ 50 as in CH2.5 (CH1.4 report §5, question 2, signed
off 2026-10-28). Also (CH5.2's question 3, signed off 2026-12-06): the all-target ℓ2 reported beside the samples
where the reference covers every point, not gated." *Machines:* Kathleen. Proposal §9.2, H5 row: "the (Re kD,
Im kD) grid on W1, φ and ∇φ both read, since which is the safer measure depends on the field".

Read as (CH2.5's reading, signed off 2026-12-03, carried over to complex k):
- the grid CH5.1a ran on W1 (§9.1's N from Re kD): Re kD ∈ {10, 30, 100, 300, 500} × Im kD ∈ {1, 10, 30, 100,
  300}, §9.1's random complex charges and the constant density (the record's worst: CH5.1a, CH5.1b, CH5.2), at
  ε ∈ {10⁻³, 10⁻⁶, 10⁻⁸} (CH3.6's and CH2.5's three), both codes at the same requested ε, measured with §9.1's
  relative ℓ2 norms of φ and ∇φ, each read, over the same 1,000 sampled targets against the same f64 direct sum
  (`tetraleaf_ref::helmholtz::p2p::direct_sum` at complex k);
- **gated:** ours within ε, φ and ∇φ, at every grid point, density and ε, under the library's defaults
  (`--settings defaults`: `DegreeRule::CALIBRATED` with CH5.1b's complex term, pruning by Im k, Auto's M2L, the
  diagonal form's time rule with S6's damping factor);
- **compared:** FMM3D in R12's region as CH1.4 signed off and CH2.5 applied, with κ read as Im k (CH1.4's
  diagnostic: the misses follow Im k, not Re k): Im kD ≤ 30 at every eps, eps ≥ 10⁻⁶ beyond, FMM3D within 2×
  its eps there on the random charges; outside it (Im kD > 30 at 10⁻⁸) reported, marked outside R12, neither
  gated nor compared. On the constant density FMM3D's errors are reported beside ours, as CH2.5 found its ∇φ
  missing inside R12's region on that density;
- the full-target crosscheck (§9.2): our output at every point against FMM3D `default` at eps = 10⁻¹²
  (`--reference 1e-12`), the all-target relative ℓ2 of φ and ∇φ (the Also) and the worst box of the FMM's deepest
  level, with the reference's own sampled error printed beside them. Where that error is above ε/100 the
  crosscheck is marked reference-limited and read only to it (CH2.5's rule; R12: FMM3D's 10⁻¹² misses at Im kD
  50–300 by up to 1.2·10⁴×). Where it is not, a worst box above 100 ε is a finding, as in §9.1; the box gate against
  our own direct sum is CH5.2's record (3,960 runs, at most 65.5 ε), cited, and the `worst` stage below reruns its
  worst cases here;
- times reported at the same requested ε (ours build and evaluation, FMM3D's call), not matched accuracy; no
  decision rests on them.

## Read first

- Proposal §9.1, §9.2 (H5 row, "Limits"), §5.6, R12; `tetraleaf-validate/results/helmholtz-ch1-4.md` §4–§5 (R12's
  cells, the complex controls, the diagnostic), `helmholtz-ch2-5.md` (the method), `helmholtz-ch5-1a.md` (the grid),
  `helmholtz-ch5-1b.md` (the default's term on three classes), `helmholtz-ch5-2.md` §2 (the worst cases per class).
- `tetraleaf-validate/examples/helmholtz_fmm3d.rs` (`--kd`, `--kim` both taken already), `tests/helmholtz_accuracy.rs`
  (`check_fmm3d_measures`), `tools/fmm3d/run.sh` (`helmholtz_case`: real kD or `i<κD>` only),
  `tools/fmm3d/README.md`, `tools/helmholtz/tasks/ch2-5-runs.sh`, `ch2-5-tables.py`, `common.py`.

## Changes

`tetraleaf-validate`'s test and `tools/` only (development tooling; no library crate):

1. `tools/fmm3d/run.sh`, step `helmholtz`: a case's kD `<re>+<im>i` is complex (the driver's k `re im`, `problem`
   and `compare` `--kd re --kim im`, the names `kd<re>+<im>i`); W1, W2, W3 take N from its real part, as for real
   kD. Every earlier case keeps its commands and names. `tools/fmm3d/README.md` documents it.
2. `tests/helmholtz_accuracy.rs` `check_fmm3d_measures`: a complex-k case (W1 at 2,000 points, k = 30 + 10i,
   complex charges, the constant density, `Case::defaults`, 10⁻⁶) through the same path with the direct sum at
   every point standing in for FMM3D.
3. `tools/helmholtz/common.py`: `compare_case` (a case file's name → workload, N, Re kD, Im kD, density, charges,
   leaf size, for real, `i<κD>` and complex kD) and `compare_reference` (its "Reference:" line), each with a
   `selftest` case: CH2.5's tables and this task's both need them (`ch2-5-tables.py` keeps its own copies; no
   drive-by change).
4. `tools/helmholtz/tasks/ch5-3-runs.sh` (stages below, through `run.sh helmholtz` with the stage's environment) and
   `tools/helmholtz/tasks/ch5-3-tables.py` on `common.py` (`gate`, `cross`, `time`, `check`).
5. The report `tetraleaf-validate/results/helmholtz-ch5-3.md`; `tetraleaf-validate/CLAUDE.md` if a rule changes
   (a pointer only).

No public API, table, layout, convention, dependency or manifest change.

## Tests that prove it

- The acceptance is the runs (below), each against the sampled f64 direct sum.
- `check_fmm3d_measures` (one rank in `cargo test`, 2 and 4 ranks in the MPI list is not needed: the test is not
  an MPI executable of the list; at 2 ranks by hand): the complex-k stand-in, our crosscheck equal to our error
  over all targets to 10⁻¹² relative, within ε, FMM3D's stand-in sampled errors zero, the one-rank boxes equal.
- `run.sh` with `DRY_RUN=1` on a complex case: the driver's k `re im`, `--kd re --kim im`, the names; an earlier
  real and an imaginary case print the same commands as on `main`.
- `common.py selftest` with the new parsers' cases; `ch5-3-tables.py check` on the outputs (every case's runs and
  reference line present).
- The M6 smoke stage: W1 at Re kD 30 (about 7,200 points) at 30 + 10i, both densities, against FMM3D end to end.

## Checks

`/verify` (format, Clippy default, examples and workspace all-targets, `+stable`, the default and workspace tests
at opt-level 1, `cargo doc`); `cargo test -p tetraleaf-validate --test helmholtz_accuracy`, at 2 ranks by hand;
`bash -n` and shellcheck of the scripts; `python3 tools/helmholtz/common.py selftest`. No file of tetraleaf-octree,
-plan or -exec changes, so no MPI list and no D9.

## Machine runs

Kathleen, `singlenode`, one node, release, BLAS threads 1, the slow nodes c11b-004 and c11b-013 excluded; ours at
4 × 10 ranks × threads (CH3.6's and CH2.5's split), FMM3D on 40 OpenMP threads; `--settings defaults`; complex
charges; the reference FMM3D `default` at 10⁻¹². locust (NEON) for the `worst` stage's third class, ours 1 × 72
(run.sh's default off Slurm), FMM3D on 72 threads, the load recorded.

| stage | workload | k D | densities | ε | FMM3D | decides |
| --- | --- | --- | --- | --- | --- | --- |
| `smoke` (M6) | W1 at Re kD 30 | 30 + 10i | random, constant | 10⁻³, 10⁻⁶ | default | the script, the driver's complex k |
| `grid-low` | W1, §9.1's N | Re 10, 30, 100 × Im 1, 10, 30, 100, 300 | random, constant | 10⁻³, 10⁻⁶, 10⁻⁸ | default, fastker | the acceptance |
| `grid-300` | W1 (about 7.2·10⁵ points) | Re 300 × the same Im | both | the same | both | the acceptance |
| `grid-500` | W1 (1,989,437 points) | Re 500 × the same Im | both | the same | both | the acceptance |
| `worst` | CH5.2's worst cases: W1@16 (10⁵, 16 per leaf) at 500 + 3i; W2 (§9.1's N) at 500 + 0.1i; W1 at 500 + 30i; W2 at 10⁵ at 300 + 0.1i | as listed | constant | D1's six | default | the crosscheck on the record's worst, per class |

The `worst` stage runs on all three classes: Kathleen AVX-512 (native) and AVX2 (`H_P2P=avx2`), and locust NEON
(the rule for rules that read `Isa`: CH5.2's worst cases differ per class, NEON's ℓ2 worst W1 500 + 30i). The grid
runs on AVX-512 alone: CH5.1b ran CH5.1a's W1 grid under today's term on AVX-512, AVX2 and NEON against our own direct
sum (0 of 1,980 runs outside), so the per-class question of our errors is answered there; this task adds FMM3D and
the crosscheck, which do not depend on our class. Each stage is its own job; accuracy and checksums share a launch;
times are reported, no decision rests on them.

## Constraints and risks

- Constraint 2: unchanged library code; the checksum printed as in CH3.6. Constraint 6: every number against the
  f64 direct sum; FMM3D's tight output only as the crosscheck's reference. Constraint 9: unchanged.
- Laplace: not touched (`run.sh`'s Laplace steps unchanged; the `helmholtz` step's earlier cases give the same
  commands, checked by `DRY_RUN`).
- The five rules of the plan: no bound lifted, no rule or default changed, so no widened scope and no calibration
  re-opened; no numerical rule changed, so no pair evidence asked; the worst cases the record names (CH5.2 §2) run
  in `worst`, on every class.
- Risks: FMM3D's 10⁻¹² reference at Im kD ≥ 50 is not 10⁻¹² (R12): those crosschecks are reference-limited and
  marked. W2 at Re kD = 500 (3.2 million points) with six eps of FMM3D may take over an hour per class; the
  `worst` stage is its own job. FMM3D `default` memory at Re kD = 500 (CH4.4a: 44 GB at W1, 10⁻⁸) fits the node.

## Pending runs

None. All finished on 2026-12-06; outputs under `~/projects/fmm-archive/kathleen/runs/ch5-3/`,
`~/projects/fmm-archive/locust/runs/ch5-3/` and `~/projects/fmm-archive/m6/runs/ch5-3/`:
- Kathleen, `run.sbatch`, 6 h (3 h for `worst-w2`), slow nodes excluded, outputs `runs/ch5-3/<stage>` at the root:
  688595 `grid-low` (node-c11a-141, 198 s), 688596 `grid-300` (node-c11b-036, 845 s), 688597 `grid-500`
  (node-c11a-141, 3,003 s), 688598 `worst` AVX-512 (node-c11b-036, 1,442 s), 688599 `worst` AVX2 (node-c11a-071,
  1,525 s), 688655 and 688656 `worst-w2` AVX-512 and AVX2 (node-c11a-067, 297 and 215 s). 688598 and 688599 end
  OUT_OF_MEMORY: FMM3D `default` at 10⁻³ on W2 500 + 0.1i was killed (188 GB peak); every other launch of both jobs,
  ours included, ran (the report's §4).
- locust (NEON, 1 × 72): `worst` from 18:25 (spliced outputs, Open MPI 5; kept as `neon-spliced`), again after the
  fix from 19:35 to 19:45 (PID 389111), `worst-w2` at 19:56 (PID 789959); load 15–33 from other users.
- The M6: `smoke`, three times (two spliced, kept as `smoke-spliced*`).

## Results

`tetraleaf-validate/results/helmholtz-ch5-3.md`. Ours within ε in all 150 grid runs (W1, Re kD 10–500 × Im kD 1–300,
both densities, three ε; largest 0.284 ε) and in all 90 runs of CH5.2's five worst cases at six ε on AVX-512, AVX2 and
NEON (largest 0.733 ε, NEON). FMM3D on the random charges in R12's region (read by Im k) within 2× eps in 130 of 130
(1.13×); its ∇φ on the constant density misses inside the region up to 62.6× (φ within 2.03×), as under Yukawa
(CH2.5). The crosscheck, where the reference does not limit (139 of 150 grid case × ε; every worst-case run): our
all-target ℓ2 at most 0.687 ε, our worst box at most 86.3 ε (W2 500 + 0.1i at 10⁻⁷, every class). Times at the same
requested ε 0.17× FMM3D default and 0.35× fastker at Re kD = 500 (geometric means). Found and fixed: Open MPI 5 spliced
`eprintln!`'s pieces into `compare`'s table (`log_line!`; `check` flags it).

## Checks run

On the M6 (`/verify`): `cargo fmt --all -- --check`; `cargo clippy -- -D warnings`, `--examples`,
`--workspace --all-targets` (also `cargo +stable`); `cargo doc --no-deps` (no warnings): passed. At opt-level 1:
`cargo test` (1,580) and `cargo test --workspace` (1,624, 113 ignored) passed; after the `log_line!` change fmt, Clippy
(examples, workspace, `+stable`), `RUSTDOCFLAGS="-D warnings" cargo doc` and `cargo test -p tetraleaf-validate` (104)
again, passed. `helmholtz_accuracy` at 2 ranks (opt-level 1) passed, 30 s. Opt-level 0, one rank: `helmholtz_accuracy`
845 s at load 20–23 (the crate's record 385 s at load about 2, CH2.5's 676 s at 11–15; not comparable, the added
2,000-point case not timed apart). `bash -n` and shellcheck of `ch5-3-runs.sh` (clean); `run.sh` `DRY_RUN` on real,
imaginary and density cases identical to `main`; `common.py selftest`; `ch5-3-tables.py check` on every output
directory. The MPI list (`run-mpi-tests.sh`) not run: no file of tetraleaf-octree, -plan or -exec changed. A
self-review by a subagent: nothing blocking, every spot-checked number matched; its six notes applied (the wording of
FMM3D's misses and of the reference's errors, the box measure's definition in §4 and question 2, CH5.2's W2 300 + 0.1i
at §9.1's N run as `worst-w2`, the records, the crate's CLAUDE.md and the test's docs).

## Open questions

The report's §7, for sign-off: 1. R12 and §9.2 under complex k (FMM3D's ∇φ on the constant density); 2. §9.1's
record of the worst box under complex k, with its measure named; 3. the acceptance as read.
Signed off 2026-12-06 by the user, "Q1-3 as recommended": the proposal's R12 row, §9.1 and §9.2 ("Limits" and the
H5 row) amended inline "(amended at CH5.3)", with Appendix A's line; the acceptance as read.
