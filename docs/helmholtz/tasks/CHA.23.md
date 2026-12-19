# CHA.23 `multi_rank`'s run time

Started 2026-12-19 on `tbetcke/h-cha-23` (a solo session, off the lanes). Roadmap: "CHA.23 `multi_rank`'s run time. Added at
group G (its record's checks): the ignored `tests/multi_rank.rs` documents `timeout 1800` but runs 55–64 min in release on
one Kathleen node (2 ranks 3,832 s on `main` 9390844a, 3,757 s with group G; 4 and 8 ranks 3,410 and 3,291 s), and past 30
min oversubscribed on the M6. *Done when:* its cases trimmed or split so that a by-hand run at 2, 4 and 8 ranks fits a
stated bound, or the bound and tetraleaf-exec `CLAUDE.md`'s instruction updated to what it takes. *Needs:* none.
*Machines:* Kathleen (correctness). Off the lanes." An HA task: no proposal §10 row, no issue; acceptance the *Done when*
with constraint 1.

## Goal
The C5.1 host gate (`tetraleaf-exec/tests/multi_rank.rs`) runs at 2, 4 and 8 ranks within a stated bound, every check it
makes kept.

## Acceptance (the roadmap's *Done when*)
Its cases trimmed or split so that a by-hand run at 2, 4 and 8 ranks fits a stated bound, or the bound and tetraleaf-exec
`CLAUDE.md`'s instruction updated to what it takes.

## Where the time goes (read from the code and the record)
70 runs (2 workloads × 7 variants × 5 (precision, p)). Each runs the multi-rank FMM on every rank (a build at N/P and eight
evaluations), then rank 0 alone builds and evaluates two one-rank references over all N = 10⁵ points (the union in rank order,
for the bit-for-bit check, and the points in their own order, for the 100 u_T check and the one-rank errors), eight
single-vector evaluations each, while ranks 1…P−1 wait in the next collective. With R one reference's time, the record fits
total ≈ 70 (R/P + 2R): 2 ranks 175 R = 3,832 s and 8 ranks 148.75 R = 3,291 s both give R ≈ 22 s. So ~90 % of the run is
rank 0's references, serial, and the rank count barely helps.

Two waste terms:
1. **Serial references.** The P−1 other ranks idle while rank 0 computes both.
2. **Repeated references.** The eight-vector variants ("auto, 8 vectors", "batched, 8 vectors") check against one-rank runs that
   evaluate one vector at a time with the builder of "auto" and "batched" (the same settings, `vectors` unset, the same
   resolved strategy): the same two references, computed again (20 of the 70 runs). On one rank the two references of a
   run are moreover the same computation (the union order is the point order).

## Changes (the test file alone; no library code)
`tetraleaf-exec/tests/multi_rank.rs`:
- **Every output gathered to every rank** (it already is: `ranks_common::union` is an all-gather), so any rank can check a run.
- **References spread over the ranks.** A run's two references go to ranks `j mod P` and `(j + 1) mod P` from a running
  counter j; runs are queued until the queued references reach P (or the workload ends), then each rank computes its
  references for the queued runs (no collective inside), compares, and one all-reduce (sum; each slot written by one rank)
  brings the results (values differing, φ/∇φ relative L2 and max differences, one-rank errors) to rank 0, which prints and
  checks exactly as before. Memory: the queued runs' gathered outputs, at most P runs × 25.6 MB per rank (runs on kept references add none), and the kept references (at 8 ranks about 64 MB per rank; corrected at the self-review, the plan said ⌈P/2⌉ runs).
- **References reused.** A rank keeps the references it computed for a single-vector run under the key (precision, p, the
  variant's strategy and mode, near rule, resolved strategy) until the eight-vector variant of the same key takes them (then
  dropped); at one rank a single-vector run is its own reference, kept the same way. The key holds everything the one-rank
  builder reads (`workload.builder(p, settings).near_rule(near).strategy(resolved)`, `vectors` unset), so the reused
  reference is the one the run would have computed.
- **Reference times printed** (the slowest reference rank per queue flush), never asserted, so the record shows R by p.
- Module docs: the command's `timeout` the stated bound (below), the per-rank work described.
- tetraleaf-exec `CLAUDE.md`: the bound named on the line that asks for `multi_rank` by hand ("Tests and MPI", "Before finishing").

Expected (the model above, references R, multi-rank run ≈ R/P): 2 ranks 70 R/2 + 50 R = 85 R ≈ 31 min; 4 ranks ≈ 42.5 R ≈
16 min; 8 ranks ≈ 21 R ≈ 8 min; 1 rank 70 R ≈ 26 min (before 110 R).

Options for the cut (the standing rule: the recommended taken, recorded):
1. **Spread and reuse the references, every case and check kept** (recommended): no check or case lost; the bound from the
   measured times.
2. Trim cases (fewer charge vectors per single-vector variant, or fewer degrees): faster, but changes the gate's measures of
   docs/phase5/README.md ("Accuracy measures": eight vectors).
3. Split into two executables (cube, Plummer): each half the time, the total unchanged.
4. Threads in the one-rank references: bit for bit by the crate's guarantee, but the gate names one thread per rank, and it
   would test the reference with the property it relies on.

Taken: 1. If 2 ranks exceed the bound with it, the reference builds' tables (the default-strategy variants build their M2L
tables in every build, the batched ones load them from the test's cache) are looked at next, from the printed times.

## Tests that prove it
The test itself, run at 1, 2, 4 and 8 ranks in release: 70 of 70 rows, every check as before (0 values differing from the
union, the 100 u_T distribution check, the error ratios, C3.2, C3.3, C6.9, C6.5), "every check passes". The checks are the
same code moved; their inputs (the reference outputs) are the same computations on another rank. A deliberate fault check by
hand: one reference perturbed on a non-zero rank makes the run fail on every rank (then reverted), so the all-reduce carries a
failure from any rank.

## Checks
`/verify` on the M6 (fmt, Clippy, the exec tests at opt-level 1; the test file's change is in an ignored executable, so CI
only type-checks it), `repo-checks.py`. `multi_rank` at 1, 2, 4, 8 in release on Kathleen (correctness; its times are the
bound's evidence, not a performance claim).

## Machine runs
Kathleen, one node (`singlenode`, or `test`/`small` if two singlenode jobs run; the coordinator's note), `run.sbatch` with
the release build and `timeout`-bounded `mpirun` at 1, 2, 4, 8 ranks, `--bind-to core`: decides the stated bound (the
slowest rank count's time with a margin of about 1.3×, rounded up to a quarter hour).

## Constraints and risks
Constraint 1: no library code changes; Laplace's outputs untouched (the test checks them). Constraint 2 (determinism) is what
the test checks; its oracle is unchanged. MPI rules: no collective inside a branch only some ranks take (the references run
between collectives on every rank; each rank's verdict all-reduced as before).

## Results
- **Implemented** (4b3e9935; self-review fixes 36fcb0ad): the test file alone, as planned. The self-review (one subagent)
  found no blocker; fixed: from 16 ranks a one-vector run could still be queued when its eight-vector variant looked for its
  kept references (computed again, the kept ones never used, `cache.is_empty()` failing), now a flush before each
  eight-vector variant; at one rank the kept entry held the outputs twice; module docs and field docs. Recorded, not changed:
  at one rank the eight-vector runs are now checked against the one-vector runs of the same settings (the multi-rank `Fmm` on
  a one-rank world, `Auto` resolved alike, overlap on odd vectors) rather than a separate one-rank build per vector; each is
  the crate's guarantee, and at P ≥ 2 the references are the original's builds.
- **Fault check** (the M6, a reduced variant set by a temporary edit, reverted): a fault in the point-order reference on rank 1
  (2 ranks) and in the union reference on rank 2 (3 ranks) failed the test on every rank, rank 0 listing the failures; 1, 2, 3
  ranks pass without the fault (also after 36fcb0ad).
- **Kathleen job 694025** (node-c11a-011, `singlenode`, 4b3e9935, release, one thread per rank, `--bind-to core`, BLAS 1):
  every check passes at every rank count, 70 of 70 rows each, 0 values differing from the union.

  | ranks | before (s; group G, `main` 9390844a) | now (s) | now ÷ before |
  | ---: | ---: | ---: | ---: |
  | 1 | — | 1,540 | — |
  | 2 | 3,757 / 3,832 | 1,739 | 0.45–0.46 |
  | 4 | 3,410 | 1,272 | 0.37 |
  | 8 | 3,291 | 1,062 | 0.32 |

  The references' share (8 ranks): 780 s of 1,062, the slowest rank per flush; the Plummer sphere at p = 18 dominates (each
  of its references 170–190 s: eight one-thread evaluations of N = 10⁵), and the first batched f64 p = 18 build fills the
  table cache (53 s). The model's 21 R at 8 ranks assumed equal references; the flush waits for its slowest. A further cut
  would need fewer cases (option 2), which changes the gate's measures; not taken.
- **The bound**: `timeout 2700` (the slowest, 2 ranks' 1,739 s, × 1.3 rounded up to the quarter hour), in the module docs'
  command and tetraleaf-exec `CLAUDE.md` ("Before finishing"; the file's 40,000-byte cap, `repo-checks.py`, left no room on the "Tests and MPI" line).
- **Kathleen job 694044** (node-c11a-008, `singlenode`, the final commit 36fcb0ad, as 694025): 16 ranks 777 s, 8 ranks
  1,007 s, every check passes, 70 of 70 rows each, 0 values differing from the union. 16 ranks is the self-review's case.

## Pending runs
None.

## Decisions taken as recommended
- The cut: option 1 (spread and reuse the references, every case kept) (recommended; standing rule, 2026-12-17).
- The bound: 2,700 s, the slowest measured rank count × 1.3 rounded up to a quarter hour (recommended; standing rule,
  2026-12-17).
- One rank's eight-vector references: the one-vector runs' outputs, not a separate one-rank build (recommended; standing
  rule, 2026-12-17): the crate's guarantee either way, and 20 references fewer at one rank.

## Open questions
None (the standing rule).
