# CH9.0c2a The FMM's dipole P2P on the SIMD kernels

Started 2026-12-14 on `tbetcke/h-ch9-0c2`. Roadmap: "CH9.0c2 The FMM's dipole P2P on the kernels, its prices and
times" (off the priority list; taken by name, the user on 2026-12-14: `/next-task CH9.0c2`). It is split here into two
tasks (`next-task`, "Size": an operator path, its accuracy matrix, the times on two machines and a recalibration of
two price tables are more than one PR):
- **CH9.0c2a**, this task: the operator's dipole P2P on CH9.0c1's kernels, its accuracy against the reference P2P on
  CH9.0b2's matrix, and its time on locust and Kathleen;
- **CH9.0c2b**: the near rules' and the cost model's prices for dipoles per machine class, from CH9.0c2a's measured
  ratios.

Proposal: no §10 row. Constraints of §2: 2 (determinism: threads and ranks bit for bit) and 9 (the machine classes).
CONVENTIONS §3.15 ("Dipole sources", "Level units").

## Goal

The Helmholtz FMM's dipole P2P runs `P2pKernel::evaluate_helmholtz_dipoles` and `evaluate_yukawa_dipoles` (CH9.0c1)
under every `P2pChoice` but `Reference`, which keeps the reference's per-target `p2p_dipoles`. The FMM's dipole errors
stay those of the reference P2P, and the P2P is faster.

## Acceptance (the roadmap's *Done when*, this task's part)

- The Helmholtz operator's dipole P2P runs on CH9.0c1's kernels under every `P2pChoice` but `Reference`, which keeps
  the reference.
- The FMM's dipole errors are within 1.01× the reference P2P's, on CH9.0b2's matrix (below), on each machine class.
- Threads and ranks give the same bits.
- The dipole P2P's time is measured against the reference's on locust and Kathleen: per pair, and the FMM's P2P kind.
- CH9.0c2b: the near rules' and the cost model's prices.

## How the pass is read (before the runs)

- **The settings.** `helmholtz_fmm3d compare --settings defaults` (`Case::defaults`, every builder setting the
  library's: now the kernels) against the same launch of `main`'s binary at this branch's merge base (built in a tree
  and target directory of its own). That is CH9.0b2's path: the defaults with the reference dipole P2P, on the same
  machine class, tree, leaves and degrees, so only the dipole P2P differs.
- **The measure.** The samples' relative ℓ2 errors of φ and of ∇φ against `direct_sum_dipoles` (§9.1, CH9.0b2's
  measure), at ε 10⁻³, 10⁻⁶ and 10⁻⁸.
- **The pass.** Every row, both errors: e_kernel ≤ 1.01 e_reference + 10⁻¹⁵. The floor covers rows whose error is near
  f64's resolution of the oracle; none is expected, and the report names any row where the floor decides.
- **The case set** (CH9.0b2's stages `w1`, `w1-normal`, `w3`; `tools/helmholtz/tasks/ch9-0b2-runs.sh`):
  - NEON on the M6: `w1` to kD 100 (`MAX_W1_KD=100`), `w1-normal` to kD 100, `w3`. Accuracy only.
  - AVX-512 on Kathleen: every case of `w1`, `w1-normal` and `w3` (kD to 500; CH9.0b2's slowest launch there took
    74 s).
  - AVX2 on Kathleen (`--p2p avx2` on both binaries): CH9.0b2's eight AVX2 cases (its report §3: the worst of
    NEON and AVX-512 and the worst of each kind of k).
- **Why not `--p2p reference`.** `P2pChoice::Reference` takes the scalar kernel's machine class, x86's
  (`default_max_points_per_leaf`, the cost classes). On NEON and AVX2 it would build another tree than the kernels'
  class, so its errors are not comparable at 1 %. The tests compare `Reference` within one rank's tree
  (`check_dipole_kernels`); the runs compare against `main`'s binary.
- **The scope widens** (`next-task` rule 1): CH9.0b2's matrix ran the reference P2P everywhere, so no case was left
  out for the kernels; this task reruns its cases as above. Its FMM3D stage compares FMM3D's errors, not ours, and is
  not rerun.

## Read first

- CH9.0c1's record and `tetraleaf-simd`'s `evaluate_helmholtz_dipoles`, `evaluate_yukawa_dipoles`, `HelmholtzMoments`.
- `tetraleaf-exec/src/helmholtz/operator.rs`:
  - "Dipoles", "P2P kernel";
  - `p2p`, `p2p_charges`, `p2p_yukawa`, `moments_of`, `moment_column`, `each_target`, `Scratch`.
- `tetraleaf-exec/src/helmholtz/densities.rs`, "Dipoles" (`moment_index`: the 3c values of a point together, the
  kernel's order).
- `tetraleaf-exec/tests/helmholtz_common/{checks.rs (check_kernels), dipoles.rs (check_dipoles)}`.
- CH9.0b2's record and `tools/helmholtz/tasks/ch9-0b2-runs.sh`, `ch9-0b2-tables.py`; `common.compare_rows`.
- `tetraleaf-validate/examples/helmholtz_leaf.rs` (an MPI-free per-point timing that checks before it times).

## Changes

- **`tetraleaf-exec`**, `helmholtz/operator.rs` only, Helmholtz's paths:
  - complex path: with a kernel, the dipoles' P2P is one `evaluate_helmholtz_dipoles` call over all the leaf's
    targets into the output chunk's two planes of the one vector, as `p2p_charges` does. The moments are the source
    chunk's slice where s = t (scale 1), else times r̂(s|t) (exact) into scratch.
  - Yukawa path: per real column, `evaluate_yukawa_dipoles` on `moment_column`'s triples.
  - Under `P2pChoice::Reference` the reference runs as now.
  - The module docs ("Dipoles", "P2P kernel") and the crate `CLAUDE.md` line say so.
  - The near rules and the cost model keep the charges' prices (CH9.0c2b).
- **`tetraleaf-validate`**:
  - a new MPI-free example `helmholtz_dipole_p2p`: the per-pair time of the dipole kernels against the reference's
    per-target `p2p_dipoles`, the charges' kernel and Laplace's dipole kernel, on the W1 cells of `p2p_kernels`, one
    thread. Every kernel is checked against `direct_sum_dipoles` first.
- **`tools/helmholtz/`**:
  - `ch9-0b2-runs.sh` unchanged: its `BIN`, `CASES`, `SUFFIX` and `AGAIN` run both binaries (the plan's `ARGS` was
    dropped with the amendment);
  - `ch9-0c2a-runs.sh` holds the stages: `accuracy` (the two settings through `ch9-0b2-runs.sh`), `pairs` (the
    example), `fmm` (the timed FMM pairs);
  - `ch9-0c2a-tables.py` on `common.py`: the ratio table, the pass and the times.
- The report is `tetraleaf-validate/results/helmholtz-ch9-0c2a.md`.

No convention, dependency, Laplace path or default other than `P2pChoice::Auto`'s reach changes.

## Tests that prove it

In the Helmholtz FMM's MPI executables (`helmholtz_fmm.rs`, which runs `helmholtz_common/dipoles.rs`), every rank count
of the MPI script:

1. **`check_dipole_kernels`** (new, `helmholtz_common/dipoles.rs`): for each dipole source type and the real, complex
   and Yukawa scenarios of `check_dipoles`:
   - every available ISA's FMM against `P2pChoice::Reference` within `KERNEL_TOLERANCE` (10⁻¹³ relative L2, φ and ∇φ),
     and its errors against the direct sum within the scenario's bound;
   - `Isa::Scalar` with `reference_leaves` equals `Reference` bit for bit (the scalar kernel is the reference's loop);
   - `Auto` equals `Isa::detect()` bit for bit.
2. **`check_dipoles`** unchanged: its builder now runs the kernels (`Auto`), so its 2-thread and one-rank bit identities
   cover them.
3. **Charges unchanged**: a charges-only FMM's output is `main`'s, which `check_dipoles`' "evaluate_sources is
   evaluate" and the existing checks show.
4. **The device path**: `helmholtz_device`'s `host_fallback` keeps the host FMM's bits (its existing checks), now with
   the kernels on both sides.

The example's own check (before any timing): each kernel's sums against `direct_sum_dipoles`, within CH9.0c1's sum
tolerance.

## Checks

- On the M6:
  - `cargo fmt --all -- --check`;
  - `cargo clippy --workspace --all-targets -- -D warnings`;
  - `cargo clippy -p tetraleaf-exec --all-targets --features cpu,metal -- -D warnings`;
  - `cargo doc --no-deps`;
  - `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --lib --tests` at opt-level 1, the Helmholtz test modules;
  - the MPI script's four Helmholtz executables and `helmholtz_node` at 2 and 4 ranks (`run-mpi-tests.sh`, opt-level 1);
  - `cargo test -p tetraleaf-validate`;
  - `bash -n` and `shellcheck` on the scripts; `ch9-0c2a-tables.py selftest`.
- CI: the default suite, the MPI jobs, `run-tests-kernels` (the device test's host fallback).

## Machine runs

- **Accuracy** (the case set above): the M6, correctness only; Kathleen, one node, `run.sbatch`, accuracy only.
- **Per pair** (`ch9-0c2a-runs.sh pairs`, one thread): locust (NEON, Neoverse V2; load checked) and Kathleen (AVX-512,
  AVX2). It decides nothing; it reports the speed-up over the reference and the dipole-over-charge ratio, which
  CH9.0c2b's prices use.
- **FMM** (`ch9-0c2a-runs.sh fmm`): W1 at kD 100, ε 10⁻⁶, real and complex moments, `--settings defaults`, this
  branch's binary against `main`'s. Three launches per setting in A B B A A B, one setting per launch. Locust 1 node
  (8 × 9) and Kathleen 1 node (4 × 10); the P2P kind's seconds and the evaluation.
- Never timed on the M6.

## Constraints and risks

- **Constraint 2:** the kernels add each target's sources in input order and are deterministic per ISA; the
  multi-rank one-rank check covers them.
- **Constraint 9:** the P2P's ISA is `P2pChoice`'s, agreed as for charges.
- **Calibrations measured under the old default** (`next-task` rule 4): the near rules' constants and the cost
  model's P2P prices price dipoles at the charges' kernel already; the kernels make the dipoles' P2P faster than the
  reference that ran under them. CH9.0c2b revisits them; no output depends on them.
- **CH9.1b's dipole rows** were labelled as the reference P2P's. If this merges before they run, they run the kernels,
  and their label changes (a note in the PR and in CH9.1b's line).
- **Effect on Laplace:** none (Helmholtz files only).

## Pending runs

None.

## Done (2026-12-14)

Report `tetraleaf-validate/results/helmholtz-ch9-0c2a.md`. Every acceptance item is met.

- **The operator** runs the dipoles' P2P on the kernels under every `P2pChoice` but `Reference`:
  - the complex path is one `evaluate_helmholtz_dipoles` call per leaf pair into the vector's two planes, the chunk's
    moments as they are for s = t, else times r̂(s|t) in scratch;
  - Yukawa is `evaluate_yukawa_dipoles` per column;
  - `Reference` keeps the reference per target.
- **Tests** (`check_dipole_kernels`, the MPI list at 1, 2 and 4 ranks on the M6):
  - every ISA (scalar, NEON) against `Reference` within 10⁻¹³ relative L2: measured at most 5.8·10⁻¹⁶ (φ) and
    3.9·10⁻¹⁶ (∇φ);
  - `Isa::Scalar` with the reference's leaves equals `Reference` bit for bit, and `Auto` equals NEON's bits;
  - `check_dipoles`' 2 threads and one-rank bit identities now run the kernels.
- **The matrix**: 489 rows, none outside 1.01× + 10⁻¹⁵ (NEON 210, AVX-512 255, AVX2 24). Ratios are 0.989–1.0084
  where the errors exceed 10⁻¹⁴; the floor decided 15 rows at kD 10, with errors of about 2·10⁻¹⁵.
- **Times.**
  - FMM P2P: 10.2–10.8× faster on Kathleen and 2.7–3.1× on locust; the evaluation 3.5–3.9× and 1.9–2.1×.
  - Per pair against the reference: AVX-512 6.2–20.8×, AVX2 2.3–10.5×, NEON 1.1–4.8×.
  - A dipole costs 1.1–1.6× a charge (CH9.0c2b's input).

### Checks run

| command | where | result |
| --- | --- | --- |
| `cargo fmt --all -- --check` | M6 | passed |
| `cargo clippy -p tetraleaf-exec --all-targets`, `-p tetraleaf-validate --all-targets`, `--workspace --all-targets`, all `-D warnings` | M6 | passed |
| `cargo doc --no-deps -p tetraleaf-exec` | M6 | passed |
| `run-mpi-tests.sh run <list> 1 2` and `4` (opt-level 1: every MPI executable, the four Helmholtz FMM ones, `helmholtz_node`, `helmholtz_device`, `mpi_exec`, `invariance`) | M6 | passed |
| `cargo test -p tetraleaf-exec --lib --test helmholtz --test operator`, `cargo test -p tetraleaf-validate` (opt-level 1) | M6 | passed |
| `cargo test -p tetraleaf-validate --example helmholtz_dipole_p2p` (the example's check) | M6 | passed |
| `shellcheck`, `ch9-0c2a-tables.py selftest`, the runs script's dry run | M6 | passed |
| the accuracy matrix | M6, Kathleen 692455 | passed (above) |
| the timed runs | Kathleen 692456, locust | done (report §3, §4) |

`helmholtz_fmm` took 23.8, 22.6 and 20.4 s at 1, 2 and 4 ranks (opt-level 1, M6, loaded); before this task it took 9 s at
one rank at CHA.8a, which ran fewer checks. `check_dipole_kernels` builds 2 + 2 ISAs' FMMs per scenario and source type
on small trees. The device path's host fallback (`helmholtz_device`) passed at 1, 2 and 4 ranks; its CPU-runtime run is
CI's.

### Self-review

By a subagent: no blocking finding; the operator path checked against the chunk layout, the scale, the planes and the
order. Taken:
- the stale docs (operator "Dipoles", `p2p_yukawa`, `fmm` "Operators");
- `check_dipole_kernels` on real moments with gradients and on Yukawa with complex moments (its second column), and
  the `leaves_batched` assert;
- the example's check of every timed dipole variant (real d and damped d at the damped k were timed unchecked), and
  `test = true` so that `cargo test` runs it;
- the runs script refusing `pairs` and `fmm` on the Mac, recording both binaries' revisions in `env.txt`, and naming
  the macOS split;
- the tables script refusing rows whose two runs differ in class or degrees (none did), and no `inf` ratio for equal
  zeros;
- the plan's stale text.

After the fixes, `helmholtz_fmm` passed again at 1, 2 and 4 ranks (24.1, 22.5, 20.5 s), with 12 kernel checks.

Left:
- the example builds `P2pKernel::new` inside the timed call: cheap, and the same for every code;
- the reference's per-pair timing leaves out the operator's `moments_of` and per-target plane copies, so the FMM's P2P
  ratio (report §4) is the operator's;
- reference files without a kernel counterpart are not listed (none exist).

The timed runs used the example before its check widened. Its timed code is unchanged; the widened check passed on the
M6.

### Deviations

- **The reference of the runs** is `main`'s binary, not `--p2p reference`: amended before any run (above).
- **The floor** decided 15 rows (W1 at kD 10 and 10 + i, real moments), as the plan allowed. Their errors are about
  2·10⁻¹⁵ and are printed to three digits.
- **The FMM's evaluation on Kathleen** is the last of three, as planned. The report gives the P2P's share
  (80–84 % of the reference's evaluation, 28–31 % of the kernels').

## Open questions

None.

## Amendments before the runs

- 2026-12-14, before any run: the reference of the matrix and of the timed pairs became `main`'s binary under the same
  defaults, replacing `--p2p reference`. `P2pChoice::Reference` takes x86's class, and its tree differs on NEON and
  AVX2 (found reading `default_max_points_per_leaf` while writing the tables script).
- The AVX2 cases are CH9.0b2's eight (its report §3), not "six".
- `ch9-0b2-runs.sh`'s `ARGS` was not added: the two binaries run through its `BIN`.
