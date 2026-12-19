# Helmholtz progress log

Newest entries at the bottom. `/next-task` appends one entry per task, in that task's pull
request, using this template:

```
## YYYY-MM-DD: <ID> <title>
- Done:
- Tests:
- Checks: ran …; pending …
- Decisions: none, or D… signed off; questions for sign-off …
- Laplace: unchanged bit for bit (how shown), or not touched
- Follow-ups:
```

## 2026-10-26: Planning imported
- Done: the proposal, draft 0.8, in `docs/design/helmholtz-fmm-proposal.md` (draft 0.7 reviewed
  against RLST 0.12 from the repositories only, nothing compiled); its Section 10 as
  `docs/helmholtz/roadmap.md`; the skills `/next-task`, `/verify` and `/milestone-gate` in
  `.claude/skills/`; root `CLAUDE.md` pointed at them.
- Tests: none.
- Checks: none run; the compile and test checks of the review are CHR.2 and CHR.4.
- Decisions: none yet; D0 (the proposal as the plan) and D9 (noise) come first.
- Laplace: not touched.
- Follow-ups: `/next-task` (D0, D9, then CHR.2 and CHR.4).

## 2026-10-26: CHR.2 Move to RLST 0.12
- Done: `rlst` 0.12.0 for the workspace and `octree/` (no source change; green-kernels'
  `[patch]` stays on 0.10.2); `deny.toml` and the CI job `run-licence-check` (fftw-sys
  stated as GPL); `cmake` dropped from CI (no crate runs it: trap job 608744 and on
  locust), kept unused on locust and Kathleen; docs.
  Report `fmm-validate/results/helmholtz-chr-2.md`.
- Tests: no new test; 48 Laplace outputs of `main` and the branch compared byte for byte
  (identical); the licence check's negative case with FFTW enabled.
- Checks: ran `/verify` on the M3 Max (all pass; MPI at 2 and 4), Kathleen 608726 (all pass
  but the known `spikes/p2p-simd` failures), 608727 (correctness, 2 nodes), 608733 (weekly
  examples), 608744 (cmake trap), locust (every check of root `CLAUDE.md` but its MPI
  list, dropped by the user; the ignored CUDA tests; the cmake trap). Nothing pending.
- Decisions: D0 and D9 signed off 2026-10-26; D9 clarified the same day: one-sided
  (faster passes with identical bits), five runs per side in A B B A order from CH2.0 on,
  never pooled; the licence check a separate CI job.
- Laplace: unchanged bit for bit (48 full outputs, fixtures, bit-identity and invariance
  tests); benchmarks within noise (D9 as clarified) on the M3 Max, Kathleen and locust.
- Follow-ups: CHR.4 (next runnable); CHR.3's `fftw` job needs an allowance for the fftw-sys
  clarification.

## 2026-10-27: CHR.4 FFTW on the machines
- Done: `tools/fftw/probe.sh` (with a README) prints a machine's FFTW as RLST sees it and
  runs RLST 0.12's own tests with `fftw_system` in a copy outside the workspace; the
  `fftw-probe` workflow runs it on CI. Records in `tools/m3max/machine.md` (new),
  `tools/gh200/machine.md`, `tools/kathleen/machine.md`, `tools/ci/machine.md` (new).
  Report `fmm-validate/results/helmholtz-chr-4.md`.
- Tests: no workspace code changed. RLST's `cargo test --locked --features fftw_system`
  (789 passed, `fftw_check_allocations` 10 checks, `fftw_determinism` 10 scenarios) on
  each machine. FFTW: M3 Max Homebrew 3.3.11 without SIMD; locust spack 3.3.11 NEON
  (loaded from the view, not the RPM's 3.3.8); Kathleen module 3.3.10
  SSE2/AVX/AVX2/AVX-512; CI Ubuntu 3.3.10 SSE2/AVX. Both precisions everywhere.
- Checks: ran `/verify`'s default and workspace checks on the M3 Max, `shellcheck` and
  `dash -n` on the probe, the probe on the four machines (Kathleen job 608854, CI run
  40481567890), and PR #127's CI. Nothing pending.
- Decisions: none.
- Laplace: not touched (no crate, manifest or lock file changed).
- Follow-ups: S9 (CH0.9) is unblocked; its FFTW timings on the M3 Max are scalar code (R22),
  an input to D7.

## 2026-10-27: CH0.1 S1: rotation blocks at large degree
- Done: the spike `spikes/rotation-blocks/` (a member outside the default members): the
  Gumerov–Duraiswami y-rotation blocks in the orthonormal real basis (N Rₙ in the
  storage of CONVENTIONS §3.6), in a compact cos/sin layout, with z-y-z blocks built
  from them; an mpmath reference (`tools/reference.py`, Wigner's sum at 0.61 n + 40
  digits, the real-basis map checked against the definition). Report
  `spikes/rotation-blocks/SPIKE_REPORT.md`.
- Tests: six in `tests/accuracy.rs`, all passing in release: 12,914 sampled reference
  entries at n ≤ 1000 (worst 5.0e-15 over six angles, 3.4e-15 at the octree's); ‖O Oᵀ − I‖ ≤ 4.4e-14 to
  n = 1000; N-conjugated `rotation::blocks` at p ≤ 30 (1.8e-14); the definition at
  n ≤ 20; the β/π − β sign rule to n = 1000 (6.7e-15, not bit for bit); the group
  property at n = 500 (1.2e-14). Conjugated blocks: 1e-14 lost from n = 28–43, 1e-8
  from n = 94–140, non-finite at 515. Time: 1.8 ns per stored value (3.8 ms at p = 144,
  1.2 s at p = 1000), about 4.5× faster than `rotation::blocks` + N at 20 ≤ p ≤ 82
  (2.2× per stored value; the compact y-rotation set has half the values).
- Checks: ran `/verify` on the M3 Max (default and workspace checks, `cargo doc`, the
  licence check, no fftw-sys; the spike's tests with `--include-ignored` in release);
  `reference.py --check` byte for byte. No machine runs. Nothing pending.
- Decisions: signed off 2026-10-27, as recommended (report §8): GD at every degree for the
  Helmholtz tables, the conjugated blocks only as the test reference at p ≤ 30; the
  generate-or-store threshold of §5.2/§7 a memory rule from the node budget, with the
  per-call generation cost (large near the root) measured in CH0.8 or CH2.2.
- Laplace: not touched (only the spike, its member entry and its lock-file entry).
- Follow-ups: CH1.2 implements GD with the wedge-only recursion and the telescoped,
  exponent-carrying Legendre functions (report §2.3); §3.15 item 5 takes the sign rule.

## 2026-10-27: CH0.2 S2: coaxial coefficients
- Done: the spike `spikes/coaxial/` (a member outside the default members): the
  Gumerov–Duraiswami recursions in m and n for (S|R) and (R|R) = (S|S) in the real
  orthonormal basis, in the triangle n′ ≥ n with the index symmetry, and the halved
  table; the coefficients by projection on a sphere (FMM3D's stabilised point and shoot,
  least squares from value and radial derivative); the FMM-weighted error (weights from
  the jₙ envelope over the box); an mpmath reference (`tools/reference.py`, the Gaunt sum,
  checked against the addition theorems to 5.0e-49) and a full-table arbitrary-precision
  check (`tools/full_table.py`). Report `spikes/coaxial/SPIKE_REPORT.md`.
- Tests: seven in `tests/accuracy.rs`, all passing in release: 21,809 reference entries in
  120 configurations (p ≤ 371, k a ≤ 300, real, complex, imaginary k), projection
  ≤ 1.2e-12 FMM-weighted everywhere, recursion ≤ 8.0e-15 where stable; whole tables at
  k a = 40 ≤ 8.6e-14; start values 3.3e-14; (R|R) imaginary parts structurally zero by
  the recursion and below 4.4e-14 (M2M weights) by the outer-sphere projection;
  i^{n−n′} (E|F) real for imaginary k; the triangle shared bit for bit by both variants;
  the rectangular table a block of the square bit for bit.
- Findings: R2 confirmed. For real k the recursion meets 1e-12 weighted to k a = 50 and
  fails beyond (1.6e-8 at 100, O(1) from 200), independent of ε and p; strongly damped
  and imaginary k show no instability to 300. Per-entry relative error is unreachable at
  large p by any f64 method (tables span 10²⁰⁰). Time per table (one thread): recursion
  85 ms, projection 5.1 s at p = 371; a halved M2L table is 132 MiB there.
- Checks: ran `/verify` on the M3 Max (format, Clippy default, examples, workspace and the
  spike's all-targets, `cargo doc`, the default (823) and workspace (884) tests, the
  licence check, no fftw-sys; the spike's tests with `--include-ignored` in release);
  `reference.py --check` byte for byte. A self-review by a subagent; its findings are
  fixed (the weights, test 6, the reality check, the report's numbers). No machine runs.
  Nothing pending.
- Decisions: signed off 2026-10-27, as recommended (report §8): (1) the coaxial tables
  by the recursion (triangle, index symmetry) where Re(k) a ≤ 40, by projection above;
  (2) CH0.2's acceptance met in the FMM-weighted error, bound 1e-11, not per-entry
  relative error; (3) R2's fallback the projection instead of signatures, with the
  coaxial table memory (132 MiB per M2L table at p = 371) and the table-free projection
  carried into §7 and CH0.8; (4) §3.15 item 6 states the symmetries, (S|S) = (R|R) real
  for real k, the Yukawa powers of i and the recursion signs; the scale's radius is left
  to CH0.3 and CH1.1 (proposal §3.4's half-width until then; the spike used the
  circumradius).
- Laplace: not touched (only the spike, its member entry and its lock-file entry).
- Follow-ups: CH0.7 (S7) uses the coaxial prototypes; the table code (CH1.2/CH2.2)
  implements the rule of question 1; §3.15 item 6 takes the symmetries and the Yukawa
  phases; CH0.3 and CH1.1 fix the scale's radius; CH0.8 takes the coaxial table memory
  and the table-free projection; the proposal's R2 and §7 take decision 3 at its next
  draft.

## 2026-10-28: CH0.3 S3: radial functions
- Done: the spike `spikes/radial/` (a member outside the default members): jₙ, hₙ of
  complex argument (0 ≤ arg z ≤ π/2), iₙ, kₙ of real argument and their derivatives,
  scaled by sⁿ and the exponential factor; j and i by Miller's method in ratio form
  (FMM3D's start test), h and k upward, derivatives from neighbouring orders; an mpmath
  reference (`tools/reference.py`: J and I from mpmath, h and k from their exact finite
  sums, DLMF 10.49.6 and 10.49.12); the range, truncation and timing examples. Report
  `spikes/radial/SPIKE_REPORT.md`.
- Tests: five in `tests/accuracy.rs`, all passing in release: 13,174 reference entries in
  571 sets over every operator's range (leaves to c_leaf = 2, levels to k a = 650, orders
  to 1482, |z| from 10⁻¹² to 4550, real k, k = κ(1 + iη) with η = 0.1, 1, 10, imaginary k,
  Yukawa), worst 6.5e-14 (≤ 3.6e-15 on the leaf and low-frequency ranges); the Wronskians
  on a dense grid ≤ 5.4e-14; Yukawa's real path equal to the complex path at z = ix bit
  for bit; finite everywhere (Yukawa to κρ = 4550) and exact at z = 0; scale consistency.
- Findings: the exponential factor is needed for range (without it kₙ at the nearest
  distance underflows f64 from κa ≈ 405, and Yukawa leaves have no wavelength bound); in f64 every power-scale radius works
  (10^±54 at worst), the double factorials cannot be absorbed (10^±2000 at k a = 650);
  f32 would need a per-degree scale on low-frequency levels (D3). FMM3D 2.1.0's scale is
  min(|k| w, 1) with the full width. Yukawa's degree for a relative tolerance grows like
  √(κ a) (43 at κa = 10, 105 at 100, 324 at 1000 for 1e-10). Time: j 19–31 ns per value,
  h 5–7 ns. The reference needed exact finite sums for h and k (mpmath's `besselk` does
  not converge at large argument and moderate order).
- Checks: ran `/verify` on the M3 Max (format, Clippy default, examples, workspace
  all-targets, `cargo doc`, the default (823) and workspace (885) tests, the licence
  check, no fftw-sys; the spike's tests with `--include-ignored` in release);
  `reference.py --check` byte for byte. A self-review by a subagent; its findings are
  fixed (the projection's own h to |z| = 4550, η = 10, Yukawa's orders and both M2L
  distances, the report's numbers). No machine runs.
  Nothing pending.
- Decisions: signed off 2026-10-27, as recommended (report §8, questions 1–2): the
  scaling ĵₙ = e^{−|Im z|} jₙ/sⁿ, ĥₙ = e^{Im z} hₙ sⁿ (likewise i, k and the
  derivatives) with s_l = min(|k| a_l, 1), a_l the circumradius, the exponential factor
  on every level and kind of k, no double factorials ("Circumradius, exp always"); kₙ
  with k₀ = e^{−x}/x ("k₀ = e^{−x}/x").
- Laplace: not touched (only the spike, its member entry and its lock-file entry).
- Follow-ups: CH1.1 writes §3.15 item 3 from the sign-offs; CH1.2 implements §2's
  algorithms (a real-arithmetic j for real k); D3 takes the f32 range finding; the
  proposal's next draft corrects §3.4 (FMM3D's width; the factor on every kind of k) and
  §5.5/CH2.3 (Yukawa's degree grows like √(κ a)).

## 2026-10-28: CH0.8a S8: workload census, first pass
- Done: the spike `spikes/census/` (a member outside the default members): W1–W4 in the
  root cube; a prototype maximum leaf width (nd-octree's points-per-leaf rule plus "refine a
  box with a point wider than c_leaf λ", the leaves handed to `Octree::new` as one key each
  with `max_fine_keys = 1`, so nd-octree balances them); per-level counts from `Plan::new`
  (boxes, occupied boxes, leaves, U, V per distance and reflection class, W, X, P2P point
  pairs); the first-pass model (formula p, the bound of §3.6 with C_T = 2 and θ = 1, the
  regime by operation count, N_φ, §7's memory and operation counts, the replicated top).
  The sweep: 378 trees (W1 to kD = 1000, W2 to 500, W3 resolved to 100 and 10⁶ at 200 and
  500, W4 at N = 10⁵ and 10⁶; c_leaf 0.25–2 and none; n = 128 and 64), ε = 10⁻⁴, 10⁻⁶, 10⁻⁸,
  22 minutes and 40 GB on the M3 Max. Report `spikes/census/SPIKE_REPORT.md`, tables in
  `spikes/census/results/`.
- Tests: six in `tests/census.rs` (the plan's eight), all passing in release and debug:
  the prototype equals nd-octree's tree leaf for leaf without a width (seven workloads);
  the width rule holds and refines; every count against a brute-force oracle from the list
  definitions on four adaptive trees; 15 distance and 34 reflection classes; the formula p
  against §3.5's tables; |h_n| against S3's reference (3.5e-15); the bound against §3.6's
  classes on RCR and widths; the cost and memory formulas against §7 and §6.7.
- Findings: the census reproduces §7 and §6.6 from real trees (W1 at kD = 500: the same
  boxes, regimes and V on RCR, M2L within 4 %; kD = 1000 hybrid 200 against 196, peak
  signatures 5.35 against 5.0 GiB; replicated top 93, 268 and 237 MiB exactly). §12's D11
  rule is degenerate: leaf cost never grows as c_leaf shrinks, so it picks 0.25 at 3–15×
  the total work. A revised rule (the largest c_leaf with no high-frequency leaf at 10⁻⁶ and
  10⁻⁸ on any workload) gives c_leaf = 1: within 2 % of the best total on resolved
  workloads to kD = 200, +22–25 % on W1 at 500 and 1000, 10.4× on under-resolved W3 at 500.
  At 10⁻⁴ the first-pass rule makes 0.5–1 λ levels H. The under-resolved W3 at kD = 500 needs
  42 GiB of signature scratch on one level (R17). Low-frequency M2L is 71–88 % of the M2L
  on W1. Batch sizes for S5 and S9 per H level in `results/batches.md`.
- Checks: ran `/verify` on the M3 Max: format, Clippy default, examples and workspace
  all-targets, `cargo doc`, the default (823) and workspace (891) tests, `cargo check
  --workspace --all-targets`, the licence check, no fftw-sys; the spike's Clippy and tests in
  release and debug. A self-review by a subagent: nothing blocking; its 16 points fixed (the
  W4 seed's wording, constraint 9's wording, the per-class test noted, the oracle extended to
  every count, report numbers). No machine runs. Nothing pending.
- Decisions: signed off 2026-10-28, "1–4 as recommended" (report §9): (1) D11 c_leaf = 1
  by the revised rule (the largest c_leaf with no high-frequency leaf on any workload at
  10⁻⁶ and 10⁻⁸), replacing §12's degenerate rule, revisable by CH0.8b; (2) D12 the
  workloads of §9.1 unchanged, W3 at 10⁶ and kD = 500 named the node-budget and
  leaf-rule-cost case; (3) high-frequency leaf levels at 10⁻⁴ accepted for now, the
  threshold left to CH0.8b with S6's constants and S7's p; (4) the proposal's next draft
  takes D11's revised rule, §7's numbers from `results/summary.md` once CH0.8b confirms
  them, and the full-cube scratch (9.2 GiB on level 5, 42 GiB on level 6 with the leaf
  rule).
- Laplace: not touched (only the spike, its member entry and its lock-file entry).
- Follow-ups: CH0.8b repeats the census with S7's p and S6's constants (`examples/census.rs
  -- sweep`); CH3.0 implements the maximum leaf width in nd-octree with the signed-off
  c_leaf; S5 and S9 take their batch sizes from `results/batches.md`; CH4.1 and CH8.1 the
  scratch and replicated-top numbers.

## 2026-10-28: CH1.4 FMM3D convention check and fixtures
- Done:
  - The draft §3.15 (`docs/helmholtz/conventions-3.15-draft.md`), items 1–9 of proposal
    §4 from the proposal and the S1–S3 sign-offs. Item 1 is fixed by the check; the rest
    are marked proposed or open.
  - `tools/fmm3d/driver.f90` gains the modes `helmholtz-check` (the two-point check,
    which stops unless FMM3D computes the draft's kernel) and `helmholtz` (`h3ddirectcg`
    or `hfmm3d` on a problem file). Its Laplace usage is unchanged.
  - `tools/fmm3d/build.sh driver`; `tools/fmm3d/helmholtz.py` (formats, the
    identification among 16 candidates, the R12 sweep).
  - `tools/fixtures/gen_helmholtz_fmm3d.py` writes `fmm-ref/fixtures/helmholtz_fmm3d.json`
    (687 KB): `h3ddirectcg` with 200 sources and 40 targets; k = 1, 25, 1 + 0.5i,
    25 + 2.5i, i, 25i; real and complex charges.
  - The Kathleen steps in `fmm3d.sbatch`.
  - Report `fmm-validate/results/helmholtz-ch1-4.md`.
- Tests:
  - The two-point check on the M3 Max and on Kathleen. Both FMM3D routines compute
    q e^{ikr}/(4πr) with the gradient in the target and the charge unconjugated, for
    real, complex and imaginary k, to 2.6e-16; exactly one of 16 candidate conventions
    matches each case.
  - Every fixture value agrees with the draft's kernel in mpmath at 30 digits to
    ≤ 1.0e-15 relative ℓ2. `--check` is byte for byte on the M3 Max at 1 and 8 threads,
    and within 1.7e-16 on Kathleen (gcc 12.3).
  - The Laplace mode of `main`'s driver and the branch's write byte-identical outputs.
- Findings (R12, M3 Max at N = 10⁵, Kathleen at N = 10⁶):
  - `hfmm3d` with imaginary zk meets its eps for κD ≤ 30, and at eps ≥ 1e-6 everywhere
    (to 1.7×).
  - For κD 50–300 at eps 1e-9 and 1e-12 it misses in 9 of 12 cube cells and 10 of 12
    sphere cells at N = 10⁵, and in 12 and 10 of 12 at N = 10⁶ (Kathleen), by up to
    12,000×.
  - On the sphere at N = 10⁶ and eps 1e-12, the gradient is off by 2× for every k, real
    k included.
  - Complex k with Im kD = 100 misses alike; k = 100 + 30i passes.
  - The misses begin where FMM3D's decay cut-off leaves an M2L level with Im(k) w ≳ 12
    active (a hypothesis that fits every cell).
- Checks:
  - Ran `/verify` on the M3 Max: format, Clippy default, examples and workspace
    all-targets, `cargo doc`, the default (823) and workspace (891) tests. No Rust
    changed.
  - Also shellcheck, `bash -n`, the Python 3.9 parse and the generator's `--check`.
  - Kathleen job 614095: the check and the fixtures. A self-review by a subagent: its two
    blocking points are fixed (the record cases' label, the far-field factor 4π ik in
    the draft), and so are the report's counts.
  - Kathleen job 614099 (node-c11b-009, 40 threads): the check, the fixtures and R12 at
    N = 10⁶, all passed. Nothing pending.
- Decisions: signed off 2026-10-28, "1–3 as recommended" (report §5):
  1. the draft §3.15 is CH1.1's starting point, with no correction from the check. Where
     the factor 4π ik is applied is left to CH1.1, which takes the draft's proposal (the
     crossing operators M2L, M2P and P2L) or the alternative;
  2. CH2.5 runs and is not skipped. It compares against FMM3D only where FMM3D met its eps
     in R12: κD ≤ 30 at every eps, and eps ≥ 1e-6 with up to 2× allowed beyond. The
     sampled direct sum is the measure, with FMM3D's error stated beside it. CH5.3
     restricts its grid the same way for Im kD ≳ 50;
  3. the proposal's next draft takes R12's result into R12's row and §9.2, and FMM3D's
     thresh rule beside §3.13's.
- Laplace: not touched (tools, docs and one fixture file only; the driver's Laplace
  outputs are byte for byte the same).
- Follow-ups:
  - CH1.1 writes §3.15 from the draft and decides where 4π ik goes.
  - CH1.3 tests `nd-fmm-ref`'s direct sum against the fixtures, to round-off, not bits.
  - CH2.5 and CH5.3 take question 2's answer.

## 2026-10-29: CH0.7 S7: truncation under realistic geometry
- Done:
  - The spike `spikes/truncation/` (a member outside the default members): a double-double
    scalar (`src/real.rs`, about 32 digits) and generic ports of S1's rotation blocks,
    S2's coaxial tables (recursion and projection), S2's and S3's radial functions and
    S2's basis.
  - The chains C1 (P2M → M2L → L2P), C2 (P2M → M2M → M2L → L2L → L2P), C3m (M2M twice,
    M2P) and C3l (P2L, L2L twice) on all 316 offsets, with uniform, corner and W1-patch
    placements, against the double-double direct sum.
  - The sweep (`examples/sweep.rs`): k a on a half-octave grid from 0.016 to 256 (κ a to
    32 for η = 1 and Yukawa); real k, η = 0.1 and 1, imaginary k; ε from 10⁻³ to 10⁻¹⁰;
    the margin ε/2; f64 at every calibrated p on all 316 offsets.
  - Report `spikes/truncation/SPIKE_REPORT.md`, tables in `results/summary.md`.
- Tests:
  - Double-double identities to 10⁻³⁰.
  - S1's, S2's and S3's mpmath fixtures, to their f64 rounding.
  - Orthogonality at degree 300; Y(Qx) = O(Q) Y(x) on all 316 directions.
  - Recursion against projection to 2·10⁻²⁵ at k a = 90.5.
  - Test 6: every chain at high p leaves at most 10⁻²⁰ (10⁻¹⁶ where Im(k) a ≥ 16), so the
    sweep measures truncation alone.
  - The search, and the formula against §3.5's tables.
  - The record of the L2L projection failure.
  - Output of test 6 in `results/chains.log`.
- Findings:
  - p for real k is nearly flat below k a ≈ 8 (the Laplace limit) and above the formula of
    §3.5 there (30 against 22 at 10⁻⁶, 55 against 35 at 10⁻¹⁰), set by corner clusters
    and the gradient. From k a = 32 it is 5–15 % below the formula.
  - The closed form max(⌈6 log₁₀(1/ε)⌉ − 2, ⌈k a + (ln 1/ε)^{2/3} (k a)^{1/3}⌉) never
    under-predicts the per-level degree p* at the real-k grid points (over by ≤ 9).
  - M2M and L2L over three levels need nothing extra for real k; the two-level chain needs
    up to 3 degrees at low frequency.
  - Strong damping and Yukawa need 2–2.5 times the formula at κ a = 16–32 in the per-pair
    relative norm. η = 0.1's multi-level δ grows with Im(k) a (7 at k a = 181, > 8
    unresolved at 256, a level always pruned).
  - f64 meets every real-k p on all 316 offsets, but not strong damping from κ a = 16.
  - S2's outer-sphere projection of the shift tables fails in L2L with complex k.
- Checks: ran `/verify` on the M3 Max: format; Clippy default, examples and workspace
  all-targets; `cargo doc` and the spike's doc with `-D warnings`; the default (823) and
  workspace (901) tests; `cargo check --workspace --all-targets`; the licence check; no
  fftw-sys. The spike's tests in release with `--include-ignored`. A self-review by a
  subagent; its five blocking points were fixed, among them the worst offset, the f64 check
  moved to all 316 offsets, the search test and the plan. The sweep ran about 20 hours on
  the M3 Max; the η = 0.1 multi-level chains at k a = 181 and 256 ran last, on the user's
  request. Nothing pending.
- Decisions: signed off 2026-10-29, "1–4 as recommended" (report §8):
  1. p* of `results/summary.md` is S7's output for S6, CH0.8b and §7; for real k the closed
     form max(⌈6 log₁₀(1/ε)⌉ − 2, ⌈k a + (ln 1/ε)^{2/3} (k a)^{1/3}⌉); CH3.3 confirms it
     in the full FMM;
  2. decaying kernels (η = 1, Yukawa): the per-pair tables are upper bounds; CH2.3
     calibrates Yukawa's p in the full FMM with the global norm, with pruning and θ_D;
     until then S6 and CH0.8b use the tables only below the pruning cut;
  3. the L2L tables for CH1.2, amending S2's signed-off question 1: S2's outer-sphere
     projection serves M2L and M2M only; CH1.2 builds L2L by the recursion where stable,
     checks every table in both directions' weights, and tests an inner-sphere projection
     for the rest;
  4. the proposal's next draft replaces §3.5's formula and tables by p* and the closed
     form, and records the finding for Yukawa and strong damping.
- Laplace: not touched (only the spike, its member entry and its lock-file entry).
- Follow-ups: S6 (CH0.6) and CH0.8b take p* or the closed form; CH1.2 the L2L tables;
  CH2.3, CH3.3 and CH4.3 confirm p in the full FMM.

## 2026-10-29: CH1.1 CONVENTIONS §3.15
- Done:
  - D5 and D2 signed off at the start (charges now, dipoles later; A, modules in the layer
    crates).
  - `docs/CONVENTIONS.md` §3.15, the Helmholtz family, from CH1.4's draft. Its parts are
    the kernel and factors, the angular basis, radial functions and scaling, storage,
    rotations, coaxial translations (with S2's start column and recursions), signatures
    (reserved), precision and range (f32 reserved), inputs and outputs, and verification.
  - `CONVENTION_VERSION = 3`, with §3.15 among the versioned sections.
  - The draft file reduced to a pointer that lists how §3.15 departs from it.
  - The check `tools/fixtures/check_3_15.py`.
  - The five fixtures regenerated, their headers only; the FMM3D fixture's header now
    names §3.15.
- Tests:
  - `check_3_15.py`: 101 checks in mpmath at 40 digits, all passing, for real, complex and
    imaginary k and real and complex charges. They cover the kernel's gradient and its
    k → 0 limit; the radial relations; the harmonics against Racah's through N; the series
    with 4π ik and Yukawa's with 4πκ; the leaf operators in stored form, every applied
    exponent ≤ 0; the rotation blocks; the coaxial symmetries, the start column and both
    recursions against projected tables; and P2M → M2L → L2P and the M2M and L2L chains
    in stored form against the direct sum.
  - The generators' `--check`: dipoles and FMM3D byte for byte; the harmonics fixtures
    regenerated deterministically, with a header-only diff.
  - `crosscheck_scipy.py` passed.
- Checks:
  - Ran `/verify` on the M3 Max: format; Clippy default, examples and workspace
    all-targets; `cargo doc`; the default tests (823) and workspace tests (902), all
    passing.
  - The MPI test list at 2 and 4 ranks, 22 of 22 passing.
  - Not run: the licence check and the fftw-sys check (no manifest changed); benchmarks
    (no code path changed).
  - A self-review by a subagent. Its one blocking point is fixed: S2's sign-off 4 asks
    §3.15 for the recursions, which are now stated and checked. Its other points are
    taken: Yukawa's real tables, f32 reserved, FMM3D's thresh, the stored table
    normalisation and the M2M/L2L cancellation in the check, and the (R|R) reflection.
  - No machine runs. Nothing pending.
- Decisions:
  - Signed off 2026-10-29 at planning, each as recommended:
    1. 4π ik is applied by M2L (in its (S|R) step), M2P and P2L;
    2. stored coefficients carry e^{∓β_l}, β_l = Im(k) a_l, besides s_lⁿ;
    3. `CONVENTION_VERSION` 3.
  - Signed off 2026-10-29, "1 and 2 as recommended" (PR #135):
    1. §3.15 as written, CH1.1's acceptance;
    2. the proposal's next draft takes three corrections: §3.1 (the locals carry 4π ik),
       §3.4 (the circumradius and the per-box damping factor) and §4 item 6 (Yukawa's
       tables are real as i^{n−n′} (E|F)).
- Laplace:
  - No code path changed; only the version constant. Cached tables and tune files from
    version 2 are rejected once and rebuilt.
  - The tables come out identical; a re-tune may choose differently, so device runs with
    a tuning cache may change in their last bits, within the FMM's bounds.
  - The default, workspace and MPI tests pass with the regenerated fixtures.
- Follow-ups:
  - CH1.2 implements §3.15 in `nd-fmm-math` (D2: A), with the identities of
    "Verification".
  - CH1.3 checks `nd-fmm-ref` against the FMM3D fixtures.
  - Old `-c2-` cache files can be removed on each machine (Kathleen's quota).

## 2026-10-29: CH1.2a Orthonormal harmonics and rotation blocks
- Done:
  - CH1.2 split in the roadmap into CH1.2a (S1: harmonics and rotations), CH1.2b (S3:
    radial functions) and CH1.2c (S2: coaxial coefficients). Each fits one reviewable PR.
  - `nd_fmm_math::orthonormal`, generic over `T`. It holds:
    - `legendre`: S1's telescoped recursion, with a binary exponent per column (span
      2^±256 in f64, 2^±32 in f32), and the column divided by sin θ;
    - `harmonics` and `harmonics_derivatives`: Y, ∂θ Y and (1/sin θ) ∂φ Y in the layout
      of §3.6. They need no trigonometric calls; φ = 0 on the axis; ∂θ uses the m-ladder;
      both derivatives are regular at the poles;
    - `rotation`: the Gumerov–Duraiswami y-blocks in S1's compact layout, `supplement`
      (π − β) and `blocks(α, β, γ)` in the layout of `rotation::blocks`.
  - The fixture `fmm-math/fixtures/helmholtz_angular.json` (514 KB), from
    `tools/fixtures/gen_helmholtz_angular.py`:
    - harmonics and derivatives at seven directions to degree 1000, by the plain recursion
      at 60 and 100 digits;
    - S1's 54 rotation sets, value for value.
- Tests: `fmm-math/tests/orthonormal/`, 20 tests (2 of them ignored, run in release).
  Results in f64:
  - against the Racah harmonics through N at p = 30: ≤ 1e-13;
  - the addition formula to n = 300: ≤ 1e-12;
  - orthonormality by quadrature at n ≤ 30: ≤ 1e-13;
  - derivatives against differences: ≤ 1e-7;
  - against the fixture to n = 1000: worst 5.7e-14 for the value, 5.9e-14 for ∂θ, 5.1e-14
    for ∂φ;
  - block entries to n = 1000: worst 5.0e-15, as S1;
  - orthogonality: 4.3e-14 at n = 1000;
  - against N-conjugated `rotation::blocks` at p ≤ 30, Yₙ(Q x̂) = Oⁿ Yₙ(x̂) at p = 50, the
    group property, and the π − β rule: all within tolerance;
  - degree independence, f32 at p ≤ 8, and the panics.
- Checks:
  - Ran `/verify` on the M3 Max: format; Clippy default, examples and workspace
    all-targets; `cargo doc` (`nd-fmm-math` with `-D warnings`).
  - The default tests (845) and workspace tests (924), all passing.
  - After the self-review fixes (the exponent loop in `legendre` and tests only), re-ran
    `nd-fmm-math`'s tests, the ignored ones in release, and workspace Clippy.
  - The generator's `--check` is byte for byte.
  - Not run: the MPI tests, because no code an MPI crate uses changed (a new module only).
  - A self-review by a subagent: nothing blocking. Its points are taken: test 2's scale,
    the rescale loop, f32 and scratch tests for the blocks, and the plan's tests as run.
  - No machine runs. Nothing pending.
- Decisions: D2 applied (A). Signed off 2026-10-30 (PR #136, CI failure): test 2's bound
  becomes max(1e-13, 2.5e-16 n), "degree-scaled". On Linux x86_64 ∂θ Y at n = 1000 came
  to 1.10e-13: glibc's `hypot` differs from macOS's in the last bit, and Yₙ's condition
  number in θ is about n.
- Laplace: not touched. `lib.rs` declares the new module; no Laplace function changed.
- Follow-ups:
  - CH1.2b, the radial functions, and then CH1.2c, the coaxial coefficients, which uses
    `orthonormal` for the projection.
  - Performance for the operators (CH3.x): the Legendre step costs a sqrt and three
    divisions per (n, m), the normalisation a sqrt per entry, the ∂θ ladder 2–3 sqrts,
    and `row_one` 4 sqrts. Away from the poles the second recursion over sin θ is
    `current/s`. A table of √ factors per p in the scratch would remove most of this.

## 2026-10-30: CH1.2b Radial functions and scaling
- Done:
  - Branched from `main` beside CH1.2a's open PR #136, with the roadmap's split of CH1.2
    taken unchanged from that branch.
  - `nd_fmm_math::radial`, generic over `T`: `bessel_j` and `hankel_h` (complex z,
    Im z ≥ 0), `modified_i` and `modified_k` (real x), with optional derivatives and the
    scaling of §3.15 (e^{∓Im z} and s^{∓n}; k₀ = e^{−x}/x). They hold S3's algorithms:
    - Miller's ratios for j and i, with the start test in f64 for every `T`;
    - the upward recursion for h and k;
    - derivatives from the neighbouring orders.
  - Nothing allocates. Arguments that are not finite panic. The module documents the
    tested ranges and the tangential gradient's limit at z = 0.
  - `nd_fmm_math::Complex`, re-exported from `num-complex` 0.4 (a new workspace
    dependency, signed off 2026-10-30). `radial` divides by Smith's algorithm in a
    private helper: num-complex's textbook division took the Wronskian at |z| = 800 from
    5.6e-14 to 1.0e-13, beyond its bound.
  - The fixture `fmm-math/fixtures/helmholtz_radial.json` (1.3 MB), from
    `tools/fixtures/gen_helmholtz_radial.py`: S3's 571 sets and 13,174 rows, value for
    value, under the fmm-math header.
- Tests: `fmm-math/tests/radial/`, 18 tests. Results in f64:
  - against the fixture on every operator's range: worst 7.1e-14 (ĥ at n = 1482,
    |z| = 1501), at most 3.6e-15 on the leaf and low-frequency ranges;
  - the Wronskians: 5.6e-14; the cross product: 4.6e-14; the modified Wronskian: 5.8e-15;
  - Yukawa two ways (îₙ = i⁻ⁿ ĵₙ(ix), k̂ₙ = −iⁿ ĥₙ(ix)): bit for bit;
  - k̂₀ = 1/x exactly, and orders 0–2 against their closed forms;
  - finite on every range; z = 0 exact; the scale; prefixes; f32 at 4.4e-7; the panics.
- Checks:
  - Ran `/verify` on the M3 Max: format; Clippy default, examples and workspace
    all-targets (14 crates re-checked after a touch); `cargo doc`.
  - The default tests (846) and workspace tests (925), all passing.
  - After the self-review fixes, re-ran `nd-fmm-math`'s tests, Clippy and doctests.
  - The generator's `--check` is byte for byte.
  - After the switch to `num-complex`, all of the above again (default 844 and workspace
    923 tests, all passing; +2 panic tests, −3 unit tests and 1 doctest of the own type),
    plus
    `cargo check --workspace --all-targets`, `cargo deny --locked check licenses` (ok)
    and `cargo tree -e normal` (no fftw-sys).
  - Not run: the MPI tests, because no code an MPI crate runs changed (a new module and
    a dependency edge only); `--ignored` in release, because the branch has no ignored
    test.
  - A self-review by a subagent: nothing blocking. Its points are taken: finiteness, z²
    underflow, and the documented start order and ranges.
  - No machine runs. Nothing pending.
- Decisions: D2 applied (A). Signed off 2026-10-30 (PR #137): "num-complex" as the
  complex type, in place of an own `Complex<T>`.
- Laplace: not touched. `lib.rs` declares a new module and a re-export; `nd-fmm-math` gains
  the dependency `num-complex`, which no Laplace code calls.
- Follow-ups:
  - CH1.2c, the coaxial coefficients, uses `radial` for its start column and its
    projection.
  - A real-arithmetic jₙ for real k (S3 §7: j costs 3–5 times h), measured when the leaf
    operators need it.

## 2026-10-30: CH1.2c Coaxial coefficients
- Done:
  - `nd_fmm_math::coaxial`, generic over `T`. `CoaxialTable` stores per order the triangle
    n′ ≥ n of degrees max(p_src, p_tgt) by min(p_src, p_tgt), in §3.15's stored
    normalisation. It reads the rest through the index symmetry, so one table serves both
    orientations (`reversed`: M2M's table is L2L's).
  - The generators:
    - S2's recursion (`regular`, `singular_regular`), with the start column from `radial`;
    - S2's three projections (`projection_singular_regular`, `projection_regular_outer`,
      and `projection_regular_inner`, extended to complex k), each filling the triangle
      from the half it computes.
  - §3.15's rule in `m2l`, `m2m` and `l2l` (`uses_recursion`: Re(k) a ≤ 40, a the M2L
    level's or the shift parent's circumradius), on S2's spheres; `l2l` reads `m2m`'s
    table reversed (signed off 2026-10-30, below).
  - Every regular radial column is evaluated to the square table's length (Miller's
    start), so a rectangular table is a block of the square one bit for bit.
  - The fixture `fmm-math/fixtures/helmholtz_coaxial.json` (1.2 MB) from
    `tools/fixtures/gen_helmholtz_coaxial.py`: S2's 120 sets and 21,809 entries value for
    value, with the fmm-math header and each set's geometry.
  - The example `coaxial_time`, and the report `fmm-validate/results/helmholtz-ch1-2c.md`.
- Tests: `fmm-math/tests/coaxial/`, 23 tests (5 of them ignored, run in release). In the
  FMM-weighted error of S2:
  - the rule's tables against the fixture: 6.8e-13 at worst (bound 1e-11); the recursion
    8.0e-15 where stable, and per entry 8.1e-14 at k a ≤ 3 (1.4e-13 on CI's Linux; bound
    1e-12);
  - the addition theorems pointwise, with the reflection and the symmetry: 5.9e-15;
  - real k: the recursion's (R|R) exactly real; Re (S|R) = (R|R) 1.4e-14; the outer
    projection's imaginary parts 4.1e-14, the inner one's measured 0;
  - Yukawa: i^{n−n′} (E|F) exactly real to κ a = 300;
  - rectangular blocks and `reversed` bit for bit for all five generators;
  - test 7, the threshold at k a = 40, every kind: 6.5e-14;
  - test 8, L2L at k a 40 to 300: the outer projection (M2M's orientation, read reversed)
    and the inner projection agree within 6.8e-13 for every kind of k; the recursion
    fails above the threshold for real and weakly damped k, as S2 found for M2M;
  - f32 at p = 8: 8.8e-7; the panics.
- Checks:
  - Ran `/verify` on the M3 Max: format; Clippy default, examples and workspace
    all-targets; `cargo doc` (`nd-fmm-math` with `-D warnings`).
  - The default tests (887) and workspace tests (966), all passing.
  - The release tests with `--include-ignored` (85 s); the generator's `--check` is byte
    for byte.
  - After the self-review fixes (test code and docs only), re-ran `nd-fmm-math`'s Clippy
    and its tests, debug and release.
  - Not run: the MPI tests (no code an MPI crate runs changed); the licence and fftw-sys
    checks (no manifest changed).
  - A self-review by a subagent: nothing blocking. Its points are taken: the stricter
    reality check, three panic tests, and the plan's API and two report figures corrected.
  - No machine runs. Nothing pending. The timings ran at a load average of about 40.
- Decisions: signed off 2026-10-30, "1 and 2 as recommended" (report §5):
  1. one shift table, the outer projection in M2M's orientation, for M2M and L2L above the
     threshold; the inner projection is its check;
  2. §3.15's generator text corrected: the (S|R) projection is on the target box's
     (inner) sphere.
  Both are in CONVENTIONS §3.15's "The generator"; no stored quantity changes, so
  `CONVENTION_VERSION` stays 3.
  Signed off 2026-10-30 (PR #149, CI failure): test 1's per-entry bound at k a ≤ 3
  becomes 1e-12, "1e-12 flat". On CI's glibc an entry came to 1.4e-13 (8.1e-14 on the
  M3 Max), from the last bit of e^{iz} in the start column.
- Laplace: not touched. `lib.rs` declares the new module; `radial::div` became
  `pub(crate)`; CONVENTIONS changed in §3.15 only.
- Follow-ups:
  - CH1.3 applies the tables (RCR translations) in `nd-fmm-ref`. CH1.2 is complete with
    this task.
  - The recursion computes a, β and γ with a square root per entry; a table of them per
    order would speed up the build if CH2.2 finds the build cost matters.

## 2026-10-30: CH1.3a Direct-sum oracle
- Done:
  - CH1.3 split in the roadmap into CH1.3a (the direct-sum oracle), CH1.3b (leaf
    operators), CH1.3c (translations, direct and RCR) and CH1.3d (the diagonal form in
    extended precision). CH1.3d waits for CH0.6's signatures and is off the priority list;
    CH2.0 and CH3.0 now need CH1.3a–c.
  - `nd_fmm_ref::helmholtz::p2p`: `p2p` (generic over `T`) and `direct_sum` (f64,
    Neumaier per component) for e^{ikr}/r with complex k and complex charges, and
    `p2p_yukawa` and `direct_sum_yukawa` for e^{−κr}/r with real charges, potentials and
    gradients, exact coincidences skipped, no 1/(4π) (§3.15).
  - The term is written so that at k = iκ the complex path repeats the Yukawa
    operations (plus exact zeros), and at k = 0 the potential is Laplace's q/r.
  - Laplace's `p2p.rs`: `Neumaier` and `check_pair` became `pub(crate)`, nothing else.
- Tests: `fmm-ref/tests/helmholtz/`, 31 tests. Results in f64:
  - against CH1.4's FMM3D fixture (12 cases): relative ℓ2 at most 9.9e-16 (bound 1e-14),
    per point by term sum 4.6e-15 (bound 5e-14; the fixture's own error is up to 2.7e-15);
  - k → 0 against Laplace's direct sum at |k| = 1e-2, 1e-4, 1e-6, real, complex and
    imaginary k: within |k| r_max, and within (|k| r_max)²/2 once ik Σq is removed; the
    gradient within (|k| r_max)². For real k, §9's tolerances: Re φ̃ within (k r)²/2,
    Im φ̃/k − Σq within (k r)²/6, Im ∇φ̃ within (k r)³/3. Every error falls as the
    bound's power of k. At k = 0 the potential is bit for bit Laplace's;
  - Yukawa two ways at κ = 0.5, 25, 300: bit for bit, f64 and f32, real charges and
    complex charges as two real vectors, `p2p` and `direct_sum`;
  - `p2p` against `direct_sum` 1.1e-15; f32 2.7e-7; the gradient against central
    differences 1.0e-8; accumulation, coincidences, reciprocity, exact scaling, empty
    inputs, and the panics.
- Checks:
  - Ran `/verify` on the M3 Max: format; Clippy default, examples and workspace
    all-targets; `cargo doc` (`nd-fmm-ref` with `-D warnings`).
  - The default tests (920) and workspace tests (999), all passing.
  - After the self-review fixes (tests and docs only), re-ran `nd-fmm-ref`'s Clippy, its
    tests (192), workspace Clippy, its strict docs and the format check.
  - Not run: the MPI tests (no code an MPI crate runs changed); the licence check (no
    manifest changed).
  - A self-review by a subagent: nothing blocking. Its points are taken: the second-order
    k → 0 check, the plan's bound aligned with the code, the real-charge Yukawa
    comparison, the "bit for bit" wording, two panic tests, and comments.
  - No machine runs. Nothing pending.
- Decisions: the split, the user, 2026-10-30, "Defer to CH1.3d" (the diagonal form after
  CH0.6). No question for sign-off.
- Laplace: not touched (`lib.rs` declares the new module; two private items of
  `p2p.rs` became `pub(crate)`; its tests pass).
- Follow-ups:
  - CH1.3b, the leaf operators in §3.15's stored form, uses this oracle for its series.
  - §9 item 1 asks for the oracle on the workloads of §9.1; CH1.3a tested the fixture and
    seeded cubes only, so H1.G should not count item 1 as shown yet.
  - `fmm-ref/Cargo.toml` and README still describe the crate as Laplace's only; worth a
    one-line change with the next manifest edit.

## 2026-10-30: CH1.3b Leaf operators
- Done:
  - `nd_fmm_ref::helmholtz::leaf`, generic over `T`: `p2m`, `p2l`, `l2p` and `m2p` for any
    k and complex charges (one complex expansion as two real planes, §3.15 "Storage"), and
    `p2m_yukawa`, `p2l_yukawa`, `l2p_yukawa` and `m2p_yukawa` for k = iκ and real charges
    (M̂ᵞ = i⁻ⁿ M̂, L̂ᵞ = iⁿ L̂). All accumulate, with gradients, in §3.15's stored form: the
    scaled radial functions of `radial`, the factor 4π ik (4πκ) on P2L and M2P, and only
    non-positive exponents.
  - Gradients are the radial derivative plus `harmonics_derivatives`' tangential terms, in
    the same frame (φ = 0 on the axis). L2P at the box centre takes the limit k/(3s) for
    n = 1.
  - `helmholtz::Level`: k with the level's a = √3 r, s = min(|k| a, 1) and β = Im(k) a;
    it rejects k outside §3.15's range.
  - `helmholtz::Workspace`: the operators' scratch.
  - For real k and real charges, `p2m` leaves the imaginary plane exactly zero, which is
    §3.15's real multipole.
- Tests: `fmm-ref/tests/helmholtz/leaf_*.rs` and `panics.rs`. All f64 unless stated.
  - Series, P2M → M2P and P2L → L2P against `direct_sum`, relative ℓ2:
    - every kind of k at |k| a = 0.5, 5 and 30, and Im(k) a = 100 (and about 70) at
      |k| a = 100;
    - sources and targets include the box corners, the centre and the ±z-axis;
    - at round-off at p₀ (worst 4.2e-14, bound 1e-12);
    - truncated (above 1e-7) at a lower pₜ, and falling in between.
  - Closed forms of degrees 0 and 1 (j₀, j₁, h₀, h₁) at s < 1 and s = 1, Im(k) a to 50:
    1.5e-14 (bound 1e-12). They pin the scale, the damping and 4π ik.
  - k → 0 against Laplace's `p2m`, `p2l`, `m2p` and `l2p` under the diagonal map of proposal
    §3.4, written out in `leaf_limit.rs`:
    - at |k| a = 10⁻², 10⁻⁴ and 10⁻⁶, every kind and Yukawa's real path;
    - bounds from the Taylor remainders: (|k| a)² for real parts, |k| a for the damping and
      for degree 0's imaginary part;
    - worst error over bound 0.54.
  - Yukawa two ways, κ a = 0.5 to 300: the coefficients and potentials agree bit for bit,
    the gradients within 3.3e-17 (bound 1e-13). For real charges the complex path's
    imaginary parts are exactly 0.
  - Strong damping, Im(k) a = 1000, where e^β overflows: every output finite.
  - f32 at p = 8: 5.4e-7.
  - 16 panic tests.
- Checks:
  - Ran `/verify` on the M3 Max:
    - format; Clippy default, examples and workspace all-targets; `cargo doc`
      (`nd-fmm-ref` with `-D warnings`);
    - the default tests (951 passed) and workspace tests (1030 passed).
  - After the self-review fixes (tests and docs only), re-ran the format check, workspace
    Clippy, `nd-fmm-ref`'s tests (222) and its strict docs.
  - Not run: the MPI tests (no code an MPI crate runs changed); the licence check (no
    manifest changed).
  - A self-review by a subagent: nothing blocking. Taken:
    - targets on the ±z-axis (the gradient frame's poles);
    - the real-charge check of the Yukawa path;
    - two doc corrections, and the plan aligned with the tests.
  - No machine runs. Nothing pending.
- Decisions: none. No question for sign-off.
- Laplace: not touched (new modules under `helmholtz`; `lib.rs` documentation only).
- Follow-ups:
  - CH1.3c, the translations (direct and RCR), takes `Level` and `Workspace` from here and
    tests against these operators' series.
  - Not in CH1.3b, for the drivers' tasks: the several-vector (`_many`) forms, and a
    real-only P2M for real k with real charges (here it is `p2m`'s real plane).
  - The strong-damping test checks finiteness only. Correct damping is shown by the closed
    forms (Im(k) a ≤ 50) and the series (≤ 100).

## 2026-10-30: CH1.3c Translations
- Done:
  - `nd_fmm_ref::helmholtz::rcr`: `m2m`, `l2l`, `m2l` and their `_yukawa` forms, generic
    over `T`, by proposal §5.2:
    - rotate the shift onto +z (a z-rotation per order, then the transposed y-block of
      `orthonormal::rotation::y_blocks`);
    - apply the coaxial table per order to the slots ±m, rectangular p_in → p_out;
    - rotate back.
    - In §3.15's stored form: M2M by s_cⁿ / s_P^{n′}, L2L by s_c^{n′} / s_Pⁿ, M2L by
      4π ik e^{2β − Im(k)|t|}; Yukawa through the real tables i^{n−n′} Ê, i^{n′−n} Ê and
      −i^{n+n′} Ê with 4πκ.
    - The tables come from `rcr::{m2m_table, l2l_table, m2l_table}` (§3.15's rule through
      `CoaxialTable::{m2m, l2l, m2l}`).
    - M2M and L2L assert a parent–child pair; M2L one level.
  - `nd_fmm_ref::helmholtz::direct`, the same six operators by projection:
    - the leaf evaluators' field at a Gauss–Legendre × uniform product quadrature on the
      output's sphere, projected on the real harmonics;
    - divided by 4π ik ĥₙ for a multipole; for a local, least squares from the value and
      ρ times the radial derivative (jₙ has zeros); Yukawa by k̂ₙ and îₙ;
    - general frames, with the spheres' nesting or separation asserted.
  - `Workspace` gains the y-blocks, their scratch and the translation buffers. `leaf`'s
    private helpers became `pub(super)`.
- Tests: `fmm-ref/tests/helmholtz/translation_*.rs` (24 tests and 13 panic tests; 2 ignored,
  run in release):
  - Addition theorems, RCR against `direct_sum`, every kind of k at |k| a 0.5, 5 and 30:
    - P2M → M2M → M2P, P2L → L2L → L2P and P2M → M2L → L2P;
    - ≤ 1e-12 at p₀ (worst 3.0e-14), above 1e-7 at pₜ, falling in between.
  - RCR against direct, in the FMM-weighted measure (per degree, weighted by the radial
    function where the output is evaluated):
    - children, the M2L offsets including the nearest and ±z, rectangular degrees,
      |k| a 0.5 and 5: worst 2.4e-14;
    - all 316 offsets: 8.4e-15;
    - |k| a = 30, Re(k) a = 50 above the projection threshold, and Im(k) a = 100:
      9.0e-14 relative to the larger of the output and the input;
    - relative to the output alone wherever Im(k) a ≤ 5.
  - Rectangular RCR is the square one's block, bit for bit. Real k keeps a real M2M and L2L
    exactly real. Finite at Im(k) a = 1000. f32 at 1.4e-6.
  - k → 0 against Laplace's `rotation` under §3.4's map, RCR and direct, |k| a 1e-2 to
    1e-6, every kind and Yukawa:
    - within |k| d (worst 0.29 of it);
    - real k: real parts within (|k| d)², imaginary parts within |k| d at degree 0 and
      (|k| d)² above (worst 0.22).
  - Yukawa two ways: 9.5e-15. RCR is bit for bit in all but two of 28 cases.
- Checks:
  - Ran `/verify` on the M3 Max: format; Clippy default, examples and workspace
    all-targets; `cargo doc`.
  - The default tests (976) and workspace tests (1055), all passing.
  - `cargo test -p nd-fmm-ref --release -- --ignored`: passed.
  - After the self-review fixes (tests and docs, one doc comment in `rcr`), re-ran:
    - the format check, workspace Clippy and the strict docs;
    - `nd-fmm-ref`'s tests (246);
    - every translation test in release, ignored included.
  - Not run: the MPI tests (no code an MPI crate runs changed); the licence check (no
    manifest changed).
  - A self-review by a subagent: nothing blocking. Taken:
    - the strict measure to Im(k) a ≤ 5;
    - §9's degree-0 rule for real k's imaginary parts;
    - the low-frequency overflow range documented;
    - doc corrections.
  - No machine runs. Nothing pending.
- Decisions: none. No question for sign-off.
- Laplace: not touched (new modules under `helmholtz`; `lib.rs` documentation only).
- Findings:
  - Under strong damping RCR's output loses relative accuracy while staying at round-off
    relative to its input:
    - M2L to 2.1e-10 at κ a = 30 and |t| = 3w, where e^{−Im(k)(|t| − 2a)} ≈ 1e-19;
    - L2L to a far child about 1e-11 at Im(k) a = 100.
    - The coaxial sum cancels; the recursion and projection tables agree with each other
      there. §5.5's pruning removes such contributions; relevant to CH2.3's θ_D.
  - RCR M2M and L2L overflow at low frequency once p log₁₀(1/s) ≳ 300 (documented).
- Follow-ups:
  - CH1.3d (the diagonal form) after CH0.6.
  - CH2.0 and CH3.0 can take the translations as their reference.
  - The drivers' tasks need the several-vector forms.

## 2026-10-31: CH2.0 Laplace's real host drivers made generic over the kernel
- Done:
  - The level calls' walking of the views, the threads and scratch sets and the batched
    M2L's blocks moved from `operator.rs` into `nd-fmm-exec/src/driver.rs`
    (crate-private), generic over `driver::HostKernel<T>`. Its methods take the level
    call's level.
  - Laplace's `Kernels` implements the trait by delegating to its unchanged methods,
    ignoring the level. `LaplaceOperator` calls the drivers. The plane-wave M2L stays in
    `operator`.
  - No public API, table, layout, manifest or convention change.
  - p reaches Laplace's inner loops at run time, before and after (report §1).
- Tests: no new test. Laplace is the trait's only implementor, and every existing test
  runs through it.
- Checks:
  - `/verify` on the M3 Max: format; Clippy default, examples, workspace all-targets and
    `nd-fmm-exec` with `cpu,metal`; the CUDA check; `cargo doc`, also `nd-fmm-exec`'s
    private items with `-D warnings`.
  - The default tests (976) and workspace tests (1055).
  - The MPI list at 2 and 4 ranks; `mpi_exec` at 8 ranks; the ignored release tests of
    `nd-fmm-exec`; `multi_rank` at 2, 4 and 8 ranks in release.
  - The full outputs of `main` and the branch identical byte for byte: 18 cases on each
    of the M3 Max, locust and Kathleen.
  - D9 on the three machines (report §3):
    - M3 Max: 12 of 12 within noise.
    - locust: 11 of 12; f32 p = 3 Batched failed by 0.2 ms and passed on a repeat.
    - Kathleen (jobs 614707, 614723): 10 of 12. f64 p = 6 Dense and Classes are +5.4 %
      from code placement: equal to `main` when both are built with
      `-C llvm-args=-align-loops=64`.
  - A self-review by a subagent: nothing blocking. Doc corrections taken (the level's
    meaning, "compile time", the CLAUDE.md rule, the plan as built).
- Decisions: the user, 2026-10-30, "Proceed as planned" (Laplace the only kernel) and the
  12 host benchmarks. Signed off 2026-10-31, the user: "Accept both as recommended":
  the two Kathleen rows accepted as code placement, and D9 amended so that a failing row
  may be repeated once, both results reported (report §4).
- Laplace: unchanged bit for bit (the byte comparison on three machines and the test
  suite). Benchmarks: within noise except the two Kathleen rows above (accepted).
- Follow-ups:
  - CH2.1 (Yukawa) or CH3.5/CH3.1 (complex) is the trait's second user, with per-level
    p_l and tables through the level.
  - Code placement moves Laplace's times by up to ±5–13 % between builds (Kathleen f64
    Dense/Classes, M3 Max f32 Classes/Rotation). Later D9 runs may meet it again. An
    aligned build (`-align-loops=64`) is the tool to tell placement from work.

## 2026-10-31: CH2.4a The vectorised exponential
- Done:
  - CH2.4 split into CH2.4a (this) and CH2.4b (Yukawa P2P on a shared skeleton), the user,
    "Split a/b".
  - `nd_fmm_simd::arch::exp::exp`, e^x for x ≤ 0 on the vector layer:
    - clamp to x_min = (e_min + 1) ln 2;
    - n by the constant 1.5 · 2^m and a Cody–Waite reduction;
    - Taylor of degree 13 (f64) or 7 (f32) by Horner;
    - n added to the exponent bits (`Simd::scale_pow2`, no integer conversion).
  - The layer gains `max` and `scale_pow2` on every ISA. `exp::exp_slice` is public, for
    tests and reports, like `rsqrt_slice`.
  - Every step is an IEEE-rounded operation, so every ISA equals the scalar ISA bit for bit.
  - Design `docs/design/simd-p2p.md` §4.9; report `fmm-validate/results/helmholtz-ch2-4a.md`.
- Tests: `fmm-simd/tests/exp/` (11, plus 2 ignored release tests) and the layer test
  `layer_exponent_operations_match_scalar`.
  - Contract 4 u_T on [x_min, 0]: f32 exhaustive, 1.324 u; f64 on 10⁷ samples against
    double-double, 1.228 u.
    - Identical on the M3 Max (scalar, NEON) and Kathleen (scalar, AVX2, AVX-512).
    - Derived bounds 3.3 u₃₂ and 3.2 u₆₄.
  - The reduction's boundaries; e^{±0} = 1 exactly; below x_min the value at x_min.
  - Bit identity across ISAs, lane and length independence, panics.
  - The oracle against 90-digit values.
- Checks:
  - Ran `/verify` on the M3 Max, all passed:
    - format; Clippy default, examples and workspace all-targets;
    - `cargo test` (989) and `cargo test --workspace` (1,068); `cargo doc`;
    - `nd-fmm-simd`'s Clippy native and x86_64; its tests and ignored release tests;
    - the MPI list at 2 and 4 ranks.
  - Kathleen jobs 615552 and 615691 (`check.sbatch simd`): all passed.
  - Inlining check: no call in any exponential loop; NEON 27/39, AVX2 23/33, AVX-512 23/29
    instructions (f32/f64).
  - Not run:
    - the licence check (no manifest changed);
    - Laplace's `tools/bench/run.sh` (the plan leaves it to CH2.4b);
    - locust.
  - A self-review by a subagent: nothing blocking. Taken:
    - the f64 oracle compares before its 2ⁿ scaling (the first figure, 1.519 u₆₄, was half
      the oracle's own error near x_min);
    - two bounds and one wording corrected; the plan updated.
  - Nothing pending.
- Decisions: the split (above). Questions for sign-off, report §5:
  1. NEON f32 `sums`, 4–6 % slower from a codegen-unit shift: accept, fix in source, or
     one codegen unit. Signed off 2026-10-31: accepted.
  2. The plane-wave steps on locust in CH2.4b's D9 runs. Signed off 2026-10-31: yes.
- Laplace: bits unchanged (only additions; the test suite and the MPI list).
  - Code: x86_64 all 124 existing functions identical to `main`'s; aarch64 49 of 54.
    - The five that differ are the plane-wave `sums` step, from rustc's codegen-unit
      partition; with one codegen unit, 69 of 69 are identical.
  - D9 on the M3 Max (`plane_wave_parts`, A B B A order): f32 p = 8 `sums` failed once
    (+6.1 %) and passed on the repeat (+3.6 %); every other row passes, f64 included.
- Follow-ups:
  - CH2.4b: the Yukawa P2P on `exp`, with Laplace's D9 on the three machines (the
    plane-wave steps on locust included, question 2).
  - Adding code to `nd-fmm-simd` can move inlining in untouched kernels (fmm-simd/CLAUDE.md
    now says so). Compare entry points with `main`'s at the default settings and with one
    codegen unit.

## 2026-10-31: CH2.4b Yukawa P2P on a shared skeleton
- Done:
  - `arch::p2p::p2p_skeleton`: the P2P loop (blocks, tails, loads, broadcast, d, r², stores)
    generic over a `PairKernel`, a compile-time type parameter. Laplace's `Laplace` is
    zero-sized and is the old source loop operation for operation; `p2p_body` is the
    skeleton with it. The several-vector and dipole bodies are untouched.
  - `P2pKernel::evaluate_yukawa`: e^{−κr}/r and its gradient for real charges, every ISA,
    f32 and f64. The pair kernel `Yukawa`: ρ, r = r² ρ, e = exp((−κ) r) (CH2.4a), (q e) ρ
    and ((q e) ρ · fma(κ, r, 1)) (ρ ρ) dₖ. The scalar ISA is `p2p_yukawa`'s loop. Panics
    unless κ is finite and κ ≥ 0.
  - `YUKAWA_K = 1` on every ISA (measured on NEON and AVX-512; K = 2 spills).
  - Design `docs/design/simd-p2p.md` §4.10; report `fmm-validate/results/helmholtz-ch2-4b.md`;
    the cost example `spikes/p2p-simd/examples/yukawa.rs`.
- Tests: `fmm-simd/tests/p2p/yukawa.rs` (17, plus 4 ignored release tests) and
  `p2p_yukawa_body_is_independent_of_k` in `src/arch/tests.rs`.
  - Terms within the derived contract (20 + 12 κr) u_T and (52 + 12 κr) u_T over 10⁶ pairs per
    precision, κr to 64 (f32) and 512 (f64): at most 10.2 u at small κr, about 3 u per unit
    of κr beyond. The same on NEON (M3 Max), AVX2 and AVX-512 (Kathleen).
  - Sums against `direct_sum_yukawa` within C3S.4's rule (7.9e-7, 2.9e-15).
  - κ = 0 equals `evaluate` bit for bit on every vector ISA; the scalar ISA equals
    `p2p_yukawa` bit for bit; invariance and K independence bit for bit; panics.
- Checks:
  - `/verify` on the M3 Max, all passed: format; Clippy default, examples, workspace and
    `nd-fmm-simd` (native and x86_64); `cargo test` (1,006) and `--workspace` (1,086);
    `cargo doc`; `nd-fmm-simd`'s tests and ignored release tests; the MPI list at 2 and 4
    ranks; the spike's test.
  - Kathleen job 616123 (`check.sbatch simd`, node-c11a-039): passed.
  - Inlining check: no call in any Yukawa source loop (NEON 40–78, AVX2 49–87, AVX-512 37–58
    instructions).
  - Not run: the licence check (no default member's manifest changed).
- Constraint 1, all four conditions:
  - no new dispatch (type parameter, const generics); no layout or table change;
  - every existing function of `nd-fmm-simd` identical to `main`'s on aarch64 and x86_64,
    macOS and Linux, default and one codegen unit;
  - the 18 full FMM outputs byte for byte `main`'s on the M3 Max, locust and Kathleen (job
    616122, node-c11a-034);
  - D9 on the three machines (`p2p_kernels` gathered W1, `plane_wave_parts` at p = 8 and 12,
    `run.sh` Auto at p = 3 and 8): 120 of 120 rows within noise, no repeat;
  - C3S.4: 95–101 % of the Phase 3S prototype on the M3 Max.
- Cost per pair against Laplace: 2.3–4.5× over every ISA, precision and output (M3 Max f64
  4.5× at most); 1.2–4.1× faster than green-kernels' modified Helmholtz on the same machine
  and vector width (its convention checked: 1/(4π), ∂/∂x).
- Decisions: the user, 2026-10-31, "Proceed as planned" and the D9 set. Questions for
  sign-off, report §7: 1. the contract as derived; 2. κ ≥ 0 required. Both signed off
  2026-10-31, the user: "Accept both sign-offs as recommended".
- Laplace: unchanged in code (instruction for instruction), bits and benchmarks.
- Follow-ups:
  - CH2.1 (Yukawa operator) needs a several-vector Yukawa P2P if it evaluates several
    charge vectors (`evaluate_many` has no Yukawa form yet).
  - The dipole and several-vector bodies could move onto the skeleton later (rule of two).
  - CH3.4 (Helmholtz P2P) builds on the same skeleton with a sincos.

## 2026-10-31: CH3.0a nd-octree's maximum leaf width
- Done:
  - D1 signed off: kD ≤ 500 at 10⁻³ to 10⁻⁸, as recommended.
  - CH3.0 split into CH3.0a (this), CH3.0b (the builder's leaf rule on W1–W4) and CH3.0c
    (complex densities); the user, "Split a/b/c, proceed".
  - `OctreeOptions::with_min_leaf_level` (the name chosen by the user): every box that
    holds a key and lies above the level is refined, capped at `max_level`; default 0,
    no rule. It is the key-space form of proposal §3.7's maximum leaf width.
  - The rule acts in `create_local_tree` only, below the blocks, never in the coarse
    tree's weight rounds. So the blocks stay nodes of the one-rank tree, and the leaves
    are the one-rank leaves on every rank count (O1).
  - `octree/CLAUDE.md` updated. No other crate, manifest, convention or `nd-fmm-plan`
    change. Record: the plan `docs/helmholtz/tasks/CH3.0a.md` (no separate report; no
    measurement).
- Tests:
  - `test_create_local_tree_min_leaf_level_against_brute_force`: against a plain
    recursion, key for key, for max_keys 1, 8 and 64, max_level 3, 5 and 16, levels 0–6,
    from the root and from the octants. Level 0 equals the call without the option, and a
    level above `max_level` acts as `max_level`.
  - `test_coarse_tree_by_weight_keeps_the_one_rank_leaves`: three cases with the level
    set.
  - `test_mpi_weighted_partition`: the cube and the Plummer sphere, 2,000 points each, at
    levels 0, 4 and 5. It checks every invariant, the one-rank leaves, the brute force
    after balance and the leaf levels. Passes at 1, 2, 3, 4 and 8 ranks.
- Checks:
  - `/verify` on the M6:
    - format; Clippy default, examples and workspace all-targets; `nd-octree`'s Clippy
      with `strict`, its `cargo doc` with `-D warnings` and its examples;
    - `cargo test` (1,010) and `--workspace` (1,090); `cargo doc`;
    - the MPI list at 2 and 4 ranks.
  - A self-review by a subagent: nothing blocking; its doc and count fixes taken.
  - Not run: the licence check (no manifest changed); locust and Kathleen (no machine
    run in the plan).
- Decisions: D1 signed off; the split; constraint 1's fourth condition by the byte
  comparison without D9 timing runs (the user, "Bytes only, no D9").
- Laplace: unchanged bit for bit. The default adds no condition (the tree tests at level
  0), and the FMM outputs of `main` and the branch are identical byte for byte on the M6:
  36 of 36 (cube and Plummer, N = 10⁵, f64, p = 3, 6 and 8, all six strategies).
- Follow-ups:
  - CH3.0b passes the shallowest level whose boxes are at most c_leaf λ wide (D11:
    c_leaf = 1), from k and the domain; no rule for Yukawa.
  - The census spike's serial prototype (`spikes/census/src/tree.rs`) can move onto the
    option.

## 2026-10-31: CH3.0b The Helmholtz builder's leaf rule
- Done:
  - `nd_fmm_exec::helmholtz` (new module), proposal §6.1's home of the Helmholtz builder:
    - `Wavenumber::new(re, im)` classifies k as §3.15 states (`WavenumberKind`: Yukawa for
      Re k = 0, real for Im k = 0, complex otherwise). It rejects non-finite parts, k = 0
      (Laplace), Re k < 0 and Im k < 0 (`WavenumberError`); signed zeros count as zero.
    - `wavelength()`, 2π/Re k (`None` for Yukawa); `C_LEAF = 1` (D11).
    - `min_leaf_level(k, domain, c_leaf)`: the shallowest level whose boxes are at most
      c_leaf λ wide, capped at 16, 0 for Yukawa; the value for CH3.0a's
      `OctreeOptions::with_min_leaf_level`. It reads k, the global domain and c_leaf only
      (constraint 9).
    - `FmmBuilder` is untouched; CH3.1's Helmholtz FMM passes the level to its tree.
  - `nd_fmm_validate::helmholtz_workloads`: W1–W4 of proposal §9.1 in the root cube, ported
    point for point from the census spike (points only; charges come with CH3.0c/CH3.1).
  - `nd-octree` is now a direct dependency of `nd-fmm-validate` (the user: "Add
    nd-octree"); one new edge in `Cargo.lock`, no new package.
  - `fmm-exec/CLAUDE.md` and `fmm-validate/CLAUDE.md` updated. Record:
    `docs/helmholtz/tasks/CH3.0b.md` (the sweep's table; no separate report).
- Tests:
  - `fmm-exec/tests/helmholtz/` (17): the classification and rejections. The level
    against the census spike's search (1,675 pairs of kD and c_leaf, boundaries
    included) and against the closed form ⌈log₂(k w/(2π c))⌉ (1,459 pairs away from a
    boundary). Also minimality, known levels, complex k at Re k's level, Yukawa 0, the
    cap, the domain's scaling and the panics.
  - `nd-fmm-validate`: 5 unit tests of the workloads. `tests/helmholtz_leaves.rs` (10 s in
    debug) runs `Fmm`'s tree with the rule on W1–W4 at kD ≤ 300: no leaf that holds a
    point is wider than c_leaf λ, and Yukawa's tree is `Fmm`'s key for key.
  - `spikes/census/tests/ported_workloads.rs`: the workloads equal the spike's bit for bit.
  - The ignored `tests/helmholtz_leaves_sweep.rs` covers D1's range in release (6 s on the
    M6): W1 and W2 to kD = 500 (3.2 million points), W3 resolved to 100 (4.0 million)
    and at 10⁶ for 200 and 500, and W4 at 10⁵. No occupied leaf is wider than 0.995 λ;
    every tree's leaves at kD = 500 lie on level 7 (0.62 λ), as the census found.
- Checks:
  - `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
    `cargo test` (1,034) and `--workspace` (1,115); `cargo doc`; the licence check (ok);
    `cargo tree -e normal` (no fftw-sys); the MPI list at 2 and 4 ranks (22 of 22 passed);
    `tests/helmholtz_leaves.rs` at 2 ranks by hand (passed).
  - A self-review by a subagent found nothing blocking. Its points were taken: occupied
    leaves stated and the widest empty leaf recorded, a closed form as an independent
    path, kD = 500 left to the sweep in debug, and the wording.
  - Not run: locust and Kathleen (no machine run in the plan).
- Decisions: the dependency (above). Questions for sign-off:
  1. λ = 2π/Re k for complex k.
  2. "No leaf wider than c_leaf λ" read as no leaf that holds a point. Empty leaves reach
     9.9 λ on W1 and 19.9 λ on the clusters at kD = 500.
  Both signed off 2026-10-31, the user: "1 and 2 as recommended".
- Laplace: not touched. There is no change to `fmm.rs`, the drivers, the tables,
  `nd-octree`, `nd-fmm-plan` or `nd-fmm-simd`; the Laplace tests pass unchanged.
- Follow-ups:
  - CH3.0c: complex densities.
  - CH3.1 passes `min_leaf_level` to its tree, and keeps empty leaves (possibly many λ
    wide) out of every expansion path.

## 2026-11-01: CH3.0c Complex densities
- Done:
  - `nd_fmm_exec::helmholtz::densities` (new; `helmholtz.rs` moved to `helmholtz/mod.rs`
    unchanged but for the module line and re-exports):
    - `Densities` (k's kind, `ChargeKind`, m): the sizes of §3.15's table
      (`multipole_size`, `local_size`, `multipole_planes`, `local_planes`), the chunk sizes
      and indices.
    - The leaf chunks, which §3.15 leaves to CH3.0 (not versioned), fixed in the module
      docs: a complex vector is two adjacent real columns, Re then Im, of §3.13's
      several-vector layout. Every chunk is then a §3.13 chunk of c m source and o_m
      output vectors, §3.15's output order is the column order, and Yukawa's complex
      vectors are its real path's 2m vectors value for value.
    - `Charges` in (`check_charges`, `write_leaf_charges`); `Output` out in split planes
      (`potential_of`, `gradient_of` give `Split`), `write_leaf_output` with Laplace's
      scales 4π r and 4π r².
    - `p2m` and `l2p` in the leaf's own frame at k̂ = k r, one reference call per point
      (`LeafScratch`, no allocation): one complex expansion per complex vector.
  - `fmm-exec/CLAUDE.md` updated. Record: `docs/helmholtz/tasks/CH3.0c.md` (no separate
    report; no measurement).
- Tests: `fmm-exec/tests/helmholtz/densities.rs` (9 tests, no MPI, 0.3 s in debug):
  - sizes and indices against §3.15's table and §3.13's closed forms, for every path and
    m = 1, 3;
  - charges in, with each error;
  - P2M and L2P bit for bit against `nd_fmm_ref::helmholtz::leaf` on every path, with and
    without gradients, vector v equal to the one-vector operator, and accumulation;
  - Yukawa's complex vectors bit for bit its 2m real vectors;
  - end to end against the direct sum at k̂ = 0.875, 5 and 10 (|k| D to 160), p = 20 to
    40: worst relative L2 5.7e-13 (P2M → M2P) and 1.1e-11 (P2L → L2P → output pass).
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo test` (1,043) and `--workspace` (1,125); `cargo doc`; the MPI list
  at 2 and 4 ranks (22 of 22 passed). A self-review by a subagent: nothing blocking; its should-fix points
  taken (no-gradient path, k̂ = 10, accumulation). Not run: the licence check (no
  manifest changed); locust and Kathleen (no machine run in the plan).
- Decisions: none taken. Questions for sign-off: 1. CH3.0c's "in" and "out" read as the
  types, chunks, leaf P2M and L2P and the output pass (the FMM's are CH3.1's); 2. the
  leaf chunks fixed in the module docs, not in CONVENTIONS. Both signed off 2026-11-01,
  the user: "yes to both".
- Laplace: not touched. There is no change to `fmm.rs`, `operator.rs`, `driver.rs`, the
  tables, `nd-octree`, `nd-fmm-plan` or `nd-fmm-simd`; the Laplace tests pass unchanged.
- Follow-ups:
  - CH3.1: the operator with P2L, M2P and P2P on the chunks; it can reuse Laplace's charge
    load and output pass with m → `columns` and `output_columns`; its translations form a
    level's s and β from the same k̂ as the leaf operators.

## 2026-11-01: CH3.5 The shared drivers extended to complex expansions
- Done:
  - Closed as a record, without a code change (the user: "Close as a record"). The
    record is `docs/helmholtz/tasks/CH3.5.md`.
  - The finding: the target-by-target drivers of CH2.0 take each box block's size from
    the plan's stores (`multipole_size(level)`, `local_size(level)`, which may differ) and
    pass whole blocks to the kernel's bodies. Two planes per complex expansion, real-k
    multipoles of (p + 1)² m beside locals of 2 (p + 1)² m, and the real shifts of M2M
    and L2L on both planes therefore all live in the kernel. CH3.1's RCR operator runs on
    the unchanged drivers.
  - Only the batched M2L block (`driver::m2l_block`) assumes Laplace's layout: square
    tables, and m expansions of n values per box, multipole and local alike. The
    two-plane case there (`PLANES`, rectangular real-to-complex tables, the per-target
    epilogue of proposal §6.2) moves to CH3.2, its first user, with constraint 1 as in
    CH2.0. A kernel with another layout returns `None` from `batched_m2l`.
  - The docs of `HostKernel` and `Columns` in `fmm-exec/src/driver.rs`, plus
    `fmm-exec/CLAUDE.md`, now say this. No code line changed.
- Tests: none new (no code). Evidence: `nd-fmm-plan`'s tests with differing,
  level-dependent multipole and local sizes (`src/evaluator_tests.rs`,
  `src/operator_tests.rs`, `tests/mpi_regressions.rs`), which prove the stores and the
  exchanges; a reading of `driver.rs`. `Kernels` is its only kernel, so `driver.rs`
  stays untested with unequal sizes until CH3.1, whose kernel is the end-to-end proof.
- Checks:
  - `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
    `cargo doc`, plus `nd-fmm-exec`'s private docs with `-D warnings` (the new links);
    `cargo test` (1,044) and `--workspace` (1,125).
  - A self-review by a subagent: nothing blocking. Its wording points were taken: Dense's
    epilogue, the leaf frames' units, the dummy `Columns`, and the limits of the
    evidence.
  - Not run: the MPI list locally (no compiled change; CI runs it at 2 and 4 ranks);
    machine runs and D9 (no compiled change to Laplace); the licence check (no manifest
    changed).
- Decisions: the scope, by the user on 2026-11-01 ("Close as a record"); CH3.2's *Done
  when* gains the batched two-plane case. Questions for sign-off: 1. the proposal's §6.2
  and §10 text left unchanged, the roadmap and the record carrying the move; 2. Dense's
  epilogue decided in CH3.2. Both signed off 2026-11-01, the user: "1 and 2 as
  recommended".
- Laplace: not touched; `driver.rs` changed in doc comments only.
- Follow-ups:
  - CH3.1: the Helmholtz kernel implements `HostKernel` with `batched_m2l` `None` (and an
    empty `Columns`). It passes `helmholtz::leaf::{p2l, m2p}` a `Level` in the frame's
    units: M2P's W boxes lie one level below the call's level and P2L's X leaves one
    above it.
  - CH3.2: Dense's epilogue per pair or per target (a finish hook in `m2l_target`).
  - CH3.2: the batched block's two-plane case.

## 2026-11-01: CH3.1a The Helmholtz operator
- Done:
  - CH3.1 split into a/b/c (the user: "a/b/c"). The user also decided ("Yes, both as
    recommended"): the degree is a rule behind a setting, and CH3.1b extracts the shared
    point pipeline of `fmm.rs`, with "minimal timing runs to check the impact" for D9.
  - `nd_fmm_tables::helmholtz` (new): `HelmholtzTables`, the per-level RCR tables. The
    coaxial tables are `rcr`'s and `CoaxialTable::m2l`'s with the stored form's factors
    folded in (f64, rounded to T). The tables and y-blocks are keyed by exact integer
    classes (15 distances, 49 polar angles), their values formed from the integers with
    correctly rounded square roots: the same classes on every machine. (A first version
    keyed them by the bits of `rcr`'s floating-point angles and distances, for
    bit-identity with `rcr`; the user found it brittle and chose exact classes in this PR.)
    The octant blocks are always stored, the M2L blocks within a byte budget (default
    512 MiB). The table-driven M2M, L2L and M2L take m vectors of one or two planes, with
    real shifts for real k.
  - `nd_fmm_exec::helmholtz::degree` (new): `Degrees` (a tolerance, or named per level) and
    `degree`, S7's closed form at Re(k) a. Levels 0 and 1 get degree 0, since nothing reads
    their expansions.
  - `nd_fmm_exec::helmholtz::operator` (new): `HelmholtzOperator` for real and complex k,
    real and complex charges and m vectors. It implements `FmmSizes`, `FmmOperator` (on the
    unchanged shared drivers, no batched M2L) and `PairOperator`. P2M and L2P are
    `Densities`'; P2L and M2P are `nd_fmm_ref::helmholtz::leaf`'s in the points' units;
    P2P is the reference kernel. Yukawa is refused (CH2.1's path).
  - The units, found by the chain tests: a box of level l holds r_l φ̃ in its own units. So
    the L2L tables carry ½ and P2L scales its charges by r̂(t|s); both are exact. The module
    docs and `fmm-exec/CLAUDE.md` and `fmm-tables/CLAUDE.md` record this.
- Tests:
  - `fmm-tables/tests/helmholtz/` (10 tests, 0.6 s in debug):
    - Against `rcr` in the FMM-weighted measure, within 2e-13 times max(1, |k̂| a)
      (1.7e-14 measured): M2L on all 316 offsets on three levels and five k; M2M and L2L
      on the 8 octants with rectangular degrees (L2L against ½ `rcr`); both above the
      projection threshold too.
    - Bit for bit: stored against per-call blocks, vectors one at a time. Also f32, the
      class counts (15, 49) and the refusals, among them non-finite power factors.
  - `fmm-exec/tests/helmholtz/{degree, operator}.rs` (9 new tests; the binary runs in
    5.8 s in debug):
    - The closed form on S7's grid (≥ p*), and `resolve` against degrees computed by hand.
    - The chains far, v4, x, w and near against the direct sum: below ε at 10⁻⁶ and
      10⁻¹⁰, for kD = 1, 20, 100 and 20 + 2i, with real and complex charges.
    - At p = 5–8, where truncation dominates (10⁻⁵ to 10⁻¹), the same chains of
      `nd-fmm-ref` in absolute units, within 2e-13 (1.2e-14 measured).
    - P2P bit for bit `p2p::p2p`; vectors bit for bit; real charges bit for bit complex
      ones with Im q = 0; sizes and errors.
  - The level calls through the drivers need MPI, so they are tested in CH3.1b.
- Checks:
  - `/verify` on the M6, all passed: format; Clippy default, examples and workspace
    all-targets; `cargo doc` (and `-D warnings` on the two crates, private items
    included); `cargo test` (1,065) and `--workspace` (1,146); the MPI list at 2 and 4
    ranks (22 of 22).
  - A self-review by a subagent found no correctness bug. Its points were taken: the plan
    updated to what was built, P2P against `p2p`, non-finite power factors refused, a
    message for too many points in a leaf, the budget docs, and a hand-computed `resolve`.
  - Not run: the licence check (no manifest changed); locust and Kathleen (no machine run
    in the plan).
- Decisions: the split and the two design choices above. Questions for sign-off (the PR):
  1. The y-blocks built in T, as `rcr` builds them, so that stored and per-call blocks
     agree. In f32 that departs from constraint 5.
  2. The level units (a box holds r_l φ̃) recorded in the module docs now and proposed for
     CONVENTIONS §3.15 at its next revision.
  3. Complex k's degree at Re(k) a until CH5.2.
  All three signed off 2026-11-01, the user: "1–3 as recommended". The keys: exact integer
  classes, the user, 2026-11-01 ("switch to A in this PR").
- Laplace: not touched. There is no change to `LaplaceOperator`, `driver.rs`, Laplace's
  tables, `nd-fmm-plan`, `nd-octree` or `nd-fmm-simd`; the Laplace tests and the MPI list
  pass unchanged.
- Follow-ups:
  - CH3.1b: the FMM, with the level calls against `PerPair`.
  - CH3.2: Dense, Classes and Batched.
  - CH3.4: the vectorised P2P in place of the reference.

## 2026-11-01: CH3.1b The Helmholtz FMM
- Done:
  - The point pipeline (`fmm-exec/src/pipeline.rs`, crate-private): steps 3, 4's keys and
    octree, 5, 6 and 8 of `FmmBuilder::build` (`domain`, `octree`, `Points::route`,
    `Points::load_coordinates`) and the contiguous block of helpers from `agree` to
    `unpack_output_many` (the charge load, the output pass, the moves; the dipole and device
    helpers of the block with them), moved verbatim from `fmm.rs`. `Fmm` holds a `Points`;
    `unpack_output_many` takes the output's two buffers. No public item of `fmm` changed.
  - `nd_fmm_exec::helmholtz::fmm`: `HelmholtzFmmBuilder` and `HelmholtzFmm` on any number
    of ranks, the pipeline with the leaf rule and CH3.1a's operator on `Evaluator`. The c m
    columns (Re q, Im q per complex vector) are packed point-major, so the charge load,
    the output pass and the unpacking run unchanged with the columns as the vectors
    (CH3.0c's chunks). `HelmholtzFmmError`; doc-hidden `pair_calls` and
    `reference_output` for the tests. No overlap, device, near rule, work cut or cache.
  - `tests/helmholtz_fmm.rs` in CI's MPI list (`.github/scripts/run-mpi-tests.sh`); root
    and `fmm-exec/CLAUDE.md` updated. Record: `docs/helmholtz/tasks/CH3.1b.md`.
- Tests: `tests/helmholtz_fmm.rs` (its own MPI test): six scenarios (cube and clusters,
  kD = 1, 20, 20 + 2i, 100; ε = 10⁻³ and 10⁻⁶ by S7's closed form, p = 8 named; real and
  complex charges; one scenario with rank 0 empty), each against the direct sum (2.0e-8 to
  2.2e-4 within its bound; 5.3e-13 and 2.0e-10 at ε = 10⁻⁶), the reference output pass, 4
  threads (2 and 4 in release), `PerPair` and the one-rank FMM, all bit for bit; two
  vectors, real against complex charges, the errors. 36 s at one rank in debug.
- Checks: `/verify` on the M6: format; Clippy default, examples, workspace all-targets and
  `nd-fmm-exec` with `cpu,metal`; `cargo check -p nd-fmm-exec --features cuda`; `cargo
  doc` (and `-D warnings` on `nd-fmm-exec` with private items); `cargo test` (1,067) and
  `--workspace` (1,148); the MPI list at 2 and 4 ranks (24 of 24); `mpi_exec`,
  `invariance` and `helmholtz_fmm` at 8 ranks; `helmholtz_fmm` in release at 1 and 4.
  A self-review by a subagent: no correctness bug, the extraction a pure move; its points
  taken (the one-rank reference built on every rank, a complex-k tolerance scenario, an
  empty rank, real-charge vectors, two more errors, the CLAUDE.md wording). Not run: the
  ignored `multi_rank.rs` (the user, "Skip it"); locust and Kathleen (the user, "M6, 3
  rows"); the licence check (no manifest changed).
- Decisions: the user, 2026-11-01, each as recommended: the extraction as planned, the
  minimal D9 runs on the M6 (three rows), `multi_rank` not run. No question for sign-off.
- Laplace: `fmm.rs` changed (constraint 1). Outputs bit for bit: every existing test, and
  36 of 36 `nd-fmm-bench --write-output` files of `main` (540f134) and the branch
  identical byte for byte on the M6. D9 on the M6: f32 p = 3 +0.7 %, f64 p = 6 +1.3 %,
  f64 p = 8 +0.4 % against spreads of 5.7 %, 6.7 % and 9.0 % of `main`'s medians, all
  pass; a thermal drift of about 9 % through the session widened the spreads, and the
  adjacent A/B pairs, which cancel it, differ by medians of −0.1 %, −0.1 % and +0.4 %.
- Follow-ups:
  - CH3.1c: the acceptance runs on W1, W3, W4 (kD ≤ 100) and W1 at kD = 500.
  - CH3.3: S7's closed form overshoots on low-frequency levels (p = 16 at ε = 10⁻³ gives
    1e-7 to 1e-8; p = 34 at 10⁻⁶ gives 5e-13).
  - Later: overlap, the near rule and the work cut for the Helmholtz FMM (their cost model
    is Laplace's).

## 2026-11-01: CH3.1c The acceptance runs
- Done:
  - `nd_fmm_validate::helmholtz_accuracy` (new): the Helmholtz FMM against
    `nd_fmm_ref::helmholtz::p2p::direct_sum` (times 1/(4π), which the reference leaves
    out) at 1,000 sampled targets on the workloads of `helmholtz_workloads`, §9.1's charges
    and relative ℓ2 norms of φ and ∇φ, each rank a contiguous block, the oracle sharded
    over ranks and threads, and a rank-invariant checksum of the whole output for
    determinism. The `helmholtz_accuracy` example (not registered for the weekly job: it
    runs for minutes) prints a Markdown row per case and thread count.
  - The report `fmm-validate/results/helmholtz-ch3-1c.md`; record
    `docs/helmholtz/tasks/CH3.1c.md`.
  - CH3.1 is done with this task: once it is merged, the tasks that need CH3.1 (CH3.2,
    CH3.3, CH4.1, CH6.1, the device tasks) no longer wait for it.
- Tests: `fmm-validate/tests/helmholtz_accuracy.rs` (one MPI test, 26 s at one rank in
  debug): the checksum independent of the partition and sensitive to one value, the blocks
  a partition, the sharded oracle the serial one bit for bit, and W1 (kD = 10, two
  vectors) and the W4 clusters (complex k, real charges) within ε with one checksum at 1
  and 2 threads and on one rank; passed at 1, 2 and 3 ranks.
- Runs (the acceptance; M6, release, 1 × 6 unless stated): W1 at kD = 10, 30, 100 and
  500, W3 at ten points per wavelength at kD = 10, 30 and 100 (4.0 million points), W4's
  four distributions at N = 10⁵ and kD = 1, 10, 100, each at ε = 10⁻³, 10⁻⁶ and 10⁻⁸
  (S7's degrees), plus real charges, eight vectors and kD = 100 + 10i on W1: 61 cases,
  every error of φ and ∇φ below ε, the largest 3.7e-3 ε. Not run: W3 at kD = 100 at 10⁻⁸
  (about 21 GB). Deterministic: equal checksums at 1 and 6 threads on 13 cases, and on 1,
  2 and 3 ranks on 3 cases, W1 at kD = 500 on 1 and 3. W1 at kD = 500 evaluates in 89, 508
  and 1,131 s at the three ε.
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
  `cargo doc` (and `-D warnings` on `nd-fmm-validate`); `cargo test` (1,068) and
  `--workspace` (1,149); the new test at 2 and 3 ranks by hand. A self-review by a
  subagent: no defect in the harness; its report corrections and the missing 10⁻⁸ rows
  were taken. Not run: the MPI list (no change to `nd-octree`, `nd-fmm-plan` or
  `nd-fmm-exec`); locust and Kathleen (none in the plan); the licence check (no
  dependency changed).
- Decisions: questions for sign-off (the PR): 1. "against the direct sum" read as
  relative ℓ2 errors of φ and ∇φ at most ε with S7's degrees at ε; 2. W3 at kD = 100,
  ε = 10⁻⁸ left out on the M6's memory (or run on Kathleen in CH3.3). Both signed off
  2026-11-01, the user: "1 and 2 as recommended".
- Laplace: not touched (no compiled change outside `nd-fmm-validate`).
- Follow-ups:
  - CH3.3: S7's closed form leaves errors 3 × 10³ to 6 × 10⁶ below ε on low-frequency
    trees (p = 16, 34, 46 on every low-frequency level); the high-frequency levels set the
    error. The harness is its measuring tool.
  - CH3.4 and CH3.2: the cost (reference P2P, RCR at p = 34–46: 5.7–8 times 10⁻³'s time at
    10⁻⁶).
  - CH3.6: the harness's oracle and norms for the FMM3D comparison.

## 2026-11-01: CH3.4a The vectorised sine and cosine
- Done:
  - CH3.4 split into CH3.4a (this), CH3.4b (the Helmholtz P2P on the skeleton) and CH3.4c
    (the operator's P2P); the user, "Split a/b/c", and the plan, "Proceed as planned".
  - `arch::sincos` (new): sin θ and cos θ from one reduction by π (n by the shifter,
    t = θ − n π₁ exact by Sterbenz, − n π₂ rounded once; two parts, not the planned
    three), Taylor polynomials in t² (f64 to t²¹ and t²⁰, f32 to t¹³ and t¹²) and the sign
    (−1)ⁿ = 1 − 2b² formed exactly. Only the existing layer operations, so every ISA gives
    the scalar layer's bits; no layer method added. 25 (f32) and 33 (f64) operations.
  - `sincos::sincos_slice` (public), entry points per ISA, `Sealed::{SINCOS,
    sincos_slice}`; design `docs/design/simd-p2p.md` §4.11 with the derivation (2.7 u
    sine, 3.4 u cosine, first order; `fmm-simd/tools/sincos_bound.py`);
    `fmm-simd/CLAUDE.md`. Record: `docs/helmholtz/tasks/CH3.4a.md`.
- Tests: `fmm-simd/tests/sincos/` (11, plus 2 ignored release tests): the 4 u_T absolute
  contract on |θ| ≤ 2¹⁰, f32 over every float of [0, 2¹⁰] and its negation (1.886 u sine,
  2.566 u cosine), f64 on 10⁷ samples against double-double (1.890 u, 2.396 u), the
  reduction's boundaries and the multiples of π; odd and even bit for bit for θ ≠ 0;
  every ISA the scalar ISA bit for bit; lane and length independence; the oracle against
  80-digit values and libm; panics.
- Checks: `/verify` on the M6: format; Clippy default, examples, workspace all-targets and
  `nd-fmm-simd` native and x86_64; `cargo test` (1,080) and `--workspace` (1,161);
  `cargo doc` (and `-D warnings` on `nd-fmm-simd`, private items); `nd-fmm-simd`'s tests
  and ignored release tests. Kathleen job 617308 (`check.sbatch simd`, node-c11a-094):
  passed, the same maxima on scalar, AVX2 and AVX-512. The inlining check: no call; NEON
  45/61, AVX2 42/58, AVX-512 37/45 instructions. A self-review by a subagent: no defect;
  its points taken. Not run: the MPI list (no existing function changed); the licence
  check (no manifest changed).
- Decisions: the split and the plan, as above. Question for sign-off (the PR): 1. sin(±0)
  = +0 (the sine's last step adds a +0 correction to t = −0), the symmetry bit for bit for
  θ ≠ 0, against the plan's "sin ±0 with its sign". Signed off 2026-11-01, the user:
  "Accept question 1 as recommended".
- Laplace: unchanged in code. Every existing function of `nd-fmm-simd` identical to
  `main`'s instruction for instruction in the release rlibs of aarch64 and x86_64, macOS
  and Linux, at the default settings and with one codegen unit (8 builds); so no D9 run.
- Follow-ups:
  - CH3.4b: the Helmholtz P2P on the skeleton, e^{iθ} by this sine and cosine and
    e^{−Im(k) r} by CH2.4a's exponential; its contract over Re(k) r ≤ 22 c_leaf.
  - CH3.4c: the operator's P2P.

## 2026-11-01: CH3.4b Helmholtz P2P on the skeleton
- Done:
  - The P2P skeleton with planes: `PairKernel<T, S, QP, OP>`, QP charge planes per source
    (point-major) and OP output planes per target (stride n), compile-time; Laplace and
    Yukawa the one-plane case, the tail and `sub_block`'s range kept as CH2.4b's for one
    plane. The user, 2026-11-01, each "(Recommended)": "Proceed as planned", "Split planes",
    "Undamped and damped".
  - `P2pKernel::evaluate_helmholtz` with `HelmholtzCharges` (real; complex Re q, Im q per
    source) and split output planes: the pair kernel `arch::p2p::Helmholtz<V, DAMPED>`
    (θ = Re(k) r by `arch::sincos`, e^{−Im(k) r} by `arch::exp` only when Im k > 0, the
    gradient factor t (f − iθ)), 16 entry points and a selector per ISA, `HELMHOLTZ_K` = 1,
    the scalar path `scalar::p2p_helmholtz` (the reference's loop). Design
    `docs/design/simd-p2p.md` §4.12; `fmm-simd/CLAUDE.md`; the spike example
    `spikes/p2p-simd/examples/helmholtz.rs`. Report `fmm-validate/results/helmholtz-ch3-4b.md`;
    record `docs/helmholtz/tasks/CH3.4b.md`.
- Tests: `tests/p2p/helmholtz.rs` (23, plus 4 ignored release tests): terms within
  (32 + 12 |k| r) u_T and (66 + 12 |k| r) u_T over Re(k) r ≤ 2¹⁰ (measured at most 10.3u and
  9.0u per unit of |k| r over 10⁶ pairs, NEON, AVX2, AVX-512); sums against `direct_sum`; the
  real plane `evaluate`'s at k = 0 and `evaluate_yukawa`'s at k = iκ bit for bit; complex
  charges with Im q = 0 as real ones; the scalar path the reference bit for bit; invariance;
  coincident and empty inputs; panics. `src/arch/tests.rs`: every K and both charge kinds and
  dampings bit for bit, and the Laplace and Yukawa identities on every layer.
- Checks: `/verify` on the M6 (format; Clippy default, examples, workspace all-targets,
  `nd-fmm-simd` for x86_64; `cargo test` 1,104 and `--workspace` 1,186; `cargo doc`; the
  ignored release tests; the spike's test; the MPI list at 2 and 4 ranks, 24 of 24);
  Kathleen jobs 617314 and 617322 (`check.sbatch simd`, before and after the review's wider
  sampling) passed; the inlining check (no call; NEON
  59–167, AVX2 70–181, AVX-512 53–122 instructions). Not run: the licence check.
- Runs: cost per pair (one thread, W1): complex charges at real k 3.8–5.9× Laplace and
  1.4–1.7× Yukawa on the default ISAs of the M6, locust and Kathleen (job 617315); damping
  1.2–1.5× more; 1.7–11.9× faster than green-kernels' Helmholtz. K = 1 (K = 2 no faster on
  NEON or AVX-512).
- Decisions: the three above. Questions for sign-off (report §7): 1. the contract with the
  f32 gradient range (1 + |k| r)/r³ ≤ 2¹²⁶; 2. constraint 1 as met; 3. the panic for
  Re k < 0. Signed off 2026-11-01, the user: "i accept 1 and 2", and for 3 "A as
  recommended" (the panic kept).
- Laplace: `nd-fmm-simd`'s skeleton changed (constraint 1). Every Laplace function on NEON
  and AVX2 `main`'s instruction for instruction at the default settings (aarch64 and x86_64,
  macOS and Linux), every other one too but NEON's `p2p_yukawa_f32_gradient` on macOS (two
  accumulators exchange registers in its source loop); AVX-512's `p2p_f32_gradient` and `p2p_f64_gradient` keep `main`'s source loops up to
  register names but control the block loop differently: D9 on Kathleen (jobs 617315 and
  617321, `p2p_kernels --isa avx512` and the FMM at p = 3 and 8, A B B A A B B A A B) 16 of
  16 rows within noise, outputs equal; the FMM's outputs of `main` and the branch byte for
  byte identical in 18 of 18 cases (f64, p = 3, 6, 8, every strategy, AVX-512). With one codegen unit NEON's `merge` differs (not in
  the default build).
- Follow-ups:
  - CH3.4c: `HelmholtzOperator`'s P2P through `evaluate_helmholtz` (the chunks' layout is the
    kernel's: Re plane, then Im plane), the reference kept as the trusted path.

## 2026-11-01: CH3.4c The Helmholtz operator's P2P
- Done:
  - `HelmholtzOperator::{with_p2p, p2p_kernel}`, `HelmholtzFmmBuilder::p2p_kernel` and
    `HelmholtzFmm::p2p_kernel` with Laplace's `P2pChoice` (default `Auto`): P2P through
    `P2pKernel::evaluate_helmholtz` on the ISA, one call per vector on all the leaf's
    targets (the chunk's own strengths for one vector, gathered into scratch for several;
    the output planes of columns 2v and 2v + 1 as they lie, the kernel's layout);
    `Reference` keeps `nd_fmm_ref::helmholtz::p2p::p2p`, the trusted path. An unavailable
    ISA is `IsaUnavailable` from the operator and `SettingsError::P2pIsaUnavailable` from
    the builder, before any collective.
  - `nd_fmm_validate::helmholtz_accuracy::{Case, Row}::p2p` and the example's `--p2p`.
    Record `docs/helmholtz/tasks/CH3.4c.md` (with the times); `fmm-exec/CLAUDE.md`,
    `fmm-validate/CLAUDE.md`.
  - CH3.4 is done with this task: once it is merged, CH3.6 waits for CH3.3 alone.
- Tests: `fmm-exec/tests/helmholtz/p2p.rs` (new): every available ISA against `Reference`
  pair by pair within CH3.4b's per-term contract summed over the sources (worst 0.019 of the
  bound on NEON), f64 and f32, k up to 128 + 16i (Re k̂ r to 53), real and complex charges,
  one and two vectors, with and without gradients, a coarser neighbour; `Isa::Scalar` the
  reference bit for bit, `Auto` that of `Isa::detect`. `tests/helmholtz/operator.rs`:
  `Reference` and `Isa::Scalar` bit for bit `nd_fmm_ref`. `tests/helmholtz_fmm.rs`: every
  scenario on `Auto` (threads, pair calls and the one-rank FMM bit for bit, as before); on
  two scenarios every ISA within 1e-13 of `Reference` (6.9e-16 measured), `Scalar` bit for
  bit; an unavailable ISA refused on every rank. Debug run at one rank 36 → 46 s.
- Runs (M6, release, one rank, NEON against `Reference`, two launches in both orders): the
  evaluation 0.15–0.48 s faster at one thread on W1 kD = 100, the W4 cube at kD = 10 and W3
  at kD = 30 (2–9 % at ε = 10⁻³, under 1 % at 10⁻⁶: the RCR translations dominate); the
  6-thread runs vary by up to 25 % between launches; errors unchanged, `Reference`
  checksums CH3.1c's, each kernel's equal at 1 and 6 threads.
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
  `cargo doc` (and `-D warnings` on `nd-fmm-exec` and `nd-fmm-validate`); `cargo test`
  (1,106) and `--workspace` (1,188); the MPI list at 2 and 4 ranks (24 of 24);
  `helmholtz_fmm` in release at 1 and 3 ranks. A self-review by a subagent: no blocking
  defect; its points taken (one vector and no gradients on every ISA, the notes). Not run:
  AVX2 and AVX-512 (CI's x86_64 runner runs the operator and FMM tests on its ISAs);
  locust and Kathleen (none in the plan); the licence check (no manifest changed).
- Decisions: none; no question for sign-off.
- Laplace: not touched (no Laplace file changed; `P2pChoice` reused as it is).
- Follow-ups:
  - CH3.2: the translations are where the Helmholtz FMM's time is.
  - CH3.3, then CH3.6 (timed with this kernel).

## 2026-11-01: CH3.3 Calibration of p_l over (k a_l, ε)
- Done:
  - The plan's three choices, the user on 2026-11-01: "Calibrate, new default", "Both
    branches", "ε/2, verify ≤ ε" (each "(Recommended)").
  - `nd_fmm_exec::helmholtz::DegreeRule` (public: a plateau ⌈γ L² + α L + β⌉ and a branch
    ⌈x + C (ln 1/ε)^{2/3} x^{1/3}⌉, ceilings forgiving 10⁻⁹), `DegreeRule::CALIBRATED`
    (γ = 0.30, α = 0.25, β = 2.60, C = 0.80), `degree` on it (the default of
    `Degrees::Tolerance`), `s7_degree` (S7's closed form, the old default, kept as the
    per-pair bound).
  - `nd_fmm_validate::helmholtz_calibration` (MPI-free: `Curve`, `Point`, the fit),
    `helmholtz_accuracy::Row::circumradii`, the `helmholtz_calibrate` example (plateau and
    level scans, `fit`), `helmholtz_accuracy --rule s7`. Report
    `fmm-validate/results/helmholtz-ch3-3.md`; record `docs/helmholtz/tasks/CH3.3.md`.
- Tests: `fmm-exec/tests/helmholtz/degree.rs` (S7's closed form at its grid, now through
  `s7_degree`; the calibrated rule at least every measured degree, at most S7's and
  monotone on a grid of x and ε; `DegreeRule`'s shapes; `resolve`), the doctest;
  `tests/helmholtz/operator.rs`'s per-pair chains on `s7_degree` (their degrees and bits
  `main`'s); `helmholtz_calibration`'s unit tests (9); `tests/helmholtz_accuracy.rs` a
  plateau scan on W1 at kD = 10 and the default rule at most S7's.
- Runs (M6, release, 1 × 6, NEON P2P): 10 plateau scans (W4 ×4 at kD = 1, 10; W1, W3 at
  kD = 10; ε = 10⁻³ … 10⁻¹⁰) and level scans (W1 at kD = 30, 100, top levels at 200 and
  300; W3 at kD = 30; the W4 cube and clusters at kD = 100; ε = 10⁻³ … 10⁻⁸): 176 points,
  S7's closed form at or above every one (the acceptance). The plateau 7, 9, 12, 15, 20, 24
  at 10⁻³ … 10⁻⁸ against S7's 16 … 46. Verification of the default against ε: CH3.1c's
  62 cases (now with W3 at kD = 100, 10⁻⁸) and 26 held out, all within ε, the largest
  0.63 ε (W1, kD = 500, 10⁻⁸); checksums equal at 1 and 6 threads (15 cases) and at 1, 2,
  3 ranks (2). Times against S7's degrees: 2.7× at 10⁻³, 6–8× at 10⁻⁶ and 10⁻⁸, 4.9× on
  W1 at kD = 500, 10⁻⁶ (98 against 478 s).
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
  `cargo doc`; `cargo test` (1,118) and `--workspace` (1,200); the MPI list at 2 and 4
  ranks (24 of 24). A self-review by a subagent: no code defect; the report's case counts
  (62 and 26, not 63 and 27), the acceptance's wording, a caveat above x = 65, stale plan
  text, doc wording and a saturating subtraction fixed. Not run: locust and Kathleen (none
  in the plan); the licence check (no manifest dependency changed; `fmm-validate/Cargo.toml`
  gained an `[[example]]` only).
- Decisions: the three above. Questions for sign-off (the PR): 1. the quadratic plateau;
  2. the high-frequency branch above x = 65 an extrapolation below S7's p* at small ε
  (checked at kD = 500 only); 3. the per-pair chain tests on `s7_degree`. Signed off
  2026-11-01, the user: "1–3 as recommended" (the quadratic plateau accepted; the branch
  accepted for CH3.6 at kD ≤ 500, its form left to CH4.3, a kD ≈ 1000, 10⁻⁸ check on
  Kathleen before relying on it there; the chain tests on `s7_degree`).
- Laplace: not touched (no Laplace file changed).
- Follow-ups:
  - CH3.6: on this rule (W1 at kD = 500, 10⁻⁶ in 98 s).
  - CH4.3: the high-frequency branch, x + (a L + b) x^{1/3} the candidate (over-predicts at
    10⁻³ by up to 8 on the top levels; under S7's p* beyond x ≈ 64 at small ε).
  - A check at kD ≈ 1000, 10⁻⁸ (Kathleen) before relying on the rule there.

## 2026-11-02: CH3.6 Gate: RCR on every level against FMM3D
- Done:
  - `tools/fmm3d/driver.f90`: the `helmholtz` mode's optional FULL argument (φ and ∇φ at
    every point, `NDFMMHF1`).
  - `nd_fmm_validate::helmholtz_fmm3d` (the driver's files, its `seconds=` line, FMM3D's
    errors at the samples, the full-target crosscheck of a distributed output: relative ℓ2
    over all points and the worst error per box of the deepest level over the reference's
    RMS), `helmholtz_accuracy::{Run, run_output}`, the `helmholtz_fmm3d` example (`problem`,
    `compare`), `tools/fmm3d/run.sh helmholtz` and `fmm3d.sbatch`'s step (the gate's cases
    by default). Report `fmm-validate/results/helmholtz-ch3-6.md`; record
    `docs/helmholtz/tasks/CH3.6.md`.
  - `run.sh`: the detected FMM3D variants list without a leading space (the log headers
    named no variant).
- Tests: `helmholtz_fmm3d`'s unit tests (7: the file round trips in the driver's byte
  layout, the `seconds=` line, `box_of` at corners and faces, the crosscheck norms);
  `tests/helmholtz_accuracy.rs` (W1 at kD = 10, every point sampled, the direct sum as a
  stand-in FMM3D: the crosscheck equals the sampled errors to 10⁻¹², the box errors equal
  on one rank and several; one rank in CI, 2 and 3 by hand on the M6).
- Runs (Kathleen, one node each, release, BLAS threads 1; ours 4 ranks × 10 threads with
  the AVX-512 P2P, FMM3D v2.1.0 default and fastker on 40 threads): job 617649 (driver),
  617650 (W1 at kD = 10, 30, 100, 500; W1 at kD = 100 on one thread), 617651 (W3 at
  kD = 10, 30, 100; W4 ×4 at kD = 1, 10, 100); ε = 10⁻³, 10⁻⁶, 10⁻⁸. Ours within ε at the
  samples on all 57 points, the largest 0.63 ε (∇φ, W1 at kD = 500, 10⁻⁸); over all targets
  at most 0.43 ε. FMM3D misses its eps at 10⁻³ at kD = 100 (W1 1.23, W3 2.03, the cube
  2.12 ε) and is at most 0.04 ε at 10⁻⁸. Times at equal ε: ours 0.29–0.65 of FMM3D default
  and 0.55–1.31 of fastker at 10⁻³, 0.93–3.4 and 1.65–5.5 at 10⁻⁸; W1 at kD = 500 32, 52,
  100 s against 49, 63, 72 (default) and 33, 44, 49 (fastker). Worst box over the
  all-target ℓ2: ours up to 146×, FMM3D 37×. M6 smoke runs (W1 at kD = 10, 30, 100, the
  W4 cube at N = 10⁴) agree.
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
  `cargo doc` (and `-D warnings` for nd-fmm-validate); `cargo test` (1,125) and
  `--workspace` (1,207); `tools/fmm3d/build.sh driver` and `helmholtz-check` on the M6, the
  driver relinked on Kathleen. Not run: the MPI list at 2 and 4 ranks (no nd-octree,
  nd-fmm-plan or nd-fmm-exec change; the new test is in `helmholtz_accuracy`, not in the
  list), the licence check (no dependency change), D9 (Laplace untouched). A self-review by
  a subagent: no blocking finding; report wording fixed (the problem file holds sample
  indices, the lowest error ratio, the time-ratio filter, the one-thread checksums).
- Decisions: none taken. Questions for sign-off (the PR): 1. the worst-box concentration
  (ours 30–146× the ℓ2 error at 10⁻⁶ and 10⁻⁸, FMM3D up to 37×); 2. the acceptance's
  reading (same requested ε, FMM3D not gated, the box measure on the deepest level without
  offset classes, one charge vector rather than §9.1's eight). Signed off 2026-11-02, the user:
  "both decisions accepted with your recommendations" (1: the gate on §9.1's ℓ2, the
  concentration a follow-up before H4; 2: the reading accepted).
- Laplace: not touched (no library file changed; `run.sh`'s Laplace steps get only the
  variants fix).
- Follow-ups:
  - The worst-box concentration (question 1): where it comes from (the boxes at the cube
    face tangency on W1 at 10⁻⁶ and 10⁻⁸, not a boundary effect), and whether a pointwise
    criterion should join §9.1's.
  - Performance at matched accuracy (§9.2: after CH4.5 and CH7.6); FMM3D over-delivers by
    up to 100× at 10⁻⁸.
  - H3.G needs CH3.2.

## 2026-11-02: CH3.2a Dense
- Done:
  - CH3.2 split into a (Dense), b (Classes) and c (Batched, the measurements per p on the
    three machines), each one reviewable PR; CH3.2a taken as named by the user (off the
    priority list, which ended with CH3.6).
  - `nd_fmm_tables::helmholtz::dense::DenseM2l`: per level and offset the complex M2L as one
    2n × n column-major matrix [A_r; A_i], column j Rotation's M2L of e_j in f64
    (`HelmholtzTables<f64>`), rounded to T; `select` (the levels within a byte budget from
    the finest up), `level_bytes`, `m2l` (one plane: k ascending over 2n rows; two planes:
    one pass, the four real products combined per k).
  - `nd_fmm_exec::helmholtz::{HelmholtzM2l, DEFAULT_DENSE_BUDGET}`,
    `HelmholtzOperator::{with_m2l, m2l_choice, m2l_on, dense_bytes}`,
    `HelmholtzFmmBuilder::{m2l, dense_budget}`: Dense on the levels that fit, RCR on the
    others, per pair in the kernel's `m2l` (no driver change, `batched_m2l` stays `None`).
  - `nd-fmm-validate`: the `helmholtz_m2l` example (per p, Dense against Rotation per pair),
    `helmholtz_accuracy`'s `--m2l` and `--dense-budget`. Report
    `fmm-validate/results/helmholtz-ch3-2a.md`; record `docs/helmholtz/tasks/CH3.2a.md`.
- Tests: `fmm-tables/tests/helmholtz/dense.rs` (every offset of levels 2–4 for five k̂
  against Rotation, at most 3.7e-14 per unit of conditioning in the FMM-weighted measure,
  bound 2e-13; a sample against `rcr`; columns bit for bit Rotation of e_j; vectors; one
  plane against two with Im = 0; f32 the f64 tables rounded; `select`; refusals);
  `fmm-exec/tests/helmholtz/dense.rs` (the operator pair by pair against Rotation within
  1e-14, 7.2e-16 measured; the budget; a zero budget bit for bit Rotation);
  `tests/helmholtz_fmm.rs` `check_dense` on two scenarios (the FMM within 1e-14 of
  Rotation, 7.9e-16 measured, and the direct-sum bound; 2 threads, pair by pair and the
  one-rank FMM bit for bit; the finest level alone). One-rank debug run 46 → 61 s on the
  M6, 7 s in release.
- Runs (M6, release, one rank, one thread, BLAS threads 1, every launch behind a quiet
  gate): `helmholtz_m2l` at p = 3–20, two launches:
  Dense faster per pair to p = 5 (2.5–2.7× at p = 3), level at 6–7, 0.42× at p = 12 and
  0.22× at p = 20 (memory-bound: 2 (p + 1)⁴ values per pair); tables 21 MB at p = 7, 331 MB
  at 15, 983 MB at 20 per level, built in 0.02–1.4 s. `helmholtz_accuracy --m2l` both orders
  on W1 at kD = 30 and 100, the W4 cube at kD = 10 and W3 at kD = 30, ε = 10⁻³ and 10⁻⁶:
  Dense 0.97–1.03× Rotation's evaluation time at p = 7 (the cube and W3 at 10⁻³), 1.5–2.6×
  above, the errors Rotation's to the printed digits, each strategy's checksum the same in
  both launches. The first, ungated runs had timed §2 on a `helmholtz_accuracy` built before
  the one-pass chain (1.4–4.6×); rerun at the user's question about a quiet machine.
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
  `cargo doc`; `cargo test` (1,137) and `--workspace` (1,219); `helmholtz_fmm` in release at
  one rank; the MPI list at 2 and 4 ranks, 26 of 26 (`helmholtz_fmm` 75 and 72 s;
  `mpi_exec`, unchanged, at 2 ranks hit the script's local 300 s default at opt-level 0 and
  passed in 298 s with `RUN_TIMEOUT=900`, CI's limit). A self-review by a subagent: no code defect; its
  points taken (the debug runtime, the plan and report wording, tighter tolerances, a
  length refusal test, no f64 build without a dense level, example overflow). Not run:
  locust and Kathleen (CH3.2c's); D9 (Laplace untouched); the licence check (no dependency
  change; `fmm-validate/Cargo.toml` gains an `[[example]]`).
- Decisions: none taken. Questions for sign-off (the PR): 1. Dense stays opt-in, no Auto
  rule until CH3.2c; 2. Dense's two-plane chain is what CH3.2c's Batched reproduces bit for
  bit or declares within rounding; 3. `DEFAULT_DENSE_BUDGET` 1 GiB per rank, no node budget. Signed
  off 2026-11-02, the user, after the merge: "i agree with the recommendations" (1–3 as
  recommended).
- Laplace: not touched (no Laplace file, no driver; `nd-fmm-tables` gains a submodule of
  `helmholtz` only).
- Follow-ups:
  - CH3.2b (Classes): 16 class tables per level, about 20× less to read per level.
  - CH3.2c (Batched): where dense tables can pay, read once per block of targets.
  - The M2L y-blocks of `HelmholtzTables` are still stored for a level that runs Dense.

## 2026-11-02: CH3.2b Classes
- Done:
  - CH3.2a's sign-offs recorded first (8693987; the user, after #171 merged: "i agree with
    the recommendations").
  - `nd_fmm_tables::helmholtz::classes`: `CubeTransforms` (Oⁿ(P) of the orthonormal
    coefficients for the 48 elements of O_h: rotations factored into quarter turns about z
    and y, the y-block of π/2 from `orthonormal::rotation::y_blocks` at cos 0, sin 1
    exactly; Oⁿ(P) = (−1)ⁿ Oⁿ(−P) for improper P; the 16 elements that fix the z-axis exact
    signed permutations, the 32 others dense per-degree blocks), and `ClassM2l` (per level
    the 16 class matrices by `DenseM2l`'s build, bit for bit its matrices of the
    representatives; per pair O(Pᵀ), Dense's chain into zeroed scratch, O(P) added;
    `select` from the finest level up with the transforms charged; `ClassScratch`).
    `helmholtz::dense`'s build and chain moved into shared helpers, the same operations.
  - `nd_fmm_exec::helmholtz`: `HelmholtzM2l::Classes` (`with_m2l` within the dense budget,
    `m2l_on`, `class_bytes`, the class scratch per thread), the builder's `dense_budget`
    covering both.
  - `nd-fmm-validate`: `helmholtz_m2l` with Classes (all offsets, the z-axis and moving
    offsets apart, the transforms alone, bytes and build), `helmholtz_accuracy --m2l
    classes` (`Row::m2l`). Report `fmm-validate/results/helmholtz-ch3-2b.md`; record
    `docs/helmholtz/tasks/CH3.2b.md`.
- Tests: `fmm-tables/tests/helmholtz/classes.rs` (**Y**_n(P x̂) = Oⁿ(P) **Y**_n(x̂) for all 48
  P at p = 12, 2.2e-15; orthogonality, the homomorphism, the z-axis elements' structure
  including the x–y exchanges, −I; every offset of levels 2–4 for five k̂ against Dense,
  3.7e-14 per unit of conditioning within 2e-13; the class matrices and the representatives
  bit for bit Dense; vectors, one plane against two, f32, `select`, refusals);
  `fmm-exec/tests/helmholtz/dense.rs` (pair by pair against Rotation and Dense, 5.6e-15
  within 5e-14; the budget; a zero budget bit for bit Rotation); `tests/helmholtz_fmm.rs`
  `check_tables` for Dense and Classes on two scenarios (Classes 2.4e-16 of Rotation's output
  within 1e-14; 2 threads, pair by pair, the one-rank FMM bit for bit; the finest level
  alone). One-rank debug run 61 → 69 s on the M6.
- Runs (M6, release, one rank, one thread, BLAS threads 1, both examples rebuilt first, the
  launches started after the user confirmed the machine quiet, every launch gated, none
  void): `helmholtz_m2l` at p = 3–20 twice: Classes 1.27–1.31× Rotation's speed at p = 3,
  level at 5, 0.71–0.75× at 7, 0.22× at 20; 0.48–0.51× Dense's at p = 3 (transforms about
  half the pair), 0.86–1.00× from p = 12 (6–11 %); tables 1.2, 18 and 53 MB at p = 7, 15,
  20 (Dense 21, 331, 983), built in at most 0.07 s. `helmholtz_accuracy --m2l` in both orders
  on CH3.2a's cases: Classes 1.23–1.25× Rotation's evaluation on the W4 cube at 10⁻³ and W3,
  1.7–3.0× on W1 and at 10⁻⁶, 1.07–1.42× Dense's; errors Rotation's to the printed digits,
  checksums the same in both launches.
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
  `cargo doc`; `cargo test` (1,156) and `--workspace` (1,238); the MPI list at 2 and 4 ranks,
  24 of 24 (`helmholtz_fmm` 62 and 49 s); after the review's fixes again format, workspace
  Clippy, `nd-fmm-exec`'s `helmholtz` tests, `nd-fmm-tables`' tests and the docs. A
  self-review by a subagent: no blocking finding; its points taken (the plan brought in line
  with the code, the x–y exchange test, recorded measurements, doc wording, a test constant
  from the degrees, the example's transposes hoisted out of the timed loop). Not run: locust
  and Kathleen (CH3.2c's); D9 (Laplace untouched); the licence check (no dependency change).
- Decisions: none taken. Questions for sign-off (the PR): 1. Classes stays opt-in, no Auto
  rule until CH3.2c; 2. Classes shares Dense's budget, the transforms counted; 3. whether
  §3.15 should state the orthonormal transforms at its next version bump (they follow from
  §3.12 and §3.15 as they stand); 4. the correction of CH3.2a's "bound by memory" (the
  arithmetic binds per pair), left in this report rather than in CH3.2a's. Signed off
  2026-11-02, the user: "i agree with the recommendations" (1: opt-in; 2: the shared budget,
  CH3.2c's rule decides the levels; 3: §3.15 at its next bump, not now; 4: the correction
  here, CH3.2a's report unchanged).
- Laplace: not touched (no Laplace file, no driver; `nd-fmm-tables` gains a submodule of
  `helmholtz`, Laplace's `symmetry` used, not changed).
- Follow-ups:
  - The dense transforms on the compact y-block with two signed permutations: about half
    their multiply–adds ((n + 1)² + n² of (2n + 1)² entries are non-zero).
  - CH3.2c: the batched M2L, where tables can pay; Classes' tables could carry it to
    degrees where Dense's do not fit if the transforms batch too.

## 2026-11-02: CH3.2c Batched, and the measurements per p
- Done:
  - Decisions before the work (the user, 2026-11-02): Helmholtz's own block, not the
    two-plane case of `driver::m2l_block` ("Own Helmholtz block"); Dense's tables in split
    planes, the two-plane chain Dense to rounding ("Split planes, 2n²").
  - `nd_fmm_tables::helmholtz::batched::BatchedM2l`: Dense's matrices re-laid as A_r and
    A_i, each n × n column-major, bit for bit Dense's entries; Dense's `select` and bytes.
  - `nd_fmm_exec::helmholtz`: `HelmholtzM2l::Batched`, `batched_bytes`,
    `with_m2l_mul_add`/`m2l_mul_add` and the builder's `m2l_mul_add`; the crate-private
    `src/helmholtz/batched.rs`: the M2L level call by blocks of `M2L_BLOCK_TARGETS` on
    `Execution::blocks` with `nd_fmm_simd::MatrixKernel` (P2P's ISA), two calls per offset
    for real multipoles, four for complex ones (L_r negated around the A_i M_i call), and the
    pair body with the same calls. `driver.rs`, `nd-fmm-simd` and Laplace unchanged.
  - `nd-fmm-validate`: `helmholtz_m2l` with Batched, separate and fused (the operator's calls
    on a block of 32 pairs per offset); `helmholtz_accuracy --m2l batched,batched-fused`.
    Report `fmm-validate/results/helmholtz-ch3-2c.md`; record `docs/helmholtz/tasks/CH3.2c.md`.
- Tests: `fmm-tables/tests/helmholtz/batched.rs` (the planes Dense's halves bit for bit on
  every offset of levels 2–4 for five k̂; bytes and `select`; f32; refusals);
  `fmm-exec/tests/helmholtz/dense.rs` (pair by pair on every offset of levels 2–4: Dense
  bit for bit with real multipoles, 7.4e-16 with complex ones, fused 6.9e-16, within
  `BATCHED_BOUND` 1e-14; the same bits on every ISA in both modes; the budget; a zero budget
  Rotation bit for bit); `tests/helmholtz_fmm.rs` `check_tables` with Batched on two scenarios
  (Rotation's output within 7.6e-16, Dense's bit for bit with real multipoles and within
  3.3e-16 with complex ones; 2 threads, pair by pair, two vectors through the block against
  the pair body, the one-rank FMM bit for bit; the fused mode within 7.6e-16 of Rotation and
  its one-rank FMM). One-rank debug run 69 → 122 s on the M6.
- Runs (release, one rank, one thread, BLAS threads 1; the M6 behind the quiet gate after
  the user's go-ahead, one void launch repeated; locust; Kathleen job 618018):
  `helmholtz_m2l` at p = 3–20 twice: fused Batched 1.84×, 1.77× and 4.52× Rotation's speed
  per pair at p = 7 with two planes on the M6, locust and Kathleen, level at p = 10 on the
  M6 and locust, between 15 and 18 on Kathleen; separate Batched 0.99–1.25× Dense's speed on
  the M6, 2.8–8.5× on Kathleen. `helmholtz_accuracy` on CH3.2a's cases in both orders:
  fused Batched 0.72–0.74×, 0.78–0.82× and 0.39–0.42× Rotation's evaluation on the W4 cube
  at 10⁻³ and W3; 1.27–2.76× on the M6 and locust where the levels with tables carry
  p = 15–35, 0.80–1.13× on Kathleen; errors Rotation's to the printed digits, checksums the
  same in both orders.
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
  `cargo doc`; `cargo test` (1,167) and `--workspace` (1,249); the MPI list at 2 and 4
  ranks, 24 of 24 (`helmholtz_fmm` 197 and 148 s at opt-level 0); after the review's fixes
  format, workspace Clippy, `nd-fmm-exec`'s `helmholtz` tests and `helmholtz_fmm` again.
  A self-review by a subagent: no blocking finding; its points taken (two vectors through the
  block, the bounds' measured values, doc wording). Not run: D9 and the Laplace
  bit-identity runs beyond CI's list (no Laplace file, no driver change); the licence check
  (no dependency change).
- Decisions: none taken beyond the two before the work. Questions for sign-off (the PR):
  1. Batched opt-in, no Auto rule here; a per-level rule by p as a follow-up before H3.G;
  2. the fused mode added as an opt-in; 3. the debug test cost; 4. the proposal's §6.2 and
  §10 left as written, the roadmap and record carrying the own block. Signed off
  2026-11-02, the user: "i agree with the recommendations" (1: opt-in, the rule by p a
  follow-up before H3.G; 2: the fused mode kept; 3: the debug cost kept; 4: as stated).
- Laplace: not touched (no Laplace file, no `driver.rs`, `nd-fmm-simd` or `nd-fmm-plan`
  change; the driver's `Columns`, `Execution::blocks` and `M2L_BLOCK_TARGETS` used as they are).
- Follow-ups:
  - The M2L rule per level (question 1): fused Batched below a machine's crossover degree,
    Rotation above, within the budget; with sparse levels (W1) counted. Added to the
    roadmap as CH3.2d at the sign-off, before H3.G.
  - CH3.2a–c are done with this task; H3.G waits for CH3.2d.

## 2026-11-02: CH3.2d The M2L rule per level
- Done:
  - Taken ahead of CH0.6 (the first runnable task in file order once the priority list was
    done) at the user's choice ("CH3.2d").
  - `nd_fmm_tables::helmholtz::batched::BatchedM2l::select_within`: Dense's choice from the
    finest level up among the levels of degree at most a crossover.
  - `nd_fmm_exec::helmholtz`: `HelmholtzM2l::Auto` (fused Batched on the levels of degree
    at most the crossover that fit the budget, Rotation above), `auto_batched_max_degree(isa,
    planes)` (NEON 10 and 12, AVX-512 15 and 15, AVX2 11 and 12, scalar 6 and 8, two planes
    and one), `auto_m2l_mul_add(isa)` (fused, separate for the scalar kernel without a
    hardware fma), `with_m2l_max_degree`, `max_degree`; the named mode kept across
    `with_m2l` and `with_p2p`; the builder's `m2l_max_degree`, the crossover agreed over the
    ranks (all-reduce min), `HelmholtzFmm::m2l_max_degree`.
  - `nd-fmm-validate`: `helmholtz_accuracy` with `auto`, `auto:<d>` and `sweep`
    (`sweep_crossovers`), `Case::m2l_max_degree`, `Case::m2l_mul_add` as an `Option`,
    `Row::m2l_max_degree`; `helmholtz_m2l --isa`; `tools/helmholtz/tasks/ch3-2d-runs.sh`. Report
    `fmm-validate/results/helmholtz-ch3-2d.md`; record `docs/helmholtz/tasks/CH3.2d.md`.
- Tests: `fmm-tables/tests/helmholtz/batched.rs` (`select_within` over degrees, crossovers
  and budgets; `usize::MAX` is `select`); `fmm-exec/tests/helmholtz/dense.rs` (every offset
  of levels 2–4 level by level: fused Batched bit for bit at or below the crossover,
  Rotation bit for bit above; the extremes; the budget; the rule and the mode of each ISA in
  either order of the calls; a named mode kept; the crossovers' order);
  `tests/helmholtz_fmm.rs` `check_auto` (one degree more above the finest level, so the
  clusters' tree splits by degree: Rotation of the same degrees within `DENSE_TOLERANCE`,
  the direct sum, 2 threads, pair by pair, the one-rank FMM bit for bit; the rule's
  crossover agreed); `fmm-validate/tests/helmholtz_accuracy.rs` (Auto below every degree
  Rotation's checksum, above every degree Batched's in Auto's mode; `sweep_crossovers`).
  One-rank debug run of `helmholtz_fmm` 122 → 150 s on the M6.
- Runs (release, one rank, one thread, BLAS threads 1; the M6 gated after the user's
  go-ahead, none void; locust; Kathleen job 618430): `helmholtz_accuracy --m2l
  rotation,auto,sweep` and the reverse on CH3.2a's seven cases and two with real charges,
  on the M6, locust, Kathleen AVX-512 and Kathleen AVX2. With the final constants the
  rule's choice is the best per-level choice on 34 of 36 case × machine rows, 1.001 on one
  (a tie), and 1.106 on one: Kathleen AVX-512, W1 at kD = 30 and 10⁻⁶, a sparse level at
  p = 15 batched (the cube at p = 15 needs Batched, so no degree-only crossover meets both).
  Errors the same for every choice. `helmholtz_m2l --isa` avx2 and scalar on Kathleen,
  scalar on the M6: the fused scalar kernel 2.4–50× slower than Rotation on Kathleen.
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace all-targets;
  `cargo doc`; `cargo test` and `--workspace`; the MPI list at 2 and 4 ranks, 24 of 24;
  after the review's and the mode's changes `helmholtz_fmm` again at 1, 2 and 4 ranks and
  the full set once more. A self-review by a subagent: no blocking finding; its points
  taken (a split by degree in `check_auto`, the named mode across calls, `sweep_crossovers`
  tested, the report's figures, the f32 caveat, the bookkeeping). Not run: D9 and the
  Laplace bit-identity runs beyond CI's list (no Laplace file, no driver change); the
  licence check (no dependency change).
- Decisions: the margin's miss accepted during the work (the user, 2026-11-02, "Accept,
  follow-up"): CH4.0, the sparse-level term, added to the roadmap. Questions for sign-off
  (the PR): 1. Auto as the default of `HelmholtzFmmBuilder`; 2. the scalar kernel's mode;
  3. the debug cost. Signed off 2026-11-02, the user: "i agree with the recommendations"
  (1: Auto the builder's default, switched on this branch, the operator's own default and
  the harness's `Case` Rotation; 2: separate without a hardware fma; 3: kept).
- Laplace: not touched (no Laplace file, no `driver.rs`, `nd-fmm-simd` or `nd-fmm-plan`
  change).
- Follow-ups:
  - CH4.0: the rule's sparse-level term (the roadmap).
  - The crossovers are f64's; f32 takes them unmeasured (D3: f64 until H7).

## 2026-11-02: H3.G Gate
- Done:
  - `/milestone-gate H3`, the first Helmholtz gate. Report `docs/helmholtz/gates/H3.md`: the
    gate condition, all 16 tasks (#158–#174) and their sign-offs, CI on `main`, D1 and D11,
    proposal §9's items, constraint 1 per task, the measurements against §3.5, §5.3, §7,
    §5.7 and §11, corrections C1–C6, recommendations and a retrospective on the loop.
  - The gate met: CH3.6's FMM within ε at all 57 case × ε points (largest 0.63 ε sampled,
    0.43 ε over all targets; Kathleen jobs 617649–617651).
  - Roadmap: H3.G ticked; the status line; D6 signed off; CH0.8b on the calibrated p;
    CH4.0 gains the per-node dense budget, CH4.1 the resident memory at the calibrated
    degrees; CH4.0b (the worst-box concentration) and CH4.0c (the degree rule at
    kD ≈ 1000 and the under-resolved W3) added; a new priority list for H6 (CH0.4, CH6.1,
    CH6.2).
  - Proposal (draft 0.8 kept): C1–C6 applied, with a line in its Appendix A ("Amended at
    H3.G, 2026-11-02").
- Tests: none (documents only).
- Checks: none of cargo's (no code). `tools/roadmap/sync_issues.py --out` parses the
  edited roadmap (a dry run against the issues: H4's issue would change, nothing applied).
  CI on `main`: run-tests passed on #158–#174, except `run-tests-simd (x86_64)`, cancelled
  by its 5-minute limit on #166, #169 and #172; #174's run passed every job.
- Decisions: signed off 2026-11-02, the user: "i agree with the recommendations" (report
  §6): 1. H3 closed; 2. D6, H6 first; 3. C1–C6 applied; 4. CH4.0b and CH4.0c added after
  CH4.0; 5. `run-tests-simd`'s `timeout-minutes` from 5 to 10, in a separate PR; 6. the
  priority list for H6.
- Laplace: not touched (documents only).
- Follow-ups:
  - `run-tests-simd`'s limit, the separate PR of question 5.
  - The retrospective's changes to `/next-task` and `/verify` (a roadmap line for every
    signed-off follow-up; CI job times against their limits) and the debug test time of
    `helmholtz_fmm` (36 → 150 s). `.claude/skills/` is not writable from the session; for
    the user.

## 2026-11-02: CH0.4 S4: plane-wave quadratures per k w_l
- Done:
  - The first task of the H6 priority list. Spike `spikes/pw-quadrature/` (a workspace
    member outside `default-members`; num-complex and rayon from the workspace, a path
    dev-dependency on `spikes/plane-wave`): a parser of FMM3D's Helmholtz tables
    (`hwts_3d_iprec*.txt`, `hnumfour.f`, `hnumphys.f`) with `hwts3e`'s domain lookup,
    precisions and node maps; the kernel and point-to-point chain evaluators; an
    independent generator for any κ = k w (the real-t contour, Gauss–Legendre panels,
    pivoted Gram–Schmidt compression, Bessel-bound α and Fourier counts); the sweeps
    `domains`, `rays`, `levels` and the probe `alpha`; a fixture of five domains cut with
    NIST's notice; `tools/fetch.sh` (FMM3D's sources under `$FMM3D_ROOT`, outside the
    repository). Report `spikes/pw-quadrature/SPIKE_REPORT.md`, results in its `results/`.
  - Findings: FMM3D tabulates its quadratures (437 domains of complex κ up to 16π × 12π,
    5 precisions), it does not generate them; every λ sum meets its stated error to 1.5×
    (5.5× at iprec 4 near 16π, round-off); FMM3D's α counts miss the stated error by up to
    119× at the region's corner, and ε on 11 of 138 reference level rows by up to 1.8×;
    the tables cover every unpruned level of the reference trees with Re κ_l < 16π (only
    levels 2–3 at kD = 500 fall outside); the generator meets ε everywhere measured at
    1.5–1.9× FMM3D's wave values for real κ and 2.4–4.4× for Yukawa and strongly damped κ;
    FMM3D's plane waves stop at boxes of 8 wavelengths, not the 32 of its documentation.
- Tests: `tests/fixture.rs` (the parser, the lookup on all 437 rectangles, the λ sums
  within 1.5× the stated error at three points of each fixture domain, the grid sums
  against term-by-term evaluation, the untruncated chain against the kernel at t − s to
  10⁻¹³, the Laplace limit against `spikes/plane-wave`'s §3.14 tables);
  `tests/generator.rs` (ε on the grid, off it within 2ε, the chain within 2ε, real t,
  converged panels; the regression κ of the first count rule); `tests/fmm3d_full.rs`
  (ignored: all 437 × 5 tables). Debug run on the M6: fixture 18 s, generator 13 s.
- Checks: `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo test` (742 s) and `--workspace` (1,320 s); `cargo doc`; `cargo
  check --workspace --all-targets`; `cargo deny --locked check licenses`; no fftw-sys.
  After the self-review's changes the spike's format, Clippy and tests, default and
  ignored, again. Not run: the MPI list and D9 (no MPI crate, no Laplace path, no
  dependency of a default member changed). A self-review by a subagent: one blocking
  finding, the fixtures' NIST notice cut to 5 of its lines (fixed: the whole notice and
  a dated change note); the rest taken (the report's wording on α, pruned counts and
  ratio ranges; `results/alpha.md`; the generator's errors at the levels; its bounds
  documented; the tests' tolerances recorded).
- Decisions: questions for sign-off (the PR): 1. CH6.1's quadratures from FMM3D's tables
  (iprec 1–3) extracted with NIST's notice, or from the generator: signed off 2026-11-03: "i would like to revert my request not to use the nist tables and go vack to your earlier plan", FMM3D's tables
  (an earlier answer that day, the generator, withdrawn); 2. the
  α counts by measurement, not from `hnumphys`; 3. the proposal's "32 wavelengths"
  corrected to 8 (§5.3, §9.2, §11, §13): 2 and 3 signed off 2026-11-03, "yes to 2 and 3";
  the proposal corrected in this PR, marked "amended at CH0.4".
- Laplace: not touched (a new spike crate; the root manifest's `members` and one lock
  entry).
- Follow-ups:
  - CH6.1's line in the roadmap carries S4's recommendation, subject to the sign-offs.
  - The generator returns its best quadrature at its bounds without saying so; CH6.1
    checks the result if it uses it (report §4).

## 2026-11-03: CH6.1a The quadratures
- Done:
  - The first task of CH6.1 (priority list item 2), split on this branch into CH6.1a (the
    quadratures), CH6.1b (the pair chain, with a CONVENTIONS §3.15 subsection for
    sign-off) and CH6.1c (merge and shift in the FMM).
  - `nd_fmm_tables::helmholtz::plane_wave::quadrature`: FMM3D's quadratures for iprec 1–3
    (`hwts_iprec{1,2,3}.txt`, 437 domains each, 32,574 nodes, 1.68 MB; NIST's notice and
    a dated change note kept), written by the new `tools/fixtures/helmholtz_pw_quadrature.sh`
    from FMM3D v2.1.0 and parsed on first use; `hwts3e`'s lookup (`domain_of`,
    `rectangle`, `Precision::for_tolerance`; negative and non-finite parts refused) and
    node maps; `Quadrature::new(κ, precision)` with α and Fourier counts not FMM3D's but
    S4's Bessel bound for complex tₖ (share e/(4s) of the stated error, the corner
    ρ = 4√2 resolved, the chain's aliasing covered); `bessel_j_norms`, |J_m| of complex
    argument by Miller's recurrence normalised by e^{iz} at Im z ≤ 0.
  - `spikes/pw-quadrature/examples/counts.rs` (a path dependency on `nd-fmm-tables`):
    every value bit for bit FMM3D's files, the node maps the spike's to 10⁻¹⁵, the counts
    against FMM3D's. Record with the results: `docs/helmholtz/tasks/CH6.1a.md`.
- Tests: `fmm-tables/tests/helmholtz/plane_wave_quadrature.rs`: the data (rectangles,
  types, totals, the fixture domains' first and last nodes), the lookup on every rectangle
  and outside, the node maps and the λ sum within 1.5× the stated error, |J_m| against the
  trapezoid (|z| to 380) and its tails against the power series, the counts at the
  fixture domains' centres (debug), determinism; ignored: the kernel at nine points of every
  domain and precision and the chain at every centre (worst 1.08, 1.19, 1.50 and 0.98,
  0.72, 1.18 × the stated error at iprec 1–3, bounds 2 and 3), and S4 §5's reference
  levels. Debug: the new tests 10.8 s, the crate's run 41 s with its build on the M6.
- Checks: ran `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo doc` (one warning, a link, fixed); `cargo test` and `--workspace`;
  `cargo check --workspace --all-targets`; `cargo deny --locked check licenses`; after the
  review's fixes format, workspace Clippy, `cargo doc` (clean) and `cargo test -p
  nd-fmm-tables` again; `cargo test -p nd-fmm-tables --release --test helmholtz plane_wave
  -- --ignored` (380 s; before the review's fixes, which changed only tests, the docs and
  the guard of `bessel_j_norms` below |z| = 10⁻¹⁵⁰, outside the counts' arguments);
  the spike's Clippy and `examples/counts.rs`. Not run: the MPI list and D9 (no MPI crate,
  no Laplace path). A self-review by a subagent: nothing blocking; its points taken (the
  link, the plan's text, the sweep's results recorded, the range of `bessel_j_norms`, the
  last nodes and the Bessel tails tested).
- Decisions: none. The split of CH6.1 into a/b/c (this branch).
- Laplace: not touched (a new module of `nd-fmm-tables`; `plane_wave` and every Laplace
  path unchanged).
- Follow-ups:
  - CH6.1b: the pair chain and the convention, for sign-off (the roadmap).
  - CH6.2: whether fewer waves than the corner's would do (a sentence in CH6.2's line).

## 2026-11-03: CH6.1b The generator
- Done:
  - The second task of CH6.1 (priority list item 2), split on this branch: CH6.1b became
    the generator (this task), the pair chain with its CONVENTIONS §3.15 subsection moved
    to CH6.1c (sign-off), merge and shift renamed CH6.1d. The pair chain, the generator
    and the convention together came to about 1,800 lines in two crates.
  - `nd_fmm_ref::helmholtz::plane_wave` (f64, a builder of quadratures): `generate(κ, ε)`,
    S4's generator for any κ = k w with Re κ, Im κ ≥ 0 (the contour of real t, composite
    Gauss–Legendre, column-pivoted Gram–Schmidt with refitted weights, α and Fourier
    counts by the Bessel bound), in the spike's order of operations with its own
    Gauss–Legendre rule and Jₙ; `Quadrature` with `evaluate(u)` and `kernel_error()` (the
    largest |Q − G| on the region's grid); `kernel`; `Shortfall { error, bounds }` with
    `Bound::{Floor, Panels, Compression, Tightening}`, where the spike returned silently
    at its bounds.
  - `spikes/pw-quadrature/examples/generated.rs` (the spike gains `nd-fmm-ref`): the port
    against the spike's `generate`, every λₖ, tₖ, wₖ, Nₖ and Fₖ bit for bit at all 35 κ × ε
    of the spike's tests (14 s in release). Record: `docs/helmholtz/tasks/CH6.1b.md`.
- Tests: `fmm-ref/tests/helmholtz/plane_wave.rs`: S4's checks (ε on the grid, 2ε at 200
  seeded points off it, 2ε in the point-to-point chain, every tₖ real, no shortfall) at
  its five debug cases, and ignored at its full set (9 κ × 3 ε and 3 regression cases);
  determinism bit for bit; the κ panic. Unit tests: the panels converge; a forced panel
  cap and ε below the floor reported (`Floor`, `Panels`, `Tightening`); no shortfall when
  ε is met; Jₙ against the trapezoid; Gauss–Legendre on polynomials. `Bound::Compression`
  has no test of its own (no cheap case reaches the compression's floor). Debug on the
  M6: the helmholtz test binary 21.2 → 22.2 s, the lib's 0.01 → 24.7 s (the forced-bound
  test, ten grid sums of the generator's give-up path).
- Checks: ran `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo doc`; `cargo check --workspace --all-targets`; `cargo deny --locked
  check licenses`; no fftw-sys in the default members' tree; `cargo test` (744 s) and
  `--workspace` (1,019 s), all passed. After the self-review's fixes (tests and docs
  only) Clippy, `cargo doc` and `cargo test -p nd-fmm-ref` again; the ignored release tests
  (`cargo test -p nd-fmm-ref --release --test helmholtz plane_wave -- --ignored`, 23.5 s);
  the spike's Clippy and `examples/generated.rs`, both again on the final branch. Not run: the MPI list and D9 (no MPI crate,
  no Laplace path). A self-review by a subagent: nothing blocking in the code (the
  arithmetic token for token the spike's, the shortfall's bookkeeping read-only); its
  points taken (the by-hand runs recorded, two doc bounds corrected, determinism by bits
  with tₖ, the tests' measures named, the counts' sums tested, the plan's API names).
- Decisions: none. The split of CH6.1b (this branch).
- Laplace: not touched (a new module of `nd-fmm-ref`; a doc line of
  `nd_fmm_tables::helmholtz::plane_wave` for the renamed tasks).
- Follow-ups:
  - CH6.1c: the pair chain and its convention, for sign-off, tested with FMM3D's and this
    generator's quadratures (the roadmap).

## 2026-11-03: CH6.1c The pair chain
- Done:
  - The third task of CH6.1 (priority list item 2): `nd_fmm_tables::helmholtz::plane_wave::pair`,
    `PlaneWaveLevel<T>`, one level's exponential M2L in the orthonormal basis and stored form
    of CONVENTIONS §3.15, built in f64 (rounded to T) from CH6.1a's `Quadrature` or any
    `Nodes` (CH6.1b's generated ones): the factors Pₖ(n, m) = i⁻ⁿ cₙₘ 𝒫̄ₙᵐ((s/κ) iλₖ,
    (s/κ) tₖ; s²) (`harmonic_factors`, the solid normalised Legendre polynomials, finite as
    κ → 0), the steps (into a frame by Oⁿ(Q), modes, waves, shifts, sums, local, back by
    Oⁿ(Q)ᵀ) and the pair `m2l` along any of §3.14's six directions, in `HelmholtzTables`'
    units and slices (one or two multipole planes). The waves represent r_l φ̃ itself (e^β on
    each conversion). `classes::rotation_blocks` (pub(crate)): Oⁿ of one cube rotation,
    `CubeTransforms`' blocks bit for bit, so the frames need not build all 48.
  - CONVENTIONS §3.15 "Exponential M2L" (unversioned, for sign-off), and
    `tools/fixtures/check_3_15_plane_wave.py` (mpmath, 30 digits): the representation
    hₙ Yₙᵐ = 1/(iⁿ⁺¹κ) ∫∫ Yₙᵐ(ŝ) e^{iκŝ·u} up and down, the solid recursion, the plane-wave
    expansion at complex ŝ, and the stored forms, for real, complex and imaginary κ.
  - The degree study (`degree_study`, ignored; docs/helmholtz/tasks/CH6.1c.md, "Results"):
    the quadrature represents a degree-p multipole of in-box charges to its error only
    where p resolves it; below, the waves are a truncated series in λ and the quadrature
    errs on the tail, more for the finer precisions. At the FMM's degrees some precision
    keeps the chain within about 1–2.3× RCR against the direct sum (iprec 3 at p ≤ 16,
    iprec 2 at p = 20–24), but `hwts3e`'s precision from ε alone does not (ε = 10⁻⁸,
    iprec 3, p ≈ 24: 14–25×).
- Tests: `fmm-tables/tests/helmholtz/plane_wave_pair.rs`: against RCR (`HelmholtzTables::m2l`)
  by P2M of charges at the source box's corners, centre and seeded points and L2P at 27
  target points, box widths, at degrees that resolve the multipole (base 20, 36, 60 for
  iprec 1–3, plus ⌈0.9 |κ|⌉), every offset along `Direction::of` and every merge-and-shift
  direction, real k (one and two planes), complex and strongly damped k, levels 2–9 (κ from
  40 to 0.08 + 0.16i): worst 0.76× the stated error (bound 3×), generated quadratures 0.07 ε
  (bound 3ε); debug sample 11 s, release ignored 36 s. The factors against the real
  harmonics, homogeneity, shifts composing, frames round trip, the up and down waves
  against M2P, the panics.
- Checks: ran `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo doc`; `cargo test` (12 min 55 s) and `--workspace` (16 min 49 s),
  all passed (before the review's fixes, which changed only nd-fmm-tables' tests, a unit
  test and docs); on the final tree format, Clippy default and workspace, `cargo doc` and
  `cargo test -p nd-fmm-tables` (41 s wall, the helmholtz binary 13.1 s, of which the new
  tests 11 s); the ignored release tests (`cargo test --release -p nd-fmm-tables --test
  helmholtz plane_wave_pair -- --ignored`, 36 s, and `degree_study`); `uv run
  tools/fixtures/check_3_15_plane_wave.py`, all passed. Not run: the MPI list and D9 (no
  MPI crate, no Laplace path). A self-review by a subagent: nothing blocking in the code
  (signs, frames, layouts and units checked by hand); its points taken (panic tests for
  the slice lengths and a specific κ message, `rotation_blocks` tested against
  `CubeTransforms` bit for bit, the convention's bound sentence, the record's wording and
  the check's run recorded); left for CH6.1d: f32's range (the factors and e^β are folded
  into the tables, |Pₖ| up to about 10³⁴ at iprec 3), and the exact κ = 2k̂ comparison of
  `PlaneWaveLevel::new`.
- Decisions: three sign-offs, all 2026-11-03, "as recommended": (1) the convention, as
  written; (2) the acceptance as tested at resolving degrees; (3) CH6.1d pairs each level's
  quadrature with its degree, the coarsest precision within about 1.1× RCR's error against
  the direct sum, Rotation where none is (CH6.1d's roadmap line).
- Laplace: not touched (new Helmholtz modules of `nd-fmm-tables` and one pub(crate)
  function in `helmholtz::classes`; no Laplace file changed).
- Follow-ups:
  - CH6.1d: merge and shift, and the quadrature chosen per level with p_l and ε by
    measurement (a sentence in CH6.1d's line).

## 2026-11-03: CH6.1d Merge and shift in the FMM
- Done:
  - The fourth task of CH6.1 (priority list item 2), split on this branch into merge and
    shift in the FMM (CH6.1d) and the quadrature per level by measurement (CH6.1e), about
    2,000 lines in three crates together.
  - `nd_fmm_tables::helmholtz::plane_wave::merge`: `MergeLevel` (a level's `PlaneWaveLevel`
    with the merge's source shifts slot → parent, 104 tables shared by (rotated offset, up
    or down), and child shifts parent → child, in §3.14's geometry), `PlaneWaveM2l`, `shift`
    and `add`; `precision_for_degree` and `select`, each level's precision from its degree
    where κ_l lies in the tables, provisional from CH6.1c's degree study (iprec 1 to p = 8,
    2 to 12, 3 to 16, Rotation above). `PlaneWaveLevel::bytes`.
  - `nd-fmm-exec`: `HelmholtzM2l::PlaneWave` (opt-in), `PlaneWavePrecision` (`Rule` or
    `PerLevel`), `with_plane_wave_precision`, `plane_wave_precision(level)`,
    `plane_wave_bytes`, `with_plane_wave_boxes`, `HelmholtzFmmBuilder::plane_wave_precision`;
    the level call `src/helmholtz/operator_plane_wave.rs`, Laplace's order in scalar loops on
    the driver's `Execution` (no Laplace file changed); the pair body CH6.1c's translation
    along `PlaneWaveTables::pair_direction`.
- Tests: `fmm-tables/tests/helmholtz/plane_wave_merge.rs` (the shifts' factorisation on
  every direction, slot and child, 7.5e-14 relative against 1e-12; the shared tables bit
  for bit; the rule; `build`); `fmm-exec/tests/helmholtz/plane_wave.rs` (the precisions by
  the rule and named; the pair body bit for bit `PlaneWaveLevel::m2l`, one and two planes,
  two vectors); `check_plane_wave` in `tests/helmholtz_fmm.rs` on two scenarios (one and
  two multipole planes): the direct sum (1.000× and 1.013× Rotation's error, printed), the
  pair path within 1e-14 (2.2e-16 in release on every level; in debug builds of a tree
  with waves on several levels the finest level's alone), 2 threads and the one-rank FMM
  bit for bit, two vectors, named precisions (none on every level Rotation bit for bit).
  Debug cost about 27 s of the one-rank `helmholtz_fmm` run on the M6.
- Checks: ran `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo doc`; `cargo test` (19 min 16 s) and `--workspace` (23 min 57 s), all
  passed; the MPI list at 2 and 4 ranks (`run-mpi-tests.sh`, every executable passed;
  `helmholtz_fmm` 276 s and 249 s, `mpi_exec` 350 s and 430 s); `helmholtz_fmm` in release
  at one rank (21.7 s). After the self-review's fixes (docs, `plane_wave_bytes`'s pair
  scratch): Clippy and `cargo doc` of both crates, the MPI list (built after them) and
  `tests/helmholtz` `plane_wave` again. Not run: D9 (no Laplace path changed). A self-review
  by a subagent: nothing blocking (offsets, up and down halves, the accumulator order, the
  layouts and the level k̂ checked against §3.14 and Laplace's level call); its points taken
  (the pair scratch in `plane_wave_bytes`, docs of `m2l_on`, the panics and f64, the
  plan's file name, the release run recorded).
- Decisions: none. The split of CH6.1d into d/e (this branch).
- Laplace: not touched (new Helmholtz modules of `nd-fmm-tables` and `nd-fmm-exec`;
  Laplace's plane-wave geometry and the driver's `Execution` used, not changed).
- Follow-ups:
  - CH6.1e: the precision rule by the FMM's errors on CH3.1c's cases, CH6.1's 1.1×
    Rotation asserted (the roadmap).
  - f32 under `PlaneWave` is untested and not refused (factors to about 10³⁴): D3 and
    CH7.1 (§3.15 "Precision and range", f64 only until then).

## 2026-11-03: CH6.1e The quadrature per level, measured
- Done:
  - The fifth and last task of CH6.1 (priority list item 2): the precision rule of
    `HelmholtzM2l::PlaneWave` by the FMM's own errors. `nd_fmm_tables::helmholtz::plane_wave::merge`:
    `precision_for_tolerance` (iprec 2 for ε ≥ `PLANE_WAVE_MIN_TOLERANCE` = 10⁻⁶, none
    below), `precision_for_degree` (named degrees: iprec 2 to `MAX_PLANE_WAVE_DEGREE` = 15,
    the calibrated plateau at 10⁻⁶), `select(k̂₀, degrees, tolerance)`, `RULE_PRECISION`; the
    provisional degree rule of CH6.1d replaced. `nd-fmm-exec`:
    `HelmholtzOperator::with_plane_wave_tolerance`, which `HelmholtzFmmBuilder` sets from
    `Degrees::Tolerance`.
  - `nd-fmm-validate`: `helmholtz_accuracy::{Case::plane_wave, Row::plane_wave}`, the
    example's `--m2l planewave|planewave:<q>|planewave-scan` and its "÷ Rotation" column;
    `tools/helmholtz/ch6-1e-runs.sh`; the report `fmm-validate/results/helmholtz-ch6-1e.md`.
  - The scan (the M6): each level with a quadrature at iprec 1, 2 and 3 alone on CH3.1c's
    matrix and at 10⁻⁴, 10⁻⁵, 10⁻⁷. The precision follows ε, not p or κ_l: iprec 1 misses
    1.1× Rotation's from 10⁻³ (1.145×), iprec 2 holds from 10⁻³ to 10⁻⁶ (worst 1.044×) and
    misses from 10⁻⁷, iprec 3 misses on the clustered trees' deep levels (1.116× at 10⁻⁷,
    1.76× at 10⁻⁸, κ_l ≤ 0.08). The rule within 1.070× on 87 cases; every level at
    ε < 10⁻⁶ left to Rotation.
- Tests: the rule in `fmm-tables/tests/helmholtz/plane_wave_merge.rs` and
  `fmm-exec/tests/helmholtz/plane_wave.rs` (by tolerance, by degree, the plateau);
  `check_plane_wave` in `fmm-exec/tests/helmholtz_fmm.rs` now asserts 1.1× Rotation's
  (`PLANE_WAVE_RATIO`; 1.000× on both scenarios); `check_plane_wave` in
  `fmm-validate/tests/helmholtz_accuracy.rs` on W1 at kD = 10 and W4's clusters. Debug cost
  (a loaded M6): the harness test 36 s (26 s before), `check_plane_wave` 47 s of
  `helmholtz_fmm` (27 s).
- Checks: ran `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo doc`; `cargo test` (705 s) and `--workspace` (1,094 s), all passed;
  the MPI list at 2 and 4 ranks (`run-mpi-tests.sh`, every executable passed;
  `helmholtz_fmm` 176 s and 153 s); `tests/helmholtz_accuracy.rs` in release. One-rank
  debug times: `helmholtz_fmm` 188 s (about 177 s after CH6.1d), `helmholtz_accuracy` 31 s
  (26 s), `fmm-exec`'s `tests/helmholtz` 30 s. Not run: D9 (no Laplace path changed). A
  first attempt was stopped by Claude Code when the M6 ran out of memory (the large scan's
  22.9 GB point beside a workspace test run); the checks ran again alone. A self-review by
  a subagent: one blocking defect fixed (the harness test asserted waves at 10⁻⁸, where the
  rule takes none), numbers in docs and the report corrected, a timeout around the
  script's `mpirun`.
- Decisions: the PR's four questions, signed off 2026-11-03 (the user: "1–4 as recommended"): (1)
  the acceptance as read (the two large cases at 10⁻⁸ left out, Rotation there; asserted on
  the tests' small scenarios, the matrix in the report); (2) Rotation below 10⁻⁶, no κ
  guard for iprec 3; (3) CH6.1f before H6.G, after CH6.2 (priority list item 4); (4) the
  waves buffer bounded and counted in the node budget before CH6.2's times.
- Laplace: not touched (Helmholtz modules of `nd-fmm-tables` and `nd-fmm-exec`, and
  `nd-fmm-validate`; no Laplace file changed).
- Follow-ups:
  - CH6.1f: quadratures for ε < 10⁻⁶ matched to the degree (a new roadmap task before
    H6.G).
  - CH6.2: the times of the rule's iprec 2 against Rotation and the table strategies (the
    report's §7: 0.25–0.65 of Rotation's evaluation at 10⁻⁶ on a loaded M6), and the waves
    buffer bounded and counted in the node budget first (9.0–11.8 GB under the rule on the
    large cases; a sentence in CH6.2's line).
  - The scan's level 6 of W3 at kD = 100 at iprec 3 (22.9 GB of waves) swapped and the run
    after it ran the M6 out of memory: the large scan stopped there, W1 at kD = 500 not
    scanned (the report's §7, §8).

## 2026-11-03: CH6.2a The waves buffer bounded
- Done:
  - CH6.2 (priority list item 3) split on this branch into the bounded waves buffer (CH6.2a)
    and the measurements (CH6.2b), CH6.1e's sign-off 4 putting the bound before any time.
  - `nd-fmm-exec`: the exponential M2L's level call by chunks of whole parents
    (`operator_plane_wave.rs`, `PlaneBuffer`): per chunk the distinct V sources of its
    computed children, listed with a position per box, their waves on the pool, then merge
    and shift over the chunk's parents; the output the same at every bound.
    `HelmholtzOperator::{with_plane_wave_buffer, plane_wave_buffer,
    plane_wave_buffer_bytes, plane_wave_counts}`, `PlaneWaveCounts`, `MIN_BUFFER_BOXES`
    (216); `HelmholtzFmmBuilder::plane_wave_budget` per node,
    `DEFAULT_PLANE_WAVE_NODE_BUDGET` (8 GiB), divided by the ranks per node that `build`
    now agrees (one `split_shared`, one all-reduce, every rank), `HelmholtzFmm::ranks_per_node`.
  - `nd-fmm-validate`: `Case::plane_wave_budget`, `Row::{plane_wave_buffer,
    plane_wave_counts}`, the example's `--plane-wave-budget MB|whole` and rank 0's peak
    resident size; `tools/helmholtz/tasks/ch6-2a-runs.sh`; the report
    `fmm-validate/results/helmholtz-ch6-2a.md`.
  - Kathleen (job 628518, one node): W1 at kD = 500 and W3 at kD = 100 at 10⁻⁶, one checksum
    per case at every bound from the floor to the whole level, at 1 × 40 and 40 × 1. At one
    rank the whole level's waves 8.9 and 11.7 GB (peak 14.6 and 17.1 GB); 4 GiB 1.03× and
    1.04× its time (peak 10.0 and 9.7 GB), 1 GiB 1.05× and 1.11×, 256 MiB 1.34× and 1.43×,
    the floor 13× and 28×. At 40 ranks per node (job 628529, with repeats) the default
    (107 MB per rank) 1.16× and 1.28×, 8 GiB 1.04× and 1.11×, 16 GiB 1.01× and 1.06×.
- Tests: `check_plane_wave_buffer` in `fmm-exec/tests/helmholtz_fmm.rs` (the floor, twice
  the floor and in release no bound bit for bit the default; the floor at 2 threads and
  against the one-rank FMM; the counts agreed over the ranks; on one rank the floor chunked,
  8 chunks against 4 on the clusters); `the_waves_buffer_is_bounded` in
  `fmm-exec/tests/helmholtz/plane_wave.rs` (the sizes and `plane_wave_bytes` at eight
  bounds). One-rank debug `helmholtz_fmm` 195 s on the M6 (188 s before).
- Checks: ran `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo doc`; `cargo test --workspace` (22 min 52 s, before the review's test
  changes) and `cargo test` (20 min 28 s, after them), all passed; the MPI list at 2 and 4
  ranks (`run-mpi-tests.sh`, every executable passed; `helmholtz_fmm` 187 s and 165 s);
  `helmholtz_fmm` and `helmholtz_accuracy` in release. Kathleen jobs 628518 and 628529
  (above; the report's §2–§4). Not run:
  D9 (no Laplace path changed). A self-review by a subagent: no code defect (the chunking,
  the rollback, the offsets and the collectives checked); its points taken (a test that the
  floor chunks, a real middle bound, the counts agreed over the ranks, the byte formula for
  any bound, stale docs, the plan's run text), and the debug run trimmed after the new
  checks took it to 339 s.
- Decisions: signed off 2026-11-04, both as recommended: the default waves budget 8 GiB
  per node (the runs took 4 GiB, the default before; at 40 ranks per node 8 GiB costs
  4–11 % against 16–28 %); the bound not a hard cap (the floor and the positions outside
  it), accepted as documented.
- Laplace: not touched (Helmholtz files of `nd-fmm-exec`, `nd-fmm-validate`; the driver's
  `Execution` used, not changed).
- Follow-ups:
  - CH6.2b: the times at the default budget and the ranks × threads split (a sentence in
    CH6.2b's line).
  - The bound is not a hard cap (the floor of 216 boxes per level, the positions outside
    it), and a chunk's halo is recomputed; a cut by spatial blocks rather than Morton runs
    could lower it if CH6.2b finds the cost matters (the report's §3).

## 2026-11-04: CH6.2b The M2L timed per level
- Done:
  - CH6.2b (priority list item 3) split on this branch into our strategies timed per level
    (CH6.2b) and FMM3D with D8 (CH6.2c), as its line allowed.
  - `nd-fmm-exec`: `HelmholtzOperator::m2l_times`, every M2L level call timed and summed per
    level (two clock reads per call, no value changed; reset with the counts when the
    tables are chosen).
  - `nd-fmm-validate`: `Row::{m2l_seconds, v_pairs, first_evaluate}`, `Case::evaluations`,
    the example's `--levels` (a table per run and level: degree, the method that ran, V
    pairs, seconds, ns per pair) and `--evaluations n`; `tools/helmholtz/tasks/ch6-2b-runs.sh`
    (ABBA, the macOS gate), `tools/helmholtz/tasks/ch6-2b-tables.py`; the report
    `fmm-validate/results/helmholtz-ch6-2b.md`.
  - The M6 (1 × 6) and locust (1 × 72; the large cases also 8 × 9, 72 × 1): at 10⁻⁶ the
    exponential M2L the fastest method on almost every level below the coarsest, 0.19–0.40×
    Rotation's M2L on the M6's cases of 8 × 10⁴ points and more (evaluation 0.27–0.52×
    Auto's), 0.45× and 0.21× on W1 at kD = 500 and W3 at kD = 100 on locust; at 10⁻³ no
    single strategy best (a per-level choice up to 1.32× faster); level 2 9–24× Rotation's
    time at 72 threads (parents split the level call); Batched above Auto's crossover 2–10×
    Rotation's.
- Tests: `check_m2l_times` in `fmm-exec/tests/helmholtz_fmm.rs` (in `check_auto` and
  `check_plane_wave`: an entry per level, none on level 0, a time on every level with V
  pairs, on every rank or none); `check_levels` and two evaluations of one build in
  `fmm-validate/tests/helmholtz_accuracy.rs` (the V pairs against one rank). One-rank debug
  on the M6: `helmholtz_fmm` 196–201 s (195 s before), `helmholtz_accuracy` 41 s (36 s;
  the extra evaluation run); 279–301 s and 64 s on a loaded M6 (load average 7).
- Checks: ran `/verify` on the M6: format; Clippy default, examples and workspace
  all-targets; `cargo doc`; `cargo test` (21 min, passed); `cargo test --workspace` was
  terminated (exit 143) inside the spikes after every default member had passed, so the
  non-default members (nd-fmm-kernels and the spikes) ran on their own and passed; the
  MPI list at 2 and 4 ranks (`run-mpi-tests.sh`, every executable passed; `helmholtz_fmm`
  185 s and 162 s); `helmholtz_accuracy` in release at 1 and 2 ranks. Kathleen's runs
  (job 628611, `matrix` and `large` at 1 × 40, completed, outputs not fetched; `large` at
  4 × 10 and 40 × 1 not submitted) moved to CH6.2c: the login node refused every
  connection from 2026-11-04 10:10. Not run: D9 (no Laplace path). A self-review by a subagent: one
  blocking defect fixed (the macOS gate counted the launch: the M6's run made again), its
  points taken (the per-level seconds' digits, level 0 asserted, the doc paragraph, the
  tables' parsing, the plan as built).
- Decisions: none. The acceptance amended on 2026-11-04 (the user, "yes, go ahead with
  that change"): done on the M6 and locust, Kathleen's runs moved to CH6.2c. dps31 (a
  shared Threadripper 3970X, AVX2 only, loaded at the time) was checked as a substitute
  and not used: it is not Kathleen's AVX-512 class.
- Laplace: not touched (the Helmholtz operator, `nd-fmm-validate`'s Helmholtz harness,
  tools).
- Follow-ups:
  - CH6.2c: the coarse levels' level call at many threads (split below the parent, or a
    rule by the level's boxes) and the per-level choice at 10⁻³, both for D8 (sentences in
    CH6.2c's line).
  - Kathleen's runs (fetch job 628611, `large` at 4 × 10 and 40 × 1, the report's §5):
    a sentence in CH6.2c's line.

## 2026-11-05: CH7.5a The plane-wave kernels
- Done:
  - CH7.5a (priority list item 1) split on this branch into the kernels (CH7.5a), the
    device's `PlaneWave` behind an opt-in setting (CH7.5b) and the measurements with the
    adoption (CH7.5c); Helmholtz's device exponential M2L renamed CH7.5d (the user, 2026-11-05:
    "a/b/c, Helmholtz → d"; constraint 1: "Go ahead").
  - `nd-fmm-kernels`, module `plane_wave`: Laplace's merge and shift (CONVENTIONS §3.14) as
    four launches per level call: `outgoing` (per source and frame the multipole rotated,
    its modes and its up and down waves), `merge` (per accumulator Σ shift × wave over its
    slots in order), `gather` (per incoming block its accumulators summed in order, times
    its child shift), `local` (per target the three frames in order: the sums, the local in
    the frame, rotated back and added). `PlaneWaveTables` (the tables of
    `nd_fmm_tables::PlaneWaveTables` from plain arrays), `PlaneWaveLists`/`PlaneWavePlan`
    (a level call's lists, validated on the host: CSR offsets, every index, distinct local
    columns, the tables' shifts, the 32-bit index range), `PlaneWaveScratch`,
    `PlaneWaveLayout` (`Cube { units }`, 128 units by default on Metal and CUDA; `Cpu`).
    Every chain is the order of the host function it restates, every multiply–add an
    explicit fma; no atomics.
  - `nd-fmm-tables`: read-only accessors `outgoing_powers`, `incoming_powers`,
    `multipole_rotation`, `local_rotation`, `child_shifts` of `PlaneWaveTables`.
- Tests: `fmm-kernels/tests/kernels/translate/plane_wave.rs`: on the full and an adaptive
  region (every seventh box absent, every fifth target without a V row) at p = 3 and 8 in
  f32 and f64, every layout, every step bit for bit a host `mul_add` replica (the
  accumulators and incoming blocks also `shift_add`, `add` and `shift` of the device's
  own buffers), repeated calls bit-identical, four launches; the waves within 11.5 u_T
  (bound 128) and the locals within 18.7 u_T (bound 1024; 110.5 at f64 p = 18) of the
  tables' functions, relative to each block's or column's largest value; the locals
  against Σ `PlaneWaveTables::m2l` per pair within twice the host level call's own
  distance plus 64 u_T (the host's 15–97 u_T at p ≤ 12, 1995 u_T at f64 p = 18: merge and
  shift equals the pair path to rounding that grows with p); one parent's 216 slots into
  its children on levels 2, 9 and 16 within 0.007 of the quadrature's bound E Σ|q| of
  `direct::m2l` at p = 3 and 8 (every p ≤ 20 at most 0.113 in the ignored sweep); the
  refusals (a cube of no unit, a plan of other tables). `arrays_match_the_steps` in
  `fmm-tables/src/plane_wave/tests.rs`. CPU runtime: 3 tests in about 1.3 s, the ignored
  sweep 16 s (release, the M6).
- Checks: ran `/verify` on the M6: format; Clippy default, examples, workspace all-targets
  and `nd-fmm-kernels` with `cpu,metal`; `cargo check` with `cuda`; `cargo doc`; the
  kernels' tests without a feature and on the CPU runtime with the ignored ones;
  `cargo test` (15 min) and `cargo test --workspace` (20.5 min), all passed; the MPI list
  at 2 and 4 ranks (`run-mpi-tests.sh`, every executable passed). Metal (the M6, outside
  the sandbox): the 66 ignored kernel tests passed. locust (H100): Clippy with `cpu,cuda`
  and the 166 kernel tests with `--include-ignored` (77 CUDA) passed, the plane-wave tests
  again after the review's fixes; the CPU runtime's default plane-wave tests 2.6 s on
  Grace. Not run: D9 (no Laplace path changed). A self-review by a subagent: one blocking
  point fixed (a plan validated against tables with more source shifts than a launch's
  would read out of bounds: now refused, tested), its other points taken (32-bit index
  checks, every buffer compared on repeats, f32 at p = 12, docs).
- Decisions: none. The proposal amended at CH7.5a (signed off 2026-11-05 on PR #187,
  "Please do as recommended"): §10's row CH7.5 split into CH7.5a–c (Laplace's plane-wave
  M2L on the device) and CH7.5d (the exponential M2L, the former CH7.5),
  §6.5's device list and the amendment log updated.
- Laplace: not touched (a new module of `nd-fmm-kernels` that no path calls yet;
  additive accessors in `nd-fmm-tables`, no table or step changed).
- Follow-ups:
  - CH7.5b: the lists in the order of CH7.5a's test, several vectors as columns, chunks
    within the kernels' 32-bit index range (a sentence in CH7.5b's line).
  - CH7.5c: the kernels' layouts measured (`GPU_UNITS` = 128 a first choice) and the
    merge's irregular lists (a sentence in CH7.5c's line).

## 2026-11-05: CH7.5b The device's `PlaneWave`
- Done:
  - `nd-fmm-exec` (feature `gpu`): `fmm::DevicePlaneWave` (`Dense`, the default: "PlaneWave,
    run as dense on the device", `Dense`'s bits; `Kernels`: merge and shift on the device),
    `FmmBuilder::{device_plane_wave, device_plane_wave_budget}`,
    `DeviceOptions::{plane_wave, plane_wave_budget}`. Under `PlaneWave` with `Kernels` and
    M2L on the device: the host's `PlaneWaveTables` uploaded once; per level the lists of
    the host's order from the V view (parents in index order, the slots from the computed
    children's rows, every accumulator over its slots ascending, each computed child's
    accumulators in order); chunks of whole parents within the budget (default the
    translation scratch budget) and the kernels' 32-bit index range; the m vectors as
    columns; four launches per chunk; one scratch for the widest chunk; all in the memory
    check. `DeviceReport::{plane_wave, plane_wave_layout, plane_waves,
    plane_wave_scratch_bytes}`, `PlaneWaveReport`; module docs "Plane-wave M2L on the
    device".
  - `nd-fmm-kernels` (`plane_wave` only): `PlaneWaveScratch::covering` (one scratch for
    several plans; a launch checks the scratch holds at least its plan's buffers),
    `PlaneWaveScratch::bytes_of`, `PlaneWaveTables::bytes_of`, `PlaneWaveLists::bytes`.
- Tests: `device_common::check_plane_waves` (without the setting `Dense`'s bits, also with
  it under `Dense`; with it every kind on the device, the report, the output and every
  level's expansions within the FMM bounds of the host's `PlaneWave`, three evaluations,
  a second build and one parent per chunk bit for bit, the transfer formula with four
  launches per chunk, three vectors), run by `tests/mpi_exec.rs`'s `check_plane_wave`
  (CPU runtime) and by `tests/device_metal.rs`, `tests/device_cuda.rs` and
  `tests/device_ranks.rs`; in `check_plane_wave` on several ranks M2L alone on the device
  against the one-rank `Fmm` bit for bit; the plane-wave gate of `tests/device_fmm.rs`
  (within 1.1× the device `Dense`'s φ and ∇φ L2 errors on the cube and the Plummer sphere
  at N = 10⁵: measured 0.941–1.011 on the CPU runtime f64 p = 8, 12, 18, Metal f32 p = 8,
  CUDA f32 p = 8 and f64 p = 8, 12, 18); the kernels' `check_covering`. The tests were
  written after the code in this task, not before.
- Checks: ran `/verify` on the M6 (results in the PR); the device runs of the plan's
  "Runs" on the M6 (CPU runtime at 1, 2 and 4 ranks, Metal) and locust (CUDA), all passed.
  Not run: D9 (CH7.5c's: no default and no other strategy changes).
- Decisions: none. Question for sign-off (the PR): 1. the roadmap's "the CubeCL CPU
  runtime in CI" for `nd-fmm-exec`, which no CI job builds with `cpu` (its device checks
  ran by hand; the kernels' run in CI). Recommended: accept as is. Signed off 2026-11-05,
  the user: "sign off the question as recommended".
- Laplace: no default changed; without `DevicePlaneWave::Kernels` every device build keeps
  its tables, launches and bits (`check_plane_waves`: `PlaneWave` and `Dense` with and
  without the setting bit for bit `Dense`; every existing device check passed on the CPU
  runtime, Metal and CUDA); the host path untouched.
- Follow-ups:
  - CH7.5c: the chunk budget measured with the layouts (a sentence in CH7.5c's line).

## 2026-11-05: CH7.5c Measured, and adopted or dropped (adopted 2026-11-06)
- Done:
  - `nd-fmm-exec` (feature `gpu`): `fmm::DevicePlaneWaveLayout` (`Auto`, by backend, as
    before; `Cube { units }`) and `FmmBuilder::device_plane_wave_layout`, resolved in
    `DeviceOptions::plane_wave_layout` and checked at build by `PlaneWaveLayout::check`;
    every layout gives the same bits.
  - `nd-fmm-validate`'s `layout_sweep`: the part `planewave` (Dense against merge and shift
    at each cube of 32–1,024 units and each chunk budget of 128 MB–4 GB, M2L by
    `KindTiming` and the evaluation; per level with each level call's chunks and items) and
    `--dist cube|plummer`.
  - The report `fmm-validate/results/helmholtz-ch7-5c.md`: locust's H100 (the cube and the
    Plummer sphere at N = 10⁶ and 10⁷, f64 p = 8, 12, 18 and f32 p = 8; the units by p at
    f64 p = 10–20) and the M6's Metal (f32 p = 8, both problems and sizes). Merge and shift
    takes 0.30–0.38× the dense M2L's time at p = 8, 0.19–0.20× at f64 p = 12 and
    0.19–0.21× at f64 p = 18 with 256-unit cubes on the H100 (the evaluation 0.79–0.90×,
    0.52–0.68×, 0.36–0.45×), 0.47–0.60× on Metal (the evaluation 0.65–0.69×). T13's gate (the
    gain at p ≥ 12) is met.
  - The adoption (2026-11-06, after the sign-off): `DevicePlaneWave::Kernels` the default
    of `PlaneWave` on every device (`Dense` the named opt-out);
    `DevicePlaneWaveLayout::resolve(info, p)` with 256-unit cubes on CUDA from p = 13
    (`device::CUDA_PLANE_WAVE_WIDE_{UNITS,FROM}`), 128 otherwise, the CPU layout on the CPU
    runtime; `device::default_plane_wave_budget`, 1 GB on Metal (`METAL_PLANE_WAVE_BUDGET`,
    at most an eighth of the device's memory), the translation budget elsewhere.
- Tests: `device_common::check_plane_waves` builds named cube layouts (one unit on the CPU
  runtime; 32 and 256 units on the GPUs), each the default's bits with the transfer
  formula, and refuses a cube of no unit on every rank; the smoke run of
  `layout_sweep --part planewave` on the CPU runtime by hand (the example has no test).
  After the adoption: `check_plane_waves` turned round (the default runs merge and shift,
  bit for bit `Kernels` named; `DevicePlaneWave::Dense` gives `Dense`'s bits; either setting
  under `Dense` changes nothing), `mpi_exec`'s run-as-dense check names `Dense`, the
  `device_fmm` gate runs the default; the unit test
  `plane_wave_defaults_follow_the_backend_and_p`.
- Checks: ran `/verify` on the M6 (format; Clippy default, examples, workspace all-targets,
  `nd-fmm-exec` and `nd-fmm-validate` with `cpu,metal`; `cargo check` with `cuda`; `cargo
  doc`, also `nd-fmm-exec` with `cpu`; `cargo test` 21 min and `cargo test --workspace`
  50 min; the MPI list at 2 and 4 ranks; `mpi_exec` on the CPU runtime at 1, 2 and 4 ranks
  (21 and 24 device plane-wave checks) and the ignored `device_ranks` at 2 and 4 ranks), all
  passed; `mpi_exec` again at 1 and 2 ranks after the review's over-cap refusal. After the
  adoption: `cargo test -p nd-fmm-exec --features cpu --release` (every executable;
  `device_tune` failed in the first run and passed in the second, and fails the same way
  on `main` b69e031: the CPU runtime's tuner on the M6 sometimes picks Rotation, and the
  wide-candidate check assumes Dense's M2L GEMM, a flaky test outside this task), `mpi_exec`
  and `device_ranks` at 2 and 4 ranks (24 device plane-wave checks), the MPI list at 2 and
  4 ranks; on the M6's Metal `device_metal` and the `device_fmm` gate (φ L2 1.011× and
  0.999× `Dense`'s); on locust `device_cuda` (the 32- and 256-unit cubes on the GPU), the
  gate (every L2 ratio ≤ 1.0114) and Clippy with `cpu,cuda`; Clippy (default, examples,
  workspace, `cpu,metal`), `cargo doc` and `cargo test --workspace` (27 min); all passed. D9 on locust
  (`nd-fmm-bench --backend cuda`, f32 and f64, p = 8, N = 10⁶, `Auto`; A `main` b69e031,
  B the branch, A B B A A B B A A B): f32 −0.8 % (`main`'s spread 0.27 ms), f64 −6.0 %
  (spread 4.16 ms), the errors identical, both pass. A self-review by a
  subagent: nothing blocking; its points taken (the report's budget range and claims, the
  near rule's share of the evaluation column, the over-cap refusal, docs).
- Decisions: the PR's three questions, signed off 2026-11-06 ("sign off all three questions
  as recommended"): 1. adopt merge and shift as the default of `PlaneWave` on every device,
  with cubes of 256 units from p = 13 on CUDA and a 1 GB plane-wave budget on Metal; 2. a
  task for the device `Auto` (CH7.5e); 3. D9 by the device tests and one CUDA ABBA run.
- Laplace: a named `PlaneWave` on a device now runs merge and shift (within 1.1× `Dense`'s
  errors, the gate); `DevicePlaneWave::Dense` keeps `Dense`'s bits. The device `Auto` never
  resolves to `PlaneWave`, so every unnamed device evaluation and the host keep their code
  and bits (D9 above).
- Follow-ups: CH7.5e (the device `Auto` on `PlaneWave`, by backend, precision, p and N: at
  N = 10⁵ the gate's printed times put merge and shift behind `Dense` on the cube); the
  flaky `device_tune` wide-candidate check, a separate fix.

## 2026-11-06: CH0.6 S6: stability of the diagonal form
- Done: the spike `spikes/diagonal` (`nd-fmm-spike-diagonal`, a workspace member, not a
  default one): the signature grid of §5.4 in double-double, S → F and F → R per ring, the
  transfer functions in double-double (rounded per sample, built in f64 as the seed does,
  interpolated in ŝ · t̂), the 34 classes and their sample permutations, the bound's Hankel
  term, and the sweep against S7's double-double RCR and direct sum on S7's placements
  (612 units plus §3.6's four levels, 188.7 core-hours on locust); an additive
  `impl Real for f32` in S7's spike. The report `spikes/diagonal/SPIKE_REPORT.md`, results
  in `spikes/diagonal/results/` (`summary.md`, `times.md`, `sweep.log`); the raw rows
  (68 MB) archived in `~/projects/fmm-archive/locust/runs/ch0-6/`, not committed. Findings:
  C_T = 0.153 and θ = 1/2 with a floor of 176 u for T rounded from double-double, once the
  bound carries e^{Im(k)(|t| + 2a)} (without it the damped cases exceed it by up to 10⁴⁴;
  with e^{Im(k)|t|} by 1.6·10⁵ at the W1 patches); T built in f64 exceeds it by 47×,
  interpolated T needs C_T = 0.23; the reading of Gumerov and Duraiswami confirmed in 3D
  (0.3–0.5× the 1-D seed's errors with its model of T); §3.6's kD = 500 table redone (none,
  4, 4, 4–6 at 10⁻⁶ with the formula's p; none on levels 2–5 with the calibrated p); f32
  meets 10⁻³ on every class for real k from k a = 8 and 10⁻⁴ from k a = 45; RCR per pair
  5–53× the diagonal pair at p = 24–256 (prototypes, one Grace core).
- Tests: `cargo test -p nd-fmm-spike-diagonal --release -- --include-ignored`, 18 tests:
  the plan's 1–11 (the chain in double-double equals S7's RCR to 10⁻²⁰, real k and η = 0.1
  to k a 16, not the plan's 32; the seed's geometry; determinism at 1 and 3 threads).
- Checks: ran `/verify` on the M6 at 01ef39d: format, Clippy (default, examples, workspace
  all-targets), `cargo doc`, `cargo deny --locked check licenses`, `cargo check --workspace
  --all-targets`, no `fftw-sys` in the default graph, `cargo test` and `cargo test
  --workspace`, the spike tests of `nd-fmm-spike-diagonal` and `nd-fmm-spike-truncation` in
  release with the ignored ones; all passed. After it only the summary example changed:
  format and `cargo clippy -p nd-fmm-spike-diagonal --all-targets -- -D warnings` again,
  passed. The MPI list not run (no MPI crate changed). A self-review by a subagent: nothing
  blocking in the code or the scope; its corrections taken (the damping factor's need at the
  corners as well, 610× without the 2a; the acceptance stated with the corrected bound; the
  reading of Gumerov and Duraiswami stated where tested; the bandwidth and seed numbers;
  pruned cells and the f32 counts in `summary.rs`, the tables' Markdown), the summary
  regenerated byte for byte from the archived rows.
- Decisions: questions for sign-off in the report's §9: 1. D3, f32 on high-frequency levels
  at ε ≥ 10⁻⁴ by the per-class bound; 2. the bound of §3.6 (C_T 0.15, C₀ 200 u, θ 1/2, the
  damping factor), a correction of §3.6; 3. T from extended precision or interpolated; 4.
  §3.5's p_high constant against the 2007 report's eq. (25); 5. CONVENTIONS §3.15
  "Signatures" as proposed, written in CH1.3d; 6. the PR's size; 7. the damped bound's
  conservatism. Signed off 2026-11-06, the user: "i agree with the recommendations" (all
  seven as recommended): D3 recorded; the proposal's §3.5, §3.6, §5.4, §5.6, §1 and §6.5
  amended (Appendix A, "Amended at CH0.6").
- Laplace: not touched (a spike crate, a members entry, `Cargo.lock`, an additive impl in
  S7's spike); D9 does not apply.
- Follow-ups: CH1.3d writes CONVENTIONS §3.15 "Signatures" (question 5); CH4.3 measures the
  damped classes in the FMM-weighted norm and looks at the shorter transfer function (the
  roadmap's CH4.3 line); CH0.8b recounts §7 with S6's constants (its line already says so).

## 2026-11-06: CH6.2c CH6.2b's Kathleen runs
- Done:
  - The split (`/next-task`'s size rule, Kathleen back): the former CH6.2c (FMM3D with D8)
    into CH6.2c (CH6.2b's Kathleen runs), CH6.2d (beside FMM3D's exponential M2L, the
    corner ρ = 4√2) and CH6.2e (D8, the coarse levels' remedy); D8 now prepared by CH6.2e,
    the priority list's item 4 names all five.
  - Kathleen's runs: job 628611's outputs fetched (`matrix` and `large` at 1 × 40,
    2026-11-04) and job 629953 run (`large` at 4 × 10 and 40 × 1). CH6.2b's report
    (`fmm-validate/results/helmholtz-ch6-2b.md`) has Kathleen's summary rows (§2), a splits
    table (§4), §5 written, the observations for D8 checked (§7, retitled for CH6.2e) and
    Kathleen's per-level tables in the appendix. Findings: at 10⁻⁶ the exponential M2L
    0.24–0.61× Rotation's M2L on W1 at kD = 500, W3 and the W4 cases at kD = 1 (W1 at
    kD = 500 0.50×, W3 at kD = 100 0.24×; the evaluation 0.31–0.65× Auto's), 0.73–0.92×
    on the other W4 cases at kD = 100; level 2 4.4–25× Rotation's time at 1 × 40 (on W3 at
    kD = 100 5.4–8.1× at 1 × 40, 5.5–7.9× at 40 × 1, 1.3–1.8× at 4 × 10); Auto's
    crossover 15 on AVX-512 runs Batched on degree-15 levels
    (33× Rotation's on W1 at kD = 10's one level; on levels of many parents the exponential
    M2L is faster); at 10⁻³ a per-level choice up to 2.08× the best single strategy; 1 × 40
    the fastest split on W1 at kD = 500, within 10 % of 4 × 10 on W3 at kD = 100, 40 × 1
    the slowest for the exponential M2L.
  - Raw outputs in `~/projects/fmm-archive/kathleen/logs/ch6-2b/` (not committed).
- Tests: none (no code). Every evaluation's checksum equal in both launches of all 152 ABBA
  pairs, and each large case's the same at 1 × 40, 4 × 10 and 40 × 1 across the two
  sources (1e22995, e6b29c0); the exponential M2L's errors 0.92–1.07× Rotation's.
- Checks: no Rust, manifest or tool change, so `/verify`'s cargo checks do not apply (none
  run); the tables regenerated with `tools/helmholtz/tasks/ch6-2b-tables.py`; Kathleen jobs
  628611 and 629953, every launch exit 0. A self-review by a subagent (the tables
  regenerated byte for byte, checksums, peaks, jobs and sources rechecked): its points
  taken (2.08× and 1.62×, not 2.10× and 1.64×; the p ≥ 15 rule and its p = 13 exception;
  the ranges over all 34 levels of degree 15–16; level 2 compared on W3 alone across the
  splits, not by threads).
- Decisions: none.
- Laplace: not touched.
- Follow-ups: CH6.2e's line: Kathleen's level 2 on W3 at kD = 100 (1.3–1.8× Rotation's at
  4 × 10 against 5.4–8.1× at 1 × 40 and 5.5–7.9× at 40 × 1) for the coarse levels' remedy,
  Auto's AVX-512 crossover against the exponential M2L, the per-level gain at 10⁻³; CH4.0
  already covers Batched on sparse levels.

## 2026-11-07: CH6.2d Beside FMM3D's exponential M2L
- Done:
  - The split (`/next-task`'s size rule): CH6.2d into FMM3D's per-level times and accuracy
    (CH6.2d) and the counts' corner (CH6.2e); D8 renamed CH6.2f (its references in the
    roadmap and CH6.2b's report follow). H9 added with CH9.1 (the user: "can you schedule an
    in depth comparison with fmm3d when all optimizations are applied?"), and H9 in the range
    of `/milestone-gate` and the roadmap issue sync (the user: "you have my permission to
    update the skills").
  - `tools/fmm3d/hfmm3d-levels.patch`, applied by `build.sh` to the variants `timed` and
    `fastker-timed`: per-level timers in `hfmm3dmain`'s step 3 (setup, list 4, multipoles to
    waves, the parents' loop with its plane-wave and list-3 thread-seconds, point-and-shoot)
    and the switch `FMM3D_PW_LEVEL` (one level on plane waves, or none);
    `helmholtz_fmm3d errors` (FMM3D's outputs alone against the oracle);
    `tools/helmholtz/tasks/ch6-2d-runs.sh` (`check`, `times`, `scan`) and `ch6-2d-tables.py`.
  - Our level call's two passes timed (the user: "yes, add the per-pass timers to our level
    call"): `HelmholtzOperator::plane_wave_times` (`PlaneWaveTimes`: the waves, and merge and
    shift, per level), `helmholtz_accuracy::Row::plane_wave_seconds`, two columns of
    `helmholtz_accuracy --levels`.
  - The report `fmm-validate/results/helmholtz-ch6-2d.md` (Kathleen and locust): FMM3D's
    M2L over ours by level size 0.22/0.45/0.56 at 10⁻³ and 0.44/0.89/1.11 at 10⁻⁶ (coarse,
    middle, full; the levels the two trees share); merge and shift 69–95 % of ours per coarse
    level and 2.4–3.8× FMM3D's parents' loop there in wall time, at par (0.81–1.13×) on the
    full levels, both codes able to use at most 8 threads on level 2; on locust (clean,
    after the user's "Wait for gridcl") 0.31/0.73/1.03 and 0.60/1.95/1.93, merge and shift
    2.3× FMM3D's loop on level 2; per call ours faster on the large cases (W1 at kD = 500, 10⁻⁶: 22.4 s against
    FMM3D's 61.6 and 43.2 s); the scan: FMM3D's point-and-shoot far below ε, one level at
    κ ≈ 12.5 on FMM3D's plane waves 0.9–2.0 × 10⁻³ at 10⁻³ against 2–4 × 10⁻⁵ for ours with
    the same nodes; FMM3D misses ε at 10⁻³ on three cases.
- Tests: `check_plane_wave_times` in `fmm-exec/tests/helmholtz_fmm.rs` (both passes timed and
  within the level's M2L time on every level with waves, zero elsewhere, every rank or none);
  `check_levels` on the exponential-M2L rows of `fmm-validate/tests/helmholtz_accuracy.rs`;
  the patch's `check` (patched builds byte for byte the unpatched ones, both ε, two cases, on
  Kathleen, locust and the M6). A self-review by a subagent: nothing blocking; its points
  taken (the patched builds' labels, the 15.4 ms mean, per-level shares, wall-time ratios
  not per parent, levels the two trees do not share left out of the groups, hedged causes,
  docs, the run script's `problem` exit).
- Checks: ran `/verify` on the M6: format, Clippy (default, examples, workspace all-targets),
  `cargo doc`, `cargo test` (888 s) and `cargo test --workspace` (1,337 s), the MPI list at 2
  and 4 ranks (`helmholtz_fmm` 188 and 167 s), all passed; `tests/helmholtz_fmm.rs` 203 s and
  `tests/helmholtz_accuracy.rs` 42 s at one rank in debug. Kathleen jobs 630125 and 630164,
  every launch exit 0. locust 2026-11-07 01:24–01:50 after ten gridcl-free minutes (76
  launches, exit 0); the earlier locust runs beside a gridcl test kept as records only.
- Decisions: none.
- Laplace: not touched (the Helmholtz operator's timers, `nd-fmm-validate`, `tools/`).
- Follow-ups: CH6.2e's line (FMM3D's counts too few at iprec 1 in the FMM; iprec 2 still to
  measure); CH6.2f's line (merge and shift's split into shifts and conversions on the coarse
  levels, before the coarse-level remedy); CH9.1.

## 2026-11-07: CH6.2e The counts' corner
- Done:
  - The α counts for a smaller reach: `Quadrature::with_reach` (`new` is the corner 4√2,
    bit for bit), `assert_reach`, `MergeLevel::with_reach`, `PlaneWaveM2l::build_with_reach`,
    `HelmholtzOperator::with_plane_wave_reach`, `plane_wave_reach`, `plane_wave_waves`,
    `HelmholtzFmmBuilder::plane_wave_reach`; `helmholtz_accuracy --reach` and
    `planewave-scan:<iprec>`, the rows' reach and waves per level, a "waves" column in
    `--levels`; `tools/helmholtz/tasks/ch6-2e-runs.sh` and `ch6-2e-tables.py`.
  - The report `fmm-validate/results/helmholtz-ch6-2e.md` (locust 1 × 72, 2026-11-07
    07:43–08:07; the M6 1 × 6 08:28–08:31, the user: "the m6 is quiet now"). A pair needs the
    corner: the point-to-point chain with counts for ρ ≤ 4 errs there by up to 1.1·10⁴,
    1.1·10⁷ and 1.7·10⁹ × the stated error at iprec 1–3. The FMM did not on D12's workloads:
    on CH6.1e's 60 verification cases at 10⁻³ to 10⁻⁶ the corner, 5, 4.5 and 4.25 within
    1.070× Rotation's; 4 misses on three cases at 10⁻⁶ and kD ≥ 100 (1.60–1.69×), 3.5 on 12,
    3 on 17; the scan (166 levels at iprec 2) the corner and 4.5 within 1.044×, 4 one level
    (the W4 cube's level 2 at κ = 25, 1.59×). The threshold lies between 4 and 4.25, about
    3√2. At 4.5 the waves 0.84–0.86×, the exponential M2L 0.75–0.96× per level and
    0.80–0.92× per case on locust (0.79–0.95× and 0.80–0.91× on the M6), the large cases'
    evaluation 0.89–0.95×. CH6.2d's question answered: at iprec 2 fewer counts than ours hold
    (reach 4.5, 4.25), FMM3D's reach 4 does not on three cases.
- Tests: `the_counts_for_a_smaller_reach`, `a_reach_within_the_source_box_panics` and the
  ignored `the_counts_for_a_smaller_reach_on_every_domain` (kernel within 2×, chain within 3×
  on ρ ≤ reach at 4 and 4.5) in nd-fmm-tables; `build_with_reach_takes_the_counts_of_the_reach`;
  the reach checks of `check_plane_wave` in `fmm-exec/tests/helmholtz_fmm.rs` (the corner bit
  for bit the default, reach 4 within 1.1× Rotation's with fewer waves, 2 threads, the
  one-rank FMM) and of `fmm-validate/tests/helmholtz_accuracy.rs`. A self-review by a
  subagent: its points taken (the large cases' bytes, 4.25 not scanned, hedged causes, the
  reach checked eagerly, the chain asserted in the ignored test, the tables from several
  outputs); its convention-version point rebutted (§3.15's "Exponential M2L" is unversioned).
- Checks: ran `/verify` on the quiet M6: format, Clippy (default, examples, workspace
  all-targets), `cargo doc`, `cargo test` (1219 passed, 909 s) and `cargo test --workspace`
  (1333 passed, 1236 s), the MPI list at 2 and 4 ranks (1051 s), `cargo test --release -p
  nd-fmm-tables -- --ignored` (15 passed, 553 s), all passed; `tests/helmholtz_fmm.rs` 211 s
  and `tests/helmholtz_accuracy.rs` 46 s at one rank in debug (203 and 42 s before);
  `shellcheck` not installed, not run. Pending: none.
- Decisions: questions 1. the counts' reach 4.5 in place of the corner 4√2 (CH6.2g) and
  2. CH6.2g before CH6.2f (D8), both signed off 2026-11-07 (the user: "1 and 2 as recommended").
- Laplace: not touched (the Helmholtz quadrature, merge and operator, `nd-fmm-validate`,
  `tools/`); `mpi_exec`, `mpi_threading` and `invariance` passed at 2 and 4 ranks.
- Follow-ups: CH6.2g (the reach adopted, with an M2L pair at the largest V offset against
  Rotation on every domain), next; CH6.2f after it.

## 2026-11-08: CH6.2g The counts' reach adopted (not adopted: the corner kept)
- Done:
  - The check CH6.2e's question 1 asked for, one M2L pair at the largest V offsets at the
    level's degree against Rotation on every domain, written first (nd-fmm-exec's
    `tests/helmholtz/plane_wave_reach.rs`), failed for reach 4.5: at the 24 offsets
    (±3, ±3, ±2) the counts for 4.5 add more than 10× the stated error over converged counts
    from Re κ = 7π on the weakly damped domains (47× from 8π, 2·10⁴× near 16π), against the
    direct sum at 10⁻⁶ up to about 2,000× Rotation's error; the corner's add at most 3.2×.
    Asked with that evidence, the user answered "Keep the corner (Recommended)"; asked again
    after a correction (the first question said wrongly that CH6.2e had no level with waves
    above κ ≈ 25: W1 at kD = 500 has κ = 31.25 on level 4, where the FMM held at 0.986×), the
    answer stood. The default-change steps (`DEFAULT_REACH`, the restated tests) were
    implemented and reverted before commit.
  - The test kept as the guard of the default counts (at most 10× the stated error added over
    converged counts on every domain below Im κ = 5π, an empirical bound; reach 4.5's
    printed); a paragraph in the quadrature module's docs and the crate `CLAUDE.md` files.
  - `tail_count`'s sampling checked (a throwaway example at 64–4,096 steps): the 4.5-above-corner
    inversions are the 64 steps' (none at 1,024 and 4,096), all with Im κ ≥ 17, one or two waves
    in all; kept at 64.
  - The report `fmm-validate/results/helmholtz-ch6-2g.md` (the M6, release, accuracy only);
    raw lines in `~/projects/fmm-archive/m6/ch6-2g/`.
- Tests: `plane_wave_reach::the_counts_at_the_largest_offsets` (debug: CH6.1a's fixture domains
  and domain 92 at 10⁻⁶, 16 s on the M6; asserts reach 4.5 adds more than 100× on domain 92)
  and the ignored `…_on_every_domain` (release, 437 domains less those from Im κ = 5π, at 10⁻³
  and 10⁻⁶, about 40 s; passed: the corner adds at most 2.45× and 3.21×). A self-review by a
  subagent: its points taken (an uncommitted import fix, the 10× bound called empirical, the
  damped carve-out named a deferred effect, causes hedged, "real κ's edge" made one term).
- Checks: ran on the M6: format, Clippy (default, examples, workspace all-targets: the last
  first failed on an unused import, fixed), `cargo doc`, `cargo test` (1220 passed, 784 s),
  `cargo test --workspace` (1334 passed, 1001 s), the MPI list at 2 and 4 ranks (passed: all 12 executables at 2 and 4 ranks (1168 s with the build));
  the new ignored test in release. The helmholtz test executable's debug run 31 s (about
  15 s before; under nd-fmm-exec's one-minute budget). Not run: the planned locust
  verification (the default is unchanged, outputs bit for bit `main`'s). Pending: none.
- Decisions: CH6.2e's question 1 (reach 4.5) withdrawn 2026-11-08 (the user: "Keep the corner
  (Recommended)", twice); no new sign-off.
- Laplace: not touched (a new Helmholtz test, docs); `mpi_exec`, `mpi_threading` and
  `invariance` in the MPI list (passed: all 12 executables at 2 and 4 ranks (1168 s with the build)).
- Follow-ups: CH6.2f (D8), next, with two sentences added from the report's §3: the
  exponential M2L's largest-offset pairs at the level's degree err about 10× ε relative at
  10⁻⁶ on the low-κ plateau (CH6.1c's truncated tail), and on levels with Im κ ≥ 5π both
  counts' chains err 10⁻⁹–10⁻⁵ absolute (whether the rule keeps Rotation there).

## 2026-11-08: CH6.2f The coarse levels' merge and shift
- Done:
  - Split by `/next-task`'s size rule from the former CH6.2f: the coarse levels here, D8's
    rule in CH6.2h.
  - Merge and shift's parts timed (`PlaneWaveTimes::{busy, shifts, children, conversions}`,
    each worker's clock, no value changed): level 2 ran on **one thread** and level 3 on
    eight under the shared drivers' split by parents (`PARENT_GRAIN` = 64 boxes), not slow
    per parent (Kathleen 15–18 ms of thread time per parent against FMM3D's 23–38 ms);
    the conversions take 76–90 % of levels 2–3's thread time. CH6.2d's open question answered.
  - `PlaneWaveSplit` (`Auto` the default, `Parents`, `Children`; operator and builder
    setters): by child, one task per box, each computed child running its parent's call for
    itself alone (the same arithmetic and order, so the same bits). `Auto` takes it where the
    split by parents makes at most half as many pieces holding a computed box as the pool
    has threads. The rule changed twice on the branch: the first (≤ 64 × threads boxes) took
    level 4 at 72 threads, 1.24–1.32× slower; the second counted pieces without work on P
    ranks and kept level 3 by parents at 4 × 10.
  - Runs: locust 1 × 72, Kathleen 1 × 40 and 4 × 10 (jobs 630738 and 630756), the M6 1 × 6
    (the user's go-ahead). At one rank `Auto` takes levels 2–3 by child: 0.38–0.73×
    Rotation's time on locust, 0.43–0.88× on Kathleen (before up to 12.3× and 7.8×), level 2
    on the M6 0.44–0.69×; elsewhere 0.87–1.03× the split by parents'. Our level-2 merge and
    shift is now 0.06–0.37× FMM3D's parents' loop (before 2.3–5.1×). CH6.2c's 4 × 10
    anomaly was the same one-thread level seen from two sides; at 4 × 10 `Auto` takes levels
    2–3 by child (0.57–1.10× Rotation's).
  - The report `fmm-validate/results/helmholtz-ch6-2f.md`; `tools/helmholtz/tasks/ch6-2f-runs.sh`,
    `ch6-2f-tables.py`; the harness's `--split` and parts columns; raw outputs in
    `~/projects/fmm-archive/{locust,kathleen,m6}/logs/ch6-2f*`.
- Tests: `check_plane_wave_split` (in `check_plane_wave`: `Auto` the default, never by child
  at 1 thread, by child on some rank at 2; `Parents` at 2 threads, `Children` at 1 and 2 bit
  for bit the default; `Children` on P ranks against one rank); the floor at 2 threads by
  child and by parents; `check_plane_wave_times` (the parts within `busy`);
  `the_split_is_a_setting`; the unit test `pieces_count_the_split_by_parents_with_work`;
  nd-fmm-validate's parts columns and `Children`'s checksum. The runs' checksums agree across
  the three settings and 1 × 40 against 4 × 10. A self-review by a subagent: its points taken
  (`Parents` at the floor restored, the sign-off on constraint 9, records, doc ranges).
- Checks: ran on the M6: format, Clippy (default, examples, workspace all-targets),
  `cargo doc`, `cargo test` (1222 passed), `cargo test --workspace` (1336 passed), the MPI
  list at 2 and 4 ranks (all 12 executables passed, at a 900 s launch timeout; the default
  300 s timed out three launches on a loaded M6). `tests/helmholtz_fmm.rs`' one-rank debug
  run 216 s (211 s before). Pending: none.
- Decisions: signed off 2026-11-08 (the user: "1 as recommended; schedule a Laplace task
  for 2"): (1) `Auto` may read the threads and the rank's computed boxes (constraint 9 names a
  rank's share; no bit depends on the split), as recommended; (2) a Laplace task for the same
  64-box grain in its plane-wave M2L, CH6.2i, after CH6.2h on the priority list.
- Laplace: not touched (`driver.rs` read only; the Helmholtz operator, harness and tools);
  `mpi_exec`, `mpi_threading` and `invariance` passed at 2 and 4 ranks.
- Follow-ups: CH6.2h (D8), next, with a sentence added: levels 2–3 now gain over Rotation,
  and a two-phase split (the repeated shifts) only if D8's margins need it.
  CH6.2i (Laplace's coarse levels), added by question 2.

## 2026-11-08: CH6.2h D8: the exponential M2L's level rule
- Done:
  - The rule under `HelmholtzM2l::Auto`, behind `with_auto_plane_wave` and the builder's
    `auto_plane_wave` (on by default since D8's sign-off): the exponential M2L on a level where
    p_l ≥ d_pw (`auto_plane_wave_min_degree`: Batched's crossover + 1, 12 on AVX-512 with two
    planes; agreed over the ranks and reported, named for runs by
    `m2l_plane_wave_min_degree`), CH6.1e's rule gives a quadrature and Im κ_l < 5π
    (`AUTO_PLANE_WAVE_MAX_IM_KAPPA`), f64 only; Batched at p_l ≤ d_b within the budget on the
    rest; Rotation else. Each level runs an existing level call (CH6.2f's split included).
  - The harness's `--m2l auto-pw` and `auto-pw:<d>`; `tools/helmholtz/tasks/ch6-2h-runs.sh`,
    `ch6-2h-tables.py`.
  - Runs: the M6 1 × 6 (the user's go-ahead), Kathleen 1 × 40 and 4 × 10 (jobs 630761,
    630762, with `auto-pw:16`), locust 1 × 72 (2026-11-09, quiet: others ≤ 10 % during). Against today's `Auto` the M2L takes 0.14–0.70× on the M6 and
    0.03–0.55× (matrix) and 0.23–0.49× (large) on Kathleen at 10⁻⁶; at 10⁻³ 0.47–1.07× and
    0.26–1.19× (above 1 within the ABBA spread). Within 1.10× of the
    per-level best except ms-scale cases at 10⁻³, all on few-box levels, mostly Batched at
    p = 7 on level 2 (today's `Auto` too). d_pw = 16 on AVX-512 is 1.6–35× slower at 10⁻⁶,
    so 12. Errors 0.916–1.063× Rotation's. No boxes term needed for the exponential M2L on
    CH6.2f's level call (at most 3.7 ms lost per evaluation at 10⁻³). locust: 0.21–0.69× at
    10⁻⁶ (two ms-scale cases 1.05–1.07, within their spread); at 10⁻³ Batched at p = 7–8
    behind Rotation below about 3.5·10⁵ pairs at 72 threads (1.0–28×, today's `Auto`'s
    choice), to CH4.0.
  - The report `fmm-validate/results/helmholtz-ch6-2h.md`; raw outputs in
    `~/projects/fmm-archive/{m6,kathleen,locust}/logs/ch6-2h*`.
- Tests: `auto_takes_the_waves_by_its_rule`, `auto_waves_by_the_machine_class_and_the_damping`
  (`tests/helmholtz/plane_wave.rs`); `check_auto_plane_wave` in `tests/helmholtz_fmm.rs` (bit
  for bit PlaneWave at d_b = d_pw = 0, the split within 1.1× Rotation's errors, 2 threads,
  P ranks against one, the agreed d_pw); nd-fmm-validate's `check_auto` extended.
- Checks: ran on the M6, again after the defaults turned on: format, Clippy (default,
  examples, workspace all-targets), `cargo doc`, `cargo test --workspace` (1339 passed), the
  MPI list at 2 and 4 ranks (all 12 passed), `cargo test -p nd-fmm-validate --test helmholtz_accuracy`; `cargo test` on the
  default members not run apart from the workspace run. `tests/helmholtz_fmm.rs`' one-rank
  debug run 255 s (216 s before).
- Decisions: D8 signed off 2026-11-08 (the user: "1–5 as recommended"): (1) the rule is
  `Auto`'s default (builder, operator and `Case::new`; the tests that pin CH3.2d's rule name
  it off); (2) d_pw = 12 on AVX-512 with two planes, d_b + 1 elsewhere; (3) Im κ_l < 5π;
  (4) no boxes term, Batched's few-box levels to CH4.0; (5) proposal §5.3 and §6.4 amended.
- Laplace: not touched (the Helmholtz operator and builder, the harness and tools);
  `mpi_exec`, `mpi_threading` and `invariance` passed at 2 and 4 ranks.
- Follow-ups: Batched's few-box levels and, on locust at 72 threads, its levels below about
  3.5·10⁵ pairs: a sentence added to CH4.0; CH6.2i next.

## 2026-11-09: CH6.2i Laplace's plane-wave M2L on the coarse levels
- Done:
  - Measured (`scaling --kinds`: the M2L per level with its boxes and the split by parents'
    pieces; the sweep `ch6-2i`): Laplace's merge and shift ran level 2 on one thread and
    level 3 on eight at every pool size (busy 0.6–1.4 and 2.7–9.9); at N = 10⁶ levels 2–3
    were 7–16 % of the M2L and 1.9–4.1 % of the evaluation on locust (72), 2.2–3.0 % on
    Kathleen (40), 0.5–0.8 % on the M6 (6); at 10⁷ at most 0.4 %.
  - The split by child in Laplace's level call (`Kernels::plane_child`, `plane_parent` with a
    `serve` mask; the same arithmetic and order, so the same bits); `PlaneWaveSplit` moved to
    `operator` (re-exported from `helmholtz` and `fmm`), `LaplaceOperator::with_plane_wave_split`,
    `FmmBuilder::plane_wave_split`, `Fmm::{plane_wave_split, set_plane_wave_split}`;
    `driver::parent_pieces` (Helmholtz's `pieces` moved; no existing driver code changed).
  - `Auto` (the default on the branch) by child where 4 × pieces ≤ threads
    (`PLANE_CHILD_SHARE`): Helmholtz's half took Plummer's level 4 (32 pieces) by child at 72
    threads, 1.02–1.22× slower. Levels 2–3 under `Auto` 0.27–0.49× on locust, 0.39–0.54× on
    Kathleen, 0.81–0.96× on the M6; by child on every level the M2L 1.4–2.3×.
  - D9 (`main` b73c362 against the branch, A B B A A B B A A B, nd-fmm-bench at N = 10⁶,
    PlaneWave): no row slower on locust, Kathleen (job 630796) and the M6; locust f32 p = 8 −1.5 % and f64 p = 18
    −3.8 % faster beyond the spread; errors equal in every run.
  - The report `fmm-validate/results/helmholtz-ch6-2i.md`; raw outputs in
    `~/projects/fmm-archive/{locust,kathleen,m6}/logs/ch6-2i/`.
- Tests: `check_plane_wave_split` in `tests/mpi_exec.rs` (every split bit for bit the
  default at 1, 2, 4 and the most threads, overlapped; `Auto` never by child at one thread,
  by child at four; `Children` on P ranks against the one-rank `Fmm`); `driver::parent_pieces`
  and the harness's `parent_pieces` unit tests; `tests/scaling.rs` (the levels sum to the M2L).
  A self-review by a subagent: no blocking points; its others taken (a two-thread `Children`
  check on every rank count, docs, the report's ranges).
- Checks: ran on the M6: format, Clippy (default, examples, workspace all-targets),
  `cargo doc`, `cargo test` (1226 passed), `cargo test --workspace` (1340 passed), the MPI
  list at 2 and 4 ranks (24 of 24), `tests/mpi_exec.rs` at 1, 2, 4 and 8 ranks
  (passed: 169, 229, 220 and 218 s). Pending: none.
- Decisions: signed off 2026-11-09 (the user: "ok, 1–3 as recommended"): (1) constraint 1,
  `Auto` as Laplace's default; (2) Laplace's rule at a quarter of the threads, Helmholtz's at
  half; (3) `driver.rs`'s added function.
- Laplace: changed on the plane-wave level call, outputs bit for bit at every split (tests),
  D9 as above.
- Follow-ups: none.

## 2026-11-09: CH6.1f The quadratures below 10⁻⁶ on the pair chain
- Done:
  - Split (`/next-task`'s size rule): CH6.1f the study on the pair chain, CH6.1g the FMM after
    the sign-off.
  - `nd_fmm_ref::helmholtz::plane_wave::generate_for_degree` (`plane_wave/degree.rs`): the λ
    rule fitted to the exponential M2L's chain at degree p (Gegenbauer's truncated expansions)
    against nd-fmm-ref's RCR at degree p, on the boxes' corners, face centres and centres and
    the region's 98 offsets; `Quadrature::degree`; `rule::panel_rule_to` (`panel_rule` the
    same arithmetic, so `generate`'s bits are unchanged).
  - The study (`degree_matched_study`, 260 rows, 13 levels at 10⁻⁷ and 10⁻⁸, the multipole by
    M2M from children at p as in the FMM): FMM3D's tables fail on the plateau's degrees
    (iprec 2 1.08–4.1× RCR's error at 10⁻⁷, 0.67–6.3× at 10⁻⁸; iprec 3 up to 15× and 53×) and
    hold on the high branch's (0.93–1.00×). Candidate 4, the resolving degree
    p_w = max(p_l, 24) with iprec 2 at 10⁻⁷ and max(p_l, 32) with iprec 3 at 10⁻⁸: 0.10–0.81×
    and 0.010–0.17×. Candidate 3, `generate_for_degree` at ε/20: 1.000–1.010× at 1.6–2.9×
    iprec 3's waves, about a minute to generate at p = 24. Candidate 2 erratic.
  - The fit's face centres: without them the chain met ε on the samples but erred 2.68ε and
    7.91ε between them at p = 24 (0.06ε and 0.02ε with them).
  - The report `fmm-validate/results/helmholtz-ch6-1f.md` (the M6, release, 34.8 minutes).
- Tests: nd-fmm-ref `degree.rs`'s unit tests (the expansions, RCR's normalisation) and
  `tests/helmholtz/plane_wave.rs` (against RCR off the samples within 2ε; ignored at the FMM's
  degrees, 0.00–0.06ε; determinism, `degree()`, κ = 0); nd-fmm-tables
  `tests/helmholtz/plane_wave_pair.rs` (through `PlaneWaveLevel` within 3ε, 0.01ε; ignored at
  the FMM's degrees, 0.01–0.16ε; the study).
- Checks: ran on the M6: format, Clippy (default, examples, workspace all-targets),
  `cargo doc`, `cargo test` (1233 passed), `cargo test --workspace` (1347 passed), the three
  ignored release tests above. Debug runs: nd-fmm-ref's Helmholtz tests 46 s (22 s before),
  nd-fmm-tables' 35 s. MPI list not run (no MPI crate changed). Pending: none.
- Decisions: report §5 signed off 2026-11-09 (the user: "1–3 as recommended"): (1) candidate 4
  for CH6.1g, the resolving degree; (2) the degree raised on the level first; (3)
  `generate_for_degree` kept as a trusted path only.
- Laplace: not touched (nd-fmm-ref's Helmholtz quadrature builder and tests only; no table,
  driver or kernel changed).
- Follow-ups: CH6.1g (roadmap), the FMM below 10⁻⁶ by the signed-off rule.

## 2026-11-11: CH6.1g The quadrature below 10⁻⁶ in the FMM
- Done:
  - The rule (`nd_fmm_tables::helmholtz::plane_wave::merge`): below ε = 10⁻⁶ iprec 3 with the
    level's degree raised to `plane_wave_degree` = max(p_l, 28) for 10⁻⁷ ≤ ε < 10⁻⁶ and
    max(p_l, 32) for 10⁻⁸ ≤ ε < 10⁻⁷, Rotation below 10⁻⁸ (`resolving_degree`,
    `RESOLVING_*`); named degrees unchanged.
  - The operator (`HelmholtzOperator`) keeps the degrees given (`base_degree`) and, under
    PlaneWave's rule and under Auto, builds its RCR tables at p_w on the levels with waves (the
    whole level, CH6.1f's sign-off 2(a)); `degree` and `HelmholtzFmm::degrees` report p_w.
  - CH6.1f's iprec 2 at 10⁻⁷ did not hold in the FMM: its own error floor lies above
    Rotation's on the tests' trees at any degree (1.25–6.6× at 24 and 32), which the pair
    chain's worst-case comparison hid; iprec 3 at 24 gave 0.04–0.10×. Asked mid-task.
  - Runs: Kathleen 1 × 40 (jobs 632472, 632473), CH6.1e's 26 cases at 10⁻⁷ and 10⁻⁸, Rotation
    and PlaneWave in both orders: errors 0.004–0.80× (φ) and 0.004–0.54× (∇φ) Rotation's at
    10⁻⁷, 0.003–0.48× and 0.002–0.32× at 10⁻⁸; the M2L 0.42–1.46× and 0.26–0.84×; the
    evaluation 0.54–1.05× at 10⁻⁷ and 0.37–0.81× at 10⁻⁸ on the cases above 0.1 s (two ms
    cases slower); the rest of the evaluation at p_w 1.29–1.88×.
  - The report `fmm-validate/results/helmholtz-ch6-1g.md`; `tools/helmholtz/tasks/ch6-1g-runs.sh`,
    `ch6-1g-tables.py`; raw outputs in `~/projects/fmm-archive/kathleen/logs/ch6-1g/`.
- Tests: nd-fmm-tables `the_rule_pairs_tolerances_with_precisions`,
  `the_rule_raises_the_degree_below_the_level_degrees_tolerance`, `select` at 10⁻⁷–10⁻⁹;
  nd-fmm-exec `the_rule_raises_the_degrees_below_the_level_degrees_tolerance` and
  `auto_takes_the_waves_by_its_rule` (`tests/helmholtz/plane_wave.rs`), `check_resolving_degree`
  in `tests/helmholtz_fmm.rs` (the clusters at kD = 1 and the cube at kD = 20 + 2i at 10⁻⁷ and
  10⁻⁸: 0.003–0.011× Rotation's, 2 threads, the one-rank FMM, Auto bit for bit PlaneWave's at
  10⁻⁸ and Rotation's at 10⁻⁷); nd-fmm-validate's W1 at 10⁻⁸ under the rule.
- Checks: see the PR (the M6; `/verify` after the Auto change).
- Decisions: signed off 2026-11-11: (1) "iprec 3 at max(p,28)" for 10⁻⁷ ≤ ε < 10⁻⁶ (in place
  of CH6.1f's iprec 2 at 24); (2) D8 amended, "Lift for 10⁻⁸–10⁻⁷ only (Recommended)": Auto
  takes the waves at 10⁻⁸ ≤ ε < 10⁻⁷, not at 10⁻⁷ ≤ ε < 10⁻⁶; proposal §5.3 amended; (3) "Add
  CH6.1h, next on the list (Recommended)".
- Laplace: not touched (the Helmholtz merge rule, operator and builder; tests and tools).
- Follow-ups: CH6.1h (roadmap, priority list item 6), the degree raised on the M2L alone.

## 2026-11-11: CH6.1h The resolving degree on the M2L alone
- Done:
  - `HelmholtzTables::build_with_m2l_degrees` (nd-fmm-tables): a level's expansions and M2L at
    q_l, its translations to and from the parent on the first p_l degrees (`m2l_degree`;
    `translate` on the first degrees of larger expansions; `build` unchanged).
  - `PlaneWaveRaise` (nd-fmm-exec; `with_plane_wave_raise`, `translation_degree`,
    `HelmholtzFmmBuilder::plane_wave_raise`): `Level` (CH6.1g's, the default, bit for bit),
    `Leaves` (the M2M to the parent and the L2L from it at p_l), `M2l` (also the leaves' P2M,
    L2P, P2L and M2P at p_l through a scratch expansion). `M2l` was added after a probe on the
    M6 held 1.1× with the leaves at p_l, against CH6.1f §4's reading (the plan's open
    question 1).
  - The harness's `--raise level|leaves|m2l`; `tools/helmholtz/tasks/ch6-1h-runs.sh`,
    `ch6-1h-tables.py`.
  - Runs: Kathleen 1 × 40 (jobs 632717, 632725), CH6.1g's 26 cases in both orders and 8 more W4
    cases at 10⁻⁷: `Leaves` at `Level`'s errors (at most 0.81× Rotation's), 0.93–1.03× its
    evaluation; `M2l` the rest 1.03–1.35× Rotation's (`Level` 1.36–1.88×; the cases run in both orders), the evaluation
    0.66–0.96× `Level`'s, errors 0.11–1.00× at 10⁻⁷ (17 cases), 1.53× (φ) on the clusters at
    kD = 10 and 10⁻⁸ (fails), 0.06–1.00× on the other 16.
  - The report `fmm-validate/results/helmholtz-ch6-1h.md`; raw outputs in
    `~/projects/fmm-archive/kathleen/logs/ch6-1h/`.
- Tests: nd-fmm-tables `m2m_and_l2l_on_the_first_degrees_of_raised_levels`,
  `m2l_degrees_below_the_degrees_are_refused`; nd-fmm-exec
  `the_raised_levels_translations_keep_the_degrees_given`, `the_raised_levels_leaf_operators_by_the_form`
  (`tests/helmholtz/plane_wave.rs`), `check_m2l_raise` in `tests/helmholtz_fmm.rs` (both forms on
  the four resolving scenarios within `PLANE_WAVE_RATIO`, 2 threads, the one-rank FMM bit for
  bit); nd-fmm-validate's W1 at 10⁻⁸ under both forms.
- Checks: see the PR.
- Decisions: signed off 2026-11-11 (report §5): (1) "M2l at 1e-7, Leaves at 1e-8
  (Recommended)": `PlaneWaveRaise::Rule`, the default; (2) "Lift it (Recommended)": `Auto` takes
  the exponential M2L at 10⁻⁷ ≤ ε < 10⁻⁶ too (D8 and proposal §5.3 amended).
- Laplace: not touched (nd-fmm-tables' `helmholtz` module, the Helmholtz operator and builder;
  tests, harness, tools).
- Follow-ups: none; CH6.1 is done, next H6.G (`/milestone-gate H6`).

## 2026-11-12: H6.G Gate
- Done:
  - `/milestone-gate H6`. Report `docs/helmholtz/gates/H6.md`:
    - the gate condition, D8 adopted under `Auto`;
    - all 17 tasks (#179–#204), each with its report and sign-offs, no pending run, 31
      questions signed off;
    - CI on `main` and its job times against their limits;
    - proposal §9's items and constraint 1 (CH6.2i, the one Laplace change);
    - the measurements against §5.3, §3.5, §7, §9.2 and §2;
    - corrections C1–C8, recommendations, a retrospective on the loop.
  - The gap the gate found: the default at 10⁻⁷ and 10⁻⁸ had never run on D1's large cases
    (CH6.1e's sign-off 1 left them to Rotation; CH6.1g and CH6.1h did not bring them back).
    Closed on the branch (question 2, "Run first, then close") by Kathleen job 633000
    (node-c11a-048, one rank × 40, `tools/helmholtz/tasks/h6-gate-runs.sh`, Rotation against
    `auto-pw` with the rule's raise in both orders, `main`'s 4b5b37f):
    - W1 at kD = 500 and W3 at kD = 100 at 10⁻⁷ and 10⁻⁸: errors 0.45–0.84× Rotation's;
    - the evaluation 0.27–0.65×, the M2L 0.22–0.61×, the build 1.0–1.4×;
    - each launch's peak 19.1–22.5 GB, the waves buffer at its 8 GiB bound;
    - checksums equal in both orders. Raw outputs in
      `~/projects/fmm-archive/kathleen/logs/h6-gate/`; the report's §8.
  - Roadmap:
    - H6.G ticked;
    - the status line rewritten to the current state;
    - the priority list for H4 (CH4.0, CH4.0b, CH4.0c, CH1.3d, CH4.1–CH4.5, CH0.9, CHR.3,
      CH4.6);
    - CH0.8b counts the waves;
    - H3's and H6's ticked lines condensed (1,292 → 698 lines), the full lines in git
      history (4b5b37f).
  - Proposal (draft 0.8 kept): C1–C8 applied, a line in its Appendix A ("Amended at H6.G"),
    and the missing lines of CH0.4, CH6.2h, CH6.1g and CH6.1h.
- Tests: none (documents and a run script).
- Checks:
  - None of cargo's (no Rust or manifest change). `bash -n` on the run script; `shellcheck`
    not installed.
  - `tools/roadmap/sync_issues.py`'s parser reads the edited roadmap (every milestone ends
    with its gate).
  - CI on `main`: every H6 merge passed every job. #188's run-tests (CH7.5b) was cancelled
    at its 30-minute limit on a cold-cache build after a Rust release; its next run passed.
- Decisions: signed off 2026-11-12 (the user):
  1–2. "Run first, then close (Recommended)";
  3. C1–C8, "Accept all (Recommended)";
  4. the H4 priority list, "As proposed (Recommended)";
  5–6. "run-tests limit 30→45 min, Condense the roadmap".
- Laplace: not touched (documents only).
- Follow-ups:
  - run-tests' `timeout-minutes` 30 → 45, the separate PR of question 5.
  - The retrospective's changes to `/next-task`, `/verify` and `/milestone-gate`, for the
    user (`.claude/skills/` is not writable from the session):
    - re-run cases an earlier sign-off excluded when a scope widens;
    - pair and FMM evidence both before a numerical rule changes;
    - an Appendix A line with every proposal amendment;
    - the MPI crates' debug tests at opt-level 1;
    - done roadmap lines kept short.

## 2026-11-12: CH4.0 The M2L rule's sparse-level term
- Done:
  - The term (`LevelShape`, `with_level_shapes`, `auto_batched_min_columns`): `Auto` runs
    Batched on a level only where m̂, the estimate of its columns per table read from the
    level's V pairs and boxes over the whole tree (summed over the ranks at build), reaches
    m*(p) of the machine class, besides p_l ≤ d_b; the builder agrees a table of m* over the
    ranks (all-reduce max) as it agrees the crossover; `batched_term(false)` gives CH3.2d's
    rule.
  - m* from both measures: the pair fit per degree (`helmholtz_m2l` at 1–64 columns, a/c + b)
    at each class's margin, set from the FMM's per-level times at one thread (1.45 on AVX-512
    and AVX2 with two planes, 1.2 with one, 1.15 on NEON; NEON's the larger of the M6's and
    locust's, but m*(11) with one plane the M6's, where the levels contradict locust's fit).
  - The split (`batched_block_targets`, `with_m2l_block_targets`, the builder's
    `m2l_block_targets`): Batched's blocks ⌈rows / threads⌉ within 8 to 64 on a level of
    fewer blocks than threads; no bit changes.
  - The node budget (`dense_node_budget`, `DEFAULT_DENSE_NODE_BUDGET` 8 GiB): each rank
    min(1 GiB, node budget / ranks per node).
  - The harness's `--term`, `--block`, the levels' boxes, m̂, visits and exact columns per
    read; `tools/helmholtz/tasks/ch4-0-runs.sh`, `ch4-0-tables.py` (`pairs`, `fmm`, `rule`).
  - Runs: the pair sweeps (the M6, locust, Kathleen job 633057); CH3.2d's nine cases at one
    thread (the M6, locust, Kathleen 633066), CH6.2h's matrix and large cases at the machines'
    threads (the M6 1 × 6, locust 1 × 72, Kathleen 633065 at 1 × 40); the confirmation at the
    final constants (Kathleen 633071, locust).
  - Results: CH3.2d's sweeps within 1.049 of the per-level best on every case of the three
    machines (its miss 1.196 → 1.000; the rule's own runs within 1.010 on AVX-512, 1.035 on
    AVX2, 1.003 on locust); at the machines' threads the default's evaluation 0.36–1.07× the
    previous default's, within 1.09 (the M6), 1.21 (Kathleen) and 1.28 (locust) of the
    per-level best, the excess on ms-scale cases. Under D8's default the term changed no level
    of these cases (the same checksums in all 172 launches); the gain at many threads is the
    split's.
  - The report `fmm-validate/results/helmholtz-ch4-0.md`; raw outputs in
    `~/projects/fmm-archive/{m6,locust,kathleen}/logs/ch4-0/`.
- Tests: nd-fmm-exec `auto_reads_the_level_shapes` (a sparse level Rotation's bits, dense ones
  Batched's, a named m* table), `the_level_shapes_are_one_per_level`,
  `the_columns_per_read_on_hand_shapes`, `the_term_and_the_split_widths`
  (`tests/helmholtz/dense.rs`); `check_batched_term` in `tests/helmholtz_fmm.rs` (the shapes
  and m* the same on every rank and the one-rank tree's, a level sent to Rotation by the term,
  within `DENSE_TOLERANCE` of Rotation, 2 threads and the one-rank FMM bit for bit, the
  library's default against the direct sum and one rank, block widths bit for bit, the node
  budget's share); nd-fmm-validate's columns and a named width (`tests/helmholtz_accuracy.rs`).
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the
  workspace tests at opt-level 1 (2,600 passed), the MPI list at 2 and 4 ranks (24 of 24),
  `helmholtz_fmm` again at 1, 2 and 4 ranks after the last test change; the one-rank debug run
  of `helmholtz_fmm` 526 s at opt-level 0 (load 2–6), `check_batched_term` 91 s of it (21 %).
  Nothing pending.
- Decisions: questions for sign-off in the PR: (1) the default node budget, 8 GiB; (2) CH4.0
  done with its residual at 40–72 threads left to CH4.0f, and CH4.0f's place in the list; (3)
  proposal §6.4 amended for the term and the split. Signed off (the user, 2026-11-12, on #211): (1) "I agree to your
  recommendation", 8 GiB, with a few ranks per node and threads per rank the documented advice;
  (2) "Q2 as recommended", CH4.0 done and CH4.0f off the priority list; (3) "yes to Q3",
  proposal §6.4 and its Appendix A line amended on the PR.
- Laplace: not touched (the Helmholtz operator, builder and batched level call; tests,
  harness, tools; `driver.rs` used, not changed).
- Follow-ups: CH4.0f (roadmap, after CH4.0e), Batched's split across the matrix's rows; CH8.0
  (roadmap, H8; the user, on #211), one copy of the M2L tables per node in an MPI shared window.
  Laplace has no shared tables either: Phase 5N spiked one (node-m2l.md §2.6) and its decision 6
  left it out, to revisit in Phase 5S, which did not take it up.

## 2026-11-12: CH4.0b The worst-box concentration
- Done:
  - `helmholtz_accuracy::Density` (random, a plane wave's trace, constant) and
    `Case::{density, domain, max_points_per_leaf}`; `helmholtz_boxes` (the direct sum at every
    point or a per-box sample, §9.1's box measure, a target's place per level, the levels' parts
    of the error) and its example; `tools/helmholtz/tasks/ch4-0b-runs.sh`.
  - The cause (the M6, Rotation, against the direct sum at every point): placement. A level's
    error at targets beyond 1.5 half-widths from their box centre is 19–45× its RMS within one
    half-width (W1 at kD = 100, the dominant level, 10⁻³ to 10⁻⁸); by an argument from the
    operators' form (not measured) the same for sources. The coarsest
    level on the degree rule's plateau carries most of it (70–96 % of Σ|Δ∇φ|² on W1 at
    kD = 100). W1's six tangent points are box vertices on every level, so the levels' worst
    cases add there; with a margin the worst boxes are boxes the sphere clips at a corner (to
    30.6 ε at 10⁻⁸). Not the lists (one leaf level: the same), the boundary or a defect; which
    operator of a level was not separated.
  - The smooth densities (W1 at kD = 10, 30, 100 on the M6; 500 on Kathleen job 633154): the
    plane wave's trace and the constant density meet ε in ℓ2 at 10⁻³, 10⁻⁶ and 10⁻⁸ under
    Rotation and the default; the constant density is the hardest (∇φ 0.66 ε at kD = 100,
    10⁻⁸); p_w at 10⁻⁶ needs no change. Below D1 the constant density misses ε in ℓ2 (1.5× at
    10⁻⁹, 3.4× at 10⁻¹⁰ on W1 at kD = 100), all from level 2's high-frequency degree.
  - A pointwise criterion would take the rule at ε/10 (10⁻³, 10⁻⁶; 1.1–2.3× the evaluation)
    and ε/30–ε/100 (10⁻⁸; 2.9–5.2×).
  - The report `fmm-validate/results/helmholtz-ch4-0b.md`; raw outputs in
    `~/projects/fmm-archive/{m6,kathleen}/logs/ch4-0b/`.
- Tests: `helmholtz_boxes`' unit tests (offsets, the per-box sample, the level shares, the
  worst boxes); `tests/helmholtz_accuracy.rs` `check_densities` (the plane wave's trace through
  `check_fmm`, the constant density within ε, a named domain and leaf size with the leaves'
  count) and `check_box_study` (the reference against the oracle bit for bit, the box measure
  against `crosscheck` bit for bit), at 1, 2 and 4 ranks.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default
  and workspace tests at opt-level 1, `tests/helmholtz_accuracy.rs` at 2 and 4 ranks, its
  one-rank debug run 95–99 s against `main`'s 83–87 s (loaded M6). Nothing pending.
- Decisions: signed off (the user, 2026-11-12, on #212, "Sign off 1 and 2 as recommended"): (1) ε stays §9.1's
  relative ℓ2 tolerance and the box measure joins §9.1 as a gate bound of 100 ε (proposal §9.1
  and its Appendix A amended; the degree rule's documentation notes the pointwise errors);
  (2) the gates keep §9.1's random charges (D12 unchanged), and CH4.0c, CH4.3 and CH4.4 verify
  on the constant density and the plane wave's trace too (their roadmap lines).
- Laplace: not touched (nd-fmm-validate's Helmholtz modules, tests, tools, docs).
- Follow-ups: CH4.0c (roadmap: its runs include the constant density, which shows the
  high-frequency branch short below 10⁻⁸); CH4.3 and CH4.4 (roadmap: the smooth densities in
  their verification; CH4.4 the 100 ε bound).

## 2026-11-13: CH4.0c The degree rule beyond its measured range
- Done:
  - W1 at kD = 1000 (N = 7,957,748; levels 2 and 3 at x = 216.5 and 108.3, beyond the rule's
    measured x ≤ 65) against the direct sum on Kathleen (one rank × 40 threads): within ε in
    §9.1's ℓ2 at 10⁻⁸, 10⁻⁷, 10⁻⁶ and 10⁻³, under Rotation and the default, for the random
    charges, the plane wave's trace and the constant density; at most 0.83 ε (∇φ over the
    samples and one target per level-8 box, 10⁻⁸, Rotation). No correction, no S7 degrees.
  - The levels at 10⁻⁸ (each raised to the rule at 10⁻¹¹): levels 2–4 0.6 %, 1.0 % and 0.6 % of Σ|e|² (φ),
    level 6 (x = 13.5, p = 27, where the high-frequency branch first exceeds the plateau) 85 %.
  - §9 item 8: the under-resolved W3 (N = 10⁶) within ε at kD = 200 (at most 0.61 ε) and 500
    (0.72 ε), the three densities, 10⁻⁸, 10⁻⁶, 10⁻³, both M2Ls.
  - A defect, fixed: `HelmholtzFmmBuilder` sized the exponential M2L's waves buffer for the
    plan's boxes before setting its bound, so the buffer held a whole level until then (218 GB
    on W3 at kD = 500, refused by the node; job 633324). The bound is set first;
    `HelmholtzOperator::plane_wave_buffer_peak_bytes` reports the most the buffer held.
  - The rule's measured range (10⁻⁸ ≤ ε ≤ 10⁻³, x ≤ 65; checked at x = 108 and 216) stated in
    `helmholtz::degree`'s docs and fmm-exec/CLAUDE.md; CH3.3's 10⁻¹⁸ to 10⁻¹ named as a
    comparison of formulas (review M6, M7).
  - `helmholtz_boxes` prints each run's degrees, errors and times as it finishes;
    `tools/helmholtz/tasks/ch4-0c-runs.sh`. Report `fmm-validate/results/helmholtz-ch4-0c.md`; raw
    outputs in `~/projects/fmm-archive/kathleen/logs/ch4-0c/` (jobs 633320, 633321, 633323,
    633324, 633429–633431).
- Tests: `check_plane_wave_buffer` (`tests/helmholtz_fmm.rs`) asserts the floor build's peak
  buffer is the bound's buffer (red before the fix, green after). The acceptance is the
  machine runs against the direct sum.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default
  and workspace tests at opt-level 1, the MPI list at 2 and 4 ranks (`helmholtz_fmm` 43 s and
  75 s). The opt-level 0 debug time was not measured (one assertion added to an existing check).
  Nothing pending.
- Decisions: question 1 of the PR, proposal §3.5's check at x = 216: signed off 2026-11-13
  after the merge, "Sign off as recommended"; the proposal amended in its own PR.
- Laplace: not touched (the Helmholtz builder and operator, nd-fmm-validate's example, docs).
- Follow-ups: CH4.0d (roadmap: the under-resolved W3's leaves of about one point and the M2L
  of its empty boxes, 61 % of 2.06 million leaves, every V pair run; level 7's M2L 86 % of the
  evaluation at kD = 500; the design of 2026-11-13: empty boxes left out by an opt-in plan rule,
  then V pairs of few points as near pairs); CH4.0g (roadmap: Laplace's empty boxes counted,
  the rule adopted only if it pays); CH4.3 (the high-frequency recalibration; the tightest level at
  kD = 1000 is where the branch leaves the plateau).

## 2026-11-13: CH4.0d1 Empty boxes left out of the lists
- Done:
  - CH4.0d split into CH4.0d1–d3 (the user, 2026-11-13: "d1/d2/d3 (Recommended)"); the design
    of #214 with the W rows of boxes without targets ("Also drop W (Recommended)").
  - `nd-fmm-plan`: the empty-box rule (`src/empty.rs`, `EmptyBoxes`), `PlanRules { near,
    empty_boxes }` with `Plan::with_rules` and `from_key_types_with_rules`, `LeafCounts`' box
    counts and `exchange_with_boxes` (local subtree sums; the coarse blocks' counts all-gathered
    for every top-tree key; the other V and W rows' ghost boxes from their owners in the near
    rule's ghost communicator), `Plan::empty_boxes`. `Plan::new` is `with_rules` with no rule.
  - The top-tree keys are not exempt, unlike #214's design (the user, 2026-11-13: "Global counts
    (Recommended)"): an exemption depends on the rank count and broke the one-rank comparison.
  - `nd-fmm-exec`: `HelmholtzFmmBuilder::empty_boxes` (default on), the rule's plan after the
    routes from their leaf counts; `HelmholtzFmm::empty_boxes`.
  - `nd-fmm-validate`: `Case::empty_boxes`, `Row::{empty_boxes, left_out, remote_multipoles}`,
    `--empty-boxes`; `tools/helmholtz/tasks/ch4-0d1-runs.sh`, `ch4-0d1-tables.py`.
  - Kathleen: the evaluation 0.20–0.56 of the rule off's on W1 at kD = 500 and the
    under-resolved W3 at kD = 500, noise on uniform trees; the build 1.1–1.7× (a second serial
    plan). Report `fmm-validate/results/helmholtz-ch4-0d1.md`; raw outputs in
    `~/projects/fmm-archive/kathleen/logs/ch4-0d1/`.
- Tests: `src/empty_tests.rs` (5); `check_empty_boxes` in `tests/mpi_regressions.rs` (every
  scenario at 1, 2, 4 and 8 ranks: the counts by brute force, the rule's oracle, the exchanges,
  the one-rank plan bit for bit, multipoles from other ranks no longer read); in
  `tests/helmholtz_fmm.rs` (a sphere at kD = 30 and the clusters with separate targets: the rule
  off's values under four M2Ls, 2 threads and one rank bit for bit; `check_plane_wave` now on
  the full plan so its floor still chunks); in `tests/helmholtz_accuracy.rs`.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default and
  workspace tests at opt-level 1 (1,252 and 1,366 passed), the MPI list at 2 and 4 ranks (24 of
  24), `mpi_regressions` at 8; `helmholtz_fmm` again at 1, 2 and 4 after the last change. The
  opt-level 0 one-rank times: `helmholtz_fmm` 460 s (`main` 524 s), `mpi_regressions` 3.9 s
  (`main` 2.0 s). Nothing pending.
- Decisions: signed off (the user, 2026-11-13, on #216, "Please sign off both questions as
  recommended"): (1) the rule on by default under `HelmholtzFmmBuilder`, as built; (2)
  CH4.0d1b next on the priority list, before CH4.0d2.
- Laplace: `Plan::new` unchanged (every Laplace test; counts without a zero give its plan);
  `plan_build_cost` on Kathleen job 633567 within `main`'s spread; no D9 evaluation runs (the
  user, 2026-11-13: "Tests + build time (Recommended)").
- Follow-ups: CH4.0d1b (roadmap: the rule's build cost, one plan build); CH4.0g (Laplace's empty
  boxes, now with the rule to count with).

## 2026-11-13: CH4.0d1b The empty-box rule's build cost
- Done:
  - The design, approved before the code (the user, 2026-11-13: "Approve (Recommended)"): the
    routes need only the box index's local leaves, and every held ghost below another rank's
    blocks is a local box of its owner, so the counts need no first plan.
  - `nd-fmm-plan`: `BoxIndex::of_octree` (collective; the index of `Plan::new` before any row),
    `Plan::with_rules_on` (the plan of `with_rules` on that index; `PlanError::IndexMismatch`),
    `Redistribution::with_index` (`new` calls it with the plan's index),
    `LeafCounts::exchange_with_boxes(octree, &index, …)` in place of the plan-based form (every
    held ghost that is not a top-tree key, and every held ghost leaf, counted by its owner);
    `from_key_types_with_rules` split into the crate-private `index_from_keys` and the rows.
  - `nd-fmm-exec`: `Points::route` on a `BoxIndex` (`Fmm` passes its plan's); the Helmholtz
    builder builds the index, routes on it, counts and builds the plan once, with the rule or
    without.
  - Kathleen jobs 633734 and 633735 (98014e8): the build with the rule 1.00–1.03 of the rule
    off's on W3 at N = 4·10⁶ (CH4.0d1 1.55–1.57), 0.80–0.82 on the under-resolved W3 at
    kD = 500 (1.49–1.50), 0.87–0.91 on W1 at kD = 500, 0.82 at 4 × 10; every checksum
    CH4.0d1's. Report `fmm-validate/results/helmholtz-ch4-0d1b.md`; raw outputs in
    `~/projects/fmm-archive/kathleen/logs/ch4-0d1b/`; `tools/helmholtz/tasks/ch4-0d1b-runs.sh`,
    `ch4-0d1b-tables.py`.
- Tests: `src/empty_tests.rs` (one more: the plan on a prebuilt index, and indexes of other
  keys, levels or with ghost leaves not one); `tests/mpi_regressions.rs` at 1, 2, 4 and 8
  ranks: `BoxIndex::of_octree` against `Plan::new`'s index, the counts of every held box
  against brute force, the plan of one build equal to `Plan::with_rules` on the true counts
  (with the near rule too) and with no rule to `Plan::new`'s, `Redistribution::with_index`
  against `new` (counts, origins, forward bits), the index of another tree (`PlanMismatch`,
  `IndexMismatch`).
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default
  and workspace tests at opt-level 1 (1,253 and 1,367 passed), the MPI list at 2 and 4 ranks
  (24 of 24), `mpi_regressions` at 8. One-rank opt-level 0 times at load 17–20:
  `mpi_regressions` 5.6 s, `helmholtz_fmm` 701 s (CH4.0d1 3.9 s and 460 s at falling load).
  Nothing pending.
- Decisions: none; no questions for sign-off.
- Laplace: unchanged (`Plan::new`, `Redistribution::new` and `Fmm`'s routes the same code on
  the same index; every Laplace test; `plan_build_cost` on Kathleen job 633735 within `main`'s
  spread). No D9 evaluation runs: no evaluation code changed.
- Follow-ups: none new; CH4.0d2 next on the priority list.

## 2026-11-13: CH4.0d2 V pairs between leaves of few points as near pairs
- Done:
  - The design approved before the code (the user, 2026-11-13: "Approve (Recommended)", the
    interface; "As planned (Recommended)", the crossover): `nd-fmm-plan`'s near rule offers V
    pairs between leaves to an opt-in predicate (`NearRule::with_v_pairs`, `VPair`;
    `NearPairs::{v_leaf_pairs, v_converted}`); a converted V entry joins the near row in
    (level, key) order, a ghost one the leaf numbering. `NearRule::new` offers none: Laplace's
    rule and plans unchanged.
  - `nd-fmm-exec`: `HelmholtzFmmBuilder::near_v` (`VNear::{Off, Crossover(n), CostModel}`, off
    by default) on the empty-box rule's counts in the one plan build; `VCosts` per machine class
    (`V_COSTS_X86` from Kathleen, `V_COSTS_NEON` from locust, by the ISA), `v_crossover` (the
    cheapest M2L the setting may run on the level over the P2P per interaction), the crossovers
    agreed over the ranks; `HelmholtzFmm::{near_v, source_points_exchanged, near_interactions}`,
    `HelmholtzOperator::p2p_times`; `operator::auto_plane_wave_levels` (Auto's levels with waves
    as a function, `select_tables`' choice).
  - A defect found in round 1 (job 633811) and fixed: under the exponential M2L merge and shift
    serves a parent's sources to its children by geometric masks, so a pair converted alone
    counted its source twice (φ 4·10⁵× the rule off's). On levels with waves the rule decides
    per (parent, source) (`v_group`; the user, 2026-11-13: "Group per (parent, source)
    (Recommended)"), the builder's levels with waves asserted against the operator's.
  - `nd-fmm-validate`: `Case::near_v`, `Row::{near_v, v_near, source_points, p2p_seconds,
    near_interactions}`, `--near-v off|cost|n|inf` and the table "Near pairs";
    `tools/helmholtz/tasks/ch4-0d2-runs.sh`, `ch4-0d2-tables.py`.
  - Kathleen (three rounds) and locust (two): under Rotation build plus evaluation 0.94, 0.66,
    0.52 of the rule off's at 10⁻³, 10⁻⁶, 10⁻⁸ (median; large trees 0.23–0.90); under the default
    1.03, 1.01, 0.85 on Kathleen, 1.05, 1.04, 1.00 on locust; errors within 1.1× (worst 1.095);
    4 × 10 = 1 × 40; remote multipoles 47–66 %, source points moved 2×. Report
    `fmm-validate/results/helmholtz-ch4-0d2.md`; raw outputs in
    `~/projects/fmm-archive/{kathleen,locust}/logs/ch4-0d2/`.
- Tests: `src/near_tests.rs` (7, two new) and `src/empty_tests.rs` (V with the empty-box rule,
  on a prebuilt index); `check_near_v_rule` in `tests/mpi_regressions.rs` (every scenario at 1,
  2, 4 and 8 ranks: the oracle with V conversions, ghost V leaves' points, the exchanges, the
  multipoles read only fewer, the recorder, the one-rank plan bit for bit); `check_near_v` in
  `tests/helmholtz_fmm.rs` (the cube with rank 0 empty and the sphere; Rotation, PlaneWave, the
  default and Auto with waves; crossovers 0, 100, inf and the cost model: errors within 1.1×,
  2 threads and the one-rank FMM bit for bit, crossover 0 the rule off's bits; the refused
  crossovers in `check_errors`); `tests/helmholtz/v_crossover.rs`; `check_near_v` in
  nd-fmm-validate's `tests/helmholtz_accuracy.rs`.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default and
  workspace tests at opt-level 1 (1,256 and 1,370 passed), the MPI list at 2 and 4 ranks (24 of
  24), `mpi_regressions` at 8. One-rank opt-level 0 times at load 16–20: `mpi_regressions` 4.2 s, `helmholtz_fmm` 766 s
  (CH4.0d1b 5.6 s and 701 s at load 17–20). Nothing pending.
- Decisions: the report's question 1, the default: signed off 2026-11-13 (the user: "I agree
  with your recommendation"): `VNear::Off` stays the default; CH4.0d3 sweeps the leaf size with
  the rule off and with `VNear::CostModel` and proposes the two together.
- Laplace: `Plan::new` and `Plan::with_near_rule` without a V predicate unchanged (every Laplace
  test, `mpi_exec`, `invariance` at 2 and 4 ranks); `plan_build_cost` on Kathleen job 633816
  within `main`'s spread; Laplace's `fmm.rs`, the drivers and the pipeline untouched; no D9
  evaluation runs (no Laplace evaluation code changed).
- Follow-ups: CH4.0d3 (roadmap: the leaf size swept with the V rule off and with its cost
  model, the two proposed together).

## 2026-11-14: CH4.0d3 The leaf size and c_leaf
- Done:
  - Round 1 (Kathleen 633910, 633911; locust): the leaf size alone, 32–1024 points with the V
    rule off and by its cost model; 256 faster on build plus one evaluation (Kathleen 0.72,
    0.67, 0.61× at 10⁻³, 10⁻⁶, 10⁻⁸), but P2L and M2P, the W and X pairs, 40–67 % of the
    evaluation on adaptive trees and trees with leaves on two levels slow (W3 at kD = 100 with
    128 points: 3× the evaluation). The user, 2026-11-14: "Add W/X rule here (Recommended)",
    "Yes, sweep 1 and 2 (Recommended)" (the plan's open questions 1 and 2).
  - `nd-fmm-exec`: `HelmholtzFmmBuilder::near_wx` (`WxNear::{Off, Crossovers, CostModel}`)
    through `NearRule::new`'s `LeafPair` predicate in the one plan build (no plan change);
    `WxCosts` per class (`WX_COSTS_X86` from Kathleen 634049, `WX_COSTS_NEON` from locust),
    `wx_costs`, `wx_crossovers`, agreed over the ranks; `HelmholtzOperator::kind_times` (P2M,
    M2M, L2L, L2P, P2L, M2P per level); `HelmholtzFmm::{max_points_per_leaf, c_leaf,
    leaves_by_level, far_interactions, near_wx}`. The proposed defaults:
    `helmholtz::default_max_points_per_leaf(tolerance, isa)` (x86 256; NEON 128 at ε ≥ 10⁻⁷,
    256 below; agreed in step 2's all-reduce), `DEFAULT_C_LEAF` = 2, `VNear::CostModel`,
    `WxNear::CostModel`.
  - `nd-fmm-validate`: `Case::{c_leaf, near_wx}`, the `Row` fields of the tree and the leaf
    operators, `--leaf-size`, `--c-leaf`, `--near-wx`, the tables "Leaves" and "Leaf
    operators"; `tools/helmholtz/tasks/ch4-0d3-runs.sh`, `ch4-0d3-tables.py` (`cases`, `summary`,
    `checksums`, `wx`).
  - Round 2 (Kathleen 634080, 634081; locust): sizes × V rule × W and X rule × c_leaf 1, 2;
    round 3 (Kathleen 634114, 634115; locust): the defaults as built against the default
    before, ABBA: build plus one evaluation 0.64, 0.53, 0.41× on Kathleen and 0.83, 0.75, 0.57×
    on locust (evaluation 0.72, 0.40, 0.26 and 0.87, 0.56, 0.43); the losers listed (Kathleen's
    evaluation alone at 10⁻³ on three cases up to 1.43×; locust's small cube and W3 4–9 % at
    10⁻³ and 10⁻⁶); no φ or ∇φ above ε in any run (at most 0.16 and 0.45 ε); 4 × 10 = 1 × 40 bit
    for bit at the defaults. Report `fmm-validate/results/helmholtz-ch4-0d3.md`; raw outputs in
    `~/projects/fmm-archive/{kathleen,locust}/logs/ch4-0d3/`.
- Tests: `check_near_wx` (clusters and sphere: crossover 0 the rule off's bits, named, every
  pair, the cost model alone and with the V rule; errors within 1.1×, far interactions no more,
  2 threads and the one-rank FMM bit for bit), `check_leaf_sizes` (8 and 512 points, c_leaf 2:
  settings, leaves, kind times, errors, 2 threads, one rank) and `check_defaults` (the sphere
  with a tolerance, the clusters with named degrees: the defaults as built, the named settings'
  bits, errors, 2 threads, one rank) in `tests/helmholtz_fmm.rs`, whose `default_builder` now
  names the settings before; `tests/helmholtz/leaf_rule.rs` (the rule's table, monotone,
  `DEFAULT_C_LEAF` one level coarser); `tests/helmholtz/v_crossover.rs` (the W and X
  crossovers' closed form and p = 15 values); `check_leaves`, `check_near_wx` in
  nd-fmm-validate's `tests/helmholtz_accuracy.rs` (whose `case` names the tree before).
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default and
  workspace tests at opt-level 1 (1,260 and 1,374 passed), the MPI list at 2 and 4 ranks (24 of
  24; `helmholtz_fmm` 29.5 and 28.8 s); `helmholtz_fmm`'s one-rank opt-level 0 run 666 s at load
  15–19 (CH4.0d2 766 s at 16–20); after the self-review's edits fmt, workspace Clippy, docs, the
  `helmholtz` unit tests, the doctests, the harness test and `helmholtz_fmm` again. Nothing
  pending.
- Decisions: the PR's questions 1–4 signed off as built (the user on #219, 2026-11-14: "I agree with the recommendation"): (1) the leaf size
  rule (the alternatives not taken: by the evaluation alone; x86 1024 below 10⁻⁷; NEON with one
  plane 256 from 10⁻⁶), (2) `WxNear::CostModel`, (3) `VNear::CostModel` (the P2P's phase range
  44 c_leaf), (4) c_leaf 2, D11 amended (CH4.3 re-decides with the high-frequency rule); the
  proposal amended at §3.7 and Appendix A.
- Laplace: not touched (`FmmBuilder`, `fmm::default_max_points_per_leaf`, the drivers, the
  pipeline, `nd-fmm-plan`, `nd-octree`, `nd-fmm-simd` unchanged; every Laplace test and the MPI
  list pass).
- Follow-ups: CH4.3 (roadmap: c_leaf re-decided with the per-level high-frequency rule);
  CH4.0e next (the comparison under the defaults).

## 2026-11-16: CH4.0e The comparison under the default, and H4's expected gain
- Done:
  - CH3.6's matrix (19 cases × 10⁻³, 10⁻⁶, 10⁻⁸) under the defaults as they stand after
    CH4.0d3 on four splits per machine (Kathleen 1 × 40 to 8 × 5, locust 1 × 72 to 8 × 9), ABBA,
    beside FMM3D's `default` and `fastker` on every core over an eps grid 10⁻³–10⁻⁹, both against
    the same sampled direct sum; the same requested ε and matched accuracy (the fastest grid eps
    at least as accurate in φ and ∇φ). Kathleen jobs 634358, 634359, 634367–634370, 634373,
    634380; locust on 2026-11-15/16. Report `fmm-validate/results/helmholtz-ch4-0e.md`; raw
    outputs in `~/projects/fmm-archive/{kathleen,locust}/logs/ch4-0e/`;
    `tools/helmholtz/tasks/ch4-0e-runs.sh`, `ch4-0e-tables.py`.
  - Ours 0.69–0.93× `fastker` at matched accuracy on Kathleen and 0.27–0.38× on locust
    (geometric means by ε); W1 at kD = 500 9.9–19.9 s on Kathleen against `fastker`'s
    33.4–49.1 s (CH3.6: 32–100 s); FMM3D faster only on sub-second cases, where our build is
    46–96 % of our time and our evaluation alone beats FMM3D's call.
  - H4's gain bounded: inside D1 only W1 at kD = 500 has levels with k a ≥ 8 on RCR; bound
    14–31 % of build plus one evaluation (36–61 % of the evaluation), S6's diagonal pairs alone
    13–30 %, with S6's unoptimised conversions 6–14 %; W1 at kD = 1000 27–42 %, 27–41 % and
    9–17 %; H4's transfer functions 0.2–0.6 s of build in parallel, 5.7–21 s serially.
  - Found: the build barely uses the threads; level 2's Rotation M2L is split by box only
    (28–48 % of linear) and forms its blocks per pair at p = 131 (`nd-fmm-validate`:
    `Case::block_budget`, `Row::m2l_blocks_stored`, `--block-budget`; storing them net
    0.92–1.03×); our RCR per pair 1.9–3.3× S6's prototype on the same core.
  - B5: per core Grace runs the M2L levels 1.9–2.4× faster than Cascade Lake, × 1.8 cores, both
    evaluations at 54 % of linear.
  - A defect of the run script found and fixed before any reported run: GNU `nproc` honours
    `OMP_NUM_THREADS`, so FMM3D's first round ran on one thread (Kathleen 634360–634363, locust's
    first FMM3D stage); cancelled, kept apart, unused.
- Self-review (subagent): no blocking defect; its method points taken into the report and the
  tables script (the pairs-alone estimate, the bound by the admitted share, FMM3D's faster
  variant, the launch spreads, the one-core table).
- Tests: `check_block_budget` in `nd-fmm-validate`'s `tests/helmholtz_accuracy.rs` (blocks formed
  per pair against stored ones, bit for bit, on W1 at kD = 30); the runs' checksums equal over
  every split and launch per machine.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default
  and workspace tests at opt-level 1 (1,261 and 1,375 passed); `helmholtz_accuracy`'s one-rank
  opt-level 0 run 246 s at load 2–3 (241 s with `main`'s test file). No MPI list (no library
  crate changed). Nothing pending.
- Decisions: questions for sign-off (the PR, report §7): (1) H4's go-ahead and order, CH4.0h and
  CH4.0i recommended before H4; (2) the block budget's default kept.
- Laplace: not touched (no library crate changed).
- Follow-ups: CH4.0h (the build by part, and parallel) and CH4.0i (the coarse RCR levels),
  roadmap lines added and on the priority list.
- Sign-off (the user on #220, 2026-11-16: "Both questions as recommended."): (1) H4 goes ahead
  after CH4.0h and CH4.0i, then CHA.1–CHA.3, CH1.3d, CH4.1–CH4.5; (2) `DEFAULT_BLOCK_BUDGET`
  stays 512 MiB. Next: CH4.0h.

## 2026-11-16: CH4.0h The Helmholtz build by part, and parallel
- Done:
  - The build timed by part: `HelmholtzBuildTimings`, `HelmholtzFmm::build_timings`,
    `TableTimings`, `HelmholtzOperator::table_timings`; `nd-fmm-validate`'s `Row::build_parts`
    and the table "Build". The profile on locust (W1 at kD = 500): the build serial throughout
    (4.2–5.9 s on one core and on 72 threads), the RCR tables 1.5–4.2 s of it and built twice at
    10⁻⁸; the plan with its rules, the routes and the octree 1.4–2.4 s.
  - `nd-fmm-tables`: `parts::{Parts, Serial}`; `HelmholtzTables::build_by` with a `TableChoice`
    and `set_m2l_blocks`; `DenseM2l`, `BatchedM2l`, `ClassM2l::build_on` from M2L-only f64
    tables of their own levels; `PlaneWaveM2l::build_with_reach_on`. `nd-fmm-exec`:
    `HelmholtzOperator::{unbuilt, build_tables}` (the builder's tables built once, with every
    setting and the pool named first), `select_tables` with each level's M2L first and the M2L
    blocks on RCR levels alone, every table and the scratch sets on the pool (`PoolParts`).
  - Runs (Kathleen job 634392; locust): W1 at kD = 500 at the node's best split 0.22–0.23 of one
    core on Kathleen and 0.15–0.19 on locust, at one rank per node 0.44–0.50 and 0.46–0.66 (the
    shared steps); 0.15–0.33 of CH4.0e's build at the best split; CH3.6's matrix's builds
    0.34–0.59 of CH4.0e's (geometric means); every checksum (the build stage and 228 of the
    matrix) CH4.0e's. A single build peaks lower than `main`'s; three builds in one process
    1.9 GB higher (the worker threads' arenas). Report `fmm-validate/results/helmholtz-ch4-0h.md`;
    raw outputs in `~/projects/fmm-archive/{kathleen,locust}/logs/ch4-0h/`;
    `tools/helmholtz/tasks/ch4-0h-runs.sh`, `ch4-0h-tables.py`.
- Self-review (subagent): no defect; it repeated the table hashes on a copy of `main`. Taken:
  the build's check against a wall clock (it compared the total with its own definition), one
  result per part asserted after every map, the harness's sums on one rank only, the run
  script's comment, CH4.0e's one-core baseline in the tables script, the records.
- Tests: `nd-fmm-tables` `tests/helmholtz/parts.rs` (every build on a reverse-order map of three
  threads against the serial build through every application, the matrices and the plane-wave
  tables; the restricted builds' M2L; the refusals; the blocks of named levels; the ignored
  hashes, the same before and after); `nd-fmm-exec` `tests/helmholtz/build.rs` (the unbuilt
  operator against the setters on a built one under every M2L, every pair body bit for bit);
  `check_build_timings` in `tests/helmholtz_fmm.rs`; the build's parts in `check_block_budget`
  of `nd-fmm-validate`'s `tests/helmholtz_accuracy.rs`; every 2-thread check now also holds the
  pool's tables to one thread's serial ones.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default and
  workspace tests at opt-level 1 (1,270 and 1,384 passed), the MPI list at 2 and 4 ranks (24 of
  24); the one-rank opt-level 0 runs `helmholtz_fmm` 510 s, `helmholtz_accuracy` 252 s,
  `nd-fmm-exec`'s `tests/helmholtz/` 44 s, `nd-fmm-tables`' 35.9 s (`main` 35.5 s). Nothing
  pending.
- Decisions: questions for sign-off (the PR, report §8): (1) the acceptance read at the node's
  best split; (2) CH4.0j on the priority list beside CH4.0i, CH4.0k off it; (3)
  `nd-fmm-tables`' rule "Builds are serial" amended to "deterministic, in parts on a caller's
  threads".
- Laplace: not touched (`nd-fmm-tables`' Laplace tables, the drivers, the pipeline,
  `nd-fmm-plan`, `nd-octree`, `nd-fmm-simd` unchanged; every Laplace test and the MPI list
  pass).
- Follow-ups: CH4.0j (the exponential M2L's tables within a level in parts) and CH4.0k (the
  shared build steps on the node), roadmap lines added.
- Sign-off (the user on #221, 2026-11-16: "Please sign off questions as recommended."): (1) the acceptance met,
  read at the node's best split; (2) CH4.0j on the priority list beside CH4.0i (item 6), CH4.0k
  off it; (3) `nd-fmm-tables`' rule amended ("deterministic; a build's parts may run on a
  caller's threads, the same bits; the crate runs no thread"). Next: CH4.0i.

## 2026-11-16: CH4.0i The coarse RCR levels
- Done:
  - `nd-fmm-tables`: `HelmholtzTables::{m2l_contribution, m2l_contribution_len, m2l_classes}`
    and `add_m2l_contribution` (the two in turn `m2l` bit for bit); `HelmholtzScratch` keeps
    its last per-call y-blocks with their degree and angle.
  - `nd-fmm-exec`: the Rotation M2L by pairs (`RcrSplit::{Auto, Boxes, Pairs}`,
    `rcr_by_pairs`, `RCR_PAIR_MIN_DEGREE` 48, `RCR_PAIR_FEW_DEGREE` 30, `RCR_PAIR_SHARE` 4;
    `HelmholtzOperator::{with_rcr_split, with_rcr_buffer, with_rcr_levels, rcr_counts}`,
    `HelmholtzFmmBuilder::{rcr_split, rcr_budget}`, `DEFAULT_RCR_NODE_BUDGET` 1 GiB per node;
    the private `operator_rcr.rs`): a level's pairs in row-order chunks, each contribution
    into its slot in (angle, distance) order on the pool, then each target's adds in row
    order, so `main`'s bits at every split, thread count, buffer and rank count. `driver.rs`
    untouched.
  - `nd-fmm-validate`: `--rcr-split`, `Row::{rcr_split, rcr_by_pairs}`, `rotation by pairs`
    in `--levels`; the `helmholtz_rcr_pair` example; `tools/helmholtz/tasks/ch4-0i-runs.sh`,
    `ch4-0i-tables.py`.
  - Runs (Kathleen jobs 634393, 634402, 634421; locust 2026-11-16): level 2 of W1 at kD = 500
    by pairs 0.55–0.69× by boxes at one and two ranks per node, 0.23–0.40× at 4 and 8, 0.56–0.60× on
    one core (the class order and the kept blocks); against CH4.0e's one core 0.75–0.78 of
    linear at locust 1 × 72, 0.68–0.80 at Kathleen 1 × 40 and 0.89–0.91 at 2 × 20, 0.40–0.54
    against the one core by pairs; the evaluation 0.50–0.91× by boxes. Why not 70 % of the new one core:
    each pair at p = 131 reads a 12 MB coaxial table and 12 MB of y-blocks, from memory on every
    thread (fewer formations per task: no gain; level 2's blocks stored: locust 0.58–0.69,
    Kathleen +0.01–0.10, 601 MB per rank and 1.08–1.13× at 8 × 5, so the block budget stays).
    The pair 1.80–2.41× S6's prototype on the same Grace core (S6 rerun: 0.606 ms at p = 72,
    3.84 ms at p = 131). Auto's first rule (targets < 4 × threads) replaced by the degree rule
    after forcing pairs on every Rotation level (losses 1.1–3.8× at p = 7–15, even at
    p = 18–24, wins at p ≥ 30 with 64 boxes and p ≥ 66); CH3.6's matrix under it 0.974× by
    boxes on locust (57 rows, 0.67–1.04). Every checksum equal to CH4.0h's. Report
    `fmm-validate/results/helmholtz-ch4-0i.md`; raw outputs in
    `~/projects/fmm-archive/{kathleen,locust}/logs/ch4-0i/`.
- Self-review (subagent): no bit-identity defect in the pair path. Taken: the acceptance read
  at the plan's splits (locust 1 × 72 meets 0.70 against CH4.0e's one core; the report had
  it the other way) and its serial gain stated; ranges in the report; the rule's thresholds
  stated as between measured degrees, and W1 at kD = 1000 run for a many-box level at p ≥ 48;
  the pooled pair path with the default buffer in CI; Auto's check not vacuous; the counts
  presized; the kept blocks' key cleared before forming; `fmm-exec/CLAUDE.md`'s rule text.
- Tests: `nd-fmm-tables` `tests/helmholtz/contribution.rs` (the split, a row in order, kept
  blocks, bit for bit); `nd-fmm-exec` `tests/helmholtz/rcr_split.rs` (the rule) and
  `check_rcr_split` in `tests/helmholtz_fmm.rs` (every split, 1, 2, 3 and 20 threads, the
  buffer's floor, two vectors, Rotation and Auto, against by boxes bit for bit, and the
  one-rank FMM); `check_rcr_split` in `nd-fmm-validate`'s `tests/helmholtz_accuracy.rs`.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default
  and workspace tests at opt-level 1 (1,274 and 1,388 passed), the MPI list at 2 and 4 ranks
  (24 of 24); the one-rank opt-level 0 runs `helmholtz_fmm` 511 s (510 before), `helmholtz_accuracy`
  249 s (252), `nd-fmm-exec`'s `tests/helmholtz/` 42.6 s (44), `nd-fmm-tables`' 36.7 s (35.9).
- Decisions: the PR's questions 1–3 (report §7) signed off 2026-11-16 as recommended (the
  user on #222: "Sign off all three questions as recommended."): (1) the acceptance met, read against CH4.0e's one
  core; (2) `RcrSplit::Auto` by degree the default; (3) CH4.0l off the priority list.
- Laplace: not touched (`driver.rs`, Laplace's operator and tables, `nd-fmm-plan`,
  `nd-octree`, `nd-fmm-simd` unchanged; every Laplace test and the MPI list pass).
- Follow-ups: CH4.0l (the RCR pair: a class's pairs at once, and vectorised chains), roadmap
  line added, off the list (question 3).

## 2026-11-16: CH4.0j The exponential M2L's tables within a level in parts
- Done:
  - `nd-fmm-tables` (`helmholtz::plane_wave` only): `QuadratureNodes` (a quadrature's nodes, each
    node's counts a part), `LevelLayout` and `LevelPart` (a `PlaneWaveLevel`'s node values and
    frames' rotation blocks as parts), `ShiftOffsets` and `build_levels` in `merge` (three maps
    of the caller's `Parts`, every level's parts together); a level's shift tables kept one
    allocation each (`Shifts`, its `Debug` the flat list's text). `Quadrature::with_reach`,
    `PlaneWaveLevel::new`, `MergeLevel::with_reach` and `PlaneWaveM2l::build_with_reach_on` run
    them; no public API, value or layout changed; `nd-fmm-exec` unchanged (its pool already
    reaches `build_with_reach_on`).
  - Runs (locust 2026-11-16, 1 × 72; Kathleen job 634435, node-c11b-047, 1 × 40): a level's
    build by part on one thread (quadrature counts 51–76 %, shift tables 20–45 %,
    `PlaneWaveLevel` 1–11 %); CH3.6's matrix at one rank per node, `main` (45dcc10) and the
    branch in turn, 76 launches per machine, every checksum CH4.0h's. The plane-wave tables'
    build part 0.05–0.29 of CH4.0h's on locust (2–9 ms), 0.08–0.42 on Kathleen (4–29 ms); the
    build of the case-ε pairs under 1 s at most half CH4.0h's on 8 of 51 (locust) and 12 of 43
    (Kathleen), the others above half even without plane-wave tables (39, 28: the plan, routes
    and octree, Batched's matrices at 10⁻³) or 0.05–0.11 above that floor (4, 3). On locust
    W1 at kD = 100's remaining 6.5 ms: 2.0 ms the first parse of FMM3D's quadrature file.
    Report `fmm-validate/results/helmholtz-ch4-0j.md`; raw outputs in
    `~/projects/fmm-archive/{kathleen,locust}/logs/ch4-0j/`; `tools/helmholtz/tasks/ch4-0j-runs.sh`,
    `ch4-0j-tables.py`.
  - Found: the timing test's first map started its threads per call (7 ms at 72 threads on
    locust whatever the level); dropped, the time on many threads is the FMM's pool's.
- Self-review (subagent): no code defect; the bit identity read through value by value. Taken:
  the report's distance from the floor (0.05–0.07 and 0.08–0.11, not "within 0.06"), the case
  above ½ without its tables, the parts' shares, iprec 1 named in the tests (the rule gives
  iprec 2 at 10⁻³), the oracle's reach stated (the hashes hold the steps to `main`).
- Tests: `nd-fmm-tables` `tests/helmholtz/parts.rs`: the plane-wave tables on threads against
  serial (seven cases: real and complex k̂₀, the rule at 10⁻³, 10⁻⁶ and 10⁻⁸, iprec 1 named,
  reach 4), each level in parts against the level by its public steps, the ignored
  `time_a_levels_parts`; `print_the_hashes` `main`'s and CH4.0h's (plane waves
  bc43acd5206e0682, 2b62dea0a7d6d982, 38d11660252af3c9, b9419e1bdc4071ca).
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default
  and workspace tests at opt-level 1 (1,275 and 1,389 passed), the MPI list at 2 and 4 ranks
  (24 of 24); `nd-fmm-tables`' `tests/helmholtz` at opt-level 0 37.8 s at load 12 (36.7 s);
  `cargo test -p nd-fmm-tables --release -- --ignored` (19 passed, 38 min). Nothing pending.
- Decisions: questions for sign-off (the PR, report §6): (1) the acceptance as read, met; (2)
  CH4.0k unchanged, off the priority list.
- Laplace: not touched (`nd-fmm-tables`' Laplace tables, `nd-fmm-exec`, `nd-fmm-plan`,
  `nd-octree`, `nd-fmm-simd` unchanged; every Laplace test and the MPI list pass).
- Follow-ups: none new; CH4.0k's line notes it is now most of the small cases' build.
- Sign-off (the user on #223, 2026-11-16: "Yes to both questions"): (1) the acceptance met as read; (2)
  CH4.0k stays off the priority list. Next: CHA.1–CHA.3.

## 2026-11-19: CHA.1 The spikes out of the workspace
- Done: the twelve spikes a workspace of their own (`spikes/Cargo.toml`: the product crates by
  path, the CubeCL pins repeated, green-kernels, pulp and its rlst `[patch]`; one
  `spikes/Cargo.lock` seeded from the root's; target `target/spikes`); the root
  `exclude = ["spikes"]`, its lock 30 packages smaller (rlst 0.10.2, green-kernels, pulp, the
  spikes), no version changed; `deny.toml`'s spike exclusions gone; `spikes/README.md` (how to
  build each, what cites it); root CLAUDE.md (Layout, the CubeCL pin, rlst), `/verify`,
  `/next-task`, `fmm-validate/CLAUDE.md`, `workspace-structure.md`, `simd-p2p.md` §8.4; the
  three spike scripts that built from the root. Record `docs/helmholtz/tasks/CHA.1.md`.
- Tests: none new. The spikes' own: `cargo check --all-targets` and `cargo test` from
  `spikes/` (70 passed, 0 failed); p2p-simd's main binary (C3S.4's reference) in release, its
  error columns equal to `results-m6.md` on all 1,208 kernel rows, not timed.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs,
  `cargo check --workspace --all-targets`, `cargo deny --locked check licenses`, no fftw-sys,
  the default and workspace tests at opt-level 1 (1,275 and 1,319 passed: the 70 spike tests
  left the root), the MPI list at 2 and 4 ranks (24 of 24). Nothing pending.
- Decisions: signed off 2026-11-19 at the plan (the user): "Keep all, none archived
  (Recommended)"; "One spikes workspace (Recommended)". Proposal §6.1 amended (Appendix A).
- Laplace: not touched (no product source, dependency version or default-member feature
  changed; `--workspace` builds no longer unify cubecl-gemm's `metal,cpu` into nd-fmm-kernels).
- Follow-ups: none. `approx` in the root `[workspace.dependencies]` has no user (not
  spike-only; left, CHA.10's housekeeping may take it).

## 2026-11-19: CHA.2 `unsafe` enforced
- Done: `[lints.rust] unsafe_code` in each crate's `Cargo.toml`, so every target is checked
  (lib, tests, examples, benches, bins, feature-gated code): `forbid` in nd-octree, nd-fmm-math,
  -ref, -tables, -exec, -validate and -bench, `deny` in nd-fmm-plan, whose one exception, the
  counting allocator of `fmm-plan/examples/plan_build_cost.rs`, is allowed in that file with its
  reason (a `// SAFETY:` comment per block now). `points_to_morton` (`octree/src/octree.rs`)
  reads with `get_value([i])` and an `expect` in place of its three unchecked reads: the safe
  forms measured 1–9 % slower in that function on the M6 (`get_value().unwrap()` 1.064–1.072× by
  medians, the column's value iterator 1.013–1.070×; three builds of the library against one
  unchecked copy, since within one binary the generic function's codegen moved 2.4× with a
  neighbour), 1–2 ms per 10⁷ points. The PR first kept the block by the letter of the *Done
  when*; the user then chose safe code and `forbid` (below). Root CLAUDE.md's rule names the
  lint and the exception; `octree/CLAUDE.md`, `fmm-plan/CLAUDE.md`, `workspace-structure.md`.
  Record `docs/helmholtz/tasks/CHA.2.md`; raw outputs `~/projects/fmm-archive/m6/logs/cha-2/`.
- Self-review (subagent): nothing blocking; the timing table matches the raw outputs. Taken: the
  plan's ms figures and call count, a `// SAFETY:` per block in the allocator, the wording of
  root CLAUDE.md and `workspace-structure.md`.
- Tests: none new. Checked by hand, not committed: `unsafe {}` in a test of nd-fmm-math fails,
  `#[allow(unsafe_code)]` under its `forbid` is E0453, `unsafe {}` in nd-octree's library tests
  failed under `deny` and with an allow is E0453 under `forbid`.
- Checks: `/verify` on the M6, run in full twice (before and after the move to safe code and
  `forbid`): fmt, Clippy (default, examples, workspace), docs, `cargo check --workspace
  --all-targets`, `cargo deny --locked check licenses`, the default and workspace tests at
  opt-level 1 (1,275 and 1,319 passed), the MPI list at 2 and 4 ranks (24 of 24); the first time
  also Clippy of nd-fmm-exec, -validate and -bench with `cpu,metal`, their check with `cuda`,
  nd-fmm-kernels' Clippy with `cpu,metal`, no fftw-sys. After the move, `#[allow(unsafe_code)]`
  in nd-octree's tests is E0453. Nothing pending.
- Decisions: signed off 2026-11-19 at the plan (the user, all three as recommended): "[lints.rust]
  per crate (Recommended)", "M6, now (Recommended)" (the timing), "Skip D9 runs (Recommended)".
  On #225, the same day, after the user asked whether to make `points_to_morton` safe ("The
  degradation with safe code in points_to_morton is very minor") and the recommendation to do
  so with `forbid` for nd-octree: "Please go ahead with forbid." (past the *Done when*, which
  had `deny` for nd-octree and kept the block if measurably slower).
- Laplace: nd-fmm-plan's generated code unchanged; nd-octree's `points_to_morton` reads the same
  `f64` values with checks, so every key is `main`'s bit for bit (every Laplace test and the MPI
  list pass), 1–2 ms per 10⁷ points in the build. No D9 run (signed off: the benchmarks time the
  evaluation).
- Follow-ups: none. A `points_to_morton` without checks and without `unsafe` would need a
  contiguous-data bound on its public signature; not proposed.

## 2026-11-19: CHA.3 The superseded M2L configuration removed
- Done: Phase 5N's node rule, unused since Phase 6 T11, removed (review 2026-11-12 P1):
  `M2lStrategy::{AUTO_DENSE_MAX_P, AUTO_DENSE_RANK_BYTES, AUTO_DENSE_NODE_BYTES, resolve}`,
  `NodeContext::{ranks_per_node, node_budget, dense_node_bytes}` (`NodeContext::new(p,
  value_bytes)`; `one_rank` and `dense_rank_bytes` kept), `FmmBuilder::dense_node_budget`; in
  `FmmBuilder::build` step 2's all-reduce carries the point count alone (the ranks per node fed
  only the removed field; step 7 still agrees them for `ThreadingReport::ranks_per_node`). The
  harness: `scaling --budget`, `Settings::dense_node_budget` and the summary's `budget_mb` gone
  (`dense_rank_mb`, `dense_node_mb` kept); `tools/scaling/run.sh` no longer passes `--budget`,
  `BUDGET` kept for `auto_resolves`. The rule's history from `resolve_on_node`'s rustdoc in
  `docs/design/node-m2l.md` §11; the stale sentences that `Auto` depends on the ranks per node
  restated (`fmm.rs`, `threading.rs`, three test files, `scaling.rs`, `fmm-exec/CLAUDE.md`,
  `fmm-validate/CLAUDE.md`, `workspace-structure.md`). Record `docs/helmholtz/tasks/CHA.3.md`.
- Self-review (subagent): no code defect; blocking: `fmm.rs`'s module docs still described step
  2's two-value all-reduce and the cost model's ranks per node; fixed, with its non-blocking
  stale sentences, two long lines, `run.sh`'s comment and a sentence of the old rustdoc §11 lacked.
- Tests: `tests/operator/strategy.rs` over both precisions and p = 0–20 (the ranks × budgets
  loops, the constants and the deprecated `resolve` block gone); `tests/mpi_exec.rs`'s
  **the strategy rule on the node** with `Auto`, `Dense` and `Rotation` named. `Auto`'s choice and
  reason on `main` over the old grid (1–128 ranks × six budgets, one per cell) and on the branch:
  the 42 (precision, p) lines identical.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace; nd-fmm-exec with
  `cpu,metal`), docs (also nd-fmm-exec with `cpu`), `cargo check --workspace --all-targets`,
  `cargo check -p nd-fmm-exec --features cuda`, `cargo check -p nd-fmm-validate --examples
  --features cpu`, the default and workspace tests at opt-level 1 (1,275 and 1,319 passed), the
  MPI list at 2 and 4 ranks (24 of 24); `scaling` at one rank without `--budget`, `run.sh`'s dry
  run. No manifest changed (no `cargo deny`). Nothing pending.
- Decisions: signed off 2026-11-19 at the plan (the user, all four as recommended): "Go ahead
  (Recommended)"; "Keep the name (Recommended)" (`one_rank`); "Drop budget_mb only
  (Recommended)"; "Skip D9 runs (Recommended)".
- Laplace: no evaluation code changed; `Auto`'s choice is the same function of (p, precision),
  so every output is `main`'s (every Laplace test and the MPI list pass). Public API removed, named
  in the PR. No D9 run (signed off).
- Follow-ups: none. Recorded commands of past phases that pass `--budget`
  (`docs/design/optimisation.md`, Phase 6 T1) reproduce at their commits; CHA.10 separates
  `run.sh`'s task-named cases, `auto_resolves` among them.

## 2026-11-19: CH1.3d1 The diagonal form in nd-fmm-ref
- Done: CH1.3d split in two (the code; then §3.15's revision for sign-off, CH1.3d2).
  `nd_fmm_ref::helmholtz::diagonal`: S6's grid (`Grid`: 2p + 1 Gauss–Legendre rings, N_φ = 4p + 4),
  `s2f` and `f2r` (per ring, the DFT as a product), the transfer function in the stored
  normalisation T̂ = e^{Im z} T computed in double-double and rounded once (`Transfer`, with
  `permuted` through the 34 classes' sample permutations: `classes`, `class_of`, `Symmetry`),
  `m2l` from a stored multipole to a stored local with RCR's factor 4π ik e^{2β − Im(k)|t|}, the
  bound E of proposal §3.6 (`bound`, `BoundConstants`, `THETA`), a private double-double port of
  S7's. No convention changed. Record `docs/helmholtz/tasks/CH1.3d1.md`.
- Tests: `fmm-ref/tests/helmholtz/diagonal.rs` (18, 2 ignored), 5 unit tests and 6 doctests: against RCR
  within 2E on the 34 classes at k a 2.83–54, p 7–82 (largest measured/E 1.23 to k a = 32, 1.99
  at k a = 54 at E's floor, where f64 RCR rounds 2.4× more than the diagonal form against the
  projection), weakly damped k, f32 (0.06 of 2E), the 316 offsets (0.48 of 2E); the direct sum;
  S → F → R; the signature of a charge; the permutations; the grid's quadrature.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default and
  workspace tests at opt-level 1 (1,301 and 1,345 passed, 26 new; the self-review's one
  test more passes on its own), `cargo clippy -p nd-fmm-ref
  --all-targets`, the ignored diagonal tests in release; the `helmholtz` executable's debug time
  unchanged (47 s). Not run: the MPI list (no MPI crate or code they call changed). Nothing
  pending.
- Decisions: "within the bound E" read as measured ≤ 2E (CH0.6's acceptance, θ = 1/2), and the
  split into CH1.3d1 and CH1.3d2, both signed off 2026-11-19 by the user on #228 ("Agree to both questions").
- Laplace: not touched (a new module of `nd-fmm-ref`'s `helmholtz`; no manifest).
- Follow-ups: CH1.3d2 (roadmap, next); a note in CH4.2's line (its trusted path; RCR's floor).

## 2026-11-19: CH1.3d2 CONVENTIONS §3.15 revised
- Done: `CONVENTION_VERSION` 4. §3.15 "Signatures" fixed from CH1.3d1's code and S6's
  proposal: the grid (2P − 1 Gauss–Legendre rings, N_φ a multiple of 4 and ≥ 4P − 3, 4P in
  `nd-fmm-ref`; sample i N_φ + j), the stored signature F̂ = e^{−β} F, the stored transfer
  function T̂ = e^{Im z} T to l ≤ 2p from extended precision, the diagonal M2L
  G = 4π ik e^{2β − Im(k)|t|} T̂ F̂ and F → R, the identity, the 34 classes' sample permutations;
  the buffers' layout, the fast transforms, how T̂ is computed and the choice per class "not
  fixed here". "Level units" added (review M1): the forms hold in any unit; a box of level l
  holds r_l φ̃ at k̂_l = k r_l, so L2L carries ½ and P2L scales its charges by r_t/r_s.
  "Exponential M2L" exempt from the version (M3) in the header, §3.10 and §3.15; its Fₖ the
  largest order, stated against §3.14's count (M4); §3.9: Laplace's M2L above p = 20
  untested (M10). Proposal §3.1, §3.4 and §4 items 6 and 7 corrected (M2, CH1.1's sign-off 2),
  Appendix A. The eight fixtures' headers regenerated; doc citations in `nd-fmm-ref`'s
  `diagonal`, `nd-fmm-tables`' and `nd-fmm-exec`'s "Levels and units". Record
  `docs/helmholtz/tasks/CH1.3d2.md`.
- Tests: `tools/fixtures/check_3_15.py` checks 13–18 (the plane-wave expansion, the signature of
  charges, the grid, the classes and sample maps, the diagonal M2L equal to the (S|R) M2L to
  1.4·10⁻²⁸ and against the direct sum, the level units), 168 checks pass;
  `check_3_15_plane_wave.py` passes; every fixture's `--check` and `crosscheck_scipy.py` pass.
- Checks: `/verify` on the M6: fmt, Clippy (default, examples, workspace), docs, the default and
  workspace tests at opt-level 1 (1,302 and 1,346 passed). Not run: the MPI list (no code path
  changed), `cargo deny` (no manifest). Nothing pending.
- Decisions: signed off 2026-11-19 at the plan (the user, all four as recommended): "Exempt in
  place (Recommended)" (M3), "Keep, say so (Recommended)" (M4), "Leave layout to CH4.1
  (Recommended)", "Go ahead (Recommended)" (the bump). The §3.15 text, with N_φ left a per-level
  choice (proposal §6.7) after the self-review, signed off on #229 the same day: "All signed
  off. Merge when green".
- Laplace: no code path changed; the version constant only. Laplace's cached tables and tuning
  files of version 3 are rejected once and rebuilt, identical. Every test passes with the
  regenerated fixtures.
- Follow-ups: CH4.1's line (the signature buffers' layout is its, unversioned); H1.G once
  merged (off the priority list).

## 2026-11-19: H1.G Gate
- Done:
  - `/milestone-gate H1`. Report `docs/helmholtz/gates/H1.md`:
    - the gate condition, met: §3.15 signed off at versions 3 and 4; `nd-fmm-math` and
      `nd-fmm-ref` carry the family; the direct sum matches FMM3D's fixtures to 9.9e-16;
    - all 10 tasks (#133, #135–#137, #149–#152, #228, #229), each with its record and
      sign-offs, no pending run, Laplace untouched;
    - CI on `main` and its job times against their limits;
    - proposal §9's items, the measurements against §4, §3.6 and §9.2;
    - corrections C1–C4, recommendations, a retrospective on the loop.
  - Three gaps in the record:
    - G1: CH1.4's signed-off question 3 (R12 and §9.2) had never been applied;
    - G2: D5's promised dipole task did not exist;
    - G3: CH1.3c's damping finding had not reached CH2.3's line.
  - The project review at the gate, `docs/reviews/2026-11-19-H1.md`. Two read-only passes on
    Fable at medium effort over 8475009. The driver checked every finding of high or
    medium-high severity and every one a task rests on (A5, B6, B7, M14, C4, C5, L1, L5 in
    structure, P2, T4, U4, U5, K5). New findings: M11–M14, A5–A8, B6–B10, C4–C7, L5–L8, P6–P8,
    K5, T4, T5, U4, U5. The status of every earlier finding.
  - Roadmap:
    - H1.G ticked; H1's ticked lines condensed, the full lines in git history (8475009);
    - the status line rewritten;
    - CHA.11 as item 9 of the priority list, and CH4.1 begins with A5's measurement and a stop
      to ask;
    - CH9.0 (Helmholtz dipole sources, D5's task) in H9 before CH9.1, off the list;
    - CHA.12 off the list;
    - the review's "Also" lines on CH2.3, CH4.1–CH4.3, CH4.5, CH7.2, CH9.1 and CHA.4, CHA.5 and
      CHA.7–CHA.10;
    - C4 on the CH4.0e line; D5's row names CH9.0.
  - Proposal (draft 0.8 kept): C1–C3 applied (R12's row, §9.2, §4 items 1 and 3, §9 item 2),
    with a line in its Appendix A ("Amended at H1.G").
- Tests: none (documents only).
- Checks:
  - None of cargo's (no Rust or manifest change).
  - `tools/roadmap/sync_issues.py --out` reads the edited roadmap: H1's issue #141 closes on
    merge; H2, H4, H7 and H9 get edits.
  - CI on `main`: every H1 merge passed every job. Two cancellations in the period were on
    other merges (#131, #138), at the old 15-minute limit. #224's install failure was fixed by
    #227. 8475009's run 44570151593 passed.
- Decisions: signed off 2026-11-19 by the user on #230, every question as recommended:
  - 1–2: "Close, accept all (Recommended)";
  - 3: "Add CH9.0 (Recommended)";
  - 4 and 6: "Accept all + CI PR (Recommended)";
  - 5: "CHA.11 + measure first (Recommended)".
- Laplace: not touched (documents only).
- Follow-ups:
  - The CI PR of question 6: Clippy on all targets, rustdoc `-D warnings`, nd-fmm-exec's
    `--features cpu` tests built in `run-tests-kernels`.
  - The retrospective's changes to `/next-task` and `/milestone-gate`, for the user
    (`.claude/skills/`):
    - a signed-off change to the proposal is applied in its task's PR or becomes a named
      task's "Also";
    - a decision that promises a task creates it;
    - a progress entry's follow-up that names a task becomes that task's "Also";
    - the gate checks the decision table for promised tasks.

## 2026-11-19: CHA.11 The Helmholtz wave levels in one place
- Done: review 2026-11-19, L1. `nd_fmm_exec::helmholtz::operator::wave_levels` (crate-private,
  with `WaveSettings`) chooses each level's quadrature, or none, from the M2L setting, the
  precisions, Auto's switch and smallest degree, the tolerance, k̂_0 and the degrees;
  `select_tables` and `HelmholtzFmmBuilder::build` (the V rule) call it. The builder's
  restatement, its run-time assert and the second f64 gate are gone, and `auto_plane_wave_levels`
  is folded in. Found on the way: on `main` the restatement gave named precisions
  (`PlaneWavePrecision::PerLevel`) to every level from 2, but the tables build none where κ_l lies
  outside the quadrature's tables (`domain_of`). With the V rule on, `build` then panicked (W1 at
  kD = 300, `planewave:2`, `--near-v cost`, every ε). `wave_levels` applies the tables' filter, so
  that case now runs. Record `docs/helmholtz/tasks/CHA.11.md`.
- Tests:
  - `wave_levels_are_the_operators` (unit test, `operator.rs`): the operator's levels equal the
    function's over PlaneWave (rule, named), Auto (on and off, two smallest degrees), Rotation,
    five tolerances, real and damped k, f64 and f32, and κ₂ outside the tables by its real and by
    its imaginary part. Removing the `domain_of` filter fails it.
  - `helmholtz_accuracy` checksums on the M6: 348 rows (W1 at kD = 30, 100, 300; three ε; five
    M2L settings; the V rule off and on; 1 and 2 ranks × 1 and 2 threads) equal line for line to
    `main`'s (ca278a6).
  - The case that panicked runs, rank- and thread-invariant, with φ at most the rule-off's.
  - Raw outputs are in `~/projects/fmm-archive/m6/cha-11/`.
- Checks: `/verify` on the M6:
  - fmt;
  - Clippy (default, examples, workspace all-targets);
  - rustdoc with `-D warnings`;
  - the default and workspace tests at opt-level 1 (1,303 and 1,347 passed);
  - the MPI list at 2 and 4 ranks, all passed.
  - The new test takes 14.6–16.8 s at opt-level 0 under load.
  - Not run: Laplace's fixtures and benchmarks (no Laplace file), `cargo deny` (no manifest).
  - Nothing pending.
- Decisions: #233's question 1, accept that named precisions with the V rule now run where a
  level lies outside the tables: signed off 2026-11-19 by the user on #233, "Accept as
  recommended".
- Laplace: not touched (nd-fmm-exec's `helmholtz/operator.rs`, `helmholtz/fmm.rs` and its
  CLAUDE.md only).
- Follow-ups: none new; CH4.1 next (roadmap); H4's diagonal-form choice per level reads the same
  place (the roadmap's CHA.11 line).

## 2026-11-19: CH4.1a The product conversions, measured
- Done: CH4.1 split into CH4.1a and CH4.1b. `nd_fmm_tables::helmholtz::diagonal`:
  `Conversions` (tables from `nd_fmm_ref`'s grid times sⁿ, rounded once) and
  `ConversionScratch`; S → F and F → R of a batch of boxes, the Legendre step halved by the
  rings' parity, the φ step quartered by the azimuths' symmetries (base azimuths
  0 ≤ j ≤ N_φ/8, residues μ mod 4), through one deterministic column kernel: 10P³ real
  multiply-adds per conversion against about 68P³ in proposal §6.7's count. `nd_fmm_ref`'s `Grid::theta` and
  `Grid::azimuth_tables` public. The example `helmholtz_conversions`. Report
  `fmm-validate/results/helmholtz-ch4-1a.md`; record `docs/helmholtz/tasks/CH4.1a.md`.
- Tests: `fmm-tables/tests/helmholtz/diagonal.rs` (8, 1 ignored) and 3 unit tests: against
  `nd_fmm_ref::helmholtz::diagonal::{s2f, f2r}` within 256 u (p ≤ 24, s = 1 and below;
  p = 41, 72, 131 in release), the round trip s²ⁿ M̂, a box bit for bit in every batch and
  position (p = 17, two ring blocks), f32, the column kernel bit for bit a triple loop, the azimuth map. A changed sign
  in either combination fails three tests.
- Measurements (one core; locust core 5 at load 1.5–2.6; Kathleen job 644326, node-c11a-079):
  S → F + F → R per box 1.5–2.4 RCR pairs (two planes) on locust and 1.6–2.8 on Kathleen at
  p = 66–135, about 1 at p = 245; W1 at kD = 500's level 2 modelled at 0.063–0.072 (locust) and
  0.082–0.097 (Kathleen) of RCR's time, level 3 at 0.156–0.162 and 0.195–0.203; with the φ step
  free (an FFT's ceiling, by the φ step's share of the multiply-adds) about half of that. Scaled
  to CH4.0e's runs: build plus one evaluation 0.72–0.81× (Kathleen) and 0.73–0.88× (locust) with
  the product, an FFT about 1–2 % more.
  Raw outputs in `~/projects/fmm-archive/{locust,kathleen}/runs/ch4-1a/`.
- Checks: `/verify` on the M6: fmt; Clippy (default, examples, workspace all-targets); rustdoc
  with `-D warnings`; the default and workspace tests at opt-level 1 (1,317 and 1,361 passed,
  after fixing a wrong expected value in the new `Grid::theta` doctest); the new ignored tests
  in release; the tables' Helmholtz test executable at opt-level 0, 38.4 s. Not run: the MPI
  list (no MPI crate's code changed), `cargo deny` (no manifest), Laplace's benchmarks (no
  Laplace path changed). Nothing pending.
- Decisions: signed off 2026-11-19 by the user on #234, "Q1-3 as recommended. Merge when green": 1, the order
  (H4 on with the product, the FFT track stays item 11; A5's stop); 2, the acceptance as read
  (the level modelled, not timed in a level call); 3, proposal §6.7's count amended (inline
  and Appendix A, in this PR).
- Laplace: not touched (a new module of `nd-fmm-tables`, two accessors of `nd-fmm-ref`'s
  Helmholtz grid, an example; no Laplace path, table or default).
- Follow-ups: CH4.1b (roadmap), with an "Also" on the column kernel's rate on x86_64 and one on
  the Legendre tables' memory in the budget; CH4.2 measures the real diagonal pair. The
  self-review's fixes (a wrong scratch-size formula in the docs, two stray rows in the report,
  units of the count, the FFT bound's wording, the scale in f64, the batch test across two ring
  blocks, the tolerance 256 u) are in the branch.

## 2026-11-19: CH4.1b The signature buffers and the level's scratch
- Done: the second half of CH4.1. `nd_fmm_tables::helmholtz::diagonal::level`:
  - `Signatures`, each box's signature on its own 64-byte line, the stride padded to whole
    lines, interleaved complex in §3.15's order; the layout in the crate's docs, not
    CONVENTIONS;
  - `Conversions::{s2f_into, f2r_from}`, each box `s2f`'s and `f2r`'s bits;
  - `m2l_level`, the serial level driver: S → F of the sources once per call, the targets by
    chunks (accumulator zeroed, its row in order, F → R by blocks);
  - `scratch_shape` and `LevelBuffers` under `DEFAULT_SIGNATURE_NODE_BUDGET` (8 GiB per node
    over the ranks), the Legendre tables counted (`Conversions::bytes_for`).
  
  Also C5 (`signed_permutation`: ref's flips and swap as elements of O_h) and C7 (ref's
  `diagonal::Workspace` renamed `SignatureWorkspace`). `helmholtz_accuracy`'s census
  (`Row::signature_scratch`, the table "Diagonal-form scratch") and
  `tools/helmholtz/tasks/ch4-1b-runs.sh`. Report `fmm-validate/results/helmholtz-ch4-1b.md`; record
  `docs/helmholtz/tasks/CH4.1b.md`.
- Tests: `fmm-tables/tests/helmholtz/diagonal_level.rs` (12 tests, 1 ignored):
  - the level call against the sum of `nd_fmm_ref`'s `diagonal::m2l` per pair, within 256 u
    (p = 6, 12; p = 17 in release);
  - chunks 1–5, 7 and all bit for bit, f64 and a padded f32 stride (a deliberate missing zeroing
    fails it);
  - the store conversions bit for bit;
  - alignment and clones, the shapes by hand, the sizes without building;
  - C5's offset set and class nesting.
  
  `helmholtz_accuracy`'s `check_levels` checks the census on every run of its MPI test.
- Measurements (Kathleen jobs 651903 and 653493, node-c11a-079, `singlenode`):
  - W1 at kD = 500, 1 × 40, peak resident: 4.4 GB (RCR everywhere) and 5.8 GB (defaults) at
    10⁻⁶; 5.1 and 7.9 GB at 10⁻⁸. With every pair diagonal, the scratch is 0.38–0.45 GB on
    levels 2–3, about 8 % on the defaults' peak.
  - W1 at kD = 1000: every level fits 8 GiB at 1 × 40 (levels 2–4 in 1.3–1.7 GiB, one chunk).
    At 40 × 1, level 2 fits on no rank (413–433 MiB of sources against 205 MiB) and level 3
    not on every rank (report §3).
  - Raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-1b/`.
- Checks: `/verify` on the M6:
  - fmt; Clippy (default, examples, workspace all-targets); rustdoc with `-D warnings`;
  - the default and workspace tests at opt-level 1 (1,327 and 1,371 passed), and after the
    self-review's fixes the three changed crates' again (621 passed);
  - the new ignored test in release;
  - the tables' Helmholtz test executable at opt-level 0: 58.6 s at load 16–22 (CH4.1a: 38.4 s;
    the new tests about 2 s of it).
  
  Not run: the MPI list (no MPI crate's library code changed; nd-fmm-validate's census adds two
  all-reduces to its own harness, run by its one-rank test); `cargo deny` (no manifest);
  Laplace's fixtures and benchmarks beyond the workspace tests (no Laplace path changed).
  Nothing pending.
- Decisions: signed off 2026-11-19 by the user on #236, "All questions as recommended.": 1, the
  acceptance as read (within the budget at one rank per node; levels 2–3 not at 40 ranks per
  node, with Alsos on CH4.3 and CH8.0); 2, the buffers' layout as built; 3, the budget's default
  of 8 GiB per node.
- Laplace: not touched (a Helmholtz module of `nd-fmm-tables`, a rename in `nd-fmm-ref`'s
  Helmholtz module, the validation harness).
- Follow-ups:
  - CH4.2's Also: the column kernel's rate (moved from CH4.1b), and the threaded level call in
    `m2l_level`'s order;
  - CH4.3's Also: the whole-level fallback from the largest need over the ranks;
  - CH8.0's Also: coarse levels' source signatures shared per node.

## 2026-11-19: CH4.2a The transfer functions per (level, class) and the pair
- Done: CH4.2 split into CH4.2a (the tables) and CH4.2b (the operator).
  `nd_fmm_tables::helmholtz::diagonal::transfer`:
  - `DiagonalM2l`: one level's transfer functions in level units for the classes a caller
    names, each stored once as W = 4π ik̂ e^{2β − Im(k̂)|t|} T̂_rep (ref's `Transfer::<f64>`,
    double-double rounded once, times RCR's factor in f64, rounded to T); built one part per
    class (`build_on`);
  - `OffsetMap`: each of the 316 offsets reads its class through the ring flip and the azimuth
    map j ↦ (start ± j) mod N_φ, derived from ref's `Symmetry::sample`;
  - `pair`: g = g + w · f per sample, two contiguous runs per ring, no table per offset;
    `offset_samples`; `class_bounds` (ref's `bound` per class, the rule's input).

  Review 2026-11-19, M11: ref's ignored `m2l_at_the_degrees_of_kd_1000`. Record
  `docs/helmholtz/tasks/CH4.2a.md` (no report: no timing).
- Tests: `fmm-tables/tests/helmholtz/diagonal_transfer.rs` (12, 2 ignored):
  - the maps against ref's symmetries on every sample (p = 3, 8);
  - the stored samples and every offset's bit for bit ref's `Transfer` (and `permuted`) times
    the factor, within 4 ε of ref's transfer function of the offset itself;
  - the pair bit for bit its naive loop (f64, f32), the build in parts bit for bit;
  - the acceptance against ref's RCR within 2E (CH1.3d1's measure): the 34 classes at k a 2.83,
    8 and damped 8 (largest 0.55 E), the 316 offsets at k a 5 (0.77 E), f32 at k a 8 (0.14 E);
    ignored k a 16 (0.64 E; f32 at p = 30 0.09 E) and k a 32–108;
  - the RCR pairs after F → R: a mixed level bit for bit at chunks 1–5, 7 and all, 1.5·10⁻¹⁵
    from the all-RCR level (max E 2.3·10⁻¹⁴).

  A reversed azimuth map fails 5 of the tests.
- At E's floor at large p (the record's "Results"): f64 RCR rounds more than the diagonal form.
  - k a 54, p 82: 2.42 E against RCR.
  - k a 108, p 131: 2.86–3.7 E against RCR. The diagonal form is nearer the projection
    `direct::m2l` than RCR on every such class, within max(2E, RCR's error) of it.
  - k a 216, p 245: 0.70, 1.29, 5.84 E against RCR (at most 2.3·10⁻¹³). The projection rounds
    more than both there and takes over 20 minutes a class, so the test holds a regression
    limit (5·10⁻¹³).
- Checks: `/verify` on the M6: fmt; Clippy (default, examples, workspace all-targets); rustdoc
  with `-D warnings`; the default and workspace tests at opt-level 1 (1,340 and 1,384 passed); the
  new ignored tests in release (tables 12 passed, 1 min 55 s; ref's M11 test 1 min 49 s);
  the tables' Helmholtz test executable at opt-level 0, 61.0 s at load 23–26 (CH4.1b: 58.6 s at load 16–22; the new tests about 4 s, 3.8 s alone), at the crate's one-minute budget under load. Not run: the MPI list (no MPI crate's code changed),
  `cargo deny` (no manifest), Laplace's benchmarks (no Laplace path changed). Nothing pending.
- Decisions: signed off 2026-11-19 by the user on #237, "Yes to both questions": 1, the
  acceptance as read, with the reading at E's floor at large p; 2, W stored with RCR's factor
  folded in.
- Laplace: not touched (a new Helmholtz module of `nd-fmm-tables`, Helmholtz tests of
  `nd-fmm-tables` and `nd-fmm-ref`).
- Follow-ups: CH4.2b (roadmap; the transfer tables' build time per level among its Alsos);
  CH4.3's Also on C₀ at p ≥ 72 extended with this floor (the roadmap's CH4.3 line).

## 2026-11-20: CH4.2b1 The diagonal M2L in the operator: the level call and the rule
- Done: CH4.2b split into CH4.2b1 (the operator) and CH4.2b2 (W1 on Kathleen and locust).
  `nd_fmm_exec::helmholtz`:
  - `HelmholtzDiagonal` (`Off`, the default until CH4.3; `Rule` at the FMM's tolerance;
    `Tolerance(ε)`), on the levels whose M2L is RCR's under any `HelmholtzM2l`: each class
    with E(l, c) ≤ θ ε (`diagonal_rule_classes`; S6's f64 constants, f32's at ε ≥ 10⁻⁴ only,
    D3) on CH4.2a's `DiagonalM2l`, RCR on the rest;
  - the whole-level fallback to RCR where the scratch at the largest count of the level's V
    sources over the ranks does not fit `DEFAULT_SIGNATURE_NODE_BUDGET` over the ranks per node
    (the builder's one all-reduce max; moved here from CH4.3's Also);
  - the level call (`operator_diagonal.rs`): S → F of each diagonal source and vector, blocks
    over the pool; chunks of consecutive targets over the pool, each accumulator zeroed, its
    diagonal pairs in row order, F → R, then its RCR pairs in row order; the pair body S → F,
    pair, F → R;
  - `HelmholtzFmmBuilder::{diagonal, diagonal_budget}`, the operator's setters and reports
    (`diagonal_classes`, `diagonal_counts`, `diagonal_bytes`), `TableTimings::diagonal`.

  `nd_fmm_tables::helmholtz::diagonal::Signatures::{strides_mut, relayout, fits}` and
  `Conversions::s2f_strides`. Record `docs/helmholtz/tasks/CH4.2b1.md` (no report: no timing).
- Tests:
  - `fmm-tables/tests/helmholtz/diagonal_level.rs` (4 new): the strides split into blocks each
    box `s2f`'s bits, one store laid out for two degrees in turn, the refusals.
  - `fmm-exec/tests/helmholtz/diagonal.rs` (5): the rule per level against `class_bounds`,
    none when off, without a tolerance, on Classes' levels, in f32 below 10⁻⁴, at a tight budget
    or without sources; the pair body on every offset of levels 2 and 3 at k = 40 (real and
    damped, one and two planes, two vectors) within 2E of Rotation's in CH1.3d1's measure (at
    most 0.335 E), the RCR classes Rotation's bits.
  - `check_diagonal` in `tests/helmholtz_fmm.rs` (the cube at kD = 40 + 2i, the clusters at
    kD = 20, both ε = 10⁻⁴; the clusters' level 4 mixes 27 classes with RCR), under Rotation and
    the library's Auto: errors 1.000× the setting's without it (`DIAGONAL_RATIO` 1.1), the
    classes the same on every rank, 2 threads and chunk widths bit for bit, the one-rank FMM,
    two vectors, the budget's floor Rotation's bits, a second evaluation the same bits with the
    buffer not grown; Auto on the cube leaves no RCR level (the output unchanged).
- Checks: `/verify` on the M6 (load about 23 from other jobs): fmt; Clippy (default, examples,
  workspace all-targets); rustdoc with `-D warnings`; the default and workspace tests at
  opt-level 1 (1,349 and 1,393 passed); the MPI list at 2 and 4 ranks at opt-level 1 (every
  executable passed; `helmholtz_fmm` 109 s at both). At opt-level 0 (load 22–42): `helmholtz_fmm`'s one-rank run 987 s
  (CH4.0d2: 766 s at load 16–20; `check_diagonal` about 110 s of it, the rest the load), above
  the 20 % flag; `nd-fmm-exec`'s Helmholtz executable 71 s (the new tests 15 s), above the
  crate's minute; the tables' Helmholtz executable 67 s (CH4.2a: 61 s at load 23–26). Not run: `cargo deny` (no
  manifest), Laplace's benchmarks (no Laplace path changed), 8 ranks (no distributed code
  beyond one all-reduce in the builder). A first opt-level 0 run of the new checks went past 30
  minutes and was stopped by its limit, cause unknown (its output was buffered); the runs since
  took 110 s (opt-level 0) and 8 s (opt-level 1). Nothing pending.
- Decisions: signed off 2026-11-20 by the user on #238, "Yes to Q1": 1, the whole-level
  fallback to RCR built here (from CH4.3's Also).
- Laplace: not touched (Helmholtz modules of `nd-fmm-exec` and `nd-fmm-tables`; `driver.rs`,
  `pipeline.rs`, `nd-fmm-plan`, `nd-octree` and `nd-fmm-simd` unchanged).
- Follow-ups: CH4.2b2 (roadmap: W1's errors and times, the conversions' rate, the transfer
  tables' build time); CH4.3's Also on the fallback reduced to its place in the time rule. The
  self-review's notes, not fixed: the partial fallback in the FMM (some levels kept, some not)
  tested by the rule's unit test only; no f32 FMM test; a setter on a built operator rebuilds
  every table.

## 2026-11-20: CH4.2b2 The diagonal M2L on W1, measured
- Done: the second half of CH4.2b.
  - `nd_fmm_exec::helmholtz`: the diagonal level call timed by pass (S → F, the targets) and its
    workers' thread-seconds by part (S → F, pairs, F → R, RCR pairs), `DiagonalTimes` and
    `HelmholtzOperator::diagonal_times`; `DiagonalCounts::back`; `diagonal_build_time(level)`
    and `diagonal_multiply_adds(level)`. Clock reads only.
  - `nd-fmm-validate`: `Case::diagonal`, the row's diagonal columns, `BUILD_PARTS`' "diagonal
    tables", the example's `--diagonal off|rule|<ε>,…` and the table "Diagonal M2L".
  - `tools/helmholtz/tasks/ch4-2b2-runs.sh` and `ch4-2b2-tables.py`. Report
    `fmm-validate/results/helmholtz-ch4-2b2.md`; record `docs/helmholtz/tasks/CH4.2b2.md`.
- Tests: `check_diagonal_times` in `fmm-exec/tests/helmholtz_fmm.rs` (after every run of
  `check_diagonal`, two vectors included): the parts timed exactly where they ran, within the
  passes and the level's M2L time, `back` against the plan's V rows, the build times on the
  diagonal levels alone. `check_diagonal` in `fmm-validate/tests/helmholtz_accuracy.rs` (W1 at
  kD = 30, 10⁻⁴): the columns, 1.1× Rotation's errors, 1 and 2 threads the same checksum.
- Measurements (Kathleen job 653533, node-c11a-025, `singlenode`; locust 1 × 72, idle):
  - W1 at kD = 500 (10⁻⁶, 10⁻⁸) and 1000 (10⁻⁶), Rotation with the diagonal form: errors 1.000×
    Rotation's on every case at 1 × 40 and 1 × 72 (the acceptance).
  - The diagonal levels' M2L 0.08–0.46× RCR's (every class or 32 of 34), 0.95–1.02× on levels of
    12 or 21 classes; the M2L summed 4.50 → 1.10 s (kD = 500, 10⁻⁶) and 32.3 → 5.2 s (kD = 1000)
    at 1 × 40; the evaluation 6.37 → 2.91 s and 41.4 → 14.2 s, on locust 2.02 → 1.14 s and
    13.3 → 5.5 s.
  - Rotation with the form beats the defaults by 1.6–2.8× on the evaluation; per level it is
    0.29–0.83× the defaults' exponential M2L.
  - The conversions 24–49 % of the call's thread time (1.7–5.1 GF/s per thread at p ≥ 41 on
    Kathleen, 3.3–11 on locust), the pairs 50–80 %.
  - The transfer tables: one class's build per level at one rank per node (2.3 s at p = 131,
    11.9 s at p = 245 on Kathleen); every class serially at 40 × 1 (61 s at p = 131, against an
    evaluation of 3.9 s).
  - The checksum the same at 1 × 40, 2 × 20 and 40 × 1 (kD = 500, 10⁻⁶).
  - Raw outputs in `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-2b2/`.
- Checks: `/verify` on the M6 (load 26–49 from other jobs): fmt; Clippy (default, examples,
  workspace all-targets); rustdoc with `-D warnings`; the default and workspace tests at opt-level
  1 (1,349 and 1,393 passed); the MPI list at 2 and 4 ranks at opt-level 1 (every executable
  passed; `helmholtz_fmm` 208 and 260 s at load about 38), and `helmholtz_fmm` again after the
  self-review's fixes (109 and 290 s). At opt-level 0 (load 39–49): `helmholtz_fmm`'s one-rank
  run 1,807 s (CH4.2b1: 987 s at load 22–42), `nd-fmm-exec`'s Helmholtz executable 116 s
  (unchanged by this task; 71 s before), `nd-fmm-validate`'s `helmholtz_accuracy` 849 s (CH4.0e:
  246 s at load 2–3). All three are above their earlier figures, at about twice the load; the
  new checks add no FMM run to `helmholtz_fmm` and three small ones to `helmholtz_accuracy`
  (about 1–2 s at opt-level 1). Not measured on a quiet M6. Not run: `cargo deny` (no
  manifest), Laplace's benchmarks (no Laplace path changed), 8 ranks (no distributed code).
  Nothing pending.
- Decisions: signed off 2026-11-20 by the user on #239, "All 4 questions as recommended.": 1,
  the acceptance as read; 2, CH4.2c (the interpolated transfer build, in parts finer than a
  class) before CH4.3; 3, CH4.2d (kernels for the pair and the conversions) off the list,
  reconsidered at CH4.5; 4, an Also on CH4.3, the order between the exponential M2L (D8) and the
  diagonal form.
- Laplace: not touched (Helmholtz modules of `nd-fmm-exec`, the validation harness).
- Follow-ups: CH4.2c (roadmap, item 10, before CH4.3) and CH4.2d (roadmap, off the list);
  CH4.3's Also on the order against the exponential M2L.

## 2026-11-20: CH4.2c1 The transfer functions interpolated, and built by ring
- Done: CH4.2c split into CH4.2c1 (the build) and CH4.2c2 (the operator and W1 on Kathleen), by
  the size rule.
  - `nd_fmm_ref::helmholtz::diagonal`: `AngleTable`, T̂ of a shift at M steps of [0, π] in ψ
    (double-double, rounded once), and each sample's position on it in double-double, δ from the
    nearest node by an f64 arcsine correction (S6's `angle`, a double-double sine and cosine per
    sample, kept as the test's trusted path: the same (n, f) on every sample tested);
    `Transfer::ring_samples` (one ring, bit for bit `Transfer::new`'s; the series shared).
  - `nd_fmm_tables::helmholtz::diagonal`: `TransferBuild::{Direct, Interpolated}` with
    `bound_constants` (F64, F64_INTERPOLATED's C_T = 0.23, F32 for f32 tables either way);
    `DiagonalM2l::build_by`, one part per (class, ring), the interpolated build first one part
    per class for its angle tables; S6's Gaussian-regularised sinc series (M = 6p + 1, 36 terms
    each side) in f64. `build` and `build_on` stay direct, now by ring (so `nd-fmm-exec`'s level
    build splits by ring with no code change there; three doc lines updated).

  Record `docs/helmholtz/tasks/CH4.2c1.md` (no report: no FMM timing).
- Tests: `fmm-tables/tests/helmholtz/diagonal_transfer.rs` (5 new, 2 of them ignored):
  - every interpolated sample against the direct build within 32 ε of the class's largest
    (3.3–4.1 ε);
  - the interpolated M2L against RCR within 2E at C_T = 0.23 (34 classes at k a 2.83, 8 and
    damped 8; 316 offsets at k a 5; f32 within `F32`'s 2E): at most 1.35 E, at S6's worst case
    (k a 2.83, p = 7);
  - the interpolated M2L against the direct build's within 2E (at most 0.75 E);
  - both builds on the reversed three-thread map bit for bit serial, the direct build by ring
    CH4.2a's by class, f32 the f64 tables rounded;
  - ignored: k a 16–108 in release (at E's floor at p = 82 and 131 nearer the projection than
    RCR, as the direct build), and `time_one_class`.

  ref's unit tests: the rings bit for bit, positions against S6's (n, f) from p = 1 to 40 (largest
  difference 0), the table's values, the arcsine correction. A mutation to 4 interpolation terms
  fails the three interpolated tests. `Transfer::new`'s samples hashed on `main` and the branch:
  the same.
- Measurements (locust, one Grace core, release, idle; `time_one_class`, class (0, 0, 2)): one
  class's build direct against interpolated, 0.020/0.008 s at p = 41, 0.096/0.026 at 72,
  0.538/0.089 at 131 and 3.43/0.358 at 245 (2.3–9.6×; S6 5.4× at 128 and 11× at 256 against its
  slower direct build). S6's `angle` had been half the interpolated build (1.2–5.3× before).
- Checks: `/verify` on the M6 (load 2–6): fmt; Clippy (default, examples, workspace all-targets);
  rustdoc with `-D warnings`; the default and workspace tests at opt-level 1 (1,361 and 1,405
  passed); the tables' and ref's ignored diagonal tests in release (3 and 3 passed, 85 and 63 s);
  the MPI list at 2 and 4 ranks at opt-level 1 (every executable passed; `helmholtz_fmm` 33 and
  30 s; exec's level build now by ring); the tables' Helmholtz executable at opt-level 0 in 41 s
  at load about 9 (CH4.2b1: 67 s at load 22–42), under its minute. Not run: `cargo deny` (no
  manifest), Laplace's benchmarks (no Laplace path changed), 8 ranks (no distributed code).
  Nothing pending.
- Decisions: signed off 2026-11-20 by the user on #240, "Sign off Q1 as recommended": question 1,
  the acceptance as read.
- Laplace: not touched (Helmholtz modules of `nd-fmm-ref` and `nd-fmm-tables`; doc comments of
  `nd-fmm-exec`'s Helmholtz operator).
- Follow-ups: CH4.2c2 (roadmap: the operator's build setting and the rule's constants by the
  build, the harness, W1's tables timed at 1 × 40 and 40 × 1 on Kathleen, the default build for
  sign-off).

## 2026-11-20: CH4.2c2 The interpolated build in the operator, and W1's tables timed
- Done: the second half of CH4.2c.
  - `nd_fmm_exec::helmholtz`: `TransferBuild` (re-exported from `nd-fmm-tables`),
    `HelmholtzOperator::{with_diagonal_build, diagonal_build}`,
    `HelmholtzFmmBuilder::diagonal_build`, the default `DEFAULT_DIAGONAL_BUILD` =
    `Interpolated` since the sign-off (the tests name `Direct` as the trusted path);
    `diagonal_rule_classes(p, k̂, ε, build)` reads `TransferBuild::bound_constants` (C_T = 0.15
    direct, 0.23 interpolated, f32's by either); `select` builds by `DiagonalM2l::build_by`.
  - `nd-fmm-validate`: `Case::diagonal_build`, `Row::diagonal_build_kind`, the example's
    `--diagonal-build direct|interpolated,…` (the column "M2L" ending `/interp`).
  - `tools/helmholtz/tasks/ch4-2c2-runs.sh` and `ch4-2c2-tables.py`. Report
    `fmm-validate/results/helmholtz-ch4-2c2.md`; record `docs/helmholtz/tasks/CH4.2c2.md`.
- Tests: `fmm-exec/tests/helmholtz/diagonal.rs`: the classes per build (the interpolated build's
  a subset of the direct build's on every level, fewer on some: classes 0 and 1 of level 2 at
  k = 40, 10⁻⁴), f32 the same by either build, the pair body with interpolated tables within 2E
  of their constants (at most 0.67 E). `check_interpolated` in `tests/helmholtz_fmm.rs` (in
  `check_diagonal`, under Rotation): the errors within `DIAGONAL_RATIO` of Rotation's (1.000× on
  both scenarios), the classes within the direct build's and the same on every rank, 2 threads
  and the one-rank FMM bit for bit. `check_diagonal` in `fmm-validate/tests/helmholtz_accuracy.rs`:
  the interpolated row on W1 at kD = 30.
- Measurements (Kathleen job 653605, node-c11a-058, `singlenode`; 1 × 40 bound to every core,
  40 × 1 at 20 ranks per socket): W1 at kD = 500 (10⁻⁶, 10⁻⁸) and 1000 (10⁻⁶), Rotation with
  the diagonal form by each build:
  - errors 1.000× Rotation's under both builds; the same classes per level under both;
  - the transfer functions at p = 131: CH4.2b2's 2.34 s (1 × 40) and 61.0 s (40 × 1), now
    1.80 and 53.8 s direct by ring, 0.33 and 6.84 s interpolated (p = 245 at 1 × 40: 9.38 →
    1.08 s); per run the diagonal tables 4.0–5.7× faster at 1 × 40 (0.14–0.18 of an
    evaluation, from 0.58–0.82) and 3.3–6.4× at 40 × 1 (kD = 500: 65.4 → 10.2 s against an
    evaluation of 3.8 s);
  - each build one checksum at 1 × 40 and 40 × 1, the direct build CH4.2b2's
    (`c74ca0e7954cf9ba`); kD = 1000 at 40 × 1 runs levels 2–3 on RCR (the scratch budget at 40
    ranks per node, CH4.1b's census).
  - Raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-2c2/`.
- Checks: `/verify` on the M6 (load 4–11 from other jobs): fmt; Clippy (default, examples,
  workspace all-targets); rustdoc with `-D warnings`; the default and workspace tests at
  opt-level 1 (1,361 and 1,405 passed); the MPI list at 2 and 4 ranks at opt-level 1 (every
  executable passed; `helmholtz_fmm` 34 and 33 s). At opt-level 0: `nd-fmm-exec`'s Helmholtz
  executable 51 s at load 4–9 (under its minute), `helmholtz_fmm`'s one-rank run 611 s at load
  7–10 (CH4.2b2: 1,807 s at load 39–49), `nd-fmm-validate`'s `helmholtz_accuracy` 282 s at load 3–10 (CH4.0e: 246 s at load 2–3; CH4.2b2: 849 s at load 39–49).
  Not run: `cargo deny` (no manifest), Laplace's benchmarks (no Laplace path changed), 8 ranks
  (no distributed code). After the default change (the sign-off) again: fmt, Clippy, rustdoc,
  the default and workspace tests at opt-level 1 (1,361 and 1,405 passed), the MPI list at 2 and
  4 ranks (every executable passed; `helmholtz_fmm` 61 and 66 s, the M6's other jobs varying).
  Nothing pending.
- Decisions: signed off 2026-11-20 by the user on #241, "Both questions as recommended": 1, the
  default build `Interpolated` (applied on the branch; proposal §5.4 amended); 2, the acceptance
  as read.
- Laplace: not touched (Helmholtz modules of `nd-fmm-exec`, the validation harness).
- Follow-ups: CH4.3's Also (roadmap): C_T and θ confirmed for the default build.

## 2026-11-20: CH4.3a The bound's constants in the full FMM
- Done: CH4.3 split into CH4.3a–CH4.3e by the size rule (every Also of CH4.3 on one of them); the
  first, a measurement with no library change.
  - `nd-fmm-tables`, tests: the ignored `the_bound_on_the_fmms_levels` in
    `tests/helmholtz/diagonal_transfer.rs`, the 34 classes at the (k a, p) of the FMM's levels
    (k a 1.35–108, the calibrated degree at 10⁻³–10⁻⁸ restated), real k and η = 0.1 and 1, both
    builds: per pair against RCR over E (asserted within 2E, damped k for k a ≥ 2.8), and the
    input-relative error over E with and without the damping factor (printed).
  - `nd-fmm-validate`: the `helmholtz_accuracy` example's `--density random|planewave|constant`.
  - `tools/helmholtz/tasks/ch4-3a-runs.sh` and `ch4-3a-tables.py`. Report
    `fmm-validate/results/helmholtz-ch4-3a.md`; record `docs/helmholtz/tasks/CH4.3a.md`.
- Tests: the study (release, the M6, 9–15 min, load 16–87 from other jobs): passed. Real k within
  1.09 E for k a ≤ 27, 1.99 E at k a 43–54; at k a = 108 at E's floor, read against ref's
  projection (up to 3.3 E against RCR). One finding below S6's range: direct build, η = 0.1, k a 1.69, (0, 0, 3), 2.9 E
  at E ≪ ε.
- Measurements (Kathleen job 653621, node-c11a-013, `singlenode`, 1 × 40, 40 launches, 38 min):
  - every case at θ = 1/2 within 1.000–1.007× Rotation's errors: W1 at kD = 100–1000, W3 at
    N = 10⁶ and kD = 200, 500, 10⁻³–10⁻⁸, the constant density (kD = 100), the plane wave's trace
    (kD = 500), damped W1 at kD = 100 + 10i, 100 + 100i, 500 + 50i; at kD = 500 both builds took
    the same classes;
  - the margin (the rule at s θ): 16 at 10⁻⁸ (1.000–1.005× to 16θ, 1.19–1.52× from 64θ or 256θ);
    at ε ≥ 10⁻⁶ every class passes at θ = 1/2 on these trees (c_leaf 2), so nothing to gain;
  - damped: at most 1.006× up to 1024θ, with more classes (kD = 500 + 50i, 10⁻⁸: 61 → 107;
    kD = 100 + 100i, 10⁻⁶: 3 → 27). On pairs the factor over-predicts the input-relative error by
    up to 10¹⁴ (η = 0.1) and 10²⁵ (η = 1); without it E under-predicts by up to 3.4·10⁶.
  - Raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-3a/`.
- Checks: `/verify` on the M6 (load 6–44): fmt; Clippy (default, examples, workspace all-targets,
  the last after fixing a range loop in the study); rustdoc with `-D warnings`; the default and
  workspace tests at opt-level 1 (1,361 and 1,405 passed); the tables' whole ignored suite in
  release on Kathleen (job 653633, at 70f78c7, 26 passed, 1 h 49 min; the study's last change
  passed on the M6). Not run:
  the MPI list (no exec, plan or octree change), `cargo deny` (no manifest), Laplace's benchmarks
  (no Laplace path changed), the debug-time budgets (no non-ignored test added).
- Decisions: signed off 2026-11-20 on #242, questions 1–4 as recommended: 1, the acceptance as
  read, C_T and θ kept (C₀ is CH4.3c's);
  2, the damping factor kept, a fitted one an Also on CH5.1; 3, below S6's range (k a < 2.8), an
  Also on CH4.3b; 4, the split of CH4.3.
- Laplace: not touched (a test of `nd-fmm-tables`, a flag of the validation harness, scripts).
- Follow-ups: CH4.3b's Also (the rule below k a 2.8) and CH5.1's Also (a fitted damping factor),
  in the roadmap; CH4.3b–CH4.3e.

## 2026-11-20: CH4.3b1 The diagonal form's time rule, built and calibrated
- Done: CH4.3b split into CH4.3b1 (the rule, opt-in) and CH4.3b2 (the default), by the size rule.
  - `nd_fmm_exec::helmholtz`: `HelmholtzDiagonal::Auto`; `DiagonalCosts` (S → F, F → R, the
    diagonal pair, RCR's pair, the waves per box, each a (p + 1)² + b (p + 1)³ thread-ns of a whole
    level call), `DIAGONAL_COSTS_X86` (Kathleen), `DIAGONAL_COSTS_NEON` (locust), `diagonal_costs`;
    `DiagonalShape` (boxes with a V row, pairs per class, `offset_class`; `uniform`), counted in the
    builder's plan and summed over the ranks; `diagonal_beats_rcr`, `diagonal_beats_plane_waves`
    (after the plan, in `select_tables`: a level leaves its waves only where its form fits the
    budget, then runs the cheaper of form and RCR); `DIAGONAL_AUTO_MIN_KA` = 2.8;
    `HelmholtzOperator::{with_diagonal_costs, diagonal_costs, with_diagonal_shapes,
    diagonal_shapes}`, `HelmholtzFmmBuilder::diagonal_costs`.
  - `nd-fmm-validate`: `--diagonal auto`, `Case::diagonal_costs`, `Row::diagonal_model`, the table
    "Time rule". `tools/helmholtz/tasks/ch4-3b1-runs.sh` and `tools/helmholtz/ch4-3b1-fit.py` (`fit`, `check`,
    `summary`). Report `fmm-validate/results/helmholtz-ch4-3b1.md`; record
    `docs/helmholtz/tasks/CH4.3b1.md`.
  - The plan decided the order against the waves before the plan on a uniform level, the waves per
    pair; the first runs refuted it (the waves cost per box, the form per pair: W3's dense levels on
    the form at up to 1.9× the waves' time, 5.1 s lost of 64.8 s on Kathleen), so the order is
    decided after the plan on the agreed counts; the builder's V rule reads `wave_levels` before the
    plan, a superset (exact under every M2L). Question 2.
- Tests: unit (the uniform level's 8 × 189 pairs by class, the model by hand against RCR and against
  the waves by the pairs per box, the pair below RCR's at every p ≤ 256 on both classes);
  `tests/helmholtz/diagonal.rs` `the_time_rule_on_the_rcr_levels` and
  `the_time_rule_against_the_waves` (the choice by the model, named costs, shapes, the budget's
  fallback first on both kinds of level, f32, the waves' levels at their own degree, none below
  k a 2.8); `wave_levels_are_the_operators` (the operator's levels with waves within the
  function's); `check_diagonal_auto` in `tests/helmholtz_fmm.rs` (both settings, the machine's and
  free costs: the agreed shapes against the one-rank FMM's, the classes on every rank, the errors
  within `DIAGONAL_RATIO`, 2 threads, chunk widths and the one-rank FMM bit for bit);
  `fmm-validate`'s `check_diagonal` an `auto` row.
- Measurements (Kathleen jobs 653672 and 653681, node-c11a-080, `singlenode`, 1 × 40; locust
  1 × 72, idle): W1 at kD = 100–1000 and W3 at N = 10⁶, kD = 200 and 500, 10⁻³–10⁻⁸, Rotation and
  the defaults, each off, with the rule and with the time rule:
  - a diagonal pair 0.08–0.44× RCR's (Kathleen) and 0.09–0.52× (locust) at p = 8–245: the
    per-class crossover is never reached;
  - the final runs' choices within 1.05× of the fastest option on 123/127 levels (Kathleen; 0.96 s
    lost of 64.8 s) and 132/140 (locust; 0.14 of 18.5 s); misses on W3's small dense levels;
  - under Rotation 1.000–1.001× its errors, evaluation 0.27–1.00×; under the defaults their own
    errors at 10⁻³ and 10⁻⁶ (0.99–1.04×; they err up to 1.35× Rotation's), evaluation 0.34–1.00×;
    at 10⁻⁸ Rotation's errors, 1.07–2.2× the defaults' (the waves' raised degree);
  - below k a 2.8 the bound passed classes on one level (locust, W1 at kD = 200, level 6, k a
    2.71), which the time rule did not take;
  - raw outputs in `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-3b1{,-auto}/`.
- Checks: see the PR (fmt; Clippy default, workspace all-targets; rustdoc `-D warnings`; the
  workspace tests at opt-level 1; the MPI list at 2 and 4 ranks, `helmholtz_fmm` again after the
  self-review's fixes; the Helmholtz executables at opt-level 0). Not run: `cargo deny` (no
  manifest), Laplace's benchmarks (no Laplace path), 8 ranks (no distributed code beyond two
  all-reduces of the builder, run at 2 and 4).
- Decisions: signed off 2026-11-20 by the user on #243, "1-4 as recommended": 1, the acceptance
  as read; 2, the order against the waves after the plan (the roadmap's CH4.3b1 line as amended);
  3, no level below k a 2.8 under the time rule; 4, 10⁻⁸ at matched accuracy left to CH4.3b2.
- Laplace: not touched (Helmholtz modules of `nd-fmm-exec`, the validation harness, scripts).
- Follow-ups: CH4.3b2's Also (roadmap): matched accuracy at 10⁻⁸ against the raised waves (and
  their cost on sparse levels, up to 31× RCR's), the model's misses on W3's small dense levels, the
  constants at many ranks per node, the V rule's crossover and the defaults' errors on the levels
  the form takes from the waves.

## 2026-11-20: CH4.3b2a The time rule at matched accuracy
- Done: CH4.3b2 split into CH4.3b2a (matched accuracy), CH4.3b2b (the V rule on the form's levels)
  and CH4.3b2c (the default), by the size rule; every Also of CH4.3b2 on one of them.
  - `nd_fmm_exec::helmholtz`: under `HelmholtzDiagonal::Auto` a level with Auto's waves keeps its
    resolving degree p_w whatever M2L the time rule gives it (stores, M2L, leaves at p_w;
    translations as `PlaneWaveRaise` gives the waves); the form's classes the bound's at p_w, its
    scratch at p_w within the budget; `wave_level_choice` (`WaveLevelChoice`): the waves unless the
    form beats them, then the cheaper of the form and RCR; `HelmholtzOperator::taken_from_waves`.
  - `nd-fmm-validate`: `FORM_COSTS`, `RCR_COSTS`, `Row::{diagonal_costs, taken_from_waves}`, the
    model at the degree as run, the example's `--diagonal-costs machine|form|rcr`.
  - `tools/helmholtz/tasks/ch4-3b2a-runs.sh` and `ch4-3b2a-tables.py`. Report
    `fmm-validate/results/helmholtz-ch4-3b2a.md`; record `docs/helmholtz/tasks/CH4.3b2a.md`.
  - The plan took the cheapest of three, RCR included; the first runs refuted it (RCR against the
    waves on seven levels: 0.47 s lost, 0.11 s gained; RCR's constant under-predicts RCR at p_w on
    sparse levels), so RCR never competes with the waves alone. Question 2.
- Tests: unit `the_choice_on_a_level_with_waves_by_hand`; `tests/helmholtz/diagonal.rs`
  `the_time_rule_against_the_waves` (10⁻⁴, 10⁻⁷, 10⁻⁸; free form, free RCR, dear, a tight budget,
  below k a 2.8: the defaults' degrees and translation degrees under every costs, the classes at
  p_w); `check_time_rule_raised` in `tests/helmholtz_fmm.rs` (a cube at kD = 40 + 2i, 10⁻⁷, level 2
  taking 15 classes at p_w = 28; in release also the cubes at kD = 20 + 2i at 10⁻⁷ and 10⁻⁸): the
  defaults' degrees, the form at free form costs and RCR on the same levels at free RCR costs, the
  errors within `DIAGONAL_RATIO` of the defaults', 2 threads, chunks of 3 and the one-rank FMM bit
  for bit; `fmm-validate`'s `check_diagonal` both forced costs at 10⁻⁷ on W1 at kD = 30.
- Measurements (final: Kathleen job 653702, node-c11a-018, `singlenode`, 1 × 40; locust 1 × 72, the
  load sampled; first runs Kathleen job 653691, locust): W1 at kD = 100–500 (and 1000 at 10⁻⁶) and W3
  at N = 10⁶, kD = 200 and 500, at 10⁻³, 10⁻⁶, 10⁻⁷, 10⁻⁸, the defaults against the time rule at the
  machine's, forced-form and forced-RCR costs:
  - errors 0.990–1.037× the defaults' on every case on both machines, 0.993–1.000× at 10⁻⁸ (CH4.3b1:
    1.07–2.2×);
  - choices within 1.05× of the fastest on 81/83 levels (Kathleen, 0.54 s lost of 48.0 s) and 82/92
    (locust, 0.28 of 13.8 s), every miss the waves kept where the form was faster;
  - evaluation 0.38–1.12× the defaults' (Kathleen), 0.43–0.99× (locust); W3 at kD = 200 on Kathleen
    1.03–1.12× with every choice within 1.05× (question 4); build up to 1.38× (Kathleen, the transfer
    functions at p_w);
  - CH4.3b1's sparse level (31× RCR) is the V near rule's plan (58,551 V pairs against 2,296); at
    the same plan and p_w RCR and the waves both 0.30–0.32 s;
  - at p_w the bound passes fewer classes at low k a (k = 40, level 2: 16 at 10⁻⁷, 5 at 10⁻⁸);
  - locust's first W1 at kD = 1000 ran under another user's load (15-minute average 316) and was
    rerun; raw outputs in `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-3b2a*/`.
- Checks: `/verify` on the M6 (on c02d2b3, the rule of three): fmt; Clippy (default, examples,
  workspace all-targets); rustdoc with `-D warnings`; the default and workspace tests at opt-level 1
  (1,367 and 1,411 passed); the MPI list at 2 and 4 ranks at opt-level 1 (every executable passed).
  After the change of the order (a4bc1c2) again: see the PR. Debug time (opt-level 0, one rank):
  `helmholtz_fmm` 646 s at load 2–7 (CH4.2c2 611 s), the `helmholtz` executable 51.5 s. Not run:
  `cargo deny` (no manifest), Laplace's benchmarks (no Laplace path), 8 ranks (no distributed code).
- Decisions: the report's questions 1–4: signed off 2026-11-21 by the user on #244, "Accept 1-4 as recommended": 1, the acceptance as read; 2, the order as built (the waves unless the form beats them, then the cheaper of the form and RCR); 3, the sparse level closed here and carried to CH4.3b2b; 4, W3 at kD = 200 on Kathleen an Also on CH4.3b2c.
- Laplace: not touched (Helmholtz modules of `nd-fmm-exec`, the validation harness, scripts).
- Follow-ups: CH4.3b2b's Also (the 58,551-pair level), CH4.3b2c's Also (W3 at kD = 200's evaluation
  on Kathleen; W3's dense levels), in the roadmap.

## 2026-11-21: CH4.3b2b The V rule on the form's levels, and the defaults' errors at 10⁻⁶
- Done:
  - `nd_fmm_exec::helmholtz`: `VAfterPlan` (`Off`, `TakenLevels`, `AllLevels`; opt-in),
    `HelmholtzFmmBuilder::v_after_plan`, `v_after_plan_crossover` and `VLevelM2l` (the form's
    pair, RCR's, the waves' cost per box over the level's pairs), the second plan on a fresh index
    where a raised level's first plan holds V pairs between leaves (`HelmholtzBuildTimings::
    replan`, `HelmholtzFmm::{v_after_plan, v_crossovers, v_crossovers_after_plan, replanned}`).
  - `nd-fmm-validate`: `Case::v_after_plan`, `Row::{v_after_plan, v_crossovers, replanned}`, the
    build part "replan", `--v-after-plan off|taken|all`, the crossovers in "Near pairs".
  - `tools/helmholtz/tasks/ch4-3b2b-runs.sh` (`errors`, `w1`, `w3`, `reverse`) and `ch4-3b2b-tables.py`.
    Report `fmm-validate/results/helmholtz-ch4-3b2b.md`; record `docs/helmholtz/tasks/CH4.3b2b.md`.
  - The plan reused the first plan's index for the second; on several ranks it carries the ghost
    leaves' numbering and `Plan::with_rules_on` refuses it (caught by the MPI list at 2 ranks).
- Tests: `tests/helmholtz/v_crossover.rs` (the closed form); `check_v_after_plan` in
  `tests/helmholtz_fmm.rs` (the sphere at kD = 30, the time rule at named costs: the M2L per level
  unchanged, the levels raised exactly where named, V pairs at most and conversions at least the
  setting off's, errors within 1.1×, 2 threads and the one-rank FMM bit for bit, Rotation
  unchanged); `fmm-validate`'s `check_diagonal` `AllLevels` at 10⁻⁷ on W1 at kD = 30.
- Measurements (Kathleen jobs 653717, node-c11a-021, and 653724, node-c11a-006; `singlenode`,
  1 × 40): W1 at kD = 100–1000 and W3 at N = 10⁶, kD = 200 and 500, 10⁻³–10⁻⁸:
  - with the V rule off the defaults err 0.966–1.024× Rotation's; with it on 1.000–1.344×,
    with the pairs converted (Rotation's plan 1.6–9.2× as many; qualitatively, at 10⁻⁶);
  - the levels taken from the waves: the re-decision −0.12 to +0.02 s per case (≤ 3 %), within the spread;
  - the raised levels with waves (10⁻⁷, 10⁻⁸): their leaf pairs all convert after the plan, 0.09–
    0.75 s gained per case in both run orders, within 2–32 % of the levels' mean costs; the Also's
    level (58,551 pairs) among them; errors at 10⁻⁷ 0.58–0.99×;
  - unraised dense levels: the mean over-converts, +0.02–0.45 s;
  - the second plan costs as much as the first (0.02–4.6 s on W1; 14 s for nothing on W3 at
    kD = 500 before c315554); same-plan runs of one launch up to 30 % apart;
  - raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-3b2b{,-reverse}/`.
- Checks: see the PR (fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`;
  the default and workspace tests at opt-level 1, 1,368 and 1,412 passed; the MPI list at 2 and 4
  ranks at opt-level 1, after c315554; `helmholtz_fmm` one rank at opt-level 0 703.5 s at load 4–9,
  CH4.3b2a 646 s at load 2–7). Not run: `cargo deny` (no manifest), Laplace's benchmarks (no
  Laplace path), 8 ranks (no distributed code beyond the agreed second plan, run at 2 and 4).
- Decisions: the report's questions 1–4, signed off 2026-11-21 by the user on #245, "Q1-4 as
  recommended": 1, the explanation as read, nothing changes; 2, the levels taken from the waves
  justified as they are, `VAfterPlan` stays opt-in; 3, the follow-up CH4.3b2d before CH4.3b2c;
  4, unraised levels with waves not adopted, no task.
- Laplace: not touched (Helmholtz modules of `nd-fmm-exec`, the validation harness, scripts).
- Follow-ups: CH4.3b2d (the waves' V crossover on raised levels, one plan; added, question 3),
  in the roadmap before CH4.3b2c; CH4.3b2c's Also notes the run-order spread.

## 2026-11-21: CH4.3c1 C₀ at large degrees, against a double-double reference
- Done:
  - CH4.3c split into CH4.3c1 (C₀) and CH4.3c2 (the degrees refit, Kathleen), by the size rule.
  - `nd_fmm_ref::helmholtz::diagonal`: `ExtendedM2l`, `ExtendedTransfer`, `ExtendedLocal`, the
    chain of `diagonal::m2l` in double-double from the same f64 inputs (θ-factors by a scaled
    recursion, T before its rounding, the factor and sⁿ in double-double); `Transfer`'s sampling
    split into `sample_dd` and its rounding (bit for bit); `Grid` keeps its weights in double-double.
  - The floor readings of `the_bound_on_the_fmms_levels`, `against_rcr_at_large_degrees`,
    `interpolated_at_large_degrees` (tables) and `m2l_at_the_degrees_of_kd_1000` (ref) now against
    the double-double chain within 2E (before: the projection, max(2E, RCR's error), and a
    regression limit at k a 216).
  - Report `fmm-validate/results/helmholtz-ch4-3c1.md`; record `docs/helmholtz/tasks/CH4.3c1.md`.
- Tests: ref's unit tests (S → F → R identity in double-double to 3.6·10⁻³¹; θ-factors against
  f64 at p = 300; exact scaling), `the_extended_chain_against_the_f64_chains` (CI: the f64 diagonal
  form within 0.57 E, RCR within 5.5·10⁻¹², bound 5·10⁻¹¹); the ignored study
  `the_floor_against_the_extended_chain` (tables, release, 303 s on the M6).
- Measurements (the M6, accuracy only): at E's floor the diagonal form errs 25–149 u over k a
  27–216, p 36–251 (≤ 44 u at k a 54, p ≤ 76), all three f64 paths within 0.94 E; RCR 290–3,345 u
  (1.3–9.4 E); the floor about 0.6 u per degree. The kD = 1000 classes 2.86 E and 5.84 E against RCR
  are 0.12 E and 0.24 E against the reference. CH4.3a's finding at k a 1.69, η = 0.1 confirmed as the
  form's own (2.9 E, E ≪ ε).
- Checks: see the PR.
- Decisions: questions 1–2 signed off 2026-11-21 by the user on #246, "Both questions as
  recommended.": 1, C₀ = 200 kept (no change to the bound or the proposal); 2, CH4.3c2 a *Need* of
  CH4.3b2c.
- Laplace: not touched (ref's Helmholtz diagonal module, tests of `nd-fmm-tables`; no Laplace path).
- Follow-ups: CH4.3c2 (added by the split, in the roadmap after CH4.3c1), now a *Need* of CH4.3b2c.

## 2026-11-21: CH4.3b2d The waves' V crossover on raised levels, in one plan
- Done:
  - `nd_fmm_exec::helmholtz`: `VRaisedPrice` (`PerPair`, CH4.0d2's per-pair constant; `PerBox`, the
    default here, for sign-off), `HelmholtzFmmBuilder::v_raised_price`, `LeafVShape`,
    `raised_crossover`, `HelmholtzFmm::{v_raised_price, raised_v_shapes}`; before the plan, on each
    level whose waves are raised, `leaf_v_shapes` counts the local leaves' V entries that the per-pair
    crossover leaves (the per-key rule, the empty-box rule, `v_group`), in chunks on the pool, one
    all-reduce sum, and the crossover the higher of the per-pair one and the waves' cost per box over
    those entries per leaf (one all-reduce min); one plan. `VAfterPlan::RaisedLevels` (the second plan
    on the raised levels that keep their waves alone): the trusted measure.
  - `nd-fmm-validate`: `Case::v_raised_price`, `Row::{v_raised_price, raised_v_shapes}`, the example's
    `--v-raised pair|box` and `--v-after-plan raised`, the counts in "Near pairs".
  - `tools/helmholtz/tasks/ch4-3b2d-runs.sh` (`smoke`, `w1`, `w3`, `reverse`, `counts`) and
    `ch4-3b2d-tables.py`. Report `fmm-validate/results/helmholtz-ch4-3b2d.md`; record
    `docs/helmholtz/tasks/CH4.3b2d.md`.
  - The plan counted every V entry of a leaf; the first runs (job 653776) left 11,160–39,839 pairs
    on W1 at kD = 500's level 6 that the trusted measure converts (its crossover 0.64–0.68× the
    trusted one), so the count leaves out what the per-pair crossover converts. Serial, the count
    cost 4.5–5.0 s on W3 at kD = 500 (job 653782); on the pool 0.35–0.37 s (job 653786).
- Tests: `tests/helmholtz/v_crossover.rs` (the closed form, equal to the after-plan crossover of the
  same boxes and pairs); `check_v_raised` in `tests/helmholtz_fmm.rs` (3,000 points on the sphere at
  kD = 30, 10⁻⁷: the counts equal the per-pair plan's leaf rows, the crossovers on the raised levels
  only, more conversions, one plan, errors within 1.1×, 2 threads with the same counts, the one-rank
  FMM bit for bit, Rotation counting nothing, the trusted measure's crossover the per-box one);
  `check_v_after_plan` `RaisedLevels` and `PerBox` on the unraised sphere; `check_defaults` the
  default; the harness's W1 at kD = 30, 10⁻⁷ (the library's default `PerBox`).
- Measurements (Kathleen job 653782, node-c11b-008, `singlenode`, 1 × 40; job 653786, node-c11b-032):
  W1 at kD = 100, 200, 500 and W3 at N = 10⁶, kD = 200 and 500, at 10⁻⁷ and 10⁻⁸, the defaults and
  the time rule, per pair, the trusted measure, per box, per box with a second plan, both orders:
  - the per-box crossover the trusted measure's on every raised level of leaves (the Also's level
    5 among them: all 58,551 pairs convert in one plan), 0.1–10 % off on mixed levels; W3's dense
    level 4 converts nothing under any price (n_s n_t up to 256² against 6,743–9,348);
  - the output the trusted measure's bit for bit on 36 of 40 runs; on the other 4 (the time rule at
    10⁻⁷, W1 at kD = 200 and 500) the time rule decides on the one plan (kD = 500's level 6 then
    runs RCR on its 7,466 pairs left, 0.08–0.15 s faster than the trusted measure's waves);
  - against the per-pair price on W1 the raised levels' M2L and P2P −0.12 to −0.98 s per case, the
    evaluation 0.53–0.98×, the errors 0.58–1.00×; W3 the same plans (its changes the spread);
  - the second plan saved: 0.03–1.09 s of build on W1, 0.21 s on W3 at kD = 200;
  - raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-3b2d{,-reverse,-counts,-first}/`.
- Checks: see the PR (fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`;
  the default and workspace tests at opt-level 1; the MPI list at 2 and 4 ranks at opt-level 1;
  `helmholtz_fmm` one rank at opt-level 0 703 s at load 2.5–4 on the M6, before the self-review's
  runs). Not run: `cargo deny` (no manifest), Laplace's benchmarks (no Laplace path), 8 ranks (no
  distributed code beyond two all-reduces of the builder, run at 2 and 4).
- Decisions: the report's questions 1–3, signed off 2026-11-21 by the user on #247, "All sign off questions as recommended": 1, the acceptance as read; 2, `VRaisedPrice::PerBox`
  the default; 3, `VAfterPlan` stays opt-in, no task.
- Laplace: not touched (Helmholtz modules of `nd-fmm-exec`, the validation harness, scripts).
- Follow-ups: CH4.3b2c measures the defaults with the V price as signed off here (its line).

## 2026-11-21: The tetraleaf rename (not a roadmap task)

- The user renamed the project tetraleaf and moved it: the repository `tbetcke/fmm` was
  transferred to `tetracl/tetraleaf` (issues, pull requests, branch protection with the
  required check `run-tests` moved with it; the old web and git URLs redirect).
- Every crate renamed, directory, package and library (the user, 2026-11-21: "Repo + crates",
  directories too): `fmm-<name>/`, `nd-fmm-<name>`, `nd_fmm_<name>` became `tetraleaf-<name>/`,
  `tetraleaf-<name>`, `tetraleaf_<name>`; `octree/`, `nd-octree` became `tetraleaf-octree/`,
  `tetraleaf-octree`; the spikes' `nd-fmm-spike-<name>` became `tetraleaf-spike-<name>`.
  The map is in docs/design/workspace-structure.md, "The tetraleaf rename".
- The records keep the old names and paths (the user: "Leave as written"): this log above this
  entry, the task plans, gate reports, reviews, phase briefs, spike reports and `results/` files.
- The lock files changed in package names only (the same 548 and 569 packages, versions and
  checksums). No convention, behaviour or result changed.
- The paths on locust (`/data/ucahtbe/fmm`), Kathleen (`/scratch/scratch/ucahtbe/fmm`) and the
  development Mac keep the name `fmm`.

## 2026-11-21: Helmholtz CH4.3c2, the high-frequency degrees refitted

- Done: `DegreeRule::CALIBRATED` (`tetraleaf-exec`, `helmholtz::degree`) is CH3.3's plateau with a
  refitted high-frequency branch, ⌈min(x + max(0, e(ε)) x^{1/3} + 5, x + 0.80 (ln 1/ε)^{2/3}
  x^{1/3})⌉, e(ε) = 2.30 (ln 1/ε)^{2/3} − 0.75 L − 5.73: the excess linear in L beside CH3.3's
  term, raised by 2 for the constant density and capped by CH3.3's branch (`DegreeRule::cap`).
  CH3.3's rule stays `DegreeRule::CH3_3`; `Degrees::resolve_with` and the builder's `degree_rule`
  take another. 4–10 degrees below CH3.3's at x ≥ 43 at 10⁻³, 0–3 at 10⁻⁸, the same at x ≤ 7.
  - `tetraleaf-validate`: CH3.3's level points as data, `fit_branch` (forms A, B, C, a cap),
    `helmholtz_calibrate refit`, `Case::degree_rule`, `--rule` for `helmholtz_accuracy` and
    `helmholtz_boxes` (there also a rule by its constants).
  - `tools/helmholtz/tasks/ch4-3c2-runs.sh`, `ch4-3c2-pairs.py`, `ch4-3c2-tables.py`. Report
    `tetraleaf-validate/results/helmholtz-ch4-3c2.md`; record `docs/helmholtz/tasks/CH4.3c2.md`.
- Measurements (Kathleen, one node per job, 1 × 40; jobs and nodes in the report §9):
  - level scans from ⌊x⌋ − 2 (random charges) at x = 27, 54, 108 and 216 on W1 and W4's cube
    (N = 10⁵, and 10⁴ for kD = 1000): p − x = 1.5–28 over 10⁻³ … 10⁻⁸ where CH3.3's rule gives
    12–35; the workloads within 1–2 degrees of each other at one x;
  - the fit over 150 points (CH3.3's 96, 54 new) at most CH3.3's rule at the decades: total excess
    188 against CH3.3's 556; S7's worst pair within the FMM's at k a = 45 … 256;
  - the fit missed ε on W1 with the constant density (2.60 ε at kD = 1000, 10⁻⁸; 1.58 ε in ∇φ at
    kD = 500), where CH3.3's rule held 0.46 and 0.91 ε: the scans' random charges add the boxes'
    errors incoherently, the sphere's constant density coherently; at 10⁻⁸ level 2 carried 44 %
    of Σ|e|², at 10⁻³ every level a share. Raised by 2 (d = 3 → 5) it held 0.60 ε at kD = 250,
    500, 1000 (+4 and +6 measured too);
  - the rule: CH3.1c's matrix and CH3.3's held-out cases, 174 runs within ε (at most 0.64 ε), W1
    at kD = 250, 500 and 1000 with the three densities within ε (at most 0.94 ε, CH3.3's 0.91 ε
    there); total excess 367; the worst pair at most 4.6 ε;
  - times on one node, alternated: the evaluation 11–15 % faster at 10⁻³, about 4 % at 10⁻⁶, the
    same at 10⁻⁸;
  - raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-3c2/`.
- Checks: see the PR (fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`;
  the default and workspace tests at opt-level 1, 2,804 passed; the MPI list at 2 and 4 ranks;
  `tests/helmholtz` one rank at opt-level 0 54 s at load 8–13 on the M6). Not run: `cargo deny`
  (no manifest change), Laplace's benchmarks (no Laplace path), 8 ranks (no distributed code).
- Decisions: on #249 the user, 2026-11-21: "Merge when green" (question 1, the rule the
  default) and "q2 and Q3 as you recommend": question 2, the proposal's §3.5 amended (Appendix A);
  question 3, CH4.3c3 added (the constant density in the calibration).
- Laplace: not touched (the Helmholtz degree rule, the validation harness, scripts; the
  `tetraleaf-tables` tests' restated rule relabelled CH3.3's in comments only).
- The branch was moved onto the tetraleaf rename mid-task (its commits replayed with the new
  names; the pre-rename branch bundled in `~/projects/fmm-archive/ch4-3c2-pre-rename/`).
- Follow-ups: CH4.3b2c measures the form's default on these degrees (its *Needs*); CH4.3c3
  measures the constant density's margin (its line).

## 2026-11-22: CH4.3b2c The diagonal form by default
- Done:
  - `tetraleaf_exec::helmholtz`: `HelmholtzFmmBuilder::new` takes `HelmholtzDiagonal::Auto` (the
    time rule of CH4.3b1–CH4.3b2a), and so does the enum's `Default`; `DiagonalSettings` names `Off`,
    so the operator's own default before `with_diagonal` is unchanged. For sign-off. Docs: the
    builder, the enum, the operator module's "M2L" (the levels depend on the ranks per node where
    the scratch budget binds, and on the machine class of the costs).
  - `tests/helmholtz_fmm.rs`: `default_builder` names `Off` (the settings before); `check_defaults`
    asserts the default `Auto`, names it in its settings and prints the levels it took.
  - `tetraleaf-validate`: docs only (`Case::new` keeps `Off` named so earlier runs repeat).
  - `tools/helmholtz/tasks/ch4-3b2c-runs.sh` (`w1`, `w3`, `reverse`, `repeat`, `ranks`) and
    `ch4-3b2c-tables.py`. Report `tetraleaf-validate/results/helmholtz-ch4-3b2c.md`; record
    `docs/helmholtz/tasks/CH4.3b2c.md`.
- Tests: `check_defaults` (the sphere at kD = 30, 10⁻³: on the M6 the default takes level 2, all 34
  classes; against the direct sum, the same settings named bit for bit, 2 threads, the one-rank FMM
  at 2 and 4 ranks); `check_diagonal_auto` and `check_time_rule_raised` unchanged.
- Measurements (Kathleen jobs 663643, node-c11b-048, and 663644, node-c11a-058, `singlenode`; locust
  1 × 72 and 72 × 1): W1 at kD = 100–1000 and W3 at N = 10⁶, kD = 200 and 500, 10⁻³–10⁻⁸, the default
  against the defaults, both run orders, the options forced per level:
  - errors 0.991–1.034× on every case, 1 × N and N × 1;
  - evaluation 0.37–0.99× on Kathleen, 0.44–0.99× on locust (geometric mean of both orders); build
    plus one evaluation 0.56–1.15× and 0.76–1.06×, above 1.01 only where under 0.3 s or Kathleen's
    run order;
  - choices within 1.05× on 75/78 levels (Kathleen, 1.46 s lost of 41.7 s) and 82/90 (locust, 0.28 s
    of 12.5 s); the misses CH4.3b2a's (W3's dense levels, two raised W1 levels); the form takes 45
    and 40 levels from Auto's waves (D8's choice moves);
  - the fallback at 40 × 1 (W1 at kD = 1000) runs levels 2–3 on RCR whole, errors 1.000×; at one rank
    per core it binds on more levels (W3 at kD = 500; W1 at kD = 500 at 72 × 1);
  - at 40 × 1 the waves on W3 at kD = 500's level 4 (10⁻⁸) cost 8× their one-rank time (18 s lost,
    the defaults' too); every rank builds the diagonal tables (about 10 s at 40 × 1);
  - W3 at kD = 200 on Kathleen (CH4.3b2a's question 4): a run-order drift, the same computation
    9–20 % slower the second time in a launch; the default first ran 0.68–0.90×;
  - raw outputs in `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-3b2c*/`.
- Checks: see the PR (fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`;
  the default and workspace tests at opt-level 1, 1,381 and 1,425 passed; the MPI list at 2 and 4
  ranks at opt-level 1; `helmholtz_fmm` one rank at opt-level 0 700.5 s at load 2–4 on the M6).
  Not run: `cargo deny` (no manifest change), Laplace's benchmarks (no Laplace path), 8 ranks (no
  distributed code).
- Decisions: the report's questions 1–5, signed off 2026-11-22 by the user on #251, 2026-11-22: "Q1-5 as recommended": 1, the acceptance as
  read; 2, `Auto` the default; 3, D8 amended (the time rule may move a level from Auto's waves;
  proposal §5.3, §6.4, §12 and Appendix A); 4, CH4.3f (the time rule's costs at many ranks per
  node) off the list until CH4.5, with an Also on CH8.0; 5, W3 at kD = 200 closed.
- Laplace: not touched (Helmholtz modules of `tetraleaf-exec`, the harness's docs, scripts).
- Follow-ups: CH4.3f (added, question 4; its roadmap line); CH8.0's Also (added, question 4).

## 2026-11-22: CH4.3d1 The transfer function's length, per pair
- Done:
  - CH4.3d split into CH4.3d1 (the pair sweep, which may recommend) and CH4.3d2 (the FMM, which
    confirms) by the size rule and the H6 gate's rule of pair and FMM evidence.
  - S6's spike (`spikes/diagonal`): `lengths` (the scan of T's length per unit: S6's references,
    the f64 chain at each length from T's partial sums, the chain in double-double at p ≤ 100),
    `transfer::log10_tail` (Gegenbauer's tail at the radius 2a, the truncation model),
    `rules::refit` (CH4.3c2's rule, pinned to `tetraleaf-exec`'s degrees), `examples/lengths.rs`;
    `run_unit` unchanged. `tools/helmholtz/tasks/ch4-3d1-tables.py`. Report
    `tetraleaf-validate/results/helmholtz-ch4-3d1.md`; record `docs/helmholtz/tasks/CH4.3d1.md`.
- Tests: `spikes/diagonal/tests/lengths.rs`: the scan at 2P − 2 is S6's `f64:2P-2` variant bit for
  bit (34 classes, real and damped); the double-double chain at 2P − 2 within 10⁻²⁰ of RCR; the
  tail against double-double; the lengths; the rule against the product's; 1 and 3 threads bit for
  bit.
- Measurements (locust, 70 threads, 2026-11-22; 194 units, real k and η = 0.1, k a 2.83–216.5,
  10⁻³–10⁻⁸ at the FMM's degrees, 34 classes, three placements, 387,804 rows):
  - the shortest lengths within RCR's error (max(1.1 × RCR's, RCR's + 0.1 ε) per placement and
    norm): 1–10 degrees below
    2p at k a 22.6–32, 6–28 at k a ≥ 45, 2p at k a 11.3–16 and 10⁻⁶–10⁻⁷; their
    grid 0.84–1.00 of 2p's samples on W1's diagonal levels; two classes from RCR (k a 27.1, 10⁻⁸);
  - ⌈3(P − 1)/2⌉ admissible on no class at k a ≥ 11.3; Song and Chew's 2ka + 1.8 (log₁₀ 1/ε)^{2/3}
    (2ka)^{1/3} safe for real k at k a ≥ 45 (0.92–1.00 of the samples), failing on 1–4 classes at
    k a 11–32 (68 of 4,356 classes, up to 7× RCR's error per pair); the γ needed 0.1 to 2.3;
  - the tail model with C_τ = 0.041: 67× loose in the median; its rule safe on all 4,356 classes the
    bound takes, 2p on 126 of 134 rows (0.970–0.994 on the rest);
  - the rounding within 2E at every length but six rows at k a 2.83 (2.0–2.7 E);
  - raw rows in `~/projects/fmm-archive/locust/runs/ch4-3d1/`.
- Checks: see the PR (fmt; Clippy default, examples, workspace all-targets; rustdoc; the default and
  workspace tests at opt-level 1; the spike's Clippy, tests with the ignored ones, every spike
  built). Not run: the MPI list (no MPI crate changed), `cargo deny` (no manifest change), Laplace's
  benchmarks (no Laplace path).
- Decisions: the report's questions 1–3, signed off 2026-11-22 by the user on #252: "Q1-3 as recommended": 1, the acceptance as
  read; 2, CH4.3d2 not run (closed unrun), 2P − 2 kept; 3, proposal §3.6 amended to the finding
  (Appendix A), review 2026-11-12, M8, closed.
- Laplace: not touched (a spike, a script and docs).
- Follow-ups: none (CH4.3d2 closed unrun).

## 2026-11-22: CH4.3e c_leaf re-decided with the rule
- Done:
  - `tetraleaf-exec`: `DEFAULT_C_LEAF` = 4 (2 since CH4.0d3), for sign-off, its docs the evidence;
    `tests/helmholtz/leaf_rule.rs` checks it two levels coarser than `C_LEAF` (the cap: 14–16 where
    `C_LEAF`'s level is capped at 16); `tests/helmholtz_fmm.rs`: `check_form_leaves` (below).
  - `tools/helmholtz/tasks/ch4-3e-runs.sh` (W1–W3 under the defaults named, `--c-leaf 1,2,4,8` and
    reversed) and `ch4-3e-tables.py` (`census`, `summary`, `cases`, `errors`); no harness code.
    Report `tetraleaf-validate/results/helmholtz-ch4-3e.md`; record `docs/helmholtz/tasks/CH4.3e.md`.
- Tests: `check_form_leaves` (Gaussian clusters, N = 2,000, kD = 40, 10⁻⁴, `DEFAULT_C_LEAF`, 64
  points per leaf, the W and X rules off; the time rule at free form costs and the machine's): the
  form on levels 2 and 3, level 3 with 84 occupied leaves, M2P into them and P2L out of them 7,660
  point interactions each (asserted: leaves, M2P and P2L work), errors 1.000× the form off's and
  within the bound, 2 threads and the one-rank FMM bit for bit (2 and 4 ranks in the MPI list).
- Measurements (Kathleen jobs 663653, 663654, 663655, `singlenode`, 1 × 40; locust 1 × 72; W1 and W2
  at kD = 100–500, W3 at N = 10⁶ and kD = 200, 500, at 10⁻³–10⁻⁸, on Kathleen also W1 at kD = 1000 and
  W3 resolved at kD = 100; c_leaf 1, 2, 4, 8 in both orders; 114 launches, every one exit 0):
  - leaves on levels of k a ≥ 2.8 (the form's range) at every c_leaf, 1 included (a leaf of c_leaf
    λ has k a ≤ 5.4 c_leaf), whatever their M2L (the form, RCR, the plane waves or none): 8–9 of
    Kathleen's 8–10 trees per ε and all 5 of locust's, at every ε; W2's with W and X lists on them;
  - every run within ε (at most 0.27 ε in φ, 0.44 ε in ∇φ), each order's output the other's;
  - build plus one evaluation over c_leaf 2's: c_leaf 4 0.874 (Kathleen) and 0.790 (locust), 8
    0.849 and 0.780, 1 1.417 and 1.518; the gain W3 at kD = 500 (c_leaf 4 0.26–0.36×), elsewhere the
    same tree or 0.93–0.98× (W1, W2 at kD ≥ 500 on Kathleen);
  - raw outputs in `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-3e/`.
- Checks: see the PR (fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`;
  the default and workspace tests at opt-level 1, 1,381 and 1,425 passed; the MPI list at 2 and 4
  ranks; `helmholtz_fmm` one rank at opt-level 0 1,315 s at load 24–27 on the M6, the test's first
  version, not comparable with CH4.3b2c's 700.5 s at load 2–4). Not run: `cargo deny` (no manifest change), Laplace's benchmarks (no Laplace path), 8
  ranks (no distributed code).
- Decisions: the report's questions 1–3, signed off 2026-11-22 by the user on #253: "Q1-3 as
  recommended": 1, the acceptance as read; 2, c_leaf 4 the default (D11 amended), with an Also on
  CH4.5; 3, proposal §3.7, §5.1 and §5.7 amended to the finding (Appendix A).
- Laplace: not touched (the Helmholtz builder's constant, Helmholtz tests, scripts, docs).
- Follow-ups: CH4.5's Also (c_leaf 4 at many ranks per node, its line); the empty-box rule's X
  entries of source-free leaves noted in the report §5, not followed up (their P2L adds nothing).

## 2026-11-22: CH4.3c3 The constant density in the calibration
- Done:
  - `tetraleaf-validate`: `helmholtz_calibrate --density random|planewave|constant`;
    `helmholtz_calibration::{point_workload, PointLine}` (a point line's workload field carries the
    density, `W1/constant`; `fit` and `refit` read old and new files); `refit` prints CH4.3c2's fit
    and rule beside the default, fits form C under the least raised cap (CH3.3's branch, its
    coefficient from 0.80 by 0.01) and a margin table; `--rule ch4-3c2` in `helmholtz_accuracy` and
    `helmholtz_boxes`.
  - `tetraleaf-exec`: `DegreeRule::CALIBRATED` the refit on the worst density (signed off)
    (C = 2.00, a = −0.55, b = −4.66, d = 2, cap 0.82); CH4.3c2's rule kept as
    `DegreeRule::CH4_3C2`; the module docs and doctest.
  - `tools/helmholtz/tasks/ch4-3c3-runs.sh` (`scans`, `scans-low`, `verify-w1`, `verify-matrix`,
    `verify-w1-all`, `times`), `ch4-3c3-tables.py` (`scans`, `margin`, `matrix`). Report
    `tetraleaf-validate/results/helmholtz-ch4-3c3.md`; record `docs/helmholtz/tasks/CH4.3c3.md`.
- Tests: `tests/helmholtz/degree.rs`: the default covers `MEASURED` and `MEASURED_CONSTANT` (the
  constant density's 36 degrees, exact), lies at or below its cap's rule everywhere on the grid
  (above CH3.3's by one at 39 of 5,763 points, x = 8–21, ε ≤ 10^{−6.7}), at most S7's and
  monotone; CH4.3c2's rule kept and its three misses of the constant density named;
  `helmholtz_calibration`'s point-line round trip with each density, old lines and malformed ones.
- Measurements (Kathleen, `singlenode`, 1 × 40, jobs 663686–663701, 6.8 node-hours; the pair evidence
  on the M6):
  - 14 level scans of W1 with the constant density, kD = 250, 500, 1000, x = 6.8–216: it needs
    0–3 degrees over CH4.3c2's random-charge fit, more at larger x (+2–3 at x = 216, 0–1 at
    x ≤ 54); CH4.3c2's +2 is one short at x = 216 (10⁻³, 10⁻⁷) and at x = 13.5, 10⁻⁸ (two of
    three trees, 0.51 and 0.85 ε at p = 27), up to 2 too many at x ≤ 54;
  - CH4.3c2's rule on today's trees (c_leaf 4) with the constant density within ε, at most 0.94 ε;
  - the refit over 234 points: no rule under CH3.3's branch covers x = 13.5 at 10⁻⁸ (28 against
    27); under the cap 0.82 total excess 349 (CH4.3c2's rule 472, not covering); 0–2 degrees below
    CH4.3c2's at x ≤ 150 but one above at x = 8–21 and ε ≤ 2 · 10⁻⁷ (39 grid points), −1 to +2
    beyond x = 150;
  - pair evidence: S7's worst pair at the refit's degree at most 4.8 ε at k a = 45 … 256, within
    the FMM's confirmed 19–42 ε;
  - FMM evidence: CH3.1c's matrix and CH3.3's held-out cases (174 runs each rule) within ε, at most
    0.44 ε (CH4.3c2's 0.64 ε); W1 at kD = 250, 500, 1000, three densities, 10⁻⁸ … 10⁻³, within ε,
    at most 0.65 ε (CH4.3c2's 0.94 ε); errors up at 10⁻³ (within 0.65 ε), down at 10⁻⁸;
  - times, the rules alternated on one node: W1's evaluation 0.86–0.93× at 10⁻³, 0.98–1.02× at
    10⁻⁶ and 10⁻⁸;
  - raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-3c3/`.
- Checks: see the PR (fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`;
  the default and workspace tests at opt-level 1, 1,384 and 1,428 passed; the MPI list at 2 and 4
  ranks at opt-level 1). Not run: `cargo deny` (no manifest change), Laplace's benchmarks (no
  Laplace path), 8 ranks (no distributed code).
- Decisions: the report's questions 1–3, signed off 2026-11-22 by the user on #254, "1-3 as
  recommended": the acceptance as read; the refit the default (cap 0.82, one degree above CH3.3's
  rule at x = 8–21 for ε ≤ 2 · 10⁻⁷; CH4.3c2's rule kept as `DegreeRule::CH4_3C2`); proposal §3.5
  amended (Appendix A).
- Laplace: not touched (the Helmholtz degree rule, the harness, scripts, docs).
- Follow-ups: CH4.4's Also (the constant density on the low-frequency trees, its line).

## 2026-11-23: CH4.4a The kD sweep beside FMM3D
- Done:
  - CH4.4 split into CH4.4a (the sweep: errors, crosscheck, time, memory, build) and CH4.4b (the
    crosscheck mapped to levels and classes) by the size rule.
  - `tetraleaf-validate`: `helmholtz_accuracy::Case::defaults` (every setting the library's),
    `Row::memory` (`Memory`, `reset_peak_resident`, `peak_resident`: the FMM's resident growth over
    its build and evaluations, Linux), `helmholtz_fmm3d::maxrss`; the `helmholtz_fmm3d` example's
    `--settings harness|defaults`, `--density`, a column "memory GB", a table "Build", the levels in
    the log, and a failed FMM3D run reported as a row instead of stopping `compare`; the
    `helmholtz_accuracy` example's peak line says the peak is reset before each build.
  - `tools/fmm3d/run.sh helmholtz`: `<workload>@<kD>/<density>`, `H_SETTINGS`, the driver once per
    eps under the new `tools/fmm3d/maxrss.py` (FMM3D's peak memory; Kathleen's compute nodes lack
    GNU time), stale outputs removed before each launch; `tools/helmholtz/tasks/ch4-4a-runs.sh`,
    `ch4-4a-tables.py`; `tools/kathleen/README.md` names two slow nodes. Report
    `tetraleaf-validate/results/helmholtz-ch4-4a.md`; record `docs/helmholtz/tasks/CH4.4a.md`.
- Tests: `check_defaults` (`Case::defaults` against `HelmholtzFmmBuilder::new` with nothing else
  set, bit for bit, on W1 at kD = 30, 10⁻⁷; a wrong default fails it; the memory on Linux), at 1, 2
  and 4 ranks; unit tests `maxrss_line`, `densities_change_the_charges_only`.
- Measurements (Kathleen, one node per job, ours 4 × 10, FMM3D v2.1.0 on 40 threads; jobs 663706,
  663732–663737; 26 cases × 10⁻³, 10⁻⁶, 10⁻⁸):
  - ours within ε at the samples everywhere (at most 0.76 ε) and over all targets; worst box at most
    100 ε but W1 at kD = 1000 with the plane wave's trace at 10⁻⁸, 114.7 ε (∇φ), at a tangent point
    of the sphere and its cube (CH4.0b's placement); 67.8 ε at kD = 500, 43.3 ε with random charges
    at kD = 1000;
  - ours over FMM3D's faster variant's whole call 0.09–0.95 at N ≥ 10⁵ (geometric mean 0.21),
    0.08–0.17 on W1 at kD = 500 and 1000 (W1 at kD = 1000: 28–40 s against `fastker`'s 287–416 s);
    slower at 10⁻³ on six small cases, the first ε of a launch;
  - our memory 21–29 GB at kD = 1000; FMM3D `default` 44–108 GB at kD = 500 and above the node's
    180 GB at kD = 1000 (killed at 10⁻³, 10⁻⁶, 10⁻¹²), `fastker` 45–118 GB there, so `fastker` is
    the reference at kD = 1000; a later ε's memory in one launch is a lower bound (job 663737: up to
    about 30 % low);
  - our build 2.6–2.9 s at kD = 500, 16–19 s at kD = 1000, the RCR tables 9.2–12.9 s of it;
  - node-c11b-004 and node-c11b-013 about 3× slow for both codes on N ≥ 10⁶ (jobs 663707, 663708,
    663710), same outputs; rerun elsewhere (663736), the slow runs kept apart;
  - raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-4a/`.
- Checks: see the PR (fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`;
  the default and workspace tests at opt-level 1; `helmholtz_accuracy` at 2 and 4 ranks; its
  one-rank debug run at opt-level 0 437.8 s at load 19–24 on the M6, not comparable with the
  recorded 246 s at load 2–3). Not run: the MPI list (no MPI crate changed; `helmholtz_accuracy` is
  not in it), `cargo deny` (no manifest change), Laplace's benchmarks (no Laplace path), 8 ranks
  (no distributed code).
- Decisions: the report's questions 1–4, signed off 2026-11-23 by the user on #255: "Q1-4 as recommended": the acceptance as read;
  the 114.7 ε box a finding for CH4.4b; CH4.5 with `fastker` alone at kD = 1000 and memory one ε
  per launch.
- Laplace: not touched (the harness, its example, scripts, docs).
- Follow-ups: CH4.4b's Also (the worst box above 100 ε); CH4.5's Also (FMM3D `fastker` alone at
  kD = 1000, memory one ε per launch, the slow nodes excluded), both signed off.

## 2026-11-23: CH4.4b The crosscheck mapped to levels and classes
- Done:
  - `tetraleaf-exec`: `M2lOverride { level, degree, m2l: OverrideM2l::{Setting, Rcr, RcrClasses} }`,
    a measurement setting, empty by default (`HelmholtzOperator::{with_m2l_overrides,
    m2l_overrides}`, `HelmholtzFmmBuilder::m2l_overrides`, `M2lOverride::check`, `OverrideError`,
    `HelmholtzFmmError::M2lOverride`): a level's degree in place of the rule's before every rule
    reads it (the builder's degrees, so the plan, the near rules and the waves' levels see it); RCR
    on a level, or classes taken off the form after the bound and the time rule chose them.
  - `tetraleaf-validate`: `Case::m2l_overrides`, `helmholtz_boxes::{Reference::extend,
    class_ratios, threshold_decade}`; the `helmholtz_boxes` example's `--m2l defaults`, `--study
    levels,m2l`, `--class-runs`, `--refine n`, `--refine-faces`, `--raise-by`, `--raise-levels`,
    `--raise-together`, `--reference-cache`, the tables "Levels as run" and "The M2L's parts".
  - `tools/helmholtz/tasks/ch4-4b-runs.sh`, `ch4-4b-tables.py` (with `pairs`, S7's per-pair evidence).
    Report `tetraleaf-validate/results/helmholtz-ch4-4b.md`; record `docs/helmholtz/tasks/CH4.4b.md`.
- Tests: `tests/helmholtz/m2l_override.rs` (k = 40, 10⁻⁴, 10⁻⁷, 10⁻⁸ under Auto at free form costs:
  each override's level as named, the others the setting's; a degree under `Setting` the operator
  given that degree; the refusals); `check_m2l_override` in `tests/helmholtz_fmm.rs` (the cube at
  kD = 40 + 2i, 10⁻⁷: RCR on the form's level bit for bit the time rule's RCR at free RCR costs, every
  class off the same, some classes off within `DIAGONAL_RATIO`, RCR on a wave level within
  `PLANE_WAVE_RATIO`, a named degree under Rotation bit for bit `Degrees::PerLevel`, 2 threads and
  the one-rank FMM bit for bit, a degree above p_w under the setting on a wave level through the
  builder, a level below 2 refused); `the_batched_budget_stays_spent` (an override's RCR keeps the
  dense budget spent, fails without the fix); `check_defaults` in `tetraleaf-validate`'s
  `tests/helmholtz_accuracy.rs` (`Case::m2l_overrides` reaches the builder); unit tests of
  `Reference::extend` (bit for bit the union's) and `class_ratios` (the rule's classes).
- Measurements (Kathleen, `singlenode`, 1 × 40, jobs 663781–663784, 663788, 663789; 47 launches, W3's 9
  again with CH4.4a's worst boxes, and 4 remedy launches, every one exit 0): CH4.4a's cases with a level of the form or RCR at k a ≥ 2.8, ε 10⁻³,
  10⁻⁶, 10⁻⁸, under the defaults:
  - the reference sampled and refined (`--refine 8 --refine-faces`, on W3 CH4.4a's worst boxes by
    `--refine-cells`); W1's worst boxes CH4.4a's to 0.8 %, W3's φ to 0.3 %; W2's and W3's ∇φ figures
    differ by the normaliser (the sample's RMS), CH4.4a's stay the gate's;
  - the levels' parts add up (rest ≤ 0.004 at 10⁻⁶ and 10⁻⁸, ≤ 0.04 at 10⁻³; on W3 the levels without
    V pairs raised too); the worst boxes of W1 and W2 all at the tangent points, three to six levels
    each 0.11–0.69 of the error there; W3's some one level's (the M2L's part ≤ 0.023);
  - the form on RCR (154 runs), Batched on RCR (11) and the classes by decade below the bound's
    threshold on RCR (55): no worst box or ℓ2 changed (1.000); the waves on RCR (30): RCR ÷ default
    0.978–1.19, the default at most 1.023× RCR (1.034× in ℓ2);
  - the 114.7 ε box (114.80 here, the same box): levels 2–5, 0.14–0.29 each; level 3 at +2 89.4 ε;
    every level at +1, +2, +4 48.4, 21.7, 4.6 ε (+4 %, +8.5 %, +13 % evaluation, one launch); pair
    evidence 3.3–5.5 ε per pair at the rule's degrees, 1.3–2.7 ε at +1; within D1 (kD ≤ 500) every
    worst box ≤ 68.2 ε;
  - raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-4b/`.
- Checks: fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`; the default
  and workspace tests at opt-level 1; the MPI list at 2 and 4 ranks (again after the self-review's
  tests: `helmholtz_fmm` 46.6 and 44.5 s); `helmholtz_accuracy` at 1, 2 and 4 ranks; `helmholtz_fmm`
  one rank at opt-level 1 45.3 s (44.1 s before the self-review's check), at opt-level 0 1,009 s at
  load 11–19 on the M6 before it (CH4.3e 1,315 s at load 24–27; not comparable); CI green on #256. Not run: `cargo deny` (no
  manifest change), Laplace's benchmarks (no Laplace path), 8 ranks (no distributed code).
- Decisions: the report's questions 1–3, signed off 2026-11-23 by the user on #256: "Q1-3 as
  recommended": the acceptance as read (the M2L criterion one-sided); §9.1's 100 ε bound gated
  within D1's range (kD ≤ 500) and reported beyond it (proposal §9.1 amended, Appendix A);
  `M2lOverride` kept public.
- Laplace: not touched (the Helmholtz operator and builder, the harness, scripts, docs).
- Follow-ups: none (question 2's recalibration alternative not taken).

## 2026-11-23: CH4.5 Host performance against FMM3D at matched accuracy
- Done:
  - `tools/fmm3d/driver.f90` (`helmholtz` mode): FMM3D's setup (`hndiv`, `pts_tree_mem`,
    `pts_tree_build`, `pts_tree_sort` as `hfmm3d` calls them) timed once per eps apart from the
    calls (`tree_s=` at the end of the line); the OpenMP binding printed. Outputs unchanged bit for
    bit against the driver before.
  - `tetraleaf-validate`: `helmholtz_fmm3d::tree_seconds`; the example's `compare --evaluations n`
    and `--c-leaf c`, our times to the millisecond (the Build table to 0.1 ms, the first evaluation
    beside the last), `errors`' "tree s" and "memory GB" columns.
  - `tools/helmholtz/tasks/ch4-5-runs.sh` (stages grid, ours, cleaf, time, bind) and `ch4-5-tables.py`
    (the matches by the closest and one-sided rules, the eps lists, the report's tables, a selftest
    on CH4.0e's rows); `tools/fmm3d/README.md`. Report
    `tetraleaf-validate/results/helmholtz-ch4-5.md`; record `docs/helmholtz/tasks/CH4.5.md`.
- Tests: `tree_seconds` and `seconds` on lines with and without `tree_s=` (unit tests); smoke runs of
  `compare` on the M6 (W1 at kD = 30, 1 and 2 ranks: the checksum the same with one and two
  evaluations, `--c-leaf` changing the tree); the driver's outputs `cmp`-identical before and after
  (both variants, 10⁻³ and 10⁻⁶); the tables' selftest (CH4.0e's three hand-checked one-sided eps)
  on both archives.
- Measurements (Kathleen `singlenode`, jobs 663813, 663814, 663816, 664298, 664306, excluding
  node-c11b-004 and node-c11b-013; 663952 and 663953 cancelled, a stale script; locust detached):
  CH4.4a's 26 cases at 10⁻³, 10⁻⁶, 10⁻⁸:
  - ours under the defaults at four splits, launches a and b, two evaluations (624 launches per
    machine, every checksum the same over splits and launches); FMM3D over 14 eps (the grid) and
    timed at the matches; binding on five large cases; c_leaf 2 and 4 on W3 at N = 10⁶, kD = 500;
  - our best split over FMM3D's call at the closest eps (its faster variant), geometric means:
    Kathleen 0.41, 0.31, 0.34 (N ≥ 10⁶: 0.13, 0.14, 0.18), locust 0.25, 0.26, 0.26 (0.13, 0.14,
    0.16); 1 × N 0.39–0.52 and 0.32–0.43; the one-sided match the same picture;
  - FMM3D faster on ten Kathleen rows of N ≤ 1.2·10⁴ (1.1–4.4×, calls of 5–104 ms): our build
    (Batched's matrices at p = 11, 73 of 81 ms on W1 at kD = 30), not the evaluation (0.15–0.74×);
  - at 1 × N the shared steps 32–91 % of the build, 24–83 % at the best split (CH4.0k's evidence);
  - FMM3D's peak 2.2–2.5× our FMM's growth (N ≥ 10⁵, geometric means); `default` at kD = 1000
    442–447 GB at 3·10⁻³ and 10⁻³ (locust), killed on Kathleen on W2 at kD = 500 at 10⁻³;
  - binding FMM3D 0.99–1.14× its unbound time; c_leaf 4 0.24–0.89× c_leaf 2 but at 72 × 1
    (0.80–1.11×, where the 114 MiB scratch per rank sends W3's levels 2–3 to RCR);
  - FMM3D's errors on locust within 1.064× Kathleen's grid (508 values);
  - raw outputs in `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-5/`.
- Checks: fmt; Clippy default, examples, workspace all-targets; rustdoc `-D warnings`; the default
  (1,392) and workspace (1,436) tests at opt-level 1; `bash -n` and `py_compile` on the scripts. Not
  run: the MPI list (no MPI crate's code beyond the example), `cargo deny` (no manifest change),
  Laplace's benchmarks (no Laplace path).
- Decisions: CH4.0k kept off the list at the start (the user, 2026-11-23: "Keep off; CH4.5 shows it
  (Recommended)"). The report's questions 1–4 signed off as recommended (the user on #257, 2026-11-24: "Accept all 4 decisions as recommended."): the
  acceptance as read; CH4.2d and CH4.3f kept off the list; CH4.7 added off the list.
- Laplace: not touched (the example, the validation crate's parser, the FMM3D driver, scripts, docs).
- Follow-ups: CH4.7 (the form choice prices the tables' build for small trees), question 4, its
  roadmap line off the list. Next: the H4 gate.

## 2026-11-24: H4.G Gate (run; H4 kept open for CH4.8)
- Done:
  - `/milestone-gate H4` on `main` at 4d28d41 (#258). Report `docs/helmholtz/gates/H4.md`:
    - the gate condition on the random charges met (CH4.4a, CH4.4b, CH4.5): within ε on W1 to
      kD = 1000, W2 to 500, W3 to 200; no error at a class boundary; 0.13–0.18× FMM3D's call for
      N ≥ 10⁶ at matched accuracy, with the one-rank-per-node figures (review 2026-11-19, A6);
    - CH4.0–CH4.5 merged (#211–#257), each with its record and sign-offs; eight H4 tasks open by
      earlier sign-offs (CH4.0f, CH4.0g, CH4.0k, CH4.0l, CH4.2d, CH4.3f, CH4.7, CH4.6), the gate
      run with them open (the user: "Run the gate now (Recommended)");
    - CI on `main` over the milestone and its job times against their limits; proposal §9's
      items; the defaults on the cases they now cover; H4's gain, the degrees and §7's memory
      model against the measurements; corrections R1–R6, recommendations, a retrospective.
  - The project review at the gate, `docs/reviews/2026-11-24-H4.md`: two read-only passes on
    Fable at medium effort over 4d28d41. Checked by the driver: M15, M17, A9, B11, B14, L1, C8,
    P2, P9, P10, K2. New findings M15–M17, A9, A10, B11–B15, C8, C9, L9, P9–P11, K6–K8, T6, U6;
    the status of every earlier finding.
  - M15's run on the gate branch (Kathleen job 672173, node-c11a-120; stage `h4-gate` of
    `tools/helmholtz/tasks/ch4-4b-runs.sh`): W1 with the constant density at kD = 250 and 500 holds
    (ℓ2 ≤ 0.64 ε, worst box ≤ 46.5 ε); W2 with it misses ε in ℓ2 (∇φ 1.28 ε at kD = 500, 10⁻³)
    and the 100 ε box bound (up to 143.4 ε), at the sphere's tangent point on z = 0. Raw outputs
    in `~/projects/fmm-archive/kathleen/runs/h4-gate/`.
  - Roadmap: H4's done lines condensed (in full at 4d28d41); CH4.8 added and H4.G's *Needs*
    corrected to CH4.0–CH4.5 and CH4.8 (R1); the status line rewritten (R2); CH7.2's f32 phase at
    c_leaf 4 (R4); CH4.5's line names the nine rows FMM3D ran in one variant (R5); the review's
    Alsos on CH4.3f, CH4.7, CH7.1, CH9.1 and CHA.5, CHA.6, CHA.7, CHA.8, CHA.9, CHA.10; CHA.7a and
    CHA.13 added; the priority list: CH4.8 and H4.G (item 11), the FFT track (12), H2 (13), H5
    (14).
  - Proposal (draft 0.8 kept): §7's "H4 measurements" (R3) with its Appendix A line.
    `laplace-fmm-plan.md` §8's FMM3D sentence corrected (R6; review B14).
- Tests: none (documents and a script stage).
- Checks: none of cargo's (no Rust or manifest change); `bash -n` and a dry run of the script's
  new stage, locally and on Kathleen; `tools/roadmap/sync_issues.py --out` reads the roadmap (H4's
  issue #145 stays open, 33 of 43); CI on `main` green over the milestone (two first-attempt
  install failures, #224 and #227, before and at #227's retry).
- Decisions: the gate's questions 2–5 signed off by the user in the session, 2026-11-24, as
  recommended ("Accept all (Recommended)" for the corrections and the triage; "FFT, then H2 and H5
  (Recommended)" for the list); question 1 "Run first, then close (Recommended)", and on the
  run's result "Keep H4 open, CH4.8 (Recommended)".
- Laplace: not touched (documents; `laplace-fmm-plan.md`'s sentence only).
- Follow-ups:
  - CH4.8 (item 11), then H4.G again.
  - The retrospective's changes to `/milestone-gate` and `/next-task`, for the user
    (`.claude/skills/`): open tasks off the list do not stop a gate; a report's bound is verified
    on the density its record names worst; one setting per launch for Kathleen timings; new
    report scripts import `tools/helmholtz/common.py` once it exists; a by-hand `cargo check` of
    `spikes/` at each gate.

## 2026-11-24: CH4.8a The constant density on W2: the error mapped and a remedy chosen
- Done:
  - CH4.8 split into CH4.8a and CH4.8b (roadmap), as CH4.4b left a degree-rule remedy to a follow-up.
  - `tools/helmholtz/tasks/ch4-8a-runs.sh` (stages `smoke`, `map`, `all`, `survey`, `remedy`, `cost`,
    `repeat`, `mid-eps`) and `ch4-8a-tables.py` (`rules`, `cost`, `raised`, `repeat`), beside CH4.4b's tables.
    No library or harness code. Report `tetraleaf-validate/results/helmholtz-ch4-8a.md`; record
    `docs/helmholtz/tasks/CH4.8a.md`.
- Tests: none new (no code). Every base run equals the H4 gate's (the same sample from its cache:
  1.28·10⁻³, 56.63, 101.02, 143.40 ε); the levels' parts add up (rest ≤ 0.024 of Σ|e|²).
- Measurements (Kathleen `singlenode`, 1 × 40, jobs 672424, 672432, 672477, 672488; 208 launches,
  every one exit 0):
  - the mapping of W2 with the constant density at kD = 250 and 500 (10⁻³, 10⁻⁶, 10⁻⁸): the M2L adds
    nothing (49 runs, worst box 1.000, ℓ2 0.999–1.005); the degree rule's truncation at the tangent
    point, by ε at different levels: the plateau's edge (k a = 3.38, Batched at p = 7) 0.47–0.50 of ∇φ
    at 10⁻³, k a = 6.77 at 10⁻⁶, levels 2–4 the worst box at 10⁻⁸; one level raised moves the worst box
    both ways, every level raised by one brings each case within both bounds;
  - the survey: W3 with the constant density resolved at kD = 100 and at N = 10⁶ for kD = 200 and 500
    within ε (≤ 0.51 ε) and the box bound (≤ 17.3 ε) under the defaults: W2 is the only miss;
  - four candidate rules on W1 and W2 with the constant density at kD = 250 and 500: `h1` (the branch
    + 1) ℓ2 ≤ 0.48 ε, worst box ≤ 49.9 ε; `h2` ≤ 0.32 ε and 33.7 ε; the plateau + 1 adds little;
  - W2 at 10⁻⁴, 10⁻⁵, 10⁻⁷ (added at the self-review, job 672488): the default misses at kD = 500 at
    10⁻⁴ (∇φ 1.03 ε) and 10⁻⁷ (worst box 165.9 ε); `h1` holds (≤ 0.39 ε, ≤ 76.3 ε);
  - pair evidence (S7): `h1` takes the worst pair on the levels of k a ≥ 13.5 from 1.4–6.4 ε to
    0.7–2.3 ε, on the levels that carry the ℓ2 misses only 16 → 5.4 ε and 32 → 20 ε (the FMM alone shows
    those misses closed);
  - cost at kD = 500 (W1, W2, W3 at N = 10⁶), one setting per launch, A B B A: `h1` 0.989–1.047× the
    default's build plus one evaluation, geometric mean 1.017;
  - raw outputs in `~/projects/fmm-archive/kathleen/runs/ch4-8a/`.
- Checks: fmt; Clippy default, examples, workspace all-targets; `cargo doc`; the default (1,392) and
  workspace (1,436) tests at opt-level 1; `bash -n`, ShellCheck, `py_compile`, dry runs of every
  stage locally and on Kathleen. Not run: the MPI list (no MPI crate's code), `cargo deny` (no
  manifest change), Laplace's benchmarks (no Laplace path).
- Decisions: the report's questions 1–3 signed off as recommended (the user on #260, 2026-11-24: "All decisions as recommended."): the acceptance as read; `h1` as the remedy (CH4.8b
  makes it the default and amends §3.5); the plateau unchanged.
- Laplace: not touched (scripts and documents).
- Follow-ups: CH4.8b (the remedy as the default, its roadmap line), then H4.G again.

## 2026-11-25: CH4.8b The constant density on W2: the remedy as the default
- Done:
  - `tetraleaf-exec` (Helmholtz only): `DegreeRule::margin` (degrees added to the high-frequency branch
    after its cap and ceiling; 0 in `gd`, `CH3_3`, `CH4_3C2`), `DegreeRule::CH4_3C3` (the default
    until now, kept), `DegreeRule::CALIBRATED` = `CH4_3C3` with margin 1 (CH4.8a's `h1`); the module
    docs, the doctest's degrees, `tetraleaf-exec/CLAUDE.md`.
  - `tetraleaf-validate`: `--rule ch4-3c3` in `helmholtz_accuracy` and `helmholtz_boxes` (whose
    `--rule γ,…` takes a ninth constant, the margin, 0 unless named), `--rule calibrated|ch4-3c3` in
    `helmholtz_fmm3d compare`; the crate's `CLAUDE.md`.
  - `tools/helmholtz/tasks/ch4-8b-runs.sh` (stages `smoke`, `const`, `before`, `random`, `cost`) and
    `ch4-8b-tables.py` (`const`, `random`, `cost`, `selftest`). Report
    `tetraleaf-validate/results/helmholtz-ch4-8b.md`; record `docs/helmholtz/tasks/CH4.8b.md`.
  - Proposal §3.5 amended (the formula with + 1, the margin's reason, the example table's calibrated
    degrees and the top level at kD = 100 and 500), its Appendix A line.
- Tests: `tests/helmholtz/degree.rs`: the default is CH4.3c3's rule + 1 after the cap on a grid of
  0.5 ≤ x ≤ 512 and 10⁻⁸ ≤ ε ≤ 10⁻³, the plateau unchanged; CH4.8a's degrees as run (W2 at kD = 250
  and 500, all six ε, the levels the waves do not raise) for the default and for CH4.3c3's rule; `h1`
  as run (d = 3, no cap) equal to the default but where the cap binds (x = 7.1–13.5, ε ≤ 2·10⁻⁷, one
  degree more, at four points of the grid, at most p_w); CH4.3c3's rule at most its cap (the test moved to it); the existing
  tests' degrees (`resolve`, CH3.3's, the high branch) with the default's and CH4.3c3's. Every FMM
  test passes under the new degrees as it stands.
- Measurements (Kathleen `singlenode`, 1 × 40, jobs 672698–672702; locust 1 × 72):
  - the constant density under the default on W1 and W2 at kD = 10–500 (W1 and W2 also at 175, W2 at 375) and
    W3 resolved and at N = 10⁶ to kD = 500, all six ε (108 points): ℓ2 ≤ 0.67 ε, worst box ≤ 76.3 ε;
    CH4.3c3's rule on the same matrix misses at 12 W2 points, six of them new (kD = 175 at 10⁻⁴,
    1.21 ε, and its worst box at 10⁻⁸, 108.2 ε; 375 at 10⁻⁵, 1.16 ε, and its worst boxes at
    10⁻⁶–10⁻⁸, up to 150.4 ε); its rows equal CH4.8a's records;
  - CH4.4a's 18 random-charge and plane-wave cases at all six ε: ℓ2 ≤ 0.28 ε;
  - the cost, A B B A, one setting per launch, W1 at kD = 100–1000, W2 at 500, W3 at N = 10⁶ for 500, at
    10⁻³, 10⁻⁶, 10⁻⁸: build plus evaluation 0.983–1.048× on Kathleen (geometric mean 1.020),
    0.999–1.020× on locust (1.011); resident growth 0.88–1.12× and 1.00–1.08×;
  - raw outputs in `~/projects/fmm-archive/{kathleen,locust}/runs/ch4-8b*/`.
- Checks: fmt; Clippy workspace all-targets; rustdoc `-D warnings`; the workspace tests at
  opt-level 1 (1,439 passed); the MPI list at 2 and 4 ranks (all passed); `bash -n`, ShellCheck and dry
  runs of the script; `py_compile` and the selftest of the tables. Not run: `cargo deny` (no manifest
  change), Laplace's benchmarks (no Laplace path).
- Decisions: the report's questions 1–3 signed off as recommended (the user on #261, 2026-11-25: "Accept 1-3 as recommended"): the acceptance as
  read; the margin kept as the default; CH4.8 done, H4.G next (the gate decides whether CH4.4's FMM3D
  side and class mapping need a rerun under the default).
- Laplace: not touched (Helmholtz's degree rule, the harness, scripts, documents).
- Follow-ups: H4.G again (`/milestone-gate H4`), the priority list's item 11.

## 2026-11-25: H4.G Gate (second run; H4 closed)
- Done:
  - `/milestone-gate H4` on `main` at 03bc2bd (#262), after CH4.8 (#260, #261). The report's new
    §0 in `docs/helmholtz/gates/H4.md` (the first run's §1–§9 kept):
    - the gate condition met: CH4.8b's default holds W1–W3 with the constant density at
      kD = 10–500 within 0.67 ε and 76.3 ε at all six ε; the random charges within 0.28 ε;
    - CH4.8b's question 3 answered: no rerun of CH4.4's FMM3D side or CH4.4b's mapping (the
      default raises degrees by one at most; CH4.5 within the default's 1.01–1.02×; CH9.1
      re-measures);
    - CI on `main` green since the first run; #261's merge started no push run (GitHub's 502s),
      its tree identical to its PR head 05ab800, whose seven jobs passed (run 45651928891);
    - the spikes: `cargo check --all-targets` from `spikes/` at 03bc2bd, no warning;
    - corrections R7–R11, recommendations, a retrospective.
  - The project review, `docs/reviews/2026-11-25-H4.md`: two read-only passes on Fable at medium
    effort over 03bc2bd. Checked by the driver: M18–M21, A11, A12, B17, C10, P12, K2, U7. New
    findings M18–M23, A11–A13, B16–B18, C10, C11, P12, P13, K9, K10, U7; the status of every
    earlier finding (M5, M15, K8 resolved).
  - The gate's runs (M18, M19), CH4.8b's `const` stage with `CONST` set, accuracy only:
    - locust under its defaults (NEON, 128 points per leaf at ε ≥ 10⁻⁷), CH4.8b's W1–W3 matrix:
      96 launches, ℓ2 ≤ 0.68 ε, worst box ≤ 76.3 ε, no miss; 35 points on a tree one level deeper
      than Kathleen's, at most +0.09 ε and +8.3 ε;
    - W4's four distributions with the constant density at N = 10⁵, kD = 10, 30, 100, six ε, on
      locust (ℓ2 ≤ 0.33 ε, worst box ≤ 7.0 ε) and Kathleen job 672715 (node-c11a-137; ≤ 0.12 ε,
      ≤ 4.0 ε); 72 launches each, no miss.
    - Raw outputs in `~/projects/fmm-archive/{locust,kathleen}/runs/h4-gate2/`.
  - `tools/helmholtz/tasks/ch4-8b-tables.py` reads W4's case names (its selftest extended).
  - Roadmap: H4.G ticked, CH4.8a–b and H4.G condensed (in full at 03bc2bd); the status line (R11);
    CH4.5's line under CH4.3c3's rule (R10); the review's Alsos on CH2.3, CH5.2, CH9.1, CH4.7,
    CHA.4, CHA.5 and CHA.10; CHA.10a and CHA.14 added; the priority list: CHA.10a (item 12), the
    FFT track (13), H2 (14), H5 (15).
  - Proposal (draft 0.8 kept): §9.1 (R7), §3.5 (R8) and §7 (R9), with their Appendix A line.
- Tests: none (documents and a tables script).
- Checks: none of cargo's on the product (no Rust or manifest change); `ch4-8b-tables.py
  selftest`; `tools/roadmap/sync_issues.py --check` reads the roadmap (H4's issue #145 to close).
- Decisions: the gate's questions 1–4 signed off by the user in the session, 2026-11-25, as
  recommended: "Close H4 now (Recommended)"; "Accept all (Recommended)" for the corrections and the
  triage; "CHA.10a, then FFT, H2, H5 (Recommended)" for the list.
- Laplace: not touched (documents and a script).
- Follow-ups:
  - CHA.10a (item 12), then the FFT track.
  - The retrospective's changes to `/next-task`, for the user (`.claude/skills/`): an accuracy bound
    "under the defaults" verified on x86's and NEON's default trees; every bound's acceptance names
    its densities, workloads (W2) and the box measure; `tools/kathleen/README.md` on submit.sh's
    options, one argument each.

## 2026-11-25: CHA.10a The report scripts' shared module
- Done:
  - `tools/helmholtz/common.py`: `cells`, `number`, `eps_token`, `bold`, `gmean`; `tables` (every
    Markdown table of an output under its `## ` heading, a repeated header name numbered `W (2)`)
    and `find_table`; `accuracy_rows` and `build_rows` (`helmholtz_accuracy`; the Build table one
    row per run, since runs share an ε), `boxes_runs` and `boxes_run` (`helmholtz_boxes`),
    `compare_rows` (`helmholtz_fmm3d compare`, ours and FMM3D's variants, with the cells as
    printed); a `selftest`. Python 3.9 standard library; the import recipe (by the script's own
    directory, so `python3 -I` works) in its docstring.
  - `tools/helmholtz/tasks/ch4-8b-tables.py` imports it in place of its own parsers and geometric means.
    The other 14 scripts with their own `cells` are left as they are (their reports' reproduction
    lines stay valid).
  - `.claude/skills/next-task/SKILL.md`: step 5 sends a new report script to the module, and what
    two scripts need beyond it into it; the plan template names its imports.
  - Record `docs/helmholtz/tasks/CHA.10a.md`.
- Tests:
  - `common.py selftest` and `ch4-8b-tables.py selftest`, under Python 3.15 and 3.9.6.
  - `ch4-8b-tables.py` byte-identical before (6bad3c2) and after: 34 outputs (`const`, `random`
    with and without CH4.4a's directory, `cost`, `selftest`, the usage text) over the archived
    `ch4-8b`, `ch4-8b-cost` and `h4-gate2` runs of Kathleen and locust, `diff -r` empty under both
    Pythons.
  - Against the archive (a check outside the repo): CH4.3c3's 52 `verify-matrix` outputs, 348
    rows, equal to `ch4-3c3-tables.py`'s reader; all 686 `helmholtz_accuracy` outputs one Build row
    per run, no header name lost; CH4.4a's 26 compare outputs, 204 rows, equal to the raw cells.
  - The self-review (a subagent) found the Build rows of `helmholtz_accuracy` collapsed by ε (623
    of 686 outputs) and the repeated header names overwritten; both fixed before the PR, with
    cases in the selftest. It also re-ran the parsers over 830 boxes, 1,564 compare and 686
    accuracy outputs.
- Checks: `cargo fmt --all -- --check`; `py_compile` of both scripts; both selftests;
  `tools/roadmap/sync_issues.py --check`. Not run: Clippy, rustdoc and the tests of section 2 of
  `/verify`, the MPI list, `cargo deny` (no Rust, manifest or product file changed).
- Decisions: none.
- Laplace: not touched (scripts and documents).
- Follow-ups: the FFT track (item 13), CH0.9 first. CHA.10's housekeeping keeps the old scripts'
  move apart from the living tools.

## 2026-11-26: CH0.9 S9: FFT plans, bits and host timing
- Done:
  - The spike `spikes/fft-plans` (`tetraleaf-spike-fft-plans`): a `[workspace]` of its own,
    excluded from the spikes workspace. Its own committed `Cargo.lock` holds rlst 0.12 with
    `fftw_system`, rustfft 6.4.1 and mpi, so FFTW and rustfft enter no other lock file. The
    dependencies were signed off by the user on 2026-11-26: "Go ahead (Recommended)".
  - The φ step on one layout: per-box FFTW plans (interleaved or split, 2P − 1 or 2P rings,
    `Rigor::Estimate`, class 0), rustfft, and the DFT as a sum. The product (`Conversions`) is timed
    whole.
  - The examples `record` (what changes a box's bits), `times` (one setting per launch),
    `fingerprints` (MPI), and `run.sh <machine>`.
  - `tools/helmholtz/tasks/ch0-9-tables.py`, on `common.py`, builds the time tables.
  - Report `spikes/fft-plans/SPIKE_REPORT.md`, raw outputs in `spikes/fft-plans/results/`.
  - Root `CLAUDE.md` (the lock file, the target directory) and `spikes/README.md` updated.
- Results:
  - Bits per box for FFTW and rustfft: identical across batch positions, batch sizes 1–33, 1, 2, 4
    and all threads, and fresh processes, on the M6, locust and Kathleen.
  - For the record: on these FFTW builds no plan choice changed bits (one plan over the batch, ring
    stride, class 16, 2P rings). Split storage and rustfft give other bits, ≤ 8·10⁻¹⁶.
  - Fingerprints: 288 of 288 plans agree on 2 ranks, including across two Kathleen nodes.
  - The batch stays 2P − 1: 2P rings run 0.99–1.01×.
  - Interleaved scratch confirmed: split is up to 1.4× (locust) and 2.3× (Kathleen).
  - The FFT's φ step costs 0.04–0.25× (FFTW) and 0.05–0.32× (rustfft) the product's, the latter
    taken as 0.80 of the conversion.
  - The product's grid (`azimuth_count`) is not §6.7's smooth grid; an FFT on it is up to 8.7×
    slower than on the smooth one.
- Tests: `spikes/fft-plans/tests/bits.rs`, run on the M6, locust and Kathleen (job 672793), all
  passing:
  - accuracy against the sum, ≤ 1.6·10⁻¹⁵ against a bound of 10⁻¹³;
  - bits across positions, batches and threads, 36 cases;
  - bits in fresh processes.
- Checks:
  - `/verify` on the M6, all passing: fmt; Clippy (default, examples, workspace with all
    targets); rustdoc; `cargo test` and `cargo test --workspace` at opt-level 1 (2,834 passed, 0
    failed); `cargo deny --locked check licenses`; `cargo check --workspace --all-targets`.
  - `cargo tree -e normal -i fftw-sys` finds no fftw-sys, as expected.
  - Spike: fmt and Clippy clean; `cargo check --all-targets` of the spikes workspace.
  - Root and spikes lock files unchanged.
  - Self-review by a subagent. It found three overstatements and one wrong number in the report
    (the grid, D7's evidence, rustfft against FFTW, the accuracy maximum); all were fixed before
    the PR.
  - Nothing pending.
- Decisions: questions 1–3 signed off on #264 by the user, 2026-11-26: "Q1-3 as recommended".
  - D7: the product the default and reference on every machine; rustfft the one optional FFT back
    end (CH4.6a), with a check across ranks and the M6's times; FFTW's CHR.3 and CH4.6b (CH4.6
    until now) off the priority list, kept in the roadmap.
  - §6.7's plans confirmed (2P − 1 rings, interleaved class-0 buffers, a two-box scratch).
  - §6.7's grid amended: the product uses `azimuth_count`; a level's FFT grid is CH4.6a's choice.
  - Proposal amended (§6.7, §9 item 6, §10's CH4.6 split and diagram, §12 D7, Appendix A).
- Laplace: not touched (a spike outside both workspaces, documents, a script).
- Follow-ups: CH4.6a (the rustfft back end, item 13, next), with the M6's times and the grid per
  level; CHR.3 and CH4.6b off the list (roadmap).

## 2026-11-26: CH4.6a1 The trait and rustfft on the product's grid
- Done:
  - CH4.6a split into CH4.6a1–a3, measuring before the smooth grid is built. The user,
    2026-11-26: "Split a1/a2/a3 (Recommended)". rustfft is pinned `=6.4.1`, the user: "Exact
    =6.4.1 (Recommended)".
  - `tetraleaf-tables`: `Conversions::{s2f_modes, f2r_modes, rings}`.
    - S → F stops after the Legendre step: each ring's Fourier modes, laid out as an inverse
      DFT's input.
    - F → R starts from a forward DFT's output.
    - The gather, the Legendre steps and the scatter are the product's code, moved into
      helpers. `s2f` and `f2r` are bit for bit as before: a hash of their outputs, p = 3–41,
      f64 and f32, is the same before and after.
  - `tetraleaf-exec`, the setting and the back end:
    - `HelmholtzPhiStep` (`#[non_exhaustive]`): `Product`, the default and the reference;
      `RustFft` only with the new optional feature `rustfft = ["dep:rustfft"]`.
    - The crate-internal trait `PhiTransform`: one plan per (level, N_φ, direction), made for
      f32 or f64 through `Any`.
    - S → F writes the modes into each box's own signature and transforms them in place; F → R
      transforms each accumulator in place (`s2f_by`, `f2r_by`).
  - `tetraleaf-exec`, the agreement of the ranks:
    - The operator's `with_phi_step`, `phi_step_on`, `phi_fingerprints` and `with_phi_product`;
      the builder's `phi_step`, and the hidden `phi_fingerprint_salt` (the test hook).
    - `build` agrees each level's fingerprint over the ranks (all-reduce min and max). The
      fingerprint covers rustfft's version, the architecture, the CPU features rustfft
      dispatches on, N_φ and the precision. A level whose fingerprints differ runs the product
      on every rank.
  - CI:
    - The job `run-tests-rustfft`: Clippy with the feature, the φ step's unit tests, and
      `helmholtz_fmm` with the feature at 1 and 2 ranks.
    - `run-mpi-tests.sh` gains `MPI_TESTS_ONLY` and `MPI_TESTS_FEATURES`, and fails on an empty
      selection.
    - `run-licence-check` fails if rustfft is in the default graph.
  - Documentation: the crate's features section, the operator docs, and the root, exec and
    tables `CLAUDE.md`.
  - Record: `docs/helmholtz/tasks/CH4.6a1.md`.
- Tests:
  - `tetraleaf-tables`, `tests/helmholtz/diagonal_modes.rs`: the halves with the φ step as a
    plain DFT, against the reference and the product, within 256 u. Also the run layout and the
    padding, a box's bits in every batch, f32, and the refusals.
  - `tetraleaf-exec` unit tests:
    - rustfft against the product: ≤ 2.4 u at p ≤ 24, and ≤ 5.1 u up to p = 245 in release.
    - A box's bits in batches of 1, 2, 7 and 33, on 1, 2 and 4 threads.
    - `rustfft_within_the_forms_own_rounding`: on physical pairs, the FFT's distance from the
      product is at most 2.2× the product's own response to 1 u of its F or G. That distance
      reaches 0.73 at k a 0.3, in pairs the rule never takes: the form's low-frequency
      conditioning.
  - `check_phi_step` in `tests/helmholtz_fmm.rs`:
    - Every diagonal level runs rustfft. The output is 4.8·10⁻¹² (the cube) and 1.8·10⁻⁸ (the
      clusters) from the product's, at most 3.1·10⁻³ of the error, and its errors are 1.0000×
      the product's.
    - Threads and chunks bit for bit; the one-rank FMM bit for bit.
    - With one rank's fingerprints salted, every level runs the product with the product's
      bits.
  - The first bound of that check, 10⁻¹³, failed at 4.8·10⁻¹². The cause was measured (the cube's
    level 3, k a 2.5) and then shown by the pair test, before the bound was set on the error.
- Checks (the M6):
  - fmt; Clippy default, examples, `--workspace --all-targets`; docs. Clippy and docs also with
    `--features rustfft`.
  - `cargo test` (1,402 passed) and `cargo test --workspace` (1,446 passed) at opt-level 1.
  - The MPI list at 2 and 4 ranks, all passed (`helmholtz_fmm` 59 s and 52 s).
  - `helmholtz_fmm` with the feature: 76 s at 1 rank and 92 s at 2.
  - `cargo deny --locked check licenses`, with and without the feature: both pass.
  - No fftw-sys and no rustfft in the default graph; `cargo check --workspace --all-targets`.
    The lock file only adds rustfft, primal-check, strength_reduce and transpose.
  - A self-review by a subagent: nothing blocking. Fixed before the PR: a cited test file that
    does not exist, `#[non_exhaustive]`, the operator's agreement documented, the salt hook's
    zero, the licence step's match, the script's empty selection, and 4 threads in release.
  - Not run: rustfft on x86_64. Its first run is CI's `run-tests-rustfft`, on AVX or SSE4.1 code.
- Decisions: the split and the pin, above. Question 1 of the PR: "against the product to
  round-off" is met in this reading, ≤ 5.1 u per conversion, and in the FMM within the form's
  own sensitivity to 1 u. Signed off on #265 by the user, 2026-11-26: "I accept PR Question 1".
- Laplace: not touched. No Laplace path changed: tables' `helmholtz::diagonal`, exec's Helmholtz
  operator and builder only. `mpi_exec` and `invariance` passed at 2 and 4 ranks. No benchmark
  run is needed (D9): no code Laplace runs changed.
- Follow-ups: CH4.6a2, with its new Also: the harness records the back end, and the time rule's
  costs for the FFT. Then CH4.6a3, depending on CH4.6a2's sign-off.

## 2026-11-26: CH4.6a2 The time per level against the product, both grids priced
- Done:
  - The harness: `helmholtz_accuracy --phi-step product|rustfft` (`Case::phi_step`,
    `Row::{phi_step, phi_steps}`), the line "φ step:" (rustfft's version and CPU features), a column
    "φ" of "Diagonal M2L"; tetraleaf-validate's feature `rustfft` passes tetraleaf-exec's through
    (no new dependency). CI's `run-tests-rustfft` runs Clippy of the harness with it.
  - `tools/helmholtz/tasks/ch4-6a2-runs.sh` (`smoke`, `levels`, `waves`, `ffts`) and
    `ch4-6a2-tables.py` on `common.py` (`runs`, `levels`, `smooth`, `rule`).
  - Report `tetraleaf-validate/results/helmholtz-ch4-6a2.md`; record `docs/helmholtz/tasks/CH4.6a2.md`.
- Results (Kathleen, 1 × 40, jobs 673075, 673077, 673078; locust, 1 × 72, 19:35–19:44 once the node
  was quiet; one φ step per launch, ABBA; Kathleen's ranges, locust's in the report §6):
  - rustfft's S → F 0.27–0.46× and F → R 0.23–0.60× the product's thread time per conversion; the
    diagonal levels' M2L 0.63–0.93×; the evaluation 0.89–0.95× (W3's within the product's spread),
    build plus one evaluation 0.94–0.97×; errors 1.0000×, checksums agree per setting.
  - The smooth grid, priced from S9's per-box times at the levels' degrees and the level's pairs at
    the larger N_φ: 0.98–1.03× per level, 1.000–1.004× per evaluation; 0.991–1.001× with the FFT's
    difference scaled to the level's whole conversion (an upper bound).
  - The time rule: with the form's conversions at rustfft's ratio one level of 13 cases moves from
    the waves to the form (W3, kD = 200, 10⁻⁶, level 4), 1.6 % of that level, within noise.
  - CH4.1a estimated the FFT at 1–2 % of build plus one evaluation; measured 3–6 %.
  - locust: the conversions 0.31–0.71×, the levels 0.60–0.95×, the evaluation 0.91–0.99×, errors
    0.993–1.000×; the smooth grid 1.000–1.005× per evaluation (rustfft often slower on NEON's smooth
    grid); the time rule moves two levels (one a 3 % loss, one a gain where the form beats the waves
    with the product too).
- Tests: `check_diagonal` (`tests/helmholtz_accuracy.rs`) checks the φ steps as built; with the
  feature, `check_rustfft`: rustfft on every diagonal level, the product's classes, pairs and
  conversions, errors within 1.01×, threads bit for bit.
- Checks: ran on the M6 `/verify` (fmt; Clippy default, examples, workspace, the harness with the
  feature; docs; `cargo check --workspace --all-targets`; `cargo deny`; no rustfft in the default
  graph; `cargo test` 1,402 and `--workspace` 1,446 passed at opt-level 1; the debug one-rank run of
  `helmholtz_accuracy` 400 s at load 11); the harness test with the feature at 1 rank (92 passed) and
  2 ranks by hand. Not run: the MPI list (no change to exec, plan or octree). The M6 not run (the
  user, 2026-11-26: "Skip the M6"). Nothing pending.
- Decisions: questions 1–3 of #266 signed off by the user, 2026-11-26: "Q1-3 as recommended":
  (1) the product's grid kept, CH4.6a3 closed unrun; (2) no FFT variant of `DiagonalCosts`;
  (3) CH4.6a's acceptance without the M6's times. Proposal §6.7, §10 (CH4.6a) and §12 (D7) amended,
  with a line in its Appendix A; D7 amended in the roadmap.
- Laplace: not touched (the harness, scripts, documents and one CI step).
- Follow-ups: an Also on CH4.7: the levels the time rule keeps on the waves where the form is
  faster under either step. After the sign-off, a measurement of the other kinds per level (Kathleen
  job 673083, an uncommitted harness table): P2M + L2P 13–31 % of an evaluation, M2M + L2L on the
  diagonal levels 8–17 % (the ceiling of an MLFMA-style signature-domain translation, not pursued);
  CH4.9a and CH4.9b (P2M and L2P by SIMD kernels) added as item 14 of the priority list, before H2
  (the user, 2026-11-26: "Yes. Add P2M and L2P to the priority list as tasks"). Also seen there: at
  kD = 1000 the M2M into levels 0–1 (degree 0, read by nothing) costs 0.45 s of 15.2 s, not yet a
  task. Laplace measured the same way (Kathleen job 673084, `scaling --kinds`, the cube at N = 10⁷):
  P2M + L2P 19–42 % of the compute at p = 3–18, also per-point reference calls; CH4.9c added off the
  priority list (the user, 2026-11-26: "Please add it to the roadmap"). Also seen there: at 1 × 40
  the forward charges and backward output take about 690 ms of the 1,916 ms evaluation at p = 8 on
  one rank, not yet a task.

## 2026-11-26: CH4.9a1 Where a leaf point's P2M and L2P time goes, and the per-level table
- Done:
  - CH4.9a split into CH4.9a1 and CH4.9a2, measuring before the kernel (the user: "Split a1/a2
    (Recommended)").
  - `helmholtz_accuracy --levels` prints P2M, M2M, L2L and L2P per level (the table "Translations
    and leaf expansions", from `Row::kind_seconds`).
  - The `helmholtz_leaf` example: one point's P2M and L2P (without and with gradients) and their
    parts timed apart; the parts reassemble the reference bit for bit before any timing.
  - `tools/helmholtz/tasks/ch4-9a1-runs.sh`, `ch4-9a1-tables.py` on `common.py`.
  - Report `tetraleaf-validate/results/helmholtz-ch4-9a1.md`; record `docs/helmholtz/tasks/CH4.9a1.md`.
- Results (Kathleen job 673085, node-c11a-142; locust; one core each; p = 8–45, k̂ = 0.5–16, f64
  and f32):
  - The harmonics take 44–81 % of a point's P2M in f64 from p = 12 on, and with their derivatives
    58–84 % of L2P with gradients (medians over k̂; per case 33–81 % and 49–84 %); the radial
    functions most of the rest; the sum 4–10 %.
  - The harmonics routine takes two square roots and four divisions per term (one on the
    loop-carried chain), all of (n, m) alone; the radial recursion complex divisions per step, also
    for real k.
  - The per-point cost on one core is within about 10 % of the in-FMM thread time for P2M
    (Kathleen, p = 17: 2.98 µs against about 3.3 µs); L2P is less close (6.0 against about 7.9 µs).
  - f32 is barely faster (0.93–1.08× on Kathleen, 0.77–0.90× on locust at p ≤ 32); on Kathleen
    f32 at p = 41–45 is 1.37–1.40× f64 as the median, up to 1.75× (likely subnormal values,
    untested).
- Tests: `check_leaves` in `tests/helmholtz_accuracy.rs` asserts P2M and L2P on every level with
  occupied leaves and M2M and L2L somewhere; the example's bit-for-bit check (180 cases).
- Checks: `/verify` on the M6 (fmt; Clippy default, examples, workspace; docs; `cargo test` 1,402
  and `--workspace` 1,446 passed at opt-level 1); the harness test at opt-level 1 (17.8 s); the
  table at the branch head in a smoke run on the M6 (W1 at kD = 30, not timed). A self-review by a
  subagent: nothing blocking; fixed: §3's per-term count, the ranges as medians, the f32 cause as a
  hypothesis, the per-point comparison with the FMM for L2P, the plan's details. Not run:
  the MPI list (no change to exec, plan or octree), `cargo deny` (no manifest change). Nothing
  pending.
- Decisions: the split, above. Signed off 2026-11-27 (the user on #267: "Q1-2 as recommended"):
  (1) CH4.9a2's kernel restructured safe Rust first; (2) the shared leaf harmonics built with P2M in
  CH4.9a2 and reused by CH4.9b.
- Laplace: not touched (the harness, a new example, scripts and documents).
- Follow-ups: CH4.9a2 (its design by question 1, written into its roadmap line), with an Also: the
  f32 subnormal slowdown on x86; CH4.9b reuses its routine (question 2).

## 2026-11-27: CH4.9a2a The leaf harmonics and the real radial functions, batched over points
- Done:
  - CH4.9a2 split into CH4.9a2a and CH4.9a2b by the skill's size rule (a routine in
    `tetraleaf-math`, a kernel in `tetraleaf-tables`, its dispatch in `tetraleaf-exec`, runs on two
    machines); both lines in the roadmap, CH4.9b now needs CH4.9a2b.
  - `tetraleaf_math::orthonormal::leaf` (`LeafHarmonics`, `LeafScratch`): the orthonormal harmonics
    of B points as lanes by the plain three-term recurrence from coefficients tabulated once in f64,
    column by column (`columns`) or in §3.6's layout (`values`), under-range lanes zeroed below 2⁻⁹⁰⁰
    (f64) or 2⁻¹⁰⁰ (f32).
  - `tetraleaf_math::radial::bessel_j_real`: `bessel_j` at real arguments in real arithmetic, lanes
    with per-lane start orders, the same operations per lane; in f32 values below τ beyond the
    turning point zeroed.
  - `helmholtz_leaf --lanes`, the new parts, their checks, the sum on the routines' values and the
    projected P2M; `tools/helmholtz/tasks/ch4-9a2a-runs.sh`, `ch4-9a2a-tables.py` on `common.py`.
  - Report `tetraleaf-validate/results/helmholtz-ch4-9a2a.md`; record `docs/helmholtz/tasks/CH4.9a2a.md`.
- Results (Kathleen jobs 673103 and 673107; locust; one core, 16 lanes):
  - Accuracy: the harmonics within 1.02 (n + 1)² u √((2n + 1)/(4π)) per term of `harmonics` in
    f64 to p = 100, 0.87 in f32 to p = 64 (the plain recurrence's n² u near the poles); the radial
    values `bessel_j`'s bits in f64, and in f32 but for the flushed ones.
  - f64, medians over k̂: the harmonics 0.062–0.092× the reference's, the radial functions
    0.13–0.24×; P2M projected at 0.16–0.23× on Kathleen and 0.14–0.21× on locust with the reference's
    sum loop, which is then 20–55 % of it; at p = 45 the two routines cost about the sum's time.
  - f32: Kathleen's slowdown (1.40–1.42× f64 at p = 41–45) is gone from the routines and from the
    sum on their values (projected 1.07–1.54 µs, 0.63× f64's at p = 45); the reference's one-point
    sum part is no measure of f32 there (subnormal operands; a first projection subtracting it went
    negative, job 673105, superseded).
  - 16 lanes fastest of 4, 8, 16 or within 5 % on both machines.
- Tests: `tetraleaf-math/tests/orthonormal/leaf.rs` (the contract in f64 and f32, no subnormal
  output, lanes and positions bit for bit, `columns` against `values`, a larger table, the
  refusal), `tests/radial/real.rs` (bit for bit `bessel_j` in f64, in f32 but the flushed values with
  no subnormal output, lanes 1–16). The first contract, (n + 1) u, failed at p = 8 near a pole; the
  measured growth set it to (n + 1)² u with C = 10.
- Checks: `/verify` on the M6 (fmt; Clippy default, examples, workspace; docs; `cargo test` 1,410
  and `--workspace` 1,454 passed at opt-level 1; the math executables' debug time unchanged:
  `orthonormal` 20.3 s, main 20.5 s). Not run: the MPI list (no change to exec, plan or octree),
  `cargo deny` (no manifest change). A self-review by a subagent: one blocking finding, fixed (f64's
  radial values had been flushed below 2⁻⁹⁰⁰, against the acceptance's bit for bit; no f64 value of
  the runs was flushed, so the times stand); fixed besides: the coordinate range and f32's degree
  range in the docs, the contract's wording, the example's radial check, locust's load, the
  `values` times, 16 lanes as the defaults. Nothing pending.
- Decisions: the split, by the skill's rule. Signed off 2026-11-27 (the user on #268: "Q1 as
  recommended"): (1) CH4.9a2b's kernel on these routines, the FMM's errors there confirming them.
- Laplace: not touched (additions to `tetraleaf-math`'s Helmholtz modules, an example, scripts and
  documents).
- Follow-ups: CH4.9a2b, with two new Alsos on its line: subnormal products in the f32 sum, and 16
  lanes with the sum deciding the ISA question.

## 2026-11-27: CH4.9a2b P2M by the kernel
- Done:
  - `tetraleaf_tables::helmholtz::leaf` (`LeafP2m`, `P2mScratch`, `LeafCharges`, `LANES` = 16): a
    leaf's P2M for every charge vector in one call, 16 points per batch on CH4.9a2a's routines
    (`LeafHarmonics::columns`; `bessel_j_real` for real k, `bessel_j` per lane for complex k), the
    reference's products in its order, each term summed over the lanes pairwise in a fixed order.
    Safe Rust, no `tetraleaf-simd` change, no dependency; Yukawa refused (H2's path).
  - `tetraleaf-exec`: `Densities::p2m_kernel`, `LeafScratch::with_vectors`; the P2P choice chooses P2M
    (the kernel under every ISA, the per-point reference under `Reference`);
    `HelmholtzOperator::{with_reference_leaves, reference_leaves, p2m_batched}` and
    `HelmholtzFmmBuilder::reference_leaves`, a measurement and test setting.
  - The harness's `--leaves kernel|reference` (`Case::reference_leaves`, `Row::p2m_batched`);
    `helmholtz_leaf` times the kernel per point; `tools/helmholtz/tasks/ch4-9a2b-runs.sh` (`smoke`, `levels`,
    `worst`, `parts`) and `ch4-9a2b-tables.py` on `common.py`.
  - Report `tetraleaf-validate/results/helmholtz-ch4-9a2b.md`; record `docs/helmholtz/tasks/CH4.9a2b.md`.
- Results (Kathleen job 673212, node-c11a-080, 1 × 40; locust 1 × 72; one P2M per launch, ABBA):
  - Per leaf: every coefficient within C u √((2n + 1)/(4π)) Σⱼ |qⱼ eⱼ| (((n + 1)² + N) |ĵₙ| +
    |kρⱼ| |ĵₙ′|), C measured about 1.0 (f64 to p = 45, f32 to p = 32) against the tests' 10. The first
    contract, without the last term, failed near a zero of ĵ₀ (ρ by `sqrt`, the reference's by `hypot`).
  - FMM: errors 0.993–1.000× the reference P2M's on CH4.9's cases (three printed digits) and W1's and W2's constant density
    at kD = 500 on both machines; tests 1.0000×, outputs within 3.0·10⁻¹⁶.
  - P2M per run 0.25–0.31× (Kathleen) and 0.15–0.27× (locust), from 3.2–8.5 % of an evaluation to
    0.6–2.4 %; the evaluation 0.92–0.99× and 0.94–0.97×.
  - Per point, one core, f64: the kernel 0.20–0.24× (Kathleen) and 0.12–0.20× (locust) the reference.
    The batched sum is 27–56 % of it on Kathleen and no faster than the scalar sum there (0.96–1.23×;
    locust 0.70–0.83×): the workspace builds for the baseline (SSE2, NEON; two f64 lanes, no fma) and
    the sum pays a lane reduction per term.
  - f32: the reference's Kathleen slowdown (1.40× f64 at p = 45) is gone from the routines, but the
    pattern moved into the batched sum: there the f32 sum is 0.88× the f64 sum and 1.45× the scalar
    sum (subnormal products possible, not diagnosed); the f32 kernel 0.72× its f64 time.
- Tests: `tetraleaf-tables/tests/helmholtz/leaf.rs` (the contract in f64 and f32, vectors bit for bit,
  real charges the real plane of complex ones bit for bit, accumulation, scratch, refusals);
  `tetraleaf-exec/tests/helmholtz/densities.rs` (`the_batched_p2m_is_the_reference_to_rounding`);
  `tests/helmholtz_fmm.rs`: `check_leaf_kernel` (errors within `LEAF_RATIO` 1.01, outputs within
  `LEAF_TOLERANCE` 1e-13, the one-rank FMM with the reference's P2M); `check_kernels`' `Isa::Scalar`
  bit for bit `Reference` now with `reference_leaves` (the P2P kernel's identity; the batched P2M is
  not the reference's bits); every other check of the executable runs the kernel.
- Checks: ran on the M6 `/verify` (fmt; Clippy default, examples, workspace; docs; at opt-level 1
  `cargo test` 1,421 and `--workspace` 1,465 passed; the MPI list at 2 and 4 ranks passed,
  `helmholtz_fmm` 53.7 and 49.4 s); the one-rank debug runs at opt-level 0, load 3–6: `helmholtz_fmm`
  951 s (`main` 934 s, +1.8 %), `tetraleaf-exec`'s `helmholtz` 129 s, `tetraleaf-tables`' `helmholtz` 44 s.
  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path). Nothing pending.
- Decisions: question 1 of #269 signed off 2026-11-27 (the user: "Q1 as recommended"): no ISA kernel
  for P2M now, the ISA question carried to CH4.9b.
- Laplace: not touched (a new Helmholtz module of `tetraleaf-tables`, Helmholtz code of
  `tetraleaf-exec`, the harness, scripts and documents; `P2pChoice` read, not changed).
- Follow-ups: an Also on CH2.1: Yukawa's P2M by a batched kernel (the acceptance's Also for H2). An
  Also on CH4.9b (question 1): the ISA question carried (L2P's sum needs no lane reduction; one ISA
  kernel for both sums if L2P's stays far from its floor on x86), the f32 sum, `reference_leaves` for
  L2P.

## 2026-11-27: CH4.9b1 The leaf harmonics' derivatives and the real radial derivatives, batched over points
- Done:
  - CH4.9b split into CH4.9b1 and CH4.9b2 by the skill's size rule, as CH4.9a2. Both lines are in the
    roadmap; CH4.9b's text stays as the parent.
  - `LeafHarmonics::{derivative_columns, derivatives}`: per order Q̄ₙᵐ (`columns`' bits), ∂θ Q̄ₙᵐ and
    Uₙᵐ = Q̄ₙᵐ / sin θ, by a second column of the same recurrence. ∂θ Q̄ₙᵐ = n cos θ Uₙᵐ − cₙₘ Uₙ₋₁ᵐ
    and ∂θ Q̄ₙ⁰ = −√(n(n + 1)/2) Q̄ₙ¹; there is no division by sin θ, and U's under-range flush is
    taken on its own value.
  - `radial::bessel_j_real_derivatives`: `bessel_j_real`'s values (one private routine) and
    `bessel_j`'s derivatives from the neighbouring orders.
  - `LeafHarmonics`' directions scale x and y (and z) by 2⁶⁰⁰ (2¹⁰⁰ in f32) where ρ² (or r²) is below
    the normal range. The scale is exact and a select, so every other point keeps its bits.
  - `helmholtz_leaf`: the derivative columns, the radial derivatives, the restated L2P sum with
    gradients on their values, and the projected L2P with gradients.
  - `tools/helmholtz/tasks/ch4-9b1-runs.sh` and `ch4-9b1-tables.py` on `common.py`.
  - Report `tetraleaf-validate/results/helmholtz-ch4-9b1.md`; record `docs/helmholtz/tasks/CH4.9b1.md`.
- Results (one core, 16 lanes, f3d24bc; locust, and Kathleen job 673246 on node-c11a-016):
  - The derivatives are within 0.87 (∂θ) and 0.59 ((1/sin θ) ∂φ) (n + 1)³ u √((2n + 1)/(4π)) of
    `harmonics_derivatives` in f64 to p = 100, and 0.76 and 0.26 in f32 to p = 64. ∂θ's error is
    0.61–0.80 of that unit at every degree of p = 100. The radial derivatives are `bessel_j`'s bits
    in f64.
  - Per point, medians over k̂: the derivative columns take 0.064–0.100× the reference's harmonics
    with derivatives in f64 on both machines (f32 0.043–0.077×), and the radial functions with
    derivatives 0.15–0.24×.
  - L2P with gradients is projected, with the reference's sum restated on the routines' values (f64,
    medians):
    - locust: 0.17–0.23×, the sum then 37–62 % of it at 1.12–1.57 ns per term;
    - Kathleen: 0.24–0.27×, the sum then 49–73 % at 2.8–3.4 ns per term, with no gain from f32 on
      the SSE2 baseline.
  - The rescale left P2M's kernel within 1 % (ABBA on locust: 1.000× f64, 1.008× f32). The kernel's
    1–4 % against CH4.9a2b's launches is the binary's placement.
- Tests:
  - `tetraleaf-math/tests/orthonormal/leaf.rs`:
    - the derivatives' contract (C = 10) in f64 and f32, with no subnormal output;
    - `derivative_columns`' q bit for bit `columns`';
    - the layout bit for bit from the columns at 1, 4, 8 and 16 lanes in two positions;
    - degree 1 at the poles and the centre;
    - two directions with ρ² and r² below the normal range.
  - `tests/radial/real.rs`: the derivatives bit for bit in f64, f32 beside the flush (reached),
    mismatched lengths refused.
  - The first run failed at (10⁻¹⁶⁰, 0, 1) and (−10⁻⁴⁰, 10⁻⁴⁰, −0.5): a subnormal ρ² cost cos φ its
    precision, hence the rescale.
- Checks: ran `/verify` on the M6:
  - fmt;
  - Clippy: default, examples, workspace;
  - docs;
  - at opt-level 1, `cargo test` 1,429 and `--workspace` 1,473 passed;
  - `helmholtz_fmm` at 2 and 4 ranks, 54.3 s and 49.1 s;
  - `orthonormal`'s debug time 22.7 s against `main`'s 22.3 s at the same load.

  A self-review by a subagent found nothing blocking. Fixed: ρ through a subnormal in the rescale,
  the example's gradient sum checked bit for bit against `leaf::l2p`, the record, and the test nits.
  Not run: the rest of the MPI list (no change to exec, plan or octree), `cargo deny` (no manifest
  change). Nothing pending (Kathleen job 673246 ran after 1 h 55 min in the queue).
- Decisions: the split, by the skill's rule. No questions for sign-off.
- Laplace: not touched. The additions are in `tetraleaf-math`'s Helmholtz modules (`orthonormal::leaf`,
  `radial`), plus an example, scripts and documents. `tetraleaf-simd` is unchanged, and nothing
  Laplace runs calls `LeafHarmonics` or `bessel_j_real`.
- Follow-ups: CH4.9b2, with an Also on its line: the restated sum's share and cost per term, the
  part its kernel vectorises.

## 2026-11-28: CH4.9b2 L2P with gradients by the kernel
- Done:
  - `tetraleaf_tables::helmholtz::leaf::{LeafL2p, L2pScratch, LeafOutput}`: a leaf's L2P with and
    without gradients for every vector in one call, 16 targets per batch.
    - It runs on `LeafHarmonics::{columns, derivative_columns}`, `bessel_j_real(_derivatives)` for real
      k and `bessel_j` per lane for complex k.
    - The per-degree sums take the terms of ±m together (A = c⁺ cos mφ + c⁻ sin mφ,
      B = c⁻ cos mφ − c⁺ sin mφ), then the reference's degree loop runs per lane, with the centre's
      limit k/(3s) by a select.
    - The Cartesian gradient uses `LeafDirections`: `tetraleaf-math`'s lane directions, made public,
      with no value changed.
    - No lane reduction, safe Rust, no `tetraleaf-simd` change; Yukawa refused.
  - `tetraleaf-exec`: `Densities::l2p_kernel`; L2P follows the P2P choice as P2M does.
    `p2m_batched` became `leaves_batched`, and `reference_leaves` gives the reference's P2M and L2P.
  - The harness's `Row::leaves_batched` (`/ref-leaves`); `helmholtz_leaf` times the L2P kernel and its
    sum (ns per term, GFLOP/s by (p + 1)(12.5 p + 8)).
  - `tools/helmholtz/tasks/ch4-9b2-runs.sh` (`smoke`, `levels`, `worst`, `parts`, `native`) and
    `ch4-9b2-tables.py` on `common.py`.
  - Report `tetraleaf-validate/results/helmholtz-ch4-9b2.md`; record `docs/helmholtz/tasks/CH4.9b2.md`.
- Results (Kathleen job 673257 on node-c11b-046, 1 × 40; locust 1 × 72; one leaf setting per launch,
  ABBA):
  - Per target: within C = 10 of the contract. The worst measured is 1.9 (f64 to p = 45) and 1.3
    (f32 to p = 32).
  - FMM: errors are 0.993–1.000× the reference leaves' on CH4.6a2's cases and on W1's and W2's
    constant density at kD = 500. In the tests they are 1.0000×, with the outputs within 2.3·10⁻¹⁶.
  - L2P per run: 0.19–0.23× (Kathleen) and 0.17–0.27× (locust).
  - The evaluation before and after CH4.9a–b: 0.77–0.94× and 0.82–0.94×. P2M + L2P fall from 11–30 %
    to 2.9–7.7 % of an evaluation (Kathleen) and from 9–22 % to 2.0–4.4 % (locust).
  - Per point, f64: the kernel with gradients is 0.15–0.24× and 0.14–0.22× the reference, which is
    0.68–0.87× and 0.82–0.94× CH4.9b1's projection.
  - The ISA question:
    - The baseline sum runs at 4.9–8.0 GFLOP/s (Kathleen) and 9.1–15.5 (locust), within 2–3× of the
      baseline's peak.
    - `-C target-cpu=native` halves it on Kathleen (L2P kernel 0.56–0.67×, P2M kernel 0.73–0.77×)
      and gains 5–10 % on locust.
    - An ISA kernel would save 0.9–2.9 % and 0.1–0.4 % of an evaluation.
  - f32: the L2P kernel is 0.55–0.78× f64 with no slowdown; P2M's f32 is as CH4.9a2b reported.
- Tests:
  - `tetraleaf-tables/tests/helmholtz/l2p.rs`: the contract in f64 and f32, targets whose r²
    underflows, and bits across positions, leaves of 1/16/40, vectors and with/without gradients.
    Also accumulation, a larger scratch, and seven refusals.
  - `tetraleaf-math/tests/orthonormal/leaf.rs`: `LeafDirections` within 4 u of the `hypot` angles
    (2 u measured), and exact at the specials.
  - `tetraleaf-exec/tests/helmholtz/densities.rs`: `the_batched_l2p_is_the_reference_to_rounding`.
  - `check_leaf_kernel` and `check_kernels` in `helmholtz_fmm` now cover both kernels.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace; docs.
  - At opt-level 1, `cargo test` 1,441 and `--workspace` 1,488 passed.
  - The MPI list at 2 and 4 ranks passed (`helmholtz_fmm` 55.3 s and 49.4 s).
  - The debug runs at opt-level 0 were unchanged within noise (`orthonormal` 20.5 s, tables'
    `helmholtz` 44.7 s, exec's `helmholtz` 130.1 s, `helmholtz_fmm` 967 s against CH4.9a2b's 951 s).

  A self-review by a subagent found nothing blocking. Fixed after it:
  - test gaps: f64-subnormal points next to the z-axis, rescaled lanes moved, r² underflow, two
    refusals;
  - the contract's test file in the docs;
  - `helmholtz_leaf`'s sum subtracting `exp` for real k (recomputed by the tables script).

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path).
- Decisions: question 1 of #272, the ISA question, signed off 2026-11-28 (the user: "Q1 as
  recommended"): no ISA kernel for the leaf sums; the question closes.
- Laplace: not touched. The additions are a new kernel in `tetraleaf-tables`' Helmholtz module and
  Helmholtz code in `tetraleaf-exec`, plus the harness, scripts and documents. `LeafDirections` is a
  rename and `pub` of a Helmholtz type in `tetraleaf-math`, and nothing Laplace runs calls it.
- Follow-ups: none (question 1 took the recommendation, so no CH4.9d). Item 14 is complete; next
  CH2.1 (item 15).

## 2026-11-28: CH2.1a Yukawa's RCR and dense M2L tables
- Done:
  - CH2.1 split into CH2.1a–c by the skill's size rule: the tables, then the operator and FMM with
    the W1, W3 and W4 runs and D4, then the batched P2M. All three lines are in the roadmap, and D4's
    "Prepared by" names CH2.1b.
  - `tetraleaf_tables::helmholtz::HelmholtzTables` for k̂₀ = iκ̂₀ builds Yukawa's real tables
    (`is_yukawa`, `local_planes` 1). M2M, L2L and M2L are the real parts of `rcr`'s `_yukawa`
    coefficients (i^{n−n′} Ê; i^{n′−n} Ê ½; −i^{n+n′} Ê 4πκ e^{2β − κ|t|}), formed in f64 as `rcr`
    forms them and rounded once. The existing real step applies them. Every Yukawa application
    takes one plane, and two are refused.
  - `DenseM2l`: one real n × n matrix per offset, with `local_planes`, `level_bytes_for` and
    `select_for`; `level_bytes` and `select` are the two-plane case, unchanged. It checks k̂₀ even
    with no dense level.
  - `BatchedM2l` and `ClassM2l` refuse Yukawa.
  - The module docs gain a "Yukawa" section; `tetraleaf-tables/CLAUDE.md` is updated. Record:
    `docs/helmholtz/tasks/CH2.1a.md`.
- Tests: `tetraleaf-tables/tests/helmholtz/yukawa.rs`, on the M6, in the FMM-weighted measure per
  unit of conditioning (bound 2e-13):
  - Against `rcr`'s `_yukawa` forms at κ̂₀ = 0.01, 2, 40 (κ̂ a 10⁻³–17): M2L on 316 offsets
    ≤ 6.7e-15; M2M and L2L on 8 octants with rectangular and raised degrees ≤ 4.2e-16.
  - Strong damping, κ̂ a 69 and 173, where outputs are 10⁻¹⁶ and 10⁻⁴¹ of their inputs:
    ≤ 1.3e-15 relative to the output. The tables cancel as `rcr` does.
  - Dense against Rotation ≤ 1.2e-15, and against `rcr` 3.7e-15.
  - f32 against f64: 8.3e-7 (14 u).
  - Bit for bit: vectors, stored blocks, contributions, the build in parts, Dense's columns.
  - The refusals, each by its guard's message.
  - `main.rs`' `yukawa_is_refused` (the refusal this task removes) is replaced by
    `other_wavenumbers_are_still_refused`.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace; docs.
  - At opt-level 1, `cargo test` 1,458 and `--workspace` 1,502 passed.
  - The MPI list passed at 2 and 4 ranks (`helmholtz_fmm` 49.5 s and 47.5 s).
  - `print_the_hashes` gave `main`'s hashes for real and complex k on the branch (the record lists
    them).
  - The helmholtz executable's debug run is 41.4 s (the Yukawa module about 4 s of it).

  A self-review by a subagent found no blocking defect in the code; it asked for the hashes on
  record, and they are now there. Fixed after it: M2M and L2L refuse two planes for Yukawa,
  `DenseM2l` checks k̂₀, the refusals are checked by message, f32 tests were added, and a stale doc
  line was corrected.

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path: only the
  Helmholtz module of `tetraleaf-tables` changed, and Laplace's tables, layouts and cache are
  untouched). Nothing pending.
- Decisions: the split, by the skill's rule. No questions for sign-off.
- Laplace: not touched (the change is confined to `tetraleaf-tables`' `helmholtz` module and its
  tests).
- Follow-ups: CH2.1b next, with an Also on its line: Batched and Classes refuse Yukawa, so `Auto` on
  Yukawa chooses among Rotation and Dense unless CH2.1b adds their one-plane tables.

## 2026-11-28: CH2.1b The Yukawa operator and FMM
- Done:
  - `HelmholtzOperator` accepts Yukawa (k = iκ) on CH2.1a's one-plane tables; `OperatorError::Yukawa`
    is gone.
    - Each real charge column is one real vector of one plane (m with real charges, 2m with complex,
      `Densities`' storage value for value): M2M, L2L, RCR's M2L (by boxes and by pairs) and Dense
      take one plane and c m vectors (`Kernel::{multipole_columns, local_columns}`).
    - P2L `leaf::p2l_yukawa` and M2P `leaf::m2p_yukawa` per column, P2P `P2pKernel::evaluate_yukawa`
      per column (`p2p::p2p_yukawa` under `Reference`); P2M and L2P `Densities`' reference calls.
    - M2L Rotation and Dense; Auto runs Rotation on every level (`max_degree`,
      `plane_wave_min_degree` `None`), no waves (`wave_levels` none for Re k = 0) and no diagonal
      form on any level; `with_m2l` panics under Batched, Classes and PlaneWave.
  - `HelmholtzFmmBuilder` accepts Yukawa; Batched, Classes and PlaneWave named are
    `HelmholtzFmmError::YukawaM2l`; the V rule prices Yukawa's Auto levels at Rotation's cost.
  - `tetraleaf-validate`: `Workload::W1n` (W1's sphere at a fixed N, `w1:<n>`);
    `tools/helmholtz/tasks/ch2-1b-runs.sh` and `ch2-1b-tables.py` on `common.py`.
  - Report `tetraleaf-validate/results/helmholtz-ch2-1b.md`; record `docs/helmholtz/tasks/CH2.1b.md`.
- Results (Kathleen jobs 673276–673280 on node-c11b-046, 1 × 40 unless named):
  - The acceptance: within ε in all 114 cases (W1, W3, W4; κD = 10⁻²–10³; 10⁻³–10⁻⁸), at most 0.27 ε.
    The degrees are the rule's plateau at every κ; CH2.3 calibrates.
  - Deterministic: checksums equal at 1 × 1, 1 × 40 and 4 × 10.
  - Real and complex k: `main`'s checksums in 12 of 12 pairs and in every timing launch.
  - D4's time: evaluation branch/main 0.991–1.040 (gmean 1.015) on default builds, 0.947–1.035
    (1.003) with `-align-loops=64`; ranges overlap in every case: no cost measured.
- Tests:
  - `tetraleaf-exec/tests/helmholtz/operator.rs`: the Yukawa chains against the direct sum at κD =
    0.01–100 (the far chain at κD = 100 held to its round-off, 3e-6: the expansion's cancellation
    under strong damping, CH2.3's G3), complex charges bit for bit two real vectors, Dense within
    1e-14 of Rotation, the refusals, the reference's `_yukawa` chains within 2e-13, P2P bit for bit
    `p2p_yukawa`; each vector the one-vector operator on Yukawa.
  - `tests/helmholtz/p2p.rs`: Yukawa on every ISA, f64 and f32.
  - `tests/helmholtz_fmm.rs`: `yukawa_scenarios` (cube at κD = 1 with rank 0 empty, clusters at κD = 30
    with complex charges, cube at κD = 0.01 at degree 8) through `check`, `check_vectors` and
    `check_yukawa` (Auto Rotation's bits, the library's defaults, complex charges as two real vectors),
    `check_kernels`, `check_tables` (Dense), `check_rcr_split`; `check_errors` the refused M2L.
  - `tetraleaf-validate`: `W1n`'s unit test; `tests/helmholtz_accuracy.rs` two Yukawa cases.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace; docs.
  - At opt-level 1, `cargo test` 1,464 and `--workspace` 1,508 passed.
  - The MPI list at 2 and 4 ranks passed (`helmholtz_fmm` 51.5 s and 48.6 s).
  - Opt-level 0: exec's `helmholtz` 119 s at load 4–6 (CH4.9b2 130.1 s); `helmholtz_fmm` 936 s at load 2–3.5 (CH4.9b2 967 s).

  A self-review by a subagent found no blocking defect. Fixed after it: the V rule's prices on
  Yukawa (the accuracy stages rerun), the far chain's explanation and bound, RCR by pairs on Yukawa, a
  real-charge checksum case, doc fixes.

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path); locust and the
  M6 timings (one machine class; the change has no ISA-dependent part).
- Decisions: questions 1 and 2 of #274 signed off 2026-11-28 (the user: "Q1 and Q2 as
  recommended"): D4, one operator with the kind a field resolved at build (proposal §5.5, §6.3 and
  §12 amended, Appendix A); CH2.1d on the priority list in item 15 after CH2.3.
- Laplace: not touched (Helmholtz code of `tetraleaf-exec` and `tetraleaf-validate` only; `driver.rs`,
  `pipeline.rs`, `tetraleaf-tables`, `tetraleaf-simd`, `tetraleaf-plan`, `tetraleaf-octree` unchanged).
- Follow-ups: CH2.1d (Yukawa's Batched, Classes, exponential M2L and Auto; roadmap line added);
  CH2.1c next (Yukawa's batched P2M).

## 2026-11-28: CH2.1c Yukawa's batched P2M
- Done:
  - `tetraleaf_tables::helmholtz::leaf::LeafP2m` restates `p2m_yukawa` (k = iκ): îₙ by `modified_i`
    per lane at the reference's length p + 1, e^{κρ − β} per lane, real weights (q e) îₙ per real
    charge column, then CH4.9a2b's columns and lane sums. `planes` is 1 for real charges, 2 for
    complex ones (Re q's and Im q's real multipoles, `Densities`' layout). îₙ and e below the
    under-range τ (2⁻¹⁰⁰ in f32, 2⁻⁹⁰⁰ in f64) are set to zero, as `bessel_j_real` does. The
    refusal is gone; the module docs gain "Yukawa".
  - `Densities::p2m_kernel` runs the kernel on Yukawa (its fall-back gone, a kind check added); the
    operator's P2M follows the P2P choice on Yukawa as for real and complex k. L2P stays the
    reference's on Yukawa (`leaves_batched` says so).
  - `tools/helmholtz/tasks/ch2-1c-runs.sh` and `ch2-1c-tables.py` (on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-1c.md`; record `docs/helmholtz/tasks/CH2.1c.md`.
  - CH2.1 is complete (CH2.1a–c).
- Results (Kathleen jobs 673284 and 673285 on node-c11a-011, 1 × 40):
  - The FMM: CH2.1b's 114 cases within ε (at most 0.27 ε), the batched P2M's errors 1.0000× the
    reference P2M's in every case (the harness prints three digits); also with complex charges and
    on the constant density (W1 and W3 at 10⁶).
  - P2M per run 0.29–0.34× the reference's, from 7–10 % of an evaluation to 2–3 %; the evaluation
    0.93–0.95×.
  - Yukawa's reference L2P is 15–25 % of an evaluation after this.
  - The constant density on W1 at κD = 100, 10⁻⁶ misses ε on ∇φ (2.6 ε) under either P2M.
  - W1's and W2's defaults hold no point on Yukawa (their N follows Re k): the first job's `worst`
    and W1 `levels` ran empty and were rerun on W1n and W3.
- Tests:
  - `tetraleaf-tables/tests/helmholtz/leaf_yukawa.rs`, against `p2m_yukawa` per coefficient,
    C = 10:
    - f64: p ≤ 45, κ̂ 10⁻⁶–250, N 1–200, real and complex charges, one to three vectors; 0.80 of C.
    - f32 against the f64 reference: 1.54 of C, beside the f32 level's own rounding of s and β
      (2 (β + n) u, held apart) and the flushes' floor; no subnormal coefficient.
    - Bits: vector v the one-vector call's; complex charges' planes the real-charge kernel on Re q
      and on Im q; accumulation.
    - Two refusals.
    - `leaf.rs`'s `yukawa_is_refused` is removed.
  - `tetraleaf-exec/tests/helmholtz/densities.rs`: Yukawa's kernel within 10⁻¹³ like the other
    paths (the "Yukawa keeps the reference" asserts go), and complex vectors two real ones under
    the kernel.
  - `tests/helmholtz_fmm.rs`: `check_leaf_kernel` on Yukawa's three scenarios: 1.0000×, outputs
    within 4.1·10⁻¹⁶ on the M6.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace; docs.
  - At opt-level 1, `cargo test` 1,469 and `--workspace` 1,513 passed.
  - The MPI list at 2 and 4 ranks passed; `helmholtz_fmm` again on the final code at 1, 2 and 4
    ranks: 53.4, 52.9 and 49.8 s.
  - Opt-level 0 debug runs:
    - tables' `helmholtz` 42 s at load 3–4 (CH2.1a 41.4 s);
    - exec's `helmholtz` 120 s at load 5 (CH2.1b 119 s);
    - `helmholtz_fmm` 953 s at load 2–5 (CH2.1b 936 s).

  A self-review by a subagent found no blocking defect. Fixed after it: the f32 level's rounding
  held apart from C, the floor's norm, κ̂ = 250 and three complex vectors in the f64 test, a
  charge-length refusal, the kind check, and doc wording.

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path); locust and the
  M6 timings (the kernel is safe Rust without ISA dispatch; one machine class measured, as at
  CH2.1b).
- Decisions: questions 1 and 2 of #275 signed off 2026-11-28 (the user: "Q1 and Q2 as
  recommended"):
  - CH2.1e on the priority list in item 15 right after CH2.1c;
  - the constant density's gradient as an Also on CH2.3.
- Laplace: not touched (`tetraleaf-tables`' Helmholtz `leaf` module and `tetraleaf-exec`'s
  Helmholtz densities, operator docs and tests only).
- Follow-ups:
  - CH2.1e (Yukawa's batched L2P; roadmap line added, on the list next);
  - CH2.3's Also (the constant density's gradient on Yukawa; W2 needs a fixed-N form for Yukawa).

## 2026-11-28: CH2.1e Yukawa's batched L2P
- Done:
  - `tetraleaf_tables::helmholtz::leaf::LeafL2p` restates `l2p_yukawa` (k = iκ): îₙ and îₙ′ by
    `modified_i` per lane at the reference's length p + 1, e^{κr − β} per lane, the three flushed
    below τ as CH2.1c's P2M flushes them, CH4.9b2's per-degree sums per real plane, then the
    reference's real degree loop with κ and the centre's limit κ/(3s). `LeafOutput::planes` (the
    output columns per vector: 1 on Yukawa's real path, 2 otherwise) and `LeafL2p::planes`; complex
    charges' Re q and Im q locals into columns 2v and 2v + 1. The refusal is gone; one column off
    Yukawa is refused. The module docs' "L2P" gains Yukawa's formula, contract, bits and flush.
  - `Densities::l2p_kernel` runs the kernel on Yukawa (its fall-back gone, a kind check as
    `p2m_kernel`'s); the operator's docs: both leaf kernels follow the P2P choice on every kind.
  - `tools/helmholtz/tasks/ch2-1e-runs.sh` and `ch2-1e-tables.py` (on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-1e.md`; record `docs/helmholtz/tasks/CH2.1e.md`.
- Results (Kathleen job 673289 on node-c11b-046, 1 × 40):
  - The FMM: CH2.1b's 114 cases within ε (at most 0.267 ε), the batched leaves' errors 1.0000× the
    reference leaves' in every case; also with complex charges and on the constant density (W1n
    and W3 at 10⁶).
  - L2P per level 0.21–0.28× the reference's (per run 0.23–0.24×), from 14–22 % of an evaluation
    to 3.7–6.5 %; the evaluation with both leaf kernels (CH2.1c and CH2.1e) 0.77–0.89×.
- Tests:
  - `tetraleaf-tables/tests/helmholtz/l2p_yukawa.rs`, against `l2p_yukawa` per target and real
    local, C = 10:
    - f64: p ≤ 45, κ̂ 10⁻⁶–250, N 1–40, one or two planes, one to three vectors, with and without
      gradients; 1.94 of C.
    - f32 against the f64 reference: 0.64, beside the f32 level's own rounding, the harmonics'
      flushed columns and the flushed îₙ, îₙ′ and e (held apart); next to the centre (r² subnormal
      or zero) 0.18.
    - r² underflowing in f64 and the centre: 0.22.
    - Bits: each column the one-plane, one-vector call's; positions and leaves of 1/16/40; with and
      without gradients; accumulation. Refusals: one column off Yukawa, short locals and output.
    - Two mutations (κ dropped from the radial gradient; the centre's limit zero) fail them.
    - `l2p.rs`' `yukawa_is_refused` is removed (`planes: 2` in its literals).
  - Real and complex k: `LeafL2p`'s outputs hashed over 192 calls, `ee41f6d8571cd78e` on the branch
    and on `main`'s kernel.
  - `tetraleaf-exec/tests/helmholtz/densities.rs`: Yukawa's batched L2P within 1e-13 like the other
    paths (the "Yukawa keeps the reference" assert goes); complex vectors two real ones under the
    kernel, bit for bit.
  - `tests/helmholtz_fmm.rs`: `check_leaf_kernel` on Yukawa's three scenarios covers L2P: 1.0000×,
    outputs within 4.1·10⁻¹⁶ on the M6.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace; docs.
  - At opt-level 1, `cargo test` 1,478 and `--workspace` 1,522 passed.
  - The MPI list at 2 and 4 ranks passed (`helmholtz_fmm` 54.5 s and 50.3 s).
  - Opt-level 0 debug runs:
    - tables' `helmholtz` 43 s at load 8 (CH2.1c 42 s);
    - exec's `helmholtz` 122 s at load 7–8 (CH2.1c 120 s);
    - `helmholtz_fmm` 1,044 s at load 3–8 (CH2.1c 953 s at load 2–5; +9.5 %, under the 20 % flag).

  A self-review by a subagent found no blocking defect. Fixed after it: two stale doc comments
  (`SUMS`, `L2pScratch`), the flush's absolute bound stated in the module docs, an f32 case next to
  the centre, the hash comparison and the pending runs in the plan.

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path); locust and the
  M6 timings (the kernel is safe Rust without ISA dispatch; one machine class, as at CH2.1b and
  CH2.1c).
- Decisions: none; no questions for sign-off.
- Laplace: not touched (`tetraleaf-tables`' Helmholtz `leaf` module, `tetraleaf-exec`'s Helmholtz
  densities, operator docs and tests, one literal in `helmholtz_leaf`).
- Follow-ups: none new. Next on the list: CH2.2 (per-level tables with per-level cache keys).

## 2026-11-28: CH2.2a The RCR tables per level in a store
- Done:
  - CH2.2 split into CH2.2a (this) and CH2.2b (the M2L families in the store) by the size rule.
  - `tetraleaf_tables::helmholtz::store`: `TableStore` (a byte cap, LRU by build, ties in key order),
    each part of a `HelmholtzTables` build keyed by its inputs (translations by the child's k̂ as bits
    and the two degrees, M2L coaxial tables by k̂_l, q_l and |d|², y-blocks by degree and polar key);
    `HelmholtzTables::{build_in, set_m2l_blocks_in, build_report, level_bytes}`, `TableBuild` and
    `LevelBuild` (per level parts built and reused, thread-seconds, bytes); the levels hold parts by
    `Arc`.
  - `HelmholtzOperator::{with_table_store, with_table_store_option, table_store, table_build}`,
    `HelmholtzFmmBuilder::table_store(TableStores)` (one store per precision), `HelmholtzFmm::table_build`.
  - Harness: `Case::table_store`, `Row::{table_levels, table_store_bytes}`, `--table-store MB`, `--kim`
    as a list, the table "RCR tables by level".
  - `tools/helmholtz/tasks/ch2-2a-runs.sh` (`smoke`, `real`, `rotation`, `yukawa`, `repeat`) and
    `ch2-2a-tables.py` (on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-2a.md`; record `docs/helmholtz/tasks/CH2.2a.md`.
- Results (Kathleen jobs 673293 and 673295 on node-c11b-046, 673294 on node-c11a-012, 1 × 40):
  - Bit for bit: the 16 checksums with a store equal the storeless launches'.
  - An octave on W1 at 10⁶ points reuses every RCR part of levels 3–6. Built per warm octave: 23 of
    246–295 parts at kD 500 and 1000 under the defaults; for Yukawa, 21 of 344.
  - The RCR tables' wall time of a warm octave is 0.88–0.94× the cold one at kD 500–1000 (defaults and
    Rotation), the build 0.96–1.00×: the new level 2 holds 77–80 % of the RCR thread-seconds.
  - The same k again (kD = 1000): the build 0.66× (4.17 s against 6.28 s), the RCR tables 0 s.
  - Yukawa's RCR tables cost about 1 ms at 10⁻⁶ (p = 15 on every level): nothing to save.
  - Memory: 1,842 MB of RCR tables at kD = 1000 (1,319 MB on level 2), the store 1.69 GB after the
    sweep; Yukawa 6.6 MB per FMM.
  - Finding: under the defaults at kD ≥ 500 every level takes all 34 classes on the diagonal form, yet
    its RCR M2L tables are built, never read (most of 2.0 s of a 6.0 s build at kD = 1000).
- Tests:
  - `tetraleaf-tables/tests/helmholtz/store.rs` (10): cold and warm against `build_by` through every
    application (`to_bits`; real, complex, Yukawa, f32; `Serial` and 3 threads), the octave, another
    k and another degree at one store (raised M2L degrees too), blocks shared by degree,
    `set_m2l_blocks_in`, the cap (0, LRU across builds, below one build, the same on every run), two
    threads sharing a store. A key without k̂ fails 5 tests, one without the M2L degree fails 1.
  - `tetraleaf-exec/tests/helmholtz/build.rs`: the operator with a store (Rotation, Auto at 10⁻⁶,
    Yukawa; cold, warm, k doubled), pair bodies bit for bit; `TableStores` per precision.
  - `tests/helmholtz_fmm.rs`, `check_table_store`: the sphere and Yukawa's clusters, the defaults and
    Rotation cold and warm (2 threads) and Rotation at k doubled, each the storeless output bit for
    bit, levels ≥ 3 reused on every rank.
  - `tetraleaf-validate/tests/helmholtz_accuracy.rs`, `check_table_store`: W1 at 3,000 points, kD 15
    then 30.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace; docs.
  - At opt-level 1, `cargo test` 1,487 and `--workspace` 1,534 passed (before the self-review's
    commit, which adds tests only; those passed apart).
  - The MPI list at 2 and 4 ranks passed (`helmholtz_fmm` 72.5 s and 108.5 s); `helmholtz_fmm` at one
    rank 54 s (CH2.1e 58 s).

  A self-review by a subagent found no blocking defect. Fixed after it: tests of the M2L key's degree
  and raised M2L degrees, a cap below one build and `TableStores` with an f32 operator; a doc comment
  moved back; the harness's store caveat; the tables script.

  Not run:
  - The opt-level 0 debug timings: the M6 was at load 21–25 with another project's tests. The tables'
    `helmholtz` took 41.9 s before the last three store tests (CH2.1e 43 s).
  - `cargo deny`: no manifest change.
  - Laplace's benchmarks: no Laplace path.
  - locust and the M6 timings.
- Decisions: questions 1 and 2 of #277 signed off 2026-11-28 (the user: "Q1 and Q2 as
  recommended"); the proposal's §6.3 and §7 amended, with an Appendix A line:
  1. The on-disk store of §6.3: recommended none for now, §6.3 amended to the in-memory store;
     alternative a CH2.2c.
  2. The RCR M2L tables the diagonal form never reads: recommended an Also on CH2.2b (written on the
     branch); alternative a task in H4 off the list.
- Laplace: not touched (`tetraleaf-tables`' Helmholtz module, the Helmholtz operator and builder,
  the harness; Laplace's `TableCache` unchanged).
- Follow-ups: CH2.2b (its line gains the Also of question 2); no CH2.2c (question 1).

## 2026-11-28: CH2.2b1 The RCR M2L tables only where an RCR pair reads them
- Done:
  - CH2.2b split into CH2.2b1 (this), CH2.2b2 (the diagonal form's tables in the store) and CH2.2b3
    (Dense, Classes, Batched and the exponential M2L in the store, and the sweep) by the size rule.
  - `HelmholtzOperator::select_tables` chooses every level's M2L, the diagonal form's classes
    included, before the RCR tables, and builds RCR's M2L coaxial tables and stored M2L y-blocks only
    on the levels with an RCR pair (`TableChoice::{m2l_levels, block_levels}`): never on a level of
    the waves, Batched, Dense or Classes, nor on one the diagonal form takes whole (the Also of
    #277's question 2).
  - The doc-hidden hooks `HelmholtzOperator::with_m2l_tables_everywhere` and
    `HelmholtzFmmBuilder::m2l_tables_everywhere`: the tables before, the tests' trusted path.
  - `tools/helmholtz/tasks/ch2-2b1-runs.sh` (`smoke`, `w1`, `w3`; `main`'s binary from `MAIN`, each case
    main, branch, branch, main) and `ch2-2b1-tables.py` (on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-2b1.md`; record `docs/helmholtz/tasks/CH2.2b1.md`;
    PR #278.
- Results (Kathleen jobs 673308 on node-c11a-058 and 673310 on node-c11b-037, 1 × 40):
  - Bit for bit: every case's four checksums agree (`main` 63a7a4f and the branch).
  - W1 at 10⁶ points under the defaults: every level from 2 takes all 34 classes at kD ≥ 500, so no
    level builds RCR M2L tables; the RCR tables 0.24–0.26× at kD 250–1000 (1.933 → 0.455 s at
    kD = 1000), the build 0.98×, 0.91× and 0.76× (5.61 → 4.25 s at kD = 1000); the RCR tables'
    memory 1,842 → 363 MB at kD = 1000.
  - W3 at 10⁶ points, kD = 500: the RCR tables 0.27×, the build 0.95×, 395 → 64 MB.
  - What remains of the RCR tables is the translations; the diagonal form's tables (1.7–1.8 s at
    kD = 1000) are now the build's largest table part.
  - W3 at its default N (5·10⁸ points at kD = 500) overflows the redistribution's i32 counts after a
    1,010 s oracle (exit 0); the runs use CH4.3b2c's 10⁶ points.
- Tests:
  - `tetraleaf-exec/tests/helmholtz/build.rs`, `the_rcr_m2l_tables_are_built_where_read`: Rotation,
    Auto at 10⁻⁶ and 5·10⁻⁸, PlaneWave, Batched, Dense, Classes and the form at 10⁻¹⁰ (levels taken
    whole and in part): M2L tables and blocks exactly on the levels with an RCR pair, every level from
    2 with the hook, every pair body bit for bit the hook's, fewer bytes. The old choice fails it.
  - `tests/helmholtz_fmm.rs`, `check_m2l_tables` (in `check_diagonal`: the rule under Rotation and
    Auto, the form at 0.1 under Rotation with levels taken whole): the levels on every rank, the
    output bit for bit the hook's; the whole-level run at 2 threads and against the one-rank FMM.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also on stable); docs.
  - At opt-level 1, `cargo test` 1,491 and `--workspace` 1,535 passed.
  - The MPI list at 2 and 4 ranks passed (`helmholtz_fmm` 54.2 s and 51.1 s); after the
    self-review's commit `helmholtz_fmm` at 1, 2 and 4 ranks 56.9, 54.3 and 51.5 s.
  - Opt-level 0 debug runs: exec's `helmholtz` 122 s at load 4–6 (CH2.1e 122 s); `helmholtz_fmm`
    985 s at load 3–6 (CH2.1e 1,044 s).

  A self-review by a subagent found no blocking defect. Fixed after it: the whole-level FMM run at 2
  threads and against the one-rank FMM, the plan's settings of `check_m2l_tables`, the three M2L
  dispatches named in the docs, doc pointers, the tables script on a failed launch.

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path); locust and the
  M6 timings.
- Decisions: none; no questions for sign-off.
- Laplace: not touched (the Helmholtz operator's table choice, its builder hook, Helmholtz tests).
- Follow-ups: CH2.2b2 and CH2.2b3 (their roadmap lines, from the split).

## 2026-11-28: CH2.2b2 The diagonal form's tables per level in the store
- Done:
  - `tetraleaf_tables::helmholtz::store`: keys `PartKey::Transfer` (k̂ as bits, p, the class, the
    transfer build) and `PartKey::Conversions` (p, the power scale's bits), after CH2.2a's keys; the
    cap counts each part's bytes (`Stored::bytes`).
  - `DiagonalM2l` holds each class by `Arc`; `DiagonalM2l::build_in` computes only the classes the
    store lacks (the interpolated build's angle tables too) and `build_report` (a `LevelBuild`) is
    filled by `build_by` as well; `Conversions::build_in(p, s, store)` returns the tables by `Arc`.
  - `tetraleaf-exec`: `diagonal::select` builds both in the operator's store; `DiagonalLevel` holds
    the conversions by `Arc` and its report; `HelmholtzOperator::diagonal_table_build`,
    `HelmholtzFmm::diagonal_table_build`; `diagonal_bytes` counts shared conversions once.
  - Docs of the harness's `--table-store` and `Case::table_store` (they hold the diagonal parts too);
    no harness code.
  - Record `docs/helmholtz/tasks/CH2.2b2.md`; no report (no machine run); PR #279.
- Tests:
  - `tetraleaf-tables/tests/helmholtz/diagonal_store.rs` (6): cold and warm against `build_by` (every
    class's and offset's samples by `to_bits`, both builds, real and damped k̂, f64 and f32, `Serial`
    and `Threads`), samples shared by `Arc`, a superset building only the new classes, every input in
    the key (a key without the build fails it), the conversions bit for bit and shared (f64, f32),
    the cap of 0, RCR and diagonal parts in one store.
  - `tetraleaf-exec/tests/helmholtz/build.rs`, `the_operator_builds_its_diagonal_tables_in_a_store`:
    Rotation with the form at 10⁻¹⁰ (levels whole and in part), both builds, cold, warm and at k
    doubled, every pair body bit for bit, the reports per level, every diagonal level from 3 reused.
  - `tests/helmholtz_fmm.rs`, `check_diagonal_store` (in `check_diagonal`, Rotation with the rule,
    both builds, two scenarios): cold at 1 thread and warm at 2 the storeless output bit for bit, the
    parts on every rank, k doubled the storeless output at 2k with levels 3 and 4 reused whole.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also on stable 1.100: one range loop fixed); docs.
  - At opt-level 1, `cargo test` 1,498 and `--workspace` 1,542 passed (before and after the
    self-review's commit).
  - The MPI list at 2 and 4 ranks passed (`helmholtz_fmm` 56.9 s and 53.6 s; 63 s at one rank,
    CH2.2b1 55–57 s).
  - Opt-level 0 debug runs: tables' `helmholtz` 43.3 s (CH2.2a 41.9 s), exec's `helmholtz` 124.8 s
    (CH2.2b1 122 s), `helmholtz_fmm` 1,063 s at load 3.5–6 (CH2.2b1 985 s, +8 %).

  A self-review by a subagent found no blocking defect; its fixes are in the record.

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path); locust,
  Kathleen and the M6 timings (CH2.2b3's sweep).
- Decisions: none; no questions for sign-off.
- Laplace: not touched (`tetraleaf-tables`' Helmholtz store and diagonal tables, the Helmholtz
  operator and FMM, the harness's docs).
- Follow-ups: CH2.2b3 (its line gains an Also: the diagonal parts in the harness and under the
  store's cap).

## 2026-11-29: CH2.2b3a Dense, Classes, Batched and the exponential M2L in the store
- Done:
  - CH2.2b3 split into CH2.2b3a (this) and CH2.2b3b (the harness's table reports and the sweep on
    Kathleen) by the size rule.
  - `tetraleaf_tables::helmholtz::store`: keys `PartKey::Matrices` (a `MatrixFamily`, k̂_l as bits,
    p_l), `PartKey::Transforms` (the degree) and `PartKey::Waves` (k̂_l as bits, p, the `Precision`,
    the reach's bits), after CH2.2b2's keys.
  - `DenseM2l`, `BatchedM2l` and `ClassM2l::build_in`: each chosen level's values from the store or
    built from the f64 RCR M2L tables of the missing levels alone (`dense::level_parts`, shared);
    Classes' transforms by degree, in the same LRU build; `PlaneWaveM2l::build_with_reach_in`, each
    `MergeLevel` from the store or built alone (`build_levels` times its parts per level). Each
    family holds its levels by `Arc` and has `build_report` (a `TableBuild`), filled by `build_on`
    too; `PlaneWaveM2l`'s `Debug` leaves the report out, so its text is as before.
  - `tetraleaf-exec`: `select_tables` builds the four families in the operator's store;
    `HelmholtzOperator::{matrix_table_build, plane_wave_table_build}` and the same on `HelmholtzFmm`.
  - Record `docs/helmholtz/tasks/CH2.2b3a.md`; no report (no machine run); PR #280.
- Tests:
  - `tetraleaf-tables/tests/helmholtz/m2l_store.rs` (4): each family cold (the reversed three-thread
    map) and warm against `build_on` bit for bit (`to_bits`; real, damped and Yukawa k̂, f64 and f32;
    the waves by `Debug` text), the reports, the octave (every level from 3 reused), every input in
    the keys (k̂ by one bit, Im k̂, the degree, the family, the precision, the reach; transforms shared
    by degree), the cap of 0 for every family, all families in one store with its bytes. A key
    without the family fails two of them.
  - `tetraleaf-exec/tests/helmholtz/build.rs`, `the_operator_builds_its_m2l_tables_in_a_store`:
    Dense, Classes, Batched, PlaneWave, Auto at 10⁻⁶ and Dense on Yukawa, cold, warm and at k
    doubled: every pair body bit for bit the storeless operator's, the reports, the family levels
    from 3 reused at 2k.
  - `tests/helmholtz_fmm.rs`, `check_m2l_store` (the sphere at kD = 30, Batched and PlaneWave):
    cold at 1 thread and warm at 2 the storeless output bit for bit, the parts on every rank; at k
    doubled the storeless output at 2k, levels 3 and 4 reused whole, at 1, 2 and 4 ranks.
- Checks: `/verify` on the M6, at load 9–20 (another project's jobs).
  - fmt; Clippy default, examples, workspace (also on stable 1.100: two range loops fixed); docs.
  - At opt-level 1, `cargo test` 1,503 and `--workspace` 1,547 passed (before the self-review's
    commit, which changes the Classes build's LRU number and adds a test; the tables' store tests
    and the MPI list passed after it).
  - The MPI list at 2 and 4 ranks passed (`helmholtz_fmm` 147.6 s and 66.6 s at load 15–20;
    CH2.2b2 56.9 and 53.6 s quiet); after the last commit (the FMM check under Batched in place of
    Dense) `helmholtz_fmm` again at 2 and 4 ranks, 121.3 and 98.8 s at load 10–15, and at one rank
    88.3 s at load 11 (CH2.2b2 63 s at load 5).
  - Opt-level 0 debug runs: tables' `helmholtz` 45.4 s at load 10–18 (CH2.2b2 43.3 s), exec's
    `helmholtz` 132 s at load 9–17 (CH2.2b2 124.8 s); `helmholtz_fmm` 1,426 s at load 6–14 with
    Dense in the FMM check and 1,717 s at load 9–15 without it (CH2.2b2 1,063 s at load 3.5–6): over
    the 20 % `/verify` flags, but the load's noise exceeds the check's cost, so neither figure says
    what the check adds; a quiet re-time is open.

  A self-review by a subagent found no blocking defect. Fixed after it: one LRU build per
  `ClassM2l::build_in` (the matrices and the transforms began two), the waves and Classes under a
  cap of 0, the reports' docs (`TableBuild`, `LevelBuild::bytes`), the plan's FMM check as built
  (Batched in place of the defaults, which `check_table_store` and the operator test's Auto cover).

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path: only
  `tetraleaf-tables`' Helmholtz modules); locust, Kathleen and the M6 timings (CH2.2b3b's sweep).
- Decisions: none; no questions for sign-off.
- Laplace: not touched (`tetraleaf-tables`' `helmholtz` modules, the Helmholtz operator and FMM,
  Helmholtz tests).
- Follow-ups: CH2.2b3b (its roadmap line, from the split; its Also now names the matrices' and the
  waves' parts beside the diagonal form's).

## 2026-11-29: CH2.2b3b The harness's table reports and the sweep
- Done:
  - `tetraleaf_validate::helmholtz_accuracy::{TableFamily, FamilyTables}`, `Row::family_tables`: the
    waves', the matrices' and the diagonal form's builds per level (`HelmholtzFmm::{plane_wave_,
    matrix_, diagonal_}table_build`), reduced over the ranks as `Row::table_levels`, with the store's
    bytes after each family's build; the example's table "M2L tables by level" and the docs of
    `--table-store` (every family against the cap, the store's builds in order).
  - `tools/helmholtz/tasks/ch2-2b3b-runs.sh` (`smoke`, `real`, `repeat`, `families`, `capped`) and
    `ch2-2b3b-tables.py` (on `common.py`: `sweep`, `levels`, `families`, `capped`).
  - With it CH2.2b3, CH2.2b and CH2.2 are done (ticked).
  - Report `tetraleaf-validate/results/helmholtz-ch2-2b3b.md`; record `docs/helmholtz/tasks/CH2.2b3b.md`;
    PR #281.
- Results (Kathleen jobs 677476 on node-c11b-048, 677477 on node-c11a-095, 677481 on node-c11b-032,
  1 × 40):
  - W1 at 10⁶ points, kD 62.5–1000, under the defaults: every warm kD takes levels 3–6 from the store
    (35 diagonal parts per level, the RCR translations) and builds the new level 2; the tables
    0.67–0.81× cold at kD 125–1000, the build 0.90–0.95× at 250–1000; level 2's diagonal parts 70 % of
    the cold tables' thread-seconds at kD = 1000. The defaults build waves at kD = 62.5 only and no
    matrices on W1.
  - The same k again: all 199 parts from the store, the tables 0.11× (0.29 s left in the diagonal
    step outside its parts, not timed apart), the build 0.48×.
  - Dense, Classes, Batched and PlaneWave named: each family's levels from 3 reused across the octave;
    levels the dense budget newly admits built cold.
  - Checksums: all 40 runs with a store equal their storeless launches'; errors within ε.
  - A store capped at 256 MiB supplies no part to kD = 1000 (tables 2.73 s against 2.63 s cold): each
    `build_in` call is one LRU build and the diagonal form makes two per level, coarse first, so level
    2's insert evicts levels 3–6's and the RCR tables' parts before their calls read them. At 512 and
    1,024 MiB the reuse is the uncapped store's.
- Tests: `tetraleaf-validate/tests/helmholtz_accuracy.rs`, `check_family_tables` (W1 at 3,000 points,
  10⁻⁴, Batched within 128 MiB, PlaneWave and Rotation with the form, kD = 15, 30, 30 sharing a store): the three
  families on every level in the build's order, parts exactly on the levels each family's M2L runs on,
  the storeless parts and bytes, the octave (built 0 and some reused from level 3), the same k from the
  store, the store's bytes growing in the build's order, the storeless checksums and errors. It fails
  with the matrices' row reading the diagonal form's report (checked by hand, restored).
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also on stable 1.100; the new test's
    complex type replaced by tuples); docs.
  - At opt-level 1, `cargo test` 1,503 and `--workspace` 1,547 passed; after the self-review's and the
    debug time's commits `tests/helmholtz_accuracy.rs` again (22.0 s).
  - Opt-level 0 debug run of `tests/helmholtz_accuracy.rs`: `main` 337 s at load 2–4.5; the branch 444 s
    at load 2–5 (+32 %), then, with one oracle per kD, the repeat's storeless run reused and Batched
    within 128 MiB, 385 s at load about 2 (+14 %; CH4.4a's 437.8 s at load 19–24).
  - `ch2-2b3b-tables.py selftest`, `common.py selftest`; `shellcheck` on the runs script.

  A self-review by a subagent found the first statement of the capped store's cause wrong (a single
  `build_in` reads its hits before it evicts; the loss is between the operator's builds), and with it
  the remedy's crates; corrected. Fixed after it too: the units (MiB and MB), the error range, 70 %
  cold over cold, the reproduction lines, the `--table-store` docs, the test's store bytes and octave.

  Not run: the MPI list (no change to `tetraleaf-exec`, `-plan` or `-octree`; the harness's test is not
  in it); `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path); locust and the M6
  timings.
- Decisions: question 1 of the PR (CH2.2c's place), signed off 2026-11-29: "Q1 as recommended"
  (CH2.2c on the priority list in item 15, before CH2.3).
- Laplace: not touched (the Helmholtz harness, its test and scripts).
- Follow-ups: CH2.2c One store build per operator (its roadmap line; item 15, before CH2.3).

## 2026-11-29: CH2.2c One store build per operator
- Done:
  - `tetraleaf_tables::helmholtz::store`: `TableStore::begin_build` returns a `StoreBuild` guard.
    While one is open, every `build_in` in the store takes the open build's number in the LRU order
    and evicts nothing; the outermost guard's drop evicts down to the cap. Guards nest, and a build
    on any thread joins an open one. Without a guard each `build_in` is its own build, as before.
  - `ClassM2l::build_in` holds a store build over its matrices and transforms, a finding of the
    self-review: the matrices' insert could evict the transforms before their lookup.
  - `tetraleaf-exec`: `select_tables` holds one store build over the waves', the matrices', the
    diagonal form's (level by level, coarse first) and the RCR tables' builds.
    `HelmholtzOperator::table_store_bytes` and `HelmholtzFmm::table_store_bytes` give the store after
    it. The reports' `store_bytes` are inside the build, before its eviction (documented).
  - `tetraleaf-validate`: `Row::table_store_bytes` now comes from `HelmholtzFmm::table_store_bytes`,
    the largest rank's. The RCR table's "store MB" is the store after the run, with its eviction.
  - Report `tetraleaf-validate/results/helmholtz-ch2-2c.md`; record `docs/helmholtz/tasks/CH2.2c.md`;
    PR #282.
- Results (Kathleen job 677498 on node-c11a-023, 1 × 40; `ch2-2b3b-runs.sh real capped`, W1 at 10⁶
  points, kD 62.5–1000, the defaults):
  - The store capped at 256 MiB builds and reuses at every kD what the uncapped store does. At
    kD = 1000 that is 43 built and 156 reused, against CH2.2b3b's 197 and 2 at the same cap.
  - Checksums equal the cold launch's at every kD.
  - The store after each kD is within the cap: 263.9 MB of 268.4 MB at kD = 1000. Inside that
    operator's build it reached 543 MB, every part held by the tables anyway.
  - Rank 0's peak resident is 8,008 MB capped against 8,006 MB uncapped.
  - Tables (reported only): 2.22 s capped, 2.22 s uncapped, 2.62 s cold. The uncapped sweep equals
    CH2.2b3b's.
- Tests:
  - `tetraleaf-tables/tests/helmholtz/store_build.rs` (3 tests):
    - The octave in small: per level the diagonal classes and conversions, coarse first, then the
      RCR tables, in a store capped at the operator at k̂₀ but below the operator at 2k̂₀. With each
      call its own build, level 3's parts are lost. With one store build the reuse is the unbounded
      store's and the store fits its cap after it. Bits are `build_by`'s.
    - Nested guards; a cap of 0 shared within a build and empty after it; the parts kept the same on
      every run, and the next build builds only the dropped ones.
    - The Classes transforms are not evicted by their own matrices.

    The first two fail with the guard disabled, the third without its fix.
  - `tetraleaf-exec/tests/helmholtz/build.rs`, `a_capped_store_keeps_the_octave`:
    - Rotation with the form at 10⁻¹⁰, k = 30 then 60.
    - At k doubled, under the bytes of the operator at k, every family's parts per level are the
      unbounded store's, and the store is within its cap after.
    - Warm under half the bytes, it builds exactly the parts the store dropped.
    - Pair bodies are bit for bit the storeless operator's.
    - With `select_tables`' store build left out it fails, every level from 3 rebuilt (checked by
      hand, restored).
  - `tetraleaf-validate/tests/helmholtz_accuracy.rs`, `check_family_tables`: `table_store_bytes` at
    least this rank's store after the run.
- Checks: `/verify` on the M6, at load 6–21 (other jobs).
  - fmt; Clippy default, examples, workspace (also on stable 1.100); docs.
  - At opt-level 1, `cargo test` 1,506 and `--workspace` 1,551 passed. After the self-review's
    commit, `-p tetraleaf-tables -p tetraleaf-exec` passed again (559 tests).
  - The MPI list passed at 2 and 4 ranks (`helmholtz_fmm` 100.1 s and 144.3 s, loaded).
  - Opt-level 0 debug runs: tables' `helmholtz` 63.7 s at load 18–19 (CH2.2b3a 45.4 s at load
    10–18); exec's `helmholtz` 184.7 s at load 18–21 (CH2.2b3a 132 s at load 9–17). Both are over the
    20 % `/verify` flags, but the new tests take 4.1 s and 3.4 s alone, so the rest is the load. Not
    measured quiet.

  A self-review by a subagent found no blocking defect. Fixed after it: the Classes build's store
  build, the reports' `store_bytes` docs, the plan's test file and wording.

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path: only
  `tetraleaf-tables`' Helmholtz store and table modules); locust and the M6 timings.
- Decisions: none; no questions for sign-off.
- Laplace: not touched (`tetraleaf-tables`' Helmholtz store and `build_in`s, the Helmholtz operator
  and FMM, the Helmholtz harness).
- Follow-ups: none. CH2.3 is next on the list, then CH2.1d.

## 2026-11-29: CH2.3a The pruning rule and its level calls
- Done:
  - CH2.3 split into CH2.3a (this), CH2.3b (the f64 range of RCR's translations refused, review
    2026-11-19 M13), CH2.3c (θ_D on Kathleen and pruning by default, with G3 and the constant
    density) and CH2.3d (the degrees on Yukawa's worst cases, with the H4 gate's checks and CH2.1c's
    ∇φ miss) by the size rule; the priority list's item 15 names them.
  - `tetraleaf_exec::helmholtz::pruning`: `Pruning` (`Off`, the default; `Threshold(θ_D)`, finite
    and positive) and `pruned_levels`: levels 0..n with e^{−κ (w_l − w_leaf)} w_leaf / w_l ≤ θ_D ε,
    w_leaf the width of the coarsest level holding an occupied leaf (the conservative reading of
    proposal §5.5's "a leaf width": no pruned level holds an occupied leaf), Yukawa only.
  - `HelmholtzFmmBuilder::pruning` (with a tolerance; `HelmholtzFmmError::Pruning`), the coarsest
    occupied leaf level agreed by one all-reduce min on every rank, `HelmholtzFmm::{pruning,
    pruned_levels}` and the doc-hidden `expansions`.
  - `HelmholtzOperator::{with_pruned_levels, pruned_levels}`: on a pruned level the M2L, P2L, M2P,
    P2M and L2P level calls return before the clock, and so do the M2M into it and the L2L out of
    it; the pair bodies skip the same pairs; no RCR M2L table or block and no Dense, Classes or
    Batched level there. The plan and the exchanges are unchanged.
  - Record `docs/helmholtz/tasks/CH2.3a.md`; no report (no machine run); PR #283.
- Tests:
  - `tetraleaf-exec/tests/helmholtz/pruning.rs` (6): the rule by hand, monotone in κ and θ_D ε,
    exactly the levels within the bound and never the leaves' own; real and complex k prune
    nothing; the refused thresholds; the pair bodies (M2L, M2M, L2L and the leaves' P2M, L2P, P2L,
    M2P) add nothing on a pruned level and give the unpruned operator's bits elsewhere, no M2L table
    there under Rotation and Dense. Both operator tests fail with the skips disabled (by hand).
  - `tests/helmholtz_fmm.rs`, `check_pruning` on three Yukawa scenarios at θ_D = 1, levels 0–2
    pruned: the cube at κD = 300, 10⁻⁶; at κD = 100, 10⁻³ with separate targets (the outputs
    7.4·10⁻¹⁰ apart, errors 2.83·10⁻⁷ either way); the cube with a dense blob, whose blob's rank
    holds only deeper leaves (its own coarsest level differs from the agreed one at 2 and 4 ranks,
    asserted). The rule's levels from the agreed leaf level, the same on every rank; zero multipoles
    and locals on pruned levels (nonzero without pruning) and no level call timed there; the direct
    sum; 2 threads, the pair calls and the one-rank FMM bit for bit; `Off` and θ_D = 10⁻²⁰⁰ the
    setting off's bits. `check_no_pruning`: real and complex k with θ_D = 10¹⁰ unchanged bit for
    bit. `check_errors`: θ_D of 0, −1, NaN and ∞ refused on every rank.
- Checks: `/verify` on the M6, at load 3–8.
  - fmt; Clippy default, examples, workspace (also on stable 1.100); docs.
  - At opt-level 1, `cargo test` 1,513 and `--workspace` 1,557 passed (before the self-review's
    commit); after it `-p tetraleaf-exec -p tetraleaf-validate` passed (314 tests).
  - The MPI list passed at 2 and 4 ranks (`helmholtz_fmm` 67.8 s and 67.1 s), and after the
    self-review's commit `helmholtz_fmm` at 1, 2 and 4 ranks (84.4, 81.0 and 75.6 s; the blob
    scenario about 11 s of it).
  - Opt-level 0 debug runs: exec's `helmholtz` 130.9 s at load 3–4.5 (CH2.2c 184.7 s at load
    18–21); `helmholtz_fmm` 1,427 s at load 5–8.4, of
    which the three pruning scenarios 106 s (22, 27 and 57 s, the blob's the largest) and the real
    and complex k checks at most 15 s, about 9 %; before the blob 1,348 s at load 1.6–4.5. `main` not
    re-timed (CH2.2b3a 1,426–1,717 s at load 6–15); the executable is far over the crate's one-minute
    budget, as before.

  A self-review by a subagent found no code defect and two test gaps: the agreement over the ranks
  went untested (every rank's coarsest leaf lay on level 3; the blob scenario replaced the clusters
  the plan named), and the leaves' four skips had no test. Fixed after it too: the pruned levels
  agreed before any rank asserts, Auto's Batched levels and the RCR buffer leave pruned levels out,
  the operator docs' wording, the crate `CLAUDE.md` paragraph.

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path: only
  `tetraleaf-exec`'s Helmholtz modules); locust, Kathleen and the M6 timings (CH2.3c's).
- Decisions: none; no questions for sign-off.
- Laplace: not touched (`tetraleaf-exec`'s `helmholtz` modules and Helmholtz tests).
- Follow-ups: CH2.3b, CH2.3c, CH2.3d (their roadmap lines, from the split); CH2.3c's Also now names
  the pruned levels' M2M and L2L tables, still built, beside the exchanges.

## 2026-11-29: CH2.3b The f64 range of RCR's translations refused
- Done:
  - `tetraleaf_math::coaxial::m2l_in_range`: whether `CoaxialTable::m2l` builds within range, by
    the recursion's own `recursion::try_build` (which `build` wraps), keeping nothing. The
    recursion's builders now also panic on a non-finite (S|R) entry, not only on the start column.
  - `tetraleaf_tables::helmholtz::range`: `translations_in_range` (M2M's and L2L's factor
    (s_c/s_P)ⁿ s_P^{n−n′} at its largest entry (0, q_l), s_P^{−q_l}, by the build's `power_ratio`),
    `m2l_in_range` (the 15 distances, the build's arguments), `translation_limit`, `m2l_limit`,
    `RangeError`, `RangeLimit` and `check`.
  - `tetraleaf-exec`:
    - `Kernel::level_degrees` is moved out of `select_tables` with the same values.
    - `HelmholtzOperator::check_range` checks the translations of every level pair, and the M2L
      of every level from 2 that is neither pruned nor carrying waves.
    - `OperatorError::Range`. `with_block_budget` returns it before any table is built,
      `select_tables` panics on it, and the builder refuses before `build_tables` with one
      all-reduce (max), so every rank refuses.
  - Record `docs/helmholtz/tasks/CH2.3b.md`; no report (no machine run); PR #284.
- Results (tests, debug, the M6):
  - **The translations.** q_l log₁₀(1/s_P) ≲ 308, the limit within 1.5 of 308.25/log₁₀(1/s_P):
    q* = 51 at s_P = 10⁻⁶ (Yukawa, real), 25 at 10⁻¹² and 34 at 10⁻⁹ (complex). There is no limit
    at s_P = 1.
  - **The M2L.** At the nearest V offset (t = 4) with s < 1, p_src + p_tgt ≤ 173–175; at the
    farthest (t = 2√27), 212–216. With s = 1 and under damping the limits lie further: κ̂ = 1
    196/244, κ̂ = 10 356/490, k̂ = 10 369/531, k̂ = 5 + i 297/404. A level's limit is set by its
    nearest offset: q* = 87 at k̂₂ = 0.01i and 0.3, and 128 at 3 + 0.5i.
  - **What happened before CH2.3b.** Past either limit a build panicked partway through, not with
    NaN: `Shift::new` has asserted every coefficient finite since CH3.1a. The start column alone
    was not the whole M2L limit: the order-0 column the recursions start from, √(2l + 1) times
    the start value, overflowed where the start column did not, and reached the stored entries
    unchecked (entry (0, 107, 106) = −∞ at t = 2√27).
  - **CH2.1b's matrix.** κD 10⁻²–10³ at the plateau's degrees 7, 15 and 24 on levels 2–16 is in
    range (at most 24 × 6.6 ≈ 158 against 308 for the factor).
  - **f32 (found here, CH7.1's).** f32 tables, the f64 tables rounded with no check after the
    rounding, overflow silently from M2L degree 18 on level 2. An assert after the rounding failed
    `plane_wave::auto_waves_by_the_machine_class_and_the_damping`, an f32 operator at degree 22
    that is never applied, so it was withdrawn.
- Tests:
  - `tetraleaf-math` `tests/coaxial/range.rs` (3): seven values of k at two distances; at the limit
    the table builds with every entry finite, one above it `m2l` panics; the projection has no
    start column; the refusal.
  - `tetraleaf-tables` `tests/helmholtz/range.rs` (4): each limit at q* (builds and applies finite)
    and at q* + 1 (the build panics); `check`'s first level and its masks; CH2.1b's matrix on 17
    levels.
  - `tetraleaf-exec` `tests/helmholtz/range.rs` (5): `OperatorError::Range` for each limit, naming
    the level and q*, and the build at q*; the finest level has no translations to check; pruned
    levels and levels with waves leave the M2L check; a setter that rebuilds past the range
    panics.
  - `tests/helmholtz_fmm.rs` `check_errors`: on level 2, each limit is refused on every rank
    (`HelmholtzFmmError::Operator(OperatorError::Range)`), and the largest degree in range builds.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also on stable 1.100); docs (`-D warnings`).
  - At opt-level 1, `cargo test` passed 1,529 tests and `--workspace` 1,573 (load 3–19), before the
    self-review's docs-only commit.
  - The MPI list passed at 2 and 4 ranks (`helmholtz_fmm` 73.5 s and 67.9 s); `helmholtz_fmm`
    alone at one rank took 95.0 s.
  - `cargo test -p tetraleaf-math --release -- --ignored` passed (the coaxial tables to p = 371,
    which now also check their entries).
  - Opt-level 0 debug runs at load 7–9.5: `coaxial` 3.9 s; tables' `helmholtz` 47.4 s (CH2.2c 63.7 s
    at load 18–19); exec's `helmholtz` 138.0 s (CH2.3a 130.9 s at load 3–4.5; the new tests about
    7.5 s of it); `helmholtz_fmm` 1,368 s at load 2–9.4 (CH2.3a 1,427 s at load 5–8.4; far over the
    crate's one-minute budget, as before).

  A self-review by a subagent found nothing blocking. Fixed after it: the overflow's mechanism in the
  docs (the order-0 column, not the anti-diagonals' middle), the panic and error docs, the test hook
  `m2l_tables_everywhere` outside the check (documented), line lengths. It confirmed that
  `level_degrees` is the old code moved, that the predicates follow the build's arithmetic, and that
  bisection is valid (a table is a block of a larger degree's).

  Not run: `cargo deny` (no manifest change); Laplace's benchmarks (no Laplace path:
  `tetraleaf-math`'s `coaxial`, `tetraleaf-tables`' `helmholtz::range`, `tetraleaf-exec`'s Helmholtz
  operator and builder); locust and Kathleen (no machine run).
- Decisions: question 1 of #284, the statement of both limits for CONVENTIONS §3.15 "Precision and
  range", signed off 2026-11-29: "Q1 as recommended" (it enters §3.15 with CH7.1's version bump; an
  Also there).
- Laplace: not touched.
- Follow-ups: CH7.1's two new Alsos (the f32 tables' overflow refused; §3.15's statement with its
  version bump). CH2.3c is next on the list.

## 2026-11-30: CH2.3c θ_D calibrated, and pruning by default
- Done:
  - `tetraleaf_exec::helmholtz::DEFAULT_PRUNING_THRESHOLD` = 0.01; `Pruning::default()` is
    `Threshold(DEFAULT_PRUNING_THRESHOLD)` and so is the builder's default: Yukawa with a tolerance
    prunes by default; real and complex k and named degrees prune nothing.
  - The harness: `Case::pruning` (`Case::new` names `Off`, so earlier reports' runs repeat;
    `Case::defaults` takes the library's), `Row::{pruning, pruned_levels, remote_multipoles_by_level}`;
    `--pruning off|default|θ,…` in `helmholtz_accuracy` (the table "Pruning" where pruning is named)
    and in
    `helmholtz_boxes`; `tools/helmholtz/tasks/ch2-3c-runs.sh` and `ch2-3c-tables.py` (on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-3c.md`; record `docs/helmholtz/tasks/CH2.3c.md`.
- Results (Kathleen, jobs 677623, 677625, 677626, 677657, 677658, 677675, 677676, 677681, 677682; 1 × 40 unless named):
  - **θ_D = 0.01, the default**, a factor 10 below 0.1, the largest of the grid 10⁻⁴ … 10 passing all 840 cases of the first grid (W1, W3, W4's sphere,
    Plummer and clusters at 10⁵; W3 at 10⁶; W1 and W3 at 10⁵ with 16 points per leaf and W3 at 10⁶
    with 32; κD 10⁻²–10³; the six ε; constant density and random charges): within ε wherever the off
    run is and each error at most max(1.1 × off, off + 0.1 ε), error by error (at most 1.1× for an
    error above ε with pruning off); worst ratio 1.010×. θ_D = 1 fails three constant-density cases (22× at worst), all
    pruning level 2 at κD = 30, 10⁻³, κ w_leaf of order one, as the plan's coherent estimate
    predicted. The self-review found that θ_D = 0.1 prunes no level with V pairs at κD ≤ 30, and the
    grid skips 30–100, where 0.1 starts pruning level 2 on the deeper trees: the stage `transition`
    (κD 35–80, jobs 677675 and 677676): 0.1 passes all 288 cases, θ_D = 1 fails 15. On W3 at 10⁶'s
    constant density 0.1 adds up to 0.083 ε to an error (6.6× a φ of 0.011 ε at κD = 50, 10⁻⁵), inside
    the rule's 0.1 ε allowance: the coherent far field near κ w_leaf ≈ 1–2, where §5.5's form is least
    conservative. So the default is 0.01 (the user, "Switch to 0.01 as recommended"): it passes the
    same 1,128 cases and 96 box runs (worst ratio 1.57×, at most 0.0043 ε added) and prunes the same
    levels as 0.1 in 1,004 of them.
  - The box measure (384 pruned runs, θ_D 10⁻³–1): the worst box 1.000× the off run's everywhere,
    §9.1's errors at most 1.008×.
  - Time on W1 and W3 at 10⁶ at θ_D = 0.01 (one setting per launch, 677681): build 0.99–1.01×,
    evaluation 0.83–1.02× (gains of 4–17 % on W1 and 4–7 % on W3 at κD 300–1000 and ε ≤ 10⁻⁶), peak
    memory within 2 % (at 0.1, 677657: evaluation 0.91–1.11×). The pruned levels' M2M and L2L tables
    0.006–0.93 MB, kept.
  - 40 ranks on W3 at 10⁶, 10⁻⁶: 8–33 % of the remote multipoles lie on pruned levels (zeros);
    4 × 10 checksums equal 1 × 40, off and pruned.
  - G3: the far chain's loss at κD = 100 is below 10⁻³ ε of the near chain's output, and wherever the
    rule prunes its level its share is within θ_D ε.
  - Found with pruning off (CH2.3d's): W1's constant density misses ε on ∇φ at 10⁵: up to 2.84 ε on
    the tree with 16 points per leaf (κD 30–300), 1.01 ε on the default tree at κD = 30; the worst box
    134 ε at κD = 100, 10⁻⁸.
- Tests:
  - `tetraleaf-exec` `tests/helmholtz/pruning.rs`: the default θ_D; `tests/helmholtz/operator.rs`
    `yukawa_strong_damping_loss_is_pruned` (G3); `tests/helmholtz_fmm.rs`: `default_builder` names
    `Pruning::Off`, `check_yukawa` asserts the default pruning and the levels pruned from the agreed
    leaf level (all-reduced).
  - `tetraleaf-validate` `tests/helmholtz_accuracy.rs` `check_pruning` (W3 at 3,000 points, κD 300,
    10⁻⁶: off prunes nothing, θ_D = 1 prunes 3 levels per the rule, no M2L on them, the remote
    multipoles by level summing to the total, within ε, `Case::defaults` as the library); `check_levels`
    allows the pruned levels' empty M2L.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1, `cargo test --workspace` passed (573 s); the MPI list passed at 2 and 4 ranks
    (`helmholtz_fmm` 74.1 s and 69.6 s). G3's test, changed after that run to the default θ_D,
    passed again alone.
  - Opt-level 0, `helmholtz_fmm` at one rank: 1,364 s at load 2–5.5 (CH2.3b 1,368 s; over the
    crate's one-minute budget, as before).
  - A self-review by a subagent: the transition gap (the stage `transition`), the two tables' pass
    rules disagreeing (now one, `passes`, error by error), the gains' and memory's wording, the box
    measure's weak reach, G3 at the default θ_D: fixed. Left: `check_yukawa` prunes at most 2 levels
    (the harness's `check_pruning` covers an output change); the by-level remote sums are 0 = 0 at
    one rank (the 40-rank run checks them).
  - After the switch to 0.01: the tests that read the default at opt-level 1 (`tetraleaf-exec`'s
    `helmholtz` pruning and G3 tests, `helmholtz_fmm` at one rank 103 s, `tetraleaf-validate`'s
    `helmholtz_accuracy` 26 s), fmt, Clippy and docs (`-D warnings`) of `tetraleaf-exec`, and the MPI
    list's `helmholtz_fmm` at 2 and 4 ranks (82.4 s, 69.9 s): passed.
  - Nothing pending: 677681 (`time` at 0.01) and 677682 (`ranks` at 0.01) ran (report §4, §5).
- Decisions: #285's questions signed off (the user on #285, 2026-11-30: "Q1-3 as recommended"): 1. θ_D = 0.1, subject to
  the transition on W3 at 10⁶ (passed), then amended (the user on #285, 2026-11-30: "Switch to 0.01 as
  recommended"): θ_D = 0.01; 2. pruning the default on Yukawa with a tolerance; 3. CH2.3e (the
  exchanges' zeros, `tetraleaf-plan`) added off the priority list. Proposal §5.5 amended (Appendix A).
- Laplace: not touched (only `tetraleaf-exec`'s Helmholtz modules, the harness and `tools/helmholtz/`).
- Follow-ups: CH2.3d's new Also (W1's constant-density ∇φ misses); CH2.3e (off the list).
  CH2.3d is next on the list.

## 2026-12-01: CH2.3d1 Yukawa's degrees measured, and a rule
- Done:
  - `tetraleaf_exec::helmholtz::YukawaTerm` (`scale` c, `damping` c₂, `tolerance`) and
    `DegreeRule::yukawa` (`None` in every rule before, so their degrees are unchanged);
    `DegreeRule::degree_for(k, a, a₀, ε)`, which `Degrees::resolve_with` calls with the domain's
    circumradius; `DegreeRule::CH2_3D1` (`CH2_3D1_YUKAWA`: c = 0.5, c₂ = 0.15), opt-in.
  - The pair evidence: `tetraleaf_validate::helmholtz_yukawa_pairs` and its example (S7's chains on
    `tetraleaf_ref`'s Yukawa operators, three scales).
  - The harness: Yukawa level scans in `helmholtz_calibrate` (x = κ a, the `point:` kind `yukawa`,
    `--workload w1:<n>`, `--leaf-size`); `--rule ch2-3d1` in `helmholtz_accuracy` and
    `helmholtz_boxes`; `tools/helmholtz/tasks/ch2-3d1-runs.sh` (`SCAN_ARGS`) and `ch2-3d1-tables.py` (on
    `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-3d1.md`; record `docs/helmholtz/tasks/CH2.3d1.md`.
- Results (pairs on the M6; Kathleen jobs 677775–677776, 677975–677978, 678098–678101, 1 × 40):
  - **The misses follow κ a₀, not κ a.** 1,763 level-scan points (six trees, κD 10⁻²–10³, both
    densities, six ε): random charges need at most +1 over the plateau anywhere; every excess above +2
    is the constant density on W1 with 16-point leaves, levels 5 and 6; at matched κ a it differs by
    κD (κ a ≈ 0.65: −2 on level 2 at κD = 3, +5 on level 6 at κD = 50); level 6 at 10⁻⁶ needs 0, +2,
    +3, +5, +5, +8 at κD 3–300, already +3 at κ a = 0.4. Our reading, not measured directly: under
    damping the constant density's field shrinks by about κ a₀ against a level's contributions (depth
    and κ a₀ not separated: CH2.3d2's refined tree).
  - **The rule**: the plateau at ε min(1, e^{c₂ κ a} / max(1, c κ a₀)); c = 0.5 the least scale
    without a miss of its own, c₂ = 0.15 the most damping relief at it; every point covered but the
    plateau's own two (+1 at 10⁻⁶, random charges, c κ a₀ ≤ 1). A (κ a, ε) table zigzagged and was
    dropped.
  - **Full FMM**: under the rule 164 cases (W1, W3, W4's sphere, Plummer, clusters and cube at 10⁵,
    W1 and W3 with 16-point leaves, W3 at 10⁶, κD 10⁻²–10³; W1 at 10⁶, κD = 100; both densities, six
    ε) within ε, at most 0.306 ε; the default misses the record's five (1.01–2.94 ε), taken to
    0.04–0.19 ε. Build plus evaluation 0.99–1.02× at κD ≤ 3, 1.08–1.22× (geometric means) at κD ≥ 10,
    at most 1.71× (one launch each, indicative; `ch2-3d1-tables.py cost`).
  - **Pairs** (near scale): +0 to +5 over κ a → 0, the most at 10⁻⁸ and κ a ≥ 16, where the FMM's
    level scans lie 9–18 below the rule; the pairs' degrees, about twice the rule's at every κ a, do
    not enter it and the FMM's binds (question 2).
  - The first scan jobs ran W3 with 16-point leaves at an hour a launch (every held level at S7's
    46) and were cancelled after 5 h 24 min; it ran again with the held levels at 36, 4–29 min a
    launch, the hold checked point for point on W1@16 at κD = 30.
- Tests:
  - `tetraleaf-exec` `tests/helmholtz/degree.rs`: `rules_without_a_yukawa_term_are_unchanged`,
    `a_yukawa_term_by_hand`, `ch2_3d1_on_yukawa` (plateau floor and region, monotone in ε, κ a, κ a₀),
    `ch2_3d1_covers_the_measured_yukawa_degrees` (`MEASURED_YUKAWA`, 63 points),
    `ch2_3d1_reads_the_domains_circumradius` (`resolve_with` by hand on two domains). Not built as
    planned: the pair chain against S7's real-k curve, the harness's smoke scan (the plan's As built).
  - `tetraleaf-validate`: `helmholtz_yukawa_pairs`' unit tests (the chains against the direct sum, the
    scales by hand, falling with p); `tests/helmholtz_accuracy.rs` `check_yukawa_rule` (W1 at 3,000
    points, κD = 30, 10⁻⁶, 16-point leaves).
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1, `cargo test` and `cargo test --workspace` passed (551 s); the MPI list passed at 2
    and 4 ranks (`helmholtz_fmm` 71.9 s and 69.7 s).
  - Opt-level 0: `tetraleaf-validate`'s `helmholtz_accuracy` at one rank 456.8 s at load 2–4 (385 s at
    CH2.2b3b, before CH2.3c's `check_pruning`; 26.4 s at opt-level 1); `tetraleaf-exec`'s degree tests
    21 s.
  - A self-review by a subagent: the cost ratios (recomputed by the new `cost` subcommand, a little
    lower), the dropped tests unrecorded, the mechanism stated too strongly, the pairs' role, 9–15
    (9–18), wording: fixed; a `resolve_with` test on Yukawa added. Left for CH2.3d2: depth against κ a₀;
    the plateau's own +1 on W1@16's level 6.
- Decisions: the PR's questions 1–4, signed off 2026-12-01 by the user, "Q1-4 as recommended": the
  rule's form and constants (c = 0.5, c₂ = 0.15; opt-in until CH2.3d2); the FMM binding over the pairs;
  the cost on random charges accepted; proposal §3.5 and §5.5 amended for κ a₀ on Yukawa (Appendix A).
- Laplace: not touched (`tetraleaf-exec`'s `helmholtz::degree`, the harness, `tools/helmholtz/`).
- Follow-ups: CH2.3d2's new Also (a large named domain; the pairs at κ a = 16–32; the cost against the
  plateau). CH2.3d2 is next on the list.

## 2026-12-01: CH2.3d2 Yukawa's degrees on the worst cases, and the default
- Done:
  - The Yukawa term is the default: `DegreeRule::CALIBRATED` carries `CH2_3D2_YUKAWA` (c = 0.5,
    c₂ = 0.10, CH2.3d1's with the damping lowered). `DegreeRule::CH2_3D1` keeps CH2.3d1's term
    (c₂ = 0.15), and `DegreeRule::CH4_8B` is the default before (Yukawa on the plateau). Real and
    complex k are unchanged bit for bit.
  - The harness: `Workload::W2n` (W2's sphere at a fixed n, its cap at r× the density: `w2:<n>`,
    `w2:<n>x<r>`); `Workload::from_name`, replacing the four examples' copies; `--rule ch4-8b`;
    `helmholtz_boxes --yukawa c,c₂`.
  - The scripts: `tools/helmholtz/tasks/ch2-3d2-runs.sh` and `ch2-3d2-tables.py`. `common.py` gained
    `accuracy_worst`, `plateau`, `yukawa_degree` and `yukawa_points`; `ch2-3d1-tables.py` now uses
    them, its tables byte-identical.
  - Report `tetraleaf-validate/results/helmholtz-ch2-3d2.md`; record `docs/helmholtz/tasks/CH2.3d2.md`.
- Results (Kathleen jobs 686235–686506, 1 × 40; the M6 for the level study and the grid):
  - **CH2.3d1's term** was within ε on every case but missed §9.1's box bound once: W1@16, constant,
    κD = 300, 10⁻⁸, 103.5 ε, 92 % of it from level 5 (κ a = 8.1), loosened by the damping side.
    c₂ = 0.125 mended κD = 300 but left 119 ε and 122 ε at κD 400 and 500 (the self-review's gap).
    On a grid over κD 300–1000, c₂ = 0.10 gave at most 86.5 ε; raising c to 0.75 left 122.7 ε.
  - **Under c₂ = 0.10, all within ε and the bound:**
    - W2 at 10⁵ with its cap at 10× and 100× (36 cases, at most 0.304 ε);
    - CH2.3d1's 164 cases rerun (at most 0.306 ε; CH2.1c's W1 at 10⁶ 0.123 ε);
    - the box measure on W1@16, W2, W3 at κD 3–1000 (56 cases, at most 86.5 ε) and on W4 (30, at
      most 8.7 ε);
    - W1 in a domain 4× the points' (at most 2.2 ε).
    The plateau missed ε three times and the bound four times (up to 2,541 ε).
  - **Depth against κ a₀**: W2 with its cap refined 100× (ten levels, 242 scanned points) needs at
    most +4 over the plateau, where W1@16 needed +8 at the same κD. Every point is covered under every
    term, and the 28 above the plateau are `MEASURED_YUKAWA_REFINED`. The plateau's own +1 with random
    charges recurs at 10⁻⁶ on the deepest level, covered by the term.
  - **The pairs' rise at κ a = 16–32**: not in the FMM. Those levels are within ε, and raising them
    changes nothing.
  - **Cost** on random charges (W1, W3 at 10⁶, ABBA in separate launches): 1.16× by geometric mean,
    at most 1.48×; the build unchanged; c₂ = 0.15 gave 1.13× and 1.40×.
- Tests:
  - `tetraleaf-exec` `tests/helmholtz/degree.rs`:
    - `the_default_carries_the_yukawa_term` (by hand, and ≥ `CH2_3D1`);
    - `ch2_3d1_covers_the_measured_yukawa_degrees`, now both rules against both point sets;
    - `ch2_3d1_reads_the_domains_circumradius` (the default's degrees);
    - `rules_without_a_yukawa_term_are_unchanged` (`CH4_8B`).
  - `tests/helmholtz_fmm.rs`: `check_yukawa` holds the default's degrees on the FMM's domain;
    `default_builder` and the store check name `CH4_8B`.
  - `tetraleaf-validate`: `helmholtz_workloads`' `W2n` and `from_name` tests;
    `tests/helmholtz_accuracy.rs` `check_yukawa_rule` (the default, `CH2_3D1`, `CH4_8B`).
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1, `cargo test` and `cargo test --workspace` passed; the MPI list passed at 2 and 4
    ranks (`helmholtz_fmm` 71.7 s and 69.7 s).
  - Opt-level 0: `tetraleaf-validate`'s `helmholtz_accuracy` at one rank 468.7 s at load 2–4.5
    (456.8 s at CH2.3d1).
  - The Python selftests (`common.py`, `ch2-3d1-tables.py`, `ch2-3d2-tables.py`) passed.
  - A self-review by a subagent. Blocking: W4's box measure unrun, now run. Should-fix, all taken: the
    claim that higher degrees cannot lose, now run on CH2.3d1's 164 cases; the c alternative, shown;
    no box run between κD 300 and 500, now run, which found 0.125 short; the coverage test on both
    rules; `MEASURED_YUKAWA_REFINED`; the in-range counts. Nits fixed.
- Decisions: the PR's questions 1–4, signed off 2026-12-01 by the user, "Q1-4 as recommended": c₂ = 0.10
  in the default; the cost on random charges accepted; the plateau's own +1 left; proposal §3.5 and §5.5
  amended to the default with c₂ = 0.10 (Appendix A).
- Follow-ups: none new. CH2.3e (the pruned levels' zeros in the exchanges) stays off the list.
- Laplace: not touched (`tetraleaf-exec`'s `helmholtz::degree` and Helmholtz tests, the harness,
  `tools/helmholtz/`).

## 2026-12-01: CH2.1d1 Yukawa's Batched and Classes M2L
- Done:
  - CH2.1d split into CH2.1d1–d3 by `/next-task`'s size rule (the one-plane tables and level calls;
    the exponential M2L for k = iκ; Auto's rule with runs on Kathleen and locust and its sign-off).
  - `tetraleaf_tables::helmholtz::batched`: Yukawa's tables, Dense's one-plane n × n matrix per offset
    as it lies (`local_planes`, `matrix`, `level_bytes_for`, `select_within_for`; `planes` refuses
    one plane). `helmholtz::classes`: the 16 one-plane class matrices with the same transforms
    (`local_planes`, `level_bytes_for`, `select_for`), `m2l` from one real plane into one. The
    two-plane functions unchanged.
  - `tetraleaf-exec`: the batched block's `local_planes` (one call L += A M per offset), its column
    lists sized by the charge columns (2m on Yukawa with complex charges); `yukawa_serves` refuses
    PlaneWave alone; `select_tables` chooses Classes' and Batched's levels by the one-plane bytes;
    Auto on Yukawa stays Rotation.
  - Record `docs/helmholtz/tasks/CH2.1d1.md`; no report (no machine run).
- Tests:
  - `tetraleaf-tables` `tests/helmholtz/yukawa.rs`: `yukawa_batched_is_dense` (every offset of levels
    2–4 bit for bit Dense's, κ̂₀ 0.01, 2, 40; f32; bytes; selection), `yukawa_classes_match_dense_and_rotation`
    (representatives bit for bit; 316 offsets × two vectors within `BOUND` × the conditioning, at most
    3.4e-15 on the M6), the refusals; `m2l_store.rs` both families on Yukawa (f64, f32; cold on the
    reversed three-thread map, warm, k̂ doubled). The tests of the old refusals removed.
    `print_the_hashes`: every hash `main`'s (real and complex k unchanged).
  - `tetraleaf-exec` `tests/helmholtz/dense.rs`: Yukawa at κ = 2 and 0.5 in the per-pair tests (Batched
    Dense bit for bit, fused, every ISA; Classes within `CLASSES_BOUND`), `yukawa_under_strong_damping`
    (κ = 20 from zero locals: Dense and Batched 6.7e-16 of Rotation, Classes 6.8e-15, Batched Dense's
    bits), `yukawa_levels_by_the_one_plane_bytes`; `tests/helmholtz/operator.rs` PlaneWave alone refused;
    `tests/helmholtz_fmm.rs` `check_tables` under Classes and Batched on the κD = 0.01 cube and Batched
    on the κD = 30 clusters (Rotation within `DENSE_TOLERANCE`, Batched Dense's output bit for bit, 2
    threads, the pair body, two vectors, fused, the one-rank FMM), `check_errors` PlaneWave alone.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1, `cargo test` and `cargo test --workspace` passed (before the self-review's fixes);
    on the final code `cargo test -p tetraleaf-tables -p tetraleaf-exec` and the MPI list at 2 and 4
    ranks passed (`helmholtz_fmm` 80.8 s and 79.1 s; at one rank 98 s at load 5).
  - Opt-level 0, `helmholtz_fmm` at one rank: 1,506 s at load 2–5 (CH2.3c 1,364 s at load 2–5.5;
    +10 %, over the crate's one-minute budget, as before).
  - `print_the_hashes` (release): every table hash `main`'s.
  - A self-review by a subagent, nothing blocking: the batched block's column lists sized by m on
    Yukawa's 2m complex columns (fixed: by the charge columns); the stated reason for κ = 2 wrong
    (the order-one start swamps the damped increment; fixed: `yukawa_under_strong_damping` from zero
    locals at κ = 20); an f32 Batched store case added; doc nits fixed. The plan's `parts.rs` case is
    `m2l_store.rs`' cold build on the same map (the plan's As built).
- Decisions: none; no sign-off.
- Laplace: not touched (the Helmholtz modules of `tetraleaf-tables` and `tetraleaf-exec` only; the
  two-plane table functions unchanged, their hashes `main`'s).
- Follow-ups: CH2.1d2 (the exponential M2L for k = iκ) and CH2.1d3 (Auto on Yukawa, the near rules'
  costs, the runs and the sign-off), both on the roadmap. CH2.1d2 is next on the list.

## 2026-12-02: CH2.1d2 The exponential M2L for k = iκ
- Done:
  - `tetraleaf_tables::helmholtz::plane_wave::pair` serves Yukawa's k̂ = iκ̂: κ on the imaginary axis
    (FMM3D's first column of domains, every node real), iⁿ folded into both factor tables (Pₖ's i⁻ⁿ
    cancels exactly), one real multipole plane in, the local's real part out (`is_yukawa`,
    `local_planes`); `merge::select` serves it. The waves stay complex (not halved).
  - `tetraleaf-exec`: `wave_levels` gives Yukawa its levels under PlaneWave (Auto stays Rotation); the
    level call and pair body on Yukawa's charge columns; `yukawa_serves` and
    `HelmholtzFmmError::YukawaM2l` removed; no waves or raised degree on pruned levels.
  - The harness: `helmholtz_boxes --m2l planewave`; `tools/helmholtz/tasks/ch2-1d2-runs.sh` and
    `ch2-1d2-tables.py` (on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-1d2.md`; record `docs/helmholtz/tasks/CH2.1d2.md`.
- Results (pairs on the M6; Kathleen jobs 686893 and 686894, node-c11a-083, 1 × 40):
  - **Pairs**: all 19 imaginary-axis domains at iprec 1–3, every offset and direction, within 0.90,
    0.75 and 0.98 of the stated error. On 24 of 171 points (from Im κ = 7π at iprec 1's and 2's
    degrees) RCR itself errs beyond the stated error, and the waves are held to the direct sum.
  - **FMM, CH2.1b's 114 cases**: within ε on all (at most 0.23 ε), 102 with waves, 0.37× Rotation's
    errors by geometric mean (different degrees and plans below 10⁻⁶: not like for like). Above
    1.1× Rotation's on 15:
    - 1.107–1.156 near Laplace at 10⁻⁶, which real k shows too on W1 (1.047/1.130 against Yukawa's
      1.046/1.130 at kD = 0.01);
    - up to 16× under damping, with both errors far below ε.
  - **Worst cases** (the constant density, CH2.3d2's trees, κD 3–1000, 10⁻⁶ and 10⁻⁸): within ε
    (0.12 ε) and the box bound (6.2 ε against the defaults' 70.5 ε); at 10⁻⁶ the φ error up to 461×
    the defaults'.
  - **The main cause**: the precision follows ε while Yukawa's degree term raises the degrees to a
    tighter ε_l. Named iprec 3 at the same degrees mends 6 of 7 such cases on the M6 (41.8× → 1.000×
    on the constant density at κD = 3). The exception is W4's clusters at κD = 1000 (∇φ 1.54 → 1.88).
  - A cube at κD = 300 whose one level with waves is its leaf level (κ₃ = 37.5i) errs 9.7×
    Rotation's at 10⁻⁶, with both errors 10⁵ below ε. It is recorded in the report, not a check.
- Tests:
  - `tetraleaf-tables` `tests/helmholtz/plane_wave_yukawa.rs`:
    - against RCR or the direct sum: five points in debug; every domain ignored (40 s in release);
    - the waves against `m2p_yukawa`;
    - the local planes by kind;
    - the refusals (two multipole planes, a two-plane local, k̂ = 0).
  - Also in `tetraleaf-tables`: `plane_wave_merge.rs`' `select` on Yukawa; `m2l_store.rs`' Yukawa
    waves cold and warm; `parts.rs`' two Yukawa cases.
  - `tetraleaf-exec`:
    - `tests/helmholtz/plane_wave.rs`: `yukawas_levels_with_waves`, with pruned levels (no waves, no
      raised degree); the pair body on Yukawa with real and complex charges;
    - `tests/helmholtz/operator.rs`: the refusal removed;
    - `tests/helmholtz_fmm.rs`: `yukawa_plane_wave_scenarios` through `check_plane_wave` (Yukawa's
      three scenarios, the cube at κD = 150, the clusters at 10⁻⁷); `check_errors`' Yukawa refusal
      removed.
  - `tetraleaf-validate` `tests/helmholtz_accuracy.rs`: `check_yukawa_plane_wave` (0.96× Rotation's).
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1:
    - `cargo test --workspace --no-fail-fast` passed (77 test binaries, 399 s; before the self-review's
      fixes);
    - after the fixes, `tetraleaf-tables`' `plane_wave_yukawa` and `tetraleaf-exec`'s `helmholtz` passed;
    - the MPI list passed at 2 and 4 ranks, except `helmholtz_fmm`, which failed on a reach assertion I
      had tightened after the self-review (it was wrong, and is reverted);
    - after the fix, `helmholtz_fmm` passed at 1, 2 and 4 ranks (151.4, 126.0 and 183.2 s).
  - `print_the_hashes` (release): every hash `main`'s.
  - Opt-level 0, at one rank:
    - `helmholtz_fmm` 2,176.6 s at load 2–16 (CH2.1d1 1,506 s at load 2–5): +45 %, flagged; the five
      Yukawa `check_plane_wave` runs;
    - `tetraleaf-validate`'s `helmholtz_accuracy` 550.5 s at load up to 19 (CH2.3d2 468.7 s at load
      2–4.5).
  - A self-review by a subagent, nothing blocking. Fixed: no waves on pruned levels; the pair scratch's
    bytes; a refusal test; a misplaced doc comment; the report's figures and its not-like-for-like
    caveat; the records. The suggested stricter reach assertion failed at 2 ranks and was reverted.
- Decisions: questions 1–4 (the report's §5) signed off 2026-12-02, "Q1-4 as recommended": adopt the
  setting (Auto on Yukawa still Rotation); the ratio to CH2.1d2b; the waves not halved (CH2.1d3); the
  near-Laplace ratio as a finding (CH2.1d2b's Also).
- Laplace: not touched (the Helmholtz modules of `tetraleaf-tables` and `tetraleaf-exec`, the harness,
  `tools/helmholtz/`); real and complex k's tables `main`'s by hash.
- Follow-ups: CH2.1d2b (Yukawa's precision by the term's tolerance, on the list before CH2.1d3, its
  Done when in the roadmap); CH2.1d3's Also (the waves' halving). CH2.1d2b is next on the list
  (question 2 signed off as recommended).

## 2026-12-02: CH2.1d2b Yukawa's precision by the term's tolerance
- Done:
  - `tetraleaf-exec`: `wave_tolerance` (ε_l^w = max(ε_l, min(ε, 10⁻⁸)), the degree rule's Yukawa term at
    κ a = √3 κ̂₀ 2⁻ˡ and κ a₀ = √3 κ̂₀; ε for real and complex k, without a term or a tolerance), read
    through `WaveSettings::yukawa` by the builder's and the operator's `wave_levels`, so each Yukawa level's
    precision, resolving degree and raise form follow its tolerance; the builder's V rule's p_w and the
    diagonal branch's too. `HelmholtzOperator::{with_plane_wave_term, plane_wave_term,
    plane_wave_tolerance}`; the builder passes its `degree_rule`'s term. Module docs and caveats.
  - `tetraleaf-validate`: `Row::plane_wave_tolerances`, `--levels`' last column "waves ε".
  - `tools/helmholtz/tasks/ch2-1d2-runs.sh` stage `real`; `ch2-1d2-tables.py compare`.
  - Report `tetraleaf-validate/results/helmholtz-ch2-1d2b.md`; record `docs/helmholtz/tasks/CH2.1d2b.md`.
- Results (pairs on the M6; Kathleen jobs 686999, 687000, 687001, 1 × 40, at a36a4856):
  - **Pairs**: 462 levels the default rule gives waves on the unit cube (κD 10⁻²–10³, D1's six ε), 133
    moved by the term; the waves within RCR's own error from the direct sum + 0.03× the stated error.
  - **FMM, CH2.1b's 114 cases**: within ε; above 1.1× Rotation's on 9 of 102 (CH2.1d2: 15), largest 2.16×
    (16.1×), geometric mean 0.21× (0.37×). Every damped miss of CH2.1d2 mended (16.1× → 0.021×). Left,
    each named: six near Laplace (the real path's 1.109–1.156 too, job 687001); two at 10⁻³ (ε_l ≥ 10⁻⁶,
    iprec 2); W4's clusters at κD = 1000, 10⁻⁸ (the clamp).
  - **The constant density** on CH2.3d2's trees at D1's six ε: within ε (0.31 ε) and the box bound
    (10.2 ε; the defaults' 70.5 ε); at 10⁻⁶ at most 0.495× the defaults' (CH2.1d2: up to 461×); above
    1.1 on 12 of 90 (ten at 10⁻³–10⁻⁵ on levels with ε_l ≥ 10⁻⁶ at iprec 2, two at the clamp).
- Tests:
  - `tetraleaf-exec`: `tests/helmholtz/plane_wave.rs` `yukawas_levels_by_the_terms_tolerance` (ε_l by hand,
    precisions, degrees, translation degrees, the clamp, near Laplace, real and complex k, named degrees);
    `wave_levels_are_the_operators` on Yukawa with the term (the levels' tolerances the same);
    `tests/helmholtz_fmm.rs` `check_yukawa_term_waves` on `yukawa_term_scenarios` (the levels by hand,
    within the bound and 1.1× Rotation's, 2 threads, the one-rank FMM, and the builder's raised levels
    under the per-box V price the operator's).
  - `tetraleaf-tables`: the ignored `yukawa_pairs_at_the_fmms_degrees` (release, 34 s).
  - `tetraleaf-validate`: `check_yukawa_plane_wave` by the levels' tolerances, and the constant density on
    W1@16 at κD = 3 (ε's precision 16.8× Rotation's φ error, the term's 0.55×; printed).
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1: `cargo test --workspace --no-fail-fast` passed (77 binaries, 667 s, before the
    self-review's fixes); the MPI list at 2 and 4 ranks passed (`helmholtz_fmm` 159.7 s and 144.5 s);
    after the fixes `helmholtz_fmm` at one rank (168.2 s at load about 10), the operator's
    `wave_levels_are_the_operators` and `helmholtz`'s plane-wave tests passed, and `helmholtz_fmm` at 2
    and 4 ranks (152.6 s and 119.1 s).
  - `print_the_hashes` (release): ran; no table code changed.
  - Opt-level 0 at one rank (the test code before the self-review's added V-rule run): `helmholtz_fmm`
    2,352 s at load 4–14 (CH2.1d2 2,177 s at load 2–16: +8 %, not comparable at these loads; over the
    crate's one-minute budget, as before); `tetraleaf-validate`'s `helmholtz_accuracy` 520 s at load 2–4
    (CH2.1d2 550.5 s).
  - A self-review by a subagent. Blocking: the report asserted the cause of two worst-case misses;
    each case's levels now derived and tabulated (§4: nine all iprec 2, one with level 5 at iprec 2).
    Fixed: the diagonal branch's p_w by the level's tolerance; the builder's p_w tested (per-box V
    price on Yukawa); doc caveats where ε became the level's tolerance; wording and figures. Left: the
    per-level raise form not asserted (`leaf_degree` private; the translation degrees are);
    `with_plane_wave_tolerance` sets ε while `plane_wave_tolerance(level)` reads ε_l^w (a naming nit).
- Decisions: questions 1–3 (the report's §5) signed off 2026-12-02: "Q1-3 as recommended" (adopt;
  the remaining misses accepted as named; CH6.1i off the list).
- Laplace: not touched (the Helmholtz modules of `tetraleaf-exec`, tests, the harness, `tools/helmholtz/`).
- Follow-ups: CH2.1d3's Also (the raised degrees' cost and the named misses); CH6.1i (the near-Laplace
  ratio on both paths), off the list, both in the roadmap. CH2.1d3 is next on the list.

## 2026-12-03: CH2.1d3a Auto's Batched rule on Yukawa
- Done:
  - CH2.1d3 split into CH2.1d3a–c (2026-12-02, the size rule: the Batched rule; the waves by a cost model
    on the wave count, which damping cuts; the near rules' costs).
  - `tetraleaf-exec`: `auto_yukawa_batched_max_degree(isa)` (AVX-512, AVX2 14; NEON 12; scalar 10) and
    `auto_yukawa_batched_min_columns(isa, p)` (m* from the pair fits at μ = 1.2 x86, 1.45 NEON); the
    kernel's `auto_max_degree`/`auto_min_columns` and the builder (agreed over the ranks; the V rule's
    cheapest M2L) read them on Yukawa; Auto on Yukawa no longer forced to Rotation; no waves under Auto
    on Yukawa (CH2.1d3b). Module docs.
  - `tetraleaf-validate`: `helmholtz_m2l --k 0+κ̂` (Yukawa's one-plane pairs, Batched one call per offset).
  - `tools/helmholtz/tasks/ch2-1d3a-runs.sh` (pairs, pairs-high, levels, levels-large, levels1, sweep, accuracy,
    time, worst) and `ch2-1d3a-tables.py` (pairs, levels, rule, sweep, time, accuracy, worst).
  - Report `tetraleaf-validate/results/helmholtz-ch2-1d3a.md`; record `docs/helmholtz/tasks/CH2.1d3a.md`.
- Results (Kathleen 687034, 687035, 687063, 687064, 687088, 687089, 687098, 1 × 40; locust batches 1–6,
  1 × 72):
  - **Pairs**: Batched ≥ 1.2× Rotation at 64 columns to p = 20 (AVX-512), 16 (AVX2), 15 (NEON).
  - **Levels at full threads**: Batched wins half to two thirds of p 7–13 (x86), 7–11 (NEON), up to
    7.1×; from p = 15 8, 4 and 0 of 78–83 levels. At one thread it wins the cube's p = 15 and 18 levels
    (1.88×, 1.28×) that it loses at 40 threads: the crossover sits below the pairs' (the rule reads no
    thread count). Classes the fastest on 4–17 of 261–290 levels, 3–5× the best in total.
  - **The rule on the levels**: M2L 0.79× (AVX-512), 0.84× (AVX2), 0.91× (NEON) Rotation's; worst
    against the per-level best 1.867, 1.267, 1.184, each named.
  - **Time** (Auto against Rotation, one job, ABBA): at 10⁶, ε 10⁻³–10⁻⁵, 0.869×, 0.945×, 0.885×
    (at most 1.059, AVX2, Batched on a 64-box level 2 only); CH2.1b's 114 cases 0.983× (Kathleen),
    0.972× (locust).
  - **Accuracy**: the 114 cases within ε (0.267 ε Kathleen, 0.274 ε locust); the constant density's 90
    worst cases within ε, worst box 70.51 ε (as before); real and complex k `main`'s checksums on 24 runs.
- Tests:
  - `tetraleaf-exec`: `tests/helmholtz/dense.rs` `yukawa_auto_by_the_rule` (every ISA and the reference,
    real and complex charges, either call order; fused Batched bit for bit to the crossover, Rotation
    above and on a sparse level), `yukawas_constants_are_ordered` (m* non-decreasing, the tables end at
    the crossovers, scalar the lowest); `yukawa_levels_by_the_one_plane_bytes` and
    `tests/helmholtz/plane_wave.rs` `yukawas_levels_with_waves` updated (Auto no longer Rotation, no
    waves); `tests/helmholtz_fmm.rs` `check_yukawa` (Auto and the defaults by the rule within
    `DENSE_TOLERANCE` of Rotation), `check_yukawa_auto_levels`, `check_auto` and `check_batched_term` on
    Yukawa's cubes with Yukawa's constants.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`; one needless borrow fixed); docs
    (`-D warnings`): passed.
  - At opt-level 1: `cargo test` (1,558 passed) and `cargo test --workspace` (1,602 passed); the MPI list
    at 2 and 4 ranks passed (`helmholtz_fmm` 132.3 s and 135.1 s); after the self-review's test change
    `helmholtz`'s Yukawa tests passed.
  - Opt-level 0 at one rank: `helmholtz_fmm` 2,577 s at load 10–14 (CH2.1d2b 2,352 s at load 4–14: +10 %,
    the added Yukawa `check_auto` and `check_batched_term` runs; over the crate's one-minute budget, as
    before).
  - No table code changed (`print_the_hashes` not needed); real and complex k by the harness's checksums
    against `main` (report §6.3).
  - A self-review by a subagent. Blocking: Classes' per-level times missing from the report (the Done
    when names them): added (§3.1). Fixed: NEON's and AVX2's errors reported; summary wording (the
    modelled evaluation, NEON's wins at p 12–14, p ≥ 22); the m* rounding; the AVX2 case count; stale
    crate notes; the m* tables asserted to end at the crossovers. Left: no Yukawa default scenario asserts
    that a level ran Batched (the levels depend on the ISA; `check_auto` and `check_batched_term` run it).
- Decisions: questions 1–3 (the report's §8) signed off 2026-12-03, "Q1-3 as recommended": the
  constants (crossover below the pairs', NEON's margin 1.45); the sweep's 1.10 misses accepted as named;
  the V rule under Auto left to CH2.1d3c. Proposal §5.5 amended (Appendix A).
- Laplace: not touched (the Helmholtz modules of `tetraleaf-exec`, tests, `helmholtz_m2l`,
  `tools/helmholtz/`).
- Follow-ups: CH2.1d3c's Also (the V rule's price under Auto on Yukawa), in the roadmap. CH2.1d3b is next
  on the list.

## 2026-12-03: CH2.1d3b Auto's waves on Yukawa
- Done:
  - `tetraleaf-exec`: `operator_yukawa.rs` (`YukawaM2lCosts`, `YUKAWA_M2L_COSTS_{AVX512,AVX2,NEON}`,
    `yukawa_m2l_costs(isa)`, `YukawaLevelShape`, `YukawaWaveChoice`, `yukawa_wave_choice`); `wave_levels` gives
    Yukawa's candidates under Auto (PlaneWave's rule, no smallest degree, no 5π bound); `level_degrees` keeps a
    candidate's waves where the model puts them at most the Batched rule's M2L, on the agreed diagonal and level
    shapes, and the level has V pairs, else that M2L at p_l, not raised; the wave counts cached, computed on the
    pool; `HelmholtzOperator::{with_yukawa_m2l_costs, yukawa_m2l_costs, yukawa_wave_choice}`,
    `HelmholtzFmmBuilder::yukawa_m2l_costs` (agreed, max); the V rule prices candidates as the Batched rule's
    M2L; `plane_wave_min_degree` stays `None` on Yukawa. Module docs, crate notes.
  - `tetraleaf-validate`: `Row::yukawa_waves`, the table "Yukawa's waves" of `--levels`.
  - `tools/helmholtz/tasks/ch2-1d3b-runs.sh` (levels, sweep, sweep-large, accuracy, time, worst) and
    `ch2-1d3b-tables.py` (fit with held-out directories, choice, sweep, time, accuracy, worst; on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-1d3b.md`; record `docs/helmholtz/tasks/CH2.1d3b.md`.
- Results (Kathleen 687116, 687121, 687122, 1 × 40; locust, 1 × 72):
  - **The model** (thread-ns of a level call): the waves t (a q³ + b W q) + c P W at p_w, Rotation
    t a q² + P (b + c q³), Batched q⁴ (P (a + b/max(m̂, ½)) + c t + 316 d), per class, fitted on 528–557
    levels (CH2.1d3a's and this task's).
  - **The choice on the measured levels**: 1.017×, 1.013×, 1.007× the per-level best (AVX-512, AVX2, NEON),
    Auto without waves 1.259×, 1.244×, 1.766×. Held out (fitted on CH2.1d3a's levels): 1.039×, 1.022×,
    1.013× against 1.534×, 1.495×, 1.322×.
  - **Time**: the 114 cases 0.945× Auto without waves (AVX-512; at most 1.139); the 10⁵ sweep 0.891×,
    0.922×, 0.949×, the 10⁶ 0.895×, 0.922× (x86); NEON's 10⁶ 0.902×; NEON's 114 cases 0.977× (at most 1.168, near Laplace at 10⁻⁶,
    the V rule's plan on candidates).
  - **Accuracy**: the 114 cases within ε (0.219 ε), 0.645× Rotation's errors, nine above 1.1 named (five of
    CH2.1d2b's causes; three from the V rule's grouping on dropped candidates, ∇φ 1.265× at 0.066 ε); the
    constant density's 90 worst cases within ε, worst box 70.51 → 36.05 ε.
  - **The V rule on candidates**: priced as waves (first round) or at the cheaper of the two (second) it lost
    up to 1.555× and 1.41× where the waves were dropped; priced as the Batched rule's M2L (adopted) the loss is
    the grouping's on candidates the model leaves (up to 1.22×, 15 of 324 sweep cases above 1.10), and where waves are kept PlaneWave's plan can be faster (NEON 0.60× on W3 at
    κD = 1, 10⁻⁶): CH2.1d3c's Also.
- Tests:
  - `operator_yukawa.rs`' unit tests (the levels by hand, the choice); `wave_levels_are_the_operators` (Yukawa
    under Auto: the operator's levels at free waves, a subset at the machine's costs; 43.5 → 56 s in debug).
  - `tests/helmholtz/plane_wave.rs` `yukawas_auto_waves_by_the_model` (free and dear waves, a split by hand,
    the unraised degree where a level is left, either order, pruned, f32, real k).
  - `tests/helmholtz_fmm.rs` `check_yukawa_auto_waves` (the term's scenarios and the cube at κD = 150: the
    agreed costs, each choice by hand on the FMM's shapes, within the bound and `PLANE_WAVE_RATIO` of
    Rotation's, 2 threads and the one-rank FMM, free waves PlaneWave's levels and bits, dear waves Auto
    without waves' bits, the V rule's crossovers); `default_builder` names Auto's waves off on Yukawa;
    `check_yukawa_auto_levels` reads the choice.
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1: `cargo test` (1,561) and `--workspace` (1,605) passed at 3dbd2b37; after the V rule's
    last change `-p tetraleaf-exec -p tetraleaf-validate` (b0b4e836) and `helmholtz_fmm` (179752a4, 131 s)
    passed; the MPI list at 2 and 4 ranks passed (b0b4e836; `helmholtz_fmm` 105.3 s and 99.6 s).
  - Opt-level 0, one rank: `helmholtz_fmm` 2,003 s at load 2.2–4.6 (b0b4e836; CH2.1d3a 2,577 s at load
    10–14; over the crate's one-minute budget, as before).
  - A self-review by a subagent: no blocking code defect. Blocking in the report, fixed: the grouping's
    bound (1.22×, not 1.14×), the sweeps' cases above 1.10 unnamed (now each by cause), §3's miss kinds and
    Batched's bias; Clippy's `type_complexity` (found by `/verify` at HEAD). Fixed besides: a split by
    named costs in the FMM test, PlaneWave's bits asserted, real k and a sparse level in the operator test,
    the override's choice, stale notes; the cancelled rounds archived.
  - `/verify` at d9e0af7f: fmt, docs, `cargo test` (1,561) and `--workspace` (1,605) at opt-level 1, the MPI
    list at 2 and 4 ranks (`helmholtz_fmm` 233.3 s and 209.7 s) passed; Clippy after the alias (314430e6).
- Decisions: questions 1–4 of the report's §10 signed off 2026-12-03, "Q1-4 as recommended": the rule as
  Auto's default on Yukawa with its constants; no 5π bound on Yukawa; the halving CH2.1d3d off the list; the
  V rule's pricing as built, its pricing by the M2L run left to CH2.1d3c. Proposal §5.5 amended (Appendix A).
- Laplace: not touched (the Helmholtz modules of `tetraleaf-exec`, the harness, `tools/helmholtz/`).
- Follow-ups: CH2.1d3c's Also (the V rule's price and grouping on wave candidates); CH2.1d3d (the waves'
  halving, off the list). CH2.1d3c is next on the list.

## 2026-12-03: CH2.1d3c1 Yukawa's near-rule constants
- Done:
  - CH2.1d3c split into CH2.1d3c1 (the constants) and CH2.1d3c2 (the V rule priced by the M2L the operator
    runs), the size rule.
  - `tetraleaf-exec`: `YUKAWA_V_COSTS_{X86,NEON}`, `YUKAWA_WX_COSTS_{X86,NEON}`, `v_costs_for(kind, isa)`,
    `wx_costs_for(kind, isa)` (Yukawa's on Yukawa, the complex path's on real and complex k);
    `VCosts::p2p_potential_share` (the complex path's 0.67, Yukawa's measured); the builder reads them by
    k's kind; `HelmholtzFmmBuilder::wx_costs`, `HelmholtzFmm::wx_crossovers`. Docs, crate notes.
  - `tetraleaf-validate`: `Case::wx_costs`, `Row::{wx_crossovers, near_costs_named}`, the example's
    `--near-costs machine|complex` (`/nearcx`).
  - `tools/helmholtz/tasks/ch2-1d3c1-runs.sh` (calibrate, potential, accuracy, time, large, worst) and
    `ch2-1d3c1-tables.py` (fit, potential, time, accuracy, worst); `common.py` gained `machine_class` and
    `rank_threads`.
  - Report `tetraleaf-validate/results/helmholtz-ch2-1d3c1.md`; record `docs/helmholtz/tasks/CH2.1d3c1.md`.
- Results (Kathleen 687127, 687188, 1 × 40; locust, 1 × 72):
  - **Constants** (CH4.0d2's and CH4.0d3's methods, 1,168 launches per machine): Yukawa's P2P 4.4 ns (x86)
    and 9.0 (NEON) against the complex path's 6.5 and 14.0; the M2L per pair close (x86 Rotation 1700 +
    4.2 q³, Batched 0.16 q⁴; NEON 270 + 1.46 q³, 0.059 q⁴); M2P and P2L per point near the complex path's;
    the P2P's share without gradients 0.79 and 0.76. At p = 15 the crossovers move 0.9–1.6×.
  - **Time** against the complex path's constants on 147 cases (CH2.1b's 114 and 36 at 10⁶), ABBA: 0.992×
    Kathleen, 0.990× locust (the uniform trees at 10⁻⁶, κD ≤ 1 0.91–0.93× there); the launches' noise spans
    the differences.
  - **Accuracy:** within ε everywhere; the errors within 1.034× the complex constants' on x86 (NEON up to
    3.2× at 4·10⁻⁵ ε, 1.12× at 0.217 ε); against the rules off within 1.063× (x86) and 1.020× (NEON) at the
    same M2L per level, ten and eleven cases above 1.1 where Auto's choice after the plan changes the M2L
    (above 1.1 under the complex constants too); the worst box 36.05 ε, unchanged.
- Tests:
  - `tests/helmholtz/v_crossover.rs` `yukawas_constants_by_kind_and_class` (the classes by kind and ISA, the
    closed forms, the potential share, the fit's points at p = 15 on both classes).
  - `tests/helmholtz_fmm.rs` `check_yukawa_near_costs` (Yukawa's cube at κD = 1 and clusters at κD = 30:
    Yukawa's constants named bit for bit, W and X crossovers by hand, the complex path's named, both within
    `NEAR_ERROR_BOUND` of the rules off, 2 threads and the one-rank FMM) and `check_complex_near_costs`
    (real and complex k's crossovers and output the complex path's).
  - `tetraleaf-validate`'s `check_near_costs` (Yukawa's clusters at κD = 10 under the defaults: the W and X
    crossovers of both constants by hand, within 1.1× the rules off).
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1: `cargo test` (1,562) and `--workspace` (1,606) passed; after the self-review's fixes
    `-p tetraleaf-exec -p tetraleaf-validate` (343) passed; the MPI list at 2 and 4 ranks passed
    (`helmholtz_fmm` 106.4 s and 106.3 s; after the fixes 105.8 s and 100.8 s).
  - Opt-level 0, one rank: `helmholtz_fmm` 2,009 s at load 2–4.8 (CH2.1d3b 2,003 s; over the crate's
    one-minute budget, as before).
  - Real and complex k: `main`'s checksums on 12 `helmholtz_accuracy` runs.
  - A self-review by a subagent. Blocking, fixed: the W and X fit read the raised wave levels' leaf
    operators at p_w (M2P biased low; refit, both machines' verification rerun). Fixed besides: real k in
    the FMM check, the harness's ISA for `--near-costs complex`, timings to the ms, the scripts' within-ε
    checks, shared helpers into `common.py`, wording. Left: `raised_crossover` under named PlaneWave on
    Yukawa mixes the complex path's wave cost with Yukawa's P2P (CH2.1d3c2's Also).
- Decisions: questions 1–2 of the report's §6 signed off 2026-12-03, "Q1-2 as recommended": Yukawa's
  constants adopted; the cases above 1.1× the rules off accepted as named, their comparison to CH2.1d3c2. No
  proposal text changes.
- Laplace: not touched (the Helmholtz builder, the harness, `tools/helmholtz/`).
- Follow-ups: CH2.1d3c2's two new Alsos (the comparison at a fixed M2L; `raised_crossover`'s mixed
  constants), in the roadmap. CH2.1d3c2 is next on the list.

## 2026-12-03: CH2.1d3c2 Yukawa's V rule priced by the M2L the operator runs
- Done:
  - `tetraleaf-exec`: `YukawaVPrice::{Before, Chosen}` (`HelmholtzFmmBuilder::yukawa_v_price`, `Before` the
    default); under `Chosen` on Yukawa under Auto with the cost model's V rule the first plan's agreed shapes
    give an unbuilt operator's M2L per level (`HelmholtzOperator::planned_m2l`, on `Kernel::matrix_levels`,
    factored out of `select_tables` with the same values), each level priced as the setting that runs its M2L
    prices it, and a second plan before the operator where a price or grouping changed on an occupied,
    unpruned level (`PlanBuffers` of it; the operator keeps the first plan's shapes);
    `HelmholtzFmm::{yukawa_v_price, yukawa_planned_m2l, yukawa_replanned}`; `yukawa_raised_crossover`
    (Yukawa's own per-box waves price under named PlaneWave; the wave counts once per level on the pool, or
    from the operator's cache). Docs, crate notes.
  - `tetraleaf-validate`: `Case::yukawa_v_price`, `Row::{yukawa_v_price, yukawa_replanned,
    yukawa_planned_m2l}`, `--yukawa-v` in `helmholtz_accuracy` (`/vchosen`, `/vchosen2`) and
    `helmholtz_boxes`.
  - `tools/helmholtz/ch2-1d3c2-runs.sh` (accuracy, fixed, time, sweep, sweep-large, raised, worst; its gate
    leaves out the user's FMM launches, which Open MPI 5's `prterun` starts outside the launch's group) and
    `ch2-1d3c2-tables.py` (time, sweep, accuracy, fixed, raised, worst).
  - Report `tetraleaf-validate/results/helmholtz-ch2-1d3c2.md`; record `docs/helmholtz/tasks/CH2.1d3c2.md`.
- Results (Kathleen 687209, 687210, 687224, 687225, 687226, 1 × 40; locust rounds 1 and 2, 1 × 72):
  - **Evaluation**, `Chosen` over `Before`: AVX-512 0.981 (150 cases), sweeps 0.979 (10⁵ and 10⁶); AVX2
    0.974 and 0.991; NEON 0.971, 0.978, 0.981. NEON's W3 and cube at κD = 1, 10⁻⁶ 0.68× and 0.70× (PlaneWave's
    time), AVX2's W1 at κD = 30, 10⁻⁶ 0.81×; above 1.10× the best on 6, 3, 5 of 72 sweep cases (`Before` 18,
    14, 8).
  - **Build**: the second plan costs one plan build; build 1.20× (10⁵) and 1.32× (10⁶) on x86, build plus
    one evaluation 1.08–1.15×; on NEON (locust round 2) 1.36× and 1.42×, and 1.23–1.28×. Every case built the
    second plan; repaid after a median 3.5–7 evaluations on x86 and 19–36 on NEON where `Chosen` is faster.
  - **Accuracy**: within ε on all 114 cases (at most 0.24 ε); at the rules off's M2L per level within 1.038×
    (AVX-512) and 1.024× (NEON) the rules off (`Before` 1.063, 1.057); at a fixed M2L (named Rotation and
    PlaneWave) within 1.060× and 1.034×; the cases above 1.1 (10 and 8) each with another M2L on some level;
    worst box 36.05 ε, unchanged.
  - **Named PlaneWave's per-box price** against `main`: 10 of 48 raised cases change, evaluation 0.968×,
    errors at most 1.006×.
- Tests:
  - `tests/helmholtz/plane_wave.rs` `the_planned_m2l_is_the_m2l_run`; `tests/helmholtz/v_crossover.rs`
    `yukawas_raised_crossover_is_its_own_waves_per_box`.
  - `tests/helmholtz_fmm.rs` `check_yukawa_v_chosen` (the term's scenarios and the cube at κD = 150, three
    costs: the planned M2L run, crossovers by hand, a second plan only with a change and `Before`'s bits
    without one, the buffers not grown, within the bound and `NEAR_ERROR_BOUND` at the rules off's M2L, 2
    threads, the one-rank FMM, `VAfterPlan` on top, named Rotation unchanged, named PlaneWave's raised
    crossovers by `yukawa_raised_crossover`; Batched's term and the waves off: one plan) and
    `check_yukawa_v_price_ignored` (real and complex k).
  - `tetraleaf-validate`'s `check_near_costs` (`Chosen` reported, within ε).
- Checks: `/verify` on the M6.
  - fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`): passed.
  - At opt-level 1 (50d4bf8d): `cargo test` (1,564) and `--workspace` (1,608) passed; the MPI list at 2 and 4
    ranks passed (`helmholtz_fmm` 114.9 s and 106.7 s); after the wave counts' fix (c5ae09d6) `helmholtz_fmm`
    (129.2 s) and `helmholtz` (143) passed.
  - Opt-level 0, one rank: `helmholtz_fmm` 2,138.5 s at load 2.1–4.8 (CH2.1d3c1 2,009 s; over the crate's
    one-minute budget, as before).
  - A self-review by a subagent: nothing blocking. Fixed: needless second plans on empty and pruned levels, the
    plan's text (the waves priced as under PlaneWave), `replan`'s docs, the `fixed` stage's duplicate runs, the
    tables' guards, five test gaps (buffers, `VAfterPlan`, named PlaneWave, real k, one plan). Found by the
    runs: the serial wave counts (timings rerun), the tables' pairing of the rules off and on.
- Decisions: questions 1–3 of the report's §6 signed off 2026-12-03, "Q1–3 as recommended": `Before` stays the default and
  `Chosen` opt-in, the Alsos accepted with their measured cost, CH2.1d3c3 off the list; `NEAR_ERROR_BOUND`
  read at a fixed M2L per level, the cases where Auto's choice changes a level's M2L accepted as named;
  Yukawa's per-box price under named PlaneWave adopted. No proposal text changes (§5.5's default pricing
  stands).
- Laplace: not touched (the Helmholtz builder and operator, the harness, `tools/helmholtz/`).
- Follow-ups: CH2.1d3c3 (the one-plan pricing, off the list by question 1), in the roadmap. CH2.5 is
  next on the list.

## 2026-12-03: CH2.5 Gate: Yukawa against FMM3D
- Done:
  - `tools/fmm3d/run.sh helmholtz`: a purely imaginary kD (`<workload>@i<κD>`: the driver's k `0 κD`, ours
    `--kd 0 --kim κD`, names `kdi<κD>`; W1–W3 only at a fixed N, else refused), `H_CHARGES` (`real` for
    Yukawa's path), `H_LEAF_SIZE`; earlier cases keep their problem files, names and results.
  - `tetraleaf-validate`: `helmholtz_fmm3d compare --leaf-size n`; `check_fmm3d_measures` gained a Yukawa case
    (W1 at 2,000 points, κD = 30, real charges, `Case::defaults`, 10⁻⁶).
  - `tools/helmholtz/tasks/ch2-5-runs.sh` (`smoke`, `gate-w1`, `gate-w3`, `worst`, `controls`) and `ch2-5-tables.py`
    (`gate`, `cross`, `time`, on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-5.md`; record `docs/helmholtz/tasks/CH2.5.md`.
- Results (Kathleen 687283, 687284, 687286; ours 4 × 10, FMM3D 40 threads; the defaults):
  - **Ours** within ε at all 48 gate points (W1 and W3 at 10⁶, κD 0.1–1000, 10⁻³, 10⁻⁶, 10⁻⁸; at most 0.123 ε)
    and at all 69 with W1@16's constant density (κD 30–1000) and complex charges (at most 0.191 ε).
  - **FMM3D** in R12's region within 2× eps on all 84 gate points (at most 1.17×); outside it at 10⁻⁸ up to
    15.6× (κD 100, 300, as R12 predicted) and 1.56× at κD = 1000 (new). On the constant density its ∇φ misses
    inside the region, up to 33× (κD = 100, 10⁻⁶), φ within eps: R12 was measured on random charges.
  - **Crosscheck:** where the 10⁻¹² reference is accurate, our worst box at most 15 ε on random charges and
    36.05 ε on the constant density, the latter equal to our own box measure (CH2.1d3c2, job 687210); at 10⁻⁸
    and κD ≥ 100 the reference limits it. CH2.3d2's 86.5 ε (κD = 500, 10⁻⁸) is 0.22 ε under today's defaults
    (Kathleen's crosscheck and the M6's `helmholtz_boxes`), as CH2.1d3b's record of the drop to 36.05 ε implies.
  - **Times** at the same requested ε (not matched): ours 0.11–0.72× FMM3D default and 0.27–0.78× fastker at
    10⁶; at 10⁵ our build dominates (up to 4.2× and 5.5×).
- Tests: `check_fmm3d_measures`'s Yukawa case (the problem file's charges real; the crosscheck against the
  direct sum at every point equal to our errors over all targets).
- Checks: `/verify` on the M6: fmt; Clippy default, examples, workspace (also `+stable`); docs (`-D warnings`):
  passed. At opt-level 1 `cargo test` (1,564) and `--workspace` (1,608) passed; `helmholtz_accuracy` at 2 ranks
  passed (28.1 s). Opt-level 0, one rank: `helmholtz_accuracy` 676 s at load 11–15 (CH2.2b3b's 385 s at load
  about 2; not comparable). The MPI list not run (no tetraleaf-octree, -plan or -exec file changed). A
  self-review by a subagent: nothing blocking; fixed the κD = 1000 finding's wording, CH2.1d3b's record, the
  reference's limit, question 1's reasoning, `run.sh`'s guard, the records.
- Decisions: the report's §7, signed off 2026-12-03 by the user, "Q1 and 2 as recommended": 1. the proposal's
  R12 row, §9.1 (which of φ and ∇φ is the safer measure depends on the field) and §9.2 ("Limits", the H5 row)
  amended for the constant density's ∇φ misses and κD = 1000, Appendix A's line; 2. the acceptance as read.
- Laplace: not touched (`run.sh`'s Laplace steps unchanged; tetraleaf-validate's Helmholtz harness).
- Follow-ups: none new; H2.G is next (`/milestone-gate H2`), with CH2.3e, CH2.1d3d and CH2.1d3c3 open off the
  list.

## 2026-12-04: H2.G Gate (H2 closed)
- Done:
  - `/milestone-gate H2` on `main` at 719be362 (#295, CH2.5). The report `docs/helmholtz/gates/H2.md`:
    - the gate condition met: CH2.5 (ours within ε at all 48 gate points and 69 with W1@16's constant
      density and complex charges; FMM3D within 2× eps in R12's region on random charges; the crosscheck
      reproduces our own box measure, 36.05 ε);
    - all 26 tasks merged (#153, #155, #156, #273–#295), each with its report or record, progress entry
      and sign-off, nothing pending; CH2.1d3d, CH2.1d3c3 and CH2.3e open off the list;
    - Laplace touched only by CH2.0 and CH2.4a–b, bit for bit and within D9;
    - CI on `main` from #262 to #295: 34 `run-tests` runs, one failure (the `growth_max > 0` flake on #268,
      fixed by #270), every job within its limit (`run-tests-simd (x86_64)` 7.2 of 10 min);
    - the spikes: `cargo check --all-targets` from `spikes/` at 719be362, no warning;
    - measured against the proposal (§5.5's pruning still exchanges zeros, C1; D8's row and Yukawa's waves,
      C2), corrections C1–C4, recommendations, a retrospective.
  - The project review, `docs/reviews/2026-12-03-H2.md`: two read-only passes on Fable at medium effort over
    719be362. Checked by the driver: M24, A14, A15, A16, B19, B20, L1, K11, K12, T2, C12, P9 and the stale
    "Not yet" line. New findings M24–M27, A14–A17, B19–B23, C12, C13, L10, L11, P14, P15, K11, K12, T7; the
    status of every earlier finding (L7 resolved, M13 in code, M18 for Yukawa, A12 for H2; L3 and A13 no
    longer apply).
  - The gate's runs on the M6 (accuracy only, `tools/helmholtz/tasks/ch2-3d2-runs.sh boxes` at 6 threads, today's
    defaults, D1's six ε; raw outputs `~/projects/fmm-archive/m6/h2-gate/`):
    - W3 and W4's sphere, Plummer sphere and clusters at 10⁵, both densities, κD 3–1000 (last run at CH2.3d2,
      before Auto's waves on Yukawa): 40 launches, ℓ2 ≤ 0.261 ε, worst box ≤ 8.6 ε;
    - CH2.3d2's worst trees (W1@16, W2 at 10× and 100×), the constant density, κD 3–1000 with 400 and 500,
      under NEON's class (review A16): 21 launches, ℓ2 ≤ 0.357 ε, worst box ≤ 24.0 ε (W1@16, κD = 100,
      10⁻⁶). With AVX-512's 36.05 ε (CH2.1d3c2, CH2.5), the bound under the defaults per class; AVX2 not run.
  - Roadmap: H2.G ticked; H2's ticked lines condensed (in full at 719be362); CH2.3f and CH2.3g added (H2),
    CHA.9a and CHA.8a (HA); the review's Alsos on CH5.1, CH5.2, CH9.1, CH2.1d3c3, CHA.5, CHA.7, CHA.7a,
    CHA.8, CHA.9, CHA.10 and CHA.13; D8's row (C2); the priority list: CHA.9a and CHA.8a (item 16), CH2.3f
    (17), H5 (18), CH2.3g off; the status line.
  - Proposal (draft 0.8 kept): §3.5 and §5.5 (C3), §5.5 (C1), §9.1 (C4), §12 D8 (C2), with their Appendix A
    line.
  - The stray tracked `helmholtz_fmm` at the root (a `run-mpi-tests.sh` list with local paths, from
    9dd54fbf) deleted (review K12).
- Tests: none (documents; one stray file removed).
- Checks: none of cargo's on the product (no Rust or manifest change); `cargo check --all-targets` in
  `spikes/`; `tools/roadmap/sync_issues.py --check` reads the roadmap (H2's issue #142 to close).
- Decisions: the gate's questions signed off by the user in the session, 2026-12-04: "Close, accept all
  (Recommended)" (the gate, C1–C4); "Accept all (Recommended)" (the triage); "Accept, AVX2 in CH2.3f
  (Recommended)" (the bound per class); "As above + CHA.8a" (the priority list).
- Laplace: not touched (documents).
- Follow-ups:
  - CHA.9a (item 16), then CHA.8a, then CH2.3f (item 17), then H5 (item 18).
  - The retrospective's changes to `/next-task`, for the user (`.claude/skills/`): list the calibrations a
    task's default change touches and say whether each still binds (A14); run a class-reading rule's worst
    cases on every class of record or name the classes not run (A16); the history to the task record, a rule
    to the crate CLAUDE.md (K11); a large new check into its family's test executable (T2).

## 2026-12-04: CHA.9a1 tetraleaf-exec's CLAUDE.md cut to its rules
- Done:
  - CHA.9a split into CHA.9a1–a3 (exec, validate, tables; its *Done when* asks one crate per PR).
  - `tetraleaf-exec/CLAUDE.md` rewritten: 1,915 lines (167 KB) to 356 (29 KB), inside what the harness
    loads (it showed the old file to line 1,703). Sections: purpose (both families), a module map, rules
    for every path (with the determinism guarantee stated once), Laplace's paths (constraint 1), Helmholtz's
    paths, one line per feature (module docs, record, checks), threads and BLAS, tests and MPI, the device
    path, the checks before finishing, CUDA, dependencies, the test oracle (with Helmholtz's oracles). The
    full text before the cut: `git show 31163a28:tetraleaf-exec/CLAUDE.md`.
  - The PR's table traces each old paragraph to where its rule went (kept, module docs, record).
    Dropped as obsolete: "written only against the new tetraleaf-plan API" (the old API went in Phase 3
    T7). Corrected while moving: `dipoles.rs` initialises MPI at `Funneled`; Batched is Dense's bits in
    its separate mode (the default is fused from p = 6); the machine of record for D9 the M6.
- Tests: none (documents).
- Checks: `cargo fmt --all -- --check` passed; Clippy, docs and tests not run (no Rust, manifest or
  rustdoc change). Every path and item the new file names checked against the tree by script. A
  self-review by a subagent (old file against the new one and the module docs): no technical rule lost;
  fixed its findings (large ignored tests in their own executable; what a machine-independent test names;
  `default_builder` names most, not all, earlier defaults; the pair bodies to rounding under the waves and
  the form; the diagonal signature buffer's one growth; `phi_tests`' module; "or a new executable of the
  family").
- Decisions: none.
- Laplace: not touched (documents).
- Follow-ups: CHA.9a2 and CHA.9a3 next on the list, then CHA.8a. Seen while reading, left to CHA.9 (its
  rustdoc part): `helmholtz/fmm.rs`'s build step 4 still says the Helmholtz FMM has no near rule (the V
  and W/X rules exist since CH4.0d2–d3).

## 2026-12-04: CHA.9a2 tetraleaf-validate's CLAUDE.md cut to its rules
- Done:
  - `tetraleaf-validate/CLAUDE.md` rewritten in CHA.9a1's form: 1,027 lines (about 80 KB, one paragraph
    per task from Phase 5 T6 to CH2.5) to 194 (15 KB). Sections: purpose, a map of the modules and
    examples (MPI, MPI-free, `gpu`), rules (the crate's place, MPI and ranks, the Helmholtz harness,
    reports and scripts, the dependent spikes), one line per feature (module docs, record, checks),
    tests, the checks before finishing, dependencies, the test oracle. The full text before the cut:
    `git show 340c8665:tetraleaf-validate/CLAUDE.md`.
  - Rules that lived inside task paragraphs, stated once: `Case::new` keeps its named settings so that
    earlier reports' runs repeat, `Case::defaults` the library's (held by `check_defaults`); new `Row`
    fields and columns after the old ones, `point:` lines readable in every form; refusals before MPI or
    on every rank before any collective; what a row's time, count and memory mean across ranks; the
    memory column a lower bound; the Helmholtz oracle's 1/(4π).
  - The PR's table traces each old paragraph to where its rule went (kept, module or example docs,
    history only).
- Tests: none (documents).
- Checks: `cargo fmt --all -- --check` passed; Clippy, docs and tests not run (no Rust, manifest or
  rustdoc change). Every path and item the file names checked by script. Self-review by a subagent
  (old file against the new one, the module docs and the code); its findings applied: tetraleaf-bench
  named as the one workspace crate depending on this one (the old "no library crate" held, but missed
  it), and `spikes/device-arith` and `spikes/download-path` beside p2p-simd and census (missing in the
  old file too); the rank-count rule held to work counts (traffic and `left_out` vary); "any number of
  ranks" limited to the harnesses that run on several; Yukawa on any workload, a fixed N on W1 and W2;
  plan-asserting tests name the near-rule costs; the quiet gate's Open MPI 5 exclusion and A B B A order;
  timing examples not registered; why not tetraleaf-plan; CI's coverage stated exactly; the test times'
  tasks; `auto_plane_wave` in `Case::new`'s list; `RUST_MIN_STACK` on the device test.
- Decisions: none.
- Laplace: not touched (documents).
- Follow-ups: CHA.9a3 next on the list, then CHA.8a, then CH2.3f.

## 2026-12-04: CHA.9a3 tetraleaf-tables' CLAUDE.md cut to its rules
- Done:
  - `tetraleaf-tables/CLAUDE.md` rewritten in CHA.9a1's form: 522 lines (about 45 KB; a purpose paragraph
    listing 24 tasks, then "Rules" of 464 lines, most of them "Since Helmholtz CHx.y" paragraphs inside
    four exceptions) to 223 (18 KB). Sections: purpose, a map of the modules, rules (built from the oracle
    and the four exceptions, each stated once; keys, the store and the range; order of operations and
    bits; layout; rules that restate a rule of another crate), one line per feature (module docs, record,
    tests), tests, the checks before finishing, dependencies, the test oracle (with Helmholtz's). The full
    text before the cut: `git show c5331c30:tetraleaf-tables/CLAUDE.md`.
  - Rules stated once that lived inside task paragraphs: `mul_add` only where a `tetraleaf-simd` kernel
    restates the chain (Laplace `plane_wave`), none in the Helmholtz exponential M2L, the diagonal form or
    the leaf operators; the bit-for-bit equalities a change must keep or name; a change meant to keep the
    bits shown by `print_the_hashes`; new `PartKey` variants after the old.
  - Corrected while moving: the rlst line (foreseen for C6.2's SVD compression, which was dropped at
    Phase 6 T1); the restated degree rules (`diagonal_transfer.rs`' and `plane_wave_pair.rs`'
    `calibrated_degree` restate the frozen `DegreeRule::CH3_3` since CH4.3c2, and do not follow the
    default; `plane_wave_yukawa.rs`' Yukawa term and `plane_wave_merge.rs`' plateau do); "column-major
    except the diagonal form" and "every application accumulates except `s2f`" narrowed to what holds
    (the per-degree blocks are row-major; `m2l_contribution`, the S → F forms and the plane-wave steps
    write their output).
- Tests: none (documents).
- Checks: `cargo fmt --all -- --check` passed; Clippy, docs and tests not run (no Rust, manifest or
  rustdoc change). Every item, test, file and script the file names checked against the tree by script.
  A self-review by a subagent (old file against the new one, the module docs and the code): no rule
  lost; its findings applied: the two false statements above (the restated degree rules; P2M's lanes,
  whose sums make a leaf's multipole depend on its points in their order, where only L2P's lanes are
  independent), the layout and accumulation exceptions, `add` without `mul_add`, the modes' halves bit
  for bit but for the φ step, the records that showed the store keys by hand, `diagonal::symmetry`'s
  test, tetraleaf-kernels among the device arrays' consumers, the map's module paths.
- Decisions: none.
- Laplace: not touched (documents).
- Follow-ups: CHA.9's line gains `tetraleaf-tables/src/lib.rs`'s rustdoc (its "Contents" without the
  Helmholtz submodules, "bit for bit" for RCR where the module says to rounding, "Serial and
  deterministic" before the builds in parts). CHA.9a done; CHA.8a next on the list, then CH2.3f.

## 2026-12-04: CHA.8a `tests/helmholtz_fmm.rs` split
- Done:
  - tetraleaf-exec's `tests/helmholtz_fmm.rs` (6,979 lines, one `#[test]` calling 49 checks) split into
    four MPI executables by family: `helmholtz_fmm.rs` the core (the direct sum, kernels, leaf
    operators, empty boxes, leaf sizes, defaults, vectors, real charges, errors; 648 lines),
    `helmholtz_m2l.rs` (Dense, Classes, Batched, Auto, the waves, the resolving degree, RCR by pairs,
    the diagonal form, the overrides, the stores; 1,994), `helmholtz_near.rs` (V, W/X, the V rule after
    the plan and raised; 857), `helmholtz_yukawa.rs` (1,490), over `tests/helmholtz_common/` (`mod.rs`:
    tolerances, scenarios, inputs, builders, comparisons; `checks.rs` and `m2l.rs`: the checks Yukawa
    repeats). Each declares `mod helmholtz_common;` with `#[allow(dead_code, reason = …)]`, each using a
    part of it.
  - Moves only: every item's text unchanged but for `pub`; the old test's statements split among the four
    in their order, every cross-check assertion with its checks; the module docs' paragraphs with the
    checks they describe. `tools/helmholtz/tasks/cha-8a-check.py` checks both and compares the printed output.
  - CI: `run-mpi-tests.sh`'s list names the four, `run-tests-rustfft`'s `MPI_TESTS_ONLY` `helmholtz_m2l`
    alone (question 1); root and
    exec `CLAUDE.md` (the executables, where a new check goes, the times), tetraleaf-tables' CLAUDE.md
    pointer and a test comment to the moved checks.
- Tests: no new test. `cha-8a-check.py moves`: 101 items and 75 statements each way, none lost, changed or
  added; `cha-8a-check.py output`: the old executable and the four print the same 282 lines at one rank
  (durations masked). The four pass at 1, 2 and 4 ranks (opt-level 1, the M6): core 9.3/7.8/8.2 s, M2L
  65.6/50.6/48.9 s, near 12.6/6.2/5.9 s, Yukawa 64.3/50.9/44.8 s (the one-rank run loaded by Clippy builds).
- Checks: ran `cargo fmt --all -- --check`, Clippy (workspace, all targets; also on stable 1.100; exec
  with `--features rustfft`), the docs with `-D warnings`, `run-mpi-tests.sh` for the four at 1, 2 and 4
  ranks, `cargo test --workspace` at opt-level 1. CI on the PR (run 47385338735): every job passed;
  the longest launch 175 s (`helmholtz_m2l` at 4 ranks; the old file's 461 s) against 900 s, run-tests-mpi's
  run steps 3.7 and 7.5 min (limit 25), run-tests-rustfft's 9.3 (25), run-tests' job 13.2 (45): every
  time below a third of its limit. A self-review by a subagent: one blocking finding (the time rule, already fixed), its
  non-blocking documentation findings applied.
- Decisions: question 1 of the PR, signed off 2026-12-04 (the user: "Q1 as recommended"):
  `run-tests-rustfft` runs `helmholtz_m2l` alone, the one executable with code under the feature.
- Laplace: not touched (Helmholtz tests, CI wiring and documents).
- Follow-ups: CH2.3f next on the list (item 17), then H5. The rest of CHA.8 (`device.rs`, `fmm.rs`,
  `tests/mpi_exec.rs`, `mpi_regressions.rs`) stays off the list.

## 2026-12-04: CH2.3f1 What Yukawa's degree term compensates, and the levels under Auto per class
- Done:
  - CH2.3f split into CH2.3f1 (the measurement, the remedy for sign-off) and CH2.3f2 (the remedy).
  - tetraleaf-exec: `OverrideM2l::Off`, a measurement setting (a level's M2L left out; its tables as under
    RCR), since the pruning rule cannot prune the coarsest occupied leaf level (A15).
  - tetraleaf-validate: `helmholtz_boxes --p2p auto|reference|<isa>` (the machine class the rules read:
    AVX2's on Kathleen) and `--m2l-off l,…`.
  - `tools/helmholtz/tasks/ch2-3f1-runs.sh` (`smoke`, `m24`, `classes`, `rescan`, `rescan2`) and
    `ch2-3f1-tables.py` (`m24`, `study`, `classes`, `rescans`, on `common.py`).
  - Report `tetraleaf-validate/results/helmholtz-ch2-3f1.md`; record `docs/helmholtz/tasks/CH2.3f1.md`.
- Results (locust NEON 1 × 72; Kathleen 687908, 687909, 687920, 687921, AVX-512 and AVX2 1 × 40; W1@16
  and W2 at 10× and 100×, constant density, κD 3–1000, D1's six ε):
  - **M24.** Named PlaneWave on the plateau meets ε and the bound at κD = 1000 at every ε and at κD = 500
    but 10⁻⁷ (180 ε). Rotation on the plateau misses by up to 29,591 ε. At κD = 1000 RCR errs by 2–14× the
    whole part of the level it translates (level 6, κ a = 13.5): the truncated (S|R) M2L under damping is
    the term's main cause. At κD 100–300 a residual remains that the waves share (396 ε at κD = 300,
    10⁻⁶; +3 degrees on level 5 mend it).
  - **Under Auto, per class.** On the plateau the defaults miss on every class (up to 1,015 ε NEON, 2,648 ε
    x86). The binding level runs the (S|R) family in 15 of NEON's 18 misses and 18 of x86's 19, and one
    level raised by +1 to +6 mends 13 and 15. Under the default every case is within ε and the bound:
    NEON 24.0 ε, AVX-512 and AVX2 37.5 ε (the two x86 classes make the same choices on these trees).
  - **A17.** On the plateau φ stays within ε (ℓ2 ≤ 0.05 ε) and the bound (≤ 10.6 ε) on every case: the term
    serves ∇φ alone.
- Tests: `check_m2l_off` (`helmholtz_m2l`): every M2L left out the near field (direct sum over neighbour
  leaves) within 5.6·10⁻¹⁶; the near field plus each level's part the output; on real k and Yukawa, the
  one-rank FMM bit for bit. `the_overrides_per_level`: `Off` chooses RCR's tables.
- Checks: fmt; Clippy default, examples, workspace all targets (also stable); docs `-D warnings`; at
  opt-level 1 `cargo test` (1,567) and `--workspace` (1,611); every MPI executable at 2 and 4 ranks: passed.
  `helmholtz_m2l` one rank 70.4 s (CHA.8a 65.6 s). A self-review by a subagent: two blocking findings (a
  misread cell; the rescan too narrow), both fixed with the stage `rescan2`; its other findings applied.
- Decisions: the report's §7, signed off on #302 (the user on #302, 2026-12-04: "Q1-4 as recommended"): the term kept; proposal §3.5 and
  §5.5 amended to the measured cause (Appendix A), with an Also on CH5.1; CH2.3h (the plateau under potentials
  only) off the list; CH2.3f2 closed with the amendment, named Rotation with the near rules off a stated
  limit.
- Laplace: not touched (a Helmholtz measurement setting, a harness example, scripts and documents).
- Follow-ups: CH5.1's Also (Im k reuses the term) and CH2.3h's line (off the list), both in this PR; next
  H5 (item 18), CH5.1 first.

## 2026-12-05: CH5.1a The pruning and the regimes for Im k > 0
- Done:
  - CH5.1 split into CH5.1a (pruning, the regimes, the grid), CH5.1b (the degree term under damping for
    complex k, three machine classes, sign-off) and CH5.1c (the bound's damping factor in the
    input-relative measure, sign-off).
  - tetraleaf-exec: `pruned_levels` prunes every k with Im k > 0 (κ = Im k), so complex k is pruned by
    default with a tolerance (proposal §5.6); the diagonal form takes no pruned level (`select_tables`);
    `Regime` (D, L, H of §3.6) and `regimes()` on the operator and the FMM.
  - tetraleaf-validate: `Row::regimes`; `helmholtz_boxes` prints each run's regimes below its runs table;
    `common.py`'s `boxes_regimes` (with a selftest case).
  - `tools/helmholtz/tasks/ch5-1a-runs.sh` (`smoke`, `grid`, `w2`) and `ch5-1a-tables.py` (`grid`, `misses`,
    `pruning`); report `tetraleaf-validate/results/helmholtz-ch5-1a.md`; record `docs/helmholtz/tasks/CH5.1a.md`.
- Results (Kathleen AVX-512, 1 × 40; jobs 687933–687936; W1 at Re kD 10–500 × Im kD 1–300, random and
  constant densities, W2 constant at Re kD = 100; D1's six ε; the defaults, pruning on and off):
  - Pruning: all 330 runs print the same errors on and off (69 with a level holding V pairs pruned, up to
    four levels at Im kD = 300); the regimes D exactly on the pruned levels. No pruned level was H with
    pruning off: the damped bound had sent those levels to RCR already.
  - The random charges within ε (0.31 ε) and the 100 ε box (12.0 ε) on the whole grid.
  - The constant density misses in 49 runs (47 W1, 2 W2), all ∇φ, at Re kD ≥ 100 and Im kD ≥ 10: up to
    25.1 ε ℓ2 (W1 500 + 10i, 10⁻⁶) and 2,880 ε worst box (W1 300 + 30i, 10⁻⁷); within target at Im kD = 1
    and at Re kD ≤ 30. The same with pruning off: not the pruning, most likely the degrees (Re(k) a,
    never calibrated under damping); routed to CH5.1b.
- Tests: `every_decaying_k_prunes_by_its_imaginary_part`, `the_diagonal_form_and_the_regimes_on_pruned_levels`
  (fails with the fix reverted); `check_pruning` moved to `helmholtz_common/checks.rs` and run on complex k
  (30 + 300i) in the core; `check_complex_pruning_default`; `check_no_pruning` on real k only; validate's
  `check_pruning` with complex k.
- Checks: fmt; Clippy default, `--examples`, workspace all targets (also stable 1.100), exec and validate
  with `--features rustfft`; docs `-D warnings`; at opt-level 1 `cargo test` (1,568) and `--workspace`
  (1,612); every MPI executable at 2 and 4 ranks (15 executables, passed): `helmholtz_fmm` 13.0 / 11.9 s,
  `helmholtz_m2l` 66.2 / 65.9 s, `helmholtz_near` 7.2 / 6.4 s, `helmholtz_yukawa` 57.0 / 55.7 s; one rank
  `helmholtz_fmm` 13.3 s, `helmholtz_yukawa` 78.3 s (opt-level 1, the M6, loaded). Debug time (opt-level 0,
  one rank, back to back at load 11–12): `helmholtz_fmm` 215 s on `main`, 317 s on the branch (+47 %, the
  two complex-k pruning checks; above the crate's minute like the other three). A self-review by a
  subagent: one blocking finding (this entry missing), its non-blocking ones applied (the record's tests,
  the report's wording, stale docs, line wraps).
- Decisions: none.
- Laplace: not touched (the Helmholtz module, its tests, the Helmholtz harness, scripts and documents).
- Follow-ups: CH5.1b's Also (the grid's misses, its worst cases first); CH5.1c unchanged. Next CH5.1b.

## 2026-12-05: CH5.1b The degree term under damping for complex k
- Done:
  - tetraleaf-exec: `ComplexDegrees { RealPart, Larger, Tightened, Scaled(ComplexTerm) }` and
    `DegreeRule::complex` (every rule `RealPart`: no default changed); `ComplexTerm { scale, damping, cap }`,
    ε_l = ε min(1, e^{damping Im(k) a} / min(cap, max(1, scale Im(k) a₀))); the waves' quadrature on complex k
    at the term's ε_l, clamped at min(ε, 10⁻⁸) (`wave_tolerance`, `with_plane_wave_complex_term`, set by the
    FMM from the rule; CH2.1d2b's precedent).
  - tetraleaf-validate: `helmholtz_boxes --complex real|larger|tightened|scaled:c,c₂,F`; `helmholtz_calibrate`'s
    complex `point:` kind, left out of `fit`/`refit`.
  - `tools/helmholtz/tasks/ch5-1b-runs.sh` (smoke, study, scans, grid, factor, w1), `ch5-1b-tables.py` (summary, grid,
    misses, degrees, factor, cost); report `tetraleaf-validate/results/helmholtz-ch5-1b.md`; record
    `docs/helmholtz/tasks/CH5.1b.md`.
- Results (Kathleen AVX-512 and AVX2, 1 × 40, jobs 687987–688003 and 688015–688018; locust NEON, 1 × 72; the
  defaults, the constant density, D1's six ε):
  - The default misses on every tree and class: W1@16 67 (x86) and 76 (NEON) of 120 runs, up to 20.6 ε and a
    2,830 ε box; W2 14–23, W2x100 25–39; CH5.1a's W1 grid 47 (AVX2) and 63 (NEON), up to 49.8 ε and 3,310 ε. All
    ∇φ; at Im kD = 1 marginal (3 runs per x86 class, 8 on NEON, ≤ 1.23 ε), large from Im kD = 10. `Tightened` (Yukawa's term) 12–14 misses on W1@16, `Larger` 32–34.
  - The study: the binding level is a fine one at k a ≲ 16 (level 6 at 500 + 10i, level 5 at 300 + 30i); each
    level on RCR leaves the error unchanged, Rotation at the rule's degrees misses, raising the degree mends it:
    the truncation. The factor stage: 10–100× in ε from Im kD ≈ 10, not growing with Im k.
  - The scans (NEON, W1@16, 4 cases, levels 2–6): the default short of the least degree within ε on 41 of 110
    points (by up to 6), the candidate on none.
  - The candidate `Scaled(12, 0.10, 100)` with the waves at ε_l: 0 of 1,980 runs outside on the three classes
    (the grid's trees and CH5.1a's W1 grid, both densities), worst 0.733 ε and a 57.7 ε box. Without the waves'
    term NEON kept one miss (1.72 ε). Cost 1.10–1.15× on NEON (largest 1.58×), 1.14–1.38× on x86 across jobs
    (indicative). c₂ = 0 gives the same errors at 1.00–1.02× the time.
  - CH2.3f1's Also on CH5.1 (Yukawa's term reused by Im k checked under Auto with the waves, on three classes):
    the grid runs Auto with the waves on AVX-512, AVX2 and NEON; Yukawa's term itself does not suffice there
    (`Tightened`), the candidate is a term of its own.
- Tests: `complex_degrees_by_rule`, `complex_degrees_by_hand`, `a_complex_term_by_hand` (`tests/helmholtz/
  degree.rs`); `complex_levels_by_the_complex_terms_tolerance` (`tests/helmholtz/plane_wave.rs`); about 4 s at
  opt-level 0, no MPI. `ch5-1b-tables.py scans` reproduces the scans' table (added after the self-review).
- Checks: fmt; Clippy default, `--examples`, workspace all targets (also stable), exec and validate with
  `--features rustfft`; docs no warnings; at opt-level 1 `cargo test` (1,572) and `--workspace` (1,616); every
  MPI executable at 2 and 4 ranks (15, passed): `helmholtz_fmm` 11.1 / 10.6 s, `helmholtz_m2l` 57.0 / 57.2 s,
  `helmholtz_near` 6.8 / 6.7 s, `helmholtz_yukawa` 52.4 / 45.5 s. A self-review by a subagent: two blocking
  findings, applied (the default's marginal misses at Im kD = 1, which the report had called within target,
  and the run count, 1,980 not 1,860); its notes applied (stale docs of `DegreeRule::complex`,
  `ComplexDegrees`, `plane_wave_tolerance` and `--complex`; a `scans` mode; the factor stage's overrides
  named). After the doc edits: fmt, Clippy (default, `--examples`, workspace all targets) and the docs re-run.
- Decisions: signed off 2026-12-05, "Sign off Q1–4, then merge (Recommended)" (the report's §10, Q1–4 as
  recommended): the candidate as complex k's default; c₂ = 0.10; the ramp at Im kD ≈ 1 kept; two notes for
  CH5.1c. Applied on this PR: `CH5_1B_COMPLEX` (c = 12, c₂ = 0.10, F = 100) and `DegreeRule::CALIBRATED` =
  `CH2_3D2` (the default before, kept) with `complex: Scaled(CH5_1B_COMPLEX)`, so the builder's default waves
  read its ε_l too; tests: the rule's constants and the default's level-3 degree by hand (25 at 100 + 10i,
  10⁻⁶; 22 at Re(k) a), the default's degrees and waves' term in `check_complex_pruning_default`
  (`helmholtz_fmm`); `default_builder` keeps `CH4_8B` (complex k at Re(k) a), so the other checks keep their
  references; `check_diagonal_store` (`helmholtz_m2l`, cube at 40 + 2i) names `CH2_3D2`, since the term
  reads Im(k) a₀, which doubling k doubles, so the octave no longer moves complex k's degrees one level
  down (as Yukawa's term already did; the first full run failed there). Proposal §3.5 ("Calibrated"; "not
  per kD band" qualified for Im(k) a₀), §5.6 and Appendix A amended.
  Checks after the sign-off commit (M6): fmt; Clippy default, `--examples`, workspace all targets (also
  stable), exec and validate with `--features rustfft`; docs no warnings; at opt-level 1 `cargo test` (1,572)
  and `--workspace` (1,616), `--no-fail-fast`; every MPI executable at 2 and 4 ranks (passed):
  `helmholtz_fmm` 11.1 / 10.5 s, `helmholtz_m2l` 56.9 / 57.2 s, `helmholtz_near` 6.2 / 6.0 s,
  `helmholtz_yukawa` 51.0 / 44.8 s.
- Laplace: not touched (the Helmholtz degree, operator and FMM modules, their tests, the Helmholtz harness).
- Follow-ups: CH5.1c's Also (under `CH5_1B_COMPLEX`; the f = 1000 non-monotonicity). Next CH5.1c.

## 2026-12-05: CH5.1c1 The damping factor's fit per pair in the input-relative measure
- Done:
  - CH5.1c split into CH5.1c1 (the pair fit, this) and CH5.1c2 (the factor in the FMM on three classes, the
    sign-off).
  - tetraleaf-validate: `helmholtz_diagonal_pairs` (module, MPI-free example, `tests/helmholtz_diagonal_pairs.rs`):
    the diagonal form against RCR per class, per pair and input-relative (over the undamped field; near E's floor
    against ref's chain in double-double), over S6's damped units (η 0.1 and 1, k a 2.83–128, the default rule's
    degrees at ε/f) and the FMM's levels on CH5.1a's damped W1 grid at CH5.1b's degrees (pruned levels out, the
    leaves one level below), both builds, placements `Uniform` (CH4.3a's) and `Far` (clusters at the farthest
    corners); each row keeps E′ − C₀u and the exponents, so any factor e^{Im(k)(β_t|t| + β_a 2a)} is formed after.
  - `tools/helmholtz/tasks/ch5-1c1-runs.sh` (smoke, pairs), `ch5-1c1-tables.py` (check, fit, classes, worst); report
    `tetraleaf-validate/results/helmholtz-ch5-1c1.md`; record `docs/helmholtz/tasks/CH5.1c1.md`.
- Results (Kathleen job 688123, 1 × 40 threads, 173 s; 896 units, 121,856 rows, none non-finite):
  - The radii's factor fits: with every input-relative error within 2 c E_d (c = 1.25, below) the least β_a is 0.898
    at β_t = 0, falling about 1.15 per unit of β_t; the binding rows are damped (η 0.2–10). The model behind it
    (signatures and waves of complex k grow by e^{Im(k) a} on each side) gives e^{Im(k) 2a}, the form (0, 1).
  - Classes on the 741 W1 origins (interpolated): within ε 16,669; S6's factor 11,291, the model 15,734, the fit's
    (0, 0.90) 15,858, none above ε; E′ 16,495 with 238 above ε. From Im kD = 30 at 10⁻⁶ and 10⁻⁸ S6's factor takes
    almost none.
  - Finding: in the `Far` placement S6's factor misses its own per-pair norm by up to 2.5·10⁵ (per pair grows like
    e^{Im(k)(|t| + 4a)}); 4,487 such rows have E ≤ θ·10⁻³. Proposal §3.6 says it covers every placement (question 3).
  - Undamped excess of `Far` (S6's factor ≤ e^{0.5}): 2.33 E′ (C_T about 1.17×, direct build) and 605 u at E's floor
    (C₀ about 1.5×), real k as much as damped: the allowance c = 1.25 (at c = 1 one floor row at x_a = 0.43 asks
    β_a = 2.24). `Uniform` within 0.90 × 2E′, and per pair within 2E but 62 rows at E's floor (RCR's rounding).
- Tests: `the_factor_arithmetic` (E_d against ref's `bound`, E′'s term against a direct maximum by `hankel_h`, the
  least exponent), `the_units` (the pruning against `pruned_levels`, the degrees against `degree_for`), `the_placements`,
  `the_harness_against_ch4_3a` (per pair within 2E under S6's factor at k a 8, η 0.1; real k's forms equal); 1.5 s at
  opt-level 0, no MPI.
- Checks (the M6): fmt; Clippy default, `--examples`, workspace all targets (also stable 1.100); docs `-D warnings`;
  at opt-level 1 `cargo test` (1,576) and `--workspace` (1,620), before the self-review's fixes, the new test again
  after them (4 passed) with fmt, Clippy and docs; `common.py selftest`. No MPI executable changed (validate only, its
  module and test need no MPI), so the MPI script was not run. A self-review by a subagent: one blocking finding
  (the allowance c, outside the plan's "within 2E", not asked), applied as question 1 and recorded in the plan; its
  notes applied (figures, docs, a test that could not fail, the crate's CLAUDE.md).
- Decisions: signed off 2026-12-05 on #305, "Q1-4 as rexommended" (the report's §8, every question as recommended):
  (1) "within 2E" read as within 2 c E_d, c = 1.25; (2) CH5.1c2 confirms e^{Im(k) 2a}; (3) proposal §3.6 "Complex k"
  amended in this PR, with its Appendix A line; (4) no change to C_T, C₀ (CH5.1c2 runs the real-k cases).
- Laplace: not touched (a validate module, its example and test, scripts, documents).
- Follow-ups: CH5.1c2 (its line: the factor as signed off, the FMM on three classes, the real-k cases beside the
  damped for question 4, CH5.1c's second Also). Next CH5.1c2.

## 2026-12-05: CH5.1c2 The damping factor in the FMM, and the sign-off
- Done:
  - tetraleaf-ref: `DampingFactor { distance, radii }` (the exponents of e^{Im(k)(β_t|t| + β_a 2a)}; `S6`, `RADII`),
    `bound_damped`; `bound` is S6's (the same bits). tetraleaf-tables: `class_bounds_damped`.
  - tetraleaf-exec: `diagonal_rule_classes` takes the factor (f32 always S6's, D3); `DiagonalSettings::damping`,
    `HelmholtzOperator::with_diagonal_damping`, `diagonal_damping`; `HelmholtzFmmBuilder::diagonal_damping`;
    `DEFAULT_DIAGONAL_DAMPING` = S6's; the time rule's two readers (`select`, the waves' level choice) read it.
  - tetraleaf-validate: `Case::diagonal_damping`, `Row::diagonal_damping`; `helmholtz_boxes --diagonal
    off|default|s6|radii|β_t:β_a,…` and a classes line per run; `class_ratios` with the factor.
  - `tools/helmholtz/common.py` `boxes_classes`; `tools/helmholtz/tasks/ch5-1c2-runs.sh`, `ch5-1c2-tables.py`; report
    `tetraleaf-validate/results/helmholtz-ch5-1c2.md`; record `docs/helmholtz/tasks/CH5.1c2.md`.
- Results (Kathleen 688137–688141, 688173, 1 × 40, AVX-512 and `--p2p avx2`; locust 1 × 72; 2,520 runs per
  setting over the three classes, every launch exit 0):
  - The radii's factor and the intermediate e^{Im(k)(0.5|t| + 2a)} miss: W1 500 + 10i, 10⁻⁵, constant, ∇φ 1.58 ε
    (x86) and 1.60 ε (NEON) against 0.10 ε (two more classes on level 5, k a 13.5, p 28); W1@16 500 + 300i, 10⁻⁸, a
    317 ε box under the radii's on AVX-512 and AVX2. S6's factor and the form off are within target everywhere.
  - The strict 1.1 ratio against the form off: S6's factor (today's default) above it in 187 runs (≤ 6.32×, ≤ 0.088 ε
    added); the radii's in 473 (≤ 45.4×). Two M2L studies (locust): W2 500 + 100i at 10⁻⁸, the form off runs level 5
    on the waves, the form on (no class) on RCR, 6× less accurate there (0.015 ε); W1 500 + 3i at 10⁻⁵, level 5's
    classes under S6's factor carry the excess (φ 5×, 0.005 ε).
  - Classes: the radii's 1.37–1.52× S6's per tree, 1.16–1.18× at 10⁻³ to 1.77–1.82× at 10⁻⁸. Times (one setting a
    launch, the four cases that differ most): sum 0.63–0.99× S6's (evaluation 0.47–0.94×, build 1.03–1.42×).
  - Real k: within target on every class; the form 0.94–1.31× the form off (one run per tree and class above 1.1×).
  - CH5.1c's second Also (W1 500 + 10i, 10⁻⁶, ε/100 against ε/1000): the waves' precision under the factor stage's
    tightened degrees binds (levels 4–6 off; level 6, 99 % of the error, with the form); the defaults 0.025 ε.
- Tests: `damping_factors` (ref), `class_bounds_under_a_damping_factor` (tables), `the_damping_factor_of_the_rule`
  (exec, no MPI), `check_diagonal_damping` (`helmholtz_m2l`: radii's classes a superset, more on a level, within
  `DIAGONAL_RATIO` of the form off, 2 threads and P ranks bit for bit), `check_diagonal_damping` (validate,
  `helmholtz_accuracy`), `class_ratios`' case, `common.py selftest`.
- Checks (the M6): fmt; Clippy default, workspace all targets, also `cargo +stable` (1.100) and `--features
  rustfft`; docs `-D warnings`; at opt-level 1 `cargo test` (1,580) and `--workspace` (1,624); every MPI
  executable at 2 and 4 ranks (passed): `helmholtz_fmm` 17.7 / 17.6 s, `helmholtz_m2l` 84.7 / 83.6 s,
  `helmholtz_near` 9.6 / 9.8 s, `helmholtz_yukawa` 78.0 / 57.9 s, with `mpi_exec`, `invariance` and the octree
  examples.
- Decisions: signed off 2026-12-05, "Q1-4 as recommended" (the report's §10; proposal §3.6, §9.1 amended): (1) S6's factor stays the default, the factor an f64 option, proposal §3.6
  amended; (2) the 1.1 ratio, for complex k and for real k (9 real-k runs up to 1.31×, φ at 0.02 ε, on trees CH4.3b2c
  did not run); (3) C_T and C₀ kept; (4) the second Also closed.
- Laplace: not touched (the Helmholtz modules of ref, tables and exec, the validate harness, scripts, documents).
- Follow-ups: none (the recommended answers add no task). Next CH5.2.

## 2026-12-06: CH5.2 Damping-dependent truncation and bound
- Done: `tools/helmholtz/tasks/ch5-2-runs.sh` (stages `smoke`, `weak`, `all`), `ch5-2-tables.py` on `common.py`; report
  `tetraleaf-validate/results/helmholtz-ch5-2.md`; record `docs/helmholtz/tasks/CH5.2.md`. No library change.
- Results (Kathleen 688205, 688212–688216, 688323, 688325, 1 × 40, AVX-512 and `--p2p avx2`; locust 1 × 72 NEON;
  every launch exit 0): today's defaults (CH5.1b's term, S6's factor) within ε and the 100 ε box in all 3,960 runs
  (22 values of k with η ≤ 0.1, Re kD 30–500, Im kD 0.1–50; W1 and W2 at §9.1's N, W1@16, W2 at 10⁵, W3 at 10⁶; both
  densities; D1's six ε), the form off too. Worst ℓ2 0.565 ε (x86) and 0.733 ε (NEON), box 65.5 ε (x86) and 61.6 ε
  (NEON); 222–234 of each tree's 264 runs per class with a level in regime H.
  - The ramp's weak end (Im kD 0.1, 0.3; tightening 1.04×, 3.1×): worst 0.37–0.61 ε, the level of real k; at Im kD
    = 1 (CH5.1b's miss without the ramp, 1.23 ε) 0.10–0.11 ε.
  - A12: W2 at §9.1's N, both densities, six ε, within target, worst box 61.6 ε (the H4 gate's real k: 76.3 ε).
  - B19: the constant density's all-target ℓ2 ≤ 0.547 ε in 1,176 runs, 0.58–4.59× the samples' (∇φ; above 2× in 103
    runs, all ≤ 0.359 ε, mostly the 10⁵-point trees; largest W1@16 500 + 50i, x86).
  - W3 under complex k (first run): worst ℓ2 0.225 ε, box 7.82 ε.
  - The 1.1 ratio (CH5.1c2's reading): above 1.1× in 140, 140 and 116 of 1,320 runs per class (≤ 8.63×), added ≤
    0.088 ε; none above both.
  - W2's references at Re kD = 500 take 3,377 s on Kathleen: 688212 and 688213 reached the 6 h limit; the 11 W2
    launches left per class read NEON's cached references of the same case and grid (10⁻¹⁵ apart).
- Tests: no Rust change; the runs against the f64 direct sum; `ch5-2-tables.py check` (every launch's twelve runs and
  reference line).
- Checks (M6): `cargo fmt --all -- --check`, Clippy (default, `--examples`, `--workspace --all-targets`,
  `+stable`), `cargo doc --no-deps`, passed; at opt-level 1 `cargo test` (1,580) and `cargo test --workspace` (1,624,
  113 ignored), passed; `bash -n`, shellcheck and a dry run (226 launches) of the runs script, `common.py selftest`,
  passed. No MPI script or Laplace runs: no Rust changed.
- Decisions: the report's §9 questions 1–3 signed off 2026-12-06, "Q1-3 as recommended": (1) CH5.2 closed with no
  rule changed, proposal §5.6's last sentence amended (Appendix A line); (2) the references shared across classes
  accepted; (3) the all-target ℓ2 reported beside the samples, not gated (an Also on CH5.3).
- Laplace: not touched (scripts, a report, records).
- Follow-ups: CH5.3's Also (question 3). Next CH5.3.

## 2026-12-06: CH5.3 Gate: complex k against FMM3D
- Done:
  - `tools/fmm3d/run.sh helmholtz`: a complex kD `<x>+<y>i` (the driver's k `x y`, `--kd x --kim y`, names
    `kd<x>+<y>i`); earlier cases' commands unchanged (`DRY_RUN`). `tools/fmm3d/README.md`.
  - `tools/helmholtz/common.py`: `compare_case` (a case from run.sh's file name: real, imaginary, complex kD) and
    `compare_reference` (the crosscheck's reference line), with selftest cases.
  - `tools/helmholtz/tasks/ch5-3-runs.sh` (`smoke`, `grid-low`, `grid-300`, `grid-500`, `worst`, `worst-w2`),
    `ch5-3-tables.py` (`check`, `gate`, `cross`, `time`); report `tetraleaf-validate/results/helmholtz-ch5-3.md`;
    record `docs/helmholtz/tasks/CH5.3.md`.
  - `helmholtz_fmm3d` (example): its log lines through `log_line!`, one write each. Under Open MPI 5 (the M6, locust)
    `eprintln!`'s pieces reached the launch's stdout and cut the table short (3 of 6 M6 launches, every first `worst`
    launch on locust); after the change 6 of 6 clean on locust. `check` reads each case's ε and codes from its log's
    command and flags spliced lines.
- Results (Kathleen 688595–688599, 688655, 688656, AVX-512 and AVX2, ours 4 × 10, FMM3D 40 threads; locust NEON 1 × 72;
  the library's defaults, complex charges and the constant density):
  - The grid (W1 at Re kD 10–500 × Im kD 1–300, three ε): ours within ε in 150 of 150, φ and ∇φ (largest 0.284 ε).
  - FMM3D, R12's region read by Im k: random charges within 2× eps in 130 of 130 (1.13×), outside it up to 4.32×; on
    the constant density its ∇φ misses inside the region in 56 of 130 (up to 62.6×, mostly Re kD ≥ 100), φ within
    2.03×, as under Yukawa (CH2.5).
  - Crosscheck (FMM3D default at 10⁻¹²): 139 of 150 grid case × ε read, all-target ℓ2 ≤ 0.308 ε, worst box ≤ 37.8 ε;
    11 reference-limited, all at Im kD ≥ 100.
  - CH5.2's five worst cases at six ε on three classes: 90 of 90 within ε (0.733 ε NEON, 0.565 ε x86, CH5.2's own
    figures), all-target ℓ2 ≤ 0.687 ε, worst box 86.3 ε over every point (W2 500 + 0.1i, 10⁻⁷; CH5.2's sample-based
    measure 61.6 ε). FMM3D `default` at 10⁻³ on W2 500 + 0.1i killed for memory on Kathleen (188 GB).
  - Times at the same requested ε: ours 0.17× FMM3D default and 0.35× fastker at Re kD = 500 (geometric means).
- Tests: `check_fmm3d_measures` gains complex k (W1 at 2,000 points, 30 + 10i, constant density, defaults, 10⁻⁶):
  the crosscheck equals our all-target error, within ε, ranks' boxes equal. `common.py selftest`.
- Checks (M6): fmt; Clippy default, `--examples`, workspace all targets, `+stable`; docs no warnings; at opt-level 1
  `cargo test` (1,580) and `--workspace` (1,624); after the `log_line!` change Clippy, docs and
  `cargo test -p tetraleaf-validate` (104) again; `helmholtz_accuracy` at 2 ranks (30 s); opt-level 0 one rank 845 s at
  load 20–23 (not comparable with the record). No MPI list: no octree, plan or exec file changed. A self-review by a
  subagent: nothing blocking; its six notes applied (wording, the box measure named, `worst-w2` run, records, docs).
- Decisions: the report's §7, signed off 2026-12-06, "Q1-3 as recommended": (1) the proposal's R12 row and §9.2
  ("Limits", the H5 row) amended for complex k (FMM3D's ∇φ on the constant density); (2) §9.1's record of the worst
  box under complex k, its measure named; (3) the acceptance as read. Appendix A's line added.
- Laplace: not touched (`run.sh`'s Laplace steps unchanged; a validate example's logging, a test case, scripts,
  documents).
- Follow-ups: none new; H5.G after the sign-off and merge.

## 2026-12-07: H5.G Gate (run; H5 kept open for CH5.4 and CH5.5)
- Done: the gate report `docs/helmholtz/gates/H5.md`; the review `docs/reviews/2026-12-06-H5.md` (two read-only passes
  on Fable at medium effort, their high and medium findings checked against the tree and the records, M28 by runs);
  the proposal's corrections C1–C5 (Sections 3.5, 3.6, 5.6, 8, 9, 9.1; Appendix A); the roadmap: CH5.4 and CH5.5
  added, the triage's "Also" lines (CH2.3h, CH7.1, CH9.1, CHA.5, CHA.6, CHA.8, CHA.9, CHA.10), items 18–21 of the
  priority list, the status line, H5's done lines condensed (in full in `git show 4c1d3422:docs/helmholtz/roadmap.md`);
  `tools/roadmap/sync_issues.py` parses it (dry run: H2, H5, H7, H9 to edit).
- Evidence: CH5.1a–c, CH5.2 and CH5.3 merged (#303–#308), each with its report and sign-off; CH5.3's condition met;
  13 `run-tests` runs on `main` since the H2 gate, all green (slowest 20.2 of 45 min); the spikes' `cargo check
  --all-targets` clean at 4c1d3422; Laplace not touched by any H5 task.
- Results (the gate's runs, raw outputs in `fmm-archive/{kathleen,locust,m6}/…/h5-gate*`):
  - M28: W1 at §9.1's N, the constant density, ∇φ at 10⁻⁵ outside ε at Im kD ≈ 6–7: 500 + 7i 1.10 ε on AVX-512
    (Kathleen job 688695), 500 + 6i 1.09 ε and 500 + 7i 1.29 ε on NEON (locust); Re kD 300 within (0.91 ε); W2 and
    W1@16 at 10⁵ points within (0.03 and 0.81 ε).
  - B24: real k's W2 at kD = 500, 10⁻⁷ reads 86.5 ε in §9.1's box measure as defined (Kathleen job 688696, locust).
  - G1: with pruning off W1@16 at 30 + 800i and 30 + 1000i returns NaN (the form on level 2); under the defaults
    30 + 1000i within target (box 12.3 ε).
  - W3 and W4 (sphere, Plummer, clusters) under complex k at 10⁵ points on the M6, `--pruning default`, both
    densities, six ε: 732 runs within ε (ℓ2 ≤ 0.019 ε over all targets, worst box 1.58 ε). A first pass ran with
    `helmholtz_boxes`' pruning off (G2) and was repeated.
- Checks: documents only; no cargo run beyond the spikes' check.
- Decisions: the report's §7, signed off 2026-12-07, every question as recommended: (1) "Keep open (Recommended)";
  (2) "Accept all C1–C5 (Recommended)"; (3) "Accept all (Recommended)"; (4) "CHA.7a, H8, H7 (Recommended)".
- Laplace: not touched (documents).
- Follow-ups: CH5.4, then CH5.5, then H5.G again; the retrospective's changes to `/next-task` and `/milestone-gate`
  (the gate report §8) for the user.

## 2026-12-07: CH5.4a The need over the window, and the term's form
- Done: `ComplexTerm` gains an opt-in field-norm part, `FieldNorm { rate, size }` (s per Im(k) a₀, n per |k| a₀;
  `FieldNorm::MODEL` = 2/√3, 1/√3). S = max(ramp, min(e^{s Im(k) a₀}, n |k| a₀)); `tolerance` takes |k| a₀
  (`degree_for`, `operator::wave_tolerance`). `CH5_1B_COMPLEX` keeps `norm: None`, bit for bit.
  `helmholtz_boxes --complex norm:c,c₂,F,s,n`. `tools/helmholtz/tasks/ch5-4-runs.sh` (smoke, need, scans, window) and
  `ch5-4-tables.py` on `common.py`. Report `tetraleaf-validate/results/helmholtz-ch5-4a.md`. CH5.4 was split into
  CH5.4a and CH5.4b.
- Results (Kathleen jobs 688898, 688899, 688916, 688917, AVX-512; locust, NEON; 746 launches, all exit 0):
  - Need (W1 at §9.1's N and W1@16, constant density, Re kD 100/300/500 × Im kD 3–8, 10, six ε): least f 10–30,
    10–100 and 10–300 by Re kD. It follows min(e^{Im kD}, |k|D/2) except at 500 + 4i (100, AVX-512 W1@16's 10⁻⁸ box)
    and 500 + 7i (300, both classes).
  - Scans (NEON W1@16, Rotation): the default short at ε on 0 of 90 (level, ε) points, the deepest level at +0. In
    the FMM the fine levels add up: W1 500 + 7i at 10⁻⁵ under Rotation reads 0.79 ε at the samples and 1.78 ε over
    all targets. The waves' 28 → 32 on the fine levels (ε_l < 10⁻⁷) brings it to 0.21 ε.
  - Candidate: the model × 1.5 by the plan's rule (s = √3, n = √3/2). Window (Re kD 100–500 × Im kD 3–10, two
    trees, six ε, two classes): 960 of 960 runs within target (worst 0.674 ε, box 27.1 ε); the default 4 misses
    (∇φ up to 1.29 ε, a 113 ε box at 10⁻⁸). Build plus evaluation 1.05–1.07× (indicative).
  - f = 1000 misses at 10⁻³ on NEON W1 Re kD 500, Im kD 6–8 (1.02–1.43 ε) where f = 300 passes. The deepest
    level's diagonal form is involved, which goes to CH5.4b (A19).
- Tests: `tests/helmholtz/degree.rs` (`a_field_norm_term_by_hand`, `complex_degrees_with_the_field_norm`; the
  by-hand complex test over |k| a₀); `tests/helmholtz/plane_wave.rs` (`complex_levels_by_the_field_norm`).
- Checks (M6): fmt; Clippy default, `--examples`, workspace all targets, `+stable`, `--features rustfft`; docs
  `-D warnings`; at opt-level 1 `cargo test` and `--workspace`; the four Helmholtz MPI executables at 2 and 4
  ranks; tetraleaf-exec's `helmholtz` executable at opt-level 0 166 s (load about 5), the new tests 8 s;
  `ch5-4-tables.py selftest`; `shellcheck`; the `--complex norm:` parse's refusals by hand. A self-review by
  a subagent: nothing blocking; its notes applied (the launch count, the 10⁻⁸ box at f = 100, the summary's
  reading, the reproduction lines, the thin margins).
- Decisions: signed off 2026-12-07, "Q1–3 as recommended" (the report's §10): (1) the form and constants as CH5.4b's candidate; (2) the 10⁻³ margin to
  CH5.4b's A19 item; (3) the default unchanged here.
- Laplace: not touched (the Helmholtz degree module, the wave tolerance, the harness, scripts).
- Follow-ups: CH5.4b's line names CH5.4a §8's 10⁻³ margin under its A19 item.

## 2026-12-07: CH5.4b1 The diagonal form at the level's tolerance, and the term's constants again
- Done: CH5.4b split into CH5.4b1 and CH5.4b2 (the user: "Split: b1 form, b2 verify (Recommended)") after
  CH5.4b's first stage found the diagonal form's classes tested at the FMM's ε while the degrees and waves meet
  the complex-k term's ε_l. New, opt-in: `DiagonalTolerance { Fmm, Level }` (`operator_diagonal`,
  `DiagonalSettings::tolerance`); under `Level` `select` and Auto's wave-level choice read `term_tolerance(l)`
  (the waves' tolerance before its 10⁻⁸ floor). The operator's `with_diagonal_tolerance`, the builder's
  `diagonal_tolerance`, `Case::diagonal_tolerance`, `helmholtz_boxes --diagonal level`. `ch5-4-runs.sh` `FORM`;
  `ch5-4-tables.py` modes `form`, `classes`, `alltargets`, `formcost`. Report
  `tetraleaf-validate/results/helmholtz-ch5-4b1.md`.
- Results (Kathleen 689074, 689075, 689088, 689112, AVX-512; locust, NEON; all launches exit 0):
  - A19: with CH5.4a's × 1.5 term the form at ε adds up to 0.216 ε (AVX-512) and 0.542 ε (NEON) over the
    window, above 1.1× and 0.1 ε in 19 and 22 of 480 runs; with f = 1000 1.0–1.4 ε (CH5.4a's f = 1000 miss).
    About half of H5.G's 1.29 ε was the form's.
  - Need with the form at ε_l (504 launches): least f 10–100 (CH5.4a, form at ε: 10–300). The model covers every
    case; `CH5_1B_COMPLEX` alone passes every need run at the samples.
  - Window, the model with the form off and at ε_l: 960 of 960 runs within target (worst ℓ2 0.316 ε, box
    65.5 ε at AVX-512 W1@16 500 + 3i, 10⁻⁸: 12.5 ε with the form off); the form at ε_l adds ≤ 0.004 ε.
  - Over all targets (not gated): the model 1.05–1.09 ε in 3 NEON W1 runs at 300 + 8–10i, 10⁻³ (degrees, the
    same with the form off); `CH5_1B_COMPLEX` up to 2.07 ε; CH5.4a's × 1.5 ≤ 0.44 ε at 1.01–1.06× the cost (indicative).
  - The form at ε_l over the form off: 0.82–0.95× build and evaluation (indicative).
- Tests: `tests/helmholtz/diagonal.rs` `the_form_at_the_levels_tolerance` (classes against
  `diagonal_rule_classes` at ε_l; subset of those at ε; fewer on a damped level; real k, a named tolerance and
  the setter order unchanged).
- Checks (M6): fmt; Clippy default, `--examples`, workspace all targets, `+stable`, `--features rustfft`; docs
  `-D warnings`; at opt-level 1 `cargo test` (1,584 passed) and `--workspace` (1,628); the Helmholtz MPI
  executables and `mpi_exec`, `mpi_threading`, `invariance` at 2 and 4 ranks; tetraleaf-exec's `helmholtz`
  executable at opt-level 0 165 s (load about 5; CH5.4a 166 s), the new test about 10 s; `ch5-4-tables.py
  selftest`; `shellcheck`.
- Decisions: questions for sign-off in the report's §11: (1) the model with the form at ε_l as CH5.4b2's
  candidate (or CH5.4a's × 1.5); (2) the form's tolerance part of the candidate; (3) the default unchanged here. Signed off 2026-12-07, the
  user: "Q1-3 as recommended".
- Laplace: not touched (the Helmholtz diagonal form and operator, the harness, scripts).
- Follow-ups: CH5.4b2 (its line names the candidate and the form at ε_l; plan `docs/helmholtz/tasks/CH5.4b2.md`,
  the wip branch `tbetcke/h-ch5-4b2-wip` takes the signed-off constants); the all-target ℓ2 reported on its stages.

## 2026-12-08: CH5.4b2 The term's verification and the default
- Done: CH5.4b1's signed-off candidate made complex k's default: `CH5_4B_COMPLEX` (CH5.1b's ramp with
  `FieldNorm::MODEL`) as `DegreeRule::CALIBRATED`'s complex term, `HelmholtzFmmBuilder`'s `diagonal_tolerance`
  `Level`; `DegreeRule::CH5_1B` keeps the old rule; `helmholtz_boxes --diagonal fmm`, `--rule ch5-1b` in
  `helmholtz_boxes` and `helmholtz_accuracy`; `default_builder` names `Fmm`; CH5.1c1's pair units pinned to
  `CH5_1B`. `ch5-4-runs.sh` stages `ends`, `random`, `ch51b`, `weak`, `time` with each rule's form named;
  `tools/helmholtz/tasks/ch5-4b2-tables.py` on `common.py`. Report `tetraleaf-validate/results/helmholtz-ch5-4b2.md`.
- Results (Kathleen 689337, 689411, 689336, 689431, 689445; locust; binary frozen at 61b2bccd; every launch exit 0):
  - Within target on AVX-512, AVX2 and NEON: the window on AVX2 (480 of 480), the ends (Im kD 1, 2.5, 500,
    1,000), random charges, CH5.1b's runs (660 of 660 per class), CH5.2's weak cases (AVX-512, NEON), but W1 at
    30 + 1000i: NaN under the old and the new default (the form on level 2 at k a = 6.49), CH5.5's.
  - The candidate nowhere worse than the old default (5 boxes +0.01 ε); the old default's W1@16 box at Im kD
    1,000, 10⁻⁸ is 130–145 ε (outside 100 ε; the H5 gate ran 10⁻⁶ only), the candidate's 62 ε.
  - A19: the form at ε_l adds ≤ 0.006 ε on every class and stage. Over all targets (not gated): the candidate
    1.01–1.09 ε in 3 NEON runs, the old default up to 1.80 ε (10 runs on the same grid).
  - Cost (B26, A B B A, random charges): 1.00–1.10× in geometric mean per ε and class (per case ≤ 1.21×), in the
    evaluation; below the crossover (the form's tolerance alone, 100 + 2.5i and 500 + 2.5i) 0.98–1.06×.
- Tests: `tests/helmholtz/degree.rs` `the_default_complex_term` (crossings at Im kD 3.6/3.7, 500 + 5i/6i, 30 + 1000i/
  100i; equal to `CH5_1B` below), `complex_degrees_*` on the new default; `tests/helmholtz/diagonal.rs`
  `the_time_rule_at_the_levels_tolerance` (Auto's choice under `Level`; a level that keeps its waves under `Level`
  and takes the form under `Fmm`) and `the_form_in_f32_at_the_levels_tolerance` (D3's floor read on ε_l);
  `check_complex_pruning_default` (2 and 4 ranks) on the new term and `Level`.
- Checks (M6): fmt; Clippy default, `--examples`, workspace all targets, `+stable`, `--features rustfft`; docs
  `-D warnings`; at opt-level 1 `cargo test` (1,587 passed) and `--workspace` (1,631); `run-mpi-tests.sh` at 2 and 4
  ranks; tetraleaf-exec's `helmholtz` executable at opt-level 0 204 s (load 11–15); `ch5-4b2-tables.py selftest`;
  `shellcheck`. CI green. Self-review: nothing blocking; minor findings fixed (plan, "Open questions").
- Decisions: the report's §12 signed off 2026-12-08, "Q1-3 as recommended": (1) the default (the term and
  `Level`); (2) proposal §3.5, §3.6 and §5.6 amended inline, Appendix A's line; (3) the verified range, W1 at
  30 + 1000i left to CH5.5.
- Laplace: not touched (tetraleaf-exec's `helmholtz` module and tests, tetraleaf-validate, scripts); `mpi_exec`,
  `mpi_threading`, `invariance` pass at 2 and 4 ranks.
- Follow-ups: CH5.5 (its line's Also: the NaN under the defaults at W1 30 + 1000i). `helmholtz_accuracy` (form's tolerance) and `helmholtz_fmm3d` (rule) cannot name the old default:
  added by the first task that needs it (report §11).

## 2026-12-08: CH5.5 Complex k's f64 range on the diagonal form's levels
- Done: the H5 gate's G1 (and CH5.4b2's Also, W1 at 30 + 1000i under the defaults) traced to two underflows of
  e^{iz}, z = k̂|t|, in `tetraleaf_ref::helmholtz::diagonal`: the bound's Hankel term read −∞, so E its floor C₀ u and
  the rule took the 25 classes of level 2 with Im z > 745 (true E ≈ 10¹⁸⁸); the transfer series formed hₗ from e^{iz}
  (0) times e^{Im z} (∞), NaN. From Im z = 600 (`DAMPING_FACTORED_FROM`) the bound keeps e^{−Im z} in log space and
  the series starts from e^{i Re z} (`dd::hankel_damped`); below it both as before, bit for bit. No API, default,
  convention or Laplace path changed. `tools/helmholtz/tasks/ch5-5-runs.sh` (`g1`, `ends`), `ch5-5-tables.py` (`runs`,
  `same`) on `common.py`. Report `tetraleaf-validate/results/helmholtz-ch5-5.md`.
- Results (the M6, `main`'s and the branch's `helmholtz_boxes`, accuracy only):
  - G1 (W1@16, 30 + 700i, 800i, 1000i, pruning off, the form by default, the radii's factor, off; six ε): 54 of 54
    within target on the branch (worst ℓ2 0.028 ε, box 71 ε), 29 NaN on `main`; S6's factor takes no class, the
    radii's all 34 on levels 2–3 with the form-off errors.
  - CH5.4b2's ends at Im kD 500 and 1,000 (W1, W1@16, Re kD 30–500, the defaults; every run on record that can reach
    Im z ≥ 600): 15 of 16 launches the same as `main` in every cell but times; W1 at 30 + 1000i NaN on `main`, within
    target now (2.9·10⁻⁵ ε); every run within target (worst ℓ2 0.114 ε, box 62 ε).
- Tests: tetraleaf-ref `bound.rs` (`the_hankel_term_at_strong_damping`, `the_bound_at_strong_damping`, against
  `tetraleaf_math::radial::hankel_h`), `transfer.rs` (`the_damped_hankel_functions_at_the_threshold`,
  `the_transfer_function_at_strong_damping`); tetraleaf-tables `the_bounds_and_tables_at_strong_damping`; tetraleaf-exec
  `the_rule_at_strong_damping`, `helmholtz_m2l`'s `check_diagonal_range` (kD = 30 + 1000i on the sphere, four settings,
  finite and within 10 ε of the direct sum, 2 threads and one rank bit for bit; NaN before the fix under the defaults
  with 32 points per leaf named, at free form costs and with pruning off, shown by hand). CI's first run failed on x86
  (the library's leaf size gave no level 2); the leaf size is named since.
- Checks (the M6, load 18–30): fmt; Clippy default, `--examples`, workspace all targets, `+stable`; docs
  `-D warnings`; at opt-level 1 `cargo test` (1,593 passed) and `--workspace` (1,637); `run-mpi-tests.sh` at 2 and 4
  ranks (15 executables); `print_the_hashes` the same on `main`; the ignored `the_bound_on_the_fmms_levels`;
  `ch5-5-tables.py selftest`; `shellcheck`. Opt-level 0, one rank: `helmholtz` 279 s (CH5.4b2 204 s at load 11–15),
  `helmholtz_m2l` 1,762 s (opt-level 1: 83 s). Self-review by a subagent: nothing blocking; its findings applied (the
  check's level 2 and farthest class asserted, the transfer test at max |cₗ|, the radii caveat, the record).
- Decisions: questions for sign-off in the report's §8: (1) the proposal's §3.6 "Complex k", §3.5 and §5.6 sentences
  and Appendix A amended to the fix; (2) "sent to RCR" (nothing refused) and the Also's W1 at §9.1's N by the M6 run,
  the test taking the defaults' route on a smaller tree. Signed off 2026-12-08, the user: "Q1-2 as recommended";
  proposal §3.5, §3.6 and §5.6 amended inline, Appendix A's line.
- Laplace: not touched (`tetraleaf-ref`'s Helmholtz diagonal module; tests; scripts); `mpi_exec`, `mpi_threading`,
  `invariance` pass at 2 and 4 ranks.
- Follow-ups: none; H5.G again next.

## 2026-12-08: H5.G Gate (second run; H5 closed)
- Done: the gate report's §0 (`docs/helmholtz/gates/H5.md`, the first run's §1–§8 unchanged); the review
  `docs/reviews/2026-12-08-H5.md` (two read-only passes on Fable at medium effort; every medium and medium-low finding
  checked against the tree, the records, the archived outputs or a run); the proposal's corrections C6 (Sections 3.5
  and 5.6 rewritten to the default as it stands) and C7 (Section 9.1's third measure), with one Appendix A line; the
  roadmap: H5.G ticked, CHA.15 added (item 19), the triage's "Also" lines (CH9.1, CH6.1i, CH2.3h, CH7.1, CHA.5–CHA.10),
  items 19–22 of the priority list, the status line, H5's CH5.4–H5.G lines condensed (in full in `git show
  3b4a1554:docs/helmholtz/roadmap.md`); `tools/roadmap/sync_issues.py --check` parses it (H5 to edit and close, H7 and
  H9 to edit). `tools/helmholtz/tasks/h5-gate2-runs.sh` (stages `fmm3d-neon`, `fmm3d-x86`, `boxes`).
- Evidence: CH5.4a, CH5.4b1, CH5.4b2 and CH5.5 merged (#310–#313), each with its report and sign-off; five `run-tests`
  runs on `main` since the first run, all green (slowest 20.6 of 45 min); the spikes' `cargo check --all-targets`
  clean at 3b4a1554; Laplace not touched by any H5 task.
- Results (accuracy only; raw outputs in `fmm-archive/{locust,kathleen}/runs/h5-gate2/` and `fmm-archive/m6/h5-gate2/`):
  - FMM3D beside ours under the library's defaults (every point against FMM3D at 10⁻¹², six ε, the constant density):
    NEON (locust, 1 × 72) on W1 500 + 7i, 300 + 10i, 300 + 30i, 500 + 100i and W2 500 + 0.1i; AVX-512 (Kathleen job
    689590, node-c11a-050, 4 × 10) on W2 500 + 0.1i, W1 500 + 7i and W1 30 + 1000i. Every case within ε: at most
    0.55 ε over every point, worst box 86.3 ε (W2 500 + 0.1i, 10⁻⁷, CH5.3's); the first run's W1 500 + 7i at 10⁻⁵
    0.007 ε (was 1.10 and 1.29 ε); W1 at 30 + 1000i finite on x86 (B29); CH5.4b2's NEON "all targets" 1.01–1.09 ε
    read 0.35–0.37 ε over every point (B27). FMM3D default at 10⁻³ on W2 500 + 0.1i (about 189 GB) was OOM-killed on
    Kathleen's 192 GB node; it ran on locust.
  - W3 and W4 under complex k at 10⁵ points on the M6 (the first run's matrix, `--pruning default`): 732 of 732 runs
    within ε (ℓ2 ≤ 0.019 ε over every point, box ≤ 1.20 ε), none worse than under the old default, 623 identical.
- Checks: documents and one shell script (`shellcheck` clean); the spikes' check; no other cargo run.
- Decisions: the report's §0.8, signed off 2026-12-08, every question as recommended: (1) "Close H5 (Recommended)";
  (2, 3) "Accept all (Recommended)"; (4) "CHA.15 pin+checks first (Recommended)"; (5) "Yes, separate PR
  (Recommended)".
- Laplace: not touched (documents, a script).
- Follow-ups: the skills PR (both runs' retrospectives, `gates/H5.md` §8 and §0.9); then `/next-task` → CHA.15.

## 2026-12-08: CHA.15 One toolchain, the device harnesses type-checked, the harness defaults held under damping
- Done: (1) a root `rust-toolchain.toml` (1.99.0, clippy, rustfmt) that every CI job reads (a "Toolchain pin" step
  before `dtolnay/rust-toolchain@master`, nine jobs in four workflows), `tools/kathleen/env.sh` and `tools/gh200/env.sh`
  read for `RUSTUP_TOOLCHAIN` (no fallback version; `setup.sh` and the scripts that source them from elsewhere pass
  `TETRALEAF_REPO_ROOT`), and rustup reads on the M6; the bump procedure in root `CLAUDE.md`; `cargo-upgrades` pinned
  at 3.1.0 in the weekly check. (2) `cargo check -p tetraleaf-validate -p tetraleaf-bench --all-targets --features cpu`
  in `run-tests-kernels`. (3) `check_defaults_damped` in `tests/helmholtz_accuracy.rs`: `Case::defaults` bit for bit
  against `HelmholtzFmmBuilder::new` at W1n 20,000, 100 + 10i (the form tolerance), W1n 50,000, 60 + 300i and Yukawa
  W1n 50,000, κD = 300 (the pruning; Yukawa with gradients, whose bits alone the pruning changes there), each with
  `Case::new`'s value of its setting shown to give other bits. Record
  `docs/helmholtz/tasks/CHA.15.md` ("Results").
- Tests: the new check, within ε of the direct sum; two slips of G2's kind (`Case::defaults` with `Case::new`'s
  pruning, or its form tolerance) each fail it. The roadmap's 30 + 3i reaches neither setting. The first cases chosen on
  the M6 failed under x86's 256-point leaves and costs, emulated on the M6 (self-review); the final ones reach their
  settings on NEON and under AVX-512's and AVX2's emulation. Cost: +4.2 s at opt-level 1 (CI). At opt-level 0, +136 s
  (+23 %) for a version that still ran gradients on all three cases; the final one was not timed cleanly (the M6's
  load rose to 26 during its run).
- Checks (the M6, load 2–3): fmt; Clippy default, `--examples`, workspace all targets, validate with `--features cpu`;
  docs `-D warnings`; the new type-check; at opt-level 1 `cargo test` (1,593 passed) and `--workspace` (1,637);
  `shellcheck` on every changed script (no new finding); both `env.sh` sourced from the root, through `setup.sh`'s path,
  under POSIX sh and from another directory (fails as meant). Kathleen and locust: `sync.sh`, then `remote.sh` gives
  rustc 1.99.0 through the pin. Pending: CI on the PR (every job on 1.99.0, the kernels job's time, the check on x86).
  Self-review by a subagent: two blocking findings (x86 reach, the record) and the env.sh callers fixed.
- Decisions: the pinned version signed off at the plan, 2026-12-08 (the user: "1.99.0 (Recommended)").
- Laplace: not touched (CI files, scripts, docs, one Helmholtz validate test); no timed machine's compiler changes.
- Follow-ups: none. With the pin, the M6's `cargo +stable clippy` before a push is no longer CI's check.

## 2026-12-08: CHA.7a1 The Helmholtz cost models and V rule out of `helmholtz/fmm.rs`
- Done: CHA.7a split into CHA.7a1 (these moves) and CHA.7a2 (`build` in named steps). The near rules' cost
  models (`VCosts`, `WxCosts`, their eight constants, `V_P2P_POTENTIAL_SHARE` and the nine cost and crossover
  functions, `per_box_crossover`) moved to `helmholtz/costs.rs`, the V rule's counting (`leaf_v_shapes`,
  `PlanBuffers`, `v_rule`, `v_group`) to `helmholtz/near.rs`: 551 lines, the items' text unchanged but for
  `pub(super)` on the private ones and eight reference-style link definitions (`/// [`X`]: super::X`) where a
  link needs a path from the new module; the public items re-exported from `helmholtz::fmm`, so every path
  stays (rustdoc's item lists of `helmholtz` and `helmholtz::fmm` the same, but for redirect pages).
  `helmholtz/fmm.rs` 3,472 → 2,927 lines. `tools/helmholtz/tasks/cha-7a1-check.py` checks the move. Review
  2026-12-03, C12.
- Tests: none new (moves). The check script passes on the branch and fails on each of six mutations
  (a changed constant, a dropped and a duplicated item, an added statement, a further `pub use`, a missing
  re-export).
- Checks (the M6, load 2–3): fmt; Clippy default, `--examples`, workspace all targets, tetraleaf-exec all
  targets with `rustfft`; docs `-D warnings`; at opt-level 1 `cargo test` (1,593 passed) and `--workspace`
  (1,637); `run-mpi-tests.sh` at 2 and 4 ranks (15 executables, the four Helmholtz FMM
  executables and `invariance` among them; `helmholtz_m2l` 92 and 110 s), all passed; the check script. No test added, so no debug-time figure. Self-review by a subagent: nothing
  blocking; its three holes in the check script closed.
- Decisions: at the plan, 2026-12-08, for CHA.7a2: the steps in `helmholtz/fmm/build.rs`, not `pipeline.rs`
  (the user: "helmholtz/fmm/build.rs (Recommended)"); the merge of `agree`, `Calls` and `delegate!` with
  Laplace's moved to CHA.7 (the user: "Defer the merge to CHA.7 (Recommended)"), an Also on CHA.7.
- Laplace: not touched (no Laplace file in the diff).
- Follow-ups: CHA.7a2 (roadmap), next.

## 2026-12-09: CHA.7a2 `HelmholtzFmmBuilder::build` in named steps
- Done: `build` (923 lines) cut into eleven crate-private steps in `helmholtz/fmm/build.rs`, in its order:
  `agree_settings`, `tree`, `routes`, `levels`, `near_prices`, `first_plan` (on `plan_on`, which both second plans
  share), `plan_shapes`, `operator`, `yukawa_chosen`, `tables`, `replan_after`; `build` now 129 lines (the clock,
  the steps, the evaluator, the coordinates, the `HelmholtzFmm`). Statements kept as written, each collective in
  its order on every rank; the closures became step fields and methods (`wave_degree` a vector, computed once);
  two helpers (`reduced`, `summed_v_shapes`). No public item changed. Review 2026-11-24, L1; CHA.7a done.
  Record `docs/helmholtz/tasks/CHA.7a2.md` ("Results").
- Tests: none new (no value changes). `helmholtz_accuracy`'s checksums against `main`'s binary
  (`tools/helmholtz/tasks/cha-7a2-runs.sh`, `cha-7a2-compare.py`; W1 real k under the defaults and the near rules
  off and on, the V rule after the plan, Yukawa with Chosen and pruning, complex k, W2 constant and W3):
  every cell but the times and memory equal, the M6 at 1 and 2 ranks × 1 and 2 threads (18 outputs, 78,246
  cells) and Kathleen at 1 × 40 and 40 × 1 (job 689757, 18 outputs, 39,140 cells), with both second plans and
  the pruning firing on each machine.
- Checks (the M6, load 20–42 from these runs and other work): fmt; Clippy default, `--examples`, workspace all
  targets, tetraleaf-exec all targets with `rustfft`; docs `-D warnings`; at opt-level 1 `cargo test` (1,593
  passed) and `--workspace` (1,637); `run-mpi-tests.sh` at 2 and 4 ranks, every executable passed (`mpi_exec`,
  `helmholtz_m2l` and `helmholtz_yukawa` at 4 ranks timed out at the script's default 300 s under that load and
  passed on a rerun with `RUN_TIMEOUT=1800`: 168, 157 and 142 s); `shellcheck` on the runs script. No test
  added, so no debug-time figure. Self-review by a subagent: no bit difference; the comparison's two gaps
  (Chosen's second plans uncounted, the cost models' columns skipped) closed.
- Decisions: none (the file and the deferral to CHA.7 signed off at CHA.7a1's plan).
- Laplace: not touched (no Laplace file in the diff).
- Follow-ups: an Also on CHA.10 (`helmholtz_accuracy`'s oracle lines in one write: Open MPI 5 spliced them
  into 7 of 18 outputs on the M6). Next: H8 (item 21), CH8.0 first.

## 2026-12-09: CH8.0a The node window
- Done: CH8.0 split into CH8.0a–d (the user: "a–d as proposed (Recommended)"). A crate `tetraleaf-node`: `Node` (the
  communicator of `split_shared`) and `NodeWindow<T>`, `len` values of a sealed `Plain` type in one
  `MPI_Win_allocate_shared` window, zeroed and filled by the node's leader, read by every rank as `&[T]` after
  `MPI_Win_sync`, the node's barrier and `MPI_Win_sync` in a passive epoch, freed by `MPI_Win_free` in `Drop` (a
  collective over the node; it checks finalisation and the calling thread first); the length, the leader's size,
  alignment and the unified memory model agreed over the node, so an error is every rank's or none's. Reads go
  through a guard (`NodeWindow::read`, `WindowRead`) counted process-wide; a delete callback on `MPI_COMM_SELF`,
  which `MPI_Finalize` calls first, aborts the process if a guard is alive, and a read begun after it panics (the
  user, on #319: "Yes, add the runtime guard to #319"; a `Universe`-borrowing window not taken). FFI through rsmpi's `mpi::ffi` (no new dependency), `unsafe` in `src/window.rs` alone
  (`deny` in the package), root `CLAUDE.md`'s rule amended. The design of CH8.0b–d in `docs/design/node-tables.md`
  (lifetime per build, protocol, packing per family, the tables' owner type, memory per node, the signatures'
  writable window for CH8.0c, Laplace left out with the reason). Record `docs/helmholtz/tasks/CH8.0a.md`.
- Tests: `tetraleaf-node/tests/node_window.rs` (one MPI test; failures agreed): every `Plain` type, lengths 0, 1,
  1,000, 2²⁰ + 3 against private copies bit for bit (NaNs and signed zeros by bits), `fill` once per node, several
  windows at once in both drop orders, the agreed errors, readers on 4 threads, the read after finalisation.
  `tests/finalize_guard.rs`: a singleton child with a guard alive at `MPI_Finalize` dies by `SIGABRT`, one without
  exits cleanly; a mutation (no abort) failed it, the child reading freed memory. The M6 at
  1, 2, 4, 6 ranks; Kathleen 80 ranks on 2 nodes, 40 per node (jobs 689832, node-c11b-[035,042]; 689842,
  node-c11a-[082,088], after the self-review's changes; 689910, node-c11a-[053,056], with the guard) and at 2;
  `finalize_guard` on Kathleen's Open MPI 4.1.6, job 689909. A mutation (no `fill`) failed on both ranks.
  Debug time: 3.8 s at one rank, opt-level 0 (the M6, load 5–7).
- Checks (the M6, load 5–7): fmt; Clippy default, `--examples`, workspace all targets (again after the self-review);
  docs `-D warnings`; at opt-level 1 `cargo test` (1,595 passed) and `--workspace` (1,639), on the test before the
  self-review's additions, which ran at 1, 2, 4 and 6 ranks after it; `run-mpi-tests.sh` for `node_window` at 2, 4,
  6; `cargo deny --locked check licenses`; no `fftw-sys` in the default graph. Self-review by a subagent: one blocking
  finding (a read after `MPI_Finalize` reached freed memory from safe code), fixed and tested, its residue (a
  finalisation concurrent with a read) closed by the run-time guard; five non-blocking findings fixed or answered.
- Decisions: at the plan, 2026-12-09: the FFI in a new crate (the user: "New crate (Recommended)"), a window per FMM
  build freed when the FMM drops (the user: "Per FMM build (Recommended)"), Laplace's tables left out (the user:
  "Leave out, with reason (Recommended)"). On #319, 2026-12-09: the run-time guard (the user: "Yes, add the runtime
  guard to #319"). The `unsafe` exception (question 1), signed off 2026-12-09 on #319 as recommended (the user:
  "Q1 signed off as recommended, merge when green").
- Laplace: not touched (a new crate nothing depends on; the root manifest's member lists).
- Follow-ups: CH8.0b (roadmap), next; CH8.0c's *Done when* now names the signatures' writable window and its
  alternative.

## 2026-12-09: CH8.0b The M2L families' tables per node
- Done: `HelmholtzFmmBuilder::node_tables(NodeTables::PerNode)` (default `PerRank`): Dense, Batched and Classes built by
  the node's leader and read by every rank of the node from one `tetraleaf-node` window per family
  (`HelmholtzOperator::build_tables_on_node`, the private `helmholtz/node_tables.rs`); tetraleaf-tables holds a level's
  values as `SharedValues` (an `Arc<Vec>` or a caller's `ValuesHolder`; `from_shared`, `level_values`), MPI-free; tetraleaf-node
  gains the owned read guard `NodeWindow::read_arc`/`SharedRead` (no new `unsafe` block) and aborts on a window dropped while
  its thread panics. The dense budget under `PerNode` is `min(dense_budget, dense_node_budget)`, undivided; `node_tables`
  agreed in the build's step 2 (`HelmholtzFmmError::NodeTables`). `helmholtz_accuracy --node-tables`, `--dense-node-budget`.
  Record `docs/helmholtz/tasks/CH8.0b.md`; report `tetraleaf-validate/results/helmholtz-ch8-0b.md`.
- Tests: `tetraleaf-tables/tests/helmholtz/shared.rs` (each family from held copies bit for bit, f32 and f64, Yukawa);
  `tetraleaf-exec/tests/helmholtz_node.rs`, a new MPI executable (per node against per rank, every output's bits, the
  one-rank FMM, the budget per node, ranks that disagree), on the M6 at 1, 2, 4, 6 ranks and Kathleen at 2 nodes × 40 (job
  689973); `node_window`'s owned guard, `finalize_guard`'s owned and panicking children; `check_node_tables` in
  `helmholtz_accuracy.rs`. Mutations: no fill (both ranks fail), an uncounted owned guard and no abort while panicking
  (`finalize_guard` fails). Kathleen 40 × 1 and 1 × 40 (job 689972): under `--m2l batched` the finest level (331 MB at
  kD = 100, 531 MB at kD = 500, W1, 10⁻⁶) per node where per rank sends it to Rotation, bit for bit 1 × 40; under the
  defaults no matrix level on W1 at 10⁻³ to 10⁻⁸ (no window). `print_the_hashes` the same on `main` and the branch.
- Checks (the M6, load 20–35 from other work): fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`;
  `cargo deny --locked check licenses`; no `fftw-sys`; at opt-level 1 `cargo test` (1,603 passed) and `--workspace`
  (1,647); `run-mpi-tests.sh` at 2 and 4 ranks (see the PR). Self-review by a subagent: no blocking finding; six fixed
  (the agreement of `node_tables`, the fill's checks, the abort while panicking, the budget docs, two table levels required,
  the runs' tables flag a run without a matrix level), the leader's transient copy left to CH8.0d.
- Decisions: at the plan, 2026-12-09, all four as recommended: the waves and RCR budgets per rank, the roadmap and
  `node-tables.md` §1 corrected (the user: "Per rank, correct (Recommended)"); the exponential M2L's tables per rank (the
  user: "Leave per rank (Recommended)"); the dependency and the owned guard (the user: "Owned guard + dependency
  (Recommended)"); the budget undivided (the user: "min(per-rank, node), undivided (Recommended)").
- Laplace: not touched (no Laplace file; the tables crate's Helmholtz modules and a new one).
- Follow-ups: an Also on CH8.0c (the RCR budget per rank) and on CH8.0d (the settings where the windows bind, since the
  defaults run none on W1). Next: CH8.0c.

## 2026-12-09: CH8.0c1 The diagonal form's tables per node
- Done: CH8.0c split into CH8.0c1–c3 (the user: "c1 diag, c2 sigs, c3 RCR (Recommended)"). Under
  `NodeTables::PerNode` the diagonal form's transfer functions and conversions are one copy per node: every rank chooses
  the levels and classes alike (`diagonal::choose`, split from the build), the node's leader builds them, one window of
  `Complex<T>` holds every chosen level's classes and one of `T` the distinct conversions (`node_tables.rs`'s
  `diagonal_per_node`), every rank reads them (`DiagonalM2l::from_shared`, `Conversions::from_shared`, values as
  `SharedValues`). `tetraleaf-node`'s `Plain` for `num_complex::Complex<f32>`/`<f64>` (dependency num-complex). Under
  `PerNode` a level's conversions count once per node against the signature budget undivided, the rest of its scratch
  against the rank's share (`with_diagonal_tables_budget`, `scratch_shape_without_tables`). `helmholtz_accuracy
  --diagonal-budget`, the diagonal tables' bytes in the column "M2L", the scratch table per node. Record
  `docs/helmholtz/tasks/CH8.0c1.md`; report `tetraleaf-validate/results/helmholtz-ch8-0c1.md`.
- Tests: `tetraleaf-tables/tests/helmholtz/diagonal_shared.rs` (from held copies bit for bit: samples, values, the pair,
  S → F, F → R, both builds, f32 and f64; wrong lengths refused); `diagonal_level.rs` (the scratch without the tables);
  `print_the_hashes` with the diagonal form's tables, the same before and after; `node_window` with the complex types;
  `helmholtz_node`'s diagonal cases (direct; interpolated in f32 and at 2 threads; the library's defaults with the leaf
  size and costs named) and `check_diagonal_wiring`; the operator test `the_conversions_once_per_node`;
  `check_node_tables`' diagonal case. The M6 at 1, 2, 4, 6 ranks; Kathleen 2 × 40 (job 690065; 690030 failed the defaults
  case, vacuous on AVX-512's two-level tree, fixed by naming what reads the machine class). Mutation: no transfer functions
  copied, both ranks fail. Kathleen 40 × 1 and 1 × 40 on W1 at kD = 500, 1000, 10⁻⁶ (job 690029): per node = per rank
  = 1 × 40 bit for bit at the same levels; 130 MB and 499 MB per node against 5.2 and 20.0 GB; no level changed (kD =
  1000's levels 2–3 bound by their signatures, 224 and 400 MiB a rank against 205 MiB).
- Checks: the M6 (load 2–4): fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`;
  `cargo deny --locked check licenses`; no `fftw-sys` or rustfft in the default graph; at opt-level 1 `cargo test` (1,608
  passed) and `--workspace` (1,652); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 executables passed (`helmholtz_node` 6.9
  and 4.5 s); `helmholtz_node` and `node_window` at 1, 2, 4, 6; `print_the_hashes` equal before and after. Debug time of
  `helmholtz_node` at one rank, opt-level 0: 70.4 s (load 3–4), above tetraleaf-exec's minute (CH8.0b: 42.4 s), flagged
  in the PR. Self-review by a subagent: no code defect; the builder's wiring check added, stale docs fixed.
- Decisions: at the plan, 2026-12-09, all as recommended: the split; tetraleaf-node depends on num-complex (the user:
  "node depends on num-complex (Recommended)"); the conversions once per node (the user: "Once per node
  (Recommended)"). No question for sign-off.
- Laplace: not touched (no Laplace file; the tables crate's Helmholtz diagonal modules).
- Follow-ups: an Also on CH8.0d (the leader's second copy in a table store). CH8.0c2 next (its Also, the parallel fill,
  stands: the leader's serial build kept the 9.5–9.9 s at 40 × 1).

## 2026-12-10: CH8.0c2a The coarse levels' signatures per node
- Done: CH8.0c2 split into CH8.0c2a–b (the user: "c2a sigs, c2b fill (Recommended)"). `tetraleaf-node`'s `NodeBuffer<T>`
  (`Node::buffer`): each rank of the node a segment of its own in one `MPI_Win_allocate_shared` window (contiguous,
  checked), written in a collective `write` (sync, barrier, sync around the rank's own segment), read through a counted
  borrowed guard; new `unsafe` in `src/window.rs` under CH8.0a's exception, the crate's rule amended. Under
  `NodeTables::PerNode` every diagonal level's source signatures are formed once per node (`helmholtz/node_signatures.rs`):
  each source with a diagonal pair owned by one holding rank of the node (balanced, assigned at build on the final plan),
  its signature formed into the owner's segment at every level call, the targets reading the owner's; a level takes the
  form where its conversions and the node's union of its sources' signatures fit the signature budget per node
  undivided. `HelmholtzFmmBuilder::signatures_per_rank` (doc-hidden measurement setting); the deciding settings agreed in
  step 1. `helmholtz_accuracy --signatures rank|node`. Record `docs/helmholtz/tasks/CH8.0c2a.md`; report
  `tetraleaf-validate/results/helmholtz-ch8-0c2a.md`.
- Tests: `node_window`'s buffer cases (segments of different lengths, one empty, three writes read back by every rank, on
  threads, too large, after finalisation) at 1, 2, 4, 6 ranks; `finalize_guard`'s buffer child; the operator test
  `the_signatures_once_per_node` (exact sizes); `helmholtz_node`'s `check_signatures` (per node = per rank =
  `signatures_per_rank` = one rank bit for bit; the shares sum to the node's unions), `check_signature_budget` and the
  disagreement of the signature settings, at 1, 2, 4, 6 ranks on the M6 and 2 × 40 on Kathleen (job 690118; after the
  self-review's fixes job 690126, and `node_window` job 690127); `check_node_tables` in `helmholtz_accuracy.rs`. Mutation (signatures read at the reader's
  own segment): both ranks failed. Kathleen 40 × 1 (job 690119), W1 at 10⁻⁶: at kD = 1000 levels 2–3 back on the form,
  12.93 s per evaluation against 53.41 s per rank (A B B A medians), checksum = 1 × 40's; kD = 500 2.58 s against 3.57 s.
- Checks: see the PR (the M6: fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; `cargo deny`;
  `cargo test` and `--workspace` at opt-level 1; `run-mpi-tests.sh` at 2 and 4 ranks). Debug time of `helmholtz_node` at
  one rank, opt-level 0: 94.7 s (CH8.0c1: 70.4 s), above tetraleaf-exec's minute, flagged in the PR. Self-review by a
  subagent: nothing blocking; fixed the per-rank signature store still sized at build (about 400 MiB a rank at 40 × 1),
  the MPI budget and disagreement checks, `node_window` at 2 × 40, the record; nits fixed (a write counted as a guard, no
  buffer without a form level, the budget's value agreed) or recorded (the buffer may exceed the largest level's union,
  `Unshared` panics, 64-byte alignment not checked).
- Decisions: at the plan, 2026-12-09, all as recommended: the split; `NodeBuffer` as proposed (the user: "NodeBuffer as
  proposed (Recommended)"); every diagonal level, balanced owners, a measurement setting (the user: "Every diag level,
  balanced (Recommended)"); the conversions and signatures once per node (the user: "Conversions + sigs per node
  (Recommended)"). No question for sign-off: the barrier costs less than the form saves (the acceptance's first branch).
- Laplace: not touched (no Laplace file; `tetraleaf-node`, the Helmholtz modules of tetraleaf-exec, the harness).
- Follow-ups: CH8.0c2b (the parallel fill of CH8.0c1's tables, with `NodeBuffer`), already its roadmap line; CH8.0d's
  measurements gain the node's signature buffer (2.4 GB at kD = 1000, 40 × 1) in the resident memory per node.

## 2026-12-10: CH8.0c2b The diagonal tables filled in parallel on the node
- Done: under `NodeTables::PerNode` the diagonal form's tables are built by every rank of the node, each a share
  (`node_tables.rs`, "The parallel fill"): a unit is a chosen level's class or a distinct conversion, owners by longest
  first to the least loaded rank by values (`assign_units`); each rank builds its units on its pool (its store if any),
  the lengths agreed, writes them into its segments of two `NodeBuffer`s, the leader copies each unit from its owner's
  segment into CH8.0c1's two windows, the buffers dropped. The leader's fill kept as the doc-hidden
  `HelmholtzFmmBuilder::diagonal_tables_by_leader` (agreed in step 1), harness `--diagonal-fill leader|node`. No change to
  `tetraleaf-node` or the tables crate's code. Record `docs/helmholtz/tasks/CH8.0c2b.md`; report
  `tetraleaf-validate/results/helmholtz-ch8-0c2b.md`.
- Tests: `diagonal_shared.rs`' `a_share_of_the_classes_is_the_full_builds` (a subset build is the full build's class,
  both builds, f32 and f64, with a store); `assign_units`' unit test; `helmholtz_node`'s `check_fill` (each diagonal
  case: the ranks' fill = the leader's = per rank = one rank, bit for bit; every class built once over the node, no rank
  all of them), `check_fill_store` (each rank's share from its store on a rebuild) and the disagreement, at 1, 2, 4, 6
  ranks on the M6 and 2 × 40 on Kathleen (job 690140); `check_node_tables` in `helmholtz_accuracy.rs`. Mutation (the
  leader reading every unit at its own segment): both ranks failed. Kathleen 40 × 1 (job 690141), W1 at 10⁻⁶, the
  defaults with `--node-tables node`, A B B A: the diagonal tables 0.51 s against 9.58 s at kD = 500, 1.92 s against
  32.50 s at kD = 1000 (17–19×), the build 1.06 against 10.12 s and 4.82 against 35.37 s, checksums equal to 1 × 40's.
- Checks: the M6: fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; `cargo deny`; at
  opt-level 1 `cargo test` (1,611 passed) and `--workspace` (1,655); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 passed.
  Debug time of `helmholtz_node` at one rank, opt-level 0: 126.2 s (CH8.0c2a: 94.7 s), flagged in the PR. Self-review
  by a subagent: nothing blocking in the library; the tables script's column names fixed before the report, docs fixed
  (the variant's doc, long lines, the reports' bytes, the example's per-level columns), deviations recorded in the plan.
- Decisions: none; no question for sign-off (adopted by the plan's reading, set before the runs).
- Laplace: not touched (no Laplace file; the Helmholtz modules of tetraleaf-exec, a tables test, the harness).
- Follow-ups: an Also on CH8.0d (the tables twice per node while the windows fill; each rank's store keeps its share).
  The debug time of `helmholtz_node` (126 s at opt-level 0): CHA.16, off the list.

## 2026-12-10: CH8.0c3 The RCR tables per node
- Done: the bytes measured first from CH8.0c2b's outputs (57 MB a rank at kD = 500, 363 MB at kD = 1000, W1, 40 × 1:
  2.3 and 14.5 GB per node), not small, so built: under `NodeTables::PerNode` the RCR tables one copy per node. In
  tetraleaf-tables (MPI-free) `Shift` and the block sets hold `SharedValues`, `build_with` is cut into a plan, the parts'
  computation and one assembly, shared by `HelmholtzTables::part_lens`, `build_share` and `from_shared`;
  `level_bytes_on_rank` (the report's bytes), `bytes_on_rank`, `is_held`. In tetraleaf-exec `node_tables::rcr_per_node`:
  each rank builds the parts `assign_units` gives it, one `NodeBuffer` carries them, the leader copies them into one
  window; no leader's fill; a later private rebuild of held tables builds them in full on every rank alike. `block_budget`
  bounds the node's one copy (never divided). Record `docs/helmholtz/tasks/CH8.0c3.md`; report
  `tetraleaf-validate/results/helmholtz-ch8-0c3.md`.
- Tests: `tetraleaf-tables/tests/helmholtz/rcr_shared.rs` (held copies, shares, each part alone, a store: every
  application bit for bit, real and complex k, Yukawa, f32 and f64; wrong values refused); `print_the_hashes` the same
  before and after; `helmholtz_node`'s `check_rcr` on every case, a Rotation case with stored blocks, the store rebuild,
  `check_private_rebuild`, at 1, 2, 4, 6 ranks on the M6 and 2 × 40 on Kathleen (job 690215); `check_node_tables`.
  Mutation (the leader copying from its own segment): both ranks failed. Kathleen 40 × 1 (jobs 690211, 690229), W1 at
  10⁻⁶: per node 57.4 and 363.5 MB against 2.30 and 14.5 GB of private copies (kD = 500, 1000 at the same levels), 23 MB
  against 0.92 GB under Rotation at kD = 100; "RCR tables s" 0.148 against 0.240 s and 1.038 against 1.708 s; per node no
  slower in any evaluation; checksums equal at the same levels (per rank at kD = 1000 under the defaults runs levels 2–3
  on RCR: 1.68 GB of RCR tables a rank, 67 GB per node).
- Checks: the M6 (load up to 20 from other work): fmt; Clippy default, `--examples`, workspace all targets; docs
  `-D warnings`; `cargo deny --locked check licenses`; no `fftw-sys`; at opt-level 1 `cargo test` (1,620 passed) and
  `--workspace` (1,664); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 passed. Debug time of `helmholtz_node` at one rank,
  opt-level 0: 193.8 s (load 17–21; CH8.0c2b: 126.2 s), flagged, CHA.16. Self-review by a subagent: nothing blocking in
  the library; fixed the store check that failed with empty shares (12 parts for 40 ranks), the untested private
  rebuild, stale docs, test nits.
- Decisions: none; no question for sign-off.
- Laplace: not touched (tetraleaf-tables' `helmholtz.rs` and `helmholtz/store.rs` only; `print_the_hashes` unchanged).
- Follow-ups: CH8.3 (the translations above level 2: 151 MB a rank on level 1 at kD = 1000), off the list; an Also on
  CH8.0d (the RCR tables in the resident memory per node, the fill's second copy, the default `block_budget`); CHA.16's
  figure.

## 2026-12-10: CHA.7b The Helmholtz FMM routes by node
- Done: CHA.7 split into CHA.7b–f (the user: "b–f as proposed (Recommended)"; CH8.1 needs CHA.7b–e). The Helmholtz FMM's
  evaluator built by `Evaluator::with_routing` with `HelmholtzFmmBuilder::multipole_routing` (default the tree with
  `TREE_FAN_OUT`, as Laplace's; `Direct` the oracle) and the node of step 1's `split_shared` (the world rank of the
  node's first rank, as Laplace's; before, `Evaluator::new` took every rank as its own node). `HelmholtzFmm::
  multipole_routing`, `exchange_traffic` (`Fmm::exchange_traffic`'s body moved into one crate-private generic function:
  the user, "Share Fmm's body (Recommended)"), the doc-hidden `multipole_node`. Record `docs/helmholtz/tasks/CHA.7b.md`.
- Tests: `helmholtz_fmm`'s `check_routing` (the cube kD = 1 and the sphere, 8 points per leaf): `Tree { fan_out: 2 }`, the
  default and `Direct` bit for bit, the narrow tree's the one-rank FMM's, the routing and the node as built, the fan-out
  bound, forwarding asserted at 4–8 ranks, a fan-out of 1 refused on every rank. The M6 at 1, 2, 4, 6 ranks (121–386
  chunks forwarded at 4–6); Kathleen 2 × 40 (job 690253, node-c11a-[061,078]): passed, nodes 0 and 40. Mutation (the
  node as the own rank): failed on both ranks.
- Checks: the M6: fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; at opt-level 1
  `cargo test` (1,611 passed) and `--workspace` (1,655); `run-mpi-tests.sh` at 2 and 4 ranks, all 17 passed. Debug time of
  `helmholtz_fmm` at one rank, opt-level 0: 281.6 s against 259.7 s without the new check (+8 %). Self-review by a
  subagent: nothing blocking; six nits taken (the node made testable among them). Nothing pending.
- Decisions: the split and the shared `exchange_traffic` (the user, 2026-12-10); no question for sign-off.
- Laplace: `fmm.rs` changed by the move of `Fmm::exchange_traffic`'s body only (a report function, no evaluation code;
  no D9 runs, the user); `mpi_exec`'s **multipole routing**, which asserts on its values, passed at 2 and 4 ranks.
- Follow-ups: CHA.7c–f in the roadmap (the split); a harness `--routing` left to CH8.2's scaling runs, where they report
  the traffic.

## 2026-12-10: CH8.0d The window's measurements and default
- Done: the harness measures the resident memory per node: `tetraleaf_validate::node_memory` (each rank's `Pss` sampled by a
  thread every interval and summed over the node by time, shared pages once; the node's first rank also `/proc/meminfo`;
  rank 0's shared file mappings), `Case::node_memory`, `Row::node_memory`, `helmholtz_accuracy --node-memory ms` and its
  table "Node memory". Runs `tools/helmholtz/tasks/ch8-0d-runs.sh`, tables `ch8-0d-tables.py`. Record
  `docs/helmholtz/tasks/CH8.0d.md`; report `tetraleaf-validate/results/helmholtz-ch8-0d.md`; design note §7 and §9 with the
  measurements. After the sign-off, the default: `NodeTables::Auto` (tetraleaf-exec), the builder's, resolved in the
  build's step 1 to `PerNode` where the largest number of ranks on one node is above 1, else `PerRank`; `default_builder`
  names `PerRank`; `Case::defaults` takes `auto`, and `helmholtz_accuracy --node-tables` takes it as an option (the
  example's default stays `rank`); locust's `env.sh` backs the
  one-sided windows in `/dev/shm`; proposal §6.4 amended.
- Tests: `node_memory`'s unit tests (the merge against sums by hand, the `/proc` parsers, the sampler) on the M6, Kathleen
  and locust; `check_node_memory` (off in both constructors; the checksum and errors with and without the sampler; on Linux
  the sums consistent) passed on the M6 and on Kathleen (job 690396; its first form asserted Σ `VmHWM` ≥ `Pss`, which the
  kernel's lagging RSS counters break, job 690393). Kathleen 2 × 40 (job 690392): two nodes reported, the 40 × 1 checksum.
  The default: `helmholtz_node`'s `check_default` (the resolved setting's bits, levels and bytes) and `check_disagreement`
  with `Auto`, `helmholtz_fmm`'s `check_defaults` (the resolved setting; the one-rank FMM bit for bit), validate's
  `check_node_tables`; results in the PR.
- Runs: Kathleen memory 690390, 690395 (W3 at 10⁶ points after `--workload w3` resolved 5 × 10⁸ and was OOM-killed), time
  690391 (A B B A); locust memory and time at 72 × 1, 8 × 9, 1 × 72, and 72 × 1 with the backing at `/dev/shm`. Per node's
  peak Pss growth against per rank's: 0.51–0.52× at 40 × 1 (W1 kD = 100, 500; W3), 0.35× at kD = 1000 (39.6 against
  113.7 GB, per rank on other levels), 0.64–0.69× at 10 × 4, 1.01–1.02× at 1 × 40; locust 0.33–0.58×, 0.76–0.81×,
  1.00–1.01×. Evaluation at 40 × 1 per node 0.074, 2.52, 13.1 s against 0.128, 3.60, 54.0 s (kD = 100, 500, 1000), 4 × 10
  0.075, 2.24, 11.7 s, 1 × 40 0.094, 2.66, 13.6 s; locust 72 × 1 0.048 against 0.068 s and 1.35 against 3.38 s.
- Checks: see the PR (the M6: fmt; Clippy default, `--examples`, workspace all targets; docs `-D warnings`; `cargo test`
  and `--workspace` at opt-level 1).
- Decisions: signed off 2026-12-10, "Q1-3 as recommended": 1 the default `PerNode` where a node holds more than one rank,
  `PerRank` at one (the plan's reading as written failed only on one rank per node, by 1–2 % of memory: a change of the
  reading after the data, report §4); 2 the budgets kept; 3 locust's backing directories of the one-sided windows at
  `/dev/shm`. Proposal §6.4 amended.
- Laplace: not touched (the Helmholtz builder's `fmm/build.rs` and `node_tables.rs`, tetraleaf-validate's Helmholtz harness,
  scripts, docs; Laplace's `FmmBuilder` reads no `NodeTables`).
- Follow-ups: an Also on CHA.7d (a Batched or Dense level kept by the node budget evaluated 1.14–1.2× and 2.4–3.4× slower
  at 40 × 1, Kathleen jobs 690391, 690399), which now binds by default above one rank per node; CH8.4 (off the list): the
  table store's reuse across k under the default per node (each rank's store holds its share, so an octave rebuilds the
  parts whose owner moved; `check_diagonal_store` and `check_table_store`'s octave name `PerRank`).

## 2026-12-11: CHA.7c One timing wrapper and one operator wrapper
- Done: `tetraleaf-exec/src/kinds.rs` (crate-private): `Timed<O>`, the one per-(level, kind) timer of both FMMs' level
  calls over the trait `TimedCalls` (placement, the calls that do no work, the call's clock, the sync, the device
  window); `KindRecorder`, `EventClock`, `CallClock`, `LevelCall` moved there from `fmm.rs`; `operator_enum!` implements
  `FmmOperator` for Laplace's `Engine` and the Helmholtz FMM's `Calls`. Laplace's `ExecOperator<T>` is `Timed<Engine<T>>`;
  the Helmholtz evaluator's operator `Timed<Calls<T>>`, and `HelmholtzFmm::kind_timings()` returns Laplace's
  `KindTimings` (`HelmholtzOperator::skips` names the calls left untimed, as before). `HelmholtzOperator::{kind_times,
  m2l_times, p2p_times}` and `TIMED_KINDS` removed; the harness reads `kind_timings`, its columns unchanged.
  `pipeline::agree` generic over the error (`OtherRank`). D9's runner `tools/helmholtz/tasks/cha-7c-d9.sh` and tables
  `cha-7c-d9.py`. Record `docs/helmholtz/tasks/CHA.7c.md`; report `tetraleaf-validate/results/helmholtz-cha-7c.md`.
- Tests: the Helmholtz checks ported to `kind_timings` (`helmholtz_common::level_times`; the pruning check over every
  kind but P2P, with length checks); `kinds.rs`'s `the_recorder_counts_and_clears`; mutation (`Calls::untimed` false on
  level calls) fails `check_pruning`. Checksums of `helmholtz_accuracy`, `main`'s binary against the branch's: the M6
  8 of 8 outputs equal (2,440 rows), Kathleen job 690419 16 of 16. The harness `--levels` table per level (report §4).
- Checks: the M6: fmt; Clippy default, workspace, `cpu,metal`, `rustfft` (exec, validate); `cuda` and `cpu` checks; docs
  `-D warnings`; `cargo test --workspace` and exec + validate at opt-level 1; the MPI list at 2 and 4 (34 of 34);
  `mpi_exec` at 8; the CPU runtime's release tests and ignored device gates; outside the sandbox Metal's ignored tests
  and `multi_rank` at 2, 4 and 8 ranks (70 rows each bit for bit equal to one rank). locust: Clippy `cpu,cuda`, the CUDA
  tests and ignored gates (the host `multi_rank` cut by the limit). Nothing pending.
  Self-review by a subagent: one blocking (D9 compared only the untimed summary; the kind table added), nits taken.
- Decisions: at the plan (the user, 2026-12-10): "Go ahead (Recommended)", the operator's timers "Remove
  (Recommended)", "Skip M6 D9". D9's two Rotation rows code placement: the user,
  2026-12-11, "decision as recommended".
- Laplace: `fmm.rs`'s timer moved into `kinds.rs` and wrapped generically; outputs bit for bit (the MPI list, `mpi_exec`
  at 8, `multi_rank` at 2, 4, 8, the device gates, D9's errors equal in every run). D9 on locust and Kathleen (13 rows
  each, untimed and kinds timed): within noise but f32 p = 6 Rotation on locust (+1.4–1.5 %) and f64 p = 6 Rotation
  on Kathleen (+4.9–7.0 %; f32 there −5.3 %), only M2L moving, each within noise with both sides built with
  `-align-loops=64`.
- Follow-ups: none new; CHA.7d (the cost model per level and kind) reads `kind_timings`.

## 2026-12-11: CHA.7d1 The work counts per level and kind
- Done: CHA.7d split into CHA.7d1 and CHA.7d2 (the user: "d1/d2 as proposed (Recommended)"). `cost.rs`: one private row
  visitor of the plan's views serves `work_counts_in` (Laplace's block counts, the same counts) and the new
  `cost::level_counts` (`LevelCounts`: the kinds per level, M2L in V pairs, and the boxes with a V row);
  `Fmm::level_counts`, `HelmholtzFmm::level_counts`. `helmholtz/costs.rs` moved to `cost/helmholtz.rs` (the user:
  "cost/helmholtz.rs (Recommended)"), its paths alone changed, every public path re-exported as before. The harness:
  `Row::rank_work` (`RankWork` per rank: counts, level-call seconds, the diagonal form's barriers per level),
  `Row::work_fit` (`WorkFit`, scale-out.md §6.1 per (level, kind)), `helmholtz_accuracy --work` (tables "Work per level
  and kind", "Work model"). Record `docs/helmholtz/tasks/CHA.7d1.md`; no report (no measurement).
- Tests: `mpi_exec`'s work-weighted cut (the levels' counts sum to the blocks' and the rest's, agreed) and plane-wave
  scenario (M2L per level in both units against the V rows); `helmholtz_fmm`'s `check_level_counts` (P2P, P2L, M2P
  against `near_interactions` and `far_interactions`, M2L against the V rows, the leaf kinds and M2M summed over the ranks
  the one-rank FMM's; under `default_builder` and the defaults, the sphere and a cube) at 1, 2, 4 ranks; mutation (P2P
  one source short per leaf) fails it. The harness's `check_work` at 1, 2, 4 ranks: one-rank deviation 0 and 1.1e-16.
  rustdoc's item list of tetraleaf-exec: `main`'s plus `cost::level_counts` and `cost::LevelCounts`.
- Checks: the M6: fmt; Clippy default, `--examples`, workspace all targets, `rustfft` (exec, validate); `cpu` check of
  validate and bench; docs `-D warnings`; at opt-level 1 `cargo test` (1,626 passed) and `--workspace` (1,670); the MPI
  list at 2 and 4 (34 of 34); `mpi_exec` at 8. Debug times at one rank, opt-level 0: `helmholtz_fmm` 290 s (281.6 s at
  CHA.7b), `mpi_exec` 175 s, `helmholtz_accuracy` 757 s (`main`'s the same, 757 s, the M6 at load 2–3; 385 s
  recorded at CH2.2b3b). Self-review by a subagent: nothing blocking, four
  fixes taken (the record names them). Nothing pending.
- Decisions: at the plan (the user, 2026-12-11): the split, no D9 runs, the move to `cost/helmholtz.rs`; no question for
  sign-off.
- Laplace: `cost.rs` and `fmm.rs` changed at build and report time only (the visitor, `Fmm::level_counts`); the counts
  the same, so the second cut's weights the same bits; no evaluation code changed; `mpi_exec` at 2, 4, 8, `invariance`
  and `mpi_threading` at 2 and 4 passed; no D9 runs (the user).
- Follow-ups: CHA.7d2 (the model's constants on Kathleen and locust) with its Also on the barriers in a diagonal level's
  M2L time under `PerNode`.

## 2026-12-11: CHA.7d2 The Helmholtz cost model's constants
- Done: `HelmholtzCosts` in `cost/helmholtz.rs` (re-exported from `helmholtz`): per machine class 29 constants of forms
  in q = p + 1 per level and kind (leaf operators a + b q²; translations a + b Q³ + c q³, `top` Q³ out of levels 0
  and 1; P2P per interaction; M2L by the level's family: RCR b q³, the diagonal form per box and per pair, the waves
  W (a q² + b) per box, Batched and Dense b q⁴), `LevelCosts`, `LevelWork`, `LevelM2l`, `helmholtz_costs(isa)`,
  `HelmholtzFmm::level_costs` (from the degrees, `m2l_on`, the diagonal share, `skips`). The harness: `Row::work_costs`,
  `Row::work_model` (per rank net of the diagonal barriers), `--work`'s model columns and table "Work model per rank".
  `tools/helmholtz/tasks/cha-7d2-runs.sh`, `tools/helmholtz/cha-7d2-fit.py`, `tools/helmholtz/cha-7d2-tables.py`. Record `docs/helmholtz/tasks/CHA.7d2.md`;
  report `tetraleaf-validate/results/helmholtz-cha-7d2.md`.
- Tests: `cost::helmholtz`'s four unit tests (the forms, the translations' cases, skipped kinds, Σ α c);
  `check_level_counts` (the constants per level finite, the same bits on every rank, M2L per box exactly on the levels
  with the waves or the form, a positive modelled compute; both classes) and `check_complex_pruning_default` (a pruned
  level's constants 0 but P2P's); the harness's `check_work` (per rank net compute and Σ α c).
- Checks: the M6: fmt; Clippy default, workspace all targets, `rustfft` (exec, validate); docs `-D warnings`;
  `cpu` check of validate and bench; `helmholtz_fmm` and `helmholtz_accuracy` at one rank (opt-level 1: 33 s, 94 s);
  `cargo test --workspace` at opt-level 1 (1,674 passed); the MPI list at 2 and 4 (34 of 34). Machine
  runs: Kathleen 690662, 690663 (fit), 690666, 690671 (40 × 1), 690667, 690672 (2 × 40); locust (fit and two
  verification launches). Nothing pending. Self-review by a subagent: one blocking (checks unrecorded: run), nits taken.
- Decisions: questions 1–4 of #329 signed off 2026-12-11, the user: "Q1-4 as recommended" (a refit, CHA.7d3, before
  CHA.7e; AVX2 a class of its own in CHA.7d3; Yukawa on the complex path's constants until CHA.7d4, off the list).
- Laplace: not touched (`cost.rs` and every Laplace path unchanged); no D9 runs.
- Follow-ups: CHA.7d3 (the forms refitted, AVX2's class), before CHA.7e; CHA.7d4 (Yukawa's constants), off the list.

## 2026-12-11: CHA.7d3 The cost model's forms refitted
- Done: `HelmholtzCosts`' new terms (`m2m_knees`, `l2l_knees`: h max(0, Q³ − K³) on the translations and on `top`;
  `diagonal_step`, `batched_step`, `dense_step`: s q² or s q⁴ from q ≥ K; `batched_call`: c q⁴ per level call),
  `LevelCosts::m2l_call`, `m2l_boxes`, `HELMHOLTZ_COSTS_AVX2` (x86's but P2P) with `helmholtz_costs(Isa::Avx2)`; the
  constants of all three classes refitted. `tools/helmholtz/cha-7d3-runs.sh`, `cha-7d3-fit.py` (candidate terms, the
  plan's rule per kind and M2L family), `cha-7d3-tables.py`; `common.cost_class`. Record
  `docs/helmholtz/tasks/CHA.7d3.md`; report `tetraleaf-validate/results/helmholtz-cha-7d3.md`.
- Tests: `cost::helmholtz`'s unit tests (the terms above a degree, the steps, the per-call term once per rank with a V
  row, AVX2's class); `check_level_counts` for the three classes (a per-call term only on Batched's levels),
  `check_complex_pruning_default` (a pruned level's per-call term 0); the harness's `check_work` through `m2l_boxes`.
- Checks: the M6: fmt; Clippy default, `--examples`, workspace all targets, `rustfft` (exec, validate); docs `-D warnings`;
  `cpu` check of validate and bench; `common.py selftest`; `cargo test --workspace` at opt-level 1 (1,675 passed); the MPI
  list at 2 and 4 (34 of 34). Machine runs: Kathleen 690688 (fit), 690689, 690691 (40 × 1), 690690, 690692 (2 × 40); locust (fit;
  verification twice behind a quiet gate after a contaminated first attempt). Nothing pending.
- Decisions: questions 1–3 of #330 signed off 2026-12-11, the user: "Q1-3 as recommended, merge when green" (the model
  CHA.7e's input with its deviations stated; CHA.7d5 off the list; Dense and 2 × 40 the model's stated limits).
- Laplace: not touched (`cost.rs`, `LevelCounts` and every Laplace path unchanged); no D9 runs.
- Follow-ups: CHA.7d5 (NEON's small diagonal levels), off the list; CHA.7e next.

## 2026-12-12: CHA.7e1 The shared cut steps; the Helmholtz counts before the routes
- Done: CHA.7e split into CHA.7e1 and CHA.7e2 (the user: "e1/e2 as proposed (Recommended)"). In `pipeline`:
  `PointCounts` (the counts by key before the points move, once per cut), the crate-private trait `CutPlan` (the plan
  of an octree; the weights of its blocks) and `cut_plan` (the plan, the work-weighted cut where on, the plan again on
  a recut). `FmmBuilder::build` on it (`LaplacePlan`: `near_plan` and `cost::block_weights` unchanged);
  `cost::leaf_point_counts` on a `BoxIndex`. The Helmholtz build on it with the cut off (`HelmholtzPlan`): the counts
  by key before the routes, `levels`, `box_counts`, `near_prices`, `plan_shapes` and `yukawa_chosen` on them, the
  routes after the plan on its index. Record `docs/helmholtz/tasks/CHA.7e1.md`.
- Tests: no new test (a reorder at build time); the bits checked: `mpi_exec` at 2, 4, 8, `invariance` and
  `mpi_threading` at 2, 4; the Helmholtz executables and `helmholtz_node` at 1, 2, 4, 6; against `main`, a probe of
  the Laplace partitions, `recut` and output hashes (24,000 points, near rule and cut on and off, 1, 2, 4 ranks: 28
  lines equal) and `cha-7a2-runs.sh`'s Helmholtz checksums at 1 and 2 ranks (16 of 16 outputs equal, 20,240 cells);
  a mutation (targets' counts for the sources') fails `helmholtz_fmm` and `helmholtz_near`.
- Checks: the M6: fmt; Clippy default, `--examples`, workspace all targets, `rustfft` (exec, validate); docs `-D warnings`;
  `cpu` check of validate and bench, `cuda` of exec; `cargo test` and `--workspace` at opt-level 1 (1,631 and 1,675
  passed); the MPI list at 2 and 4 (34 of 34); after the self-review's fixes `cargo test -p tetraleaf-exec` (272
  passed) and four executables at 2; `multi_rank` (ignored, release) at 2 and 8, 70 of 70 rows equal to one rank (at
  4, 47 rows before a 30-minute limit, all equal). Nothing pending. Self-review by a subagent: no blocking finding; the
  timings' gaps and one doc fixed.
- Decisions: the split and "No D9 runs (Recommended)" (the user, 2026-12-11); no question for sign-off.
- Laplace: bit for bit `main`'s (the probe, `mpi_exec`, `invariance`); build timings as before but `cut` exactly 0
  without the cut; no D9 runs (the user).
- Follow-ups: CHA.7e2 (the Helmholtz work-weighted cut; `HelmholtzPlan::block_weights` and the recut's rules).

## 2026-12-12: CHA.7e2 `HelmholtzFmmBuilder::work_cut` with CHA.7d's model
- Done: `HelmholtzFmmBuilder::work_cut` (off by default) and `cost_model`; `HelmholtzPlan::block_weights` (on the plan of
  the cut by points: `plan_shapes`, the unbuilt operator, `HelmholtzOperator::planned_level_work` priced by the class's
  `HelmholtzCosts`, agreed, the ghost leaves' counts, `cost::helmholtz::block_weights` per own block, the per-call term
  and the `Global` rows left out), `Octree::repartition` with Laplace's least gain and CHA.7e1's second plan;
  `HelmholtzOperator::level_work` and `planned_level_work` (the diagonal choice in one helper, `choose_diagonal`);
  `HelmholtzFmm::work_cut`, `recut`, `block_level_counts`; `HelmholtzBuildTimings::cut`. The harness's `--work-cut`, the
  cut in "Work model" and the build parts. Report `tetraleaf-validate/results/helmholtz-cha-7e2.md`; record
  `docs/helmholtz/tasks/CHA.7e2.md`.
- Tests: `the_planned_level_work_is_the_level_work_run` (`tests/helmholtz/m2l_override.rs`) and the planned level work
  in `the_planned_m2l_is_the_m2l_run`; `block_weights_are_the_level_costs_without_the_call` (unit); `check_work_cut`
  (`helmholtz_fmm`, the cube and blob, five settings: the cut off's and the one-rank FMM's bits, the counts by block,
  `recut` asserted under Rotation and Rotation with the near rules at 2–6 ranks); a mutation (the recut's plan on the
  first cut's box counts) fails it at 2 and 4.
- Checks: see the PR (the M6: fmt, Clippy in every form, docs, `cpu`/`cuda` checks, the tests at opt-level 1, the MPI
  list at 2 and 4, `helmholtz_fmm` at 1–6). Runs: Kathleen 690809–690812 (2 × 40 AVX-512 and AVX2, 40/20/10 on one
  node), locust 72 × 1: the busiest rank's measured compute −2.4 %, −3.4 %, −1.8 % (modelled −6.2 %, −8.2 %, −7.0 %;
  evaluation −2.3 %, −4.6 %, −5.2 %); one checksum per class, at 80, 40, 20, 10 ranks alike. Nothing pending.
- Decisions: signed off 2026-12-12 (PR #332): "Q1 and Q2 as recommended": 1. the default off (the plan's reading: NEON
  1.8 % < 2 %), 2. the default decided again in CH8.2.
- Laplace: not touched (no file of Laplace's paths; `cost::visit_rows` read from the child module `cost/helmholtz.rs`).
- Follow-ups: CH8.1's Also (the `Global` rows and per-call term, memory with the cut on, the replans after the cut);
  CH8.2's Also (the default again on W1 and W3 at 2–4 nodes).

## 2026-12-12: CH8.1a The replicated top and the held stores measured
- Done: CH8.1 split into CH8.1a–c (the user: "a measure, b cap, c weights (Recommended)"). `HelmholtzFmm::level_memory`
  (`LevelMemory` per level: the held, computed and ghost boxes, the stores' values, the replicated top's boxes and the
  values its all-gather sends and writes, a signature's values where the M2L calls reach the diagonal form),
  `HelmholtzOperator::diagonal_signature_values`. The harness: `Row::rank_memory` (`RankMemory` per rank with its node and
  the exchanges' values received), `--top` and its tables "Top and stores per level", "Top and stores per rank and node".
  `tools/helmholtz/tasks/ch8-1a-runs.sh`, `ch8-1a-tables.py`. Record `docs/helmholtz/tasks/CH8.1a.md`; report
  `tetraleaf-validate/results/helmholtz-ch8-1a.md`.
- Tests: `check_level_memory` (`helmholtz_fmm`, the sphere and the cube and blob under three settings, 1–6 ranks: the
  boxes and stores against the plan and the operator's sizes, one rank's boxes all computed, the top's boxes the same on
  every rank and its sent values summed over the ranks its buffer and per rank `exchange_traffic`'s, the signature's
  values 2 (2p + 1) N_φ exactly on the form's levels, a second evaluation the first's bits); `check_top`
  (`tetraleaf-validate`, W1 at 3,000 points with the form).
- Checks: the M6: fmt; Clippy default, `--examples`, workspace all targets, `rustfft` (exec, validate); docs `-D warnings`;
  `cpu` check of validate and bench; `cargo test` and `--workspace` at opt-level 1 (1,633 and 1,677 passed); the MPI
  list at 2 and 4 (34 of 34); after the self-review's fixes `helmholtz_fmm` at 1, 2, 4, 6 and `tetraleaf-validate`'s
  `helmholtz_accuracy` at 1 and 2 (opt-level 1). Runs: Kathleen 690822–690825 (1, 2 and 4 nodes, 40 ranks per node),
  locust 72 × 1. Nothing pending. Self-review by a subagent: two blocking (an unrecorded proposal edit claimed, a W3
  range), nits taken (tests' force, the accessor's levels, wording).
- Findings: the replicated top binds on all 21 launches (20–25 % of a node's peak Pss on W1, 22–43 % on W3; the buffer per
  rank 58–208 MiB, not shrinking with the ranks); the held stores 1.04–1.75× the top per node on W1, the ghosts' locals
  (never touched by a level call) about 40–50 % of them; signatures 7.75–7.98× multipoles; the cut on moves memory by
  a few percent; checksums equal at 40, 80, 160 ranks, cut on and off, and equal to `main`'s reports.
- Decisions: the split (above); questions 1–3 of #333 signed off 2026-12-12, the user: "Q1-3 as recommended" (the cap
  1 GiB of all-gather buffers per node, Laplace's box cap unchanged; CH8.1d for the ghosts' locals before CH8.2;
  multipoles exchanged, proposal §6.6 amended).
- Laplace: not touched (no file of Laplace's paths or of `tetraleaf-plan`); no D9 runs.
- Follow-ups: CH8.1b (the cap of question 1), CH8.1c, CH8.1d (the ghosts' locals, question 2), all before CH8.2.

## 2026-12-12: The plan to H9.G (three lanes)
- Done: a review of the open tasks at the user's request, to close every milestone by 2026-12-18: 55 open lines on
  `main` (3ec30253), 22 of them blocking a gate; the serial loop at about four tasks a day does not reach it (H5's three
  planned tasks took twelve PRs, #303–#314; CH8.0 and CHA.7 fifteen, #319–#333). The roadmap's "The plan to H9.G": three
  lanes from the development Mac (Kathleen: H8, then CH9.1b; locust: H7; Mac: CH9.0, CH0.8b, CH9.1a and CH9.1c), items
  21 to 23 of the priority list; CHR.3 and CH8.1c closed unrun (into CH4.6b and CH8.2); CH9.0 split into CH9.0a–b, CH9.1
  into CH9.1a–c with CH7.6 its locust runs; CH7.7 added off the list; CH0.5 a bounded measurement; the device operator's
  skeleton in CH7.2. `/next-task`'s "Lanes", `/milestone-gate`'s joint run and review exceptions, root `CLAUDE.md`.
- Tests: none (no code changed).
- Checks: `python3 tools/roadmap/sync_issues.py --issue-of` for CH9.1a, CH7.7, CH9.0b and CH8.1d (the roadmap parses);
  no cargo check (documents and skills only).
- Decisions: the user, 2026-12-12: "The proposal looks good. All decisions as recommended, apart from the M6 timed run. All timed runs should be outside the M6". D10 signed off (the transform as a GEMM); D3, D7 and D9 amended (the device
  path f64 only at H7's close; CHR.3 into CH4.6b; no timed run on the M6); proposal §6.5, §10 and §12 amended, with its
  Appendix A line. Not taken from the write-up's further measures: splitting the device lane, the review passes apart
  from the gates, lighter records.
- Laplace: not touched.
- Follow-ups: CH7.7 (f32 and Metal on the device); Laplace's Metal times under CubeCL 0.11.3 and the device `Auto` on
  Metal stay unmeasured while the M6 takes no timed run (CH7.5f's and CH7.5e's lines); `main` requires an up-to-date
  branch, so every merge of one lane costs the other lanes' open PRs a merge of `main` and a CI run.

## 2026-12-12: CH9.0a The dipole convention and the reference
- Done: CONVENTIONS version 5, proposed for sign-off: §3.15 "Dipole sources" (a complex moment d ∈ ℂ³, the potential
  d · ∇_y G_k = (d · w)(1 − ikr) e^{ikr}/(4πr³) and its gradient, the coefficients d · ∇ of the charges' basis
  functions, the stored forms by ∇̂ with the scaled radial functions held constant, Yukawa's real form, the moments in
  level units as d/r, the paths of "Storage", the inputs) and CH2.3b's f64 range of RCR's translations in "Precision and
  range" (#284's wording; moved from CH7.1 by the plan to H9.G); the eight fixtures' headers. `tetraleaf-ref`:
  `helmholtz::p2p::{p2p_dipoles, direct_sum_dipoles}`, `helmholtz::leaf::{p2m_dipoles, p2l_dipoles}` and their `_yukawa`
  forms; no existing operator changed. `tools/fixtures/check_3_15.py` check 19 and named checks.
- Tests: `tests/helmholtz/dipoles_p2p.rs` (the direct sum against fourth-order differences of the charge direct sum, worst
  2.5e-12 of the term magnitudes; P2P against the direct sum 5.7e-16; k = 0 against Laplace's dipoles and Yukawa two ways,
  bit for bit; coincident pairs), `dipoles_leaf.rs` (the series P2M → M2P and P2L → L2P at p₀ ≤ 1.2e-14, strong damping
  4.6e-14; the coefficients against differences of the charge P2M and P2L 3.9e-11; a real multipole for real k and moments;
  Yukawa forms equal to the complex ones bit for bit; k → 0 against Laplace's dipole P2M and P2L within 9 % of second-order bounds;
  the RCR chains 7.1e-13), eleven panics; check 19 in mpmath (48 items).
- Checks: all on the M6 (the Mac lane), all pass: `cargo fmt --all -- --check`; `cargo clippy -- -D warnings`, `--examples`,
  `--workspace --all-targets`; `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps`; at opt-level 1 (`target/opt1`) `cargo test`
  (1657 passed, 114 ignored) and `cargo test --workspace` (1701 passed, the Helmholtz FMM executables at one rank) on
  7a6a7e6f + 79c68cb3, the dipole tests again after the review's nits; `cargo test -p tetraleaf-math -p tetraleaf-ref`;
  `check_3_15.py` in full (216 items, 503 s) and `dipoles` alone (48); each fixture generator's `--check` (harmonics,
  dipoles, radial, angular, coaxial, FMM3D: byte-identical or every value equal). No MPI script run (no distributed code),
  no machine run, no timing. Self-review (subagent): nothing blocking; its five nits taken.
- Decisions: #338's questions 1–2 signed off 2026-12-12, the user: "Q1-2 as recommended" (the dipole convention of
  §3.15 as written; CH2.3b's range statement as worded in #284, with this bump).
- Laplace: no code on its paths; `CONVENTION_VERSION` 5 rebuilds the cached tables, as every bump has; the Laplace
  fixtures' headers only (each generator's `--check` byte-identical or every value equal).
- Follow-ups: CH9.0b (the host FMM's dipoles; FMM3D's dipole sign there).

## 2026-12-12: CH0.8b S8: workload census, final pass
- Done:
  - `spikes/census/src/library.rs` builds each case with `HelmholtzFmmBuilder` under its every default and never
    evaluates it. It reads the degree, M2L, regime and diagonal classes per level, `level_memory`, `level_counts`,
    the four table families, the waves buffer and the replicated top, and counts V by class with the first pass's
    `Census` on the library's plan.
  - `examples/final_pass.rs` (`sweep`, `waves`, `probe`, `report`) ran W1–W4 at 10⁻³ to 10⁻⁸ on the default trees
    and on the first pass's c1-n128 tree. AVX-512 and AVX2 ran on Kathleen (job 690859, node-c11a-018, 1 × 40), and
    NEON on the M6 for N ≤ 10⁶.
  - The report, `spikes/census/SPIKE_REPORT.md` Part 2, with the tables in `spikes/census/results/final-*.md`.
  - Findings, under the defaults:
    - W1's far field runs the diagonal form on every level with V pairs (kD ≥ 50, 10⁻³–10⁻⁶), and §7's low-frequency
      M2L is now P2P on 1.2–2.5 λ leaves. M2L at kD = 500 and 10⁻⁶ is 21.6·10⁹ against §7's 164.
    - Signatures peak at 4.89 GiB, and at 1.70 GiB on the under-resolved W3 (the first pass had 42).
    - The waves buffer is sized for levels whose V pairs the near rule moved to P2P (3.1–8 GiB).
    - N_φ runs from 36 to 1,000.
    - No H leaf level sits below k a = 3.38.
    - The degrees and held boxes equal CH8.1a's per level.
- Tests: `spikes/census/tests/final_pass.rs`, one MPI test at one rank on the M6:
  - the library's tree at the first pass's settings equals the first pass's counts per level;
  - the census equals `level_counts` and the stores;
  - the degrees equal `DegreeRule::CALIBRATED` or, below 10⁻⁶, its `plane_wave_degree` (W4 clusters at 10⁻⁸ for a
    diagonal level the time rule took from the waves);
  - the signatures hold 2(2p + 1) N_φ values;
  - §7's units.
- Checks, all on the M6, all pass:
  - in `spikes/`, `cargo clippy -p tetraleaf-spike-census --all-targets -- -D warnings` and
    `cargo test -p tetraleaf-spike-census --release` (census 6, final_pass 1, ported_workloads 1), rerun after the
    self-review's change to test 2;
  - `rustfmt --edition 2024 --check` on the new files, and the root's `cargo fmt --all -- --check`.

  The spikes workspace is outside CI and the root's checks. No root crate changed, so `/verify`'s workspace checks
  were not run. No timed run: the census reads no clock.
- Decisions: #339's questions 1–3, signed off 2026-12-12, the user: "Q1-3 as recommended" (report §2.11):
  1. Proposal §7's tables are replaced by the census's (§2.2), amended inline with an Appendix A line.
  2. CH0.5's N_φ range is now 64–1024, from 256–2048, in the roadmap and in proposal §6.7 and §10.
  3. CH8.5 is added off the list.
- Laplace: not touched.
- Follow-ups:
  - CH8.5, the waves buffer for the levels with V pairs (roadmap, H8, off the list).
  - CH0.5's range (question 2).

## 2026-12-12: CH9.0b1 The host FMM's dipole source type
- Done: CH9.0b split into CH9.0b1 and CH9.0b2 (its plan: one PR too large). `HelmholtzFmmBuilder::sources`
  (Laplace's `SourceType`; dipoles with more than one vector refused, `SettingsError::SourcesWithVectors`) and
  `HelmholtzFmm::evaluate_sources` (`HelmholtzSources`, `Dipoles`: real or complex moments, the path's charge kind).
  `Densities::with_sources`: the moments in the leaf's units d̂ = d/r_s after a one-vector charge chunk,
  `T::from_f64(d.to_f64() / r_s)` as Laplace's load; `pack_sources`, `write_leaf_sources`, `check_sources`,
  `p2m_dipoles`. The operator's P2M, P2L and P2P add the dipoles' terms after the charges' by `tetraleaf-ref`'s dipole
  operators (P2L's moments times r̂(t|s), P2P's times r̂(s|t); Yukawa per real column; the first-degree buffer under
  `PlaneWaveRaise::M2l`); no SIMD dipole kernel. No Laplace file and no other crate changed.
- Tests: `tests/helmholtz/densities.rs`' `dipole_*` (the chunk indices, the strengths in, `check_sources`' refusals,
  the dipole P2M bit for bit the reference's per kind); `helmholtz_common/dipoles.rs` in `helmholtz_fmm.rs`: six
  scenarios (complex, real and imaginary k; real and complex moments; X and W lists; rank 0 empty) with dipoles and
  with charges and dipoles against the direct sum within the charges' bounds (at most 0.19 ε; degree 20 at most 1.2e-8
  against `P20_BOUND` 1e-7, set after the data, the plan's 1e-9 having assumed truncation below rounding), 2 threads
  and the one-rank FMM bit for bit, the charges' FMM plus the dipoles' within 6.6e-16 of both's, real moments against
  complex ones with Im d = 0 (at most 4.5e-17), the defaults on three scenarios, `PlaneWaveRaise::M2l` at 10⁻⁸, and
  the errors.
- Checks: all on the M6, all pass: `cargo fmt --all -- --check`; `cargo clippy -- -D warnings`, `--examples`,
  `--workspace --all-targets`; `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps`; at opt-level 1 (`target/opt1`)
  `cargo test` (1663 passed, 114 ignored) and `cargo test --workspace` (1707 passed, the Helmholtz FMM executables at
  one rank; `helmholtz_fmm` 25.7 s, 9 s at CHA.8a); `run-mpi-tests.sh` on the five Helmholtz executables at 2 and 4
  ranks (all passed; `helmholtz_fmm` 22.5 and 25.0 s); `main`'s `helmholtz_accuracy` against the branch's on
  CHA.7a2's checksum stages `complex yukawa trees real` at one rank (every file equal: 476 rows, 53 checksums). Not
  run: the debug (opt-level 0) time of `helmholtz_fmm` (its executables are recorded at opt-level 1 since CHA.8a), no
  machine run, nothing timed. Self-review (subagent): no implementation bug; its two blocking test items (the raise
  check's level asserted, the plan's bounds annotated) and five nits taken, the core executable rerun at 1, 2 and 4
  ranks.
- Decisions: #340's question 1 signed off 2026-12-12, the user: "Q1 as recommended" (CH9.0c, a SIMD dipole P2P for
  Helmholtz, off the list; CH9.1b's dipole rows labelled as the reference P2P's).
- Laplace: not touched (`SourceType` and `SettingsError::SourcesWithVectors` reused as they are; no Laplace file in the
  diff).
- Follow-ups: CH9.0b2 (W1 and W3, FMM3D's dipoles; the degree question if a case misses ε); CH9.0c (question 1); the
  near rules and the work cut price dipoles' P2P by the charge kernel (time only), in CH9.0c.

## 2026-12-13: CH9.0b2 Dipoles on W1 and W3, and FMM3D's
- Done: the harness takes dipoles. `helmholtz_accuracy`: `Case::sources`, `Case::moments` (`Moments::Random`, or `Normal`:
  μ r̂, the double layer of `--density`), the moments in `Problem` from their own stream (`DIPOLE_SEED_OFFSET`; the charges'
  draws unchanged), the oracle's `direct_sum_dipoles`, `evaluate_sources` in `run_output`, `Row::sources`; `--sources`,
  `--moments` in `helmholtz_accuracy` and `helmholtz_fmm3d`. FMM3D's driver reads a dipole problem (`NDFMMHD1`; a charges
  problem stays `NDFMMHP1` byte for byte), calls `hfmm3d_s_d_g` / `hfmm3d_s_cd_g` and `h3ddirectdg` / `h3ddirectcdg`, after a
  two-point check of its dipoles against §3.15 (`helmholtz-dipole-check`); `run.sh`'s `H_SOURCES`, `H_MOMENTS`;
  `tools/helmholtz/tasks/ch9-0b2-runs.sh`, `ch9-0b2-tables.py`, `common.compare_sources`. Report
  `tetraleaf-validate/results/helmholtz-ch9-0b2.md`: under the defaults all 498 rows within ε (W1 and W3 at kD 10–500, W3 also
  under-resolved, complex Im kD 1–30, κD 1–100, 10⁻³, 10⁻⁶, 10⁻⁸, real, complex and normal moments; NEON 219, AVX-512 255,
  AVX2 24), at most 0.363 ε; FMM3D's `dipvec` is §3.15's d to 3·10⁻¹⁶ and meets its eps on six cases but at 10⁻³ on W1 and
  W3 at kD 100 (1.22×, 2.28×; its charges 1.23×, 1.99×), and with charges and dipoles (`hfmm3d_s_cd_g`) on two cases; the
  dipoles' errors 0.4–3.6× the charges' on the same trees, the box measure's (not gated) ∇φ 14.9 ε on W1 at kD 30, 10⁻⁶,
  against the charges' 12.9 ε. CH9.0
  and CH9.0b ticked; H9.G's *Needs* leave out CH9.0c (off the list).
- Tests: `check_dipoles` in `tests/helmholtz_accuracy.rs` (the problem's charges and samples unchanged and the moments'
  streams, normal moments μ r̂; the oracle linear in the sources and one term §3.15's closed form, φ and ∇φ; the FMM under the
  defaults at 10⁻⁶ on W1 at 3,000 points, real, complex and Yukawa k, at most 0.52 ε, 1 and 2 threads one checksum; two
  vectors refused at the build; the dipole file's layout and the charges' unchanged).
- Checks: on the M6 (the Mac lane), all pass: `cargo fmt --all -- --check`; `cargo clippy -- -D warnings`, `--examples`,
  `--workspace --all-targets`, `-p tetraleaf-validate --all-targets --features rustfft`; `RUSTDOCFLAGS="-D warnings" cargo
  doc --no-deps`; at opt-level 1 (`target/opt1`) `cargo test` (1663 passed, 114 ignored) and `cargo test --workspace` (1707
  passed); `helmholtz_accuracy`'s debug run 807 s (757 s at CHA.7d1; load 11 → 2); `shellcheck` on both scripts (run.sh no
  new finding); `common.py selftest`; the driver relinked on the M6 and Kathleen (job 690903) and its dipole check run;
  after the self-review's fixes Clippy and `tests/helmholtz_accuracy.rs` at opt-level 1 again (41 s, passed). Self-review
  (subagent): no blocking issue; its nits taken (two job counts, ∇φ in the closed form, the normal moments' centre, the
  crate's oracle lines, FMM3D's kind 2 run), the charges-setup timing of dipole problems in the driver left (a time column).
  No MPI script: no library crate changed. Machine runs: the M6, Kathleen jobs 690904, 690905, 690907 (node-c11b-032),
  accuracy only, nothing timed.
- Decisions: none asked (no case outside ε, so no question of a dipole degree term).
- Laplace: not touched (`tetraleaf-validate` and `tools/` only).
- Follow-ups: none new; CH9.0c (a SIMD dipole P2P, off the list) and CH9.1b's dipole rows on the reference P2P stand.

## 2026-12-13: CHA.17 dps31 as a CUDA test machine
- Done: `tools/dps31/` (`README.md`, idempotent `setup.sh`, `env.sh`, `spack.yaml`, `spack.lock`,
  `check-root.sh`, `sync.sh`, `remote.sh`, `machine.md`), modelled on `tools/gh200/` without touching
  `tools/gh200/`. Pinned Spack v1.2.2 + `spack-packages` `d4f7c711` (54 locked specs, `target=zen2`,
  external `gcc@11.4.0` and `llvm@14.0.0`, `openmpi@5.0.10`, `openblas@0.3.33 threads=none`,
  `fftw@3.3.11`, `cmake@3.31.11`, `pkgconf@2.5.1`, `cuda@12.6.3` with `CUDARC_CUDA_VERSION=12060`),
  Rust 1.99.0 from `rust-toolchain.toml`, default x86_64 Linux linker (confirming locust's `rust-lld`
  override is an aarch64 Linux fix only), all under `/local/betcke` (local NVMe; pre-existing `gridcl`
  and `podman` untouched; NFS home avoided). Updated root `CLAUDE.md`, `tetraleaf-kernels/CLAUDE.md`
  and `tetraleaf-exec/CLAUDE.md` (correctness only, never timed). Record `docs/helmholtz/tasks/CHA.17.md`.
- Tests: one pre-existing integration test bug surfaced on the RTX A4000 (`sm_86`, 101,376 B shared
  memory vs H100's 232,448 B): `tetraleaf-exec/tests/operator/device_leaf.rs:1146` computed
  `LeafLayout::default_for(device.info(), 8, T::FLOAT)` once and reused `tile = 32` at `p = 20` in f64
  (113,152 B > 101,376 B). With user approval (2026-12-13), updated `device_leaf.rs` to call
  `LeafLayout::default_for(device.info(), p, T::FLOAT)` per degree `p` (matching `DeviceOperator`:
  `tile = 32` for `p <= 12`, `tile = 28` = 99,008 B at `p = 20` on `sm_86`). No library code changed.
- Checks:
  - On `dps31` via `tools/dps31/remote.sh` (correctness only, no timings): `setup.sh` idempotence pass
    (2.1 s, zero rebuilds); `cargo clippy --workspace --all-targets -- -D warnings`,
    `cargo clippy -p tetraleaf-kernels --all-targets --features cpu,cuda -- -D warnings`, and
    `cargo clippy -p tetraleaf-exec --all-targets --features cpu,cuda -- -D warnings` (all passed,
    workspace and exec re-verified after the `device_leaf.rs` fix); `cargo test -p tetraleaf-kernels
    --release --features cpu,cuda -- --include-ignored --show-output` (43 unit + 166 integration passed,
    0 failed; `NVIDIA RTX A4000` and `AMD Ryzen Threadripper 3970X`); `RUST_MIN_STACK=8388608 cargo test
    -p tetraleaf-exec --features cuda --release` (all passed); `... -- --ignored` (14/15 passed initially;
    after the `device_leaf.rs` fix, `--test operator -- --ignored --show-output` passed 7/7 and
    `--features cpu --release --test operator device_leaf` passed 1/1); `.github/scripts/run-mpi-tests.sh`
    at 2 and 4 ranks at opt-level 1 (34/34 passed); `tools/fftw/probe.sh` (spack FFTW 3.3.11 AVX2, 789
    RLST tests + `fftw_check_allocations` + `fftw_determinism` passed); `tools/dps31/check-root.sh`
    (zero tool-written files outside `/local/betcke`; only 4 interactive-login dotfiles from the user's
    `pts/0` session appeared in `/home/betcke`).
  - On the Mac: `sh -n`, `bash -n`, and `shellcheck` on `tools/dps31/*.sh` (clean);
    `cargo fmt --all -- --check`; `cargo clippy -p tetraleaf-exec --all-targets --features cpu,metal
    -- -D warnings`; `cargo doc --no-deps --workspace` and `RUSTDOCFLAGS="-D warnings" cargo doc
    --no-deps`. Self-review (read-only subagent): 0 blocking issues; nits addressed in `CHA.17.md` and
    listed in the PR.
- Decisions: added as a small standalone HA task (the user, 2026-12-12: "Do the dps31 setup a small task
  on its own"); `device_leaf.rs` per-degree layout fix approved 2026-12-13 (the user: "1").
- Laplace: no library code touched (only the `device_leaf.rs` test layout selection; every error bound
  and assertion unchanged).
- Follow-ups: none.

## 2026-12-12: CH8.1b The byte cap
- Done: `tetraleaf-plan`: `TopCap { boxes, bytes }`, `TopExchange::with_cap` (without a byte cap today's ladder, bit for
  bit; with one every integer threshold from max(2, ⌈P/16⌉), the first whose R fits the boxes and the gathered buffer's
  bytes; the cap agreed with the sizes), `ExchangeOptions` and `Evaluator::with_options` (`new` and `with_routing` the
  default cap: Laplace unchanged). `tetraleaf-exec`: `TopBytes`, default `PerNode(TOP_NODE_BYTES)` = 1 GiB over
  `ranks_per_node`; `HelmholtzFmmBuilder::top_bytes`, `HelmholtzFmm::top_cap`, `top_threshold`. The harness:
  `Case::top_bytes`, `--top-bytes`, `Row::top`, `RankMemory::messages`, the cap, buffer, threshold and exchange columns.
  `tools/helmholtz/tasks/ch8-1b-runs.sh`, `ch8-1b-tables.py`. Record `docs/helmholtz/tasks/CH8.1b.md`; report
  `tetraleaf-validate/results/helmholtz-ch8-1b.md`.
- Tests: `mpi_regressions`' `check_top` under a cap (brute force with both ladders, `expected_top`), `check_top_caps`
  (0, half and the whole buffer's bytes; the multipole exchange completes every read; different caps, also a byte cap
  against none, refused on every rank), the one-rank bits under half R's boxes and half the evaluator's bytes, the batches
  and events under half R's boxes; `check_top_cap` (`helmholtz_fmm`: `Unbounded`, the default, half, 0 bytes; the
  one-rank bits; the buffer within the cap); `tetraleaf-validate`'s `check_top` (the cap, threshold, buffer, checksums).
- Checks: the M6: fmt; Clippy of the three crates all targets, `rustfft` (exec, validate); `cpu` check of exec, validate,
  bench; docs `-D warnings`; `mpi_regressions` at 1, 2, 4, 6, 8 (and 1, 2, 4, 6 after the review); `helmholtz_fmm` at 1,
  2, 4; `helmholtz_accuracy` (validate) at 1 and 2 (opt-level 1). Kathleen (the workspace checks, report §6): `check.sbatch
  root strict` 690855, `mpi.sbatch` 1 2 4 8 690856 and 80 690857, all passed up to their time limits; the rest of the list
  at 8 and 80: 690875 (opt-level 0, three over 900 s) and 690902 (opt-level 1) passed, but `helmholtz_m2l`'s
  `check_table_store` at 8 and 80, which fails the same on `main` (690908; since CH8.0d's tables per node: CHA.18). Runs: Kathleen 690851 (2 × 40),
  690850 (4 × 40). Self-review by a subagent: none blocking; two to fix taken (the cap's agreement, the harness check's
  assertions), nits taken.
- Findings: every checksum CH8.1a's under the cap and without at 80 and 160 ranks; the buffer per rank 24.1–25.4 MiB
  within 25.6; the node's peak Pss falls 1.0–2.8 GB on every run, but at kD = 1000 only 0.27–0.29 of the 6.4–6.9 GiB of
  buffers removed per node (the exchange receives 5.4× the values); R 1,185–3,595 boxes → 28–190, the exchange's values
  ×2.4–15, messages ×1.6–7.
- Decisions: the plan's questions 1–4 as recommended (the user, 2026-12-12); the PR's question 1, the user, 2026-12-12:
  "Keep, measure in CH8.2 (Recommended)".
- Laplace: `tetraleaf-plan` changed (`TopExchange::with_cap`, `Evaluator::with_options`), Laplace takes the default cap:
  the same threshold ladder, R and gather; the build's `agree` carries three more values. No file of Laplace's paths in
  `tetraleaf-exec`. Its outputs: the MPI list at 1–8 ranks (Kathleen) and 2, 4 (CI). No D9 (question 4).
- Follow-ups: CH8.2's Also (the multipole exchange's buffers per node under the cap; the default kept or raised there);
  CHA.18 (`helmholtz_m2l` above four ranks per node; `mpi.sbatch` at opt-level 1), before the gate run; CH8.1d next.

## 2026-12-13: CH7.5f CubeCL 0.11.4 and cubek 0.3.1
- Done: the workspace's pins `cubecl =0.11.4`, `cubek-matmul`/`cubek-std` `=0.3.1` (root and spikes manifests and
  locks; `CUBECL_VERSION`; root `CLAUDE.md`'s pin sentence), no port needed. The CPU runtime on AArch64 (cubecl
  #1833, the host's target machine) splits an explicit fma where LLVM vectorizes its loop as an in-order reduction:
  `fma_may_split` in the kernels' and tetraleaf-exec's tests (64 u_T of the largest value per comparison; 100 u_T
  relative L2 for `mpi_exec`'s three vectors), every other identity bit for bit. `ExpandCpuKernel` (the `Cpu` layout's
  P2M/P2L) compiled about 100× slower on AArch64: a comptime `rolled` flag on the CPU runtime alone accumulates in a
  run-time loop (21 → 2,158 → 20 s; the GPUs keep the unrolled code). `docs/design/cubecl-upstream.md`: a 0.11.4 line
  per entry, entry 6 new. Report `tetraleaf-validate/results/helmholtz-ch7-5f.md`.
- Tests: no new test; the existing identities take the bounds above on the CPU runtime on AArch64 only. Bits against
  `main` (the probe, not committed): Metal 0 of 14.4 M values differ, CUDA 0 of 36 M; the CPU runtime on AArch64
  differs in the last places (M6 and Grace).
- Checks: the M6: fmt, `cargo deny --locked check licenses`, kernels Clippy (`cpu,metal`) and tests on the CPU runtime
  and Metal (ignored, outside the sandbox), exec's device tests on the CPU runtime (`mpi_exec` at 1, 2, 4; the gates,
  `device_fmm`, dipoles, operator) and on Metal (the ignored gates, `device_metal`, `device_ranks`), the spikes'
  check; Clippy of exec and kernels on the merge with `main` (0984a9a5). locust: kernels `cpu,cuda --include-ignored`
  (166), Clippy of kernels and exec with `cpu,cuda`, exec `cuda` and `cuda --ignored`, the CPU runtime's `mpi_exec`
  and `device_ranks` at 2 and 4 and its gates on the fixed tree, `cargo clippy --workspace --all-targets` and
  `cargo test --workspace`, the compile times; D9. CI: every job on c8c14536 and on #337's final head (merged on green). All pass.
- Decisions: the version, "=0.11.4 (Recommended)"; the AArch64 bits, "Move; relax CPU-runtime bits"; the compile
  time, "go with option 2, fix ExpandCpuKernel"; CONVENTIONS §3.13, "apply the wording in this PR"; the roadmap
  notes, "yes, add both roadmap notes to the PR"; D9's one row outside, "Adopt 0.11.4 (Recommended)" (all the user,
  2026-12-12/13).
- Laplace: GPU outputs bit for bit on Metal and CUDA under `Auto`, `Rotation` and `PlaneWave`; D9 on locust's H100
  (report §7): no device kernel slower on 0.11.4 (M2L within 1.2 %, the other kinds 0–48 % faster); 19 of 20 rows within noise, the one
  outside after its rerun (f64 p = 8 `Dense`'s evaluation in `layout_sweep`) 0.11.4 4.1 % faster in the host's part;
  the host path does not use CubeCL. Metal's times unmeasured (no timed run on the M6).
- Follow-ups: CHA.19 (remove the CubeCL CPU runtime; numbered at the merge, `main`'s CHA.18 being CH8.1b's), CH7.2's
  note (H7 kernels get GPU layouts only), CHA.17 (dps31, merged as #342).

## 2026-12-13: CH8.1d The local store without the ghosts' locals
- Done: `tetraleaf-plan`: `Plan::local_window` (per level the smallest range of box indices holding every box whose local
  a view writes or reads, from the rows), `LevelBuffers::windowed`, `first`, `boxes`; `LevelSlice`/`LevelSliceMut` carry
  the window's start (`chunk(t)` by box index); the evaluator's locals windowed, every view, list and event unchanged.
  `tetraleaf-exec`: the host drivers (`Execution::boxes`, `blocks`, `parents`) hand absolute box indices; Laplace's
  plane-wave M2L and Helmholtz's Rotation by pairs, plane-wave and diagonal M2L take the window's start;
  `Fmm::expansions` keeps every box (the host scatters); the device path unchanged; `LevelMemory::local_boxes`,
  `window_ghosts`, `HelmholtzFmm::local_window`. The harness's columns "locals saved MiB max", "window ghosts max";
  `tools/helmholtz/tasks/ch8-1d-tables.py`. Record `docs/helmholtz/tasks/CH8.1d.md`; report
  `tetraleaf-validate/results/helmholtz-ch8-1d.md`.
- Tests: the windowed store's unit tests; `evaluator_tests` against the windows; `mpi_regressions` (every row's local in
  its window, no ghost inside one, every local the one-rank run's with a box outside its window read as zero, the boxes
  outside the windows at least the ghosts); `check_level_memory` (`helmholtz_fmm`) and `helmholtz_accuracy`'s level
  memory (the locals the window's, no window ghost).
- Checks: the M6: fmt, Clippy and docs of the three crates; `mpi_regressions` at 1–8; at opt-level 1 `mpi_exec`,
  `mpi_threading`, `invariance`, `helmholtz_fmm` at 1, 2, 4, the other Helmholtz executables at 2, 4,
  `helmholtz_accuracy` at 1; `device_ranks` at 2 ranks on the CPU runtime and Metal. Kathleen at opt-level 1:
  `check.sbatch root strict` 691283 passed; the MPI list at 1, 2, 4, 8, 80 691284 passed but `helmholtz_m2l` at 8 and 80
  (CHA.18, as on `main`). Runs: Kathleen 691279 (2 × 40), 691278 (4 × 40); D9 on locust and Kathleen (691277, 691296,
  691297). Self-review by a subagent: nothing blocking; its should-fix and nits taken (the harness's columns appended,
  the tables' checks, debug assertions, docs).
- Findings: every checksum CH8.1a's at 80 and 160 ranks; no ghost inside a window anywhere (at 2 and 4 ranks of the
  tests the boxes outside the windows are exactly the ghosts); stores per rank −42 to −47 %, node peak Pss −1.7 to
  −6.3 GB, 0.99–1.00 of the stores removed. D9: locust within noise but f32 p = 6 Classes (+1.9 %, repeated +2.8 %),
  equal with aligned loops (+0.4 %): code placement; Kathleen: four rows beyond the spread in 691277 (f64 p = 6 Classes +8.6 %, f64 Batched +6.0 %, f32 Rotation +4.4 %, f64 Dense timed +4.8 %; f64 Rotation −8.7 %), three again in the repeat 691297, every row within noise with the loops aligned (691296): code placement (question 1).
- Decisions: the plan's questions 1–4 as recommended (the user, 2026-12-13); the PR's question 1 (D9's rows of code
  placement), the user, 2026-12-13: "Accept as placement (Recommended)".
- Laplace: `tetraleaf-plan`'s store and evaluator and `tetraleaf-exec`'s host drivers and plane-wave M2L changed (an
  offset per box and per chunk; on one rank every window is its level). Bits: the MPI list at 1–80 ranks (Kathleen),
  `device_ranks` (CPU runtime, Metal). D9 above. Laplace on several ranks holds no ghost's local either (not measured).
- Follow-ups: CHA.18 next (the Kathleen lane), then CH8.2.

## 2026-12-13: CH9.1a1 The matrix, the harness and the dry run
- Done: CH9.1a split into CH9.1a1 and CH9.1a2 (its plan: one PR too large). `helmholtz_accuracy`: `Problem::fingerprint`,
  `oracle_key` (with `CONVENTION_VERSION`), `oracle_path`, `Oracle::cached` (one all-reduce decides read, compute or
  refuse on every rank; a header that disagrees is an `OracleCacheError` everywhere; the values bit for bit),
  `OracleSource`. `helmholtz_fmm3d`: `--oracle-cache` (compare, errors), `--phi-step` (compare), the φ step in the header.
  `tools/helmholtz/ch9-1-matrix.txt` (99 rows, six tiers), `ch9-1-runs.sh` (stages problems, grid, ours, eps, time, t1,
  cross, levels, boxes, dry, tier; FMM3D's store per problem, k and build; IMPORT with a build guard; GRID_DIR; the gate
  for ours too), `ch9-1-tables.py` (eps: closest and fastest within 5 %, B13; dry, seconds, matrix: the launch model,
  analogues, the cut). Report `tetraleaf-validate/results/helmholtz-ch9-1a.md`.
- Tests: `check_oracle_cache` (computed then read bit for bit, five oracles five files, a mismatched or truncated file
  refused); `ch9-1-tables.py selftest`; the M6 smoke (the dry stage on four rows, the whole tier on W1 at kD = 10;
  `compare` with and without the cache the same rows and checksums; `--phi-step rustfft` refused without the feature).
- Checks: on the M6 (the Mac lane), all pass: fmt; Clippy `--workspace --all-targets`, `-p tetraleaf-validate
  --all-targets --features rustfft`; docs `-D warnings`; at opt-level 1 `tests/helmholtz_accuracy.rs` (51 s) and `cargo
  test --workspace` (1707 passed, 114 ignored); `shellcheck`; `common.py selftest`. No MPI script: no library crate
  changed. Self-review (subagent): nine blocking items, all in the dry run's reading or the plan's guards (launch kinds,
  N, boxes' names, the oracle's seconds, REPEAT twice, the example's check, the parse check, the import's build guard),
  fixed; the gate's one-user limit documented.
- Machine runs: Kathleen 691281 (node-c11a-067), 691282 (node-c11a-066, cancelled in tier 5); locust 10:28–12:38, 953
  launches, 18 failed, all FMM3D's (W2 at kD = 750 `fastker` stops at 3·10⁻³ and 10⁻³; kD = 1000 out of Kathleen's
  memory; W1 at kD = 700 `default` out of memory on locust; locust's driver predates CH9.0b2's dipoles).
- Findings: tiers 1–5 take 27.6 h on Kathleen and 23.9 h on locust (CH4.5's grid imported, locust's matches from
  Kathleen's, the accuracy rows `cross` alone); 12 h holds tier 1 (8.6 h, 10.0 h) and most of tier 2. FMM3D's timed
  calls and the crosscheck dominate; two splits in place of four save 0.7 h. The store's first layout (no k) mixed rows
  of one problem at several k: found by the dry run, fixed.
- Decisions: #344's questions, the user in the Kathleen lane, relayed by it, 2026-12-13: Q1 "Yes", Q2 "Yes", Q3 "the two-hour budget (Kathleen lane's proposal)": at most two hours
  per machine (ε at T3, one split, REPEAT 1; 20 rows on Kathleen, 1.75 h; 16 on locust, 1.64 h); Q4 moot, Q5
  superseded. Decision 9 amended; CH9.1d added off the list with the gates' findings the budget leaves out; CH9.1a2 off
  the list.
- Laplace: not touched (`tetraleaf-validate`, `tools/` and docs only).
- Follow-ups: CH9.1d (every row beyond the two-hour budget: B11, B14, B15, B16, M16, M21, M22, M26, B19, M33, M18,
  A18's and A20's other rows, the rest of tiers 1, 2 and 6), CH9.1a2 its first part; CH9.1b's and CH7.6's rows and
  protocol in their lines; CH7.6's Also (relink locust's driver, GRID_DIR, the campaign announced). A first locust start overlapped the Kathleen lane's D9 for 15 minutes; that lane reran it.

## 2026-12-13: CHA.18 `helmholtz_m2l` above four ranks per node
- Done: `tetraleaf-exec/tests/helmholtz_m2l.rs`'s `check_table_store` counts the cold build's parts over the node
  (`tetraleaf_node::Node`, an all-reduce on the node) where the defaults resolve the tables per node, and asserts the
  resolved setting; the rank-local equalities stay. `tools/kathleen/jobs/mpi.sbatch` and `correctness.sbatch` (part
  `mpi`) build the MPI list at CI's opt-level 1 with line tables into `target/opt1`, with a list file per job;
  `mpi.sbatch`'s `--time` 1 h 30; `submit.sh` prints sbatch's error; README and root `CLAUDE.md` examples name `--time`
  in `test`. Record `docs/helmholtz/tasks/CHA.18.md`.
- Tests: the changed check (no new test).
- Checks: the M6: fmt, Clippy of `tetraleaf-exec` all targets, `helmholtz_m2l` at 1, 2, 4, 8 ranks (opt-level 1).
  Kathleen: 691339 `helmholtz_m2l` at 8 and 80 passed; 691338 the whole list at 1, 2, 4, 8, 80 (opt-level 1), 85 of 85;
  691340 the final script at 1 and 2 (into `target/opt1`), 34 of 34. Self-review by a subagent: nothing blocking; its
  should-fix (`target/opt1`, run 2's `--time`) and nits taken.
- Findings: the slowest launch at opt-level 1 is 250.5 s (`helmholtz_m2l` at one rank), so RUN_TIMEOUT stays 900 s; the
  list takes 504–696 s per rank count, about 41 min for `correctness.sbatch`'s 2, 4, 8 and 80.
- Decisions: none.
- Laplace: not touched (a test of the Helmholtz FMM and Kathleen's job scripts; Laplace's MPI executables now built on
  Kathleen at CI's opt-level 1, all passed at 1–80 ranks).
- Follow-ups: none new; the gate run of HR, H0 and H8 submits `correctness.sbatch mpi` alone in `test`. CH8.2 next.

## 2026-12-13: CH0.5 S5: cubek-fft for the φ step
- Done: `spikes/fft-device` (package `tetraleaf-spike-fft-device`, spikes workspace; `cubek-fft =0.3.1` in the spikes
  workspace's dependencies, `spikes/Cargo.lock` gains it alone): the φ step in f64 on the device as a GEMM (cubek-matmul's
  `SimpleUnit`, `DoubleUnit`, a spike tiled kernel) on the host grid, and as an FFT on the power of two (cubek-fft's
  `cfft`; its shared-memory kernel restated with 2π in f64 and with a twiddle table), against the f64 product and a
  double-double DFT, at every (p, N_host) of S8's final-pass batches (41 pairs, 75 cases). `tools/helmholtz/tasks/ch0-5-tables.py`;
  `docs/design/cubecl-upstream.md` entry 7. Report `spikes/fft-device/SPIKE_REPORT.md`; record `docs/helmholtz/tasks/CH0.5.md`.
- Tests: `tests/correctness.rs`: the census cases (N₂ = 64 … 1024, shares), the double-double twiddles, the f64 sum
  against double-double (10⁻¹³), every device path against double-double (10⁻¹³; cubek-fft as shipped only finite and
  below 10⁻⁵), scatter and gather bit for bit to host loops, a round trip; on the CPU runtime (the M6, Grace) and CUDA
  (locust, the ignored test).
- Checks: the M6: fmt (root and spikes), Clippy of the spike all targets (`cpu`; `cuda`), `cargo check --all-targets` of
  the spikes workspace, the spike's tests on the CPU runtime (145 s); `ch0-5-tables.py selftest`. locust: the tests with
  `cpu,cuda --include-ignored` (5/5), Clippy with `cpu,cuda`. No product crate changed, so no workspace check (the PR is
  spikes and docs). Self-review by a subagent: three to fix (a committed pid file, one range, one note), taken; nits
  taken (rustdoc, the plan's deviations, the GEMM's tiles, the variants' checked views).
- Findings: cubek-fft 0.3.1 in f64 is accurate to 1.4–2.1·10⁻⁷ (2π from `core::f32::consts::PI`); with 2π in f64
  3–4·10⁻¹⁶, with a twiddle table 2·10⁻¹⁶. On the H100 the best accurate FFT (the table) takes R = 0.598 of the GEMM's
  time over the census's mix (f64-π 0.777, cubek 0.831): 1.05 and 0.93 at N₂ = 64 and 128 (68 % of the transforms),
  0.13–0.42 at p ≥ 116. Per-butterfly twiddles 1.2–1.5× the table's time; padding 1.46–1.52× the signature bytes, the
  GEMM on the padded grid 1.0–1.92×. cubek-matmul in f64: no CMMA, its unit strategies 1.7–13× a plain tiled kernel.
  The CPU runtime: the same accuracy, the FFTs 100–230× the GEMM.
- Decisions: the dependency, the user 2026-12-13: "Spikes workspace (Recommended)". D10 stays (the plan's reading,
  R > 0.5): no later task reopens it; no question for sign-off.
- Laplace: not touched (spikes and docs only).
- Follow-ups: CH7.4's Also (a hand-written GEMM for the transform, not cubek-matmul's f64 strategies); cubek-fft's
  f32 π for the upstream summary (`docs/design/cubecl-upstream.md` entry 7). CH7.2 next (locust lane).

## 2026-12-13: CH8.2 Kathleen scaling at kD of a few hundred
- Done: H8's timing campaign. The harness (`tetraleaf-validate`): `--routing` (`Case::routing`, `Row::routing`), the
  multipole exchange's buffers (`RankMemory::sent`, `exchange_buffers`), the rows no block holds and M2L's per-call term
  per rank (`RankWork::rest`, `modelled_rest`, `per_call`; "Work model"'s Global columns). `tools/helmholtz/tasks/ch8-2-runs.sh`,
  `ch8-2-campaign.sh`, `ch8-2-tables.py`. Record `docs/helmholtz/tasks/CH8.2.md`; report
  `tetraleaf-validate/results/helmholtz-ch8-2.md`.
- Tests: `check_top` (the values sent and received agree per level over the ranks; `Direct` and the tree with fan-out 2 the
  default's checksum; the routing reported), `check_work` (the rest within the counts, no leaf kind in it, the modelled
  compute the blocks' plus the rest's plus the per-call terms to 1e-12).
- Checks: the M6: fmt, Clippy of `tetraleaf-validate` all targets (default, `rustfft`), the `cpu` check of validate and
  bench, docs `-D warnings`, `tests/helmholtz_accuracy.rs` at opt-level 1 at 1, 2, 4 ranks, the scripts' smoke at 2 ranks;
  `shellcheck`, `ch8-2-tables.py selftest`. Kathleen: `check.sbatch root strict` 691361 passed every step, the root `cargo test` (opt-level 0, 9,163 s) included,
  its `cargo test --workspace` up to `helmholtz_yukawa` at the four-hour limit (as at CH8.1b, 690855; corrected at the HR, H0 and H8 gate); after the 4 GiB cap,
  `mpi.sbatch 1 2 4 8` 691477 passed every launch; CI green on 7be201f2. Self-review by a
  subagent (see the PR).
- Runs: Kathleen 691360, 691358, 691359 (1, 2, 4 nodes; 123 launches), 691362 (the gate cases); locust 72 × 1 (the NEON
  cut, in the locust lane's window). 2.1 node-hours.
- Findings: strong efficiency 1→4 nodes 0.56–0.59 on W1 (kD 500, 1000) and 0.65–0.68 on W3 (Laplace's Phase 5S
  0.93–1.11); the `Global` boxes' rows (shared ancestors, the coarse levels' diagonal form) 25–52 % of the modelled
  compute on W1 (11–39 % on W3), not shrinking with the ranks: 44–64 % of the busiest rank's at 4 nodes. Node Pss 13.5 → 11.8 GB (W1 kD 500),
  46.8 → 36.1 GB (kD 1000) from 1 to 4 nodes; the exchange's buffers 5.7–8.1 GiB per node at kD 1000, 6.7–10.8 GiB at 160
  ranks per node (counted). The cut passes at 2 nodes, fails at 4 and on NEON (off by the reading); the evaluation 4.6–5.5 %
  faster with it at 4 nodes. The byte cap's reading proposes 4 GiB per node on one case of four. Routing: tree and direct
  the same time, the tree 40 % fewer messages. Every checksum of a class the same over 40–640 ranks, AVX-512's CH8.1d's. The H2 and
  H5 gates' cases at 4 × 10 under the changed defaults: 72 of 72 of our rows with the gates' errors and checksums.
- Decisions: the plan's questions 1–4 (the user, 2026-12-13, each "(Recommended)"); the PR's questions 1–3, the user,
  2026-12-13: "Adopt 4 GiB (Recommended)" (`TOP_NODE_BYTES` 4 GiB per node, proposal §6.6 amended), "Keep off
  (Recommended)", "Before H8.G" (CH8.6).
- Laplace: not touched (`tetraleaf-validate`, `tools/`, docs, and the Helmholtz default `TOP_NODE_BYTES` in
  `tetraleaf-exec/src/helmholtz/fmm.rs`; Laplace keeps the box cap); no D9.
- Follow-ups: CH8.6 (the `Global` boxes' work at many ranks), before H8.G.

## 2026-12-13: CH7.2a The Helmholtz device operator's skeleton
- Done: CH7.2 split into CH7.2a–c (the skeleton, the P2P kernels, their wiring; an Also on CH7.3 for the exchanges
  once the expansions move to the device). `tetraleaf-exec`: `helmholtz::device` (feature `gpu`): the device operator
  wrapping `HelmholtzOperator` behind `HelmholtzDriver` (f64 only), its placement per kind (all on the host), the
  source store, target input and target output on the device, the multipoles and locals in the evaluator's host
  stores, the L2P, M2P and P2P fallbacks through a host mirror, the ghost tail uploaded at `ReceivedSources`, device
  errors agreed after the output's download; `HelmholtzFmmBuilder::backend`, opened in step 1 (f32, Metal and
  `pair_calls` refused, `HelmholtzFmmError::DevicePrecision`, `DevicePairCalls`), agreed in step 2 (`BackendDiffers`);
  `HelmholtzFmm::device_counters`, `placement`, `inject_device_error`; the output pass and `reference_output` read the
  device's output. `tests/helmholtz_device.rs` (new MPI executable; CI: `run-tests-kernels` at one rank on the CPU
  runtime, `run-mpi-tests` its refusals at 2 and 4). Record `docs/helmholtz/tasks/CH7.2a.md`.
- Tests: `helmholtz_device`: the refusals (f32 on every device backend, Metal, not compiled in, `pair_calls`, a device
  on rank 0 alone); every kind on the host the host FMM's bits on real k, complex k and Yukawa (both charge kinds), 1
  and 3 vectors, gradients on and off, two evaluations, P ranks against the one-rank device FMM, the library's
  defaults at kD = 100, charges with dipoles, `reference_output`; the transfers' structure; an injected device error
  agreed.
- Checks: see the PR (M6: fmt, Clippy of `tetraleaf-exec` without features and with `cpu`, `cpu,metal`; `check
  --features cuda`; docs `-D warnings` with and without `cpu`; `helmholtz_device` at 1, 2, 4 ranks on the CPU runtime
  and with Metal compiled in. locust: `helmholtz_device` with `cpu,cuda` at 1, 2, 4 ranks; Clippy `cpu,cuda`; the
  workspace checks and the MPI list at 2 and 4). Self-review by a subagent: five should-fix (the backend agreed, the
  transfer check agreed, `reference_output`, the evidence, the CI area) and four nits; all taken but the CI area (the
  step is not gated by it).
- Decisions: the plan's questions, the user, 2026-12-13: Q1 "Device dipole kernels too" (CH7.2b writes the Helmholtz
  dipole kernels, CH7.2c runs them; recommended was the host P2P for dipoles), Q2 "CubeCL built-ins + rule
  (Recommended)" (CH7.2b's sine, cosine and exponential); both in CH7.2b's and CH7.2c's lines. The split and the
  expansions on the host in CH7.2 as planned.
- Laplace: not touched (no Laplace file changed; `Backend`, `open_device`, `FmmError::Device` reused as they are).
- Follow-ups: CH7.2b next (locust lane), then CH7.2c; CH7.3's Also (the exchanges of several ranks).

## 2026-12-13: CH7.2b1 The device P2P kernels for charges
- Done: CH7.2b split into CH7.2b1 (the charges) and CH7.2b2 (the dipoles) by the size rule. `tetraleaf-kernels`:
  `helmholtz_p2p` (`HelmholtzP2pInputs`, `HelmholtzP2pKind::{Complex, Yukawa}`, `helmholtz_p2p`): simd-p2p.md §4.12's
  pair arithmetic on the device, the complex path (real or complex charges, vector v into output columns 2v, 2v + 1) and
  Yukawa's real path (column v into column v), gradients, several vectors along z, the `Cube` and `Plane` layouts,
  f64 only (f32 and `Cpu` refused), k̂ as f64 scalars; `p2p::check_rows` `pub(crate)` (no code change). Record
  `docs/helmholtz/tasks/CH7.2b1.md`.
- Tests: `tests/kernels/p2p/helmholtz.rs`: pair terms against `tetraleaf_ref::helmholtz::p2p` over Re(k̂) r ≤ 2¹⁰ and
  Im(k̂) r ≤ 512 (potential only and with gradients); sums against `direct_sum` on FMM-shaped rows; the split rows,
  repeated launches, layouts and vectors bit for bit; coincident pairs and empty calls; the refusals.
- Checks: see the PR (M6: fmt, Clippy without features and with `cpu,metal`, `check --features cuda`, the crate's tests
  without features and on the CPU runtime, docs; locust: the kernel tests with `cpu,cuda` including the ignored, Clippy
  `cpu,cuda`, the workspace checks). Self-review by a subagent: one blocking (the potential-only variants untested
  against the reference), two should-fix, nits; taken but two (one layout for the vectors, one split point).
- Findings: the pair terms at most 0.273 (φ̂) and 0.248 (ĝ) of the contract on both backends, 5.6 / 9.3 u_T at
  |k̂| r < 1 and 4.3–5.2 / 6.5 u_T per unit |k̂| r, the host kernel's range; the sums within 4.9·10⁻¹⁵.
- Decisions: CH7.2a's question 2 applied ("CubeCL built-ins + rule (Recommended)"): the rule decides for the built-ins.
- Laplace: not touched (a new module; `check_rows`' visibility; Laplace's kernel tests unchanged and passing).
- Follow-ups: CH7.2b2 next (the dipoles on these kernels), then CH7.2c.

## 2026-12-14: CH8.6a The assigned `Global` locals in `tetraleaf-plan`
- Done: CH8.6 split into CH8.6a–b (the plan, 2026-12-13), CH8.6c off the list. `tetraleaf-plan`: the module `global`
  (`GlobalBox`, `GlobalLocals`, the assignment per level by weight, agreed on every rank from one all-gather of the
  offers), `PlanRules::global_locals` (a second build with the boxes left to other ranks treated as P2's),
  `Plan::{assigns_global_locals, global_assignee, global_assignees, global_local_levels}`, `exchange::LocalExchange`
  (each level's assigned locals copied to the ranks whose L2L rows read them), the evaluator's `downward` with the
  copies, `HostData::{SendGlobalLocals, ReceivedGlobalLocals}`; the overlapped stages panic on such a plan. In
  `tetraleaf-exec` only the events' arms. `cha-7c-d9.sh` gains `GATE=1`. Report
  `tetraleaf-validate/results/helmholtz-ch8-6a.md`; record `docs/helmholtz/tasks/CH8.6.md`.
- Tests: `check_global_locals` in `mpi_regressions` (every scenario, the cube, the Plummer sphere; alone and with the
  empty-box rule): rows by key, one agreed assignee per shared ancestor, each downward pair of level ≥ 2 once over the
  ranks, calls and events in order, the `Mixer` stores bit for bit the one-rank plan's, repeated and under `Direct`, the
  overlapped evaluation refused; four unit tests of the assignment (`global_tests.rs`). At 8 ranks 26 boxes left, 19
  locals copied, 8 on level ≥ 3, 9 assigned boxes reading a copied parent.
- Checks: the M6: fmt; Clippy of plan and exec all targets (exec also `cpu,metal`), `cuda` check of exec, plan docs
  `-D warnings`, plan's 72 unit tests, `mpi_regressions` at 1, 2, 4, 8, `multi_rank` (release, ignored) at 2, 4, 8 (every
  row equal to one rank). Kathleen: D9 691566, 691599, 691600; 691569 (`multi_rank`) cut by its own timeout at 2 ranks,
  rerun on the M6; 691567 (`check.sbatch root strict`) every step passed, `cargo test --workspace` up to
  `helmholtz_yukawa` at the four-hour limit, no failure; 692052 (`mpi.sbatch 1 2 4 8` on the final tree) every launch passed.
  locust: D9 and its repeat. Self-review by a subagent: no blocking finding; the should-fixes and nits taken (record).
- Decisions: the plan, 2026-12-13: "One rank per box (Recommended)", "CH8.6a / CH8.6b (Recommended)", "As in the plan
  (Recommended)", the overlapped path "ok. as recommended by you" (CH8.6c). The PR's, 2026-12-14: "Accept as placement
  (Recommended)" (D9 on Kathleen), "Panic is fine (Recommended)" (the refusal).
- Laplace: unchanged bit for bit (no rule: no row, collective or event changes; `mpi_exec`, `invariance`, the shadow
  check, `multi_rank` at 2, 4, 8); D9 locust within noise (one row within noise on its repeat), Kathleen f64 p = 6 Classes
  +7–10 %, Dense +5–7 %, f32 Rotation +3–4 %, f64 Rotation 3–4 % faster unaligned, every row within noise with both
  sides' loops aligned: code placement (signed off).
- Follow-ups: CH8.6b next (the Helmholtz FMM on the rule, its Kathleen runs, the default by the plan's reading); CH8.6c
  off the list; CH7.3's Also (a device that keeps the locals mirrors the two events).

## 2026-12-14: CH7.2b2 The device P2P kernels for dipoles
- Done: `tetraleaf-kernels`: `HelmholtzP2pInputs::source_kind` (charges, dipoles or both, the source chunk of
  `tetraleaf-exec`'s densities: 3 + q w + 3w values per point, one vector on the complex path), a kernel of its own for
  dipole sources (`helmholtz_dipole_tiled_kernel`: per entry the charge kernel's stage operation for operation, then the
  moments staged as ŷ and r̂ d̂, the reference's dipole term in the device rules; real and complex moments, damped and
  undamped, Yukawa per column; a tile of 9 values per source, checked in the wrapper); the charge kernel unchanged. The
  contract stated in the plan before its runs: (32 + 12 |k̂| r) u_T for φ̂ and (176 + 12 |k̂| r) u_T for ĝ against
  `p2p_dipoles`. Record `docs/helmholtz/tasks/CH7.2b2.md`. CH7.2b done.
- Tests: `tests/kernels/p2p/helmholtz/dipoles.rs` (CPU runtime and CUDA): pair terms over Re(k̂) r ≤ 2¹⁰, Im(k̂) r ≤ 512
  (with 10 + 10i and 100 + 100i); sums against `direct_sum_dipoles` (with `direct_sum` for both kinds) on FMM rows; the
  order (charges and dipoles against the charge launch then the dipole launch per entry), split rows, repeated launches,
  layouts and Yukawa's columns bit for bit (within `SPLIT_ULPS` on the AArch64 CPU runtime, the crate's rule);
  coincident pairs, empty calls, the refusals.
- Checks: see the PR (M6: fmt, Clippy without features and `cpu,metal`, `check --features cuda`, docs, the crate's tests
  without features and on the CPU runtime; locust: the kernel suite with `cpu,cuda` including the ignored, Clippy
  `cpu,cuda`, the workspace checks at opt-level 1). Self-review by a subagent: nothing blocking; two should-fix (the
  record's evidence for the CPU runtime's identities and the differing counts; the untested shared-memory refusal, now
  tested where reachable, reachable on neither backend) and nits, all taken but three (the wrapper's `DeviceInfo` clone,
  the crate's pattern; the CUDA fusion risk, not seen; Yukawa's column count, harmless).
- Findings: the pair terms at most 0.247 (φ̂) and 0.194 (ĝ) of the contract on both backends (7.9 / 32.4 u_T at
  |k̂| r < 1, 5.0 / 8.4 per unit |k̂| r); the sums within 5.3·10⁻¹⁵ of the terms' bounds; on Grace's CPU runtime the
  layouts agree within 3.5 u_T (the AArch64 fma split), every identity bit for bit on CUDA and the M6.
- Decisions: the plan's contract (no sign-off asked: stated before the runs, met). PR question 1: the sums' ĝ measure
  changed after the data (the plan's "contract's" magnitudes are not a bound of the term; one target 5 % over 10⁻¹⁴ under
  them, 2.0·10⁻¹⁴ the worst), recorded as a deviation; signed off 2026-12-14: "Accept the term bound (Recommended)".
- Laplace: not touched (a module of the Helmholtz kernels, its tests and the crate rule; `p2p.rs`, `sources.rs` and
  Laplace's kernel tests unchanged and passing).
- Follow-ups: CH7.2c next (P2P on the device in CH7.2a's operator, dipoles included).

## 2026-12-14: CH9.1c1 The report's tools
- Done: CH9.1c split into CH9.1c1 (the tools) and CH9.1c2 (the report from CH9.1b's and CH7.6's tables), the Mac lane
  preparing CH9.1c while the campaign waits (the user: "yes, start option 1"). `helmholtz_fmm3d compare` prints a
  table "Levels" (ours per level and kind, the slowest rank's; what `Row` measured anyway).
  `tools/helmholtz/ch9-1c-tables.py`: `compare` (ours build + one evaluation over FMM3D's faster build's call at the
  closest and the fastest-within-5 % match, the evaluation over the call less the tree, n*, the memory), `flagged` (above
  1.1× under either match: the trace list), `trace` (FMM3D's six step timers and its levels matched by |k| w beside ours
  by kind and level, the largest excess named), `accuracy`, `notrun`. `ch9-1-runs.sh` stage `trace`; `common.py`
  `compare_levels`, `fmm3d_timed`, `fmm3d_level_m2l`. Record `docs/helmholtz/tasks/CH9.1c1.md`.
- Tests: `ch9-1c-tables.py selftest` and `common.py selftest` (synthetic outputs and a trimmed timed log).
- Checks (the M6): fmt; Clippy of `tetraleaf-validate` all targets, with and without `rustfft`; its docs `-D warnings`;
  `shellcheck`; both selftests; `main`'s and this `compare` at 2 ranks: the same degrees, errors and checksums; the M6
  smoke through `tier`, `trace` and every table (correctness only). No library crate changed: no MPI script, no
  workspace tests.
- Decisions: the comparison's reading and the flag rule fixed in the record before the campaign (SKILL step 3, rule 8):
  CH4.5's ours and FMM3D readings, both matches, the faster build within a factor 10.
- Deviations: the "Levels" sums 0.998–1.049 of the evaluation, not within +1 % (each kind the slowest rank's); the
  self-review's amendments to the reading before any run (the factor 10 from the closest build's closest match, "no
  call" where none is timed; n* strict; levels by |k| w for Yukawa; the trace at the flagged split; `notrun` per row).
- Self-review by a subagent: no blocking finding; the six should-fixes and the nits taken (record).
- The M6's cores (the user: three core types): `ch9-1-runs.sh` read level 0 alone (the 2 Super cores); it now sums
  every level but Efficiency (6, as `bench::performance_cores`).
- Laplace: unchanged (an example's output and tools only).
- Follow-ups: CH9.1c2 after CH9.1b and CH7.6 (the trace stage on each machine's flagged cases, the causes, the
  off-list ranking). If this merges before the campaign, its runs carry the "Levels" table.

## 2026-12-14: CH7.2c Helmholtz P2P on the device
- Done: `tetraleaf-exec`: the Helmholtz device operator runs P2P with `tetraleaf_kernels::helmholtz_p2p` by default
  (one launch per level with targets and near entries; the plan's near views, leaf coordinates and point offsets
  uploaded at attach, k̂ per level from the tables; Yukawa's real path at κ̂ = Im k̂ or the complex path; charges,
  dipoles or both; a one-unit cube on the CPU runtime, Laplace's default layout on CUDA, checked at attach);
  `HelmholtzFmmBuilder::host_fallback` (every kind on the host: the host FMM's bits). No Laplace file changed. Record
  `docs/helmholtz/tasks/CH7.2c.md`. CH7.2 done (CH7.2a–c).
- Tests: `tests/helmholtz_device.rs`: CH7.2a's bit-for-bit checks under `host_fallback`; `check_device_p2p` (real k,
  complex k, Yukawa real and complex charges, 1 and 3 vectors, the cube at ε = 10⁻⁶ and the defaults at kD = 100 in
  release) and `check_device_dipoles` (dipoles alone and with charges, real and complex moments, each kind of k): the
  device FMM against the host's within 10⁻¹² relative L2 (φ, ∇φ, every target), errors against the direct sum within
  0.1 % of the host's (every target, per vector), two evaluations bit for bit, P ranks bit for bit the one-rank device
  FMM; the placement and transfers with P2P on the device.
- Checks: the M6: fmt; Clippy of `tetraleaf-exec` without features and `cpu,metal`; `check --features cuda`; docs
  `-D warnings` with and without `cpu`; `helmholtz_device` (`cpu`, release) at 1, 2 and 4 ranks. locust: the `cuda`-
  and `cpu`-only executables at one rank (the compile logs), `cpu,cuda` at 1, 2 and 4 ranks, Clippy `cpu,cuda` and of
  the workspace, `cargo test --workspace` at opt-level 1 (1714 passed) and doctests; locust's `/data` then full (the
  user: "Delete those 4 target/", the merged lane trees' build output), and on the final tree `cpu,cuda` at 1 and 2
  ranks, docs and the MPI list at 2 and 4 (36 of 36). CI green (`helmholtz_device` 16.2 s). Self-review by a subagent: nothing blocking; the layout check per source kind, the zero
  errors, two docs taken; the plan's locust text corrected to the runs as executed (release, one backend per log).
- Findings: device − host at most 5.6·10⁻¹⁶ (φ) and 4.2·10⁻¹⁶ (∇φ) on the CPU runtime, 5.7·10⁻¹⁶ and 4.2·10⁻¹⁶ on
  CUDA; the error ratios within 2·10⁻¹⁰ (the worst at kD = 100, ε = 10⁻⁶). First-run compile per P2P variant 0.038–0.084 s
  (CPU runtime, Grace) and 0.065–0.144 s (CUDA); one variant per FMM (no degree dependence).
- Decisions: none asked (the plan's reading stated before the runs and met).
- Laplace: not touched (the Helmholtz device module, the Helmholtz builder, its test executable and docs).
- Follow-ups: CH7.1 and CH7.4 state their kernels' compile time per degree on the first device run (Also on their
  lines); CH7.3 next (locust lane); the cost per pair in CH7.6.

## 2026-12-14: CH8.6b The Helmholtz FMM on the assigned locals
- Done: `GlobalAssignment::{Shared, Assigned}`, `HelmholtzFmmBuilder::global_assignment` (agreed in step 2;
  `HelmholtzFmmError::GlobalAssignment`), `HelmholtzFmm::{global_assignment, global_locals}`; the rule on the plan the
  evaluator runs only (`replan_after`, with the near rules of the plan it replaces), so every choice made from a plan is
  `Shared`'s; the weights `cost::helmholtz::global_weight` of the agreed constants (`agreed_level_costs`, shared with the
  cut). Harness `Case::global_assignment`, `--global-assignment`, `Row::global`; scripts `ch8-6-runs.sh`,
  `ch8-6-campaign.sh`, `ch8-6-tables.py`. **`Assigned` the Helmholtz default** by the plan's reading. Report
  `tetraleaf-validate/results/helmholtz-ch8-6.md`; record `docs/helmholtz/tasks/CH8.6.md`; proposal §6.6 amended.
- Tests: `check_global_locals` (`helmholtz_common/checks.rs`; the core, `helmholtz_near`'s VAfterPlan replan,
  `helmholtz_yukawa`'s `Chosen` replan, the work-weighted cut): bit for bit `Shared` and the one-rank FMM, the downward
  rows of levels ≥ 2 over the ranks the one-rank FMM's, the same replans, the refusal; `helmholtz_node`'s
  `check_assigned` (signatures per node); `check_top`; `global_weight`'s unit test.
- Checks: the M6: fmt, Clippy (exec default and `cpu,metal`, validate), `check --features cuda`, docs, the five Helmholtz
  MPI executables and the harness test at 1, 2, 4 (the core, near, Yukawa and node also at 8), `helmholtz_device` on the
  CPU runtime at 1, 2, 4. Kathleen: the campaign 692071–692073 (56 launches, exit 0), `mpi.sbatch` and `check.sbatch`
  (record, "Pending runs"). Self-review by a subagent: no blocking; should-fixes and most nits taken (record).
- Findings: at 4 × 40 the evaluation −9.4 to −19.8 % (AVX-512, AVX2), at 1 and 2 nodes −2.2 to −12.5 %, 4 × 10 within
  ±2 %; strong efficiency 1→4 0.564 → 0.668 (W1 kD 500), 0.579 → 0.631 (kD 1000), 0.683 → 0.737 (W3); the busiest rank's
  `Global` rows −27 to −40 %, still 36–57 % of its modelled compute (level 2's heavy boxes); the rule's plan 0.04–0.29 s
  of the build; every checksum the same, AVX-512 CH8.1d's, AVX2 CH8.2's.
- Decisions: the reading signed off at CH8.6's plan (2026-12-13, "As in the plan (Recommended)") adopted `Assigned`;
  the PR's question 1, 2026-12-14: "Keep constants (Recommended)" (the cost model unchanged under `Assigned`).
- Laplace: not touched (no file of its paths; `tetraleaf-plan` unchanged since CH8.6a).
- Follow-ups: CH7.3's Also now applies (the device
  mirrors the copies); next the gate run for HR, H0 and H8.

## 2026-12-14: CH7.3a The device P2M and L2P kernels
- **Done:**
  - CH7.3 is split into CH7.3a–d: P2M and L2P; P2L and M2P; the dipole terms; the wiring.
  - Decided at the plan: the expansions stay in the evaluator's host stores, and each device call moves its region. No
    exchange is mirrored and no rank count is refused; residency is CH7.1's, an Also on its line.
  - `tetraleaf_kernels::helmholtz_leaf`: `helmholtz_p2m` and `helmholtz_l2p`, with `HelmholtzLeafKind`,
    `HelmholtzLeafLevel` and `default_layout`.
    - In-kernel: Miller's ĵₙ and îₙ, and `orthonormal::leaf`'s recurrence with its derivative columns.
    - The degree is a run-time scalar within the capacities 32–512.
    - The complex path (real or complex charges, multipoles of 1 or 2 planes) and Yukawa's.
    - `LeafLayout::Cube` only, f64 only.
  - Record `docs/helmholtz/tasks/CH7.3a.md`.
- **Tests:** `tests/kernels/leaf/helmholtz.rs`:
  - against the reference within the host batched kernels' contracts (C = 10), p up to 62 and at 120, 245 and 300;
  - adding into initial values;
  - vectors, splits, repeats, the stride and the layouts bit for bit;
  - an L2P entry below `first_box`, the refusals and the panics.
- **Checks:**
  - **The M6:** fmt; Clippy with `cpu` and `cpu,metal`; `cuda` checks of `tetraleaf-kernels` and `tetraleaf-exec`; docs; the
    kernels' CPU-runtime tests.
  - **locust:** the kernels with `cpu,cuda` and the ignored tests (202); Clippy of `tetraleaf-kernels`, `tetraleaf-exec` and
    the workspace; docs; `cargo test --workspace` at opt-level 1 (1715 passed); the final tree's leaf tests, one backend
    per compile log.
- **Findings:**
  - Worst ratio to the contract, times C (it allows 10): P2M 1.47; L2P potential 2.82 and gradient 1.65; at the large degrees
    at most 0.78. The same on the CPU runtime and CUDA.
  - The potentials with and without gradients agree to the last bit on CUDA. On the AArch64 CPU runtime they differ by
    at most 1.31 u_T (`fma_may_split`).
  - First-run compile per variant: CUDA P2M 0.18–0.46 s and L2P 0.20–1.27 s; Grace's CPU runtime 0.06–0.17 s.
- **Decisions:** none asked. The several-ranks question was decided at the plan (CH7.3's Also).
- **Deviations:** the large degrees run in CI, not ignored, since they take 0.4 s.
- **Self-review by a subagent:** one blocking finding fixed (L2P's locals now need a block when there are entries);
  should-fixes and nits taken (the record).
- **Laplace:** not touched (a new module of `tetraleaf-kernels`; its Laplace kernels unchanged).
- **Follow-ups:** CH7.3b, the device P2L and M2P, next in the locust lane; CH7.1's Also on residency.

## 2026-12-14: CH7.3b The device P2L and M2P kernels
- **Done:** `tetraleaf_kernels::helmholtz_leaf` gains `helmholtz_p2l` and `helmholtz_m2p`, with `HelmholtzP2lInputs` and
  `HelmholtzM2pInputs`. Record `docs/helmholtz/tasks/CH7.3b.md`.
  - The X and W lists' frames, exact from the box and leaf coordinates.
  - ĥₙ and k̂ₙ by their upward recursions in the kernel.
  - The factor 4π ik̂ (4πκ̂ on Yukawa); the charges times r̂(t|s).
  - k̂, s and β of the leaf per call (`Level::new(k̂, 1/2)`), as the host's operator calls the reference.
  - P2L has P2M's layout, M2P has L2P's; k̂ = 0 is refused.
- **Tests:** `tests/kernels/leaf/helmholtz/far.rs`:
  - against the reference within the plan's contract (C = 10), stated before the runs;
  - target boxes on levels 2, 9 and 16, M2P's leaves on 15, the entries spread over every direction;
  - p up to 62, then 120, 245 and 300;
  - the identities as CH7.3a's; the refusals and panics.
- **Checks:**
  - **The M6:** fmt; Clippy with `cpu` and `cpu,metal`; the `cuda` checks; docs; the leaf tests.
  - **locust:** the leaf tests per backend; the kernels with `cpu,cuda` and the ignored tests (212); Clippy of the
    kernels, `tetraleaf-exec` and the workspace; docs; `cargo test --workspace` at opt-level 1 (1715 passed); the
    final tree's leaf tests.
- **Findings:**
  - Worst ratio to the contract, times C (it allows 10): P2L 0.97; M2P 1.47 (potential) and 1.05 (gradient).
  - At p ≥ 120 the bound's (n + 1)² factor dominates: 0.11 with P2M's multipoles, 1.5·10⁻⁴ with the top five degrees
    alone, where device and reference agree to about 10 u of the value.
  - First-run compile on CUDA: P2L 0.13–0.38 s and M2P 0.15–1.39 s per variant (0.06–0.80 s with the driver's cache);
    on Grace's CPU runtime 0.05–0.17 s.
- **Decisions:** none asked. The contract was stated in the plan before the runs.
- **Deviations:** the large-degree M2P cases use the reference P2M's multipoles, plus a top-five-degrees case: random
  multipoles of order one there make the bound meaningless (record, "Results").
- **Self-review by a subagent:** nothing blocking; the should-fixes and nits taken (record).
- **Laplace:** not touched (the Helmholtz module of `tetraleaf-kernels`).
- **Follow-ups:** CH7.3c, the dipole terms of P2M and P2L, next in the locust lane.

## 2026-12-14: HR.G, H0.G and H8.G Gate (one run; HR, H0 and H8 closed)
- Done: one `/milestone-gate HR H0 H8` run (the plan to H9.G, decision 10) on `main` at 28debd14. Reports
  `docs/helmholtz/gates/HR.md`, `gates/H0.md`, `gates/H8.md` (the shared parts); review `docs/reviews/2026-12-14-H8.md`
  (two read-only passes on Fable at medium effort). The three milestones' lines condensed (in full in `git show
  28debd14:docs/helmholtz/roadmap.md`); the CH8.1 line ticked (G4).
- Evidence: every task each gate needs merged with no pending run; 86 runs on `main` since 2026-12-08, all green, every
  job at most 51 % of its timeout; the spikes build (`spikes/` and `spikes/fft-plans/`, the M6, no warning). H8: strong
  efficiency 1→4 Kathleen nodes 0.668, 0.631 (W1 kD 500, 1000) and 0.737 (W3) under `Assigned`; checksums the same over
  40–640 ranks and equal to one rank's.
- Runs (Kathleen): 692266, the H2 and H5 gates' cases at 4 × 10 under the 4 GiB cap and `Assigned`, 72 of 72 of our rows
  identical to the gates' (FMM3D `default` out of memory on W2 at 10⁻³, as at the gate; outputs in
  `~/projects/fmm-archive/kathleen/hr-h0-h8-gate/`); 692267, `correctness.sbatch mpi` at 2, 4, 8 and 80 ranks, all passed;
  692286, `correctness.sbatch invariance smoke`, all passed.
- Review: no finding of high severity on the three milestones' record; risk 1 (high) for H9: CH9.1's Alsos are CH9.1d's,
  off the list. Medium: A24 (the cut's reading against the evaluation time), A25 (no non-uniform workload in H8), C18 (the
  second device operator and its event wildcard before CH7.3), L13 (five cost models), T13 (CHA.19 and CI's device code).
- Decisions: the user, 2026-12-14: "Close all three (Recommended)", "Apply C1–C4 (Recommended)", "Accept all
  (Recommended)", "Keep CH9.1d off (Recommended)". Proposal §6.6, §7 and §11 amended (C1–C4, Appendix A); the triage
  applied (CH8.7 and CH8.8 off the list; CHA.20 on the Kathleen lane after CH9.1b; Alsos on CH7.3d, CH9.1b, CH9.1c2, CHA.5,
  CHA.6, CHA.8, CHA.9, CHA.10, CHA.13, CHA.19); `/next-task`: three launches per setting where a default is read (B36), a
  parent line ticked with its last sub-task (G4).
- Corrections in the record: B37's wording (`helmholtz-ch8-6.md`, `helmholtz-ch8-2.md`); the strict check's four-hour
  runs were CH8.1b's (690855), not CH8.1d's, whose 691283 passed at opt-level 1 (G5; `helmholtz-ch8-2.md`,
  `helmholtz-ch8-6a.md`, `tasks/CH8.2.md`, `tasks/CH8.6.md`, the CH8.2 entry above).
- Laplace: not touched (documents, the roadmap and the skill only).
- Follow-ups: CH9.1b next (the Kathleen lane), then CHA.20; the locust lane's CH7.3d with its Also (C18).

## 2026-12-14: CH9.0c1 The Helmholtz and Yukawa dipole P2P kernels
- Done: CH9.0c (off the list; taken by name, the user: `/next-task CH9.0c`) split into CH9.0c1 (the kernels) and CH9.0c2
  (the FMM on them, the dipoles' prices, the times on locust and Kathleen). New in `tetraleaf-simd`:
  - `P2pKernel::evaluate_helmholtz_dipoles` (complex k; real or complex moments, `HelmholtzMoments`, in the leaf chunk's
    order) and `evaluate_yukawa_dipoles`;
  - the pair kernels `arch::p2p::{HelmholtzDipole, YukawaDipole}` on the skeleton, with a moment's 3 or 6 components as
    charge planes (QP ∈ {1, 2, 3, 6});
  - 20 entry points per vector ISA, generated by `arch::dipoles`; the scalar paths are the references' loops.
  The contract (76 + 12 |k| r) u_T and (400 + 48 |k| r) u_T was derived before the runs (design §4.13). Record
  `docs/helmholtz/tasks/CH9.0c1.md`.
- Tests: `tests/p2p/helmholtz_dipoles.rs` (terms, sums, identities, invariance, coincident and empty inputs, panics) and
  the skeleton's K-invariance and identities in `src/arch/tests.rs`. 10⁶ pairs per precision on NEON (M6), AVX2 and
  AVX-512 (Kathleen 692347): at most 10.5u and 35.1u at small |k| r, and 8.6u and 15.3u per unit |k| r beyond.
- Bits: with real moments, k = 0 is Laplace's `evaluate_dipoles` and k = iκ is Yukawa's, bit for bit on every vector ISA.
  Complex moments with Im d = 0 give the real moments' values.
- Checks: the M6 ran fmt, Clippy (the crate on aarch64 and x86_64, the workspace, the examples), the docs, and the
  crate's tests in debug (7.4 s) and ignored release. Kathleen 692347 ran `check.sbatch simd`. The workspace tests and the
  MPI list ran in CI only (no other crate changed).
- Constraint 1: every function of the crate's release rlib is identical to `main`'s, on aarch64 and x86_64, macOS and
  Linux, at the default settings and with one codegen unit. On x86_64, 4 (7) outlined gradient-load closures of the
  Helmholtz (and Yukawa) skeleton are byte for byte merged under the new dipole instantiation's name. No D9, as the plan
  said (signed off: "Go ahead (Recommended)").
- Deviations: the contract's normal-range condition. The first f32 Yukawa sweep hit a subnormal s (f e) at κr = 60.8,
  1,193u against 805u; the derivation had assumed normal intermediates, and the constants did not change. Also: the
  f32 gradient range's factor 4; one test file; the sums' tolerance per C3S.4's rule; the debug run's first pairs. The
  record lists each.
- Self-review by a subagent: no blocking finding in the code; its record items and should-fixes taken (record).
- Laplace: unchanged (its code is `main`'s, above).
- Follow-ups: CH9.0c2 (roadmap). The FMM's dipole P2P on these kernels under every `P2pChoice` but `Reference`, with
  errors within 1.01× the reference's; the near rules' and the cost model's dipole prices per class; the times on locust
  and Kathleen. CH9.1b's dipole rows stay labelled as the reference P2P until then.

## 2026-12-14: CH7.3c The device dipole terms of P2M and P2L
- **Done:** `tetraleaf_kernels::helmholtz_leaf`'s P2M and P2L take dipole sources. Record
  `docs/helmholtz/tasks/CH7.3c.md`.
  - `HelmholtzP2mInputs::source_kind` and `HelmholtzP2lInputs::source_kind`: the densities' chunk (3w moment values per
    point after the charges, one vector on the complex path), checked in the wrappers.
  - Comptime `charges` and `dipoles` flags, the charge pass unchanged; per entry its charges, then its moments.
  - The moments' projections on ρ̂, θ̂ and φ̂ formed once per point; the owners run L2P's derivative columns.
  - 7 cap + 5 staged values per point with dipoles (28.7 kB at capacity 512, within CI's 32 kB L1d); `default_layout_for`
    fits the tile.
- **Tests:** `tests/kernels/leaf/helmholtz/dipoles.rs`:
  - against the reference within the plan's contract (C = 10), stated before the runs, dipoles alone and with charges;
  - P2M's leaves with the centre, corners and z-axis; P2L's target boxes on levels 2, 9 and 16; p up to 62, then 120, 245
    and 300; every path, Yukawa's two columns included;
  - the order against the charges' launch then the moments' per entry, Yukawa's columns, splits, repeats, the stride,
    the layouts, adding; the refusals and panics.
- **Checks:**
  - **The M6:** fmt; Clippy without features, with `cpu` and `cpu,metal`; the `cuda` checks; docs; the leaf tests (16 of
    16).
  - **locust:** the leaf tests per backend; the kernels with `cpu,cuda` and the ignored tests (265); Clippy of the kernels,
    `tetraleaf-exec` and the workspace; docs; `cargo test --workspace` at opt-level 1 (1715 passed); the final tree's
    dipole tests and Clippy.
- **Findings:**
  - Worst ratio to the contract, times C (it allows 10): P2M 0.62, P2L 0.56, the same on the CPU runtime and CUDA; at
    p ≥ 120 at most 0.28.
  - Every identity bit for bit on CUDA; across kernels within `SPLIT_ULPS` on the AArch64 CPU runtime.
  - First-run compile per dipole variant: CUDA 0.21–0.91 s, Grace's CPU runtime 0.08–0.20 s.
- **Decisions:** none asked. The contract was stated in the plan before the runs.
- **Deviations:** the plan's 9 cap + 1 staged values per point became 7 cap + 5: at 9 cap + 1 CI's CPU runtime (32 kB
  L1d) refused p = 300 with dipoles (record, "Deviations").
- **Self-review by a subagent:** nothing blocking; the should-fixes and most nits taken (record).
- **Laplace:** not touched (the Helmholtz module of `tetraleaf-kernels`).
- **Follow-ups:** CH7.3d, the four leaf kinds on the device in `HelmholtzDevice`, next in the locust lane.

## 2026-12-14: CH7.3d The leaf operators on the device
- **Done:** `HelmholtzDevice` (`tetraleaf-exec/src/helmholtz/device.rs`) runs P2M, L2P, M2P and P2L with CH7.3a–c's kernels
  by default, beside CH7.2c's P2P; `HelmholtzFmmBuilder::host_fallback` puts any of the five on the host. CH7.3 is done
  (CH7.3a–d). Record `docs/helmholtz/tasks/CH7.3d.md`.
  - Each call as the host's level call: the host's k̂, s, β, leaf degree p and stride q (k r_l and `Level::new(k̂, 1)` for
    P2M and L2P; the leaves' `k_hat` and `Level::new(k̂, 1/2)` for P2L and M2P), none on a pruned level, the host operator
    above the kernels' degree 510.
  - The expansions stay in the evaluator's host stores (CH7.3's decision): per call the level's multipoles or the
    window's locals up to one device buffer, P2M and P2L download them; every exchange runs on the host stores.
  - The views `p2m`, `x` (re-based to the local window), `w`, `l2p` and `BoxCoordinates` uploaded at attach.
  - `host_data` lists its ten events, each no-op with its reason (review 2026-12-14, C18).
- **Tests:** `tests/helmholtz_device.rs`: `check_device` (P2P alone against 10⁻¹², CH7.2c's; the default placement by the
  plan's reading), each leaf kind alone (`check_each_kind`), the stride path at ε = 10⁻⁸ under `PlaneWaveRaise::M2l`
  (`check_raised`), dipoles on both placements, the defaults at kD = 100 and on Yukawa at κD = 30 (pruning asserted).
- **Checks:**
  - **The M6:** fmt; Clippy of `tetraleaf-exec` without features, `cpu` and `cpu,metal`; the `cuda` check; docs; the unit
    test; `helmholtz_device` with `cpu` in release at 1, 2 and 4 ranks.
  - **locust:** `helmholtz_device` with `cuda`, `cpu` and `cpu,cuda` (1, 2 and 4 ranks); Clippy of `tetraleaf-exec` with
    `cpu,cuda` and of the workspace; `cargo test --workspace` at opt-level 1 (1741 passed) and the doctests (184); the
    MPI list at 2 and 4 ranks (36 of 36); docs; the final tree's `helmholtz_device` at 1 and 2 ranks and Clippy.
- **Findings:**
  - With the five kinds on the device, device − host 0.4–5.8·10⁻¹⁶ relative L2 on every case but the defaults at kD = 100:
    2.9–3.1·10⁻¹¹, 1.0–1.1·10⁻³ of the host's error, all from P2M. The host's own two P2M paths (batched, reference) differ
    by 2.9–3.0·10⁻¹¹ there. Errors against the direct sum within 8.4·10⁻⁶ of the host's; P ranks bit for bit.
  - First-run compile per variant: CUDA 0.14–0.54 s, Grace's CPU runtime 0.06–0.16 s; capacity 32 everywhere but the stride
    case's 64 (47 variants in the test).
- **Decisions:** none asked. The reading (a hundredth of the host's error; the errors within 0.1 %) was stated in the plan
  before the runs.
- **Deviations:** the plan's pruned case cannot exercise the skip: pruning stops above the coarsest occupied leaf, so no
  leaf call has work on a pruned level (record, "Pruning"). Diagnostics added after the first run: each kind alone and the
  host's two P2M paths at kD = 100.
- **Self-review by a subagent:** nothing blocking; the should-fixes and most nits taken (record).
- **Laplace:** not touched (`helmholtz/device.rs`, `helmholtz/fmm.rs`'s docs, two crate-private accessors in
  `helmholtz/operator.rs`, the test, the crate's `CLAUDE.md`).
- **Follow-ups:** none new. The expansions resident on the device and the exchanges mirrored are CH7.1's Also; the
  per-call transfers' cost is CH7.6's. Next in the locust lane: CH7.1.

## 2026-12-14: CH9.0c2a The FMM's dipole P2P on the SIMD kernels
- Done: CH9.0c2 (off the list; taken by name, the user: `/next-task CH9.0c2`) split into CH9.0c2a (the operator on the
  kernels, its accuracy and times) and CH9.0c2b (the dipoles' prices). The Helmholtz operator's dipole P2P now runs
  `evaluate_helmholtz_dipoles` (one call per leaf pair into the vector's two planes, the chunk's moments as they are, or
  times r̂(s|t)) and `evaluate_yukawa_dipoles` (per column) under every `P2pChoice` but `Reference`.
  `tetraleaf-validate`'s new MPI-free example `helmholtz_dipole_p2p` times the kernels per pair; `ch9-0c2a-runs.sh` and
  `-tables.py` drive and read the runs. Report `tetraleaf-validate/results/helmholtz-ch9-0c2a.md`, record
  `docs/helmholtz/tasks/CH9.0c2a.md`.
- Tests: `check_dipole_kernels` (every ISA against `Reference` within 10⁻¹³, measured at most 5.8·10⁻¹⁶; Scalar with the
  reference's leaves `Reference`'s bits; `Auto` the detected ISA's bits). `check_dipoles`' thread and one-rank
  identities run the kernels. The MPI list passed at 1, 2 and 4 ranks on the M6.
- Runs: CH9.0b2's matrix against `main`'s binary under the same defaults (the same class and tree; `--p2p reference`
  takes x86's class, amended before any run). 489 rows within 1.01× + 10⁻¹⁵: NEON (M6) 210, AVX-512 (Kathleen 692455)
  255, AVX2 24. Times on Kathleen 692456 and locust, three launches per setting, A B B A A B:
  - the FMM's P2P 10.2–10.8× and 2.7–3.1× faster, the evaluation 3.5–3.9× and 1.9–2.1×;
  - per pair, AVX-512 6.2–20.8×, AVX2 2.3–10.5×, NEON 1.1–4.8× faster;
  - a dipole costs 1.1–1.6× a charge.
- Decisions: none for sign-off; the plan's reading was fixed before the runs (record).
- Laplace: unchanged (Helmholtz files, an example, tools).
- Follow-ups: CH9.0c2b (roadmap), the dipoles' prices from these ratios. CH9.1b's dipole rows run the kernels if it
  launches after this merges.

## 2026-12-15: CH7.1a The device RCR kernels
- **Done:** CH7.1 split into CH7.1a–c and CH7.8 added (the user, 2026-12-15: "a, b; c after CH7.4", "Keep per-call
  regions (Recommended)"); CH7.1a's kernels. Record `docs/helmholtz/tasks/CH7.1a.md`.
  - `tetraleaf_kernels::helmholtz_rcr`: M2M, L2L and Rotation's M2L as one level call each, `HelmholtzTables`' three steps
    (z by −φ, the transposed y-block, the coaxial step real per plane or complex on the parts, the y-block, z by φ, added);
    real k, complex k and Yukawa; one or two planes; p_in ≠ p_out and raised levels (q ≥ p).
  - The degree a run-time scalar within comptime `CAPACITIES` (7 to 119). Shared memory bounds it: `rcr_max_degree`
    gives 31 on CI's and Grace's CPU runtime, 47 on the M6's, 84 on the H100 (the real path 119).
  - `RcrLayout::Cube`, one unit on the CPU runtime; f64 only.
  - `tetraleaf_tables::helmholtz::device`: read-only arrays of the coaxial steps, the block sets and each shift's
    geometry, which restate the applications bit for bit.
- **Tests:** `tests/kernels/translate/helmholtz_rcr.rs` and the tables' `device_arrays.rs`. The contract was stated
  before the runs: every value within C (p + 1) u A of the tables, C = 10, A the magnitude chain.
  - M2M and L2L on levels 2–4 (full, adaptive, raised) and at q to 84.
  - M2L over the 316 offsets at q = 3–84, stored and per-call blocks.
  - Both at f64's range: the translations at q = 41, the M2L at the capacity below its limit of 86–87.
  - The identities and the refusals.
- **Checks:**
  - **The M6:** fmt; Clippy and docs of both crates (kernels without features and with `cpu,metal`); the `cuda` check;
    the tables' tests; the kernels' suite with `cpu` (118); `print_the_hashes` against `main`.
  - **locust:** the kernels with `cpu,cuda` and the ignored tests (277); Clippy of the kernels (`cpu,cuda`) and of the
    workspace; the tables (385); `cargo test --workspace` at opt-level 1 (1748); the doctests (184); the final tree's
    RCR tests per backend and Clippy.
- **Findings:**
  - Worst 0.674 of C = 10 at q = 3 (Yukawa κD = 30, the cancelling case), falling to 0.043 at q = 84. The same on the M6,
    Grace and the H100.
  - Every identity bit for bit, with no fma split on AArch64.
  - First-run compile per variant: CUDA 0.09–1.44 s (27 variants), Grace's CPU runtime 0.09–0.41 s (16). One variant per
    capacity, not per degree.
  - The tables' hashes are `main`'s.
- **Decisions:** the split and the residency, as given above. No question for sign-off.
- **Deviations:** "into a non-zero output against zero plus the add" is not an identity (the contract covers it); levels
  2–4, not 2–5; the range case at the capacity below the M2L's limit, with the translations at theirs added.
- **Self-review by a subagent:** one blocking defect, fixed. A plan of another view could let a source fall below the input
  slice; the kernel now skips such an entry. Its should-fixes taken (record).
- **Laplace:** not touched (new modules; the tables' bits unchanged).
- **Follow-ups:** CH7.1b (the wiring into `HelmholtzDevice`, with the compile time per backend and degree on the first
  device FMM), next in the locust lane; then CH7.4, CH7.1c.

## 2026-12-15: CH9.1b The Kathleen runs
- Done: CH9.1's Kathleen campaign (the two-hour budget of #344) and our multi-node rows. Report
  `tetraleaf-validate/results/helmholtz-ch9-1b.md`, record `docs/helmholtz/tasks/CH9.1b.md`; outputs in
  `fmm-archive/kathleen/runs/ch9-1b/`. Tools: `ch9-1-runs.sh`'s `NODES` (ours over several nodes);
  `ch9-1c-tables.py splits` and `nodes`, and one tie-break in `compare` and `splits`.
  - One node (692477, node-c11a-091, 1 h 26 min): the 20 rows at T3, FMM3D at REPEAT 1, CH4.5's grid imported; 1,031
    launches, none failed. Ours at 40 × 1, 4 × 10, 2 × 20 and 1 × 40.
  - The node's split under `Assigned` (A27): 4 × 10, at a gmean of 1.070 of each case's best over 51 cases (2 × 20
    1.187, 1 × 40 1.229, 40 × 1 1.943). 40 × 1 is best on W1 at kD = 500 and on W2 and W3's large rows at 10⁻³ and 10⁻⁶.
  - The comparison (CH9.1c1's reading, each case's best split): ours ÷ FMM3D gmean 0.48 (closest) and 0.52 (within
    5 %), 0.07–2.82; one thread 0.35. 9 cases above 1.1× (W1–W3 at kD = 10, W4's sphere at 10⁻³), for CH9.1c2.
  - The dipole rows ran again (692513) after CH9.0c2a merged during the campaign. The reference P2P had flagged them at
    10⁻⁸ (1.36, 1.55); on the SIMD P2P they are 0.33–0.65.
  - Multi-node (692478, 4 nodes, labelled apart): strong efficiency to 4 nodes 0.46–0.74 on build + evaluation and
    0.61–0.92 on the evaluation alone; to 2 nodes 0.74–0.95.
- Tests: `ch9-1c-tables.py selftest` (splits: a tie, the means, the minimum per measure; nodes: the efficiency, a
  missing count; compare's tie-break). `ch9-1-runs.sh` with `DRY_RUN=1` (the bindings at 1, 2 and 4 nodes, the
  refusals) and `shellcheck`.
- Runs' checks:
  - Every case of ours has one checksum over splits, launches and 1, 2 and 4 nodes.
  - Ours within ε: at most 0.335 ε at the samples over 606 launches, 0.24 ε at every target.
  - The worst box at most 15.7 ε.
- Checks:
  - Ran: `cargo fmt --check`, `shellcheck` and the three Python selftests on the M6; the self-review regenerated every
    table from the archive.
  - Not run: Clippy, the docs, the workspace tests and the MPI script. No Rust differs from `main`; CI runs them on the
    PR.
- Decisions: the user, 2026-12-15, given in this session:
  - "4 splits (Recommended)": ours at four splits on Kathleen;
  - "As proposed (Recommended)": the multi-node rows;
  - "4 splits (Recommended)": CH7.6 at four splits on locust too, an Also on its line.
- Laplace: not touched (tools and documents).
- Follow-ups:
  - CH9.1c2: its Also names Kathleen's out-dir and trace list.
  - CH7.6: its Also (four splits).
  - CHA.20: next in the Kathleen lane.

## 2026-12-15: CH7.1b M2M, L2L and Rotation's M2L on the device
- **Done:** `HelmholtzDevice` (`tetraleaf-exec/src/helmholtz/device.rs`) runs M2M (each upward pass), L2L and the
  Rotation levels' M2L with CH7.1a's `helmholtz_rcr` by default, beside P2P and the leaf operators;
  `host_fallback` takes any of them back to the host. Record `docs/helmholtz/tasks/CH7.1b.md`.
  - **At attach:** the plan's grouped views (`m2m_local`, `m2m_global`; `l2l` and `v` re-based to the local window) and
    per level the RCR tables' arrays (`tetraleaf_tables::helmholtz::device`; M2L blocks formed by `y_blocks` where the
    level stores none).
  - **Per call:** the host stores' input and output regions up, one launch, the output down (the user, 2026-12-15:
    "Keep per-call regions (Recommended)").
  - **On the host:** pruned levels, M2L's override `Off`, any level above `rcr_max_degree`, and every M2L level that is
    not Rotation's (the waves, the diagonal form, Batched, Dense, Classes). Those M2L calls reach the host operator on
    every rank.
  - `HelmholtzOperator::rotation_level` mirrors the host's M2L dispatch.
- **Tests:** `tests/helmholtz_device.rs`, by CH7.3d's reading (stated in the plan before the runs):
  - every case on the default placement with all eight kinds on the device, and again under `HelmholtzM2l::Rotation`;
  - each of the seven expansion kinds alone beside P2P;
  - `check_translations_launch`: each translation launches more than its host fallback;
  - the transfer formula with the translations; the unit test of the degree rule.
- **Checks:**
  - **The M6:** `helmholtz_device` at 1 and 2 ranks; Clippy; the `cuda` check; docs; unit tests.
  - **dps31** (correctness): `helmholtz_device` at 1, 2 and 4 ranks; Clippy; `cargo test --workspace` at opt-level 1
    (1749); doctests (184); MPI list (36 of 36).
  - **locust:** `helmholtz_device` at 1, 2 and 4 ranks, and the final tree at 1 and 2; the compile-time runs; Clippy.
- **Findings:**
  - The worst fraction is 1.1·10⁻³ of the host's error: CH7.3d's P2M at kD = 100, the host's own two-path spread.
  - The translations are at most 2.3·10⁻⁴ (M2M at kD = 100), elsewhere ≤ 3·10⁻⁶.
  - Error ratios ≤ 8.5·10⁻⁶; P ranks bit for bit on every backend.
  - RCR first-run compile, measured on a quiet node: CUDA 0.05–0.30 s and Grace 0.09–0.32 s per variant, 11 variants
    each, one variant per capacity.
- **Decisions:** none asked.
- **Deviations:**
  - The workspace checks ran on dps31: locust was busy with the Mac lane's CH9.0c2b timing campaign.
  - My first locust run overlapped that lane's A/B phase. The lane reran it after a message between the sessions; my
    final run gated on a quiet node; the first run's compile times are discarded.
- **Self-review by a subagent:** nothing blocking. Its should-fix taken: assert each translation's launches, not only that
  a Rotation level exists.
- **Laplace:** not touched (`helmholtz/device.rs`, crate-private accessors in `helmholtz/operator.rs`, docs, the test).
- **Follow-ups:** none new. CH7.4 is next in the locust lane (its *Needs*, CH7.1b, now met), then CH7.1c. The transfers'
  cost is CH7.6's; resident expansions are CH7.8's.

## 2026-12-15: CH9.0c2b The dipoles' prices
- Done: `DipolePrices`, the ratios per unit of the dipole part's cost over the charge's, for P2P, its potential, P2M and
  P2L per source point; × r for dipoles, × (1 + r) for both.
  - It scales the near rules' and the cost model's prices per class and kind of k.
  - `HelmholtzFmmBuilder::dipole_prices(DipolePricing::{Charges, Measured, Named})` and `priced_near_costs`,
    `priced_cost_model`.
  - The harness's `--dipole-prices`.
  - Report `tetraleaf-validate/results/helmholtz-ch9-0c2b.md`, record `docs/helmholtz/tasks/CH9.0c2b.md`.
- Runs:
  - The ratios: in the FMM, the same trees with charges and with dipoles (Kathleen 692634, locust). P2P 1.31, 1.59 and
    1.35 on the complex path (AVX-512, AVX2, NEON); P2M about 11 (Yukawa 8.2–8.8); P2L unmeasured, taking the P2P's.
  - The A/B, measured against charge prices (Kathleen 692642, locust): 1.010×, 0.994× and 1.002×, so no class adopts and
    the default stays `Charges`.
  - locust's A/B ran three times: one pass overlapped the locust lane's builds, one used P2L at 1, which moved the X rule
    the wrong way (found by the self-review).
- Tests: `the_dipoles_prices`, `the_measured_dipole_prices`, `tests/helmholtz/dipole_prices.rs`, `check_dipole_prices`
  (`helmholtz_near`), `check_defaults_dipoles` (the harness).
- Decisions: signed off on #365 (the user: "1-3 as recommended"): the adoption as read (`Charges` the default); CH9.0c3
  added off the list; no fuller P2M form.
- Laplace: unchanged.
- Follow-ups: CH9.0c3 (roadmap, question 2). CH9.0, CH9.0c and CH9.0c2 are done.

## 2026-12-15: CHA.20 Kathleen's strict check at opt-level 1
- Done: `tools/kathleen/jobs/check.sbatch` builds its two test steps (`root`'s `cargo test`, `strict`'s `cargo test
  --workspace --no-fail-fast`) at CI's opt-level 1 with line tables only, into `target/opt1` (each the submission's where
  it exports one; `TEST_TARGET_DIR` for the directory). Clippy, the docs, `simd-test` and the release steps keep `target/`
  at the default profile, as in CI and `/verify`. A `=== test steps' dev profile` line opens the log. Updated: the
  scripts' headers, `tools/kathleen/README.md` (the jobs table, "Timeouts") and the root `CLAUDE.md` ("Checks"). Record
  `docs/helmholtz/tasks/CHA.20.md`.
  - `check.sbatch root strict`, job 692652: every step passed in 38.5 min of its four hours, from a cold tree (at
    opt-level 0 four tasks' jobs ran out of the four hours).
  - `mpi.sbatch 1 2` after it in the same tree, job 692668: 36 launches passed. Its build re-linked the octree examples:
    the workspace's features differ from the per-package builds, and the examples launch from the uplifted path. So the
    two jobs share `target/opt1` one after the other, not at once; the scripts and README name the variables that
    separate them.
  - Kathleen's quota: 204 → 85 GiB after removing the build directories of 18 merged tasks' trees (README's cleanup).
- Tests: no Rust changed. `bash -n` and `shellcheck` of the two scripts (info notes only, both pre-existing). The two
  jobs are the test.
- Checks: ran the two Kathleen jobs above. Not run: the M6's cargo checks (no Rust file changed); CI runs them on the PR.
- Decisions: none; no question for sign-off.
- Laplace: not touched (job scripts and documents). The tests build at CI's profile: debug assertions on, no float
  result changes.
- Follow-ups: none. The Kathleen lane's list is done; it waits for H7.G and H9.G.

## 2026-12-15: CH9.0c3 A batched host dipole P2M and P2L
- Done: `LeafDipoles` (`tetraleaf_tables::helmholtz::leaf::dipoles`). It forms the dipole terms of P2M and P2L for a
  leaf's points 16 lanes at a time:
  - the gradient of the basis functions projected on ρ̂, θ̂, φ̂;
  - `derivative_columns` and the per-lane radial routines;
  - the lanes summed in `LeafP2m`'s fixed order.

  The operator's dipole P2M and P2L run on it under batched leaves; the reference per point stays with
  `reference_leaves`. `DipolePrices`' P2M constants are remeasured. Report `tetraleaf-validate/results/helmholtz-ch9-0c3.md`,
  record `docs/helmholtz/tasks/CH9.0c3.md`.
- Runs (Kathleen 692691, locust):
  - The dipoles' P2M 0.18–0.24× `main`'s, the evaluations 0.77–0.95× (AVX-512) and 0.89–0.99× (NEON), the errors
    equal; the reading kept the kernel.
  - A dipole's P2M costs 2.07 / 2.08 / 2.35 times a charge's on the complex path (AVX-512 / AVX2 / NEON), 1.80–1.86 on
    Yukawa (8–11 before).
  - P2L is still unmeasurable (no level reached 10⁴ units).
- Tests: `leaf_dipoles.rs` (the contract, C = 10, worst 0.43); `check_dipole_leaves` (within 1.01× and 10⁻¹⁰ of the
  reference leaves, P2L on real k, damped complex k and Yukawa).
- Decisions: none needed (the reading fixed in the plan; `Measured` stays opt-in).
- Laplace: unchanged.
- Follow-ups: none.

## 2026-12-15: CH7.4a The device kernels of the diagonal form
- **Done:** CH7.4 split into CH7.4a (the kernels) and CH7.4b (the wiring). `tetraleaf_kernels::helmholtz_diagonal`:
  S → F, the pairs and F → R of `tetraleaf_tables::helmholtz::diagonal` on the tables' own values, in f64. Record
  `docs/helmholtz/tasks/CH7.4a.md`.
  - **The transforms** (D10: as a GEMM): the gather, the Legendre and φ products as one batched shared-memory GEMM
    (`fma`, k ascending, descriptors per level built at upload and checked at every launch), E ± O, the azimuths'
    combination and fold, the scatter.
  - **The pairs:** one unit per accumulator sample, the row's entries in row order, offsets read through the classes'
    maps.
  - **Run-time degree:** no comptime degree, so one variant per kernel and layout: 28 variants compile in 0.63 s on
    Grace and the H100.
  - `tetraleaf-tables`: the conversions' layout accessors (`legendre_offsets`, `phi_offsets`, `bases`, `azimuth_map`),
    restated bit for bit by a new test.
- **Tests:** `tests/kernels/translate/helmholtz_diagonal.rs` (seven tests on the CPU runtime, nine on CUDA) and the
  module's unit tests.
  - Conversions within 6.3 u of their 256 u contract against `Conversions` and ref (p to 245).
  - The pair within 1.47 of 4 (n + 1) u A.
  - The chain per offset and per whole row: within 0.033 E of the host chain's, at the host's own worst against RCR
    (0.480 of 2E), error ratio ≤ 1.07.
  - Every call bit for bit a host `mul_add` replica on the M6 and the H100 (Grace within the fma split).
  - Batches, launches, rows, vectors and GEMM sides bit for bit; refusals.
- **Checks:**
  - **The M6:** fmt; Clippy (kernels without features and `cpu,metal`; tables); the `cuda` check; docs; the two crates'
    tests.
  - **locust:** the strict Clippy, docs, `cargo test` and `cargo test --workspace` at opt-level 1; the kernels' suite
    with `cpu,cuda --include-ignored` (248 tests); the new tests again on the final tree.
  - **Not run:** Metal (the module is f64 only), the MPI script and D9 (no exec, plan, octree or Laplace path changed).
- **Decisions** (the user, 2026-12-15, given in this session):
  - "Accept (Recommended)": #367's question 1, the chain's reading after the data (Deviations: 256 u and 1.01× were
    below the form's own rounding).
  - "Per rank on device (Recommended)": CH7.4b's source signatures, per rank on the device under every `NodeTables`
    (its roadmap line).
- **Deviations:** the chain's reading; the formula's degree; no β; `Cube { side }`. The self-review found two
  release-build out-of-bounds paths (a box below `first_box`, a pairs view used with other transfers), fixed and tested.
- **Laplace:** not touched (a new module in `tetraleaf-kernels`, read-only accessors in the Helmholtz part of
  `tetraleaf-tables`; the tables' bits unchanged).
- **Follow-ups:** CH7.4b (the wiring; the source signatures per rank on the device, decided), then CH7.1c.

## 2026-12-15: CHA.16 `helmholtz_node`'s debug time
- Done: `tetraleaf-exec/build.rs` sets `cfg(tetraleaf_unoptimized)` at opt-level 0.
  - Under it `helmholtz_node` leaves to the opt-level-1 runs its five cases whose runs take seconds unoptimised, each
    named: the diagonal form direct with `check_fill_store`, in f32, at two threads; `check_assigned`;
    `check_signature_budget`.
  - Record `docs/helmholtz/tasks/CHA.16.md` (the coverage before and after).
- Runs (the M6, test durations):
  - The one-rank opt-level-0 run takes 41.1 s at load 5–6, against 141.5 s at load 2 before.
  - At opt-level 1 every case runs at 1, 2 and 4 ranks (8.5, 7.4, 6.1 s).
- Decisions: none. The *Done when*'s debug-budget option, with the optimisation level, not a time, deciding (`mpi_exec`'s
  budgets would also skip in CI).
- Laplace: unchanged (a build script setting a cfg that one test reads).
- Follow-ups: none.

## 2026-12-15: CH7.4b The diagonal form on the device
- **Done:** `HelmholtzDevice` (`tetraleaf-exec/src/helmholtz/device.rs`) runs the M2L of every level whose host M2L is
  the diagonal form on CH7.4a's kernels by default. Record `docs/helmholtz/tasks/CH7.4b.md`. CH7.4 is done (CH7.4a–b).
  - **At attach, per level:** the conversions and transfer functions uploaded; from the plan's V view the slots (ascending
    box index, the host's numbering), the targets with a diagonal pair and their entries in row order, and the other
    pairs as a grouped view.
  - **Per call:** S → F in batches, per chunk of targets the pairs and F → R (256 MiB per working buffer), then the other
    pairs on `helmholtz_rcr`, or on the host after the download where the degree is above the kernels'; each target's
    order the host's.
  - **Signatures per rank with a device** (`signatures_per_node` false; the user at CH7.4a: "Per rank on device
    (Recommended)"): no node collective in any diagonal level call.
  - `HelmholtzDeviceCounters::diagonal_launches`, `diagonal_host_pairs`; the doc-hidden test aid
    `HelmholtzFmmBuilder::diagonal_rcr_on_host`; `HelmholtzOperator::diagonal_device_level`.
- **Tests:** `tests/helmholtz_device.rs`: `check_diagonal_launch` (the form taken, its calls launched, none with M2L on
  the host) and `check_diagonal_device` on the cube at kD = 20 + 2i (whole level, debug), the cube at kD = 20, ε = 10⁻⁶
  under Rotation and the rule (mixed, real k), the defaults on the clusters at kD = 100, 200 and 100 + 2i (mixed), and
  the mixed cases with the other pairs on the host; the kD = 100 defaults with M2L on the host. Unit tests:
  `keep_groups`, `signatures_per_node_only_on_the_host`.
- **Findings:** device − host 2.5·10⁻¹³ to 4.9·10⁻⁹; within 0.08–0.14 % of the host's error on the cases at kD ≥ 100.
  6.5 % on the low-frequency mixed case (degree 15 at k a ≈ 2–4), where the form's error is its rounding and the host's
  own two φ-step paths differ by 3.8·10⁻⁹ against device − host 4.8·10⁻⁹. Every device error within 1.0032 of the
  same FMM's without the form. P ranks bit for bit at 2 and 4 ranks on Grace and the H100.
- **Checks:** the M6: fmt, Clippy (`cpu,metal`, none), the `cuda` check, docs, `helmholtz_device` at 1 rank (CPU
  runtime). locust: Clippy `cpu,cuda`, `helmholtz_device` with CPU runtime and CUDA at 1, 2 and 4 ranks (the final tree),
  the workspace's Clippy, docs, `cargo test` and `cargo test --workspace` at opt-level 1, the MPI list at 2 and 4.
- **Decisions:** #370's question 1, the low-frequency case's reading after the data (the user, 2026-12-15, given in
  this session: "Accept (Recommended)").
- **Deviations:** that reading; the cases the test's clusters, not the harness's W1 (no Helmholtz device backend in
  the harness); the plan's `Tolerance(0.1)` case dropped (the rule already took whole levels there); the test aid for the
  host path.
- **Laplace:** not touched (the Helmholtz device operator, builder and operator; the test).
- **Follow-ups:** CH7.8's Also (the host's unused per-rank signature store with a device). Next in the locust lane:
  CH7.1c.

## 2026-12-15: CHA.7f The level tolerance once
- **Done:** each level's tolerance ε_l is derived once, by the degree rule (`DegreeRule::level_tolerance`, on every level
  `level_tolerances`), and returned with the degrees (`Degrees::resolve_levels` → `ResolvedDegrees`). The builder hands
  it to `HelmholtzOperator` in one setter, `with_level_tolerances`, in place of the FMM's ε and the two terms
  (`with_plane_wave_term`, `with_plane_wave_complex_term`, removed). The operator's `term_tolerance` no longer derives it
  from k̂₀, and the builder's waves before the plan read the same vector. Record `docs/helmholtz/tasks/CHA.7f.md`
  (review 2026-12-08, L12, with P19's setter drift).
- **Tests:** `tests/helmholtz/degree.rs`' `the_level_tolerance_is_the_degrees` (each degree meets its ε_l; ε elsewhere)
  and `the_level_tolerance_against_the_removed_derivation`. The second is bit for bit on dyadic domains; 134 of 5,040
  differ elsewhere, by at most 3 ulps (bound 8). `check_complex_pruning_default` and `check_yukawa_term_waves` hold the
  operator's vector equal to the degrees'.
- **Bits:** every output bit for bit `main`'s. `helmholtz_accuracy`'s checksums against `main`'s binary
  (`cha-7a2-runs.sh` stages real, yukawa, complex, trees at 1 and 2 ranks on the M6): 8,760 cells, 55 checksums, all
  equal, on the points' bounding-box domains (not dyadic).
- **Checks (the M6):**
  - fmt, Clippy (default, examples, workspace all targets; `rustfft`; validate), docs `-D warnings`, the `cuda` check;
  - `cargo test` and `--workspace` at opt-level 1;
  - the MPI list at 2 and 4 ranks (36 runs passed: the Helmholtz core 31.9 and 26.8 s, M2L 75.9 and 70.2 s, near
    12.5 and 11.0 s, Yukawa 69.9 and 61.8 s).
  - The two new tests run in under 0.01 s at opt-level 0 (`tests/helmholtz`, no debug-time change).
- **Decisions:** none.
- **Deviations:**
  - `resolve_levels` is a new method beside `resolve_with`, not a new return type of `resolve_with`.
  - `with_plane_wave_tolerance` now refuses ε outside (0, 1).
  - ε_l bit for bit only on dyadic domains; the outputs bit for bit everywhere run.
- **Laplace:** not touched (only `helmholtz/` and its tests); no D9.
- **Follow-ups:** none.

## 2026-12-15: CHA.13 The machine-class constants in one place
- **Done:** `tetraleaf-exec/src/helmholtz/machine.rs` (crate-private): `MachineClass` (scalar, NEON, AVX2, AVX-512),
  `MachineClass::of(isa)`, and one `MachineConstants` per class. Each table holds every constant the class chooses:
  - the near rules' costs (and Yukawa's), the time rule's, the cost model, Yukawa's M2L costs, the dipoles' prices;
  - Batched's and Yukawa's crossovers, the waves' override, the m* tables, the points per leaf.
  The fourteen public functions keep their signatures and read it; no `match isa` is left in them. The public
  constants stay beside their types. Record `docs/helmholtz/tasks/CHA.13.md` (reviews C8, L10, L13).
- **Tests:**
  - `tests/helmholtz/machine.rs` pins every function's partition for each ISA. Its five tests were written on
    `main`'s functions first; `machine.rs`' unit test pins the dipole prices by name.
  - `the_two_models_price_the_pairs_alike` relates the time rule's and the cut model's diagonal-over-RCR price per
    class (band [1, 5], set before the test).
- **Finding:** the two models disagree by 1.66–4.24× (x86) and 1.38–2.43× (NEON), the largest part from the cut
  model's step at q ≥ 90. Not changed here: CHA.13a, off the list.
- **Bits:** every output bit for bit `main`'s. `helmholtz_accuracy`'s checksums against `main`'s binary
  (`cha-7a2-runs.sh` real, yukawa, complex, trees, 1 rank, M6): 4,380 cells, 53 checksums, equal.
- **Checks (the M6):**
  - fmt, Clippy (default, examples, workspace all targets, `rustfft`), docs `-D warnings`, the `cuda` check;
  - `cargo test` and `--workspace` at opt-level 1, and the MPI list at 2 and 4 ranks (36 passed), on the code
    commit;
  - the lib and operator tests (30, 175) on the final tree, after the self-review's test and doc fixes.
- **Decisions:** none (the user asked for an off-list task for the Mac lane and named it).
- **Deviations:**
  - The constants are referenced from the class tables, not moved.
  - A later ISA takes NEON's class (before, each function had its own fallback; no output changes).
  - `wx_crossovers` stays its own ratio (constraint 1).
  - The 2026-12-03 C8 "agreed once" is not done.
- **Laplace:** not touched (`CALIBRATIONS` named only); no D9.
- **Follow-ups:** CHA.13a (the two models' diagonal pair; off the list).

## 2026-12-15: CH7.1c The stacked GEMM of the matrix M2L levels on the device
- **Done:** `HelmholtzDevice` runs the M2L of every level whose host M2L is Batched's or Dense's on the device, on
  Laplace's grouped GEMM (`tetraleaf_kernels::translate::grouped`), unchanged. Record `docs/helmholtz/tasks/CH7.1c.md`.
  CH7.1 is done (CH7.1a–c).
  - **The form** (decided at the plan, within the roadmap's choice): the split planes as columns of n values. Per V offset
    d, the real products of proposal §4 are entries of their own, with the tables as groups: A_i, A_r, −A_i for two
    multipole planes; Batched's A_r, A_i for one; Yukawa's A. Each local plane takes the host's products in the host's
    order.
  - **Storage:** the two-plane levels hold −A_i beside A_i (1.5× Batched's bytes).
  - **Placement:** Classes stays on the host, and so does a level above order 441 (p > 20).
  - **New API:** `HelmholtzOperator::matrix_device_level` (crate-private), the private `helmholtz/device/matrix.rs`
    (the tables' layout and the view), and `HelmholtzDeviceCounters::matrix_launches`.
- **Tests:** `tests/helmholtz_device.rs`:
  - `check_matrix_launch` (launches with M2L on the device, none without);
  - `check_matrix_locals` (M2L alone on the device: the locals of every matrix level within 10⁻¹² relative L2 of the
    host's);
  - `check_device` under `HelmholtzM2l::Batched` (1 and 3 vectors) and `Dense` on real k with two and one multipole
    planes, complex k, and Yukawa with one and two columns; in release Batched at kD = 20, ε = 10⁻⁶.
  - Unit tests: the view's rows and groups, and the tables' layouts against `BatchedM2l` and `DenseM2l`.
- **Findings:**
  - Locals within 1.3–4.5·10⁻¹⁵ of the host's.
  - The device FMM within 4.6·10⁻⁸ of the host's error; error ratios ≤ 7.5·10⁻¹⁰.
  - P ranks bit for bit at 2 and 4 ranks.
  - The same on the M6, on Grace and the H100, and on dps31 (x86 and the RTX A4000).
  - The GEMM compiles once per order (n = 64, 81, 100, 256 here): 0.047–0.065 s each on Grace's CPU runtime,
    0.091–0.100 s on the H100.
- **Checks:** see the PR (the M6: fmt, Clippy, the `cuda` check, docs, `helmholtz_device` at 1 rank; locust:
  `helmholtz_device` with `cpu,cuda` at 1, 2 and 4 ranks, the workspace's checks at opt-level 1, the MPI list at 2 and 4;
  dps31: `helmholtz_device` with `cpu,cuda`).
- **Decisions:** #371's question 1 (the user, 2026-12-15, given in this session: "Q1 as recommended"): proposal §6.5
  amended to name the device's form and its storage (−A_i stored), with an Appendix A line.
- **Deviations:** the form (neither named form; Laplace's GEMM on the planes' columns); Classes on the host.
- **Laplace:** not touched (the Helmholtz device operator, a crate-private predicate of the Helmholtz operator, the
  test; Laplace's kernels and static rule called, not changed).
- **Follow-ups:** none. Next in the locust lane: CH7.5d, CH7.5e, CH7.6.

## 2026-12-15: CH8.7 The cut and the assigned locals beyond uniform workloads
- Done: the H8 gate's follow-up (review 2026-12-14, A24–A27, B35, L15), off the list, taken by name on the Kathleen
  lane. Report `tetraleaf-validate/results/helmholtz-ch8-7.md`, record `docs/helmholtz/tasks/CH8.7.md`; runs
  `tools/helmholtz/tasks/ch8-7-runs.sh`, `ch8-7-campaign.sh`, `ch8-7-tables.py`.
  - `tetraleaf-plan`: `Plan::with_global_locals_on` applies the assigned `Global` locals to a plan built without them,
    `with_rules_on`'s plan bit for bit. `tetraleaf-exec`'s `replan_after` uses it on the plan in hand where no V level
    is raised, instead of building that plan again: the default multi-rank build builds one plan fewer. At 4 × 10 the
    build's `replan` part falls 0.154 → 0.037 s on W3 (no box left, no second plan) and 0.564 → 0.315 s on W1 kD = 1000.
  - Kathleen 692963 (4 nodes) and 692964 (2 nodes), 82 launches, under `Assigned`. The cut stays off: +8.0 % on W1
    kD = 500 at 4 × 40 (+7.4 % AVX2), +0.4 % on W2. Only the Plummer sphere on AVX-512 is faster with it (−6.7 %); AVX2
    there is +4.3 % and 2 × 40 is +7.5 %. A24's gain was read under `Shared`.
  - The 4 GiB cap stays: −0.3 % and +0.3 % against 1 GiB at 2 and 4 nodes, so A26's 3.6 % was drift.
  - At 4 nodes 40 × 1 is faster than 4 × 10 by 4.8–8.2 % (A27's reversal, beyond the margin on all three cases).
  - 10⁻⁸ and complex k (kD = 500 + 10i) at 4 × 40: the same checksums at 160 and 40 ranks, 0.059 ε and 5.4e-5 ε, the
    node's Pss 14.8 and 15.2 GB.
  - Every checksum is the same over the cut, the cap, the splits and the rank counts, and W1's and W3's are CH8.1d's.
- Tests: `mpi_regressions`' `check_global_locals` holds `with_global_locals_on` on the rule-less plan to `with_rules_on`
  (every scenario, the cube, the Plummer sphere), with no rule to the plan given, and on another tree's index to
  `IndexMismatch` (`check_redistribution_errors`). The Helmholtz `check_global_locals` and `helmholtz_node`'s
  `check_assigned` are unchanged and passing.
- Checks, M6: fmt; Clippy of `tetraleaf-plan` and `tetraleaf-exec` (all targets; exec also `cpu,metal`) and
  `tetraleaf-validate`; `cargo check -p tetraleaf-exec --features cuda`; docs. `mpi_regressions` at 1, 2, 4, 8 ranks.
  `helmholtz_fmm` at 1, 2, 4, 8 and `helmholtz_node` at 1, 2, 4 (opt-level 1). The scripts' smoke at 4 ranks (untimed).
- Checks, Kathleen: `check.sbatch root strict` (692965) passed every step in 38 min; `mpi.sbatch 1 2 4 8` (692985) passed
  all 72 launches (18 executables at 1, 2, 4, 8 ranks).
- Decisions: at the plan (the user, 2026-12-15): question 1, the new `tetraleaf-plan` method, "Add it (Recommended)";
  questions 2 and 3, the cut's and the cap's readings, "As proposed (Recommended)". On the results, the cut's one faster
  case: "Keep off (Recommended)". No default changes.
- Laplace: `Plan::new`, `with_rules`, `with_rules_on`, the evaluator and the exchanges are unchanged; Laplace never calls
  the new method. `mpi_regressions` passes at 1–8 ranks and the strict check passes. No D9: no code Laplace runs
  changed.
- Follow-ups: none. CH8.8 stays off the list.

## 2026-12-15: CHA.5a The default degree rule in literals; the superseded items kept and marked
- **Done:**
  - `DegreeRule::CALIBRATED` and `CH5_4B_COMPLEX` in literal fields; the historical rules (`CH5_1B`, `CH2_3D2`,
    `CH4_8B`, `CH2_3D1`, `CH4_3C3`, `CH4_3C2`) are `CALIBRATED` with the fields that differed, and `CH5_1B_COMPLEX` is
    `CH5_4B_COMPLEX` without the field norm.
  - `DiagonalTolerance`'s `#[default]` is `Level`, the builder's; the operator keeps `Fmm` before a setter.
  - The superseded items and the operator's own defaults are documented.
  - Split from CHA.5 (review 2026-12-08, P18, P19). Record `docs/helmholtz/tasks/CHA.5a.md`.
- **Tests:** `the_named_rules_keep_their_fields` (every named rule and term field by field, written first on `main`)
  and `the_tolerance_default_is_the_builders`.
- **Checks (the M6):**
  - fmt, Clippy (default, examples, workspace all targets), docs `-D warnings`;
  - `cargo test` and `--workspace` at opt-level 1, the MPI list at 2 and 4 ranks (36 passed), on the implementation
    commit;
  - fmt, Clippy, docs and the lib and operator tests (30, 177) on the final tree, after the self-review's whitespace
    and doc fixes.
- **Decisions** (the user, 2026-12-15, given in this session before the plan):
  - "Keep, marked (Recommended)": the five superseded items stay.
  - "Keep, fix #[default] (Recommended)": the operator's defaults stay, the enum's `Default` becomes `Level`.
  - "Stay in exec, derived (Recommended)": the historical rules stay in exec. This departs from the H4 gate's P12
    move to validate, recorded on CHA.5's line.
- **Deviations:** none beyond the P12 departure; no checksum run, since the pinning test fixes every value.
- **Laplace:** not touched; no D9.
- **Follow-ups:** none (the rest of CHA.5 stays on its line).

## 2026-12-15: CH7.5d1 The device kernels of the Helmholtz exponential M2L
- **Done:** CH7.5d split into d1 (the kernels) and d2 (the device operator), as CH7.4a–b. `tetraleaf-kernels`' new module
  `helmholtz_plane_wave`: the outgoing waves (`rotate_multipole`, `outgoing_modes`, `waves_from_modes`), merge, gather and
  the local step (`sums_from_waves`, `add_local_from_sums`, `add_local_from_frame`) of
  `tetraleaf_tables::helmholtz::plane_wave` on one level's tables (`HelmholtzPlaneWaveArrays` → `HelmholtzPlaneWaveTables`),
  over CH7.5a's `PlaneWaveLists` (the type reused; merge and gather restated in the module, Laplace's `plane_wave.rs`
  untouched); `HelmholtzPlaneWavePlan`, `HelmholtzPlaneWaveScratch` (`covering`, `bytes_of`), `HelmholtzPlaneWaveLayout`
  (`Cube` only, one unit on the CPU runtime), `helmholtz_plane_wave_max_degree`; f64 only. The degree a run-time scalar
  within comptime capacities 7–47 (shared memory 2 (P + 1)² + 8 (P + 1) values). `tetraleaf-tables`: read-only accessors
  (`PlaneWaveLevel::{cos_table, sin_table, outgoing_factors, incoming_factors, frame_blocks}`,
  `MergeLevel::{source_shift_index, source_shift_at}`). Record `docs/helmholtz/tasks/CH7.5d1.md`.
- **Tests:** `tetraleaf-kernels/tests/kernels/translate/helmholtz_plane_wave.rs` (level calls on full and adaptive
  regions at p = 3, 8 for real k with one and two planes, complex k and Yukawa; p = 15 complex, p = 28 real at iprec 3;
  vectors; refusals) and three unit tests; `tetraleaf-tables/tests/helmholtz/plane_wave_device.rs` (the accessors restate
  the steps bit for bit).
- **Findings:** contract 1 (each step on the device's own inputs) at most 0.29 L u A against the bound 4; bit for bit the
  `mul_add` replica on the H100, the RTX A4000 and x86's CPU runtime, within CH7.5f's AArch64 split on the M6 and Grace
  (≤ 42.1 u_T at p = 28, `SPLIT_ULPS` 64); level calls within 1.5e-14 of the host's merge and shift (contract 2, 10⁻¹²);
  against RCR device/host ≤ 1.000000 on the coefficients and ≤ 1.000016 on the potentials at points (the host's own
  error 8e-9 to 1e-7 at iprec 2, 2e-10 at iprec 3). Layouts (1, 4; 32, 128, 256 units), two launches, a split local step
  and vector v of three bit for bit. 44 variants compile in 2.04 s on locust (slowest 0.14 s); the new tests 2.6–6 s.
- **Checks:** the M6: fmt, Clippy (default, examples, workspace all targets; kernels with `cpu,metal`), the `cuda` check,
  docs, `tetraleaf-tables`' tests, the kernels' tests with and without `cpu`. locust: Clippy `cpu,cuda`, the whole
  `tetraleaf-kernels` suite with `--include-ignored` (CUDA and Grace, 256 passed), the new tests again on the final tree,
  `cargo test` and `cargo test --workspace` at opt-level 1 (see the PR). dps31: the new tests on x86 and the RTX A4000.
  Metal not run: the module is f64 only, which Metal lacks (no Laplace kernel changed).
- **Decisions:** none. Contract 3's coefficient measure kept as stated; the potentials at points added beside it after
  the data, the stated measure still deciding (the record).
- **Deviations:** the split; the plan's case k̂ values, accessor names and shared-memory figure (the record); merge and
  gather restated rather than shared, so that Laplace's kernel file stays untouched.
- **Laplace:** not touched (a new kernel module; read-only accessors of the Helmholtz tables). No D9.
- **Follow-ups:** CH7.5d2 (the roadmap). Next in the locust lane: CH7.5d2, then CH7.5e, CH7.6.

## 2026-12-15: CH8.8 The multipole exchange's buffers per node
- Done: the H8 gate's follow-up (review 2026-12-14, A28), off the list, taken by name on the Kathleen lane. Report
  `tetraleaf-validate/results/helmholtz-ch8-8.md`, record `docs/helmholtz/tasks/CH8.8.md`; runs
  `tools/helmholtz/tasks/ch8-8-runs.sh`, `ch8-8-campaign.sh`, `ch8-8-tables.py`.
  - `tetraleaf-plan`: `MultipoleBuffers { PerLevel, Shared }` (`ExchangeOptions::multipole_buffers`, agreed in
    `MultipoleExchange::new`). `Shared` keeps one scratch (send, forward, staging) and one receive buffer, each the largest
    level's, reused by the blocking forward; `held_values`; the overlapped exchange and stages refuse it on every rank
    before any communication. `PerLevel` stays the default and Laplace's.
  - `tetraleaf-exec`: `HelmholtzFmmBuilder::multipole_buffers`, default `Shared`; `HelmholtzFmm::multipole_buffers`,
    `exchange_held`. `tetraleaf-validate`: `Case::multipole_buffers`, `--multipole-buffers`, `RankMemory::held`.
  - Kathleen 693036–693038, 17 launches: on W1 kD = 1000 the node's peak −1.4 to −2.2 GB (−4.0 to −5.0 %) at 1, 2, 4 ×
    40, the exchange's values held 0.33–0.37× per node; 160 ranks per node −0.9 GB; W3 unchanged (one level exchanges
    under the 4 GiB cap); time −0.1 %; every checksum the same.
  - Under `Shared` the 1 GiB cap gave the lower peak at 4 × 40 (32.1 against 33.9 GB, one launch each): CH8.9.
- Tests: `mpi_regressions` (`check_multipole_exchange`, `check_repeated_evaluation`, `check_global_locals`,
  `check_batches` under `Shared` and every routing, the overlapped refusals; a mutation caught), `helmholtz_fmm`'s
  `check_multipole_buffers`, `tetraleaf-validate`'s `check_top`.
- Checks: ran on the M6 `mpi_regressions` at 1, 2, 4, 8; `helmholtz_fmm` at 1, 2, 4, 8; `helmholtz_node`, `invariance`,
  `mpi_exec` at 1, 2, 4; the harness test; Clippy (workspace, `cpu,metal`), `cuda` and `cpu` checks, docs, fmt.
  Kathleen `check.sbatch root strict` (693028) passed every step in 39 min; `mpi.sbatch 1 2 4 8` (693050) after it in the
  same tree passed in 43 min. Nothing pending.
- Decisions: at the plan (the user, 2026-12-15) "A: one level at a time (Recommended)", "As proposed (Recommended)",
  "Panic is fine (Recommended)"; on the runs "Adopt Shared (Recommended)" (rule (b) missed on W3 only, where the setting
  cannot differ), "Follow-up task (Recommended)", "Accept as placement (Recommended)". Proposal §6.6 amended.
- Laplace: `PerLevel`'s messages, copies and order are unchanged (`TreeLevel::exchange` holds the old blocking body; the
  build's all-reduce carries two more values); Laplace's `fmm.rs` untouched. `mpi_regressions`, `mpi_exec`, `invariance`
  pass at 1–8 ranks; no D9 (signed off as placement).
- Follow-ups: CH8.9 (the top's byte cap under `Shared`), off the list.

## 2026-12-15: CH7.5d2 The exponential M2L on the device
- **Done:** `HelmholtzDevice` runs the M2L of every level whose host M2L is the exponential M2L on CH7.5d1's kernels by
  default (`HelmholtzOperator::plane_wave_device_level`; the private `helmholtz/device/plane_wave.rs`). CH7.5d is done
  (CH7.5d1–d2). Record `docs/helmholtz/tasks/CH7.5d2.md`.
  - **At attach, per level:** the level's tables uploaded; the window's V view cut into chunks of whole parents whose
    blocks of 2W values (six per source, each parent's accumulators and incoming blocks) times m fit the host's waves
    bound (`plane_wave_buffer`); per chunk CH7.5d1's lists per vector in the host's order; a plan per chunk, the
    widest chunk's buffers. A degree above `helmholtz_plane_wave_max_degree` stays on the host.
  - **Per call:** the level's multipoles and the window's locals up, four launches per chunk, the locals down;
    `HelmholtzDeviceCounters::plane_wave_launches`.
- **Tests:** `tests/helmholtz_device.rs`: `check_plane_wave_launch`, `check_plane_wave_locals` (M2L alone on the device,
  10⁻¹²), `check_plane_wave_device` (CH7.1b's reading against the host, `PLANE_WAVE_RATIO` against the device's Rotation,
  the budget's floor bit for bit and chunking more), on ten cases from ε = 10⁻³ to 10⁻⁸ (raised degrees 28 and 32), real
  and complex k, Yukawa with real and complex charges, one and three vectors. Unit tests of the chunks.
- **Findings:** device errors ≤ 1.0015× the device's Rotation's (0.0045–0.011× at 10⁻⁸, where the raised degree resolves
  more); locals within 2.3e-16 to 4.9e-15 of the host's; P ranks bit for bit at 2 and 4 ranks on Grace and the H100.
- **Checks:** the M6: fmt, Clippy (none, `cpu`, `cpu,metal`), the `cuda` check, docs with `cpu`, `helmholtz_device` at
  1 rank (CPU runtime, 128 s). locust: `helmholtz_device` with `cpu,cuda` at 1, 2 and 4 ranks (381, 442, 368 s), the
  workspace's checks at opt-level 1 and the MPI list at 2 and 4 (see the PR). dps31: `helmholtz_device` with `cpu,cuda`
  at 1 rank (742 s).
- **Decisions:** none.
- **Deviations:** the chunk budget counts the accumulators and incoming blocks (the self-review's finding; the plan
  counted the sources' waves alone); Yukawa with complex charges added to the cases.
- **Laplace:** not touched (the Helmholtz device operator, a crate-private predicate of the Helmholtz operator, the test).
- **Follow-ups:** none. Next in the locust lane: CH7.5e, then CH7.6.

## 2026-12-15: CHA.5b The measurement settings decided
- **Done:**
  - Split CHA.5 into CHA.5b–f (the user: "Split b–f, b first (Recommended)"); CHA.5c's tuning struct as "Closure over
    setters (Recommended)", CHA.5f "Include, last, with D9 (Recommended)", both on their roadmap lines.
  - Removed the plane-wave reach (builder, operator, harness `--reach`; `Row::plane_wave_reach` kept as a column, always
    `RHO_MAX`), `VAfterPlan::{TakenLevels, AllLevels}`, `VLevelM2l` and `--v-after-plan taken|all`; CH6.2g's guard keeps
    its checks on `Quadrature::with_reach`.
  - Kept and documented: `PlaneWaveRaise::Level` (CH6.1h's oracle), `VRaisedPrice::PerPair` with
    `VAfterPlan::RaisedLevels` (CH4.3b2d's trusted measure), `DampingFactor::RADII`, `ComplexDegrees::{Larger,
    Tightened}`, `YukawaVPrice::Chosen`, `TransferBuild::Direct`. `VNear`'s and `WxNear`'s `Default` is `CostModel`.
  - Record `docs/helmholtz/tasks/CHA.5b.md`; three scripts marked records (`ch6-2e`, `ch4-3b2b`, `cha-7a2`'s `after`).
- **Tests:** `the_near_rules_default_to_the_builders` (failed first on `main`). The second plan's checks moved to
  `RaisedLevels`: `check_v_raised`'s trusted run gains the invariants of `check_v_after_plan`'s removed cases (V pairs
  at most, conversions at least, errors, crossovers); the CH8.6b search finds the sphere at 10⁻⁷ with 8 points per leaf
  (2 boxes left at 4 ranks); `check_yukawa_v_chosen` asserts a `RaisedLevels` second plan on some scenario and `Chosen`'s
  bits where none.
- **Checks (the M6, on `faeb3c73`):**
  - fmt; Clippy (default, examples, workspace all targets, exec and validate with `cpu`, validate with `rustfft`);
    docs `-D warnings`;
  - `cargo test` (CI's form), doc tests and `cargo test --workspace` at opt-level 1;
  - the MPI list at 2 and 4 ranks (36 passed); `helmholtz_near` and `helmholtz_yukawa` also at 1 rank (10.6 s and
    59.8 s at opt-level 1, below CHA.8a's 13 s and 64 s); at opt-level 0, one rank, load 2.5–4.5: 173 s and 970 s
    (above the crate's minute, as before; `main` not timed there, so no growth stated).
- **Decisions** (the user, 2026-12-15, given in this session before the plan): "Remove (Recommended)" (the reach),
  "Remove the two (Recommended)" (`VAfterPlan`), "Keep, marked (Recommended)" (`ComplexDegrees`).
- **Deviations:** `RADII` documented on the builder's `diagonal_damping`, not in `operator_diagonal.rs`.
- **Laplace:** not touched (one doc line in tetraleaf-tables' Helmholtz `TransferBuild`); no D9.
- **Follow-ups:** CHA.5c (the roadmap), then CHA.5d, CHA.5e, CHA.5f.

## 2026-12-15: CH8.9 The top's byte cap under the shared exchange buffers
- Done: CH8.8's follow-up, off the list, taken by name on the Kathleen lane. Report
  `tetraleaf-validate/results/helmholtz-ch8-9.md`, record `docs/helmholtz/tasks/CH8.9.md`; runs
  `tools/helmholtz/tasks/ch8-9-runs.sh`, `ch8-9-campaign.sh`, `ch8-9-tables.py`.
  - Kathleen 693059–693061, 28 launches under `Shared` and every default: 1 GiB per node lowers the node's peak Pss in all
    eight cases (W1 kD = 1000 and W3 kD = 500 at 1, 2, 4 × 40, W1 and W3 kD = 500 at 4 × 160; −1.2 to −2.8 GB, −2.7 to
    −20.8 %), the top's buffers −1.5 to −5.9 GiB a node against the exchange's held +0 to +2.5 GiB; time −1.1 % on both
    timed cases at 4 × 40 (margin 2 %); every checksum CH8.1d's.
  - By the reading signed off at the plan, `tetraleaf-exec`'s `TOP_NODE_BYTES` is 1 GiB again (4 GiB from CH8.2), its docs
    and the harness's; proposal §6.6 amended.
- Tests: none new (the constant is read by `check_top_cap`, `check_top`, `check_defaults`); the tables' `selftest`.
- Checks: the M6 fmt, Clippy and docs of `tetraleaf-exec` and `tetraleaf-validate`, shellcheck, the smoke (job 693058).
  Kathleen on the 1 GiB tree: `check.sbatch root strict` (693067) passed every step in 40 min; `mpi.sbatch 1 2 4 8`
  (693080) after it in the same tree passed in 44 min. Nothing pending.
- Decisions: at the plan (the user, 2026-12-15) the reading, "As proposed (Recommended)".
- Laplace: untouched (`TOP_NODE_BYTES` is the Helmholtz FMM's only).
- Follow-ups: none new; "Also" lines on CH9.1c2 (CH9.1b's multi-node rows under 4 GiB) and CH7.6 (its record names the
  cap).

## 2026-12-16: CH7.5e The device `Auto` on `PlaneWave`
- **Done:** on CUDA the device's `M2lStrategy::Auto` resolves to `PlaneWave` on merge and shift at f64 p = 6–20 and f32
  p = 6–10 (`tune::static_strategy`, `CUDA_PLANE_WAVE_F64`, `CUDA_PLANE_WAVE_F32`) and to `Dense` at the other degrees
  (Phase 4S decision 9's `Dense` at every p before); where it gives `PlaneWave` the strategy decision is static
  (`Candidate::PlaneWave`, never timed, stored or read from a cache). Metal, the CPU runtime and the host unchanged.
  Record `docs/helmholtz/tasks/CH7.5e.md`; report `tetraleaf-validate/results/helmholtz-ch7-5e.md`.
  - **The sweep:** `layout_sweep --part auto`: `Auto` as it was against `PlaneWave` with `Auto`'s cost model, so both
    convert the same near pairs (under `Auto` the near rule's model is the host rule's whatever the device resolves to);
    f64 p = 4–20, f32 p = 4–10, N = 10⁴–10⁷, cube and Plummer sphere, three launches (48, 3.5 h on locust); the reading
    stated at the plan, applied by `tools/helmholtz/tasks/ch7-5e-tables.py`.
- **Findings:** the evaluation 0.37–0.93× at N ≥ 10⁶ in the adopted range, ≤ 1.00× (medians) at 10⁴ and 10⁵: no N term.
  CH7.5c's losses at N = 10⁵ were the two named strategies' different near pairs. p = 4 stays `Dense` (f64 1.07×, f32 a
  tie). Errors within 1.067× `Dense`'s at every case. D9: the unchanged rows (p = 4, f32 p = 12) within `main`'s spread,
  the changed rows 1.19–1.73× faster with the same errors.
- **Tests:** `tune.rs`' rule test (every backend, p ≤ 24); `device_cuda.rs`' f64 p = 12 strategy (static `PlaneWave`
  with and without a table cache, errors within 1.1× the named `Dense`'s) and a tuned f64 p = 4 tuner scenario; the
  helpers `check_backend` and `dipole_scenario` name a device `PlaneWave` (they assumed `Dense` or `Rotation`).
- **Checks:** the M6: fmt, Clippy (default, examples, workspace, `cpu`, `cpu,metal`, `cpu,cuda`), docs, the `cuda` check,
  the rule's unit test. locust: Clippy with `cpu,cuda`, `tetraleaf-exec --features cuda --release` and `-- --ignored`,
  `device_ranks` at 1, 2 and 4 ranks; the workspace checks at opt-level 1, the CPU-runtime tests and the MPI list at 2
  and 4 (see the PR).
- **Decisions:** at the plan (the user, 2026-12-15): the plan and its reading, "Go ahead (Recommended)"; the near rule's
  device model "Off-list follow-up (Recommended)". On #381 (the user, 2026-12-16): question 1 "Adopt (Recommended)", question 2 "Amend inline (Recommended)" (proposal §10's CH7.5a–c row, Appendix A).
- **Deviations:** D9's script first ran six launches; restarted at ten (D9's five per side) before any was read. The
  plan's dated notes went to docs/phase4/README.md and device-path.md §18.2 as planned, and also to docs/phase4s/README.md
  decision 9, device-path.md §10.5 and its tables, laplace-fmm-plan.md and workspace-structure.md.
- **Laplace:** changed by design on CUDA only (the device `Auto`'s output at the adopted degrees is `PlaneWave`'s, within
  1.07× `Dense`'s errors); the host, Metal, the CPU runtime and every named strategy unchanged; D9 above.
- **Follow-ups:** CH7.5g (the near rule's cost model on the device, off the list). Next in the locust lane: CH7.6.

## 2026-12-16: CHA.5c The builder's tuning struct
- **Done:**
  - `HelmholtzFmmBuilder` keeps the user's settings: 16 setters for the problem, the resources and the M2L picked.
  - 48 measurement, oracle, H8 and rule settings moved verbatim onto the hidden `HelmholtzTuning`, set by
    `builder.tune(|t| …)` or `tuning(t)`.
  - The callers were rewritten by a script (exec's Helmholtz tests, validate's `run`, `spikes/census`); Laplace's files
    were untouched.
  - Record `docs/helmholtz/tasks/CHA.5c.md`.
- **Tests:** `tests/helmholtz/tuning.rs`: the default is the builder's; `tune` equals a named `tuning`; a later
  `tuning` replaces an earlier `tune` (by `Debug`). Outputs are bit for bit by construction, held by `check_defaults` and
  the MPI list.
- **Checks (the M6):** fmt, Clippy (all targets, `cpu`, `rustfft`), docs `-D warnings`, CI's tests, the doc tests and
  `--workspace` at opt-level 1, the MPI list at 2 and 4 ranks (36 passed), `spikes/census` Clippy and tests.
- **Decisions:** "Closure over setters (Recommended)" (2026-12-15); "Problem, resources, method (Recommended)" (the
  user, 2026-12-16, given in this session before the plan).
- **Deviations:** the test file (`tuning.rs`, not `build.rs`).
- **Laplace:** not touched; no D9.
- **Follow-ups:** CHA.5d, CHA.5e, then CHA.5f (the roadmap).

## 2026-12-16: CHA.5d The harness's one settings parser
- **Done:**
  - `FromStr` on 14 Helmholtz setting enums, each parsing its `Display` form and the harness's words; `Display` added
    where it was missing; one error `UnknownSetting` (tetraleaf-exec's new `helmholtz/names.rs`).
  - `tetraleaf_validate::helmholtz_flags`: one parser for every flag that `helmholtz_accuracy`, `helmholtz_boxes` and
    `helmholtz_fmm3d` share (problem, resources, every builder setting; the `--rule` parse with `--yukawa` and `--complex`
    once). A setting not named takes the base case's value (`--settings harness|defaults`: `Case::new` or
    `Case::defaults`), so the examples keep no literal default of a `Case` field. Each example keeps only its own flags.
  - `helmholtz_boxes --settings defaults` (the unnamed `--m2l` is `defaults`, the unnamed `--pruning` `default`; the H5
    gate's G2), and `helmholtz_accuracy` also takes it.
  - `helmholtz_accuracy` exits 1 after its tables when a run failed (B32). W3's default N stated against §9.1's 10⁶.
  - Record `docs/helmholtz/tasks/CHA.5d.md`.
- **Tests:** `tests/helmholtz/names.rs` (the round trips, the harness's words, the refusals); `helmholtz_flags`' unit
  tests (no flags give `Case::new`, `--settings defaults` gives `Case::defaults`, each flag sets its field, the rule,
  refusals).
- **Evidence:**
  - `tools/helmholtz/cha-5d-ab.py`: `main`'s and the branch's binaries on 93 command lines covering every flag and word.
    The rows are the same (times masked) and the exit codes equal.
  - Boxes' `--settings defaults` gives the rows of `--m2l defaults --pruning default`.
  - Accuracy's `--settings defaults` gives checksums equal to `main`'s `helmholtz_fmm3d --settings defaults` on real k,
    complex k and Yukawa.
  - A forced failure exits 1 at one and two ranks; `main` exited 0.
- **Checks (the M6):**
  - fmt; Clippy (default, examples, workspace all targets, validate and exec with `rustfft`); the `cpu` check of exec,
    validate and bench; docs with `-D warnings`.
  - At opt-level 1: CI's tests (1,738 passed), the doc tests, `--workspace` (1,790 passed, 0 failed); the MPI list at 2
    and 4 ranks (see the PR).
  - exec's `tests/helmholtz` at opt-level 0: 183 s on a loaded M6 (load 4–4.6); the 3 new tests take 0.00 s.
- **Decisions:** none asked (no Laplace path, convention, dependency or `tetraleaf-plan` interface touched).
- **Deviations:**
  - The plan named accuracy's `--settings defaults` against every setting by flags. `diagonal_tolerance` and
    `diagonal_damping` have no flag, so it was checked against `main`'s `helmholtz_fmm3d --settings defaults` instead.
  - The A/B's mask was widened to the timed columns by their header after the first pass.
  - The self-review's fixes: boxes refuses `--sources`, `--moments` and `--samples`; accuracy's "Settings named:" line.
  - Laplace's `M2lStrategy` got no `FromStr`: constraint 1, and its parsers are Laplace's harness.
- **Laplace:** not touched; no D9.
- **Follow-ups:** CHA.5e, then CHA.5f (the roadmap).
## 2026-12-16: CH8.5 The waves buffer for the levels with V pairs
- **Done:** off the list, taken by name on the Kathleen lane (added at CH0.8b, its report §2.5). A level whose M2L is the
  exponential one but which has no V pair on any rank (the agreed counts of `with_diagonal_sources`, 0) takes no waves
  tables, buffer or scratch; it keeps its choice (`m2l_on`, precision, waves per direction, the degrees and RCR tables at
  p_w, `level_work` = `planned_level_work`), and its level call returns (an `assert!` that it has no pair).
  `m2l_tables_everywhere` builds them back, the trusted path. Record `docs/helmholtz/tasks/CH8.5.md`; report
  `tetraleaf-validate/results/helmholtz-ch8-5.md`; runs `tools/helmholtz/tasks/ch8-5-runs.sh`, `ch8-5-tables.py`.
- **Findings** (Kathleen 693181, 1 × 40, every default, before/after one launch each, untimed): W1 at kD = 1000 and 500,
  10⁻⁸: the waves' leaf level (p_w = 32) loses 230 and 172 MB a rank (the buffer 215 and 157 MB, 8.6 and 6.3 GB a node);
  the node's peak Pss −0.586 and −0.585 GB against 0.600 GB of tables removed: the buffer's pages were never resident
  (zeroed allocation; the call returns before writing). Every checksum the same. W3 (10⁶) at kD = 500, 10⁻⁶ runs no
  waves under today's defaults (the time rule gives level 5 to RCR): the census's 3.85 GiB no longer arises.
- **Tests:** `the_waves_only_where_v_pairs` (`tests/helmholtz/plane_wave.rs`; failed on the old behaviour);
  `check_wave_tables` (`helmholtz_m2l`: the 10⁻⁸ scenarios under PlaneWave and Auto with `VNear::Crossover(∞)`, tables
  exactly where V pairs, the hook bit for bit, 2 threads, the one-rank FMM).
- **Checks:** the M6: fmt, Clippy (workspace, `cpu`, `cpu,metal`), the `cuda` check, docs, `tests/helmholtz`,
  `helmholtz_device` (CPU runtime, 1 rank), `helmholtz_m2l` at 1, 2, 4 ranks (64.1, 71.6, 66.6 s at opt-level 1).
  Kathleen at `83a4deba`: `check.sbatch root strict` 693182 (every step passed, 38 min), then `mpi.sbatch 1 2 4 8` 693193
  (74 launches passed, 44 min); the self-review's fixes after it rerun on the M6 (`plane_wave::`, `helmholtz_m2l` at 1, 2, 4).
- **Decisions:** none.
- **Deviations:** the MPI check by `VNear::Crossover(∞)`, not named costs (every class alike); the tables script reads a
  case without waves as "no waves"; the self-review's fixes (the check an `assert!`, the docs, the Pss reading two-sided).
- **Laplace:** not touched (Helmholtz operator, its waves module, tests, tools).
- **Follow-ups:** none.
## 2026-12-16: CH7.6 Device performance against FMM3D at matched accuracy
- **Done:** H7's one timing campaign, the locust half of CH9.1's comparison (locust lane, `/next-task CH7.6`): FMM3D and
  our host path at four splits on 72 Grace cores, the Helmholtz device path (CUDA, f64, 1 × 72) beside them, labelled
  apart. The harness gained `compare --backend host|cpu|cuda` (`Case::backend`; `Row::device`, a `DeviceSummary` of the
  device's counters and placement), the tables "Work" (counts per level and kind) and "Device"; `ch9-1-runs.sh`
  `DEVICE_SPLITS`; `ch9-1c-tables.py device` and `kinds`. Record `docs/helmholtz/tasks/CH7.6.md`; report
  `tetraleaf-validate/results/helmholtz-ch7-6.md`; outputs `fmm-archive/locust/runs/ch7-6/`.
- **Findings** (locust, 2026-12-16, 838 launches in 1 h 37 min, every one exit 0, the other users at 3–5 % CPU; the top's
  byte cap the default 1 GiB per node, CH8.9):
  - The node's split 4 × 18 (gmean 1.078 of the best); 72 × 1 best on the large rows at 10⁻³ and 10⁻⁶, as 40 × 1 on Kathleen.
  - The host ÷ FMM3D 0.33 (closest) and 0.34 (within 5 %) over 51 cases (Kathleen 0.48, 0.52); flagged 4: W2 at kD = 10 at
    10⁻⁶, W3 at kD = 10 at 10⁻³ and 10⁻⁶, the cube at 10⁻³ (runs of 17–116 ms).
  - The device ÷ FMM3D 1.87 / 1.95 (0.45 on the large rows, 3.41 on the small: a build floor of about 0.38 s); ÷ the host's
    best split 5.71 on build + evaluation, never faster; its evaluation 1.29× the best split's, 1.18× 1 × 72's, faster
    than 1 × 72 on 14 of 51 (W3 at kD = 100 0.34–0.55).
  - Per kind against 1 × 72, summed: M2L 0.82×, the leaf step with the evaluation's rest 0.40×, P2M 10.1×, P2L 9.8×,
    L2L 5.3×, M2M 4.2×: the per-call regions' transfers (up to 14.5 GB up, 7.7 GB down per evaluation), CH7.8's baseline.
    The device's P2P is asynchronous: its time lands in the next synchronising call.
  - Accuracy: every launch within ε at the samples (at most 0.36 ε, host and device); the worst box 15.66 ε (W2 at
    kD = 500, as Kathleen's). One checksum per case over splits and launches.
- **Tests:** `tests/device_fmm.rs` (feature `cpu`): the harness's device backend on `Case::defaults` (W1, 20,000 points,
  kD = 10 and 10 + 1i) against the host, at 1 and 2 ranks; `ch9-1c-tables.py selftest` (`device`, `kinds`).
- **Checks:** the M6: fmt; Clippy (validate default, `cpu`, `cpu,metal`, `rustfft`; workspace); the `cuda` check; docs;
  selftests; shellcheck; `device_fmm` at 1 and 2 ranks (after the merge of `main` too). dps31: Clippy, CI's tests
  (1,539), doc tests, `--workspace` at opt-level 1 (1,780), `device_fmm` at 1 and 2 ranks (x86). locust after the merge:
  Clippy validate `cpu,cuda`, the cuda build, `compare --backend cuda` smoke, `device_fmm` with `cpu,cuda`.
- **Decisions:** the user, 2026-12-16, at the plan: the device at 1 × 72 only; all 16 rows; the two dipole rows added;
  the reading as proposed.
- **Deviations:** "Work" headed in "Levels"' order over counts in `OperatorKind::ALL` order in the campaign's binary (read
  by position; the header fixed); the per-kind reading takes the leaf step with the rest as one sum (the device's P2P
  asynchronous); FMM3D `default` on W2 at kD = 500 untimed on locust (Kathleen's grid); `main` merged after the runs
  (`--backend` re-applied under CHA.5d's parser; the campaign not rerun).
- **Laplace:** not touched (the harness, tests and tools of tetraleaf-validate).
- **Follow-ups:** H7.G (the gate; this report its component); CH9.1c2 reads §2–§3; CH7.8 (residency) has its transfer
  baseline.
## 2026-12-16: CHA.5e The Helmholtz module's layout
- **Done** (Mac lane, `/next-task CHA.5e`; review 2026-11-19, P7; 2026-12-03, P14; 2026-12-08, P20):
  - One `build(…, parts, Option<&TableStore<T>>)` per Helmholtz table family of tetraleaf-tables (`HelmholtzTables`
    with `TableChoice::with_m2l_degrees`, `DenseM2l`, `BatchedM2l`, `ClassM2l`, `DiagonalM2l`, `PlaneWaveM2l`,
    `Conversions`) and `set_m2l_blocks(…, store)`; the `build_on`/`build_by`/`build_in`/`build_with_*` forms gone, and
    exec's ten store matches single calls.
  - `HelmholtzOperator<T, S: TableState = Built>`: `unbuilt` gives `HelmholtzOperator<T, Unbuilt>`, `build_tables`
    and `build_tables_on_node` consume it; only `Built` is an `FmmOperator`, `PairOperator`, `FmmSizes`; the run-time
    flag gone.
  - `helmholtz::rules`: the leaf rule (`C_LEAF`, `min_leaf_level`) defined there, 78 constants and rule functions
    re-exported; `helmholtz`'s flat re-exports the types alone. Callers in exec, validate, bench, kernels' Helmholtz
    tests and `spikes/census` rewritten by script.
  - Record `docs/helmholtz/tasks/CHA.5e.md`; A/B lines `tools/helmholtz/tasks/cha-5e-lines.txt` (CHA.5d's
    `cha-5d-ab.py` reused).
- **Tests:** doctests on `HelmholtzOperator`: `unbuilt(…).build_tables()` and `new` give a `HelmholtzOperator<f64>`
  that runs level calls; two `compile_fail` blocks (an unbuilt operator is no `FmmOperator`; a built one has no
  `build_tables`), each also compiled once as an ordinary doctest for its error (E0277, E0599). The families' store,
  parts and held-values tests rewritten to the one `build`, their assertions kept.
- **Evidence:** the tables' 11 hashes (`parts::print_the_hashes`, release) the same as `main`'s; 27 harness command
  lines (`helmholtz_accuracy`, `helmholtz_boxes`, `helmholtz_fmm3d`, 5 at two ranks, 3 with tables per node and the
  store) the same as `main`'s release binaries, exit codes equal (the M6, untimed).
- **Checks (the M6):** fmt; Clippy (default, examples, workspace all targets; exec and validate with `cpu` and with
  `rustfft`; kernels `cpu,metal`); the `cuda` check of kernels and exec, the `cpu` check of exec, validate, bench; docs
  with `-D warnings` (and exec's with `cpu`); tables' tests; at opt-level 1 CI's tests (1,573 passed) and
  `--workspace` (1,625 passed), the doc tests after the fix of `helmholtz::degree`'s doctest (its flat imports, the
  one failure of the first run); the MPI list at 2 and 4 ranks (36 launches passed; `helmholtz_m2l` 61.7 and 61.3 s,
  `helmholtz_yukawa` 52.4 and 46.4 s, on a loaded M6); kernels' Helmholtz translate tests on the CPU runtime (16,
  release); `spikes/census` Clippy and tests. No test executable gained a test (one removed, doctests added).
- **Decisions:** none asked (no Laplace path, convention, dependency or `tetraleaf-plan` interface touched).
- **Deviations:** `PlaneWaveM2l` and `set_m2l_blocks` folded too; `unbuilt` stays on the built type's name (a default
  type parameter applies in an expression path); `build_tables_on_a_built_operator_does_nothing` replaced by the
  `compile_fail` doctest; one PR over about 2,600 lines and four crates (mechanical, three commits); the self-review's
  fixes (the level calls' impls on `Built`, the doctest twin, the map, the wrapping). The record lists them.
- **Laplace:** not touched (tetraleaf-tables' Helmholtz modules, exec's `helmholtz/`, Helmholtz tests); no D9.
- **Follow-ups:** CHA.5f, then CHA.5 is ticked (the roadmap).

## 2026-12-16: CH8.3 The translations above level 2
- **Done:** off the list, taken by name on the Kathleen lane (added at CH8.0c3, its report §5). The operator's first far
  level (`with_first_far_level`): the coarsest level whose expansions a V, W or X pair reads, counted by
  `PlanBuffers::of` on every plan before the tables and agreed (all-reduce min; 2 or more in any octree). No M2M into or
  L2L out of a level above it or a pruned one runs (`skips`, the level calls, the pair bodies), and the RCR tables hold no
  translation between them (`tetraleaf-tables`' `TableChoice::translation_levels`, `HelmholtzTables::has_translation`).
  V, W and X pairs above it panic on the host. `translations_everywhere` (test hook) is the trusted path. Record
  `docs/helmholtz/tasks/CH8.3.md`; report `tetraleaf-validate/results/helmholtz-ch8-3.md`; runs
  `tools/helmholtz/tasks/ch8-3-runs.sh`, `ch8-3-tables.py`.
- **Findings** (Kathleen 693257, 1 × 40, every default, W1 at 10⁻⁶, one launch each before and after):
  - kD = 1000: level 1's 151.2 MB a node gone (the octant y-blocks of degree 241; the RCR tables 363.5 → 212.3 MB). The
    M2M into level 1 (0.818 s) and the L2L into level 2 (0.094 s) no longer run. The tables' build 1.100 → 0.913 s;
    the node's peak Pss −0.143 GB.
  - kD = 500: 23.4 MB, 0.060 + 0.013 s.
  - Checksums the same (CH8.0c3's, CH8.1d's).
- **Tests:**
  - `tetraleaf-tables`: `the_translations_of_some_level_pairs_alone`, the two refusals, `rcr_shared.rs`' fourth choice;
    `print_the_hashes` unchanged.
  - `tetraleaf-exec`: `the_translations_from_the_first_far_level` and `a_v_pair_above_the_first_far_level_is_refused`
    (`tests/helmholtz/build.rs`).
  - `helmholtz_fmm`'s `check_translations`: five cases, a cube in a corner of its domain at first far level 4 among
    them, against the hook bit for bit, at 2 threads, and against the one-rank FMM.
- **Checks:**
  - The M6: fmt, Clippy (workspace, `cpu`, `cpu,metal`), the `cuda` check, docs, `tetraleaf-tables`' tests,
    `tests/helmholtz`.
  - `helmholtz_fmm` at 1, 2 and 4 ranks (opt-level 1; again after the self-review).
  - Kathleen at `570d7ae0` (jobs 693258, 693260): three tests failed that assumed some RCR part on three-level trees
    (`helmholtz_m2l`, `helmholtz_node`, validate's table store check); fixed. On the merge with CHA.5e (`3f07f4ba`):
    `check.sbatch root strict` (693269) and `mpi.sbatch 1 2 4 8` (693272) passed.
  - CI's `run-tests-kernels` on the merge: `helmholtz_device` expected device M2M on a three-level tree; fixed, and
    run on the M6's CPU runtime.
- **Decisions:** none.
- **Deviations:**
  - The assigned `Global` locals' weights now price the skipped L2L at 0, so a shared box's assignee may move; only
    rows move, never a bit.
  - The cornered FMM case was added after the self-review.
  - The device's own level calls run no guard.
  - Four tests that assumed RCR parts or device translations on three-level trees now state CH8.3's behaviour.
- **Laplace:** not touched (`tetraleaf-tables`' Helmholtz module, `tetraleaf-exec`'s `helmholtz`, tests, tools).
- **Follow-ups:** none. `range::check` still refuses on every pair's translations (conservative); noted in the report.

## 2026-12-16: H7.G Gate (H7 closed)
- Done: `/milestone-gate H7` (the locust lane's last item) on `main` at 225bcd35. Report `docs/helmholtz/gates/H7.md`;
  review `docs/reviews/2026-12-16-H7.md` (two read-only passes on Fable at medium effort; H9.G carries it, decision 10).
  H7's lines condensed (in full in `git show 225bcd35:docs/helmholtz/roadmap.md`).
- Evidence: every task H7.G needs merged with no pending run (21 PRs, #187–#189, #337, #348–#385); 64 runs on `main` since
  the last gate, all green, every job at most 56 % of its timeout but `run-tests-simd (x86_64)` (8.0 of 10 min, G8); the
  spikes build (`spikes/` and `spikes/fft-plans/`, the M6, no warning). The gate, CH7.6 on locust: the host ÷ FMM3D 0.33;
  the device (f64, CUDA, every kind on the device) evaluation ÷ FMM3D's 0.21 (0.10 on the large rows), build + evaluation
  1.87 (1.49 without W1 at kD = 10's three identical rows; the build 83 % of it), its evaluation 1.18× the host's 1 × 72;
  errors within 1.01× the host's on 48 of 51, all within ε.
- Review: no finding of high severity on H7's record; risk 1 (high) for H9 again (CH9.1c2 the last place for B38–B41, A31).
  Medium: A30/C20 (the per-call regions the device's cost), B38 (Kathleen's and locust's halves at different `main`s), B39
  (the device headline a one-rank build statistic), C19 (the second device operator's copies), L18 (every device choice
  from the host's machine class). The gate's own: G6 (CH7.2's cost per pair not isolated), G7 (no device memory), G8.
- Decisions: the user, 2026-12-16: "Close, all off (Recommended)", "Apply C1–C3 (Recommended)", "Accept all
  (Recommended)", "Rerun on Kathleen (Recommended)". Proposal §6.5 and §10's CH7.2 row amended (C1–C3, Appendix A); D3's
  row: H7 closed f64 only, the f32 half CH7.7's; the triage applied (CH7.9 and CHA.21 off the list; Alsos on CH9.1c2, CH7.8,
  CH4.7, CHA.13a, CHA.6, CHA.8, CHA.10, CHA.19; P22 and P23, triaged to CHA.5e, as CHA.5g off the list, since CHA.5e merged
  first, #388); CH7.5g, CH7.7, CH7.8 off the list, CH7.8 first for the device
  after H9.G.
- Corrections in the record: B43 (the Status's split result), B45 (`helmholtz-ch7-6.md` summary 4's ranges,
  `helmholtz-ch7-5e.md` §4's column "bit-identical run to run").
- Laplace: not touched (documents and the roadmap only).
- Follow-ups: the Mac lane's CH9.1c2 (H7.G was its last *Need* but H8.G), with its new Alsos and ours rerun on Kathleen at
  the current `main`; then H9.G on this review.

## 2026-12-17: CH9.1c2 The report from the campaign (CH9.1 done)
- **Done** (`/next-task CH9.1c2`, the Mac lane's task taken in the locust lane's worktree, its own lane finished at H7.G):
  CH9.1's report `tetraleaf-validate/results/helmholtz-ch9-1c.md`, record `docs/helmholtz/tasks/CH9.1c2.md`. Ours rerun on
  Kathleen (job 693293, 414 launches) and locust (host and device, 510 launches) at `main` 94e4059f beside the campaigns'
  FMM3D calls (B38; the H7 gate, the user: "Rerun on Kathleen (Recommended)"); the stage `trace` on each machine's flags
  (Kathleen job 693297, locust detached). `compare` prints ours' seconds to the microsecond below 0.1 s;
  `ch9-1c-tables.py` reads FMM3D's from its logs, counts a run at several ε once, names the memory columns, leads the
  device summary with the evaluation ratios, and sets a rerun beside its campaign (`versus`).
- **Findings:**
  - Ours ÷ FMM3D at matched accuracy: Kathleen 0.44 (closest) / 0.46 (within 5 %) over 47 runs, locust 0.33 / 0.34 over
    49; the rerun moved ours by 0.983 and 1.025 (gmeans), every checksum the same but Kathleen's dipole rows (CH9.0c3).
    CH9.1b's 0.48 / 0.52 and 9 flags were mostly the reading: W1 and W2 at kD = 10 are one run at every ε, now counted
    once (the flags 9 → 5 entirely so; every former flag still flagged at the microsecond, B40).
  - All 9 flags (Kathleen 5, locust 4; kD = 10 rows, runs of 6–176 ms) traced to the build, none to the evaluation: the
    M2L tables built for one evaluation on five, the scratch of 72 threads with the plane-wave tables on two, the fixed
    steps on the two one-leaf trees (A31). Follow-up CH4.7 (Also).
  - The device (locust, labelled apart): its evaluation 0.20 of FMM3D's call less its tree (0.10 on the large rows),
    1.19× the host's 1 × 72 (0.80× on the large rows); build + evaluation 1.64 with W1 at kD = 10 counted once (B39).
  - FMM3D's `fastker` on locust is scalar: its direct kernels compile to scalar code with libm `sin`/`cos` calls
    (clang 17, SCTL's 4-wide doubles have no NEON form); on Kathleen AVX-512 (B41). Threads every core, unbound, both.
  - Accuracy: within ε on every launch (≤ 0.335 ε Kathleen, ≤ 0.360 ε locust); the crosschecks stand.
- **Checks:** the selftests; fmt, Clippy of `tetraleaf-validate` (with and without `rustfft`), its docs (the M6); the M6
  smoke of the print (correctness only); the example built on Kathleen and locust (with and without `cuda`).
- **Decisions:** none.
- **Self-review** (a subagent): nothing blocking; seven prose figures corrected against the report's own tables (the
  rows not run 60, the dipoles' gain, the one-leaf steps, the evaluation's stage excess ≤ 3.7 ms, the machines' gap ours'
  not FMM3D's), the Reproduction's regex, the Status; the trace's stage cells at 0.1 ms; `versus` without checksums "–".
- **Deviations:** locust's host and device rerun too (B38's aim; CH7.6 predated CH8.3, CH8.5, CHA.5e); locust's first
  start stopped before any launch while the Mac lane's D9 held it; the traces' single launches read for the stage, the
  best launches' build parts for the cause; locust's `fastker` C++ by clang 17, not GCC.
- **Laplace:** not touched (an example's print, a tool, a report).
- **Follow-ups:** CH4.7 (Also: the nine flagged runs as test cases; the plane-wave tables, the per-thread scratch, a
  one-leaf tree's fixed steps); CH9.1d (Also: the multi-node rows at the closing defaults, this reading, FMM3D's locust
  reference vectorised or stated scalar); then H9.G on H7.G's review.

## 2026-12-17: CHA.5f `Plan`'s near-rule forms folded
- **Done** (Mac lane, `/next-task CHA.5f`; review 2026-11-19, P6): `Plan::with_near_rule` and
  `Plan::from_key_types_with_near_rule` removed from `tetraleaf-plan`. Laplace's `near_plan` (`tetraleaf-exec/src/fmm.rs`),
  `near_tests.rs` and `mpi_regressions`' six calls now pass the rule as
  `PlanRules { near: Some(&rule), ..PlanRules::default() }`, the removed forms' own bodies, to `with_rules` or
  `from_key_types_with_rules`. `Plan` keeps five constructors. Docs, `tetraleaf-plan/CLAUDE.md` and `optimisation.md`
  §8a name the `with_rules` forms. Record `docs/helmholtz/tasks/CHA.5f.md`. CHA.5 ticked with it (a–f; CHA.5g is its own
  line).
- **Checks** (the M6): fmt, Clippy (default, examples, workspace all targets), docs with `-D warnings`; at opt-level 1
  `cargo test --workspace` 1,798 passed; the MPI list at 2 and 4 ranks, 36 launches passed.
- **D9** (`tools/helmholtz/tasks/cha-7c-d9.sh`, `main` 837a698c against the branch, five runs a side):
  - Kathleen 693294 (node-c11a-011): all 25 rows within noise, errors equal.
  - locust: 24 of 25 within noise. f32 p = 3 auto kinds timed: +2.4 %, +2.8 % repeated, +0.8 % aligned (within noise).
    f32 p = 6 auto untimed: within noise first, then +1.1 % repeated and +1.8 % aligned (both beyond the spread); kinds
    timed within noise all three times.
  - No line an evaluation runs changed (the plan's build only), so both read as code placement (question 2, accepted).
- **Decisions:** the shape, the user, 2026-12-16: "PlanRules literal (Recommended)"; question 2 (locust's two rows as code
  placement), the user, 2026-12-17: "Accept as placement (Recommended)".
- **Deviations:** none from the plan. `workspace-structure.md` keeps the old names as a record of Phase 6 T12.
- **Laplace:** touched (`tetraleaf-plan`'s constructors, `Fmm`'s near-rule plan); bit for bit by construction and by the
  tests; D9 above.
- **Follow-ups:** none.

## 2026-12-17: H9.G Gate (H9 closed; every milestone closed)
- Done: `/milestone-gate H9` (the Mac lane's last item) on `main` at 4513c3a5. Report `docs/helmholtz/gates/H9.md`; no
  review passes (decision 10): H7.G's review `docs/reviews/2026-12-16-H7.md` carried, each finding's status at 4513c3a5 in
  the report's §5. H9's lines condensed (in full in `git show 4513c3a5:docs/helmholtz/roadmap.md`).
- Evidence: every task H9.G needs merged with no pending run (#338, #340, #341, #344, #353, #363, #385, #391; off the list
  and done #358, #361, #365, #368); the 5 `run-tests` runs on `main` since H7.G all green, every job at most 68 % of its
  limit (SIMD x86_64 6.8 of 10 min, G8 eased); both spike workspaces build (the M6, no warning). The gate, CH9.1
  (`helmholtz-ch9-1c.md`): ours under every default ÷ FMM3D at matched accuracy 0.44 / 0.46 on Kathleen (47 runs), 0.33 /
  0.34 on locust (49); 9 flagged runs, all our build on kD = 10 problems (CH4.7); within ε everywhere (≤ 0.360 ε); the
  dipoles (CH9.0) 498 rows within ε.
- The review carried: risk 1 (H9) answered by CH9.1c2 (B38, B39, B40, B41, A31 resolved); P7, P14, P20 resolved by CHA.5e
  (#388); A30/C20, C19, L18 and the HA findings open with their owners. The gate's own: G9 (§9.2's H6 row, per level at
  10⁻⁷ and 10⁻⁸, not tabulated), G10 (ours' memory per node not measured; CH9.1a2, CH9.1d), G11 (no H9 in the proposal).
- Decisions: the user, 2026-12-17: "1-4 as recommended". H9 closed; C1–C3 applied to the proposal (§9.2's H6 and new H9
  rows, §10's phase H9 and its opening paragraph, §12's D5; Appendix A); the triage (G9's Also on CH9.1d); the priority
  list after H9: CHA.5f, CH4.7, CHA.6, CHA.8's device part, CH7.8, CH9.1a2, CH9.1d, one session, no lanes, the standing
  yes for merging renewed until it is done (root `CLAUDE.md`, the next-task skill's "Lanes", the roadmap's rules).
- Laplace: not touched (documents, the roadmap, the proposal, the skills' wording only).
- Follow-ups: CH4.7 next on the new list (CHA.5f, item 1, merged on 2026-12-17 as #390 during the gate).
- Rules (the user, 2026-12-17: "approve the rule changes"): the retrospective's two proposals applied in this PR:
  `/milestone-gate` step 5, a correction naming a later task for a requirement adds it to that task's line in the same
  commit; `/next-task` step 8, a new task outside §10 names the §10 row to add, or says why none.

## 2026-12-17: CHA.5g `HelmholtzFmm`'s report apart
- **Done** (Mac lane, `/next-task CHA.5g`; review 2026-12-16, P22, P23): `HelmholtzFmm` keeps 15 public methods (the
  evaluations; the problem: `octree`, `plan`, `domain`, `degrees`, `nlevels`, `densities`, `gradients`; the hooks
  `reference_output`, `inject_device_error`, `expansions`; `report()`), 74 before. The other 60 getters are on the
  doc-hidden `HelmholtzReport` (`helmholtz/fmm/report.rs`) from `fmm.report()`. Same names, docs and values; returned
  references borrow the facade (`'a`). 466 call sites (exec's tests, validate, `spikes/census`) rewritten from the
  compiler's errors. `HelmholtzTuning`'s consumers outside the crate (validate's harness, `spikes/census`) named in its
  docs and `tetraleaf-exec/CLAUDE.md`, with no feature. Record `docs/helmholtz/tasks/CHA.5g.md`.
- **Checks** (the M6):
  - fmt, Clippy (every feature set), the `cuda` check, docs;
  - at opt-level 1, `cargo test --workspace` 1,799 passed;
  - the MPI list at 2 and 4 ranks, 36 launches passed;
  - `spikes/census` Clippy and tests.
- **Bits:** the A/B (`cha-5d-ab.py`, `cha-5e-lines.txt`, `main` a307accc) gave 25 of 27 lines the same. The two
  `helmholtz_fmm3d` lines differ in one caption that names the getter; exit codes are equal.
- **Decisions:** none asked. P23's "no feature" is recorded with its reason (the plan, `tetraleaf-exec/CLAUDE.md`).
- **Deviations:** the caption above.
- **Laplace:** not touched, but for one doc comment in `fmm.rs`, of a crate-private function.
- **Follow-ups:** CHA.5h (the report's public types; `placement`, `device_counters`, `build_timings`, `kind_timings`
  facade or report), off the list.

## 2026-12-17: CHA.5h The report's public types and the facade's last choices
- **Done** (`/next-task CHA.5h`, off the priority list, by name; CHA.5g's self-review):
  - `placement`, `device_counters`, `build_timings`, `kind_timings` and `max_points_per_leaf` moved from the hidden
    `HelmholtzReport` back to `HelmholtzFmm`, as Laplace's `Fmm` gives them to every user. Laplace's kind timings come
    through `evaluate`'s `StageTimings`; Helmholtz's `evaluate` returns none, so the getter is their one public reach.
  - The surface: `HelmholtzFmm` 15 → 20 public methods (4 doc-hidden), the report 60 → 55. `operator` stays on the
    report, the rule's one exception (it carries the tables and every choice the build made).
  - `LevelMemory`, `GlobalLocalsReport` and `LeafVShape` are doc-hidden with their one source.
  - `HelmholtzBuildTimings`, `TableTimings`, `HelmholtzDeviceCounters` and `Regime` are kept, each with a public source.
  - Public docs name no report getter: the builder's `max_points_per_leaf` and `table_store`, `NodeTables::Auto`, the
    `fmm` module's P2P note, the device module, the operator's timing notes.
  - Record `docs/helmholtz/tasks/CHA.5h.md`.
- **Tests:** no new test; the existing ones read the five getters from the facade. 22 call sites rewritten from the
  compiler's errors (exec's tests, validate's harness, `spikes/census`).
- **Checks** (the M6):
  - fmt; Clippy with every feature set; the `cuda` check; docs with `-D warnings`;
  - at opt-level 1, `cargo test --workspace`: 1,799 passed;
  - the MPI list at 2 and 4 ranks: 36 launches passed;
  - the CPU-runtime `helmholtz_device` passed;
  - `spikes/census`' Clippy and tests passed;
  - the A/B (`cha-5d-ab.py`, `cha-5e-lines.txt`, `main` c34397fb): 27 of 27 lines the same.
- **Decisions:** none asked. The facade's rule (Laplace's `Fmm` as the measure, `operator` excepted) is recorded in the
  plan and in `tetraleaf-exec/CLAUDE.md`.
- **Laplace:** not touched, but for one line of a crate-private module doc (`kinds.rs`).
- **Follow-ups:** none.

## 2026-12-17: CH8.4 The table store under the tables per node
- **Done** (`/next-task CH8.4`, by name, off the list): the reuse of a sweep under per node measured on W1's sphere at
  7,957,747 points, kD = 250, 500, 1000 in one launch at 40 × 1 (Kathleen job 693341, five settings × three launches),
  report `tetraleaf-validate/results/helmholtz-ch8-4.md`, record `docs/helmholtz/tasks/CH8.4.md`. The harness's level
  tables sum the parts and thread-seconds over the ranks (`TableLevel::built_total`, `reused_total`, `seconds_total`;
  "built Σ", "reused Σ", "thread-s Σ"). `helmholtz_m2l`'s `check_octave_per_node`: the RCR (Rotation) and diagonal
  octaves per node bit for bit with the storeless FMM, the node's reuse printed. Scripts `tools/helmholtz/tasks/ch8-4-runs.sh`,
  `ch8-4-tables.py`.
- **Findings:**
  - The loss: per node the node took 1 of 197 and 6 of 210 diagonal units (none of 84 and 20 RCR parts) from its stores
    at kD = 500 and 1000; per rank a rank builds 35 and 4 there.
  - An assignment keeping a part's owner (a unit some rank's store holds to the lowest such rank, one all-reduce over the
    node) made the node build per rank's 35 and 4 once, −29–31 % of the node's diagonal thread-seconds, no bit changed;
    the tables step's median −0.058 s (kD = 500) and −0.316 s (kD = 1000), −9–10 %, each within the larger spread (A's
    0.184 and 0.641 s, one slow pass): **not worth one** by the plan's rule. Reverted on the branch (`e54c713b`).
  - Why: the new coarse level (p = 241, 70 % of the diagonal work) is new at every kD and built under any owners, and
    the fill's buffers, windows and the leader's copy (499 MB) are the rest of the step. Per node without reuse is 8.8×
    faster than per rank with a full store at kD = 1000 (2.89 against 25.41 s).
- **Tests:** `check_octave_per_node` (bit for bit at k and 2k; a node of one rank takes every finer level); the
  harness's `check_table_store` holds the sums between the largest rank's and the ranks times it. The reverted
  assignment's tests (`store_held.rs`, `held_units_stay_with_their_holders`, the node's octave asserted) passed at 1, 2
  and 4 ranks before the revert; they fail without it at 2 ranks (level 4's 33 parts rebuilt over the node).
- **Checks:** see the PR (the M6: fmt, Clippy of the crates touched, `tetraleaf-tables`' tests, `helmholtz_m2l` and
  `helmholtz_node` at 1, 2 and 4 ranks; Kathleen: `check.sbatch`, `mpi.sbatch`).
- **Decisions:** question 1 (keep the assignment after all?), the user, 2026-12-17: "Q1 as recommended": left out.
- **Deviations:** none from the plan's reading; the sums' test in the harness's `check_table_store`, not `check_levels`;
  the warm check of `check_table_store` per node, changed for the
  assignment, reverted with it.
- **Laplace:** not touched (the Helmholtz harness, a test, scripts, docs).
- **Follow-ups:** none.

## 2026-12-17: CH4.7a The build's fixed steps on small trees
- **Done** (`/next-task CH4.7`, item 2 of the priority list after H9; CH4.7 split at the plan into CH4.7a, b1, b2 on the
  list and c off it, the user: "a, b1, b2 on; c off (Recommended)"): the pool built after step 2, its threads capped at
  ⌈n / G⌉ by the most points one rank passes (`HelmholtzTuning::points_per_thread`, `PointsPerThread`,
  `rules::capped_threads`, `default_points_per_thread`; G 1024 on AVX-512, 512 on AVX2, 256 on NEON, `helmholtz/machine.rs`); the V rule
  after the plan before the tables (on `HelmholtzOperator::planned_levels`), a level it leaves with no V pair taking no
  M2L tables (`with_v_free_levels`), RCR's M2L tables and blocks only on levels with V pairs; the harness's
  `--points-per-thread`, "pool" and `Row::pool_threads`, "Build" to the microsecond. Report
  `tetraleaf-validate/results/helmholtz-ch4-7a.md`, record `docs/helmholtz/tasks/CH4.7a.md`.
- **Findings:**
  - The cap alone (the same binary, A B B A A B, three launches): locust 0.732 of build plus one evaluation over the six
    flagged small cases (W2 at kD = 10 0.57–0.66), Kathleen AVX-512 0.933 (W1, W2 0.79, 0.86; W3 at 10⁻⁸ 1.06), AVX2 at
    x86's 1024 1.055 (question 1). Against `main`: locust 0.721, Kathleen 1.054; every checksum the same; the cap binds on
    no large case.
  - Beside FMM3D's calls (CH9.1c §3; indicative): locust's W2 and W3 at 10⁻⁶ now 0.86 and 0.94 of FMM3D's closest call;
    the other seven flags stay (Batched's matrices, the waves' quadrature, the one-leaf trees' fixed steps).
  - Kathleen's W3 at kD = 10, 10⁻⁸ loses all 3,096 V pairs to the V rule after the plan, but the 40 ms under
    "plane-wave tables" are the waves' quadrature (its α counts), which the level's choice and wave count need: the
    leave-out saves the shift tables and buffers, not that time.
- **Checks:** fmt, Clippy (default, examples, workspace, `cpu`, `rustfft`), docs, `cargo test` and `--workspace` at
  opt-level 1, the MPI list at 2 and 4 ranks (the M6); the census spike type-checked.
- **Decisions:** the split, n = 1 settable for CH4.7b2 ("n = 1, settable (Recommended)"), the §10 row ("Add a CH4.7 row
  (Recommended)"), the user, 2026-12-17; proposal §10 and Appendix A amended. Question 1, AVX2's own G = 512, the user on
  #395, 2026-12-17: "Q1 as recommended".
- **Self-review** (a subagent): see the PR.
- **Deviations:** code before tests; locust's first `threads` run invalid (the example's plumbing) and NEON's G first read
  from it, rerun; Kathleen's first job stale (rsync mtimes); a stage `cap` added; `helmholtz_node`'s RCR case at 8 points
  per leaf (report §8).
- **Laplace:** not touched (Helmholtz paths and the harness only).
- **Follow-ups:** CH4.7b1 (Also: the waves' quadrature priced; no wave count for a level without pairs); CH4.7b2 (Also:
  the cap by planned work; the one-leaf path with only a direct sum's steps).

## 2026-12-17: CH4.7b1a No wave count on a level without V pairs
- **Done** (`/next-task CH4.7b1`, item 2 of the priority list after H9; CH4.7b1 split at the plan into CH4.7b1a, b1b, b1c,
  all on the list): no quadrature in the build for a level with waves that runs no V pair on any rank. CH8.5's left-out
  levels record their precision and count their waves when a report asks (`plane_wave_waves`, `level_work`); the assigned
  `Global` locals' weights (`agreed_level_costs`, `planned_level_work_counting`) count no waves on the levels the final plan
  leaves without V pairs, predicted from the first plan (one all-reduce; a debug assertion against the second plan on the
  raised levels); the test hook `counted_wave_levels`. Report `tetraleaf-validate/results/helmholtz-ch4-7b1a.md`, record
  `docs/helmholtz/tasks/CH4.7b1a.md`.
- **Findings:**
  - Kathleen (AVX-512, 4 × 10), W3 at kD = 10, 10⁻⁸: build 47.5 → 6.7 ms ("replan" 41.2 → 0.2 ms), build plus one
    evaluation 0.35 of `main`'s, 0.99 of FMM3D's call (CH4.7a: 2.85). The other flagged runs 0.98–1.04 on both machines;
    every checksum `main`'s.
  - That level 2 is V-free already in the first plan, not raised: CH4.7a §6 read it as emptied by the V rule after the
    plan. The first draft's prediction (raised levels only) saved nothing there.
  - The branch's first evaluation there runs its P2P 20 % slower than `main`'s, the same by the third: warm-up after a
    build 40 ms shorter (job 693400).
- **Checks:** see the PR (the M6: fmt, Clippy, docs, `cargo test` and `--workspace` at opt-level 1, the MPI list at 2 and
  4 ranks, the debug-time check of `helmholtz_near`).
- **Decisions:** none asked; the split under the skill's size rule.
- **Self-review** (a subagent): no blocking finding; the prediction widened to every level, the plan's wording corrected.
- **Deviations:** the first A/B on the first draft (superseded); a diagnostic job after the data; a second check
  (`check_wave_tables`) beyond the plan's one (report §6).
- **Laplace:** not touched (Helmholtz paths only).
- **Follow-ups:** CH4.7b1b (Also: the quadrature built twice where a count was asked before the tables).

## 2026-12-17: CH9.1a2a The interface rows: several vectors, potentials only, the memory per node
- **Done** (`/next-task CH9.1a2`, item 6 of the priority list after H9, taken ahead of items 3–5 by the user on 2026-12-17:
  CH4.7b1 and CHA.6 in other sessions, CHA.8's device part colliding with CHA.6; CH9.1a2 split at the plan into CH9.1a2a and
  CH9.1a2b, both on the list): the driver's problems of m charge vectors (`NDFMMHV1`) and potentials only (PG), its outputs
  `NDFMMHO2`/`NDFMMHF2` and `helmholtz-vec-check`; `helmholtz_fmm3d`'s files of several vectors (`write_vectors_problem`,
  `read_sampled_vectors`, `read_full_vectors`, `sample_errors_all`), `--vectors`, `--no-gradients` and `--node-memory` (a table
  "Node memory", `NodeMemory::cells` shared with `helmholtz_accuracy`, its table unchanged); the matrix's `vec8` and `pot`
  as modifiers of a row's runs and its `memory` runs in `ch9-1-runs.sh` and `ch9-1-tables.py`. Ours per level needed nothing
  (CH9.1c1's "Levels"). Report `tetraleaf-validate/results/helmholtz-ch9-1a2a.md`, record `docs/helmholtz/tasks/CH9.1a2a.md`.
- **Findings:**
  - FMM3D's vectorised and potential-only calls agree with `hfmm3d_s_c_g` to 3.5·10⁻¹⁶ of the largest value on the M6 and
    exactly on Kathleen and locust; one vector with gradients is byte for byte the old driver's on all three.
  - With 8 vectors at N ≥ 2·10⁶ FMM3D's `default` cannot allocate its plane-wave workspace (ier 8) at 3·10⁻³ on both
    machines and at 10⁻⁹ on Kathleen, and `fastker` at 3·10⁻³ on W1 at kD = 500 is killed at Kathleen's 188 GB: the two
    rows take `fastker` alone.
  - Ours' memory per node (the dry run's, one split): `Pss` peak 3.0–8.3 GB on Kathleen (2 × 20), 4.0–11.7 GB on locust
    (2 × 36) over the four memory rows at 10⁻³ and 10⁻⁸.
  - The ten rows add 5.09 h to Kathleen's matrix and 2.00 h to locust's (3.96 h and 1.16 h under the campaign's protocol);
    at 12 hours the memory rows are in, the vec8 and pot rows not run.
- **Checks:** fmt; Clippy of `tetraleaf-validate` (also `rustfft`); its tests at opt-level 1 on the M6 (twice, at cc3bee3c
  and 705b4b78); rustdoc; `check.sbatch root strict` on Kathleen (job 693401, at cc3bee3c); `ch9-1-tables.py selftest`,
  `common.py selftest`; `shellcheck`; the driver's checks on three machines; the dry runs (Kathleen 693424, locust).
- **Decisions:** the split (the task's own, both parts on the list); the large vec8 rows on `fastker` alone (CH9.1a1's rule
  for a row whose build fails). No sign-off asked.
- **Self-review** (a subagent): no blocking finding; its minor ones fixed (the driver's vector arrays only where used, the
  potentials' check over φ's scale, the estimates as the fallback for rows without a dry run, the dash cells tested, docs).
- **Deviations:** the memory rows' launches per split (the plan corrected); the Kathleen dry job from a second tree after
  a refused submission; locust's dry run on cc3bee3c's driver, the fix relinked and checked after (report).
- **Laplace:** not touched (the harness and `tools/` only).
- **Coordination:** locust's dry run ran while CH4.7b1a's and CHA.6's locust timings were paused, by messages between the
  sessions (the quiet gate cannot see this user's own launches).
- **Follow-ups:** CH9.1a2b (the volume grid, Laplace's rows, the cut over all 19); CH9.1d's Also (the vec8 rows on
  `fastker`, Kathleen's `v8-w1-500` without its coarsest grid eps; the memory rows beside FMM3D's launch peak).

## 2026-12-17: CHA.6a One host plane-wave traversal
- **Done** (`/next-task CHA.6`, item 3 of the priority list after H9; CHA.6 split at the plan into CHA.6a–d, all on the
  list): the plane-wave M2L's traversal of both host operators once, in `tetraleaf-exec/src/driver/plane.rs` (the slot
  table, the parent runs, the sources by slot, the parent call's merge, gather and conversion order, the sibling search of
  the split by child, the split rule `by_child` with each operator's share), generic over `PlaneKernel` (implemented by
  Laplace's `PlanePass` and the Helmholtz `WavePass`, each a pass's context holding its waves); `PlaneBuffer::chunk` on
  its `parent_end`. Laplace's `PLANE_CHILD_SHARE` 4 and the Helmholtz one's 2 each the operator's named constant. D9's
  table states the ranges (B31). Report `tetraleaf-validate/results/helmholtz-cha-6a.md`, record
  `docs/helmholtz/tasks/CHA.6a.md`.
- **Findings:**
  - Bit for bit `main`'s: Laplace on the M6, locust (NEON) and Kathleen (AVX-512), 216 files each (f32/f64, p = 6 and
    8, cube and sphere, 1 and 3 vectors, every split at 1 and 4 threads, 1 and 2 ranks); the Helmholtz A/B's 24 lines.
  - D9, Kathleen (node-c11a-122): the `PlaneWave` rows within noise in every set; four control rows (Classes and Rotation,
    which never run the changed code) beyond the spread, two each way (+6.3 %, +5.2 %, −3.2 %, −3.9 %), the same in D9's
    repeat; with both sides' loops aligned all 25 rows within noise, every range overlapping (question 1).
  - D9, locust: the third launch undisturbed, all 25 rows within noise, every range overlapping; the first two disturbed
    by another project's tests running as the same user, which the `ps` gate missed (load averages to 208).
- **Checks:** fmt, Clippy (default, examples, workspace, `cpu,metal`, `rustfft`), the CUDA type-check, docs, `cargo test`
  and `--workspace` at opt-level 1, doc tests, the MPI list at 2 and 4 ranks, `helmholtz_device` on the CPU runtime (the
  M6; again after merging `origin/main` with #397).
- **Decisions:** the split ("a–d, all on (Recommended)"), Laplace's paths ("Go (Recommended)"), the thresholds ("Keep
  both (Recommended)"), the user, 2026-12-17 Question 1, Kathleen's four control rows as code placement, the user on #399, 2026-12-17:
  "Q1 as recommended".
- **Self-review** (a subagent): no blocking finding; the tables resolved once per pass on Laplace's, `PlaneBuffer::chunk`
  on the one parent run, the A/B widened to 2 ranks and 3 vectors, a box size of 2 in the unit tests.
- **Deviations:** Kathleen job 693402 (the code before the self-review) cancelled; three locust launches (two
  disturbed); D9's repeat and an aligned set on Kathleen (B33).
- **Laplace:** touched (`driver.rs`, `operator.rs`, `operator_plane_wave.rs`): bit for bit, D9 as above.
- **Follow-ups:** CHA.6b, CHA.6c, CHA.6d (Also: D9's locust gate by the load average and a check at each run's end).

## 2026-12-17: CH4.7b1b The tables' build cost per form and level
- **Done** (`/next-task CH4.7b1b`, item 2 of the priority list after H9): `TableBuildCosts` (thread-ns per level at
  q = p + 1: RCR's M2L tables, Batched's matrices, the diagonal tables, the waves' tables and their quadrature per
  precision), one set per machine class (`helmholtz/machine.rs`, `rules::table_build_costs`; x86 for AVX-512, AVX2 and the
  scalar kernel, NEON its own), read by no default; `HelmholtzOperator::modelled_table_builds`; the MPI-free example
  `helmholtz_table_build`; `helmholtz_accuracy`'s "modelled s"; `tools/helmholtz/ch4-7b1b-runs.sh`, `ch4-7b1b-fit.py`.
  Report `tetraleaf-validate/results/helmholtz-ch4-7b1b.md`, record `docs/helmholtz/tasks/CH4.7b1b.md`.
- **Findings:**
  - At one thread, held out (median |r − 1|): Batched 0.010, the diagonal tables 0.011–0.016, the quadrature 0.04–0.05, the
    waves' tables 0.05–0.14 on both classes; RCR's M2L tables 0.03–0.05 on k̂ ≤ 22, missing on the full grid (k̂ = 32: 2.8×
    the q³ trend).
  - Batched's matrices are p⁵: 1.4 s at p = 15, 5.2 s at p = 20 per level on x86 at one thread (0.76 and 2.6 s on NEON's
    constants), independent of k̂.
  - In the FMM: NEON within the reading for every family; x86's Batched within it (AVX-512 and AVX2 alike: no table build
    reads the ISA), its diagonal and waves parts 1.3–1.7× their one-thread time.
  - The quadrature is built twice on a waves level with V pairs under the assigned locals on several ranks (W3 at kD = 100,
    4 × 10: 36 ms of "replan" in a 1.41 s build).
- **Checks:** see the PR (the M6).
- **Decisions:** questions 1 (RCR's model on k̂ ≤ 22) and 2 (a load factor per class in CH4.7b2), the user on #400,
  2026-12-17: "Q1 and Q2 as recommended".
- **Self-review** (a subagent): see the PR.
- **Deviations:** the quadrature timed after the tables; Batched's range p ≤ 20 (its dense budget); no iprec 1 point; RCR's
  constants a variant set after the held-out data; the waves read per rank in the FMM; CH4.5's large cases added; the
  load-average gate (report §7).
- **Laplace:** not touched.
- **Follow-ups:** CH4.7b2 (Also: the model at the threads it runs on; the counted quadrature handed to the build).

## 2026-12-17: CHA.21 Exec's test case selection by `tetraleaf_unoptimized`
- **Done** (off the priority list, given to a subagent by the main session; added at the H7 gate, review 2026-12-16,
  T14): the 19 case selections of `tetraleaf-exec`'s tests that read `cfg!(debug_assertions)` (the Helmholtz FMM
  executables' threads, widths, deeper-tree tables, pair paths, unbounded buffers, time-rule and override cases and two
  ε = 10⁻⁶ scenarios; the plane-wave pair body's offsets; the device FMM's larger cases; `mpi_exec`'s two budgets and
  its eight vectors, blocking path and `Batched`) read `cfg!(tetraleaf_unoptimized)` (CHA.16's build script), so CI's
  and Kathleen's opt-level-1 runs run them; opt-level 0 leaves out what it did. `tests/operator/panics.rs`' two
  `#[cfg(debug_assertions)]` tests kept: their panic is the library's `debug_assert!`. Record
  `docs/helmholtz/tasks/CHA.21.md`.
- **Findings:**
  - 21 `debug_assertions` lines in eight files, the same at the review's tree: 19 selections (18 `cfg!(debug_assertions)`,
    one `cfg!(not(…))`) and the two attributes; the review's "20 in seven files" was one off.
  - On the M6 at opt-level 1, A/B against `main`'s binaries at 2 ranks under another task's load: `helmholtz_yukawa`
    +20–30 s a launch (+25–45 %), `mpi_exec`, `helmholtz_fmm` and `helmholtz_m2l` within the noise; CI's estimate
    +0.5–1.5 min per `run-tests-mpi` run step. CI's run on #402 (a slow runner, 1.2–1.5× on unchanged executables):
    `helmholtz_yukawa` 158 → 354 s at 4 ranks (about 1.7× net of the runner), the 4-rank run step 16m38 of 25 min.
  - Neither `mpi_exec` budget skipped a scenario at opt-level 1 on `main`, here or in CI's logs.
- **Checks:** see the record (the M6: fmt, Clippy, also `cpu,metal` and `rustfft`, the CUDA check, rustdoc,
  `cargo test --workspace` at opt-level 1, the MPI list at 2 and 4 ranks, `helmholtz_m2l` with `rustfft` at 1 and 2,
  the opt-level-0 runs of every changed executable).
- **Decisions:** the MPI run step's `timeout-minutes` 25 → 35 (the job's 60 unchanged), the user, 2026-12-17: "Raise
  to 35 min (Recommended)".
- **Deviations:** the CI estimate from the M6 under load was low (CI's 4-rank step at two thirds of its limit); CI's
  times after are the PR's run (the record's "Pending runs").
- **Laplace:** no library code; `mpi_exec`'s Laplace checks gain cases at opt-level 1, none changes.
- **Follow-ups:** none; `.claude/skills/verify/SKILL.md` and the root `CLAUDE.md` name exec's
  `cfg(tetraleaf_unoptimized)` selections (on #402).

## 2026-12-17: CH4.7b1c The time rule's choices scored per level
- **Done** (`/next-task CH4.7b1c`, item 2 of the priority list after H9; CH4.7b1's last sub-task, so CH4.7b1 is done): the
  time rule's choice per level against the forced options (the waves, the diagonal form, RCR; CH4.3b2a's settings), on W2 at
  kD = 100, 250, 500 (10⁻³, 10⁻⁶, 10⁻⁸) and CH4.6a2's four cases, three launches per setting, one setting per launch, on
  AVX-512, AVX2 and NEON; `tools/helmholtz/tasks/ch4-7b1c-runs.sh`, `ch4-7b1c-tables.py`. No library change. Report
  `tetraleaf-validate/results/helmholtz-ch4-7b1c.md`, record `docs/helmholtz/tasks/CH4.7b1c.md`.
- **Findings:**
  - The rule within 1.05× of the fastest option on 52/53 levels (AVX-512), 53/54 (AVX2), 46/51 (NEON); W2 (outside the fit)
    misses only at 10⁻⁸ on NEON.
  - Every miss is the waves kept against a faster form at ε ≤ 10⁻⁷, k a 10.8–27.1 (1.10–1.64×); five above 5 % of their
    case's M2L (three of them CH4.6a2's named levels; the fourth, NEON's W1 at kD = 500, level 5, 2.6 %).
  - Every forced setting within 1.1× of the rule off's errors.
- **Checks:** the scripts' selftests and smoke (the M6, untimed); no library code changed.
- **Decisions:** none asked.
- **Self-review** (a subagent): see the PR.
- **Deviations:** locust's gate on the busy cores (not the load average); the classes ran in 23–33 min, not 2–3 h.
- **Laplace:** not touched.
- **Follow-ups:** CH4.7b2 (Also: the waves against the form at ε ≤ 10⁻⁷, k a ≥ 10, with the form's build).

## 2026-12-17: CH9.1a2b1 The volume grid
- **Done** (`/next-task CH9.1a2b`, item 6 of the priority list after H9; CH9.1a2b split at the plan into CH9.1a2b1 and
  CH9.1a2b2, both on the list): `helmholtz_workloads::Workload::Grid` (`grid:<n>`, the m³ cell centres of the root cube, x
  fastest, a count that is no cube refused), the matrix's six `m26` and `m33` rows runnable, `check_grid`. Report
  `tetraleaf-validate/results/helmholtz-ch9-1a2b1.md`, record `docs/helmholtz/tasks/CH9.1a2b1.md`.
- **Findings:**
  - W1–W4 unchanged bit for bit (the census spike's port check); the relative ℓ2 over every point of 16³ within ε under
    the defaults at kD = 10, κD = 10 and kD = 10 + 5i with the constant density, each tree with V pairs.
  - On 32³ beside FMM3D (the M6): ours' worst box for ∇φ at 10⁻⁶ 7.3 ε (kD = 30) and 6.9 ε (κD = 10), within §9.1's
    100 ε, above FMM3D's 0.11 and 1.21 ε (whose ℓ2 lies 7–25× below ε); whether the lattice is worse than W1–W4 is
    CH9.1d's (M26's rows at 10⁶ points, both classes).
  - The six rows take 0.10 h on Kathleen and 0.12 h on locust (estimated 1.45 h and 1.31 h).
- **Checks:** fmt; Clippy of `tetraleaf-validate`; its tests at opt-level 1 on the M6 (the harness test 66 s); the census
  spike's port check; rustdoc; `check.sbatch root strict` on Kathleen (job 693508, after the quota cleanup); the tables'
  selftest, `shellcheck`; the dry runs (Kathleen 693489, locust).
- **Decisions:** the split (the task's own); the deletion of the 92 merged trees on Kathleen, the user, 2026-12-17: "Delete
  merged trees (Recommended)".
- **Self-review** (a subagent): no blocking finding; fixed: `from_name`'s cube test without overflow, `check_grid` asserting V
  pairs (where a class's near rules convert every V pair, x86's at kD = 10 + 5i as CI's runner found, the case again
  with the near rules off; checked on dps31's AVX2 and the M6), the report's M26
  wording (no claim the lattice is worse), the M6 smoke archived, comments.
- **Deviations:** the first `check.sbatch` failed on the full quota; `check_grid` 14 s, not "a few seconds".
- **Laplace:** not touched.
- **Coordination:** locust's dry run after CHA.6a's D9 (its "done" at 15:09), with fmm-lane-locust's OK.
- **Follow-ups:** CH9.1a2b2 (Laplace's rows, the cut over all 19); M26's and M33's rows in CH9.1d (its line names them).


## 2026-12-17: CH9.1a2b2 Laplace's rows
- **Done** (`/next-task CH9.1a2b2`, item 6 of the priority list after H9, its last part; CH9.1a2b and CH9.1a2 done with it):
  `tetraleaf_validate::scaling::ChargeDensity { Random, Constant }` and `Workload::density` (`Random` in `Workload::new`),
  `scaling --density` (`density=` at the summary's end), `tetraleaf-bench --write-problem --density` (the distribution code
  + 16 for constant, an older file read as random), `tools/scaling/run.sh t9-fmm3d`'s `T9_DISTS`, `T9_STRATEGY`,
  `T9_DENSITY`, `tools/fmm3d/run.sh`'s `DENSITY` and its match of `auto` runs, `ch9-1-runs.sh`'s stage `laplace` and the
  tables' pricing of it. Report `tetraleaf-validate/results/helmholtz-ch9-1a2b2.md`, record `docs/helmholtz/tasks/CH9.1a2b2.md`.
- **Findings:**
  - T9 under Laplace's defaults runs PlaneWave at f64 p = 8 and 12 on both classes (AVX-512, NEON); on the cube at 10⁶
    its φ equals T9's under Batched (1.9e-5 and 6.9e-7), ∇φ within 2 %, so the matched eps stay T9's; on the constant
    density's sphere both codes' errors are lower, the matched eps move at p = 12 (2e-5), and at p = 8 FMM3D's plateau
    (3.84e-6 from eps 1e-2 to 5e-4) leaves its match 8.6× less accurate than ours. B14's and B15's comparisons are CH9.1d's.
  - The three rows take 0.28, 0.42, 0.44 h on Kathleen and 0.31–0.33 h on locust (estimated 0.62 h each), FMM3D's launch
    86–92 % of each; the 19 rows of CH9.1a2 6.33 h and 3.08 h at 12 h; no row moves in or out of either cut.
  - The locust gate counted Laplace's `scaling` ranks as another user's load (Open MPI 5's own process groups); it now
    leaves them out, as `helmholtz_*`.
- **Checks:** fmt; Clippy of `tetraleaf-bench` (and with `cpu,metal`), `cargo check -p tetraleaf-bench --features cuda`,
  its tests at opt-level 1, `tests/scaling.rs` at 1 and 2 ranks on the M6; `check.sbatch root strict` on Kathleen (job
  693527: workspace Clippy, tests, rustdoc); the tables' selftest; `shellcheck` of the three scripts (counts as on `main`);
  `DRY_RUN=1` of both T9 scripts identical before and after; the dry runs (Kathleen 693528, locust).
- **Decisions:** none.
- **Deviations:** ours' errors from T9's one-vector launch (its 8-vector launch prints none); locust's first start
  stopped and rerun after the gate's fix.
- **Laplace:** the harness (`scaling`) and the benchmark tool only; no library path or default; every existing workload,
  charge, problem file and T9 launch unchanged at the defaults.
- **Coordination:** locust's dry run announced to fmm-lane-locust and fmm-lane-mac (both idle), "done" sent at its end.
- **Self-review** (a subagent): no correctness finding; fixed: `--density` in `tetraleaf-bench`'s usage and help and its
  crate docs, the `scaling` module docs, the tables' 1,800 s fallback for a Laplace row without a dry run (the plan's,
  missing), the report's ∇φ wording and the p = 8 match on B15's plateau, the M6 smoke's splits, `match`'s one strategy
  and density per `OURS` and `t9-device`'s use of `T9_DISTS`/`T9_DENSITY` documented.
- **Follow-ups:** CH9.1d: `ch9-1c-tables.py`'s `expected_outputs` knows no `laplace` run (it would report a run Laplace row
  missing `<laplace: CH9.1a2>`); B15's p = 8 not at matched accuracy (above).

## 2026-12-17: CHA.6b The device lists on the same traversal
- **Done** (`/next-task CHA.6b`, item 3 of the priority list after H9, CHA.6's second part): the two device builders of the
  plane-wave M2L's lists run each parent through `driver::plane`'s new `parent_frames` (the run's sources by slot, then the
  parent call of frames 0–2, every computed child served): Laplace's `plane_wave_parents` (`device.rs`, `ParentLists`) and
  the Helmholtz device's `chunk_lists` (`helmholtz/device/plane_wave.rs`, `ListKernel`, the parent runs from the boxes'
  Morton keys through a `Window`); `PlaneLevel` takes an offset type (`OffsetIndex`: `u16`, `u32`), `parent_call` the frame
  as an argument. The old builders kept as `#[cfg(test)]` oracles. Report `tetraleaf-validate/results/helmholtz-cha-6b.md`,
  record `docs/helmholtz/tasks/CHA.6b.md`.
- **Findings:**
  - The lists equal the old builders' (Helmholtz 96 cases; Laplace every level of a uniform and an adaptive tree).
  - Every output bit for bit `main`'s: Laplace's host (216 files on the M6 and Kathleen), its device (18 files on the CPU
    runtime, locust's H100 and dps31's A4000), the Helmholtz device (8 lines on the CPU runtime and dps31, 4 on locust).
  - The first four Helmholtz device lines took the diagonal form (0 plane-wave launches); the four with `--diagonal off`
    ran the device's waves (4–24 launches on the CPU runtime, 4 and 16 on dps31).
  - D9: CUDA within noise (f32 +0.2 %, f64 −6.4 %, overlapping); locust's host within noise but two kind-timed rows the
    change does not run (+1.6 %, +2.2 %); Kathleen's normal builds placement both ways, aligned all 25 rows within noise.
  - CUDA f64 p = 8 at N = 10⁶ 44.5–48.8 ms today (CHA.6d's B42).
- **Checks:** the M6: fmt, Clippy (default, examples, workspace, `cpu,metal`, `rustfft`), the CUDA check, docs (also with
  `cpu`), `cargo test` and `--workspace` at opt-level 1, the MPI list at 2 and 4 ranks, the device tests on the CPU runtime
  (release and ignored); locust: Clippy `cpu,cuda`, the CUDA tests and ignored ones.
- **Decisions:** constraint 1 and D9's scope, the user, 2026-12-17: "Go: CUDA + host D9 (Recommended)". Taken as
  recommended under the lane rules of 2026-12-17 (#405): D9's placement rows; the device A/B lines with the diagonal form
  off.
- **Self-review** (a subagent): no blocking finding; field docs, the plan's wording; the Helmholtz A/B checked for
  plane-wave launches (none at first, hence the added lines).
- **Deviations:** no separate `parent_frames` test (the oracle tests run every parent through it); the shared scratchpad's
  verify script was overwritten by CHA.21's subagent, so `/verify` ran twice; an unquoted heredoc ran a local CUDA test
  build on the M6 (stopped, no effect).
- **Laplace:** touched (`driver/plane.rs`'s types and argument, `device.rs`' lists): bit for bit, D9 as above.
- **Follow-ups:** CHA.6c, CHA.6d (Also: the CUDA number above).

## 2026-12-17: CH4.7b2a The form choice on the build, opt-in
- **Done** (`/next-task CH4.7b2`; CH4.7b2 split at the plan into CH4.7b2a–d, all on the list, the user: "b2a–b2d, all on
  list (Recommended)"; CH4.7b2d taken by fmm-lane-kathleen; CH4.7b2b–c to group C under the lane rules of #405):
  `FormChoice` (`HelmholtzTuning::form_choice`, `Rules` the default), the rule on the operator (`with_form_choice`,
  `planned_form_builds`, the moved levels joined to an override's `forced_rcr`), λ per class (`BUILD_LOAD_X86` 1.37,
  `BUILD_LOAD_NEON` 1.05, `rules::build_load_factor`), `HelmholtzOperator::form_choices`; the harness's `--form-choice`
  and table "Form choice"; `ch4-7a-runs.sh form`, `ch4-7b2a-tables.py`. Report
  `tetraleaf-validate/results/helmholtz-ch4-7b2a.md`, record `docs/helmholtz/tasks/CH4.7b2a.md`.
- **Findings:**
  - At one evaluation the rule moves Batched's levels of the flagged small trees to RCR (Kathleen's W3 at kD = 10, 10⁻³
    build 27.7 → 5.4 ms, W4's sphere 142 → 39 ms, one launch each), and on CH4.5's large cases the form's levels and a
    waves level, where the cost model prices RCR's evaluation lower than the time rule does.
  - The errors stay within ε on every case whose choice changes, on every class.
  - The rule's planned work first counted V-free levels' waves (CH4.7b1a's 40 ms back); fixed.
  - On NEON a moved waves level wastes the quadrature its pricing built (W2, W3 at kD = 10, 10⁻⁶: build doubled), and the
    evaluation-decided moves were slower on every large case: Alsos on CH4.7b2b.
  - CH4.7b1c's misses at n = 1: the forced form no better on 16 of 18 case–class pairs.
- **Checks:** see the PR (the M6: fmt, Clippy, docs, `cargo test --workspace` 1,813, the MPI list at 2 and 4 ranks, the
  debug time of `helmholtz_m2l`).
- **Decisions:** the split, the evaluations by `HelmholtzCosts`, CH4.7b2b's adoption rule (the user, 2026-12-17,
  "(Recommended)" each); none left, under #405's rule.
- **Self-review** (a subagent): see the PR.
- **Deviations:** λ from data that predates the reading; the large-n test reworded; the waves' recount fixed; the runs as a
  stage of CH4.7a's script.
- **Laplace:** not touched.
- **Follow-ups:** CH4.7b2b (the campaign and the default; group C), CH4.7b2c (group C).

## 2026-12-18: CH4.7b2d1 The pool capped by the planned work
- **Done** (`/next-task CH4.7b2`, item 2 of the priority list after H9, the Kathleen lane; CH4.7b2 split into a–d at
  CH4.7b2a's plan, CH4.7b2d into d1 and d2 at this one): `HelmholtzTuning::work_per_thread` (`WorkPerThread`:
  `Machine`, `Seconds`, `Off`), `rules::work_capped_threads`, `default_work_per_thread` per class (`machine.rs`), the
  planned work W of `HelmholtzFmmBuilder::work_pool` / `planned_pool_work`, made of `HelmholtzCosts` over the plan's counts
  (the waves per box by the time rule's model) and `HelmholtzOperator::planned_table_builds` on the levels with V pairs.
  W, the cap and the pools' counts are agreed in one all-reduce. `report().pool_work()`; the harness's
  `--work-per-thread` and "pool work s". `tools/helmholtz/tasks/ch4-7b2d1-runs.sh`, `ch4-7b2d1-tables.py`. Report
  `tetraleaf-validate/results/helmholtz-ch4-7b2d1.md`, record `docs/helmholtz/tasks/CH4.7b2d1.md`.
- **Findings:**
  - w by the plan's reading: AVX-512 8 ms (the grid's edge), AVX2 4 ms, NEON 4 ms.
  - Adoption against the points cap: AVX-512 passes (0.893; W3 at kD = 10, 10⁻⁸ 0.72, W3 at kD = 10, 10⁻³, 4 × 10 0.65).
    AVX2 fails (0.982; W1 at kD = 10 1.26). NEON fails (1.064; W2 at kD = 10 1.31–1.34): the model's W does not order
    NEON's small trees as their best thread counts do.
  - Against `main`: AVX-512's flagged runs 0.929 (W3 at kD = 10, 10⁻⁸ 22.1 → 15.4 ms, below FMM3D's 20.9 ms), NEON 0.996;
    every checksum `main`'s.
  - A pool built after the plan starts its threads on the build's NUMA node (Kathleen 1 × 40: 41 busy threads on 21
    physical cores, the evaluation 1.20–1.28× slower until the scheduler spreads them). The rule keeps the step-2 pool
    unless the counts differ by more than an eighth.
- **Checks:**
  - M6: fmt; Clippy and rustdoc of exec and validate; exec's `tests/helmholtz`; `helmholtz_fmm` and `helmholtz_near` at
    1, 2, 4 ranks (opt-level 1); validate's tests.
  - Kathleen: `check.sbatch root strict` (job 693589).
  - The scripts' selftest and shellcheck.
- **Decisions:** taken as recommended under the lane rules (#405): the split; AVX2 and NEON keep the points cap; the
  pool's placement as built (the plan, the decision table's row CH4.7b2d1).
- **Self-review** (a subagent):
  - blocking, fixed: the cap's values were not agreed over the ranks (a mixed-class job would hang); the model test
    `pool_work_model` was missing;
  - fixed: the 39 → 40 rebuild (the eighth), NaN W, a pruned waves level, `check_defaults`' two threads, docs, the
    `threads` stage rerun under the final placement.
- **Deviations:** the pool's placement changed after the data (report §4, §8). `large-ab` was added. The two 1 × T
  crossing cases did not cross. `pool_work()` gives W alone, and W lives in `fmm/build.rs`.
- **Laplace:** not touched.
- **Coordination:** locust after the mac lane's CHA.6b and the locust lane's CH4.7b2a (slot ledger, #407); Kathleen's
  check job 693586 cancelled when the code moved under it, rerun as 693589.
- **Follow-ups:** CH4.7b2d2 (group C), and folding `planned_table_builds` with CH4.7b2a's `planned_form_builds` (an Also
  on CH4.7b2b, below). A NEON work model that tracks its small trees is not pursued (the points cap holds there); CH4.7b2b's
  campaign re-reads the caps with the refitted models.

## 2026-12-18: Group A (CHA.6c, CHA.6d) One slot map and one chunk budget; B42's anchor
- **Done** (`/next-task group-a`, the Mac lane's first merged group; CHA.6 done with it, CHA.6a–d): CHA.6c's
  `helmholtz/operator_buffers.rs` (`SlotMap`, `ChunkBudget`) under `PlaneBuffer`, `RcrBuffer` (the budget alone) and
  `DiagonalBuffer` (no bound); CHA.6d's anchor (`tools/helmholtz/tasks/group-a-anchor.sh`, `group-a-kathleen.sh`,
  `group-a-tables.py`) and `device-path.md` §18's line. Report `tetraleaf-validate/results/helmholtz-group-a.md`, record
  `docs/helmholtz/tasks/group-a.md`.
- **Findings:**
  - CHA.6c every output bit for bit `main`'s: the harness A/B 15/15 lines on NEON (the M6) and AVX-512 (Kathleen job
    693610); the capacity formula the old two's over a grid.
  - The anchor (today against CHR.2's baseline `f4a2c71`, five runs a side): every row of one strategy within the anchor's
    range on locust (host, CUDA) and Kathleen (normal and aligned), errors equal, no row slower beyond the spread; CUDA's
    PlaneWave default (CH7.5e) −18 to −21 % at p = 8.
  - B42: CUDA f64 p = 8 (Dense) 53.4–60.4 ms today, 54.9–58.3 ms at the anchor; the doubling against §18's 25.79 ms is
    Phase 5 T6 (#83): 22.8 ms at its parent, 55.0–58.9 ms at it, "other" 0.03 → 34.7 ms (the charges' forward and the
    output's backward through `Redistribution`, on one rank too). The host pays it as well (29–53 ms of "other").
- **Checks:** the M6: fmt, Clippy (default, examples, workspace, `rustfft`, `cpu,metal`), the CUDA check, docs, `cargo test`
  and `--workspace` at opt-level 1, the MPI list at 2 and 4 ranks, `helmholtz_m2l` with `rustfft` at 1 and 2,
  `helmholtz_device` on the CPU runtime; Kathleen: the A/B; the scripts' `shellcheck` and selftest.
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the plan's 1–10: RCR on the budget alone; the diagonal
  form's budget unbounded; Laplace's slot steps out; the anchor's parts (CHR.2's command plus CUDA Dense); Kathleen normal
  and aligned; the bisect as the two-point check of #83; the locust gate by runnable threads; the env guard's first chain kept;
  the byte reports by the code; CHA.6e for the device's slot step.
- **Self-review** (a subagent): no blocking finding; fixed: the anchor script's environment guard (`TETRALEAF_GH200_ENV`,
  the repo root, exit on failure), the gate's and RUSTFLAGS' notes, a debug assertion that the diagonal map starts empty,
  the plan's names; CHA.6e added.
- **Deviations:** the first locust chain ran side A's `run.sh` under its own `env.sh` (same toolchain and environment;
  decision 8); the CHA.6c byte reports equal by the code, no harness column (decision 9).
- **Laplace:** no library code touched (CHA.6c is `helmholtz/` only); the anchor is Laplace's record against `f4a2c71`.
- **Coordination:** locust held 00:42–01:13 (slot ledger; the locust lane had nothing queued), Kathleen one `singlenode`
  job beside the Kathleen lane's.
- **Follow-ups:** CHA.22 (the redistribution's cost on one rank, the evaluation's "other"); CHA.6e (the Helmholtz device's
  slot step on the `SlotMap`); both off the lanes.

## 2026-12-18: Group C (CH4.7b2c, CH4.7b2d2, CHA.13a, CHA.7d5, CH4.3f, CH4.7b2b, CH4.7c)
- **Done** (`/next-task group-c`, the Kathleen lane; the merged groups of 2026-12-17): `PlaneWaveM2l::build`'s `counted`
  quadratures and the operator's quadrature cache (CH4.7b2c); the build without a far field at depth ≤ 1
  (`far_steps_everywhere` the trusted path; CH4.7b2d2); `DiagonalShape::sources`, `PLANE_WAVE_SOURCE_SHARE` and the opt-in
  `rank_wave_sources` (`--wave-sources ranks`; CH4.3f); `HelmholtzCosts::diagonal_cache` and `LevelWork::v_boxes`, NEON's
  refit (CHA.7d5); `planned_builds`, `FormChoice::BuildDecided`, `Matrices`, `Machine` (the default) and
  `default_form_choice` per class (CH4.7b2b); scripts `tools/helmholtz/tasks/group-c-runs.sh`, `group-c-tables.py`,
  `group-c-locust.sh`. Report `tetraleaf-validate/results/helmholtz-group-c.md`, record `docs/helmholtz/tasks/group-c.md`.
- **Findings:**
  - Kathleen's drift within a launch is NUMA placement: a later build's pages 85–94 % on node 0 at 1 × 40 (1.20–1.23×);
    none at a rank per socket.
  - At many ranks per node each rank converts its ghosts' waves (W3 at kD = 500's level 4 at 40 × 1: 672 sources for 104
    targets), and at p_w ≥ 41 a source costs 1.4–2.9× more; priced per source by the opt-in: 23.76 → 6.59 s.
  - Measured apart the diagonal pair has no step at q ≥ 90; RCR grows past q³ from p ≈ 50 (x86, NEON): the cut model's step
    stands for it.
  - The counted quadrature halves the waves' tables part on CH4.5's large cases; the depth-1 flagged trees build in
    0.914–0.927 of `main`'s (the skipped exchange's MPI connection moves to the evaluator).
  - `Build` and `BuildDecided` fail the adoption rule; `Matrices` passes on AVX-512 (0.636), AVX2 (0.574) and NEON
    (0.699): the default. Six of CH9.1c's nine flagged runs now below FMM3D's call.
  - NEON's time rule underprices the waves at iprec 3 (W3 at kD = 500, 10⁻⁸ level 4: 0.36 s modelled, 7.67 s measured at
    72 × 1).
  - NEON's 128 points per leaf: 5–18 % faster evaluations, 1.3–1.8× slower builds on W1, W2 at kD = 250–1000.
- **Checks:** see the PR (the M6: Clippy of tables, exec, validate; the tables' tests and `print_the_hashes`; exec's
  `tests/helmholtz` and the six Helmholtz executables at one rank, `helmholtz_fmm` and `helmholtz_m2l` at 2 and 4 ranks;
  validate's tests. Kathleen: `check.sbatch root strict` and `mpi.sbatch 1 2 4 8` on the final commit).
- **Decisions:** 1–12 of the record, taken as recommended under the standing rule (2026-12-17); none to the user.
- **Self-review** (a subagent): blocking: the source price made the default's choices depend on the partition (constraints 2
  and 9): made an opt-in; the record of §8 and the calibrations; fixed: the tests of the direct sum at depth ≤ 1, a stored
  level's count, `Machine`'s resolution, the names' refusals, stale decisions.
- **Deviations:** CH4.3f's "or read from the rank's share" holds for the opt-in only; `Matrices` added as a candidate after
  `Build`'s first AVX-512 rounds; the x86 and NEON campaigns rerun on the final binary (the pricing's overhead on unmoved
  trees, the source price's removal); AVX2's large cases rerun with five more rounds once; A11 not adopted.
- **Laplace:** not touched.
- **Coordination:** locust from 02:47 to 03:25 (after fmm-lane-locust's correctness hold); Kathleen beside the Mac lane's D9.
- **Follow-ups:** CH4.3g (first touch), CH4.7d (NEON's waves at iprec 3), CH4.7e (NEON's leaf size), CH8.10 (the waves'
  tables per node), all off the list.

## 2026-12-18: Group H (CHA.4, CHA.8b) A test-support crate; the large files split
- **Done** (`/next-task group-h`, the Mac lane): CHA.4 (`tetraleaf-test-support`: `SplitMix64`, `points::{cube, plummer}`,
  `relative_l2`, no dependencies; validate re-exporting; the copies replaced where their draws stay; the device examples'
  helpers in `tetraleaf_validate::device_examples`; `tests/ranks_common/`) and CHA.8's rest as CHA.8b (`mpi_exec` and
  `mpi_regressions` as directories of modules, `mpi_exec`'s counters in one `Tally`; `fmm.rs`' options and reports,
  `translate.rs`, `implementation.rs`, `device.rs` into submodules, `DeviceOperator::new` a host and a device phase;
  `check_shipped`; `default_builder` without `NodeTables::PerRank`). CHA.8 keeps groups B's and E's parts. Record
  `docs/helmholtz/tasks/group-h.md`, report `tetraleaf-validate/results/helmholtz-group-h.md`.
- **Findings:**
  - Moves only, by `tools/helmholtz/tasks/group-h-check.py` (every item of the old file once in the new ones, impl members one
    by one): the differences are rustfmt reflows, `self#` → `super#` doc links, inherent impls in several blocks, and the
    stated changes (`Tally`, `new`'s phases). `mpi_exec` at one rank prints the same 162 lines as before.
  - CHA.4: 39 of the 61 files with SplitMix64's constant now on the shared generator, every draw bit for bit; 22 keep
    theirs (hashes, xorshift seeds, other maps). No test's expected value changed.
  - Dropping `default_builder`'s `PerRank` pin met five checks that read each rank's tables or budgets (the dense budget's
    division, `helmholtz_node`'s base, the diagonal build times, two table-store checks) on several ranks per node; each
    names `PerRank` now. The 2-thread and one-rank guarantees otherwise run under the per-node default.
  - D9: Kathleen (job 693647) every row within `main`'s spread, errors equal; locust (host and CUDA, the branch with every member) every row within `main`'s spread, errors equal.
- **Checks:** the M6: fmt, Clippy (default, examples, workspace, release, `cpu`, `cpu,metal`, `rustfft`, x86 SIMD), the
  CUDA checks, docs, `cargo test` and `--workspace` at opt-level 1, the MPI list at 2 and 4 ranks, `helmholtz_m2l` with
  `rustfft` at 1 and 2, the device tests and every ignored gate on the CPU runtime, Metal's device gates, `device_ranks` at
  2 ranks, `cargo deny`; Kathleen and locust: D9.
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the plan's 1–10: the crate's name and contents; bench
  keeping validate; replacement only where bit for bit; `ranks_common` in exec's tests; `device_examples`; the executables'
  names kept; the option enums not gpu-gated (U2 open); `device.rs` split without waiting for group B, its hunks kept in
  the root (a trial merge clean); `PerRank` named where a check needs it; the `Tally`'s scope.
- **Self-review** (a subagent): no blocking finding; fixed: the report's duplicated aligned tables, two stale paths, the
  claim that tetraleaf-octree depends on the crate, a leftover doc line.
- **Laplace:** library code moved, not changed (constraint 1); `DeviceOperator::new`'s two phases keep the order of work
  (two pure closures evaluated earlier); outputs bit for bit by the tests, times by D9.
- **Coordination:** `device.rs` keeps every item group B's branch edits, so B's merge of `main` applies its hunks (B's own
  conflict with `main` in `operator_diagonal.rs` is not this group's); Kathleen one `singlenode` job; locust after group C.
- **Follow-ups:** none new; U2 (the option enums without `gpu`) stays a note of CHA.8.

## 2026-12-18: Group B (CHA.8c, CH7.8, CH7.9, CH7.5g) The device's structure, resident expansions and constants
- **Done** (`/next-task group-b`, the locust lane's first merged group): CHA.8's device part as CHA.8c (`device_shared.rs`:
  `Link`, `point_offsets`, `source_kind`, `same_type` for both device operators; `helmholtz/device/` in `mod`, `leaf`,
  `views`, `rcr`, `diagonal`, `exchange`, `matrix`, `plane_wave`); CH7.8's resident expansions (per-level device buffers in
  the evaluator's layout, every `HostData` exchange event mirrored by gathers and scatters, a host mirror only where a host
  level call has work, transfers by `DataKind` with `SentLocals`/`ReceivedLocals` added, `HelmholtzReport::exchange_values`
  the oracle, `HelmholtzDeviceCounters::{build_traffic, evaluation_traffic, host_calls, diagonal_s2f}`,
  `HelmholtzTuning::device_kind_sync`, no source-signature store for the device's diagonal levels); CH7.9's
  `helmholtz::Machine` and CUDA's class (NEON's table); the harness's `--device-kind-sync`, the "Device" table's host calls
  and S → F; `ch9-1-runs.sh`'s `DEVICE_ARGS`, `DEVICE_MEMORY_MS`; `tools/helmholtz/tasks/group-b-runs.sh`, `group-b-tables.py`.
  Report `tetraleaf-validate/results/helmholtz-group-b.md`, record `docs/helmholtz/tasks/group-b.md`.
- **Findings:**
  - Residency: the CUDA evaluation 0.560× `main`'s (27 cases, 0.326–0.916), bit for bit; transfers per evaluation from up to
    14 GB up and 7.7 GB down to MBs (one upload, one download, one sync on one rank); the GPU's peak memory up to +2.4 GB.
  - The one-rank device build (B39) is the point pipeline (routes ≤ 2.0 s, plan ≤ 1.9 s), not the tables (≤ 0.28 s).
  - The device's costs: P2P 2.8 thread-ns per interaction (host 12), M2P and P2L per point about the host's, so the W/X
    crossovers on CUDA 2–20× the host's; the host's own refit reproduces NEON's table. The φ step 10–36 % of a diagonal call.
  - Laplace's device crossovers (CH7.5g) N_W 14–85, N_X 12–31, against the host model's 217–1,780 and 73–855.
  - Three candidates, none faster beyond the noise: CUDA's W/X costs × 5 (0.989× median), Laplace's device crossovers
    (0.945–1.060×), 256 points per leaf (the large W3 0.78–0.91×, the small trees 1.4–1.8× slower).
- **Checks:** the M6: fmt, Clippy (default, `cpu,metal`, workspace crates), the CUDA check, docs with `cpu`, the exec unit and
  non-MPI tests at opt-level 1, `cargo test -p tetraleaf-validate` (and `--features cpu --test device_fmm`), the MPI list at 2
  and 4 ranks (opt-level 1), `helmholtz_device` on the CPU runtime at 1, 2 and 4 ranks; locust: Clippy `cpu,cuda`, `cargo test
  -p tetraleaf-exec --features cuda --release` and `-- --ignored`, `helmholtz_device` on CUDA at 2 and 4 ranks, Laplace's
  device A/B 18 files bit for bit, the Helmholtz device lines `main`'s fingerprints; D9 on CUDA within noise.
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the plan's 1–11: Laplace's `Link` shared; the per-call
  regions removed; the host mirror (a separate one, a recorded deviation); per-level columns; CUDA's own class; the decision
  rule; the three candidates refused by it; B39 to a follow-up; D9 on CUDA alone.
- **Self-review** (a subagent): no blocking finding; fixed: `check_exchanges` (2 and 4 ranks, `Assigned`/`Shared` locals,
  `Shared`/`PerLevel` buffers, the one-rank bits, `device_kind_sync` the same bits), the one-rank minimum asserted to run,
  the launch bound derived, the diagonal host pairs counted as a host call, `expansions`' doc; decision 3's deviation and
  B3's bit-for-bit scope (NEON hosts) recorded.
- **Deviations:** a separate host mirror (the batches' inputs are read-only); B5 adopted no constant; the device's per-unit
  costs refitted with a per-call term (the small calls carry the launch).
- **Laplace:** `device.rs`'s moves and two new `DataKind`s (Laplace never moves them): bit for bit, D9 within noise on CUDA;
  its host path untouched.
- **Coordination:** locust held 01:17–02:43 (correctness) and 03:26–05:25 (the campaign); handed to group C at 02:43 and
  back after it (slot ledger); group H next.
- **Follow-ups:** CH7.9a (the device's leaf size by N), CH7.10 (the one-rank device build's pipeline); both off the lanes.

## 2026-12-18: Group B fix: the machine class with every kind on the host fallback
- **Done** (the locust lane, asked by the coordinating session `fmm-8a` before CHA.19): `HelmholtzFmmBuilder::machine_backend`
  (the class-chosen constants, the points per leaf included, are the device's only where a kind runs on the device; with
  every kind on the host fallback the host's), the hidden oracle setting `HelmholtzTuning::machine_class_backend` and
  `helmholtz_device`'s `host_reference` for the device-against-host comparisons, a unit test. Record:
  `docs/helmholtz/tasks/group-b.md`, "Fix after the merge".
- **Findings:** CH7.9's CUDA class (NEON's table) made a CUDA build with every kind on the host fallback choose other M2L
  forms than the host FMM on an x86 host, so `helmholtz_device`'s `check_host_bits` failed on dps31 since #413 (found by
  `fmm-solo-cha-6e`); locust (NEON) and CI (the CPU runtime, the host's class) could not see it.
- **Checks:** see the PR (dps31: `helmholtz_device` with `cuda` at 1, 2 and 4 ranks; the M6: fmt, Clippy with `cuda`, the
  unit test).
- **Decisions:** the full fallback's class in the library (the crate's rule holds as stated), the partial placements'
  references by the oracle setting (recommended; standing rule, 2026-12-17).
- **Laplace:** not touched.
- **Follow-ups:** none; CHA.19 moves `helmholtz_device`'s device runs to CUDA and makes this check `/verify`'s.

## 2026-12-18: CH4.6b The optional FFTW back end of the φ step
- **Done** (`/next-task CH4.6b`, a solo session beside the lanes): `HelmholtzPhiStep::Fftw` behind `tetraleaf-exec`'s
  `fftw = ["rlst/fftw_system"]` (CHR.3's wrapper with it): per level and direction one in-place c2c plan of N_φ points over a
  box's 2p + 1 rings (`rlst::fftw::Planner::new()`: `Rigor::Estimate`, class 0, one thread), run on the 64-byte-aligned window
  of the thread's scratch (copy in, transform, copy back), so the plan never sees the signature buffer's alignment; the
  level's fingerprint holds FFTW's version, the architecture, N_φ, the rings, the precision and both plans'
  `Plan::fingerprint`, agreed as rustfft's (min and max all-reduce). `PhiTransform::plan_fingerprint`, `transform` with the
  rings; `rules::fftw_version`; `fftw` parsed and printed; the harness's `--phi-step fftw` and FFTW's version in its header
  (tetraleaf-validate's pass-through feature `fftw`). The GPL warning in the crate docs, the variant, the builder option,
  `tetraleaf-exec/Cargo.toml` (with docs.rs metadata) and the README. CI: `run-tests-rustfft` → `run-tests-fft` (both
  features, `pkg-config`, FFTW's version printed); `run-licence-check` checks no fftw-sys in the default graph and that
  `cargo deny` with `tetraleaf-exec/fftw` rejects fftw-sys (GPL-2.0-or-later) and nothing else. Record
  `docs/helmholtz/tasks/CH4.6b.md`.
- **Tests:** `phi_tests` per back end the build has (renamed `the_fft_*`): FFTW against the product S → F ≤ 1.7 u and
  F → R ≤ 0.9 u at p ≤ 24 (f64, f32), ≤ 3.6 u and ≤ 1.0 u at p = 41–245 in release (bound 256 u); a box's bits in batches
  of 1, 2, 7, 33 on 1, 2, 4 threads and, new, at every element offset 0–7 of a buffer (f64, f32): bit for bit; the form's
  own rounding (FFTW within the product's 1 u sensitivity: 8.97·10⁻¹⁰ against 8.80·10⁻¹⁰ at the closest, bound 8×). The
  fingerprint test (N_φ, rings, precision, plans, salt). `check_phi_step` per back end in `helmholtz_m2l`: FFTW
  4.17·10⁻¹² (cube) and 2.67·10⁻⁸ (clusters) from the product, errors 1.0000× and 1.0001×; threads, chunks, the one-rank
  FMM at 2 ranks and the salted agreement bit for bit (1 rank 133 s, 2 ranks 145 s at opt-level 1 with both features).
- **Checks** (the M6, Homebrew FFTW 3.3.11 without SIMD codelets; CI's runner has Ubuntu's FFTW with SIMD): `/verify`
  all passed: fmt, Clippy (default, examples, workspace; `tetraleaf-exec` and `tetraleaf-validate` with `fftw`, `rustfft`
  and both), docs (also with both features, `-D warnings`), `cargo check --workspace --all-targets`, `cargo test` and
  `--workspace` at opt-level 1 (650 s, 665 s on the shared M6), the MPI list at 2 and 4 ranks (every executable passed),
  `helmholtz_m2l` with `rustfft,fftw` at 1 and 2 ranks, the ignored large-p φ tests in release; `cargo deny` (default
  passes; with the feature one rejection, fftw-sys); `cargo tree -i fftw-sys` (no match). No machine runs.
- **Self-review** (a subagent): no blocking finding; fixed: planning errors give `None` (fingerprint 0, so the agreement
  puts the level on the product) instead of a panic before the collective; the offset test slides the scratch too; the
  window's panic text; the harness's header names each back end only where it runs; stale docs naming rustfft alone.
  Residual, recorded: RLST exposes FFTW's double-precision version only (no `fftwf_version`, no `fftw_cc`), so two FFTW
  builds of one version with other compiler options share the version part of a fingerprint; the plans' own fingerprints
  (FFTW's algorithm descriptions) still differ where the codelets do. A note for RLST (the user maintains it), not a task.
  The aligned window needs a 16-byte-aligned scratch allocation (every system allocator of the machines; a custom global
  allocator that gives less makes the FFTW step panic with that message).
- **Decisions:** taken as recommended (standing rule, 2026-12-17): the all-gather as CH4.6a1's min and max all-reduce; one
  CI job for both back ends; the negative cargo-deny step in `run-licence-check`; the aligned per-thread copy; the harness's
  `--phi-step fftw` here.
- **Laplace:** not touched (no Laplace path; the product's Helmholtz path unchanged; the default graph without fftw-sys).
- **Follow-ups:** none. FFTW's times against the product and rustfft are not taken (D7: the product the default, an FFT
  saves 1–2 % of a run; S9 timed FFTW per box on all three machines).

## 2026-12-18: CHA.6e The Helmholtz device's slot step on the `SlotMap`
- Done: the device's diagonal level call (`helmholtz/device/diagonal.rs`, built at attach) numbers its slots with
  `take_slots` on one `SlotMap` of `HelmholtzDevice`, reserved once in `upload_translations` for the largest level; the
  two vectors per call (`slot_of`, `slots`) are gone, kept as the unit test's oracle. `SlotMap` (and the `buffers`
  module) visible in `crate::helmholtz`. A solo session off the lanes (group A's follow-up). Record
  `docs/helmholtz/tasks/CHA.6e.md`.
- Tests: `take_slots_is_the_old_slot_step` (the old builder, one map over growing and shrinking levels, its capacity
  unchanged after the reserve). The Helmholtz device A/B against `main` (`cha-5d-ab.py`, CHA.6b's 8 lines): the M6's CPU
  runtime and dps31's CUDA, 0 differ (lines 1–4 on the diagonal form: 24–144 diagonal launches). `helmholtz_device` on
  the CPU runtime at 1, 2 and 4 ranks.
- Checks: fmt, Clippy (default, examples, workspace, tetraleaf-exec `cpu,metal`; `cpu,cuda` on dps31), the CUDA check,
  docs (and `--features cpu`), `cargo test --workspace` at opt-level 1 (the M6); the MPI list at 2 and 4 ranks; the PR
  names each result. dps31's CUDA `helmholtz_device` fails since group B (#413), on `main` as on the branch, passing at
  311ebdae: reported to the locust lane, fixed in #417 (838ca7f8, the machine class follows where the kinds run);
  `helmholtz_device` on dps31's CUDA after merging it: passed at 1, 2 and 4 ranks (234, 528, 384 s).
- Decisions: the map on the device operator, reserved at attach; CHA.6b's A/B lines reused (both recommended; standing
  rule, 2026-12-17).
- Laplace: not touched (the Helmholtz device path only).
- Follow-ups: none (the CUDA `helmholtz_device` failure fixed in #417).


## 2026-12-18: Group I (CHA.9, CHA.10) Documentation of what is; housekeeping
- **Done** (`/next-task group-i`, the Mac lane): CHA.9 (public rustdoc without narration; the crate CLAUDE.md files cut
  to their rules, each at most 40 kB; `workspace-structure.md` as built; the descriptions and exec's `lib.rs` naming both
  families and the two FMMs' shapes; M10, M17/M31, M34, M37; exec's private `precision` module) and CHA.10 (208 task
  scripts in `tools/helmholtz/tasks/`, 24 finished sweeps in `tools/scaling/records.sh`; tetraleaf-octree on the workspace
  with itertools 0.16, its dead feature, module, files and library generator gone; `Plan::from_key_types` removed; the
  kernels' shared helpers; `ComplexDegrees`' default the builder's, `D11_C_LEAF`, `log_line!`, `boxes_reference`; CI's
  composite package action, timeouts, the list guard and the job `run-repo-checks`). Record
  `docs/helmholtz/tasks/group-i.md`, report `tetraleaf-validate/results/helmholtz-group-i.md`.
- **Findings:** exec's public `///` narration 188 → 63 lines (the rest private, tests or a plain "before"); exec's
  CLAUDE.md 59.1 → 38.6 kB, kernels' 46.7 → 14.8, plan's 44.8 → 20.2 (a line of 10,358 characters gone); 19 MPI test
  executables were in no list (now each named one-rank with its reason, checked by CI); `main`'s weekly dependency check
  failed on octree's itertools 0.15 (fixed by the move to the workspace); the device graph holds MPL-2.0, Zlib, BSL-1.0,
  CDLA and LLVM-exception crates, no GPL; three plans named tools never written (exempted by name in the path check).
- **Checks:** the M6: fmt, Clippy (default, examples, workspace, octree `strict`, `rustfft`, `fftw,rustfft`, `cpu`,
  `cpu,metal`, x86 SIMD), the CUDA checks, docs, `cargo deny`, `repo-checks.py`; at opt-level 1 CI's tests, the doctests,
  `--workspace` and the MPI list at 2 and 4 ranks; kernels on the CPU runtime and Metal; `helmholtz_device` and the device
  operator tests on the CPU runtime after group B's merge; by hand on the branch `run-dependency-checks` and
  `run-examples`. D9: Kathleen (job 693675, AVX-512) and locust (host and CUDA) every row within `main`'s spread, errors
  equal. Self-review (a subagent): B1, B2, N1–N5 fixed.
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the plan's 1–19; the decision table's row "Group I".
- **Laplace:** code touched in octree, plan, kernels and `device.rs`'s cast; outputs bit for bit by the tests (errors
  equal in D9); times within D9 on Kathleen and locust.
- **Follow-ups:** CHA.9b (module docs, off the lanes); CH7.7's Also (a sealed precision trait).

## 2026-12-18: CHA.22 The redistribution on one rank and the evaluation's "other"
- **Done** (`/next-task CHA.22`, a solo session off the lanes): `Redistribution::forward_into` and `backward_into`
  (tetraleaf-plan) measured by part (copy, pack, exchange, unpack; doc-hidden `_timed` variants, `RedistributionTimes`,
  `examples/redistribution_cost.rs`, `tools/helmholtz/tasks/cha-22-parts.sh`) at 1, 2 and 40 ranks; a rank that
  `stays_local` (one rank, the items on their owners) shares no route and moves the values in one pass between the caller's
  slices (a gather by origin forward, by received slot backward, chunks of 1–4 values moved as arrays); values already in
  send order are sent from the caller's slice; `with_full_paths` (doc-hidden) keeps every part, the oracle. tetraleaf-exec
  unchanged. Record `docs/helmholtz/tasks/CHA.22.md`, report `tetraleaf-validate/results/helmholtz-cha-22.md`.
- **Findings:**
  - On one rank the full path spent forward 9 ms (Kathleen; 8–9 on locust) and backward 34–35 ms (17–21 on locust) at
    N = 10⁶, mostly the in-place cycles (6 and 23 ms) and two copies; the one pass reads 6.3 and 10.5–15.4 ms (Kathleen),
    3.1–3.3 and 4.5–5.1 ms (locust).
  - The plan's scatter by slot (8.4 ms) and a gather of slices (8.7–9.0 ms) lost to the cycles (6.1 ms): a slice copy of
    runtime length is a `memcpy` call per item; arrays of widths 1–4 fixed it.
  - D9: every Laplace row faster with equal errors: Kathleen host 10.7–19.7 % (normal and aligned), locust host 29.6–43.1 %,
    CUDA 35.9–64.4 %; CUDA f64 p = 8 `Dense` 54.5–59.3 → 30.4–30.5 ms against §18's 25.79 ms, "other" 32.1 → 7.1 ms. The
    charge load reads 0.07–0.20 ms more.
  - Ranks that exchange keep every part: 2 ranks of a random share spend 25 of backward's 31 ms in the two reorders
    (CHA.22a).
- **Checks:** the M6: fmt, Clippy (workspace), docs, `cargo test --workspace` at opt-level 1, the MPI list at 2 and 4
  ranks, `mpi_regressions` at 1, 2, 4 (after the merge of `main` too), `mpi_exec` at 8, the ignored `multi_rank` at 1, 2,
  4, 8 (release), `repo-checks.py`; Kathleen jobs 693677, 693688, 693690; locust (13:43–14:08).
- **Decisions:** 1–6 of the record, taken as recommended (standing rule, 2026-12-17); 5 (the gather by origin and the
  array moves) the measured option against the plan's scatter.
- **Self-review** (a subagent): nothing blocking; the borrow paths now reached with data (sorted ranges, checked by
  instrumenting once: 1,201 and 949 borrows at 4 ranks), "some rank of the share not local" asserted, stale docs fixed.
- **Laplace:** `redistribute.rs` on its path (constraint 1): outputs bit for bit (a reorder computes nothing; `check_paths`
  against the full path, exec's tests unchanged), times faster on every row of D9 on Kathleen and locust.
- **Coordination:** Kathleen `singlenode` beside the lanes' jobs (fmm-lane-kathleen asked first); locust after group I
  (13:43–14:08), handed to fmm-lane-locust.
- **Follow-ups:** CHA.22a (the multi-rank pack and unpack out of place), off the lanes.

## 2026-12-18: CHA.19 The CubeCL CPU runtime removed
- **Done** (`/next-task CHA.19`, the locust lane after group B): the feature `cpu` (kernels, exec, validate, bench, four
  spikes), `BackendKind::Cpu`, `Backend::Cpu`, `BackendKind::is_gpu`, every `Cpu` layout (P2P's vector kernels, the leaf
  operators', the GEMM's, rotation's, the plane waves' with their comptime flag), the CPU units cap, the tuner's CPU
  candidates, CH7.5f's `fma_may_split` bounds, the harnesses' CPU modes, CI's CPU-runtime runs; CONVENTIONS §3.13's column
  and `fma` exception; `/verify`'s device check (dps31 CUDA, the M6 Metal); `cha-6a-bits` with `metal`;
  `Case::machine_class_backend`. Report `tetraleaf-validate/results/helmholtz-cha-19.md`, record
  `docs/helmholtz/tasks/CHA.19.md`.
- **Findings:**
  - Every CPU-runtime kernel test had a CUDA registration already (121 → 0 CPU, 123 → 122 CUDA, 66 → 65 Metal: the units
    cap's test gone); two CPU sweeps, the movement refusals and the diagonal GEMM's unit test moved to CUDA.
  - `mpi_exec`'s device repeats, its device errors and tuning on several ranks, `reusable_outputs`' device passes and
    validate's device smoke moved to CUDA, by hand.
  - CUDA's first run of tests that had only ever run on the CPU runtime found three: the p = 20 sweep's cubes exceed the
    A4000's shared memory (skipped and named), `mpi_exec`'s dipole check compared CUDA's PlaneWave with the host's Dense (the
    strategy now named), validate's Helmholtz smoke compared CUDA's machine class with x86's (the class named).
  - On the way, group B's regression on x86 CUDA (`helmholtz_device`), fixed first in #417.
  - The `tracel-llvm` bundle stays in CUDA builds (NVPTX is LLVM's); `cubecl-cpu` stays in `Cargo.lock`, built nowhere.
- **Checks:** see the PR (the M6: fmt, Clippy workspace and with `metal` and `cuda`, docs, Metal's kernel and exec device
  tests, the Metal A/B; dps31: the kernels' CUDA suite with the ignored, exec with CUDA, `mpi_exec` and `helmholtz_device`
  at 1, 2, 4 ranks, validate's smoke, `cargo test --workspace` at opt-level 1, the MPI list at 2 and 4, the CUDA A/B).
- **Decisions:** the record's 1–14, taken as recommended (standing rule, 2026-12-17); among them CI without device
  execution (the line's sign-off), the CONVENTIONS text, L16 to CHA.19a.
- **Self-review** (a subagent): no blocking finding; fixed: the tracel cache kept in CI, `/verify`'s CUDA MPI command at
  opt-level 1, stale docs, P2P's doubled braces, an assertion kept; recorded: the A/B's plane-wave scope, four unused
  parameters kept on public signatures, `static_strategy`'s f64 rule without a backend.
- **Deviations:** the bundle out of every build but CUDA's (decision 13); L16 to CHA.19a (decision 8).
- **Laplace:** device code loses its CPU arms only; outputs bit for bit on Metal (9 files) and CUDA (18 files), again after
  merging group I; D9 on locust (host and CUDA, `main` f3d9ad0e against the branch, ten runs): every row within `main`'s
  spread, errors equal.
- **Coordination:** #417, CHA.6e (#415), CH4.6b (#416) and group I (#414) merged into the branch; dps31 for every
  correctness run; locust held 14:09–14:35 for D9 (after CHA.22, before group D's fit).
- **Follow-ups:** CHA.19a (the plane-wave modules' shared half), off the lanes.

## 2026-12-18: Group F (CHA.12, CH4.0f, CH4.2d, CH4.9c) tetraleaf-simd: one entry-point set, rows, the diagonal form's and Laplace's leaf kernels
- **Done** (`/next-task group-f`, the Mac lane): CHA.12 (the eleven entry-point macros once, `arch/entries.rs`; every entry point
  `main`'s instruction for instruction, `tools/entry_points.py`), CH4.0f (`MatrixKernel::accumulate_rows`, `Execution::row_blocks`,
  `BatchedRows`), CH4.2d (`DiagonalKernel`: the conversions' product on the ISAs; tetraleaf-tables on tetraleaf-simd), CH4.9c
  (`LeafKernel`: Laplace's P2M and L2P over a leaf's points as lanes, under `P2pChoice`). Record `docs/helmholtz/tasks/group-f.md`,
  report `tetraleaf-validate/results/helmholtz-group-f.md`.
- **Findings:**
  - The row split is bit for bit but neutral (Kathleen 1 × 40, locust 1 × 72; finer slices too): `Off` the default. Auto's two
    AVX-512 misses at 10⁻³ (2.12×, 1.27× the per-level best) are its term's choice of Batched on a 64-box level (CH4.0m).
  - The diagonal form's product kernel cuts the conversions on AVX-512 (S → F 0.50–0.93×, F → R 0.53–0.90×), less on NEON; the pair
    kernel loses to the scalar loop on short runs (0.84–1.21×), so the level call keeps the loop.
  - Laplace's P2M 3–4× faster on AVX-512 (0.25–0.38×), 0.73–0.90× on NEON; L2P, the reference's bits per lane, 0.82–0.87× on NEON
    but 1.01–1.07× on AVX-512 (CH4.9d); the evaluation 0.88–0.99× (Kathleen), 0.97–1.01× (locust).
  - CI caught the scaling smoke's bit-for-bit check of the reference against the scalar ISA (the P2M sums): now to rounding.
- **Checks:** the M6: fmt, Clippy (crates, x86_64 cross for simd), docs, `cargo deny`, `repo-checks.py`, the entry-point diffs,
  simd's tests in debug and release, tables' and exec's diagonal and leaf tests, the Helmholtz FMM executables at one rank
  (opt-level 1), CI's set and `--workspace` at opt-level 1, the C3.2, C3.3 and dipole gates in release; CI on #421 (x86_64 and
  arm64 simd, MPI at 2 and 4 ranks). D9: Kathleen host every row faster (−0.9 to −20.6 %), locust host within the spread or
  faster, CUDA within it but one row (+0.50 ms, spread 0.17; equal kinds-timed evaluation; its repeat not run). Self-review (a
  subagent): its two coverage points and the smoke's margin fixed.
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the plan's 1–12; the decision table's row "Group F".
- **Laplace:** tetraleaf-simd's existing entry points unchanged; new bits in Laplace's P2M on every `P2pChoice` but `Reference`
  (within the contract, the same on every ISA), L2P and `Reference` bit for bit `main`'s; times by D9 above.
- **Follow-ups:** CH4.0m (Auto's Batched term on AVX-512), CH4.9d (L2P's lanes on AVX-512), both off the list.

## 2026-12-18: CH7.7 Helmholtz on the device in f32 and on Metal
- **Done** (`/next-task CH7.7`, the locust lane's last task): the Helmholtz family in f32, host and device. The accuracy
  harness in f32 (`Case::precision`, `--precision`; `helmholtz_accuracy --backend`); RCR's f32 range checked before the
  build (`range::check_for`, `Width`); f32's floor `F32_MIN_TOLERANCE` = 10⁻⁴ (`HelmholtzFmmError::F32Tolerance`); the
  Helmholtz kernels in f32 (their f64 scalar arguments now the working type, rounded once on the host,
  `DeviceFloat::round_from`; the leaf kernels' f32 thresholds); the device operator generic over `DeviceScalar`, f32 on
  CUDA and Metal, f64 on Metal `PrecisionUnsupported` (`DevicePrecision` removed); CONVENTIONS §3.15 "Range (f32)",
  `CONVENTION_VERSION` 6, the fixtures regenerated (headers only). Record `docs/helmholtz/tasks/CH7.7.md`, report
  `tetraleaf-validate/results/helmholtz-ch7-7.md`.
- **Findings:**
  - The host f32 FMM, never run before, meets ε at 10⁻³ and 10⁻⁴ on real k (kD 10–500), complex k, Yukawa and the
    constant density; at 10⁻⁵ the constant density under complex k misses (∇φ 1.43·10⁻⁵), at 10⁻⁶ Yukawa at κD = 30
    returned NaN (degrees 19–20 at s < 1), which the range check now refuses.
  - The f32 M2L tables overflow from q = 18 at s < 1 (CH2.3b's probe, exactly), 32 at k̂₂ = 3 + 0.5i; M2M's and L2L's
    f32 limit is f64's. The P2P phase bound and M9's underflow need no refusal (measured; argued in the report).
  - The diagonal form in f32 is within 1.007× Rotation's, a named `PlaneWave` within 1.063×.
  - Metal refused every Helmholtz kernel's MSL (`double` from the f64 scalar arguments); fixed, the device f32 FMM on
    Metal is within 1.02× the host f32 FMM's errors, at 1, 2 and 4 ranks.
- **Checks:** see the PR (the M6: fmt, Clippy with every feature set, the crates' tests at opt-level 1, `helmholtz_fmm`
  and `helmholtz_device` at 2 and 4 ranks, Metal's `helmholtz_device` at 1, 2 and 4, the fixtures' generators and
  checks, `check_3_15.py`, `crosscheck_scipy.py`, `repo-checks.py`; dps31: the CUDA kernels' suite, exec with `cuda` and
  its ignored gates, `helmholtz_device` at 1, 2, 4, validate's `device_fmm`). `mpi_exec` with `cuda` fails on a Laplace
  debug assertion (`device/calls.rs:331`) that `main` at dae85a58 fails identically: pre-existing, reported.
- **Decisions:** the record's 1–15, taken as recommended (standing rule, 2026-12-17); among them the floor 10⁻⁴, the
  version bump, the kernels' f32 checks against f64, the precision module kept (C17).
- **Laplace:** untouched: `DeviceFloat` gains `LaunchArg<RuntimeArg = Self>`, `round_from` and `widen`, which Laplace's
  kernels do not call; no Laplace kernel, path or output changes (the crates' Laplace tests unchanged and passing).
- **Follow-ups:** none.

## 2026-12-18: CHA.19 fix: Laplace's device debug assertions under several vectors
- **Done**: three debug assertions of Laplace's device operator (`tetraleaf-exec/src/device/calls.rs` M2M, L2L, M2L;
  `device/build.rs` the mirrors' offsets) corrected; `mpi_exec --features cuda` failed on `main` since #419 (bisected on
  dps31), found by CH7.7's device check. Record `docs/helmholtz/tasks/CHA.19.md`, "Fix after the merge".
- **Checks:** Clippy with `cuda`; dps31: `mpi_exec` with `cuda` at opt-level 1 at 1, 2 and 4 ranks.
- **Laplace:** release code unchanged (debug assertions only): bit for bit, no D9.

## 2026-12-18: Group D (CH2.3h, CH2.3g, CH2.1d3d, CH2.1d3c3, CHA.7d4) Yukawa on the host
- **Done** (`/next-task group-d`, the Kathleen lane; the merged groups of 2026-12-17): `PotentialDegrees` and
  `DegreeRule::for_outputs`, the default without gradients the plateau and complex k's term `CH2_3H_COMPLEX` (CH2.3h, A23);
  `pruned_levels_by_spacing` and `HelmholtzTuning::pruning_spacing`, on by default, M2P skipped by its sources' level (CH2.3g);
  the tables' halved Yukawa layout (`PlaneWaveM2l::build`'s `halved`, `NodeBlock::full`), `HelmholtzTuning::wave_halving` on the
  host by default, priced at the full count (CH2.1d3d); `YukawaVPrice::Predicted` (`near::predicted_v_shapes`, a probe operator,
  one plan), an opt-in (CH2.1d3c3); `YUKAWA_COSTS_*` per class and `helmholtz_costs_for`, Yukawa's Rotation pair 800 + 4.29 q³
  (CHA.7d4, B23); the harness's rule names, `--pruning-spacing`, `--wave-halving`, `--yukawa-v predicted`; `helmholtz_accuracy`
  now applies every shared flag; scripts `tools/helmholtz/tasks/group-d-runs.sh`, `group-d-campaign.sh`, `group-d-tables.py`,
  `group-d-fit.py`. Report `tetraleaf-validate/results/helmholtz-group-d.md`, record `docs/helmholtz/tasks/group-d.md`.
- **Findings:**
  - Without gradients the terms are not needed: φ ≤ 0.191 ε, worst box ≤ 16.4 ε on CH2.3d2's worst trees, CH2.1b's cases,
    CH5.4b2's ends and CH5.1b's grid on AVX-512, AVX2 and NEON; the evaluation 0.867× on W1, W3 at 10⁶.
  - Complex k's term without the ramp (A23): ∇φ ≤ 0.751 ε, worst box ≤ 62 ε on the ends and the grid, every class.
  - The spacing clause: within ε on CH2.3c's 1,128 cases; the evaluation 0.797× (W3 at κD = 1000, 10⁻⁸: 0.339×). W1 at 2 points
    per leaf, κD = 1000, constant density misses (∇φ 1.26 ε, box 597 ε) with or without pruning: CH2.3i.
  - The halved waves err as the full waves to three digits; priced at the halved count Auto moved levels to waves that ran
    slower (1.037×), so the rules price the full count; then 0.955–0.988× build plus one evaluation where waves run.
  - `Predicted` is `Chosen`'s plan in one build (bit for bit on the checks), but its 2.0–4.1 % evaluation gain is spent on the
    probe (build 1.5–2.2 %): 0.995–1.003× `Before`.
  - Yukawa's own cost model held out 0.068 against the complex path's 0.746 (x86), 0.098 against 1.378 (NEON); AVX2's P2P
    0.010 against 0.263. NEON's fit leaves out the waves' rows and offers only the model's hinges (decision 11).
  - `helmholtz_accuracy` dropped `--pruning-spacing`, `--wave-halving` and `--wave-sources` (parsed, never applied): the first
    campaign (Kathleen 693670, 693673, 693674, locust's first stream) discarded and rerun.
- **Checks:** see the PR (the M6: fmt, Clippy of tables, exec, validate, rustdoc `-D warnings`, the tables' and exec's unit
  tests, validate's tests, the six Helmholtz MPI executables at 1, 2 and 4 ranks, `print_the_hashes`; Kathleen:
  `check.sbatch root strict`, `mpi.sbatch 1 2 4 8`, exec with `--features cpu` before CHA.19; dps31: exec's CUDA suite with the
  ignored, `helmholtz_device` at 1, 2, 4 ranks; `mpi_exec` with `cuda` failed on `device/calls.rs:331` as on `main`, CH7.7's, fixed by #423 merged here).
- **Decisions:** D-1 to D-6 and 1–11 of the record, taken as recommended under the standing rule (2026-12-17); the user's
  instructions relayed by fmm-8a (decisions 6, 7) recorded; none to the user.
- **Deviations:** D-3 read on the clause's own misses (decision 9); D-4's reading fixed after 693680's first runs and before the
  final ones (decision 8); the field-norm candidate of D-1 not run (the plateau passed); the fit set has no waves or W/X pair
  (those terms the complex path's and Yukawa's W/X costs).
- **Laplace:** not touched (tetraleaf-tables' change is in `helmholtz::plane_wave`; exec's in `helmholtz`, `cost/helmholtz.rs`).
- **Coordination:** Kathleen in `small` jobs beside CH9.1d's `singlenode` chain; locust 06:45–13:12, then queued for the NEON fit.
- **Follow-ups:** CH2.3i (Yukawa's degrees on sparse trees), off the list.

## 2026-12-18: Group E (CHA.8's C22, CH2.3e, CH8.6c) the exchanges split, the pruned levels' zeros left out of the exchanges
- **Done** (`/next-task group-e`, the Kathleen lane's last group):
  - `tetraleaf-plan/src/exchange.rs` (2,875 lines) into `src/exchange/{flight,source,level,multipole,reduction,local,top}.rs`,
    re-exported at the same paths. Moves only: `tools/helmholtz/tasks/group-h-check.py moves` finds 176 items; two
    signatures were re-wrapped and the doc links point to the parent module.
  - `LevelExchange::new` takes `Sends` (`Computed` or `Assigned`) and checks a buffer against the level's window;
    `LocalLevel` is removed (review C22).
  - `ExchangeOptions::zero_levels`, `ReductionExchange::with_zero_levels` and `LocalExchange::with_zero_levels`: no ghost,
    no call and no need of R on a zero level, agreed at build (CH2.3e). The Helmholtz FMM passes its pruned levels;
    `HelmholtzTuning::exchange_zeros` (doc-hidden) brings back the old exchanges.
  - The harness: `--exchange-zeros` and the table Pruning's "values sent". Scripts `tools/helmholtz/tasks/group-e-runs.sh`
    and `group-e-tables.py`.
  - CH8.6c closed unbuilt (E-1).
  - Report `tetraleaf-validate/results/helmholtz-group-e.md`, record `docs/helmholtz/tasks/group-e.md`.
- **Findings:**
  - The zero levels change no bit: one checksum per κD over 1 × 40, 40, 80 and 160 ranks, old and new.
  - They save little time: 0.972–1.004× at 40 and 160 ranks (W3 at 10⁶, κD = 100, 300, 1000, 10⁻⁶; three launches a
    side; one case rerun by the plan's rule).
  - As values moved, the zeros were 0.3–2.6 % at κD = 100 and 300, against CH2.3c's 8–33 % of the multipoles read.
  - At κD = 1000 every level is pruned (group D's spacing clause), and 5.2–5.6 M values per evaluation no longer move:
    0.979–0.994×.
- **Checks:** see the PR.
  - The M6: fmt; Clippy of plan, exec and validate; plan's unit tests and docs; `mpi_regressions` and `helmholtz_yukawa`
    at 1, 2 and 4 ranks (opt-level 1); `repo-checks.py`.
  - Kathleen: `check.sbatch root strict` (693843) and `mpi.sbatch 1 2 4 8` (693848), every step passed.
  - dps31: CUDA `helmholtz_device` at 1, 2 and 4 ranks, and `mpi_exec` with `cuda` at 2 and 4.
  - D9 on Kathleen (693842) and locust.
- **Decisions:** E-1 to E-7, taken as recommended under the standing rule (2026-12-17); none to the user.
- **Deviations:** `check_pruned_exchanges` runs Yukawa only (complex k reaches the evaluator by the same `shapes.pruned`).
  The device path's pruning case prunes level 0 alone, so no device check meets a zero level that held exchanged boxes.
- **Laplace:** `zero_levels` 0 changes no list, call or bit; the split is moves only; D9 is within the spread on Kathleen
  and locust.
- **Follow-ups:** none.

## 2026-12-19: Group G (CHA.14, CH4.0g, CH4.0k) Laplace's octree and plan build
- **Done** (`/next-task group-g`, the locust lane, moved from the Kathleen lane on 2026-12-18): CHA.14 (the octree's neighbour
  map built on first use, `OnceLock`, after its measurement), CH4.0g (Laplace's trees counted; `FmmBuilder::empty_boxes`, the
  plan built once on the octree's box index, Laplace's default), CH4.0k (the plan's local loops, the routes' leaf lookups and the
  points per leaf on the FMM's pool: `PlanRules::pool`, `Redistribution::with_index_and_pool`; every collective on the calling
  thread). Record `docs/helmholtz/tasks/group-g.md`, report `tetraleaf-validate/results/helmholtz-group-g.md`.
- **Findings:**
  - The map cost 0.57–0.94 of `Octree::new` at 10⁶ on one rank and up to 32 MB per rank at 10⁸ on 80 ranks.
  - A sphere's surface leaves 79–83 % of Laplace's V entries naming an empty box; the rule makes its evaluation 0.62–0.83× and
    its build 0.51–0.60×, the clusters' evaluation unchanged, the cube's plan the rule off's.
  - W1 at kD = 500's build at 1 × 40 / 1 × 72 is 0.18–0.20 of one core (`main` 0.28–0.55); Laplace's bench build 0.28–0.33×.
  - D9's first set read 2–8 % slower evaluations on identical plans: each level's arrays came from a pool thread's buffers
    (another allocator arena, on Kathleen possibly the other socket); joined on the calling thread, the rest of the moving rows
    were code placement (`-align-loops=64` within the spread on both machines).
  - A test's W lists under the rule: the W entries the near rule leaves on surfaces and graded trees name empty boxes only, so six
    scenarios and `fmm_accuracy`'s smoke name the rule off to keep checking W and X.
- **Checks:** see the PR (the M6: fmt, Clippy all targets with and without `cuda`/`metal`, docs, `repo-checks.py`, `cargo deny`,
  the workspace tests at opt-level 1, the MPI list at 1, 2, 4 ranks, Metal's device test; dps31: CUDA `mpi_exec` at 1 and 2
  ranks, `device_cuda`, `device_tune`; Kathleen and locust: the timings and D9).
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the plan's 1–5; the decision table's row "Group G".
- **Laplace:** outputs bit for bit (the rule leaves out exact zeros: the rule off's values, −0 = +0; the threaded build the serial
  one); D9 passes; the empty-box rule a new Laplace default.
- **Follow-ups:** an Also on CH9.1d (its B14/B15 sphere rows rerun after G); CHA.23 (`multi_rank`'s run time: about an hour at 2
  ranks on Kathleen on `main` and here alike, against its documented 30 min), off the lanes.

## 2026-12-19: CH9.1d1 The matrix beyond the two-hour budget, real k and Laplace
- **Done** (`/next-task CH9.1d`, a solo session; CH9.1d split at its plan into d1 and d2): every remaining row of
  `ch9-1-matrix.txt` at real k and Laplace's on Kathleen and locust at `main` d0cf1ae0 (groups B and C), or closed with a reason;
  `tools/helmholtz/tasks/ch9-1d-runs.sh` (the steps, SKIP, the M6's steps), `ch9-1-runs.sh`'s BOXES_STUDY and the stage `eps`
  taking EPS, `ch9-1c-tables.py`'s `levels` (G9), `memory`, `laplace`, `fft`, `boxes` and potentials-only rows in `compare`,
  `ch5-4-tables.py form`'s box ratio (A22). Report `tetraleaf-validate/results/helmholtz-ch9-1d.md`, record
  `docs/helmholtz/tasks/CH9.1d.md`.
- **Findings:**
  - Ours ÷ FMM3D at matched accuracy 0.35 on Kathleen (216 node runs, 0.05–1.82) and 0.29 on locust (224, 0.07–1.58); one
    thread 0.41 (Kathleen); W1 and the plane wave at kD = 1000 0.05–0.08.
  - Every flag traced: 7 of Kathleen's 8 and all 5 of locust's the build on small trees (CH4.7's cause, fewer than CH9.1c's 9);
    one new, 8 vectors on W3 at kD = 100: ours 7.7× one vector's evaluation, FMM3D's vectorised call 2.5× (CH9.2).
  - Accuracy: 141 crosschecks within ε at every target (≤ 0.39 ε φ, 0.69 ε ∇φ); the worst box within D1 25.8 ε (M22 at
    kD = 502.65 37.9 ε); B16's worst boxes 8.7–21.4 ε,
    beyond D1 up to 212 ε (M21 at kD = 1000, reported); M22's φ 2.4–2.8× near kD = 2πn; B19's samples understate every target
    by at most 2.1× at real k; NEON on the M6 (68 cases) the same picture, the worst box 40.2 ε.
  - G9: the far field per level 0.03–0.09 of FMM3D's on W1 at kD = 500, 0.31–0.71 on W3 at kD = 100.
  - Laplace: p = 12 0.30–0.64× `lfmm3d` (`default`); p = 8 slower, its sphere's build the leaf-64 tree's empty boxes (group G's
    rule since); B15 holds (PlaneWave 0.95–1.20× Batched's errors).
  - Multi-node at the closing defaults: 4-node efficiency 0.54–1.09 (build + evaluation); rustfft 0.93–1.01× the product.
- **Checks:** see the PR (the M6: `ch9-1-tables.py`, `ch9-1c-tables.py`, `ch5-4-tables.py`, `common.py` selftests,
  `repo-checks.py`, `bash -n`; no Rust changed).
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the plan's 1–10; the user's: locust's cut (kept after CH7.7
  needed no locust) and the M6's NEON accuracy (2026-12-18), d1 and d2 overlapped in separate PRs (2026-12-19).
- **Deviations:** the `lv-*` rows matched at T3 first (the stage `eps`; rerun); `t1a`, `t1b` without `cross` (`t1-cross`);
  Kathleen's `e` cut by a job limit and rerun; locust's run relaunched for the cut; `m21-750` did not finish on the M6 (2 h
  per launch) and `m21-1000` did not fit it.
- **Laplace:** no code touched; its rows read its defaults.
- **Coordination:** Kathleen beside the Kathleen lane's group D jobs (its OK); locust after group F's hold (agreed), handed to
  group G at 22:48; paused 23:55–07:35 for the usage limit (the trace and the M6 ran unattended).
- **Follow-ups:** CH9.2 (several charge vectors per call), off the list; CH9.1d2 (Yukawa, complex k, CH6.1i, group G's Also).

## 2026-12-19: CH9.1d2 Yukawa, complex k and CH6.1i (and A22)
- **Done** (`/next-task CH9.1d`, the solo session; overlapped with d1 by the user): the matrix's rows at Yukawa and complex k
  under group D's defaults on Kathleen and locust, group G's Also (B14/B15's sphere rows), M26 at Yukawa and M33 crosschecked
  on both and box-measured on the M6, CH6.1i and A22; `ch9-1d-runs.sh`'s `d2-*` steps (the grid in four `srun` streams on a
  4-node job), `tools/helmholtz/tasks/ch6-1i-runs.sh`. Report `helmholtz-ch9-1d.md` §10, record `tasks/CH9.1d.md`.
- **Findings:**
  - Ours ÷ FMM3D 0.36 (Kathleen, 39 runs) and 0.30 (locust, 39), none flagged; a third off matched (FMM3D's error steps,
    and Yukawa at κD = 100 where FMM3D misses its eps).
  - M33 within ε (≤ 0.009 ε at every target); M26 at Yukawa within ε against the direct sum (the M6: 0.022 ε, worst box 1.79 ε),
    while the crosscheck's FMM3D reference at 10⁻¹² floors at 3.3·10⁻⁸ at κD = 100: not a trusted path at strong damping.
  - Group G's rule: Laplace's sphere build 1.82 → 0.37 s at p = 8 (Kathleen); ours ÷ `lfmm3d` now 0.17–0.34 (`default`).
  - CH6.1i: the rule kept, ≤ 1.138× Rotation (AVX-512) and 1.112× (NEON), ≤ 0.264 ε; the excess the deepest wave level's
    truncation (iprec 3 no better).
  - A22: 12.5 ε off → 65.5 ε on, level 5 (the form on 25/34 classes), a face box with 8 targets, on AVX-512 and AVX2 alike.
- **Checks:** see the PR (the selftests, `repo-checks.py`, `bash -n`, `shellcheck`; no Rust changed).
- **Decisions:** as d1's 1–10 (decision 10: separate PRs); CH6.1i's reading fixed before its runs (kept by it).
- **Deviations:** A22 first ran random charges (rerun on the constant density); CH6.1i's pair chain not rerun (the plan).
- **Laplace:** no code touched.
- **Follow-ups:** none new.

## 2026-12-19: CH4.0m Auto's Batched term on 64-box levels on AVX-512
- **Done** (`/next-task CH4.0m`, a solo session, Kathleen only): a level of one block (at most 64 boxes; level 2 of a full
  tree) runs Rotation under Auto's term on every machine class and kind of k (`AUTO_BATCHED_MIN_TARGETS` = 65,
  `LevelShape::batched_term`, read by `select_tables` and Yukawa's waves choice). Record `docs/helmholtz/tasks/CH4.0m.md`, report
  `tetraleaf-validate/results/helmholtz-ch4-0m.md` (Kathleen jobs 693990, 694000).
- **Findings:**
  - Group F's two misses were the level call's parallelism, not m*: at 40 threads a one-block level runs as 8 narrowed blocks
    that each re-read the tables, so Batched scaled 2.5× over 40 threads (W3 kD = 10, p = 7: 3.0 → 1.2 ms) and Rotation 17×
    (8.6 → 0.5 ms). No m*(p) refit separates a 64-box level from the 512-box ones Batched wins at the same p.
  - 1 × 40: W1 kD = 30 and W3 kD = 10 at 10⁻³ at 0.984 and 0.943 of the per-level best (`main` 2.141, 1.286); 40 × 1 0.53× and
    0.84× `main`. CH6.2h's matrix: unchanged cases bit for bit, the six moved ones' errors to three digits; under the library's
    defaults no level moves and every checksum is `main`'s. Complex k unchanged; Yukawa's level 2 moves, at its best.
  - Cost: 1 × 1 W3 kD = 10 1.30× `main` (its full block wins at one thread); the choice reads no thread count (§5.3).
  - `helmholtz_node`'s "library's Auto" case had its only Batched level on level 2: now at 8 points per leaf (level 3 Batched).
- **Checks:** see the PR (the M6: fmt, Clippy, docs, the workspace tests at opt-level 1, the MPI list at 2 and 4 ranks).
- **Decisions:** taken as recommended (standing rule, 2026-12-17): option 1 of the plan; the decision table's row "CH4.0m".
- **Laplace:** untouched (the Helmholtz operator's term only).

## 2026-12-19: CHA.22a The redistribution's pack and unpack out of place on ranks that exchange
- **Done** (`/next-task CHA.22a`, a solo session off the lanes): tetraleaf-plan's `Redistribution` keeps each side's
  permutation as index arrays (slots and their inverse, `Order::Gathers`); where items move, `forward` and `backward`
  collect the send buffer by one gather from the caller's slice and gather what arrives out of a receive scratch into the
  caller's slice; `with_full_paths` converts to the cycles and runs every part as before (the oracle). CHA.22's local path
  is the same gathers without the exchange. tetraleaf-exec unchanged. Record `docs/helmholtz/tasks/CHA.22a.md`, report
  `tetraleaf-validate/results/helmholtz-cha-22a.md`.
- **Findings:**
  - N = 10⁶, the slowest rank's median of 21: Kathleen 2 ranks forward 7.9–11.6 → 4.1–5.4 ms, backward 29.0–44.0 →
    13.4–21.5 ms; 40 ranks rank 0 forward 10.2 → 5.5, backward 35.8 → 24.4 ms. locust 2 ranks forward 8.7–11.7 → 2.1–2.7,
    backward 20.4–24.9 → 5.2–6.5 ms; 40 ranks rank 0 6.6 → 3.8 and 16.4 → 3.9 ms.
  - One call slower: Kathleen's backward of a random share at 40 ranks (25k items per rank), 1.73 → 1.92 ms (+11 %, both
    runs); locust's 1.23 → 1.02. Adopted in both directions against the plan's reading (decision 4).
  - Kathleen rank 0 at 40 ranks backward keeps 24.4 ms: the 32 MB scratch's zero fill 4.8 ms and an exchange 4 ms slower
    into fresh pages than into the caller's warm slice; the gather 10.9 against the cycles' 26.2 ms.
  - D9 (the one-rank evaluation, CHA.22's local path): Kathleen normal and aligned, locust host and CUDA, every row
    overlapping or faster, errors equal.
  - Memory: 8 bytes per item kept on each side whose order moves (the cycles: at most 6); per call a receive scratch
    beside the send buffer; `new` holds its routed keys twice where items move (32 bytes per item at its peak).
- **Checks:** the M6: fmt, Clippy (default and workspace), docs, `cargo test --workspace` at opt-level 1, doc tests, the MPI
  list at 2 and 4 ranks (36 launches), `repo-checks.py`, `mpi_regressions` at 1, 2, 4, 8; Kathleen jobs 693981, 694001;
  locust 12:01–12:26.
- **Decisions:** 1–5 of the record, taken as recommended (standing rule, 2026-12-17); 4 the measured option against the
  plan's stated reading, with its margin.
- **Self-review** (one subagent pass): no code defect; its notes (`check_paths`' doc, the plan's test wording, `new`'s
  peak) fixed in fa350d48, with the send buffers built by the gather.
- **Laplace:** `redistribute.rs` on its path (constraint 1): outputs bit for bit (`check_paths` against the full path,
  exec's tests unchanged), D9 overlapping or faster on Kathleen and locust.
- **Coordination:** Kathleen `singlenode` beside fmm-solo-ch4-0m's job (one slot each, by message); locust unowned, held
  12:01–12:26 in the ledger.
- **Follow-ups:** none.

## 2026-12-19: CH4.9d L2P's lanes on AVX-512
- **Done** (`/next-task CH4.9d`, a solo session, Kathleen only): the cause found in the x86_64 disassembly and measured, and
  fixed in `tetraleaf-simd/src/arch/leaf.rs` (the three components as direct calls, never a closure over the layer);
  `entry_points.py calls` (intrinsics called out of line); the MPI-free example `laplace_leaf`. Report
  `tetraleaf-validate/results/helmholtz-ch4-9d.md`, record `docs/helmholtz/tasks/CH4.9d.md` (Kathleen job 694009).
- **Findings:**
  - The cause was none of the roadmap's three suspects: the gradient's contractions ran in a closure passed to
    `core::array::from_fn` inside an `#[inline(always)]` body; the closure inherits no target feature, LLVM inlined it into
    `core`'s generic, compiled without AVX2/AVX-512, and every intrinsic there was a call. NEON (baseline) was unaffected.
  - One thread on `main`: L2P with gradients 0.91–0.98× the reference on AVX-512 (AVX2 1.55–1.65×), the potential-only path
    0.23–0.25×; on the branch 0.24–0.25× (AVX2 0.43–0.44×), bits equal.
  - The FMM (cube, N = 10⁷, 1 × 40): the L2P kind 0.28–0.31× `main`'s, 0.31–0.33× the reference's; Laplace's evaluation
    0.80–0.94× `main`'s.
  - A first fix with a closure called three times was outlined the same way; the rule went to tetraleaf-simd's `CLAUDE.md`.
- **Checks:** see the PR (the M6: fmt, Clippy (both architectures for tetraleaf-simd), docs, tetraleaf-simd's tests and its
  ignored ones, the workspace tests at opt-level 1, the MPI list at 2 and 4 ranks; Kathleen: tetraleaf-simd's tests with the
  ignored ones on AVX2 and AVX-512).
- **Decisions:** taken as recommended (standing rule, 2026-12-17): the fix in the leaf module only (the rest CHA.24); the
  `kinds` stage as D9 for the changed kernels; no locust run (NEON only inlined); the bits by the tests and the example, as
  `scaling --kinds` checks no errors.
- **Laplace:** its L2P and P2M kernels changed code, not bits (`tests/leaf.rs`, `laplace_leaf`); every other entry point of
  tetraleaf-simd's ISA modules identical to `main`'s (both architectures, default and one codegen unit; x86_64 on the M6's
  cross-build); its evaluation faster on AVX-512 (NEON's changed leaf entry points not timed).
- **Follow-ups:** CHA.24 (the remaining out-of-line intrinsics: `p2p_many` and the Helmholtz P2P set-ups, AVX-512's `load3`).

## 2026-12-19: CH2.3i Yukawa's degrees on trees sparser than the calibration's
- **Done** (`/next-task CH2.3i`, a solo session, the M6 and Kathleen): Yukawa's term multiplied by max(1, n_c / n̄)^β on trees
  whose mean source points per occupied leaf n̄ lies below n_c = 3.3, β = 2.5 (`SparseLeaves`, `CH2_3I_SPARSE`,
  `DegreeRule::for_leaves`, n̄ all-reduced once in the build for the degrees and the spacing clause; `DegreeRule::CH2_3H` the rule
  before; the harness's `--rule ch2-3h`, `--sparse-leaves`). Record `docs/helmholtz/tasks/CH2.3i.md`, report
  `tetraleaf-validate/results/helmholtz-ch2-3i.md` (Kathleen 694016; the M6 by hand).
- **Findings:**
  - The cause: the deepest level with an M2L. On W1@2 at κD = 1000 level 7 (κ a 6.8, p 26) holds all of ∇φ's error (597 → 0.23 ε
    raised alone); at κD = 300 levels 6 and 7. The near rules and the leaves' operators hold none. The term was fitted on trees of
    n̄ ≥ 3.33, whose deepest M2L level the damping relieves.
  - The need: the scale × 4–8 at κD = 1000 (grid on the M6); none at κD ≤ 100.
  - Verification (64 launches: W1, W3 at 2 and 4 points per leaf, κD 30–1000, both densities, six ε): worst box 59.7 ε (before 7
    above 100 ε, up to 597; W1@4 at κD = 1000 123.6 ε), every run within ε but W1@2 at κD = 1000, 10⁻⁸ (1.26 ε before and after).
  - That miss is the waves' range: level 7's waves keep their tolerance at 10⁻⁸ (`RESOLVING_MIN_TOLERANCE`), so ∇φ floors at
    1.26·10⁻⁸ at any degree; RCR there 0.31 ε. Stated as a limit of the defaults (CH2.3j).
  - Cost (one launch each, reported): evaluation 1.27–1.64× (geometric means) on the sparse trees, at most 6.1× (W3@2, Batched's
    ceiling passed); W3 did not need it (CH2.3k).
- **Tests:** `the_term_on_sparse_trees`, the named rules' fields (`CH2_3H`, `CALIBRATED`'s factor); `check_sparse_leaves` in
  `helmholtz_yukawa` (the degrees `for_leaves`', above CH2.3h's on a 1.27-point sphere, within the bound; a dense tree bit for bit;
  2 threads and the one-rank FMM bit for bit); the flags' parse.
- **Checks:** the M6: fmt, Clippy (workspace), docs, `cargo test --workspace` at opt-level 1, the six Helmholtz MPI executables at
  2 and 4 ranks, `repo-checks.py`. Kathleen 694016 (accuracy). Nothing pending.
- **Decisions:** taken as recommended (standing rule, 2026-12-17): option 1 of the plan; n_c and β from the grid; the 10⁻⁸ miss a
  stated limit; W3's cost recorded. The decision table's row "CH2.3i"; proposal §3.5 amended.
- **Laplace:** not touched.
- **Follow-ups:** CH2.3j (the waves below their range), CH2.3k (the factor on volume trees; complex k on sparse trees), both off
  the list.

## 2026-12-19: CHA.24 Intrinsics out of line on x86
- **Done** (`/next-task CHA.24`, a solo session, Kathleen and locust): every out-of-line set-up measured per call by the new
  MPI-free example `p2p_blocks` (every P2P kind whose entry points changed, one thread, per ISA, 8/64/1,728 sources, a hash of
  every output bit); the loop set-up kept for AVX-512's `p2p_many` (`block_many_avx512`) and AVX-512's `load3` by three loads;
  the rest `main`'s. Report `tetraleaf-validate/results/helmholtz-cha-24.md`, record `docs/helmholtz/tasks/CHA.24.md`
  (Kathleen jobs 694019, 694020; locust two runs).
- **Findings:**
  - The out-of-line set-ups cost a fixed 0.1–1.8 µs per call (`p2p_many` 0.28–1.34× of a call at 8 sources, Helmholtz
    gradients up to 0.38×), but writing them as loops moved LLVM's register allocation in the source loops: the Helmholtz
    family's gradients up to 16 % slower at 64 and 1,728 sources on AVX2 and AVX-512, AVX2's `p2p_many` 2–4.5 % at 1,728, and NEON's
    `p2p_many` with gradients 14–18 % (nothing was out of line there; D9 failed at `--rhs 4` until NEON kept `main`'s form).
  - AVX-512's `p2p_many` gained at every size (0.55–1.34× at 8 sources, 0.09–0.27× at 64, 0.006–0.042× at 1,728); `load3`
    sped L2P with gradients 0.91–1.00×.
  - Two forms that might have kept the source loops (the gradients alone in loops; `black_box` after the set-up) did not.
  - `entry_points.py calls` lists 14 functions (AVX2's `p2p_many`, the Helmholtz P2P with gradients on AVX2 and AVX-512), each
    named with its cost (report §2); tetraleaf-simd `CLAUDE.md`'s rule says so.
- **Checks:** see the PR (the M6: `/verify`, the entry-point diffs at default settings and one codegen unit; Kathleen: 256
  tetraleaf-simd tests with the ignored ones on AVX2 and AVX-512, twice).
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the roadmap's table: the loop form only where the plan's
  reading kept it (not slower than `main`'s spread at 1,728 sources); the list not empty, against the plan's expectation.
- **Laplace:** bits unchanged (`p2p_blocks`' hashes on every row and ISA, `laplace_leaf`'s L2P check, tetraleaf-simd's tests); NEON's
  and AVX2's entry points `main`'s instruction for instruction; AVX-512's `p2p_many_*`, `p2p_f64*`, `p2p_dipoles_f64*` and
  `leaf_l2p_*_gradient` changed: D9 passes on Kathleen (0.929–0.984×) and on locust (the final NEON code, 0.997–0.999×).
- **Follow-ups:** none (the remaining entries are named with their costs; a form that removes them without moving the source
  loops was not found).

## 2026-12-19: CH2.3k CH2.3i's factor on volume trees, and complex k on sparse trees
- **Done** (`/next-task CH2.3k`, a solo session, the M6 and Kathleen): CH2.3i's factor on Yukawa's term only on trees read as
  surfaces: the occupied boxes per level counted exactly over the ranks in the build (an exclusive max-scan and an all-reduce,
  `tree_shape`), their growth at the deepest level from 3 down with at least 4 points per box (`TreeShape`,
  `HelmholtzReport::tree_shape`), the factor dropped at a growth of 6 or more (`SparseLeaves::volume_growth`, `CH2_3K_SPARSE` in
  `CALIBRATED`; `DegreeRule::CH2_3I` CH2.3i's rule; the harness's `--rule ch2-3i`, `--sparse-leaves n,β,g`, `Row::tree_growth`).
  Record `docs/helmholtz/tasks/CH2.3k.md`, report `tetraleaf-validate/results/helmholtz-ch2-3k.md` (Kathleen 694024, 694028; the
  M6 by hand).
- **Findings:**
  - The census (the M6): sparse surfaces grow 3.70–4.73 per level (W1, W2, W4 clusters), Plummer 2, sparse volumes 7.98–8.00 (W3,
    the grid); trees below level 3's filling (300 and 10³ points) have no growth and keep the factor.
  - Verification (CH2.3i's 64 launches under the new default): W3 bit for bit CH2.3i's `before` (96 runs, every printed error), W1
    CH2.3i's `verify` (96); W3's evaluation 0.66–0.74× CH2.3i's (one launch each, reported).
  - Complex k on W1 at 2 and 4 points per leaf (35 pairs of CH5.4b2's ends and CH5.1b's grid, constant density, six ε): within the
    gated range ∇φ ≤ 0.78 ε, box ≤ 30.0 ε; above it boxes up to 105.9 ε (|k|D ≥ 1000, reported) and one miss, 30 + 1000i at 10⁻⁸
    (3.14 ε): the waves' floor (∇φ 3.2·10⁻⁸ at every ε from 10⁻⁵, Rotation 0.088 ε at the same degrees), CH2.3j's mechanism.
- **Tests:** `the_factor_on_volume_trees`, the named rules' fields (`CH2_3I`, `CH2_3K_SPARSE`, `TreeShape`'s constants);
  `check_sparse_leaves` on the sparse sphere (growth 3.41, the factor) and a sparse cube (growth 7.98, CH2.3h's output bit for
  bit, CH2.3i's degrees higher), the counts the one-rank FMM's at 2 and 4 ranks; the flags' parse.
- **Checks:** the M6: fmt, Clippy (workspace), docs, `cargo test --workspace` at opt-level 1, `helmholtz_yukawa` at 1, 2 and 4
  ranks (127, 126, 111 s), `repo-checks.py`, the tables script's `selftest`. Nothing pending.
- **Decisions:** taken as recommended (standing rule, 2026-12-17): the growth test (option 1); g_c from the census; the growth
  from level 3 (the self-review); complex k's runs on the constant density; its 10⁻⁸ miss a stated limit, added to CH2.3j; no
  factor on complex k. The decision table's row "CH2.3k"; proposal §3.5 amended.
- **Laplace:** not touched.
- **Follow-ups:** CH2.3j's line gains complex k's 10⁻⁸ miss (an Also); no new task.

## 2026-12-19: CHA.19a The plane-wave device modules' shared half
- **Done** (`/next-task CHA.19a`, a solo session, dps31, the M6 and locust): `tetraleaf-kernels/src/plane_wave/shared.rs` holds the
  kernel-agnostic half of both plane-wave modules: `WaveLists` (the lists validated in the validators' order with their messages,
  the type's name passed in, and uploaded), `WaveScratch`, `check_csr`, the merge and gather launches and kernels (the Helmholtz
  module's form, `cube_item` and an `if`); `PlaneWavePlan`, `HelmholtzPlaneWavePlan` and both scratches wrap them with their own
  checks; public API unchanged. Report `tetraleaf-validate/results/helmholtz-cha-19a.md`, record `docs/helmholtz/tasks/CHA.19a.md`.
- **Findings:**
  - The two modules lose 645 lines (3,379 → 2,734), the shared module 561 with its docs, asserts and tests.
  - Laplace's merge and gather lose `item_range`'s 0-or-1 loop (the CPU layouts' residue); same arithmetic, same bits; D9 on locust
    within noise (CUDA `PlaneWave` rows −1.4 % to 0.0 %, every row's ranges overlapping, errors equal).
  - The self-review found the shared launches safe only through their callers' checks; they now assert the block length, the
    scratch and the shift tables themselves (O(1) on the host).
- **Checks:** see the PR (the M6: fmt, Clippy of the workspace and of tetraleaf-kernels with `metal` and `cuda`, docs, the kernels'
  host tests, Metal's kernel and exec device tests, Laplace's Metal A/B; dps31: the kernels' CUDA suite twice, exec's CUDA tests
  plain and ignored, `helmholtz_device` and `mpi_exec` at 2 and 4 ranks, Laplace's CUDA A/B; locust: D9).
- **Decisions:** taken as recommended (standing rule, 2026-12-17): the shared half a private child of `plane_wave`; the public API
  kept; the Helmholtz kernels' form; Laplace's `outgoing` and `local` untouched; each module's messages and check order kept.
- **Laplace:** its plane-wave merge and gather kernels and its plan and scratch moved; device outputs bit for bit (CUDA, Metal),
  D9 within noise on locust; host code untouched (Kathleen's D9 not needed: no host change).
- **Follow-ups:** none.

## 2026-12-19: CH9.2a The RCR translations by columns
- **Done** (`/next-task CH9.2`, a solo session, the M6 and Kathleen): CH9.2 split into CH9.2a (this) and CH9.2b (the P2P of
  several vectors and the `v8-*` reruns). For a call of m > 1 vectors `HelmholtzTables`' `translate` (M2L, the pair
  contributions, M2M, L2L) runs each step once per pair over the m · planes columns, the columns innermost, in groups of up to
  `COLUMN_VECTORS` = 8 vectors (`HelmholtzTables::scratch_for`; the operator's per-thread scratch takes it): each rotation,
  y-block entry and coaxial entry read once, every value the one-vector form's operations in its order. Record
  `docs/helmholtz/tasks/CH9.2.md`, report `tetraleaf-validate/results/helmholtz-ch9-2.md` §1 (Kathleen 694093).
- **Findings:** on `v8-w3-100` at 10⁻³ (4 × 10, AVX-512, medians of three) the RCR levels 4 and 5 take 2.31× and 2.17× less
  (1.776 → 0.770 s, 7.309 → 3.374 s), M2M and L2L 2.8× less, the evaluation 21.94 → 16.98 s; 8 vectors now cost 6.5× one
  (7.8× before), P2P (11.3 s) the rest: CH9.2b. Checksums equal to `main`'s with 8 vectors and with one.
- **Tests:** `tetraleaf-tables/tests/helmholtz/columns.rs` (M2L, contributions, M2M, L2L by columns against each vector's
  one-vector call, bit for bit: real, complex and imaginary k, one and two planes, stored and per-call blocks, raised degrees,
  m 2–11, f64 and f32; any scratch the same bits; a mutation of one product's order caught); the FMM's `check_vectors` and
  `check_rcr_split` (m = 2, by pairs and boxes).
- **Checks:** see the PR (the M6: fmt, Clippy, docs, `cargo test` and `cargo test --workspace` at opt-level 1, the Helmholtz
  MPI executables at 2 and 4 ranks, `repo-checks.py`).
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the roadmap's row "CH9.2": the split; the column form for
  every m > 1 in groups of at most 8; no §10 row now.
- **Laplace:** not touched (the Helmholtz `translate` alone; Laplace's tables, `rotation` and drivers unchanged).
- **Follow-ups:** CH9.2b (on the roadmap).

## 2026-12-19: CH9.2b The P2P of several vectors, and the reruns (CH9.2 done)
- **Done** (`/next-task CH9.2`, a solo session, the M6, Kathleen and locust): the Helmholtz and Yukawa pair kernels of
  `tetraleaf-simd` split into their charge-free values and per-charge steps (`SharedPair`; `pair` the two in turn), the body
  `p2p_shared_many` (the shared values once per source and target vector for a group of 8 vectors), `P2pKernel::
  evaluate_helmholtz_many` and `evaluate_yukawa_many` (entry points in `arch/many.rs`, scalar paths, design §4.14); the
  operator's P2P on them (every vector, Yukawa every column, in one call, no copies). Record `docs/helmholtz/tasks/CH9.2.md`,
  report `tetraleaf-validate/results/helmholtz-ch9-2.md` §2–§5 (Kathleen 694096, 694098, 694099, 694100; locust).
- **Findings:**
  - Groups of 8 vectors, with and without gradients, the fastest on AVX2, AVX-512 and NEON (`p2p_blocks`): with gradients the
    accumulators spill, and forming sin, cos and exp once for 8 vectors still wins 1.46–2.56× over groups of 2. Per pair the
    8-vector kernel runs 2.08–5.35× faster than the one-vector kernel at 1,728 sources.
  - The `v8-*` rows rerun: P2P 2.3–2.8× less, ours ÷ FMM3D 0.41 → 0.28 (Kathleen) and 0.28 → 0.18 (locust), none flagged;
    every checksum CH9.1d1's. On one build 8 vectors cost 3.4–8.3× one (`v8-w3-100` at 10⁻³ 3.5×, CH9.1d1 7.7×).
  - The waves and the diagonal form still take one vector at a time (level 5's waves 7.6× one vector's at 10⁻⁸): CH9.3.
- **Tests:** `tests/p2p/helmholtz_many.rs` (every ISA, the public API, every charge kind, damping, gradient, precision, m 1–9,
  the panics) and `src/arch/tests.rs`' `p2p_shared_many_is_the_single_skeleton_vector_by_vector` (every K and group); the
  FMM's `check_vectors`.
- **Checks:** see the PR (the M6 `/verify`; Kathleen every tetraleaf-simd test on AVX2 and AVX-512; the entry points against
  `main` on aarch64 and x86_64, default and one codegen unit: every existing one identical).
- **Decisions:** taken as recommended (standing rule, 2026-12-17), the roadmap's row "CH9.2": groups of 8 on the
  measurement; the m = 1 rows on the same build; CH9.3 for the waves and the diagonal form.
- **Laplace:** bits and code unchanged: every existing `tetraleaf-simd` entry point, Laplace's included, `main`'s instruction
  for instruction; `p2p_skeleton`, `Laplace`, `p2p_many_body` untouched; no D9 (no Laplace instruction changes).
- **Follow-ups:** CH9.3 (on the roadmap, off the list).

## 2026-12-19: CH2.3j Yukawa's waves below their quadrature range
- **Done** (`/next-task CH2.3j`, a solo session, the M6 and Kathleen): on Yukawa at ε < 2·10⁻⁸ `HelmholtzM2l::Auto` takes no waves on a
  level whose term's ε_l lies below ε / 1500 (`WaveFloor::Below`, `AUTO_WAVE_FLOOR_FACTOR`, `AUTO_WAVE_FLOOR_MAX_TOLERANCE`;
  `HelmholtzTuning::wave_floor`, `HelmholtzOperator::with_wave_floor`; `WaveFloor::Kept` the rule before); the harness's
  `--wave-floor`, `Case::wave_floor` and "M2L per level"'s column ε_l (`Row::term_tolerances`). Record `docs/helmholtz/tasks/CH2.3j.md`,
  report `tetraleaf-validate/results/helmholtz-ch2-3j.md` (Kathleen 694095, 694100; the M6 by hand).
- **Findings:**
  - The waves deliver their 10⁻⁸ floor whatever the degree; on W1@2 at κD = 1000 level 7 carries the far field at ε_l / ε =
    4.5·10⁻⁴, and ∇φ sat at 1.26·10⁻⁸. Every other wave level of the measured trees lies at 9.4·10⁻⁴ or above (two censuses on the
    M6), so F = 1500.
  - F = 100, read from the first census (dense trees only), changed every sparse W1 tree on Kathleen (694095): better samples, wider
    boxes (W1@4 at κD = 1000: 4.4 → 91.8 ε), 1.2–2.7× the evaluation. Refuted.
  - F = 1500 (694100, 114 launches): the miss 0.31 ε at 10⁻⁸ and 0.20 ε at 1.5·10⁻⁸ (from 1.26, 0.84 ε) on AVX-512 and AVX2, the
    same on the M6; W1@2 at κD 500 and 700 closer; CH2.3i's other trees and all 48 default-leaf runs bit for bit; the changed runs
    1.09–1.34× Kept's evaluation (one launch each).
  - Complex k (CH2.3k's Also): RCR on W1@2 at 30 + 1000i meets the samples (0.037 ε) but is worse over every point (4.13 ε against
    2.75 ε) and in the box (444 ε against 53 ε); the waves kept, a limit.
- **Tests:** `levels_near_the_waves_floor_take_no_waves` (operator); `check_wave_floor` in `helmholtz_yukawa` (every Yukawa wave
  candidate kept: the default leaves the sparse sphere's level 7 out at 10⁻⁸, keeps Kept's bits at 10⁻⁷ and on the dense sphere; 2
  threads, the one-rank FMM; the first CI run failed on x86, whose costs had taken that level off the waves already);
  `WaveFloor`'s names round trip; `default_builder` names `WaveFloor::Kept`.
- **Checks:** the M6: fmt, Clippy (default, examples, workspace), docs, `cargo test` and `--workspace` at opt-level 1, the six
  Helmholtz MPI executables at 2 and 4 ranks, `helmholtz_yukawa` after the last test change at 1, 2, 4 ranks (134, 126, 115 s),
  `repo-checks.py`, the tables script's `selftest`. Nothing pending.
- **Decisions:** taken as recommended (standing rule, 2026-12-17): Yukawa alone, the band ε < 2·10⁻⁸, the tightening against ε;
  F = 1500 as measured after F = 100's refutation; complex k a limit (CH6.1j); `check_wave_floor` under a named F. The decision
  table's row "CH2.3j"; proposal §3.5 and §6 amended (Appendix A).
- **Laplace:** not touched.
- **Follow-ups:** CH6.1j (a quadrature below 10⁻⁸, complex k's floor), off the list.

## 2026-12-19: CHA.23 `multi_rank`'s run time
- **Done** (`/next-task CHA.23`, a solo session, the M6 and Kathleen): the ignored C5.1 host gate `tetraleaf-exec/tests/multi_rank.rs`
  spreads its one-rank references over the ranks (a queue flushed when its references reach one per rank, one all-reduce of
  the results to rank 0) and reuses the one-vector variants' references for the eight-vector variants; the oracle per
  charge vector on rank k mod P. The test file alone. Record `docs/helmholtz/tasks/CHA.23.md` (Kathleen jobs 694025, 694044).
- **Findings:**
  - The hour was rank 0's: two one-rank references (N = 10⁵, eight one-thread evaluations) per run, 70 runs, while the other
    ranks waited; the record fits 70 (R/P + 2R) with R ≈ 22 s at 2 and 8 ranks. The eight-vector variants recomputed the
    references of their one-vector variants (20 of 70 runs).
  - Now (Kathleen, one node, every check passing): 1 rank 1,540 s, 2 ranks 1,739 s (0.45× of 3,832), 4 ranks 1,272 s (0.37×),
    8 ranks 1,062 s and 1,007 s (0.31–0.32×), 16 ranks 777 s. At 8 ranks the references take 780 s, the Plummer sphere at
    p = 18 most (170–190 s each); a flush waits for its slowest.
  - The bound: `timeout 2700` (2 ranks × 1.3, rounded up to the quarter hour), in the module docs and tetraleaf-exec `CLAUDE.md`'s "Before finishing" (its 40,000-byte cap left no room on the "Tests and MPI" line).
  - The self-review found the reuse broken from 16 ranks (a one-vector run still queued when its eight-vector variant looked for
    it): a flush before each eight-vector variant; 16 ranks passed after it.
- **Tests:** the test itself at 1, 2, 4, 8 (694025) and 8, 16 (694044) ranks, 70 of 70 rows each; on the M6 a reduced set at 1,
  2, 3 ranks and a fault check (a perturbed reference on rank 1 and on rank 2 fails the test on every rank).
- **Checks:** see the PR (the M6: fmt, Clippy (default, examples, workspace all targets), docs, `repo-checks.py`; the workspace
  tests not run here, as only the ignored test changed: CI runs them).
- **Decisions:** taken as recommended (standing rule, 2026-12-17): spread and reuse the references, every case kept (not fewer
  cases or a split); the bound 2,700 s; at one rank the eight-vector runs checked against the one-vector runs of the same
  settings.
- **Laplace:** no library code changed; the test is Laplace's C5.1 gate and passes.
- **Follow-ups:** none.
