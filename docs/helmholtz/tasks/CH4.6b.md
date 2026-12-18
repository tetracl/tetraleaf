# CH4.6b The optional FFTW back end of the φ step

Started 2026-12-18 on `tbetcke/h-ch4-6b`, a solo session at the user's request (named by
`/next-task CH4.6b`; fmm-8a: not a lane, the lane rules apply, every question taken as
recommended). Roadmap: CH4.6b "The optional FFTW back end of the φ step" (off the priority list
since CH0.9, D7; off the lanes; with CHR.3's wrapper since the plan of 2026-12-12, decision 5).
Proposal: §10 CH4.6b (and CHR.3's row, the wrapper's); §6.7 ("Plans per box", "Determinism and
its preconditions", "Host back ends" item 2, "FFTW stays optional", "GPL warning in the user
documentation"); §12 D7; §2 constraints 1, 2, 6, 9.

## Goal
A third φ step for the diagonal form's S → F and F → R: FFTW through RLST 0.12 behind
`tetraleaf-exec`'s optional feature `fftw = ["rlst/fftw_system"]`, one in-place plan per (level,
N_φ, direction) over a box's 2p + 1 rings, executed box by box on an aligned per-thread copy;
the product unchanged, the default and the reference; a level whose fingerprints differ over the
ranks runs the product on every rank.

## Acceptance (proposal §10 CH4.6b, verbatim)
"against the product to round-off; per-box plans with bits identical across batch positions,
batch sizes and thread counts, and fingerprints all-gathered at build; the feature off by
default, a default build linking no FFTW, the `cargo deny` check, one CI job with the feature;
the GPL warning of Section 6.7 in the crate documentation, the README, the builder option and
`Cargo.toml`"

CHR.3's row (closed unrun, its wrapper this task's) adds: `Rigor::Estimate`; with a fingerprint
made to differ on one of two ranks (a test hook) both ranks run the product; the CI job with
`pkg-config`, the FFTW version report and the `cargo deny` entry for fftw-sys.

## Read first
- `tetraleaf-exec/src/helmholtz/operator_phi.rs` (the trait `PhiTransform`, rustfft's plans,
  `fingerprint`), `operator_diagonal.rs` (`s2f_by`, `f2r_by`, `phi_of`, `phi_tests`),
  `operator.rs` (`with_phi_step`, `phi_fingerprints`, `with_phi_product`), `fmm/build.rs` (the
  agreement), `names.rs` (Display/FromStr), `tests/helmholtz_m2l.rs` (`check_phi_step`).
- RLST 0.12.0 `src/fftw/` (Planner, Layout, `Plan<_, C2c, InPlace>::execute`, the alignment
  check, `fingerprint`, `version`); `tools/m6/machine.md` (Homebrew FFTW 3.3.11, no SIMD).
- `docs/helmholtz/tasks/CH4.6a1.md` (the rustfft back end this mirrors), `CHR.2.md` (deny.toml).

## Changes
- **Dependency.** No new crate in `[workspace.dependencies]`: `fftw = ["rlst/fftw_system"]` in
  `tetraleaf-exec` (rlst is already a dependency), in no default set, enabled by no workspace
  crate but `tetraleaf-validate`'s pass-through `fftw = ["tetraleaf-exec/fftw"]` (itself off by
  default), as for rustfft. `Cargo.lock` gains fftw-sys 0.8.0 (Cargo resolves every feature);
  the default graph does not (CI checks it, below). `deny.toml` unchanged: its fftw-sys
  clarification (CHR.2) is the entry the proposal names.
- **`operator_phi.rs`.** `HelmholtzPhiStep::Fftw` (feature `fftw`, `doc(cfg)`, the GPL warning on
  the variant). `transform` takes the rings per box (2p + 1) as well as N_φ. A module `fftw`:
  `Plans<F: FftwReal>` with two `Plan<F, C2c, InPlace>` (Backward = synthesis e^{+}, Forward =
  analysis e^{−}, both unnormalised, as rustfft's) from `Planner::<F>::new()` (Rigor::Estimate,
  alignment class 0, single-threaded) over the layout `[Dim { n: N_φ, is: 1, os: 1 }]` with batch
  `[Dim { n: 2p + 1, is: N_φ, os: N_φ }]`, in place. Execution: the box's samples are copied into
  the 64-byte-aligned window of the thread's scratch (the scratch is `samples + 64/size_of(Complex<F>)`
  long; the window starts at the first element whose address is a multiple of 64, found from the
  pointer's address, no `unsafe`), transformed, and copied back. A box's bits then depend on its
  input alone, whatever the signature buffer's alignment (a plan executed on buffers of varying
  alignment class would need a plan per class, or `unaligned` plans without SIMD). The trait's
  contract narrows to one box's rings (every caller passes exactly that). The trait gains
  `fn fingerprint(&self) -> u64` (rustfft: 0, its fingerprint is the free function's text;
  FFTW: the two plans' `Plan::fingerprint`s combined).
  `fingerprint(step, …)` for `Fftw`: FNV-1a of "fftw", `rlst::fftw::version()`, the architecture,
  N_φ, the rings, the precision and the plans' fingerprints, xor the salt.
  `pub fn fftw_version() -> &'static str` (feature `fftw`) for the harness's header.
- **`operator_diagonal.rs`**: `phi_of` passes the rings; `phi_tests` runs for each compiled FFT
  back end (`cfg(any(feature = "rustfft", feature = "fftw"))`), parametrised by the step.
- **`operator.rs`**: `phi_fingerprints` passes the level's plans; docs name FFTW.
- **`fmm/build.rs`**: the agreement under `cfg(any(rustfft, fftw))`: min and max all-reduce of
  each level's fingerprint, equivalent to the all-gather of the proposal (decision 1).
- **`fmm.rs`**: the builder option `phi_step`'s docs with the GPL warning; **`names.rs`**: `fftw`
  parsed and printed (refused without the feature). **`lib.rs`**: the features section with the
  warning; `#![cfg_attr(docsrs, feature(doc_cfg))]`.
- **`tetraleaf-exec/Cargo.toml`**: the feature with the warning in its comment;
  `[package.metadata.docs.rs] features = ["fftw", "rustfft"]`, `rustdoc-args = ["--cfg", "docsrs"]`.
- **tetraleaf-validate**: feature `fftw`; `helmholtz_accuracy`'s `phi_name` and header (FFTW's
  version where `--phi-step fftw` runs), `helmholtz_fmm3d`'s `phi_name`.
- **README.md**: an "Optional features" section with the warning.
- **CI** (`.github/workflows/run-tests.yml`): `run-tests-rustfft` becomes `run-tests-fft` (both
  optional back ends; the runner queue argues against a seventh job, decision 2): `pkg-config`
  added to its packages; a step printing `pkg-config --modversion fftw3 fftw3f`; Clippy of
  tetraleaf-exec with `fftw` alone and with `rustfft,fftw`, of tetraleaf-validate with both; the
  φ step's unit tests with both; `helmholtz_m2l` built with `rustfft,fftw` and run at 1 and 2
  ranks (`check_phi_step` for each back end); a test prints `rlst::fftw::version()`.
  `run-licence-check`: "No fftw-sys by default" (`cargo tree --workspace -e normal -i fftw-sys`,
  as rustfft's), and "fftw-sys caught with the feature" (`cargo deny --features
  tetraleaf-exec/fftw check licenses` must fail and name fftw-sys; decision 3).
- **Docs**: root `CLAUDE.md` (the CI section), `tetraleaf-exec/CLAUDE.md` (φ step rule, features,
  allowed dependencies), `tetraleaf-validate/CLAUDE.md`, `.github/scripts/run-mpi-tests.sh`'s
  comment.
- Conventions: none. Report scripts: none. Transfer per evaluation: none moves between ranks or
  devices; per box two copies of 16 N_φ (2p + 1) bytes (f64) into and out of the thread's
  scratch around each transform, against the transform's ~5 N_φ log₂ N_φ (2p + 1) flops: well
  under the 1.01–1.08× RLST measured for such copies.

## Tests that prove it
- `phi_tests` (unit, feature `fftw`; each back end the same tests): FFTW against the product,
  S → F and F → R within `PHI_BOUND` (256 u of the largest value), p = 0–24 in f64 and 6, 12 in
  f32, 41–245 ignored in release; a box's signature and local in batches of 1, 2, 7, 33 on pools
  of 1, 2, 4 threads, bit for bit the box alone (trusted path: the box alone; S9's measured
  per-box determinism); `…_within_the_forms_own_rounding` for FFTW as for rustfft. A new unit test:
  a box's bits the same when its samples sit at every offset 0..4 elements of a buffer (the
  signature buffer's alignment never reaches the plan).
- `operator_phi`'s tests: the fingerprint reads N_φ, the rings, the precision and the salt, is
  stable, non-zero; it differs from rustfft's; the FFTW version is printed.
- `check_phi_step` (`tests/helmholtz_m2l.rs`) for each compiled back end: every diagonal level
  runs the step; the output within 0.03 of the product's error from the product's (relative ℓ2),
  errors within 1.01× the product's; 2 threads, chunks of 3, chunks of 1, 4 threads (optimised),
  bit for bit; the one-rank FMM bit for bit on 2 ranks; one rank's fingerprints salted, every
  level on the product, the product's output bit for bit.
- `tests/helmholtz/names.rs`: `fftw` round trip with the feature, refused without.
- Feature off: the product's bits unchanged (no path changes; the default tests); `cargo tree
  --workspace -e normal -i fftw-sys` finds nothing; `cargo deny check licenses` passes, and with
  the feature fails on fftw-sys.

## Checks
`/verify` (default, strict workspace, MPI list at 2 and 4 ranks, `cargo deny`); with the feature:
`cargo clippy -p tetraleaf-exec --all-targets --features fftw -- -D warnings`, the same with
`rustfft,fftw`, `cargo clippy -p tetraleaf-validate --all-targets --features rustfft,fftw`,
`cargo test -p tetraleaf-exec --features rustfft,fftw --lib phi`, the ignored large-p tests in
release, `run-mpi-tests.sh` for `helmholtz_m2l` with `rustfft,fftw` at 1 and 2 ranks;
`cargo doc -p tetraleaf-exec --no-deps --features fftw` with `-D warnings`. On the M6 (Homebrew's
FFTW, no SIMD); CI's runner (Ubuntu's FFTW, with SIMD codelets) in `run-tests-fft`.

## Machine runs
None (correctness only; no timing; fmm-8a: no timed runs). Optional: dps31 for an x86 SIMD
FFTW build if CI's job fails in a way the M6 cannot show.

## Constraints and risks
- Constraint 1: no Laplace path changes; the product's path for Helmholtz unchanged.
- Constraint 2: one plan per level and direction, executed on an aligned per-box copy; the
  fingerprints agreed; salt hook tested.
- Constraint 6: the feature optional, GPL kept out of the default graph (CI checks).
- Constraint 9: the agreement on build inputs only.
- Risk: wisdom in an embedding process changes Estimate plans on some ranks; the agreement covers
  it (fingerprints differ → the product).

## Decisions taken as recommended (standing rule, 2026-12-17)
1. "Fingerprints all-gathered": the existing min and max all-reduce of each level's u64
   (CH4.6a1's), which decides exactly what an all-gather and comparison would, at two
   all-reduces of one u64 per level (recommended; standing rule, 2026-12-17).
2. One CI job for both optional back ends: `run-tests-rustfft` renamed `run-tests-fft`, rather
   than a seventh job (recommended; standing rule, 2026-12-17).
3. The `cargo deny` check with the feature: a step in `run-licence-check` that requires the check
   to fail on fftw-sys (the clarification working), rather than installing cargo-deny in the FFT
   job (recommended; standing rule, 2026-12-17).
4. Aligned per-thread copy rather than unaligned plans or one plan per alignment class
   (recommended; standing rule, 2026-12-17).
5. The harness's `--phi-step fftw` and the header's FFTW version (proposal §6.7: results record the
   back end) in this task, not a later one (recommended; standing rule, 2026-12-17).

## Members / progress (checkpoint)
- Plan: this file (bd5c4dd6).
- Implementation and tests: ff7a0e1c; CI, README, CLAUDE.md: eda46511.
- Results (the M6, Homebrew FFTW 3.3.11, no SIMD codelets): `phi_tests` with `rustfft,fftw` pass (FFTW ≤ 1.7 u / 0.9 u at
  p ≤ 24; ≤ 3.6 u / 1.0 u at p = 41–245 in release); `helmholtz_m2l` with `rustfft,fftw` at 1 and 2 ranks passed (FFTW
  4.17·10⁻¹² and 2.67·10⁻⁸ from the product, errors 1.0000× and 1.0001×). The 2-rank launch's script exited 2 after both
  launches passed: `run-mpi-tests.sh` was edited (a comment) while bash was reading it; nothing failed.
- `cargo deny`: default passes; with `--features tetraleaf-exec/fftw` one rejection, fftw-sys v0.8.0 as GPL-2.0-or-later.
  `cargo tree --workspace -e normal -i fftw-sys`: no match.

- `/verify` passed (the progress entry lists each check). Self-review: no blocking finding; its notes fixed (planning
  errors → `None`, the offset test's sliding scratch, the window's message, the harness's header, stale docs), the
  fingerprint's residual (no `fftwf_version`, no `fftw_cc` in RLST) recorded.

## Pending runs
None.

## Open questions
None (every question taken as recommended).
