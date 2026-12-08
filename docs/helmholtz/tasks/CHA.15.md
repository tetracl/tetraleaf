# CHA.15 One toolchain, the device harnesses type-checked, the harness defaults held under damping

Started 2026-12-08 on `tbetcke/h-cha-15`. Roadmap: "CHA.15 One toolchain, the device harnesses
type-checked, the harness defaults held under damping. Added at the H5 gate's second run
(`docs/helmholtz/gates/H5.md` §0.8, question 4; the user, 2026-12-08: "CHA.15 pin+checks first
(Recommended)"; review 2026-12-08, U9, U10, T9)." Proposal: none (section HA: the roadmap's *Done
when* with constraint 1 of §2).

## Goal
Pin one Rust toolchain for CI, Kathleen, locust and the M6. Type-check the device features of
validate and bench on every pull request. Hold `Case::defaults` to the library's defaults where
pruning, the form's tolerance and the complex and Yukawa terms change bits.

## Acceptance (roadmap *Done when*, verbatim)
(1) A root `rust-toolchain.toml` that CI (`dtolnay/rust-toolchain`) and both `env.sh`
(`tools/kathleen/`, `tools/gh200/`) read, bumped deliberately, the development Mac on it too: CI
floats on stable while Kathleen pins 1.99.0, and new Clippy releases turned `main` red twice (#212,
#277). (2) `cargo check -p tetraleaf-validate -p tetraleaf-bench --all-targets --features cpu` in
`run-tests-kernels` (its CubeCL build cached): nine `gpu` examples, `device_fmm.rs`, `p2p_device.rs`
and bench's `cfg(feature)` blocks are compiled on no pull request today; the job's time against its
limit. (3) validate's `check_defaults` also at one complex k (for example 30 + 3i) and one Yukawa
case on its tree, where pruning, the form's tolerance, the damping factor and the complex and
Yukawa terms change bits (G2 was a slip of this kind). *Done when:* the three in, CI green on the
pinned version, Laplace untouched (constraint 1). *Needs:* none. *Machines:* the M6, CI; Kathleen
and locust build on the pin.

## Read first
- `docs/reviews/2026-12-08-H5.md` §2.7 T9, §2.8 U9 and U10, §5 (triage), checked against the tree
  on 2026-12-08:
  - U9: every workflow uses `dtolnay/rust-toolchain@stable` (`run-tests.yml` in six jobs,
    `fftw-probe.yml`, `run-dependency-checks.yml`, `run-examples.yml`). There is no
    `rust-toolchain.toml`. `tools/kathleen/env.sh:29` and `tools/gh200/env.sh:21` pin `1.99.0`,
    exported as `RUSTUP_TOOLCHAIN`, which overrides a toolchain file. Their `setup.sh` install it.
    The M6 runs 1.99.0 as rustup's default, and `stable` is installed beside it at 1.100.0, CI's
    current stable.
  - U10: `run-tests-kernels` type-checks kernels and exec with `cuda` and builds exec's tests with
    `cpu`. It never names validate or bench. Its limit is 40 minutes; #315's run took 12 m 55 s.
  - T9: `check_defaults` (`tetraleaf-validate/tests/helmholtz_accuracy.rs:844`) runs W1 at k = 30
    + 0i only. There, `Case::defaults`' `pruning: None` and `diagonal_tolerance: None` give the
    same bits as `Case::new`'s `Some(Pruning::Off)` and `Some(DiagonalTolerance::Fmm)`. The damping
    factor's default (`DEFAULT_DIAGONAL_DAMPING`) is S6, which is also `Case::new`'s, so that one
    is checked by the assertion `row.diagonal_damping == DEFAULT_DIAGONAL_DAMPING`, not by bits.
- `tetraleaf-validate/CLAUDE.md`, "The Helmholtz harness" (`Case::new` against `Case::defaults`,
  Yukawa as k = iκ on `W1n`) and "Tests" (a new check takes a small case and notes its cost).

## Changes
1. **The pin.**
   - A root `rust-toolchain.toml`: `channel = "1.99.0"` (question 1),
     `components = ["clippy", "rustfmt"]`, `profile = "minimal"`.
   - CI: each job checks out first and reads the channel in one step (a `sed` of the toml). Then
     `dtolnay/rust-toolchain@master` takes it as `toolchain:` (the action's documented way to name a
     version). `cachekey` keeps keying the caches. The same applies to `run-tests.yml`'s six jobs
     and the three other workflows. There is one recipe and no second copy of the version.
   - `tools/kathleen/env.sh`, `tools/gh200/env.sh`: `TETRALEAF_*_RUST` is read from the repository's
     `rust-toolchain.toml` (the scripts are sourced in the repository root; `setup.sh` sources them
     from its own directory, so the file is found relative to a root it passes). A missing or
     unreadable file is an error, with no fallback version. The `README.md` and `machine.md` rows
     point to the file.
   - The M6: rustup reads the file in the tree (the spikes' workspaces included, below the root).
     Root `CLAUDE.md`'s "Build environment" names the pin and how to bump it (edit the file; `setup.sh`
     on Kathleen and locust; CI follows; a timing comparison across a bump names both versions).
     `tools/m6/machine.md`'s line points to it.
2. **The device harnesses in CI.** A step in `run-tests-kernels` after the MPI install:
   `cargo check -p tetraleaf-validate -p tetraleaf-bench --all-targets --features cpu`. The job's
   time is compared with its limit on the PR's run. Validate's and the root `CLAUDE.md`'s "Tests"
   lines name the step.
3. **`check_defaults` under damping and on Yukawa.** In `tests/helmholtz_accuracy.rs`, the same
   checksum identity on two more cases:
   - Complex k: `Case::defaults` at 30 + 3i, on W1 or `W1n` (a few thousand points), complex
     charges with gradients, 2 threads.
   - Yukawa: k = 30i on `W1n` (about 2,000 points), real charges.

   For each case the test also shows that it reaches the settings T9 names. A `Case::defaults`
   with `pruning: Some(Pruning::Off)` must give a different checksum on both cases. One with
   `diagonal_tolerance: Some(DiagonalTolerance::Fmm)` must give a different checksum on the
   complex case. If 30 + 3i does not reach the form's levels on a small tree, the case moves to the
   smallest k and N that do; the record names the choice. Both Yukawa and complex k take their
   degree terms by the library's rule (`degree_rule: None` in both constructors), so the identity
   holds them too.
   No public API, no default and no convention changes.

## Tests that prove it
- (3) `check_defaults`: `Case::defaults`' checksum equals `HelmholtzFmmBuilder::new`'s with nothing
  else set, at k = 30 + 0i (as now), at the complex case and at the Yukawa case. Each new case's
  errors are within ε of the f64 direct sum (`Oracle`). The sensitivity assertions above show the
  check can fail: a `Case::defaults` with the old pruning or tolerance gives other bits. The cost of
  the new cases at opt-level 1 and 0 goes in the record.
- (1) CI green on the PR with every job on the pinned version: each job's "rustc --version" line
  (or the action's log) shows it. Locally `rustc --version` inside the tree shows the pin.
  `bash -n` and `shellcheck` on both `env.sh` and `setup.sh`. Sourcing each `env.sh` with the
  setup flag from the root, and from another directory through `setup.sh`'s path, gives the
  version. Kathleen and locust: `remote.sh 'rustc --version'` after `sync.sh` (login node, light)
  shows the pin.
- (2) The new step passes locally (run on `main` 6b26aff1 on 2026-12-08: clean, 59 s warm on the
  M6) and on the PR's `run-tests-kernels`.

## Checks
`/verify` on the branch (fmt, Clippy default and workspace all targets, tests at opt-level 1 and
the MPI list as it selects, docs, licence check, `shellcheck`). Validate's "Before finishing":
`cargo clippy -p tetraleaf-validate --all-targets -- -D warnings`, `RUST_MIN_STACK=8388608 cargo
test -p tetraleaf-validate --test helmholtz_accuracy`, and the `--features cpu` Clippy.

## Machine runs
No timings. Kathleen and locust: `sync.sh`, then `remote.sh 'rustc --version'` on the login node or
the shared node, which shows the pinned toolchain through `env.sh`. With the pin at 1.99.0 nothing
is installed there. At another version, `setup.sh` installs it (downloads only).

## Constraints and risks
- Constraint 1: Laplace's code is not touched (CI files, scripts, a validate test). With the pin at
  the machines' 1.99.0, no timed machine's compiler changes, so every timing on record stays
  comparable. At 1.100.0 the code generation of Kathleen, locust and the M6 would change with the
  bump (code placement moves host times ±5–13 %). CI would then check one version back from its
  floating stable; Clippy on 1.99.0 is clean on `main` today (every local check runs there).
- A pin adds a step to every CI job (reading the toml) and changes the cache keys only if the
  version changes. At 1.99.0, CI's `cachekey` changes once from 1.100.0's: one cold run of each
  job, about 25 minutes for `run-tests` (its limit is 45).
- rustup ≥ 1.28 no longer installs a toolchain file's toolchain implicitly on every command (only
  through `rustup toolchain install`, or auto-install on use). The action installs it in CI, and
  `setup.sh` on the machines.

## Pending runs
None yet.

## Open questions
1. **The version to pin** (asked at the plan, since it adds a pin): 1.99.0, the toolchain of
   Kathleen, locust and the M6 (recommended: no timed machine changes; CI moves one release back),
   or 1.100.0, CI's current stable (the machines rebuild on it; their earlier timings were on
   1.99.0). Signed off 2026-12-08, the user at the plan: "1.99.0 (Recommended)".
