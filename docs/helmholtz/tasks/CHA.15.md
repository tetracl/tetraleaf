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
   holds them too. (As run: three cases, larger than these; "Results" below.)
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

## Results

### (3) The cases (2026-12-08, the M6, opt-level 1, temporary sweeps in the test, removed)
- 30 + 3i, as the roadmap suggested, reaches neither setting. The identity held, but W1n 3000
  at 30 + 3i prunes no level, and 3,000 points under the library's leaf size give three levels,
  all near field (errors about 10⁻¹²).
- Pruning starts at the coarsest occupied leaf level and changes bits only once it reaches a
  level with V pairs (level 2 at the earliest). At ε = 10⁻⁶ the library's leaf is 128 points on
  NEON and 256 on x86 (`default_max_points_per_leaf`), so that takes a deep tree.
- NEON: W1 at 60 + 300i (28,648 points) pruned levels 0–2 and changed bits, and W1n 3000 at
  60 + 20i changed bits under the form tolerance (no form classes; the change came through the
  term at ε_l).
- x86, emulated on the M6 by naming x86's leaf size (256), `v_costs_for`, `wx_costs_for` and
  `diagonal_costs` of AVX-512 and of AVX2 (the self-review's finding): both NEON cases failed.
  W1n 3000 at 60 + 20i had no V pairs, and W1 at 60 + 300i pruned only levels 0–1.
- The candidates, under NEON (native) and both x86 emulations alike:

  | Case | form tolerance changes bits | pruning changes bits | pruned levels | three runs at opt-level 1 |
  | --- | --- | --- | --- | --- |
  | W1n 20,000, 100 + 10i | yes (x86: 27 form classes on level 2; NEON: none) | no | 0 | 2.1–2.5 s |
  | W1n 50,000, 60 + 300i | no | yes | 0–2 (V pairs on 2) | 3.1–3.5 s |
  | W1n 50,000, κD = 300 (Yukawa) | no | yes | 0–2 (V pairs on 2) | – |
  | W1n 20,000, 60 + 20i; W1n 20,000, 100 + 20i; W1n 50,000, 60 + 20i | no | no | 0–1 | – |
  | W1n 50,000, 100 + 10i; W1n 50,000, 150 + 10i | yes | no | 0 | 4.6–5.5 s |

- Chosen, the smallest of each kind that reaches its setting on all three: the form tolerance
  at W1n 20,000, 100 + 10i; the complex pruning at W1n 50,000, 60 + 300i; Yukawa at W1n 50,000,
  κD = 300 with real charges. Each holds `Case::defaults` to `HelmholtzFmmBuilder::new` bit for
  bit, within ε. The pruning cases assert that a pruned level holds V pairs. The failure
  messages name the ISA, the pruned levels, the form classes and the V pairs.
- For the cost (below), each case runs at 200 samples and shares one problem and oracle between
  its runs. The complex cases run without gradients; neither setting reads them, and the sweep was
  repeated in that configuration, with the same result on all three classes.
- Yukawa keeps its gradients. Without them, pruning at κD = 300 changed no bit although it
  pruned level 2 with its V pairs: at that damping the pruned far field's potentials round away,
  and only the gradients carried bits.
- The damping factor: the library's default (`DEFAULT_DIAGONAL_DAMPING`, S6) is also
  `Case::new`'s, so no case can show it by bits. `check_defaults` asserts it on the row
  (unchanged).
- A slip of G2's kind fails the check (the M6, opt-level 1). `Case::defaults` with `pruning:
  Some(Pruning::Off)` failed at 60 + 300i, and with `diagonal_tolerance:
  Some(DiagonalTolerance::Fmm)` it failed at the tolerance case, in both the first cases and
  the final ones: "Case::defaults is not the library's defaults at k = …".
- The cost, the M6, `helmholtz_accuracy` with and without the call:
  - Opt-level 1, as CI runs it: the final check adds 4.2 s (39.3 s → 43.4 s). The first version
    added 7.3 s (38.3 → 45.5 s, load 2.2–2.5).
  - Opt-level 0, the first version: 590 s → 752 s (+27 %, load 2.0–2.7).
  - Opt-level 0, with one oracle at 200 samples (gradients on): 726 s (+23 %).
  - Opt-level 0, the final version: not measured cleanly. Its run took 1,075 s while the
    machine's load rose from 7 to 26 from other work. It does less work than the 726 s version.
  - The executable was 385 s at opt-level 0 at CH2.2b3b; it had grown to 590 s before this task.
  - These cases are larger than the crate's rule of about 3,000 points (`tetraleaf-validate/CLAUDE.md`,
    "Tests"): pruning needs a tree deep enough to prune a level with V pairs under x86's 256-point
    leaves.

### (1) The pin
- `rust-toolchain.toml` at 1.99.0. On the M6, `rustc --version` in the tree gives 1.99.0
  ("overridden by rust-toolchain.toml"), with `stable` at 1.100.0 installed beside it.
- Both `env.sh` read the file under bash and POSIX sh, both from the root and through
  `setup.sh`'s `TETRALEAF_REPO_ROOT`. Sourced from another directory, they fail with a message
  (status 1).
- `tools/bench/run.sh`, `tools/fftw/probe.sh` and `tools/scaling/run.sh` source
  `gh200/env.sh` with `TETRALEAF_REPO_ROOT` and stop on failure; `jobs/lib.sh` stops if
  `kathleen/env.sh` fails (self-review).
- `shellcheck`: the same findings as `main` (5 on the env and setup scripts, 11 on the callers).
- Kathleen (login node, after `sync.sh` of 74b1b05a): `remote.sh` gives `RUSTUP_TOOLCHAIN=1.99.0`
  and `rustc 1.99.0 (b940084d7 2026-09-28)`.
- locust (same): 1.99.0, with rust-lld's `gcc-ld` path on the pinned toolchain present.
- The weekly `run-dependency-checks` now installs `cargo-upgrades` at 3.1.0 (`--locked`,
  `CARGO_UPGRADES_VERSION`), so a newer release cannot need a newer compiler than the pin
  (self-review).

### (2) The type-check
`cargo check -p tetraleaf-validate -p tetraleaf-bench --all-targets --features cpu`: clean on
`main` and on the branch (16 s warm on the M6). `cargo clippy -p tetraleaf-validate --all-targets
--features cpu -- -D warnings`: clean. The job's time on the PR's run is in the PR.

## Pending runs
CI on the PR: every job on 1.99.0, `run-tests-kernels`' time against its 40-minute limit, and
`check_defaults_damped` on the x86 runner (the emulation's claim).

## Open questions
1. **The version to pin** (asked at the plan, since it adds a pin): 1.99.0, the toolchain of
   Kathleen, locust and the M6 (recommended: no timed machine changes; CI moves one release back),
   or 1.100.0, CI's current stable (the machines rebuild on it; their earlier timings were on
   1.99.0). Signed off 2026-12-08, the user at the plan: "1.99.0 (Recommended)".
