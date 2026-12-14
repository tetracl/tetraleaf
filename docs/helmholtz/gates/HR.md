# HR gate: RLST's FFTW interface and its adoption

Date: 2026-12-14. Run with H0's and H8's in one `/milestone-gate HR H0 H8` (the roadmap's "The plan to H9.G",
decision 10), on `main` at 28debd14 (#352), branch `tbetcke/h-hr-h0-h8-gate`. The review passes, the CI record, the
spikes' build and the questions are shared with H8's report: `docs/helmholtz/gates/H8.md` §1.3, §5 and §7 (review
`docs/reviews/2026-12-14-H8.md`).

**Gate** (roadmap): tetraleaf on RLST 0.12 with Laplace unchanged; the FFTW of every machine recorded; the optional
FFTW wrapper of the φ step behind its feature. Amended 2026-12-12 (the plan to H9.G, decision 5, under D7): the wrapper
is CH4.6b's, off the list, and no part of this gate.

## Summary

Every condition of the amended gate is met; nothing remains open in HR. The proposal's own HR rows (§10 CHR.1, CHR.2)
are met as written, with the fallback never taken. CHR.3 (the FFTW wrapper) closed unrun into CH4.6b, off the list, by
D7 as amended on 2026-12-12; S9 measured FFTW at 0.04–0.25× and rustfft at 0.05–0.32× the product's φ step, and the
product's FFT is about 1–2 % of a run (CH4.1a), so the optional back ends stay off the list.

## 1. Gate conditions and evidence

| Condition | Evidence | Status |
| --- | --- | --- |
| RLST's FFTW rework (CHR.1) | RLST 0.11.0 (2026-10-25) and 0.12.0 (2026-10-26), upstream | met |
| tetraleaf on RLST 0.12 (CHR.2) | #125 (2026-10-27), `tetraleaf-validate/results/helmholtz-chr-2.md`; `rlst = "0.12.0"` in the root `Cargo.toml` and `tetraleaf-octree/Cargo.toml`, `Cargo.lock` 0.12.0 at 28debd14; green-kernels' `[patch]` on 0.10.2 in the spikes' workspace alone | met |
| Laplace unchanged (constraint 1, D9) | CHR.2 report §2: 48 full outputs byte for byte; D9 within noise on the M3 Max, locust (host and CUDA) and Kathleen f64, Kathleen f32 2.0–3.4 % faster (passes, one-sided) | met |
| No GPL crate in the default graph | `run-licence-check` (`cargo deny --locked check licenses`) green on all 43 `run-tests` runs on `main` since 2026-12-08 | met |
| The FFTW of every machine recorded (CHR.4) | #127, `tetraleaf-validate/results/helmholtz-chr-4.md`; `tools/{m3max,m6,gh200,kathleen,dps31,ci}/machine.md` each record FFTW (`tools/fftw/probe.sh`); RLST's `fftw_system` tests, `fftw_determinism` included, pass on each machine of CHR.4 | met |
| `cargo upgrades` no longer reports `rlst` | the weekly `run-dependency-checks` of 2026-12-11 (run 48806622980): green, no `rlst` line | met |
| The spikes build on the pin | `cargo check --all-targets` in `spikes/` and in `spikes/fft-plans/` at 28debd14 on the M6, 2026-12-14: both exit 0, no warning (H8.md §1.3) | met |
| The FFTW wrapper (CHR.3) | closed unrun 2026-12-12 into CH4.6b (D7 as amended); no part of the gate | not required |

No task of HR has a pending run. The decisions HR prepared: D7 (signed off 2026-11-26, amended 2026-11-26 and
2026-12-12), D13 withdrawn, D14 closed.

## 2. What remains

Nothing in HR. Off the list and outside the gate: CH4.6b (the FFTW back end of the φ step, with CHR.3's wrapper, tests
and CI job), under D7.

## 3. Measured against the proposal

§10's CHR.2 expected the move with no source change and Laplace bit for bit, and named a fallback to 0.10.2: the move
needed no source change, and the fallback was not taken. §6.7 expected FFTW and rustfft to be faster than the product
per φ step; S9 confirmed it (0.04–0.32×), and CH4.1a showed why it matters little (the FFT about 1–2 % of a run). No
correction proposed.

## 4. Question

One, in H8.md §7: close HR as above, with CH4.6b staying off the list (recommended).

**Signed off 2026-12-14** (the user: "Close all three (Recommended)", "Apply C1–C4 (Recommended)", "Accept all (Recommended)", "Keep CH9.1d off (Recommended)"): closed.
