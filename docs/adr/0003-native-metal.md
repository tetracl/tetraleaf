# ADR-0003: Run the Metal backend on CubeCL's native runtime

Status: Accepted
Date: 2026-12-27
Decision issue: #486
Raised by: tetraloma ADR-0105 (tetracl/tetraloma#432), and the trial in #485

## Context

[device-path.md](../design/device-path.md) decision 10 keeps the feature
`metal` on wgpu with the MSL compiler. It allows a switch to CubeCL's native
runtime (`metal-native`) only if wgpu's math mode breaks the r² = 0 argument
of [CONVENTIONS](../CONVENTIONS.md) §3.13. That has not happened. What has
changed is what else is known about that path.

1. **Fast math gives wrong results without an error.** wgpu sets no math
   mode, so Apple's default, fast math, applies. In tetraloma it dropped a
   term of a sum and the Jacobians were wrong. No wrong result is known in
   tetraleaf, but fast math has already broken an identity here: a first
   version of a P2L kernel failed `dipole_invariance_and_order` on Metal
   ([CH7.5f](../../tetraleaf-validate/results/helmholtz-ch7-5f.md) §5).
2. **The native runtime passes.** It compiles with safe math. In the trial
   (#485: main at `6879f88b`, CubeCL 0.11.4, M3 Max, macOS 27.3) all kernel
   and exec tests and `device_ranks` at 2 ranks passed in release, and the
   Metal tests passed with debug assertions. No tolerance was changed.
3. **Its arithmetic is closer to IEEE.** From the spike `device-arith` in f32,
   largest errors over [1, 4), exhaustively:

   | | native | wgpu |
   | --- | --- | --- |
   | `sqrt`, division, `recip` | correctly rounded | 1.783, 2.257, 1.285 u_T |
   | `inverse_sqrt` | 1.000 u_T | 1.500 u_T |
   | `1 / sqrt(x)` | as written, 1.500 u_T | the bits of `inverse_sqrt` |
   | `(x + b) − x` | as written | simplified to b |
   | subnormals | flushed | flushed |
   | lone product feeding a sum | fused by cubecl-opt | fused by cubecl-opt |

   The coincident-pair rule holds on both for all 209,303 adversarial and
   216,000 random pairs.
4. **Three behaviours differ.**
   - Without a GPU, opening the default device panics inside CubeCL, where
     wgpu gives `NoDevice`. Looking up the first integrated GPU before
     opening restores the error (run in the trial).
   - A timing window waits for the GPU at both ends but still reports device
     timing (read in the source), so `Counters::syncs` is too low. An inner
     window also replaces the outer one: with `KindTiming::Device` and
     `device_timestamps` both on, the stage groups read 0 ms (measured).
   - A host write waits for the work queued before it (read in the source).

## Options

1. **Keep the design as written.** No work. Kernels stay exposed to a
   compiler mode that can drop terms silently, and every new kernel has to be
   written around it.
2. **Support both runtimes.** Two Metal paths to test, document and explain,
   one of which can be silently wrong.
3. **Move `metal` to the native runtime and drop wgpu.** One path with safe
   math. Metal output bits change once. The layouts and leaf sizes were tuned
   on wgpu, and the effect on speed is not known.

## Recommendation

Option 3, with these rules.

1. **Names.** The feature `metal`, `Backend::Metal` and `BackendKind::Metal`
   keep their names, and so do the check commands. The CubeCL pin stays.
   There is no wgpu fallback and no second feature.
2. **Opening.** `Device::open` looks for a GPU before it creates the client
   and returns `NoDevice` if there is none. The check for a WGSL fallback
   goes, because that fallback no longer exists. macOS 15 is the minimum, as
   the runtime compiles for MSL 3.2.
3. **Timing.** On Metal every window counts two syncs. Windows still report
   device time. With `KindTiming::Device` on, Metal opens no stage windows
   and `StageTimings::device` is `None`. CUDA does not change.
4. **Uploads.** `Counters::syncs` does not count the wait inside a host
   write. The documentation says that it waits on Metal.
5. **Kernel rules.** The rules and contracts of CONVENTIONS §3.13 stay as
   strict as they are. Only the measured description of Metal changes, with
   no change of `CONVENTION_VERSION`, fixtures or tolerances.
6. **Output bits.** Metal f32 outputs may change once, with the task's pull
   request. Host and CUDA outputs stay the same bit for bit.
7. **D9.** Only the GH200 device rows run. The host rows are exempt for this
   task, because host builds contain no CubeCL.
8. **Tuning.** Metal layouts and leaf sizes stay as they are. They affect
   speed, not correctness, and the Mac is not a timing machine. Tuning caches
   are keyed by the compiler name, so files from wgpu are not read.

The maintainer answered three questions on the plan for this change on
2026-12-27, in a session. The answers are the basis of rules 1, 3 and 7:

| Question | Answer (maintainer's words) |
| --- | --- |
| Drop wgpu completely, or keep an opt-in `metal-wgpu` feature? | "Yes, drop wgpu completely." |
| May stage times on Metal be reported as unavailable when `KindTiming::Device` is on? | "yes." |
| Is D9 needed? Suggested: only the GH200 device rows, with the exemption written into the ADR. | "as you recommend" |

**Not known:** the speed on Metal, any other Mac or macOS version, and how far
the Metal output bits move. CUDA was not run in the trial.

## Changes if accepted

- Design sections, in this pull request after acceptance:
  - [device-path.md](../design/device-path.md) decision table and §16,
    question 10, and §17.1, row "Metal runtime": the native runtime, by this
    ADR.
  - §1.2: a new fact F37 on the native runtime (opening, math mode, windows,
    host writes, MSL 3.2), and a note that F4, F6, F10, F12–F14, F16 and F23
    describe wgpu, which tetraleaf no longer uses.
  - §3.1: how `Device::open` opens Metal, the end of the WGSL check, and the
    example line of `DeviceInfo`.
  - §3.4: `metal` is `cubecl/metal-native`.
  - §5.1 and §5.3: the native runtime and safe math.
  - §8.2 and §8.3: host writes and timing windows on Metal, rules 3 and 4.
  - §9.2: the rows on contraction, division and reassociation for Metal.
  - [design.md](../design.md) and [roadmap.md](../roadmap.md): none.
- [CONVENTIONS](../CONVENTIONS.md) §3.13 "Device kernels", in the task's pull
  request:
  - "Metal through wgpu-msl (f32)" becomes "Metal through CubeCL's native
    runtime (f32)", with CubeCL 0.11.4 and the date of the measurement.
  - The Metal column of the table becomes: `sqrt`, division, `recip`
    "correctly rounded (measured)"; `inverse_sqrt` "≤ 1.0 u_T; 1 / √x as
    written, ≤ 1.5 u_T"; contraction "`InstCombinePass`; no further fusion
    observed"; subnormals "flushed in f32"; simplification "cubecl-opt's
    folds".
  - "(x + b) − x → b on Metal" becomes "(x + b) − x → b on Metal through
    wgpu, which tetraleaf used until ADR-0003". The rule that follows from it
    stays.
  - The largest dipole errors on Metal are measured again.
- Interfaces and tests:
  - No signature changes. `DeviceInfo::compiler` reads `metal` instead of
    `wgpu<msl>`.
  - New or changed tests: `NoDevice` without a GPU, the compiler name, the
    syncs of windows on Metal, and `StageTimings::device` being `None` with
    `KindTiming::Device`.
- Plans and tasks affected: [M2](../plans/M2.md). T2 refuses a Metal context
  that is not from the native runtime, and T4 refers to the native runtime's
  alignment instead of wgpu's. Tetrabridge's own GPU tests use wgpu and need
  the same switch in that repository before M2.T0.
- New task: **Native Metal runtime**, outside a milestone and before M2.T0.
  It covers the feature, `Device::open`, the timing rules, the three spikes,
  CONVENTIONS as above, the module documentation, the crates' `NOTES.md`,
  `cubecl-upstream.md`, and the comment on Metal in the CI workflow. That
  comment is its only change to a workflow. Acceptance:
  - the full tier passes, and the Metal suites pass in release and with debug
    assertions, with no tolerance changed;
  - host and CUDA outputs equal main's bit for bit;
  - the GH200 device rows of D9 pass;
  - a `metal` build contains no wgpu crate.

## Decision

> "I accept ADR-0003 as written, please apply it"
>
> — Maintainer, 2026-12-27 (said to the agent in a session). Option 3 applied as written.
