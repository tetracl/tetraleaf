# ADR-0004: Keep the Tetrabridge adapter in step with Tetrabridge

Status: Accepted
Date: 2027-01-01
Decision issue: #490
Raised by: the planning of Tetrabridge M2

## Context

[ADR-0002](0002-tetrabridge.md) and the plan of [M2](../plans/M2.md) date from
2026-12-22, when Tetrabridge had a design but no code. Its M1 is now finished,
and its own ADR-0001 (2026-12-31, tetracl/tetrabridge#25) changed the interface.
Nothing in this repository says which Tetrabridge revision M2 is built against,
or what happens when it changes. Compared with Tetrabridge at `943e0bf`:

1. **The signature does not compile.** [design.md](../design.md) §10 has
   `gather_columns_borrowed<T: DeviceElement>` with a `BufferView<T>`. That type
   needs Tetrabridge's sealed trait `Scalar`, which `DeviceElement` does not
   imply. With the bound `DeviceElement + Scalar` it compiles (both tried).
   Both traits cover `f32`, `f64` and `u32`.
2. **The thread rule is missing.** A Tetrabridge context belongs to the thread
   that made it. Bindings refuse other threads with `WrongThread`. Our `Device`
   may move between threads, and §10 does not mention this.
3. **Waiting is not assigned.** Tetrabridge requires completion before a
   borrowed range is reused. §10 does not say whether the gather waits.
   `Context::sync` also does not report a kernel that failed to launch.
4. **Errors are open.** Tetrabridge has seven errors. The plan asks how
   `KernelError` represents them.
5. **The milestones wait for each other.** Tetrabridge M2 needs our adapter. The
   last criterion of our M2 needs the fixture of Tetrabridge M2. Our roadmap
   says "Depends on: none".
6. **One requirement is not stated here.** Tetrabridge M2 accepts the exchange
   only if the adapter allocates no replacement buffer.

Tetrabridge's index check (`offset_as`) accepts any `u32`. Our limit of
2³¹ − 1 elements therefore still needs its own check.

## Options

1. **Keep the design as written.** No work now. T0 cannot compile the designed
   signature, and each later change in Tetrabridge is found by accident.
2. **Correct §10, pin Tetrabridge by git revision with a rule for changing it,
   fix the order of work, and copy the producer.** Some test code exists
   twice, and the copy can fall behind. Cargo must fetch the pinned
   repository even when the feature is off (tried), so CI and the remote
   machines need it once per revision.
3. **As option 2, but import the producer from a crate in Tetrabridge.** No
   copy. Tetrabridge has to keep a test crate that depends on neither consumer
   and treat it as an interface. Every change to it needs a new pin here.

## Recommendation

Option 2, with these rules.

1. **Pin.** The workspace manifest names `tetrabridge` by its public git URL and
   a full `rev`, never a branch. The first pin is at or after `07b35d1`, which
   implements Tetrabridge's ADR-0001.
2. **Changing the pin.** A new revision is a pull request of its own. It lists
   what changed in Tetrabridge's design §§3 to 6, updates §10 here through an
   ADR if the contract changed, and passes `tests/m2.rs` on Metal and CUDA.
3. **CubeCL.** Both repositories pin it exactly, so different versions do not
   resolve together. Tetrabridge moves first. Then one pull request here moves
   the CubeCL pins, `spikes/` included, together with the Tetrabridge revision.
   `llvm-sys` stays below 231.0.6 while CubeCL is 0.11.4, because that version
   does not compile with its CUDA backend (tetracl/tetrabridge#18).
4. **Order of work.** Tetrabridge M2.T0 (producer and allocation check), then
   tetraleaf M2.T0 to T4, then Tetrabridge M2.T1 and tetraleaf M2.T5 in either
   order. Tetraleaf T0 to T4 need only Tetrabridge M1, so they can also start
   before Tetrabridge M2.T0 is finished.
5. **Fixture.** T5 copies the standalone producer of the Tetrabridge M2 fixture
   and names the revision it came from. A change of the pin compares the two.
6. **Thread.** A `Device` from `from_context` is used on the thread of its
   context. The borrowed gather returns an error elsewhere. `from_context` and
   the other operations do not check it, because Tetrabridge has no public call
   for that alone. Their documentation says so.
7. **Waiting.** The gather does not wait. The caller calls `Context::sync`
   before it reuses a range. The owner of the destination finds a launch that
   failed with CubeCL's `sync_buffers` on its own handles.
8. **Devices.** A `Device` keeps a clone of its context. One made by
   `Device::open` has none and refuses borrowed ranges with `WrongDevice`.
9. **Errors.** `WrongContext` becomes the existing `KernelError::WrongDevice`,
   and a range beyond `MAX_ELEMENTS` the existing `TooLarge`. All others are
   carried unchanged by one new variant, `KernelError::Borrowed`, which exists
   only with the feature. Shapes that do not match panic, as in
   `gather_columns`.
10. **Storage.** The borrowed gather allocates no buffer and copies nothing but
    the gathered elements. Tetrabridge M2 measures this.
11. **Names.** The feature is `tetrabridge` and the entry point
    `movement::gather_columns_borrowed`, as planned.

**Not settled when this was proposed:** Tetrabridge's plan for M2 was a draft. The
task numbers in rule 4 come from it.

## Changes if accepted

- Design sections, in this pull request after acceptance:
  - [design.md](../design.md) §10, Interface: the bound
    `T: DeviceElement + tetrabridge::Scalar`, and the lifetimes
    `BufferView<'_, T>` and `BufferViewMut<'_, T>`.
  - §10, Behaviour: rules 1 to 3 as "Version coordination", and rules 6 to 10.
  - §10, Verification cases: "against the Tetrabridge M2 fixture with a
    standalone producer" becomes "with the standalone producer of the
    Tetrabridge M2 fixture, copied with its revision".
  - [device-path.md](../design/device-path.md) §3.1: the thread rule, and that
    a `Device` from `Device::open` refuses borrowed ranges. §4.1: the gather
    does not wait.
- [roadmap.md](../roadmap.md) M2:
  - "Depends on: none" becomes "Depends on: none here. Tetrabridge M1, and for
    the last criterion the producer of Tetrabridge M2."
  - The last criterion and "Runs" get the wording of §10 above. Its counts stay.
- Interfaces and tests:
  - `KernelError::Borrowed(tetrabridge::Error)`, behind the feature.
  - A3 also covers a `Device` from `Device::open` and a gather on the wrong
    thread.
  - A5 needs no allocation of 8 GiB: a CubeCL handle can state a size without
    having memory, and the call is refused before a launch (tried on a stub
    server, not on a device).
  - No acceptance test is added or renamed.
- Plans and tasks affected: [M2](../plans/M2.md).
  - T0: rules 1 and 11. T1: `llvm-sys`. T2: rules 6 (documentation), 8 and 9. T3: rules 6, 8
    and 9, and A5 as above. T4: rules 7 and 10. T5: rule 5.
  - All four open questions are answered by rules 1, 5, 9 and 11.
  - M2 has no issues yet, so none has to change.
- New tasks: none.
- In Tetrabridge, for its maintainer to decide there: a line in its `AGENTS.md`
  that a change of its design §§3 to 6 names the effect on its consumers.

## Decision

> "yes to both"
>
> — Maintainer, 2027-01-01 (said to the agent in a session). The question was
> "Do you accept ADR-0004 with option 2, and should I start on the Tetrabridge M2
> plan as drafted?" Option 2 applied as written.
