# ADR-0002: Accept Tetrabridge contexts and borrowed GPU buffers in tetraleaf-kernels

Status: Accepted
Date: 2026-12-22
Decision issue: #482
Raised by: Tetrabridge interoperability design

## Context

[Device::open](../../tetraleaf-kernels/src/device.rs) chooses CUDA device
zero or the default Metal device and gives each opening a fresh owner ID.
[DeviceSlice](../../tetraleaf-kernels/src/buffer.rs) borrows a concrete
Tetraleaf allocation. A foreign buffer on the same GPU therefore cannot
pass the existing checks. Simply dropping those checks risks submitting
incompatible handles. The [movement kernels](../../tetraleaf-kernels/src/movement.rs)
already support offsets, making a range exchange a useful first test.

The Laplace output gather uses f64 scaling and the Helmholtz path uploads
a source store. Exchanging a buffer does not resolve either numerical path.

## Options

1. Keep the design as written. Callers must supply their own interop code
   or stage data through host memory. No dependency changes are needed.
2. Adopt a shared context and borrowed ranges behind an optional adapter.
   This adds version coordination and access checks while preserving
   internal storage and independent kernel implementations.
3. Replace both owning buffer implementations with one allocator. This
   couples padding, aliasing and memory budgets before exchange is tested.

## Recommendation

Choose option 2. Keep Device::open and the existing owner checks for internal buffers. Add a checked external context and borrowed input/output path for a movement kernel. Validate a nonzero offset and reject incompatible contexts and overlapping writes before launch. Full FMM residency is separate.

## Changes if accepted

- Design sections: append §10 to [design.md](../design.md) for borrowed
  GPU ranges and amend [device-path.md](../design/device-path.md) §§3–4
  for compatible binding and residency. Keep §3 of the main design intact.
- Interfaces and tests: add an opt-in Device::from_context(&Context)
  in tetraleaf-kernels. Add a checked gather entry point accepting
  BufferView<T>, an internal validated IndexSlice and BufferViewMut<T>.
  Preserve Device::open, internal check_owner, precision refusal, counters
  and the CubeCL-free tetraleaf-exec API. Reject overflow before u32
  conversion. Test rejection before launch for foreign context and
  overlapping writes. Test offset 3, length 17, sentinel 777, empty
  ranges and an exact reverse permutation on Metal and CUDA.
- Plans and tasks affected: no existing M1 task changes. Add M2 to
  [roadmap.md](../roadmap.md) after the Tetrabridge M1 interface is
  available. Use a standalone producer so Tetraloma M26 is independent.
- New tasks: check dependency isolation and a single CubeCL runtime,
  attach a context, add validated movement bindings, run the offset and
  alias tests, then measure zero adapter uploads and downloads with the
  Tetrabridge M2 fixture. Leave full FMM residency to a later decision.

## Decision

> "I accept option 2 of the Tetrabridge ADR."
>
> — Maintainer, 2026-12-22 (said to the agent in a session). Option 2 applied.
