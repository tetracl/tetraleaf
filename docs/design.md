# tetraleaf design

## 1. Purpose

tetraleaf evaluates potential and gradient fields for large point sets.
The [Laplace design](design/laplace-fmm-plan.md) and
[Helmholtz proposal](design/helmholtz-fmm-proposal.md) describe the methods.
This index gives stable section numbers to the contracts used by the
[roadmap](roadmap.md). The [workspace map](design/workspace-structure.md)
explains how the crates fit together.

## 2. Glossary

- N counts points. D is the domain diameter, k the wavenumber and ε the
  requested relative error. A level may require a smaller tolerance εₗ.
- W1 is a quasi-uniform sphere, W2 a sphere with a denser polar cap, W3 a
  uniform cube and W4 a Laplace benchmark distribution. See the
  [workload definitions](../tetraleaf-validate/src/helmholtz_workloads.rs).
- M2L translates multipoles into local expansions. RCR rotates, translates
  along an axis and rotates back. The waves use an exponential expansion.
  The form uses a diagonal representation. The waves resolve degree p_w
  with a quadrature precision class called iprec.
- A layout R × T uses R MPI ranks with T threads each. A node is a shared
  memory domain. D9 compares Laplace performance against a repeated baseline.

## 3. Conventions

[CONVENTIONS](CONVENTIONS.md) specifies basis, phase, indexing, units,
storage and scaling. Geometry uses f64 coordinates and integer box keys.
The operators accumulate in a fixed order. Apply the output scale once.
For fixed inputs, settings and hardware, thread scheduling and partitioning
must preserve every output bit. All ranks agree on errors before the next
collective, including ranks without points. Keep backend precision refusals
explicit. Use the direct sum and the relative ℓ₂ norm of proposal §9.1 for
accuracy checks. Check performance from saved measurements outside Rust
unit tests. A missing measurement cannot pass a comparison.

## 4. Distributed construction and memory

### Purpose

Share point routing, partitioning and timing between both FMMs while
preserving the operators' separate near rules and cost models.

### Interface

The [Laplace builder](../tetraleaf-exec/src/fmm.rs) and
[Helmholtz builder](../tetraleaf-exec/src/helmholtz/fmm.rs) retain these
signatures, respectively.

```rust
pub fn build<'o, C: CommunicatorCollectives>(
    &self, sources: &[[f64; 3]], targets: &[[f64; 3]], comm: &'o C,
) -> Result<Fmm<'o, T, C>, FmmError>

pub fn build<'o, T, C>(
    &self, sources: &[[f64; 3]], targets: &[[f64; 3]], comm: &'o C,
) -> Result<HelmholtzFmm<'o, T, C>, HelmholtzFmmError>
where T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives
```

### Behaviour and invariants

- Verify the work counts, fitted costs, architecture selection, Yukawa
  constants and NEON diagonal cache term against CHA.7d1–d5. Use
  `level_counts(&self) -> Vec<LevelCounts>` and
  `level_costs(&self, costs: &HelmholtzCosts) -> Vec<LevelCosts>`.
- The shared cut in [pipeline.rs](../tetraleaf-exec/src/pipeline.rs)
  can change the owner of a box. Node routing, the work cut and timing
  must preserve the direct route's output at 1, 2 and 4 ranks. Check W1
  at kD = 500 on 10, 20, 40 and 80 ranks as in CHA.7e2.
- For the [group C](../tetraleaf-validate/results/helmholtz-group-c.md)
  drift comparison use W3, N = 10⁶, kD = 200, ε ∈ {10⁻⁶, 10⁻⁸}, four
  builds per process at 1 × 40 and 2 × 20. Compare page placement and
  evaluation drift after pool first touch against one rank per socket.
- Compare the one-rank CUDA build at 1 × 72 to
  [group B §3](../tetraleaf-validate/results/helmholtz-group-b.md) and
  CH7.6. Keep MPI outside pool threads. Measure routes, plan and octree
  separately before attributing any change to the device. Single-rank GPU
  builds may parallelise Morton key encoding via `pooled_keys` in
  [build.rs](../tetraleaf-exec/src/helmholtz/fmm/build.rs) while leaving
  [pipeline.rs](../tetraleaf-exec/src/pipeline.rs), Laplace and multi-rank
  routing unchanged (ADR-0001).

### Out of scope

New public builders, a replacement octree or a different MPI threading contract.

## 5. Accuracy and translation choices

### Purpose

Resolve the sparse complex-k case and choose a translation at matched
accuracy, accounting for the cost of sharing tables and batching work.

### Interface

The [Helmholtz facade](../tetraleaf-exec/src/helmholtz/fmm.rs) keeps
`pub fn evaluate(&mut self, charges: &[Charges<'_, T>]) -> Result<Output<T>, HelmholtzFmmError>`.
Explicit choices remain available as comparison paths.

### Behaviour and invariants

- [CH2.3j §5](../tetraleaf-validate/results/helmholtz-ch2-3j.md) defines
  the stress case W1, N = 10⁵, 2 points per leaf, kD = 30 + 1000i.
  Test ε ∈ {10⁻⁸, 3·10⁻⁸} at the 1,000 samples and over all targets.
  A precision above iprec 3 must meet ε in both gradient norms to claim
  support. Otherwise quantify the limit and explain why the quadrature
  cannot be adopted.
- At iprec 3 and p_w ≥ 41 compare waves and form at the same resolving
  degree as [CH4.3b2a](../tetraleaf-validate/results/helmholtz-ch4-3b2a.md).
  Include W3 at N = 10⁶, kD = 500, ε ∈ {10⁻⁷, 10⁻⁸}, at 1 × C and
  C × 1 for C = 40 (AVX-512) and 72 (NEON). Recheck the choice after
  sharing wave tables. Repeat the [group C ranks stage](../tools/helmholtz/tasks/group-c-runs.sh)
  at 1 × C, 2 × (C/2), 4 × (C/4) and C × 1 on each system. At
  kD = 500 compare W3 (10⁶ points, ε = 10⁻⁸) and W1 (ε ∈ {10⁻⁶, 10⁻⁸})
  with one copy per node and private copies using identical settings.
- For RCR compare W1 level 2 at kD = 500, p = 131 with one core and
  the S6 prototype. Target at least 70% parallel efficiency. Explain a
  shortfall. Bound each new FMM error by 1.1 times its reference run
  and preserve bit identity between equivalent RCR implementations.
- Compare each of 8 vectors with an independent single-vector evaluation
  for `v8-w1-500` and `v8-w3-100` at ε ∈ {10⁻⁶, 10⁻⁸}, as in
  [CH9.2](../tetraleaf-validate/results/helmholtz-ch9-2.md). Account
  for modes, merges, shifts, sums, conversions and products individually.

### Out of scope

A general extension of the accuracy range, changes to Laplace arithmetic
or relaxed determinism.

## 6. Leaf selection

### Purpose

Compare build cost and evaluation cost together before changing defaults.

### Interface

Keep `pub fn max_points_per_leaf(mut self, max_points_per_leaf: usize) -> Self`
as an explicit override on the Helmholtz builder.

### Behaviour and invariants

- On NEON compare 128 and 256 points per leaf for build plus one evaluation
  over [CH4.0d3](../tetraleaf-validate/results/helmholtz-ch4-0d3.md) and
  group C §10 (W1 and W2 at kD ∈ {250, 500, 1000}). Identify calibrations
  that assume 128 before recommending a rule by kD.
- On CUDA compare W1, W3 and W4 (cube and clusters) at 10⁵, 10⁶ and
  10⁷ points. For W2 the generator replaces the cap with a denser one.
  Use `w2:62387`, `w2:623875` and `w2:6238748` for 99,999, 1,000,000
  and 10,000,000 points respectively. The smaller of the two nearest
  counts keeps the first case inside the full-error check.
- Use the group B §5 forward and reverse sweep at ε = 10⁻⁶ with
  64, 128, 256, 512 and 1024 points per leaf. Use W1 and W2 at kD = 500
  and W3 at kD = 200 for each size above.
- For confirmation use the nine group B §5 cases from the
  [comparison matrix](../tools/helmholtz/ch9-1-matrix.txt) with the three
  fixed counts per workload above. Use complex charges at kD ∈ {100, 500}
  for W1 and W2, {100, 200} for W3 and 10 for both W4 distributions.
  Include W1 complex dipoles at kD = 100. Test each at ε ∈ {10⁻³, 10⁻⁶}
  for 54 comparisons. Use three fresh launches per side in A B B A A B
  order, A the default and B the candidate. For each case divide B's
  median evaluation time by A's median. Use A's range divided by its
  median for relative noise. Require the median fractional gain across
  cases to exceed the median relative noise and every ratio to be ≤ 1.03.
  Check ε on changed cases at the samples and, for N ≤ 10⁵, over every
  point. Record build cost separately. See the
  [group B decision rule](helmholtz/tasks/group-b.md#decision-rules-stated-before-the-runs).

### Out of scope

Changing explicit overrides or tuning on the development machine.

## 7. Protected paths

| Path | Invariant | Check |
| --- | --- | --- |
| `docs/CONVENTIONS.md`, `tetraleaf-math/src/lib.rs` | Formulas, layouts and version agree | `cargo test -p tetraleaf-math --test convention_version` and fixture tests |
| `tetraleaf-*/fixtures/`, `tetraleaf-test-support/src/` | Reference values and seeded draws | Compare with main and run workspace tests |
| Laplace and shared paths in `tetraleaf-*/src/` | Identical bits, table formats and compile-time dispatch, performance within baseline spread | Proposal §2 constraint 1, MPI comparisons and [D9](../AGENTS.md#measurement), including C3S.4 at ≥90% of the spike |
| `tetraleaf-exec/src/`, `tetraleaf-plan/src/` | Fixed settings give identical outputs across layouts | [MPI suite](../.github/scripts/run-mpi-tests.sh) and §4 |

## 8. Documentation

Module docs describe the algorithm, its assumptions and invariants. Keep
history in the design records and reports. Check every workspace crate's
`src/` module docs and private comments for dates, benchmark timings and
superseded rules. Retain mathematical constants, algorithmic time limits,
safety arguments and explanations of constraints.

## 9. Open questions

Both M1 open questions are closed empirically (ADR-0001):

- **Sparse complex-k quadrature:** Retain `iprec 3` and document the measured
  gradient limit; raising radial precision to `iprec 4` or tightening angular
  counts alone does not satisfy both gradient norms at ε = 3·10⁻⁸
  ([CH6.1j](../tetraleaf-validate/results/helmholtz-ch6-1j.md)).
- **Performance changes evaluated in M1:** Adopted: high-degree `iprec 3` wave
  units ([CH4.7d](../tetraleaf-validate/results/helmholtz-ch4-7d.md)), per-node
  plane-wave table sharing under `NodeTables::Auto`
  ([CH8.10](../tetraleaf-validate/results/helmholtz-ch8-10.md)), 1-rank GPU
  `pooled_keys` Morton encoding
  ([CH7.10](../tetraleaf-validate/results/helmholtz-ch7-10.md)), and two-column
  wave pairing ([CH9.3](../tetraleaf-validate/results/helmholtz-ch9-3.md)).
  Defaults retained: pool first touch (recommend one rank per socket,
  [CH4.3g](../tetraleaf-validate/results/helmholtz-ch4-3g.md)), NEON 128 leaf
  default ([CH4.7e](../tetraleaf-validate/results/helmholtz-ch4-7e.md)), CUDA
  128 leaf default ([CH7.9a](../tetraleaf-validate/results/helmholtz-ch7-9a.md)),
  and current RCR path (diagonal form handles eligible classes and 1-core RCR
  efficiency is below 70%,
  [CH4.0l](../tetraleaf-validate/results/helmholtz-ch4-0l.md)).

See the [decision index](adr/README.md) for amendments.

## 10. Borrowed GPU contexts and buffer ranges (ADR-0002)

### Purpose

Allow [tetraleaf-kernels](../tetraleaf-kernels/src/lib.rs) to attach to a
caller-supplied Tetrabridge GPU context and run validated movement kernels
directly on borrowed device buffer ranges without staging through host memory,
while preserving internal allocations, ownership checks and independent kernel
implementations. See [device-path.md](design/device-path.md) §§3–4 for
compatible binding and residency rules.

### Interface

Behind an optional Cargo feature in `tetraleaf-kernels` (off by default, so
default builds and [tetraleaf-exec](../tetraleaf-exec/src/lib.rs) remain free
of both CubeCL and Tetrabridge dependencies), add an opt-in context
constructor on [`Device`](../tetraleaf-kernels/src/device.rs) and a checked
borrowed-buffer gather entry point in
[`movement`](../tetraleaf-kernels/src/movement.rs):

```rust
impl Device {
    pub fn from_context(context: &Context) -> Result<Self, KernelError>;
}

pub fn gather_columns_borrowed<T: DeviceElement + tetrabridge::Scalar>(
    device: &mut Device,
    n: usize,
    x: BufferView<'_, T>,
    indices: IndexSlice<'_>,
    y: BufferViewMut<'_, T>,
) -> Result<(), KernelError>;
```

The bound `tetrabridge::Scalar` and the lifetimes are those Tetrabridge's views
require (ADR-0004).

The optional Cargo feature and checked gather entry point follow the
Tetrabridge M1 interface contract (`&Context`, `BufferView<T>`, an internal
validated `IndexSlice`, and `BufferViewMut<T>`).
[`Device::open`](../tetraleaf-kernels/src/device.rs), internal `check_owner`
checks on [`DeviceBuffer`](../tetraleaf-kernels/src/buffer.rs) and
[`DeviceSlice`](../tetraleaf-kernels/src/buffer.rs), precision refusal,
[`Counters`](../tetraleaf-kernels/src/device.rs), and the CubeCL-free
`tetraleaf-exec` public API remain unchanged.

### Behaviour and invariants

- **Dependency isolation and single CubeCL runtime:** Default workspace builds
  and `tetraleaf-exec` carry 0 CubeCL and 0 Tetrabridge dependencies. Enabling
  the optional adapter feature in `tetraleaf-kernels` shares a single CubeCL
  runtime version (1 version across the workspace dependency graph) with
  Tetrabridge.
- **Version coordination (ADR-0004):** The workspace manifest names
  `tetrabridge` by its public git URL and a full revision, never a branch. A new
  revision is a pull request of its own. It lists what changed in Tetrabridge's
  design §§3 to 6, updates this section through an ADR if the contract changed,
  and passes the tests of M2 on Metal and CUDA. Both repositories pin CubeCL
  exactly. Tetrabridge moves first, then one pull request here moves the CubeCL
  pins, `spikes/` included, together with the Tetrabridge revision. `llvm-sys`
  stays below 231.0.6 while CubeCL is 0.11.4.
- **Context and thread (ADR-0004):** A `Device` from `from_context` keeps a clone
  of its context and is used on the thread of that context. The borrowed gather
  returns an error elsewhere. `from_context` and the other operations do not
  check the thread, and their documentation says so. A `Device` from
  `Device::open` has no context and refuses borrowed ranges with `WrongDevice`.
- **Waiting (ADR-0004):** The borrowed gather does not wait. The caller calls
  `Context::sync` before it reuses a range. The owner of the destination finds a
  launch that failed with CubeCL's `sync_buffers` on its own handles.
- **Errors (ADR-0004):** Tetrabridge's `WrongContext` becomes
  `KernelError::WrongDevice`, and a range beyond `MAX_ELEMENTS` is `TooLarge`.
  `KernelError::Borrowed`, which exists only with the feature, carries all other
  Tetrabridge errors unchanged. Shapes that do not match panic, as in
  `gather_columns`.
- **Storage (ADR-0004):** The borrowed gather allocates no buffer and copies
  nothing but the gathered elements. Tetrabridge M2 measures this.
- **Pre-launch validation:** Before launching a movement kernel on borrowed
  ranges, `tetraleaf-kernels` checks that each borrowed buffer belongs to a
  compatible context matching `device`, rejects foreign contexts, rejects
  writes that overlap the read range on the same underlying allocation, checks
  all offsets, lengths and index bounds against overflow before `u32`
  conversion (at most `MAX_ELEMENTS = 2³¹ − 1` elements), and enforces device
  precision refusal (`UnsupportedPrecision` for f64 on Metal). Every rejected
  call launches 0 kernels, leaves `Counters::launches` unchanged, and leaves
  the output buffer untouched.
- **Empty and offset ranges:** Empty ranges succeed with 0 kernel launches and
  leave output buffers untouched. Nonzero element offsets are forwarded as
  kernel offsets without modifying elements outside the borrowed range.
- **Verification cases:** On both Metal and CUDA, verify:
  - rejection before launch (0 launches, output untouched) for a foreign
    context and for overlapping read/write ranges;
  - overflow rejection before `u32` conversion (0 launches);
  - empty ranges (0 launches, surrounding output untouched);
  - gathering an exact reverse permutation over a borrowed range at element
    offset `3` and length `17`, matching every gathered element bit for bit
    while preserving surrounding sentinel elements equal to `777` unchanged;
  - zero adapter host transfers (`Counters::uploads == 0` and
    `Counters::downloads == 0` during the borrowed gather) with the standalone
    producer of the Tetrabridge M2 fixture, copied with its revision (ADR-0004).

### Out of scope

Replacing `DeviceBuffer` or unifying allocators across crates, full FMM device
residency on borrowed buffers (deferred to a later ADR), changes to §3 or
[CONVENTIONS](CONVENTIONS.md), Laplace output-gather f64 scaling changes,
Helmholtz source-store upload changes, or coupling to Tetraloma M26.
