# Helmholtz CH7.5f: CubeCL 0.11.4 and cubek 0.3.1

The workspace's CubeCL pins move from `cubecl =0.11.0`, `cubek-matmul`/`cubek-std` `=0.3.0`
(Phase 5S T1s) to `=0.11.4` and `=0.3.1` (docs/helmholtz/tasks/CH7.5f.md). The roadmap named
0.11.3; 0.11.4 (2026-11-09) adds one fix, cubecl #2072 (wgpu writes on integrated GPUs, which
Metal on Apple silicon is), and the user chose it on 2026-12-12 ("=0.11.4 (Recommended)").
Run on 2026-12-12 on the M6 (CPU runtime, Metal), locust (GH200: Grace, H100) and in CI
(`ubuntu-latest`, x86_64).

**Measured** means run here and read from the output. locust is shared: each run's load is in
its log; the D9 launches are gated on an idle GPU and a quiet CPU (§7).

## Summary

- **GPU outputs bit for bit.** The device FMM on the C3.3 problems under `Auto`, `Rotation` and
  `PlaneWave`: Metal (f32 p = 3, 8) 0 of 14.4 M values differ from 0.11.0, CUDA (f32 p = 3, 8;
  f64 p = 8, 12, 18) 0 of 36 M. Every CUDA and Metal kernel test passes.
- **The CPU runtime on AArch64 changed twice** (cubecl #1833, from 0.11.1: the CPU runtime's
  LLVM pipeline runs with the host's target machine):
  1. an explicit `fma` may be split where LLVM's AArch64 loop vectorizer makes its loop an
     in-order reduction, so kernels differ from their host `mul_add` replicas, and launches of
     different shapes from each other, in the last places (up to 4.4 u_T of the largest value in
     the kernel tests; 2.6 u_T relative L2 for three vectors against one in `mpi_exec`). x86
     keeps every identity (CI). Signed off: the identities bounded on the CPU runtime on AArch64
     (the user: "Move; relax CPU-runtime bits"), CONVENTIONS §3.13 amended (the user: "apply
     the wording in this PR");
  2. one kernel, the CPU layout's P2M/P2L (`ExpandCpuKernel`), compiled about 100× slower
     (21 → 2,158 s on Grace for the same variants; the kernel suite 197 → 4,979 s). Fixed in
     `tetraleaf-kernels` on the CPU runtime alone (the user: "go with option 2, fix
     ExpandCpuKernel"): 20 s, the suite 190 s.
- **CubeCL's own notes** (`docs/design/cubecl-upstream.md`): entries 1–4 still present, 5
  changed by cubek #784 (not re-run), and a new entry 6 for (1) and (2).
- **D9** on locust's H100: §7.

## 1. The move

`Cargo.toml` and `spikes/Cargo.toml` (moved together); `Cargo.lock`: every `cubecl-*` crate
0.11.0 → 0.11.4, `cubek-matmul`, `cubek-std`, `cubek-tile` 0.3.0 → 0.3.1, `tracel-llvm-bundler`
23.1.0-3 → 23.1.0-4 (cubecl #1866), and three crates added, `cubecl-spirv`, `pliron-spirv` and
`tracel-rspirv`, in no graph the workspace builds (`cargo tree -i cubecl-spirv` with every
backend feature and `--target all`: nothing). `spikes/Cargo.lock` the same, and it gains
`tetraleaf-node`, missing since CH8.0a (a stale lock). No port: every crate compiled unchanged.
`CUBECL_VERSION` follows the pin. `cargo deny --locked check licenses`: ok. The three CubeCL
spikes (`cubecl-gemm`, `device-arith`, `download-path`): `cargo check --locked --features metal`
from `spikes/`, ok.

## 2. Device outputs against 0.11.0

A probe (not committed; T1s's method) built against each version wrote the device FMM's output
as bits: the C3.3 problems (cube, Plummer, clusters; N = 10⁵, gradients on), charge vectors 0
and 1, under `Auto` (the device's static rule), `Rotation` and `PlaneWave` (merge and shift),
every kind on the device, compared value by value (400,000 values per run).

| backend | precision, p | runs | values differing from 0.11.0 | largest \|a − b\| / max \|a\| |
| --- | --- | ---: | ---: | ---: |
| Metal (the M6) | f32, 3 / 8 | 36 | 0 | 0 |
| CUDA (locust's H100) | f32, 3 / 8; f64, 8 / 12 / 18 | 90 | 0 | 0 |
| CPU runtime (the M6) | f64, 8 / 12 / 18 | 54 | 7,589,186 (35 %) | 1.3e-17 |
| CPU runtime (locust's Grace) | f64, 8 | 18 | 2,541,509 (35 %) | 6.5e-18 |

The CPU-runtime rows are 0.11.4 before §5's fix (which moves the CPU layout's P2M/P2L once
more, within the same rounding); every difference is below u_T of the largest value. The GPU
rows hold for the final code: §5's fix leaves the GPUs' code as it was.

## 3. The CPU runtime on AArch64: an explicit `fma` split

**Cause** (the sources of both versions, and the IR). `cubecl-llvm` lowers `FmaOp` to
`llvm.fmuladd` (`src/shared/to_llvm/math.rs:476-520`), which LLVM may compute fused or not.
Until 0.11.0 the CPU runtime ran `default<O3>` without a target machine
(`run_passes(PASS_PIPELINE, None)`), so the vectorizers had no vector registers and every
`fmuladd` reached the back end, which fuses it. From 0.11.1 `run_pipeline` builds
`TargetMachine::native` (`src/shared/llvm_module.rs:405-425`). On AArch64 LLVM's loop
vectorizer then turns `acc = fmuladd(a[k], b[k], acc)` loops into `fmul <4 x float>` and an
ordered `llvm.vector.reduce.fadd`: the order of the sum kept, every product rounded first.

**Evidence.** The f32 rotation M2L kernel's IR, dumped with `cubecl-llvm`'s feature
`pliron-dump` (`CUBECL_DEBUG_PLIRON`; enabled for the run only, not committed): 0.11.4's
optimised module holds 20 `llvm.vector.reduce.fadd.v4f32` and 22 `fmuladd`s. The same input
through LLVM 23.1.4's `opt -passes='default<O3>'`: without a target 16 `fmuladd`s and no
reduction; `-mcpu=neoverse-v2` (Grace) 22 reductions; `-mtriple=x86_64… -mcpu=znver4` none
(70 `fmuladd`s, unrolled). CI's x86 run passed every kernel test on 0.11.4 before any test was
changed (PR #337, run 49009968822).

**What moved** (the M6; Grace the same tests): `tetraleaf-kernels`' bit identities between a
kernel and its host `mul_add` replica, and between launches of different shapes, in rotation
M2L (`rotation_level_calls_equal_the_host_replica`, `rotation_special_offsets`), the
plane-wave steps (`plane_wave_level_calls`, `plane_wave_every_degree_on_the_cpu_runtime`) and
the leaf operators' several vectors (`several_vectors`); `tetraleaf-exec`'s three vectors
against the one-vector device evaluation (`mpi_exec`, `check_vectors`). Repeated launches stay
bit for bit everywhere, and so do every rank comparison and every other identity of
`mpi_exec`.

**The bounds** (signed off: "Move; relax CPU-runtime bits"; CONVENTIONS §3.13 amended at this
task). `fma_may_split` (the CPU runtime on AArch64) in both crates' tests:
`assert_same_or_split` within `SPLIT_ULPS` = 64 u_T of the largest |want| per comparison
(`tetraleaf-kernels/tests/kernels/common.rs`), and the three vectors within
`SPLIT_RELATIVE_L2` = 100 u_T relative L2 over every rank's values
(`tetraleaf-exec/tests/device_common/mod.rs`, the measure of two input distributions'
agreement). Everywhere else every comparison stays bit for bit.

| check | worst on the M6 | bound |
| --- | ---: | ---: |
| kernels: leaf several vectors | 4.39 u_T max \|want\| | 64 |
| kernels: rotation M2L | 1.23 | 64 |
| kernels: plane-wave locals | 1.39 | 64 |
| `mpi_exec`, 1 rank (212 comparisons split) | 2.57 u_T relative L2 | 100 |
| `mpi_exec`, 2 ranks (254) | 2.44 | 100 |
| `mpi_exec`, 4 ranks (254) | 2.30 | 100 |

The P2P coincident-pair rule (CONVENTIONS §3.13) needs ŷ = fma(r̂, u_s, ĉ) bit for bit; r̂ u_s
is exact, so a split `fma` gives the same ŷ, and the coincident-pair tests pass on the CPU
runtime on AArch64.

## 4. Compile time

Kernel compilation from CubeCL's profiling log (`tetraleaf-kernels/tools/compile_times.awk`;
the first launch of each variant includes its compilation).

| where | run | 0.11.0 | 0.11.4 unfixed | 0.11.4 fixed |
| --- | --- | ---: | ---: | ---: |
| locust (Grace + H100) | the kernel suite, `cpu,cuda --include-ignored` | 1,570 variants, 197 s; wall 612 s | 1,541, 4,979 s (slowest 1,177 s, `ExpandCpuKernel` f64); wall 5,056 s | 1,570, 190 s; wall 461 s |
| locust | the subset: leaf on the CPU runtime, the p = 20 sweep, the translations | 460, 105.8 s | stopped after 15 of 18 `ExpandCpuKernel` variants: 2,158 s for them | 460, 109.9 s |
| CI, `run-tests-kernels` (x86) | the job's CPU-runtime test run | 576, 235 s (`main`, run 49006114214) | 576, 312 s (run 49009968822) | 576, 329 s (run 49034762919) |

Per kernel family in the subset (s): `ExpandCpuKernel` 21.4 (0.11.0), 2,158 for 15 variants
(unfixed), 20.2 (fixed); `EvaluateCpuKernel` 10.7 / 11.3 / 11.5; `HarmonicsKernel` 9.0 / 9.4 /
9.5; `ExpandCubeKernel` 16.8 / – / 17.7; `GemmCubeKernel` 22.5 / – / 23.9. The unfixed run's
last minutes ran under another session's load (load average 272); its `ExpandCpuKernel` gap
was there before. x86's +33–40 % is the native target machine on every kernel, with the
runner's own variation; no kernel there exploded.

## 5. The fix: the CPU layout's P2M and P2L

`ExpandCpuKernel` (`tetraleaf-kernels/src/leaf.rs`, `LeafLayout::Cpu`) added each source
point's contributions to the box's (p + 1)² accumulators fully unrolled (441 at p = 20), so
every accumulator was a reduction carried across the loop over points, and LLVM's AArch64
vectorizer analysed hundreds of in-order reductions in one body. The evaluate kernels sum
within a point and were unaffected.

On the CPU runtime (a comptime flag `rolled`, set by the launch for `BackendKind::Cpu`) the
imaginary slots of the point's harmonics are negated once (exact) and every slot gets one fma
in a run-time loop, `acc[c] += q · values[c]`, as the cube layout stages them; the dipole
terms are staged with `stage_dipole` and added in a loop. The GPUs, which run this layout in
the tests only, compile the unrolled code as before. A first version took the loops on every
backend and broke, under Metal's fast math, the dipole order identity on Metal's run of this
layout (charges and moments in one P2L launch against two launches,
`dipole_invariance_and_order`), with either half of the change alone shown by a run; scoped to
the CPU runtime, every test passes on every backend. Signed off at constraint 1 by the user's
choice of option 2.

## 6. CubeCL's notes re-checked against 0.11.4

Every file `docs/design/cubecl-upstream.md` cites, diffed between the 0.11.0 and 0.11.4
sources (`cubek-matmul` 0.3.0 and 0.3.1): unchanged but `cubecl-runtime` `src/client.rs`
(entry 3's panic moved to line 1210; a dry-run launch no longer profiled, #1773),
`cubecl-wgpu` `src/compute/stream.rs` (#2072) and `src/runtime.rs` (adapter probing, #1783),
`cubecl-llvm` `src/cpu/jit/engine.rs` (#1833, entry 6) and `cubek-matmul`'s
`selector/plane.rs` (planes per cube floored at one, #784: entry 5's zero row count no longer
arises from that formula; not re-run on Metal, where the library and the hand-written GEMM give
the same bits). Each entry carries a **0.11.4** line; entry 6 is new.

## 7. D9

Pending at the time of writing (locust, `tools/helmholtz/ch7-5f-runs.sh`).

## 8. Checks

See the PR (#337) for the full list with commands and results.

## 9. Reproducing

```sh
# The pin move: Cargo.toml and spikes/Cargo.toml, then
cargo update -p cubecl -p cubek-matmul -p cubek-std
(cd spikes && cargo update -p cubecl -p cubek-matmul -p cubek-std)
# The kernel IR (feature pliron-dump of cubecl-llvm, added to tetraleaf-kernels for the run):
CUBECL_DEBUG_PLIRON=<dir> cargo test -p tetraleaf-kernels --features cpu --release \
    --test kernels -- translate::rotation::cpu::rotation_special_offsets
opt -passes='default<O3>' [-mtriple=… -mcpu=…] <dir>/<kernel>/llvm.ll -S -o out.ll
# Compile times (locust): CUBECL_DEBUG_LOG=<log> cargo test -p tetraleaf-kernels --release \
#   --features cpu --test kernels -- leaf::cpu:: degree_20_sweep_on_the_cpu_runtime \
#   translate::cpu:: --include-ignored; awk -f tetraleaf-kernels/tools/compile_times.awk <log>
# D9 (locust, both trees built in release):
tools/helmholtz/ch7-5f-runs.sh <main tree> <branch tree> <out dir>
```

Raw logs: `fmm-archive/locust/runs/ch7-5f/` on the development Mac.
