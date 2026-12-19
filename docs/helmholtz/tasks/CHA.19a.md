# CHA.19a The plane-wave device modules' shared half

Started 2026-12-19 on `tbetcke/h-cha-19a` (a solo session, off the lanes, at the user's request through `fmm-8a`; the
merged groups' rules apply). Roadmap: "CHA.19a The plane-wave device modules' shared half" (added at CHA.19, its decision
8; review 2026-12-16, L16). Proposal: none (a task of "Architecture and cleanup (HA)": its acceptance is the roadmap's
*Done when* with constraint 1; no issue, no `Part of`).

## Goal
`tetraleaf-kernels`' two plane-wave modules, Laplace's `plane_wave.rs` and the Helmholtz family's
`helmholtz_plane_wave.rs`, keep one copy of their kernel-agnostic half: the merge and gather kernels with their launches,
`check_csr`, the plan validator with its uploads, and the scratch, every output bit for bit.

## Acceptance (the roadmap's *Done when*, verbatim)
"`plane_wave.rs` and `helmholtz_plane_wave.rs` share the merge and gather kernels, `check_csr` and the plan validator
(~350–450 lines), every output bit for bit (the kernels' tests on CUDA and Metal, Laplace's device outputs by
`tools/helmholtz/tasks/cha-6a-bits.sh`), D9 on locust (constraint 1: Laplace's plane-wave kernels)."

## Read first
- Review 2026-12-16, L16 (`docs/reviews/2026-12-16-H7.md`), checked against the tree at 734edb15: `check_csr` at
  `plane_wave.rs:463` and `helmholtz_plane_wave.rs:453`, identical but for the type's name; the validators
  (`PlaneWavePlan::new`, `HelmholtzPlaneWavePlan::new`) assert the same things in the same order but for Helmholtz's
  planes and the multipole and local column sizes; the scratches alike (Laplace's `covering` takes the tables, the
  Helmholtz one a block length); the merge and gather kernels the same arithmetic, Laplace's over `item_range`'s 0-or-1
  item loop and `unit_stride` (the CPU layouts' residue, whose `cube` branch CHA.19 removed), Helmholtz's over
  `cube_item` and an `if`.
- `tetraleaf-kernels/CLAUDE.md` (the plane-wave rules: one owner per output, each chain in its host function's order,
  "CH7.5a's Laplace kernels untouched by it", which this task amends); the two modules' docs.
- The tests: `tetraleaf-kernels/tests/kernels/translate/plane_wave.rs` and `helmholtz_plane_wave.rs` (host `mul_add`
  replicas of every step, bit for bit).

## Changes
- New private module `tetraleaf-kernels/src/plane_wave/shared.rs` (`pub(crate)`, a child of `plane_wave`, whose public
  items `NO_BLOCK`, `DIRECTIONS`, `CHILDREN`, `PlaneWaveLists` and `blocks_len` the Helmholtz module already imports):
  - `check_csr(plan, what, offsets, entries)` (the type's name in each message, as now) and its four unit tests;
  - `WaveLists`: the eight index buffers and the counts and bounds of a validated level call, built by
    `WaveLists::new(device, lists, plan, source_shift_count, block_len, sources_bound, locals_bound, [multipole values,
    local values])`, which asserts what both validators assert, in their order, with their messages, and uploads the
    eight lists; `sources()`, `accumulators()`, `incoming()`, `locals()`, `bytes()`;
  - `WaveScratch<T>`: the waves, accumulators and incoming blocks: `alloc`, `widest`, `bytes_of`, `fits`, the three
    slices;
  - `merge_owners`, `launch_merge`, `gather_owners`, `launch_gather`: the launches from the empty check to the
    launch count, with their `// SAFETY:` comments;
  - `cube_item`, `merge_kernel`, `gather_kernel` (`#[cube]`): the Helmholtz module's form (decision 3).
- `plane_wave.rs`: `PlaneWavePlan` holds a `WaveLists` (with nothing of its own), `PlaneWaveScratch<T>` a `WaveScratch<T>`;
  `merge` and `gather` keep their owner, scratch and layout checks in their order and call the shared launches; the local
  `check_csr`, `merge_kernel`, `gather_kernel` and their tests go. `item_range` and `unit_stride` stay for `outgoing` and
  `local` (outside the shared half).
- `helmholtz_plane_wave.rs`: the same; `HelmholtzPlaneWavePlan` keeps `planes`, `p`, `yukawa` beside its `WaveLists`;
  `cube_item` from the shared module.
- Public API unchanged: every public type, function and signature of both modules as on `main`, so `tetraleaf-exec`,
  `-validate` and `-bench` do not change.
- `tetraleaf-kernels/CLAUDE.md`: the Map's line for `plane_wave` names `plane_wave/shared` (CHA.19a); the rule "CH7.5a's
  Laplace kernels untouched by it" reads that the two share the merge, gather, validator and scratch (CHA.19a).
- Transfers (rule 9): none move differently; the same buffers, uploads and launches.
- No dependency, no convention, no `tetraleaf-plan` interface.

## Tests that prove it
- T1 (bits, both families, CUDA): `cargo test -p tetraleaf-kernels --release --features cuda -- --include-ignored` on
  dps31: every plane-wave test bit for bit against its host `mul_add` replica, f32 and f64, and the whole suite.
- T2 (bits, Metal): `cargo test -p tetraleaf-kernels --release --features metal -- --ignored` on the M6, outside the
  sandbox (f32).
- T3 (constraint 1, Laplace's device outputs): `tools/helmholtz/tasks/cha-6a-bits.sh <main> <branch> <out>` with
  `BACKEND=cuda` on dps31 and `BACKEND=metal` on the M6: every file byte for byte.
- T4 (the Helmholtz device FMM): `RUST_MIN_STACK=8388608 cargo test -p tetraleaf-exec --features cuda --release --test
  helmholtz_device` on dps31 at one rank (its plane-wave device cases).
- T5 (the validators): the unit tests of `check_csr` in the shared module, the panics of both plans unchanged (their
  messages name their type).
- T6 (`/verify`, the M6): fmt, Clippy (default, workspace, kernels with `metal` and `cuda`), `cargo test -p
  tetraleaf-kernels`, docs; the workspace tests are not needed beyond the crate (no other crate changes; `/verify`'s
  areas).

## Checks
`/verify` (area: tetraleaf-kernels, Laplace's device code: the device check on dps31 and the M6, D9 on locust).

## Machine runs
- dps31 (correctness only): T1, T3 (CUDA), T4.
- The M6 (correctness, not timed): T2, T3 (Metal).
- locust (timed): D9 by `GATE=1 tools/helmholtz/tasks/group-a-anchor.sh <main> <branch> <out>` (CHR.2's D9 command as
  part `chr2`, `--strategy dense` as part `dense`; ten runs A B B A A B B A A B), as CHA.19's §5. Reading, fixed before the
  run: D9 passes when every row's ranges overlap or the difference of the medians lies within `main`'s spread, and the
  errors are equal on every row; the rows that run the changed kernels are the PlaneWave ones (CUDA f32 and f64 at
  p = 6, 8, part `chr2`). The slot ledger holds the run.

## Decisions taken as recommended (standing rule, 2026-12-17)
1. Where the shared half lives: a private child module `plane_wave::shared` (recommended), not a top-level module or
   `common.rs`: Laplace's module already owns the public shared items, and the Helmholtz module imports them from there.
2. The public API stays as it is (recommended): the shared types are `pub(crate)` inside the public ones, so no other
   crate changes; a public shared plan type would change `tetraleaf-exec`'s calls for no gain.
3. The shared kernels take the Helmholtz module's form, `cube_item` and an `if` (recommended), not Laplace's 0-or-1 item
   loop: the loop is the CPU layouts' residue; the arithmetic per value and its order are the same in both, so the bits
   are; D9 times Laplace's side.
4. Laplace's `outgoing` and `local` keep `item_range` and `unit_stride` (recommended): outside the shared half, no
   drive-by change of Laplace's other kernels.
5. Each module keeps its own messages (the shared code takes the type's name) and its own check order (recommended), so
   every panic and error reads as on `main`.

## Constraints and risks
- Constraint 1 (proposal §2): Laplace's plane-wave merge and gather kernels move (the same arithmetic, the control flow
  of decision 3), its plan and scratch become wrappers. Bits by T1–T3, times by D9 on locust.
- The Helmholtz side: bits by T1, T2, T4.
- Risk: a `#[cube]` function in a child module called from another module's kernel (`cube_item`): CubeCL expands it at
  the call site; `pub(crate)` suffices.

## Members and progress
- Plan cc95f92e; the sharing 595448d5 (with the module docs and `tetraleaf-kernels/CLAUDE.md`); the self-review's fixes
  67951c2a (the shared launches assert their block length, scratch and shift tables; `columns` no longer shadowed); roadmap,
  progress and report after them.
- Added from `/verify`'s device check: tetraleaf-exec's CUDA tests (plain and ignored), `helmholtz_device` and `mpi_exec` at 2
  and 4 ranks on dps31; exec's Metal ignored tests on the M6.
- T5: the four `check_csr` tests check the messages with the type's name; the validators' other messages read side by side
  with `main`'s (the self-review: unchanged).

## Pending runs
None: the M6 done (Metal kernels 65 + 1, exec Metal ignored 18, Metal A/B 9 files 0 differences); dps31 done (report §2); D9 on
locust done 16:05–16:21 (report §3), the ledger hold removed at 16:25.

## Open questions
None (every question takes the recommended option; decisions above).
