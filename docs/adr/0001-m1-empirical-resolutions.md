# ADR-0001: Close M1 open questions and record per-node wave sharing and 1-rank CUDA key path

Status: Accepted
Date: 2026-12-20
Decision issue: #474
Raised by: M1 gate finding G15 (`docs/reviews/M1.md`, PR #473)

## Context

Milestone M1 empirically answered both open questions in `docs/design.md` §9 and added two architectural mechanisms that are not yet recorded in the design documents:

1. **Sparse complex-wavenumber quadrature (`docs/design.md` §9, question 1):** M1.T3 (`tetraleaf-validate/results/helmholtz-ch6-1j.md`) showed that raising radial precision to iprec 4 everywhere still misses the full gradient at ε = 3·10⁻⁸ (`1.468ε`), raising level 7 alone turns a full-gradient pass at ε = 10⁻⁷ into a miss (`1.451ε`), and tightening angular counts alone leaves the original miss. Retaining iprec 3 and documenting the measured limit is therefore justified.
2. **Performance changes evaluated in M1 (`docs/design.md` §9, question 2):**
   - **Adopted:** M1.T4 high-degree iprec 3 wave units (`IPREC3_AVX512` / `IPREC3_NEON`, `helmholtz-ch4-7d.md`); M1.T5 per-node wave table sharing under `NodeTables::Auto` (`helmholtz-ch8-10.md`); M1.T7 parallelised Morton encoding on 1-rank GPU builds (`pooled_keys`, `helmholtz-ch7-10.md`); M1.T11 two-column wave pairing within the existing wave buffer budget (`helmholtz-ch9-3.md`).
   - **Not adopted (defaults retained):** M1.T6 pool first touch (`helmholtz-ch4-3g.md`; recommend one rank per socket instead); M1.T8 NEON 128 default (`helmholtz-ch4-7e.md`); M1.T9 CUDA 128 default (`helmholtz-ch7-9a.md`); M1.T10 RCR class batching (`helmholtz-ch4-0l.md`; the diagonal form already handles eligible classes and 1-core RCR efficiency is below 70%).
3. **Per-node wave table sharing (`docs/design/node-tables.md` §1):** M1.T5 extended `NodeTables::Auto` to share eligible plane-wave tables across node ranks via three shared windows (complex nodes, real angles, scalar values) guarded by `same_waves` compatibility checks (`tetraleaf-exec/src/helmholtz/node_tables.rs`). `docs/design/node-tables.md` §1 still describes exponential M2L tables as private per rank.
4. **One-rank GPU Morton encoding (`docs/design.md` §4, `docs/design/node-tables.md`):** M1.T7 added `pooled_keys` in `tetraleaf-exec/src/helmholtz/fmm/build.rs` to parallelise Morton key generation on single-rank GPU builds while keeping `pipeline.rs` and multi-rank routing unchanged.

`AGENTS.md` Rule 4 requires an ADR pull request before editing `docs/design.md`.

## Options

1. **Keep the design as written.** Leave `docs/design.md` §9 open questions unanswered and leave `docs/design/node-tables.md` §1 describing plane-wave tables as unshared. Cost: future milestones read stale design documents that contradict the shipped M1 behaviour.
2. **Amend `docs/design.md` §9 and §4 and `docs/design/node-tables.md` §1.** Record the empirical M1 resolutions in `docs/design.md` §9 (closing both open questions with references to the M1 reports), note the 1-rank GPU `pooled_keys` carve-out in `docs/design.md` §4, and update `docs/design/node-tables.md` §1 to include per-node plane-wave table sharing. Cost: documentation-only amendment; no code, interface, or numerical convention changes.

## Recommendation

Adopt **Option 2**. All M1 empirical campaigns and gate checks are complete; recording the outcomes keeps the design documents synchronized with the merged implementation.

## Changes if accepted

- Design sections:
  - `docs/design.md` §4 ("Behaviour and invariants"): note the 1-rank GPU `pooled_keys` Morton-encoding path in `tetraleaf-exec/src/helmholtz/fmm/build.rs` alongside `pipeline.rs`, marked `(ADR-0001)`.
  - `docs/design.md` §9 ("Open questions"): close both M1 open questions with the empirical outcomes and links to the M1 result reports, marked `(ADR-0001)`.
  - `docs/design/node-tables.md` §1 ("The problem"): record per-node plane-wave table sharing under `NodeTables::Auto` (M1.T5, `same_waves`, three shared windows), marked `(ADR-0001)`.
  - `docs/adr/README.md`: add the `ADR-0001` index row.
- Interfaces and tests: none.
- Plans and tasks affected: M1 gate finding `G15` (PR `#473`); no code changes.
- New tasks: none.

## Decision

> "accept adr 1"
>
> — Maintainer, 2026-12-20 (said to the agent in a session). Option 2 applied.
