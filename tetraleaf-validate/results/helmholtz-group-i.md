# Helmholtz group I: CHA.9 and CHA.10

Record `docs/helmholtz/tasks/group-i.md`. Documents, scripts, manifests and CI, plus the code the reviews asked for:
tetraleaf-octree's manifest and test-only generator, `Plan::from_key_types` removed, tetraleaf-kernels' shared helpers,
tetraleaf-exec's private precision module, the Helmholtz tidies. No output changes; the Laplace code touched is timed by
D9 below.

## 0. What the group measured

| measure | before | after |
| --- | ---: | ---: |
| exec's public `///` lines with a task ID / with narration (decision 1's heuristic) | 1,314 / 188 | 1,250 / 63 |
| validate's / tables' / simd's / kernels' / plan's / ref's / octree's narration lines | 34 / 6 / 3 / 2 / 4 / 8 / 2 | 4 / 5 / 0 / 0 / 4 / 7 / 0 |
| crate CLAUDE.md files over 40,000 bytes or with a line over 400 characters | exec (59.1 kB), kernels (46.7), plan (44.8; a line of 10,358) | none |
| `tools/helmholtz/` scripts at the top | 227 | 19 living + `README.md`; 208 in `tasks/` |
| `tools/scaling/run.sh` lines | 1,553 | 900 (+ `records.sh` 682: 24 finished sweeps) |
| MPI test executables neither listed nor named one-rank | 19 (unchecked) | 0 (CI checks) |
| `TypeId` chains in tetraleaf-exec | 9 (+ 2 `same_type`, `is_f64`) | 1 (`precision::of`) + the device's, after group B |

The remaining narration lines are private items, tests or a plain "before" (the index before the plan). The paths of the
moved scripts: 1,612 rewritten in 443 files; every Python script imports from `/tmp` under `python3 -I` and every shell
script parses; the 32 sweeps of `tools/scaling/run.sh` print the same commands and exit codes in dry runs before and
after (macOS).

## 1. Kathleen (AVX-512): D9

Pending: job 693675.

## 2. locust (NEON, H100): D9

Pending: queued behind group D's hold.
