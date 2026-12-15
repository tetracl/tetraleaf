# Helmholtz CH9.1b: the Kathleen runs

Helmholtz task CH9.1b ([docs/helmholtz/tasks/CH9.1b.md](../../docs/helmholtz/tasks/CH9.1b.md)) of CH9.1, the final
comparison with FMM3D: the two-hour campaign of CH9.1a1 (`helmholtz-ch9-1a.md` §6, signed off on #344) on one Kathleen
node, with ours at four splits (the user, 2026-12-15: "4 splits (Recommended)"), and our multi-node rows at 2 and 4
nodes, labelled apart (the user, 2026-12-15: "As proposed (Recommended)"). This report holds the runs and their tables;
the reading of the comparison (the causes of the flagged cases, their traces) is CH9.1c2's.

Measured on 2026-12-15 from branch `tbetcke/h-ch9-1b` (`main` at 54868f68 and this task's tools; no Rust differs from
that `main`; the trees synced at b599244e and 231ce195, the binaries built at the first; the dipole rows again at
26f00e29, `main` at 7beec81a merged, §3): release builds, rustc 1.99.0,
BLAS threads 1, Open MPI 4.1.6, `helmholtz_fmm3d compare --settings defaults` (`Case::defaults`: every builder
setting the library's, `GlobalAssignment::Assigned` among them; the φ step the product but on the rustfft row), FMM3D
v2.1.0 (`default`, `fastker`; `timed`, `fastker-timed` for `levels`), the builds of CH9.1a1's dry run.

| job | nodes | what | time |
| --- | --- | --- | --- |
| 692476 (`singlenode`) | node-c11a-091 | the builds (`helmholtz_fmm3d`, `helmholtz_boxes`; `helmholtz_fmm3d` with `rustfft` in `target/rustfft`) | 126 s |
| 692477 (`singlenode`) | node-c11a-091 | the campaign, one node: tiers 1 and 2, 20 rows, 1,031 launches, every one exit 0 | 00:20:50–01:47:12, 1 h 26 min |
| 692478 (`small`, 4 nodes) | node-c11a-098, -099, -101, -103 | ours at 2 nodes (the first two) and at 4: 4 rows, 48 launches each, every one exit 0 | 00:21:41–00:30:21, 8 min 40 s |
| 692513 (`singlenode`) | node-c11a-091 | after `main`'s CH9.0c2a (#361, the FMM's dipole P2P on the SIMD kernels) merged into the branch (26f00e29): the build, and ours on the two dipole rows at the four splits, 48 launches, every one exit 0 | 01:51:19–01:53:12 |

Kathleen's nodes are exclusive (each job's nodes held by it alone, the node quiet for each run); the slow nodes
node-c11b-004 and -013 and node-c11a-011 (busy HFI contexts) excluded. Every launch's line is in its out-dir's `runs.log`.
Raw outputs: `fmm-archive/kathleen/runs/ch9-1b/{node,nodes2,nodes4,node-dipoles,tables}` beside the repository (never
in it), with the jobs' Slurm outputs; `node-current` is `node` with the dipole rows' launches of ours from
`node-dipoles` (the tables of §3 and CH9.1c2's input).

## Summary

1. **The campaign ran as signed off, in 1 h 26 min** (CH9.1a1's model: 1.75 h at one split, about 2.1 h at four): the
   20 rows of `helmholtz-ch9-1a.md` §6 at ε 10⁻³, 10⁻⁶, 10⁻⁸ (T3), FMM3D's timed launches at REPEAT 1 (A and B), CH4.5's
   grid imported for the tier-1 rows, the matches from Kathleen's grid. No launch failed; `notrun` finds every one of the
   20 rows' outputs (the other 79 rows are CH9.1d's or CH9.1a2's, off the list).
2. **The node's split under `Assigned` (A27): 4 × 10.** Over the 51 one-node cases (17 rows × 3 ε), build + evaluation:
   4 × 10 at a geometric mean of 1.070 of each case's best, 2 × 20 (the split #344's budget fixed, chosen under `Shared`)
   1.187, 1 × 40 1.229, 40 × 1 1.943; none within 3 % of 4 × 10. 40 × 1 is best on W1 at kD = 500 at every ε, on W2 at
   kD = 500 and W3 at kD = 100 at 10⁻³ and 10⁻⁶ (1.03–1.27× faster than 4 × 10 there) and on Yukawa's W1 at 10⁻⁶ (8 cases),
   and 1.87–5.41× the best on the small rows (W1–W3 and W4 at kD = 10). With equal times at the digits shown the split
   with more ranks counts (SPLITS' order), in this table and in the comparison alike. The comparison takes each case's best split (CH4.5's reading).
3. **The comparison (CH9.1c1's reading, `ch9-1c-tables.py compare`; ours at each case's best split; the dipole rows on
   `main`'s SIMD dipole P2P):** ours ÷ FMM3D at matched accuracy over the 51 one-node cases has a geometric mean of 0.48
   under the closest match and 0.52 within 5 % (0.07–2.82); on one thread (W1 at kD = 100) 0.35 and 0.37. **9 cases are
   flagged above 1.1×** (the list in §3): W1 and W2 at kD = 10 at every ε and W3 at kD = 10 at two (runs of 7–34 ms), and
   W4's sphere at kD = 10 at 10⁻³. Their traces are CH9.1c2's (the stage `trace` on `flagged`'s list). The campaign's
   first run of the dipole rows, on the reference P2P (CH9.0c2a not yet merged), flagged both at 10⁻⁸ as well (1.36 and
   1.55); on the SIMD P2P they are 0.33–0.65 (§3).
4. **Accuracy:** ours within ε at the samples on every launch (at most 0.335 ε, `dp-w1-100` at 10⁻⁶) and, in the
   crosscheck, at the samples and at every target against FMM3D at 10⁻¹² (at most 0.24 ε); the worst box (proposal §9.1's
   box measure) at most 15.7 ε (W2 at kD = 500, 10⁻⁶, ∇φ), inside the H4 gate's 29–76 ε for W2 at kD = 175–500.
5. **Multi-node (H8, labelled apart; FMM3D runs on one node):** the strong efficiency from one node's best split to 4
   nodes 0.46–0.74 on build + evaluation and 0.61–0.92 on the evaluation alone; 2 nodes 0.74–0.95 and 0.76–1.00. At 2 and
   4 nodes 40 × 1 per node is best on W1 at kD = 500 at every ε and on W2 at kD = 500 at 10⁻³ and 10⁻⁶, 4 × 10 per node on
   W2 at 10⁻⁸ and on both W3 rows.
6. **Determinism:** each of the 54 cases of ours (51 one-node, 3 one-thread) has one checksum over every split, both
   launches, and 1, 2 and 4 nodes; the dipole rows' rerun one per case over its splits and launches. The rustfft build's product φ step equals the default build bit for bit; its rustfft
   φ step gives the same errors to the digits shown and evaluates 6–12 % faster at the best split (2–12 % over the four
   splits; A20, §5).

## 1. The node's split under `Assigned` (A27, B6)

The reading fixed in the plan before the runs: per case the minimum over launches a and b of build + one evaluation
(the second of the launch's two); per split the geometric mean of its time ÷ the case's best; the smallest mean is the
node's best split, splits within 3 % of it a tie. A split tied with another at the digits shown counts as best on both.
1 × 40 is B6's 1 × N. (`ch9-1c-tables.py splits`; the evaluation alone in the archive's `tables/splits.md`.)

- 40x1: build + evaluation gmean ÷ best 1.943 over 51 cases, best on 8; evaluation gmean ÷ best 1.361, best on 14
- 4x10: build + evaluation gmean ÷ best 1.070 over 51 cases, best on 31; evaluation gmean ÷ best 1.028, best on 26
- 2x20: build + evaluation gmean ÷ best 1.187 over 51 cases, best on 7; evaluation gmean ÷ best 1.035, best on 25
- 1x40: build + evaluation gmean ÷ best 1.229 over 51 cases, best on 11; evaluation gmean ÷ best 1.200, best on 4
- The node's best split: 4x10; none within 3% of it

| row | code | ε | 40x1 build + eval s (÷ best) | 4x10 build + eval s (÷ best) | 2x20 build + eval s (÷ best) | 1x40 build + eval s (÷ best) | best |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| cd-w1-100 | ours (avx512) | 1e-3 | 0.550 (1.19) | 0.464 (1.00) | 0.496 (1.07) | 0.574 (1.24) | 4x10 |
| cd-w1-100 | ours (avx512) | 1e-6 | 0.607 (1.16) | 0.525 (1.00) | 0.547 (1.04) | 0.621 (1.18) | 4x10 |
| cd-w1-100 | ours (avx512) | 1e-8 | 1.549 (1.42) | 1.089 (1.00) | 1.124 (1.03) | 1.138 (1.04) | 4x10 |
| ck-w1-10 | ours (avx512) | 1e-3 | 0.177 (1.05) | 0.168 (1.00) | 0.200 (1.19) | 0.224 (1.33) | 4x10 |
| ck-w1-10 | ours (avx512) | 1e-6 | 0.823 (2.36) | 0.388 (1.11) | 0.395 (1.14) | 0.348 (1.00) | 1x40 |
| ck-w1-10 | ours (avx512) | 1e-8 | 1.642 (3.62) | 0.513 (1.13) | 0.491 (1.08) | 0.453 (1.00) | 1x40 |
| clus-10 | ours (avx512) | 1e-3 | 0.485 (1.87) | 0.260 (1.00) | 0.318 (1.22) | 0.281 (1.08) | 4x10 |
| clus-10 | ours (avx512) | 1e-6 | 0.668 (2.34) | 0.286 (1.00) | 0.345 (1.21) | 0.334 (1.17) | 4x10 |
| clus-10 | ours (avx512) | 1e-8 | 1.333 (2.54) | 0.524 (1.00) | 0.570 (1.09) | 0.549 (1.05) | 4x10 |
| cube-10 | ours (avx512) | 1e-3 | 0.342 (2.11) | 0.162 (1.00) | 0.175 (1.08) | 0.175 (1.08) | 4x10 |
| cube-10 | ours (avx512) | 1e-6 | 0.354 (2.36) | 0.150 (1.00) | 0.165 (1.10) | 0.174 (1.16) | 4x10 |
| cube-10 | ours (avx512) | 1e-8 | 0.721 (2.91) | 0.249 (1.00) | 0.248 (1.00) | 0.249 (1.00) | 2x20 |
| dp-w1-100 | ours (avx512) | 1e-3 | 0.456 (1.18) | 0.386 (1.00) | 0.419 (1.09) | 0.465 (1.20) | 4x10 |
| dp-w1-100 | ours (avx512) | 1e-6 | 0.512 (1.16) | 0.443 (1.00) | 0.470 (1.06) | 0.534 (1.21) | 4x10 |
| dp-w1-100 | ours (avx512) | 1e-8 | 1.404 (1.52) | 0.923 (1.00) | 0.940 (1.02) | 0.969 (1.05) | 4x10 |
| plum-10 | ours (avx512) | 1e-3 | 0.838 (2.52) | 0.374 (1.12) | 0.408 (1.23) | 0.333 (1.00) | 1x40 |
| plum-10 | ours (avx512) | 1e-6 | 0.896 (2.80) | 0.320 (1.00) | 0.355 (1.11) | 0.337 (1.05) | 4x10 |
| plum-10 | ours (avx512) | 1e-8 | 2.215 (3.51) | 0.649 (1.03) | 0.654 (1.04) | 0.631 (1.00) | 1x40 |
| sphere-10 | ours (avx512) | 1e-3 | 0.427 (2.33) | 0.183 (1.00) | 0.204 (1.11) | 0.193 (1.05) | 4x10 |
| sphere-10 | ours (avx512) | 1e-6 | 0.398 (2.37) | 0.168 (1.00) | 0.186 (1.11) | 0.204 (1.21) | 4x10 |
| sphere-10 | ours (avx512) | 1e-8 | 0.696 (2.64) | 0.264 (1.00) | 0.280 (1.06) | 0.282 (1.07) | 4x10 |
| w1-10 | ours (avx512) | 1e-3 | 0.036 (5.14) | 0.007 (1.00) | 0.007 (1.00) | 0.007 (1.00) | 4x10 |
| w1-10 | ours (avx512) | 1e-6 | 0.036 (5.14) | 0.007 (1.00) | 0.007 (1.00) | 0.007 (1.00) | 4x10 |
| w1-10 | ours (avx512) | 1e-8 | 0.036 (5.14) | 0.008 (1.14) | 0.007 (1.00) | 0.007 (1.00) | 2x20 |
| w1-100 | ours (avx512) | 1e-3 | 0.145 (1.13) | 0.128 (1.00) | 0.161 (1.26) | 0.188 (1.47) | 4x10 |
| w1-100 | ours (avx512) | 1e-6 | 0.185 (1.04) | 0.178 (1.00) | 0.203 (1.14) | 0.230 (1.29) | 4x10 |
| w1-100 | ours (avx512) | 1e-8 | 0.798 (2.35) | 0.355 (1.04) | 0.369 (1.09) | 0.340 (1.00) | 1x40 |
| w1-500 | ours (avx512) | 1e-3 | 2.342 (1.00) | 2.967 (1.27) | 3.862 (1.65) | 4.549 (1.94) | 40x1 |
| w1-500 | ours (avx512) | 1e-6 | 3.222 (1.00) | 3.849 (1.19) | 4.749 (1.47) | 5.467 (1.70) | 40x1 |
| w1-500 | ours (avx512) | 1e-8 | 5.339 (1.00) | 5.878 (1.10) | 6.826 (1.28) | 7.389 (1.38) | 40x1 |
| w2-10 | ours (avx512) | 1e-3 | 0.038 (4.75) | 0.008 (1.00) | 0.008 (1.00) | 0.009 (1.12) | 4x10 |
| w2-10 | ours (avx512) | 1e-6 | 0.037 (4.63) | 0.009 (1.12) | 0.008 (1.00) | 0.009 (1.12) | 2x20 |
| w2-10 | ours (avx512) | 1e-8 | 0.037 (4.63) | 0.009 (1.12) | 0.008 (1.00) | 0.010 (1.25) | 2x20 |
| w2-100 | ours (avx512) | 1e-3 | 0.481 (1.75) | 0.275 (1.00) | 0.307 (1.12) | 0.302 (1.10) | 4x10 |
| w2-100 | ours (avx512) | 1e-6 | 0.433 (1.58) | 0.274 (1.00) | 0.313 (1.14) | 0.338 (1.23) | 4x10 |
| w2-100 | ours (avx512) | 1e-8 | 1.389 (2.62) | 0.530 (1.00) | 0.549 (1.04) | 0.537 (1.01) | 4x10 |
| w2-500 | ours (avx512) | 1e-3 | 3.555 (1.00) | 4.166 (1.17) | 5.714 (1.61) | 6.880 (1.94) | 40x1 |
| w2-500 | ours (avx512) | 1e-6 | 5.239 (1.00) | 5.400 (1.03) | 6.980 (1.33) | 8.250 (1.57) | 40x1 |
| w2-500 | ours (avx512) | 1e-8 | 8.690 (1.04) | 8.386 (1.00) | 9.965 (1.19) | 11.088 (1.32) | 4x10 |
| w3-10 | ours (avx512) | 1e-3 | 0.157 (5.06) | 0.049 (1.58) | 0.045 (1.45) | 0.031 (1.00) | 1x40 |
| w3-10 | ours (avx512) | 1e-6 | 0.153 (4.94) | 0.048 (1.55) | 0.048 (1.55) | 0.031 (1.00) | 1x40 |
| w3-10 | ours (avx512) | 1e-8 | 0.184 (5.41) | 0.064 (1.88) | 0.062 (1.82) | 0.034 (1.00) | 1x40 |
| w3-100 | ours (avx512) | 1e-3 | 3.318 (1.00) | 3.935 (1.19) | 5.550 (1.67) | 7.134 (2.15) | 40x1 |
| w3-100 | ours (avx512) | 1e-6 | 4.226 (1.00) | 4.686 (1.11) | 6.321 (1.50) | 7.928 (1.88) | 40x1 |
| w3-100 | ours (avx512) | 1e-8 | 12.002 (1.43) | 8.365 (1.00) | 9.865 (1.18) | 11.419 (1.37) | 4x10 |
| w3u-200 | ours (avx512) | 1e-3 | 2.627 (1.43) | 1.832 (1.00) | 2.117 (1.16) | 2.352 (1.28) | 4x10 |
| w3u-200 | ours (avx512) | 1e-6 | 2.425 (1.24) | 1.957 (1.00) | 2.253 (1.15) | 2.598 (1.33) | 4x10 |
| w3u-200 | ours (avx512) | 1e-8 | 4.234 (1.52) | 2.786 (1.00) | 3.001 (1.08) | 3.162 (1.13) | 4x10 |
| yk-w1-10 | ours (avx512) | 1e-3 | 1.114 (1.26) | 0.882 (1.00) | 1.332 (1.51) | 1.666 (1.89) | 4x10 |
| yk-w1-10 | ours (avx512) | 1e-6 | 0.937 (1.00) | 1.109 (1.18) | 1.582 (1.69) | 1.981 (2.11) | 40x1 |
| yk-w1-10 | ours (avx512) | 1e-8 | 2.129 (1.30) | 1.639 (1.00) | 2.092 (1.28) | 2.471 (1.51) | 4x10 |

## 2. Multi-node rows (H8, labelled apart)

Ours alone on the one-node rows' problem files: per node count the best of 40 × 1 and 4 × 10 per node (the splits'
ranks their total, `ch9-1-runs.sh` with `NODES`), and the strong efficiency T₁ ÷ (n · Tₙ) against one node's best split,
on build + evaluation and on the evaluation alone (each the best split's on its own measure: "eval split" names the
evaluation's). FMM3D runs on one node:
these rows stand beside ours on one node, never beside FMM3D. (`ch9-1c-tables.py nodes 1=node 2=nodes2 4=nodes4`.)

| row | code | ε | nodes | split | build + eval s | efficiency | eval split | eval s | efficiency |
| --- | --- | --- | ---: | --- | ---: | ---: | --- | ---: | ---: |
| w1-500 | ours (avx512) | 1e-3 | 1 | 40x1 | 2.342 | 1.00 | 4x10 | 1.528 | 1.00 |
| w1-500 | ours (avx512) | 1e-3 | 2 | 80x1 | 1.555 | 0.75 | 80x1 | 0.868 | 0.88 |
| w1-500 | ours (avx512) | 1e-3 | 4 | 160x1 | 1.276 | 0.46 | 160x1 | 0.604 | 0.63 |
| w1-500 | ours (avx512) | 1e-6 | 1 | 40x1 | 3.222 | 1.00 | 4x10 | 2.137 | 1.00 |
| w1-500 | ours (avx512) | 1e-6 | 2 | 80x1 | 2.104 | 0.77 | 80x1 | 1.226 | 0.87 |
| w1-500 | ours (avx512) | 1e-6 | 4 | 160x1 | 1.753 | 0.46 | 160x1 | 0.856 | 0.62 |
| w1-500 | ours (avx512) | 1e-8 | 1 | 40x1 | 5.339 | 1.00 | 4x10 | 3.912 | 1.00 |
| w1-500 | ours (avx512) | 1e-8 | 2 | 80x1 | 3.338 | 0.80 | 80x1 | 2.134 | 0.92 |
| w1-500 | ours (avx512) | 1e-8 | 4 | 160x1 | 2.594 | 0.51 | 160x1 | 1.323 | 0.74 |
| w2-500 | ours (avx512) | 1e-3 | 1 | 40x1 | 3.555 | 1.00 | 4x10 | 1.919 | 1.00 |
| w2-500 | ours (avx512) | 1e-3 | 2 | 80x1 | 2.410 | 0.74 | 8x10 | 1.230 | 0.78 |
| w2-500 | ours (avx512) | 1e-3 | 4 | 160x1 | 1.849 | 0.48 | 16x10 | 0.772 | 0.62 |
| w2-500 | ours (avx512) | 1e-6 | 1 | 40x1 | 5.239 | 1.00 | 4x10 | 2.984 | 1.00 |
| w2-500 | ours (avx512) | 1e-6 | 2 | 80x1 | 3.292 | 0.80 | 8x10 | 1.956 | 0.76 |
| w2-500 | ours (avx512) | 1e-6 | 4 | 160x1 | 2.349 | 0.56 | 16x10 | 1.229 | 0.61 |
| w2-500 | ours (avx512) | 1e-8 | 1 | 4x10 | 8.386 | 1.00 | 4x10 | 5.677 | 1.00 |
| w2-500 | ours (avx512) | 1e-8 | 2 | 8x10 | 5.329 | 0.79 | 8x10 | 3.270 | 0.87 |
| w2-500 | ours (avx512) | 1e-8 | 4 | 16x10 | 3.551 | 0.59 | 16x10 | 1.996 | 0.71 |
| w3-100 | ours (avx512) | 1e-3 | 1 | 40x1 | 3.318 | 1.00 | 4x10 | 2.113 | 1.00 |
| w3-100 | ours (avx512) | 1e-3 | 2 | 8x10 | 2.094 | 0.79 | 8x10 | 1.057 | 1.00 |
| w3-100 | ours (avx512) | 1e-3 | 4 | 16x10 | 1.246 | 0.67 | 160x1 | 0.572 | 0.92 |
| w3-100 | ours (avx512) | 1e-6 | 1 | 40x1 | 4.226 | 1.00 | 4x10 | 3.018 | 1.00 |
| w3-100 | ours (avx512) | 1e-6 | 2 | 8x10 | 2.395 | 0.88 | 8x10 | 1.544 | 0.98 |
| w3-100 | ours (avx512) | 1e-6 | 4 | 16x10 | 1.448 | 0.73 | 16x10 | 0.965 | 0.78 |
| w3-100 | ours (avx512) | 1e-8 | 1 | 4x10 | 8.365 | 1.00 | 2x20 | 6.593 | 1.00 |
| w3-100 | ours (avx512) | 1e-8 | 2 | 8x10 | 4.413 | 0.95 | 8x10 | 3.492 | 0.94 |
| w3-100 | ours (avx512) | 1e-8 | 4 | 16x10 | 2.833 | 0.74 | 16x10 | 2.273 | 0.73 |
| w3u-200 | ours (avx512) | 1e-3 | 1 | 4x10 | 1.832 | 1.00 | 4x10 | 1.179 | 1.00 |
| w3u-200 | ours (avx512) | 1e-3 | 2 | 8x10 | 1.146 | 0.80 | 8x10 | 0.654 | 0.90 |
| w3u-200 | ours (avx512) | 1e-3 | 4 | 16x10 | 0.844 | 0.54 | 16x10 | 0.415 | 0.71 |
| w3u-200 | ours (avx512) | 1e-6 | 1 | 4x10 | 1.957 | 1.00 | 2x20 | 1.392 | 1.00 |
| w3u-200 | ours (avx512) | 1e-6 | 2 | 8x10 | 1.161 | 0.84 | 8x10 | 0.788 | 0.88 |
| w3u-200 | ours (avx512) | 1e-6 | 4 | 16x10 | 0.828 | 0.59 | 16x10 | 0.524 | 0.66 |
| w3u-200 | ours (avx512) | 1e-8 | 1 | 4x10 | 2.786 | 1.00 | 2x20 | 1.964 | 1.00 |
| w3u-200 | ours (avx512) | 1e-8 | 2 | 8x10 | 1.722 | 0.81 | 8x10 | 1.132 | 0.87 |
| w3u-200 | ours (avx512) | 1e-8 | 4 | 16x10 | 1.332 | 0.52 | 16x10 | 0.800 | 0.61 |

## 3. The comparison

`ch9-1c-tables.py compare <node-current> --machine K` (CH9.1c1's reading, fixed before the runs: the match within a
factor 10 of the closer build's; n* the fewest evaluations after which ours is strictly ahead; "never" where our
evaluation is not below FMM3D's call less its tree). The dipole rows (`dp-w1-100` dipoles, `cd-w1-100` charges and
dipoles) are ours on the SIMD dipole P2P of CH9.0c2a (job 692513), with the near rules still pricing a dipole as a charge
(CH9.0c2b, off the list); FMM3D's calls are the campaign's.

The dipole rows on both P2Ps (ours at the case's best split, build + one evaluation; ours ÷ FMM3D under the closest
match, the same match on both; the errors at the samples equal to the digits shown, the checksums differ):

| row | ε | reference P2P (job 692477): split, s, ÷ FMM3D | SIMD P2P (job 692513): split, s, ÷ FMM3D |
| --- | --- | --- | --- |
| dp-w1-100 | 1e-3 | 4x10, 0.386, 0.88 | 4x10, 0.146, 0.33 |
| dp-w1-100 | 1e-6 | 4x10, 0.443, 0.93 | 4x10, 0.200, 0.42 |
| dp-w1-100 | 1e-8 | 4x10, 0.923, 1.36 | 4x10, 0.423, 0.62 |
| cd-w1-100 | 1e-3 | 4x10, 0.464, 1.05 | 4x10, 0.168, 0.38 |
| cd-w1-100 | 1e-6 | 4x10, 0.525, 1.07 | 4x10, 0.227, 0.46 |
| cd-w1-100 | 1e-8 | 4x10, 1.089, 1.55 | 1x40, 0.458, 0.65 |

| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | FMM3D GB | flag |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| w1-10 | w1@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.006 | 0.001 | 0.007 | 0.03 | default, 1e-4 (1.3), 0.007, 0.001 | 1.00 | 0.17 | 2 | fastker, 1e-3 (1.6), 0.003, 0.000 | 2.33 | 0.33 | 4 | 0.00 | **within** |
| w1-10 | w1@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.006 | 0.001 | 0.007 | 0.03 | default, 1e-4 (1.3), 0.007, 0.001 | 1.00 | 0.17 | 2 | fastker, 1e-3 (1.6), 0.003, 0.000 | 2.33 | 0.33 | 4 | 0.00 | **within** |
| w1-10 | w1@10 | ours (avx512) | node | 1e-8 | 2x20 | 0.006 | 0.001 | 0.007 | 0.02 | default, 1e-4 (1.3), 0.007, 0.001 | 1.00 | 0.17 | 2 | fastker, 1e-3 (1.6), 0.003, 0.000 | 2.33 | 0.33 | 4 | 0.00 | **within** |
| w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.078 | 0.050 | 0.128 | 0.22 | fastker, 3e-3 (22.8), 0.414, 0.008 | 0.31 | 0.12 | 1 | fastker, 3e-3 (22.8), 0.414, 0.008 | 0.31 | 0.12 | 1 | 0.69 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.102 | 0.076 | 0.178 | 0.30 | fastker, 1e-5 (4.1), 0.466, 0.006 | 0.38 | 0.17 | 1 | fastker, 3e-4 (4.1), 0.432, 0.006 | 0.41 | 0.18 | 1 | 0.36 |  |
| w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.152 | 0.188 | 0.340 | 0.41 | fastker, 3e-7 (1.2), 0.606, 0.006 | 0.56 | 0.31 | 1 | fastker, 3e-7 (1.2), 0.606, 0.006 | 0.56 | 0.31 | 1 | 0.46 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-3 | 40x1 | 0.759 | 1.583 | 2.342 | 17.42 | fastker, 3e-3 (1.6), 31.881, 0.277 | 0.07 | 0.05 | 1 | fastker, 3e-3 (1.6), 31.881, 0.277 | 0.07 | 0.05 | 1 | 26.83 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-6 | 40x1 | 0.996 | 2.226 | 3.222 | 23.38 | fastker, 3e-4 (1.7), 33.414, 0.264 | 0.10 | 0.07 | 1 | fastker, 3e-4 (1.7), 33.414, 0.264 | 0.10 | 0.07 | 1 | 9.44 |  |
| w1-500 | w1@500 | ours (avx512) | node | 1e-8 | 40x1 | 1.322 | 4.017 | 5.339 | 28.15 | fastker, 3e-9 (10.3), 51.579, 0.228 | 0.10 | 0.08 | 1 | fastker, 3e-7 (10.3), 44.723, 0.225 | 0.12 | 0.09 | 1 | 12.53 |  |
| w2-10 | w2@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.006 | 0.002 | 0.008 | 0.02 | fastker, 1e-3 (1.7), 0.005, 0.001 | 1.60 | 0.50 | 3 | fastker, 1e-3 (1.7), 0.005, 0.001 | 1.60 | 0.50 | 3 | 0.00 | **closest, within** |
| w2-10 | w2@10 | ours (avx512) | node | 1e-6 | 2x20 | 0.006 | 0.002 | 0.008 | 0.02 | fastker, 1e-3 (1.7), 0.005, 0.001 | 1.60 | 0.50 | 3 | fastker, 1e-3 (1.7), 0.005, 0.001 | 1.60 | 0.50 | 3 | 0.00 | **closest, within** |
| w2-10 | w2@10 | ours (avx512) | node | 1e-8 | 2x20 | 0.006 | 0.002 | 0.008 | 0.02 | fastker, 1e-3 (1.7), 0.005, 0.001 | 1.60 | 0.50 | 3 | fastker, 1e-3 (1.7), 0.005, 0.001 | 1.60 | 0.50 | 3 | 0.00 | **closest, within** |
| w2-100 | w2@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.196 | 0.079 | 0.275 | 0.44 | fastker, 3e-3 (17.9), 0.559, 0.013 | 0.49 | 0.14 | 1 | fastker, 3e-3 (17.9), 0.559, 0.013 | 0.49 | 0.14 | 1 | 0.91 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.157 | 0.117 | 0.274 | 0.45 | fastker, 3e-5 (1.8), 0.756, 0.012 | 0.36 | 0.16 | 1 | fastker, 3e-4 (1.8), 0.700, 0.011 | 0.39 | 0.17 | 1 | 0.58 |  |
| w2-100 | w2@100 | ours (avx512) | node | 1e-8 | 4x10 | 0.233 | 0.297 | 0.530 | 0.89 | fastker, 3e-7 (1.3), 1.138, 0.011 | 0.47 | 0.26 | 1 | fastker, 3e-7 (1.3), 1.138, 0.011 | 0.47 | 0.26 | 1 | 0.77 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-3 | 40x1 | 1.246 | 2.309 | 3.555 | 16.44 | fastker, 3e-3 (1.7), 38.281, 0.635 | 0.09 | 0.06 | 1 | fastker, 3e-3 (1.7), 38.281, 0.635 | 0.09 | 0.06 | 1 | 51.21 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-6 | 40x1 | 1.229 | 4.010 | 5.239 | 22.55 | fastker, 3e-4 (5.5), 40.027, 0.528 | 0.13 | 0.10 | 1 | fastker, 3e-4 (5.5), 40.027, 0.528 | 0.13 | 0.10 | 1 | 17.55 |  |
| w2-500 | w2@500 | ours (avx512) | node | 1e-8 | 4x10 | 2.709 | 5.677 | 8.386 | 9.64 | fastker, 3e-7 (7.2), 55.137, 0.537 | 0.15 | 0.10 | 1 | fastker, 3e-7 (7.2), 55.137, 0.537 | 0.15 | 0.10 | 1 | 22.81 |  |
| w3-10 | w3@10 | ours (avx512) | node | 1e-3 | 1x40 | 0.026 | 0.005 | 0.031 | 0.04 | fastker, 3e-3 (2.9), 0.011, 0.002 | 2.82 | 0.56 | 5 | fastker, 3e-3 (2.9), 0.011, 0.002 | 2.82 | 0.56 | 5 | 0.01 | **closest, within** |
| w3-10 | w3@10 | ours (avx512) | node | 1e-6 | 1x40 | 0.021 | 0.010 | 0.031 | 0.05 | default, 3e-4 (1.1), 0.036, 0.002 | 0.86 | 0.29 | 1 | default, 3e-4 (1.1), 0.036, 0.002 | 0.86 | 0.29 | 1 | 0.02 |  |
| w3-10 | w3@10 | ours (avx512) | node | 1e-8 | 1x40 | 0.027 | 0.007 | 0.034 | 0.05 | fastker, 1e-4 (1.6), 0.021, 0.001 | 1.62 | 0.35 | 2 | fastker, 1e-4 (1.6), 0.021, 0.001 | 1.62 | 0.35 | 2 | 0.00 | **closest, within** |
| w3-100 | w3@100 | ours (avx512) | node | 1e-3 | 40x1 | 1.185 | 2.133 | 3.318 | 10.20 | fastker, 3e-3 (22.8), 7.072, 1.002 | 0.47 | 0.35 | 1 | fastker, 3e-3 (22.8), 7.072, 1.002 | 0.47 | 0.35 | 1 | 15.71 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-6 | 40x1 | 0.523 | 3.703 | 4.226 | 11.25 | fastker, 3e-4 (5.5), 20.112, 0.895 | 0.21 | 0.19 | 1 | fastker, 3e-4 (5.5), 20.112, 0.895 | 0.21 | 0.19 | 1 | 8.95 |  |
| w3-100 | w3@100 | ours (avx512) | node | 1e-8 | 4x10 | 1.723 | 6.642 | 8.365 | 8.80 | fastker, 3e-7 (1.7), 25.201, 0.892 | 0.33 | 0.27 | 1 | fastker, 3e-7 (1.7), 25.201, 0.892 | 0.33 | 0.27 | 1 | 11.97 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-3 | 4x10 | 0.653 | 1.179 | 1.832 | 2.45 | fastker, 3e-3 (16.2), 3.700, 0.174 | 0.50 | 0.33 | 1 | fastker, 3e-3 (16.2), 3.700, 0.174 | 0.50 | 0.33 | 1 | 6.56 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-6 | 4x10 | 0.553 | 1.404 | 1.957 | 2.37 | fastker, 1e-4 (8.1), 4.505, 0.165 | 0.43 | 0.32 | 1 | fastker, 3e-4 (8.1), 4.396, 0.171 | 0.45 | 0.33 | 1 | 8.11 |  |
| w3u-200 | w3:1000000@200 | ours (avx512) | node | 1e-8 | 4x10 | 0.751 | 2.035 | 2.786 | 3.46 | fastker, 3e-7 (1.8), 5.842, 0.168 | 0.48 | 0.36 | 1 | fastker, 3e-7 (1.8), 5.842, 0.168 | 0.48 | 0.36 | 1 | 9.74 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.105 | 0.057 | 0.162 | 0.28 | fastker, 3e-3 (1.5), 0.159, 0.017 | 1.02 | 0.40 | 2 | fastker, 3e-3 (1.5), 0.159, 0.017 | 1.02 | 0.40 | 2 | 0.05 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.067 | 0.083 | 0.150 | 0.23 | fastker, 3e-4 (1.1), 0.188, 0.017 | 0.80 | 0.49 | 1 | fastker, 3e-4 (1.1), 0.188, 0.017 | 0.80 | 0.49 | 1 | 0.09 |  |
| cube-10 | w4-cube:100000@10 | ours (avx512) | node | 1e-8 | 2x20 | 0.104 | 0.144 | 0.248 | 0.29 | fastker, 1e-9 (5.6), 0.400, 0.016 | 0.62 | 0.37 | 1 | fastker, 1e-8 (5.6), 0.349, 0.017 | 0.71 | 0.43 | 1 | 0.23 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.149 | 0.034 | 0.183 | 0.37 | fastker, 1e-3 (1.4), 0.151, 0.024 | 1.21 | 0.27 | 2 | fastker, 3e-3 (1.4), 0.140, 0.022 | 1.31 | 0.29 | 2 | 0.14 | **closest, within** |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.083 | 0.085 | 0.168 | 0.28 | fastker, 3e-4 (1.3), 0.261, 0.015 | 0.64 | 0.35 | 1 | fastker, 3e-4 (1.3), 0.261, 0.015 | 0.64 | 0.35 | 1 | 0.08 |  |
| sphere-10 | w4-sphere:100000@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.112 | 0.152 | 0.264 | 0.46 | fastker, 1e-7 (2.1), 0.390, 0.016 | 0.68 | 0.41 | 1 | fastker, 1e-7 (2.1), 0.390, 0.016 | 0.68 | 0.41 | 1 | 0.17 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-3 | 1x40 | 0.214 | 0.119 | 0.333 | 0.22 | fastker, 3e-3 (3.2), 0.377, 0.022 | 0.88 | 0.34 | 1 | fastker, 3e-3 (3.2), 0.377, 0.022 | 0.88 | 0.34 | 1 | 0.14 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.130 | 0.190 | 0.320 | 0.40 | fastker, 3e-4 (2.3), 0.786, 0.019 | 0.41 | 0.25 | 1 | fastker, 3e-4 (2.3), 0.786, 0.019 | 0.41 | 0.25 | 1 | 0.16 |  |
| plum-10 | w4-plummer:100000@10 | ours (avx512) | node | 1e-8 | 1x40 | 0.172 | 0.459 | 0.631 | 0.34 | fastker, 3e-9 (15.9), 1.598, 0.018 | 0.39 | 0.29 | 1 | fastker, 1e-7 (16.0), 1.331, 0.018 | 0.47 | 0.35 | 1 | 0.39 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-3 | 4x10 | 0.193 | 0.067 | 0.260 | 0.41 | fastker, 3e-3 (2.8), 0.422, 0.019 | 0.62 | 0.17 | 1 | fastker, 3e-3 (2.8), 0.422, 0.019 | 0.62 | 0.17 | 1 | 0.20 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-6 | 4x10 | 0.140 | 0.146 | 0.286 | 0.37 | fastker, 3e-4 (7.0), 0.878, 0.015 | 0.33 | 0.17 | 1 | fastker, 3e-4 (7.0), 0.878, 0.015 | 0.33 | 0.17 | 1 | 0.29 |  |
| clus-10 | w4-clusters:100000@10 | ours (avx512) | node | 1e-8 | 4x10 | 0.189 | 0.335 | 0.524 | 0.78 | fastker, 1e-8 (10.8), 1.928, 0.015 | 0.27 | 0.18 | 1 | fastker, 3e-7 (10.9), 1.587, 0.015 | 0.33 | 0.21 | 1 | 0.66 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-3 | 1x1 | 0.467 | 0.886 | 1.353 | 0.08 | fastker, 3e-3 (22.8), 4.567, 0.010 | 0.30 | 0.19 | 1 | fastker, 3e-3 (22.8), 4.567, 0.010 | 0.30 | 0.19 | 1 | 0.67 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-6 | 1x1 | 0.713 | 1.238 | 1.951 | 0.10 | fastker, 1e-5 (4.1), 6.054, 0.007 | 0.32 | 0.20 | 1 | fastker, 3e-4 (4.1), 5.320, 0.007 | 0.37 | 0.23 | 1 | 0.31 |  |
| t1-w1-100 | w1@100 | ours (avx512) | t1 | 1e-8 | 1x1 | 0.714 | 2.883 | 3.597 | 0.23 | fastker, 3e-7 (1.2), 7.757, 0.007 | 0.46 | 0.37 | 1 | fastker, 3e-7 (1.2), 7.757, 0.007 | 0.46 | 0.37 | 1 | 0.41 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-3 | 4x10 | 0.093 | 0.075 | 0.168 | 0.28 | fastker, 3e-4 (4.5), 0.357, 0.006 | 0.47 | 0.21 | 1 | fastker, 3e-4 (4.5), 0.357, 0.006 | 0.47 | 0.21 | 1 | 0.31 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-6 | 1x40 | 0.146 | 0.202 | 0.348 | 0.41 | fastker, 3e-9 (1.4), 0.654, 0.006 | 0.53 | 0.31 | 1 | fastker, 3e-7 (1.5), 0.543, 0.006 | 0.64 | 0.38 | 1 | 0.48 |  |
| ck-w1-10 | w1@100+10i | ours (avx512) | node | 1e-8 | 1x40 | 0.118 | 0.335 | 0.453 | 0.44 | fastker, 3e-9 (19.8), 0.654, 0.006 | 0.69 | 0.52 | 1 | fastker, 3e-7 (20.6), 0.543, 0.006 | 0.83 | 0.62 | 1 | 0.48 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-3 | 4x10 | 0.647 | 0.235 | 0.882 | 0.82 | fastker, 1e-3 (5.6), 2.003, 0.111 | 0.44 | 0.12 | 1 | fastker, 3e-3 (5.6), 1.790, 0.117 | 0.49 | 0.14 | 1 | 1.73 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-6 | 40x1 | 0.317 | 0.620 | 0.937 | 2.29 | fastker, 1e-6 (3.7), 2.697, 0.091 | 0.35 | 0.24 | 1 | fastker, 1e-5 (3.8), 2.423, 0.092 | 0.39 | 0.27 | 1 | 1.46 |  |
| yk-w1-10 | w1:1000000@i10 | ours (avx512) | node | 1e-8 | 4x10 | 0.560 | 1.079 | 1.639 | 1.83 | fastker, 1e-9 (9.3), 4.939, 0.093 | 0.33 | 0.22 | 1 | fastker, 1e-9 (9.3), 4.939, 0.093 | 0.33 | 0.22 | 1 | 2.99 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.078 | 0.068 | 0.146 | 0.22 | fastker, 3e-3 (16.3), 0.441, 0.008 | 0.33 | 0.16 | 1 | fastker, 3e-3 (16.3), 0.441, 0.008 | 0.33 | 0.16 | 1 | 0.69 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.102 | 0.098 | 0.200 | 0.31 | fastker, 3e-4 (1.8), 0.478, 0.006 | 0.42 | 0.21 | 1 | fastker, 3e-4 (1.8), 0.478, 0.006 | 0.42 | 0.21 | 1 | 0.34 |  |
| dp-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 4x10 | 0.195 | 0.228 | 0.423 | 0.70 | fastker, 3e-7 (1.4), 0.680, 0.006 | 0.62 | 0.34 | 1 | fastker, 3e-7 (1.4), 0.680, 0.006 | 0.62 | 0.34 | 1 | 0.46 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-3 | 4x10 | 0.076 | 0.092 | 0.168 | 0.24 | fastker, 3e-3 (16.3), 0.442, 0.007 | 0.38 | 0.21 | 1 | fastker, 3e-3 (16.3), 0.442, 0.007 | 0.38 | 0.21 | 1 | 0.69 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-6 | 4x10 | 0.102 | 0.125 | 0.227 | 0.33 | fastker, 3e-4 (1.8), 0.492, 0.006 | 0.46 | 0.26 | 1 | fastker, 3e-4 (1.8), 0.492, 0.006 | 0.46 | 0.26 | 1 | 0.34 |  |
| cd-w1-100 | w1@100 | ours (avx512) | node | 1e-8 | 1x40 | 0.150 | 0.308 | 0.458 | 0.42 | fastker, 3e-7 (1.3), 0.702, 0.006 | 0.65 | 0.44 | 1 | fastker, 3e-7 (1.3), 0.702, 0.006 | 0.65 | 0.44 | 1 | 0.46 |  |

- node, ours (avx512): 51 cases; closest gmean 0.48 over 51 (0.07–2.82); within gmean 0.52 over 51 (0.07–2.82); flagged 9: w1-10 1e-3, w1-10 1e-6, w1-10 1e-8, w2-10 1e-3, w2-10 1e-6, w2-10 1e-8, w3-10 1e-3, w3-10 1e-8, sphere-10 1e-3
- t1, ours (avx512): 3 cases; closest gmean 0.35 over 3 (0.30–0.46); within gmean 0.37 over 3 (0.30–0.46); flagged 0

`flagged`'s trace list (`<id> <kind> <build> <eps> <ε> <split> <code>`), for CH9.1c2's stage `trace`:

```
w1-10 node fastker 1e-3 1e-3 4x10 ours(avx512)
w1-10 node fastker 1e-3 1e-6 4x10 ours(avx512)
w1-10 node fastker 1e-3 1e-8 2x20 ours(avx512)
w2-10 node fastker 1e-3 1e-3 4x10 ours(avx512)
w2-10 node fastker 1e-3 1e-6 2x20 ours(avx512)
w2-10 node fastker 1e-3 1e-8 2x20 ours(avx512)
w3-10 node fastker 3e-3 1e-3 1x40 ours(avx512)
w3-10 node fastker 1e-4 1e-8 1x40 ours(avx512)
sphere-10 node fastker 1e-3 1e-3 4x10 ours(avx512)
sphere-10 node fastker 3e-3 1e-3 4x10 ours(avx512)
```

`lv-w1-100`, FMM3D's per-level timers (CH6.2d's patched `timed` and `fastker-timed` builds) on W1 at kD = 100 at the
matched eps (3·10⁻³, 3·10⁻⁴, 10⁻⁵, 3·10⁻⁷), every core: `node/levels-lv-w1-100.md` (the errors) and `node/levels/`
(each launch's per-level lines), for CH9.1c2's trace by level. `t1-w1-100`, both codes on one thread:
`node/t1-t1-w1-100.md`, in the table above as kind `t1`.

## 4. Accuracy

`ch9-1c-tables.py accuracy <node>` (the crosscheck at 2 × 20, the dry run's split: both codes against the same sampled
direct sum, against FMM3D at 10⁻¹² at every target, and the worst box), in the archive's `tables/accuracy.md` (39 rows
of ours, 13 problems × 3 ε). The extremes of ours, each over ε:

| measure | worst, ÷ ε | case |
| --- | ---: | --- |
| relative ℓ2 of φ and of ∇φ at the 1,000 samples against the direct sum, every launch of ours (606: one node 414, rustfft 48, 2 and 4 nodes 96, the dipoles' rerun 48) | 0.335 (∇φ) | `dp-w1-100` at 10⁻⁶ |
| crosscheck: relative ℓ2 of φ and ∇φ at the samples (the direct sum) and at every target (FMM3D at 10⁻¹²) | 0.24 (all ∇φ) | `w1-100` at 10⁻⁶ |
| worst box (§9.1's box measure against FMM3D at 10⁻¹²), φ / ∇φ | 15.66 (∇φ) | `w2-500` at 10⁻⁶ (φ 5.20) |
| | 14.32 (∇φ) | `w1-500` at 10⁻⁸ (φ 10.59) |
| | 13.32 (φ) | `w1-500` at 10⁻³ (∇φ 12.46) |

## 5. The rustfft row (A20)

`fft-w1-500`: W1 at kD = 500 in the rustfft build (`--features rustfft`), the product and the rustfft φ step at each split,
launches a and b (`fft-w1-500-<ε>-<split>-<φ step>-<a|b>.md`); build + evaluation and the evaluation, the minimum over a
and b, at the best split (40 × 1 at every ε):

| ε | product: build + eval s | eval s | rustfft: build + eval s | eval s | eval rustfft ÷ product | φ, ∇φ (both; relative ℓ2 at the samples) |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 1e-3 | 2.335 | 1.580 | 2.183 | 1.432 | 0.91 | 1.14e-4, 1.49e-4 |
| 1e-6 | 3.224 | 2.225 | 2.968 | 1.966 | 0.88 | 5.71e-8, 1.20e-7 |
| 1e-8 | 5.400 | 4.043 | 5.164 | 3.809 | 0.94 | 5.30e-10, 5.89e-10 |

The product's checksums equal the default build's (`2ed8903f…`, `43c84381…`, `f482dfd9…`); the rustfft φ step's differ
(another rounding of the same transform). The evaluation ratio over the four splits 0.88–0.98.

## 6. What did not run, and the deviations

- Rows: the 79 rows beyond the two-hour budget (`ch9-1c-tables.py notrun`: CH9.1d, or CH9.1a2 first, off the list).
- FMM3D `default` on W2 at kD = 500 (the matrix's `K:fastker`): out of memory at 10⁻³ on Kathleen (the H5 and HR/H0/H8
  gates), not launched.
- Deviation from #344's protocol: ours at four splits, not one (the user, 2026-12-15); the crosscheck at 2 × 20 (the
  dry run's split, `CROSS_SPLIT`), accuracy only.
- Deviation from the plan: the dipole rows run again (ours only) after CH9.0c2a merged into `main` during the campaign
  (the roadmap's "labelled as the reference P2P's until CH9.0c"); the comparison takes the rerun, the first run is kept
  (`node/`, the table in §3). §1's split table is the campaign's first run (`node/`); with the rerun's dipole rows the
  means are 1.071 (4 × 10), 1.197 (2 × 20), 1.236 (1 × 40), 1.955 (40 × 1), the same reading.
- The campaign's dry run on the login node (`DRY_RUN=1`, before job 692477) ran the `grid` stage's import, which copies
  CH4.5's grid outputs into FMM3D's store: the job's own stage would have copied the same files.

## Reproduction

```sh
tools/kathleen/sync.sh
tools/kathleen/submit.sh --time=01:30:00 -- run.sbatch \
    'cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d --example helmholtz_boxes' \
    'CARGO_TARGET_DIR=target/rustfft cargo build --release -p tetraleaf-validate --features rustfft --example helmholtz_fmm3d'
R=/scratch/scratch/ucahtbe/fmm
tools/kathleen/submit.sh --time=05:00:00 --exclude=node-c11b-004,node-c11b-013,node-c11a-011 -- run.sbatch \
    "EPS=T3 SPLITS='40x1 4x10 2x20 1x40' CROSS_SPLIT=2x20 REPEAT=1 TIER=1,2 IMPORT=$R/logs/ch4-5 \
     ROWS='^(w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|lv-w1-100|t1-w1-100|ck-w1-10|yk-w1-10|dp-w1-100|cd-w1-100|fft-w1-500)\$' tools/helmholtz/ch9-1-runs.sh $R/runs/ch9-1b/node tier"
tools/kathleen/submit.sh --qos=small --nodes=4 --time=01:30:00 --exclude=node-c11b-004,node-c11b-013,node-c11a-011 -- \
    run.sbatch \
    "NODES=2 SPLITS='80x1 8x10' EPS=T3 TIER=1 ROWS='^(w1-500|w2-500|w3-100|w3u-200)\$' tools/helmholtz/ch9-1-runs.sh $R/runs/ch9-1b/nodes2 problems ours" \
    "NODES=4 SPLITS='160x1 16x10' EPS=T3 TIER=1 ROWS='^(w1-500|w2-500|w3-100|w3u-200)\$' tools/helmholtz/ch9-1-runs.sh $R/runs/ch9-1b/nodes4 problems ours"
tools/kathleen/submit.sh --time=01:00:00 -- run.sbatch \
    'cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d' \
    "EPS=T3 SPLITS='40x1 4x10 2x20 1x40' TIER=2 ROWS='^(dp-w1-100|cd-w1-100)\$' tools/helmholtz/ch9-1-runs.sh $R/runs/ch9-1b/node-dipoles problems ours"
D=fmm-archive/kathleen/runs/ch9-1b    # node-current: node with node-dipoles' ours-dp-*, ours-cd-*
python3 tools/helmholtz/ch9-1c-tables.py splits $D/node
python3 tools/helmholtz/ch9-1c-tables.py nodes 1=$D/node 2=$D/nodes2 4=$D/nodes4
python3 tools/helmholtz/ch9-1c-tables.py compare $D/node-current --machine K      # and flagged; accuracy, notrun on node
```
