# Helmholtz CH7.6: the locust runs, and the device path beside them

Helmholtz task CH7.6 ([docs/helmholtz/tasks/CH7.6.md](../../docs/helmholtz/tasks/CH7.6.md)), H7's one timing campaign:
the locust half of CH9.1's final comparison with FMM3D (CH9.1a1's campaign, `helmholtz-ch9-1a.md` §6, as CH9.1b ran it
on Kathleen), with the Helmholtz device path (CUDA on the H100, f64) beside our host path at the same cases, labelled
apart. The user, 2026-12-16, at the plan: the device at "1 × 72 only (Recommended)"; "All 16 rows (Recommended)"; the
dipole rows "Add the two rows (Recommended)" (`dp-w1-100`, `cd-w1-100`: 18 rows); the reading "As proposed
(Recommended)", fixed in the plan before any run. This report holds the runs and their tables; the reading of the
flagged cases (their traces) is CH9.1c2's.

Measured on 2026-12-16 from branch `tbetcke/h-ch7-6` (`main` at dd7dc6e9, CH7.5e, and this task's harness: the tree
synced at 8e394c0a, the binaries built from the Rust of 91ae1dd2, which no later commit of the campaign's changed):
release builds, rustc 1.99.0, BLAS threads 1, Open MPI of `tools/gh200/` (spack), CUDA 12.6,
`helmholtz_fmm3d compare --settings defaults` (`Case::defaults`: every builder setting the library's), FMM3D v2.1.0
(`default`, `fastker`; `timed`, `fastker-timed` for `levels`), relinked first (CH9.0b2's dipole driver). **The top's
byte cap: the library's default, 1 GiB per node (`TopBytes::PerNode(TOP_NODE_BYTES)`, CH8.9 under
`MultipoleBuffers::Shared`), which `Case::defaults` keeps; no run names another.** The host binary is the build without
the feature `cuda` (CH9.1b's code placement); the device's, `target/cuda`'s with it.

| run | what | time |
| --- | --- | --- |
| smoke | `compare --backend cuda` and the host on w1-10 at 10⁻⁶ (`smoke/`) | 12:06 |
| device dry run | the device at 1 × 72 on w1-500, w2-500, w3-100, w3u-200 at 10⁻³ and 10⁻⁸, a and b, every one exit 0, 5–16 s each (`devdry/`) | before the campaign |
| the campaign | `ch9-1-runs.sh … tier` (the line under "Reproduction"): 18 rows, 838 launches, every one exit 0: ours 408 (17 rows × 3 ε × 4 splits × a, b), the device 102 (17 × 3 × a, b), FMM3D's timed calls 228, the crosscheck 91, `levels` 8 | 12:10:01–13:47:10, 1 h 37 min |

locust is shared (the user's other projects run there as the same user): every launch was gated (`GATE=1`) and its line
in `runs.log` names the other users' CPU share before it and at its peak: 3–5 % on all 838 (no launch waited); the GPU
held no other process. The load average (ours included) peaked at 51.9 during the 72 × 1 launches. Raw outputs:
`fmm-archive/locust/runs/ch7-6/{node,smoke,devdry,grid-k,logs,tables}` beside the repository (never in it); `grid-k` is
Kathleen's CH9.1b grid (`GRID_DIR`), the matches' source.

## Summary

1. **The campaign ran as planned, in 1 h 37 min, no launch failed** (the plan's estimate: about 2.2 h for the host and
   FMM3D plus under 1 h for the device). `notrun` finds every one of the 18 locust rows' outputs (81 rows beyond the
   two-hour budget: CH9.1d or CH9.1a2, off the list).
2. **The node's split on locust: 4 × 18.** Over the 51 cases (17 rows × 3 ε), build + evaluation: 4 × 18 at a geometric
   mean of 1.078 of each case's best (best on 33), 2 × 36 1.350, 1 × 72 1.491, 72 × 1 1.786; none within 3 %. 72 × 1 is
   best on W1 and W2 at kD = 500 and W3 at kD = 100 at 10⁻³ and 10⁻⁶, W2 at kD = 100 at 10⁻³ and Yukawa at 10⁻⁶ (8 cases),
   as 40 × 1 on Kathleen's same cases (CH9.1b §1); 1 × 72 on 10 (W3 at kD = 10 at every ε, the four W1 rows at kD = 100
   at 10⁻⁸ (`w1-100`, `ck-w1-10`, `dp-w1-100`, `cd-w1-100`), `ck-w1-10` at 10⁻⁶, W2 at kD = 10 at 10⁻⁶, Plummer at 10⁻³).
3. **The host against FMM3D (CH9.1c1's reading; ours at each case's best split):** a geometric mean of 0.33 under the
   closest match and 0.34 within 5 % over the 51 cases (0.08–1.70; Kathleen's CH9.1b 0.48 and 0.52). **4 cases flagged
   above 1.1×:** W2 at kD = 10 at 10⁻⁶ (1.24 / 1.40), W3 at kD = 10 at 10⁻³ (1.70) and 10⁻⁶ (1.13), W4's cube at kD = 10
   at 10⁻³ (1.33): runs of 17–116 ms, where the build dominates (n* 2–3). Their traces are CH9.1c2's.
4. **The device path (labelled apart), against FMM3D at the host's matches: geometric mean 1.87 (closest) and 1.95
   (within 5 %); ranges 0.16–77.40 (closest) and 0.18–96.75 (within 5 %).** On the large rows (W1, W2 at kD = 500, W3 at kD = 100, W3 at N = 10⁶ and kD = 200,
   Yukawa) 0.45 (0.16–1.41); on the small rows 3.41, set by a build floor of about 0.38 s (the CUDA context and the
   device's attach) against runs of milliseconds. Valid on 48 of 51 cases (errors within 1.01× the host's best split's);
   the 3 others, W1 at kD = 10 at every ε, are one leaf at round-off (1.45e-15, 1.0211×), matched on the device's own
   errors.
5. **The device against the host: never faster on build + evaluation** (5.71× the host's best split, 3.83× its 1 × 72);
   **its evaluation 1.29× the best split's and 1.18× 1 × 72's, faster than 1 × 72 on 14 of 51 cases** (W3 at kD = 100 at
   0.34–0.55, W3 at N = 10⁶ 0.45–0.68, the cube 0.64–0.96, and five more), and on the large rows 0.80× 1 × 72's. Its build
   is 1 × 72's plus 0.32–2.71 s (median 0.42 s: the attach, the tables' upload); the first evaluation (the kernels'
   compiles, apart) 0.37–2.15 s above the second.
6. **Per kind (§4), the device's time per call includes its transfers (the per-call host-store regions until CH7.8):**
   summed over the 51 cases against 1 × 72, M2L 0.82×, the leaf step with the evaluation's rest (L2P + M2P + P2P, the
   exchanges, the charges' upload and the output's download) 0.40×; P2M 10.1×, P2L 9.8×, L2L 5.3×, M2M 4.2× (a level
   call with no work still moves its level's regions: 7–56 ms on the four large rows). The device's M2L per V pair on W3 at
   kD = 100, 10⁻⁶: 22 ns on level 5 (waves) against the host's 39 ns. One evaluation moves up to 14.5 GB up and 7.7 GB
   down (W2 at kD = 500, 10⁻⁸): CH7.8's baseline.
7. **Accuracy:** ours within ε at the samples on every launch, host and device (at most 0.36 ε, `cd-w1-100` at 10⁻⁶ ∇φ,
   both); in the crosscheck at most 0.27 ε (all ∇φ, W1 at kD = 100, 10⁻⁶); the worst box at most 15.66 ε (W2 at kD = 500,
   10⁻⁶, ∇φ), as Kathleen's (15.66 ε, the same case).
8. **Determinism:** each of the 51 host cases has one checksum over its four splits and both launches; each device case
   one over its two launches; the device's differ from the host's (its contracts, not bit for bit; the plan's constraint 2).

## 1. The node's split (CH9.1b's question on locust)

`ch9-1c-tables.py splits <node>` (`fmm-archive/.../tables/splits.md`):

Ours per split, each the minimum over launches a and b; ÷ best: the case's best split on the same measure (docs/helmholtz/tasks/CH9.1b.md).

| row | code | ε | 72x1 build + eval s (÷ best) | 4x18 build + eval s (÷ best) | 2x36 build + eval s (÷ best) | 1x72 build + eval s (÷ best) | 72x1 eval s (÷ best) | 4x18 eval s (÷ best) | 2x36 eval s (÷ best) | 1x72 eval s (÷ best) | best |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| cd-w1-100 | ours (neon) | 1e-3 | 0.103 (1.11) | 0.093 (1.00) | 0.114 (1.23) | 0.141 (1.52) | 0.058 (1.12) | 0.052 (1.00) | 0.054 (1.04) | 0.058 (1.12) | 4x18 |
| cd-w1-100 | ours (neon) | 1e-6 | 0.157 (1.22) | 0.129 (1.00) | 0.152 (1.18) | 0.162 (1.26) | 0.066 (1.12) | 0.059 (1.00) | 0.060 (1.02) | 0.064 (1.08) | 4x18 |
| cd-w1-100 | ours (neon) | 1e-8 | 0.459 (1.90) | 0.249 (1.03) | 0.265 (1.10) | 0.241 (1.00) | 0.243 (1.56) | 0.157 (1.01) | 0.156 (1.00) | 0.156 (1.00) | 1x72 |
| ck-w1-10 | ours (neon) | 1e-3 | 0.131 (1.27) | 0.103 (1.00) | 0.125 (1.21) | 0.134 (1.30) | 0.042 (1.08) | 0.039 (1.00) | 0.040 (1.03) | 0.043 (1.10) | 4x18 |
| ck-w1-10 | ours (neon) | 1e-6 | 0.748 (3.82) | 0.205 (1.05) | 0.216 (1.10) | 0.196 (1.00) | 0.382 (3.47) | 0.116 (1.05) | 0.114 (1.04) | 0.110 (1.00) | 1x72 |
| ck-w1-10 | ours (neon) | 1e-8 | 0.727 (4.20) | 0.192 (1.11) | 0.196 (1.13) | 0.173 (1.00) | 0.406 (4.02) | 0.109 (1.08) | 0.104 (1.03) | 0.101 (1.00) | 1x72 |
| clus-10 | ours (neon) | 1e-3 | 0.229 (1.54) | 0.149 (1.00) | 0.194 (1.30) | 0.183 (1.23) | 0.049 (1.00) | 0.049 (1.00) | 0.055 (1.12) | 0.059 (1.20) | 4x18 |
| clus-10 | ours (neon) | 1e-6 | 0.344 (2.39) | 0.144 (1.00) | 0.189 (1.31) | 0.201 (1.40) | 0.130 (1.86) | 0.070 (1.00) | 0.075 (1.07) | 0.077 (1.10) | 4x18 |
| clus-10 | ours (neon) | 1e-8 | 0.623 (2.66) | 0.234 (1.00) | 0.275 (1.18) | 0.272 (1.16) | 0.304 (2.00) | 0.152 (1.00) | 0.158 (1.04) | 0.156 (1.03) | 4x18 |
| cube-10 | ours (neon) | 1e-3 | 0.207 (1.78) | 0.116 (1.00) | 0.153 (1.32) | 0.177 (1.53) | 0.030 (1.07) | 0.028 (1.00) | 0.030 (1.07) | 0.033 (1.18) | 4x18 |
| cube-10 | ours (neon) | 1e-6 | 0.261 (2.46) | 0.106 (1.00) | 0.142 (1.34) | 0.186 (1.75) | 0.139 (2.96) | 0.048 (1.02) | 0.047 (1.00) | 0.048 (1.02) | 4x18 |
| cube-10 | ours (neon) | 1e-8 | 0.344 (2.47) | 0.139 (1.00) | 0.150 (1.08) | 0.155 (1.12) | 0.211 (2.32) | 0.093 (1.02) | 0.091 (1.00) | 0.091 (1.00) | 4x18 |
| dp-w1-100 | ours (neon) | 1e-3 | 0.084 (1.11) | 0.076 (1.00) | 0.098 (1.29) | 0.124 (1.63) | 0.038 (1.12) | 0.034 (1.00) | 0.036 (1.06) | 0.040 (1.18) | 4x18 |
| dp-w1-100 | ours (neon) | 1e-6 | 0.137 (1.26) | 0.109 (1.00) | 0.132 (1.21) | 0.143 (1.31) | 0.045 (1.12) | 0.040 (1.00) | 0.042 (1.05) | 0.046 (1.15) | 4x18 |
| dp-w1-100 | ours (neon) | 1e-8 | 0.414 (2.17) | 0.202 (1.06) | 0.218 (1.14) | 0.191 (1.00) | 0.200 (1.85) | 0.111 (1.03) | 0.108 (1.00) | 0.108 (1.00) | 1x72 |
| plum-10 | ours (neon) | 1e-3 | 0.398 (1.83) | 0.220 (1.01) | 0.258 (1.19) | 0.217 (1.00) | 0.058 (1.00) | 0.062 (1.07) | 0.066 (1.14) | 0.071 (1.22) | 1x72 |
| plum-10 | ours (neon) | 1e-6 | 0.424 (2.59) | 0.164 (1.00) | 0.201 (1.23) | 0.211 (1.29) | 0.225 (2.53) | 0.091 (1.02) | 0.089 (1.00) | 0.090 (1.01) | 4x18 |
| plum-10 | ours (neon) | 1e-8 | 0.921 (3.05) | 0.302 (1.00) | 0.329 (1.09) | 0.320 (1.06) | 0.591 (2.70) | 0.224 (1.02) | 0.223 (1.02) | 0.219 (1.00) | 4x18 |
| sphere-10 | ours (neon) | 1e-3 | 0.160 (1.70) | 0.094 (1.00) | 0.122 (1.30) | 0.151 (1.61) | 0.025 (1.00) | 0.025 (1.00) | 0.028 (1.12) | 0.032 (1.28) | 4x18 |
| sphere-10 | ours (neon) | 1e-6 | 0.224 (2.29) | 0.098 (1.00) | 0.127 (1.30) | 0.168 (1.71) | 0.078 (1.77) | 0.044 (1.00) | 0.047 (1.07) | 0.050 (1.14) | 4x18 |
| sphere-10 | ours (neon) | 1e-8 | 0.342 (2.65) | 0.129 (1.00) | 0.145 (1.12) | 0.155 (1.20) | 0.162 (2.13) | 0.076 (1.00) | 0.076 (1.00) | 0.076 (1.00) | 4x18 |
| w1-10 | ours (neon) | 1e-3 | 0.010 (3.33) | 0.003 (1.00) | 0.005 (1.67) | 0.006 (2.00) | 0.001 (1.00) | 0.001 (1.00) | 0.002 (2.00) | 0.002 (2.00) | 4x18 |
| w1-10 | ours (neon) | 1e-6 | 0.010 (3.33) | 0.003 (1.00) | 0.005 (1.67) | 0.006 (2.00) | 0.001 (1.00) | 0.001 (1.00) | 0.002 (2.00) | 0.002 (2.00) | 4x18 |
| w1-10 | ours (neon) | 1e-8 | 0.010 (3.33) | 0.003 (1.00) | 0.005 (1.67) | 0.006 (2.00) | 0.001 (1.00) | 0.001 (1.00) | 0.002 (2.00) | 0.002 (2.00) | 4x18 |
| w1-100 | ours (neon) | 1e-3 | 0.076 (1.09) | 0.070 (1.00) | 0.092 (1.31) | 0.116 (1.66) | 0.030 (1.07) | 0.028 (1.00) | 0.029 (1.04) | 0.032 (1.14) | 4x18 |
| w1-100 | ours (neon) | 1e-6 | 0.129 (1.26) | 0.102 (1.00) | 0.126 (1.24) | 0.132 (1.29) | 0.037 (1.09) | 0.034 (1.00) | 0.035 (1.03) | 0.037 (1.09) | 4x18 |
| w1-100 | ours (neon) | 1e-8 | 0.396 (2.29) | 0.185 (1.07) | 0.198 (1.14) | 0.173 (1.00) | 0.184 (2.09) | 0.093 (1.06) | 0.088 (1.00) | 0.089 (1.01) | 1x72 |
| w1-500 | ours (neon) | 1e-3 | 1.089 (1.00) | 1.720 (1.58) | 2.628 (2.41) | 3.715 (3.41) | 0.679 (1.03) | 0.662 (1.00) | 0.690 (1.04) | 0.709 (1.07) | 72x1 |
| w1-500 | ours (neon) | 1e-6 | 1.718 (1.00) | 2.297 (1.34) | 3.278 (1.91) | 4.226 (2.46) | 1.113 (1.06) | 1.046 (1.00) | 1.076 (1.03) | 1.099 (1.05) | 72x1 |
| w1-500 | ours (neon) | 1e-8 | 3.149 (1.18) | 2.676 (1.00) | 3.201 (1.20) | 3.590 (1.34) | 2.534 (1.38) | 1.832 (1.00) | 1.849 (1.01) | 1.845 (1.01) | 4x18 |
| w2-10 | ours (neon) | 1e-3 | 0.016 (2.29) | 0.007 (1.00) | 0.008 (1.14) | 0.009 (1.29) | 0.002 (1.00) | 0.003 (1.50) | 0.003 (1.50) | 0.004 (2.00) | 4x18 |
| w2-10 | ours (neon) | 1e-6 | 0.081 (3.86) | 0.027 (1.29) | 0.028 (1.33) | 0.021 (1.00) | 0.005 (1.00) | 0.005 (1.00) | 0.005 (1.00) | 0.006 (1.20) | 1x72 |
| w2-10 | ours (neon) | 1e-8 | 0.012 (1.71) | 0.007 (1.00) | 0.007 (1.00) | 0.008 (1.14) | 0.003 (1.00) | 0.004 (1.33) | 0.004 (1.33) | 0.004 (1.33) | 4x18 |
| w2-100 | ours (neon) | 1e-3 | 0.088 (1.00) | 0.094 (1.07) | 0.129 (1.47) | 0.173 (1.97) | 0.039 (1.00) | 0.039 (1.00) | 0.043 (1.10) | 0.047 (1.21) | 72x1 |
| w2-100 | ours (neon) | 1e-6 | 0.193 (1.43) | 0.135 (1.00) | 0.171 (1.27) | 0.198 (1.47) | 0.072 (1.36) | 0.053 (1.00) | 0.055 (1.04) | 0.061 (1.15) | 4x18 |
| w2-100 | ours (neon) | 1e-8 | 0.571 (2.33) | 0.245 (1.00) | 0.266 (1.09) | 0.253 (1.03) | 0.254 (1.88) | 0.138 (1.02) | 0.135 (1.00) | 0.135 (1.00) | 4x18 |
| w2-500 | ours (neon) | 1e-3 | 1.493 (1.00) | 2.362 (1.58) | 3.640 (2.44) | 5.325 (3.57) | 0.998 (1.07) | 0.935 (1.00) | 1.003 (1.07) | 1.015 (1.09) | 72x1 |
| w2-500 | ours (neon) | 1e-6 | 2.274 (1.00) | 3.037 (1.34) | 4.392 (1.93) | 5.918 (2.60) | 1.621 (1.14) | 1.427 (1.00) | 1.490 (1.04) | 1.514 (1.06) | 72x1 |
| w2-500 | ours (neon) | 1e-8 | 4.337 (1.06) | 4.091 (1.00) | 4.990 (1.22) | 5.932 (1.45) | 3.584 (1.24) | 2.893 (1.00) | 2.947 (1.02) | 2.952 (1.02) | 4x18 |
| w3-10 | ours (neon) | 1e-3 | 0.073 (4.29) | 0.026 (1.53) | 0.025 (1.47) | 0.017 (1.00) | 0.002 (1.00) | 0.003 (1.50) | 0.003 (1.50) | 0.004 (2.00) | 1x72 |
| w3-10 | ours (neon) | 1e-6 | 0.063 (3.71) | 0.024 (1.41) | 0.026 (1.53) | 0.017 (1.00) | 0.009 (3.00) | 0.003 (1.00) | 0.003 (1.00) | 0.004 (1.33) | 1x72 |
| w3-10 | ours (neon) | 1e-8 | 0.098 (4.08) | 0.035 (1.46) | 0.038 (1.58) | 0.024 (1.00) | 0.021 (3.50) | 0.006 (1.00) | 0.006 (1.00) | 0.006 (1.00) | 1x72 |
| w3-100 | ours (neon) | 1e-3 | 2.745 (1.00) | 3.475 (1.27) | 4.878 (1.78) | 7.166 (2.61) | 2.345 (1.08) | 2.165 (1.00) | 2.283 (1.05) | 2.302 (1.06) | 72x1 |
| w3-100 | ours (neon) | 1e-6 | 3.457 (1.00) | 3.852 (1.11) | 5.266 (1.52) | 7.421 (2.15) | 3.124 (1.21) | 2.589 (1.00) | 2.691 (1.04) | 2.691 (1.04) | 72x1 |
| w3-100 | ours (neon) | 1e-8 | 5.148 (1.25) | 4.132 (1.00) | 5.113 (1.24) | 6.270 (1.52) | 4.789 (1.53) | 3.139 (1.00) | 3.191 (1.02) | 3.170 (1.01) | 4x18 |
| w3u-200 | ours (neon) | 1e-3 | 1.568 (1.57) | 1.001 (1.00) | 1.410 (1.41) | 1.933 (1.93) | 1.237 (2.25) | 0.554 (1.01) | 0.555 (1.01) | 0.549 (1.00) | 4x18 |
| w3u-200 | ours (neon) | 1e-6 | 1.423 (1.30) | 1.097 (1.00) | 1.516 (1.38) | 2.056 (1.87) | 1.166 (1.85) | 0.639 (1.02) | 0.634 (1.01) | 0.629 (1.00) | 4x18 |
| w3u-200 | ours (neon) | 1e-8 | 2.972 (1.83) | 1.621 (1.00) | 1.837 (1.13) | 1.926 (1.19) | 2.501 (2.03) | 1.258 (1.02) | 1.257 (1.02) | 1.235 (1.00) | 4x18 |
| yk-w1-10 | ours (neon) | 1e-3 | 0.536 (1.05) | 0.512 (1.00) | 0.817 (1.60) | 1.213 (2.37) | 0.174 (1.09) | 0.160 (1.00) | 0.181 (1.13) | 0.184 (1.15) | 4x18 |
| yk-w1-10 | ours (neon) | 1e-6 | 0.470 (1.00) | 0.592 (1.26) | 0.906 (1.93) | 1.346 (2.86) | 0.325 (1.10) | 0.296 (1.00) | 0.317 (1.07) | 0.324 (1.09) | 72x1 |
| yk-w1-10 | ours (neon) | 1e-8 | 0.992 (1.22) | 0.815 (1.00) | 1.087 (1.33) | 1.443 (1.77) | 0.730 (1.34) | 0.543 (1.00) | 0.561 (1.03) | 0.567 (1.04) | 4x18 |

- 72x1: build + evaluation gmean ÷ best 1.786 over 51 cases, best on 8; evaluation gmean ÷ best 1.454, best on 11
- 4x18: build + evaluation gmean ÷ best 1.078 over 51 cases, best on 33; evaluation gmean ÷ best 1.031, best on 34
- 2x36: build + evaluation gmean ÷ best 1.350 over 51 cases, best on 1; evaluation gmean ÷ best 1.099, best on 11
- 1x72: build + evaluation gmean ÷ best 1.491 over 51 cases, best on 10; evaluation gmean ÷ best 1.150, best on 12
- The node's best split: 4x18; none within 3% of it

## 2. The comparison (the host against FMM3D)

`ch9-1c-tables.py compare <node> --machine L --grid-dir <grid-k>` (CH9.1c1's reading; the device's launches, `dev-*`, are
not read here). The within-5 % match of W2 at kD = 10, 10⁻⁶ (`default` at 1e-7, factor 4.5·10⁷) is the rule's (B13):
FMM3D at 1e-7 is a direct sum on that tree (its error 10⁻¹⁵) and within 5 % of the closest's time.

Ours: build + one evaluation, the faster of launches a and b; FMM3D: the faster build's call at the match (within a factor 10 of the closer build's match), a and b's faster; flagged above 1.1× under either match (docs/helmholtz/tasks/CH9.1c1.md).

| row | case | code | kind | ε | split | build s | evaluate s | ours s | ours GB | closest: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | within 5 %: build, eps (factor), call s, tree s | ours ÷ FMM3D | evaluate ÷ (call − tree) | n* | FMM3D GB | flag |
| --- | --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| w1-10 | w1@10 | ours (neon) | node | 1e-3 | 4x18 | 0.002 | 0.001 | 0.003 | 0.04 | default, 1e-4 (1.3), 0.005, 0.000 | 0.60 | 0.20 | 1 | fastker, 1e-3 (1.7), 0.004, 0.000 | 0.75 | 0.25 | 1 | 0.01 |  |
| w1-10 | w1@10 | ours (neon) | node | 1e-6 | 4x18 | 0.002 | 0.001 | 0.003 | 0.04 | default, 1e-4 (1.3), 0.005, 0.000 | 0.60 | 0.20 | 1 | fastker, 1e-3 (1.7), 0.004, 0.000 | 0.75 | 0.25 | 1 | 0.01 |  |
| w1-10 | w1@10 | ours (neon) | node | 1e-8 | 4x18 | 0.002 | 0.001 | 0.003 | 0.03 | default, 1e-4 (1.3), 0.005, 0.000 | 0.60 | 0.20 | 1 | fastker, 1e-3 (1.7), 0.004, 0.000 | 0.75 | 0.25 | 1 | 0.01 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.041 | 0.029 | 0.070 | 0.27 | fastker, 3e-3 (22.7), 0.287, 0.006 | 0.24 | 0.10 | 1 | fastker, 3e-3 (22.7), 0.287, 0.006 | 0.24 | 0.10 | 1 | 0.69 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.068 | 0.034 | 0.102 | 0.42 | default, 1e-5 (3.6), 0.377, 0.006 | 0.27 | 0.09 | 1 | default, 3e-4 (3.6), 0.328, 0.006 | 0.31 | 0.11 | 1 | 1.38 |  |
| w1-100 | w1@100 | ours (neon) | node | 1e-8 | 1x72 | 0.084 | 0.089 | 0.173 | 0.57 | fastker, 3e-7 (1.2), 0.605, 0.004 | 0.29 | 0.15 | 1 | fastker, 3e-7 (1.2), 0.605, 0.004 | 0.29 | 0.15 | 1 | 0.47 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-3 | 72x1 | 0.410 | 0.679 | 1.089 | 27.82 | fastker, 3e-3 (1.6), 14.369, 0.127 | 0.08 | 0.05 | 1 | fastker, 3e-3 (1.6), 14.369, 0.127 | 0.08 | 0.05 | 1 | 27.00 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-6 | 72x1 | 0.605 | 1.113 | 1.718 | 38.00 | default, 3e-4 (2.8), 18.951, 0.132 | 0.09 | 0.06 | 1 | default, 3e-4 (2.8), 18.951, 0.132 | 0.09 | 0.06 | 1 | 47.82 |  |
| w1-500 | w1@500 | ours (neon) | node | 1e-8 | 4x18 | 0.839 | 1.837 | 2.676 | 8.77 | fastker, 3e-9 (10.3), 25.795, 0.106 | 0.10 | 0.07 | 1 | fastker, 3e-7 (10.3), 23.138, 0.107 | 0.12 | 0.08 | 1 | 12.81 |  |
| w2-10 | w2@10 | ours (neon) | node | 1e-3 | 4x18 | 0.004 | 0.003 | 0.007 | 0.03 | default, 1e-3 (1.8), 0.010, 0.001 | 0.70 | 0.33 | 1 | default, 3e-3 (1.8), 0.009, 0.001 | 0.78 | 0.38 | 1 | 0.02 |  |
| w2-10 | w2@10 | ours (neon) | node | 1e-6 | 1x72 | 0.015 | 0.006 | 0.021 | 0.06 | default, 3e-4 (1.7), 0.017, 0.001 | 1.24 | 0.38 | 2 | default, 1e-7 (44925124.8), 0.015, 0.000 | 1.40 | 0.40 | 2 | 0.02 | **closest, within** |
| w2-10 | w2@10 | ours (neon) | node | 1e-8 | 4x18 | 0.003 | 0.004 | 0.007 | 0.04 | fastker, 1e-3 (1.7), 0.010, 0.000 | 0.70 | 0.40 | 1 | fastker, 1e-3 (1.7), 0.010, 0.000 | 0.70 | 0.40 | 1 | 0.01 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-3 | 72x1 | 0.049 | 0.039 | 0.088 | 3.17 | fastker, 3e-3 (16.7), 0.481, 0.009 | 0.18 | 0.08 | 1 | fastker, 3e-3 (16.7), 0.481, 0.009 | 0.18 | 0.08 | 1 | 0.93 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-6 | 4x18 | 0.081 | 0.054 | 0.135 | 0.60 | default, 1e-4 (1.8), 0.722, 0.010 | 0.19 | 0.08 | 1 | default, 3e-4 (1.8), 0.677, 0.011 | 0.20 | 0.08 | 1 | 2.73 |  |
| w2-100 | w2@100 | ours (neon) | node | 1e-8 | 4x18 | 0.106 | 0.139 | 0.245 | 1.07 | fastker, 3e-7 (1.3), 1.101, 0.008 | 0.22 | 0.13 | 1 | fastker, 3e-7 (1.3), 1.101, 0.008 | 0.22 | 0.13 | 1 | 0.78 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-3 | 72x1 | 0.494 | 0.999 | 1.493 | 25.33 | fastker, 3e-3 (1.7), 18.010, 0.272 | 0.08 | 0.06 | 1 | fastker, 3e-3 (1.7), 18.010, 0.272 | 0.08 | 0.06 | 1 | 51.38 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-6 | 72x1 | 0.648 | 1.626 | 2.274 | 35.79 | fastker, 3e-4 (5.7), 27.006, 0.231 | 0.08 | 0.06 | 1 | fastker, 3e-4 (5.7), 27.006, 0.231 | 0.08 | 0.06 | 1 | 17.75 |  |
| w2-500 | w2@500 | ours (neon) | node | 1e-8 | 4x18 | 1.197 | 2.894 | 4.091 | 11.14 | fastker, 3e-7 (7.2), 32.921, 0.230 | 0.12 | 0.09 | 1 | fastker, 3e-7 (7.2), 32.921, 0.230 | 0.12 | 0.09 | 1 | 23.07 |  |
| w3-10 | w3@10 | ours (neon) | node | 1e-3 | 1x72 | 0.013 | 0.004 | 0.017 | 0.07 | fastker, 3e-3 (2.9), 0.010, 0.001 | 1.70 | 0.44 | 3 | fastker, 3e-3 (2.9), 0.010, 0.001 | 1.70 | 0.44 | 3 | 0.02 | **closest, within** |
| w3-10 | w3@10 | ours (neon) | node | 1e-6 | 1x72 | 0.013 | 0.004 | 0.017 | 0.07 | default, 3e-4 (1.1), 0.015, 0.001 | 1.13 | 0.29 | 2 | default, 3e-4 (1.1), 0.015, 0.001 | 1.13 | 0.29 | 2 | 0.02 | **closest, within** |
| w3-10 | w3@10 | ours (neon) | node | 1e-8 | 1x72 | 0.018 | 0.006 | 0.024 | 0.12 | default, 3e-9 (7.9), 0.040, 0.001 | 0.60 | 0.15 | 1 | default, 1e-8 (8.0), 0.037, 0.001 | 0.65 | 0.17 | 1 | 0.05 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-3 | 72x1 | 0.397 | 2.348 | 2.745 | 19.62 | fastker, 3e-3 (22.8), 7.802, 0.585 | 0.35 | 0.33 | 1 | fastker, 3e-3 (22.8), 7.802, 0.585 | 0.35 | 0.33 | 1 | 15.73 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-6 | 72x1 | 0.333 | 3.124 | 3.457 | 23.86 | default, 3e-4 (5.4), 10.815, 0.584 | 0.32 | 0.31 | 1 | default, 3e-4 (5.4), 10.815, 0.584 | 0.32 | 0.31 | 1 | 21.94 |  |
| w3-100 | w3@100 | ours (neon) | node | 1e-8 | 4x18 | 0.993 | 3.139 | 4.132 | 8.77 | default, 3e-7 (1.7), 12.852, 0.591 | 0.32 | 0.26 | 1 | default, 3e-7 (1.7), 12.852, 0.591 | 0.32 | 0.26 | 1 | 29.77 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-3 | 4x18 | 0.447 | 0.554 | 1.001 | 4.62 | default, 3e-3 (16.2), 3.349, 0.138 | 0.30 | 0.17 | 1 | default, 3e-3 (16.2), 3.349, 0.138 | 0.30 | 0.17 | 1 | 49.36 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-6 | 4x18 | 0.458 | 0.639 | 1.097 | 4.96 | fastker, 1e-4 (5.8), 4.507, 0.114 | 0.24 | 0.15 | 1 | fastker, 3e-4 (5.8), 4.453, 0.114 | 0.25 | 0.15 | 1 | 8.16 |  |
| w3u-200 | w3:1000000@200 | ours (neon) | node | 1e-8 | 4x18 | 0.362 | 1.259 | 1.621 | 3.64 | fastker, 3e-7 (1.8), 5.015, 0.115 | 0.32 | 0.26 | 1 | fastker, 3e-7 (1.8), 5.015, 0.115 | 0.32 | 0.26 | 1 | 9.80 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.088 | 0.028 | 0.116 | 0.40 | default, 3e-3 (1.5), 0.087, 0.014 | 1.33 | 0.38 | 2 | default, 3e-3 (1.5), 0.087, 0.014 | 1.33 | 0.38 | 2 | 0.25 | **closest, within** |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.058 | 0.048 | 0.106 | 0.60 | fastker, 3e-4 (1.5), 0.238, 0.011 | 0.45 | 0.21 | 1 | fastker, 3e-4 (1.5), 0.238, 0.011 | 0.45 | 0.21 | 1 | 0.10 |  |
| cube-10 | w4-cube:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.046 | 0.093 | 0.139 | 0.49 | fastker, 1e-9 (5.6), 0.321, 0.012 | 0.43 | 0.30 | 1 | fastker, 1e-8 (5.6), 0.300, 0.011 | 0.46 | 0.32 | 1 | 0.25 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.069 | 0.025 | 0.094 | 0.28 | fastker, 1e-3 (1.7), 0.125, 0.013 | 0.75 | 0.22 | 1 | fastker, 3e-3 (1.7), 0.120, 0.014 | 0.78 | 0.24 | 1 | 0.14 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.054 | 0.044 | 0.098 | 0.42 | default, 3e-4 (1.8), 0.187, 0.014 | 0.52 | 0.25 | 1 | default, 3e-4 (1.8), 0.187, 0.014 | 0.52 | 0.25 | 1 | 0.30 |  |
| sphere-10 | w4-sphere:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.053 | 0.076 | 0.129 | 0.58 | default, 1e-7 (2.1), 0.482, 0.013 | 0.27 | 0.16 | 1 | default, 1e-7 (2.1), 0.482, 0.013 | 0.27 | 0.16 | 1 | 0.57 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-3 | 1x72 | 0.146 | 0.071 | 0.217 | 0.25 | fastker, 3e-3 (3.1), 0.269, 0.016 | 0.81 | 0.28 | 1 | fastker, 3e-3 (3.1), 0.269, 0.016 | 0.81 | 0.28 | 1 | 0.14 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.073 | 0.091 | 0.164 | 0.48 | default, 3e-4 (2.0), 0.515, 0.017 | 0.32 | 0.18 | 1 | default, 3e-4 (2.0), 0.515, 0.017 | 0.32 | 0.18 | 1 | 0.42 |  |
| plum-10 | w4-plummer:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.077 | 0.225 | 0.302 | 0.84 | default, 3e-8 (18.1), 1.398, 0.015 | 0.22 | 0.16 | 1 | default, 1e-7 (18.3), 1.351, 0.015 | 0.22 | 0.17 | 1 | 0.74 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-3 | 4x18 | 0.100 | 0.049 | 0.149 | 0.41 | fastker, 3e-3 (2.7), 0.304, 0.012 | 0.49 | 0.17 | 1 | fastker, 3e-3 (2.7), 0.304, 0.012 | 0.49 | 0.17 | 1 | 0.21 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-6 | 4x18 | 0.074 | 0.070 | 0.144 | 0.48 | default, 3e-4 (2.9), 0.553, 0.014 | 0.26 | 0.13 | 1 | default, 3e-4 (2.9), 0.553, 0.014 | 0.26 | 0.13 | 1 | 0.63 |  |
| clus-10 | w4-clusters:100000@10 | ours (neon) | node | 1e-8 | 4x18 | 0.082 | 0.152 | 0.234 | 0.86 | default, 1e-8 (11.1), 1.589, 0.012 | 0.15 | 0.10 | 1 | default, 3e-7 (11.4), 1.301, 0.012 | 0.18 | 0.12 | 1 | 1.11 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-3 | 4x18 | 0.064 | 0.039 | 0.103 | 0.38 | default, 3e-4 (5.1), 0.289, 0.006 | 0.36 | 0.14 | 1 | default, 3e-4 (5.1), 0.289, 0.006 | 0.36 | 0.14 | 1 | 1.23 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-6 | 1x72 | 0.086 | 0.110 | 0.196 | 0.66 | fastker, 3e-9 (1.4), 0.638, 0.004 | 0.31 | 0.17 | 1 | fastker, 3e-7 (1.5), 0.587, 0.004 | 0.33 | 0.19 | 1 | 0.49 |  |
| ck-w1-10 | w1@100+10i | ours (neon) | node | 1e-8 | 1x72 | 0.072 | 0.101 | 0.173 | 0.60 | fastker, 3e-9 (19.5), 0.638, 0.004 | 0.27 | 0.16 | 1 | fastker, 3e-7 (20.3), 0.587, 0.004 | 0.29 | 0.17 | 1 | 0.49 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-3 | 4x18 | 0.352 | 0.160 | 0.512 | 0.83 | fastker, 1e-3 (5.2), 1.145, 0.062 | 0.45 | 0.15 | 1 | fastker, 3e-3 (5.2), 1.061, 0.062 | 0.48 | 0.16 | 1 | 1.74 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-6 | 72x1 | 0.145 | 0.325 | 0.470 | 4.56 | fastker, 1e-6 (3.3), 2.094, 0.051 | 0.22 | 0.16 | 1 | fastker, 1e-5 (3.5), 1.988, 0.054 | 0.24 | 0.17 | 1 | 1.49 |  |
| yk-w1-10 | w1:1000000@i10 | ours (neon) | node | 1e-8 | 4x18 | 0.272 | 0.543 | 0.815 | 1.90 | fastker, 1e-9 (7.8), 3.007, 0.052 | 0.27 | 0.18 | 1 | fastker, 1e-9 (7.8), 3.007, 0.052 | 0.27 | 0.18 | 1 | 3.06 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.041 | 0.035 | 0.076 | 0.28 | fastker, 3e-3 (16.1), 0.314, 0.005 | 0.24 | 0.11 | 1 | fastker, 3e-3 (16.1), 0.314, 0.005 | 0.24 | 0.11 | 1 | 0.69 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.069 | 0.040 | 0.109 | 0.42 | default, 3e-4 (1.6), 0.336, 0.006 | 0.32 | 0.12 | 1 | default, 3e-4 (1.6), 0.336, 0.006 | 0.32 | 0.12 | 1 | 1.33 |  |
| dp-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 1x72 | 0.083 | 0.108 | 0.191 | 0.57 | default, 3e-7 (1.3), 0.670, 0.006 | 0.29 | 0.16 | 1 | default, 3e-7 (1.3), 0.670, 0.006 | 0.29 | 0.16 | 1 | 1.33 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-3 | 4x18 | 0.041 | 0.052 | 0.093 | 0.28 | fastker, 3e-3 (16.1), 0.335, 0.006 | 0.28 | 0.16 | 1 | fastker, 3e-3 (16.1), 0.335, 0.006 | 0.28 | 0.16 | 1 | 0.70 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-6 | 4x18 | 0.069 | 0.060 | 0.129 | 0.44 | default, 3e-4 (1.6), 0.347, 0.006 | 0.37 | 0.18 | 1 | default, 3e-4 (1.6), 0.347, 0.006 | 0.37 | 0.18 | 1 | 1.33 |  |
| cd-w1-100 | w1@100 | ours (neon) | node | 1e-8 | 1x72 | 0.084 | 0.157 | 0.241 | 0.58 | default, 3e-7 (1.3), 0.692, 0.006 | 0.35 | 0.23 | 1 | default, 3e-7 (1.3), 0.692, 0.006 | 0.35 | 0.23 | 1 | 1.32 |  |

- node, ours (neon): 51 cases; closest gmean 0.33 over 51 (0.08–1.70); within gmean 0.34 over 51 (0.08–1.70); flagged 4: w2-10 1e-6, w3-10 1e-3, w3-10 1e-6, cube-10 1e-3

## 3. The device path (labelled apart)

`ch9-1c-tables.py device <node> --machine L --grid-dir <grid-k>`: per case the device at 1 × 72 (one rank, the H100,
72 threads for the host's parts), the minimum build + second evaluation over launches a and b; the first evaluation
(the kernels' compiles) apart and in no ratio; FMM3D at the host's matches where the device's errors are within 1.01×
the host's best split's, else at the device's own (the plan's reading, fixed before the runs). The device runs the
library's defaults, which are the host's choices (the leaf size, the M2L per level, the near rules priced by the host's
cost model): no device-tuned default exists for Helmholtz (CH7.5g, off the list), and no default is read here.

The device path (labelled apart), build + one evaluation, the faster of launches a and b; errors at the samples over the host's best split's (valid ≤ 1.01: FMM3D at the host's matches, else on the device's own); ÷ host: the host's best split, and 1x72 (docs/helmholtz/tasks/CH7.6.md).

| row | case | ε | split | build s | evaluate s | device s | first evaluation s | φ | ∇φ | ÷ host errors | closest: build, eps | device ÷ FMM3D | evaluate ÷ (call − tree) | within 5 %: build, eps | device ÷ FMM3D | evaluate ÷ (call − tree) | host best split | ÷ host best | evaluate ÷ host best's | ÷ host 1x72 | evaluate ÷ host 1x72's |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| w1-10 | w1@10 | 1e-3 | 1x72 | 0.384 | 0.003 | 0.387 | 0.370 | 1.45e-15 | 1.75e-15 | 1.0211 | default, 1e-4 | 77.40 | 0.60 | fastker, 1e-3 | 96.75 | 0.75 | 4x18 | 129.00 | 3.00 | 64.50 | 1.50 |
| w1-10 | w1@10 | 1e-6 | 1x72 | 0.378 | 0.003 | 0.381 | 0.371 | 1.45e-15 | 1.75e-15 | 1.0211 | default, 1e-4 | 76.20 | 0.60 | fastker, 1e-3 | 95.25 | 0.75 | 4x18 | 127.00 | 3.00 | 63.50 | 1.50 |
| w1-10 | w1@10 | 1e-8 | 1x72 | 0.378 | 0.003 | 0.381 | 0.371 | 1.45e-15 | 1.75e-15 | 1.0211 | default, 1e-4 | 76.20 | 0.60 | fastker, 1e-3 | 95.25 | 0.75 | 4x18 | 127.00 | 3.00 | 63.50 | 1.50 |
| w1-100 | w1@100 | 1e-3 | 1x72 | 0.476 | 0.051 | 0.527 | 0.868 | 5.42e-05 | 9.06e-05 | 1.0000 | fastker, 3e-3 | 1.84 | 0.18 | fastker, 3e-3 | 1.84 | 0.18 | 4x18 | 7.53 | 1.76 | 4.54 | 1.59 |
| w1-100 | w1@100 | 1e-6 | 1x72 | 0.495 | 0.057 | 0.552 | 1.202 | 9.05e-08 | 2.59e-07 | 1.0000 | default, 1e-5 | 1.46 | 0.15 | default, 3e-4 | 1.68 | 0.18 | 4x18 | 5.41 | 1.68 | 4.18 | 1.54 |
| w1-100 | w1@100 | 1e-8 | 1x72 | 0.523 | 0.116 | 0.639 | 1.164 | 1.58e-10 | 2.19e-10 | 1.0000 | fastker, 3e-7 | 1.06 | 0.19 | fastker, 3e-7 | 1.06 | 0.19 | 1x72 | 3.69 | 1.30 | 3.69 | 1.30 |
| w1-500 | w1@500 | 1e-3 | 1x72 | 3.644 | 0.964 | 4.608 | 3.035 | 1.15e-04 | 1.67e-04 | 1.0000 | fastker, 3e-3 | 0.32 | 0.07 | fastker, 3e-3 | 0.32 | 0.07 | 72x1 | 4.23 | 1.42 | 1.24 | 1.36 |
| w1-500 | w1@500 | 1e-6 | 1x72 | 3.668 | 1.689 | 5.357 | 3.369 | 6.24e-08 | 2.05e-07 | 1.0000 | default, 3e-4 | 0.28 | 0.09 | default, 3e-4 | 0.28 | 0.09 | 72x1 | 3.12 | 1.52 | 1.27 | 1.52 |
| w1-500 | w1@500 | 1e-8 | 1x72 | 2.340 | 1.713 | 4.053 | 3.101 | 5.30e-10 | 5.87e-10 | 1.0000 | fastker, 3e-9 | 0.16 | 0.07 | fastker, 3e-7 | 0.18 | 0.07 | 4x18 | 1.51 | 0.93 | 1.13 | 0.93 |
| w2-10 | w2@10 | 1e-3 | 1x72 | 0.386 | 0.009 | 0.395 | 0.634 | 3.70e-05 | 9.48e-05 | 1.0000 | default, 1e-3 | 39.50 | 1.00 | default, 3e-3 | 43.89 | 1.12 | 4x18 | 56.43 | 3.00 | 43.89 | 2.25 |
| w2-10 | w2@10 | 1e-6 | 1x72 | 0.399 | 0.013 | 0.412 | 0.716 | 5.47e-08 | 2.16e-07 | 1.0000 | default, 3e-4 | 24.24 | 0.81 | default, 1e-7 | 27.47 | 0.87 | 1x72 | 19.62 | 2.17 | 19.62 | 2.17 |
| w2-10 | w2@10 | 1e-8 | 1x72 | 0.378 | 0.008 | 0.386 | 0.374 | 2.44e-15 | 7.14e-15 | 1.0041 | fastker, 1e-3 | 38.60 | 0.80 | fastker, 1e-3 | 38.60 | 0.80 | 4x18 | 55.14 | 2.00 | 48.25 | 2.00 |
| w2-100 | w2@100 | 1e-3 | 1x72 | 0.519 | 0.090 | 0.609 | 1.056 | 4.77e-05 | 7.74e-05 | 1.0000 | fastker, 3e-3 | 1.27 | 0.19 | fastker, 3e-3 | 1.27 | 0.19 | 72x1 | 6.92 | 2.31 | 3.52 | 1.91 |
| w2-100 | w2@100 | 1e-6 | 1x72 | 0.539 | 0.087 | 0.626 | 1.316 | 1.08e-07 | 2.63e-07 | 1.0000 | default, 1e-4 | 0.87 | 0.12 | default, 3e-4 | 0.92 | 0.13 | 4x18 | 4.64 | 1.61 | 3.16 | 1.43 |
| w2-100 | w2@100 | 1e-8 | 1x72 | 0.553 | 0.227 | 0.780 | 1.484 | 1.29e-10 | 1.03e-10 | 1.0000 | fastker, 3e-7 | 0.71 | 0.21 | fastker, 3e-7 | 0.71 | 0.21 | 4x18 | 3.18 | 1.63 | 3.08 | 1.68 |
| w2-500 | w2@500 | 1e-3 | 1x72 | 5.017 | 1.244 | 6.261 | 3.391 | 8.90e-05 | 9.83e-05 | 1.0000 | fastker, 3e-3 | 0.35 | 0.07 | fastker, 3e-3 | 0.35 | 0.07 | 72x1 | 4.19 | 1.25 | 1.18 | 1.22 |
| w2-500 | w2@500 | 1e-6 | 1x72 | 5.117 | 2.047 | 7.164 | 3.910 | 6.57e-08 | 1.72e-07 | 1.0000 | fastker, 3e-4 | 0.27 | 0.08 | fastker, 3e-4 | 0.27 | 0.08 | 72x1 | 3.15 | 1.26 | 1.21 | 1.34 |
| w2-500 | w2@500 | 1e-8 | 1x72 | 3.647 | 3.385 | 7.032 | 5.242 | 3.27e-10 | 1.83e-10 | 1.0000 | fastker, 3e-7 | 0.21 | 0.10 | fastker, 3e-7 | 0.21 | 0.10 | 4x18 | 1.72 | 1.17 | 1.19 | 1.14 |
| w3-10 | w3@10 | 1e-3 | 1x72 | 0.421 | 0.006 | 0.427 | 0.451 | 3.88e-05 | 6.58e-05 | 1.0000 | fastker, 3e-3 | 42.70 | 0.67 | fastker, 3e-3 | 42.70 | 0.67 | 1x72 | 25.12 | 1.50 | 25.12 | 1.50 |
| w3-10 | w3@10 | 1e-6 | 1x72 | 0.401 | 0.007 | 0.408 | 0.534 | 4.01e-08 | 1.24e-07 | 1.0000 | default, 3e-4 | 27.20 | 0.50 | default, 3e-4 | 27.20 | 0.50 | 1x72 | 24.00 | 1.75 | 24.00 | 1.75 |
| w3-10 | w3@10 | 1e-8 | 1x72 | 0.420 | 0.015 | 0.435 | 0.557 | 4.99e-12 | 2.31e-12 | 1.0000 | default, 3e-9 | 10.88 | 0.38 | default, 1e-8 | 11.76 | 0.42 | 1x72 | 18.12 | 2.50 | 18.12 | 2.50 |
| w3-100 | w3@100 | 1e-3 | 1x72 | 7.578 | 0.781 | 8.359 | 1.750 | 8.91e-05 | 9.84e-05 | 1.0000 | fastker, 3e-3 | 1.07 | 0.11 | fastker, 3e-3 | 1.07 | 0.11 | 72x1 | 3.05 | 0.33 | 1.17 | 0.34 |
| w3-100 | w3@100 | 1e-6 | 1x72 | 5.365 | 1.218 | 6.583 | 2.342 | 1.01e-07 | 2.13e-07 | 1.0000 | default, 3e-4 | 0.61 | 0.12 | default, 3e-4 | 0.61 | 0.12 | 72x1 | 1.90 | 0.39 | 0.89 | 0.45 |
| w3-100 | w3@100 | 1e-8 | 1x72 | 3.607 | 1.742 | 5.349 | 2.726 | 2.46e-10 | 3.60e-10 | 1.0000 | default, 3e-7 | 0.42 | 0.14 | default, 3e-7 | 0.42 | 0.14 | 4x18 | 1.29 | 0.55 | 0.85 | 0.55 |
| w3u-200 | w3:1000000@200 | 1e-3 | 1x72 | 1.762 | 0.365 | 2.127 | 1.552 | 1.04e-04 | 1.55e-04 | 1.0000 | default, 3e-3 | 0.64 | 0.11 | default, 3e-3 | 0.64 | 0.11 | 4x18 | 2.12 | 0.66 | 1.10 | 0.66 |
| w3u-200 | w3:1000000@200 | 1e-6 | 1x72 | 1.765 | 0.429 | 2.194 | 1.853 | 7.98e-08 | 1.80e-07 | 1.0000 | fastker, 1e-4 | 0.49 | 0.10 | fastker, 3e-4 | 0.49 | 0.10 | 4x18 | 2.00 | 0.67 | 1.07 | 0.68 |
| w3u-200 | w3:1000000@200 | 1e-8 | 1x72 | 1.116 | 0.557 | 1.673 | 1.823 | 3.78e-10 | 6.28e-10 | 1.0000 | fastker, 3e-7 | 0.33 | 0.11 | fastker, 3e-7 | 0.33 | 0.11 | 4x18 | 1.03 | 0.44 | 0.87 | 0.45 |
| cube-10 | w4-cube:100000@10 | 1e-3 | 1x72 | 0.693 | 0.021 | 0.714 | 0.474 | 5.00e-05 | 9.95e-05 | 1.0000 | default, 3e-3 | 8.21 | 0.29 | default, 3e-3 | 8.21 | 0.29 | 4x18 | 6.16 | 0.75 | 4.03 | 0.64 |
| cube-10 | w4-cube:100000@10 | 1e-6 | 1x72 | 0.541 | 0.046 | 0.587 | 0.592 | 6.10e-08 | 2.50e-07 | 1.0000 | fastker, 3e-4 | 2.47 | 0.20 | fastker, 3e-4 | 2.47 | 0.20 | 4x18 | 5.54 | 0.96 | 3.16 | 0.96 |
| cube-10 | w4-cube:100000@10 | 1e-8 | 1x72 | 0.469 | 0.079 | 0.548 | 0.924 | 1.61e-11 | 4.61e-12 | 1.0000 | fastker, 1e-9 | 1.71 | 0.26 | fastker, 1e-8 | 1.83 | 0.27 | 4x18 | 3.94 | 0.85 | 3.54 | 0.87 |
| sphere-10 | w4-sphere:100000@10 | 1e-3 | 1x72 | 0.558 | 0.038 | 0.596 | 0.642 | 2.74e-05 | 6.04e-07 | 1.0000 | fastker, 1e-3 | 4.77 | 0.34 | fastker, 3e-3 | 4.97 | 0.36 | 4x18 | 6.34 | 1.52 | 3.95 | 1.19 |
| sphere-10 | w4-sphere:100000@10 | 1e-6 | 1x72 | 0.520 | 0.061 | 0.581 | 0.686 | 4.21e-08 | 1.80e-09 | 1.0000 | default, 3e-4 | 3.11 | 0.35 | default, 3e-4 | 3.11 | 0.35 | 4x18 | 5.93 | 1.39 | 3.46 | 1.20 |
| sphere-10 | w4-sphere:100000@10 | 1e-8 | 1x72 | 0.500 | 0.107 | 0.607 | 1.040 | 6.73e-12 | 2.25e-12 | 1.0000 | default, 1e-7 | 1.26 | 0.23 | default, 1e-7 | 1.26 | 0.23 | 4x18 | 4.71 | 1.41 | 3.92 | 1.37 |
| plum-10 | w4-plummer:100000@10 | 1e-3 | 1x72 | 0.696 | 0.065 | 0.761 | 0.692 | 4.91e-05 | 8.34e-05 | 1.0000 | fastker, 3e-3 | 2.83 | 0.26 | fastker, 3e-3 | 2.83 | 0.26 | 1x72 | 3.51 | 0.92 | 3.51 | 0.92 |
| plum-10 | w4-plummer:100000@10 | 1e-6 | 1x72 | 0.536 | 0.151 | 0.687 | 0.847 | 8.36e-08 | 2.74e-07 | 1.0000 | default, 3e-4 | 1.33 | 0.30 | default, 3e-4 | 1.33 | 0.30 | 4x18 | 4.19 | 1.66 | 3.26 | 1.68 |
| plum-10 | w4-plummer:100000@10 | 1e-8 | 1x72 | 0.556 | 0.328 | 0.884 | 1.436 | 2.20e-12 | 6.90e-12 | 1.0000 | default, 3e-8 | 0.63 | 0.24 | default, 1e-7 | 0.65 | 0.25 | 4x18 | 2.93 | 1.46 | 2.76 | 1.50 |
| clus-10 | w4-clusters:100000@10 | 1e-3 | 1x72 | 0.638 | 0.044 | 0.682 | 0.753 | 4.65e-05 | 6.80e-05 | 1.0000 | fastker, 3e-3 | 2.24 | 0.15 | fastker, 3e-3 | 2.24 | 0.15 | 4x18 | 4.58 | 0.90 | 3.73 | 0.75 |
| clus-10 | w4-clusters:100000@10 | 1e-6 | 1x72 | 0.525 | 0.087 | 0.612 | 0.848 | 7.65e-08 | 2.34e-07 | 1.0000 | default, 3e-4 | 1.11 | 0.16 | default, 3e-4 | 1.11 | 0.16 | 4x18 | 4.25 | 1.24 | 3.04 | 1.12 |
| clus-10 | w4-clusters:100000@10 | 1e-8 | 1x72 | 0.560 | 0.231 | 0.791 | 1.336 | 2.43e-12 | 9.45e-12 | 1.0000 | default, 1e-8 | 0.50 | 0.15 | default, 3e-7 | 0.61 | 0.18 | 4x18 | 3.38 | 1.52 | 2.91 | 1.48 |
| ck-w1-10 | w1@100+10i | 1e-3 | 1x72 | 0.490 | 0.058 | 0.548 | 1.196 | 3.48e-07 | 8.74e-07 | 1.0000 | default, 3e-4 | 1.90 | 0.20 | default, 3e-4 | 1.90 | 0.20 | 4x18 | 5.32 | 1.49 | 4.09 | 1.35 |
| ck-w1-10 | w1@100+10i | 1e-6 | 1x72 | 0.524 | 0.165 | 0.689 | 1.083 | 5.73e-11 | 6.72e-11 | 1.0000 | fastker, 3e-9 | 1.08 | 0.26 | fastker, 3e-7 | 1.17 | 0.28 | 1x72 | 3.52 | 1.50 | 3.52 | 1.50 |
| ck-w1-10 | w1@100+10i | 1e-8 | 1x72 | 0.509 | 0.143 | 0.652 | 0.826 | 3.58e-12 | 4.94e-12 | 1.0000 | fastker, 3e-9 | 1.02 | 0.23 | fastker, 3e-7 | 1.11 | 0.25 | 1x72 | 3.77 | 1.42 | 3.77 | 1.42 |
| yk-w1-10 | w1:1000000@i10 | 1e-3 | 1x72 | 1.507 | 0.112 | 1.619 | 0.545 | 1.78e-05 | 2.59e-05 | 1.0000 | fastker, 1e-3 | 1.41 | 0.10 | fastker, 3e-3 | 1.53 | 0.11 | 4x18 | 3.16 | 0.70 | 1.33 | 0.61 |
| yk-w1-10 | w1:1000000@i10 | 1e-6 | 1x72 | 1.470 | 0.329 | 1.799 | 0.853 | 8.11e-09 | 1.95e-08 | 1.0000 | fastker, 1e-6 | 0.86 | 0.16 | fastker, 1e-5 | 0.90 | 0.17 | 72x1 | 3.83 | 1.01 | 1.34 | 1.01 |
| yk-w1-10 | w1:1000000@i10 | 1e-8 | 1x72 | 1.191 | 0.550 | 1.741 | 1.397 | 1.60e-12 | 7.03e-12 | 1.0000 | fastker, 1e-9 | 0.58 | 0.19 | fastker, 1e-9 | 0.58 | 0.19 | 4x18 | 2.14 | 1.01 | 1.21 | 0.97 |
| dp-w1-100 | w1@100 | 1e-3 | 1x72 | 0.478 | 0.061 | 0.539 | 0.957 | 7.56e-05 | 4.38e-05 | 1.0000 | fastker, 3e-3 | 1.72 | 0.20 | fastker, 3e-3 | 1.72 | 0.20 | 4x18 | 7.09 | 1.74 | 4.35 | 1.49 |
| dp-w1-100 | w1@100 | 1e-6 | 1x72 | 0.499 | 0.070 | 0.569 | 1.292 | 2.92e-07 | 3.60e-07 | 1.0000 | default, 3e-4 | 1.69 | 0.21 | default, 3e-4 | 1.69 | 0.21 | 4x18 | 5.22 | 1.75 | 3.98 | 1.52 |
| dp-w1-100 | w1@100 | 1e-8 | 1x72 | 0.523 | 0.132 | 0.655 | 1.459 | 3.22e-10 | 1.89e-10 | 1.0000 | default, 3e-7 | 0.98 | 0.20 | default, 3e-7 | 0.98 | 0.20 | 1x72 | 3.43 | 1.22 | 3.43 | 1.22 |
| cd-w1-100 | w1@100 | 1e-3 | 1x72 | 0.478 | 0.077 | 0.555 | 1.775 | 7.56e-05 | 4.38e-05 | 1.0000 | fastker, 3e-3 | 1.66 | 0.23 | fastker, 3e-3 | 1.66 | 0.23 | 4x18 | 5.97 | 1.48 | 3.94 | 1.31 |
| cd-w1-100 | w1@100 | 1e-6 | 1x72 | 0.492 | 0.087 | 0.579 | 1.385 | 2.92e-07 | 3.60e-07 | 1.0000 | default, 3e-4 | 1.67 | 0.26 | default, 3e-4 | 1.67 | 0.26 | 4x18 | 4.49 | 1.45 | 3.57 | 1.36 |
| cd-w1-100 | w1@100 | 1e-8 | 1x72 | 0.517 | 0.173 | 0.690 | 1.707 | 3.22e-10 | 1.88e-10 | 1.0000 | default, 3e-7 | 1.00 | 0.25 | default, 3e-7 | 1.00 | 0.25 | 1x72 | 2.86 | 1.10 | 2.86 | 1.10 |

- device ÷ FMM3D: closest 1.87 over 51 (0.16–77.40); within 5 % 1.95 over 51 (0.18–96.75)
- device ÷ host best split: build + evaluation 5.71 over 51 (1.03–129.00), evaluation 1.29 over 51 (0.33–3.00); faster on 0
- device ÷ host 1x72: build + evaluation 3.83 over 51 (0.85–64.50), evaluation 1.18 over 51 (0.34–2.50)
- errors beyond 1.01× the host's (matches on the device's own): 3: w1-10 1e-3, w1-10 1e-6, w1-10 1e-8
- no host case (matches on the device's own errors): 0
- failed launches: 0

The device's placement and its last evaluation's transfers and launches (compare's "Device" table).

| row | ε | on the device | upload MB | download MB | uploads | downloads | launches | syncs | diagonal launches | diagonal host pairs | matrix launches | plane-wave launches |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.0 | 0.1 | 7 | 4 | 6 | 4 | 0 | 0 | 0 | 0 |
| w1-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.0 | 0.1 | 7 | 4 | 6 | 4 | 0 | 0 | 0 | 0 |
| w1-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.0 | 0.1 | 7 | 4 | 6 | 4 | 0 | 0 | 0 | 0 |
| w1-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 82.9 | 44.9 | 35 | 18 | 94 | 18 | 72 | 0 | 0 | 0 |
| w1-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 146.1 | 76.5 | 35 | 18 | 94 | 18 | 72 | 0 | 0 | 0 |
| w1-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 231.6 | 119.3 | 27 | 14 | 48 | 14 | 25 | 0 | 0 | 8 |
| w1-500 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 4127.3 | 2493.8 | 52 | 30 | 268 | 30 | 240 | 0 | 0 | 0 |
| w1-500 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 7693.0 | 4455.8 | 43 | 25 | 445 | 25 | 422 | 0 | 0 | 0 |
| w1-500 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 6532.5 | 3642.7 | 35 | 20 | 132 | 20 | 97 | 0 | 0 | 16 |
| w2-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.6 | 0.4 | 26 | 14 | 21 | 14 | 0 | 0 | 0 | 0 |
| w2-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 2.1 | 1.1 | 25 | 13 | 26 | 13 | 0 | 0 | 0 | 8 |
| w2-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.1 | 0.1 | 7 | 4 | 6 | 4 | 0 | 0 | 0 | 0 |
| w2-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 114.4 | 63.6 | 48 | 25 | 104 | 25 | 72 | 0 | 0 | 0 |
| w2-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 240.7 | 125.9 | 47 | 24 | 109 | 24 | 72 | 0 | 0 | 8 |
| w2-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 537.9 | 289.1 | 44 | 23 | 65 | 23 | 25 | 0 | 0 | 12 |
| w2-500 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 4866.6 | 2872.1 | 63 | 35 | 282 | 35 | 240 | 0 | 6 | 0 |
| w2-500 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 10262.1 | 5855.2 | 54 | 31 | 457 | 31 | 422 | 0 | 0 | 4 |
| w2-500 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 14478.7 | 7669.4 | 55 | 30 | 158 | 30 | 97 | 0 | 0 | 28 |
| w3-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 0.6 | 0.5 | 13 | 7 | 11 | 7 | 0 | 0 | 3 | 0 |
| w3-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1.7 | 1.0 | 13 | 7 | 12 | 7 | 0 | 0 | 0 | 4 |
| w3-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 6.9 | 3.6 | 13 | 7 | 12 | 7 | 0 | 0 | 0 | 4 |
| w3-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1152.3 | 794.6 | 40 | 21 | 121 | 21 | 24 | 0 | 69 | 8 |
| w3-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 3342.2 | 1848.5 | 39 | 20 | 75 | 20 | 24 | 0 | 0 | 32 |
| w3-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 4078.5 | 2216.6 | 31 | 16 | 63 | 16 | 25 | 0 | 0 | 24 |
| w3u-200 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 663.9 | 376.0 | 31 | 16 | 58 | 16 | 24 | 0 | 0 | 20 |
| w3u-200 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1139.1 | 613.6 | 31 | 16 | 78 | 16 | 48 | 0 | 0 | 16 |
| w3u-200 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 1200.6 | 644.3 | 31 | 16 | 50 | 16 | 25 | 0 | 0 | 8 |
| cube-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 32.7 | 20.8 | 25 | 13 | 24 | 13 | 0 | 0 | 12 | 0 |
| cube-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 118.8 | 63.8 | 25 | 13 | 24 | 13 | 0 | 0 | 0 | 12 |
| cube-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 64.2 | 36.5 | 19 | 10 | 18 | 10 | 0 | 0 | 0 | 8 |
| sphere-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 58.5 | 37.0 | 36 | 20 | 28 | 20 | 0 | 0 | 6 | 0 |
| sphere-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 209.8 | 116.9 | 35 | 19 | 35 | 19 | 0 | 0 | 0 | 16 |
| sphere-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 249.3 | 129.1 | 27 | 14 | 27 | 14 | 0 | 0 | 0 | 12 |
| plum-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 38.4 | 24.2 | 58 | 30 | 55 | 30 | 0 | 0 | 18 | 0 |
| plum-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 136.8 | 72.8 | 57 | 29 | 60 | 29 | 0 | 0 | 0 | 24 |
| plum-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 400.4 | 204.6 | 61 | 31 | 65 | 31 | 0 | 0 | 0 | 24 |
| clus-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 55.5 | 33.6 | 65 | 36 | 52 | 36 | 0 | 0 | 9 | 0 |
| clus-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 209.8 | 115.2 | 65 | 36 | 67 | 36 | 0 | 0 | 0 | 28 |
| clus-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 619.6 | 339.1 | 55 | 31 | 56 | 31 | 0 | 0 | 0 | 24 |
| ck-w1-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 126.6 | 66.8 | 35 | 18 | 94 | 18 | 72 | 0 | 0 | 0 |
| ck-w1-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 510.9 | 259.0 | 35 | 18 | 34 | 18 | 0 | 0 | 0 | 12 |
| ck-w1-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 274.7 | 140.8 | 27 | 14 | 27 | 14 | 0 | 0 | 0 | 12 |
| yk-w1-10 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 262.4 | 163.3 | 40 | 23 | 37 | 23 | 0 | 0 | 15 | 0 |
| yk-w1-10 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 983.8 | 542.1 | 43 | 24 | 28 | 24 | 0 | 0 | 0 | 0 |
| yk-w1-10 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 2115.5 | 1171.9 | 43 | 24 | 40 | 24 | 0 | 0 | 0 | 16 |
| dp-w1-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 85.4 | 44.9 | 35 | 18 | 94 | 18 | 72 | 0 | 0 | 0 |
| dp-w1-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 148.6 | 76.5 | 35 | 18 | 94 | 18 | 72 | 0 | 0 | 0 |
| dp-w1-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 234.1 | 119.3 | 27 | 14 | 48 | 14 | 25 | 0 | 0 | 8 |
| cd-w1-100 | 1e-3 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 86.7 | 44.9 | 35 | 18 | 94 | 18 | 72 | 0 | 0 | 0 |
| cd-w1-100 | 1e-6 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 149.9 | 76.5 | 35 | 18 | 94 | 18 | 72 | 0 | 0 | 0 |
| cd-w1-100 | 1e-8 | P2M, M2M, M2L, P2L, L2L, L2P, M2P, P2P | 235.4 | 119.3 | 27 | 14 | 48 | 14 | 25 | 0 | 0 | 8 |

Every kind ran on the device at every case (the placement column); the diagonal form's host pairs were 0 everywhere
(no pair above `rcr_max_degree` on these trees). The byte columns are MB (the harness's "Device" table names them
"… bytes" and says MB in its text).

## 4. Per level and kind: the device's time and its cost per unit

`ch9-1c-tables.py kinds <node> --rows '^(w1-500|w2-500|w3-100|w3u-200)$'` (the full table, 12 cases, in the archive's
`tables/kinds.md`): per level and kind the device's and 1 × 72's level-call seconds of the launch with the smaller build +
evaluation, the counts of `compare`'s "Work" (the same on both, checked) and ns per unit (P2M and L2P per point, M2M and
L2L per box, M2L per V pair, P2P per interaction, P2L and M2P per entry). How it reads:

- Each device kind's seconds are its call's wall time with its transfers: the call uploads the regions it reads, runs,
  and downloads what it added (the per-call host-store regions until CH7.8), so they are not kernel times alone. A
  level call with no work (count 0: P2M and P2L above the leaves) still moves its level's regions.
- **The device's P2P is asynchronous**: it adds into the device's output, which is downloaded at the end, so its level
  call returns at once ("async") and its time lands in the next call that syncs (the next level's L2P or M2P) or in the
  final download. The leaf step is therefore compared as one sum: L2P + M2P + P2P with the evaluation's rest (the
  evaluation less the kinds before it; the exchanges, and on the device the charges' upload and the output's download).
- The campaign's binary headed "Work" in "Levels"' order over counts in `OperatorKind::ALL` order (P2M, M2M, M2L, P2L,
  L2L, L2P, M2P, P2P); the tables script reads the counts by position, and the example now heads them in their own order
  (a deviation, §6).

Two cases, W1 at kD = 500 at 10⁻⁸ (diagonal levels 2–4, waves 5–6) and W3 at kD = 100 at 10⁻⁶ (waves from level 3):

The device and the host at 1x72 per level and kind, each the launch with the smaller build + evaluation; seconds of the last evaluation's level calls (the device's with their transfers), ns per unit of compare's "Work" (docs/helmholtz/tasks/CH7.6.md). The device's P2P is asynchronous ("async"): its time lands in the next call that syncs (the next level's L2P or M2P) or in the final download.

| row | ε | level | kind | p | M2L | count | device s | host 1x72 s | device ns/unit | host ns/unit | device ÷ host |
| --- | --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-500 | 1e-8 | 0 | M2M | 0 | – | 8 | 0.0002 | 0.0000 | 25000.0 | 0.0 | – |
| w1-500 | 1e-8 | 1 | M2M | 0 | – | 56 | 0.0170 | 0.0165 | 303571.4 | 294642.9 | 1.03 |
| w1-500 | 1e-8 | 1 | L2L | 0 | – | 8 | 0.0000 | 0.0000 | 0.0 | 0.0 | – |
| w1-500 | 1e-8 | 2 | M2M | 135 | diagonal 34/34 | 272 | 0.0201 | 0.0205 | 73897.1 | 75367.6 | 0.98 |
| w1-500 | 1e-8 | 2 | M2L | 135 | diagonal 34/34 | 2504 | 0.0113 | 0.0777 | 4512.8 | 31030.4 | 0.15 |
| w1-500 | 1e-8 | 2 | L2L | 135 | diagonal 34/34 | 56 | 0.0019 | 0.0031 | 33928.6 | 55357.1 | 0.61 |
| w1-500 | 1e-8 | 3 | P2M | 76 | diagonal 34/34 | 0 | 0.0106 | 0.0002 | – | – | 53.00 |
| w1-500 | 1e-8 | 3 | M2M | 76 | diagonal 34/34 | 1160 | 0.0300 | 0.0126 | 25862.1 | 10862.1 | 2.38 |
| w1-500 | 1e-8 | 3 | M2L | 76 | diagonal 34/34 | 12216 | 0.0237 | 0.0533 | 1940.1 | 4363.1 | 0.44 |
| w1-500 | 1e-8 | 3 | L2L | 76 | diagonal 34/34 | 272 | 0.0164 | 0.0163 | 60294.1 | 59926.5 | 1.01 |
| w1-500 | 1e-8 | 4 | P2M | 45 | diagonal 32/34 | 0 | 0.0227 | 0.0003 | – | – | 75.67 |
| w1-500 | 1e-8 | 4 | M2M | 45 | diagonal 32/34 | 4760 | 0.0523 | 0.0103 | 10987.4 | 2163.9 | 5.08 |
| w1-500 | 1e-8 | 4 | M2L | 45 | diagonal 32/34 | 54000 | 0.0477 | 0.0557 | 883.3 | 1031.5 | 0.86 |
| w1-500 | 1e-8 | 4 | P2L | 45 | diagonal 32/34 | 0 | 0.0231 | 0.0003 | – | – | 77.00 |
| w1-500 | 1e-8 | 4 | L2L | 45 | diagonal 32/34 | 1160 | 0.0334 | 0.0124 | 28793.1 | 10689.7 | 2.69 |
| w1-500 | 1e-8 | 4 | L2P | 45 | diagonal 32/34 | 0 | 0.0000 | 0.0001 | – | – | 0.00 |
| w1-500 | 1e-8 | 4 | P2P | 45 | diagonal 32/34 | 0 | async | 0.0001 | – | – | – |
| w1-500 | 1e-8 | 5 | P2M | 32 | waves | 150307 | 0.0588 | 0.0021 | 391.2 | 14.0 | 28.00 |
| w1-500 | 1e-8 | 5 | M2M | 32 | waves | 16333 | 0.0959 | 0.0149 | 5871.5 | 912.3 | 6.44 |
| w1-500 | 1e-8 | 5 | M2L | 32 | waves | 225576 | 0.1604 | 0.1868 | 711.1 | 828.1 | 0.86 |
| w1-500 | 1e-8 | 5 | P2L | 32 | waves | 0 | 0.0461 | 0.0005 | – | – | 92.20 |
| w1-500 | 1e-8 | 5 | L2L | 32 | waves | 4760 | 0.0613 | 0.0115 | 12878.2 | 2416.0 | 5.33 |
| w1-500 | 1e-8 | 5 | L2P | 32 | waves | 150307 | 0.0224 | 0.0047 | 149.0 | 31.3 | 4.77 |
| w1-500 | 1e-8 | 5 | P2P | 32 | waves | 905633479 | async | 0.1448 | – | 0.2 | – |
| w1-500 | 1e-8 | 6 | P2M | 32 | waves | 1839130 | 0.1796 | 0.0218 | 97.7 | 11.9 | 8.24 |
| w1-500 | 1e-8 | 6 | M2L | 32 | waves | 469583 | 0.2932 | 0.3118 | 624.4 | 664.0 | 0.94 |
| w1-500 | 1e-8 | 6 | L2L | 32 | waves | 16333 | 0.1083 | 0.0155 | 6630.7 | 949.0 | 6.99 |
| w1-500 | 1e-8 | 6 | L2P | 32 | waves | 1839130 | 0.0391 | 0.0510 | 21.3 | 27.7 | 0.77 |
| w1-500 | 1e-8 | 6 | P2P | 32 | waves | 4243367411 | async | 0.6420 | – | 0.2 | – |
| w3-100 | 1e-6 | 0 | M2M | 0 | – | 8 | 0.0001 | 0.0000 | 12500.0 | 0.0 | – |
| w3-100 | 1e-6 | 1 | M2M | 0 | – | 64 | 0.0005 | 0.0004 | 7812.5 | 6250.0 | 1.25 |
| w3-100 | 1e-6 | 1 | L2L | 0 | – | 8 | 0.0001 | 0.0000 | 12500.0 | 0.0 | – |
| w3-100 | 1e-6 | 2 | M2M | 35 | diagonal 34/34 | 512 | 0.0015 | 0.0006 | 2929.7 | 1171.9 | 2.50 |
| w3-100 | 1e-6 | 2 | M2L | 35 | diagonal 34/34 | 3096 | 0.0009 | 0.0021 | 290.7 | 678.3 | 0.43 |
| w3-100 | 1e-6 | 2 | L2L | 35 | diagonal 34/34 | 64 | 0.0004 | 0.0001 | 6250.0 | 1562.5 | 4.00 |
| w3-100 | 1e-6 | 3 | M2M | 22 | waves | 4096 | 0.0041 | 0.0014 | 1001.0 | 341.8 | 2.93 |
| w3-100 | 1e-6 | 3 | M2L | 22 | waves | 53352 | 0.0077 | 0.0128 | 144.3 | 239.9 | 0.60 |
| w3-100 | 1e-6 | 3 | L2L | 22 | waves | 512 | 0.0014 | 0.0007 | 2734.4 | 1367.2 | 2.00 |
| w3-100 | 1e-6 | 4 | M2M | 15 | waves | 32768 | 0.0187 | 0.0056 | 570.7 | 170.9 | 3.34 |
| w3-100 | 1e-6 | 4 | M2L | 15 | waves | 584136 | 0.0199 | 0.0361 | 34.1 | 61.8 | 0.55 |
| w3-100 | 1e-6 | 4 | L2L | 15 | waves | 4096 | 0.0050 | 0.0014 | 1220.7 | 341.8 | 3.57 |
| w3-100 | 1e-6 | 5 | P2M | 15 | waves | 2669914 | 0.0568 | 0.0114 | 21.3 | 4.3 | 4.98 |
| w3-100 | 1e-6 | 5 | M2M | 15 | waves | 80264 | 0.0595 | 0.0135 | 741.3 | 168.2 | 4.41 |
| w3-100 | 1e-6 | 5 | M2L | 15 | waves | 5398920 | 0.1184 | 0.2085 | 21.9 | 38.6 | 0.57 |
| w3-100 | 1e-6 | 5 | L2L | 15 | waves | 32768 | 0.0306 | 0.0056 | 933.8 | 170.9 | 5.46 |
| w3-100 | 1e-6 | 5 | L2P | 15 | waves | 2669914 | 0.0121 | 0.0237 | 4.5 | 8.9 | 0.51 |
| w3-100 | 1e-6 | 5 | P2P | 15 | waves | 8310983607 | async | 1.2594 | – | 0.2 | – |
| w3-100 | 1e-6 | 6 | P2M | 15 | waves | 1361528 | 0.0791 | 0.0075 | 58.1 | 5.5 | 10.55 |
| w3-100 | 1e-6 | 6 | M2L | 15 | waves | 4335541 | 0.2340 | 0.3295 | 54.0 | 76.0 | 0.71 |
| w3-100 | 1e-6 | 6 | L2L | 15 | waves | 80264 | 0.0749 | 0.0140 | 933.2 | 174.4 | 5.35 |
| w3-100 | 1e-6 | 6 | L2P | 15 | waves | 1361528 | 0.0298 | 0.0167 | 21.9 | 12.3 | 1.78 |
| w3-100 | 1e-6 | 6 | P2P | 15 | waves | 3015802109 | async | 0.4692 | – | 0.2 | – |


The evaluation split at the leaf step: the kinds before it (P2M, M2M, M2L, P2L, L2L), and the rest (L2P + M2P + P2P + rest: the evaluation less those kinds, with the exchanges and, on the device, the charges' upload and the output's download):

| row | ε | device evaluation s | host 1x72 evaluation s | device before s | host before s | device L2P + M2P + P2P + rest s | host L2P + M2P + P2P + rest s | device ÷ host |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| w1-500 | 1e-3 | 0.9640 | 0.7090 | 0.7475 | 0.2840 | 0.2165 | 0.4250 | 0.51 |
| w1-500 | 1e-6 | 1.6890 | 1.1090 | 1.3720 | 0.6355 | 0.3170 | 0.4735 | 0.67 |
| w1-500 | 1e-8 | 1.7130 | 1.8450 | 1.3140 | 0.8441 | 0.3990 | 1.0009 | 0.40 |
| w2-500 | 1e-3 | 1.2440 | 1.0170 | 0.8563 | 0.3100 | 0.3877 | 0.7070 | 0.55 |
| w2-500 | 1e-6 | 2.0470 | 1.5240 | 1.5855 | 0.7311 | 0.4615 | 0.7929 | 0.58 |
| w2-500 | 1e-8 | 3.3850 | 2.9630 | 2.5248 | 1.1507 | 0.8602 | 1.8123 | 0.47 |
| w3-100 | 1e-3 | 0.7810 | 2.3070 | 0.3407 | 0.2817 | 0.4403 | 2.0253 | 0.22 |
| w3-100 | 1e-6 | 1.2180 | 2.7040 | 0.7136 | 0.6512 | 0.5044 | 2.0528 | 0.25 |
| w3-100 | 1e-8 | 1.7420 | 3.1700 | 1.1018 | 0.8736 | 0.6402 | 2.2964 | 0.28 |
| w3u-200 | 1e-3 | 0.3650 | 0.5510 | 0.2700 | 0.3537 | 0.0950 | 0.1973 | 0.48 |
| w3u-200 | 1e-6 | 0.4290 | 0.6290 | 0.3280 | 0.4272 | 0.1010 | 0.2018 | 0.50 |
| w3u-200 | 1e-8 | 0.5570 | 1.2350 | 0.3439 | 0.2499 | 0.2131 | 0.9851 | 0.22 |

Per kind over every case with both (the sum of the level calls' seconds; the leaf step's, the evaluation's rest):

| kind | cases | device s | host 1x72 s | device ÷ host |
| --- | ---: | ---: | ---: | ---: |
| P2M | 51 | 2.819 | 0.279 | 10.08 |
| M2M | 51 | 2.381 | 0.563 | 4.23 |
| M2L | 51 | 5.208 | 6.362 | 0.82 |
| P2L | 51 | 1.135 | 0.116 | 9.75 |
| L2L | 51 | 2.456 | 0.468 | 5.25 |
| L2P + M2P + P2P + rest | 51 | 6.045 | 15.219 | 0.40 |

Over the twelve cases' levels, the device's level call against 1 × 72's: M2L 0.15–1.67× (the diagonal form's levels
0.15–1.67×, the waves' 0.50–1.47×, Batched's 0.47–1.51×; faster on the levels with many pairs, slower on the deepest,
where the regions' transfers outweigh the work; 0.82× summed over the 51 cases); M2M 0.72–28×, L2L 0.61–19×, P2M 3.5–29×,
P2L 1.4–40× where they work, and 7–56 ms per call where they do not (count 0: the regions moved for nothing). Its leaf
step with the rest is 0.22–0.67× the host's on the twelve cases and 0.40× summed over all 51.

## 5. Accuracy

`ch9-1c-tables.py accuracy <node>` (the crosscheck at 2 × 36, `CROSS_SPLIT`: both codes against the same sampled direct
sum, against FMM3D at 10⁻¹² at every target, and the worst box), in the archive's `tables/accuracy.md` (39 rows of ours,
13 problems × 3 ε). The extremes of ours, each over ε:

| measure | worst, ÷ ε | case |
| --- | ---: | --- |
| relative ℓ2 of φ and of ∇φ at the 1,000 samples against the direct sum, every launch of ours (510: the host 408, the device 102) | 0.36 (∇φ) | `cd-w1-100` at 10⁻⁶, host and device |
| crosscheck: relative ℓ2 of φ and ∇φ at the samples (the direct sum) and at every target (FMM3D at 10⁻¹²) | 0.27 (all ∇φ) | `w1-100` at 10⁻⁶ |
| worst box (§9.1's box measure against FMM3D at 10⁻¹²), φ / ∇φ | 15.66 (∇φ) | `w2-500` at 10⁻⁶ (φ 5.20) |
| | 14.81 (∇φ) | `w1-500` at 10⁻⁸ (φ 10.23) |
| | 13.33 (φ) | `w1-500` at 10⁻³ (∇φ 12.56) |

The device's errors at the samples are the host's within 1.01× on 48 of 51 cases (§3); on the 3 others (W1 at kD = 10,
one leaf) both are round-off.

## 6. What did not run, and the deviations

- Rows: the 81 rows beyond the two-hour budget (`ch9-1c-tables.py notrun`: CH9.1d, or CH9.1a2 first, off the list);
  `lv-w1-100` is FMM3D's timed builds alone (no run of ours or the device, by the matrix).
- FMM3D `default` on W2 at kD = 500 was not timed on locust: the matches come from Kathleen's grid (`GRID_DIR`, the
  plan's), which holds `fastker` alone for that row (`K:fastker`, `default` out of memory on Kathleen). It ran in the
  crosscheck (accuracy).
- The device at 1 × 72 only (the user's decision); the device's memory on the GPU not measured (no launch failed; the
  dry run's largest cases fit in 96 GB).
- Deviation (found in the tables, after the runs): `compare`'s "Work" table was headed in "Levels"' order over counts in
  `OperatorKind::ALL` order. The counts were right; `ch9-1c-tables.py` reads them by position, and the example's header
  now follows the counts (no rerun: no number changes).
- Deviation from the plan's per-kind reading: the device's P2P has no time of its own (asynchronous, §4), so the leaf
  step and the evaluation's rest are compared as one sum, and the device's L2P and M2P on trees with leaves on several
  levels hold the previous level's P2P. The other kinds read as planned.
- After the runs, `main` (CHA.5c, CHA.5d, CH8.5) merged into the branch (98684490): CHA.5d's one flag parser took the
  example's flags, so `--backend` is now one of its own (`OWN`); CH8.5 builds the waves' tables only on levels with V
  pairs (memory and build time, no output). The campaign is not rerun; the device smoke and `tests/device_fmm.rs` ran
  again after the merge (the record's "Checks").

## Reproduction

```sh
tools/gh200/sync.sh
tools/gh200/remote.sh 'tools/fmm3d/build.sh driver'
# On locust, from /data/ucahtbe/fmm/tbetcke/h-ch7-6 (detached, nohup), Kathleen's grid in $R/grid-k:
R=/data/ucahtbe/runs/ch7-6
cargo build --release -p tetraleaf-validate --example helmholtz_fmm3d --example helmholtz_boxes
CARGO_TARGET_DIR=target/cuda cargo build --release -p tetraleaf-validate --features cuda --example helmholtz_fmm3d
EPS=T3 SPLITS="72x1 4x18 2x36 1x72" CROSS_SPLIT=2x36 DEVICE_SPLITS=1x72 REPEAT=1 GATE=1 TIER=1,2 GRID_DIR=$R/grid-k \
    ROWS='^(w1-10|w1-100|w1-500|w2-10|w2-100|w2-500|w3-10|w3-100|w3u-200|cube-10|sphere-10|plum-10|clus-10|lv-w1-100|ck-w1-10|yk-w1-10|dp-w1-100|cd-w1-100)$' \
    tools/helmholtz/ch9-1-runs.sh $R/node tier
D=fmm-archive/locust/runs/ch7-6
python3 tools/helmholtz/ch9-1c-tables.py splits $D/node
python3 tools/helmholtz/ch9-1c-tables.py compare $D/node --machine L --grid-dir $D/grid-k
python3 tools/helmholtz/ch9-1c-tables.py device $D/node --machine L --grid-dir $D/grid-k
python3 tools/helmholtz/ch9-1c-tables.py kinds $D/node --rows '^(w1-500|w2-500|w3-100|w3u-200)$'
python3 tools/helmholtz/ch9-1c-tables.py accuracy $D/node
python3 tools/helmholtz/ch9-1c-tables.py notrun K=fmm-archive/kathleen/runs/ch9-1b/node L=$D/node --rows "K=…;L=…"
```
