# Helmholtz group B: the device's structure, resident expansions and constants

Group B of the merged groups (docs/helmholtz/roadmap.md, "The merged groups"; the locust lane): CHA.8's device part, CH7.8,
CH7.9 and CH7.5g. Record `docs/helmholtz/tasks/group-b.md`; scripts `tools/helmholtz/tasks/group-b-runs.sh` (the stages) and
`group-b-tables.py` (every table here). All runs on locust (NVIDIA GH200: 72 Neoverse-V2 cores, one H100; CUDA 12.6),
release builds, the BLAS threads at 1, the quiet gate (`GATE=1`), 2026-12-18; ours on one rank × 72 threads, the device
CUDA in f64; `main` at 3e4cce46, the branch at af5dc47b (the residency A/B's and every later stage's source). Raw outputs
in `~/projects/fmm-archive/locust/runs/group-b/`. No time is asserted anywhere; the M6 ran correctness only.

## 1. Summary

- **CHA.8's device part.** `device_shared.rs` holds `Link`, `point_offsets`, `source_kind`, `same_type` for both device
  operators; the Helmholtz device operator is `helmholtz/device/{mod,leaf,views,rcr,diagonal,exchange,matrix,plane_wave}.rs`.
  Moves only: Laplace's device outputs bit for bit `main`'s on CUDA (18 files), D9 in §7.
- **CH7.8, the expansions resident on the device.** The device evaluation is **0.560× `main`'s** (geometric mean over 27
  cases, 0.326–0.916), every output bit for bit `main`'s device output; the transfers per evaluation fall from up to
  14.5 GB up and 7.7 GB down (CH7.6) to the local sources up and the output down (one upload, one download, one sync on
  one rank with every call on the device); the peak GPU memory grows by up to 2.4 GB (every level resident).
- **CH7.9, the device's machine class.** `MachineClass::of(isa, backend)`: CUDA's table, NEON's until measured, bit for bit
  on locust. Measured: the device's P2P costs about 3 thread-ns per interaction (the host 11–12, NEON's table 14), its M2P
  and P2L about the host's per point, so the W/X crossovers on the device are 2–20× the host's; CUDA's W/X costs at 5×
  NEON's were **not faster beyond the noise** (0.989× at the median) and are not adopted. The leaf size: §5.
- **CH7.5g, Laplace's device near rule.** The device's crossovers are N_W 14–85 and N_X 12–31, against the host model's
  217–1,780 and 73–855; with them the evaluation moves by 0.945–1.060× within 0.2–15 % spreads: **not beyond the noise**,
  no change.

## 2. CH7.8: the evaluation before and after residency

Nine of CH7.6's eighteen rows at T3 (1e-3, 1e-6, 1e-8), `ch9-1-runs.sh ours` with no host split and the device at 1 × 72,
launches a and b (the medians), the GPU's used memory sampled every 100 ms (`nvidia-smi`; the peak less the first sample).
"up/down" and "MB up/down" are the last evaluation's transfers (the "Device" table), "syncs" its syncs; checksums are the
output's. Times in seconds.
| row | ε | build main | build branch | eval main | eval branch | eval ratio | up/down main | up/down branch | MB up/down main | MB up/down branch | syncs main/branch | GPU MiB main | GPU MiB branch | checksums |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| clus-10 | 1e-3 | 0.675 | 0.669 | 0.044 | 0.036 | 0.815 | 57/32 | 1/1 | 55.3/33.5 | 4.0/6.4 | 32/1 | 1766 | 1774 | same |
| clus-10 | 1e-6 | 0.542 | 0.553 | 0.090 | 0.056 | 0.614 | 57/32 | 1/1 | 209.3/114.9 | 4.0/6.4 | 32/1 | 2236 | 2268 | same |
| clus-10 | 1e-8 | 0.597 | 0.585 | 0.233 | 0.139 | 0.596 | 47/27 | 1/1 | 617.3/338.0 | 4.0/6.4 | 27/1 | 3336 | 3434 | same |
| cube-10 | 1e-3 | 0.656 | 0.650 | 0.021 | 0.019 | 0.916 | 17/9 | 1/1 | 32.6/20.7 | 4.0/6.4 | 9/1 | 3190 | 3190 | same |
| cube-10 | 1e-6 | 0.555 | 0.551 | 0.044 | 0.024 | 0.544 | 17/9 | 1/1 | 118.3/63.5 | 4.0/6.4 | 9/1 | 2794 | 2794 | same |
| cube-10 | 1e-8 | 0.488 | 0.481 | 0.091 | 0.052 | 0.570 | 11/6 | 1/1 | 62.0/35.4 | 4.0/6.4 | 6/1 | 2104 | 2104 | same |
| dp-w1-100 | 1e-3 | 0.489 | 0.485 | 0.058 | 0.031 | 0.533 | 27/14 | 1/1 | 83.7/44.1 | 5.7/5.1 | 14/1 | 1134 | 1142 | same |
| dp-w1-100 | 1e-6 | 0.510 | 0.506 | 0.071 | 0.041 | 0.571 | 27/14 | 1/1 | 146.0/75.2 | 5.7/5.1 | 14/1 | 1234 | 1254 | same |
| dp-w1-100 | 1e-8 | 0.549 | 0.542 | 0.131 | 0.096 | 0.738 | 19/10 | 1/1 | 230.8/117.7 | 5.7/5.1 | 10/1 | 2788 | 2806 | same |
| w1-100 | 1e-3 | 0.486 | 0.485 | 0.055 | 0.023 | 0.421 | 27/14 | 1/1 | 81.2/44.1 | 3.2/5.1 | 14/1 | 1130 | 1136 | same |
| w1-100 | 1e-6 | 0.504 | 0.497 | 0.059 | 0.029 | 0.484 | 27/14 | 1/1 | 143.4/75.2 | 3.2/5.1 | 14/1 | 1230 | 1254 | same |
| w1-100 | 1e-8 | 0.542 | 0.535 | 0.114 | 0.077 | 0.672 | 19/10 | 1/1 | 228.3/117.7 | 3.2/5.1 | 10/1 | 2784 | 2800 | same |
| w1-500 | 1e-3 | 3.680 | 3.667 | 0.993 | 0.380 | 0.383 | 44/26 | 1/1 | 4099.3/2479.8 | 79.6/127.3 | 26/1 | 6522 | 7098 | same |
| w1-500 | 1e-6 | 3.745 | 3.809 | 1.622 | 0.536 | 0.330 | 39/23 | 3/5 | 7693.0/4455.8 | 138.2/245.7 | 23/5 | 9840 | 11126 | same |
| w1-500 | 1e-8 | 2.341 | 2.418 | 1.754 | 0.849 | 0.484 | 31/18 | 3/5 | 6532.5/3642.7 | 145.8/261.0 | 18/5 | 21006 | 21824 | same |
| w2-100 | 1e-3 | 0.528 | 0.528 | 0.098 | 0.040 | 0.412 | 40/21 | 1/1 | 112.7/62.7 | 5.1/8.2 | 21/1 | 1140 | 1150 | same |
| w2-100 | 1e-6 | 0.554 | 0.556 | 0.087 | 0.054 | 0.619 | 39/20 | 1/1 | 238.0/124.6 | 5.1/8.2 | 20/1 | 1844 | 1880 | same |
| w2-100 | 1e-8 | 0.587 | 0.591 | 0.233 | 0.142 | 0.606 | 36/19 | 1/1 | 534.7/287.4 | 5.1/8.2 | 19/1 | 3180 | 3250 | same |
| w2-500 | 1e-3 | 5.040 | 5.059 | 1.266 | 0.495 | 0.391 | 55/31 | 1/1 | 4838.5/2858.1 | 127.6/204.1 | 31/1 | 9678 | 10462 | same |
| w2-500 | 1e-6 | 5.133 | 5.079 | 2.144 | 0.700 | 0.326 | 50/29 | 3/5 | 10262.1/5855.2 | 186.2/322.5 | 29/5 | 17066 | 18774 | same |
| w2-500 | 1e-8 | 3.775 | 3.705 | 3.338 | 1.372 | 0.411 | 51/28 | 3/5 | 14478.7/7669.4 | 193.7/337.8 | 28/5 | 29432 | 31840 | same |
| w3-100 | 1e-3 | 7.652 | 7.653 | 0.815 | 0.611 | 0.750 | 32/17 | 1/1 | 1150.6/793.8 | 161.3/258.0 | 17/1 | 8382 | 8630 | same |
| w3-100 | 1e-6 | 5.496 | 5.590 | 1.301 | 0.801 | 0.615 | 31/16 | 1/1 | 3339.5/1847.2 | 161.3/258.0 | 16/1 | 25526 | 25526 | same |
| w3-100 | 1e-8 | 3.768 | 3.856 | 1.767 | 1.258 | 0.712 | 23/12 | 1/1 | 4075.2/2215.0 | 161.3/258.0 | 12/1 | 20098 | 20098 | same |
| w3u-200 | 1e-3 | 1.786 | 1.903 | 0.364 | 0.287 | 0.788 | 23/12 | 1/1 | 658.6/373.3 | 40.0/64.0 | 12/1 | 16742 | 16742 | same |
| w3u-200 | 1e-6 | 1.797 | 1.798 | 0.426 | 0.308 | 0.724 | 23/12 | 1/1 | 1131.8/609.9 | 40.0/64.0 | 12/1 | 16242 | 16306 | same |
| w3u-200 | 1e-8 | 1.139 | 1.228 | 0.552 | 0.358 | 0.649 | 23/12 | 1/1 | 1192.0/640.0 | 40.0/64.0 | 12/1 | 9200 | 9270 | same |

Evaluation branch ÷ main: geometric mean 0.560 over 27 cases, range 0.326–0.916.

The large W1 and W2 rows at 1e-6 and 1e-8 keep 3 uploads and 5 downloads: M2M and L2L into level 2, whose degree (129–135)
is above the H100's RCR kernels' (84), run on the host through the mirror (the "Device" table's `host calls`: M2M 1,
L2L 1; review 2026-12-16, B44). The GPU memory (G7) is the peak over the launch, build and two evaluations: before CH7.8
two region buffers (the largest level's), after it every level's multipoles and window's locals.

## 3. The one-rank device build (B39)

The build by part, the branch, launch a, seconds (`helmholtz_accuracy::BUILD_PARTS`):
| row | ε | build | settings | domain | octree | routes | counts | plan | shapes | operator | RCR tables | matrices | plane-wave tables | diagonal tables | scratch | replan | evaluator | load | evaluation | first evaluation | cut | pool |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| clus-10 | 1e-3 | 0.6687 | 0.3772 | 0.0022 | 0.0131 | 0.0187 | 0.0139 | 0.0496 | 0.0007 | 0.0220 | 0.0005 | 0.0199 | 0.0001 | 0.0005 | 0.0004 | 0.0000 | 0.0049 | 0.1629 | 0.0359 | 0.7323 | 0.0000 | 0.0033 |
| clus-10 | 1e-6 | 0.5634 | 0.3857 | 0.0023 | 0.0132 | 0.0184 | 0.0140 | 0.0512 | 0.0007 | 0.0205 | 0.0002 | 0.0000 | 0.0062 | 0.0000 | 0.0139 | 0.0000 | 0.0047 | 0.0491 | 0.0556 | 0.6424 | 0.0000 | 0.0032 |
| clus-10 | 1e-8 | 0.5880 | 0.3715 | 0.0022 | 0.0120 | 0.0171 | 0.0166 | 0.0403 | 0.0004 | 0.0275 | 0.0003 | 0.0000 | 0.0094 | 0.0000 | 0.0176 | 0.0000 | 0.0025 | 0.0945 | 0.1383 | 0.9496 | 0.0000 | 0.0032 |
| cube-10 | 1e-3 | 0.5878 | 0.2393 | 0.0022 | 0.0113 | 0.0171 | 0.0130 | 0.0643 | 0.0015 | 0.0202 | 0.0001 | 0.0192 | 0.0001 | 0.0000 | 0.0004 | 0.0000 | 0.0117 | 0.2037 | 0.0191 | 0.4593 | 0.0000 | 0.0031 |
| cube-10 | 1e-6 | 0.5528 | 0.3637 | 0.0022 | 0.0114 | 0.0184 | 0.0136 | 0.0657 | 0.0015 | 0.0140 | 0.0001 | 0.0000 | 0.0041 | 0.0000 | 0.0097 | 0.0000 | 0.0116 | 0.0471 | 0.0248 | 0.4539 | 0.0000 | 0.0033 |
| cube-10 | 1e-8 | 0.4834 | 0.3673 | 0.0024 | 0.0089 | 0.0153 | 0.0133 | 0.0055 | 0.0002 | 0.0179 | 0.0002 | 0.0000 | 0.0049 | 0.0000 | 0.0125 | 0.0000 | 0.0010 | 0.0482 | 0.0513 | 0.7008 | 0.0000 | 0.0033 |
| dp-w1-100 | 1e-3 | 0.4875 | 0.3666 | 0.0016 | 0.0090 | 0.0135 | 0.0100 | 0.0220 | 0.0002 | 0.0255 | 0.0002 | 0.0000 | 0.0001 | 0.0075 | 0.0126 | 0.0000 | 0.0014 | 0.0341 | 0.0309 | 0.8130 | 0.0000 | 0.0033 |
| dp-w1-100 | 1e-6 | 0.5092 | 0.3731 | 0.0017 | 0.0091 | 0.0135 | 0.0101 | 0.0223 | 0.0002 | 0.0334 | 0.0003 | 0.0000 | 0.0000 | 0.0121 | 0.0144 | 0.0000 | 0.0013 | 0.0409 | 0.0410 | 1.1141 | 0.0000 | 0.0033 |
| dp-w1-100 | 1e-8 | 0.5370 | 0.3624 | 0.0017 | 0.0083 | 0.0129 | 0.0113 | 0.0142 | 0.0001 | 0.0374 | 0.0018 | 0.0000 | 0.0057 | 0.0107 | 0.0127 | 0.0000 | 0.0010 | 0.0841 | 0.0947 | 1.0089 | 0.0000 | 0.0033 |
| w1-100 | 1e-3 | 0.4884 | 0.3660 | 0.0017 | 0.0091 | 0.0140 | 0.0106 | 0.0221 | 0.0002 | 0.0243 | 0.0002 | 0.0000 | 0.0001 | 0.0075 | 0.0114 | 0.0000 | 0.0014 | 0.0356 | 0.0233 | 0.7441 | 0.0000 | 0.0032 |
| w1-100 | 1e-6 | 0.4958 | 0.3634 | 0.0017 | 0.0092 | 0.0135 | 0.0102 | 0.0223 | 0.0002 | 0.0309 | 0.0003 | 0.0000 | 0.0000 | 0.0120 | 0.0120 | 0.0000 | 0.0013 | 0.0399 | 0.0290 | 1.0514 | 0.0000 | 0.0032 |
| w1-100 | 1e-8 | 0.5388 | 0.3710 | 0.0016 | 0.0081 | 0.0121 | 0.0108 | 0.0142 | 0.0001 | 0.0362 | 0.0018 | 0.0000 | 0.0059 | 0.0104 | 0.0116 | 0.0000 | 0.0009 | 0.0804 | 0.0771 | 0.9645 | 0.0000 | 0.0033 |
| w1-500 | 1e-3 | 3.6876 | 0.3741 | 0.0272 | 0.3353 | 0.5821 | 0.3407 | 1.4735 | 0.0081 | 0.1889 | 0.0205 | 0.0000 | 0.0001 | 0.1297 | 0.0166 | 0.0000 | 0.0630 | 0.2910 | 0.3785 | 2.0718 | 0.0000 | 0.0033 |
| w1-500 | 1e-6 | 3.8215 | 0.3776 | 0.0288 | 0.3393 | 0.5850 | 0.3411 | 1.4895 | 0.0081 | 0.2780 | 0.0310 | 0.0000 | 0.0001 | 0.1654 | 0.0214 | 0.0000 | 0.0611 | 0.3092 | 0.5415 | 1.8304 | 0.0000 | 0.0034 |
| w1-500 | 1e-8 | 2.4315 | 0.3856 | 0.0279 | 0.2043 | 0.5291 | 0.2942 | 0.4246 | 0.0021 | 0.2624 | 0.0357 | 0.0000 | 0.0079 | 0.1764 | 0.0232 | 0.0000 | 0.0161 | 0.2814 | 0.8503 | 1.8318 | 0.0000 | 0.0032 |
| w2-100 | 1e-3 | 0.5270 | 0.3652 | 0.0024 | 0.0152 | 0.0220 | 0.0175 | 0.0404 | 0.0003 | 0.0227 | 0.0003 | 0.0000 | 0.0001 | 0.0075 | 0.0104 | 0.0000 | 0.0023 | 0.0356 | 0.0402 | 0.9244 | 0.0000 | 0.0031 |
| w2-100 | 1e-6 | 0.5577 | 0.3735 | 0.0025 | 0.0155 | 0.0217 | 0.0169 | 0.0408 | 0.0003 | 0.0372 | 0.0003 | 0.0000 | 0.0037 | 0.0115 | 0.0151 | 0.0000 | 0.0021 | 0.0438 | 0.0549 | 1.1876 | 0.0000 | 0.0033 |
| w2-100 | 1e-8 | 0.5958 | 0.3864 | 0.0025 | 0.0138 | 0.0207 | 0.0173 | 0.0259 | 0.0002 | 0.0376 | 0.0017 | 0.0000 | 0.0062 | 0.0101 | 0.0132 | 0.0000 | 0.0010 | 0.0868 | 0.1401 | 1.1953 | 0.0000 | 0.0033 |
| w2-500 | 1e-3 | 5.0654 | 0.3832 | 0.0442 | 0.5176 | 1.0131 | 0.5350 | 1.8864 | 0.0110 | 0.1936 | 0.0197 | 0.0086 | 0.0001 | 0.1240 | 0.0192 | 0.0000 | 0.0794 | 0.3984 | 0.5093 | 2.3497 | 0.0000 | 0.0033 |
| w2-500 | 1e-6 | 5.1545 | 0.3796 | 0.0445 | 0.5205 | 1.0432 | 0.5373 | 1.9231 | 0.0108 | 0.2817 | 0.0304 | 0.0000 | 0.0038 | 0.1629 | 0.0231 | 0.0000 | 0.0775 | 0.3330 | 0.7031 | 2.1155 | 0.0000 | 0.0032 |
| w2-500 | 1e-8 | 3.6512 | 0.2622 | 0.0445 | 0.3771 | 0.9656 | 0.5054 | 0.8350 | 0.0031 | 0.2654 | 0.0363 | 0.0000 | 0.0089 | 0.1768 | 0.0250 | 0.0000 | 0.0221 | 0.3673 | 1.3760 | 2.4480 | 0.0000 | 0.0034 |
| w3-100 | 1e-3 | 7.6876 | 0.3832 | 0.0557 | 0.4507 | 2.0357 | 0.6394 | 1.4527 | 0.0254 | 0.0343 | 0.0002 | 0.0166 | 0.0046 | 0.0044 | 0.0055 | 0.0000 | 0.2385 | 2.3675 | 0.6097 | 1.3855 | 0.0000 | 0.0033 |
| w3-100 | 1e-6 | 5.5733 | 0.3767 | 0.0555 | 0.4557 | 1.9800 | 0.6375 | 1.4890 | 0.0253 | 0.0319 | 0.0003 | 0.0000 | 0.0059 | 0.0072 | 0.0143 | 0.0000 | 0.2395 | 0.2777 | 0.8017 | 1.5479 | 0.0000 | 0.0033 |
| w3-100 | 1e-8 | 3.8474 | 0.3893 | 0.0555 | 0.3550 | 1.3587 | 0.6132 | 0.6550 | 0.0130 | 0.0350 | 0.0017 | 0.0000 | 0.0067 | 0.0085 | 0.0127 | 0.0000 | 0.1327 | 0.2366 | 1.2504 | 1.7137 | 0.0000 | 0.0033 |
| w3u-200 | 1e-3 | 2.0208 | 0.3766 | 0.0161 | 0.1108 | 0.3013 | 0.1438 | 0.7609 | 0.0129 | 0.0391 | 0.0020 | 0.0000 | 0.0064 | 0.0136 | 0.0149 | 0.0000 | 0.1348 | 0.1208 | 0.2769 | 1.1909 | 0.0000 | 0.0034 |
| w3u-200 | 1e-6 | 1.7910 | 0.2435 | 0.0155 | 0.1143 | 0.2981 | 0.1441 | 0.6530 | 0.0130 | 0.0555 | 0.0033 | 0.0000 | 0.0046 | 0.0247 | 0.0149 | 0.0000 | 0.1347 | 0.1158 | 0.3199 | 1.4831 | 0.0000 | 0.0032 |
| w3u-200 | 1e-8 | 1.1684 | 0.2455 | 0.0154 | 0.0875 | 0.2456 | 0.1383 | 0.1247 | 0.0015 | 0.0643 | 0.0142 | 0.0000 | 0.0075 | 0.0228 | 0.0171 | 0.0000 | 0.0124 | 0.2298 | 0.3564 | 1.3305 | 0.0000 | 0.0033 |

The tables (RCR, matrices, plane-wave, diagonal; "operator" holds them) take 0.0003–0.28 s; the point pipeline takes the
build: "routes" up to 2.0 s, "plan" up to 1.9 s, "octree" up to 0.5 s, "load" up to 2.4 s (W3 at 1e-3, the first load),
and "settings" about 0.37 s (the device's open). B39's premise (the tables' build) is not the cost at one rank; the
pipeline's one-rank steps are the roadmap's new follow-up (CH7.10, `pipeline.rs`: Laplace's paths, constraint 1).

## 4. The device's costs per unit (CH7.9) and the φ step's share (A33)

Every device level call between two syncs (`--device-kind-sync on`), beside the host at 1 × 72 (`ours-*-1x72`), the
same nine rows at T3; thread-ns = seconds × 72 × 10⁹ over the count of the "Work" table (P2P per interaction, M2P per
target point of a W pair, P2L per source point of an X pair, M2L per V pair). The per-call medians include each call's
launch and sync; the fits below are least squares over every level call.

### The device

P2P per interaction: median 3.13 over 134 level calls (NEON's table 14.0).

M2P: a + b (p + 1)² = -918.4 + 64.245 (p + 1)² over 38 level calls; crossover at p = 5, 10, 15, 20: 445, 2187, 4954, 8745 points (NEON's 52, 175, 369, 636).
P2L: a + b (p + 1)² = 27554.3 + 30.418 (p + 1)² over 46 level calls; crossover at p = 5, 10, 15, 20: 9140, 9964, 11274, 13070 points (NEON's 24, 58, 113, 188).

| M2L family | p | thread-ns per V pair (median) | level calls |
| --- | ---: | ---: | ---: |
| Batched | 7 | 823.5 | 16 |
| Batched | 8 | 657.5 | 2 |
| RCR | 7 | 17224.9 | 10 |
| RCR | 8 | 2682.2 | 2 |
| diagonal | 8 | 706.8 | 4 |
| diagonal | 11 | 996.8 | 6 |
| diagonal | 12 | 1000.3 | 4 |
| diagonal | 15 | 1750.7 | 10 |
| diagonal | 16 | 2357.6 | 6 |
| diagonal | 17 | 1973.5 | 4 |
| diagonal | 19 | 2399.5 | 4 |
| diagonal | 22 | 3536.3 | 6 |
| diagonal | 26 | 4199.1 | 4 |
| diagonal | 28 | 8626.2 | 8 |
| diagonal | 33 | 6933.3 | 4 |
| diagonal | 35 | 11501.6 | 10 |
| diagonal | 39 | 25878.6 | 8 |
| diagonal | 41 | 10533.3 | 4 |
| diagonal | 45 | 17333.3 | 4 |
| diagonal | 50 | 18604.7 | 2 |
| diagonal | 59 | 22093.0 | 2 |
| diagonal | 61 | 21218.1 | 4 |
| diagonal | 64 | 81395.3 | 2 |
| diagonal | 71 | 31237.7 | 4 |
| diagonal | 76 | 36542.2 | 4 |
| diagonal | 116 | 100639.0 | 4 |
| diagonal | 129 | 140894.6 | 4 |
| diagonal | 135 | 155271.6 | 4 |
| waves | 11 | 1425.7 | 4 |
| waves | 15 | 3742.0 | 34 |
| waves | 16 | 5202.0 | 4 |
| waves | 22 | 5527.7 | 4 |
| waves | 28 | 21659.9 | 2 |
| waves | 32 | 39171.2 | 50 |
| waves | 39 | 33333.3 | 2 |

### The host (1 × 72)

P2P per interaction: median 12.07 over 134 level calls (NEON's table 14.0).

M2P: a + b (p + 1)² = -492.4 + 53.489 (p + 1)² over 38 level calls; crossover at p = 5, 10, 15, 20: 119, 495, 1094, 1913 points (NEON's 52, 175, 369, 636).
P2L: a + b (p + 1)² = 3424.0 + 12.135 (p + 1)² over 46 level calls; crossover at p = 5, 10, 15, 20: 320, 405, 541, 727 points (NEON's 24, 58, 113, 188).

| M2L family | p | thread-ns per V pair (median) | level calls |
| --- | ---: | ---: | ---: |
| Batched | 7 | 2275.5 | 16 |
| Batched | 8 | 1866.4 | 2 |
| RCR | 7 | 8612.4 | 10 |
| RCR | 8 | 2905.7 | 2 |
| diagonal | 8 | 1577.9 | 4 |
| diagonal | 11 | 2766.8 | 6 |
| diagonal | 12 | 2976.2 | 4 |
| diagonal | 15 | 4887.4 | 10 |
| diagonal | 16 | 7367.4 | 6 |
| diagonal | 17 | 7561.6 | 4 |
| diagonal | 19 | 8161.4 | 4 |
| diagonal | 22 | 13556.0 | 6 |
| diagonal | 26 | 20553.6 | 4 |
| diagonal | 28 | 37380.2 | 8 |
| diagonal | 33 | 29000.0 | 4 |
| diagonal | 35 | 57508.0 | 10 |
| diagonal | 39 | 83386.6 | 8 |
| diagonal | 41 | 54866.7 | 4 |
| diagonal | 45 | 76733.3 | 4 |
| diagonal | 50 | 117441.9 | 2 |
| diagonal | 59 | 151162.8 | 2 |
| diagonal | 61 | 144990.2 | 4 |
| diagonal | 64 | 241860.5 | 2 |
| diagonal | 71 | 246954.8 | 4 |
| diagonal | 76 | 342730.8 | 4 |
| diagonal | 116 | 1329872.2 | 4 |
| diagonal | 129 | 1949520.8 | 4 |
| diagonal | 135 | 2330511.2 | 4 |
| waves | 11 | 3472.6 | 4 |
| waves | 15 | 9358.3 | 34 |
| waves | 16 | 9034.3 | 4 |
| waves | 22 | 11204.7 | 4 |
| waves | 28 | 35830.0 | 2 |
| waves | 32 | 47339.9 | 50 |
| waves | 39 | 64237.5 | 2 |

### Refit

- device: P2P 6763 µs per call, 0.673 thread-ns per interaction
  - M2P: 1149 µs per call, -2493 + 34.37 (p + 1)² thread-ns per point; crossover at p = 5, 10, 15, 20: -1867, 2476, 9374, 18826
  - P2L: 3181 µs per call, -2285 + 31.70 (p + 1)² thread-ns per point; crossover at p = 5, 10, 15, 20: -1701, 2305, 8667, 17385
  - calls of at least 2 ms: P2P 2.77 thread-ns per interaction
  - M2P per point: p = 8: 401 (N = 145), p = 12: 5369 (N = 1941), p = 17: 9403 (N = 3399), p = 32: 54529 (N = 19709)
  - P2L per point: p = 7: 1243 (N = 449), p = 8: 324 (N = 117), p = 11: 21081 (N = 7620), p = 15: 29179 (N = 10546), p = 32: 67555 (N = 24417)
- host: P2P 4151 µs per call, 10.825 thread-ns per interaction
  - M2P: 820 µs per call, -1547 + 29.62 (p + 1)² thread-ns per point; crossover at p = 5, 10, 15, 20: -44, 188, 558, 1064
  - P2L: 523 µs per call, -334 + 10.51 (p + 1)² thread-ns per point; crossover at p = 5, 10, 15, 20: 4, 87, 218, 397
  - calls of at least 2 ms: P2P 11.95 thread-ns per interaction
  - M2P per point: p = 8: 936 (N = 78), p = 17: 6751 (N = 565), p = 32: 47575 (N = 3982)
  - P2L per point: p = 7: 478 (N = 40), p = 8: 524 (N = 44), p = 32: 14838 (N = 1242)

A refit with a per-call term (seconds = t₀ + count (a + b (p + 1)²); `group-b-tables.py kinds`, "Refit") gives the host's M2P crossover at p = 10 as 188 points against NEON's table's 175 and P2L's 87 against
58: the measurement reproduces the host's calibration. On the device, over the calls of at least 2 ms (launch costs
negligible): P2P 2.77 thread-ns per interaction (host 11.95), M2P per point at p = 8, 17, 32 401, 9,403, 54,529 (host 936,
6,751, 47,575), P2L at p = 7, 32 1,243, 67,555 (host 478, 14,838): the W crossovers 1.9–6× the host's, the X crossovers
2.7–20×, about 5× at the median.

### The diagonal levels' S → F share (A33)

D10's one reopening measurement (`spikes/fft-device` §6): the S → F launches (the φ step's product) between two syncs
inside the diagonal levels' M2L calls, over those calls' M2L seconds.
| row | ε | S → F s | diagonal levels' M2L s | share |
| --- | --- | ---: | ---: | ---: |
| dp-w1-100 | 1e-3 | 0.0005 | 0.0014 | 0.356 |
| dp-w1-100 | 1e-6 | 0.0007 | 0.0022 | 0.314 |
| dp-w1-100 | 1e-8 | 0.0002 | 0.0009 | 0.191 |
| w1-100 | 1e-3 | 0.0005 | 0.0014 | 0.357 |
| w1-100 | 1e-6 | 0.0007 | 0.0022 | 0.315 |
| w1-100 | 1e-8 | 0.0002 | 0.0009 | 0.198 |
| w1-500 | 1e-3 | 0.0127 | 0.0466 | 0.272 |
| w1-500 | 1e-6 | 0.0244 | 0.1390 | 0.175 |
| w1-500 | 1e-8 | 0.0053 | 0.0246 | 0.216 |
| w2-100 | 1e-3 | 0.0005 | 0.0014 | 0.356 |
| w2-100 | 1e-6 | 0.0007 | 0.0022 | 0.315 |
| w2-100 | 1e-8 | 0.0002 | 0.0009 | 0.196 |
| w2-500 | 1e-3 | 0.0127 | 0.0469 | 0.270 |
| w2-500 | 1e-6 | 0.0248 | 0.1443 | 0.172 |
| w2-500 | 1e-8 | 0.0053 | 0.0246 | 0.214 |
| w3-100 | 1e-3 | 0.0001 | 0.0004 | 0.357 |
| w3-100 | 1e-6 | 0.0002 | 0.0005 | 0.336 |
| w3-100 | 1e-8 | 0.0002 | 0.0010 | 0.195 |
| w3u-200 | 1e-3 | 0.0002 | 0.0008 | 0.295 |
| w3u-200 | 1e-6 | 0.0009 | 0.0043 | 0.207 |
| w3u-200 | 1e-8 | 0.0004 | 0.0035 | 0.101 |

The φ step is 10–36 % of a diagonal level call on the device (the larger shares at 1e-3, where the pairs are few); D10's
product stays (no level call is dominated by it).

## 5. CH7.9: the device's leaf size

`--leaf-size` over 64–1024 on W1 and W2 at kD = 500 and W3u at kD = 200, ε = 1e-6, forward then reversed (four launches per
size: a and b of each pass); the medians, the spread (max − min over the median).
| row | ε | leaf size | build (median) | evaluation (median) | evaluation spread | launches |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| w1-500 | 1e-6 | 64 | 4.420 | 0.545 | 0.064 | 4 |
| w1-500 | 1e-6 | 128 | 3.807 | 0.516 | 0.058 | 4 |
| w1-500 | 1e-6 | 256 | 2.332 | 0.471 | 0.026 | 4 |
| w1-500 | 1e-6 | 512 | 2.152 | 0.595 | 0.018 | 4 |
| w1-500 | 1e-6 | 1024 | 1.871 | 0.591 | 0.007 | 4 |
| w2-500 | 1e-6 | 64 | 7.384 | 0.845 | 0.063 | 4 |
| w2-500 | 1e-6 | 128 | 5.085 | 0.700 | 0.029 | 4 |
| w2-500 | 1e-6 | 256 | 3.571 | 0.714 | 0.008 | 4 |
| w2-500 | 1e-6 | 512 | 2.920 | 0.929 | 0.038 | 4 |
| w2-500 | 1e-6 | 1024 | 2.667 | 1.195 | 0.020 | 4 |
| w3u-200 | 1e-6 | 64 | 1.853 | 0.298 | 0.101 | 4 |
| w3u-200 | 1e-6 | 128 | 1.792 | 0.298 | 0.003 | 4 |
| w3u-200 | 1e-6 | 256 | 1.129 | 0.266 | 0.068 | 4 |
| w3u-200 | 1e-6 | 512 | 1.035 | 0.256 | 0.078 | 4 |
| w3u-200 | 1e-6 | 1024 | 1.035 | 0.248 | 0.016 | 4 |

At 256 the three large rows' evaluation is 0.89–1.02× and their build 0.61–0.70×, the errors lower. The confirming A/B
(B5's second candidate): CUDA's points per leaf [256, 256] (B) against NEON's [128, 256] (A), the nine rows at the range
the change touches (1e-3, 1e-6), A B B A:
| row | ε | eval A | eval B | B ÷ A | spread A | spread B | build A | build B | φ A | φ B | ∇φ A | ∇φ B | checksums |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| clus-10 | 1e-3 | 0.035 | 0.060 | 1.711 | 0.011 | 0.007 | 0.664 | 0.591 | 4.65e-05 | 4.58e-05 | 6.80e-05 | 6.56e-05 | differ |
| clus-10 | 1e-6 | 0.055 | 0.092 | 1.668 | 0.023 | 0.010 | 0.545 | 0.534 | 7.65e-08 | 7.11e-08 | 2.34e-07 | 2.07e-07 | differ |
| cube-10 | 1e-3 | 0.019 | 0.029 | 1.539 | 0.046 | 0.022 | 0.658 | 0.508 | 5.00e-05 | 4.67e-05 | 9.95e-05 | 6.56e-05 | differ |
| cube-10 | 1e-6 | 0.024 | 0.035 | 1.415 | 0.040 | 0.008 | 0.557 | 0.459 | 6.10e-08 | 5.47e-08 | 2.50e-07 | 1.44e-07 | differ |
| dp-w1-100 | 1e-3 | 0.031 | 0.056 | 1.785 | 0.013 | 0.009 | 0.487 | 0.474 | 7.56e-05 | 7.46e-05 | 4.38e-05 | 4.32e-05 | differ |
| dp-w1-100 | 1e-6 | 0.041 | 0.065 | 1.607 | 0.009 | 0.074 | 0.499 | 0.487 | 2.92e-07 | 2.78e-07 | 3.60e-07 | 3.42e-07 | differ |
| w1-100 | 1e-3 | 0.023 | 0.041 | 1.764 | 0.031 | 0.010 | 0.485 | 0.479 | 5.42e-05 | 5.40e-05 | 9.06e-05 | 9.00e-05 | differ |
| w1-100 | 1e-6 | 0.029 | 0.045 | 1.591 | 0.031 | 0.020 | 0.506 | 0.491 | 9.05e-08 | 8.30e-08 | 2.59e-07 | 2.34e-07 | differ |
| w1-500 | 1e-3 | 0.363 | 0.407 | 1.120 | 0.061 | 0.020 | 3.655 | 2.251 | 1.15e-04 | 1.14e-04 | 1.67e-04 | 1.49e-04 | differ |
| w1-500 | 1e-6 | 0.514 | 0.477 | 0.930 | 0.066 | 0.042 | 3.785 | 2.314 | 6.24e-08 | 5.80e-08 | 2.05e-07 | 1.21e-07 | differ |
| w2-100 | 1e-3 | 0.041 | 0.070 | 1.704 | 0.028 | 0.038 | 0.530 | 0.447 | 4.77e-05 | 4.44e-05 | 7.74e-05 | 4.91e-05 | differ |
| w2-100 | 1e-6 | 0.053 | 0.079 | 1.498 | 0.008 | 0.006 | 0.556 | 0.532 | 1.08e-07 | 1.06e-07 | 2.63e-07 | 2.26e-07 | differ |
| w2-500 | 1e-3 | 0.467 | 0.561 | 1.204 | 0.017 | 0.078 | 5.051 | 3.506 | 8.90e-05 | 8.78e-05 | 9.83e-05 | 9.39e-05 | differ |
| w2-500 | 1e-6 | 0.700 | 0.712 | 1.018 | 0.041 | 0.055 | 5.085 | 3.558 | 6.57e-08 | 6.49e-08 | 1.72e-07 | 1.65e-07 | differ |
| w3-100 | 1e-3 | 0.613 | 0.554 | 0.905 | 0.036 | 0.085 | 7.534 | 4.914 | 8.91e-05 | 8.91e-05 | 9.84e-05 | 9.71e-05 | differ |
| w3-100 | 1e-6 | 0.798 | 0.626 | 0.784 | 0.009 | 0.059 | 5.511 | 3.808 | 1.01e-07 | 1.01e-07 | 2.13e-07 | 2.10e-07 | differ |
| w3u-200 | 1e-3 | 0.274 | 0.242 | 0.883 | 0.040 | 0.012 | 1.793 | 1.125 | 1.04e-04 | 1.04e-04 | 1.55e-04 | 1.54e-04 | differ |
| w3u-200 | 1e-6 | 0.292 | 0.261 | 0.892 | 0.017 | 0.019 | 1.804 | 1.134 | 7.98e-08 | 5.73e-08 | 1.80e-07 | 9.30e-08 | differ |

B ÷ A: geometric mean 1.285, median 1.456 over 18 cases; slower than 1.03×: clus-10 1e-3 1.711, clus-10 1e-6 1.668, cube-10 1e-3 1.539, cube-10 1e-6 1.415, dp-w1-100 1e-3 1.785, dp-w1-100 1e-6 1.607, w1-100 1e-3 1.764, w1-100 1e-6 1.591, w1-500 1e-3 1.120, w2-100 1e-3 1.704, w2-100 1e-6 1.498, w2-500 1e-3 1.204.

Refuted, not adopted: the small trees (10⁵ points: clus-10, cube-10, W1 and W2 at kD = 100) evaluate 1.4–1.8× slower with
larger leaves (fewer, larger P2P launches with fewer boxes to spread over the H100; the build barely moves there), the large
ones gain (W3 0.78–0.91×) or split (W1 and W2 at kD = 500 0.93–1.20×); the median 1.456. The build is faster everywhere
(to 0.65×) and the errors lower. CUDA keeps NEON's points per leaf; a leaf size by N on the device (larger leaves above
about 10⁶ points) is the roadmap's off-list follow-up (CH7.9a).

## 6. The W and X costs on CUDA (CH7.9, B5's first candidate)

CUDA's table with NEON's W/X costs × 5 (B) against NEON's (A), the nine rows at T3, A B B A (launches a and b of each):
| row | ε | eval A | eval B | B ÷ A | spread A | spread B | build A | build B | φ A | φ B | ∇φ A | ∇φ B | checksums |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| clus-10 | 1e-3 | 0.036 | 0.035 | 0.994 | 0.019 | 0.019 | 0.657 | 0.654 | 4.65e-05 | 4.52e-05 | 6.80e-05 | 6.40e-05 | differ |
| clus-10 | 1e-6 | 0.055 | 0.056 | 1.009 | 0.024 | 0.011 | 0.548 | 0.548 | 7.65e-08 | 7.65e-08 | 2.34e-07 | 2.34e-07 | differ |
| clus-10 | 1e-8 | 0.140 | 0.140 | 0.996 | 0.043 | 0.022 | 0.594 | 0.590 | 2.43e-12 | 2.43e-12 | 9.45e-12 | 9.45e-12 | same |
| cube-10 | 1e-3 | 0.019 | 0.019 | 1.030 | 0.062 | 0.158 | 0.708 | 0.711 | 5.00e-05 | 5.00e-05 | 9.95e-05 | 9.95e-05 | same |
| cube-10 | 1e-6 | 0.025 | 0.024 | 0.974 | 0.002 | 0.027 | 0.554 | 0.560 | 6.10e-08 | 6.10e-08 | 2.50e-07 | 2.50e-07 | same |
| cube-10 | 1e-8 | 0.052 | 0.052 | 0.995 | 0.009 | 0.031 | 0.481 | 0.478 | 1.61e-11 | 1.61e-11 | 4.61e-12 | 4.61e-12 | same |
| dp-w1-100 | 1e-3 | 0.031 | 0.029 | 0.916 | 0.030 | 0.027 | 0.483 | 0.490 | 7.56e-05 | 7.56e-05 | 4.38e-05 | 4.38e-05 | differ |
| dp-w1-100 | 1e-6 | 0.040 | 0.037 | 0.928 | 0.046 | 0.043 | 0.500 | 0.500 | 2.92e-07 | 2.92e-07 | 3.60e-07 | 3.60e-07 | differ |
| dp-w1-100 | 1e-8 | 0.094 | 0.095 | 1.004 | 0.040 | 0.018 | 0.551 | 0.538 | 3.22e-10 | 3.22e-10 | 1.89e-10 | 1.89e-10 | same |
| w1-100 | 1e-3 | 0.023 | 0.022 | 0.947 | 0.037 | 0.021 | 0.484 | 0.486 | 5.42e-05 | 5.42e-05 | 9.06e-05 | 9.06e-05 | differ |
| w1-100 | 1e-6 | 0.028 | 0.027 | 0.946 | 0.041 | 0.070 | 0.497 | 0.508 | 9.05e-08 | 9.05e-08 | 2.59e-07 | 2.59e-07 | differ |
| w1-100 | 1e-8 | 0.077 | 0.077 | 1.002 | 0.020 | 0.013 | 0.538 | 0.541 | 1.58e-10 | 1.58e-10 | 2.19e-10 | 2.19e-10 | same |
| w1-500 | 1e-3 | 0.367 | 0.355 | 0.967 | 0.005 | 0.008 | 3.667 | 3.673 | 1.15e-04 | 1.15e-04 | 1.67e-04 | 1.67e-04 | differ |
| w1-500 | 1e-6 | 0.512 | 0.499 | 0.977 | 0.065 | 0.086 | 3.795 | 3.781 | 6.24e-08 | 6.24e-08 | 2.05e-07 | 2.05e-07 | same |
| w1-500 | 1e-8 | 0.856 | 0.847 | 0.989 | 0.027 | 0.021 | 2.398 | 2.378 | 5.30e-10 | 5.30e-10 | 5.87e-10 | 5.87e-10 | same |
| w2-100 | 1e-3 | 0.041 | 0.037 | 0.898 | 0.074 | 0.011 | 0.528 | 0.538 | 4.77e-05 | 4.77e-05 | 7.74e-05 | 7.71e-05 | differ |
| w2-100 | 1e-6 | 0.053 | 0.052 | 0.981 | 0.102 | 0.025 | 0.554 | 0.550 | 1.08e-07 | 1.08e-07 | 2.63e-07 | 2.63e-07 | differ |
| w2-100 | 1e-8 | 0.141 | 0.139 | 0.989 | 0.028 | 0.029 | 0.577 | 0.575 | 1.29e-10 | 1.29e-10 | 1.03e-10 | 1.03e-10 | same |
| w2-500 | 1e-3 | 0.470 | 0.481 | 1.022 | 0.023 | 0.046 | 5.027 | 5.027 | 8.90e-05 | 8.89e-05 | 9.83e-05 | 9.85e-05 | differ |
| w2-500 | 1e-6 | 0.718 | 0.702 | 0.976 | 0.061 | 0.058 | 5.029 | 5.036 | 6.57e-08 | 6.57e-08 | 1.72e-07 | 1.72e-07 | differ |
| w2-500 | 1e-8 | 1.360 | 1.343 | 0.987 | 0.037 | 0.016 | 3.694 | 3.692 | 3.27e-10 | 3.27e-10 | 1.83e-10 | 1.83e-10 | same |
| w3-100 | 1e-3 | 0.608 | 0.615 | 1.011 | 0.005 | 0.060 | 7.655 | 7.585 | 8.91e-05 | 8.91e-05 | 9.84e-05 | 9.84e-05 | differ |
| w3-100 | 1e-6 | 0.801 | 0.817 | 1.020 | 0.020 | 0.048 | 5.494 | 5.551 | 1.01e-07 | 1.01e-07 | 2.13e-07 | 2.13e-07 | same |
| w3-100 | 1e-8 | 1.233 | 1.208 | 0.979 | 0.037 | 0.009 | 3.881 | 3.821 | 2.46e-10 | 2.46e-10 | 3.60e-10 | 3.60e-10 | same |
| w3u-200 | 1e-3 | 0.275 | 0.280 | 1.018 | 0.018 | 0.111 | 1.865 | 1.851 | 1.04e-04 | 1.04e-04 | 1.55e-04 | 1.55e-04 | same |
| w3u-200 | 1e-6 | 0.295 | 0.297 | 1.005 | 0.017 | 0.013 | 1.800 | 1.820 | 7.98e-08 | 7.98e-08 | 1.80e-07 | 1.80e-07 | same |
| w3u-200 | 1e-8 | 0.356 | 0.355 | 0.997 | 0.025 | 0.014 | 1.224 | 1.206 | 3.78e-10 | 3.78e-10 | 6.28e-10 | 6.28e-10 | same |

B ÷ A: geometric mean 0.983, median 0.989 over 27 cases; slower than 1.03×: cube-10 1e-3 1.030.

Not adopted (the plan's rule: faster than today's by more than the noise on the median, no case slower than 3 %): the
median 0.989 is within every case's spread (2–10 %). The checksums differ where pairs convert (exact P2P in place of
M2P/P2L) and the errors move by at most 6 % (clus-10 at 1e-3: φ 3 %, ∇φ 6 %, both lower). CUDA keeps NEON's W/X costs; the measured
crossovers stand in §4 for a later device cost model.

## 7. CH7.5g: Laplace's device near rule

`scaling --backend cuda --kinds --near off` on the Plummer sphere and the clusters at N = 10⁶ (one rank), the fitted α per
kind (`alpha_ns`, ns per counted unit; `scaling::ModelFit`), and N_W = α_M2P / α_P2P, N_X = α_P2L / α_P2P:
| case | α P2M | α M2M | α M2L | α P2L | α L2L | α L2P | α M2P | α P2P | N_W | N_X |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| clusters-n1000000-f32-p3 | 1.013 | 16.831 | 0.235 | 0.089 | 16.273 | 0.973 | 0.090 | 0.005 | 17.0 | 16.9 |
| clusters-n1000000-f32-p6 | 1.008 | 17.150 | 0.466 | 0.093 | 16.570 | 1.002 | 0.136 | 0.005 | 25.7 | 17.6 |
| clusters-n1000000-f32-p8 | 0.998 | 16.937 | 90.831 | 0.106 | 16.721 | 1.291 | 0.180 | 0.005 | 33.9 | 20.1 |
| clusters-n1000000-f64-p12 | 1.972 | 22.671 | 257.009 | 0.237 | 22.526 | 7.728 | 0.490 | 0.008 | 64.5 | 31.2 |
| clusters-n1000000-f64-p3 | 1.021 | 17.608 | 0.304 | 0.118 | 16.488 | 1.009 | 0.110 | 0.008 | 14.5 | 15.6 |
| clusters-n1000000-f64-p6 | 1.011 | 17.352 | 0.621 | 0.108 | 16.503 | 1.202 | 0.186 | 0.007 | 24.8 | 14.4 |
| clusters-n1000000-f64-p8 | 1.128 | 17.136 | 126.323 | 0.135 | 16.453 | 1.669 | 0.262 | 0.008 | 34.5 | 17.8 |
| plummer-n1000000-f32-p3 | 0.899 | 20.184 | 0.237 | 0.078 | 19.312 | 0.878 | 0.091 | 0.005 | 18.2 | 15.5 |
| plummer-n1000000-f32-p6 | 0.873 | 20.034 | 0.447 | 0.076 | 19.376 | 0.848 | 0.160 | 0.005 | 31.9 | 15.3 |
| plummer-n1000000-f32-p8 | 0.884 | 20.302 | 94.369 | 0.087 | 19.640 | 0.985 | 0.219 | 0.005 | 42.9 | 17.2 |
| plummer-n1000000-f64-p12 | 1.567 | 24.515 | 266.216 | 0.209 | 23.242 | 6.958 | 0.630 | 0.007 | 85.1 | 28.2 |
| plummer-n1000000-f64-p3 | 0.919 | 20.931 | 0.307 | 0.099 | 20.182 | 0.880 | 0.114 | 0.007 | 15.4 | 13.3 |
| plummer-n1000000-f64-p6 | 0.922 | 21.017 | 0.611 | 0.088 | 19.888 | 0.966 | 0.238 | 0.007 | 32.1 | 11.9 |
| plummer-n1000000-f64-p8 | 0.919 | 20.639 | 129.152 | 0.111 | 19.598 | 1.310 | 0.339 | 0.007 | 45.8 | 15.0 |

Then `--near cost` (the host model's crossovers, Kathleen's constants: today's default on the device) against `--near
W,X` with the device's, five launches each in A B B A A order (`--evals 10`), `wall_ms` the median:
| case | crossovers (host model) | crossovers (device) | eval ms host model | eval ms device | ratio | spread host model | spread device |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| clusters-n1000000-f32-p3 | 338.3,118.8 | 17.0,16.9 | 32.052 | 33.680 | 1.051 | 0.068 | 0.043 |
| clusters-n1000000-f32-p6 | 826.6,425.8 | 25.7,17.6 | 35.357 | 36.389 | 1.029 | 0.112 | 0.046 |
| clusters-n1000000-f32-p8 | 1369.9,688.4 | 33.9,20.1 | 40.187 | 37.973 | 0.945 | 0.015 | 0.147 |
| clusters-n1000000-f64-p12 | 1779.8,855.4 | 64.5,31.2 | 78.239 | 82.950 | 1.060 | 0.078 | 0.079 |
| clusters-n1000000-f64-p3 | 216.9,73.3 | 14.5,15.6 | 52.619 | 49.760 | 0.946 | 0.070 | 0.044 |
| clusters-n1000000-f64-p6 | 542.9,231.6 | 24.8,14.4 | 55.377 | 56.387 | 1.018 | 0.063 | 0.046 |
| clusters-n1000000-f64-p8 | 853.0,410.0 | 34.5,17.8 | 57.481 | 59.377 | 1.033 | 0.057 | 0.002 |
| plummer-n1000000-f32-p3 | 338.3,118.8 | 18.2,15.5 | 30.863 | 32.483 | 1.053 | 0.118 | 0.150 |
| plummer-n1000000-f32-p6 | 826.6,425.8 | 31.9,15.3 | 38.039 | 37.880 | 0.996 | 0.072 | 0.014 |
| plummer-n1000000-f32-p8 | 1369.9,688.4 | 42.9,17.2 | 40.480 | 39.447 | 0.974 | 0.016 | 0.030 |
| plummer-n1000000-f64-p12 | 1779.8,855.4 | 85.1,28.2 | 74.836 | 75.868 | 1.014 | 0.040 | 0.003 |
| plummer-n1000000-f64-p3 | 216.9,73.3 | 15.4,13.3 | 52.398 | 52.102 | 0.994 | 0.079 | 0.053 |
| plummer-n1000000-f64-p6 | 542.9,231.6 | 32.1,11.9 | 55.941 | 54.592 | 0.976 | 0.058 | 0.022 |
| plummer-n1000000-f64-p8 | 853.0,410.0 | 45.8,15.0 | 61.512 | 59.503 | 0.967 | 0.118 | 0.051 |

Not adopted: the device's crossovers convert far fewer pairs but move the evaluation by 0.945–1.060×, within the spreads
(0.2–15 %), three cases 5–6 % slower. Laplace's device keeps the host model's crossovers under `Auto`.

## 8. D9 (CHA.8c, constraint 1)

Laplace's device code changes by moves (`Link` and three functions into `device_shared.rs`) and two new `DataKind`s, which
Laplace never moves; its host path is untouched. `tools/helmholtz/tasks/ch7-5f-runs.sh`'s stage `bench` (`tetraleaf-bench
--backend cuda --precision f32,f64 --degree 8 --n 1000000`, `Auto`: PlaneWave on the device), `main` 3e4cce46 (A) against the
branch af5dc47b (B), ten launches A B B A A B B A A B, the gate quiet (no other GPU process, load ≤ 1.1), the evaluation's
median of 10 per launch, ms:
| precision | p | main (ms) | branch (ms) | spread (ms) | Δ median | within noise | errors equal |
| --- | ---: | --- | --- | ---: | ---: | --- | --- |
| f32 | 8 | 25.06, 25.90, 25.36, 26.53, 25.04 | 25.62, 25.53, 25.66, 25.52, 25.75 | 1.50 | +0.26 (+1.0%) | yes | yes |
| f64 | 8 | 45.18, 48.60, 45.41, 56.01, 48.55 | 48.34, 48.26, 45.06, 49.47, 48.89 | 10.83 | -0.21 (-0.4%) | yes | yes |

Within the noise at both precisions, the errors equal; Laplace's device outputs are bit for bit `main`'s (18 files, §1).

## 9. Reproduction

On locust from the branch's tree (`tools/gh200/sync.sh`; base tree a checkout of `main`):

```sh
tools/helmholtz/tasks/group-b-runs.sh /data/ucahtbe/runs/group-b <base-tree> build residency kinds lalpha leaf
python3 tools/helmholtz/tasks/group-b-tables.py lalpha /data/ucahtbe/runs/group-b /data/ucahtbe/runs/group-b/lnear.txt
LNEAR=/data/ucahtbe/runs/group-b/lnear.txt tools/helmholtz/tasks/group-b-runs.sh /data/ucahtbe/runs/group-b <base-tree> lnear
CAND=<candidate tree> AB_NAME=wx tools/helmholtz/tasks/group-b-runs.sh /data/ucahtbe/runs/group-b <base-tree> cand-build ab
CAND=<candidate tree> AB_NAME=leaf EPS=1e-3,1e-6 tools/helmholtz/tasks/group-b-runs.sh /data/ucahtbe/runs/group-b <base-tree> cand-build ab
ONLY=bench tools/helmholtz/tasks/ch7-5f-runs.sh <base-tree> . /data/ucahtbe/runs/group-b/d9-cuda
python3 tools/helmholtz/tasks/group-b-tables.py residency|kinds|leaf|lnear /data/ucahtbe/runs/group-b
python3 tools/helmholtz/tasks/group-b-tables.py ab /data/ucahtbe/runs/group-b wx|leaf
```
