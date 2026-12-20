# CH7.10 · One-rank CUDA construction

## Where the time went

I recommend using the existing pool for Morton encoding on one rank
with a Helmholtz device. Indexed collection preserves position, including
ties. The octree and communicators stay on the calling
thread. Below the existing grain or without a pool, use the scalar path.
The plan already splits its first pass into ranges. Keep the ordered join
and second pass on the caller to preserve allocation locality.

Before changing the code, I timed these parts on main (`d99b448d`) with
one rank and either one or 72 threads at ε = 10⁻⁶. Times are milliseconds,
summed across sources and targets or levels as applicable. Tree includes
encoding. Routes includes sender preparation, self exchange and extraction,
arrival lookup, receiver construction and coordinate gather. Plan includes
joining the partial rows and finishing the level lists.

| Case | Threads | Tree | Encode | Routes | Sender | Exchange | Lookup | Receiver | Gather | Plan | Join | Finish |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| w2-500 | 1 | 313.3 | 85.1 | 686.2 | 47.1 | 27.8 | 516.0 | 44.6 | 43.8 | 2000.7 | 9.1 | 73.2 |
| w2-500 | 72 | 305.1 | 84.0 | 175.8 | 44.8 | 28.9 | 8.5 | 40.8 | 44.6 | 350.6 | 20.7 | 72.8 |
| w3-100 | 1 | 350.5 | 104.3 | 1504.3 | 54.7 | 38.1 | 1266.3 | 62.2 | 76.3 | 1588.6 | 10.2 | 83.4 |
| w3-100 | 72 | 341.2 | 103.7 | 253.6 | 52.0 | 38.6 | 20.6 | 60.5 | 74.8 | 244.3 | 27.6 | 87.8 |
| w3u-200 | 1 | 87.4 | 28.0 | 196.1 | 13.5 | 9.1 | 142.6 | 12.3 | 16.8 | 717.7 | 5.9 | 24.9 |
| w3u-200 | 72 | 79.8 | 25.4 | 57.8 | 12.8 | 10.7 | 3.7 | 12.7 | 16.1 | 108.0 | 8.5 | 26.1 |

## Why isolate the change

A [first experiment](m1/points/shared.patch) also pooled the coordinate
gather by origin and used both changes in the shared pipeline. At 72
threads tree plus routes fell from 481 to 362 ms on W2, 595 to 431 ms on
W3 and 138 to 102 ms on W3u. The gathered coordinates and point order
matched on all cases. But the shared change failed Laplace D9 on Arm.
These are all initial misses and their one repeat. Numbers are median
slowdown / allowed baseline range, both as percentages of baseline median.

| Row | First | Repeat |
| --- | ---: | ---: |
| Arm f32 p6 classes summary | 1.37 / 0.90 | 1.33 / 0.60 |
| Arm f32 p6 rotation summary | 4.03 / 0.36 | 3.65 / 0.60 |
| Arm f32 p6 rotation kinds | 4.00 / 0.98 | 4.11 / 0.28 |
| CUDA f32 p3 dense kinds | 2.54 / 1.35 | 1.19 / 2.81 |
| CUDA f64 p6 auto summary | 4.36 / 1.90 | 3.05 / 7.31 |

Both CUDA repeats passed. All x86 rows passed on the first run. These
measurements reject the shared variant without identifying the cause.
Keep the shared route and host build unchanged.

## Remaining serial work

For the device-only change the 72-thread tree fell from 305 to 220 ms
on W2, 341 to 235 ms on W3 and 80 to 54 ms on W3u. Routes moved by
less than 2 ms. Plan went from 351 to 310, 244 to 285 and 108 to 110 ms.
All three evaluation checksums matched. Single launches, with extra
clocks on main, cannot resolve small effects.

In separate instrumented 72-thread runs at 10⁻⁶ encoding took 1.8 ms
on W3 and 1.5 ms on W2. For the remaining serial regions the table gives
caller CPU / wall milliseconds from Linux thread scheduler counters and
elapsed time, summed before rounding.

| Case | Octree construction | Sender, exchange, receiver | Gather | Plan join and finish |
| --- | ---: | ---: | ---: | ---: |
| w3-100 | 232 / 233 | 154 / 150 | 70 / 74 | 100 / 112 |
| w2-500 | 212 / 218 | 102 / 116 | 50 / 43 | 81 / 94 |

One calling thread accounts for most of the elapsed time. The octree
consumes the complete key array. Routing constructs a stable permutation,
including the MPI self exchange. The plan concatenates ranges in order
and converts box indices once leaf numbering is complete. Parallelising
around those dependencies would need separate changes inside the octree
or plan. The CPU samples have roughly 10 ms granularity per interval,
so short intervals can show more CPU than elapsed time. They cannot distinguish cache
stalls from arithmetic or establish a memory bandwidth ceiling.

## Historical comparisons

Relative to [group B §3](helmholtz-group-b.md#3-the-one-rank-device-build-b39),
the geometric means of the 27 new/old ratios are 0.551 for octree, 0.285
for routes, 0.455 for plan and 0.576 for build. Plan was slower in 12 cases.
The current baseline already differs substantially from group B. For example
W3 at 10⁻⁶ took 254 ms in routes before this change versus 1980 ms there.

The last four columns use [CH7.6](helmholtz-ch7-6.md) §§2–3. Divide each
device build (then, now) by the same historical FMM3D closest-match tree
time and separately by the whole call. The closest build and tolerance
agree across those tables on these cases. FMM3D's tree omits setup in its
call, while our build includes opening CUDA. Ratios use published rounded
seconds, with the least precision for short tree times. Geometric means
fell from 33.72 to 19.95 against tree and 0.631 to 0.374 against call.
This is a fixed historical comparison, with no new FMM3D matching.

| Case | ε | Build s | Octree s | Routes s | Plan s | Then/tree | Now/tree | Then/call | Now/call |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| clus-10 | 1e-3 | 0.3659 | 0.0076 | 0.0083 | 0.0487 | 53.17 | 30.49 | 2.099 | 1.204 |
| clus-10 | 1e-6 | 0.4147 | 0.0073 | 0.0071 | 0.0524 | 37.50 | 29.62 | 0.949 | 0.750 |
| clus-10 | 1e-8 | 0.4503 | 0.0074 | 0.0073 | 0.0412 | 46.67 | 37.52 | 0.352 | 0.283 |
| cube-10 | 1e-3 | 0.3774 | 0.0068 | 0.0088 | 0.0230 | 49.50 | 26.96 | 7.966 | 4.338 |
| cube-10 | 1e-6 | 0.4035 | 0.0068 | 0.0087 | 0.0431 | 49.18 | 36.68 | 2.273 | 1.695 |
| cube-10 | 1e-8 | 0.3556 | 0.0060 | 0.0072 | 0.0061 | 39.08 | 29.63 | 1.461 | 1.108 |
| dp-w1-100 | 1e-3 | 0.3467 | 0.0053 | 0.0054 | 0.0226 | 95.60 | 69.34 | 1.522 | 1.104 |
| dp-w1-100 | 1e-6 | 0.3791 | 0.0052 | 0.0056 | 0.0228 | 83.17 | 63.18 | 1.485 | 1.128 |
| dp-w1-100 | 1e-8 | 0.4000 | 0.0051 | 0.0053 | 0.0145 | 87.17 | 66.67 | 0.781 | 0.597 |
| w1-100 | 1e-3 | 0.3482 | 0.0052 | 0.0054 | 0.0225 | 79.33 | 58.03 | 1.659 | 1.213 |
| w1-100 | 1e-6 | 0.3689 | 0.0052 | 0.0056 | 0.0229 | 82.50 | 61.48 | 1.313 | 0.979 |
| w1-100 | 1e-8 | 0.4172 | 0.0050 | 0.0050 | 0.0144 | 130.75 | 104.30 | 0.864 | 0.690 |
| w1-500 | 1e-3 | 1.4984 | 0.1379 | 0.1102 | 0.2608 | 28.69 | 11.80 | 0.254 | 0.104 |
| w1-500 | 1e-6 | 1.6782 | 0.1341 | 0.1151 | 0.2934 | 27.79 | 12.71 | 0.194 | 0.089 |
| w1-500 | 1e-8 | 1.2825 | 0.1183 | 0.1019 | 0.0847 | 22.08 | 12.10 | 0.091 | 0.050 |
| w2-100 | 1e-3 | 0.3783 | 0.0089 | 0.0081 | 0.0409 | 57.67 | 42.03 | 1.079 | 0.786 |
| w2-100 | 1e-6 | 0.4144 | 0.0088 | 0.0080 | 0.0417 | 53.90 | 41.44 | 0.747 | 0.574 |
| w2-100 | 1e-8 | 0.4370 | 0.0085 | 0.0083 | 0.0262 | 69.12 | 54.62 | 0.502 | 0.397 |
| w2-500 | 1e-3 | 1.8966 | 0.2251 | 0.1783 | 0.3322 | 18.44 | 6.97 | 0.279 | 0.105 |
| w2-500 | 1e-6 | 2.1008 | 0.2202 | 0.1748 | 0.3103 | 22.15 | 9.09 | 0.189 | 0.078 |
| w2-500 | 1e-8 | 1.7431 | 0.2058 | 0.1713 | 0.1648 | 15.86 | 7.58 | 0.111 | 0.053 |
| w3-100 | 1e-3 | 2.2370 | 0.2431 | 0.2574 | 0.2334 | 12.95 | 3.82 | 0.971 | 0.287 |
| w3-100 | 1e-6 | 2.1053 | 0.2354 | 0.2539 | 0.2850 | 9.19 | 3.60 | 0.496 | 0.195 |
| w3-100 | 1e-8 | 1.6206 | 0.2233 | 0.2383 | 0.1080 | 6.10 | 2.74 | 0.281 | 0.126 |
| w3u-200 | 1e-3 | 0.9053 | 0.0578 | 0.0566 | 0.1057 | 12.77 | 6.56 | 0.526 | 0.270 |
| w3u-200 | 1e-6 | 0.9012 | 0.0544 | 0.0592 | 0.1098 | 15.48 | 7.91 | 0.392 | 0.200 |
| w3u-200 | 1e-8 | 0.8262 | 0.0540 | 0.0557 | 0.0502 | 9.70 | 7.18 | 0.223 | 0.165 |

## Reproduction

Use the GH200 environment, release f64, one BLAS thread and an idle
machine as in [Measurement](../../AGENTS.md#measurement). From each
workspace root run the [driver](m1/points/run.sh) with a fresh absolute
output directory under target and a mode. For `profile` copy the driver
directory into a copy of main at `d99b448d` first. To reproduce the
discarded experiment also apply `patch -p1 -F0` there with
`tetraleaf-validate/results/m1/points/shared.patch` as stdin, then run
`timing` and `order`. For the final comparison use `timing` on the PR
checkout. The [matrix](../../tools/helmholtz/ch9-1-matrix.txt) supplies
the distributions and source kinds. Each invocation uses library defaults,
a fresh process and two evaluations. Only the build enters these ratios.
The direct oracle cache may be reused.

For `order` use the changed checkout. In a disposable copy the exporter
checks every gathered triple against its input by position, then saves
each leaf key and original position as little-endian u64 pairs for sources
then targets. The serial CUDA build requests one thread and has no pool.
The candidate requests 72 with the usual library caps. The driver compares
the files before saving their sizes and SHA-256 digests. Set `M1_RESULTS`
to that output directory and run
`cargo test -p tetraleaf-validate --test m1 m1_point_order` for raw replay.
Without that variable the test checks the [saved comparisons](m1/A7).
