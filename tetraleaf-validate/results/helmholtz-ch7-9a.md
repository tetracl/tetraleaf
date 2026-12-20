# CUDA leaf size by point count

Keep 128 at both tested tolerances. Over the [54 confirmations](m1/A9)
the median evaluation gain was 0.22%, below 1.70% median relative noise.
Eight ratios exceeded 1.03, seven of them with a changed leaf size.
Accuracy passed. On changed cases the largest relative ℓ₂ error divided
by ε was 0.351 at the samples and 0.442 over all targets on small cases.

## Choice from the sweep

The [sweep](m1/A9-sweep) follows [group B §5](helmholtz-group-b.md)
with fixed counts and both W4 distributions added. At ε = 10⁻⁶ use W1
and W2 at kD = 500, W3 at 200, cube and clusters at 10. For each row run
64, 128, 256, 512 and 1024 forward then backward, two launches per visit.
Divide each four-launch evaluation median by the same workload's 128
median. Choose the minimum across leaf sizes after taking the median
across the five workloads, so a long evaluation has no extra weight.

| Points | 64 | 128 | 256 | 512 | 1024 | Candidate |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100,000 | 0.992 | 1 | 1.207 | 1.049 | 1.046 | 64 |
| 1,000,000 | 1.019 | 1 | 1.056 | 1.120 | 1.119 | 128 |
| 10,000,000 | 1.036 | 1 | 0.921 | 0.968 | 1.400 | 256 |

W2 uses 62,387, 623,875 and 6,238,748 sphere points before cap replacement.
Every launch checks the resulting 99,999, 1,000,000 or 10,000,000 points.
W2 at 99,999 belongs to the small tier.

## Confirmation

Use the nine [design §6](../../docs/design.md#6-leaf-selection) cases at
both tolerances and each size. Launch A B B A A B afresh for each row.
A uses the default. B supplies the candidate explicitly, including at one
million. Check the built leaf setting every time. Ratios are B / A using
the median on each side. Noise is A's range divided by its median.

| Points | Median build ratio | Median evaluation ratio | Worst evaluation ratio | Above 1.03 |
| ---: | ---: | ---: | ---: | ---: |
| 100,000 | 1.005 | 0.981 | 1.043 | 1 |
| 1,000,000 | 0.999 | 1.002 | 1.049 | 1 |
| 10,000,000 | 0.803 | 1.005 | 1.084 | 6 |

At 10 million points, 256 can save build time for a single solve.
For example, on W2 at kD = 500 and ε = 10⁻³ it cuts build time by
19.6% but raises evaluation time by 8.37%, the worst slowdown.
It also misses at that tolerance on W2 at 100, W3 at 100 and both W4
distributions, and at 10⁻⁶ on W3 at 200. The small miss is W1 at 100
and 10⁻⁶. The equal-setting miss on W3 at one million, 200 and 10⁻³
is inside the baseline's 7.50% range. All count against the guard.

## Reproduction

On a quiet GH200 using the project environment, Rust 1.99.0, CUDA 12.6,
Open MPI 5, one rank with 72 cores and single-threaded BLAS. The library
is main at f0211cab. Use a fresh output directory. The last stage can
also replay a complete campaign without launching the solver.

```sh
cargo build --release -p tetraleaf-validate --features cuda --example cuda_leaves
for stage in sweep confirm report; do
    python3 tools/helmholtz/tasks/ch7-9a.py target/measure "$stage"
done
M1_RESULTS="$PWD/target/measure" cargo test --release -p tetraleaf-validate --features cuda --test m1 m1_device_leaves
```

The [runner](../examples/cuda_leaves.rs) uses the library defaults,
seeded random complex charges or dipoles and gradients in f64. Each
process builds once and times the second of two evaluations. Only direct
references are cached, keyed by the problem, targets and wavenumber.
Compare both fields with the direct sums on 1,000 samples and also at
every point for the small tier. The [driver](../../tools/helmholtz/tasks/ch7-9a.py)
reports seconds and checks finite inputs before summarising.

- A9-sweep gives case, count and leaf in the key, then median build,
  median evaluation and relative evaluation range.
- A9 gives case, count and ε, six evaluation times in launch order,
  two median builds, two leaf settings and the worst sampled relative
  error over both fields and all three B launches. Changed small cases
  also have a full-target maximum. The decision bits are qualification
  and adoption. The Rust test recomputes the choice and guards.
