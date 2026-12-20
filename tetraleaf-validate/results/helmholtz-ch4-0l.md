# CH4.0l — RCR class batching

I recommend keeping the current host path and the reference summation
order. Class batching helps when W1 level 2 is forced through RCR, but
the default already sends every pair there through the diagonal form.
There is no measured saving for that workload to offset the additional
scratch or a second dispatch rule. The tests below cover [M1.T10](../../docs/plans/M1.md#t10-evaluate-rcr-class-batching-ch40l)
and [design §5](../../docs/design.md#5-accuracy-and-translation-choices).

## Where RCR runs

W1, 1,989,437 points, kD = 500, one rank per node, current defaults.
C counts cores, 40 on AVX-512 and 72 on NEON. Pair counts come
from the harness's Diagonal M2L table. A level
handled entirely by waves is excluded from the denominator.

| C | ε | RCR pairs at level 2 | RCR pairs on mixed levels |
| --- | --- | --- | --- |
| 40 | 10⁻³, 10⁻⁶ | 0 / 2,504 | No mixed levels at either tolerance |
| 40 | 10⁻⁸ | 0 / 2,504 | L4 2,784 / 54,000 and L5 82,406 / 224,236 |
| 72 | 10⁻³ | 0 / 2,504 | No mixed levels |
| 72 | 10⁻⁶ | 0 / 2,504 | L7 760,270 / 1,369,333 |
| 72 | 10⁻⁸ | 0 / 2,504 | L4 2,784 / 54,000 |

All 34 classes take the form on level 2 (p = 116, 129 and 135). RCR on a mixed level runs inside
`operator_diagonal`, outside the level call tested below. Timings for
p = 131 cannot price those residual pairs at much smaller degrees.

## Forced comparison

Use the [CH4.0i](helmholtz-ch4-0i.md) degree rule (CH3.3, ε = 10⁻⁶),
turn the form off and select the pair split. This restores p = 131 at
level 2. Both sides keep the production class sort, workspace limit and
target reduction. Only level 2 changes. In each eight-slot chunk, split
at every change of (polar angle, distance). For each run of at least two
slots rotate the inputs individually in azimuth, share the y-block and
coaxial reads across CH9.2a columns, then undo each azimuth. A singleton
uses the ordinary contribution. All the rotations and row sums keep their
original term order (CONVENTIONS §3.15).

Level 2 wall seconds for 2,504 pairs. The order was scalar, batch,
serial batch, serial scalar, batch, scalar. One fresh launch per value.
The serial switch sends only this level through the calling thread,
with the same rank, allocation and work as the parallel call. Efficiency
is each variant's own serial time divided by C times its two-run node
mean. These are diagnostic samples, insufficient to price a general
crossover.

| C | path | serial s | node s, first and last | efficiency |
| ---: | --- | ---: | --- | ---: |
| 40 | scalar | 28.948190 | 1.714718, 1.573331 | 44.0% |
| 40 | batch | 17.605872 | 0.812295, 0.816987 | 54.0% |
| 72 | scalar | 15.653529 | 0.539650, 0.538050 | 40.3% |
| 72 | batch | 9.606655 | 0.235977, 0.236580 | 56.5% |

The mean node speedups were 2.02× and 2.28× respectively.
Neither reached the 70% efficiency target. The untouched builds took 1.554209 and
0.544204 s on the node. The instrumented scalar includes the same
group dispatch as batch with width one. The batch also beats both
unmodified controls.

Each pair at this degree uses a 12.4 MB coaxial matrix and 12.3 MB
of y-blocks. Batching amortises these reads but also accelerates the
serial run used to compute efficiency. There are only 313 eight-slot tasks,
with variable costs where classes split and threads regenerate blocks.
At p = 131 the trial adds 8.92 MB of scratch per thread for packed inputs and
three column buffers. It still writes and rereads 698 MB of slots,
then reduces by target, with at most 64 targets. These traffic and
parallelism limits are plausible contributors to the shortfall.
The timings do not isolate their individual costs.

At the same 1,000 direct-sum samples, relative ℓ₂ errors in potential
and gradient were 1.0724e-7 and 2.6074e-7 on x86 and
1.4363e-7 and 3.5776e-7 on Arm.
Both error ratios were 1.0 on both machines. Every launch matched the
unmodified FMM in all 15,915,496 f64 words per machine, including
the gradients, signed zeros and both complex planes.

## Pair and vectorised sums

On CPU 0, p = 131, offset (0, 2, 0), two planes, median of nine
calls per implementation. The S6 prototype uses its own formula
(k a = 96.39), normalisation and complex layout. The tables pair
uses W1's k̂ = 62.5 and reuses the last angle after a warmup.
The comparison measures work at equal degree. The two conventions
differ. The separate four-lane experiment splits
only contiguous cosine dot products on the return y rotation, then adds
the partial sums in lane order and the remaining terms. It runs only
in the pair example. Changed words count the entire complex contribution.

| C | S6 ms | ordered ms | ordered / S6 | four lanes ms | changed / 34,848 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 40 | 6.454 | 11.435 | 1.77 | 10.368 | 14,588 |
| 72 | 3.392 | 6.356 | 1.87 | 6.495 | 14,588 |

The grouped reduction changes bits and would require coordinating
all equivalent implementations. It is excluded from A10 and from the
library. In the AVX-512 machine's generic build, the four-lane loop
in `apply_y` uses packed `mulpd` and `addpd` on XMM registers.
These are 128-bit operations. Counting a multiply and an add separately,
the two return cosine planes cost 4 × 775,390 operations out of
16 × 1,533,356 for both y rotations and the complex shift (12.6%,
excluding z rotations). Forward, sine and coaxial reductions were
unchanged. This test cannot establish a gain for a full SIMD rewrite.
The Arm build uses NEON `fmul` and `fadd` on pairs of doubles.

## Reproduction

The source was f0211cab. Slurm job 694416 used one exclusive
dual-socket Xeon Gold 6248 node. The GH200 used 72 Neoverse V2
cores. The three preflight loads a minute apart were 1.29, 0.47
and 0.17. Process, load and GPU checks before, during and after
the campaign showed no competing work.

Use the pinned Rust toolchain and the machine environments, one BLAS
thread, an exclusive Slurm node and a quiet GH200. Run from the root,
with a fresh output directory outside each build tree. The [trial](m1/rcr/trial.patch)
applies only in a copy under target. Its W1-specific buffers and switches
are unsuitable for general library calls. The untouched baseline, trial
and S6 have separate build directories.

Run `bash tetraleaf-validate/results/m1/rcr/run.sh C OUT` under
`tools/kathleen/jobs/run.sbatch` with C = 40 or in the GH200 environment
with C = 72. The runner checks the five sources before patching.
It compares all six complete fields byte for byte with an unmodified
build. Copy the two output directories to X86 and ARM, then run

```sh
python3 tetraleaf-validate/results/m1/rcr/summarize.py "$X86" "$ARM" "$PWD/target/a10"
M1_RESULTS="$PWD/target/a10" cargo test -p tetraleaf-validate --test m1 m1_rcr_pairs -- --exact
```

The archive records [both errors](m1/A10) and [word counts and independent
SHA-256 digests](m1/A10-bits). Live replay also checks the full fields
and binds them to their digests. For the pair timings read the RCR column
of `s6` and the last line of `ordered` and `lanes`. For default pair
counts use the level and pair columns of `auto` under Diagonal M2L.
