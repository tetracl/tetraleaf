# CH4.3g · Placement across repeated builds

[Design §4](../../docs/design.md#4-distributed-construction-and-memory) and
[group C §2](helmholtz-group-c.md#2-ch43f-kathleens-drift-within-a-launch)
specify the case. Slurm job 694390 ran the control and then the experiment
on the same exclusive two-socket Xeon Gold 6248 node. Both use the release
harness at 09e448fc with the A6 export hook, disabled during timing. Each
launch builds W3 at N = 1,000,000, kD = 200, with complex charges, gradients
and the group C settings (auto plane waves, diagonal off).

The [experiment](m1/drift/pool.patch) replaces serial store initialization
with indexed Rayon collection on the existing Helmholtz pool. It covers
the multipoles, locals, source, target input and target output stores, plus
the operator's plane-wave and RCR contribution buffers where allocated.
Only filling the arrays moves to workers. MPI stays on the calling thread.
The patch applies to an isolated copy under the build target. The library
keeps its original constructors.

## Measurements

Each time is the median of three launches, using the slowest rank's second
evaluation for each build. The ratio divides the fourth median by the first.
The single-build control reports the fourth evaluation of one build.
The current harness records the last evaluation in both cases. Node 0's share follows group C. Sample process memory every five
seconds, keep samples above half the launch peak, take the median MiB on
each node, divide node 0 by their sum and report the median share over
launches. Node 1 holds the remainder. This process-wide measure includes
other allocations and cannot identify placement of any one buffer.

| Initialization | ε | Layout | Evaluation seconds in build order | Last ÷ first | Node 0 |
| --- | --- | --- | --- | ---: | ---: |
| control | 1e-6 | 1 × 40 | 1.69, 2.03, 2.08, 2.12 | 1.254 | 0.89 |
| control | 1e-6 | 2 × 20 | 1.66, 1.66, 1.64, 1.64 | 0.988 | 0.51 |
| control | 1e-6 | 1 × 40 interleaved | 1.77, 1.83, 1.81, 1.76 | 0.994 | 0.51 |
| control | 1e-6 | 1 × 40 single build | 1.65 | – | 0.79 |
| pool | 1e-6 | 1 × 40 | 1.84, 1.86, 2.07, 2.16 | 1.174 | 0.73 |
| pool | 1e-6 | 2 × 20 | 1.75, 1.76, 1.77, 1.74 | 0.994 | 0.50 |
| pool | 1e-6 | 1 × 40 interleaved | 1.87, 1.80, 2.00, 1.79 | 0.957 | 0.52 |
| pool | 1e-6 | 1 × 40 single build | 1.75 | – | 0.59 |
| control | 1e-8 | 1 × 40 | 2.22, 2.68, 2.55, 2.48 | 1.117 | 0.89 |
| control | 1e-8 | 2 × 20 | 2.12, 2.14, 2.17, 2.15 | 1.014 | 0.50 |
| control | 1e-8 | 1 × 40 interleaved | 2.22, 2.26, 2.27, 2.11 | 0.950 | 0.49 |
| control | 1e-8 | 1 × 40 single build | 2.07 | – | 0.80 |
| pool | 1e-8 | 1 × 40 | 2.38, 2.61, 2.88, 2.70 | 1.134 | 0.86 |
| pool | 1e-8 | 2 × 20 | 2.25, 2.26, 2.25, 2.27 | 1.009 | 0.50 |
| pool | 1e-8 | 1 × 40 interleaved | 2.44, 2.38, 2.25, 2.27 | 0.930 | 0.50 |
| pool | 1e-8 | 1 × 40 single build | 2.18 | – | 0.57 |

## Rank guidance

Use one rank per socket for repeated builds of this workload. With the
existing initialization, binding two ranks to 20 cores each reduced the
fourth median from 2.12 to 1.64 seconds (22.6%) at 1e-6 and from 2.48 to
2.15 seconds (13.3%) at 1e-8. The last-to-first change stayed within 1.5%
at both tolerances. Interleaving also limited slowdown. At 1e-8 its fourth
median was slightly faster than two ranks, but its first three were slower.

Pool initialization left a 17.4% and 13.4% slowdown at 1 × 40. In launch
order the control's node 0 shares were 89%, 90%, 87% and 84%, 92%, 89%
at the two tolerances. The pool gave 75%, 73%, 11% and 11%, 86%, 89%.
The predominant socket can switch. Writing pages from workers cannot
guarantee the placement of memory reused by the allocator. The sides
ran sequentially, so small absolute differences could include run-order
effects. Neither the drift nor the fourth evaluation justifies changing
the shared evaluator's allocation interface.

At each tolerance all four builds agreed byte for byte across both
layouts and both implementations. Each output comprises 8,000,000 finite
f64 words in input point order, including both potential planes and all
six gradient components (CONVENTIONS §3.15).

## Reproduction

Use a fresh checkout of this revision for the zero-context patch. The
launcher checks the eight input files against [their hashes](m1/drift/sources.sha256).
Follow the [cluster guide](../../tools/kathleen/README.md) for quota, queue,
sync and dry-run checks. Submit a single node with the standard exclusions
for timed jobs in `TIMING_EXCLUSIONS` (the two nodes listed in the guide).

```sh
tools/kathleen/submit.sh --exclude="$TIMING_EXCLUSIONS" --time=01:30:00 -- run.sbatch 'bash tetraleaf-validate/results/m1/drift/run.sh'
```

Copy the job's complete `logs/drift-<job>` directory into a fresh
`target/measurements` on the checking machine, retaining the `control`
and `pool` subdirectories. From the workspace root run

```sh
python3 -B tetraleaf-validate/results/m1/drift/summarize.py target/measurements
M1_RESULTS="$PWD/target/measurements" cargo test -p tetraleaf-validate --test m1 m1_first_touch
```

The [launcher](m1/drift/run.sh) runs [group C](../../tools/helmholtz/tasks/group-c-runs.sh)
and separate four-build launches for full output export. The
[reader](m1/drift/summarize.py) checks the cases and produces
[A6](m1/A6) (node 0 fraction, then seconds in build order) and
[A6-bits](m1/A6-bits) (word count and SHA-256 per build). CI replays
both tables. With `M1_RESULTS`, the test also verifies the summaries
against the raw files, checks each rank's extent and finite values,
and compares complete point-ordered outputs byte for byte.

For a fresh production replay after later changes to the patched files,
append `--control-only` to the launcher command inside the Slurm step.
Keep the resulting `control-only` marker with the fresh outputs. This
runs and verifies the full production matrix without applying the retired
experiment to a different revision. The test always checks the archived
paired comparison too. A missing pool directory alone cannot select this mode.
