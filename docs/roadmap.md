# tetraleaf roadmap

The [design](design.md) defines the cases and tolerances.
The [M1 plan](plans/M1.md) orders the tasks and maps each criterion to a test.

## M1: Resolve the Helmholtz follow-ups

Depends on: none

Design: 3, 4, 5, 6, 7, 8

Acceptance:

- All 5 cost-model checks in §4 reproduce their reference counts, class selections or fitted predictions for the same inputs.
- At 1, 2 and 4 ranks the routed, work-cut Helmholtz output matches the one-rank direct route bit for bit.
- For both tolerances in the §5 complex-k case the sampled and full gradient errors are each ≤ ε or the reported limitation matches the measured excess exactly.
- For each §5 class and layout the refitted iprec 3 rule at p_w ≥ 41 preserves the resolving degree and reproduces the choice from its independently computed costs.
- At all 4 group C rank layouts per system the wave tables give bit-identical outputs to private copies with 1 copy per node or a private-copy fallback reporting the measured slowdown at every layout.
- For both §4 drift layouts and both tolerances all 4 builds return identical bits within each layout.
- The 1 × 72 device build preserves point order exactly against the serial pipeline on every group B §3 case.
- For each NEON comparison in §6 the reported 128 versus 256 winner matches the lower measured build plus 1 evaluation time, with ties allowed.
- For the 54 §6 CUDA comparisons at 10⁵ (W2 at 99,999), 10⁶ and 10⁷ points the rule retains the default or shows a median gain beyond noise with every evaluation time ratio ≤ 1.03 and changed cases within ε.
- At W1 kD = 500 the RCR FMM errors are each ≤ 1.1 times baseline with zero bit differences between equivalent RCR paths.
- Each of the 8 outputs of both §5 vector cases at both tolerances matches its single-vector call bit for bit.
- The §8 module documentation contains zero historical dates or benchmark timings.
- For each Laplace comparison in §7 the output differs from the baseline in zero bits.
- Each Laplace D9 row on both timing systems passes the one-sided baseline spread test in §7.

Out of scope: new public interfaces, different mathematical conventions,
relaxed accuracy bounds or changes to the historical milestone records.

Runs: GH200 for NEON and CUDA, Slurm for AVX-512 and distributed runs up
to 4 nodes, x86 CUDA and Mac Metal for correctness only. The gate replays
the [verification set](plans/M1.md#verification-set).
