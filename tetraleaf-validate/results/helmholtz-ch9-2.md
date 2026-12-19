# Helmholtz CH9.2: several charge vectors per call

Task plan and record: `docs/helmholtz/tasks/CH9.2.md` (split into CH9.2a, the RCR translations by columns, and CH9.2b,
the P2P of several vectors and the reruns). The evidence it answers: CH9.1d1's trace of `v8-w3-100` at 10⁻³
(`helmholtz-ch9-1d.md` §2): with 8 vectors our evaluation cost 7.7× one vector's, FMM3D's vectorised call 2.5×.

## 1. CH9.2a: the RCR translations by columns

Branch `tbetcke/h-ch9-2a`. Kathleen job 694093 (node-c11a-001, one node, the slow nodes excluded):
`tools/helmholtz/tasks/ch9-2-runs.sh <out> levels`, `main` (010c5151) and the branch built in the same job, three rounds,
the binaries' order reversed in the second, one setting per launch, 4 ranks × 10 threads (AVX-512), `helmholtz_fmm3d
compare --settings defaults` (every setting the library's) on `v8-w3-100`'s case (W3 at kD = 100, N = 4,031,442, complex
charges, T3) at ε = 10⁻³ with 8 vectors and with one, two evaluations, the second read. Raw outputs:
`~/projects/fmm-archive/kathleen/runs/ch9-2/levels`.

**What changed.** For a call of m > 1 vectors, `HelmholtzTables`' `translate` (under M2L, the pair contributions of RCR by
pairs, M2M and L2L) runs each of its three steps once per pair over the m · planes columns, the columns innermost
(`HelmholtzTables::scratch_for`, groups of up to `COLUMN_VECTORS` = 8 vectors): each rotation, y-block entry and coaxial
entry is read once and applied to every column, and the columns are independent chains. Each value takes exactly the
operations of the one-vector form in the same order, so every vector's output is the one-vector call's bit for bit.

**Bits.** Every launch of a binary and vector count gave the same checksum, and `main`'s and the branch's are equal (the
table's last column); the errors at the samples are equal (φ 1.01·10⁻⁴, ∇φ 1.08·10⁻⁴
relative, against FMM3D's 10⁻¹² oracle).

**Times** (seconds, the medians of three launches; each level call the slowest rank's, `compare`'s "Levels"; `python3
tools/helmholtz/tasks/ch9-2-tables.py levels <out>`):

| binary | vectors | evaluation | RCR level 4 | RCR level 5 | M2M + L2L | P2P | launches | checksum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| main | 8 | 21.94 | 1.776 | 7.309 | 0.256 | 11.310 | 21.91, 22.16, 21.94 | b04c87912e0bae19 |
| branch | 8 | 16.98 | 0.770 | 3.374 | 0.091 | 11.339 | 16.92, 17.00, 16.98 | b04c87912e0bae19 |
| main | 1 | 2.82 | 0.251 | 0.922 | 0.033 | 1.391 | 2.82, 2.91, 2.81 | b976981a3798ee76 |
| branch | 1 | 2.62 | 0.177 | 0.787 | 0.024 | 1.392 | 2.61, 2.62, 2.67 | b976981a3798ee76 |

Level 4 runs at p = 11, level 5 at p = 8; levels 2 and 3 run the diagonal form (unchanged, 0.04 and 0.12 s).

- With 8 vectors the RCR levels take 2.31× (level 4) and 2.17× (level 5) less time, M2M and L2L 2.8× less; the evaluation
  1.29× less (21.94 → 16.98 s). Per vector RCR's level 5 now costs 0.42 s against one vector's 0.79 s on the branch (0.92 s
  on `main`): the columns' sharing is 1.9× per vector at p = 8.
- The one-vector rows run the unchanged per-vector form (one vector takes no column buffers), and their bits are `main`'s;
  their RCR levels ran 0.07–0.14 s (15–30 %) faster on the branch all the same. Not diagnosed: the one-vector form's source
  is `main`'s, so the likely cause is how LLVM placed or inlined it beside the new code (the record's code-placement shifts
  are ±5–13 %); it changes no bit.
- P2P is unchanged (11.3 s with 8 vectors, 8.1× one vector's): CH9.2b.
- Our evaluation with 8 vectors costs 6.5× one vector's (16.98 ÷ 2.62), from 7.8× (21.94 ÷ 2.82); FMM3D's call 2.5×.
